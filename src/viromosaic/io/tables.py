"""Parsers for generic tabular and sequence inputs."""
from __future__ import annotations

import io as _io
import os
import re
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp

from ..data.states import DEFAULT_STATE_TOKENS, ObsState

ID_COLUMNS = {
    "sample": ["sample_id", "sample", "samples", "sampleid", "#sample_id"],
    "participant": ["participant_id", "participant", "subject_id", "subject", "host_id"],
    "feature": ["feature_id", "votu", "votu_id", "contig_id", "virus_id", "seq_name", "sequence_id", "genome", "contig", "id"],
}


def _sep_for(path: str) -> str | None:
    p = path.lower().removesuffix(".gz").removesuffix(".bz2").removesuffix(".xz")
    if p.endswith(".csv"):
        return ","
    if p.endswith((".tsv", ".txt", ".tab")):
        return "\t"
    return None


def read_table(src, *, dtype=None, keep_strings: bool = False) -> pd.DataFrame:
    """Read CSV/TSV(.gz)/Excel/Parquet, or pass a DataFrame through."""
    if isinstance(src, pd.DataFrame):
        return src.copy()
    path = os.fspath(src)
    low = path.lower()
    if low.endswith(".parquet"):
        return pd.read_parquet(path)
    if low.endswith((".xlsx", ".xls")):
        return pd.read_excel(path, dtype=str if keep_strings else dtype)
    sep = _sep_for(path)
    kw = dict(sep=sep, engine="python") if sep is None else dict(sep=sep)
    if keep_strings:
        kw.update(dtype=str, keep_default_na=False)
    elif dtype is not None:
        kw.update(dtype=dtype)
    return pd.read_csv(path, **kw)


def find_id_column(df: pd.DataFrame, entity: str, key: str | None = None) -> str:
    if key is not None:
        if key not in df.columns:
            if df.index.name == key:
                return key
            raise KeyError(f"key column {key!r} not found; columns: {list(df.columns)[:10]}")
        return key
    lower = {c.lower(): c for c in df.columns}
    for cand in ID_COLUMNS[entity]:
        if cand in lower:
            return lower[cand]
    return df.columns[0]


def indexed_table(src, entity: str, key: str | None = None) -> pd.DataFrame:
    df = read_table(src)
    if key is None and isinstance(src, pd.DataFrame) and not isinstance(df.index, pd.RangeIndex):
        pass  # a DataFrame with a meaningful index: use it as the id
    else:
        col = find_id_column(df, entity, key)
        if df.index.name != col:
            df = df.set_index(col)
    df.index = df.index.astype(str)
    df.index.name = f"{entity}_id"
    if df.index.has_duplicates:
        dup = list(df.index[df.index.duplicated()][:5])
        raise ValueError(f"duplicate {entity} ids in metadata: {dup}")
    return df


# ----------------------------------------------------------------- matrices
def parse_matrix(src, *, na_tokens: dict | None = None):
    """Parse an abundance-like table preserving NA / below-detection tokens.

    Returns ``(values_df_float_with_zero_fill, states_uint8, row_ids, col_ids)``
    with the table in its *file* orientation (first column = row ids).
    """
    tokens = dict(DEFAULT_STATE_TOKENS)
    if na_tokens:
        tokens.update({k.strip().lower(): (ObsState[v.upper()] if isinstance(v, str) else ObsState(v))
                       for k, v in na_tokens.items()})
    if isinstance(src, pd.DataFrame):
        raw = src.astype(object)  # index = row ids
    else:
        raw = read_table(src, keep_strings=True)
        raw = raw.set_index(raw.columns[0])
    raw.index = raw.index.astype(str)
    raw.columns = raw.columns.astype(str)
    shape = raw.shape
    flat = pd.Series(raw.to_numpy(dtype=object).ravel())
    num = pd.to_numeric(flat, errors="coerce")
    nonnum = num.isna().to_numpy()
    values = np.where(nonnum, 0.0, num.to_numpy(dtype=np.float64))
    states = np.zeros(flat.size, dtype=np.uint8)
    if nonnum.any():
        tok = flat[nonnum].map(lambda c: "" if c is None else str(c)).str.strip().str.lower()
        mapped = tok.map({k: int(v) for k, v in tokens.items()})
        unknown = mapped.isna()
        if unknown.any():
            bad = list(flat[nonnum][unknown.to_numpy()].astype(str).unique()[:5])
            raise ValueError(f"unrecognised non-numeric values in matrix, e.g. {bad}. "
                             f"Pass na_tokens={{'token': 'MISSING'|'BELOW_DETECTION'|...}} to declare them.")
        states[nonnum] = mapped.to_numpy(dtype=np.uint8)
    return values.reshape(shape), states.reshape(shape), raw.index, raw.columns


def orient_matrix(values, states, rows, cols, *, orientation="auto", sample_ids=(), feature_ids=()):
    """Return the matrix as assays × features and the orientation used."""
    sample_ids, feature_ids = set(map(str, sample_ids)), set(map(str, feature_ids))
    if orientation == "auto":
        r_s, c_s = len(sample_ids & set(rows)), len(sample_ids & set(cols))
        r_f, c_f = len(feature_ids & set(rows)), len(feature_ids & set(cols))
        if r_s + c_f > c_s + r_f:
            orientation = "samples_by_features"
        elif c_s + r_f > r_s + c_f:
            orientation = "features_by_samples"
        else:
            # No metadata to match against: features usually outnumber samples.
            orientation = "samples_by_features" if len(cols) >= len(rows) else "features_by_samples"
        guessed = (r_s + c_s + r_f + c_f) == 0
    else:
        guessed = False
    if orientation == "features_by_samples":
        return values.T, states.T, cols, rows, orientation, guessed
    if orientation != "samples_by_features":
        raise ValueError("orientation must be 'auto', 'samples_by_features' or 'features_by_samples'")
    return values, states, rows, cols, orientation, guessed


def to_sparse(values, states):
    v = np.where(states == 0, values, 0.0)
    return sp.csr_matrix(v), sp.csr_matrix(states.astype(np.int8))


# ----------------------------------------------------------------- taxonomy
TAXONOMY_RANKS = ["realm", "kingdom", "phylum", "class", "order", "family", "genus", "species"]
_PREFIX = re.compile(r"^[rkpcofgs]__")


def parse_taxonomy(src, key: str | None = None) -> pd.DataFrame:
    """Accepts rank columns (realm..species) or a single ``lineage``/``taxonomy`` column
    with ';'-separated ranks (geNomad/GTDB-style prefixes are stripped)."""
    df = indexed_table(src, "feature", key)
    lower = {c.lower(): c for c in df.columns}
    ranks = [r for r in TAXONOMY_RANKS if r in lower]
    out = pd.DataFrame(index=df.index)
    if ranks:
        for r in ranks:
            out[r] = df[lower[r]]
    else:
        col = next((lower[c] for c in ("lineage", "taxonomy", "classification", "taxonomic_lineage") if c in lower), None)
        if col is None:
            raise ValueError("taxonomy table needs rank columns (realm..species) or a 'lineage' column")
        parts = df[col].fillna("").astype(str).str.split(";")
        # drop a leading 'Viruses' (superkingdom) level wherever present, e.g. geNomad lineages
        parts = parts.map(lambda p: p[1:] if p and _PREFIX.sub("", p[0].strip()).lower() == "viruses" else p)
        depth = max(parts.map(len).max(), 1)
        names = TAXONOMY_RANKS[:depth] if depth <= len(TAXONOMY_RANKS) else TAXONOMY_RANKS + [f"rank{i}" for i in range(len(TAXONOMY_RANKS), depth)]
        for i, r in enumerate(names):
            out[r] = parts.map(lambda p, i=i: p[i] if i < len(p) else "")
    for c in out.columns:
        s = out[c].astype(object).where(out[c].notna(), "")
        s = s.astype(str).str.strip().str.replace(_PREFIX, "", regex=True)
        s = s.mask(s.str.lower().isin(["", "na", "nan", "none", "unclassified", "unknown"]), None)
        out[c] = s
    for extra in ("taxonomy_confidence", "confidence", "taxonomy_score"):
        if extra in lower:
            out["taxonomy_confidence"] = pd.to_numeric(df[lower[extra]], errors="coerce")
            break
    return out


# ------------------------------------------------------------------- FASTA
def read_fasta(path) -> dict[str, str]:
    import gzip

    opener = gzip.open if os.fspath(path).endswith(".gz") else open
    seqs: dict[str, list[str]] = {}
    name = None
    with opener(path, "rt") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                name = line[1:].split()[0]
                seqs[name] = []
            elif name is not None:
                seqs[name].append(line)
    return {k: "".join(v).upper() for k, v in seqs.items()}


def read_gff3(path) -> pd.DataFrame:
    cols = ["seqid", "source", "type", "start", "end", "score", "strand", "phase", "attributes"]
    rows = []
    with open(path) as fh:
        for line in fh:
            if line.startswith("##FASTA"):
                break
            if not line.strip() or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) == 9:
                rows.append(parts)
    df = pd.DataFrame(rows, columns=cols)
    df["start"] = df["start"].astype(int)
    df["end"] = df["end"].astype(int)
    attrs = df["attributes"].map(lambda a: dict(kv.split("=", 1) for kv in a.split(";") if "=" in kv))
    for key in ("ID", "Name", "product", "gene"):
        df[key] = attrs.map(lambda d, k=key: d.get(k))
    return df


def read_newick(src) -> str:
    text = Path(src).read_text() if (isinstance(src, (str, os.PathLike)) and os.path.exists(src)) else str(src)
    text = text.strip()
    if not text.endswith(";") or text.count("(") != text.count(")"):
        raise ValueError("not a valid Newick string (unbalanced parentheses or missing ';')")
    return text


def newick_tips(newick: str) -> list[str]:
    s = re.sub(r"\[[^\]]*\]", "", newick)
    tips = re.findall(r"[(,]\s*([^(),:;\s]+)", s)
    return [t.strip("'\"") for t in tips]


def to_bytes_tsv(df: pd.DataFrame) -> bytes:
    buf = _io.StringIO()
    df.to_csv(buf, sep="\t")
    return buf.getvalue().encode()


def parse_matrix_sparse(src, *, na_tokens: dict | None = None, chunksize: int = 1000):
    """Sparse version of :func:`parse_matrix` for large delimited files.

    Fast path: typed, chunked ``read_csv`` where only *missing* tokens (NA, empty, ...) are
    accepted besides numbers; each chunk becomes sparse immediately, so memory is bounded by the
    non-zero cells. Any other token (e.g. ``<LOD``) makes it fall back to the exact
    token-by-token parser. Returns ``(X csr, states csr int8, row_ids, col_ids)``.
    """
    tokens = dict(DEFAULT_STATE_TOKENS)
    if na_tokens:
        tokens.update({k.strip().lower(): (ObsState[v.upper()] if isinstance(v, str) else ObsState(v))
                       for k, v in na_tokens.items()})
    path = None if isinstance(src, pd.DataFrame) else os.fspath(src)
    sep = _sep_for(path) if path else None
    if path is None or sep is None or path.lower().endswith((".parquet", ".xlsx", ".xls")):
        v, s, r, c = parse_matrix(src, na_tokens=na_tokens)
        X, S = to_sparse(v, s)
        return X, S, r, c
    missing = [t for t, st in tokens.items() if st == ObsState.MISSING]
    na_values = sorted({v for t in missing for v in (t, t.upper(), t.capitalize())})
    header = pd.read_csv(path, sep=sep, nrows=0)
    cols = list(header.columns)
    dtypes = {c: np.float64 for c in cols[1:]}
    dtypes[cols[0]] = str
    Xs, Ss, ids = [], [], []
    rows_per_chunk = max(1, min(chunksize, int(5e6 // max(len(cols) - 1, 1))))   # ≤ ~40 MB dense per chunk
    try:
        for chunk in pd.read_csv(path, sep=sep, dtype=dtypes, na_values=na_values, keep_default_na=False,
                                 chunksize=rows_per_chunk):
            ids.extend(chunk.iloc[:, 0].astype(str).tolist())
            V = chunk.iloc[:, 1:].to_numpy(np.float64)
            nan = np.isnan(V)
            Xs.append(sp.csr_matrix(np.where(nan, 0.0, V)))
            Ss.append(sp.csr_matrix(nan.astype(np.int8) * np.int8(ObsState.MISSING)))
    except (ValueError, TypeError):
        v, s, r, c = parse_matrix(src, na_tokens=na_tokens)
        X, S = to_sparse(v, s)
        return X, S, r, c
    X = sp.vstack(Xs).tocsr() if Xs else sp.csr_matrix((0, len(cols) - 1))
    S = sp.vstack(Ss).tocsr() if Ss else sp.csr_matrix((0, len(cols) - 1), dtype=np.int8)
    X.eliminate_zeros()
    S.eliminate_zeros()
    return X, S, pd.Index(ids), pd.Index([str(c) for c in cols[1:]])
