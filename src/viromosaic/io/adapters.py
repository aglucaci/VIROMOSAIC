"""Adapters for common viral-metagenomics pipeline outputs.

Each reader takes the tool's native output file(s) and an optional existing
:class:`~viromosaic.MosaicData`, merges what it reads, records a provenance entry
(input paths + checksums + parameters) and returns the dataset (a new one when
``data`` is ``None``, otherwise ``data`` itself, modified in place).

Supported formats

=====================  ==========================================  =========================
reader                 input                                       adds
=====================  ==========================================  =========================
:func:`read_genomad`   geNomad ``*_virus_summary.tsv``             feature metadata, taxonomy
:func:`read_checkv`    CheckV ``quality_summary.tsv``              feature quality metadata
:func:`read_vcontact`  vConTACT2 ``genome_by_genome_overview.csv``  ``cluster_id`` per feature
                       vConTACT3 ``final_assignments.csv``
:func:`read_coverm`    CoverM ``contig`` / ``genome`` table        abundance modality
:func:`read_kraken2_report`  Kraken2 (or Bracken-corrected) reports  abundance modality + taxonomy
:func:`read_bracken`   Bracken abundance tables                    abundance modality
=====================  ==========================================  =========================

Missing is never zero: NA cells become ``ObsState.MISSING``; a taxon absent from
one sample's classifier report while present in others is an *observed* zero
(the classifier ran on that sample).
"""
from __future__ import annotations

import os
import re
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp

from ..data.modality import Modality
from ..data.mosaic import TAXONOMY_RANKS, MosaicData
from ..data.provenance import file_checksum
from ..data.states import ObsState
from ..plugins import register_adapter

__all__ = ["read_genomad", "read_checkv", "read_vcontact", "read_coverm", "read_kraken2_report", "read_bracken"]

_NA = {"", "na", "n/a", "nan", "null", "none", "-"}


# ------------------------------------------------------------------ helpers
def _input_info(path) -> dict:
    p = os.fspath(path)
    if os.path.isfile(p):
        return {"path": p, "checksum": file_checksum(p)}
    return {"path": p}


def _norm(name: str) -> str:
    """Normalise a column name for tolerant matching: lowercase, no spaces/underscores/dots."""
    return re.sub(r"[\s_.\-]+", "", str(name).strip().lower())


def _find_col(df: pd.DataFrame, *candidates: str, required: bool = False, what: str = "") -> str | None:
    lookup = {_norm(c): c for c in df.columns}
    for cand in candidates:
        c = lookup.get(_norm(cand))
        if c is not None:
            return c
    if required:
        raise ValueError(f"{what or 'table'}: none of the columns {list(candidates)} found; "
                         f"columns are {list(df.columns)}")
    return None


def _read_text_table(path, sep: str | None = None) -> pd.DataFrame:
    """Read a delimited file keeping every cell as a string (no NA coercion)."""
    p = os.fspath(path)
    if sep is None:
        low = p.lower().removesuffix(".gz")
        sep = "," if low.endswith(".csv") else "\t"
    df = pd.read_csv(p, sep=sep, dtype=str, keep_default_na=False, comment=None)
    df.columns = [str(c).strip() for c in df.columns]
    return df


def _num(s: pd.Series) -> pd.Series:
    """Numeric conversion where NA tokens (and anything non-numeric) become NaN, never 0."""
    s = s.astype(object).map(lambda v: None if v is None or str(v).strip().lower() in _NA else str(v).strip())
    return pd.to_numeric(s, errors="coerce")


def _str(s: pd.Series) -> pd.Series:
    return s.astype(object).map(lambda v: None if v is None or str(v).strip().lower() in _NA else str(v).strip())


def _yes_no(s: pd.Series) -> pd.Series:
    m = {"yes": True, "true": True, "1": True, "y": True, "no": False, "false": False, "0": False, "n": False}
    out = s.astype(object).map(lambda v: m.get(str(v).strip().lower()) if v is not None else None)
    return out.astype(bool) if out.notna().all() else out


def _ensure(data: MosaicData | None) -> MosaicData:
    return MosaicData() if data is None else data


def _merge_features(data: MosaicData, df: pd.DataFrame) -> None:
    df = df.copy()
    df.index = pd.Index(df.index.astype(str), name="feature_id")
    if len(df.columns):
        data.add_metadata(df, entity="feature")
    elif len(df.index):  # ids only: register them
        idx = data.features.index.union(df.index, sort=False)
        data.features = data.features.reindex(idx)
        data.features.index.name = "feature_id"


def _add_taxonomy(data: MosaicData, table: pd.DataFrame) -> None:
    """``data.add_taxonomy`` that does not erase the taxonomy of features absent from ``table``."""
    ranks_before = [c for c in data.features.columns if c in TAXONOMY_RANKS or c == "taxonomy_confidence"]
    old = data.features[ranks_before].copy()
    data.add_taxonomy(table)
    keep = old.index.difference(table.index.astype(str))
    if len(keep):
        for c in ranks_before:
            if c in data.features.columns:
                data.features.loc[keep, c] = old.loc[keep, c]


def _sparse_from_long(rows: list[str], cols: list[str], r_idx, c_idx, vals) -> sp.csr_matrix:
    return sp.csr_matrix((np.asarray(vals, dtype=float), (np.asarray(r_idx), np.asarray(c_idx))),
                         shape=(len(rows), len(cols)))


# ------------------------------------------------------------------ geNomad
@register_adapter("genomad")
def read_genomad(virus_summary_tsv, data: MosaicData | None = None) -> MosaicData:
    """Feature metadata and taxonomy from geNomad ``<prefix>_virus_summary.tsv``.

    Columns produced: ``sequence_length``, ``is_circular`` (topology ``DTR`` or containing
    "circular"), ``is_provirus`` (``coordinates`` not NA or ``|provirus`` in the name),
    ``gene_count``, ``virus_score``, plus ``genomad_topology``, ``genomad_coordinates``,
    ``genetic_code``, ``genomad_fdr``, ``n_hallmarks``, ``marker_enrichment`` when present.
    Taxonomy ranks are parsed from the ``taxonomy`` lineage.
    """
    data = _ensure(data)
    raw = _read_text_table(virus_summary_tsv, sep="\t")
    idcol = _find_col(raw, "seq_name", "sequence_name", "contig_id", required=True, what="geNomad virus summary")
    ids = raw[idcol].astype(str).str.strip()
    if ids.duplicated().any():
        raise ValueError(f"duplicate seq_name in geNomad table: {list(ids[ids.duplicated()][:5])}")
    out = pd.DataFrame(index=pd.Index(ids.to_numpy(), name="feature_id"))

    def col(*names):
        c = _find_col(raw, *names)
        return None if c is None else raw[c].to_numpy()

    for target, names in (("sequence_length", ("length",)), ("gene_count", ("n_genes",)),
                          ("virus_score", ("virus_score",)), ("genomad_fdr", ("fdr",)),
                          ("n_hallmarks", ("n_hallmarks",)), ("marker_enrichment", ("marker_enrichment",)),
                          ("genetic_code", ("genetic_code",))):
        v = col(*names)
        if v is not None:
            out[target] = _num(pd.Series(v, index=out.index)).to_numpy()
    topo = col("topology")
    if topo is not None:
        t = _str(pd.Series(topo, index=out.index))
        out["genomad_topology"] = t.to_numpy()
        tl = t.fillna("").str.lower()
        out["is_circular"] = (tl.str.contains("circular") | (tl.str.strip() == "dtr")
                              | tl.str.contains(r"\bdtr\b", regex=True)).to_numpy()
    coords = col("coordinates")
    coords_s = _str(pd.Series(coords, index=out.index)) if coords is not None else pd.Series(None, index=out.index)
    if coords is not None:
        out["genomad_coordinates"] = coords_s.to_numpy()
    out["is_provirus"] = (coords_s.notna() | out.index.to_series().str.contains("|provirus", regex=False)).to_numpy()
    _merge_features(data, out)
    taxcol = _find_col(raw, "taxonomy", "lineage")
    if taxcol is not None:
        tax = pd.DataFrame({"taxonomy": raw[taxcol].to_numpy()}, index=out.index)
        _add_taxonomy(data, tax)
    data.provenance.record("read_genomad", {"adapter": "genomad"}, input=_input_info(virus_summary_tsv),
                           n_features=len(out), n_proviruses=int(out["is_provirus"].sum()))
    return data


# ------------------------------------------------------------------- CheckV
@register_adapter("checkv")
def read_checkv(quality_summary_tsv, data: MosaicData | None = None) -> MosaicData:
    """Genome quality from CheckV ``quality_summary.tsv``.

    Columns produced: ``completeness`` and ``contamination`` (NA stays NaN), ``checkv_quality``,
    ``miuvig_quality``, ``provirus`` (bool), ``proviral_length``, ``gene_count``, ``viral_genes``,
    ``host_genes``, ``completeness_method``, ``kmer_freq``, ``checkv_warnings`` and
    ``sequence_length`` (from ``contig_length``).
    """
    data = _ensure(data)
    raw = _read_text_table(quality_summary_tsv, sep="\t")
    idcol = _find_col(raw, "contig_id", "seq_name", "contig", required=True, what="CheckV quality summary")
    ids = raw[idcol].astype(str).str.strip()
    out = pd.DataFrame(index=pd.Index(ids.to_numpy(), name="feature_id"))
    numeric = {"sequence_length": ("contig_length",), "proviral_length": ("proviral_length",),
               "gene_count": ("gene_count",), "viral_genes": ("viral_genes",), "host_genes": ("host_genes",),
               "completeness": ("completeness",), "contamination": ("contamination",), "kmer_freq": ("kmer_freq",)}
    text = {"checkv_quality": ("checkv_quality",), "miuvig_quality": ("miuvig_quality",),
            "completeness_method": ("completeness_method",), "checkv_warnings": ("warnings",)}
    for target, names in numeric.items():
        c = _find_col(raw, *names)
        if c is not None:
            out[target] = _num(raw[c]).to_numpy()
    for target, names in text.items():
        c = _find_col(raw, *names)
        if c is not None:
            out[target] = _str(raw[c]).to_numpy()
    c = _find_col(raw, "provirus")
    if c is not None:
        out["provirus"] = _yes_no(_str(raw[c])).to_numpy()
    _merge_features(data, out)
    data.provenance.record("read_checkv", {"adapter": "checkv"}, input=_input_info(quality_summary_tsv),
                           n_features=len(out),
                           n_completeness_na=int(out["completeness"].isna().sum()) if "completeness" in out else None)
    return data


# ----------------------------------------------------------------- vConTACT
_V2_UNCLUSTERED = ("singleton", "outlier", "overlap")


@register_adapter("vcontact")
def read_vcontact(path, data: MosaicData | None = None, *, genome_col: str | None = None,
                  cluster_col: str | None = None, keep_references: bool | None = None) -> MosaicData:
    """Viral cluster membership from vConTACT2 or vConTACT3.

    *vConTACT2* (``genome_by_genome_overview.csv``: ``Genome``, ``VC``, ``VC Status``, ...):
    ``cluster_id`` = ``VC``; genomes whose ``VC Status`` is ``Singleton``, ``Outlier`` or
    ``Overlap (...)`` get ``cluster_id`` NaN. ``Clustered/Singleton`` genomes keep their VC.

    *vConTACT3* (``final_assignments.csv``; column names vary between releases):

    - genome column: ``genome_col`` if given, else the first of ``Genome``, ``GenomeName``,
      ``genome_name``, ``genome_id``, ``contig_id``, ``Name``, ``ID`` (case/space/underscore
      insensitive), else the first column.
    - cluster column: ``cluster_col`` if given, else the first of ``VC``, ``viral_cluster``,
      ``cluster``, ``cluster_id``, ``vc_id``; else a column whose name contains both "genus"
      and "prediction" (vConTACT3's genus-level assignment, the VC equivalent); else any
      column containing "cluster"; else a column named ``genus``.
    - rows flagged as references (a ``Reference`` column that is true) are dropped unless
      ``keep_references=True``.

    In both versions, when ``data`` already has features only rows for those features are
    kept (vConTACT outputs include reference genomes) unless ``keep_references=True``.
    Produces ``cluster_id``, ``cluster_status`` and ``cluster_size`` (members in the whole
    vConTACT output, references included).
    """
    data = _ensure(data)
    raw = _read_text_table(path)
    status_col = _find_col(raw, "VC Status", "vc_status")
    is_v2 = status_col is not None and _find_col(raw, "VC") is not None and cluster_col is None
    gcol = genome_col or _find_col(raw, "Genome", "GenomeName", "genome_name", "genome_id", "contig_id",
                                   "Name", "ID") or raw.columns[0]
    if gcol not in raw.columns:
        raise KeyError(f"genome column {gcol!r} not in {list(raw.columns)}")
    if is_v2:
        ccol = _find_col(raw, "VC")
        version = "vcontact2"
    else:
        ccol = cluster_col or _find_col(raw, "VC", "viral_cluster", "cluster", "cluster_id", "vc_id")
        if ccol is None:
            ccol = next((c for c in raw.columns if "genus" in c.lower() and "predict" in c.lower()), None)
        if ccol is None:
            ccol = next((c for c in raw.columns if "cluster" in c.lower()), None)
        if ccol is None:
            ccol = _find_col(raw, "genus")
        if ccol is None:
            raise ValueError(f"cannot find a cluster column in {list(raw.columns)}; pass cluster_col=")
        if ccol not in raw.columns:
            raise KeyError(f"cluster column {ccol!r} not in {list(raw.columns)}")
        version = "vcontact3"
    genomes = raw[gcol].astype(str).str.strip()
    cluster = _str(raw[ccol])
    if is_v2:
        status = _str(raw[status_col])
        unclustered = status.fillna("").str.lower().str.startswith(_V2_UNCLUSTERED) & \
            ~status.fillna("").str.lower().str.startswith("clustered")
        cluster = cluster.where(~unclustered.to_numpy(), None)
    else:
        status = pd.Series(np.where(cluster.isna(), "Unassigned", "Clustered"), index=raw.index, dtype=object)
    df = pd.DataFrame({"cluster_id": cluster.to_numpy(), "cluster_status": status.to_numpy()},
                      index=pd.Index(genomes.to_numpy(), name="feature_id"))
    sizes = df["cluster_id"].map(df["cluster_id"].value_counts())
    df["cluster_size"] = sizes.where(df["cluster_id"].notna(), 1).astype(float)
    n_total = len(df)
    ref_col = _find_col(raw, "Reference", "is_reference")
    if ref_col is not None and not keep_references:
        is_ref = _yes_no(_str(raw[ref_col])).fillna(False).astype(bool).to_numpy()
        df = df.loc[~is_ref]
    if len(data.features.index) and not keep_references:
        df = df.loc[df.index.isin(data.features.index)]
    df = df.loc[~df.index.duplicated()]
    _merge_features(data, df)
    data.provenance.record("read_vcontact", {"adapter": "vcontact", "version": version, "genome_col": gcol,
                                             "cluster_col": ccol, "keep_references": keep_references},
                           input=_input_info(path), n_rows=n_total, n_features=len(df),
                           n_unclustered=int(df["cluster_id"].isna().sum()))
    return data


# ------------------------------------------------------------------- CoverM
# longest first, so "Trimmed Mean" is not mistaken for "Mean"
_COVERM_METHODS = ["relative abundance (%)", "trimmed mean", "covered fraction", "covered bases",
                   "reads per base", "read count", "variance", "length", "rpkm", "tpm", "mean", "count"]
_COVERM_ALIASES = {"count": "read count", "reads": "read count", "readcount": "read count",
                   "relative abundance": "relative abundance (%)", "relabund": "relative abundance (%)",
                   "trimmedmean": "trimmed mean", "coveredfraction": "covered fraction",
                   "coveredbases": "covered bases", "readsperbase": "reads per base"}
_COVERM_MEASUREMENT = {"read count": "read_count", "mean": "mean_coverage", "trimmed mean": "trimmed_mean_coverage",
                       "covered fraction": "covered_fraction", "covered bases": "covered_bases",
                       "rpkm": "rpkm", "tpm": "tpm", "relative abundance (%)": "relative_abundance",
                       "reads per base": "reads_per_base", "variance": "coverage_variance", "length": "length"}
_READ_EXT = (".fastq", ".fq")
_STRIP_EXT = (".gz", ".bz2", ".xz", ".bam", ".sam", ".cram", ".sorted", ".sort", ".dedup", ".markdup",
              ".filtered", ".fastq", ".fq", ".fasta", ".fna", ".fa")


def _layer_name(method: str) -> str:
    m = method.replace("(%)", "").strip()
    return re.sub(r"[^a-z0-9]+", "_", m.lower()).strip("_")


def _canonical_method(m: str) -> str:
    low = re.sub(r"[_\s]+", " ", m.strip().lower())
    return _COVERM_ALIASES.get(low.replace(" ", ""), _COVERM_ALIASES.get(low, low))


def _clean_coverm_sample(raw: str) -> str:
    s = raw.strip().rstrip("/").split("/")[-1]
    was_reads = False
    changed = True
    while changed:
        changed = False
        for ext in _STRIP_EXT:
            if s.lower().endswith(ext) and len(s) > len(ext):
                was_reads |= ext in _READ_EXT
                s = s[: -len(ext)]
                changed = True
    if was_reads:
        s = re.sub(r"(_R?1(_001)?)$", "", s)
    return s


def _split_coverm_header(col: str) -> tuple[str, str]:
    low = col.lower().strip()
    for m in _COVERM_METHODS:
        if low.endswith(" " + m):
            return col.strip()[: -len(m) - 1], m
    if " " in col.strip():
        head, tail = col.strip().rsplit(" ", 1)
        return head, tail.lower()
    raise ValueError(f"cannot split CoverM column {col!r} into '<sample> <method>'")


@register_adapter("coverm")
def read_coverm(path, data: MosaicData | None = None, modality: str = "viral", measurement: str | None = None,
                min_covered_fraction: float | None = None, *, method: str | None = None,
                feature_type: str = "viral_population") -> MosaicData:
    """Abundance modality from a CoverM ``contig`` or ``genome`` table.

    The table has ``Contig``/``Genome`` in the first column, then ``<sample> <Method>``
    columns. ``method`` picks the primary (``raw``) layer, e.g. ``"Read Count"``,
    ``"trimmed_mean"``, ``"TPM"`` (default: Read Count if present, else the first method).
    Every other method present for all samples is kept as an extra layer (snake_case name,
    e.g. ``covered_fraction``). Sample names drop directory parts and suffixes such as
    ``.sorted``/``.bam``/``.fastq.gz``. The genome-mode ``unmapped`` row is dropped.

    With ``min_covered_fraction`` (requires a Covered Fraction column), observed positive
    cells below that breadth are marked ``BELOW_DETECTION`` via ``vm.pp.detection_threshold``.
    Non-numeric / NA cells are ``MISSING``.
    """
    data = _ensure(data)
    raw = _read_text_table(path, sep="\t")
    if raw.shape[1] < 2:
        raise ValueError("CoverM table needs a Contig/Genome column and at least one '<sample> <method>' column")
    idcol = raw.columns[0]
    ids = raw[idcol].astype(str).str.strip()
    unmapped = ids.str.lower() == "unmapped"
    unmapped_info = {}
    parsed: dict[str, dict[str, str]] = {}  # method -> raw sample -> column
    sample_order: list[str] = []
    for c in raw.columns[1:]:
        s, m = _split_coverm_header(c)
        parsed.setdefault(m, {})[s] = c
        if s not in sample_order:
            sample_order.append(s)
    methods = list(parsed)
    if method is None:
        primary = "read count" if "read count" in parsed else methods[0]
    else:
        primary = _canonical_method(method)
        if primary not in parsed:
            raise ValueError(f"method {method!r} not in CoverM table; available: {methods}")
    clean = [_clean_coverm_sample(s) for s in sample_order]
    if len(set(clean)) != len(clean):
        warnings.warn("CoverM sample names collide after removing suffixes; keeping raw names", stacklevel=2)
        clean = list(sample_order)
    name_of = dict(zip(sample_order, clean))
    if unmapped.any():
        for m, cols in parsed.items():
            unmapped_info[m] = {name_of[s]: raw.loc[unmapped, c].iloc[0] for s, c in cols.items()}
    keep_rows = ~unmapped.to_numpy()
    feats = ids[keep_rows].to_numpy()

    def matrix(m):
        cols = parsed[m]
        mat = np.full((len(sample_order), len(feats)), np.nan)
        present = np.zeros(len(sample_order), dtype=bool)
        for i, s in enumerate(sample_order):
            if s in cols:
                mat[i] = _num(raw.loc[keep_rows, cols[s]]).to_numpy(dtype=float)
                present[i] = True
        return mat, present

    vals, present = matrix(primary)
    states = np.where(np.isnan(vals), int(ObsState.MISSING), 0).astype(np.int8)
    states[~present] = int(ObsState.NOT_ASSAYED)
    X = sp.csr_matrix(np.where(states == 0, vals, 0.0))
    meas = measurement or _COVERM_MEASUREMENT.get(primary, _layer_name(primary))
    mod = Modality(modality, X, clean, feats, states=sp.csr_matrix(states), feature_type=feature_type,
                   measurement=meas)
    cf = None
    for m in methods:
        if m == primary:
            continue
        v, pres = matrix(m)
        if m == "covered fraction":
            cf = pd.DataFrame(v, index=mod.obs_names, columns=mod.var_names)
        if pres.all():
            mod.add_layer(_layer_name(m), np.where((states == 0) & ~np.isnan(v), v, 0.0))
    data.add_modality(modality, mod)
    n_flag = None
    if min_covered_fraction is not None:
        if primary == "covered fraction":
            cf = pd.DataFrame(vals, index=mod.obs_names, columns=mod.var_names)
        if cf is None:
            raise ValueError("min_covered_fraction given but the CoverM table has no 'Covered Fraction' column")
        from .. import pp

        n_flag = pp.detection_threshold(data, modality=modality, min_value=0.0, covered_fraction=cf,
                                        min_covered_fraction=min_covered_fraction)
        m = data.modalities[modality]
        nonobs = sp.csr_matrix(m.states != 0, dtype=np.float64)
        for k, L in list(m.layers.items()):  # non-observed cells store nothing (Modality convention)
            L = (L - L.multiply(nonobs)).tocsr()
            L.eliminate_zeros()
            m.layers[k] = L
    data.provenance.record("read_coverm", {"adapter": "coverm", "modality": modality, "method": primary,
                                           "measurement": meas, "min_covered_fraction": min_covered_fraction,
                                           "feature_type": feature_type},
                           input=_input_info(path), methods=methods, layers=list(mod.layers),
                           sample_names=name_of, n_below_detection=n_flag,
                           unmapped=unmapped_info or None, shape=list(mod.shape))
    return data


# ------------------------------------------------------------ Kraken2 / Bracken
_SAMPLE_SUFFIXES = (".gz", ".txt", ".tsv", ".tab", ".csv", ".report", ".kreport", ".kreport2", ".k2report",
                    ".kraken2", ".kraken", ".k2", ".bracken", ".breport", ".breport2", "_report", "_kreport",
                    ".kraken2_report", "_kraken2", "_bracken")
_RANK_NAMES = {"domain": "D", "superkingdom": "D", "kingdom": "K", "phylum": "P", "class": "C", "order": "O",
               "family": "F", "genus": "G", "species": "S"}
_CODE_TO_RANK = {"K": "kingdom", "P": "phylum", "C": "class", "O": "order", "F": "family", "G": "genus",
                 "S": "species"}
VIRUSES_TAXID = "10239"


def _sample_from_path(p: str) -> str:
    s = Path(p).name
    changed = True
    while changed:
        changed = False
        for suf in _SAMPLE_SUFFIXES:
            if s.lower().endswith(suf) and len(s) > len(suf):
                s = s[: -len(suf)]
                changed = True
    return s


def _collect_paths(paths_or_dir, sniff) -> dict[str, str]:
    """{sample: path} from a dict, a directory, a single file or an iterable of files."""
    if isinstance(paths_or_dir, dict):
        return {str(k): os.fspath(v) for k, v in paths_or_dir.items()}
    if isinstance(paths_or_dir, (str, os.PathLike)):
        p = os.fspath(paths_or_dir)
        if os.path.isdir(p):
            files = sorted(os.path.join(p, f) for f in os.listdir(p)
                           if not f.startswith(".") and os.path.isfile(os.path.join(p, f)))
            files = [f for f in files if sniff(f)]
            if not files:
                raise FileNotFoundError(f"no matching report files in directory {p}")
        else:
            files = [p]
    else:
        files = [os.fspath(f) for f in paths_or_dir]
    out: dict[str, str] = {}
    for f in files:
        s = _sample_from_path(f)
        if s in out:
            raise ValueError(f"two files map to sample id {s!r}: {out[s]} and {f}; pass a {{sample: path}} dict")
        out[s] = f
    return out


def _first_line(path: str) -> str:
    import gzip

    opener = gzip.open if path.endswith(".gz") else open
    try:
        with opener(path, "rt") as fh:
            for line in fh:
                if line.strip() and not line.startswith("#"):
                    return line.rstrip("\n")
    except (OSError, UnicodeDecodeError):
        return ""
    return ""


def _is_kraken_report(path: str) -> bool:
    parts = _first_line(path).split("\t")
    if len(parts) < 6:
        return False
    try:
        float(parts[0]), int(parts[1]), int(parts[2]), int(parts[-2])
    except ValueError:
        return False
    return True


def _is_bracken(path: str) -> bool:
    head = [_norm(c) for c in _first_line(path).split("\t")]
    return "taxonomyid" in head and "newestreads" in head


def _parse_kraken_report(path: str) -> list[dict]:
    """Rows of a Kraken2-style report with depth and the ancestor chain."""
    import gzip

    opener = gzip.open if path.endswith(".gz") else open
    rows, stack = [], []
    with opener(path, "rt") as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 6:
                continue
            try:
                clade, taxon = int(parts[1]), int(parts[2])
            except ValueError:
                continue  # header line (e.g. KrakenUniq-like)
            code, taxid, name = parts[-3].strip(), parts[-2].strip(), parts[-1]
            depth = (len(name) - len(name.lstrip(" "))) // 2
            name = name.strip()
            while stack and stack[-1]["depth"] >= depth:
                stack.pop()
            node = {"depth": depth, "taxid": taxid, "name": name, "code": code,
                    "clade_reads": clade, "taxon_reads": taxon, "ancestors": list(stack)}
            rows.append(node)
            if taxid != "0":  # 'unclassified' is not a parent
                stack.append(node)
    return rows


def _lineage(node: dict) -> dict:
    """Taxonomy ranks (realm..species) from a report node's ancestor chain."""
    out: dict[str, str] = {}
    in_virus = False
    for n in node["ancestors"] + [node]:
        if n["taxid"] == VIRUSES_TAXID:
            in_virus = True
            continue
        code = n["code"]
        if in_virus and "realm" not in out and (n["name"].lower().endswith("viria") or re.fullmatch(r"D\d+", code)):
            out["realm"] = n["name"]
            continue
        r = _CODE_TO_RANK.get(code)
        if r is not None:
            out[r] = n["name"]
    return out


def _attach_taxa(data: MosaicData, mod: Modality, meta: pd.DataFrame, tax: pd.DataFrame | None) -> None:
    if mod.is_viral:
        _merge_features(data, meta)
        if tax is not None and len(tax.columns):
            _add_taxonomy(data, tax)
    else:
        var = meta.copy()
        if tax is not None:
            var = var.join(tax)
        mod.var = var.reindex(mod.var_names)


@register_adapter("kraken2")
def read_kraken2_report(paths_or_dir, data: MosaicData | None = None, rank: str = "S", viral_only: bool = True,
                        modality: str = "kraken2", *, count: str = "clade_reads",
                        feature_type: str | None = None) -> MosaicData:
    """Abundance modality from Kraken2 reports (one per sample; also Bracken ``.kreport`` files).

    ``paths_or_dir``: a directory, a file, a list of files or a ``{sample: path}`` dict.
    Sample id = file name without ``.report``/``.kreport``/``.k2report``/``.txt``/... suffixes.
    Taxa at ``rank`` (Kraken rank code such as ``"S"``/``"G"``/``"F"`` or a rank name) become
    features with taxid ids; values are ``clade_reads`` (or ``count="taxon_reads"``). With
    ``viral_only`` only taxa under Viruses (taxid 10239) are kept. Taxonomy is rebuilt from
    the report's indentation (realm = the ``-viria`` / ``D1`` node below Viruses). Reports
    with ``--report-minimizer-data`` (8 columns) are supported.

    A taxon absent from a sample's report is an observed zero, not missing. Viral
    modalities (``viral_only``) register taxids as catalog features with ``taxon_name``,
    ``taxon_rank`` and taxonomy; otherwise these go to the modality's ``var``.
    """
    data = _ensure(data)
    if count not in ("clade_reads", "taxon_reads"):
        raise ValueError("count must be 'clade_reads' or 'taxon_reads'")
    code = _RANK_NAMES.get(rank.lower(), rank) if isinstance(rank, str) else rank
    files = _collect_paths(paths_or_dir, _is_kraken_report)
    samples = list(files)
    feat_pos: dict[str, int] = {}
    meta, lineages = {}, {}
    r_idx, c_idx, vals = [], [], []
    for i, s in enumerate(samples):
        for node in _parse_kraken_report(files[s]):
            if node["code"] != code:
                continue
            in_virus = any(a["taxid"] == VIRUSES_TAXID for a in node["ancestors"]) or node["taxid"] == VIRUSES_TAXID
            if viral_only and not in_virus:
                continue
            t = node["taxid"]
            if t not in feat_pos:
                feat_pos[t] = len(feat_pos)
                meta[t] = {"taxon_name": node["name"], "taxon_rank": node["code"], "taxid": t}
                lineages[t] = _lineage(node)
            r_idx.append(i)
            c_idx.append(feat_pos[t])
            vals.append(node[count])
    feats = list(feat_pos)
    X = _sparse_from_long(samples, feats, r_idx, c_idx, vals)  # absent taxa: observed zeros
    ft = feature_type or ("virus" if viral_only else "taxon")
    mod = Modality(modality, X, samples, feats, feature_type=ft, measurement="read_count")
    data.add_modality(modality, mod)
    meta_df = pd.DataFrame.from_dict(meta, orient="index") if meta else pd.DataFrame(index=pd.Index([], dtype=str))
    tax = pd.DataFrame.from_dict(lineages, orient="index") if lineages else None
    if tax is not None:
        tax = tax.reindex(columns=[r for r in TAXONOMY_RANKS if r in tax.columns])
        tax.index.name = "feature_id"
    _attach_taxa(data, data.modalities[modality], meta_df, tax)
    data.provenance.record("read_kraken2_report", {"adapter": "kraken2", "rank": code, "viral_only": viral_only,
                                                   "modality": modality, "count": count, "feature_type": ft},
                           inputs={s: _input_info(p) for s, p in files.items()}, shape=list(mod.shape),
                           note="taxa absent from a report are observed zeros")
    return data


@register_adapter("bracken")
def read_bracken(paths_or_dir, data: MosaicData | None = None, modality: str = "bracken", *,
                 feature_type: str = "taxon") -> MosaicData:
    """Abundance modality from Bracken output tables (one per sample).

    Columns: ``name``, ``taxonomy_id``, ``taxonomy_lvl``, ``kraken_assigned_reads``,
    ``added_reads``, ``new_est_reads``, ``fraction_total_reads``. Values (``raw`` layer) are
    ``new_est_reads``; ``fraction_total_reads`` is kept as layer ``fraction``. Features are
    taxids; a taxon absent from one sample's table is an observed zero. Bracken tables carry
    no lineage, so taxonomy is not attached (use :func:`read_kraken2_report` on the
    Bracken ``.kreport`` for that). Pass ``feature_type="virus"`` to register the taxids as
    viral catalog features.
    """
    data = _ensure(data)
    files = _collect_paths(paths_or_dir, _is_bracken)
    samples = list(files)
    feat_pos: dict[str, int] = {}
    meta: dict[str, dict] = {}
    r_idx, c_idx, vals, fracs = [], [], [], []
    for i, s in enumerate(samples):
        t = _read_text_table(files[s], sep="\t")
        tid = _find_col(t, "taxonomy_id", "taxid", required=True, what=f"Bracken file {files[s]}")
        est = _find_col(t, "new_est_reads", required=True, what=f"Bracken file {files[s]}")
        frc = _find_col(t, "fraction_total_reads")
        nm = _find_col(t, "name")
        lvl = _find_col(t, "taxonomy_lvl")
        v = _num(t[est]).to_numpy(dtype=float)
        f = _num(t[frc]).to_numpy(dtype=float) if frc else np.full(len(t), np.nan)
        for j, taxid in enumerate(t[tid].astype(str).str.strip()):
            if taxid not in feat_pos:
                feat_pos[taxid] = len(feat_pos)
                meta[taxid] = {"taxon_name": t[nm].iloc[j].strip() if nm else None,
                               "taxon_rank": t[lvl].iloc[j].strip() if lvl else None, "taxid": taxid}
            r_idx.append(i)
            c_idx.append(feat_pos[taxid])
            vals.append(v[j])
            fracs.append(f[j])
    feats = list(feat_pos)
    vals_a, fr_a = np.asarray(vals, dtype=float), np.asarray(fracs, dtype=float)
    na = np.isnan(vals_a)
    X = _sparse_from_long(samples, feats, r_idx, c_idx, np.where(na, 0.0, vals_a))
    S = _sparse_from_long(samples, feats, np.asarray(r_idx)[na], np.asarray(c_idx)[na],
                          np.full(int(na.sum()), int(ObsState.MISSING)))
    mod = Modality(modality, X, samples, feats, states=S, feature_type=feature_type, measurement="read_count")
    F = _sparse_from_long(samples, feats, r_idx, c_idx, np.where(na | np.isnan(fr_a), 0.0, fr_a))
    mod.add_layer("fraction", F)
    data.add_modality(modality, mod)
    meta_df = pd.DataFrame.from_dict(meta, orient="index") if meta else pd.DataFrame(index=pd.Index([], dtype=str))
    _attach_taxa(data, data.modalities[modality], meta_df, None)
    data.provenance.record("read_bracken", {"adapter": "bracken", "modality": modality, "feature_type": feature_type},
                           inputs={s: _input_info(p) for s, p in files.items()}, shape=list(mod.shape),
                           note="taxa absent from a table are observed zeros")
    return data
