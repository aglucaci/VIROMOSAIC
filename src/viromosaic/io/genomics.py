"""Readers for standard genomics outputs: variants, coverage, alignments, HyPhy selection results.

Pure parsers: each function turns a tool's native output into tidy pandas objects (or a small
dataclass) for the genome browser, alignment viewer and selection tracks. Only ``numpy``,
``pandas`` and the standard library are used. Every reader accepts plain or gzip-compressed
files (detected from the magic bytes, not the extension).

=========================  ======================================================  ================
reader                     input                                                   returns
=========================  ======================================================  ================
:func:`read_vcf`           VCF 4.x (LoFreq, iVar/viralrecon, bcftools, VarScan…)   ``DataFrame``
:func:`read_bedgraph`      bedGraph (``bedtools genomecov -bg/-bga``, mosdepth…)   ``DataFrame``
:func:`read_depth`         ``samtools depth`` (``-a``/``-H`` optional)             ``DataFrame``
:func:`coverage_windows`   output of the two readers above                         ``DataFrame``
:func:`read_alignment`     aligned FASTA, PHYLIP, Stockholm, NEXUS                 :class:`Alignment`
:func:`read_hyphy`         HyPhy 2.5 JSON (FEL, MEME, SLAC, FUBAR, BUSTED, aBSREL,  :class:`HyPhyResult`
                           RELAX)
=========================  ======================================================  ================
"""
from __future__ import annotations

import gzip
import html
import io
import json
import math
import os
import re
from dataclasses import dataclass, field

import numpy as np
import pandas as pd

__all__ = ["read_vcf", "read_bedgraph", "read_depth", "coverage_windows", "read_alignment", "Alignment",
           "read_hyphy", "HyPhyResult"]


# ------------------------------------------------------------------ shared helpers
def _read_text(path) -> str:
    """Read a whole text file, transparently gunzipping it when it starts with the gzip magic."""
    p = os.fspath(path)
    with open(p, "rb") as fh:
        raw = fh.read()
    if raw[:2] == b"\x1f\x8b":
        raw = gzip.decompress(raw)
    return raw.decode("utf-8", errors="replace")


def _stem(path) -> str:
    """File name without directory and without genomics extensions (``x.vcf.gz`` → ``x``)."""
    name = os.path.basename(os.fspath(path))
    name = re.sub(r"\.(gz|bgz)$", "", name, flags=re.I)
    return re.sub(r"\.(vcf|bedgraph|bdg|bg|bed|depth|txt|tsv|cov|coverage)$", "", name, flags=re.I)


def _to_float(v) -> float:
    """Best-effort float conversion; ``'.'``, empty, non-numeric → NaN; ``'45.2%'`` → 0.452."""
    if v is None:
        return math.nan
    if isinstance(v, (int, float, np.integer, np.floating)) and not isinstance(v, bool):
        return float(v)
    s = str(v).strip()
    if s in ("", ".", "NA", "nan", "NaN"):
        return math.nan
    try:
        if s.endswith("%"):
            return float(s[:-1]) / 100.0
        return float(s)
    except ValueError:
        return math.nan


def _scalar(s: str):
    """Convert one VCF value to int / float / str (``'.'`` → NaN)."""
    if s == ".":
        return math.nan
    try:
        return int(s)
    except ValueError:
        pass
    try:
        return float(s)
    except ValueError:
        return s


# ================================================================== VCF
_VCF_COLUMNS = ["seqid", "pos", "ref", "alt", "qual", "filter", "af", "dp", "type", "info"]
_PER_SAMPLE_COLUMNS = ["seqid", "pos", "ref", "alt", "sample", "af", "dp"]
# FORMAT keys holding a ready-made alternate-allele frequency, in priority order:
# AF (Mutect2, Clair3, LoFreq-in-FORMAT), VAF (DeepVariant, medaka), ALT_FREQ (iVar/viralrecon VCF),
# FREQ (VarScan, a percentage string such as "45.2%").
_FMT_AF_KEYS = ("AF", "VAF", "ALT_FREQ", "FREQ")


def _variant_type(ref: str, alt: str) -> str:
    """Classify an allele pair after trimming the shared suffix and prefix (VCF anchor base)."""
    if alt.startswith("<") or alt in ("*", "."):
        return "complex"
    r, a = ref.upper(), alt.upper()
    while len(r) > 1 and len(a) > 1 and r[-1] == a[-1]:
        r, a = r[:-1], a[:-1]
    while r and a and r[0] == a[0]:
        r, a = r[1:], a[1:]
    if not r and a:
        return "insertion"
    if r and not a:
        return "deletion"
    if len(ref) == len(alt) == 1:
        return "snv"
    if len(r) == len(a) == 1 and len(ref) == len(alt):
        return "snv"
    if len(r) == len(a):
        return "mnv"
    return "complex"


def _parse_info(text: str, numbers: dict) -> dict:
    out: dict = {}
    if text in ("", "."):
        return out
    for item in text.split(";"):
        if not item:
            continue
        if "=" not in item:
            out[item] = True
            continue
        key, val = item.split("=", 1)
        parts = [_scalar(x) for x in val.split(",")]
        out[key] = parts if (len(parts) > 1 or numbers.get(key) in ("A", "R", "G")) else parts[0]
    return out


def _allele_value(v, i: int, n_alt: int, number: str | None):
    """Pick the value of alternate allele ``i`` from a per-allele field (Number=A or R, or undeclared)."""
    if isinstance(v, list):
        if number == "A" or (number not in ("R", "G") and len(v) == n_alt):
            return v[i] if i < len(v) else math.nan
        if number == "R" or len(v) == n_alt + 1:
            return v[i + 1] if i + 1 < len(v) else math.nan
        return math.nan
    return v if n_alt == 1 else math.nan


def _sample_af_dp(fmt: dict, i: int, n_alt: int, numbers: dict) -> tuple[float, float]:
    """Allele frequency and depth of alternate allele ``i`` from one sample's FORMAT dict."""
    def num_list(key):
        raw = fmt.get(key)
        if raw is None or raw in (".", ""):
            return None
        return [_to_float(x) for x in raw.split(",")]

    dp = _to_float(fmt.get("DP"))
    ad = num_list("AD")
    if math.isnan(dp) and ad is not None and len(ad) == n_alt + 1 and not any(map(math.isnan, ad)):
        dp = float(sum(ad))
    if math.isnan(dp) and ("REF_DP" in fmt or "ALT_DP" in fmt):          # iVar
        dp = np.nansum([_to_float(fmt.get("REF_DP")), _to_float(fmt.get("ALT_DP"))])
    if math.isnan(dp) and "RD" in fmt and ad is not None and len(ad) == n_alt:  # VarScan
        dp = _to_float(fmt["RD"]) + float(np.nansum(ad))

    af = math.nan
    for key in _FMT_AF_KEYS:
        if key not in fmt:
            continue
        vals = [_to_float(x) for x in str(fmt[key]).split(",")]
        if all(map(math.isnan, vals)):
            continue
        if len(vals) == 1:
            af = vals[0] if n_alt == 1 else math.nan
        else:
            af = _to_float(_allele_value(vals, i, n_alt, numbers.get(key)))
        if not math.isnan(af):
            break
    if math.isnan(af) and ad is not None:
        if len(ad) == n_alt + 1:                   # Number=R (GATK, bcftools, freebayes)
            tot = float(np.nansum(ad))
            af = ad[i + 1] / tot if tot > 0 else math.nan
        elif len(ad) == n_alt and dp > 0:          # VarScan: AD = alt depth only
            af = ad[i] / dp
    if math.isnan(af) and n_alt == 1 and "ALT_DP" in fmt and dp > 0:
        af = _to_float(fmt["ALT_DP"]) / dp
    return float(af), float(dp)


def read_vcf(path, per_sample: bool = False) -> pd.DataFrame:
    """Read a VCF 4.x file (plain or gzip/bgzip) into a tidy table, one row per ALT allele.

    Parameters
    ----------
    path
        VCF file.
    per_sample
        Return the long per-sample table ``seqid, pos, ref, alt, sample, af, dp`` instead.
        For a VCF without sample columns (e.g. LoFreq), the single "sample" is named after the
        file stem and carries the site-level ``af`` / ``dp``.

    Returns
    -------
    DataFrame
        ``seqid, pos`` (1-based), ``ref, alt, qual`` (NaN for ``'.'``), ``filter``, ``af, dp``,
        ``type`` (``snv``/``mnv``/``insertion``/``deletion``/``complex``) and ``info`` (dict with
        Number=A fields reduced to this allele's value).

    Notes
    -----
    Allele frequency heuristics, first match wins:

    1. INFO ``AF`` (LoFreq, bcftools ``+fill-tags``; freebayes' INFO ``AF`` is a genotype-based
       estimate, not a read fraction).
    2. FORMAT of the **first** sample: ``AF`` (Mutect2, Clair3), ``VAF`` (DeepVariant, medaka),
       ``ALT_FREQ`` (iVar VCF from viralrecon), ``FREQ`` (VarScan, ``"45.2%"`` → 0.452).
    3. FORMAT ``AD``: with Number=R (ref + alts; bcftools, GATK) → ``AD[alt] / sum(AD)``; with one
       value per ALT (VarScan) → ``AD / DP``; iVar ``ALT_DP / (REF_DP + ALT_DP)``.
    4. NaN.

    Depth: INFO ``DP``, else first-sample FORMAT ``DP``, else ``sum(AD)`` (Number=R), else
    ``REF_DP + ALT_DP`` (iVar), else ``RD + AD`` (VarScan). Records whose ALT is ``'.'`` (reference
    calls in gVCFs) are skipped; symbolic (``<DEL>``) and ``*`` alleles are typed ``complex``.
    Multi-allelic records yield one row per ALT with the matching per-allele entries.
    """
    text = _read_text(path)
    info_num: dict[str, str] = {}
    fmt_num: dict[str, str] = {}
    samples: list[str] = []
    rows: list[dict] = []
    long_rows: list[dict] = []
    stem = _stem(path)
    for line in text.splitlines():
        if not line:
            continue
        if line.startswith("##"):
            m = re.match(r"##(INFO|FORMAT)=<ID=([^,>]+).*?Number=([^,>]+)", line)
            if m:
                (info_num if m.group(1) == "INFO" else fmt_num)[m.group(2)] = m.group(3)
            continue
        if line.startswith("#"):
            samples = line.lstrip("#").rstrip("\n").split("\t")[9:]
            continue
        f = line.rstrip("\r\n").split("\t")
        if len(f) < 8:
            f = line.split()
        if len(f) < 8:
            raise ValueError(f"Malformed VCF line (fewer than 8 columns): {line[:80]!r}")
        seqid, pos, _id, ref, alt_s, qual_s, filt, info_s = f[:8]
        alts = [a for a in alt_s.split(",") if a != "."]
        if not alts:
            continue
        n_alt = len(alts)
        info = _parse_info(info_s, info_num)
        fmt_keys = f[8].split(":") if len(f) > 8 else []
        sample_fmts = [dict(zip(fmt_keys, col.split(":"))) for col in f[9:]]
        qual = _to_float(qual_s)
        site_dp = _to_float(info["DP"]) if "DP" in info and not isinstance(info["DP"], list) else math.nan
        for i, alt in enumerate(alts):
            per = [_sample_af_dp(sf, i, n_alt, fmt_num) for sf in sample_fmts]
            af = math.nan
            if "AF" in info:
                af = _to_float(_allele_value(info["AF"], i, n_alt, info_num.get("AF")))
            if math.isnan(af) and per:
                af = per[0][0]
            dp = site_dp if not math.isnan(site_dp) else (per[0][1] if per else math.nan)
            row_info = {k: (_allele_value(v, i, n_alt, "A") if info_num.get(k) == "A" else v)
                        for k, v in info.items()}
            rows.append({"seqid": seqid, "pos": int(pos), "ref": ref, "alt": alt, "qual": qual,
                         "filter": filt, "af": af, "dp": dp, "type": _variant_type(ref, alt),
                         "info": row_info})
            if per_sample:
                if per:
                    for name, (saf, sdp) in zip(samples, per):
                        long_rows.append({"seqid": seqid, "pos": int(pos), "ref": ref, "alt": alt,
                                          "sample": name, "af": saf, "dp": sdp})
                else:
                    long_rows.append({"seqid": seqid, "pos": int(pos), "ref": ref, "alt": alt,
                                      "sample": stem, "af": af, "dp": dp})
    if per_sample:
        out = pd.DataFrame(long_rows, columns=_PER_SAMPLE_COLUMNS)
    else:
        out = pd.DataFrame(rows, columns=_VCF_COLUMNS)
    out["pos"] = out["pos"].astype("int64")
    for c in ("af", "dp") + (() if per_sample else ("qual",)):
        out[c] = out[c].astype(float)
    out.attrs["samples"] = list(samples)
    return out


# ================================================================== coverage
_COV_COLUMNS = ["seqid", "start", "end", "value", "sample"]


def _data_lines(text: str) -> str:
    keep = [ln for ln in text.splitlines()
            if ln.strip() and not ln.startswith(("track", "browser", "#"))]
    return "\n".join(keep)


def read_bedgraph(path, sample: str | None = None) -> pd.DataFrame:
    """Read a bedGraph file (``track``/``browser``/``#`` lines skipped).

    Parameters
    ----------
    path
        bedGraph file, plain or gzip.
    sample
        Sample name; defaults to the file stem.

    Returns
    -------
    DataFrame
        ``seqid, start`` (0-based), ``end`` (exclusive), ``value, sample``. ``attrs["full_coverage"]``
        is ``{sample: bool}``: True when the file contains zero-valued intervals, i.e. it was written
        with zero runs (``bedtools genomecov -bga``), so uncovered positions are genuinely absent
        rather than unreported (see :func:`coverage_windows`).
    """
    body = _data_lines(_read_text(path))
    name = sample if sample is not None else _stem(path)
    if not body:
        out = pd.DataFrame(columns=_COV_COLUMNS)
    else:
        df = pd.read_csv(io.StringIO(body), sep=r"\s+", header=None, usecols=[0, 1, 2, 3],
                         dtype={0: str})
        out = pd.DataFrame({"seqid": df[0].astype(str), "start": df[1].astype("int64"),
                            "end": df[2].astype("int64"), "value": df[3].astype(float), "sample": name})
    out.attrs["full_coverage"] = {name: bool((out["value"] == 0).any())}
    return out


def read_depth(path, samples: list[str] | None = None) -> pd.DataFrame:
    """Read ``samtools depth`` output (``seqid, pos, depth[, depth2, ...]``) into the bedGraph layout.

    Parameters
    ----------
    path
        Depth file, plain or gzip. A ``-H`` header (``#CHROM POS name1 ...``) supplies sample names.
    samples
        Sample names for the depth columns; default: the header, else the file stem (one column)
        or ``<stem>_1``, ``<stem>_2``... .

    Returns
    -------
    DataFrame
        Long table ``seqid, start (= pos - 1), end (= pos), value, sample``. ``attrs["full_coverage"]``
        per sample is True when zero depths are present (``samtools depth -a``/``-aa`` writes
        every position; plain ``samtools depth`` omits zero-depth positions).
    """
    text = _read_text(path)
    header = None
    for ln in text.splitlines():
        if ln.startswith("#"):
            header = ln.lstrip("#").split("\t") if "\t" in ln else ln.lstrip("#").split()
            continue
        if ln.strip():
            break
    body = _data_lines(text)
    if not body:
        return pd.DataFrame(columns=_COV_COLUMNS)
    df = pd.read_csv(io.StringIO(body), sep="\t", header=None, dtype={0: str})
    if df.shape[1] < 3:
        df = pd.read_csv(io.StringIO(body), sep=r"\s+", header=None, dtype={0: str})
    n = df.shape[1] - 2
    if samples is None:
        if header is not None and len(header) == n + 2:
            samples = [h.strip() for h in header[2:]]
        else:
            stem = _stem(path)
            samples = [stem] if n == 1 else [f"{stem}_{k + 1}" for k in range(n)]
    if len(samples) != n:
        raise ValueError(f"{n} depth columns but {len(samples)} sample names")
    pos = df[1].astype("int64").to_numpy()
    parts = [pd.DataFrame({"seqid": df[0].astype(str).to_numpy(), "start": pos - 1, "end": pos,
                           "value": df[k + 2].astype(float).to_numpy(), "sample": s})
             for k, s in enumerate(samples)]
    out = pd.concat(parts, ignore_index=True)
    out.attrs["full_coverage"] = {s: bool((p["value"] == 0).any()) for s, p in zip(samples, parts)}
    return out


def coverage_windows(cov: pd.DataFrame, seqid: str, length: int, window: int = 100,
                     full_coverage: bool | dict | None = None) -> pd.DataFrame:
    """Mean depth per fixed-size window per sample along one sequence.

    Parameters
    ----------
    cov
        Output of :func:`read_bedgraph` / :func:`read_depth` (or a concatenation of them):
        ``seqid, start, end, value[, sample]``.
    seqid
        Sequence to summarise.
    length
        Sequence length (bp); intervals are clipped to ``[0, length)``.
    window
        Window size (bp); the last window may be shorter.
    full_coverage
        Whether the input reports every position of the sequence, so that positions not covered
        by any interval mean depth 0. ``bool`` for all samples or ``{sample: bool}``.

    Returns
    -------
    DataFrame
        ``seqid, sample, window`` (0-based index), ``start, end`` (0-based half-open),
        ``mean_depth, covered_fraction`` (share of window positions present in the input).

    Notes
    -----
    Rule for positions without any interval: they count as **0** when the input declares full
    coverage, otherwise as **NaN** and are left out of the mean (a window with no reported
    position has ``mean_depth`` NaN). Full coverage is taken from ``full_coverage``, else from
    ``cov.attrs["full_coverage"]`` (set by the readers), else inferred per sample: the presence of
    zero-valued intervals means the producer wrote zero runs (``bedtools genomecov -bga``,
    ``samtools depth -a``), whereas sparse outputs (``-bg``, plain ``samtools depth``) never
    contain zeros. Overlapping intervals: the later one wins.
    """
    if window < 1:
        raise ValueError("window must be >= 1")
    length = int(length)
    sub = cov[cov["seqid"].astype(str) == str(seqid)]
    has_sample = "sample" in cov.columns
    sample_names = list(pd.unique(sub["sample"])) if has_sample else [None]
    if has_sample and not sample_names:
        sample_names = list(pd.unique(cov["sample"]))
    declared = full_coverage if full_coverage is not None else cov.attrs.get("full_coverage")
    n_w = max(1, math.ceil(length / window))
    starts = np.arange(n_w) * window
    ends = np.minimum(starts + window, length)
    out = []
    for s in sample_names:
        part = sub[sub["sample"] == s] if has_sample else sub
        if isinstance(declared, dict):
            full = declared.get(s)
        else:
            full = declared
        if full is None:
            full = bool((part["value"] == 0).any())
        depth = np.full(length, 0.0 if full else np.nan)
        st = np.clip(part["start"].to_numpy(dtype=np.int64), 0, length)
        en = np.clip(part["end"].to_numpy(dtype=np.int64), 0, length)
        lens = np.maximum(en - st, 0)
        if lens.sum():
            idx = np.repeat(st, lens) + (np.arange(lens.sum()) - np.repeat(np.cumsum(lens) - lens, lens))
            depth[idx] = np.repeat(part["value"].to_numpy(dtype=float), lens)
        present = np.zeros(length, dtype=bool)
        if lens.sum():
            present[idx] = True
        valid = ~np.isnan(depth)
        sums = np.add.reduceat(np.where(valid, depth, 0.0), starts) if length else np.zeros(n_w)
        cnt = np.add.reduceat(valid.astype(float), starts) if length else np.zeros(n_w)
        pres = np.add.reduceat(present.astype(float), starts) if length else np.zeros(n_w)
        with np.errstate(invalid="ignore", divide="ignore"):
            mean = np.where(cnt > 0, sums / np.where(cnt > 0, cnt, 1), np.nan)
            frac = pres / np.maximum(ends - starts, 1)
        out.append(pd.DataFrame({"seqid": str(seqid), "sample": s, "window": np.arange(n_w),
                                 "start": starts, "end": ends, "mean_depth": mean, "covered_fraction": frac}))
    if not out:
        return pd.DataFrame(columns=["seqid", "sample", "window", "start", "end", "mean_depth",
                                     "covered_fraction"])
    return pd.concat(out, ignore_index=True)


# ================================================================== alignments
_GAP_CHARS = "-.~"
_MISSING_CHARS = "?"


@dataclass
class Alignment:
    """A multiple sequence alignment.

    Attributes
    ----------
    names
        Sequence names, in file order.
    seqs
        Upper-case aligned sequences (gap ``'-'``), all of equal length.
    alphabet
        ``"dna"`` (DNA or RNA) or ``"protein"``; detected when empty.
    annotations
        Format-specific extras, e.g. Stockholm ``SS_cons`` / ``RF`` / ``GF``, FASTA ``descriptions``.
    """

    names: list[str]
    seqs: list[str]
    alphabet: str = ""
    annotations: dict = field(default_factory=dict)

    def __post_init__(self):
        self.names = [str(n) for n in self.names]
        self.seqs = [str(s).upper() for s in self.seqs]
        if len(self.names) != len(self.seqs):
            raise ValueError(f"{len(self.names)} names but {len(self.seqs)} sequences")
        lengths = {len(s) for s in self.seqs}
        if len(lengths) > 1:
            detail = ", ".join(f"{n}={len(s)}" for n, s in zip(self.names, self.seqs))
            raise ValueError(f"Aligned sequences must have equal length; got {detail}")
        if not self.alphabet:
            self.alphabet = _detect_alphabet(self.seqs)

    @property
    def length(self) -> int:
        """Number of alignment columns."""
        return len(self.seqs[0]) if self.seqs else 0

    def __len__(self) -> int:
        return len(self.seqs)

    def to_array(self) -> np.ndarray:
        """``(n_seqs, length)`` ``np.uint8`` array of ASCII codes."""
        if not self.seqs:
            return np.zeros((0, 0), dtype=np.uint8)
        buf = "".join(self.seqs).encode("ascii", errors="replace")
        return np.frombuffer(buf, dtype=np.uint8).reshape(len(self.seqs), self.length).copy()

    def column_stats(self) -> pd.DataFrame:
        """Per-column summary.

        Returns
        -------
        DataFrame
            ``position`` (1-based), ``consensus`` (most frequent residue, ``'-'`` for all-gap
            columns; ties → lowest ASCII code), ``consensus_freq`` (its count / ``n_nongap``),
            ``gap_fraction`` (``-``, ``.``, ``~``), ``entropy`` (Shannon, bits), ``n_nongap``,
            ``n_distinct``.

        Notes
        -----
        Consensus, entropy and ``n_distinct`` use unambiguous residues only: ``?`` and, for DNA,
        ``N`` (``X`` for protein) count as non-gap but are not residues.
        """
        arr = self.to_array()
        n, L = arr.shape
        gap_codes = np.frombuffer(_GAP_CHARS.encode(), dtype=np.uint8)
        missing = _MISSING_CHARS + ("N" if self.alphabet == "dna" else "X")
        miss_codes = np.frombuffer(missing.encode(), dtype=np.uint8)
        gap = np.isin(arr, gap_codes)
        residue = ~gap & ~np.isin(arr, miss_codes)
        n_nongap = (~gap).sum(axis=0)
        codes = np.unique(arr[residue]) if residue.any() else np.zeros(0, dtype=np.uint8)
        counts = (np.stack([((arr == c) & residue).sum(axis=0) for c in codes], axis=1)
                  if codes.size else np.zeros((L, 0), dtype=np.int64))
        n_res = counts.sum(axis=1)
        if codes.size:
            best = counts.argmax(axis=1)
            best_n = counts.max(axis=1)
            cons = np.where(n_res > 0, codes[best], ord("-")).astype(np.uint8)
        else:
            best_n = np.zeros(L, dtype=np.int64)
            cons = np.full(L, ord("-"), dtype=np.uint8)
        with np.errstate(invalid="ignore", divide="ignore"):
            p = counts / np.where(n_res > 0, n_res, 1)[:, None]
            ent = -(np.where(p > 0, p * np.log2(np.where(p > 0, p, 1)), 0.0)).sum(axis=1)
            freq = np.where(n_nongap > 0, best_n / np.where(n_nongap > 0, n_nongap, 1), np.nan)
        ent = np.where(n_res > 0, ent + 0.0, np.nan)
        return pd.DataFrame({
            "position": np.arange(1, L + 1),
            "consensus": [chr(c) for c in cons],
            "consensus_freq": freq.astype(float),
            "gap_fraction": gap.sum(axis=0) / n if n else np.zeros(L),
            "entropy": ent.astype(float),
            "n_nongap": n_nongap.astype("int64"),
            "n_distinct": (counts > 0).sum(axis=1).astype("int64"),
        })

    def subset(self, names) -> Alignment:
        """New alignment with only ``names`` (in the given order); unknown names raise ``KeyError``."""
        index = {n: i for i, n in enumerate(self.names)}
        missing = [n for n in names if n not in index]
        if missing:
            raise KeyError(f"Not in alignment: {missing}")
        return Alignment([n for n in names], [self.seqs[index[n]] for n in names], self.alphabet,
                         dict(self.annotations))


def _detect_alphabet(seqs: list[str]) -> str:
    """``"dna"`` when ≥ 90 % of non-gap, non-missing characters are ``ACGTUN``, else ``"protein"``."""
    chars = re.sub(r"[-.~?*\s]", "", "".join(seqs).upper())
    if not chars:
        return "dna"
    nuc = sum(chars.count(c) for c in "ACGTUN")
    return "dna" if nuc / len(chars) >= 0.9 else "protein"


def _sniff_alignment(text: str) -> str:
    first = next((ln.strip() for ln in text.splitlines() if ln.strip()), "")
    if first.upper().startswith("# STOCKHOLM"):
        return "stockholm"
    if first.upper().startswith("#NEXUS"):
        return "nexus"
    if first.startswith(">"):
        return "fasta"
    if re.match(r"^\d+\s+\d+", first):
        return "phylip"
    if first.upper().startswith("CLUSTAL"):
        raise ValueError("Clustal alignments are not supported; convert to FASTA")
    raise ValueError(f"Cannot detect alignment format from first line {first[:40]!r}")


def _parse_fasta(text: str) -> Alignment:
    names, seqs, descs, cur = [], [], {}, None
    for ln in text.splitlines():
        ln = ln.strip()
        if not ln or ln.startswith(";"):
            continue
        if ln.startswith(">"):
            head = ln[1:].strip().split(None, 1)
            name = head[0] if head else ""
            names.append(name)
            seqs.append([])
            if len(head) > 1:
                descs[name] = head[1]
            cur = seqs[-1]
        elif cur is None:
            raise ValueError("FASTA sequence data before the first '>' header")
        else:
            cur.append(re.sub(r"\s", "", ln))
    out = ["".join(s).replace(".", "-").replace("~", "-") for s in seqs]
    return Alignment(names, out, annotations={"descriptions": descs} if descs else {})


def _phylip_name(line: str, strict: bool) -> tuple[str, str]:
    if strict:
        return line[:10].strip(), re.sub(r"\s", "", line[10:])
    parts = line.strip().split(None, 1)
    return parts[0], re.sub(r"\s", "", parts[1]) if len(parts) > 1 else ""


def _phylip_interleaved(lines, ntax, nchar, strict):
    if len(lines) < ntax:
        return None
    names, seqs = [], []
    for ln in lines[:ntax]:
        n, s = _phylip_name(ln, strict)
        names.append(n)
        seqs.append([s])
    for k, ln in enumerate(lines[ntax:]):
        i = k % ntax
        toks = ln.split()
        if len(toks) > 1 and toks[0] == names[i]:   # some writers repeat names in every block
            toks = toks[1:]
        seqs[i].append("".join(toks))
    return names, ["".join(s) for s in seqs]


def _phylip_sequential(lines, ntax, nchar, strict):
    names, seqs, it = [], [], iter(lines)
    for _ in range(ntax):
        ln = next(it, None)
        if ln is None:
            return None
        n, s = _phylip_name(ln, strict)
        parts = [s]
        total = len(s)
        while total < nchar:
            nxt = next(it, None)
            if nxt is None:
                return None
            chunk = re.sub(r"\s", "", nxt)
            parts.append(chunk)
            total += len(chunk)
        names.append(n)
        seqs.append("".join(parts))
    if next(it, None) is not None:
        return None
    return names, seqs


def _parse_phylip(text: str) -> Alignment:
    lines = text.splitlines()
    while lines and not lines[0].strip():
        lines.pop(0)
    m = re.match(r"^\s*(\d+)\s+(\d+)", lines[0])
    if not m:
        raise ValueError("PHYLIP header must start with '<ntax> <nchar>'")
    ntax, nchar = int(m.group(1)), int(m.group(2))
    body = lines[1:]
    has_blocks = any(not ln.strip() for ln in body[ntax:]) if len(body) > ntax else False
    data = [ln for ln in body if ln.strip()]
    order = (_phylip_interleaved, _phylip_sequential) if has_blocks else (_phylip_sequential, _phylip_interleaved)
    for strict in (False, True):
        for parser in order:
            res = parser(data, ntax, nchar, strict)
            if res and len(res[1]) == ntax and all(len(s) == nchar for s in res[1]):
                names, seqs = res
                return Alignment(names, [s.replace(".", "-") for s in seqs])
    raise ValueError(f"Could not parse PHYLIP alignment as {ntax} sequences of length {nchar} "
                     "(tried relaxed/strict names, sequential/interleaved layouts)")


def _parse_stockholm(text: str) -> Alignment:
    order: list[str] = []
    seqs: dict[str, list[str]] = {}
    gc: dict[str, list[str]] = {}
    gf: dict[str, str] = {}
    for ln in text.splitlines():
        s = ln.strip()
        if not s or s.upper().startswith("# STOCKHOLM"):
            continue
        if s == "//":
            break
        if s.startswith("#=GC"):
            parts = s.split(None, 2)
            if len(parts) == 3 and parts[1] in ("SS_cons", "RF"):
                gc.setdefault(parts[1], []).append(parts[2].strip())
            continue
        if s.startswith("#=GF"):
            parts = s.split(None, 2)
            if len(parts) == 3:
                gf[parts[1]] = (gf[parts[1]] + " " + parts[2]) if parts[1] in gf else parts[2]
            continue
        if s.startswith("#"):
            continue                                # #=GS, #=GR and free comments
        parts = s.split(None, 1)
        if len(parts) < 2:
            continue
        name, seq = parts[0], re.sub(r"\s", "", parts[1])
        if name not in seqs:
            order.append(name)
            seqs[name] = []
        seqs[name].append(seq)
    ann: dict = {k: "".join(v) for k, v in gc.items()}
    if gf:
        ann["GF"] = gf
    out = ["".join(seqs[n]).replace(".", "-").replace("~", "-") for n in order]
    return Alignment(order, out, annotations=ann)


def _parse_nexus(text: str) -> Alignment:
    clean = re.sub(r"\[[^\]]*\]", "", text)
    block = re.search(r"begin\s+(data|characters)\s*;(.*?)\bend(block)?\s*;", clean, flags=re.I | re.S)
    if not block:
        raise ValueError("NEXUS file has no DATA or CHARACTERS block")
    body = block.group(2)
    fmt: dict[str, str] = {}
    fm = re.search(r"\bformat\b(.*?);", body, flags=re.I | re.S)
    if fm:
        for key, val in re.findall(r"(\w+)\s*(?:=\s*(\"[^\"]*\"|'[^']*'|\S+?))?(?=\s|$)", fm.group(1)):
            fmt[key.lower()] = val.strip("'\"") if val else "yes"
    dims = re.search(r"\bnchar\s*=\s*(\d+)", body, flags=re.I)
    nchar = int(dims.group(1)) if dims else None
    interleave = fmt.get("interleave", "no").lower() in ("yes", "true", "")
    mm = re.search(r"\bmatrix\b(.*?);", body, flags=re.I | re.S)
    if not mm:
        raise ValueError("NEXUS DATA block has no MATRIX")
    order: list[str] = []
    seqs: dict[str, str] = {}
    cur = None
    for ln in mm.group(1).splitlines():
        toks = re.findall(r"'(?:[^']|'')*'|\"[^\"]*\"|\S+", ln)
        if not toks:
            continue
        if not interleave and cur is not None and nchar and len(seqs[cur]) < nchar:
            seqs[cur] += "".join(toks)
            continue
        name = toks[0]
        if name[0] in "'\"":
            name = name[1:-1].replace("''", "'")
        if name not in seqs:
            order.append(name)
            seqs[name] = ""
        seqs[name] += "".join(toks[1:])
        cur = name
    gap, missing, match = fmt.get("gap", "-"), fmt.get("missing", "?"), fmt.get("matchchar")
    out = []
    for i, n in enumerate(order):
        s = seqs[n]
        if match and i > 0:
            ref = out[0]
            s = "".join(ref[j] if c == match and j < len(ref) else c for j, c in enumerate(s))
        s = s.replace(gap, "-").replace(missing, "?") if gap != missing else s
        out.append(s.upper())
    dtype = fmt.get("datatype", "").lower()
    alphabet = "protein" if dtype == "protein" else ("dna" if dtype in ("dna", "rna", "nucleotide") else "")
    ann = {"datatype": dtype} if dtype else {}
    return Alignment(order, out, alphabet=alphabet, annotations=ann)


_ALN_PARSERS = {"fasta": _parse_fasta, "phylip": _parse_phylip, "stockholm": _parse_stockholm,
                "nexus": _parse_nexus}


def read_alignment(path, format: str = "auto") -> Alignment:
    """Read a multiple sequence alignment.

    Parameters
    ----------
    path
        Alignment file, plain or gzip.
    format
        ``"fasta"``, ``"phylip"`` (sequential or interleaved, relaxed or strict 10-char names),
        ``"stockholm"`` (first alignment; ``#=GC SS_cons``/``RF`` and ``#=GF`` kept in
        ``annotations``, other ``#=GC``/``#=GR``/``#=GS`` ignored), ``"nexus"`` (DATA/CHARACTERS
        MATRIX; honours FORMAT ``GAP``, ``MISSING``, ``MATCHCHAR``, ``INTERLEAVE``, ``DATATYPE``)
        or ``"auto"``: detected from the first non-blank line (``>``, ``# STOCKHOLM``, ``#NEXUS``,
        ``<int> <int>``).

    Returns
    -------
    Alignment
        Gaps normalised to ``'-'`` (``.`` and ``~`` too, except NEXUS where ``GAP`` is declared).

    Raises
    ------
    ValueError
        Unknown format or sequences of unequal length.
    """
    text = _read_text(path)
    fmt = _sniff_alignment(text) if format == "auto" else format.lower()
    if fmt in ("fa", "fas", "fna", "faa", "aln"):
        fmt = "fasta"
    if fmt in ("phy", "phylip-relaxed", "phylip-sequential", "phylip-interleaved"):
        fmt = "phylip"
    if fmt in ("sto", "stk"):
        fmt = "stockholm"
    if fmt in ("nex", "nxs"):
        fmt = "nexus"
    if fmt not in _ALN_PARSERS:
        raise ValueError(f"Unknown alignment format {format!r}; expected one of {sorted(_ALN_PARSERS)}")
    return _ALN_PARSERS[fmt](text)


# ================================================================== HyPhy
_HYPHY_METHODS = ("FEL", "MEME", "SLAC", "FUBAR", "BUSTED", "aBSREL", "RELAX")
_SITE_METHODS = ("FEL", "MEME", "SLAC", "FUBAR")
_GREEK = {"α": "alpha", "β": "beta", "ω": "omega", "κ": "kappa", "π": "pi", "θ": "theta"}


@dataclass
class HyPhyResult:
    """Parsed HyPhy JSON result.

    Attributes
    ----------
    method
        ``"FEL"``, ``"MEME"``, ``"SLAC"``, ``"FUBAR"``, ``"BUSTED"``, ``"aBSREL"`` or ``"RELAX"``.
    sites
        Site-level table (FEL/MEME/SLAC/FUBAR, also BUSTED evidence ratios when present) or None.
    branches
        Branch-level table (one row per branch per partition) or None.
    tests
        Gene-wide test results with snake_case keys (``pvalue``, ``lrt``, ``k``...).
    tree
        Newick string of the first partition, or None.
    input
        ``file_name``, ``n_sequences``, ``n_sites``, ``n_partitions``, ``trees``.
    raw
        The decoded JSON.
    """

    method: str
    sites: pd.DataFrame | None = None
    branches: pd.DataFrame | None = None
    tests: dict = field(default_factory=dict)
    tree: str | None = None
    input: dict = field(default_factory=dict)
    raw: dict = field(default_factory=dict, repr=False)


def _snake(name: str) -> str:
    """HyPhy header / key → snake_case (``'&beta;<sup>+</sup>'`` → ``beta_plus``,
    ``'Prob[alpha<beta]'`` → ``prob_alpha_lt_beta``, ``'P [dN/dS > 1]'`` → ``p_dn_ds_gt_1``)."""
    s = html.unescape(str(name))
    s = re.sub(r"<sup>\s*\+\s*</sup>", "_plus", s)
    s = re.sub(r"<sup>\s*-\s*</sup>", "_minus", s)
    s = re.sub(r"<[^>]+>", "", s)
    for g, latin in _GREEK.items():
        s = s.replace(g, latin)
    s = s.replace("dN-dS", "dN_minus_dS").replace("p-value", "p_value").replace("P-value", "p_value")
    s = s.replace(">", "_gt_").replace("<", "_lt_").replace("=", "_eq_").replace("+", "_plus")
    s = re.sub(r"^\s*#", "n_", s)
    s = re.sub(r"([a-z])([A-Z][a-z])", r"\1_\2", s)
    s = re.sub(r"[^0-9a-zA-Z]+", "_", s).strip("_").lower()
    return re.sub(r"_+", "_", s)


def _detect_method(js: dict) -> str:
    info = str(js.get("analysis", {}).get("info", "")) if isinstance(js.get("analysis"), dict) else ""
    hits = [(m.start(), meth) for meth in _HYPHY_METHODS
            for m in [re.search(rf"(?<![A-Za-z]){re.escape(meth)}(?![A-Za-z])", info)] if m]
    if hits:
        return min(hits)[1]
    mle = js.get("MLE", {}) if isinstance(js.get("MLE"), dict) else {}
    heads = {_snake(h[0]) for h in mle.get("headers", []) if h}
    content0 = mle.get("content", {}).get("0") if isinstance(mle.get("content"), dict) else None
    tr = {_snake(k) for k in js.get("test results", {})} if isinstance(js.get("test results"), dict) else set()
    battr = js.get("branch attributes", {}).get("0", {}) if isinstance(js.get("branch attributes"), dict) else {}
    bkeys = {k for node in battr.values() if isinstance(node, dict) for k in node}
    if isinstance(content0, dict) and "by-site" in content0:
        return "SLAC"
    if "prob_alpha_lt_beta" in heads:
        return "FUBAR"
    if "beta_plus" in heads:
        return "MEME"
    if "alpha_eq_beta" in heads or {"alpha", "beta", "p_value"} <= heads:
        return "FEL"
    if "relaxation_or_intensification_parameter" in tr or "k_general_descriptive" in {_snake(k) for k in bkeys}:
        return "RELAX"
    if "Corrected P-value" in bkeys or "positive_test_results" in tr:
        return "aBSREL"
    if "Evidence Ratios" in js or "p_value" in tr:
        return "BUSTED"
    raise ValueError("Cannot detect the HyPhy method from this JSON (no analysis.info and no known keys)")


def _partition_ids(d: dict) -> list[str]:
    return sorted(d.keys(), key=lambda k: (0, int(k)) if str(k).isdigit() else (1, str(k)))


def _site_numbers(js: dict, pid: str, n_rows: int, offset: int) -> np.ndarray:
    """1-based alignment codon index: ``data partitions[pid].coverage[0]`` when it matches, else running."""
    dp = js.get("data partitions", {})
    cov = None
    if isinstance(dp, dict) and isinstance(dp.get(pid), dict):
        c = dp[pid].get("coverage")
        if isinstance(c, list) and c and isinstance(c[0], list):
            cov = c[0]
    if cov is not None and len(cov) == n_rows:
        return np.asarray(cov, dtype=np.int64) + 1
    return np.arange(offset + 1, offset + n_rows + 1, dtype=np.int64)


def _site_table(js: dict, method: str, threshold: float) -> pd.DataFrame | None:
    mle = js.get("MLE")
    if not isinstance(mle, dict) or not isinstance(mle.get("content"), dict):
        return None
    headers = [_snake(h[0] if isinstance(h, (list, tuple)) else h) for h in mle.get("headers", [])]
    frames, offset = [], 0
    for pid in _partition_ids(mle["content"]):
        rows = mle["content"][pid]
        if isinstance(rows, dict):                     # SLAC: {"by-site": {"AVERAGED": [...], "RESOLVED": [...]}}
            by_site = rows.get("by-site", {})
            rows = by_site.get("AVERAGED") or by_site.get("RESOLVED") or []
        if not rows:
            continue
        width = len(rows[0])
        cols = headers[:width] + [f"col_{k}" for k in range(len(headers), width)]
        df = pd.DataFrame(rows, columns=cols)
        df = df.loc[:, ~df.columns.duplicated()]
        num = df.apply(pd.to_numeric, errors="coerce")
        num = num.loc[:, num.notna().any(axis=0) | df.isna().all(axis=0)]
        num.insert(0, "partition", int(pid) if str(pid).isdigit() else pid)
        num.insert(0, "site", _site_numbers(js, pid, len(num), offset))
        offset += len(num)
        frames.append(num)
    if not frames:
        return None
    df = pd.concat(frames, ignore_index=True)

    def col(*names):
        for n in names:
            if n in df.columns:
                return df[n].astype(float)
        return pd.Series(np.nan, index=df.index)

    alpha = col("alpha", "ds")
    beta = col("beta_plus", "beta", "dn") if method == "MEME" else col("beta", "dn")
    with np.errstate(divide="ignore", invalid="ignore"):
        omega = np.where(alpha > 0, beta / alpha.where(alpha > 0, 1.0), np.nan)
    df["alpha"] = alpha
    df["beta"] = beta
    df["omega"] = omega
    sel = np.full(len(df), "neutral", dtype=object)
    if method == "FUBAR":
        df["posterior"] = col("prob_alpha_lt_beta")
        df["pvalue"] = np.nan
        neg = col("prob_alpha_gt_beta")
        sel[(neg >= threshold).to_numpy()] = "negative"
        sel[(df["posterior"] >= threshold).to_numpy()] = "positive"
    elif method == "SLAC":
        p_pos, p_neg = col("p_dn_ds_gt_1"), col("p_dn_ds_lt_1")
        df["pvalue"] = np.fmin(p_pos, p_neg)
        df["posterior"] = np.nan
        sel[(p_neg <= threshold).to_numpy()] = "negative"
        sel[(p_pos <= threshold).to_numpy()] = "positive"
    else:
        df["pvalue"] = col("p_value")
        df["posterior"] = np.nan
        sig = (df["pvalue"] <= threshold).to_numpy()
        if method == "MEME":                          # MEME tests episodic positive selection only
            sel[sig] = "positive"
        else:
            sel[sig & (beta > alpha).to_numpy()] = "positive"
            sel[sig & (beta < alpha).to_numpy()] = "negative"
    df["selection"] = sel
    first = ["site", "partition", "alpha", "beta", "omega", "pvalue", "posterior", "selection"]
    rest = [c for c in df.columns if c not in first and c != "p_value"]
    return df[first + rest]


def _rate_classes(v) -> list[tuple[float, float]] | None:
    """aBSREL ``Rate Distributions`` → ``[(omega, weight), ...]`` (list of pairs or dict of dicts)."""
    if isinstance(v, list):
        out = []
        for item in v:
            if isinstance(item, (list, tuple)) and len(item) >= 2:
                out.append((_to_float(item[0]), _to_float(item[1])))
        return out or None
    if isinstance(v, dict):
        out = []
        for k in _partition_ids(v):
            d = v[k]
            if isinstance(d, dict):
                out.append((_to_float(d.get("omega")), _to_float(d.get("proportion", d.get("weight")))))
        return out or None
    return None


def _branch_table(js: dict, method: str, threshold: float | None, tests: dict) -> pd.DataFrame | None:
    battr = js.get("branch attributes")
    if not isinstance(battr, dict):
        return None
    tested = js.get("tested", {}) if isinstance(js.get("tested"), dict) else {}
    rows = []
    for pid in _partition_ids({k: v for k, v in battr.items() if k != "attributes"}):
        nodes = battr[pid]
        if not isinstance(nodes, dict):
            continue
        tested_p = tested.get(pid, {}) if isinstance(tested.get(pid), dict) else {}
        for node, attrs in nodes.items():
            if not isinstance(attrs, dict):
                continue
            row: dict = {"branch": node, "partition": int(pid) if str(pid).isdigit() else pid}
            if node in tested_p:
                row["group"] = tested_p[node]
            for k, v in attrs.items():
                if k == "Rate Distributions":
                    rc = _rate_classes(v)
                    row["omega_classes"] = rc
                    if rc:
                        row["omega_max"] = max(o for o, _ in rc)
                        row["weight_omega_max"] = max(rc, key=lambda t: t[0])[1]
                    continue
                key = _snake(k)
                if key in ("original_name",):
                    row[key] = v
                elif isinstance(v, (int, float)) and not isinstance(v, bool):
                    row[key] = float(v)
                elif isinstance(v, str) and key in ("group", "branch_set"):
                    row[key] = v
            rows.append(row)
    if not rows:
        return None
    df = pd.DataFrame(rows)
    ren = {"corrected_p_value": "pvalue_corrected", "uncorrected_p_value": "pvalue_uncorrected",
           "baseline_mg94xrev_omega_ratio": "baseline_omega", "k_general_descriptive": "k"}
    df = df.rename(columns={k: v for k, v in ren.items() if k in df.columns})
    if method == "aBSREL" and "pvalue_corrected" in df.columns:
        thr = threshold if threshold is not None else _to_float(tests.get("p_value_threshold"))
        thr = 0.05 if math.isnan(thr) else thr
        df["selected"] = df["pvalue_corrected"] <= thr
    return df


def _tests(js: dict, method: str) -> dict:
    tr = js.get("test results", {})
    out: dict = {}
    if isinstance(tr, dict):
        for k, v in tr.items():
            key = _snake(k)
            out[key] = v
        if "p_value" in out:
            out["pvalue"] = out.pop("p_value")
        if "relaxation_or_intensification_parameter" in out:
            out["k"] = out["relaxation_or_intensification_parameter"]
    fits = js.get("fits", {}) if isinstance(js.get("fits"), dict) else {}
    if method == "RELAX" and "k" not in out:
        for fit in fits.values():
            if isinstance(fit, dict):
                for key in ("K", "k", "relaxation or intensification parameter"):
                    if key in fit:
                        out["k"] = fit[key]
    rd: dict = {}
    for fname, fit in fits.items():
        if isinstance(fit, dict) and isinstance(fit.get("Rate Distributions"), dict):
            dist = {}
            for grp, val in fit["Rate Distributions"].items():
                rc = _rate_classes(val)
                if rc:
                    dist[grp] = rc
            if dist:
                rd[fname] = dist
    if rd:
        out["rate_distributions"] = rd
    if method in ("BUSTED", "RELAX"):
        for fname, fit in fits.items():
            if isinstance(fit, dict) and "Log Likelihood" in fit:
                out.setdefault("log_likelihood", {})[fname] = fit["Log Likelihood"]
    return out


def _busted_sites(js: dict) -> pd.DataFrame | None:
    """BUSTED per-site evidence ratios (``Evidence Ratios``: ``{model: {"0": [[...per site...]]}}``)."""
    er = js.get("Evidence Ratios")
    if not isinstance(er, dict) or not er:
        return None
    cols: dict[str, np.ndarray] = {}
    for model, parts in er.items():
        if isinstance(parts, dict) and "0" in parts:
            vals = parts["0"]
            if vals and isinstance(vals[0], list):
                vals = vals[0]
            cols[f"er_{_snake(model)}"] = np.asarray([_to_float(x) for x in vals])
        elif isinstance(parts, list):
            vals = parts[0] if parts and isinstance(parts[0], list) else parts
            cols[f"er_{_snake(model)}"] = np.asarray([_to_float(x) for x in vals])
    if not cols:
        return None
    n = max(len(v) for v in cols.values())
    df = pd.DataFrame({"site": np.arange(1, n + 1), "partition": 0})
    for k, v in cols.items():
        df[k] = np.pad(v.astype(float), (0, n - len(v)), constant_values=np.nan)
    return df


def read_hyphy(path, threshold: float | None = None, method: str | None = None) -> HyPhyResult:
    """Read a HyPhy (2.5.x) JSON result file.

    Parameters
    ----------
    path
        ``*.json`` written by ``hyphy fel|meme|slac|fubar|busted|absrel|relax`` (plain or gzip).
    threshold
        Significance cut-off for ``sites.selection``: p ≤ threshold for FEL/MEME/SLAC (default 0.1),
        posterior ≥ threshold for FUBAR (default 0.9). For aBSREL it applies to the corrected
        branch p-value (default: the file's ``P-value threshold``, else 0.05).
    method
        Force the method instead of detecting it.

    Returns
    -------
    HyPhyResult

    Notes
    -----
    Method detection: the earliest method name in ``analysis.info``; otherwise key heuristics
    (SLAC ``MLE.content["0"]["by-site"]``, FUBAR ``Prob[alpha<beta]`` header, MEME ``β+`` header,
    FEL ``alpha=beta`` header, RELAX K in ``test results``, aBSREL ``Corrected P-value`` branch
    attribute, BUSTED ``Evidence Ratios``).

    Site columns are mapped by **header name** after normalisation with HTML entities/tags
    removed and snake_case (``&beta;<sup>+</sup>`` → ``beta_plus``, ``p-value`` → ``p_value``):

    ======  ===================  =================  ======================================
    method  alpha                beta               pvalue / posterior
    ======  ===================  =================  ======================================
    FEL     ``alpha``            ``beta``           ``p-value``
    MEME    ``alpha``            ``β+`` (``beta``)  ``p-value``
    SLAC    ``dS``               ``dN``             min(``P [dN/dS > 1]``, ``P [dN/dS < 1]``)
    FUBAR   ``alpha``            ``beta``           posterior = ``Prob[alpha<beta]``
    ======  ===================  =================  ======================================

    ``omega = beta / alpha`` where ``alpha > 0`` (else NaN). ``selection``: FEL positive/negative
    by the sign of ``beta - alpha`` among significant sites; MEME positive only; SLAC positive if
    ``P [dN/dS > 1]`` ≤ threshold, negative if ``P [dN/dS < 1]`` ≤ threshold; FUBAR positive if
    ``Prob[alpha<beta]`` ≥ threshold, negative if ``Prob[alpha>beta]`` ≥ threshold. Every other
    numeric MLE column is kept under its snake_case name. SLAC uses the ``AVERAGED`` by-site
    table (``RESOLVED`` as fallback). ``site`` is the alignment codon index from
    ``data partitions[p].coverage`` when available, else a running 1-based index.

    Branch table (``branch attributes[partition][node]``): every numeric attribute in snake_case,
    plus ``group`` from ``tested`` (RELAX Test/Reference, BUSTED test/background), aBSREL
    ``omega_classes`` (list of ``(omega, weight)``), ``omega_max``, ``pvalue_corrected``,
    ``pvalue_uncorrected``, ``baseline_omega`` and ``selected``; RELAX ``k``.

    ``tests``: ``test results`` in snake_case (``pvalue``, ``lrt``; RELAX ``k``), the fitted
    ``rate_distributions`` per model and, for BUSTED/RELAX, ``log_likelihood`` per model.
    """
    js = json.loads(_read_text(path))
    meth = method or _detect_method(js)
    canon = {m.lower(): m for m in _HYPHY_METHODS}
    meth = canon.get(meth.lower(), meth)
    thr = threshold if threshold is not None else (0.9 if meth == "FUBAR" else 0.1)
    tests = _tests(js, meth)
    sites = _site_table(js, meth, thr) if meth in _SITE_METHODS else None
    if meth == "BUSTED":
        sites = _busted_sites(js)
    branches = _branch_table(js, meth, threshold if meth == "aBSREL" else None, tests)

    inp = js.get("input", {}) if isinstance(js.get("input"), dict) else {}
    trees = inp.get("trees")
    if isinstance(trees, dict):
        trees = {k: trees[k] for k in _partition_ids(trees)}
    elif isinstance(inp.get("tree string"), str):
        trees = {"0": inp["tree string"]}
    elif isinstance(trees, str):
        trees = {"0": trees}
    else:
        trees = {}
    tree = next(iter(trees.values()), None)
    input_info = {
        "file_name": inp.get("file name"),
        "n_sequences": inp.get("number of sequences"),
        "n_sites": inp.get("number of sites"),
        "n_partitions": inp.get("partition count", len(trees) or None),
        "trees": trees,
    }
    return HyPhyResult(method=meth, sites=sites, branches=branches, tests=tests, tree=tree,
                       input=input_info, raw=js)
