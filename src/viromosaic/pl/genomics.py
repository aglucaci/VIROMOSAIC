"""Genome browser and multiple-sequence-alignment views."""
from __future__ import annotations

import re

import numpy as np
import pandas as pd

from ..data.mosaic import MosaicData
from ._common import clean_kwargs, provenance_rows
from .figure import Figure

#: Functional classes inferred from annotation product text (first match wins).
GENE_CLASSES = [
    ("Structural", "#0072B2", r"capsid|tail|portal|head|baseplate|fib(er|re)|coat|envelope|spike|glycoprotein|matrix|"
                              r"nucleocapsid|virion|neck|tape measure|scaffold|structural"),
    ("Replication", "#E69F00", r"polymerase|helicase|primase|replicat|rdrp|ligase|exonuclease|endonuclease|"
                               r"recombinase|ssb|single[- ]strand|dna[- ]binding|terminase|methyltransferase|nuclease"),
    ("Lysis / lysogeny", "#CC79A7", r"lysin|holin|endolysin|spanin|lysozyme|integrase|repressor|excisionase|"
                                    r"anti-?repressor|cro\b|ci\b"),
    ("Auxiliary", "#009E73", r"auxiliary|amg|psb[ad]|phoh|cobs|mazg|nrd|thy|pets|ptox|hli|talc|"
                             r"glycosyltransferase|toxin|virulence|resistance"),
]
UNKNOWN = ("Unknown", "#BDBDBD")
OTHER = ("Other function", "#56B4E9")


def classify_product(product) -> tuple[str, str]:
    if product is None or (isinstance(product, float) and np.isnan(product)):
        return UNKNOWN
    s = str(product).lower()
    if re.search(r"hypothetical|unknown|uncharacteri[sz]ed|duf\d|^\s*$|^protein$", s):
        return UNKNOWN
    for name, color, pat in GENE_CLASSES:
        if re.search(pat, s):
            return name, color
    return OTHER


def _gc_windows(seq: str, window: int):
    n = len(seq)
    starts = np.arange(0, n, window)
    gc, skew = [], []
    for a in starts:
        w = seq[a:a + window]
        g, c = w.count("G"), w.count("C")
        at = w.count("A") + w.count("T") + w.count("U")
        gc.append((g + c) / max(g + c + at, 1))
        skew.append((g - c) / max(g + c, 1))
    return starts, np.array(gc, np.float32), np.array(skew, np.float32)


def genome(data: MosaicData, *, feature: str, window: int | None = None, samples=None, selection: str | None = None,
           layout: str = "linear", title: str | None = None, height: int = 460) -> Figure:
    """Genome browser for one viral sequence: gene arrows coloured by inferred function,
    GC content and skew, per-sample coverage (selection-linked), variants (allele frequency
    lollipops) and site-level selection from HyPhy. Tracks without data are omitted."""
    kw = clean_kwargs(locals())
    feature = str(feature)
    seq = data.genomes.get(feature) if data.genomes else None
    length = len(seq) if seq else None
    if length is None and "sequence_length" in data.features.columns and feature in data.features.index:
        v = data.features.at[feature, "sequence_length"]
        length = int(v) if pd.notna(v) else None
    genes = []
    ann = data.annotations
    if ann is not None and len(ann):
        sub = ann[(ann["seqid"].astype(str) == feature) & ann["type"].isin(["CDS", "gene", "tRNA", "mRNA"])]
        if (sub["type"] == "CDS").any():
            sub = sub[sub["type"] != "gene"]
        for r in sub.itertuples():
            prod = getattr(r, "product", None) or getattr(r, "Name", None)
            cls, col = classify_product(prod)
            if r.type == "tRNA":
                cls, col = "tRNA", "#882255"
            genes.append({"start": int(r.start), "end": int(r.end), "strand": r.strand, "name": r.ID or r.Name or "",
                          "product": None if prod is None or (isinstance(prod, float) and np.isnan(prod)) else str(prod),
                          "category": cls, "color": col})
        if length is None and genes:
            length = max(g["end"] for g in genes)
    if length is None:
        raise ValueError(f"no sequence length for {feature!r}: add genomes (FASTA), annotations or sequence_length")
    window = window or max(50, int(round(length / 400 / 10)) * 10 or 50)
    tracks, notes = [], []
    gc = None
    if seq:
        starts, g, skew = _gc_windows(seq, window)
        gc = {"starts": starts.astype(np.int32), "gc": g, "skew": skew, "mean": float(np.mean(g))}
    cov = None
    if getattr(data, "coverage", None) is not None and len(data.coverage):
        C = data.coverage[data.coverage["seqid"].astype(str) == feature]
        if samples is not None:
            C = C[C["sample"].astype(str).isin([str(s) for s in samples])]
        if len(C):
            nb = int(np.ceil(length / window))
            names = sorted(C["sample"].astype(str).unique())
            M = np.full((len(names), nb), np.nan, np.float32)
            for k, (sname, d) in enumerate(C.groupby(C["sample"].astype(str))):
                acc = np.zeros(nb)
                cnt = np.zeros(nb)
                for a, b, v in zip(d["start"].to_numpy(), d["end"].to_numpy(), d["value"].to_numpy(float)):
                    a, b = max(0, int(a)), min(length, int(b))
                    if b <= a:
                        continue
                    wa, wb = a // window, (b - 1) // window
                    for w in range(wa, wb + 1):
                        lo, hi = max(a, w * window), min(b, (w + 1) * window)
                        acc[w] += v * (hi - lo)
                        cnt[w] += hi - lo
                with np.errstate(invalid="ignore", divide="ignore"):
                    M[names.index(sname)] = np.where(cnt > 0, acc / cnt, np.nan)
            cov = {"samples": names, "values": M, "window": window}
            notes.append("Coverage: windows without any reported interval are blank (not zero) unless the input lists zero runs.")
    var = None
    if getattr(data, "variants", None) is not None and len(data.variants):
        V = data.variants[data.variants["seqid"].astype(str) == feature]
        if samples is not None and "sample" in V.columns:
            V = V[V["sample"].astype(str).isin([str(s) for s in samples])]
        if len(V):
            var = {"pos": V["pos"].to_numpy(np.int32), "af": pd.to_numeric(V.get("af"), errors="coerce").to_numpy(np.float32),
                   "label": (V["ref"].astype(str) + ">" + V["alt"].astype(str)).tolist(),
                   "type": V.get("type", pd.Series("snv", index=V.index)).astype(str).tolist(),
                   "sample": V["sample"].astype(str).tolist() if "sample" in V.columns else None}
    sel = None
    sels = getattr(data, "selection", {}) or {}
    use = [selection] if selection else [k for k, r in sels.items() if str(r.get("seqid")) == feature]
    for k in use:
        r = sels.get(k)
        if r is None or r.get("sites") is None:
            continue
        S = r["sites"]
        off = int(r.get("offset") or 1)
        frame = 3 if r.get("codon", True) else 1
        stat = "posterior" if "posterior" in S.columns and S["posterior"].notna().any() else "pvalue"
        val = S[stat].to_numpy(float)
        score = val if stat == "posterior" else -np.log10(np.clip(val, 1e-12, 1))
        sel = {"name": k, "method": r.get("method"), "pos": (off + (S["site"].to_numpy(int) - 1) * frame).astype(np.int32),
               "site": S["site"].to_numpy(np.int32), "score": score.astype(np.float32),
               "omega": pd.to_numeric(S.get("omega"), errors="coerce").to_numpy(np.float32) if "omega" in S.columns else None,
               "cls": S["selection"].astype(str).tolist() if "selection" in S.columns else None,
               "score_label": "posterior P(β>α)" if stat == "posterior" else "−log10 p", "gene": r.get("gene")}
        break
    circular = bool(layout == "circular" or (feature in data.features.index and "is_circular" in data.features.columns
                                             and data.features.at[feature, "is_circular"] is True and layout == "auto"))
    meta = data.features.loc[feature].to_dict() if feature in data.features.index else {}
    cls_used = sorted({g["category"] for g in genes})
    palette = {n: c for n, c, _ in GENE_CLASSES} | {UNKNOWN[0]: UNKNOWN[1], OTHER[0]: OTHER[1], "tRNA": "#882255"}
    spec = {"view": "genome", "title": title or f"{feature} · {length:,} bp", "height": height,
            "data": {"feature": feature}, "encoding": {"x": "position"},
            "call": {"function": "vm.pl.genome", "kwargs": kw},
            "provenance": provenance_rows(sequence=feature, length=f"{length:,} bp", genes=f"{len(genes)}",
                                          window=f"{window} bp", coverage_samples=len(cov["samples"]) if cov else None,
                                          variants=len(var["pos"]) if var else None,
                                          selection=f"{sel['method']} ({sel['name']})" if sel else None,
                                          gene_function="inferred from annotation product text (keyword rules)" if genes else None),
            "notes": notes}
    payload = {"entity": "feature", "ids": [feature], "length": int(length), "circular": circular, "genes": genes,
               "classes": [{"name": c, "color": palette.get(c, "#999")} for c in cls_used], "gc": gc, "coverage": cov,
               "variants": var, "selection": sel,
               "meta": {k: (None if (isinstance(v, float) and np.isnan(v)) else (v if isinstance(v, (int, float, bool)) else str(v)))
                        for k, v in meta.items()}}
    return Figure(spec, payload)


def alignment(data: MosaicData, *, name: str | None = None, max_sequences: int = 400, selection: str | None = None,
              title: str | None = None, height: int = 480) -> Figure:
    """Multiple sequence alignment with per-column conservation, gaps, information content and
    (optionally) site-level selection. Sequences named like dataset features are linked to them."""
    kw = clean_kwargs(locals())
    als = getattr(data, "alignments", {}) or {}
    if not als:
        raise ValueError("no alignments: data.add_alignment('genes.fasta')")
    name = name or next(iter(als))
    aln = als[name]
    stats = aln.column_stats()
    names = list(aln.names)
    notes = []
    keep = np.arange(len(names))
    if len(names) > max_sequences:
        keep = np.arange(max_sequences)
        notes.append(f"Showing the first {max_sequences} of {len(names):,} sequences (column statistics use all).")
    arr = aln.to_array()[keep]
    alphabet = aln.alphabet
    ent = stats["entropy"].to_numpy(float)
    maxbits = 2.0 if alphabet == "dna" else np.log2(20)
    info = np.clip(maxbits - ent, 0, None) * (1 - stats["gap_fraction"].to_numpy(float))
    sel = None
    sels = getattr(data, "selection", {}) or {}
    key = selection or next((k for k, r in sels.items() if r.get("alignment") == name), None)
    if key and sels.get(key) is not None and sels[key].get("sites") is not None:
        S = sels[key]["sites"]
        frame = 3 if (alphabet == "dna" and sels[key].get("codon", True)) else 1
        stat = "posterior" if "posterior" in S.columns and S["posterior"].notna().any() else "pvalue"
        v = S[stat].to_numpy(float)
        sel = {"name": key, "method": sels[key].get("method"), "site": S["site"].to_numpy(np.int32), "frame": frame,
               "score": (v if stat == "posterior" else -np.log10(np.clip(v, 1e-12, 1))).astype(np.float32),
               "cls": S["selection"].astype(str).tolist() if "selection" in S.columns else None,
               "score_label": "posterior P(β>α)" if stat == "posterior" else "−log10 p"}
    feats = set(map(str, data.features.index))
    spec = {"view": "msa", "title": title or f"Alignment {name}: {len(names):,} × {aln.length:,} ({alphabet})",
            "height": height, "data": {"alignment": name}, "encoding": {"x": "column", "y": "sequence"},
            "call": {"function": "vm.pl.alignment", "kwargs": kw},
            "provenance": provenance_rows(alignment=name, sequences=f"{len(names):,}", columns=f"{aln.length:,}",
                                          alphabet=alphabet, mean_gap_fraction=f"{stats['gap_fraction'].mean():.1%}",
                                          selection=f"{sel['method']} ({sel['name']})" if sel else None),
            "notes": notes}
    payload = {"entity": "feature", "ids": [names[i] for i in keep], "names": [names[i] for i in keep],
               "linked": [names[i] in feats for i in keep], "seqs": arr.astype(np.uint8), "alphabet": alphabet,
               "consensus": "".join(stats["consensus"].astype(str).str[:1]),
               "cons_freq": stats["consensus_freq"].to_numpy(np.float32),
               "gap": stats["gap_fraction"].to_numpy(np.float32), "info": info.astype(np.float32),
               "maxbits": float(maxbits), "selection": sel}
    return Figure(spec, payload)
