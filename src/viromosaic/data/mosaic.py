"""MosaicData: the central multimodal container."""
from __future__ import annotations

import copy as _copy
import datetime as _dt
import os
import re
import warnings
from dataclasses import dataclass, field

import numpy as np
import pandas as pd

from .modality import Modality
from .provenance import Provenance, file_checksum
from .states import ObsState

TAXONOMY_RANKS = ["realm", "kingdom", "phylum", "class", "order", "family", "genus", "species"]


@dataclass
class Selection:
    """A named, reusable set of samples and/or features."""

    name: str
    samples: list[str] = field(default_factory=list)
    features: list[str] = field(default_factory=list)
    description: str = ""
    created: str = field(default_factory=lambda: _dt.datetime.now(_dt.timezone.utc).isoformat(timespec="seconds"))
    query: str = ""                                    #: sample filter active when saved (pandas query)
    filter: list = field(default_factory=list)         #: browser filter state, to restore the filter UI

    def to_dict(self) -> dict:
        return {"name": self.name, "samples": list(self.samples), "features": list(self.features),
                "description": self.description, "created": self.created, "query": self.query,
                "filter": list(self.filter)}

    @classmethod
    def from_dict(cls, d: dict) -> "Selection":
        return cls(name=str(d.get("name", "selection")), samples=[str(x) for x in d.get("samples", [])],
                   features=[str(x) for x in d.get("features", [])], description=d.get("description", "") or "",
                   created=d.get("created") or _dt.datetime.now(_dt.timezone.utc).isoformat(timespec="seconds"),
                   query=d.get("query", "") or "", filter=list(d.get("filter") or []))


@dataclass
class ValidationReport:
    errors: list[str] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)
    info: list[str] = field(default_factory=list)

    @property
    def ok(self) -> bool:
        return not self.errors

    def __repr__(self) -> str:
        lines = [f"ValidationReport: {'OK' if self.ok else 'FAILED'} "
                 f"({len(self.errors)} errors, {len(self.warnings)} warnings)"]
        lines += [f"  ERROR   {m}" for m in self.errors]
        lines += [f"  WARNING {m}" for m in self.warnings]
        lines += [f"  info    {m}" for m in self.info]
        return "\n".join(lines)

    __str__ = __repr__


def _src_info(src) -> dict:
    if isinstance(src, (str, os.PathLike)) and os.path.isfile(src):
        return {"path": os.fspath(src), "checksum": file_checksum(src)}
    if isinstance(src, pd.DataFrame):
        return {"path": "<DataFrame>", "shape": list(src.shape)}
    return {"path": repr(type(src).__name__)}


class MosaicData:
    """Samples, participants, viral features and any number of measurement modalities.

    All optional components may be absent; every method degrades gracefully.
    """

    def __init__(self, samples: pd.DataFrame | None = None, features: pd.DataFrame | None = None,
                 participants: pd.DataFrame | None = None):
        self.samples = _empty("sample_id") if samples is None else samples
        self.features = _empty("feature_id") if features is None else features
        self.participants = _empty("participant_id") if participants is None else participants
        self.modalities: dict[str, Modality] = {}
        self.default_modality: str | None = None
        self.embeddings: dict[str, pd.DataFrame] = {}
        self.distances: dict[str, pd.DataFrame] = {}
        self.phylogenies: dict[str, str] = {}
        self.genomes: dict[str, str] = {}
        self.annotations: pd.DataFrame | None = None
        self.alignments: dict = {}                      #: name -> io.genomics.Alignment
        self.variants: pd.DataFrame | None = None       #: seqid, pos, ref, alt, af, dp, type[, sample]
        self.coverage: pd.DataFrame | None = None       #: seqid, start, end, value, sample
        self.selection: dict = {}                       #: name -> {method, sites, branches, tests, seqid, ...}
        self.associations: dict[str, pd.DataFrame] = {}
        self.selections: dict[str, Selection] = {}
        self.provenance = Provenance()
        self.uns: dict = {}
        self.visualization_settings: dict = {}

    # ------------------------------------------------------------ properties
    @property
    def n_samples(self) -> int:
        return len(self.samples)

    @property
    def n_features(self) -> int:
        return len(self.features)

    @property
    def taxonomy_ranks(self) -> list[str]:
        return [r for r in TAXONOMY_RANKS if r in self.features.columns]

    def modality(self, name: str | None = None) -> Modality:
        name = name or self.default_modality
        if name is None:
            raise ValueError("dataset has no modalities")
        if name not in self.modalities:
            raise KeyError(f"no modality {name!r}; available: {list(self.modalities)}")
        return self.modalities[name]

    # ---------------------------------------------------------------- adding
    def add_modality(self, name: str, matrix, *, feature_type: str = "viral_population",
                     measurement: str = "read_count", sample_map=None, orientation: str = "auto",
                     layer: str = "raw", na_tokens: dict | None = None, var: pd.DataFrame | None = None,
                     make_default: bool | None = None) -> Modality:
        """Attach a measurement layer.

        ``matrix`` may be a path (CSV/TSV/Excel/Parquet), a DataFrame or a :class:`Modality`.
        ``sample_map`` (path, DataFrame or mapping) maps assay ids to sample ids when
        they differ, e.g. proteomics run ids → biological samples.
        """
        import scipy.sparse as sp

        from ..io.tables import orient_matrix, parse_matrix_sparse, read_table

        if name in self.modalities:
            raise ValueError(f"modality {name!r} already exists")
        smap = None
        if sample_map is not None:
            if isinstance(sample_map, dict):
                smap = pd.Series(sample_map)
            elif isinstance(sample_map, pd.Series):
                smap = sample_map
            else:
                t = read_table(sample_map)
                lower = {c.lower(): c for c in t.columns}
                scol = lower.get("sample_id") or t.columns[1]
                acol = next((lower[c] for c in ("assay_id", "run_id", "library_id") if c in lower), t.columns[0])
                smap = pd.Series(t[scol].astype(str).values, index=t[acol].astype(str).values)
        params = dict(name=name, feature_type=feature_type, measurement=measurement, orientation=orientation)
        if isinstance(matrix, Modality):
            mod = matrix
            mod.name = name
            used, guessed = "n/a", False
        else:
            values, states, rows, cols = parse_matrix_sparse(matrix, na_tokens=na_tokens)
            known_samples = set(self.samples.index) | (set(smap.index) if smap is not None else set())
            known_feats = set(self.features.index) if feature_type in ("viral_population",) else set()
            values, states, obs, varn, used, guessed = orient_matrix(
                values, states, rows, cols, orientation=orientation,
                sample_ids=known_samples, feature_ids=known_feats)
            X, S = sp.csr_matrix(values), sp.csr_matrix(states, dtype=np.int8)
            mod = Modality(name, X, obs, varn, states=S, feature_type=feature_type, measurement=measurement,
                           sample_map=smap, var=var, layer=layer)
        if guessed:
            warnings.warn(f"modality {name!r}: no ids matched sample/feature metadata; assumed {used} "
                          f"orientation. Pass orientation= explicitly if this is wrong.", stacklevel=2)
        self.modalities[name] = mod
        if make_default or (make_default is None and self.default_modality is None and mod.is_viral):
            self.default_modality = name
        # register samples / viral features that have no metadata yet
        new_s = mod.sample_ids.difference(self.samples.index)
        if len(self.samples.columns) == 0 and len(new_s):
            self.samples = self.samples.reindex(self.samples.index.append(new_s))
            self.samples.index.name = "sample_id"
        if mod.is_viral:
            new_f = mod.var_names.difference(self.features.index)
            if len(new_f) and len(self.features.columns) == 0:
                self.features = self.features.reindex(self.features.index.append(new_f))
                self.features.index.name = "feature_id"
        self.provenance.record("add_modality", {**params, "orientation_used": used},
                               input=_src_info(matrix), shape=list(mod.shape))
        return mod

    def add_metadata(self, table, entity: str = "sample", key: str | None = None) -> None:
        """Merge a table into samples, participants or features by identifier."""
        from ..io.tables import indexed_table

        if entity not in ("sample", "participant", "feature"):
            raise ValueError("entity must be 'sample', 'participant' or 'feature'")
        df = indexed_table(table, entity, key)
        attr = {"sample": "samples", "participant": "participants", "feature": "features"}[entity]
        cur: pd.DataFrame = getattr(self, attr)
        if len(cur.columns) == 0 and len(cur.index) == 0:
            merged = df
        else:
            idx = cur.index.union(df.index, sort=False)
            merged = cur.reindex(idx)
            for c in df.columns:
                if c in merged.columns:
                    merged[c] = df[c].reindex(idx).combine_first(merged[c])
                else:
                    merged[c] = df[c].reindex(idx)
        merged.index.name = f"{entity}_id"
        unmatched = len(df.index.difference(cur.index)) if len(cur.index) else 0
        setattr(self, attr, merged)
        if entity == "sample" and "collection_date" in merged.columns:
            merged["collection_date"] = pd.to_datetime(merged["collection_date"], errors="coerce")
        self.provenance.record("add_metadata", {"entity": entity, "key": key}, input=_src_info(table),
                               columns=list(df.columns), n_rows=len(df), n_new_ids=unmatched)

    def add_taxonomy(self, table, key: str | None = None) -> None:
        from ..io.tables import parse_taxonomy

        tax = parse_taxonomy(table, key)
        feats = self.features.reindex(self.features.index.union(tax.index, sort=False))
        for c in tax.columns:
            new = tax[c].reindex(feats.index)
            feats[c] = new.combine_first(feats[c]) if c in feats.columns else new
        feats.index.name = "feature_id"
        self.features = feats
        self.provenance.record("add_taxonomy", {"key": key}, input=_src_info(table), ranks=list(tax.columns))

    def add_phylogeny(self, newick, name: str = "default") -> None:
        from ..io.tables import read_newick

        self.phylogenies[name] = read_newick(newick)
        self.provenance.record("add_phylogeny", {"name": name}, input=_src_info(newick))

    def add_genomes(self, fasta) -> None:
        from ..io.tables import read_fasta

        seqs = read_fasta(fasta)
        self.genomes.update(seqs)
        idx = self.features.index.union(pd.Index(list(seqs)), sort=False)
        feats = self.features.reindex(idx)
        s = pd.Series(seqs)
        length = s.str.len()
        gc = s.map(lambda q: (q.count("G") + q.count("C")) / max(len(q) - q.count("N"), 1))
        for col, vals in (("sequence_length", length), ("gc_content", gc)):
            existing = feats[col] if col in feats.columns else pd.Series(np.nan, index=idx)
            feats[col] = existing.combine_first(vals.reindex(idx))
        feats.index.name = "feature_id"
        self.features = feats
        self.provenance.record("add_genomes", {}, input=_src_info(fasta), n_sequences=len(seqs))

    def tree(self, name: str | None = None):
        """A stored phylogeny as a :class:`viromosaic.phylo.Tree`."""
        from ..phylo import read_tree

        if not self.phylogenies:
            raise KeyError("no phylogenies")
        return read_tree(self.phylogenies[name or next(iter(self.phylogenies))])

    def add_alignment(self, src, name: str | None = None) -> str:
        """Attach a multiple sequence alignment (FASTA/PHYLIP/Stockholm/NEXUS path or Alignment)."""
        from ..io.genomics import Alignment, read_alignment

        aln = src if isinstance(src, Alignment) else read_alignment(src)
        name = name or (os.path.splitext(os.path.basename(os.fspath(src)))[0] if not isinstance(src, Alignment) else "alignment")
        self.alignments[name] = aln
        self.provenance.record("add_alignment", {"name": name}, input=_src_info(src), n_sequences=len(aln.names),
                               length=aln.length, alphabet=aln.alphabet)
        return name

    def add_variants(self, vcf, append: bool = True) -> None:
        """Attach variant calls (VCF; one row per sample and ALT allele)."""
        from ..io.genomics import read_vcf

        v = read_vcf(vcf, per_sample=True)
        self.variants = pd.concat([self.variants, v], ignore_index=True) if (append and self.variants is not None) else v
        self.provenance.record("add_variants", {}, input=_src_info(vcf), n_records=len(v))

    def add_coverage(self, path, sample: str | None = None, kind: str = "auto", append: bool = True) -> None:
        """Attach per-position coverage: bedGraph (``bedtools genomecov -bg[a]``) or ``samtools depth``."""
        from ..io.genomics import read_bedgraph, read_depth

        p = os.fspath(path)
        if kind == "auto":
            kind = "bedgraph" if re.search(r"\.(bedgraph|bg|bdg)(\.gz)?$", p, re.I) else "depth"
        c = read_bedgraph(p, sample=sample) if kind == "bedgraph" else read_depth(p, samples=[sample] if sample else None)
        self.coverage = pd.concat([self.coverage, c], ignore_index=True) if (append and self.coverage is not None) else c
        self.provenance.record("add_coverage", {"kind": kind, "sample": sample}, input=_src_info(path), n_intervals=len(c))

    def add_selection(self, hyphy_json, name: str | None = None, *, seqid: str | None = None, gene: str | None = None,
                      offset: int = 1, alignment: str | None = None, codon: bool = True,
                      threshold: float | None = None) -> str:
        """Attach a HyPhy result (FEL, MEME, SLAC, FUBAR, BUSTED, aBSREL, RELAX JSON). ``seqid`` and
        ``offset`` (1-based genome position of codon site 1) place site results on a genome track;
        ``alignment`` links them to a stored alignment."""
        from ..io.genomics import read_hyphy

        r = read_hyphy(hyphy_json, threshold=threshold)
        name = name or f"{r.method}_{gene or os.path.splitext(os.path.basename(os.fspath(hyphy_json)))[0]}"
        self.selection[name] = {"method": r.method, "sites": r.sites, "branches": r.branches, "tests": r.tests,
                                "tree": r.tree, "seqid": seqid, "gene": gene, "offset": offset, "alignment": alignment,
                                "codon": codon}
        n_pos = int((r.sites["selection"] == "positive").sum()) if r.sites is not None and "selection" in r.sites else None
        self.provenance.record("add_selection", {"name": name, "seqid": seqid, "gene": gene, "offset": offset,
                                                 "threshold": threshold}, input=_src_info(hyphy_json), method=r.method,
                               n_positive_sites=n_pos)
        return name

    def add_annotations(self, gff3) -> None:
        from ..io.tables import read_gff3

        self.annotations = read_gff3(gff3)
        counts = self.annotations.groupby("seqid").size()
        if "gene_count" not in self.features.columns:
            self.features["gene_count"] = counts.reindex(self.features.index)
        self.provenance.record("add_annotations", {}, input=_src_info(gff3), n_records=len(self.annotations))

    # ----------------------------------------------------------- selections
    def save_selection(self, name: str, samples=(), features=(), description: str = "", query: str = "") -> Selection:
        sel = Selection(name, [str(s) for s in samples], [str(f) for f in features], description, query=query)
        self.selections[name] = sel
        self.provenance.record("save_selection", {"name": name, "n_samples": len(sel.samples),
                                                  "n_features": len(sel.features)})
        return sel

    def load_selection(self, path_or_obj):
        """Load selection(s) exported from the explorer: a JSON file, a dict, or a list of dicts.
        Returns the Selection (or a list for list input). Bookmarks keep their filter query."""
        import json

        d = path_or_obj
        if isinstance(d, (str, os.PathLike)):
            with open(d) as fh:
                d = json.load(fh)
        items = d if isinstance(d, list) else [d]
        out = []
        for item in items:
            sel = Selection.from_dict(item)
            self.selections[sel.name] = sel
            out.append(sel)
        self.provenance.record("load_selection", {"names": [s.name for s in out]})
        return out if isinstance(d, list) else out[0]

    def apply_selection(self, name: str) -> "MosaicData":
        """Subset to a saved selection, re-applying its filter query first (if any)."""
        sel = self.selections[name]
        base = self.query_samples(sel.query) if sel.query else self
        return base.subset(samples=sel.samples or None, features=sel.features or None)

    # ------------------------------------------------------------ accessors
    def obs_table(self) -> pd.DataFrame:
        """Sample metadata joined with participant metadata (participant columns prefixed if clashing)."""
        s = self.samples.copy()
        if len(self.participants.columns) and "participant_id" in s.columns:
            p = self.participants.copy()
            p.columns = [c if c not in s.columns else f"participant_{c}" for c in p.columns]
            s = s.join(p, on="participant_id")
        return s

    def get_sample_values(self, key: str, layer: str | None = None) -> pd.Series:
        """Resolve ``key`` to one value per sample.

        Looks up, in order: sample/participant metadata columns, ``"detection:<feature>"``
        (1 detected / 0 observed-not-detected / NaN otherwise; ``"detection:<modality>:<feature>"``
        for other modalities), embedding columns (``"pcoa:1"``), and features of any modality
        (``"proteomics:P123"`` or a bare feature id of the default modality).
        """
        obs = self.obs_table()
        if key in obs.columns:
            return obs[key]
        if key.startswith("detection:"):
            return self._detection_vector(key.split(":", 1)[1])
        if ":" in key:
            head, tail = key.split(":", 1)
            if head in self.embeddings:
                emb = self.embeddings[head]
                col = emb.columns[int(tail) - 1] if tail.isdigit() else tail
                return emb[col].reindex(self.samples.index)
            if head in self.modalities:
                return self._feature_vector(head, tail, layer)
        if self.default_modality and key in self.modality().var_names:
            return self._feature_vector(self.default_modality, key, layer)
        raise KeyError(f"cannot resolve {key!r} to a sample-level value")

    def _detection_vector(self, spec: str) -> pd.Series:
        """1 = detected, 0 = observed and not detected, NaN = missing / below detection / not
        assayed. ``spec`` is ``feature`` (default modality) or ``modality:feature``."""
        mname, feat = spec.split(":", 1) if spec.count(":") and spec.split(":", 1)[0] in self.modalities \
            else (self.default_modality, spec)
        mod = self.modality(mname)
        col = mod.aligned(self.samples.index, "raw").columns([mod.var_names.get_loc(feat)])
        v = (col.X.toarray().ravel() > 0).astype(float)
        v[(col.S.toarray().ravel() != 0) | ~col.assayed] = np.nan
        return pd.Series(v, index=self.samples.index, name=f"detection:{spec}")

    def _feature_vector(self, modality: str, feature: str, layer: str | None) -> pd.Series:
        mod = self.modality(modality)
        j = mod.var_names.get_loc(feature)
        v, _ = mod.subset(var=[j]).to_samples(self.samples.index, layer)
        return pd.Series(v[:, 0], index=self.samples.index, name=f"{modality}:{feature}")

    def taxonomy_labels(self, rank: str, features=None) -> pd.Series:
        """Taxon label per feature at ``rank``. Unclassified features stay visible,
        labelled with their deepest classified ancestor, e.g. ``Unclassified Caudoviricetes``."""
        if rank not in self.features.columns:
            raise KeyError(f"rank {rank!r} not in taxonomy; available: {self.taxonomy_ranks}")
        ranks = self.taxonomy_ranks
        upto = ranks[: ranks.index(rank)]

        def clean(s):
            s = s.astype(object)
            return s.where(s.map(lambda v: isinstance(v, str) and v != ""), None)

        lab = clean(self.features[rank])
        anc = pd.Series(None, index=self.features.index, dtype=object)
        for r in upto:  # deepest classified ancestor wins
            a = clean(self.features[r])
            anc = a.where(a.notna(), anc)
        fallback = anc.map(lambda a: f"Unclassified {a}" if isinstance(a, str) and a else "Unclassified")
        full = lab.where(lab.notna(), fallback)
        if features is None:
            return full.rename(rank)
        idx = pd.Index(features).astype(str)
        out = full.reindex(idx).fillna("Unclassified")
        return pd.Series(out.to_numpy(), index=idx, name=rank)

    def aggregate(self, rank: str | None, modality: str | None = None, layer: str | None = None) -> pd.DataFrame:
        """Samples × taxa sums at ``rank`` (``None`` = features). NaN where a sample is
        not assayed or every contributing cell is non-observed. Sparse until the
        (usually small) samples × taxa result."""
        import scipy.sparse as sp

        mod = self.modality(modality)
        A = mod.aligned(self.samples.index, layer)
        if rank is None:
            v, _ = A.to_dense()
            return pd.DataFrame(v, index=self.samples.index, columns=mod.var_names)
        labels = self.taxonomy_labels(rank, mod.var_names)
        codes, uniques = pd.factorize(labels.values)
        G = sp.csr_matrix((np.ones(len(codes)), (np.arange(len(codes)), codes)), shape=(len(codes), len(uniques)))
        summed = (A.X @ G).toarray()
        members = np.asarray(G.sum(axis=0)).ravel()
        nonobs = (A.nonobserved() @ G).toarray()
        nobs = np.where(A.assayed[:, None], members[None, :] - nonobs, 0)
        summed[nobs == 0] = np.nan
        return pd.DataFrame(summed, index=self.samples.index, columns=pd.Index(uniques, name=rank))

    # ---------------------------------------------------------------- subset
    def subset(self, samples=None, features=None) -> "MosaicData":
        """New dataset restricted to ``samples`` and/or (viral) ``features``."""
        new = self.copy()
        if samples is not None:
            keep = pd.Index([str(s) for s in samples])
            keep = new.samples.index.intersection(keep, sort=False) if len(new.samples.index) else keep
            new.samples = new.samples.loc[keep]
            for k, mod in new.modalities.items():
                rows = np.flatnonzero(mod.sample_map.isin(keep).to_numpy())
                new.modalities[k] = mod.subset(obs=rows)
            new.embeddings = {k: e.loc[e.index.intersection(keep, sort=False)] for k, e in new.embeddings.items()}
            new.distances = {k: d.loc[d.index.intersection(keep, sort=False), d.columns.intersection(keep, sort=False)]
                             for k, d in new.distances.items()}
            if "participant_id" in new.samples.columns and len(new.participants):
                new.participants = new.participants.loc[
                    new.participants.index.intersection(new.samples["participant_id"].dropna().astype(str), sort=False)]
        if features is not None:
            keepf = pd.Index([str(f) for f in features])
            new.features = new.features.loc[new.features.index.intersection(keepf, sort=False)]
            for k, mod in new.modalities.items():
                if mod.is_viral:
                    cols = np.flatnonzero(mod.var_names.isin(keepf))
                    new.modalities[k] = mod.subset(var=cols)
        new.provenance.record("subset", {"n_samples": None if samples is None else len(new.samples),
                                         "n_features": None if features is None else len(new.features)})
        return new

    def query_samples(self, expr: str) -> "MosaicData":
        """Subset samples with a pandas query over sample + participant metadata."""
        ids = self.obs_table().query(expr).index
        out = self.subset(samples=ids)
        out.provenance.entries[-1]["params"]["query"] = expr
        return out

    def copy(self) -> "MosaicData":
        new = MosaicData.__new__(MosaicData)
        for k, v in self.__dict__.items():
            if k == "modalities":
                new.modalities = {n: m.copy() for n, m in v.items()}
            elif k == "provenance":
                new.provenance = v.copy()
            elif isinstance(v, pd.DataFrame):
                setattr(new, k, v.copy())
            elif isinstance(v, dict):
                setattr(new, k, {kk: (vv.copy() if isinstance(vv, pd.DataFrame) else _copy.deepcopy(vv))
                                 for kk, vv in v.items()})
            else:
                setattr(new, k, _copy.copy(v))
        return new

    # ------------------------------------------------------------ validation
    def validate(self, strict: bool = False) -> ValidationReport:
        r = ValidationReport()
        if not self.modalities:
            r.errors.append("no modalities: add at least one abundance matrix")
        sids = set(self.samples.index)
        for name, mod in self.modalities.items():
            missing = mod.sample_ids.difference(self.samples.index)
            if len(missing):
                r.errors.append(f"[{name}] {len(missing)} assay sample ids absent from sample metadata, "
                                f"e.g. {list(missing[:3])}")
            not_assayed = len(sids - set(mod.sample_ids))
            if not_assayed:
                r.info.append(f"[{name}] {not_assayed} samples have no assay in this modality (treated as NOT_ASSAYED)")
            if mod.is_viral and len(self.features.columns):
                fm = mod.var_names.difference(self.features.index)
                if len(fm):
                    r.warnings.append(f"[{name}] {len(fm)} features lack catalog metadata, e.g. {list(fm[:3])}")
            X = mod.layer("raw")
            if mod.measurement in ("read_count", "count") and X.nnz:
                if (X.data < 0).any():
                    r.errors.append(f"[{name}] negative values in a count modality")
                elif not np.allclose(X.data, np.round(X.data)):
                    r.warnings.append(f"[{name}] non-integer values in a '{mod.measurement}' modality")
            sc = mod.state_counts()
            nonobs = {k: v for k, v in sc.items() if k not in ("cells", "positive", "observed_zero") and v}
            if nonobs:
                r.info.append(f"[{name}] non-observed cells: {nonobs}")
            if mod.shape[1] and sc["cells"]:
                r.info.append(f"[{name}] {mod.shape[0]} assays × {mod.shape[1]} features, "
                              f"density {sc['positive'] / sc['cells']:.3%}")
            empty = np.asarray((mod.layer("raw") > 0).sum(axis=0)).ravel() == 0
            if empty.any():
                r.warnings.append(f"[{name}] {int(empty.sum())} features never detected")
        if "participant_id" in self.samples.columns and len(self.participants):
            pm = set(self.samples["participant_id"].dropna().astype(str)) - set(self.participants.index)
            if pm:
                r.warnings.append(f"{len(pm)} participant ids in samples lack participant metadata")
        for col, lo, hi in (("latitude", -90, 90), ("longitude", -180, 180)):
            if col in self.samples.columns:
                v = pd.to_numeric(self.samples[col], errors="coerce")
                if ((v < lo) | (v > hi)).any():
                    r.errors.append(f"{col} values outside [{lo}, {hi}]")
        from ..io.tables import newick_tips

        for name, nwk in self.phylogenies.items():
            tips = set(newick_tips(nwk))
            unknown = tips - set(self.features.index) if len(self.features) else set()
            if unknown:
                r.warnings.append(f"phylogeny {name!r}: {len(unknown)} tips are not catalog features")
        for name, emb in self.embeddings.items():
            if len(emb.index.difference(self.samples.index)):
                r.warnings.append(f"embedding {name!r} contains unknown sample ids")
        self.provenance.record("validate", {"strict": strict}, n_errors=len(r.errors), n_warnings=len(r.warnings))
        if strict and r.errors:
            raise ValueError(str(r))
        return r

    # ------------------------------------------------------------------- io
    def write(self, path, **kw) -> None:
        from ..io.workspace import write_workspace

        write_workspace(self, path, **kw)

    def summary(self) -> str:
        lines = [f"MosaicData: {self.n_samples} samples, {self.n_features} viral features, "
                 f"{len(self.participants)} participants"]
        for name, m in self.modalities.items():
            star = "*" if name == self.default_modality else " "
            lines.append(f" {star} {name}: {m.shape[0]} assays × {m.shape[1]} {m.feature_type} "
                         f"({m.measurement}); layers={list(m.layers)}")
        for label, d in (("embeddings", self.embeddings), ("distances", self.distances),
                         ("phylogenies", self.phylogenies), ("associations", self.associations),
                         ("selections", self.selections)):
            if d:
                lines.append(f"   {label}: {', '.join(d)}")
        if self.taxonomy_ranks:
            lines.append(f"   taxonomy ranks: {', '.join(self.taxonomy_ranks)}")
        if len(self.samples.columns):
            cols = list(self.samples.columns)
            lines.append(f"   sample metadata: {', '.join(cols[:12])}{' …' if len(cols) > 12 else ''}")
        return "\n".join(lines)

    __repr__ = summary


def _empty(name: str) -> pd.DataFrame:
    return pd.DataFrame(index=pd.Index([], name=name, dtype=str))
