"""Virus set enrichment: Gene Set Enrichment Analysis (GSEA) adapted to virome data.

In expression GSEA, genes are ranked by how strongly they separate two phenotypes and a
gene *set* (a pathway) is tested for whether its members gather at the top or bottom of
that ranking. Here the ranked units are viral features (vOTUs, taxa) and the sets are groups
of viruses that share a property: pathogen-containing families vs commensal ones,
bacteriophages vs eukaryotic viruses, phages of one bacterial host genus, temperate vs
virulent phages, RNA vs DNA viruses, or any set you define.

Three questions, three entry points:

* :func:`gsea` - is a set enriched in group A vs group B? Groups can be phenotypes within one
  cohort (cases vs controls), whole cohorts against each other, or two visits / sites of the
  same people (``pair_by=``, a paired design). ``strata=`` permutes within cohorts when
  pooling them. :func:`gsea_contrasts` runs every pair (or each vs the rest) at once.
* :func:`score_samples` - a per-sample score for every set (single-sample enrichment), so
  person can be compared with person, and scores can be tested within or between cohorts
  with :func:`compare_scores`, or between two samples with :func:`compare_samples`.
* :func:`virus_sets` - builds sets from feature annotations, including a curated
  family-level pathogen / commensal / phage / plant split.

Missing is not zero: every statistic uses observed cells only. Missing, below-detection and
not-assayed cells never count as absences, and a feature needs ``min_observed`` observed
samples per group to be ranked.
"""
from __future__ import annotations

import math
import warnings
from dataclasses import dataclass, field

import numpy as np
import pandas as pd

from .data.mosaic import MosaicData
from .data.states import ObsState
from .stats import adjust_pvalues

__all__ = ["virus_sets", "set_table", "gsea", "gsea_contrasts", "EnrichmentResult", "score_samples", "SampleScores",
           "compare_scores", "compare_samples", "HUMAN_PATHOGEN_FAMILIES", "HUMAN_COMMENSAL_FAMILIES",
           "PLANT_VIRUS_FAMILIES", "PHAGE_CLASSES"]

# ------------------------------------------------------------------ curated families
#: Families that contain recognised human pathogens. Family level is coarse: most members of
#: some of these families do not infect humans, and Retroviridae hits in metagenomes are often
#: endogenous retroviruses. Curate for your study (pass your own ``sets``).
HUMAN_PATHOGEN_FAMILIES = frozenset({
    "Adenoviridae", "Arenaviridae", "Astroviridae", "Caliciviridae", "Coronaviridae", "Filoviridae", "Flaviviridae",
    "Hantaviridae", "Hepadnaviridae", "Hepeviridae", "Herpesviridae", "Orthoherpesviridae", "Matonaviridae",
    "Nairoviridae", "Orthomyxoviridae", "Papillomaviridae", "Paramyxoviridae", "Parvoviridae", "Peribunyaviridae",
    "Phenuiviridae", "Picornaviridae", "Pneumoviridae", "Polyomaviridae", "Poxviridae", "Reoviridae",
    "Sedoreoviridae", "Retroviridae", "Rhabdoviridae", "Togaviridae",
})
#: Eukaryotic viruses that persist in most healthy people without an established disease
#: (the "commensal" eukaryotic virome).
HUMAN_COMMENSAL_FAMILIES = frozenset({"Anelloviridae", "Redondoviridae"})
#: Plant virus families; in gut and wastewater samples these are usually dietary.
PLANT_VIRUS_FAMILIES = frozenset({
    "Virgaviridae", "Tombusviridae", "Potyviridae", "Secoviridae", "Bromoviridae", "Alphaflexiviridae",
    "Betaflexiviridae", "Solemoviridae", "Closteroviridae", "Geminiviridae", "Nanoviridae", "Tymoviridae",
})
#: Classes made of bacteriophages (or archaeal viruses).
PHAGE_CLASSES = frozenset({"Caudoviricetes", "Leviviricetes", "Malgrandaviricetes", "Faserviricetes",
                           "Tectiliviricetes", "Vinavirales"})
_PHAGE_FAMILIES = frozenset({"Microviridae", "Inoviridae", "Fiersviridae", "Steitzviridae", "Intestiviridae",
                             "Crevaviridae", "Suoliviridae", "Steigviridae", "Tectiviridae", "Corticoviridae",
                             "Plectroviridae", "Cystoviridae", "Duinviridae", "Autographiviridae", "Straboviridae",
                             "Drexlerviridae", "Demerecviridae", "Herelleviridae", "Peduoviridae", "Kyanoviridae",
                             "Zobellviridae", "Casjensviridae", "Salasmaviridae", "Rountreeviridae", "Ackermannviridae",
                             "Chaseviridae", "Schitoviridae", "Guelinviridae", "Mesyanzhinovviridae"})

PATHOGEN_COMMENSAL_RULES = {
    "pathogen families": "family in HUMAN_PATHOGEN_FAMILIES (families containing recognised human pathogens)",
    "commensal eukaryotic": "family in HUMAN_COMMENSAL_FAMILIES (Anelloviridae, Redondoviridae)",
    "bacteriophages": "class in PHAGE_CLASSES, a phage family, or a predicted bacterial host",
    "plant (dietary)": "family in PLANT_VIRUS_FAMILIES",
    "other eukaryotic": "eukaryotic viruses with a family outside the lists above",
    "unclassified": "no family and no phage evidence",
}


def _col(data: MosaicData, name: str, ids) -> pd.Series:
    if name in data.features.columns:
        return data.features[name].reindex(ids)
    return pd.Series(np.nan, index=ids)


def virus_sets(data: MosaicData, by: str = "pathogen_commensal", *, modality: str | None = None,
               min_size: int = 3, max_size: int | None = None, rank: str | None = None) -> dict[str, list[str]]:
    """Virus sets from feature annotations.

    ``by="pathogen_commensal"`` (default) assigns every feature to one of: pathogen families,
    commensal eukaryotic, bacteriophages, plant (dietary), other eukaryotic, unclassified (see
    :data:`PATHOGEN_COMMENSAL_RULES`). Any other ``by`` is a feature column or taxonomy rank
    (``"family"``, ``"host_prediction"``, ``"genome_type"``, ``"lifestyle"``, ``"is_provirus"``)
    and gives one set per value. Sets outside ``[min_size, max_size]`` are dropped.
    """
    ids = data.modality(modality).var_names
    if by == "pathogen_commensal":
        fam = _col(data, rank or "family", ids).astype(object)
        cls = _col(data, "class", ids).astype(object)
        host = _col(data, "host_prediction", ids)
        lab = pd.Series("unclassified", index=ids, dtype=object)
        phage = cls.isin(PHAGE_CLASSES) | fam.isin(_PHAGE_FAMILIES) | host.notna()
        lab[fam.notna()] = "other eukaryotic"
        lab[phage] = "bacteriophages"
        lab[fam.isin(PLANT_VIRUS_FAMILIES)] = "plant (dietary)"
        lab[fam.isin(HUMAN_COMMENSAL_FAMILIES)] = "commensal eukaryotic"
        lab[fam.isin(HUMAN_PATHOGEN_FAMILIES)] = "pathogen families"
        groups = lab
    else:
        if by in data.taxonomy_ranks:
            groups = data.taxonomy_labels(by, ids)
        elif by in data.features.columns:
            groups = data.features[by].reindex(ids)
        else:
            raise KeyError(f"no feature column or taxonomy rank {by!r}")
        groups = groups.dropna().astype(str)
    out = {}
    for name, members in groups.groupby(groups).groups.items():
        m = list(members)
        if len(m) >= min_size and (max_size is None or len(m) <= max_size):
            out[str(name)] = m
    return dict(sorted(out.items(), key=lambda kv: -len(kv[1])))


def set_table(sets: dict, data: MosaicData | None = None) -> pd.DataFrame:
    """One row per set: size, an example of members, and the rule when it is a curated set."""
    rows = [{"set": k, "size": len(v), "examples": ", ".join(map(str, v[:4])) + (" …" if len(v) > 4 else ""),
             "rule": PATHOGEN_COMMENSAL_RULES.get(k)} for k, v in sets.items()]
    return pd.DataFrame(rows)


# ------------------------------------------------------------------- data matrices
COUNT_MEASUREMENTS = ("read_count", "count", "counts", "reads")


def _auto_transform(mod, layer) -> str:
    """CLR for raw read counts (removes depth, at the cost of compositional closure); log for
    values already normalised for depth (RPM, CPM, relative abundance, TPM)."""
    if layer and layer != "raw":
        return "log"
    return "clr" if str(getattr(mod, "measurement", "")).lower() in COUNT_MEASUREMENTS else "log"


def _values(data: MosaicData, modality, layer, transform, pseudocount="auto"):
    """Samples × features dense matrix with NaN where not observed."""
    mod = data.modality(modality)
    if transform == "auto":
        transform = _auto_transform(mod, layer)
    layer = layer or "raw"
    A = mod.aligned(data.samples.index, layer)
    V, st = A.to_dense()
    V = V.astype(np.float64)
    obs = st == 0
    if transform == "detection":
        V = np.where(obs, (V > 0).astype(float), np.nan)
    elif transform == "relative":
        tot = np.nansum(np.where(obs, V, 0), axis=1, keepdims=True)
        V = np.where(obs, V / np.where(tot > 0, tot, 1), np.nan)
    elif transform in ("clr", "log"):
        pos = V[obs & (V > 0)]
        pc = (float(pos.min()) / 2 if pos.size else 1.0) if pseudocount == "auto" else float(pseudocount)
        L = np.where(obs, np.log(np.where(obs, V, 0) + pc), np.nan)
        if transform == "clr":
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", RuntimeWarning)
                L = L - np.nanmean(L, axis=1, keepdims=True)
        V = L
    elif transform != "none":
        raise ValueError("transform must be 'clr', 'log', 'relative', 'detection' or 'none'")
    return V, pd.Index(A.sample_ids), pd.Index(A.var_names), mod.name, layer, transform


# --------------------------------------------------------------- ranking statistics
def _s2n(sumA, sqA, nA, sumB, sqB, nB, min_n):
    """GSEA signal-to-noise (μA − μB) / (σA + σB), σ floored at 0.2·|μ| (GSEA's rule)."""
    with np.errstate(invalid="ignore", divide="ignore"):
        mA, mB = sumA / nA, sumB / nB
        vA = (sqA - nA * mA ** 2) / np.maximum(nA - 1, 1)
        vB = (sqB - nB * mB ** 2) / np.maximum(nB - 1, 1)
        sA = np.maximum(np.sqrt(np.maximum(vA, 0)), 0.2 * np.abs(mA))
        sB = np.maximum(np.sqrt(np.maximum(vB, 0)), 0.2 * np.abs(mB))
        sA = np.where(sA == 0, 0.2, sA)
        sB = np.where(sB == 0, 0.2, sB)
        out = (mA - mB) / (sA + sB)
    return np.where((nA >= min_n) & (nB >= min_n), out, np.nan)


def _diff(sumA, nA, sumB, nB, min_n):
    with np.errstate(invalid="ignore", divide="ignore"):
        out = sumA / nA - sumB / nB
    return np.where((nA >= min_n) & (nB >= min_n), out, np.nan)


def _metric_unpaired(X0, O, labels, metric, min_n):
    """``labels``: (P, n) bool, True = group A. Returns (P, f) metrics."""
    La = labels.astype(np.float64)
    Lb = 1.0 - La
    nA, nB = La @ O, Lb @ O
    sA, sB = La @ X0, Lb @ X0
    if metric == "difference":
        return _diff(sA, nA, sB, nB, min_n)
    X2 = X0 * X0
    return _s2n(sA, La @ X2, nA, sB, Lb @ X2, nB, min_n)


def _metric_paired(D0, OD, signs, metric, min_n):
    """``signs``: (P, m) ±1 per pair. Paired mean difference / sd of differences."""
    n = OD.sum(axis=0)
    s = signs @ D0
    with np.errstate(invalid="ignore", divide="ignore"):
        mean = s / n
        if metric == "difference":
            out = mean
        else:
            sq = (D0 * D0).sum(axis=0)
            sd = np.sqrt(np.maximum((sq - n * mean ** 2) / np.maximum(n - 1, 1), 0))
            sd = np.maximum(sd, 0.2 * np.abs(mean))
            sd = np.where(sd == 0, 0.2, sd)
            out = mean / sd
    return np.where(n >= min_n, out, np.nan)


# ------------------------------------------------------------------- enrichment score
def _es(metric: np.ndarray, members: np.ndarray, weight: float, curve: bool = False):
    """Weighted Kolmogorov-Smirnov running-sum enrichment score (Subramanian et al. 2005).

    ``metric``: per-feature statistic (NaN = not ranked). ``members``: bool mask.
    Returns (ES, leading-edge mask, n ranked members[, running curve, order]).
    """
    ok = np.isfinite(metric)
    idx = np.flatnonzero(ok)
    order = idx[np.argsort(-metric[idx], kind="stable")]
    N = len(order)
    hit = members[order]
    m = int(hit.sum())
    if m == 0 or m == N:
        return (np.nan, np.zeros(len(metric), bool), m) + ((None, order) if curve else ())
    pos = np.flatnonzero(hit)
    w = np.abs(metric[order[pos]]) ** weight
    NR = w.sum()
    if NR == 0:
        w, NR = np.ones(m), float(m)
    ph = np.cumsum(w) / NR
    miss_before = pos - np.arange(m)                       # misses before each hit
    after = ph - miss_before / (N - m)                     # running sum just after each hit
    before = np.concatenate([[0.0], ph[:-1]]) - miss_before / (N - m)
    jmax, jmin = int(np.argmax(after)), int(np.argmin(before))
    es = after[jmax] if abs(after[jmax]) >= abs(before[jmin]) else before[jmin]
    lead = np.zeros(len(metric), bool)
    if es >= 0:
        lead[order[pos[:jmax + 1]]] = True
    else:
        lead[order[pos[jmin:]]] = True
    if not curve:
        return float(es), lead, m
    step = np.where(hit, 0.0, -1.0 / (N - m))
    step[pos] = w / NR
    return float(es), lead, m, np.cumsum(step), order


@dataclass
class EnrichmentResult:
    """Result of :func:`gsea` for one comparison."""
    table: pd.DataFrame
    metric: pd.Series
    sets: dict
    comparison: str
    params: dict = field(default_factory=dict)
    null: dict = field(default_factory=dict)

    def curve(self, name: str) -> dict:
        """Running-sum curve, member positions and ranked metric for plotting one set."""
        mask = self.metric.index.isin(self.sets[name])
        es, lead, m, run, order = _es(self.metric.to_numpy(float), mask, self.params["weight"], curve=True)
        ids = self.metric.index.to_numpy()[order]
        hits = np.flatnonzero(mask[order])
        return {"es": es, "running": run, "ranked_metric": self.metric.to_numpy(float)[order], "ranked_ids": ids,
                "hits": hits, "leading_edge": list(self.metric.index[lead])}

    def __repr__(self):
        top = self.table.head(5)[["set", "size", "NES", "pvalue", "qvalue"]].to_string(index=False)
        return f"EnrichmentResult({self.comparison}, {len(self.table)} sets)\n{top}"


def _groups_mask(obs, groupby, a, b):
    g = obs[groupby]
    ga = g.astype(str) == str(a)
    gb = (g.notna() & ~ga) if b is None else g.astype(str) == str(b)
    return ga.to_numpy(), gb.to_numpy()


def gsea(data: MosaicData, sets: dict, *, groupby: str, a, b=None, modality: str | None = None,
         layer: str | None = None, transform: str = "auto", metric: str = "s2n", pair_by: str | None = None,
         strata: str | None = None, n_perm: int = 1000, weight: float = 1.0, min_observed: int = 3,
         min_set_size: int = 3, random_state: int = 0, key_added: str | None = None) -> EnrichmentResult:
    """Virus set enrichment between group ``a`` and group ``b`` of ``groupby``.

    * Two groups of samples (``b=None``: ``a`` against every other value): within a cohort
      (cases vs controls) or cohort against cohort (``groupby="cohort"``).
    * ``pair_by="participant_id"``: a paired design (the same person in ``a`` and ``b``, e.g.
      two visits or two body sites). Per-person values are averaged when a person has several
      samples in a group; significance comes from random sign flips of the person differences.
    * ``strata="cohort"``: labels are permuted only within each cohort, so cases vs controls
      can be pooled across cohorts without cohort differences driving the result.

    Features are ranked by ``metric`` ("s2n" = GSEA signal-to-noise; "difference" = mean
    difference) of ``transform``-ed values. ``"auto"``: ``"log"`` for measurements already
    normalised for depth (RPM, CPM, relative abundance), ``"clr"`` for raw read counts.
    ``"detection"`` ranks by detection-rate difference. CLR values are relative to each
    sample's other viruses, so a set that rises pushes the rest down (compositional closure):
    with CLR, read NES of other sets as relative changes. Only observed cells count; a feature needs ``min_observed``
    observed samples per group (pairs, when paired) to be ranked. ES is the weighted
    running-sum statistic; NES = ES / mean same-sign permuted ES; ``pvalue`` = permutation p;
    ``qvalue`` = Benjamini-Hochberg across sets.
    """
    rng = np.random.default_rng(random_state)
    X, sids, fids, mod_name, layer, transform = _values(data, modality, layer, transform)
    if transform == "detection" and metric == "s2n":
        metric = "difference"
    obs = data.obs_table().reindex(sids)
    if groupby not in obs.columns:
        raise KeyError(f"sample metadata lacks {groupby!r}")
    ma, mb = _groups_mask(obs, groupby, a, b)
    label = f"{a} vs {'rest' if b is None else b}"
    notes = []
    if pair_by:
        if pair_by not in obs.columns:
            raise KeyError(f"sample metadata lacks {pair_by!r}")
        who = obs[pair_by].astype(object)
        persons = sorted(set(who[ma].dropna()) & set(who[mb].dropna()), key=str)
        if len(persons) < 3:
            raise ValueError(f"only {len(persons)} {pair_by} values have samples in both groups")
        def avg(mask, p):
            rows = np.flatnonzero(mask & (who.to_numpy() == p))
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", RuntimeWarning)
                return np.nanmean(X[rows], axis=0)
        D = np.vstack([avg(ma, p) - avg(mb, p) for p in persons])
        OD = np.isfinite(D)
        D0 = np.where(OD, D, 0.0)
        real = _metric_paired(D0, OD.astype(float), np.ones((1, len(persons))), metric, min_observed)[0]
        n_distinct = 2.0 ** len(persons)
        design = f"paired by {pair_by} ({len(persons)} pairs)"

        def perm_batch(k):
            return _metric_paired(D0, OD.astype(float), rng.choice([-1.0, 1.0], size=(k, len(persons))), metric,
                                  min_observed)
        nA, nB = len(persons), len(persons)
    else:
        keep = ma | mb
        if ma.sum() < 2 or mb.sum() < 2:
            raise ValueError(f"need at least 2 samples per group; got {int(ma.sum())} and {int(mb.sum())}")
        Xk = X[keep]
        O = np.isfinite(Xk).astype(float)
        X0 = np.where(O > 0, Xk, 0.0)
        lab = ma[keep]
        st = obs[strata].astype(str).to_numpy()[keep] if strata else np.zeros(keep.sum(), dtype=object)
        real = _metric_unpaired(X0, O, lab[None, :], metric, min_observed)[0]
        n_distinct = float(np.prod([math.comb(int((st == s).sum()), int(lab[st == s].sum())) for s in np.unique(st)]))
        levels = [np.flatnonzero(st == s) for s in np.unique(st)]
        design = f"{int(lab.sum())} vs {int((~lab).sum())} samples" + (f", permuted within {strata}" if strata else "")

        def perm_batch(k):
            L = np.empty((k, len(lab)), bool)
            for r in range(k):
                perm = lab.copy()
                for ix in levels:
                    perm[ix] = rng.permutation(lab[ix])
                L[r] = perm
            return _metric_unpaired(X0, O, L, metric, min_observed)
        nA, nB = int(lab.sum()), int((~lab).sum())
    if transform == "clr":
        notes.append("CLR values are compositional: a set that rises lowers the others, so opposite-signed NES "
                     "for other sets can be a consequence rather than a separate effect.")
    if n_distinct < n_perm:
        notes.append(f"Only {int(n_distinct)} distinct relabellings exist; p-values cannot go below "
                     f"{1 / n_distinct:.3g}.")
        warnings.warn(notes[-1], stacklevel=2)
    masks = {k: fids.isin(v) for k, v in sets.items()}
    names = [k for k, msk in masks.items() if np.isfinite(real[msk]).sum() >= min_set_size]
    skipped = [k for k in masks if k not in names]
    real_es, lead, sizes = {}, {}, {}
    for k in names:
        es, le, m = _es(real, masks[k], weight)
        real_es[k], lead[k], sizes[k] = es, le, m
    null = {k: [] for k in names}
    done = 0
    while done < n_perm:
        k_ = min(200, n_perm - done)
        Mp = perm_batch(k_)
        for row in Mp:
            for k in names:
                null[k].append(_es(row, masks[k], weight)[0])
        done += k_
    rows = []
    for k in names:
        es = real_es[k]
        nl = np.asarray(null[k], float)
        nl = nl[np.isfinite(nl)]
        same = nl[nl >= 0] if es >= 0 else nl[nl < 0]
        denom = abs(same.mean()) if len(same) else np.nan
        nes = es / denom if denom and np.isfinite(denom) else np.nan
        p = ((np.sum(same >= es) if es >= 0 else np.sum(same <= es)) + 1) / (len(same) + 1)
        le_ids = list(fids[lead[k]])
        rows.append({"set": k, "size": len(sets[k]), "size_ranked": sizes[k], "ES": es, "NES": nes, "pvalue": p,
                     "leading_edge_n": len(le_ids), "leading_edge": le_ids})
    tab = pd.DataFrame(rows)
    if len(tab):
        tab["qvalue"] = adjust_pvalues(tab["pvalue"].to_numpy())
        tab["direction"] = np.where(tab["NES"] > 0, f"higher in {a}", f"higher in {'rest' if b is None else b}")
        tab = tab.sort_values(["qvalue", "pvalue", "NES"], key=lambda s: s.abs() if s.name == "NES" else s,
                              ascending=[True, True, False]).reset_index(drop=True)
        tab = tab[["set", "size", "size_ranked", "NES", "ES", "pvalue", "qvalue", "direction", "leading_edge_n",
                   "leading_edge"]]
    ranked = int(np.isfinite(real).sum())
    params = {"groupby": groupby, "a": a, "b": b, "modality": mod_name, "layer": layer, "transform": transform,
              "metric": metric, "pair_by": pair_by, "strata": strata, "n_perm": n_perm, "weight": weight,
              "min_observed": min_observed, "random_state": random_state, "design": design,
              "features_ranked": ranked, "features_total": len(fids), "n_a": nA, "n_b": nB,
              "skipped_sets": skipped, "notes": notes}
    res = EnrichmentResult(tab, pd.Series(real, index=fids, name=f"{metric} ({label})"), sets, label, params,
                           {k: np.asarray(v, np.float32) for k, v in null.items()})
    key = key_added or f"gsea:{groupby}:{label}"
    data.uns.setdefault("enrichment", {})[key] = res
    data.provenance.record("enrich.gsea", {k: v for k, v in params.items() if k not in ("skipped_sets", "notes")},
                           summary=f"{len(names)} sets tested, {ranked:,} of {len(fids):,} features ranked")
    return res


def gsea_contrasts(data: MosaicData, sets: dict, *, groupby: str, contrasts="pairs", **kwargs) -> pd.DataFrame:
    """Run :func:`gsea` for several comparisons of ``groupby`` and stack the tables.

    ``contrasts``: ``"pairs"`` (every group against every other: cohort vs cohort),
    ``"one_vs_rest"`` (each group against all others) or a list of ``(a, b)`` tuples.
    BH q-values are recomputed over all comparisons × sets (column ``qvalue_all``).
    """
    levels = sorted(data.obs_table()[groupby].dropna().astype(str).unique())
    if contrasts == "pairs":
        pairs = [(x, y) for i, x in enumerate(levels) for y in levels[i + 1:]]
    elif contrasts == "one_vs_rest":
        pairs = [(x, None) for x in levels]
    else:
        pairs = list(contrasts)
    out = []
    for x, y in pairs:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            r = gsea(data, sets, groupby=groupby, a=x, b=y, **kwargs)
        t = r.table.copy()
        t.insert(0, "comparison", r.comparison)
        out.append(t)
    tab = pd.concat(out, ignore_index=True) if out else pd.DataFrame()
    if len(tab):
        tab["qvalue_all"] = adjust_pvalues(tab["pvalue"].to_numpy())
    return tab


# ------------------------------------------------------------ single-sample scores
@dataclass
class SampleScores:
    """Per-sample set scores (rows = samples, columns = sets)."""
    scores: pd.DataFrame
    z: pd.DataFrame
    n_members: pd.DataFrame
    method: str
    params: dict = field(default_factory=dict)

    def __repr__(self):
        return (f"SampleScores({self.method}: {self.scores.shape[0]} samples × {self.scores.shape[1]} sets)\n"
                f"{self.scores.describe().T[['mean', 'std', 'min', 'max']].round(3).to_string()}")


def _avg_ranks(v: np.ndarray) -> np.ndarray:
    from scipy.stats import rankdata

    return rankdata(v, method="average")


def score_samples(data: MosaicData, sets: dict, *, method: str = "rank", modality: str | None = None,
                  layer: str | None = None, transform: str = "auto", min_members: int = 2,
                  add_to_data: bool = True) -> SampleScores:
    """A score per sample and set, for person-to-person comparison.

    ``method``:

    * ``"rank"`` (default; single-sample enrichment): within each sample, are the set's
      members ranked above the sample's other observed viruses? Score = 2·AUC − 1 in [−1, 1]
      (0 = no different from a random set), using average ranks for ties (many zeros).
      ``z`` is the exact z-score against random sets of the same size drawn from that
      sample's observed features (finite-population moments of the mean rank), so samples
      with different numbers of observed viruses are comparable.
    * ``"level"``: mean log abundance of the set's observed members (zeros included through
      the pseudocount). Self-contained: it does not depend on the sample's other viruses.
    * ``"share"``: the set's share of the sample's viral abundance (observed cells only).
    * ``"detected"``: the fraction of the set's observed members that are detected
      (self-contained).

    ``"rank"`` and ``"share"`` are *competitive*: they compare a set with the sample's other
    viruses, so when one set rises the others' scores fall. Use them to ask "is this set
    unusually high *in this person's virome*?" (robust to sequencing depth). Use ``"level"``
    or ``"detected"`` to ask "did this set itself change?".

    Scores need at least ``min_members`` observed members in the sample; otherwise NaN. With
    ``add_to_data``, scores are stored as sample columns ``set_score:<set>`` so every view
    (``vm.pl.diversity``, filters, ...) can use them.
    """
    if method not in ("rank", "level", "share", "detected"):
        raise ValueError("method must be 'rank', 'level', 'share' or 'detected'")
    tr = {"rank": transform, "level": "log", "share": "relative", "detected": "detection"}[method]
    X, sids, fids, mod_name, layer, tr = _values(data, modality, layer, tr)
    names = list(sets)
    M = np.stack([fids.isin(sets[k]) for k in names], axis=1)          # features × sets
    S = np.full((len(sids), len(names)), np.nan)
    Z = np.full_like(S, np.nan)
    NM = np.zeros_like(S)
    for i in range(len(sids)):
        ok = np.isfinite(X[i])
        n = int(ok.sum())
        if n < 3:
            continue
        Mi = M[ok]
        m = Mi.sum(axis=0)
        NM[i] = m
        if method == "rank":
            r = _avg_ranks(X[i, ok])
            mean_r = (r @ Mi) / np.where(m > 0, m, 1)
            # AUC of members vs non-members from the rank sum
            U = (r @ Mi) - m * (m + 1) / 2
            auc = U / np.where((m > 0) & (n - m > 0), m * (n - m), 1)
            S[i] = 2 * auc - 1
            var_pop = r.var()
            with np.errstate(invalid="ignore", divide="ignore"):
                se = np.sqrt(var_pop / m * (n - m) / (n - 1))
                Z[i] = (mean_r - r.mean()) / se
        elif method == "level":
            S[i] = (X[i, ok] @ Mi) / np.where(m > 0, m, 1)
        elif method == "share":
            S[i] = X[i, ok] @ Mi
        else:
            S[i] = (X[i, ok] @ Mi) / np.where(m > 0, m, 1)
        bad = (m < min_members) | (m >= n)
        S[i, bad] = np.nan
        Z[i, bad] = np.nan
    scores = pd.DataFrame(S, index=sids, columns=names)
    z = pd.DataFrame(Z, index=sids, columns=names)
    nm = pd.DataFrame(NM.astype(int), index=sids, columns=names)
    if add_to_data:
        for k in names:
            data.samples[f"set_score:{k}"] = scores[k].reindex(data.samples.index)
    params = {"modality": mod_name, "layer": layer, "transform": tr, "min_members": min_members}
    data.provenance.record("enrich.score_samples", {"method": method, **params, "sets": names})
    return SampleScores(scores, z, nm, method, params)


def compare_scores(data: MosaicData, scores: SampleScores, *, groupby: str, a=None, b=None,
                   pair_by: str | None = None) -> pd.DataFrame:
    """Test per-sample set scores between groups (within or between cohorts).

    Two groups (``a``/``b``, or the only two levels): Mann-Whitney U, effect = rank-biserial
    correlation (positive = higher in ``a``). More than two groups: Kruskal-Wallis, effect =
    epsilon². ``pair_by``: Wilcoxon signed-rank on per-person differences (``a`` - ``b``),
    effect = matched-pairs rank-biserial. BH q-values across sets.
    """
    from scipy import stats as ss

    obs = data.obs_table().reindex(scores.scores.index)
    g = obs[groupby].astype(object)
    levels = sorted(g.dropna().astype(str).unique())
    if a is None and b is None and len(levels) == 2:
        a, b = levels
    rows = []
    for k in scores.scores.columns:
        v = scores.scores[k]
        row = {"set": k}
        if pair_by:
            who = obs[pair_by]
            va = v[g.astype(str) == str(a)].groupby(who[g.astype(str) == str(a)]).mean()
            vb = v[g.astype(str) == str(b)].groupby(who[g.astype(str) == str(b)]).mean()
            d = (va - vb).dropna()
            d = d[d != 0]
            if len(d) >= 3:
                res = ss.wilcoxon(d.to_numpy())
                ranks = ss.rankdata(np.abs(d.to_numpy()))
                rb = (ranks[d.to_numpy() > 0].sum() - ranks[d.to_numpy() < 0].sum()) / ranks.sum()
                row.update(test="Wilcoxon signed-rank", n=len(d), statistic=float(res.statistic),
                           pvalue=float(res.pvalue), effect=float(rb), median_difference=float(d.median()))
            else:
                row.update(test="Wilcoxon signed-rank", n=len(d), pvalue=np.nan)
        elif a is not None:
            xa = v[g.astype(str) == str(a)].dropna()
            xb = v[(g.notna() & (g.astype(str) != str(a))) if b is None else (g.astype(str) == str(b))].dropna()
            if len(xa) >= 2 and len(xb) >= 2:
                res = ss.mannwhitneyu(xa, xb, alternative="two-sided")
                row.update(test="Mann-Whitney U", n_a=len(xa), n_b=len(xb), statistic=float(res.statistic),
                           pvalue=float(res.pvalue), effect=float(2 * res.statistic / (len(xa) * len(xb)) - 1),
                           median_a=float(xa.median()), median_b=float(xb.median()))
            else:
                row.update(test="Mann-Whitney U", n_a=len(xa), n_b=len(xb), pvalue=np.nan)
        else:
            parts = [v[g.astype(str) == L].dropna() for L in levels]
            parts = [p for p in parts if len(p) >= 2]
            if len(parts) >= 2:
                res = ss.kruskal(*parts)
                n = sum(len(p) for p in parts)
                row.update(test="Kruskal-Wallis", n=n, statistic=float(res.statistic), pvalue=float(res.pvalue),
                           effect=float((res.statistic - len(parts) + 1) / (n - len(parts))))
            else:
                row.update(test="Kruskal-Wallis", pvalue=np.nan)
        rows.append(row)
    tab = pd.DataFrame(rows)
    ok = tab["pvalue"].notna()
    tab["qvalue"] = np.nan
    if ok.any():
        tab.loc[ok, "qvalue"] = adjust_pvalues(tab.loc[ok, "pvalue"].to_numpy())
    return tab.sort_values("pvalue").reset_index(drop=True)


def compare_samples(scores: SampleScores, a: str, b: str) -> pd.DataFrame:
    """Person-to-person: compare two samples' set scores.

    Uses the per-sample z-scores (each against random sets in its own sample), so samples
    with different depth or numbers of observed viruses are on the same scale. ``p_difference``
    is a two-sided normal p for z_a − z_b (independent nulls); it is descriptive, one sample
    per person, not a population inference.
    """
    from scipy.stats import norm

    if scores.method != "rank":
        raise ValueError("compare_samples needs method='rank' scores (z-scores are defined for ranks)")
    for s in (a, b):
        if s not in scores.scores.index:
            raise KeyError(f"no sample {s!r}")
    za, zb = scores.z.loc[a], scores.z.loc[b]
    d = za - zb
    p = 2 * norm.sf(np.abs(d) / np.sqrt(2))
    tab = pd.DataFrame({"set": scores.scores.columns, f"score_{a}": scores.scores.loc[a].to_numpy(),
                        f"score_{b}": scores.scores.loc[b].to_numpy(), f"z_{a}": za.to_numpy(),
                        f"z_{b}": zb.to_numpy(), "z_difference": d.to_numpy(), "p_difference": np.asarray(p)})
    return tab.sort_values("p_difference").reset_index(drop=True)
