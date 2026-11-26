"""Example datasets. ``synthetic()`` produces a fully synthetic, labelled-as-synthetic
virome with known structure for demos, tests and benchmarks."""
from __future__ import annotations

import numpy as np
import pandas as pd

from .data.mosaic import MosaicData
from .data.states import ObsState

_FAMILIES = [
    # (class, order, family, genome_type, weight)
    ("Caudoviricetes", None, None, "DNA", 0.40),
    ("Caudoviricetes", "Crassvirales", "Intestiviridae", "DNA", 0.06),
    ("Malgrandaviricetes", "Petitvirales", "Microviridae", "DNA", 0.14),
    ("Faserviricetes", "Tubulavirales", "Inoviridae", "DNA", 0.05),
    ("Pisoniviricetes", "Picornavirales", "Picornaviridae", "RNA", 0.06),
    ("Leviviricetes", "Norzivirales", "Fiersviridae", "RNA", 0.08),
    ("Arfiviricetes", "Cirlivirales", "Circoviridae", "DNA", 0.04),
    ("Revtraviricetes", "Ortervirales", "Retroviridae", "RNA", 0.02),
    (None, None, None, "unknown", 0.15),
]
_REALM = {"DNA": "Duplodnaviria", "RNA": "Riboviria", "unknown": None}


def synthetic(n_participants: int = 40, visits: int = 3, n_features: int = 600, sites=("gut", "oral", "skin"),
              seed: int = 0, with_rna: bool = True, with_proteomics: bool = True,
              missing_rate: float = 0.002) -> MosaicData:
    """Synthetic longitudinal multi-site virome with DNA, RNA and proteomics layers.

    Structure planted for validation: site-specific viral communities, a cohort effect,
    a handful of proteins correlated with specific viruses, sporadic NA and
    below-detection cells, and RNA not assayed for one site on the last visit.
    """
    rng = np.random.default_rng(seed)
    # ---------------- participants & samples
    pids = [f"P{i:03d}" for i in range(1, n_participants + 1)]
    participants = pd.DataFrame({
        "cohort": rng.choice(["A", "B"], size=n_participants),
        "age": rng.integers(18, 80, size=n_participants),
        "sex": rng.choice(["F", "M"], size=n_participants),
    }, index=pd.Index(pids, name="participant_id"))
    rows = []
    for p in pids:
        for site in sites:
            for v in range(1, visits + 1):
                rows.append({"sample_id": f"{p}_{site}_V{v}", "participant_id": p, "site": site,
                             "timepoint": v, "visit_id": f"V{v}",
                             "collection_date": pd.Timestamp("2025-01-06") + pd.Timedelta(days=int(30 * (v - 1) + rng.integers(0, 5))),
                             "batch_id": f"B{rng.integers(1, 4)}"})
    samples = pd.DataFrame(rows).set_index("sample_id")
    samples["sequencing_depth"] = rng.lognormal(np.log(2e6), 0.5, len(samples)).astype(int)
    # ---------------- features & taxonomy
    w = np.array([f[-1] for f in _FAMILIES])
    fam_idx = rng.choice(len(_FAMILIES), size=n_features, p=w / w.sum())
    fids = [f"vOTU_{i:05d}" for i in range(1, n_features + 1)]
    feat = []
    for fid, k in zip(fids, fam_idx):
        cls, order, fam, gtype, _ = _FAMILIES[k]
        length = int(rng.lognormal(np.log(4.5e4 if gtype == "DNA" else 8e3), 0.4))
        feat.append({"feature_id": fid, "realm": _REALM[gtype], "class": cls, "order": order, "family": fam,
                     "genome_type": gtype, "sequence_length": length,
                     "completeness": float(np.clip(rng.beta(5, 1.5) * 100, 5, 100)),
                     "gc_content": float(np.clip(rng.normal(0.42, 0.06), 0.2, 0.7)),
                     "is_provirus": bool(rng.random() < 0.12), "taxonomy_confidence": float(rng.uniform(0.3, 1.0)) if cls else np.nan,
                     "host_prediction": rng.choice(["Bacteroides", "Prevotella", "Streptococcus", "Escherichia",
                                                    "Faecalibacterium", None], p=[.25, .15, .15, .1, .1, .25])})
    features = pd.DataFrame(feat).set_index("feature_id")
    # ---------------- DNA abundance: site + cohort structure, persistence over visits
    S, F = len(samples), n_features
    site_aff = {s: rng.normal(0, 1.5, F) for s in sites}
    cohort_aff = {c: rng.normal(0, 0.6, F) for c in ("A", "B")}
    base = rng.normal(-2.5, 1.5, F)
    part_aff = {p: rng.normal(0, 1.0, F) for p in pids}
    coh = samples["participant_id"].map(participants["cohort"]).to_numpy()
    logit = np.stack([base + site_aff[s] + cohort_aff[c] + part_aff[p]
                      for s, c, p in zip(samples["site"], coh, samples["participant_id"])])
    present = rng.random((S, F)) < 1 / (1 + np.exp(-logit))
    mu = np.exp(rng.normal(3, 1.5, F))[None, :] * (samples["sequencing_depth"].to_numpy()[:, None] / 2e6)
    counts = rng.negative_binomial(2, 2 / (2 + mu)) * present
    states = np.zeros((S, F), dtype=np.uint8)
    states[rng.random((S, F)) < missing_rate] = ObsState.MISSING
    low = (counts > 0) & (counts < 3) & (rng.random((S, F)) < 0.5)
    states[low] = ObsState.BELOW_DETECTION
    data = MosaicData()
    data.add_metadata(samples, entity="sample")
    data.add_metadata(participants, entity="participant")
    data.add_metadata(features, entity="feature")
    dna = pd.DataFrame(counts.astype(float), index=samples.index, columns=fids).astype(object)
    dna = dna.mask(states == ObsState.MISSING, "NA").mask(states == ObsState.BELOW_DETECTION, "<LOD")
    data.add_modality("viral_dna", dna, orientation="samples_by_features")
    # ---------------- RNA: transcriptionally active subset, RNA genomes boosted
    if with_rna:
        activity = rng.beta(0.6, 2.0, F) * np.where(features["genome_type"].eq("RNA"), 3.0, 1.0)
        rna = rng.poisson(counts * activity[None, :] * 0.5 + (features["genome_type"].eq("RNA").to_numpy() * present * rng.poisson(5, (S, F))))
        rna = pd.DataFrame(rna.astype(float), index=[f"{s}_RNA" for s in samples.index], columns=fids)
        drop = samples.index[(samples["site"] == sites[-1]) & (samples["timepoint"] == visits)]
        rna = rna.drop(index=[f"{s}_RNA" for s in drop])
        smap = pd.Series([i.removesuffix("_RNA") for i in rna.index], index=rna.index)
        data.add_modality("viral_rna", rna, sample_map=smap, orientation="samples_by_features")
    # ---------------- proteomics: some proteins track specific viruses
    if with_proteomics:
        n_prot = 40
        prot = rng.normal(10, 1, (S, n_prot))
        total = counts.sum(axis=1, keepdims=True)
        rel = counts / np.maximum(total, 1)
        top = np.argsort(-present.mean(axis=0))[:8]
        for j, f in enumerate(top):
            prot[:, j] += 4 * np.log1p(rel[:, f] * 1e3) / np.log1p(1e3) * rng.choice([1, -1])
        pid = [f"PROT{j:03d}" for j in range(n_prot)]
        run = [f"MS{i:04d}" for i in range(S)]
        pm = pd.DataFrame(prot, index=run, columns=pid).astype(object)
        pm = pm.mask(rng.random(pm.shape) < 0.03, "NA")
        data.add_modality("proteomics", pm, feature_type="protein", measurement="log2_intensity",
                          sample_map=pd.Series(samples.index.to_numpy(), index=run), orientation="samples_by_features")
        data.uns["synthetic_truth"] = {"protein_virus_pairs": [[pid[j], fids[f]] for j, f in enumerate(top)]}
    data.uns["synthetic"] = True
    data.provenance.record("datasets.synthetic", dict(n_participants=n_participants, visits=visits,
                                                      n_features=n_features, sites=list(sites), seed=seed))
    return data
