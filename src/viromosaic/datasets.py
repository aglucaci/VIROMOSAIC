"""Example datasets. ``synthetic()`` produces a fully synthetic, labelled-as-synthetic
virome with known structure for demos, tests and benchmarks."""
from __future__ import annotations

import numpy as np
import pandas as pd

from .data.mosaic import MosaicData
from .data.states import ObsState

__all__ = ["synthetic", "synthetic_large", "synthetic_cohorts", "add_synthetic_genomics", "random_tree",
           "BODY_SITES_SVG"]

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


def random_tree(names, groups, rng, n_clades: int = 24):
    """Random rooted tree whose deep structure follows ``groups`` (e.g. families), with branch
    lengths and bootstrap-like support. Returns (newick, clade index per name)."""
    names = list(names)
    groups = np.asarray(groups)
    clade = np.zeros(len(names), int)
    k = 0
    subtrees = []
    for g in np.unique(groups):
        members = np.flatnonzero(groups == g)
        for chunk in np.array_split(rng.permutation(members), max(1, len(members) // 40)):
            clade[chunk] = k
            k += 1
            nodes = [f"{names[i]}:{rng.gamma(2, 0.05):.4f}" for i in chunk]
            while len(nodes) > 1:
                a, b = sorted(rng.choice(len(nodes), 2, replace=False))
                merged = f"({nodes[a]},{nodes[b]}){int(rng.integers(40, 101))}:{rng.gamma(2, 0.03):.4f}"
                nodes = [n for i, n in enumerate(nodes) if i not in (a, b)] + [merged]
            subtrees.append(nodes[0])
    while len(subtrees) > 1:
        a, b = sorted(rng.choice(len(subtrees), 2, replace=False))
        merged = f"({subtrees[a]},{subtrees[b]}){int(rng.integers(60, 101))}:{rng.gamma(2, 0.1):.4f}"
        subtrees = [n for i, n in enumerate(subtrees) if i not in (a, b)] + [merged]
    return subtrees[0].rsplit(":", 1)[0] + ";", clade


BODY_SITES_SVG = """<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 200 300" font-family="sans-serif" font-size="9">
  <title>Schematic body sites (illustrative)</title>
  <g fill="#f4f4f2" stroke="#9aa0a6" stroke-width="1.2">
    <circle cx="100" cy="40" r="26"/>
    <rect x="62" y="70" width="76" height="120" rx="22"/>
    <rect x="40" y="78" width="18" height="96" rx="9"/><rect x="142" y="78" width="18" height="96" rx="9"/>
    <rect x="70" y="188" width="24" height="96" rx="11"/><rect x="106" y="188" width="24" height="96" rx="11"/>
  </g>
  <ellipse id="oral" cx="100" cy="52" rx="10" ry="6"/>
  <path id="gut" d="M80 120 q20 -14 40 0 q8 18 -6 30 q-14 10 -28 0 q-14 -12 -6 -30z"/>
  <rect id="skin" x="142" y="96" width="18" height="40" rx="9"/>
  <g fill="#6b7280"><text x="114" y="49">oral</text><text x="70" y="168">gut</text><text x="162" y="118">skin</text></g>
</svg>"""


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
    tree, clade_of = random_tree(fids, fam_idx, rng)
    # clade-level site preference so that phylogenetically related viruses share habitats
    clade_aff = {s: rng.normal(0, 1.2, clade_of.max() + 1)[clade_of] for s in sites}
    cohort_aff = {c: rng.normal(0, 0.6, F) for c in ("A", "B")}
    base = rng.normal(-2.5, 1.5, F)
    part_aff = {p: rng.normal(0, 1.0, F) for p in pids}
    coh = samples["participant_id"].map(participants["cohort"]).to_numpy()
    logit = np.stack([base + site_aff[s] + cohort_aff[c] + part_aff[p] + clade_aff[s]
                      for s, c, p in zip(samples["site"], coh, samples["participant_id"])])
    present = rng.random((S, F)) < 1 / (1 + np.exp(-logit))
    mu = np.exp(rng.normal(3, 1.5, F))[None, :] * (samples["sequencing_depth"].to_numpy()[:, None] / 2e6)
    counts = rng.negative_binomial(2, 2 / (2 + mu)) * present
    states = np.zeros((S, F), dtype=np.uint8)
    states[rng.random((S, F)) < missing_rate] = ObsState.MISSING
    low = (counts > 0) & (counts < 3) & (rng.random((S, F)) < 0.5)
    states[low] = ObsState.BELOW_DETECTION
    clinics = {"C1": (40.7646, -73.9545), "C2": (51.5246, -0.1340), "C3": (-33.8886, 151.1873)}
    clinic = rng.choice(list(clinics), size=n_participants)
    participants["clinic"] = clinic
    samples["latitude"] = samples["participant_id"].map(lambda p: clinics[participants.at[p, "clinic"]][0])
    samples["longitude"] = samples["participant_id"].map(lambda p: clinics[participants.at[p, "clinic"]][1])
    # a fraction of planned visits were never sampled (explicit gaps for longitudinal views)
    skipped = rng.random(len(samples)) < 0.04
    data = MosaicData()
    data.add_metadata(samples[~skipped], entity="sample")
    data.add_metadata(participants, entity="participant")
    data.add_metadata(features, entity="feature")
    dna = pd.DataFrame(counts.astype(float), index=samples.index, columns=fids).astype(object)
    dna = dna.mask(states == ObsState.MISSING, "NA").mask(states == ObsState.BELOW_DETECTION, "<LOD")
    data.add_modality("viral_dna", dna[~skipped], orientation="samples_by_features")
    # ---------------- RNA: transcriptionally active subset, RNA genomes boosted
    if with_rna:
        activity = rng.beta(0.6, 2.0, F) * np.where(features["genome_type"].eq("RNA"), 3.0, 1.0)
        rna = rng.poisson(counts * activity[None, :] * 0.5 + (features["genome_type"].eq("RNA").to_numpy() * present * rng.poisson(5, (S, F))))
        rna = pd.DataFrame(rna.astype(float), index=[f"{s}_RNA" for s in samples.index], columns=fids)
        drop = samples.index[(samples["site"] == sites[-1]) & (samples["timepoint"] == visits)]
        rna = rna.drop(index=[f"{s}_RNA" for s in drop.union(samples.index[skipped])])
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
        data.add_modality("proteomics", pm[~skipped], feature_type="protein", measurement="log2_intensity",
                          sample_map=pd.Series(samples.index.to_numpy(), index=run)[~skipped],
                          orientation="samples_by_features")
        data.uns["synthetic_truth"] = {"protein_virus_pairs": [[pid[j], fids[f]] for j, f in enumerate(top)]}
    data.add_phylogeny(tree, name="vOTU_tree")
    data.uns["synthetic"] = True
    data.provenance.record("datasets.synthetic", dict(n_participants=n_participants, visits=visits,
                                                      n_features=n_features, sites=list(sites), seed=seed))
    return data


def synthetic_large(n_samples: int = 10_000, n_features: int = 100_000, density: float = 0.005,
                    n_groups: int = 4, missing_rate: float = 1e-4, seed: int = 0) -> MosaicData:
    """Large sparse synthetic virome built directly in sparse form (never dense), for
    scalability benchmarks. Group-specific features give recoverable structure."""
    import scipy.sparse as sp

    from .data.modality import Modality

    rng = np.random.default_rng(seed)
    nnz = int(n_samples * n_features * density)
    groups = rng.integers(0, n_groups, n_samples)
    # feature popularity follows a heavy tail; each group prefers a quarter of features
    pop = rng.pareto(1.2, n_features) + 0.05
    pref = rng.integers(0, n_groups, n_features)
    rows = rng.integers(0, n_samples, nnz)
    base = pop / pop.sum()
    cols = rng.choice(n_features, nnz, p=base)
    boost = pref[cols] == groups[rows]
    keep = boost | (rng.random(nnz) < 0.35)
    rows, cols = rows[keep], cols[keep]
    vals = rng.negative_binomial(2, 0.05, rows.size).astype(np.float64) + 1
    X = sp.csr_matrix((vals, (rows, cols)), shape=(n_samples, n_features))
    X.sum_duplicates()
    n_miss = int(n_samples * n_features * missing_rate)
    mr, mc = rng.integers(0, n_samples, n_miss), rng.integers(0, n_features, n_miss)
    S = sp.csr_matrix((np.ones(n_miss, np.int8), (mr, mc)), shape=X.shape, dtype=np.int8)
    S.data[:] = 1
    S.sum_duplicates()
    S.data[:] = 1
    X = X - X.multiply(S != 0)
    X.eliminate_zeros()
    sids = [f"S{i:06d}" for i in range(n_samples)]
    fids = [f"vOTU_{j:07d}" for j in range(n_features)]
    fam_names = [f for f in (f[2] for f in _FAMILIES) if f]
    fam = rng.choice(fam_names + [None], n_features)
    data = MosaicData()
    data.samples = pd.DataFrame({"group": [f"G{g}" for g in groups],
                                 "sequencing_depth": np.asarray(X.sum(axis=1)).ravel().astype(int)},
                                index=pd.Index(sids, name="sample_id"))
    data.features = pd.DataFrame({"class": np.where(pd.isna(fam), None, "Caudoviricetes"), "family": fam,
                                  "sequence_length": rng.integers(3000, 150000, n_features)},
                                 index=pd.Index(fids, name="feature_id"))
    data.modalities["viral_dna"] = Modality("viral_dna", X, sids, fids, states=S)
    data.default_modality = "viral_dna"
    data.uns["synthetic"] = True
    data.provenance.record("datasets.synthetic_large", dict(n_samples=n_samples, n_features=n_features,
                                                            density=density, seed=seed), nnz=int(X.nnz))
    return data


_PRODUCTS = ["major capsid protein", "portal protein", "terminase large subunit", "tail fiber protein", "baseplate protein",
             "DNA polymerase", "DNA helicase", "primase", "endolysin", "holin", "integrase", "phoH-like protein",
             "hypothetical protein", "hypothetical protein", "hypothetical protein", "tape measure protein"]


def add_synthetic_genomics(data: MosaicData, n_genomes: int = 3, n_aligned: int = 40, seed: int = 0) -> MosaicData:
    """Attach synthetic genomes, gene annotations, coverage, variants, a codon alignment of the
    major capsid gene and FEL-like site results for demos and tests. Everything is simulated."""
    from .io.genomics import Alignment

    rng = np.random.default_rng(seed)
    mod = data.modality()
    P = (mod.layer("raw") > 0).sum(axis=0).A1
    feats = list(mod.var_names[np.argsort(-P)[:n_genomes]])
    ann_rows, cov_rows, var_rows = [], [], []
    for fid in feats:
        L = int(rng.integers(18_000, 46_000))
        gc = float(data.features.at[fid, "gc_content"]) if "gc_content" in data.features.columns else 0.45
        seq = "".join(rng.choice(list("GCAT"), L, p=[gc / 2, gc / 2, (1 - gc) / 2, (1 - gc) / 2]))
        data.genomes[fid] = seq
        pos, k = int(rng.integers(50, 200)), 0
        while pos < L - 400:
            glen = int(rng.integers(100, 500)) * 3
            end = min(L, pos + glen - 1)
            strand = "+" if rng.random() < 0.75 else "-"
            prod = "major capsid protein" if k == 2 else str(rng.choice(_PRODUCTS))
            gid = f"{fid}_{k + 1}"
            ann_rows.append({"seqid": fid, "source": "synthetic", "type": "CDS", "start": pos, "end": end, "score": ".",
                             "strand": strand, "phase": "0", "attributes": f"ID={gid};product={prod}", "ID": gid,
                             "Name": gid, "product": prod, "gene": None})
            pos = end + int(rng.integers(5, 120))
            k += 1
        smod = mod.aligned(data.samples.index, "raw")
        j = mod.var_names.get_loc(fid)
        col = smod.X[:, j].toarray().ravel()
        # a fixed set of polymorphic sites; each sample carries a subset at its own frequency
        poly = np.sort(rng.choice(np.arange(1, L), 30, replace=False))
        poly_alt = {int(q): str(rng.choice([b for b in "ACGT" if b != seq[q - 1]])) for q in poly}
        for sid, depth_reads in zip(data.samples.index, col):
            if depth_reads <= 0:
                continue
            mean_depth = depth_reads * 150 / L * 200   # synthetic counts are low; scale to typical depths
            start = 0
            prof = np.exp(np.convolve(rng.normal(0, 0.3, L // 100 + 1), np.ones(5) / 5, "same"))
            for w, f in enumerate(prof):
                end = min(L, start + 100)
                cov_rows.append({"seqid": fid, "start": start, "end": end, "value": float(mean_depth * f), "sample": sid})
                start = end
                if start >= L:
                    break
            for vpos in poly[rng.random(len(poly)) < 0.25]:
                vpos = int(vpos)
                var_rows.append({"seqid": fid, "pos": vpos, "ref": seq[vpos - 1], "alt": poly_alt[vpos],
                                 "sample": sid, "af": float(rng.beta(0.8, 2.5)), "dp": int(mean_depth), "type": "snv"})
    ann = pd.DataFrame(ann_rows)
    data.annotations = ann if data.annotations is None else pd.concat([data.annotations, ann], ignore_index=True)
    data.coverage = pd.DataFrame(cov_rows)
    data.variants = pd.DataFrame(var_rows)
    # codon alignment of the capsid gene across related vOTUs + FEL-like site results
    cap = ann[(ann["seqid"] == feats[0]) & (ann["product"] == "major capsid protein")].iloc[0]
    n_cod = (int(cap.end) - int(cap.start) + 1) // 3
    anc = data.genomes[feats[0]][int(cap.start) - 1:int(cap.start) - 1 + n_cod * 3]
    omega = np.where(rng.random(n_cod) < 0.05, rng.uniform(2, 6, n_cod), rng.beta(1, 6, n_cod))
    names = [feats[0]] + [f for f in mod.var_names if f not in feats][: n_aligned - 1]
    seqs = []
    for i, nm in enumerate(names):
        s = list(anc)
        for c_ in range(n_cod):
            if i and rng.random() < 0.08 * min(omega[c_], 3) + 0.04:
                p3 = c_ * 3 + int(rng.integers(0, 3))
                s[p3] = str(rng.choice([b for b in "ACGT" if b != s[p3]]))
        if i and rng.random() < 0.3:
            g0 = int(rng.integers(0, n_cod - 10)) * 3
            s[g0:g0 + 9] = "-" * 9
        seqs.append("".join(s))
    data.alignments["capsid"] = Alignment(names, seqs, "dna", {})
    alpha = rng.gamma(2, 0.5, n_cod)
    beta = alpha * omega
    pv = np.where(omega > 1.5, rng.uniform(0.001, 0.08, n_cod), rng.uniform(0.05, 1, n_cod))
    cls = np.where((pv <= 0.1) & (omega > 1), "positive", np.where((pv <= 0.1) & (omega < 1), "negative", "neutral"))
    sites = pd.DataFrame({"site": np.arange(1, n_cod + 1), "partition": 0, "alpha": alpha, "beta": beta,
                          "omega": omega, "pvalue": pv, "selection": cls})
    data.selection["FEL_capsid"] = {"method": "FEL", "sites": sites, "branches": None, "tests": {}, "tree": None,
                                    "seqid": feats[0], "gene": "major capsid protein", "offset": int(cap.start),
                                    "alignment": "capsid", "codon": True}
    data.uns["synthetic_genomics"] = {"genomes": feats, "note": "simulated sequences, genes, coverage, variants and selection"}
    data.provenance.record("datasets.add_synthetic_genomics", dict(n_genomes=n_genomes, n_aligned=n_aligned, seed=seed))
    return data


_COHORT_GROUPS = [
    # (set label, class, family, genome_type, host_prediction, n_features, log10 base abundance, base prevalence)
    ("pathogen", "Pisoniviricetes", "Picornaviridae", "RNA", None, 14, -0.4, 0.25),
    ("pathogen", "Quintoviricetes", "Parvoviridae", "DNA", None, 8, -0.6, 0.2),
    ("pathogen", "Tectiliviricetes", "Adenoviridae", "DNA", None, 8, -0.5, 0.2),
    ("pathogen", "Pisoniviricetes", "Caliciviridae", "RNA", None, 8, -0.5, 0.15),
    ("pathogen", "Stelpaviricetes", "Astroviridae", "RNA", None, 6, -0.6, 0.15),
    ("pathogen", "Papovaviricetes", "Polyomaviridae", "DNA", None, 6, -0.8, 0.2),
    ("commensal", "Chrymotiviricetes", "Anelloviridae", "DNA", None, 30, -0.2, 0.45),
    ("commensal", "Arfiviricetes", "Redondoviridae", "DNA", None, 8, -0.6, 0.3),
    ("phage", "Caudoviricetes", "Intestiviridae", "DNA", "Bacteroides", 30, 1.0, 0.7),
    ("phage", "Caudoviricetes", None, "DNA", "Bacteroides", 40, 0.6, 0.55),
    ("phage", "Caudoviricetes", None, "DNA", "Faecalibacterium", 30, 0.5, 0.5),
    ("phage", "Caudoviricetes", None, "DNA", "Escherichia", 25, 0.3, 0.4),
    ("phage", "Caudoviricetes", None, "DNA", "Bifidobacterium", 20, 0.4, 0.45),
    ("phage", "Malgrandaviricetes", "Microviridae", "DNA", None, 40, 0.5, 0.5),
    ("plant", "Alsuviricetes", "Virgaviridae", "RNA", None, 15, 0.2, 0.4),
    ("plant", "Tolucaviricetes", "Tombusviridae", "RNA", None, 10, -0.2, 0.3),
    ("unclassified", None, None, "unknown", None, 60, 0.0, 0.35),
]


def synthetic_cohorts(n_cohorts: int = 3, participants_per_cohort: int = 24, visits: int = 2, seed: int = 0,
                      effects: bool = True) -> MosaicData:
    """Synthetic multi-cohort gut virome for virus set enrichment demos and tests.

    Cohorts ``cohort_1``..``cohort_n``, each with case and control participants sampled at
    ``visits`` visits. Features carry family, class, genome type and predicted bacterial host.
    With ``effects=True`` these effects are planted (and only these):

    * cases have more viruses from human-pathogen families (all cohorts, both visits);
    * ``cohort_3`` has more anelloviruses (commensal eukaryotic) than the other cohorts;
    * ``cohort_2`` has more plant viruses (a dietary difference);
    * in cases, *Escherichia* phages rise from visit 1 to visit 2 (a within-person change).

    About 3% of cells are missing and 2% below detection; three samples were not assayed.
    Everything is synthetic; the families are real names used as labels only.
    """
    rng = np.random.default_rng(seed)
    feats, labels = [], []
    k = 0
    for lab, cls, fam, gt, host, n, mu, prev in _COHORT_GROUPS:
        for _ in range(n):
            k += 1
            feats.append({"feature_id": f"vOTU_{k:04d}", "class": cls, "family": fam, "genome_type": gt,
                          "host_prediction": host, "realm": _REALM.get(gt), "mu": mu + rng.normal(0, 0.35),
                          "prev": np.clip(prev * rng.uniform(0.6, 1.4), 0.03, 0.95), "group": lab})
    F = pd.DataFrame(feats).set_index("feature_id")
    rows = []
    for c in range(1, n_cohorts + 1):
        for j in range(participants_per_cohort):
            pid = f"C{c}_P{j + 1:02d}"
            status = "case" if j < participants_per_cohort // 2 else "control"
            for v in range(1, visits + 1):
                rows.append({"sample_id": f"{pid}_V{v}", "participant_id": pid, "cohort": f"cohort_{c}",
                             "status": status, "visit": v})
    S = pd.DataFrame(rows).set_index("sample_id")
    n, f = len(S), len(F)
    person_eff = {p: rng.normal(0, 0.3, f) for p in S.participant_id.unique()}
    logp = np.log(F["prev"].to_numpy() / (1 - F["prev"].to_numpy()))
    X = np.zeros((n, f))
    for i, (sid, r) in enumerate(S.iterrows()):
        mu = F["mu"].to_numpy() + person_eff[r.participant_id] + rng.normal(0, 0.45, f)
        lp = logp.copy()
        if effects:
            path = (F["group"] == "pathogen").to_numpy()
            if r.status == "case":
                mu[path] += 0.9
                lp[path] += 1.2
            if r.cohort == "cohort_3":
                anel = (F["family"] == "Anelloviridae").to_numpy()
                mu[anel] += 0.8
                lp[anel] += 1.0
            if r.cohort == "cohort_2":
                pl = (F["group"] == "plant").to_numpy()
                mu[pl] += 0.7
                lp[pl] += 0.9
            if r.status == "case" and r.visit >= 2:
                eco = (F["host_prediction"] == "Escherichia").to_numpy()
                mu[eco] += 0.9
                lp[eco] += 1.0
        det = rng.random(f) < 1 / (1 + np.exp(-lp))
        depth = 10 ** rng.normal(0, 0.25)
        X[i] = np.where(det, 10 ** mu * depth * 100, 0.0)
    M = pd.DataFrame(X, index=S.index, columns=F.index).astype(object)
    miss = rng.random((n, f)) < 0.03
    lod = (rng.random((n, f)) < 0.02) & (X == 0)
    M = M.mask(miss, "NA").mask(lod & ~miss, "<LOD")
    not_run = list(S.index[rng.choice(n, 3, replace=False)])
    M = M.drop(index=not_run)
    data = MosaicData(samples=S, features=F.drop(columns=["mu", "prev", "group"]))
    data.add_modality("virome", M, feature_type="viral_population", measurement="normalized_rpm",
                      orientation="samples_by_features", na_tokens={"NA": "missing", "<LOD": "below_detection"},
                      make_default=True)
    data.add_taxonomy(data.features[["realm", "class", "family"]])
    data.uns["synthetic"] = {"generator": "synthetic_cohorts", "seed": seed, "effects": effects,
                             "not_assayed": not_run}
    return data
