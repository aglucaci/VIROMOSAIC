import numpy as np
import pandas as pd
import pytest

import viromosaic as vm
from viromosaic.data.states import ObsState


def test_normalize_creates_layers_and_keeps_raw(data):
    raw = data.modality().layer("raw").copy()
    vm.pp.normalize(data, method="relative_abundance")
    vm.pp.normalize(data, method="clr")
    vm.pp.normalize(data, method="tpm")
    mod = data.modality()
    assert {"raw", "relative_abundance", "clr", "tpm"} <= set(mod.layers)
    assert (mod.layer("raw") != raw).nnz == 0
    ra = mod.layer("relative_abundance").toarray().sum(axis=1)
    np.testing.assert_allclose(ra[ra > 0], 1.0)
    assert data.provenance.last("pp.normalize")["params"]["method"] == "tpm"


def test_filter_uses_observed_denominator(small_tables):
    d = vm.read(abundance=small_tables["abundance"], samples=small_tables["samples"])
    # VirusD: detected 2 of 3 observed (one NA) -> 0.667; would be 0.5 if NA counted as absent
    removed = vm.pp.filter_features(d, min_prevalence=0.6)
    assert "VirusD" not in removed
    # VirusA 2/4 = 0.5; VirusB 1/3 observed (one cell below detection)
    assert set(removed) == {"VirusA", "VirusB"}


def test_alpha_diversity_known_values(small_tables):
    d = vm.read(abundance=small_tables["abundance"], samples=small_tables["samples"])
    out = vm.tl.alpha_diversity(d, metrics=["richness", "shannon", "simpson"])
    assert out.loc["S001", "richness"] == 2
    p = np.array([120, 18]) / 138
    assert out.loc["S001", "shannon"] == pytest.approx(-(p * np.log(p)).sum())
    assert np.isnan(out.loc["S005", "shannon"])  # not assayed
    assert out.loc["S001", "n_nonobserved"] == 1


def test_beta_diversity_pairwise_complete_matches_scipy_when_complete(data):
    from scipy.spatial.distance import braycurtis

    vm.pp.normalize(data, method="relative_abundance")
    key = vm.tl.beta_diversity(data, metric="braycurtis")
    D = data.distances[key]
    assert np.allclose(D.to_numpy(), D.to_numpy().T) and np.allclose(np.diag(D), 0)
    # recompute one pair over jointly observed features
    mod = data.modality()
    v, s = mod.to_samples(D.index[:2], "relative_abundance")
    both = (s[0] == 0) & (s[1] == 0)
    assert D.iloc[0, 1] == pytest.approx(braycurtis(v[0, both], v[1, both]))


def test_pcoa_recovers_site_structure(data):
    vm.pp.normalize(data, method="relative_abundance")
    vm.tl.beta_diversity(data)
    vm.tl.pcoa(data)
    res = vm.stats.permanova(data, "site", permutations=199)
    assert res["pvalue"] < 0.01 and res["R2"] > 0.05


def test_prevalence_wilson_interval(small_tables):
    d = vm.read(abundance=small_tables["abundance"], samples=small_tables["samples"])
    P = vm.tl.prevalence(d).set_index("feature_id")
    assert P.loc["VirusD", "n_observed"] == 3 and P.loc["VirusD", "n_detected"] == 2
    assert P.loc["VirusD", "ci_low"] < 2 / 3 < P.loc["VirusD", "ci_high"]


def test_block_summary_preserves_rare_signal():
    vals = np.zeros((100, 10))
    vals[37, 4] = 1000.0
    states = np.zeros_like(vals, dtype=np.uint8)
    states[0, 0] = ObsState.MISSING
    bs = vm.tl.block_summary(vals, states, 10, 5)
    assert bs["max"][3, 2] == 1000.0
    assert bs["mean"][3, 2] == pytest.approx(1000 / 20)
    assert bs["prevalence"][3, 2] == pytest.approx(1 / 20)
    assert bs["missing"][0, 0] == 1 and bs["n"][0, 0] == 19
    assert bs["n"].sum() + bs["missing"].sum() == vals.size


def test_association_recovers_planted_pairs(data):
    vm.pp.normalize(data, method="relative_abundance")
    res = vm.stats.association(data, x_modality="viral_dna", y_modality="proteomics",
                               x_layer="relative_abundance", min_pairs=20)
    truth = {tuple(p) for p in data.uns["synthetic_truth"]["protein_virus_pairs"]}
    sig = res[res["qvalue"] < 0.05]
    found = {(y, x) for x, y in zip(sig["x_feature"], sig["y_feature"])}
    assert len(truth & found) >= len(truth) // 2
    assert {"r", "n", "pvalue", "qvalue", "ci_low", "ci_high"} <= set(res.columns)
    assert (res["ci_low"] <= res["r"]).all() and (res["r"] <= res["ci_high"]).all()


def test_spearman_pairwise_matches_scipy(data):
    from scipy.stats import spearmanr

    res = vm.stats.association(data, x_modality="viral_dna", y_modality="proteomics", min_pairs=10,
                               x_features=["vOTU_00001", "vOTU_00002"], y_features=["PROT000", "PROT005"])
    row = res.iloc[0]
    x = data.get_sample_values(f"viral_dna:{row.x_feature}")
    y = data.get_sample_values(f"proteomics:{row.y_feature}")
    ok = x.notna() & y.notna()
    assert row.n == ok.sum()
    assert row.r == pytest.approx(spearmanr(x[ok], y[ok]).statistic, abs=1e-6)


def test_bh_adjustment():
    q = vm.stats.adjust_pvalues([0.01, 0.04, 0.03, 0.2])
    # sorted p*m/rank = .04, .06, .0533, .2 -> running min from the top
    np.testing.assert_allclose(q, [0.04, 0.04 * 4 / 3, 0.04 * 4 / 3, 0.2])
