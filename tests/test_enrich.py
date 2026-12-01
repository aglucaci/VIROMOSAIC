"""Virus set enrichment: correctness of the statistics, planted effects, nulls, missing ≠ zero."""
import warnings

import numpy as np
import pandas as pd
import pytest
from scipy.stats import mannwhitneyu, rankdata

import viromosaic as vm
from viromosaic import enrich


@pytest.fixture(scope="module")
def cohorts():
    return vm.datasets.synthetic_cohorts(seed=0)


@pytest.fixture(scope="module")
def sets(cohorts):
    s = enrich.virus_sets(cohorts)
    s.update({f"{k} phages": v for k, v in enrich.virus_sets(cohorts, by="host_prediction").items()})
    return s


def test_virus_sets_curated_split(cohorts):
    s = enrich.virus_sets(cohorts)
    fam = cohorts.features["family"]
    assert set(fam[s["pathogen families"]]) <= enrich.HUMAN_PATHOGEN_FAMILIES
    assert set(fam[s["commensal eukaryotic"]]) == {"Anelloviridae", "Redondoviridae"}
    phage_fam = cohorts.features.loc[s["bacteriophages"], "family"]
    # unassigned families are None under pandas 2 (object) and NaN under pandas 3: isin([nan]) misses None
    assert (phage_fam.isin(["Microviridae", "Intestiviridae"]) | phage_fam.isna()).all()
    assert sum(map(len, s.values())) == cohorts.modality().shape[1]          # a partition
    assert "rule" in enrich.set_table(s).columns
    big = enrich.virus_sets(cohorts, by="family", min_size=20)
    assert all(len(v) >= 20 for v in big.values())
    with pytest.raises(KeyError):
        enrich.virus_sets(cohorts, by="not_a_column")


def test_es_matches_brute_force():
    rng = np.random.default_rng(1)
    for _ in range(20):
        m = rng.normal(size=40)
        mem = rng.random(40) < 0.25
        if mem.sum() in (0, 40):
            continue
        order = np.argsort(-m, kind="stable")
        hit = mem[order]
        w = np.abs(m[order]) * hit
        run = np.cumsum(np.where(hit, w / w.sum(), -1 / (40 - hit.sum())))
        es_bf = run[np.argmax(np.abs(run))]
        es, lead, n = enrich._es(m, mem, 1.0)
        assert es == pytest.approx(es_bf, abs=1e-9) and n == mem.sum()
        assert lead.sum() >= 1 and (lead <= mem).all()


def test_gsea_recovers_planted_effects(cohorts, sets):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = enrich.gsea(cohorts, sets, groupby="status", a="case", b="control", strata="cohort", n_perm=1000)
    t = r.table.set_index("set")
    assert t.loc["pathogen families", "NES"] > 1.5 and t.loc["pathogen families", "qvalue"] < 0.05
    assert r.params["transform"] == "log"                       # RPM -> auto picks log, not CLR
    assert "gsea:status:case vs control" in cohorts.uns["enrichment"]
    c = enrich.gsea(cohorts, sets, groupby="cohort", a="cohort_3", b="cohort_1", n_perm=1000).table.set_index("set")
    assert c.loc["commensal eukaryotic", "NES"] > 1.5 and c.loc["commensal eukaryotic", "qvalue"] < 0.05


def test_gsea_paired_within_person(cohorts, sets):
    cases = cohorts.subset(samples=cohorts.samples.index[cohorts.samples["status"] == "case"])
    r = enrich.gsea(cases, sets, groupby="visit", a=2, b=1, pair_by="participant_id", n_perm=1000)
    t = r.table.set_index("set")
    assert t.loc["Escherichia phages", "NES"] > 1.5 and t.loc["Escherichia phages", "qvalue"] < 0.05
    assert "paired by participant_id" in r.params["design"]
    assert t.loc["pathogen families", "qvalue"] > 0.05          # not planted within person


def test_gsea_null_has_no_discoveries(sets):
    null = vm.datasets.synthetic_cohorts(seed=4, effects=False)
    s = enrich.virus_sets(null)
    r = enrich.gsea(null, s, groupby="status", a="case", b="control", strata="cohort", n_perm=300, random_state=4)
    assert (r.table["qvalue"] > 0.05).all()


def test_missing_is_not_zero():
    ids = [f"S{i}" for i in range(8)]
    X = pd.DataFrame({"v1": [5, 6, 7, 8, 1, 1, 1, 1], "v2": ["NA", "NA", "NA", 9, 1, 2, 1, 2],
                      **{f"o{k}": [1, 2, 3, 2, 3, 2, 1, 2] for k in range(6)}}, index=ids).astype(object)
    smp = pd.DataFrame({"g": ["a"] * 4 + ["b"] * 4}, index=pd.Index(ids, name="sample_id"))
    d = vm.MosaicData(samples=smp)
    d.add_modality("v", X, orientation="samples_by_features", na_tokens={"NA": "missing"}, measurement="normalized_rpm")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = enrich.gsea(d, {"s": ["v1", "o0", "o1"]}, groupby="g", a="a", b="b", n_perm=50, min_observed=2)
    assert np.isnan(r.metric["v2"])                   # 1 observed in group a < min_observed: not ranked
    assert r.metric["v1"] > 0
    sc = enrich.score_samples(d, {"s": ["v1", "v2", "o0"]}, add_to_data=False)
    assert sc.n_members.loc["S0", "s"] == 2           # v2 is missing in S0: not a member there


def test_rank_scores_are_auc_and_z_is_exact(cohorts, sets):
    sc = enrich.score_samples(cohorts, sets, add_to_data=True)
    assert "set_score:pathogen families" in cohorts.samples.columns
    X, sids, fids, *_ = enrich._values(cohorts, None, None, "log")
    i = 5
    ok = np.isfinite(X[i])
    mem = fids.isin(sets["pathogen families"])[ok]
    u = mannwhitneyu(X[i, ok][mem], X[i, ok][~mem]).statistic
    assert sc.scores.iloc[i]["pathogen families"] == pytest.approx(2 * u / (mem.sum() * (~mem).sum()) - 1, abs=1e-9)
    # z against random sets: simulate the null for one sample and compare moments
    r = rankdata(X[i, ok])
    m = int(mem.sum())
    rng = np.random.default_rng(0)
    sims = np.array([r[rng.choice(len(r), m, replace=False)].mean() for _ in range(4000)])
    z = (r[mem].mean() - sims.mean()) / sims.std()
    assert sc.z.iloc[i]["pathogen families"] == pytest.approx(z, abs=0.1)


def test_compare_scores_and_samples(cohorts, sets):
    lv = enrich.score_samples(cohorts, sets, method="level", add_to_data=False)
    t = enrich.compare_scores(cohorts, lv, groupby="status").set_index("set")
    assert t.loc["pathogen families", "effect"] > 0.5 and t.loc["pathogen families", "qvalue"] < 0.01
    k = enrich.compare_scores(cohorts, lv, groupby="cohort").set_index("set")
    assert k.loc["commensal eukaryotic", "test"] == "Kruskal-Wallis" and k.loc["commensal eukaryotic", "qvalue"] < 0.01
    rk = enrich.score_samples(cohorts, sets, add_to_data=False)
    two = enrich.compare_samples(rk, "C1_P01_V1", "C1_P20_V1")
    assert {"z_difference", "p_difference"} <= set(two.columns)
    with pytest.raises(ValueError):
        enrich.compare_samples(lv, "C1_P01_V1", "C1_P20_V1")


def test_contrasts_and_figures(cohorts, sets, tmp_path):
    tab = enrich.gsea_contrasts(cohorts, sets, groupby="cohort", n_perm=100)
    assert tab["comparison"].nunique() == 3 and "qvalue_all" in tab.columns
    r = enrich.gsea(cohorts, sets, groupby="status", a="case", b="control", n_perm=100)
    sc = enrich.score_samples(cohorts, sets, add_to_data=False)
    figs = [vm.pl.gsea_plot(r, "pathogen families"), vm.pl.enrichment_map(tab, max_q=1.0),
            vm.pl.enrichment_map([r]), vm.pl.score_matrix(sc, samples=list(sc.scores.index[:5])),
            vm.pl.set_scores(cohorts, sc, "pathogen families", groupby="status")]
    for k, f in enumerate(figs):
        assert f.validate() == []
        f.save(tmp_path / f"f{k}.png")
        assert f.save(tmp_path / f"f{k}.html").stat().st_size > 1000
    p = figs[0].payload
    assert len(p["hits"]) == r.table.set_index("set").loc["pathogen families", "size_ranked"]
    with pytest.raises(KeyError):
        vm.pl.gsea_plot(r, "nope")


def test_js_views_registered():
    from importlib.resources import files

    js = (files("viromosaic") / "_assets" / "viromosaic.js").read_text()
    assert "gsea: gseaView" in js and "dotmatrix: dotmatrixView" in js
