"""3D views: payload contracts, observation-state handling and static export."""
import numpy as np
import pandas as pd
import pytest

import viromosaic as vm


@pytest.fixture(scope="module")
def cohort():
    d = vm.datasets.synthetic(n_participants=8, n_features=60, seed=3)
    vm.tl.pca(d, n_components=4)
    return d


def _three_assays():
    ids = [f"S{i}" for i in range(4)]
    a = pd.DataFrame({"f1": [1.0, 2.0, 0.0, 5.0], "f2": [0.0, 0.0, 3.0, 4.0]}, index=ids)
    b = pd.DataFrame({"f1": [10.0, 0.0, 0.0, 50.0], "f2": [7.0, 0.0, 0.0, 40.0]}, index=ids)
    c = pd.DataFrame({"f1": [0.0, 0.0, 0.0, 9.0], "f2": [1.0, "<LOD", 2.0, 3.0]}, index=ids)
    d = vm.MosaicData(samples=pd.DataFrame(index=pd.Index(ids, name="sample_id")))
    for name, m in (("shotgun", a), ("capture", b), ("rna", c)):
        d.add_modality(name, m, orientation="samples_by_features", na_tokens={"<LOD": "below_detection"})
    return d


def test_embedding3d(cohort, tmp_path):
    fig = vm.pl.embedding3d(cohort, basis="pca", color="site")
    p = fig.payload
    assert fig.view == "scene3d" and p["mark"] == "points" and p["entity"] == "sample"
    assert len(p["x"]) == len(p["y"]) == len(p["z"]) == len(cohort.embeddings["pca"])
    assert "%" in p["axes"]["z"]["label"]                       # variance explained shown
    assert any("XY / XZ / YZ" in n for n in fig.spec["notes"])
    assert fig.validate() == []
    with pytest.raises(ValueError):
        vm.pl.embedding3d(cohort, basis="pca", components=(1, 2))
    with pytest.raises(ValueError):
        vm.pl.embedding3d(cohort, basis="pca", components=(1, 2, 9))
    fig.save(tmp_path / "e.png")
    assert "scene3d" in (fig.save(tmp_path / "e.html")).read_text()


def test_embedding3d_subsamples(cohort):
    fig = vm.pl.embedding3d(cohort, basis="pca", max_points=20)
    assert len(fig.payload["ids"]) == 20
    assert any("Random subsample of 20" in n for n in fig.spec["notes"])


def test_modality_comparison3d_states_and_zeros(tmp_path):
    d = _three_assays()
    fig = vm.pl.modality_comparison3d(d, x="shotgun", y="capture", z="rna", color=None)
    p = fig.payload
    pairs = set(p["ids"])
    # S1|f2 is zero in shotgun and capture and below detection in rna -> not observed in all three: excluded
    assert "S1|f2" not in pairs
    # every other pair positive in at least one assay is kept, zeros included
    assert pairs == {"S0|f1", "S0|f2", "S1|f1", "S2|f2", "S3|f1", "S3|f2"}
    x, z = np.asarray(p["x"]), np.asarray(p["z"])
    assert (x == 0).sum() == 1 and (z == 0).sum() == 2       # S0|f2 in shotgun; S0|f1, S1|f1 in rna
    assert p["axes"]["x"]["floor"] == 0.1 and p["axes"]["z"]["floor"] == 0.1
    assert all(p["axes"][k]["log"] for k in "xyz")
    with pytest.raises(ValueError):
        vm.pl.modality_comparison3d(d, x="shotgun", y="shotgun", z="rna")
    before = x.copy()
    fig.save(tmp_path / "m.png")
    assert (np.asarray(fig.payload["x"]) == before).all()   # static export does not modify the payload


def test_trajectories3d_gaps_are_not_zeros():
    ids = [f"S{i}" for i in range(6)]
    samples = pd.DataFrame({"timepoint": [1, 2, 3, 1, 2, 3], "site": ["gut"] * 3 + ["skin"] * 3},
                           index=pd.Index(ids, name="sample_id"))
    X = pd.DataFrame({"v1": [5.0, 0.0, "NA", 2.0, 2.0, 4.0]}, index=ids)
    d = vm.MosaicData(samples=samples)
    d.add_modality("viral", X, orientation="samples_by_features", na_tokens={"NA": "missing"})
    fig = vm.pl.trajectories3d(d, feature="v1", value="detection")
    gut = next(s for s in fig.payload["series"] if s["name"] == "gut")
    assert gut["z"][0] == 1.0 and gut["z"][1] == 0.0      # an observed zero is a zero
    assert np.isnan(gut["z"][2]) and gut["n"][2] == 0      # a missing cell is a gap, not a zero
    ab = vm.pl.trajectories3d(d, feature="v1", value="abundance", summary="median")
    skin = next(s for s in ab.payload["series"] if s["name"] == "skin")
    assert skin["z"] == [2.0, 2.0, 4.0]
    with pytest.raises(ValueError):
        vm.pl.trajectories3d(d, feature="v1", value="rate")


def test_prevalence3d_matches_tl(cohort, tmp_path):
    fig = vm.pl.prevalence3d(cohort, groupby="site", top=5)
    p = fig.payload
    groups, feats = p["axes"]["x"]["categories"], p["axes"]["y"]["categories"]
    assert len(p["z"]) == len(groups) * len(feats) == 5 * len(groups)
    ref = vm.tl.prevalence(cohort, groupby="site").set_index(["feature_id", "group"])["prevalence"]
    for xi, yi, z in zip(p["x"], p["y"], p["z"]):
        assert z == pytest.approx(ref[(feats[int(yi)], groups[int(xi)])], abs=1e-6)
    fig.save(tmp_path / "p.png")
    with pytest.raises(KeyError):
        vm.pl.prevalence3d(cohort, groupby="site", features=["not_a_feature"])


def test_scene3d_renderer_registered():
    from importlib.resources import files

    js = (files("viromosaic") / "_assets" / "viromosaic.js").read_text()
    assert "scene3d: sceneView" in js


# ------------------------------------------------------------------ WebGL scenes
@pytest.fixture(scope="module")
def genomic_cohort():
    d = vm.datasets.synthetic(n_participants=6, n_features=60, seed=4)
    vm.datasets.add_synthetic_genomics(d)
    return d


def _gpu_ok(fig, tmp_path, name):
    assert fig.view == "scene3d" and fig.spec["renderer"] == "webgl" and fig.payload["mark"] == "layers"
    assert fig.validate() == []
    fig.save(tmp_path / f"{name}.png")
    assert "scene3d" in fig.save(tmp_path / f"{name}.html").read_text()


def test_gpu_views_build_and_export(genomic_cohort, tmp_path):
    d = genomic_cohort
    feat = vm.tl.prevalence(d).sort_values("prevalence").iloc[-10]["feature_id"]
    _gpu_ok(vm.pl.geo_map3d(d, value=f"detection:{feat}"), tmp_path, "geo")
    _gpu_ok(vm.pl.coverage3d(d, groupby="site", bins=40), tmp_path, "cov")
    _gpu_ok(vm.pl.embedding_terrain(d, feature=feat, grid=24), tmp_path, "terrain")
    _gpu_ok(vm.pl.phylogeny3d(d), tmp_path, "tree")


def _samples(n, **cols):
    ids = [f"S{i}" for i in range(n)]
    return ids, pd.DataFrame(cols, index=pd.Index(ids, name="sample_id"))


def test_coverage3d_drops_untracked_samples_and_separates_groups():
    ids, samples = _samples(4, site=["a", "a", "b", "b"])
    d = vm.MosaicData(samples=samples)
    rows = [pd.DataFrame({"seqid": "g1", "start": [0, 500], "end": [500, 1000], "value": [v, v], "sample": s})
            for s, v in (("S0", 10.0), ("S1", 0.0), ("S2", 5.0))]          # S3 has no track
    d.coverage = pd.concat(rows, ignore_index=True)
    fig = vm.pl.coverage3d(d, samples=ids, groupby="site", bins=4)
    surf = fig.payload["layers"][0]
    labels = surf["hover"]["y"]
    assert "S3" not in labels and labels.count(None) == 1               # one empty row between a and b
    assert surf["ny"] == 4 and surf["nx"] == 4
    z = np.asarray(surf["z"]).reshape(surf["ny"], surf["nx"])
    gap = labels.index(None)
    assert np.isnan(z[gap]).all() and np.isfinite(np.delete(z, gap, axis=0)).all()
    assert surf["select"]["row_samples"] == labels
    assert any("1 requested sample" in n for n in fig.spec["notes"])
    assert any("zero depth" in n and "33%" in n for n in fig.spec["notes"])  # S1's windows, gap row excluded


def test_embedding_terrain_holes_and_unobserved_samples():
    rng = np.random.default_rng(0)
    ids, samples = _samples(40)
    d = vm.MosaicData(samples=samples)
    a = rng.normal(0, 0.05, (20, 2)) + [-1, 0]
    b = rng.normal(0, 0.05, (20, 2)) + [1, 0]
    d.embeddings["e"] = pd.DataFrame(np.vstack([a, b]), index=ids, columns=["E1", "E2"])
    vals = [3.0] * 20 + ["NA"] * 20                                        # cluster b: never observed
    d.add_modality("v", pd.DataFrame({"f": vals}, index=ids), orientation="samples_by_features",
                   na_tokens={"NA": "missing"})
    fig = vm.pl.embedding_terrain(d, feature="f", basis="e", grid=21)
    surf, pts = fig.payload["layers"]
    S = np.asarray(surf["z"]).reshape(21, 21)
    xs = np.asarray(surf["xs"])
    assert np.isnan(S[:, xs > 0.5]).all()          # no observed sample near cluster b: holes, not zeros
    assert np.isfinite(S[:, xs < -0.5]).any()
    states = pts["hover"]["rows"][0][1]
    assert states.count("not observed") == 20 and states.count("detected") == 20
    with pytest.raises(ValueError):
        vm.pl.embedding_terrain(d, feature="f", basis="e", value="other")


def test_phylogeny3d_columns_only_on_tips_in_data():
    ids, samples = _samples(3)
    d = vm.MosaicData(samples=samples)
    d.add_modality("v", pd.DataFrame({"f1": [1.0, 0.0, 2.0], "f2": [0.0, 0.0, 1.0]}, index=ids),
                   orientation="samples_by_features")
    d.add_phylogeny("((f1:1,f2:1):1,x9:1);")
    fig = vm.pl.phylogeny3d(d, color=None)
    cols = next(L for L in fig.payload["layers"] if L["type"] == "columns")
    assert sorted(cols["select"]["features"]) == ["f1", "f2"]
    assert np.asarray(cols["heights"]).shape == (2,)
    assert any("1 tips are not in v" in n for n in fig.spec["notes"])


def test_geo_map3d_disc_scales_with_samples():
    ids, samples = _samples(5, latitude=[10.0, 40, 40, 40, 40], longitude=[0.0, 20, 20, 20, 20])
    d = vm.MosaicData(samples=samples)
    fig = vm.pl.geo_map3d(d)
    discs = next(L for L in fig.payload["layers"] if L["id"] == "effort")
    sizes = dict(zip(discs["hover"]["rows"][0][1], discs["radius"]))   # n samples -> disc radius
    assert sizes[4] > sizes[1]
    cols = next(L for L in fig.payload["layers"] if L["type"] == "columns")
    assert sorted(len(s) for s in cols["select"]["samples"]) == [1, 4]
