"""v0.3: sparse computation paths, tile pyramid / server, WebGL integration."""
import io
import json
import re

import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp

import viromosaic as vm
from viromosaic.data.modality import Modality
from viromosaic.data.states import ObsState


@pytest.fixture(scope="module")
def big():
    d = vm.datasets.synthetic_large(1500, 6000, 0.01, missing_rate=5e-4, seed=3)
    vm.pp.normalize(d, method="relative_abundance")
    return d


def _dense(d, layer="raw"):
    return d.modality().to_samples(d.samples.index, layer)


# ------------------------------------------------------------ alignment
def test_aligned_replicates_match_reference():
    X = np.array([[1, 0, 4], [3, 0, 0], [0, 2, 0], [5, 5, 5]], float)
    S = np.zeros_like(X, dtype=np.int8)
    S[1, 2] = ObsState.MISSING       # replicate 2 of s1 missing at f2
    S[2, 0] = ObsState.BELOW_DETECTION
    X[S != 0] = 0
    mod = Modality("m", sp.csr_matrix(X), ["a1", "a2", "a3", "a4"], ["f0", "f1", "f2"], states=sp.csr_matrix(S),
                   sample_map={"a1": "s1", "a2": "s1", "a3": "s2", "a4": "s3"})
    v, st = mod.to_samples(["s1", "s2", "s3", "s4"])
    np.testing.assert_allclose(v[0], [2.0, 0.0, 4.0])          # f2 averaged over the one observed replicate
    assert st[1, 0] == ObsState.BELOW_DETECTION and np.isnan(v[1, 0])
    assert (st[3] == ObsState.NOT_ASSAYED).all() and np.isnan(v[3]).all()
    A = mod.aligned(["s1", "s2", "s3", "s4"])
    assert A.assayed.tolist() == [True, True, True, False]
    np.testing.assert_array_equal(A.n_observed_per_feature(), [2, 3, 3])
    np.testing.assert_array_equal(A.n_detected_per_feature(), [2, 2, 2])


def test_state_counts_sparse(big):
    m = big.modality()
    sc = m.state_counts()
    st = m.state_array()
    X = m.layer("raw").toarray()
    assert sc["missing"] == int((st == 1).sum())
    assert sc["positive"] == int(((X > 0) & (st == 0)).sum())
    assert sc["observed_zero"] == int(((X == 0) & (st == 0)).sum())


# ------------------------------------------------- sparse == dense reference
def test_alpha_diversity_matches_dense(big):
    out = vm.tl.alpha_diversity(big, metrics=["richness", "shannon", "simpson", "chao1"])
    v, st = _dense(big)
    X = np.where(st == 0, v, 0.0)
    tot = X.sum(1, keepdims=True)
    P = np.divide(X, tot, out=np.zeros_like(X), where=tot > 0)
    with np.errstate(divide="ignore", invalid="ignore"):
        sh = -(np.where(P > 0, P * np.log(P), 0)).sum(1)
    np.testing.assert_allclose(out["shannon"], sh, rtol=1e-10)
    np.testing.assert_allclose(out["simpson"], 1 - (P ** 2).sum(1), rtol=1e-10)
    np.testing.assert_array_equal(out["richness"], (X > 0).sum(1))
    np.testing.assert_array_equal(out["n_nonobserved"], (st != 0).sum(1))


def test_prevalence_and_filter_match_dense(big):
    P = vm.tl.prevalence(big, groupby="group")
    v, st = _dense(big)
    g = big.samples["group"].to_numpy()
    for name in ("G0", "G2"):
        m = g == name
        obs = st[m] == 0
        det = obs & (np.nan_to_num(v[m]) > 0)
        sub = P[P.group == name]
        np.testing.assert_array_equal(sub["n_observed"], obs.sum(0))
        np.testing.assert_array_equal(sub["n_detected"], det.sum(0))


def test_aggregate_matches_dense(big):
    A = big.aggregate("family")
    v, st = _dense(big)
    labels = big.taxonomy_labels("family", big.modality().var_names).to_numpy()
    fam = A.columns[0]
    cols = labels == fam
    ref = np.where(st[:, cols] == 0, v[:, cols], 0).sum(1)
    np.testing.assert_allclose(A[fam].to_numpy(), ref)


def test_normalize_stays_sparse_and_matches(big):
    m = big.modality()
    R = m.layer("relative_abundance")
    assert sp.issparse(R) and R.nnz <= m.layer("raw").nnz
    rows = np.asarray(R.sum(axis=1)).ravel()
    np.testing.assert_allclose(rows[rows > 0], 1.0)
    with pytest.raises(ValueError, match="dense"):
        vm.pp.normalize(big, method="clr", max_dense_cells=1e5)


def test_sparse_jaccard_matches_pairwise_reference(big):
    sub = big.subset(samples=big.samples.index[:60])
    key = vm.tl.beta_diversity(sub, metric="jaccard")
    D = sub.distances[key].to_numpy()
    v, st = sub.modality().to_samples(sub.distances[key].index)
    obs = st == 0
    B = np.nan_to_num(v) > 0
    for i, j in [(0, 1), (3, 17), (10, 59)]:
        both = obs[i] & obs[j]
        a, b = B[i] & both, B[j] & both
        u = (a | b).sum()
        assert D[i, j] == pytest.approx(1 - (a & b).sum() / u if u else 0.0)


def test_dense_metrics_refuse_huge(big):
    with pytest.raises(ValueError, match="dense"):
        vm.tl.beta_diversity(big, metric="braycurtis", max_dense_cells=1e6)


def test_sparse_pca_matches_dense(big):
    sub = big.subset(samples=big.samples.index[:300])
    dense = vm.tl.pca(sub, layer="relative_abundance", n_components=3, key_added="d").to_numpy()
    sparse = vm.tl.pca(sub, layer="relative_abundance", n_components=3, key_added="s", max_dense_cells=0).to_numpy()
    for k in range(3):  # equal up to sign
        assert abs(np.corrcoef(dense[:, k], sparse[:, k])[0, 1]) > 0.999


def test_block_summary_sparse_matches_dense():
    rng = np.random.default_rng(0)
    X = (rng.random((50, 40)) < 0.1) * rng.integers(1, 100, (50, 40)).astype(float)
    S = (rng.random((50, 40)) < 0.03).astype(np.uint8)
    X[S != 0] = 0
    valid = np.ones(50, bool)
    rb, cb = np.arange(50) * 7 // 50, np.arange(40) * 5 // 40
    a = vm.tl.block_summary(X, S, 7, 5)
    b = vm.tl.block_summary_sparse(sp.csr_matrix(X), sp.csr_matrix(S.astype(np.int8)), rb, cb, 7, 5, row_valid=valid)
    for k in ("n", "mean", "max", "min", "prevalence", "missing"):
        np.testing.assert_allclose(np.nan_to_num(a[k]), np.nan_to_num(b[k]), err_msg=k)


def test_accumulation_matches_bruteforce(big):
    sub = big.subset(samples=big.samples.index[:80])
    A = vm.tl.accumulation(sub, permutations=1, random_state=7)
    v, st = sub.modality().to_samples(sub.samples.index)
    det = (st == 0) & (np.nan_to_num(v) > 0)
    order = np.random.default_rng(7).permutation(len(det))
    ref = np.logical_or.accumulate(det[order], axis=0).sum(1)
    np.testing.assert_allclose(A["mean"].to_numpy(), ref)


def test_heatmap_multiscale_path(big):
    fig = vm.pl.heatmap(big, groupby="group", max_dense_cells=1e5, max_rows=100, max_cols=200)
    p = fig.payload
    assert p["agg"]["rows_full"] == big.modality().shape[1] and p["values"].shape == (100, 200)
    assert sum(len(m) for m in p["row_members"]) == big.modality().shape[1]
    assert sum(len(m) for m in p["agg"]["col_members"]) == big.n_samples
    assert "Multiscale" in fig.spec["notes"][0]
    # max >= mean wherever observed
    ok = np.isfinite(p["agg"]["max"]) & np.isfinite(p["agg"]["mean"])
    assert (p["agg"]["max"][ok] >= p["agg"]["mean"][ok] - 1e-6).all()


def test_association_streams_large_x(big):
    big.add_modality("prot", pd.DataFrame(np.random.default_rng(0).normal(size=(big.n_samples, 3)),
                                          index=big.samples.index, columns=["p1", "p2", "p3"]),
                     feature_type="protein", measurement="log2_intensity", orientation="samples_by_features")
    res = vm.stats.association(big, x_modality="viral_dna", y_modality="prot", min_pairs=200)
    assert len(res) > 0 and res["n"].min() >= 200


# ------------------------------------------------------------- tiles
def test_tile_pyramid_levels_are_consistent(big):
    from viromosaic.tiles import TilePyramid

    P = TilePyramid(big, groupby="group", tile=64)
    assert P.zmax >= 1
    fine = P.compute(P.zmax, 0, 0)
    # finest level: one cell per matrix cell, equals transformed data
    A = P.A
    r, c = 3, 5
    i, j = P.col_order[c], P.row_order[r]
    if A.S[i, j] == 0:
        assert fine["mean"][r, c] == pytest.approx(P._tf(np.array([A.X[i, j]]))[0], rel=1e-5)
    # coarse block mean equals the mean of its finer cells over observed cells
    coarse = P.compute(P.zmax - 1, 0, 0)
    blk = fine["mean"][:2, :2][fine["state"][:2, :2] == 0]
    nn = fine["n"][:2, :2][fine["state"][:2, :2] == 0]
    if nn.sum():
        assert coarse["mean"][0, 0] == pytest.approx((blk * nn).sum() / nn.sum(), rel=1e-5)
    assert P.vmin == pytest.approx(P.t0) and P.vmax > P.vmin


def test_server_endpoints(big):
    pytest.importorskip("fastapi")
    pa = pytest.importorskip("pyarrow")
    pytest.importorskip("httpx")
    from fastapi.testclient import TestClient

    vm.tl.pca(big, n_components=2, layer="relative_abundance")
    app = vm.server.create_app(big, groupby="group")
    c = TestClient(app)
    html = c.get("/").text
    assert "/assets/viromosaic-gl.js" in html and "heatmap_tiles" in html
    man = c.get("/api/manifest").json()
    assert man["n_samples"] == big.n_samples and "main" in man["tiles"]
    meta = c.get("/api/tiles/main/meta").json()
    t = pa.ipc.open_stream(io.BytesIO(c.get("/api/tiles/main/0/0/0.arrow").content)).read_all()
    assert t.num_rows == int(t.schema.metadata[b"rows"]) * int(t.schema.metadata[b"cols"])
    assert set(t.column_names) == {"mean", "max", "prevalence", "n", "missing", "state"}
    ax = pa.ipc.open_stream(io.BytesIO(c.get("/api/tiles/main/axes.arrow").content)).read_all()
    assert ax.num_rows == meta["rows"] + meta["cols"]
    emb = pa.ipc.open_stream(io.BytesIO(c.get("/api/embeddings/pca.arrow").content)).read_all()
    assert "group" in emb.column_names and emb.num_rows == big.n_samples
    assert c.get("/api/tiles/main/99/0/0.arrow").status_code == 404
    assert c.get("/api/tiles/nope/meta").status_code == 404
    assert c.get("/assets/viromosaic-gl.js").status_code == 200


# --------------------------------------------------------- WebGL hooks
def test_large_scatters_switch_to_webgl_and_inline_bundle(big):
    fig = vm.pl.prevalence(big)
    assert fig.spec["renderer"] == ("webgl" if len(fig.payload["x"]) > 20000 else "canvas")
    small = vm.pl.embedding(big, basis="pca", color="group") if "pca" in big.embeddings else None
    if small is not None:
        assert small.spec["renderer"] == "canvas"
    fig.spec["renderer"] = "webgl"
    html = fig.to_html()
    assert "ViromosaicGL" in html  # bundle inlined for offline use


def test_tiled_heatmap_figure_strips_private_payload(big):
    fig = vm.pl.tiled_heatmap(big, groupby="group")
    d = fig.to_dict()
    assert "_pyramid" not in d["payload"] and d["payload"]["meta"]["rows"] == big.modality().shape[1]
    json.dumps(vm.pl.figure.encode(d))
