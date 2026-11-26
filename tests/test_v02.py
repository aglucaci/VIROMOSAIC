import json
import re
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

import viromosaic as vm
from viromosaic.cli import main
from viromosaic.pl._common import samples_meta


# ------------------------------------------------------------- rarefaction
def test_rarefaction_exact_expectation_small_case(small_tables):
    d = vm.read(abundance=small_tables["abundance"], samples=small_tables["samples"])
    R = vm.tl.rarefaction(d, depths=[1, 2, 138])
    s1 = R[R.sample_id == "S001"].set_index("depth")["richness"]
    # S001 counts: 120, 18 (N = 138; the NA cell is excluded)
    assert s1[1] == pytest.approx(1.0)
    p_absent_18 = (120 / 138) * (119 / 137)          # C(120,2)/C(138,2)
    p_absent_120 = (18 / 138) * (17 / 137)
    assert s1[2] == pytest.approx(2 - p_absent_18 - p_absent_120)
    assert s1[138] == pytest.approx(2.0)
    assert "S005" not in set(R.sample_id)             # not assayed


def test_rarefaction_matches_monte_carlo(data):
    R = vm.tl.rarefaction(data, depths=[200])
    sid = R.sample_id.iloc[0]
    v, _ = data.modality().to_samples([sid])
    counts = np.rint(np.nan_to_num(v[0])).astype(int)
    pool = np.repeat(np.arange(len(counts)), counts)
    rng = np.random.default_rng(0)
    sim = np.mean([len(np.unique(rng.choice(pool, 200, replace=False))) for _ in range(3000)])
    assert R.richness.iloc[0] == pytest.approx(sim, rel=0.02)


def test_accumulation_monotone_and_ends_at_total(data):
    A = vm.tl.accumulation(data, groupby="site", permutations=20)
    for g, d in A.groupby("group"):
        assert (np.diff(d["mean"]) >= -1e-9).all()
        mod = data.modality()
        v, st = mod.to_samples(data.samples.index)
        m = (data.samples["site"] == g).to_numpy()
        total = ((st[m] == 0) & (np.nan_to_num(v[m]) > 0)).any(axis=0).sum()
        assert d["mean"].iloc[-1] == pytest.approx(total)
        assert d["sd"].iloc[-1] == pytest.approx(0)


def test_upset_intersections_partition_features(data):
    M = vm.tl.feature_sets(data, groupby="site", min_samples=2)
    I = vm.tl.intersections(M)
    assert I["size"].sum() == int(M.any(axis=1).sum())
    allf = sum(I["features"], [])
    assert len(allf) == len(set(allf))
    for r in I.itertuples():
        assert all(M.loc[f, list(r.sets)].all() and M.loc[f].sum() == len(r.sets) for f in r.features[:5])
    fig = vm.pl.upset(data, groupby="site", min_samples=2, max_intersections=3)
    p = fig.payload
    assert len(p["intersections"]) == 3 and p["hidden"] == I["size"].iloc[3:].sum()


def test_beta_matrix_is_symmetric_and_grouped(data):
    fig = vm.pl.beta_matrix(data, groupby="site")
    p = fig.payload
    M = np.asarray(p["values"])
    assert np.allclose(M, M.T) and np.allclose(np.diag(M), 0)
    assert p["row_entity"] == "sample" and p["rows"] == p["cols"]
    sites = data.samples.loc[p["rows"], "site"].tolist()
    assert sites == sorted(sites)


@pytest.mark.parametrize("fn,kw", [("rarefaction", {"color": "site"}), ("accumulation", {"groupby": "site"}),
                                   ("upset", {"groupby": "site"}), ("beta_matrix", {"groupby": "site"})])
def test_new_views_export(data, tmp_path, fn, kw):
    fig = getattr(vm.pl, fn)(data, **kw)
    for ext in ("png", "svg", "html"):
        assert fig.save(tmp_path / f"x.{ext}").stat().st_size > 500


# ------------------------------------------------------------- filtering
def _js_filter(meta, state):
    """Reference implementation of the browser filter semantics (mirrors viromosaic.js)."""
    cols = {c["name"]: c for c in meta["columns"]}
    keep = []
    for r, sid in enumerate(meta["ids"]):
        ok = True
        for cl in state:
            c = cols[cl["column"]]
            if c["kind"] == "categorical":
                k = int(np.asarray(c["codes"])[r])
                ok &= k >= 0 and c["categories"][k] in cl["values"]
            else:
                v = c["values"][r]
                ok &= v is not None and (cl.get("min") is None or v >= cl["min"]) and (cl.get("max") is None or v <= cl["max"])
        if ok:
            keep.append(sid)
    return keep


def test_samples_meta_and_query_equivalence(data):
    data.samples.loc[data.samples.index[:5], "site"] = np.nan  # missing values must be excluded, like pandas
    meta = samples_meta(data)
    names = {c["name"]: c for c in meta["columns"]}
    assert names["site"]["kind"] == "categorical" and names["sequencing_depth"]["kind"] == "numeric"
    assert names["cohort"]["pyreprs"] == ["'A'", "'B'"]
    state = [{"column": "site", "values": ["gut", "oral"]}, {"column": "sequencing_depth", "min": 1.5e6},
             {"column": "cohort", "values": ["A"]}]
    js = _js_filter(meta, state)
    q = "site in ['gut', 'oral'] and sequencing_depth >= 1500000.0 and cohort == 'A'"
    assert js == list(data.query_samples(q).samples.index)


def test_numeric_like_categoricals_emit_valid_python(data):
    data.samples["flag"] = data.samples["timepoint"] > 1
    meta = samples_meta(data)
    flag = next(c for c in meta["columns"] if c["name"] == "flag")
    assert flag["pyreprs"] == ["False", "True"]
    assert len(data.query_samples("flag == True").samples) == int(data.samples["flag"].sum())


# ------------------------------------------------------ selections/bookmarks
def test_load_selection_list_and_apply(data, tmp_path):
    exported = [{"name": "current", "samples": [], "features": [], "query": "", "filter": []},
                {"name": "gut-early", "samples": list(data.samples.index[:2]), "features": ["vOTU_00001"],
                 "query": "site == 'gut'", "filter": [{"column": "site", "values": ["gut"]}]}]
    p = tmp_path / "sel.json"
    p.write_text(json.dumps(exported))
    sels = data.load_selection(p)
    assert [s.name for s in sels] == ["current", "gut-early"]
    assert data.selections["gut-early"].query == "site == 'gut'"
    sub = data.apply_selection("gut-early")
    assert set(sub.samples["site"]) == {"gut"} and list(sub.modality().var_names) == ["vOTU_00001"]
    data.write(tmp_path / "w.vmz")
    assert vm.read(tmp_path / "w.vmz").selections["gut-early"].filter == exported[1]["filter"]


def test_pages_embed_filter_metadata_and_selections(data, tmp_path):
    data.save_selection("pre", samples=data.samples.index[:2])
    out = vm.explore(data, output=tmp_path / "e.html", open_browser=False)
    doc = json.loads(re.search(r'id="vm-data">(.*?)</script>', out.read_text(), re.S).group(1).replace("<\\/", "</"))
    assert doc["samples_meta"]["ids"] == list(data.samples.index)
    assert [s["name"] for s in doc["selections"]] == ["pre"]
    assert doc["key"]
    assert any(f["spec"]["view"] == "upset" for f in doc["figures"])


def test_single_figure_pages_have_no_dataset_payload(data):
    html = vm.pl.embedding(data, color="site").to_html()
    doc = json.loads(re.search(r'id="vm-data">(.*?)</script>', html, re.S).group(1).replace("<\\/", "</"))
    assert "samples_meta" not in doc


# ---------------------------------------------------------------- widget
def test_widget_two_way_state(data):
    pytest.importorskip("anywidget")
    data.save_selection("pre", samples=data.samples.index[:2])
    w = vm.widgets.Explorer(data, views=["embedding", "taxonomy", "upset", "rarefaction"])
    assert [s["name"] for s in w.saved_selections] == ["pre"]
    assert "export default" in w._esm and "globalThis.VM" in w._esm
    w.select(samples=list(data.samples.index[:3]), features=["vOTU_00002"])
    assert w.selection.samples == list(data.samples.index[:3])
    w.filter_query = "site == 'gut'"
    sub = w.subset()
    assert set(sub.samples["site"]) <= {"gut"} and list(sub.modality().var_names) == ["vOTU_00002"]
    sel = w.save_selection("mine")
    assert sel.query == "site == 'gut'" and data.selections["mine"].samples == sel.samples
    w.saved_selections = w.saved_selections + [{"name": "browser", "samples": ["x"], "features": []}]
    assert "browser" in {s.name for s in w.sync_saved()}
    with pytest.raises(ValueError):
        vm.widgets.Explorer(data, views=["nonsense"])


def test_widget_unavailable_message(monkeypatch):
    from viromosaic import widgets

    if widgets.anywidget is not None:
        pytest.skip("anywidget installed")
    with pytest.raises(ImportError, match="anywidget"):
        widgets.Explorer(None)


# ------------------------------------------------------------- JS sanity
@pytest.mark.skipif(shutil.which("node") is None, reason="node not available")
def test_renderer_parses():
    js = Path(vm.__file__).parent / "_assets" / "viromosaic.js"
    subprocess.run(["node", "--check", str(js)], check=True)


def test_cli_exports_new_views(tmp_path):
    ws = tmp_path / "d.vmz"
    assert main(["demo", "-o", str(ws)]) == 0
    for view in ("rarefaction", "accumulation", "upset", "beta_matrix"):
        assert main(["export", str(ws), "--view", view, "--groupby", "site", "--format", "png",
                     "-o", str(tmp_path / f"{view}.png")]) == 0
    assert main(["export", str(ws), "--view", "upset", "-o", str(tmp_path / "u.svg")]) == 2
