import json
import re
from pathlib import Path

import numpy as np
import pytest

import viromosaic as vm
from viromosaic.cli import main

VIEWS = [
    ("heatmap", dict(groupby="site", top_features=40)),
    ("heatmap", dict(feature_rank="family", groupby="site")),
    ("heatmap", dict(max_rows=20, max_cols=30)),
    ("embedding", dict(color="site")),
    ("embedding", dict(color="proteomics:PROT001")),
    ("composition", dict(groupby="site")),
    ("composition", dict()),
    ("diversity", dict(groupby="site", kind="violin")),
    ("prevalence", dict()),
    ("rank_abundance", dict(groupby="site")),
    ("modality_comparison", dict(x="viral_dna", y="viral_rna")),
    ("scatter", dict(x="sequencing_depth", y="timepoint", color="site")),
]


@pytest.mark.parametrize("view,kw", VIEWS)
def test_views_export_all_formats(data, tmp_path, view, kw):
    fig = getattr(vm.pl, view)(data, **kw)
    assert isinstance(fig, vm.pl.Figure)
    for ext in ("html", "json", "png", "svg"):
        p = fig.save(tmp_path / f"f.{ext}")
        assert p.stat().st_size > 500
    html = (tmp_path / "f.html").read_text()
    assert "VM.mount" in html and "<script src=" not in html  # self-contained, no network
    code = fig.python_code()
    assert code.startswith(fig.spec["call"]["function"])


def test_spec_matches_schema(data):
    jsonschema = pytest.importorskip("jsonschema")
    schema = json.loads((Path(__file__).parents[1] / "schemas" / "visualization.schema.json").read_text())
    for view, kw in VIEWS:
        jsonschema.validate(getattr(vm.pl, view)(data, **kw).spec, schema)


def test_heatmap_keeps_states_and_aggregates(data):
    fig = vm.pl.heatmap(data, top_features=30)
    p = fig.payload
    assert p["states"].shape == p["values"].shape
    agg = vm.pl.heatmap(data, max_rows=10, max_cols=12).payload["agg"]
    assert agg is not None and agg["rows_full"] == data.modality().shape[1]
    members = sum((len(m) for m in agg["col_members"]), 0)
    assert members == data.n_samples


def test_not_assayed_samples_visible_in_rna_heatmap(data):
    p = vm.pl.heatmap(data, modality="viral_rna", top_features=20, cluster_samples=False).payload
    assert (p["states"] == 3).all(axis=0).sum() > 0  # whole columns not assayed, shown explicitly


def test_composition_keeps_unclassified_separate(data):
    p = vm.pl.composition(data, top_n=2).payload
    assert any(t.startswith("Unclassified") for t in p["taxa"])
    m = np.nan_to_num(p["matrix"]).sum(axis=1)
    np.testing.assert_allclose(m[p["assayed"]], 1.0, atol=1e-5)


def test_dashboard_and_report(data, tmp_path):
    db = vm.Dashboard(data, title="t")
    db.add(vm.pl.embedding(data, color="site"), position=(0, 0)).add(vm.pl.heatmap(data, top_features=20), (0, 1))
    html = db.save(tmp_path / "d.html").read_text()
    assert html.count('data-vm-fig="') == 2
    out = vm.report.create(data, output=tmp_path / "r.html")
    text = out.read_text()
    assert "Methods and provenance" in text and "Synthetic data" in text
    n = len(re.findall(r'data-vm-fig="\d+"', text))
    doc = json.loads(re.search(r'id="vm-data">(.*?)</script>', text, re.S).group(1).replace("<\\/", "</"))
    assert n == len(doc["figures"]) >= 6


def test_explore_writes_file(data, tmp_path):
    out = vm.explore(data, output=tmp_path / "e.html", open_browser=False)
    assert out.exists() and "vm-data" in out.read_text()


def test_plugin_registration(tmp_path):
    from viromosaic.plugins import register_visualization

    @register_visualization("toy_view", required_fields=["x"], js="VM.registerView('toy_view', c => ({draw(){}, resize(){}, canvas(){return document.createElement('canvas')}}));")
    def toy(values):
        return {"x": np.asarray(values, dtype=float)}

    fig = vm.pl.custom("toy_view", [1, 2, 3])
    html = fig.to_html()
    assert "registerView('toy_view'" in html


def test_cli_end_to_end(small_tables, tmp_path, capsys):
    ws = tmp_path / "s.vmz"
    assert main(["import", "--abundance", str(small_tables["abundance"]), "--samples", str(small_tables["samples"]),
                 "--taxonomy", str(small_tables["taxonomy"]), "-o", str(ws)]) == 0
    assert main(["validate", str(ws)]) == 0
    assert main(["info", str(ws), "--provenance"]) == 0
    assert main(["export", str(ws), "--view", "composition", "--format", "svg", "-o", str(tmp_path / "c.svg")]) == 0
    assert (tmp_path / "c.svg").exists()
    assert main(["report", str(ws), "-o", str(tmp_path / "r.html")]) == 0
    assert main(["explore", str(ws), "--no-browser", "-o", str(tmp_path / "e.html")]) == 0
    assert main(["init", str(tmp_path / "study")]) == 0
    assert main(["validate", str(tmp_path / "missing.vmz")]) == 2


def test_cli_demo(tmp_path):
    assert main(["demo", "-o", str(tmp_path / "demo.vmz")]) == 0
    assert vm.read(tmp_path / "demo.vmz").n_samples > 0


def test_modality_comparison_keeps_single_assay_detections(tmp_path):
    """A pair detected by one assay only has a zero on a log axis; it must still be drawn
    (on a 'not detected' line), not silently dropped."""
    import numpy as np
    import pandas as pd

    ids = [f"S{i}" for i in range(4)]
    a = pd.DataFrame({"f1": [1.0, 2.0, 0.0, 5.0], "f2": [0.0, 0.0, 3.0, 4.0]}, index=ids)
    b = pd.DataFrame({"f1": [10.0, 0.0, 0.0, 50.0], "f2": [7.0, 0.0, 0.0, 40.0]}, index=ids)
    d = vm.MosaicData(samples=pd.DataFrame(index=pd.Index(ids, name="sample_id")))
    d.add_modality("shotgun", a, orientation="samples_by_features")
    d.add_modality("capture", b, orientation="samples_by_features")
    fig = vm.pl.modality_comparison(d, x="shotgun", y="capture", color=None)
    x, y = np.asarray(fig.payload["x"]), np.asarray(fig.payload["y"])
    assert len(x) == 6                                         # every pair positive in either assay
    assert ((x > 0) & (y == 0)).sum() == 2 and ((x == 0) & (y > 0)).sum() == 1
    assert fig.payload["x_floor"] == 0.1 and fig.payload["y_floor"] == 0.1   # a decade below min positive
    assert any("not detected" in n for n in fig.spec["notes"])
    assert not any("RNA/DNA" in n for n in fig.spec["notes"])  # only for RNA vs DNA modalities
    fig.save(tmp_path / "mc.png")
    # the static renderer must not modify the payload while placing zeros
    assert (np.asarray(fig.payload["x"]) == x).all()
