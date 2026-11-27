"""The public API is frozen in tests/api/public_api.json. Any change fails here on purpose:
review it against API_STABILITY.md, then run `python scripts/api_snapshot.py --update`."""
import importlib.util
import json
import warnings
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("api_snapshot", ROOT / "scripts" / "api_snapshot.py")
api = importlib.util.module_from_spec(spec)
spec.loader.exec_module(api)


def test_public_api_matches_snapshot():
    old = json.loads((ROOT / "tests" / "api" / "public_api.json").read_text())
    d = api.diff(old, api.snapshot())
    assert not d, "Public API changed:\n" + "\n".join(d) + \
        "\nIf intentional: follow API_STABILITY.md, then `python scripts/api_snapshot.py --update`."


def test_every_public_module_declares_all():
    for m in api.MODULES:
        mod = importlib.import_module(m)
        assert hasattr(mod, "__all__"), m
        assert all(hasattr(mod, n) for n in mod.__all__), m


def test_deprecation_helpers():
    from viromosaic._compat import VIROMOSAICDeprecationWarning, deprecated, renamed_kwarg

    @deprecated("1.0", "2.0", alternative="new_fn")
    def old_fn(x):
        return x + 1

    @renamed_kwarg("groupby_col", "groupby", since="1.0", removed_in="2.0")
    def f(groupby=None):
        return groupby

    with pytest.warns(VIROMOSAICDeprecationWarning, match="new_fn"):
        assert old_fn(1) == 2
    with pytest.warns(VIROMOSAICDeprecationWarning, match="groupby_col"):
        assert f(groupby_col="site") == "site"
    with pytest.raises(TypeError):
        f(groupby_col="a", groupby="b")
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert f(groupby="site") == "site"


def test_plugin_entry_point_failure_is_isolated(monkeypatch):
    import viromosaic.plugins as P

    class EP:
        name = "broken"

        def load(self):
            raise ImportError("missing dependency")

    monkeypatch.setattr("importlib.metadata.entry_points", lambda **k: [EP()])
    with pytest.warns(RuntimeWarning, match="broken"):
        status = P.discover_plugins(force=True)
    assert status["broken"].startswith("ImportError")
    P._LOAD_ERRORS.pop("broken", None)


def test_workspace_refuses_newer_major_format(tmp_path):
    import viromosaic as vm

    d = vm.datasets.synthetic(n_participants=4, n_features=40)
    d.write(tmp_path / "w")
    m = json.loads((tmp_path / "w" / "manifest.json").read_text())
    m["schema_version"] = "2.0"
    (tmp_path / "w" / "manifest.json").write_text(json.dumps(m))
    with pytest.raises(ValueError, match="upgrade VIROMOSAIC"):
        vm.read_workspace(tmp_path / "w")


def test_figure_specs_validate(tmp_path):
    import viromosaic as vm

    d = vm.datasets.synthetic(n_participants=6, n_features=80)
    for fig in (vm.pl.heatmap(d, top_features=10), vm.pl.embedding(d, color="site"), vm.pl.phylogeny(d)):
        assert fig.validate() == []


def test_svg_sanitiser_allow_list():
    from viromosaic.pl.evo import sanitize_svg

    evil = ('<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink">'
            '<script>alert(1)</script><foreignObject><iframe src="x"/></foreignObject>'
            '<a href="javascript:alert(1)"><rect id="gut" onclick="alert(1)" onmouseover="x()" width="5" height="5"/></a>'
            '<use xlink:href="javascript:alert(2)"/><animate attributeName="href" to="javascript:alert(3)"/>'
            '<rect id="oral" style="fill:url(javascript:alert(4))"/><circle id="skin" r="3" fill="#123456"/></svg>')
    out = sanitize_svg(evil)
    low = out.lower()
    for bad in ("<script", "foreignobject", "iframe", "javascript:", "onclick", "onmouseover", "<animate", "<a "):
        assert bad not in low, bad
    assert 'id="skin"' in out and 'fill="#123456"' in out
    import pytest as _pt

    with _pt.raises(ValueError):
        sanitize_svg("<html><body/></html>")
    with _pt.raises(ValueError):      # not well-formed (unquoted handler): refused, not half-cleaned
        sanitize_svg('<svg xmlns="http://www.w3.org/2000/svg"><rect onclick=alert(1)/></svg>')


def test_anatomy_accepts_detection_key():
    import viromosaic as vm
    from viromosaic.datasets import BODY_SITES_SVG

    d = vm.datasets.synthetic(n_participants=6, n_features=80)
    p = vm.pl.anatomy(d, svg=BODY_SITES_SVG, value="detection:vOTU_00002").payload
    vals = [r["value"] for r in p["regions"] if r["value"] is not None]
    assert vals and all(0 <= v <= 1 for v in vals)
    s = d.get_sample_values("detection:viral_rna:vOTU_00002")
    assert s.isna().any() and set(s.dropna().unique()) <= {0.0, 1.0}


def test_h5mu_roundtrip_keeps_samples(tmp_path):
    pytest.importorskip("mudata")
    import viromosaic as vm

    d = vm.datasets.synthetic(n_participants=5, n_features=60)
    vm.io.write_h5mu(d, tmp_path / "d.h5mu")
    r = vm.io.read_h5mu(tmp_path / "d.h5mu")
    assert set(r.samples.index) == set(d.samples.index)
    assert r.modality("proteomics").sample_ids.isin(d.samples.index).all()
