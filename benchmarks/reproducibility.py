"""Agreement between Python and the browser code (design doc §18, "reproducibility").

1. Figure payload transport: arrays encoded by Python (base64 typed arrays) are decoded by the
   actual TypeScript decoder (`@viromosaic/core`, run in Node) and compared with the originals.
2. Tile transport: an Arrow tile from the Python pyramid decoded by the TypeScript decoder.
3. Colour: the browser's 256-entry viridis table vs matplotlib's viridis (static exports).
4. Filters: browser filter results vs `data.query_samples` (measured by the rendering harness,
   merged in when `results/rendering.json` exists).
"""
from __future__ import annotations

import json
import shutil
import subprocess
import tempfile
from pathlib import Path

import numpy as np

from ._harness import ROOT, save, table


def _ensure_core_built():
    if not (ROOT / "packages" / "core" / "dist" / "index.js").exists():
        subprocess.run(["npx", "tsc", "-b", "packages/core"], cwd=ROOT, check=True)


def run(quick: bool = False):
    import matplotlib

    import viromosaic as vm
    from viromosaic.pl.figure import encode
    from viromosaic.tiles import TilePyramid

    if shutil.which("node") is None:
        raise SystemExit("node is required for the reproducibility suite")
    _ensure_core_built()
    d = vm.datasets.synthetic_large(800 if quick else 3000, 4000 if quick else 20000, 0.01, seed=5)
    vm.pp.normalize(d, method="relative_abundance")
    hm = vm.pl.heatmap(d, groupby="group", top_features=150, cluster_samples=False).payload
    rng = np.random.default_rng(0)
    original = {"values_f64": np.asarray(hm["values"], np.float64), "states": np.asarray(hm["states"]),
                "codes": rng.integers(-1, 200, 5000).astype(np.int32), "big_f64": rng.lognormal(0, 6, 5000)}
    send = {"values_f64": original["values_f64"].astype(np.float32), "states": original["states"],
            "codes": original["codes"], "big_f64": original["big_f64"]}
    P = TilePyramid(d, groupby="group", tile=128)
    tile_py = P.compute(P.zmax - 1, 0, 0)
    rows = []
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        (tmp / "p.json").write_text(json.dumps(encode(send)))
        (tmp / "t.arrow").write_bytes(P.tile_arrow(P.zmax - 1, 0, 0))
        subprocess.run(["node", str(ROOT / "benchmarks" / "decode.mjs"), str(tmp / "p.json"), str(tmp / "t.arrow"),
                        str(tmp / "o.json")], cwd=ROOT, check=True)
        js = json.loads((tmp / "o.json").read_text())

    def cmp(name, py, jsv, kind):
        py = np.asarray(py, np.float64).ravel()
        jv = np.array([np.nan if v is None else v for v in jsv], np.float64)
        same_nan = np.array_equal(np.isnan(py), np.isnan(jv))
        ok = ~np.isnan(py)
        absd = float(np.max(np.abs(py[ok] - jv[ok]))) if ok.any() else 0.0
        reld = float(np.max(np.abs(py[ok] - jv[ok]) / np.maximum(np.abs(py[ok]), 1e-300))) if ok.any() else 0.0
        rows.append({"check": name, "kind": kind, "n": int(py.size), "nan_pattern_equal": same_nan,
                     "max_abs_diff": absd, "max_rel_diff": reld, "exact": bool(same_nan and absd == 0.0)})

    cmp("heatmap values (float32 transport)", send["values_f64"], js["payload"]["values_f64"], "vs sent float32")
    cmp("heatmap values vs float64 source", original["values_f64"], js["payload"]["values_f64"], "vs Python float64")
    cmp("observation states (uint8)", original["states"], js["payload"]["states"], "exact expected")
    cmp("category codes (int32, −1 = NA)", original["codes"], js["payload"]["codes"], "exact expected")
    cmp("wide-range values (float32)", original["big_f64"], js["payload"]["big_f64"], "vs Python float64")
    for k in ("mean", "max", "prevalence", "n", "missing", "state"):
        cmp(f"Arrow tile: {k}", tile_py[k], js["tile"][k], "exact expected")
    vir_js = np.asarray(js["viridis"], float).reshape(256, 3)
    vir_mpl = np.asarray(matplotlib.colormaps["viridis"](np.linspace(0, 1, 256))[:, :3]) * 255
    diff = np.abs(vir_js - vir_mpl)
    rows.append({"check": "viridis: browser LUT vs matplotlib", "kind": "colour (0–255)", "n": 256,
                 "nan_pattern_equal": True, "max_abs_diff": float(diff.max()), "max_rel_diff": float(diff.mean()),
                 "exact": False})
    rend = ROOT / "benchmarks" / "results" / "rendering.json"
    if rend.exists():
        rj = json.loads(rend.read_text())
        f = rj.get("filter_equivalence")
        if f:
            rows.append({"check": "browser filters vs data.query_samples", "kind": "set equality", "n": f["n_filters"],
                         "nan_pattern_equal": True, "max_abs_diff": float(f["mismatches"]), "max_rel_diff": 0.0,
                         "exact": f["mismatches"] == 0})
    for r in rows:
        print(f"  {r['check']:42s} n={r['n']:>7}  max|Δ|={r['max_abs_diff']:.3g}  rel={r['max_rel_diff']:.3g}  "
              f"exact={r['exact']}", flush=True)
    path = save("reproducibility", rows)
    return rows, path, table(rows, ["check", "kind", "n", "exact", "max_abs_diff", "max_rel_diff"])
