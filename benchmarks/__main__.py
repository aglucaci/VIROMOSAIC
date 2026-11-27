"""python -m benchmarks [--quick] [--suite scaling,loading,aggregation,reproducibility]

Writes JSON to benchmarks/results/ and a Markdown summary to benchmarks/RESULTS.md.
The browser rendering benchmark is separate: see benchmarks/rendering/README.md.
"""
from __future__ import annotations

import argparse
import importlib
import json

from ._harness import ROOT, environment

SUITES = ["scaling", "loading", "aggregation", "reproducibility"]


def main(argv=None):
    ap = argparse.ArgumentParser(prog="python -m benchmarks")
    ap.add_argument("--suite", default=",".join(SUITES))
    ap.add_argument("--quick", action="store_true", help="small sizes (CI smoke test)")
    a = ap.parse_args(argv)
    sections = []
    for name in a.suite.split(","):
        print(f"== {name}", flush=True)
        mod = importlib.import_module(f"benchmarks.{name}")
        _, path, md = mod.run(quick=a.quick)
        doc = (mod.__doc__ or "").strip()
        sections.append(f"## {name}\n\n{doc}\n\n{md}\n\n_raw: `{path.relative_to(ROOT)}`_\n")
    rend = ROOT / "benchmarks" / "results" / "rendering.json"
    if rend.exists():
        from ._harness import table

        rj = json.loads(rend.read_text())
        sections.append("## rendering (browser)\n\nMeasured with `benchmarks/rendering/` in "
                        f"{rj.get('user_agent', 'a browser')}.\n\n" +
                        f"Idle display frame: {rj.get('baseline_frame_ms')} ms; device-pixel ratio "
                        f"{rj.get('device_pixel_ratio')}. `script_ms` is VIROMOSAIC's own work per zoom step; "
                        "`frame_ms` also includes the browser's compositor.\n\n" +
                        table(rj["results"], ["view", "renderer", "n", "first_draw_ms", "script_ms_median",
                                              "script_ms_p95", "frame_ms_median", "fps_median"]) + "\n")
    env = environment()
    header = ("# Benchmark results\n\n" + ("**Quick mode (small sizes).**\n\n" if a.quick else "") +
              "| | |\n|---|---|\n" + "\n".join(f"| {k} | {v} |" for k, v in env.items()) + "\n\n")
    (ROOT / "benchmarks" / "RESULTS.md").write_text(header + "\n".join(sections))
    print(f"wrote {ROOT / 'benchmarks' / 'RESULTS.md'}")


if __name__ == "__main__":
    main()
