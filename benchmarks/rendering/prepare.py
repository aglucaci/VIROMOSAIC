"""Write filter_doc.json for the browser benchmark: a dataset document plus random filter states
and the samples pandas selects for each (`data.query_samples`), to check browser/Python agreement."""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "src"))


def main(n_filters: int = 200, seed: int = 0):
    import viromosaic as vm
    from viromosaic.pl._common import samples_meta
    from viromosaic.pl.figure import build_document

    d = vm.datasets.synthetic(seed=seed)
    vm.tl.alpha_diversity(d)
    meta = samples_meta(d)
    rng = np.random.default_rng(seed)
    cases = []
    cols = meta["columns"]
    for _ in range(n_filters):
        state, parts = [], []
        for c in rng.choice(len(cols), size=int(rng.integers(1, 4)), replace=False):
            c = cols[int(c)]
            if c["kind"] == "categorical":
                k = rng.choice(len(c["categories"]), size=int(rng.integers(1, len(c["categories"]) + 1)), replace=False)
                vals = [c["categories"][int(i)] for i in sorted(k)]
                state.append({"column": c["name"], "values": vals})
                if len(vals) < len(c["categories"]):
                    reprs = [c["pyreprs"][int(i)] for i in sorted(k)]
                    parts.append(f"`{c['name']}` in [{', '.join(reprs)}]")
            else:
                lo, hi = (float(v) for v in sorted(rng.uniform(c["min"], c["max"], 2)))
                state.append({"column": c["name"], "min": float(lo), "max": float(hi)})
                parts.append(f"`{c['name']}` >= {lo!r} and `{c['name']}` <= {hi!r}")
        q = " and ".join(parts)
        expected = list(d.query_samples(q).samples.index) if q else list(d.samples.index)
        cases.append({"state": state, "query": q, "expected": expected})
    doc = build_document([vm.pl.embedding(d, color="site")], title="filter check", data=d)
    (HERE / "filter_doc.json").write_text(json.dumps({"doc": doc, "cases": cases}))
    print(f"wrote {HERE / 'filter_doc.json'} ({len(cases)} filters)")


if __name__ == "__main__":
    main()
