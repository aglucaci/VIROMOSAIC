"""Timing / memory harness shared by the suites."""
from __future__ import annotations

import datetime as _dt
import gc
import json
import os
import platform
import sys
import time
import tracemalloc
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))


def environment() -> dict:
    import numpy
    import pandas
    import scipy

    import viromosaic

    try:
        cpu = os.popen("sysctl -n machdep.cpu.brand_string 2>/dev/null").read().strip() or platform.processor()
    except Exception:  # pragma: no cover
        cpu = platform.processor()
    mem = None
    try:
        mem = int(os.popen("sysctl -n hw.memsize 2>/dev/null").read().strip() or 0) / 1e9 or None
    except Exception:  # pragma: no cover
        pass
    return {"viromosaic": viromosaic.__version__, "python": platform.python_version(), "numpy": numpy.__version__,
            "scipy": scipy.__version__, "pandas": pandas.__version__, "platform": platform.platform(),
            "cpu": cpu, "cpu_count": os.cpu_count(), "memory_gb": mem,
            "date": _dt.datetime.now(_dt.timezone.utc).isoformat(timespec="seconds")}


def measure(fn, *, repeat: int = 1, memory: bool = True) -> dict:
    """Best-of-``repeat`` wall time, then one run under tracemalloc for the peak of Python/NumPy
    allocations made *by this call* (unlike ru_maxrss, not cumulative across steps)."""
    times = []
    out = None
    for _ in range(repeat):
        gc.collect()
        t = time.perf_counter()
        out = fn()
        times.append(time.perf_counter() - t)
    peak = None
    if memory:
        gc.collect()
        tracemalloc.start()
        fn()
        _, peak = tracemalloc.get_traced_memory()
        tracemalloc.stop()
    return {"seconds": min(times), "peak_mb": None if peak is None else peak / 1e6, "_out": out}


def save(name: str, rows: list[dict], extra: dict | None = None) -> Path:
    out = ROOT / "benchmarks" / "results" / f"{name}.json"
    clean = [{k: v for k, v in r.items() if not k.startswith("_")} for r in rows]
    out.write_text(json.dumps({"suite": name, "environment": environment(), **(extra or {}), "results": clean},
                              indent=1, default=float) + "\n")
    return out


def table(rows: list[dict], cols: list[str]) -> str:
    def f(v):
        if isinstance(v, float):
            return f"{v:,.3g}" if abs(v) < 1e4 else f"{v:,.0f}"
        if isinstance(v, int):
            return f"{v:,}"
        return "—" if v is None else str(v)

    lines = ["| " + " | ".join(cols) + " |", "|" + "---|" * len(cols)]
    lines += ["| " + " | ".join(f(r.get(c)) for c in cols) + " |" for r in rows]
    return "\n".join(lines)
