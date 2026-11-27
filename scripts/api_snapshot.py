"""Snapshot of the public Python API (names + call signatures).

    python scripts/api_snapshot.py            # print a diff against tests/api/public_api.json
    python scripts/api_snapshot.py --update   # rewrite the snapshot after an intentional change

tests/test_api_stability.py fails on any difference, so every API change is deliberate and
reviewed. Removals and signature changes of stable API are breaking (see API_STABILITY.md).
"""
from __future__ import annotations

import importlib
import inspect
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SNAPSHOT = ROOT / "tests" / "api" / "public_api.json"
MODULES = ["viromosaic", "viromosaic.io", "viromosaic.pp", "viromosaic.tl", "viromosaic.stats", "viromosaic.pl",
           "viromosaic.phylo", "viromosaic.report", "viromosaic.dashboard", "viromosaic.server", "viromosaic.tiles",
           "viromosaic.plugins", "viromosaic.datasets", "viromosaic.data"]
#: optional-dependency or explicitly experimental names excluded from the stability guarantee
EXPERIMENTAL = {"viromosaic.widgets", "viromosaic.tiles"}


def _sig(obj) -> str:
    try:
        return str(inspect.signature(obj))
    except (TypeError, ValueError):
        return "(...)"


def _describe(obj) -> dict:
    if inspect.isclass(obj):
        members = {}
        for name, m in sorted(vars(obj).items()):
            if name.startswith("_") and name not in ("__init__", "__call__"):
                continue
            if isinstance(m, property):
                members[name] = "property"
            elif isinstance(m, (staticmethod, classmethod)):
                members[name] = f"{type(m).__name__}{_sig(m.__func__)}"
            elif inspect.isfunction(m):
                members[name] = f"method{_sig(m)}"
        if "__init__" not in members and hasattr(obj, "__dataclass_fields__"):
            members["__init__"] = f"method{_sig(obj)}"
        return {"kind": "class", "members": members}
    if callable(obj):
        return {"kind": "function", "signature": _sig(obj)}
    return {"kind": "constant", "type": type(obj).__name__}


def snapshot() -> dict:
    sys.path.insert(0, str(ROOT / "src"))
    out = {}
    for modname in MODULES:
        mod = importlib.import_module(modname)
        names = getattr(mod, "__all__", None)
        if names is None:
            raise SystemExit(f"{modname} has no __all__; every public module must declare one")
        out[modname] = {"experimental": modname in EXPERIMENTAL,
                        "names": {n: (_describe(getattr(mod, n)) if not inspect.ismodule(getattr(mod, n))
                                      else {"kind": "module"}) for n in sorted(names)}}
    return out


def diff(old: dict, new: dict) -> list[str]:
    lines = []
    for mod in sorted(set(old) | set(new)):
        o, n = old.get(mod, {}).get("names", {}), new.get(mod, {}).get("names", {})
        for name in sorted(set(o) | set(n)):
            if name not in n:
                lines.append(f"REMOVED  {mod}.{name}")
            elif name not in o:
                lines.append(f"added    {mod}.{name}")
            elif o[name] != n[name]:
                if o[name].get("kind") == "class" and n[name].get("kind") == "class":
                    om, nm = o[name]["members"], n[name]["members"]
                    for k in sorted(set(om) | set(nm)):
                        if k not in nm:
                            lines.append(f"REMOVED  {mod}.{name}.{k}")
                        elif k not in om:
                            lines.append(f"added    {mod}.{name}.{k}")
                        elif om[k] != nm[k]:
                            lines.append(f"CHANGED  {mod}.{name}.{k}: {om[k]}  ->  {nm[k]}")
                else:
                    lines.append(f"CHANGED  {mod}.{name}: {o[name]}  ->  {n[name]}")
    return lines


if __name__ == "__main__":
    cur = snapshot()
    if "--update" in sys.argv:
        SNAPSHOT.parent.mkdir(parents=True, exist_ok=True)
        SNAPSHOT.write_text(json.dumps(cur, indent=1, sort_keys=True) + "\n")
        print(f"wrote {SNAPSHOT}")
    else:
        old = json.loads(SNAPSHOT.read_text()) if SNAPSHOT.exists() else {}
        d = diff(old, cur)
        print("\n".join(d) if d else "public API unchanged")
        sys.exit(1 if d else 0)
