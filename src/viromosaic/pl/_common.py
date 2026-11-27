"""Shared helpers for building figure payloads."""
from __future__ import annotations

import numpy as np
import pandas as pd

from .._version import __version__

# Colour-blind-safe categorical palette (Okabe–Ito followed by Paul Tol's muted/bright sets).
CATEGORICAL = ["#0072B2", "#E69F00", "#009E73", "#CC79A7", "#56B4E9", "#D55E00", "#332288", "#999933",
               "#882255", "#44AA99", "#DDCC77", "#AA4499", "#117733", "#88CCEE", "#CC6677", "#661100",
               "#6699CC", "#AA7744", "#4477AA", "#BBBBBB"]
OTHER_COLOR = "#9E9E9E"
UNCLASSIFIED_COLOR = "#D9D9D9"
MISSING_COLOR = "#F2F2F2"


UNCLASSIFIED_SHADES = ["#D9D9D9", "#BFBFBF", "#E8E8E8", "#A6A6A6", "#CCCCCC", "#F0F0F0"]


def category_colors(categories) -> list[str]:
    out, k, u = [], 0, 0
    for c in categories:
        s = str(c)
        if s == "Other":
            out.append(OTHER_COLOR)
        elif s.startswith("Unclassified"):
            out.append(UNCLASSIFIED_SHADES[u % len(UNCLASSIFIED_SHADES)])   # distinct greys, still "unclassified"
            u += 1
        else:
            out.append(CATEGORICAL[k % len(CATEGORICAL)])
            k += 1
    return out


def is_categorical(s: pd.Series) -> bool:
    if isinstance(s.dtype, pd.CategoricalDtype) or s.dtype == bool or s.dtype == object:
        return True
    if pd.api.types.is_string_dtype(s.dtype):
        return True
    return False


def encode_color(s: pd.Series | None, name: str | None, cmap: str = "viridis") -> dict | None:
    if s is None:
        return None
    if is_categorical(s):
        vals = s.astype(object).where(s.notna(), None)
        cats = [c for c in pd.unique(vals.dropna().astype(str))]
        try:
            cats = sorted(cats, key=lambda x: (float(x), x))
        except ValueError:
            cats = sorted(cats)
        lookup = {c: i for i, c in enumerate(cats)}
        codes = np.array([lookup.get(str(v), -1) if v is not None else -1 for v in vals], dtype=np.int32)
        return {"type": "categorical", "name": name, "categories": cats, "colors": category_colors(cats),
                "codes": codes, "missing_color": MISSING_COLOR}
    v = pd.to_numeric(s, errors="coerce").to_numpy(dtype=float)
    fin = v[np.isfinite(v)]
    return {"type": "continuous", "name": name, "values": v.astype(np.float32), "cmap": cmap,
            "min": float(fin.min()) if fin.size else 0.0, "max": float(fin.max()) if fin.size else 1.0,
            "missing_color": MISSING_COLOR}


def hover_fields(obs: pd.DataFrame, ids, fields) -> dict:
    out = {}
    for f in fields:
        if f in obs.columns:
            col = obs[f].reindex(ids)
            if pd.api.types.is_datetime64_any_dtype(col):
                col = col.dt.strftime("%Y-%m-%d")
            out[f] = [None if (isinstance(x, float) and np.isnan(x)) or x is None else
                      (round(x, 4) if isinstance(x, float) else str(x) if not isinstance(x, (int, bool)) else x)
                      for x in col.tolist()]
    return out


def default_hover(obs: pd.DataFrame, extra=()) -> list[str]:
    pref = ["participant_id", "site", "cohort", "timepoint", "environment", "collection_date", "sequencing_depth"]
    fields = [c for c in list(extra) + pref if c and c in obs.columns]
    seen, out = set(), []
    for f in fields:
        if f not in seen:
            seen.add(f)
            out.append(f)
    return out[:7]


def layer_description(data, modality: str, layer: str) -> str:
    if layer == "raw":
        return f"raw ({data.modality(modality).measurement})"
    for e in reversed(data.provenance.entries):
        if e["step"] == "pp.normalize" and e["params"].get("output_layer") == layer and e["params"].get("modality") == modality:
            p = e["params"]
            extra = f", pseudocount {p['pseudocount']}" if p.get("pseudocount") else ""
            return f"{p['method']} of '{p['layer']}'{extra}"
    return layer


def missing_summary(states: np.ndarray) -> str:
    from ..data.states import ObsState

    parts = []
    for s in ObsState:
        if s is ObsState.OBSERVED:
            continue
        n = int((states == s).sum())
        if n:
            parts.append(f"{n:,} {s.label.lower()}")
    return "explicitly tracked: " + (", ".join(parts) if parts else "none")


def provenance_rows(**kw) -> list[dict]:
    rows = [{"label": k.replace("_", " ").capitalize(), "value": v} for k, v in kw.items() if v is not None]
    rows.append({"label": "Software version", "value": f"VIROMOSAIC {__version__}"})
    return rows


def clean_kwargs(kw: dict) -> dict:
    return {k: (list(v) if isinstance(v, tuple) else v) for k, v in kw.items()
            if k != "data" and v is not None and not k.startswith("_")}


def samples_meta(data, max_categories: int = 60) -> dict:
    """Sample metadata for in-browser filtering. Categorical columns carry the Python
    literal of each category so the browser can emit an exact ``data.query_samples`` call."""
    obs = data.obs_table()
    cols = []
    for name in obs.columns:
        s = obs[name]
        if pd.api.types.is_datetime64_any_dtype(s):
            continue
        if pd.api.types.is_bool_dtype(s) or not pd.api.types.is_numeric_dtype(s):
            vals = s.where(s.notna(), None)
            uniq = [v for v in pd.unique(vals.dropna())]
            if not (1 < len(uniq) <= max_categories) or len(uniq) == len(s):
                continue
            try:
                uniq = sorted(uniq)
            except TypeError:
                uniq = sorted(uniq, key=str)
            lookup = {v: i for i, v in enumerate(uniq)}
            codes = np.array([lookup.get(v, -1) if v is not None else -1 for v in vals], dtype=np.int32)
            cols.append({"name": str(name), "kind": "categorical", "categories": [str(u) for u in uniq],
                         "pyreprs": [repr(u.item() if hasattr(u, "item") else u) for u in uniq], "codes": codes})
        else:
            v = pd.to_numeric(s, errors="coerce")
            if v.nunique() < 2:
                continue
            fin = v.dropna()
            cols.append({"name": str(name), "kind": "numeric",
                         "values": [None if pd.isna(x) else float(x) for x in v.tolist()],
                         "min": float(fin.min()), "max": float(fin.max())})
    return {"ids": [str(i) for i in obs.index], "columns": cols}


def document_extras(data) -> dict:
    """Doc-level data shared by every page built from a dataset."""
    import hashlib

    key = hashlib.sha1("\n".join(map(str, data.samples.index)).encode()).hexdigest()[:16]
    return {"key": key, "samples_meta": samples_meta(data),
            "selections": [s.to_dict() for s in data.selections.values()]}
