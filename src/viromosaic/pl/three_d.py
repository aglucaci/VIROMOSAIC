"""3D views: one rotatable ``scene3d`` renderer for points, bars and lines.

3D helps when a third axis carries information that would otherwise be lost (a third
embedding component, a third assay, time crossed with site). It costs precision: points
hide behind each other and perspective changes apparent size. Every 3D view therefore
offers axis-aligned 2D presets in the browser (XY, XZ, YZ), lists its caveats in the notes,
and exports statically as a 3D view *plus* its 2D projections where those are readable.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from .. import tl
from ..data.mosaic import MosaicData
from ..data.states import ObsState
from ._common import category_colors, clean_kwargs, default_hover, encode_color, hover_fields, provenance_rows
from .figure import Figure
from .views import _default_layer, log_floor

__all__ = ["embedding3d", "modality_comparison3d", "trajectories3d", "prevalence3d", "geo_map3d", "coverage3d",
           "embedding_terrain", "phylogeny3d"]

OCCLUSION_NOTE = ("3D view: marks can hide behind each other and perspective changes apparent size. Rotate, "
                  "or use the XY / XZ / YZ buttons for exact 2D projections, before reading values.")


def _axis(label, *, log=False, floor=None, categories=None, unit=None):
    a = {"label": label, "log": bool(log)}
    if floor is not None:
        a["floor"] = float(floor)
    if categories is not None:
        a["categories"] = [str(c) for c in categories]
    if unit:
        a["unit"] = unit
    return a


def _subsample(n, max_points, random_state, notes, what="points"):
    if n <= max_points:
        return np.arange(n)
    rng = np.random.default_rng(random_state)
    notes.append(f"Random subsample of {max_points:,} of {n:,} {what} (random_state={random_state}).")
    return np.sort(rng.choice(n, max_points, replace=False))


# ===================================================================== embedding
def embedding3d(data: MosaicData, *, basis: str = "pcoa", components=(1, 2, 3), color: str | None = None,
                hover=None, cmap: str = "viridis", point_size: float | None = None, max_points: int = 30000,
                random_state: int = 0, title: str | None = None, height: int = 520) -> Figure:
    """Samples in three components of an embedding (PCoA, PCA, UMAP with 3 components, ...).

    Use when the third component explains enough variance to matter; the variance explained
    is in the axis labels and provenance so that can be judged.
    """
    kw = clean_kwargs(locals())
    if len(components) != 3:
        raise ValueError("components must name three components, e.g. (1, 2, 3)")
    if basis not in data.embeddings:
        if basis == "pcoa":
            tl.pcoa(data)
        else:
            raise KeyError(f"no embedding {basis!r}; available: {list(data.embeddings)}")
    emb = data.embeddings[basis]
    if max(components) > emb.shape[1]:
        raise ValueError(f"embedding {basis!r} has {emb.shape[1]} components; asked for component {max(components)}. "
                         f"Recompute it with n_components >= {max(components)}.")
    cols = [emb.columns[k - 1] for k in components]
    meta = data.uns.get("embeddings", {}).get(basis, {})
    ve = meta.get("variance_explained")

    def lab(c, k):
        return f"{c} ({ve[k - 1]:.1%})" if ve and k - 1 < len(ve) else c

    notes = [OCCLUSION_NOTE]
    keep = _subsample(len(emb), max_points, random_state, notes, "samples")
    sub = emb.iloc[keep]
    ids = sub.index
    obs = data.obs_table()
    col = encode_color(data.get_sample_values(color).reindex(ids), color, cmap) if color else None
    hv = list(hover) if hover is not None else default_hover(obs, [color] if color and color in obs.columns else [])
    spec = {"view": "scene3d", "title": title or f"{basis.upper()} of samples, 3D" + (f" · {color}" if color else ""),
            "height": height, "data": {"basis": basis},
            "encoding": {"x": cols[0], "y": cols[1], "z": cols[2], "color": color}, "color_scale": cmap,
            "call": {"function": "vm.pl.embedding3d", "kwargs": kw},
            "provenance": provenance_rows(embedding=basis, method=meta.get("method"), distance=meta.get("distance"),
                                          layer=meta.get("layer"), samples=f"{len(ids):,}",
                                          components=", ".join(map(str, components)),
                                          variance_explained=", ".join(f"{ve[k - 1]:.1%}" for k in components
                                                                       if ve and k - 1 < len(ve)) or None),
            "notes": notes}
    payload = {"mark": "points", "entity": "sample", "ids": list(ids),
               "x": sub[cols[0]].to_numpy(np.float32), "y": sub[cols[1]].to_numpy(np.float32),
               "z": sub[cols[2]].to_numpy(np.float32),
               "axes": {"x": _axis(lab(cols[0], components[0])), "y": _axis(lab(cols[1], components[1])),
                        "z": _axis(lab(cols[2], components[2]))},
               "color": col, "hover": hover_fields(obs, ids, hv), "size": point_size}
    return Figure(spec, payload)


# ============================================================ three assays at once
def modality_comparison3d(data: MosaicData, *, x: str, y: str, z: str, x_layer: str | None = None,
                          y_layer: str | None = None, z_layer: str | None = None, color: str | None = "auto",
                          max_points: int = 30000, random_state: int = 0, title: str | None = None,
                          height: int = 520) -> Figure:
    """One point per sample × feature measured by three assays (e.g. shotgun, capture, RNA).

    Pairs must be observed in all three modalities (not missing, below detection or not
    assayed) and positive in at least one. A zero cannot sit on a log axis, so it is drawn
    on that axis's 'not detected' plane, one decade below its smallest value.
    """
    kw = clean_kwargs(locals())
    names = (x, y, z)
    if len(set(names)) != 3:
        raise ValueError("x, y and z must be three different modalities")
    mods = [data.modality(m) for m in names]
    layers = [lay or _default_layer(m) for lay, m in zip((x_layer, y_layer, z_layer), mods)]
    common = mods[0].var_names.intersection(mods[1].var_names).intersection(mods[2].var_names)
    if not len(common):
        raise ValueError(f"modalities {names} share no features")
    sids = data.samples.index
    A = [m.subset(var=common).aligned(sids, lay) for m, lay in zip(mods, layers)]
    pos = A[0].X > 0
    for a in A[1:]:
        pos = pos + (a.X > 0)
    P = pos.tocoo()
    si, fi = P.row, P.col
    ok = A[0].assayed[si] & A[1].assayed[si] & A[2].assayed[si]
    for a in A:
        if a.S.nnz:
            ok &= np.asarray(a.S[si, fi]).ravel() == 0
    si, fi = si[ok], fi[ok]
    vals = [np.asarray(a.X[si, fi]).ravel() for a in A]
    n_all = len(si)
    n_det = sum((v > 0).astype(np.int8) for v in vals)
    only = {nm: int(((v > 0) & (n_det == 1)).sum()) for nm, v in zip(names, vals)}
    notes = [OCCLUSION_NOTE]
    zero_counts = {nm: int((v == 0).sum()) for nm, v in zip(names, vals)}
    if any(zero_counts.values()):
        notes.append("Pairs not detected by an assay are drawn on that axis's 'not detected' plane: "
                     + ", ".join(f"{c:,} on {nm}" for nm, c in zero_counts.items()) + ".")
    notes.append("Axes compare three assays of the same samples; library preparation, normalisation and detection "
                 "sensitivity differ between them, so a difference is not by itself a biological difference.")
    keep = _subsample(n_all, max_points, random_state, notes, "pairs")
    si, fi = si[keep], fi[keep]
    vals_k = [v[keep].astype(np.float32) for v in vals]
    fids = common[fi]
    if color == "auto":
        color = "family" if "family" in data.taxonomy_ranks else None
    col = None
    if color:
        s = (data.taxonomy_labels(color, fids) if color in data.taxonomy_ranks
             else data.features[color].reindex(fids))
        s = pd.Series(np.asarray(s), index=range(len(fids)))
        if color in data.taxonomy_ranks:
            top = s.value_counts().index[:12]
            s = s.where(s.isin(top) | s.astype(str).str.startswith("Unclassified"), "Other")
        col = encode_color(s, color)
    axes = {k: _axis(f"{nm} ({lay})", log=True, floor=log_floor(v))
            for k, nm, lay, v in zip("xyz", names, layers, vals)}
    spec = {"view": "scene3d", "title": title or f"{x} vs {y} vs {z}", "height": height,
            "data": {"x_modality": x, "y_modality": y, "z_modality": z},
            "encoding": {"x": f"{x}:{layers[0]}", "y": f"{y}:{layers[1]}", "z": f"{z}:{layers[2]}", "color": color},
            "call": {"function": "vm.pl.modality_comparison3d", "kwargs": kw},
            "provenance": provenance_rows(x=x, y=y, z=z, matched_on="sample_id", shared_features=f"{len(common):,}",
                                          pairs=f"{n_all:,} observed in all three",
                                          detected_in_one_only=", ".join(f"{c:,} {nm}" for nm, c in only.items())),
            "notes": notes}
    payload = {"mark": "points", "entity": "pair", "ids": [f"{a}|{b}" for a, b in zip(sids[si], fids)],
               "sample_ids": list(sids[si]), "feature_ids": list(fids),
               "x": vals_k[0], "y": vals_k[1], "z": vals_k[2], "axes": axes, "color": col,
               "hover": {"sample": list(sids[si]), "feature": list(fids)}}
    return Figure(spec, payload)


# ==================================================================== time × site
def trajectories3d(data: MosaicData, *, feature: str | None = None, rank: str | None = None,
                   taxon: str | None = None, time: str = "timepoint", site: str = "site",
                   value: str = "abundance", summary: str = "median", modality: str | None = None,
                   layer: str | None = None, title: str | None = None, height: int = 520) -> Figure:
    """One ribbon per site over time for one feature (or one taxon at ``rank``).

    ``value="abundance"`` summarises observed values per site and time (``summary`` =
    median or mean); ``value="detection"`` gives the detection rate. Only observed cells
    count: missing, below-detection and not-assayed samples are excluded, and a site × time
    with no observed sample is a gap in the ribbon, not a zero.
    """
    kw = clean_kwargs(locals())
    if value not in ("abundance", "detection"):
        raise ValueError("value must be 'abundance' or 'detection'")
    if summary not in ("median", "mean"):
        raise ValueError("summary must be 'median' or 'mean'")
    mod = data.modality(modality)
    layer = layer or ("relative_abundance" if "relative_abundance" in mod.layers else _default_layer(mod))
    obs = data.obs_table()
    for c in (time, site):
        if c not in obs.columns:
            raise KeyError(f"sample metadata lacks {c!r}")
    A = mod.aligned(data.samples.index, layer)
    if feature is not None:
        col = A.columns([mod.var_names.get_loc(feature)])
        vals = col.X.toarray().ravel()
        st = col.S.toarray().ravel().astype(np.uint8)
        label = feature
    elif rank and taxon:
        lab = data.taxonomy_labels(rank, mod.var_names).to_numpy()
        js = np.flatnonzero(lab == taxon)
        if not len(js):
            raise KeyError(f"no features with {rank} = {taxon!r}")
        col = A.columns(js)
        vals = np.asarray(col.X.sum(axis=1)).ravel()
        st = np.where(np.asarray((col.S != 0).sum(axis=1)).ravel() == len(js), ObsState.MISSING, 0).astype(np.uint8)
        label = f"{taxon} ({rank}, {len(js)} features)"
    else:
        raise ValueError("give feature=... or rank=... and taxon=...")
    st = np.where(A.assayed, st, ObsState.NOT_ASSAYED)
    df = pd.DataFrame({"sample": data.samples.index, "t": obs[time].to_numpy(), "s": obs[site].astype(object).to_numpy(),
                       "v": vals, "observed": st == 0})
    df = df[df["t"].notna() & df["s"].notna()]
    times = sorted(df["t"].unique(), key=lambda t: (float(t), str(t)) if _is_num(t) else (np.inf, str(t)))
    numeric_t = all(_is_num(t) for t in times)
    sites = sorted(df["s"].astype(str).unique())
    colors = category_colors(sites)
    series, gaps = [], 0
    for k, s in enumerate(sites):
        sub = df[df["s"].astype(str) == s]
        xs, zs, ns, nt, smp = [], [], [], [], []
        for t in times:
            cell = sub[sub["t"] == t]
            o = cell[cell["observed"]]
            nt.append(int(len(cell)))
            ns.append(int(len(o)))
            smp.append(list(cell["sample"]))
            xs.append(float(t) if numeric_t else float(times.index(t)))
            if not len(o):
                zs.append(np.nan)
                gaps += 1
            elif value == "detection":
                zs.append(float((o["v"] > 0).mean()))
            else:
                zs.append(float(getattr(o["v"], summary)()))
        series.append({"name": s, "color": colors[k], "x": xs, "y": [float(k)] * len(xs), "z": zs, "n": ns,
                       "n_samples": nt, "sample_ids": smp})
    zlab = (f"detection rate of {label}" if value == "detection" else f"{summary} {layer} of {label}")
    notes = [OCCLUSION_NOTE,
             "A gap in a ribbon is a site × time without any observed sample (not sampled, not assayed, missing or "
             "below detection), not a zero.",
             f"Each point summarises the samples at one site and time ({summary if value == 'abundance' else 'share detected'}"
             " over observed samples); hover shows n. Participants are pooled, so this is not a within-person trajectory: "
             "use vm.pl.trajectories for that."]
    spec = {"view": "scene3d", "title": title or f"{label} over {time} by {site}", "height": height,
            "data": {"modality": mod.name, "layer": layer},
            "encoding": {"x": time, "y": site, "z": value},
            "call": {"function": "vm.pl.trajectories3d", "kwargs": kw},
            "provenance": provenance_rows(feature=label, modality=mod.name, layer=layer, time=time, site=site,
                                          value=value if value == "detection" else f"{summary} of observed values",
                                          sites=f"{len(sites)}", timepoints=f"{len(times)}",
                                          empty_cells=f"{gaps}"),
            "notes": notes}
    payload = {"mark": "lines", "entity": "sample", "series": series,
               "axes": {"x": _axis(time, categories=None if numeric_t else times),
                        "y": _axis(site, categories=sites), "z": _axis(zlab, unit="%" if value == "detection" else None)}}
    return Figure(spec, payload)


def _is_num(v) -> bool:
    try:
        float(v)
        return not isinstance(v, bool)
    except (TypeError, ValueError):
        return False


# ======================================================================== bars
def prevalence3d(data: MosaicData, *, groupby: str, modality: str | None = None, layer: str | None = None,
                 features=None, top: int = 20, cmap: str = "viridis", title: str | None = None,
                 height: int = 520) -> Figure:
    """Detection rate of each feature in each group as 3D bars (feature × group × rate).

    The 2D alternative, a labelled feature × group heatmap, is easier to read exactly; this
    view is for overview and presentation, with exact values on hover. Rates use observed
    samples only (missing, below detection and not assayed are excluded from the denominator).
    """
    kw = clean_kwargs(locals())
    mod = data.modality(modality)
    layer = layer or _default_layer(mod)
    P = tl.prevalence(data, modality=mod.name, layer=layer, groupby=groupby)
    if features is None:
        overall = tl.prevalence(data, modality=mod.name, layer=layer).set_index("feature_id")["prevalence"]
        features = list(overall.sort_values(ascending=False).index[:top])
    else:
        features = list(features)
        missing = [f for f in features if f not in mod.var_names]
        if missing:
            raise KeyError(f"features not in {mod.name!r}: {missing[:5]}")
    groups = sorted(P["group"].astype(str).unique())
    R = P.pivot(index="feature_id", columns="group", values="prevalence").reindex(index=features, columns=groups)
    N = P.pivot(index="feature_id", columns="group", values="n_observed").reindex(index=features, columns=groups)
    D = P.pivot(index="feature_id", columns="group", values="n_detected").reindex(index=features, columns=groups)
    xi, yi = np.meshgrid(np.arange(len(groups)), np.arange(len(features)))
    z = R.to_numpy(dtype=float).ravel()
    fid = np.asarray(features)[yi.ravel()]
    grp = np.asarray(groups)[xi.ravel()]
    col = encode_color(pd.Series(z), "detection rate", cmap)
    col["min"], col["max"] = 0.0, 1.0
    spec = {"view": "scene3d", "title": title or f"Detection rate by {groupby} ({mod.name})", "height": height,
            "data": {"modality": mod.name, "layer": layer}, "encoding": {"x": groupby, "y": "feature", "z": "prevalence"},
            "call": {"function": "vm.pl.prevalence3d", "kwargs": kw},
            "provenance": provenance_rows(modality=mod.name, layer=layer, groupby=groupby, features=f"{len(features)}",
                                          prevalence="detected / observed samples per group"),
            "notes": [OCCLUSION_NOTE,
                      "Bars in front can hide bars behind them; a labelled 2D heatmap (feature × group) shows the same "
                      "numbers without occlusion. A group with no observed sample has no bar (shown as an empty cell).",
                      "Groups of different size give rates of different precision; hover shows n."]}
    payload = {"mark": "bars", "entity": "feature", "ids": list(fid), "x": xi.ravel().astype(np.float32),
               "y": yi.ravel().astype(np.float32), "z": z.astype(np.float32), "color": col,
               "hover": {"group": list(grp), "n observed": [None if np.isnan(v) else int(v) for v in N.to_numpy().ravel()],
                         "n detected": [None if np.isnan(v) else int(v) for v in D.to_numpy().ravel()]},
               "axes": {"x": _axis(groupby, categories=groups), "y": _axis("feature", categories=features),
                        "z": _axis("detection rate", unit="%")}}
    return Figure(spec, payload)


# =====================================================================================
# GPU scenes (deck.gl): column map, coverage landscape, abundance terrain, 3D phylogeny
# =====================================================================================
GPU_NOTE = ("Rendered with WebGL (deck.gl). Drag rotates, shift-drag pans, the wheel zooms; the Top button gives "
            "the exact 2D view from above.")


def _gpu_figure(spec: dict, payload: dict) -> Figure:
    import matplotlib
    from matplotlib.colors import to_hex

    L = payload.get("legend")
    if L and L.get("type") == "continuous":
        cm = matplotlib.colormaps[L["cmap"]]
        L["stops"] = [to_hex(cm(t)) for t in np.linspace(0, 1, 16)]
    spec["renderer"] = "webgl"
    spec.setdefault("notes", []).insert(0, GPU_NOTE)
    return Figure(spec, payload)


def _hover(titles, rows: dict) -> dict:
    return {"title": [str(t) for t in titles],
            "rows": [[k, [None if v is None or (isinstance(v, float) and not np.isfinite(v)) else
                          (round(float(v), 4) if isinstance(v, (float, np.floating)) else v) for v in vals]]
                     for k, vals in rows.items()]}


# ------------------------------------------------------------------------ column map
def geo_map3d(data: MosaicData, *, value: str | None = None, lat: str = "latitude", lon: str = "longitude",
              location: str | None = None, boundaries=None, agg: str = "mean", cmap: str = "viridis",
              title: str | None = None, height: int = 560) -> Figure:
    """Sampling locations as 3D columns over a flat map.

    Column height and colour = ``value`` aggregated per location (any sample-level key,
    or ``"detection:<feature>"`` for the detection rate); without ``value``, height = number
    of samples. A disc at the base of each column is sized by the number of samples, so a
    tall column from three samples is visibly different from one from three hundred.
    Outlines come only from the GeoJSON you pass; nothing is downloaded.
    """
    from ._scene import Axis, Scene, hex_rgba, rgba
    from .evo import geo_map

    kw = clean_kwargs(locals())
    base = geo_map(data, value=value, lat=lat, lon=lon, location=location, boundaries=boundaries, agg=agg)
    p = base.payload
    la, lo_ = np.asarray(p["lat"], float), np.asarray(p["lon"], float)
    n = np.asarray(p["n"], float)
    if value is not None:
        v = np.asarray(p["color"]["values"], float)
        zlabel = p["value_label"] or value
    else:
        v, zlabel = n.copy(), "samples"
    pct = value is not None and str(value).startswith("detection:")
    # equal scale on longitude and latitude (equirectangular), padded
    xs = [lo_.min(), lo_.max()] + [float(q[0::2].min()) for q in p["paths"]] + [float(q[0::2].max()) for q in p["paths"]]
    ys = [la.min(), la.max()] + [float(q[1::2].min()) for q in p["paths"]] + [float(q[1::2].max()) for q in p["paths"]]
    cx, cy = (min(xs) + max(xs)) / 2, (min(ys) + max(ys)) / 2
    half = max(max(xs) - min(xs), max(ys) - min(ys), 1.0) / 2 * 1.15
    zmax = 1.0 if pct else float(np.nanmax(v)) if np.isfinite(v).any() else 1.0
    from ._scene import _nice

    lon_t = [(t, f"{t:g}°") for t in _nice(max(cx - half, -180), min(cx + half, 180), 6)]
    lat_t = [(t, f"{t:g}°") for t in _nice(max(cy - half, -90), min(cy + half, 90), 6)]
    sc = Scene(Axis("longitude", cx - half, cx + half, ticks=lon_t), Axis("latitude", cy - half, cy + half, ticks=lat_t),
               Axis(zlabel, 0.0, zmax * (1.0 if pct else 1.05), unit="%" if pct else None), zscale=0.7)
    if p["paths"]:
        sc.paths([np.column_stack([q[0::2], q[1::2], np.zeros(len(q) // 2)]) for q in p["paths"]],
                 [[150, 150, 150, 200]] * len(p["paths"]), width=1.2, name="outlines")
    cols = rgba(v, cmap, 0.0 if pct else None, 1.0 if pct else None)
    hover = _hover(p["locations"], {zlabel: (v * 100 if pct else v).tolist(), "samples": n.astype(int).tolist(),
                                    "samples with a value": p["n_value"]})
    if pct:
        hover["rows"][0][0] = f"{zlabel} (%)"
    sel = {"samples": p["samples"]}
    disc_px = (3 + 13 * np.sqrt(n / max(n.max(), 1))).round(1)
    sc.points(lo_, la, np.zeros(len(n)), [hex_rgba("#9aa0a6", 110)] * len(n), radius=disc_px.tolist(),
              select=sel, hover=hover, name="effort")
    ok = np.isfinite(v)
    sc.columns(lo_[ok], la[ok], v[ok], cols[ok], radius=0.035, base=0.0,
               select={"samples": [s for s, k in zip(p["samples"], ok) if k]},
               hover=_hover(np.asarray(p["locations"], object)[ok], {r[0]: [x for x, k in zip(r[1], ok) if k]
                                                                    for r in hover["rows"]}))
    spec = {"view": "scene3d", "title": title or (f"{zlabel} by location" if value else "Samples by location"),
            "height": height, "data": {}, "encoding": {"x": lon, "y": lat, "z": value or "n_samples", "color": value},
            "call": {"function": "vm.pl.geo_map3d", "kwargs": {k: q for k, q in kw.items() if k != "boundaries"}},
            "provenance": base.spec["provenance"],
            "notes": [OCCLUSION_NOTE,
                      "Column height = value; base disc area = number of samples (sampling effort). Equirectangular, "
                      "no basemap.", *base.spec["notes"]]}
    legend = {"type": "continuous", "name": zlabel, "cmap": cmap, "min": 0.0 if pct else float(np.nanmin(v)),
              "max": zmax, "unit": "%" if pct else None}
    return _gpu_figure(spec, sc.payload(entity="sample", legend=legend,
                                        camera={"rotationOrbit": -20, "rotationX": 45, "zoom": 0}))


# --------------------------------------------------------------- coverage landscape
def coverage3d(data: MosaicData, *, seqid: str | None = None, samples=None, groupby: str | None = None,
               bins: int = 200, max_samples: int = 150, log: bool = True, cmap: str = "magma",
               title: str | None = None, height: int = 560) -> Figure:
    """Read depth along one genome for many samples as a lit landscape (position × sample × depth).

    Valleys are coverage dropouts (zero depth: covered by the assay, no reads), ridges are
    over-covered regions. Samples without any coverage track for the genome are left out and
    counted in the notes, not drawn as zero. Depth is binned to ``bins`` windows (mean depth
    per window, length-weighted).
    """
    from ._scene import Axis, Scene, rgba

    kw = clean_kwargs(locals())
    cov = data.coverage
    if cov is None or not len(cov):
        raise ValueError("no coverage: data.add_coverage(...) (bedGraph / samtools depth)")
    if seqid is None:
        seqid = cov.groupby("seqid")["sample"].nunique().idxmax()
    c = cov[cov["seqid"] == seqid]
    if not len(c):
        raise KeyError(f"no coverage for {seqid!r}; available: {sorted(cov['seqid'].unique())[:10]}")
    length = int(len(data.genomes.get(seqid, "")) or c["end"].max())
    have = pd.Index(c["sample"].unique())
    order = list(samples) if samples is not None else list(have)
    missing = [s for s in order if s not in have]
    order = [s for s in order if s in have]
    notes = [OCCLUSION_NOTE]
    if missing:
        notes.append(f"{len(missing)} requested sample(s) have no coverage track for {seqid} and are not drawn.")
    obs = data.obs_table()
    edges = np.linspace(0, length, bins + 1)
    M = np.zeros((len(order), bins))
    pos = {s: k for k, s in enumerate(order)}
    cc = c[c["sample"].isin(pos)]
    for s, g in cc.groupby("sample"):
        a, b, val = g["start"].to_numpy(float), g["end"].to_numpy(float), g["value"].to_numpy(float)
        for j in range(bins):                      # overlap-weighted mean depth per window
            ov = np.clip(np.minimum(b, edges[j + 1]) - np.maximum(a, edges[j]), 0, None)
            M[pos[s], j] = (ov * val).sum() / (edges[j + 1] - edges[j])
    mean_depth = M.mean(axis=1)
    if groupby:
        g = obs[groupby].reindex(order).astype(str).to_numpy()
        idx = np.lexsort((-mean_depth, g))
    else:
        g, idx = None, np.argsort(-mean_depth)
    if len(idx) > max_samples:
        keep = np.sort(np.linspace(0, len(idx) - 1, max_samples).round().astype(int))
        notes.append(f"{max_samples} of {len(idx)} samples shown, evenly spaced through the "
                     f"{'group, then ' if groupby else ''}mean-depth order.")
        idx = idx[keep]
    M = M[idx]
    order = [order[i] for i in idx]
    gl = list(g[idx]) if groupby else None
    if groupby:                                # an empty row between groups: terraces, not cliffs
        rows, labs, grp = [], [], []
        for k in range(len(order)):
            if k and gl[k] != gl[k - 1]:
                rows.append(np.full(bins, np.nan)); labs.append(None); grp.append(None)
            rows.append(M[k]); labs.append(order[k]); grp.append(gl[k])
        M, order, gl = np.vstack(rows), labs, grp
    Z = np.log10(M + 1) if log else M
    centers = (edges[:-1] + edges[1:]) / 2
    zlabel = "log10(depth + 1)" if log else "depth"
    zmax_ = float(np.nanmax(Z)) if np.isfinite(Z).any() else 1.0
    sc = Scene(Axis("genome position (bp)", 0, length), Axis("samples", -0.5, len(order) - 0.5, ticks=[], show=True),
               Axis(zlabel, 0.0, zmax_ * 1.05 if zmax_ > 0 else 1.0), zscale=0.45)
    colors = rgba(Z.ravel(), cmap, 0.0, zmax_ or 1.0)
    sc.surface(centers, np.arange(len(order)), Z, colors,
               hover={"x_label": "window (bp)", "x": [f"{int(edges[j]):,}-{int(edges[j + 1]):,}" for j in range(bins)],
                      "y_label": "sample", "y": order, "value_label": "mean depth", "values": M.astype(np.float32).ravel(),
                      "extra_label": groupby, "extra": gl})
    sc.layers[-1]["select"] = {"row_samples": order}
    fin = M[np.isfinite(M)]
    zero = float((fin == 0).mean()) if fin.size else 0.0
    notes.append(f"{zero:.0%} of windows have zero depth (dropouts). Depth is not normalised between samples; "
                 "compare shapes along the genome rather than heights across samples.")
    spec = {"view": "scene3d", "title": title or f"Coverage landscape of {seqid}", "height": height,
            "data": {"seqid": seqid}, "encoding": {"x": "position", "y": "sample", "z": zlabel},
            "call": {"function": "vm.pl.coverage3d", "kwargs": kw},
            "provenance": provenance_rows(genome=seqid, length=f"{length:,} bp", samples=f"{sum(o is not None for o in order):,}",
                                          windows=f"{bins} × {length / bins:,.0f} bp", depth="mean per window",
                                          transform=zlabel, order=f"{groupby + ', then ' if groupby else ''}mean depth"),
            "notes": notes}
    legend = {"type": "continuous", "name": zlabel, "cmap": cmap, "min": 0.0, "max": zmax_}
    return _gpu_figure(spec, sc.payload(entity="sample", legend=legend,
                                        camera={"rotationOrbit": -30, "rotationX": 40, "zoom": 0}))


# ---------------------------------------------------------------- abundance terrain
def embedding_terrain(data: MosaicData, *, feature: str, basis: str = "pcoa", components=(1, 2),
                      value: str = "detection", modality: str | None = None, layer: str | None = None,
                      grid: int = 64, bandwidth: float | None = None, min_support: float = 1.0,
                      cmap: str = "viridis", title: str | None = None, height: int = 560) -> Figure:
    """Where in community space a virus is found: a smoothed surface over a 2D embedding.

    The surface is a Gaussian-kernel (Nadaraya-Watson) average of each sample's detection
    (``value="detection"``) or observed abundance (``"abundance"``) over the embedding plane.
    Only observed samples count. Grid cells whose kernel weight is below ``min_support``
    sample-equivalents are holes: the surface is not extrapolated where there are no samples.
    Samples sit on the surface, coloured detected / not detected / not observed.
    """
    from ._scene import Axis, Scene, hex_rgba, rgba

    kw = clean_kwargs(locals())
    if value not in ("detection", "abundance"):
        raise ValueError("value must be 'detection' or 'abundance'")
    if basis not in data.embeddings:
        if basis == "pcoa":
            tl.pcoa(data)
        else:
            raise KeyError(f"no embedding {basis!r}; available: {list(data.embeddings)}")
    emb = data.embeddings[basis]
    cx, cy = emb.columns[components[0] - 1], emb.columns[components[1] - 1]
    mod = data.modality(modality)
    layer = layer or _default_layer(mod)
    A = mod.aligned(emb.index, layer)
    j = mod.var_names.get_loc(feature)
    col = A.columns([j])
    v = col.X.toarray().ravel()
    st = np.where(A.assayed, col.S.toarray().ravel(), ObsState.NOT_ASSAYED)
    observed = st == 0
    y_s = (v > 0).astype(float) if value == "detection" else v.astype(float)
    X, Y = emb[cx].to_numpy(float), emb[cy].to_numpy(float)
    pad = 0.06
    x0, x1 = X.min() - pad * np.ptp(X), X.max() + pad * np.ptp(X)
    y0, y1 = Y.min() - pad * np.ptp(Y), Y.max() + pad * np.ptp(Y)
    xs, ys = np.linspace(x0, x1, grid), np.linspace(y0, y1, grid)
    Xo, Yo, Vo = X[observed], Y[observed], y_s[observed]
    if bandwidth is None:                       # Scott's rule on the standardised plane
        n_obs = max(int(observed.sum()), 2)
        bandwidth = float(n_obs ** (-1 / 6)) * 0.5
    sx, sy = (np.std(Xo) or 1.0), (np.std(Yo) or 1.0)
    gx, gy = np.meshgrid(xs, ys)
    W = np.exp(-0.5 * ((((gx.ravel()[:, None] - Xo[None, :]) / sx) ** 2 + ((gy.ravel()[:, None] - Yo[None, :]) / sy) ** 2)
                       / bandwidth ** 2))
    wsum = W.sum(axis=1)
    S = np.where(wsum >= min_support, (W @ Vo) / np.where(wsum > 0, wsum, 1), np.nan).reshape(grid, grid)
    zmax = 1.0 if value == "detection" else float(np.nanmax(S)) * 1.05 if np.isfinite(S).any() else 1.0
    zlabel = f"detection rate of {feature}" if value == "detection" else f"mean {layer} of {feature}"
    sc = Scene(Axis(cx, x0, x1), Axis(cy, y0, y1), Axis(zlabel, 0.0, zmax, unit="%" if value == "detection" else None),
               zscale=0.6)
    sc.surface(xs, ys, S, rgba(S.ravel(), cmap, 0.0, zmax, alpha=235),
               hover={"x_label": cx, "x": [round(float(q), 4) for q in xs], "y_label": cy,
                      "y": [round(float(q), 4) for q in ys], "value_label": zlabel,
                      "values": S.astype(np.float32).ravel(), "unit": "%" if value == "detection" else None,
                      "extra_label": "kernel weight (samples)", "extra_values": wsum.astype(np.float32)})
    # samples on the surface
    gi = np.clip(np.searchsorted(xs, X), 1, grid - 1)
    gj = np.clip(np.searchsorted(ys, Y), 1, grid - 1)
    z_on = np.nan_to_num(S[gj, gi], nan=0.0) + zmax * 0.012
    state = np.where(~observed, "not observed", np.where(v > 0, "detected", "not detected"))
    pal = {"detected": hex_rgba("#d55e00"), "not detected": hex_rgba("#ffffff"), "not observed": hex_rgba("#9aa0a6", 160)}
    obs_tab = data.obs_table().reindex(emb.index)
    extra = [c for c in ("site", "timepoint") if c in obs_tab.columns]
    sc.points(X, Y, z_on, [pal[s] for s in state], radius=3.2, select={"samples": [[s] for s in emb.index]},
              hover=_hover(emb.index, {"state": state.tolist(), "value": [float(q) if o else None for q, o in zip(v, observed)],
                                       **{c: obs_tab[c].astype(str).tolist() for c in extra}}), name="samples")
    n_hole = int(np.isnan(S).sum())
    spec = {"view": "scene3d", "title": title or f"{feature} across {basis.upper()} space", "height": height,
            "data": {"basis": basis, "modality": mod.name, "layer": layer},
            "encoding": {"x": cx, "y": cy, "z": value},
            "call": {"function": "vm.pl.embedding_terrain", "kwargs": kw},
            "provenance": provenance_rows(feature=feature, embedding=basis, modality=mod.name, layer=layer,
                                          smoothing=f"Gaussian kernel, bandwidth {bandwidth:.3g} (standardised units)",
                                          observed_samples=f"{int(observed.sum()):,} of {len(observed):,}",
                                          grid=f"{grid} × {grid}", holes=f"{n_hole} cells with < {min_support:g} "
                                                                         "sample-equivalents"),
            "notes": [OCCLUSION_NOTE,
                      "The surface is a descriptive kernel average, not a fitted model; its shape depends on the "
                      "bandwidth (see provenance). Holes are areas with too few samples to estimate.",
                      "Orange = detected, white = not detected, grey = not observed (missing, below detection or "
                      "not assayed: excluded from the surface)."]}
    legend = {"type": "continuous", "name": zlabel, "cmap": cmap, "min": 0.0, "max": zmax,
              "unit": "%" if value == "detection" else None,
              "categories": [["detected", "#d55e00"], ["not detected", "#ffffff"], ["not observed", "#9aa0a6"]]}
    return _gpu_figure(spec, sc.payload(entity="sample", legend=legend))


# --------------------------------------------------------------------- 3D phylogeny
def phylogeny3d(data: MosaicData, *, tree: str | None = None, value: str = "prevalence",
                modality: str | None = None, color: str | None = "auto", ladderize: bool = True,
                title: str | None = None, height: int = 600) -> Figure:
    """A circular phylogeny laid flat, with a column on each tip.

    Column height = the tip's ``value`` in the data (``"prevalence"`` or
    ``"mean_abundance"`` when detected); colour = ``color`` (a feature column such as
    family; ``"auto"`` uses family when available). Tips absent from the data have no column.
    """
    from ..phylo import read_tree
    from ._scene import Axis, Scene, hex_rgba

    kw = clean_kwargs(locals())
    if value not in ("prevalence", "mean_abundance"):
        raise ValueError("value must be 'prevalence' or 'mean_abundance'")
    if not data.phylogenies:
        raise ValueError("no phylogeny: data.add_phylogeny('tree.nwk')")
    tree = tree or next(iter(data.phylogenies))
    tr = read_tree(data.phylogenies[tree])
    if ladderize:
        tr = tr.ladderize()
    L = tr.layout("circular")
    r, th = np.asarray(L["r"], float), np.asarray(L["theta"], float)
    R = float(r.max()) or 1.0
    ch, is_tip = tr.children(), tr.is_tip()
    names = [n if n is not None else "" for n in tr.name]
    mod = data.modality(modality)
    P = tl.prevalence(data, modality=mod.name).set_index("feature_id")
    col_name = {"prevalence": "prevalence", "mean_abundance": "mean_abundance_detected"}[value]
    tips = [i for i in range(tr.n_nodes) if is_tip[i]]
    tip_names = [names[i] for i in tips]
    vals = P[col_name].reindex(tip_names).to_numpy(float)
    if color == "auto":
        color = "family" if "family" in data.features.columns else None
    cats = (data.taxonomy_labels(color, tip_names) if color in data.taxonomy_ranks else
            data.features[color].reindex(tip_names)) if color else pd.Series([None] * len(tips))
    cats = pd.Series(np.asarray(cats, object)).fillna("NA").astype(str)
    top = cats.value_counts().index[:10]
    cats = cats.where(cats.isin(top) | cats.str.startswith("Unclassified"), "Other")
    levels = sorted(cats.unique(), key=lambda c: (c == "Other", c.startswith("Unclassified"), c))
    palette = dict(zip(levels, category_colors(levels)))
    zmax = 1.0 if value == "prevalence" else float(np.nanmax(vals)) * 1.05 if np.isfinite(vals).any() else 1.0
    span = R * 1.18
    sc = Scene(Axis("", -span, span, ticks=[], show=False), Axis("", -span, span, ticks=[], show=False),
               Axis(value.replace("_", " "), 0.0, zmax, unit="%" if value == "prevalence" else None), zscale=0.7)
    paths = []
    for v in range(tr.n_nodes):
        if ch[v]:
            a = np.linspace(th[ch[v][0]], th[ch[v][-1]], max(3, int(abs(th[ch[v][-1]] - th[ch[v][0]]) / 0.05)))
            paths.append(np.column_stack([r[v] * np.cos(a), r[v] * np.sin(a), np.zeros(len(a))]))
            for cnode in ch[v]:
                paths.append(np.array([[r[v] * np.cos(th[cnode]), r[v] * np.sin(th[cnode]), 0],
                                       [r[cnode] * np.cos(th[cnode]), r[cnode] * np.sin(th[cnode]), 0]]))
    sc.paths(paths, [[110, 110, 110, 230]] * len(paths), width=1.0, name="branches")
    ok = np.isfinite(vals)
    rt = r[tips] + R * 0.06
    tx, ty = rt * np.cos(th[tips]), rt * np.sin(th[tips])
    cols = np.array([hex_rgba(palette[c]) for c in cats])
    hov = _hover(tip_names, {value.replace("_", " "): (vals * 100 if value == "prevalence" else vals).tolist(),
                             **({color: cats.tolist()} if color else {}),
                             "samples detected": P["n_detected"].reindex(tip_names).tolist()})
    if value == "prevalence":
        hov["rows"][0][0] = "prevalence (%)"
    sc.columns(tx[ok], ty[ok], vals[ok], cols[ok], radius=max(0.006, min(0.03, 2.4 / max(len(tips), 1))), base=0.0,
               select={"features": [t for t, k in zip(tip_names, ok) if k]},
               hover={"title": [t for t, k in zip(hov["title"], ok) if k],
                      "rows": [[lab, [x for x, k in zip(xs, ok) if k]] for lab, xs in hov["rows"]]}, name="tips")
    spec = {"view": "scene3d", "title": title or f"{tree}: {value.replace('_', ' ')} on the tips", "height": height,
            "data": {"tree": tree, "modality": mod.name}, "encoding": {"z": value, "color": color},
            "call": {"function": "vm.pl.phylogeny3d", "kwargs": kw},
            "provenance": provenance_rows(tree=tree, tips=f"{len(tips):,}", tips_in_data=f"{int(ok.sum()):,}",
                                          modality=mod.name, value=value,
                                          prevalence="detected / observed samples" if value == "prevalence" else None),
            "notes": [OCCLUSION_NOTE,
                      f"{len(tips) - int(ok.sum())} tips are not in {mod.name} and have no column.",
                      "Branch lengths are drawn radially; the vertical axis is the tip value only."]}
    legend = {"type": "categorical", "name": color, "categories": [[c, palette[c]] for c in levels]} if color else None
    return _gpu_figure(spec, sc.payload(entity="feature", legend=legend,
                                        camera={"rotationOrbit": -25, "rotationX": 48, "zoom": 0}))
