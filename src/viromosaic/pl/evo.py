"""Phylogenetic, longitudinal and spatial views."""
from __future__ import annotations

import re

import numpy as np
import pandas as pd

from .. import tl
from ..data.mosaic import MosaicData
from ..data.states import ObsState
from ._common import category_colors, clean_kwargs, encode_color, hover_fields, provenance_rows
from .figure import Figure


# ================================================================ phylogeny
def phylogeny(data: MosaicData, *, tree: str | None = None, layout: str = "rectangular", annotations="auto",
              groupby: str | None = None, modality: str | None = None, root=None, ladderize: bool = True,
              min_support: float | None = None, prune_to_data: bool = False, title: str | None = None,
              height: int = 640) -> Figure:
    """Annotated phylogeny linked to the abundance data.

    ``root``: ``None`` (as given), ``"midpoint"``, or a list of outgroup tip names.
    Annotation tracks per tip (``"auto"``: prevalence, mean abundance when detected, family,
    predicted host) are drawn as columns (rectangular) or rings (circular). Selecting a clade
    selects its tips as features in every linked view; its summary (size, prevalence by group,
    hosts, families) is shown alongside. Layouts can be switched in the browser.
    """
    from ..phylo import read_tree

    kw = clean_kwargs(locals())
    if not data.phylogenies:
        raise ValueError("no phylogeny: data.add_phylogeny('tree.nwk')")
    tree = tree or next(iter(data.phylogenies))
    tr = read_tree(data.phylogenies[tree])
    notes = []
    if prune_to_data:
        keep = [t for t in tr.tips if t in set(data.features.index)]
        notes.append(f"Pruned to {len(keep):,} of {len(tr.tips):,} tips present in the dataset.")
        tr = tr.prune(keep)
    if root == "midpoint":
        tr = tr.reroot(midpoint=True)
    elif root is not None:
        tr = tr.reroot(outgroup=list(root))
    if min_support is not None:
        tr = tr.collapse(min_support)
    if ladderize:
        tr = tr.ladderize()
    is_tip = tr.is_tip()
    names = [n if n is not None else "" for n in tr.name]
    tip_names = pd.Index([names[i] for i in range(tr.n_nodes)])
    lay = {k: tr.layout(k) for k in ("rectangular", "circular", "unrooted")}
    in_data = np.array([is_tip[i] and names[i] in data.features.index for i in range(tr.n_nodes)])
    tracks = []
    group_prev, groups = None, []
    mod, Pall = None, None
    try:
        mod = data.modality(modality)
    except (ValueError, KeyError):
        pass
    if mod is not None and mod.is_viral:
        P = tl.prevalence(data, modality=mod.name, groupby=groupby)
        Pall = tl.prevalence(data, modality=mod.name).set_index("feature_id")
        if annotations == "auto":
            annotations = ["prevalence", "mean_abundance"] + [c for c in ("family", "host_prediction")
                                                              if c in data.features.columns]
        if groupby:
            groups = sorted(P.group.unique())
            G = P.pivot(index="feature_id", columns="group", values="prevalence")
            group_prev = np.stack([G.reindex(tip_names)[g].to_numpy(float) for g in groups], axis=1).astype(np.float32)
    elif annotations == "auto":
        annotations = [c for c in ("family", "host_prediction") if c in data.features.columns]
    for a in annotations or []:
        if a == "prevalence" and Pall is not None:
            s = Pall["prevalence"].reindex(tip_names)
            tracks.append({**encode_color(pd.Series(s.to_numpy(), dtype=float), "prevalence", "viridis"), "min": 0.0, "max": 1.0})
        elif a == "mean_abundance" and Pall is not None:
            s = np.log10(Pall["mean_abundance_detected"].reindex(tip_names).to_numpy(float))
            tracks.append(encode_color(pd.Series(s), "log10 mean abundance (detected)", "magma"))
        elif a in data.taxonomy_ranks:
            lab = data.taxonomy_labels(a, [n for n in tip_names]).to_numpy(object)
            s = pd.Series(np.where(in_data, lab, None), dtype=object)
            top = s.value_counts().index[:12]
            s = s.where(s.isin(top) | s.isna() | s.astype(str).str.startswith("Unclassified"), "Other")
            tracks.append(encode_color(s, a))
        elif a in data.features.columns:
            s = data.features[a].reindex(tip_names)
            s.index = range(len(s))
            if s.dtype == object:
                top = s.value_counts().index[:12]
                s = s.where(s.isin(top) | s.isna(), "Other")
            tracks.append(encode_color(s, a))
    d = tr.depths()
    spec = {"view": "tree", "title": title or f"Phylogeny ({tree})", "height": height,
            "data": {"tree": tree, "modality": mod.name if mod is not None else None},
            "encoding": {"groupby": groupby, "layout": layout},
            "call": {"function": "vm.pl.phylogeny", "kwargs": kw},
            "provenance": provenance_rows(tree=tree, tips=f"{int(is_tip.sum()):,}",
                                          tips_in_dataset=f"{int(in_data.sum()):,}",
                                          rooting=("as provided" if root is None else "midpoint" if root == "midpoint" else f"outgroup {list(root)}"),
                                          collapsed=f"support < {min_support}" if min_support is not None else None,
                                          annotations=", ".join(t["name"] for t in tracks) or None),
            "notes": notes + ["The tree is precomputed (not inferred here). Prevalence = detected / observed assays; "
                              "a clade's presence in samples is detection, not evidence of infection of that site."]}
    payload = {"entity": "feature", "ids": [names[i] for i in range(tr.n_nodes) if is_tip[i]],
               "parent": tr.parent.astype(np.int32), "length": np.nan_to_num(tr.length, nan=0.0).astype(np.float32),
               "names": names, "is_tip": is_tip.astype(np.uint8), "in_data": in_data.astype(np.uint8),
               "support": tr.support.astype(np.float32), "depth": d.astype(np.float32),
               "layouts": {k: {"x": v["x"].astype(np.float32), "y": v["y"].astype(np.float32)} for k, v in lay.items()},
               "theta": lay["circular"]["theta"].astype(np.float32), "n_tips": int(is_tip.sum()),
               "layout": layout, "tracks": tracks, "groups": groups, "group_prev": group_prev,
               "host": (data.features["host_prediction"].reindex(tip_names).astype(object).where(lambda s: s.notna(), None).tolist()
                        if "host_prediction" in data.features.columns else None)}
    return Figure(spec, payload)


# ============================================================= longitudinal
def _visits(obs: pd.DataFrame, participant: str, time: str, expected=None):
    t = obs[time]
    if expected is None:
        expected = sorted(pd.unique(t.dropna()))
    return list(expected)


def _subject_key(obs: pd.DataFrame, participant: str, time: str, within: str | None) -> pd.Series:
    """Series identity per sample: participant (or participant | within). Refuses to merge
    several samples of the same subject and visit silently."""
    key = obs[participant].astype(str)
    if within:
        if within not in obs.columns:
            raise KeyError(f"sample metadata lacks {within!r}")
        key = key + " | " + obs[within].astype(str)
    ok = obs[participant].notna() & obs[time].notna()
    dup = pd.DataFrame({"k": key[ok], "t": obs.loc[ok, time]}).duplicated()
    if dup.any():
        cand = [c for c in obs.columns if c not in (participant, time)
                and not pd.api.types.is_numeric_dtype(obs[c]) and 1 < obs[c].nunique() <= 20]
        raise ValueError(f"{int(dup.sum())} participant-visits have several samples; pass within=<column> "
                         f"(e.g. one of {cand[:5]}) so each series is one participant × that column")
    return key


def trajectories(data: MosaicData, *, feature: str | None = None, rank: str | None = None, taxon: str | None = None,
                 participant: str = "participant_id", time: str = "timepoint", within: str | None = None,
                 groupby: str | None = None, modality: str | None = None, layer: str | None = None,
                 expected_visits=None, summary: str | None = "median", title: str | None = None,
                 height: int = 420) -> Figure:
    """Per-participant abundance over time for one feature (or one taxon at ``rank``).

    Every expected visit is shown: a visit with no sample is drawn as a gap with an open
    marker on the axis ("not sampled"), a sample not assayed in this modality as an open grey
    marker, an observed zero as a filled marker at zero, and missing/below-detection cells
    distinctly — none of them are treated as absence. With ``groupby``, the group ``summary``
    (median and IQR over participants with an observed value) is overlaid.
    """
    kw = clean_kwargs(locals())
    mod = data.modality(modality)
    layer = layer or ("relative_abundance" if "relative_abundance" in mod.layers else "raw")
    obs = data.obs_table()
    for c in (participant, time):
        if c not in obs.columns:
            raise KeyError(f"sample metadata lacks {c!r}")
    A = mod.aligned(data.samples.index, layer)
    if feature is not None:
        j = mod.var_names.get_loc(feature)
        col = A.columns([j])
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
        nonobs = np.asarray((col.S != 0).sum(axis=1)).ravel()
        st = np.where(nonobs == len(js), ObsState.MISSING, 0).astype(np.uint8)
        label = f"{taxon} ({rank}, {len(js)} features)"
    else:
        raise ValueError("give feature=... or rank=... and taxon=...")
    st = np.where(A.assayed, st, ObsState.NOT_ASSAYED).astype(np.uint8)
    visits = _visits(obs, participant, time, expected_visits)
    vpos = {v: k for k, v in enumerate(visits)}
    subj = _subject_key(obs, participant, time, within)
    df = pd.DataFrame({"sample": data.samples.index, "p": subj.to_numpy(),
                       "t": obs[time].to_numpy(), "v": vals, "s": st})
    df = df[df["t"].isin(visits) & obs[participant].notna().to_numpy()]
    gser = obs[groupby].astype(str) if groupby else None
    series = []
    parts = sorted(df["p"].unique())
    pg = {}
    cats = sorted(gser.dropna().unique()) if groupby else ["all"]
    colors = category_colors(cats)
    n_missing_visits = 0
    for pid in parts:
        sub = df[df["p"] == pid]
        y = np.full(len(visits), np.nan, np.float32)
        state = np.full(len(visits), 255, np.uint8)        # 255 = visit not sampled
        samples = [None] * len(visits)
        for r in sub.itertuples():
            k = vpos[r.t]
            samples[k] = r.sample
            state[k] = r.s
            if r.s == 0:
                y[k] = r.v
        n_missing_visits += int((state == 255).sum())
        g = gser.loc[sub["sample"].iloc[0]] if groupby else "all"
        pg[pid] = g
        series.append({"name": pid, "y": y, "state": state, "samples": samples,
                       "category": cats.index(g) if g in cats else -1})
    summ = []
    if summary and groupby:
        for k, c in enumerate(cats):
            Y = np.array([s["y"] for s in series if pg[s["name"]] == c])
            if not len(Y):
                continue
            with np.errstate(all="ignore"):
                import warnings

                with warnings.catch_warnings():
                    warnings.simplefilter("ignore", RuntimeWarning)
                    summ.append({"name": c, "median": np.nanmedian(Y, 0).astype(np.float32),
                                 "q1": np.nanpercentile(Y, 25, 0).astype(np.float32),
                                 "q3": np.nanpercentile(Y, 75, 0).astype(np.float32),
                                 "n": (~np.isnan(Y)).sum(0).astype(np.int32), "color": colors[k]})
    spec = {"view": "trajectories", "title": title or f"{label} over {time}", "height": height,
            "data": {"modality": mod.name, "layer": layer},
            "encoding": {"x": time, "y": label, "groupby": groupby},
            "call": {"function": "vm.pl.trajectories", "kwargs": kw},
            "provenance": provenance_rows(input_modality=mod.name, layer=layer, participants=f"{len(parts):,}",
                                          expected_visits=", ".join(map(str, visits)),
                                          visits_not_sampled=f"{n_missing_visits:,}",
                                          summary=f"{summary} and IQR of observed values" if summ else None),
            "notes": ["Open circles on the axis: visit not sampled. Grey open markers: sample not assayed in this "
                      "modality. Hatched: missing / below detection. These are never drawn as zero."]}
    payload = {"entity": "sample", "visits": [str(v) for v in visits], "series": series, "summary": summ,
               "categories": cats, "colors": colors, "ylabel": label, "xlabel": time,
               "ids": list(df["sample"]), "filterable": True}
    return Figure(spec, payload)


DETECTION_STATES = ["detected", "observed, not detected", "below detection", "missing (NA)", "not assayed",
                    "visit not sampled"]
DETECTION_COLORS = ["#0072B2", "#E8EEF4", "#F6E8C3", "#D9D9D9", "#FFFFFF", "#FFFFFF"]


def detection_timeline(data: MosaicData, *, features=None, top: int = 30, participant: str = "participant_id",
                       time: str = "timepoint", within: str | None = None, groupby: str | None = None,
                       modality: str | None = None,
                       expected_visits=None, title: str | None = None, height: int = 520) -> Figure:
    """Persistence matrix: rows = participant × feature, columns = visits; each cell is
    detected / observed-not-detected / below detection / missing / not assayed / visit not
    sampled. Default features: the ``top`` most frequently detected (detected / observed assays
    across all samples)."""
    kw = clean_kwargs(locals())
    mod = data.modality(modality)
    obs = data.obs_table()
    visits = _visits(obs, participant, time, expected_visits)
    vpos = {v: k for k, v in enumerate(visits)}
    A = mod.aligned(data.samples.index, "raw")
    if features is None:
        det = (A.X > 0).tocsc()
        pid = obs[participant].astype(str).to_numpy()
        # persistence score: detections per participant-visit, normalised by observed visits
        n_obs = A.n_observed_per_feature()
        score = np.divide(np.asarray(det.sum(axis=0)).ravel(), n_obs, out=np.zeros(det.shape[1]), where=n_obs > 0)
        idx = np.argsort(-score, kind="stable")[:top]
        features = list(mod.var_names[idx])
        del pid
    js = [mod.var_names.get_loc(f) for f in features]
    col = A.columns(js)
    X = col.X.toarray()
    S = col.S.toarray().astype(np.uint8)
    S[~A.assayed] = ObsState.NOT_ASSAYED
    subj = _subject_key(obs, participant, time, within)
    parts = sorted(subj[obs[participant].notna()].unique())
    if groupby:
        first = obs.groupby(subj)[groupby].first().astype(str)
        parts = sorted(parts, key=lambda p: (first.get(p, ""), p))
    rows, row_feat, row_part = [], [], []
    M = np.full((len(parts) * len(features), len(visits)), 5, np.uint8)
    sample_at = {}
    for sidx, (sid, p, raw_p, t) in enumerate(zip(data.samples.index, subj, obs[participant], obs[time])):
        if pd.isna(raw_p) or t not in vpos:
            continue
        sample_at[(p, vpos[t])] = sidx
    r = 0
    for f_i, f in enumerate(features):
        for p in parts:
            for k in range(len(visits)):
                sidx = sample_at.get((p, k))
                if sidx is None:
                    continue
                s = S[sidx, f_i]
                M[r, k] = (0 if X[sidx, f_i] > 0 else 1) if s == 0 else {2: 2, 1: 3, 3: 4, 4: 3}.get(int(s), 3)
            rows.append(f"{f} · {p}")
            row_feat.append(f)
            row_part.append(p)
            r += 1
    track_p = encode_color(pd.Series([first.get(p) if groupby else None for p in row_part], dtype=object), groupby) if groupby else None
    spec = {"view": "heatmap", "title": title or "Detection over time", "height": height,
            "data": {"modality": mod.name}, "encoding": {"x": time, "y": "participant × feature", "groupby": groupby},
            "call": {"function": "vm.pl.detection_timeline", "kwargs": kw},
            "provenance": provenance_rows(input_modality=mod.name, features=f"{len(features)}",
                                          participants=f"{len(parts):,}", visits=", ".join(map(str, visits))),
            "notes": ["A visit without a sample is shown as 'visit not sampled' and a sample not assayed in this modality "
                      "as 'not assayed' — neither is evidence that the virus was absent."]}
    payload = {"rows": rows, "row_entity": "feature", "row_members": [[f] for f in row_feat],
               "cols": [str(v) for v in visits], "col_ids": [], "values": M.astype(np.float32),
               "states": np.zeros_like(M), "vmin": 0, "vmax": 5, "cmap": "viridis", "value_label": "detection state",
               "categorical": {"categories": DETECTION_STATES, "colors": DETECTION_COLORS},
               "agg": None, "col_tracks": [], "row_tracks": [track_p] if track_p else [], "groups": [],
               "state_legend": [], "col_selectable": False,
               "cell_samples": [[(data.samples.index[sample_at[(p, k)]] if (p, k) in sample_at else None)
                                 for k in range(len(visits))] for p in row_part]}
    return Figure(spec, payload)


# ================================================================== spatial
def geo_map(data: MosaicData, *, value: str | None = None, lat: str = "latitude", lon: str = "longitude",
            location: str | None = None, boundaries=None, agg: str = "mean", cmap: str = "viridis",
            title: str | None = None, height: int = 460) -> Figure:
    """Samples on a map (equirectangular), aggregated by location: bubble area = number of
    samples, colour = ``agg`` of ``value`` (any sample-level key, e.g. ``"richness"`` or
    ``"viral_dna:vOTU_00012"``; ``"detection:<feature>"`` gives detection rate).

    ``boundaries``: optional GeoJSON (path or dict) drawn as outlines — nothing is fetched from
    the internet. A colour shows where a virus was *detected in samples*, not where it infects.
    """
    import json as _json

    kw = clean_kwargs(locals())
    obs = data.obs_table()
    for c in (lat, lon):
        if c not in obs.columns:
            raise KeyError(f"sample metadata lacks {c!r}")
    la = pd.to_numeric(obs[lat], errors="coerce")
    lo = pd.to_numeric(obs[lon], errors="coerce")
    ok = la.notna() & lo.notna()
    key = obs[location].astype(str) if location else (la.round(4).astype(str) + "," + lo.round(4).astype(str))
    vals = None
    vlabel = None
    if value:
        if value.startswith("detection:"):
            vals = data.get_sample_values(value)
            vlabel = f"detection rate of {value.split(':', 1)[1]}"
        else:
            vals = pd.to_numeric(data.get_sample_values(value), errors="coerce")
            vlabel = f"{agg} {value}"
    rows = []
    for k, idx in obs.index[ok].groupby(key[ok]).items():
        idx = list(idx)
        r = {"location": k, "lat": float(la[idx].mean()), "lon": float(lo[idx].mean()), "n": len(idx), "samples": idx}
        if vals is not None:
            vv = vals.reindex(idx).dropna()
            r["value"] = float(getattr(vv, agg)()) if len(vv) else np.nan
            r["n_value"] = int(len(vv))
        rows.append(r)
    geo = None
    if boundaries is not None:
        geo = boundaries if isinstance(boundaries, dict) else _json.load(open(boundaries))
    paths = []
    if geo:
        def rings(g):
            t = g.get("type")
            if t == "Polygon":
                return g["coordinates"]
            if t == "MultiPolygon":
                return [r for poly in g["coordinates"] for r in poly]
            if t == "LineString":
                return [g["coordinates"]]
            if t == "MultiLineString":
                return g["coordinates"]
            return []
        feats = geo.get("features", [geo] if geo.get("type") == "Feature" else [])
        for f in feats:
            for ring in rings(f.get("geometry") or {}):
                paths.append(np.asarray(ring, np.float32)[:, :2].ravel())
    v = np.array([r.get("value", np.nan) for r in rows], float)
    col = encode_color(pd.Series(v), vlabel, cmap) if vals is not None else None
    spec = {"view": "geomap", "title": title or ("Sampling locations" + (f" · {vlabel}" if vlabel else "")),
            "height": height, "data": {}, "encoding": {"x": lon, "y": lat, "color": value},
            "call": {"function": "vm.pl.geo_map", "kwargs": {k: v for k, v in kw.items() if k != "boundaries"}},
            "provenance": provenance_rows(samples_with_coordinates=f"{int(ok.sum()):,} of {len(obs):,}",
                                          locations=f"{len(rows):,}", value=vlabel,
                                          boundaries="user GeoJSON" if geo else "none (no basemap is fetched)"),
            "notes": ["Colour reflects detection in samples collected at a location, not demonstrated infection there."]}
    payload = {"entity": "sample", "lat": np.array([r["lat"] for r in rows], np.float32),
               "lon": np.array([r["lon"] for r in rows], np.float32), "n": np.array([r["n"] for r in rows], np.int32),
               "locations": [r["location"] for r in rows], "samples": [r["samples"] for r in rows],
               "n_value": [r.get("n_value") for r in rows], "color": col, "paths": paths, "value_label": vlabel,
               "ids": [s for r in rows for s in r["samples"]]}
    return Figure(spec, payload)


_SVG_ALLOWED = {"svg", "g", "path", "rect", "circle", "ellipse", "line", "polyline", "polygon", "text", "tspan",
                "title", "desc", "defs", "lineargradient", "radialgradient", "stop", "clippath", "mask", "pattern",
                "symbol", "use", "marker", "style"}
_SVG_ATTR_BLOCK = re.compile(r"^on", re.I)
_URL_BAD = re.compile(r"^\s*(javascript|data:text/html|vbscript)", re.I)


def sanitize_svg(text: str) -> str:
    """Allow-list SVG sanitiser (XML-parsed): keeps shape/text/grouping/paint elements, drops
    everything else (script, foreignObject, iframe, animate*, set ...), event-handler attributes,
    and javascript:/data:text/html URLs in href/xlink:href/style. Raises on non-SVG input."""
    import xml.etree.ElementTree as ET

    text = re.sub(r"<!DOCTYPE[^>]*>", "", text, flags=re.I)        # no external entities / DTDs
    try:
        root = ET.fromstring(text)
    except ET.ParseError as e:
        raise ValueError(f"SVG could not be parsed: {e}") from e

    def local(tag):
        return tag.rsplit("}", 1)[-1].lower() if isinstance(tag, str) else ""

    if local(root.tag) != "svg":
        raise ValueError("root element must be <svg>")

    def clean(el):
        for child in list(el):
            if local(child.tag) not in _SVG_ALLOWED:
                el.remove(child)
                continue
            clean(child)
        for k in list(el.attrib):
            name, v = local(k), el.attrib[k]
            if _SVG_ATTR_BLOCK.match(name) or (name in ("href", "src") and _URL_BAD.match(v)) or \
                    (name == "style" and re.search(r"javascript:|expression\(|url\(\s*['\"]?\s*javascript", v, re.I)):
                del el.attrib[k]
        if local(el.tag) == "style" and el.text and re.search(r"javascript:|expression\(|@import", el.text, re.I):
            el.text = ""

    clean(root)
    ET.register_namespace("", "http://www.w3.org/2000/svg")
    ET.register_namespace("xlink", "http://www.w3.org/1999/xlink")
    return ET.tostring(root, encoding="unicode")


def anatomy(data: MosaicData, *, svg, region: str = "site", value: str | None = None, agg: str = "mean",
            cmap: str = "viridis", region_ids: dict | None = None, title: str | None = None,
            height: int = 460) -> Figure:
    """Colour regions of a user-supplied SVG (body map, tissue section, environmental schematic)
    by a sample-level value aggregated per ``region`` metadata value. SVG element ids must match
    region values (or pass ``region_ids={"gut": "svg-id"}``). Clicking a region selects its
    samples. Anatomy comes from your metadata and SVG; nothing is hard-coded."""
    import os

    kw = clean_kwargs(locals())
    text = open(svg).read() if (isinstance(svg, (str, os.PathLike)) and os.path.exists(svg)) else str(svg)
    if "<svg" not in text:
        raise ValueError("svg must be an SVG file path or SVG markup")
    text = sanitize_svg(text)
    obs = data.obs_table()
    if region not in obs.columns:
        raise KeyError(f"sample metadata lacks {region!r}")
    reg = obs[region].astype(str).where(obs[region].notna(), None)
    vals = pd.to_numeric(data.get_sample_values(value), errors="coerce") if value else None
    ids_in_svg = set(re.findall(r'\sid\s*=\s*["\']([^"\']+)["\']', text))
    regions = []
    for r in sorted(reg.dropna().unique()):
        sids = list(reg.index[reg == r])
        el = (region_ids or {}).get(r, r)
        entry = {"region": r, "element": el, "found": el in ids_in_svg, "n": len(sids), "samples": sids}
        if vals is not None:
            vv = vals.reindex(sids).dropna()
            entry["value"] = float(getattr(vv, agg)()) if len(vv) else None
            entry["n_value"] = int(len(vv))
        regions.append(entry)
    missing = [r["region"] for r in regions if not r["found"]]
    v = np.array([np.nan if r.get("value") is None else r["value"] for r in regions], float)
    col = encode_color(pd.Series(v), f"{agg} {value}", cmap) if vals is not None else None
    spec = {"view": "anatomy", "title": title or (f"{agg.capitalize()} {value} by {region}" if value else f"Samples by {region}"),
            "height": height, "data": {}, "encoding": {"color": value, "groupby": region},
            "call": {"function": "vm.pl.anatomy", "kwargs": {k: v for k, v in kw.items() if k != "svg"}},
            "provenance": provenance_rows(regions=f"{len(regions)}", unmatched_regions=", ".join(missing) or None,
                                          value=value, aggregation=agg if value else None),
            "notes": (["Regions with no matching SVG element: " + ", ".join(missing)] if missing else []) +
                     ["Colour reflects detection/abundance in samples taken from a region, not demonstrated infection of it."]}
    payload = {"entity": "sample", "svg": text, "regions": regions, "color": col,
               "ids": [s for r in regions for s in r["samples"]]}
    return Figure(spec, payload)
