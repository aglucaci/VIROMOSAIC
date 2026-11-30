"""Built-in views. Each function prepares data in Python (where biological correctness
lives) and returns a :class:`Figure` rendered by the shared JS/matplotlib renderers."""
from __future__ import annotations

import numpy as np
import pandas as pd

from .. import tl
from ..data.mosaic import MosaicData
from ..data.states import ObsState, state_legend
from ._common import (category_colors, clean_kwargs, default_hover, encode_color, hover_fields,
                      layer_description, missing_summary, provenance_rows)
from .._compat import renamed_kwarg
from .figure import Figure


def _default_layer(mod, preferred=("relative_abundance",)):
    for p in preferred:
        if p in mod.layers:
            return p
    return "raw"


def _transform(values: np.ndarray, how: str):
    if how == "none":
        return values, "value"
    if how == "log1p":
        return np.log1p(np.maximum(values, 0)), "log(1 + x)"
    if how == "log10":
        pos = values[np.isfinite(values) & (values > 0)]
        pc = float(pos.min()) / 2 if pos.size else 1e-6
        return np.log10(np.maximum(values, 0) + pc), f"log10(x + {pc:.2g})"
    if how == "zscore":
        mu = np.nanmean(values, axis=1, keepdims=True)
        sd = np.nanstd(values, axis=1, keepdims=True)
        return (values - mu) / np.where(sd > 0, sd, 1), "row z-score"
    raise ValueError("transform must be 'log1p', 'log10', 'zscore' or 'none'")


# ===================================================================== heatmap
@renamed_kwarg("dense_limit", "max_dense_cells", since="1.0", removed_in="2.0")
def heatmap(data: MosaicData, *, modality: str | None = None, layer: str | None = None, groupby: str | None = None,
            feature_rank: str | None = None, top_features: int | None = None, features=None, samples=None,
            cluster_samples: bool = True, cluster_features: bool = True, annotations=None,
            row_annotation: str | None = "auto", transform: str | None = None, cmap: str | None = None,
            max_rows: int = 800, max_cols: int = 3000, max_dense_cells: float = 2e7, title: str | None = None,
            height: int = 520) -> Figure:
    """Features (or taxa at ``feature_rank``) × samples heatmap.

    Non-observed cells keep their state (NA / below detection / not assayed) and are
    drawn distinctly. When there are more rows/columns than ``max_rows``/``max_cols``
    the matrix is aggregated into blocks that retain mean, max and prevalence so rare
    but strongly detected features remain visible (multiscale level of detail).
    """
    kw = clean_kwargs(locals())
    mod = data.modality(modality)
    layer = layer or _default_layer(mod)
    sids = data.samples.index if samples is None else pd.Index([str(s) for s in samples])
    obs = data.obs_table().reindex(sids)
    A = mod.aligned(sids, layer)
    Araw = mod.aligned(sids, "raw") if layer != "raw" else A
    feat_ids = mod.var_names
    if features is not None:
        keep = feat_ids.get_indexer(pd.Index([str(f) for f in features]))
        keep = keep[keep >= 0]
        A, Araw, feat_ids = A.columns(keep), Araw.columns(keep), feat_ids[keep]
    if transform is None:
        transform = "none" if (layer in ("clr",) or mod.measurement.startswith("log")) else (
            "log10" if layer in ("relative_abundance", "cpm", "tpm") else "log1p")
    row_entity, row_members = "feature", None
    if feature_rank:
        import scipy.sparse as _sp

        labels = data.taxonomy_labels(feature_rank, feat_ids)
        codes, taxa = pd.factorize(labels.to_numpy())
        G = _sp.csr_matrix((np.ones(len(codes)), (np.arange(len(codes)), codes)), shape=(len(codes), len(taxa)))
        members = np.asarray(G.sum(axis=0)).ravel()
        nobs = np.where(A.assayed[:, None], members[None, :] - (A.nonobserved() @ G).toarray(), 0)
        v = np.where(nobs > 0, (A.X @ G).toarray(), np.nan)
        raw_v = np.where(nobs > 0, (Araw.X @ G).toarray(), np.nan)
        st = np.where(nobs > 0, 0, np.where(A.assayed[:, None], ObsState.MISSING, ObsState.NOT_ASSAYED)).astype(np.uint8)
        row_members = [list(feat_ids[codes == i]) for i in range(len(taxa))]
        feat_ids = pd.Index(taxa)
        row_entity = "taxon"
    else:
        if top_features is not None and A.shape[1] > top_features:
            nob = A.n_observed_per_feature()
            score = np.divide(np.asarray(A.X.sum(axis=0)).ravel(), nob, out=np.full(A.shape[1], -np.inf),
                              where=nob > 0)
            top = np.argsort(-score, kind="stable")[:top_features]
            A, Araw, feat_ids = A.columns(top), Araw.columns(top), feat_ids[top]
        elif A.shape[0] * A.shape[1] > max_dense_cells:
            return _heatmap_multiscale(data, mod, A, Araw, sids, obs, feat_ids, layer=layer, groupby=groupby,
                                       annotations=annotations, transform=transform, cmap=cmap, max_rows=max_rows,
                                       max_cols=max_cols, title=title, height=height, kw=kw)
        v, st = A.to_dense()
        raw_v, _ = Araw.to_dense()
    M = v.T                                           # rows × samples
    S = st.T
    R = raw_v.T
    if top_features is not None and M.shape[0] > top_features:
        with np.errstate(all="ignore"):
            score = np.nanmean(np.where(S == 0, M, np.nan), axis=1)
        top = np.argsort(-np.nan_to_num(score, nan=-np.inf))[:top_features]
        M, S, R, feat_ids = M[top], S[top], R[top], feat_ids[top]
        if row_members is not None:
            row_members = [row_members[i] for i in top]
    T, value_label = _transform(np.where(S == 0, M, np.nan), transform)
    cmap = cmap or ("rdbu" if transform in ("zscore",) or layer == "clr" else "viridis")
    notes = []
    # ---- column order: group, then clustering within group
    col_order = np.arange(len(sids))
    groups = []
    gvals = obs[groupby].astype(str).where(obs[groupby].notna(), "NA").to_numpy() if groupby else None
    if groupby:
        cats = sorted(pd.unique(gvals))
        col_order = []
        for c in cats:
            idx = np.flatnonzero(gvals == c)
            if cluster_samples and 2 < len(idx) <= 3000:
                idx = idx[tl.hierarchical_order(np.nan_to_num(T[:, idx].T, nan=np.nanmin(T) if np.isfinite(T).any() else 0))]
            groups.append({"name": c, "start": len(col_order), "end": len(col_order) + len(idx)})
            col_order.extend(idx.tolist())
        col_order = np.array(col_order, dtype=int)
    elif cluster_samples and 2 < len(sids) <= 3000:
        col_order = tl.hierarchical_order(np.nan_to_num(T.T, nan=np.nanmin(T) if np.isfinite(T).any() else 0))
    # ---- row order
    row_order = np.arange(M.shape[0])
    if cluster_features and 2 < M.shape[0] <= 4000:
        fill = np.nanmin(T) if np.isfinite(T).any() else 0
        row_order = tl.hierarchical_order(np.nan_to_num(T, nan=fill))
    elif M.shape[0] > 4000:
        rk = data.taxonomy_ranks
        key = data.taxonomy_labels(rk[-1], feat_ids).to_numpy() if (rk and row_entity == "feature") else np.zeros(M.shape[0])
        with np.errstate(all="ignore"):
            ab = -np.nan_to_num(np.nanmean(T, axis=1), nan=0)
        row_order = np.lexsort((ab, key))
        notes.append("Rows ordered by taxonomy then mean abundance (too many to cluster).")
    T, S, R = T[row_order][:, col_order], S[row_order][:, col_order], R[row_order][:, col_order]
    feat_ids = feat_ids[row_order]
    if row_members is not None:
        row_members = [row_members[i] for i in row_order]
    col_ids = sids[col_order]
    # ---- level of detail
    agg = None
    n_rows_full, n_cols_full = T.shape
    rb = min(T.shape[0], max_rows)
    cb = min(T.shape[1], max_cols)
    if (rb, cb) != T.shape:
        bs = tl.block_summary(np.nan_to_num(T, nan=0), S, rb, cb)
        braw = tl.block_summary(np.nan_to_num(R, nan=0), S, rb, cb)
        members = [list(feat_ids[bs["row_bin"] == i]) for i in range(rb)]
        if row_members is not None:
            members = [sum((row_members[j] for j in np.flatnonzero(bs["row_bin"] == i)), []) for i in range(rb)]
        col_members = [list(col_ids[bs["col_bin"] == j]) for j in range(cb)]
        agg = {"mean": bs["mean"], "max": bs["max"], "prevalence": braw["prevalence"], "n": bs["n"],
               "missing": bs["missing"], "rows_full": n_rows_full, "cols_full": n_cols_full,
               "col_members": col_members if cb != n_cols_full else None}
        Tshow = bs["mean"]
        Sshow = np.where(bs["n"] > 0, 0, ObsState.MISSING).astype(np.uint8)
        row_labels = [f"{feat_ids[bs['row_bin'] == i][0]} … (+{int((bs['row_bin'] == i).sum()) - 1})"
                      if (bs["row_bin"] == i).sum() > 1 else str(feat_ids[bs["row_bin"] == i][0]) for i in range(rb)]
        row_members = members
        if cb != n_cols_full:
            col_ids_show = [f"{m[0]} … (+{len(m) - 1})" if len(m) > 1 else m[0] for m in col_members]
            groups = []
            notes.append(f"Columns aggregated: {n_cols_full:,} samples into {cb:,} blocks.")
        else:
            col_ids_show = list(col_ids)
        notes.append(f"Rows aggregated: {n_rows_full:,} {row_entity}s into {rb:,} blocks; block statistic "
                     "selectable (mean / max / prevalence) so rare features are not averaged away.")
    else:
        Tshow, Sshow = T, S
        row_labels = [str(x) for x in feat_ids]
        col_ids_show = list(col_ids)
    fin = Tshow[np.isfinite(Tshow) & (Sshow == 0)]
    vmin, vmax = (float(np.percentile(fin, 1)), float(np.percentile(fin, 99.5))) if fin.size else (0.0, 1.0)
    if cmap == "rdbu":
        m = max(abs(vmin), abs(vmax))
        vmin, vmax = -m, m
    # ---- annotation tracks
    if annotations is None:
        annotations = [a for a in [groupby] + [c for c in ("site", "cohort", "timepoint") if c != groupby]
                       if a and a in obs.columns][:3]
    col_tracks = []
    if agg is None or agg["col_members"] is None:
        for a in annotations:
            if a in obs.columns:
                col_tracks.append(encode_color(obs[a].reindex(col_ids), a))
    row_tracks = []
    if row_entity == "feature" and agg is None:
        rank = data.taxonomy_ranks
        ra = row_annotation
        if ra == "auto":
            ra = "family" if "family" in rank else (rank[-1] if rank else None)
        if ra:
            row_tracks.append(encode_color(data.taxonomy_labels(ra, feat_ids) if ra in rank
                                           else data.features[ra].reindex(feat_ids), ra))
    title = title or (f"{mod.name}: {'taxa at ' + feature_rank if feature_rank else 'viral features'} × samples")
    spec = {
        "view": "heatmap", "title": title, "height": height,
        "data": {"modality": mod.name, "layer": layer, "rank": feature_rank},
        "encoding": {"x": "sample_id", "y": row_entity, "color": value_label, "groupby": groupby},
        "color_scale": cmap,
        "call": {"function": "vm.pl.heatmap", "kwargs": kw},
        "provenance": provenance_rows(
            input_modality=mod.name, layer=layer_description(data, mod.name, layer), display_transform=value_label,
            rows=f"{n_rows_full:,} {row_entity}s" + (f" (top {top_features} by mean)" if top_features else ""),
            samples=f"{n_cols_full:,}", missing_data=missing_summary(S),
            ordering=("grouped by " + groupby + ", " if groupby else "") + ("clustered (average linkage)" if cluster_samples else "input order")),
        "notes": notes,
    }
    payload = {
        "rows": row_labels, "row_entity": row_entity, "row_members": row_members,
        "cols": col_ids_show, "col_ids": list(col_ids), "values": Tshow.astype(np.float32), "states": Sshow,
        "vmin": vmin, "vmax": vmax, "cmap": cmap, "value_label": value_label, "agg": agg,
        "col_tracks": col_tracks, "row_tracks": row_tracks, "groups": groups, "state_legend": state_legend(),
    }
    return Figure(spec, payload)


def _heatmap_multiscale(data, mod, A, Araw, sids, obs, feat_ids, *, layer, groupby, annotations, transform, cmap,
                        max_rows, max_cols, title, height, kw) -> Figure:
    """Sparse level-of-detail heatmap: never densifies the full matrix. Rows are ordered by
    taxonomy then mean abundance, columns by group; blocks keep mean/max/prevalence."""
    if transform == "zscore":
        raise ValueError("transform='zscore' is not available for the multiscale heatmap; use top_features")
    n_s, n_f = A.shape
    # orders
    nob = A.n_observed_per_feature()
    mean_raw = np.divide(np.asarray(A.X.sum(axis=0)).ravel(), nob, out=np.zeros(n_f), where=nob > 0)
    rk = data.taxonomy_ranks
    tax = data.taxonomy_labels(rk[-1], feat_ids).to_numpy() if rk else np.zeros(n_f)
    row_order = np.lexsort((-mean_raw, tax))
    groups = []
    if groupby:
        gv = obs[groupby].astype(str).where(obs[groupby].notna(), "NA").to_numpy()
        col_order = np.concatenate([np.flatnonzero(gv == c) for c in sorted(pd.unique(gv))])
        start = 0
        for c in sorted(pd.unique(gv)):
            k = int((gv == c).sum())
            groups.append({"name": c, "start": start, "end": start + k})
            start += k
    else:
        col_order = np.arange(n_s)
    rb, cb = min(n_f, max_rows), min(n_s, max_cols)
    rpos = np.empty(n_f, np.int64)
    rpos[row_order] = np.arange(n_f)
    cpos = np.empty(n_s, np.int64)
    cpos[col_order] = np.arange(n_s)
    feat_bin = np.minimum(rpos * rb // n_f, rb - 1)
    samp_bin = np.minimum(cpos * cb // n_s, cb - 1)
    value_label = {"log1p": "log(1 + x)", "none": "value"}.get(transform)
    Xt = A.X.copy()
    if transform == "log10":
        pos = A.X.data[A.X.data > 0]
        pc = float(pos.min()) / 2 if pos.size else 1e-6
        tf = lambda x: np.log10(np.maximum(x, 0) + pc)
        value_label = f"log10(x + {pc:.2g})"
    elif transform == "log1p":
        tf = lambda x: np.log1p(np.maximum(x, 0))
    else:
        tf = lambda x: x
    t0 = float(tf(np.array([0.0]))[0])
    Xt.data = tf(Xt.data) - t0
    bt = tl.block_summary_sparse(Xt, A.S, samp_bin, feat_bin, cb, rb, row_valid=A.assayed)
    br = tl.block_summary_sparse(Araw.X, A.S, samp_bin, feat_bin, cb, rb, row_valid=A.assayed)
    mean_t = (bt["mean"] + t0).T
    max_t = np.where(np.isfinite(br["max"]), tf(np.nan_to_num(br["max"])), np.nan).T
    prev = br["prevalence"].T
    n = bt["n"].T
    missing = bt["missing"].T
    assayed_per_bin = np.bincount(samp_bin, weights=A.assayed.astype(float), minlength=cb)
    states = np.where(n > 0, 0, np.where(assayed_per_bin[None, :] > 0, ObsState.MISSING,
                                         ObsState.NOT_ASSAYED)).astype(np.uint8)
    fin = mean_t[np.isfinite(mean_t) & (states == 0)]
    vmin, vmax = (float(np.percentile(fin, 1)), float(np.percentile(fin, 99.5))) if fin.size else (0.0, 1.0)
    cmap = cmap or ("rdbu" if layer == "clr" else "viridis")
    if cmap == "rdbu":
        m = max(abs(vmin), abs(vmax))
        vmin, vmax = -m, m
    ordered_f = feat_ids[row_order]
    bin_sizes_f = np.bincount(feat_bin, minlength=rb)
    starts_f = np.concatenate([[0], np.cumsum(bin_sizes_f)[:-1]])
    row_members = [list(ordered_f[a:a + k]) for a, k in zip(starts_f, bin_sizes_f)]
    row_labels = [f"{m[0]} … (+{len(m) - 1})" if len(m) > 1 else m[0] for m in row_members]
    ordered_s = sids[col_order]
    bin_sizes_s = np.bincount(samp_bin, minlength=cb)
    starts_s = np.concatenate([[0], np.cumsum(bin_sizes_s)[:-1]])
    col_members = [list(ordered_s[a:a + k]) for a, k in zip(starts_s, bin_sizes_s)]
    col_aggregated = cb != n_s
    if col_aggregated:
        groups = []
    col_tracks = []
    if annotations is None:
        annotations = [a for a in [groupby] if a]
    if not col_aggregated:
        col_tracks = [encode_color(obs[a].reindex(ordered_s), a) for a in annotations if a in obs.columns]
    notes = [f"Multiscale view of {n_f:,} features × {n_s:,} samples ({A.X.nnz:,} non-zero cells) computed sparsely; "
             f"rows aggregated into {rb:,} blocks" + (f", columns into {cb:,}" if col_aggregated else "") +
             ". Block statistic selectable (mean / max / prevalence) so rare features are not averaged away.",
             "Rows ordered by taxonomy then mean abundance; columns by group (no clustering at this scale)."]
    title = title or f"{mod.name}: all viral features × samples (multiscale)"
    spec = {"view": "heatmap", "title": title, "height": height,
            "data": {"modality": mod.name, "layer": layer, "rank": None},
            "encoding": {"x": "sample_id", "y": "feature", "color": value_label, "groupby": groupby},
            "color_scale": cmap, "call": {"function": "vm.pl.heatmap", "kwargs": kw},
            "provenance": provenance_rows(input_modality=mod.name, layer=layer_description(data, mod.name, layer),
                                          display_transform=value_label, rows=f"{n_f:,} features",
                                          samples=f"{n_s:,}", aggregation="sparse block summary (n, mean, max, prevalence)",
                                          missing_data=f"explicitly tracked: {A.S.nnz:,} non-observed cells, "
                                                       f"{int((~A.assayed).sum()):,} samples not assayed"),
            "notes": notes}
    payload = {"rows": row_labels, "row_entity": "feature", "row_members": row_members,
               "cols": [f"{m[0]} … (+{len(m) - 1})" if len(m) > 1 else m[0] for m in col_members] if col_aggregated
               else list(ordered_s), "col_ids": list(ordered_s),
               "values": mean_t.astype(np.float32), "states": states, "vmin": vmin, "vmax": vmax, "cmap": cmap,
               "value_label": value_label,
               "agg": {"mean": mean_t.astype(np.float32), "max": max_t.astype(np.float32),
                       "prevalence": prev.astype(np.float32), "n": n.astype(np.float32),
                       "missing": missing.astype(np.float32), "rows_full": n_f, "cols_full": n_s,
                       "col_members": col_members if col_aggregated else None},
               "col_tracks": col_tracks, "row_tracks": [], "groups": groups, "state_legend": state_legend()}
    return Figure(spec, payload)


# =================================================================== embedding
def embedding(data: MosaicData, *, basis: str = "pcoa", color: str | None = None, components=(1, 2),
              hover=None, cmap: str = "viridis", point_size: float | None = None, title: str | None = None,
              height: int = 480) -> Figure:
    """Samples in a precomputed embedding (PCoA, PCA, UMAP, NMDS, or any imported table)."""
    kw = clean_kwargs(locals())
    if basis not in data.embeddings:
        if basis == "pcoa":
            tl.pcoa(data)
        else:
            raise KeyError(f"no embedding {basis!r}; available: {list(data.embeddings)}. "
                           f"Compute one with vm.tl.pcoa / vm.tl.pca / vm.tl.umap or add data.embeddings[name].")
    emb = data.embeddings[basis]
    cx, cy = emb.columns[components[0] - 1], emb.columns[components[1] - 1]
    ids = emb.index
    obs = data.obs_table()
    meta = data.uns.get("embeddings", {}).get(basis, {})
    ve = meta.get("variance_explained")

    def lab(c, k):
        return f"{c} ({ve[k - 1]:.1%})" if ve and k - 1 < len(ve) else c

    col = None
    if color:
        col = encode_color(data.get_sample_values(color).reindex(ids), color, cmap)
    hv = list(hover) if hover is not None else default_hover(obs, [color] if color and color in obs.columns else [])
    spec = {
        "view": "embedding", "title": title or f"{basis.upper()} of samples" + (f" · {color}" if color else ""),
        "height": height, "data": {"basis": basis},
        "encoding": {"x": cx, "y": cy, "color": color},
        "color_scale": cmap,
        "call": {"function": "vm.pl.embedding", "kwargs": kw},
        "provenance": provenance_rows(embedding=basis, method=meta.get("method"), distance=meta.get("distance"),
                                      layer=meta.get("layer"), samples=f"{len(ids):,}",
                                      variance_explained=", ".join(f"{x:.1%}" for x in ve[:3]) if ve else None),
        "notes": ([f"Negative-eigenvalue fraction {meta['negative_eigenvalue_fraction']:.1%} (non-Euclidean distance)."]
                  if meta.get("negative_eigenvalue_fraction", 0) > 0.05 else []),
    }
    payload = {"entity": "sample", "ids": list(ids), "x": emb[cx].to_numpy(np.float32), "y": emb[cy].to_numpy(np.float32),
               "xlabel": lab(cx, components[0]), "ylabel": lab(cy, components[1]), "color": col,
               "hover": hover_fields(obs, ids, hv), "size": point_size, "equal_aspect": meta.get("method") == "pcoa"}
    return Figure(spec, payload)


def scatter(data: MosaicData, *, x: str, y: str, color: str | None = None, xlog: bool = False, ylog: bool = False,
            hover=None, cmap: str = "viridis", title: str | None = None, height: int = 420) -> Figure:
    """Sample-level scatter of any two resolvable values (metadata columns, diversity,
    embedding axes ``"pcoa:1"`` or features of any modality ``"proteomics:PROT001"``)."""
    kw = clean_kwargs(locals())
    obs = data.obs_table()
    xs = pd.to_numeric(data.get_sample_values(x), errors="coerce")
    ys = pd.to_numeric(data.get_sample_values(y), errors="coerce")
    ok = xs.notna() & ys.notna()
    ids = xs.index[ok]
    col = encode_color(data.get_sample_values(color).reindex(ids), color, cmap) if color else None
    hv = list(hover) if hover is not None else default_hover(obs, [color] if color in obs.columns else [])
    spec = {"view": "embedding", "title": title or f"{y} vs {x}", "height": height,
            "data": {}, "encoding": {"x": x, "y": y, "color": color},
            "call": {"function": "vm.pl.scatter", "kwargs": kw},
            "provenance": provenance_rows(x=x, y=y, samples=f"{len(ids):,} with both values",
                                          excluded=f"{int((~ok).sum()):,} samples lacking x or y"),
            "notes": []}
    payload = {"entity": "sample", "ids": list(ids), "x": xs[ok].to_numpy(np.float32), "y": ys[ok].to_numpy(np.float32),
               "xlabel": x, "ylabel": y, "xlog": xlog, "ylog": ylog, "color": col, "hover": hover_fields(obs, ids, hv)}
    return Figure(spec, payload)


# ================================================================= composition
def composition(data: MosaicData, *, modality: str | None = None, layer: str = "raw", rank: str = "family",
                groupby: str | None = None, top_n: int = 10, relative: bool = True, sort_by: str | None = None,
                title: str | None = None, height: int = 420) -> Figure:
    """Taxonomic composition per sample (or per group, with the live selection shown
    as an extra bar). Unclassified taxa are never folded into "Other"."""
    kw = clean_kwargs(locals())
    mod = data.modality(modality)
    if not data.taxonomy_ranks:
        raise ValueError("composition needs taxonomy: data.add_taxonomy(...) or taxonomy columns in features")
    if rank not in data.taxonomy_ranks:
        raise KeyError(f"rank {rank!r} unavailable; choose from {data.taxonomy_ranks}")
    A = data.aggregate(rank, mod.name, layer)        # samples × taxa, NaN = not assayed/all missing
    tot = A.sum(axis=1, min_count=1)
    F = A.div(tot.where(tot > 0), axis=0) if relative else A
    mean = F.mean(axis=0, skipna=True).sort_values(ascending=False)
    classified = [t for t in mean.index if not str(t).startswith("Unclassified")]
    top = classified[:top_n]
    uncl = [t for t in mean.index if str(t).startswith("Unclassified")]
    shown_uncl = uncl[:3]
    rest = [t for t in mean.index if t not in top and t not in shown_uncl]
    rest_uncl = [t for t in rest if str(t).startswith("Unclassified")]
    rest_cls = [t for t in rest if t not in rest_uncl]
    cols = {t: F[t] for t in top}
    for t in shown_uncl:
        cols[t] = F[t]
    if rest_uncl:
        cols["Unclassified (other)"] = F[rest_uncl].sum(axis=1, min_count=1)
    if rest_cls:
        cols["Other"] = F[rest_cls].sum(axis=1, min_count=1)
    C = pd.DataFrame(cols)
    obs = data.obs_table()
    order = C.index
    if sort_by:
        if sort_by in C.columns:
            order = C[sort_by].sort_values(ascending=False).index
        elif sort_by in obs.columns:
            order = obs[sort_by].sort_values(kind="stable").index
    elif groupby is None and top:
        order = C[top[0]].sort_values(ascending=False, na_position="last").index
    C = C.loc[order]
    groups = obs[groupby].reindex(C.index).astype(object).where(obs[groupby].reindex(C.index).notna(), "NA").astype(str).tolist() if groupby else None
    assayed = ~C.isna().all(axis=1)
    taxa = list(C.columns)
    spec = {
        "view": "composition", "title": title or f"Composition at {rank} ({mod.name})", "height": height,
        "data": {"modality": mod.name, "layer": layer, "rank": rank},
        "encoding": {"x": groupby or "sample_id", "y": "relative abundance" if relative else layer, "color": rank,
                     "groupby": groupby},
        "call": {"function": "vm.pl.composition", "kwargs": kw},
        "provenance": provenance_rows(input_modality=mod.name, layer=layer_description(data, mod.name, layer),
                                      rank=rank, aggregation="sum of observed features per taxon",
                                      taxa_shown=f"top {len(top)} classified + unclassified kept separate",
                                      samples=f"{int(assayed.sum()):,} assayed of {len(C):,}"),
        "notes": [],
    }
    payload = {"samples": list(C.index), "groups": groups, "taxa": taxa, "colors": category_colors(taxa),
               "matrix": C.to_numpy(np.float32), "relative": relative,
               "mode": "group" if groupby else "sample", "assayed": assayed.to_numpy()}
    return Figure(spec, payload)


# =================================================================== diversity
def diversity(data: MosaicData, *, metric: str = "shannon", groupby: str | None = None,
              modality: str | None = None, kind: str = "box", hover=None, title: str | None = None,
              height: int = 400) -> Figure:
    """Alpha-diversity distribution per group (box + points; ``kind='violin'`` for static export)."""
    kw = clean_kwargs(locals())
    obs = data.obs_table()
    pre = "" if (modality is None or modality == data.default_modality) else f"{modality}_"
    col = f"{pre}{metric}"
    if col not in obs.columns:
        tl.alpha_diversity(data, modality=modality, metrics=[metric])
        obs = data.obs_table()
    vals = obs[col]
    ids = vals.index[vals.notna()]
    g = (obs.loc[ids, groupby].astype(object).where(obs.loc[ids, groupby].notna(), "NA").astype(str)
         if groupby else pd.Series("all", index=ids))
    cats = sorted(g.unique(), key=lambda x: (str(x)))
    test = None
    if groupby and len(cats) > 1:
        from ..stats import compare_groups

        try:
            test = compare_groups(data, col, groupby)
        except ValueError:
            test = None
    hv = list(hover) if hover is not None else default_hover(obs)
    spec = {
        "view": "diversity", "title": title or f"{metric.capitalize()} diversity" + (f" by {groupby}" if groupby else ""),
        "height": height, "data": {"modality": modality or data.default_modality, "metric": col},
        "encoding": {"x": groupby, "y": col, "groupby": groupby},
        "call": {"function": "vm.pl.diversity", "kwargs": kw},
        "provenance": provenance_rows(metric=col, computed_on="observed cells only (non-observed excluded)",
                                      samples=f"{len(ids):,}",
                                      test=(f"{test['test']} p = {test['pvalue']:.3g}" if test else None)),
        "notes": [],
    }
    payload = {"entity": "sample", "ids": list(ids), "values": vals.loc[ids].to_numpy(np.float32),
               "groups": g.tolist(), "categories": cats, "colors": category_colors(cats), "ylabel": col,
               "kind": kind, "hover": hover_fields(obs, ids, hv), "test": test}
    return Figure(spec, payload)


# ================================================================== prevalence
def prevalence(data: MosaicData, *, modality: str | None = None, layer: str = "raw", color: str | None = "auto",
               group: str | None = None, groupby: str | None = None, title: str | None = None,
               height: int = 440) -> Figure:
    """Prevalence (detected / observed assays) vs. mean abundance when detected, per feature.
    Distinguishes core (high prevalence) from rare populations."""
    kw = clean_kwargs(locals())
    mod = data.modality(modality)
    P = tl.prevalence(data, modality=mod.name, layer=layer, groupby=groupby)
    P = P[P["group"] == (group or ("all" if not groupby else P["group"].iloc[0]))]
    P = P[P["n_detected"] > 0].set_index("feature_id")
    ids = P.index
    if color == "auto":
        color = "family" if "family" in data.taxonomy_ranks else None
    col = None
    if color:
        s = data.taxonomy_labels(color, ids) if color in data.taxonomy_ranks else data.features[color].reindex(ids)
        if color in data.taxonomy_ranks:
            top = s.value_counts().index[:12]
            s = s.where(s.isin(top) | s.str.startswith("Unclassified"), "Other")
        col = encode_color(s, color)
    feats = data.features.reindex(ids)
    hover = {"n detected / observed": [f"{int(a)}/{int(b)}" for a, b in zip(P["n_detected"], P["n_observed"])],
             "95% CI": [f"{a:.2f}–{b:.2f}" for a, b in zip(P["ci_low"], P["ci_high"])]}
    for c in ("family", "genus", "host_prediction", "sequence_length", "completeness"):
        if c in feats.columns:
            hover[c] = [None if pd.isna(x) else (round(x, 2) if isinstance(x, float) else str(x)) for x in feats[c]]
    spec = {
        "view": "prevalence", "title": title or f"Prevalence vs. abundance ({mod.name})", "height": height,
        "data": {"modality": mod.name, "layer": layer},
        "encoding": {"x": "prevalence", "y": "mean_abundance_detected", "color": color},
        "call": {"function": "vm.pl.prevalence", "kwargs": kw},
        "provenance": provenance_rows(input_modality=mod.name, layer=layer_description(data, mod.name, layer),
                                      prevalence="detected / observed assays (Wilson 95% CI)",
                                      features=f"{len(ids):,} detected at least once",
                                      group=group or ("all samples" if not groupby else None)),
        "notes": ["Missing, below-detection and not-assayed cells are excluded from the denominator, not counted as absences."],
    }
    payload = {"entity": "feature", "ids": list(ids), "x": P["prevalence"].to_numpy(np.float32),
               "y": P["mean_abundance_detected"].to_numpy(np.float32), "xlabel": "Prevalence",
               "ylabel": f"Mean {layer} when detected", "ylog": True, "color": col, "hover": hover}
    return Figure(spec, payload)


# ============================================================== rank abundance
def rank_abundance(data: MosaicData, *, modality: str | None = None, groupby: str | None = None,
                   title: str | None = None, height: int = 400) -> Figure:
    """Mean relative abundance by rank (dominant vs. rare populations), per group."""
    kw = clean_kwargs(locals())
    mod = data.modality(modality)
    import scipy.sparse as _sp

    A = mod.aligned(data.samples.index, "raw")
    tot = np.asarray(A.X.sum(axis=1)).ravel()
    F = (_sp.diags(np.divide(1.0, tot, out=np.zeros_like(tot), where=tot > 0)) @ A.X).tocsr()
    valid = A.assayed & (tot > 0)
    obs = data.obs_table()
    g = (obs[groupby].reindex(data.samples.index).astype(str) if groupby
         else pd.Series("all", index=data.samples.index)).to_numpy()
    series = []
    cats = sorted(pd.unique(g))
    for c in cats:
        rows = np.flatnonzero((g == c) & valid)
        if not len(rows):
            continue
        nobs = len(rows) - np.asarray(A.nonobserved(rows).sum(axis=0)).ravel()
        m = np.divide(np.asarray(F[rows].sum(axis=0)).ravel(), nobs, out=np.zeros(F.shape[1]), where=nobs > 0)
        order = np.argsort(-m, kind="stable")
        order = order[m[order] > 0]
        series.append({"name": c, "y": m[order].astype(np.float32), "ids": list(mod.var_names[order])})
    cats = [s_["name"] for s_ in series]
    spec = {"view": "rank_abundance", "title": title or "Rank–abundance", "height": height,
            "data": {"modality": mod.name, "layer": "raw"}, "encoding": {"x": "rank", "y": "mean relative abundance",
                                                                         "groupby": groupby},
            "call": {"function": "vm.pl.rank_abundance", "kwargs": kw},
            "provenance": provenance_rows(input_modality=mod.name, normalisation="per-sample relative abundance of observed cells"),
            "notes": []}
    payload = {"entity": "feature", "series": series, "colors": category_colors(cats), "xlabel": "Rank",
               "ylabel": "Mean relative abundance", "ylog": True, "xlog": True}
    return Figure(spec, payload)


# ========================================================= modality comparison
def modality_comparison(data: MosaicData, *, x: str, y: str, x_layer: str | None = None, y_layer: str | None = None,
                        color: str | None = "auto", max_points: int = 60000, random_state: int = 0,
                        title: str | None = None, height: int = 460) -> Figure:
    """Paired values of the same features in two modalities (e.g. viral DNA vs RNA),
    one point per sample × feature observed in both with a positive value in either."""
    kw = clean_kwargs(locals())
    mx, my = data.modality(x), data.modality(y)
    x_layer = x_layer or _default_layer(mx)
    y_layer = y_layer or _default_layer(my)
    common = mx.var_names.intersection(my.var_names)
    if not len(common):
        raise ValueError(f"modalities {x!r} and {y!r} share no features")
    sids = data.samples.index
    AX = mx.subset(var=common).aligned(sids, x_layer)
    AY = my.subset(var=common).aligned(sids, y_layer)
    # candidate cells: positive in either; keep those observed in both and assayed in both
    P = ((AX.X > 0).astype(np.int8) + (AY.X > 0).astype(np.int8)).tocoo()
    si, fi = P.row, P.col
    ok = AX.assayed[si] & AY.assayed[si]
    if AX.S.nnz or AY.S.nnz:
        ok &= (np.asarray(AX.S[si, fi]).ravel() == 0) & (np.asarray(AY.S[si, fi]).ravel() == 0)
    si, fi = si[ok], fi[ok]
    n_all = len(si)
    xv_all = np.asarray(AX.X[si, fi]).ravel()
    yv_all = np.asarray(AY.X[si, fi]).ravel()
    n_only_x, n_only_y = int(((xv_all > 0) & (yv_all == 0)).sum()), int(((xv_all == 0) & (yv_all > 0)).sum())
    notes = []
    if n_only_x or n_only_y:
        notes.append(f"{n_only_y:,} pairs detected only in {y} are drawn on the 'not detected' line at the left; "
                     f"{n_only_x:,} detected only in {x} on the line at the bottom (a zero has no place on a log axis).")
    if n_all > max_points:
        rng = np.random.default_rng(random_state)
        k = rng.choice(n_all, max_points, replace=False)
        si, fi = si[k], fi[k]
        notes.append(f"Random subsample of {max_points:,} of {n_all:,} pairs (random_state={random_state}).")
    notes.append("Axes compare two assays of the same samples; library preparation, normalisation and detection "
                 "sensitivity differ between them, so a difference is not by itself a biological difference.")
    names = f"{x} {y}".lower()
    if "rna" in names and "dna" in names:
        notes.append("An RNA/DNA ratio is not by itself a measure of viral activity.")
    fids = common[fi]
    if color == "auto":
        color = "family" if "family" in data.taxonomy_ranks else None
    col = None
    if color:
        s = data.taxonomy_labels(color, fids) if color in data.taxonomy_ranks else data.features[color].reindex(fids)
        s = pd.Series(np.asarray(s), index=range(len(fids)))
        if color in data.taxonomy_ranks:
            top = s.value_counts().index[:12]
            s = s.where(s.isin(top) | s.str.startswith("Unclassified"), "Other")
        col = encode_color(s, color)
    hover = {"sample": list(sids[si]), "feature": list(fids)}
    spec = {"view": "modality_comparison", "title": title or f"{x} vs {y}", "height": height,
            "data": {"x_modality": x, "y_modality": y, "x_layer": x_layer, "y_layer": y_layer},
            "encoding": {"x": f"{x}:{x_layer}", "y": f"{y}:{y_layer}", "color": color},
            "call": {"function": "vm.pl.modality_comparison", "kwargs": kw},
            "provenance": provenance_rows(x=f"{x} ({layer_description(data, x, x_layer)})",
                                          y=f"{y} ({layer_description(data, y, y_layer)})",
                                          matched_on="sample_id", shared_features=f"{len(common):,}",
                                          pairs=f"{n_all:,} observed in both",
                                          detected_in_one_only=f"{n_only_x:,} {x} only, {n_only_y:,} {y} only"),
            "notes": notes}
    xv = np.asarray(AX.X[si, fi]).ravel().astype(np.float32)
    yv = np.asarray(AY.X[si, fi]).ravel().astype(np.float32)
    payload = {"entity": "pair", "ids": [f"{a}|{b}" for a, b in zip(sids[si], fids)],
               "sample_ids": list(sids[si]), "feature_ids": list(fids), "x": xv, "y": yv,
               "xlabel": f"{x} ({x_layer})", "ylabel": f"{y} ({y_layer})", "xlog": True, "ylog": True,
               "x_floor": log_floor(xv_all), "y_floor": log_floor(yv_all), "color": col, "hover": hover}
    return Figure(spec, payload)


def log_floor(values) -> float | None:
    """Where to draw zeros on a log axis: one decade below the smallest positive value
    (rounded down to a power of ten). ``None`` when there is no zero to place."""
    v = np.asarray(values, dtype=float)
    pos = v[np.isfinite(v) & (v > 0)]
    if not (v == 0).any() or not len(pos):
        return None
    return float(10.0 ** (np.floor(np.log10(pos.min())) - 1))


# ================================================================ associations
def associations(data_or_results, *, key: str | None = None, min_effect_size: float = 0.0,
                 max_qvalue: float = 0.05, title: str | None = None, height: int = 440) -> Figure:
    """Volcano view of association results: effect size vs. −log10 q, with n and CIs on hover."""
    if isinstance(data_or_results, pd.DataFrame):
        df, data = data_or_results, None
    else:
        data = data_or_results
        key = key or next(iter(data.associations), None)
        if key is None:
            raise ValueError("no association results; run vm.stats.association first")
        df = data.associations[key]
    kw = {"key": key, "min_effect_size": min_effect_size, "max_qvalue": max_qvalue}
    q = df["qvalue"].clip(lower=1e-300)
    sig = (df["qvalue"] <= max_qvalue) & (df["r"].abs() >= min_effect_size)
    lab = np.where(sig, np.where(df["r"] > 0, "positive", "negative"), "not significant")
    col = {"type": "categorical", "name": "significance", "categories": ["negative", "not significant", "positive"],
           "colors": ["#0072B2", "#BDBDBD", "#D55E00"],
           "codes": pd.Categorical(lab, categories=["negative", "not significant", "positive"]).codes.astype(np.int32),
           "missing_color": "#EEEEEE"}
    hover = {"x feature": df["x_feature"].astype(str).tolist(), "y feature": df["y_feature"].astype(str).tolist(),
             "n": df["n"].astype(int).tolist(),
             "95% CI": [f"{a:.2f} to {b:.2f}" for a, b in zip(df["ci_low"], df["ci_high"])],
             "q": [f"{x:.2g}" for x in df["qvalue"]]}
    method = df["method"].iloc[0] if len(df) else "?"
    spec = {"view": "associations", "title": title or f"Associations ({method})", "height": height,
            "data": {"key": key}, "encoding": {"x": "r", "y": "-log10(q)", "color": "significance"},
            "call": {"function": "vm.pl.associations", "kwargs": kw},
            "provenance": provenance_rows(
                modalities=f"{df['x_modality'].iloc[0]} × {df['y_modality'].iloc[0]}" if len(df) else None,
                method=method, multiple_testing=df["adjust"].iloc[0] if len(df) else None, tests=f"{len(df):,}",
                significant=f"{int(sig.sum()):,} at q ≤ {max_qvalue}" + (f", |r| ≥ {min_effect_size}" if min_effect_size else ""),
                missing_data="pairwise-complete observations"),
            "notes": ["Associations are correlational; compositional effects, repeated measures and confounders are not modelled here."]}
    payload = {"entity": "feature", "ids": df["x_feature"].astype(str).tolist(), "x": df["r"].to_numpy(np.float32),
               "y": (-np.log10(q)).to_numpy(np.float32), "xlabel": f"Effect size ({method} r)", "ylabel": "−log10 q",
               "color": col, "hover": hover, "hline": float(-np.log10(max_qvalue))}
    return Figure(spec, payload)


# ================================================================ rarefaction
def rarefaction(data: MosaicData, *, modality: str | None = None, color: str | None = None, n_points: int = 25,
                title: str | None = None, height: int = 420) -> Figure:
    """Per-sample rarefaction curves (exact expected richness vs. subsampling depth)."""
    kw = clean_kwargs(locals())
    mod = data.modality(modality)
    R = tl.rarefaction(data, modality=mod.name, n_points=n_points)
    obs = data.obs_table()
    ids = list(pd.unique(R["sample_id"]))
    col = encode_color(obs[color].reindex(ids), color) if color else None
    series = []
    for k, (sid, d) in enumerate(R.groupby("sample_id", sort=False)):
        series.append({"name": sid, "x": d["depth"].to_numpy(np.float32), "y": d["richness"].to_numpy(np.float32),
                       "samples": [sid], "category": int(col["codes"][ids.index(sid)]) if col and col["type"] == "categorical" else -1})
    colors = ([col["colors"][s["category"]] if s["category"] >= 0 else col["missing_color"] for s in series]
              if col and col["type"] == "categorical" else ["#0072B2"] * len(series))
    spec = {"view": "lines", "title": title or f"Rarefaction ({mod.name})", "height": height,
            "data": {"modality": mod.name, "layer": "raw"},
            "encoding": {"x": "depth", "y": "expected richness", "color": color},
            "call": {"function": "vm.pl.rarefaction", "kwargs": kw},
            "provenance": provenance_rows(input_modality=mod.name,
                                          method="exact hypergeometric expectation of observed richness",
                                          samples=f"{len(series):,} with counts"),
            "notes": ["Curves that have not levelled off indicate undersampled viral diversity."]}
    payload = {"entity": "sample", "series": series, "colors": colors, "xlabel": "Reads subsampled",
               "ylabel": "Expected richness", "xlog": True, "ylog": False, "filterable": True,
               "legend": ({"name": color, "categories": col["categories"], "colors": col["colors"]}
                          if col and col["type"] == "categorical" else None)}
    return Figure(spec, payload)


# =============================================================== accumulation
def accumulation(data: MosaicData, *, modality: str | None = None, groupby: str | None = None,
                 permutations: int = 100, random_state: int = 0, title: str | None = None,
                 height: int = 420) -> Figure:
    """Viral discovery as sampling effort increases (mean and 95% band over random sample orders)."""
    kw = clean_kwargs(locals())
    mod = data.modality(modality)
    A = tl.accumulation(data, modality=mod.name, groupby=groupby, permutations=permutations,
                        random_state=random_state)
    obs = data.obs_table()
    cats = list(pd.unique(A["group"])) if len(A) else []
    series = []
    for name in cats:
        d = A[A["group"] == name]
        members = (list(obs.index[obs[groupby].astype(str) == name]) if groupby else list(obs.index))
        series.append({"name": name, "x": d["n_samples"].to_numpy(np.float32), "y": d["mean"].to_numpy(np.float32),
                       "lo": d["lo"].to_numpy(np.float32), "hi": d["hi"].to_numpy(np.float32),
                       "samples": members, "category": len(series)})
    colors = category_colors(cats)
    spec = {"view": "lines", "title": title or "Feature accumulation" + (f" by {groupby}" if groupby else ""),
            "height": height, "data": {"modality": mod.name},
            "encoding": {"x": "samples", "y": "distinct features", "groupby": groupby},
            "call": {"function": "vm.pl.accumulation", "kwargs": kw},
            "provenance": provenance_rows(input_modality=mod.name, permutations=permutations,
                                          random_state=random_state, band="2.5–97.5 percentile over permutations",
                                          detection="observed and > 0"),
            "notes": []}
    payload = {"entity": "sample", "series": series, "colors": colors, "xlabel": "Samples", "ylabel": "Distinct features",
               "xlog": False, "ylog": False, "filterable": False,
               "legend": {"name": groupby or "group", "categories": cats, "colors": colors} if len(cats) > 1 else None}
    return Figure(spec, payload)


# ====================================================================== upset
def upset(data: MosaicData, *, groupby: str, modality: str | None = None, min_prevalence: float = 0.0,
          min_samples: int = 1, max_intersections: int = 25, title: str | None = None, height: int = 440) -> Figure:
    """Shared and unique viral features across groups (UpSet plot, exclusive intersections)."""
    kw = clean_kwargs(locals())
    mod = data.modality(modality)
    M = tl.feature_sets(data, groupby=groupby, modality=mod.name, min_prevalence=min_prevalence,
                        min_samples=min_samples)
    I = tl.intersections(M)
    sets = list(M.columns)
    shown = I.head(max_intersections)
    spec = {"view": "upset", "title": title or f"Shared viral features by {groupby}", "height": height,
            "data": {"modality": mod.name}, "encoding": {"groupby": groupby},
            "call": {"function": "vm.pl.upset", "kwargs": kw},
            "provenance": provenance_rows(input_modality=mod.name,
                                          membership=f"detected in ≥ {min_samples} sample(s), prevalence ≥ {min_prevalence:g}",
                                          intersections=f"{len(shown)} of {len(I)} shown (exclusive)",
                                          features=f"{int(M.any(axis=1).sum()):,} detected in any group"),
            "notes": ["A feature absent from a group may be undetected rather than absent; prevalence uses observed assays only."]}
    payload = {"entity": "feature", "sets": sets, "set_sizes": [int(M[s].sum()) for s in sets],
               "colors": category_colors(sets),
               "intersections": [{"sets": [sets.index(x) for x in r.sets], "size": int(r.size), "features": r.features}
                                 for r in shown.itertuples()],
               "hidden": int(I["size"].iloc[len(shown):].sum()) if len(I) > len(shown) else 0}
    return Figure(spec, payload)


# ================================================================ beta matrix
def beta_matrix(data: MosaicData, *, distance: str | None = None, groupby: str | None = None, cluster: bool = True,
                annotations=None, cmap: str = "magma", title: str | None = None, height: int = 560) -> Figure:
    """Pairwise dissimilarity matrix (samples × samples), grouped and clustered."""
    kw = clean_kwargs(locals())
    if distance is None:
        distance = next(iter(data.distances), None) or tl.beta_diversity(data)
    D = data.distances[distance]
    ids = D.index
    obs = data.obs_table().reindex(ids)
    M = D.to_numpy()
    order = np.arange(len(ids))
    groups = []
    if groupby:
        g = obs[groupby].astype(str).where(obs[groupby].notna(), "NA").to_numpy()
        order = []
        for c in sorted(pd.unique(g)):
            idx = np.flatnonzero(g == c)
            if cluster and len(idx) > 2:
                idx = idx[_order_from_distance(M[np.ix_(idx, idx)])]
            groups.append({"name": c, "start": len(order), "end": len(order) + len(idx)})
            order.extend(idx.tolist())
        order = np.array(order, dtype=int)
    elif cluster and len(ids) > 2:
        order = _order_from_distance(M)
    M = M[np.ix_(order, order)]
    ids = ids[order]
    if annotations is None:
        annotations = [a for a in [groupby] if a]
    tracks = [encode_color(obs[a].reindex(ids), a) for a in annotations if a in obs.columns]
    meta = next((e for e in reversed(data.provenance.entries) if e["step"] == "tl.beta_diversity"
                 and e.get("key") == distance), None)
    spec = {"view": "heatmap", "title": title or f"Between-sample dissimilarity ({distance})", "height": height,
            "data": {"distance": distance}, "encoding": {"x": "sample_id", "y": "sample_id", "color": distance,
                                                         "groupby": groupby},
            "color_scale": cmap, "call": {"function": "vm.pl.beta_matrix", "kwargs": kw},
            "provenance": provenance_rows(distance=distance,
                                          metric=meta["params"].get("metric") if meta else None,
                                          layer=meta["params"].get("layer") if meta else None,
                                          samples=f"{len(ids):,}",
                                          missing_data=("pairwise-complete features" if meta and meta.get("pairwise_complete")
                                                        else None)),
            "notes": []}
    payload = {"rows": list(ids), "row_entity": "sample", "row_members": None, "cols": list(ids), "col_ids": list(ids),
               "values": M.astype(np.float32), "states": np.zeros(M.shape, dtype=np.uint8),
               "vmin": 0.0, "vmax": float(np.nanmax(M)) if M.size else 1.0, "cmap": cmap, "value_label": distance,
               "agg": None, "col_tracks": tracks, "row_tracks": tracks[:1], "groups": groups,
               "state_legend": state_legend()}
    return Figure(spec, payload)


def _order_from_distance(M: np.ndarray) -> np.ndarray:
    from scipy.cluster.hierarchy import leaves_list, linkage
    from scipy.spatial.distance import squareform

    d = squareform(np.nan_to_num((M + M.T) / 2), checks=False)
    return leaves_list(linkage(d, "average"))


# ============================================================ tiled heatmap
def tiled_heatmap(data: MosaicData, *, modality: str | None = None, layer: str | None = None,
                  groupby: str | None = None, transform: str | None = None, cmap: str = "viridis",
                  endpoint: str = "/api/tiles/main", tile: int = 256, title: str | None = None,
                  height: int = 560) -> Figure:
    """Whole-matrix heatmap streamed as Arrow tiles from a multiscale pyramid (WebGL).

    Needs a running server (``vm.serve(data)`` / ``viromosaic serve``); the browser only
    fetches tiles in view, so this scales to 10⁴ samples × 10⁵ features and beyond.
    """
    from ..tiles import TilePyramid

    kw = clean_kwargs(locals())
    pyr = TilePyramid(data, modality=modality, layer=layer, groupby=groupby, transform=transform, tile=tile)
    meta = pyr.meta()
    spec = {"view": "heatmap_tiles", "title": title or f"{pyr.mod.name}: all {meta['rows']:,} features × "
                                                        f"{meta['cols']:,} samples (tiled)",
            "height": height, "renderer": "webgl",
            "data": {"modality": pyr.mod.name, "layer": pyr.layer},
            "encoding": {"x": "sample_id", "y": "feature", "color": meta["value_label"], "groupby": groupby},
            "color_scale": cmap, "call": {"function": "vm.pl.tiled_heatmap", "kwargs": kw},
            "provenance": provenance_rows(input_modality=pyr.mod.name, layer=layer_description(data, pyr.mod.name, pyr.layer),
                                          display_transform=meta["value_label"],
                                          pyramid=f"{meta['zmax'] + 1} levels of {tile}×{tile} tiles",
                                          aggregation="sparse block summary (n, mean, max, prevalence, non-observed)",
                                          non_zero_cells=f"{meta['nnz']:,}"),
            "notes": ["Rows ordered by taxonomy then mean abundance; columns by group. Each display cell at a coarse "
                      "level summarises a square block; switch the block statistic to max or prevalence to find rare signals."]}
    payload = {"endpoint": endpoint, "meta": meta, "cmap": cmap, "_pyramid": pyr}
    return Figure(spec, payload)
