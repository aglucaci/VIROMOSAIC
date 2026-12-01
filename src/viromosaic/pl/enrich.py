"""Figures for virus set enrichment (:mod:`viromosaic.enrich`)."""
from __future__ import annotations

import numpy as np
import pandas as pd

from ._common import provenance_rows
from .figure import Figure

__all__ = ["gsea_plot", "enrichment_map", "set_scores", "score_matrix"]


def _thin(n: int, keep, limit: int = 1500) -> np.ndarray:
    """Indices to draw a long running curve: an even grid plus every index in ``keep``."""
    if n <= limit:
        return np.arange(n)
    return np.unique(np.concatenate([np.linspace(0, n - 1, limit).round().astype(int), np.asarray(keep, int)]))


def gsea_plot(result, set_name: str, *, title: str | None = None, height: int = 460) -> Figure:
    """The classic enrichment plot for one set: running enrichment score, the position of every
    member in the ranking (leading edge highlighted) and the ranked metric underneath."""
    if set_name not in result.sets:
        raise KeyError(f"no set {set_name!r}; sets: {list(result.sets)[:10]}")
    c = result.curve(set_name)
    row = result.table.set_index("set").loc[set_name] if set_name in set(result.table["set"]) else None
    N = len(c["running"])
    lead = set(c["leading_edge"])
    hits = c["hits"]
    idx = _thin(N, np.concatenate([hits, hits - 1, [int(np.argmax(np.abs(c["running"])))]]).clip(0, N - 1))
    P = result.params
    a, b = P["a"], ("rest" if P["b"] is None else P["b"])
    stats = {"NES": None if row is None else float(row["NES"]), "ES": c["es"],
             "pvalue": None if row is None else float(row["pvalue"]), "qvalue": None if row is None else float(row["qvalue"])}
    spec = {"view": "gsea", "title": title or f"{set_name}: {result.comparison}", "height": height,
            "data": {"modality": P["modality"]}, "encoding": {"x": "rank", "y": "running enrichment score"},
            "call": {"function": "vm.pl.gsea_plot", "kwargs": {"set_name": set_name}},
            "provenance": provenance_rows(comparison=result.comparison, design=P["design"], transform=P["transform"],
                                          metric=P["metric"], permutations=f"{P['n_perm']:,}",
                                          features_ranked=f"{P['features_ranked']:,} of {P['features_total']:,}",
                                          set_size=f"{len(result.sets[set_name])} ({len(hits)} ranked)"),
            "notes": [f"Left = higher in {a}, right = higher in {b}. Ticks mark the set's members; the leading edge "
                      "(darker) are the members before the peak (after the trough for a negative score).",
                      *P.get("notes", [])]}
    payload = {"entity": "feature", "n": N, "x": idx.astype(np.int32), "running": c["running"][idx].astype(np.float32),
               "metric": c["ranked_metric"][idx].astype(np.float32), "hits": hits.astype(np.int32),
               "hit_ids": [str(c["ranked_ids"][h]) for h in hits],
               "hit_lead": np.array([c["ranked_ids"][h] in lead for h in hits], np.int32),
               "metric_label": result.metric.name, "a": str(a), "b": str(b), "stats": stats,
               "set": set_name, "members": [str(m) for m in result.sets[set_name]]}
    return Figure(spec, payload)


def enrichment_map(results, *, value: str = "NES", q: str | None = None, max_q: float = 0.25,
                   sets=None, title: str | None = None, height: int | None = None) -> Figure:
    """Sets × comparisons at a glance: colour = NES (red = higher in the first group), dot size =
    −log10 q, outlined when q < 0.05. ``results``: an :class:`EnrichmentResult`, a list of them,
    or the table from :func:`viromosaic.enrich.gsea_contrasts`. Sets with q > ``max_q`` in
    every comparison are dropped."""
    from ..enrich import EnrichmentResult

    if isinstance(results, EnrichmentResult):
        results = [results]
    if isinstance(results, pd.DataFrame):
        tab = results.copy()
        members = {}
    else:
        parts, members = [], {}
        for r in results:
            t = r.table.copy()
            t.insert(0, "comparison", r.comparison)
            parts.append(t)
            members.update(r.sets)
        tab = pd.concat(parts, ignore_index=True)
    qcol = q or ("qvalue_all" if "qvalue_all" in tab.columns else "qvalue")
    if sets is not None:
        tab = tab[tab["set"].isin(list(sets))]
    keep = tab.groupby("set")[qcol].min()
    keep = keep[keep <= max_q].index
    tab = tab[tab["set"].isin(keep)]
    comps = list(dict.fromkeys(tab["comparison"]))
    rows = (tab.assign(a=tab[value].abs()).groupby("set")["a"].max().sort_values(ascending=False).index.tolist())
    V = tab.pivot_table(index="set", columns="comparison", values=value, aggfunc="first").reindex(index=rows, columns=comps)
    Q = tab.pivot_table(index="set", columns="comparison", values=qcol, aggfunc="first").reindex(index=rows, columns=comps)
    vmax = float(np.nanmax(np.abs(V.to_numpy()))) if V.size and np.isfinite(V.to_numpy()).any() else 1.0
    spec = {"view": "dotmatrix", "title": title or "Virus set enrichment", "height": height or max(220, 60 + 26 * len(rows)),
            "data": {}, "encoding": {"color": value, "size": f"-log10 {qcol}"},
            "call": {"function": "vm.pl.enrichment_map", "kwargs": {"value": value, "max_q": max_q}},
            "provenance": provenance_rows(comparisons=f"{len(comps)}", sets=f"{len(rows)} with {qcol} ≤ {max_q:g} somewhere",
                                          multiple_testing=f"Benjamini-Hochberg ({qcol})"),
            "notes": ["Red = set higher in the first group of the comparison, blue = in the second. Larger dots = "
                      "smaller q; outlined = q < 0.05. Click a row to select the set's viruses in linked views."]}
    payload = {"entity": "feature", "rows": rows, "cols": comps, "values": V.to_numpy(np.float32).ravel(),
               "size": (-np.log10(Q.to_numpy(float).clip(1e-6, 1))).astype(np.float32).ravel(),
               "outline": (Q.to_numpy(float) < 0.05).astype(np.int32).ravel(), "vmin": -vmax, "vmax": vmax,
               "cmap": "rdbu", "value_label": value, "size_label": f"−log10 {qcol}",
               "row_members": [list(map(str, members.get(r, []))) for r in rows], "col_entity": None}
    return Figure(spec, payload)


def score_matrix(scores, *, samples=None, sets=None, value: str = "z", title: str | None = None,
                 height: int | None = None) -> Figure:
    """Person-to-person: sets × samples. Colour = per-sample z (red = set ranked higher than a
    random set of the same size in that sample), dot size = |z|. ``samples`` picks and orders
    the people to compare (default: all, up to 60)."""
    S = scores.z if value == "z" else scores.scores
    cols = list(samples) if samples is not None else list(S.index[:60])
    rows = list(sets) if sets is not None else list(S.columns)
    M = S.reindex(index=cols, columns=rows).T
    lim = float(np.nanmax(np.abs(M.to_numpy()))) if np.isfinite(M.to_numpy()).any() else 1.0
    spec = {"view": "dotmatrix", "title": title or "Set scores per sample", "height": height or max(220, 90 + 26 * len(rows)),
            "data": {}, "encoding": {"color": value, "size": f"|{value}|"},
            "call": {"function": "vm.pl.score_matrix", "kwargs": {"value": value}},
            "provenance": provenance_rows(method=scores.method, samples=f"{len(cols)}", sets=f"{len(rows)}",
                                          null="random sets of the same size within each sample" if value == "z" else None),
            "notes": ["Each column is one sample. Grey = too few observed members to score. Click a column to select "
                      "that sample in linked views."]}
    payload = {"entity": "sample", "rows": rows, "cols": cols, "values": M.to_numpy(np.float32).ravel(),
               "size": np.abs(M.to_numpy(np.float32)).ravel(), "outline": (np.abs(M.to_numpy(float)) > 1.96).astype(np.int32).ravel(),
               "vmin": -lim, "vmax": lim, "cmap": "rdbu", "value_label": value, "size_label": f"|{value}|",
               "row_members": None, "col_entity": "sample"}
    return Figure(spec, payload)


def set_scores(data, scores, set_name: str, *, groupby: str | None = None, title: str | None = None,
               height: int = 400) -> Figure:
    """One set's per-sample scores by group (box + points), with the group test. Scores are
    read from the ``set_score:<set>`` sample column written by ``score_samples``."""
    from .views import diversity

    col = f"set_score:{set_name}"
    if col not in data.samples.columns:
        data.samples[col] = scores.scores[set_name].reindex(data.samples.index)
    fig = diversity(data, metric=col, groupby=groupby, height=height,
                    title=title or f"{set_name} score ({scores.method})" + (f" by {groupby}" if groupby else ""))
    fig.spec["call"] = {"function": "vm.pl.set_scores", "kwargs": {"set_name": set_name, "groupby": groupby}}
    return fig


# ------------------------------------------------------------------- static renderers
def _static_gsea(f, fig):
    p = fig.payload
    gs = f.add_gridspec(3, 1, height_ratios=[3, 0.6, 1.4], hspace=0.05)
    a1, a2, a3 = (f.add_subplot(gs[i]) for i in range(3))
    x, run = np.asarray(p["x"]), np.asarray(p["running"])
    a1.plot(x, run, color="#1a7f37", lw=1.6)
    a1.axhline(0, color="#999", lw=0.6)
    a1.set_ylabel("running ES", fontsize=8)
    s = p["stats"]
    txt = f"NES {s['NES']:.2f}   q {s['qvalue']:.3g}" if s.get("NES") is not None else f"ES {s['ES']:.2f}"
    a1.text(0.99, 0.95, txt, transform=a1.transAxes, ha="right", va="top", fontsize=8)
    hits, lead = np.asarray(p["hits"]), np.asarray(p["hit_lead"]).astype(bool)
    a2.vlines(hits[~lead], 0, 1, color="#9aa0a6", lw=0.6)
    a2.vlines(hits[lead], 0, 1, color="#1f2328", lw=0.8)
    a2.set_yticks([])
    m = np.asarray(p["metric"])
    a3.fill_between(x, m, color="#9aa0a6", step="mid", lw=0)
    a3.set_ylabel(p["metric_label"].split(" (")[0], fontsize=8)
    a3.set_xlabel(f"rank (left: higher in {p['a']}, right: higher in {p['b']})", fontsize=8)
    for ax in (a1, a2, a3):
        ax.set_xlim(0, p["n"] - 1)
        ax.tick_params(labelsize=7)
    a1.set_xticks([]); a2.set_xticks([])


def _static_dotmatrix(f, fig):
    from matplotlib.colors import Normalize

    from ._static import _cmap

    p = fig.payload
    R, C = len(p["rows"]), len(p["cols"])
    ax = f.add_subplot(111)
    V = np.asarray(p["values"], float).reshape(R, C)
    S = np.asarray(p["size"], float).reshape(R, C)
    O = np.asarray(p["outline"]).reshape(R, C).astype(bool)
    smax = np.nanmax(S) if np.isfinite(S).any() and np.nanmax(S) > 0 else 1.0
    yy, xx = np.mgrid[0:R, 0:C]
    ok = np.isfinite(V)
    norm = Normalize(p["vmin"], p["vmax"])
    sc = ax.scatter(xx[ok], yy[ok], c=V[ok], cmap=_cmap(p["cmap"]), norm=norm, s=20 + 260 * np.nan_to_num(S[ok]) / smax,
                    edgecolors=np.where(O[ok], "#1f2328", "none"), linewidths=0.9)
    ax.scatter(xx[~ok], yy[~ok], s=8, color="#d0d0d0")
    ax.set_xticks(range(C)); ax.set_xticklabels(p["cols"], rotation=40, ha="right", fontsize=7)
    ax.set_yticks(range(R)); ax.set_yticklabels(p["rows"], fontsize=7)
    ax.set_xlim(-0.6, C - 0.4); ax.set_ylim(R - 0.5, -0.5)
    ax.grid(color="#eee", lw=0.5); ax.set_axisbelow(True)
    cb = f.colorbar(sc, ax=ax, shrink=0.7, pad=0.02)
    cb.set_label(p["value_label"], fontsize=7); cb.ax.tick_params(labelsize=6)


STATIC_RENDERERS = {"gsea": _static_gsea, "dotmatrix": _static_dotmatrix}
