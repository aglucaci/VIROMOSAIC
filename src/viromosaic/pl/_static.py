"""Static (matplotlib) renderer for publication export. Uses the same payloads as the
interactive renderer, so static and interactive figures show identical data."""
from __future__ import annotations

import numpy as np

STATE_COLORS = {1: "#E0E0E0", 2: "#F6E8C3", 3: "#FFFFFF", 4: "#C7C7C7"}


def _mpl():
    import matplotlib

    if matplotlib.get_backend().lower() not in ("agg", "module://matplotlib_inline.backend_inline"):
        try:
            matplotlib.use("Agg", force=False)
        except Exception:
            pass
    import matplotlib.pyplot as plt

    plt.rcParams.update({"font.size": 8, "axes.spines.top": False, "axes.spines.right": False,
                         "svg.fonttype": "none", "pdf.fonttype": 42})
    return plt


def _cmap(name):
    import matplotlib

    return matplotlib.colormaps["RdBu_r" if name == "rdbu" else name]


def _colors(col, n):
    if col is None:
        return np.array(["#0072B2"] * n, dtype=object), []
    if col["type"] == "categorical":
        pal = np.array(list(col["colors"]) + [col["missing_color"]], dtype=object)
        codes = np.asarray(col["codes"])
        return pal[np.where(codes >= 0, codes, len(col["colors"]))], list(zip(col["categories"], col["colors"]))
    cm = _cmap(col["cmap"])
    v = np.asarray(col["values"], dtype=float)
    lo, hi = col["min"], col["max"]
    t = (v - lo) / (hi - lo if hi > lo else 1)
    rgba = cm(np.clip(np.nan_to_num(t), 0, 1))
    rgba[~np.isfinite(v)] = (0.93, 0.93, 0.93, 1)
    return rgba, None


def render(fig, width: float | None = None, height: float | None = None, agg_stat: str = "mean"):
    plt = _mpl()
    view = fig.view
    p = fig.payload
    w = width or (7.0 if view == "heatmap" else 5.5)
    h = height or (fig.spec.get("height", 450) / 100)
    f = plt.figure(figsize=(w, h), constrained_layout=True)
    if view == "heatmap":
        _heatmap(f, p, agg_stat)
    elif view in ("embedding", "prevalence", "modality_comparison", "associations"):
        _scatter(f.add_subplot(111), p)
    elif view == "composition":
        _composition(f.add_subplot(111), p)
    elif view == "diversity":
        _diversity(f.add_subplot(111), p)
    elif view == "rank_abundance":
        _rank(f.add_subplot(111), p)
    elif view == "lines":
        _lines(f.add_subplot(111), p)
    elif view == "upset":
        _upset(f, p)
    else:
        from ..plugins import get_static_renderer

        r = get_static_renderer(view)
        if r is None:
            raise NotImplementedError(f"no static renderer for view {view!r}")
        r(f, fig)
    f.suptitle(fig.title, fontsize=10, x=0.01, ha="left")
    return f


def _heatmap(f, p, agg_stat):
    from matplotlib.colors import ListedColormap

    vals = np.asarray(p["values"], dtype=float)
    if p.get("agg") and agg_stat != "mean":
        vals = np.asarray(p["agg"][agg_stat], dtype=float)
    states = np.asarray(p["states"])
    n_tracks = len(p["col_tracks"])
    n_rt = len(p["row_tracks"])
    gs = f.add_gridspec(n_tracks + 1, 2 + n_rt, height_ratios=[0.25] * n_tracks + [8],
                        width_ratios=[0.25] * n_rt + [12, 0.3])
    ax = f.add_subplot(gs[n_tracks, n_rt])
    cm = _cmap(p["cmap"])
    masked = np.ma.masked_where(states != 0, vals)
    # non-observed state underlay
    if (states != 0).any():
        st_img = np.where(states == 0, 0, states)
        cols = ["#FFFFFF"] + [STATE_COLORS.get(i, "#DDDDDD") for i in range(1, 5)]
        ax.imshow(st_img, aspect="auto", interpolation="nearest", cmap=ListedColormap(cols), vmin=0, vmax=4,
                  rasterized=True)
    vmin, vmax = (p["vmin"], p["vmax"]) if agg_stat == "mean" else (np.nanmin(vals), np.nanmax(vals))
    im = ax.imshow(masked, aspect="auto", interpolation="nearest", cmap=cm, vmin=vmin, vmax=vmax, rasterized=True)
    R, C = vals.shape
    ax.set_yticks(range(R) if R <= 60 else [])
    if R <= 60:
        ax.set_yticklabels(p["rows"], fontsize=6)
    ax.set_xticks(range(C) if C <= 60 else [])
    if C <= 60:
        ax.set_xticklabels(p["cols"], rotation=90, fontsize=5)
    ax.set_xlabel(f"Samples (n = {len(p['col_ids']):,})")
    ax.set_ylabel(p["row_entity"].capitalize() + "s")
    for g in p["groups"][1:]:
        ax.axvline(g["start"] - 0.5, color="white", lw=1.2)
    cax = f.add_subplot(gs[n_tracks, n_rt + 1])
    f.colorbar(im, cax=cax, label=p["value_label"] if agg_stat == "mean" else f"block {agg_stat}")
    for i, t in enumerate(p["col_tracks"]):
        tax = f.add_subplot(gs[i, n_rt], sharex=ax)
        c, _ = _colors(t, C)
        img = np.array([[_to_rgb(x) for x in c]])
        tax.imshow(img, aspect="auto", interpolation="nearest")
        tax.set_yticks([0])
        tax.set_yticklabels([t["name"]], fontsize=6)
        tax.tick_params(axis="x", bottom=False, labelbottom=False)
        for s in tax.spines.values():
            s.set_visible(False)
    for i, t in enumerate(p["row_tracks"]):
        rax = f.add_subplot(gs[n_tracks, i], sharey=ax)
        c, _ = _colors(t, R)
        img = np.array([[_to_rgb(x)] for x in c])
        rax.imshow(img, aspect="auto", interpolation="nearest")
        rax.set_xticks([0])
        rax.set_xticklabels([t["name"]], fontsize=6, rotation=90)
        rax.tick_params(axis="y", left=False, labelleft=False)
        ax.tick_params(axis="y", left=R <= 60)


def _to_rgb(c):
    from matplotlib.colors import to_rgba

    return to_rgba(c)


def _scatter(ax, p):
    x, y = np.asarray(p["x"], float), np.asarray(p["y"], float)
    c, legend = _colors(p.get("color"), len(x))
    s = p.get("size") or (14 if len(x) < 2000 else max(3.0, 30000 / len(x)))
    ok = np.isfinite(x) & np.isfinite(y)
    if p.get("xlog"):
        ok &= x > 0
    if p.get("ylog"):
        ok &= y > 0
    ax.scatter(x[ok], y[ok], c=list(c[ok]) if isinstance(c, np.ndarray) and c.dtype == object else c[ok],
               s=s, linewidths=0, alpha=0.85, rasterized=len(x) > 5000)
    if p.get("xlog"):
        ax.set_xscale("log")
    if p.get("ylog"):
        ax.set_yscale("log")
    if p.get("hline") is not None:
        ax.axhline(p["hline"], color="#888", lw=0.8, ls="--")
    if p.get("equal_aspect"):
        ax.set_aspect("equal", adjustable="datalim")
    ax.set_xlabel(p["xlabel"])
    ax.set_ylabel(p["ylabel"])
    col = p.get("color")
    if legend:
        from matplotlib.lines import Line2D

        hs = [Line2D([], [], marker="o", ls="", color=cc, label=str(n)) for n, cc in legend[:20]]
        ax.legend(handles=hs, title=col["name"], fontsize=6, title_fontsize=7, frameon=False,
                  loc="center left", bbox_to_anchor=(1.0, 0.5))
    elif col and col["type"] == "continuous":
        import matplotlib.pyplot as plt
        from matplotlib.cm import ScalarMappable
        from matplotlib.colors import Normalize

        sm = ScalarMappable(Normalize(col["min"], col["max"]), _cmap(col["cmap"]))
        plt.colorbar(sm, ax=ax, label=col["name"], shrink=0.7)


def _composition(ax, p):
    M = np.asarray(p["matrix"], float)
    labels = p["samples"]
    if p["mode"] == "group":
        g = np.asarray(p["groups"])
        cats = sorted(set(g))
        M = np.vstack([np.nanmean(M[g == c], axis=0) for c in cats])
        labels = [f"{c} (n={int((g == c).sum())})" for c in cats]
    M = np.nan_to_num(M)
    bottom = np.zeros(M.shape[0])
    xs = np.arange(M.shape[0])
    width = 0.8 if M.shape[0] < 80 else 1.0
    for j, (t, c) in enumerate(zip(p["taxa"], p["colors"])):
        ax.bar(xs, M[:, j], bottom=bottom, color=c, width=width, label=t, linewidth=0)
        bottom += M[:, j]
    ax.set_xticks(xs if len(xs) <= 60 else [])
    if len(xs) <= 60:
        ax.set_xticklabels(labels, rotation=90 if len(xs) > 8 else 0, fontsize=6)
    ax.set_ylabel("Relative abundance" if p["relative"] else "Abundance")
    ax.set_xlim(-0.6, len(xs) - 0.4)
    ax.legend(fontsize=6, frameon=False, loc="center left", bbox_to_anchor=(1.0, 0.5), reverse=True)


def _diversity(ax, p):
    v = np.asarray(p["values"], float)
    g = np.asarray(p["groups"])
    cats = p["categories"]
    data = [v[g == c] for c in cats]
    if p.get("kind") == "violin":
        parts = ax.violinplot(data, showextrema=False)
        for b, c in zip(parts["bodies"], p["colors"]):
            b.set_facecolor(c)
            b.set_alpha(0.35)
    ax.boxplot(data, widths=0.5, showfliers=False, medianprops={"color": "black"})
    rng = np.random.default_rng(0)
    for i, (d, c) in enumerate(zip(data, p["colors"]), 1):
        ax.scatter(i + rng.uniform(-0.15, 0.15, len(d)), d, s=8, color=c, alpha=0.8, linewidths=0, zorder=3)
    ax.set_xticks(range(1, len(cats) + 1))
    ax.set_xticklabels(cats)
    ax.set_ylabel(p["ylabel"])
    t = p.get("test")
    if t:
        ax.set_title(f"{t['test']} p = {t['pvalue']:.3g}", fontsize=7, loc="right")


def _rank(ax, p):
    for s, c in zip(p["series"], p["colors"]):
        y = np.asarray(s["y"], float)
        ax.plot(np.arange(1, len(y) + 1), y, color=c, label=s["name"], lw=1.2)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel(p["xlabel"])
    ax.set_ylabel(p["ylabel"])
    if len(p["series"]) > 1:
        ax.legend(frameon=False, fontsize=7)


def _lines(ax, p):
    many = len(p["series"]) > 30
    for s, c in zip(p["series"], p["colors"]):
        x, y = np.asarray(s["x"], float), np.asarray(s["y"], float)
        if s.get("lo") is not None:
            ax.fill_between(x, np.asarray(s["lo"], float), np.asarray(s["hi"], float), color=c, alpha=0.15, lw=0)
        ax.plot(x, y, color=c, lw=0.7 if many else 1.4, alpha=0.6 if many else 1.0, label=None if many else s["name"])
    if p.get("xlog"):
        ax.set_xscale("log")
    if p.get("ylog"):
        ax.set_yscale("log")
    ax.set_xlabel(p["xlabel"])
    ax.set_ylabel(p["ylabel"])
    lg = p.get("legend")
    if lg:
        from matplotlib.lines import Line2D

        hs = [Line2D([], [], color=c, lw=2, label=str(n)) for n, c in zip(lg["categories"], lg["colors"])]
        ax.legend(handles=hs, title=lg["name"], frameon=False, fontsize=7)
    elif not many and len(p["series"]) > 1:
        ax.legend(frameon=False, fontsize=7)


def _upset(f, p):
    sets, inter = p["sets"], p["intersections"]
    k, n = len(sets), len(inter)
    gs = f.add_gridspec(2, 2, height_ratios=[3, max(1, 0.35 * k)], width_ratios=[1, 4], hspace=0.05, wspace=0.05)
    ax_bar = f.add_subplot(gs[0, 1])
    ax_mat = f.add_subplot(gs[1, 1], sharex=ax_bar)
    ax_set = f.add_subplot(gs[1, 0], sharey=ax_mat)
    xs = np.arange(n)
    ax_bar.bar(xs, [i["size"] for i in inter], color="#333333", width=0.6)
    for x, i in zip(xs, inter):
        ax_bar.text(x, i["size"], str(i["size"]), ha="center", va="bottom", fontsize=6)
    ax_bar.set_ylabel("Intersection size")
    ax_bar.tick_params(axis="x", bottom=False, labelbottom=False)
    for x, i in zip(xs, inter):
        ax_mat.scatter([x] * k, range(k), s=28, color="#DDDDDD", zorder=1)
        ys = sorted(i["sets"])
        ax_mat.scatter([x] * len(ys), ys, s=28, color="#333333", zorder=2)
        if len(ys) > 1:
            ax_mat.plot([x, x], [ys[0], ys[-1]], color="#333333", lw=1.5, zorder=2)
    ax_mat.set_yticks(range(k))
    ax_mat.set_xticks([])
    ax_mat.tick_params(axis="y", left=False, labelleft=False)
    ax_mat.invert_yaxis()
    for sp in ax_mat.spines.values():
        sp.set_visible(False)
    ax_set.barh(range(k), p["set_sizes"], color=p["colors"])
    ax_set.invert_xaxis()
    ax_set.set_yticks(range(k))
    ax_set.set_yticklabels(sets)
    ax_set.yaxis.tick_right()
    ax_set.set_xlabel("Set size")
