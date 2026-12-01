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
    w = width or (7.0 if view == "heatmap" else 10.0 if view == "scene3d" else 5.5)
    h = height or (fig.spec.get("height", 450) / 100)
    f = plt.figure(figsize=(w, h), constrained_layout=view != "scene3d")   # 3D axes collapse under it
    if view == "heatmap":
        _heatmap(f, p, agg_stat)
    elif view in ("embedding", "prevalence", "modality_comparison", "associations"):
        _scatter(f.add_subplot(111), p)
    elif view == "scene3d":
        _scene3d(f, p)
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
    elif view == "tree":
        _tree(f.add_subplot(111), p)
    elif view == "trajectories":
        _traj(f.add_subplot(111), p)
    elif view == "geomap":
        _geo(f.add_subplot(111), p)
    elif view == "anatomy":
        _anatomy(f.add_subplot(111), p)
    elif view == "genome":
        _genome(f, p)
    elif view == "msa":
        _msa(f, p)
    else:
        from ..plugins import get_static_renderer
        from .enrich import STATIC_RENDERERS

        r = STATIC_RENDERERS.get(view) or get_static_renderer(view)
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
    if p.get("categorical"):
        cats, cols = p["categorical"]["categories"], p["categorical"]["colors"]
        im = ax.imshow(vals, aspect="auto", interpolation="nearest", cmap=ListedColormap(cols),
                       vmin=-0.5, vmax=len(cats) - 0.5, rasterized=True)
    else:
        im = ax.imshow(masked, aspect="auto", interpolation="nearest", cmap=cm, vmin=vmin, vmax=vmax, rasterized=True)
    R, C = vals.shape
    ax.set_yticks(range(R) if R <= 60 else [])
    if R <= 60:
        ax.set_yticklabels(p["rows"], fontsize=6)
    ax.set_xticks(range(C) if C <= 60 else [])
    if C <= 60:
        ax.set_xticklabels(p["cols"], rotation=90, fontsize=5)
    ax.set_xlabel(f"Samples (n = {len(p['col_ids']):,})" if p.get("col_ids") else "")
    ax.set_ylabel(p["row_entity"].capitalize() + "s")
    for g in p["groups"][1:]:
        ax.axvline(g["start"] - 0.5, color="white", lw=1.2)
    cax = f.add_subplot(gs[n_tracks, n_rt + 1])
    if p.get("categorical"):
        cats = p["categorical"]["categories"]
        cb = f.colorbar(im, cax=cax, ticks=range(len(cats)))
        cb.ax.set_yticklabels(cats, fontsize=6)
    else:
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
    x, y = np.array(p["x"], float), np.array(p["y"], float)      # copies: zeros are moved below
    c, legend = _colors(p.get("color"), len(x))
    s = p.get("size") or (14 if len(x) < 2000 else max(3.0, 30000 / len(x)))
    floors = {}
    for k, v in (("x", x), ("y", y)):
        fl = p.get(f"{k}_floor")
        if p.get(f"{k}log") and fl:              # zeros go on a 'not detected' line
            v[v == 0] = fl
            floors[k] = fl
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
    if "x" in floors:
        ax.axvline(floors["x"], color="#999", lw=0.7, ls=":", zorder=0)
        ax.annotate("not detected", (floors["x"], 1), xycoords=("data", "axes fraction"), xytext=(3, -3),
                    textcoords="offset points", rotation=-90, va="top", ha="left", fontsize=6, color="#777")
    if "y" in floors:
        ax.axhline(floors["y"], color="#999", lw=0.7, ls=":", zorder=0)
        ax.annotate("not detected", (1, floors["y"]), xycoords=("axes fraction", "data"), xytext=(-3, 2),
                    textcoords="offset points", ha="right", va="bottom", fontsize=6, color="#777")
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


def _tree(ax, p, layout=None):
    from matplotlib.collections import LineCollection

    layout = layout or p.get("layout", "rectangular")
    L = p["layouts"][layout]
    x, y = np.asarray(L["x"], float), np.asarray(L["y"], float)
    parent = np.asarray(p["parent"])
    depth, theta = np.asarray(p["depth"], float), np.asarray(p["theta"], float)
    segs = []
    kids = {}
    for v, u in enumerate(parent):
        if u < 0:
            continue
        kids.setdefault(u, []).append(v)
        if layout == "rectangular":
            segs.append([(x[u], y[v]), (x[v], y[v])])
        elif layout == "circular":
            segs.append([(depth[u] * np.cos(theta[v]), depth[u] * np.sin(theta[v])), (x[v], y[v])])
        else:
            segs.append([(x[u], y[u]), (x[v], y[v])])
    for u, ch in kids.items():
        if layout == "rectangular":
            ys = [y[c] for c in ch]
            segs.append([(x[u], min(ys)), (x[u], max(ys))])
        elif layout == "circular" and depth[u] > 0:
            th = np.linspace(min(theta[c] for c in ch), max(theta[c] for c in ch), 24)
            segs.extend([[(depth[u] * np.cos(a), depth[u] * np.sin(a)), (depth[u] * np.cos(b), depth[u] * np.sin(b))]
                         for a, b in zip(th[:-1], th[1:])])
    ax.add_collection(LineCollection(segs, colors="#333333", linewidths=0.6))
    tips = np.asarray(p["is_tip"]).astype(bool)
    xmax = x.max() if layout == "rectangular" else None
    for k, t in enumerate(p["tracks"]):
        c, _ = _colors(t, len(x))
        if layout == "rectangular":
            off = xmax * (1.03 + 0.04 * k)
            ax.scatter(np.full(tips.sum(), off), y[tips], c=list(c[tips]) if c.dtype == object else c[tips], marker="s",
                       s=6, linewidths=0)
        elif layout == "circular":
            r = depth.max() * (1.04 + 0.05 * k)
            ax.scatter(r * np.cos(theta[tips]), r * np.sin(theta[tips]), c=list(c[tips]) if c.dtype == object else c[tips],
                       marker="s", s=5, linewidths=0)
    ax.autoscale()
    if layout != "rectangular":
        ax.set_aspect("equal")
    else:
        ax.invert_yaxis()
    ax.axis("off")


def _traj(ax, p):
    V = len(p["visits"])
    xs = np.arange(V)
    many = len(p["series"]) > 60
    for s in p["series"]:
        col = p["colors"][s["category"]] if s["category"] >= 0 else "#0072B2"
        y = np.asarray(s["y"], float)
        ax.plot(xs, y, color=col, lw=0.8, alpha=0.35 if many else 0.7)
        st = np.asarray(s["state"])
        ax.scatter(xs[st == 0], y[st == 0], color=col, s=6, zorder=3)
        ax.scatter(xs[st == 255], np.zeros((st == 255).sum()), facecolors="none", edgecolors="#9aa0a6", s=14, zorder=3)
    for s in p.get("summary") or []:
        ax.fill_between(xs, np.asarray(s["q1"], float), np.asarray(s["q3"], float), color=s["color"], alpha=0.15, lw=0)
        ax.plot(xs, np.asarray(s["median"], float), color=s["color"], lw=2.4, label=s["name"])
    ax.set_xticks(xs)
    ax.set_xticklabels(p["visits"])
    ax.set_xlabel(p["xlabel"])
    ax.set_ylabel(p["ylabel"])
    if p.get("summary"):
        ax.legend(frameon=False, fontsize=7)


def _geo(ax, p):
    for a in p.get("paths") or []:
        a = np.asarray(a, float).reshape(-1, 2)
        ax.plot(a[:, 0], a[:, 1], color="#9aa0a6", lw=0.6)
    n = np.asarray(p["n"], float)
    c, _ = _colors(p.get("color"), len(n))
    ax.scatter(p["lon"], p["lat"], s=30 + 400 * n / max(n.max(), 1), c=list(c) if c.dtype == object else c,
               alpha=0.85, edgecolors="white", linewidths=0.8)
    for lon, lat, lab in zip(p["lon"], p["lat"], p["locations"]):
        ax.annotate(lab, (lon, lat), fontsize=6, xytext=(4, 4), textcoords="offset points")
    ax.set_xlabel("Longitude")
    ax.set_ylabel("Latitude")
    ax.set_aspect("equal", adjustable="datalim")


def _anatomy(ax, p):
    # matplotlib cannot draw the SVG itself; show the per-region values it encodes
    regs = p["regions"]
    vals = [r.get("value", r["n"]) or 0 for r in regs]
    c, _ = _colors(p.get("color"), len(regs))
    ax.barh([r["region"] for r in regs], vals, color=list(c) if c.dtype == object else c)
    ax.set_xlabel(p["color"]["name"] if p.get("color") else "samples")
    ax.set_title("Static export shows region values; the interactive view draws the SVG", fontsize=7, loc="left")


def _genome(f, p):
    from matplotlib.patches import FancyArrow

    keys = ["genes"] + [k for k in ("gc", "coverage", "variants", "selection") if p.get(k)]
    axs = f.subplots(len(keys), 1, sharex=True, gridspec_kw={"height_ratios": [1.2] + [1] * (len(keys) - 1)})
    axs = np.atleast_1d(axs)
    L = p["length"]
    for ax, k in zip(axs, keys):
        ax.set_xlim(0, L)
        if k == "genes":
            for g in p["genes"]:
                y = 0.25 if g["strand"] == "-" else 0.75
                dx = (g["end"] - g["start"]) * (-1 if g["strand"] == "-" else 1)
                x0 = g["end"] if g["strand"] == "-" else g["start"]
                ax.add_patch(FancyArrow(x0, y, dx, 0, width=0.32, head_width=0.42, head_length=min(abs(dx) * 0.3, L * 0.01),
                                        length_includes_head=True, color=g["color"], lw=0))
            ax.set_ylim(0, 1)
            ax.set_yticks([])
            ax.set_ylabel("Genes", rotation=0, ha="right", va="center")
        elif k == "gc":
            ax.plot(p["gc"]["starts"], p["gc"]["gc"], color="#009E73", lw=0.8)
            ax.axhline(p["gc"]["mean"], color="#9aa0a6", lw=0.6, ls="--")
            ax.set_ylabel("GC")
        elif k == "coverage":
            cv = p["coverage"]
            M = np.asarray(cv["values"], float)
            x = np.arange(M.shape[1]) * cv["window"] + cv["window"] / 2
            for row in M:
                ax.plot(x, row, color="#0072B2", lw=0.5, alpha=max(0.1, 1 / np.sqrt(len(M))))
            with np.errstate(all="ignore"):
                import warnings

                with warnings.catch_warnings():
                    warnings.simplefilter("ignore", RuntimeWarning)
                    ax.plot(x, np.nanmedian(M, axis=0), color="black", lw=1)
            ax.set_yscale("log")
            ax.set_ylabel("Depth")
        elif k == "variants":
            v = p["variants"]
            af = np.nan_to_num(np.asarray(v["af"], float), nan=0.5)
            ax.vlines(v["pos"], 0, af, color="#9aa0a6", lw=0.5)
            ax.scatter(v["pos"], af, s=6, color="#0072B2")
            ax.set_ylim(0, 1.05)
            ax.set_ylabel("AF")
        elif k == "selection":
            s = p["selection"]
            cols = ["#D55E00" if c == "positive" else "#0072B2" if c == "negative" else "#BDBDBD" for c in (s["cls"] or [None] * len(s["pos"]))]
            ax.bar(s["pos"], s["score"], width=max(3, L / 400), color=cols)
            ax.set_ylabel(s["score_label"])
    axs[-1].set_xlabel("Position (bp)")


def _msa(f, p):
    from matplotlib.colors import ListedColormap

    R = len(p["names"])
    C = len(p["seqs"]) // R if np.ndim(p["seqs"]) == 1 else np.asarray(p["seqs"]).shape[1]
    A = np.asarray(p["seqs"]).reshape(R, C)
    chars = sorted(set(np.unique(A).tolist()))
    pal = {ord("A"): "#64BB5D", ord("C"): "#4B8BBE", ord("G"): "#F0A830", ord("T"): "#E0525B", ord("-"): "#FFFFFF"}
    idx = {c: i for i, c in enumerate(chars)}
    img = np.vectorize(idx.get)(A)
    cm = ListedColormap([pal.get(c, "#C8C8C8") for c in chars])
    gs = f.add_gridspec(2, 1, height_ratios=[1, 6], hspace=0.05)
    a0, a1 = f.add_subplot(gs[0]), f.add_subplot(gs[1])
    a0.bar(np.arange(C), np.asarray(p["cons_freq"]) * (1 - np.asarray(p["gap"])), width=1, color="#4B6A88")
    a0.set_xlim(-0.5, C - 0.5)
    a0.set_xticks([])
    a0.set_ylabel("Cons.")
    a1.imshow(img, aspect="auto", interpolation="nearest", cmap=cm, vmin=-0.5, vmax=len(chars) - 0.5, rasterized=True)
    a1.set_yticks(range(R) if R <= 50 else [])
    if R <= 50:
        a1.set_yticklabels(p["names"], fontsize=5)
    a1.set_xlabel("Alignment column")


# ------------------------------------------------------------------ 3D scenes
def _axis_values(a, v):
    """World coordinates for a scene3d axis: log10 with zeros on the floor, category index as is."""
    v = np.array(v, dtype=float)
    if a.get("categories"):
        return v
    if a.get("log"):
        fl = a.get("floor")
        if fl:
            v[v == 0] = fl
        with np.errstate(divide="ignore", invalid="ignore"):
            return np.where(v > 0, np.log10(v), np.nan)
    return v


def _axis_fmt(ax, which, a):
    setter = getattr(ax, f"set_{which}label")
    setter(a["label"], fontsize=8)
    ticks = getattr(ax, f"set_{which}ticks")
    labels = getattr(ax, f"set_{which}ticklabels")
    if a.get("categories"):
        cats = a["categories"]
        step = max(1, int(np.ceil(len(cats) / 14)))
        ticks(range(0, len(cats), step))
        labels(cats[::step], fontsize=6)
    elif a.get("log"):
        lo, hi = getattr(ax, f"get_{which}lim")()
        t = np.arange(np.ceil(lo), np.floor(hi) + 1)
        t = t[::max(1, int(np.ceil(len(t) / 6)))]
        ticks(t)
        labels([f"$10^{{{int(k)}}}$" for k in t], fontsize=6)
    elif a.get("unit") == "%":
        from matplotlib.ticker import PercentFormatter

        getattr(ax, f"{which}axis").set_major_formatter(PercentFormatter(1))
        ax.tick_params(axis=which, labelsize=6)
    else:
        ax.tick_params(axis=which, labelsize=6)


def _scene3d(f, p):
    if p["mark"] == "layers":
        return _scene_layers(f, p)
    A = p["axes"]
    mark = p["mark"]
    f.subplots_adjust(left=0.02, right=0.97, bottom=0.12, top=0.88)
    if mark == "points":
        x, y, z = (_axis_values(A[k], p[k]) for k in "xyz")
        c, legend = _colors(p.get("color"), len(x))
        cc = list(c) if isinstance(c, np.ndarray) and c.dtype == object else c
        s = p.get("size") or (10 if len(x) < 2000 else max(2.0, 20000 / len(x)))
        gs = f.add_gridspec(2, 3, width_ratios=[1.6, 1, 1], wspace=0.42, hspace=0.55)
        ax = f.add_subplot(gs[:, 0], projection="3d")
        ax.scatter(x, y, z, c=cc, s=s, linewidths=0, alpha=0.85, depthshade=True, rasterized=len(x) > 5000)
        for which in "xyz":
            _axis_fmt(ax, which, A[which])
        ax.view_init(elev=24, azim=-55)
        for (i, j), slot in zip((("x", "y"), ("x", "z"), ("y", "z")), (gs[0, 1], gs[0, 2], gs[1, 1])):
            a2 = f.add_subplot(slot)
            u, v = {"x": x, "y": y, "z": z}[i], {"x": x, "y": y, "z": z}[j]
            a2.scatter(u, v, c=cc, s=s * 0.6, linewidths=0, alpha=0.8, rasterized=len(x) > 5000)
            for which, k in (("x", i), ("y", j)):
                _axis_fmt(a2, which, A[k])
            a2.set_title(f"{i.upper()}{j.upper()} projection", fontsize=7, loc="left")
        lax = f.add_subplot(gs[1, 2])
        lax.axis("off")
        if legend:
            from matplotlib.lines import Line2D

            hs = [Line2D([], [], marker="o", ls="", color=col, label=str(n)) for n, col in legend[:16]]
            lax.legend(handles=hs, title=p["color"]["name"], fontsize=6, title_fontsize=7, frameon=False, loc="center")
        return
    if mark == "bars":
        x, y, z = (np.asarray(p[k], float) for k in "xyz")
        gs = f.add_gridspec(1, 2, width_ratios=[1.5, 1], wspace=0.5)
        ax = f.add_subplot(gs[0, 0], projection="3d")
        cm = _cmap(p["color"]["cmap"]) if p.get("color") else None
        ok = np.isfinite(z)
        cols = cm(np.clip(z[ok], 0, 1)) if cm is not None else "#0072B2"
        ax.bar3d(x[ok] - 0.38, y[ok] - 0.38, np.zeros(ok.sum()), 0.76, 0.76, z[ok], color=cols, shade=True,
                 edgecolor="white", linewidth=0.2)
        for which in "xyz":
            _axis_fmt(ax, which, A[which])
        ax.view_init(elev=28, azim=-60)
        # the same numbers as a labelled 2D heatmap, where they can be read exactly
        kx, ky = len(A["x"]["categories"]), len(A["y"]["categories"])
        M = np.full((ky, kx), np.nan)
        M[y.astype(int), x.astype(int)] = z
        a2 = f.add_subplot(gs[0, 1])
        a2.imshow(M, aspect="auto", cmap=cm, vmin=0, vmax=1)
        if kx * ky <= 400:
            for (r, q), v in np.ndenumerate(M):
                a2.text(q, r, "–" if np.isnan(v) else f"{v * 100:.0f}", ha="center", va="center", fontsize=5.5,
                        color="white" if (not np.isnan(v) and v < 0.55) else "black")
        a2.set_xticks(range(kx))
        a2.set_xticklabels(A["x"]["categories"], rotation=45, ha="right", fontsize=6)
        a2.set_yticks(range(ky))
        a2.set_yticklabels(A["y"]["categories"], fontsize=6)
        a2.set_title("Same values in 2D (%)", fontsize=7, loc="left")
        return
    # lines: ribbons per series, plus value-vs-time in 2D
    gs = f.add_gridspec(1, 2, width_ratios=[1.5, 1], wspace=0.35)
    ax = f.add_subplot(gs[0, 0], projection="3d")
    a2 = f.add_subplot(gs[0, 1])
    f.subplots_adjust(right=0.9)
    for s in p["series"]:
        xs, ys = np.asarray(s["x"], float), np.asarray(s["y"], float)
        zs = np.array([np.nan if v is None else v for v in s["z"]], float)
        ax.plot(xs, ys, zs, color=s["color"], lw=2)
        ax.scatter(xs, ys, zs, color=s["color"], s=10, depthshade=False)
        for k in range(len(xs) - 1):
            if np.isfinite(zs[k]) and np.isfinite(zs[k + 1]):
                ax.add_collection3d(_ribbon(xs[k:k + 2], ys[k:k + 2], zs[k:k + 2], s["color"]))
        a2.plot(xs, zs, "-o", color=s["color"], lw=1.6, ms=3, label=s["name"])
    for which in "xyz":
        _axis_fmt(ax, which, A[which])
    ax.view_init(elev=22, azim=-58)
    _axis_fmt(a2, "x", A["x"])
    _axis_fmt(a2, "y", A["z"])
    xs_all = np.concatenate([np.asarray(s["x"], float) for s in p["series"]]) if p["series"] else np.array([])
    if not A["x"].get("categories") and len(xs_all) and np.allclose(xs_all, np.round(xs_all)):
        from matplotlib.ticker import MaxNLocator

        for a in (ax, a2):
            a.xaxis.set_major_locator(MaxNLocator(integer=True))
    a2.legend(fontsize=6, frameon=False, title=A["y"]["label"], title_fontsize=7)
    a2.set_title("Same values in 2D", fontsize=7, loc="left")


def _ribbon(xs, ys, zs, color):
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection

    verts = [[(xs[0], ys[0], 0), (xs[1], ys[1], 0), (xs[1], ys[1], zs[1]), (xs[0], ys[0], zs[0])]]
    return Poly3DCollection(verts, facecolor=color, alpha=0.22, edgecolor="none")


def _scene_layers(f, p):
    """GPU scenes: the same normalised geometry drawn with mplot3d, plus the exact view from above."""
    f.subplots_adjust(left=0.02, right=0.97, bottom=0.08, top=0.9)
    gs = f.add_gridspec(1, 2, width_ratios=[1.45, 1], wspace=0.12)
    ax = f.add_subplot(gs[0, 0], projection="3d")
    top = f.add_subplot(gs[0, 1])
    rgba = lambda c: np.asarray(c, float).reshape(-1, 4) / 255.0
    for L in p["layers"]:
        t = L["type"]
        if t == "points":
            P = np.asarray(L["positions"], float).reshape(-1, 3)
            r = np.asarray(L["radius"], float)
            s = (r if r.ndim else np.full(len(P), float(r))) ** 2 * 0.9
            c = rgba(L["colors"])
            ax.scatter(P[:, 0], P[:, 1], P[:, 2], s=s, c=c, edgecolors=(0.25, 0.25, 0.25, 0.5), linewidths=0.3,
                       depthshade=False)
            top.scatter(P[:, 0], P[:, 1], s=s, c=c, edgecolors=(0.25, 0.25, 0.25, 0.5), linewidths=0.3, zorder=3)
        elif t == "columns":
            P = np.asarray(L["positions"], float).reshape(-1, 3)
            h = np.asarray(L["heights"], float)
            w = float(L["radius"]) * 1.6
            c = rgba(L["colors"])
            if len(P):
                ax.bar3d(P[:, 0] - w / 2, P[:, 1] - w / 2, P[:, 2], w, w, np.maximum(h, 1e-3), color=c, shade=True,
                         linewidth=0)
                order = np.argsort(h)
                top.scatter(P[order, 0], P[order, 1], s=60, c=c[order], marker="s", edgecolors="white", linewidths=0.4,
                            zorder=4)
        elif t == "paths":
            for a, c in zip(L["paths"], L["colors"]):
                q = np.asarray(a, float).reshape(-1, 3)
                ax.plot(q[:, 0], q[:, 1], q[:, 2], color=np.asarray(c) / 255.0, lw=0.7)
                top.plot(q[:, 0], q[:, 1], color=np.asarray(c) / 255.0, lw=0.7, zorder=2)
        elif t == "surface":
            nx, ny = L["nx"], L["ny"]
            xs, ys = np.asarray(L["xs"], float), np.asarray(L["ys"], float)
            Z = np.asarray(L["z"], float).reshape(ny, nx)
            C = rgba(L["colors"]).reshape(ny, nx, 4)
            X, Y = np.meshgrid(xs, ys)
            stride = max(1, int(np.ceil(max(nx, ny) / 90)))
            ax.plot_surface(X, Y, np.ma.masked_invalid(Z), facecolors=C, rstride=stride, cstride=stride,
                            linewidth=0, antialiased=False, shade=True)
            img = C.copy()
            img[~np.isfinite(Z)] = (1, 1, 1, 0)
            top.imshow(img, origin="lower", extent=(xs[0], xs[-1], ys[0], ys[-1]), aspect="auto", zorder=1,
                       interpolation="nearest")
    fr = p["frame"]
    E = np.asarray(fr["edges"], float).reshape(-1, 6)
    for e in E:
        ax.plot([e[0], e[3]], [e[1], e[4]], [e[2], e[5]], color="#9aa0a6", lw=0.6)
    for lab in fr["labels"]:
        x, y, z = lab["p"]
        ax.text(x, y, z, lab["t"], fontsize=7 if lab.get("title") else 5.5, ha="center", va="center",
                color="#1f2328" if lab.get("title") else "#6b7280")
    ax.set_axis_off()
    zs = float(p.get("zscale", 1.0))
    ax.set_xlim(-1.15, 1.15); ax.set_ylim(-1.15, 1.15); ax.set_zlim(-1, -1 + 2 * zs)
    ax.set_box_aspect((1, 1, max(zs, 0.2)))
    cam = p.get("camera") or {}
    ax.view_init(elev=cam.get("rotationX", 32), azim=-90 + cam.get("rotationOrbit", -35))
    A = p["axes"]
    top.set_xlim(-1.05, 1.05); top.set_ylim(-1.05, 1.05)
    top.set_aspect("equal")
    for which, key in (("x", "x"), ("y", "y")):
        a = A[key]
        if a["label"]:
            getattr(top, f"set_{which}label")(a["label"], fontsize=7)
        ticks = [lab for lab in fr["labels"] if not lab.get("title") and
                 ((which == "x" and abs(lab["p"][1] + 1.1) < 1e-6) or (which == "y" and abs(lab["p"][0] - 1.1) < 1e-6))]
        getattr(top, f"set_{which}ticks")([lab["p"][0 if which == "x" else 1] for lab in ticks])
        getattr(top, f"set_{which}ticklabels")([lab["t"] for lab in ticks], fontsize=5.5)
    if not A["x"]["label"]:
        top.axis("off")
    top.set_title("From above (exact)", fontsize=7, loc="left")
    L = p.get("legend")
    if L and L.get("type") == "continuous" and L.get("stops"):
        from matplotlib.colors import LinearSegmentedColormap
        from matplotlib.cm import ScalarMappable
        from matplotlib.colors import Normalize

        cm = LinearSegmentedColormap.from_list("s", L["stops"])
        cb = f.colorbar(ScalarMappable(Normalize(L["min"], L["max"]), cm), ax=top, shrink=0.6, pad=0.02)
        cb.set_label(L["name"], fontsize=6)
        cb.ax.tick_params(labelsize=5)
        if L.get("unit") == "%":
            from matplotlib.ticker import PercentFormatter

            cb.ax.yaxis.set_major_formatter(PercentFormatter(1))
    cats = (L or {}).get("categories")
    if cats:
        from matplotlib.lines import Line2D

        hs = [Line2D([], [], marker="s", ls="", color=c, markeredgecolor="#999", label=str(n)) for n, c in cats[:14]]
        ax.legend(handles=hs, fontsize=5.5, frameon=False, loc="upper left", title=(L or {}).get("name") if L.get("type") == "categorical" else None,
                  title_fontsize=6)
