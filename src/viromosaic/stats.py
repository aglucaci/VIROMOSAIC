"""Exploratory statistics with explicit effect sizes, uncertainty and multiple-testing control."""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import stats as _st

from .data.mosaic import MosaicData

__all__ = ["adjust_pvalues", "association", "compare_groups", "permanova"]


def adjust_pvalues(p, method: str = "fdr_bh") -> np.ndarray:
    p = np.asarray(p, dtype=float)
    out = np.full_like(p, np.nan)
    ok = ~np.isnan(p)
    q = p[ok]
    m = q.size
    if m == 0:
        return out
    if method == "bonferroni":
        out[ok] = np.minimum(q * m, 1.0)
    elif method == "fdr_bh":
        order = np.argsort(q)
        ranked = q[order] * m / np.arange(1, m + 1)
        ranked = np.minimum.accumulate(ranked[::-1])[::-1]
        res = np.empty(m)
        res[order] = np.minimum(ranked, 1.0)
        out[ok] = res
    elif method in ("none", None):
        out[ok] = q
    else:
        raise ValueError("adjust must be 'fdr_bh', 'bonferroni' or 'none'")
    return out


def _corr_block(x: np.ndarray, Y: np.ndarray, method: str):
    """Correlation of x with each column of Y; all fully observed."""
    if method == "spearman":
        x = _st.rankdata(x)
        Y = _st.rankdata(Y, axis=0)
    xc = x - x.mean()
    Yc = Y - Y.mean(axis=0)
    den = np.sqrt((xc ** 2).sum() * (Yc ** 2).sum(axis=0))
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(den > 0, xc @ Yc / den, np.nan)


def association(data: MosaicData, *, x_modality: str | None = None, y_modality: str, method: str = "spearman",
                x_layer: str | None = None, y_layer: str | None = None, adjust: str = "fdr_bh",
                min_pairs: int = 10, x_features=None, y_features=None, key_added: str | None = None,
                confidence: float = 0.95, max_dense_cells: float = 5e7) -> pd.DataFrame:
    """Pairwise correlations between features of two modalities, matched on sample id.

    Uses pairwise-complete observations (cells observed in both modalities); ranks
    are recomputed per pair when missingness patterns differ, so Spearman is exact.
    Reports r, n, p, adjusted q and a Fisher-z confidence interval.
    """
    if method not in ("spearman", "pearson"):
        raise ValueError("method must be 'spearman' or 'pearson'")
    mx, my = data.modality(x_modality), data.modality(y_modality)
    if x_features is not None:
        mx = mx.subset(var=list(x_features))
    if y_features is not None:
        my = my.subset(var=list(y_features))
    sids = data.samples.index
    # x is densified one feature at a time (it may be a large viral matrix); y must fit in memory
    AX = mx.aligned(sids, x_layer)
    if len(sids) * my.shape[1] > max_dense_cells:
        raise ValueError(f"y_modality {my.name!r} has {my.shape[1]:,} features; pass y_features= to restrict it")
    yv, ys = my.to_samples(sids, y_layer)
    yo = ys == 0
    XC, SC = AX.X.tocsc(), AX.S.tocsc()
    z = _st.norm.ppf(0.5 + confidence / 2)
    rows = []
    for i, fx in enumerate(mx.var_names):
        xcol = np.zeros(len(sids))
        xcol[XC.indices[XC.indptr[i]:XC.indptr[i + 1]]] = XC.data[XC.indptr[i]:XC.indptr[i + 1]]
        xm = AX.assayed.copy()
        xm[SC.indices[SC.indptr[i]:SC.indptr[i + 1]]] = False
        if xm.sum() < min_pairs:
            continue
        both = xm[:, None] & yo
        n = both.sum(axis=0)
        r = np.full(len(my.var_names), np.nan)
        uniform = (both == both[:, [0]]).all() if both.shape[1] else True
        if uniform and n.size and n[0] >= min_pairs:
            m = both[:, 0]
            r = _corr_block(xcol[m], yv[m], method)
        else:
            for j in np.flatnonzero(n >= min_pairs):
                m = both[:, j]
                r[j] = _corr_block(xcol[m], yv[m, j][:, None], method)[0]
        for j in np.flatnonzero((n >= min_pairs) & ~np.isnan(r)):
            rows.append((fx, my.var_names[j], r[j], int(n[j])))
    df = pd.DataFrame(rows, columns=["x_feature", "y_feature", "r", "n"])
    if len(df):
        rr = df["r"].clip(-0.999999, 0.999999).to_numpy()
        nn = df["n"].to_numpy()
        with np.errstate(divide="ignore", invalid="ignore"):
            t = rr * np.sqrt((nn - 2) / (1 - rr ** 2))
        df["pvalue"] = 2 * _st.t.sf(np.abs(t), nn - 2)
        se = 1 / np.sqrt(np.maximum(nn - 3, 1))
        zr = np.arctanh(rr)
        df["ci_low"] = np.tanh(zr - z * se)
        df["ci_high"] = np.tanh(zr + z * se)
        df["qvalue"] = adjust_pvalues(df["pvalue"], adjust)
    else:
        for c in ("pvalue", "ci_low", "ci_high", "qvalue"):
            df[c] = []
    df.insert(0, "y_modality", my.name)
    df.insert(0, "x_modality", mx.name)
    df["method"] = method
    df["adjust"] = adjust
    df = df.sort_values("pvalue", kind="stable").reset_index(drop=True)
    key = key_added or f"{mx.name}__{my.name}__{method}"
    data.associations[key] = df
    data.provenance.record("stats.association", dict(x_modality=mx.name, y_modality=my.name, method=method,
                                                     x_layer=x_layer, y_layer=y_layer, adjust=adjust,
                                                     min_pairs=min_pairs, confidence=confidence),
                           key=key, n_tests=len(df), missing_data="pairwise-complete observations")
    df.attrs["key"] = key
    return df


def compare_groups(data: MosaicData, value: str, groupby: str, test: str = "auto") -> dict:
    """Compare a sample-level value across groups (Mann–Whitney for 2 groups,
    Kruskal–Wallis otherwise). Returns statistic, p-value, group sizes and medians."""
    obs = data.obs_table()
    v = data.get_sample_values(value)
    g = obs[groupby]
    frame = pd.DataFrame({"v": pd.to_numeric(v, errors="coerce"), "g": g}).dropna()
    groups = {k: d["v"].to_numpy() for k, d in frame.groupby("g")}
    if len(groups) < 2:
        raise ValueError("need at least two groups with data")
    if test == "auto":
        test = "mannwhitney" if len(groups) == 2 else "kruskal"
    vals = list(groups.values())
    if test == "mannwhitney":
        stat, p = _st.mannwhitneyu(*vals[:2], alternative="two-sided")
    elif test == "kruskal":
        stat, p = _st.kruskal(*vals)
    else:
        raise ValueError("test must be 'auto', 'mannwhitney' or 'kruskal'")
    res = {"value": value, "groupby": groupby, "test": test, "statistic": float(stat), "pvalue": float(p),
           "n": {str(k): len(x) for k, x in groups.items()},
           "median": {str(k): float(np.median(x)) for k, x in groups.items()}}
    data.provenance.record("stats.compare_groups", dict(value=value, groupby=groupby, test=test),
                           pvalue=res["pvalue"])
    return res


def permanova(data: MosaicData, groupby: str, distance: str | None = None, permutations: int = 999,
              random_state: int | None = 0) -> dict:
    """One-way PERMANOVA (Anderson 2001) on a stored distance matrix."""
    distance = distance or next(iter(data.distances))
    D = data.distances[distance]
    g = data.obs_table()[groupby].reindex(D.index)
    keep = g.notna().to_numpy()
    D2 = D.to_numpy()[np.ix_(keep, keep)] ** 2
    labels = pd.factorize(g[keep])[0]
    n, k = len(labels), labels.max() + 1
    if k < 2:
        raise ValueError("need at least two groups")

    def fstat(lab):
        ss_t = D2[np.triu_indices(n, 1)].sum() / n
        ss_w = 0.0
        for c in range(k):
            idx = np.flatnonzero(lab == c)
            if len(idx) > 1:
                sub = D2[np.ix_(idx, idx)]
                ss_w += sub[np.triu_indices(len(idx), 1)].sum() / len(idx)
        ss_a = ss_t - ss_w
        return (ss_a / (k - 1)) / (ss_w / (n - k)), ss_a / ss_t

    F, r2 = fstat(labels)
    rng = np.random.default_rng(random_state)
    perm = np.array([fstat(rng.permutation(labels))[0] for _ in range(permutations)])
    p = (1 + (perm >= F).sum()) / (permutations + 1)
    res = {"distance": distance, "groupby": groupby, "F": float(F), "R2": float(r2), "pvalue": float(p),
           "permutations": permutations, "n": int(n), "n_groups": int(k)}
    data.provenance.record("stats.permanova", dict(groupby=groupby, distance=distance, permutations=permutations,
                                                   random_state=random_state), F=res["F"], pvalue=res["pvalue"])
    return res
