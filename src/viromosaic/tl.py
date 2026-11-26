"""Analytical tools: diversity, ordination, prevalence and multiscale aggregation."""
from __future__ import annotations

import warnings

import numpy as np
import pandas as pd
from scipy.spatial.distance import pdist, squareform

from .data.mosaic import MosaicData

ALPHA_METRICS = ("richness", "shannon", "simpson", "pielou", "chao1")
BETA_METRICS = ("braycurtis", "jaccard", "aitchison", "euclidean")


def _prefix(data: MosaicData, modality: str) -> str:
    return "" if modality == data.default_modality else f"{modality}_"


def alpha_diversity(data: MosaicData, *, modality: str | None = None, layer: str = "raw",
                    metrics=("richness", "shannon", "simpson")) -> pd.DataFrame:
    """Per-sample alpha diversity, written to ``data.samples``.

    Computed over observed cells only. Samples not assayed get NaN, and a
    ``{prefix}n_nonobserved`` column records how many cells were excluded, so
    diversity values from incompletely observed samples can be recognised.
    """
    mod = data.modality(modality)
    v, st = mod.to_samples(data.samples.index, layer)
    obs = st == 0
    assayed = (st != 3).any(axis=1)
    X = np.where(obs, v, 0.0)
    pre = _prefix(data, mod.name)
    out = pd.DataFrame(index=data.samples.index)
    tot = X.sum(axis=1, keepdims=True)
    with np.errstate(divide="ignore", invalid="ignore"):
        P = np.where(tot > 0, X / tot, 0.0)
        logP = np.where(P > 0, np.log(P), 0.0)
    rich = (X > 0).sum(axis=1).astype(float)
    shannon = -(P * logP).sum(axis=1)
    for m in metrics:
        if m == "richness":
            val = rich
        elif m == "shannon":
            val = shannon
        elif m == "simpson":
            val = 1.0 - (P ** 2).sum(axis=1)
        elif m == "pielou":
            with np.errstate(divide="ignore", invalid="ignore"):
                val = np.where(rich > 1, shannon / np.log(rich), np.nan)
        elif m == "chao1":
            Xi = np.rint(X)
            f1, f2 = (Xi == 1).sum(axis=1), (Xi == 2).sum(axis=1)
            val = rich + np.where(f2 > 0, f1 ** 2 / (2 * np.maximum(f2, 1)), f1 * (f1 - 1) / 2.0)
        else:
            raise ValueError(f"unknown metric {m!r}; choose from {ALPHA_METRICS}")
        val = np.where(assayed & (tot.ravel() > 0) | (m == "richness") & assayed, val, np.nan)
        out[f"{pre}{m}"] = val
    out[f"{pre}n_nonobserved"] = np.where(assayed, (~obs).sum(axis=1), np.nan)
    for c in out.columns:
        data.samples[c] = out[c]
    data.provenance.record("tl.alpha_diversity", dict(modality=mod.name, layer=layer, metrics=list(metrics)),
                           columns=list(out.columns))
    return out


def _sample_matrix(data, modality, layer):
    mod = data.modality(modality)
    v, st = mod.to_samples(data.samples.index, layer)
    assayed = (st != 3).any(axis=1)
    return mod, v[assayed], st[assayed], data.samples.index[assayed]


def beta_diversity(data: MosaicData, *, modality: str | None = None, layer: str | None = None,
                   metric: str = "braycurtis", pseudocount: float = 0.5, key_added: str | None = None) -> str:
    """Pairwise dissimilarities between assayed samples → ``data.distances[key]``.

    Bray-Curtis/Jaccard default to relative abundance if available. When some cells
    are non-observed, each pair is compared over the features observed in *both*
    samples (slower, exact); otherwise SciPy's ``pdist`` is used.
    """
    if metric not in BETA_METRICS:
        raise ValueError(f"metric must be one of {BETA_METRICS}")
    mod0 = data.modality(modality)
    if layer is None:
        layer = "relative_abundance" if "relative_abundance" in mod0.layers and metric != "aitchison" else "raw"
    mod, V, S, ids = _sample_matrix(data, modality, layer)
    obs = S == 0
    X = np.where(obs, V, 0.0)
    if metric == "aitchison":
        X = np.log(X + pseudocount)
    complete = obs.all()
    if complete:
        if metric == "braycurtis":
            D = squareform(pdist(X, "braycurtis"))
        elif metric == "jaccard":
            D = squareform(pdist(X > 0, "jaccard"))
        else:
            if metric == "aitchison":
                X = X - X.mean(axis=1, keepdims=True)
            D = squareform(pdist(X, "euclidean"))
    else:
        n = X.shape[0]
        D = np.zeros((n, n))
        for i in range(n):
            both = obs[i] & obs[i:]
            a = np.broadcast_to(X[i], X[i:].shape)
            b = X[i:]
            if metric == "braycurtis":
                num = (np.abs(a - b) * both).sum(1)
                den = ((a + b) * both).sum(1)
                d = np.where(den > 0, num / np.maximum(den, 1e-300), 0.0)
            elif metric == "jaccard":
                pa, pb = (a > 0) & both, (b > 0) & both
                u = (pa | pb).sum(1)
                d = np.where(u > 0, 1 - (pa & pb).sum(1) / np.maximum(u, 1), 0.0)
            else:
                if metric == "aitchison":
                    nb = np.maximum(both.sum(1, keepdims=True), 1)
                    a = a - (a * both).sum(1, keepdims=True) / nb
                    b = b - (b * both).sum(1, keepdims=True) / nb
                d = np.sqrt((((a - b) ** 2) * both).sum(1))
            D[i, i:] = d
            D[i:, i] = d
    key = key_added or (f"{metric}" if mod.name == data.default_modality else f"{mod.name}_{metric}")
    data.distances[key] = pd.DataFrame(D, index=ids, columns=ids)
    data.provenance.record("tl.beta_diversity", dict(modality=mod.name, layer=layer, metric=metric,
                                                     pseudocount=pseudocount if metric == "aitchison" else None),
                           key=key, n_samples=len(ids), pairwise_complete=not complete)
    return key


def pcoa(data: MosaicData, *, distance: str | None = None, n_components: int = 5,
         key_added: str = "pcoa") -> pd.DataFrame:
    """Principal coordinates analysis (classical MDS) of a stored distance matrix."""
    if distance is None:
        if not data.distances:
            distance = beta_diversity(data)
        else:
            distance = next(iter(data.distances))
    D = data.distances[distance]
    A = -0.5 * D.to_numpy() ** 2
    n = A.shape[0]
    J = np.eye(n) - np.ones((n, n)) / n
    B = J @ A @ J
    w, U = np.linalg.eigh(B)
    order = np.argsort(w)[::-1]
    w, U = w[order], U[:, order]
    pos = w > 1e-10
    k = min(n_components, int(pos.sum()))
    coords = U[:, :k] * np.sqrt(w[:k])
    total = w[pos].sum()
    var_exp = (w[:k] / total).tolist() if total > 0 else [0.0] * k
    neg = w[w < -1e-10]
    emb = pd.DataFrame(coords, index=D.index, columns=[f"PCo{i + 1}" for i in range(k)])
    data.embeddings[key_added] = emb
    data.uns.setdefault("embeddings", {})[key_added] = {"method": "pcoa", "distance": distance,
                                                        "variance_explained": var_exp,
                                                        "negative_eigenvalue_fraction": float(-neg.sum() / (np.abs(w).sum() or 1))}
    data.provenance.record("tl.pcoa", dict(distance=distance, n_components=n_components, key_added=key_added),
                           variance_explained=[round(x, 4) for x in var_exp])
    return emb


def pca(data: MosaicData, *, modality: str | None = None, layer: str | None = None, n_components: int = 10,
        key_added: str = "pca") -> pd.DataFrame:
    """PCA of a (typically CLR-transformed) layer over assayed samples. Non-observed cells
    are mean-imputed per feature for the decomposition only; the count is recorded."""
    mod0 = data.modality(modality)
    layer = layer or ("clr" if "clr" in mod0.layers else "raw")
    mod, V, S, ids = _sample_matrix(data, modality, layer)
    obs = S == 0
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        mu = np.nanmean(np.where(obs, V, np.nan), axis=0)
    mu = np.nan_to_num(mu)
    X = np.where(obs, V, mu) - mu
    U, s, Vt = np.linalg.svd(X, full_matrices=False)
    k = min(n_components, len(s))
    coords = U[:, :k] * s[:k]
    var = s ** 2
    emb = pd.DataFrame(coords, index=ids, columns=[f"PC{i + 1}" for i in range(k)])
    data.embeddings[key_added] = emb
    data.uns.setdefault("embeddings", {})[key_added] = {"method": "pca", "layer": layer,
                                                        "variance_explained": (var[:k] / var.sum()).tolist()}
    data.provenance.record("tl.pca", dict(modality=mod.name, layer=layer, n_components=n_components),
                           n_imputed_cells=int((~obs).sum()))
    return emb


def umap(data: MosaicData, *, distance: str | None = None, n_neighbors: int = 15, min_dist: float = 0.1,
         random_state: int | None = 42, key_added: str = "umap") -> pd.DataFrame:
    """UMAP on a precomputed distance matrix (requires ``umap-learn``)."""
    try:
        import umap as _umap
    except ImportError as e:  # pragma: no cover
        raise ImportError("vm.tl.umap requires umap-learn: pip install 'viromosaic[umap]'") from e
    if distance is None:
        distance = next(iter(data.distances)) if data.distances else beta_diversity(data)
    D = data.distances[distance]
    reducer = _umap.UMAP(metric="precomputed", n_neighbors=n_neighbors, min_dist=min_dist, random_state=random_state)
    coords = reducer.fit_transform(D.to_numpy())
    emb = pd.DataFrame(coords, index=D.index, columns=["UMAP1", "UMAP2"])
    data.embeddings[key_added] = emb
    data.provenance.record("tl.umap", dict(distance=distance, n_neighbors=n_neighbors, min_dist=min_dist,
                                           random_state=random_state))
    return emb


def prevalence(data: MosaicData, *, modality: str | None = None, layer: str = "raw", groupby: str | None = None,
               confidence: float = 0.95) -> pd.DataFrame:
    """Feature prevalence = detected / observed assays, with Wilson score intervals.
    Mean abundance is the mean over observed cells where detected."""
    from scipy.stats import norm

    mod = data.modality(modality)
    v, st = mod.to_samples(data.samples.index, layer)
    obs = st == 0
    det = obs & (np.nan_to_num(v) > 0)
    groups = [("all", np.ones(len(data.samples), bool))]
    if groupby:
        g = data.obs_table()[groupby]
        groups = [(str(k), (g == k).to_numpy()) for k in g.dropna().unique()]
    z = norm.ppf(0.5 + confidence / 2)
    frames = []
    for name, m in groups:
        n = obs[m].sum(axis=0)
        k = det[m].sum(axis=0)
        with np.errstate(invalid="ignore", divide="ignore"):
            p = np.where(n > 0, k / np.maximum(n, 1), np.nan)
            denom = 1 + z ** 2 / n
            centre = (p + z ** 2 / (2 * n)) / denom
            half = z * np.sqrt(p * (1 - p) / n + z ** 2 / (4 * n ** 2)) / denom
            vals = np.where(det[m], v[m], np.nan)
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", RuntimeWarning)
                mean_det = np.nanmean(vals, axis=0)
        frames.append(pd.DataFrame({"feature_id": mod.var_names, "group": name, "n_observed": n,
                                    "n_detected": k, "prevalence": p, "ci_low": centre - half,
                                    "ci_high": centre + half, "mean_abundance_detected": mean_det,
                                    "n_nonobserved": (~obs[m]).sum(axis=0)}))
    out = pd.concat(frames, ignore_index=True)
    data.provenance.record("tl.prevalence", dict(modality=mod.name, layer=layer, groupby=groupby,
                                                 confidence=confidence))
    return out


# --------------------------------------------------------------- multiscale
def block_summary(values: np.ndarray, states: np.ndarray, row_bins: int, col_bins: int) -> dict:
    """Information-preserving aggregation of a matrix into ``row_bins × col_bins`` blocks.

    For each block B returns S_B = (n, mean, sd, min, max, prevalence, zeros, missing)
    computed over *observed* cells, so a single strongly-detected rare feature still
    shows in ``max`` and ``prevalence`` even when the block mean is ~0.
    """
    R, C = values.shape
    ri = np.minimum((np.arange(R) * row_bins) // max(R, 1), row_bins - 1)
    ci = np.minimum((np.arange(C) * col_bins) // max(C, 1), col_bins - 1)
    obs = states == 0
    x = np.where(obs, values, 0.0)
    shape = (row_bins, col_bins)

    def bsum(a):
        out = np.zeros(shape)
        np.add.at(out, (ri[:, None], ci[None, :]), a)
        return out

    n = bsum(obs.astype(float))
    s1 = bsum(x)
    s2 = bsum(x ** 2)
    det = bsum((obs & (x > 0)).astype(float))
    zeros = bsum((obs & (x == 0)).astype(float))
    missing = bsum((~obs).astype(float))
    mx = np.full(shape, -np.inf)
    mn = np.full(shape, np.inf)
    np.maximum.at(mx, (ri[:, None], ci[None, :]), np.where(obs, values, -np.inf))
    np.minimum.at(mn, (ri[:, None], ci[None, :]), np.where(obs, values, np.inf))
    with np.errstate(invalid="ignore", divide="ignore"):
        mean = np.where(n > 0, s1 / n, np.nan)
        sd = np.sqrt(np.maximum(np.where(n > 0, s2 / n - mean ** 2, np.nan), 0))
        prev = np.where(n > 0, det / n, np.nan)
    mx[n == 0] = np.nan
    mn[n == 0] = np.nan
    return {"n": n, "mean": mean, "sd": sd, "min": mn, "max": mx, "prevalence": prev, "zeros": zeros,
            "missing": missing, "row_bin": ri, "col_bin": ci}


def hierarchical_order(X: np.ndarray, metric: str = "braycurtis", method: str = "average") -> np.ndarray:
    """Leaf order of a hierarchical clustering of the rows of X (NaN → 0)."""
    from scipy.cluster.hierarchy import leaves_list, linkage, optimal_leaf_ordering

    X = np.nan_to_num(X)
    if X.shape[0] < 3:
        return np.arange(X.shape[0])
    if metric == "braycurtis" and (X < 0).any():
        metric = "euclidean"
    d = pdist(X, metric)
    d = np.nan_to_num(d, nan=1.0)
    Z = linkage(d, method=method)
    if X.shape[0] <= 2000:
        Z = optimal_leaf_ordering(Z, d)
    return leaves_list(Z)


# ------------------------------------------------------ rarefaction & sets
def rarefaction(data: MosaicData, *, modality: str | None = None, layer: str = "raw", depths=None,
                n_points: int = 25) -> pd.DataFrame:
    """Expected observed richness when subsampling each sample to depth n (exact
    hypergeometric expectation, no random subsampling):

        E[S_n] = Σ_i 1 − C(N − N_i, n) / C(N, n)

    Uses observed integer counts only; non-observed cells contribute nothing.
    Returns a long table (sample_id, depth, richness).
    """
    from scipy.special import gammaln

    mod = data.modality(modality)
    v, st = mod.to_samples(data.samples.index, layer)
    obs = st == 0
    C = np.rint(np.where(obs, np.nan_to_num(v), 0)).astype(np.int64)
    rows = []
    for i, (sid, c) in enumerate(zip(data.samples.index, C)):
        if not (st[i] != 3).any():
            continue
        c = c[c > 0]
        N = int(c.sum())
        if N == 0:
            continue
        grid = (np.asarray(depths, dtype=np.int64) if depths is not None else
                np.unique(np.round(np.geomspace(1, N, n_points)).astype(np.int64)))
        grid = grid[(grid >= 1) & (grid <= N)]
        lnCN = gammaln(N + 1) - gammaln(grid + 1) - gammaln(N - grid + 1)
        rest = (N - c)[:, None]
        n = grid[None, :]
        with np.errstate(invalid="ignore"):
            lnCr = gammaln(rest + 1) - gammaln(n + 1) - gammaln(rest - n + 1)
        p_absent = np.where(rest >= n, np.exp(lnCr - lnCN[None, :]), 0.0)
        S = (1 - p_absent).sum(axis=0)
        rows.extend(zip([sid] * len(grid), grid.tolist(), S.tolist()))
    out = pd.DataFrame(rows, columns=["sample_id", "depth", "richness"])
    data.provenance.record("tl.rarefaction", dict(modality=mod.name, layer=layer, n_points=n_points,
                                                  depths=None if depths is None else list(map(int, depths))))
    return out


def accumulation(data: MosaicData, *, modality: str | None = None, groupby: str | None = None,
                 permutations: int = 100, random_state: int | None = 0) -> pd.DataFrame:
    """Feature accumulation curves: cumulative distinct features detected as samples are
    added in random order (mean ± sd over permutations), per group. Only assayed samples count."""
    mod = data.modality(modality)
    v, st = mod.to_samples(data.samples.index, "raw")
    det = (st == 0) & (np.nan_to_num(v) > 0)
    assayed = (st != 3).any(axis=1)
    g = (data.obs_table()[groupby].astype(str).to_numpy() if groupby else np.array(["all"] * len(det)))
    rng = np.random.default_rng(random_state)
    frames = []
    for name in sorted(set(g[assayed])):
        D = det[(g == name) & assayed]
        k = D.shape[0]
        curves = np.empty((permutations, k))
        for r in range(permutations):
            order = rng.permutation(k)
            curves[r] = np.logical_or.accumulate(D[order], axis=0).sum(axis=1)
        frames.append(pd.DataFrame({"group": name, "n_samples": np.arange(1, k + 1),
                                    "mean": curves.mean(0), "sd": curves.std(0),
                                    "lo": np.percentile(curves, 2.5, axis=0),
                                    "hi": np.percentile(curves, 97.5, axis=0)}))
    out = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()
    data.provenance.record("tl.accumulation", dict(modality=mod.name, groupby=groupby, permutations=permutations,
                                                   random_state=random_state))
    return out


def feature_sets(data: MosaicData, *, groupby: str, modality: str | None = None, min_prevalence: float = 0.0,
                 min_samples: int = 1) -> pd.DataFrame:
    """Feature × group membership: a feature belongs to a group if it is detected in at least
    ``min_samples`` samples and at a prevalence (detected / observed) ≥ ``min_prevalence``."""
    P = prevalence(data, modality=modality, groupby=groupby)
    ok = (P["n_detected"] >= min_samples) & (P["prevalence"].fillna(0) >= min_prevalence) & (P["n_detected"] > 0)
    M = P.assign(member=ok).pivot(index="feature_id", columns="group", values="member").fillna(False).astype(bool)
    return M


def intersections(membership: pd.DataFrame) -> pd.DataFrame:
    """Exclusive intersections (UpSet semantics): each feature counted once, under the exact
    combination of sets it belongs to."""
    M = membership[membership.any(axis=1)]
    key = M.apply(lambda r: tuple(c for c in M.columns if r[c]), axis=1)
    groups = pd.Series(M.index, index=M.index).groupby(key.values)
    rows = [{"sets": list(k), "degree": len(k), "size": len(v), "features": list(v)} for k, v in groups]
    return pd.DataFrame(rows).sort_values(["size", "degree"], ascending=[False, True]).reset_index(drop=True)
