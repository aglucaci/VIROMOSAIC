"""Analytical tools: diversity, ordination, prevalence and multiscale aggregation."""
from __future__ import annotations

import warnings

import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.spatial.distance import pdist, squareform

from .data.mosaic import MosaicData

__all__ = ["ALPHA_METRICS", "BETA_METRICS", "alpha_diversity", "beta_diversity", "pcoa", "pca", "umap", "prevalence", "rarefaction", "accumulation", "feature_sets", "intersections", "block_summary", "block_summary_sparse", "hierarchical_order"]

ALPHA_METRICS = ("richness", "shannon", "simpson", "pielou", "chao1")
BETA_METRICS = ("braycurtis", "jaccard", "aitchison", "euclidean")


def _prefix(data: MosaicData, modality: str) -> str:
    return "" if modality == data.default_modality else f"{modality}_"


def alpha_diversity(data: MosaicData, *, modality: str | None = None, layer: str = "raw",
                    metrics=("richness", "shannon", "simpson")) -> pd.DataFrame:
    """Per-sample alpha diversity, written to ``data.samples``.

    Computed over observed cells only (sparse; never densifies). Samples not assayed
    get NaN, and a ``{prefix}n_nonobserved`` column records how many cells were
    excluded, so values from incompletely observed samples can be recognised.
    """
    mod = data.modality(modality)
    A = mod.aligned(data.samples.index, layer)
    X = A.X.copy()
    X.data = np.maximum(X.data, 0)
    X.eliminate_zeros()
    assayed = A.assayed
    pre = _prefix(data, mod.name)
    tot = np.asarray(X.sum(axis=1)).ravel()
    inv = np.divide(1.0, tot, out=np.zeros_like(tot), where=tot > 0)
    P = sp.diags(inv) @ X
    rich = np.diff(X.indptr).astype(float)
    PL = P.copy()
    PL.data = P.data * np.log(P.data)
    shannon = -np.asarray(PL.sum(axis=1)).ravel()
    out = pd.DataFrame(index=data.samples.index)
    for m in metrics:
        if m == "richness":
            val = rich
        elif m == "shannon":
            val = shannon
        elif m == "simpson":
            val = 1.0 - np.asarray(P.multiply(P).sum(axis=1)).ravel()
        elif m == "pielou":
            with np.errstate(divide="ignore", invalid="ignore"):
                val = np.where(rich > 1, shannon / np.log(np.maximum(rich, 1)), np.nan)
        elif m == "chao1":
            Xi = X.copy()
            Xi.data = np.rint(Xi.data)
            f1 = np.asarray((Xi == 1).sum(axis=1)).ravel()
            f2 = np.asarray((Xi == 2).sum(axis=1)).ravel()
            val = rich + np.where(f2 > 0, f1 ** 2 / (2 * np.maximum(f2, 1)), f1 * (f1 - 1) / 2.0)
        else:
            raise ValueError(f"unknown metric {m!r}; choose from {ALPHA_METRICS}")
        valid = assayed & ((tot > 0) | (m == "richness"))
        out[f"{pre}{m}"] = np.where(valid, val, np.nan)
    out[f"{pre}n_nonobserved"] = np.where(assayed, np.diff(A.S.indptr), np.nan)
    for c in out.columns:
        data.samples[c] = out[c]
    data.provenance.record("tl.alpha_diversity", dict(modality=mod.name, layer=layer, metrics=list(metrics)),
                           columns=list(out.columns))
    return out


def beta_diversity(data: MosaicData, *, modality: str | None = None, layer: str | None = None,
                   metric: str = "braycurtis", pseudocount: float = 0.5, key_added: str | None = None,
                   max_dense_cells: float = 2e8) -> str:
    """Pairwise dissimilarities between assayed samples → ``data.distances[key]``.

    Bray-Curtis/Jaccard default to relative abundance if available. When some cells are
    non-observed, each pair is compared over the features observed in *both* samples.
    Jaccard is computed with sparse products at any scale; Bray-Curtis, Aitchison and
    Euclidean need a dense samples × features array and refuse beyond ``max_dense_cells``
    (filter features first, e.g. ``vm.pp.filter_features(data, min_prevalence=0.01)``).
    """
    if metric not in BETA_METRICS:
        raise ValueError(f"metric must be one of {BETA_METRICS}")
    mod = data.modality(modality)
    if layer is None:
        layer = "relative_abundance" if "relative_abundance" in mod.layers and metric != "aitchison" else "raw"
    A = mod.aligned(data.samples.index, layer)
    A = A.rows(np.flatnonzero(A.assayed))
    ids = A.sample_ids
    complete = A.S.nnz == 0
    if metric == "jaccard":
        B = (A.X > 0).astype(np.float64).tocsr()
        inter = (B @ B.T).toarray()
        size = np.asarray(B.sum(axis=1)).ravel()
        if complete:
            union = size[:, None] + size[None, :] - inter
        else:
            N = A.nonobserved()
            lost = (B @ N.T).toarray()          # lost[i, j]: features of i not observed in j
            union = (size[:, None] - lost) + (size[None, :] - lost.T) - inter
        with np.errstate(invalid="ignore", divide="ignore"):
            D = np.where(union > 0, 1 - inter / np.maximum(union, 1), 0.0)
        np.fill_diagonal(D, 0.0)
    else:
        n, f = A.shape
        if n * f > max_dense_cells:
            raise ValueError(f"{metric} on {n:,} × {f:,} needs a dense array ({n * f * 8 / 1e9:.1f} GB); filter "
                             f"features first, use metric='jaccard', or raise max_dense_cells")
        V, St = A.to_dense()
        obs = St == 0
        X = np.where(obs, V, 0.0)
        if metric == "aitchison":
            X = np.log(X + pseudocount)
        if complete:
            if metric == "braycurtis":
                D = squareform(pdist(X, "braycurtis"))
            else:
                if metric == "aitchison":
                    X = X - X.mean(axis=1, keepdims=True)
                D = squareform(pdist(X, "euclidean"))
        else:
            D = np.zeros((n, n))
            for i in range(n):
                both = obs[i] & obs[i:]
                a = np.broadcast_to(X[i], X[i:].shape)
                b = X[i:]
                if metric == "braycurtis":
                    num = (np.abs(a - b) * both).sum(1)
                    den = ((a + b) * both).sum(1)
                    d = np.where(den > 0, num / np.maximum(den, 1e-300), 0.0)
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
        key_added: str = "pca", max_dense_cells: float = 2e7) -> pd.DataFrame:
    """PCA of a (typically CLR-transformed) layer over assayed samples. Non-observed cells
    are mean-imputed per feature for the decomposition only; the count is recorded. Large
    matrices use a sparse truncated SVD with implicit centring (never densified)."""
    from scipy.sparse.linalg import LinearOperator, svds

    mod = data.modality(modality)
    layer = layer or ("clr" if "clr" in mod.layers else "raw")
    A = mod.aligned(data.samples.index, layer)
    A = A.rows(np.flatnonzero(A.assayed))
    ids = A.sample_ids
    n, f = A.shape
    N = A.nonobserved()
    nobs = n - np.asarray(N.sum(axis=0)).ravel()
    mu = np.divide(np.asarray(A.X.sum(axis=0)).ravel(), nobs, out=np.zeros(f), where=nobs > 0)
    k = min(n_components, min(n, f) - 1)
    if n * f <= max_dense_cells:
        V, St = A.to_dense()
        Xc = np.where(St == 0, V, mu) - mu
        U, s, _ = np.linalg.svd(Xc, full_matrices=False)
        coords, var_all = U[:, :k] * s[:k], (s ** 2)
        total = var_all.sum()
        method = "dense SVD"
    else:
        # Xc = X + N·diag(mu) − 1·muᵀ  (imputes the mean at non-observed cells, then centres)
        X, NT = A.X, N
        one = np.ones(n)

        def mv(v):
            v = np.asarray(v).ravel()
            return X @ v + NT @ (mu * v) - one * (mu @ v)

        def rmv(u):
            u = np.asarray(u).ravel()
            return X.T @ u + mu * (NT.T @ u) - mu * u.sum()

        op = LinearOperator((n, f), matvec=mv, rmatvec=rmv, matmat=lambda M: np.column_stack([mv(c) for c in M.T]),
                            dtype=np.float64)
        U, s, _ = svds(op, k=k)
        order = np.argsort(s)[::-1]
        U, s = U[:, order], s[order]
        coords = U * s
        # total variance of the centred, imputed matrix
        sq = np.asarray(X.multiply(X).sum(axis=0)).ravel() + mu ** 2 * (n - nobs)
        total = float((sq - n * mu ** 2).sum())
        var_all = s ** 2
        method = "sparse truncated SVD (implicit centring)"
    emb = pd.DataFrame(coords, index=ids, columns=[f"PC{i + 1}" for i in range(coords.shape[1])])
    data.embeddings[key_added] = emb
    data.uns.setdefault("embeddings", {})[key_added] = {"method": "pca", "layer": layer,
                                                        "variance_explained": (var_all[:k] / total).tolist()}
    data.provenance.record("tl.pca", dict(modality=mod.name, layer=layer, n_components=n_components),
                           n_imputed_cells=int(N.nnz), algorithm=method)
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
    Mean abundance is the mean over observed cells where detected. Sparse throughout."""
    from scipy.stats import norm

    mod = data.modality(modality)
    A = mod.aligned(data.samples.index, layer)
    Xp = A.X.multiply(A.X > 0).tocsr()
    groups = [("all", np.ones(len(data.samples), bool))]
    if groupby:
        g = data.obs_table()[groupby]
        groups = [(str(k), (g == k).to_numpy()) for k in g.dropna().unique()]
    z = norm.ppf(0.5 + confidence / 2)
    frames = []
    for name, m in groups:
        rows = np.flatnonzero(m)
        n = A.n_observed_per_feature(rows)
        k = A.n_detected_per_feature(rows)
        ssum = np.asarray(Xp[rows].sum(axis=0)).ravel()
        with np.errstate(invalid="ignore", divide="ignore"):
            p = np.where(n > 0, k / np.maximum(n, 1), np.nan)
            denom = 1 + z ** 2 / n
            centre = (p + z ** 2 / (2 * n)) / denom
            half = z * np.sqrt(p * (1 - p) / n + z ** 2 / (4 * n ** 2)) / denom
            mean_det = np.where(k > 0, ssum / np.maximum(k, 1), np.nan)
        frames.append(pd.DataFrame({"feature_id": mod.var_names, "group": name, "n_observed": n,
                                    "n_detected": k, "prevalence": p, "ci_low": centre - half,
                                    "ci_high": centre + half, "mean_abundance_detected": mean_det,
                                    "n_nonobserved": len(rows) - n}))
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
    A = mod.aligned(data.samples.index, layer)
    X = A.X
    rows = []
    for i, sid in enumerate(A.sample_ids):
        if not A.assayed[i]:
            continue
        c = np.rint(X.data[X.indptr[i]:X.indptr[i + 1]]).astype(np.int64)
        c = c[c > 0]
        N = int(c.sum())
        if N == 0:
            continue
        grid = (np.asarray(depths, dtype=np.int64) if depths is not None else
                np.unique(np.round(np.geomspace(1, N, n_points)).astype(np.int64)))
        grid = grid[(grid >= 1) & (grid <= N)]
        lnCN = gammaln(N + 1) - gammaln(grid + 1) - gammaln(N - grid + 1)
        rest = (N - c)[:, None]
        nn = grid[None, :]
        with np.errstate(invalid="ignore"):
            lnCr = gammaln(rest + 1) - gammaln(nn + 1) - gammaln(rest - nn + 1)
        p_absent = np.where(rest >= nn, np.exp(lnCr - lnCN[None, :]), 0.0)
        S = (1 - p_absent).sum(axis=0)
        rows.extend(zip([sid] * len(grid), grid.tolist(), S.tolist()))
    out = pd.DataFrame(rows, columns=["sample_id", "depth", "richness"])
    data.provenance.record("tl.rarefaction", dict(modality=mod.name, layer=layer, n_points=n_points,
                                                  depths=None if depths is None else list(map(int, depths))))
    return out


def accumulation(data: MosaicData, *, modality: str | None = None, groupby: str | None = None,
                 permutations: int = 100, random_state: int | None = 0) -> pd.DataFrame:
    """Feature accumulation curves: cumulative distinct features detected as samples are
    added in random order (mean ± sd over permutations), per group. Only assayed samples
    count. Each permutation is O(nnz): a feature's discovery point is the earliest rank
    among the samples that detect it."""
    mod = data.modality(modality)
    A = mod.aligned(data.samples.index, "raw")
    g = (data.obs_table()[groupby].astype(str).to_numpy() if groupby else np.array(["all"] * A.shape[0]))
    rng = np.random.default_rng(random_state)
    frames = []
    for name in sorted(set(g[A.assayed])):
        rows = np.flatnonzero((g == name) & A.assayed)
        D = (A.X[rows] > 0).tocsc()
        k = len(rows)
        has = np.diff(D.indptr) > 0
        starts = D.indptr[:-1][has]
        curves = np.empty((permutations, k))
        for r in range(permutations):
            rank = np.empty(k, dtype=np.int64)
            rank[rng.permutation(k)] = np.arange(k)
            first = np.minimum.reduceat(rank[D.indices], starts) if len(starts) else np.array([], int)
            curves[r] = np.cumsum(np.bincount(first, minlength=k))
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


def block_summary_sparse(X, S, row_bin: np.ndarray, col_bin: np.ndarray, row_bins: int, col_bins: int,
                         row_valid: np.ndarray | None = None) -> dict:
    """:func:`block_summary` for sparse matrices in O(nnz): sums via bin-indicator products,
    extremes via scatter-max over stored values. ``X`` holds values at observed cells only
    (absent = observed zero); ``S`` holds non-zero state codes; rows with ``row_valid=False``
    (e.g. not-assayed samples) count as non-observed."""
    R, C = X.shape
    row_valid = np.ones(R, bool) if row_valid is None else np.asarray(row_valid, bool)
    Rb = sp.csr_matrix((row_valid.astype(float), (row_bin, np.arange(R))), shape=(row_bins, R))
    Rall = sp.csr_matrix((np.ones(R), (row_bin, np.arange(R))), shape=(row_bins, R))
    Cb = sp.csr_matrix((np.ones(C), (np.arange(C), col_bin)), shape=(C, col_bins))
    cells = np.outer(np.asarray(Rall.sum(axis=1)).ravel(), np.asarray(Cb.sum(axis=0)).ravel())
    valid_cells = np.outer(np.asarray(Rb.sum(axis=1)).ravel(), np.asarray(Cb.sum(axis=0)).ravel())
    Nn = (S != 0).astype(np.float64)
    nonobs_valid = (Rb @ Nn @ Cb).toarray()
    n = valid_cells - nonobs_valid
    Xv = sp.diags(row_valid.astype(float)) @ X
    s1 = (Rb @ Xv @ Cb).toarray()
    s2 = (Rb @ Xv.multiply(Xv) @ Cb).toarray()
    det = (Rb @ (Xv > 0).astype(np.float64) @ Cb).toarray()
    stored = (Rb @ (Xv != 0).astype(np.float64) @ Cb).toarray()
    coo = Xv.tocoo()
    blk = row_bin[coo.row] * col_bins + col_bin[coo.col]
    mx = np.full(row_bins * col_bins, -np.inf)
    mn = np.full(row_bins * col_bins, np.inf)
    np.maximum.at(mx, blk, coo.data)
    np.minimum.at(mn, blk, coo.data)
    mx, mn = mx.reshape(row_bins, col_bins), mn.reshape(row_bins, col_bins)
    has_zero = n - stored > 0
    mx = np.where(has_zero, np.maximum(mx, 0.0), mx)
    mn = np.where(has_zero, np.minimum(mn, 0.0), mn)
    with np.errstate(invalid="ignore", divide="ignore"):
        mean = np.where(n > 0, s1 / n, np.nan)
        sd = np.sqrt(np.maximum(np.where(n > 0, s2 / n - mean ** 2, np.nan), 0))
        prev = np.where(n > 0, det / n, np.nan)
    mx[n == 0] = np.nan
    mn[n == 0] = np.nan
    return {"n": n, "mean": mean, "sd": sd, "min": mn, "max": mx, "prevalence": prev, "zeros": n - stored,
            "missing": cells - n, "row_bin": row_bin, "col_bin": col_bin}
