"""Information preservation of multiscale aggregation (design doc §10.2).

Matrices with planted rare, strongly detected features (present in very few samples at high
abundance) are aggregated into blocks of k × k cells. A planted cell is *visible* at a zoom level
if its block's displayed value reaches a fixed fraction of the colour scale. We compare:

* ``decimation``   – show one cell per block (what naive downsampling / image resizing does);
* ``mean``         – block mean (typical heatmap aggregation; rare signals are averaged away);
* ``max``          – VIROMOSAIC block maximum over observed cells;
* ``prevalence``   – VIROMOSAIC detection prevalence (any detection makes the block non-zero).

Also reported: RMSE of the block mean vs the full matrix (the price of aggregation), and the
bias of treating non-observed cells as zero (naive) vs excluding them (VIROMOSAIC).
"""
from __future__ import annotations

import numpy as np

from ._harness import save, table


def _planted(n_rows=4096, n_cols=1024, density=0.01, n_rare=60, miss_rate=0.05, seed=0):
    rng = np.random.default_rng(seed)
    X = (rng.random((n_rows, n_cols)) < density) * rng.lognormal(0, 1, (n_rows, n_cols))
    rare_r = rng.choice(n_rows, n_rare, replace=False)
    cells = []
    for r in rare_r:
        cs = rng.choice(n_cols, int(rng.integers(1, 4)), replace=False)      # 1–3 samples
        X[r, cs] = rng.lognormal(4, 0.3, len(cs))                           # strong signal
        cells += [(r, c) for c in cs]
    S = np.zeros(X.shape, np.uint8)
    miss = rng.random(X.shape) < miss_rate
    for r, c in cells:
        miss[r, c] = False
    S[miss] = 1
    X[miss] = 0.0
    return X, S, cells


def run(quick: bool = False, threshold: float = 0.5):
    import viromosaic as vm

    X, S, cells = _planted(n_rows=1024 if quick else 4096, n_cols=512 if quick else 1024)
    T = np.log1p(X)                                  # display transform
    vmax = np.log1p(np.percentile(X[X > 0], 99.5))
    rows = []
    for k in (1, 2, 4, 8, 16, 32, 64):
        R, C = X.shape[0] // k, X.shape[1] // k
        bs = vm.tl.block_summary(T[:R * k, :C * k], S[:R * k, :C * k], R, C)
        # naive mean treats non-observed cells as observed zeros
        naive = T[:R * k, :C * k].reshape(R, k, C, k).mean(axis=(1, 3))
        dec = T[:R * k:k, :C * k:k]
        stats = {"decimation": dec / vmax, "mean": np.nan_to_num(bs["mean"]) / vmax, "max": np.nan_to_num(bs["max"]) / vmax,
                 "prevalence": (np.nan_to_num(bs["prevalence"]) > 0).astype(float)}
        vis = {}
        for name, M in stats.items():
            hit = [M[r // k, c // k] >= threshold for r, c in cells if r // k < R and c // k < C]
            vis[name] = float(np.mean(hit))
        up = np.repeat(np.repeat(np.nan_to_num(bs["mean"]), k, 0), k, 1)
        obs = S[:R * k, :C * k] == 0
        rmse = float(np.sqrt(np.mean((up[obs] - T[:R * k, :C * k][obs]) ** 2)))
        nz = bs["n"] > 0
        bias = float(np.mean((naive[nz] - bs["mean"][nz]) / np.maximum(np.abs(bs["mean"][nz]), 1e-9)))
        rows.append({"block": f"{k}×{k}", "cells_per_block": k * k, "rare_visible_decimation": vis["decimation"],
                     "rare_visible_mean": vis["mean"], "rare_visible_max": vis["max"],
                     "rare_visible_prevalence": vis["prevalence"], "mean_rmse": rmse,
                     "naive_zero_fill_rel_bias": bias})
        print(f"  {k:>3}×{k:<3} rare visible: decimation {vis['decimation']:.2f}  mean {vis['mean']:.2f}  "
              f"max {vis['max']:.2f}  prevalence {vis['prevalence']:.2f}   RMSE {rmse:.3f}   zero-fill bias {bias:+.3f}",
              flush=True)
    path = save("aggregation", rows, {"planted_cells": len(cells), "visibility_threshold": threshold,
                                      "matrix": list(X.shape), "missing_rate": 0.05})
    cols = ["block", "rare_visible_decimation", "rare_visible_mean", "rare_visible_max", "rare_visible_prevalence",
            "mean_rmse", "naive_zero_fill_rel_bias"]
    return rows, path, table(rows, cols)
