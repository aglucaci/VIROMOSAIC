"""Time and per-operation peak memory versus dataset size (sparse paths)."""
from __future__ import annotations

from ._harness import measure, save, table

GRID = [(1_000, 10_000), (3_000, 30_000), (10_000, 100_000)]
QUICK = [(500, 5_000), (2_000, 20_000)]


def run(quick: bool = False, density: float = 0.005):
    import viromosaic as vm

    rows = []
    for n, f in (QUICK if quick else GRID):
        d = vm.datasets.synthetic_large(n, f, density, seed=1)
        nnz = d.modality().layer("raw").nnz
        sub = d.subset(samples=d.samples.index[: min(n, 2000)])
        ops = [
            ("normalize (relative)", lambda: vm.pp.normalize(d, method="relative_abundance", output_layer="ra")),
            ("alpha diversity", lambda: vm.tl.alpha_diversity(d)),
            ("prevalence by group", lambda: vm.tl.prevalence(d, groupby="group")),
            ("aggregate to family", lambda: d.aggregate("family")),
            ("filter features", lambda: vm.pp._detection_counts(d.modality())),
            ("Jaccard (≤2,000 samples)", lambda: vm.tl.beta_diversity(sub, metric="jaccard")),
            ("sparse PCA (5 PCs)", lambda: vm.tl.pca(d, n_components=5, max_dense_cells=0)),
            ("accumulation (20 perms)", lambda: vm.tl.accumulation(d, groupby="group", permutations=20)),
            ("heatmap, top 200", lambda: vm.pl.heatmap(d, groupby="group", top_features=200, cluster_samples=False)),
            ("heatmap, multiscale (all)", lambda: vm.pl.heatmap(d, groupby="group", cluster_samples=False,
                                                                cluster_features=False, max_dense_cells=0)),
        ]
        for name, fn in ops:
            m = measure(fn)
            rows.append({"samples": n, "features": f, "nnz": nnz, "dense_gb": n * f * 8 / 1e9, "operation": name,
                         "seconds": m["seconds"], "peak_mb": m["peak_mb"]})
            print(f"  {n:>6} × {f:>7}  {name:28s} {m['seconds']:7.3f} s  {m['peak_mb']:8.1f} MB", flush=True)
    path = save("scaling", rows, {"density": density})
    return rows, path, table(rows, ["samples", "features", "nnz", "dense_gb", "operation", "seconds", "peak_mb"])
