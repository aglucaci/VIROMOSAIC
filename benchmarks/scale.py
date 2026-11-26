"""Scalability benchmark: python benchmarks/scale.py [n_samples] [n_features] [density]

Reports wall time and peak resident memory for core operations on a sparse synthetic
virome. Peak memory is process-wide (ru_maxrss), so it only ever increases."""
import resource
import sys
import time

import viromosaic as vm


def rss_gb():
    r = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return r / 1e9 if sys.platform == "darwin" else r / 1e6


def step(name, fn):
    t = time.perf_counter()
    out = fn()
    print(f"{name:34s} {time.perf_counter() - t:8.2f} s   peak RSS {rss_gb():6.2f} GB", flush=True)
    return out


if __name__ == "__main__":
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 10_000
    f = int(sys.argv[2]) if len(sys.argv) > 2 else 100_000
    dens = float(sys.argv[3]) if len(sys.argv) > 3 else 0.005
    print(f"samples={n:,} features={f:,} density={dens} (dense would be {n * f * 8 / 1e9:.1f} GB)")
    d = step("generate", lambda: vm.datasets.synthetic_large(n, f, dens))
    print(f"  nnz = {d.modality().layer('raw').nnz:,}")
    step("validate", d.validate)
    step("state_counts", lambda: d.modality().state_counts())
    step("alpha_diversity", lambda: vm.tl.alpha_diversity(d))
    step("prevalence (by group)", lambda: vm.tl.prevalence(d, groupby="group"))
    step("normalize relative_abundance", lambda: vm.pp.normalize(d, method="relative_abundance"))
    step("aggregate family", lambda: d.aggregate("family"))
    step("composition", lambda: vm.pl.composition(d, groupby="group"))
    step("heatmap top 200", lambda: vm.pl.heatmap(d, groupby="group", top_features=200, cluster_samples=False))
    step("heatmap full (multiscale)", lambda: vm.pl.heatmap(d, groupby="group", cluster_samples=False,
                                                            cluster_features=False))
    step("accumulation (20 perms)", lambda: vm.tl.accumulation(d, groupby="group", permutations=20))
    step("upset", lambda: vm.pl.upset(d, groupby="group", min_samples=5))
    step("rank_abundance", lambda: vm.pl.rank_abundance(d, groupby="group"))
    step("jaccard (2,000 samples)", lambda: vm.tl.beta_diversity(d.subset(samples=d.samples.index[:2000]), metric="jaccard"))
    step("pca (sparse)", lambda: vm.tl.pca(d, n_components=5))
    step("filter_features", lambda: vm.pp.filter_features(d, min_samples=5))
