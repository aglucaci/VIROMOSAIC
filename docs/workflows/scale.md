# Working at scale

VIROMOSAIC stores every modality as `scipy.sparse` matrices with a sparse state matrix,
and the analysis steps are written to stay sparse. This page shows what that means in
practice, which operations are dense (and refuse past a size guard), and how to view a
matrix too large for a single HTML file.

## Measured performance

From the README, `python benchmarks/scale.py 10000 100000 0.005` on a laptop: 10,000
samples × 100,000 features (2.2 M non-zero cells; 8 GB if dense). All 15 benchmarked
operations (validation, diversity, prevalence, normalisation, aggregation, heatmaps, UpSet,
accumulation, Jaccard, sparse PCA, filtering) finished in under 1 s each, with 0.9 GB peak
memory. The machine and the per-step timings are not recorded in the repository; run the
benchmark on your own hardware (see [Benchmarks & limitations](../limitations.md)).

## Sparse paths

`vm.datasets.synthetic_large` builds a large synthetic matrix directly in sparse form. A
smaller one keeps this page quick to run:

```python
import viromosaic as vm

big = vm.datasets.synthetic_large(n_samples=2_000, n_features=20_000, density=0.005, seed=0)
print(big.modality(), f"nnz={big.modality().layer('raw').nnz:,}")

print(big.validate().ok)
vm.tl.alpha_diversity(big)                                  # sparse
P = vm.tl.prevalence(big, groupby="group")                  # sparse, Wilson CIs
vm.pp.normalize(big, method="relative_abundance")           # sparse (CLR is not)
key = vm.tl.beta_diversity(big, metric="jaccard")           # sparse products
emb = vm.tl.pca(big, n_components=5, layer="relative_abundance")   # dense SVD if small enough, else implicit-centring truncated SVD
print(big.provenance.last("tl.pca")["algorithm"])
fig = vm.pl.heatmap(big, groupby="group", cluster_samples=False, cluster_features=False)
print(fig.spec["notes"])
```

What stays sparse: `Modality.aligned`, validation and `state_counts`, `alpha_diversity`,
`prevalence`, `filter_features`, `normalize` (except `clr`), `detection_threshold`,
`aggregate`, `rarefaction`, `accumulation`, `feature_sets`/UpSet, Jaccard,
`pca` (above `max_dense_cells`, default 2 × 10⁷ cells, it switches to a truncated SVD that
never forms the centred matrix), the multiscale heatmap, and associations on the `x` side.

## Dense operations and their guards

Some methods are inherently dense. They refuse beyond a size guard with a message that
suggests what to do, instead of exhausting memory:

```python
try:
    vm.tl.beta_diversity(big, metric="braycurtis", max_dense_cells=1e7)
except ValueError as e:
    print(e)
```

| Operation | Guard (default) | Alternative |
|---|---|---|
| `tl.beta_diversity` Bray–Curtis, Aitchison, Euclidean | `max_dense_cells=2e8` | filter features first; `metric="jaccard"` |
| `pp.normalize(method="clr")` | `max_dense_cells=5e7` | filter features first |
| `stats.association` (`y` modality) | `max_dense_cells=5e7` | `y_features=` |
| `tl.pcoa` | n × n eigendecomposition | `tl.pca` (sparse); `vm.explore` switches automatically above 3,000 samples |

`vm.pl.heatmap` does not refuse: above `max_dense_cells` (default 2 × 10⁷ cells; the older name
`dense_limit` is still accepted with a deprecation warning) it switches to the sparse
multiscale path, unless `top_features=` limits the rows first (top features are ranked by
mean abundance over observed cells).

Sparse Bray–Curtis/Aitchison at 10⁴ samples is on the roadmap, not built.

## Viewing the whole matrix: `serve` and tiles

A self-contained HTML file embeds its data, which becomes impractical above roughly 10⁴
samples. `vm.serve` (or `viromosaic serve study.vmz`) starts a local FastAPI server whose
explorer includes a **tiled heatmap** of the whole matrix: the browser requests only the
Arrow tiles in view from a multiscale pyramid, and each display cell keeps mean, max,
prevalence, n and the non-observed count.

```python
app = vm.server.create_app(big, groupby="group")       # what vm.serve runs (needs viromosaic[server])
pyramid = app.state.pyramids["main"]
print(pyramid.meta()["zmax"], pyramid.tile_count(0), pyramid.tile_count(pyramid.zmax))
tile = pyramid.compute(z=0, x=0, y=0)                  # coarsest level: whole matrix in one tile
print(sorted(tile)[:6])
arrow_bytes = pyramid.tile_arrow(0, 0, 0)               # what GET /api/tiles/main/0/0/0.arrow returns
print(f"{len(arrow_bytes) / 1e6:.2f} MB")
```

To actually serve it (blocks until Ctrl+C; binds to 127.0.0.1:8765 by default):

```python
vm.serve(big, groupby="group", open_browser=False)
```

The endpoints are listed in [Server & endpoints](../interactive/server.md).

## Interpretation caveats

- Block statistics summarise many cells: a high block *max* says that at least one cell is
  high, not which. Zoom in, or select the block to see its members.
- Tiles are about 1.3 MB each when dense; this is fine locally but not tuned for remote
  servers.
- PCA on relative abundances is not a compositional method; with dense data prefer a CLR
  layer.
