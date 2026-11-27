# Renderers

One figure object can be drawn by three renderers. You normally do not choose; this page
explains what happens so you can predict file sizes and behaviour.

| Renderer | Where | Used for |
|---|---|---|
| Canvas 2D (`viromosaic.js`, ~120 KB, no dependencies) | every HTML page, report and notebook widget | all built-in views |
| WebGL (`viromosaic-gl.js`, deck.gl bundle, ~1 MB) | loaded only when a figure needs it | scatter views above 20,000 points; the tiled heatmap |
| matplotlib | `fig.save(".png" / ".svg" / ".pdf")` | static export of every built-in view except the tiled heatmap |

## Canvas vs WebGL

The scatter-type views `embedding` (and `scatter`), `prevalence`, `modality_comparison` and
`associations` set `spec["renderer"]` automatically: `"webgl"` when the payload has more
than **20,000 points** (`viromosaic.pl.figure.WEBGL_THRESHOLD`), `"canvas"` otherwise. You
can force either by setting `fig.spec["renderer"]` before saving.

When a standalone HTML file contains a WebGL figure, the WebGL bundle is inlined into the
file (so it still works offline; it adds about 1 MB). If the bundle is not available, the
page logs a console message and draws the view with Canvas 2D instead.

```python
import viromosaic as vm

data = vm.datasets.synthetic(n_participants=12, n_features=150, seed=4)
vm.tl.beta_diversity(data)
vm.tl.pcoa(data)
fig = vm.pl.embedding(data, color="site")
print(fig.spec["renderer"])            # 'canvas' (few points)
fig.spec["renderer"] = "webgl"         # force WebGL for this figure
fig.save("embedding_gl.html")          # the WebGL bundle is inlined
```

## Heatmaps: multiscale level of detail

`vm.pl.heatmap` draws at most `max_rows` (default 800) rows and `max_cols` (default 3000)
columns. Above that it aggregates rows and/or columns into blocks, and each block keeps
*n, mean, sd, min, max, prevalence, zeros, missing* over its observed cells
([`vm.tl.block_summary`](../api/tl.md#viromosaic.tl.block_summary)). The viewer has a
**block statistic** switch (mean / max / prevalence): a block containing one rare but
strongly detected feature has a mean near zero but a high max, so it stays visible. The
figure's notes record how many rows/columns were aggregated.

```python
fig = vm.pl.heatmap(data, groupby="site", max_rows=40, cluster_features=False)
print(fig.spec["notes"])
fig.save("heatmap_blocks_max.png", agg_stat="max", dpi=110)
```

Hierarchical clustering of rows/columns is used when the matrix is small enough; with too
many rows they are ordered by taxonomy, then mean abundance (also recorded in the notes).

## Tiled heatmap (served)

For a whole matrix too large to embed (e.g. 10⁴ samples × 10⁵ features),
`vm.pl.tiled_heatmap` describes a heatmap whose data are fetched on demand from a
[`TilePyramid`](../api/tiles.md):

- rows are features ordered by taxonomy then mean abundance; columns are samples ordered by
  group;
- the matrix is cut into 256 × 256 display-cell tiles; at the finest zoom level one display
  cell is one matrix cell, and each coarser level halves the resolution;
- each display cell stores `mean, max, prevalence, n, missing, state` for its block, so rare
  features stay visible when zoomed out; one colour scale is used for every zoom level;
- tiles are computed lazily from the sparse matrix, cached, and sent as Apache Arrow IPC.

It requires a running server ([`vm.serve` / `viromosaic serve`](../interactive/server.md))
and has no static export. A dense tile is about 1.3 MB, which is fine on a local machine but
not tuned for remote servers.

## Standalone HTML vs `serve`

| | `vm.explore`, `fig.save(".html")`, `vm.report.create`, `Dashboard.save` | `vm.serve` / `viromosaic serve` |
|---|---|---|
| Delivery | one self-contained file | local HTTP server (FastAPI) |
| Data | embedded in the file | fetched per request (Arrow) |
| Whole-matrix heatmap | no (top features or aggregated blocks) | yes (tiled) |
| Network | none needed | `127.0.0.1` by default |
| Extra dependencies | none | `pip install "viromosaic[server]"` |
| Practical size | roughly up to 10⁴ samples; `vm.report.create` suggests serving above ~5,000 samples | 10⁴ × 10⁵ tested (see [Working at scale](../workflows/scale.md)) |

`vm.explore(..., serve=True)` and `viromosaic serve --static` are a middle ground: the same
self-contained page, served from a local directory over HTTP (no tile API).
