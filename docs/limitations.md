# Benchmarks & limitations

## Benchmarks

Benchmark code lives in
[`benchmarks/`](https://github.com/aglucaci/VIROMOSAIC/tree/main/benchmarks).

Benchmark code lives in `benchmarks/`; run the suite with `python -m benchmarks`
(`--quick` for a fast smoke run). It writes
[`benchmarks/RESULTS.md`](https://github.com/aglucaci/VIROMOSAIC/blob/main/benchmarks/RESULTS.md)
with the machine, library versions and raw JSON. Recorded on an Apple M1 Pro laptop:

- **Scaling.** At 10,000 samples × 100,000 features (2.1 M non-zero cells; 8 GB if it were
  dense), every benchmarked operation (normalisation, alpha diversity, prevalence by group,
  aggregation to family, filtering, Jaccard on ≤ 2,000 samples, sparse PCA, accumulation,
  top-200 and full multiscale heatmaps) finished in under 1 s, with at most ~560 MB peak
  memory per operation.
- **Loading.** `.vmz` workspaces and H5AD load roughly 500× faster than the same data as a
  wide TSV.
- **Aggregation.** With a plain block mean, 95–100% of rare, strongly detected cells become
  invisible at 2 × 2 blocks or coarser; block max and prevalence keep all of them visible.
- **Reproducibility.** Data sent from Python decodes bit-for-bit in the browser, and 200 of
  200 random explorer filters select the same samples as the equivalent pandas query.
- **Rendering** (`benchmarks/rendering/`). The Canvas scatter costs ~12.6 ms of script time
  per zoom step at 10⁵ points; WebGL costs ~0.5 ms up to 10⁶ points. Frame rates were
  measured in an embedded browser capped near 30 fps, so only script times are reported.

The older single-script benchmark (`python benchmarks/scale.py 10000 100000 0.005`) is kept;
it reports process-wide peak RSS (0.9 GB for the same size), which only increases through
the run. Timings depend on hardware; re-run on yours.

These docs make no performance claims beyond the measurements above.

## Known limitations

From the README and roadmap, plus what was observed while writing these docs.

### Data size and delivery

- Self-contained HTML files (explorer, reports, `fig.save(".html")`) **embed their data**.
  Above roughly 10⁴ samples, use `viromosaic serve` and its tiled heatmap;
  `vm.report.create` suggests serving above ~5,000 samples.
- Wide TSV input is the slowest step; convert once to a `.vmz` workspace (or H5AD) with
  `viromosaic import` and work from that.
- Dense tiles are ~1.3 MB each: fine locally, not tuned for remote servers. Smaller
  (compressed or sparse) tiles are on the roadmap.
- Bray–Curtis, Aitchison, Euclidean distances and CLR are dense and refuse past a size guard;
  sparse Bray–Curtis/Aitchison at 10⁴ samples is not built. Jaccard and PCA have sparse paths.
- The first WebGL view on a page takes about a second to initialise the GPU context.

### Security

- HTML outputs and workspaces contain the data; do not share them for controlled-access
  datasets.
- `serve` binds to 127.0.0.1 by default, has **no authentication**, warns if bound elsewhere,
  and sends no CORS headers unless you opt in with `--cors ORIGIN` / `cors_origins=[...]`.
- The anatomy view's SVG sanitiser is an XML allow-list (no scripts, `foreignObject`, event
  handlers or `javascript:` URLs). It has not been audited as a complete security boundary;
  see [Privacy & security](concepts/privacy.md).

### Validation status of importers

- Pipeline adapters are tested against fixtures hand-written from each tool's documented
  format, not yet against real outputs; vConTACT3 column names are heuristic.
- HyPhy JSON layouts differ between versions. FEL/MEME/FUBAR parsing is checked against
  hand-written fixtures; SLAC, BUSTED variants, aBSREL rate classes and RELAX key names are
  partly assumed.
- AnnData has no observation states: on import, NaN → missing and everything else is
  observed. `read_h5mu` maps assays back to samples through each modality's `sample_id`
  column; files without one treat each assay id as a sample.

### Views

- `embedding3d`, `modality_comparison3d`, `trajectories3d` and `prevalence3d` draw on Canvas 2D:
  smooth to a few tens of thousands of points (`max_points` defaults to 30,000). `geo_map3d`,
  `coverage3d`, `embedding_terrain` and `phylogeny3d` need WebGL in the browser (the page shows a
  message without it). Static 3D panels use matplotlib's `mplot3d`, which sorts whole objects
  rather than faces, so overlapping bars or surfaces can be drawn in the wrong order; the 2D
  panel beside them is exact.
- Trees render with Canvas 2D (comfortable to ~2 × 10⁴ tips). phyloXML import, a WebGL tree
  for > 10⁵ tips, synteny/dot plots and full-height sequence logos are not built.
- The anatomy view has no in-browser PNG button; its static export shows region values as
  bars, not the SVG.
- The tiled heatmap has no static export.
- `Unclassified …` groups get distinct grey shades in composition views, which are harder
  to tell apart than the categorical palette when there are many of them.

### Interactive

- The notebook widget has been tested against a simulated widget model, not yet inside a real
  JupyterLab, Notebook 7 or VS Code frontend.
- Bookmarks saved in a standalone page live in that browser's `localStorage` until exported.
- The `@viromosaic/*` JavaScript packages are not yet published to npm.

### Statistics

- Virus set enrichment: the curated pathogen / commensal lists are family level and coarse (most
  members of some pathogen-containing families never infect people; Retroviridae hits are often
  endogenous). Permutation p-values cannot go below about 2 / `n_perm`, and with few samples per
  group the number of distinct relabellings caps them further (a warning says so). Covariates
  are handled only by stratified permutation (`strata=`), not by regression.
- Associations are pairwise correlations (Spearman/Pearson) with FDR control; no covariates,
  random effects or compositional models. PERMANOVA is one-way without strata. Correlations are
  not causal.
- `vm.report.create` computes missing analyses with default parameters (see
  [Reports](interactive/explorer.md#reports)).
