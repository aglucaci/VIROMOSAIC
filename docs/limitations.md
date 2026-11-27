# Benchmarks & limitations

## Benchmarks

Benchmark code lives in
[`benchmarks/`](https://github.com/aglucaci/VIROMOSAIC/tree/main/benchmarks).

**Core scalability** (`benchmarks/scale.py`). As reported in the README:
`python benchmarks/scale.py 10000 100000 0.005` on a laptop builds a synthetic matrix of
**10,000 samples × 100,000 features** (2.2 M non-zero cells; 8 GB if it were dense). All 15
benchmarked operations — validation, `state_counts`, alpha diversity, prevalence by group,
relative-abundance normalisation, aggregation to family, composition, heatmap of the top 200
features, full multiscale heatmap, accumulation (20 permutations), UpSet, rank–abundance,
Jaccard on 2,000 samples, sparse PCA and feature filtering — finished in **under 1 s each,
with 0.9 GB peak memory** (process-wide peak RSS).

```bash
python benchmarks/scale.py 10000 100000 0.005    # samples, features, density
```

The script prints wall time and peak resident memory per step. Peak RSS is process-wide, so
it only increases through the run. Timings depend on hardware; re-run it on yours.

**Benchmark suite.** For 1.0 a broader suite is being added (`python -m benchmarks
[--quick]`, results in
[`benchmarks/RESULTS.md`](https://github.com/aglucaci/VIROMOSAIC/blob/main/benchmarks/RESULTS.md)
with the machine, library versions and raw JSON): scaling with dataset size, loading time per
input format, how much information block aggregation preserves, Python ↔ browser
reproducibility, and a browser rendering harness (`benchmarks/rendering/`). Refer to that file
for its measured numbers rather than to this page.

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
  observed. `read_h5mu` currently also registers non-sample assay ids as extra samples
  ([known issue](importing/anndata.md#mudata-round-trip)).

### Views

- Trees render with Canvas 2D (comfortable to ~2 × 10⁴ tips). phyloXML import, a WebGL tree
  for > 10⁵ tips, synteny/dot plots and full-height sequence logos are not built.
- The anatomy view has no in-browser PNG button; its static export shows region values as
  bars, not the SVG.
- The tiled heatmap has no static export.
- All `Unclassified …` taxa share one colour in composition views.

### Interactive

- The notebook widget has been tested against a simulated widget model, not yet inside a real
  JupyterLab, Notebook 7 or VS Code frontend.
- Bookmarks saved in a standalone page live in that browser's `localStorage` until exported.
- The `@viromosaic/*` JavaScript packages are not yet published to npm.

### Statistics

- Associations are pairwise correlations (Spearman/Pearson) with FDR control; no covariates,
  random effects or compositional models. PERMANOVA is one-way without strata. Correlations are
  not causal.
- `vm.report.create` computes missing analyses with default parameters (see
  [Reports](interactive/explorer.md#reports)).
