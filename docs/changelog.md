# Changelog

The authoritative changelog is
[`CHANGELOG.md`](https://github.com/aglucaci/VIROMOSAIC/blob/main/CHANGELOG.md) in the
repository, and the full history is the
[git log](https://github.com/aglucaci/VIROMOSAIC/commits/main). From 1.0, versions follow
semantic versioning; the policy (what is stable, how deprecations work) is in
[`API_STABILITY.md`](https://github.com/aglucaci/VIROMOSAIC/blob/main/API_STABILITY.md).

Summaries of the development releases so far, from the commit messages:

## 1.0.0 (in preparation, `1.0.0.dev0`)

API stability policy and public-API snapshot test; deprecation helpers; plugin discovery
through entry points; `Figure.validate()`; benchmark suite; this documentation site. See
`CHANGELOG.md` for the full list, including the one renamed argument
(`vm.pl.heatmap(dense_limit=)` → `max_dense_cells=`).

## 0.4 — evolution, genomics, time and space

- `vm.phylo`: Newick/Nexus parsing, outgroup/midpoint rerooting, pruning, collapsing,
  ladderising and rectangular/circular/unrooted layouts; `vm.pl.phylogeny` with annotation
  tracks and clade selection with a clade summary.
- Genomics readers (VCF, bedGraph / `samtools depth`, FASTA/PHYLIP/Stockholm/NEXUS
  alignments, HyPhy JSON); `add_alignment` / `add_variants` / `add_coverage` /
  `add_selection` with workspace persistence; `vm.pl.genome` and `vm.pl.alignment` with
  site-level selection tracks.
- `vm.pl.trajectories` and `detection_timeline` with explicit unsampled visits and
  non-observed states; `within=` refuses silent merging.
- `vm.pl.geo_map` (offline GeoJSON) and `vm.pl.anatomy` (user SVG, scripts removed).
- JS renderers and static exports for all new views; report sections and CLI export
  options; synthetic tree, coordinates, skipped visits and simulated genomics for demos.

## 0.3 — scale

- Sparse computation throughout (`Modality.aligned`, alpha/beta/PCA, prevalence,
  accumulation, rarefaction, normalisation, aggregation, multiscale heatmap, streamed
  associations); dense-only metrics refuse past a size guard. `benchmarks/scale.py`:
  10k × 100k in < 1 s per step, 0.9 GB peak.
- `TilePyramid` with a zoom-independent colour range and the FastAPI server
  (`vm.serve` / `viromosaic serve`) exposing Arrow IPC endpoints.
- TypeScript monorepo: `@viromosaic/core`, `charts` (deck.gl `ScatterGL`, `TiledHeatmap`),
  `explorer` (`MosaicExplorer`) and the prebuilt `viromosaic-gl.js` bundle; automatic WebGL
  above 20k points.
- Adapters for geNomad, CheckV, vConTACT, CoverM, Kraken2, Bracken and H5AD/H5MU/Zarr; fixes to
  `add_taxonomy` erasing ranks and `detection_threshold` leaving values in flagged cells.

## 0.2 — interactive exploration

- In-browser sample filtering from metadata, emitting the equivalent
  `data.query_samples(...)` call; Python-computed views badged *not filtered*.
- Named, persisted selections/bookmarks (selection + filter) with JSON export; `Selection`
  gained `query`/`filter`; `load_selection` accepts lists; new `apply_selection`.
- `vm.widgets.Explorer` (anywidget) with two-way selection, filter and saved-selection sync;
  new `notebook` extra.
- New views: rarefaction (exact expectation), accumulation, UpSet, beta-diversity matrix.

## 0.1 — core

- `MosaicData` with per-cell observation states (observed, missing, below detection, not
  assayed, filtered), assay-to-sample mapping and provenance.
- Generic readers (tables, taxonomy lineages, FASTA, GFF3, Newick) and `.vmz` workspaces.
- Preprocessing into derived layers, diversity, PCoA/PCA/UMAP, prevalence, associations with
  CIs and FDR, PERMANOVA, multiscale block summaries.
- Shared figure spec rendered to interactive HTML (dependency-free canvas renderer with
  coordinated selection) and PNG/SVG/PDF via matplotlib; dashboard/explorer, interactive
  reports, plugin registry, CLI; JSON Schemas and the synthetic dataset.
