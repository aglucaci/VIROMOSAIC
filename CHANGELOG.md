# Changelog

All notable changes. The format follows [Keep a Changelog](https://keepachangelog.com); versions
follow [semantic versioning](https://semver.org) from 1.0.0. See [API_STABILITY.md](API_STABILITY.md).

## [1.0.0] — unreleased (`1.0.0.dev0`)

### Added
- API stability policy, `__all__` declared for every public module, and a public-API snapshot
  enforced by `tests/test_api_stability.py` (`scripts/api_snapshot.py`).
- `viromosaic._compat.deprecated` / `renamed_kwarg` (`VIROMOSAICDeprecationWarning`).
- Plugin discovery through the `viromosaic.plugins` entry-point group; a plugin that fails to load
  is isolated.
- `Figure.validate()` against the bundled visualization JSON Schema; `load_schema()`.
- Benchmark suite (`python -m benchmarks`): scaling, loading, aggregation information preservation,
  Python↔browser reproducibility, plus a browser rendering harness (`benchmarks/rendering/`).
- Documentation site (MkDocs) organised by research question; CI for tests, JS, docs, wheel and
  benchmark smoke runs.

### Changed
- `vm.pl.heatmap(dense_limit=)` → `max_dense_cells=` (old name deprecated, removed in 2.0).
- Interactive colour maps now use 64-stop tables sampled from matplotlib; browser and static
  exports agree to within 2.2/255 (was 15.7/255 with 10-stop interpolation).
- Wide delimited matrices load through a chunked, typed parser that builds sparse matrices
  directly. A 2,000 × 20,000 TSV (80 MB) loads in ~11 s with bounded memory; the earlier parser
  held every cell as a Python string. Files containing tokens such as `<LOD` still use the exact
  parser.
- Workspaces with a newer major format version are refused with a clear message.

### Fixed
- `vm.pl.modality_comparison` no longer drops pairs detected in only one modality. Their zero
  has no place on a log axis, so every renderer (Canvas, WebGL, static) now draws them on a
  'not detected' line (`x_floor` / `y_floor` in the payload) and the notes count them. In a
  capture-vs-shotgun example this was 60% of the points. The RNA/DNA caveat is shown only for
  RNA vs DNA modalities.
- `@viromosaic/*` packages emitted extensionless ESM imports and could not be imported by Node;
  relative imports now carry `.js`.
- The renderer's payload decoder turned typed arrays passed by JavaScript callers into plain
  objects.

## [0.4.0] — phylogenetics, genomics, time and space
Phylogeny view and `vm.phylo` (Newick/Nexus, rerooting, pruning, layouts); genome browser and
alignment views with HyPhy site selection; VCF, coverage, alignment and HyPhy readers; longitudinal
trajectories and detection timelines with explicit unsampled visits; geographic and SVG anatomy
maps.

## [0.3.0] — scale
Sparse computation throughout (10⁴ × 10⁵ on a laptop), Arrow tile pyramid and FastAPI server,
TypeScript monorepo with deck.gl WebGL views, pipeline adapters (geNomad, CheckV, vConTACT,
CoverM, Kraken2, Bracken) and AnnData/MuData/Zarr I/O.

## [0.2.0] — exploration
In-browser metadata filters with the equivalent `query_samples` call, saved selections and
bookmarks, anywidget notebook explorer, rarefaction/accumulation/UpSet/beta-diversity views.

## [0.1.0] — core
`MosaicData` with observation states, generic I/O and `.vmz` workspaces, preprocessing, diversity,
ordination, associations, linked HTML explorer, reports, CLI.
