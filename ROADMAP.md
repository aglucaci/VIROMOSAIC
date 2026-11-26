# Roadmap

Estimates are illustrative, not commitments.

## v0.1 — core library (this release, pre-alpha)
- [x] `MosaicData` with per-cell observation states, assay→sample mapping, provenance
- [x] Viral DNA / RNA as separate modalities; arbitrary external modalities and metadata
- [x] Preprocessing (filter, normalise into derived layers), diversity, PCoA/PCA/UMAP, prevalence
- [x] Associations with effect sizes, CIs, n and FDR; PERMANOVA; group tests
- [x] Shared figure spec (JSON Schema) → interactive HTML and PNG/SVG/PDF from one payload
- [x] Heatmap, embedding, composition, diversity, prevalence, rank–abundance, modality comparison, associations
- [x] Coordinated selection, search, undo/redo, export of selections and equivalent Python
- [x] Multiscale block aggregation retaining max/prevalence/missingness
- [x] Interactive HTML reports, `.vmz` workspaces, CLI, plugin registry

## v0.2 — interactive exploration (in progress, 0.2.0.dev0)
- [x] anywidget notebook explorer with two-way selection sync (`viewer.selection.samples`)
- [x] In-browser filtering (metadata queries) emitting `data.query_samples(...)` code
- [x] Named, persisted selections and bookmarks inside the explorer
- [x] UpSet, accumulation and rarefaction curves; beta-diversity matrix view
- [ ] Verify the widget in JupyterLab, Notebook 7 and VS Code (so far tested only against a simulated widget model)

## v0.3 — scale and multimodal (in progress, 0.3.0.dev0)
- [x] TypeScript/Vite monorepo (`packages/core`, `charts`, `explorer`) and `@viromosaic/*` JS SDK
- [x] WebGL (deck.gl) scatter and tiled heatmap layers; Arrow IPC transport
- [x] Sparse computation paths for 10⁴ × 10⁵ matrices (`benchmarks/scale.py`); FastAPI tile server
- [x] H5AD/H5MU/Zarr import; adapters for geNomad, CheckV, vConTACT, CoverM, Kraken2/Bracken
- [ ] Check adapters against real tool outputs (fixtures are hand-written from documented formats;
      vConTACT3 column names in particular are heuristic)
- [ ] Smaller tiles (compressed or sparse Arrow encoding; ~1.3 MB per dense 256² tile today)
- [ ] Publish `@viromosaic/*` to npm; CI building the bundle into the wheel
- [ ] Sparse Bray-Curtis/Aitchison at 10⁴ samples (currently dense with a size guard; Jaccard is sparse)

## v0.4 — genomic and evolutionary (in progress, 0.4.0.dev0)
- [x] Phylogeny view (rectangular/circular/unrooted; clade selection linked to abundance)
- [x] Genome tracks (annotations, coverage, variants, selection), MSA view, HyPhy result import
- [x] Spatial (GeoJSON / custom SVG anatomy) and longitudinal views with explicit missing visits
- [ ] Validate HyPhy parsing against real 2.5.x outputs (FEL/MEME/FUBAR verified against hand-written
      fixtures; SLAC, BUSTED-variants, aBSREL rate classes and RELAX key names are partly assumed)
- [ ] phyloXML import; WebGL tree for >10⁵ tips; synteny and dot plots; sequence logos at full height

## v1.0
- [ ] Stable APIs, documentation site, benchmark suite (rendering, memory, aggregation error)
