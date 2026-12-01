# VIROMOSAIC

[![CI](https://github.com/aglucaci/VIROMOSAIC/actions/workflows/ci.yml/badge.svg?branch=main)](https://github.com/aglucaci/VIROMOSAIC/actions/workflows/ci.yml)
[![docs](https://github.com/aglucaci/VIROMOSAIC/actions/workflows/docs.yml/badge.svg?branch=main)](https://aglucaci.github.io/VIROMOSAIC/)
[![license](https://img.shields.io/github/license/aglucaci/VIROMOSAIC)](LICENSE)

**Scalable and interpretable visual analytics for viral metagenomics and metatranscriptomics.**

VIROMOSAIC takes the output of any viral discovery pipeline (an abundance matrix plus whatever
metadata you have), attaches arbitrary extra data layers, and produces linked, interactive
views and publication figures. It does not depend on any particular upstream pipeline.

> Status: **1.0.0.dev0, release candidate in preparation.** The Python core, data model, analyses, static export,
> linked HTML explorer, reports and CLI work and are tested. Several parts of the design are
> not built yet; see [ROADMAP.md](ROADMAP.md).

## Install (from source)

```bash
pip install -e ".[dev]"          # core: numpy, scipy, pandas, matplotlib
pip install -e ".[parquet,umap]" # optional: Parquet tables in workspaces, UMAP
pip install -e ".[notebook]"     # optional: Jupyter widget (anywidget)
pip install -e ".[server]"       # optional: FastAPI tile server + Arrow transport
pip install -e ".[anndata]"      # optional: H5AD / H5MU / Zarr
```

No Node.js, no network access and no cloud service are needed. The interactive renderer is a
single dependency-free JavaScript file shipped inside the package.

## Quick start

```python
import viromosaic as vm

data = vm.read(abundance="viral_abundance.tsv",      # samples×features or features×samples (auto-detected)
               samples="sample_metadata.tsv",
               taxonomy="viral_taxonomy.tsv")         # rank columns or a ';'-separated lineage
print(data.validate())

# extra measurement layers; proteomics runs are mapped to biological samples
data.add_modality("viral_rna", "rna_counts.tsv")
data.add_modality("proteomics", "protein_abundance.tsv", feature_type="protein",
                  measurement="log2_intensity", sample_map="proteomics_sample_map.tsv")
data.add_metadata("clinical.tsv", entity="participant", key="participant_id")

vm.pp.filter_features(data, min_prevalence=0.05)
vm.pp.normalize(data, method="relative_abundance")       # new layer; raw is never overwritten
vm.tl.alpha_diversity(data)
vm.tl.beta_diversity(data, metric="braycurtis")
vm.tl.pcoa(data)

fig = vm.pl.heatmap(data, groupby="site", top_features=200)
fig.save("heatmap.svg"); fig.save("heatmap.html")
fig.show()                                               # inline in Jupyter, else browser

vm.pl.embedding(data, basis="pcoa", color="proteomics:PROT042")  # any modality as a colour

res = vm.stats.association(data, x_modality="viral_dna", y_modality="proteomics",
                           x_layer="relative_abundance", adjust="fdr_bh", min_pairs=30)
vm.pl.associations(res)

vm.pl.rarefaction(data, color="site"); vm.pl.accumulation(data, groupby="site")
vm.pl.upset(data, groupby="site", min_samples=2); vm.pl.beta_matrix(data, groupby="site")

vm.explore(data)                                         # linked multi-view explorer
vm.report.create(data, output="report.html")             # interactive, self-documenting report
data.write("study.vmz")
```

Try it without data: `viromosaic demo -o demo.vmz && viromosaic explore demo.vmz`
(`vm.datasets.synthetic()` produces clearly labelled synthetic data with planted structure).

## Pipeline outputs and interchange formats

```python
data = vm.io.read_coverm("coverm_contig.tsv", method="Read Count", min_covered_fraction=0.7)
vm.io.read_genomad("sample_virus_summary.tsv", data)     # lengths, topology, provirus, taxonomy
vm.io.read_checkv("quality_summary.tsv", data)           # completeness, contamination, quality
vm.io.read_vcontact("genome_by_genome_overview.csv", data)
kraken = vm.io.read_kraken2_report("reports/")           # one report per sample, Viruses subtree
data = vm.io.read_h5ad("virome.h5ad")                    # also read_h5mu / read_zarr / write_h5mu
```

Adapter fixtures follow each tool's documented output; please report mismatches with real files.

## Large datasets

Storage and every analysis step stay sparse: nothing densifies the full matrix.
`python benchmarks/scale.py 10000 100000 0.005` on a laptop: 10,000 samples × 100,000 features
(2.2 M non-zero cells; 8 GB if dense). All 15 benchmarked operations (validation, diversity,
prevalence, normalisation, aggregation, heatmaps, UpSet, accumulation, Jaccard, sparse PCA,
filtering) finish in under 1 s each, with 0.9 GB peak memory. Bray-Curtis, Aitchison and CLR are
inherently dense and refuse past a size guard with advice; Jaccard and PCA have sparse paths.

For matrices too big to embed in an HTML file, serve them:

```bash
viromosaic serve study.vmz          # FastAPI on 127.0.0.1:8765 (pip install "viromosaic[server]")
```

The served explorer adds a **tiled heatmap** of the whole matrix. The browser fetches only the
Arrow tiles in view from a multiscale pyramid, and every block keeps mean, max and prevalence.
It is drawn with WebGL (deck.gl), and so are scatters above 20,000 points. Endpoints are listed
in `viromosaic/server.py` and at `/api/docs`.

## JavaScript SDK

`packages/` is an npm-workspaces TypeScript monorepo:
`@viromosaic/core` (selection bus, Arrow client, colour maps), `@viromosaic/charts`
(`ScatterGL`, `TiledHeatmap`) and `@viromosaic/explorer` (`MosaicExplorer`, plus the IIFE bundle
`src/viromosaic/_assets/viromosaic-gl.js` that Python pages load). Users of the Python package
need no Node.js; the bundle is prebuilt.

```js
import { MosaicDataset, MosaicExplorer } from "@viromosaic/explorer";
const dataset = await MosaicDataset.open("http://127.0.0.1:8765");
const explorer = new MosaicExplorer({ container: "#viromosaic", dataset, views: ["embedding", "heatmap"] });
await explorer.render();
explorer.bus.on(b => console.log([...b.samples]));
```

Development: `npm install && npm run build` (type-check, emit `dist/`, rebuild the bundle), `npm test`.

## Evolution, genomes, time and space

```python
data.add_phylogeny("vOTUs.nwk")                       # Newick or Nexus; precomputed, not inferred here
vm.pl.phylogeny(data, groupby="site", root="midpoint", layout="circular")
data.tree().reroot(outgroup=["vOTU_1"]).prune(keep).to_newick()   # vm.phylo.Tree utilities

data.add_genomes("vOTUs.fasta"); data.add_annotations("genes.gff3")
data.add_coverage("S1.bedgraph"); data.add_variants("calls.vcf")
data.add_alignment("capsid_codon.fasta")
data.add_selection("capsid.FEL.json", seqid="vOTU_1", offset=2051, alignment="capsid_codon")
vm.pl.genome(data, feature="vOTU_1")                  # genes by function, GC, coverage, variants, selection
vm.pl.alignment(data)                                 # conservation, information, site selection

vm.pl.trajectories(data, feature="vOTU_7", within="site", groupby="cohort")
vm.pl.detection_timeline(data, within="site")         # detected / not detected / missing / not assayed / not sampled
vm.pl.geo_map(data, value="richness", boundaries="regions.geojson")
vm.pl.anatomy(data, svg="body_map.svg", region="site", value="detection:vOTU_7")
```

- Selecting a clade in the tree selects its viruses in every other view, and the tree shows the
  clade's prevalence per group, predicted hosts and families.
- Longitudinal views draw every expected visit. A visit with no sample, a sample not assayed in
  that modality, and a missing or below-detection measurement are each shown differently, and
  none is shown as zero.
- Several samples per participant and visit (e.g. body sites) must be separated with `within=`
  rather than silently merged.
- Maps and anatomy show where a virus was *detected in samples*, not where it infects.
- No basemap or remote resource is fetched. SVGs pass through an XML allow-list sanitiser:
  no scripts, `foreignObject`, event handlers or `javascript:` URLs. Malformed SVG is refused.

## Exploring: filters, selections, bookmarks, notebooks

Pages built from a dataset (`vm.explore`, `vm.Dashboard`, `vm.report.create`) include:

- **Filter**: build sample filters from metadata (category checkboxes, numeric ranges). Every
  sample-level view updates. Views computed in Python over all samples are badged *not
  filtered*. The page shows the exact equivalent, e.g.
  `data.query_samples("site in ['gut', 'oral'] and sequencing_depth >= 2000000")`.
- **Selections**: click, box, lasso, legend or UpSet-bar selections link across all views.
  **Save** stores a named bookmark (selection + filter) in the browser. **Export** writes
  JSON that `data.load_selection("file.json")` reads, and `data.apply_selection(name)`
  re-applies it.
- **Notebook** (`pip install "viromosaic[notebook]"`):

```python
viewer = vm.widgets.Explorer(data, views=["embedding", "heatmap", "taxonomy", "upset"])
viewer                              # interact
viewer.selection.samples            # selection, back in Python
viewer.select(samples=[...])        # or push one from Python
viewer.subset()                     # filter + selection applied
viewer.save_selection("core")       # also appears in the widget's Saved list
```

## Design principles in the current code

- **Missing is not zero.** Every cell has a state: observed (including observed zeros),
  missing (NA), below detection, not assayed, or filtered. Input tokens such as `NA`, `<LOD`,
  `not_assayed` are kept. Prevalence, diversity, distances and associations all use only
  observed cells, and every figure draws non-observed cells distinctly.
- **Assays are not samples.** Each modality maps assay ids to biological `sample_id`s.
  Technical replicates are averaged, and a sample without an assay is `NOT_ASSAYED`.
- **Unclassified stays visible.** Unclassified features are labelled by their deepest
  classified ancestor (e.g. *Unclassified Caudoviricetes*) and never folded into "Other".
- **Provenance everywhere.** Each operation is logged, with input file checksums. Each figure
  carries a Methods panel (inputs, normalisation, filters, missing-data counts) and the Python
  call that reproduces it.
- **Selections are objects.** Selecting in any view highlights the same samples and features in
  every other view. A selection exports as JSON that `data.load_selection()` reads back, or as
  Python code.
- **Multiscale heatmaps.** Above `max_rows`/`max_cols` the matrix is aggregated into blocks that
  keep *n, mean, sd, min, max, prevalence, zeros, missing* (`vm.tl.block_summary`). The viewer
  can switch the block statistic, so a rare but strongly detected feature is not averaged away.

## Package layout

| Namespace | Contents |
|---|---|
| `vm.read`, `vm.io` | generic CSV/TSV/Excel/Parquet, FASTA, GFF3 and Newick readers; `.vmz` workspaces (zip or directory); geNomad, CheckV, vConTACT, CoverM, Kraken2, Bracken adapters; H5AD/H5MU/Zarr |
| `vm.MosaicData` | samples, participants, features, modalities, embeddings, distances, phylogenies, associations, selections, provenance |
| `vm.pp` | `filter_features`, `normalize` (relative abundance, CPM, TPM, log1p, CLR), `detection_threshold` |
| `vm.tl` | alpha and beta diversity (pairwise-complete when cells are missing), PCoA, PCA, UMAP, prevalence with Wilson CIs, exact rarefaction, accumulation, feature sets / intersections, `block_summary` |
| `vm.stats` | Spearman/Pearson associations with n, CI, BH/Bonferroni q; group comparisons; PERMANOVA |
| `vm.pl` | `heatmap`, `tiled_heatmap`, `embedding`, `scatter`, `composition`, `diversity`, `prevalence`, `rank_abundance`, `rarefaction`, `accumulation`, `upset`, `beta_matrix`, `modality_comparison`, `associations`, `phylogeny`, `genome`, `alignment`, `trajectories`, `detection_timeline`, `geo_map`, `anatomy`, `custom` |
| `vm.server`, `vm.serve` | FastAPI server: Arrow endpoints, tile pyramid (`vm.tiles.TilePyramid`), served explorer |
| `vm.phylo` | Newick/Nexus parsing, rerooting (outgroup, midpoint), pruning, collapsing, ladderising, layouts |
| `vm.io.genomics` | VCF (per-sample AF), bedGraph / samtools depth, FASTA/PHYLIP/Stockholm/NEXUS alignments, HyPhy JSON |
| `vm.widgets` | `Explorer` Jupyter widget (anywidget) with two-way selection, filter and bookmark sync |
| `vm.Dashboard`, `vm.explore` | linked multi-view pages; optional loopback HTTP server |
| `vm.report` | single-file interactive HTML report with methods, software versions and checksums |
| `vm.plugins` | register visualizations (Python builder + JS renderer + static renderer) and data adapters |
| `schemas/` | JSON Schemas for the visualization spec and the workspace manifest |

CLI: `viromosaic init | import | validate | info | explore | serve | report | export | demo`
(run `viromosaic <cmd> -h`). Commands exit non-zero on failure, so they work in
Snakemake/Nextflow rules.

## Testing, stability and benchmarks

```bash
python -m pytest                     # includes the public-API snapshot check
python scripts/api_snapshot.py       # show any change to public names/signatures
python -m benchmarks [--quick]       # scaling, loading, aggregation, reproducibility → benchmarks/RESULTS.md
```

- **API stability.** From 1.0 the public API follows semantic versioning; see
  [API_STABILITY.md](API_STABILITY.md) and [CHANGELOG.md](CHANGELOG.md).
- **Benchmarks** ([benchmarks/RESULTS.md](benchmarks/RESULTS.md)), measured on a laptop:
  - Every core operation on 10⁴ × 10⁵ takes under 1 s.
  - With the plain block mean that typical heatmaps use, 95–100% of rare, strongly detected
    cells are invisible at 2×2 blocks or coarser. VIROMOSAIC's block max and prevalence keep
    100% of them visible at every level.
  - Python ↔ browser transport (base64 arrays, Arrow tiles) is exact.
  - 200/200 random browser filters select the same samples as `data.query_samples`.
  - Per zoom step, the Canvas scatter costs 12.6 ms median at 10⁵ points; WebGL costs about
    0.5 ms up to 10⁶ points.
- **Browser rendering** is measured separately with `benchmarks/rendering/`.

## Known limitations

- Self-contained HTML files embed their data. Above roughly 10⁴ samples, use `viromosaic serve`
  for the tiled heatmap.
- Wide TSV input is the slowest step: an 80 MB matrix takes ~11 s to parse, versus ~0.02 s for
  the same data as a `.vmz` workspace or H5AD. Convert once with `viromosaic import`.
- The first WebGL view on a page takes ~1 s to initialise the GPU context.
- Dense tiles are ~1.3 MB each, which is fine locally but not tuned for remote servers.
- HTML outputs embed their data. Do not share them for controlled-access datasets.
  `serve` binds to 127.0.0.1 by default, has no authentication, and warns if you bind elsewhere.
- HyPhy JSON layouts differ between versions; parsing is checked against hand-written fixtures,
  not yet against a corpus of real outputs.
- Trees render with Canvas 2D (comfortable to ~2×10⁴ tips); the anatomy view's PNG button is not
  available (use the static export, which shows region values).
- The notebook widget has been tested against a simulated widget model, not yet inside a
  real JupyterLab/VS Code frontend.

## License

MIT (see [LICENSE](LICENSE)).
