# VIROMOSAIC

**Scalable and interpretable visual analytics for viral metagenomics and metatranscriptomics.**

VIROMOSAIC takes the output of any viral discovery pipeline (an abundance matrix plus whatever
metadata you have), attaches arbitrary extra data layers, and produces linked, interactive
views and publication figures. It does not depend on any particular upstream pipeline.

> Status: **0.2.0.dev0, pre-alpha.** The Python core, data model, analyses, static export,
> linked HTML explorer, reports and CLI work and are tested. Several parts of the design are
> not built yet; see [ROADMAP.md](ROADMAP.md).

## Install (from source)

```bash
pip install -e ".[dev]"          # core: numpy, scipy, pandas, matplotlib
pip install -e ".[parquet,umap]" # optional: Parquet tables in workspaces, UMAP
pip install -e ".[notebook]"     # optional: Jupyter widget (anywidget)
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
| `vm.read`, `vm.io` | generic CSV/TSV/Excel/Parquet, FASTA, GFF3 and Newick readers; `.vmz` workspaces (zip or directory) |
| `vm.MosaicData` | samples, participants, features, modalities, embeddings, distances, phylogenies, associations, selections, provenance |
| `vm.pp` | `filter_features`, `normalize` (relative abundance, CPM, TPM, log1p, CLR), `detection_threshold` |
| `vm.tl` | alpha and beta diversity (pairwise-complete when cells are missing), PCoA, PCA, UMAP, prevalence with Wilson CIs, exact rarefaction, accumulation, feature sets / intersections, `block_summary` |
| `vm.stats` | Spearman/Pearson associations with n, CI, BH/Bonferroni q; group comparisons; PERMANOVA |
| `vm.pl` | `heatmap`, `embedding`, `scatter`, `composition`, `diversity`, `prevalence`, `rank_abundance`, `rarefaction`, `accumulation`, `upset`, `beta_matrix`, `modality_comparison`, `associations`, `custom` |
| `vm.widgets` | `Explorer` Jupyter widget (anywidget) with two-way selection, filter and bookmark sync |
| `vm.Dashboard`, `vm.explore` | linked multi-view pages; optional loopback HTTP server |
| `vm.report` | single-file interactive HTML report with methods, software versions and checksums |
| `vm.plugins` | register visualizations (Python builder + JS renderer + static renderer) and data adapters |
| `schemas/` | JSON Schemas for the visualization spec and the workspace manifest |

CLI: `viromosaic init | import | validate | info | explore | serve | report | export | demo`
(run `viromosaic <cmd> -h`). Commands exit non-zero on failure, so they work in
Snakemake/Nextflow rules.

## Testing

```bash
python -m pytest
```

## Known limitations (0.1)

- Rendering uses Canvas 2D, not WebGL. It is smooth up to roughly 10⁵ scatter points and a few
  million heatmap cells; WebGL/deck.gl layers and tiled data are planned.
- Analyses convert matrices to dense arrays internally. Storage is sparse, but
  10⁴ samples × 10⁵ features will not fit in memory yet.
- HTML outputs embed their data. Do not share them for controlled-access datasets.
  `serve` binds to 127.0.0.1 by default and warns if you bind elsewhere.
- No phylogeny, genome, spatial or temporal views yet.
- The notebook widget has been tested against a simulated widget model, not yet inside a
  real JupyterLab/VS Code frontend.

## License

MIT (see [LICENSE](LICENSE)).
