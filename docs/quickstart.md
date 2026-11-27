# Quickstart

This page walks through the whole flow on **synthetic data**: build a dataset, validate it,
normalise, compute diversity, draw figures, open the linked explorer, write a report and
save a workspace. Every block runs as written (in order, in one Python session) and
writes its outputs to the current directory.

## 1. Load data

`vm.datasets.synthetic()` builds a longitudinal, multi-site virome with viral DNA, viral
RNA and proteomics layers. Structure is planted on purpose (site-specific communities, a
cohort effect, a few proteins that track specific viruses, sporadic `NA` and `<LOD` cells,
RNA not assayed for one site on the last visit, about 4% of planned visits never sampled),
so the figures have something to show. It is marked as synthetic in `data.uns["synthetic"]`.

```python
import viromosaic as vm

data = vm.datasets.synthetic(seed=0)
print(data)
```

```text
MosaicData: 343 samples, 600 viral features, 40 participants
 * viral_dna: 343 assays × 600 viral_population (read_count); layers=['raw']
   viral_rna: 305 assays × 600 viral_population (read_count); layers=['raw']
   proteomics: 343 assays × 40 protein (log2_intensity); layers=['raw']
   phylogenies: vOTU_tree
   taxonomy ranks: realm, class, order, family
   sample metadata: participant_id, site, timepoint, visit_id, collection_date, batch_id, sequencing_depth, latitude, longitude
```

The `*` marks the default modality, used whenever a function's `modality=` is omitted.
With your own files, the equivalent is `vm.read(...)`; see [Generic tables](importing/tables.md).

## 2. Validate

```python
report = data.validate()
print(report)
assert report.ok
```

```text
ValidationReport: OK (0 errors, 2 warnings)
  WARNING [viral_dna] 6 features never detected
  WARNING [viral_rna] 36 features never detected
  info    [viral_dna] non-observed cells: {'missing': 394, 'below_detection': 2311}
  info    [viral_dna] 343 assays × 600 features, density 19.703%
  info    [viral_rna] 38 samples have no assay in this modality (treated as NOT_ASSAYED)
  ...
```

Validation checks ids across tables, count-type values, coordinate ranges, phylogeny tips
and embeddings, and reports how many cells are in each non-observed state.
`data.validate(strict=True)` raises instead of returning a failed report.

## 3. Filter and normalise

Preprocessing never overwrites raw values: normalisation writes a *new layer*, and filters
record what they removed.

```python
removed = vm.pp.filter_features(data, min_prevalence=0.02)   # detected / observed assays
print(len(removed), "features removed")
layer = vm.pp.normalize(data, method="relative_abundance")
print(data.modality().layers.keys())
```

`min_prevalence` counts a feature's detections over the assays where it was *observed*;
missing, below-detection and not-assayed cells are not counted as absences.

## 4. Diversity and ordination

```python
alpha = vm.tl.alpha_diversity(data)            # columns written into data.samples
print(alpha.head(3))
key = vm.tl.beta_diversity(data, metric="braycurtis")
vm.tl.pcoa(data, distance=key)
print(vm.stats.permanova(data, groupby="site", permutations=199))
```

`alpha_diversity` adds `richness`, `shannon`, `simpson` and `n_nonobserved` to
`data.samples` (for a non-default modality the columns are prefixed, e.g.
`viral_rna_shannon`). When some cells are not observed, Bray–Curtis is computed for each
pair over the features observed in *both* samples.

## 5. Figures

Every `vm.pl` function returns a `Figure`. Save it by extension: `.html` (interactive),
`.json` (spec + data), `.png`/`.svg`/`.pdf` (static, via matplotlib).

```python
fig = vm.pl.embedding(data, basis="pcoa", color="site")
fig.save("quickstart_pcoa.png", dpi=110)
fig.save("quickstart_pcoa.html")

vm.pl.composition(data, rank="family", groupby="site").save("quickstart_composition.png", dpi=110)
vm.pl.heatmap(data, groupby="site", top_features=60).save("quickstart_heatmap.svg")
print(fig.python_code())
```

![PCoA of synthetic samples coloured by site](assets/figures/quickstart_pcoa.png)

*Synthetic data. PCoA of Bray–Curtis dissimilarities on relative abundance.*

![Family composition by site](assets/figures/quickstart_composition.png)

*Synthetic data. Unclassified features are shown as "Unclassified &lt;deepest ancestor&gt;", never merged into "Other".*

`fig.python_code()` returns the call that reproduces the figure (shown in its Methods
panel), here:

```text
vm.pl.embedding(
    data,
    basis='pcoa',
    color='site',
    components=[1, 2],
    cmap='viridis',
    height=480
)
```

## 6. Explore interactively

`vm.explore` writes one self-contained HTML page with linked default views (embedding,
diversity, composition, prevalence, UpSet, heatmap, and associations if any) and opens it
in your browser. Selecting samples in one view highlights them in all others.

```python
page = vm.explore(data, groupby="site", output="explorer.html", open_browser=False)
print(page)
```

In Jupyter use [`vm.widgets.Explorer`](interactive/notebook.md); for datasets too large to
embed, use [`vm.serve`](interactive/server.md).

## 7. Report

A single-file interactive report with numbered figures, captions, and a Methods section
listing every provenance step, software versions and input checksums:

```python
vm.report.create(data, output="report.html", groupby="site")
```

## 8. Save the workspace

```python
data.write("study.vmz")
again = vm.read_workspace("study.vmz")      # or vm.read("study.vmz")
print(again.modality().layers.keys(), len(again.provenance), "provenance steps")
```

A `.vmz` is a zip (or, for any other path, a directory) of open formats; see
[The .vmz workspace](importing/workspace.md).

## The same from the command line

```bash
viromosaic demo -o demo.vmz
viromosaic validate demo.vmz
viromosaic export demo.vmz --view composition --groupby site --format png --dpi 110 -o composition.png
viromosaic report demo.vmz -o report.html
viromosaic explore demo.vmz --no-browser -o explorer.html
```

See the [CLI reference](cli.md) for every option.
