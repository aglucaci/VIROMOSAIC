# Data model

A VIROMOSAIC dataset is one [`MosaicData`](../api/data.md#viromosaic.data.mosaic.MosaicData)
object. It holds tables about *entities* (samples, participants, viral features) and any
number of *modalities* (measurement matrices), plus derived results.

```text
MosaicData
├── samples          DataFrame, index sample_id       (sample metadata)
├── participants     DataFrame, index participant_id  (joined to samples via samples.participant_id)
├── features         DataFrame, index feature_id      (viral catalog: taxonomy ranks, length, quality, host, ...)
├── modalities       {name: Modality}                 (viral_dna, viral_rna, proteomics, ...)
├── default_modality name used when modality= is omitted
├── embeddings       {name: DataFrame}                (pcoa, pca, umap, imported)
├── distances        {name: DataFrame}                (sample × sample)
├── associations     {key: DataFrame}                 (results of vm.stats.association)
├── phylogenies      {name: Newick string}            (data.tree() parses one)
├── genomes, annotations, alignments, variants, coverage, selection   (genomics, v0.4)
├── selections       {name: Selection}                (saved selections / bookmarks)
├── provenance       Provenance                        (append-only log)
└── uns              dict                              (free-form; e.g. uns["synthetic"])
```

Every component except at least one modality is optional, and functions degrade when
something is absent (no taxonomy → no composition view; no `participant_id`/`timepoint` → no
longitudinal views).

## Modality

A [`Modality`](../api/data.md#viromosaic.data.modality.Modality) is an **assays × features**
matrix with:

- named **layers** (`raw` plus derived ones such as `relative_abundance` or `clr`), stored
  as `scipy.sparse` CSR matrices;
- a sparse **states** matrix with one observation-state code per cell;
- `feature_type` (`viral_population`, `votu`, `viral_contig`, `virus` and `viral_cluster`
  count as viral; anything else, e.g. `protein`, is not) and `measurement`
  (`read_count`, `log2_intensity`, ...);
- a **`sample_map`** from assay id to biological `sample_id`;
- `var`, per-feature metadata for non-viral modalities (viral features use the shared
  `data.features` catalog).

```python
import viromosaic as vm

data = vm.datasets.synthetic(n_participants=12, n_features=150, seed=1)
mod = data.modality("proteomics")
print(mod)
print(mod.sample_map.head(3))
print(mod.state_counts())
```

Only *viral* modalities register their features in `data.features`; which modality becomes
the default is the first viral one added (or `make_default=True`).

## Observation states

Cells whose state is not `OBSERVED` store no value; their stored value is meaningless and
must not be read as zero.

| Code | `ObsState` | Meaning | Default input tokens (case-insensitive) |
|---|---|---|---|
| 0 | `OBSERVED` | a value was recorded, *including an observed zero* | any number |
| 1 | `MISSING` | NA, measurement unavailable | empty cell, `NA`, `N/A`, `NaN`, `null`, `None` |
| 2 | `BELOW_DETECTION` | measured, but below the detection threshold | `<LOD`, `<DL`, `BDL`, `below_detection` |
| 3 | `NOT_ASSAYED` | the sample was never evaluated in this modality | `not_assayed`, `notassayed` |
| 4 | `FILTERED` | excluded by a defined analytical criterion | `filtered` |

A sample with no assay at all in a modality is reported as `NOT_ASSAYED` when the modality
is aligned to samples. Any other non-numeric token raises an error unless you declare it
with `na_tokens=` (see [Generic tables](../importing/tables.md#missing-and-below-detection-tokens)).

How the states are used:

- **Prevalence** = detected / *observed* assays (`vm.tl.prevalence`, `vm.pp.filter_features`).
- **Alpha diversity** uses observed cells and records `n_nonobserved` per sample.
- **Beta diversity** compares each pair over features observed in both samples.
- **Associations** use pairwise-complete observations.
- **Figures** draw non-observed cells in distinct colours/markers, and Methods panels
  report the counts.
- `vm.pp.detection_threshold` converts observed values below a threshold (or below a
  breadth-of-coverage cut-off) to `BELOW_DETECTION`.

```python
dense, states = mod.to_samples(data.samples.index)   # NaN where not observed
print(dense.shape, {vm.ObsState(s).name: int((states == s).sum()) for s in range(5)})
```

## Assays, samples and replicates

Rows of a modality are assays. The `sample_map` says which biological sample each assay
measured, so one study can combine sequencing libraries and mass-spectrometry runs with
different ids:

```python
import pandas as pd

runs = pd.DataFrame({"PROT_A": [10.1, 10.4, 9.8], "PROT_B": [7.2, "NA", 7.9]},
                    index=["MS0001", "MS0002", "MS0003"])
sample_map = {"MS0001": "P001_gut_V1", "MS0002": "P001_gut_V1", "MS0003": "P001_gut_V2"}
data.add_modality("demo_proteomics", runs, feature_type="protein", measurement="log2_intensity",
                  sample_map=sample_map, orientation="samples_by_features")
A = data.modality("demo_proteomics").aligned(["P001_gut_V1", "P001_gut_V2", "P001_gut_V3"])
print(A.to_dense())
```

When modalities are aligned to samples (`Modality.aligned`, which every analysis uses):

- **Technical replicates** (several assays for one sample) are averaged over their
  *observed* values. A cell is non-observed only if every replicate is; it then takes the
  lowest state code among them. Above, `PROT_B` for `P001_gut_V1` is 7.2 (the `NA` replicate
  is ignored), not 3.6.
- A sample with no assay is flagged in `Aligned.assayed` and reads as `NOT_ASSAYED`
  (`P001_gut_V3` above).
- `sample_map` may be a dict, a Series or a table file; for files the assay column is
  `assay_id`/`run_id`/`library_id` (else the first column) and the sample column
  `sample_id` (else the second).

## `Aligned`

[`Aligned`](../api/data.md#viromosaic.data.modality.Aligned) is the sparse samples ×
features view returned by `Modality.aligned(sample_ids, layer)`: `X` holds values at
observed cells, `S` the non-zero state codes, `assayed` a boolean per sample. It never
densifies; `to_dense()` does, returning values (NaN where not observed) and the state array.

## Resolving sample-level values

Many views accept a "key" for colour or axes. `data.get_sample_values(key)` resolves it, in
order, to: a sample or participant metadata column; an embedding axis (`"pcoa:1"`); a
feature of any modality (`"proteomics:PROT003"`), or a bare feature id of the default
modality.

```python
vm.tl.alpha_diversity(data)
print(data.get_sample_values("shannon").head(3))
print(data.get_sample_values("proteomics:PROT003").head(3))
```

## Subsetting and queries

```python
gut = data.query_samples("site == 'gut' and timepoint >= 2")   # pandas query over obs_table()
small = data.subset(features=data.modality().var_names[:50])
print(gut.n_samples, small.modality().shape)
```

`query_samples` evaluates a pandas query over `data.obs_table()` (sample metadata joined
with participant metadata; clashing participant columns are prefixed `participant_`).
Subsetting copies the dataset and records a provenance step.
