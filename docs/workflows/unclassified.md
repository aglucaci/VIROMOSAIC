# Which features remain unclassified?

Much of a typical virome has no family- or genus-level classification. VIROMOSAIC keeps
those features visible: at any rank, an unclassified feature is labelled by its **deepest
classified ancestor** (`Unclassified Caudoviricetes`, or just `Unclassified` when nothing is
known). Composition views never fold these labels into "Other"; "Other" only collects
*classified* taxa beyond the `top_n` shown, and the two get different greys.

## Example

```python
import viromosaic as vm

data = vm.datasets.synthetic(seed=0)
labels = data.taxonomy_labels("family")
print(labels.value_counts().head(8))
```

```text
family
Unclassified Caudoviricetes    249
Microviridae                    87
Unclassified                    77
Picornaviridae                  46
Fiersviridae                    40
...
```

How much of the community, per sample, is unclassified at family level:

```python
vm.pp.normalize(data, method="relative_abundance")
fam = data.aggregate("family", layer="relative_abundance")      # samples × taxa, NaN if not observed
unclassified = fam.loc[:, fam.columns.str.startswith("Unclassified")].sum(axis=1, min_count=1)
print(unclassified.groupby(data.samples["site"]).median().round(3))
```

`data.aggregate(rank)` sums a layer within taxa, sparsely until the (small) samples × taxa
result; a sample-taxon cell is NaN when the sample was not assayed or every contributing
cell is non-observed.

```python
fig = vm.pl.composition(data, rank="family", groupby="site", top_n=6)
fig.save("composition_unclassified.png", dpi=110)
```

![Family-level composition by site with unclassified fractions kept visible](../assets/figures/composition_unclassified.png)

*Synthetic data: about 40% of features are Caudoviricetes without family assignment and about 15% have no classification at all, by construction. Every `Unclassified …` label currently gets the same light grey, so adjacent unclassified segments merge visually; the legend still lists them separately and the per-taxon numbers are in `data.aggregate`.*

Unclassified features are first-class elsewhere too: heatmaps at `feature_rank="family"`
have rows for `Unclassified …` labels, and the explorer's search matches them.

## Classification confidence

Taxonomy usually comes from a classifier (e.g. geNomad, or a lineage table). If your
feature catalog has a confidence column (the synthetic data have `taxonomy_confidence`),
use it to colour or filter:

```python
low = data.features.index[data.features["taxonomy_confidence"] < 0.5]
print(len(low), "features with low-confidence classification")
vm.pl.prevalence(data, color="taxonomy_confidence").save("prevalence_confidence.svg")
```

## Interpretation caveats

- "Unclassified" means unclassified *by the tool and database you used*. Different
  classifiers and database versions move features in and out of this category.
- A large unclassified fraction does not, by itself, indicate novelty or contamination;
  check genome quality (e.g. CheckV completeness) for those features.
- Ranks are taken as given; VIROMOSAIC does not reconcile conflicting lineages. Supported
  rank columns are `realm`, `kingdom`, `phylum`, `class`, `order`, `family`, `genus`,
  `species` (see [Generic tables](../importing/tables.md#taxonomy)).
