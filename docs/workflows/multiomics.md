# Are viruses associated with proteins?

`vm.stats.association` correlates every feature of one modality with every feature of
another, matching assays to biological samples through each modality's `sample_map`. It
reports, per pair: Spearman (default) or Pearson `r`, the number of samples `n` actually
used, a p-value, a Fisher-z confidence interval and a multiple-testing-adjusted q-value
(Benjamini–Hochberg by default, or Bonferroni).

## Example

In the synthetic data, eight proteins were made to track the eight most prevalent vOTUs.
Proteomics runs (`MS0000`, ...) are mapped to samples by a `sample_map`, and about 3% of
protein values are `NA`.

```python
import viromosaic as vm

data = vm.datasets.synthetic(seed=0)
vm.pp.normalize(data, method="relative_abundance")
res = vm.stats.association(data, x_modality="viral_dna", y_modality="proteomics",
                           x_layer="relative_abundance", method="spearman",
                           adjust="fdr_bh", min_pairs=30)
print(res.attrs["key"], len(res), "tests")
print(res.head(5)[["x_feature", "y_feature", "r", "n", "ci_low", "ci_high", "qvalue"]].to_string(index=False))
```

Results are stored in `data.associations[key]` (key `"viral_dna__proteomics__spearman"`
unless `key_added=` is given), saved with the workspace, and the explorer shows them.

```python
fig = vm.pl.associations(data, max_qvalue=0.05, min_effect_size=0.3)
fig.save("associations_volcano.png", dpi=110)
```

![Volcano plot of vOTU–protein correlations](../assets/figures/associations_volcano.png)

*Synthetic data. Effect size (r) against −log10 q; pairs with q ≤ 0.05 and |r| ≥ 0.3 are coloured by sign.*

Check the recovered pairs against the planted ones (only possible with synthetic data):

```python
truth = {tuple(p) for p in data.uns["synthetic_truth"]["protein_virus_pairs"]}
hits = res[(res["qvalue"] <= 0.05) & (res["r"].abs() >= 0.3)]
found = {(y, x) for x, y in zip(hits["x_feature"], hits["y_feature"])}
print(f"{len(truth & found)} of {len(truth)} planted pairs recovered; {len(found - truth)} other pairs pass")
```

Inspect one pair at the sample level, coloured by site:

```python
x, y = res.iloc[0][["x_feature", "y_feature"]]
fig = vm.pl.scatter(data, x=f"viral_dna:{x}", y=f"proteomics:{y}", color="site")
fig.save("association_pair.png", dpi=110)
```

![One vOTU–protein pair, sample level](../assets/figures/association_pair.png)

*Synthetic data. Samples with a non-observed value in either modality are not plotted.*

Any modality can also colour an ordination, e.g. `vm.pl.embedding(data, basis="pcoa",
color="proteomics:PROT003")` (see [resolving sample-level values](../concepts/data-model.md#resolving-sample-level-values)).

## How missing data are handled

- Each pair uses **pairwise-complete observations**: samples observed in both features.
  When missingness patterns differ between pairs, ranks are recomputed per pair, so Spearman
  is exact.
- Pairs with fewer than `min_pairs` complete samples are not tested (and not counted in the
  multiple-testing correction).
- Restrict the search space with `x_features=` / `y_features=`. The `y` modality is held
  dense in memory and must fit under `max_dense_cells`; the `x` modality is processed one
  feature at a time.

## Interpretation caveats

- **Correlation, not causation.** The view says it: compositional effects, repeated measures
  and confounders are not modelled. Here, three visits and three sites per participant are
  treated as independent samples, which makes p-values optimistic.
- **Compositionality.** Relative abundances sum to one per sample; consider a CLR layer
  (`vm.pp.normalize(data, method="clr")`, then `x_layer="clr"`) for viral features.
- **Multiple testing.** q-values control the false discovery rate over the tests actually
  run; the number of tests is recorded in provenance.
- **Effect size matters.** With hundreds of samples, small |r| can be "significant";
  use `min_effect_size` in the view and report CIs.
