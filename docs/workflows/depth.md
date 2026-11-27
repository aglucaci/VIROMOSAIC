# Are patterns driven by sequencing depth?

Richness, prevalence and "unique" features all grow with sequencing effort. Before
interpreting group differences, check whether depth differs between groups and whether
samples and groups were sequenced deeply enough to level off.

## Depth against diversity

```python
import viromosaic as vm

data = vm.datasets.synthetic(seed=0)
vm.tl.alpha_diversity(data)
print(vm.stats.compare_groups(data, "sequencing_depth", groupby="site"))
fig = vm.pl.scatter(data, x="sequencing_depth", y="richness", color="site", xlog=True)
fig.save("depth_vs_richness.png", dpi=110)
```

![Sequencing depth vs. observed richness](../assets/figures/depth_vs_richness.png)

*Synthetic data. Depth is simulated as log-normal per sample.*

A strong depth–richness trend, or a depth difference between groups, means raw richness
comparisons are confounded by effort.

## Rarefaction curves

`vm.tl.rarefaction` computes the **exact expected richness** when subsampling each sample
to depth *n* (the hypergeometric expectation
E[S_n] = Σᵢ 1 − C(N − Nᵢ, n) / C(N, n)), without random subsampling, from observed integer
counts. Non-observed cells contribute nothing.

```python
curves = vm.tl.rarefaction(data, n_points=20)          # long table: sample_id, depth, richness
print(curves.groupby("sample_id")["depth"].max().describe()[["min", "50%", "max"]])
first_visit = data.query_samples("timepoint == 1")
vm.pl.rarefaction(first_visit, color="site").save("rarefaction_site.png", dpi=110)
```

![Rarefaction curves per sample](../assets/figures/rarefaction_site.png)

*Synthetic data, first visit. Curves that are still rising at their full depth indicate undersampled samples.*

To compare samples at equal effort, read the expected richness at a common depth:

```python
common = int(curves.groupby("sample_id")["depth"].max().quantile(0.1))
at_common = vm.tl.rarefaction(data, depths=[common])
print(common, at_common["richness"].describe()[["mean", "std"]].round(1).to_dict())
```

Samples whose total count is below the requested depth have no row at that depth.

## Accumulation curves (sampling effort across samples)

```python
vm.pl.accumulation(data, groupby="site", permutations=100).save("accumulation_site.png", dpi=110)
```

![Feature accumulation by site](../assets/figures/accumulation_site.png)

*Synthetic data. Mean and 95% band over 100 random sample orders.*

Accumulation shows how many distinct features are detected as samples are added (only
assayed samples count). Groups whose curves have not levelled off are undersampled, and
their "unique" features ([UpSet](unique.md)) are especially unreliable.

## Detection thresholds and QC

Very low counts are often index hopping or mis-mapping. Mark them as below detection rather
than deleting them:

```python
n = vm.pp.detection_threshold(data, min_value=3)
print(n, "cells marked BELOW_DETECTION")
print(data.modality().state_counts())
```

Cells flagged this way leave every denominator (prevalence, diversity, distances) and are
drawn as "below detection". `detection_threshold` also accepts a breadth-of-coverage table
(`covered_fraction=`, `min_covered_fraction=`), which `vm.io.read_coverm(...,
min_covered_fraction=0.7)` applies for you. `vm.pp.filter_features` additionally removes
features by `min_prevalence`, `min_samples`, `min_total`, `min_length` or
`min_completeness`.

The [report](../interactive/explorer.md#reports)'s *Quality control* section collects the
depth–richness scatter, rarefaction curves (count data) and validation warnings.

## Interpretation caveats

- Rarefaction expectations describe the counts as given; they do not correct for
  differences in viral load, extraction yield or host-read depletion.
- Normalisation (`relative_abundance`, `cpm`, `tpm`) changes abundance scales but not
  detection: a feature with zero reads stays undetected at any normalisation.
- For associations with depth-sensitive features, consider including depth in a dedicated
  model outside VIROMOSAIC; `vm.stats` does not adjust for covariates.
