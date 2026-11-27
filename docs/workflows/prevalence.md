# Which viruses are most prevalent?

**Prevalence** here is the fraction of *observed* assays in which a feature was detected
(value > 0). Cells that are missing, below detection or not assayed are excluded from the
denominator rather than counted as absences. Each estimate comes with a Wilson score
interval, and with the number of observations it rests on.

## Example

```python
import viromosaic as vm

data = vm.datasets.synthetic(seed=0)
P = vm.tl.prevalence(data, groupby="site")          # long table: one row per feature × group
top = (P[P["group"] == "gut"]
       .sort_values("prevalence", ascending=False)
       .head(5)[["feature_id", "n_detected", "n_observed", "prevalence", "ci_low", "ci_high"]])
print(top.to_string(index=False))
```

```text
feature_id  n_detected  n_observed  prevalence   ci_low  ci_high
vOTU_00039         109       115.0    0.947826 0.890829 0.975871
vOTU_00273         109       115.0    0.947826 0.890829 0.975871
vOTU_00560         107       114.0    0.938596 0.878657 0.969941
vOTU_00331         107       115.0    0.930435 0.868711 0.964331
vOTU_00417         106       114.0    0.929825 0.867611 0.964015
```

Columns of `vm.tl.prevalence`: `feature_id`, `group` (`"all"` without `groupby`),
`n_observed`, `n_detected`, `prevalence`, `ci_low`, `ci_high`,
`mean_abundance_detected` (mean over observed cells where detected) and
`n_nonobserved`.

The prevalence view plots prevalence against mean abundance when detected, one point per
feature (coloured by family by default), which separates a widespread core from rare but
locally abundant populations:

```python
fig = vm.pl.prevalence(data, groupby="site", group="gut")
fig.save("prevalence_gut.png", dpi=110)
```

![Prevalence vs. mean abundance when detected, gut samples](../assets/figures/prevalence_gut.png)

*Synthetic data. Each point is a vOTU; hover in the HTML version shows "n detected / observed" and the CI.*

Rank–abundance curves show how dominated each group is by a few populations:

```python
vm.pp.normalize(data, method="relative_abundance")
vm.pl.rank_abundance(data, groupby="site").save("rank_abundance.png", dpi=110)
```

![Rank–abundance by site](../assets/figures/rank_abundance.png)

*Synthetic data.*

To keep only features above a prevalence threshold for downstream work:

```python
removed = vm.pp.filter_features(data, min_prevalence=0.10)   # or min_samples=, min_total=, ...
print(f"{len(removed)} features removed; recorded in data.uns['filtered_features'] and provenance")
```

## Interpretation caveats

- Prevalence depends on sequencing depth and on the detection rule. Two groups sequenced
  to different depths can differ in prevalence for purely technical reasons; check
  [Sequencing depth & QC](depth.md).
- A low `n_observed` gives wide intervals; compare `ci_low`/`ci_high`, not only the point
  estimate.
- With `pp.detection_threshold` (or CoverM `min_covered_fraction`), weak detections become
  `BELOW_DETECTION` and leave the denominator; prevalence then means "confidently detected
  among confidently assessed".
- `filter_features` removes features from the modality; the removed ids are kept in
  `data.uns["filtered_features"]`.
