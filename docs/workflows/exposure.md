# How do viral populations respond to an exposure?

Trajectory views follow one feature (or one taxon) per participant over time, with an
optional group summary. They are designed for exposure or intervention studies (treated
vs. untreated cohorts, before/after a diet change or antibiotic course), and they keep the
distinction between "not detected", "not measured" and "not sampled" visible at every
visit.

The synthetic dataset has no real exposure; it has two cohorts, **A** and **B**, with a
planted cohort effect on viral occurrence. On this page cohort stands in for an exposure
group.

## Example

```python
import viromosaic as vm

data = vm.datasets.synthetic(seed=0)
gut = data.query_samples("site == 'gut'")
P = vm.tl.prevalence(gut, groupby="cohort").pivot(index="feature_id", columns="group", values="prevalence")
feature = (P["A"] - P["B"]).abs().idxmax()           # largest cohort difference in prevalence
print(feature, P.loc[feature].round(2).to_dict())

vm.pp.normalize(gut, method="relative_abundance")
fig = vm.pl.trajectories(gut, feature=feature, layer="relative_abundance", groupby="cohort")
fig.save("trajectories_cohort.png", dpi=110)
```

![Per-participant trajectories of one vOTU, coloured by cohort](../assets/figures/trajectories_cohort.png)

*Synthetic data, gut samples. One line per participant; the group median and IQR are overlaid.*

Markers distinguish:

- a visit with **no sample** — a gap with an open marker on the axis ("not sampled");
- a sample **not assayed** in this modality — an open grey marker;
- an **observed zero** — a filled marker at zero;
- **missing** and **below-detection** cells — drawn distinctly.

None of these is treated as absence. With `groupby`, the group `summary` (median and IQR over
participants with an observed value at that visit) is overlaid; `summary=None` turns it off.

## A taxon instead of one feature

```python
fig = vm.pl.trajectories(gut, rank="family", taxon="Microviridae", layer="relative_abundance",
                         groupby="cohort")
print(fig.title)
```

Taxon trajectories sum the features of that taxon; a sample is "missing" only when every
contributing cell is non-observed.

## Multiple samples per participant and visit

Without the `site == 'gut'` subset, every participant has three samples per visit. Rather
than average them silently, the view raises an error; pass `within="site"` to draw one series
per participant × site:

```python
fig = vm.pl.trajectories(data, feature=feature, within="site", groupby="cohort")
print(len(fig.payload["series"]), "series")
```

## Quantifying a group difference

The view is descriptive. For a simple per-visit comparison:

```python
for visit in (1, 2, 3):
    sub = gut.query_samples(f"timepoint == {visit}")
    r = vm.stats.compare_groups(sub, f"viral_dna:{feature}", groupby="cohort")
    print(visit, r["test"], round(r["pvalue"], 4), r["n"])
```

## Interpretation caveats

- **Repeated measures.** Visits within a participant are not independent; per-visit tests
  ignore that, and `vm.stats` has no mixed models. Use a dedicated longitudinal model for
  inference.
- **Selection of the feature.** Picking the feature with the largest group difference (as
  above, for illustration) and then testing it is circular; pre-specify features or correct
  for the search.
- **Detection vs. abundance.** A drop to zero may be a drop below the detection limit.
  Check sequencing depth per visit ([Sequencing depth & QC](depth.md)).
- **Exposure is not randomised** in observational cohorts; group differences can reflect
  any covariate correlated with the exposure.
