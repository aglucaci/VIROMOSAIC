# Which viruses persist over time?

For longitudinal designs (sample metadata with `participant_id` and a time column such as
`timepoint`), the **detection timeline** shows, for each participant × feature, the state
at every expected visit:

| Cell | Meaning |
|---|---|
| detected | observed value > 0 |
| observed, not detected | observed zero |
| below detection | `BELOW_DETECTION` cell |
| missing (NA) | `MISSING` cell |
| not assayed | the sample exists but was not assayed in this modality |
| visit not sampled | no sample for this participant at this visit |

Only "observed, not detected" is evidence of absence at the sequencing depth used; the last
three are explicitly *not*.

## Example

```python
import viromosaic as vm

data = vm.datasets.synthetic(seed=0)
gut = data.query_samples("site == 'gut'")          # one sample per participant-visit
P = vm.tl.prevalence(gut)
intermittent = P[P["prevalence"].between(0.4, 0.6)]["feature_id"].head(6).tolist()
fig = vm.pl.detection_timeline(gut, features=intermittent, groupby="cohort", height=900)
fig.save("timeline_gut.png", dpi=110)
print(fig.spec["provenance"][:3])
```

![Detection timeline for 6 intermittently detected vOTUs in gut samples](../assets/figures/timeline_gut.png)

*Synthetic data: six vOTUs detected in 40–60% of gut samples. Rows are vOTU · participant, grouped by cohort; columns are visits. About 4% of planned visits were never sampled by construction.*

By default the `top` features with the highest overall detection rate (detected / observed
assays) are shown; pass `features=[...]` to choose. `expected_visits=` sets the visit
axis explicitly (default: every value of the time column present in the data), so visits
missing for everyone can still be shown.

## Several samples per participant and visit

If a participant has more than one sample at the same visit (here: three body sites), the
views refuse to merge them silently and raise an error asking for `within=`:

```python
try:
    vm.pl.detection_timeline(data, top=5)
except ValueError as e:
    print(e)

fig = vm.pl.detection_timeline(data, top=5, within="site")   # one series per participant | site
print(len(fig.payload["rows"]), "rows")
```

## A persistence summary in Python

The figure answers "who, when"; a table answers "how often". For example, the fraction of
each participant's observed gut visits in which a feature was detected:

```python
import numpy as np
import pandas as pd

mod = gut.modality()
values, states = mod.to_samples(gut.samples.index)          # NaN where not observed
detected = pd.DataFrame(np.where(states == 0, values > 0, np.nan),
                        index=gut.samples.index, columns=mod.var_names)
per_participant = detected.groupby(gut.samples["participant_id"]).mean()   # NaN-aware
persistence = per_participant.mean().sort_values(ascending=False)
print(persistence.head())
```

## Interpretation caveats

- **Non-detection at one visit is not clearance.** Detection depends on depth and load;
  a single "observed, not detected" between two detections is common for low-abundance
  viruses.
- **Not assayed and not sampled are gaps, not zeros.** The synthetic RNA layer, for
  example, was not assayed for skin on the last visit.
- Persistence comparisons between groups should use the same visit schedule and similar
  sequencing depth.
- See [Exposure response](exposure.md) for abundance trajectories of a single feature or taxon.
