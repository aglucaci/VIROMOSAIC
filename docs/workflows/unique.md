# Which viruses are unique to a group?

A feature *belongs* to a group if it is detected in at least `min_samples` samples of that
group and at a prevalence (detected / observed) ≥ `min_prevalence`. The UpSet view then
counts **exclusive intersections**: each feature is counted once, under the exact
combination of groups it belongs to. "Unique to gut" therefore means "meets the
membership rule in gut and in no other group".

## Example

```python
import viromosaic as vm

data = vm.datasets.synthetic(seed=0)
membership = vm.tl.feature_sets(data, groupby="site", min_samples=3, min_prevalence=0.05)
inter = vm.tl.intersections(membership)
print(inter[["sets", "degree", "size"]].head(7).to_string(index=False))
gut_only = inter.loc[inter["sets"].map(lambda s: s == ["gut"]), "features"].iloc[0]
print(len(gut_only), "features unique to gut, e.g.", gut_only[:3])
```

`feature_sets` returns a boolean feature × group table; `intersections` returns one row per
combination with `sets`, `degree`, `size` and the member `features`.

```python
fig = vm.pl.upset(data, groupby="site", min_samples=3, min_prevalence=0.05)
fig.save("upset_site.png", dpi=110)
```

![UpSet plot of vOTUs shared between sites](../assets/figures/upset_site.png)

*Synthetic data. In the HTML version, clicking an intersection bar selects its features in every linked view.*

To look at the unique features elsewhere, save them as a selection and subset:

```python
data.save_selection("gut_only", features=gut_only)
gut_view = data.apply_selection("gut_only")
vm.pl.heatmap(gut_view, groupby="site", top_features=40).save("gut_only_heatmap.svg")
```

## Interpretation caveats

- "Unique" means *not meeting the rule elsewhere*, not *absent elsewhere*. A feature
  detected once in skin fails `min_samples=3` there and can still be "gut only". Report the
  thresholds with the result (the figure's Methods panel records them).
- Groups with more samples or deeper sequencing detect more features, and so have more
  "unique" ones. Compare [accumulation curves](depth.md) before reading set sizes as
  biology.
- The view's note says it explicitly: a feature absent from a group may be undetected
  rather than absent; prevalence uses observed assays only.
