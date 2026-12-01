# When is a 3D view worth it?

A third axis helps when it carries information you would otherwise drop: a third embedding
component, a third assay, or time crossed with site. It costs precision. Marks hide behind
each other, perspective changes their apparent size, and a reader cannot read a value off a
3D axis reliably. VIROMOSAIC's 3D views therefore:

- open in a rotatable 3D view, with **XY / XZ / YZ** buttons that switch to exact,
  orthographic 2D projections (no perspective) for reading values;
- show exact values on hover and take part in linked selection like every other view;
- export statically as the 3D view **plus** its readable 2D counterpart (projections,
  a labelled heatmap or a line chart), so a printed figure never relies on the 3D panel alone;
- say in their notes what the 3D form hides.

The first four views use one renderer (`"view": "scene3d"`) that draws points, bars or lines on
Canvas 2D, so pages stay self-contained and work offline. Drag rotates, the wheel zooms and a
double-click resets. Views with points also have a box-select mode that selects what is
inside the box in the current projection.

## Three embedding components

```python
import viromosaic as vm

data = vm.datasets.synthetic(seed=0)
vm.tl.pca(data, n_components=5)
fig = vm.pl.embedding3d(data, basis="pca", components=(1, 2, 3), color="site")
fig.save("embedding3d.html")
fig.save("embedding3d.png", dpi=110)
print(fig.payload["axes"]["z"]["label"])
```

![Samples in PC1-PC3 with the three 2D projections](../assets/figures/3d_embedding3d.png)

*Synthetic data. The axis labels give the variance each component explains; when PC3 explains
little, the 2D [`embedding`](communities.md) is the better figure.*

Above `max_points` (30,000) samples a random subsample is drawn and noted. Canvas 2D sorts
and redraws every point while rotating, so it stays smooth up to a few tens of thousands.

## Three assays at once

`modality_comparison3d` extends [`modality_comparison`](genomes.md) to three modalities that
share feature ids: one point per sample × feature that is observed in all three and positive
in at least one. A zero cannot sit on a log axis, so a pair one assay missed lies on that
axis's dotted *not detected* plane, one decade below its smallest value, and the notes count
them.

```python
import numpy as np
import pandas as pd

rng = np.random.default_rng(0)
ids = [f"S{i:02d}" for i in range(30)]
feats = [f"vOTU_{j:03d}" for j in range(40)]
base = rng.lognormal(0, 1.5, (30, 40)) * (rng.random((30, 40)) < 0.6)
assays = {"shotgun": base,
          "capture": base * rng.lognormal(1, 0.5, base.shape) * (rng.random(base.shape) < 0.9),
          "rna": base * rng.lognormal(0, 1.0, base.shape) * (rng.random(base.shape) < 0.5)}
three = vm.MosaicData(samples=pd.DataFrame(index=pd.Index(ids, name="sample_id")))
for name, X in assays.items():
    three.add_modality(name, pd.DataFrame(X, index=ids, columns=feats), orientation="samples_by_features")
fig = vm.pl.modality_comparison3d(three, x="shotgun", y="capture", z="rna", color=None)
print(fig.spec["notes"][1])
```

![Shotgun, capture and RNA for one point per city × family](../assets/figures/3d_modality_comparison3d.png)

*From `examples/gallery_3d`: synthetic wastewater data with a simulated RNA assay.*

## Time × site

`trajectories3d` draws one ribbon per site over time. Each point summarises the samples at
that site and time: the detection rate (`value="detection"`) or the median or mean of the
observed values (`value="abundance"`). Missing, below-detection and not-assayed samples are
excluded, and a site × time with no observed sample is a **gap**, not a zero. Participants are
pooled, so this is not a within-person trajectory; for that, use
[`trajectories`](persistence.md).

```python
feature = vm.tl.prevalence(data).sort_values("prevalence").iloc[-30]["feature_id"]
fig = vm.pl.trajectories3d(data, feature=feature, time="timepoint", site="site", value="detection")
fig.save("trajectories3d.png", dpi=110)
print([s["name"] for s in fig.payload["series"]])
```

![Detection of one vOTU over visits, one ribbon per body site](../assets/figures/3d_trajectories3d.png)

*With few sites the 2D line chart on the right says the same thing more exactly; the 3D form
helps when there are many sites whose lines would overlap in 2D.*

## Feature × group bars

`prevalence3d` shows the detection rate of each feature in each group as bars. It is the
weakest of the four: bars in front hide bars behind, and comparing heights across depth is
unreliable. The XY button turns it into the exact feature × group grid, and the static export
always includes that grid with the values printed.

```python
fig = vm.pl.prevalence3d(data, groupby="site", top=12)
fig.save("prevalence3d.png", dpi=110)
print(fig.spec["notes"][1])
```

![Detection rate of vertebrate virus families by continent, 3D and 2D](../assets/figures/3d_prevalence3d.png)

*From `examples/gallery_3d`: panel c of the wastewater Fig. 2 redesign as 3D bars, with the
same numbers in the labelled grid that the redesign actually uses.*

## WebGL scenes

Four more views draw lit 3D scenes with deck.gl (WebGL): columns, shaded surfaces, paths and
points. Python computes all the geometry, colours and hover text; the browser only draws it, so
the static export (matplotlib) shows the same scene, next to the exact view from above. In the
browser, drag rotates, shift-drag pans and the wheel zooms; **Top**, **Front** and **Side** switch
to orthographic views for reading values, and **3D** returns. Clicking a mark selects its
samples or features in every linked view.

### Columns over a map

```python
data = vm.datasets.synthetic(seed=0)
vm.datasets.add_synthetic_genomics(data)
feature = vm.tl.prevalence(data).sort_values("prevalence").iloc[-40]["feature_id"]
fig = vm.pl.geo_map3d(data, value=f"detection:{feature}")
fig.save("geo_map3d.html")
print(fig.spec["notes"][2])
```

![Columns over a map, disc = number of samples](../assets/figures/3d_geo_map3d.png)

*From `examples/gallery_3d`: synthetic city coordinates and a graticule passed as `boundaries`.*

Column height and colour are the aggregated value per location (as in
[`geo_map`](where.md)); the grey disc at the base is sized by the number of samples, so a tall
column from one sample is not mistaken for one from fifty. Outlines come only from the GeoJSON
you pass.

### Coverage landscape

```python
fig = vm.pl.coverage3d(data, groupby="site", bins=120)
print(fig.spec["provenance"][2], fig.spec["notes"][-1], sep="\n")
```

![Read depth along one genome for many samples](../assets/figures/3d_coverage3d.png)

*From `examples/gallery_3d`: simulated coverage with a ~3 kb deletion in one in three samples
and dropouts in shallow samples.*

Position along the genome × sample × depth (log10(depth + 1) by default). Valleys are windows
with no reads; samples without any coverage track for the genome are left out and counted in
the notes, not drawn as zero. With `groupby`, groups are separated by an empty row. Depth is not
normalised between samples, so compare shapes along the genome.

### Abundance terrain

```python
vm.tl.pcoa(data)
fig = vm.pl.embedding_terrain(data, feature=feature, basis="pcoa", value="detection")
print([r["label"] for r in fig.spec["provenance"]][:4])
```

![Where a vOTU is detected in community space](../assets/figures/3d_embedding_terrain.png)

The surface is a Gaussian-kernel average of each sample's detection (or observed abundance) over
the embedding plane; the bandwidth is in the provenance. Only observed samples contribute, and
cells with less than `min_support` sample-equivalents of kernel weight are holes rather than
extrapolated values. Samples sit on the surface: orange detected, white not detected, grey not
observed. The surface is descriptive, not a fitted model.

### Phylogeny with tip columns

```python
fig = vm.pl.phylogeny3d(data, value="prevalence")
print(fig.spec["notes"][2])
```

![Circular tree with prevalence columns on the tips](../assets/figures/3d_phylogeny3d.png)

The circular tree lies flat; each tip present in the modality gets a column whose height is its
prevalence (or mean abundance when detected) and whose colour is its family. **Front** gives the
exact prevalence of every tip; for clade selection and annotation tracks use
[`phylogeny`](phylogeny.md).

## Gallery

`python examples/gallery_3d/build.py` writes all eight views as HTML and PNG to
`examples/gallery_3d/output/`, plus `gallery.html` (the four Canvas views, linked) and
`gallery_gpu.html` (the four WebGL views, linked).
