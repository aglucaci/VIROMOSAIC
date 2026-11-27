# Where are viruses detected?

Two spatial views: a **map** of sampling locations (from `latitude`/`longitude` sample
metadata) and an **anatomy / schematic** view that colours regions of an SVG you supply
(a body map, tissue section or environmental schematic). Both aggregate a sample-level
value per location or region, and both show where a virus was **detected in samples** —
not where it infects or replicates.

## Map

```python
import viromosaic as vm

data = vm.datasets.synthetic(seed=0)
vm.tl.alpha_diversity(data)
feature = vm.tl.prevalence(data).sort_values("prevalence").iloc[-40]["feature_id"]

fig = vm.pl.geo_map(data, value=f"detection:{feature}")   # detection rate per location
fig.save("geo_detection.png", dpi=110)
print(fig.spec["provenance"])
```

![Detection rate of one vOTU per sampling location](../assets/figures/geo_detection.png)

*Synthetic data: three made-up clinic coordinates. Bubble area = number of samples; colour = detection rate.*

`value` accepts any sample-level key (a metadata column, `"richness"`,
`"viral_rna:vOTU_00012"`, an embedding axis) aggregated with `agg` (`"mean"` by default;
any pandas reduction name such as `"median"` or `"max"`), or `"detection:<feature>"` for
the detection rate of a feature of the **default** modality (or
`"detection:<modality>:<feature>"` for another one), where non-observed and
not-assayed samples are excluded from the rate. Locations are grouped by rounded
coordinates, or by a metadata column with `location=`.

Outlines come only from a GeoJSON you pass (`boundaries=` path or dict: Polygon,
MultiPolygon, LineString, MultiLineString). The projection is equirectangular. Nothing is
downloaded:

```python
box = {"type": "FeatureCollection", "features": [{"type": "Feature", "properties": {},
       "geometry": {"type": "Polygon", "coordinates": [[[-80, 35], [10, 35], [10, 60], [-80, 60], [-80, 35]]]}}]}
vm.pl.geo_map(data, value="richness", agg="median", boundaries=box).save("geo_richness.html")
```

## Anatomy or schematic

Element ids in the SVG must match the values of the `region` metadata column (or map them
with `region_ids={"gut": "svg-element-id"}`). Clicking a region selects its samples.

```python
fig = vm.pl.anatomy(data, svg=vm.datasets.BODY_SITES_SVG, region="site", value="richness")
fig.save("anatomy_richness.png", dpi=110)
print(fig.spec["notes"])
```

![Mean richness per body site (static export)](../assets/figures/anatomy_richness.png)

*Synthetic data. The static export draws one bar per region with its aggregated value; the SVG itself (here the illustrative schematic `vm.datasets.BODY_SITES_SVG`) is drawn only in the interactive HTML view.*

`value` is resolved with `data.get_sample_values`, so it can be a metadata column,
diversity column, a feature (`"viral_dna:vOTU_00012"` gives mean abundance) or
`"detection:<feature>"` / `"detection:<modality>:<feature>"` (detection rate per region,
excluding non-observed and not-assayed samples). Regions without a matching SVG
element are listed in the notes.

## Interpretation caveats

- **Detected in, not infects.** Both views state this in their notes. Detection in oral
  samples means viral nucleic acid was sequenced from oral material.
- **Sampling effort differs between locations.** Bubble area shows the number of samples;
  a detection rate from 3 samples is not comparable to one from 300. `n_value` (samples
  with an observed value) is stored per location in the figure payload.
- **SVG input is embedded in the page** after an XML allow-list sanitiser (no scripts,
  `foreignObject`, event handlers or `javascript:` URLs); prefer SVGs you trust
  (see [Privacy & security](../concepts/privacy.md#user-supplied-svg-anatomy-view)).
- The anatomy view's PNG button in the browser is not available, and the static export
  shows region values as bars rather than the SVG.
