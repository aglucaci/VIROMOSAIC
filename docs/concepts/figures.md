# Figures & the visualization spec

Every `vm.pl` function prepares its data in Python (where the biological bookkeeping lives:
observation states, prevalence denominators, taxonomic labels) and returns a
[`Figure`](../api/pl.md#viromosaic.pl.figure.Figure). A figure is two things:

- **`spec`** — a small declarative description: which view, title, encodings, the
  reproducing call, provenance rows and notes. It follows the JSON Schema
  [`schemas/visualization.schema.json`](https://github.com/aglucaci/VIROMOSAIC/blob/main/schemas/visualization.schema.json).
- **`payload`** — the prepared data the renderer draws (numeric arrays are encoded as
  base64 typed arrays in JSON).

The same spec + payload is rendered three ways: by the dependency-free JavaScript renderer
in HTML pages and notebooks, by the WebGL bundle for very large views, and by matplotlib
for static export. So the interactive and the publication figure come from one object.

```python
import viromosaic as vm

data = vm.datasets.synthetic(n_participants=12, n_features=150, seed=3)
fig = vm.pl.rank_abundance(data, groupby="site")
print(fig)                                   # <viromosaic.Figure view='rank_abundance' ...>
print({k: fig.spec[k] for k in ("schema_version", "view", "title")})
print(sorted(fig.payload)[:6])
```

## Saving and showing

| Call | Output |
|---|---|
| `fig.save("x.html")` | self-contained interactive page (renderer inlined, works offline) |
| `fig.save("x.json")` / `fig.to_json(path, include_data=True)` | spec + payload; `include_data=False` gives the spec only |
| `fig.save("x.png", dpi=300)` (also `.svg`, `.pdf`, `.jpg`, `.tif`) | static figure via matplotlib |
| `fig.to_matplotlib()` | the `matplotlib.figure.Figure`, for further editing |
| `fig.show()` | inline in Jupyter; otherwise writes a temporary HTML file and opens the browser |
| `fig.python_code()` | the `vm.pl` call that reproduces the view |
| `fig.validate()` | problems found when checking `spec` against the visualization JSON Schema (empty list = valid; uses `jsonschema` if installed, otherwise checks required keys) |

```python
print(fig.validate())                        # [] when the spec matches the schema
fig.save("rank_abundance.svg")
fig.save("rank_abundance.json")
mpl = fig.to_matplotlib()
mpl.axes[0].set_xlabel("Rank (edited in matplotlib)")
mpl.savefig("rank_abundance_edited.pdf")
```

Static exports draw every mark as a vector, except heatmap cells, which are embedded as a
raster image (axes, labels and legends stay vector). For aggregated heatmaps,
`fig.save("x.png", agg_stat="max")` (or `"prevalence"`) exports the block maximum (or
detection prevalence) instead of the mean.

## Views and their spec names

The `view` field selects the renderer. Several functions share a renderer:

| Function | `spec["view"]` | Static export |
|---|---|---|
| `heatmap`, `beta_matrix`, `detection_timeline` | `heatmap` | yes |
| `embedding`, `scatter` | `embedding` | yes |
| `prevalence`, `modality_comparison`, `associations` | same as the function name | yes |
| `composition`, `diversity`, `rank_abundance`, `upset`, `trajectories`, `anatomy`, `genome` | same as the function name | yes |
| `rarefaction`, `accumulation` | `lines` | yes |
| `phylogeny` | `tree` | yes |
| `geo_map` | `geomap` | yes |
| `alignment` | `msa` | yes |
| `tiled_heatmap` | `heatmap_tiles` | **no** (needs a running server) |
| `custom(name, ...)` | the plugin's name | only if the plugin registered a static renderer |

## The spec fields

From `schemas/visualization.schema.json` (draft-07); `schema_version` and `view` are
required and extra properties are allowed:

| Field | Meaning |
|---|---|
| `schema_version` | `"1.x"`; currently `"1.0"` |
| `view` | renderer name (table above); plugins may register more |
| `title`, `height` | display title and pixel height |
| `data` | e.g. `modality`, `layer`, `basis`, `rank` |
| `encoding` | e.g. `x`, `y`, `color`, `groupby` |
| `renderer` | `"canvas"` or `"webgl"` (see [Renderers](renderers.md)) |
| `interactions` | `zoom`, `hover`, `selection` booleans |
| `call` | `{function, kwargs}`: the reproducing Python call |
| `provenance` | list of `{label, value}` rows shown in the Methods panel |
| `notes` | interpretation caveats shown with the figure |

The workspace manifest has its own schema,
[`schemas/workspace.schema.json`](https://github.com/aglucaci/VIROMOSAIC/blob/main/schemas/workspace.schema.json)
(see [The .vmz workspace](../importing/workspace.md)). In a wheel, both schemas are
installed as `viromosaic/_schemas/`.

## Colour conventions

- Categorical colours are colour-blind-safe (Okabe–Ito followed by Paul Tol's sets).
- "Other" is mid grey and "Unclassified …" light grey, so they never take a real
  category's colour.
- Non-observed cells use their own colours in heatmaps and timelines and are listed in the
  legend; missing metadata values are drawn in a pale neutral colour.

## Combining figures

```python
dash = vm.Dashboard(data, title="Synthetic virome")
dash.add(vm.pl.diversity(data, metric="richness", groupby="site"))
dash.add(vm.pl.composition(data, rank="family", groupby="site"))
dash.save("dashboard.html")                 # one page, one shared selection
```

`Dashboard.add(fig, position=(row, col))` places figures on a grid (default: two
columns, in insertion order). [`vm.explore`](../interactive/explorer.md) builds such a page
with sensible default views.
