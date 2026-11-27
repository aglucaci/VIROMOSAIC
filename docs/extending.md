# Extending

`vm.plugins` lets you add visualizations and data adapters without changing VIROMOSAIC.
A visualization plugin has three parts, of which only the first is required:

1. a **Python payload builder** — prepares the data (this is where the biology lives);
2. a **JavaScript renderer** — `VM.registerView(name, fn)`, for HTML pages and notebooks;
3. a **static renderer** — draws into a matplotlib figure for PNG/SVG/PDF export.

## A visualization plugin

```python
import numpy as np
import viromosaic as vm
from viromosaic.plugins import register_visualization

JS = """
VM.registerView("selection_landscape", ctx => {
  const { fig, wrap } = ctx, p = fig.payload;
  const c = document.createElement("canvas"); wrap.appendChild(c);
  function draw() {
    const W = wrap.clientWidth || 600, H = fig.spec.height || 300;
    c.width = W; c.height = H;
    const g = c.getContext("2d"), n = p.x.length, ymax = Math.max(...p.y, 1);
    g.clearRect(0, 0, W, H); g.fillStyle = "#0072B2";
    for (let i = 0; i < n; i++) {
      const h = (p.y[i] / ymax) * (H - 20);
      g.fillRect((i / n) * W, H - h, Math.max(1, W / n - 1), h);
    }
  }
  return { draw, resize: draw, canvas: () => c, filterable: false };
});
"""

def static(mpl_fig, fig):
    ax = mpl_fig.add_subplot(111)
    ax.bar(fig.payload["x"], fig.payload["y"], width=1.0, color="#0072B2")
    ax.set_xlabel("codon site"); ax.set_ylabel("ω (dN/dS)")

@register_visualization(name="selection_landscape", required_fields=["x", "y"], js=JS, static=static)
def selection_landscape(sites, **kwargs):
    return {"x": sites["site"].to_numpy(), "y": sites["omega"].fillna(0).to_numpy(), **kwargs}

data = vm.datasets.synthetic(n_participants=8, n_features=100, seed=10)
vm.datasets.add_synthetic_genomics(data, n_genomes=1, n_aligned=10, seed=10)
fig = vm.pl.custom("selection_landscape", data.selection["FEL_capsid"]["sites"],
                   title="Site-level ω along the capsid gene (synthetic)", height=300)
fig.save("selection_landscape.html")
fig.save("selection_landscape.png", dpi=110)
print(fig.spec["view"], fig.spec["notes"], vm.plugins.list_plugins()["visualizations"])
```

![A custom plugin view exported statically](assets/figures/selection_landscape.png)

*Simulated FEL-like results. Drawn by the plugin's static renderer.*

How the pieces fit:

- `vm.pl.custom(name, *args, title=None, height=440, **kwargs)` calls the builder and wraps
  its payload in a `Figure` whose `spec["view"]` is the plugin name. If the payload lacks a
  declared `required_fields` entry, a note is added to the spec.
- The JS renderer receives `ctx = {fig, wrap, head, legend, bus}` (the decoded figure,
  the drawing container, the panel header, the legend element and the page's selection bus)
  and returns `{draw, resize, canvas, filterable}`. `canvas()` is used by the PNG button;
  `filterable: false` shows the *not filtered* badge while a sample filter is active. To link
  with other views, call `ctx.bus.set(sampleIds, featureIds, "replace" | "add" | "toggle")`
  and listen with `ctx.bus.on(...)`.
- Every page VIROMOSAIC writes inlines the JS of all registered plugins.
- The static renderer is called as `static(matplotlib_figure, viromosaic_figure)`. Without
  one, static export of the view raises `NotImplementedError`.

## A data adapter

```python
import pandas as pd
from pathlib import Path
from viromosaic.plugins import register_adapter, get_adapter

@register_adapter("my_pipeline")
def read_my_pipeline(path, data=None, **kw):
    """Long-format counts: sample, contig, reads."""
    long = pd.read_csv(path, sep="\t")
    wide = long.pivot(index="sample", columns="contig", values="reads").fillna(0)
    data = data or vm.MosaicData()
    data.add_modality("viral", wide, orientation="samples_by_features")
    return data

Path("counts_long.tsv").write_text("sample\tcontig\treads\nS1\tc1\t10\nS1\tc2\t3\nS2\tc1\t7\n")
d = get_adapter("my_pipeline")("counts_long.tsv")
print(d.modality())
```

!!! note "Missing is not zero, in your adapter too"
    In the example, `fillna(0)` is correct only because a contig absent from a sample's rows
    means *no reads were assigned* (an observed zero). If absence can mean "not measured",
    leave NaN (→ `MISSING`) or use the tokens described in
    [Generic tables](importing/tables.md#missing-and-below-detection-tokens).

## Distributing plugins as packages

Installed packages can register plugins through the `viromosaic.plugins` entry-point group
in their `pyproject.toml`:

```toml
[project.entry-points."viromosaic.plugins"]
hyphy_views = "my_package.viromosaic_plugin"     # a module that registers on import
other = "my_package.plugin:register"             # or a callable taking no arguments
```

Entry points are loaded lazily, the first time plugins are looked up
(`get_visualization`, `get_adapter`, `list_plugins`, page generation). A plugin that fails
to load produces a `RuntimeWarning` and is skipped; it never breaks VIROMOSAIC itself.
`vm.plugins.discover_plugins(force=True)` reloads them and returns
`{entry point name: "ok" | error message}`.

## Registry functions

| Function | Purpose |
|---|---|
| `register_visualization(name, required_fields=(), js=None, static=None)` | decorator for a payload builder |
| `register_adapter(name)` | decorator for a reader `fn(path, **kw) -> MosaicData` |
| `get_visualization(name)`, `get_adapter(name)`, `get_static_renderer(name)` | lookup (`KeyError` lists what is registered) |
| `list_plugins()` | `{"visualizations": [...], "adapters": [...], "entry_points": {...}}` |
| `plugin_js()` | concatenated JS of all registered visualization plugins |
