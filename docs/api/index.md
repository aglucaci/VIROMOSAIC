# API reference

Generated from the docstrings in `src/viromosaic/` with mkdocstrings. The conventional
import is `import viromosaic as vm`.

| Module | Contents |
|---|---|
| [`viromosaic`](viromosaic.md) | top-level re-exports: `read`, `MosaicData`, `explore`, `serve`, ... |
| [`viromosaic.data`](data.md) | `MosaicData`, `Modality`, `Aligned`, `ObsState`, `Selection`, `ValidationReport`, `Provenance` |
| [`viromosaic.io`](io.md) | generic readers, workspaces, pipeline adapters, AnnData/MuData, genomics readers |
| [`viromosaic.pp`](pp.md) | filtering, normalisation, detection thresholds |
| [`viromosaic.tl`](tl.md) | diversity, ordination, prevalence, rarefaction, accumulation, sets, block summaries |
| [`viromosaic.stats`](stats.md) | associations, group comparisons, PERMANOVA, p-value adjustment |
| [`viromosaic.pl`](pl.md) | every view; the `Figure` object |
| [`viromosaic.phylo`](phylo.md) | `Tree`, Newick/Nexus parsing |
| [`viromosaic.report`](report.md) | single-file interactive reports |
| [`viromosaic.dashboard`](dashboard.md) | `Dashboard`, `explore` |
| [`viromosaic.server`](server.md) | FastAPI tile server |
| [`viromosaic.tiles`](tiles.md) | `TilePyramid`, Arrow encoding |
| [`viromosaic.widgets`](widgets.md) | Jupyter `Explorer` widget |
| [`viromosaic.plugins`](plugins.md) | plugin registry |
| [`viromosaic.datasets`](datasets.md) | synthetic example data |

!!! note "Stability"
    1.0 is in preparation. From 1.0, names in each public module's `__all__` are covered by
    semantic versioning; `viromosaic.tiles`, `viromosaic.widgets`, figure *payload* layouts and
    the JS SDK are experimental. See
    [`API_STABILITY.md`](https://github.com/aglucaci/VIROMOSAIC/blob/main/API_STABILITY.md).
    Docstrings are written in a mix of plain prose and NumPy style; parameters without a
    docstring entry are documented only by their signature.
