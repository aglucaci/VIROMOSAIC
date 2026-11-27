# API stability policy

VIROMOSAIC follows [semantic versioning](https://semver.org) from 1.0.0.

## What is covered

| Stable (semver-protected) | Experimental (may change in a minor release) |
|---|---|
| Everything in `__all__` of `viromosaic`, `viromosaic.io`, `.pp`, `.tl`, `.stats`, `.pl`, `.phylo`, `.report`, `.dashboard`, `.server`, `.plugins`, `.datasets`, `.data` | `viromosaic.tiles`, `viromosaic.widgets` |
| `MosaicData`, `Modality`, `Selection`, `Figure`, `Tree` public methods and attributes | Anything starting with `_` |
| Visualization spec (`schemas/visualization.schema.json`, `schema_version` 1.x) | Figure **payload** layouts (the data handed to renderers) |
| Workspace format (`schemas/workspace.schema.json`, `.vmz` `schema_version` 1.x) | The JS SDK (`@viromosaic/*`, 0.x on npm) |
| CLI subcommands, options and exit codes (0 ok, 1 validation failed, 2 error) | Server endpoints other than `/api/manifest` and `/api/tiles/...` |
| Observation-state codes (`ObsState`) | Default colours, layout and styling |

Numerical results of analyses may change in a minor release **only** to fix a bug, with a
changelog entry stating which values change and why.

## How changes are made

- **Additions** (new functions, new optional keyword arguments with defaults that preserve old
  behaviour) can come in any minor release.
- **Breaking changes** (removal, renamed argument, changed default, changed return type) need a
  deprecation period of at least one minor release:
  - `viromosaic._compat.deprecated(since, removed_in, alternative=...)` for functions;
  - `viromosaic._compat.renamed_kwarg(old, new, since, removed_in)` for arguments.

  Both emit `VIROMOSAICDeprecationWarning`, a `FutureWarning` subclass, so users see them. The
  old form keeps working until the next major release.
- Workspaces written by 1.x are readable by every later 1.x. A reader that meets a newer *major*
  `schema_version` refuses with a clear error instead of guessing.

## Enforcement

`tests/test_api_stability.py` compares every public name and call signature against
`tests/api/public_api.json`, so any change fails CI until it is reviewed:

```bash
python scripts/api_snapshot.py            # show the diff
python scripts/api_snapshot.py --update   # accept it (and add a CHANGELOG entry)
```

`REMOVED` or `CHANGED` lines for stable names must go through the deprecation process above.

## Changes made for 1.0

- `vm.pl.heatmap(dense_limit=...)` is renamed to `max_dense_cells=...`, matching
  `vm.tl.beta_diversity`, `vm.tl.pca`, `vm.pp.normalize` and `vm.stats.association`. The old name
  works with a deprecation warning until 2.0.
