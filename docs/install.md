# Install

VIROMOSAIC requires Python ≥ 3.9. The core depends only on `numpy`, `scipy`, `pandas` and
`matplotlib`. It is not yet published to PyPI; install from a clone of the repository:

```bash
git clone https://github.com/aglucaci/VIROMOSAIC.git
cd VIROMOSAIC
pip install -e .
```

## Optional extras

Each extra enables one feature and is only needed if you use that feature. The names and
contents below are taken from `pyproject.toml`.

| Extra | Installs | Enables |
|---|---|---|
| `parquet` | `pyarrow>=12` | Parquet tables inside `.vmz` workspaces (otherwise TSV) and Parquet input |
| `umap` | `umap-learn>=0.5` | `vm.tl.umap` |
| `notebook` | `anywidget>=0.9` | `vm.widgets.Explorer` in Jupyter |
| `server` | `fastapi>=0.100`, `uvicorn>=0.23`, `pyarrow>=12` | `vm.serve` / `viromosaic serve` with the Arrow tile API |
| `anndata` | `anndata>=0.10`, `mudata>=0.3`, `zarr>=2.16` | `read_h5ad`, `read_h5mu`, `read_zarr`, `write_h5mu` |
| `all` | all of the above | everything |
| `dev` | `pytest`, `jsonschema`, `anywidget`, `httpx` | running the test suite (httpx for the FastAPI test client) |

```bash
pip install -e ".[server,notebook]"   # pick what you need
pip install -e ".[all]"               # or everything
```

When an optional dependency is missing, the function that needs it raises an
`ImportError` naming the extra to install; `import viromosaic` itself never requires one.

## No Node.js needed

The interactive renderer (`viromosaic.js`) and the prebuilt WebGL bundle
(`viromosaic-gl.js`) ship inside the Python package under `viromosaic/_assets/`. Every HTML
file VIROMOSAIC writes inlines what it needs, so it opens offline. Node.js is only needed
to *develop* the [JavaScript SDK](js-sdk.md).

## Check the installation

```bash
viromosaic --version
python -m pytest            # from the repository root, with the dev extra
```

## Building these docs

```bash
pip install -r docs/requirements.txt
mkdocs build --strict       # or: mkdocs serve
```

The site builds offline: the theme's web fonts are disabled and no plugin fetches remote
resources.
