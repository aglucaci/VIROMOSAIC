# Server & endpoints

`vm.serve(data)` / `viromosaic serve study.vmz` starts a local FastAPI application that
serves the explorer page plus read-only Arrow endpoints, so the browser can fetch only the
part of a large matrix that is in view. Requires `pip install "viromosaic[server]"`
(FastAPI, uvicorn, pyarrow).

```bash
viromosaic serve study.vmz                       # http://127.0.0.1:8765, opens the browser
viromosaic serve study.vmz --no-browser --port 9000 --groupby site
```

`vm.serve(data, *, host="127.0.0.1", port=8765, open_browser=True, **kw)` blocks until
Ctrl+C; `kw` is passed to `vm.server.create_app(data, *, title="VIROMOSAIC Explorer",
groupby=None, modality=None, views=None)`. The served page contains the usual default
views, with the heatmap replaced by a [tiled heatmap](../concepts/renderers.md#tiled-heatmap-served)
of the whole matrix.

!!! danger "No authentication"
    The server binds to `127.0.0.1` by default and has no authentication. Anyone who can
    reach the port can read every endpoint. Binding to another interface prints a warning.
    Do not expose it on a network for controlled-access data. See
    [Privacy & security](../concepts/privacy.md).

## Endpoints

All endpoints are `GET` and read-only. Interactive API docs are at `/api/docs`.

| Endpoint | Returns |
|---|---|
| `/` | the explorer page (HTML) |
| `/api/manifest` | dataset summary (JSON): version, title, `n_samples`, `n_features`, `default_modality`, `groupby`, modalities (name, shape, feature type, measurement, layers), embeddings, tile-pyramid metadata |
| `/api/samples.arrow` | sample (+ participant) metadata, Arrow IPC stream, id column `sample_id` |
| `/api/features.arrow` | feature catalog, Arrow IPC, id column `feature_id` |
| `/api/embeddings/{basis}.arrow` | embedding coordinates plus the group column, Arrow IPC (404 if unknown) |
| `/api/tiles/{pid}/meta` | tile-pyramid geometry, colour range, groups (JSON) |
| `/api/tiles/{pid}/axes.arrow` | row (feature) and column (sample) ids in display order; columns `id`, `axis` (`row`/`col`) |
| `/api/tiles/{pid}/{z}/{x}/{y}.arrow` | one tile; columns `mean, max, prevalence, n, missing, state`; tile geometry in the schema metadata; `Cache-Control: max-age=3600` |
| `/assets/viromosaic-gl.js` | the WebGL renderer bundle |

The default pyramid id is `main`. Media type for Arrow responses:
`application/vnd.apache.arrow.stream`.

## Testing an app without a browser

`create_app` returns a FastAPI application, so it can be exercised with FastAPI's test
client (which needs `httpx`):

```python
import pyarrow as pa
from fastapi.testclient import TestClient
import viromosaic as vm

data = vm.datasets.synthetic(n_participants=10, n_features=200, seed=9)
client = TestClient(vm.server.create_app(data, groupby="site"))

manifest = client.get("/api/manifest").json()
print(manifest["n_samples"], manifest["embeddings"], list(manifest["tiles"]))

samples = pa.ipc.open_stream(client.get("/api/samples.arrow").content).read_all()
print(samples.num_rows, samples.column_names[:4])

meta = client.get("/api/tiles/main/meta").json()
tile = pa.ipc.open_stream(client.get("/api/tiles/main/0/0/0.arrow").content).read_all()
print(meta["zmax"], tile.column_names)
print(client.get("/api/embeddings/nonexistent.arrow").status_code)
```

From JavaScript, the [`MosaicDataset`](../js-sdk.md) client reads the same endpoints.

## Static serving

`viromosaic serve --static` (or when FastAPI/uvicorn/pyarrow are not installed) writes the
self-contained explorer to a directory (a temporary one, or `--directory`) and serves that
directory with Python's built-in HTTP server on the same host/port. There is no tile API
in this mode. `vm.explore(data, serve=True)` does the same from Python.
