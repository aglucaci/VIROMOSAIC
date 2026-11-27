# JavaScript SDK

`packages/` is an npm-workspaces TypeScript monorepo. **Users of the Python package do not
need it**: the browser bundle it produces is prebuilt and shipped inside the wheel. Use the
SDK to embed VIROMOSAIC views in your own web application against a dataset served by
[`viromosaic serve`](interactive/server.md).

| Package | Contents |
|---|---|
| `@viromosaic/core` | `SelectionBus` (selection + filter state with undo/redo), `MosaicDataset` (client for a served dataset), Arrow helpers (`fetchArrow`, `decodeTile`, `rows`, `loadAxes`), colour maps (`COLORMAPS`, `STATE_RGB`, `colorize`, `lut`, `hexToRgb`), the spec types and `decodePayload` |
| `@viromosaic/charts` | `ScatterGL` (deck.gl scatter) and `TiledHeatmap` (multiscale Arrow-tile heatmap), plus `ChartHandle` / `ViewHost` types |
| `@viromosaic/explorer` | `MosaicExplorer` (embeddable explorer), re-exports of the above, and the IIFE bundle used by Python pages |

!!! warning "Experimental, not yet on npm"
    The packages are versioned `0.3.0-dev.0` and are not published to npm yet; build them
    from the repository. Their API may change in minor releases.

## `MosaicExplorer`

```js
import { MosaicDataset, MosaicExplorer } from "@viromosaic/explorer";

const dataset = await MosaicDataset.open("http://127.0.0.1:8765");
const explorer = new MosaicExplorer({ container: "#viromosaic", dataset, views: ["embedding", "heatmap"] });
await explorer.render();
explorer.bus.on(b => console.log([...b.samples]));
```

Options (`ExplorerOptions`):

| Option | Meaning |
|---|---|
| `container` | CSS selector or element |
| `dataset` | a `MosaicDataset` |
| `views` | any of `"embedding"`, `"heatmap"` (default both) |
| `basis` | embedding served at `/api/embeddings/{basis}.arrow` (default `"pcoa"`) |
| `colorBy` | sample metadata column for colour (default: the server's `groupby`) |
| `theme` | `"scientific-light"` or `"scientific-dark"` |
| `height` | panel height in pixels |
| `bus` | an existing `SelectionBus` to share the selection with other components |

`explorer.destroy()` removes the charts. The heatmap is the tiled heatmap of the server's
first tile pyramid; the embedding is drawn with `ScatterGL`.

## `MosaicDataset`

```js
const ds = await MosaicDataset.open("http://127.0.0.1:8765");   // or a URL ending in /api/manifest
ds.manifest;                       // n_samples, n_features, modalities, tiles, ...
const samples = await ds.samples(); // rows of /api/samples.arrow
const { rowIds, colIds } = await ds.axes("main");
const tile = await ds.tile("main", 0, 0, 0);   // { mean, max, prevalence, n, missing, state, ... }; cached
```

## `SelectionBus`

The same contract as the selection bus inside Python-generated pages:
`set(samples, features, mode)` with mode `"replace" | "add" | "toggle"`, `clear()`,
`setFilter(ids, query)`, `undo()`, `redo()`, and `on(listener)` (returns an unsubscribe
function). Selections outside an active filter are dropped.

## Serving to another origin

The FastAPI server does not set CORS headers. A page served from a different origin than the
VIROMOSAIC server cannot fetch its endpoints unless you put both behind the same origin
(e.g. a reverse proxy) or add CORS to the app returned by `vm.server.create_app` yourself.
Keep the [security notes](concepts/privacy.md) in mind: the server has no authentication.

## Building

```bash
npm install
npm run build      # type-check, emit packages/*/dist, rebuild src/viromosaic/_assets/viromosaic-gl.js
npm test           # vitest
npm run typecheck  # tsc without emitting
```

`npm run build` runs `tsc -b` over the three packages and then the Vite build of
`packages/explorer/src/bundle.ts` into the IIFE bundle
`src/viromosaic/_assets/viromosaic-gl.js`. That bundle registers the WebGL views with the
classic renderer (`VM.registerView("embedding:gl", ...)`, `"heatmap_tiles"`, ...) and exposes
the SDK as `window.ViromosaicGL` (`ScatterGL`, `TiledHeatmap`, `MosaicDataset`,
`MosaicExplorer`, `SelectionBus`).

The JavaScript examples on this page are taken from the package sources and README; they
were not executed while building these docs.
