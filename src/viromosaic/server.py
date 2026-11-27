"""Local FastAPI server for datasets too large to embed in one HTML file.

    vm.serve(data)                  # http://127.0.0.1:8765
    viromosaic serve study.vmz

Endpoints (all read-only):

    GET /                                   explorer page
    GET /api/manifest                       dataset summary (JSON)
    GET /api/samples.arrow                  sample metadata (Arrow IPC)
    GET /api/features.arrow                 feature metadata (Arrow IPC)
    GET /api/embeddings/{basis}.arrow       embedding coordinates (+ group column) (Arrow IPC)
    GET /api/tiles/{pid}/meta               tile-pyramid geometry, colour range, groups (JSON)
    GET /api/tiles/{pid}/axes.arrow         row (feature) and column (sample) ids in display order
    GET /api/tiles/{pid}/{z}/{x}/{y}.arrow  one tile (Arrow IPC; columns mean,max,prevalence,n,missing,state)
    GET /assets/viromosaic-gl.js            WebGL renderer bundle

The server binds to 127.0.0.1 by default and has no authentication: do not expose it on a
network for controlled-access data.
"""
from __future__ import annotations

from pathlib import Path

from ._version import __version__
from .data.mosaic import MosaicData

__all__ = ["create_app", "serve", "served_views"]

_ASSETS = Path(__file__).resolve().parent / "_assets"
ARROW = "application/vnd.apache.arrow.stream"


def _require():
    try:
        import fastapi  # noqa: F401
        import pyarrow  # noqa: F401
    except ImportError as e:  # pragma: no cover
        raise ImportError('the tile server needs FastAPI and pyarrow: pip install "viromosaic[server]"') from e


def served_views(data: MosaicData, groupby: str | None = None, modality: str | None = None):
    """Figures for the served explorer: the usual embedded views plus a tiled heatmap of the
    whole matrix (only the tiles in view are fetched)."""
    from . import pl
    from .dashboard import default_views, guess_groupby

    groupby = groupby or guess_groupby(data)
    figs = [f for f in default_views(data, groupby, modality) if f.view != "heatmap"]
    figs.append(pl.tiled_heatmap(data, modality=modality, groupby=groupby, endpoint="/api/tiles/main"))
    return figs, groupby


def create_app(data: MosaicData, *, title: str = "VIROMOSAIC Explorer", groupby: str | None = None,
               modality: str | None = None, views=None, cors_origins=None):
    """Build the FastAPI app. ``cors_origins`` (e.g. ``["https://my-portal.org"]``) allows pages on
    other origins to call the read-only API (the JavaScript SDK); off by default."""
    _require()
    from fastapi import FastAPI, HTTPException
    from fastapi.responses import HTMLResponse, JSONResponse, Response

    from .pl.figure import html_document
    from .tiles import TilePyramid, table_arrow

    if views is None:
        views, groupby = served_views(data, groupby, modality)
    pyramids: dict[str, TilePyramid] = {}
    for f in views:
        if f.view == "heatmap_tiles":
            pid = f.payload["endpoint"].rstrip("/").rsplit("/", 1)[-1]
            pyramids[pid] = f.payload.pop("_pyramid")
    page = html_document(views, title=title, layout="grid", data=data,
                         scripts=["/assets/viromosaic-gl.js"])
    app = FastAPI(title="VIROMOSAIC", version=__version__, docs_url="/api/docs", redoc_url=None)
    if cors_origins:
        from fastapi.middleware.cors import CORSMiddleware

        app.add_middleware(CORSMiddleware, allow_origins=list(cors_origins), allow_methods=["GET"], allow_headers=["*"])

    @app.get("/", response_class=HTMLResponse)
    def index():
        return page

    @app.get("/api/manifest")
    def manifest():
        return {"version": __version__, "title": title, "n_samples": data.n_samples, "n_features": data.n_features,
                "default_modality": data.default_modality, "groupby": groupby,
                "modalities": [{"name": n, "shape": list(m.shape), "feature_type": m.feature_type,
                                "measurement": m.measurement, "layers": list(m.layers)}
                               for n, m in data.modalities.items()],
                "embeddings": list(data.embeddings), "tiles": {k: p.meta() for k, p in pyramids.items()}}

    @app.get("/api/samples.arrow")
    def samples():
        return Response(table_arrow(data.obs_table(), "sample_id"), media_type=ARROW)

    @app.get("/api/embeddings/{basis}.arrow")
    def embedding(basis: str):
        if basis not in data.embeddings:
            raise HTTPException(404, f"no embedding {basis!r}; available: {list(data.embeddings)}")
        emb = data.embeddings[basis].copy()
        if groupby and groupby in data.obs_table().columns:
            emb[groupby] = data.obs_table()[groupby].reindex(emb.index)
        return Response(table_arrow(emb, "sample_id"), media_type=ARROW)

    @app.get("/api/features.arrow")
    def features():
        return Response(table_arrow(data.features, "feature_id"), media_type=ARROW)

    def get(pid):
        if pid not in pyramids:
            raise HTTPException(404, f"no tile pyramid {pid!r}")
        return pyramids[pid]

    @app.get("/api/tiles/{pid}/meta")
    def tile_meta(pid: str):
        return JSONResponse(get(pid).meta())

    @app.get("/api/tiles/{pid}/axes.arrow")
    def tile_axes(pid: str):
        return Response(get(pid).axes_arrow(), media_type=ARROW)

    @app.get("/api/tiles/{pid}/{z}/{x}/{y}.arrow")
    def tile(pid: str, z: int, x: int, y: int):
        p = get(pid)
        try:
            return Response(p.tile_arrow(z, x, y), media_type=ARROW,
                            headers={"Cache-Control": "max-age=3600"})
        except (IndexError, ValueError) as e:
            raise HTTPException(404, str(e))

    @app.get("/assets/viromosaic-gl.js")
    def gl_bundle():
        f = _ASSETS / "viromosaic-gl.js"
        if not f.exists():
            raise HTTPException(404, "WebGL bundle not built: run `npm run build` in the repository root")
        return Response(f.read_bytes(), media_type="text/javascript")

    app.state.pyramids = pyramids
    return app


def serve(data: MosaicData, *, host: str = "127.0.0.1", port: int = 8765, open_browser: bool = True, **kw):
    """Serve the explorer with tiled views (blocking)."""
    import threading
    import webbrowser

    import uvicorn

    app = create_app(data, **kw)
    url = f"http://{host}:{port}/"
    if host not in ("127.0.0.1", "localhost", "::1"):
        print("WARNING: listening on a non-loopback interface; anyone who can reach this host can read the data.")
    print(f"VIROMOSAIC serving at {url}  (API docs: {url}api/docs; Ctrl+C to stop)")
    if open_browser:
        threading.Timer(1.0, lambda: webbrowser.open(url)).start()
    uvicorn.run(app, host=host, port=port, log_level="warning")
