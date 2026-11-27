"""Coordinated multi-view dashboards and the local explorer."""
from __future__ import annotations

import functools
import http.server
import os
import tempfile
import threading
import webbrowser
from pathlib import Path

import pandas as pd

from .data.mosaic import MosaicData
from .pl.figure import Figure, html_document

__all__ = ["Dashboard", "explore", "default_views", "guess_groupby", "serve_directory"]

GROUP_CANDIDATES = ("site", "sampling_site", "environment", "body_site", "cohort", "group", "condition", "habitat")


class Dashboard:
    """A grid of figures that share one selection: selecting in any view highlights everywhere.

    Python defines the layout; interaction runs in the browser.
    """

    def __init__(self, data: MosaicData | None = None, title: str = "VIROMOSAIC Explorer"):
        self.data = data
        self.title = title
        self._items: list[tuple[tuple[int, int], Figure]] = []

    def add(self, fig: Figure, position: tuple[int, int] | None = None) -> "Dashboard":
        if position is None:
            position = (len(self._items) // 2, len(self._items) % 2)
        self._items.append((tuple(position), fig))
        return self

    @property
    def figures(self) -> list[Figure]:
        return [f for _, f in sorted(self._items, key=lambda t: t[0])]

    def to_html(self) -> str:
        return html_document(self.figures, title=self.title, layout="grid", data=self.data)

    def save(self, path) -> Path:
        path = Path(path)
        path.write_text(self.to_html(), encoding="utf-8")
        return path

    def show(self, open_browser: bool = True) -> Path:
        fd, p = tempfile.mkstemp(suffix=".html", prefix="viromosaic_dashboard_")
        os.close(fd)
        self.save(p)
        if open_browser:
            webbrowser.open(Path(p).as_uri())
        return Path(p)

    def _repr_html_(self) -> str:
        import html

        return (f'<iframe srcdoc="{html.escape(self.to_html(), quote=True)}" style="width:100%;height:1100px;'
                f'border:1px solid #ddd;border-radius:6px" sandbox="allow-scripts allow-downloads"></iframe>')


def guess_groupby(data: MosaicData) -> str | None:
    obs = data.obs_table()
    for c in GROUP_CANDIDATES:
        if c in obs.columns and 1 < obs[c].nunique() <= 24:
            return c
    for c in obs.columns:
        if obs[c].dtype == object and 1 < obs[c].nunique() <= 12 and c not in ("participant_id", "visit_id", "batch_id"):
            return c
    return None


def default_views(data: MosaicData, groupby: str | None = None, modality: str | None = None) -> list[Figure]:
    from . import pl, tl

    groupby = groupby or guess_groupby(data)
    figs = []
    mod = data.modality(modality)
    if not data.embeddings and mod.is_viral and len(data.samples) >= 3:
        if len(data.samples) <= 3000 and len(data.samples) * mod.shape[1] <= 2e8:
            tl.beta_diversity(data, modality=mod.name)
            tl.pcoa(data)
        else:  # PCoA needs an n×n distance matrix and O(n³) eigendecomposition; use sparse PCA instead
            tl.pca(data, modality=mod.name, n_components=5,
                   layer="relative_abundance" if "relative_abundance" in mod.layers else None)
    if data.embeddings:
        basis = "pcoa" if "pcoa" in data.embeddings else next(iter(data.embeddings))
        figs.append(pl.embedding(data, basis=basis, color=groupby))
    if mod.is_viral:
        pre = "" if mod.name == data.default_modality else f"{mod.name}_"
        if f"{pre}shannon" not in data.samples.columns:
            tl.alpha_diversity(data, modality=mod.name)
        figs.append(pl.diversity(data, metric="shannon", groupby=groupby, modality=mod.name))
        if data.taxonomy_ranks:
            rank = "family" if "family" in data.taxonomy_ranks else data.taxonomy_ranks[-1]
            figs.append(pl.composition(data, modality=mod.name, rank=rank, groupby=groupby))
        figs.append(pl.prevalence(data, modality=mod.name))
        if groupby and data.obs_table()[groupby].nunique() <= 8:
            figs.append(pl.upset(data, modality=mod.name, groupby=groupby, min_samples=2))
        figs.append(pl.heatmap(data, modality=mod.name, groupby=groupby, top_features=min(200, mod.shape[1])))
    else:
        figs.append(pl.heatmap(data, modality=mod.name, groupby=groupby))
    for key in list(data.associations)[:1]:
        figs.append(pl.associations(data, key=key))
    return figs


def explore(data: MosaicData, *, views: list[Figure] | None = None, groupby: str | None = None,
            modality: str | None = None, output=None, open_browser: bool = True, serve: bool = False,
            host: str = "127.0.0.1", port: int = 8765, title: str | None = None) -> Path:
    """Build the coordinated explorer for ``data`` and open it in the browser.

    Everything runs locally: the explorer is a self-contained HTML file. With
    ``serve=True`` it is also served over HTTP on ``host:port`` (loopback by default).
    """
    figs = views if views is not None else default_views(data, groupby, modality)
    title = title or "VIROMOSAIC Explorer"
    if output is None:
        d = Path(tempfile.mkdtemp(prefix="viromosaic_"))
        output = d / "index.html"
    output = Path(output)
    output.write_text(html_document(figs, title=title, layout="grid", data=data), encoding="utf-8")
    if serve:
        serve_directory(output.parent, host=host, port=port, open_path=output.name if open_browser else None)
    elif open_browser:
        webbrowser.open(output.resolve().as_uri())
    return output


def serve_directory(directory, host: str = "127.0.0.1", port: int = 8765, open_path: str | None = None,
                    block: bool = True):
    handler = functools.partial(http.server.SimpleHTTPRequestHandler, directory=str(directory))
    httpd = http.server.ThreadingHTTPServer((host, port), handler)
    url = f"http://{host}:{httpd.server_address[1]}/{open_path or ''}"
    print(f"VIROMOSAIC serving {directory} at {url}  (Ctrl+C to stop)")
    if host not in ("127.0.0.1", "localhost", "::1"):
        print("WARNING: listening on a non-loopback interface; anyone who can reach this host can read the data.")
    if open_path is not None:
        threading.Timer(0.5, lambda: webbrowser.open(url)).start()
    if not block:
        t = threading.Thread(target=httpd.serve_forever, daemon=True)
        t.start()
        return httpd
    try:
        httpd.serve_forever()
    except KeyboardInterrupt:
        pass
    finally:
        httpd.server_close()
    return httpd
