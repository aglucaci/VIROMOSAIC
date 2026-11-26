"""Jupyter widgets (requires ``anywidget``: ``pip install "viromosaic[notebook]"``).

    viewer = vm.widgets.Explorer(data, views=["embedding", "heatmap", "taxonomy"])
    viewer                                  # interact in the notebook
    viewer.selection.samples                # what you selected, back in Python
    subset = viewer.subset()                # filter + selection applied

The widget reuses the same renderer as the HTML explorer; selection, the sample filter and
saved selections are synchronised both ways through widget traits.
"""
from __future__ import annotations

import json
from pathlib import Path

from .data.mosaic import MosaicData, Selection

_ASSETS = Path(__file__).resolve().parent / "_assets"

VIEW_ALIASES = {"taxonomy": "composition", "pcoa": "embedding", "betadiv": "beta_matrix", "shared": "upset"}

_GLUE = r"""
const VM = globalThis.VM;
function render({ model, el }) {
  const root = document.createElement("div");
  root.className = "vm-root vm-widget";
  el.appendChild(root);
  let fromPython = false;
  const app = VM.mount(root, JSON.parse(model.get("doc")), {
    persist: false,
    saved: model.get("saved_selections"),
    onSaved: list => { if (fromPython) return; model.set("saved_selections", list); model.save_changes(); },
  });
  const bus = app.bus;
  bus.on(b => {
    if (fromPython) return;
    const s = [...b.samples], f = [...b.features], q = b.filterQuery || "";
    model.set("selected_samples", s);
    model.set("selected_features", f);
    model.set("filter_query", q);
    model.set("filter_state", b.filterState || []);
    model.save_changes();
  });
  const fromModel = fn => () => { fromPython = true; try { fn(); } finally { fromPython = false; } };
  model.on("change:selected_samples", fromModel(() => bus.set(model.get("selected_samples"), model.get("selected_features"), "replace")));
  model.on("change:selected_features", fromModel(() => bus.set(model.get("selected_samples"), model.get("selected_features"), "replace")));
  model.on("change:filter_state", fromModel(() => app.filter && app.filter.restore(model.get("filter_state"))));
  model.on("change:saved_selections", fromModel(() => app.setSaved(model.get("saved_selections"))));
  return () => app.destroy();
}
export default { render };
"""


def _esm() -> str:
    # The renderer is a classic script that assigns globalThis.VM; prepend it to the module glue.
    return (_ASSETS / "viromosaic.js").read_text(encoding="utf-8") + "\n" + _GLUE


def _css() -> str:
    return (_ASSETS / "viromosaic.css").read_text(encoding="utf-8")


def resolve_views(data: MosaicData, views, groupby: str | None, modality: str | None):
    from . import pl
    from .dashboard import default_views, guess_groupby
    from .pl.figure import Figure

    if views is None:
        return default_views(data, groupby, modality)
    groupby = groupby or guess_groupby(data)
    figs = []
    for v in views:
        if isinstance(v, Figure):
            figs.append(v)
            continue
        name = VIEW_ALIASES.get(v, v)
        if name == "embedding":
            figs.append(pl.embedding(data, color=groupby))
        elif name == "heatmap":
            n = data.modality(modality).shape[1]
            figs.append(pl.heatmap(data, modality=modality, groupby=groupby, top_features=min(200, n)))
        elif name == "composition":
            rank = "family" if "family" in data.taxonomy_ranks else (data.taxonomy_ranks or [None])[-1]
            figs.append(pl.composition(data, modality=modality, rank=rank, groupby=groupby))
        elif name in ("diversity", "prevalence", "rank_abundance", "rarefaction", "accumulation"):
            kw = {"modality": modality}
            if name in ("diversity", "rank_abundance", "accumulation"):
                kw["groupby"] = groupby
            if name == "rarefaction":
                kw["color"] = groupby
            figs.append(getattr(pl, name)(data, **kw))
        elif name in ("upset", "beta_matrix"):
            if not groupby and name == "upset":
                raise ValueError("upset needs a groupby column")
            figs.append(getattr(pl, name)(data, groupby=groupby))
        elif name == "associations":
            figs.append(pl.associations(data))
        else:
            raise ValueError(f"unknown view {v!r}; pass a vm.pl Figure or one of: embedding, heatmap, taxonomy, "
                             "diversity, prevalence, rank_abundance, rarefaction, accumulation, upset, beta_matrix, "
                             "associations")
    return figs


try:
    import anywidget
    import traitlets as t
except ImportError:  # pragma: no cover - exercised only without the optional dependency
    anywidget = None


if anywidget is not None:

    class Explorer(anywidget.AnyWidget):
        """Coordinated multi-view explorer inside Jupyter with two-way selection sync."""

        _esm = _esm()
        _css = _css()
        doc = t.Unicode("").tag(sync=True)
        selected_samples = t.List(t.Unicode()).tag(sync=True)
        selected_features = t.List(t.Unicode()).tag(sync=True)
        filter_query = t.Unicode("").tag(sync=True)
        filter_state = t.List(t.Dict()).tag(sync=True)
        saved_selections = t.List(t.Dict()).tag(sync=True)

        def __init__(self, data: MosaicData, views=None, *, groupby: str | None = None, modality: str | None = None,
                     title: str = "VIROMOSAIC Explorer", **kwargs):
            from .pl.figure import build_document

            figs = resolve_views(data, views, groupby, modality)
            doc = build_document(figs, title=title, layout="grid", data=data)
            super().__init__(doc=json.dumps(doc, separators=(",", ":"), allow_nan=False),
                             saved_selections=[s.to_dict() for s in data.selections.values()], **kwargs)
            self.data = data

        # ---------------------------------------------------------- python API
        @property
        def selection(self) -> Selection:
            """The current browser selection (a snapshot)."""
            return Selection("current", list(self.selected_samples), list(self.selected_features),
                             query=self.filter_query)

        def select(self, samples=None, features=None) -> None:
            """Set the selection from Python; every view updates."""
            with self.hold_sync():
                self.selected_samples = [str(s) for s in (samples or [])]
                self.selected_features = [str(f) for f in (features or [])]

        def clear(self) -> None:
            self.select([], [])

        def set_filter(self, state: list[dict]) -> None:
            """Apply a filter, e.g. ``[{"column": "site", "values": ["gut"]}, {"column": "age", "min": 18}]``."""
            self.filter_state = list(state)

        @property
        def filtered(self) -> MosaicData:
            """The dataset with the browser's sample filter applied."""
            return self.data.query_samples(self.filter_query) if self.filter_query else self.data

        def subset(self) -> MosaicData:
            """Filter, then restrict to selected samples/features (whichever are non-empty)."""
            return self.filtered.subset(samples=self.selected_samples or None,
                                        features=self.selected_features or None)

        def save_selection(self, name: str, description: str = "") -> Selection:
            """Save the current selection to ``data.selections`` and the explorer's saved list."""
            sel = self.data.save_selection(name, self.selected_samples, self.selected_features, description,
                                           query=self.filter_query)
            sel.filter = list(self.filter_state)
            self.saved_selections = [s for s in self.saved_selections if s.get("name") != name] + [sel.to_dict()]
            return sel

        def sync_saved(self) -> list[Selection]:
            """Copy selections saved in the browser into ``data.selections``."""
            return self.data.load_selection(list(self.saved_selections)) if self.saved_selections else []

else:  # pragma: no cover

    class Explorer:  # type: ignore[no-redef]
        def __init__(self, *a, **k):
            raise ImportError('vm.widgets.Explorer requires anywidget: pip install "viromosaic[notebook]"')
