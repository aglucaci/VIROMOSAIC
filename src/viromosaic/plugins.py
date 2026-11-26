"""Extension points: register new visualizations and data adapters without changing the core.

A visualization plugin is a Python payload builder plus, optionally, a JavaScript renderer
(``js`` source calling ``VM.registerView(name, fn)``) and a matplotlib renderer::

    from viromosaic.plugins import register_visualization

    @register_visualization(name="selection_landscape", required_fields=["position", "omega"],
                            js=open("selection_landscape.js").read())
    def selection_landscape(table, **kwargs):
        return {"x": table["position"].to_numpy(), "y": table["omega"].to_numpy(), **kwargs}

    fig = vm.pl.custom("selection_landscape", table)
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Callable

_VISUALIZATIONS: dict[str, "VisualizationPlugin"] = {}
_ADAPTERS: dict[str, Callable] = {}


@dataclass
class VisualizationPlugin:
    name: str
    builder: Callable
    required_fields: list[str] = field(default_factory=list)
    js: str | None = None
    static: Callable | None = None


def register_visualization(name: str, required_fields=(), js: str | None = None, static: Callable | None = None):
    def deco(fn):
        _VISUALIZATIONS[name] = VisualizationPlugin(name, fn, list(required_fields), js, static)
        return fn

    return deco


def register_adapter(name: str):
    """Register a reader ``fn(path, **kw) -> MosaicData`` for a pipeline output format."""

    def deco(fn):
        _ADAPTERS[name] = fn
        return fn

    return deco


def get_visualization(name: str) -> VisualizationPlugin:
    if name not in _VISUALIZATIONS:
        raise KeyError(f"no visualization plugin {name!r}; registered: {list(_VISUALIZATIONS)}")
    return _VISUALIZATIONS[name]


def get_static_renderer(name: str):
    p = _VISUALIZATIONS.get(name)
    return p.static if p else None


def get_adapter(name: str) -> Callable:
    if name not in _ADAPTERS:
        raise KeyError(f"no adapter {name!r}; registered: {list(_ADAPTERS)}")
    return _ADAPTERS[name]


def plugin_js() -> str:
    return "\n".join(p.js for p in _VISUALIZATIONS.values() if p.js)


def list_plugins() -> dict:
    return {"visualizations": list(_VISUALIZATIONS), "adapters": list(_ADAPTERS)}
