"""Extension points: register new visualizations and data adapters without changing the core.

A visualization plugin is a Python payload builder plus, optionally, a JavaScript renderer
(``js`` source calling ``VM.registerView(name, fn)``) and a matplotlib renderer::

    from viromosaic.plugins import register_visualization

    @register_visualization(name="selection_landscape", required_fields=["position", "omega"],
                            js=open("selection_landscape.js").read())
    def selection_landscape(table, **kwargs):
        return {"x": table["position"].to_numpy(), "y": table["omega"].to_numpy(), **kwargs}

    fig = vm.pl.custom("selection_landscape", table)

Installed packages can also contribute plugins through the ``viromosaic.plugins`` entry-point
group (``pyproject.toml``)::

    [project.entry-points."viromosaic.plugins"]
    hyphy_views = "my_package.viromosaic_plugin"          # a module that registers on import
    other = "my_package.plugin:register"                   # or a callable taking no arguments

Entry points are loaded lazily, the first time plugins are looked up. A plugin that fails to
load is reported (warning) and skipped; it never breaks VIROMOSAIC itself.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Callable

__all__ = ["VisualizationPlugin", "register_visualization", "register_adapter", "get_visualization", "get_adapter", "list_plugins", "discover_plugins"]

_VISUALIZATIONS: dict[str, "VisualizationPlugin"] = {}
_ADAPTERS: dict[str, Callable] = {}
_DISCOVERED = False
_LOAD_ERRORS: dict[str, str] = {}
ENTRY_POINT_GROUP = "viromosaic.plugins"


def discover_plugins(force: bool = False) -> dict[str, str]:
    """Load plugins advertised through the ``viromosaic.plugins`` entry-point group.
    Returns {entry point name: "ok" | error message}."""
    global _DISCOVERED
    if _DISCOVERED and not force:
        return {**{k: "ok" for k in _loaded}, **_LOAD_ERRORS}
    _DISCOVERED = True
    import warnings
    from importlib.metadata import entry_points

    try:
        eps = entry_points(group=ENTRY_POINT_GROUP)
    except TypeError:  # pragma: no cover - Python 3.9 API
        eps = entry_points().get(ENTRY_POINT_GROUP, [])
    for ep in eps:
        if ep.name in _loaded and not force:
            continue
        try:
            obj = ep.load()
            if callable(obj) and not isinstance(obj, type):
                obj()
            _loaded.add(ep.name)
            _LOAD_ERRORS.pop(ep.name, None)
        except Exception as e:  # noqa: BLE001 - a third-party plugin must not break the core
            _LOAD_ERRORS[ep.name] = f"{type(e).__name__}: {e}"
            warnings.warn(f"VIROMOSAIC plugin {ep.name!r} failed to load: {e}", RuntimeWarning, stacklevel=2)
    return {**{k: "ok" for k in _loaded}, **_LOAD_ERRORS}


_loaded: set = set()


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
        discover_plugins()
    if name not in _VISUALIZATIONS:
        raise KeyError(f"no visualization plugin {name!r}; registered: {list(_VISUALIZATIONS)}")
    return _VISUALIZATIONS[name]


def get_static_renderer(name: str):
    discover_plugins()
    p = _VISUALIZATIONS.get(name)
    return p.static if p else None


def get_adapter(name: str) -> Callable:
    if name not in _ADAPTERS:
        discover_plugins()
    if name not in _ADAPTERS:
        raise KeyError(f"no adapter {name!r}; registered: {list(_ADAPTERS)}")
    return _ADAPTERS[name]


def plugin_js() -> str:
    discover_plugins()
    return "\n".join(p.js for p in _VISUALIZATIONS.values() if p.js)


def list_plugins() -> dict:
    discover_plugins()
    return {"visualizations": list(_VISUALIZATIONS), "adapters": list(_ADAPTERS),
            "entry_points": {**{k: "ok" for k in _loaded}, **_LOAD_ERRORS}}
