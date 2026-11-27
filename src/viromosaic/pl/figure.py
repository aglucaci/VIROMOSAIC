"""The common figure object returned by every ``vm.pl`` function."""
from __future__ import annotations

import base64
import html
import json
import os
import tempfile
import webbrowser
from pathlib import Path

import numpy as np

from .._version import __version__

SPEC_SCHEMA_VERSION = "1.0"
#: scatter-type views drawn with WebGL (deck.gl) above this many points, if the bundle is present
WEBGL_VIEWS = ("embedding", "prevalence", "modality_comparison", "associations")
WEBGL_THRESHOLD = 20_000
_ASSETS = Path(__file__).resolve().parent.parent / "_assets"


def encode(obj):
    """JSON-safe encoding; numeric arrays become base64 typed arrays."""
    if isinstance(obj, np.ndarray):
        if obj.dtype.kind in "fc":
            a = np.ascontiguousarray(obj, dtype="<f4")
            return {"__nd__": "f32", "shape": list(a.shape), "b64": base64.b64encode(a.tobytes()).decode()}
        if obj.dtype.kind in "iub":
            lo, hi = (int(obj.min()), int(obj.max())) if obj.size else (0, 0)
            if lo >= 0 and hi < 256:
                a, t = np.ascontiguousarray(obj, dtype="u1"), "u8"
            else:
                a, t = np.ascontiguousarray(obj, dtype="<i4"), "i32"
            return {"__nd__": t, "shape": list(a.shape), "b64": base64.b64encode(a.tobytes()).decode()}
        return [encode(x) for x in obj.tolist()]
    if isinstance(obj, dict):
        return {str(k): encode(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [encode(v) for v in obj]
    if isinstance(obj, (np.floating, float)):
        f = float(obj)
        return None if not np.isfinite(f) else f
    if isinstance(obj, np.integer):
        return int(obj)
    if isinstance(obj, np.bool_):
        return bool(obj)
    if obj is None or isinstance(obj, (str, int, bool)):
        return obj
    if hasattr(obj, "isoformat"):
        return obj.isoformat()
    return str(obj)


def load_schema(name: str) -> dict:
    """A bundled JSON Schema ("visualization" or "workspace")."""
    for base in (_ASSETS.parent / "_schemas", _ASSETS.parent.parent.parent / "schemas"):
        f = base / f"{name}.schema.json"
        if f.exists():
            return json.loads(f.read_text())
    raise FileNotFoundError(f"schema {name!r} not found")


def _asset(name: str) -> str:
    return (_ASSETS / name).read_text(encoding="utf-8")


def _plugin_js() -> str:
    from ..plugins import plugin_js

    return plugin_js().replace("</script", "<\\/script")


def build_document(figures: list["Figure"], *, title: str, layout: str = "grid", data=None,
                   extra: dict | None = None) -> dict:
    """The JSON document consumed by ``VM.mount`` (HTML pages and the notebook widget)."""
    doc = {"title": title, "layout": layout, "version": __version__, "figures": [f.to_dict() for f in figures]}
    if data is not None:
        from ._common import document_extras

        doc.update(document_extras(data))
    doc.update(extra or {})
    return encode(doc)


def _gl_scripts(figures, scripts):
    """Inline the WebGL bundle when a figure needs it (standalone files must work offline)."""
    if scripts is not None:
        return "".join(f'<script src="{html.escape(s)}"></script>' for s in scripts)
    needs = any(f.spec.get("renderer") == "webgl" or f.view == "heatmap_tiles" for f in figures)
    path = _ASSETS / "viromosaic-gl.js"
    if needs and path.exists():
        return "<script>" + path.read_text(encoding="utf-8").replace("</script", "<\\/script") + "</script>"
    return ""


def html_document(figures: list["Figure"], *, title: str, body: str | None = None, extra: dict | None = None,
                  layout: str = "single", data=None, scripts: list[str] | None = None) -> str:
    """Self-contained HTML (inline JS/CSS, no network access needed). Passing ``data`` enables
    the metadata filter and preloads the dataset's saved selections."""
    doc = build_document(figures, title=title, layout=layout, data=data, extra=extra)
    data = json.dumps(doc, separators=(",", ":"), allow_nan=False).replace("</", "<\\/")
    if body is None:
        body = "".join(f'<section class="vm-panel" data-vm-fig="{i}"></section>' for i in range(len(figures)))
        body = f'<main class="vm-{layout}">{body}</main>'
    return (
        "<!doctype html>\n<html lang=\"en\"><head><meta charset=\"utf-8\">"
        "<meta name=\"viewport\" content=\"width=device-width, initial-scale=1\">"
        f"<meta name=\"generator\" content=\"VIROMOSAIC {__version__}\">"
        f"<title>{html.escape(title)}</title><style>{_asset('viromosaic.css')}</style></head>"
        f"<body class=\"vm-page\"><div id=\"vm-app\" class=\"vm-root\">{body}</div>"
        f"<script type=\"application/json\" id=\"vm-data\">{data}</script>"
        f"<script>{_asset('viromosaic.js')}</script>"
        f"<script>{_plugin_js()}</script>"
        f"{_gl_scripts(figures, scripts)}"
        "<script>VM.mount(document.getElementById('vm-app'), JSON.parse(document.getElementById('vm-data').textContent));</script>"
        "</body></html>\n"
    )


class Figure:
    """A declarative visualization: ``spec`` (schema-validated description) + ``payload``
    (the prepared data). Renders interactively in HTML/notebooks and statically via matplotlib."""

    def __init__(self, spec: dict, payload: dict):
        spec.setdefault("schema_version", SPEC_SCHEMA_VERSION)
        spec.setdefault("interactions", {"zoom": True, "hover": True, "selection": True})
        self.spec = spec
        self.payload = payload
        if spec["view"] in WEBGL_VIEWS and "renderer" not in spec:
            n = len(payload.get("x", ()))
            spec["renderer"] = "webgl" if n > WEBGL_THRESHOLD else "canvas"

    @property
    def view(self) -> str:
        return self.spec["view"]

    @property
    def title(self) -> str:
        return self.spec.get("title") or self.view.replace("_", " ").title()

    def validate(self) -> list[str]:
        """Check ``spec`` against schemas/visualization.schema.json. Returns a list of problems
        (empty when valid). Uses ``jsonschema`` when installed, else checks required keys."""
        schema = load_schema("visualization")
        try:
            import jsonschema
        except ImportError:
            return [f"missing required key {k!r}" for k in schema.get("required", []) if k not in self.spec]
        v = jsonschema.Draft7Validator(schema)
        return [f"{'/'.join(map(str, e.path)) or '<root>'}: {e.message}" for e in v.iter_errors(encode(self.spec))]

    def to_dict(self) -> dict:
        return {"spec": self.spec, "payload": {k: v for k, v in self.payload.items() if not k.startswith("_")}}

    def to_json(self, path=None, include_data: bool = True) -> str:
        obj = self.to_dict() if include_data else {"spec": self.spec}
        s = json.dumps(encode(obj), indent=None if include_data else 2, allow_nan=False)
        if path:
            Path(path).write_text(s)
        return s

    def python_code(self) -> str:
        call = self.spec.get("call")
        if not call:
            return ""
        args = ["data"] + [f"{k}={v!r}" for k, v in call["kwargs"].items()]
        return f"{call['function']}(\n    " + ",\n    ".join(args) + "\n)"

    def to_html(self, title: str | None = None) -> str:
        return html_document([self], title=title or self.title)

    def to_matplotlib(self, **kw):
        from ._static import render

        return render(self, **kw)

    def save(self, path, dpi: int = 300, **kw) -> Path:
        """Save by extension: .html (interactive), .json (spec+data), .png/.svg/.pdf (static).

        Static exports draw every mark as a vector except heatmap cells, which are
        embedded as a raster image (axes, labels and legends stay vector)."""
        path = Path(path)
        ext = path.suffix.lower()
        if ext in (".html", ".htm"):
            path.write_text(self.to_html(), encoding="utf-8")
        elif ext == ".json":
            self.to_json(path)
        elif ext in (".png", ".svg", ".pdf", ".jpg", ".jpeg", ".tif", ".tiff"):
            import matplotlib.pyplot as plt

            fig = self.to_matplotlib(**kw)
            fig.savefig(path, dpi=dpi, bbox_inches="tight")
            plt.close(fig)
        else:
            raise ValueError(f"unsupported export format {ext!r}")
        return path

    def show(self):
        """Display inline in Jupyter, otherwise open in the default browser."""
        try:
            from IPython import get_ipython
            from IPython.display import HTML, display

            if get_ipython() is not None and "IPKernelApp" in get_ipython().config:
                display(HTML(self._repr_html_()))
                return None
        except Exception:
            pass
        fd, p = tempfile.mkstemp(suffix=".html", prefix="viromosaic_")
        os.close(fd)
        Path(p).write_text(self.to_html(), encoding="utf-8")
        webbrowser.open(Path(p).as_uri())
        return p

    def _repr_html_(self) -> str:
        doc = html.escape(self.to_html(), quote=True)
        return (f'<iframe srcdoc="{doc}" style="width:100%;height:{self.spec.get("height", 520) + 90}px;'
                f'border:1px solid #ddd;border-radius:6px" sandbox="allow-scripts allow-downloads"></iframe>')

    def __repr__(self) -> str:
        return f"<viromosaic.Figure view={self.view!r} title={self.title!r}>"
