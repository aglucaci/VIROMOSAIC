"""Geometry for GPU 3D scenes (``scene3d`` with ``mark="layers"``).

Python owns the semantics: it maps data to a normalised cube ([-1, 1] on each axis), picks
colours, builds the axis frame and the hover text. The browser (deck.gl, ``scene3d:gl``)
and the static exporter (matplotlib) only draw the layers, so both show the same thing.

Layer types: ``points``, ``columns`` (extruded from a base), ``surface`` (a lit grid; NaN
cells are holes), ``paths`` (polylines) and ``labels``.
"""
from __future__ import annotations

import numpy as np

from ._common import MISSING_COLOR

_CUBE = 1.0


def _nice(lo: float, hi: float, n: int = 5) -> list[float]:
    if not (hi > lo):
        return [lo]
    step0 = (hi - lo) / n
    mag = 10 ** np.floor(np.log10(step0))
    err = step0 / mag
    step = (10 if err >= 7.5 else 5 if err >= 3.5 else 2 if err >= 1.5 else 1) * mag
    start = np.ceil(lo / step) * step
    return [float(round(v, 12)) for v in np.arange(start, hi + step * 1e-9, step)]


def _fmt(v: float, unit: str | None = None) -> str:
    if unit == "%":
        return f"{v * 100:.0f}%"
    if float(v).is_integer():
        return f"{int(v):,}"
    a = abs(v)
    return f"{v:.2e}" if a and (a < 1e-3 or a >= 1e5) else f"{v:.3g}"


class Axis:
    """One scene axis: a label, a data range mapped to [-1, 1] and its ticks."""

    def __init__(self, label: str, lo: float, hi: float, *, ticks=None, unit: str | None = None,
                 log: bool = False, show: bool = True):
        if not np.isfinite(lo) or not np.isfinite(hi) or hi == lo:
            lo, hi = (0.0, 1.0) if not np.isfinite(lo) else (lo - 0.5, lo + 0.5)
        self.label, self.lo, self.hi, self.unit, self.log, self.show = label, float(lo), float(hi), unit, log, show
        if ticks is None:
            if log:
                ticks = [(float(k), f"1e{int(k)}" if not -2 <= k <= 3 else _fmt(10.0 ** k)) for k in
                         range(int(np.ceil(lo)), int(np.floor(hi)) + 1)]
            else:
                ticks = [(t, _fmt(t, unit)) for t in _nice(lo, hi)]
        self.ticks = [(float(v), str(s)) for v, s in ticks if self.lo - 1e-9 <= v <= self.hi + 1e-9]

    def n(self, v):
        """Data -> normalised coordinate."""
        return (np.asarray(v, float) - self.lo) / (self.hi - self.lo) * 2 * _CUBE - _CUBE

    def to_dict(self):
        return {"label": self.label, "lo": self.lo, "hi": self.hi, "unit": self.unit, "log": self.log}


def rgba(values, cmap: str = "viridis", vmin: float | None = None, vmax: float | None = None,
         alpha: int = 255, missing: str = MISSING_COLOR) -> np.ndarray:
    """Continuous values -> uint8 RGBA (n, 4); non-finite values get the missing colour."""
    import matplotlib

    v = np.asarray(values, float)
    fin = v[np.isfinite(v)]
    lo = float(fin.min()) if vmin is None and fin.size else (vmin if vmin is not None else 0.0)
    hi = float(fin.max()) if vmax is None and fin.size else (vmax if vmax is not None else 1.0)
    t = np.clip((v - lo) / ((hi - lo) or 1.0), 0, 1)
    out = (matplotlib.colormaps[cmap](np.nan_to_num(t)) * 255).astype(np.uint8)
    out[:, 3] = alpha
    out[~np.isfinite(v)] = hex_rgba(missing, alpha)
    return out


def hex_rgba(h: str, alpha: int = 255) -> list[int]:
    h = h.lstrip("#")
    return [int(h[0:2], 16), int(h[2:4], 16), int(h[4:6], 16), alpha]


class Scene:
    def __init__(self, x: Axis, y: Axis, z: Axis, *, floor: bool = True, zscale: float = 1.0):
        self.ax = {"x": x, "y": y, "z": z}
        self.layers: list[dict] = []
        self.floor = floor
        self.zscale = float(zscale)          # < 1 flattens the box into a landscape

    def _z(self, v):
        return -_CUBE + (self.ax["z"].n(v) + _CUBE) * self.zscale

    # ---------------------------------------------------------------- layers
    def points(self, x, y, z, colors, *, radius: float = 3.5, select=None, hover=None, name="points"):
        P = np.column_stack([self.ax["x"].n(x), self.ax["y"].n(y), self._z(z)]).astype(np.float32)
        self.layers.append({"type": "points", "id": name, "positions": P.ravel(), "colors": np.asarray(colors, np.uint8).ravel(),
                            "radius": radius, "select": select, "hover": hover})

    def columns(self, x, y, height, colors, *, radius: float = 0.04, base=None, select=None, hover=None, name="columns"):
        z0 = self._z(self.ax["z"].lo if base is None else base) * np.ones(len(np.atleast_1d(x)))
        P = np.column_stack([self.ax["x"].n(x), self.ax["y"].n(y), z0]).astype(np.float32)
        h = (self._z(height) - z0).astype(np.float32)
        self.layers.append({"type": "columns", "id": name, "positions": P.ravel(), "heights": np.nan_to_num(h),
                            "colors": np.asarray(colors, np.uint8).ravel(), "radius": float(radius),
                            "select": select, "hover": hover})

    def surface(self, xs, ys, Z, colors, *, hover=None, name="surface"):
        """Grid surface: ``Z`` has shape (len(ys), len(xs)); NaN cells are holes."""
        Z = np.asarray(Z, float)
        self.layers.append({"type": "surface", "id": name, "nx": int(len(xs)), "ny": int(len(ys)),
                            "xs": self.ax["x"].n(xs).astype(np.float32), "ys": self.ax["y"].n(ys).astype(np.float32),
                            "z": self._z(Z).astype(np.float32).ravel(),
                            "colors": np.asarray(colors, np.uint8).reshape(-1, 4).ravel(), "hover": hover})

    def paths(self, paths, colors, *, width: float = 1.5, select=None, hover=None, name="paths"):
        """``paths``: list of (k, 3) arrays in data units."""
        flat = [np.column_stack([self.ax["x"].n(p[:, 0]), self.ax["y"].n(p[:, 1]), self._z(p[:, 2])])
                .astype(np.float32).ravel() for p in paths]
        self.layers.append({"type": "paths", "id": name, "paths": flat, "colors": [list(map(int, c)) for c in colors],
                            "width": width, "select": select, "hover": hover})

    # ------------------------------------------------------------------ frame
    def _frame(self):
        X, Y, Z = self.ax["x"], self.ax["y"], self.ax["z"]
        lines, labels = [], []
        c = _CUBE
        if self.floor:
            for v, _ in X.ticks:
                u = float(X.n(v)); lines.append([u, -c, -c, u, c, -c])
            for v, _ in Y.ticks:
                u = float(Y.n(v)); lines.append([-c, u, -c, c, u, -c])
        t = -c + 2 * c * self.zscale                          # top of the box
        for v, _ in Z.ticks:                                  # back walls
            u = float(self._z(v)); lines.append([-c, c, u, c, c, u]); lines.append([-c, -c, u, -c, c, u])
        edges = [[-c, -c, -c, c, -c, -c], [c, -c, -c, c, c, -c], [c, c, -c, -c, c, -c], [-c, c, -c, -c, -c, -c],
                 [-c, c, -c, -c, c, t], [-c, -c, -c, -c, -c, t], [c, c, -c, c, c, t]]
        if X.show:
            labels += [{"p": [float(X.n(v)), -c * 1.1, -c], "t": s} for v, s in X.ticks]
            labels.append({"p": [0.0, -c * 1.32, -c], "t": X.label, "title": True})
        if Y.show:
            labels += [{"p": [c * 1.1, float(Y.n(v)), -c], "t": s} for v, s in Y.ticks]
            labels.append({"p": [c * 1.36, 0.0, -c], "t": Y.label, "title": True})
        if Z.show:
            labels += [{"p": [-c, -c * 1.08, float(self._z(v))], "t": s} for v, s in Z.ticks]
            labels.append({"p": [-c, -c, t + 0.16], "t": Z.label, "title": True, "a": "start"})   # above the axis
        return {"grid": np.asarray(lines, np.float32).ravel(), "edges": np.asarray(edges, np.float32).ravel(),
                "labels": labels}

    def payload(self, *, entity: str = "sample", legend=None, camera=None, extra=None) -> dict:
        out = {"mark": "layers", "entity": entity, "layers": self.layers, "frame": self._frame(), "zscale": self.zscale,
               "axes": {k: a.to_dict() for k, a in self.ax.items()}, "legend": legend,
               "camera": camera or {"rotationOrbit": -35, "rotationX": 32, "zoom": 0}}
        if extra:
            out.update(extra)
        return out
