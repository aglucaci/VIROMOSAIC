"""Multiscale tile pyramid for very large heatmaps, served as Apache Arrow.

The matrix (features × samples, ordered by taxonomy and group) is cut into square tiles of
``tile`` × ``tile`` display cells. Level ``z = zmax`` shows one matrix cell per display cell;
each level below halves the resolution, so a display cell at level ``z`` summarises a
``2**(zmax - z)``-square block. Each block keeps n, mean, max, prevalence and the
non-observed count (see :func:`viromosaic.tl.block_summary_sparse`), so rare but strong
features stay visible at every zoom. Tiles are computed on demand from the sparse matrix in
O(nnz in the tile's region) and cached.
"""
from __future__ import annotations

import io
import json
import math
from collections import OrderedDict

import numpy as np
import pandas as pd

from .data.mosaic import MosaicData
from .data.states import ObsState

__all__ = ["TilePyramid", "TILE_COLUMNS", "table_arrow"]

TILE_COLUMNS = ("mean", "max", "prevalence", "n", "missing", "state")


class TilePyramid:
    def __init__(self, data: MosaicData, *, modality: str | None = None, layer: str | None = None,
                 groupby: str | None = None, transform: str | None = None, tile: int = 256, cache_size: int = 512):
        from . import tl  # noqa: F401  (ensures module is importable early)

        self.data = data
        self.mod = data.modality(modality)
        self.layer = layer or ("relative_abundance" if "relative_abundance" in self.mod.layers else "raw")
        self.groupby = groupby
        self.tile = int(tile)
        sids = data.samples.index
        self.A = self.mod.aligned(sids, self.layer)
        self.Araw = self.mod.aligned(sids, "raw") if self.layer != "raw" else self.A
        n_s, n_f = self.A.shape
        if transform is None:
            transform = "none" if (self.layer == "clr" or self.mod.measurement.startswith("log")) else (
                "log10" if self.layer in ("relative_abundance", "cpm", "tpm") else "log1p")
        self.transform = transform
        pos = self.A.X.data[self.A.X.data > 0]
        self.pc = float(pos.min()) / 2 if (transform == "log10" and pos.size) else 0.0
        self.value_label = {"log10": f"log10(x + {self.pc:.2g})", "log1p": "log(1 + x)"}.get(transform, "value")
        # ---- orders: rows = features (taxonomy, then mean abundance), cols = samples (group, input order)
        nob = self.A.n_observed_per_feature()
        mean_raw = np.divide(np.asarray(self.A.X.sum(axis=0)).ravel(), nob, out=np.zeros(n_f), where=nob > 0)
        rk = data.taxonomy_ranks
        tax = data.taxonomy_labels(rk[-1], self.mod.var_names).to_numpy() if rk else np.zeros(n_f)
        self.row_order = np.lexsort((-mean_raw, tax))
        self.groups = []
        if groupby:
            obs = data.obs_table()
            gv = obs[groupby].reindex(sids).astype(str).where(obs[groupby].reindex(sids).notna(), "NA").to_numpy()
            parts, start = [], 0
            for c in sorted(pd.unique(gv)):
                idx = np.flatnonzero(gv == c)
                parts.append(idx)
                self.groups.append({"name": c, "start": start, "end": start + len(idx)})
                start += len(idx)
            self.col_order = np.concatenate(parts) if parts else np.arange(n_s)
        else:
            self.col_order = np.arange(n_s)
        self.n_rows, self.n_cols = n_f, n_s
        self.zmax = max(0, math.ceil(math.log2(max(n_f, n_s, 1) / self.tile)))
        # permuted sparse matrices: rows = features, cols = samples (CSR over features)
        self.Xt = self._transformed(self.A.X)[self.col_order][:, self.row_order].T.tocsr()
        self.Xr = self.Araw.X[self.col_order][:, self.row_order].T.tocsr()
        self.N = (self.A.S[self.col_order][:, self.row_order] != 0).T.tocsr().astype(np.float64)
        self.col_valid = self.A.assayed[self.col_order]
        self._cache: OrderedDict = OrderedDict()
        self._cache_size = cache_size
        # One colour scale for every zoom level: from the transformed zero to the 99.5th percentile of
        # transformed non-zero cells (block means of sparse data are near zero at coarse levels, so the
        # "max" and "prevalence" statistics are the ones that reveal rare features when zoomed out).
        nz = self.Xt.data + self.t0
        self.vmin = float(self.t0)
        self.vmax = float(np.percentile(nz, 99.5)) if nz.size else self.vmin + 1.0
        if self.vmax <= self.vmin:
            self.vmax = self.vmin + 1.0
        data.provenance.record("tiles.pyramid", dict(modality=self.mod.name, layer=self.layer, groupby=groupby,
                                                     transform=transform, tile=self.tile),
                               zmax=self.zmax, shape=[n_f, n_s])

    # ---------------------------------------------------------------- values
    def _tf(self, x):
        if self.transform == "log10":
            return np.log10(np.maximum(x, 0) + self.pc)
        if self.transform == "log1p":
            return np.log1p(np.maximum(x, 0))
        return x

    def _transformed(self, X):
        t0 = float(self._tf(np.array([0.0]))[0])
        Y = X.copy()
        Y.data = self._tf(Y.data) - t0
        self.t0 = t0
        return Y

    # ----------------------------------------------------------------- tiles
    def cell_size(self, z: int) -> int:
        return 2 ** (self.zmax - z)

    def tile_count(self, z: int) -> tuple[int, int]:
        span = self.tile * self.cell_size(z)
        return math.ceil(self.n_cols / span), math.ceil(self.n_rows / span)

    def compute(self, z: int, x: int, y: int) -> dict:
        """Block summary for tile (z, x, y): x indexes sample columns, y feature rows."""
        import scipy.sparse as sp

        if not 0 <= z <= self.zmax:
            raise ValueError(f"z must be in [0, {self.zmax}]")
        key = (z, x, y)
        if key in self._cache:
            self._cache.move_to_end(key)
            return self._cache[key]
        from .tl import block_summary_sparse

        cs = self.cell_size(z)
        span = self.tile * cs
        r0, c0 = y * span, x * span
        r1, c1 = min(self.n_rows, r0 + span), min(self.n_cols, c0 + span)
        if r0 >= self.n_rows or c0 >= self.n_cols or x < 0 or y < 0:
            raise IndexError(f"tile {key} out of range")
        h, w = math.ceil((r1 - r0) / cs), math.ceil((c1 - c0) / cs)
        rb = (np.arange(r1 - r0) // cs).astype(np.int64)
        cb = (np.arange(c1 - c0) // cs).astype(np.int64)
        Xt = self.Xt[r0:r1, c0:c1]
        Xr = self.Xr[r0:r1, c0:c1]
        N = self.N[r0:r1, c0:c1]
        cv = self.col_valid[c0:c1]
        # block_summary_sparse treats rows as the "valid" axis; samples are columns here, so transpose
        Sx = sp.csr_matrix((np.ones(N.nnz, np.int8), N.nonzero()), shape=N.shape).T.tocsr()
        bt = block_summary_sparse(Xt.T.tocsr(), Sx, cb, rb, w, h, row_valid=cv)
        br = block_summary_sparse(Xr.T.tocsr(), Sx, cb, rb, w, h, row_valid=cv)
        n = bt["n"].T
        mean = (bt["mean"] + self.t0).T
        mx = np.where(np.isfinite(br["max"]), self._tf(np.nan_to_num(br["max"])), np.nan).T
        valid_per_cb = np.bincount(cb, weights=cv.astype(float), minlength=w)
        state = np.where(n > 0, 0, np.where(valid_per_cb[None, :] > 0, ObsState.MISSING,
                                            ObsState.NOT_ASSAYED)).astype(np.uint8)
        out = {"z": z, "x": x, "y": y, "rows": h, "cols": w, "cell": cs, "row0": r0, "col0": c0,
               "mean": mean.astype(np.float32), "max": mx.astype(np.float32),
               "prevalence": br["prevalence"].T.astype(np.float32), "n": n.astype(np.float32),
               "missing": bt["missing"].T.astype(np.float32), "state": state}
        self._cache[key] = out
        if len(self._cache) > self._cache_size:
            self._cache.popitem(last=False)
        return out

    def tile_arrow(self, z: int, x: int, y: int) -> bytes:
        """Arrow IPC stream: one row per display cell (row-major), columns TILE_COLUMNS,
        tile geometry in the schema metadata."""
        import pyarrow as pa

        t = self.compute(z, x, y)
        cols = {k: pa.array(np.ascontiguousarray(t[k]).ravel()) for k in TILE_COLUMNS}
        meta = {k: str(t[k]) for k in ("z", "x", "y", "rows", "cols", "cell", "row0", "col0")}
        table = pa.table(cols).replace_schema_metadata(meta)
        sink = io.BytesIO()
        with pa.ipc.new_stream(sink, table.schema) as w:
            w.write_table(table)
        return sink.getvalue()

    # ------------------------------------------------------------------ meta
    def meta(self) -> dict:
        return {"rows": self.n_rows, "cols": self.n_cols, "tile": self.tile, "zmax": self.zmax,
                "vmin": self.vmin, "vmax": self.vmax, "value_label": self.value_label, "transform": self.transform,
                "modality": self.mod.name, "layer": self.layer, "groupby": self.groupby, "groups": self.groups,
                "nnz": int(self.A.X.nnz)}

    def axes(self) -> dict:
        return {"row_ids": [str(v) for v in self.mod.var_names[self.row_order]],
                "col_ids": [str(v) for v in self.data.samples.index[self.col_order]]}

    def axes_arrow(self) -> bytes:
        import pyarrow as pa

        ax = self.axes()
        sink = io.BytesIO()
        tbl = pa.table({"id": pa.array(ax["row_ids"] + ax["col_ids"]),
                        "axis": pa.array(["row"] * len(ax["row_ids"]) + ["col"] * len(ax["col_ids"]))})
        with pa.ipc.new_stream(sink, tbl.schema) as w:
            w.write_table(tbl)
        return sink.getvalue()


def table_arrow(df: pd.DataFrame, index_name: str = "id") -> bytes:
    """A DataFrame (index kept as a column) as an Arrow IPC stream."""
    import pyarrow as pa

    d = df.reset_index().rename(columns={df.index.name or "index": index_name})
    for c in d.columns:
        if d[c].dtype == object:
            d[c] = d[c].map(lambda v: None if v is None or (isinstance(v, float) and np.isnan(v)) else str(v))
    sink = io.BytesIO()
    tbl = pa.Table.from_pandas(d, preserve_index=False)
    with pa.ipc.new_stream(sink, tbl.schema) as w:
        w.write_table(tbl)
    return sink.getvalue()


def json_dumps(obj) -> str:
    from .pl.figure import encode

    return json.dumps(encode(obj), allow_nan=False)
