"""A single measurement layer (viral DNA, viral RNA, proteomics, ...)."""
from __future__ import annotations

import numpy as np
import pandas as pd
import scipy.sparse as sp

from .states import ObsState

VIRAL_FEATURE_TYPES = frozenset({"viral_population", "votu", "viral_contig", "virus", "viral_cluster"})


class Modality:
    """Assays × features matrix with named layers and per-cell observation states.

    Rows are *assays* (sequencing libraries, mass-spec runs, ...). ``sample_map``
    maps each assay to a biological ``sample_id``; by default they are identical.
    Values are stored sparse. Cells whose state is not ``OBSERVED`` store 0 and
    must be read through :meth:`dense` (which turns them into NaN) or together
    with :attr:`states`.
    """

    def __init__(
        self,
        name: str,
        X,
        obs_names,
        var_names,
        *,
        states=None,
        feature_type: str = "viral_population",
        measurement: str = "read_count",
        sample_map=None,
        var: pd.DataFrame | None = None,
        layer: str = "raw",
    ):
        X = sp.csr_matrix(X, dtype=np.float64)
        self.name = name
        self.feature_type = feature_type
        self.measurement = measurement
        self.obs_names = pd.Index(pd.Index(obs_names).astype(str), name="assay_id")
        self.var_names = pd.Index(pd.Index(var_names).astype(str), name="feature_id")
        if X.shape != (len(self.obs_names), len(self.var_names)):
            raise ValueError(f"matrix shape {X.shape} does not match ids ({len(self.obs_names)}, {len(self.var_names)})")
        if self.obs_names.has_duplicates:
            raise ValueError(f"modality {name!r}: duplicate assay ids: {list(self.obs_names[self.obs_names.duplicated()][:5])}")
        if self.var_names.has_duplicates:
            raise ValueError(f"modality {name!r}: duplicate feature ids: {list(self.var_names[self.var_names.duplicated()][:5])}")
        self.layers: dict[str, sp.csr_matrix] = {layer: X}
        if states is None:
            states = sp.csr_matrix(X.shape, dtype=np.int8)
        self.states = sp.csr_matrix(states, dtype=np.int8)
        self.states.eliminate_zeros()
        if sample_map is None:
            self.sample_map = pd.Series(self.obs_names, index=self.obs_names, name="sample_id")
        else:
            sm = pd.Series(sample_map).astype(str)
            sm.index = sm.index.astype(str)
            missing = self.obs_names.difference(sm.index)
            if len(missing):
                raise ValueError(f"sample_map for {name!r} lacks {len(missing)} assay ids, e.g. {list(missing[:3])}")
            self.sample_map = sm.reindex(self.obs_names).rename("sample_id")
        self.var = var.reindex(self.var_names) if var is not None else pd.DataFrame(index=self.var_names)

    # ------------------------------------------------------------------ basics
    @property
    def shape(self) -> tuple[int, int]:
        return (len(self.obs_names), len(self.var_names))

    @property
    def is_viral(self) -> bool:
        return self.feature_type.lower() in VIRAL_FEATURE_TYPES

    @property
    def sample_ids(self) -> pd.Index:
        return pd.Index(self.sample_map.unique(), name="sample_id")

    def layer(self, name: str | None = None) -> sp.csr_matrix:
        name = name or "raw"
        if name not in self.layers:
            raise KeyError(f"modality {self.name!r} has no layer {name!r}; available: {list(self.layers)}")
        return self.layers[name]

    def add_layer(self, name: str, X) -> None:
        X = sp.csr_matrix(X, dtype=np.float64)
        if X.shape != self.shape:
            raise ValueError(f"layer shape {X.shape} != modality shape {self.shape}")
        self.layers[name] = X

    def state_array(self) -> np.ndarray:
        return self.states.toarray().astype(np.uint8)

    def observed_mask(self) -> np.ndarray:
        return self.state_array() == ObsState.OBSERVED

    def dense(self, layer: str | None = None) -> np.ndarray:
        """Dense float array; non-observed cells are NaN."""
        arr = self.layer(layer).toarray()
        st = self.states.tocoo()
        arr[st.row, st.col] = np.nan
        return arr

    def state_counts(self, layer: str | None = None) -> dict[str, int]:
        X = self.layer(layer)
        st = self.state_array()
        obs = st == 0
        total = st.size
        positive = int(((X.toarray() > 0) & obs).sum()) if total else 0
        out = {"cells": int(total), "positive": positive, "observed_zero": int(obs.sum()) - positive}
        for s in ObsState:
            if s is not ObsState.OBSERVED:
                out[s.name.lower()] = int((st == s).sum())
        return out

    # ------------------------------------------------------- sample alignment
    def to_samples(self, sample_ids, layer: str | None = None) -> tuple[np.ndarray, np.ndarray]:
        """Values and states aligned to ``sample_ids`` (rows) × features.

        Samples without an assay get state ``NOT_ASSAYED``. Several assays of
        the same sample (technical replicates) are averaged over observed values.
        """
        sample_ids = pd.Index(sample_ids).astype(str)
        vals = self.dense(layer)
        st = self.state_array()
        n, f = len(sample_ids), self.shape[1]
        out_v = np.full((n, f), np.nan)
        out_s = np.full((n, f), int(ObsState.NOT_ASSAYED), dtype=np.uint8)
        groups = pd.Series(np.arange(len(self.obs_names)), index=self.sample_map.values).groupby(level=0)
        pos = {s: i for i, s in enumerate(sample_ids)}
        for sid, rows in groups:
            i = pos.get(sid)
            if i is None:
                continue
            rows = rows.to_numpy()
            if len(rows) == 1:
                out_v[i] = vals[rows[0]]
                out_s[i] = st[rows[0]]
            else:
                with np.errstate(all="ignore"):
                    import warnings

                    with warnings.catch_warnings():
                        warnings.simplefilter("ignore", RuntimeWarning)
                        out_v[i] = np.nanmean(vals[rows], axis=0)
                sub = st[rows]
                out_s[i] = np.where((sub == 0).any(axis=0), 0, sub.min(axis=0))
        return out_v, out_s

    # ----------------------------------------------------------------- subset
    def subset(self, obs=None, var=None) -> "Modality":
        oi = slice(None) if obs is None else _positions(self.obs_names, obs)
        vi = slice(None) if var is None else _positions(self.var_names, var)
        new = Modality.__new__(Modality)
        new.name, new.feature_type, new.measurement = self.name, self.feature_type, self.measurement
        new.obs_names = self.obs_names[oi]
        new.var_names = self.var_names[vi]
        new.layers = {k: v[oi][:, vi].tocsr() for k, v in self.layers.items()}
        new.states = self.states[oi][:, vi].tocsr()
        new.sample_map = self.sample_map.iloc[oi] if obs is not None else self.sample_map.copy()
        new.var = self.var.iloc[vi].copy() if var is not None else self.var.copy()
        return new

    def copy(self) -> "Modality":
        return self.subset()

    def __repr__(self) -> str:
        return (f"Modality({self.name!r}, {self.shape[0]} assays × {self.shape[1]} features, "
                f"type={self.feature_type}, measurement={self.measurement}, layers={list(self.layers)})")


def _positions(index: pd.Index, keys) -> np.ndarray:
    keys = np.asarray(keys)
    if keys.dtype == bool:
        return np.flatnonzero(keys)
    if np.issubdtype(keys.dtype, np.integer):
        return keys
    loc = index.get_indexer(pd.Index(keys).astype(str))
    return loc[loc >= 0]
