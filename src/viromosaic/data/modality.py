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
        """Cell counts by observation state, computed without densifying."""
        X = self.layer(layer)
        total = int(self.shape[0]) * int(self.shape[1])
        st = self.states.data
        positive = int((X.data > 0).sum())  # stored values are only at observed cells
        nonobs = int((st != 0).sum())
        out = {"cells": total, "positive": positive, "observed_zero": total - nonobs - positive}
        for s in ObsState:
            if s is not ObsState.OBSERVED:
                out[s.name.lower()] = int((st == s).sum())
        return out

    # ------------------------------------------------------- sample alignment
    def aligned(self, sample_ids, layer: str | None = None) -> "Aligned":
        """Sparse samples × features view aligned to ``sample_ids`` (never densifies).

        Technical replicates (several assays per sample) are averaged over observed
        values; a cell is non-observed only if every replicate is, taking the
        lowest state code. Samples without an assay are flagged in ``assayed``.
        """
        sample_ids = pd.Index(sample_ids).astype(str)
        n = len(sample_ids)
        X = self.layer(layer)
        S = self.states
        pos = sample_ids.get_indexer(self.sample_map.to_numpy())
        keep = np.flatnonzero(pos >= 0)
        tgt = pos[keep]
        counts = np.bincount(tgt, minlength=n)
        A = sp.csr_matrix((np.ones(len(tgt)), (tgt, keep)), shape=(n, X.shape[0]))
        if (counts <= 1).all():
            Xa = (A @ X).tocsr()
            Sa = (A @ S.astype(np.float64)).tocsr()
            Sa = sp.csr_matrix((Sa.data.astype(np.int8), Sa.indices, Sa.indptr), shape=Sa.shape)
        else:
            nonobs = (A @ (S != 0).astype(np.float64)).tocsr()
            num = (A @ X).tocoo()
            nob = np.asarray(nonobs[num.row, num.col]).ravel()
            denom = counts[num.row] - nob
            Xa = sp.csr_matrix((np.where(denom > 0, num.data / np.maximum(denom, 1), 0.0), (num.row, num.col)),
                               shape=(n, X.shape[1]))
            sc = S.tocoo()
            m = np.isin(sc.row, keep)
            rows = pos[sc.row[m]]
            df = pd.DataFrame({"r": rows, "c": sc.col[m], "s": sc.data[m]})
            agg = df.groupby(["r", "c"])["s"].agg(["min", "size"]).reset_index()
            full = agg[agg["size"].to_numpy() == counts[agg["r"].to_numpy()]]
            Sa = sp.csr_matrix((full["min"].to_numpy(np.int8), (full["r"].to_numpy(), full["c"].to_numpy())),
                               shape=(n, X.shape[1]))
        Xa.eliminate_zeros()
        Sa.eliminate_zeros()
        return Aligned(Xa, Sa, counts > 0, sample_ids, self.var_names)

    def to_samples(self, sample_ids, layer: str | None = None) -> tuple[np.ndarray, np.ndarray]:
        """Dense values (NaN where non-observed) and states aligned to ``sample_ids``.
        Prefer :meth:`aligned` for large matrices."""
        return self.aligned(sample_ids, layer).to_dense()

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


class Aligned:
    """Samples × features in sparse form. ``X`` holds values at observed cells only;
    ``S`` holds non-zero state codes; ``assayed`` marks samples with at least one assay."""

    __slots__ = ("X", "S", "assayed", "sample_ids", "var_names")

    def __init__(self, X, S, assayed, sample_ids, var_names):
        self.X, self.S, self.assayed = X, S, np.asarray(assayed, bool)
        self.sample_ids, self.var_names = sample_ids, var_names

    @property
    def shape(self):
        return self.X.shape

    def nonobserved(self, rows=None) -> sp.csr_matrix:
        """Indicator of non-observed cells among assayed rows (unassayed rows are excluded)."""
        S = self.S if rows is None else self.S[rows]
        return (S != 0).astype(np.float64).tocsr()

    def n_observed_per_feature(self, rows=None) -> np.ndarray:
        assayed = self.assayed if rows is None else self.assayed[rows]
        return int(assayed.sum()) - np.asarray(self.nonobserved(rows).sum(axis=0)).ravel().astype(np.int64)

    def n_detected_per_feature(self, rows=None) -> np.ndarray:
        X = self.X if rows is None else self.X[rows]
        return np.asarray((X > 0).sum(axis=0)).ravel()

    def columns(self, idx) -> "Aligned":
        return Aligned(self.X[:, idx].tocsr(), self.S[:, idx].tocsr(), self.assayed, self.sample_ids,
                       self.var_names[idx])

    def rows(self, idx) -> "Aligned":
        return Aligned(self.X[idx].tocsr(), self.S[idx].tocsr(), self.assayed[idx], self.sample_ids[idx],
                       self.var_names)

    def to_dense(self) -> tuple[np.ndarray, np.ndarray]:
        n, f = self.X.shape
        st = self.S.toarray().astype(np.uint8)
        st[~self.assayed] = ObsState.NOT_ASSAYED
        v = self.X.toarray()
        v[st != 0] = np.nan
        return v, st
