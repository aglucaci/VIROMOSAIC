"""Preprocessing. Every function writes a *new* named layer or records what it removed;
raw observations are never overwritten, and each call is logged in provenance."""
from __future__ import annotations

import warnings

import numpy as np
import pandas as pd
import scipy.sparse as sp

from .data.mosaic import MosaicData
from .data.states import ObsState

__all__ = ["NORMALIZATION_METHODS", "filter_features", "normalize", "detection_threshold"]

NORMALIZATION_METHODS = ("relative_abundance", "cpm", "tpm", "rpkm_like", "log1p", "clr")


def filter_features(data: MosaicData, *, modality: str | None = None, min_prevalence: float | None = None,
                    min_samples: int | None = None, min_total: float | None = None,
                    min_length: int | None = None, min_completeness: float | None = None) -> list[str]:
    """Remove features from a modality. Prevalence is detected / *observed* assays, so
    missing or not-assayed cells do not count as absences. Returns the removed ids."""
    mod = data.modality(modality)
    n_obs, n_det = _detection_counts(mod)
    keep = np.ones(mod.shape[1], dtype=bool)
    with np.errstate(invalid="ignore", divide="ignore"):
        prev = np.where(n_obs > 0, n_det / np.maximum(n_obs, 1), 0.0)
    if min_prevalence is not None:
        keep &= prev >= min_prevalence
    if min_samples is not None:
        keep &= n_det >= min_samples
    if min_total is not None:
        keep &= np.asarray(mod.layer("raw").sum(axis=0)).ravel() >= min_total
    feats = data.features.reindex(mod.var_names)
    if min_length is not None and "sequence_length" in feats.columns:
        keep &= ~(pd.to_numeric(feats["sequence_length"], errors="coerce") < min_length).to_numpy()
    if min_completeness is not None and "completeness" in feats.columns:
        keep &= ~(pd.to_numeric(feats["completeness"], errors="coerce") < min_completeness).to_numpy()
    removed = list(mod.var_names[~keep])
    data.modalities[mod.name] = mod.subset(var=np.flatnonzero(keep))
    data.uns.setdefault("filtered_features", {}).setdefault(mod.name, []).extend(removed)
    data.provenance.record("pp.filter_features", dict(modality=mod.name, min_prevalence=min_prevalence,
                                                      min_samples=min_samples, min_total=min_total,
                                                      min_length=min_length, min_completeness=min_completeness),
                           n_removed=len(removed), n_retained=int(keep.sum()))
    return removed


def normalize(data: MosaicData, *, modality: str | None = None, method: str = "relative_abundance",
              layer: str = "raw", output_layer: str | None = None, pseudocount: float = 0.5,
              scale: float | None = None, max_dense_cells: float = 5e7) -> str:
    """Normalise a layer into ``output_layer`` (default: the method name).

    Methods: ``relative_abundance`` (per-assay proportions), ``cpm``, ``tpm``
    (length-normalised, needs ``sequence_length``), ``log1p``, ``clr``
    (centred log-ratio over observed cells with ``pseudocount``). All but CLR keep the
    matrix sparse; CLR is inherently dense and refuses beyond ``max_dense_cells``.
    Non-observed cells stay non-observed; they are excluded from per-assay totals.
    """
    if method not in NORMALIZATION_METHODS:
        raise ValueError(f"method must be one of {NORMALIZATION_METHODS}")
    mod = data.modality(modality)
    out_name = output_layer or method
    X = mod.layer(layer).tocsr().astype(np.float64)
    nonobs = (mod.states != 0)
    if nonobs.nnz:
        X = (X - X.multiply(nonobs)).tocsr()
        X.eliminate_zeros()
    if method in ("tpm", "rpkm_like"):
        lengths = data.features.reindex(mod.var_names).get("sequence_length")
        if lengths is None or pd.to_numeric(lengths, errors="coerce").isna().all():
            raise ValueError("tpm requires a 'sequence_length' feature column (add genomes or a feature catalog)")
        lengths = pd.to_numeric(lengths, errors="coerce")
        if lengths.isna().any():
            raise ValueError(f"{int(lengths.isna().sum())} features lack sequence_length")
        X = (X @ sp.diags(1e3 / lengths.to_numpy())).tocsr()
    if method in ("relative_abundance", "cpm", "tpm", "rpkm_like"):
        totals = np.asarray(X.sum(axis=1)).ravel()
        s = scale if scale is not None else {"relative_abundance": 1.0, "cpm": 1e6}.get(method, 1e6)
        inv = np.divide(s, totals, out=np.zeros_like(totals), where=totals > 0)
        Y = (sp.diags(inv) @ X).tocsr()
    elif method == "log1p":
        Y = X.copy()
        Y.data = np.log1p(np.maximum(Y.data, 0))
    else:  # clr
        n, f = mod.shape
        if n * f > max_dense_cells:
            raise ValueError(f"CLR makes a dense {n:,} × {f:,} matrix ({n * f * 8 / 1e9:.1f} GB); filter features "
                             "first or raise max_dense_cells")
        obs = mod.state_array() == 0
        D = X.toarray()
        logs = np.where(obs, np.log(D + pseudocount), np.nan)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            gm = np.nanmean(logs, axis=1, keepdims=True)
        Yd = np.where(obs, logs - gm, 0.0)
        Yd[np.isnan(Yd)] = 0.0
        Y = sp.csr_matrix(Yd)
    Y.eliminate_zeros()
    mod.add_layer(out_name, Y)
    data.provenance.record("pp.normalize", dict(modality=mod.name, method=method, layer=layer,
                                                output_layer=out_name, pseudocount=pseudocount if method == "clr" else None,
                                                scale=scale))
    return out_name


def detection_threshold(data: MosaicData, *, modality: str | None = None, min_value: float = 1.0,
                        layer: str = "raw", covered_fraction: pd.DataFrame | None = None,
                        min_covered_fraction: float | None = None) -> int:
    """Mark observed positive cells below ``min_value`` (or below a breadth-of-coverage
    threshold, e.g. CoverM covered_fraction) as ``BELOW_DETECTION``. Returns n cells changed.
    Only stored (positive) cells are examined, so this is O(nnz)."""
    mod = data.modality(modality)
    X = mod.layer(layer).tocoo()
    pos = X.data > 0
    r, c, v = X.row[pos], X.col[pos], X.data[pos]
    flag = v < min_value
    if covered_fraction is not None and min_covered_fraction is not None:
        cf = covered_fraction.reindex(index=mod.obs_names, columns=mod.var_names).to_numpy(dtype=float)
        flag |= np.nan_to_num(cf[r, c], nan=0.0) < min_covered_fraction
    already = np.asarray(mod.states[r, c]).ravel() != 0 if len(r) else np.zeros(0, bool)
    flag &= ~already
    add = sp.csr_matrix((np.full(int(flag.sum()), int(ObsState.BELOW_DETECTION), np.int8), (r[flag], c[flag])),
                        shape=mod.shape)
    mod.states = (mod.states + add).tocsr()
    mod.states = sp.csr_matrix(mod.states, dtype=np.int8)
    mod.states.eliminate_zeros()
    if flag.any():  # non-observed cells store no value, in every layer
        for name, L in mod.layers.items():
            L = (L - L.multiply(add != 0)).tocsr()
            L.eliminate_zeros()
            mod.layers[name] = L
    data.provenance.record("pp.detection_threshold", dict(modality=mod.name, min_value=min_value,
                                                          min_covered_fraction=min_covered_fraction),
                           n_cells_flagged=int(flag.sum()))
    return int(flag.sum())


def _detection_counts(mod):
    """Per-feature (n_observed, n_detected) over assays, in O(nnz)."""
    n_assays = mod.shape[0]
    nonobs = np.asarray((mod.states != 0).sum(axis=0)).ravel()
    det = np.asarray((mod.layer("raw") > 0).sum(axis=0)).ravel()
    return n_assays - nonobs, det
