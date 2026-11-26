"""Preprocessing. Every function writes a *new* named layer or records what it removed;
raw observations are never overwritten, and each call is logged in provenance."""
from __future__ import annotations

import warnings

import numpy as np
import pandas as pd
import scipy.sparse as sp

from .data.mosaic import MosaicData
from .data.states import ObsState

NORMALIZATION_METHODS = ("relative_abundance", "cpm", "tpm", "rpkm_like", "log1p", "clr")


def _detection(mod, layer=None):
    X = mod.layer(layer)
    st = mod.state_array()
    obs = st == 0
    det = (X.toarray() > 0) & obs
    return det, obs


def filter_features(data: MosaicData, *, modality: str | None = None, min_prevalence: float | None = None,
                    min_samples: int | None = None, min_total: float | None = None,
                    min_length: int | None = None, min_completeness: float | None = None) -> list[str]:
    """Remove features from a modality. Prevalence is detected / *observed* assays, so
    missing or not-assayed cells do not count as absences. Returns the removed ids."""
    mod = data.modality(modality)
    det, obs = _detection(mod)
    keep = np.ones(mod.shape[1], dtype=bool)
    n_obs = obs.sum(axis=0)
    n_det = det.sum(axis=0)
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
              scale: float | None = None) -> str:
    """Normalise a layer into ``output_layer`` (default: the method name).

    Methods: ``relative_abundance`` (per-assay proportions), ``cpm``, ``tpm``
    (length-normalised, needs ``sequence_length``), ``log1p``, ``clr``
    (centred log-ratio over observed cells with ``pseudocount``; dense result).
    Non-observed cells stay non-observed; they are excluded from per-assay totals.
    """
    if method not in NORMALIZATION_METHODS:
        raise ValueError(f"method must be one of {NORMALIZATION_METHODS}")
    mod = data.modality(modality)
    out_name = output_layer or method
    X = mod.layer(layer).toarray().astype(float)
    obs = mod.state_array() == 0
    X = np.where(obs, X, 0.0)
    if method in ("tpm", "rpkm_like"):
        lengths = pd.to_numeric(data.features.reindex(mod.var_names).get("sequence_length"), errors="coerce")
        if lengths is None or lengths.isna().all():
            raise ValueError("tpm requires a 'sequence_length' feature column (add genomes or a feature catalog)")
        if lengths.isna().any():
            raise ValueError(f"{int(lengths.isna().sum())} features lack sequence_length")
        X = X / (lengths.to_numpy() / 1e3)
        method_scale = 1e6
    if method in ("relative_abundance", "cpm", "tpm", "rpkm_like"):
        totals = X.sum(axis=1, keepdims=True)
        s = scale if scale is not None else {"relative_abundance": 1.0, "cpm": 1e6}.get(method, 1e6)
        with np.errstate(invalid="ignore", divide="ignore"):
            Y = np.where(totals > 0, X / totals * s, 0.0)
    elif method == "log1p":
        Y = np.log1p(X)
    else:  # clr
        logs = np.where(obs, np.log(X + pseudocount), np.nan)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            gm = np.nanmean(logs, axis=1, keepdims=True)
        Y = np.where(obs, logs - gm, 0.0)
        Y[np.isnan(Y)] = 0.0
    mod.add_layer(out_name, sp.csr_matrix(Y))
    data.provenance.record("pp.normalize", dict(modality=mod.name, method=method, layer=layer,
                                                output_layer=out_name, pseudocount=pseudocount if method == "clr" else None,
                                                scale=scale))
    return out_name


def detection_threshold(data: MosaicData, *, modality: str | None = None, min_value: float = 1.0,
                        layer: str = "raw", covered_fraction: pd.DataFrame | None = None,
                        min_covered_fraction: float | None = None) -> int:
    """Mark observed positive cells below ``min_value`` (or below a breadth-of-coverage
    threshold, e.g. CoverM covered_fraction) as ``BELOW_DETECTION``. Returns n cells changed."""
    mod = data.modality(modality)
    X = mod.layer(layer).toarray()
    st = mod.state_array()
    flag = (st == 0) & (X > 0) & (X < min_value)
    if covered_fraction is not None and min_covered_fraction is not None:
        cf = covered_fraction.reindex(index=mod.obs_names, columns=mod.var_names).to_numpy(dtype=float)
        flag |= (st == 0) & (X > 0) & (np.nan_to_num(cf, nan=0.0) < min_covered_fraction)
    st[flag] = ObsState.BELOW_DETECTION
    mod.states = sp.csr_matrix(st.astype(np.int8))
    data.provenance.record("pp.detection_threshold", dict(modality=mod.name, min_value=min_value,
                                                          min_covered_fraction=min_covered_fraction),
                           n_cells_flagged=int(flag.sum()))
    return int(flag.sum())
