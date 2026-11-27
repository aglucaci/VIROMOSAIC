"""AnnData / MuData interchange (``.h5ad``, ``.h5mu``, AnnData ``.zarr``).

``anndata`` and ``mudata`` are optional: ``pip install "viromosaic[anndata]"``.

Mapping:

- ``obs`` → sample metadata (observations are assays; their names are sample ids unless an
  ``obs["sample_id"]`` column maps them to biological samples).
- ``var`` → catalog feature metadata for viral modalities, ``Modality.var`` otherwise.
- ``X`` and ``layers`` → modality layers, kept sparse.
- ``obsm`` 2-D arrays → ``data.embeddings`` (``X_umap`` → ``umap``), only for single AnnData.

AnnData has no notion of observation states: **NaN cells become ``MISSING``**, every other
cell (including implicit sparse zeros) is ``OBSERVED``. This assumption is recorded in
provenance. Files written by :func:`write_h5mu` carry the exact state codes in a
``vm_states`` layer, which the readers restore.
"""
from __future__ import annotations

import json
import os
import warnings

import numpy as np
import pandas as pd
import scipy.sparse as sp

from ..data.modality import VIRAL_FEATURE_TYPES, Modality
from ..data.mosaic import MosaicData
from ..data.provenance import file_checksum
from ..data.states import ObsState

__all__ = ["read_h5ad", "read_zarr", "read_h5mu", "write_h5mu", "from_anndata"]

STATES_LAYER = "vm_states"
_NAN_NOTE = ("AnnData has no observation states: NaN cells were imported as MISSING; all other cells, "
             "including implicit sparse zeros, as OBSERVED")
_VIRAL_HINTS = ("vir", "phage", "votu", "viral")


def _require(module: str):
    import importlib

    try:
        return importlib.import_module(module)
    except ImportError as e:  # pragma: no cover - depends on environment
        raise ImportError(f"{module} is required for this reader; install it with "
                          f"pip install 'viromosaic[anndata]'") from e


def _input_info(path) -> dict:
    p = os.fspath(path)
    return {"path": p, "checksum": file_checksum(p)} if os.path.isfile(p) else {"path": p}


def _split_nan(M) -> tuple[sp.csr_matrix, np.ndarray, np.ndarray]:
    """CSR matrix with NaNs zeroed out, plus the (row, col) positions of the NaNs."""
    if sp.issparse(M):
        X = sp.csr_matrix(M, dtype=np.float64, copy=True)
        X.sum_duplicates()
        nan = np.isnan(X.data)
        coo = X.tocoo()
        rows, cols = coo.row[np.isnan(coo.data)], coo.col[np.isnan(coo.data)]
        X.data[nan] = 0.0
        X.eliminate_zeros()
        return X, rows, cols
    A = np.asarray(M, dtype=np.float64)
    rows, cols = np.nonzero(np.isnan(A))
    return sp.csr_matrix(np.nan_to_num(A, nan=0.0)), rows, cols


def _plain_df(df: pd.DataFrame) -> pd.DataFrame:
    """AnnData categoricals → plain object/numeric columns (safer for merging)."""
    out = df.copy()
    for c in out.columns:
        if isinstance(out[c].dtype, pd.CategoricalDtype):
            out[c] = out[c].astype(object).where(out[c].notna(), None)
    out.index = out.index.astype(str)
    return out


def _modality_from_adata(name: str, adata, *, feature_type: str, measurement: str, layer: str | None):
    """Build a Modality; returns (modality, n_nan_primary, n_nan_other_layers)."""
    if STATES_LAYER in adata.layers:
        states = sp.csr_matrix(adata.layers[STATES_LAYER], dtype=np.int8)
    else:
        states = None
    if layer is not None:
        if layer not in adata.layers:
            raise KeyError(f"layer {layer!r} not in AnnData layers {list(adata.layers)}")
        primary = adata.layers[layer]
    elif adata.X is not None:
        primary = adata.X
    else:
        others = [k for k in _layer_keys(adata) if k != STATES_LAYER]
        if not others:
            raise ValueError("AnnData has neither X nor layers")
        layer = others[0]
        primary = adata.layers[layer]
    X, nr, nc = _split_nan(primary)
    shape = X.shape
    if states is None:
        states = sp.csr_matrix((np.full(len(nr), int(ObsState.MISSING), dtype=np.int8), (nr, nc)),
                               shape=shape, dtype=np.int8)
    X = _drop_nonobserved(X, states)
    obs_names = adata.obs_names.astype(str)
    sample_map = None
    if "sample_id" in adata.obs.columns:
        smap = adata.obs["sample_id"].astype(object)
        if smap.notna().all() and (smap.astype(str).to_numpy() != np.asarray(obs_names)).any():
            sample_map = pd.Series(smap.astype(str).to_numpy(), index=obs_names)
    mod = Modality(name, X, obs_names, adata.var_names.astype(str), states=states, feature_type=feature_type,
                   measurement=measurement, sample_map=sample_map)
    n_other_nan = 0
    if layer is not None and adata.X is not None:
        L, lr, _ = _split_nan(adata.X)
        n_other_nan += len(lr)
        mod.add_layer("X", _drop_nonobserved(L, mod.states))
    for k in _layer_keys(adata):
        if k in (STATES_LAYER, layer):
            continue
        L, lr, _ = _split_nan(adata.layers[k])
        n_other_nan += len(lr)
        mod.add_layer(str(k), _drop_nonobserved(L, mod.states))
    return mod, len(nr), n_other_nan


def _layer_keys(adata) -> list[str]:
    # some anndata versions expose X under a ``None`` key when iterating layers
    return [k for k in adata.layers.keys() if k is not None]


def _drop_nonobserved(X: sp.csr_matrix, states: sp.csr_matrix) -> sp.csr_matrix:
    """Remove stored values at non-observed cells (the Modality convention), staying sparse."""
    X = sp.csr_matrix(X, dtype=np.float64)
    if states.nnz:
        X = (X - X.multiply(sp.csr_matrix(states != 0, dtype=np.float64))).tocsr()
    X.eliminate_zeros()
    return X


def _is_viral(feature_type: str) -> bool:
    return feature_type.lower() in VIRAL_FEATURE_TYPES


def _attach(data: MosaicData, name: str, mod: Modality, var: pd.DataFrame, make_default=None) -> None:
    var = _plain_df(var)
    if mod.is_viral:
        data.add_modality(name, mod, make_default=make_default)
        if len(var.columns):
            var.index.name = "feature_id"
            data.add_metadata(var, entity="feature")
    else:
        mod.var = var.reindex(mod.var_names)
        data.add_modality(name, mod, make_default=make_default)


def _add_samples(data: MosaicData, obs: pd.DataFrame) -> None:
    obs = _plain_df(obs.drop(columns=[c for c in ("sample_id",) if c in obs.columns]))
    obs.index.name = "sample_id"
    if len(obs.columns):
        data.add_metadata(obs, entity="sample")
    else:
        idx = data.samples.index.union(obs.index, sort=False)
        data.samples = data.samples.reindex(idx)
        data.samples.index.name = "sample_id"


def from_anndata(adata, data: MosaicData | None = None, *, modality: str = "viral",
                 feature_type: str = "viral_population", measurement: str = "read_count",
                 layer: str | None = None, source=None) -> MosaicData:
    """Convert an in-memory ``AnnData`` (see module docs for the mapping)."""
    data = MosaicData() if data is None else data
    mod, n_nan, n_other = _modality_from_adata(modality, adata, feature_type=feature_type,
                                               measurement=measurement, layer=layer)
    if mod.sample_map.equals(pd.Series(mod.obs_names, index=mod.obs_names)):
        _add_samples(data, adata.obs)
    _attach(data, modality, mod, adata.var)
    for k, v in getattr(adata, "obsm", {}).items():
        arr = v.to_numpy() if isinstance(v, pd.DataFrame) else v
        if sp.issparse(arr) or np.ndim(arr) != 2:
            continue
        key = k[2:] if k.startswith("X_") else k
        cols = list(v.columns) if isinstance(v, pd.DataFrame) else [f"{key}{i + 1}" for i in range(arr.shape[1])]
        emb = pd.DataFrame(np.asarray(arr, dtype=float), index=mod.sample_map.to_numpy(), columns=cols)
        data.embeddings[key] = emb.loc[~emb.index.duplicated()]
    if n_other:
        warnings.warn(f"{n_other} NaN cells in non-primary layers were stored as 0; observation states "
                      f"follow the primary matrix", stacklevel=3)
    data.provenance.record("from_anndata", {"modality": modality, "feature_type": feature_type,
                                            "measurement": measurement, "layer": layer},
                           input=_input_info(source) if source is not None else {"path": "<AnnData>"},
                           shape=list(mod.shape), n_nan_as_missing=n_nan, n_nan_in_other_layers=n_other,
                           states_from_file=STATES_LAYER in adata.layers, note=_NAN_NOTE)
    return data


def read_h5ad(path, *, modality: str = "viral", feature_type: str = "viral_population",
              measurement: str = "read_count", layer: str | None = None,
              data: MosaicData | None = None) -> MosaicData:
    """Read an AnnData ``.h5ad`` file as one modality (``layer`` picks the primary matrix; default ``X``)."""
    ad = _require("anndata")
    adata = ad.read_h5ad(os.fspath(path))
    return from_anndata(adata, data, modality=modality, feature_type=feature_type, measurement=measurement,
                        layer=layer, source=path)


def read_zarr(path, *, modality: str = "viral", feature_type: str = "viral_population",
              measurement: str = "read_count", layer: str | None = None,
              data: MosaicData | None = None) -> MosaicData:
    """Read an AnnData zarr store as one modality."""
    ad = _require("anndata")
    adata = ad.read_zarr(os.fspath(path))
    return from_anndata(adata, data, modality=modality, feature_type=feature_type, measurement=measurement,
                        layer=layer, source=path)


def _guess_feature_type(mod_name: str, adata) -> str:
    meta = adata.uns.get("viromosaic", {}) if hasattr(adata, "uns") else {}
    if isinstance(meta, dict) and meta.get("feature_type"):
        return str(meta["feature_type"])
    return "viral_population" if any(h in mod_name.lower() for h in _VIRAL_HINTS) else mod_name


def read_h5mu(path, *, feature_types: dict | None = None, measurements: dict | None = None,
              default_modality: str | None = None) -> MosaicData:
    """Read a MuData ``.h5mu`` file: every ``mod`` becomes a modality.

    Feature type per modality: ``feature_types[name]``, else what :func:`write_h5mu` stored,
    else ``viral_population`` when the name looks viral (``vir``, ``phage``, ``votu``), else the
    modality name. Sample metadata: unprefixed global ``obs`` columns keep their names;
    per-modality columns (``obs["rna:col"]`` in the global table or ``mod.obs`` columns) are
    added as ``<mod>_<col>`` (a ``:`` would break pandas queries), skipping columns that
    duplicate a global one.
    """
    md = _require("mudata")
    mdata = md.read_h5mu(os.fspath(path))
    feature_types, measurements = dict(feature_types or {}), dict(measurements or {})
    data = MosaicData()
    gobs = _plain_df(mdata.obs)
    # assays (e.g. MS runs, RNA libraries) → biological samples, from the per-modality sample_id
    # column written by write_h5mu (or any file that provides one); others map to themselves
    smaps = {m: _plain_df(a.obs)["sample_id"].astype(str) for m, a in mdata.mod.items()
             if "sample_id" in a.obs.columns}
    assay2sample = {k: v for s in smaps.values() for k, v in s.items()}
    if assay2sample:
        gobs.index = pd.Index([assay2sample.get(str(a), str(a)) for a in gobs.index])
        gobs = gobs[~gobs.index.duplicated(keep="first")]
    plain = [c for c in gobs.columns if ":" not in c]
    samples = gobs[plain].copy()
    for mname, adata in mdata.mod.items():
        prefixed = {c.split(":", 1)[1]: gobs[c] for c in gobs.columns if c.startswith(f"{mname}:")}
        mobs = _plain_df(adata.obs)
        if mname in smaps:
            mobs.index = pd.Index(smaps[mname].reindex(mobs.index).to_numpy())
            mobs = mobs[~mobs.index.duplicated(keep="first")]
        for c in mobs.columns:
            if c in ("sample_id",):
                continue
            prefixed.setdefault(c, mobs[c].reindex(samples.index))
        for c, s in prefixed.items():
            if c in samples.columns:
                continue
            samples[f"{mname}_{c}"] = s.reindex(samples.index)
    samples.index.name = "sample_id"
    samples = samples.dropna(axis=1, how="all")
    if len(samples.columns):
        data.add_metadata(samples, entity="sample")
    else:
        data.samples = data.samples.reindex(samples.index)
        data.samples.index.name = "sample_id"
    stored = mdata.uns.get("viromosaic", {}) if hasattr(mdata, "uns") else {}
    if isinstance(stored, str):
        try:
            stored = json.loads(stored)
        except ValueError:
            stored = {}
    default_modality = default_modality or (stored.get("default_modality") if isinstance(stored, dict) else None)
    per_mod = {}
    for mname, adata in mdata.mod.items():
        ft = feature_types.get(mname) or _guess_feature_type(mname, adata)
        meta = adata.uns.get("viromosaic", {}) if isinstance(adata.uns.get("viromosaic", {}), dict) else {}
        meas = measurements.get(mname) or meta.get("measurement") or ("read_count" if _is_viral(ft) else "value")
        mod, n_nan, n_other = _modality_from_adata(mname, adata, feature_type=ft, measurement=meas, layer=None)
        if mname in smaps:
            mod.sample_map = smaps[mname].reindex(mod.obs_names).fillna(pd.Series(mod.obs_names, index=mod.obs_names)) \
                .rename("sample_id")
        _attach(data, mname, mod, adata.var, make_default=(mname == default_modality) or None)
        per_mod[mname] = {"feature_type": ft, "measurement": meas, "shape": list(mod.shape),
                          "n_nan_as_missing": n_nan, "n_nan_in_other_layers": n_other,
                          "states_from_file": STATES_LAYER in adata.layers}
    data.provenance.record("read_h5mu", {"feature_types": feature_types, "measurements": measurements},
                           input=_input_info(path), modalities=per_mod, note=_NAN_NOTE)
    return data


# -------------------------------------------------------------------- write
def _h5_safe(df: pd.DataFrame) -> pd.DataFrame:
    """Make metadata writable by anndata: datetimes → ISO strings, mixed objects → categoricals."""
    out = df.copy()
    for c in out.columns:
        s = out[c]
        if pd.api.types.is_datetime64_any_dtype(s):
            out[c] = s.dt.strftime("%Y-%m-%d").astype(object).where(s.notna(), None).astype("category")
        elif s.dtype == object or pd.api.types.is_string_dtype(s):
            vals = s.dropna()
            if len(vals) and vals.map(lambda v: isinstance(v, (bool, np.bool_))).all():
                out[c] = s.astype("boolean")
            else:
                out[c] = s.map(lambda v: None if v is None or (isinstance(v, float) and np.isnan(v)) else str(v)) \
                    .astype("category")
    out.columns = [str(c) for c in out.columns]
    out.index = out.index.astype(str)
    return out


def write_h5mu(data: MosaicData, path) -> None:
    """Write every modality to a MuData ``.h5mu`` file.

    ``X`` holds the raw layer with NaN at non-observed cells (so other tools see missing
    values as missing); exact state codes are kept in a ``vm_states`` layer. Viral modalities
    carry catalog feature metadata as ``var``; sample metadata goes to each modality's
    ``obs`` (plus a ``sample_id`` column) and to the global ``obs``. Samples without any
    assay, embeddings, phylogenies and selections are not written.
    """
    ad = _require("anndata")
    md = _require("mudata")
    mods = {}
    samples = data.samples
    for name, mod in data.modalities.items():
        X = mod.layer("raw").tocsr().astype(np.float64, copy=True)
        st = mod.states.tocoo()
        if st.nnz:
            X = X.tolil()
            X[st.row, st.col] = np.nan
            X = X.tocsr()
        obs = samples.reindex(mod.sample_map.to_numpy()).copy()
        obs.index = mod.obs_names
        obs.insert(0, "sample_id", mod.sample_map.to_numpy())
        if mod.is_viral and len(data.features.columns):
            var = data.features.reindex(mod.var_names)
        else:
            var = mod.var.reindex(mod.var_names)
        layers = {k: v.tocsr() for k, v in mod.layers.items() if k != "raw"}
        layers[STATES_LAYER] = mod.states.tocsr().astype(np.int8)
        a = ad.AnnData(X=X, obs=_h5_safe(obs), var=_h5_safe(var), layers=layers)
        a.uns["viromosaic"] = {"feature_type": mod.feature_type, "measurement": mod.measurement}
        mods[name] = a
    if not mods:
        raise ValueError("dataset has no modalities to write")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        mdata = md.MuData(mods)
    gidx = mdata.obs.index
    if len(samples.columns):
        g = _h5_safe(samples.reindex(gidx))
        for c in g.columns:
            mdata.obs[c] = g[c].to_numpy()
    mdata.uns["viromosaic"] = {"default_modality": data.default_modality or "",
                               "provenance": data.provenance.to_json()}
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        mdata.write(os.fspath(path))
    data.provenance.record("write_h5mu", {"path": os.fspath(path)}, modalities=list(mods))
