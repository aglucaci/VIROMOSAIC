# AnnData, MuData and Zarr

Interchange with the scverse ecosystem. Requires `pip install "viromosaic[anndata]"`
(`anndata`, `mudata`, `zarr`).

## Mapping

| AnnData | VIROMOSAIC |
|---|---|
| `obs` (observations) | assays; their names are sample ids unless `obs["sample_id"]` maps them to biological samples. Columns become sample metadata |
| `var` | catalog feature metadata for viral modalities; `Modality.var` otherwise |
| `X`, `layers` | modality layers, kept sparse (`layer=` picks the primary one; default `X`) |
| `obsm` 2-D arrays | `data.embeddings` (`X_umap` → `umap`), single AnnData only |

**AnnData has no observation states.** On reading, NaN cells become `MISSING` and every
other cell, including implicit sparse zeros, is `OBSERVED`. This assumption is recorded in
provenance. Below-detection or not-assayed information that was encoded some other way is
not recovered. Files written by `write_h5mu` carry the exact state codes in a `vm_states`
layer, which the readers restore.

## Example

```python
import numpy as np
import pandas as pd
import scipy.sparse as sp
import anndata as ad
import viromosaic as vm

X = sp.csr_matrix(np.array([[5, 0, 2], [0, 3, 0], [1, 1, 9]], dtype=float))
adata = ad.AnnData(X=X,
                   obs=pd.DataFrame({"site": ["gut", "oral", "gut"]}, index=["S1", "S2", "S3"]),
                   var=pd.DataFrame({"family": ["Microviridae", None, "Inoviridae"]}, index=["v1", "v2", "v3"]))
adata.obsm["X_umap"] = np.random.default_rng(0).normal(size=(3, 2))
adata.write_h5ad("virome.h5ad")

data = vm.io.read_h5ad("virome.h5ad", modality="viral_dna")
print(data)
print(list(data.embeddings))
```

`vm.io.from_anndata(adata, data=None, ...)` converts an in-memory object; `read_zarr(path)`
reads an AnnData Zarr store with the same options.

## MuData round trip

```python
synth = vm.datasets.synthetic(n_participants=6, n_features=80, seed=5)
vm.io.write_h5mu(synth, "synthetic.h5mu")
back = vm.io.read_h5mu("synthetic.h5mu")
print(back)
same = (back.modality("viral_dna").state_counts() == synth.modality("viral_dna").state_counts())
print("state counts preserved:", same)
```

Each modality's `obs` carries a `sample_id` column, so assays whose ids differ from sample ids
(proteomics runs `MS0000`, RNA libraries `..._RNA`) map back to their biological samples:

```python
print(back.n_samples, "==", synth.n_samples)
```

`write_h5mu` writes every modality: `X` is the raw layer with NaN at non-observed cells (so
other tools see missing values as missing), `vm_states` holds the exact state codes, viral
modalities carry the feature catalog as `var`, and sample metadata goes to each modality's
`obs` (plus a `sample_id` column) and to the global `obs`. **Not written:** samples without
any assay, embeddings, phylogenies and selections; use a [`.vmz` workspace](workspace.md)
for a complete copy.

`read_h5mu(path, *, feature_types=None, measurements=None, default_modality=None)` turns
every `mod` into a modality. The feature type per modality is `feature_types[name]`, else
what `write_h5mu` stored, else `viral_population` when the name looks viral (contains
`vir`, `phage` or `votu`), else the modality name. Per-modality obs columns are added as
`<mod>_<col>` (a `:` would break pandas queries), skipping duplicates of global columns.
