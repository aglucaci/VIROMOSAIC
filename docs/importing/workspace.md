# The `.vmz` workspace

A workspace is a complete, portable copy of a dataset in open formats: a **zip archive**
when the path ends in `.vmz` (and is not an existing directory), otherwise a **directory**
with the same layout. Nothing in it is a Python pickle; every file can be read with
standard tools.

```python
import viromosaic as vm

data = vm.datasets.synthetic(n_participants=8, n_features=100, seed=7)
vm.datasets.add_synthetic_genomics(data, n_genomes=2, n_aligned=10, seed=7)
vm.pp.normalize(data, method="relative_abundance")
data.save_selection("gut", samples=data.obs_table().query("site == 'gut'").index)

data.write("study.vmz")                  # zip
data.write("study_dir")                  # directory, same layout
again = vm.read_workspace("study.vmz")   # also: vm.read("study.vmz")

import zipfile
names = sorted(zipfile.ZipFile("study.vmz").namelist())
print(len(names), "files, e.g.", [n for n in names if n.startswith(("manifest", "modalities/viral_dna"))])
print(again.modality().layers.keys(), list(again.selections), list(again.selection))
```

## Layout

```text
manifest.json                      format, schema_version, software_version, created, table_format, contents
metadata/samples.(parquet|tsv)     metadata/participants.*   metadata/features.*
modalities/<name>/meta.json        name, feature_type, measurement, layers
modalities/<name>/obs_names.txt    assay ids, one per line
modalities/<name>/var_names.txt    feature ids, one per line
modalities/<name>/sample_map.tsv   assay_id → sample_id
modalities/<name>/var.(parquet|tsv)        (non-viral feature metadata, if any)
modalities/<name>/states.npz       observation states (scipy.sparse, int8)
modalities/<name>/layers/<layer>.npz       one file per layer (scipy.sparse CSR)
embeddings/<name>.tsv              distances/<name>.tsv        associations/<key>.tsv
phylogenies/<name>.nwk             genomes/genomes.fasta       annotations/annotations.tsv
alignments/<name>.fasta + .json    genomics/variants.tsv       genomics/coverage.tsv
selection/<name>/meta.json, sites.tsv, branches.tsv          (HyPhy results)
selections.json                    saved selections / bookmarks
provenance.json                    the full provenance log
visualization_settings.json        uns.json
```

- **Tables** are Parquet when `pyarrow` is installed and TSV otherwise
  (`write_workspace(data, path, table_format="auto" | "parquet" | "tsv")`); the choice is
  recorded in the manifest.
- **Matrices** are `scipy.sparse.save_npz` files (compressed), readable with
  `scipy.sparse.load_npz`.
- `uns.json` is written with `default=str`: values that are not JSON-serialisable (arrays,
  DataFrames) come back as strings. Keep important results in the dedicated slots
  (embeddings, distances, associations) rather than `uns`.
- The `info` column of variant tables (per-record dicts) is not written.

## Manifest

The manifest is described by
[`schemas/workspace.schema.json`](https://github.com/aglucaci/VIROMOSAIC/blob/main/schemas/workspace.schema.json):
`format` (`"viromosaic-workspace"`), `schema_version` (currently `"1.0"`),
`software_version`, `created`, `table_format`, `default_modality`, `tables`, `modalities`
(name, feature type, measurement, layers, shape), and lists of `embeddings`,
`distances`, `phylogenies`, `associations`, plus `has_genomes`, `has_annotations`. The
writer also records `alignments`, `has_variants`, `has_coverage` and `selection`, which
the schema allows but does not yet list.

```python
import json
manifest = json.loads(zipfile.ZipFile("study.vmz").read("manifest.json"))
print({k: manifest[k] for k in ("format", "schema_version", "table_format", "default_modality")})
```

## Reading outside Python

```python
import io
import scipy.sparse as sp
z = zipfile.ZipFile("study.vmz")
X = sp.load_npz(io.BytesIO(z.read("modalities/viral_dna/layers/raw.npz")))
S = sp.load_npz(io.BytesIO(z.read("modalities/viral_dna/states.npz")))
assays = z.read("modalities/viral_dna/obs_names.txt").decode().split("\n")
print(X.shape, S.nnz, "non-observed cells", assays[:2])
```

Rows of every matrix follow `obs_names.txt` and columns follow `var_names.txt`. A non-zero
entry in `states.npz` is an observation-state code (1 missing, 2 below detection, 3 not
assayed, 4 filtered); values at those cells are not stored.

## Versioning

Workspaces record the VIROMOSAIC version that wrote them and a workspace `schema_version`.
`read_workspace` refuses a workspace whose schema major version differs from the one it
supports, with a message asking you to upgrade. Writing a workspace is itself a provenance
step (`write_workspace`).
