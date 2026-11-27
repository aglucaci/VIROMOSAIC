"""The ``.vmz`` workspace: a directory or zip archive of open formats.

Layout::

    manifest.json
    metadata/{samples,participants,features}.(parquet|tsv)
    modalities/<name>/{meta.json, obs_names.txt, var_names.txt, sample_map.tsv,
                       var.(parquet|tsv), states.npz, layers/<layer>.npz}
    embeddings/<name>.tsv     distances/<name>.tsv     phylogenies/<name>.nwk
    associations/<name>.tsv   genomes/genomes.fasta    annotations/annotations.tsv
    alignments/<name>.{fasta,json}                       genomics/{variants,coverage}.tsv
    selection/<name>/{meta.json, sites.tsv, branches.tsv}
    selections.json           provenance.json          visualization_settings.json      uns.json
"""
from __future__ import annotations

import datetime as _dt
import io
import json
import os
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp

from .._version import __version__
from ..data.modality import Modality
from ..data.mosaic import MosaicData, Selection
from ..data.provenance import Provenance

SCHEMA_VERSION = "1.0"


def _has_pyarrow() -> bool:
    try:
        import pyarrow  # noqa: F401

        return True
    except ImportError:
        return False


class _Store:
    def __init__(self, path, mode: str):
        self.path = Path(path)
        self.mode = mode
        self.is_zip = (mode == "r" and self.path.is_file()) or (mode == "w" and self.path.suffix == ".vmz"
                                                                 and not self.path.is_dir())
        if self.is_zip:
            self.zf = zipfile.ZipFile(self.path, mode, compression=zipfile.ZIP_DEFLATED)
            self._names = set(self.zf.namelist()) if mode == "r" else set()
        else:
            if mode == "w":
                self.path.mkdir(parents=True, exist_ok=True)

    def write(self, rel: str, data: bytes) -> None:
        if self.is_zip:
            self.zf.writestr(rel, data)
        else:
            p = self.path / rel
            p.parent.mkdir(parents=True, exist_ok=True)
            p.write_bytes(data)

    def read(self, rel: str) -> bytes:
        if self.is_zip:
            return self.zf.read(rel)
        return (self.path / rel).read_bytes()

    def exists(self, rel: str) -> bool:
        return rel in self._names if self.is_zip else (self.path / rel).exists()

    def close(self) -> None:
        if self.is_zip:
            self.zf.close()


def _write_table(store: _Store, rel: str, df: pd.DataFrame, fmt: str) -> None:
    if fmt == "parquet":
        buf = io.BytesIO()
        df.to_parquet(buf)
        store.write(f"{rel}.parquet", buf.getvalue())
    else:
        store.write(f"{rel}.tsv", df.to_csv(sep="\t").encode())


def _read_table(store: _Store, rel: str, fmt: str) -> pd.DataFrame:
    if fmt == "parquet":
        return pd.read_parquet(io.BytesIO(store.read(f"{rel}.parquet")))
    df = pd.read_csv(io.BytesIO(store.read(f"{rel}.tsv")), sep="\t", index_col=0)
    df.index = df.index.astype(str)
    return df


def _npz_bytes(m) -> bytes:
    buf = io.BytesIO()
    sp.save_npz(buf, sp.csr_matrix(m), compressed=True)
    return buf.getvalue()


def write_workspace(data: MosaicData, path, table_format: str = "auto") -> Path:
    """Write ``data`` to ``path`` (``*.vmz`` → zip archive, otherwise a directory)."""
    path = Path(path)
    if table_format == "auto":
        table_format = "parquet" if _has_pyarrow() else "tsv"
    if path.exists() and path.is_file():
        path.unlink()
    store = _Store(path, "w")
    try:
        manifest = {
            "format": "viromosaic-workspace",
            "schema_version": SCHEMA_VERSION,
            "software_version": __version__,
            "created": _dt.datetime.now(_dt.timezone.utc).isoformat(timespec="seconds"),
            "table_format": table_format,
            "default_modality": data.default_modality,
            "tables": [],
            "modalities": [],
            "embeddings": sorted(data.embeddings),
            "distances": sorted(data.distances),
            "phylogenies": sorted(data.phylogenies),
            "associations": sorted(data.associations),
            "has_genomes": bool(data.genomes),
            "has_annotations": data.annotations is not None,
            "alignments": sorted(getattr(data, "alignments", {}) or {}),
            "has_variants": getattr(data, "variants", None) is not None,
            "has_coverage": getattr(data, "coverage", None) is not None,
            "selection": sorted(getattr(data, "selection", {}) or {}),
        }
        for t in ("samples", "participants", "features"):
            df = getattr(data, t)
            if len(df.index) or len(df.columns):
                _write_table(store, f"metadata/{t}", df, table_format)
                manifest["tables"].append(t)
        for name, mod in data.modalities.items():
            base = f"modalities/{name}"
            store.write(f"{base}/meta.json", json.dumps({
                "name": name, "feature_type": mod.feature_type, "measurement": mod.measurement,
                "layers": list(mod.layers)}).encode())
            store.write(f"{base}/obs_names.txt", "\n".join(mod.obs_names).encode())
            store.write(f"{base}/var_names.txt", "\n".join(mod.var_names).encode())
            store.write(f"{base}/sample_map.tsv", mod.sample_map.to_frame().to_csv(sep="\t").encode())
            if len(mod.var.columns):
                _write_table(store, f"{base}/var", mod.var, table_format)
            store.write(f"{base}/states.npz", _npz_bytes(mod.states))
            for ln, X in mod.layers.items():
                store.write(f"{base}/layers/{ln}.npz", _npz_bytes(X))
            manifest["modalities"].append({"name": name, "feature_type": mod.feature_type,
                                           "measurement": mod.measurement, "layers": list(mod.layers),
                                           "shape": list(mod.shape), "has_var": bool(len(mod.var.columns))})
        for k, df in data.embeddings.items():
            store.write(f"embeddings/{k}.tsv", df.to_csv(sep="\t").encode())
        for k, df in data.distances.items():
            store.write(f"distances/{k}.tsv", df.to_csv(sep="\t").encode())
        for k, df in data.associations.items():
            store.write(f"associations/{k}.tsv", df.to_csv(sep="\t", index=False).encode())
        for k, nwk in data.phylogenies.items():
            store.write(f"phylogenies/{k}.nwk", nwk.encode())
        if data.genomes:
            store.write("genomes/genomes.fasta",
                        "".join(f">{k}\n{v}\n" for k, v in data.genomes.items()).encode())
        if data.annotations is not None:
            store.write("annotations/annotations.tsv", data.annotations.to_csv(sep="\t", index=False).encode())
        for k, aln in (getattr(data, "alignments", {}) or {}).items():
            store.write(f"alignments/{k}.fasta", "".join(f">{n}\n{s}\n" for n, s in zip(aln.names, aln.seqs)).encode())
            store.write(f"alignments/{k}.json", json.dumps({"alphabet": aln.alphabet, "annotations": aln.annotations},
                                                          default=str).encode())
        if getattr(data, "variants", None) is not None:
            store.write("genomics/variants.tsv", data.variants.drop(columns=["info"], errors="ignore")
                        .to_csv(sep="\t", index=False).encode())
        if getattr(data, "coverage", None) is not None:
            store.write("genomics/coverage.tsv", data.coverage.to_csv(sep="\t", index=False).encode())
        for k, r in (getattr(data, "selection", {}) or {}).items():
            meta = {x: r.get(x) for x in ("method", "tests", "tree", "seqid", "gene", "offset", "alignment", "codon")}
            store.write(f"selection/{k}/meta.json", json.dumps(meta, default=str).encode())
            for part in ("sites", "branches"):
                if r.get(part) is not None:
                    store.write(f"selection/{k}/{part}.tsv", r[part].to_csv(sep="\t", index=False).encode())
        store.write("selections.json", json.dumps([s.to_dict() for s in data.selections.values()], indent=2).encode())
        data.provenance.record("write_workspace", {"path": str(path), "table_format": table_format})
        store.write("provenance.json", data.provenance.to_json().encode())
        store.write("visualization_settings.json", json.dumps(data.visualization_settings, default=str).encode())
        store.write("uns.json", json.dumps(data.uns, default=str).encode())
        store.write("manifest.json", json.dumps(manifest, indent=2).encode())
    finally:
        store.close()
    return path


def read_workspace(path) -> MosaicData:
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(path)
    store = _Store(path, "r")
    try:
        manifest = json.loads(store.read("manifest.json"))
        if manifest.get("format") != "viromosaic-workspace":
            raise ValueError(f"{path} is not a VIROMOSAIC workspace")
        major = str(manifest.get("schema_version", "1.0")).split(".")[0]
        if major != SCHEMA_VERSION.split(".")[0]:
            raise ValueError(f"{path} uses workspace format {manifest.get('schema_version')}, but this VIROMOSAIC "
                             f"({__version__}) reads format {SCHEMA_VERSION.split('.')[0]}.x; upgrade VIROMOSAIC to read it")
        fmt = manifest["table_format"]
        data = MosaicData()
        for t in manifest.get("tables", []):
            df = _read_table(store, f"metadata/{t}", fmt)
            df.index.name = {"samples": "sample_id", "participants": "participant_id", "features": "feature_id"}[t]
            if t == "samples" and "collection_date" in df.columns:
                df["collection_date"] = pd.to_datetime(df["collection_date"], errors="coerce")
            setattr(data, t, df)
        for m in manifest["modalities"]:
            base = f"modalities/{m['name']}"
            obs = store.read(f"{base}/obs_names.txt").decode().split("\n")
            var = store.read(f"{base}/var_names.txt").decode().split("\n")
            obs = [] if obs == [""] else obs
            var = [] if var == [""] else var
            smap = pd.read_csv(io.BytesIO(store.read(f"{base}/sample_map.tsv")), sep="\t", index_col=0, dtype=str)
            states = sp.load_npz(io.BytesIO(store.read(f"{base}/states.npz")))
            layers = {ln: sp.load_npz(io.BytesIO(store.read(f"{base}/layers/{ln}.npz"))) for ln in m["layers"]}
            vdf = _read_table(store, f"{base}/var", fmt) if m.get("has_var") else None
            first = m["layers"][0]
            mod = Modality(m["name"], layers[first], obs, var, states=states, feature_type=m["feature_type"],
                           measurement=m["measurement"], sample_map=smap.iloc[:, 0], var=vdf, layer=first)
            for ln in m["layers"][1:]:
                mod.layers[ln] = layers[ln].tocsr()
            data.modalities[m["name"]] = mod
        data.default_modality = manifest.get("default_modality")
        for k in manifest.get("embeddings", []):
            df = pd.read_csv(io.BytesIO(store.read(f"embeddings/{k}.tsv")), sep="\t", index_col=0)
            df.index = df.index.astype(str)
            data.embeddings[k] = df
        for k in manifest.get("distances", []):
            df = pd.read_csv(io.BytesIO(store.read(f"distances/{k}.tsv")), sep="\t", index_col=0)
            df.index = df.index.astype(str)
            df.columns = df.columns.astype(str)
            data.distances[k] = df
        for k in manifest.get("associations", []):
            data.associations[k] = pd.read_csv(io.BytesIO(store.read(f"associations/{k}.tsv")), sep="\t")
        for k in manifest.get("phylogenies", []):
            data.phylogenies[k] = store.read(f"phylogenies/{k}.nwk").decode()
        if manifest.get("has_genomes"):
            name = None
            for line in store.read("genomes/genomes.fasta").decode().splitlines():
                if line.startswith(">"):
                    name = line[1:]
                    data.genomes[name] = ""
                elif name:
                    data.genomes[name] += line.strip()
        if manifest.get("has_annotations"):
            data.annotations = pd.read_csv(io.BytesIO(store.read("annotations/annotations.tsv")), sep="\t")
        if manifest.get("alignments"):
            from .genomics import Alignment

            for k in manifest["alignments"]:
                names, seqs = [], []
                for line in store.read(f"alignments/{k}.fasta").decode().splitlines():
                    if line.startswith(">"):
                        names.append(line[1:])
                        seqs.append("")
                    elif names:
                        seqs[-1] += line.strip()
                meta = json.loads(store.read(f"alignments/{k}.json"))
                data.alignments[k] = Alignment(names, seqs, meta.get("alphabet", ""), meta.get("annotations") or {})
        if manifest.get("has_variants"):
            data.variants = pd.read_csv(io.BytesIO(store.read("genomics/variants.tsv")), sep="\t")
        if manifest.get("has_coverage"):
            data.coverage = pd.read_csv(io.BytesIO(store.read("genomics/coverage.tsv")), sep="\t")
        for k in manifest.get("selection", []):
            meta = json.loads(store.read(f"selection/{k}/meta.json"))
            for part in ("sites", "branches"):
                rel = f"selection/{k}/{part}.tsv"
                meta[part] = pd.read_csv(io.BytesIO(store.read(rel)), sep="\t") if store.exists(rel) else None
            data.selection[k] = meta
        if store.exists("selections.json"):
            for s in json.loads(store.read("selections.json")):
                data.selections[s["name"]] = Selection.from_dict(s)
        if store.exists("provenance.json"):
            data.provenance = Provenance(json.loads(store.read("provenance.json")))
        if store.exists("visualization_settings.json"):
            data.visualization_settings = json.loads(store.read("visualization_settings.json"))
        if store.exists("uns.json"):
            data.uns = json.loads(store.read("uns.json"))
    finally:
        store.close()
    data.provenance.record("read_workspace", {"path": os.fspath(path)})
    return data
