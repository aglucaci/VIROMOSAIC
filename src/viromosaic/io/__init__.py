"""Data import and export."""
from __future__ import annotations

import os

from ..data.mosaic import MosaicData
from .tables import parse_taxonomy, read_fasta, read_gff3, read_newick, read_table
from .workspace import read_workspace, write_workspace
from .adapters import read_bracken, read_checkv, read_coverm, read_genomad, read_kraken2_report, read_vcontact
from .multimodal import from_anndata, read_h5ad, read_h5mu, read_zarr, write_h5mu
from .genomics import (Alignment, HyPhyResult, coverage_windows, read_alignment, read_bedgraph, read_depth,
                       read_hyphy, read_vcf)


def read(abundance=None, samples=None, *, features=None, taxonomy=None, genomes=None, annotations=None,
         phylogeny=None, participants=None, modality: str = "viral", feature_type: str = "viral_population",
         measurement: str = "read_count", orientation: str = "auto", na_tokens: dict | None = None,
         sample_key: str | None = None, feature_key: str | None = None) -> MosaicData:
    """Build a :class:`MosaicData` from generic files.

    Only ``abundance`` is required. ``abundance`` may also be a ``.vmz`` workspace,
    in which case it is simply loaded. Matrix orientation (samples × features or
    features × samples) is detected from the metadata ids unless given.
    """
    if abundance is not None and isinstance(abundance, (str, os.PathLike)):
        p = os.fspath(abundance)
        if p.endswith(".vmz") or (os.path.isdir(p) and os.path.exists(os.path.join(p, "manifest.json"))):
            return read_workspace(p)
    data = MosaicData()
    if samples is not None:
        data.add_metadata(samples, entity="sample", key=sample_key)
    if participants is not None:
        data.add_metadata(participants, entity="participant")
    if features is not None:
        data.add_metadata(features, entity="feature", key=feature_key)
    if taxonomy is not None:
        data.add_taxonomy(taxonomy, key=feature_key)
    if abundance is not None:
        data.add_modality(modality, abundance, feature_type=feature_type, measurement=measurement,
                          orientation=orientation, na_tokens=na_tokens)
    if genomes is not None:
        data.add_genomes(genomes)
    if annotations is not None:
        data.add_annotations(annotations)
    if phylogeny is not None:
        data.add_phylogeny(phylogeny)
    return data


__all__ = ["read", "read_workspace", "write_workspace", "read_table", "read_fasta", "read_gff3",
           "read_newick", "parse_taxonomy",
           "read_genomad", "read_checkv", "read_vcontact", "read_coverm", "read_kraken2_report", "read_bracken",
           "read_h5ad", "read_h5mu", "read_zarr", "write_h5mu", "from_anndata",
           "read_vcf", "read_bedgraph", "read_depth", "coverage_windows", "read_alignment", "Alignment",
           "read_hyphy", "HyPhyResult"]
