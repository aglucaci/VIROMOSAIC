"""VIROMOSAIC: scalable and interpretable visual analytics for viral metagenomics.

    import viromosaic as vm
    data = vm.read(abundance="viral_abundance.tsv", samples="sample_metadata.tsv")
    data.validate()
    vm.pl.heatmap(data).show()
"""
from ._version import __version__
from .data import Modality, MosaicData, ObsState, Selection, ValidationReport
from .io import read, read_workspace, write_workspace
from . import datasets, enrich, io, pl, plugins, pp, report, stats, tl, widgets  # noqa: E402
from .dashboard import Dashboard, explore  # noqa: E402
from .server import serve  # noqa: E402

__all__ = ["__version__", "MosaicData", "Modality", "ObsState", "Selection", "ValidationReport", "Dashboard",
           "read", "read_workspace", "write_workspace", "explore", "serve",
           "io", "pp", "tl", "pl", "stats", "enrich", "report", "plugins", "datasets", "widgets"]
