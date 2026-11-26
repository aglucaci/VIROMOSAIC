"""Visualization functions. Every function returns a :class:`~viromosaic.pl.figure.Figure`."""
from __future__ import annotations

from .figure import Figure
from .evo import anatomy, detection_timeline, geo_map, phylogeny, trajectories
from .genomics import alignment, genome
from .views import (associations, composition, diversity, embedding, heatmap, modality_comparison, prevalence,
                    rank_abundance, scatter, rarefaction, accumulation, upset, beta_matrix, tiled_heatmap)


def custom(name: str, *args, title: str | None = None, height: int = 440, **kwargs) -> Figure:
    """Build a figure from a registered visualization plugin."""
    from ..plugins import get_visualization

    plugin = get_visualization(name)
    payload = plugin.builder(*args, **kwargs)
    missing = [f for f in plugin.required_fields if f not in payload and f not in kwargs]
    spec = {"view": name, "title": title or name.replace("_", " ").title(), "height": height,
            "call": {"function": "vm.pl.custom", "kwargs": {"name": name}}, "provenance": [], "notes": []}
    if missing:
        spec["notes"].append(f"plugin payload lacks declared fields: {missing}")
    return Figure(spec, payload)


__all__ = ["Figure", "heatmap", "embedding", "composition", "diversity", "prevalence", "rank_abundance",
           "modality_comparison", "associations", "scatter", "rarefaction", "accumulation", "upset",
           "beta_matrix", "tiled_heatmap", "phylogeny", "trajectories", "detection_timeline", "geo_map", "anatomy",
           "genome", "alignment", "custom"]
