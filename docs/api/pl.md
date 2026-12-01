# `viromosaic.pl`

Every function returns a [`Figure`](#viromosaic.pl.figure.Figure). See
[Figures & the visualization spec](../concepts/figures.md).

::: viromosaic.pl.figure.Figure
    options:
      heading_level: 2

## Community and abundance views

::: viromosaic.pl.views
    options:
      heading_level: 3
      members:
        - heatmap
        - tiled_heatmap
        - embedding
        - scatter
        - composition
        - diversity
        - prevalence
        - rank_abundance
        - rarefaction
        - accumulation
        - upset
        - beta_matrix
        - modality_comparison
        - associations

## Evolution, time and space

::: viromosaic.pl.evo
    options:
      heading_level: 3
      members:
        - phylogeny
        - trajectories
        - detection_timeline
        - geo_map
        - anatomy

## Genomes and alignments

::: viromosaic.pl.genomics
    options:
      heading_level: 3
      members:
        - genome
        - alignment

## Plugins

::: viromosaic.pl.custom
    options:
      heading_level: 3

## 3D views

::: viromosaic.pl.three_d
    options:
      heading_level: 3
      members:
        - embedding3d
        - modality_comparison3d
        - trajectories3d
        - prevalence3d
        - geo_map3d
        - coverage3d
        - embedding_terrain
        - phylogeny3d

## Virus set enrichment

::: viromosaic.pl.enrich
    options:
      heading_level: 3
      members:
        - gsea_plot
        - enrichment_map
        - score_matrix
        - set_scores
