# Workflows by research question

Each page starts from a question, shows a runnable example on `vm.datasets.synthetic()`
(plus `vm.datasets.add_synthetic_genomics` where genomes are needed), the figure it
produces, and the caveats that apply when interpreting it. All figures on these pages are
drawn from **synthetic data** with planted structure; they illustrate the views, not
biology.

| Question | Main tools | Page |
|---|---|---|
| Which viruses are most prevalent? | `tl.prevalence`, `pl.prevalence`, `pl.rank_abundance` | [Prevalence](prevalence.md) |
| Which viruses are unique to a group? | `tl.feature_sets`, `tl.intersections`, `pl.upset` | [Unique to a group](unique.md) |
| Do communities differ between environments? | `tl.alpha_diversity`, `tl.beta_diversity`, `tl.pcoa`, `stats.permanova`, `pl.beta_matrix` | [Communities](communities.md) |
| Where are viruses detected? | `pl.geo_map`, `pl.anatomy` | [Where detected](where.md) |
| Which viruses persist over time? | `pl.detection_timeline` | [Persistence](persistence.md) |
| How are viral populations related? | `pl.phylogeny`, `vm.phylo.Tree` | [Phylogeny](phylogeny.md) |
| Which viral genes are expressed? | `pl.modality_comparison`, `pl.genome`, `pl.alignment` | [Genomes & expression](genomes.md) |
| Are viruses associated with proteins? | `stats.association`, `pl.associations`, `pl.scatter` | [Multi-omics associations](multiomics.md) |
| Are patterns driven by sequencing depth? | `pl.rarefaction`, `pl.accumulation`, `pp.detection_threshold` | [Sequencing depth & QC](depth.md) |
| Which features remain unclassified? | `taxonomy_labels`, `aggregate`, `pl.composition` | [Unclassified](unclassified.md) |
| How do populations respond to an exposure? | `pl.trajectories` | [Exposure response](exposure.md) |
| My data are large | sparse paths, `vm.serve`, tiles | [Working at scale](scale.md) |
| Is a whole group of viruses (pathogens, commensals, phages of one host) enriched? | `enrich.gsea`, `enrich.score_samples`, `pl.gsea_plot`, `pl.enrichment_map` | [Virus set enrichment](enrichment.md) |
| Does a third axis add information? | `pl.embedding3d`, `pl.modality_comparison3d`, `pl.trajectories3d`, `pl.prevalence3d` | [3D views](three_d.md) |

## Common caveats

- **Detection is not presence.** A feature not detected in a sample may be present below
  the sequencing depth or detection threshold. Prevalence counts detections over
  *observed* assays only.
- **Detected in, not infects.** A virus detected in samples from a site or location was
  sequenced from that material; this is not evidence of infection of that site or of a host.
- **Correlation is not causation.** Associations are pairwise correlations without
  adjustment for confounders, repeated measures or compositionality.
- **Synthetic data have planted structure.** Effects on these pages are large by
  construction; real data are usually noisier.
