# VIROMOSAIC

**Scalable and interpretable visual analytics for viral metagenomics and metatranscriptomics.**

VIROMOSAIC takes the output of any viral discovery pipeline (an abundance matrix plus
whatever metadata you have), lets you attach further measurement layers (viral RNA,
proteomics, metabolomics, clinical tables), and produces linked interactive views,
publication figures and self-documenting reports. It does not depend on a particular
upstream pipeline.

It is a Python package with a small TypeScript/JavaScript renderer shipped inside it.
Users of the Python package need neither Node.js nor network access.

!!! warning "Status: development version, 1.0 in preparation"
    The Python core, data model, analyses, static export, linked HTML explorer, reports
    and CLI work and are tested. Until 1.0 is released, APIs may still change; from 1.0 the
    public API follows semantic versioning (see the [Changelog](changelog.md)). See
    [Benchmarks & limitations](limitations.md) for what is not built or not yet validated.

```python
import viromosaic as vm

data = vm.datasets.synthetic()            # synthetic, clearly labelled demo data
vm.pp.normalize(data, method="relative_abundance")
vm.tl.alpha_diversity(data)
fig = vm.pl.diversity(data, metric="shannon", groupby="site")
fig.save("diversity.svg")                 # or .png / .pdf / .html / .json
```

## Design principles

These are properties of the current code, not aspirations; each links to where it is
explained.

**Missing is not zero.**
:   Every cell of every modality carries an [observation state](concepts/data-model.md#observation-states):
    observed (including observed zeros), missing (NA), below detection, not assayed or
    filtered. Tokens such as `NA` and `<LOD` in input tables are kept as states.
    Prevalence, diversity, distances and associations use observed cells only, and every
    figure draws non-observed cells distinctly.

**Assays are not samples.**
:   Each modality maps assay ids (libraries, mass-spectrometry runs) to biological
    `sample_id`s through a [`sample_map`](concepts/data-model.md#assays-samples-and-replicates).
    Technical replicates are averaged; a sample with no assay in a modality is
    `NOT_ASSAYED`, not zero.

**Unclassified stays visible.**
:   Features without a classification at a rank are labelled by their deepest classified
    ancestor (e.g. *Unclassified Caudoviricetes*) and are never folded into "Other".
    See [Which features remain unclassified?](workflows/unclassified.md).

**Provenance everywhere.**
:   Each operation is appended to a provenance log, with checksums of input files. Each
    figure carries a Methods panel (inputs, normalisation, filters, missing-data counts)
    and the Python call that reproduces it. See [Provenance & reproducibility](concepts/provenance.md).

**Linked selections.**
:   Selecting samples or features in any view highlights them in every other view on the
    page. Selections are named objects that round-trip between the browser and Python.
    See [Explorer UI](interactive/explorer.md).

**Multiscale aggregation.**
:   Matrices larger than the screen are aggregated into blocks that keep *n, mean, sd,
    min, max, prevalence, zeros, missing*, so a rare but strongly detected feature is not
    averaged away. See [Renderers](concepts/renderers.md) and [Working at scale](workflows/scale.md).

## What VIROMOSAIC is not

- **Not a tree-inference tool.** Phylogenies are imported (Newick/Nexus) and visualised;
  they are not inferred.
- **Not a mapping/GIS tool.** Maps use your coordinates and optional GeoJSON outlines; no
  basemap or remote tile is fetched.
- **Not a causal-inference tool.** Associations are pairwise correlations with effect
  sizes, confidence intervals and multiple-testing control. Compositional effects,
  repeated measures and confounders are not modelled; correlations are not causal.
- **Not a host-range claim.** Maps and anatomy views show where a virus was *detected in
  samples*, not where it infects.
- **Not a viral discovery pipeline.** It starts from the outputs of tools such as
  geNomad, CheckV, vConTACT, CoverM, Kraken2 and Bracken (see
  [Pipeline adapters](importing/adapters.md)).

## Where to go next

| If you want to... | Read |
|---|---|
| install it | [Install](install.md) |
| see the whole flow on synthetic data | [Quickstart](quickstart.md) |
| answer a specific research question | [Workflows by question](workflows/index.md) |
| load your own tables or pipeline outputs | [Importing data](importing/tables.md) |
| use the browser explorer or a notebook | [Interactive use](interactive/explorer.md) |
| run it from Snakemake/Nextflow | [CLI reference](cli.md) |
| look up a function | [API reference](api/index.md) |
