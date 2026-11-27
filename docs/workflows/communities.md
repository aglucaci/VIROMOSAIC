# Do viral communities differ between environments?

Three complementary views: **alpha diversity** (within-sample), **beta diversity**
(between samples: ordination and the dissimilarity matrix), and a **PERMANOVA** test of
group separation on the same distance matrix.

## Alpha diversity

```python
import viromosaic as vm

data = vm.datasets.synthetic(seed=0)
vm.tl.alpha_diversity(data, metrics=("richness", "shannon", "simpson", "pielou", "chao1"))
print(vm.stats.compare_groups(data, "shannon", groupby="site"))
vm.pl.diversity(data, metric="shannon", groupby="site").save("diversity_site.png", dpi=110)
```

![Shannon diversity by site](../assets/figures/diversity_site.png)

*Synthetic data.*

`compare_groups` uses a Mann–Whitney test for two groups and Kruskal–Wallis otherwise, and
returns the statistic, p-value, group sizes and medians. Alpha metrics are computed over
observed cells; `n_nonobserved` (in `data.samples`) says how many cells were excluded per
sample, so incompletely observed samples can be recognised.

## Beta diversity, ordination and PERMANOVA

```python
vm.pp.normalize(data, method="relative_abundance")
key = vm.tl.beta_diversity(data, metric="braycurtis")       # uses relative_abundance if present
vm.tl.pcoa(data, distance=key)
print(vm.stats.permanova(data, groupby="site", distance=key, permutations=499))
print(data.uns["embeddings"]["pcoa"]["variance_explained"][:2])
first_visit = data.query_samples("timepoint == 1")         # subsets the stored distances too
vm.pl.beta_matrix(first_visit, groupby="site").save("beta_matrix_site.png", dpi=110)
```

![Bray–Curtis dissimilarity matrix grouped by site](../assets/figures/beta_matrix_site.png)

*Synthetic data, first visit only. Samples are grouped by site and clustered within the matrix view.*

Metrics: `braycurtis`, `jaccard`, `aitchison` (CLR distance with `pseudocount`) and
`euclidean`. For an Aitchison PCA instead of PCoA:

```python
vm.pp.normalize(data, method="clr")                 # dense; refuses above max_dense_cells
vm.tl.pca(data, layer="clr", n_components=5)
vm.pl.embedding(data, basis="pca", color="site").save("pca_clr.svg")
```

## Interpretation caveats

- **Pairwise-complete distances.** When some cells are not observed, each pair of samples is
  compared over features observed in both. Distances between incompletely observed samples
  rest on fewer features.
- **PCoA of non-Euclidean distances** (e.g. Bray–Curtis) has negative eigenvalues; their
  share is stored in `data.uns["embeddings"]["pcoa"]["negative_eigenvalue_fraction"]` and
  shown in the figure notes when relevant. Variance explained is relative to the positive
  eigenvalues.
- **PERMANOVA** is sensitive to differences in dispersion as well as location, and here is
  one-way only (no covariates, no strata for repeated measures). The synthetic data have
  three visits per participant, so samples are not independent; the p-value is optimistic.
- **PCA on CLR** imputes the feature mean at non-observed cells for the decomposition only;
  the number of imputed cells is recorded in provenance.
- Bray–Curtis, Aitchison and Euclidean need a dense samples × features array and refuse
  beyond `max_dense_cells` (default 2 × 10⁸ cells); Jaccard and PCA have sparse paths
  ([Working at scale](scale.md)).
