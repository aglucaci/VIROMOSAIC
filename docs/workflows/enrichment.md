# Are pathogen, commensal or phage sets enriched?

**Virus set enrichment** carries Gene Set Enrichment Analysis (GSEA) from expression studies
to viromes. In cancer GSEA, genes are ranked by how well they separate two phenotypes, and a
*set* of genes (a pathway) is tested for whether its members gather at the top or the bottom
of that ranking. Here the ranked units are viruses and the sets are groups of viruses that
share a property:

- **pathogen vs commensal**: families containing human pathogens, the commensal eukaryotic
  virome (anelloviruses, redondoviruses), bacteriophages, plant (usually dietary) viruses;
- phages of one **bacterial host** genus (*Bacteroides*, *Escherichia*, ...);
- **lifestyle** (temperate vs virulent), **integrated prophages**, **genome type** (RNA vs DNA);
- any **family**, clade or list of vOTUs you define.

A set can shift as a whole even when no single virus in it passes a per-virus test, which is
the reason GSEA exists.

## The three comparisons

| Question | Function | Design |
|---|---|---|
| Cases vs controls in a cohort, or pooled across cohorts | `vm.enrich.gsea(..., strata="cohort")` | permute labels within each cohort |
| Cohort against cohort | `vm.enrich.gsea_contrasts(..., groupby="cohort")` | every pair, or each vs the rest |
| The same people at two visits or sites | `vm.enrich.gsea(..., pair_by="participant_id")` | random sign flips of person differences |
| Person against person | `vm.enrich.score_samples` + `compare_samples` | per-sample scores against random sets |

The examples use `vm.datasets.synthetic_cohorts()`: three synthetic cohorts with cases and
controls at two visits. It plants four effects and only these: cases carry more viruses from
pathogen families; cohort 3 has more anelloviruses; cohort 2 more plant viruses; and in
cases, *Escherichia* phages rise from visit 1 to visit 2. Every analysis below should find
one of them.

## Sets

```python
import viromosaic as vm

data = vm.datasets.synthetic_cohorts(seed=0)
sets = vm.enrich.virus_sets(data)                         # pathogen / commensal / phage / plant / ...
sets.update({f"{host} phages": m for host, m in vm.enrich.virus_sets(data, by="host_prediction").items()})
print(vm.enrich.set_table(sets)[["set", "size"]].to_string(index=False))
```

The curated split works at **family level**, which is coarse: most members of some
pathogen-containing families never infect people, and *Retroviridae* hits in metagenomes are
often endogenous retroviruses. The lists are `vm.enrich.HUMAN_PATHOGEN_FAMILIES`,
`HUMAN_COMMENSAL_FAMILIES`, `PLANT_VIRUS_FAMILIES` and `PHAGE_CLASSES`. Curate them for your
study, or pass your own `{"name": [feature ids]}`.

## Within a cohort, and pooled across cohorts

```python
case = vm.enrich.gsea(data, sets, groupby="status", a="case", b="control", strata="cohort", n_perm=1000)
print(case.table[["set", "size", "NES", "pvalue", "qvalue", "direction"]].head(4).to_string(index=False))
vm.pl.gsea_plot(case, "pathogen families").save("gsea_pathogens.png", dpi=110)
```

![Running enrichment score for pathogen families, cases vs controls](../assets/figures/enrich_gsea_pathogens.png)

*Synthetic data. The curve climbs while it passes members (ticks) and falls between them; the
peak is the enrichment score, and the members before it are the **leading edge**: the
viruses that drive the result (`case.table["leading_edge"]`).*

How it is computed:

1. Each virus is ranked by GSEA's signal-to-noise, (μ<sub>a</sub> − μ<sub>b</sub>) / (σ<sub>a</sub> + σ<sub>b</sub>), of
   log-normalised abundance. `transform="auto"` uses log for depth-normalised measurements
   (RPM, CPM, relative abundance) and CLR for raw read counts; `"detection"` ranks by
   detection-rate difference.
2. **Only observed cells count.** Missing, below-detection and not-assayed cells are left out,
   not read as zero, and a virus needs `min_observed` (3) observed samples per group to be
   ranked.
3. The enrichment score (ES) is the weighted running-sum statistic of Subramanian et al.
   (2005). Sample labels are permuted `n_perm` times, within `strata` when given. Permuting
   samples rather than viruses keeps the correlation between viruses intact.
4. NES = ES ÷ mean same-sign permuted ES; `pvalue` is the permutation p; `qvalue` is
   Benjamini-Hochberg across sets. With *k* permutations the smallest p is about 2/*k*, so use
   at least 1,000.

!!! note "Compositional data"
    CLR values are relative to each sample's other viruses, so when one set rises the others
    fall. With `transform="clr"`, a set with the opposite sign can be a consequence of the
    real effect rather than a separate one; results computed this way carry a note saying so.
    On this dataset CLR reports phage sets falling in cases, which was not planted; log does
    not.

## Cohort against cohort

```python
pairs = vm.enrich.gsea_contrasts(data, sets, groupby="cohort", contrasts="pairs", n_perm=1000)
print(pairs.query("qvalue_all < 0.05")[["comparison", "set", "NES", "qvalue_all"]].to_string(index=False))
vm.pl.enrichment_map(pairs).save("enrichment_cohorts.png", dpi=110)
```

![Sets × cohort comparisons](../assets/figures/enrich_map_cohorts.png)

*Red = higher in the first cohort of the comparison, blue = in the second; larger dots =
smaller q; outlined = q < 0.05. q-values are corrected over all comparisons × sets.*

## Within people: visit 2 vs visit 1

```python
cases = data.subset(samples=data.samples.index[data.samples["status"] == "case"])
paired = vm.enrich.gsea(cases, sets, groupby="visit", a=2, b=1, pair_by="participant_id", n_perm=1000)
print(paired.table[["set", "NES", "qvalue"]].head(3).to_string(index=False))
```

Each person contributes their own difference (visit 2 − visit 1, averaging when a person has
several samples per group). Significance comes from flipping the sign of whole persons'
differences at random, so between-person variation cancels.

## Person to person

```python
ranks = vm.enrich.score_samples(data, sets, method="rank")
print(vm.enrich.compare_samples(ranks, "C1_P01_V1", "C1_P20_V1").head(3).round(3).to_string(index=False))
people = ["C1_P01_V1", "C1_P02_V1", "C1_P03_V1", "C1_P20_V1", "C1_P21_V1", "C1_P22_V1"]
vm.pl.score_matrix(ranks, samples=people).save("people.png", dpi=110)
```

![Per-sample set z-scores for six people](../assets/figures/enrich_people.png)

*Synthetic data. Cases (P01–P03) against controls (P20–P22): the controls' pathogen-family
scores are strongly negative.*

`score_samples` gives every sample a score for every set:

| `method` | Score | Kind |
|---|---|---|
| `"rank"` | 2·AUC − 1: do the set's members outrank the sample's other observed viruses? `z` is exact against random sets of the same size in that sample. | competitive; robust to depth |
| `"level"` | mean log abundance of the set's observed members | self-contained |
| `"share"` | the set's share of the sample's viral abundance | competitive |
| `"detected"` | fraction of the set's observed members that are detected | self-contained |

A **competitive** score asks whether the set is unusually high *within this person's
virome*, so it falls when another set rises. A **self-contained** score asks whether the
set itself changed. Scores are written to sample columns `set_score:<set>`, so they work in
every view, filter and test:

```python
levels = vm.enrich.score_samples(data, sets, method="level", add_to_data=False)
print(vm.enrich.compare_scores(data, levels, groupby="cohort")[["set", "test", "effect", "qvalue"]].head(3)
      .round(4).to_string(index=False))
fig = vm.pl.set_scores(data, ranks, "pathogen families", groupby="status")
```

`compare_scores` runs Mann-Whitney for two groups (effect = rank-biserial), Kruskal-Wallis
for several (effect = ε²), or Wilcoxon signed-rank with `pair_by`. `compare_samples`
contrasts two people's z-scores; with one sample per person that is a description, not a
population inference.

## Interactive

`examples/virus_set_enrichment/build.py` writes all of this, plus `enrichment.html` with the
views linked. Click a tick or the **Leading edge** button to select those viruses
everywhere; click a row of the enrichment map to select a set; click a person's column to
select that sample.
