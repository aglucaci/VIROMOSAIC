"""Virus set enrichment (GSEA for viromes) on a synthetic three-cohort study.

    python examples/virus_set_enrichment/build.py [outdir]

The data come from ``vm.datasets.synthetic_cohorts()``, which plants four effects (and only
these): cases carry more viruses from human-pathogen families; cohort_3 has more
anelloviruses; cohort_2 more plant (dietary) viruses; and in cases, Escherichia phages rise
from visit 1 to visit 2. Each analysis below should recover one of them.

Writes tables (CSV), static figures (PNG) and enrichment.html with every view linked.
"""
from __future__ import annotations

import sys
import warnings
from pathlib import Path

import viromosaic as vm

OUT = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).parent / "output"
OUT.mkdir(parents=True, exist_ok=True)
warnings.simplefilter("ignore", UserWarning)

data = vm.datasets.synthetic_cohorts(seed=0)

# 1. virus sets: the curated pathogen / commensal / phage / plant split, plus phages by host genus
sets = vm.enrich.virus_sets(data)                                   # by="pathogen_commensal"
sets.update({f"{host} phages": m for host, m in vm.enrich.virus_sets(data, by="host_prediction").items()})
vm.enrich.set_table(sets).to_csv(OUT / "sets.csv", index=False)

# 2. within cohorts: cases vs controls, permuting labels only within each cohort
case = vm.enrich.gsea(data, sets, groupby="status", a="case", b="control", strata="cohort", n_perm=1000)
case.table.drop(columns="leading_edge").to_csv(OUT / "gsea_case_vs_control.csv", index=False)
print(case)

# 3. cohorts against each other (every pair)
cohorts = vm.enrich.gsea_contrasts(data, sets, groupby="cohort", contrasts="pairs", n_perm=1000)
cohorts.drop(columns="leading_edge").to_csv(OUT / "gsea_cohort_pairs.csv", index=False)

# 4. within people: visit 2 vs visit 1 in cases (paired by participant)
cases = data.subset(samples=data.samples.index[data.samples["status"] == "case"])
paired = vm.enrich.gsea(cases, sets, groupby="visit", a=2, b=1, pair_by="participant_id", n_perm=1000)
print(paired)

# 5. person to person: a score per sample and set; then groups, pairs and two people
ranks = vm.enrich.score_samples(data, sets, method="rank")          # competitive, depth-robust
levels = vm.enrich.score_samples(data, sets, method="level", add_to_data=False)   # self-contained
vm.enrich.compare_scores(data, levels, groupby="cohort").to_csv(OUT / "scores_by_cohort.csv", index=False)
two = vm.enrich.compare_samples(ranks, "C1_P01_V1", "C1_P20_V1")
two.to_csv(OUT / "person_C1_P01_vs_C1_P20.csv", index=False)
print(two.head(3).to_string(index=False))

people = ["C1_P01_V1", "C1_P02_V1", "C1_P03_V1", "C1_P20_V1", "C1_P21_V1", "C1_P22_V1",
          "C3_P01_V1", "C3_P02_V1", "C3_P20_V1", "C3_P21_V1"]
figs = {
    "gsea_pathogens": vm.pl.gsea_plot(case, "pathogen families"),
    "gsea_escherichia_paired": vm.pl.gsea_plot(paired, "Escherichia phages"),
    "map_cohorts": vm.pl.enrichment_map(cohorts, title="Cohort vs cohort (NES; red = higher in the first cohort)"),
    "map_all": vm.pl.enrichment_map([case, paired], title="Case vs control, and visit 2 vs 1 in cases"),
    "people": vm.pl.score_matrix(ranks, samples=people, title="Person to person: set z-scores (cases P01-03, controls P20-22)"),
    "scores_by_status": vm.pl.set_scores(data, ranks, "pathogen families", groupby="status"),
}
for name, fig in figs.items():
    fig.save(OUT / f"{name}.png", dpi=150)

dash = vm.Dashboard(data, title="Virus set enrichment (synthetic cohorts)")
for name in ("gsea_pathogens", "map_cohorts", "people", "scores_by_status", "gsea_escherichia_paired", "map_all"):
    dash.add(figs[name])
dash.save(OUT / "enrichment.html")
print("wrote", *sorted(p.name for p in OUT.iterdir()))
