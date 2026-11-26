"""End-to-end example on synthetic data: python examples/scripts/quickstart.py [outdir]"""
import sys
from pathlib import Path

import viromosaic as vm

out = Path(sys.argv[1] if len(sys.argv) > 1 else "viromosaic_example")
out.mkdir(exist_ok=True)

data = vm.datasets.synthetic(seed=0)
print(data.validate())

vm.pp.filter_features(data, min_prevalence=0.02)
vm.pp.normalize(data, method="relative_abundance")
vm.tl.alpha_diversity(data, metrics=["richness", "shannon", "simpson"])
vm.tl.beta_diversity(data, metric="braycurtis")
vm.tl.pcoa(data)
print(vm.stats.permanova(data, "site"))

vm.pl.heatmap(data, groupby="site", top_features=150).save(out / "heatmap.svg")
vm.pl.embedding(data, color="site").save(out / "pcoa.pdf")
vm.pl.composition(data, rank="family", groupby="site").save(out / "composition.png", dpi=200)

vm.stats.association(data, x_modality="viral_dna", y_modality="proteomics",
                     x_layer="relative_abundance", min_pairs=30)

dash = vm.Dashboard(data, title="Synthetic virome")
dash.add(vm.pl.embedding(data, color="site"))
dash.add(vm.pl.diversity(data, metric="shannon", groupby="site"))
dash.add(vm.pl.composition(data, rank="family", groupby="site"))
dash.add(vm.pl.associations(data))
dash.add(vm.pl.heatmap(data, groupby="site", top_features=150))
dash.save(out / "dashboard.html")

vm.report.create(data, output=out / "report.html", title="Synthetic virome report")
data.write(out / "study.vmz")
print(f"outputs in {out.resolve()}")
