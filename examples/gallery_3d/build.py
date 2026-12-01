"""Gallery of VIROMOSAIC's 3D views, on synthetic data.

    python examples/gallery_3d/build.py [outdir]

Writes, per view, an interactive HTML page and a static PNG (3D view plus its readable 2D
counterpart), gallery.html (Canvas 3D views, linked) and gallery_gpu.html (WebGL views, linked).

Canvas 2D renderer
1. embedding3d            - samples in PC1-PC3
2. modality_comparison3d  - one point per city x family across three assays
3. trajectories3d         - detection over time, one ribbon per body site
4. prevalence3d           - Fig. 2 redesign panel c in 3D (and why the 2D version reads better)

WebGL renderer (deck.gl)
5. geo_map3d              - detection rate as lit columns over a map, base disc = sampling effort
6. coverage3d             - read-depth landscape along a genome, terraces per body site
7. embedding_terrain      - where in community space a virus is found (kernel surface + samples)
8. phylogeny3d            - circular tree laid flat with a prevalence column on each tip
"""
from __future__ import annotations

import runpy
import sys
from pathlib import Path

import numpy as np
import pandas as pd

import viromosaic as vm

HERE = Path(__file__).parent
OUT = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE / "output"
OUT.mkdir(parents=True, exist_ok=True)


def save(fig, name):
    fig.save(OUT / f"{name}.html")
    fig.save(OUT / f"{name}.png", dpi=150)
    return fig


# --------------------------------------------------- 1 + 3: a longitudinal cohort
cohort = vm.datasets.synthetic(seed=0)
vm.tl.pca(cohort, n_components=5)
f1 = save(vm.pl.embedding3d(cohort, basis="pca", color="site", title="Samples in PC1-PC3, by body site"),
          "1_embedding3d")
prev = vm.tl.prevalence(cohort).sort_values("prevalence")
feature = prev.iloc[-30]["feature_id"]
f3 = save(vm.pl.trajectories3d(cohort, feature=feature, time="timepoint", site="site", value="detection",
                               title=f"Detection of {feature} over visits, by body site"), "3_trajectories3d")

# ------------------------------------------- 2 + 4: the wastewater Fig. 2 data set
ws = HERE.parent / "wastewater_fig2_redesign" / "output" / "wastewater.vmz"
if not ws.exists():
    runpy.run_path(str(HERE.parent / "wastewater_fig2_redesign" / "build.py"), run_name="__main__")
w = vm.io.read_workspace(ws)

# a third assay for the 3D comparison: RNA shotgun (metatranscriptomics), simulated.
# RNA-genome families are detected more readily, DNA-genome families less (an assumption).
rng = np.random.default_rng(11)
sg = w.modality("shotgun").aligned(w.samples.index)
v, st = sg.to_dense()
v = np.where(st == 0, v, 0.0)
is_rna = (w.features.reindex(sg.var_names)["genome"] == "RNA").to_numpy()
scale = np.where(is_rna, 8.0, 0.08)[None, :] * 10 ** rng.normal(0, 0.5, v.shape)
detect = rng.random(v.shape) < np.where(is_rna, 0.9, 0.45)[None, :]
rna = pd.DataFrame(np.where(detect, v * scale, 0.0), index=sg.sample_ids, columns=sg.var_names)
w.add_modality("rna_shotgun", rna, feature_type="viral_family", measurement="normalized_rpm",
               orientation="samples_by_features")

f2 = save(vm.pl.modality_comparison3d(w, x="shotgun", y="capture", z="rna_shotgun", color="host",
                                      title="One point per city x family: shotgun, capture and RNA"),
          "2_modality_comparison3d")
vertebrate = list(w.features.index[w.features["host"] == "Vertebrate"])
f4 = save(vm.pl.prevalence3d(w, groupby="continent", modality="capture", features=vertebrate,
                             title="Vertebrate virus families: detection rate by continent (capture)"),
          "4_prevalence3d")

dash = vm.Dashboard(title="VIROMOSAIC 3D gallery (synthetic data)")
for f in (f1, f3, f2, f4):
    dash.add(f)
dash.save(OUT / "gallery.html")

# --------------------------------------------------------------- WebGL scene views
# 5: cities need coordinates; synthetic ones inside rough continent boxes, plus a graticule
boxes = {"Asia": (70, 140, 5, 50), "Europe": (-10, 35, 37, 60), "North America": (-122, -72, 25, 50),
         "Africa": (-15, 40, -30, 30), "Oceania": (115, 178, -45, -12), "South America": (-75, -40, -35, 5)}
rng = np.random.default_rng(5)
coords = {c: (rng.uniform(*boxes[k][:2]), rng.uniform(*boxes[k][2:])) for c, k in w.samples["continent"].items()}
w.samples["longitude"] = [coords[c][0] for c in w.samples.index]
w.samples["latitude"] = [coords[c][1] for c in w.samples.index]
graticule = {"type": "FeatureCollection", "features": [
    {"type": "Feature", "properties": {}, "geometry": {"type": "MultiLineString", "coordinates":
        [[[lon, -60], [lon, 75]] for lon in range(-150, 181, 30)] + [[[-180, lat], [180, lat]] for lat in range(-60, 76, 30)]}}]}
f5 = save(vm.pl.geo_map3d(w, value="capture:Hepeviridae", boundaries=graticule,
                          title="Hepeviridae, capture RPM by city (one sample per city)"), "5_geo_map3d")

# 6: coverage with structure worth seeing: a GC-like wave, a deletion carried by some samples,
#    and random dropouts in low-depth samples (all simulated)
vm.datasets.add_synthetic_genomics(cohort)
seq = cohort.coverage.groupby("seqid")["sample"].nunique().idxmax()
L = int(cohort.coverage.loc[cohort.coverage.seqid == seq, "end"].max())
samples = list(cohort.samples.index[:90])
starts = np.arange(0, L, 100)
rows = []
for k, s_id in enumerate(samples):
    depth = 10 ** rng.normal(1.3, 0.35)
    wave = 1 + 0.45 * np.sin(starts / L * 6 * np.pi + rng.normal(0, 0.3))
    d = depth * wave * rng.lognormal(0, 0.18, len(starts))
    if k % 3 == 0:                                               # a strain with a ~3 kb deletion
        d[(starts > 0.30 * L) & (starts < 0.38 * L)] = 0
    if depth < 12:                                                # dropouts where depth is low
        d[rng.random(len(starts)) < 0.08] = 0
    rows.append(pd.DataFrame({"seqid": seq, "start": starts, "end": np.minimum(starts + 100, L), "value": d,
                              "sample": s_id}))
cohort.coverage = pd.concat(rows, ignore_index=True)
f6 = save(vm.pl.coverage3d(cohort, seqid=seq, groupby="site", bins=160,
                           title=f"Coverage landscape of {seq}: a deletion in one in three samples"), "6_coverage3d")

# 7 and 8: the cohort's own community structure and tree
vm.tl.pcoa(cohort)
by_site = vm.tl.prevalence(cohort, groupby="site").pivot(index="feature_id", columns="group", values="prevalence")
site_feature = (by_site.max(axis=1) - by_site.min(axis=1)).sort_values().index[-1]
f7 = save(vm.pl.embedding_terrain(cohort, feature=site_feature, basis="pcoa",
                                  title=f"Where {site_feature} is detected in community space"), "7_embedding_terrain")
f8 = save(vm.pl.phylogeny3d(cohort, title="vOTU tree with prevalence on the tips"), "8_phylogeny3d")
gpu = vm.Dashboard(title="VIROMOSAIC WebGL 3D views (synthetic data)")
for f in (f7, f6, f8, f5):
    gpu.add(f)
gpu.save(OUT / "gallery_gpu.html")
print("wrote", *sorted(p.name for p in OUT.iterdir()))
