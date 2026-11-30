"""Redesign of a 'virus families x cities x two methods' heatmap, built with VIROMOSAIC.

The data are SYNTHETIC. They copy the *structure* of Fig. 2 in Nature Communications
s41467-025-65208-x (≈70 virus families grouped by host, 68 cities on six continents,
shotgun metagenomics vs. a vertebrate-virus capture panel), not its numbers: the paper's
source data do not include that matrix. The effects planted here (capture enriches
vertebrate viruses, depletes phages, a few regional signals) are assumptions chosen to
show how each panel exposes a finding.

    python examples/wastewater_fig2_redesign/build.py [outdir]

Writes redesign.png/.pdf (static multi-panel figure), explorer.html (linked interactive
views) and wastewater.vmz (the workspace).
"""
from __future__ import annotations

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import viromosaic as vm

OUT = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).parent / "output"
OUT.mkdir(parents=True, exist_ok=True)
rng = np.random.default_rng(7)

# ----------------------------------------------------------------- synthetic data
HOSTS = {  # host group -> [(family, is_rna)]
    "Vertebrate": [("Adenoviridae", 0), ("Astroviridae", 1), ("Caliciviridae", 1), ("Picornaviridae", 1),
                   ("Sedoreoviridae", 1), ("Parvoviridae", 0), ("Polyomaviridae", 0), ("Papillomaviridae", 0),
                   ("Hepeviridae", 1), ("Orthoherpesviridae", 0), ("Anelloviridae", 0), ("Coronaviridae", 1),
                   ("Circoviridae", 0)],
    "Bacteria": [(f, 0) for f in ("Microviridae", "Inoviridae", "Autographiviridae", "Straboviridae",
                                  "Drexlerviridae", "Demerecviridae", "Herelleviridae", "Peduoviridae",
                                  "Kyanoviridae", "Zobellviridae", "Casjensviridae", "Salasmaviridae",
                                  "Rountreeviridae", "Ackermannviridae", "Chaseviridae", "Schitoviridae",
                                  "Tectiviridae", "Corticoviridae", "Plectroviridae", "Guelinviridae",
                                  "Mesyanzhinovviridae")] + [("Fiersviridae", 1), ("Steitzviridae", 1), ("Duinviridae", 1)],
    "Archaea": [("Fuselloviridae", 0), ("Lipothrixviridae", 0), ("Rudiviridae", 0), ("Haloferuviridae", 0)],
    "Plant": [("Virgaviridae", 1), ("Tombusviridae", 1), ("Potyviridae", 1), ("Secoviridae", 1),
              ("Bromoviridae", 1), ("Partitiviridae", 1), ("Alphaflexiviridae", 1), ("Betaflexiviridae", 1),
              ("Solemoviridae", 1), ("Geminiviridae", 0), ("Nanoviridae", 0)],
    "Insect": [("Dicistroviridae", 1), ("Iflaviridae", 1), ("Nodaviridae", 1), ("Baculoviridae", 0),
               ("Iridoviridae", 0), ("Polydnaviridae", 0), ("Nudiviridae", 0), ("Permutotetraviridae", 1)],
    "Fungi": [("Narnaviridae", 1), ("Mitoviridae", 1), ("Totiviridae", 1), ("Botourmiaviridae", 1),
              ("Chrysoviridae", 1), ("Hypoviridae", 1)],
    "Protist": [("Mimiviridae", 0), ("Marseilleviridae", 0), ("Phycodnaviridae", 0), ("Pithoviridae", 0),
                ("Lavidaviridae", 0)],
}
HOST_ORDER = list(HOSTS)
CONTINENTS = {"Asia": 12, "Europe": 24, "North America": 9, "Africa": 13, "Oceania": 6, "South America": 4}

features = pd.DataFrame([(f, h, "RNA" if r else "DNA") for h, fs in HOSTS.items() for f, r in fs],
                        columns=["feature_id", "host", "genome"]).set_index("feature_id")
cities = pd.DataFrame([(f"{c[:2].upper()}{i + 1:02d}", c) for c, n in CONTINENTS.items() for i in range(n)],
                      columns=["sample_id", "continent"]).set_index("sample_id")
nF, nS = len(features), len(cities)

# per-family baseline: log10 RPM when detected, and detection probability (shotgun)
base_mu = {"Vertebrate": -1.6, "Bacteria": 1.2, "Archaea": -1.0, "Plant": 0.4, "Insect": -0.6,
           "Fungi": -0.8, "Protist": -1.2}
base_p = {"Vertebrate": 0.35, "Bacteria": 0.85, "Archaea": 0.5, "Plant": 0.7, "Insect": 0.45,
          "Fungi": 0.4, "Protist": 0.3}
# capture effect (log10 shift, detection-probability multiplier) by host
cap_shift = {"Vertebrate": 1.9, "Bacteria": -1.1, "Archaea": -0.9, "Plant": -0.3, "Insect": -0.2,
             "Fungi": -0.5, "Protist": -0.6}
cap_pmul = {"Vertebrate": 2.4, "Bacteria": 0.8, "Archaea": 0.5, "Plant": 0.9, "Insect": 0.8,
            "Fungi": 0.6, "Protist": 0.5}
mu = np.array([base_mu[h] for h in features.host]) + rng.normal(0, 0.5, nF)
p = np.clip(np.array([base_p[h] for h in features.host]) * rng.uniform(0.5, 1.3, nF), 0.03, 0.98)
shift = np.array([cap_shift[h] for h in features.host]) + rng.normal(0, 0.35, nF)
pmul = np.array([cap_pmul[h] for h in features.host])

# regional signals (assumed for illustration)
regional = {("Hepeviridae", "Asia"): 3.0, ("Hepeviridae", "Africa"): 3.0, ("Sedoreoviridae", "Africa"): 2.5,
            ("Picornaviridae", "South America"): 1.6, ("Coronaviridae", "Europe"): 0.4}
pmult = np.ones((nS, nF))
fpos = {f: i for i, f in enumerate(features.index)}
for (fam, cont), m in regional.items():
    pmult[(cities.continent == cont).to_numpy(), fpos[fam]] *= m
city_eff = rng.normal(0, 0.4, (nS, 1))
LOD = 10 ** -3.5                                 # values below this are 'below detection'


def simulate(p_vec, mu_vec):
    pr = np.clip(p_vec[None, :] * pmult, 0, 0.99)
    det = rng.random((nS, nF)) < pr
    val = 10 ** (mu_vec[None, :] + city_eff + rng.normal(0, 0.6, (nS, nF)))
    return np.where(det, val, 0.0)


shotgun = simulate(p, mu)
capture = simulate(np.clip(p * pmul, 0, 0.97), mu + shift)
X_sg = pd.DataFrame(shotgun, index=cities.index, columns=features.index)
X_cap = pd.DataFrame(capture, index=cities.index, columns=features.index)
# a detected value under the limit of detection is reported as below detection, not zero
X_sg, X_cap = (X.mask((X > 0) & (X < LOD), "<LOD") for X in (X_sg, X_cap))
# three cities were never run on the capture panel: not assayed, not 'zero'
not_run = ["EU07", "AF04", "NO05"]
X_cap = X_cap.drop(index=not_run)

data = vm.MosaicData(samples=cities.copy(), features=features.copy())
tokens = {"<LOD": "below_detection"}
data.add_modality("shotgun", X_sg, feature_type="viral_family", measurement="normalized_rpm",
                  orientation="samples_by_features", na_tokens=tokens, make_default=True)
data.add_modality("capture", X_cap, feature_type="viral_family", measurement="normalized_rpm",
                  orientation="samples_by_features", na_tokens=tokens)
data.add_taxonomy(pd.DataFrame({"family": features.index}, index=features.index))
print(data)
data.write(OUT / "wastewater.vmz")

# ----------------------------------------------------------------- summaries (VIROMOSAIC tl)
assay = {"shotgun": "Shotgun", "capture": "Capture"}
prev = {m: vm.tl.prevalence(data, modality=m).set_index("feature_id") for m in assay}
prev_cont = vm.tl.prevalence(data, modality="capture", groupby="continent")


def dense(mod):
    """Cities x families; NaN where not observed (below detection, not assayed)."""
    A = data.modality(mod).aligned(data.samples.index)
    v, _ = A.to_dense()
    return pd.DataFrame(v, index=A.sample_ids, columns=A.var_names)


def mean_rpm(mod):
    """Mean RPM over cities where the family was measured, zeros included; below-detection
    cells count as 0 (they are under the limit), not-assayed cities are excluded."""
    A = data.modality(mod).aligned(data.samples.index)
    v, st = A.to_dense()
    v = np.where(st == vm.ObsState.BELOW_DETECTION, 0.0, v)
    return pd.Series(np.nanmean(v, axis=0), index=A.var_names)


abund = pd.DataFrame({m: mean_rpm(m) for m in assay})
fold = np.log10(abund["capture"].clip(lower=1e-5)) - np.log10(abund["shotgun"].clip(lower=1e-5))

# ----------------------------------------------------------------- static redesign
HOST_COL = {"Vertebrate": "#c2410c", "Bacteria": "#2563eb", "Archaea": "#7c3aed", "Plant": "#15803d",
            "Insect": "#a16207", "Fungi": "#0f766e", "Protist": "#be185d"}
INK, MUTED, GRID = "#1f2937", "#6b7280", "#e5e7eb"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8.5, "axes.edgecolor": MUTED,
                     "axes.labelcolor": INK, "xtick.color": MUTED, "ytick.color": INK,
                     "axes.spines.top": False, "axes.spines.right": False})

# rows: every vertebrate family (the finding), then one summary row per other host group
vert = features.index[features.host == "Vertebrate"]
vert = list(fold[vert].sort_values(ascending=False).index)
others = [h for h in HOST_ORDER if h != "Vertebrate"]
grp_abund = {m: data.aggregate(None, m).T.groupby(features.host).sum(min_count=1).T.mean() for m in assay}
grp_prev = {}
for m in assay:
    D = dense(m)
    det = (D > 0).T.groupby(features.host).any().T
    grp_prev[m] = det[data.modality(m).aligned(data.samples.index).assayed].mean()

rows = [(f, abund.loc[f, "shotgun"], abund.loc[f, "capture"], prev["shotgun"].loc[f, "prevalence"],
         prev["capture"].loc[f, "prevalence"], "Vertebrate", features.loc[f, "genome"]) for f in vert]
rows += [(f"{h} viruses ({(features.host == h).sum()} families)", grp_abund["shotgun"][h], grp_abund["capture"][h],
          grp_prev["shotgun"][h], grp_prev["capture"][h], h, None) for h in others]
R = pd.DataFrame(rows, columns=["label", "sg", "cap", "psg", "pcap", "host", "genome"])

fig = plt.figure(figsize=(11.5, 9.2))
gs = fig.add_gridspec(1, 3, width_ratios=[1.25, 0.75, 0.85], wspace=0.06,
                      left=0.17, right=0.98, top=0.85, bottom=0.47)
gs2 = fig.add_gridspec(1, 2, width_ratios=[1.45, 1], wspace=0.3, left=0.17, right=0.98, top=0.33, bottom=0.06)
fig.suptitle("Capture sequencing recovers vertebrate viruses that shotgun sequencing mostly misses",
             x=0.02, ha="left", fontsize=13, fontweight="bold", color=INK)
fig.text(0.02, 0.94, f"Synthetic data with the structure of a global wastewater virome study "
         f"({nS} cities, 6 continents, {nF} virus families). Effects are illustrative, not the study's results.",
         fontsize=8.5, color=MUTED)

y = np.arange(len(R))[::-1].astype(float)
y[len(vert):] -= 0.8                                   # gap between families and group rows


def dumbbell(ax, a, b, xlabel, log):
    for yi, x0, x1, h in zip(y, a, b, R.host):
        ax.plot([x0, x1], [yi, yi], color=HOST_COL[h], lw=1.6, alpha=0.55, solid_capstyle="round", zorder=1)
    ax.scatter(a, y, s=26, facecolor="white", edgecolor=MUTED, lw=1.2, zorder=2, label="Shotgun")
    ax.scatter(b, y, s=30, c=[HOST_COL[h] for h in R.host], zorder=3, label="Capture")
    if log:
        ax.set_xscale("log")
    ax.set_xlabel(xlabel)
    ax.grid(axis="x", color=GRID, lw=0.6)
    ax.set_axisbelow(True)
    ax.set_ylim(y.min() - 0.8, y.max() + 0.8)


axA = fig.add_subplot(gs[0, 0])
dumbbell(axA, R.sg.clip(lower=1e-5), R.cap.clip(lower=1e-5), "Mean normalised RPM per city (log)", True)
axA.set_yticks(y)
axA.set_yticklabels([l + (" ●" if g == "RNA" else "") for l, g in zip(R.label, R.genome)])
for t, h in zip(axA.get_yticklabels(), R.host):
    t.set_color(HOST_COL[h] if h != "Vertebrate" else INK)
for yi, f in zip(y[:len(vert)], vert):
    axA.annotate(f"{10 ** fold[f]:.0f}×" if fold[f] >= 1 else f"{10 ** fold[f]:.1f}×",
                 (max(abund.loc[f]), yi), xytext=(5, 0), textcoords="offset points", va="center",
                 fontsize=7.5, color=HOST_COL["Vertebrate"])
axA.legend(loc="lower right", frameon=False, fontsize=8, handletextpad=0.2)
axA.set_title("a  Abundance: capture vs shotgun", loc="left", fontweight="bold", color=INK)
axA.text(0, -0.13, "● RNA virus.  Coloured rows: all families of that host group pooled.",
         transform=axA.transAxes, fontsize=7.5, color=MUTED, va="top")

axB = fig.add_subplot(gs[0, 1], sharey=axA)
dumbbell(axB, R.psg * 100, R.pcap * 100, "Cities with detection (%)", False)
axB.set_xlim(-3, 103)
plt.setp(axB.get_yticklabels(), visible=False)
axB.tick_params(axis="y", length=0)
axB.set_title("b  Detection rate", loc="left", fontweight="bold", color=INK)

# c: where are vertebrate viruses detected? (capture, by continent) — small enough to label every cell
axC = fig.add_subplot(gs[0, 2], sharey=axA)
cont_order = list(CONTINENTS)
P = prev_cont.pivot(index="feature_id", columns="group", values="prevalence").reindex(index=vert, columns=cont_order)
N = prev_cont.pivot(index="feature_id", columns="group", values="n_observed").reindex(index=vert, columns=cont_order)
cmap = plt.get_cmap("Oranges")
for i, yi in enumerate(y[:len(vert)]):                 # same rows as a and b
    for j in range(len(cont_order)):
        v = P.iat[i, j] * 100
        axC.add_patch(plt.Rectangle((j - 0.48, yi - 0.46), 0.96, 0.92, color=cmap(0.1 + 0.85 * v / 100), lw=0))
        axC.text(j, yi, f"{v:.0f}", ha="center", va="center", fontsize=7, color="white" if v > 60 else INK)
axC.set_xlim(-0.55, len(cont_order) - 0.45)
abbr = {"Asia": "Asia", "Europe": "Eur.", "North America": "N.Am.", "Africa": "Afr.", "Oceania": "Oce.",
        "South America": "S.Am."}
axC.set_xticks(range(len(cont_order)))
axC.set_xticklabels([f"{abbr[c]}\nn={int(N[c].max())}" for c in cont_order], fontsize=7.2)
axC.xaxis.tick_top()
axC.tick_params(length=0)
plt.setp(axC.get_yticklabels(), visible=False)
for sp in axC.spines.values():
    sp.set_visible(False)
axC.set_title("c  Where (capture, % of cities)", loc="left", fontweight="bold", color=INK, pad=24)
axC.text(0.5, 0.33, "n = cities run on the capture panel.\nThe 3 cities never run are left out,\nnot counted as absent.",
         transform=axC.transAxes, fontsize=7.4, color=MUTED, va="top", ha="center")

# d: share of viral reads by host group, per continent, both methods
axD = fig.add_subplot(gs2[0, 0])
share = {}
for m in assay:
    G = data.aggregate(None, m).T.groupby(features.host).sum(min_count=1).T
    G = G.div(G.sum(axis=1), axis=0).join(data.samples["continent"]).groupby("continent").mean()
    share[m] = G.reindex(index=cont_order, columns=HOST_ORDER)
xs = np.arange(len(cont_order))
w = 0.38
for k, m in enumerate(assay):
    left = np.zeros(len(cont_order))
    for h in HOST_ORDER:
        v = share[m][h].to_numpy()
        axD.barh(xs + (k - 0.5) * w * 1.05, v, left=left, height=w, color=HOST_COL[h],
                 alpha=1 if m == "capture" else 0.45, edgecolor="white", lw=0.5,
                 label=h if m == "capture" else None)
        left += v
    for xi in xs:
        axD.text(-0.01, xi + (k - 0.5) * w * 1.05, assay[m], ha="right", va="center", fontsize=7, color=MUTED)
axD.set_yticks(xs)
axD.set_yticklabels(cont_order)
axD.tick_params(axis="y", length=0, pad=48)
axD.invert_yaxis()
axD.set_xlim(0, 1)
axD.xaxis.set_major_formatter(matplotlib.ticker.PercentFormatter(1))
axD.set_xlabel("Share of viral reads (mean over cities)")
axD.legend(ncol=7, loc="lower left", bbox_to_anchor=(0, 1.0), frameon=False, fontsize=7.5,
           handlelength=1, columnspacing=0.9)
axD.set_title("d  Share of viral reads: phages dominate shotgun everywhere",
              loc="left", fontweight="bold", color=INK, pad=22)

# e: capture fold change of every family, by host — the whole matrix in one strip
axE = fig.add_subplot(gs2[0, 1])
for i, h in enumerate(HOST_ORDER):
    fv = fold[features.index[features.host == h]]
    axE.scatter(fv, np.full(len(fv), i) + rng.uniform(-0.18, 0.18, len(fv)), s=16, color=HOST_COL[h],
                alpha=0.85, lw=0)
    axE.plot([fv.median()] * 2, [i - 0.3, i + 0.3], color=INK, lw=1.4)
axE.axvline(0, color=MUTED, lw=0.8, ls="--")
axE.set_yticks(range(len(HOST_ORDER)))
axE.set_yticklabels(HOST_ORDER)
axE.invert_yaxis()
axE.set_xticks([-2, -1, 0, 1, 2, 3])
axE.set_xticklabels(["0.01×", "0.1×", "1×", "10×", "100×", "1000×"])
axE.set_xlabel("Capture ÷ shotgun mean RPM (dot = family, bar = median)")
axE.grid(axis="x", color=GRID, lw=0.6)
axE.set_title(f"e  Enrichment by host group, all {nF} families", loc="left", fontweight="bold", color=INK)

for ext in ("png", "pdf"):
    fig.savefig(OUT / f"redesign.{ext}", dpi=200)
plt.close(fig)

# ----------------------------------------------------------------- the original design, for comparison
fig, axes = plt.subplots(1, 2, figsize=(11.5, 6), sharey=True)
order = features.sort_values("host", key=lambda s: s.map(HOST_ORDER.index)).index
for ax, m in zip(axes, assay):
    D = dense(m).reindex(columns=order)
    D = np.log10(D.where(D > 0))
    ax.imshow(D.T.to_numpy(), cmap="RdYlBu_r", aspect="auto", vmin=-4, vmax=2, interpolation="nearest")
    ax.set_facecolor("#e5e7eb")
    ax.set_title(assay[m])
    ax.set_xticks(range(nS))
    ax.set_xticklabels(D.index, rotation=90, fontsize=3)
axes[0].set_yticks(range(nF))
axes[0].set_yticklabels(order, fontsize=3)
fig.suptitle("Original design (same synthetic data): log10 RPM, families x cities", x=0.02, ha="left")
fig.savefig(OUT / "original_style.png", dpi=200)
plt.close(fig)

# ----------------------------------------------------------------- linked interactive views
color_by = "host"
dash = vm.Dashboard(data, title="Wastewater virome: capture vs shotgun (synthetic)")
dash.add(vm.pl.modality_comparison(data, x="shotgun", y="capture", color=color_by,
                                   title="Each point: one family in one city"))
dash.add(vm.pl.prevalence(data, modality="capture", color=color_by,
                          title="Capture: how widespread vs how abundant"))
dash.add(vm.pl.heatmap(data, modality="capture", groupby="continent", transform="log1p",
                       row_annotation=None, title="Capture, families x cities (states kept)"))
dash.add(vm.pl.upset(data, modality="capture", groupby="continent", min_samples=2,
                     title="Families detected (in ≥ 2 cities) shared across continents"))
dash.save(OUT / "explorer.html")
print("wrote", *sorted(p.name for p in OUT.iterdir()))
