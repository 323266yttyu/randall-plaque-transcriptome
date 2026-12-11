#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Fig. 4A / Fig. 4B redraw (v1.8 wording).

Fig. 4A: representative slide KRP429-478 (neighbourhood z = -4.042, 5th of 9 slides),
         three panels: myeloid immune score / collecting-duct principal signature /
         immune-programme score (the former "NETs" column, downgraded: no NETs-specific claim).
Fig. 4B: Moran's I of the myeloid score on nine slides (200 permutations, P floor ~1/201 ~ 0.005);
         no "p<0.001" wording, no Spearman complement panel.

Inputs : spatial/out/spatial_maps.pkl, spatial/out/spatial_results.csv
Outputs: fig_final/Fig4A_representative.png, fig_final/Fig4B_moran.png
"""
import os, pickle, numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

BASE = os.environ.get("RANDALL_BASE", ".")
SPAT = os.path.join(BASE, "spatial", "out")
ROOT = BASE

plt.rcParams.update({"font.size": 9, "axes.linewidth": 0.8,
                     "figure.facecolor": "white", "savefig.facecolor": "white"})
NAVY, STEEL, RED, CREAM = "#1F3A5F", "#6E8CA8", "#B5483D", "#F2EFE9"
CM = LinearSegmentedColormap.from_list("nv", [CREAM, STEEL, NAVY])
CMR = LinearSegmentedColormap.from_list("rd", [CREAM, "#C98B7E", RED])

keep = pickle.load(open(os.path.join(SPAT, "spatial_maps.pkl"), "rb"))
R = pd.read_csv(os.path.join(SPAT, "spatial_results.csv"))

# ---------- Fig. 4A ----------
target = [k for k in keep if "KRP429-478" in k][0]
coords, obs = keep[target]
panels = [
    ("Myeloid immune", "Myeloid immune score", CM),
    ("CD principal", "Collecting duct principal signature", CM),
    ("NETs", "Immune-programme score", CMR),   # no "(background)" suffix
]
fig, axes = plt.subplots(1, 3, figsize=(11, 3.7))
for ax, (col, tt, cm) in zip(axes, panels):
    v = obs[col].values
    sc_ = ax.scatter(coords[:, 0], -coords[:, 1], c=v, cmap=cm, s=11,
                     linewidths=0, rasterized=True)
    ax.set_title(tt, fontsize=9); ax.set_xticks([]); ax.set_yticks([])
    ax.set_aspect("equal")
    for s_ in ax.spines.values():
        s_.set_color("#BBBBBB")
    cb = fig.colorbar(sc_, ax=ax, shrink=0.62); cb.ax.tick_params(labelsize=6)
    cb.outline.set_linewidth(0.5)
fig.suptitle("Representative slide (KRP429-478; median neighbourhood z=-4.04; 55 um spots)",
             fontsize=10, y=1.02)
fig.tight_layout()
fig.savefig(os.path.join(ROOT, "fig_final", "Fig4A_representative.png"), dpi=300, bbox_inches="tight")
plt.close(fig)

# ---------- Fig. 4B ----------
lab = [s.replace("V10M09-035_", "").replace("V12Y24-346_", "").replace("V19S25-020_", "")
       for s in R.slide]
y = np.arange(len(R))
fig, ax = plt.subplots(figsize=(6.4, 3.8))
ax.barh(y, R.moran_myeloid, color=STEEL, height=0.66)
ax.set_yticks(y); ax.set_yticklabels(lab, fontsize=7.5)
ax.axvline(0, color="#555", lw=0.8)
ax.set_xlabel("Moran's I (myeloid immune score)")
ax.set_title("Spatial autocorrelation of myeloid immune score across 9 slides\n(200 permutations; P floor ~ 1/201 ~ 0.005)",
             fontsize=9)
for i, v in enumerate(R.moran_myeloid):
    ax.text(v + 0.008, i, f"{v:.3f}", va="center", fontsize=6.8)
ax.invert_yaxis()
for s_ in ["top", "right"]:
    ax.spines[s_].set_visible(False)
ax.set_xlim(0, max(R.moran_myeloid) * 1.18)
fig.tight_layout()
fig.savefig(os.path.join(ROOT, "fig_final", "Fig4B_moran.png"), dpi=300, bbox_inches="tight")
plt.close(fig)
print("done")
