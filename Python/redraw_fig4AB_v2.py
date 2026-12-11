#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
图4A / 图4B 按 v1.8 降级口径重绘（2026-12-10）。
图4A: 居中片 KRP429-478（邻域富集 z=-4.042，9片第5位）三面板：
      髓系免疫评分 / 集合管主细胞标志 / 免疫相关程序评分（原"NETs"列，已降级不做NETs特异解读）。
图4B: 9 片髓系评分 Moran's I（200 置换，P 下限≈0.005），不写 p<0.001，不画 Spearman 互补面板。
"""
import os, pickle, numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

BASE = "/home/user/Doubao/chats/606101212221954/stone_sc/spatial"
OUT = os.path.join(BASE, "out"); FIG = os.path.join(OUT, "fig")
os.makedirs(FIG, exist_ok=True)
plt.rcParams.update({"font.size": 9, "axes.linewidth": 0.8,
                     "figure.facecolor": "white", "savefig.facecolor": "white"})
NAVY = "#1F3A5F"; STEEL = "#6E8CA8"; RED = "#B5483D"; CREAM = "#F2EFE9"
CM = LinearSegmentedColormap.from_list("nv", [CREAM, STEEL, NAVY])
CMR = LinearSegmentedColormap.from_list("rd", [CREAM, "#C98B7E", RED])

keep = pickle.load(open(os.path.join(OUT, "spatial_maps.pkl"), "rb"))
R = pd.read_csv(os.path.join(OUT, "spatial_results.csv"))

# ---------- 图4A：居中片 KRP429-478 ----------
target = [k for k in keep if "KRP429-478" in k][0]
coords, obs = keep[target]
panels = [
    ("Myeloid immune", "Myeloid immune score", CM),
    ("CD principal", "Collecting duct principal signature", CM),
    ("NETs", "Immune-programme score", CMR),
]
fig, axes = plt.subplots(1, 3, figsize=(11, 3.7))
for ax, (col, tt, cm) in zip(axes, panels):
    v = obs[col].values
    sc_ = ax.scatter(coords[:, 0], -coords[:, 1], c=v, cmap=cm, s=11,
                     linewidths=0, rasterized=True)
    ax.set_title(tt, fontsize=9); ax.set_xticks([]); ax.set_yticks([])
    ax.set_aspect("equal")
    for s_ in ax.spines.values(): s_.set_color("#BBBBBB")
    cb = fig.colorbar(sc_, ax=ax, shrink=0.62); cb.ax.tick_params(labelsize=6)
    cb.outline.set_linewidth(0.5)
fig.suptitle("Representative slide (KRP429-478; median neighbourhood z=-4.04; 55 µm spots)",
             fontsize=10, y=1.02)
fig.tight_layout()
fig.savefig(os.path.join("/home/user/Doubao/chats/606101212221954/stone_sc/fig_final", "Fig4A_representative.png"), dpi=300, bbox_inches="tight")
plt.close(fig)

# ---------- 图4B：9 片 Moran's I ----------
lab = [s.replace("V10M09-035_", "").replace("V12Y24-346_", "").replace("V19S25-020_", "")
       for s in R.slide]
y = np.arange(len(R))
fig, ax = plt.subplots(figsize=(6.4, 3.8))
ax.barh(y, R.moran_myeloid, color=STEEL, height=0.66)
ax.set_yticks(y); ax.set_yticklabels(lab, fontsize=7.5)
ax.axvline(0, color="#555", lw=0.8)
ax.set_xlabel("Moran's I (myeloid immune score)")
ax.set_title("Spatial autocorrelation of myeloid immune score across 9 slides\n(200 permutations; P floor ≈ 1/201 ≈ 0.005)",
             fontsize=9)
for i, v in enumerate(R.moran_myeloid):
    ax.text(v + 0.008, i, f"{v:.3f}", va="center", fontsize=6.8)
ax.invert_yaxis()
for s_ in ["top", "right"]: ax.spines[s_].set_visible(False)
ax.set_xlim(0, max(R.moran_myeloid) * 1.18)
fig.tight_layout()
fig.savefig(os.path.join("/home/user/Doubao/chats/606101212221954/stone_sc/fig_final", "Fig4B_moran.png"), dpi=300, bbox_inches="tight")
plt.close(fig)
print("done", os.listdir(FIG))
