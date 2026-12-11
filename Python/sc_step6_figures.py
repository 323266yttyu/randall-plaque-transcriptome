#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Step 6: 出定位图（基线模块活性 + 关键基因 + 分组差异）"""
import os, numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

BASE="/home/user/Doubao/chats/606101212221954/stone_sc"; OUT=os.path.join(BASE,"out"); FIG=os.path.join(OUT,"fig")
plt.rcParams.update({"font.size":9,"axes.linewidth":0.8,"figure.facecolor":"white","savefig.facecolor":"white"})
NAVY="#1F3A5F"; STEEL="#6E8CA8"; RED="#B5483D"; CREAM="#F2EFE9"
CM = LinearSegmentedColormap.from_list("nv",[CREAM, STEEL, NAVY])
CMD = LinearSegmentedColormap.from_list("d",[STEEL,"#FFFFFF",RED])

ORDER = ["Thin limb","Collecting duct principal","Collecting duct intercalated","Collecting duct (undiff.)",
         "Thick ascending limb","Proximal tubule","Endothelium","Fibroblast","Pericyte","Smooth muscle",
         "Myeloid","T / NK"]

def heat(M, fname, title, cmap, vmin=None, vmax=None, fmt="%.1f", cb="log2 CPM", figsize=(6.4,5.0)):
    if vmin is None: vmin = float(np.nanmin(M.values))
    if vmax is None: vmax = float(np.nanmax(M.values))
    fig, ax = plt.subplots(figsize=figsize)
    im = ax.imshow(M.values, cmap=cmap, vmin=vmin, vmax=vmax, aspect="auto")
    ax.set_xticks(range(M.shape[1])); ax.set_xticklabels(M.columns, rotation=38, ha="right", fontsize=8)
    ax.set_yticks(range(M.shape[0])); ax.set_yticklabels(M.index, fontsize=8)
    rng = (vmax-vmin) if (vmax is not None and vmin is not None) else (M.values.max()-M.values.min())
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            v=M.values[i,j]
            if np.isnan(v): continue
            ax.text(j,i,fmt%v,ha="center",va="center",fontsize=6.2,
                    color="white" if (v-vmin)/(rng+1e-9) > 0.62 else "#2b2b2b")
    ax.set_xticks(np.arange(-.5,M.shape[1],1),minor=True); ax.set_yticks(np.arange(-.5,M.shape[0],1),minor=True)
    ax.grid(which="minor",color="white",linewidth=1.1); ax.tick_params(which="minor",length=0)
    ax.set_title(title, fontsize=10, pad=8)
    fig.colorbar(im, ax=ax, shrink=0.72, label=cb)
    fig.tight_layout(); fig.savefig(os.path.join(FIG,fname), dpi=300); plt.close(fig)

# Fig5: 基线模块活性
b = pd.read_csv(os.path.join(OUT,"module_baseline_by_celltype.csv"), index_col=0)
b = b.loc[[c for c in ORDER if c in b.index]]
heat(b, "fig5_module_baseline.png", "Baseline pathway activity by cell type (all nuclei)", CM)

# Fig6: 关键基因
kg = pd.read_csv(os.path.join(OUT,"keygene_by_celltype.csv"), index_col=0)
kg = kg.loc[[c for c in ORDER if c in kg.index]]
keep = ["PADI4","ELANE","MPO","CTSG","ISG15","MX1","HLA-DRA","CD74","PSMB9","CTSB","CD68","LYZ","HMOX1","COL1A1","FN1","MMP7"]
keep=[g for g in keep if g in kg.columns]
Z = (kg[keep]-kg[keep].mean())/(kg[keep].std().replace(0,np.nan))
heat(Z.fillna(0), "fig6_keygene.png", "Key gene expression by cell type (row z-score)", CMD, -2, 2, "%.1f", "z-score", (7.2,4.6))

# Fig7: 分组差异（探索性）
d = pd.read_csv(os.path.join(OUT,"pseudobulk_module_delta.csv"), index_col=0)
d = d.loc[[c for c in ORDER if c in d.index]]
heat(d, "fig7_group_delta.png", "Stone − Healthy (exploratory; batch-confounded)", CMD, -2, 2, "%.2f", "Δ module score", (6.6,5.0))
print("done", os.listdir(FIG))