#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Step 3: 用经典标志基因给每个簇打分 → 打印打分矩阵，供人工定标签"""
import os, numpy as np, pandas as pd, scanpy as sc
BASE="/home/user/Doubao/chats/606101212221954/stone_sc"; OUT=os.path.join(BASE,"out")
adata=sc.read_h5ad(os.path.join(OUT,"02_clustered.h5ad"))

MARKERS = {
 "Podocyte":            ["NPHS1","NPHS2","WT1","PODXL","CLIC5"],
 "ProximalTubule":      ["LRP2","CUBN","SLC34A1","SLC5A2","AQP1","ALDOB"],
 "ThinLimb":            ["SLC14A2","UMOD","KCNJ1"],
 "ThickAscendingLimb":  ["SLC12A1","CASR","PTH2R","EGF","CA12"],
 "DistalConvoluted":    ["SLC12A3","CALB1","PVALB","TRPM6"],
 "CD_Principal":        ["AQP2","AQP3","AQP4","SCNN1G","TFCP2L1"],
 "CD_Intercalated":     ["SLC4A1","SLC26A4","ATP6V0A4","ATP6V1G3","FOXI1"],
 "Endothelium":         ["PECAM1","EMCN","FLT1","TEK","VWF","PLVAP"],
 "Fibroblast":          ["PDGFRA","COL1A1","COL1A2","DCN","LUM","LAMA2"],
 "Pericyte_SMC":        ["ACTA2","MYH11","RGS5","PDGFRB","TAGLN","NOTCH3"],
 "Myeloid":             ["CD68","LYZ","CD14","C1QA","AIF1","CSF1R"],
 "Tcell":               ["CD3D","CD3E","CD2","IL7R","TRAC"],
 "NK":                  ["KLRD1","NKG7","GNLY","PRF1"],
 "B_Plasma":            ["MS4A1","CD79A","JCHAIN","MZB1","IGKC"],
 "Mast":                ["TPSAB1","TPSB2","CPA3","KIT","MS4A2"],
 "Neutrophil":          ["FCGR3B","CSF3R","CXCR2","S100A8","S100A9"],
 "Undiff_Epithelium":   ["PAX8","PKHD1","BICC1","MECOM","LHX1"],
}
MARKERS = {k:[g for g in v if g in adata.raw.var_names] for k,v in MARKERS.items()}
print("可用基因数:", {k:len(v) for k,v in MARKERS.items()})

X = adata.raw[:, adata.raw.var_names.isin({g for v in MARKERS.values() for g in v})].X
df = pd.DataFrame(X.toarray() if hasattr(X,"toarray") else X,
                  columns=adata.raw.var_names[adata.raw.var_names.isin({g for v in MARKERS.values() for g in v})])
df["leiden"] = adata.obs.leiden.values
mean = df.groupby("leiden", observed=True).mean()

score = pd.DataFrame(index=mean.index)
for ct, gs in MARKERS.items():
    score[ct] = mean[[g for g in gs if g in mean.columns]].mean(axis=1)

# 每簇最高分与次高分
res = pd.DataFrame({
    "n_cells": adata.obs.leiden.value_counts().sort_index(),
    "best": score.idxmax(axis=1),
    "best_score": score.max(axis=1).round(2),
    "second": score.apply(lambda r: r.nlargest(2).index[-1], axis=1),
    "second_score": score.apply(lambda r: r.nlargest(2).iloc[-1], axis=1).round(2),
})
print("\n=== 每簇最佳匹配 ===")
print(res.to_string())
score.round(3).to_csv(os.path.join(OUT,"cluster_marker_scores.csv"))
print("\n已存 cluster_marker_scores.csv")