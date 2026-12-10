#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Step 3b: 打印高度特异的单基因在各簇的平均表达，人工定标签"""
import os, numpy as np, pandas as pd, scanpy as sc
BASE="/home/user/Doubao/chats/606101212221954/stone_sc"; OUT=os.path.join(BASE,"out")
adata=sc.read_h5ad(os.path.join(OUT,"02_clustered.h5ad"))

KEY = ["AQP2","AQP3","SLC12A1","UMOD","SLC12A3","CALB1","SLC14A2","LRP2","SLC34A1",
       "ATP6V0A4","SLC4A1","SLC26A4","PAX8","PKHD1",
       "PDGFRA","COL1A1","DCN","ACTA2","MYH11","RGS5","PDGFRB",
       "PECAM1","EMCN","FLT1","PLVAP","NPHS1","PODXL",
       "PTPRC","CD68","LYZ","C1QA","CD3D","CD2","NKG7","MS4A1","JCHAIN",
       "TPSAB1","CPA3","KIT","FCGR3B","CSF3R","MKI67","TOP2A"]
KEY=[g for g in KEY if g in adata.raw.var_names]

sub = adata.raw[:, KEY].X
mat = pd.DataFrame(sub.toarray() if hasattr(sub,"toarray") else sub, columns=KEY)
mat["leiden"] = adata.obs.leiden.values
mean = mat.groupby("leiden", observed=True).mean().round(2)
mean.insert(0,"n", adata.obs.leiden.value_counts().sort_index())
pd.set_option("display.width", 250, "display.max_columns", 60)
print(mean.to_string())
mean.to_csv(os.path.join(OUT,"cluster_key_genes.csv"))