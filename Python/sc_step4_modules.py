#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Step 4: 细胞类型命名 + 通路模块打分 + 结石/健康对比
核心问题：bulk GSEA 说斑块里"中性粒细胞NETs、I型干扰素、抗原提呈、蛋白酶体"上调，
        这些信号到底来自哪一种细胞？
"""
import os, numpy as np, pandas as pd, scanpy as sc, anndata as ad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE="/home/user/Doubao/chats/606101212221954/stone_sc"; OUT=os.path.join(BASE,"out")
adata = sc.read_h5ad(os.path.join(OUT,"02_clustered.h5ad"))

LABEL = {
 "0":"Collecting duct principal","1":"Thin limb","2":"Proximal tubule","3":"Fibroblast",
 "4":"Thin limb","5":"Thick ascending limb","6":"Endothelium","7":"Fibroblast",
 "8":"Fibroblast","9":"Endothelium","10":"Endothelium","11":"Collecting duct (undiff.)",
 "12":"Smooth muscle","13":"Myeloid","14":"Thin limb","15":"Collecting duct (undiff.)",
 "16":"Collecting duct (undiff.)","17":"T / NK","18":"Pericyte","19":"Thin limb",
 "20":"Collecting duct intercalated","21":"Fibroblast",
}
adata.obs["celltype"] = adata.obs.leiden.map(LABEL).astype("category")
print(pd.crosstab(adata.obs.celltype, adata.obs.group))
adata.write(os.path.join(OUT,"03_annotated.h5ad"))

# ---------- 与 bulk GSEA 结果对应的通路模块 ----------
MODULES = {
 "NETs": ["PADI4","ELANE","MPO","AZU1","CTSG","PRTN3","BPI","LTF","CAMP","DEFA3","DEFA4","H2AC6","H3C1"],
 "Type I IFN": ["ISG15","IFI6","IFI44L","MX1","MX2","OAS1","OAS2","OAS3","IFIT1","IFIT3","STAT1","STAT2","IRF7","BST2"],
 "Antigen presentation": ["HLA-DRA","HLA-DPA1","HLA-DPB1","HLA-DRB1","CD74","HLA-A","HLA-B","HLA-C","B2M","TAP1","TAP2","PSMB8","PSMB9"],
 "Proteasome": ["PSMA1","PSMA4","PSMB3","PSMB4","PSMB6","PSMB8","PSMB9","PSMC2","PSMC4","PSMD1","PSMD8","POMP"],
 "Lysosome / phagocytosis": ["CTSB","CTSD","CTSH","NPC2","GLA","GNS","ASAH1","HEXA","HEXB","LAMP1","CD68","LYZ"],
 "Oxidative stress": ["HMOX1","NQO1","SOD1","SOD2","TXN","GPX1","GCLM","NCF2","NCF4"],
 "ECM remodeling": ["COL1A1","COL1A2","COL3A1","FN1","MMP2","MMP7","MMP9","TIMP1","SPARC","LUM"],
 "Treg suppression": ["FOXP3","IL2RA","CTLA4","IL10","TGFB1","IKZF2"],
}
MODULES = {k:[g for g in v if g in adata.raw.var_names] for k,v in MODULES.items()}

for name, genes in MODULES.items():
    key = "MS_" + name.replace(" ", "_").replace("/", "")
    sc.tl.score_genes(adata, genes, score_name=key, use_raw=True, random_state=0)
score_cols = [c for c in adata.obs.columns if c.startswith("MS_")]
print("\n模块基因数:", {k:len(v) for k,v in MODULES.items()})

# ---------- 汇总：细胞类型 × 分组 ----------
grp = adata.obs.groupby(["celltype","group"], observed=True)[score_cols].mean()
grp.columns = [c[3:] for c in grp.columns]
grp = grp.round(3)
grp.to_csv(os.path.join(OUT,"module_score_celltype_group.csv"), encoding="utf-8-sig")
print("\n=== 各细胞类型 × 分组 模块均分 ===")
print(grp.to_string())

# 每个样本各自均值（避免把细胞当独立样本的伪重复）
smp = adata.obs.groupby(["celltype","group","sample"], observed=True)[score_cols].mean()
smp.columns = [c[3:] for c in smp.columns]
smp.round(3).to_csv(os.path.join(OUT,"module_score_sample_level.csv"), encoding="utf-8-sig")

# ---------- 关键基因在各细胞类型的表达（定位"谁在表达"） ----------
KEYGENES = ["PADI4","ELANE","MPO","CTSG","LTF","CAMP","ISG15","MX1","IFIT1","HLA-DRA",
            "CD74","B2M","TAP1","PSMB9","PSMB8","CTSB","CD68","LYZ","HMOX1","SOD2",
            "COL1A1","FN1","MMP7","MMP9","TIMP1"]
KEYGENES=[g for g in KEYGENES if g in adata.raw.var_names]
sub = adata.raw[:, KEYGENES].X
dfg = pd.DataFrame(sub.toarray() if hasattr(sub,"toarray") else sub, columns=KEYGENES)
dfg["celltype"] = adata.obs.celltype.values
dfg["group"] = adata.obs.group.values
gene_tab = dfg.groupby(["celltype","group"], observed=True)[KEYGENES].mean().round(2)
gene_tab.to_csv(os.path.join(OUT,"keygene_celltype_group.csv"), encoding="utf-8-sig")
print("\n=== 关键基因表达 ===")
print(gene_tab.to_string())

adata.write(os.path.join(OUT,"04_scored.h5ad"))
print("\n已存 04_scored.h5ad")