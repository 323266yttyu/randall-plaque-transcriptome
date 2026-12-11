#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Step 5b: 用全基因 counts 重做 pseudobulk（修正只取2000高变基因的漏洞）"""
import os, numpy as np, pandas as pd, scanpy as sc, anndata as ad
import scipy.sparse as sp

BASE="/home/user/Doubao/chats/606101212221954/stone_sc"; OUT=os.path.join(BASE,"out")

q = sc.read_h5ad(os.path.join(OUT,"01_qc.h5ad"))
q = q[q.obs.tissue=="Papilla"].copy()
s = sc.read_h5ad(os.path.join(OUT,"04_scored.h5ad"))

q = q[s.obs_names].copy()                 # 对齐顺序
q.obs["celltype"] = s.obs["celltype"].values
cnt = sp.csr_matrix(q.X)
genes = pd.Index(q.var_names)
print("全基因 pseudobulk:", cnt.shape)

key = q.obs["sample"].astype(str).values + "|" + q.obs["celltype"].astype(str).values
rows, idxs = [], []
for k in pd.unique(key):
    ii = np.where(key==k)[0]
    if len(ii) < 20: continue
    rows.append(np.asarray(cnt[ii].sum(axis=0)).ravel()); idxs.append((k, len(ii)))
C = pd.DataFrame(rows, index=[i[0] for i in idxs], columns=genes)
ann = pd.DataFrame({"sample":[i.split("|")[0] for i in C.index],
                    "celltype":[i.split("|")[1] for i in C.index],
                    "n_cells":[i[1] for i in idxs]}, index=C.index)
ann["group"] = ann["sample"].map(q.obs.drop_duplicates("sample").set_index("sample")["group"])
cpm = np.log2(C.div(C.sum(axis=1), axis=0)*1e6 + 1)
cpm.to_csv(os.path.join(OUT,"pseudobulk_cpm_full.csv"), encoding="utf-8-sig")

MODULES = {
 "NETs": ["PADI4","ELANE","MPO","AZU1","CTSG","PRTN3","BPI","LTF","CAMP","DEFA3","DEFA4"],
 "Type I IFN": ["ISG15","IFI6","IFI44L","MX1","MX2","OAS1","OAS2","OAS3","IFIT1","IFIT3","STAT1","STAT2","IRF7","BST2"],
 "Antigen presentation": ["HLA-DRA","HLA-DPA1","HLA-DPB1","HLA-DRB1","CD74","HLA-A","HLA-B","HLA-C","B2M","TAP1","TAP2","PSMB8","PSMB9"],
 "Proteasome": ["PSMA1","PSMA4","PSMB3","PSMB4","PSMB6","PSMB8","PSMB9","PSMC2","PSMC4","PSMD1","PSMD8","POMP"],
 "Lysosome/phagocytosis": ["CTSB","CTSD","CTSH","NPC2","GLA","GNS","ASAH1","HEXA","HEXB","LAMP1","CD68","LYZ"],
 "Oxidative stress": ["HMOX1","NQO1","SOD1","SOD2","TXN","GPX1","GCLM","NCF2","NCF4"],
 "ECM remodeling": ["COL1A1","COL1A2","COL3A1","FN1","MMP2","MMP7","MMP9","TIMP1","SPARC","LUM"],
}
MODULES={k:[g for g in v if g in cpm.columns] for k,v in MODULES.items()}
print("模块可用基因数:", {k:len(v) for k,v in MODULES.items()})

# ① 各细胞类型"谁在表达"（不分组的基线活性，最稳的定位结果）
base = pd.DataFrame({m: cpm[gs].mean(axis=1) for m,gs in MODULES.items()})
base["celltype"]=ann.celltype; base["group"]=ann.group
base_tab = base.groupby("celltype", observed=True)[list(MODULES)].mean().round(2)
print("\n=== 各细胞类型基线模块活性（log2 CPM 均值，健康+结石合并）===")
print(base_tab.to_string())
base_tab.to_csv(os.path.join(OUT,"module_baseline_by_celltype.csv"), encoding="utf-8-sig")

# ② 分组对比（注意：分组与批次完全共线，仅作探索性）
rows=[]
for ct, sub in cpm.groupby(ann.celltype):
    g = ann.loc[sub.index,"group"]
    if g.nunique()<2: continue
    for m,gs in MODULES.items():
        v = sub[gs].mean(axis=1) - sub.mean(axis=1)
        rows.append(dict(celltype=ct, module=m, Healthy=v[g=="Healthy"].mean(), Stone=v[g=="Stone"].mean()))
R=pd.DataFrame(rows); R["delta"]=R.Stone-R.Healthy
piv=R.pivot(index="celltype",columns="module",values="delta").round(3)
print("\n=== 结石 − 健康（探索性）===")
print(piv.to_string())
piv.to_csv(os.path.join(OUT,"pseudobulk_module_delta.csv"), encoding="utf-8-sig")

# ③ 关键基因是谁表达的（不分组的 log2 CPM）
KEY=["PADI4","ELANE","MPO","CTSG","LTF","CAMP","ISG15","MX1","IFIT1","HLA-DRA","CD74","B2M",
     "TAP1","PSMB8","PSMB9","CTSB","CTSD","CD68","LYZ","HMOX1","SOD2","COL1A1","FN1","MMP7","MMP9","TIMP1"]
KEY=[g for g in KEY if g in cpm.columns]
kt=cpm[KEY].copy(); kt["celltype"]=ann.celltype
print("\n=== 关键基因：各细胞类型 log2 CPM（合并分组）===")
print(kt.groupby("celltype", observed=True)[KEY].mean().round(1).to_string())
kt.groupby("celltype", observed=True)[KEY].mean().round(2).to_csv(os.path.join(OUT,"keygene_by_celltype.csv"), encoding="utf-8-sig")
ann.to_csv(os.path.join(OUT,"pseudobulk_design.csv"), encoding="utf-8-sig")