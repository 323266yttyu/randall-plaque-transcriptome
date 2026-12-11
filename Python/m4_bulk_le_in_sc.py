#!/usr/bin/env python3
# M4: bulk competitive GSEA leading-edge genes scored in single-cell (connect bulk -> sc).
import os, numpy as np, pandas as pd, scanpy as sc
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

V11="/home/user/Doubao/chats/606101212221954/stone_sc/v11"
SC="/home/user/Doubao/chats/606101212221954/stone_sc/out"
OUT=os.path.join(V11,"out"); FIG=os.path.join(V11,"fig")

# ---- bulk leading-edge sets ----
k=pd.read_csv(os.path.join(OUT,"m2_gsea_kegg.csv"))
def le_genes(term):
    row=k[k.Term==term].iloc[0]
    return set(x.strip() for x in str(row.Lead_genes).split(";") if x.strip())

top15=k.assign(a=k.NES.abs()).sort_values("a",ascending=False).head(15)["Term"].tolist()
le_top=set().union(*[le_genes(t) for t in top15])
focus=["Lysosome","Proteasome","Phagosome","Antigen processing and presentation",
       "Neutrophil extracellular trap formation","Systemic lupus erythematosus"]
le_focus=set().union(*[le_genes(t) for t in focus if t in set(k.Term)])
print("top15 LE union genes:",len(le_top),"| focus LE union:",len(le_focus))

# ---- load sc ----
a=sc.read_h5ad(os.path.join(SC,"04_scored.h5ad"))
avail=set(a.raw.var_names)
sets={"BulkLE_top15":[g for g in le_top if g in avail],
      "BulkLE_focus":[g for g in le_focus if g in avail]}
print("mapped to sc:",{k_:len(v) for k_,v in sets.items()})
for name,genes in sets.items():
    sc.tl.score_genes(a,genes,score_name="MS_"+name,use_raw=True,random_state=0)

# ---- celltype x group mean ----
cols=["MS_BulkLE_top15","MS_BulkLE_focus"]
ct=a.obs.groupby(["celltype","group"],observed=True)[cols].mean().round(3)
ct.columns=[c[3:] for c in ct.columns]
ct.to_csv(os.path.join(OUT,"m4_le_score_celltype_group.csv"),encoding="utf-8-sig")
print("\n=== celltype x group ===")
print(ct.to_string())

# ---- sample-level (avoid pseudoreplication; n=2 per group, confounded w/ batch per M8) ----
sm=a.obs.groupby(["celltype","group","sample"],observed=True)[cols].mean().round(3)
sm.columns=[c[3:] for c in sm.columns]
sm.to_csv(os.path.join(OUT,"m4_le_score_sample_level.csv"),encoding="utf-8-sig")
print("\n=== sample-level ===")
print(sm.to_string())

# ---- delta Stone-Healthy per celltype ----
d=ct.reset_index().pivot(index="celltype",columns="group",values="BulkLE_focus")
if {"Stone","Healthy"}.issubset(d.columns):
    d["Stone_minus_Healthy"]=(d.Stone-d.Healthy).round(3)
    print("\n=== focus LE Stone-Healthy delta per celltype ===")
    print(d.sort_values("Stone_minus_Healthy").to_string())
    d.to_csv(os.path.join(OUT,"m4_le_focus_delta_celltype.csv"),encoding="utf-8-sig")

# ---- bar figure: focus LE delta per celltype (white bg navy) ----
if {"Stone","Healthy"}.issubset(d.columns):
    dd=d.dropna(subset=["Stone_minus_Healthy"]).sort_values("Stone_minus_Healthy")
    fig,ax=plt.subplots(figsize=(7,5))
    colors=["#33475b" if v>=0 else "#8fa3b8" for v in dd.Stone_minus_Healthy]
    ax.barh(dd.index,dd.Stone_minus_Healthy,color=colors)
    ax.axvline(0,color="#33475b",lw=0.8)
    ax.set_xlabel("BulkLE_focus score, Stone - Healthy")
    ax.set_title("Bulk focus leading-edge signal in single cells (per cell type)")
    plt.tight_layout(); plt.savefig(os.path.join(FIG,"m4_le_in_sc.png"),dpi=200,facecolor="white")
    print("\nsaved m4_le_in_sc.png")
