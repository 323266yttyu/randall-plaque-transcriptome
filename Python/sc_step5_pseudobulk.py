#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Step 5: 用 pseudobulk 重做通路定位（规避单细胞归一化的组成效应）
 + 出图：UMAP(细胞类型/分组)、模块点图、细胞组成、关键基因热图
"""
import os, numpy as np, pandas as pd, scanpy as sc, anndata as ad
import scipy.sparse as sp
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

BASE="/home/user/Doubao/chats/606101212221954/stone_sc"; OUT=os.path.join(BASE,"out"); FIG=os.path.join(OUT,"fig")
os.makedirs(FIG, exist_ok=True)
plt.rcParams.update({"font.size":9,"axes.linewidth":0.8,"figure.facecolor":"white",
                     "axes.facecolor":"white","savefig.facecolor":"white","font.family":"DejaVu Sans"})
NAVY="#1F3A5F"; STEEL="#6E8CA8"; GREY="#B9C4CF"; RED="#B5483D"

adata = sc.read_h5ad(os.path.join(OUT,"04_scored.h5ad"))

MODULES = {
 "NETs": ["PADI4","ELANE","MPO","AZU1","CTSG","PRTN3","BPI","LTF","CAMP","DEFA3","DEFA4"],
 "Type I IFN": ["ISG15","IFI6","IFI44L","MX1","MX2","OAS1","OAS2","OAS3","IFIT1","IFIT3","STAT1","STAT2","IRF7","BST2"],
 "Antigen presentation": ["HLA-DRA","HLA-DPA1","HLA-DPB1","HLA-DRB1","CD74","HLA-A","HLA-B","HLA-C","B2M","TAP1","TAP2","PSMB8","PSMB9"],
 "Proteasome": ["PSMA1","PSMA4","PSMB3","PSMB4","PSMB6","PSMB8","PSMB9","PSMC2","PSMC4","PSMD1","PSMD8","POMP"],
 "Lysosome/phagocytosis": ["CTSB","CTSD","CTSH","NPC2","GLA","GNS","ASAH1","HEXA","HEXB","LAMP1","CD68","LYZ"],
 "Oxidative stress": ["HMOX1","NQO1","SOD1","SOD2","TXN","GPX1","GCLM","NCF2","NCF4"],
 "ECM remodeling": ["COL1A1","COL1A2","COL3A1","FN1","MMP2","MMP7","MMP9","TIMP1","SPARC","LUM"],
}

# ---------- pseudobulk：样本 × 细胞类型 求和计数 → CPM → log2 ----------
X = adata.layers["counts"] if "counts" in adata.layers else adata.raw.X
counts = sp.csr_matrix(X)
genes = adata.raw.var_names if "counts" not in adata.layers else adata.var_names
genes = pd.Index(genes)

obs = adata.obs
key = obs["sample"].astype(str) + "|" + obs["celltype"].astype(str)
keys = key.unique()
pb = []
for k in keys:
    idx = np.where(key.values == k)[0]
    if len(idx) < 20:      # 细胞太少的组不参与
        continue
    s = np.asarray(counts[idx].sum(axis=0)).ravel()
    pb.append((k, len(idx), s))
print("参与 pseudobulk 的 样本×细胞类型 组合:", len(pb))

cnt = pd.DataFrame([x[2] for x in pb], index=[x[0] for x in pb], columns=genes)
cellnum = pd.Series({x[0]:x[1] for x in pb})
cpm = np.log2(cnt.div(cnt.sum(axis=1), axis=0) * 1e6 + 1)

# 组装注释
ann = pd.DataFrame({"sample":[i.split("|")[0] for i in cpm.index],
                    "celltype":[i.split("|")[1] for i in cpm.index]}, index=cpm.index)
ann["group"] = ann["sample"].map(obs.drop_duplicates("sample").set_index("sample")["group"])
ann["n_cells"] = cellnum

# ---------- 每个细胞类型内：各模块的 pseudobulk 均值 ----------
res_rows = []
for ct, sub in cpm.groupby(ann.celltype):
    g = ann.loc[sub.index, "group"]
    if g.nunique() < 2 or (g=="Stone").sum() < 1 or (g=="Healthy").sum() < 1:
        continue
    for m, gs in MODULES.items():
        gs2 = [x for x in gs if x in cpm.columns]
        mval = sub[gs2].mean(axis=1)
        # 用该样本全部基因的均值做基线，抵消整体表达水平差异
        base = sub.mean(axis=1)
        score = mval - base
        res_rows.append(dict(celltype=ct, module=m,
                             Healthy=score[g=="Healthy"].mean(),
                             Stone=score[g=="Stone"].mean()))
R = pd.DataFrame(res_rows)
R["delta"] = R["Stone"] - R["Healthy"]
piv = R.pivot(index="celltype", columns="module", values="delta").round(3)
print("\n=== pseudobulk: 结石 − 健康 的模块相对活性（>0 为结石升高） ===")
print(piv.to_string())
piv.to_csv(os.path.join(OUT,"pseudobulk_module_delta.csv"), encoding="utf-8-sig")

# ---------- 关键基因 pseudobulk（定位"谁表达"） ----------
KEY = ["PADI4","ELANE","MPO","CTSG","LTF","ISG15","MX1","IFIT1","HLA-DRA","CD74","B2M",
       "TAP1","PSMB9","PSMB8","CTSB","CD68","LYZ","HMOX1","SOD2","COL1A1","FN1","MMP7","MMP9","TIMP1"]
KEY = [g for g in KEY if g in cpm.columns]
kg = cpm[KEY].copy(); kg["celltype"]=ann.celltype; kg["group"]=ann.group
kgt = kg.groupby(["celltype","group"], observed=True)[KEY].mean().round(2)
kgt.to_csv(os.path.join(OUT,"pseudobulk_keygenes.csv"), encoding="utf-8-sig")
print("\n=== pseudobulk 关键基因（log2 CPM） ===")
print(kgt.to_string())

# ================= 出图 =================
# Fig1: UMAP
fig, axes = plt.subplots(1,2, figsize=(11,4.4))
pal = [NAVY, STEEL, GREY, "#4A6FA5", "#8FA9C4", RED, "#C98B7E", "#7A8B99",
       "#2E5A78", "#A9BCCB", "#5F7A94", "#D8B4A6"]
cats = adata.obs.celltype.cat.categories
cmap = {c: pal[i%len(pal)] for i,c in enumerate(cats)}
for c in cats:
    m = adata.obs.celltype==c
    axes[0].scatter(adata.obsm["X_umap"][m,0], adata.obsm["X_umap"][m,1], s=0.6, c=cmap[c], label=c, linewidths=0, rasterized=True)
axes[0].set_title("Cell types (snRNA-seq, n = %d nuclei)"%adata.n_obs)
axes[0].legend(markerscale=8, fontsize=5.5, frameon=False, loc="center left", bbox_to_anchor=(1,0.5))
for g,col in [("Healthy",STEEL),("Stone",RED)]:
    m = adata.obs.group==g
    axes[1].scatter(adata.obsm["X_umap"][m,0], adata.obsm["X_umap"][m,1], s=0.6, c=col, label=g, linewidths=0, rasterized=True)
axes[1].set_title("Disease group")
axes[1].legend(markerscale=8, fontsize=8, frameon=False)
for ax in axes:
    ax.set_xticks([]); ax.set_yticks([]); ax.set_xlabel("UMAP-1"); ax.set_ylabel("UMAP-2")
    for s in ax.spines.values(): s.set_color("#888888")
fig.tight_layout(); fig.savefig(os.path.join(FIG,"fig1_UMAP.png"), dpi=300); plt.close(fig)

# Fig2: 模块 × 细胞类型 热图（pseudobulk delta）
order = ["Myeloid","T / NK","Endothelium","Fibroblast","Pericyte","Smooth muscle",
         "Collecting duct principal","Collecting duct intercalated","Collecting duct (undiff.)",
         "Thin limb","Thick ascending limb","Proximal tubule"]
order = [c for c in order if c in piv.index]
P = piv.loc[order]
cmap2 = LinearSegmentedColormap.from_list("nv",[STEEL,"#FFFFFF",RED])
fig, ax = plt.subplots(figsize=(6.6,5.2))
vmax = np.nanmax(np.abs(P.values))*1.05
im = ax.imshow(P.values, cmap=cmap2, vmin=-vmax, vmax=vmax, aspect="auto")
ax.set_xticks(range(P.shape[1])); ax.set_xticklabels(P.columns, rotation=40, ha="right")
ax.set_yticks(range(P.shape[0])); ax.set_yticklabels(P.index)
for i in range(P.shape[0]):
    for j in range(P.shape[1]):
        v = P.values[i,j]
        if not np.isnan(v):
            ax.text(j,i,f"{v:+.2f}",ha="center",va="center",fontsize=6.5,
                    color="white" if abs(v)>vmax*0.55 else "#333333")
ax.set_title("Pseudobulk pathway activity: stone − healthy", fontsize=10)
cb = fig.colorbar(im, ax=ax, shrink=0.75); cb.set_label("Δ module score (log2 CPM)")
ax.set_xticks(np.arange(-.5,P.shape[1],1), minor=True); ax.set_yticks(np.arange(-.5,P.shape[0],1), minor=True)
ax.grid(which="minor", color="white", linewidth=1.2); ax.tick_params(which="minor", length=0)
fig.tight_layout(); fig.savefig(os.path.join(FIG,"fig2_module_delta_heatmap.png"), dpi=300); plt.close(fig)

# Fig3: 细胞组成
comp = pd.crosstab(adata.obs.celltype, adata.obs.group, normalize="columns")*100
comp = comp.loc[[c for c in order if c in comp.index]]
fig, ax = plt.subplots(figsize=(4.2,5.2))
comp[["Healthy","Stone"]].plot(kind="barh", ax=ax, color=[STEEL,RED], width=0.72)
ax.set_xlabel("Proportion of nuclei (%)"); ax.set_ylabel("")
ax.legend(frameon=False, fontsize=8)
for s in ["top","right"]: ax.spines[s].set_visible(False)
fig.tight_layout(); fig.savefig(os.path.join(FIG,"fig3_composition.png"), dpi=300); plt.close(fig)

# Fig4: 关键基因 × 细胞类型 热图（Healthy 均值）
kg_h = kgt.xs("Healthy", level="group")[KEY]
kg_s = kgt.xs("Stone", level="group")[KEY]
fig, axes = plt.subplots(1,2, figsize=(12,4.6), sharey=True)
for ax, dat, tt in [(axes[0],kg_h,"Healthy"),(axes[1],kg_s,"Stone")]:
    Z = dat.loc[order]
    Z = (Z - Z.mean(axis=0)) / (Z.std(axis=0).replace(0,np.nan))
    im = ax.imshow(Z.values, cmap=cmap2, vmin=-2, vmax=2, aspect="auto")
    ax.set_xticks(range(Z.shape[1])); ax.set_xticklabels(Z.columns, rotation=90, fontsize=7)
    ax.set_yticks(range(Z.shape[0])); ax.set_yticklabels(Z.index, fontsize=7)
    ax.set_title(tt, fontsize=9)
fig.colorbar(im, ax=axes, shrink=0.6, label="row-scaled log2 CPM")
fig.suptitle("Key gene expression by cell type (pseudobulk)", fontsize=10)
fig.savefig(os.path.join(FIG,"fig4_keygene_heatmap.png"), dpi=300, bbox_inches="tight"); plt.close(fig)

print("\n图已输出到", FIG)
print(os.listdir(FIG))