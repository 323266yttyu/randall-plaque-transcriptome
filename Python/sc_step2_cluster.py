#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
GSE231569 Step 2: 归一化 → 高变基因 → PCA → Harmony 去批次 → 聚类 → UMAP → 细胞类型注释
"""
import os, numpy as np, pandas as pd, scanpy as sc, anndata as ad
sc.settings.verbosity = 1

BASE = "/home/user/Doubao/chats/606101212221954/stone_sc"
OUT = os.path.join(BASE, "out")

adata = sc.read_h5ad(os.path.join(OUT, "01_qc.h5ad"))
# 只保留肾乳头，舍掉那 1 例髓质（组织不同，不可直接比）
adata = adata[adata.obs.tissue == "Papilla"].copy()
print("仅乳头样本:", adata.shape, dict(adata.obs.groupby("group", observed=True).size()))

adata.layers["counts"] = adata.X.copy()
sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)
adata.raw = adata

sc.pp.highly_variable_genes(adata, n_top_genes=2000, batch_key="sample")
adata = adata[:, adata.var.highly_variable].copy()
sc.pp.scale(adata, max_value=10)
sc.tl.pca(adata, n_comps=30, svd_solver="arpack")

# Harmony 去批次（4 个样本，性别/年龄差异明显，必须校正）
# 注意：新版 harmonypy 的 Z_corr 行列方向与 scanpy 包装器不一致，直接调用最稳
import harmonypy
ho = harmonypy.run_harmony(adata.obsm["X_pca"], adata.obs, ["sample"], verbose=False)
Z = ho.Z_corr
if Z.shape[0] != adata.n_obs:
    Z = Z.T
adata.obsm["X_pca_harmony"] = np.asarray(Z, dtype=np.float32)
print("Harmony 完成:", adata.obsm["X_pca_harmony"].shape)
use_rep = "X_pca_harmony"

sc.pp.neighbors(adata, n_neighbors=15, n_pcs=30, use_rep=use_rep)
sc.tl.leiden(adata, resolution=0.8, key_added="leiden", flavor="igraph", n_iterations=2)
sc.tl.umap(adata)
print("聚类数:", adata.obs.leiden.nunique())

adata.write(os.path.join(OUT, "02_clustered.h5ad"))

# ---------- 各簇 top marker，便于人工核对注释 ----------
sc.tl.rank_genes_groups(adata, "leiden", method="wilcoxon")
top = sc.get.rank_genes_groups_df(adata, group=None)
top = top.groupby("group").head(12)
top.to_csv(os.path.join(OUT, "cluster_top_markers.csv"), index=False)
for cl, sub in top.groupby("group"):
    print(f"\n[cluster {cl}] " + ", ".join(sub["names"].tolist()[:12]))
print("\n已存 02_clustered.h5ad")