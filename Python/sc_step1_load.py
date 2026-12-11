#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
GSE231569 人肾乳头单核转录组：把 bulk GSEA 的免疫通路结论"落到具体细胞类型上"
Step 1: 读入 5 个样本的 10x 矩阵 → 质控 → 合并 → 存 h5ad
"""
import os, gzip, glob, re
import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp
import scanpy as sc

BASE = "/home/user/Doubao/chats/606101212221954/stone_sc"
OUT = os.path.join(BASE, "out")
os.makedirs(OUT, exist_ok=True)

META = {
    "GSM7290910_3778_K2200020": dict(sample="K2200020", group="Healthy", tissue="Papilla", sex="M", age="46-50"),
    "GSM7290911_3712_K2100202": dict(sample="K2100202", group="Healthy", tissue="Medulla", sex="M", age="51-55"),
    "GSM7290912_3693_K2100055": dict(sample="K2100055", group="Healthy", tissue="Papilla", sex="F", age="61-65"),
    "GSM7290913_IU-KRP-429":    dict(sample="KRP429",   group="Stone",   tissue="Papilla", sex="M", age="36-40"),
    "GSM7290914_IU-KRP-473":    dict(sample="KRP473",   group="Stone",   tissue="Papilla", sex="M", age="51-55"),
}

def load_one(prefix):
    mtx = f"{prefix}_matrix.mtx.gz"
    bc  = f"{prefix}_barcodes.tsv.gz"
    ft  = f"{prefix}_features.tsv.gz"
    M = scipy.io.mmread(mtx).T.tocsr().astype(np.float32)   # 基因 × 细胞 -> 转置
    genes = pd.read_csv(ft, sep="\t", header=None)
    sym = genes[1].astype(str) if genes.shape[1] >= 2 else genes[0].astype(str)
    barcodes = pd.read_csv(bc, sep="\t", header=None)[0].astype(str).values
    ad = sc.AnnData(X=M)
    ad.var_names = pd.Index(sym.values)
    ad.var_names_make_unique()
    ad.obs_names = pd.Index([f"{b}" for b in barcodes])
    return ad

adatas = []
for pre, info in META.items():
    # 实际文件名形如 GSM7290910_3778_K2200020_1_D1_N1_matrix.mtx.gz，中间有额外的 lane 号
    hits = sorted(glob.glob(os.path.join(BASE, pre + "*_matrix.mtx.gz")))
    if not hits:
        print("缺文件:", pre); continue
    real_pre = hits[0][:-len("_matrix.mtx.gz")]
    ad = load_one(real_pre)
    ad.obs["sample"] = info["sample"]
    ad.obs["group"] = info["group"]
    ad.obs["tissue"] = info["tissue"]
    ad.obs["sex"] = info["sex"]
    ad.obs_names = [f"{info['sample']}_{b}" for b in ad.obs_names]
    print(f"{info['sample']:10s} {info['group']:8s} {info['tissue']:8s} cells={ad.n_obs:6d} genes={ad.n_vars}")
    adatas.append(ad)

adata = sc.concat(adatas, label="batch", keys=[str(a.obs["sample"].iloc[0]) for a in adatas], index_unique=None)
print("\n合并后:", adata.shape)

# ---------- QC ----------
adata.var["mt"] = adata.var_names.str.upper().str.startswith("MT-")
sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], inplace=True, percent_top=None)

print("\n质控前每样本细胞数:")
print(adata.obs.groupby("sample", observed=True).size())

n0 = adata.n_obs
adata = adata[(adata.obs.n_genes_by_counts >= 300) &
              (adata.obs.n_genes_by_counts <= 8000) &
              (adata.obs.total_counts >= 500) &
              (adata.obs.pct_counts_mt <= 5)].copy()
sc.pp.filter_genes(adata, min_cells=3)
print(f"\n质控后: {adata.n_obs} 细胞 (去除 {n0 - adata.n_obs}), {adata.n_vars} 基因")

adata.write(os.path.join(OUT, "01_qc.h5ad"))
print("已存 01_qc.h5ad")