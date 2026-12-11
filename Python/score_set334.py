#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
严重2: 用 qn camera 口径集内 t>0 上调基因并集(334)在单核 03_annotated.h5ad 上重打分。
口径与旧跨层打分一致: use_raw=True, sc.tl.score_genes, 按 celltype x sample 取样本级均值,
比较 Stone - Healthy 均值差。
"""
import os, numpy as np, pandas as pd, scanpy as sc

BASE = "/home/user/Doubao/chats/606101212221954/stone_sc"
OUT = os.path.join(BASE, "out")

genes = [g.strip() for g in open(os.path.join(BASE, "set334_up_genes.txt")) if g.strip()]
print("input genes:", len(genes))

adata = sc.read_h5ad(os.path.join(OUT, "03_annotated.h5ad"))
present = [g for g in genes if g in adata.raw.var_names]
missing = [g for g in genes if g not in adata.raw.var_names]
print("mapped to raw:", len(present), "| missing:", len(missing))
print("missing sample:", missing[:20])

sc.tl.score_genes(adata, present, score_name="SET334", use_raw=True, random_state=0)

# 样本级均值: celltype x group x sample
smp = adata.obs.groupby(["celltype", "group", "sample"], observed=True)["SET334"].mean().reset_index()
smp.to_csv(os.path.join(OUT, "set334_score_sample_level.csv"), index=False, encoding="utf-8-sig")

# celltype x group 均值(样本均值再平均, 与旧口径一致: 先样本级均值)
piv = smp.groupby(["celltype", "group"])["SET334"].mean().unstack()
piv.columns = [c for c in piv.columns]
piv["Stone_minus_Healthy"] = piv["Stone"] - piv["Healthy"]
piv = piv.sort_values("Stone_minus_Healthy")
print("\n=== celltype x group 样本级均值 (Stone-Healthy 排序) ===")
print(piv.round(4).to_string())

# 逐样本明细
print("\n=== 逐样本明细 ===")
print(smp.pivot_table(index="celltype", columns=["group", "sample"], values="SET334").round(4).to_string())

piv.round(4).to_csv(os.path.join(OUT, "set334_score_celltype_group.csv"), encoding="utf-8-sig")
