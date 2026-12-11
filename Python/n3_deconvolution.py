#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
N3 组织构成去卷积（探索性 NNLS，参考签名来自 GSE231569 单核 pseudobulk）。
- 参考签名：4 例单核跨样本合并，按 12 类细胞类型平均 log-CPM，构建 S(基因 x 类型)。
- 目标：GSE73680 26 对斑块/配对正常 bulk 各样本估计细胞类型比例。
- 风险（须在稿件局限性写明）：参考仅 n=4、与分组共线；bulk 为 Agilent 阵列、sc 为单细胞，
  尺度/捕获偏差不同；结果为敏感性参考，不作为构成校正后的独立通路证据。
"""
import os, re, gzip
import numpy as np, pandas as pd
from scipy.optimize import nnls

BASE = "/home/user/Doubao/chats/606101212221954/stone_sc/v11"
DATA = os.path.join(BASE, "data"); OUT = os.path.join(BASE, "out")
os.makedirs(OUT, exist_ok=True)

# ---------- 1. bulk 原始信号 -> gene 平均 ----------
def parse_soft(path):
    rows, in_t, header = {}, False, None
    with gzip.open(path, "rt", errors="ignore") as f:
        for line in f:
            if line.startswith("!platform_table_begin"): in_t = True; continue
            if line.startswith("!platform_table_end"): break
            if not in_t: continue
            parts = line.rstrip("\n").split("\t")
            if header is None: header = [h.strip() for h in parts]; continue
            rec = dict(zip(header, parts)); pid = rec.get("ID","").strip()
            sym = (rec.get("GENE_SYMBOL") or "").strip()
            ctl = (rec.get("CONTROL_TYPE") or "").strip()
            if not pid or ctl.lower()=="pos": continue
            m = re.search(r"([A-Za-z0-9][A-Z0-9\.\-]*)", sym)
            if m: rows[pid] = m.group(1)
    return rows
probe2gene = parse_soft(os.path.join(DATA, "GPL17077_family.soft.gz"))

sig = pd.read_csv(os.path.join(DATA, "GSE73680_Normalized_signals.txt.gz"),
                  sep="\t", index_col=0, compression="gzip")
sig = sig.apply(pd.to_numeric, errors="coerce").dropna(axis=1, how="all")
sig = sig[~sig.index.str.contains("Corner", case=False)]
sig = sig[~sig.index.str.match(r"GE_|Dark|Bright", case=False)]

def col_key(h):
    m = re.search(r"ST(\d+)\s*\(([FM])\)\s*([NPC])", h)
    return (m.group(1), m.group(2), m.group(3)) if m else (None,None,None)
meta = {c: col_key(c) for c in sig.columns}
mdf = pd.DataFrame(meta, index=["st","sex","grp"]).T.dropna(subset=["st"])
pairs = [st for st, sub in mdf.groupby("st") if {"N","P"} <= set(sub["grp"])]
Ncol, Pcol = {}, {}
for st in pairs:
    Ncol[st] = mdf.index[(mdf.st==st)&(mdf.grp=="N")][0]
    Pcol[st] = mdf.index[(mdf.st==st)&(mdf.grp=="P")][0]
used = [Ncol[s] for s in pairs] + [Pcol[s] for s in pairs]
X = sig[used].copy()
X["gene"] = [probe2gene.get(p) for p in X.index]
Xg = X.dropna(subset=["gene"]).groupby("gene").mean(numeric_only=True)

design = pd.read_csv(os.path.join(OUT, "limma_pkg", "design.csv"))
Xg = Xg[design["sample"].tolist()]
print("bulk gene matrix:", Xg.shape)

# ---------- 2. sc pseudobulk -> 类型签名 S ----------
pb = pd.read_csv(os.path.join(BASE, "..", "out", "pseudobulk_cpm_full.csv"), index_col=0)
pbd = pd.read_csv(os.path.join(BASE, "..", "out", "pseudobulk_design.csv"))
pbd.index = pbd.iloc[:,0] if "sample" not in pbd.columns else pbd["sample"]
# 行名 sample|celltype
pb.index = [i.split("|")[1] if "|" in i else i for i in pb.index]
# 按 celltype 合并平均（跨 4 例）
S = pb.groupby(level=0).mean(numeric_only=True).T  # gene x celltype
print("sc signature:", S.shape)

# ---------- 3. 共同基因 + marker 选择 ----------
common = Xg.index.intersection(S.index)
Xc = Xg.loc[common]; Sc = S.loc[common]
# marker：sc 跨类型方差 top；bulk 表达方差 top
sc_var = Sc.var(axis=1); bulk_var = Xc.var(axis=1)
keep = sc_var.index[(sc_var > np.quantile(sc_var, 0.8)) & (bulk_var > np.quantile(bulk_var, 0.5))]
print("common genes:", len(common), "| marker genes kept:", len(keep))

Xm = Xc.loc[keep]; Sm = Sc.loc[keep]

# ---------- 4. 尺度对齐（基因内 z-score）后 NNLS ----------
def zscore_rows(df):
    mu = df.mean(axis=1); sd = df.std(axis=1).replace(0, np.nan)
    return df.sub(mu, axis=0).div(sd, axis=0).fillna(0)

Xz = zscore_rows(Xm)
Sz = zscore_rows(Sm)

# NNLS 逐样本
prop = {}
for s in Xz.columns:
    w, _ = nnls(Sz.values, Xz[s].values)
    if w.sum() > 0:
        w = w / w.sum()
    prop[s] = w
prop = pd.DataFrame(prop, index=Sm.columns).T
prop.to_csv(os.path.join(OUT, "n3_celltype_proportions.csv"), encoding="utf-8")

# ---------- 5. 配对构成差异 ----------
rows = []
for ct in Sm.columns:
    n_vals = [prop.loc[Ncol[s], ct] for s in pairs]
    p_vals = [prop.loc[Pcol[s], ct] for s in pairs]
    diff = np.array(p_vals) - np.array(n_vals)
    # Wilcoxon signed-rank
    from scipy.stats import wilcoxon
    try:
        stat, p = wilcoxon(p_vals, n_vals, zero_method="wilcox", alternative="two-sided")
    except Exception:
        p = np.nan
    rows.append({
        "celltype": ct, "N_mean": np.mean(n_vals), "P_mean": np.mean(p_vals),
        "delta_P_minus_N": np.mean(diff), "median_delta": np.median(diff),
        "wilcoxon_p": p, "n_pairs": len(pairs)
    })
comp = pd.DataFrame(rows).sort_values("delta_P_minus_N", ascending=False)
comp.to_csv(os.path.join(OUT, "n3_composition_diff.csv"), index=False, encoding="utf-8")

print("\n=== composition diff (P - N) ===")
print(comp.to_string(index=False, float_format=lambda x: f"{x:.4f}"))

# 比例合计校验
print("\nproportion row sums (should ~1):", np.round(prop.sum(axis=1).describe()[["min","max"]].values, 3))
