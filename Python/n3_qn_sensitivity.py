#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
M4 敏感性：NNLS 去卷积在原始 normalized vs qn 矩阵上是否一致。
固定同一套 marker 基因（按原始 normalized 方差选择）与同一 sc 签名 S，
仅把 bulk 输入矩阵从 raw-normalized 换成 expr_qn，重复行 z-score + NNLS，
比较两套比例（逐类型/逐样本相关、构成差异方向与显著性）。
"""
import os, re, gzip
import numpy as np, pandas as pd
from scipy.optimize import nnls
from scipy.stats import pearsonr, spearmanr, ttest_rel, t as tdist

BASE = "/home/user/Doubao/chats/606101212221954/stone_sc/v11"
DATA = os.path.join(BASE, "data"); OUT = os.path.join(BASE, "out")

# ---------- 1. raw bulk gene matrix (同 n3_deconvolution.py) ----------
def parse_soft(path):
    rows, in_t, header = {}, False, None
    with gzip.open(path, "rt", errors="ignore") as f:
        for line in f:
            if line.startswith("!platform_table_begin"): in_t = True; continue
            if line.startswith("!platform_table_end"): break
            if not in_t: continue
            parts = line.rstrip("\n").split("\t")
            if header is None: header = [h.strip() for h in parts]; continue
            rec = dict(zip(header, parts)); pid = rec.get("ID", "").strip()
            sym = (rec.get("GENE_SYMBOL") or "").strip()
            ctl = (rec.get("CONTROL_TYPE") or "").strip()
            if not pid or ctl.lower() == "pos": continue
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
    return (m.group(1), m.group(2), m.group(3)) if m else (None, None, None)
meta = {c: col_key(c) for c in sig.columns}
mdf = pd.DataFrame(meta, index=["st", "sex", "grp"]).T.dropna(subset=["st"])
pairs = [st for st, sub in mdf.groupby("st") if {"N", "P"} <= set(sub["grp"])]
Ncol, Pcol = {}, {}
for st in pairs:
    Ncol[st] = mdf.index[(mdf.st == st) & (mdf.grp == "N")][0]
    Pcol[st] = mdf.index[(mdf.st == st) & (mdf.grp == "P")][0]
used = [Ncol[s] for s in pairs] + [Pcol[s] for s in pairs]
X = sig[used].copy()
X["gene"] = [probe2gene.get(p) for p in X.index]
Xg = X.dropna(subset=["gene"]).groupby("gene").mean(numeric_only=True)

# ---------- 2. sc pseudobulk 签名 S ----------
pb = pd.read_csv(os.path.join(BASE, "..", "out", "pseudobulk_cpm_full.csv"), index_col=0)
pb.index = [i.split("|")[1] if "|" in i else i for i in pb.index]
S = pb.groupby(level=0).mean(numeric_only=True).T  # gene x celltype

# ---------- 3. qn bulk gene matrix ----------
qn = pd.read_csv(os.path.join(OUT, "matrices", "expr_qn.csv"), index_col=0)
qn = qn.apply(pd.to_numeric, errors="coerce")
# 统一列名对齐 raw used
qn = qn.reindex(columns=used)
assert qn.shape[1] == len(used), f"qn cols {qn.shape[1]} != used {len(used)}"

# ---------- 4. common 基因 + marker（按 raw 方差选，固定） ----------
common = Xg.index.intersection(S.index).intersection(qn.index)
Xc = Xg.loc[common]; Sc = S.loc[common]; Qc = qn.loc[common]
sc_var = Sc.var(axis=1); bulk_var = Xc.var(axis=1)
keep = sc_var.index[(sc_var > np.quantile(sc_var, 0.8)) & (bulk_var > np.quantile(bulk_var, 0.5))]
print("common genes:", len(common), "| marker kept:", len(keep))

Xm = Xc.loc[keep]; Sm = Sc.loc[keep]; Qm = Qc.loc[keep]

def zscore_rows(df):
    mu = df.mean(axis=1); sd = df.std(axis=1).replace(0, np.nan)
    return df.sub(mu, axis=0).div(sd, axis=0).fillna(0)

def run_nnls(Xmat, Smat):
    Xz = zscore_rows(Xmat); Sz = zscore_rows(Smat)
    prop = {}
    for s in Xz.columns:
        w, _ = nnls(Sz.values, Xz[s].values)
        if w.sum() > 0: w = w / w.sum()
        prop[s] = w
    return pd.DataFrame(prop, index=Sm.columns).T

prop_raw = run_nnls(Xm, Sm)
prop_qn = run_nnls(Qm, Sm)
prop_raw.to_csv(os.path.join(OUT, "n3_proportions_raw_verify.csv"), encoding="utf-8")
prop_qn.to_csv(os.path.join(OUT, "n3_proportions_qn.csv"), encoding="utf-8")

# ---------- 5. 逐细胞类型：两套比例相关 ----------
rows = []
for ct in Sm.columns:
    a = prop_raw[ct].values; b = prop_qn[ct].values
    r_p = pearsonr(a, b)[0]; r_s = spearmanr(a, b)[0]
    # 构成差异 P-N
    dn = np.array([prop_raw.loc[Ncol[s], ct] for s in pairs])
    dp = np.array([prop_raw.loc[Pcol[s], ct] for s in pairs])
    qn = np.array([prop_qn.loc[Ncol[s], ct] for s in pairs])
    qp = np.array([prop_qn.loc[Pcol[s], ct] for s in pairs])
    d_raw = dp - dn; d_qn = qp - qn
    # 与稿件 3.3 同口径：配对 t 检验 + 配对差均值 95%CI (df=25)
    def paired_stats(diff):
        m = diff.mean(); se = diff.std(ddof=1)/np.sqrt(len(diff))
        tcrit = tdist.ppf(0.975, len(diff)-1)
        return m, se, m-tcrit*se, m+tcrit*se
    mr, ser, lbr, ubr = paired_stats(d_raw)
    mq, seq, lbq, ubq = paired_stats(d_qn)
    pr = ttest_rel(dp, dn)[1]
    pq = ttest_rel(qp, qn)[1]
    rows.append({
        "celltype": ct, "pearson_raw_vs_qn": r_p, "spearman": r_s,
        "delta_raw": mr, "CI_raw_lo": lbr, "CI_raw_hi": ubr, "p_t_raw": pr,
        "delta_qn": mq, "CI_qn_lo": lbq, "CI_qn_hi": ubq, "p_t_qn": pq,
    })
cmp_df = pd.DataFrame(rows)
cmp_df.to_csv(os.path.join(OUT, "n3_qn_sensitivity_compare.csv"), index=False, encoding="utf-8")

print("\n=== per-celltype raw vs qn proportion correlation & delta ===")
print(cmp_df.to_string(index=False, float_format=lambda x: f"{x:.4f}"))

# 全体样本×类型 向量相关
all_a = prop_raw.values.flatten(); all_b = prop_qn.values.flatten()
print("\nGlobal vector pearson:", round(pearsonr(all_a, all_b)[0], 4),
      "spearman:", round(spearmanr(all_a, all_b)[0], 4))
# delta 向量相关
deltas_raw = []; deltas_qn = []
for ct in Sm.columns:
    for s in pairs:
        deltas_raw.append(prop_raw.loc[Pcol[s], ct] - prop_raw.loc[Ncol[s], ct])
        deltas_qn.append(prop_qn.loc[Pcol[s], ct] - prop_qn.loc[Ncol[s], ct])
print("Paired-delta vector pearson:", round(pearsonr(deltas_raw, deltas_qn)[0], 4))
# 符号一致率
agree = np.mean(np.sign(deltas_raw) == np.sign(deltas_qn))
print("Delta sign agreement:", round(agree, 4))
