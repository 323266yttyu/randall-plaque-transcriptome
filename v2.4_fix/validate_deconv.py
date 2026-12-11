#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""去卷积独立验证（两条）：
A. split-half marker 稳定性：1983 个 marker 随机对半，各自独立 NNLS，比较比例与配对差值。
B. 留出基因反证：用未入选 marker 的各细胞类型特异高表达基因，检验与估计比例的对应关系。
输出：v2.4_fix/ 下 CSV + 控制台摘要。
"""
import os, re, gzip, json
import numpy as np, pandas as pd
from scipy.optimize import nnls
from scipy.stats import pearsonr, spearmanr, wilcoxon

BASE = "/home/user/Doubao/chats/606101212221954/stone_sc"
V11 = os.path.join(BASE, "v11")
OUT = os.path.join(BASE, "v2.4_fix")
os.makedirs(OUT, exist_ok=True)
RNG = np.random.default_rng(20261211)

# ---------- 复用 v11 脚本的前三步：bulk 矩阵、sc 签名、marker ----------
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

probe2gene = parse_soft(os.path.join(V11, "data", "GPL17077_family.soft.gz"))
sig = pd.read_csv(os.path.join(V11, "data", "GSE73680_Normalized_signals.txt.gz"),
                  sep="\t", index_col=0, compression="gzip")
sig = sig.apply(pd.to_numeric, errors="coerce").dropna(axis=1, how="all")
sig = sig[~sig.index.str.contains("Corner", case=False)]
sig = sig[~sig.index.str.match(r"GE_|Dark|Bright", case=False)]

def col_key(h):
    m = re.search(r"ST(\d+)\s*\(([FM])\)\s*([NPC])", h)
    return (m.group(1), m.group(2), m.group(3)) if m else (None,None,None)
mdf = pd.DataFrame({c: col_key(c) for c in sig.columns}, index=["st","sex","grp"]).T.dropna(subset=["st"])
pairs = [st for st, sub in mdf.groupby("st") if {"N","P"} <= set(sub["grp"])]
Ncol = {s: mdf.index[(mdf.st==s)&(mdf.grp=="N")][0] for s in pairs}
Pcol = {s: mdf.index[(mdf.st==s)&(mdf.grp=="P")][0] for s in pairs}
used = [Ncol[s] for s in pairs] + [Pcol[s] for s in pairs]
X = sig[used].copy(); X["gene"] = [probe2gene.get(p) for p in X.index]
Xg = X.dropna(subset=["gene"]).groupby("gene").mean(numeric_only=True)
design = pd.read_csv(os.path.join(V11, "out", "limma_pkg", "design.csv"))
Xg = Xg[design["sample"].tolist()]
print("bulk:", Xg.shape, "| 配对数:", len(pairs))

pb = pd.read_csv(os.path.join(BASE, "out", "pseudobulk_cpm_full.csv"), index_col=0)
pb.index = [i.split("|")[1] if "|" in i else i for i in pb.index]
S = pb.groupby(level=0).mean(numeric_only=True).T
print("sc signature:", S.shape)

common = Xg.index.intersection(S.index)
Xc, Sc = Xg.loc[common], S.loc[common]
sc_var, bulk_var = Sc.var(axis=1), Xc.var(axis=1)
keep = sc_var.index[(sc_var > np.quantile(sc_var, 0.8)) & (bulk_var > np.quantile(bulk_var, 0.5))]
print("common:", len(common), "| markers:", len(keep))

def zscore_rows(df):
    mu = df.mean(axis=1); sd = df.std(axis=1).replace(0, np.nan)
    return df.sub(mu, axis=0).div(sd, axis=0).fillna(0)

def run_nnls(genes):
    Xm, Sm = Xc.loc[genes], Sc.loc[genes]
    Xz, Sz = zscore_rows(Xm), zscore_rows(Sm)
    out = {}
    for s in Xz.columns:
        w, _ = nnls(Sz.values, Xz[s].values)
        out[s] = w / w.sum() if w.sum() > 0 else w
    return pd.DataFrame(out, index=Sm.columns).T

# ---------- A. split-half ----------
genes = np.array(keep)
perm = RNG.permutation(len(genes))
h1, h2 = genes[perm[:len(genes)//2]], genes[perm[len(genes)//2:]]
p_full = run_nnls(list(genes))
p_h1 = run_nnls(list(h1)); p_h2 = run_nnls(list(h2))
p_full.to_csv(os.path.join(OUT, "prop_full.csv")); p_h1.to_csv(os.path.join(OUT, "prop_half1.csv")); p_h2.to_csv(os.path.join(OUT, "prop_half2.csv"))

rowsA = []
for ct in p_full.columns:
    r12 = pearsonr(p_h1[ct], p_h2[ct])[0]
    r1f = pearsonr(p_h1[ct], p_full[ct])[0]
    r2f = pearsonr(p_h2[ct], p_full[ct])[0]
    d1 = np.array([p_h1.loc[Pcol[s], ct] - p_h1.loc[Ncol[s], ct] for s in pairs])
    d2 = np.array([p_h2.loc[Pcol[s], ct] - p_h2.loc[Ncol[s], ct] for s in pairs])
    sign = (np.sign(d1) == np.sign(d2)).mean()
    rowsA.append({"celltype": ct, "r_half1_half2": r12, "r_h1_full": r1f, "r_h2_full": r2f,
                  "delta_sign_agree": sign, "delta_r": pearsonr(d1, d2)[0] if np.std(d1)>0 and np.std(d2)>0 else np.nan,
                  "delta_h1": d1.mean(), "delta_h2": d2.mean()})
A = pd.DataFrame(rowsA)
A.to_csv(os.path.join(OUT, "split_half_marker.csv"), index=False)
print("\n=== A. split-half marker（11 类）===")
print(A.to_string(index=False, float_format=lambda x: f"{x:.4f}"))
sign_all = np.mean([ (np.sign(np.array([p_h1.loc[Pcol[s],ct]-p_h1.loc[Ncol[s],ct] for s in pairs]))==
                      np.sign(np.array([p_h2.loc[Pcol[s],ct]-p_h2.loc[Ncol[s],ct] for s in pairs]))).mean()
                     for ct in p_full.columns])
print(f"平均符号一致率: {sign_all:.4f} | 最小类别 r: {A.r_half1_half2.min():.4f}")

# ---------- B. 留出基因反证 ----------
# 留出集：不在 marker 中的基因里，各类型 sc 特异性（该类型 z 最高、其余低）
Sz_all = zscore_rows(Sc)
holdout, holdout_of = [], {}
for ct in Sc.columns:
    others = [c for c in Sc.columns if c != ct]
    spec = Sz_all[ct] - Sz_all[others].max(axis=1)
    cand = spec[(spec > 1.0)].index.difference(set(keep))
    cand = pd.Series(spec.loc[cand]).sort_values(ascending=False).index[:60]
    holdout_of[ct] = list(cand)
    holdout += list(cand)
holdout = list(dict.fromkeys(holdout))
print(f"\n留出基因数: {len(holdout)}（每类取至多 60 个，均不在 marker 集内）")

Xh = zscore_rows(Xc.loc[holdout])
rowsB = []
for ct in Sc.columns:
    g = [x for x in holdout_of[ct] if x in Xh.index]
    if not g:
        continue
    score = Xh.loc[g].mean(axis=0)          # 样本级留出签名得分
    prop = p_full[ct].reindex(score.index)
    r_p = pearsonr(score.values, prop.values)[0]
    rho = spearmanr(score.values, prop.values)[0]
    # 配对差值层面
    sc_d = np.array([score[Pcol[s]] - score[Ncol[s]] for s in pairs])
    pr_d = np.array([prop[Pcol[s]] - prop[Ncol[s]] for s in pairs])
    r_d = pearsonr(sc_d, pr_d)[0] if np.std(sc_d) > 0 and np.std(pr_d) > 0 else np.nan
    rowsB.append({"celltype": ct, "n_holdout_genes": len(g), "r_sample_level": r_p,
                  "rho_sample_level": rho, "r_paired_delta": r_d,
                  "p_sample_level": pearsonr(score.values, prop.values)[1]})
B = pd.DataFrame(rowsB)
B.to_csv(os.path.join(OUT, "holdout_gene_validation.csv"), index=False)
print("\n=== B. 留出基因 vs 估计比例 ===")
print(B.to_string(index=False, float_format=lambda x: f"{x:.4g}"))

with open(os.path.join(OUT, "summary.json"), "w", encoding="utf-8") as f:
    json.dump({"n_markers": len(keep), "n_common": len(common),
               "split_half_mean_sign_agree": float(sign_all),
               "split_half_min_r": float(A.r_half1_half2.min()),
               "split_half_median_r": float(A.r_half1_half2.median()),
               "holdout_median_r": float(B.r_sample_level.median()),
               "holdout_min_r": float(B.r_sample_level.min()),
               "holdout_n_genes_total": len(holdout)}, f, ensure_ascii=False, indent=2)
print("\n输出目录:", OUT)