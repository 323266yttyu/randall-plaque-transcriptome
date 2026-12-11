#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
GSE73680 bulk paired re-analysis for v1.1 — Stage 1 (M1).
Parse series_matrix metadata; load normalized signals; map Agilent probes ->
gene symbols via GPL17077 family.soft; build paired N/P differences; per-gene
paired (one-sample) t-test; BH FDR; M1 diagnostics (P histogram, QQ, nominal
count vs 5% expectation, t distribution vs null).
"""
import os, re, gzip
import numpy as np, pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE = "/home/user/Doubao/chats/606101212221954/stone_sc/v11"
DATA = os.path.join(BASE, "data"); OUT = os.path.join(BASE, "out"); FIG = os.path.join(BASE, "fig")
os.makedirs(OUT, exist_ok=True); os.makedirs(FIG, exist_ok=True)
NAVY = "#1f3a5f"; GRAY = "#7a8aa0"

# ---------- 1. parse family.soft platform table: ID -> GENE_SYMBOL ----------
def parse_soft_probe_gene(path):
    rows = {}
    in_table = False; header = None
    with gzip.open(path, "rt", errors="ignore") as f:
        for line in f:
            if line.startswith("!platform_table_begin"):
                in_table = True; continue
            if line.startswith("!platform_table_end"):
                break
            if not in_table:
                continue
            parts = line.rstrip("\n").split("\t")
            if header is None:
                header = [h.strip() for h in parts]; continue
            rec = dict(zip(header, parts))
            pid = rec.get("ID", "").strip()
            sym = (rec.get("GENE_SYMBOL") or "").strip()
            ctl = (rec.get("CONTROL_TYPE") or "").strip()
            if not pid or ctl.lower() == "pos":
                continue
            # first valid symbol token
            m = re.search(r"([A-Za-z0-9][A-Z0-9\.\-]*)", sym)
            if m:
                rows[pid] = m.group(1)
    return rows

probe2gene = parse_soft_probe_gene(os.path.join(DATA, "GPL17077_family.soft.gz"))
print("soft probe->gene mapped:", len(probe2gene))

# ---------- 2. load normalized signals ----------
sig = pd.read_csv(os.path.join(DATA, "GSE73680_Normalized_signals.txt.gz"),
                  sep="\t", index_col=0, compression="gzip")
print("raw signals matrix:", sig.shape)
# drop control corner probes
sig = sig[~sig.index.str.contains("Corner", case=False)]
sig = sig[~sig.index.str.match(r"GE_|Dark|Bright", case=False)]

# ---------- 3. match columns to ST / group ----------
def col_key(h):
    m = re.search(r"ST(\d+)\s*\(([FM])\)\s*([NPC])", h)
    if m:
        return m.group(1), m.group(2), m.group(3)
    return None, None, None

meta = {}
for c in sig.columns:
    st, sx, grp = col_key(c)
    if st:
        meta[c] = (st, sx, grp)
mdf = pd.DataFrame(meta, index=["st", "sex", "grp"]).T
print("matched columns:", len(mdf)); print(mdf.groupby("grp").size())

# pairs: same st with both N and P
pairs = []
for st, sub in mdf.groupby("st"):
    g = set(sub["grp"])
    if "N" in g and "P" in g:
        pairs.append(st)
print("paired ST ids:", len(pairs), pairs)

Nmat, Pmat, used = {}, {}, []
for st in pairs:
    ncol = mdf.index[(mdf.st == st) & (mdf.grp == "N")].tolist()
    pcol = mdf.index[(mdf.st == st) & (mdf.grp == "P")].tolist()
    if ncol and pcol:
        Nmat[st] = sig[ncol[0]]; Pmat[st] = sig[pcol[0]]; used.append(st)
Nmat = pd.DataFrame(Nmat); Pmat = pd.DataFrame(Pmat)
diff = Pmat - Nmat  # probe x pair
print("usable pairs:", len(used), used)

# ---------- 4. probe -> gene collapse (mean across probes) ----------
diff["gene"] = [probe2gene.get(p) for p in diff.index]
diff_g = diff.dropna(subset=["gene"]).groupby("gene").mean(numeric_only=True)
print("genes after collapse:", diff_g.shape)

# ---------- 5. per-gene paired t-test on P-N differences ----------
tstat, pval = [], []
for g, row in diff_g.iterrows():
    d = row.values.astype(float)
    t, p = stats.ttest_1samp(d, 0.0, nan_policy="omit")
    tstat.append(t); pval.append(p)
res = pd.DataFrame({"gene": diff_g.index, "t": tstat, "p": pval})
res["fdr"] = stats.false_discovery_control(res["p"].dropna().values, method="bh")
res = res.sort_values("t", ascending=False).reset_index(drop=True)
res.to_csv(os.path.join(OUT, "bulk_paired_gene_stats.csv"), index=False)
res[["gene", "t", "p", "fdr"]].to_csv(os.path.join(OUT, "bulk_ranked_t.csv"), index=False)

# ---------- 6. M1 diagnostics ----------
p = res["p"].dropna().values
nom = int((p < 0.05).sum()); exp = len(p) * 0.05
print(f"\n[M1] genes={len(p)} nominal P<0.05={nom} expected(5%)={exp:.0f} ratio={nom/exp:.2f}")
print(f"[M1] min FDR={res['fdr'].min():.4f} FDR<0.05={(res['fdr']<0.05).sum()}")
t = res["t"].dropna().values
print(f"[M1] t mean={t.mean():.3f} sd={t.std():.3f} |t|>1.96={(np.abs(t)>1.96).sum()}")

# QQ
order = np.sort(p); exp_q = (np.arange(1, len(order)+1))/len(order)
pd.DataFrame({"obs_p": order, "exp_q": exp_q}).to_csv(os.path.join(OUT, "m1_qq.csv"), index=False)

# M1 figure: P histogram | QQ | t distribution vs N(0,1)
fig, axes = plt.subplots(1, 3, figsize=(13, 4.2))
axes[0].hist(p, bins=40, color=NAVY, alpha=0.85, edgecolor="white")
axes[0].axhline(exp/40, color=GRAY, ls="--", lw=1.2, label=f"uniform expectation={exp:.0f}/bin*")
axes[0].set_title("A. P-value distribution"); axes[0].set_xlabel("P value"); axes[0].set_ylabel("Genes"); axes[0].legend(fontsize=8)
axes[1].scatter(-np.log10(exp_q), -np.log10(order), s=4, color=NAVY)
axes[1].plot([0, 8], [0, 8], color=GRAY, ls="--")
axes[1].set_title("B. Q-Q plot"); axes[1].set_xlabel("Expected -log10(P)"); axes[1].set_ylabel("Observed -log10(P)")
xs = np.linspace(t.min(), t.max(), 300)
axes[2].hist(t, bins=50, density=True, color=NAVY, alpha=0.8, edgecolor="white", label="observed t")
axes[2].plot(xs, stats.norm.pdf(xs, 0, 1), color=GRAY, ls="--", label="N(0,1) null")
axes[2].set_title("C. t-statistic distribution"); axes[2].set_xlabel("t"); axes[2].legend(fontsize=8)
for ax in axes:
    ax.set_facecolor("white"); ax.spines[["top", "right"]].set_visible(False)
plt.tight_layout(); plt.savefig(os.path.join(FIG, "m1_pvalue_diagnostics.png"), dpi=200, bbox_inches="tight", facecolor="white")
print("STAGE1 DONE")
