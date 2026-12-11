#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
N6 (v1.2): investigate the global direction shift (mean t = -0.294).
- Per-sample overall intensity (median / mean / quantiles) for N vs P.
- Direction counts (t>0 / t<0) among all genes and nominal P<0.05.
- Re-normalization: (a) per-sample median centering, (b) quantile normalization.
  Recompute paired P-N differences and one-sample t; compare whether the
  negative global shift disappears or changes conclusions.
"""
import os, re, gzip
import numpy as np, pandas as pd
from scipy import stats

BASE = "/home/user/Doubao/chats/606101212221954/stone_sc/v11"
DATA = os.path.join(BASE, "data"); OUT = os.path.join(BASE, "out")
os.makedirs(OUT, exist_ok=True)

# ---------- load platform probe -> gene ----------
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
sig = sig.apply(pd.to_numeric, errors="coerce")
sig = sig.dropna(axis=1, how="all")
sig = sig[~sig.index.str.contains("Corner", case=False)]
sig = sig[~sig.index.str.match(r"GE_|Dark|Bright", case=False)]

def col_key(h):
    m = re.search(r"ST(\d+)\s*\(([FM])\)\s*([NPC])", h)
    return (m.group(1), m.group(2), m.group(3)) if m else (None,None,None)
meta = {c: col_key(c) for c in sig.columns}
mdf = pd.DataFrame(meta, index=["st","sex","grp"]).T
mdf = mdf.dropna(subset=["st"])
pairs = [st for st, sub in mdf.groupby("st") if {"N","P"} <= set(sub["grp"])]
print("pairs:", len(pairs))

Ncol, Pcol = {}, {}
for st in pairs:
    Ncol[st] = mdf.index[(mdf.st==st)&(mdf.grp=="N")][0]
    Pcol[st] = mdf.index[(mdf.st==st)&(mdf.grp=="P")][0]

# ---------- per-sample overall intensity ----------
sample_intensity = []
for c in sig.columns:
    v = sig[c].dropna().values.astype(float)
    sample_intensity.append({"sample": c, "st": mdf.loc[c,"st"], "grp": mdf.loc[c,"grp"],
                             "median": np.median(v), "mean": v.mean(),
                             "q25": np.quantile(v,0.25), "q75": np.quantile(v,0.75)})
si = pd.DataFrame(sample_intensity)
si.to_csv(os.path.join(OUT, "n6_sample_intensity.csv"), index=False)
print("\n[sample intensity] N median-of-medians:",
      round(si[si.grp=="N"]["median"].median(),3),
      " P median-of-medians:", round(si[si.grp=="P"]["median"].median(),3))
print("N mean:", round(si[si.grp=="N"]["mean"].mean(),3), " P mean:", round(si[si.grp=="P"]["mean"].mean(),3))

# ---------- build probe-level P-N difference matrices under 3 normalizations ----------
def collapse_gene(diff_probe):
    diff_probe["gene"] = [probe2gene.get(p) for p in diff_probe.index]
    return diff_probe.dropna(subset=["gene"]).groupby("gene").mean(numeric_only=True)

def paired_t(diff_g):
    rows = []
    for g, row in diff_g.iterrows():
        d = row.values.astype(float)
        t, p = stats.ttest_1samp(d, 0.0, nan_policy="omit")
        rows.append((g, t, p))
    r = pd.DataFrame(rows, columns=["gene","t","p"]).dropna(subset=["t"])
    r["fdr"] = stats.false_discovery_control(r["p"].values, method="bh")
    return r

# raw
Nraw = pd.DataFrame({st: sig[Ncol[st]] for st in pairs})
Praw = pd.DataFrame({st: sig[Pcol[st]] for st in pairs})
diff_raw = Praw - Nraw
res_raw = paired_t(collapse_gene(diff_raw))

# all paired sample columns (original names)
used_cols = [Ncol[st] for st in pairs] + [Pcol[st] for st in pairs]
all_sample = sig[used_cols]

# (a) per-sample median centering: subtract each sample's own gene median
med = all_sample.median(axis=0)
centered = all_sample.subtract(med, axis=1)
Nc = pd.DataFrame({st: centered[Ncol[st]] for st in pairs})
Pc = pd.DataFrame({st: centered[Pcol[st]] for st in pairs})
diff_cent = Pc - Nc
res_cent = paired_t(collapse_gene(diff_cent))

# (b) quantile normalization
def quantile_normalize(df):
    rank_mean = df.stack().groupby(df.rank(method="first").stack().astype(int)).mean()
    qn = df.rank(method="min").stack().map(rank_mean).unstack()
    return qn
qn = quantile_normalize(all_sample)
Nq = pd.DataFrame({st: qn[Ncol[st]] for st in pairs})
Pq = pd.DataFrame({st: qn[Pcol[st]] for st in pairs})
diff_qn = Pq - Nq
res_qn = paired_t(collapse_gene(diff_qn))

def summ(r, tag):
    nom = r[r.p<0.05]
    return {"method": tag, "genes": len(r), "mean_t": round(r.t.mean(),4),
            "sd_t": round(r.t.std(),4), "t_pos": int((r.t>0).sum()),
            "t_neg": int((r.t<0).sum()), "nominal": len(nom),
            "nom_pos": int((nom.t>0).sum()), "nom_neg": int((nom.t<0).sum()),
            "t_gt1.96": int((r.t>1.96).sum()), "t_lt-1.96": int((r.t<-1.96).sum()),
            "min_fdr": round(r.fdr.min(),4), "fdr05": int((r.fdr<0.05).sum())}

summary = pd.DataFrame([summ(res_raw,"raw"), summ(res_cent,"median_centered"),
                        summ(res_qn,"quantile_norm")])
summary.to_csv(os.path.join(OUT,"n6_normalization_compare.csv"), index=False)
print("\n[N6 normalization comparison]")
print(summary.to_string(index=False))

# save res tables for reuse
res_raw.to_csv(os.path.join(OUT,"n6_raw_gene_stats.csv"), index=False)
res_cent.to_csv(os.path.join(OUT,"n6_centered_gene_stats.csv"), index=False)
res_qn.to_csv(os.path.join(OUT,"n6_qn_gene_stats.csv"), index=False)
print("\nN6 DONE")
