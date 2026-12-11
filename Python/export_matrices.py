#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Export three gene-level expression matrices (raw / median-centered / quantile-normalized)
and the paired design table for Windows R limma re-analysis (M2/M3/M5 reconciliation).
Probe->gene collapse and pair matching follow n6_normalization.py.
"""
import os, re, gzip
import numpy as np, pandas as pd

BASE = "/home/user/Doubao/chats/606101212221954/stone_sc/v11"
DATA = os.path.join(BASE, "data"); OUT = os.path.join(BASE, "out", "matrices")
os.makedirs(OUT, exist_ok=True)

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
            m = re.search(r"([A-Za-z0-9][A-Za-z0-9\.\-]*)", sym)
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
pairs = sorted(pairs, key=lambda x: int(x))
print("pairs:", len(pairs))

Ncol, Pcol = {}, {}
for st in pairs:
    Ncol[st] = mdf.index[(mdf.st==st)&(mdf.grp=="N")][0]
    Pcol[st] = mdf.index[(mdf.st==st)&(mdf.grp=="P")][0]

# design rows: interleaved N then P per patient
design_rows = []
for st in pairs:
    design_rows.append({"sample": Ncol[st], "patient": st, "group": "N"})
    design_rows.append({"sample": Pcol[st], "patient": st, "group": "P"})
design = pd.DataFrame(design_rows)

# collapse probes -> gene (mean) on the paired sample columns
used = design["sample"].tolist()
sigp = sig[used]
sigp["gene"] = [probe2gene.get(p) for p in sigp.index]
sigp = sigp.dropna(subset=["gene"])
expr = sigp.groupby("gene").mean(numeric_only=True)

# three normalizations on the paired sample matrix
def quantile_normalize(df):
    rank_mean = df.stack().groupby(df.rank(method="first").stack().astype(int)).mean()
    return df.rank(method="min").stack().map(rank_mean).unstack()

expr_raw = expr.copy()
med = expr.median(axis=0)
expr_cent = expr.subtract(med, axis=1)
expr_qn = quantile_normalize(expr)

# align gene list to the prior 22667-gene bulk matrix (limma_pkg/expr_matrix.csv)
old_genes = pd.read_csv(os.path.join(BASE, "out", "limma_pkg", "expr_matrix.csv"),
                        usecols=["gene"])["gene"].astype(str).tolist()
old_set = set(old_genes)
keep = [g for g in expr_raw.index if g in old_set]
print("kept genes:", len(keep), "of old", len(old_set))

for name, mat in [("expr_raw", expr_raw), ("expr_centered", expr_cent), ("expr_qn", expr_qn)]:
    out = mat.loc[keep].reset_index().rename(columns={"gene": "gene"})
    out.to_csv(os.path.join(OUT, name + ".csv"), index=False)
design.to_csv(os.path.join(OUT, "design.csv"), index=False)

print("genes:", expr.shape[0], "samples:", expr.shape[1])
print("raw mean t placeholder; exported to", OUT)
print("DONE")
