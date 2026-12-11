#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Export median-centered bulk matrix + design table + GMT for limma
fry/roast/camera (run on Windows R). Output to out/limma_pkg/.
"""
import os, re, gzip, shutil
import numpy as np, pandas as pd

BASE = "/home/user/Doubao/chats/606101212221954/stone_sc/v11"
DATA = os.path.join(BASE, "data"); OUT = os.path.join(BASE, "out", "limma_pkg")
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
# per-sample median centering
X = X.subtract(X.median(axis=0), axis=1)

# probe -> gene collapse (mean)
X["gene"] = [probe2gene.get(p) for p in X.index]
Xg = X.dropna(subset=["gene"]).groupby("gene").mean(numeric_only=True)
Xg = Xg.round(5)

# design table
design_rows = []
for s in pairs:
    design_rows.append({"sample": Ncol[s], "patient": s, "group": "N"})
    design_rows.append({"sample": Pcol[s], "patient": s, "group": "P"})
design = pd.DataFrame(design_rows)

# align columns
Xg = Xg[design["sample"].tolist()]
Xg.to_csv(os.path.join(OUT, "expr_matrix.csv"), encoding="utf-8")
design.to_csv(os.path.join(OUT, "design.csv"), index=False, encoding="utf-8")

for g in ["kegg.gmt", "go_bp.gmt"]:
    shutil.copy(os.path.join(DATA, "gmt", g), os.path.join(OUT, g))

print("expr:", Xg.shape, "samples:", len(design))
print("pairs:", len(pairs))
# list six focus terms in kegg gmt
with open(os.path.join(DATA, "gmt", "kegg.gmt")) as f:
    for line in f:
        t = line.split("\t")[1]
        if any(k in t.lower() for k in ["lysosome","proteasome","phagosome","antigen","neutrophil extracellular","lupus"]):
            print("  KEGG term:", t)
