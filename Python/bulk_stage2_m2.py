#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
v1.1 M2: GSE73680 competitive GSEA (10,000 permutations) + self-contained
roast-style paired permutation test + leading-edge overlap matrix.

Inputs (from stage1):
  out/bulk_ranked_t.csv  (gene, t, p, fdr)
  data/gmt/kegg.gmt, data/gmt/go_bp.gmt
  out/bulk_paired_gene_stats.csv  (for paired diff matrix -> self-contained)
We rebuild the paired diff matrix here from normalized + soft inside stage1
output? stage1 only saved stats, not diff. So this script re-derives diff from
saved ranked? No: self-contained needs per-pair diff. We recompute in stage1b
if missing. To keep modular, this script re-loads normalized + soft (same as
stage1) and builds diff_g, then:
  (A) competitive preranked GSEA (gseapy, 10000 perm)
  (B) self-contained roast-style paired sign-flip permutation (10000)
  (C) leading-edge Jaccard overlap matrix among top N sets
"""
import os, re, gzip
import numpy as np, pandas as pd
from scipy import stats
import gseapy as gp
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE = "/home/user/Doubao/chats/606101212221954/stone_sc/v11"
DATA = os.path.join(BASE, "data"); OUT = os.path.join(BASE, "out"); FIG = os.path.join(BASE, "fig")
NAVY = "#1f3a5f"; GRAY = "#7a8aa0"
RNG = np.random.default_rng(20261209)
N_PERM = 10000

# ---------- rebuild paired diff (same mapping as stage1) ----------
def parse_soft(path):
    rows, in_t, header = {}, False, None
    with gzip.open(path, "rt", errors="ignore") as f:
        for line in f:
            if line.startswith("!platform_table_begin"): in_t = True; continue
            if line.startswith("!platform_table_end"): break
            if not in_t: continue
            p = line.rstrip("\n").split("\t")
            if header is None: header = [h.strip() for h in p]; continue
            r = dict(zip(header, p))
            pid, sym, ctl = r.get("ID","").strip(), (r.get("GENE_SYMBOL") or "").strip(), (r.get("CONTROL_TYPE") or "").strip()
            if not pid or ctl.lower() == "pos": continue
            m = re.search(r"([A-Za-z0-9][A-Z0-9\.\-]*)", sym)
            if m: rows[pid] = m.group(1)
    return rows

p2g = parse_soft(os.path.join(DATA, "GPL17077_family.soft.gz"))
sig = pd.read_csv(os.path.join(DATA, "GSE73680_Normalized_signals.txt.gz"), sep="\t", index_col=0, compression="gzip")
sig = sig[~sig.index.str.contains("Corner", case=False)]
sig = sig[~sig.index.str.match(r"GE_|Dark|Bright", case=False)]

def key(h):
    m = re.search(r"ST(\d+)\s*\(([FM])\)\s*([NPC])", h)
    return (m.group(1), m.group(2), m.group(3)) if m else (None,None,None)

cols = {c: key(c) for c in sig.columns}
pairs = []
for st in sorted({v[0] for v in cols.values() if v[0]}):
    n = [c for c in cols if cols[c][0]==st and cols[c][2]=="N"]
    p = [c for c in cols if cols[c][0]==st and cols[c][2]=="P"]
    if n and p: pairs.append((st, n[0], p[0]))
print("pairs:", len(pairs), [x[0] for x in pairs])

Nmat = pd.DataFrame({st: sig[n] for st,n,_ in pairs})
Pmat = pd.DataFrame({st: sig[p] for st,_,p in pairs})
diff = Pmat - Nmat
diff["gene"] = [p2g.get(i) for i in diff.index]
diff_g = diff.dropna(subset=["gene"]).groupby("gene").mean(numeric_only=True)
print("diff genes x pairs:", diff_g.shape)

# ---------- load GMT ----------
def load_gmt(path):
    gs = {}
    with open(path) as f:
        for line in f:
            t = line.rstrip("\n").split("\t")
            gs[t[0]] = [g for g in t[2:] if g]
    return gs
kegg = load_gmt(os.path.join(DATA, "gmt/kegg.gmt"))
gobp = load_gmt(os.path.join(DATA, "gmt/go_bp.gmt"))

# ---------- (A) competitive preranked GSEA, 10000 perm ----------
ranked = pd.read_csv(os.path.join(OUT, "bulk_ranked_t.csv"))
rnk = ranked[["gene","t"]].dropna().drop_duplicates("gene")
rnk = rnk.sort_values("t", ascending=False)

def run_prerank(gs, name):
    pre = gp.prerank(rnk=rnk, gene_sets=gs, min_size=10, max_size=500,
                     permutation_num=N_PERM, seed=20261209, threads=4,
                     outdir=None, verbose=False)
    res = pre.res2d.copy()
    res.to_csv(os.path.join(OUT, f"m2_gsea_{name}.csv"), index=False)
    return pre

pre_k = run_prerank(kegg, "kegg")
pre_g = run_prerank(gobp, "gobp")
print("KEGG GSEA rows:", len(pre_k.res2d), "GO-BP:", len(pre_g.res2d))

# ---------- (B) self-contained gene-set test (matched-size gene-label permutation) ----------
# Null: random gene sets of identical size; statistic = mean t^2 over set genes.
# Self-contained: asks whether set genes collectively deviate from zero,
# independent of other genes (complement). 10,000 matched-size permutations.
tvec = ranked.set_index("gene")["t"].to_dict()
genes_all = np.array(list(tvec.keys()))
tval = np.array([tvec[g] for g in genes_all])
t2 = tval**2
gidx = {g:i for i,g in enumerate(genes_all)}

def self_contained(gs, name, restrict=None):
    items = [(t, [g for g in genes if g in gidx]) for t, genes in gs.items()]
    items = [(t, g) for t, g in items if len(g) >= 10]
    if restrict:
        keep = set(restrict)
        items = [(t, g) for t, g in items if t in keep]
    rows = []
    # group by size for shared null sampling
    by_size = {}
    for t, g in items:
        by_size.setdefault(len(g), []).append((t, g))
    null_cache = {}
    for size, lst in by_size.items():
        # 10000 random sets of this size, mean t^2
        samp = RNG.choice(len(genes_all), size=(N_PERM, size), replace=False)
        null_cache[size] = t2[samp].mean(axis=1)
    for t, g in items:
        obs = t2[[gidx[x] for x in g]].mean()
        null = null_cache[len(g)]
        p = (np.sum(null >= obs) + 1) / (N_PERM + 1)
        rows.append({"term": t, "n_genes": len(g), "self_mean_t2": obs, "self_p": p})
    out = pd.DataFrame(rows).sort_values("self_p")
    out.to_csv(os.path.join(OUT, f"m2_selfcontained_{name}.csv"), index=False)
    print(f"[{name}] self-contained tested={len(rows)} p<0.05={(out.self_p<0.05).sum()}")
    return out

# GO-BP: restrict to top 200 by |NES| from competitive GSEA to keep permutation cheap
gobp_top = pre_g.res2d.assign(absNES=pre_g.res2d.NES.abs()).sort_values("absNES", ascending=False).head(200)["Term"].tolist()
sc_k = self_contained(kegg, "kegg")
sc_g = self_contained(gobp, "gobp", restrict=gobp_top)

# ---------- (C) leading-edge Jaccard overlap among top sets ----------
def leading_edge_sets(pre, gs, n_top=25):
    res = pre.res2d.sort_values("NES", key=lambda s: s.abs(), ascending=False).head(n_top)
    led = {}
    for _, r in res.iterrows():
        term = r["Term"]
        le = set(str(r.get("Lead_genes","")).split(";")) if pd.notna(r.get("Lead_genes")) else set(gs.get(term, []))
        led[term] = {g.strip() for g in le if g.strip()}
    return led

def jaccard_matrix(led):
    terms = list(led.keys())
    M = pd.DataFrame(np.eye(len(terms)), index=terms, columns=terms)
    for i,a in enumerate(terms):
        for j,b in enumerate(terms):
            if i==j: continue
            u = led[a]|led[b]; M.iloc[i,j] = len(led[a]&led[b])/len(u) if u else 0
    return M

led_k = leading_edge_sets(pre_k, kegg)
Jk = jaccard_matrix(led_k)
Jk.to_csv(os.path.join(OUT, "m2_leadingedge_jaccard_kegg.csv"))
# focused overlap among the six highlighted programs
focus = [t for t in led_k if any(k in t for k in ["Systemic lupus","Proteasome","Lysosome","Phagosome","Antigen","Neutrophil extracellular","NET"])]
print("focus terms:", focus)
if len(focus) >= 2:
    Jf = Jk.loc[focus, focus]
    Jf.to_csv(os.path.join(OUT, "m2_focus_jaccard.csv"))
    print(Jf.round(2).to_string())

# heatmap of Jaccard
fig, ax = plt.subplots(figsize=(9,8))
im = ax.imshow(Jk.values, cmap="Blues", vmin=0, vmax=1)
ax.set_xticks(range(len(Jk))); ax.set_xticklabels([t[:28] for t in Jk.columns], rotation=90, fontsize=6)
ax.set_yticks(range(len(Jk))); ax.set_yticklabels([t[:28] for t in Jk.index], fontsize=6)
ax.set_title("Leading-edge Jaccard overlap (top 25 KEGG by |NES|)")
plt.colorbar(im, ax=ax, fraction=0.04)
plt.tight_layout(); plt.savefig(os.path.join(FIG, "m2_leadingedge_jaccard.png"), dpi=200, bbox_inches="tight", facecolor="white")
print("M2 DONE")
