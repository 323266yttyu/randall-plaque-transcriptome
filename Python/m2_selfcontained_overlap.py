#!/usr/bin/env python3
# M2: self-contained matched-size gene-label permutation (10000) + leading-edge Jaccard overlap.
# Memory-light: per-set-size null cache only; no large permutation matrix.
import os, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(BASE, "data"); OUT = os.path.join(BASE, "out"); FIG = os.path.join(BASE, "fig")
os.makedirs(OUT, exist_ok=True); os.makedirs(FIG, exist_ok=True)
rng = np.random.default_rng(20261209)
N_PERM = 10000

# ---- ranked t ----
ranked = pd.read_csv(os.path.join(OUT, "bulk_ranked_t.csv"))
ranked = ranked[["gene", "t"]].dropna().drop_duplicates("gene")
t = ranked.set_index("gene")["t"]
t2 = (t ** 2).values
genes = t.index.to_numpy()
gidx = {g: i for i, g in enumerate(genes)}
N = len(genes)
print(f"background genes: {N}")

def load_gmt(p):
    gs = {}
    for line in open(p):
        f = line.rstrip("\n").split("\t")
        gs[f[0]] = [g for g in f[2:] if g]
    return gs

kegg = load_gmt(os.path.join(DATA, "gmt/kegg.gmt"))
gobp = load_gmt(os.path.join(DATA, "gmt/go_bp.gmt"))

# ---- competitive GSEA results already produced by gseapy ----
kegg_res = pd.read_csv(os.path.join(OUT, "m2_gsea_kegg.csv"))
go_res = pd.read_csv(os.path.join(OUT, "m2_gsea_gobp.csv"))

# ---- self-contained matched-size gene-label permutation ----
def member_idx(gs_genes):
    return [gidx[g] for g in gs_genes if g in gidx]

null_cache = {}
def null_for_size(s):
    if s in null_cache:
        return null_cache[s]
    # 10000 random sets of size s, mean t^2
    draws = np.empty(N_PERM)
    for k in range(N_PERM):
        pick = rng.choice(N, size=s, replace=False)
        draws[k] = t2[pick].mean()
    null_cache[s] = draws
    return draws

def self_contained(lib, res_df, top_n=None, label=""):
    rows = []
    terms = res_df["Term"].tolist()
    if top_n:
        terms = res_df.assign(a=res_df.NES.abs()).sort_values("a", ascending=False)["Term"].head(top_n).tolist()
    for term in terms:
        mem = member_idx(lib.get(term, []))
        if len(mem) < 10:
            continue
        obs = t2[mem].mean()
        null = null_for_size(len(mem))
        p = (1 + (null >= obs).sum()) / (N_PERM + 1)
        rows.append(dict(Library=label, Term=term, Size=len(mem),
                         Obs_mean_t2=obs, SC_p=p,
                         NES=float(res_df.loc[res_df.Term == term, "NES"].iloc[0]),
                         FDR=float(res_df.loc[res_df.Term == term, "FDR q-val"].iloc[0])))
    return pd.DataFrame(rows)

sc_kegg = self_contained(kegg, kegg_res, label="KEGG")
sc_go = self_contained(gobp, go_res, top_n=200, label="GO-BP")
sc_all = pd.concat([sc_kegg, sc_go], ignore_index=True)
sc_all["SC_FDR"] = scipy_fdr = None
# BH FDR over self-contained p
from statsmodels.stats.multitest import multipletests
sc_all["SC_FDR"] = multipletests(sc_all["SC_p"], method="fdr_bh")[1]
sc_all = sc_all.sort_values("SC_p")
sc_all.to_csv(os.path.join(OUT, "m2_selfcontained.csv"), index=False)
print("self-contained rows:", len(sc_all), " SC_p<0.05:", (sc_all.SC_p < 0.05).sum(),
      " SC_FDR<0.05:", (sc_all.SC_FDR < 0.05).sum())
print(sc_all.head(15).to_string(index=False))

# ---- focus programs self-contained check ----
focus = ["Systemic lupus erythematosus", "Proteasome", "Lysosome", "Phagosome",
         "Antigen processing and presentation", "Neutrophil extracellular trap formation"]
print("\n=== FOCUS PROGRAMS (KEGG) self-contained ===")
print(sc_all[sc_all.Term.isin(focus)].sort_values("NES", key=lambda s: s.abs(), ascending=False)
      [["Term", "Size", "NES", "FDR", "Obs_mean_t2", "SC_p", "SC_FDR"]].to_string(index=False))

# ---- leading-edge Jaccard overlap (top25 KEGG |NES| + focus) ----
def lead_set(row):
    s = str(row.get("Lead_genes", ""))
    return set(x.strip() for x in s.split(";") if x.strip())

top25 = kegg_res.assign(a=kegg_res.NES.abs()).sort_values("a", ascending=False).head(25)["Term"].tolist()
focus_in = [f for f in focus if f in set(kegg_res.Term)]
sel_terms = list(dict.fromkeys(top25 + focus_in))
le = {t: lead_set(kegg_res[kegg_res.Term == t].iloc[0]) for t in sel_terms}
n = len(sel_terms)
jac = pd.DataFrame(np.zeros((n, n)), index=sel_terms, columns=sel_terms)
for i, a in enumerate(sel_terms):
    for j, b in enumerate(sel_terms):
        ua, ub = le[a], le[b]
        jac.iloc[i, j] = len(ua & ub) / len(ua | ub) if (ua | ub) else 0.0
jac.to_csv(os.path.join(OUT, "m2_leadingedge_jaccard_top25_plus_focus_28sets.csv"))

# ---- heatmap: white bg, navy/gray-blue, no gradient texture ----
plt.rcParams.update({"font.family": "DejaVu Sans", "axes.edgecolor": "#33475b"})
fig, ax = plt.subplots(figsize=(11, 9))
sns.heatmap(jac, cmap=sns.color_palette(["#ffffff", "#8fa3b8", "#33475b"], as_cmap=True),
            vmin=0, vmax=1, square=True, linewidths=0.4, linecolor="#d9e0e7",
            cbar_kws={"label": "Jaccard"}, ax=ax)
ax.set_title("Leading-edge gene overlap (Jaccard), top-25 KEGG |NES| + focus programs", fontsize=11)
plt.xticks(rotation=45, ha="right", fontsize=7)
plt.yticks(fontsize=7)
plt.tight_layout()
plt.savefig(os.path.join(FIG, "m2_leadingedge_jaccard.png"), dpi=200, facecolor="white")
print("\nsaved m2_leadingedge_jaccard.png; focus overlap matrix:")
print(jac.loc[focus_in, focus_in].round(3).to_string())
