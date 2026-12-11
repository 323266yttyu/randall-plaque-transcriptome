#!/usr/bin/env python3
"""Fig. S2: leading-edge Jaccard heatmap for the six focus programmes.

Input : results/m2_leadingedge_jaccard_focus6.csv  (6 x 6, computed from the
        manuscript definition: within-set genes ranked by bulk t, top-12 leading edge)
Output: figures/FigS2_leadingedge_jaccard.png / .pdf

Note: the diagonal is set to 1.0 in the CSV and masked to white here.
Highest off-diagonal value is APC-SLE = 0.091 (shared HLA-DRA, HLA-DRB5);
Phagosome-APC is also 0.091; Lys-APC, Prot-APC and Phago-NET are 0.043 each.
"""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE = os.environ.get("RANDALL_BASE", ".")
CSV = os.path.join(BASE, "results/m2_leadingedge_jaccard_focus6.csv")
OUT = os.path.join(BASE, "figures/FigS2_leadingedge_jaccard.png")

df = pd.read_csv(CSV, index_col=0)
m = df.values.astype(float)
labels = [c.replace("Systemic lupus erythematosus", "SLE")
           .replace("Antigen processing and presentation", "Antigen processing")
           .replace("Neutrophil extracellular trap formation", "NET formation")
          for c in df.columns]

fig, ax = plt.subplots(figsize=(7.4, 6.2), dpi=300)
masked = np.ma.masked_where(np.eye(len(m), dtype=bool), m)
im = ax.imshow(masked, cmap="Blues", vmin=0, vmax=0.10)
for i in range(len(m)):
    for j in range(len(m)):
        if i == j:
            ax.text(j, i, "-", ha="center", va="center", color="0.55", fontsize=10)
        else:
            v = m[i, j]
            ax.text(j, i, f"{v:.3f}", ha="center", va="center", fontsize=9,
                    color="white" if v > 0.055 else "0.15")
ax.set_xticks(range(len(labels))); ax.set_xticklabels(labels, rotation=40, ha="right", fontsize=9)
ax.set_yticks(range(len(labels))); ax.set_yticklabels(labels, fontsize=9)
ax.set_xticks(np.arange(-.5, len(m), 1), minor=True)
ax.set_yticks(np.arange(-.5, len(m), 1), minor=True)
ax.grid(which="minor", color="white", linewidth=1.2)
ax.tick_params(which="minor", length=0)
cb = fig.colorbar(im, ax=ax, shrink=0.82, pad=0.02)
cb.set_label("Jaccard index (top-12 leading edge)", fontsize=9)
cb.ax.tick_params(labelsize=8)
ax.set_title("Leading-edge overlap among the six focus programmes", fontsize=10, pad=10)
fig.tight_layout()
os.makedirs(os.path.dirname(OUT), exist_ok=True)
fig.savefig(OUT, bbox_inches="tight")
fig.savefig(OUT.replace(".png", ".pdf"), bbox_inches="tight")
print("wrote", OUT, "| max off-diagonal =", round(float(np.max(masked)), 3))
