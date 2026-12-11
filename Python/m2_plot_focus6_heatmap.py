#!/usr/bin/env python3
"""Fig. S2: leading-edge Jaccard heatmap for the six focus programmes.

Input : results/m2_leadingedge_jaccard_focus6.csv  (6 x 6, computed from the
        manuscript definition: within-set genes ranked by bulk t, top-12 leading edge)
Output: figures/FigS2_leadingedge_jaccard.png / .pdf

Note: the diagonal is set to 1.0 and masked to white, as in earlier versions.
"""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

CSV = "results/m2_leadingedge_jaccard_focus6.csv"
OUT = "figures/FigS2_leadingedge_jaccard.png"

df = pd.read_csv(CSV, index_col=0)
m = df.values.astype(float)
labels = [c.replace("Systemic lupus erythematosus", "SLE")
           .replace("Antigen processing and presentation", "Antigen processing")
           .replace("Neutrophil extracellular trap formation", "NET formation")
          for c in df.columns]

fig, ax = plt.subplots(figsize=(7.4, 6.2), dpi=300)
masked = np.ma.masked_where(np.eye(len(m), dtype=bool), m)
# union size: 22 when two genes are shared, 23 when one is shared (12 + 12 - k)
# Jaccard = k / (2*12 - k): recover the integer pair from the coefficient.
uni = np.zeros_like(m, dtype=int)
sh = np.zeros_like(m, dtype=int)
for i in range(len(m)):
    for j in range(len(m)):
        v = m[i, j]
        if i != j and v > 0:
            best = min(range(1, 13), key=lambda k: abs(v - k / (24 - k)))
            sh[i, j] = best
            uni[i, j] = 24 - best
im = ax.imshow(masked, cmap="Blues", vmin=0, vmax=0.10)
for i in range(len(m)):
    for j in range(len(m)):
        if i == j:
            ax.text(j, i, "—", ha="center", va="center", color="0.55", fontsize=10)
        else:
            v = m[i, j]
            if v <= 0:
                ax.text(j, i, "0", ha="center", va="center", fontsize=9, color="0.55")
            else:
                ax.text(j, i, f"{v:.3f}\n({sh[i, j]}/{uni[i, j]})", ha="center", va="center",
                        fontsize=8, linespacing=1.25,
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
print("wrote", OUT)
print("max off-diagonal =", np.max(masked))