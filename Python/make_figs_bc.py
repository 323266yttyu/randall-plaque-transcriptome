#!/usr/bin/env python3
# v1.1 supplementary figures: Fig 2B (competitive NES vs self-contained SC_p),
# Fig 4C (neighbourhood enrichment z by slide). White bg, navy/slate-blue vector style.
import pandas as pd
import matplotlib.pyplot as plt
import numpy as np

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "axes.edgecolor": "#33475b",
    "axes.labelcolor": "#33475b",
    "xtick.color": "#33475b",
    "ytick.color": "#33475b",
    "axes.linewidth": 0.8,
})
NAVY = "#33475b"
SLATE = "#8fa3b8"
LIGHT = "#c9d3dd"

# ---- six focus programmes (verified against m2_selfcontained.csv) ----
focus = [
    ("Lysosome", 125, 2.895, 0.000, 0.171),
    ("Proteasome", 45, 2.827, 0.000, 0.216),
    ("Phagosome", 146, 2.647, 0.000, 0.426),
    ("Antigen presentation", 71, 1.994, 0.0037, 0.831),
    ("NETs formation", 106, 1.494, 0.0446, 0.604),
    ("SLE", 51, 1.232, 0.163, 0.480),
]
labels = [f[0] for f in focus]
nes = [f[2] for f in focus]
scp = [f[4] for f in focus]
y = np.arange(len(labels))[::-1]

# Fig 2B: 1x2
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.6))
ax1.barh(y, nes, color=NAVY, edgecolor="none", height=0.62)
ax1.set_yticks(y); ax1.set_yticklabels(labels)
ax1.set_xlabel("Competitive NES")
ax1.set_xlim(0, 3.2)
ax1.set_title("Competitive GSEA (1,000 permutations)", fontsize=10)
for yi, v in zip(y, nes):
    ax1.text(v + 0.05, yi, f"{v:.2f}", va="center", fontsize=8, color=NAVY)

ax2.barh(y, scp, color=SLATE, edgecolor="none", height=0.62)
ax2.axvline(0.05, color="#b0413e", linestyle="--", linewidth=1.0)
ax2.set_yticks(y); ax2.set_yticklabels(labels)
ax2.set_xlabel("Self-contained P value (10,000 permutations)")
ax2.set_xlim(0, 1.0)
ax2.set_title("Self-contained test", fontsize=10)
ax2.text(0.055, len(labels) - 0.4, "P=0.05", color="#b0413e", fontsize=8, va="top")
for yi, v in zip(y, scp):
    ax2.text(v + 0.02, yi, f"{v:.3f}", va="center", fontsize=8, color=NAVY)

for ax in (ax1, ax2):
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
fig.tight_layout()
fig.savefig("fig/fig2B_selfcontained.png", dpi=300, bbox_inches="tight", facecolor="white")
plt.close(fig)

# Fig 4C: neighbourhood enrichment z by slide
m = pd.read_csv("out/m6_nhood_enrichment.csv")
def short(s):
    for tok in ["KRP429-478", "KRP449-440", "F39", "446", "462", "475", "F59", "F63", "KRP428_slide2"]:
        if tok in s:
            return tok
    return s[:18]
m["lab"] = m["slide"].map(short)
m = m.sort_values("z_myeloid_principal", ascending=True).reset_index(drop=True)
yy = np.arange(len(m))
sig = m["z_myeloid_principal"] < -1.96
cols = [NAVY if s else LIGHT for s in sig]

fig, ax = plt.subplots(figsize=(8, 4.8))
ax.barh(yy, m["z_myeloid_principal"], color=cols, edgecolor="none", height=0.62)
ax.axvline(0, color=NAVY, linewidth=0.9)
ax.axvline(-1.96, color="#b0413e", linestyle="--", linewidth=1.0)
ax.set_yticks(yy); ax.set_yticklabels(m["lab"])
ax.set_xlabel("Neighbourhood enrichment z (High myeloid vs High principal)")
ax.set_xlim(-14, 1)
ax.text(-1.96, len(m) - 0.3, "  z=-1.96", color="#b0413e", fontsize=8, va="top")
for yi, v, n in zip(yy, m["z_myeloid_principal"], m["n"]):
    if v < -8:
        ax.text(-0.25, yi, f"{v:.2f} (n={n})", va="center", ha="right", fontsize=8, color="white")
    else:
        ax.text(v - 0.25, yi, f"{v:.2f} (n={n})", va="center", ha="right", fontsize=8, color=NAVY)
ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
fig.tight_layout()
fig.savefig("fig/fig4C_nhood_z.png", dpi=300, bbox_inches="tight", facecolor="white")
plt.close(fig)
print("saved fig2B_selfcontained.png, fig4C_nhood_z.png")
