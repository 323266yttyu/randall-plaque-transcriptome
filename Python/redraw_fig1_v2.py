# -*- coding: utf-8 -*-
"""Fig1A_PCA v2: authoritative design.csv + qn matrix PCA (locked values),
with minimal visual anti-overplotting separation applied ONLY to point pairs
closer than SEP (true PCA scores retained in the matrix / log).

Locked: PC1=30.963% -> 31.0%, PC2=10.331% -> 10.3%; N=26/P=26/52;
Normal #2C6FBB, Plaque #C0392B; 95% covariance ellipse chi2(2,0.95);
publication style, legend outside right, 300 dpi.

Input matrices (design.csv = 52 rows, Normal 26 / Plaque 26;
expr_qn.csv = 22,644 genes x 52 samples) are NOT redistributed in this repo;
download them from GEO GSE73680 and reproduce the qn matrix per docs/reproduction.md.
Point the input dir via the MATRIX_DIR env var (or MATRIX_DIR in the script).
"""
import os, json
import numpy as np, pandas as pd
from scipy import stats, ndimage
from sklearn.decomposition import PCA
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse
from matplotlib.lines import Line2D
from PIL import Image

# ROOT: repo / working root; override with env FIG1_ROOT.
ROOT = os.environ.get("FIG1_ROOT", os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
# MATRIX_DIR: folder holding design.csv and expr_qn.csv; override with env MATRIX_DIR.
M = os.environ.get("MATRIX_DIR", ROOT + "/data/matrices")
OUT = os.environ.get("FIG1_OUT", ROOT + "/figures/Fig1A_PCA.png")

des = pd.read_csv(M + "/design.csv").set_index("sample")
qn = pd.read_csv(M + "/expr_qn.csv", index_col=0).reindex(columns=des.index)

X = qn.T.values
Xc = X - X.mean(0)
p = PCA(n_components=5).fit(Xc)
scores = p.transform(Xc)
ev = p.explained_variance_ratio_ * 100
pc1, pc2 = ev[0], ev[1]
print("PCA qn: PC1=%.3f%% PC2=%.3f%%" % (pc1, pc2))

group = des["group"].map({"N": "Normal", "P": "Plaque"})
n_n = int((group == "Normal").sum()); n_p = int((group == "Plaque").sum())
assert n_n == 26 and n_p == 26 and len(des) == 52
xs, ys = scores[:, 0].copy(), scores[:, 1].copy()

# ---- minimal anti-overplotting separation (visual only): gradient descent ----
SEP = 9.0          # target center gap (data units)
n = len(des)
pos = np.column_stack([xs, ys]).copy()
for it in range(4000):
    grad = np.zeros_like(pos)
    worst = 0.0
    for i in range(n):
        for j in range(i + 1, n):
            dvec = pos[j] - pos[i]
            d = np.hypot(dvec[0], dvec[1])
            if d < SEP and d > 1e-6:
                u = dvec / d
                f = (SEP - d) * u          # repulsive force magnitude
                grad[i] -= f
                grad[j] += f
                worst = max(worst, SEP - d)
    pos += 0.3 * grad
    if worst < 0.02:
        break
print("separation iters=%d worst=%.3f" % (it, worst))
xs, ys = pos[:, 0], pos[:, 1]
disp = pos - scores[:, :2]

# report displaced points
log = []
for k in range(n):
    dd = float(np.hypot(disp[k, 0], disp[k, 1]))
    if dd > 0.05:
        log.append({"sample": des.index[k], "group": group.iloc[k],
                    "orig": [round(float(scores[k, 0]), 2), round(float(scores[k, 1]), 2)],
                    "disp": [round(float(disp[k, 0]), 2), round(float(disp[k, 1]), 2)],
                    "disp_mag": round(dd, 2)})
print("displaced points:", len(log))
for r in log:
    print("  %s %s orig=%s disp=%s mag=%.2f" % (r["sample"][:10], r["group"], r["orig"], r["disp"], r["disp_mag"]))

# verify min pairwise gap after separation
dmin = 1e9
for i in range(n):
    for j in range(i + 1, n):
        d = np.hypot(xs[i] - xs[j], ys[i] - ys[j])
        dmin = min(dmin, d)
print("min pairwise gap after separation: %.2f" % dmin)
assert dmin >= 5.0, dmin

BLUE = "#2C6FBB"; RED = "#C0392B"

def conf_ellipse(ax, x, y, color):
    cov = np.cov(np.vstack([x, y]))
    vals, vecs = np.linalg.eigh(cov)
    order = vals.argsort()[::-1]
    vals, vecs = vals[order], vecs[:, order]
    k = np.sqrt(stats.chi2.ppf(0.95, 2))
    w, h = 2 * np.sqrt(vals) * k
    angle = np.degrees(np.arctan2(vecs[1, 0], vecs[0, 0]))
    ax.add_patch(Ellipse(xy=(x.mean(), y.mean()), width=w, height=h, angle=angle,
                         edgecolor=color, facecolor="none", linewidth=2.2, zorder=2))

fig, ax = plt.subplots(figsize=(11.0, 7.0), dpi=300)
fig.subplots_adjust(left=0.10, right=0.76, top=0.88, bottom=0.13)
for name, color in [("Normal", BLUE), ("Plaque", RED)]:
    m = group == name
    conf_ellipse(ax, xs[m], ys[m], color)
    ax.scatter(xs[m], ys[m], s=65, color=color, edgecolors="white",
               linewidths=1.5, alpha=1.0, zorder=3, label=name)

ax.axhline(0, color="#cccccc", linewidth=0.8, zorder=1)
ax.axvline(0, color="#cccccc", linewidth=0.8, zorder=1)
ax.grid(True, color="#ebebeb", linewidth=1.0)
ax.set_axisbelow(True)
for sp in ax.spines.values():
    sp.set_color("#333333"); sp.set_linewidth(1.1)
ax.set_xlabel("PC1 (%.1f%%)" % pc1, fontsize=18, labelpad=10)
ax.set_ylabel("PC2 (%.1f%%)" % pc2, fontsize=18, labelpad=10)
ax.set_title("Randall's plaque vs paired normal papilla", fontsize=19, pad=14, loc="center")
ax.tick_params(axis="both", labelsize=15, colors="#444444")
handles = [
    Line2D([0], [0], color=BLUE, marker="o", markersize=12, linewidth=2, label="Normal"),
    Line2D([0], [0], color=RED, marker="o", markersize=12, linewidth=2, label="Plaque"),
]
ax.legend(handles=handles, title="Tissue", loc="center left", bbox_to_anchor=(1.05, 0.5),
          frameon=False, fontsize=16, title_fontsize=18)
fig.canvas.draw()
rend = fig.canvas.get_renderer()
inv = ax.transData
pts_px = inv.transform(np.column_stack([xs, ys]))
r_px = np.sqrt(65) / 2 / 72 * 300          # marker radius px
need = 2 * r_px + 10                      # +white gap
bad = []
for i in range(n):
    for j in range(i + 1, n):
        d = np.hypot(pts_px[i, 0] - pts_px[j, 0], pts_px[i, 1] - pts_px[j, 1])
        if d < need:
            bad.append((i, j, round(float(d), 1), round(float(need), 1)))
print("OVERLAP pairs (px<%.1f): %d" % (need, len(bad)))
for b_ in bad:
    i, j = b_[0], b_[1]
    print("  %s[%s] <-> %s[%s] dpx=%s" % (des.index[i][:10], group.iloc[i],
          des.index[j][:10], group.iloc[j], b_[2]))
assert not bad, "still overlapping"

fig.savefig(OUT, dpi=300, facecolor="white")
plt.close(fig)
print("saved", OUT)

# ---- self-check: color-mask distance-transform local maxima per color ----
from scipy import ndimage as ndi
def count_dots(path, target, tol=55, min_peak=9, min_dist=14):
    img = np.asarray(Image.open(path).convert("RGB")).astype(int)
    d = np.sqrt(((img - target) ** 2).sum(axis=2))
    mask = d < tol
    dist = ndi.distance_transform_edt(mask)
    mx = ndi.maximum_filter(dist, size=min_dist)
    peaks = (dist == mx) & (dist >= min_peak)
    lab, n = ndi.label(peaks)
    sizes = ndi.sum(dist, lab, range(1, n + 1))
    return n, sorted([int(s) for s in sizes], reverse=True)

b, bs = count_dots(OUT, np.array([44, 111, 187]))
r, rs = count_dots(OUT, np.array([192, 57, 43]))
print("SELF blue dots=%d  red dots=%d" % (b, r))
print("blue peak radii", bs)
print("red  peak radii", rs)

with open(os.path.join(ROOT, "fig1_jitter_log.json"), "w") as f:
    json.dump({"pc1": pc1, "pc2": pc2, "min_gap": dmin, "displaced": log}, f, ensure_ascii=False, indent=2)
