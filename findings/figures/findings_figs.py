"""Figures of Sec. 5: rejection region of the IID permutation test and the
proportion rule of the overlapping template test."""
import math
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Patch
from scipy.stats import binom

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 7,
                     "axes.linewidth": 0.6, "xtick.major.width": 0.6,
                     "ytick.major.width": 0.6, "hatch.linewidth": 0.5,
                     "lines.linewidth": 1.0, "pdf.fonttype": 42})

# ---------------------------------------------------------------- permutation
fig = plt.figure(figsize=(3.0, 2.6))
ax = fig.add_axes([0.04, 0.60, 0.92, 0.28])
lo = list(range(0, 8)); hi = list(range(9993, 10001))
cells = lo + [None] + hi
for x, r in enumerate(cells):
    if r is None:
        ax.text(x + 0.5, 0.5, "...", ha="center", va="center")
        continue
    both = r <= 4 or r >= 9996
    fig_only = r in (5, 9995)
    st = dict(facecolor="0.25") if both else (dict(facecolor="white", hatch="//////") if fig_only else dict(facecolor="white"))
    ax.add_patch(Rectangle((x, 0), 1, 1, edgecolor="k", linewidth=0.5, **st))
    ax.text(x + 0.5, -0.35, str(r), ha="center", va="top", fontsize=5.5, rotation=90 if r > 99 else 0)
ax.set_xlim(0, len(cells)); ax.set_ylim(-1.6, 1.05); ax.axis("off")
ax.text(4.0, 1.25, r"$C_{i,0}+C_{i,1}$", ha="center", fontsize=6.5)
ax.text(len(cells) - 4.0, 1.25, r"$C_{i,0}$", ha="center", fontsize=6.5)
ax.legend(handles=[Patch(facecolor="0.25", edgecolor="k", linewidth=0.5, label="Rejected by text and figure"),
                   Patch(facecolor="white", edgecolor="k", hatch="//////", linewidth=0.5, label="Rejected by figure only")],
          loc="lower center", bbox_to_anchor=(0.5, 1.12), ncol=2, frameon=False, fontsize=6, handlelength=1.6)
fig.text(0.5, 0.575, "(a)", ha="center", va="top")

bx = fig.add_axes([0.16, 0.16, 0.80, 0.30])
k = list(range(1, 20))
for q, lab, mk, ls in ((12 / 10001, "Figure 4", "o", "-"), (10 / 10001, "Text", "s", "--")):
    bx.plot(k, [100 * (1 - (1 - q) ** n) for n in k], ls, marker=mk, markersize=2.6, color="k", label=lab)
bx.set_xlabel("Number of statistics", labelpad=1); bx.set_ylabel("Rejected runs (%)")
bx.set_xlim(0, 20); bx.set_xticks([1, 5, 10, 15, 19]); bx.legend(frameon=False, loc="upper left")
bx.grid(linewidth=0.3, color="0.8")
fig.text(0.5, 0.035, "(b)", ha="center", va="top")
fig.savefig("fig/perm_region.pdf"); plt.close(fig)

# ------------------------------------------------------ overlapping template
def fail(p, m):
    ph = 0.99
    lo = ph - 3 * math.sqrt(ph * (1 - ph) / m)
    kmin = math.ceil(lo * m - 1e-12)
    return 100 * binom.cdf(kmin - 1, m, 1 - p)

ms = list(range(50, 2001))
fig, ax = plt.subplots(figsize=(3.0, 1.9))
fig.subplots_adjust(left=0.15, right=0.95, top=0.84, bottom=0.21)
ax.plot(ms, [fail(0.01162, m) for m in ms], "-", color="k", label="STS 2.1.2 table")
ax.plot(ms, [fail(0.00997, m) for m in ms], "-", color="0.6", linewidth=1.4, label="Exact table")
for m in (100, 1000):
    for p, mk in ((0.01162, "o"), (0.00997, "s")):
        ax.plot([m], [fail(p, m)], mk, color="k", markersize=3, markerfacecolor="white", markeredgewidth=0.7)
ax.set_xlabel("Number of sequences $m$"); ax.set_ylabel("Proportion rule fails (%)")
ax.set_xlim(50, 2000); ax.set_ylim(0, 4); ax.legend(frameon=False, fontsize=6, ncol=2, loc="lower center", bbox_to_anchor=(0.5, 1.0))
ax.grid(linewidth=0.3, color="0.8")
fig.savefig("fig/template_proportion.pdf"); plt.close(fig)
print("ok", round(fail(0.01162, 1000), 2), round(fail(0.00997, 1000), 2), round(fail(0.01162, 100), 2), round(fail(0.00997, 100), 2))

# ------------------------------------------------------------- restart test
import json, os
R = [r for r in json.load(open(os.path.join(os.path.dirname(__file__), "..", "results", "restart_sweep.json"))) if r["c"] <= 0.11]
c = [r["c"] for r in R]
fig, ax = plt.subplots(figsize=(3.0, 2.05))
fig.subplots_adjust(left=0.14, right=0.97, top=0.80, bottom=0.2)
cc = [i / 1000 for i in range(0, 111)]
ax.plot(cc, [-math.log2(x + (1 - x) / 256) for x in cc], "-", color="0.6", linewidth=1.6, label="True min-entropy")
ax.plot(c, [r["H_iid"] for r in R], "-o", color="k", markersize=2.8, label="IID track, validated")
ax.plot(c, [r["H_c"] for r in R], "--s", color="k", markersize=2.6, markerfacecolor="white", label=r"Non-IID track, $H_c$")
ax.axhline(7.9 / 2, color="k", linestyle=":", linewidth=0.8)
ax.text(0.111, 7.9 / 2 + 0.12, r"$H_I/2$", ha="right", va="bottom", fontsize=6.5)
ax.set_xlabel("Probability $c$ that a sample survives a restart")
ax.set_ylabel("Entropy (bits per sample)")
ax.set_xlim(0, 0.111); ax.set_ylim(2.5, 8.4)
ax.legend(frameon=False, fontsize=6, ncol=2, loc="lower center", bbox_to_anchor=(0.5, 1.0))
ax.grid(linewidth=0.3, color="0.8")
fig.savefig("fig/restart_sweep.pdf"); plt.close(fig)
