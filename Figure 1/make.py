"""Figure 1 of the paper (limitations of marginal and post-selection checks): panel (a) from the formula of Section 3, panel (b) from results/t1_fig1_proj.csv.

Usage:  python3 make.py               results/      ->  output/        (the figure of the paper)
        python3 make.py results_new   results_new/  ->  output_new/    (after run.R)
The figures of the paper use the font Inter; without it, DejaVu Sans is used.
"""
import os
import sys
import csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.font_manager as fm

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "code", "python"))
from tabletools import folders
RES, OUT = folders(HERE)
FONT = "Inter" if "Inter" in {f.name for f in fm.fontManager.ttflist} else "DejaVu Sans"
plt.rcParams.update({"font.family": FONT, "font.size": 8, "axes.titlesize": 8.5, "axes.labelsize": 8, "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": .7,
                     "xtick.major.width": .7, "ytick.major.width": .7, "xtick.labelsize": 7.5, "ytick.labelsize": 7.5, "pdf.fonttype": 3, "mathtext.fontset": "dejavusans"})
BLUE, RED, GREEN = "#1f5f99", "#c2532d", "#2f8f5b"
fig, (a, b) = plt.subplots(1, 2, figsize=(6.5, 2.5)); fig.subplots_adjust(left=.075, right=.985, top=.9, bottom=.175, wspace=.27)

## (a) marginal log hazard ratio beta_j + log[{1 + phi Lambda0(t)} / {1 + phi Lambda0(t) exp(beta_j)}], phi = var(omega) = 1 / r, Lambda0(t) = t^1.5
t = np.linspace(0, 3, 301); L = t ** 1.5; bj = .6
for v, col, ls in ((.25, BLUE, "-"), (.5, RED, (0, (5, 1.6))), (1, GREEN, (0, (1.6, 1.4)))):
    r = 1 / v; a.plot(t, bj + np.log((r + L) / (r + L * np.exp(bj))), color=col, lw=1.5, ls=ls, label=rf"$\mathrm{{var}}(\omega)={v:g}$")
a.axhline(bj, color="#666666", lw=.8, ls=(0, (4, 3))); a.text(3, bj + .013, "joint log hazard ratio", ha="right", va="bottom", fontsize=7.2, color="#444444")
a.set_xlim(-.1, 3.1); a.set_ylim(0, .68); a.set_xlabel(r"time $t$"); a.set_ylabel("marginal log hazard ratio"); a.set_title("(a) Marginal effect under joint PH", loc="left")
a.legend(frameon=False, loc="lower left", fontsize=7.5, handlelength=2.4, labelspacing=.3, borderaxespad=.2)

## (b) PH projection of a crossing effect, average over covariates 10 and 15
P = list(csv.DictReader(open(f"{RES}/t1_fig1_proj.csv"))); k = np.array([float(r["kappa"]) for r in P]); m = np.array([(float(r["b10"]) + float(r["b15"])) / 2 for r in P])
b.axhline(0, color="#666666", lw=.8, ls=(0, (4, 3))); b.plot(k, m, color=BLUE, lw=1.5, marker="o", ms=3.6)
for s, x in (("S5", .57), ("S1", 1.0)):
    b.annotate(s, (x, m[list(k).index(x)]), xytext=(20, 9), textcoords="offset points", ha="left", va="center", fontsize=7.5, arrowprops=dict(arrowstyle="->", color="black", lw=.7, shrinkA=1, shrinkB=2.5))
b.set_xlim(.4, 2.6); b.set_ylim(-.56, .13); b.set_yticks([0, -.1, -.2, -.3, -.4, -.5]); b.set_xlabel(r"crossing time / $t_c$"); b.set_ylabel(r"PH projection $\beta_j^*$"); b.set_title(r"(b) Crossing effect, $\beta_j=0$, $\gamma_j=0.5$", loc="left")
fig.savefig(os.path.join(OUT, "Figure_1.pdf"))
print("written:", os.path.relpath(os.path.join(OUT, "Figure_1.pdf")))
