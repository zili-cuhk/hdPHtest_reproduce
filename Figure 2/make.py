"""Figure 2 of the paper (myelodysplastic syndromes).

Usage:  python3 make.py               results/      ->  output/        (the figure of the paper)
        python3 make.py results_new   results_new/  ->  output_new/    (after run.R)
The figures of the paper use the font Inter; without it, DejaVu Sans is used.
"""
import os
import sys
import csv
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.font_manager as fm

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "code", "python"))
from tabletools import folders
RES, OUT = folders(HERE)
FONT = "Inter" if "Inter" in {f.name for f in fm.fontManager.ttflist} else "DejaVu Sans"
plt.rcParams.update({"font.family": FONT, "font.size": 7.5, "axes.titlesize": 8, "axes.labelsize": 7.5, "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": .7,
                     "xtick.major.width": .7, "ytick.major.width": .7, "xtick.labelsize": 7, "ytick.labelsize": 7, "pdf.fonttype": 3, "mathtext.fontset": "custom", "mathtext.rm": FONT, "mathtext.it": FONT + ":italic", "mathtext.cal": FONT, "mathtext.bf": FONT + ":bold", "mathtext.sf": FONT, "mathtext.tt": FONT})
BLUE, RED, GREY = "#1f5f99", "#c2532d", "#9a9a9a"
T = list(csv.DictReader(open(f"{RES}/t1_data_mds.csv"))); P = list(csv.DictReader(open(f"{RES}/t1_data_mds_period.csv")))
yes = lambda r, k: r[k] == "TRUE"
name = {"logPlatelets": "platelets (log)", "BM_blasts": "marrow blasts", "complex": "complex karyotype", "Hb": "haemoglobin", "Age": "age", "TP53_multi": r"$\it{TP53}$ multi-hit", "RUNX1:U2AF1": r"$\it{RUNX1}$ : $\it{U2AF1}$", "SF3B1": r"$\it{SF3B1}$"}
fig = plt.figure(figsize=(6.5, 3.3)); gs = fig.add_gridspec(2, 3, width_ratios=[2.15, 1, 1], wspace=.36, hspace=.58, left=.066, right=.985, top=.93, bottom=.12)
ax = fig.add_subplot(gs[:, 0]); ax.axhline(0, color="#cccccc", lw=.6, zorder=0); ax.axvline(0, color="#cccccc", lw=.6, zorder=0)
for flag, col, lab, m in ((lambda r: not yes(r, "marg") and not yes(r, "liu"), GREY, "neither", "o"), (lambda r: yes(r, "marg") and not yes(r, "liu"), RED, "marginal test only", "o"), (lambda r: yes(r, "liu"), BLUE, "joint and marginal test", "D")):
    q = [r for r in T if flag(r)]; ax.scatter([float(r["marg_z"]) for r in q], [float(r["z_id"]) for r in q], s=17 if m == "o" else 24, marker=m, color=col, alpha=.85, lw=.4, edgecolor="white", label=f"{lab} ({len(q)})", zorder=3)
assert all(yes(r, "marg") for r in T if yes(r, "liu"))
off = {"Age": (-6, 1, "right"), "RUNX1:U2AF1": (-6, -1, "right"), "logPlatelets": (9, -10, "right"), "BM_blasts": (-5, 2, "right"), "complex": (-5, 0, "right"), "TP53_multi": (-5, -5, "right"), "SF3B1": (5, 1, "left")}
box = dict(facecolor="white", edgecolor="none", pad=.6)
for r in T:
    v = r["covariate"]; xy = (float(r["marg_z"]), float(r["z_id"]))
    if v in off: dx, dy, ha = off[v]; ax.annotate(name[v], xy, xytext=(dx, dy), textcoords="offset points", ha=ha, va="center", fontsize=6.8, bbox=box if v == "complex" else None, zorder=2)
    if v == "Hb": ax.annotate(name[v], xy, xytext=(3.6, -.95), textcoords="data", ha="left", va="center", fontsize=6.8, arrowprops=dict(arrowstyle="-", color="#777777", lw=.5, shrinkA=1, shrinkB=2.5), zorder=2)
ax.set_xlabel("marginal model: signed root of the GT statistic"); ax.set_ylabel(r"joint model: $\tilde{z}_j$ (Step 4b)", labelpad=.5); ax.set_title("(a) Test statistics of the 114 covariates", loc="left"); ax.set_ylim(-3.4, 4.9); ax.set_xlim(-10.9, 8.8); ax.set_xticks([-8, -4, 0, 4, 8])
ax.legend(frameon=False, loc="lower left", bbox_to_anchor=(-.01, .645), fontsize=6.8, handletextpad=.2, borderaxespad=.2, labelspacing=.35)
lab = ["<½", "½–1½", "1½–3", ">3"]
for k, (v, t) in enumerate((("BM_blasts", "(b) Marrow blasts"), ("complex", "(c) Complex karyotype"), ("Age", "(d) Age"), ("logPlatelets", "(e) Platelets (log)"))):
    a = fig.add_subplot(gs[k // 2, 1 + k % 2]); a.axhline(0, color="#888888", lw=.6, ls=(0, (4, 3)))
    for mod, col, dx, mk in (("marginal", RED, -.09, "o"), ("joint", BLUE, .09, "D")):
        q = [r for r in P if r["covariate"] == v and r["model"] == mod]; x = [i + dx for i in range(4)]; y = [float(r["est"]) for r in q]; e = [1.96 * float(r["se"]) for r in q]
        a.errorbar(x, y, yerr=e, color=col, lw=1.1, elinewidth=.8, marker=mk, ms=3, capsize=0, label=mod)
    a.set_xticks(range(4)); a.set_xticklabels(lab, fontsize=6.6); a.set_xlim(-.4, 3.4); a.set_title(t, loc="left")
    if k % 2 == 0: a.set_ylabel("log hazard ratio per SD", fontsize=6.8)
    if k > 1: a.set_xlabel("years since sampling", fontsize=6.8)
    if k == 2: a.legend(frameon=False, fontsize=6.6, loc="upper left", handlelength=1.4, borderaxespad=.1, labelspacing=.25)
    if v in ("BM_blasts", "complex"): a.set_ylim(-.2, .66)
fig.savefig(os.path.join(OUT, "Figure_2.pdf"))
print("written:", os.path.relpath(os.path.join(OUT, "Figure_2.pdf")))
