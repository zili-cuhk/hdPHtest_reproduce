"""Table S9 of the paper: LaTeX and PDF from the csv files in results/.

Usage:  python3 make.py               results/      ->  output/        (the table of the paper)
        python3 make.py results_new   results_new/  ->  output_new/    (after run.R)
"""
import os
import sys
import math
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "code", "python"))
from tabletools import folders, write_table
RES, OUT = folders(HERE)



def write(name, text):
    write_table(OUT, "Table S9", name, text)


DASH = "---"
NULL = {"S0", "S6"}


def f(x):
    return DASH if x is None or (isinstance(x, float) and math.isnan(x)) else f"{x:.3f}"


SC = ["S0", "S1", "S2", "S3", "S4", "S5", "S6"]
G = pd.read_csv(os.path.join(RES, "t1_id_grid.csv"))
EST = [("refit", r"$\lambda$, refit"), ("lasso1", r"$\lambda$"), ("lasso07", r"$0.7\lambda$"), ("lasso05", r"$0.5\lambda$"), ("cv", "CV")]
body = []
for i, (e, lab) in enumerate(EST):
    if i:
        body.append(r"\addlinespace")
    for k, fac in enumerate((0.5, 1, 2, 3, 4)):
        cells = []
        for sc in SC:
            q = G[(G.scen == sc) & (G.estimate == e) & (G.factor == fac)].iloc[0]
            cells += [f(q.FDR)] + ([] if sc in NULL else [f(q.power)])
        cells = [f"{fac:g}"] + cells
        body.append(" & ".join([lab if k == 0 else ""] + [r"\textbf{" + x + "}" if (e, fac) == ("lasso07", 3) else x for x in cells]) + r"\\")
heads = "".join(r" & \multicolumn{%d}{c}{%s}" % (1 if sc in NULL else 2, sc) for sc in SC)
cm, c = "", 3
for sc in SC:
    w = 1 if sc in NULL else 2
    cm += r"\cmidrule(lr){%d-%d}" % (c, c + w - 1); c += w
lines = [r"\begin{table}[tbp]", r"\centering",
         r"\caption{}",
         r"\label{tab:t1idgrid}", r"\footnotesize", r"\setlength{\tabcolsep}{3pt}", r"\begin{tabular}{lc c cc cc cc cc cc c}", r"\toprule",
         r"&" + heads + r"\\ " + cm, r"Lasso & $\check\lambda'/\lambda$ & " + " & ".join("FDR" if sc in NULL else "FDR & Power" for sc in SC) + r"\\", r"\midrule"] + body + [r"\bottomrule", r"\end{tabular}", r"\end{table}", ""]
write("tab_t1_idgrid.tex", "\n".join(lines))
