"""Table 1 of the paper: LaTeX and PDF from the csv files in results/.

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
    write_table(OUT, "Table 1", name, text)


S = pd.read_csv(os.path.join(RES, "t1_summary.csv"))
DASH = "---"
SCEN = {"S0": "S0 (null)", "S1": "S1", "S2": r"S2 ($\rho=0.8$)", "S3": "S3 (dense)",
        "S4": "S4 (step)", "S5": "S5 (zero proj.)", "S6": "S6 (prognostic)"}


def row(scen, n, p=200, cens="low"):
    r = S[(S.scen == scen) & (S.n == n) & (S.p == p) & (S.cens == cens)]
    return None if r.empty else r.iloc[0]


def f(x):
    return DASH if x is None or (isinstance(x, float) and math.isnan(x)) else f"{x:.3f}"


cols = [(200, "low"), (200, "high"), (1000, "low")]
lines = [r"\begin{table}[t]", r"\centering",
         r"\caption{}",
         r"\label{tab:t1global}", r"\small", r"\begin{tabular}{lr cc cc cc}", r"\toprule",
         r"& & \multicolumn{4}{c}{$p=200$} & \multicolumn{2}{c}{$p=1000$}\\ \cmidrule(lr){3-6}\cmidrule(lr){7-8}",
         r"& & \multicolumn{2}{c}{lighter censoring} & \multicolumn{2}{c}{heavier censoring} & \multicolumn{2}{c}{lighter censoring}\\ \cmidrule(lr){3-4}\cmidrule(lr){5-6}\cmidrule(lr){7-8}",
         r"Scenario & $n$ & DC-max & DC-sum & DC-max & DC-sum & DC-max & DC-sum\\", r"\midrule"]
for i, sc in enumerate(["S0", "S1", "S2", "S3", "S4", "S5", "S6"]):
    if i:
        lines.append(r"\addlinespace")
    for n in (400, 800):
        cells = []
        for p, c in cols:
            r = row(sc, n, p, c)
            cells += [DASH, DASH] if r is None else [f(r.rej_max), f(r.rej_sum)]
        lines.append(" & ".join([SCEN[sc] if n == 400 else "", str(n)] + cells) + r"\\")
lines += [r"\bottomrule", r"\end{tabular}", r"\end{table}", ""]
write("tab_t1_global.tex", "\n".join(lines))
