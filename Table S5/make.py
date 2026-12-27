"""Table S5 of the paper: LaTeX and PDF from the csv files in results/.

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
    write_table(OUT, "Table S5", name, text)


S = pd.read_csv(os.path.join(RES, "t1_summary.csv"))
DASH = "---"
SCEN = {"S0": "S0 (null)", "S1": "S1", "S2": r"S2 ($\rho=0.8$)", "S3": "S3 (dense)",
        "S4": "S4 (step)", "S5": "S5 (zero proj.)", "S6": "S6 (prognostic)"}


def row(scen, n, p=200, cens="low"):
    r = S[(S.scen == scen) & (S.n == n) & (S.p == p) & (S.cens == cens)]
    return None if r.empty else r.iloc[0]


def f(x):
    return DASH if x is None or (isinstance(x, float) and math.isnan(x)) else f"{x:.3f}"


GROUPS = [(200, "low"), (200, "high"), (1000, "low")]


def wide_table(rows_spec, cols, caption, label):
    head = [r"\begin{table}[tbp]", r"\centering", r"\caption{" + caption + "}", r"\label{" + label + "}", r"\footnotesize",
            r"\setlength{\tabcolsep}{2.5pt}", r"\begin{tabular}{ll cccc cccc cccc}", r"\toprule",
            r"& & \multicolumn{4}{c}{$p=200$, lighter censoring} & \multicolumn{4}{c}{$p=200$, heavier censoring} & \multicolumn{4}{c}{$p=1000$}\\ \cmidrule(lr){3-6}\cmidrule(lr){7-10}\cmidrule(lr){11-14}",
            r"& & \multicolumn{2}{c}{$n=400$} & \multicolumn{2}{c}{$n=800$} & \multicolumn{2}{c}{$n=400$} & \multicolumn{2}{c}{$n=800$} & \multicolumn{2}{c}{$n=400$} & \multicolumn{2}{c}{$n=800$}\\ "
            + "".join(r"\cmidrule(lr){%d-%d}" % (3 + 2 * k, 4 + 2 * k) for k in range(6)),
            "Scenario & Method & " + " & ".join(cols * 6) + r"\\", r"\midrule"]
    tail = [r"\bottomrule", r"\end{tabular}", r"\end{table}", ""]
    return "\n".join(head + rows_spec + tail)


body = []
for i, sc in enumerate(["S0", "S1", "S2", "S3", "S4", "S5", "S6"]):
    if i:
        body.append(r"\addlinespace")
    for k, (lab, key) in enumerate([("DC-BH", "DC_BH"), ("DC-Liu", "DC_Liu"), ("DC-DS", "DC_DS")]):
        cells = []
        for p, c in GROUPS:
            for n in (400, 800):
                r = row(sc, n, p, c)
                cells += [DASH, DASH] if r is None else [f(r[key + "_FDR"]), f(r[key + "_Pany"])]
        body.append(" & ".join([SCEN[sc] if k == 0 else "", lab] + cells) + r"\\")
write("tab_t1_nogate.tex", wide_table(body, ["FDR", "P(any)"],
      "",
      "tab:t1nogate"))
