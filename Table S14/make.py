"""Table S14 of the paper: LaTeX and PDF from the csv files in results/.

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
    write_table(OUT, "Table S14", name, text)


DASH = "---"


def f(x):
    return DASH if x is None or (isinstance(x, float) and math.isnan(x)) else f"{x:.3f}"


FU = pd.read_csv(os.path.join(RES, "t1_further.csv")); FU["scen"] = FU.scen.astype(str)
body = [r"\multicolumn{10}{l}{\textit{Censoring rate $0.25\exp(0.5X_1+0.5X_{10})$}}\\"]
for sc, n in (("S0", 400), ("S6", 400), ("S1", 400), ("S5", 400), ("24", 800), ("24", 1600), ("24", 3200)):
    if sc == "24" and n == 800:
        body += [r"\addlinespace", r"\multicolumn{10}{l}{\textit{24 non-PH covariates, $\gamma_j=\pm0.4$}}\\"]
    q = FU[(FU.scen == sc) & (FU.n == n)]
    c = [DASH] * 8 if q.empty else [f(q.iloc[0][v]) for v in ("gate", "sum", "Liu0_FDR", "Liu0_power", "Liu_FDR", "Liu_power", "BH_FDR", "BH_power")]
    body.append(" & ".join([sc if sc != "24" else ("" if n > 800 else r"$\rho=0.5$"), str(n)] + c) + r"\\")
lines = [r"\begin{table}[tbp]", r"\centering",
         r"\caption{}",
         r"\label{tab:t1further}", r"\small", r"\setlength{\tabcolsep}{4pt}", r"\begin{tabular}{lr cc cc cc cc}", r"\toprule",
         r"& & & & \multicolumn{2}{c}{DC-Liu, $z_j$} & \multicolumn{2}{c}{DC-Liu, $\check z_j$} & \multicolumn{2}{c}{DC-BH, $\check z_j$}\\ \cmidrule(lr){5-6}\cmidrule(lr){7-8}\cmidrule(lr){9-10}",
         r"Scenario & $n$ & DC-max & DC-sum & FDR & Power & FDR & Power & FDR & Power\\", r"\midrule"] + body + [r"\bottomrule", r"\end{tabular}", r"\end{table}", ""]
write("tab_t1_further.tex", "\n".join(lines))
