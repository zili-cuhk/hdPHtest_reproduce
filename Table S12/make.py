"""Table S12 of the paper: LaTeX and PDF from the csv files in results/.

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
    write_table(OUT, "Table S12", name, text)


DASH = "---"


def f(x):
    return DASH if x is None or (isinstance(x, float) and math.isnan(x)) else f"{x:.3f}"


OT = pd.read_csv(os.path.join(RES, "t1_id_other.csv"))
ODES = [("stronger effects", r"Stronger effects, $\gamma_j=1$"), ("weaker effects", r"Weaker effects, $\gamma_j=0.3$"),
        ("twelve non-PH covariates", r"Twelve non-PH covariates"), ("adjacent non-PH covariates", r"Adjacent non-PH covariates")]
body = []
for i, (k, lab) in enumerate(ODES):
    if i:
        body.append(r"\addlinespace")
    for j, (rho, n) in enumerate(((0.5, 400), (0.5, 800), (0.8, 400), (0.8, 800))):
        q = OT[(OT.design == k) & (OT.rho == rho) & (OT.n == n)].iloc[0]
        cells = [f(q.gate)]
        for m in ("old", "new", "BH"):
            cells += [f(q[m + "_FDR"]), f(q[m + "_power"])]
        body.append(" & ".join([lab if j == 0 else "", f"{rho:g}", str(n)] + cells) + r"\\")
lines = [r"\begin{table}[tbp]", r"\centering",
         r"\caption{Further designs, not used for the choice of the tuning parameters of Step 4b ($p=200$, $\Sigma_{jk}=\rho^{|j-k|}$, main effects as in S1, lighter censoring, 200 data sets each): rejection rate of the max test, and FDR and power of DC-Liu with the statistics $z_j$ of Step 3, of DC-Liu and of DC-BH, at target FDR $q=0.1$. Stronger and weaker effects: covariates 1, 5, 10 and 15. Twelve non-PH covariates: $\gamma_j=0.5$ for covariates 1, 5, 10, 15, 40, 45, 50, 55, 100, 105, 110 and 115. Adjacent non-PH covariates: $\gamma_{10}=\gamma_{50}=\gamma_{51}=0.5$ and $\gamma_{11}=-0.5$. The Monte Carlo standard error of the FDR of DC-Liu is at most @SE@.}".replace("@SE@", f"{OT.new_se.max():.3f}"),
         r"\label{tab:t1idother}", r"\small", r"\setlength{\tabcolsep}{4pt}", r"\begin{tabular}{l@{\hspace{18pt}}rr c cc cc cc}", r"\toprule",
         r"& & & & \multicolumn{2}{c}{DC-Liu, $z_j$} & \multicolumn{2}{c}{DC-Liu, $\check z_j$} & \multicolumn{2}{c}{DC-BH, $\check z_j$}\\ \cmidrule(lr){5-6}\cmidrule(lr){7-8}\cmidrule(lr){9-10}",
         r"Design & $\rho$ & $n$ & DC-max & FDR & Power & FDR & Power & FDR & Power\\", r"\midrule"] + body + [r"\bottomrule", r"\end{tabular}", r"\end{table}", ""]
write("tab_t1_idother.tex", "\n".join(lines))
