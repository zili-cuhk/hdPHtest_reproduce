"""Table S11 of the paper: LaTeX and PDF from the csv files in results/.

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
    write_table(OUT, "Table S11", name, text)


DASH = "---"


def f(x):
    return DASH if x is None or (isinstance(x, float) and math.isnan(x)) else f"{x:.3f}"


D = pd.read_csv(os.path.join(RES, "t1_id_strong.csv"))
DES = [("AR(1), 0.9", r"$\Sigma_{jk}=0.9^{|j-k|}$"), ("blocks of 10, 0.9, one per block", r"Blocks of 10, correlation 0.9; $\{1,11,41,51\}$"),
       ("blocks of 10, 0.7, one per block", r"Blocks of 10, correlation 0.7; $\{1,11,41,51\}$"), ("blocks of 10, 0.7, two per block", r"Blocks of 10, correlation 0.7; $\{1,2,41,42\}$"),
       ("blocks of 20, 0.5, two per block", r"Blocks of 20, correlation 0.5; $\{1,2,81,82\}$")]
body = []
for i, (k, lab) in enumerate(DES):
    if i:
        body.append(r"\addlinespace")
    for n in (400, 800):
        q = D[(D.design == k) & (D.n == n)].iloc[0]
        cells = [f(q.gate)]
        for m in ("old", "new", "BH"):
            cells += [f(q[m + "_FDR"]), f(q[m + "_power"])]
        body.append(" & ".join([lab if n == 400 else "", str(n)] + cells) + r"\\")
lines = [r"\begin{table}[tbp]", r"\centering",
         r"\caption{Designs with strong correlation ($p=200$, lighter censoring, 200 data sets each): rejection rate of the max test, and FDR and power of DC-Liu with the statistics $z_j$ of Step 3, of DC-Liu and of DC-BH, at target FDR $q=0.1$. Four covariates have $\gamma_j=0.5$: covariates 1, 5, 10 and 15 in the first design, as in S1 and S2, and those in braces in the designs with blocks. The Monte Carlo standard error of the FDR of DC-Liu is at most @SE@.}".replace("@SE@", f"{D.new_se.max():.3f}"),
         r"\label{tab:t1idstrong}", r"\small", r"\setlength{\tabcolsep}{4pt}", r"\begin{tabular}{lr c cc cc cc}", r"\toprule",
         r"& & & \multicolumn{2}{c}{DC-Liu, $z_j$} & \multicolumn{2}{c}{DC-Liu, $\check z_j$} & \multicolumn{2}{c}{DC-BH, $\check z_j$}\\ \cmidrule(lr){4-5}\cmidrule(lr){6-7}\cmidrule(lr){8-9}",
         r"Design & $n$ & DC-max & FDR & Power & FDR & Power & FDR & Power\\", r"\midrule"] + body + [r"\bottomrule", r"\end{tabular}", r"\end{table}", ""]
write("tab_t1_idstrong.tex", "\n".join(lines))
