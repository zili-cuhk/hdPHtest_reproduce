"""Table S13 of the paper: LaTeX and PDF from the csv files in results/.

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
    write_table(OUT, "Table S13", name, text)


DASH = "---"


def f(x):
    return DASH if x is None or (isinstance(x, float) and math.isnan(x)) else f"{x:.3f}"


LA = pd.read_csv(os.path.join(RES, "t1_id_lambda.csv"))


def la(scen, n, fac, col):
    q = LA[(LA.scen == scen) & (LA.n == n) & (LA.p == 200) & ((LA.fac - fac).abs() < 1e-9)]
    return DASH if q.empty else f(q.iloc[0][col])


body = []
for n, facs in ((400, (0.7, 0.85, 1.0, 1.2, 1.4, 0.0)), (800, (0.7, 1.0, 1.4))):
    if n == 800:
        body.append(r"\addlinespace")
    for k in facs:
        body.append(" & ".join([str(n) if k == 0.7 else "", r"$1.5\,\lambda_{\mathrm{CV}}$" if k == 0 else rf"${k:g}\,\lambda$"] + [la(s, n, k, "gate") for s in ("S0", "S6", "S3")] +
                               [la(s, n, k, "Liu_FDR") for s in ("S1", "S2", "S3", "S4", "S5")] + [la(s, n, k, "Liu_power") for s in ("S1", "S2", "S3", "S4", "S5")]) + r"\\")
lines = [r"\begin{table}[tbp]", r"\centering",
         r"\caption{Sensitivity to $\lambda$ ($p=200$, lighter censoring, new data sets): rejection rate of the max test in the two null scenarios and in S3, and FDR and power of DC-Liu at target FDR $q=0.1$, when $\lambda$ and with it $\lambda'=\lambda/2$, $\check\lambda=0.7\lambda$ and $\check\lambda'=3\lambda$ are multiplied by the factor shown; $\lambda_{\mathrm{CV}}$ is the value selected by ten-fold cross-validation. The number of data sets is given in the text; for $n=400$ the Monte Carlo standard error of the FDR is at most @SE@.}".replace("@SE@", f"{LA[(LA.n == 400) & (LA.p == 200)].se_Liu.max():.3f}"),
         r"\label{tab:t1lambda}", r"\footnotesize", r"\setlength{\tabcolsep}{4pt}", r"\begin{tabular}{rl ccc ccccc ccccc}", r"\toprule",
         r"& & \multicolumn{3}{c}{DC-max} & \multicolumn{5}{c}{FDR of DC-Liu} & \multicolumn{5}{c}{Power of DC-Liu}\\ \cmidrule(lr){3-5}\cmidrule(lr){6-10}\cmidrule(lr){11-15}",
         r"$n$ & $\lambda$ & S0 & S6 & S3 & S1 & S2 & S3 & S4 & S5 & S1 & S2 & S3 & S4 & S5\\", r"\midrule"] + body + [r"\bottomrule", r"\end{tabular}", r"\end{table}", ""]
write("tab_t1_lambda.tex", "\n".join(lines))
