"""Table S10 of the paper: LaTeX and PDF from the csv files in results/.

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
    write_table(OUT, "Table S10", name, text)


DASH = "---"
SCEN = {"S0": "S0 (null)", "S1": "S1", "S2": r"S2 ($\rho=0.8$)", "S3": "S3 (dense)",
        "S4": "S4 (step)", "S5": "S5 (zero proj.)", "S6": "S6 (prognostic)"}
NULL = {"S0", "S6"}


def f(x):
    return DASH if x is None or (isinstance(x, float) and math.isnan(x)) else f"{x:.3f}"


CENSL = {"low": "lighter", "high": "heavier"}
SC = ["S0", "S1", "S2", "S3", "S4", "S5", "S6"]
N = pd.read_csv(os.path.join(RES, "t1_id_new.csv"))
body = []
for i, c in enumerate(("low", "high")):
    body.append((r"\addlinespace " if i else "") + r"\multicolumn{10}{l}{\emph{%s censoring}}\\" % CENSL[c].capitalize())
    for sc in SC:
        for n in (400, 800):
            q = N[(N.scen == sc) & (N.n == n) & (N.cens == c)].iloc[0]
            cells = []
            for k in ("old", "new", "BH", "BHn"):
                cells += [f(q[k + "_FDR"]), DASH if sc in NULL else f(q[k + "_power"])]
            body.append(" & ".join([SCEN[sc] if n == 400 else "", str(n)] + cells) + r"\\")
lines = [r"\begin{table}[tbp]", r"\centering",
         r"\caption{Check of Step 4b on 500 new data sets of each setting with $p=200$: FDR and power at target FDR $q=0.1$. DC-Liu with the statistics $z_j$ of Step 3 and with the statistics $\check z_j$ of Step 4b, DC-BH with $\check z_j$, and the Benjamini--Hochberg procedure applied to $\check z_j$ without the preliminary max test. The Monte Carlo standard error of the FDR of DC-Liu with $\check z_j$ is at most @SE@.}".replace("@SE@", f"{N.new_se.max():.3f}"),
         r"\label{tab:t1idnew}", r"\footnotesize", r"\begin{tabular}{lr cc cc cc cc}", r"\toprule",
         r"& & \multicolumn{2}{c}{DC-Liu, $z_j$} & \multicolumn{2}{c}{DC-Liu, $\check z_j$} & \multicolumn{2}{c}{DC-BH, $\check z_j$} & \multicolumn{2}{c}{BH, $\check z_j$}\\ \cmidrule(lr){3-4}\cmidrule(lr){5-6}\cmidrule(lr){7-8}\cmidrule(lr){9-10}",
         r"Scenario & $n$ & FDR & Power & FDR & Power & FDR & Power & FDR & Power\\", r"\midrule"] + body + [r"\bottomrule", r"\end{tabular}", r"\end{table}", ""]
write("tab_t1_idnew.tex", "\n".join(lines))
