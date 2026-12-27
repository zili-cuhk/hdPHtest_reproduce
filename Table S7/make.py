"""Table S7 of the paper: LaTeX and PDF from the csv files in results/.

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
    write_table(OUT, "Table S7", name, text)


DASH = "---"
SCEN = {"S0": "S0 (null)", "S1": "S1", "S2": r"S2 ($\rho=0.8$)", "S3": "S3 (dense)",
        "S4": "S4 (step)", "S5": "S5 (zero proj.)", "S6": "S6 (prognostic)"}


def f(x):
    return DASH if x is None or (isinstance(x, float) and math.isnan(x)) else f"{x:.3f}"


_t = pd.read_csv(os.path.join(RES, "t1_id_time.csv")); _t = _t[_t.p == 200].groupby("n")[["sec_dc", "sec_id"]].mean(); _r = sorted(f"{5 * round(100 * x / 5):.0f}" for x in _t.sec_id / _t.sec_dc)
ADD = _r[0] if _r[0] == _r[-1] else f"{_r[0]} to {_r[-1]}"          # additional time of the second set of statistics with p = 200, in per cent, rounded to 5
T = pd.read_csv(os.path.join(RES, "t1_dlw_table.csv"))
SC = ["S0", "S1", "S2", "S3", "S4", "S5", "S6"]
body = []
for i, sc in enumerate(SC):
    if i:
        body.append(r"\addlinespace")
    for n in (400, 800):
        r = T[(T.scen == sc) & (T.n == n)].iloc[0]
        cells = []
        for k in ("DLm_BH", "DLh_BH", "DC_BH", "DC_Liu"):
            cells += [f(r[k + "_FDR"]), f(r[k + "_power"])]
        body.append(" & ".join([SCEN[sc] if n == 400 else "", str(n)] + cells + [f"{r.min_DL:.1f}", f"{r.sec_DC:.1f}"]) + r"\\")
lines = [r"\begin{table}[tbp]", r"\centering",
         r"\caption{DL-Wald and the decorrelated procedures on the same 200 data sets of each setting ($p=200$, lighter censoring, target FDR $q=0.1$): FDR and power. DL-Wald with the standard error based on $\tilde\Theta_{jj}$ (as in the main paper) and on $\hat\Theta_{jj}$, both with the Benjamini--Hochberg procedure. The Monte Carlo standard error of the FDR is at most @SE@. Time: median computing time of one data set on one core, in minutes for DL-Wald and in seconds for Steps~1--4a$'$ with $B=500$ (DC); the second set of statistics of Step 4b increases the latter by about @ADD@\%.}".replace("@SE@", f"{max(T.DLm_BH_se.max(), T.DLh_BH_se.max(), T.DC_BH_se.max(), T.DC_Liu_se.max()):.3f}").replace("@ADD@", ADD),
         r"\label{tab:t1dlw}", r"\small", r"\setlength{\tabcolsep}{4pt}", r"\begin{tabular}{lr cc cc cc cc rr}", r"\toprule",
         r"& & \multicolumn{4}{c}{DL-Wald} & \multicolumn{4}{c}{Decorrelated} & \multicolumn{2}{c}{Time}\\ \cmidrule(lr){3-6}\cmidrule(lr){7-10}\cmidrule(lr){11-12}",
         r"& & \multicolumn{2}{c}{with $\tilde\Theta_{jj}$} & \multicolumn{2}{c}{with $\hat\Theta_{jj}$} & \multicolumn{2}{c}{DC-BH} & \multicolumn{2}{c}{DC-Liu} & DL-Wald & DC\\ \cmidrule(lr){3-4}\cmidrule(lr){5-6}\cmidrule(lr){7-8}\cmidrule(lr){9-10}",
         r"Scenario & $n$ & FDR & Power & FDR & Power & FDR & Power & FDR & Power & (min) & (s)\\", r"\midrule"] + body + [r"\bottomrule", r"\end{tabular}", r"\end{table}", ""]
write("tab_t1_dlw.tex", "\n".join(lines))
