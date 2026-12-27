"""Table S8 of the paper: LaTeX and PDF from the csv files in results/.

Usage:  python3 make.py               results/      ->  output/        (the table of the paper)
        python3 make.py results_new   results_new/  ->  output_new/    (after run.R)
"""
import os
import sys
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "code", "python"))
from tabletools import folders, write_table
RES, OUT = folders(HERE)



def write(name, text):
    write_table(OUT, "Table S8", name, text)


DASH = "---"
SCEN = {"S0": "S0 (null)", "S1": "S1", "S2": r"S2 ($\rho=0.8$)", "S3": "S3 (dense)",
        "S4": "S4 (step)", "S5": "S5 (zero proj.)", "S6": "S6 (prognostic)"}
NULL = {"S0", "S6"}
C = pd.read_csv(os.path.join(RES, "t1_dlw_calib.csv"))
SC = ["S0", "S1", "S2", "S3", "S4", "S5", "S6"]
body = []
for i, sc in enumerate(SC):
    if i:
        body.append(r"\addlinespace")
    for n in (400, 800):
        cells = []
        for pr, share in (("DLh", True), ("DC0", False), ("DC", True)):
            r = C[(C.scen == sc) & (C.n == n) & (C.proc == pr)].iloc[0]
            cells += [f"{r.m2:.2f}"] + ([DASH] * (3 if share else 2) if sc in NULL else [f"{r.m2_near:.2f}", f"{r.m2_far:.2f}"] + ([f"{r.share_near1:.2f}"] if share else []))
        body.append(" & ".join([SCEN[sc] if n == 400 else "", str(n)] + cells) + r"\\")
lines = [r"\begin{table}[tbp]", r"\centering",
         r"\caption{}",
         r"\label{tab:t1dlwcal}", r"\footnotesize", r"\setlength{\tabcolsep}{4.5pt}", r"\begin{tabular}{lr cccc ccc cccc}", r"\toprule",
         r"& & \multicolumn{4}{c}{DL-Wald (with $\hat\Theta_{jj}$)} & \multicolumn{3}{c}{$z_j$ (Step 3)} & \multicolumn{4}{c}{$\check z_j$ (Step 4b)}\\ \cmidrule(lr){3-6}\cmidrule(lr){7-9}\cmidrule(lr){10-13}",
         r"Scenario & $n$ & All & Neighb. & Other & Share & All & Neighb. & Other & All & Neighb. & Other & Share\\", r"\midrule"] + body + [r"\bottomrule", r"\end{tabular}", r"\end{table}", ""]
write("tab_t1_dlwcal.tex", "\n".join(lines))
