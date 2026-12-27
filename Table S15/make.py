"""Table S15 of the paper: LaTeX and PDF from the csv files in results/.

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
    write_table(OUT, "Table S15", name, text)


MARG = pd.read_csv(os.path.join(RES, "t1_supp_marg.csv"))
body = [" & ".join([str(int(r.n)), str(int(r.R)), f"{r.events:.0f}", f"{r.marg_prog:.3f}", f"{r.marg_non:.3f}", f"{r.dc_prog:.3f}", f"{r.dc_non:.3f}"]) + r"\\"
        for r in MARG.itertuples()]
lines = [r"\begin{table}[tbp]", r"\centering",
         r"\caption{}",
         r"\label{tab:t1marg}", r"\small", r"\begin{tabular}{rrr cc cc}", r"\toprule",
         r"& & & \multicolumn{2}{c}{Marginal} & \multicolumn{2}{c}{Joint (decorrelated)}\\ \cmidrule(lr){4-5}\cmidrule(lr){6-7}",
         r"$n$ & $R$ & Events & prognostic & non-prognostic & prognostic & non-prognostic\\", r"\midrule"] + body + [r"\bottomrule", r"\end{tabular}", r"\end{table}", ""]
write("tab_t1_marg.tex", "\n".join(lines))
