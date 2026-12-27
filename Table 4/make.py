"""Table 4 of the paper: LaTeX and PDF from the csv files in results/.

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


rd = lambda f: pd.read_csv(os.path.join(RES, f))
DASH = "---"
MDS = rd("t1_data_mds.csv")
AML = rd("t1_data_aml.csv")
MET = rd("t1_data_metabric.csv").iloc[0]
SENS = rd("t1_data_sens.csv")
DLO = rd("t1_data_dlwald.csv")
FWO = rd("t1_data_fullwald.csv")


def pv(x):
    if x is None or (isinstance(x, float) and math.isnan(x)):
        return DASH
    if x >= 0.9995:
        return "1.000"
    if x >= 0.001:
        return f"{x:.3f}"
    if x == 0:
        return "$<0.001$"
    e = math.floor(math.log10(x)); m = round(x / 10 ** e, 1)
    if m == 10:
        m, e = 1.0, e + 1
    return f"${m:.1f}\\times10^{{{e}}}$"


def write(f, cap, lab, spec, head, rows, size=r"\small", extra=""):
    out = [r"\begin{table}[tbp]", r"\centering", r"\caption{" + cap + "}", r"\label{" + lab + "}", size] + ([extra] if extra else []) + [r"\begin{tabular}{" + spec + "}", r"\toprule"] + head + [r"\midrule"] + rows + [r"\bottomrule", r"\end{tabular}", r"\end{table}", ""]
    write_table(OUT, "Table 4", f, "\n".join(out))      # captions and notation of the revised paper (captions_t1.py)


main = {c: SENS[(SENS.cohort == c) & (SENS.analysis == "main analysis")].iloc[0] for c in ("mds", "aml")}
cols = []
for lab, m, T in (("MDS", main["mds"], MDS), ("AML", main["aml"], AML)):
    g = m.p_max <= 0.05
    cols.append([f"{int(m.n)}", f"{int(m.D)}", f"{int(m.p)}", pv(m.p_max), pv(m.p_sum)] + [str(int(T[k].sum())) if g else "0" for k in ("liu", "bh", "ds")] +
                [str(int(T.marg.sum())), f"{int(T.post.sum())} of {int(T.post_in.sum())}", str(int(T.full.sum())), str(int(FWO[FWO.cohort == lab.lower()].full_wald.sum())), str(int(DLO[DLO.cohort == lab.lower()].identified_second_se.sum()))])
cols.append([f"{int(MET.n)}", f"{int(MET.D)}", f"{int(MET.p)}", pv(MET.p_max), pv(MET.p_sum), str(int(MET.liu)), str(int(MET.bh)), str(int(MET.ds)), str(int(MET.marg)), f"{int(MET.post)} of {int(MET.post_in)}", DASH, DASH, DASH])
labs = ["Patients", "Deaths", "Covariates", "Max test, $p$-value", "Sum test, $p$-value", "DC-Liu", "DC-BH", "DC-DS", "Marg-GT", "PostLasso-GT$^\\dagger$", "Full-GT", "Full-Wald$^\\ddagger$", "DL-Wald"]
rows = [" & ".join([l] + [c[i] for c in cols]) + r"\\" for i, l in enumerate(labs)]
rows.insert(5, r"\addlinespace \multicolumn{4}{l}{\emph{Number of covariates identified ($q=0.1$)}}\\")
write("tab_t1_data.tex", "", "tab:t1data", "l ccc", [r" & MDS & AML & METABRIC\\"], rows)
