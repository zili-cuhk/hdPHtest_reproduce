"""Table S3 of the paper: LaTeX and PDF from the csv files in results/.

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
    write_table(OUT, "Table S3", name, text)


S = pd.read_csv(os.path.join(RES, "t1_summary.csv"))
DLW = "DLWm_BH_FDR" in S.columns and S["DLWm_BH_FDR"].notna().any()
DASH = "---"
SCEN = {"S0": "S0 (null)", "S1": "S1", "S2": r"S2 ($\rho=0.8$)", "S3": "S3 (dense)",
        "S4": "S4 (step)", "S5": "S5 (zero proj.)", "S6": "S6 (prognostic)"}
NULL = {"S0", "S6"}
NOPC = {"S3"}                       # no prognostic/crossing split in S3
METH = [("DC-BH", "DC_BHg"), ("DC-Liu", "DC_Liug"), ("DC-DS", "DC_DSg"),
        ("Marg-GT", "Marg"), ("PostLasso-GT", "PL_cv")]


def row(scen, n, p=200, cens="low"):
    r = S[(S.scen == scen) & (S.n == n) & (S.p == p) & (S.cens == cens)]
    return None if r.empty else r.iloc[0]


def f(x):
    return DASH if x is None or (isinstance(x, float) and math.isnan(x)) else f"{x:.3f}"


def ident_cells(r, key, scen):
    if r is None or (key + "_FDR") not in r or pd.isna(r[key + "_FDR"]):
        return [DASH] * 4
    out = [f(r[key + "_FDR"])]
    if scen in NULL:
        return out + [DASH] * 3
    out.append(f(r[key + "_power"]))
    out += [DASH, DASH] if scen in NOPC else [f(r[key + "_prog"]), f(r[key + "_cross"])]
    return out


def methods(p, cens):
    m = list(METH)
    if p == 200:
        m.append(("Full-GT", "FullGT"))
        if DLW and cens == "low":
            m.append((r"DL-Wald$^\dagger$", "DLWm_BH"))
    return m


def ident_table(scens, p, cens, caption, label):
    head = [r"\begin{table}[tbp]", r"\centering", r"\caption{" + caption + "}", r"\label{" + label + "}",
            r"\small", r"\setlength{\tabcolsep}{4pt}", r"\begin{tabular}{ll cccc cccc}", r"\toprule",
            r"& & \multicolumn{4}{c}{$n=400$} & \multicolumn{4}{c}{$n=800$}\\ \cmidrule(lr){3-6}\cmidrule(lr){7-10}",
            r"Scenario & Method & FDR & Power & Prog. & Cross. & FDR & Power & Prog. & Cross.\\", r"\midrule"]
    body = []
    for i, sc in enumerate(scens):
        if i:
            body.append(r"\addlinespace")
        r4, r8 = row(sc, 400, p, cens), row(sc, 800, p, cens)
        for k, (lab, key) in enumerate(methods(p, cens)):
            body.append(" & ".join([SCEN[sc] if k == 0 else "", lab] + ident_cells(r4, key, sc) + ident_cells(r8, key, sc)) + r"\\")
    tail = [r"\bottomrule", r"\end{tabular}", r"\end{table}", ""]
    return "\n".join(head + body + tail)


t = ident_table(["S0", "S1", "S2", "S3", "S4", "S5", "S6"], 200, "high",
                "",
                "tab:t1identhigh")
write("tab_t1_identhigh.tex", t.replace(r"\small", r"\footnotesize").replace(r"\ref{tab:t1ident}", r"\ref{M-tab:t1ident}"))
