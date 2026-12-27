"""Table S21 of the paper: LaTeX and PDF from the csv files in results/.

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
GEN = rd("t1_data_metabric_genes.csv")


def n2(x):
    """two decimals, without a negative zero"""
    return "$" + f"{x:.2f}".replace("-0.00", "0.00") + "$"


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
    write_table(OUT, "Table S21", f, "\n".join(out))      # captions and notation of the revised paper (captions_t1.py)


rows = []
for _, r in GEN.iterrows():
    t = ", ".join((x.rsplit(" ", 1)[0] if x.startswith("ER ") else r"\emph{" + x.rsplit(" ", 1)[0] + "}") + f" (${x.rsplit(' ', 1)[1]}$)" for x in r.top.split("; ")[:3])
    rows.append(" & ".join([str(int(r.genes)), pv(r.p_max), pv(r.p_sum), n2(r.er_z), f"{n2(r.er_gamma)} ({r.er_se:.2f})", n2(r.er_z_id), t]) + r"\\")
write("tab_t1_S_metgenes.tex", "", "tab:S:metgenes", "r cc ccc l",
      [r"& \multicolumn{2}{c}{$p$-value} & \multicolumn{3}{c}{ER status}\\ \cmidrule(lr){2-3}\cmidrule(lr){4-6}", r"Genes & Max & Sum & $z_j$ & $\tilde\gamma_j$ (SE) & $\check z_j$ & Largest statistics ($z_j$)\\"], rows, r"\footnotesize", r"\setlength{\tabcolsep}{4pt}")
