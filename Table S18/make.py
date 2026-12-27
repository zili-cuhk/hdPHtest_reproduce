"""Table S18 of the paper: LaTeX and PDF from the csv files in results/.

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


rd = lambda f: pd.read_csv(os.path.join(RES, f))
DASH = "---"
CAL = rd("t1_data_calib.csv")
FWS = rd("t1_data_fullwald_sim.csv").set_index("scenario")


def write(f, cap, lab, spec, head, rows, size=r"\small", extra=""):
    out = [r"\begin{table}[tbp]", r"\centering", r"\caption{" + cap + "}", r"\label{" + lab + "}", size] + ([extra] if extra else []) + [r"\begin{tabular}{" + spec + "}", r"\toprule"] + head + [r"\midrule"] + rows + [r"\bottomrule", r"\end{tabular}", r"\end{table}", ""]
    write_table(OUT, "Table S18", f, "\n".join(out))      # captions and notation of the revised paper (captions_t1.py)


f3 = lambda x: DASH if pd.isna(x) else f"{x:.3f}"
f2 = lambda x: DASH if pd.isna(x) else f"{x:.2f}"
SC = ("mds_ph", "aml_ph", "mds_tv"); c = CAL.set_index("scenario"); g = lambda col, f: [f(c.loc[s, col]) for s in SC]; h = lambda col, f: [f(FWS.loc[s, col]) for s in SC]; tv = lambda v: [DASH, DASH, v]
groups = [("Global tests, rejection rate", [("Max test", g("size_max", f3)), ("Sum test", g("size_sum", f3)), ("Likelihood ratio test$^\\dagger$", h("lr", f3))]),
          ("At least one false discovery", [("DC-Liu", g("any_liu", f3)), ("DC-BH", g("any_bh", f3)), ("Marg-GT", g("any_marg", f3)), ("Full-GT", g("any_full", f3)), ("Full-Wald", h("any_false", f3))]),
          ("Number of discoveries", [("DC-Liu", g("n_liu", f2)), ("Marg-GT", g("n_marg", f2)), ("Full-GT", g("n_full", f2)), ("Full-Wald", h("n_bh", f2))]),
          ("FDR", [("DC-Liu", tv(f3(c.fdr_liu["mds_tv"]))), ("DC-BH", tv(f3(c.fdr_bh["mds_tv"]))), ("Marg-GT", tv(f3(c.fdr_marg["mds_tv"]))), ("Full-GT", tv(f3(c.fdr_full["mds_tv"]))), ("Full-Wald", tv(f3(FWS.fdr["mds_tv"])))]),
          ("Power", [("DC-Liu", tv(f3(c.pow_liu["mds_tv"]))), ("DC-BH", tv(f3(c.pow_bh["mds_tv"]))), ("Full-GT", tv(f3(c.pow_full["mds_tv"]))), ("Full-Wald", tv(f3(FWS.power["mds_tv"])))])]
rows = []
for i, (t, q) in enumerate(groups):
    rows.append((r"\addlinespace " if i else "") + r"\multicolumn{4}{l}{\emph{" + t + r"}}\\"); rows += [" & ".join([r"\quad " + l] + v) + r"\\" for l, v in q]
R = {s: int(CAL[CAL.scenario == s].iloc[0].R) for s in ("mds_ph", "aml_ph", "mds_tv")}
write("tab_t1_S_datacalib.tex", "", "tab:S:datacalib", "l ccc", [r"& \multicolumn{2}{c}{PH} & Time-varying\\ \cmidrule(lr){2-3}\cmidrule(lr){4-4}", r" & MDS & AML & MDS\\", rf"Number of data sets & {R['mds_ph']} & {R['aml_ph']} & {R['mds_tv']}\\"], rows)
