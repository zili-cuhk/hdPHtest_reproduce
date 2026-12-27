"""Table S17 of the paper: LaTeX and PDF from the csv files in results/.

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
PER = rd("t1_data_mds_period.csv")
NAME = {"Age": "Age", "BM_blasts": "Marrow blasts", "Hb": "Haemoglobin", "logPlatelets": "Platelets (log)", "logANC": "Neutrophils (log)", "Male": "Male sex", "secondary_MDS": "Secondary MDS",
        "CMML_or_MPN": "CMML or MDS/MPN", "minus7": "Monosomy 7", "complex": "Complex karyotype", "karyotype_text_missing": "Karyotype text missing", "logLDH": "LDH (log)",
        "t_15_17": "t(15;17)", "mono17_17p_abn17p": "17p abnormality", "abn3q_other": "other 3q abnormality", "minus9q": "del(9q)", "inv16_t16_16": "inv(16)/t(16;16)", "t_8_21": "t(8;21)", "t_v_11": "t(v;11)", "oAML": "other AML type",
        "Trial_HD98A": "trial HD98A", "ECOG": "Performance status", "logWBC": "White blood cells (log)"}


def gene(x):
    x = x.replace("SFRS2", "SRSF2")
    parts = [("\\emph{" + g.split("_")[0] + "}" + {"multi": " multi-hit", "mono": " single hit", "PTD": "-PTD", "ITD": "-ITD", "TKD": "-TKD", "p140": " p140", "p172": " p172"}.get(g.split("_")[1] if "_" in g else "", "")) for g in x.split(":")]
    return " and ".join(parts)


def name(x, sep=" and "):
    return NAME.get(x) or gene(x).replace(" and ", sep)


def n2(x):
    """two decimals, without a negative zero"""
    return "$" + f"{x:.2f}".replace("-0.00", "0.00") + "$"


def write(f, cap, lab, spec, head, rows, size=r"\small", extra=""):
    out = [r"\begin{table}[tbp]", r"\centering", r"\caption{" + cap + "}", r"\label{" + lab + "}", size] + ([extra] if extra else []) + [r"\begin{tabular}{" + spec + "}", r"\toprule"] + head + [r"\midrule"] + rows + [r"\bottomrule", r"\end{tabular}", r"\end{table}", ""]
    write_table(OUT, "Table S17", f, "\n".join(out))      # captions and notation of the revised paper (captions_t1.py)


rows = []
for i, v in enumerate(("Age", "logPlatelets", "RUNX1:U2AF1", "BM_blasts", "Hb", "complex", "TP53_multi", "logANC", "ASXL1", "RUNX1", "SF3B1")):
    for m in ("marginal", "joint"):
        q = PER[(PER.covariate == v) & (PER.model == m)].sort_values("period")
        rows.append((r"\addlinespace[2pt] " if i and m == "marginal" else "") + " & ".join([name(v, r"\,:\,") if m == "marginal" else "", m] + [f"{n2(e)} ({x:.2f})" for e, x in zip(q.est, q.se)]) + r"\\")
write("tab_t1_S_period.tex", "", "tab:S:period", "ll cccc",
      [r"& & \multicolumn{4}{c}{Years of follow-up}\\ \cmidrule(lr){3-6}", r"Covariate & Model & $<0.5$ & 0.5--1.5 & 1.5--3 & $>3$\\"], rows, r"\footnotesize")
