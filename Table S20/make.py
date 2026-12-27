"""Table S20 of the paper: LaTeX and PDF from the csv files in results/.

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
AML = rd("t1_data_aml.csv")
FWO = rd("t1_data_fullwald.csv")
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


def ps(x):
    return "$<0.001$" if x < .001 else pv(x)


def write(f, cap, lab, spec, head, rows, size=r"\small", extra=""):
    out = [r"\begin{table}[tbp]", r"\centering", r"\caption{" + cap + "}", r"\label{" + lab + "}", size] + ([extra] if extra else []) + [r"\begin{tabular}{" + spec + "}", r"\toprule"] + head + [r"\midrule"] + rows + [r"\bottomrule", r"\end{tabular}", r"\end{table}", ""]
    write_table(OUT, "Table S20", f, "\n".join(out))      # captions and notation of the revised paper (captions_t1.py)


def identified(T, gate, co):
    g = T.merge(FWO[FWO.cohort == co][["covariate", "wald", "full_wald"]], on="covariate"); assert len(g) == len(T)
    keys = [("L", "liu"), ("B", "bh"), ("D", "ds"), ("M", "marg"), ("P", "post"), ("F", "full"), ("W", "full_wald")]
    if not gate:
        g[["liu", "bh", "ds"]] = False
    g = g[g[[k for _, k in keys]].any(axis=1)].copy(); g["o"] = -g.z_id.abs(); rows = []
    for _, r in g.sort_values("o").iterrows():
        s = "".join(c for c, k in keys if r[k])
        rows.append(" & ".join([name(r.covariate, "\\,:\\,"), DASH if math.isnan(r.carriers) else str(int(r.carriers)), n2(r.z), n2(r.z_id), f"{n2(r.gamma1)} ({r.se:.2f})", n2(r.wald), n2(r.marg_beta), n2(r.marg_z),
                                ps(r.post_p) if r.post_in else "n.s.", ps(r.full_p), s]) + r"\\")
    return rows


HEAD = [r"& & \multicolumn{4}{c}{Joint} & \multicolumn{2}{c}{Marginal} & PostLasso & Full & Identified\\ \cmidrule(lr){3-6}\cmidrule(lr){7-8}", r"Covariate & Carriers & $z_j$ & $\check z_j$ & $\tilde\gamma_j$ (SE) & Wald & log HR & GT & $p$ & $p$ & by\\"]
write("tab_t1_S_aml.tex", "", "tab:S:aml", "lr rrrr rr rr l", HEAD, identified(AML, False, "aml"), r"\footnotesize", r"\setlength{\tabcolsep}{2.5pt}")
