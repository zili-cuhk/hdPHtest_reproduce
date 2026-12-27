"""Table S19 of the paper: LaTeX and PDF from the csv files in results/.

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
SENS = rd("t1_data_sens.csv")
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
    write_table(OUT, "Table S19", f, "\n".join(out))      # captions and notation of the revised paper (captions_t1.py)


LAB = {"main analysis": "Main analysis", "lambda x 0.66": r"$\lambda$ multiplied by 0.66", "lambda x 1.5": r"$\lambda$ multiplied by 1.5", "g = 1 - KM": r"$g(t)=1-\hat S(t)$", "g = rank": r"$g(t)=$ rank of $t$", "g = identity": "$g(t)=t$",
       "without the first 30 days": "Follow-up over 30 days only", "without gene-gene products": "Without products", "without CMML and MDS/MPN": "Without CMML, MDS/MPN", "complete cases (ANC, karyotype)": "Karyotype text available",
       "without t(15;17)": "Without t(15;17)", "complete cases": "Complete cases"}
short = {"logPlatelets": "platelets", "Age": "age", "karyotype_text_missing": "karyotype text missing", "logLDH": "LDH", "Male": "male sex"}
rows = []
for c, t in (("mds", "Myelodysplastic syndromes"), ("aml", "Acute myeloid leukaemia")):
    rows.append((r"\addlinespace " if c == "aml" else "") + r"\multicolumn{7}{l}{\emph{" + t + r"}}\\")
    for _, r in SENS[SENS.cohort == c].iterrows():
        l = [] if not isinstance(r.liu, str) else r.liu.split("; "); s = ", ".join(short.get(x) or name(x, r"\,:\,") for x in l) or "none"
        rows.append(" & ".join([LAB[r.analysis], str(int(r.n)), str(int(r.D)), str(int(r.p)), pv(r.p_max), pv(r.p_sum), s + (r"$^*$" if r.p_max > .05 and l else "")]) + r"\\")
write("tab_t1_S_sens.tex", "",
      "tab:S:sens", r"l rrr rr >{\raggedright\arraybackslash}p{5.6cm}", [r"Analysis & $n$ & $D$ & $p$ & Max & Sum & Selected\\"], rows, r"\footnotesize", r"\setlength{\tabcolsep}{4pt}")
