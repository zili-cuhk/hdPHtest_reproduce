"""Table S2 of the paper: LaTeX and PDF from the csv files in results/.

Usage:  python3 make.py               results/      ->  output/        (the table of the paper)
        python3 make.py results_new   results_new/  ->  output_new/    (after run.R)
"""
import os
import sys
import math
import pandas as pd
from scipy.stats import norm

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "code", "python"))
from tabletools import folders, write_table
RES, OUT = folders(HERE)



def write(name, text):
    write_table(OUT, "Table S2", name, text)


S = pd.read_csv(os.path.join(RES, "t1_summary.csv"))
DASH = "---"


def row(scen, n, p=200, cens="low"):
    r = S[(S.scen == scen) & (S.n == n) & (S.p == p) & (S.cens == cens)]
    return None if r.empty else r.iloc[0]


def f(x):
    return DASH if x is None or (isinstance(x, float) and math.isnan(x)) else f"{x:.3f}"


CAL = pd.read_csv(os.path.join(RES, "t1_calib.csv"))
SCAL = pd.read_csv(os.path.join(RES, "t1_supp_calib.csv"))
IDC = pd.read_csv(os.path.join(RES, "t1_id_calib.csv"))
CENSL = {"low": "lighter", "high": "heavier"}


def nominal_tail(p):
    return 2 * norm.sf(math.sqrt(2 * math.log(p)))


CONF = [(200, 400, "low"), (200, 800, "low"), (200, 400, "high"), (200, 800, "high"), (1000, 400, "low"), (1000, 800, "low")]
body = []
for i, sc in enumerate(["S0", "S6"]):
    if i:
        body.append(r"\addlinespace")
    for k, (p, n, c) in enumerate(CONF):
        cr = CAL[(CAL.scen == sc) & (CAL.p == p) & (CAL.n == n) & (CAL.cens == c)].iloc[0]
        r = row(sc, n, p, c)
        ic = IDC[(IDC.scen == sc) & (IDC.p == p) & (IDC.n == n) & (IDC.cens == c)].iloc[0]
        sr = SCAL[(SCAL.scen == sc) & (SCAL.p == p) & (SCAL.n == n) & (SCAL.cens == c)]
        extra = [DASH] * 3 if sr.empty else [f"{sr.iloc[0].m2_refit:.3f}", f"{sr.iloc[0].m2_norefit:.3f}", f"{sr.iloc[0].ratio_mean:.1f}"]
        cells = [sc if k == 0 else "", str(p), str(n), CENSL[c], str(int(r.R)), f"{cr.m2:.3f}", f"{cr.p196:.3f}",
                 f"{cr.pt / nominal_tail(p):.2f}", f(r.rej_max), f(r.rej_sum), f"{ic.m2:.3f}", f"{ic.tail_ratio:.2f}"] + extra
        body.append(" & ".join(cells) + r"\\")
nref = f" ({int(SCAL.R.min())}--{int(SCAL.R.max())} data sets)"
lines = [r"\begin{table}[tbp]", r"\centering",
         r"\caption{Calibration of the decorrelated statistics under the null scenarios S0 and S6. $\overline{z_j^2}$ and $|z_j|>1.96$: second moment and proportion exceeding 1.96 of the null statistics, pooled over coordinates and replications; tail ratio: proportion of null statistics with $|z_j|>\sqrt{2\log p}$ divided by its nominal value $2\{1-\Phi(\sqrt{2\log p})\}$; size: rejection rates of the global tests at level 0.05; Step 4b: second moment and tail ratio of the null statistics $\check z_j$ of the identification step. The last three columns were computed from the first data sets of each configuration of S0"
         + nref + r": second moment of the null statistics with and without the refit of Step~1$'$, and average ratio of the plug-in estimate $\mathrm{tr}(\hat\Sigma^2)$ to the U-statistic estimate $\widehat{\mathrm{tr}(\Sigma^2)}$.}",
         r"\label{tab:t1calib}", r"\footnotesize", r"\setlength{\tabcolsep}{3pt}", r"\begin{tabular}{l rrl r ccc cc cc ccc}", r"\toprule",
         r"& & & & & \multicolumn{3}{c}{Null statistics $z_j$} & \multicolumn{2}{c}{Size} & \multicolumn{2}{c}{Step 4b, $\check z_j$} & \multicolumn{3}{c}{S0, first data sets}\\ \cmidrule(lr){6-8}\cmidrule(lr){9-10}\cmidrule(lr){11-12}\cmidrule(lr){13-15}",
         r"Scen. & $p$ & $n$ & Censoring & $R$ & $\overline{z_j^2}$ & $|z_j|>1.96$ & Tail & max & sum & $\overline{\check z_j^2}$ & Tail & $\overline{z_j^2}$ & No refit & Plug-in/U\\",
         r"\midrule"] + body + [r"\bottomrule", r"\end{tabular}", r"\end{table}", ""]
write("tab_t1_calib.tex", "\n".join(lines))
