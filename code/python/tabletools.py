"""Functions shared by the make.py scripts of the tables."""
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile

from captions import finalize

CODE = os.path.dirname(os.path.abspath(__file__))


def folders(here):
    """folder with the csv files and folder for the output"""
    res = sys.argv[1].rstrip("/") if len(sys.argv) > 1 else "results"
    out = "output" + res[len("results"):] if res.startswith("results") else "output_" + os.path.basename(res)
    out = os.path.join(here, out)
    os.makedirs(out, exist_ok=True)
    return os.path.join(here, res), out


def write_table(out, title, name, text):
    """writes the table with the caption and the notation of the paper as .tex, and as .pdf if pdflatex is installed"""
    tex = finalize(name, text)
    f = os.path.join(out, title.replace(" ", "_"))
    with open(f + ".tex", "w") as h:
        h.write(tex)
    print("written:", os.path.relpath(f + ".tex"))
    if shutil.which("pdflatex") and not os.environ.get("NO_PDF"):
        pdf(tex, title, f + ".pdf")


def pdf(tex, title, file):
    """one page with the table; references and citations are replaced by the numbers and names of the paper"""
    r = json.load(open(os.path.join(CODE, "references.json")))
    num = lambda m: r["labels"].get(re.sub(r"^[MS]-", "", m.group(1)), "??")
    tex = re.sub(r"\\eqref\{([^}]*)\}", lambda m: "(" + num(m) + ")", tex)
    tex = re.sub(r"\\ref\{([^}]*)\}", num, tex)
    tex = re.sub(r"\\citet\{([^}]*)\}", lambda m: "{} ({})".format(*r["cite"][m.group(1)]), tex)
    tex = re.sub(r"\\citep(\[[^\]]*\]\[\])?\{([^}]*)\}", lambda m: "({}, {})".format(*r["cite"][m.group(2)]), tex)
    tex = re.sub(r"\\label\{[^}]*\}", "", tex)
    tex = re.sub(r"\\begin\{table\}\[[^\]]*\]", r"\\begin{table}[ht]", tex)
    tex = tex.replace(r"\caption{", r"\caption*{\textbf{" + title + ".} ", 1)
    doc = (r"\documentclass[11pt]{article}\usepackage[letterpaper,margin=0.8in]{geometry}\usepackage{amsmath,amssymb,booktabs,multirow,array,caption}"
           r"\captionsetup{justification=raggedright,singlelinecheck=false}\providecommand{\R}{\mathbb R}\pagestyle{empty}\begin{document}" + "\n" + tex + r"\end{document}")
    with tempfile.TemporaryDirectory() as d:
        with open(os.path.join(d, "t.tex"), "w") as h:
            h.write(doc)
        p = subprocess.run(["pdflatex", "-interaction=nonstopmode", "t.tex"], cwd=d, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        log = p.stdout.decode("latin-1")
        if os.path.exists(os.path.join(d, "t.pdf")):
            shutil.copy(os.path.join(d, "t.pdf"), file)
            print("written:", os.path.relpath(file))
        err = re.findall(r"^! .*", log, re.M)
        if err:
            print("pdflatex:", "; ".join(err[:3]))
