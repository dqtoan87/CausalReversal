#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Build paper.docx and supplementary.docx from the markdown files with pandoc.

Display equations become native Word equations (OMML, via LaTeX); inline notation such as Δ_{M0,k}, ψ_L or *s*_min
becomes real subscripts and superscripts; the four figures are inserted above their captions. Styles come from a
reference document: A4, Times New Roman, black headings, bordered tables.
Run from paper/:  python3 build_docx.py [paper|supplementary|all]   ->  paper.docx, supplementary.docx
"""
import os
import re
import shutil
import subprocess
import tempfile
import zipfile

HERE = os.path.dirname(os.path.abspath(__file__))

DISPLAY = {
    "ψ_k = E[logit *p*(*X̃*) | *t* = 1] − E[logit *p*(*X̃*) | *t* = 0],":
        r"$$\psi_k = \text{E}\left[\text{logit}\, p(\tilde{X}) \mid t = 1\right] - \text{E}\left[\text{logit}\, p(\tilde{X}) \mid t = 0\right],$$",
    "logit P(*Y* = 1 | *x̃*, *R* = 1) = logit P(*Y* = 1 | *x̃*) + log *r*₁(*x̃*) − log *r*₀(*x̃*).":
        r"$$\text{logit}\, P(Y = 1 \mid \tilde{x}, R = 1) = \text{logit}\, P(Y = 1 \mid \tilde{x}) + \log r_1(\tilde{x}) - \log r_0(\tilde{x}).$$",
    "Δ^Bayes_{M0,k} − Δ^Bayes_{M2,k} = E[log *g*(*X̃*) | *t* = 1] − E[log *g*(*X̃*) | *t* = 0].":
        r"$$\Delta^{\text{Bayes}}_{M0,k} - \Delta^{\text{Bayes}}_{M2,k} = \text{E}\left[\log g(\tilde{X}) \mid t = 1\right] - \text{E}\left[\log g(\tilde{X}) \mid t = 0\right].$$",
}
WIDTHS = {"| Concept, features |": [19, 16, 16, 16, 9, 12, 12, 13], "| Features |": [10, 32, 6, 10, 12, 19, 11]}   # relative column widths, by first header cell
SUPP_WIDTHS = {"| Features, selected concept |": [11, 9, 15, 9, 8, 9, 9, 9, 9],
               "| Selected concept, features |": [18, 6, 9, 23, 8, 10, 11, 15],
               "| Features | Concept | Calibrated M0 contrast |": [9, 11, 12, 12, 12, 16, 14, 14],
               "| Concept | Recorded positives, lower / upper tertile |": [15, 10, 13, 10, 8, 14, 15, 15],
               "| Features | Concept | Original learners, Δ_M0 / Δ_M2: all test": [8, 12, 16, 10, 10, 9, 11, 11, 9],
               "| Disease risk built from | Features | Estimate of *q* | Scenario |": [55, 45, 55, 47, 42, 44, 44, 44, 44, 38, 42]}
FIGS = {"1": "fig1_mechanism.png", "2": "fig2_dose_and_gap.png", "S1": "figS1_phase_diagram.png", "S2": "figS2_learner_families.png",
        "S3": "figS3_finetune.png", "S4": "figS4_lemma1_plane.png", "S5": "figS5_logit_benchmark.png"}
DOCS = {"paper": ("paper.md", "paper.docx", True), "supplementary": ("supplementary.md", "supplementary.docx", False)}

# a subscript follows an italic letter (*a*), a Greek letter, ĝ, Ĝ, â, E, P, OR or RR; a hat or bar may follow the letter
HAT = "[\u0300-\u036f]?"
SUB = re.compile(r"(\*[A-Za-z]" + HAT + r"\*|[ΓΔΛΣψπκμτσθλβρ]" + HAT + r"|(?<![A-Za-z0-9_])[EP]|[ĝĜâ]|OR|RR)_(\{[^}]*\}|[A-Za-z0-9ηωξφ≥]+)")
# plain-text symbols that need italics and a subscript
PLAIN = [(re.compile(r"\*a\*_k\^Z"), "*a*~k~^Z^"), (re.compile(r"Δ̂\*_m\b"), "Δ̂\\*~m~"), (re.compile(r"\*z\*_k,i"), "*z*~k,i~"), (re.compile(r"([πρ])_η,i"), r"\1~η,i~"), (re.compile(r"τ²_site"), "τ²~site~"), (re.compile(r"π\^G"), "π^G^"), (re.compile(r"π\^d(?=\()"), "π^*d*^"), (re.compile(r"ψ\^ε(?!\^)"), "ψ^ε^"),
         (re.compile(r"θ\*_m\b"), "θ\\*~m~"), (re.compile(r"(?<![\w*`])s_(low|high)\b"), r"*s*~\1~"),
         (re.compile(r"(?<![\w*`])z_k\b"), "*z*~k~"), (re.compile(r"(?<![\w*`])Q_\{([^}]*)\}"), r"*Q*~\1~"),
         (re.compile(r"(?<![\w*`])Q_a\b"), "*Q*~a~")]


def sub_text(body):
    body = body.strip("{}").replace("\\|", "|")
    return body.replace("\\", "\\\\").replace(" ", "\\ ").replace("|", "\\|")


def auto_widths(rows):
    """Relative widths from the longest cell text of each column, capped so that no column dominates."""
    cols = [[c.strip() for c in re.split(r"(?<!\\)\|", r.strip().strip("|"))] for r in rows]
    n = max(len(c) for c in cols)
    size, word = [0] * n, [0] * n
    for r in cols:
        for i, c in enumerate(r):
            c = re.sub(r"[*`\\]", "", c)
            size[i] = max(size[i], min(len(c), 40))
            word[i] = max([word[i]] + [len(x) for x in c.split()])
    floor = [max(word[i] + 2, 5) for i in range(n)]            # never narrower than the longest word
    budget = 96 - 2.5 * n                                     # 9-point characters per line, less cell padding
    extra = [max(0, 0.6 * size[i] - floor[i]) for i in range(n)]
    room = max(0, budget - sum(floor))
    tot = sum(extra) or 1
    return [round(floor[i] + room * extra[i] / tot) for i in range(n)]


def widths(sep, w):
    cells = sep.strip().strip("|").split("|")
    assert len(w) == len(cells), (len(w), len(cells))
    out = []
    for c, n in zip(cells, w):
        c = c.strip()
        out.append((":" if c.startswith(":") else "") + "-" * (2 * n) + (":" if c.endswith(":") else ""))
    return "| " + " | ".join(out) + " |"


def math_segment(s):
    s = s.replace("π_t^d", "π~t~^d^")
    s = re.sub(r"Δ\^Bayes_(\{[^}]*\}|[A-Za-z0-9]+)", lambda x: f"Δ^Bayes^~{sub_text(x.group(1))}~", s)
    s = re.sub(r"Δ\^Bayes(?!\^)", "Δ^Bayes^", s)
    s = re.sub(r"\*T\*\^⋆_(\{[^}]*\}|[A-Za-z0-9]+)", lambda x: f"*T*^⋆^~{sub_text(x.group(1))}~", s)
    s = re.sub(r"\*T\*\^⋆(?!\^)", "*T*^⋆^", s)
    s = s.replace("*s*_b^⋆", "*s*^⋆^~b~")
    s = re.sub(r"(ψ[\u0300-\u036f]?)_(\{[^}]*\}|[A-Za-z0-9]+)\^ε", lambda x: f"{x.group(1)}~{sub_text(x.group(2))}~^ε^", s)
    s = s.replace("clip_ε", "clip~ε~")
    s = re.sub(r"(?:\*s\*|(?<![\w*])s)∗", "*s*^\\*^", s)
    s = s.replace("*ŝ*∗", "*ŝ*^\\*^").replace("*ŝ*₉₅", "*ŝ*~95~")
    for pat, rep in PLAIN:
        s = pat.sub(rep, s)
    return SUB.sub(lambda x: f"{x.group(1)}~{sub_text(x.group(2))}~", s)


def convert(md, fixed_widths=True):
    out = []
    lines = md.split("\n")
    if fixed_widths:                       # the paper: every display equation must be found, or the build stops
        missing = [k for k in DISPLAY if k not in {x.strip() for x in lines}]
        assert not missing, f"display equations not found in the markdown: {missing}"
    for k, line in enumerate(lines):
        if re.match(r"^\|\s*:?-{3,}", line):
            w = next(v for h, v in WIDTHS.items() if lines[k - 1].startswith(h)) if fixed_widths else None
            if not fixed_widths:
                j = k + 1
                while j < len(lines) and lines[j].startswith("|"):
                    j += 1
                w = next((v for h, v in SUPP_WIDTHS.items() if lines[k - 1].startswith(h)), None) or auto_widths([lines[k - 1]] + lines[k + 1:j])
            out.append(widths(line, w))
            continue
        if fixed_widths and line.startswith("|"):          # an interval never breaks inside its brackets
            line = re.sub(r"\[[^\[\]|]{1,14}, [^\[\]|]{1,10}\]", lambda b: b.group(0).replace(", ", ",\u00a0"), line)
        if line.strip() in DISPLAY:
            out.append(DISPLAY[line.strip()])
            continue
        m = re.match(r"^\*\*Fig\. (S?\d)\.\*\*", line)
        if m:
            out.append(f"![](figures/{FIGS[m.group(1)]}){{width=6.2in}}\n")
        if not line.startswith("#"):
            parts = line.split("`")                      # leave code spans such as file names untouched
            line = "`".join(math_segment(p) if i % 2 == 0 else p for i, p in enumerate(parts))
        out.append(line)
    return "\n".join(out)


def reference_doc(path):
    src = path + ".src"
    subprocess.run(["pandoc", "-o", src, "--print-default-data-file", "reference.docx"], check=True)
    with zipfile.ZipFile(src) as zin, zipfile.ZipFile(path, "w", zipfile.ZIP_DEFLATED) as zout:
        for item in zin.infolist():
            data = zin.read(item.filename)
            if item.filename == "word/styles.xml":
                x = data.decode("utf-8")
                x = re.sub(r'<w:rFonts [^>]*/>', '<w:rFonts w:ascii="Times New Roman" w:hAnsi="Times New Roman" w:eastAsia="Times New Roman" w:cs="Times New Roman"/>', x)
                x = re.sub(r'<w:color [^>]*w:themeColor="(?:accent1|text1)"[^>]*/>', '<w:color w:val="000000"/>', x)
                x = x.replace("</w:styles>", '<w:style w:type="paragraph" w:customStyle="1" w:styleId="TableText"><w:name w:val="Table Text"/>'
                              '<w:basedOn w:val="Compact"/><w:qFormat/><w:pPr><w:spacing w:before="20" w:after="20"/></w:pPr>'
                              '<w:rPr><w:sz w:val="18"/><w:szCs w:val="18"/></w:rPr></w:style></w:styles>')
                x = x.replace("<w:sz w:val=\"24\"/>", "<w:sz w:val=\"22\"/>")
                x = re.sub(r'(<w:style [^>]*w:styleId="VerbatimChar"[^>]*>.*?<w:rPr>).*?(</w:rPr>)',
                           r'\1<w:rFonts w:ascii="Courier New" w:hAnsi="Courier New" w:cs="Courier New"/><w:sz w:val="18"/><w:szCs w:val="18"/>\2', x, count=1, flags=re.S)
                x = re.sub(r"<w:tblCellMar>.*?</w:tblCellMar>", lambda m: m.group(0).replace('"108"', '"57"'), x, count=1, flags=re.S)
                # bordered tables
                x = re.sub(r'(<w:style w:[^>]*w:styleId="Table"[^>]*>.*?<w:tblPr>.*?<w:tblInd [^>]*/>)',
                           r'\1<w:tblBorders><w:top w:val="single" w:sz="4" w:space="0" w:color="000000"/><w:left w:val="single" w:sz="4" w:space="0" w:color="000000"/>'
                           r'<w:bottom w:val="single" w:sz="4" w:space="0" w:color="000000"/><w:right w:val="single" w:sz="4" w:space="0" w:color="000000"/>'
                           r'<w:insideH w:val="single" w:sz="4" w:space="0" w:color="000000"/><w:insideV w:val="single" w:sz="4" w:space="0" w:color="000000"/></w:tblBorders>',
                           x, count=1, flags=re.S)
                data = x.encode("utf-8")
            if item.filename == "word/theme/theme1.xml":
                data = re.sub(rb'typeface="Aptos[^"]*"', b'typeface="Times New Roman"', data)
            if item.filename == "word/document.xml":
                x = data.decode("utf-8")   # A4 with 2.5 cm margins
                x = re.sub(r"<w:pg(?:Sz|Mar)[^>]*/>", "", x)
                assert x.count("</w:sectPr>") == 1
                x = x.replace("</w:sectPr>", '<w:pgSz w:w="11906" w:h="16838"/><w:pgMar w:top="1418" w:right="1418" w:bottom="1418" w:left="1418" '
                              'w:header="709" w:footer="709" w:gutter="0"/></w:sectPr>')
                data = x.encode("utf-8")
            zout.writestr(item, data)
    os.remove(src)


def build(name):
    src_md, out_name, fixed = DOCS[name]
    md = convert(open(os.path.join(HERE, src_md), encoding="utf-8").read(), fixed)
    tmp = tempfile.mkdtemp()
    src = os.path.join(tmp, "doc.md")
    open(src, "w", encoding="utf-8").write(md)
    ref = os.path.join(tmp, "reference.docx")
    reference_doc(ref)
    out = os.path.join(HERE, out_name)
    subprocess.run(["pandoc", src, "-f", "markdown+pipe_tables+subscript+superscript+tex_math_dollars", "-t", "docx",
                    "--reference-doc", ref, "--shift-heading-level-by=-1", "--resource-path", HERE, "-o", out], check=True)
    shutil.rmtree(tmp)
    table_text(out)
    with zipfile.ZipFile(out) as z:
        assert re.search(r'<w:pgSz[^>]*"16838"[^>]*"11906"|<w:pgSz[^>]*"11906"[^>]*"16838"', z.read("word/document.xml").decode("utf-8")), "page size is not A4"
    print("built", out)


def keep_next(m):
    p = m.group(0)
    if "<w:pPr>" not in p:
        return p.replace("<w:p>", "<w:p><w:pPr><w:keepNext /></w:pPr>", 1)
    return p if "<w:keepNext" in p else re.sub(r"<w:pPr>(\s*<w:pStyle [^>]*/>)?", lambda k: k.group(0) + "<w:keepNext />", p, count=1)


def layout_table(m):
    t = m.group(0).replace('<w:pStyle w:val="Compact" />', '<w:pStyle w:val="TableText" />')
    rows = re.findall(r"<w:tr>.*?</w:tr>", t, flags=re.S); out = []
    for i, r in enumerate(rows):
        n = r.replace("<w:trPr>", "<w:trPr><w:cantSplit />", 1) if "<w:trPr>" in r else r.replace("<w:tr>", "<w:tr><w:trPr><w:cantSplit /></w:trPr>", 1)
        if len(rows) <= 12 and len(re.sub(r"<[^>]+>", "", t)) < 1800 and i < len(rows) - 1:      # a short table stays on one page
            n = re.sub(r"<w:p>.*?</w:p>", keep_next, n, flags=re.S)
        out.append(n)
    it = iter(out)
    return re.sub(r"<w:tr>.*?</w:tr>", lambda _: next(it), t, flags=re.S)


def table_text(path):
    """Use the 9-point Table Text style inside tables, keep rows whole, and keep captions and short tables on one page."""
    tmp = path + ".tmp"
    with zipfile.ZipFile(path) as zin, zipfile.ZipFile(tmp, "w", zipfile.ZIP_DEFLATED) as zout:
        for item in zin.infolist():
            data = zin.read(item.filename)
            if item.filename == "[Content_Types].xml" and b'Extension="png"' not in data:
                data = data.replace(b"<Types ", b"<Types ", 1).replace(b">", b'><Default Extension="png" ContentType="image/png"/>', 1) \
                    if data.startswith(b"<Types") else data.replace(b"<Default ", b'<Default Extension="png" ContentType="image/png"/><Default ', 1)
            if item.filename == "word/document.xml":
                x = data.decode("utf-8")
                x = x.replace('<m:nor /><m:sty m:val="p" />', "<m:nor />")      # nor and sty are alternatives in OMML
                x = re.sub(r"<w:tbl>.*?</w:tbl>", layout_table, x, flags=re.S)
                x = re.sub(r"<w:p>(?:(?!</w:p>).)*?</w:p>(?=\s*<w:tbl>)", keep_next, x, flags=re.S)          # the caption above a table
                x = re.sub(r"<w:p>(?:(?!</w:p>).)*?<w:drawing>.*?</w:p>", keep_next, x, flags=re.S)           # a figure above its caption
                data = x.encode("utf-8")
            zout.writestr(item, data)
    os.replace(tmp, path)


if __name__ == "__main__":
    import sys
    which = sys.argv[1] if len(sys.argv) > 1 else "all"
    for name in (DOCS if which == "all" else [which]):
        build(name)
