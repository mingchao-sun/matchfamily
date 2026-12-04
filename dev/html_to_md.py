"""Converts dev/docs_html/<lang>/<analysis>.html to docs/<lang>/<analysis>.md (and writes docs/README.md).
Run from the module folder after dev/make_docs.R:  python dev/html_to_md.py
"""
import os, re, html
from html.parser import HTMLParser

os.chdir(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))

SUP = str.maketrans("0123456789+-=()n", "⁰¹²³⁴⁵⁶⁷⁸⁹⁺⁻⁼⁽⁾ⁿ")
SUB = str.maketrans("0123456789+-=()", "₀₁₂₃₄₅₆₇₈₉₊₋₌₍₎")


class Conv(HTMLParser):
    def __init__(self, heads):
        super().__init__(convert_charrefs=True)
        self.heads = heads
        self.out = []; self.stack = []; self.table = None; self.row = None; self.cell = None; self.cells_buf = None

    def w(self, s):
        if self.cell is not None: self.cell.append(s)
        else: self.out.append(s)

    def handle_starttag(self, tag, attrs):
        if tag in ("h2", "h3", "h4"): self.out.append("\n\n" + self.heads[tag])
        elif tag == "p": self.out.append("\n\n")
        elif tag == "ul": self.out.append("\n")
        elif tag == "li": self.out.append("\n- ")
        elif tag in ("b", "strong"): self.w("**")
        elif tag in ("i", "em"): self.w("*")
        elif tag == "code": self.w("`")
        elif tag in ("sup", "sub"): self.stack.append((tag, len(self.out) if self.cell is None else len(self.cell)))
        elif tag == "table": self.table = []
        elif tag == "tr": self.row = []
        elif tag in ("td", "th"): self.cell = []

    def handle_endtag(self, tag):
        if tag in ("h2", "h3", "h4"): self.out.append("\n")
        elif tag in ("b", "strong"): self.w("**")
        elif tag in ("i", "em"): self.w("*")
        elif tag == "code": self.w("`")
        elif tag in ("sup", "sub"):
            t, pos = self.stack.pop()
            buf = self.out if self.cell is None else self.cell
            txt = "".join(buf[pos:]); del buf[pos:]
            tbl = (SUP if t == "sup" else SUB)
            conv = txt.translate(tbl)
            ok = all(ch in "0123456789+-=()n" for ch in txt) if t == "sup" else all(ch in "0123456789+-=()" for ch in txt)
            buf.append(conv if ok else ("^" if t == "sup" else "_") + "{" + txt + "}")
        elif tag in ("td", "th"):
            self.row.append("".join(self.cell).strip().replace("|", "\\|")); self.cell = None
        elif tag == "tr":
            self.table.append(self.row); self.row = None
        elif tag == "table":
            rows = self.table; self.table = None
            if rows:
                w = max(len(r) for r in rows)
                lines = ["| " + " | ".join(rows[0] + [""] * (w - len(rows[0]))) + " |", "|" + "---|" * w]
                for r in rows[1:]: lines.append("| " + " | ".join(r + [""] * (w - len(r))) + " |")
                self.out.append("\n\n" + "\n".join(lines) + "\n")

    def handle_data(self, data):
        self.w(data)


GUIDE_HEADS = {"h2": "## ", "h3": "# ", "h4": "## "}
NOTES_HEADS = {"h2": "## ", "h3": "### ", "h4": "#### "}


def convert(src, heads):
    c = Conv(heads); c.feed(src)
    text = "".join(c.out)
    text = re.sub(r"\n{3,}", "\n\n", text).strip() + "\n"
    return text


import json, yaml

KEYS = ["psmodel", "balance", "wtest", "nnmatch", "ebal", "matchcmp", "sensobs"]
ana = {a["name"]: a for a in yaml.safe_load(open("jamovi/0000.yaml", encoding="utf-8"))["analyses"]}
tr = json.load(open("dev/docs_tr.json", encoding="utf-8"))
LANGS = (("en", "English"), ("ja", "日本語"), ("zh", "中文"))
INDEX = {
    "en": ("Documentation", "Data and setup guides and method notes of the analyses (jamovi menu: Matching). Each page starts with the sample data and the expected results, then explains the options and the method.",
           "Other languages", "Method notes"),
    "ja": ("ドキュメント", "各分析のデータと設定のガイド、および手法の説明（jamovi メニュー：Matching）。各ページは、サンプルデータと期待される結果から始まり、オプションと手法を説明します。",
           "他の言語", "手法の説明"),
    "zh": ("文档", "各分析的数据与设置指南和方法说明（jamovi 菜单：Matching）。每页先给出示例数据与预期结果，再说明选项与方法。", "其他语言", "方法说明"),
}

for lang, _ in LANGS:
    os.makedirs("docs/" + lang, exist_ok=True)
    titles = {}
    for key in KEYS:
        g = open("dev/docs_html/%s/%s.guide.html" % (lang, key), encoding="utf-8").read()
        n = open("dev/docs_html/%s/%s.notes.html" % (lang, key), encoding="utf-8").read()
        md = convert(g, GUIDE_HEADS) + "\n" + convert(n, NOTES_HEADS)
        title = ana[key]["title"] if lang == "en" else tr[lang].get(ana[key]["title"], ana[key]["title"])
        titles[key] = title
        open("docs/%s/%s.md" % (lang, key), "w", encoding="utf-8", newline="\n").write(md)
    h, intro, other, _m = INDEX[lang]
    lines = ["# matchfamily: " + h, "", intro, ""]
    for key in KEYS: lines.append("- [%s](%s.md)" % (titles[key], key))
    lines += ["", "%s: %s" % (other, " | ".join("[%s](../%s/README.md)" % (n, l) for l, n in LANGS if l != lang)), ""]
    open("docs/%s/README.md" % lang, "w", encoding="utf-8", newline="\n").write("\n".join(lines))
print("docs written")
