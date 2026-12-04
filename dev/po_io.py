"""Reads and writes the gettext catalogues of the module (jamovi/i18n/ja.po, zh_Hans.po).

An entry is a dict {refs: [...], msgid: str, msgstr: str}; the header block is kept as it is.
"""
import re


def _unq(s):
    out, i = [], 0
    while i < len(s):
        c = s[i]
        if c == "\\" and i + 1 < len(s):
            n = s[i + 1]
            out.append({"n": "\n", "t": "\t", '"': '"', "\\": "\\"}.get(n, n))
            i += 2
        else:
            out.append(c)
            i += 1
    return "".join(out)


def _q(s):
    return '"' + s.replace("\\", "\\\\").replace('"', '\\"').replace("\n", "\\n") + '"'


def read(path):
    text = open(path, encoding="utf-8").read().replace("\r\n", "\n")
    head_end = text.index("\n\n")
    header = text[:head_end]
    entries = []
    for block in text[head_end + 2:].split("\n\n"):
        block = block.strip("\n")
        if not block:
            continue
        refs, mid, mstr, cur = [], [], [], None
        for ln in block.split("\n"):
            if ln.startswith("#:"):
                refs.append(ln[2:].strip())
            elif ln.startswith("msgid "):
                cur = mid; cur.append(_unq(ln[7:-1]))
            elif ln.startswith("msgstr "):
                cur = mstr; cur.append(_unq(ln[8:-1]))
            elif ln.startswith('"') and cur is not None:
                cur.append(_unq(ln[1:-1]))
        entries.append({"refs": refs, "msgid": "".join(mid), "msgstr": "".join(mstr)})
    return header, entries


def write(path, header, entries):
    parts = [header]
    for e in entries:
        lines = ["#: " + r for r in e["refs"]]
        lines.append("msgid " + _q(e["msgid"]))
        lines.append("msgstr " + _q(e["msgstr"]))
        parts.append("\n".join(lines))
    with open(path, "w", encoding="utf-8", newline="\n") as f:
        f.write("\n\n".join(parts) + "\n")


if __name__ == "__main__":
    import sys
    for p in sys.argv[1:]:
        h, es = read(p)
        print(p, len(es), "entries;", sum(1 for e in es if not e["msgstr"]), "untranslated")
