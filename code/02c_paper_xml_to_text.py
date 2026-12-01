#!/usr/bin/env python3
"""Convert the locally stored PMC JATS XML of the SenCat paper into a plain-text file
(section titles + paragraphs + figure/table captions) for reading. Stdlib only.

Usage: python3 02c_paper_xml_to_text.py <PMC13267859.efetch.xml> <out.text.md>   (called by 02b_fetch_paper_pmc.sh)
"""
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

src = Path(sys.argv[1])
dst = Path(sys.argv[2])
root = ET.parse(src).getroot()


def text(el):
    return " ".join("".join(el.itertext()).split())


out = []
art = root.find(".//article")
if art is None:
    art = root
t = art.find(".//article-title")
out.append("# " + (text(t) if t is not None else "?"))
for ab in art.findall(".//abstract"):
    out.append("\n## ABSTRACT (" + (ab.get("abstract-type") or "main") + ")")
    out.append(text(ab))


def walk(sec, depth):
    title = sec.find("title")
    out.append("\n" + "#" * min(depth, 5) + " " + (text(title) if title is not None else "(untitled)"))
    for child in sec:
        if child.tag == "p":
            out.append(text(child))
        elif child.tag == "sec":
            walk(child, depth + 1)
        elif child.tag in ("fig", "table-wrap"):
            lab = child.find("label")
            cap = child.find("caption")
            out.append("[%s] %s" % (text(lab) if lab is not None else child.tag, text(cap) if cap is not None else ""))
        elif child.tag in ("list",):
            for li in child.findall(".//list-item"):
                out.append("- " + text(li))


body = art.find(".//body")
if body is not None:
    for child in body:
        if child.tag == "sec":
            walk(child, 2)
        elif child.tag == "p":
            out.append(text(child))
for fig in art.findall(".//floats-group//fig") + art.findall(".//floats-group//table-wrap"):
    lab = fig.find("label")
    cap = fig.find("caption")
    out.append("\n[%s] %s" % (text(lab) if lab is not None else fig.tag, text(cap) if cap is not None else ""))
out.append("\n## SUPPLEMENTARY / MEDIA")
for m in art.findall(".//supplementary-material"):
    med = m.find("media")
    out.append(text(m)[:400] + " | " + str(dict(med.attrib) if med is not None else {}))
dst.write_text("\n".join(out), encoding="utf-8")
print("sections:", sum(1 for line in out if line.startswith("\n#")), "chars:", sum(len(line) for line in out))
