"""Small python-pptx helpers for the presentation deck (16:9, Japanese + Latin fonts)."""
from __future__ import annotations

from pathlib import Path

from lxml import etree
from PIL import Image
from pptx import Presentation
from pptx.dml.color import RGBColor
from pptx.enum.shapes import MSO_SHAPE
from pptx.enum.text import MSO_ANCHOR, PP_ALIGN
from pptx.oxml.ns import qn
from pptx.util import Emu, Inches, Pt

NAVY = RGBColor(0x12, 0x2B, 0x4A)
ACCENT = RGBColor(0xC0, 0x39, 0x2B)
GREY = RGBColor(0x59, 0x59, 0x59)
LIGHT = RGBColor(0xF2, 0xF4, 0xF7)
BLACK = RGBColor(0x1A, 0x1A, 0x1A)
WHITE = RGBColor(0xFF, 0xFF, 0xFF)
LATIN, EA = "Segoe UI", "Meiryo UI"
W, H = Inches(13.333), Inches(7.5)


def new_deck() -> Presentation:
    prs = Presentation()
    prs.slide_width, prs.slide_height = W, H
    return prs


def _style(run, size, bold=False, color=BLACK, italic=False):
    f = run.font
    f.size, f.bold, f.italic, f.name = Pt(size), bold, italic, LATIN
    f.color.rgb = color
    rPr = run._r.get_or_add_rPr()
    rPr.set("lang", "ja-JP")       # Japanese line-breaking rules (no line starting with 、。）etc.)
    rPr.set("altLang", "en-US")
    for tag in ("a:ea", "a:cs"):
        el = rPr.find(qn(tag))
        if el is None:
            el = etree.SubElement(rPr, qn(tag))
        el.set("typeface", EA)


def textbox(slide, x, y, w, h, paras, size=14, color=BLACK, bold=False, align=PP_ALIGN.LEFT, anchor=MSO_ANCHOR.TOP,
            line_spacing=1.12, space_after=4):
    """paras: list of str | (str, dict) | list of (text, dict) runs. dict keys: size, bold, color, italic, bullet, level."""
    tb = slide.shapes.add_textbox(Inches(x), Inches(y), Inches(w), Inches(h))
    tf = tb.text_frame
    tf.word_wrap = True
    tf.vertical_anchor = anchor
    tf.margin_left = tf.margin_right = Inches(0.05)
    tf.margin_top = tf.margin_bottom = Inches(0.03)
    first = True
    for p in paras:
        para = tf.paragraphs[0] if first else tf.add_paragraph()
        first = False
        opts = {}
        if isinstance(p, tuple):
            p, opts = p
        runs = p if isinstance(p, list) else [(p, {})]
        para.alignment = align
        para.line_spacing = line_spacing
        para.space_after = Pt(opts.get("space_after", space_after))
        lvl = opts.get("level", 0)
        bullet = opts.get("bullet")
        for i, (t, ro) in enumerate(runs):
            if i == 0 and bullet:
                t = ("　" * lvl) + bullet + " " + t
            r = para.add_run()
            r.text = t
            _style(r, ro.get("size", opts.get("size", size)), ro.get("bold", opts.get("bold", bold)),
                   ro.get("color", opts.get("color", color)), ro.get("italic", False))
    return tb


def rect(slide, x, y, w, h, fill=LIGHT, line=None):
    s = slide.shapes.add_shape(MSO_SHAPE.RECTANGLE, Inches(x), Inches(y), Inches(w), Inches(h))
    s.fill.solid()
    s.fill.fore_color.rgb = fill
    if line is None:
        s.line.fill.background()
    else:
        s.line.color.rgb = line
    s.shadow.inherit = False
    return s


def picture(slide, path, x, y, w=None, h=None):
    """Place an image inside the box (x, y, w, h) keeping the aspect ratio (centred)."""
    path = Path(path)
    with Image.open(path) as im:
        iw, ih = im.size
    ar = iw / ih
    if w is not None and h is not None:
        if w / h > ar:
            nw, nh = h * ar, h
        else:
            nw, nh = w, w / ar
        x, y = x + (w - nw) / 2, y + (h - nh) / 2
    elif w is not None:
        nw, nh = w, w / ar
    else:
        nw, nh = h * ar, h
    return slide.shapes.add_picture(str(path), Inches(x), Inches(y), Inches(nw), Inches(nh))


def base_slide(prs, title, subtitle=None, page=None, section=None):
    s = prs.slides.add_slide(prs.slide_layouts[6])
    rect(s, 0, 0, 13.333, 0.09, fill=NAVY)
    textbox(s, 0.45, 0.22, 12.4, 0.75, [title], size=23, bold=True, color=NAVY, anchor=MSO_ANCHOR.MIDDLE)
    if subtitle:
        textbox(s, 0.47, 0.93, 12.4, 0.4, [subtitle], size=12.5, color=GREY)
    if section:
        textbox(s, 0.45, 7.08, 8, 0.3, [section], size=9, color=GREY)
    if page is not None:
        textbox(s, 12.2, 7.08, 0.8, 0.3, [str(page)], size=10, color=GREY, align=PP_ALIGN.RIGHT)
    return s


def bullets(slide, x, y, w, h, items, size=13.5, color=BLACK):
    """items: list of str or (str, level) or (list-of-runs, level)."""
    paras = []
    for it in items:
        lvl = 0
        if isinstance(it, tuple) and len(it) == 2 and isinstance(it[1], int):
            it, lvl = it
        paras.append((it, dict(bullet="•" if lvl == 0 else "–", level=lvl, size=size - (1 if lvl else 0), space_after=5 if lvl == 0 else 2)))
    return textbox(slide, x, y, w, h, paras, size=size, color=color)


def table(slide, x, y, w, h, rows, col_widths=None, font=10.5, header_fill=NAVY):
    nrow, ncol = len(rows), len(rows[0])
    gt = slide.shapes.add_table(nrow, ncol, Inches(x), Inches(y), Inches(w), Inches(h))
    t = gt.table
    tblPr = gt._element.graphic.graphicData.tbl.tblPr
    style = tblPr.find(qn("a:tableStyleId"))
    if style is not None:
        style.text = "{5940675A-B579-460E-94D1-54222C63F5DA}"   # "No Style, Table Grid"
    if col_widths:
        tot = sum(col_widths)
        for j, cw in enumerate(col_widths):
            t.columns[j].width = Emu(int(Inches(w) * cw / tot))
    for i, row in enumerate(rows):
        t.rows[i].height = Emu(int(Inches(h) / nrow))
        for j, val in enumerate(row):
            c = t.cell(i, j)
            c.margin_left = c.margin_right = Inches(0.06)
            c.margin_top = c.margin_bottom = Inches(0.02)
            c.vertical_anchor = MSO_ANCHOR.MIDDLE
            tf = c.text_frame
            tf.word_wrap = True
            r = tf.paragraphs[0].add_run()
            r.text = str(val)
            _style(r, font, bold=(i == 0), color=WHITE if i == 0 else BLACK)
            c.fill.solid()
            c.fill.fore_color.rgb = header_fill if i == 0 else (LIGHT if i % 2 == 0 else WHITE)
    return gt


def notes(slide, text):
    slide.notes_slide.notes_text_frame.text = text
