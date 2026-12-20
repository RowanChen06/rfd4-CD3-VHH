import docx
from docx.shared import Pt, RGBColor
from docx.oxml.ns import qn
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement

P = r"D:\OO\H200\CD3-VHH\reports\CD3-VHH_作业手册_v1.docx"
d = docx.Document(P)

def set_font(style, latin="Calibri", ea="微软雅黑", size=None, bold=None):
    f = style.font
    f.name = latin
    if size: f.size = Pt(size)
    if bold is not None: f.bold = bold
    rpr = style.element.get_or_add_rPr()
    rfonts = rpr.find(qn("w:rFonts"))
    if rfonts is None:
        rfonts = OxmlElement("w:rFonts"); rpr.append(rfonts)
    rfonts.set(qn("w:ascii"), latin); rfonts.set(qn("w:hAnsi"), latin)
    rfonts.set(qn("w:eastAsia"), ea)

set_font(d.styles["Normal"], size=10.5)
for name, size in (("Heading 1", 17), ("Heading 2", 14), ("Heading 3", 12)):
    try:
        set_font(d.styles[name], size=size, bold=True)
        d.styles[name].font.color.rgb = RGBColor(0x1A, 0x36, 0x5D)
    except KeyError:
        pass
for name in ("Image Caption", "Captioned Figure"):
    try:
        set_font(d.styles[name], size=9)
        d.styles[name].font.color.rgb = RGBColor(0x4A, 0x55, 0x68)
    except KeyError:
        pass

for name in ("Verbatim Char", "Source Code", "Verbatim"):
    try:
        set_font(d.styles[name], size=8.5)
    except KeyError:
        pass

def add_page_field(par):
    run = par.add_run()
    fld = OxmlElement("w:fldSimple")
    fld.set(qn("w:instr"), "PAGE")
    r = OxmlElement("w:r"); t = OxmlElement("w:t"); t.text = "1"
    r.append(t); fld.append(r); run._r.addnext(fld)

for sec in d.sections:
    footer = sec.footer
    p = footer.paragraphs[0] if footer.paragraphs else footer.add_paragraph()
    p.text = ""
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    r = p.add_run("CD3-VHH · RFD4-Proteina 作业手册 ｜ 第 ")
    r.font.size = Pt(8); r.font.color.rgb = RGBColor(0x71, 0x80, 0x96)
    add_page_field(p)
    r2 = p.add_run(" 页")
    r2.font.size = Pt(8); r2.font.color.rgb = RGBColor(0x71, 0x80, 0x96)

d.save(P)
d2 = docx.Document(P)
print("ok", len(d2.tables), len(d2.inline_shapes))
print(d2.sections[0].footer.paragraphs[0].text)
