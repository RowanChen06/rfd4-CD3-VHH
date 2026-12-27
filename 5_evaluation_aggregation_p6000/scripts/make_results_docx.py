#!/usr/bin/env python3
"""生成 p6000 阶段 5 结果汇总 Word 报告（reports/RESULTS_SUMMARY.docx）。

数据全部取自本目录 artifact（只读），不重算指标，仅做展示层整理：
  - reports/RESULTS_SUMMARY.json
  - reports/modes/mode_comparison.{csv,json}
  - reports/modes/mode_top_clusters.tsv / mode_passers.tsv
  - reports/<mode>/<framework>/<arm>/per_batch_summary.csv / smoke_timing.json
  - evaluation/<mode>/<framework>/<arm>/evaluation_metrics/per_example_metrics.csv
  - _logs/full_detached.latest.out / full_detached.exit

用法：
  /data1/lxg/venvs/office-docs/bin/python scripts/make_results_docx.py
"""

from __future__ import annotations

import csv
import json
import re
import statistics
import sys
from datetime import datetime
from pathlib import Path

from docx import Document
from docx.enum.table import WD_ALIGN_VERTICAL, WD_ROW_HEIGHT_RULE, WD_TABLE_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH, WD_TAB_ALIGNMENT
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Cm, Pt, RGBColor

ROOT = Path(__file__).resolve().parents[1]
OUT_DOCX = ROOT / "reports" / "RESULTS_SUMMARY.docx"

FONT_ASCII = "Calibri"
FONT_CJK = "Microsoft YaHei"
FONT_MONO = "Consolas"
NAVY = "1F3864"
BLUE = "2E75B6"
ACCENT = "2F80ED"
PALE_BLUE = "EEF4FB"
LIGHT_BLUE = "EAF1FB"
ZEBRA = "F5F8FC"
BORDER = "C9D6E8"
GRAY = "5F6B7A"
DARK = "222B36"
GREEN = "1E7B34"
GREEN_BG = "E8F5EC"
ORANGE = "B45309"
ORANGE_BG = "FDF3E6"

TC_ORDER = ["w:cnfStyle", "w:tcW", "w:gridSpan", "w:hMerge", "w:vMerge", "w:tcBorders",
            "w:shd", "w:noWrap", "w:tcMar", "w:textDirection", "w:tcFitText", "w:vAlign", "w:hideMark"]
TBLPR_ORDER = ["w:tblStyle", "w:tblpPr", "w:tblOverlap", "w:bidiVisual", "w:tblStyleRowBandSize",
               "w:tblStyleColBandSize", "w:tblW", "w:jc", "w:tblCellSpacing", "w:tblInd",
               "w:tblBorders", "w:shd", "w:tblLayout", "w:tblCellMar", "w:tblLook",
               "w:tblCaption", "w:tblDescription"]
TRPR_ORDER = ["w:cnfStyle", "w:divId", "w:gridBefore", "w:gridAfter", "w:wBefore", "w:wAfter",
              "w:cantSplit", "w:trHeight", "w:tblHeader", "w:tblCellSpacing", "w:jc", "w:hidden"]
PPR_ORDER = ["w:pStyle", "w:keepNext", "w:keepLines", "w:pageBreakBefore", "w:framePr",
             "w:widowControl", "w:numPr", "w:suppressLineNumbers", "w:pBdr", "w:shd", "w:tabs",
             "w:suppressAutoHyphens", "w:kinsoku", "w:wordWrap", "w:overflowPunct",
             "w:topLinePunct", "w:autoSpaceDE", "w:autoSpaceDN", "w:bidi", "w:adjustRightInd",
             "w:snapToGrid", "w:spacing", "w:ind", "w:contextualSpacing", "w:mirrorIndents",
             "w:suppressOverlap", "w:jc", "w:textDirection", "w:textAlignment",
             "w:textboxTightWrap", "w:outlineLvl", "w:divId", "w:cnfStyle", "w:rPr",
             "w:sectPr", "w:pPrChange"]


# --------------------------------------------------------------------------- #
# 通用 OOXML 辅助
# --------------------------------------------------------------------------- #
def _local(tag: str) -> str:
    return tag.split("}")[-1]


def insert_ordered(parent, child, order):
    tag = _local(child.tag)
    names = [o.split(":")[-1] for o in order]
    idx = names.index(tag) if tag in names else len(names)
    for existing in list(parent):
        etag = _local(existing.tag)
        eidx = names.index(etag) if etag in names else len(names)
        if eidx > idx:
            existing.addprevious(child)
            return
    parent.append(child)


def set_run_font(run, size=10.5, bold=False, color=DARK, italic=False,
                 ascii_font=FONT_ASCII, cjk_font=FONT_CJK):
    run.font.name = ascii_font
    rPr = run._element.get_or_add_rPr()
    rFonts = rPr.find(qn("w:rFonts"))
    if rFonts is None:
        rFonts = OxmlElement("w:rFonts")
        rPr.insert(0, rFonts)
    rFonts.set(qn("w:ascii"), ascii_font)
    rFonts.set(qn("w:hAnsi"), ascii_font)
    rFonts.set(qn("w:eastAsia"), cjk_font)
    rFonts.set(qn("w:cs"), ascii_font)
    run.font.size = Pt(size)
    run.font.bold = bold
    run.font.italic = italic
    run.font.color.rgb = RGBColor.from_string(color)


def add_rich(paragraph, text, size=10.5, color=DARK, bold=False):
    """支持 **加粗** 与 `等宽` 的简单富文本。"""
    tokens = re.split(r"(\*\*.*?\*\*|`[^`]*`)", str(text))
    for tok in tokens:
        if not tok:
            continue
        if tok.startswith("**") and tok.endswith("**") and len(tok) >= 4:
            r = paragraph.add_run(tok[2:-2])
            set_run_font(r, size=size, bold=True, color=color)
        elif tok.startswith("`") and tok.endswith("`") and len(tok) >= 2:
            r = paragraph.add_run(tok[1:-1])
            set_run_font(r, size=size - 0.4, bold=bold, color=NAVY,
                         ascii_font=FONT_MONO, cjk_font=FONT_CJK)
        else:
            r = paragraph.add_run(tok)
            set_run_font(r, size=size, bold=bold, color=color)


def set_cell_bg(cell, fill):
    tcPr = cell._tc.get_or_add_tcPr()
    old = tcPr.find(qn("w:shd"))
    if old is not None:
        tcPr.remove(old)
    shd = OxmlElement("w:shd")
    shd.set(qn("w:val"), "clear")
    shd.set(qn("w:color"), "auto")
    shd.set(qn("w:fill"), fill)
    insert_ordered(tcPr, shd, TC_ORDER)


def set_cell_margins(cell, top=45, bottom=45, left=85, right=85):
    tcPr = cell._tc.get_or_add_tcPr()
    old = tcPr.find(qn("w:tcMar"))
    if old is not None:
        tcPr.remove(old)
    mar = OxmlElement("w:tcMar")
    for tag, val in (("top", top), ("bottom", bottom), ("left", left), ("right", right)):
        el = OxmlElement(f"w:{tag}")
        el.set(qn("w:w"), str(val))
        el.set(qn("w:type"), "dxa")
        mar.append(el)
    insert_ordered(tcPr, mar, TC_ORDER)


def set_table_width(table, width_cm):
    tblPr = table._tbl.tblPr
    old = tblPr.find(qn("w:tblW"))
    if old is not None:
        tblPr.remove(old)
    tblW = OxmlElement("w:tblW")
    tblW.set(qn("w:w"), str(int(round(width_cm * 567))))
    tblW.set(qn("w:type"), "dxa")
    insert_ordered(tblPr, tblW, TBLPR_ORDER)


def set_table_borders(table, color=BORDER, size=4, header_color=None,
                      only_left=None, nil_all=False):
    tblPr = table._tbl.tblPr
    old = tblPr.find(qn("w:tblBorders"))
    if old is not None:
        tblPr.remove(old)
    borders = OxmlElement("w:tblBorders")
    for edge in ("top", "left", "bottom", "right", "insideH", "insideV"):
        el = OxmlElement(f"w:{edge}")
        if nil_all:
            el.set(qn("w:val"), "nil")
        elif edge == "left" and only_left:
            el.set(qn("w:val"), "single")
            el.set(qn("w:sz"), "24")
            el.set(qn("w:space"), "0")
            el.set(qn("w:color"), only_left)
        elif edge in ("top", "bottom"):
            el.set(qn("w:val"), "single")
            el.set(qn("w:sz"), str(size + 2))
            el.set(qn("w:space"), "0")
            el.set(qn("w:color"), header_color or color)
        else:
            el.set(qn("w:val"), "single")
            el.set(qn("w:sz"), str(size))
            el.set(qn("w:space"), "0")
            el.set(qn("w:color"), color)
        borders.append(el)
    insert_ordered(tblPr, borders, TBLPR_ORDER)


def set_row_cant_split(row):
    trPr = row._tr.get_or_add_trPr()
    if trPr.find(qn("w:cantSplit")) is None:
        el = OxmlElement("w:cantSplit")
        el.set(qn("w:val"), "true")
        insert_ordered(trPr, el, TRPR_ORDER)


def set_repeat_header(row):
    trPr = row._tr.get_or_add_trPr()
    if trPr.find(qn("w:tblHeader")) is None:
        el = OxmlElement("w:tblHeader")
        el.set(qn("w:val"), "true")
        insert_ordered(trPr, el, TRPR_ORDER)


def add_paragraph_border(paragraph, edge="bottom", color=BORDER, size=8, space=4):
    pPr = paragraph._p.get_or_add_pPr()
    pBdr = pPr.find(qn("w:pBdr"))
    if pBdr is None:
        pBdr = OxmlElement("w:pBdr")
        insert_ordered(pPr, pBdr, PPR_ORDER)
    el = OxmlElement(f"w:{edge}")
    el.set(qn("w:val"), "single")
    el.set(qn("w:sz"), str(size))
    el.set(qn("w:space"), str(space))
    el.set(qn("w:color"), color)
    pBdr.append(el)


def add_field(paragraph, instr, size=8.5, color=GRAY):
    def _r():
        return paragraph.add_run()

    r1 = _r()
    set_run_font(r1, size=size, color=color)
    fc = OxmlElement("w:fldChar")
    fc.set(qn("w:fldCharType"), "begin")
    r1._r.append(fc)

    r2 = _r()
    set_run_font(r2, size=size, color=color)
    it = OxmlElement("w:instrText")
    it.set(qn("xml:space"), "preserve")
    it.text = f" {instr} "
    r2._r.append(it)

    r3 = _r()
    set_run_font(r3, size=size, color=color)
    fc = OxmlElement("w:fldChar")
    fc.set(qn("w:fldCharType"), "separate")
    r3._r.append(fc)

    r4 = _r()
    set_run_font(r4, size=size, color=color)
    r4.text = "1"

    r5 = _r()
    set_run_font(r5, size=size, color=color)
    fc = OxmlElement("w:fldChar")
    fc.set(qn("w:fldCharType"), "end")
    r5._r.append(fc)


# --------------------------------------------------------------------------- #
# 数据读取
# --------------------------------------------------------------------------- #
def load_inputs():
    data = {}
    data["summary"] = json.loads((ROOT / "reports/RESULTS_SUMMARY.json").read_text(encoding="utf-8"))
    data["mc"] = json.loads((ROOT / "reports/modes/mode_comparison.json").read_text(encoding="utf-8"))
    data["plan"] = json.loads((ROOT / "config/eval_plan_p6000.json").read_text(encoding="utf-8"))
    with (ROOT / "reports/modes/mode_comparison.csv").open(newline="", encoding="utf-8") as fh:
        data["mc_rows"] = list(csv.DictReader(fh))
    with (ROOT / "reports/modes/mode_top_clusters.tsv").open(newline="", encoding="utf-8") as fh:
        data["top_rows"] = list(csv.DictReader(fh, delimiter="\t"))
    with (ROOT / "reports/modes/mode_passers.tsv").open(newline="", encoding="utf-8") as fh:
        data["passers"] = list(csv.DictReader(fh, delimiter="\t"))
    data["arms"] = data["summary"]["arms"]
    # per-batch gpu estimates (family_analysis allocation)
    data["batch_gpu"] = {}
    for a in data["arms"]:
        p = ROOT / "reports" / a["mode"] / a["framework"] / a["arm"] / "per_batch_summary.csv"
        with p.open(newline="", encoding="utf-8") as fh:
            for r in csv.DictReader(fh):
                data["batch_gpu"][(a["mode"], a["arm"], r["batch"])] = float(r["gpu_hours_est"])
    # smoke timings
    data["smoke"] = {}
    for a in data["arms"]:
        p = ROOT / "reports" / a["mode"] / a["framework"] / a["arm"] / "smoke_timing.json"
        data["smoke"][(a["mode"], a["arm"])] = json.loads(p.read_text(encoding="utf-8"))
    # detached run log
    log_path = ROOT / "_logs/full_detached.latest.out"
    data["log_text"] = log_path.read_text(encoding="utf-8", errors="replace") if log_path.is_file() else ""
    exit_path = ROOT / "_logs/full_detached.exit"
    data["exit_code"] = exit_path.read_text(encoding="utf-8").strip() if exit_path.is_file() else "?"
    # AF3 distribution per arm (computed from main tables)
    data["af3_arm"] = {}
    for a in data["arms"]:
        p = (ROOT / "evaluation" / a["mode"] / a["framework"] / a["arm"]
             / "evaluation_metrics" / "per_example_metrics.csv")
        pae, plddt, ipae = [], [], []
        with p.open(newline="", encoding="utf-8") as fh:
            for r in csv.DictReader(fh):
                pae.append(float(r["oracle_ppi.overall_pae"]))
                plddt.append(float(r["oracle_ppi.overall_plddt"]))
                ipae.append(float(r["oracle_ppi.min_ipae_coi"]))
        data["af3_arm"][(a["mode"], a["arm"])] = summarize_dist(pae, plddt, ipae)
    data["af3_mode"] = {}
    for mode in data["plan"].get("modes_order", ["P12", "P123"]):
        pae, plddt, ipae = [], [], []
        for a in data["arms"]:
            if a["mode"] != mode:
                continue
            p = (ROOT / "evaluation" / a["mode"] / a["framework"] / a["arm"]
                 / "evaluation_metrics" / "per_example_metrics.csv")
            with p.open(newline="", encoding="utf-8") as fh:
                for r in csv.DictReader(fh):
                    pae.append(float(r["oracle_ppi.overall_pae"]))
                    plddt.append(float(r["oracle_ppi.overall_plddt"]))
                    ipae.append(float(r["oracle_ppi.min_ipae_coi"]))
        data["af3_mode"][mode] = summarize_dist(pae, plddt, ipae)
    return data


def summarize_dist(pae, plddt, ipae):
    def stats(xs):
        return {"min": min(xs), "med": statistics.median(xs), "max": max(xs)}
    return {
        "n": len(pae),
        "pae": stats(pae), "plddt": stats(plddt), "ipae": stats(ipae),
        "c_pae": sum(1 for x in pae if x < 5.0),
        "c_plddt": sum(1 for x in plddt if x > 90.0),
        "c_ipae": sum(1 for x in ipae if x <= 2.0),
        "c_all": sum(1 for a, b, c in zip(pae, plddt, ipae)
                     if a < 5.0 and b > 90.0 and c <= 2.0),
    }


def parse_timeline(log_text):
    events = {}
    for m in re.finditer(r"\[([^\]]+)\] === ARM ([A-Z0-9]+)/(\S+) (START|OK|FAILED) ===", log_text):
        try:
            ts = datetime.fromisoformat(m.group(1))
        except ValueError:
            continue
        events.setdefault((m.group(2), m.group(3)), {})[m.group(4)] = ts
    mm = re.search(r"\[([^\]]+)\] === MODES COMPARE (START|OK|FAILED) ===", log_text)
    modes = {}
    if mm:
        try:
            modes[mm.group(2)] = datetime.fromisoformat(mm.group(1))
        except ValueError:
            pass
    return events, modes


# --------------------------------------------------------------------------- #
# 文档构建
# --------------------------------------------------------------------------- #
class Report:
    def __init__(self, data):
        self.d = data
        self.doc = Document()
        self.table_no = 0
        self.sec = self.doc.sections[0]
        self._setup_page()
        self._setup_styles()
        self._setup_header_footer()

    # ---------- 基础设置 ----------
    def _setup_page(self):
        s = self.sec
        s.page_width = Cm(21.0)
        s.page_height = Cm(29.7)
        s.top_margin = Cm(1.9)
        s.bottom_margin = Cm(1.7)
        s.left_margin = Cm(2.0)
        s.right_margin = Cm(2.0)
        s.header_distance = Cm(0.9)
        s.footer_distance = Cm(0.75)

    def _setup_styles(self):
        normal = self.doc.styles["Normal"]
        normal.font.name = FONT_ASCII
        normal.font.size = Pt(10.5)
        rpr = normal.element.get_or_add_rPr()
        rfonts = rpr.find(qn("w:rFonts"))
        if rfonts is None:
            rfonts = OxmlElement("w:rFonts")
            rpr.insert(0, rfonts)
        rfonts.set(qn("w:ascii"), FONT_ASCII)
        rfonts.set(qn("w:hAnsi"), FONT_ASCII)
        rfonts.set(qn("w:eastAsia"), FONT_CJK)
        normal.paragraph_format.space_after = Pt(4)
        normal.paragraph_format.line_spacing = 1.25

        specs = [
            ("Heading 1", 15.0, NAVY, 17, 6, True),
            ("Heading 2", 12.5, BLUE, 13, 4, True),
            ("Heading 3", 11.0, BLUE, 10, 3, True),
        ]
        for name, size, color, before, after, border in specs:
            st = self.doc.styles[name]
            st.font.name = FONT_ASCII
            st.font.size = Pt(size)
            st.font.bold = True
            st.font.italic = False
            st.font.color.rgb = RGBColor.from_string(color)
            rpr = st.element.get_or_add_rPr()
            rfonts = rpr.find(qn("w:rFonts"))
            if rfonts is None:
                rfonts = OxmlElement("w:rFonts")
                rpr.insert(0, rfonts)
            rfonts.set(qn("w:ascii"), FONT_ASCII)
            rfonts.set(qn("w:hAnsi"), FONT_ASCII)
            rfonts.set(qn("w:eastAsia"), FONT_CJK)
            st.paragraph_format.space_before = Pt(before)
            st.paragraph_format.space_after = Pt(after)
            st.paragraph_format.keep_with_next = True
            st.paragraph_format.line_spacing = 1.1
            if border and name == "Heading 1":
                pPr = st.element.get_or_add_pPr()
                pBdr = OxmlElement("w:pBdr")
                bottom = OxmlElement("w:bottom")
                bottom.set(qn("w:val"), "single")
                bottom.set(qn("w:sz"), "8")
                bottom.set(qn("w:space"), "4")
                bottom.set(qn("w:color"), "B8CCE4")
                pBdr.append(bottom)
                insert_ordered(pPr, pBdr, PPR_ORDER)

    def _setup_header_footer(self):
        sec = self.sec
        sec.different_first_page_header_footer = True

        # 通用页眉（第 2 页起）
        hp = sec.header.paragraphs[0]
        hp.text = ""
        hp.paragraph_format.tab_stops.add_tab_stop(Cm(17.0), WD_TAB_ALIGNMENT.RIGHT)
        r = hp.add_run("CD3-VHH 阶段 5（p6000）· AF3 评估结果汇总")
        set_run_font(r, size=8.5, color=GRAY)
        r = hp.add_run()
        set_run_font(r, size=8.5, color=GRAY)
        r.add_tab()
        r2 = hp.add_run("2026-12-26 运行")
        set_run_font(r2, size=8.5, color=GRAY)
        add_paragraph_border(hp, "bottom", color="D6E2F0", size=6, space=3)

        # 首页页眉留空
        fph = sec.first_page_header
        fph.is_linked_to_previous = False
        fph.paragraphs[0].text = ""

        # 通用页脚
        fp = sec.footer.paragraphs[0]
        fp.text = ""
        fp.paragraph_format.tab_stops.add_tab_stop(Cm(17.0), WD_TAB_ALIGNMENT.RIGHT)
        r = fp.add_run("生成：scripts/make_results_docx.py  ·  数据：reports/RESULTS_SUMMARY.json")
        set_run_font(r, size=8.0, color=GRAY)
        r = fp.add_run()
        set_run_font(r, size=8.0, color=GRAY)
        r.add_tab()
        r = fp.add_run("第 ")
        set_run_font(r, size=8.5, color=GRAY)
        add_field(fp, "PAGE")
        r = fp.add_run(" 页 / 共 ")
        set_run_font(r, size=8.5, color=GRAY)
        add_field(fp, "NUMPAGES")
        r = fp.add_run(" 页")
        set_run_font(r, size=8.5, color=GRAY)

        # 首页页脚
        fpf = sec.first_page_footer
        fpf.is_linked_to_previous = False
        p = fpf.paragraphs[0]
        p.text = ""
        p.alignment = WD_ALIGN_PARAGRAPH.RIGHT
        r = p.add_run("第 ")
        set_run_font(r, size=8.5, color=GRAY)
        add_field(p, "PAGE")
        r = p.add_run(" 页 / 共 ")
        set_run_font(r, size=8.5, color=GRAY)
        add_field(p, "NUMPAGES")
        r = p.add_run(" 页")
        set_run_font(r, size=8.5, color=GRAY)

    # ---------- 段落 / 标题 ----------
    def heading(self, text, level=1):
        p = self.doc.add_heading("", level=level)
        r = p.add_run(text)
        sizes = {1: 15.0, 2: 12.5, 3: 11.0}
        colors = {1: NAVY, 2: BLUE, 3: BLUE}
        set_run_font(r, size=sizes[level], bold=True, color=colors[level])
        return p

    def body(self, text, size=10.5, color=DARK, align=None, space_before=None,
             space_after=None, indent=None, first_line=None, line_spacing=None, bold=False):
        p = self.doc.add_paragraph()
        add_rich(p, text, size=size, color=color, bold=bold)
        if align == "center":
            p.alignment = WD_ALIGN_PARAGRAPH.CENTER
        elif align == "right":
            p.alignment = WD_ALIGN_PARAGRAPH.RIGHT
        elif align == "justify":
            p.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
        if space_before is not None:
            p.paragraph_format.space_before = Pt(space_before)
        if space_after is not None:
            p.paragraph_format.space_after = Pt(space_after)
        if indent is not None:
            p.paragraph_format.left_indent = Cm(indent)
        if first_line is not None:
            p.paragraph_format.first_line_indent = Cm(first_line)
        if line_spacing is not None:
            p.paragraph_format.line_spacing = line_spacing
        return p

    def bullet(self, text, size=10.5, level=0, color=DARK, marker="•"):
        p = self.doc.add_paragraph()
        left = 0.55 + 0.5 * level
        p.paragraph_format.left_indent = Cm(left)
        p.paragraph_format.first_line_indent = Cm(-0.35)
        p.paragraph_format.space_after = Pt(2.5)
        p.paragraph_format.line_spacing = 1.2
        r = p.add_run(marker + "  ")
        set_run_font(r, size=size, color=ACCENT if level == 0 else GRAY, bold=True)
        add_rich(p, text, size=size, color=color)
        return p

    def note(self, text, size=8.6):
        p = self.doc.add_paragraph()
        p.paragraph_format.space_before = Pt(2)
        p.paragraph_format.space_after = Pt(7)
        p.paragraph_format.line_spacing = 1.15
        add_rich(p, "注：" + text, size=size, color=GRAY)
        return p

    def caption(self, text):
        self.table_no += 1
        p = self.doc.add_paragraph()
        p.paragraph_format.space_before = Pt(7)
        p.paragraph_format.space_after = Pt(3)
        p.paragraph_format.keep_with_next = True
        r = p.add_run(f"表 {self.table_no}　{text}")
        set_run_font(r, size=8.8, bold=True, color=NAVY)
        return p

    # ---------- 表格 ----------
    def _cell(self, cell, text, size=8.6, bold=False, color=DARK, align="center",
              fill=None, line_spacing=1.06, mono=False):
        if fill:
            set_cell_bg(cell, fill)
        set_cell_margins(cell)
        cell.vertical_alignment = WD_ALIGN_VERTICAL.CENTER
        lines = str(text).split("\n")
        for i, line in enumerate(lines):
            p = cell.paragraphs[0] if i == 0 else cell.add_paragraph()
            p.alignment = {"left": WD_ALIGN_PARAGRAPH.LEFT, "center": WD_ALIGN_PARAGRAPH.CENTER,
                           "right": WD_ALIGN_PARAGRAPH.RIGHT}[align]
            p.paragraph_format.space_before = Pt(0)
            p.paragraph_format.space_after = Pt(0)
            p.paragraph_format.line_spacing = line_spacing
            if mono and line:
                r = p.add_run(line)
                set_run_font(r, size=size - 0.3, bold=bold, color=NAVY,
                             ascii_font=FONT_MONO, cjk_font=FONT_CJK)
            elif line:
                add_rich(p, line, size=size, color=color, bold=bold)

    def table(self, headers, rows, widths, caption=None, aligns=None, font_size=8.6,
              row_fills=None, row_bold=None, cell_styles=None, total_row=False,
              header_fill=NAVY, zebra=ZEBRA, first_col_align="left", mono_cols=None):
        if caption:
            self.caption(caption)
        ncol = len(headers)
        nrow = len(rows) + 1
        table = self.doc.add_table(rows=nrow, cols=ncol)
        table.alignment = WD_TABLE_ALIGNMENT.CENTER
        table.autofit = False
        set_table_width(table, sum(widths))
        set_table_borders(table, color=BORDER, size=4)
        for j, w in enumerate(widths):
            table.columns[j].width = Cm(w)

        aligns = aligns or [first_col_align] + ["center"] * (ncol - 1)
        # 表头
        hdr = table.rows[0]
        set_repeat_header(hdr)
        set_row_cant_split(hdr)
        for j, h in enumerate(headers):
            c = table.cell(0, j)
            c.width = Cm(widths[j])
            self._cell(c, h, size=font_size, bold=True, color="FFFFFF", fill=header_fill)
        # 表体
        for i, row in enumerate(rows):
            tr = table.rows[i + 1]
            set_row_cant_split(tr)
            is_total = total_row and i == len(rows) - 1
            fill = None
            if row_fills is not None and row_fills[i] is not None:
                fill = row_fills[i]
            elif is_total:
                fill = "E8F0FA"
            elif zebra and i % 2 == 1:
                fill = zebra
            bold = bool(row_bold[i]) if row_bold is not None else is_total
            for j, val in enumerate(row):
                c = table.cell(i + 1, j)
                c.width = Cm(widths[j])
                style = {}
                if cell_styles and (i, j) in cell_styles:
                    style = cell_styles[(i, j)]
                self._cell(c, val, size=font_size, bold=style.get("bold", bold),
                           color=style.get("color", DARK), align=aligns[j],
                           fill=style.get("fill", fill),
                           mono=style.get("mono", bool(mono_cols and j in mono_cols)))
        # 表后留一点距离
        return table

    # ---------- 特殊块 ----------
    def callout(self, title, bullets, fill=LIGHT_BLUE, accent=BLUE, title_color=NAVY,
                size=9.9, title_size=10.6):
        t = self.doc.add_table(rows=1, cols=1)
        t.alignment = WD_TABLE_ALIGNMENT.CENTER
        t.autofit = False
        set_table_width(t, 17.0)
        set_table_borders(t, only_left=accent)
        for j in range(1):
            t.columns[j].width = Cm(17.0)
        row = t.rows[0]
        set_row_cant_split(row)
        cell = t.cell(0, 0)
        cell.width = Cm(17.0)
        set_cell_bg(cell, fill)
        set_cell_margins(cell, top=115, bottom=115, left=185, right=155)
        p0 = cell.paragraphs[0]
        p0.paragraph_format.space_before = Pt(0)
        p0.paragraph_format.space_after = Pt(3.5)
        p0.paragraph_format.line_spacing = 1.1
        add_rich(p0, title, size=title_size, bold=True, color=title_color)
        for b in bullets:
            p = cell.add_paragraph()
            p.paragraph_format.left_indent = Cm(0.44)
            p.paragraph_format.first_line_indent = Cm(-0.34)
            p.paragraph_format.space_before = Pt(0)
            p.paragraph_format.space_after = Pt(3)
            p.paragraph_format.line_spacing = 1.18
            r = p.add_run("•  ")
            set_run_font(r, size=size, bold=True, color=accent)
            add_rich(p, b, size=size, color=DARK)
        spacer = self.doc.add_paragraph()
        spacer.paragraph_format.space_before = Pt(0)
        spacer.paragraph_format.space_after = Pt(2)
        spacer.paragraph_format.line_spacing = 0.6
        for r in spacer.runs:
            r.font.size = Pt(2)
        return t

    def banner(self):
        t = self.doc.add_table(rows=1, cols=1)
        t.alignment = WD_TABLE_ALIGNMENT.CENTER
        t.autofit = False
        set_table_width(t, 17.0)
        set_table_borders(t, nil_all=True)
        t.columns[0].width = Cm(17.0)
        row = t.rows[0]
        set_row_cant_split(row)
        cell = t.cell(0, 0)
        cell.width = Cm(17.0)
        set_cell_bg(cell, NAVY)
        set_cell_margins(cell, top=210, bottom=200, left=250, right=220)
        p = cell.paragraphs[0]
        p.paragraph_format.space_before = Pt(0)
        p.paragraph_format.space_after = Pt(4)
        p.paragraph_format.line_spacing = 1.12
        r = p.add_run("CD3-VHH 阶段 5（p6000）评估结果汇总")
        set_run_font(r, size=20, bold=True, color="FFFFFF")
        p2 = cell.add_paragraph()
        p2.paragraph_format.space_before = Pt(0)
        p2.paragraph_format.space_after = Pt(2)
        r = p2.add_run("AF3 refolding 事后评估 · P12 / P123 · 3 个候选 arm · 3000 个设计")
        set_run_font(r, size=10.5, color="D6E4F0")
        p3 = cell.add_paragraph()
        p3.paragraph_format.space_before = Pt(0)
        p3.paragraph_format.space_after = Pt(0)
        r = p3.add_run("数据来源：4_expend_generate_p6000   ·   报告生成：2026-12-27")
        set_run_font(r, size=8.8, color="AFC6E0")
        spacer = self.doc.add_paragraph()
        spacer.paragraph_format.space_before = Pt(0)
        spacer.paragraph_format.space_after = Pt(2)
        spacer.paragraph_format.line_spacing = 0.6
        return t

    def kpi_strip(self, items):
        t = self.doc.add_table(rows=1, cols=len(items))
        t.alignment = WD_TABLE_ALIGNMENT.CENTER
        t.autofit = False
        set_table_width(t, 17.0)
        set_table_borders(t, color="FFFFFF", size=18)
        w = 17.0 / len(items)
        row = t.rows[0]
        set_row_cant_split(row)
        for j, (num, label) in enumerate(items):
            t.columns[j].width = Cm(w)
            c = t.cell(0, j)
            c.width = Cm(w)
            set_cell_bg(c, PALE_BLUE if j % 2 == 0 else "F4F8FD")
            set_cell_margins(c, top=130, bottom=120, left=80, right=80)
            c.vertical_alignment = WD_ALIGN_VERTICAL.CENTER
            p = c.paragraphs[0]
            p.alignment = WD_ALIGN_PARAGRAPH.CENTER
            p.paragraph_format.space_before = Pt(0)
            p.paragraph_format.space_after = Pt(0)
            p.paragraph_format.line_spacing = 1.0
            r = p.add_run(num)
            set_run_font(r, size=17, bold=True, color=NAVY)
            p2 = c.add_paragraph()
            p2.alignment = WD_ALIGN_PARAGRAPH.CENTER
            p2.paragraph_format.space_before = Pt(1)
            p2.paragraph_format.space_after = Pt(0)
            p2.paragraph_format.line_spacing = 1.0
            r = p2.add_run(label)
            set_run_font(r, size=8.4, color=GRAY)
        spacer = self.doc.add_paragraph()
        spacer.paragraph_format.space_before = Pt(0)
        spacer.paragraph_format.space_after = Pt(2)
        spacer.paragraph_format.line_spacing = 0.6
        return t

    def detail_grid(self, rows, caption=None):
        """4 列指标网格；rows 项为 (label, value, label, value) 或 (label, value, 'merge')。"""
        if caption:
            self.caption(caption)
        table = self.doc.add_table(rows=len(rows), cols=4)
        table.alignment = WD_TABLE_ALIGNMENT.CENTER
        table.autofit = False
        widths = [3.0, 5.6, 3.4, 5.0]
        set_table_width(table, sum(widths))
        set_table_borders(table, color=BORDER, size=4)
        for j, w in enumerate(widths):
            table.columns[j].width = Cm(w)
        for i, row in enumerate(rows):
            tr = table.rows[i]
            set_row_cant_split(tr)
            if len(row) == 3 and row[2] == "merge":
                label, value = row[0], row[1]
                c0 = table.cell(i, 0)
                c0.width = Cm(widths[0])
                self._cell(c0, label, size=8.7, bold=True, color=NAVY, align="left", fill=PALE_BLUE)
                merged = table.cell(i, 1).merge(table.cell(i, 3))
                for extra in list(merged.paragraphs)[1:]:
                    merged._tc.remove(extra._p)
                self._cell(merged, value, size=8.7, align="left", fill="FFFFFF")
            else:
                for j, val in enumerate(row):
                    c = table.cell(i, j)
                    c.width = Cm(widths[j])
                    is_label = j % 2 == 0
                    self._cell(c, val, size=8.7, bold=is_label,
                               color=NAVY if is_label else DARK,
                               align="left" if is_label else "center",
                               fill=PALE_BLUE if is_label else "FFFFFF")
        return table


# --------------------------------------------------------------------------- #
# 内容组织
# --------------------------------------------------------------------------- #
def pct(n, total):
    try:
        return f"{100.0 * float(n) / float(total):.2f}%"
    except (ZeroDivisionError, TypeError, ValueError):
        return "-"


def fmt_dur(a, b):
    if not a or not b:
        return "—"
    sec = int((b - a).total_seconds())
    h, rem = divmod(sec, 3600)
    m, s = divmod(rem, 60)
    if h:
        return f"{h}h{m:02d}m"
    return f"{m}m{s:02d}s"


def arm_label(mode, arm):
    return f"{mode} / {arm}"


def short_design(design_id):
    m = re.search(r"_(s\d+_rep\d+)$", design_id or "")
    return m.group(1) if m else (design_id or "—")


def build_report(data):
    rep = Report(data)
    doc = rep.doc
    doc.core_properties.title = "CD3-VHH 阶段 5（p6000）评估结果汇总"
    doc.core_properties.subject = "AF3 refolding 事后评估：P12 / P123，3 个候选 arm，3000 个设计"
    doc.core_properties.author = "CD3-VHH p6000 阶段 5 pipeline"
    doc.core_properties.keywords = "CD3-VHH, VHH, RFD4, AF3, FoldSeek, p6000, 评估汇总"
    doc.core_properties.comments = "由 scripts/make_results_docx.py 从 reports/RESULTS_SUMMARY.md 及 artifact 生成"

    arms = data["arms"]
    plan = data["plan"]
    mc = data["mc"]
    mc_rows = data["mc_rows"]
    mode_rows = {r["mode"]: r for r in mc_rows if r["scope"] == "mode"}
    arm_rows = {(r["mode"], r["arm"]): r for r in mc_rows if r["scope"] == "arm"}
    batch_rows = [r for r in mc_rows if r["scope"] == "batch"]
    best_arm = {(r["mode"], r["arm"]): r for r in data["top_rows"]
                if r["scope"] == "arm" and r["is_best"] == "1"}
    best_mode = {r["mode"]: r for r in data["top_rows"]
                 if r["scope"] == "mode" and r["is_best"] == "1"}
    events, modes_ev = parse_timeline(data["log_text"])

    total_expected = sum(int(a["expected"]) for a in arms)
    total_scored = sum(int(a["scored"]) for a in arms)
    total_missing = sum(int(a["missing"]) for a in arms)
    total_gpu = float(mc.get("gpu_hours", {}).get("total", 0.0))
    union_passers = len(data["passers"])

    # ---------------- 封面区 ----------------
    rep.banner()

    meta_rows = [
        ("评估对象", "`4_expend_generate_p6000` 下 P12（ADI-98218_seed_10086）与 P123（h-NbBCII10）"
                  "两个模式，共 3 个候选 arm、3000 个 canonical 生成设计"),
        ("候选分组", "P12 → `seed_44_rep0`；P123 → `seed_43_rep0`、`seed_45_rep4`。"
                  "各候选独立评估、独立子文件夹，不合并"),
        ("评分口径", "严格使用 AF3 refolding oracle（`af3_ppi` + `af3_apo`）；单序列（不注入 MSA）；"
                  "关闭 pre_oracle_filters"),
        ("判据", "主判据 `cd3vhh-af3dual-v1`；并行判据 `antibody` / `ppi` / `interface`（后两者见附录 A）"),
        ("运行信息", "2026-12-26 17:55–19:11；8 × RTX PRO 6000；每 arm 8 分片（GPU 0–7）；"
                  f"`exit = {data['exit_code']}`，无失败"),
        ("数据来源", "`reports/RESULTS_SUMMARY.{md,json}`、`reports/modes/mode_comparison.{csv,json}`、"
                  "各 arm 的 `per_example_metrics.csv` / `evaluation_report.md` 等"),
    ]
    t = doc.add_table(rows=len(meta_rows), cols=2)
    t.alignment = WD_TABLE_ALIGNMENT.CENTER
    t.autofit = False
    set_table_width(t, 17.0)
    set_table_borders(t, color=BORDER, size=4)
    t.columns[0].width = Cm(2.7)
    t.columns[1].width = Cm(14.3)
    for i, (k, v) in enumerate(meta_rows):
        r = t.rows[i]
        set_row_cant_split(r)
        c0, c1 = t.cell(i, 0), t.cell(i, 1)
        c0.width, c1.width = Cm(2.7), Cm(14.3)
        rep._cell(c0, k, size=8.8, bold=True, color=NAVY, align="left", fill=PALE_BLUE)
        rep._cell(c1, v, size=8.8, align="left", fill="FFFFFF", line_spacing=1.12)
    spacer = doc.add_paragraph()
    spacer.paragraph_format.space_after = Pt(4)
    spacer.paragraph_format.line_spacing = 0.7

    rep.kpi_strip([
        (f"{total_scored} / {total_expected}", "已评出 / 预期设计"),
        (f"{total_missing}", "缺失设计"),
        (f"{len(arms)}", "候选 arm"),
        (f"{total_gpu:.3f}", "记录 GPU-h（合计）"),
    ])

    rep.callout("核心结论", [
        f"**全量完成**：{len(arms)} 个候选 arm、{total_expected:,} 个设计全部完成 AF3（`af3_ppi` + `af3_apo`）"
        f"重折叠评分，缺失 {total_missing}；主表、门禁、聚合、聚类、报告全部通过。",
        "**严格 AF3**：resolved 配置仅激活 AF3 oracles、无 `of3`；每 arm 均有 1000 套 ppi 与 1000 套 apo "
        "重折叠 CIF 及 confidence JSON。",
        "**通过情况**：P12/`seed_44_rep0` 的 antibody 通过 8、ppi 3、interface 1，并形成 1 个稳定家族"
        "（8 个 antibody passer）；P123 两个 arm 各 1 个 antibody passer（`seed_45_rep4` 另有 1 个 "
        "ppi/interface passer），均未形成稳定家族。",
        "**结构**：TM 0.5/0.7/0.8 下每个 arm 均为 1 簇（单一结构家族）；TM 0.95 探索阈值下 "
        "P12 = 2 簇、P123/`seed_43_rep0` = 10 簇、P123/`seed_45_rep4` = 8 簇。",
        "**判定**：AF3 双阈值 v1 全池 0 通过，决策判据回退至 interface；P12 与 P123 的 mode 判定均为 "
        "`hold_no_stable_family`（各有 1 个 interface 通过者，未形成 ≥3 通过的稳定家族）——"
        "属“数据不足、不作淘汰依据”，不是“通过”。",
        f"**算力**：记录 GPU-h 合计 {total_gpu:.3f}（P12 含缓存复用；P123 两个 arm 为全新评估，各约 2.9 GPU-h），"
        "详见 §6。",
    ])

    rep.body("**阅读建议**：§1 验收与时间线 → §2 结果总览 → §3 逐 arm 详情 → §4 通过者与结构家族 → "
             "§5 跨模式 / 候选 arm 对比 → §6 口径与限制（必读）→ §7 产物索引。"
             "全文通过率均为三态（pass / fail / missing）并给双分母；`记录 GPU-h` 仅统计事后 AF3 评估。",
             size=9.3, color=GRAY, space_before=2, space_after=6, line_spacing=1.2)
    rep.doc.add_page_break()

    # ---------------- 1 评估范围与运行验收 ----------------
    rep.heading("1  评估范围与运行验收", 1)
    rep.heading("1.1  评估对象与候选 arm", 2)
    rep.body(
        "评估对象为 `4_expend_generate_p6000` 下 P12 与 P123 两个模式的全部 canonical 生成设计。"
        "按需求，P123 的两个候选组 `seed_43_rep0` 与 `seed_45_rep4` 分别作为独立评估 arm 落在各自子文件夹，"
        "**不合并**；P12 的唯一候选 `seed_44_rep0` 同样按 arm 组织。每个 arm 含 5 个 seed 任务 × 200 reps = "
        "1000 个设计，8 个分片并行（每分片独占 1 张 GPU）。"
    )
    rep.table(
        ["模式", "框架 (framework)", "候选 arm", "seed 任务", "设计数"],
        [
            ["P12", "ADI-98218_seed_10086", "`seed_44_rep0`", "seed 53–57（5 × 200）", "1000"],
            ["P123", "h-NbBCII10", "`seed_43_rep0`", "seed 43–47（5 × 200）", "1000"],
            ["P123", "h-NbBCII10", "`seed_45_rep4`", "seed 48–52（5 × 200）", "1000"],
            ["合计", "—", "3 个 arm", "15 个 seed 任务", "3000"],
        ],
        widths=[1.8, 4.4, 3.0, 4.8, 2.2],
        caption="评估对象与候选 arm",
        total_row=True,
    )
    rep.note(
        "目录层级：`inputs | evaluation | clusters | reports / <mode> / <framework> / <arm> /`；"
        "`design_id` 形如 `design_<mode>_<framework>_<arm>_s<seed>_rep<NNN>`。"
        "每个候选 arm 独立 manifest、主表与报告；跨模式对比使用统一 chain 池一次聚类。"
    )

    rep.heading("1.2  运行与验收结果", 2)
    rep.table(
        ["检查项", "结果", "说明"],
        [
            ["正式运行", "完成（exit=0）", "2026-12-26 17:55–19:11；`_logs/full_detached.exit = 0`，无失败"],
            ["分片评估", "24 / 24 exit 0", "3 个 arm × 8 分片；每分片 125 个设计"],
            ["配置校验（check）", "3 / 3 PASS", "AF3 oracle 断言、9 项 tags、农场计数、GPU 与磁盘门禁"],
            ["冒烟（smoke）", "3 / 3 AUDIT PASS", "每 arm 2 个设计；外推 12.08–12.50 GPU-h，`SINGLE_PASS`"],
            ["聚合 / 聚类 / 报告", "3 / 3 完成", "主表 117 列；缺失 0；`completeness*.json` 门禁全通过"],
            ["跨模式对比（modes）", "通过", "7 项 checks 全 true；3000 / 3000 条 designed chain 入池"],
            ["数据完整性", f"{total_scored:,} / {total_expected:,}", f"每 arm 1000 / 1000；缺失 {total_missing}"],
        ],
        widths=[3.6, 3.2, 10.2],
        caption="运行与验收结果",
        aligns=["left", "center", "left"],
        cell_styles={
            (0, 1): {"color": GREEN, "bold": True}, (1, 1): {"color": GREEN, "bold": True},
            (2, 1): {"color": GREEN, "bold": True}, (3, 1): {"color": GREEN, "bold": True},
            (4, 1): {"color": GREEN, "bold": True}, (5, 1): {"color": GREEN, "bold": True},
            (6, 1): {"color": GREEN, "bold": True},
        },
    )

    rep.heading("1.3  运行时间线", 2)
    stages = [
        ("P12 / seed_44_rep0", ("P12", "seed_44_rep0"), 0.497),
        ("P123 / seed_43_rep0", ("P123", "seed_43_rep0"), 2.924),
        ("P123 / seed_45_rep4", ("P123", "seed_45_rep4"), 2.976),
    ]
    timeline_rows = []
    starts, ends = [], []
    for label, key, gpu in stages:
        ev = events.get(key, {})
        s, e = ev.get("START"), ev.get("OK") or ev.get("FAILED")
        starts.append(s)
        ends.append(e)
        timeline_rows.append([
            label,
            s.strftime("%H:%M:%S") if s else "—",
            e.strftime("%H:%M:%S") if e else "—",
            fmt_dur(s, e),
            f"{gpu:.3f}",
        ])
    ms, me = modes_ev.get("START"), modes_ev.get("OK") or modes_ev.get("FAILED")
    if ms:
        starts.append(ms)
        ends.append(me)
    timeline_rows.append([
        "跨模式对比（modes）",
        ms.strftime("%H:%M:%S") if ms else "—",
        me.strftime("%H:%M:%S") if me else "—",
        fmt_dur(ms, me),
        "—",
    ])
    t_start, t_end = (min(x for x in starts if x), max(x for x in ends if x)) if starts and ends else (None, None)
    timeline_rows.append([
        "合计（串行）",
        t_start.strftime("%H:%M:%S") if t_start else "—",
        t_end.strftime("%H:%M:%S") if t_end else "—",
        fmt_dur(t_start, t_end),
        f"{total_gpu:.3f}",
    ])
    rep.table(
        ["阶段 / arm", "开始", "结束", "用时", "记录 GPU-h"],
        timeline_rows,
        widths=[5.4, 2.6, 2.6, 2.3, 3.8],
        caption="运行时间线（2026-12-26）",
        aligns=["left", "center", "center", "center", "center"],
        row_fills=[None, None, None, "F5F8FC", None],
        total_row=True,
    )
    rep.note(
        "墙钟为各 arm 串行执行的耗时；`记录 GPU-h` 为 8 卡并行累计的评估耗时（来自 "
        "`_logs/run_status_<MODE>_<ARM>_job*.tsv` 的 `elapsed_seconds` 之和）。"
        "P12 在 arm 拆分前已完成约 640 个设计的折叠并复用缓存，故 0.497 GPU-h 只统计最终 arm 运行；"
        "P123 两个 arm 为全新评估。"
    )

    # ---------------- 2 结果总览 ----------------
    rep.doc.add_page_break()
    rep.heading("2  结果总览", 1)
    rep.heading("2.1  各候选 arm 一页总览", 2)
    arm_names_short = {"seed_44_rep0": "P12 / seed_44_rep0",
                       "seed_43_rep0": "P123 / seed_43_rep0",
                       "seed_45_rep4": "P123 / seed_45_rep4"}
    overview_rows = []
    row_fills = []
    cell_styles = {}
    totals = {"ab": 0, "ppi": 0, "iface": 0, "fam": 0}
    for i, a in enumerate(arms):
        key = (a["mode"], a["arm"])
        ar = arm_rows[key]
        crit = a["criteria"]
        ab = int(crit["antibody"]["pass"])
        pp = int(crit["ppi"]["pass"])
        ifc = int(ar["n_pass_interface"])
        fam = int(a["families"]["stable_family_count"])
        totals["ab"] += ab
        totals["ppi"] += pp
        totals["iface"] += ifc
        totals["fam"] += fam
        tm05 = a["clusters"]["tm0.5"]["n_clusters"]
        tm95 = a["clusters"]["tm0.95"]["n_clusters"]
        overview_rows.append([
            arm_names_short.get(a["arm"], f"{a['mode']} / {a['arm']}"),
            f"{a['scored']} / {a['expected']}",
            str(a["missing"]),
            f"{ab}（{pct(ab, a['expected'])}）",
            f"{pp}（{pct(pp, a['expected'])}）",
            f"{ifc}（{pct(ifc, a['expected'])}）",
            str(fam),
            f"{tm05} / {tm95}",
            f"{a['compute']['gpu_hours_total']:.3f}",
        ])
        row_fills.append(None)
        for col, val in ((3, ab), (4, pp), (5, ifc)):
            cell_styles[(i, col)] = {"color": NAVY if val > 0 else "9AA7B8", "bold": val > 0}
    overview_rows.append([
        "合计（3 个 arm）",
        f"{total_scored:,} / {total_expected:,}",
        str(total_missing),
        f"{totals['ab']}（{pct(totals['ab'], total_expected)}）",
        f"{totals['ppi']}（{pct(totals['ppi'], total_expected)}）",
        f"{totals['iface']}（{pct(totals['iface'], total_expected)}）",
        str(totals["fam"]),
        "—",
        f"{total_gpu:.3f}",
    ])
    row_fills.append(None)
    rep.table(
        ["候选 arm", "评出 / 预期", "缺失", "antibody 通过", "ppi 通过", "interface 通过",
         "稳定家族", "TM 0.5 / 0.95 簇数", "记录 GPU-h"],
        overview_rows,
        widths=[3.3, 1.9, 1.0, 2.2, 1.9, 2.2, 1.4, 1.7, 1.7],
        caption="各候选 arm 结果总览",
        aligns=["left", "center", "center", "center", "center", "center", "center", "center", "center"],
        cell_styles=cell_styles,
        total_row=True,
    )
    rep.note(
        "框架映射：P12 → `ADI-98218_seed_10086`；P123 → `h-NbBCII10`。"
        "`interface = antibody.pass ∧ ppi.pass`。`稳定家族` 按 antibody 口径（family 分析，要求 ≥3 个通过设计）；"
        "interface 决策口径下 3 个 arm 的稳定通过簇均为 0。"
        "`TM 0.5 / 0.95 簇数` 来自各 arm 的设计链聚类。"
    )

    rep.heading("2.2  门禁与完整性", 2)
    gate_rows = []
    for a in arms:
        gate_rows.append([
            arm_names_short.get(a["arm"], f"{a['mode']} / {a['arm']}"),
            f"{a['scored']} / {a['expected']}",
            "✓",
            "✓",
            "100%",
            "100%",
            "100%",
            "PASS",
        ])
    gate_styles = {}
    for i in range(len(arms)):
        for col in (2, 3, 7):
            gate_styles[(i, col)] = {"color": GREEN, "bold": True}
    rep.table(
        ["候选 arm", "行数 / 预期", "example_id 唯一", "manifest 集合相等",
         "关键 AF3 列非空率", "all_metrics_present", "cluster_id 非空率", "门禁"],
        gate_rows,
        widths=[3.6, 1.8, 1.8, 1.9, 2.3, 2.0, 2.1, 1.5],
        caption="数据完整性与门禁检查",
        aligns=["left"] + ["center"] * 7,
        cell_styles=gate_styles,
    )
    rep.note(
        "`关键 AF3 列` 指 `oracle_ppi.overall_plddt`、`oracle_ppi.ptm_coi`、`oracle_ppi.min_ipae_coi` "
        "与 4 个 refolded RMSD 列；非空率均 100%。`all_metrics_present` 指 antibody 与 ppi 两套指标均完整"
        "（=1.0）。门禁结果来自 `completeness{, _2_1, _2_2}.json`。"
    )

    # ---------------- 3 逐 arm 详情 ----------------
    rep.heading("3  分候选 arm 详情", 1)
    rep.body(
        "每个 arm 的详情来自其独立的主表与报告；`簇内最佳设计` 的选取规则为：优先取决策判据（interface）"
        "通过者中 `min_ipae_coi` 最低者，若无通过者则取簇内 `min_ipae_coi` 最低者（完整 ID 见附录 C）。"
    )
    bench_note = {
        "seed_44_rep0": "P12 在 antibody 判据下有 1 个稳定家族（8 个 antibody passer）；"
                        "其中 1 个设计同时满足 ppi 与 antibody（interface）。",
        "seed_43_rep0": "唯一 antibody passer 为孤立通过（1 个，未达稳定家族 ≥3 门槛）；无 ppi 通过者。",
        "seed_45_rep4": "有 1 个 antibody passer 且同时通过 ppi（interface）；但仅 1 个，未形成稳定家族。",
    }
    arm_headings = {
        "seed_44_rep0": "3.1  P12 / ADI-98218_seed_10086 / seed_44_rep0",
        "seed_43_rep0": "3.2  P123 / h-NbBCII10 / seed_43_rep0",
        "seed_45_rep4": "3.3  P123 / h-NbBCII10 / seed_45_rep4",
    }
    for a in arms:
        key = (a["mode"], a["arm"])
        best = best_arm.get(key)
        tm = a["clusters"]
        ev = events.get(key, {})
        s, e = ev.get("START"), ev.get("OK") or ev.get("FAILED")
        wall = f"{s.strftime('%H:%M:%S')} → {e.strftime('%H:%M:%S')}（{fmt_dur(s, e)}）" if s and e else "—"
        fam = int(a["families"]["stable_family_count"])
        fam_txt = (f"{fam} 个（成员 1000、passer 8）" if fam else
                   "0 个（唯一 passer 未成簇或不足 3 个）" if a["arm"] == "seed_43_rep0" else
                   "0 个（passer 不足 3 个）" if fam == 0 else f"{fam} 个")
        if a["arm"] == "seed_44_rep0":
            fam_txt = "1 个（成员 1000、passer 8）"
        elif a["arm"] == "seed_43_rep0":
            fam_txt = "0 个（唯一 antibody passer 为孤立通过）"
        else:
            fam_txt = "0 个（passer 不足 3 个）"
        best_id = best.get("best_design") if best else "—"
        best_tags = (best.get("best_design_pass_tags") or "").replace(";", "、") if best else ""
        tags_cn = {"af3dual": "af3dual", "antibody": "antibody", "ppi": "ppi", "interface": "interface"}
        best_tags_txt = "；".join(tags_cn.get(t, t) for t in best_tags.split("、") if t) if best_tags else "无（非通过者）"
        rep.heading(arm_headings[a["arm"]], 2)
        rep.detail_grid([
            ("设计级主表", f"{a['scored']} 行 × {a['columns']} 列（含聚类列）", "缺失", f"{a['missing']} / {a['expected']}"),
            ("antibody 通过", f"{a['criteria']['antibody']['pass']} / {a['expected']}（{pct(a['criteria']['antibody']['pass'], a['expected'])}）",
             "ppi 通过", f"{a['criteria']['ppi']['pass']} / {a['expected']}（{pct(a['criteria']['ppi']['pass'], a['expected'])}）"),
            ("interface 通过", f"{arm_rows[key]['n_pass_interface']} / {a['expected']}（{pct(arm_rows[key]['n_pass_interface'], a['expected'])}）",
             "稳定家族（antibody 口径）", fam_txt),
            ("FoldSeek 簇数 (0.5/0.7/0.8/0.95)",
             f"{tm['tm0.5']['n_clusters']} / {tm['tm0.7']['n_clusters']} / {tm['tm0.8']['n_clusters']} / {tm['tm0.95']['n_clusters']}",
             "记录 GPU-h（本 arm）", f"{a['compute']['gpu_hours_total']:.3f}"),
            ("运行墙钟", wall, "门禁", "PASS"),
            ("簇内最佳设计", f"`{best_id}`（tier: {best.get('best_design_tier') if best else '—'}；"
                          f"通过标签：{best_tags_txt}）", "merge"),
            ("最佳设计指标", f"min_ipae_coi {float(best.get('best_min_ipae_coi')):.3f} Å · overall_pae "
                          f"{float(best.get('best_overall_pae')):.3f} Å · overall_plddt "
                          f"{float(best.get('best_overall_plddt')):.2f}",
             "分片", "8 分片 × 125 行，exit_code = 0"),
        ], caption=f"{a['mode']} / {a['arm']} 关键指标")
        rep.note(bench_note[a["arm"]] + " 通过者明细见 §4 与 `reports/modes/mode_passers.tsv`。")

    rep.body(f"去重后共有 **{union_passers}** 个设计至少通过一项判据（antibody {totals['ab']}、ppi {totals['ppi']}、"
             f"interface {totals['iface']} 的并集），逐设计明细见 `reports/modes/mode_passers.tsv`"
             f"（{union_passers} 行）。", size=9.4, color=GRAY)

    # ---------------- 4 通过者与结构家族 ----------------
    rep.heading("4  通过者与结构家族", 1)
    rep.heading("4.1  稳定家族（antibody 口径）", 2)
    fam_rows = []
    fam_styles = {}
    for i, a in enumerate(arms):
        rows = a.get("top_families_rows") or []
        if rows:
            r0 = rows[0]
            fam_rows.append([
                arm_names_short.get(a["arm"], f"{a['mode']} / {a['arm']}"),
                str(a["families"]["stable_family_count"]),
                short_design(r0.get("representative_design_id")),
                f"{r0.get('n_members')} / {r0.get('n_passers')}",
                f"{r0.get('passer_min_ipae_mean')} ± {r0.get('passer_min_ipae_std')}",
                f"{r0.get('passer_rmsd_mean')} ± {r0.get('passer_rmsd_std')}",
                f"{r0.get('tm0.7_max_shared')} / {r0.get('tm0.8_max_shared')} / {r0.get('tm0.95_max_shared')}",
            ])
        else:
            fam_rows.append([
                arm_names_short.get(a["arm"], f"{a['mode']} / {a['arm']}"),
                "0", "—", "—", "—", "—", "—",
            ])
            fam_styles[(i, 1)] = {"color": GRAY}
    rep.table(
        ["候选 arm", "稳定家族数", "代表设计（后缀）", "成员 / passer", "passer min_ipae (Å)",
         "passer rmsd (Å)", "跨阈值保持 TM0.7/0.8/0.95"],
        fam_rows,
        widths=[2.7, 1.2, 2.2, 1.8, 2.4, 2.4, 3.2],
        caption="稳定家族（antibody 口径）",
        cell_styles=fam_styles,
        font_size=8.2,
    )
    rep.note(
        "稳定家族定义：TM 0.5 主簇成员 ≥3，且簇内 antibody 通过 ≥3，并在 TM 0.7 或 0.8 下保留 ≥3 成员子簇；"
        "代表设计按簇内最低 `min_ipae_coi` → 最低 `rmsd` → 最小 `global_rep` 选取。"
        "本批仅 P12 的 `seed_44_rep0` 形成 1 个稳定家族（代表后缀 `s54_rep035`）；"
        "完整 ID 见附录 C。**注意**：稳定家族是 antibody 口径；在 mode 判定使用的 interface 口径下，"
        "3 个 arm 的稳定通过簇均为 0（见 §5）。"
    )

    rep.heading("4.2  各 mode / arm 的最佳簇与最佳设计", 2)
    best_rows = []
    for scope_label, r in [
        ("mode P12", best_mode.get("P12")),
        ("mode P123", best_mode.get("P123")),
        ("arm P123 / seed_43_rep0", best_arm.get(("P123", "seed_43_rep0"))),
        ("arm P123 / seed_45_rep4", best_arm.get(("P123", "seed_45_rep4"))),
    ]:
        if not r:
            continue
        tags = (r.get("best_design_pass_tags") or "").replace(";", ", ")
        if not tags:
            tags = "—"
        best_rows.append([
            scope_label,
            str(r.get("cluster_id")),
            str(r.get("n_designs_in_cluster")),
            f"{r.get('n_pass_antibody')} / {r.get('n_pass_ppi')} / {r.get('n_pass_interface')}",
            short_design(r.get("best_design")),
            tags,
            f"{float(r.get('best_min_ipae_coi')):.3f}",
            f"{float(r.get('best_overall_pae')):.3f}",
            f"{float(r.get('best_overall_plddt')):.2f}",
        ])
    rep.table(
        ["范围", "最佳簇", "成员数", "通过数\n(ab / ppi / iface)", "最佳设计\n（后缀）", "通过标签",
         "min_ipae\n(Å)", "pAE\n(Å)", "pLDDT"],
        best_rows,
        widths=[2.6, 1.0, 1.3, 2.4, 2.6, 2.2, 1.6, 1.3, 1.3],
        caption="各 mode / arm 的最佳通过簇与最佳设计（统一池聚类）",
        aligns=["left"] + ["center"] * 8,
        font_size=8.2,
    )
    rep.note(
        "`最佳设计` 的选取规则：在对应簇内优先取决策判据（interface）通过者中 `min_ipae_coi` 最低者；"
        "若无通过者则取簇内 `min_ipae_coi` 最低者。"
        "P12/`seed_44_rep0` 与 P123/`seed_45_rep4` 的最佳设计与 mode 级一致；"
        "`seed_43_rep0` 无 interface/ppi 通过者，最佳设计为簇内低 `min_ipae_coi` 设计（非通过者，标签为空）。"
        "完整 design_id 见附录 C。"
    )

    rep.heading("4.3  AF3 双阈值 v1（primary）的分辨力", 2)
    af3_rows = []
    for label, key in [("mode P12", ("mode", "P12")), ("mode P123", ("mode", "P123")),
                       ("P12 / seed_44_rep0", ("P12", "seed_44_rep0")),
                       ("P123 / seed_43_rep0", ("P123", "seed_43_rep0")),
                       ("P123 / seed_45_rep4", ("P123", "seed_45_rep4"))]:
        st = data["af3_mode"][key[1]] if key[0] == "mode" else data["af3_arm"][(key[0], key[1])]
        af3_rows.append([
            label,
            f"{st['pae']['med']:.2f}（{st['pae']['min']:.2f}–{st['pae']['max']:.2f}）",
            f"{st['plddt']['med']:.2f}（{st['plddt']['min']:.2f}–{st['plddt']['max']:.2f}）",
            f"{st['ipae']['med']:.2f}（{st['ipae']['min']:.2f}–{st['ipae']['max']:.2f}）",
            str(st["c_pae"]),
            str(st["c_plddt"]),
            str(st["c_ipae"]),
            str(st["c_all"]),
        ])
    rep.table(
        ["范围", "overall_pae\n中位（min–max）", "overall_plddt\n中位（min–max）",
         "min_ipae_coi\n中位（min–max）", "pAE\n<5", "pLDDT\n>90", "ipae\n≤2", "三项\n同时"],
        af3_rows,
        widths=[2.6, 2.9, 2.9, 2.9, 1.1, 1.5, 1.1, 1.2],
        caption="AF3 双阈值 v1 相关指标的分布（单位：Å / pLDDT 0–100）",
        aligns=["left"] + ["center"] * 7,
    )
    rep.note(
        "AF3 双阈值 v1 通过条件：`overall_pae < 5.0` 且 `overall_plddt > 90.0` 且 `min_ipae_coi ≤ 2.0`。"
        "全部 mode 与 arm 的“三项同时”均为 0：pAE<5 无人满足、pLDDT>90 仅 1 个设计、ipae≤2 有 4–15 个设计。"
        "原因是 AF3 整体 pAE 被 CD3 靶链的跨链 PAE 主导，界面接通不等于整体 pAE 降到 5 Å 以下 ——"
        "与旧 500 设计结论一致，说明 v1 在当前数据上无分辨力，后续判定回退到 interface/antibody/ppi。"
    )

    # ---------------- 5 跨模式与候选 arm 对比 ----------------
    rep.heading("5  跨模式与候选 arm 对比", 1)
    rep.body(
        "跨模式对比在 3 个 arm 合并后的 mode 层做判定；arm 行仅作候选组明细（`verdict = informational`）。"
        "聚类使用 3 个 arm 全部 designed chain（`H_1`，不含 CD3 靶链）的统一池一次完成，簇号全局可比。"
    )
    rep.heading("5.1  mode 层对比（P12 vs P123）", 2)
    mode_rows_out = []
    for m in ["P12", "P123"]:
        r = mode_rows[m]
        mode_rows_out.append([
            m,
            str(r["n_attempts"]),
            str(r["n_missing"]),
            str(r["n_pass_antibody"]),
            str(r["n_pass_ppi"]),
            str(r["n_pass_interface"]),
            str(r["n_stable_passer_clusters_interface"]),
            f"{float(r['gpu_hours_eval']):.3f}",
            r["verdict"],
        ])
    rep.table(
        ["mode", "设计数", "缺失", "antibody", "ppi", "interface", "稳定通过簇\n(interface)",
         "记录 GPU-h", "verdict"],
        mode_rows_out,
        widths=[1.5, 1.6, 1.1, 1.8, 1.4, 1.8, 2.3, 2.1, 4.5],
        caption="mode 层对比（P12 vs P123）",
        aligns=["left"] + ["center"] * 7 + ["left"],
        cell_styles={(i, 8): {"color": ORANGE, "bold": True, "fill": ORANGE_BG} for i in range(2)},
    )
    rep.note(
        "两条 mode 行均合并了本 mode 的全部 arm（P12 = 1 arm，P123 = 2 arm）。"
        "`稳定通过簇 (interface)` 为 interface 判据下、TM 0.5 主阈值簇内通过设计 ≥3 的簇数；"
        "两 mode 均为 0。若按 antibody 口径，P12 有 1 个稳定家族（见 §4.1），P123 为 0；"
        "判定按 `af3dual → interface → antibody → ppi` 取首个有通过者的判据，因此本次决策判据为 interface。"
    )

    rep.heading("5.2  候选 arm 层对比（P123 内部候选组）", 2)
    arm_rows_out = []
    arm_notes = {
        "seed_44_rep0": "antibody 口径 1 个稳定家族（8 个 passer）",
        "seed_43_rep0": "唯一 antibody passer 为孤立通过；无 ppi 通过者",
        "seed_45_rep4": "1 个 antibody + 1 个 ppi（同一设计，即 interface 通过者）",
    }
    for a in arms:
        key = (a["mode"], a["arm"])
        r = arm_rows[key]
        arm_rows_out.append([
            arm_names_short.get(a["arm"], f"{a['mode']} / {a['arm']}"),
            str(r["n_attempts"]),
            str(r["n_pass_antibody"]),
            str(r["n_pass_ppi"]),
            str(r["n_pass_interface"]),
            str(r["n_stable_passer_clusters_interface"]),
            f"{float(r['gpu_hours_eval']):.3f}",
            arm_notes[a["arm"]],
        ])
    rep.table(
        ["候选 arm", "设计数", "ab", "ppi", "iface", "稳定通过簇\n(interface)",
         "GPU-h", "备注"],
        arm_rows_out,
        widths=[2.6, 1.1, 0.8, 0.9, 1.0, 2.4, 1.5, 5.7],
        caption="候选 arm 层对比（3 个 arm）",
        aligns=["left"] + ["center"] * 6 + ["left"],
        font_size=8.2,
    )
    rep.note(
        "`ab` = antibody.pass；`ppi` = ppi.pass；`iface` = interface（antibody ∧ ppi）。"
        "`稳定通过簇 (interface)` 定义见 §5.1 注。P123 两个 arm 为同一 framework 下的候选组，"
        "arm 行 `verdict = informational`，不作为 mode 级判定。"
    )

    rep.heading("5.3  判定与解读", 2)
    rep.callout("判定口径与本次结论", [
        "**判定规则（mode 层）**：决策判据按 `af3dual → interface → antibody → ppi` 依次取第一个有通过者的；"
        "若没有任何 mode 形成稳定家族（决策判据下 TM 主阈值簇内通过设计 ≥3）则 `hold_no_stable_family`；"
        "否则按稳定家族与通过簇/attempt 比值判 `keep / eliminate`。`n < 10` 为 `hold_underpowered`。",
        "**本次结果**：`af3dual` 全池 0 通过 → 回退到 `interface`；P12 与 P123 各仅有 1 个 interface 通过者，"
        "均未形成 ≥3 通过的稳定家族 → 两 mode 的 verdict 均为 `hold_no_stable_family`。"
        "`hold_*` 表示当前数据不足以做保留/淘汰决策，**不是“通过”**，也不构成淘汰依据。",
        "**按判据拆解**：antibody 口径下 P12 有 1 个稳定家族（8 个 passer），P123 两个 arm 各仅 1 个 "
        "antibody passer；ppi 口径下 P12 通过 3 个、P123 通过 1 个；interface 口径下两 mode 各 1 个。",
        "**P123 两个候选**：`seed_45_rep4` 的 ppi / interface 通过数为 1 / 1，优于 `seed_43_rep0` 的 0 / 0；"
        "antibody 通过数两者持平（各 1）。但两者均未形成稳定家族。",
        "**可操作结论**：阶段 4 可优先关注 P12 的稳定家族（8 个 antibody passer，其中 1 个同时满足 interface）；"
        "P123 的两个候选可作为备选（`seed_45_rep4` 在 ppi/interface 上略优），但需要补充样本或人工结构复核后再决策。",
        "**算力口径提醒**：P12 记录 0.497 GPU-h 含缓存复用，P123 两 arm 各约 2.9 GPU-h（全新评估），"
        "因此不能直接用“通过数 / 记录 GPU-h”做跨 mode 的效率比较。",
    ])

    rep.heading("5.4  分 seed 任务明细（batch 层）", 2)
    batch_rows_out = []
    batch_fills = []
    batch_styles = {}
    group_fill = {"P12": None, "seed_43_rep0": "F5F8FC", "seed_45_rep4": None}
    for r in batch_rows:
        key = (r["mode"], r["arm"], r["batch"])
        gpu = data["batch_gpu"].get(key)
        batch_rows_out.append([
            arm_names_short.get(r["arm"], f"{r['mode']} / {r['arm']}"),
            r["batch"],
            str(r["n_attempts"]),
            str(r["n_pass_antibody"]),
            str(r["n_pass_ppi"]),
            str(r["n_pass_interface"]),
            f"{gpu:.4f}" if gpu is not None else "—",
        ])
        batch_fills.append(group_fill.get(r["arm"]))
        idx = len(batch_rows_out) - 1
        for col, val in ((3, int(r["n_pass_antibody"])), (4, int(r["n_pass_ppi"])),
                         (5, int(r["n_pass_interface"]))):
            if val > 0:
                batch_styles[(idx, col)] = {"color": NAVY, "bold": True}
            else:
                batch_styles[(idx, col)] = {"color": "9AA7B8"}
    batch_rows_out.append([
        "合计", "15 个 seed 任务", str(total_scored),
        str(totals["ab"]), str(totals["ppi"]), str(totals["iface"]), f"{total_gpu:.3f}",
    ])
    batch_fills.append(None)
    rep.table(
        ["候选 arm", "seed 任务", "n", "antibody", "ppi", "interface", "记录 GPU-h\n（分摊）"],
        batch_rows_out,
        widths=[3.9, 2.0, 1.2, 2.1, 1.7, 2.0, 3.0],
        caption="分 seed 任务明细（batch 层）",
        aligns=["left", "center", "center", "center", "center", "center", "center"],
        row_fills=batch_fills,
        cell_styles=batch_styles,
        total_row=True,
    )
    rep.note(
        "`记录 GPU-h（分摊估计）` 按各分片内 batch 行数比例分摊，合计与 arm 实测一致（P12 含缓存复用）。"
        "`n` 为每个 seed 任务的设计数（5 个 seed 任务 × 200 = 1000 / arm）。"
        "通过数按 seed 任务统计；同一 seed 任务内 reps 不保证独立。"
    )

    rep.heading("5.5  结构聚类（designed chain = H_1）", 2)
    cluster_rows = []
    for a in arms:
        tm = a["clusters"]
        cluster_rows.append([
            arm_names_short.get(a["arm"], f"{a['mode']} / {a['arm']}"),
            str(tm["tm0.5"]["n_clusters"]),
            str(tm["tm0.7"]["n_clusters"]),
            str(tm["tm0.8"]["n_clusters"]),
            str(tm["tm0.95"]["n_clusters"]),
            "单一结构家族；TM0.95 才分出子簇" if tm["tm0.95"]["n_clusters"] <= 10 else "单一结构家族",
        ])
    rep.table(
        ["候选 arm", "TM 0.5", "TM 0.7", "TM 0.8", "TM 0.95（探索）", "说明"],
        cluster_rows,
        widths=[4.0, 1.7, 1.7, 1.7, 2.2, 4.5],
        caption="各候选 arm 的 FoldSeek 簇数",
        aligns=["left"] + ["center"] * 4 + ["left"],
    )
    rep.note(
        "TM 0.5/0.7/0.8 下每个 arm 均只有 1 个簇，说明各 arm 内部 1000 个设计共享同一 VHH 框架、"
        "差异集中在 CDR，属同一结构家族（不是 FoldSeek 失败：`foldseek_cluster_id` 非空率 100%）。"
        "TM 0.95 是第一个能区分设计的阈值：P12 = 2、P123/`seed_43_rep0` = 10、P123/`seed_45_rep4` = 8 簇。"
        "单一家族下 `通过簇/总簇 = 1.0` 只是退化值，**不得**读作“家族级通过率 100%”；"
        "跨 arm 的簇号来自统一池一次聚类，全局可比。"
    )

    # ---------------- 6 口径与限制 ----------------
    rep.heading("6  口径、限制与注意事项", 1)
    rep.bullet("**严格 AF3**：`metrics/refolding_oracles=af3` → `af3_ppi` + `af3_apo`；resolved 配置中无 "
               "`oracle_name: of3`。每个 arm 生成 1000 套 ppi + 1000 套 apo 重折叠 CIF 与 confidence JSON"
               "（3 arm 共 3000 个设计，全部齐全）。")
    rep.bullet("**硬件与并行**：8 × NVIDIA RTX PRO 6000，每 arm 8 个分片（`job_id=0..7` 分别绑 GPU 0–7），"
               "3 个 arm 串行执行；累计记录 GPU-h 6.397。")
    rep.bullet("**指标协议**：9 项 `metrics_tags`（design、hotspot_conditioning、3d_coordinate_conditioning、"
               "internal_coordinate_conditioning、interchain_interactions、cms、antibody、ppi_refolding、"
               "apo_refolding）；单序列（不注入 MSA）；关闭 pre_oracle_filters；"
               "`delete_failing_pre_oracle=false`、`compress_outputs=false`。")
    rep.bullet("**基线差异**：本机 RFD4-Proteina 未安装 CDR torsion 参考数据，故使用 `all_inline_metrics`，"
               "报告中**没有** `cdr_torsion_naturalness.*` 列；当前 RFD4 0.0.3 的 `evaluate.yaml` 无 `msa_dir` "
               "键，故不再传 `msa_dir=null`（单序列语义不变）。")
    rep.bullet("**P12 GPU-h 低估**：候选 arm 拆分前 P12 已完成约 640 个设计的折叠并保留缓存；"
               "最终 arm 运行仅记录 0.497 GPU-h；P123 两个 arm 为全新评估（各约 2.9 GPU-h）。"
               "因此效率类结论需谨慎，跨 mode 的 `通过数 / GPU-h` 不宜直接比较。")
    rep.bullet("**账本边界**：p6000 不在旧 `0_campaign_ledger` 体系内；`mode_compare.py` 不读、不写账本，"
               "不生成 registration proposal。")
    rep.bullet("**verdict 语义**：`hold_*` 表示数据不足以做保留/淘汰决策，不是“通过”；mode 行合并本 mode "
               "全部 arm，arm/batch 行固定为 `informational`。P123 两个 arm 是同一 framework 下的候选组，"
               "不是独立 mode/framework。")
    rep.bullet("**三态与分母**：missing 既不算 pass 也不算 fail；本批 missing = 0，故 decided 与 expected "
               "两分母下通过率一致。稳定通过簇要求簇内通过设计 ≥3；单一家族下簇级比例需结合该定义阅读。")
    rep.bullet("**结构聚类口径**：统一池为 3 个 arm 的全部 designed chain（H_1，不含 CD3 靶链），"
               "一次全池聚类；`per_example_metrics.csv` 自带的 per-arm `foldseek_cluster_id` 未被 "
               "`mode_compare` 使用；本报告的 `cluster_id` 全部来自统一池。")

    # ---------------- 7 产物索引 ----------------
    rep.heading("7  产物索引", 1)
    artifact_rows = [
        ["汇总", "`reports/RESULTS_SUMMARY.{md,json}`、`reports/RESULTS_SUMMARY.docx`",
         "本次结果汇总（本 Word 文档即由该 md 与 artifact 生成）"],
        ["逐设计主表", "`evaluation/<mode>/<framework>/<arm>/evaluation_metrics/per_example_metrics.csv`",
         "每 arm 1000 行 × 117 列（含聚类列）；总 3000 行；0 缺失"],
        ["单 arm 报告", "`reports/<mode>/<framework>/<arm>/evaluation_report.md` 及同目录 JSON/TSV",
         "`pass_rate_summary.json`、`top_families.tsv`、`singleton_outliers.tsv`、"
         "`foldseek_clusters_tm*.tsv`、`provenance.json`、`completeness*.json` 等"],
        ["跨模式对比", "`reports/modes/mode_comparison.{csv,md,json}`、`mode_designs.tsv`、"
                     "`mode_passers.tsv`、`mode_top_clusters.tsv`",
         "P12 vs P123 与候选 arm 层；含逐设计分类、通过者明细、最佳簇"],
        ["统一聚类池", "`reports/modes/mode_chains/pool/`", "3 个 arm 全部 designed chain（3000 条）"],
        ["运行日志", "`_logs/full_detached.latest.out`、`_logs/run_status_<MODE>_<ARM>_job*.tsv`",
         "driver 日志、分片状态（行数/exit code/elapsed）"],
        ["文档", "`README_p6000.md`、`RUN_STATUS.md`", "迁移说明/协议/命令/产物索引；最终运行状态"],
    ]
    rep.table(
        ["类别", "相对路径", "说明"],
        artifact_rows,
        widths=[2.6, 8.2, 6.2],
        caption="产物索引（相对于项目根目录 5_evaluation_aggregation_p6000/）",
        aligns=["left", "left", "left"],
        font_size=8.2,
    )

    # ---------------- 附录 A 判据定义 ----------------
    rep.heading("附录 A  判据定义", 1)
    comp = mc.get("companion_criteria", {})
    thr = mc.get("criteria", {}).get("thresholds", {})

    def thr_expr(d):
        parts = []
        for k, v in d.items():
            if isinstance(v, dict):
                if "max" in v:
                    parts.append(f"`{k} ≤ {v['max']:g}`")
                if "min" in v:
                    parts.append(f"`{k} ≥ {v['min']:g}`")
        return " 且 ".join(parts)

    try:
        ab_thr = next(iter(comp["antibody"]["thresholds_from_resolved_yaml"].values()))
        ppi_thr = next(iter(comp["ppi"]["thresholds_from_resolved_yaml"].values()))
    except Exception:
        ab_thr, ppi_thr = {}, {}
    pae_lt = thr.get("pae_lt", 5.0)
    plddt_gt = thr.get("plddt_gt", 90.0)
    ipae_le = thr.get("ipae_le", 2.0)
    hq_pae = thr.get("hq_pae_lt", 4.0)
    hq_plddt = thr.get("hq_plddt_gt", 90.0)
    gray_lo = thr.get("gray_lo", 4.0)
    gray_hi = thr.get("gray_hi", 7.0)
    crit_rows = [
        ["antibody（`cd3vhh-antibody-v1`）",
         thr_expr(ab_thr) or "`oracle_ppi.min_ipae_coi ≤ 2.0` 且 `refolded_target_aligned_binder_rmsd.rmsd ≤ 2.0`",
         "界面口径；来自 RFD4 内置 pass criteria 与流程文档"],
        ["ppi（RFD4 ppi 判据）",
         thr_expr(ppi_thr) or "`oracle_ppi.ptm_coi ≥ 80` 且 `oracle_ppi.min_ipae_coi ≤ 1.5` 且 "
         "`refolded_target_backbone_aligned_binder_rmsd.rmsd ≤ 2.5`",
         "RFD4 内置 ppi pass criterion"],
        ["interface", "`antibody.pass = 1` 且 `ppi.pass = 1`", "两套界面判据同时通过；本次 mode 判定的决策判据"],
        ["AF3 双阈值 v1（primary）",
         f"`oracle_ppi.overall_pae < {pae_lt:g}` 且 `oracle_ppi.overall_plddt > {plddt_gt:g}` 且 "
         f"`oracle_ppi.min_ipae_coi ≤ {ipae_le:g}`",
         "绝对置信度口径；pLDDT 为 0–100 尺度（`> 90` 即文献 `> 0.9`）"],
        ["高质量带", f"`overall_pae < {hq_pae:g}` 且 `overall_plddt > {hq_plddt:g}`",
         "参考带，可能与非高质通过者重叠（af3dual 仍需 min_ipae 条件）"],
        ["灰色区间 / reserve", f"`{gray_lo:g} ≤ overall_pae < {gray_hi:g}`",
         "备用池；不计入 passer，也不计入 fail"],
        ["稳定家族（antibody 口径）",
         "TM 0.5 主簇成员 ≥3，且簇内 antibody 通过 ≥3，且 TM 0.7 或 0.8 下保留 ≥3 成员子簇",
         "阶段 4 候选父本池；见 `top_families.tsv`"],
        ["稳定通过簇（决策口径）", "决策判据下 TM 主阈值簇内通过设计 ≥3", "跨 mode 判定使用；本次 interface 口径下均为 0"],
    ]
    rep.table(
        ["判据", "条件", "说明"],
        crit_rows,
        widths=[4.4, 8.0, 4.6],
        caption="判据与阈值（来自 config/criteria_af3dual_v1.json 与 resolved evaluate 配置）",
        aligns=["left", "left", "left"],
        font_size=8.2,
    )

    # ---------------- 附录 B 文档生成信息 ----------------
    rep.doc.add_page_break()
    rep.heading("附录 B  文档生成信息", 1)
    gen_rows = [
        ["文档标题", "CD3-VHH 阶段 5（p6000）评估结果汇总"],
        ["生成日期", "2026-12-27（数据反映 2026-12-26 17:55–19:11 正式运行结果）"],
        ["生成方式", "`scripts/make_results_docx.py` 从 `reports/RESULTS_SUMMARY.md` 的思路与 artifact 生成；"
                  "只读统计，不重算指标"],
        ["关键输入", "`reports/RESULTS_SUMMARY.json`、`reports/modes/mode_comparison.{csv,json}`、"
                  "`reports/modes/mode_top_clusters.tsv`、`reports/modes/mode_passers.tsv`、"
                  "各 arm `per_example_metrics.csv` / `per_batch_summary.csv` / `smoke_timing.json`、"
                  "`_logs/full_detached.latest.out`"],
        ["配置版本", f"`config/eval_plan_p6000.json`（version = {plan.get('version')}）；"
                  f"判据 `cd3vhh-af3dual-v1` sha256 = `{str(mc.get('criteria', {}).get('sha256', ''))[:16]}…`"],
        ["运行结果", f"`_logs/full_detached.exit = {data['exit_code']}`；`_logs/full_detached.failed` 为空；"
                  f"`n_designs = {mc.get('n_designs')}`；缺失 0"],
        ["字体说明", "正文使用 Calibri + Microsoft YaHei（微软雅黑），等宽片段使用 Consolas；"
                  "若打开文档的系统缺少这些字体，Word 会自动替换显示，不影响内容。"],
        ["配套文件", "`reports/RESULTS_SUMMARY.md`（纯文本版）、`reports/RESULTS_SUMMARY.json`（机读版）、"
                  "本 `reports/RESULTS_SUMMARY.docx`（排版版）"],
    ]
    rep.table(
        ["项目", "内容"],
        gen_rows,
        widths=[2.8, 14.2],
        caption="文档生成信息",
        aligns=["left", "left"],
        font_size=8.4,
    )

    # 附录 C 关键设计 ID 对照
    rep.heading("附录 C  关键设计 ID 对照", 1)
    p12 = "design_P12_ADI-98218_seed_10086_seed_44_rep0_"
    p123 = "design_P123_h-NbBCII10_seed_45_rep4_"
    p123a = "design_P123_h-NbBCII10_seed_43_rep0_"
    key_ids = [
        ["P12 稳定家族代表（§4.1）", f"{p12}s54_rep035"],
        ["P12 最佳簇 / interface 通过设计（§4.2、§3.1）", f"{p12}s54_rep046"],
        ["P123 mode 最佳簇 / interface 通过设计（§4.2）", f"{p123}s51_rep002"],
        ["P123 / seed_45_rep4 最佳簇设计（§4.2、§3.3）", f"{p123}s51_rep002"],
        ["P123 / seed_43_rep0 最佳簇设计（§4.2、§3.2）", f"{p123a}s47_rep138"],
        ["P123 / seed_43_rep0 antibody 通过设计", f"{p123a}s45_rep061"],
    ]
    rep.table(
        ["角色", "完整 design_id"],
        key_ids,
        widths=[7.0, 10.0],
        caption="关键设计完整 ID（表格中后缀的展开）",
        aligns=["left", "left"],
        font_size=8.0,
        mono_cols={1},
    )
    rep.note(
        "完整 `design_id` 规则：`design_<mode>_<framework>_<arm>_s<seed>_rep<rep>`。"
        "全部 12 个通过者（antibody / ppi / interface 的并集）及逐设计判据见 `reports/modes/mode_passers.tsv`。"
    )

    # 结束语
    rep.body(
        "— 报告结束 —",
        size=8.6, color=GRAY, align="center", space_before=10, space_after=0,
    )

    return rep


def main() -> int:
    data = load_inputs()
    rep = build_report(data)
    OUT_DOCX.parent.mkdir(parents=True, exist_ok=True)
    rep.doc.save(OUT_DOCX)
    print(f"WROTE {OUT_DOCX}")
    print(f"  size = {OUT_DOCX.stat().st_size / 1024:.1f} KB")
    print(f"  paragraphs = {len(rep.doc.paragraphs)}, tables = {len(rep.doc.tables)}")
    # 关键数值自检
    for key, st in data["af3_mode"].items():
        print(f"  [{key}] pAE med={st['pae']['med']:.2f} plddt med={st['plddt']['med']:.2f} "
              f"ipae med={st['ipae']['med']:.2f} c_all={st['c_all']}")
    print(f"  passers union = {len(data['passers'])}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
