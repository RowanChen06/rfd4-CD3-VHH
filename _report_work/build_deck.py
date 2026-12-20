# -*- coding: utf-8 -*-
import os
from pptx import Presentation
from pptx.util import Inches, Pt, Emu
from pptx.dml.color import RGBColor
from pptx.enum.text import PP_ALIGN, MSO_ANCHOR
from pptx.enum.shapes import MSO_SHAPE
from pptx.oxml.ns import qn
from lxml import etree

NAVY = RGBColor(0x1A, 0x36, 0x5D)
BLUE = RGBColor(0x2B, 0x6C, 0xB0)
GRAY = RGBColor(0x2D, 0x37, 0x48)
MID = RGBColor(0x4A, 0x55, 0x68)
LIGHT = RGBColor(0xE8, 0xEE, 0xF7)
RED = RGBColor(0xC5, 0x30, 0x30)
WHITE = RGBColor(0xFF, 0xFF, 0xFF)
FIG = r"D:\OO\H200\CD3-VHH\reports\figures"
OUT = r"D:\OO\H200\CD3-VHH\reports\CD3-VHH_汇报_v1.pptx"

prs = Presentation()
prs.slide_width = Inches(13.333)
prs.slide_height = Inches(7.5)
BLANK = prs.slide_layouts[6]

def ea(run, name="微软雅黑"):
    rPr = run._r.get_or_add_rPr()
    for tag in ("a:ea", "a:cs"):
        el = rPr.find(qn(tag))
        if el is None:
            el = etree.SubElement(rPr, qn(tag))
        el.set("typeface", name)

def textbox(slide, x, y, w, h):
    tb = slide.shapes.add_textbox(Inches(x), Inches(y), Inches(w), Inches(h))
    tf = tb.text_frame
    tf.word_wrap = True
    tf.margin_left = 0; tf.margin_right = 0
    tf.margin_top = 0; tf.margin_bottom = 0
    return tb, tf

def para(tf, text, size=16, color=GRAY, bold=False, first=False, space_after=8,
         align=PP_ALIGN.LEFT, line=1.15):
    p = tf.paragraphs[0] if first else tf.add_paragraph()
    p.alignment = align
    p.space_after = Pt(space_after)
    p.line_spacing = line
    r = p.add_run(); r.text = text
    r.font.size = Pt(size); r.font.bold = bold; r.font.color.rgb = color
    r.font.name = "微软雅黑"; ea(r)
    return p

def title(slide, text, sub=None):
    tb, tf = textbox(slide, 0.62, 0.42, 12.1, 0.75)
    para(tf, text, 27, NAVY, bold=True, first=True, space_after=0)
    bar = slide.shapes.add_shape(MSO_SHAPE.RECTANGLE, Inches(0.64), Inches(1.18), Inches(1.5), Inches(0.055))
    bar.fill.solid(); bar.fill.fore_color.rgb = BLUE; bar.line.fill.background()
    bar.shadow.inherit = False
    if sub:
        tb2, tf2 = textbox(slide, 2.3, 1.05, 10.4, 0.4)
        para(tf2, sub, 12, MID, first=True, space_after=0)

def footer(slide, idx, note=""):
    tb, tf = textbox(slide, 0.62, 6.98, 9.5, 0.3)
    para(tf, note, 9, RGBColor(0x9A, 0xA5, 0xB4), first=True, space_after=0)
    tb2, tf2 = textbox(slide, 11.9, 6.98, 0.8, 0.3)
    para(tf2, str(idx), 9, RGBColor(0x9A, 0xA5, 0xB4), first=True, space_after=0, align=PP_ALIGN.RIGHT)

def bullets(slide, x, y, w, h, items, size=15.5, gap=12):
    tb, tf = textbox(slide, x, y, w, h)
    for i, it in enumerate(items):
        if isinstance(it, tuple):
            head, body = it
        else:
            head, body = None, it
        p = tf.paragraphs[0] if i == 0 else tf.add_paragraph()
        p.space_after = Pt(gap); p.line_spacing = 1.22
        r0 = p.add_run(); r0.text = "▪  "
        r0.font.size = Pt(size); r0.font.color.rgb = BLUE; r0.font.bold = True
        r0.font.name = "微软雅黑"; ea(r0)
        if head:
            r1 = p.add_run(); r1.text = head
            r1.font.size = Pt(size); r1.font.bold = True; r1.font.color.rgb = NAVY
            r1.font.name = "微软雅黑"; ea(r1)
        r2 = p.add_run(); r2.text = body
        r2.font.size = Pt(size); r2.font.color.rgb = GRAY
        r2.font.name = "微软雅黑"; ea(r2)
    return tf

def card(slide, x, y, w, h, big, label, color=BLUE):
    sh = slide.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, Inches(x), Inches(y), Inches(w), Inches(h))
    sh.adjustments[0] = 0.08
    sh.fill.solid(); sh.fill.fore_color.rgb = LIGHT
    sh.line.color.rgb = RGBColor(0xC3, 0xD3, 0xE8); sh.line.width = Pt(1)
    sh.shadow.inherit = False
    tf = sh.text_frame; tf.word_wrap = True
    tf.margin_top = Inches(0.18)
    p = tf.paragraphs[0]; p.alignment = PP_ALIGN.CENTER
    r = p.add_run(); r.text = big
    r.font.size = Pt(40); r.font.bold = True; r.font.color.rgb = color
    r.font.name = "微软雅黑"; ea(r)
    p2 = tf.add_paragraph(); p2.alignment = PP_ALIGN.CENTER
    r2 = p2.add_run(); r2.text = label
    r2.font.size = Pt(12.5); r2.font.color.rgb = MID
    r2.font.name = "微软雅黑"; ea(r2)

def picture(slide, name, top, height=None, width=None, left=None):
    p = os.path.join(FIG, name)
    kw = {}
    if height: kw["height"] = Inches(height)
    if width: kw["width"] = Inches(width)
    pic = slide.shapes.add_picture(p, Inches(left if left is not None else 0.62),
                                   Inches(top), **kw)
    if left is None:
        pic.left = Emu(int((prs.slide_width - pic.width) / 2))
    return pic

# ---------------- S1 cover
s = prs.slides.add_slide(BLANK)
bg = s.shapes.add_shape(MSO_SHAPE.RECTANGLE, 0, 0, prs.slide_width, Inches(0.22))
bg.fill.solid(); bg.fill.fore_color.rgb = BLUE; bg.line.fill.background(); bg.shadow.inherit = False
tb, tf = textbox(s, 0.9, 2.15, 11.5, 1.0)
para(tf, "CD3-VHH 项目全流程复盘", 40, NAVY, bold=True, first=True, space_after=0)
tb, tf = textbox(s, 0.9, 3.25, 11.5, 1.1)
para(tf, "用 RFD4-Proteina 做 CD3ε 纳米抗体从头设计", 21, BLUE, first=True, space_after=6)
para(tf, "参数 · 代码 · 结果 · 原理", 21, BLUE, space_after=0)
line = s.shapes.add_shape(MSO_SHAPE.RECTANGLE, Inches(0.92), Inches(4.62), Inches(2.2), Inches(0.05))
line.fill.solid(); line.fill.fore_color.rgb = BLUE; line.line.fill.background(); line.shadow.inherit = False
tb, tf = textbox(s, 0.9, 4.9, 11.5, 1.0)
para(tf, "2026-12-09 ｜ 阶段 0–6 ｜ 数据源 campaign.sqlite：14 输入 · 514 设计 · 5477 条指标观测", 12.5, MID, first=True, space_after=4)
para(tf, "配套文档：reports/CD3-VHH_全流程复盘_v1.md / .docx", 12.5, MID, space_after=0)

# ---------------- S2 numbers
s = prs.slides.add_slide(BLANK)
title(s, "一页纸：三个数字", "全部来自账本与磁盘实盘核对")
card(s, 0.62, 1.75, 3.85, 2.0, "2.4%", "双 oracle 通过率（12 / 500）")
card(s, 4.72, 1.75, 3.85, 2.0, "1", "结构家族数（FoldSeek TM 0.5 单簇）")
card(s, 8.82, 1.75, 3.85, 2.0, "7.06", "全流程 GPU·h（三段合计）", RED)
bullets(s, 0.62, 4.15, 12.1, 2.4, [
    ("瓶颈不在生成，在判别：", "通过者与失败者的热点满足率都是 0.667；AF3 重折叠一次砍掉 97.6%。"),
    ("多样性坍缩：", "500 个设计 → 1 个表位、1 套 paratope；序列 474 种，骨架只有 1 种。"),
    ("精修“66.7% 提升”含噪声：", "145 个零突变子代中仍有 108 个（74.5%）被判改进——同一序列、只有坐标抖动。"),
], size=15)

# ---------------- S3 funnel
s = prs.slides.add_slide(BLANK)
title(s, "三段漏斗：每一段都掉一个数量级")
picture(s, "fig1_funnel.png", 1.55, height=4.75)
footer(s, 3, "注：首轮 pilot 为账本口径（14 设计 / 1 通过）；70 任务是 2026-12-02 的复跑，未入账")

# ---------------- S4 pipeline
s = prs.slides.add_slide(BLANK)
title(s, "流水线：生成与评估解耦", "生成阶段不跑 AF3；评估阶段用逐字相同的尺子")
steps = [
    ("阶段 2", "输入构建", "14 份带注解 CIF\n7 框架 × 2 表位", "0"),
    ("阶段 3", "pilot", "14 设计 / 1 通过\n70 任务复跑 0 通过", "0.60"),
    ("阶段 4", "扩产", "5 批 × 100 = 500\n4 卡分片 · metrics=none", "2.17"),
    ("阶段 5", "双 oracle 评估", "500 × (AF3 ppi + apo)\nFoldSeek 聚类", "1.95"),
    ("阶段 6", "partial diffusion", "12 父本 × 3 档 × 12\n= 432 子代", "2.35"),
]
x0, w, gap = 0.62, 2.28, 0.22
for i, (tag, name, body, gpu) in enumerate(steps):
    x = x0 + i * (w + gap)
    sh = s.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, Inches(x), Inches(1.95), Inches(w), Inches(2.35))
    sh.adjustments[0] = 0.07
    sh.fill.solid(); sh.fill.fore_color.rgb = LIGHT
    sh.line.color.rgb = RGBColor(0xC3, 0xD3, 0xE8); sh.shadow.inherit = False
    tf = sh.text_frame; tf.word_wrap = True
    tf.margin_top = Inches(0.14); tf.margin_left = Inches(0.12); tf.margin_right = Inches(0.1)
    p = tf.paragraphs[0]; p.alignment = PP_ALIGN.LEFT
    r = p.add_run(); r.text = tag; r.font.size = Pt(11); r.font.color.rgb = BLUE; r.font.bold = True
    r.font.name = "微软雅黑"; ea(r)
    p = tf.add_paragraph()
    r = p.add_run(); r.text = name; r.font.size = Pt(15); r.font.color.rgb = NAVY; r.font.bold = True
    r.font.name = "微软雅黑"; ea(r)
    for ln in body.split("\n"):
        p = tf.add_paragraph(); p.space_before = Pt(4)
        r = p.add_run(); r.text = ln; r.font.size = Pt(10.5); r.font.color.rgb = MID
        r.font.name = "微软雅黑"; ea(r)
    p = tf.add_paragraph(); p.space_before = Pt(10)
    r = p.add_run(); r.text = gpu + " GPU·h"; r.font.size = Pt(10.5); r.font.color.rgb = RED
    r.font.name = "微软雅黑"; ea(r)
    if i < len(steps) - 1:
        ar = s.shapes.add_shape(MSO_SHAPE.RIGHT_ARROW, Inches(x + w + 0.02), Inches(2.92), Inches(0.18), Inches(0.4))
        ar.fill.solid(); ar.fill.fore_color.rgb = BLUE; ar.line.fill.background(); ar.shadow.inherit = False
bullets(s, 0.62, 4.75, 12.1, 1.9, [
    ("账本贯穿：", "inputs → config_snapshots → runs → designs → oracle_evaluations → metrics → passers，只读校验 sha256。"),
    ("四步评估：", "软链农场（500 个扁平 CIF）→ 4 分片 AF3 → 聚合和聚类 → post_eval，每步都有硬断言。"),
], size=14.5)

# ---------------- S5 model principles
s = prs.slides.add_slide(BLANK)
title(s, "模型在生成什么：三套表征 + 一个采样日程")
bullets(s, 0.62, 1.7, 6.15, 4.9, [
    ("三套耦合表征：", "主链 Cα 框架 / 局部（侧链）坐标 / 逐残基序列分布。输出 CIF 直接带 28 列 condition_sequence-probability。"),
    ("两套探索温度：", "主链 tsr_k=16、σ=3；侧链 tsr_k=4、σ=12 —— 主链“大步走”，侧链“多试探”。"),
    ("60 步怎么花：", "5 轮 recycle [10,9][10,8][10,5][20,3][10,2]，模型知道“还剩几轮”。"),
    ("条件怎么给：", "hotspot 原子 + 坐标组 + src-coordinate-conditioned-region；框架来自输入，CDR 用 sentinel 挖空。"),
    ("partial diffusion：", "f=0.15/0.25/0.35 → 9/15/21 步 → 实测改 0.26/1.33/2.29 个残基。"),
], size=14)
box = s.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, Inches(6.95), Inches(1.7), Inches(5.75), Inches(2.75))
box.adjustments[0] = 0.05
box.fill.solid(); box.fill.fore_color.rgb = LIGHT
box.line.color.rgb = RGBColor(0xC3, 0xD3, 0xE8); box.shadow.inherit = False
tf = box.text_frame; tf.word_wrap = True
tf.vertical_anchor = MSO_ANCHOR.TOP
tf.margin_left = Inches(0.3); tf.margin_top = Inches(0.25); tf.margin_right = Inches(0.25)
para(tf, "模型学到的不是序列模体，是拓扑", 15, NAVY, bold=True, first=True, space_after=10)
for t in ["12 个通过者用同一套 paratope：",
          "CDR1 的 V33 ／ FR2 hallmark 的 Y37-Q44-R45-F47 ／ CDR2 的 A50-D56-D58-Y59-D61 ／ CDR3 的 98–104、V106、W108",
          "→ 换 CDR 序列仍能过；失败者是“接触少而散”，没有形成这套夹持。"]:
    para(tf, t, 11.5, MID, space_after=8)
footer(s, 5, "所有参数来自 3_small_generate_eval/.../hydra/.hydra/config.yaml（569 行 resolved 配置）")

# ---------------- S6 parameters
s = prs.slides.add_slide(BLANK)
title(s, "关键参数：三个阶段的“旋钮”")
cols = [
    ("生成（阶段 3/4/6）", [("nsteps", "60"), ("batch_size", "1 / 25 / 12"), ("num_replicates", "1 / 100 / 12"),
                          ("seed", "42 / 42–61 / 6400+10r+i"), ("sampling_transforms", "P3 采样 → 精修禁用")]),
    ("评估（阶段 5）", [("oracle", "af3_ppi + af3_apo"), ("分片", "4 × 125，错峰 70 s"),
                      ("pre_oracle_filters", "移除"), ("msa_dir", "null（单序列）"), ("cleanup_chains", "false（留待复算）")]),
    ("判据", [("antibody", "ipae ≤ 2.0 且 rmsd ≤ 2.0"), ("ppi", "ptm ≥ 80 且 ipae ≤ 1.5 且 rmsd ≤ 2.5"),
             ("FoldSeek", "TM 0.5 / 0.7 / 0.8 / 0.95"), ("refine_keep_v1", "6 条 OR")]),
]
for ci, (head, rows) in enumerate(cols):
    x = 0.62 + ci * 4.12
    tb, tf = textbox(s, x, 1.65, 3.9, 0.45)
    para(tf, head, 15, BLUE, bold=True, first=True, space_after=0)
    for ri, (k, v) in enumerate(rows):
        y = 2.2 + ri * 0.92
        tb, tf = textbox(s, x, y, 3.9, 0.85)
        p = tf.paragraphs[0]; p.space_after = Pt(2)
        r = p.add_run(); r.text = k; r.font.size = Pt(12); r.font.bold = True; r.font.color.rgb = NAVY
        r.font.name = "Consolas"; ea(r, "微软雅黑")
        p2 = tf.add_paragraph()
        r2 = p2.add_run(); r2.text = v; r2.font.size = Pt(10.5); r2.font.color.rgb = MID
        r2.font.name = "微软雅黑"; ea(r2)
footer(s, 6, "为什么这些参数不能乱改：unconditional_refolding 会让 refolded_* 整列静默消失；developability 缺容器会连带丢弃该设计全部指标")

# ---------------- S7 result: ipae
s = prs.slides.add_slide(BLANK)
title(s, "结果 1：界面 PAE 是双峰，不是渐变", "≤2 Å 只有 20 个；2–5 Å 只有 10 个；15–25 Å 有 409 个")
picture(s, "fig2_ipae.png", 1.6, height=4.6)
bullets(s, 0.62, 6.15, 12.1, 0.7, [("含义：", "这不是“再多跑几轮就能挑出更好的”分布，而是二值的成功/失败生成过程。")], size=13)

# ---------------- S8 result: epitope
s = prs.slides.add_slide(BLANK)
title(s, "结果 2：所有通过者落在同一表位、用同一套 paratope")
picture(s, "fig5_epitope.png", 1.55, height=4.0)
bullets(s, 0.62, 5.6, 12.1, 1.3, [
    ("靶点侧：", "12/12 命中 E9、E30–E34、E57、E78–E82、E85、E87；CD3δ 几乎不碰（5 个 0 接触，其余 ≤3 个）→ CD3ε 特异。"),
    ("判别量：", "通过者 34.7 个原子对 / 18 个残基；随机失败者 20.4 个 / 32 个残基（更少、更浅、更散）。"),
    ("热点：", "P3（E105）在 12 个通过者里零直接接触，热点满足率恒为 2/3 —— 第三个热点是“装饰”。"),
], size=12.5, gap=6)

# ---------------- S9 result: refine
s = prs.slides.add_slide(BLANK)
title(s, "结果 3：精修 66.7% keep，但中位是退化", "回退步数 ↑ → 序列改动 ↑ → keep 率 ↓")
picture(s, "fig4_refine.png", 1.55, height=3.55)
bullets(s, 0.62, 5.3, 12.1, 1.6, [
    ("序列层证据：", "432 子代 0 indel；突变只落在 CDR（CDR1 304 / CDR3 203 / CDR2 53，框架 0）。"),
    ("噪声占比：", "145 个与父本序列完全相同的子代里，108 个（74.5%）仍被判 keep；3 例跨父本序列收敛。"),
], size=13, gap=8)

# ---------------- S10 judgments
s = prs.slides.add_slide(BLANK)
title(s, "八条判断里的三条关键结论", "每条都给证据与机制")
bullets(s, 0.62, 1.7, 12.1, 4.9, [
    ("J1 生成不是瓶颈，判别是瓶颈。", "热点满足率两组相同、pLDDT/pTM 大幅重叠；真正分开的只有重折叠后的界面几何。→ 加 seed 扩产的边际收益很低。"),
    ("J2 多样性坍缩是最大隐性成本。", "500 → 1 家族 / 1 表位 / 1 套 paratope；要新结合模式必须改条件（换支架、换表位、换热点组合）。"),
    ("J5 阈值落在密集区，卡线结论不可复现。", "12→20 个通过只差 0.5 Å；同一 seed 重跑 RMSD 1.4551→2.2138，通过翻成不通过。"),
    ("推论：", "判据必须连续化（分数排序而非通过数）+ 同一设计重复评估取中位。"),
], size=16, gap=16)

# ---------------- S11 next steps
s = prs.slides.add_slide(BLANK)
title(s, "下一步：先把数字做可信，再做多样性，最后回到实验")
blocks = [
    ("P0 1–2 天", ["冻结唯一性/聚类定义", "把 500 个设计的 AF3 指标补进账本", "12 个通过者各重评 3 次，估噪声底"], BLUE),
    ("P1 1–2 周", ["其余 6 个框架各补 50–100 个设计", "补 P123 与 CD3δ 侧表位", "热点组合按几何约束联合筛选"], RGBColor(0x2F, 0x85, 0x5A)),
    ("P2 2–4 周", ["用 inverse folding 做序列重设计", "或对 CDR3 96–105 / CDR1 30–35 做饱和突变", "判据改连续分 + Top-20"], RGBColor(0xB7, 0x79, 0x1A)),
    ("P3 决定成败", ["3–5 个候选做表达 + SPR/BLI + 细胞结合", "CD3δ 阴性对照", "没有实验，所有数字只是“可重折叠”"], RED),
]
for i, (head, items, color) in enumerate(blocks):
    x = 0.62 + (i % 2) * 6.16
    y = 1.62 + (i // 2) * 2.55
    sh = s.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, Inches(x), Inches(y), Inches(5.95), Inches(2.25))
    sh.adjustments[0] = 0.06
    sh.fill.solid(); sh.fill.fore_color.rgb = RGBColor(0xF7, 0xFA, 0xFC)
    sh.line.color.rgb = RGBColor(0xD6, 0xE2, 0xEF); sh.shadow.inherit = False
    tf = sh.text_frame; tf.word_wrap = True
    tf.margin_left = Inches(0.25); tf.margin_top = Inches(0.18); tf.margin_right = Inches(0.2)
    para(tf, head, 14, color, bold=True, first=True, space_after=6)
    for it in items:
        para(tf, "· " + it, 11, MID, space_after=4, line=1.1)

# ---------------- S12 closing
s = prs.slides.add_slide(BLANK)
bg = s.shapes.add_shape(MSO_SHAPE.RECTANGLE, 0, 0, prs.slide_width, Inches(0.22))
bg.fill.solid(); bg.fill.fore_color.rgb = BLUE; bg.line.fill.background(); bg.shadow.inherit = False
tb, tf = textbox(s, 0.9, 2.0, 11.5, 1.2)
para(tf, "三句话带回去", 32, NAVY, bold=True, first=True, space_after=0)
bullets(s, 0.95, 3.2, 11.4, 3.2, [
    ("生成便宜，判别昂贵。", "7 GPU·h 拿到 12 个可重折叠设计；下一步的瓶颈是实验，不是算力。"),
    ("同一个表位只有一个解。", "要不同结合模式，得换条件；加种子只会得到同一家族的更多副本。"),
    ("先让数字可信，再谈优化。", "阈值落在密集区、同 seed 不可复现——“通过数”目前不能当 KPI。"),
], size=16, gap=16)

prs.save(OUT)
print("saved", OUT, len(prs.slides.__iter__.__self__._sldIdLst))
