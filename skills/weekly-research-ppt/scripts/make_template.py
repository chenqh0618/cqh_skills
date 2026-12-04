#!/usr/bin/env python3
"""Regenerate the bundled GMU template from the user-supplied original PPTX."""

import argparse
from copy import deepcopy
from io import BytesIO
from pathlib import Path
from tempfile import TemporaryDirectory

import build_report as deck
from build_report import BLUE, INK, LAYOUT, LINE, MUTED, NAVY, TEAL, rect, style
from PIL import Image, ImageDraw, ImageFont
from pptx import Presentation
from pptx.enum.text import MSO_ANCHOR, PP_ALIGN
from pptx.opc.constants import RELATIONSHIP_TYPE as RT
from pptx.oxml.ns import qn
from pptx.oxml.xmlchemy import OxmlElement
from pptx.parts.slide import SlideLayoutPart
from pptx.shapes.shapetree import SlideShapes
from pptx.util import Inches

ORIGINALS = {
    "cover": "GMU｜封面与章节基础",
    "overview": "GMU｜标题与正文",
    "figure": "GMU｜单图大版式",
    "pair": "GMU｜双图对照",
    "split": "GMU｜图文对照",
    "conclusion": "GMU｜总结与结论",
}


def copy_layout(prs, base):
    master = prs.slide_masters[0]
    package = master.part.package
    part = SlideLayoutPart.load(
        package.next_partname("/ppt/slideLayouts/slideLayout%d.xml"),
        base.part.content_type,
        package,
        base.part.blob,
    )
    ids = {rel.rId: part.relate_to(rel.target_part, rel.reltype) for rel in base.part.rels.values()}
    for node in part._element.iter():
        for attr, value in list(node.attrib.items()):
            if attr.startswith("{http://schemas.openxmlformats.org/officeDocument/2006/relationships}"):
                node.set(attr, ids[value])
    rid = master.part.relate_to(part, RT.SLIDE_LAYOUT)
    lst = master._element.sldLayoutIdLst
    entry = OxmlElement("p:sldLayoutId")
    entry.set("id", str(max(int(v.get("id")) for v in lst) + 1))
    entry.set(qn("r:id"), rid)
    lst.append(entry)
    return part.slide_layout


def field(
    shapes,
    key,
    prompt,
    x,
    y,
    w,
    h,
    size=18,
    color=INK,
    bold=False,
    kind="body",
    align=PP_ALIGN.LEFT,
    top=False,
):
    s = shapes.add_textbox(Inches(x), Inches(y), Inches(w), Inches(h))
    s.name = "w." + key
    style(s.text_frame, prompt, size, color, bold, align)
    if top:
        s.text_frame.vertical_anchor = MSO_ANCHOR.TOP
    ph = OxmlElement("p:ph")
    ph.set("type", kind)
    ph.set("idx", str(s.shape_id))  # unique in this layout, including a new layout copied from GMU
    ph.set("hasCustomPrompt", "1")
    s._element.nvSpPr.nvPr.append(ph)
    return s


def label(shapes, name, x, y, w, h, size=15, color=BLUE):
    return deck.text_box(shapes, name, x, y, w, h, name, size, color, True)


def header(shapes):
    field(shapes, "section", "章节与页型", 4.02, 0.29, 7.59, 0.39, 13, MUTED, align=PP_ALIGN.RIGHT)


def takeaway(shapes):
    field(shapes, "takeaway", "本页判断或适用条件", 0.82, 6.45, 11.70, 0.43, 16, NAVY, True)


def create_layout(prs, kind, skyline, sky_crop):
    base = prs.slide_layouts.get_by_name(ORIGINALS.get(kind, "GMU｜基础正文"))
    layout = base if kind in ORIGINALS else copy_layout(prs, base)
    layout._element.cSld.set("name", LAYOUT[kind])
    tree = layout._element.cSld.spTree
    # Original brand images stay on the master. Replace sample furniture and text with editable fields.
    for s in list(layout.shapes):
        if s._element.tag != qn("p:pic"):
            tree.remove(s._element)
    shapes = SlideShapes(tree, layout)
    if kind == "cover":
        pic = shapes.add_picture(BytesIO(skyline), 0, Inches(5.97), prs.slide_width, Inches(1.53))
        pic.name = "广州医科大学校园线稿"
        pic.crop_left, pic.crop_top, pic.crop_right, pic.crop_bottom = sky_crop
        rect(shapes, 0.72, 2.02, 0.075, 2.66, NAVY, "封面色条")
        field(shapes, "title", "科研工作汇报", 1.05, 2.00, 11.34, 0.98, 45, NAVY, True, "title")
        field(shapes, "span", "起始日期  —  结束日期", 1.08, 3.17, 11.0, 0.64, 27, BLUE)
        field(shapes, "byline", "汇报人及资料截止时间", 1.09, 4.03, 11.65, 0.50, 17, MUTED)
        return
    header(shapes)
    rect(shapes, 0.60, 7.075, 12.13, 0.012, LINE, "页脚线")
    if kind == "background":
        rect(shapes, 0.60, 1.13, 12.13, 1.80, NAVY, "原模板深蓝章节带")
        rect(shapes, 0.60, 1.13, 0.11, 1.80, TEAL, "章节色条")
        field(shapes, "title", "本章研究问题", 0.93, 1.35, 11.46, 0.69, 32, "FFFFFF", True, "title")
        field(shapes, "question", "本期具体要回答什么", 0.96, 2.17, 11.35, 0.49, 20, "E0ECF6")
        rect(shapes, 6.63, 3.39, 0.017, 2.38, LINE, "背景分栏线")
        label(shapes, "已有认识", 0.67, 3.37, 5.63, 0.38)
        label(shapes, "本期切入点", 6.97, 3.37, 5.60, 0.38, color=TEAL)
        field(shapes, "context", "交代已有观察及研究背景", 0.67, 3.95, 5.62, 2.13, 21, top=True)
        field(shapes, "gap", "指出关键缺口与本期推进理由", 6.97, 3.95, 5.60, 2.13, 21, top=True)
        takeaway(shapes)
        return
    field(shapes, "title", "用一句话概括本页", 0.60, 1.02, 12.10, 0.68, 31, NAVY, True, "title")
    field(shapes, "lead", "说明研究对象、比较或本页任务", 0.63, 1.79, 12.02, 0.43, 18, MUTED)
    rect(shapes, 0.60, 2.32, 12.13, 0.012, LINE, "标题分隔线")
    rect(shapes, 0.60, 2.305, 0.72, 0.043, TEAL, "标题色条")
    takeaway(shapes)
    if kind in {"overview", "matrix", "actions", "flow"}:
        field(shapes, "canvas", "可编辑的流程或证据表", 0.60, 2.62, 12.13, 3.52, 18)
    elif kind in {"figure", "pair", "split"}:
        areas = {"figure": [(0.63, 12.04)], "pair": [(0.63, 5.83), (6.83, 5.83)], "split": [(0.63, 7.21)]}[
            kind
        ]
        for j, (x, w) in enumerate(areas, 1):
            field(shapes, "image" + str(j), "插入实际研究图", x, 2.51, w, 3.47, 16, kind="pic")
            field(shapes, "caption" + str(j), "图注、比较对象和单位", x, 6.02, w, 0.34, 13, MUTED)
        if kind == "split":
            rect(shapes, 8.16, 2.55, 0.016, 3.69, LINE, "解读分隔线")
            label(shapes, "读图与解读", 8.46, 2.67, 4.17, 0.43, color=TEAL)
            field(shapes, "reading", "写出观察、解释及其边界", 8.46, 3.34, 4.14, 2.68, 19, top=True)
    elif kind == "conclusion":
        rect(shapes, 0.60, 2.58, 12.13, 1.23, NAVY, "结论底色")
        field(shapes, "finding", "由证据支持的阶段判断", 0.87, 2.67, 11.53, 1.02, 24, "FFFFFF", True)
        label(shapes, "支持依据与适用范围", 0.65, 4.10, 5.75, 0.40)
        label(shapes, "局限与待验证问题", 6.93, 4.10, 5.58, 0.40, color=TEAL)
        rect(shapes, 6.63, 4.13, 0.015, 1.81, LINE, "结论分栏线")
        field(shapes, "basis", "哪些观察支持该判断", 0.65, 4.75, 5.72, 1.47, 19, top=True)
        field(shapes, "limit", "指出可改变判断的不确定性", 6.93, 4.75, 5.61, 1.47, 19, top=True)


def illustration_assets(original, folder):
    fontfile = deck.subprocess.check_output(["fc-match", "-f", "%{file}", deck.FONT], text=True)

    def font(n):
        return ImageFont.truetype(fontfile, n)

    names = ["单图大版式", "双图对照", "四图组版式", "图文对照"]
    layouts = [original.slide_layouts.get_by_name("GMU｜" + name) for name in names]
    chart = Image.new("RGB", (1510, 490), "white")
    draw = ImageDraw.Draw(chart)
    draw.text((43, 7), "原模板各版式可容纳的图片数", font=font(39), fill="#162C53")
    for i, (name, layout) in enumerate(zip(names, layouts)):
        y = 104 + i * 91
        count = sum(s._element.ph_type.xml_value == "pic" for s in layout.placeholders)
        draw.text((46, y), name, font=font(33), fill="#23405C")
        draw.rounded_rectangle(
            (335, y + 5, 335 + count * 240, y + 45),
            radius=5,
            fill="#286F75" if name == "图文对照" else "#406F98",
        )
        draw.text((357 + count * 240, y - 1), f"{count} 幅", font=font(31), fill="#18354F")
    chart.save(folder / "版式图位.png")
    for name, layout in zip(names, layouts):
        if name == "四图组版式":
            continue
        img = Image.new("RGB", (980, 552), "#FFFFFF")
        d = ImageDraw.Draw(img)
        d.rounded_rectangle((3, 3, 976, 548), radius=11, fill="#FCFDFE", outline="#A2B7C7", width=4)
        W, H = original.slide_width, original.slide_height
        for s in layout.placeholders:
            idx = s.placeholder_format.idx
            if idx not in {1, 2, 4, 5, 6}:
                continue
            x, y, w, h = (s.left * 980 / W, s.top * 552 / H, s.width * 980 / W, s.height * 552 / H)
            if idx in {1, 2}:
                d.rounded_rectangle(
                    (x, y + 4, x + w * (0.55 if idx == 1 else 0.77), y + h * 0.68 + 4),
                    radius=2,
                    fill="#284B72" if idx == 1 else "#B8C9D7",
                )
            else:
                pic = s._element.ph_type.xml_value == "pic"
                d.rounded_rectangle(
                    (x, y, x + w, y + h),
                    radius=4,
                    fill="#DCEAF3" if pic else "#E1F1ED",
                    outline="#B8C9D7",
                    width=2,
                )
                text = "研究图" if pic else ("解读" if idx == 6 else "本页要点")
                d.text(
                    (x + w / 2, y + h / 2),
                    text,
                    font=font(28 if pic or idx == 6 else 20),
                    fill="#28556F",
                    anchor="mm",
                )
        img.save(folder / (name + ".png"))


def sample_data():
    ref = "原始《模板.pptx》中的 GMU 命名母版。图位数由图片占位符统计，布局示意由其实际坐标绘制。"

    def item(**kw):
        for image in kw.get("images", []):
            image["source"] = ref
        return dict(kw, sources=[ref])

    return {
        "period": {"start": "2000-01-03", "end": "2000-01-09", "as_of": "2000-01-07T12:00:00+08:00"},
        "chapters": [
            {
                "title": "为研究问题选择图文版式",
                "short_title": "图文版式",
                "summary": "根据比较任务、图面空间和解读需求选择结果页。",
                "work": [
                    item(label="盘点原模板中的图片占位符", status="已核对"),
                    item(label="对照原版式的图片与解读区域", status="已核对"),
                ],
                "background": item(
                    question="一个结果需要多大的图，又需要多少文字才能讲清楚？",
                    context="组会听众需要看清比较对象、坐标和变化方向。相同的研究图，展示空间会影响读图体验。",
                    gap="原模板提供多种图文版式。本章用实际图框说明单图、并列比较和图旁解读的选择依据。",
                    takeaway="本章示范如何从一个具体问题出发，组织方法、证据、结论和行动。",
                ),
                "methods": [
                    item(
                        layout="flow",
                        title="从原始母版读取图框和文本区",
                        lead="保留可以回查的版式名称和占位符位置。",
                        steps=[
                            {"label": "定位版式", "text": "在源文件的幻灯片母版中找到四种图文布局。"},
                            {
                                "label": "核对图位",
                                "text": "按图片占位符的类型计数，记录每个图框的位置和宽高。",
                            },
                            {"label": "比较用途", "text": "结合图框数量与旁侧文字空间，判断适合的比较任务。"},
                        ],
                        takeaway="同样的流程可替换为本期研究实际使用的输入、处理与验证步骤。",
                    )
                ],
                "results": [
                    item(
                        layout="figure",
                        title="四种图文版式可容纳一至四幅图",
                        lead="统计对象为原始母版中的图片占位符。",
                        images=[
                            {
                                "path": "版式图位.png",
                                "caption": "每个横条代表一种原始版式，数值为图片占位符个数。",
                            }
                        ],
                        takeaway="四图组的图位最多，选用时仍需检查每幅图的轴标和图例。",
                    ),
                    item(
                        layout="pair",
                        title="并排比较改变了单幅图的可用宽度",
                        lead="两个示意图按相同画幅与比例绘制。",
                        images=[
                            {"path": "单图大版式.png", "caption": "单图版式｜横向空间集中在一幅图。"},
                            {"path": "双图对照.png", "caption": "双图对照｜两个图框并排分布。"},
                        ],
                        takeaway="展示同一比较的两个条件时，可用并排版式并统一坐标和比例。",
                    ),
                    item(
                        layout="split",
                        title="图文对照为读图线索留出独立区域",
                        lead="用一幅主图带领听众找到需要讨论的观察。",
                        images=[{"path": "图文对照.png", "caption": "原版式示意｜左侧图片，右侧解读。"}],
                        reading="左侧放关键图。右侧先指出比较对象，再解释最重要的变化和适用条件。",
                        takeaway="把听众需要的读图线索留在页面上，原始来源与详细说明放在备注。",
                    ),
                    item(
                        layout="matrix",
                        title="将不同的展示任务对应到合适版式",
                        lead="对照表也适用于梳理调查研究中的来源、共识与分歧。",
                        columns=["展示任务", "适合的版式", "核查要点"],
                        rows=[
                            ["呈现复杂主图", "单图大版式", "检查最小字号和图例。"],
                            ["比较两个条件", "双图对照", "统一量纲、排序与颜色。"],
                            ["解释关键观察", "图文对照", "让解读与图中位置对应。"],
                        ],
                        takeaway="调查研究可将列替换为来源、发现和限制，每行保留可定位的依据。",
                    ),
                ],
                "conclusions": [
                    item(
                        title="根据比较任务和读图难度选择版式",
                        lead="结论页同时交代判断依据与适用边界。",
                        finding="单图、双图和图文对照分别服务于不同的读图任务。",
                        basis="原模板中的图框数量、宽度和文字区位置可以直接核查。",
                        limit="真实数据图的标签密度和投影条件仍须在成稿中核对。",
                        takeaway="可用本页结构分别呈现数据支持的判断和需要进一步验证的问题。",
                    )
                ],
                "actions": [
                    {"task": "将实际研究图置入所选版式", "done": "轴标、单位和样本分组清晰可读。"},
                    {"task": "用放映尺寸检查解读与图例", "done": "每条观察都能对应到图中位置和原始来源。"},
                ],
            }
        ],
        "coverage": [
            {
                "scope": "原始模板",
                "detail": "核查母版图框、几何位置及原有的学校标识与校园线稿。",
                "sources": [ref],
            }
        ],
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("original", type=Path)
    p.add_argument("output", type=Path)
    args = p.parse_args()
    if args.original.resolve() == args.output.resolve():
        p.error("输出应为独立的优化模板")
    prs = Presentation(str(args.original))
    skyline = next(s for s in prs.slides[0].shapes if s._element.tag == qn("p:pic"))
    crop = (skyline.crop_left, skyline.crop_top, skyline.crop_right, skyline.crop_bottom)
    blob = skyline.image.blob
    # The supplied GMU file has an empty notes master. Restore native notes placeholders.
    if not prs.notes_master.shapes:
        for shape in Presentation().notes_master.shapes:
            prs.notes_master._element.cSld.spTree.append(deepcopy(shape._element))
    with TemporaryDirectory(prefix="weekly-layouts-") as tmp:
        folder = Path(tmp)
        illustration_assets(prs, folder)
        deck.clear_slides(prs)
        for kind in LAYOUT:
            create_layout(prs, kind, blob, crop)
        deck.report_into(prs, sample_data(), folder)
    cover = prs.slides[0]
    for s in cover.shapes:
        if s.name in {"w.span", "w.byline"}:
            s.text_frame.paragraphs[0].runs[0].text = {
                "w.span": "起始日期  —  结束日期",
                "w.byline": "汇报人     |     资料截止时间",
            }[s.name]
    cover.notes_slide.notes_text_frame.text = (
        "填写实际汇报周期、汇报人及资料截止时间。示范章节的数据来自原模板本身。"
    )
    prs.core_properties.title = "科研工作汇报 · 组会模板"
    prs.core_properties.subject = "研究背景、方法、主要结果、结论与行动"
    prs.core_properties.author = "cqh"
    prs.core_properties.comments = "由用户提供的 GMU 模板派生。"
    prs.save(str(args.output))
    print(args.output)


if __name__ == "__main__":
    main()
