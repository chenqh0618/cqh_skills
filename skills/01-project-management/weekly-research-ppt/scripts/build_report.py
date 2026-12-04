#!/usr/bin/env python3
"""Build a weekly report from reviewed evidence and the bundled PowerPoint layouts."""

import argparse
import json
import os
import subprocess
from copy import deepcopy
from datetime import date
from pathlib import Path
from tempfile import NamedTemporaryFile

from collect import Window, local_time
from PIL import Image, ImageFont
from pptx import Presentation
from pptx.dml.color import RGBColor
from pptx.enum.shapes import MSO_SHAPE
from pptx.enum.text import MSO_ANCHOR, MSO_AUTO_SIZE, PP_ALIGN
from pptx.oxml.ns import qn
from pptx.oxml.xmlchemy import OxmlElement
from pptx.util import Inches, Pt

ASSET = Path(__file__).resolve().parents[1] / "assets/科研周报模板.pptx"
FONT = "Noto Sans CJK SC"
NAVY, BLUE, TEAL = "162C53", "315F88", "276F75"
INK, MUTED, PALE, LINE = "18354F", "466279", "EDF3F8", "C8D7E2"
LAYOUT = {
    "cover": "周报｜封面",
    "overview": "周报｜工作总览",
    "background": "周报｜研究背景",
    "flow": "周报｜方法流程",
    "figure": "周报｜单图大版式",
    "pair": "周报｜双图对照",
    "split": "周报｜图文解读",
    "matrix": "周报｜证据对照",
    "conclusion": "周报｜结论与行动",
    "actions": "周报｜下一步行动",
}


def clear_slides(prs):
    ids = prs.slides._sldIdLst
    for item in list(ids):
        prs.part.drop_rel(item.rId)
        ids.remove(item)


def rect(shapes, x, y, w, h, color, name):
    s = shapes.add_shape(MSO_SHAPE.RECTANGLE, Inches(x), Inches(y), Inches(w), Inches(h))
    s.name = name
    s.fill.solid()
    s.fill.fore_color.rgb = RGBColor.from_string(color)
    s.line.fill.background()
    return s


def style(frame, text, size, color=INK, bold=False, align=PP_ALIGN.LEFT):
    frame.clear()
    frame.word_wrap = True
    frame.auto_size = MSO_AUTO_SIZE.NONE
    frame.vertical_anchor = MSO_ANCHOR.MIDDLE
    frame.margin_top = frame.margin_bottom = frame.margin_left = frame.margin_right = 0
    for i, line in enumerate(text.split("\n")):
        p = frame.add_paragraph() if i else frame.paragraphs[0]
        p.alignment = align
        p.space_before = p.space_after = Pt(0)
        p.line_spacing = Pt(size * 1.28)
        props = p._p.get_or_add_pPr()
        props.set("marL", "0")
        props.set("indent", "0")
        props.insert_element_before(OxmlElement("a:buNone"), "a:tabLst", "a:defRPr", "a:extLst")
        p.text = line
        for font in (p.font, *(r.font for r in p.runs)):
            font.name, font.size, font.bold = FONT, Pt(size), bold
            font.color.rgb = RGBColor.from_string(color)
            for tag in ("a:ea", "a:cs"):
                node = font._element.find(qn(tag))
                if node is None:
                    node = OxmlElement(tag)
                    font._element.append(node)
                node.set("typeface", FONT)


_font_path = None
_fonts = {}


def lines_needed(text, width, size):
    global _font_path
    if _font_path is None:
        _font_path = subprocess.check_output(["fc-match", "-f", "%{file}", FONT], text=True).strip()
    if size not in _fonts:
        _fonts[size] = ImageFont.truetype(_font_path, round(size * 2))
    font = _fonts[size]
    max_width = width * 72 * 2 * 0.97
    n = 0
    for paragraph in text.split("\n"):
        if font.getlength(paragraph) <= max_width:
            n += 1
            continue
        line_width = 0
        n += 1
        for char in paragraph:
            w = font.getlength(char)
            if line_width and line_width + w > max_width:
                n += 1
                line_width = 0
            line_width += w
    return n


def check_fit(text, width, height, size, field):
    if text and lines_needed(text, width, size) * size * 1.28 > height * 72 + 1:
        raise ValueError(f"文字超出「{field}」可用空间，请精简或拆页：{text[:70]}")


def field_text(obj, key):
    value = obj.get(key)
    if not isinstance(value, str) or not value.strip():
        raise ValueError(f"需要非空文字 {key}：{str(obj)[:95]}")
    return value.strip()


def seq(obj, key, empty=False):
    value = obj.get(key)
    if not isinstance(value, list) or (not value and not empty):
        raise ValueError(f"{key} 需要{'可为空的' if empty else '非空的'}数组")
    return value


def evidence(obj):
    refs = seq(obj, "sources")
    if any(not isinstance(s, str) or not s.strip() for s in refs):
        raise ValueError("每条 sources 须能定位到原始记录")
    return refs


class Page:
    def __init__(self, prs, kind, values, notes, sources=()):
        layout = prs.slide_layouts.get_by_name(LAYOUT[kind])
        if layout is None:
            raise ValueError(f"模板缺少 {LAYOUT[kind]}")
        self.slide = prs.slides.add_slide(layout)
        self.fields = {}
        for base in layout.placeholders:
            if base.name.startswith("w."):
                dest = self.slide.placeholders[base.placeholder_format.idx]
                dest.name = base.name
                self.fields[base.name[2:]] = (dest, base)
        if values.get("takeaway"):
            base = self.fields["takeaway"][1]
            x, y, w, h = (v.inches for v in (base.left, base.top, base.width, base.height))
            shapes = self.slide.shapes
            for decoration in (
                rect(shapes, x - 0.22, y - 0.02, w + 0.43, h + 0.05, PALE, "要点底色"),
                rect(shapes, x - 0.22, y - 0.02, 0.067, h + 0.05, TEAL, "要点色条"),
            ):
                shapes._spTree.insert(2 if decoration.name == "要点底色" else 3, decoration._element)
        for key, value in values.items():
            self.put(key, value)
        note = notes.strip() or "本页用于定位本期研究内容。"
        if sources:
            note += "\n\n依据与定位\n" + "\n".join(dict.fromkeys(sources))
        self.slide.notes_slide.notes_text_frame.text = note
        if kind != "cover":
            n = self.slide.shapes.add_textbox(Inches(12.04), Inches(7.12), Inches(0.67), Inches(0.27))
            n.name = "report-page"
            style(n.text_frame, str(len(prs.slides)), 11, MUTED, align=PP_ALIGN.RIGHT)

    def put(self, key, value):
        target, base = self.fields[key]
        # Copy fonts, margins, alignment and spacing from the editable layout.
        body = deepcopy(base._element.txBody)
        prototype = deepcopy(body.p_lst[0])
        for p in list(body.p_lst):
            body.remove(p)
        text = str(value)
        size = base.text_frame.paragraphs[0].font.size.pt
        check_fit(text, base.width.inches, base.height.inches, size, key)
        for line in text.split("\n"):
            p = deepcopy(prototype)
            run = p.find(qn("a:r"))
            run.find(qn("a:t")).text = line
            body.append(p)
        target._element.replace(target._element.txBody, body)

    def box(self, key):
        target, base = self.fields[key]
        target._element.getparent().remove(target._element)
        return tuple(v.inches for v in (base.left, base.top, base.width, base.height))

    def picture(self, key, path):
        x, y, w, h = self.box(key)
        with Image.open(path) as im:
            px, py = im.size
        scale = min(w / px, h / py)
        dw, dh = px * scale, py * scale
        s = self.slide.shapes.add_picture(
            str(path), Inches(x + (w - dw) / 2), Inches(y + (h - dh) / 2), Inches(dw), Inches(dh)
        )
        s.name = key + " · " + path.name


def text_box(shapes, name, x, y, w, h, text, size, color=INK, bold=False, top=False):
    check_fit(text, w, h, size, name)
    shape = shapes.add_textbox(Inches(x), Inches(y), Inches(w), Inches(h))
    shape.name = name
    style(shape.text_frame, text, size, color, bold)
    if top:
        shape.text_frame.vertical_anchor = MSO_ANCHOR.TOP
    return shape


def flow(page, steps):
    if not 2 <= len(steps) <= 4:
        raise ValueError("流程每页容纳 2 至 4 步，请按方法阶段分页")
    x, y, w, h = page.box("canvas")
    gap = 0.28
    col = (w - gap * (len(steps) - 1)) / len(steps)
    shapes = page.slide.shapes
    for i, item in enumerate(steps):
        left = x + i * (col + gap)
        accent = TEAL if i == len(steps) - 1 else BLUE
        rect(shapes, left, y, col, h, PALE, "流程底色")
        rect(shapes, left, y, col, 0.055, accent, "流程色条")
        text_box(shapes, "步骤序号", left + 0.18, y + 0.19, col - 0.36, 0.37, f"{i + 1:02}", 14, accent, True)
        text_box(
            shapes,
            "方法步骤",
            left + 0.18,
            y + 0.68,
            col - 0.36,
            0.76,
            field_text(item, "label"),
            21,
            NAVY,
            True,
            True,
        )
        text_box(
            shapes,
            "步骤说明",
            left + 0.18,
            y + 1.51,
            col - 0.36,
            h - 1.69,
            field_text(item, "text"),
            17,
            INK,
            top=True,
        )


def column_widths(width, labels, fractions=None):
    if fractions is None:
        fractions = {2: [0.35, 0.65], 3: [0.26, 0.39, 0.35], 4: [0.22, 0.26, 0.26, 0.26]}[len(labels)]
    return [width * f for f in fractions]


def row_height(row, widths):
    return max(0.70, max((lines_needed(s, w - 0.30, 17) * 17 * 1.28 + 14) / 72 for s, w in zip(row, widths)))


def table(page, headings, rows, fractions=None):
    if not 2 <= len(headings) <= 4 or not rows:
        raise ValueError("对照表需要 2 至 4 列及至少 1 行数据")
    if any(len(row) != len(headings) for row in rows):
        raise ValueError("表格每行须与列标题数相同")
    x, y, w, h = page.box("canvas")
    widths = column_widths(w, headings, fractions)
    heights = [0.57] + [row_height(row, widths) for row in rows]
    if sum(heights) > h + 0.015:
        raise ValueError(f"表「{headings[0]}」超出页面，请分为更多页")
    s = page.slide.shapes.add_table(
        len(rows) + 1, len(headings), Inches(x), Inches(y), Inches(w), Inches(sum(heights))
    )
    s.name = "可编辑对照表"
    t = s.table
    for col, width in zip(t.columns, widths):
        col.width = Inches(width)
    for i, row in enumerate([headings, *rows]):
        t.rows[i].height = Inches(heights[i])
        for j, value in enumerate(row):
            cell = t.cell(i, j)
            check_fit(value, widths[j] - 0.30, heights[i] - 0.10, 16 if i == 0 else 17, headings[j])
            cell.fill.solid()
            cell.fill.fore_color.rgb = RGBColor.from_string(
                NAVY if i == 0 else ("F0F5F8" if i % 2 else "FAFCFD")
            )
            style(cell.text_frame, value, 16 if i == 0 else 17, "FFFFFF" if i == 0 else INK, i == 0 or j == 0)
            cell.margin_left = cell.margin_right = Inches(0.15)
            cell.margin_top = cell.margin_bottom = Inches(0.035)
            cell.vertical_anchor = MSO_ANCHOR.MIDDLE
            props = cell._tc.get_or_add_tcPr()
            for tag in ("a:lnL", "a:lnR", "a:lnT", "a:lnB"):
                line = OxmlElement(tag)
                line.set("w", "7500")
                fill = OxmlElement("a:solidFill")
                color = OxmlElement("a:srgbClr")
                color.set("val", "FFFFFF")
                fill.append(color)
                line.append(fill)
                props.append(line)


def table_groups(prs, kind, columns, rows, fractions):
    layout = prs.slide_layouts.get_by_name(LAYOUT[kind])
    canvas = next(shape for shape in layout.placeholders if shape.name == "w.canvas")
    widths = column_widths(canvas.width.inches, columns, fractions)
    group, used = [], 0.57
    for row, refs in rows:
        height = row_height(row, widths)
        if group and used + height > canvas.height.inches:
            yield group
            group, used = [], 0.57
        group.append((row, refs))
        used += height
    if group:
        yield group


def table_pages(prs, kind, common, columns, rows, fractions=None):
    for i, group in enumerate(table_groups(prs, kind, columns, rows, fractions)):
        values = dict(common)
        if i:
            values["title"] += f"（续 {i}）"
        references = [
            f"第 {idx} 行 · {' / '.join(row[:2])}\n" + "\n".join(refs)
            for idx, (row, refs) in enumerate(group, 1)
            if refs
        ]
        page = Page(prs, kind, values, common["lead"], references)
        table(page, columns, [row for row, _ in group], fractions)


def content_page(prs, obj, section, base):
    kind = field_text(obj, "layout")
    if kind not in {"flow", "matrix", "figure", "pair", "split"}:
        raise ValueError(f"未知内容版式 {kind}")
    values = {k: field_text(obj, k) for k in ("title", "lead", "takeaway")}
    values["section"] = section
    refs = list(evidence(obj))
    if kind in {"figure", "pair", "split"}:
        images = seq(obj, "images")
        if len(images) != (2 if kind == "pair" else 1):
            raise ValueError(f"{kind} 的图片数量不符")
        paths = [(base / field_text(item, "path")).resolve() for item in images]
        for index, (item, path) in enumerate(zip(images, paths), 1):
            if not path.is_file():
                raise ValueError(f"找不到图片 {path}")
            values[f"caption{index}"] = field_text(item, "caption")
            refs.append(f"图 {index} · {values[f'caption{index}']}\n" + str(item.get("source") or path))
        if kind == "split":
            values["reading"] = field_text(obj, "reading")
    page = Page(prs, kind, values, obj.get("notes") or values["lead"] + "\n" + values["takeaway"], refs)
    if kind == "flow":
        flow(page, seq(obj, "steps"))
    elif kind == "matrix":
        table(page, seq(obj, "columns"), seq(obj, "rows"))
    else:
        for index, path in enumerate(paths, 1):
            page.picture(f"image{index}", path)


def report_into(prs, data, base):
    period = data["period"]
    win = Window(
        date.fromisoformat(period["start"]), date.fromisoformat(period["end"]), local_time(period["as_of"])
    )
    if period.get("timezone", "Asia/Shanghai") != "Asia/Shanghai":
        raise ValueError("报告周期采用 Asia/Shanghai")
    chapters = seq(data, "chapters", empty=True)
    coverage = seq(data, "coverage")
    span = f"{win.start:%Y.%m.%d}  —  {win.end:%Y.%m.%d}"
    cutoff = min(win.as_of, win.hi)
    if cutoff == win.hi:
        cutoff_text = f"资料截至 {win.end:%Y.%m.%d} 当日结束"
    else:
        cutoff_text = f"资料截至 {cutoff:%Y.%m.%d  %H:%M}（上海时间）"
    title = data.get("title") or "科研工作汇报"
    presenter = data.get("presenter", "").strip()
    Page(
        prs,
        "cover",
        {
            "title": title,
            "span": span,
            "byline": ("汇报人  " + presenter + "     |     " if presenter else "") + cutoff_text,
        },
        "汇报周期 " + span + "。" + cutoff_text,
    )
    inventory = []
    if chapters:
        rows = []
        for chapter in chapters:
            work = seq(chapter, "work")
            refs = [s for item in work for s in evidence(item)]
            rows.append(([field_text(chapter, "title"), field_text(chapter, "summary")], refs))
            for item in work:
                inventory.append(
                    (
                        [chapter["title"], field_text(item, "label"), field_text(item, "status")],
                        evidence(item),
                    )
                )
        table_pages(
            prs,
            "overview",
            {
                "title": "本期工作总览",
                "section": "本期总览",
                "lead": "各研究问题的本期进展",
                "takeaway": "详细工作与来源可在文末的工作索引和各页备注中回查。",
            },
            ["研究主题", "本期进展"],
            rows,
        )
    for i, ch in enumerate(chapters, 1):
        section = f"第 {i} 章  ·  " + ch.get("short_title", ch["title"])
        bg = ch["background"]
        values = {k: field_text(bg, k) for k in ("question", "context", "gap", "takeaway")}
        Page(
            prs,
            "background",
            dict(values, title=ch["title"], section="研究背景   /   " + f"第 {i} 章"),
            bg.get("notes") or values["context"] + "\n" + values["gap"],
            evidence(bg),
        )
        for group, role in (("methods", "方法"), ("results", "主要结果")):
            for item in seq(ch, group):
                content_page(prs, item, role + "   /   " + section, base)
        actions = seq(ch, "actions")
        action_rows = [
            ([field_text(a, "task"), field_text(a, "done")], a.get("sources", [])) for a in actions
        ]
        short = "下一步  ·  " + "  /  ".join(action_rows[0][0]) if len(actions) == 1 else ""
        layout = prs.slide_layouts.get_by_name(LAYOUT["conclusion"])
        bar = next(f for f in layout.placeholders if f.name == "w.takeaway")
        if short and lines_needed(short, bar.width.inches, bar.text_frame.paragraphs[0].font.size.pt) > 1:
            short = ""
        conclusions = seq(ch, "conclusions")
        for j, c in enumerate(conclusions):
            values = {k: field_text(c, k) for k in ("title", "lead", "finding", "basis", "limit")}
            values["section"] = "结论   /   " + section
            values["takeaway"] = short if j == len(conclusions) - 1 and short else c.get("takeaway", "")
            Page(
                prs,
                "conclusion",
                values,
                c.get("notes") or values["finding"] + "\n" + values["limit"],
                evidence(c) + (action_rows[0][1] if j == len(conclusions) - 1 and short else []),
            )
        if not short:
            table_pages(
                prs,
                "actions",
                {
                    "title": "下一步行动",
                    "section": section,
                    "lead": "把待回答的问题落实到可核查的下一步。",
                    "takeaway": ch.get("action_note", ""),
                },
                ["拟采取的行动", "完成或判断标准"],
                action_rows,
                [0.46, 0.54],
            )
    if inventory:
        table_pages(
            prs,
            "overview",
            {
                "title": "本期工作索引",
                "section": "附录",
                "lead": "每项工作的来源按本页行序列在演讲者备注中。",
                "takeaway": "状态对应本期实际进展。",
            },
            ["所属研究主题", "工作或产物", "本期状态"],
            inventory,
            [0.28, 0.50, 0.22],
        )
    coverage_rows = [
        ([field_text(c, "scope"), field_text(c, "detail")], c.get("sources", [])) for c in coverage
    ]
    table_pages(
        prs,
        "overview",
        {
            "title": "资料覆盖" if chapters else "本期未找到可核实的研究进展",
            "section": "资料覆盖",
            "lead": "本次实际核查的资料范围及其限制。",
            "takeaway": "" if chapters else "可在补充运行记录或研究笔记后更新本期汇报。",
        },
        ["资料范围", "核查情况"],
        coverage_rows,
    )
    prs.core_properties.title = title
    prs.core_properties.subject = span
    return f"科研周报_{win.start}_{win.end}.pptx"


def publish(prs, dest):
    dest = dest.expanduser().absolute()
    dest.parent.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile(prefix=".weekly-", suffix=".pptx", dir=dest.parent, delete=False) as temp:
        path = Path(temp.name)
    try:
        prs.save(str(path))
        reopened = Presentation(str(path))
        if len(reopened.slides) != len(prs.slides) or any(not s.has_notes_slide for s in reopened.slides):
            raise ValueError("成品页数或演讲者备注未通过复查")
        version = 1
        while True:
            candidate = dest if version == 1 else dest.with_name(f"{dest.stem}_v{version:02d}{dest.suffix}")
            try:
                os.link(path, candidate)
                return candidate
            except FileExistsError:
                version += 1
    finally:
        path.unlink(missing_ok=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("report", type=Path, help="已人工或由执行技能的代理核查的 JSON 内容稿")
    p.add_argument("--output", type=Path, help="目标 .pptx 或目录，默认当前目录")
    args = p.parse_args()
    try:
        data = json.loads(args.report.read_text())
        prs = Presentation(str(ASSET))
        clear_slides(prs)
        default = report_into(prs, data, args.report.resolve().parent)
        target = args.output or Path.cwd()
        if target.suffix.lower() != ".pptx" or target.is_dir():
            target = target / default
        print(publish(prs, target))
    except (ValueError, KeyError, TypeError, OSError) as error:
        p.exit(2, f"生成失败：{error}\n")


if __name__ == "__main__":
    main()
