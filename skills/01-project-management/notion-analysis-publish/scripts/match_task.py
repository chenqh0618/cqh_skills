"""Read complete Notion rows from one verified project. Never write to Notion."""
import argparse
import json
import re
import sys
from urllib.parse import urlsplit

ID = re.compile(r"(?:[0-9a-f]{32}|[0-9a-f]{8}-(?:[0-9a-f]{4}-){3}[0-9a-f]{12})$", re.I)


def page_id(value):
    path = urlsplit(value).path.rstrip("/").split("/")[-1]
    match = ID.search(path)
    if not match:
        raise ValueError("课题或任务缺少可识别的 Notion 页面 ID")
    return match.group().replace("-", "").lower()


def units(value):
    # Keep hyphens, leading zeroes and the entire token. E3 does not equal E30.
    return {part.upper() for part in re.split(r"[,，、;；/＋+\s]+", value) if part}


def relations(value):
    if not value:
        return set()
    if isinstance(value, str):
        value = json.loads(value) if value.lstrip().startswith("[") else [value]
    if not isinstance(value, list):
        raise ValueError("请先将课题关系规范为页面 URL 数组")
    return {page_id(url) for url in value}


def decide(data, topic, requested, relation="主课题", unit_field="分析单元编号"):
    wanted, parent = units(requested), page_id(topic)
    if not wanted:
        raise ValueError("缺少交付编号，请用标题和稳定来源人工核实")
    if data.get("has_more") is not False or data.get("next_cursor"):
        raise ValueError("请先读完分页并合并结果")
    rows = data["results"]
    if rows and not all(any(k in row for row in rows) for k in (relation, unit_field)):
        raise ValueError("查询未返回所需属性，请核对字段映射与候选记录")
    exact, overlap, unkeyed = {}, {}, {}
    for row in rows:
        ids = units(row.get(unit_field) or "")
        topics = relations(row.get(relation))
        url = row["url"]
        key = page_id(url)
        if parent in topics and not ids:
            unkeyed[key] = url
        elif (parent in topics or not topics) and (wanted & ids):
            if topics == {parent} and ids == wanted:
                exact[key] = url
            else:
                overlap[key] = url
    # Unrelated tasks without identifiers need a title/source check before creation.
    if len(exact) == 1:
        action = "update"
    elif exact or overlap or unkeyed:
        action = "review"
    else:
        action = "create"
    return dict(action=action, exact=list(exact.values()), partial=list(overlap.values()),
                no_units=list(unkeyed.values()))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--topic", required=True)
    parser.add_argument("--units", required=True)
    parser.add_argument("--relation", default="主课题")
    parser.add_argument("--unit-field", default="分析单元编号")
    args = parser.parse_args()
    try:
        result = decide(json.load(sys.stdin), args.topic, args.units, args.relation, args.unit_field)
    except (ValueError, TypeError, KeyError, AttributeError) as exc:
        parser.error(f"输入格式或范围有误，请核对后再决定写入。{exc}")
    print(json.dumps(result, ensure_ascii=False))


if __name__ == "__main__":
    main()
