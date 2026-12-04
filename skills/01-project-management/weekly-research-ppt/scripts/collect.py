#!/usr/bin/env python3
"""Discover local research leads. JSONL records are an index for human/agent review."""

import argparse
import hashlib
import json
import os
import re
import subprocess
import sys
from collections import Counter
from datetime import date, datetime, time, timedelta
from pathlib import Path
from stat import S_ISLNK, S_ISREG
from zoneinfo import ZoneInfo

ZONE = ZoneInfo("Asia/Shanghai")
DAY = timedelta(days=1)
SKIP_DIRS = {
    ".git",
    ".cache",
    ".snakemake",
    ".nextflow",
    ".Rproj.user",
    ".venv",
    "node_modules",
    "__pycache__",
    "site-packages",
    "mambaforge",
    "miniconda3",
    "anaconda3",
    "renv",
    ".pixi",
    ".conda",
    ".stfolder",
    ".stversions",
    ".trash",
}
DATES = re.compile(rb"(?<!\d)(20\d\d)[-/.](\d{1,2})[-/.](\d{1,2})(?!\d)")
STAMP = re.compile(rb'^\s*\{\s*"timestamp"\s*:\s*"([^"]+)"')
BULK = {".bam", ".bai", ".fastq", ".fq", ".cram", ".h5", ".h5ad", ".rds", ".mtx", ".bcf", ".fasta"}
DOCS = {".md", ".org", ".rst", ".log"}
JOURNAL = re.compile(
    r"(?:^|[._\s-])(?:runs?|running|runlog|status|tasks?|progress|history|journal|records?|logs?|reports?)"
    r"(?=$|[._\s\d-])|日志|记录|进展",
    re.IGNORECASE,
)
FILE_TYPES = {
    "txt",
    "tsv",
    "csv",
    "xls",
    "xlsx",
    "doc",
    "docx",
    "ppt",
    "pptx",
    "pdf",
    "html",
    "htm",
    "png",
    "svg",
    "jpg",
    "jpeg",
    "tif",
    "tiff",
    "webp",
    "json",
    "jsonl",
    "xml",
    "ipynb",
    "py",
    "r",
    "rmd",
    "qmd",
    "smk",
    "nf",
    "cwl",
    "wdl",
    "sh",
    "bash",
    "pl",
    "jl",
    "cpp",
    "rs",
    "yaml",
    "yml",
    "toml",
    "parquet",
    "feather",
    "loupe",
    "rdata",
    "gtf",
    "bed",
    "vcf",
    "fasta",
    "fa",
    "fq",
    "fastq",
    "bam",
    "h5",
    "h5ad",
    "rds",
    "log",
    "md",
    "org",
    "rst",
}


def emit(kind, **fields):
    print(json.dumps({"kind": kind, **fields}, ensure_ascii=False))


def local_time(value):
    stamp = datetime.fromisoformat(value.replace("Z", "+00:00"))
    return stamp.replace(tzinfo=ZONE) if stamp.tzinfo is None else stamp.astimezone(ZONE)


class Window:
    def __init__(self, start, end, as_of):
        if end < start:
            raise ValueError("结束日期早于开始日期")
        self.start, self.end, self.as_of = start, end, as_of
        self.lo = datetime.combine(start, time.min, ZONE)
        self.hi = datetime.combine(end + DAY, time.min, ZONE)

    def contains(self, dt):
        return self.lo <= dt < self.hi and dt <= self.as_of

    def info(self):
        return {
            "start": str(self.start),
            "end": str(self.end),
            "as_of": self.as_of.isoformat(timespec="seconds"),
            "timezone": ZONE.key,
        }


def number(s):
    if s.isdecimal():
        return int(s)
    units = "零一二三四五六七八九"
    if s == "两":
        return 2
    if "十" in s:
        a, b = s.split("十", 1)
        return (units.index(a) if a else 1) * 10 + (units.index(b) if b else 0)
    return units.index(s)


def period(when, start, end, as_of):
    today = as_of.date()
    if start or end:
        if not (start and end) or when:
            raise ValueError("起止日期须成对提供；与 --when 二选一")
        return Window(date.fromisoformat(start), date.fromisoformat(end), as_of)
    when = (when or "本周").replace(" ", "")
    monday = today - today.weekday() * DAY
    if when in {"本周", "这周", "最近一周", "本星期", "上周", "上星期"}:
        first = monday - (7 * DAY if when.startswith("上") else 0 * DAY)
        return Window(first, first + 6 * DAY, as_of)
    m = re.fullmatch(r"(?:最近|过去|近)([0-9零一二两三四五六七八九十]+)天", when)
    if m:
        n = number(m[1])
        if n < 1:
            raise ValueError("天数须大于零")
        return Window(today - (n - 1) * DAY, today, as_of)
    raise ValueError("请按用户描述解析为上海本地日期，传 --start YYYY-MM-DD --end YYYY-MM-DD")


def session_events(path, window):
    """Only project-facing user/assistant events. Full event bodies stay out of the inventory."""
    codex = path.name.startswith("rollout-")
    session_id, cwd = path.stem, ""
    with path.open("rb") as stream:
        if codex:
            # Rollouts append chronologically. A first/last timestamp is stronger than file mtime.
            first = STAMP.match(stream.readline(2048))
            length = stream.seek(0, 2)
            stream.seek(max(0, length - 65536))
            tail = stream.read().rstrip().splitlines()
            last = STAMP.match(tail[-1]) if tail else None
            if (
                first
                and local_time(first[1].decode()) >= window.hi
                or last
                and local_time(last[1].decode()) < window.lo
            ):
                return
            stream.seek(0)
        for index, line in enumerate(stream, 1):
            if codex:
                # Skip large tool responses, telemetry and context snapshots before decoding their bodies.
                head = line[:400]
                if not any(
                    x in head
                    for x in (b'"session_meta"', b'"turn_context"', b'"response_item"', b'"event_msg"')
                ):
                    continue
                if b'"response_item"' in head and b'"message"' not in head:
                    continue
                if b'"event_msg"' in head and not any(
                    x in head for x in (b'"user_message"', b'"agent_message"')
                ):
                    continue
            try:
                record = json.loads(line)
            except (ValueError, UnicodeError):
                continue  # An active append can end with a partial JSON line.
            if not isinstance(record, dict):
                continue
            payload = record.get("payload") or {}
            typ = record.get("type")
            if typ in {"session_meta", "turn_context"} and isinstance(payload, dict):
                cwd = payload.get("cwd") or cwd
                if typ == "session_meta":
                    session_id = payload.get("id") or payload.get("session_id") or session_id
                continue
            cwd = record.get("cwd") or cwd
            session_id = record.get("sessionId") or session_id
            try:
                dt = local_time(record["timestamp"])
            except (KeyError, TypeError, ValueError, AttributeError):
                continue
            if not window.contains(dt):
                continue
            if typ == "response_item" and isinstance(payload, dict) and payload.get("type") == "message":
                role, content = payload.get("role"), payload.get("content")
            elif (
                typ == "event_msg"
                and isinstance(payload, dict)
                and payload.get("type") in {"user_message", "agent_message"}
            ):
                role = "user" if payload["type"] == "user_message" else "assistant"
                content = payload.get("message")
            elif typ in {"user", "assistant"} and isinstance(record.get("message"), dict):
                role, content = typ, record["message"].get("content")
            else:
                continue
            if role not in {"user", "assistant"}:
                continue
            if isinstance(content, list):
                content = "\n".join(
                    item.get("text", "")
                    for item in content
                    if isinstance(item, dict) and item.get("type") in {"text", "input_text", "output_text"}
                )
            if not isinstance(content, str) or not content.strip():
                continue
            if not content.lstrip().startswith(
                ("<environment_context>", "# AGENTS.md instructions", "<turn_aborted>")
            ):
                yield str(session_id), str(cwd), dt, index, role, content


def session_index(home, window, concerns):
    roots = [home / ".codex/sessions", home / ".codex/archived_sessions", home / ".claude/projects"]
    extra_roots = set()
    total = 0
    for root in roots:
        emit("source", source="session", path=str(root), exists=root.is_dir())
        if not root.is_dir():
            continue
        for folder, _, files in os.walk(root, onerror=concerns):
            for filename in sorted(files):
                if not filename.endswith(".jsonl"):
                    continue
                path = Path(folder, filename)
                spans = {}
                try:
                    for sid, cwd, dt, line, _, _ in session_events(path, window):
                        key = (sid, str(dt.date()), cwd)
                        if key not in spans:
                            spans[key] = [line, line]
                        spans[key][1] = line
                except (OSError, ValueError) as error:
                    concerns(error)
                for (sid, day, cwd), (first, last) in spans.items():
                    emit("session", date=day, session=sid, cwd=cwd, path=str(path), lines=[first, last])
                    total += 1
                    if cwd:
                        extra_roots.add(Path(cwd))
    return extra_roots, total


def project_roots(home, explicit, discovered):
    home = home.resolve()
    roots = list(explicit)
    if home == Path.home().resolve():
        wd = Path.cwd().resolve()
        if len(wd.parts) > 2 and wd != home and wd not in home.parents:
            roots.append(wd)
    for p in sorted(home.iterdir()):
        if not p.name.startswith(".") and p.name not in SKIP_DIRS and p.is_dir():
            roots.append(p)
    roots.append(home)  # Include loose notebooks and working notes directly in the account directory.
    data = Path("/public/data") / (home.name + "_data")
    if home == Path.home().resolve() and data.is_dir():
        roots.append(data)
    for p in sorted(discovered):
        if p.is_absolute() and p.is_dir() and len(p.parts) > 2 and p != home and p not in home.parents:
            if any(part.startswith(".") for part in p.parts):
                continue
            if p.stat().st_uid == os.getuid() or any(p.is_relative_to(r) for r in roots):
                roots.append(p)
    return list(dict.fromkeys(p.expanduser().absolute() for p in roots))


def git_commits(folder, window):
    cmd = [
        "git",
        "-C",
        str(folder),
        "log",
        "--all",
        "--since=" + window.lo.isoformat(),
        "--until=" + min(window.hi, window.as_of).isoformat(),
        "--format=%H%x09%cI%x09%an%x09%s",
    ]
    result = subprocess.run([*cmd, "HEAD"], capture_output=True, text=True, errors="replace", check=False)
    if result.returncode:
        # An unborn repository can have other local refs but no HEAD.
        result = subprocess.run(cmd, capture_output=True, text=True, errors="replace", check=False)
    if result.returncode:
        raise OSError(result.stderr.strip())
    for line in result.stdout.splitlines():
        sha, ts, author, subject = line.split("\t", 3)
        if window.contains(local_time(ts)):
            yield {"commit": sha, "date": local_time(ts).isoformat(), "author": author, "subject": subject}


def dated_lines(path, window):
    matches = {}
    with path.open("rb") as stream:
        for line_number, line in enumerate(stream, 1):
            for hit in DATES.finditer(line):
                try:
                    day = date(*(int(x) for x in hit.groups()))
                except ValueError:
                    continue
                if window.start <= day <= min(window.end, window.as_of.date()):
                    matches.setdefault(str(day), line_number)
    return matches


def has_journal_structure(path, size):
    """Avoid scanning expression matrices whose names contain 'log' or 'run'."""
    if size <= 2_000_000:
        return True
    with path.open("rb") as stream:
        sample = stream.read(65536)
    first = sample.partition(b"\n")[0].lower()
    delimiters = rb'(?:^|[\t,;" ])(?:date|datetime|timestamp|started_at|completed_at|created_at|updated_at)(?:$|[\t,;" ])'
    date_field = re.search(delimiters, first) or any(
        key in first for key in ("日期".encode(), "时间".encode())
    )
    if max(first.count(b"\t"), first.count(b",")) > 100 and not date_field:
        return False
    return bool(date_field or DATES.search(sample))


def discover_files(roots, window, concerns):
    visited_dirs, seen_files, seen_commits = set(), {}, set()
    possible_copies = {}
    counts = Counter()
    scheduled = {p.resolve() for p in roots}
    for root in roots:
        emit("source", source="project", path=str(root), realpath=str(root.resolve()), exists=root.is_dir())
        if not root.is_dir():
            continue
        for dirname, dirs, files in os.walk(root.resolve(), onerror=concerns):
            folder = Path(dirname)
            if "conda-meta" in dirs or "pyvenv.cfg" in files:
                dirs.clear()
                continue
            try:
                stat = folder.stat()
                key = (stat.st_dev, stat.st_ino)
                if key in visited_dirs:
                    dirs.clear()
                    continue
                visited_dirs.add(key)
                if ".git" in dirs or ".git" in files:
                    for entry in git_commits(folder, window):
                        if entry["commit"] not in seen_commits:
                            emit("commit", path=str(folder), **entry)
                            counts["commits"] += 1
                            seen_commits.add(entry["commit"])
            except OSError as error:
                concerns(error)
            if ".snakemake" in dirs:
                logs = folder / ".snakemake/log"
                if logs.is_dir() and logs.resolve() not in scheduled:
                    scheduled.add(logs.resolve())
                    roots.append(logs)
            dirs[:] = sorted(d for d in dirs if d not in SKIP_DIRS and not d.startswith("."))
            for name in dirs:
                link = folder / name
                if link.is_symlink():
                    target = link.resolve()
                    if target not in scheduled and not any(target.is_relative_to(p) for p in scheduled):
                        emit("directory_link", path=str(link), target=str(target))
            bulk = Counter()
            unclassified = {}
            for filename in sorted(files):
                nextflow_log = filename.startswith(".nextflow.log")
                if (
                    filename.startswith((".", "~$", "科研周报_")) and not nextflow_log
                ) or filename == "科研周报模板.pptx":
                    continue
                path = folder / filename
                suffixes = path.suffixes
                ext = suffixes[-1].lower() if suffixes else ""
                if ext in {".gz", ".bz2", ".xz"} and len(suffixes) > 1:
                    ext = suffixes[-2].lower()
                try:
                    st = path.lstat()
                    if S_ISLNK(st.st_mode):
                        ts = datetime.fromtimestamp(st.st_mtime, ZONE)
                        if window.contains(ts):
                            emit(
                                "file_link",
                                path=str(path),
                                target=str(path.resolve()),
                                link_mtime=ts.isoformat(),
                            )
                        continue
                    if not S_ISREG(st.st_mode):
                        continue
                    modified = datetime.fromtimestamp(st.st_mtime, ZONE)
                    dated = {}
                    # Search run notes even when edited again after a historical reporting period.
                    journal = ext in DOCS or (
                        ext in {".txt", ".tsv", ".csv", ".jsonl"} and JOURNAL.search(filename)
                    )
                    if nextflow_log:
                        journal = True
                    # Older narrative notes remain searchable. Read potentially large execution logs
                    # if they could have received events during or after the requested interval.
                    is_run_log = ext == ".log" or nextflow_log
                    if (
                        journal
                        and path.suffix.lower() == ext
                        and (not is_run_log or modified >= window.lo)
                        and (ext in DOCS or has_journal_structure(path, st.st_size))
                    ):
                        dated = dated_lines(path, window)
                    if not dated and not window.contains(modified):
                        continue
                    if ext in BULK:
                        bulk[ext] += 1
                        continue
                    if (
                        not dated
                        and ext[1:] not in FILE_TYPES
                        and filename not in {"Snakefile", "Makefile", "Dockerfile"}
                    ):
                        group = unclassified.setdefault(
                            ext or "(无扩展名)", {"count": 0, "example": filename}
                        )
                        group["count"] += 1
                        continue
                    inode = (st.st_dev, st.st_ino)
                    origin = seen_files.setdefault(inode, path)
                    if origin != path and origin.name == filename:
                        emit("alias", path=str(path), same_file=str(origin))
                        continue
                    record = {"path": str(path), "mtime": modified.isoformat(timespec="seconds")}
                    if dated:
                        record["dated_lines"] = dated
                    copy_key = (filename, st.st_size)
                    if st.st_size <= 8_000_000:
                        matches = possible_copies.setdefault(copy_key, [])
                        if matches:
                            checksum = hashlib.sha256(path.read_bytes()).digest()
                            for i, (other, digest) in enumerate(matches):
                                if digest is None:
                                    digest = hashlib.sha256(other.read_bytes()).digest()
                                    matches[i] = (other, digest)
                                if digest == checksum:
                                    record["same_content_as"] = str(other)
                                    break
                        else:
                            checksum = None
                        if "same_content_as" not in record:
                            matches.append((path, checksum))
                    if origin != path:
                        emit("alias", same_file=str(origin), **record)
                    else:
                        emit("file", **record)
                        counts["files"] += 1
                except OSError as error:
                    concerns(error)
            if bulk:
                emit("data_files", path=str(folder), modified_counts=dict(bulk))
                counts["data_folders"] += 1
            if unclassified:
                emit("other_files", path=str(folder), modified_types=unclassified)
    return counts


def summarize(index):
    """Group large inventories into research units, retaining the JSONL locations for drill-down."""
    groups = {}
    last_kind = None
    with index.open() as stream:
        for lineno, line in enumerate(stream, 1):
            row = json.loads(line)
            kind = row["kind"]
            last_kind = kind
            if kind in {"period", "source", "coverage_issue", "coverage"}:
                print(line.rstrip())
                continue
            if kind == "session":
                emit("session_location", index_line=lineno, **{k: v for k, v in row.items() if k != "kind"})
                continue
            path = Path(row["path"])
            folder = (
                path if kind in {"commit", "data_files", "other_files", "directory_link"} else path.parent
            )
            parts = folder.parts
            depth = len(parts)
            for i, name in enumerate(parts):
                if name in {"analysis", "explore", "results", "skills"} or name.startswith("explore_"):
                    depth = min(i + 2, len(parts))
                    break
                if name in {"proj_archive", "proj_processing", "proj_sync"}:
                    depth = min(i + 3, len(parts))
            unit = str(Path(*parts[:depth]))
            bucket = groups.setdefault(unit, {"by_kind": Counter(), "examples": {}, "first_line": lineno})
            bucket["by_kind"][kind] += 1
            evidence_type = kind if kind != "file" else (path.suffix.lower() or "file")
            bucket["examples"].setdefault(evidence_type, lineno)
    for unit, info in sorted(groups.items()):
        emit("unit", path=unit, **info)
    if last_kind != "coverage":
        raise ValueError("线索清单缺少扫描结束记录。保留已有线索，重新完成扫描后再判断覆盖情况。")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--when", help="本周、上周、过去十天等")
    p.add_argument("--start")
    p.add_argument("--end")
    p.add_argument("--as-of", help="固定汇报时点，ISO 8601；无偏移量按上海时间")
    p.add_argument("--home", type=Path, default=Path.home(), help="账户目录，可指向隔离测试资料")
    p.add_argument("--root", type=Path, action="append", default=[], help="额外项目根，可重复")
    p.add_argument("--read-session", type=Path, help="只输出该会话在区间内的用户和助手文字及行号")
    p.add_argument("--summarize", type=Path, help="将已有 JSONL 线索索引按研究单元分组")
    args = p.parse_args()
    if args.summarize:
        try:
            summarize(args.summarize)
        except (OSError, ValueError) as error:
            emit("coverage_issue", detail=str(error))
            p.exit(2, f"{error}\n")
        return
    try:
        as_of = local_time(args.as_of) if args.as_of else datetime.now(ZONE)
        window = period(args.when, args.start, args.end, as_of)
    except ValueError as error:
        p.error(str(error))
    if args.read_session:
        previous = None
        for sid, cwd, dt, line, role, content in session_events(args.read_session, window):
            if (role, content) != previous:
                emit("message", session=sid, date=dt.isoformat(), cwd=cwd, line=line, role=role, text=content)
            previous = (role, content)
        return
    emit("period", **window.info())
    issues = []

    def concern(error):
        issues.append(str(error))
        emit("coverage_issue", detail=str(error))

    home = args.home.expanduser().resolve()
    derived, sessions = session_index(home, window, concern)
    counts = discover_files(project_roots(home, args.root, derived), window, concern)
    emit("coverage", session_day_locations=sessions, **counts, issues=len(issues))


if __name__ == "__main__":
    try:
        main()
    except BrokenPipeError:
        sys.exit(0)
