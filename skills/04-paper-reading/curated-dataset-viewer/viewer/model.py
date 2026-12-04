"""Per-task viewer state and contained access to audit and curation artifacts."""

import hashlib
import json
import os
from pathlib import Path
import secrets
import sqlite3
import time


SOURCE_TYPES = {
    ".pdf",
    ".txt",
    ".md",
    ".xml",
    ".csv",
    ".tsv",
    ".xlsx",
    ".xls",
    ".docx",
    ".png",
    ".jpg",
    ".jpeg",
    ".webp",
    ".json",
}
VIEW_DEFAULTS = {
    "search": "",
    "sorting": [],
    "columnFilters": [],
    "columnOrder": [],
    "hiddenColumns": [],
    "pageSize": 50,
}

ORDER = {
    "type": "array",
    "items": {
        "type": "object",
        "properties": {
            "id": {"type": "string", "minLength": 1},
            "desc": {"type": "boolean"},
        },
        "required": ["id"],
        "additionalProperties": False,
    },
}
FILTERS = {
    "type": "array",
    "items": {
        "type": "object",
        "properties": {"id": {"type": "string", "minLength": 1}, "value": {}},
        "required": ["id", "value"],
        "additionalProperties": False,
    },
}
VIEW = {
    "search": {"type": "string"},
    "sorting": ORDER,
    "columnFilters": FILTERS,
    "columnOrder": {"type": "array", "items": {"type": "string"}},
    "hiddenColumns": {"type": "array", "items": {"type": "string"}},
    "pageSize": {"enum": [50, 100, 250, "all"]},
}


def digest(value):
    return hashlib.sha256(
        json.dumps(value, sort_keys=True, ensure_ascii=False).encode()
    ).hexdigest()


class ViewerRun:
    def __init__(self, kind, directory, config):
        root = Path(directory).expanduser()
        if not root.is_absolute() or not root.is_dir():
            raise ValueError("artifactDir must be an existing absolute task directory")
        self.root = root.resolve()
        self.kind = kind
        self.run_id = secrets.token_hex(10)
        self.token = secrets.token_urlsafe(32)
        self.config = dict(config)
        self.view = dict(VIEW_DEFAULTS)
        self.revision = 1
        self.started = time.time()
        self.sources = {}
        self.cache = {}
        self.review_keys = set()

    def path(self, name):
        if not isinstance(name, str) or not name or Path(name).is_absolute():
            raise ValueError("Use a file name relative to artifactDir")
        path = (self.root / name).resolve()
        if not path.is_relative_to(self.root) or path == self.root:
            raise ValueError("File must be inside artifactDir")
        return path

    def read(self, name, default, *, lines=False):
        if not name:
            return default
        path = self.path(name)
        try:
            st = path.stat()
        except FileNotFoundError:
            return default
        stamp = (st.st_mtime_ns, st.st_size)
        entry = self.cache.get((path, lines))
        if not entry or entry[0] != stamp:
            with path.open(encoding="utf-8-sig") as f:
                data = (
                    [
                        s.strip()
                        for s in f
                        if s.strip() and not s.lstrip().startswith("#")
                    ]
                    if lines
                    else json.load(f)
                )
            self.cache[path, lines] = (stamp, data)
        return self.cache[path, lines][1]

    def source(self, name):
        if not isinstance(name, str) or not name:
            return None
        try:
            if Path(name).is_absolute():
                name = str(Path(name).resolve().relative_to(self.root))
            path = self.path(name)
        except (ValueError, OSError):
            return None
        if path.suffix.lower() not in SOURCE_TYPES or not path.is_file():
            return None
        key = digest(name)[:24]
        self.sources[key] = name
        return {"id": key, "file": name}

    def source_path(self, key):
        if key not in self.sources:
            raise ValueError("Unknown source")
        return self.path(self.sources[key])

    def review_store(self):
        base = Path(
            os.environ.get("PLUGIN_DATA")
            or Path(os.environ.get("XDG_STATE_HOME") or Path.home() / ".local/state")
            / "scientific-literature"
        )
        base.mkdir(mode=0o700, exist_ok=True, parents=True)
        db = sqlite3.connect(base / "reviews.sqlite3")
        db.execute(
            "CREATE TABLE IF NOT EXISTS marks (audit TEXT, finding TEXT, PRIMARY KEY(audit, finding))"
        )
        return db

    @property
    def audit_id(self):
        return digest(
            [
                str(self.root),
                self.config["extractionPath"],
                self.config.get("manuscriptPath"),
            ]
        )

    def review(self, key, value):
        if key not in self.review_keys or not isinstance(value, bool):
            raise ValueError("Unknown review finding or invalid mark")
        db = self.review_store()
        try:
            with db:
                if value:
                    db.execute(
                        "INSERT OR IGNORE INTO marks VALUES (?,?)", (self.audit_id, key)
                    )
                else:
                    db.execute(
                        "DELETE FROM marks WHERE audit=? AND finding=?",
                        (self.audit_id, key),
                    )
        finally:
            db.close()

    def audit(self):
        c = self.config
        extraction = self.read(c["extractionPath"], {})
        verification = self.read(c.get("verificationPath"), [])
        findings = self.read(c.get("factCheckPath"), [])
        refs = []
        reports = {r["ref_id"]: r for r in verification}
        docs = c.get("referencesPaths") or {}
        for ref in extraction.get("references", []):
            rid = ref["id"]
            source = (
                self.source(docs[rid]) if rid in docs else self.source(rid + ".pdf")
            )
            report = reports.get(rid, {})
            refs.append(
                {
                    "ref": ref,
                    "report": report,
                    "source": source,
                    "key": digest([ref, report]),
                }
            )
        sources = {r["ref"]["id"]: r["source"] for r in refs}
        identities = {r["ref"]["id"]: r["ref"] for r in refs}
        claims = [
            dict(
                f,
                source=sources.get(f["ref_id"]),
                key=digest([identities.get(f["ref_id"]), f]),
            )
            for f in findings
        ]
        self.review_keys = {r["key"] for r in refs + claims}
        db = self.review_store()
        try:
            reviewed = [
                k
                for (k,) in db.execute(
                    "SELECT finding FROM marks WHERE audit=?", (self.audit_id,)
                )
                if k in self.review_keys
            ]
        finally:
            db.close()
        return {
            "references": refs,
            "claims": claims,
            "citations": extraction.get("citations", []),
            "reviewed": reviewed,
            "tab": c.get("tab") or "BIBLIOGRAPHY",
            "manuscript": self.source(c.get("manuscriptPath")),
        }

    def dataset(self):
        c = self.config
        tables, files, paper_counts = [], {}, {}
        for name in dict.fromkeys(
            filter(None, [c.get("dataFile"), *(c.get("dataFiles") or [])])
        ):
            raw = self.read(name, [])
            rows = raw.get("answer", []) if isinstance(raw, dict) else raw
            if not isinstance(rows, list) or any(
                not isinstance(row, dict) for row in rows
            ):
                raise ValueError(
                    f"{name} must contain a list of records or an answer list"
                )
            for row in rows:
                provenance = row.get("provenance") or {
                    "file_path": row.get("local_file_path")
                }
                sources = provenance if isinstance(provenance, list) else [provenance]
                paper_ids = set()
                for item in sources:
                    if not isinstance(item, dict):
                        continue
                    if item.get("paper_id"):
                        paper_ids.add(str(item["paper_id"]))
                    for field in [item, *(item.get("fields") or {}).values()]:
                        if isinstance(field, dict) and (
                            src := self.source(field.get("file_path"))
                        ):
                            files[field["file_path"]] = src
                for pid in paper_ids:
                    paper_counts[pid] = paper_counts.get(pid, 0) + 1
            tables.append(
                {
                    "name": name,
                    "rows": rows,
                    "status": raw.get("status") if isinstance(raw, dict) else None,
                }
            )
        ids = self.read(c.get("inputsFile"), [], lines=True)
        return {
            "tables": tables,
            "files": files,
            "paperCounts": paper_counts,
            "inputs": ids,
            "schema": self.read(c.get("schemaFile"), None),
            "view": self.view,
            "progress": {
                "status": c.get("status", "ready"),
                "stage": c.get("stage"),
                "message": c.get("message"),
                "records": sum(len(t["rows"]) for t in tables),
                "papersTotal": len(set(ids) | set(paper_counts)),
                "startedAt": self.started,
            },
        }

    def snapshot(self):
        self.sources.clear()
        data = self.audit() if self.kind == "citations" else self.dataset()
        return dict(data, kind=self.kind, runId=self.run_id, revision=self.revision)
