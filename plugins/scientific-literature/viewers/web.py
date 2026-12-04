"""Loopback-only browser access to files registered by a viewer task."""

import csv
from contextlib import contextmanager
import io
import json
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
import mimetypes
from pathlib import Path
import threading
from urllib.parse import parse_qs, urlsplit

import openpyxl
import pypdfium2 as pdfium

from model import VIEW_DEFAULTS, VIEW


ASSETS = Path(__file__).resolve().parent
PDF_LOCK = threading.Lock()


def json_bytes(value):
    return json.dumps(value, ensure_ascii=False).encode()


@contextmanager
def pdf_file(path):
    # PDFium's native library is not thread-safe, even across different documents.
    with PDF_LOCK:
        doc = pdfium.PdfDocument(path)
        try:
            yield doc
        finally:
            doc.close()


def pdf_location(path, quote, start):
    with pdf_file(path) as doc:
        index = max(0, min(start - 1, len(doc) - 1))
        terms = [s for s in (quote.strip(), " ".join(quote.split()[:8])) if s]
        if terms:
            for term in dict.fromkeys(terms):
                for page_n in [index, *(n for n in range(len(doc)) if n != index)]:
                    page = doc[page_n]
                    text = page.get_textpage()
                    result = text.search(term).get_next()
                    if result:
                        count = text.count_rects(*result)
                        w, h = page.get_size()
                        boxes = []
                        for i in range(count):
                            x0, y0, x1, y1 = text.get_rect(i)
                            boxes.append(
                                {
                                    "x": x0 / w,
                                    "y": 1 - y1 / h,
                                    "width": (x1 - x0) / w,
                                    "height": (y1 - y0) / h,
                                }
                            )
                        return {"page": page_n + 1, "rects": boxes, "matched": True}
        return {"page": index + 1, "rects": [], "matched": False}


def excel_value(record, key):
    value = record.get(key)
    if value is None:
        return ""
    return (
        json.dumps(value, ensure_ascii=False)
        if isinstance(value, (dict, list))
        else value
    )


def export_file(run, options):
    tables = run.dataset()["tables"]
    table = next((t for t in tables if t["name"] == options.get("table")), None)
    if table is None:
        raise ValueError("Unknown table")
    rows = table["rows"]
    columns, indices = options["columns"], options["indices"]
    valid = set().union(*(row.keys() for row in rows))
    if (
        not isinstance(columns, list)
        or any(c not in valid for c in columns)
        or not isinstance(indices, list)
        or any(type(i) is not int or not 0 <= i < len(rows) for i in indices)
    ):
        raise ValueError("Invalid export selection")
    values = ([excel_value(rows[i], key) for key in columns] for i in indices)
    if options.get("format") == "csv":
        out = io.StringIO(newline="")
        writer = csv.writer(out)

        def literal(v):
            return (
                "'" + v
                if isinstance(v, str) and v.lstrip().startswith(("=", "+", "-", "@"))
                else v
            )

        writer.writerow([literal(c) for c in columns])
        writer.writerows([literal(v) for v in row] for row in values)
        return out.getvalue().encode("utf-8-sig"), "text/csv", "dataset.csv"
    if options.get("format") != "xlsx":
        raise ValueError("Unknown export format")
    book = openpyxl.Workbook(write_only=True)
    sheet = book.create_sheet("Dataset")
    from openpyxl.cell import WriteOnlyCell

    def cells(row):
        for v in row:
            cell = WriteOnlyCell(sheet, value=v)
            if isinstance(v, str):
                cell.data_type = "s"
            yield cell

    sheet.append(cells(columns))
    for row in values:
        sheet.append(cells(row))
    out = io.BytesIO()
    book.save(out)
    return (
        out.getvalue(),
        "application/vnd.openxmlformats-officedocument.spreadsheetml.sheet",
        "dataset.xlsx",
    )


def sheet_preview(path, sheet, row):
    first = max(1, row - 8)
    if path.suffix.lower() == ".xlsx":
        book = openpyxl.load_workbook(path, read_only=True, data_only=True)
        try:
            page = book[sheet] if sheet else book.active
            values = list(
                page.iter_rows(
                    min_row=first,
                    max_row=first + 24,
                    max_col=min(page.max_column or 1, 80),
                    values_only=True,
                )
            )
        finally:
            book.close()
    else:
        with path.open(encoding="utf-8-sig") as file:
            reader = csv.reader(
                file, delimiter="\t" if path.suffix.lower() == ".tsv" else ","
            )
            from itertools import islice

            values = list(islice(reader, first - 1, first + 24))
    return {
        "first": first,
        "rows": [["" if x is None else str(x) for x in r] for r in values],
    }


class Browser:
    def __init__(self, runs, lock):
        self.runs = runs
        self.lock = lock
        self.http = None

    def url(self, run):
        if self.http is None:
            self.http = ThreadingHTTPServer(("127.0.0.1", 0), Handler)
            self.http.browser = self
            threading.Thread(target=self.http.serve_forever, daemon=True).start()
        return f"http://127.0.0.1:{self.http.server_port}/{run.token}/"

    def close(self):
        if self.http:
            self.http.shutdown()
            self.http.server_close()


class Handler(BaseHTTPRequestHandler):
    def log_message(self, *args):
        pass  # stdout belongs to MCP; URLs contain a per-run secret.

    def reply(self, data, mime="application/json", status=200, filename=None):
        self.send_response(status)
        self.send_header("Content-Type", mime)
        self.send_header("Content-Length", str(len(data)))
        self.send_header("Cache-Control", "no-store")
        self.send_header("Referrer-Policy", "no-referrer")
        self.send_header("X-Content-Type-Options", "nosniff")
        self.send_header(
            "Content-Security-Policy",
            "default-src 'self'; style-src 'self' 'unsafe-inline'; "
            "object-src 'none'; base-uri 'none'; frame-ancestors 'none'",
        )
        if filename:
            self.send_header(
                "Content-Disposition", f'attachment; filename="{filename}"'
            )
        self.end_headers()
        self.wfile.write(data)

    def dispatch(self):
        # Check the loopback authority even for same-origin requests.
        authority = f"127.0.0.1:{self.server.server_port}"
        if self.headers.get("Host") != authority or self.headers.get("Origin") not in (
            None,
            f"http://{authority}",
        ):
            self.reply(b"Forbidden", "text/plain", 403)
            return
        url = urlsplit(self.path)
        parts = url.path.split("/", 2)
        browser = self.server.browser
        with browser.lock:
            run = next(
                (
                    r
                    for r in browser.runs.values()
                    if len(parts) == 3 and r.token == parts[1]
                ),
                None,
            )
            if run is None:
                self.reply(b"Unknown or closed task", "text/plain", 404)
                return
            action = parts[2]
            query = {k: v[0] for k, v in parse_qs(url.query).items()}
            if self.command == "GET":
                data, mime = self.read_action(run, action, query)
                name = None
            else:
                if self.headers.get_content_type() != "application/json":
                    raise ValueError("Expected JSON")
                size = int(self.headers.get("Content-Length") or 0)
                if not 0 < size <= 8 * 1024 * 1024:
                    raise ValueError("Invalid request size")
                options = json.loads(self.rfile.read(size))
                data, mime, name = self.write_action(run, action, options)
        self.reply(data, mime, filename=name)

    def read_action(self, run, action, q):
        if action in ("", "app.js", "style.css"):
            name = action or "index.html"
            return (ASSETS / name).read_bytes(), mimetypes.guess_type(name)[
                0
            ] + "; charset=utf-8"
        if action == "state":
            return json_bytes(run.snapshot()), "application/json"
        path = run.source_path(q.get("id"))
        suffix = path.suffix.lower()
        if action == "file":
            mime = mimetypes.guess_type(path.name)[0] or "application/octet-stream"
            if suffix in (".md", ".txt", ".xml", ".csv", ".tsv", ".json"):
                mime = "text/plain; charset=utf-8"
            return path.read_bytes(), mime
        number = max(1, int(q.get("page", "1")))
        if action == "locate" and suffix == ".pdf":
            return json_bytes(
                pdf_location(path, q.get("quote", "")[:2000], number)
            ), "application/json"
        if action == "page" and suffix == ".pdf":
            with pdf_file(path) as doc:
                if number > len(doc):
                    raise ValueError("Page outside PDF")
                page = doc[number - 1]
                bitmap = page.render(scale=1200 / max(page.get_size()))
                out = io.BytesIO()
                bitmap.to_pil().save(out, "PNG")
                return out.getvalue(), "image/png"
        if action == "sheet" and suffix in (".csv", ".tsv", ".xlsx"):
            return json_bytes(
                sheet_preview(path, q.get("sheet"), number)
            ), "application/json"
        raise ValueError("Unknown viewer operation")

    def write_action(self, run, action, options):
        if action == "export" and run.kind == "dataset":
            return export_file(run, options)
        if action == "review" and run.kind == "citations":
            run.review(options["key"], options["value"])
        elif (
            action == "tab"
            and run.kind == "citations"
            and options.get("tab") in ("BIBLIOGRAPHY", "CLAIMS")
        ):
            run.config["tab"] = options["tab"]
        elif (
            action == "view"
            and run.kind == "dataset"
            and set(options) <= VIEW_DEFAULTS.keys()
        ):
            from jsonschema import validate

            validate(
                options,
                {"type": "object", "properties": VIEW, "additionalProperties": False},
            )
            run.view.update(options)
        else:
            raise ValueError("Unknown viewer action")
        run.revision += 1
        return b"{}", "application/json", None

    def handle_request(self):
        try:
            self.dispatch()
        except (BrokenPipeError, ConnectionResetError):
            pass
        except Exception as error:
            self.reply(json_bytes({"error": str(error)}), "application/json", 400)

    do_GET = do_POST = handle_request
