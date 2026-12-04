# /// script
# requires-python = ">=3.11"
# dependencies = ["mcp>=1.12,<2", "openpyxl>=3.1,<4", "pypdfium2>=4.30,<6", "Pillow>=10", "jsonschema>=4,<5"]
# ///
"""Open an existing literature result in a browser or serve viewer tools over stdio."""

import argparse
import asyncio
import json
from pathlib import Path
from threading import Event, RLock

from mcp import types
from mcp.server.lowlevel import Server
from mcp.server.stdio import stdio_server

from model import ViewerRun, VIEW
from web import Browser


TEXT = {"type": "string", "minLength": 1}
STRINGS = {"type": "array", "items": TEXT}
RUN = {"runId": TEXT}
STATUS = {"enum": ["running", "ready", "error"]}
STAGE = {"enum": ["search", "retrieve", "extract", "validate"]}
TAB = {"enum": ["BIBLIOGRAPHY", "CLAIMS"]}
AUDIT = {
    "extractionPath": TEXT,
    "verificationPath": TEXT,
    "factCheckPath": TEXT,
    "manuscriptPath": TEXT,
    "referencesPaths": {"type": "object", "additionalProperties": TEXT},
    "tab": TAB,
}
DATA = {
    "dataFile": TEXT,
    "dataFiles": STRINGS,
    "inputsFile": TEXT,
    "schemaFile": TEXT,
    "status": STATUS,
    "stage": STAGE,
    "message": {"type": "string"},
}


def tool(name, description, properties, required=()):
    return types.Tool(
        name=name,
        description=description,
        inputSchema={
            "type": "object",
            "properties": properties,
            "required": list(required),
            "additionalProperties": False,
        },
    )


def catalog(kind):
    state = tool(
        "get_state", "Read browser settings and review marks for this task.", RUN
    )
    if kind == "citations":
        return [
            tool(
                "load_audit",
                "Open or refresh a citation audit and return its local browser URL.",
                {**RUN, "artifactDir": TEXT, **AUDIT},
                ["artifactDir", "extractionPath"],
            ),
            state,
        ]
    nullable = {
        k: {"anyOf": [v, {"type": "null"}]} if k != "status" else v
        for k, v in DATA.items()
    }
    return [
        tool(
            "open_run",
            "Open a dataset or pending output and return its local browser URL.",
            {"artifactDir": TEXT, **DATA},
            ["artifactDir"],
        ),
        tool(
            "update_run",
            "Update files, stage, status or message; null clears optional fields.",
            {**RUN, **nullable, "reload": {"type": "boolean"}},
        ),
        tool(
            "set_view",
            "Change the table search, sorting, filters, columns or page size.",
            {**RUN, **VIEW},
        ),
        tool("get_progress", "Return stage, paper count and extracted row count.", RUN),
        tool("clear_run", "Close this run and invalidate its browser link.", RUN),
        state,
    ]


class Service:
    def __init__(self, kind):
        self.kind = kind
        self.runs = {}
        self.lock = RLock()
        self.browser = Browser(self.runs, self.lock)
        self.mcp = Server(
            "citations_viewer_mcp" if kind == "citations" else "dataset_viewer"
        )
        self.mcp.list_tools()(self.list_tools)
        self.mcp.call_tool()(self.call_tool)

    async def list_tools(self):
        return catalog(self.kind)

    def get_run(self, run_id):
        if not run_id and len(self.runs) == 1:
            return next(iter(self.runs.values()))
        if run_id not in self.runs:
            raise ValueError("Specify the runId returned when opening this task")
        return self.runs[run_id]

    def validate_files(self, run):
        c = run.config
        for key in (
            "extractionPath",
            "verificationPath",
            "factCheckPath",
            "manuscriptPath",
            "dataFile",
            "inputsFile",
            "schemaFile",
        ):
            if c.get(key):
                run.path(c[key])
        for name in list((c.get("referencesPaths") or {}).values()) + (
            c.get("dataFiles") or []
        ):
            run.path(name)
        if self.kind == "citations" and not run.path(c["extractionPath"]).is_file():
            raise ValueError("The extraction file must exist before opening the audit")
        if self.kind == "dataset" and not any(
            c.get(k) for k in ("dataFile", "dataFiles", "inputsFile")
        ):
            raise ValueError("Provide dataFile, dataFiles or inputsFile")

    def execute(self, name, args):
        args = dict(args)
        rid = args.pop("runId", None)
        if name in ("load_audit", "open_run"):
            directory = args.pop("artifactDir")
            if self.kind == "dataset":
                args.setdefault("status", "ready")
            run = ViewerRun(self.kind, directory, args)
            self.validate_files(run)
            if rid:
                previous = self.get_run(rid)
                if previous.root != run.root:
                    raise ValueError("An existing run cannot change artifactDir")
                if "tab" not in args and previous.config.get("tab"):
                    run.config["tab"] = previous.config["tab"]
                run.run_id, run.token = previous.run_id, previous.token
                run.revision = previous.revision + 1
            run.snapshot()
            self.runs[run.run_id] = run
        else:
            if not self.runs and not rid and name in ("get_state", "get_progress"):
                return {"live" if name == "get_progress" else "state": None}
            run = self.get_run(rid)
            if name == "clear_run":
                del self.runs[run.run_id]
                return {"closed": run.run_id}
            if name == "update_run":
                old = run.config
                if args.pop("reload", False):
                    run.cache.clear()
                if "status" in args and args["status"] != old.get("status"):
                    args.setdefault("message", None)
                run.config = {k: v for k, v in (old | args).items() if v is not None}
                try:
                    self.validate_files(run)
                    run.snapshot()
                except Exception:
                    run.config = old
                    raise
                run.revision += 1
            elif name == "set_view":
                if not args:
                    raise ValueError("Supply at least one view setting")
                run.view.update(args)
                run.revision += 1
        reply = {
            "runId": run.run_id,
            "viewerUrl": self.browser.url(run),
            "revision": run.revision,
        }
        if name == "get_state":
            snap = run.snapshot()
            if self.kind == "citations":
                reviewed = set(snap["reviewed"])
                refs = [
                    item["ref"]["id"]
                    for item in snap["references"]
                    if item["key"] in reviewed
                ]
                claims = [
                    {"ref_id": item["ref_id"], "claim": item["claim"]}
                    for item in snap["claims"]
                    if item["key"] in reviewed
                ]
                reply["state"] = dict(
                    run.config,
                    reviewed=snap["reviewed"],
                    reviewedItems={"references": refs, "claims": claims},
                )
            else:
                reply["state"] = {"run": run.config, "view": run.view}
        if name == "get_progress":
            reply["live"] = run.dataset()["progress"]
        return reply

    async def call_tool(self, name, arguments):
        with self.lock:
            result = self.execute(name, arguments)
        return [
            types.TextContent(type="text", text=json.dumps(result, ensure_ascii=False))
        ]

    async def serve(self):
        try:
            async with stdio_server() as (read, write):
                await self.mcp.run(
                    read, write, self.mcp.create_initialization_options()
                )
        finally:
            self.browser.close()


def result_arguments(kind, path):
    path = path.expanduser().resolve()
    if not path.is_file():
        raise ValueError(f"Result file does not exist: {path}")
    if kind == "dataset":
        return {"artifactDir": str(path.parent), "dataFile": path.name}

    args = {"artifactDir": str(path.parent), "extractionPath": path.name}
    for key, filename in (("verificationPath", "verification.json"), ("factCheckPath", "fact_check.json")):
        if (path.parent / filename).is_file():
            args[key] = filename
    manuscripts = [p for p in path.parent.glob("manuscript.*") if p.is_file()]
    if len(manuscripts) == 1:
        args["manuscriptPath"] = manuscripts[0].name
    return args


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("kind", choices=("citations", "dataset"))
    inputs = parser.add_mutually_exclusive_group()
    inputs.add_argument("--open", type=Path, metavar="RESULT", help="open an extraction or dataset JSON file")
    inputs.add_argument("--open-config", type=Path, metavar="JSON", help="open using load_audit or open_run arguments")
    options = parser.parse_args()
    service = Service(options.kind)
    if options.open is None and options.open_config is None:
        asyncio.run(service.serve())
        return

    from jsonschema import ValidationError, validate

    name = "load_audit" if options.kind == "citations" else "open_run"
    try:
        if options.open is not None:
            args = result_arguments(options.kind, options.open)
        else:
            args = json.loads(options.open_config.read_text(encoding="utf-8"))
            schema = next(tool.inputSchema for tool in catalog(options.kind) if tool.name == name)
            validate(args, schema)
        print(service.execute(name, args)["viewerUrl"], flush=True)
        Event().wait()
    except KeyboardInterrupt:
        pass
    except (OSError, ValueError, KeyError, ValidationError) as error:
        parser.exit(2, f"{parser.prog}: {error}\n")
    finally:
        service.browser.close()


if __name__ == "__main__":
    main()
