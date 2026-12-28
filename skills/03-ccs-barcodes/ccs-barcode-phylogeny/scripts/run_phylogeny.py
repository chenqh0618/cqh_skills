#!/usr/bin/env python3
"""Build per-sample HMF haplotype trees and an offline atlas from cell consensus calls."""

import argparse
import fcntl
import json
import os
import re
import shutil
import subprocess
import sys
from contextlib import contextmanager
from pathlib import Path

import numpy
import xlsxwriter
from common import SKILL, check, compact, digest, dump, load, now, sha
from inputs import configuration, discover
from prepare import prepare
from reporting import deliver
from results import run_groups


def environment(cfg):
    exe = shutil.which(cfg["iqtree"])
    check(exe, "IQ-TREE 3 not found. Set iqtree to the executable path.")
    cfg["iqtree"] = str(Path(exe).resolve())
    version = subprocess.check_output([exe, "--version"], text=True).splitlines()[0]
    match = re.search(r"IQ-TREE version (3\.\d+\.\d+)", version)
    check(match, version, "Requires IQ-TREE 3. Tested with 3.1.4.")
    node = subprocess.check_output(["node", "--version"], text=True).strip()
    check(int(node.split(".")[0].lstrip("v")) >= 18, "Requires Node.js 18+")
    return dict(
        iqtree="IQ-TREE " + match[1],
        binary_sha256=sha(exe),
        node=node,
        python=sys.version.split()[0],
        numpy=numpy.__version__,
        xlsxwriter=xlsxwriter.__version__,
    )


def code_hashes():
    files = [
        p
        for folder in ("scripts", "assets/web")
        for p in (SKILL / folder).iterdir()
        if p.suffix in {".py", ".cjs", ".css", ".js", ".html"}
    ]
    return {str(p.relative_to(SKILL)): sha(p) for p in files}


@contextmanager
def lock_directory(out):
    fd = os.open(out, os.O_RDONLY | os.O_DIRECTORY)
    try:
        fcntl.flock(fd, fcntl.LOCK_EX | fcntl.LOCK_NB)
        yield
    finally:
        os.close(fd)


def run(path, override=None, dry_run=False, resume=False):
    cfg = configuration(path, override)
    versions = environment(cfg)
    sources, hashes = discover(cfg)
    if dry_run:
        groups, summary = prepare(cfg, sources)
        print(
            json.dumps(
                dict(
                    mode="dry-run",
                    config=cfg,
                    versions=versions,
                    **summary,
                    groups=len(groups),
                    estimable=sum(g["tips_incl_REF"] >= 3 for g in groups),
                    sizes=[
                        {
                            k: g[k]
                            for k in (
                                "id",
                                "sample",
                                "target",
                                "analysis_celltype",
                                "threshold",
                                "cells",
                                "haplotypes",
                                "tips_incl_REF",
                            )
                        }
                        for g in groups
                    ],
                ),
                ensure_ascii=False,
                indent=2,
            )
        )
        return
    out = Path(cfg["output_dir"])
    out.mkdir(parents=True, exist_ok=True)
    with lock_directory(out):
        provenance = dict(config=cfg.copy(), versions=versions, inputs=hashes, code=code_hashes())
        sig = digest(json.dumps(provenance, ensure_ascii=False, sort_keys=True))
        record = out / "run_manifest.json"
        if any(out.iterdir()):
            check(resume and record.is_file(), "Use a new output directory or --resume on an existing run")
            previous = json.loads(load(record))
            check(
                previous["signature"] == sig,
                "Changed input, parameters, software or skill. Use a new output directory.",
            )
        run_info = dict(status="running", started=now(), signature=sig)
        dump(record, run_info)
        dump(out / "provenance.json", provenance)
        (out / ".work").mkdir(exist_ok=True)
        try:
            dump(out / "state/progress.json", dict(stage="preparing", updated=now()))
            groups, info = prepare(cfg, sources, out)
            print(
                len(groups),
                "groups;",
                info["selected_cells"],
                "distinct selected cells;",
                cfg["consensus_method"],
                flush=True,
            )
            progress = run_groups(out, groups, cfg, sig)
            progress.update(stage="reporting", updated=now())
            dump(out / "state/progress.json", progress)
            report, checksum = deliver(out, cfg, groups, info, versions)
            check(
                all(sha(p) == h for p, h in hashes.items())
                and code_hashes() == provenance["code"]
                and sha(cfg["iqtree"]) == versions["binary_sha256"],
                "Sources changed during execution",
            )
            progress.update(stage="complete", updated=now())
            dump(out / "state/progress.json", progress)
            run_info.update(
                status="complete",
                finished=now(),
                groups=len(groups),
                counts=report["counts"],
                built_cells=report["built_cells"],
                offline_sha256=checksum,
                methods=report["methods"],
                reused_stages=progress["reused_stages"],
            )
            dump(record, run_info)
            print(compact(run_info))
            print(out / "results.html")
        except BaseException as error:
            run_info.update(status="failed", error=str(error), finished=now())
            dump(record, run_info)
            dump(out / "state/progress.json", dict(stage="failed", updated=now(), error=str(error)))
            raise


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", required=True, help="Run JSON, all paths relative to this file")
    parser.add_argument(
        "--dry-run", action="store_true", help="Verify inputs and count groups without writing outputs"
    )
    parser.add_argument(
        "--resume", action="store_true", help="Reuse complete, matching search and fit receipts"
    )
    mode = parser.add_mutually_exclusive_group()
    for key in ("polytomy", "consensus50", "both"):
        mode.add_argument(
            "--" + key, action="store_const", const=key, dest="method", help=f"Override method with {key}"
        )
    args = parser.parse_args()
    try:
        run(args.config, args.method, args.dry_run, args.resume)
    except (ValueError, KeyError, OSError, RuntimeError, subprocess.CalledProcessError) as e:
        parser.exit(1, f"ERROR: {e}\n")
