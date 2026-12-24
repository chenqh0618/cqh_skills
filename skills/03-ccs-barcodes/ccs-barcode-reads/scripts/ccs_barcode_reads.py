#!/usr/bin/env python3
"""Assign raw CCS reads to samples and cells and derive sample-specific recode references."""
import argparse
import json
from pathlib import Path
import signal
import subprocess
import sys

from hmf import profile
from report import report
from run_storage import (check_root, check_space, clean_scratch, open_run, output_lock,
                         file_record, space_required, start_scratch, verified, work_path, write_json)
from settings import inspect_inputs, load_config, matching_algorithms, signature, utc_now, versions


def prepare(cfg):
    reference, _, _ = inspect_inputs(cfg)
    out = Path(cfg["output_dir"])
    for name in ("audit", "logs", "qc", "samples"):
        (out / name).mkdir(exist_ok=True)
    config = out / "config.resolved.json"
    write_json(config, cfg)
    fasta = work_path(cfg) / "reference.fa"
    fasta.write_text(f">{cfg['reference']['target']}\n{reference}\n")
    return [fasta, config]


def pipeline_stages():
    # Inspecting the packaged sequences requires neither a BAM nor a sequencing environment.
    from alignment import align, fish, normalize
    from matching import match
    from sample_reference import estimate
    return (prepare, align, normalize, fish, match, estimate, report)


def receipt(out, stage):
    return out / "state" / f"{stage.__name__}.done.json"


def finish(cfg, state, provenance):
    out = Path(cfg["output_dir"])
    data = json.loads(receipt(out, report).read_text())
    clean_scratch(cfg, state)
    manifest = out / "run_manifest.json"
    payload = dict(provenance, status="complete", signature=state["signature"], versions=state["versions"],
                   completed_at=data["completed_at"], scratch_state="cleaned", files=data["files"])
    if not manifest.is_file() or manifest.read_text() != json.dumps(payload, ensure_ascii=False, indent=2):
        write_json(manifest, payload)
    write_json(out / "state/progress.json", {"stage": "complete", "updated_at": utc_now()})
    print(f"Complete: {manifest}", flush=True)


def run_library(cfg, resume):
    out = Path(cfg["output_dir"])
    stamp, provenance = signature(cfg)
    with output_lock(out):
        state = open_run(cfg, stamp, versions(cfg), resume)
        if resume and verified(receipt(out, report), stamp):
            print("Validated completed delivery", flush=True)
            finish(cfg, state, provenance)
            return
        check_root(cfg)
        work = work_path(cfg)
        used = sum(p.stat().st_size for p in work.rglob("*") if p.is_file()) if work.exists() else 0
        check_space(cfg, max(0, space_required(cfg)-used))
        start_scratch(cfg, state)
        (out / "run_manifest.json").unlink(missing_ok=True)
        stages = pipeline_stages()
        for idx, stage in enumerate(stages):
            if resume and verified(receipt(out, stage), stamp):
                print(f"Reusing {stage.__name__}", flush=True)
                continue
            check_space(cfg)
            for later in stages[idx:]:
                receipt(out, later).unlink(missing_ok=True)
            progress = {"stage": stage.__name__, "updated_at": utc_now()}
            write_json(out / "state/progress.json", progress)
            print(f"[{progress['updated_at']}] {stage.__name__}", flush=True)
            files = stage(cfg)
            if stage == report:
                if signature(cfg)[0] != stamp or versions(cfg) != state["versions"]:
                    raise ValueError("Inputs, code or software changed during this run")
                files = [out / "report.html", out / "config.resolved.json"]
                for sub in ("audit", "qc", "samples"):
                    files.extend(sorted(p for p in (out / sub).rglob("*") if p.is_file()))
            records = [file_record(f, stage == report or f.suffix == ".json") for f in files]
            write_json(receipt(out, stage), dict(signature=stamp, completed_at=utc_now(), files=records))
        finish(cfg, state, provenance)


def interrupt(signum, frame):
    raise KeyboardInterrupt(f"Received signal {signum}")


def main():
    signal.signal(signal.SIGTERM, interrupt)
    ap = argparse.ArgumentParser(description=__doc__)
    inputs = ap.add_mutually_exclusive_group(required=True)
    inputs.add_argument("--show-builtin", metavar="HMF9|HMF10",
                        help="Print the complete cDNA design and raw reference without a project or BAM")
    inputs.add_argument("--config", help="Single-library JSON configuration")
    inputs.add_argument("--batch", help="JSON batch containing a list of library configurations")
    ap.add_argument("--dry-run", action="store_true", help="Check configuration and show the resource plan")
    ap.add_argument("--resume", action="store_true", help="Reuse verified stages only for an unchanged run")
    args = ap.parse_args()
    if args.show_builtin:
        print(json.dumps(profile(args.show_builtin, include_sequence=True), ensure_ascii=False, indent=2))
        return
    if args.batch:
        from library_batch import run_batch
        run_batch(args.batch, args.resume, args.dry_run)
        return
    cfg = load_config(args.config)
    reference, whitelist, tags = inspect_inputs(cfg)
    check_root(cfg)
    if args.dry_run:
        print(json.dumps(dict(target=cfg["reference"]["target"], reference_length=len(reference),
                              whitelist_cells=len(whitelist), sample_tag_lengths={s: len(t) for s, t in tags.items()},
                              algorithms=matching_algorithms(cfg), stages=[s.__name__ for s in pipeline_stages()],
                              versions=versions(cfg), effective_config=cfg, estimated_scratch_bytes=space_required(cfg)),
                         ensure_ascii=False, indent=2))
        return
    del whitelist
    run_library(cfg, args.resume)


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError, subprocess.CalledProcessError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        sys.exit(1)
