#!/usr/bin/env python3
"""Call fast, cluster_based, previous, both (first two) or all from shared ccs-barcode-reads outputs."""
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from datetime import datetime, timezone
import json
import multiprocessing
import os
from pathlib import Path
import shutil
import signal
import sqlite3
import sys

from aggregate import aggregate
from calling import run_pair
from inputs import config, inspect, methods, reference
from storage import check, files, load, lock_output, save, signature, verified


def now():
    return datetime.now(timezone.utc).isoformat()


def receipt(out, pair):
    return out / "state" / pair.sample / (pair.target + ".done.json")


def worker(pair, cfg, stamp):
    out = Path(cfg["output_dir"])
    run_pair(pair, cfg)
    dest = receipt(out, pair)
    dest.parent.mkdir(exist_ok=True, parents=True)
    paths = files(out, (out / pair.subdir).rglob("*"))
    save(dest, dict(sample=pair.sample, target=pair.target, signature=stamp, files=paths, completed=now()))
    return pair.sample, pair.target


def progress(out, stage, **kwargs):
    save(out / "state/progress.json", dict(stage=stage, updated=now(), **kwargs))


def run(path, resume=False, dry_run=False):
    cfg = config(path)
    pairs, manifest = inspect(cfg, full=not dry_run)
    stamp = signature(manifest)
    out = Path(cfg["output_dir"])
    cores = len(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else os.cpu_count() or 1
    workers = min(cores, cfg["workers"], len(pairs))
    if dry_run:
        sizes = []
        details = []
        for pair in pairs:
            raw, ref, summary = reference(pair)
            sizes.append(summary["matched_reads"] * (4*((len(raw)+7)//8)+400))
            details.append(dict(sample=pair.sample, target=pair.target, library=pair.library,
                                min_base_quality=pair.min_q, effective_bases=ref.size,
                                lineage_sites=len(ref.lineage), reference_status=summary["reference_status"],
                                matched_reads=summary["matched_reads"], matched_cells=summary["matched_cells"]))
        scratch = sum(sorted(sizes, reverse=True)[:workers])
        plan = dict(config=cfg, versions=manifest["versions"], signature=stamp,
                    libraries=len(cfg["runs"]), methods=methods(cfg), workers=workers,
                    estimated_scratch_bytes=scratch, free_scratch_bytes=shutil.disk_usage(cfg["scratch_root"]).free,
                    pairs=details)
        print(json.dumps(plan, indent=2, ensure_ascii=False))
        return
    with lock_output(out, stamp, resume):
        delivery = out / "run_manifest.json"
        if resume and verified(out, delivery, stamp):
            previous = load(delivery)
            if previous.get("status") == "complete" and previous.get("scratch_state") == "cleaned":
                print("Verified completed delivery:", delivery)
                return
        delivery.unlink(missing_ok=True)
        save(out / "config.resolved.json", cfg)
        pending = []
        for pair in pairs:
            done = receipt(out, pair)
            if resume and verified(out, done, stamp):
                print("Reusing", pair.sample, pair.target, flush=True)
            else:
                done.unlink(missing_ok=True)
                pending.append(pair)
        count = len(pairs) - len(pending)
        progress(out, "calling", finished=count, pairs=len(pairs))
        try:
            if pending:
                with ProcessPoolExecutor(max_workers=workers, mp_context=multiprocessing.get_context("spawn")) as pool:
                    jobs = [pool.submit(worker, p, cfg, stamp) for p in pending]
                    try:
                        for job in as_completed(jobs):
                            sample, target = job.result()
                            count += 1
                            progress(out, "calling", finished=count, pairs=len(pairs))
                            print(f"[{count}/{len(pairs)}] {sample} {target}", flush=True)
                    except BaseException:
                        for job in jobs:
                            job.cancel()
                        raise
            progress(out, "aggregating")
            from reporting import report
            data = aggregate(pairs, cfg)
            report(out, data, cfg)
            progress(out, "validating")
            check(signature(inspect(cfg, full=False)[1]) == stamp, "Input manifest or software changed during run")
            paths = []
            for p in pairs:
                ordered = load(receipt(out, p))
                check(ordered["signature"] == stamp, "Incomplete pair", p)
                paths.extend(ordered["files"])
            paths.extend(files(out, [out / "config.resolved.json", out / "report.html",
                        *(out / "qc").glob("*"), *(out / "samples").glob("*/cell_recovery.*.tsv.gz")]))
            check(len(paths) == len({f["path"] for f in paths}), "Duplicate published path")
            checks = ["input file SHA256", "BAM and metadata keys", "per-read coverage", "UMI ledger",
                      "sample reference, BED and lineage sites", "site categories", "variant spectra",
                      "cross-target identities", "whitelist totals", "local report links"]
            if "previous" in methods(cfg):
                checks.extend(["event anchor denominators", "accepted event projection and SNV support"])
            if len(methods(cfg)) > 1:
                checks.extend(["shared method input totals", "paired recovery and discordant sites"])
            save(out / "validation.json", {"status": "passed", "sample_targets": len(pairs),
                 "methods": list(methods(cfg)), "annotations": data["annotation_audit"], "checks": checks})
            paths.extend(files(out, [out / "validation.json"]))
            save(delivery, dict(manifest, signature=stamp, status="complete", scratch_state="cleaned",
                                completed=now(), files=paths))
            progress(out, "complete", pairs=len(pairs))
        except BaseException as exc:
            progress(out, "failed", error=str(exc))
            raise
    print("Complete:", delivery)


def interrupt(sig, frame):
    raise KeyboardInterrupt(f"Received signal {sig}")


if __name__ == "__main__":
    signal.signal(signal.SIGTERM, interrupt)
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", required=True, help="Path to the consensus JSON")
    parser.add_argument("--dry-run", action="store_true", help="Inspect manifests, intervals and BAM headers without writing")
    parser.add_argument("--resume", action="store_true", help="Reuse verified sample/target tasks with identical inputs")
    args = parser.parse_args()
    try:
        run(args.config, args.resume, args.dry_run)
    except (ValueError, KeyError, OSError, sqlite3.Error) as err:
        print("ERROR:", err, file=sys.stderr)
        sys.exit(1)
