"""Schedule independent library processes against CPU and per-filesystem SSD budgets."""
import fcntl
import json
import os
from pathlib import Path
import shutil
import signal
import subprocess
import sys
import time

from settings import inspect_inputs, load_config, matching_algorithms, utc_now
from run_storage import check_root, space_required, verified, write_json


def read_batch(path):
    plan = json.loads(path.read_text())
    if not isinstance(plan, dict) or set(plan) - {"configs", "cpu_budget", "max_parallel_libraries"}:
        raise ValueError("Batch accepts configs, cpu_budget and max_parallel_libraries")
    entries = plan.get("configs")
    if not isinstance(entries, list) or not entries or not all(isinstance(v, str) for v in entries):
        raise ValueError("configs must be a nonempty list of library config paths")
    cores = len(os.sched_getaffinity(0))
    limit = plan.get("max_parallel_libraries", 2)
    budget = plan.get("cpu_budget", cores)
    if any(type(v) is not int or v < 1 for v in (limit, budget)):
        raise ValueError("CPU and library budgets must be positive integers")
    budget = min(budget, cores)
    jobs = []
    inputs = {path}
    pairs, libraries, bams = set(), set(), set()
    for entry in entries:
        config = (path.parent / entry).resolve()
        cfg = load_config(config)
        _, whitelist, _ = inspect_inputs(cfg)
        if cfg["library"] in libraries:
            raise ValueError(f"Repeated library: {cfg['library']}")
        libraries.add(cfg["library"])
        assigned = {(s, cfg["reference"]["target"]) for s, _ in whitelist}
        if assigned & pairs:
            raise ValueError(f"Duplicate sample/target in batch: {sorted(assigned & pairs)}")
        pairs.update(assigned)
        for item in cfg["inputs"]:
            stat = Path(item["path"]).stat()
            identity = stat.st_dev, stat.st_ino
            if identity in bams:
                raise ValueError("A raw BAM may occur only once in a batch")
            bams.add(identity)
        inputs.update([config, Path(cfg["reference"]["fasta"]), Path(cfg["whitelist"])])
        inputs.update(Path(i["path"]) for i in cfg["inputs"])
        if isinstance(cfg["sample_tags"], str):
            inputs.add(Path(cfg["sample_tags"]))
        root = check_root(cfg)
        out = Path(cfg["output_dir"])
        if cfg["threads"] > budget:
            raise ValueError(f"{config} requests more threads than the effective CPU budget {budget}")
        for other in jobs:
            for here in (out, Path(cfg["work_dir"])):
                for prev in (Path(other["output"]), Path(other["work"])):
                    if prev.is_relative_to(here) or here.is_relative_to(prev):
                        raise ValueError(f"Overlapping library output or work directories: {prev}, {here}")
        jobs.append({"config": str(config), "output": str(out), "work": cfg["work_dir"],
                     "library": cfg["library"], "target": cfg["reference"]["target"],
                     "analysis_interval": cfg["analysis_interval"], "exclude_intervals": cfg["exclude_intervals"],
                     "layout": cfg["layout"], "filters": cfg["filters"],
                     "sample_assignment": cfg["sample_assignment"], "reference_estimation": cfg["reference_estimation"],
                     "cell_rescue_max_edits": cfg["cell_rescue_max_edits"], "samples": sorted(s for s, _ in assigned),
                     "algorithms": matching_algorithms(cfg),
                     "scratch_root": str(root), "device": root.stat().st_dev, "threads": cfg["threads"],
                     "reserve": cfg["execution"]["ssd_reserve_bytes"], "estimate": space_required(cfg),
                     "evidence_workers": cfg["execution"]["evidence_workers"]})
    for suffix in (".lock", ".status.json", ".status.json.tmp"):
        dest = path.with_suffix(path.suffix + suffix)
        if dest in inputs or dest.is_symlink() or (dest.exists() and (not dest.is_file() or dest.stat().st_nlink != 1)):
            raise ValueError(f"Unsafe batch control path: {dest}")
    for job in jobs:
        if any(p.is_relative_to(Path(job["output"])) or p.is_relative_to(Path(job["work"])) for p in inputs):
            raise ValueError("Batch input overlaps a library output or scratch directory")
    return jobs, limit, budget


def run_batch(filename, resume, dry_run):
    path = Path(filename).resolve()
    jobs, limit, budget = read_batch(path)
    status = {"cpu_budget": budget, "max_parallel_libraries": limit, "libraries": jobs}
    if dry_run:
        # Maximum CPU-feasible concurrency; the disk check at launch may reduce it.
        total = 0
        count = 0
        for job in sorted(jobs, key=lambda j: j["threads"]):
            total += job["threads"]
            if total > budget or count == limit:
                break
            count += 1
        status["cpu_feasible_libraries"] = count
        print(json.dumps(status, indent=2))
        return
    with path.with_suffix(path.suffix + ".lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        schedule(path.with_suffix(path.suffix + ".status.json"), jobs, status, resume)


def schedule(status_path, jobs, status, resume):
    pending = jobs.copy()
    active = {}
    for job in jobs:
        job["status"] = "queued"
        # Completed runs only validate and finish any interrupted cleanup.
        job["verified"] = False
        job["remaining"] = job["estimate"]
        if resume:
            if verified(Path(job["output"]) / "state/report.done.json", check_hash=False):
                job["verified"] = True
                job["remaining"] = 0
            else:
                used = sum(p.stat().st_size for p in Path(job["work"]).rglob("*") if p.is_file())
                job["remaining"] = max(0, job["estimate"] - used)

    def snapshot():
        status["updated_at"] = utc_now()
        for job in jobs:
            job["free_bytes"] = shutil.disk_usage(job["scratch_root"]).free
            state = Path(job["output"]) / "state"
            for filename, key in (("progress.json", "progress"), ("extraction_progress.json", "extraction")):
                if (state / filename).exists():
                    job[key] = json.loads((state / filename).read_text())
        write_json(status_path, status)

    def stop(proc):
        try:
            os.killpg(proc.pid, signal.SIGTERM)
            proc.wait(timeout=10)
        except subprocess.TimeoutExpired:
            os.killpg(proc.pid, signal.SIGKILL)
            proc.wait()
        except ProcessLookupError:
            pass

    next_snapshot = 0.0
    try:
        snapshot()
        while active or pending:
            changed = False
            for proc, job in list(active.items()):
                code = proc.poll()
                if code is None and shutil.disk_usage(job["scratch_root"]).free < job["reserve"] and not job["verified"]:
                    job["error"] = "SSD free space below reserve"
                    stop(proc)
                    code = proc.returncode
                if code is not None:
                    job.update(status="complete" if code == 0 else "failed", exit_code=code, finished_at=utc_now())
                    del active[proc]
                    changed = True
            for job in pending.copy():
                running = list(active.values())
                if len(running) >= status["max_parallel_libraries"]:
                    break
                if sum(j["threads"] for j in running) + job["threads"] > status["cpu_budget"]:
                    continue
                same_disk = [j for j in running if j["device"] == job["device"]]
                # Conservatively reserve the whole admitted estimate until the library frees its scratch.
                reserve = max([job["reserve"]] + [j["reserve"] for j in same_disk])
                required = reserve + sum(j["remaining"] for j in same_disk) + job["remaining"]
                if not job["verified"] and shutil.disk_usage(job["scratch_root"]).free < required:
                    continue
                command = [sys.executable, "-B", str(Path(__file__).with_name("ccs_barcode_reads.py")),
                           "--config", job["config"]]
                if resume:
                    command.append("--resume")
                proc = subprocess.Popen(command, start_new_session=True)
                job.update(status="running", pid=proc.pid, started_at=utc_now())
                active[proc] = job
                pending.remove(job)
                changed = True
            if not active and pending:
                for job in pending:
                    job.update(status="blocked", error="Insufficient SSD space for estimated scratch and reserve")
                raise OSError("Insufficient SSD space; see " + str(status_path))
            if changed or time.monotonic() >= next_snapshot:
                snapshot()
                next_snapshot = time.monotonic() + 10
            if active:
                time.sleep(0.5)
        if any(job["status"] != "complete" for job in jobs):
            raise ValueError("Some libraries failed; see " + str(status_path))
    finally:
        for proc, job in active.items():
            stop(proc)
            job["status"] = "interrupted"
        snapshot()
