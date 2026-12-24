"""Per-output locking, run-owned scratch, disk budgets and restart-safe cleanup."""
from contextlib import contextmanager
import fcntl
import hashlib
import json
import os
from pathlib import Path
import shutil
import uuid


DEFAULT_ROOT = "/home/data/cqh/analysis_cache"
OWNER = ".ccs-owner.json"


def digest(path):
    h = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def file_record(path, full_hash=False):
    path = Path(path).resolve()
    stat = path.stat()
    item = {"path": str(path), "bytes": stat.st_size, "mtime_ns": stat.st_mtime_ns}
    if full_hash:
        item["sha256"] = digest(path)
    return item


def verified(path, expected=None, check_hash=True):
    if not path.is_file():
        return False
    try:
        data = json.loads(path.read_text())
        if not data.get("files") or (expected and data["signature"] != expected):
            return False
        for item in data["files"]:
            current = Path(item["path"])
            if not current.is_file():
                return False
            full = check_hash and "sha256" in item
            if file_record(current, full) != {k: v for k, v in item.items() if full or k != "sha256"}:
                return False
    except (KeyError, TypeError, OSError, ValueError):
        return False
    return True


def write_json(path, data):
    path = Path(path)
    temporary = path.with_name(path.name + ".tmp")
    with temporary.open("w") as handle:
        json.dump(data, handle, ensure_ascii=False, indent=2)
        handle.write("\n")
        handle.flush()
        os.fsync(handle.fileno())
    temporary.replace(path)


def work_path(cfg):
    key = hashlib.sha256(cfg["output_dir"].encode()).hexdigest()
    return Path(cfg["scratch_root"]) / ("ccs-" + key)


def check_root(cfg):
    root = Path(cfg["scratch_root"])
    out = Path(cfg["output_dir"])
    if root.is_relative_to(out) or out.is_relative_to(root):
        raise ValueError("scratch_root and output_dir must be disjoint directories")
    if not root.is_dir() or not os.access(root, os.W_OK | os.X_OK):
        raise ValueError(f"SSD root unavailable: {root}. Configure an existing writable scratch_root.")
    return root


def space_required(cfg):
    """Estimated peak from E01 BAM runs; users can override for other inputs."""
    peak = cfg["execution"]["estimated_scratch_bytes"]
    if peak is None:
        peak = 48 * sum(Path(i["path"]).stat().st_size for i in cfg["inputs"])
    return peak


def check_space(cfg, additional_bytes=0):
    root = check_root(cfg)
    free = shutil.disk_usage(root).free
    minimum = cfg["execution"]["ssd_reserve_bytes"] + additional_bytes
    if free < minimum:
        raise OSError(f"Insufficient scratch space at {root}: {free} bytes free, {minimum} required")
    return free


@contextmanager
def output_lock(out):
    out.mkdir(exist_ok=True, parents=True)
    fd = os.open(out, os.O_RDONLY | os.O_DIRECTORY)
    try:
        try:
            fcntl.flock(fd, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            raise ValueError(f"Output directory is in use: {out}") from None
        yield
    finally:
        os.close(fd)


def check_output_tree(directory):
    if not directory.exists():
        return
    if directory.is_symlink() or not directory.is_dir():
        raise ValueError(f"Not an independent output directory: {directory}")
    for p in directory.rglob("*"):
        if p.is_symlink() or not (p.is_dir() or (p.is_file() and p.stat().st_nlink == 1)):
            raise ValueError(f"Unsafe linked or special output: {p}")


def open_run(cfg, signature, versions, resume):
    out = Path(cfg["output_dir"])
    check_output_tree(out)
    path = out / "state/run.json"
    if path.is_file():
        run = json.loads(path.read_text())
        if not resume:
            raise ValueError("Output already exists; use --resume or a new output_dir")
        if run["signature"] != signature or run["versions"] != versions:
            raise ValueError("Input/config/code/software changed; use a new output_dir")
        return run
    if any(p.is_file() or p.is_symlink() for p in out.rglob("*")):
        raise ValueError("Output directory contains unrecognized files. Use a new output_dir")
    (out / "state").mkdir(exist_ok=True)
    run = {"owner": uuid.uuid4().hex, "signature": signature, "versions": versions,
           "scratch_state": "pending", "work_dir": str(work_path(cfg))}
    write_json(path, run)
    return run


def owned_path(cfg, run):
    p = work_path(cfg)
    if str(p) != run["work_dir"] or p.resolve() != p:
        raise ValueError("Scratch path changed or is a symlink")
    return p


def require_owner(path, run):
    marker = path / OWNER
    if marker.is_symlink() or not marker.is_file() or json.loads(marker.read_text()) != run["owner"]:
        raise ValueError(f"Scratch directory does not belong to this run: {path}")


def start_scratch(cfg, run):
    path = owned_path(cfg, run)
    if path.exists():
        require_owner(path, run)
    else:
        path.mkdir(mode=0o700)
        write_json(path / OWNER, run["owner"])
    (Path(cfg["output_dir"]) / "state/cleanup.done.json").unlink(missing_ok=True)
    run["scratch_state"] = "active"
    write_json(Path(cfg["output_dir"]) / "state/run.json", run)
    for key in ("TMPDIR", "TMP", "TEMP", "SQLITE_TMPDIR"):
        os.environ[key] = str(path)


def clean_scratch(cfg, run):
    path = owned_path(cfg, run)
    record = Path(cfg["output_dir"]) / "state/run.json"
    if path.exists():
        marker = path / OWNER
        # An interrupted cleanup may already have removed the marker from an empty directory.
        if not (run["scratch_state"] == "cleaning" and not any(path.iterdir())):
            require_owner(path, run)
            if run["scratch_state"] != "cleaning":
                run["scratch_file_bytes_before_cleanup"] = sum(
                    p.stat().st_size for p in path.rglob("*") if not p.is_symlink() and p.is_file())
            run["scratch_state"] = "cleaning"
            write_json(record, run)
            for child in path.iterdir():
                if child.name == OWNER:
                    continue
                if child.is_symlink() or not child.is_dir():
                    child.unlink()
                else:
                    shutil.rmtree(child)
            marker.unlink()
        path.rmdir()
    if run["scratch_state"] != "cleaned":
        run["scratch_state"] = "cleaned"
        write_json(record, run)
    # Published last so external schedulers can distinguish verification from cleanup.
    done = record.with_name("cleanup.done.json")
    receipt = {"signature": run["signature"], "scratch_state": "cleaned"}
    if not done.exists() or json.loads(done.read_text()) != receipt:
        write_json(done, receipt)
