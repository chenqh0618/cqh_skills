"""Portable TSV, deterministic gzip, file receipts and exclusive ownership of output."""
from contextlib import contextmanager
import csv
import fcntl
import gzip
import hashlib
import io
import json
import os
from pathlib import Path

NA = "NA"
csv.field_size_limit(2**30)


def check(ok, *detail):
    if not ok:
        raise ValueError(" ".join(map(str, detail)))


def frac(n, total):
    return n / total if total else NA


def rows(path):
    path = Path(path)
    with (gzip.open(path, "rt", newline="") if path.suffix == ".gz" else path.open(newline="")) as stream:
        for r in csv.DictReader(stream, delimiter="\t"):
            check(None not in r and None not in r.values(), "Malformed TSV", path)
            yield r


@contextmanager
def output(path):
    path = Path(path)
    if path.suffix == ".gz":
        with path.open("wb") as f, gzip.GzipFile(filename="", fileobj=f, mode="wb", compresslevel=3,
                                                  mtime=0) as z, io.TextIOWrapper(z, newline="") as text:
            yield text
    else:
        with path.open("w", newline="") as f:
            yield f


@contextmanager
def table(path, fields):
    with output(path) as f:
        wr = csv.writer(f, delimiter="\t", lineterminator="\n")
        wr.writerow(fields)
        yield wr.writerow


def save_table(path, fields, records):
    with table(path, fields) as write:
        for r in records:
            if isinstance(r, dict):
                write([r[name] for name in fields])
            else:
                write(r)


def load(path):
    return json.loads(Path(path).read_text())


def save(path, data):
    path = Path(path)
    temp = path.with_name(path.name + ".tmp")
    with temp.open("w") as f:
        json.dump(data, f, indent=2, ensure_ascii=False, allow_nan=False)
        f.write("\n")
        f.flush()
        os.fsync(f.fileno())
    temp.replace(path)


def digest(path):
    with Path(path).open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def signature(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, allow_nan=False).encode()).hexdigest()


def files(root, paths):
    return [{"path": str(p.relative_to(root)), "bytes": p.stat().st_size, "sha256": digest(p)}
            for p in sorted(paths) if p.is_file()]


def verified(root, receipt, stamp):
    if not receipt.is_file():
        return False
    try:
        data = load(receipt)
        if data.get("signature") != stamp or not data["files"]:
            return False
        for info in data["files"]:
            p = root / info["path"]
            if not p.resolve().is_relative_to(root) or not p.is_file() or (
                    p.stat().st_size != info["bytes"] or digest(p) != info["sha256"]):
                return False
        return True
    except (KeyError, OSError, ValueError, TypeError):
        return False


@contextmanager
def lock_output(root, stamp, resume):
    root.mkdir(parents=True, exist_ok=True)
    fd = os.open(root, os.O_RDONLY | os.O_DIRECTORY)
    try:
        fcntl.flock(fd, fcntl.LOCK_EX | fcntl.LOCK_NB)
        for p in root.rglob("*"):
            check(not p.is_symlink() and (p.is_dir() or (p.is_file() and p.stat().st_nlink == 1)),
                  "Unsafe output link or special file:", p)
        record = root / "state/run.json"
        if record.is_file():
            check(resume, "Output exists. Use --resume or a new output_dir")
            check(load(record)["signature"] == stamp, "Input, settings or implementation changed. Use a new output_dir")
        else:
            check(not any(root.iterdir()), "Use a new output_dir:", root)
            record.parent.mkdir()
            save(record, {"signature": stamp})
        yield
    finally:
        os.close(fd)
