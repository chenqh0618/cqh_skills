"""File contracts shared by the read splitter, statistics and verifier."""
from contextlib import contextmanager
import csv
import gzip
from pathlib import Path
import sqlite3


def sample_dir(cfg, sample):
    return Path(cfg["output_dir"]) / "samples" / sample / cfg["reference"]["target"]


def open_table(path, mode):
    kwargs = {"encoding": "utf-8", "newline": ""}
    if str(path).endswith(".gz"):
        return gzip.open(path, mode + "t", compresslevel=3, **kwargs)
    return open(path, mode, **kwargs)


@contextmanager
def table(path, fields):
    with open_table(path, "w") as stream:
        wr = csv.DictWriter(stream, fieldnames=fields, delimiter="\t", lineterminator="\n")
        wr.writeheader()
        yield wr


def rows(path):
    with open_table(path, "r") as stream:
        yield from csv.DictReader(stream, delimiter="\t")


def write_rows(path, fields, records):
    with table(path, fields) as wr:
        wr.writerows(records)


def ratio(n, total):
    return n / total if total else "NA"


@contextmanager
def temporary_db(path):
    """Never reused as a checkpoint. Delete partial data on retry."""
    path.unlink(missing_ok=True)
    db = sqlite3.connect(path)
    try:
        db.execute("PRAGMA journal_mode=OFF")
        db.execute("PRAGMA synchronous=OFF")
        db.execute("PRAGMA cache_size=-65536")
        db.execute("PRAGMA temp_store=FILE")
        yield db
    finally:
        db.close()
        path.unlink(missing_ok=True)
