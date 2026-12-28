"""Lossless I/O and portable paths shared by the command line and reports."""

import csv
import gzip
import hashlib
import json
import re
from contextlib import contextmanager
from datetime import datetime
from pathlib import Path

SKILL = Path(__file__).resolve().parents[1]
KEYS = "id sample target analysis_celltype threshold"
BASES = "ACGT"
METHODS = ("polytomy", "consensus50")
CONSENSUS = ("fast", "cluster_based", "previous")
TARGETS = ("HMF9", "HMF10")
PAIRED = "_".join(TARGETS)
CUTS = {1: "ge1", 2: "gt1"}
MODEL = "GTR{0,1,0,0,1,0}+FO+I+G"
ROUNDS = ((4, 1000), (4, 2000)) + tuple((k, 2000) for k in (3, 5, 2, 6, 7, 8, 9, 10))


def check(ok, *message):
    if not ok:
        raise ValueError(" | ".join(map(str, message)))


def now():
    return datetime.now().astimezone().isoformat(timespec="seconds")


def sha(path):
    with open(path, "rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def digest(text):
    return hashlib.sha256(text.encode()).hexdigest()


def compact(value):
    return json.dumps(value, ensure_ascii=False, separators=(",", ":"), allow_nan=False)


def load(path):
    return Path(path).read_text(encoding="utf-8")


def atomic(path, text):
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".part")
    tmp.write_text(text, encoding="utf-8")
    tmp.replace(path)


def dump(path, value):
    atomic(path, json.dumps(value, ensure_ascii=False, indent=2, allow_nan=False) + "\n")


def open_text(path, mode="rt"):
    return (gzip.open if str(path).endswith(".gz") else open)(
        path, mode, encoding="utf-8-sig" if mode == "rt" else "utf-8", newline=""
    )


def rows(path, required=""):
    with open_text(path) as f:
        reader = csv.DictReader(f, delimiter="\t")
        fields = reader.fieldnames or []
        check(
            fields and len(set(fields)) == len(fields) and set(required.split()) <= set(fields),
            path,
            "Missing or duplicate columns",
            required,
        )
        for r in reader:
            check(None not in r and None not in r.values(), path, reader.line_num, "Bad TSV width")
            yield r


@contextmanager
def table(path, fields):
    if path is None:
        yield lambda **kw: None
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    with open_text(path, "wt") as f:
        writer = csv.DictWriter(f, fields.split(), delimiter="\t", lineterminator="\n", restval="NA")
        writer.writeheader()

        def emit(**row):
            writer.writerow({k: v if v is not None else "NA" for k, v in row.items()})

        yield emit


def write_rows(path, fields, records):
    with table(path, fields) as emit:
        for record in records:
            emit(**record)


def fasta(path):
    sequences = {}

    def add(name, bases):
        seq = "".join(bases).upper()
        check(seq and not seq.strip("ACGTN-"), path, name, "Invalid DNA sequence")
        sequences[name] = seq

    with open_text(path) as f:
        name = None
        bases = []
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    add(name, bases)
                name = line[1:].split(maxsplit=1)[0] if line[1:].strip() else ""
                check(name and name not in sequences, path, "Missing/duplicate FASTA ID", name)
                bases = []
            else:
                check(name is not None, path, "FASTA needs a header")
                bases.append(line)
        if name is not None:
            add(name, bases)
    return sequences


def save_fasta(path, ref, records=()):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8") as f:
        f.write(f">REF\n{ref}\n")
        for name, seq in records:
            check(name != "REF" and not re.search(r"\s", name) and len(seq) == len(ref), path, name)
            f.write(f">{name}\n{seq}\n")


def slug(value):
    if (
        re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]{0,54}", value)
        and "__" not in value
        and not value.endswith(".")
    ):
        return value
    return "label-" + digest(value)[:16]


def group_js(path, data=None):
    # One local script per group also works when opened directly via file://.
    prefix = "window.loadTree("
    if data is not None:
        atomic(path, prefix + compact(data).replace("<", r"\u003c") + ");\n")
    else:
        text = load(path).strip()
        check(text.startswith(prefix) and text.endswith(");"), path, "Invalid group data")
        return json.loads(text[len(prefix) : -2])
