"""Translate two cell-consensus evidence formats to the archive's binary alignment."""
import csv
import gzip
import re
from collections import Counter, defaultdict
from pathlib import Path


def table(path, required):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        missing = set(required) - set(reader.fieldnames or [])
        if missing:
            raise ValueError(f"{path}: missing columns {sorted(missing)}")
        for row in reader:
            if None in row or any(row[name] in (None, "") for name in required):
                raise ValueError(f"{path}:{reader.line_num}: malformed or empty required field")
            yield row


def read_reference(path, target):
    records = {}
    name = None
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                name = line[1:].split()[0]
                if name in records:
                    raise ValueError(f"Duplicate reference record {name!r}")
                records[name] = []
            elif name is None:
                raise ValueError(f"Missing FASTA header in {path}")
            else:
                records[name].append(line.upper())
    sequence = "".join(records.get(target, []))
    if not sequence or set(sequence) - set("ACGTN"):
        raise ValueError(f"Missing or invalid reference sequence for {target!r} in {path}")
    return sequence


def input_files(cfg):
    native = cfg["format"] == "ccs-cell-barcode"
    base = Path(cfg["input_dir"])
    return {
        "stats": base / "cell_stats.tsv",
        "variants": base / "cell_variants.tsv.gz",
        "consensus": base / ("cell_consensus.aligned.tsv.gz" if native else "cell_consensus.tsv.gz"),
        "reference": Path(cfg["reference"]),
        **({"cells": Path(cfg["cells"])} if cfg.get("cells") else {}),
    }


def read_cells(cfg, files, reference):
    native = cfg["format"] == "ccs-cell-barcode"
    key = "cell_key" if native else "cell"
    stats_fields = [key, "status", "sample"] if native else [key, "status", "cov_start", "cov_end"]
    stats = {}
    other_sample = set()
    counts = Counter()
    for row in table(files["stats"], stats_fields):
        cell = row[key]
        if any(ch in cell for ch in "\t\n\r"):
            raise ValueError(f"Cell identifier cannot be written to a single TSV field: {cell!r}")
        if cell in stats or cell in other_sample:
            raise ValueError(f"Duplicate cell identifier in stats: {cell}")
        if native and row["sample"] != cfg["sample"]:
            other_sample.add(cell)
            continue
        counts[row["status"]] += 1
        span = None if native else int(row["cov_end"]) - int(row["cov_start"])
        stats[cell] = (row["status"], span)
    if native and not stats:
        raise ValueError(f"Sample {cfg['sample']!r} absent from cell_stats.tsv")

    fields = [key, "sample", "target", "status", "aligned_sequence"] if native else [key, "seq"]
    if not native:
        span_threshold = cfg["min_coverage_length"] or int(len(reference) * cfg["min_coverage_frac"])
    seen, sequences = set(), {}
    for row in table(files["consensus"], fields):
        cell = row[key]
        if native and row["sample"] != cfg["sample"]:
            if cell not in other_sample:
                raise ValueError(f"Inconsistent sample for {cell}")
            continue
        if cell in seen or cell not in stats:
            raise ValueError(f"Duplicate consensus or missing stats for {cell}")
        seen.add(cell)
        status, span = stats[cell]
        if native and (row["target"] != cfg["target"] or row["status"] != status):
            raise ValueError(f"Target or status mismatch for {cell}")
        seq = row["aligned_sequence" if native else "seq"].upper()
        allowed = "ACGTN-" if native else "ACGTN-."
        if len(seq) != len(reference) or set(seq) - set(allowed):
            raise ValueError(f"Invalid reference projection for {cell}")
        if native:
            eligible = status == "pass"
        else:
            covered = len(seq) - seq.count(".")
            eligible = span >= span_threshold and covered / len(reference) >= cfg["min_covered_frac"]
        if eligible:
            sequences[cell] = seq

    required = {cell for cell, (status, _) in stats.items() if not native or status != "no_matched_reads"}
    if required - seen:
        raise ValueError(f"Missing consensus for {len(required - seen)} cells with stats")
    return sequences, stats.keys() | other_sample, {"stats_by_status": dict(counts),
                                                    "with_consensus": len(seen),
                                                    "eligible": len(sequences)}


def collect_events(cfg, files, seqs, known_cells, reference):
    native = cfg["format"] == "ccs-cell-barcode"
    key = "cell_key" if native else "cell"
    fields = [key, "pos", "ref", "alt", "type"]
    if native:
        fields.extend(["accepted", "conflict"])
    events = defaultdict(set)
    for row in table(files["variants"], fields):
        cell = row[key]
        if cell not in known_cells:
            raise ValueError(f"Unknown variant cell {cell!r}")
        if cell not in seqs:
            continue
        if native:
            accepted, conflict = row["accepted"].lower(), row["conflict"].lower()
            if accepted not in ("true", "false") or conflict not in ("true", "false"):
                raise ValueError(f"Invalid evidence flags for {cell}")
            if conflict == "true":
                raise ValueError(f"Conflict in a pass cell: {cell}")
            if accepted == "false":
                continue
        if row["type"] != "SNV" or (row["ref"], row["alt"]) not in (("C", "T"), ("G", "A")):
            continue
        index = int(row["pos"]) - 1
        if not 0 <= index < len(reference) or reference[index] != row["ref"]:
            raise ValueError(f"Variant disagrees with reference: {cell} at {row['pos']}")
        if native and seqs[cell][index] != row["alt"]:
            raise ValueError(f"Accepted SNV disagrees with aligned_sequence: {cell} at {row['pos']}")
        events[cell].add(index)
    return events


def write_matrix(path, cells, matrix, columns, labels):
    with path.open("w") as handle:
        print("cell", *(labels[j] for j in columns), sep="\t", file=handle)
        for cell in cells:
            row = matrix[cell]
            print(cell, *("NA" if row[j] == "?" else row[j] for j in columns), sep="\t", file=handle)


def tip_names(cells):
    # Preserve ordinary barcode labels. Reserve stable, reversible aliases for Newick delimiters.
    used = set(cells) | {"REF"}
    names = {}
    number = 0
    for cell in cells:
        if cell != "REF" and re.fullmatch(r"[A-Za-z0-9_.-]+", cell):
            names[cell] = cell
            continue
        while True:
            number += 1
            alias = f"cell_tip_{number}"
            if alias not in used:
                break
        names[cell] = alias
        used.add(alias)
    return names


def prepare(cfg, files, out):
    native = cfg["format"] == "ccs-cell-barcode"
    reference = read_reference(files["reference"], cfg["target"])
    seqs, known, counts = read_cells(cfg, files, reference)
    events = collect_events(cfg, files, seqs, known, reference)
    positions = sorted({pos for event_set in events.values() for pos in event_set})
    labels = [f"{p+1}:{reference[p]}>{'T' if reference[p] == 'C' else 'A'}" for p in positions]
    mask = "N-" if native else "."
    matrix = {}
    for cell, seq in seqs.items():
        calls = events.get(cell, set())
        matrix[cell] = "".join("?" if seq[p] in mask else "1" if p in calls else "0" for p in positions)
    cells = sorted(matrix)
    columns = [j for j, col in enumerate(zip(*matrix.values()))
               if len(col) - col.count("?") >= cfg["min_cells_per_site"]]
    write_matrix(out / "cell_mutation_matrix_lineage.tsv", cells, matrix, columns, labels)

    subset = "cells" in files
    if subset:
        with files["cells"].open() as handle:
            wanted = {line.strip() for line in handle if line.strip()}
        cells = sorted(wanted.intersection(cells))
        counts.update(requested=len(wanted), unmatched=len(wanted.difference(cells)))
        (out / "unmatched_cells.txt").write_text("".join(f"{cell}\n" for cell in sorted(wanted.difference(cells))))
    counts["selected"] = len(cells)
    kept = []
    before_frequency = 0
    polymorphic = 0
    for j in columns:
        states = [matrix[cell][j] for cell in cells]
        zeros, ones = states.count("0"), states.count("1")
        if subset and not (zeros and ones):
            continue
        before_frequency += 1
        if zeros + ones and ones / (zeros + ones) < cfg["max_mut_frac"]:
            kept.append(j)
            if zeros and ones:
                polymorphic += 1

    profiles = {cell: "".join(matrix[cell][j] for j in kept) for cell in cells}
    unobserved = [c for c in cells if kept and not profiles[c].strip("?")]
    if unobserved:
        (out / "no_observed_sites.txt").write_text("".join(f"{c}\n" for c in unobserved))
        for c in unobserved:
            del profiles[c]
    tips = tip_names(profiles)
    write_matrix(out / "filtered_matrix_for_tree.tsv", profiles, matrix, kept, labels)
    with (out / "tips.tsv").open("w") as handle:
        print("cell", "tip", sep="\t", file=handle)
        for cell, tip in tips.items():
            print(cell, tip, sep="\t", file=handle)
    with (out / "alignment.fasta").open("w") as handle:
        print(">REF", "0" * len(kept), sep="\n", file=handle)
        for cell, profile in profiles.items():
            print(f">{tips[cell]}", profile, sep="\n", file=handle)
    counts.update(no_observed_sites=len(unobserved), matrix_rows=len(profiles),
                  distinct_cell_profiles=len(set(profiles.values())) if kept else 0)
    sites = {"candidate": len(positions), "sample_matrix": len(columns),
             "before_frequency_filter": before_frequency, "tree_matrix": len(kept),
             "polymorphic": polymorphic}
    return {"cells": counts, "sites": sites, "reference_length": len(reference)}
