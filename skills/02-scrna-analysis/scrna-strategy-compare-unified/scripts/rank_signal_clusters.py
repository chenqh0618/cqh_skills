"""Rank the strongest cluster in each graph branch using fixed-signal counts."""

import argparse
import csv
import gzip
from collections import Counter, defaultdict
from itertools import groupby
from decimal import Decimal
from fractions import Fraction
from pathlib import Path
import sys


FIELDS = (
    "signal_type signal branch normalization integration reduction hvg pc k "
    "resolution cluster top_pct cutoff n_cells n_clusters n_high size hits"
).split()
STATS = "precision recall f1 same_f1_in_branch same_f1_branches".split()


def cluster_order(label):
    return (0, int(label), label) if label.isdecimal() else (1, 0, label)


def top_clusters(rows, *, grouped=False):
    """The automatic pipeline is already partition-ordered. Manual TSVs may be unordered."""
    branch_fields = {}
    signatures = {}
    notes = []

    def validate(row):
        signal = row["signal_type"], row["signal"]
        branch = row["branch"]
        res = Decimal(row["resolution"])
        if not res.is_finite() or not branch or not all(signal) or not row["cluster"]:
            raise ValueError(f"Invalid signal, branch, resolution or cluster: {row}")
        signature = (int(row["n_cells"]), int(row["n_high"]), Decimal(row["top_pct"]), Decimal(row["cutoff"]))
        if signatures.setdefault(signal, signature) != signature:
            raise ValueError(f"Inconsistent fixed signal: {signal}")
        metadata = tuple(row[k] for k in ("normalization", "integration", "reduction", "hvg", "pc", "k"))
        if branch_fields.setdefault(branch, metadata) != metadata:
            raise ValueError(f"Inconsistent graph metadata: {branch}")
        return signal, branch, res

    if grouped:
        groups = groupby(rows, key=validate)
    else:
        partitions = defaultdict(list)
        for row in rows:
            partitions[validate(row)].append(row)
        groups = partitions.items()
    by_branch = {}
    skipped = Counter()
    for (signal, branch, res), elements in groups:
        group = list(elements)
        total, high, _, _ = signatures[signal]
        labels = {r["cluster"] for r in group}
        sizes = [int(r["size"]) for r in group]
        hits = [int(r["hits"]) for r in group]
        if (
            len(labels) != len(group)
            or any(int(r["n_clusters"]) != len(group) for r in group)
            or sum(sizes) != total
            or sum(hits) != high
            or any(n <= 0 or not 0 <= h <= n for n, h in zip(sizes, hits))
        ):
            raise ValueError(f"Incomplete or inconsistent cluster counts: {signal}, {branch}, {res}")
        if len(group) < 2:
            skipped[signal] += 1
            continue
        if high in (0, total):
            continue
        for r, n, h in zip(group, sizes, hits):
            f1 = Fraction(2 * h, n + high)
            purity = Fraction(h, n)
            order = (-f1, -purity, branch, res, cluster_order(r["cluster"]))
            prev = by_branch.get((signal, branch))
            if prev is None or order[0] < prev[0][0]:
                by_branch[signal, branch] = (order, r, 1)
            elif order[0] == prev[0][0]:
                winner = (order, r) if order < prev[0] else prev[:2]
                by_branch[signal, branch] = (*winner, prev[2] + 1)

    winners = defaultdict(list)
    for (signal, branch), winner in by_branch.items():
        winners[signal].append(winner)

    result = []
    for signal, (total, high, _, _) in signatures.items():
        candidates = sorted(winners[signal], key=lambda item: item[0])
        tie_counts = Counter(order[0] for order, _, _ in candidates)
        if high in (0, total) or len(candidates) < 3 or skipped[signal]:
            notes.append(
                f"{signal}: high={high}/{total}, eligible branches={len(candidates)}, "
                f"single-cluster partitions excluded={skipped[signal]}"
            )
        for rank, (order, row, count) in enumerate(candidates[:3], 1):
            result.append(
                dict(
                    row,
                    rank=rank,
                    precision=float(-order[1]),
                    f1=float(-order[0]),
                    recall=int(row["hits"]) / high,
                    same_f1_in_branch=count,
                    same_f1_branches=tie_counts[order[0]],
                )
            )
    return result, notes


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("counts", type=Path, help="TSV or TSV.GZ of complete per-cluster counts")
    parser.add_argument("output", type=Path, help="New result TSV")
    args = parser.parse_args()
    opener = gzip.open if args.counts.suffix == ".gz" else open
    with opener(args.counts, "rt", encoding="utf-8", newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        columns = reader.fieldnames or []
        if set(FIELDS) - set(columns) or (set(STATS) | {"rank"}).intersection(columns):
            parser.error("Invalid input header; see references/signal-clusters.md")
        result, notes = top_clusters(reader)
    with args.output.open("x", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(
            stream, fieldnames=["rank", *columns, *STATS], delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(result)
    for note in notes:
        print(note, file=sys.stderr)


if __name__ == "__main__":
    main()
