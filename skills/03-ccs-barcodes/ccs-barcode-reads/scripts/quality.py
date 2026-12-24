"""Reconcile denominators and build library, sample and distribution tables."""
from collections import Counter, defaultdict
import json
from pathlib import Path

from records import ratio, rows, sample_dir, write_rows


def quantile(hist, percent):
    """Nearest-rank estimate with an explicit empty-set result."""
    total = sum(hist.values())
    if not total:
        return "NA"
    n = 0
    for value, freq in sorted((int(k), v) for k, v in hist.items()):
        n += freq
        if 100 * n >= percent * total:
            return value


def raw_summary(qc):
    raw = json.loads((qc / "raw.json").read_text())
    summary, histograms = [], []
    for name, data in raw.items():
        c = Counter(data["counts"])
        for metric in ("length", "passes", "qv"):
            for value, count in data[metric].items():
                histograms.append(dict(input_id=name, metric=metric, value=value, reads=count))
        row = dict(input_id=name, reads=c["reads"], bases=c["bases"], rq_reads=c["rq_reads"],
                   rq_missing=c["reads"]-c["rq_reads"], np_missing=c["reads"]-c["np_reads"],
                   qual_missing_reads=c["reads"]-c["qual_reads"], qual_bases=c["qual_bases"],
                   unusable_qual_bases=c["bases"]-c["qual_bases"])
        for metric in ("length", "passes"):
            for q in (10, 50, 90):
                row[f"{metric}_p{q}"] = quantile(data[metric], q)
        for metric, denom in (("reads", "rq_reads"), ("bases", "qual_bases")):
            for q in (20, 30):
                key = f"{metric}_q{q}"
                row[key] = c[key]
                row[key + "_fraction"] = ratio(c[key], c[denom])
        summary.append(row)
    write_rows(qc / "raw_qc.tsv", summary[0].keys(), summary)
    write_rows(qc / "raw_distributions.tsv", histograms[0].keys(), histograms)
    return summary


def check_groups(dest, stats):
    cells, sizes, totals = Counter(), Counter(), Counter()
    for row in rows(dest / "cell_stats.tsv.gz"):
        n, u = int(row["n_reads"]), int(row["n_umis"])
        if not 0 <= u <= n or int(row["exact_reads"]) + int(row["rescued_reads"]) != n:
            raise ValueError(f"Invalid cell counts for {row['cell_key']}")
        cells["reads_per_cell", n] += 1
        cells["umis_per_cell", u] += 1
        totals.update(whitelist=1, matched_cells=int(n > 0), reads=n, umis=u,
                      remaining_umis=int(row["remaining_umis"]), remaining_reads=int(row["remaining_reads"]))
    for row in rows(dest / "umi_stats.tsv.gz"):
        n = int(row["n_reads"])
        if n < 1 or int(row["exact_reads"]) + int(row["rescued_reads"]) != n:
            raise ValueError(f"Invalid UMI counts for {row['cell_key']}")
        sizes["reads_per_umi", n] += 1
        if int(row["used_for_reference"]):
            sizes["retained_reads_per_umi", n] += 1
        totals.update(group_reads=n, groups=1, group_exact=int(row["exact_reads"]),
                      retained_group_reads=n * int(row["used_for_reference"]))
    if (totals["whitelist"] != stats["whitelist"] or totals["matched_cells"] != stats["matched_cells"] or
            not totals["reads"] == totals["group_reads"] == stats["matched_reads"] or
            not totals["umis"] == totals["groups"] == stats["umis"] or
            totals["remaining_umis"] != stats["remaining_umis"] or
            not totals["remaining_reads"] == totals["retained_group_reads"] == stats["remaining_reads"] or
            totals["group_exact"] != stats["exact_reads"]):
        raise ValueError(f"Cell, UMI and read summaries disagree: {dest}")
    return cells + sizes


def qc_tables(cfg):
    qc = Path(cfg["output_dir"]) / "qc"
    raw = raw_summary(qc)
    align = Counter(json.loads((qc / "alignment.json").read_text()))
    match = json.loads((qc / "matching.json").read_text())
    primary = sum(r["reads"] for r in raw)
    if primary != align["primary_reads"] or align["retained"] != match["retained"]:
        raise ValueError("Raw and alignment totals differ")
    if sum(v for k, v in align.items() if k not in ("primary_reads", "nonprimary_alignment")) != primary:
        raise ValueError("Invalid alignment audit totals")
    recovery = defaultdict(Counter)
    failures = Counter()
    for key, n in align.items():
        if key not in ("primary_reads", "retained", "nonprimary_alignment"):
            failures["alignment", key] += n
    for r in rows(qc / "assignment.tsv"):
        n, matched = int(r["reads"]), int(r["matched_reads"])
        if not r["sample"]:
            failures["sample", r["reason"]] += n
            continue
        x = recovery[r["sample"]]
        method = r["method"]
        if method == "primer_suffix":
            method = "suffix_4_6" if int(r["tag_length"]) <= 6 else "suffix_7_plus"
        x["assigned"] += n
        x["matched"] += matched
        x[method] += n
        x["matched_" + method] += matched
    for r in rows(qc / "cell_matching.tsv"):
        n = int(r["reads"])
        if r["reason"] != "matched":
            failures["cell", r["reason"]] += n
        else:
            recovery[r["sample"]]["grade" + r["cell_match_grade"]] += n
    samples, dist = [], []
    for line in rows(qc / "samples.tsv"):
        dest = sample_dir(cfg, line["sample"])
        data = json.loads((dest / "summary.json").read_text())
        sample = data["sample"]
        if any(str(data[key]) != value for key, value in line.items()):
            raise ValueError(f"Sample summary disagrees for {sample}")
        hist = check_groups(dest, data)
        for (metric, value), count in sorted(hist.items()):
            dist.append(dict(sample=sample, target=data["target"], metric=metric, value=value, count=count))
        x = recovery[sample]
        if (x["matched"], x["grade1"], x["grade2"]) != (data["matched_reads"], data["exact_reads"],
                                                     data["rescued_reads"]):
            raise ValueError(f"Sample/cell assignment summaries disagree for {sample}")
        for k in ("exact", "suffix_4_6", "suffix_7_plus", "provided"):
            data["assigned_" + k] = x[k]
            data["matched_" + k] = x["matched_" + k]
        for metric in ("reads_per_cell", "umis_per_cell", "reads_per_umi"):
            freqs = {v: n for (m, v), n in hist.items() if m == metric}
            for pct in (50, 90):
                data[f"{metric}_p{pct}"] = quantile(freqs, pct)
        data.update(assigned=x["assigned"], read_recovery=ratio(x["matched"], x["assigned"]),
                    cell_recovery=ratio(data["matched_cells"], data["whitelist"]))
        samples.append(data)
    stages = [("primary", primary), ("mapped", primary-align["unmapped"]), ("retained", match["retained"]),
              ("assigned", match["assigned"]), ("matched", match["matched"])]
    flow = []
    previous = primary
    for stage, n in stages:
        if not 0 <= n <= previous:
            raise ValueError(f"Inconsistent flow at {stage}")
        flow.append(dict(stage=stage, reads=n, previous=previous, step_fraction=ratio(n, previous),
                         raw_fraction=ratio(n, primary)))
        previous = n
    if (sum(r["assigned"] for r in samples) != match["assigned"] or
            sum(r["matched_reads"] for r in samples) != match["matched"] or
            sum(failures.values()) + match["matched"] != primary):
        raise ValueError("Unbalanced assignment losses and matched reads")
    losses = [dict(stage=k, reason=r, reads=n) for (k, r), n in sorted(failures.items())]
    write_rows(qc / "flow.tsv", flow[0].keys(), flow)
    write_rows(qc / "losses.tsv", ["stage", "reason", "reads"], losses)
    write_rows(qc / "recovery.tsv", samples[0].keys(), samples)
    write_rows(qc / "distributions.tsv.gz", ["sample", "target", "metric", "value", "count"], dist)
    return raw, flow, samples, losses
