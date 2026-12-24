"""Call a sample reference from retained reads while keeping all matched reads."""
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from itertools import zip_longest
import multiprocessing
from pathlib import Path

import pysam

from matching import META_FIELDS
from records import ratio, rows, sample_dir, table, write_rows
from run_storage import check_space, write_json
from settings import inspect_inputs
from site_evidence import Counts, DNA, Projector, trim_cutoff


def site_rows(cfg, sample, reference, counts, projector):
    columns = dict(counts.columns(len(reference)))
    first, last = cfg["analysis_interval"]
    limits = cfg["reference_estimation"]
    min_cov = Fraction(str(limits["min_coverage"]))
    threshold = Fraction(str(limits["alt_frequency"]))
    total = counts.retained
    for i, ref in enumerate(reference):
        pos = i + 1
        included = first <= pos <= last and not any(a <= pos <= b for a, b in cfg["exclude_intervals"])
        values = {key: vector[i] for key, vector in columns.items()}
        depth = sum(values["reads_" + b] for b in DNA)
        n_votes = sum(values["umi_votes_" + b] for b in DNA)
        if not (0 <= n_votes <= values["callable_umis"] <= depth <= total and
                values["callable_cells"] <= values["callable_umis"]):
            raise ValueError(f"Inconsistent denominators at {sample}:{pos}")
        effective = included and ref in DNA and total > 0 and depth >= min_cov * total
        alt = vote_alt = ""
        for b in DNA:
            reads, votes = values["reads_" + b], values["umi_votes_" + b]
            values["reads_fraction_" + b] = ratio(reads, depth)
            values["umi_fraction_" + b] = ratio(votes, n_votes)
            if b != ref and reads > threshold * depth:
                alt = b
            if b != ref and votes > threshold * n_votes:
                vote_alt = b
        if not included:
            reason = "outside_design"
        elif ref not in DNA:
            reason = "ambiguous_reference"
        elif not depth:
            reason = "no_callable_reads"
        elif not effective:
            reason = "low_coverage"
        elif not alt:
            reason = "no_dominant_alt"
        elif values["callable_umis"] < limits["min_callable_umis"]:
            reason = "low_umi_support"
        elif values["cell_support_" + alt] < limits["min_alt_cells"]:
            reason = "low_cell_support"
        else:
            reason = "replaced"
        corrected = alt if reason == "replaced" else ref
        direction = {"C": "C>T", "G": "G>A"}.get(corrected, "") if effective else ""
        yield dict(sample=sample, target=cfg["reference"]["target"], pos=pos, raw_ref=ref, sample_ref=corrected,
                   in_design=int(included), effective=int(effective), lineage_direction=direction,
                   remaining_reads=total, depth=depth, coverage=ratio(depth, total), missing=total - depth,
                   ins_anchor_reads=projector.insertions[pos], deleted_reads=projector.deletions[pos],
                   voting_umis=n_votes, read_alt=alt, umi_alt=vote_alt, discordant=int(alt != vote_alt),
                   reason=reason, **values)


def write_sites(cfg, sample, reference, counts, projector):
    target = cfg["reference"]["target"]
    dest = sample_dir(cfg, sample)
    sites = list(site_rows(cfg, sample, reference, counts, projector))
    corrected = "".join(s["sample_ref"] for s in sites)
    effective = int("".join(str(s["effective"]) for s in sites), 2)
    changed = [s for s in sites if s["reason"] == "replaced"]
    lineage = [s for s in sites if s["lineage_direction"]]
    for name, sequence in (("raw", reference), ("sample", corrected)):
        (dest / f"{name}_reference.fasta").write_text(f">{target}\n{sequence}\n")
    write_rows(dest / "site_statistics.tsv.gz", sites[0].keys(), sites)
    write_rows(dest / "background_mutations.tsv", sites[0].keys(), changed)
    labels = ["sample", "target", "pos", "raw_ref", "sample_ref", "lineage_direction", "coverage",
              "depth", "callable_umis", "callable_cells", "reason", "discordant"]
    write_rows(dest / "lineage_sites.tsv", labels, ({k: s[k] for k in labels} for s in lineage))
    start, regions = None, 0
    with (dest / "effective_regions.bed").open("w") as bed:
        for i, site in enumerate([*sites, {"effective": 0}]):
            if site["effective"] and start is None:
                start = i
            if not site["effective"] and start is not None:
                bed.write(f"{target}\t{start}\t{i}\n")
                start = None
                regions += 1
    n_effective = effective.bit_count()
    status = "ok"
    if not counts.retained:
        status = "no_matched_reads"
    elif not n_effective:
        status = "no_effective_sites"
    elif all(s["callable_umis"] < cfg["reference_estimation"]["min_callable_umis"]
             for s in sites if s["effective"]):
        status = "insufficient_umis"
    stats = dict(reference_status=status, design_bases=sum(s["in_design"] for s in sites),
                 effective_regions=regions, effective_bases=n_effective, substitutions=len(changed),
                 lineage_sites=len(lineage), lineage_C=sum(s["sample_ref"] == "C" for s in lineage),
                 lineage_G=sum(s["sample_ref"] == "G" for s in lineage),
                 low_support_candidates=sum(s["reason"] in ("low_umi_support", "low_cell_support") for s in sites),
                 discordant_sites=sum(s["discordant"] for s in sites if s["effective"]),
                 discordant_replacements=sum(s["discordant"] for s in changed))
    return effective, stats


def summarize_groups(cfg, sample, cells, provisional):
    """Size groups before any coverage selection. Group keys include the whitelist cell."""
    dest = sample_dir(cfg, sample)
    target = cfg["reference"]["target"]
    sizes, exact = Counter(), Counter()
    for r in rows(provisional):
        key = r["cell_key"], r["umi"]
        sizes[key] += 1
        if r["cell_match_grade"] == "1":
            exact[key] += 1
    cutoff, budget = trim_cutoff(sizes.values(), cfg["reference_estimation"]["trim_top_fraction"])
    # Per-cell summaries include unmatched whitelist cells.
    cells = {c["cell_key"]: dict(c, target=target, n_reads=0, n_umis=0, exact_reads=0, rescued_reads=0,
                                 max_umi_size=0, remaining_reads=0, remaining_umis=0) for c in cells}
    fields = ["sample", "target", "cell_key", "umi", "n_reads", "exact_reads", "rescued_reads", "used_for_reference"]
    with table(dest / "umi_stats.tsv.gz", fields) as wr:
        for key, n in sorted(sizes.items()):
            cell_key, umi = key
            use = int(n < cutoff)
            wr.writerow(dict(sample=sample, target=target, cell_key=cell_key, umi=umi, n_reads=n,
                             exact_reads=exact[key], rescued_reads=n-exact[key], used_for_reference=use))
            cell = cells[cell_key]
            cell["n_reads"] += n
            cell["n_umis"] += 1
            cell["exact_reads"] += exact[key]
            cell["rescued_reads"] += n - exact[key]
            cell["max_umi_size"] = max(cell["max_umi_size"], n)
            cell["remaining_reads"] += use * n
            cell["remaining_umis"] += use
    for cell in cells.values():
        cell["max_umi_fraction"] = ratio(cell["max_umi_size"], cell["n_reads"])
    write_rows(dest / "cell_stats.tsv.gz", next(iter(cells.values())).keys(), cells.values())
    matched = sizes.total()
    largest = max(sizes.values(), default=0)
    stats = dict(sample=sample, target=target, whitelist=len(cells), matched_reads=matched,
                 exact_reads=exact.total(), rescued_reads=matched-exact.total(),
                 matched_cells=sum(c["n_reads"] > 0 for c in cells.values()),
                 umis=len(sizes), largest_umi=largest, largest_share=ratio(largest, matched),
                 trim_budget=budget, excluded_umis=sum(n >= cutoff for n in sizes.values()),
                 excluded_reads=sum(n for n in sizes.values() if n >= cutoff),
                 remaining_umis=sum(n < cutoff for n in sizes.values()),
                 remaining_reads=sum(n for n in sizes.values() if n < cutoff))
    return sizes, cutoff, stats


def observations(cfg, sample, reference, sizes, cutoff, provisional, packed):
    """Spool one bit per reference base/read until the effective intervals are known."""
    dest = sample_dir(cfg, sample)
    counts = Counts()
    projector = Projector(reference, cfg["filters"]["min_base_quality"])
    nbytes = (len(reference) + 7) // 8
    n = 0
    windows = Counter()
    with pysam.AlignmentFile(dest / "matched.bam", "rb", require_index=True) as bam, packed.open("wb") as out:
        for row, aln in zip_longest(rows(provisional), bam):
            if row is None or aln is None or row["read_key"] != aln.get_tag("zk") or row["read_id"] != aln.query_name:
                raise ValueError("BAM and metadata have different read keys")
            if (aln.get_tag("zs") != sample or row["sample"] != sample or row["umi"] != aln.get_tag("UR") or
                    row["cell_barcode"] != aln.get_tag("CB") or int(row["cell_match_grade"]) != aln.get_tag("zg") or
                    row["cell_key"] != sample + "_" + row["cell_barcode"] or row["cigar"] != aln.cigarstring or
                    int(row["read_length"]) != len(aln.query_qualities) or int(row["ref_start"]) != aln.reference_start or
                    int(row["ref_end"]) != aln.reference_end or row["target"] != aln.reference_name):
                raise ValueError(f"BAM and metadata differ for {row['read_key']}")
            key = row["cell_key"], row["umi"]
            size = sizes[key]
            for field in ("tag_min_q", "cell_min_q", "umi_min_q", "primer_status", "tail_prefix_exact",
                          "cell_match_type", "tail_mapq"):
                windows[field, row[field] or "NA"] += 1
            observed, masks = projector.project(aln, size < cutoff)
            out.write(observed.to_bytes(nbytes, "little"))
            if size < cutoff:
                counts.observe(key, size, observed, masks)
            n += 1
            if n % 100000 == 0:
                check_space(cfg)
        if n != bam.mapped or n != sizes.total() or bam.unmapped:
            raise ValueError(f"Matched BAM, index and UMI counts differ for {sample}")
    write_rows(dest / "identity_qc.tsv", ["metric", "value", "reads"],
               (dict(metric=m, value=v, reads=k) for (m, v), k in sorted(windows.items())))
    audit = dict(tail_prefix_exact_reads=windows["tail_prefix_exact", "1"],
                 unique_primer_reads=windows["primer_status", "unique"])
    for label in ("tag", "umi", "cell"):
        metric = label + "_min_q"
        audit[label + "_assessed"] = n - windows[metric, "NA"]
        audit[label + "_q20"] = sum(k for (m, v), k in windows.items() if m == metric and v != "NA" and int(v) >= 20)
    return counts, projector, audit


def estimate_sample(job):
    cfg, sample, reference, cells = job
    check_space(cfg)
    dest, work = sample_dir(cfg, sample), Path(cfg["work_dir"])
    provisional = work / (sample + ".mapping.tsv.gz")
    packed = work / (sample + ".coverage.bin")
    sizes, cutoff, stats = summarize_groups(cfg, sample, cells, provisional)
    counts, projector, audit = observations(cfg, sample, reference, sizes, cutoff, provisional, packed)
    if counts.retained != stats["remaining_reads"]:
        raise ValueError(f"Reference pool differs from UMI totals for {sample}")
    effective, site_stats = write_sites(cfg, sample, reference, counts, projector)
    nbytes = (len(reference) + 7) // 8
    with table(dest / "read_metadata.tsv.gz", META_FIELDS) as wr, packed.open("rb") as source:
        for r in rows(provisional):
            n = sizes[r["cell_key"], r["umi"]]
            data = source.read(nbytes)
            if len(data) != nbytes:
                raise ValueError("Truncated read coverage")
            mask = int.from_bytes(data, "little")
            wr.writerow(dict(r, umi_size=n, used_for_reference=int(n < cutoff),
                             callable_bases=mask.bit_count(), effective_covered_bases=(mask & effective).bit_count()))
        if source.read(1):
            raise ValueError("Extra coverage records")
    packed.unlink()
    stats.update(site_stats, **audit)
    write_json(dest / "summary.json", stats)
    return stats


PRODUCTS = ("read_metadata.tsv.gz", "umi_stats.tsv.gz", "cell_stats.tsv.gz", "raw_reference.fasta",
            "sample_reference.fasta", "site_statistics.tsv.gz", "background_mutations.tsv",
            "effective_regions.bed", "lineage_sites.tsv", "identity_qc.tsv", "summary.json")


def estimate(cfg):
    reference, whitelist, _ = inspect_inputs(cfg)
    by_sample = defaultdict(list)
    for row in whitelist.values():
        by_sample[row["sample"]].append(row)
    jobs = [(cfg, s, reference, by_sample[s]) for s in sorted(by_sample)]
    workers = min(len(jobs), cfg["execution"]["evidence_workers"])
    if workers == 1:
        summaries = list(map(estimate_sample, jobs))
    else:
        with ProcessPoolExecutor(workers, mp_context=multiprocessing.get_context("spawn")) as pool:
            summaries = list(pool.map(estimate_sample, jobs))
    path = Path(cfg["output_dir"]) / "qc/samples.tsv"
    write_rows(path, summaries[0].keys(), summaries)
    return [path] + [sample_dir(cfg, s) / f for s in by_sample for f in PRODUCTS]
