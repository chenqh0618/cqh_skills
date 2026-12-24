"""Conserve whitelist identities across targets and aggregate sample-level QC."""
from collections import Counter, defaultdict
from contextlib import ExitStack
from itertools import groupby
from pathlib import Path
import re

import comparisons as paired
from inputs import methods
from qc import TIERS
from storage import NA, check, frac, rows, load, save_table, table

OVERALL = ("sample target library method reference_status effective_bases lineage_sites whitelist matched included "
           "n_reads n_umis passed pass_whitelist pass_included A B C D Fail no_matched_reads no_eligible_reads "
           "no_supported_bases no_effective_sites tied_largest S3 S2 S1R S1C weak_snvs snvs snvs_cells "
           "lineage lineage_cells rescue_only_sites umi_conflict_sites").split()
EVENT_SUMMARY = ("no_coverage ambiguous low_coverage S1 REF deleted conflict "
                 "n_accepted_variants n_conflicting_variants n_insertions n_deletions").split()
CROSS = ("sample method targets whitelist_union whitelist_intersection matched_any any all "
         "fraction_any fraction_all").split()
ANNOTATIONS = ("sample target method level label whitelist_annotated matched passed fraction "
               "A B C D Fail snvs lineage").split()


def annotations(path, samples):
    chosen = defaultdict(dict)
    audit = Counter()
    if path:
        for row in rows(path):
            sample = row["sample"]
            if sample not in samples:
                audit["other_sample_rows"] += 1
                continue
            key = row.get("cell_key")
            barcode = row.get("cell_barcode") or row.get("barcode")
            if barcode:
                barcode = re.sub(r"-\d+$", "", barcode).upper()
                expected = sample + "_" + barcode
                check(not key or key == expected, "Conflicting annotation keys:", sample, barcode)
                key = expected
            labels = {col: row[col] for col in ("cellclass", "celltype") if row.get(col)}
            check(key and key not in chosen[sample] and labels, "Missing/duplicate annotation:", sample, key)
            chosen[sample][key] = labels
            audit["selected_rows"] += 1
        check(audit["selected_rows"], "No annotations for requested samples")
    return chosen, audit


def overview(summary):
    s = summary
    upstream, counts = s["upstream"], Counter(s["counts"])
    values = {**upstream, **counts, **s["status"], **s}
    values.update({t: s["profile"][t].get("cells", 0) for t in TIERS})
    values["pass_whitelist"] = frac(counts["passed"], upstream["whitelist"])
    values["pass_included"] = frac(counts["passed"], counts["included"])
    result = {k: values.get(k, 0) for k in OVERALL}
    result.update({k: values.get(k, 0) if s["method"] == "previous" else NA for k in EVENT_SUMMARY})
    return result


def upstream(cfg, folder):
    payload = []
    for filename in ("flow", "raw_qc", "recovery"):
        combined = []
        for root in map(Path, cfg["runs"]):
            source = load(root / "run_manifest.json")["config"]
            records = list(rows(root / "qc" / (filename + ".tsv")))
            check(records, "Empty upstream quality table:", filename, root)
            data = [dict({"library": source["library"], "target": source["reference"]["target"]}, **r)
                    for r in records]
            combined.extend(data)
            if filename == "flow":
                payload.extend(data)
        save_table(folder / ("upstream_" + filename + ".tsv"), list(combined[0]), combined)
    return payload


def summarize_sample(sample, targets, method, out, annotation, write_annotation, write_pattern):
    directory = out / "samples" / sample
    ids, assigned = {}, {}
    for target in targets:
        statuses = {}
        annotated = defaultdict(Counter)
        for r in rows(directory / target / method / "cell_stats.tsv.gz"):
            key = r["cell_key"]
            ident = (r["cell_id"], r["cell_barcode"])
            check((r["sample"], r["target"], r["method"]) == (sample, target, method)
                  and key not in statuses and ids.setdefault(key, ident) == ident,
                  "Conflicting cell identity across targets:", sample, key)
            matched, grade = int(r["matched_reads"]) > 0, r["confidence"]
            check(grade in TIERS and (grade != "Fail") == (r["status"] == "pass"), "Bad grade:", key)
            statuses[key] = (matched, grade)
            if key in annotation:
                for level, label in [("annotated", "all"), *annotation[key].items()]:
                    a = annotated[level, label]
                    a["total"] += 1
                    a["matched"] += matched
                    a[grade] += 1
                    if grade != "Fail":
                        a["passed"] += 1
                        a["snvs"] += int(r["n_snvs"])
                        a["lineage"] += int(r["n_lineage"])
        for (level, label), a in sorted(annotated.items()):
            write_annotation([sample, target, method, level, label, a["total"], a["matched"], a["passed"],
                              frac(a["passed"], a["total"]), *(a[t] for t in TIERS), a["snvs"], a["lineage"]])
        assigned[target] = statuses
    unlinked = set(annotation) - ids.keys()
    check(not unlinked, "Annotation key outside sample whitelist union:", sample, len(unlinked),
          sorted(unlinked)[:3])
    fields = ["sample", "cell_key", "cell_id", "cell_barcode", *targets, "pass_any", "pass_all"]
    counts, patterns = Counter(), Counter()
    with table(directory / f"cell_recovery.{method}.tsv.gz", fields) as emit:
        for key in sorted(ids):
            values = [assigned[t].get(key, (False, NA)) for t in targets]
            grades = [v[1] for v in values]
            common = NA not in grades
            positive = [g not in ("Fail", NA) for g in grades]
            counts["common"] += common
            counts["matched"] += any(v[0] for v in values)
            counts["any"] += any(positive)
            counts["all"] += all(positive)
            pattern = "".join("-" if g == NA else "0" if g == "Fail" else "1" for g in grades)
            patterns[pattern] += 1
            emit([sample, key, *ids[key], *grades, int(any(positive)), int(all(positive)) if common else NA])
    for pattern, n in sorted(patterns.items()):
        write_pattern([sample, method, ",".join(targets), pattern, n])
    return dict(zip(CROSS, [sample, method, ",".join(targets), len(ids), counts["common"], counts["matched"],
                           counts["any"], counts["all"], frac(counts["any"], len(ids)),
                           frac(counts["all"], counts["common"])], strict=True))


def aggregate(pairs, cfg):
    out = Path(cfg["output_dir"])
    qc = out / "qc"
    qc.mkdir(exist_ok=True)
    flow = upstream(cfg, qc)
    chosen, audit = annotations(cfg["annotations"], {p.sample for p in pairs})
    summaries, cross, comparisons = [], [], []
    selected = methods(cfg)
    multi = len(selected) > 2
    with ExitStack() as stack:
        anno = stack.enter_context(table(qc / "annotations.tsv", ANNOTATIONS)) if cfg["annotations"] else None
        if len(selected) > 1:
            disagreement = stack.enter_context(table(qc / "discordant_sites.tsv.gz",
                                                      ["sample", "target", *paired.fields(paired.SITE, multi)]))
        pattern = stack.enter_context(table(qc / "target_patterns.tsv",
                                             ["sample", "method", "targets", "pattern", "cells"]))
        for sample, items in groupby(sorted(pairs, key=lambda p: (p.sample, p.target)), lambda p: p.sample):
            batch = list(items)
            for method in selected:
                cross.append(summarize_sample(sample, [p.target for p in batch], method, out,
                                              chosen[sample], anno, pattern))
            for pair in batch:
                grouped = {}
                for method in selected:
                    s = load(out / pair.subdir / method / "summary.json")
                    grouped[method] = overview(s)
                    summaries.append(s)
                if len(selected) > 1:
                    check(len({tuple(row[k] for k in ("whitelist", "matched", "included", "n_reads", "n_umis"))
                               for row in grouped.values()}) == 1, "Methods used different input totals", pair.subdir)
                    comparisons.extend(paired.verify(out / pair.subdir, grouped, sample, pair.target, disagreement))
    overall = OVERALL + (EVENT_SUMMARY if "previous" in selected else [])
    save_table(qc / "sample_target_summary.tsv", overall, map(overview, summaries))
    save_table(qc / "sample_recovery.tsv", CROSS, cross)
    if comparisons:
        columns = ["sample", "target", *paired.fields(paired.SUMMARY, multi)]
        save_table(qc / "method_comparison.tsv", columns,
                   ([r.get(k, 0) for k in columns] for r in comparisons))
        labels = [*paired.PAIR, "grade_a", "grade_b"] if multi else list(paired.ORIGINAL_PAIR)
        save_table(qc / "grade_transitions.tsv", ["sample", "target", *labels, "cells"],
                   ([r["sample"], r["target"], *([r["method_a"], r["method_b"]] if multi else []),
                     a, b, r.get(a + "_to_" + b, 0)] for r in comparisons for a in TIERS for b in TIERS))
    save_table(qc / "confidence.tsv", ["sample", "target", "method", "confidence", "cells", "fraction_whitelist"],
               ([r["sample"], r["target"], r["method"], t, x, frac(x, r["upstream"]["whitelist"])]
                for r in summaries for t, d in r["profile"].items() for x in [d.get("cells", 0)]))
    return dict(records=summaries, cross=cross, comparisons=comparisons, flow=flow, annotation_audit=audit)
