"""One independently restartable sample × target, with a single shared BAM pass."""
from contextlib import ExitStack
from itertools import groupby
from pathlib import Path
import shutil

from ballots import minimum, positions
from clusters import partition_cell, pattern_stats, split_family
from comparisons import Comparisons
from consensus import Call, LEVELS, FAILURES, SITE_COLUMNS
from evidence import evidence
from inputs import reference, validate_sites, whitelist, methods
from previous import CELL_EXTRA, UMI_EXTRA, EventTables
from qc import QC, cell_layers
from storage import check, frac, NA, output, save, table

CELL_FIELDS = (("sample target cell_key cell_barcode cell_id method status confidence matched_reads matched_umis "
                "n_reads exact_reads rescued_reads n_umis max_umi_size max_umi_fraction single_read_umis "
                "effective_bases lineage_sites callable_bases coverage multi_bases multi_coverage strong_bases "
                "strong_coverage lineage_callable lineage_coverage n_snvs n_lineage weak_snvs rescue_only_sites "
                "umi_conflict_sites ").split() + list(LEVELS) + list(FAILURES) +
               ("split_umis tied_umis n_umi_clusters n_cell_clusters n_markers max_sets top_units top_reads "
                "top_umis top_read_fraction top_unit_fraction all_marker_N no_full_witness qc_gate").split())
UMI_FIELDS = "cell_key umi reads exact_reads rescued_reads callable_bases sequence".split()
CLUSTER_FIELDS = ("cell_key umi cluster reads exact_reads n_tied_sets marker_positions pattern "
                  "callable_bases sequence").split()
GROUP_FIELDS = ("cell_key rank n_tied_sets marker_positions pattern size reads original_umis "
                "all_marker_N full_witnesses umi_cluster_members").split()
CANDIDATE_FIELDS = ["cell_key", "candidate", "selected", *GROUP_FIELDS[3:]]


def initial(cell, method, ref, n, exact, umis, largest, singletons):
    return dict(sample=cell["sample"], target=cell["target"], cell_key=cell["cell_key"],
                cell_barcode=cell["cell_barcode"], cell_id=cell["cell_id"], method=method,
                matched_reads=int(cell["n_reads"]), matched_umis=int(cell["n_umis"]),
                n_reads=n, exact_reads=exact, rescued_reads=n-exact, n_umis=umis,
                max_umi_size=largest, max_umi_fraction=frac(largest, n), single_read_umis=singletons,
                effective_bases=ref.size, lineage_sites=len(ref.lineage), confidence="Fail",
                status="no_matched_reads" if not int(cell["n_reads"]) else "no_eligible_reads")


def passes_qc(selected, total_reads, total_units, params):
    n = sum(u.reads.n for u in selected)
    return int(n >= params["qc_min_cluster_reads"] and
               n >= minimum(total_reads, params["qc_min_read_fraction"]) and
               len(selected) >= minimum(total_units, params["qc_min_cluster_fraction"]))


def group_details(units, markers, ref):
    pattern, empty, full = pattern_stats(units, markers, ref)
    members = ",".join(f"{u.umi}.{u.index}" for u in units)
    return [positions(markers), pattern, len(units), sum(u.reads.n for u in units),
            len({u.umi for u in units}), empty, full, members]


class Delivery:
    def __init__(self, stack, root, ref, raw_seq, method, cfg):
        self.method, self.ref, self.raw_seq = method, ref, raw_seq
        self.folder = root / method
        self.folder.mkdir(exist_ok=True)
        self.params = cfg["thresholds"]
        self.qc = QC(ref, method, len(methods(cfg)) > 1)
        previous = method == "previous"
        self.rules = cfg["previous"]
        self.cell_fields = CELL_FIELDS + (CELL_EXTRA if previous else [])

        def sheet(name, cols):
            return stack.enter_context(table(self.folder / (name + ".tsv.gz"), cols))

        self.cell = sheet("cell_stats", self.cell_fields)
        self.evidence = sheet("cell_site_evidence", ["cell_key", *SITE_COLUMNS])
        self.variants = sheet("cell_variants", ["cell_key", "confidence", "raw_ref", "directional", *SITE_COLUMNS])
        self.lineage = sheet("cell_lineage", ["cell_key", "confidence", "code"])
        self.umi = sheet("umi_consensus", UMI_FIELDS + (UMI_EXTRA if previous else []))
        if previous:
            self.events = EventTables(stack, self.folder, sheet)
        if method == "cluster_based":
            self.clusters = sheet("umi_clusters", CLUSTER_FIELDS)
            self.members = sheet("read_clusters", ["cell_key", "umi", "cluster", "read_key", "grade"])
            self.groups = sheet("cell_clusters", GROUP_FIELDS)
            self.candidates = sheet("top_candidates", CANDIDATE_FIELDS)
        self.fasta = {tier: stack.enter_context(output(self.folder / ("cell_consensus" + tier + ".fasta.gz")))
                      for tier in ("", ".multi_umi", ".strong")}

    def select(self, stats, clusters, sizes, tied_umis):
        key, ref = stats["cell_key"], self.ref
        result = partition_cell(clusters, self.params["marker_fraction"])
        markers = result.markers
        for j, (group, rnd) in enumerate(zip(result.groups, result.rounds), 1):
            self.groups([key, j, len(rnd.ties), *group_details(group, markers, ref)])
        for j, group in enumerate(result.candidates, 1):
            self.candidates([key, j, int(result.unique), *group_details(group, markers, ref)])
        stats.update(split_umis=sum(n > 1 for n in sizes), tied_umis=tied_umis, n_umi_clusters=len(clusters),
                     n_cell_clusters=len(result.groups), n_markers=markers.bit_count(),
                     max_sets=len(result.candidates), top_units=result.rounds[0].score)
        if not result.unique:
            stats["status"] = "tied_largest"
            return []
        selected = result.chosen
        _, empty, full = pattern_stats(selected, markers, ref)
        reads = sum(u.reads.n for u in selected)
        stats.update(top_reads=reads, top_umis=len({u.umi for u in selected}),
                     top_read_fraction=frac(reads, stats["n_reads"]), top_unit_fraction=frac(len(selected), len(clusters)),
                     all_marker_N=empty, no_full_witness=int(bool(markers) and not full),
                     qc_gate=passes_qc(selected, stats["n_reads"], len(clusters), self.params))
        return selected

    def call(self, stats, selected):
        if not selected:
            return None
        key, ref = stats["cell_key"], self.ref
        if self.method == "previous":
            call = self.events.call(stats, selected, ref, self.params, self.rules, self.umi)
        else:
            call = Call(selected, ref, self.params)
        rescue_only = call.valid & call.support_reads.seen & ~call.exact_support.seen
        stats.update(status=call.status, confidence=call.grade, callable_bases=call.valid.bit_count(),
                     coverage=frac(call.valid.bit_count(), ref.size), multi_bases=call.multi.bit_count(),
                     multi_coverage=frac(call.multi.bit_count(), ref.size), strong_bases=call.strong.bit_count(),
                     strong_coverage=frac(call.strong.bit_count(), ref.size), rescue_only_sites=rescue_only.bit_count(),
                     umi_conflict_sites=call.conflicts.seen.bit_count(), **call.counts)
        for row in call.evidence():
            self.evidence((key, *row))
            pos, base, alt = row[:3]
            if call.status == "pass" and alt != "N" and base != alt:
                directed = (call.lineage >> (pos - 1)) & 1
                self.variants((key, call.grade, self.raw_seq[pos-1], directed, *row))
        if call.status == "pass":
            self.fasta[""].write(f">{key}\n{call.sequence}\n")
            for tier, mask in ((".multi_umi", call.multi), (".strong", call.strong)):
                if mask.bit_count() >= minimum(ref.size, self.params["coverage"]):
                    self.fasta[tier].write(f">{key}\n{ref.sequence(call.bases, mask)}\n")
            code = ref.code(call.sequence)
            self.lineage([key, call.grade, code])
            known = len(code) - code.count("N")
            check(code.count("1") == call.lineage.bit_count(), "Lineage code mismatch", key)
            stats.update(lineage_callable=known, lineage_coverage=frac(known, len(code)),
                         n_snvs=call.snvs.bit_count(), n_lineage=call.lineage.bit_count(),
                         weak_snvs=(call.snvs & ~call.multi).bit_count())
        return call

    def record(self, stats):
        self.cell([stats.get(k, NA) for k in self.cell_fields])


def process(cell, members, ref, writers, params):
    key = cell["cell_key"]
    clustering = writers.get("cluster_based")
    majority = [w for m, w in writers.items() if m != "previous"]
    raw, sizes = [], []
    all_units = [] if clustering else None
    tied = 0
    for _, u, replay in members:
        raw.append(u)
        if majority:
            row = [key, u.umi, u.reads.n, u.n_exact, u.reads.n-u.n_exact,
                   sum(u.calls).bit_count(), ref.sequence(u.calls)]
            for writer in majority:
                writer.umi(row)
        if clustering:
            def assign(obs, rank):
                clustering.members([key, u.umi, rank, obs.key, obs.grade])

            units, markers, rounds = split_family(u, replay, ref, params["marker_fraction"], assign)
            all_units.extend(units)
            sizes.append(len(units))
            tied += any(len(r.ties) > 1 for r in rounds)
            for unit, rnd in zip(units, rounds):
                clustering.clusters([key, u.umi, unit.index, unit.reads.n, unit.n_exact, len(rnd.ties),
                                     positions(markers), pattern_stats([unit], markers, ref)[0],
                                     sum(unit.calls).bit_count(), ref.sequence(unit.calls)])
    n, largest = sum(u.reads.n for u in raw), max(u.reads.n for u in raw)
    exact, single = sum(u.n_exact for u in raw), sum(u.reads.n == 1 for u in raw)
    layers = cell_layers(raw, all_units)
    outputs = {}
    for method, writer in writers.items():
        stats = initial(cell, method, ref, n, exact, len(raw), largest, single)
        selected = writer.select(stats, all_units, sizes, tied) if method == "cluster_based" else raw
        outputs[method] = stats, writer.call(stats, selected)
        writer.record(stats)
    shared = all(stats["status"] == "pass" for stats, call in outputs.values())
    for method, (stats, call) in outputs.items():
        observed = dict(layers, umi=call.umi_votes) if method == "previous" else layers
        writers[method].qc.observe(stats, call, observed, shared, raw, sizes if method == "cluster_based" else [])
    return outputs


def run_pair(pair, cfg):
    directory = Path(cfg["output_dir"]) / pair.subdir
    directory.mkdir(parents=True, exist_ok=True)
    raw, ref, summary = reference(pair)
    validate_sites(pair, raw, ref)
    cells = whitelist(pair, summary)
    for filename in ("raw_reference.fasta", "sample_reference.fasta", "effective_regions.bed", "lineage_sites.tsv"):
        shutil.copyfile(pair.source / filename, directory / filename)
    no_reads = 0
    processed = set()
    with ExitStack() as stack:
        writers = {m: Delivery(stack, directory, ref, raw, m, cfg) for m in methods(cfg)}
        comparisons = Comparisons(stack, directory, writers)
        with evidence(pair, raw, ref, cells, cfg) as (data, audit):
            for key, records in groupby(data, key=lambda entry: entry[0]):
                outputs = process(cells[key], records, ref, writers, cfg["thresholds"])
                processed.add(key)
                comparisons.observe(key, outputs, ref)
        for key, cell in cells.items():
            if key in processed:
                continue
            matched = int(cell["n_reads"]) > 0
            check(not matched or cfg["match_grade"] == "G1" and not int(cell["exact_reads"]),
                  "Missing input reads", key)
            no_reads += not matched
            outputs = {}
            for m, writer in writers.items():
                stats = initial(cell, m, ref, 0, 0, 0, 0, 0)
                writer.record(stats)
                if matched:
                    writer.qc.observe(stats, None, {}, False, [], [])
                outputs[m] = stats, None
            if matched:
                comparisons.observe(key, outputs, ref)
    comparisons.finish(no_reads, summary["whitelist"])
    for method, writer in writers.items():
        writer.qc.unmatched(no_reads)
        qc = writer.qc.write(writer.folder)
        counts = qc["counts"]
        check((counts["cells"], counts["n_reads"], counts["n_umis"], counts["matched"]) ==
              (summary["whitelist"], audit["included_reads"], audit["included_umis"], summary["matched_cells"]),
              "Consensus counts disagree with input", pair.source, method)
        save(writer.folder / "summary.json", dict(sample=pair.sample, target=pair.target, library=pair.library,
             method=method, min_base_quality=pair.min_q, upstream=summary, consumption=audit, **qc))
    return pair.sample, pair.target
