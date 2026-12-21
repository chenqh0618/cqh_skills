"""Optional interpretation of reproducible ALT *presence*, separate from genotype.

The same UMI can contain both bases. Count a repeated positive once per UMI,
never promote that positive to a DNA consensus or to a negative at another locus.
"""
from base64 import b64decode
from collections import Counter, defaultdict
from contextlib import ExitStack
from dataclasses import dataclass, field
import csv
import gzip
from itertools import groupby
import json
import os
import zlib

from analysis_interval import compact
from haplotype import coverage_mask
from lineage import positions, states
from molecular import DNA, Depth, bits, minimum as threshold, passes, secondary_minimum, span

PRODUCTS = ("recurrent_umis.tsv.gz", "recurrent_sites.tsv.gz", "recurrent_patterns.tsv.gz",
            "recurrent_cells.tsv.gz", "recurrent_loci.tsv.gz", "recurrent_joint_support.tsv.gz")
Q30 = bytes(49 if 31 <= q <= 94 else 48 for q in range(256))


@dataclass(slots=True)
class Family:
    umi: str
    depth: int = 0
    refs: Depth = field(default_factory=Depth)
    patterns: Counter = field(default_factory=Counter)
    witnesses: dict = field(default_factory=dict)
    neighbor_of: str = ""

    def add(self, key, alt, ref):
        self.depth += 1
        self.refs.add(ref)
        if alt:
            self.patterns[alt] += 1
            self.witnesses.setdefault(alt, key)

    def support(self):
        n = Counter()
        for mask, count in self.patterns.items():
            for i in bits(mask):
                n[i] += count
        return n


def neighbors(word):
    for b in DNA:
        for j, letter in enumerate(word):
            if letter != b:
                yield word[:j] + b + word[j+1:]
        if len(word) > 1:
            yield word[1:] + b
            yield b + word[:-1]


def separate(groups):
    """Deterministic sensitivity subset, without editing identities or chaining."""
    available = {g.umi: g for g in groups}
    if len(available) != len(groups):
        raise ValueError("Non-contiguous UMI in read evidence")
    for g in sorted(groups, key=lambda g: (-g.depth, g.umi)):
        if available.pop(g.umi, None) is None:
            continue
        for n in neighbors(g.umi):
            other = available.pop(n, None)
            if other:
                other.neighbor_of = g.umi


def measured_bases(row, eligible, length):
    """Return disjoint ALT and REF masks, preserving missing and off-axis bases."""
    key, _, _, _, events, grade, _, alts, masked, encoded, tag = row
    if grade != "1" or tag not in ("11", "0"):
        return None
    q = zlib.decompress(b64decode(encoded, validate=True))
    if len(q) != length:
        raise ValueError(f"Invalid recurrence quality: {key}")
    ok = int(q[::-1].translate(Q30), 2) & eligible
    if '"INS"' in events or '"DEL"' in events:
        for pos, a, b, kind in json.loads(events):
            if kind in ("INS", "DEL"):
                ok &= ~span(max(0, pos - 11), pos - 1 + len(a) + 10)
    if masked != "[]":
        ok &= ~coverage_mask(masked)
    alt = sum(1 << (i-1) for i in json.loads(alts)) & ok if alts != "[]" else 0
    return alt, ok & ~alt


def decode_families(cell, stream, eligible, length):
    """Consume validated ordered read evidence. Missing tags confer no trust."""
    families = []
    for umi, members in groupby(stream, key=lambda r: r[2]):
        g = Family(umi)
        for row in members:
            if row[1] != cell:
                raise ValueError("Mismatched recurrence cell")
            bases = measured_bases(row, eligible, length)
            if bases is not None:
                g.add(row[0], *bases)
        if g.depth >= 2:
            families.append(g)
    separate(families)
    return families


def phase(groups, panel, p):
    """Only observed co-positive patterns, never complements inferred from absence."""
    patterns = defaultdict(list)
    if panel:
        for g in groups:
            if g.neighbor_of:
                continue
            counts, witness = Counter(), {}
            for mask, count in g.patterns.items():
                positive = mask & panel
                if positive:
                    counts[positive] += count
                    witness.setdefault(positive, g.witnesses[mask])
            for positive, n in counts.items():
                if n >= secondary_minimum(g.depth, p):
                    patterns[positive].append((g.umi, witness[positive], n, g.depth))
    return patterns


def assess(groups, core_zero, p):
    """The denominator for a within-UMI fraction includes all trusted reads."""
    raw, selected, dominant = Counter(), Counter(), Counter()
    ref = Depth()
    per_umi = []
    for g in groups:
        minimum = secondary_minimum(g.depth, p)
        hits = {i:n for i,n in g.support().items() if n >= minimum}
        per_umi.append((g, hits))
        raw.update(hits.keys())
        if not g.neighbor_of:
            selected.update(hits.keys())
            dominant.update(i for i,n in hits.items() if passes(n, g.depth, p["min_base_frac"]))
            ref.add(g.refs.at_least(max(minimum, threshold(g.depth, p["min_base_frac"]))))
    minimum = p["min_cell_umis"]
    panel = sum(1 << i for i,n in selected.items() if n >= minimum)
    patterns = phase(groups, panel, p)
    joint = panel if panel and len(patterns.get(panel, [])) >= minimum else 0
    veto = sum(1 << i for i,n in selected.items() if n >= 2)
    # This zero is a measured background with no qualifying repeated positive.
    # It is not an assertion of genomic absence or a phase-linked REF observation.
    negative = core_zero & ref.at_least(minimum) & ~sum(1 << i for i in raw)
    return raw, selected, dominant, per_umi, panel, patterns, joint, veto, negative


def _rows(source, name):
    with gzip.open(source / name, "rt") as f:
        yield from csv.DictReader(f, delimiter="\t")


def _reads(source):
    with gzip.open(source / "read_evidence.tsv.gz", "rt") as f:
        header = next(f).split()
        if header != ("read_key cell_key umi coverage_0based variants cell_match_grade umi_cluster "
                      "lineage_alt_positions masked_0based quality_zlib_b64 tag_length").split():
            raise ValueError("Missing aligned quality or sample tag information")
        for line in f:
            yield line.rstrip("\n").split("\t")


def joint_counts(members, panel, length):
    """All-panel REF needs a single read, just like all-panel ALT."""
    depth = alt = ref = other = 0
    alt_key = ref_key = ""
    for row in members:
        bases = measured_bases(row, panel, length)
        if bases is None:
            continue
        depth += 1
        a, r = bases
        if a == panel:
            alt += 1
            alt_key = alt_key or row[0]
        elif r == panel:
            ref += 1
            ref_key = ref_key or row[0]
        elif a | r == panel:
            other += 1
    return depth, alt, ref, other, depth - alt - ref - other, alt_key, ref_key


def audit_joint(source, out, p, expected, lengths):
    """Stream a second time only if positive panels exist. Do not buffer deep cells."""
    metrics = Counter(recurrent_joint_umis=0, recurrent_repeated_ref_umis=0,
                      recurrent_repeated_ref_cells=0)
    with gzip.open(out / (PRODUCTS[5] + ".partial"), "wt", compresslevel=1, newline="") as f:
        write = csv.writer(f, delimiter="\t", lineterminator="\n").writerow
        write(("sample target cell_key umi positions trusted_reads minimum_reads joint_alt_reads "
               "joint_ref_reads other_complete_reads incomplete_reads repeated_ref alt_dominant "
               "alt_read_key ref_read_key").split())
        if not expected:
            return metrics
        panels = (r for r in _rows(out, PRODUCTS[2] + ".partial")
                  if r["full_panel"] == "1" and int(r["support"]) >= p["min_cell_umis"])
        reads = iter(groupby(_reads(source), key=lambda r: r[1]))
        cells = 0
        for r in panels:
            cell = r["cell_key"]
            for owner, group in reads:
                if owner >= cell:
                    break
            else:
                raise ValueError(f"No evidence for recurrent panel: {cell}")
            if owner != cell:
                raise ValueError(f"Unordered recurrent panel: {cell}")
            panel = sum(1 << (i - 1) for i in json.loads(r["panel_positions"]))
            witnesses = {u: (key, n, d) for u, key, n, d in json.loads(r["witnesses"])}
            if not panel or len(witnesses) != int(r["support"]):
                raise ValueError(f"Invalid recurrent witnesses: {cell}")
            length = lengths[r["sample"]]
            conflict = False
            for umi, members in groupby(group, key=lambda row: row[2]):
                if umi not in witnesses:
                    continue
                key, n, d = witnesses.pop(umi)
                depth, alt, ref, other, missing, akey, rkey = joint_counts(members, panel, length)
                minimum = secondary_minimum(depth, p)
                if (akey, alt, depth) != (key, n, d) or alt < minimum:
                    raise ValueError(f"Joint read support changed: {cell}/{umi}")
                both = ref >= minimum
                write([r["sample"], r["target"], cell, umi, r["panel_positions"], depth,
                       minimum, alt, ref, other, missing, int(both),
                       int(passes(alt, depth, p["min_base_frac"])), akey, rkey])
                metrics["recurrent_joint_umis"] += 1
                metrics["recurrent_repeated_ref_umis"] += both
                conflict |= both
            if witnesses:
                raise ValueError(f"Missing recurrent UMI: {cell}")
            metrics["recurrent_repeated_ref_cells"] += conflict
            cells += 1
        if cells != expected:
            raise ValueError("Missing or surplus positive panels")
    return metrics


def run_recurrence(source, out, params):
    """Process one cell at a time, with constant memory in repeated read depth."""
    minimum = params["min_cell_umis"]
    eligible = defaultdict(int)
    loci = {}
    totals = Counter()
    lengths = {}
    for r in _rows(source, "lineage_loci.tsv.gz"):
        s, i = r["sample"], int(r["pos"])-1
        if r["site_class"] == "eligible":
            eligible[s] |= 1 << i
        loci[s,i] = r
    depths = defaultdict(lambda: [Depth() for _ in range(4)])
    metrics = Counter()
    with ExitStack() as stack:
        def writer(name, fields):
            f = stack.enter_context(gzip.open(out/(name+".partial"), "wt", compresslevel=1, newline=""))
            w = csv.writer(f, delimiter="\t", lineterminator="\n")
            w.writerow(fields.split())
            return w.writerow
        umi_row = writer(PRODUCTS[0], "sample target cell_key umi trusted_reads neighbor_of alt_counts")
        site_row = writer(PRODUCTS[1],
            "sample target cell_key pos ref alt all_umis separated_umis dominant_umis "
            "core_state recurrent_state")
        pattern_row = writer(PRODUCTS[2],
            "sample target cell_key panel_positions positive_positions support full_panel witnesses")
        cell_row = writer(PRODUCTS[3],
            "sample target cell_key measured_families separated_families panel_positions "
            "joint_umis unphased withheld_ref_positions n_ref n_alt states")
        locus_row = writer(PRODUCTS[4],
            "sample target pos original_ref current_ref site_class n_matched n_ref n_alt n_missing "
            "panel_cells withheld_core_ref_cells segregating two_per_state")
        cells = groupby(_reads(source), key=lambda r: r[1])
        for r in _rows(source, "lineage_cells.tsv.gz"):
            sample, target, key = r["sample"], r["target"], r["cell_key"]
            owner, group = next(cells, (None,None))
            if owner != key:
                raise ValueError(f"Read and lineage cell order differ at {key}")
            length = len(r["states"])
            if lengths.setdefault(sample, length) != length:
                raise ValueError(f"Inconsistent reference length: {sample}")
            groups = decode_families(key, group, eligible[sample], length)
            core_zero = int(r["states"][::-1].translate(str.maketrans("01?", "100")), 2)
            result = assess(groups, core_zero, params)
            raw, selected, dominant, per_umi, panel, patterns, joint, veto, negative = result
            prefix = [sample, target, key]
            for g,hits in per_umi:
                umi_row([*prefix, g.umi, g.depth, g.neighbor_of,
                         compact([[i+1,hits[i]] for i in sorted(hits)])])
            for i in sorted(raw):
                base = loci[sample,i]["original_ref"]
                site_row([*prefix, i+1, base, "T" if base == "C" else "A",
                          raw[i], selected[i], dominant[i], r["states"][i],
                          "1" if joint & (1 << i) else "?"])
            for pos, witnesses in sorted(patterns.items()):
                pattern_row([*prefix, positions(panel), positions(pos), len(witnesses),
                             int(pos == panel), compact(witnesses)])
            withheld = core_zero & veto
            unphased = bool(panel and not joint)
            separate_n = sum(not g.neighbor_of for g in groups)
            cell_row([*prefix, len(groups), separate_n, positions(panel), len(patterns.get(panel, [])),
                      int(unphased), positions(withheld), negative.bit_count(), joint.bit_count(),
                      states(negative, joint, length)])
            for d, v in zip(depths[sample], (negative, joint, panel, withheld)):
                d.add(v)
            totals[sample] += 1
            metrics["repeated_umi_groups"] += len(groups)
            metrics["separated_umi_groups"] += separate_n
            metrics["recurrent_panel_cells"] += bool(panel)
            metrics["recurrent_unphased_cells"] += unphased
            metrics["recurrent_alt_cells"] += bool(joint)
            metrics["recurrent_alt_sites"] += joint.bit_count()
            metrics["recurrent_alt_outside_pass"] += bool(joint) and r["status"] != "pass"
            metrics["withheld_core_ref_sites"] += withheld.bit_count()
        if next(cells, None) is not None:
            raise ValueError("Unmatched read evidence after last lineage cell")
        for (s,i), r in loci.items():
            n = totals[s]
            nr, na, nobs, withheld = (d.at(i) for d in depths[s])
            if (n != int(r["n_matched"]) or nr + na > n or na > nobs or
                    withheld > int(r["n_ref"]) or (nr + na and r["site_class"] != "eligible")):
                raise ValueError(f"Inconsistent recurrence counts: {s}/{i+1}")
            locus_row([s, r["target"], i+1, r["original_ref"], r["current_ref"], r["site_class"],
                       n, nr, na, n-nr-na, nobs, withheld, int(min(nr,na)>0), int(min(nr,na)>=2)])
            metrics["recurrent_segregating_loci"] += min(nr,na)>0
            metrics["recurrent_two_per_state_loci"] += min(nr,na)>=2
    metrics.update(audit_joint(source, out, params, metrics["recurrent_alt_cells"], lengths))
    for name in PRODUCTS:
        os.replace(out/(name+".partial"), out/name)
    return metrics
