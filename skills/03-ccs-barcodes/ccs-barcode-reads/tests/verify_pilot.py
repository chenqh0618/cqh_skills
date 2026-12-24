"""Check the eight 10k-record HMF pilot runs against existing identities and an independent scalar tally."""
import argparse
from collections import Counter, defaultdict
import csv
import gzip
import hashlib
from html.parser import HTMLParser
import json
from pathlib import Path

import pysam


def table(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as f:
        yield from csv.DictReader(f, delimiter="\t")


def check(condition, message):
    if not condition:
        raise ValueError(message)


class Links(HTMLParser):
    def __init__(self):
        super().__init__()
        self.anchors, self.links = set(), set()

    def handle_starttag(self, tag, attrs):
        data = dict(attrs)
        if "id" in data:
            self.anchors.add(data["id"])
        if "href" in data:
            self.links.add(data["href"])

    def verify(self, root):
        self.feed((root / "report.html").read_text())
        for link in self.links:
            check(link[1:] in self.anchors if link.startswith("#") else (root / link).is_file(), f"Missing {link}")


def verify_sites(folder, records, projected):
    raw = (folder / "raw_reference.fasta").read_text().splitlines()[1]
    ref = (folder / "sample_reference.fasta").read_text().splitlines()[1]
    lengths = Counter((r["cell_key"], r["umi"]) for r in records)
    hist = Counter(lengths.values())
    max_n = len(lengths)//10
    seqs = defaultdict(list)
    for row, sequence in zip(records, projected, strict=True):
        group = row["cell_key"], row["umi"]
        size = lengths[group]
        # Independent rule: count every UMI at least this large, including all ties.
        keep = sum(freq for depth, freq in hist.items() if depth >= size) > max_n
        check((size, keep) == (int(row["umi_size"]), bool(int(row["used_for_reference"]))), "Trim or group size")
        if keep:
            seqs[group].append(sequence)
    n_reads = sum(map(len, seqs.values()))
    sites = list(table(folder / "site_statistics.tsv.gz"))
    check(len(sites) == len(ref) == len(raw), "Coordinate lengths")
    valid, replaced, lineage = [], [], []
    for j, (old, new, site) in enumerate(zip(raw, ref, sites, strict=True)):
        pos = j + 1
        counts, vote, support, cells = Counter(), Counter(), Counter(), defaultdict(set)
        covered, cell_set = 0, set()
        for group, data in seqs.items():
            tally = Counter(seq[j] for seq in data if seq[j])
            if not tally:
                continue
            covered += 1
            cell_set.add(group[0])
            counts.update(tally)
            support.update(tally.keys())
            for base, n in tally.items():
                cells[base].add(group[0])
                if 2*n > tally.total():
                    vote[base] += 1
        depth = counts.total()
        check((pos, n_reads, depth, covered, len(cell_set), vote.total()) ==
              tuple(int(site[k]) for k in ("pos", "remaining_reads", "depth", "callable_umis",
                                           "callable_cells", "voting_umis")), f"{folder}:{pos} denominators")
        for base in "ACGT":
            check((counts[base], support[base], vote[base], len(cells[base])) ==
                  tuple(int(site[k + base]) for k in ("reads_", "umi_support_", "umi_votes_", "cell_support_")),
                  f"{folder}:{pos} {base} support")
        active = bool(91 <= pos <= 1170 and n_reads and 2 * depth >= n_reads and old != "N")
        check(int(site["effective"]) == active, f"{folder}:{pos} coverage")
        expected = old
        if active:
            valid.append(pos)
            for base in counts:
                if old != base and 5*counts[base] > 4*depth and covered >= 100 and len(cells[base]) >= 3:
                    expected = base
                    replaced.append(pos)
            if expected in "CG":
                lineage.append(pos)
        check(new == expected == site["sample_ref"], f"{folder}:{pos} reference")
    bed = []
    for line in (folder / "effective_regions.bed").read_text().splitlines():
        target, start, stop = line.split("\t")
        check(target == folder.name, "BED target")
        bed.extend(range(int(start)+1, int(stop)+1))
    check(bed == valid, "BED intervals")
    check(replaced == [int(r["pos"]) for r in table(folder / "background_mutations.tsv")], "Background table")
    check(lineage == [int(r["pos"]) for r in table(folder / "lineage_sites.tsv")], "Lineage sites")
    for row, seq in zip(records, projected):
        check(sum(bool(seq[p-1]) for p in valid) == int(row["effective_covered_bases"]), "Read coverage")
    return Counter(umis=len(lengths), remaining_reads=n_reads, positions=len(raw), replaced=len(replaced),
                   lineage=len(lineage), effective=len(valid), samples=1)


def verify_run(root, expected):
    cfg = json.loads((root / "config.resolved.json").read_text())
    item, = cfg["inputs"]
    with pysam.AlignmentFile(item["path"], "rb", check_sq=False) as f:
        source = {r.query_name: r for r in f}
    check(len(source) == 10000, "Expected 10,000 original CCS reads per library")
    identity, original = [], []
    result = Counter(primary=len(source))
    manifest = json.loads((root / "run_manifest.json").read_text())
    check(manifest["scratch_state"] == "cleaned" and manifest["status"] == "complete", "Incomplete delivery")
    Links().verify(root)
    for p in sorted(root.glob("samples/*/*")):
        raw = (p / "raw_reference.fasta").read_text().splitlines()[1]
        records = list(table(p / "read_metadata.tsv.gz"))
        projected = []
        with pysam.AlignmentFile(p / "matched.bam", require_index=True) as bam:
            check(bam.mapped == len(records), "BAM index count")
            for row, r in zip(records, bam.fetch(p.name), strict=True):
                key = r.get_tag("zk")
                check(key == row["read_key"] == item["id"]+"::"+r.query_name, "Read key")
                parent = source.pop(r.query_name)
                check(r.get_forward_sequence() == parent.query_sequence and
                      r.get_forward_qualities() == parent.query_qualities, f"SEQ/QUAL: {key}")
                check({k for k, v in parent.tags} <= {k for k, v in r.tags}, f"Lost input tag: {key}")
                check((r.get_tag("CB"), r.get_tag("UR"), r.get_tag("zs"), r.get_tag("zg")) ==
                      (row["cell_barcode"], row["umi"], p.parent.name, int(row["cell_match_grade"])), "BAM tags")
                obs = [""] * len(raw)
                seq = r.query_sequence
                qual = r.query_qualities
                for q, j in r.get_aligned_pairs(matches_only=True):
                    if raw[j] in "ACGT" and seq[q] in "ACGT" and qual[q] >= 20:
                        obs[j] = seq[q]
                projected.append(obs)
                fields = list(row.values())
                identity.append(("\t".join(fields[:16]) + "\n").encode())
                if row["cell_match_grade"] == "1":
                    result["exact"] += 1
                    if row["sample_method"] == "exact":
                        original.append(("\t".join(fields[:13]) + "\n").encode())
                else:
                    result["rescued"] += 1
                result["multi_window"] += "," in row["cell_match_lengths"]
                result["reverse_raw"] += r.is_reverse
        result.update(verify_sites(p, records, projected))
    result.update(reads=len(identity), original=len(original))
    for key in ("reads", "original", "exact", "rescued", "multi_window"):
        check(result[key] == int(expected[key]), f"{root.name} {key}")
    for label, entries in (("E50", identity), ("E02", original)):
        sha = hashlib.sha256(b"".join(sorted(entries))).hexdigest()
        check(sha == expected[label+"_sha256"], f"{root.name} {label} identity changed")
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--runs", required=True, type=Path, help="Parent of the eight library outputs")
    args = parser.parse_args()
    results = {}
    totals = Counter()
    for expected in table(Path(__file__).with_name("pilot_identity_audit.tsv")):
        lib = expected["library"]
        results[lib] = verify_run(args.runs/lib, expected)
        totals.update(results[lib])
    for key, expected in dict(umis=6444, primary=80000, reads=22550, exact=20229, rescued=2321,
                              reverse_raw=17582, samples=48).items():
        check(totals[key] == expected, key)
    print(json.dumps(dict(status="passed", totals=totals, libraries=results), indent=2))


if __name__ == "__main__":
    main()
