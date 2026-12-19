"""Read-only HMF regression against E02 exact calls and E47 pre-tail windows.

Example: python -B tests/validate_cell_rescue.py --project /path/to/explore_scRNA
The selected upstream sample and adapter coordinates are held fixed. No BAM
alignment, sample reassignment, or full consensus run takes place here.
"""
import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import gzip
import json
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from barcode_core import load_whitelist
from ccs_cell_barcode import digest
from cell_matching import CellMatcher


def load(path):
    return json.loads(path.read_text())


def verified(path, sha):
    if digest(path) != sha:
        raise ValueError(f"Checksum mismatch: {path}")
    return path


def check_library(job):
    e02, e47, lib, run_path = job
    baseline = load(e02 / "outputs/validation/publication_baseline.json")["evidence_sha256"]
    run = e02 / run_path
    meta = load(verified(run / "run_manifest.json", baseline[f"{run_path}/run_manifest.json"]))
    records = load(e47 / f"outputs/validation/{lib}.windows.json")
    receipt = load(e47 / "outputs/validation/verification.json")
    assert receipt["status"] == records["status"] == "passed" and records["signature"] == meta["signature"]
    hashes = {Path(entry["path"]).name: entry["sha256"] for entry in meta["reference_and_whitelist"]}
    whitelist = e02 / f"config/{lib}.whitelist.tsv"
    wl = load_whitelist(verified(whitelist, hashes[whitelist.name]), 16, set(records["samples"]))
    matcher = CellMatcher(meta["config"]["layout"], wl)
    counts = Counter()

    mapped = verified(run / "read_cell_map.tsv.gz", baseline[f"{run_path}/read_cell_map.tsv.gz"])
    with gzip.open(mapped, "rt") as f:
        assert next(f).split()[3:9] == ["sample", "cell_id", "cell_key", "cell_barcode", "cell_barcode_raw", "umi"]
        for line in f:
            key, _, _, s, cid, cell, cb, raw, u, _ = line.split("\t", 9)
            hit, reason = matcher.match(u + raw, len(u) + len(raw), s)
            assert reason == "matched" and hit["cell_match_grade"] == 1 and hit["cell_match_type"] == "exact", key
            assert (hit["cell_id"], hit["cell_key"], hit["cell_barcode"], hit["cell_barcode_raw"], hit["umi"]) == (cid, cell, cb, raw, u), key
            counts["exact"] += 1
    assert counts["exact"] == meta["qc"]["matching"]["matched"]

    windows = verified(e47 / f"work/{lib}.windows.tsv.gz", records["windows_sha256"])
    candidates = verified(e47 / f"outputs/reads/{lib}.edits.tsv.gz", receipt["sha256"][f"reads/{lib}.edits.tsv.gz"])
    with gzip.open(windows, "rt") as f, gzip.open(candidates, "rt") as evidence:
        assert next(f).split() == ["read_key", "sample", "pre_tail"]
        assert next(evidence).split() == "read_key sample pre_tail del15_cells sub16_cells ins17_cells umi15 umi16 umi17".split()
        entries = (line.rstrip("\n").split("\t") for line in evidence)
        nxt = next(entries, None)
        for line in f:
            key, s, w = line.rstrip("\n").split("\t")
            hit, reason = matcher.match(w, len(w), s)
            row = None
            if nxt is not None and key == nxt[0]:
                row, nxt = nxt, next(entries, None)
                assert row[1:3] == [s, w], key
            if row is None:
                assert hit is None and reason == "not_in_sample_whitelist", key
                counts[reason] += 1
                continue
            types = ("deletion", "substitution", "insertion")
            widths = [j for j in range(3) if row[3 + j]]
            cells = {cb for j in widths for cb in row[3 + j].split(",")}
            umis = {row[6 + j] for j in widths}
            if len(cells) != 1 or len(umis) != 1:
                expected = "ambiguous_cell_barcode" if len(cells) != 1 else "ambiguous_umi"
                assert hit is None and reason == expected, key
                counts[reason] += 1
                continue
            cell, = cells
            assert reason == "matched" and hit["cell_match_grade"] == 2, key
            assert hit["cell_key"] == s + "_" + cell and hit["umi"] in umis, key
            assert hit["cell_match_type"] == ",".join(types[j] for j in widths), key
            assert hit["cell_match_lengths"] == ",".join(str(15+j) for j in widths), key
            assert hit["cell_barcode_raw"] == ",".join(w[-(15+j):] for j in widths), key
            if len(w) == 27:
                assert widths == [0] and hit["cell_match_lengths"] == "15", key
                counts["short_rescued"] += 1
            counts["rescued"] += 1
            counts["same_identity_multiple_lengths"] += len(widths) > 1
        assert nxt is None
    assert sum(counts[k] for k in ("rescued", "ambiguous_cell_barcode", "ambiguous_umi",
                                   "not_in_sample_whitelist")) == meta["qc"]["matching"]["not_in_sample_whitelist"] + counts["short_rescued"]
    print(f"{lib} verified {dict(counts)}", file=sys.stderr, flush=True)
    return lib, counts


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project", required=True, type=Path)
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    if not __debug__:
        parser.error("Verification requires Python assertions")
    def unit(name):
        return Path(subprocess.check_output([sys.executable, "-B", ".project/units.py", "path", name],
                                            cwd=args.project, text=True).strip())
    e02, e47 = unit("E02"), unit("E47")
    registry = load(e02 / "config/active_runs.json")["libraries"]
    assert len(registry) == 8
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        by_library = dict(pool.map(check_library, [(e02, e47, lib, entry["output_dir"])
                                                   for lib, entry in registry.items()]))
    counts = sum(by_library.values(), Counter())
    receipt = load(e47 / "outputs/validation/verification.json")
    expect = receipt["totals"]
    assert counts["exact"] == receipt["e02_exact"] == 33829068
    assert counts["rescued"] == expect["edit_one_umi"] + expect["short_with_candidate"] == 6245858
    assert counts["ambiguous_cell_barcode"] == expect["edit_multi"] == 55310
    assert counts["ambiguous_umi"] == expect["edit_umi_conflict"] == 353109
    assert counts["same_identity_multiple_lengths"] == 2943
    assert counts["short_rescued"] == expect["short_with_candidate"] == 1
    print(json.dumps(dict(total=counts, matched=counts["exact"]+counts["rescued"],
                          by_library=by_library, e47_receipt_sha256=digest(e47/"outputs/validation/verification.json"),
                          status="passed"), indent=2))


if __name__ == "__main__":
    main()
