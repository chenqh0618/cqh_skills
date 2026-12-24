"""A tiny, relocatable ccs-barcode-reads-shaped delivery. No raw CCS tools required."""
from collections import Counter
import json
import gzip
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import pysam

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from ballots import Reference
from evidence import Projector
from storage import digest, load, rows, save, save_table

RAW, SAMPLE = "CGTCGATTCG", "GGTCGATTCG"
REGION = [0, 1, 2, 3, 4, 6, 7, 8, 9]
UMIS = ["AAA", "AAC", "AAG", "AAT", "ACA", "ACC", "ACG", "ACT", "AGA", "AGC"]


def ledger(lib):
    path = lib / "run_manifest.json"
    obj = load(path)
    obj["files"] = [dict(path=str(f), bytes=f.stat().st_size, sha256=digest(f))
                    for f in sorted(lib.rglob("*")) if f.is_file() and f != path]
    save(path, obj)


def fixture(lib, target="X", sample="Mouse1", rescue=False, no_region=False, custom_cells=None):
    src = lib / "samples" / sample / target
    src.mkdir(parents=True)
    (lib / "qc").mkdir()
    ref = SAMPLE if not no_region else RAW
    sites = REGION if not no_region else []
    for name, seq in (("raw", RAW), ("sample", ref)):
        (src / f"{name}_reference.fasta").write_text(f">{target}\n{seq}\n")
    (src / "effective_regions.bed").write_text("" if no_region else f"{target}\t0\t5\n{target}\t6\t10\n")
    save_table(src / "lineage_sites.tsv", "sample target pos raw_ref sample_ref lineage_direction".split(),
               [[sample, target, i+1, RAW[i], ref[i], "G>A" if ref[i] == "G" else "C>T"]
                for i in sites if ref[i] in "CG"])
    save_table(src / "site_statistics.tsv.gz", "sample target pos raw_ref sample_ref effective reason".split(),
               [[sample, target, i+1, RAW[i], b, int(i in sites), "replaced" if b != RAW[i] else "keep"]
                for i,b in enumerate(ref)])
    # Three single-read UMIs; two single-read UMIs; one deep UMI; local support; rescue-only;
    # exact G/A tie; one split UMI and nine incomplete reference UMIs; no reads.
    alt = "AGACGATTCG"
    cells = {"AAA": [(u, alt) for u in UMIS[:3]], "AAC": [(u, ref) for u in UMIS[:2]],
             "AAG": [("ACA", ref)]*3, "AAT": [("ACG", "GGNNNNNNNN")]*3,
             "ACA": [("ACC", ref)]*3, "ACC": [("AAA", ref), ("AAC", alt)],
             "ACG": [("AAA", "GGNNNNNNNN"), ("AAA", "AGNNNNNNNN")] +
                    [(u, "GNNNNNNNNN") for u in UMIS[1:]], "ACT": []}
    if custom_cells is not None:
        cells = custom_cells
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": target, "LN": len(ref)}]}
    meta, ustats, cstats = [], [], []
    with pysam.AlignmentFile(src / "matched.bam", "wb", header=header) as bam:
        for cb, reads in cells.items():
            key = f"{sample}_{cb}"
            grade = 2 if cb == "ACA" or rescue else 1
            hist = Counter(r[0] for r in reads)
            for umi, seq, *opts in reads:
                i = len(meta)
                name = f"read{i:03d}"
                rid = f"test::{name}"
                aln = pysam.AlignedSegment()
                aln.query_name, aln.query_sequence = name, seq
                aln.query_qualities = opts[1] if len(opts) > 1 else [20]*len(seq)
                aln.flag = 0
                aln.reference_id, aln.reference_start, aln.mapping_quality = 0, 0, 60
                aln.cigarstring = opts[0] if opts else "10M"
                aln.set_tags([("zk", rid), ("zs", sample), ("UR", umi), ("CB", cb), ("zg", grade)])
                bam.write(aln)
                covered = {j for k, j in aln.get_aligned_pairs(matches_only=True)
                           if seq[k] in "ACGT" and aln.query_qualities[k] >= 20}
                meta.append([key, cb, cb+"-1", sample, target, lib.name, rid, name, umi, grade, aln.cigarstring,
                             0, aln.reference_end, len(seq), hist[umi], int(cb != "AAG"),
                             len(covered), len(covered.intersection(sites))])
            for umi, n in sorted(hist.items()):
                ustats.append([sample, target, key, umi, n, n if grade == 1 else 0, n if grade == 2 else 0,
                               int(cb != "AAG")])
            cstats.append([key, cb, cb+"-1", sample, target, len(reads), len(hist), len(reads) if grade == 1 else 0,
                           len(reads) if grade == 2 else 0, max(hist.values(), default=0)])
    pysam.index(str(src / "matched.bam"))
    save_table(src / "read_metadata.tsv.gz",
               ("cell_key cell_barcode cell_id sample target library read_key read_id umi cell_match_grade cigar "
                "ref_start ref_end read_length umi_size used_for_reference callable_bases effective_covered_bases").split(), meta)
    save_table(src / "umi_stats.tsv.gz",
               "sample target cell_key umi n_reads exact_reads rescued_reads used_for_reference".split(), ustats)
    save_table(src / "cell_stats.tsv.gz",
               ("cell_key cell_barcode cell_id sample target n_reads n_umis exact_reads rescued_reads "
                "max_umi_size").split(), cstats)
    s = dict(sample=sample, target=target, matched_reads=len(meta), exact_reads=sum(x[7] for x in cstats),
             rescued_reads=sum(x[8] for x in cstats), whitelist=len(cstats), umis=len(ustats),
             matched_cells=sum(bool(r) for r in cells.values()), effective_bases=len(sites),
             lineage_sites=sum(ref[i] in "CG" for i in sites), substitutions=int(not no_region),
             reference_status="no_effective_sites" if no_region else "insufficient_umis")
    save(src / "summary.json", s)
    save_table(lib / "qc/recovery.tsv", list(s), [s])
    save_table(lib / "qc/flow.tsv", ["stage","reads","step_fraction","raw_fraction"], [["matched",len(meta),1,1]])
    save_table(lib / "qc/raw_qc.tsv", ["reads"], [[len(meta)]])
    save(lib / "run_manifest.json", dict(status="complete", scratch_state="cleaned", signature="fixture",
         config=dict(output_dir=str(lib), library=lib.name, reference={"target":target},
                     layout=dict(umi_length=3, cell_length=3), filters=dict(min_base_quality=20))))
    ledger(lib)
    return src


class PipelineTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.tmp = Path(self.temp.name)
        self.src = fixture(self.tmp / "one")
        self.cfg = dict(runs=["one"], output_dir="out", method="both", workers=2, family_memory_limit=1)
        self.path = self.tmp / "config.json"
        self.out = self.tmp / "out"
        self.base = self.out / "samples/Mouse1/X"

    def execute(self, *opts, error=None):
        save(self.path, self.cfg)
        proc = subprocess.run([sys.executable, "-B", str(ROOT / "scripts/ccs_barcode_consensus.py"),
                               "--config", str(self.path), *opts], capture_output=True, text=True, timeout=60)
        if error:
            self.assertNotEqual(proc.returncode,0)
            self.assertIn(error,proc.stderr)
        else:
            self.assertEqual(proc.returncode,0,proc.stderr)
        return proc.stdout

    def test_dry_run_and_default(self):
        self.cfg.pop("method")
        self.execute("--dry-run")
        self.assertFalse(self.out.exists())
        self.execute()
        self.assertTrue((self.base / "fast").is_dir())
        self.assertFalse((self.base / "cluster_based").exists())

    def test_both_and_resume(self):
        self.execute()
        for method in ["fast", "cluster_based"]:
            d = self.base / method
            cells = {r["cell_barcode"]:r for r in rows(d / "cell_stats.tsv.gz")}
            self.assertEqual(len(cells),8)
            self.assertEqual([cells[cb]["confidence"] for cb in ("AAA","AAC","AAG","AAT","ACT")],
                             ["A","B","C","D","Fail"])
            self.assertEqual(cells["ACT"]["n_snvs"], "NA")
            self.assertEqual(cells["AAG"]["n_snvs"], "0")
            self.assertEqual(cells["ACA"]["rescue_only_sites"],"9")
            self.assertEqual(next(rows(d / "cell_lineage.tsv.gz"))["code"], "100000")
            self.assertGreater(load(d / "summary.json")["consumption"]["disk_families"], 0)
            with gzip.open(d / "cell_consensus.fasta.gz","rt") as f:
                self.assertIn(">Mouse1_AAA\nAGACGNTTCG\n", f.read())
        self.assertEqual(cells["AAC"]["qc_gate"],"0")
        self.assertEqual(cells["ACC"]["status"],"tied_largest")
        self.assertEqual(cells["ACG"]["S1C"],"1")
        self.assertEqual(cells["ACG"]["split_umis"],"1")
        self.assertIn("Verified completed",self.execute("--resume"))
        path = self.base / "fast/cell_stats.tsv.gz"
        baseline = digest(path)
        path.write_text("broken")
        self.execute("--resume")
        self.assertEqual(digest(path), baseline)
        self.execute(error="Output exists")
        self.cfg["thresholds"] = {"coverage":0.7}
        self.execute("--resume",error="changed")
        self.assertEqual(digest(path),baseline)

    def test_previous_and_all_share_matched_input(self):
        alt = "A" + SAMPLE[1:]
        mixed = [("AAA", alt)] + [("AAA", "T" + SAMPLE[1:])]*3
        fixture(self.tmp / "events", custom_cells={
            "AAA": [("AAA", "ACCGTGATTCG", "1M2I2M1D6M")]*4,
            "AAC": mixed, "AAG": [("AAA", alt)] + [("AAA", "N"+SAMPLE[1:])]*3,
            "AAT": [("AAA", "GGTCTTCG", "4M2D4M")]*4,
            "ACA": [("AAA", SAMPLE)], "ACC": [("AAA", alt)], "ACG": [("AAA", "N"*10)],
            "ACT": [], "AGA": [("AAA", SAMPLE[:4]+"N"*6)], "AGC": [("AAA", SAMPLE[:5]+"N"*5)],
        })
        self.cfg.update(method="all", runs=["events"])
        plan = json.loads(self.execute("--dry-run"))
        self.assertEqual(plan["methods"], ["fast","cluster_based","previous"])
        self.assertFalse(self.out.exists())
        self.execute("--resume")
        d = self.base / "previous"
        cells = {r["cell_barcode"]:r for r in rows(d / "cell_stats.tsv.gz")}
        self.assertEqual([cells[k]["status"] for k in ("AAC","ACG","ACT","AGA","AGC")],
                         ["ambiguous","no_coverage","no_matched_reads","low_coverage","pass"])
        self.assertEqual(cells["AAC"]["n_conflicting_variants"], "2")
        self.assertEqual(cells["AGC"]["confidence"], "D")
        self.assertEqual((cells["AAA"]["covered_bases"], cells["AAA"]["callable_bases"]),("9","8"))
        self.assertEqual((cells["AAT"]["covered_bases"],cells["AAT"]["n_deletions"]),("8","0"))
        self.assertEqual((cells["ACC"]["REF"],cells["ACC"]["rescue_only_sites"]),("1","0"))
        self.assertEqual((cells["AAG"]["n_reads"],cells["AAG"]["n_lineage"]),("4","1"))
        self.assertTrue(all(cells[k]["confidence"] == "Fail" and cells[k]["n_snvs"] == "NA"
                            for k in ("AAC","ACG","ACT","AGA")))
        aligned = {r["cell_key"]:r["aligned_sequence"] for r in rows(d / "cell_consensus.aligned.tsv.gz")}
        self.assertEqual(aligned["Mouse1_AAA"], "AGT-GNTTCG")
        self.assertEqual(aligned["Mouse1_AAC"], "NGTCGNTTCG")
        self.assertEqual(aligned["Mouse1_AAT"], "GGTCNNTTCG")
        for suffix, sequence in (("", "AGTNGNTTCG"), (".molecule", "ACCGTGNTTCG")):
            with gzip.open(d / f"cell_consensus{suffix}.fasta.gz", "rt") as f:
                seqs = {line.strip()[1:]:next(f).strip() for line in f}
            self.assertEqual(seqs["Mouse1_AAA"], sequence)
            self.assertEqual(set(seqs), {r["cell_key"] for r in cells.values() if r["status"]=="pass"})
        codes = {r["cell_key"]:r["code"] for r in rows(d / "cell_lineage.tsv.gz")}
        self.assertEqual(codes["Mouse1_AAA"], "10N000")
        self.assertEqual(codes["Mouse1_ACC"], "000000")
        variants = list(rows(d / "cell_variants.tsv.gz"))
        self.assertEqual([r["cell_key"] for r in variants],["Mouse1_AAA","Mouse1_AAG"])
        self.assertEqual((variants[0]["raw_ref"],variants[0]["ref"],variants[0]["base"]),("C","G","A"))
        votes = list(rows(d / "cell_variant_votes.tsv.gz"))
        self.assertEqual({r["type"] for r in votes if r["cell_key"]=="Mouse1_AAA"},{"SNV","INS","DEL"})
        self.assertEqual(sum(int(r["conflict"]) for r in votes),2)
        self.assertEqual(next(r["accepted"] for r in votes if r["cell_key"]=="Mouse1_ACC"),"0")
        self.assertEqual(len(list(rows(d / "cell_site_evidence.tsv.gz"))), 9*len(REGION))
        stats_by_method = list(rows(self.out / "qc/sample_target_summary.tsv"))
        self.assertEqual(len({(r["n_reads"],r["n_umis"],r["matched"],r["included"]) for r in stats_by_method}),1)
        self.assertEqual(len(list(rows(self.out / "qc/method_comparison.tsv"))), 3)
        self.assertEqual(len(list(rows(self.out / "qc/grade_transitions.tsv"))), 75)
        self.assertEqual(len(list(rows(self.base / "method_comparison.tsv.gz"))), 27)
        self.assertIn("Verified completed",self.execute("--resume"))
        # Changing the family limit only changes disk use. Running alone removes shared cohorts.
        self.cfg.update(method="previous",family_memory_limit=4096,output_dir="single")
        self.execute()
        single = self.tmp / "single/samples/Mouse1/X/previous"
        self.assertFalse((single.parent / "fast").exists())
        for path in d.glob("*.gz"):
            if path.name != "hotspots.tsv.gz":
                self.assertEqual(digest(path),digest(single / path.name),path.name)
        self.assertFalse((self.tmp / "single/qc/method_comparison.tsv").exists())
        audit = load(d / "summary.json")["consumption"]
        self.assertEqual((audit["eligible_INS"], audit["eligible_DEL"], audit["indel_ops_outside_bed"]), (4,4,4))

    def test_previous_g1_empty_bed_and_overrides(self):
        fixture(self.tmp / "empty", target="Y", no_region=True)
        self.cfg.update(method="all", runs=["one","empty"], match_grade="G1",
                        previous={"weak_min_umis":1, "min_covered_frac":0.2})
        self.execute()
        for method in ("previous","fast","cluster_based"):
            d = self.base / method
            cell = next(r for r in rows(d / "cell_stats.tsv.gz") if r["cell_barcode"]=="ACA")
            self.assertEqual((cell["status"],cell["n_reads"]),("no_eligible_reads","0"))
            y = self.base.parent / "Y" / method
            self.assertEqual(load(y / "summary.json")["status"]["no_effective_sites"],6)
            self.assertEqual(list(rows(y / "cell_lineage.tsv.gz")),[])
        x = self.base / "previous"
        cells = {r["cell_barcode"]:r for r in rows(x / "cell_stats.tsv.gz")}
        self.assertEqual(cells["AAT"]["status"], "pass")
        self.assertEqual(cells["ACC"]["n_lineage"], "1")
        self.cfg["previous"]["weak_min_umis"] = 2
        self.execute("--resume",error="changed")

    def test_previous_invalid_thresholds_and_lineage_mismatch(self):
        self.cfg.update(method="previous")
        for setting in ({"unknown":1},{"lineage_weight":0},{"strong_umi_min_reads":True},
                        {"weak_min_umis":1.5},{"lineage_min_frac":1.1},{"min_covered_frac":0}):
            self.cfg.update(previous=setting)
            self.execute("--dry-run",error="previous")
        self.cfg.update(previous={})
        path = self.src / "lineage_sites.tsv"
        path.write_text(path.read_text().replace("G>A","C>T",1))
        ledger(self.tmp / "one")
        self.execute("--dry-run",error="Lineage REF/ALT mismatch")
        self.assertFalse(self.out.exists())

    def test_export_annotation_and_cross_target(self):
        fixture(self.tmp / "two",target="Y",rescue=True)
        self.cfg.update(runs=["one","two"], match_grade="G1", annotations="ann.tsv",method="cluster_based")
        (self.tmp / "ann.tsv").write_text("sample\tbarcode\tcelltype\nMouse1\tAAA-1\tAT2\nMouse1\tACT-1\tClub\n")
        self.execute()
        x = next(rows(self.out / "qc/sample_recovery.tsv"))
        self.assertEqual((x["whitelist_union"], x["whitelist_intersection"],x["all"]),("8","8","0"))
        self.assertGreater(int(x["any"]),0)
        y = load(self.base.parent / "Y/cluster_based/summary.json")
        self.assertEqual(y["status"]["no_eligible_reads"],7)
        self.assertEqual(y["counts"]["passed"],0)
        subsets = {(r["target"], r["label"]):r for r in rows(self.out / "qc/annotations.tsv")}
        self.assertEqual(subsets["X","AT2"]["passed"],"1")
        self.assertEqual(subsets["Y","AT2"]["passed"],"0")

    def test_no_effective_region(self):
        fixture(self.tmp / "empty", no_region=True)
        self.cfg["runs"] = ["empty"]
        self.execute()
        s = load(self.base / "fast/summary.json")
        self.assertEqual(s["status"]["no_effective_sites"],7)
        self.assertEqual(s["counts"]["passed"],0)

    def test_projection_insertion_deletion_and_quality(self):
        ref = Reference("CAGCTAGT",255)
        read = pysam.AlignedSegment()
        read.query_name, read.query_sequence = "r", "TCAGCTAG"
        read.query_qualities = [30,20,19,31,35,29,30,29]
        read.reference_start = 0
        read.cigarstring = "1S2M1I1X1D1=1N2M"
        read.flag = 16
        masks, n, ins, dels = Projector(ref.seq, ref, 20).project(read)
        self.assertEqual((ref.sequence(masks),n,ins,dels), ("CNCNTNAG",5,1,1))

    def test_mismatch_rejected(self):
        directory = self.tmp / "one"
        f = self.src / "read_metadata.tsv.gz"
        with gzip.open(f, "rt") as stream:
            text = stream.read().replace("test::read000","test::read999")
        with gzip.open(f, "wt") as stream:
            stream.write(text)
        self.execute(error="delivery") if f.stat().st_size != next(i["bytes"] for i in load(directory/"run_manifest.json")["files"]
                    if i["path"] == str(f)) else self.execute(error="SHA256")
        ledger(directory)
        self.execute(error="BAM/metadata mismatch")
        self.assertFalse((self.out / "run_manifest.json").exists())

    def test_invalid_inputs(self):
        fixture(self.tmp / "two")
        self.cfg["runs"] = ["one","two"]
        self.execute("--dry-run",error="Repeated or wrong")
        self.cfg.update(runs=["one"],thresholds={"marker_fraction":0.9})
        self.execute("--dry-run",error="Invalid marker")
        self.cfg.update(thresholds={},output_dir="one/subfolder")
        self.execute("--dry-run",error="overlap")
        self.assertFalse((self.tmp/"one/subfolder").exists())


if __name__ == "__main__":
    unittest.main()
