"""Behavioral tests using only synthetic sequences. Set IQTREE for the CLI test."""

import io
import json
import os
import shutil
import sys
import tempfile
import unittest
from contextlib import redirect_stdout
from pathlib import Path
from zipfile import ZipFile

SKILL = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(SKILL / "scripts"))
from common import dump, fasta, group_js, rows, sha
from inference import choose
from inputs import Source, configuration, discover, load_sequences
from prepare import prepare, project
from run_phylogeny import run
from tree_data import attach_lengths, exact_support, orient, read_tree, splits


def write_fasta(path, records):
    path.write_text("".join(f">{k}\n{v}\n" for k, v in records.items()))


def fixture(root):
    """Two mixed-type tips, a single-target cell and one control sample."""
    reference = "ACGT" * 60

    def mutate(*sites):
        return "".join("T" if i // 4 in sites and b == "C" else b for i, b in enumerate(reference))

    cells = {
        "S1_AAA": mutate(1, 2, 3, 4),
        "S1_AAC": mutate(1, 2, 3, 4),
        "S1_AAG": mutate(1, 2, 3, 5),
        "S1_AAT": mutate(8, 9, 10, 11),
        "S1_CAA": mutate(8, 9, 10, 11),
        "S1_CAC": mutate(8, 9, 10, 12),
        "S1_CAG": mutate(14),
        "S1_CAT": reference,
    }
    types = ["AT2", "Club", "AT2", "Club", "AT2", "Club", "AT2", "Club"]
    (root / "annotations.tsv").write_text(
        "sample\tbarcode\tcelltype\n"
        + "".join(f"S1\t{k[3:]}-1\t{t}\n" for k, t in zip(cells, types, strict=True))
        + "S2\tAAA-1\tAT2\n"
    )
    write_fasta(root / "HMF9.fa", cells)
    write_fasta(root / "HMF10.fa", {k: mutate(1) for k in list(cells)[:-2]})
    write_fasta(root / "sample.fa", {"HMF9": reference, "HMF10": reference})
    write_fasta(root / "controls.fa", {"S2_AAA": reference})
    (root / "inputs.tsv").write_text(
        "sample\ttarget\tconsensus\tsample_reference\n"
        "S1\tHMF9\tHMF9.fa\tsample.fa\nS1\tHMF10\tHMF10.fa\tsample.fa\nS2\tHMF9\tcontrols.fa\tsample.fa\n"
    )
    dump(root / "config.json", dict(inputs="inputs.tsv", annotations="annotations.tsv", output_dir="out"))
    return root / "config.json"


class Inputs(unittest.TestCase):
    def setUp(self):
        self.work = tempfile.TemporaryDirectory()
        self.addCleanup(self.work.cleanup)
        self.root = Path(self.work.name)
        self.path = fixture(self.root)
        self.out = self.root / "out"

    def prepare(self, **settings):
        cfg = json.loads(self.path.read_text())
        dump(self.path, cfg | settings)
        cfg = configuration(self.path)
        sources, _ = discover(cfg)
        return prepare(cfg, sources, self.out)

    def test_pooled_counts_and_intersection(self):
        groups, info = self.prepare()
        self.assertEqual(len(groups), 8)
        self.assertEqual([g["cells"] for g in groups], [7, 6, 6, 0, 6, 6, 0, 0])
        self.assertEqual(info["selected_cells"], 7)
        self.assertEqual([g["mixed_tips"] for g in groups[:4]], [2, 2, 1, 0])
        self.assertEqual(groups[0]["haplotypes"], 5)
        self.assertEqual(groups[4]["length"], 480)
        self.assertEqual(groups[4]["recovered"], 6)
        data = group_js(self.out / "data" / (groups[0]["id"] + ".js"))
        self.assertEqual(data["tips"]["H00001"]["counts"], [["AT2", 1], ["Club", 1]])
        self.assertNotIn("S1_CAG", fasta(self.out / groups[4]["raw"]))
        record = next(
            r
            for r in rows(self.out / "tables/reference_sites.tsv.gz")
            if r["target"] == "HMF10" and r["pos1"] == "6"
        )
        self.assertEqual(
            (record["alt_basis"], record["top_alt"], record["reference_n"]), ("provided", "T", "0")
        )
        self.assertEqual(info["references"][1]["zero_reference_support"], 1)

    def test_subgroups_overlap_and_missing_targets(self):
        groups, info = self.prepare(
            celltype_groups={"all": ["AT2", "Club"], "Club / small": ["Club"]}, thresholds=[1]
        )
        self.assertEqual(len(groups), 8)
        self.assertEqual([g["cells"] for g in groups[:2]], [7, 3])
        self.assertEqual(info["selected_cells"], 7)
        self.assertTrue(all((self.out / g["raw"]).is_file() for g in groups))

    def test_reference_before_subsetting_and_exact_threshold(self):
        # First column exactly 60%, second 80%, third mixed ALT 40% + 40%.
        seqs = ["TTT-N", "TTTNN", "TTAAN", "CTAAN", "CCCAN"]
        write_fasta(self.root / "raw.fa", {"HMF9": "CCCAC"})
        write_fasta(self.root / "HMF9.fa", dict(zip(["S1_AAA", "x", "y", "z", "u"], seqs, strict=True)))
        source = self.root / "inputs.tsv"
        source.write_text(
            "sample\ttarget\tconsensus\traw_reference\tall_pass\nS1\tHMF9\tHMF9.fa\traw.fa\t1\n"
        )
        groups, info = self.prepare(celltypes=["AT2"])
        self.assertEqual(fasta(self.out / "references/S1/HMF9.fasta"), {"REF": "CTCAC"})
        self.assertEqual(info["references"][0]["changes"], 1)
        self.assertEqual(groups[0]["cells"], 1)
        self.assertEqual(groups[1]["cells"], 1)
        sites = list(rows(self.out / "tables/reference_sites.tsv.gz"))
        self.assertEqual([r["called"] for r in sites], ["5", "5", "5", "3", "0"])
        source.write_text(source.read_text().replace("\t1\n", "\t0\n"))
        with self.assertRaisesRegex(ValueError, "all_pass"):
            self.prepare()

    def test_no_mixed_methods_in_annotated_stats(self):
        for name, method in [("HMF9", "fast"), ("HMF10", "previous")]:
            entries = fasta(self.root / (name + ".fa"))
            (self.root / (name + ".tsv")).write_text(
                "cell_key\tstatus\tmethod\n" + "".join(f"{k}\tpass\t{method}\n" for k in entries)
            )
        (self.root / "inputs.tsv").write_text(
            "sample\ttarget\tconsensus\tsample_reference\tstats\n"
            "S1\tHMF9\tHMF9.fa\tsample.fa\tHMF9.tsv\n"
            "S1\tHMF10\tHMF10.fa\tsample.fa\tHMF10.tsv\n"
        )
        with self.assertRaisesRegex(ValueError, "Mixed consensus methods"):
            self.prepare()

    def test_no_duplicate_or_conflicting_keys(self):
        p = self.root / "annotations.tsv"
        p.write_text(p.read_text() + "S1\tAAA-2\tAT2\n")
        with self.assertRaisesRegex(ValueError, "Duplicate"):
            self.prepare()
        p.write_text("sample\tcell_key\tbarcode\tcelltype\nS1\tS1_CCC\tAAA\tAT2\n")
        with self.assertRaisesRegex(ValueError, "Conflicting"):
            self.prepare()

    def test_mask_and_deletion_projection(self):
        call, masked = project("HMF9", "ACGTCG", "GTAN-C")
        self.assertEqual(call.seq, "NTAN-N")
        self.assertEqual(tuple(masked), (0, 5))
        self.assertEqual(call.mutations, ("HMF9.2C>T", "HMF9.3G>A"))
        write_fasta(self.root / "ref.fa", {"HMF9": "ACGT"})
        write_fasta(self.root / "fixed.fa", {"S1_AAA": "ACNT"})
        stats = self.root / "stats.tsv"
        stats.write_text("cell_key\tstatus\nS1_AAA\tpass\nS1_CCC\tlow_coverage\n")
        aligned = self.root / "aligned.tsv"
        aligned.write_text("cell_key\tstatus\taligned_sequence\nS1_AAA\tpass\tAC-T\n")
        src = Source(
            "S1", "HMF9", self.root / "fixed.fa", self.root / "ref.fa", stats=stats, aligned=aligned
        )
        self.assertEqual(load_sequences(src, "previous")[2], {"S1_AAA": "AC-T"})
        aligned.write_text(aligned.read_text().replace("AC-T", "AT-T"))
        with self.assertRaisesRegex(ValueError, "projection"):
            load_sequences(src, "previous")
        src.aligned = None
        stats.write_text(stats.read_text().replace("low_coverage", "pass"))
        with self.assertRaisesRegex(ValueError, "Pass keys"):
            load_sequences(src, "previous")

    def test_directory_methods_integrity_and_fallback(self):
        base = self.root / "delivery"
        d = base / "samples/S1/HMF9"
        (d / "fast").mkdir(parents=True)
        (base / "qc").mkdir()
        import gzip

        with gzip.open(d / "fast/cell_consensus.fasta.gz", "wt") as f:
            f.write(">S1_AAA\nATGT\n>S1_AAC\nATGT\n")
        with gzip.open(d / "fast/cell_stats.tsv.gz", "wt") as f:
            f.write("sample\tcell_key\tstatus\nS1\tS1_AAA\tpass\nS1\tS1_AAC\tpass\n")
        write_fasta(d / "raw_reference.fasta", {"HMF9": "ACGT"})
        (d / "effective_regions.bed").write_text("HMF9\t0\t4\n")
        (base / "qc/sample_target_summary.tsv").write_text(
            "sample\ttarget\tmethod\treference_status\tpassed\twhitelist\teffective_bases\nS1\tHMF9\tfast\tok\t2\t2\t4\n"
        )
        dump(base / "validation.json", dict(status="passed", methods=["fast", "previous"]))
        dump(
            base / "run_manifest.json",
            dict(
                status="complete",
                files=[
                    dict(path=str(p.relative_to(base)), sha256=sha(p))
                    for p in base.rglob("*")
                    if p.is_file()
                ],
            ),
        )
        dump(self.path, dict(consensus_dir="delivery", annotations="annotations.tsv", output_dir="out"))
        groups, info = self.prepare()
        self.assertEqual(groups[0]["cells"], 0)
        self.assertEqual(info["references"][0]["source"], "cell_majority_gt60")
        (d / "effective_regions.bed").write_text("HMF9\t0\t3\n")
        with self.assertRaisesRegex(ValueError, "SHA256"):
            self.prepare()

    def test_old_settings_are_not_silently_reinterpreted(self):
        with self.assertRaisesRegex(ValueError, "legacy"):
            self.prepare(methods=["nj", "ml"])


class Trees(unittest.TestCase):
    def test_stop_and_fallback(self):
        def search(g, b):
            return dict(gamma=g, ufboot=b, last_corr="0.990", convergence="not_converged")

        chosen, attempts = choose(search)
        self.assertEqual(
            [(x["gamma"], x["ufboot"]) for x in attempts],
            [
                (4, 1000),
                (4, 2000),
                (3, 2000),
                (5, 2000),
                (2, 2000),
                (6, 2000),
                (7, 2000),
                (8, 2000),
                (9, 2000),
                (10, 2000),
            ],
        )
        self.assertIs(chosen, attempts[1])
        choice, tried = choose(
            lambda g, b: dict(search(g, b), convergence="converged" if g == 5 else "not_converged")
        )
        self.assertEqual(len(tried), 4)
        self.assertEqual(choice["gamma"], 5)
        self.assertEqual(len(choose(lambda g, b: {"convergence": "no_internal_branch"})[1]), 1)
        with self.assertRaises(ValueError):
            choose(lambda g, b: {"convergence": "process_error"})

    def test_exact_majority_and_ref_reorientation(self):
        tips = {"H00001": 1, "H00002": 3, "H00003": 1}
        major = "(REF,H00003,(H00001,H00002));\n"
        minor = "(REF,H00001,(H00002,H00003));\n"
        con = orient(read_tree("(H00001,H00002,(H00003,REF)50);"), tips, "consensus50")
        ml = orient(read_tree("(REF:0.04,H00003:0.3,(H00001:0.2,H00002:0.2)85/50:0.1);"), tips, "polytomy")
        with tempfile.TemporaryDirectory() as d:
            path = Path(d) / "bootstrap"
            path.write_text(major * 500 + minor * 500)
            with self.assertRaisesRegex(ValueError, "strict-majority"):
                exact_support(path, tips, 1000, {"consensus50": con})
            star = orient(read_tree("(REF,H00001,H00002,H00003);"), tips, "consensus50")
            exact_support(path, tips, 1000, {"consensus50": star})
            path.write_text(major * 501 + minor * 499)
            with self.assertRaisesRegex(ValueError, "strict-majority"):
                exact_support(path, tips, 1000, {"consensus50": star})
            exact_support(path, tips, 1000, {"polytomy": ml, "consensus50": con})
            self.assertIn("85/50.1", ml.newick())
            n = next(iter(splits(con).values()))
            self.assertEqual((n.hits, n.pct, n.cells, n.partner), (501, 50.1, 4, "M001"))
            fit = orient(
                read_tree("(REF:0.06,H00003:0.1,(H00001:0.3,H00002:0.4)50:0.2);"), tips, "consensus50_ml"
            )
            attach_lengths(con, fit)
            self.assertEqual(con.children[0].length, 0.03)
            self.assertEqual(n.length, 0.2)
            self.assertNotIn(":", con.newick(topology=True))
            self.assertIn("50.1", con.newick(ultra=True))
            with self.assertRaisesRegex(ValueError, "topology"):
                attach_lengths(star, fit)


class Integration(unittest.TestCase):
    @unittest.skipUnless(
        shutil.which(os.getenv("IQTREE", "iqtree3")) and shutil.which("node"), "Needs IQTREE and Node"
    )
    def test_modes_resume_and_damage(self):
        with tempfile.TemporaryDirectory() as d, redirect_stdout(io.StringIO()):
            root = Path(d)
            path = fixture(root)
            cfg = json.loads(path.read_text())
            cfg.update(iqtree=os.getenv("IQTREE", "iqtree3"), barcodes=["HMF9"], thresholds=[1], workers=1)
            dump(path, cfg)
            run(path, dry_run=True)
            self.assertFalse((root / "out").exists())
            for mode in ["both", "consensus50", "polytomy"]:
                out = root / mode
                dump(path, dict(cfg, output_dir=mode))
                run(path, override=None if mode == "polytomy" else mode)
                run_info = json.loads((out / "run_manifest.json").read_text())
                self.assertEqual(run_info["status"], "complete")
                self.assertEqual(run_info["counts"]["trees"], 2 if mode == "both" else 1)
                self.assertEqual(run_info["built_cells"], 7)
                self.assertEqual((out / "tables/comparison.tsv").exists(), mode == "both")
                self.assertEqual((out / "tables/consensus50_ml.tsv").exists(), mode != "polytomy")
                with ZipFile(out / "offline.zip") as z:
                    self.assertIsNone(z.testzip())
                    self.assertIn("results.html", z.namelist())
                    self.assertIn("phylogeny.xlsx", z.namelist())
            prefix = next((out / "trees").glob("*/g4_b1000/run.treefile"))
            checksum = sha(prefix)
            run(path, resume=True)
            self.assertGreaterEqual(json.loads((out / "run_manifest.json").read_text())["reused_stages"], 1)
            prefix.write_text("invalid")
            run(path, resume=True)
            self.assertEqual(sha(prefix), checksum)
            dump(path, dict(cfg, output_dir=mode, seed=91))
            with self.assertRaisesRegex(ValueError, "Changed input"):
                run(path, resume=True)


if __name__ == "__main__":
    unittest.main()
