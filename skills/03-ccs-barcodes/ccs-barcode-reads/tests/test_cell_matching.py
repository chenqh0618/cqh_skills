"""Cell barcode identity, grade and UMI boundary tests without external tools."""
from contextlib import closing
from itertools import product
import sqlite3
import tempfile
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from barcode_core import reverse_complement
from cell_matching import CellMatcher, valid_annotations
from settings import DEFAULTS
from matching import HIT_FIELDS, index_tails, match_cell


CELL = "ACCCTCACAGGTGTTT"
UMI = "TGGTGCACACCT"
LAYOUT = DEFAULTS["layout"]


def whitelist(*keys):
    return {(s, b): dict(sample=s, cell_barcode=b, cell_id=b+"-1", cell_key=s+"_"+b)
            for s, b in keys}


def observed(cb, umi=UMI, prefix="AAAA"):
    return prefix + umi + reverse_complement(cb)


def identify(window, wl, sample="A"):
    return CellMatcher(LAYOUT, wl).match(window, len(window), sample)


class CellMatching(unittest.TestCase):
    def setUp(self):
        self.wl = whitelist(("A", CELL), ("B", "T"*16))

    def test_exact_priority_and_scope(self):
        nearby = "C" + CELL[1:]
        wl = whitelist(("A", nearby), ("A", CELL), ("B", nearby))
        hit, reason = identify(observed(CELL), wl)
        self.assertEqual((reason, hit["cell_id"], hit["umi"]), ("matched", CELL+"-1", UMI))
        self.assertEqual((hit["cell_match_grade"], hit["cell_match_type"], hit["cell_match_lengths"]),
                         (1, "exact", "16"))
        hit, _ = identify(observed(CELL), wl, "B")
        self.assertEqual((hit["cell_key"],hit["cell_match_grade"]), ("B_"+nearby, 2))
        self.assertEqual(identify(observed(CELL), self.wl, "B"), (None, "not_in_sample_whitelist"))

    def test_three_edits_and_shifted_umi(self):
        for edit, word in [("deletion", CELL[:5]+CELL[6:]),
                           ("substitution", CELL[:5]+"A"+CELL[6:]),
                           ("insertion", CELL[:5]+"A"+CELL[5:]),
                           ("deletion", CELL[1:]), ("insertion", "C"+CELL)]:
            with self.subTest(edit=edit, word=word):
                hit, reason = identify(observed(word), self.wl)
                self.assertEqual(reason,"matched")
                self.assertEqual((hit["cell_match_grade"], hit["cell_match_type"], hit["cell_match_lengths"]),
                                 (2, edit, str(len(word))))
                self.assertEqual((hit["cell_barcode"], hit["cell_barcode_raw"], hit["umi"]),
                                 (CELL, reverse_complement(word), UMI))

    def test_homopolymer_and_equal_umi_multiple_lengths(self):
        # Removing any one of the three Cs gives the same 15-mer.
        hit, _ = identify(observed(CELL[:1]+CELL[2:]), self.wl)
        self.assertEqual(hit["cell_match_type"], "deletion")
        window = observed(CELL[:-1]+"C", "G"*12)
        hit, reason = identify(window, self.wl)
        self.assertEqual((reason,hit["cell_match_grade"],hit["umi"]),("matched",2,"G"*12))
        self.assertEqual(hit["cell_match_type"], "deletion,substitution")
        self.assertEqual(hit["cell_match_lengths"], "15,16")
        self.assertEqual(hit["cell_barcode_raw"], window[-15:]+","+window[-16:])

    def test_reject_conflicting_cells_and_umis(self):
        # Two replacement candidates, then a deletion and a replacement in different cells.
        wl = whitelist(("A", CELL), ("A", "G"+CELL[1:]))
        self.assertEqual(identify(observed("C"+CELL[1:]),wl), (None,"ambiguous_cell_barcode"))
        short = CELL[:5]+CELL[6:]
        b = "C"+short[1:]+reverse_complement(UMI[-1])
        for pair in ((CELL,b),(b,CELL)):
            wl = whitelist(*(("A", word) for word in pair))
            self.assertEqual(identify(observed(short),wl), (None,"ambiguous_cell_barcode"))
        self.assertEqual(identify(observed(CELL[:-1]+"A"),self.wl), (None,"ambiguous_umi"))
        # E47: 15 and 17 bases identify the same cell but give two different UMIs.
        wl = whitelist(("A", "GTCACTCAGGACAGCT"))
        self.assertEqual(identify("CAAGCAAAGCCGAGACTGTCCTGAGTGAC",wl), (None,"ambiguous_umi"))

    def test_windows_have_independent_length_and_base_checks(self):
        short = observed(CELL[1:], prefix="")
        self.assertEqual(len(short), 27)
        self.assertEqual(identify(short[1:], self.wl), (None, "short_barcode_region"))
        # Invalid extra bases outside the 15 bp barcode and its UMI cannot veto it.
        for prefix in ("", "N", "NN", "A"):
            hit, why = identify(prefix + short, self.wl)
            self.assertEqual((why, hit["cell_match_type"], hit["umi"]), ("matched", "deletion", UMI))
        self.assertEqual(identify("N" + short[1:], self.wl), (None, "ambiguous_barcode_or_umi"))
        self.assertEqual(identify(observed("N"+CELL[1:]), self.wl), (None, "ambiguous_barcode_or_umi"))
        nominal = observed(CELL, prefix="")
        self.assertEqual(identify("N" + nominal, self.wl)[0]["cell_match_grade"], 1)
        ins = observed(CELL[:5]+"A"+CELL[5:], prefix="")
        self.assertEqual(identify(ins[1:], self.wl), (None, "not_in_sample_whitelist"))
        self.assertEqual(identify("N"+ins[1:], self.wl), (None, "not_in_sample_whitelist"))
        self.assertEqual(identify(ins, self.wl)[0]["umi"], UMI)

    def test_real_short_deletion(self):
        wl = whitelist(("m2cs2", "TTGAACGCATAATCGC"))
        hit, reason = identify("TGCGTTGACCTGCGATTATGCGTTCAA", wl, "m2cs2")
        self.assertEqual((reason, hit["cell_match_grade"], hit["cell_match_lengths"], hit["umi"]),
                         ("matched", 2, "15", "TGCGTTGACCTG"))

    def test_tail_index_keeps_only_distinct_qualified_spans(self):
        word = observed(CELL[1:], prefix="")
        seq = word + LAYOUT["tail_adapter"]
        matcher = CellMatcher(LAYOUT, self.wl)
        with tempfile.TemporaryDirectory() as temp, closing(sqlite3.connect(":memory:")) as db:
            path = Path(temp) / "tails.tsv"
            with path.open("w") as f:
                f.write("\t".join(HIT_FIELDS) + "\n")
                for name, strand, score, end in (("weak", "+", 4.99, 60), ("negative", "-", 60, 60),
                                                  ("hit", "+", 5, 60), ("hit", "+", 30, 60),
                                                  ("many", "+", 5, 60), ("many", "+", 5, 59),
                                                  ("invalid", "+", 5, 61)):
                    f.write(f"{name}\t27\t{end}\tq0\t0\t33\t{strand}\t{score}\t1\t1\t1\t1\n")
            index_tails(db, path, 5)
            for name in ("absent", "weak", "negative"):
                self.assertEqual(match_cell(db, matcher, name, seq, "A"), (None, "no_tail_adapter"))
            self.assertEqual(match_cell(db, matcher, "hit", seq, "A")[1], "matched")
            self.assertEqual(match_cell(db, matcher, "many", seq, "A"), (None, "multiple_tail_adapters"))
            with self.assertRaisesRegex(ValueError, "coordinates"):
                match_cell(db, matcher, "invalid", seq, "A")

    def test_small_layout_exhaustive_against_direct_search(self):
        # Independent reference on a tiny alphabet, including missing/ambiguous flanks.
        known = ("AACA", "ACCC", "CCAA", "CACG", "CGTA")
        wl = whitelist(*(("A", word) for word in known))
        for orientation in ("forward", "reverse_complement"):
            layout = {**LAYOUT, "cell_orientation": orientation, "cell_length": 4, "umi_length": 2}
            matcher = CellMatcher(layout, wl)
            allowed = valid_annotations(dict(layout=layout))
            orient = reverse_complement if orientation == "reverse_complement" else str
            for n in (4, 5, 6, 7):
                for bases in product("ACGN", repeat=n):
                    w = "".join(bases)
                    hit, why = matcher.match(w, n, "A")
                    valid = {size: orient(w[-size:]) for size in (3, 4, 5)
                             if n >= size+2 and "N" not in w[-size-2:]}
                    if not valid:
                        reason = "short_barcode_region" if n < 5 else "ambiguous_barcode_or_umi"
                        self.assertEqual((hit, why), (None, reason), w)
                        continue
                    if valid.get(4) in known:
                        self.assertEqual((hit["cell_barcode"], hit["umi"], hit["cell_match_grade"]),
                                         (valid[4], w[-6:-4], 1))
                        continue
                    expected = set()
                    for cell in known:
                        if 4 in valid and sum(a != b for a, b in zip(cell, valid[4])) == 1:
                            expected.add((4, cell))
                        if 3 in valid and any(cell[:j]+cell[j+1:] == valid[3] for j in range(4)):
                            expected.add((3, cell))
                        if 5 in valid and any(valid[5][:j]+valid[5][j+1:] == cell for j in range(5)):
                            expected.add((5, cell))
                    cells = {c for _, c in expected}
                    umis = {w[-size-2:-size] for size, _ in expected}
                    if len(cells) == len(umis) == 1:
                        self.assertEqual((hit["cell_barcode"], hit["umi"], hit["cell_match_grade"]),
                                         (cells.pop(), umis.pop(), 2))
                        self.assertEqual(hit["cell_match_lengths"], ",".join(str(k) for k, _ in sorted(expected)))
                        self.assertIn(("2", hit["cell_match_type"], hit["cell_match_lengths"]), allowed)
                    else:
                        reason = ("not_in_sample_whitelist" if not cells else
                                  "ambiguous_cell_barcode" if len(cells) > 1 else "ambiguous_umi")
                        self.assertEqual((hit, why), (None, reason), w)


if __name__ == "__main__":
    unittest.main()
