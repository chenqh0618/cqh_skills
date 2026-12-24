"""Sample-local cell identification with a UMI boundary for each eligible window."""
from collections import defaultdict
from itertools import combinations

from barcode_core import reverse_complement


MATCH_FIELDS = ("cell_match_grade", "cell_match_type", "cell_match_lengths")
EDIT_NAMES = {-1: "deletion", 0: "substitution", 1: "insertion"}


def valid_annotations(cfg):
    """Allowed (grade, edit list, length list) tuples in the exported TSVs."""
    n = cfg["layout"]["cell_length"]
    allowed = {("1", "exact", str(n))}
    if cfg.get("cell_rescue_max_edits", 1) == 0:
        return allowed
    for size in range(1, len(EDIT_NAMES) + 1):
        for offsets in combinations(EDIT_NAMES, size):
            allowed.add(("2", ",".join(EDIT_NAMES[d] for d in offsets),
                         ",".join(str(n + d) for d in offsets)))
    return allowed


def _drop_one(word):
    """Omit duplicate products of removing different bases in the same run."""
    for pos, base in enumerate(word):
        if not pos or base != word[pos - 1]:
            yield word[:pos] + word[pos + 1:]


def _one_substitution(a, b):
    seen = False
    for x, y in zip(a, b):
        if x != y:
            if seen:
                return False
            seen = True
    return seen


class _SampleIndex:
    def __init__(self, barcodes, cut):
        self.cut = cut
        self.known = set(barcodes)
        self.left = defaultdict(list)
        self.right = defaultdict(list)
        self.short = {}
        for cell in barcodes:
            self.left[cell[:cut]].append(cell)
            self.right[cell[cut:]].append(cell)
            # Keep collisions. Multiple whitelist cells can yield the same shorter word.
            entry = (cell,)
            for word in _drop_one(cell):
                prior = self.short.get(word)
                self.short[word] = prior + entry if prior else entry

    def substitutions(self, word):
        # For equal lengths and exactly one replacement, exactly one half is intact.
        for group in (self.left.get(word[:self.cut], ()), self.right.get(word[self.cut:], ())):
            for cell in group:
                if _one_substitution(cell, word):
                    yield cell


class CellMatcher:
    """One set of indices per library. Barcodes are compared in whitelist orientation."""

    def __init__(self, layout, whitelist, max_edits=1):
        if type(max_edits) is not int or max_edits not in (0, 1):
            raise ValueError("cell_rescue_max_edits must be 0 or 1")
        self.max_edits = max_edits
        self.clen = layout["cell_length"]
        self.ulen = layout["umi_length"]
        self.rev = layout["cell_orientation"] == "reverse_complement"
        self.whitelist = whitelist
        if not max_edits:
            return
        samples = defaultdict(list)
        for sample, word in whitelist:
            samples[sample].append(word)
        self.index = {s: _SampleIndex(words, self.clen // 2) for s, words in samples.items()}

    def _window(self, sequence, start, length):
        """Extract one complete ACGT window ending immediately before the adapter."""
        left = start - length - self.ulen
        if left < 0:
            return None
        region = sequence[left:start]
        if set(region) - set("ACGT"):
            return None
        raw = region[self.ulen:]
        return (reverse_complement(raw) if self.rev else raw, raw, region[:self.ulen])

    def match(self, sequence, start, sample):
        """Exact first, then resolve all eligible one-edit windows jointly."""
        if not 0 <= start <= len(sequence):
            raise ValueError("Tail start outside read")
        if start < self.clen - self.max_edits + self.ulen:
            return None, "short_barcode_region"
        nominal = self._window(sequence, start, self.clen)
        if nominal is not None:
            barcode, raw, umi = nominal
            cell = self.whitelist.get((sample, barcode))
            if cell is not None:
                return {**cell, "cell_barcode_raw": raw, "umi": umi, "cell_match_grade": 1,
                        "cell_match_type": "exact", "cell_match_lengths": str(self.clen)}, "matched"

        if not self.max_edits:
            return None, "not_in_sample_whitelist" if nominal else "ambiguous_barcode_or_umi"

        # All windows share their right edge. Only an invalid shortest window
        # makes every length invalid. A missing/invalid nominal UMI can still
        # leave a complete deletion window.
        short = self._window(sequence, start, self.clen - 1)
        if short is None:
            return None, "ambiguous_barcode_or_umi"
        long = self._window(sequence, start, self.clen + 1)
        idx = self.index[sample]
        solutions = []
        for offset, window in ((-1, short), (0, nominal), (1, long)):
            if window is None:
                continue
            word, raw, umi = window
            if offset == -1:
                candidates = idx.short.get(word, ())
            elif offset == 0:
                candidates = idx.substitutions(word)
            else:
                candidates = (b for b in _drop_one(word) if b in idx.known)
            for barcode in candidates:
                if solutions and solutions[0][0] != barcode:
                    return None, "ambiguous_cell_barcode"
                solutions.append((barcode, umi, raw, EDIT_NAMES[offset]))

        if not solutions:
            return None, "not_in_sample_whitelist"
        barcodes, umis, windows, edits = zip(*solutions)
        if len(set(umis)) > 1:
            return None, "ambiguous_umi"
        return {
            **self.whitelist[sample, barcodes[0]],
            "cell_barcode_raw": ",".join(windows),
            "umi": umis[0],
            "cell_match_grade": 2,
            "cell_match_type": ",".join(edits),
            "cell_match_lengths": ",".join(str(len(raw)) for raw in windows),
        }, "matched"


def check_edit_distance(row, layout, max_edits):
    """Verify every reported alignment of the physical barcode, independent of the index."""
    expected = row["cell_barcode"]
    distance = int(row["cell_match_grade"]) - 1
    if not 0 <= distance <= max_edits or len(expected) != layout["cell_length"]:
        raise ValueError("Invalid barcode grade or length")
    for raw, kind, length in zip(row["cell_barcode_raw"].split(","), row["cell_match_type"].split(","),
                                 row["cell_match_lengths"].split(","), strict=True):
        word = reverse_complement(raw) if layout["cell_orientation"] == "reverse_complement" else raw
        offset = len(word)-len(expected)
        if len(word) != int(length) or abs(offset) > distance:
            raise ValueError("Inconsistent observed barcode window")
        if not distance:
            valid = kind == "exact" and expected == word
        elif not offset:
            valid = kind == "substitution" and sum(x != y for x, y in zip(word, expected)) == 1
        else:
            short, long = sorted((word, expected), key=len)
            cut = next((i for i,(a,b) in enumerate(zip(short, long)) if a != b), len(short))
            valid = kind == EDIT_NAMES[offset] and short[cut:] == long[cut+1:]
        if not valid:
            raise ValueError(f"Cell barcode exceeds or contradicts the reported edit: {row.get('read_key')}")
    return distance
