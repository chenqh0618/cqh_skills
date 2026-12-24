"""Reference-length, strand-normalized base observations and exact read / UMI / cell counts."""
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import zip_longest


DNA = "ACGT"
BASE_TABLES = [bytes(49 if value == ord(b) else 48 for value in range(256)) for b in DNA]
VALID_TABLE = bytes(49 if value in b"ACGT" else 48 for value in range(256))


def trim_cutoff(sizes, fraction):
    """Exclude sizes >= cutoff. A tied size crossing the budget stays intact."""
    histogram = Counter(sizes)
    limit = int(histogram.total() * Fraction(str(fraction)))
    removed = 0
    cutoff = max(histogram, default=0) + 1
    for size, count in sorted(histogram.items(), reverse=True):
        if removed + count > limit:
            break
        removed += count
        cutoff = size
    return cutoff, limit


class Projector:
    """Project actual bases via CIGAR. Bit L-1 is reference position 1."""
    def __init__(self, reference, min_q):
        self.length = len(reference)
        self.min_q = min_q
        self.valid = int(reference.encode().translate(VALID_TABLE), 2)
        self.qtable = bytes(255 if min_q <= q <= 93 else 0 for q in range(256))
        self.insertions = Counter()
        self.deletions = Counter()

    def project(self, read, count_indels):
        seq, qual = read.query_sequence.encode(), bytes(read.query_qualities)
        # A single byte-wise AND masks weak bases before moving any alignment blocks.
        masked = (int.from_bytes(seq, "little") & int.from_bytes(qual.translate(self.qtable), "little"))
        bases = masked.to_bytes(len(seq), "little")
        projected = bytearray(self.length)
        q, r = 0, read.reference_start
        ins, dels = [], []
        for op, length in read.cigartuples:
            if op in (0, 7, 8):  # M, =, X
                projected[r:r+length] = bases[q:q+length]
                q += length
                r += length
            elif op == 1:
                if count_indels and r and not set(seq[q:q+length]) - set(b"ACGT") and (
                        sum(qual[q:q+length]) >= self.min_q * length):
                    ins.append(r)  # preceding base, one-based
                q += length
            elif op == 2:
                if count_indels and r:
                    dels.append((r, length))
                r += length
            elif op == 3:
                r += length
            elif op == 4:
                q += length
            elif op != 6:
                raise ValueError(f"Unsupported CIGAR operation {op} or hard clip at {read.query_name}")
        if r != read.reference_end or r > self.length or q != len(seq) or len(projected) != self.length:
            raise ValueError(f"Invalid CIGAR projection at {read.query_name}")
        masks = tuple(int(projected.translate(t), 2) & self.valid for t in BASE_TABLES)
        observed = masks[0] | masks[1] | masks[2] | masks[3]
        for anchor in set(ins):
            if observed & (1 << (self.length - anchor)):
                self.insertions[anchor] += 1
        for anchor, length in dels:
            if observed & (1 << (self.length - anchor)):
                self.deletions.update(range(anchor + 1, anchor + length + 1))
        return observed, masks


def add(planes, mask):
    """Add one to every selected position in parallel, using binary carry planes."""
    index = 0
    while mask:
        if index == len(planes):
            planes.append(mask)
            break
        planes[index], mask = planes[index] ^ mask, planes[index] & mask
        index += 1


def greater(left, right):
    """Bit mask of positions with left > right. Later, higher bits override lower bits."""
    result = 0
    for a, b in zip_longest(left, right, fillvalue=0):
        result = (result & ~(a ^ b)) | (a & ~b)
    return result


def decode(planes, length):
    values = [0] * length
    for bit, mask in enumerate(planes):
        for i, digit in enumerate(format(mask, f"0{length}b")):
            if digit == "1":
                values[i] += 1 << bit
    return values


def empty_counts():
    return [[] for _ in range(4)]


class Counts:
    """One read is one observation. Group votes are only a secondary sensitivity check."""
    def __init__(self):
        self.retained = 0
        self.reads = empty_counts()
        self.umi_depth = []
        self.umi_support = empty_counts()
        self.umi_votes = empty_counts()
        self.cell_masks = defaultdict(lambda: [0] * 4)
        self.pending = {}

    def observe(self, group, size, observed, masks):
        self.retained += 1
        for counts, mask in zip(self.reads, masks):
            add(counts, mask)
        cell = self.cell_masks[group[0]]
        for i, mask in enumerate(masks):
            cell[i] |= mask
        if size == 1:
            support = votes = masks
        else:
            if group not in self.pending:
                self.pending[group] = [size, [], empty_counts(), [0] * 4]
            current = self.pending[group]
            current[0] -= 1
            _, depth, bases, support = current
            add(depth, observed)
            for i, mask in enumerate(masks):
                add(bases[i], mask)
                support[i] |= mask
            if current[0]:
                return
            del self.pending[group]
            observed = support[0] | support[1] | support[2] | support[3]
            # A left shift of the count is multiplication by two.
            votes = [greater([0] + base, depth) for base in bases]
        add(self.umi_depth, observed)
        for i in range(4):
            add(self.umi_support[i], support[i])
            add(self.umi_votes[i], votes[i])

    def columns(self, length):
        if self.pending:
            raise ValueError("Unfinished UMI groups in reference estimation")
        cells, cell_depth = empty_counts(), []
        for masks in self.cell_masks.values():
            add(cell_depth, masks[0] | masks[1] | masks[2] | masks[3])
            for counts, mask in zip(cells, masks):
                add(counts, mask)
        yield "callable_umis", decode(self.umi_depth, length)
        yield "callable_cells", decode(cell_depth, length)
        for prefix, planes in (("reads", self.reads), ("umi_support", self.umi_support),
                               ("umi_votes", self.umi_votes), ("cell_support", cells)):
            for base, data in zip(DNA, planes):
                yield prefix + "_" + base, decode(data, length)
