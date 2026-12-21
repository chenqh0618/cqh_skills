"""Physical A/C/G/T evidence, independent of projection and haplotype selection."""
from fractions import Fraction
from functools import lru_cache
import zlib

DNA = "ACGT"


@lru_cache(maxsize=256)
def ratio(value):
    f = Fraction(str(value))
    return f.numerator, f.denominator


def minimum(n, fraction):
    a, b = ratio(fraction)
    return (n * a + b - 1) // b


def passes(support, total, fraction):
    a, b = ratio(fraction)
    return support * b >= total * a


def secondary_minimum(n, p):
    return max(p["secondary_reads"], minimum(n, p["secondary_frac"]))


def bits(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1
        mask ^= bit


def span(lo, hi):
    return (1 << hi) - (1 << lo)


class Depth:
    """Bit-sliced counts over all positions, including arbitrarily deep UMIs."""
    __slots__ = ("planes", "any")

    def __init__(self):
        self.planes = []
        self.any = 0

    def add(self, mask, i=0):
        self.any |= mask
        while mask:
            while i >= len(self.planes):
                self.planes.append(0)
            self.planes[i], mask = self.planes[i] ^ mask, self.planes[i] & mask
            i += 1

    def merge(self, other):
        for j, plane in enumerate(other.planes):
            self.add(plane, j)

    def at(self, i):
        return sum(((plane >> i) & 1) << j for j, plane in enumerate(self.planes))

    def at_least(self, n):
        if n < 1:
            raise ValueError("Depth threshold must be positive")
        if n > (1 << len(self.planes)) - 1:
            return 0
        result = self.any
        for j, plane in enumerate(self.planes):
            if (n >> j) & 1:
                result &= plane
            else:
                result |= plane
        return result


@lru_cache(maxsize=94)
def quality_map(min_bq):
    return bytes(48 if q == 0 else 49 if min_bq < q <= 94 else 88 for q in range(256))


def checked_quality(ref, key, blob, measured):
    """Intersect with the interval, as exported qualities use full coordinates."""
    if not isinstance(blob, bytes) or not blob:
        raise ValueError(f"Missing aligned quality: {key}")
    try:
        q = zlib.decompress(blob)
        if len(q) != len(ref.seq):
            raise ValueError
        qmask = int(q[ref.start:ref.stop][::-1].translate(quality_map(ref.min_bq)), 2)
        if (qmask << ref.start) != measured:
            raise ValueError
    except (zlib.error, ValueError) as exc:
        raise ValueError(f"Invalid aligned quality, depth or deletion span: {key}") from exc
    return q


def allele_masks(ref, events, measured):
    masks = list(ref.masks)
    for i, a, b in events:
        bit = 1 << i
        masks[DNA.index(a)] &= ~bit
        masks[DNA.index(b)] |= bit
    return tuple(m & measured for m in masks)


def projected(ref, masks):
    """Two-bit-set representation for the directional channel only."""
    a, c, g, t = masks
    alt = (a & ref.masks[2]) | (t & ref.masks[1])
    return alt | sum(a & b for a, b in zip(masks, ref.masks)), alt


def counts_at(depths, i):
    return [d.at(i) for d in depths]


CAP = bytes(max(0, min(40, i - 1)) for i in range(256))


def competing_weights(reads, ref, mixed, rescue, exact):
    """Sum all four base qualities. Use packed lanes for very deep families."""
    weights = {i: [0] * 4 for i in bits(mixed)}
    if len(weights) < 32:
        for r in reads:
            factor = rescue if r.grade == 2 else exact
            for j, mask in enumerate(r.bases):
                for i in bits(mask & mixed):
                    weights[i][j] += CAP[r.q[i]] * factor
        return weights
    # Sum measured quality across all coordinates in parallel. Track only
    # mismatches individually and recover measured REF weight by subtraction.
    packed = [0, 0]
    for r in reads:
        buf = bytearray(8 * len(r.q))
        buf[::8] = r.q.translate(CAP)
        packed[r.grade - 1] += int.from_bytes(buf, "little")
        factor = rescue if r.grade == 2 else exact
        for j, mask in enumerate(r.bases):
            for i in bits(mask & mixed & ~ref.masks[j]):
                weights[i][j] += CAP[r.q[i]] * factor
    for i, w in weights.items():
        x, y = ((v >> (64 * i)) & ((1 << 64) - 1) for v in packed)
        w[DNA.index(ref.seq[i])] = exact * x + rescue * y - sum(w)
    return weights


class Molecule:
    """One site-local vote per UMI. Count and quality must agree at mixed sites.

    Read counts by nucleotide stay available even when the site abstains.
    A complete haplotype can never be constructed from these site votes alone.
    """
    __slots__ = ("counts", "seen", "mixed", "discordant", "trusted_reads", "unknown",
                 "short", "core", "twice", "calls", "blocked", "valid", "direct",
                 "alt", "near", "near_anchor", "near_depth")

    def __init__(self):
        self.counts = [Depth() for _ in DNA]
        self.seen = self.mixed = self.discordant = 0
        self.trusted_reads = self.unknown = self.short = 0
        self.core = [0] * 4
        self.twice = [0] * 4
        self.near = self.near_anchor = ""
        self.near_depth = 0

    def add(self, r):
        self.unknown += r.tag_length is None
        self.short += r.tag_length is not None and 4 <= r.tag_length <= 6
        self.trusted_reads += r.trusted
        for j, mask in enumerate(r.bases):
            d = self.counts[j]
            self.mixed |= mask & self.seen & ~d.any
            self.seen |= mask
            d.add(mask)
            if r.trusted:
                clean = mask & ~r.indel
                self.twice[j] |= self.core[j] & clean
                self.core[j] |= clean

    def finish(self, reads, ref, p):
        calls = [d.any & ~self.mixed for d in self.counts]
        self.blocked = 0
        if self.mixed:
            # Use integer weights throughout, including at non-default boundaries.
            a, b = ratio(p["rescued_weight"])
            weights = competing_weights(reads, ref, self.mixed, a, b)
            for i, w in weights.items():
                bit = 1 << i
                ns = counts_at(self.counts, i)
                n, total = sum(ns), sum(w)
                winner = max(range(4), key=w.__getitem__)
                competing = n - ns[winner]
                if competing >= secondary_minimum(n, p):
                    self.discordant |= bit
                elif (passes(w[winner], total, p["min_base_frac"])
                      and passes(ns[winner], n, p["min_base_frac"])):
                    calls[winner] |= bit
                # A site with substantial off-axis evidence must abstain even
                # when the offending reads do not enter the winning cluster.
                axis = ref.axis[i]
                if (not passes(sum(ns[j] for j in axis), n, p["min_base_frac"]) or
                        not passes(sum(w[j] for j in axis), total, p["min_base_frac"])):
                    self.blocked |= bit
        self.calls = tuple(calls)
        self.valid = sum(calls)
        self.direct, self.alt = projected(ref, calls)
        self.blocked |= self.valid & ~self.direct
        self.core = sum(c & m for c, m in zip(calls, self.core))
        self.twice = sum(c & m for c, m in zip(calls, self.twice))
        return self


def flag_neighbors(umis):
    """Flag singletons next to a deep same-cell exact UMI. Never merge identities."""
    singles = {u.key: u.molecule for u in umis if u.tally.n == 1}
    if not singles:
        return
    for u in umis:
        mol = u.molecule
        if mol.trusted_reads < 3:
            continue
        word = u.key
        for base in DNA:
            for j, letter in enumerate(word):
                if base != letter:
                    _flag(singles.get(word[:j] + base + word[j + 1:]), word, mol.trusted_reads, "hamming1")
            if len(word) > 1:
                for neighbor in (word[1:] + base, base + word[:-1]):
                    _flag(singles.get(neighbor), word, mol.trusted_reads, "shift1")


def _flag(mol, word, depth, kind):
    if mol is None:
        return
    if mol.near and mol.near != kind:
        mol.near = "both"
    else:
        mol.near = kind
    if depth > mol.near_depth or (depth == mol.near_depth and word < mol.near_anchor):
        mol.near_anchor, mol.near_depth = word, depth


class CellBases:
    """Counts at a locus are over all observed UMIs, not just whole-pattern winners."""

    def __init__(self, umis, ref, p):
        self.reads, self.calls, self.clean, self.core, self.twice = (
            [Depth() for _ in DNA] for _ in range(5))
        self.seen, self.mixed, self.discordant, self.singletons = (Depth() for _ in range(4))
        self.near = 0
        self.trusted_reads = self.unknown = self.short = 0
        for u in umis:
            m = u.molecule
            self.seen.add(m.seen)
            self.mixed.add(m.mixed)
            self.discordant.add(m.discordant)
            self.trusted_reads += m.trusted_reads
            self.unknown += m.unknown
            self.short += m.short
            self.near += bool(m.near)
            if u.tally.n == 1:
                self.singletons.add(m.valid)
            for j, mask in enumerate(m.calls):
                self.reads[j].merge(m.counts[j])
                self.calls[j].add(mask)
                if not m.near:
                    self.clean[j].add(mask)
                    self.core[j].add(mask & m.core)
                    self.twice[j].add(mask & m.twice)
        # Scalar comparisons are needed only where alleles compete or UMIs abstained.
        minimum_umis = p["min_cell_umis"]
        observed = [d.at_least(minimum_umis) for d in self.calls]
        different = 0
        for i, d in enumerate(self.reads):
            different |= d.any & ~ref.masks[i]
        self.different = different
        self.blocked = self.multiple = 0
        for i in bits(different):
            bit = 1 << i
            ns = counts_at(self.calls, i)
            total = self.seen.at(i)
            if sum(n >= minimum_umis for n in ns) > 1:
                self.multiple |= bit
            for j in range(4):
                if self.multiple & bit or not passes(ns[j], total, p["min_base_frac"]):
                    observed[j] &= ~bit
            axis = ref.axis[i]
            if any(self.reads[j].any & bit for j in range(4) if j not in axis):
                if not passes(sum(ns[j] for j in axis), total, p["min_base_frac"]):
                    self.blocked |= bit
        self.observed = tuple(observed)
