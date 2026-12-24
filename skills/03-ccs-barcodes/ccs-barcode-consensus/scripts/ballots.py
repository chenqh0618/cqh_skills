"""Bit i represents 1-based reference position i+1. No measured base is imputed."""
from array import array
from collections import Counter
from dataclasses import dataclass
from fractions import Fraction
from functools import lru_cache
from itertools import zip_longest
import sys

DNA = "ACGT"
ZERO = (0, 0, 0, 0)
BASE_MAP = [bytes(49 if j == ord(base) else 48 for j in range(256)) for base in DNA]


def bits(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1
        mask ^= bit


def span(start, end):
    return (1 << end) - (1 << start)


def positions(mask):
    return ",".join(str(i + 1) for i in bits(mask))


def masks(sequence):
    # int(...,2) consumes most significant bit first.
    data = sequence[::-1]
    return tuple(int(data.translate(table), 2) for table in BASE_MAP)


@lru_cache(maxsize=32)
def fraction(value):
    return Fraction(str(value))


def minimum(n, proportion):
    f = fraction(proportion)
    return (n * f.numerator + f.denominator - 1) // f.denominator


def greater(left, right):
    result = 0
    for a, b in zip_longest(left, right, fillvalue=0):
        result = (result & ~(a ^ b)) | (a & ~b)
    return result


class Depth:
    """Binary planes, one bit per site per plane, independent of read depth."""
    __slots__ = ("planes", "seen")

    def __init__(self):
        self.planes = []
        self.seen = 0

    def add(self, mask, j=0):
        self.seen |= mask
        while mask:
            while j >= len(self.planes):
                self.planes.append(0)
            self.planes[j], mask = self.planes[j] ^ mask, self.planes[j] & mask
            j += 1

    def merge(self, other, selected=-1):
        for j, mask in enumerate(other.planes):
            self.add(mask & selected, j)

    def at(self, i):
        return sum(((p >> i) & 1) << j for j, p in enumerate(self.planes))

    def at_least(self, n):
        if n < 1:
            raise ValueError("Expected positive threshold")
        if n.bit_length() > len(self.planes):
            return 0
        keep = self.seen
        for j, plane in enumerate(self.planes):
            if n >> j & 1:
                keep &= plane
            else:
                keep |= plane
        return keep

    def values(self, length):
        if not self.planes:
            return bytes(length)
        # Expand plane bits in C, then add in lanes wider than the maximum count.
        if len(self.planes) > 32:
            return [self.at(i) for i in range(length)]
        width = 1 if len(self.planes) <= 8 else 4
        lane = bytearray(length * width)
        packed = 0
        for j, mask in enumerate(self.planes):
            lane[::width] = format(mask, f"0{length}b")[::-1].encode().translate(BINARY)
            packed |= int.from_bytes(lane, "little") << j
        raw = packed.to_bytes(len(lane), "little")
        if width == 1:
            return raw
        result = array("I", raw)
        if sys.byteorder != "little":
            result.byteswap()
        return result


BINARY = bytes.maketrans(b"01", b"\0\1")


class Votes:
    __slots__ = ("n", "bases", "coverage")

    def __init__(self):
        self.n = 0
        self.bases = [Depth() for _ in DNA]
        self.coverage = Depth()

    def add(self, observation):
        self.n += 1
        # A UMI can support two competing events at one site but covers it once.
        a, c, g, t = observation
        self.coverage.add(a | c | g | t)
        for d, mask in zip(self.bases, observation):
            d.add(mask)

    def merge(self, other):
        self.n += other.n
        self.coverage.merge(other.coverage)
        for d, v in zip(self.bases, other.bases):
            d.merge(v)

    def call(self):
        if self.n == 1:
            return tuple(d.seen for d in self.bases)
        return tuple(greater([0] + d.planes, self.coverage.planes) for d in self.bases)


class Reference:
    def __init__(self, sequence, effective):
        if not sequence or set(sequence) - set("ACGTN"):
            raise ValueError("Expected a nonempty ACGTN reference")
        self.seq = sequence
        self.length = len(sequence)
        self.masks = masks(sequence.encode())
        if effective < 0 or effective & ~sum(self.masks):
            raise ValueError("Effective BED includes ambiguous or out-of-range sites")
        self.region = effective
        self.size = effective.bit_count()
        self.cg = (self.masks[1] | self.masks[2]) & effective
        self.sites = tuple(bits(effective))
        self.lineage = tuple(bits(self.cg))

    def alt(self, bases):
        return (bases[0] & self.masks[2]) | (bases[3] & self.masks[1])

    def snvs(self, bases):
        return sum(b & ~r for b, r in zip(bases, self.masks))

    def sequence(self, bases, keep=-1):
        known = sum(bases) & keep
        if known & ~self.region:
            raise ValueError("Attempted to call outside the effective BED")
        seq = bytearray(b"N" * self.length)
        # Long uninterrupted reference runs dominate the workload.
        rest = known
        while rest:
            start = (rest & -rest).bit_length() - 1
            nxt = rest + (1 << start)
            end = (nxt & -nxt).bit_length() - 1
            seq[start:end] = self.seq[start:end].encode()
            rest &= nxt
        for j, (mask, ref) in enumerate(zip(bases, self.masks)):
            for i in bits(mask & known & ~ref):
                seq[i] = ord(DNA[j])
        return seq.decode()

    def code(self, seq):
        return "".join("0" if seq[i] == self.seq[i] else
                       "1" if seq[i] == ("T" if self.seq[i] == "C" else "A") else "N"
                       for i in self.lineage)


@dataclass(slots=True, frozen=True)
class Observation:
    key: str
    grade: int
    bases: tuple
    indels: tuple = ()


class Unit:
    """One raw family or one disjoint subset. Directional tallies never enter physical votes."""
    __slots__ = ("umi", "index", "reads", "exact", "n_exact", "alt", "calls", "state", "indels")

    def __init__(self, umi, index=1):
        self.umi, self.index = umi, index
        self.reads = Votes()
        self.exact = [Depth() for _ in DNA]
        self.n_exact = 0
        self.alt = Depth()
        self.calls = ZERO
        self.state = (0, 0)
        self.indels = None

    def add(self, obs, ref):
        self.reads.add(obs.bases)
        if obs.indels:
            if self.indels is None:
                self.indels = Counter()
            self.indels.update(obs.indels)
        if obs.grade == 1:
            self.n_exact += 1
            for d, mask in zip(self.exact, obs.bases):
                d.add(mask)
        self.alt.add(ref.alt(obs.bases))

    def finish(self, ref):
        self.calls = self.reads.call()
        # Only the clustering copy collapses off-axis observations onto REF.
        depth = self.reads.coverage.planes
        double_alt = [0] + self.alt.planes
        alt = greater(double_alt, depth) & ref.cg
        reference = greater(depth, double_alt) & ref.cg
        self.state = (reference | alt, alt)
        return self


def raw_umi(umi, records, ref):
    unit = Unit(umi)
    for obs in records:
        unit.add(obs, ref)
    if not unit.reads.n:
        raise ValueError(f"Empty family {umi}")
    return unit.finish(ref)
