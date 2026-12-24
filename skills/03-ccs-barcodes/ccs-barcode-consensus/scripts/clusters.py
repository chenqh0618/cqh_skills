"""Wildcard search. Each round is exact, the disjoint partition is greedy."""
from collections import Counter
from dataclasses import dataclass
from ballots import Depth, Unit, bits, greater, minimum


def read_markers(raw, threshold):
    n = raw.reads.n
    need = minimum(n, threshold)
    candidates = raw.alt.at_least(need)
    if not candidates:
        return 0
    # depth - ALT >= need, without expanding every base for large families
    bound = Depth()
    bound.merge(raw.alt)
    for j in bits(need - 1):
        bound.add(candidates, j)
    return candidates & greater(raw.reads.coverage.planes, bound.planes)


def cell_markers(units, threshold):
    reference, alt = Depth(), Depth()
    for unit in units:
        seen, different = unit.state
        reference.add(seen & ~different)
        alt.add(different)
    need = minimum(len(units), threshold)
    return reference.at_least(need) & alt.at_least(need)


@dataclass(slots=True)
class Round:
    score: int
    ties: tuple  # masks over unique patterns, ordered by earliest distinguishing member

    @property
    def members(self):
        return self.ties[0]


class Search:
    """Compress identical signatures in first-observation order, retaining multiplicity.

    Tied maximizers cannot contain one another. The first differing input ID
    determines their lexicographic order, so first-observation order suffices.
    """
    def __init__(self, patterns):
        if not patterns or min(patterns.values()) < 1:
            raise ValueError("Expected a nonempty collection of positive multiplicities")
        self.index = {pattern: i for i, pattern in enumerate(patterns)}
        self.full = (1 << len(patterns)) - 1
        self.weights = []
        columns = {}
        for j, ((known, alt), count) in enumerate(patterns.items()):
            token = 1 << j
            if alt & ~known:
                raise ValueError("ALT outside known positions")
            for bit in bits(count):
                while len(self.weights) <= bit:
                    self.weights.append(0)
                self.weights[bit] |= token
            for pos in bits(known):
                pair = columns.setdefault(pos, [0, 0])
                pair[(alt >> pos) & 1] |= token
        self.conflicts = [(a, b) for a, b in columns.values() if a and b]

    def score(self, group):
        return sum((group & plane).bit_count() << i for i, plane in enumerate(self.weights))

    def best(self, available):
        stack, checked = [available], set()
        best, ties = 0, []
        while stack:
            active = stack.pop()
            if active in checked:
                continue
            checked.add(active)
            upper = self.score(active)
            if upper < best:
                continue
            cut = 0
            for a, b in self.conflicts:
                x, y = a & active, b & active
                cost = min(x.bit_count(), y.bit_count())
                if cost > cut:
                    cut, left, right = cost, x, y
            if not cut:
                if upper > best:
                    best, ties = upper, []
                ties.append(active)
            elif upper > best:
                if self.score(left) > self.score(right):
                    left, right = right, left
                # No feasible group can include both sides. N survives both branches.
                stack.extend((active ^ right, active ^ left))
        return Round(best, tuple(sorted(ties, key=lambda mask: tuple(bits(mask)))))

    def peel(self):
        remaining = self.full
        rounds = []
        while remaining:
            rnd = self.best(remaining)
            rounds.append(rnd)
            remaining ^= rnd.members
        return rounds


def split_family(raw, replay, ref, threshold, emit=None):
    """replay() yields observations in read_key order, from memory or a disk cursor."""
    markers = read_markers(raw, threshold)
    if not markers:
        if emit is not None:
            for obs in replay():
                emit(obs, 1)
        return [raw], markers, [Round(raw.reads.n, (1,))]

    def signature(obs):
        return (sum(obs.bases) & markers, ref.alt(obs.bases) & markers)

    hist = Counter(signature(obs) for obs in replay())
    search = Search(hist)
    rounds = search.peel()
    owners = {idx: j for j, rnd in enumerate(rounds) for idx in bits(rnd.members)}
    units = [Unit(raw.umi, j + 1) for j in range(len(rounds))]
    for obs in replay():
        unit = units[owners[search.index[signature(obs)]]]
        unit.add(obs, ref)
        if emit is not None:
            emit(obs, unit.index)
    if sum(r.score for r in rounds) != raw.reads.n or any(
            r.score != u.reads.n for r, u in zip(rounds, units)):
        raise ValueError("Read conservation failed while splitting UMI")
    return [u.finish(ref) for u in units], markers, rounds


@dataclass(slots=True)
class Partition:
    markers: int
    rounds: list
    groups: list
    candidates: list

    @property
    def unique(self):
        return len(self.candidates) == 1

    @property
    def chosen(self):
        return self.candidates[0] if self.unique else []


def partition_cell(units, threshold):
    """All first-level units vote equally, regardless of UMI and read count."""
    markers = cell_markers(units, threshold)
    if not markers:
        return Partition(0, [Round(len(units), (1,))], [units], [units])
    patterns = [(known & markers, alt & markers) for known, alt in (u.state for u in units)]
    search = Search(Counter(patterns))
    rounds = search.peel()
    owners = {idx: j for j, rnd in enumerate(rounds) for idx in bits(rnd.members)}
    groups = [[] for _ in rounds]
    for u, pattern in zip(units, patterns):
        groups[owners[search.index[pattern]]].append(u)
    candidates = [groups[0]]
    for mask in rounds[0].ties[1:]:
        candidates.append([u for u, p in zip(units, patterns) if mask >> search.index[p] & 1])
    if any(len(group) != rnd.score for group, rnd in zip(groups, rounds)):
        raise ValueError("Lost UMI clusters during cell partition")
    return Partition(markers, rounds, groups, candidates)


def pattern_stats(units, markers, ref):
    known = alt = empty = full = 0
    for u in units:
        k, a = u.state
        k &= markers
        a &= markers
        if (alt ^ a) & known & k:
            raise ValueError("Incompatible members in a selected cluster")
        known |= k
        alt |= a
        empty += int(bool(markers) and not k)
        full += int(bool(markers) and k == markers)
    signature = "".join("N" if not (known >> i & 1) else
                        ("T" if ref.seq[i] == "C" else "A") if alt >> i & 1 else ref.seq[i]
                        for i in bits(markers))
    return signature, empty, full
