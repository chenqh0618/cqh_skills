"""Parse IQ-TREE Newick, orient every edge away from REF and retain true polytomies."""

import math
import re
import sys
from collections import defaultdict
from dataclasses import dataclass, field

from common import check

sys.setrecursionlimit(15000)
TIP = re.compile(r"REF|H\d{5,}")
TOKENS = re.compile(r"[(),:;]|[^\s(),:;]+")


@dataclass(eq=False)
class Node:
    name: str = ""
    length: float | None = None
    children: list = field(default_factory=list)
    code: str = ""
    leaves: tuple = ()
    cells: int = 0
    height: int = 0
    ultra: float = 0.0
    sh: float | None = None
    uf: float | None = None
    hits: int | None = None
    pct: float | None = None
    partner: str = ""

    @property
    def label(self):
        if not self.children:
            return self.name
        if self.pct is not None:
            return (f"{self.sh:g}/" if self.sh is not None else "") + f"{self.pct:g}"
        return self.name

    @property
    def key(self):
        return self.code or self.name

    def walk(self):
        yield self
        for child in self.children:
            yield from child.walk()

    def newick(self, ultra=False, top=True, topology=False):
        sub = (
            "(" + ",".join(c.newick(ultra, False, topology) for c in self.children) + ")"
            if self.children
            else ""
        )
        value = None if topology else self.ultra if ultra else self.length
        return sub + self.label + (";" if top else ("" if value is None else ":" + format(value, ".14g")))


def read_tree(text):
    tokens = TOKENS.findall(text)
    i = 0

    def parse():
        nonlocal i
        kids = []
        if tokens[i] == "(":
            i += 1
            kids.append(parse())
            while tokens[i] == ",":
                i += 1
                kids.append(parse())
            check(tokens[i] == ")" and len(kids) >= 2, "unexpected degree or bracket")
            i += 1
        name = ""
        if tokens[i] not in [":", ";", ")", ","]:
            name = tokens[i]
            i += 1
        check(kids or TIP.fullmatch(name), name, "missing tip")
        length = None
        if tokens[i] == ":":
            length = float(tokens[i + 1])
            i += 2
            check(math.isfinite(length) and length >= 0, name, length, "invalid length")
        return Node(name, length, kids)

    root = parse()
    check(tokens[i:] == [";"] and not root.name and root.length is None, "invalid Newick end")
    return root


def orient(raw, tip_counts, method):
    """An edge's support travels with its bipartition even when its direction changes."""
    graph = defaultdict(list)
    tips = {}
    for node in raw.walk():
        if not node.children:
            check(node.name not in tips, node.name, "duplicate leaf")
            tips[node.name] = node
        for c in node.children:
            lab = c.name if c.children else ""
            check((c.length is None) == (method == "consensus50"), method, "branch length semantics")
            graph[node].append((c, c.length, lab))
            graph[c].append((node, c.length, lab))
    check(set(tips) == set(tip_counts) | {"REF"} and len(raw.children) >= 3, method, "leaf set / unrooted")

    def visit(current, previous, length, support):
        if not current.children:
            k = current.name
            return Node(k, length, leaves=(k,), cells=tip_counts[k])
        children = [visit(n, current, dl, s) for n, dl, s in graph[current] if n != previous]
        check(len(children) >= 2, method, "unary node")
        children.sort(key=lambda c: (len(c.leaves), min(c.leaves)))
        node = Node(
            support,
            length,
            children,
            leaves=tuple(x for c in children for x in c.leaves),
            height=1 + max(c.height for c in children),
            cells=sum(c.cells for c in children),
        )
        if previous is not tips["REF"]:
            parts = [float(z) for z in support.split("/")]
            check(
                len(parts) == (2 if method == "polytomy" else 1) and all(0 <= v <= 100 for v in parts),
                method,
                support,
            )
            node.uf = parts[-1]
            if method == "polytomy":
                node.sh = parts[0]
        return node

    ((pivot, ref_length, _),) = graph[tips["REF"]]
    half = None if ref_length is None else ref_length / 2
    ref = Node("REF", half, leaves=("REF",))
    ingroup = visit(pivot, tips["REF"], half, "")
    ingroup.code = "INGROUP"
    root = Node(
        children=[ref, ingroup],
        code="ROOT",
        leaves=("REF",) + ingroup.leaves,
        height=ingroup.height + 1,
        cells=ingroup.cells,
    )
    nbranch = 0
    for n in root.walk():
        for c in n.children:
            c.ultra = (n.height - c.height) / root.height
        if n.uf is not None:
            nbranch += 1
            n.code = ("M" if method == "polytomy" else "C") + f"{nbranch:03d}"
    check(
        nbranch + sum(len(n.children) - 2 for n in root.walk() if n.children) == len(tips) - 3,
        method,
        "polytomy degrees",
    )
    return root


def mask(names):
    # REF uses bit 0. Every H-number is unique within a group.
    return sum(1 << int(k[1:]) for k in names)


def splits(root):
    result = {mask(n.leaves): n for n in root.walk() if n.uf is not None}
    check(len(result) == sum(1 for n in root.walk() if n.uf is not None), "duplicate bipartition")
    return result


BOOT_TOKEN = re.compile(r"REF|H[0-9]{5,}|[()]")


def replicate_splits(path, tips, expected):
    """IQ-TREE --boot-trees writes unrooted, length-free, binary trees."""
    ids = {k: 1 << int(k[1:]) for k in tips}
    ids["REF"] = 1
    total = sum(ids.values())
    check(total == (1 << len(ids)) - 1 and len(ids) == len(set(ids.values())), path, "Tip codes")
    rep = 0
    with path.open() as f:
        for rep, line in enumerate(f, 1):
            parts = BOOT_TOKEN.findall(line)
            check(
                len(parts) == len(ids) + 2 * (len(ids) - 2)
                and line.rstrip().endswith(";")
                and line.count(",") == len(ids) - 1,
                path,
                rep,
                "Expected binary bootstrap",
            )
            stack = []
            seen = 0
            edges = set()
            for part in parts:
                if part == "(":
                    stack.append(0)
                elif part == ")":
                    inside = stack.pop()
                    if stack:
                        stack[-1] |= inside
                        edges.add((total ^ inside) if inside & 1 else inside)
                    else:
                        check(inside == total, path, rep, "Incomplete tree")
                else:
                    bit = ids[part]
                    check(not seen & bit, path, rep, "Duplicate tip", part)
                    seen |= bit
                    stack[-1] |= bit
            check(seen == total and not stack and len(edges) == len(ids) - 3, path, rep, "Bootstrap splits")
            yield edges
    check(rep == expected, path, "Wrong replicate count", rep, expected)


def exact_support(path, tips, replicates, roots):
    """Count reported splits and independently detect any missing strict majority.

    To bound memory, cancel one occurrence of each unreported split when the
    counter exceeds four times the number of tips. A true majority cannot vanish
    because fewer than B/4 cancellations can occur. Recount borderline candidates.
    """
    from collections import Counter

    branches = {m: splits(root) for m, root in roots.items()}
    observed = set().union(*branches.values())
    counts = Counter()
    other = Counter()
    cancelled = 0
    for edges in replicate_splits(path, tips, replicates):
        counts.update(edges & observed)
        if "consensus50" in roots:
            other.update(edges - observed)
            if len(other) > 4 * len(tips):
                other = Counter({k: v - 1 for k, v in other.items() if v > 1})
                cancelled += 1
    if "consensus50" in roots:
        possible = {k for k, v in other.items() if 2 * (v + cancelled) > replicates}
        if possible:
            for edges in replicate_splits(path, tips, replicates):
                counts.update(edges & possible)
        check(
            {k for k, v in counts.items() if 2 * v > replicates} == branches["consensus50"].keys(),
            path,
            "Consensus differs from the strict-majority splits",
        )
    for nodes in branches.values():
        for k, n in nodes.items():
            n.hits = counts[k]
            n.pct = round(100 * n.hits / replicates, 2)
            check(abs(n.uf - n.pct) <= 0.500001, path, n.code, n.uf, n.pct, "Reported support mismatch")
    if len(roots) == 2:
        a, b = branches["polytomy"], branches["consensus50"]
        for k in a.keys() & b.keys():
            a[k].partner = b[k].code
            b[k].partner = a[k].code
    return branches


def attach_lengths(root, fit):
    """The fitted tree may be rotated. Match lengths by REF-free splits, never by row."""
    expected, observed = splits(root), splits(fit)
    check(expected.keys() == observed.keys(), "Fixed consensus changed topology")
    for k, n in expected.items():
        check(n.uf == observed[k].uf, "Fixed consensus changed split support", n.code)
        n.length = observed[k].length
    ends = {n.key: n.length for n in fit.walk() if n.uf is None and n is not fit}
    for n in root.walk():
        if n is root:
            continue
        if n.uf is None:
            n.length = ends[n.key]
        check(
            n.length is not None and math.isfinite(n.length) and n.length >= 0,
            n.key,
            "Invalid fitted length",
        )


def as_edges(root):
    parents = {child: node for node in root.walk() for child in node.children}
    result = []
    for n in root.walk():
        if n is root:
            continue
        edge = dict(
            id=n.key, p=parents[n].key, l=format(n.length, ".14g"), u=format(n.ultra, ".14g"), n=n.cells
        )
        if n.uf is not None:
            edge.update(s=n.label, sh=n.sh, uf=n.pct, hits=n.hits, pct=n.pct, partner=n.partner)
        result.append(edge)
    return result
