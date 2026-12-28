"""Publish the selected searches and REF-oriented branch evidence, one group at a time."""

import os
from collections import Counter
from concurrent.futures import ThreadPoolExecutor, as_completed
from contextlib import ExitStack

from common import KEYS, METHODS, atomic, check, compact, dump, group_js, now, table
from inference import Runner, announce
from tree_data import as_edges, splits

MODEL_FIELDS = "gamma model logL pinv alpha pi_A pi_C pi_G pi_T boundary_warning iterations seconds prefix safe start finish"
EDGE_FIELDS = (
    KEYS
    + " method node parent haplotypes cells celltype_counts children length_ml length_display short_ml sh_alrt ufboot_hits ufboot_replicates ufboot_pct partner"
)
SUMMARY = (
    KEYS
    + " annotated recovered cells haplotypes tips_incl_REF multi_tips mixed_tips state reason attempts convergence gamma model ufboot last_corr boundary_warning prefix"
)
FILES = {
    "attempts.tsv": KEYS
    + " attempt selected ufboot nmax convergence last_corr convergence_warning collapsed "
    + MODEL_FIELDS,
    "summary.tsv": SUMMARY,
    "support.tsv": KEYS
    + " method state convergence gamma tips_incl_REF cells nodes multifurcations max_children unresolved short_ml exact_ge95 tree_file rooted ultrametric classic circular",
    "branches.tsv.gz": EDGE_FIELDS,
    "nodes.tsv.gz": EDGE_FIELDS,
    "multifurcations.tsv.gz": EDGE_FIELDS,
    "not_estimable.tsv": KEYS + " cells tips_incl_REF reason",
}
CONSENSUS_FILES = {"consensus50_ml.tsv": KEYS + " convergence " + MODEL_FIELDS}
DUAL_FILES = {
    "comparison.tsv": KEYS
    + " convergence gamma ml_nodes con_nodes shared ml_only con_only ml_conflicting con_conflicting",
    "split_comparison.tsv.gz": KEYS + " match ml_node consensus_node haplotypes cells incompatible_count",
}


def fields(record, keys):
    return {k: record[k] for k in keys.split() if k in record}


def conflict(k, others):
    return sum((k & x) not in (0, k, x) for x in others)


def compare(g, roots, emit):
    key = fields(g, KEYS)
    a, b = [splits(roots[m]) for m in METHODS]
    shared = a.keys() & b.keys()
    counts = dict(
        ml_nodes=len(a),
        con_nodes=len(b),
        shared=len(shared),
        ml_only=len(a) - len(shared),
        con_only=len(b) - len(shared),
        ml_conflicting=0,
        con_conflicting=0,
    )
    for k in sorted(a.keys() | b.keys()):
        n = a.get(k) or b[k]
        match = "shared" if k in shared else "ml_only" if k in a else "con_only"
        conflicts = 0 if k in shared else conflict(k, b if k in a else a)
        if conflicts:
            counts["ml_conflicting" if k in a else "con_conflicting"] += 1
        emit["split_comparison"](
            **key,
            match=match,
            ml_node=a[k].code if k in a else None,
            consensus_node=b[k].code if k in b else None,
            haplotypes=len(n.leaves),
            cells=n.cells,
            incompatible_count=conflicts,
        )
    emit["comparison"](**key, convergence=g["convergence"], gamma=g["gamma"], **counts)
    g.update(counts)


def save_tree(out, g, method, root, data, emit):
    ident = g["id"]
    tree_dir = f"trees/{ident}"
    figure = f"figures/{ident}.{method}"
    con = method == "consensus50"
    stem = f"{tree_dir}/{method}"
    files = dict(
        rooted=stem + ("_ml" if con else "") + ".rooted.nwk",
        ultrametric=stem + ".ultrametric.nwk",
        classic=figure + ".classic.svg",
        circular=figure + ".circular.svg",
        tree_file=f"{tree_dir}/consensus50/run.contree" if con else g["prefix"] + ".treefile",
    )
    if con:
        files.update(
            rooted_topology=stem + ".rooted.nwk",
            topology=figure + ".topology.svg",
            fitted=f"{tree_dir}/consensus50_ml/run.treefile",
        )
        atomic(out / files["rooted_topology"], root.newick(topology=True) + "\n")
    atomic(out / files["rooted"], root.newick() + "\n")
    atomic(out / files["ultrametric"], root.newick(ultra=True) + "\n")
    data["trees"][method] = as_edges(root)
    check(root.cells == g["cells"] and len(root.leaves) == g["tips_incl_REF"], ident, "Root counts")
    parents = {c: n for n in root.walk() for c in n.children}
    subtypes = {}
    counts = Counter()
    key = dict(**fields(g, KEYS), method=method)
    for n in reversed(list(root.walk())):
        if n is root:
            continue
        types = Counter()
        if n.children:
            for child in n.children:
                types.update(subtypes.pop(child))
        elif n.key != "REF":
            types.update(dict(data["tips"][n.key]["counts"]))
        subtypes[n] = types
        check(sum(types.values()) == n.cells, ident, n.key, "Type composition differs from node size")
        short = int(n.length <= 1 / g["length"]) if n.uf is not None else None
        row = dict(
            **key,
            node=n.key,
            parent=parents[n].key,
            haplotypes=len(n.leaves) if n.key != "REF" else 0,
            cells=n.cells,
            celltype_counts=compact(dict(sorted(types.items()))),
            children=len(n.children),
            length_ml=n.length,
            length_display=n.ultra,
            short_ml=short,
            sh_alrt=n.sh,
            ufboot_hits=n.hits,
            ufboot_replicates=g["ufboot"] if n.uf is not None else None,
            ufboot_pct=n.pct,
            partner=n.partner or None,
        )
        emit["branches"](**row)
        if n.uf is not None:
            emit["nodes"](**row)
            counts["nodes"] += 1
            counts["short_ml"] += short
            counts["exact_ge95"] += int(n.pct >= 95)
        if len(n.children) > 2:
            emit["multifurcations"](**row)
            counts["multifurcations"] += 1
            counts["unresolved"] += len(n.children) - 2
        counts["max_children"] = max(counts["max_children"], len(n.children))
    check(counts["nodes"] + counts["unresolved"] == g["tips_incl_REF"] - 3, ident, "Invalid tree degrees")
    result = dict(
        method=method,
        **files,
        **{
            k: counts[k]
            for k in "nodes multifurcations max_children unresolved short_ml exact_ge95".split()
        },
    )
    g["trees"][method] = result
    emit["support"](
        **key,
        **fields(g, "state convergence gamma tips_incl_REF cells"),
        **files,
        **fields(result, "nodes multifurcations max_children unresolved short_ml exact_ge95"),
    )


def publish(out, g, analysis, emit):
    key = fields(g, KEYS)
    selected, attempts, roots, fit = analysis
    g.update(
        state="built",
        reason="",
        attempts=len(attempts),
        **fields(selected, "convergence gamma model ufboot last_corr boundary_warning prefix"),
    )
    g["history"] = []
    for number, attempt in enumerate(attempts, 1):
        status = dict(attempt=number, selected=int(attempt is selected))
        emit["attempts"](**key, **status, **attempt)
        g["history"].append(
            dict(**status, **fields(attempt, "gamma ufboot convergence last_corr boundary_warning prefix"))
        )
    check(sum(s["selected"] for s in g["history"]) == 1, g["id"], "Ambiguous selected search")
    if fit:
        emit["consensus50_ml"](**key, convergence=g["convergence"], **fit)
        g["fit_boundary"] = fit["boundary_warning"]
    if len(roots) == 2:
        compare(g, roots, emit)
    path = out / "data" / (g["id"] + ".js")
    data = group_js(path)
    for method, root in roots.items():
        save_tree(out, g, method, root, data, emit)
    group_js(path, data)


def run_groups(out, groups, cfg, signature):
    methods = METHODS if cfg["method"] == "both" else (cfg["method"],)
    files = dict(FILES)
    if "consensus50" in methods:
        files.update(CONSENSUS_FILES)
        files["support.tsv"] += " fitted rooted_topology topology"
    if len(methods) == 2:
        files.update(DUAL_FILES)
    workers = min(cfg["workers"], len(groups), len(os.sched_getaffinity(0)))
    progress = dict(stage="searching", workers=workers, total=len(groups), finished=0, reused_stages=0)

    def report():
        dump(out / "state/progress.json", dict(progress, updated=now()))

    def job(g):
        runner = Runner(out, g, cfg, signature)
        return runner.infer(), runner.reused

    report()
    with ExitStack() as stack:
        emit = {
            name.split(".")[0]: stack.enter_context(table(out / "tables" / name, columns))
            for name, columns in files.items()
        }
        queue = []
        for g in groups:
            g["trees"] = {}
            if g["tips_incl_REF"] >= 3:
                queue.append(g)
                continue
            reason = (
                "no_annotated_cells"
                if not g["annotated"]
                else "no_passing_cells"
                if not g["recovered"]
                else "no_qualifying_cells"
                if not g["cells"]
                else "single_haplotype"
            )
            g.update(state="skipped", reason=reason, attempts=0, convergence="not_estimable")
            progress["finished"] += 1
            emit["not_estimable"](**fields(g, KEYS + " cells tips_incl_REF reason"))
            for method in methods:
                emit["support"](**fields(g, KEYS + " state convergence tips_incl_REF cells"), method=method)
        with ThreadPoolExecutor(max_workers=workers) as pool:
            pending = {pool.submit(job, g): g for g in sorted(queue, key=lambda g: -g["tips_incl_REF"])}
            try:
                for future in as_completed(pending):
                    g = pending.pop(future)
                    analysis, reused = future.result()
                    publish(out, g, analysis, emit)
                    progress["finished"] += 1
                    progress["reused_stages"] += reused
                    report()
                    announce(
                        f"[{progress['finished']}/{len(groups)}]",
                        g["id"],
                        g["convergence"],
                        "G" + str(g["gamma"]),
                    )
            finally:
                for future in pending:
                    future.cancel()
        for g in groups:
            emit["summary"](**fields(g, SUMMARY))
    return progress
