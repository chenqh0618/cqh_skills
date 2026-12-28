"""Compute sample references before any annotation or cell type filter."""

from collections import Counter, defaultdict
from contextlib import ExitStack
from dataclasses import dataclass
from itertools import product

import numpy as np
from common import (
    BASES,
    CUTS,
    KEYS,
    PAIRED,
    TARGETS,
    check,
    compact,
    digest,
    group_js,
    save_fasta,
    sha,
    slug,
    table,
)
from inputs import annotations, load_sequences

SITE = "sample target pos1 raw_ref reference effective A C G T N gap called reference_n reference_fraction alt_basis top_alt alt_n alt_fraction changed"
FIELDS = {
    "reference_sites.tsv.gz": SITE,
    "reference_changes.tsv": SITE,
    "reference_summary.tsv": "sample target source upstream_status passed length effective_bases changes zero_reference_support reference_sha256 file",
    "annotations.tsv": "sample input_cells available_ids matched unmatched unannotated selected any_pass",
    "unmatched.tsv.gz": "sample cell_key reason",
    "cells.tsv.gz": "sample target cell_key cell_id celltype status n_mut mutations masked n_N n_gap",
    "recovery.tsv": "sample target celltype annotated passed ge1 gt1",
    "masked_substitutions.tsv.gz": "sample target cell_key pos1 reference observed",
    "groups.tsv": KEYS
    + " annotated recovered cells haplotypes tips_incl_REF multi_tips mixed_tips length raw hap ml_input_sha256",
    "haplotypes.tsv.gz": KEYS
    + " haplotype cells n_types celltype_counts mutations n_mut n_N n_gap seq_sha256",
    "members.tsv.gz": KEYS + " haplotype cell_key cell_id celltype",
}


def reference(src, raw, supplied, seqs, active, emit, out):
    """Only a single alternative at strictly over 3/5 of callable cells can change a site."""
    size = len(active)
    bases = np.zeros((size, 6), dtype=np.int64)
    chunk = []

    def update():
        mat = np.frombuffer("".join(chunk).encode("ascii"), dtype=np.uint8).reshape(-1, size)
        for j, b in enumerate(b"ACGTN-"):
            bases[:, j] += (mat == b).sum(axis=0)
        chunk.clear()

    for seq in seqs.values():
        chunk.append(seq)
        if len(chunk) == 1024:
            update()
    if chunk:
        update()
    final = []
    changed = 0
    zero_support = 0
    for i, counts in enumerate(bases.tolist()):
        initial = raw[i] if raw else None
        total = sum(counts[:4])
        check(sum(counts) == len(seqs), src.sample, src.target, i + 1, "Base count mismatch")
        basis = initial if raw else supplied[i]
        alt_n, alt = max((counts[j], b) for j, b in enumerate(BASES) if basis != b)
        base = supplied[i] if supplied else (alt if 5 * alt_n > 3 * total else initial)
        final.append(base)
        n_ref = counts[BASES.index(base)]
        zero_support += int(total > 0 and n_ref == 0)
        replaced = int(initial != base) if raw else None
        site = dict(
            sample=src.sample,
            target=src.target,
            pos1=i + 1,
            raw_ref=initial,
            reference=base,
            effective=active[i],
            **dict(zip("A C G T N gap".split(), counts, strict=True)),
            called=total,
            reference_n=n_ref,
            reference_fraction=n_ref / total if total else None,
            alt_basis="raw" if raw else "provided",
            top_alt=alt if alt_n else None,
            alt_n=alt_n,
            alt_fraction=alt_n / total if total else None,
            changed=replaced,
        )
        emit["reference_sites"](**site)
        if replaced:
            changed += 1
            emit["reference_changes"](**site)
    ref = "".join(final)
    file = f"references/{slug(src.sample)}/{src.target}.fasta"
    if out:
        save_fasta(out / file, ref)
    summary = dict(
        sample=src.sample,
        target=src.target,
        source="provided" if supplied else "cell_majority_gt60",
        upstream_status=src.status if supplied else "missing",
        passed=len(seqs),
        length=len(ref),
        effective_bases=sum(active),
        changes=changed if raw else None,
        zero_reference_support=zero_support,
        reference_sha256=digest(ref),
        file=file,
    )
    emit["reference_summary"](**summary)
    return ref, summary


@dataclass(slots=True)
class Call:
    seq: str
    mutations: tuple[str, ...]
    masked: int

    def __add__(self, other):
        return Call(self.seq + other.seq, self.mutations + other.mutations, self.masked + other.masked)


def project(target, ref, seq):
    """Keep the fixed coordinate system, including gaps and missing bases."""
    a = np.frombuffer(ref.encode(), dtype=np.uint8)
    b = np.frombuffer(seq.encode(), dtype=np.uint8).copy()
    ok = ((a == ord("C")) & (b == ord("T"))) | ((a == ord("G")) & (b == ord("A")))
    other = (a != b) & ~ok & (b != ord("N")) & (b != ord("-"))
    b[other] = ord("N")
    muts = tuple(f"{target}.{i + 1}{ref[i]}>{seq[i]}" for i in np.flatnonzero(ok))
    return Call(b.tobytes().decode(), muts, int(other.sum())), np.flatnonzero(other)


def export(sample, target, label, minimum, anno, ref, available, out, emit):
    cut = CUTS[minimum]
    ident = "__".join([slug(sample), target, slug(label), cut])
    key = dict(id=ident, sample=sample, target=target, analysis_celltype=label, threshold=cut)
    cells = {
        k: available[k]
        for k in sorted(anno.keys() & available.keys())
        if len(available[k].mutations) >= minimum
    }
    clusters = defaultdict(list)
    for k, c in cells.items():
        clusters[c.seq].append(k)
    base = f"fasta/{ident}"
    raw = base + ".cells.fasta"
    hap = base + ".haplotypes.fasta"
    tips = {}
    haplotypes = {}
    for i, (seq, keys) in enumerate(sorted(clusters.items(), key=lambda p: (-len(p[1]), p[0])), 1):
        h = f"H{i:05d}"
        check(seq != ref, ident, h, "Reference-identical haplotype")
        haplotypes[h] = seq
        counts = Counter(anno[k][0] for k in keys)
        mut = cells[keys[0]].mutations
        tip = dict(
            nMut=len(mut),
            mut=",".join(mut),
            nN=seq.count("N"),
            nGap=seq.count("-"),
            counts=sorted(counts.items()),
            members=[],
        )
        emit["haplotypes"](
            **key,
            haplotype=h,
            cells=len(keys),
            n_types=len(counts),
            celltype_counts=compact(dict(tip["counts"])),
            mutations=tip["mut"],
            n_mut=len(mut),
            n_N=tip["nN"],
            n_gap=tip["nGap"],
            seq_sha256=digest(seq),
        )
        for k in keys:
            celltype, cell_id = anno[k]
            check(cells[k].mutations == mut, ident, h, "Conflicting mutations")
            tip["members"].append([k, cell_id, celltype])
            emit["members"](**key, haplotype=h, cell_key=k, cell_id=cell_id, celltype=celltype)
        tips[h] = tip
    if out:
        save_fasta(out / raw, ref, ((k, c.seq) for k, c in cells.items()))
        save_fasta(out / hap, ref, haplotypes.items())
        group_js(out / "data" / (ident + ".js"), dict(id=ident, tips=tips, trees={}))
    group = dict(
        **key,
        annotated=len(anno),
        recovered=len(available.keys() & anno.keys()),
        cells=len(cells),
        haplotypes=len(tips),
        tips_incl_REF=len(tips) + 1,
        multi_tips=sum(len(t["members"]) > 1 for t in tips.values()),
        mixed_tips=sum(len(t["counts"]) > 1 for t in tips.values()),
        length=len(ref),
        raw=raw,
        hap=hap,
        ml_input_sha256=sha(out / hap) if out else None,
    )
    emit["groups"](**group)
    return group, set(cells)


def prepare(cfg, sources, out=None):
    annotation, sets, other = annotations(cfg)
    chosen = {t for values in sets.values() for t in values}
    groups = []
    summary = dict(
        references=[],
        samples=[],
        celltype_groups=sets,
        other_sample_rows=other,
        selected_cells=0,
        unbuilt_combinations=[],
        unavailable_types=[],
    )
    seen = set()
    check(
        len({slug(s).casefold() for s in cfg["samples"]}) == len(cfg["samples"]),
        "Ambiguous sample paths differing only in case",
    )
    check(len({slug(group).casefold() for group in sets}) == len(sets), "Ambiguous celltype group paths")
    linked = set()
    observed_methods = set()
    with ExitStack() as stack:
        emit = {
            name.split(".")[0]: stack.enter_context(table(out / "tables" / name if out else None, fields))
            for name, fields in FIELDS.items()
        }
        for sample in cfg["samples"]:
            anno = annotation.pop(sample)
            subset = {k: v for k, v in anno.items() if v[0] in chosen}
            observed = Counter(v[0] for v in subset.values())
            refs = {}
            calls = {}
            ids = set()
            passed = set()
            for target in TARGETS:
                if (sample, target) not in sources:
                    continue
                src = sources[sample, target]
                raw, supplied, seqs, whitelist, active = load_sequences(
                    src, cfg["consensus_method"], observed_methods
                )
                ref, meta = reference(src, raw, supplied, seqs, active, emit, out)
                summary["references"].append(meta)
                ids.update(whitelist)
                passed.update(seqs)
                refs[target] = ref
                calls[target] = {}
                for k in sorted(subset.keys() & seqs.keys()):
                    call, masked = project(target, ref, seqs[k])
                    calls[target][k] = call
                    for i in masked:
                        emit["masked_substitutions"](
                            sample=sample,
                            target=target,
                            cell_key=k,
                            pos1=i + 1,
                            reference=ref[i],
                            observed=seqs[k][i],
                        )
                del seqs
            linked.update(anno[k][0] for k in ids & anno.keys())
            for keys, reason in (
                (anno.keys() - ids, "annotation_without_input_id"),
                (ids - anno.keys(), "input_without_annotation"),
            ):
                for k in sorted(keys):
                    emit["unmatched"](sample=sample, cell_key=k, reason=reason)
            audit = dict(
                sample=sample,
                input_cells=len(anno),
                available_ids=len(ids),
                matched=len(anno.keys() & ids),
                unmatched=len(anno.keys() - ids),
                unannotated=len(ids - anno.keys()),
                selected=len(subset.keys() & ids),
                any_pass=len(subset.keys() & passed),
            )
            emit["annotations"](**audit)
            summary["samples"].append(audit)
            if set(refs) == set(TARGETS) and PAIRED in cfg.get("barcodes", [PAIRED]):
                a, b = TARGETS
                refs[PAIRED] = refs[a] + refs[b]
                calls[PAIRED] = {k: calls[a][k] + calls[b][k] for k in calls[a].keys() & calls[b].keys()}
                if out:
                    save_fasta(out / "references" / slug(sample) / (PAIRED + ".fasta"), refs[PAIRED])
            for target, available in calls.items():
                recovery = defaultdict(Counter)
                for k, (typ, cell_id) in subset.items():
                    c = available.get(k)
                    if c:
                        recovery[typ]["pass"] += 1
                        for n, cut in CUTS.items():
                            recovery[typ][cut] += int(len(c.mutations) >= n)
                    emit["cells"](
                        sample=sample,
                        target=target,
                        cell_key=k,
                        cell_id=cell_id,
                        celltype=typ,
                        status="pass" if c else "unavailable",
                        n_mut=len(c.mutations) if c else None,
                        mutations=(",".join(c.mutations) or ".") if c else None,
                        masked=c.masked if c else None,
                        n_N=c.seq.count("N") if c else None,
                        n_gap=c.seq.count("-") if c else None,
                    )
                for typ, num in sorted(observed.items()):
                    cnt = recovery[typ]
                    emit["recovery"](
                        sample=sample,
                        target=target,
                        celltype=typ,
                        annotated=num,
                        passed=cnt["pass"],
                        ge1=cnt["ge1"],
                        gt1=cnt["gt1"],
                    )
            selected = set()
            for target in cfg.get("barcodes", list(calls)):
                if target not in calls:
                    summary["unbuilt_combinations"].append([sample, target])
                    continue
                for (label, types), n in product(sets.items(), cfg["thresholds"]):
                    group_anno = {k: v for k, v in subset.items() if v[0] in types}
                    g, keys = export(
                        sample, target, label, n, group_anno, refs[target], calls[target], out, emit
                    )
                    check(g["id"].casefold() not in seen, "Group path collision", g["id"])
                    seen.add(g["id"].casefold())
                    groups.append(g)
                    selected.update(keys)
            summary["selected_cells"] += len(selected)
    check(groups, "No requested target combinations available")
    # A pass-only file can be empty even if a cell type occurs in the annotations.
    check(
        linked or not any(x["available_ids"] for x in summary["samples"]),
        "No annotation keys match any input IDs. Check sample and barcode conventions.",
    )
    summary["unavailable_types"] = sorted(chosen - linked)
    return groups, summary
