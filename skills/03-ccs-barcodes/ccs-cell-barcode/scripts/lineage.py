"""Site-wise lineage evidence. A missing state is never encoded as REF."""
from collections import Counter, defaultdict
from dataclasses import dataclass

from analysis_interval import bundled_entry, compact
from haplotype import call_cell, call_umi
from molecular import DNA, Depth, bits, counts_at, projected

DEFAULTS = {"exclude_positions": "auto", "min_trusted_umis": 2, "min_replicated_umis": 1}
PRODUCTS = ("lineage_cells.tsv.gz", "lineage_sites.tsv.gz", "lineage_loci.tsv.gz",
            "lineage_branches.tsv.gz")


def resolve_lineage(options, original, target, interval):
    if not isinstance(options, dict) or set(options) - DEFAULTS.keys():
        raise ValueError("Invalid lineage settings")
    settings = {**DEFAULTS, **options}
    positions = settings["exclude_positions"]
    if positions == "auto":
        entry = bundled_entry(target, original)
        positions = [i for i in entry.get("lineage_review_positions", [])
                     if interval[0] <= i <= interval[1]]
    if (not isinstance(positions, list) or
            any(type(i) is not int or not interval[0] <= i <= interval[1] for i in positions)
            or len(set(positions)) != len(positions)):
        raise ValueError("lineage.exclude_positions needs unique positions inside analysis_interval")
    settings["exclude_positions"] = sorted(positions)
    for name, minimum in (("min_trusted_umis", 1), ("min_replicated_umis", 0)):
        if type(settings[name]) is not int or settings[name] < minimum:
            raise ValueError(f"Invalid lineage.{name}")
    return settings


def positions(mask):
    return compact([i + 1 for i in bits(mask)])


def excluded(ref, settings):
    # A calibrated base is retained and audited in both directions. It cannot
    # silently become a different directional character after recoding.
    return ref.changed | sum(1 << (i - 1) for i in settings["exclude_positions"])


def panel_call(key, umis, sources, ref, p, observed, full, mask):
    if not mask:
        return full, umis
    subset = [call_umi(u.key, sources[u.key], ref, p, exclude=mask, molecule=u.molecule)
              for u in umis]
    return call_cell(key, subset, sources.__getitem__, ref, p, observed=observed, exclude=mask)[0], subset


def states(ref_mask, alt_mask, length):
    if ref_mask & alt_mask or (ref_mask | alt_mask).bit_length() > length:
        raise ValueError("Overlapping or out-of-range character states")
    # Encode in original coordinates. '?' includes rejection, lack of coverage,
    # non-target bases, reference changes, masks and unphased combinations.
    result = bytearray(format(ref_mask, f"0{length}b")[::-1].translate(
        str.maketrans("01", "?0")), "ascii")
    for i in bits(alt_mask):
        result[i] = 49
    return result.decode()


def qualified(clean, core, twice, minimum, settings):
    return (clean >= minimum and core >= settings["min_trusted_umis"]
            and twice >= settings["min_replicated_umis"])


def supported_masks(observed, minimum, settings):
    masks = []
    for j in range(4):
        mask = (observed.clean[j].at_least(minimum)
                & observed.core[j].at_least(settings["min_trusted_umis"]))
        if settings["min_replicated_umis"]:
            mask &= observed.twice[j].at_least(settings["min_replicated_umis"])
        # Two opposing, directly witnessed trusted UMIs merit review even
        # when the pooled count is too small to establish a second branch.
        for k in range(4):
            if k != j:
                mask &= ~observed.core[k].at_least(2)
        masks.append(mask & observed.observed[j])
    return masks


@dataclass
class Characters:
    local_ref: int
    local_alt: int
    ref: int
    alt: int
    joint: int = 0
    trusted: int = 0
    replicated: int = 0
    reason: str = ""
    witnesses: str = "[]"


def characters(umis, sources, ref, observed, panel, mask, minimum, settings):
    """Do not join site-local ALTs unless multiple UMIs each span the entire set."""
    direct, alt = projected(ref, supported_masks(observed, minimum, settings))
    direct &= ref.targets & ~mask
    # Never publish the opposite state to a resolved, masked-panel call.
    if panel.status == "pass":
        direct &= ~(panel.direct & (panel.alt ^ alt))
    alt &= direct
    result = Characters(direct & ~alt, alt, direct & ~alt, alt)
    if not alt:
        return result
    joint, trusted, replicated = Depth(), Depth(), Depth()
    examples = []
    for u in umis:
        m = u.molecule
        if m.near or (m.alt & alt) != alt:
            continue
        seen = clean = twice = 0
        witnessed = best_read = ""
        n_clean = 0
        for r in sources[u.key]:
            if r.alt & alt != alt:
                continue
            witnessed = witnessed or r.key
            # A callable REF must also have been measured together with all
            # reported ALTs, on a read from the very same UMI.
            support = (r.direct & ~r.alt & m.direct & ~m.alt) | alt
            seen |= support
            if r.trusted and not r.indel & alt:
                n_clean += 1
                best_read = best_read or r.key
                support &= ~r.indel
                twice |= clean & support
                clean |= support
        if not witnessed:
            continue
        result.joint += 1
        result.trusted += bool(n_clean)
        result.replicated += n_clean >= 2
        joint.add(seen)
        trusted.add(clean)
        replicated.add(twice)
        if best_read:
            examples.append((u.key, best_read, n_clean))
    result.witnesses = compact(examples)
    if not qualified(result.joint, result.trusted, result.replicated, minimum, settings):
        result.alt = 0
        result.reason = "no_joint_witness_threshold"
        # Site-local REF is still interpretable. No REF is assigned in place of ALT.
        return result
    result.ref &= joint.at_least(minimum) & trusted.at_least(settings["min_trusted_umis"])
    if settings["min_replicated_umis"]:
        result.ref &= replicated.at_least(settings["min_replicated_umis"])
    return result


def cross_reference_conflicts(ref, observed, minimum):
    conflict = 0
    for i in bits(ref.changed):
        if (observed.calls[DNA.index(ref.original[i])].at(i) >= minimum
                and observed.calls[DNA.index(ref.seq[i])].at(i) >= minimum):
            conflict |= 1 << i
    return conflict


class LineageOutputs:
    def __init__(self, writer, settings, minimum):
        self.settings = settings
        self.minimum = minimum
        self.cells = writer("lineage_cells.tsv.gz",
            "sample target cell_key status panel_status panel_best_umis panel_resolved_bases "
            "panel_alt_positions n_near_singletons full_grade1_or_provided_reads short_suffix_reads "
            "unknown_source_reads changed_mixed_positions local_alt_positions joint_umis "
            "trusted_joint_umis replicated_joint_umis phase_issue trusted_witnesses "
            "n_ref n_alt states")
        fields = " ".join(g + "_" + b for g in ("reads", "umi", "clean", "trusted", "replicated")
                          for b in DNA)
        self.sites = writer("lineage_sites.tsv.gz",
            "sample target cell_key pos original_ref current_ref observed_base directional_alt "
            "site_class evidence_tier state measured_umis mixed_umis discordant_umis "
            "singleton_votes " + fields)
        self.branches = writer("lineage_branches.tsv.gz",
            "sample target cell_key panel_status marker_positions alt_positions support "
            "singletons near_singletons clean_umis trusted_joint_umis replicated_joint_umis "
            "supported_branch witness_umi trusted_witness_read")
        self.loci = writer("lineage_loci.tsv.gz",
            "sample target pos original_ref current_ref site_class n_matched n_ref n_alt n_missing "
            "local_alt_cells mixed_cells branch_cells segregating two_per_state")
        self.by_sample = defaultdict(lambda: [Depth() for _ in range(5)])
        self.totals = Counter()
        self.metrics = Counter()

    def cell(self, meta, target, ref, umis, sources, p, obs, full):
        sample, key = meta["sample"], meta["cell_key"]
        mask = excluded(ref, self.settings)
        panel, members = panel_call(key, umis, sources, ref, p, obs, full, mask)
        calls = characters(members, sources, ref, obs, panel, mask, self.minimum, self.settings)
        conflict = cross_reference_conflicts(ref, obs, self.minimum)
        self.cells([sample, target, key, full.status, panel.status, panel.best.n if panel.best else 0,
                    panel.direct.bit_count(), positions(panel.alt) if panel.status == "pass" else "",
                    obs.near, obs.trusted_reads, obs.short, obs.unknown, positions(conflict),
                    positions(calls.local_alt), calls.joint, calls.trusted, calls.replicated, calls.reason,
                    calls.witnesses, calls.ref.bit_count(), calls.alt.bit_count(),
                    states(calls.ref, calls.alt, len(ref.seq))])
        phase = defaultdict(list)
        for u in members:
            if u.cell_pattern is not None:
                phase[u.cell_pattern].append(u)
        for c in panel.clusters:
            values = phase[c.pattern]
            if len(values) != c.n:
                raise ValueError(f"Panel support disagrees at {key}")
            kept = [u for u in values if not u.molecule.near and
                    (u.molecule.direct & panel.markers) == panel.markers
                    and (u.molecule.alt & panel.markers) == c.pattern]
            strong = [u for u in kept if u.trusted_witness]
            repeated = sum(u.trusted_joint_reads >= 2 for u in strong)
            sufficient = qualified(len(kept), len(strong), repeated, self.minimum, self.settings)
            self.branches([sample, target, key, panel.status, positions(panel.markers),
                           positions(c.pattern), c.n, sum(u.tally.n == 1 for u in values),
                           sum(bool(u.molecule.near) for u in values), len(kept), len(strong),
                           repeated, int(sufficient),
                           strong[0].key if strong else "", strong[0].trusted_witness if strong else ""])
        branch = 0
        for i in bits((obs.different | mask) & ref.region):
            bit = 1 << i
            current, original = ref.seq[i], ref.original[i]
            alt = {"C": "T", "G": "A"}.get(original, "")
            called = next((b for b, m in zip(DNA, obs.observed) if m & bit), "N")
            raw, votes, clean, core, twice = (counts_at(d, i) for d in
                                              (obs.reads, obs.calls, obs.clean, obs.core, obs.twice))
            site_class = self.site_class(ref, i)
            state = "1" if calls.alt & bit else "0" if calls.ref & bit else "?"
            tier = "no_directional_alt"
            if alt:
                j = DNA.index(alt)
                if raw[j]:
                    if qualified(clean[j], core[j], twice[j], self.minimum, self.settings):
                        if state == "1":
                            tier = "joint_alt"
                        elif conflict & bit or obs.multiple & bit or called != alt:
                            tier = "competing_allele"
                            branch |= bit
                        elif site_class != "eligible":
                            tier = "review_site"
                        else:
                            tier = "unresolved"
                    elif votes[j] >= 2:
                        tier = "candidate"
                    else:
                        tier = "weak"
            self.sites([sample, target, key, i + 1, original, current, called, alt,
                        site_class, tier, state, obs.seen.at(i), obs.mixed.at(i),
                        obs.discordant.at(i), obs.singletons.at(i), *raw, *votes, *clean, *core, *twice])
        self.totals[sample] += 1
        for d, value in zip(self.by_sample[sample], (calls.ref, calls.alt, calls.local_alt,
                                                      obs.multiple, branch)):
            d.add(value)
        m = self.metrics
        m["near_singletons"] += obs.near
        m["unknown_source_reads"] += obs.unknown
        m["short_suffix_reads"] += obs.short
        m["panel_pass"] += panel.status == "pass"
        m["panel_gained"] += full.status != "pass" and panel.status == "pass"
        m["panel_lost"] += full.status == "pass" and panel.status != "pass"
        m["changed_mixed_cells"] += bool(conflict)
        m["local_alt_cells"] += bool(calls.local_alt)
        m["lineage_alt_cells"] += bool(calls.alt)
        m["lineage_alt_sites"] += calls.alt.bit_count()
        m["lineage_ref_sites"] += calls.ref.bit_count()
        m["lineage_unphased_cells"] += bool(calls.reason)
        m["lineage_alt_outside_pass"] += full.status != "pass" and bool(calls.alt)
        return members, conflict

    def site_class(self, ref, i):
        if i + 1 in self.settings["exclude_positions"]:
            return "review"
        if ref.changed & (1 << i):
            return "calibrated"
        return "eligible" if ref.original[i] in "CG" else "non_directional"

    def finish(self, refs, target):
        for sample, ref in sorted(refs.items()):
            n = self.totals[sample]
            for i in range(ref.start, ref.stop):
                nr, na, local, mixed, branch = counts_at(self.by_sample[sample], i)
                cls = self.site_class(ref, i)
                if nr + na > n or (cls != "eligible" and nr + na) or na > local:
                    raise ValueError(f"Inconsistent lineage states: {sample} {i+1}")
                self.loci([sample, target, i + 1, ref.original[i], ref.seq[i], cls, n,
                           nr, na, n - nr - na, local, mixed, branch,
                           int(min(nr, na) > 0), int(min(nr, na) >= 2)])
                self.metrics["lineage_segregating_loci"] += min(nr, na) > 0
                self.metrics["lineage_two_per_state_loci"] += min(nr, na) >= 2
        return self.metrics
