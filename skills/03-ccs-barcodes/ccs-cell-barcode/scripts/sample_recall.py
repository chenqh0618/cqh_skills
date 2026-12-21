"""Recode fixed alignments and run the same two-level caller on sample references."""
import csv
from functools import lru_cache
import json
import os
from pathlib import Path

from barcode_core import read_fasta
from consensus_io import PRODUCTS, run_calls
from sample_reference import (VOTE_FIELDS, check_paths, code_hashes, compact, dump,
                              read_json, reference_config, reference_files, require, rows,
                              sha, validate_job, verify_files)


@lru_cache(maxsize=65536)
def intervals(encoded):
    return tuple(map(tuple,json.loads(encoded)))


class Recoder:
    def __init__(self,old,new):
        self.old=old;self.new=new
        require(len(old)==len(new) and set(new)<=set('ACGTN') and all(a==b or b in 'ACGT' for a,b in zip(old,new)),
                'Reference must preserve coordinate length and known alleles')
        self.changed=tuple(i for i,(a,b) in enumerate(zip(old,new)) if a!=b)
        self.diagnostics = {i: [0] * 8 for i in self.changed}
        self.cell_covered, self.cell_supported = set(), set()
        self.covered_changes=lru_cache(maxsize=16384)(self._covered_changes)
        self.translate=lru_cache(maxsize=16384)(self._translate)

    def _covered_changes(self,encoded):
        ranges=intervals(encoded)
        return tuple(j for j in self.changed if any(a<=j<b for a,b in ranges))

    def _translate(self,changed,text):
        # Only changed, covered reference bases can create a new mismatch.
        observed={j:self.old[j] for j in changed}
        result=[]
        for pos,a,b,kind in json.loads(text):
            j=pos-1
            require(self.old[j:j+len(a)]==a,'Stale source REF allele')
            r=self.new[j]
            if kind=='SNV':
                if j in observed: observed[j]=b
                elif b!=r: result.append((pos,r,b,kind))
            elif kind=='INS':
                require(b.startswith(a) and len(a)==1,'Insertion anchor')
                result.append((pos,r,r+b[1:],kind))
            elif kind=='DEL':
                require(a.startswith(b) and len(b)==1,'Deletion anchor')
                result.append((pos,self.new[j:j+len(a)],r,kind))
                for k in changed:
                    if j<k<j+len(a): observed.pop(k,None)
            else: raise ValueError(kind)
        result.extend((j+1,self.new[j],b,'SNV') for j,b in observed.items() if b!=self.new[j])
        alleles=tuple(sorted(set(result)))
        return alleles,compact(alleles)

    def observe(self, depth, molecule):
        # Audit raw support separately from the original haplotype votes.
        for i, rec in self.diagnostics.items():
            covered = depth.at(i)
            if not covered:
                continue
            support = molecule.counts["ACGT".index(self.new[i])].at(i)
            require(0 <= support <= covered, "Base reconstruction mismatch")
            rec[0] += covered
            rec[1] += support
            rec[2] += 1
            rec[3] += support > 0
            rec[4] = max(rec[4], support)
            rec[5] = max(rec[5], covered)
            self.cell_covered.add(i)
            if support:
                self.cell_supported.add(i)

    def finish_cell(self):
        for i in self.cell_covered:
            self.diagnostics[i][6] += 1
        for i in self.cell_supported:
            self.diagnostics[i][7] += 1
        self.cell_covered.clear()
        self.cell_supported.clear()


def recall(j):
    out = j["output_dir"]
    check_paths([j])
    old, manifest = validate_job(j)
    params = manifest["config"]["consensus"]
    target, interval = j["target"], j["analysis_interval"]
    prep = read_json(out / "reference.done.json")
    source = prep["stamp"]
    require(source["analysis_interval"] == interval
            and source["db"] == j["database_sha256"]
            and source["library"] == j["library"] and source["target"] == target
            and source["source_signature"] == manifest["signature"]
            and source["cell_stats"] == sha(j["source_run"] / "cell_stats.tsv")
            and source["reference"] == sha(j["reference_fasta"])
            and source["sample_reference_config"] == reference_config(j.get("sample_reference_config", {}))
            and source["consensus"] == params and source["lineage"] == j["lineage"]
            and source["min_base_quality"] == j["min_bq"] and source["code"] == code_hashes(),
            "Reference and recall provenance differ")
    require(verify_files(prep, reference_files(j, prep["sample_reads"])),
            "Reference files do not match the preparation receipt")
    stamp = dict(reference=sha(out / "reference.done.json"), code=source["code"],
                 analysis_interval=interval, consensus=params, lineage=j["lineage"])
    marker = out / "recall.done.json"
    products = [*PRODUCTS, "change_support.tsv"]
    if marker.exists():
        saved = read_json(marker)
        if saved["stamp"] == stamp and verify_files(saved, {name: out / name for name in products}):
            return
    marker.unlink(missing_ok=True)
    refs = {s: Recoder(old, read_fasta(j["reference_dir"] / s / (target + ".fa"))[target])
            for s in sorted(prep["sample_reads"])}
    counts, metrics = run_calls(out, j["matched_database"], rows(j["source_run"] / "cell_stats.tsv"),
                                old, target, interval, params, refs, manifest["config"]["analysis_interval"],
                                min_bq=j["min_bq"], lineage=j["lineage"])
    original = {(r["sample"], int(r["pos"]) - 1): r for r in rows(out / "reference_counts.tsv.gz")
                if r["changed"] == "1"}
    tmp = out / "change_support.tsv.partial"
    with tmp.open("w", newline="") as f:
        evidence = csv.writer(f, delimiter="\t", lineterminator="\n")
        evidence.writerow(["sample", "target", "pos", "old_ref", "new_ref", "cover_reads", "support_reads",
                           "cover_umis", "support_umis", "max_umi_support_reads", "max_umi_cover_reads",
                           "cover_cells", "support_cells", *VOTE_FIELDS[1:]])
        for s, ref in refs.items():
            for i, rec in ref.diagnostics.items():
                base = ref.new[i]
                r = original[s, i]
                require(rec[:2] == [int(r["covered"]), int(r[base])], "Calibrated read count mismatch")
                require(rec[2] == int(r["covered_umis"]), "Calibrated UMI coverage mismatch")
                evidence.writerow([s, target, i + 1, old[i], base, *rec, *[r[k] for k in VOTE_FIELDS[1:]]])
    os.replace(tmp, out / "change_support.tsv")
    dump(marker, dict(stamp=stamp, reads=metrics["reads"], umis=metrics["umis"],
                      pass_cells=counts["pass"], statuses=dict(counts), consensus=dict(metrics),
                      files={n: sha(out / n) for n in products}))
    print(j["library"], "recalled", metrics["reads"], metrics["umis"], counts["pass"], flush=True)
