"""Optional fixed-coordinate second pass over existing, cell-matched barcode evidence."""
import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from contextlib import closing, ExitStack
import csv
from functools import lru_cache
import gzip
import hashlib
import json
import os
import shutil
from pathlib import Path
import sqlite3
from itertools import groupby
from types import SimpleNamespace

from analysis_interval import project, resolve_interval
from barcode_core import read_fasta, safe_name
from consensus_io import CACHE_READS, PRODUCTS, ReadGroup, check_schema
from haplotype import Read, Reference, validate as validate_consensus
from lineage import resolve_lineage
from molecular import DNA, Molecule, flag_neighbors
from reference_votes import (ALGORITHM, DEFAULTS, VOTE_FIELDS, VoteCensus, choose,
                             reference_config)
from run_storage import check_output_tree, output_lock

BASE_FIELDS=['library','sample','target','pos','old_ref','new_ref','covered','A','C','G','T','DEL','changed','in_analysis_interval']


def require(ok,why):
    if not ok: raise ValueError(why)


def sha(path):
    with open(path,'rb') as f: return hashlib.file_digest(f,'sha256').hexdigest()


def compact(v):
    return json.dumps(v,separators=(',',':'))


def read_json(p):
    return json.loads(Path(p).read_text())


def dump(p,v):
    p=Path(p); tmp=p.with_suffix('.tmp')
    tmp.write_text(json.dumps(v,indent=2,ensure_ascii=False)+'\n');os.replace(tmp,p)


def rows(p):
    with (gzip.open(p,'rt') if str(p).endswith('.gz') else open(p)) as f:
        yield from csv.DictReader(f,delimiter='\t')


def config_job(config,entry):
    cfg=read_json(config); root=Path(config).resolve().parent
    allowed = {"source_run", "matched_database", "reference_fasta", "output_dir",
               "sample_reference_config", "analysis_interval", "library", "target",
               "database_sha256", "lineage"}
    require(not set(entry) - allowed, "Unknown sample reference library settings")
    paths={key:(root/entry[key]).resolve() for key in ('source_run','matched_database','reference_fasta','output_dir')}
    paths['reference_dir']=(root/cfg['reference_dir']).resolve()
    params = reference_config(cfg.get("sample_reference_config", {}),
                              entry.get("sample_reference_config", {}))
    return {'analysis_interval':cfg.get('analysis_interval'), **entry, **paths,
            "config_file": Path(config).resolve(), "sample_reference_config":params,
            "lineage": {**cfg.get("lineage", {}), **entry.get("lineage", {})}}


def replay_votes(db, reference, cell_sample, interval, consensus, min_bq=20):
    """A molecular vote does not require a complete directional haplotype."""
    ref = Reference(reference, reference, interval, min_bq)
    census = VoteCensus()
    has_tags = check_schema(db)
    cursor = db.execute("SELECT cell_key,umi,count(*) FROM evidence INDEXED BY by_cell_umi "
                        "GROUP BY cell_key,umi ORDER BY cell_key,umi")
    for key, groups in groupby(cursor, key=lambda row: row[0]):
        require(key in cell_sample, f"Unknown evidence cell {key}")
        umis = []
        for _, umi, size in groups:
            group = ReadGroup(db, key, umi, ref, None, None, has_tags)
            if size <= CACHE_READS:
                group = list(group)
            m = Molecule()
            covered = n = 0
            for r in group:
                m.add(r)
                covered |= r.covered
                n += 1
            require(n == size, f"{key}/{umi}: read count mismatch")
            m.finish(group, ref, consensus)
            umis.append(SimpleNamespace(key=umi, covered=covered, molecule=m,
                                        tally=SimpleNamespace(n=n)))
        flag_neighbors(umis)
        census.observe(cell_sample[key], umis)
    return census.snapshot(len(reference))


def read_census(db, reference, samples, cell_sample, interval):
    """Raw A/C/G/T/DEL counts are retained for auditing, never for voting."""
    n=len(reference)
    # Column zero is coverage, one is deleted bases; remaining columns count non-reference SNVs.
    tallies={s:[[0]*(n+1) for _ in range(6)] for s in samples}
    @lru_cache(maxsize=65536)
    def decode(text): return json.loads(text)
    cursor=db.execute('SELECT cell_key,coverage,variants FROM evidence')
    nreads=Counter()
    while block:=cursor.fetchmany(65536):
        cov,events=Counter(),Counter()
        for key,encoded,alleles in block:
            encoded,alleles=project(encoded,alleles,*interval)
            s=cell_sample[key];cov[s,encoded]+=1
            if alleles!='[]':events[s,alleles]+=1
        for (s,encoded),w in cov.items():
            nreads[s]+=w; diff=tallies[s][0]
            for lo,hi in decode(encoded):
                require(0<=lo<hi<=n,'Invalid covered interval')
                diff[lo]+=w;diff[hi]-=w
        for (s,encoded),w in events.items():
            total=tallies[s]
            for pos,a,b,kind in decode(encoded):
                require(reference[pos-1:pos-1+len(a)]==a,'Original REF mismatch')
                if kind=='SNV':total[2+DNA.index(b)][pos-1]+=w
                elif kind=='DEL':
                    total[1][pos]+=w;total[1][pos-1+len(a)]-=w
                else:require(kind=='INS','Unsupported event')
    out={}
    for s,arr in tallies.items():
        cv=de=0;result=[]
        for j,ref in enumerate(reference):
            cv+=arr[0][j];de+=arr[1][j]
            bases={a:arr[2+k][j] for k,a in enumerate(DNA)}
            bases[ref]=cv-de-sum(bases.values());bases['DEL']=de
            require(min(bases.values())>=0 and sum(bases.values())==cv,'Base census inconsistent')
            result.append((cv,bases))
        out[s]=result
    return out,nreads


def baseline(j):
    run = j["source_run"]
    native = j.get("_native", False)
    manifest = read_json(run / ("state/primary_manifest.json" if native else "run_manifest.json"))
    target = safe_name(j["target"], "target")
    ref = read_fasta(j["reference_fasta"])[target]
    require(manifest["status"] == ("primary_complete" if native else "complete")
            and sha(j["reference_fasta"]) == manifest["reference_and_whitelist"][0]["sha256"],
            "Completed original run and exact reference required")
    cfg = manifest["config"]
    require(cfg["reference"]["target"] == target, "Source target mismatch")
    require(isinstance(cfg.get("analysis_interval"), list),
            "Source manifest requires a resolved analysis_interval")
    source = resolve_interval(cfg["analysis_interval"], target, ref)
    override = j.get("analysis_interval")
    j["analysis_interval"] = source if override is None else resolve_interval(override, target, ref)
    return ref, manifest


def check_paths(jobs):
    """Reject overlaps across the whole batch before the first lock or write."""
    require(bool(jobs), "No libraries")
    dest = jobs[0]["reference_dir"]
    outputs = [dest] + [j["output_dir"] for j in jobs]
    inputs = set()
    seen = set()
    for j in jobs:
        require(j["reference_dir"] == dest, "One reference destination per batch")
        safe_name(j["target"], "target")
        require(j["library"] and not any(c in j["library"] for c in "\t\n\r"), "Invalid library")
        inputs.update(j[k] for k in ("matched_database", "reference_fasta", "config_file") if k in j)
        if not j.get("_native"):
            inputs.add(j["source_run"])
        for sample in {r["sample"] for r in rows(j["source_run"] / "cell_stats.tsv")}:
            safe_name(sample, "sample")
            require((sample, j["target"]) not in seen, "Sample/target supplied by multiple libraries")
            seen.add((sample, j["target"]))
    for i, directory in enumerate(outputs):
        require(directory.resolve() == directory, "Use resolved output directories")
        for other in [*inputs, *outputs[:i]]:
            require(not directory.is_relative_to(other) and not other.is_relative_to(directory),
                    f"Overlapping inputs or output directories: {directory}, {other}")
        check_output_tree(directory)
    return seen


def verify_database(j):
    path = j["matched_database"]
    require(path.is_file(), f"Missing matched database: {path}")
    for suffix in ("-wal", "-journal"):
        side = Path(str(path) + suffix)
        require(not side.exists() or not side.stat().st_size, "Close and checkpoint the matched database")
    require(sha(path) == j["database_sha256"], "Matched database SHA256 mismatch")


def validate_job(j, *, deep=False):
    ref, manifest = baseline(j)
    cfg = manifest["config"]
    validate_consensus(cfg["consensus"])
    j["min_bq"] = cfg.get("filters", {}).get("min_base_quality", 20)
    inherited = cfg.get("lineage", {})
    if cfg["analysis_interval"] != j["analysis_interval"] and "exclude_positions" in inherited:
        inherited = {**inherited, "exclude_positions": [i for i in inherited["exclude_positions"]
                     if j["analysis_interval"][0] <= i <= j["analysis_interval"][1]]}
    j["lineage"] = resolve_lineage({**inherited, **j.get("lineage", {})},
                                    ref, j["target"], j["analysis_interval"])
    verify_database(j)
    with closing(sqlite3.connect(j["matched_database"].as_uri() + "?mode=ro&immutable=1", uri=True)) as db:
        has_tags = check_schema(db)
        if not has_tags:
            raise ValueError("Matched database lacks tag_length. Restore sample provenance or rerun from CCS.")
        if deep:
            model = Reference(ref, ref, j["analysis_interval"], j["min_bq"])
            for key, grade, cov, events, quality, tag in db.execute(
                    "SELECT read_key,grade,coverage,variants,qualities,tag_length FROM evidence"):
                require(key and tag is not None, "Missing read or sample assignment metadata")
                cov, events = project(cov, events, *j["analysis_interval"])
                Read.decode(model, key, grade, cov, events, json.loads(events), quality, tag)
    return ref, manifest


def vote_binding(signature, db_hash, cfg, stats_hash):
    return dict(algorithm=ALGORITHM, signature=signature, database_sha256=db_hash,
                target=cfg["reference"]["target"], interval=cfg["analysis_interval"],
                consensus=cfg["consensus"], cell_stats_sha256=stats_hash)


def code_hashes():
    root = Path(__file__).resolve().parents[1]
    paths = [*sorted((root / "scripts").glob("*.py")),
             root / "assets/references/manifest.json", root / "workflow/Snakefile"]
    return {p.name: sha(p) for p in paths}


def verify_files(saved, expected):
    return (saved.get("files", {}).keys() == expected.keys()
            and all(p.is_file() and sha(p) == saved["files"][k] for k, p in expected.items()))


def reference_files(j, samples):
    paths = {f"{s}/{j['target']}.fa": j["reference_dir"] / s / (j["target"] + ".fa")
             for s in samples}
    paths["reference_counts.tsv.gz"] = j["output_dir"] / "reference_counts.tsv.gz"
    return paths


def prepare(j, vote_path=None):
    check_paths([j])
    ref, manifest = validate_job(j)
    cfg = manifest["config"]
    params = reference_config(j.get("sample_reference_config", {}))
    out, stats = j["output_dir"], j["source_run"] / "cell_stats.tsv"
    stamp = dict(source_signature=manifest["signature"], db=j["database_sha256"],
                 library=j["library"], target=j["target"], reference=sha(j["reference_fasta"]),
                 analysis_interval=j["analysis_interval"], cell_stats=sha(stats), code=code_hashes(),
                 algorithm=ALGORITHM, sample_reference_config=params, consensus=cfg["consensus"],
                 min_base_quality=j["min_bq"], lineage=j["lineage"],
                 votes_sha256=sha(vote_path) if vote_path is not None else None)
    votes = None
    if vote_path is not None:
        require(j.get("_native") and j["analysis_interval"] == cfg["analysis_interval"]
                and vote_path == j["source_run"] / "state/reference_votes.json"
                and stamp["votes_sha256"] == manifest.get("votes_sha256"),
                "Native reference votes require the original verified first pass")
        votes = read_json(vote_path)
        require(votes["binding"] == vote_binding(manifest["signature"], stamp["db"], cfg,
                                                 stamp["cell_stats"]), "Mismatched vote provenance")
    marker = out / "reference.done.json"
    cells, expected, expected_umis = {}, Counter(), Counter()
    for r in rows(stats):
        require(r["cell_key"] not in cells, "Duplicate whitelist key")
        cells[r["cell_key"]] = r["sample"]
        expected[r["sample"]] += int(r["n_reads"])
        expected_umis[r["sample"]] += int(r["n_umis"])
    require(cells, "Empty whitelist")
    files = reference_files(j, expected)
    if marker.exists():
        saved = read_json(marker)
        if (saved["stamp"] == stamp and saved["sample_reads"] == dict(expected)
                and verify_files(saved, files)):
            return
    with closing(sqlite3.connect(j["matched_database"].as_uri() + "?mode=ro&immutable=1", uri=True)) as db:
        if votes is None:
            votes = replay_votes(db, ref, cells, j["analysis_interval"], cfg["consensus"], j["min_bq"])
        table, nreads = read_census(db, ref, sorted(expected), cells, j["analysis_interval"])
    require(nreads == expected == Counter(votes["reads"]), "Read totals disagree by sample")
    require(expected_umis == Counter(votes["umis"]) and
            set(votes["counts"]) == {s for s, n in expected_umis.items() if n},
            "UMI totals disagree by sample")
    out.mkdir(exist_ok=True, parents=True)
    pending = {}
    with gzip.open(out / "reference_counts.tsv.gz.partial", "wt", compresslevel=2) as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(BASE_FIELDS + VOTE_FIELDS)
        for s, rlist in table.items():
            seq = []
            counts = votes["counts"].get(s, [(0,) * 19] * len(ref))
            for pos, ((cv, bases), depth) in enumerate(zip(rlist, counts, strict=True), 1):
                inside = j["analysis_interval"][0] <= pos <= j["analysis_interval"][1]
                old = ref[pos-1]
                new, fields = choose(old, depth, params, inside)
                require(depth[0] <= min(cv, expected_umis[s]) and
                        all(depth[k + 3] <= bases[x] for k, x in enumerate(DNA)),
                        f"{s}/{pos}: molecular depth exceeds available evidence")
                seq.append(new)
                writer.writerow([j["library"], s, j["target"], pos, old, new, cv,
                                 *[bases[x] for x in [*DNA, "DEL"]], int(new != old), int(inside), *fields])
            path = j["reference_dir"] / s / (j["target"] + ".fa")
            path.parent.mkdir(exist_ok=True, parents=True)
            pending[path] = path.with_suffix(".fa.partial")
            pending[path].write_text(">" + j["target"] + " sample=" + s + "\n" + "".join(seq) + "\n")
    pending[out / "reference_counts.tsv.gz"] = out / "reference_counts.tsv.gz.partial"
    # Keep the previous generation together, never show a stale recall beside
    # a replaced reference. Only rotate files owned by a recorded generation.
    if marker.exists():
        rotate_calls(out, sha(marker), j["reference_dir"], read_json(marker))
    marker.unlink(missing_ok=True)
    for dest, tmp in pending.items():
        os.replace(tmp, dest)
    dump(marker, dict(stamp=stamp, files={name: sha(p) for name, p in files.items()},
                      sample_reads=dict(expected)))
    print(j["library"], "reference", sum(nreads.values()), flush=True)


def rotate_calls(out, prior, reference_dir, receipt):
    from uuid import uuid4
    files = [out / name for name in ("recall.done.json", "change_support.tsv", *PRODUCTS,
                                      "reference.done.json", "reference_counts.tsv.gz")]
    archive = out / "previous" / (prior[:12] + "-" + uuid4().hex[:8])
    archive.mkdir(parents=True, exist_ok=False)
    for name in receipt["files"]:
        if name.endswith(".fa"):
            parts = Path(name).parts
            require(len(parts) == 2 and parts[0] in receipt["sample_reads"]
                    and safe_name(parts[0],"sample") and safe_name(parts[1],"filename"),
                    "Invalid reference receipt path")
            old = (reference_dir / name).resolve()
            require(old.is_relative_to(reference_dir), "Invalid reference receipt path")
            if old.is_file():
                dest = archive / "references" / name
                dest.parent.mkdir(exist_ok=True, parents=True)
                shutil.copyfile(old, dest)
    for p in files:
        if p.is_file():
            os.replace(p, archive / p.name)


def job(args):
    j, stage = args
    prepare(j)
    if stage == "all":
        from sample_recall import recall
        recall(j)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--config", required=True, type=Path)
    ap.add_argument("--stage", choices=["reference", "all"], default="all")
    ap.add_argument("--dry-run", action="store_true")
    a = ap.parse_args(argv)
    cfg = read_json(a.config)
    require(not set(cfg) - {"workers", "libraries", "analysis_interval", "reference_dir",
                            "sample_reference_config", "lineage"}, "Unknown reference batch settings")
    entries = cfg["libraries"]
    require(type(cfg.get("workers", 1)) is int and cfg.get("workers", 1) > 0, "Invalid worker count")
    require(isinstance(entries, list) and entries, "Expected a nonempty libraries list")
    require(len({e["library"] for e in entries}) == len(entries), "Duplicate library")
    jobs = [config_job(a.config, e) for e in entries]
    check_paths(jobs)
    for j in jobs:
        validate_job(j, deep=a.dry_run)
        if a.dry_run:
            print(j["library"], j["analysis_interval"], j["source_run"], j["output_dir"], ALGORITHM,
                  json.dumps(j["sample_reference_config"], sort_keys=True), json.dumps(j["lineage"]))
    if a.dry_run:
        return
    with ExitStack() as locks:
        for path in [jobs[0]["reference_dir"], *[j["output_dir"] for j in jobs]]:
            locks.enter_context(output_lock(path))
        with ProcessPoolExecutor(max_workers=cfg.get("workers", 1)) as pool:
            list(pool.map(job, [(j, a.stage) for j in jobs]))
        write_index(jobs)


def write_index(jobs):
    dest=jobs[0]['reference_dir'];tmp=dest/'index.tmp'
    with tmp.open('w') as f:
        wr=csv.writer(f,delimiter='\t',lineterminator='\n')
        wr.writerow(['sample','target','library','fasta','sha256','original_sha256','n_changes','analysis_start','analysis_end','analysis_length'])
        for j in jobs:
            start,end=read_json(j['output_dir']/'reference.done.json')['stamp']['analysis_interval']
            changes=Counter()
            for r in rows(j['output_dir']/'reference_counts.tsv.gz'):changes[r['sample']]+=int(r['changed'])
            for s,n in sorted(changes.items()):
                fa=dest/s/(j['target']+'.fa')
                wr.writerow([s,j['target'],j['library'],str(fa.relative_to(dest)),sha(fa),sha(j['reference_fasta']),n,start,end,end-start+1])
    os.replace(tmp,dest/'index.tsv')


if __name__=='__main__':
    main()
