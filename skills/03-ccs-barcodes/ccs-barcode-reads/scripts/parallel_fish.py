"""Run seqkit fish on bounded contiguous chunks and merge hits in input order."""
from collections import deque
from concurrent.futures import ThreadPoolExecutor
import gzip
from pathlib import Path
import shutil
import subprocess
import tempfile

from run_storage import check_space


def scan(command, source, log, hits):
    with log.open("wb") as stdout, hits.open("wb") as stderr:
        result = subprocess.run([*command, "-j", "1", str(source)], stdout=stdout, stderr=stderr)
    if result.returncode:
        # fish emits both hits and error messages on stderr. Capture the diagnostic
        # before deleting a failed worker's temporary files.
        with hits.open("rb") as stream:
            stream.seek(max(0, hits.stat().st_size - 8192))
            tail = stream.read().decode(errors="replace").splitlines()
        detail = next((s for s in tail if "panic:" in s or "error" in s.lower()), " ".join(tail[-2:]))
        raise ValueError(f"SeqKit fish failed on {source.name} (exit {result.returncode}): {detail[:1000]}")


def scan_chunk(command, chunk):
    log = chunk.with_suffix(".stdout")
    hits = chunk.with_suffix(".hits")
    scan(command, chunk, log, hits)
    return chunk, log, hits


def run_fish(cfg, command, source, log, hits):
    workers = cfg["threads"]
    if workers == 1:
        scan(command, source, log, hits)
        return
    with tempfile.TemporaryDirectory(prefix="fish-", dir=cfg["work_dir"]) as tmp, \
         gzip.open(source, "rb") as reads, log.open("wb") as stdout, hits.open("wb") as stderr, \
         ThreadPoolExecutor(max_workers=workers) as pool:
        pending = deque()
        header = None

        def append_result():
            nonlocal header
            chunk, log_path, hits_path = pending.popleft().result()
            with log_path.open("rb") as part:
                shutil.copyfileobj(part, stdout)
            with hits_path.open("rb") as part:
                first = part.readline()
                if not first.startswith(b"Ref\tRefStart\t") or header is not None and first != header:
                    raise ValueError(f"Unexpected seqkit fish header: {first[:300]!r}")
                if header is None:
                    header = first
                    stderr.write(header)
                shutil.copyfileobj(part, stderr)
            for path in (chunk, log_path, hits_path):
                path.unlink()

        number = 0
        while first := reads.readline():
            check_space(cfg)
            chunk = Path(tmp) / f"{number:08d}.fastq"
            number += 1
            with chunk.open("wb") as out:
                for index in range(cfg["execution"]["chunk_records"]):
                    name = first if index == 0 else reads.readline()
                    if not name:
                        break
                    seq, plus, quality = reads.readline(), reads.readline(), reads.readline()
                    if not name.startswith(b"@") or not plus.startswith(b"+") or not quality:
                        raise ValueError("Invalid four-line workflow FASTQ")
                    out.writelines((name, seq, plus, quality))
            pending.append(pool.submit(scan_chunk, command, chunk))
            if len(pending) >= 2 * workers:
                append_result()
        while pending:
            append_result()
