#!/usr/bin/env python3
"""Export all matched aligned query segments (including insertions) from one sample BAM."""
import argparse
import gzip
import os
import tempfile
from pathlib import Path

import pysam


def export(source, destination):
    source, destination = Path(source), Path(destination)
    if not destination.name.lower().endswith((".fq", ".fastq", ".fq.gz", ".fastq.gz")):
        raise ValueError("Expected a new .fastq[.gz] or .fq[.gz] path")
    if destination.exists() or destination.is_symlink():
        raise FileExistsError(f"Choose a new FASTQ path: {destination}")
    with tempfile.TemporaryDirectory(dir=destination.parent, prefix=".fastq-") as tmp:
        partial = Path(tmp) / destination.name
        n = write_fastq(source, partial)
        os.link(partial, destination)
        return n


def write_fastq(source, destination):
    opener = gzip.open if destination.suffix.lower() == ".gz" else open
    count = 0
    with pysam.AlignmentFile(source, "rb", require_index=True) as bam, opener(destination, "xt") as out:
        for aln in bam:
            if aln.is_unmapped or aln.is_supplementary or aln.is_secondary or not aln.has_tag("zk"):
                raise ValueError("Expected a matched.bam from ccs-barcode-reads")
            seq = aln.query_alignment_sequence
            qual = aln.qual[aln.query_alignment_start:aln.query_alignment_end]
            if not seq or len(seq) != len(qual):
                raise ValueError(f"Inconsistent query segment: {aln.query_name}")
            out.write(f"@{aln.get_tag('zk')}\n{seq}\n+\n{qual}\n")
            count += 1
        if count != bam.mapped:
            raise ValueError("Index does not match the BAM")
    return count


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--bam", required=True)
    ap.add_argument("--output", required=True)
    args = ap.parse_args()
    print(f"Exported {export(args.bam, args.output)} records")
