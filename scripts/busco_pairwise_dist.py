#!/usr/bin/env python3
"""
Pairwise NUCLEOTIDE distances over single-copy BUSCO genes shared by two genomes.

BUSCO v6 (miniprot mode) writes per single-copy BUSCO a protein (.faa) and a
GFF (.gff) with the CDS coordinates on the assembly -- but no nucleotide FASTA.
So for every BUSCO id present in BOTH genomes we:
  - read the CDS intervals from the .gff
  - splice the exon nucleotides out of the genome FASTA (pyfaidx), revcomp on '-'
  - align the two CDS with MAFFT
  - count differences over aligned A/C/G/T columns
  - report p-distance and the Jukes-Cantor corrected distance

This is the *vertical background*: divergence of normally inherited DNA between
the two species. Metric is identical to segment_dist.py, so the two
distributions overlay directly. Output -> one row per shared BUSCO.
"""
import argparse
import glob
import math
import os
import subprocess
import sys
import tempfile
from multiprocessing import Pool

from pyfaidx import Fasta

_COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")

# per-worker globals (set in init_worker)
_GA = _GB = None
_DIRA = _DIRB = None


def revcomp(s):
    return s.translate(_COMP)[::-1]


def cds_intervals(gff_path):
    """Return (chrom, strand, [(start,end), ...]) for the CDS in a BUSCO gff."""
    chrom = strand = None
    ivs = []
    with open(gff_path) as fh:
        for line in fh:
            if line.startswith("#") or "\t" not in line:
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 8 or f[2] != "CDS":
                continue
            chrom, strand = f[0], f[6]
            ivs.append((int(f[3]), int(f[4])))
    return chrom, strand, ivs


def extract_cds(genome, gff_path):
    """Spliced CDS nucleotide sequence (uppercase) for one BUSCO gff."""
    chrom, strand, ivs = cds_intervals(gff_path)
    if not ivs or chrom not in genome:
        return None
    ivs.sort()  # ascending genomic order = + strand transcript order
    seq = "".join(str(genome[chrom][s - 1:e]) for s, e in ivs).upper()
    if strand == "-":
        seq = revcomp(seq)
    return seq


def mafft_align(seq_a, seq_b):
    with tempfile.NamedTemporaryFile("w", suffix=".fa", delete=False) as fh:
        fh.write(f">a\n{seq_a}\n>b\n{seq_b}\n")
        tmp = fh.name
    try:
        out = subprocess.run(["mafft", "--quiet", "--auto", "--thread", "1", tmp],
                             check=True, capture_output=True, text=True).stdout
    finally:
        os.unlink(tmp)
    seqs, cur = {}, None
    for line in out.splitlines():
        if line.startswith(">"):
            cur = line[1:].strip()
            seqs[cur] = []
        elif cur is not None:
            seqs[cur].append(line.strip())
    return "".join(seqs["a"]).upper(), "".join(seqs["b"]).upper()


def pdist_jc(aln_a, aln_b):
    bases = set("ACGT")
    valid = diff = 0
    for x, y in zip(aln_a, aln_b):
        if x in bases and y in bases:
            valid += 1
            diff += (x != y)
    if valid == 0:
        return None
    p = diff / valid
    jc = -0.75 * math.log(1 - (4.0 / 3.0) * p) if p < 0.75 else float("nan")
    return valid, diff, p, jc


def init_worker(genome_a, genome_b, dir_a, dir_b):
    global _GA, _GB, _DIRA, _DIRB
    _GA = Fasta(genome_a, rebuild=False)
    _GB = Fasta(genome_b, rebuild=False)
    _DIRA, _DIRB = dir_a, dir_b


def work(bid):
    try:
        sa = extract_cds(_GA, os.path.join(_DIRA, bid + ".gff"))
        sb = extract_cds(_GB, os.path.join(_DIRB, bid + ".gff"))
        if not sa or not sb:
            return None
        aln_a, aln_b = mafft_align(sa, sb)
        res = pdist_jc(aln_a, aln_b)
        if res is None:
            return None
        valid, diff, p, jc = res
        return (bid, len(sa), len(sb), valid, diff, p, jc)
    except Exception:
        return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--genomeA", required=True)
    ap.add_argument("--genomeB", required=True)
    ap.add_argument("--dirA", required=True, help="single_copy_busco_sequences dir, genome A")
    ap.add_argument("--dirB", required=True, help="single_copy_busco_sequences dir, genome B")
    ap.add_argument("--out", required=True)
    ap.add_argument("--threads", type=int, default=8)
    args = ap.parse_args()

    ids_a = {os.path.basename(p)[:-4] for p in glob.glob(os.path.join(args.dirA, "*.gff"))}
    ids_b = {os.path.basename(p)[:-4] for p in glob.glob(os.path.join(args.dirB, "*.gff"))}
    shared = sorted(ids_a & ids_b)
    if not shared:
        sys.exit(f"ERROR: no shared single-copy BUSCOs (A={len(ids_a)}, B={len(ids_b)})")
    print(f"shared single-copy BUSCOs: {len(shared)} (A={len(ids_a)}, B={len(ids_b)})",
          file=sys.stderr)

    # build .fai indexes ONCE in the main process: parallel workers building them
    # simultaneously race and corrupt, silently dropping most genes.
    Fasta(args.genomeA); Fasta(args.genomeB)

    with Pool(args.threads, initializer=init_worker,
              initargs=(args.genomeA, args.genomeB, args.dirA, args.dirB)) as pool:
        rows = []
        for i, r in enumerate(pool.imap_unordered(work, shared, chunksize=8), 1):
            if r is not None:
                rows.append(r)
            if i % 500 == 0:
                print(f"  ...{i}/{len(shared)}", file=sys.stderr)

    with open(args.out, "w") as out:
        out.write("busco_id\tlenA\tlenB\taln_len\tn_diff\tpdist\tjc_dist\n")
        for bid, la, lb, valid, diff, p, jc in sorted(rows):
            out.write(f"{bid}\t{la}\t{lb}\t{valid}\t{diff}\t{p:.6f}\t{jc:.6f}\n")
    print(f"wrote {len(rows)} BUSCO distances -> {args.out}", file=sys.stderr)


if __name__ == "__main__":
    main()
