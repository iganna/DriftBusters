#!/usr/bin/env python3
"""
Per-segment genetic distances from a minimap2 PAF (run with -c).

Each PAF record is one homologous alignment block between the two genomes.
minimap2 (-c) reports the `de:f:` tag = gap-compensated per-base sequence
divergence, which is exactly a p-distance for the segment. We also report the
Jukes-Cantor correction so it is comparable to busco_distances.tsv.

HGT candidates are segments whose distance sits well BELOW the BUSCO
(vertical) background peak.
"""
import argparse
import math
import sys


def jc(p):
    return -0.75 * math.log(1 - (4.0 / 3.0) * p) if 0 <= p < 0.75 else float("nan")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--paf", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--min-len", type=int, default=1000,
                    help="minimum alignment block length to keep (bp)")
    ap.add_argument("--min-mapq", type=int, default=0)
    args = ap.parse_args()

    n_in = n_out = 0
    with open(args.paf) as fh, open(args.out, "w") as out:
        out.write("qname\tqstart\tqend\tstrand\ttname\ttstart\ttend\t"
                  "aln_len\tmapq\tpdist\tjc_dist\n")
        for line in fh:
            n_in += 1
            f = line.rstrip("\n").split("\t")
            if len(f) < 12:
                continue
            qname, _, qstart, qend, strand, tname, _, tstart, tend, \
                nmatch, alnlen, mapq = f[:12]
            alnlen = int(alnlen)
            mapq = int(mapq)
            if alnlen < args.min_len or mapq < args.min_mapq:
                continue

            # prefer the gap-compensated divergence tag; fall back to 1 - identity
            p = None
            for tag in f[12:]:
                if tag.startswith("de:f:"):
                    p = float(tag[5:])
                    break
            if p is None:
                p = 1.0 - int(nmatch) / alnlen

            out.write(f"{qname}\t{qstart}\t{qend}\t{strand}\t{tname}\t"
                      f"{tstart}\t{tend}\t{alnlen}\t{mapq}\t{p:.6f}\t{jc(p):.6f}\n")
            n_out += 1

    print(f"kept {n_out}/{n_in} alignment blocks "
          f"(>= {args.min_len} bp) -> {args.out}", file=sys.stderr)


if __name__ == "__main__":
    main()
