#!/usr/bin/env python3
"""
Overlay the vertical-background (BUSCO) distance distribution and the
per-segment (test) distribution, and flag the HGT-candidate zone.

The BUSCO peak = expected divergence for vertically inherited DNA between the
two species. Segments piling up to the LEFT of it (much more similar than the
species split allows) are horizontal-transfer candidates.
"""
import argparse
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--busco", required=True)
    ap.add_argument("--segments", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--metric", default="jc_dist", choices=["jc_dist", "pdist"])
    args = ap.parse_args()

    busco = pd.read_csv(args.busco, sep="\t")
    seg = pd.read_csv(args.segments, sep="\t")

    b = busco[args.metric].replace([np.inf, -np.inf], np.nan).dropna()
    s = seg[args.metric].replace([np.inf, -np.inf], np.nan).dropna()

    # background reference points
    b_median = float(b.median())
    # the MINIMUM vertical divergence is the principled HGT floor: no vertically
    # inherited sequence between these two species is more similar than this, so
    # anything below it is anomalously similar = horizontal-transfer candidate.
    b_p05 = float(b.min())

    fig, ax = plt.subplots(figsize=(9, 5.5))
    hi = max(b.max() if len(b) else 0, s.max() if len(s) else 0, 0.01)
    bins = np.linspace(0, hi, 60)

    ax.hist(b, bins=bins, density=True, alpha=0.55, color="#377eb8",
            label=f"BUSCO genes (vertical background), n={len(b)}")
    if len(s):
        ax.hist(s, bins=bins, density=True, alpha=0.55, color="#e41a1c",
                label=f"homologous segments (test), n={len(s)}")

    ax.axvline(b_median, color="#377eb8", ls="--", lw=1.5,
               label=f"background median = {b_median:.3f}")
    ax.axvline(b_p05, color="black", ls=":", lw=1.5,
               label=f"background minimum = {b_p05:.3f}  (HGT floor)")
    ax.axvspan(0, b_p05, color="orange", alpha=0.12)

    ax.set_xlabel(f"distance ({args.metric})")
    ax.set_ylabel("density")
    ax.set_title("Genetic-distance distribution: vertical background vs homologous segments")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(args.out, dpi=150)
    print(f"saved plot -> {args.out}")

    # candidate segments below the background left tail
    if len(s):
        cand = seg[seg[args.metric] < b_p05]
        cand_out = args.out.rsplit(".", 1)[0] + "_hgt_candidates.tsv"
        cand.sort_values(args.metric).to_csv(cand_out, sep="\t", index=False)
        print(f"\nbackground median {args.metric} : {b_median:.4f}")
        print(f"background 5th pct (cutoff)   : {b_p05:.4f}")
        print(f"segments below cutoff        : {len(cand)} / {len(seg)} "
              f"-> {cand_out}")


if __name__ == "__main__":
    main()
