# DriftBusters

Background distance modeling from BUSCO genes for detecting genomic outliers,
including candidates for horizontal transfer.

DriftBusters builds the **background distribution of genetic distances** between
two genomes from single-copy BUSCO orthologs, plus the distribution of distances
over every homologous segment (minimap2). The background is the typical
divergence of vertically inherited DNA; outliers far below it — segments much
more similar than any inherited sequence — are horizontal-transfer (HGT)
candidates.

Only two nucleotide FASTA assemblies are needed — no annotation. BUSCO finds the
marker genes itself.

> **On the name:** "drift" here is shorthand for the background of *vertical
> divergence* accumulated over time, not strictly genetic drift — the BUSCO
> orthologs used for the background are largely under purifying selection.

## 1. Install the environment

```bash
micromamba env create -f environment.yml      # or: conda env create -f environment.yml
```

The scripts run inside the env via `micromamba run -n driftbusters`, so you do
**not** need to activate it manually.

## 2. Run

```bash
./driftbusters.sh <genomeA.fasta> <genomeB.fasta> \
    --lineage lepidoptera_odb10 \
    --outdir results \
    --threads 8
```

Both the background (BUSCO) and the homologous segments (minimap2) are always
computed.

| Argument       | Meaning                                            | Default        |
|----------------|----------------------------------------------------|----------------|
| `--lineage`    | BUSCO lineage (`insecta_odb10`, `lepidoptera_odb10`, `diptera_odb10`, ...) — use the narrowest clade containing both species for more genes | `insecta_odb10` |
| `--outdir`     | output directory                                   | `results`      |
| `--threads`    | CPU threads                                         | `8`            |
| `--mm2-preset` | minimap2 asm preset (`asm5`/`asm10`/`asm20`)       | `asm20`        |

BUSCO downloads the lineage dataset on first use (needs internet).

## 3. Output

```
results/
├── busco_distances.tsv          <- BACKGROUND (main output)
│                                    busco_id, lenA, lenB, aln_len, n_diff, pdist, jc_dist
├── distance_hist.png            <- overlaid histogram (background vs segments)
├── segments/
│   ├── A_vs_B.paf
│   └── segment_distances.tsv    <- per-segment distances
├── busco/buscoA, busco/buscoB   <- raw BUSCO runs (.faa, .gff, short_summary.txt)
└── busco_downloads/             <- cached BUSCO lineage dataset
```

Use the `jc_dist` column. `pdist` is the raw proportion of differing sites;
`jc_dist` is the Jukes-Cantor-corrected distance.

## Method

1. **BUSCO** (genome mode) independently locates single-copy ortholog genes in
   each genome using protein-to-genome search (miniprot).
2. For orthologs present in **both** genomes, the CDS is spliced out of each
   genome from the BUSCO `.gff` coordinates (`pyfaidx`), and the two are aligned
   **globally with mafft**. Distance = p-distance + Jukes-Cantor correction.
3. **minimap2** aligns genome A onto genome B; each alignment block's
   gap-compensated divergence (`de`) gives the segment distance (same metric).
4. The two distributions are plotted together; segments far below the BUSCO
   background are HGT candidates.

> **Why mafft and not minimap2 for the background:** above ~20% divergence
> minimap2 fails to align most orthologs (in testing on two Lepidoptera ~42%
> diverged it recovered only 0.6% of BUSCO pairs). Global alignment with mafft
> aligns even highly diverged orthologs, so the background is unbiased.

> **Reading the histogram:** the segment distribution is biased toward low
> divergence (minimap2 only reports homology up to the preset's ceiling and only
> the most conserved fraction of the genome aligns), so "segments below the
> background median" is expected and is **not** by itself evidence of HGT. The
> meaningful signal is the extreme left tail of segments — distances below the
> **minimum** of the background, i.e. more similar than any vertically inherited
> sequence between the two species.

## Layout

```
DriftBusters/
├── environment.yml
├── driftbusters.sh              # entry point
├── scripts/
│   ├── busco_pairwise_dist.py   # background: BUSCO ortholog nt distances (mafft)
│   ├── segment_dist.py          # homologous segment distances (minimap2)
│   └── plot_hist.py             # histogram
└── README.md
```
