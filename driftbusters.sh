#!/usr/bin/env bash
#
# DriftBusters: background distance distribution between two genomes.
#
#   1. BUSCO (genome mode) finds single-copy orthologs in each genome.
#   2. For orthologs shared by both genomes, the CDS are spliced out of the
#      genomes and globally aligned (mafft) -> nucleotide distance.
#      This is the VERTICAL BACKGROUND: typical divergence of inherited DNA.
#   3. minimap2 whole-genome alignment -> distance of every homologous SEGMENT.
#   4. Overlaid histogram. HGT candidates are segments far BELOW the background.
#
# Both the background and the segments are always computed.
# Metric is identical for both (p-distance + Jukes-Cantor), so they overlay.
#
# Usage:
#   ./driftbusters.sh <genomeA.fasta> <genomeB.fasta> \
#       [--lineage L] [--outdir D] [--threads N] [--mm2-preset P]
#
set -euo pipefail

usage() { awk 'NR==1{next} /^#/{sub(/^# ?/,"");print;next} {exit}' "$0"; exit 1; }

[ $# -lt 2 ] && usage
GENOME_A=$1; GENOME_B=$2; shift 2

LINEAGE=insecta_odb10
OUTDIR=results
THREADS=8
MM2_PRESET=asm20

while [ $# -gt 0 ]; do
  case "$1" in
    --lineage)    LINEAGE=$2;    shift 2;;
    --outdir)     OUTDIR=$2;     shift 2;;
    --threads)    THREADS=$2;    shift 2;;
    --mm2-preset) MM2_PRESET=$2; shift 2;;
    -h|--help)    usage;;
    *) echo "unknown arg: $1"; usage;;
  esac
done

ENV_NAME=driftbusters
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/scripts" && pwd)"
MM="micromamba run -n ${ENV_NAME}"

# absolutise paths (BUSCO/minimap2 are run from various cwds)
abspath() { echo "$(cd "$(dirname "$1")" && pwd)/$(basename "$1")"; }
GENOME_A=$(abspath "$GENOME_A")
GENOME_B=$(abspath "$GENOME_B")
mkdir -p "$OUTDIR/segments"

# 0. sanity: env present?
if ! $MM busco --version >/dev/null 2>&1; then
  echo "ERROR: micromamba env '$ENV_NAME' not found." >&2
  echo "Create it first:  micromamba env create -f environment.yml" >&2
  exit 1
fi

# 1. BUSCO on each genome (genome mode -> single-copy ortholog sequences)
for tag in A B; do
  g_var="GENOME_${tag}"
  echo ">> BUSCO on genome ${tag}"
  $MM busco -i "${!g_var}" -o "busco${tag}" -l "$LINEAGE" -m genome \
    -c "$THREADS" -f --out_path "$OUTDIR/busco" \
    --download_path "$OUTDIR/busco_downloads"
done

SCD_A="$OUTDIR/busco/buscoA/run_${LINEAGE}/busco_sequences/single_copy_busco_sequences"
SCD_B="$OUTDIR/busco/buscoB/run_${LINEAGE}/busco_sequences/single_copy_busco_sequences"

# 2. BACKGROUND: pairwise nucleotide distances over shared single-copy orthologs
echo ">> background distances (BUSCO orthologs, mafft)"
$MM python "$SCRIPT_DIR/busco_pairwise_dist.py" \
  --genomeA "$GENOME_A" --genomeB "$GENOME_B" \
  --dirA "$SCD_A" --dirB "$SCD_B" \
  --out  "$OUTDIR/busco_distances.tsv" \
  --threads "$THREADS"

# 3. SEGMENTS: whole-genome alignment -> per-segment distances
echo ">> homologous segments (minimap2 $MM2_PRESET)"
$MM minimap2 -c -x "$MM2_PRESET" -t "$THREADS" "$GENOME_B" "$GENOME_A" \
  > "$OUTDIR/segments/A_vs_B.paf"
$MM python "$SCRIPT_DIR/segment_dist.py" \
  --paf "$OUTDIR/segments/A_vs_B.paf" \
  --out "$OUTDIR/segments/segment_distances.tsv" \
  --min-len 1000

# 4. plot
echo ">> plot"
$MM python "$SCRIPT_DIR/plot_hist.py" \
  --busco    "$OUTDIR/busco_distances.tsv" \
  --segments "$OUTDIR/segments/segment_distances.tsv" \
  --out      "$OUTDIR/distance_hist.png"

echo ""
echo "DONE. Outputs in $OUTDIR/"
echo "  busco_distances.tsv              <- background (vertical) distribution"
echo "  segments/segment_distances.tsv   <- per-segment distribution"
echo "  distance_hist.png                <- overlaid histogram"
