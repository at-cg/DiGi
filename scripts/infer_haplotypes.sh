#!/bin/bash

# Usage: bash infer_haplotypes.sh -r1 <R1.fastq[.gz]> -r2 <R2.fastq[.gz]> -gfa <graph.gfa> -outdir <out_dir>
#                                 -outname <prefix> [-R <recombination_per_haplotype>]
#   r1, r2: paired-end reads filtered to the MHC region
#   gfa: graph file (construct_graph/scripts/liftover.sh)
#   outname: prefix of the output files
#   R: maximum switches between reference haplotypes per inferred haplotype (default 10)
#   THREADS, C1 and C2 can be set as environment variables. C1 and C2 default to cost
#   parameters estimated from the reads' coverage and length (see run_iqp.sh).
#   Needs bin/dip_iqp (make) and a Gurobi license.
# -> <out_dir>/<prefix>_{hap1,hap2}.fa, <out_dir>/graph (node k-mers), <out_dir>/reads (read k-mers)

set -euo pipefail

usage() {
  local PROG
  PROG="$(basename "$0")"
  cat >&2 <<EOF
Infer the two MHC haplotypes of a sample from paired-end reads.

Usage: $PROG -r1 <read1.fq> -r2 <read2.fq> -gfa <graph.gfa> -outdir <dir> -outname <prefix> [-R <int>]

Required:
  -r1, -r2    paired-end reads (FASTQ, optionally gzipped) filtered to the MHC region
  -gfa        pangenome graph in GFA format, with node sequences
  -outdir     output directory
  -outname    prefix of the output files
Optional:
  -R          max switches between reference haplotypes per inferred haplotype (default 10)
  -h, --help  show this help
EOF
exit 1
}

R1=""
R2=""
GFA=""
OUTDIR=""
SAMPLE=""
while [ $# -gt 0 ]; do
    [ $# -ge 2 ] || usage
    case "$1" in
        -r1) R1="$2" ;;
        -r2) R2="$2" ;;
        -gfa) GFA="$2" ;;
        -outdir) OUTDIR="$2" ;;
        -outname) SAMPLE="$2" ;;
        -R) export R="$2" ;;
        *) usage ;;
    esac
    shift 2
done
[ -n "$R1" ] && [ -n "$R2" ] && [ -n "$GFA" ] && [ -n "$OUTDIR" ] && [ -n "$SAMPLE" ] || usage

ROOT="$(cd "$(dirname "$0")/.." && pwd)"

# Fail before read processing if the graph is not there
[ -s "$GFA" ] || { echo "missing $GFA" >&2; exit 1; }

echo "Read input files: $R1, $R2"
echo "=== Step 1/3: Graph processing ==="
bash "$ROOT/scripts/process_graph.sh" "$GFA" "$OUTDIR/graph"
echo "=== Step 2/3: Read processing ==="
bash "$ROOT/scripts/process_reads.sh" "$R1" "$R2" "$SAMPLE" "$OUTDIR/reads"
echo "=== Step 3/3: Diploid inference ==="
bash "$ROOT/scripts/run_iqp.sh" "$GFA" "$OUTDIR/graph" "$OUTDIR/reads" "$SAMPLE" "$OUTDIR"

echo "=== Done in ${SECONDS}s ==="
