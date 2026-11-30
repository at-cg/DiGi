#!/bin/bash

# Sample the k-mers of every graph node from the segment sequences of the GFA.
# Usage: bash process_graph.sh <graph.gfa> <out_dir>
#   graph.gfa: graph file (construct_graph/scripts/liftover.sh)
# -> <out_dir>/node_kmers_0.05_k31.{tsv,params}

set -euo pipefail

GFA="$1"
OUTDIR="$2"
fraction=0.05  # same as the read k-mers (process_reads.sh)
k=31

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
BIN="$ROOT/bin/node_kmer_sampler"
[ -x "$BIN" ] || { echo "missing $BIN, run make in $ROOT first" >&2; exit 1; }
[ -s "$GFA" ] || { echo "missing $GFA" >&2; exit 1; }
mkdir -p "$OUTDIR"

# Skip if this exact run already finished. The stamp is removed first and written
# last, so an interrupted run never counts as done.
out="$OUTDIR/node_kmers_${fraction}_k${k}.tsv"
stamp="${out%.tsv}.params"
params=$(
  realpath "$GFA"
  stat -L -c '%s %Y' "$GFA"
  echo "fraction=$fraction k=$k"
  cat "$0" "$BIN" | md5sum
)
if [ -s "$out" ] && [ -f "$stamp" ] && [ "$(cat "$stamp")" = "$params" ]; then
  echo "Graph and k-mer settings unchanged, skipping graph processing"
  echo "Node k-mers: $out"
  exit 0
fi
rm -f "$stamp"

echo "Sampling node k-mers (fraction $fraction, k=$k)..."
"$BIN" "$GFA" "$out.tmp" "$fraction" "$k" \
  && [ -s "$out.tmp" ] && mv "$out.tmp" "$out" \
  || { echo "node k-mer sampling failed for $GFA" >&2; rm -f "$out.tmp"; exit 1; }

printf '%s\n' "$params" > "$stamp"
echo "Node k-mers: $out"
