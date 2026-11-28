#!/bin/bash
# Build a graph folder from a linear reference and haplotype assemblies: junctions every
# <spacing> bp on the reference are lifted to each haplotype (nf-LO chain + CrossMap).
#
# Usage: liftover.sh <ref.fa> <fasta_dir> <spacing_bp> <outdir>
#   fasta_dir holds one <hap>.fa per haplotype; only first sequences are used.
# Existing chain files in <outdir>/intermediates/liftover/ are reused.
# Run `make graph` in the DiGi root first.

set -euo pipefail

SCRIPT_DIR=$(dirname "$(realpath "$0")")
GRAPH_DIR=$(dirname "$SCRIPT_DIR")
TOOLS="$GRAPH_DIR/bin"

for f in "$TOOLS/CrossMap" "$TOOLS/nextflow" "$GRAPH_DIR/extra/java/bin/java" \
         "$TOOLS/junction_filter" "$TOOLS/gfa_const" "$TOOLS/node_kmer_sampler"; do
    if [ ! -x "$f" ]; then
        echo "Missing $f: run 'make graph' in the DiGi root" >&2
        exit 1
    fi
done

export PATH="$TOOLS:$PATH"
export JAVA_HOME="$GRAPH_DIR/extra/java"
export NXF_HOME="$GRAPH_DIR/extra/nextflow"

if [ $# -ne 4 ]; then
    echo "Usage: $0 <ref.fa> <fasta_dir> <spacing_bp> <outdir>" >&2
    exit 1
fi

REF=$(realpath "$1")
FASTA_DIR=$(realpath "$2")
SPACING=$3
OUTBASE=$(realpath -m "$4")

NF_LO_VERSION=${NF_LO_VERSION:-1.8.8}

if ! [[ "$SPACING" =~ ^[0-9]+$ ]] || [ "$SPACING" -eq 0 ]; then
    echo "spacing_bp must be a positive integer: $SPACING" >&2
    exit 1
fi

shopt -s nullglob
FASTAS=("$FASTA_DIR"/*.fa)
if [ ${#FASTAS[@]} -eq 0 ]; then
    echo "No .fa files in $FASTA_DIR" >&2
    exit 1
fi

seq_name() {
    grep -m 1 '^>' "$1" | awk '{ print $1 }' | tr -d '>'
}

seq_length() {
    awk '/^>/ { headers++; next }  headers == 2 { exit }  { print }' "$1" | tr -d '\r\n' | wc -c
}

WORK="$OUTBASE/intermediates"
mkdir -p "$WORK/liftover"
date

# 1. Junctions on the reference

REF_NAME=$(seq_name "$REF")
REF_LEN=$(seq_length "$REF")
JUNCTIONS="$WORK/junctions_ref.bed"

awk -v chrom="$REF_NAME" -v len="$REF_LEN" -v step="$SPACING" '
    BEGIN {
        for (pos = step; pos < len; pos += step)
            printf "%s\t%d\t%d\tgrid_%d\n", chrom, pos, pos + 1, pos
    }' > "$JUNCTIONS"

N_SRC=$(wc -l < "$JUNCTIONS")
echo "Reference $REF_NAME ($REF_LEN bp), spacing $SPACING bp: $N_SRC junctions"
if [ "$N_SRC" -eq 0 ]; then
    echo "No junctions: spacing is not smaller than the reference" >&2
    exit 1
fi

# 2.-3. nf-LO chain and CrossMap for every haplotype

# Download the nf-LO pipeline once (needs network), then run it offline
nextflow pull evotools/nf-LO -r "$NF_LO_VERSION"
export NXF_OFFLINE=1

HAPS=()
for fasta in "${FASTAS[@]}"; do
    hap=$(basename "$fasta" .fa)
    HAPS+=("$hap")
    echo "Processing: $hap"

    SAMPLE_OUT="$WORK/liftover/$hap"
    mkdir -p "$SAMPLE_OUT"
    CHAIN="$SAMPLE_OUT/chainnet/liftover.chain"

    if [ ! -s "$CHAIN" ]; then
        nextflow run evotools/nf-LO -r "$NF_LO_VERSION" \
            --source "$REF" \
            --target "$fasta" \
            --distance near \
            --aligner minimap2 \
            --no_maf \
            --outdir "$SAMPLE_OUT"
    fi

    CrossMap region "$CHAIN" "$JUNCTIONS" \
        > "$SAMPLE_OUT/${hap}_junctions_raw.bed" \
        2> "$SAMPLE_OUT/crossmap.log"

    echo "Finished: $hap"
done

# 4. Keep the junctions usable in every haplotype

junction_filter "$WORK" "$FASTA_DIR"

# 5. GFA and node k-mers (fraction and k must match scripts/process_reads.sh)

gfa_const "$WORK" "$FASTA_DIR" "$OUTBASE/graph.gfa"
node_kmer_sampler "$WORK" "$FASTA_DIR" "$OUTBASE/node_kmers_0.05_k31.tsv" 0.05 31
echo "Graph folder: $OUTBASE"
