#!/bin/bash
# run_saddle_analysis.sh
# Usage: bash run_saddle_analysis.sh [--force-balance] --genome GENOME.fasta --bin-size BIN_SIZE --outdir OUTPUT_DIR sample1.mcool sample2.mcool ...

set -e
set -o pipefail

# -----------------------
# Disable HDF5 file locking (prevents BlockingIOError on some FS)
# -----------------------
export HDF5_USE_FILE_LOCKING=FALSE

# -----------------------
# Parse arguments
# -----------------------
if [ $# -lt 5 ]; then
    echo "Usage: $0 [--force-balance] --genome GENOME.fasta --bin-size BIN_SIZE --outdir OUTDIR sample1.mcool [sample2.mcool ...]"
    exit 1
fi

FORCE_BALANCE=false
if [ "$1" == "--force-balance" ]; then
    FORCE_BALANCE=true
    shift
fi

GENOME=""
BIN_SIZE=""
OUTDIR=""
MCOOLS=()

while [[ $# -gt 0 ]]; do
    case $1 in
        --genome)
            GENOME="$2"
            shift 2
            ;;
        --bin-size)
            BIN_SIZE="$2"
            shift 2
            ;;
        --outdir)
            OUTDIR="$2"
            shift 2
            ;;
        *)
            MCOOLS+=("$1")
            shift
            ;;
    esac
done

mkdir -p "$OUTDIR"

# -----------------------
# Step 1: Check / generate GC track (BigWig)
# -----------------------
GC_TRACK="$OUTDIR/GC_content.bw"
if [ ! -f "$GC_TRACK" ]; then
    echo "GC track not found. Computing..."
    python3 - <<EOF
from pyfaidx import Fasta
import pyBigWig

fasta = Fasta("$GENOME")
bin_size = $BIN_SIZE
bw_rows = []

for chrom in fasta.keys():
    seq = str(fasta[chrom][:].seq).upper()
    chrom_len = len(seq)
    for start in range(0, chrom_len, bin_size):
        end = min(start + bin_size, chrom_len)
        window_seq = seq[start:end]
        gc = (window_seq.count("G") + window_seq.count("C")) / max(len(window_seq),1)
        bw_rows.append((chrom, start, end, gc))

bw = pyBigWig.open("$GC_TRACK", "w")
bw.addHeader([(chrom, len(fasta[chrom])) for chrom in fasta.keys()])
for chrom, start, end, gc in bw_rows:
    bw.addEntries([chrom], [start], ends=[end], values=[gc])
bw.close()
EOF
else
    echo "Using existing GC track: $GC_TRACK"
fi

# -----------------------
# Step 2: Process each mcool
# -----------------------
for MCOOL in "${MCOOLS[@]}"; do
    echo "Processing $MCOOL ..."

    RES_PATH="${MCOOL}::/resolutions/${BIN_SIZE}"

    # Step 2a: Check and balance
    if [ "$FORCE_BALANCE" = true ]; then
        echo "Force balancing $MCOOL ..."
        cooler balance "$RES_PATH" --force
    else
        WEIGHT_NAME=$(cooler info "$RES_PATH" | grep "weight_name" || echo "")
        if [ -z "$WEIGHT_NAME" ]; then
            echo "$MCOOL is not balanced. Running cooler balance..."
            cooler balance "$RES_PATH" --force
        else
            echo "$MCOOL already has balance weights. Skipping balance."
        fi
    fi

    # Step 2b: Compute eigs-cis
    EIGS_PREFIX="$OUTDIR/$(basename "$MCOOL" .mcool)_eigs"
    echo "Running: cooltools eigs-cis $RES_PATH -o $EIGS_PREFIX"
    cooltools eigs-cis "$RES_PATH" -o "$EIGS_PREFIX"

    # Step 2c: Compute expected-cis
    EXPECTED_PATH="$OUTDIR/$(basename "$MCOOL" .mcool)_expected.tsv"
    echo "Running: cooltools expected-cis $RES_PATH -o $EXPECTED_PATH"
    cooltools expected-cis "$RES_PATH" -o "$EXPECTED_PATH"

    # Step 2d: Run saddle plot with qrange
    SADDLE_PREFIX="$OUTDIR/$(basename "$MCOOL" .mcool)_saddle"
    echo "Running: cooltools saddle $RES_PATH ${EIGS_PREFIX}.cis.vecs.tsv $EXPECTED_PATH -o $SADDLE_PREFIX --contact-type cis --qrange 0.01 0.99"
    cooltools saddle "$RES_PATH" "${EIGS_PREFIX}.cis.vecs.tsv" "$EXPECTED_PATH" \
        -o "$SADDLE_PREFIX" --contact-type cis --qrange 0.01 0.99 --fig svg
done

echo "All samples processed successfully."
