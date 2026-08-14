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

if [ ${#MCOOLS[@]} -eq 0 ]; then
    echo "Error: No mcool files provided."
    exit 1
fi

mkdir -p "$OUTDIR"

# -----------------------
# Step 1: Check / generate GC track (bedGraph format)
# -----------------------
GC_TRACK="$OUTDIR/GC_content_${BIN_SIZE}.bedGraph"

if [ ! -f "$GC_TRACK" ]; then
    echo "GC track not found. Computing and mapping chromosome names..."
    
    REF_MCOOL="${MCOOLS[0]}"
    
    python3 - <<EOF
import sys
import cooler
from pyfaidx import Fasta

fasta_path = "$GENOME"
mcool_path = "${REF_MCOOL}::/resolutions/${BIN_SIZE}"
out_path = "$GC_TRACK"
bin_size = int("$BIN_SIZE")

print(f"Reading chromosome names from {mcool_path}...")
try:
    clr = cooler.Cooler(mcool_path)
    mcool_chroms = clr.chromnames
except Exception as e:
    print(f"Error reading mcool file: {e}")
    sys.exit(1)

print("Loading FASTA...")
fasta = Fasta(fasta_path)

# pair chromatin name
fasta_to_mcool = {}
for f_chrom in fasta.keys():
    f_norm = f_chrom.replace('chr', '').replace('CHR', '')
    for m_chrom in mcool_chroms:
        m_norm = m_chrom.replace('chr', '').replace('CHR', '')
        if f_norm == m_norm:
            fasta_to_mcool[f_chrom] = m_chrom
            break

print(f"Mapped {len(fasta_to_mcool)} chromosomes. Generating GC bedGraph...")

with open(out_path, "w") as f_out:
    f_out.write("chrom\tstart\tend\tGC\n")
    
    for f_chrom, m_chrom in fasta_to_mcool.items():
        seq = str(fasta[f_chrom][:].seq).upper()
        chrom_len = len(seq)
        for start in range(0, chrom_len, bin_size):
            end = min(start + bin_size, chrom_len)
            window_seq = seq[start:end]
            
            valid_len = len(window_seq) - window_seq.count('N')
            if valid_len > 0:
                gc = (window_seq.count("G") + window_seq.count("C")) / valid_len
            else:
                gc = 0.0
                
            f_out.write(f"{m_chrom}\t{start}\t{end}\t{gc}\n")
            
print("GC track generation complete.")
EOF
else
    echo "Using existing GC track: $GC_TRACK"
fi

# -----------------------
# Step 2: Process each mcool
# -----------------------
for MCOOL in "${MCOOLS[@]}"; do
    echo "----------------------------------------"
    echo "Processing $MCOOL ..."

    RES_PATH="${MCOOL}::/resolutions/${BIN_SIZE}"

    # Step 2a: Check and balance
    echo "Checking balance status for $RES_PATH ..."
    HAS_WEIGHT=$(cooler dump -t bins --header "$RES_PATH" | head -n 1 | grep -E -o "weight|KR|VC|SCALE" || echo "")

    if [ -n "$HAS_WEIGHT" ]; then
        echo "? Detected balance information (column: $HAS_WEIGHT). Skipping balancing."
    else
        echo "?? No balance information detected. Running cooler balance..."
        if [ "$FORCE_BALANCE" = true ]; then
            cooler balance "$RES_PATH" --cis-only --force
        else
            cooler balance "$RES_PATH" --cis-only
        fi
    fi

    # Step 2b: Compute eigs-cis
    EIGS_PREFIX="$OUTDIR/$(basename "$MCOOL" .mcool)_eigs"
    echo "Running: cooltools eigs-cis with GC phasing..."
    cooltools eigs-cis \
        --phasing-track "$GC_TRACK" \
        "$RES_PATH" --bigwig -o "$EIGS_PREFIX"

    # Step 2c: Compute expected-cis
    EXPECTED_PATH="$OUTDIR/$(basename "$MCOOL" .mcool)_expected.tsv"
    echo "Running: cooltools expected-cis..."
    cooltools expected-cis "$RES_PATH" -o "$EXPECTED_PATH"

    # Step 2d: Run saddle plot with qrange
    SADDLE_PREFIX="$OUTDIR/$(basename "$MCOOL" .mcool)_saddle"
    echo "Running: cooltools saddle..."
    cooltools saddle "$RES_PATH" "${EIGS_PREFIX}.cis.vecs.tsv" "$EXPECTED_PATH" \
        -o "$SADDLE_PREFIX" --contact-type cis --qrange 0.01 0.99 --fig svg
done

echo "========================================"
echo "All samples processed successfully."