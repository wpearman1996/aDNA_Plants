#!/bin/bash

# --- Configuration ---
CSV_FILE="ngsfile_DH8.csv"
# Point these to your R1 and R2 files. Globs are supported if you have multiple chunks.
R1_INPUT="DH8_FKDN240548995-1A_HNNKTDRX5_L2_1.fq.gz"
R2_INPUT="DH8_FKDN240548995-1A_HNNKTDRX5_L2_2.fq.gz"

# --- Step 1: Generate the Barcode FASTA file ---
# This script extracts the sample name and the first barcode from the CSV.
# It uses '^NNNN' to match the 4bp random stagger at the start of the read.
echo "Extracting barcodes from $CSV_FILE..."
awk -F',' 'NR>1 {
    split($4, tags, ":"); 
    print ">" $3 "\n^NNNN" tags[1]
}' "$CSV_FILE" > demux_barcodes.fasta

# --- Step 2: Run Cutadapt for Demultiplexing ---
# -g and -G: Look for barcodes at the start of R1 and R2 respectively.
# --pair-adapters: Ensures both R1 and R2 match the same sample barcode.
# -e 0.1: Allows roughly 1 mismatch in the 12bp barcode.
# --overlap 16: Requires the full 4bp+12bp sequence to match.
# -o and -p: Output filename patterns (using the sample name from FASTA).
echo "Starting demultiplexing..."
cutadapt \
    -g "file:demux_barcodes.fasta" \
    -G "file:demux_barcodes.fasta" \
    --pair-adapters \
    -e 0.1 \
    --overlap 16 \
    --action=trim \
    -o "demux_{name}_R1.fastq.gz" \
    -p "demux_{name}_R2.fastq.gz" \
    "$R1_INPUT" "$R2_INPUT" \
    > demux_report.txt

echo "------------------------------------------------"
echo "Demultiplexing complete!"
echo "Check 'demux_report.txt' for sample counts."
echo "Demultiplexed files are named: demux_[SampleName]_R1.fastq.gz"