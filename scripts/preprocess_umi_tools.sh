#!/usr/bin/env bash

# ================================================================================================
# preprocess_umi_tools.sh - find the real cells and move each read's cell barcode + UMI into its name (for DVsc)
# ================================================================================================

set -eu
 
# activate conda environment for umi_tools
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate umitools

SHARED=${SHARED:-/home/skyemegan} # folder containing FASTQ slices
OUT=${OUT:-$HOME/dvsc_work/preproc} # output folder, from setup_dvsc.sh
# layout of read 1 (26 bp)
# C = one base of the cell barcode (16)
# N = one base of the UMI (10)
PATTERN=CCCCCCCCCCCCCCCCNNNNNNNNNN
SIZE=${SIZE:-25M}
REP=${REP:-1}   # replicate number written to timing.tsv
WRAP=${WRAP:-$HOME/host_pathogen_scrna_benchmarking/scripts/time_wrapper.sh}   # timing wrapper
# create output folder
mkdir -p "$OUT" && cd "$OUT"

log() { echo "[$(date '+%F %T')] $*"; }
SECONDS=0

# function to process a single sample
run_sample() {   # run_sample <label> <folder in $SHARED> <SRR id>
  label=$1; dir=$SHARED/$2; srr=$3
  R1=$dir/${srr}_${SIZE}_1.fastq
  R2=$dir/${srr}_${SIZE}_2.fastq
 
  # if output already exists, skip this sample
  if [ -s "${label}_R2_extracted.fastq.gz" ]; then
    echo "Skipping $label: ${label}_R2_extracted.fastq.gz already exists"
    return
  fi
  
  # Step 1: Whitelist
  # read the barcodes in R1 and determine which barcodes belong to real cells

  # --stdin read R1
  # --bc-pattern find barcode in each read
  # --plot-prefix saves barcode count plots
  # --log2stderr logging
  log "[$label] umi_tools whitelist starting"
  STAGE=umi_whitelist THREADS=1 REP=$REP bash "$WRAP" DVsc "$label" \
    umi_tools whitelist --stdin "$R1" --bc-pattern=$PATTERN \
    --plot-prefix="$label" --log2stderr > "${label}_whitelist.txt"
  # also display number of cells found (lines of whitelist file)
  log "[$label] whitelist done: $(wc -l < "${label}_whitelist.txt") barcodes (elapsed ${SECONDS}s)"
 
 # Step 2: Extract
 # For every read pair, remove barcode + UMI from R1 and append them to the name of the R2 read,
 # keeping only reads that have a barcode in the whitelist
  log "[$label] umi_tools extract starting"
  STAGE=umi_extract THREADS=1 REP=$REP bash "$WRAP" DVsc "$label" \
    umi_tools extract --bc-pattern=$PATTERN \
    --stdin "$R1" --stdout "${label}_R1_extracted.fastq.gz" \
    --read2-in "$R2" --read2-out "${label}_R2_extracted.fastq.gz" \
    --filter-cell-barcode --whitelist="${label}_whitelist.txt" --log2stderr
  log "[$label] extract done (elapsed ${SECONDS}s)"
}
 
# ONLY=<SRR id> runs just that sample
ONLY=${ONLY:-}
# run infected sample
if [ -z "$ONLY" ] || [ "$ONLY" = SRR6825024 ]; then
  run_sample HIV_inf1_${SIZE}   ${DIR_INF:-HIV_Infected_1_SRR6825024}   SRR6825024
fi
# run uninfected sample
if [ -z "$ONLY" ] || [ "$ONLY" = SRR6825026 ]; then
  run_sample HIV_uninf1_${SIZE} ${DIR_UNINF:-HIV_Uninfected_1_SRR6825026} SRR6825026
fi