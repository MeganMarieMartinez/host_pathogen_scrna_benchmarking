#!/usr/bin/env bash
# ================================================================================================
# build_dvsc_index.sh - build the two HISAT2 genome indexes that DVsc needs.
# Splits the Cell Ranger reference genome into human-only and HIV-only FASTA files, renames the HIV sequence to the ID DVsc expects, builds both indexes, and performs an alignment test.
# ================================================================================================
set -eu
 
REFDIR=${REFDIR:-/home/skyemegan/ref_dvsc} # folder where indexes are written
HG=${HG:-/home/skyemegan/ref_genomes_w_pathogen/refdata-cellranger-hg38-pEGFP-N1-HIVpNL4-3_HIVonly-4.0.0/fasta/genome.fa} # reference genome FASTA
HIV_CONTIG='HIV-1_pNL4-3' # name of HIV sequence inside the FASTA
DVSC_ID='NC_pNL43' # new name for DVsc
THREADS=8
FQ=${FQ:-$HOME/dvsc_work/preproc_25M_rep1/HIV_inf1_25M_R2_extracted.fastq.gz}   # output from preprocess_umi_tools.sh (run_dvsc.sh makes it), used for the final alignment test

mkdir -p "$REFDIR"
cd "$REFDIR"
 
#load conda environment
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate dvsc

#### Split FASTA file into Human only + HIV ####
grep 'HIV' $HG.fai # shows contig name + length
# keep the contig names, remove the HIV name
# leaves the rest as human contigs
cut -f1 $HG.fai | grep -v -x 'HIV-1_pNL4-3' > human_contigs.txt
wc -l human_contigs.txt # expect 194

# extract sequences from the FASTA
samtools faidx $HG -r human_contigs.txt > human_only.fa # first pull out the human contigs
samtools faidx $HG 'HIV-1_pNL4-3' > hiv_pNL43.fa # then HIV contig
# rename HIV sequence
sed -i "1s/.*/>${DVSC_ID}/" hiv_pNL43.fa  
grep '>' hiv_pNL43.fa # expect >NC_pNL43
grep -c '>' human_only.fa hiv_pNL43.fa # expect 194 and 1

#### Build HISAT2 Indexes ####
# both virus and host indexes can be built at the same time

# rebuild the virus index 
rm -f virus_hisat2_grch38.*.ht2

# host only
pid_host=""
if [ "$(ls host_hisat2_grch38.*.ht2 2>/dev/null | wc -l)" -eq 8 ]; then
  echo "Host index already complete; skipping host build"
else
  hisat2-build -p "$THREADS" human_only.fa host_hisat2_grch38 > host_build.log 2>&1 &
  pid_host=$!
fi

# virus + host (virus FASTA first according to DVsc README)
hisat2-build -p "$THREADS" hiv_pNL43.fa,human_only.fa virus_hisat2_grch38 > virus_build.log 2>&1 &
pid_virus=$!
 
[ -z "$pid_host" ] || wait "$pid_host"
wait "$pid_virus"
 
 # check indexes
 # expect 8 .ht2 files, print their size
for idx in host_hisat2_grch38 virus_hisat2_grch38; do
  echo "$idx: $(ls ${idx}.*.ht2 | wc -l) index files (expect 8)"
  du -ch ${idx}.*.ht2 | tail -1
done
 

#### Alignment Test With New HIV ID ####
# test that HIV reads align to new ID
# align the first 1,000,000 reads from a real sample and count how many
# align on NC_pNL43

TMP=$(mktemp -p "$HOME" test1M.XXXXXX.fastq) # make temporary file
zcat "$FQ" | head -n 4000000 > "$TMP" # keep first 4,000,000 lines (1,000,000 reads) of FASTQ
# align those reads to the virus+host index
# SAM output is piped to samtools view which drops unaligned reads
# 3rd column is the contig each read aligned to
# count the reads that aligned to NC_pNL43
N_HIV=$(hisat2 --dta -q -x "$REFDIR/virus_hisat2_grch38" -U "$TMP" --sensitive -p 4 \
  | samtools view -F 4 - | cut -f3 | grep -c -x "$DVSC_ID" || true)
rm -f "$TMP" # delete temp file
# a value greater than 0 means HIV reads align to the renamed contig, so the index works
echo "Reads aligned to $DVSC_ID in first 1M reads: $N_HIV (expect > 0)"
