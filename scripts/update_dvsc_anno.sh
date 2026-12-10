#!/usr/bin/env bash

# ================================================================================================
# update_dvsc_anno.sh - add the HIV genome to DVsc's virus annotation table
# ================================================================================================

set -eu
 
cd ~/dvsc_work
HG=${HG:-/home/skyemegan/ref_genomes_w_pathogen/refdata-cellranger-hg38-pEGFP-N1-HIVpNL4-3_HIVonly-4.0.0/fasta/genome.fa} # genome FASTA the contains the HIV contig
HIV_CONTIG='HIV-1_pNL4-3' # contig name in the Cell Ranger FASTA
DVSC_ID='NC_pNL43' # must match build_dvsc_index.sh
 
# start from a new copy of DVsc's table, so the HIV row is never added twice
cp ~/DVsc/anno.txt anno_hiv.txt
# show any HIV rows already in the table
# NC_001802 is the RefSeq accession of the HIV-1 ref genome 
grep -n -i -E "immunodeficiency|NC_001802" anno_hiv.txt || echo "No existing HIV rows in anno.txt"
 
# make sure the file ends in a newline so the new row isn't added onto the last one
if [ -n "$(tail -c1 anno_hiv.txt)" ]; then
  echo >> anno_hiv.txt
fi

# print column 2 of the line whose column 1 equals the HIV contig name
LEN=$(awk -v c="$HIV_CONTIG" '$1==c{print $2}' "$HG.fai")
# error if contig not found
if [ -z "$LEN" ]; then
  echo "ERROR: $HIV_CONTIG not found in $HG.fai" >&2
  exit 1
fi
# display length found
echo "length = $LEN"
 
# append a tab-separated row in the layout:
# ID, genome length, virus name, complete genome, refseq
printf '%s\t%s\tHuman immunodeficiency virus 1\tcomplete genome\trefseq\n' "$DVSC_ID" "$LEN" >> anno_hiv.txt
# show last two rows
tail -2 anno_hiv.txt | cat -A | cut -c1-120 
 