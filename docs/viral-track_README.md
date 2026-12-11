# Viral-Track Installation and Usage

Build Viral-Track environment:

```
conda env create -f envs/viral-track.yml
```

## Creation of Index and Annotation File
### STAR Index

Create STAR index for both host and virus reference genomes:
```
mkdir /path/to/index
STAR --runThreadN N --runMode genomeGenerate --genomeDir /path/to/index --genomeFastaFiles /path/to/Virusite_file.fa  /path/to/Host_genome.fa 
```

Command to create STAR index for our analysis:
```
STAR --runThreadN 4 --runMode genomeGenerate --genomeDir star_index --genomeFastaFiles data/hiv_genome/pNL4-3renamed_HIVonly.fa /home/skyemegan/refdata-gex-GRCh38-2024-A/fasta/genome.fa
```
### Annotation File

Viral-track requires an annotation file that lists all the viruses included in the index and their genome length. The annotation file including the EGFP-tagged HIV genome can be found at ```data/viraltrack_files/viral_track_annotation.txt```

## Data Preprocessing and Required Files

UMI Tools is used to begin demultiplexing the raw fastq data. Note: the cell barcode pattern argument below is specific to our 10x style read structure.

Step 1: Identify correct cell barcodes:
```
umi_tools whitelist --stdin /path/to/forward_read \
                    --bc-pattern CCCCCCCCCCCCCCCCNNNNNNNNNN \
                    --log2stderr > whitelist.txt
```

Step 2: Extract barcodes and UMIs and add to read names:
```         
umi_tools extract --bc-pattern=CCCCCCCCCCCCCCCCNNNNNNNNNN \
                  --stdin /path/to/forward_read \
                  --stdout /path/to/forward_read_extracted \
                  --read2-in /path/to/reverse_read \
                  --read2-out /path/to/reverse_read_extracted \
                  --whitelist whitelist.txt
```

The preprocessing used for the 25M subsets of SRR6825024 and SRR6825026 is in ```scripts/viral_track_preprocessing.sh``` and can serve as an example file. Edit the input FASTQ paths before running it elsewhere.

### Parameter file

Viral-Track requires a parameter file with the required format below:
```
N_thread=N
Output_directory="/path/to/output/directory"
Index_genome="/path/to/index/genome"
Viral_annotation_file="/path/to/viral/annotationfile"
Name_run="run name"
Load_STAR_module=FALSE
Load_samtools_module=FALSE
Load_stringtie_module=FALSE
Minimal_read_mapped=50
```

The parameter files used for the 25M runs are in ```data/viraltrack_files```. They contain absolute paths from the original run; the STAR index and annotation file paths are in the same place), so edit `Output_directory`, `Index_genome` and `Viral_annotation_file` before reusing them. The runs used `N_thread=8` and `Minimal_read_mapped=50`. Parameter and target files for the 10M and 5M runs are not in the repository.
### Target file

Viral-Track requires a target file including the path of each reverse read resulting from the UMI tools preprocessing.
The target files used for the 25M runs are in ```data/viraltrack_files``` (they also contain absolute paths that need editing).

## Edits to Original Viral-Track Files

The original Viral-Track files (from https://github.com/PierreBSC/Viral-Track) were edited for usability. The edited scripts are in `scripts/`.

| Original Script                   | Edited Script                 | Edit Reason                                                      |
| --------------------------------- | ----------------------------- | ---------------------------------------------------------------- |
| Viral_Track_scanning.R            | edited_Viral_Track_scanning.R | Data structure mismatched: removed unnecessary conditional check |
| Viral_Track_cell_demultiplexing.R | edited_VT_demux.R             | Improper gtf file creation: fixed overwriting issue              |

## Running Viral-Track
Step 1: Scanning
```
Rscript scripts/edited_Viral_Track_scanning.R /path/to/parameters.txt /path/to/target_file.txt
```
Step 2: Demultiplexing
```
 Rscript scripts/edited_VT_demux.R /path/to/parameters.txt /path/to/target_file.txt
```

The script ```scripts/run_viraltrack_testdata.sh``` runs both Viral-Track steps on the 25M subsets of SRR6825024 and SRR6825026 and serves as an example file. It uses relative paths (`./edited_...R` and `../data/viraltrack_files/...`), so run it from inside `scripts/`.
## Output

For the purposes of this analysis, the only output of interest are:
* `expression_table.tsv`: UMI table with associated pathogen counts

The expression table is not named the same by every run; our copies are `SRR6825024-25M-VT-expression_table.tsv` (infected) and `SRR6825026-25M_Expression_table.tsv` (uninfected).

## Scoring and timing

To turn an expression table into the per-cell table used for scoring (in an environment that has pandas, such as `conda activate dvsc`):

```
python scripts/hiv_counts.py viraltrack \
  --expression_table /path/to/SRR6825024-25M-VT-expression_table.tsv \
  --out results/scoring/calls_ViralTrack_SRR6825024_25M.tsv
```
See "Truth Tables and Scoring" in the main README.

Viral-Track runs in two steps, so each step is timed separately (`viraltrack_scanning` and `viraltrack_demux` in `results/timing.tsv`). The time is the sum of the two steps and the peak memory is the larger of the two. To time a step, put `time_wrapper.sh` in front of the command:

```
STAGE=viraltrack_scanning REP=1 THREADS=8 bash scripts/time_wrapper.sh ViralTrack HIV_inf1_25M \
  Rscript scripts/edited_Viral_Track_scanning.R /path/to/parameters.txt /path/to/target_file.txt
```
(use `STAGE=viraltrack_demux` and `edited_VT_demux.R` for the second step).
