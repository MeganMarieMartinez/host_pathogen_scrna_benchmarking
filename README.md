# Benchmarking Pathogen Detection Tools for Single-Cell RNA-Seq Data

Skye La Rosa & Megan Martinez

BIOI 500 | Dr. Heather Wheeler | Loyola University Chicago

## Overview

This project aims to benchmark four tools that detect and quantify pathogen reads in 10x single-cell RNA-seq data. We compare them on accuracy (sensitivity and false-positive rate), run time, and peak memory.

The RNA-seq data comes from Bradley et al. 2018, using HIV-infected and uninfected CD4 T cells (infected donor 1 = SRR6825024, uninfected donor 1 = SRR6825026). Each sample was subsampled to 25 million read pairs, and smaller 10 million and 5 million read-pair slices were sampled from those to test how run time and memory scale. Accuracy in the paper is reported at 25M; scores for all three depths are in `results/scoring/`.

| Tool | Approach in one line | Run by | Docs |
| --- | --- | --- | --- |
| DVsc | fastp trim, HISAT2 against host then virus index, Snakemake pipeline | Skye | `docs/DVsc_README.md` |
| PathogenTrack | STAR host removal, then Kraken2 k-mer classification of unmapped reads | Skye | `docs/PathogenTrack_README.md` |
| scPathoQuant | Cell Ranger unmapped reads, bbmap/bowtie2 to the pathogen, UMI counts | Megan | `docs/scpathoquant_README.md` |
| Viral-Track | STAR host+virus alignment, StringTie, UMI-tools | Megan | `docs/viral-track_README.md` |

# Repository Layout

```
README.md                  this file
data/hiv_genome/           HIV-1 pNL4-3 FASTA (pNL4-3renamed_HIVonly.fa) and GTF used by scPathoQuant and Viral-Track
data/raw/                  a 200,000-read-pair example FASTQ pair (R1 and R2) of SRR6825024, for quick tests
data/viraltrack_files/     Viral-Track annotation file, plus parameter and target files for the 25M runs
data/EGFP.fa, EGFP.gtf     EGFP coding sequence and annotation added to the truth reference
docs/                      one README per tool, plus cellranger_preprocessing.md
envs/                      exported conda environments (one per tool, plus download and r-figures)
scripts/                   every script used for the results (see "Reproducing the Results")
results/timing.tsv         run time and memory of every timed step
results/scoring/           truth tables, per-tool call tables, scores, call-threshold sweep, tool agreement
results/figures/           figures made by scripts/make_figures.R (paper Figures 1 to 3)
dvsc_changes.patch         edits to upstream DVsc (see docs/DVsc_README.md)
```

# Data Sources

| Data                                                                   | Source                                                                                                                                                                                                                                                                                                                                                                                                                                                        |
| ---------------------------------------------------------------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| HIV scRNA-seq reads                                                    | Bradley et al. 2018, [SRP134859](https://www.ncbi.nlm.nih.gov/sra?term=SRP134859) / BioProject [PRJNA437838](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA437838). Infected donor 1 = [SRR6825024](https://www.ncbi.nlm.nih.gov/sra/SRR6825024), uninfected donor 1 = [SRR6825026](https://www.ncbi.nlm.nih.gov/sra/SRR6825026)                                                                                                                               |
| Human reference  | 10x `refdata-gex-GRCh38-2024-A`, [10x downloads](https://www.10xgenomics.com/support/software/cell-ranger/downloads#reference-downloads)                                                                                                                                                                                                                                                                                                                      |
| NCBI taxonomy for Kraken2                                              | [taxdump.tar.gz](https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.gz)                                                                                                                                                                                                                                                                                                                                                                                    |
| Human + HIV-1 pNL4-3 reference | `refdata-cellranger-hg38-pEGFP-N1-HIVpNL4-3_HIVonly-4.0.0`. Built with cellranger mkref (cellranger-10.1.0). It combines the human GRCh38 genome from 10x refdata-gex-GRCh38-2024-A and its annotation with the HIV-1 pNL4-3 contig and annotation from the scPathoQuant test set (data/hiv_genome/).|
| EGFP FASTA/GTF | `data/EGFP.fa` and `EGFP.gtf` See below for details. |

The EGFP files are the standard EGFP coding sequence from pEGFP-N1 plus an annotation file. SEQ is the 720-base EGFP coding sequence on one line (the sequence in data/EGFP.fa); the repository already contains the finished files, so you only need this to regenerate them:

```bash
printf '>EGFP\n%s\n' "$SEQ" | fold -w 60 > EGFP.fa
LEN=$(awk '!/^>/{n+=length($0)} END{print n}' EGFP.fa)      # expect 720
ATTR='gene_id "EGFP"; gene_version "1"; gene_name "EGFP"; gene_source "custom"; gene_biotype "protein_coding";'
TATTR="$ATTR transcript_id \"EGFP\"; transcript_version \"1\"; transcript_name \"EGFP\"; transcript_source \"custom\"; transcript_biotype \"protein_coding\";"
{ printf 'EGFP\tcustom\tgene\t1\t%s\t.\t+\t.\t%s\n' "$LEN" "$ATTR"
  printf 'EGFP\tcustom\ttranscript\t1\t%s\t.\t+\t.\t%s\n' "$LEN" "$TATTR"
  printf 'EGFP\tcustom\texon\t1\t%s\t.\t+\t.\t%s exon_number "1"; exon_id "EGFP.1"; exon_version "1";\n' "$LEN" "$TATTR"; } > EGFP.gtf
```

Chemistry: 10x v2. Read 1 is 26 bp (16 bp cell barcode + 10 bp UMI); read 2 is 98 bp cDNA.
## Downloading and Subsampling

The script `scripts/download.sh` documents how slices were made from each sample. The script makes one 25M slice per sample by combining a series of "chunks". The script works as follows:

1. `prefetch` downloads the `.sra` file.
2. The run is converted in chunks of 20,000,000 spots with `fastq-dump -N <start> -X <end> --split-files`.
3. Each chunk is subsampled with `seqtk sample -s <100 + chunk index>`, using the same seed for both mates so pairs stay in sync. The number kept per chunk is proportional to its size, so the chunks add up to exactly 25,000,000 pairs.
4. The chunks are concatenated into `<SRR>_25M_1.fastq` and `<SRR>_25M_2.fastq`, and the script checks the line count (4 × 25,000,000), that R1 and R2 read names match, and the read lengths (26 and 98).

The infected and uninfected slices are made the same way. Parameters can be changed through environment variables (`N`, `TAG`, `CHUNK`, `JOBS`, `SEED`, `SHARED`) which are explained in the script.

> [!NOTE]
> The slices were generated with the system SRA tools (`prefetch` 3.0.3) and seqtk 1.5; `envs/download.yml` provides sra-tools 3.4.1 and seqtk 1.5.

`scripts/make_slices.sh` makes the 10M and 5M read-pair slices by sampling **from the 25M slice** (10M from 25M, then 5M from 10M, `seqtk sample -s 100` on both mates) and gzips them into Cell Ranger-style names under `~/cellranger_work/fastq_<TAG>/`. It needs the 25M Cell Ranger run first (it stops if `barcodes_<SRR>-25M.tsv` is missing). Each depth then gets its own Cell Ranger run, which gives that depth's truth and PathogenTrack cell list: `TAG=10M bash scripts/cellranger_barcodes.sh`, then `TAG=5M bash scripts/cellranger_barcodes.sh`. The 10M and 5M depths do not reuse the 25M cell list.

# Software

| Software      | Version                                                                     | Source                                                             |
| ------------- | --------------------------------------------------------------------------- | ------------------------------------------------------------------ |
| DVsc          | commit `16e60b5eac7a469f80bed91308b99440613ae380` + `dvsc_changes.patch`    | https://github.com/madisonglad/DVsc                                |
| PathogenTrack | 0.2.3 (PyPI)                                                                | https://github.com/ncrna/PathogenTrack                             |
| scPathoQuant  | commit `0cf9958`                                                            | https://github.com/galelab/scPathoQuant                            |
| Viral-Track   | 1.0                                                                         | https://github.com/PierreBSC/Viral-Track                           |
| Cell Ranger   | 10.1.0                                                                      | https://www.10xgenomics.com/support/software/cell-ranger/downloads |
| STAR          | 2.7.10b                                                                     | https://github.com/alexdobin/STAR                                  |
| Kraken2       | 2.1.3                                                                       | https://github.com/DerrickWood/kraken2                             |
| fastp         | 0.22.0                                                                      | https://github.com/OpenGene/fastp                                  |
| HISAT2        | 2.2.3                                                                       | https://daehwankimlab.github.io/hisat2/                            |
| samtools      | 1.21 (`dvsc` env); 1.24 (`viral-track` env)                                 | https://www.htslib.org/                                            |
| StringTie     | 2.1.7 (`dvsc` env); 3.0.3 (`viral-track` env)                               | https://github.com/gpertea/stringtie                               |
| Snakemake     | 9.27.0                                                                      | https://snakemake.github.io/                                       |
| UMI-tools     | 1.1.0 (`umitools` env); 1.1.6 (`viral-track` env)                           | https://github.com/CGATOxford/UMI-tools                            |
| BBMap         | 38.90 (`envs/scpathoquant.yml`)                                             | https://sourceforge.net/projects/bbmap/                            |
| HTSeq         | 2.0.5 (`envs/scpathoquant.yml`)                                             | https://github.com/htseq/htseq                                     |
| seqtk         | 1.5                                                                         | https://github.com/lh3/seqtk                                       |
| SRA Toolkit   | 3.0.3 (used for the slices; `envs/download.yml` has 3.4.1)                  | https://github.com/ncbi/sra-tools                                  |
| Python        | 3.11.9 (`dvsc`, `pathogentrack`); 3.6.15 (`umitools`); 3.12 (`viral-track`) | https://www.python.org/                                            |
| R             | 4.5.3 (`r-figures` env); 4.3.3 (`viral-track` env)                          | https://www.r-project.org/                                         |
| tidyverse     | 2.0.0                                                                       | https://www.tidyverse.org/                                         |
| ggplot2       | 4.0.5                                                                       | https://ggplot2.tidyverse.org/                                     |
| dplyr         | 1.2.1                                                                       | https://dplyr.tidyverse.org/                                       |
| readr         | 2.2.0                                                                       | https://readr.tidyverse.org/                                       |
# Installation Guides

1. **Clone the repo and create conda environments.** Clone it into your home folder (the scripts default to `~/host_pathogen_scrna_benchmarking`; override with `WRAP`, `SCRIPTS` or `RESULTS_DIR`). Separate conda environments were used for different tools. The environments used were exported using `scripts/export_envs.sh` and can easily be recreated:

````bash
git clone https://github.com/MeganMarieMartinez/host_pathogen_scrna_benchmarking.git ~/host_pathogen_scrna_benchmarking
cd ~/host_pathogen_scrna_benchmarking
conda env create -f envs/download.yml      # SRA Toolkit and seqtk (download.sh, make_slices.sh)
conda env create -f envs/dvsc.yml          # DVsc, plus pandas for hiv_counts.py
conda env create -f envs/umitools.yml      # UMI-tools (Python 3.6)
conda env create -f envs/pathogentrack.yml # PathogenTrack, STAR, Kraken2, fastp
conda env create -f envs/viral-track.yml   # Viral-Track (R, STAR, StringTie, samtools, UMI-tools)
conda env create -f envs/r-figures.yml     # R and tidyverse, only needed for scripts/make_figures.R
````
> [!NOTE] 
> scPathoQuant is installed from its own repository: see `docs/scpathoquant_README.md`. `envs/scpathoquant.yml` is a dependency list only (it does not install the `scpathoquant` command).

2. **Install Cell Ranger.** See `docs/cellranger_preprocessing.md` for a more in-depth guide.
3. **Install the data tools.** `scripts/download.sh` needs `prefetch`, `srapath`, `sra-stat`, `fastq-dump` and `seqtk` on the `PATH`.  Create the environment with `conda env create -f envs/download.yml` and run `conda activate download` before running it.

4. **Per-tool setup:**
	- **DVsc**: `docs/DVsc_README.md`
	- **PathogenTrack**: `docs/PathogenTrack_README.md`
	- **scPathoQuant**: `docs/scpathoquant_README.md`
	- **Viral-Track**: `docs/viral-track_README.md`

# Reproducing the Results

Run the steps in this order. Every timed step goes through `scripts/time_wrapper.sh`, which appends a row to `results/timing.tsv`. Details for each tool are in `docs/`.

| Step | What                                                                                          | How                                                                                                                                                                                                                                       |
| ---- | --------------------------------------------------------------------------------------------- | ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| 1    | Create the conda environments and install Cell Ranger                                         | "Installation Guides" above                                                                                                                                                                                                               |
| 2    | Download the reads and make the 25M slices                                                    | `scripts/download.sh`                                                                                                                                                                                                                     |
| 3    | Cell Ranger on the 25M slices: truth reference, truth counts and the PathogenTrack cell lists | `bash scripts/cellranger_barcodes.sh`                                                                                                                                                                                                     |
| 4    | Make the 10M and 5M slices (needs step 3), then run Cell Ranger on each                       | `bash scripts/make_slices.sh`, then `TAG=10M bash scripts/cellranger_barcodes.sh` and `TAG=5M bash scripts/cellranger_barcodes.sh`                                                                                                        |
| 5    | Run each tool at each depth                                                                   | DVsc: `docs/DVsc_README.md`; PathogenTrack: `docs/PathogenTrack_README.md`; scPathoQuant: `docs/scpathoquant_README.md`; Viral-Track: `docs/viral-track_README.md` (scPathoQuant also needs a human-only Cell Ranger run, see its README) |
| 6    | Turn every tool's output into one table per sample and depth                                  | `scripts/hiv_counts.py` (below)                                                                                                                                                                                                           |
| 7    | Scores and tool agreement                                                                     | `scripts/score_calls.py` and `scripts/tool_agreement.py` (below)                                                                                                                                                                          |
| 8    | Figures                                                                                       | `conda activate r-figures`, then `Rscript scripts/make_figures.R` from the repository root (see "Results map")                                                                                                                            |
# Truth Tables and Scoring

All tables have two columns, `barcode` and `hiv_umis`. Barcodes have the `-1` suffix removed.

`scripts/hiv_counts.py` turns each tool's native output into one common two-column table (`barcode`, `hiv_umis`), with one subcommand per tool:
`cellranger` (truth), `dvsc`, `pathogentrack`, `scpathoquant`, `viraltrack`. It needs `pandas` (installed in the `dvsc`, `umitools`, `scpathoquant` and `viral-track` envs, **not** in `pathogentrack`).
`scripts/score_calls.py` compares one tool's tables with the truth tables. `scripts/tool_agreement.py` compares two or more tools with each other.

### `scripts/hiv_counts.py`

The examples show 25M. For 10M and 5M, replace `25M` in the folder and file names (for example `SRR6825024-10M`, `HIV_inf1_10M`, `runs_10M`); the committed tables for all three depths are in `results/scoring/`. Run it in any env that has pandas (see above), for example `conda activate dvsc`.

````bash
# truth: HIV UMIs per cell from Cell Ranger
python scripts/hiv_counts.py cellranger \
  --matrix-dir ~/cellranger_work/runs_truth/SRR6825024-25M/outs/filtered_feature_bc_matrix \
  --gtf ~/cellranger_work/ref_build/hg38_HIV_EGFP/genes/genes.gtf.gz \
  --out results/scoring/truth_SRR6825024_25M.tsv
# (repeat for SRR6825026)

# DVsc calls (cells = the UMI-tools whitelist DVsc was run with)
python scripts/hiv_counts.py dvsc \
  --countbyumi ~/dvsc_work/runs_25M_rep1/HIV_inf1_25M/out/HIV_inf1_25M.countbyumi.filter.txt \
  --whitelist  ~/dvsc_work/preproc_25M_rep1/HIV_inf1_25M_whitelist.txt \
  --out results/scoring/calls_DVsc_SRR6825024_25M.tsv
# (repeat for HIV_uninf1_25M / SRR6825026)

# PathogenTrack calls
python scripts/hiv_counts.py pathogentrack \
  --microbes ~/pathogentrack_work/runs_25M/HIV_inf1_25M_rep1/microbes.tsv \
  --out results/scoring/calls_PathogenTrack_SRR6825024_25M.tsv
# (repeat for HIV_uninf1_25M_rep1 / SRR6825026)

# scPathoQuant calls (--barcodes = the Cell Ranger cells of the truth run, so cells without HIV counts get 0)
python scripts/hiv_counts.py scpathoquant \
  --pathogen_al_counts /home/skyemegan/spq_final_output/SRR6825024-25M_pathogen_al_counts_HIV-1_pNL4-3.csv \
  --barcodes ~/cellranger_work/runs_truth/SRR6825024-25M/outs/filtered_feature_bc_matrix/barcodes.tsv.gz \
  --out results/scoring/calls_scPathoQuant_SRR6825024_25M.tsv
# (repeat for SRR6825026)

# ViralTrack calls
python scripts/hiv_counts.py viraltrack \
  --expression_table /home/skyemegan/viraltrack_final_output/SRR6825024-25M-VT-expression_table.tsv \
  --out results/scoring/calls_ViralTrack_SRR6825024_25M.tsv
# (repeat with SRR6825026-25M_Expression_table.tsv for the uninfected sample, SRR6825026)
````

### `scripts/score_calls.py`

`score_calls.py` scores one tool at one depth per call and **appends** its rows to `--out` (delete the old file first to rebuild it). `--label` is the depth.

````bash
# one tool at one depth, against the truth of the same depth
python scripts/score_calls.py --tool PathogenTrack --label 25M \
  --truth-inf   results/scoring/truth_SRR6825024_25M.tsv \
  --truth-uninf results/scoring/truth_SRR6825026_25M.tsv \
  --calls-inf   results/scoring/calls_PathogenTrack_SRR6825024_25M.tsv \
  --calls-uninf results/scoring/calls_PathogenTrack_SRR6825026_25M.tsv \
  --truth-thresholds 1 2 5 --call-min 1 --out results/scoring/scores.tsv

# all tools and depths -> scores.tsv
for d in 25M 10M 5M; do for tool in DVsc PathogenTrack ViralTrack scPathoQuant; do
  python scripts/score_calls.py --tool $tool --label $d --truth-thresholds 1 2 5 --call-min 1 \
    --truth-inf   results/scoring/truth_SRR6825024_${d}.tsv \
    --truth-uninf results/scoring/truth_SRR6825026_${d}.tsv \
    --calls-inf   results/scoring/calls_${tool}_SRR6825024_${d}.tsv \
    --calls-uninf results/scoring/calls_${tool}_SRR6825026_${d}.tsv \
    --out results/scoring/scores.tsv
done; done

# call-threshold sweep -> scores_callsweep.tsv
for d in 25M 10M 5M; do for tool in DVsc PathogenTrack ViralTrack scPathoQuant; do for c in 1 2 3 5; do
  python scripts/score_calls.py --tool $tool --label $d --call-min $c \
    --truth-inf   results/scoring/truth_SRR6825024_${d}.tsv \
    --truth-uninf results/scoring/truth_SRR6825026_${d}.tsv \
    --calls-inf   results/scoring/calls_${tool}_SRR6825024_${d}.tsv \
    --calls-uninf results/scoring/calls_${tool}_SRR6825026_${d}.tsv \
    --out results/scoring/scores_callsweep.tsv
done; done; done
````

### `scripts/tool_agreement.py`

````bash
# how much the four tools agree with each other, one file per depth -> agreement_25M.tsv, agreement_10M.tsv, agreement_5M.tsv
for d in 25M 10M 5M; do
  python scripts/tool_agreement.py \
    --truth-inf results/scoring/truth_SRR6825024_${d}.tsv --truth-uninf results/scoring/truth_SRR6825026_${d}.tsv \
    --tool DVsc results/scoring/calls_DVsc_SRR6825024_${d}.tsv results/scoring/calls_DVsc_SRR6825026_${d}.tsv \
    --tool PathogenTrack results/scoring/calls_PathogenTrack_SRR6825024_${d}.tsv results/scoring/calls_PathogenTrack_SRR6825026_${d}.tsv \
    --tool ViralTrack results/scoring/calls_ViralTrack_SRR6825024_${d}.tsv results/scoring/calls_ViralTrack_SRR6825026_${d}.tsv \
    --tool scPathoQuant results/scoring/calls_scPathoQuant_SRR6825024_${d}.tsv results/scoring/calls_scPathoQuant_SRR6825026_${d}.tsv \
    --out results/scoring/agreement_${d}.tsv
done
````
## How Truth is Defined + Metrics

The infected and uninfected libraries were both run through Cell Ranger with a human + HIV reference. Each cell's HIV UMI count from Cell Ranger is treated as the truth, and each tool's per-cell HIV UMI count is compared against it.

**Sensitivity:** Of the truth-positive cells in the infected sample, what fraction the tool also calls positive.
**False-Positive Rate (FPR):** Of the truth-negative cells in the uninfected sample, what fraction the tool calls positive.
**Run Time and Peak Memory:** From `/usr/bin/time -v` via `scripts/time_wrapper.sh` 

- The truth for a cell is the number of HIV UMIs Cell Ranger counted for it: all genes on the `HIV-1_pNL4-3` contig of the combined reference (`hiv_counts.py cellranger`).
- A cell is truth-positive if it has at least `--truth-thresholds` HIV UMIs. The primary threshold is 1, and 2 and 5 are reported as a check.
- Sensitivity uses truth-positive cells in the infected library. FPR uses the uninfected library's cells whose truth count is below the threshold (so uninfected cells that Cell Ranger itself shows HIV in are not counted as false positives).
- `FP_strict` and `FPR_strict` count every called cell in the uninfected library, regardless of Cell Ranger's count.
- Scoring is on cells present in both the truth table and the tool's table (Cell Ranger's cell calls). Confidence intervals are 95% Wilson intervals.
- A tool call is positive when the tool reports at least `--call-min` HIV UMIs (1).
- Truth is depth-specific: Cell Ranger is run separately on the 25M, 10M and 5M slices, and each depth is scored against its own result. The number of truth-positive infected cells falls with depth (9,884, 6,851 and 5,631), so sensitivities at different depths are measured on different sets of cells.

> [!NOTE] 
> Because truth is another tool's output, the scores measure agreement with Cell Ranger, not with a known ground truth. We therefore report sensitivity and FPR, not precision.

# Output Files

### `results/timing.tsv`

One row per timed step, appended by `scripts/time_wrapper.sh`.

| Column                     | Description                                                                                    |
| -------------------------- | ---------------------------------------------------------------------------------------------- |
| `tool`, `dataset`, `stage` | What was run (for example `DVsc`, `HIV_inf1_25M`, `dvsc_snakemake`)                            |
| `elapsed`, `elapsed_s`     | Wall-clock time (as printed, and in seconds)                                                   |
| `user_s`, `sys_s`          | CPU time                                                                                       |
| `max_rss_kb`               | Peak resident memory in kB                                                                     |
| `threads`, `rep`           | Threads given to the step and the replicate number                                             |
| `exit_status`              | 0 = success. Rows with a non-zero status are failed attempts and are excluded from the results |
| `start_time`               | Start time of the step                                                                         |

The committed file has 53 rows and every row has `exit_status` 0.

Stages that are **setup or preprocessing costs** are reported separately from the per-sample run times and are not part of the time and memory comparison: `cellranger_mkref`, `cellranger_count`, `star_index_build`, `kraken2_build`, and the DVsc UMI-tools steps `umi_whitelist` and `umi_extract`. `pathogentrack_smoke` rows use 1M read pairs and are not results. The compared run stages are `dvsc_snakemake`, `pathogentrack_run`, `scpathoquant_run`, and `viraltrack_scanning` plus `viraltrack_demux` (Viral-Track time is the sum of the two steps, its peak memory the larger of the two).

### `results/scoring/`

`label` in `scores*.tsv` is the depth (25M, 10M or 5M).

| File                         | Description                                                                                                                      |
| ---------------------------- | -------------------------------------------------------------------------------------------------------------------------------- |
| `truth_<SRR>_<depth>.tsv`        | Cell Ranger HIV UMIs per cell                                                                                                    |
| `calls_<tool>_<SRR>_<depth>.tsv` | Tool HIV UMIs per cell                                                                                                           |
| `scores.tsv`                 | One row per tool, depth and truth threshold (36 rows): TP, FN, sensitivity, FP, TN, FPR, `FP_strict`, `FPR_strict`, with 95% CIs (`*_lo`, `*_hi`) |
| `scores_callsweep.tsv` | Same columns as `scores.tsv`, with the tool's minimum UMI count for a positive call (`call_min_umis`) set to 1, 2, 3 and 5 (144 rows) |
| `agreement_<depth>.tsv` | Pairwise tool agreement per sample (six tool pairs, infected and uninfected): cells called by both (`both_pos`), only one tool, or neither; `agreement`, `jaccard`; and `err_a`, `err_b`, `err_both` (errors against the truth, and how many are shared) |

### `results/figures/`

The six PNGs written by `scripts/make_figures.R`: the four confusion matrices (paper Figure 1 panels), `time_complexity.png` (Figure 2) and `memory_complexity.png` (Figure 3).

# Reproducibility Notes

- **Random seeds:** read slicing is random. `scripts/download.sh` uses `seqtk sample -s <100 + chunk index>` (the same seed for both mates), and `scripts/make_slices.sh` uses `seqtk sample -s 100` (`SEED`).
- **Parameters:** every non-default option is recorded in the tool READMEs and scripts. 
- **Threads, machine and replicates:** every tool step used 8 threads (the UMI-tools steps use 1), one run per tool and depth (`rep` 1). All runs were on a shared Linux class server where other users' jobs ran at the same time, so wall times are approximate.
- **Run order:** see "Reproducing the Results".
- **Regenerating figures:** from the repository root run `conda activate r-figures` and `Rscript scripts/make_figures.R`. It overwrites the six PNGs in `results/figures/`. 

## Paths and Manual Steps

Large files (FASTQ slices, references, etc.) are in a shared server folder, `SHARED=/home/skyemegan`. The scripts read it from `SHARED` (or from a more specific variable such as `REF`, `REFDIR`, `HG`, `HOST_REF` or `HIV_SRC`) and fall back to this path, so set these variables to run elsewhere. 

The Viral-Track files still contain the absolute paths of the original 25M runs. Edit them before running elsewhere.

## Figure Reproduction
All code to reproduce individual confusion matricies in figure 1, graphs for figure 2 and 3, and analysis to create tables 1 and 2 can be found in ```scripts/make_figures.R```.

**The following were done by hand and not using a script:**
- Downloading Cell Ranger and the 10x human reference.
- Obtaining the human + HIV reference and the EGFP FASTA/GTF (see "Data Sources").
- Assembling the four confusion matrices into paper Figure 1.

# References

1. Whitmore LS, Tisoncik-Go J, Gale M Jr. scPathoQuant: a tool for efficient alignment and quantification of pathogen sequence reads from 10× single cell sequencing datasets. Bioinformatics. 2024 Apr 1;40(4):btae145. doi:10.1093/bioinformatics/btae145 
2. Bradley T, Ferrari G, Haynes BF, Margolis DM, Browne EP. Single-Cell Analysis of Quiescent HIV Infection Reveals Host Transcriptional Profiles that Regulate Proviral Latency. Cell Rep. 2018 Oct 2;25(1):107-117.e3. doi: 10.1016/j.celrep.2018.09.020. PMID: 30282021; PMCID: PMC6258175. 
3. Leng F, Mei S, Zhou X, et al. DVsc: An Automated Framework for Efficiently Detecting Viral Infection from Single-cell Transcriptomics Data. Genomics, Proteomics & Bioinformatics. 2024;22(2). doi:10.1093/gpbjnl/qzad007 
4. Zhang W, Xu X, Fu Z, Chen J, Chen S, Tan Y. PathogenTrack and Yeskit: tools for identifying intracellular pathogens from single-cell RNA-sequencing datasets as illustrated by application to COVID-19. Frontiers of Medicine. 2022;16(2):251-262. doi:10.1007/s11684-021-0915-9 
5. Bost P, Giladi A, Liu Y, et al. Host-Viral Infection Maps Reveal Signatures of Severe COVID-19 Patients. Cell. 2020;181(7):1475-1488.e12. doi:10.1016/j.cell.2020.05.006 
6. Ravindra NG, Alfajaro MM, Gasque V, Huston NC, Wan H, Szigeti-Buck K, Yasumoto Y, Greaney AM, Habet V, Chow RD, Chen JS, Wei J, Filler RB, Wang B, Wang G, Niklason LE, Montgomery RR, Eisenbarth SC, Chen S, Williams A, Iwasaki A, Horvath TL, Foxman EF, Pierce RW, Pyle AM, van Dijk D, Wilen CB. Single-cell longitudinal analysis of SARS-CoV-2 infection in human airway epithelium identifies target cells, alterations in gene expression, and cell state changes. PLoS Biol. 2021 Mar 17;19(3):e3001143. doi: 10.1371/journal.pbio.3001143. PMID: 33730024; PMCID: PMC8007021. 
7. Rosin NL, Jaffer A, Sinha S, Mulloy RP, Robinson C, Labit E, et al. SARS-CoV-2 Infection of Circulating Immune Cells is Not Responsible for Virus Dissemination in Severe COVID-19 Patients [SSRN Scholarly Paper] [Internet]. Rochester, NY: Social Science Research Network; 2021 [cited 2026 Sep 22]. Available from: https://papers.ssrn.com/abstract=3771665 doi:10.2139/ssrn.3771665
