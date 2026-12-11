# PathogenTrack

- Official GitHub repo: [github.com/ncrna/PathogenTrack](https://github.com/ncrna/PathogenTrack)
- Quick start guide: [PathogenTrack/blob/master/doc/QUICK_START.md](https://github.com/ncrna/PathogenTrack/blob/master/doc/QUICK_START.md)
- Also installable via Bioconda: [bioconda.github.io/recipes/pathogentrack](https://bioconda.github.io/recipes/pathogentrack/README.html)
- Zhang W, Xu X, Fu Z, Chen J, Chen S, Tan Y. PathogenTrack and Yeskit: tools for identifying intracellular pathogens from single-cell RNA-sequencing datasets as illustrated by application to COVID-19. Frontiers of Medicine. 2022;16(2):251-262. doi:10.1007/s11684-021-0915-9

# What PathogenTrack does

For each cell barcode on a list you supply, PathogenTrack:

1. **umi_tools extract**: reads the 16 bp cell barcode and 10 bp UMI from read 1, keeps only barcodes on the list, and moves them into the read 2 name.
2. **fastp**: removes low-quality and low-complexity read 2 reads.
3. **STAR**: aligns read 2 to the human index. Reads that map to human are discarded.
4. **Kraken2**: classifies the unmapped reads against a database (here, HIV only).
5. Removes duplicates by UMI and writes a taxon-by-cell UMI count matrix (`microbes.tsv`).

It needs raw FASTQs, a host STAR index, a Kraken2 database and a list of valid cell barcodes. We use Cell Ranger's cell list.
# Installation

1. Clone this repo:

```bash
git clone https://github.com/MeganMarieMartinez/host_pathogen_scrna_benchmarking.git
cd host_pathogen_scrna_benchmarking
```

2. Create the PathogenTrack and UMI-tools environments (exported with `scripts/export_envs.sh`):

```bash
conda env create -f envs/pathogentrack.yml   # PathogenTrack 0.2.3, STAR 2.7.10b, Kraken2 2.1.3, fastp 0.22.0
conda env create -f envs/umitools.yml        # UMI-tools 1.1.0
```

3. PathogenTrack calls `umi_tools`, which is in its own environment. `scripts/run_pathogentrack.sh` adds it to the `PATH` itself. When running PathogenTrack by hand, do:

```bash
export PATH=$(conda info --base)/envs/umitools/bin:$PATH
```
# Running PathogenTrack on the HIV data

The workflow has four steps (1 to 4 below). Each is a script in `scripts/` and writes timing rows to `results/timing.tsv`. Run them from the repository root.

**Inputs needed before starting:**
- The 25M FASTQ slices (`scripts/download.sh`; the 10M and 5M slices come from `scripts/make_slices.sh`, see step 1)
- The human reference `refdata-gex-GRCh38-2024-A`
- The HIV contig from the human + HIV reference (see the main README for the sources).
### 1. Cell barcode lists and renamed FASTQs (Cell Ranger)

````bash
bash scripts/cellranger_barcodes.sh               # 25M slices
bash scripts/make_slices.sh                       # makes the 10M and 5M slices (needs the 25M barcode files from the line above)
TAG=10M bash scripts/cellranger_barcodes.sh
TAG=5M  bash scripts/cellranger_barcodes.sh
````

The barcode files are `barcodes_<SRR>-<TAG>.tsv`. Each depth needs its own barcode list, because using the 25M list for the smaller slices inflated the cell universe.

This builds the Cell Ranger reference (human + HIV + EGFP), renames the FASTQs to Cell Ranger's naming (`<SRR>_S1_L001_R1_001.fastq.gz`) in `~/cellranger_work/fastq_25M/`, runs `cellranger count`, and writes one barcode per line, with the `-1` suffix removed, to `~/cellranger_work/barcodes_<SRR>-25M.tsv`. These barcode files are PathogenTrack's `--barcode` input.

Cell Ranger counts for the same libraries are also the truth (see the main README).

### 2. References (run once)

```bash
conda activate pathogentrack
bash scripts/pathogentrack_setup.sh
```

- **Human STAR index:** built from `refdata-gex-GRCh38-2024-A` (FASTA and GTF) with `--sjdbOverhang 100`. It needs about 60 GB of RAM (see the resource table).
- **HIV-only Kraken2 database:** the `HIV-1_pNL4-3` contig, with its header rewritten to `>HIV-1_pNL4-3|kraken:taxid|11676`, plus the NCBI taxonomy files `names.dmp` and `nodes.dmp`. Without internet, download `taxdump.tar.gz` elsewhere and pass `TAXDUMP=/path/to/taxdump.tar.gz`.

Parameters can be overridden with environment variables (`HOST_REF`, `HIV_SRC`, `HIV_CONTIG`, `HIV_TAXID`, `WORK`, `THREADS`).

### 3. (Optional) Smoke test (1M read pairs)

```bash
SMOKE=1 bash scripts/run_pathogentrack.sh
```

This runs the first 1,000,000 read pairs of each sample to check that every step works before the full run. If the Cell Ranger barcode list is not there yet, it uses the UMI-tools whitelist instead. Smoke-test timings are labelled `pathogentrack_smoke` and are not results.
### 4. Full run

Run inside `tmux`:

````bash
conda activate pathogentrack
bash scripts/run_pathogentrack.sh                   # 25M, both samples, REP=1
TAG=10M REP=1 bash scripts/run_pathogentrack.sh     # 10M slice
TAG=5M  REP=1 bash scripts/run_pathogentrack.sh     # 5M slice
ONLY=SRR6825024 bash scripts/run_pathogentrack.sh   # one sample only
````

Other variables (see the top of the script): `SMOKE`, `SMOKE_READS`, `WORK`, `CR_WORK`, `FQ_DIR`, `BC_DIR`, `MIN_READS`, `CONFIDENCE`, `PATTERN`, `THREADS`. Every result in this repository used `REP=1` and `THREADS=8`.

For each sample the script runs this command (inside `time_wrapper.sh`). It is shown for 25M; for other depths `<TAG>` replaces `25M` in the project ID, barcode file and FASTQ paths.

```bash
PathogenTrack count --project_id HIV_inf1_25M_rep1 \
  --pattern CCCCCCCCCCCCCCCCNNNNNNNNNN \
  --thread 8 --min_reads 10 --confidence 0.11 \
  --star_index ~/pathogentrack_work/refs/star_hg38 \
  --kraken_db  ~/pathogentrack_work/refs/kraken_hiv \
  --barcode ~/cellranger_work/barcodes_SRR6825024-25M.tsv \
  --read1 ~/cellranger_work/fastq_25M/SRR6825024_S1_L001_R1_001.fastq.gz \
  --read2 ~/cellranger_work/fastq_25M/SRR6825024_S1_L001_R2_001.fastq.gz
```

| Option | Value | Why |
| --- | --- | --- |
| `--pattern` | `CCCCCCCCCCCCCCCCNNNNNNNNNN` | 10x v2: 16 bp barcode + 10 bp UMI. A v3 dataset (12 bp UMI) needs a different pattern |
| `--thread` | 8 | Passed to fastp, STAR and Kraken2. UMI extraction and counting are single-threaded. Same thread count as Cell Ranger |
| `--min_reads` | 10 | PathogenTrack's default. Minimum number of reads supporting a taxon in the Kraken2 report for the whole sample. It is not a per-cell threshold |
| `--confidence` | 0.11 | PathogenTrack's default Kraken2 confidence threshold (Kraken2's own default is 0.0) |

# Output

Each run writes a folder `~/pathogentrack_work/runs_<TAG>/<dataset>_rep<REP>/` containing:

| File                                                 | Content                                                                     |
| ---------------------------------------------------- | --------------------------------------------------------------------------- |
| `microbes.tsv`                                       | **Main result.** One row per taxon, one column per cell barcode, UMI counts |
| `classified_report.txt`, `classified_table.txt`      | Kraken2 report and per-read classifications                                 |
| `reads_barcoded.fq.gz`, `reads_barcoded_clean.fq.gz` | Reads after barcode extraction, and after fastp                             |
| `unmapped_reads.fq`                                  | Reads that did not align to human (the Kraken2 input)                       |

The script prints the number of cells with at least one UMI per taxon at the end of each run. To turn `microbes.tsv` into the per-cell table used for scoring, run `hiv_counts.py` in an environment that has pandas (for example `conda activate dvsc`; the `pathogentrack` environment does not include it). The command picks the HIV row of `microbes.tsv` with `--taxon-regex` (default `immunodeficiency|HIV`, not case-sensitive):

```bash
D=10M   # 25M, 10M or 5M
python scripts/hiv_counts.py pathogentrack \
  --microbes ~/pathogentrack_work/runs_${D}/HIV_inf1_${D}_rep1/microbes.tsv \
  --out results/scoring/calls_PathogenTrack_SRR6825024_${D}.tsv
```

Run it again with `HIV_uninf1_${D}_rep1` and `SRR6825026` for the uninfected sample.
 
# Caveats

- **HIV-only Kraken2 database.** The database contains only HIV, so every non-human read is classified against it alone. Results can differ from a run with a full microbial database.
- **Minimum UMI rule.** A cell's count for a taxon is the number of distinct barcode + UMI pairs among its reads that Kraken2 assigned to that taxon. PathogenTrack writes a taxon to `microbes.tsv` only if at least one cell has 2 or more UMIs for it. Individual cells can still have a count of 1, and every barcode on the supplied list gets a column, zero-filled. A call threshold of 1 therefore means "at least one UMI", as it does for the other tools.
- **Barcodes come from Cell Ranger.** PathogenTrack only sees the cells on the list, so its cell universe is Cell Ranger's.
- All timings are rep 1 on a shared server, so other users' jobs ran at the same time and run times are approximate.
- The 10M and 5M runs use that depth's own Cell Ranger cell list (`barcodes_<SRR>-<depth>.tsv`). An earlier set of runs that reused the 25M list was discarded and re-run.
