# DVsc

- Official code repository (NGDC BioCode): [ngdc.cncb.ac.cn/biocode/tools/BT007367](https://ngdc.cncb.ac.cn/biocode/tools/BT007367)
- GitHub mirror: [github.com/madisonglad/DVsc](https://github.com/madisonglad/DVsc)
- Leng F, Mei S, Zhou X, et al. DVsc: An Automated Framework for Efficiently Detecting Viral Infection from Single-cell Transcriptomics Data. Genomics, Proteomics & Bioinformatics. 2024;22(2). doi:10.1093/gpbjnl/qzad007
# What DVsc does

DVsc is a Snakemake pipeline. From a UMI-extracted read 2 FASTQ and a cell whitelist it:

1. trims reads with **fastp**;
2. aligns them to a **human index with HISAT2**, and sets the aligned reads aside;
3. aligns the remaining reads to a **virus index with HISAT2** (here, the HIV contig `NC_pNL43`);
4. sorts and filters the alignments with **samtools** and the DVsc scripts in `src/`, builds transcripts, and counts viral reads and UMIs per cell.

Unlike PathogenTrack, DVsc does not take Cell Ranger's cell list. Its cells come from `umi_tools whitelist`, and the whitelist is intersected with Cell Ranger's cells at scoring time.
# Installation

Run steps 4 to 6 from the root of this repository (`~/host_pathogen_scrna_benchmarking`).

1. Clone DVsc and check out the commit used here (the patch below was made for it and also applies to upstream `master` at the time of writing):

````bash
git clone https://github.com/madisonglad/DVsc ~/DVsc
cd ~/DVsc
git checkout 16e60b5eac7a469f80bed91308b99440613ae380
````
2. Create DVsc and UMI-tools environments (exported with `scripts/export_envs.sh`):

````bash
cd ~/host_pathogen_scrna_benchmarking
conda env create -f envs/dvsc.yml
conda env create -f envs/umitools.yml
````
3. Apply the patch to DVsc's `analysis.snake` (see next section for explanation):

````bash
cd ~/DVsc
git apply ~/host_pathogen_scrna_benchmarking/dvsc_changes.patch
````

4. Create the work directory:

````bash
cd ~/host_pathogen_scrna_benchmarking
bash scripts/setup_dvsc.sh
````

5. Build the HISAT2 indexes (once; slow, so run it in `tmux`). It writes the host index and the host+HIV index (8 `.ht2` files each) to `REFDIR`, which `run_dvsc.sh` reads as `REF` (default for both: `/home/skyemegan/ref_dvsc`). The genome FASTA is set with `HG`.

````bash
conda activate dvsc
bash scripts/build_dvsc_index.sh
````

6. Make the annotation table with the HIV row (writes `~/dvsc_work/anno_hiv.txt`):

````bash
bash scripts/update_dvsc_anno.sh
````
# Changes made to upstream DVsc

The following edits were made to DVsc's `analysis.snake` file and saved as `dvsc_changes.patch`. The patch also rewrites the paths in DVsc's example` test.config`;` run_dvsc.sh `does not use that file (it writes its own config per sample). 

1. `qc` **rule: declare `count_ref.txt` as an input.** `src/qc.py` reads `<sample>/count_ref.txt`, which is produced by `bamdeal`, but the rule did not list it. Snakemake therefore started `qc` at the same time as the alignment, and it crashed with `FileNotFoundError: mini/count_ref.txt`. Adding the input makes `qc` wait for `bamdeal`.
2. **`alignment_hisat2` rule: `-P {params.threads}` → `-p {params.threads}`.**
3. **`count_by_umi` rule: pass the cell-barcode whitelist.** `src/count_by_umi.py` needs the whitelist (the file made by `umi_tools whitelist`) in scRNA-seq mode, but the rule passed none (`whitelistfile: None` gave a `TypeError`). The whitelist path is in the config (`"whitelist"`, written by `run_dvsc.sh`) and is passed to the script in the rule (`w {config[whitelist]}`).
4. **`bamdeal` rule: fix the input file name.** The input was written as `"{sample}/{sample}.config['alignment'].sam"`, so Snakemake looked for a file whose name contained the literal text `config['alignment']`. It is now `"{sample}/{sample}." + config['alignment'] + ".sam"`.
# Workflow and scripts:

All listed scripts used are in `scripts/`. They require the environment shown to be activated (`conda activate {env_name}`) before running.

| Script                    | Env      | Description                                                                                                                           |
| ------------------------- | -------- | ------------------------------------------------------------------------------------------------------------------------------------- |
| `download.sh`             | download | Downloads the SRA runs and makes the 25M-read slices                                                                                  |
| `make_slices.sh`          | download | 10M and 5M slices sampled from the 25M slice (scaling test; uses seqtk)                                                               |
| `setup_dvsc.sh`           | any      | Creates `~/dvsc_work`, which includes `preproc/`, `4/`, and the `src/` symlink (to `src/` in the DVsc clone)                          |
| `preprocess_umi_tools.sh` | umitools | UMI-tools whitelist + extract for infected and uninfected samples (called by `run_dvsc.sh`)                                           |
| `build_dvsc_index.sh`     | dvsc     | Splits the genome, renames HIV contig to `NC_pNL43`, builds the host index and the host+HIV index, tests HIV alignment. Ran in `tmux` |
| `update_dvsc_anno.sh`     | any      | Makes `~/dvsc_work/anno_hiv.txt` from DVsc's `anno.txt`. Appends a tab-separated row for the HIV contig `NC_pNL43` (length taken from the `.fai`) |
| `time_wrapper.sh`         | dvsc     | Wraps a command with `/usr/bin/time -v` and appends elapsed time and peak memory to `results/timing.tsv`                              |
| `run_dvsc.sh`             | dvsc     | One command: UMI-tools preprocessing (calls `preprocess_umi_tools.sh`), writes the config for each sample, runs Snakemake with timing |
| `export_envs.sh`          | base     | Exports the conda environments used, including `dvsc` and `umitools`, to `envs/*.yml` (`--no-builds`)                                 |
# Running DVsc

Do the installation steps above first (in particular the indexes and `anno_hiv.txt`: `run_dvsc.sh` stops with a message if they, or `~/DVsc`, are missing). Then run inside `tmux`, from the repository root:

````bash
cd ~/host_pathogen_scrna_benchmarking
conda activate dvsc
bash scripts/run_dvsc.sh                   # 25M, both samples, REP=1
TAG=10M REP=1 bash scripts/run_dvsc.sh     # 10M slice
TAG=5M  REP=1 bash scripts/run_dvsc.sh     # 5M slice
ONLY=SRR6825024 bash scripts/run_dvsc.sh   # one sample only
````

Every result in this repository used `REP=1` and `THREADS=8` (the default; the UMI-tools steps use 1 thread). Other variables (see the top of the script): `WORKROOT`, `PRE`, `RUN_DIR`, `SCRIPTS`, `WRAP`, `DVSC_DIR`, `REF`, `ANNO`, `STAR_TINY`, `SRC_LINK`.

The script (1) checks the tools, indexes and annotation file, (2) runs `preprocess_umi_tools.sh` into `~/dvsc_work/preproc_<TAG>_rep<REP>/`, (3) writes `~/dvsc_work/runs_<TAG>_rep<REP>/<dataset>.config` (including the `"whitelist"` path), and (4) runs Snakemake through `time_wrapper.sh`. Finished samples are skipped (`<dataset>.done`).

To redo a sample, delete `~/dvsc_work/runs_<TAG>_rep<REP>/<dataset>.done`, or use a new `REP`. An unfinished earlier output folder is renamed `<dataset>.incomplete.<timestamp>` before the sample is run again; delete these after checking them.

## Output

Results for a sample are in `~/dvsc_work/runs_<TAG>_rep<REP>/<dataset>/out/`:

| File | Content |
| --- | --- |
| `*.virus_count.filter.txt` | Reads per virus (filtered) |
| `*.countbyumi.filter.txt` | Per virus and cell barcode: virus, barcode, UMI count. Only cells with virus reads are listed |
| `*.gtf` | Assembled viral transcripts |
| `count_ref.txt` | Reads per reference from the alignment |

Example (first lines of `*.countbyumi.filter.txt`):

```
Human_immunodeficiency_virus_1	AAACCTGAGACACGAC	8
Human_immunodeficiency_virus_1	AAACCTGAGAGTCTGG	31
Human_immunodeficiency_virus_1	AAACCTGAGTACATGA	30
```

To turn this into the per-cell table used for scoring, see "Truth Tables and Scoring" in the main README (`hiv_counts.py dvsc`).
# Caveats

- All timings are rep 1 on a shared server, so other users' jobs ran at the same time and run times are approximate.
- The `dvsc_snakemake` time does not include the UMI-tools steps DVsc needs for its cell list. Adding the rows from the UMI-tools table, the 25M total is 1:03:52.81 for the infected sample (16:44.76 + 37:02.20 + 10:05.85) and 56:35.44 for the uninfected sample (17:53.17 + 29:08.72 + 9:33.55).
- The HIV contig is renamed to `NC_pNL43` so DVsc's annotation lookup works. The virus index also contains the human genome, so a looser alignment score can pull some human reads into the HIV hits; the HIV row of `count_ref.txt` is the real signal.
