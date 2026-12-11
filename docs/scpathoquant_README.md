# scPathoQuant Installation and Usage

## Installation

scPathoQuant is installed from its own repository. `envs/scpathoquant.yml` in this repo is only a list of its dependencies and does not install the `scpathoquant` command.

```bash
git clone https://github.com/galelab/scPathoQuant.git
cd scPathoQuant
git checkout 0cf9958   # the version used here (see note below)
conda env create -f condaenv.yml -n scpathoquant
conda activate scpathoquant
pip install --no-deps .
scpathoquant -h        # should print the usage
```

> [!NOTE]
> Later upstream commits (from `8753284`, June 2026) crash in the plotting step (`spq/visualization/viz.py`, `'Axes' object has no attribute 'fig'`) after the counts are written. Commit `0cf9958` (June 30, 2025) does not, and gives the same counts, so check it out as above.
## Running scPathoQuant

ScPathoQuant requires ```cellranger count``` output as input. Please refer to cellranger pre-processing documentation for more details. This must be a **human-only** Cell Ranger run (a human reference with no pathogen added), so that the HIV reads stay unmapped in the Cell Ranger output; scPathoQuant re-aligns those unmapped reads to the HIV genome. Do not use the human + HIV truth run as input.
### Parameters

For the purpose of this analysis, bbmap was the only alignment tool investigated because it is splice-aware.

* -10x = path to cellranger count output
* -op = output directory
* -p = number of processors 
* -p2genome = path to reference genome sequence (and optionally pathogen gtf file)
* -align = alignment tool bbmap (default) or bowtie2
* --bbmap_params = bbmap specific parameters 
* --bowtie2_params = bowtie2 specific parameters 

### General Example Run
```
scpathoquant -10x path/to/cellranger_output/ -op path/to/output/directory -p 8 -p2genome path/to/pathogen_reference_genome/ --bbmap_params="--semiperfectmode"
```

### Example Run: HIV Infected 1- 25M Reads Subset Aligned to Human Reference Genome
```
# processed cellranger count output can be accessed in the /home/skyemegan directory
scpathoquant -10x /home/skyemegan/SRR6825024-25M -op ./scpathoquant_outputs -p 8 -p2genome data/hiv_genome --bbmap_params="--semiperfectmode"
```

## Output 

For the purposes of this analysis, the only output of interest are:
* pathogen_al_counts.csv:  total number of reads mapping to the pathogen in each cell. The file name starts with the sample name and ends with the pathogen contig, for example `SRR6825024-25M_pathogen_al_counts_HIV-1_pNL4-3.csv`.

## Scoring and timing

To turn the counts file into the per-cell table used for scoring, run (in an environment that has pandas, such as `conda activate dvsc`):

```
python scripts/hiv_counts.py scpathoquant \
  --pathogen_al_counts /path/to/SRR6825024-25M_pathogen_al_counts_HIV-1_pNL4-3.csv \
  --barcodes /path/to/truth_cellranger_run/outs/filtered_feature_bc_matrix/barcodes.tsv.gz \
  --out results/scoring/calls_scPathoQuant_SRR6825024_25M.tsv
```
`--barcodes` is the cell list of the Cell Ranger truth run, so cells with no HIV counts are scored as 0. See "Truth Tables and Scoring" in the main README.

To record run time and peak memory in the same format as `results/timing.tsv`, put `time_wrapper.sh` in front of the command:

```
STAGE=scpathoquant_run REP=1 THREADS=8 bash scripts/time_wrapper.sh ScPathoQuant HIV_inf1_25M \
  scpathoquant -10x /home/skyemegan/SRR6825024-25M -op ./scpathoquant_outputs -p 8 -p2genome data/hiv_genome --bbmap_params="--semiperfectmode"
```
