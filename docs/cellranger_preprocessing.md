# Cellranger Pre-Processing

## Installing CellRanger
1. Install and unpack cell ranger tar file: https://www.10xgenomics.com/support/software/cell-ranger/downloads#download-links. Unpack tar file in a convenient directory

```
# all files will be unpacked in a directory named cellranger_setup in your home folder
mkdir -p ~/cellranger_setup
cd ~/cellranger_setup
tar -xzvf cellranger-10.1.0.tar.gz
```

2. Install and unpack Human reference (GRCh38) - 2024-A: https://www.10xgenomics.com/support/software/cell-ranger/downloads#reference-downloads
```
tar -xzvf refdata-gex-GRCh38-2024-A.tar.gz
```

3. Export to PATH
```
export PATH=$HOME/cellranger_setup/cellranger-10.1.0:$PATH
```

## Running CellRanger Count

To create cellranger output, run the cellranger_alignment.py file in the ./scripts directory

```
# run from the root of this repository
python scripts/cellranger_alignment.py -i path/to/fastq/files -g /home/skyemegan/refdata-gex-GRCh38-2024-A
```

The FASTQ folder must contain Cell Ranger-named files (`<sample>_S1_L001_R1_001.fastq.gz`, ...); the sample name is the part of the file name before the first `_`. The script runs `cellranger count` once per sample with `--localcores 5 --localmem 32 --create-bam true`, and writes the output to a folder named after the sample in the folder you run it from. That folder is what scPathoQuant takes as `-10x` (see `docs/scpathoquant_README.md`). Use a **human-only** reference here, as above.
# Truth Dataset - Cell Ranger Count

The truth run uses `scripts/cellranger_barcodes.sh`, not the script above. It starts from this human + HIV reference:

```
/home/skyemegan/ref_genomes_w_pathogen/refdata-cellranger-hg38-pEGFP-N1-HIVpNL4-3_HIVonly-4.0.0
```

If the reference does not annotate EGFP, it appends the EGFP sequence and annotation and builds a new reference (`hg38_HIV_EGFP`, human + HIV + EGFP) with `cellranger mkref`. The truth run uses `--chemistry SC3Pv2 --localcores 8 --localmem 64 --create-bam true`. See "Data Sources" in the main README.
