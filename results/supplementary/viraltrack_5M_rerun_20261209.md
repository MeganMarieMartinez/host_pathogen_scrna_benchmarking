# Viral-Track 5M infected table: re-run on Dec 9, 2026
The infected 5M calls table (results/scoring/calls_ViralTrack_SRR6825024_5M.tsv) was re-made by Skye from a new Viral-Track run
(UMI-tools whitelist and extract, scanning, demux) on the current 5M slice (~/cellranger_work/fastq_5M, written Nov 17 after the slice rebuild),
with a STAR index built from data/hiv_genome/pNL4-3renamed_HIVonly.fa plus GRCh38-2024-A, N_thread=8, Minimal_read_mapped=50.
The uninfected re-run matched Megan's table exactly (13,485 barcodes). The earlier infected table (Megan's) correlated 0.870 with DVsc
and had 29 positive barcodes outside DVsc's cell set; the re-run correlates 0.994 with none outside. The cause of the difference was not found.
Sensitivity at truth 1, 2, 5 went from 0.8917, 0.9588, 0.9987 to 0.9943, 1.0000, 1.0000. Table md5: eec045d5177359e3c253c8d971c673c8
