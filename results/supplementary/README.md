# Supplementary results (not read by make_figures.R)
Nothing here changes the committed figures or results/timing.tsv.
- scpathoquant_5M_clean_timing_20261209.tsv: clean 5M scPathoQuant runs (Dec 9, exit 0, human-only Cell Ranger input, scPathoQuant commit 0cf9958): 130.97 s / 6.52 GiB infected, 115.94 s / 7.42 GiB uninfected. The committed 5M rows (Oct 21) were measured on the earlier 5M subsample.
- memory_complexity_vt_max.png and make_figures_vt_memory_max.patch: Viral-Track peak memory as the max of its two stages (the committed figure sums them). Apply with git apply, then regenerate Figure 3.
