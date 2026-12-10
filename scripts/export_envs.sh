#!/usr/bin/env bash

# ================================================================================================
# export_envs.sh - save the conda environments as .yml files so they can be recreated.
# ================================================================================================

REPO=${REPO:-$HOME/host_pathogen_scrna_benchmarking}

# create /envs folder if it doesn't exist yet
mkdir -p $REPO/envs

conda env export -n pathogentrack --no-builds > $REPO/envs/pathogentrack.yml
conda env export -n dvsc --no-builds > $REPO/envs/dvsc.yml
conda env export -n umitools --no-builds > $REPO/envs/umitools.yml
# the next lines only run if that env exists on this account, so a missing env never overwrites its yml with an empty file
conda env list | grep -q '^viral-track ' && conda env export -n viral-track --no-builds > $REPO/envs/viral-track.yml || echo "skipped viraltrack: env not found"
conda env list | grep -q '^download ' && conda env export -n download --no-builds > $REPO/envs/download.yml || echo "skipped download: env not found"
conda env list | grep -q '^r-figures ' && conda env export -n r-figures --no-builds | grep -v '^prefix:' > $REPO/envs/r-figures.yml || echo "skipped r-figures: env not found"
