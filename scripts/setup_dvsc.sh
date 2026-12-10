#!/usr/bin/env bash

# ================================================================================================
# setup_dvsc.sh - create the working folder that the DVsc scripts expect (run once)
# ================================================================================================

set -eu

WORK=$HOME/dvsc_work

# Create subfolders
mkdir -p "$WORK/preproc" "$WORK/4" 
# Create symbolic link that points to ~/DVsc/src
ln -sfn "$HOME/DVsc/src" "$WORK/src"
# Return results
ls -l "$WORK"