#!/usr/bin/env bash

# ================================================================================================
# time_wrapper.sh - run any command and record how long it took and how much memory it used
# ================================================================================================


tool=$1; dataset=$2; shift 2
stage=${STAGE:-all}; rep=${REP:-1}; threads=${THREADS:-NA}
start=$(date '+%F %T')
log=$(mktemp)
 
set +e
/usr/bin/time -v -o "$log" "$@" # write report, preserve command arguments
status=$?
set -eu -o pipefail 
 
# wall clock time
elapsed=$(grep 'Elapsed (wall clock)' "$log" | awk '{print $NF}' || true)
# peak memory in kB
maxrss=$(grep 'Maximum resident set size' "$log" | awk '{print $NF}' || true)
# CPU seconds in the program
user=$(grep 'User time (seconds)' "$log" | awk '{print $NF}' || true)
# CPU seconds in the OS
sys=$(grep 'System time (seconds)' "$log" | awk '{print $NF}' || true)

# split = e.g. cuts "1:02:03.5" into 1 hour, 2 minutes, 3.5 seconds
# convert to seconds
elapsed_s=$(awk -v t="$elapsed" 'BEGIN{n=split(t,a,":"); s=0; for(i=1;i<=n;i++) s=s*60+a[i]; print s}')
rm -f "$log"
 
# directory that holds log 
RESULTS_DIR=${RESULTS_DIR:-$HOME/host_pathogen_scrna_benchmarking/results}
mkdir -p "$RESULTS_DIR"
f="$RESULTS_DIR/timing.tsv"
# set column names for tsv
header=$'tool\tdataset\telapsed\tmax_rss_kb\tstage\trep\tthreads\telapsed_s\tuser_s\tsys_s\texit_status\tstart_time'

# if timing.tsv does not exist, create it with just the header
if [ ! -f "$f" ]; then
  printf '%s\n' "$header" > "$f"
elif [ "$(head -n 1 "$f" | awk -F'\t' '{print NF}')" -eq 4 ]; then
  # if it fings an older 4-column file, extend the header and pad the old rows with NA, keeping their values
  { printf '%s\n' "$header"
    tail -n +2 "$f" | awk -F'\t' -v OFS='\t' '{print $0,"NA","NA","NA","NA","NA","NA","NA","NA"}'
  } > "$f.new" && mv "$f.new" "$f"
fi
# append this run as one new line
# write NA if a value could not be found e.g. command failed before script could measure that part
printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
  "$tool" "$dataset" "${elapsed:-NA}" "${maxrss:-NA}" "$stage" "$rep" "$threads" "${elapsed_s:-NA}" "${user:-NA}" "${sys:-NA}" "$status" "$start" >> "$f"
echo "[time_wrapper] $tool $dataset $stage rep$rep: ${elapsed_s}s wall, ${user}s user, ${maxrss} kB peak, exit $status" >&2
exit "$status"