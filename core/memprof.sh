#!/usr/bin/env bash
set -euo pipefail

# Read in all inputs
if [ "$#" -ne 3 ]; then
    echo "Usage: $0 \"command to run\" \"output_file\" \"sampling_interval_seconds\""
    exit 1
fi
COMMAND="$1"
OUT="$2"
INTERVAL="$3"

# A function to get all descendant processes of a given process ID via tree traversal
descendants() {
    local current=("$@")
    local next=()

    # Iterate over all PIDs with potential unconsidered children
    while [ "${#current[@]}" -gt 0 ]; do
        printf "%s\n" "${current[@]}"
        next=()

        # Find and record all processes nested under each
        for p in "${current[@]}"; do
            while read -r child; do
                [ -n "$child" ] && next+=("$child")
            done < <(pgrep -P "$p" 2>/dev/null || true)
        done

        # Reset for the next iteration (process tree frontier)
        current=("${next[@]}")
    done
}

# Write the CSV header, record the date, and run the command in the background
echo -e "STARTING DATE: \n $(date +"%Y-%m-%d %H:%M:%S")\n" > "$OUT"
echo -e "PROFILING COMMAND: \n $COMMAND\n" >> "$OUT"
echo -e "DATE\tTIME\tRSS-KB\tRSS-GB\tPID-COUNT\tPIDS" >> "$OUT"
bash -c "$COMMAND" &
ROOT_PID=$!

# Scan memory while the root process is alive, calculating elapsed time
while kill -0 "$ROOT_PID" 2>/dev/null; do
    TIME=$(date +"%Y-%m-%d\t%H:%M:%S")

    # Get all PIDs in the process tree and prepare for summing memory via VmRSS in /proc/$pid/status
    mapfile -t PIDS < <(descendants "$ROOT_PID" | sort -n | uniq)
    LIVE_PIDS=()
    TOTAL_KB=0
    for pid in "${PIDS[@]}"; do
        if [ -r "/proc/$pid/status" ]; then
            LIVE_PIDS+=("$pid")
            RSS_KB=$(awk '/^VmRSS:/ {print $2}' "/proc/$pid/status" 2>/dev/null || echo 0)
            RSS_KB=${RSS_KB:-0}
            TOTAL_KB=$((TOTAL_KB + RSS_KB))
        fi
    done

    # Convert KB to GB and write out output
    TOTAL_GB=$(awk -v kb="$TOTAL_KB" 'BEGIN { printf "%.4f", kb/1024/1024 }')
    LINE="$TIME\t$TOTAL_KB\t$TOTAL_GB\t${#LIVE_PIDS[@]}\t\"${LIVE_PIDS[*]}\""
    echo -e "$LINE" >> "$OUT"

    # Wait the specified interval before resampling memory
    sleep "$INTERVAL"
done

# Capture the root process exit status and return with the same
wait "$ROOT_PID"
STATUS=$?
echo -e "\nEXIT STATUS OF COMMAND: $STATUS" >> "$OUT"
exit "$STATUS"