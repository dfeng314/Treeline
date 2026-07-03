#!/usr/bin/env bash
if [ "$#" -ne 2 ]; then
    echo "Usage: $0 \"command to run\" \"output_file\""
    exit 1
fi

COMMAND="$1"
OUTPUT="$2"

# Clear/create output file
: > "$OUTPUT"
echo "# Profiling command: $COMMAND" >> "$OUTPUT"
echo "# Started: $(date)" >> "$OUTPUT"

# Run the command in the background
bash -c "$COMMAND" &
TARGET_PID=$!

# Profile memory every second
pidstat -r -p "$TARGET_PID" 1 >> "$OUTPUT" &
PROFILER_PID=$!

# Wait for the target command to finish
wait "$TARGET_PID"
EXIT_CODE=$?

# Stop pidstat
kill "$PROFILER_PID" 2>/dev/null
wait "$PROFILER_PID" 2>/dev/null
echo "# Finished: $(date)" >> "$OUTPUT"
echo "# Exit code: $EXIT_CODE" >> "$OUTPUT"

exit "$EXIT_CODE"