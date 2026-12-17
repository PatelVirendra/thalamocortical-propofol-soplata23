#!/bin/bash

# Define the number of concurrent simulations.
# Since Jaxley runs on GPU, let's run 4 concurrent jobs to avoid GPU VRAM/scheduling overload.
CONCURRENT_JOBS=4
LIST_FILE="jobs_list.txt"

if [ ! -f "$LIST_FILE" ]; then
    echo "Error: $LIST_FILE not found. Run ./generate_parameter_sweep.sh first."
    exit 1
fi

echo "Starting 1,340 Jaxley simulations via GNU Parallel using $CONCURRENT_JOBS concurrent workers..."

# Read the jobs_list and feed it to the parallel dispatcher
parallel -j $CONCURRENT_JOBS --bar --joblog parallel_task_log.txt < $LIST_FILE

echo "All Jaxley batch table runs completed!"
