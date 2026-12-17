#!/bin/bash

# Configuration
# Adjust CONCURRENT_JOBS based on your VM's total CPU cores.
# Since each simulation is set to 1 thread (in generate_perturbations.sh),
# we can run as many concurrent jobs as there are physical cores.
CONCURRENT_JOBS=$(nproc) 
LIST_FILE="perturbations_list.txt"

if [ ! -f "$LIST_FILE" ]; then
    echo "Error: $LIST_FILE not found. Run ./generate_perturbations.sh first."
    exit 1
fi

echo "Starting 300 simulations via GNU Parallel using $CONCURRENT_JOBS concurrent workers..."
echo "Each simulation is restricted to a single thread."

# Read the jobs_list and feed it to the parallel dispatcher
# --bar: Show a progress bar
# --joblog: Keep track of successful/failed jobs
parallel -j $CONCURRENT_JOBS --bar --joblog perturbations_parallel_log.txt < $LIST_FILE

echo "All perturbation experiments completed successfully!"
