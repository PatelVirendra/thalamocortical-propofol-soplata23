#!/bin/bash

# Configuration
# Since each simulation runs on GPU, let's limit concurrent jobs to 4 to avoid overloading.
CONCURRENT_JOBS=4
LIST_FILE="perturbations_list.txt"

if [ ! -f "$LIST_FILE" ]; then
    echo "Error: $LIST_FILE not found. Run ./generate_perturbations.sh first."
    exit 1
fi

echo "Starting 300 Jaxley simulations via GNU Parallel using $CONCURRENT_JOBS concurrent workers..."

# Read the jobs_list and feed it to the parallel dispatcher
parallel -j $CONCURRENT_JOBS --bar --joblog perturbations_parallel_log.txt < $LIST_FILE

echo "All Jaxley perturbation experiments completed successfully!"
