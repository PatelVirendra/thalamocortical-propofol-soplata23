#!/bin/bash

# Configuration
# Since each simulation is set to mpiexec -n 1, 
# we can run as many concurrent jobs as there are physical cores.
CONCURRENT_JOBS=$(nproc) 
LIST_FILE="perturbations_list.txt"

if [ ! -f "$LIST_FILE" ]; then
    echo "Error: $LIST_FILE not found. Run ./generate_perturbations.sh first."
    exit 1
fi

echo "Starting 300 NEURON simulations via GNU Parallel using $CONCURRENT_JOBS concurrent workers..."
echo "Each simulation is restricted to a single process (-n 1)."

# Read the jobs_list and feed it to the parallel dispatcher
parallel -j $CONCURRENT_JOBS --bar --joblog perturbations_parallel_log.txt < $LIST_FILE

echo "All NEURON perturbation experiments completed successfully!"
