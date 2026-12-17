#!/bin/bash

# Define the number of concurrent simulations.
# Brian 2 requires more memory/resources than NEURON sometimes, so adjust this based on VM memory capacity.
CONCURRENT_JOBS=44 # For a 48 core cloud VM

if [ ! -f jobs_list.txt ]; then
    echo "Error: jobs_list.txt not found. Run ./generate_parameter_sweep.sh first."
    exit 1
fi

echo "Starting 1,340 simulations via GNU Parallel using $CONCURRENT_JOBS concurrent workers..."

# Read the jobs_list and feed it to the parallel dispatcher
# The --bar flag creates the live progress UI
parallel -j $CONCURRENT_JOBS --bar --joblog parallel_task_log.txt < jobs_list.txt   # written by generate_parameter_sweep.sh

echo "All batch runs completed on the Cloud VM!"
