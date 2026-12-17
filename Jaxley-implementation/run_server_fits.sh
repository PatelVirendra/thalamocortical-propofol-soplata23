#!/bin/bash
# run_server_fits.sh
#
# Script to run Jaxley waveform-matching parameter optimization fits
# in parallel on the IBM Cloud gx3-48x240x2l40s server (2x NVIDIA L40S GPUs).
#
# The runs are configured to complete within the 10-hour server limit.
# By running one fit per GPU in parallel, we complete two full fits
# (each taking ~8.34 hours) in 8.34 hours total.

# Exit on error
set -e

# Create log directory
mkdir -p results/logs

echo "========================================================================="
echo "        LAUNCHING PARALLEL JAXLEY PARAMETER RECOVERY FITS ON SERVER"
echo "========================================================================="
echo "This script runs 2 parallel fits (one on each L40S GPU)."
echo "Each fit takes ~8.3 hours and will complete within the 10-hour limit."
echo "========================================================================="

# Launch Fit 1: Seed 151 (Matches NEURON target noise seed) on GPU 0
echo "Launching Fit 1 (Seed 151, identity noise recovery) on GPU 0..."
CUDA_VISIBLE_DEVICES=0 python optimize_jaxley.py \
    --curriculum \
    --gpu \
    --random_init \
    --seed 151 \
    --target_pkl results/data/propofol/no_stimulus/sim_data_propofol_20260611_005525.pkl \
    > results/logs/jaxley_fit_gpu0_seed151.log 2>&1 &
PID_GPU0=$!
echo "  [GPU 0] PID: $PID_GPU0. Log: results/logs/jaxley_fit_gpu0_seed151.log"

# Launch Fit 2: Seed 152 (Different noise seed to test robustness) on GPU 1
echo "Launching Fit 2 (Seed 152, robust recovery) on GPU 1..."
CUDA_VISIBLE_DEVICES=1 python optimize_jaxley.py \
    --curriculum \
    --gpu \
    --random_init \
    --seed 152 \
    --target_pkl results/data/propofol/no_stimulus/sim_data_propofol_20260611_005525.pkl \
    > results/logs/jaxley_fit_gpu1_seed152.log 2>&1 &
PID_GPU1=$!
echo "  [GPU 1] PID: $PID_GPU1. Log: results/logs/jaxley_fit_gpu1_seed152.log"

echo "========================================================================="
echo "Both jobs running in background. PIDs: $PID_GPU0, $PID_GPU1"
echo "To monitor GPU usage, run: watch -n 1 nvidia-smi"
echo "To tail the logs, run: tail -f results/logs/jaxley_fit_gpu0_seed151.log"
echo "========================================================================="

# Wait for both jobs to finish
wait $PID_GPU0
wait $PID_GPU1

echo "========================================================================="
echo "                       ALL JOBS COMPLETED SUCCESSFULLY"
echo "========================================================================="
