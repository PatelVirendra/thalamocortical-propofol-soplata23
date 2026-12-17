#!/bin/bash

# Configuration
LIST_FILE="perturbations_list.txt"
START_TIME=7500
END_TIME=14900
STEP_SIZE=100

PYTHON_CMD="python run_simulation.py --duration 15000 --gpu"

# Clear the previous list
> $LIST_FILE

echo "Generating command list for Jaxley $LIST_FILE..."

# Generate the commands
for stim_start in $(seq $START_TIME $STEP_SIZE $END_TIME); do
    # Figure 4 Experiments: C-State to I-State
    echo "$PYTHON_CMD --condition propofol_mostly_c --stim_type sync --stim_start $stim_start" >> $LIST_FILE
    echo "$PYTHON_CMD --condition propofol_mostly_c --stim_type desync --stim_start $stim_start" >> $LIST_FILE
    
    # Figure 5 Experiments: I-State to C-State
    echo "$PYTHON_CMD --condition propofol_mostly_i --stim_type sync --stim_start $stim_start" >> $LIST_FILE
    echo "$PYTHON_CMD --condition propofol_mostly_i --stim_type desync --stim_start $stim_start" >> $LIST_FILE
done

echo "Done. Generated $(wc -l < $LIST_FILE) commands."
