import os
import sys
import json
import pickle
import argparse
import numpy as np

# Ensure optimization directory is in path
sys.path.append(os.path.dirname(os.path.abspath(__file__)))

from optimization_targets import (
    PARAM_NAMES,
    FREE_PARAMS,
    FROZEN_PARAMS,
    PARAM_BOUNDS,
    NUM_PARAMS,
)


def load_checkpoint_result(filepath):
    if not os.path.exists(filepath):
        raise FileNotFoundError(f"File not found: {filepath}")

    if filepath.endswith('.json'):
        with open(filepath, 'r') as f:
            data = json.load(f)
        raw_params = data.get('best_params_log10') or data.get('best_params') or data.get('params')
        if raw_params is None and 'parameters_log10' in data:
            raw_params = [data['parameters_log10'][name] for name in PARAM_NAMES]
        if raw_params is None:
            raise ValueError(f"Could not find parameter vector in {filepath}")
        params = np.array(raw_params, dtype=np.float32)
        fit = float(data.get('best_fitness', data.get('best_loss', data.get('fitness', np.nan))))
        return params, fit
    elif filepath.endswith('.pkl'):
        with open(filepath, 'rb') as f:
            loaded_obj = pickle.load(f)
        if isinstance(loaded_obj, list) and len(loaded_obj) > 0:
            last = loaded_obj[-1]
            if isinstance(last, dict):
                if 'incumbent_ind' in last:
                    params = np.array(last['incumbent_ind'], dtype=np.float32)
                elif 'best_params_log10' in last and last['best_params_log10'] is not None:
                    params = np.array(last['best_params_log10'], dtype=np.float32)
                elif 'best_params' in last:
                    params = np.array(last['best_params'], dtype=np.float32)
                elif 'params' in last:
                    params = np.array(last['params'], dtype=np.float32)
                elif 'population' in last:
                    params = np.array(last['population'][0], dtype=np.float32)
                else:
                    raise ValueError(f"Cannot parse parameter vector from {filepath}")
                fit = float(last.get('incumbent_fit', last.get('best_fitness', last.get('best_loss', last.get('loss', np.nan)))))
                return params, fit
    raise ValueError(f"Unsupported format or unparseable checkpoint file: {filepath}")


def compare_basins(file1, file2, threshold_dex=0.20):
    p1, fit1 = load_checkpoint_result(file1)
    p2, fit2 = load_checkpoint_result(file2)

    assert len(p1) == NUM_PARAMS and len(p2) == NUM_PARAMS, f"Parameter vectors must have length {NUM_PARAMS}"

    print("=" * 85)
    print("BASIN COMPARISON REPORT — UNIFIED PIPELINE")
    print(f"File 1: {file1} (Final Loss: {fit1:.6f})")
    print(f"File 2: {file2} (Final Loss: {fit2:.6f})")
    print("=" * 85)
    print(f"{'Idx':<4} {'Parameter':<16} {'Run 1 (log10)':<14} {'Run 2 (log10)':<14} {'Abs Diff (dex)':<16} {'Role':<10}")
    print("-" * 85)

    exceeded = []
    for j in range(NUM_PARAMS):
        val1 = float(p1[j])
        val2 = float(p2[j])
        abs_diff = abs(val1 - val2)
        is_free = j in FREE_PARAMS
        role_str = "ACTIVE" if is_free else "FROZEN"

        if is_free and abs_diff >= threshold_dex:
            exceeded.append((PARAM_NAMES[j], abs_diff))

        print(f"{j:<4} {PARAM_NAMES[j]:<16} {val1:<14.6f} {val2:<14.6f} {abs_diff:<16.6f} {role_str:<10}")

    print("=" * 85)
    if len(exceeded) == 0:
        print(f"VERDICT: SAME BASIN (all 5 active parameters differ by < {threshold_dex:.2f} dex)")
    else:
        exceeded_str = ", ".join([f"{name} ({diff:.4f} dex)" for name, diff in exceeded])
        print(f"VERDICT: DIFFERENT BASIN (exceeded {threshold_dex:.2f} dex threshold for: {exceeded_str})")
    print("=" * 85 + "\n")


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description="Compare optimization basin convergence between two checkpoints.")
    parser.add_argument('file1', type=str, help="Path to first checkpoint/history file (.pkl or .json)")
    parser.add_argument('file2', type=str, help="Path to second checkpoint/history file (.pkl or .json)")
    parser.add_argument('--threshold-dex', type=float, default=0.20, help="Difference threshold in dex for same vs different basin verdict (default: 0.20 dex)")

    args = parser.parse_args()
    compare_basins(args.file1, args.file2, threshold_dex=args.threshold_dex)
