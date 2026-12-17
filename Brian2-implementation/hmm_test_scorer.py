import pickle
import numpy as np
import matplotlib.pyplot as plt
import os
import argparse
from hmm_state_scorer import build_ratio_series

def main():
    parser = argparse.ArgumentParser(description="Score any simulation data file using a cached HMM model.")
    parser.add_argument("--data", type=str, required=True, help="Path to the simulation spike .pkl file to score.")
    parser.add_argument("--model", type=str, default="hmm_model_cache.pkl", help="Path to the cached HMM model file.")
    parser.add_argument("--no-plot", action="store_true", help="Disable plotting of the results.")
    args = parser.parse_args()

    # If the user provides a relative path for the model and it doesn't exist,
    # try looking in the same directory as this script.
    model_path = args.model
    if not os.path.exists(model_path):
        script_dir = os.path.dirname(os.path.abspath(__file__))
        fallback_path = os.path.join(script_dir, args.model)
        if os.path.exists(fallback_path):
            model_path = fallback_path

    if not os.path.exists(model_path):
        print(f"Error: Cached model file not found at {args.model}")
        print("Please run hmm_state_scorer.py first to train and cache the model.")
        exit(1)

    if not os.path.exists(args.data):
        print(f"Error: Simulation data file not found at {args.data}")
        exit(1)

    print(f"Loading cached model from: {model_path}")
    with open(model_path, 'rb') as f:
        cache = pickle.load(f)

    model = cache['model']
    scaler = cache['scaler']
    c_state_label = cache['c_state_label']
    window_size = cache.get('window_size', 1500.0)
    step_size = cache.get('step_size', 200.0)
    bin_size = cache.get('bin_size', 20.0)

    print(f"Model parameters: window_size={window_size} ms, step_size={step_size} ms, bin_size={bin_size} ms")
    print(f"Scoring data file: {args.data}")

    ratios, time_points = build_ratio_series(
        args.data, window_size=window_size, step_size=step_size, bin_size=bin_size
    )

    X = ratios.reshape(-1, 1)
    X_scaled = scaler.transform(X)  # CRITICAL: use transform, not fit_transform

    # Viterbi decoding using the cached HMM
    state_seq = model.predict(X_scaled)
    c_mask = state_seq == c_state_label

    c_state_percentage = c_mask.mean() * 100.0
    print(f"\n--- HMM Test Scorer ---")
    print(f"  -> C-state percentage: {c_state_percentage:.2f}%")
    print(f"  -> I-state percentage: {100.0 - c_state_percentage:.2f}%")
    print(f"-----------------------")

    if not args.no_plot:
        means = scaler.inverse_transform(model.means_).flatten()
        
        fig, axes = plt.subplots(2, 1, figsize=(12, 6), sharex=True)

        # Panel 1: raw ratio + state coloring
        ax = axes[0]
        ax.plot(time_points, ratios, color='black', lw=0.8, label='Delta/Beta ratio')
        ax.fill_between(time_points, ratios.min(), ratios.max(),
                        where=c_mask, alpha=0.25, color='green', label='C-state (HMM)')
        ax.axhline(means[c_state_label], color='green', linestyle='--', lw=0.8,
                   label=f'C-state μ={means[c_state_label]:.2f}')
        ax.axhline(means[1 - c_state_label], color='red', linestyle='--', lw=0.8,
                   label=f'I-state μ={means[1-c_state_label]:.2f}')
        ax.set_ylabel("Spectral ratio (delta/beta)")
        ax.set_title(f"HMM scoring (Test Mode): {c_state_percentage:.2f}% C-State")
        ax.legend(fontsize=8)

        # Panel 2: discrete state sequence
        ax2 = axes[1]
        ax2.step(time_points, c_mask.astype(int), color='green', lw=1.2)
        ax2.set_yticks([0, 1])
        ax2.set_yticklabels(['I-state', 'C-state'])
        ax2.set_xlabel("Time (ms)")
        ax2.set_ylabel("Decoded state")

        plt.tight_layout()
        plt.savefig("hmm_test_scoring.png", dpi=300)
        plt.savefig("hmm_test_scoring.pdf")
        print("-> Saved hmm_test_scoring.png and hmm_test_scoring.pdf")

if __name__ == '__main__':
    main()
