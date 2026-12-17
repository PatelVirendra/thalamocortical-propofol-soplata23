import pickle
import numpy as np
import matplotlib.pyplot as plt
import os
import glob
import argparse

def apply_dwell_time(state_seq, step_size, dwell_time):
    """
    Applies a minimum dwell time filter to a binary state sequence.
    Any proposed transition must persist for at least `dwell_time` ms
    (corresponding to `min_steps` consecutive samples), otherwise it is reverted.
    """
    min_steps = int(np.ceil(dwell_time / step_size))
    if min_steps <= 1:
        return state_seq.copy()
        
    filtered = state_seq.copy()
    n = len(filtered)
    
    i = 1
    while i < n:
        if filtered[i] != filtered[i-1]:
            # Transition proposed. Check if it persists for min_steps
            proposed_state = filtered[i]
            # End index of the check window
            end_idx = min(i + min_steps, n)
            # Remaining length in sequence
            actual_steps = end_idx - i
            
            # Check if all elements in the window match the proposed state
            if np.all(filtered[i:end_idx] == proposed_state) and actual_steps >= min_steps:
                # Yes, it persists! Accept it and advance our pointer by actual_steps.
                i += actual_steps
            else:
                # No, it doesn't persist! Revert it to the previous state.
                filtered[i] = filtered[i-1]
                i += 1
        else:
            i += 1
            
    return filtered

def tc_gap_score_fixed(pkl_path, window_size=1500.0, step_size=200.0, gap_threshold=200.0, dwell_time=600.0, plot=False):
    """
    Computes state scoring based on TC population spike gaps with a minimum dwell time.
    """
    with open(pkl_path, 'rb') as f:
        data = pickle.load(f)

    spikes = data['spikes']
    params = data['network_params']
    tVec = np.array(spikes['tVec'])
    idVec = np.array(spikes['idVec'])

    Npy = params['Npy']
    Ninh = params['Ninh']
    Ntc = params['Ntc']

    # TC cells are index-positioned after PY and IN
    tc_start = Npy + Ninh
    tc_end = Npy + Ninh + Ntc

    # Extract TC population spikes
    tc_mask = (idVec >= tc_start) & (idVec < tc_end)
    tc_spikes = np.sort(tVec[tc_mask])

    # Determine maximum simulation time
    max_time = params.get('duration', None)
    if max_time is None or max_time <= 0:
        max_time = np.max(tVec) if len(tVec) > 0 else 30000.0

    # Sliding window bounds (matches HMM sliding window structure)
    window_starts = np.arange(0.0, max_time - window_size + step_size, step_size)
    
    state_seq = []
    max_gaps = []
    time_points = []

    for w_start in window_starts:
        w_end = w_start + window_size
        time_points.append(w_start + window_size / 2.0)
        
        # Spikes within the current window
        w_spikes = tc_spikes[(tc_spikes >= w_start) & (tc_spikes <= w_end)]
        
        if len(w_spikes) == 0:
            # No spikes: the gap is the entire window size
            max_gap = window_size
        else:
            # Spikes exist: calculate gaps between consecutive spikes,
            # and from window edges to the first/last spikes.
            gaps = [w_spikes[0] - w_start]
            if len(w_spikes) > 1:
                gaps.extend(np.diff(w_spikes))
            gaps.append(w_end - w_spikes[-1])
            max_gap = np.max(gaps)
            
        max_gaps.append(max_gap)
        # Classify: gap > threshold -> I-state (0), else -> C-state (1)
        is_c_state = max_gap <= gap_threshold
        state_seq.append(is_c_state)

    state_seq = np.array(state_seq)
    max_gaps = np.array(max_gaps)
    time_points = np.array(time_points)

    # Apply dwell time transition filter (debounce)
    filtered_seq = apply_dwell_time(state_seq, step_size, dwell_time)

    # Calculations for raw (unfiltered) sequence
    c_mask_raw = state_seq
    c_perc_raw = c_mask_raw.mean() * 100.0
    i_perc_raw = 100.0 - c_perc_raw
    i_frac_raw = i_perc_raw / 100.0

    # Calculations for filtered sequence
    c_mask_filt = filtered_seq
    c_perc_filt = c_mask_filt.mean() * 100.0
    i_perc_filt = 100.0 - c_perc_filt
    i_frac_filt = i_perc_filt / 100.0
    
    # Categorical label matching analyze_perturbations.py
    def get_category(i_fraction):
        if i_fraction >= 0.95:
            return 'All'
        elif i_fraction >= 0.55:
            return 'Most'
        elif i_fraction >= 0.45:
            return 'Half'
        elif i_fraction >= 0.10:
            return 'Some'
        else:
            return 'None'

    category_raw = get_category(i_frac_raw)
    category_filt = get_category(i_frac_filt)

    print(f"\n--- TC Spike Gap Scorer (Fixed) ---")
    print(f"  Analysed file: {os.path.basename(pkl_path)}")
    print(f"  TC Spikes count: {len(tc_spikes)}")
    print(f"  Total windows: {len(window_starts)}")
    print(f"  Gap threshold: {gap_threshold} ms")
    print(f"  Dwell time: {dwell_time} ms (min steps: {int(np.ceil(dwell_time / step_size))})")
    print(f"  [RAW/UNFILTERED]")
    print(f"    -> C-state percentage: {c_perc_raw:.2f}%")
    print(f"    -> I-state percentage: {i_perc_raw:.2f}%")
    print(f"    -> Categorical Label: {category_raw}")
    print(f"  [FILTERED (DWELL-TIME)]")
    print(f"    -> C-state percentage: {c_perc_filt:.2f}%")
    print(f"    -> I-state percentage: {i_perc_filt:.2f}%")
    print(f"    -> Categorical Label: {category_filt}")
    print(f"-----------------------------------")

    if plot:
        fig, axes = plt.subplots(3, 1, figsize=(12, 8), sharex=True)

        # Panel 1: TC Raster plot
        ax = axes[0]
        tc_ids = idVec[tc_mask]
        tc_t = tVec[tc_mask]
        ax.scatter(tc_t, tc_ids, marker='|', s=20, color='blue', label='TC Spikes')
        ax.set_ylabel("TC Cell GID")
        ax.set_title(f"TC Spikes Raster (Total: {len(tc_t)})")
        ax.grid(True, alpha=0.3)

        # Panel 2: Max gap per window
        ax2 = axes[1]
        ax2.plot(time_points, max_gaps, color='purple', lw=1.2, label='Max Spike Gap')
        ax2.axhline(gap_threshold, color='red', linestyle='--', lw=1.0, label=f'Threshold ({gap_threshold} ms)')
        ax2.set_ylabel("Max Gap in Window (ms)")
        ax2.legend()
        ax2.grid(True, alpha=0.3)

        # Panel 3: Decoded State Sequence
        ax3 = axes[2]
        ax3.step(time_points, state_seq.astype(int), color='orange', linestyle='--', alpha=0.6, lw=1.2, where='mid', label='Raw (Unfiltered)')
        ax3.step(time_points, filtered_seq.astype(int), color='green', lw=1.8, where='mid', label='Filtered (Dwell-Time)')
        ax3.set_yticks([0, 1])
        ax3.set_yticklabels(['I-state', 'C-state'])
        ax3.set_xlabel("Time (ms)")
        ax3.set_ylabel("Decoded State")
        ax3.set_xlim(0, max_time)
        ax3.legend()
        ax3.grid(True, alpha=0.3)

        plt.tight_layout()
        plt.savefig("tc_gap_scoring_fixed.png", dpi=300)
        plt.savefig("tc_gap_scoring_fixed.pdf")
        print("-> Saved tc_gap_scoring_fixed.png and tc_gap_scoring_fixed.pdf")
        plt.close()

    return c_perc_filt, category_filt

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description="State scoring based on TC population spike gaps with minimum dwell-time filter.")
    parser.add_argument("--data", type=str, help="Path to the simulation spike .pkl file to score.")
    parser.add_argument("--window-size", type=float, default=1500.0, help="Sliding window size in ms (default: 1500.0).")
    parser.add_argument("--step-size", type=float, default=200.0, help="Sliding window step size in ms (default: 200.0).")
    parser.add_argument("--gap-threshold", type=float, default=200.0, help="TC spike gap threshold in ms (default: 200.0).")
    parser.add_argument("--dwell-time", type=float, default=600.0, help="Minimum dwell time in ms to persist state (default: 600.0).")
    parser.add_argument("--no-plot", action="store_true", help="Disable plotting of the results.")
    args = parser.parse_args()

    if not args.data:
        script_dir = os.path.dirname(os.path.abspath(__file__))
        pattern_no_stim = os.path.join(script_dir, "results/data/propofol/no_stimulus/sim_data_propofol_*.pkl")
        pattern_stim = os.path.join(script_dir, "results/data/propofol/*/stimulus/sim_*.pkl")
        pattern_direct = os.path.join(script_dir, "results/data/propofol/sim_data_propofol_*.pkl")
        
        pkl_files = glob.glob(pattern_no_stim) + glob.glob(pattern_stim) + glob.glob(pattern_direct)
        
        if not pkl_files:
            pattern_fallback = os.path.join(script_dir, "results/data/**/*.pkl")
            pkl_files = glob.glob(pattern_fallback, recursive=True)

        if not pkl_files:
            print("Error: No simulation data files found in the default directory setup.")
            exit(1)
            
        data_file = max(pkl_files, key=os.path.getmtime)
        print(f"Fallback: Analyzing latest simulation data: {data_file}")
    else:
        data_file = args.data
        if not os.path.exists(data_file):
            print(f"Error: Specified data file not found at {data_file}")
            exit(1)
        print(f"Analyzing specified simulation data: {data_file}")

    tc_gap_score_fixed(
        data_file,
        window_size=args.window_size,
        step_size=args.step_size,
        gap_threshold=args.gap_threshold,
        dwell_time=args.dwell_time,
        plot=not args.no_plot
    )
