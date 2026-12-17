import pickle
import numpy as np
import matplotlib.pyplot as plt
import os
import glob

def tc_gap_score(pkl_path, window_size=1500.0, step_size=200.0, gap_threshold=200.0, plot=False):
    """
    Computes state scoring based on TC population spike gaps.
    Classifies sliding windows of size window_size stepping by step_size.
    A window is I-state if the maximum gap between consecutive TC spikes (or window edges)
    exceeds gap_threshold. Otherwise, it is C-state.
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

    c_mask = state_seq  # True for C-state, False for I-state
    c_state_percentage = c_mask.mean() * 100.0
    i_state_percentage = 100.0 - c_state_percentage
    i_fraction = i_state_percentage / 100.0
    
    # Categorical label matching analyze_perturbations.py
    if i_fraction >= 0.95:
        category = 'All'
    elif i_fraction >= 0.55:
        category = 'Most'
    elif i_fraction >= 0.45:
        category = 'Half'
    elif i_fraction >= 0.10:
        category = 'Some'
    else:
        category = 'None'

    print(f"\n--- TC Spike Gap Scorer ---")
    print(f"  Analysed file: {os.path.basename(pkl_path)}")
    print(f"  TC Spikes count: {len(tc_spikes)}")
    print(f"  Total windows: {len(window_starts)}")
    print(f"  Gap threshold: {gap_threshold} ms")
    print(f"  -> C-state percentage: {c_state_percentage:.2f}%")
    print(f"  -> I-state percentage: {i_state_percentage:.2f}%")
    print(f"  -> Categorical Label: {category}")
    print(f"---------------------------")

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
        ax3.step(time_points, c_mask.astype(int), color='green', lw=1.5, where='mid')
        ax3.set_yticks([0, 1])
        ax3.set_yticklabels(['I-state', 'C-state'])
        ax3.set_xlabel("Time (ms)")
        ax3.set_ylabel("Decoded State")
        ax3.set_xlim(0, max_time)
        ax3.grid(True, alpha=0.3)

        plt.tight_layout()
        plt.savefig("tc_gap_scoring.png", dpi=300)
        plt.savefig("tc_gap_scoring.pdf")
        print("-> Saved tc_gap_scoring.png and tc_gap_scoring.pdf")
        plt.close()

    return c_state_percentage, category

if __name__ == '__main__':
    script_dir = os.path.dirname(os.path.abspath(__file__))
    
    # We first search in no_stimulus and then stimulus folder for any pkl files
    pattern_no_stim = os.path.join(script_dir, "results/data/propofol/no_stimulus/sim_data_propofol_*.pkl")
    pattern_stim = os.path.join(script_dir, "results/data/propofol/*/stimulus/sim_*.pkl")
    pattern_direct = os.path.join(script_dir, "results/data/propofol/sim_data_propofol_*.pkl")
    
    pkl_files = glob.glob(pattern_no_stim) + glob.glob(pattern_stim) + glob.glob(pattern_direct)
    
    if not pkl_files:
        # Check parent data directory too
        pattern_fallback = os.path.join(script_dir, "results/data/**/*.pkl")
        pkl_files = glob.glob(pattern_fallback, recursive=True)

    if not pkl_files:
        print("No simulation data files found.")
        exit(1)
        
    latest_file = max(pkl_files, key=os.path.getmtime)
    print(f"Analyzing latest simulation data: {latest_file}")

    tc_gap_score(
        latest_file,
        window_size=1500.0,
        step_size=200.0,
        gap_threshold=200.0,
        plot=True
    )
