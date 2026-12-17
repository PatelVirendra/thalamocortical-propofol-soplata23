import pickle
import numpy as np
import matplotlib.pyplot as plt
from scipy.signal import welch
from hmmlearn.hmm import GaussianHMM
from sklearn.preprocessing import StandardScaler

# ==========================================
# CORE: BUILD RATIO TIMESERIES
# ==========================================
def build_ratio_series(pkl_path, window_size=2000.0, step_size=500.0, bin_size=5.0):
    """
    Converts spike data → sliding window spectral ratio timeseries.
    Returns (ratios, time_points) as numpy arrays.
    bin_size=5ms → fs=200Hz, Nyquist=100Hz, resolves beta band properly.
    """
    with open(pkl_path, 'rb') as f:
        data = pickle.load(f)

    spikes = data['spikes']
    params = data['network_params']
    tVec = np.array(spikes['tVec'])
    idVec = np.array(spikes['idVec'])

    # Isolate PY cells only
    py_end = params['Npy']
    mask = idVec < py_end
    py_t = tVec[mask]

    max_time = 30000.0
    fs = 1000.0 / bin_size  # e.g. 200 Hz

    bins = np.arange(0, max_time + bin_size, bin_size)
    counts, _ = np.histogram(py_t, bins=bins)

    window_bins = int(window_size / bin_size)
    step_bins   = int(step_size / bin_size)

    ratios, time_points = [], []

    for start in range(0, len(counts) - window_bins, step_bins):
        epoch = counts[start : start + window_bins]
        freqs, psd = welch(epoch, fs=fs, nperseg=len(epoch))

        low_mask  = (freqs >= 0.5) & (freqs <= 4.0)   # delta
        high_mask = (freqs >= 8.0) & (freqs <= 20.0)  # alpha/low-beta

        low_power  = np.trapezoid(psd[low_mask],  freqs[low_mask])
        high_power = np.trapezoid(psd[high_mask], freqs[high_mask])

        ratio = low_power / high_power if high_power > 0 else 100.0
        ratios.append(ratio)
        time_points.append(start * bin_size + window_size / 2)

    return np.array(ratios), np.array(time_points)


# ==========================================
# HMM SCORING
# ==========================================
def hmm_score(pkl_path, window_size=2000.0, step_size=500.0, bin_size=5.0,
              n_iter=200, plot=False):
    """
    Fits a 2-state GaussianHMM on the ratio timeseries.
    State assignment is automatic — polarity resolved by comparing learned means.
    Returns c_state_percentage and the fitted model for inspection.
    """
    ratios, time_points = build_ratio_series(
        pkl_path, window_size=window_size, step_size=step_size, bin_size=bin_size
    )

    # HMM expects (n_samples, n_features) — reshape for 1D feature
    X = ratios.reshape(-1, 1)

    # Optional: StandardScaler helps convergence when ratio dynamic range is large
    scaler = StandardScaler()
    X_scaled = scaler.fit_transform(X)

    model = GaussianHMM(
        n_components=2,
        covariance_type="full",
        n_iter=n_iter,
        random_state=42,
        tol=1e-4
    )
    model.fit(X_scaled)

    # Viterbi decoding — most likely state sequence globally
    state_seq = model.predict(X_scaled)

    # ---- Polarity resolution ----
    # The state with LOWER mean ratio = C-state (desynchronized, flat spectrum)
    # The state with HIGHER mean ratio = I-state (strong delta, synchronized)
    means = scaler.inverse_transform(model.means_).flatten()
    c_state_label = int(np.argmin(means))   # lower ratio → C-state
    c_mask = state_seq == c_state_label

    c_state_percentage = c_mask.mean() * 100.0

    # Print learned parameters for inspection
    print(f"\n--- HMM learned parameters ---")
    for i in range(2):
        label = "C-state" if i == c_state_label else "I-state"
        m = means[i]
        s = np.sqrt(
            scaler.scale_[0]**2 *
            model.covars_[i].flatten()[0]
        )
        print(f"  State {i} ({label}): μ={m:.3f}, σ={s:.3f}")
    print(f"Transition matrix A:\n{model.transmat_}")
    print(f"-> {c_state_percentage:.2f}% C-State\n")

    if plot:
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
        ax.set_title(f"HMM scoring: {c_state_percentage:.2f}% C-State")
        ax.legend(fontsize=8)

        # Panel 2: discrete state sequence
        ax2 = axes[1]
        ax2.step(time_points, c_mask.astype(int), color='green', lw=1.2)
        ax2.set_yticks([0, 1])
        ax2.set_yticklabels(['I-state', 'C-state'])
        ax2.set_xlabel("Time (ms)")
        ax2.set_ylabel("Decoded state")

        plt.tight_layout()
        plt.savefig("hmm_scoring.png", dpi=300)
        plt.savefig("hmm_scoring.pdf")
        print("-> Saved hmm_scoring.png and hmm_scoring.pdf")

    return c_state_percentage, model

# ==========================================
# EXECUTION
# ==========================================
if __name__ == '__main__':
    import glob
    import os
    script_dir = os.path.dirname(os.path.abspath(__file__))
    pattern = os.path.join(script_dir, "results/data/propofol/no_stimulus/sim_data_propofol_*.pkl")
    pkl_files = glob.glob(pattern)
    if not pkl_files:
        print(f"No simulation data files found at: {pattern}")
        exit(1)
    # Sort files by modification time to get the latest one
    latest_file = max(pkl_files, key=os.path.getmtime)
    print(f"Analyzing latest simulation data: {latest_file}")

    score, model = hmm_score(
        latest_file,
        window_size=1500.0,
        step_size=200.0,
        bin_size=20.0,
        n_iter=10,
        plot=True
    )

