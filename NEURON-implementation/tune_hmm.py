import pickle
import numpy as np
import glob
import os
from scipy.signal import welch
from hmmlearn.hmm import GaussianHMM
from sklearn.preprocessing import StandardScaler

def build_ratio_series(pkl_path, window_size, step_size, bin_size):
    with open(pkl_path, 'rb') as f:
        data = pickle.load(f)
    spikes = data['spikes']
    params = data['network_params']
    tVec = np.array(spikes['tVec'])
    idVec = np.array(spikes['idVec'])
    py_end = params['Npy']
    py_t = tVec[idVec < py_end]
    
    max_time = 30000.0
    fs = 1000.0 / bin_size
    bins = np.arange(0, max_time + bin_size, bin_size)
    counts, _ = np.histogram(py_t, bins=bins)
    
    window_bins = int(window_size / bin_size)
    step_bins   = int(step_size / bin_size)
    ratios, time_points = [], []
    for start in range(0, len(counts) - window_bins, step_bins):
        epoch = counts[start : start + window_bins]
        freqs, psd = welch(epoch, fs=fs, nperseg=len(epoch))
        low_mask  = (freqs >= 0.5) & (freqs <= 4.0)
        high_mask = (freqs >= 8.0) & (freqs <= 20.0)
        low_power  = np.trapezoid(psd[low_mask],  freqs[low_mask])
        high_power = np.trapezoid(psd[high_mask], freqs[high_mask])
        ratio = low_power / high_power if high_power > 0 else 100.0
        ratios.append(ratio)
        time_points.append(start * bin_size + window_size / 2)
    return np.array(ratios), np.array(time_points)

def evaluate_params(pkl_path, window_size, step_size, bin_size):
    try:
        ratios, time_points = build_ratio_series(pkl_path, window_size, step_size, bin_size)
        if len(ratios) < 10:
            return None
        X = ratios.reshape(-1, 1)
        scaler = StandardScaler()
        X_scaled = scaler.fit_transform(X)
        model = GaussianHMM(n_components=2, covariance_type="full", n_iter=100, random_state=42, tol=1e-4)
        model.fit(X_scaled)
        state_seq = model.predict(X_scaled)
        means = scaler.inverse_transform(model.means_).flatten()
        c_state_label = int(np.argmin(means))
        c_mask = state_seq == c_state_label
        c_percentage = c_mask.mean() * 100.0
        
        # Calculate loss against visual target:
        # Before 12.0s: target is 0 (I-state)
        # After 12.0s: target is 1 (C-state)
        target = (time_points >= 12000.0).astype(int)
        prediction = c_mask.astype(int)
        
        # Loss function:
        # 1. Prediction error (misclassified time points)
        pred_error = np.mean(np.abs(prediction - target))
        
        # 2. Deviation from 60% target occupancy
        pct_error = np.abs(c_percentage - 60.0) / 100.0
        
        # Combined loss (mostly based on prediction error to ensure transition timing, plus occupancy regularization)
        loss = pred_error + 0.5 * pct_error
        
        return {
            'loss': loss,
            'pred_error': pred_error,
            'c_percentage': c_percentage,
            'time_points': time_points,
            'c_mask': c_mask
        }
    except Exception as e:
        return None

if __name__ == '__main__':
    # Find latest NEURON file
    pattern = "/home/virendra/Study/IIT Delhi MSR EE/MSR Project/Anesthesia Computational Model/thalamocortical-propofol-soplata23/NEURON-implementation/results/data/propofol/no_stimulus/sim_data_propofol_*.pkl"
    pkl_files = glob.glob(pattern)
    if not pkl_files:
        print("No simulation data files found.")
        exit(1)
    latest_file = max(pkl_files, key=os.path.getmtime)
    print(f"Tuning HMM on latest file: {latest_file}")
    
    best_loss = float('inf')
    best_params = None
    best_results = None
    
    # Search grid
    window_sizes = [1000.0, 1500.0, 2000.0, 2500.0, 3000.0, 4000.0]
    step_sizes   = [50.0, 100.0, 200.0, 300.0, 400.0, 500.0]
    bin_sizes    = [5.0, 10.0, 15.0, 20.0]
    
    for w in window_sizes:
        for s in step_sizes:
            for b in bin_sizes:
                # Ensure integer bins
                if (w / b) != int(w / b) or (s / b) != int(s / b):
                    continue
                res = evaluate_params(latest_file, w, s, b)
                if res is not None:
                    if res['loss'] < best_loss:
                        best_loss = res['loss']
                        best_params = (w, s, b)
                        best_results = res
                        
    print("\nBest Parameters Found:")
    print(f"  Window Size: {best_params[0]} ms")
    print(f"  Step Size:   {best_params[1]} ms")
    print(f"  Bin Size:    {best_params[2]} ms")
    print(f"  Decoded C-State Occupancy: {best_results['c_percentage']:.2f}%")
    print(f"  Visual alignment loss: {best_loss:.4f} (prediction error: {best_results['pred_error']:.4f})")
    
    # Print the states decoded around 12.0s
    t = best_results['time_points']
    mask = best_results['c_mask']
    print("\nState transition timing:")
    for idx in range(len(t)):
        if idx % max(1, len(t) // 15) == 0 or (idx > 0 and t[idx-1] < 12000.0 and t[idx] >= 12000.0):
            state = "C-state" if mask[idx] else "I-state"
            print(f"  t = {t[idx]/1000.0:.2f} s: {state}")
