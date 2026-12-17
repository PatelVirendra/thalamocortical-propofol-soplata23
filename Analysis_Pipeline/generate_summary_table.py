#!/usr/bin/env python3
"""
generate_summary_table.py
-------------------------
Loads the latest simulation data from NEURON, Brian2, and Jaxley,
computes the summary statistics (mean +/- SEM or percentages),
prints them in the terminal as Markdown, and saves them in Markdown and LaTeX format.
"""

import os
import glob
import pickle
import numpy as np
from scipy.signal import butter, sosfiltfilt, welch, decimate
from hmmlearn.hmm import GaussianHMM
from sklearn.preprocessing import StandardScaler

# Framework settings
FRAMEWORKS = ['NEURON', 'Brian2', 'Jaxley']

# ==========================================
# 1. PATH RESOLUTION & DATA LOADING
# ==========================================
def get_project_root():
    script_dir = os.path.dirname(os.path.abspath(__file__))
    if os.path.basename(script_dir) == 'Analysis_Pipeline':
        return os.path.dirname(script_dir)
    return script_dir

def find_latest_pkl(project_root, engine):
    pattern = os.path.join(project_root, f"{engine}-implementation", 'results', 'data', 'propofol', 'no_stimulus', 'sim_data_propofol_*.pkl')
    files = glob.glob(pattern)
    if not files:
        raise FileNotFoundError(f"No simulation data files found matching: {pattern}")
    return max(files, key=os.path.getmtime)

def load_data(project_root):
    data = {}
    print("=" * 80)
    print("LOCATING LATEST SIMULATION DATA FILES FOR SUMMARY TABLE")
    print("=" * 80)
    for fw in FRAMEWORKS:
        path = find_latest_pkl(project_root, fw)
        print(f"  {fw:<8}: Loading {os.path.basename(path)}")
        with open(path, 'rb') as f:
            data[fw] = pickle.load(f)
    print("=" * 80 + "\n")
    return data

# ==========================================
# 2. ANALYSIS HELPERS
# ==========================================
def bandpass_filter(data, lowcut, highcut, fs, order=2):
    nyq = 0.5 * fs
    low = lowcut / nyq
    high = highcut / nyq
    sos = butter(order, [low, high], btype='band', output='sos')
    return sosfiltfilt(sos, data)

def process_eeg(time, signal, lowcut=0.1, highcut=50.0, target_fs=200.0):
    dt_ms = time[1] - time[0]
    fs_original = 1000.0 / dt_ms
    signal_centered = signal - np.mean(signal)
    filtered = bandpass_filter(signal_centered, lowcut, highcut, fs_original)
    dec_factor = int(fs_original / target_fs)
    downsampled = decimate(filtered, dec_factor, zero_phase=True)
    time_ds = time[::dec_factor] / 1000.0
    min_len = min(len(downsampled), len(time_ds))
    return time_ds[:min_len], downsampled[:min_len]

def compute_hmm_states(data_dict, window_size=1500.0, step_size=200.0, bin_size=20.0):
    spikes = data_dict['spikes']
    params = data_dict['network_params']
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

    ratios = np.array(ratios)
    
    X = ratios.reshape(-1, 1)
    scaler = StandardScaler()
    X_scaled = scaler.fit_transform(X)
    
    model = GaussianHMM(n_components=2, covariance_type="full", n_iter=10, random_state=42, tol=1e-4)
    model.fit(X_scaled)
    state_seq = model.predict(X_scaled)
    
    means = scaler.inverse_transform(model.means_).flatten()
    c_state_label = int(np.argmin(means))
    
    c_mask = (state_seq == c_state_label)
    c_pct = c_mask.mean() * 100.0
    return c_pct

def get_population_rates(data_dict):
    spikes = data_dict['spikes']
    params = data_dict['network_params']
    tVec = np.array(spikes['tVec'])
    idVec = np.array(spikes['idVec'])
    
    Npy, Ninh, Ntc, Nre = params['Npy'], params['Ninh'], params['Ntc'], params['Nre']
    duration_s = 30.0
    
    py_rates = np.array([np.sum(idVec == gid) / duration_s for gid in range(Npy)])
    in_rates = np.array([np.sum(idVec == gid) / duration_s for gid in range(Npy, Npy + Ninh)])
    tc_rates = np.array([np.sum(idVec == gid) / duration_s for gid in range(Npy + Ninh, Npy + Ninh + Ntc)])
    re_rates = np.array([np.sum(idVec == gid) / duration_s for gid in range(Npy + Ninh + Ntc, Npy + Ninh + Ntc + Nre)])
    
    return py_rates, in_rates, tc_rates, re_rates

def get_windowed_powers(eeg_ds, fs=200, window_len_s=1.0):
    n_samples_per_win = int(window_len_s * fs)
    n_wins = len(eeg_ds) // n_samples_per_win
    delta_powers, alpha_powers = [], []
    for i in range(n_wins):
        win_data = eeg_ds[i * n_samples_per_win : (i + 1) * n_samples_per_win]
        freqs, psd = welch(win_data, fs=fs, nperseg=n_samples_per_win)
        
        delta_mask = (freqs >= 0.5) & (freqs <= 4.0)
        alpha_mask = (freqs >= 8.0) & (freqs <= 12.0)
        
        delta_p = np.trapezoid(psd[delta_mask], freqs[delta_mask])
        alpha_p = np.trapezoid(psd[alpha_mask], freqs[alpha_mask])
        
        delta_powers.append(delta_p)
        alpha_powers.append(alpha_p)
    return np.array(delta_powers), np.array(alpha_powers)

# ==========================================
# 3. MAIN SCRIPT WORKFLOW
# ==========================================
def main():
    root = get_project_root()
    data = load_data(root)
    
    # Compute all values
    results = {}
    for fw in FRAMEWORKS:
        d = data[fw]
        # Rates
        py, inh, tc, re = get_population_rates(d)
        
        # C-state occupancy
        c_pct = compute_hmm_states(d)
        
        # LFP Power
        eeg_time = np.array(d['eeg']['time'])
        eeg_sig = np.array(d['eeg']['signal'])
        t_ds, eeg_ds = process_eeg(eeg_time, eeg_sig)
        dp_raw, ap_raw = get_windowed_powers(eeg_ds)
        
        # Decibel of mean
        dp_mean_db = 10 * np.log10(np.mean(dp_raw))
        ap_mean_db = 10 * np.log10(np.mean(ap_raw))
        # Standard deviation in the dB domain across windows for SEM calculation
        dp_db = 10 * np.log10(dp_raw)
        ap_db = 10 * np.log10(ap_raw)
        dp_sem_db = np.std(dp_db) / np.sqrt(len(dp_db))
        ap_sem_db = np.std(ap_db) / np.sqrt(len(ap_db))
        
        results[fw] = {
            'py_mean': np.mean(py), 'py_sem': np.std(py) / np.sqrt(len(py)),
            'in_mean': np.mean(inh), 'in_sem': np.std(inh) / np.sqrt(len(inh)),
            'tc_mean': np.mean(tc), 'tc_sem': np.std(tc) / np.sqrt(len(tc)),
            're_mean': np.mean(re), 're_sem': np.std(re) / np.sqrt(len(re)),
            'c_pct': c_pct,
            'dp_mean': dp_mean_db, 'dp_sem': dp_sem_db,
            'ap_mean': ap_mean_db, 'ap_sem': ap_sem_db,
        }
        
    # Construct Markdown Table
    md_lines = [
        "# Cross-Framework Agreement Summary Statistics",
        "",
        "| Metric | NEURON | Brian2 | Jaxley |",
        "|---|---|---|---|",
    ]
    
    metrics_def = [
        ('PY Firing Rate (Hz)', 'py_mean', 'py_sem', '{:.2f} ± {:.2f}'),
        ('IN Firing Rate (Hz)', 'in_mean', 'in_sem', '{:.2f} ± {:.2f}'),
        ('TC Firing Rate (Hz)', 'tc_mean', 'tc_sem', '{:.2f} ± {:.2f}'),
        ('RE Firing Rate (Hz)', 're_mean', 're_sem', '{:.2f} ± {:.2f}'),
        ('C-state Occupancy (%)', 'c_pct', None, '{:.1f}%'),
        ('Delta Band Power (dB)', 'dp_mean', 'dp_sem', '{:.1f} ± {:.1f}'),
        ('Alpha Band Power (dB)', 'ap_mean', 'ap_sem', '{:.1f} ± {:.1f}'),
    ]
    
    for label, mean_key, sem_key, fmt in metrics_def:
        row = f"| **{label}** | "
        for fw in FRAMEWORKS:
            res = results[fw]
            if sem_key:
                row += fmt.format(res[mean_key], res[sem_key]) + " | "
            else:
                row += fmt.format(res[mean_key]) + " | "
        md_lines.append(row)
        
    md_content = "\n".join(md_lines)
    
    # Print in terminal
    print(md_content)
    print("\n" + "="*80 + "\n")
    
    # Save as Markdown
    os.makedirs(os.path.join(root, 'Analysis_Pipeline', 'figures'), exist_ok=True)
    md_path = os.path.join(root, 'Analysis_Pipeline', 'figures', 'summary_table.md')
    with open(md_path, 'w') as f:
        f.write(md_content + "\n")
    print(f"Saved Markdown table to: {md_path}")
    
    # Construct LaTeX Table
    tex_lines = [
        "\\begin{table}[h]",
        "\\centering",
        "\\caption{Summary of quantitative agreement across simulation frameworks (Mean $\\pm$ SEM where applicable).}",
        "\\label{tab:framework_agreement}",
        "\\begin{tabular}{lccc}",
        "\\hline",
        "\\textbf{Metric} & \\textbf{NEURON} & \\textbf{Brian2} & \\textbf{Jaxley} \\\\",
        "\\hline",
    ]
    for label, mean_key, sem_key, fmt in metrics_def:
        row = f"{label} & "
        fw_strs = []
        for fw in FRAMEWORKS:
            res = results[fw]
            if sem_key:
                val_str = f"${res[mean_key]:.2f} \\pm {res[sem_key]:.2f}$" if 'Rate' in label else f"${res[mean_key]:.1f} \\pm {res[sem_key]:.1f}$"
            else:
                val_str = f"${res[mean_key]:.1f}\\%$"
            fw_strs.append(val_str)
        row += " & ".join(fw_strs) + " \\\\"
        tex_lines.append(row)
    tex_lines.extend([
        "\\hline",
        "\\end{tabular}",
        "\\end{table}",
    ])
    tex_content = "\n".join(tex_lines)
    
    tex_path = os.path.join(root, 'Analysis_Pipeline', 'figures', 'summary_table.tex')
    with open(tex_path, 'w') as f:
        f.write(tex_content + "\n")
    print(f"Saved LaTeX table to: {tex_path}")
    print("="*80 + "\n")

if __name__ == '__main__':
    main()
