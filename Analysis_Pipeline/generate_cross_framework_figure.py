#!/usr/bin/env python3
"""
generate_cross_framework_figure.py
----------------------------------
Generates a Nature-standard 3x2 panel figure demonstrating cross-framework
agreement between NEURON, Brian2, and Jaxley simulation outputs.

Panels:
  (a) Overlaid EEG Power Spectra (Welch PSD with shaded SEM)
  (b) C/I State Proportions (GaussianHMM stacked-bar chart)
  (c) Population Firing-Rate Distributions (seaborn violin + strip)
  (d) Pairwise SPIKE-Distance Distributions (PySpike violin + strip)
  (e) TOST Equivalence Heatmap (statsmodels ttost_ind)
  (f) Summary Statistics Table (matplotlib table)
"""

import os
import glob
import pickle
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from scipy.signal import butter, sosfiltfilt, welch, decimate
from hmmlearn.hmm import GaussianHMM
from sklearn.preprocessing import StandardScaler
import pyspike as spk
from statsmodels.stats.weightstats import ttost_ind

import matplotlib

# Set PLOS Computational Biology-style plotting parameters
plt.rcParams.update({
    'font.family': 'sans-serif',
    'font.sans-serif': ['Arial', 'Helvetica', 'DejaVu Sans'],
    'font.size': 8,
    'axes.labelsize': 8,
    'axes.titlesize': 9,
    'xtick.labelsize': 7,
    'ytick.labelsize': 7,
    'legend.fontsize': 7,
    'legend.title_fontsize': 7,
    'figure.titlesize': 11,
    'savefig.bbox': 'tight',
    'savefig.dpi': 600,
    'axes.linewidth': 0.5,
    'xtick.major.width': 0.5,
    'ytick.major.width': 0.5,
    'xtick.minor.width': 0.3,
    'ytick.minor.width': 0.3,
    'svg.fonttype': 'none',
})

# Define framework aesthetics
FRAMEWORKS = ['NEURON', 'Brian2', 'Jaxley']
COLORS = {
    'NEURON': '#2166AC',  # Steel blue
    'Brian2': '#B2182B',  # Crimson
    'Jaxley': '#1B7837',  # Forest green
    'Reference': '#808080' # Gray for self-variability reference
}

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
    # Return the file with the latest modification time
    return max(files, key=os.path.getmtime)

def find_seed_150_pkl(project_root):
    pattern = os.path.join(project_root, "NEURON-implementation", 'results', 'data', 'propofol', '*seed_150.pkl')
    files = glob.glob(pattern)
    if not files:
        pattern_fallback = os.path.join(project_root, "NEURON-implementation", 'results', 'data', 'propofol', 'no_stimulus', '*seed_150.pkl')
        files = glob.glob(pattern_fallback)
    if not files:
        raise FileNotFoundError(f"Could not find seed 150 NEURON file matching: {pattern}")
    return files[0]

def load_data(project_root):
    data = {}
    print("=" * 80)
    print("LOCATING LATEST SIMULATION DATA FILES")
    print("=" * 80)
    for fw in FRAMEWORKS:
        path = find_latest_pkl(project_root, fw)
        print(f"  {fw:<8}: Loading {os.path.basename(path)}")
        with open(path, 'rb') as f:
            data[fw] = pickle.load(f)
            
    # Load NEURON seed 150 run for self-variability reference
    try:
        ref_path = find_seed_150_pkl(project_root)
        print(f"  Ref-150 : Loading {os.path.basename(ref_path)}")
        with open(ref_path, 'rb') as f:
            data['NEURON_seed_150'] = pickle.load(f)
    except Exception as e:
        print(f"  [WARNING] Could not load seed 150 reference: {e}")
            
    # Verify parameters match
    print("\nVerifying simulation parameter consistency:")
    ref_params = data['NEURON']['network_params']
    param_keys_to_check = ['seed', 'gAMPA_TC_PY', 'gAMPA_PY_PY', 'Npy', 'Ninh', 'Ntc', 'Nre']
    mismatches = 0
    for key in param_keys_to_check:
        val_ref = ref_params[key]
        print(f"  {key:<12}: NEURON = {val_ref:<8}", end="")
        for fw in FRAMEWORKS[1:]:
            val_fw = data[fw]['network_params'][key]
            if val_fw != val_ref:
                print(f" | {fw} = {val_fw} (MISMATCH!)", end="")
                mismatches += 1
            else:
                print(f" | {fw} = {val_fw}", end="")
        print()
    if mismatches > 0:
        print("\n[WARNING] Simulation parameter mismatches detected! Figure comparison may be affected.")
    else:
        print("\n[SUCCESS] All core network and simulation parameters match perfectly!")
    print("=" * 80 + "\n")
    return data

# ==========================================
# 2. SIGNAL PROCESSING HELPERS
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

# ==========================================
# 3. ANALYSIS & PANEL COMPUTATIONS
# ==========================================

# -- Panel (a): Power Spectra
def compute_welch_psd(eeg_ds, fs=200, window_len_s=5.0):
    n_samples = len(eeg_ds)
    seg_len = int(window_len_s * fs)
    n_segs = n_samples // seg_len
    
    psds = []
    for i in range(n_segs):
        seg_data = eeg_ds[i * seg_len : (i + 1) * seg_len]
        freqs, psd = welch(seg_data, fs=fs, nperseg=seg_len)
        psds.append(psd)
        
    psds = np.array(psds)
    mean_psd = np.mean(psds, axis=0)
    sem_psd = np.std(psds, axis=0) / np.sqrt(n_segs)
    return freqs, mean_psd, sem_psd

# -- Panel (b): HMM C/I Occupancy Scorer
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
    time_points = np.array(time_points)
    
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
    i_pct = 100.0 - c_pct
    
    binary_states = np.zeros_like(state_seq)
    binary_states[c_mask] = 1
    
    return c_pct, i_pct, binary_states, time_points

# -- Panel (c): Population Firing Rates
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

# -- Panel (d): Pairwise SPIKE-Distance Distributions
def get_pairwise_spike_distances(data_a, data_b):
    spikes_a = data_a['spikes']
    spikes_b = data_b['spikes']
    t_a, id_a = np.array(spikes_a['tVec']), np.array(spikes_a['idVec'])
    t_b, id_b = np.array(spikes_b['tVec']), np.array(spikes_b['idVec'])
    Npy = data_a['network_params']['Npy']
    
    distances = []
    for gid in range(Npy):
        t1 = t_a[id_a == gid]
        t2 = t_b[id_b == gid]
        train1 = spk.SpikeTrain(t1, edges=[0.0, 30000.0])
        train2 = spk.SpikeTrain(t2, edges=[0.0, 30000.0])
        distances.append(spk.spike_distance(train1, train2))
    return np.array(distances)

def get_self_spike_distances(data_ref):
    spikes = data_ref['spikes']
    tVec, idVec = np.array(spikes['tVec']), np.array(spikes['idVec'])
    Npy = data_ref['network_params']['Npy']
    
    distances = []
    for gid in range(Npy):
        t_spikes = tVec[idVec == gid]
        t_first = t_spikes[t_spikes < 15000.0]
        t_second = t_spikes[t_spikes >= 15000.0] - 15000.0
        train_first = spk.SpikeTrain(t_first, edges=[0.0, 15000.0])
        train_second = spk.SpikeTrain(t_second, edges=[0.0, 15000.0])
        distances.append(spk.spike_distance(train_first, train_second))
    return np.array(distances)

# -- Panel (e): TOST Equivalence Heatmap Helper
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

def get_windowed_c_occupancy(binary_states, time_points, window_len_ms=1000.0):
    bins = np.arange(0, 30000.0 + window_len_ms, window_len_ms)
    occupancies = []
    for i in range(len(bins) - 1):
        t_start, t_stop = bins[i], bins[i+1]
        mask = (time_points >= t_start) & (time_points < t_stop)
        occupancies.append(np.mean(binary_states[mask]) if np.any(mask) else 0.0)
    return np.array(occupancies)

def run_tost_stats(x1, x2, delta=None, delta_frac=0.5):
    sd1 = np.std(x1, ddof=1)
    sd2 = np.std(x2, ddof=1)
    pooled_sd = np.sqrt((sd1**2 + sd2**2) / 2)
    if pooled_sd == 0:
        pooled_sd = 1e-6
    if delta is None:
        delta = delta_frac * pooled_sd
    p_val, _, _ = ttost_ind(x1, x2, -delta, delta, usevar='pooled')
    
    mean_diff = np.mean(x1) - np.mean(x2)
    cohen_d = mean_diff / pooled_sd
    return p_val, cohen_d

def compute_coherence(voltages, gids):
    traces = []
    for gid in gids:
        if gid in voltages:
            traces.append(voltages[gid])
        elif str(gid) in voltages:
            traces.append(voltages[str(gid)])
    if not traces:
        return 0.0
    v_matrix = np.array(traces)
    v_pop = np.mean(v_matrix, axis=0)
    var_pop = np.var(v_pop)
    mean_var_ind = np.mean(np.var(v_matrix, axis=1))
    return np.sqrt(var_pop / mean_var_ind) if mean_var_ind > 0 else 0.0

# ==========================================
# 4. MAIN FIGURE GENERATION WORKFLOW
# ==========================================
def main():
    root = get_project_root()
    data = load_data(root)
    
    # ----------------------------------------------------
    # Pre-calculate data structures
    # ----------------------------------------------------
    eeg_processed = {}
    psd_results = {}
    hmm_results = {}
    firing_rates = {}
    
    for fw in FRAMEWORKS:
        # Process EEG signal
        time = data[fw]['eeg']['time']
        signal = data[fw]['eeg']['signal']
        t_ds, sig_ds = process_eeg(time, signal)
        eeg_processed[fw] = (t_ds, sig_ds)
        
        # Welch PSD (Panel a)
        psd_results[fw] = compute_welch_psd(sig_ds)
        
        # HMM classification (Panel b)
        hmm_results[fw] = compute_hmm_states(data[fw])
        
        # Firing rates (Panel c)
        firing_rates[fw] = get_population_rates(data[fw])
        
    # SPIKE-distances (Panel d)
    print("Computing SPIKE-distances (this may take a few seconds)...")
    spike_dists = {
        'NEURON vs Brian2': get_pairwise_spike_distances(data['NEURON'], data['Brian2']),
        'NEURON vs Jaxley': get_pairwise_spike_distances(data['NEURON'], data['Jaxley']),
        'Brian2 vs Jaxley': get_pairwise_spike_distances(data['Brian2'], data['Jaxley']),
        'Intra-NEURON Ref': get_pairwise_spike_distances(data['NEURON'], data['NEURON_seed_150'])
    }
    
    # Windowed EEG powers for TOST (Panel e)
    win_powers = {}
    for fw in FRAMEWORKS:
        _, sig_ds = eeg_processed[fw]
        win_powers[fw] = get_windowed_powers(sig_ds)
        
    # ----------------------------------------------------
    # Set up matplotlib figure layout (3 cols x 2 rows)
    # ----------------------------------------------------
    # PLOS double-column width: 173.5 mm (6.83 inches), height: 140 mm (5.5 inches)
    fig = plt.figure(figsize=(6.83, 5.5))
    gs = fig.add_gridspec(2, 3, wspace=0.65, hspace=0.48,
                          left=0.11, right=0.96, top=0.9, bottom=0.08)
    
    # ====================================================
    # Panel (a): Overlaid EEG Power Spectra
    # ====================================================
    ax_a = fig.add_subplot(gs[0, 0])
    for fw in FRAMEWORKS:
        freqs, mean_psd, sem_psd = psd_results[fw]
        ax_a.plot(freqs, mean_psd, label=fw, color=COLORS[fw], lw=1)
        ax_a.fill_between(freqs, mean_psd - sem_psd, mean_psd + sem_psd, color=COLORS[fw], alpha=0.15)
        
    # Add band indicators
    ax_a.axvspan(0.5, 4.0, color='gray', alpha=0.08)
    ax_a.axvspan(8.0, 12.0, color='gray', alpha=0.12)
    ax_a.text(1.5, 3e-1, r'$\delta$', fontsize=8, ha='center', va='center', color='gray')
    ax_a.text(10.0, 3e-1, r'$\alpha$', fontsize=8, ha='center', va='center', color='gray')
    
    ax_a.set_xscale('log')
    ax_a.set_yscale('log')
    ax_a.set_xlim(0.5, 50.0)
    ax_a.set_ylim(1e-1, 1e6)
    ax_a.set_xlabel('Frequency (Hz)')
    ax_a.set_ylabel(r'Power Spectral Density ($\mu\mathrm{V}^2/\mathrm{Hz}$)')
    ax_a.legend(loc='upper right', frameon=True, facecolor='white', edgecolor='none', borderpad=0.1)
    ax_a.set_title('EEG Power Spectra', y=1.05)
    ax_a.text(-0.1, 1.15, 'A', transform=ax_a.transAxes, fontsize=10, fontweight='bold', va='top', ha='right')
    
    # ====================================================
    # Panel (b): HMM C/I State Proportions
    # ====================================================
    ax_b = fig.add_subplot(gs[0, 1])
    c_pcts = [hmm_results[fw][0] for fw in FRAMEWORKS]
    i_pcts = [hmm_results[fw][1] for fw in FRAMEWORKS]
    
    x = np.arange(len(FRAMEWORKS))
    width = 0.4
    
    # Clean stacked bar plot
    rects_c = ax_b.bar(x, c_pcts, width, label='C-state (desync)', color='#80CD91')  # Pastel green
    rects_i = ax_b.bar(x, i_pcts, width, bottom=c_pcts, label='I-state (sync)', color='#F88B6E')  # Pastel orange
    
    # Annotate percentages
    for i, rect in enumerate(rects_c):
        h = rect.get_height()
        ax_b.text(rect.get_x() + rect.get_width()/2., h/2., f"{h:.0f}%", ha='center', va='center', fontsize=6, fontweight='bold', color='white')
    for i, rect in enumerate(rects_i):
        h = rect.get_height()
        bot = c_pcts[i]
        ax_b.text(rect.get_x() + rect.get_width()/2., bot + h/2., f"{h:.0f}%", ha='center', va='center', fontsize=6, fontweight='bold', color='white')
        
    ax_b.set_xticks(x)
    ax_b.set_xticklabels(FRAMEWORKS)
    ax_b.set_ylabel('Occupancy Proportion (%)')
    ax_b.set_ylim(0, 100)
    ax_b.legend(loc='upper center', frameon=True, facecolor='white', edgecolor='none', ncol=2, fontsize=6)
    ax_b.set_title('Decoded HMM States', y=1.05)
    ax_b.text(-0.1, 1.15, 'B', transform=ax_b.transAxes, fontsize=10, fontweight='bold', va='top', ha='right')
    
    # ====================================================
    # Panel (c): Population Firing-Rate Distributions (All Cells)
    # ====================================================
    ax_c = fig.add_subplot(gs[0, 2])
    
    # Format data for plotting
    df_rates = []
    pop_names = ['PY', 'IN', 'TC', 'RE']
    for fw in FRAMEWORKS:
        for p_idx, pop in enumerate(pop_names):
            rates = firing_rates[fw][p_idx]
            for val in rates:
                df_rates.append({'Framework': fw, 'Population': pop, 'Rate': val})
    import pandas as pd
    df_rates = pd.DataFrame(df_rates)
    
    # Grouped violin plot with individual points
    sns.violinplot(x='Population', y='Rate', hue='Framework', data=df_rates, ax=ax_c, palette=COLORS, inner=None, linewidth=0.5, saturation=0.8)
    sns.stripplot(x='Population', y='Rate', hue='Framework', data=df_rates, ax=ax_c, palette=COLORS, size=1.0, alpha=0.2, jitter=0.15, edgecolor='none', legend=False, dodge=True)
    
    ax_c.legend(loc='upper left', frameon=True, facecolor='white', edgecolor='none', fontsize=6)
    
    # Set population sizes dynamically
    params = data['NEURON']['network_params']
    npy = params['Npy']
    ninh = params['Ninh']
    ntc = params['Ntc']
    nre = params['Nre']
    ax_c.set_xticks(range(len(pop_names)))
    ax_c.set_xticklabels([f'PY\n(N={npy})', f'IN\n(N={ninh})', f'TC\n(N={ntc})', f'RE\n(N={nre})'], fontsize=6)
    
    ax_c.set_ylabel('Firing Rate (Hz)')
    ax_c.set_xlabel('')
    ax_c.set_ylim(0, None)
    ax_c.set_title('Population Firing\nRates', y=1.02)
    ax_c.text(-0.1, 1.15, 'C', transform=ax_c.transAxes, fontsize=10, fontweight='bold', va='top', ha='right')
    
    # ====================================================
    # Panel (d): Pairwise SPIKE-Distance Distributions
    # ====================================================
    ax_d = fig.add_subplot(gs[1, 0])
    
    df_sd = []
    for key, vals in spike_dists.items():
        for val in vals:
            df_sd.append({'Comparison': key, 'Distance': val})
    df_sd = pd.DataFrame(df_sd)
    
    sd_colors = {
        'NEURON vs Brian2': COLORS['Brian2'],
        'NEURON vs Jaxley': COLORS['Jaxley'],
        'Brian2 vs Jaxley': COLORS['NEURON'],
        'Intra-NEURON Ref': COLORS['Reference']
    }
    
    sns.violinplot(x='Comparison', y='Distance', hue='Comparison', data=df_sd, ax=ax_d, palette=sd_colors, inner=None, linewidth=0.5, saturation=0.8, legend=False)
    sns.stripplot(x='Comparison', y='Distance', hue='Comparison', data=df_sd, ax=ax_d, palette=sd_colors, size=1.5, alpha=0.3, jitter=0.15, edgecolor='none', legend=False)
    
    ax_d.set_xticks(range(len(sd_colors)))
    ax_d.set_xticklabels(['N–B', 'N–J', 'B–J', 'Self\n(NEURON)'], rotation=0, fontsize=6)
    ax_d.set_xlabel('')
    ax_d.set_ylabel('SPIKE-Distance (PY)')
    ax_d.set_ylim(0, 0.45)
    
    # Add reference floor line (median self-ref distance)
    ref_median = np.median(spike_dists['Intra-NEURON Ref'])
    ax_d.axhline(ref_median, color='gray', linestyle='--', lw=0.6, alpha=0.8)
    ax_d.text(3.1, ref_median + 0.01, 'Baseline', fontsize=6, color='gray', ha='right')
    
    ax_d.set_title('SPIKE-Distance\nDistributions', y=1.02)
    ax_d.text(-0.1, 1.15, 'D', transform=ax_d.transAxes, fontsize=10, fontweight='bold', va='top', ha='right')
    
    # ====================================================
    # Panel (e): TOST Equivalence Heatmap
    # ====================================================
    # Split the gridspec slot for gs[1, 1] into heatmap and colorbar to prevent axes shrinking
    gs_e = gs[1, 1].subgridspec(1, 2, width_ratios=[15, 1], wspace=0.08)
    ax_e = fig.add_subplot(gs_e[0, 0])
    cbar_ax = fig.add_subplot(gs_e[0, 1])
    
    # Construct TOST samples
    tost_pairs = [('NEURON', 'Brian2'), ('NEURON', 'Jaxley'), ('Brian2', 'Jaxley')]
    metrics = [
        'PY Firing Rate',
        'C-state Occupancy',
        'Delta Power (EEG)',
        'Alpha Power (EEG)',
        'SPIKE-Distance'
    ]
    display_metrics = [
        'PY Firing\nRate',
        'C-state\nOccupancy',
        'Delta Power\n(EEG)',
        'Alpha Power\n(EEG)',
        'SPIKE-\nDistance'
    ]
    
    p_matrix = np.zeros((len(metrics), len(tost_pairs)))
    d_matrix = np.zeros((len(metrics), len(tost_pairs)))
    
    for row_idx, metric in enumerate(metrics):
        for col_idx, (fw1, fw2) in enumerate(tost_pairs):
            if metric == 'PY Firing Rate':
                # Per-cell rates (n=100)
                x1 = firing_rates[fw1][0]
                x2 = firing_rates[fw2][0]
                delta = 1.0  # 1.0 Hz biological margin
            elif metric == 'C-state Occupancy':
                # Direct HMM binary states (n=143)
                x1 = hmm_results[fw1][2]
                x2 = hmm_results[fw2][2]
                delta = 0.20  # 20% state occupancy margin
            elif metric == 'Delta Power (EEG)':
                # Windowed delta power converted to dB (n=30)
                x1 = 10 * np.log10(win_powers[fw1][0])
                x2 = 10 * np.log10(win_powers[fw2][0])
                delta = 5.0  # 5.0 dB margin
            elif metric == 'Alpha Power (EEG)':
                # Windowed alpha power converted to dB (n=30)
                x1 = 10 * np.log10(win_powers[fw1][1])
                x2 = 10 * np.log10(win_powers[fw2][1])
                delta = 5.0  # 5.0 dB margin
            elif metric == 'SPIKE-Distance':
                # SPIKE distance to baseline self-ref (n=100)
                comp_key = f"{fw1} vs {fw2}" if f"{fw1} vs {fw2}" in spike_dists else f"{fw2} vs {fw1}"
                x1 = spike_dists['Intra-NEURON Ref']
                x2 = spike_dists[comp_key]
                delta = 0.05  # 0.05 distance margin
                
            p_val, cohen_d = run_tost_stats(x1, x2, delta=delta)
            p_matrix[row_idx, col_idx] = p_val
            d_matrix[row_idx, col_idx] = cohen_d
            
    # Visualize using clean seaborn heatmap with separate colorbar axis
    sns.heatmap(p_matrix, annot=True, fmt=".3f", cmap='RdYlGn_r', vmin=0, vmax=0.15, 
                cbar_kws={'label': 'TOST p-value'}, ax=ax_e, cbar_ax=cbar_ax,
                linewidths=0.5, linecolor='gray', cbar=True, annot_kws={'fontsize': 5})
    
    ax_e.set_yticklabels(display_metrics, rotation=0, fontsize=7)
    ax_e.set_xticklabels(['N vs B', 'N vs J', 'B vs J'], rotation=0, fontsize=7)
    ax_e.set_title('Equivalence Heatmap\n(TOST)', y=1.02)
    ax_e.text(-0.1, 1.15, 'E', transform=ax_e.transAxes, fontsize=10, fontweight='bold', va='top', ha='right')
    
    # ====================================================
    # Panel (f): Population Coherence (Golomb-Rinzel)
    # ====================================================
    ax_f = fig.add_subplot(gs[1, 2])
    
    cell_labels = ['PY', 'IN', 'TC', 'RE']
    x = np.arange(len(cell_labels))
    width = 0.22
    
    # Compute coherence values for each cell type and framework
    coherence_vals = {fw: [] for fw in FRAMEWORKS}
    for fw in FRAMEWORKS:
        voltages = data[fw]['voltages']
        coherence_vals[fw].append(compute_coherence(voltages, range(0, 100)))
        coherence_vals[fw].append(compute_coherence(voltages, range(100, 120)))
        coherence_vals[fw].append(compute_coherence(voltages, range(120, 140)))
        coherence_vals[fw].append(compute_coherence(voltages, range(140, 160)))
        
    rects1 = ax_f.bar(x - width, coherence_vals['NEURON'], width, label='NEURON', color=COLORS['NEURON'], edgecolor='black', linewidth=0.3)
    rects2 = ax_f.bar(x, coherence_vals['Brian2'], width, label='Brian2', color=COLORS['Brian2'], edgecolor='black', linewidth=0.3)
    rects3 = ax_f.bar(x + width, coherence_vals['Jaxley'], width, label='Jaxley', color=COLORS['Jaxley'], edgecolor='black', linewidth=0.3)
    
    ax_f.set_ylabel('Population Coherence ($\\chi$)', fontsize=7)
    ax_f.set_title('Population Coherence', y=1.05)
    ax_f.set_xticks(x)
    ax_f.set_xticklabels(cell_labels, fontsize=7)
    ax_f.set_ylim(0.0, 1.05)
    ax_f.legend(loc='lower left', frameon=True, fontsize=6)
    ax_f.grid(True, linestyle='--', alpha=0.5, axis='y', linewidth=0.3)
    ax_f.text(-0.1, 1.15, 'F', transform=ax_f.transAxes, fontsize=10, fontweight='bold', va='top', ha='right')
    
    # ----------------------------------------------------
    # Align Y-labels of subplots in each column to resolve any offsets
    # ----------------------------------------------------
    fig.align_ylabels([ax_a, ax_d])
    fig.align_ylabels([ax_b, ax_e])
    fig.align_ylabels([ax_c, ax_f])
    
    # ----------------------------------------------------
    # Save Figure in PNG & PDF format
    # ----------------------------------------------------
    os.makedirs(os.path.join(root, 'Analysis_Pipeline', 'figures'), exist_ok=True)
    png_path = os.path.join(root, 'Analysis_Pipeline', 'figures', 'figure_cross_framework_agreement.png')
    pdf_path = os.path.join(root, 'Analysis_Pipeline', 'figures', 'figure_cross_framework_agreement.pdf')
    
    plt.savefig(png_path, dpi=600, bbox_inches='tight', facecolor='white')
    plt.savefig(pdf_path, bbox_inches='tight')
    print(f"\n[SUCCESS] Saved publication-standard figure to:")
    print(f"  PNG (600 DPI): {png_path}")
    print(f"  PDF (vector):  {pdf_path}")
    print("=" * 80)
    plt.close()

if __name__ == '__main__':
    main()
