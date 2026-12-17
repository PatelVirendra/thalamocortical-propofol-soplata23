#!/usr/bin/env python3
"""
state_scorer_comparison.py
--------------------------
Generates a PLOS Computational Biology standard single-column figure 
comparing network activity (rastergram), HMM state scoring, and TC gap state scoring.
"""

import os
import pickle
import numpy as np
import matplotlib.pyplot as plt
from scipy.signal import welch
from hmmlearn.hmm import GaussianHMM
from sklearn.preprocessing import StandardScaler

# Set PLOS Computational Biology-style plotting parameters
plt.rcParams.update({
    'font.family': 'sans-serif',
    'font.sans-serif': ['Arial', 'Helvetica', 'DejaVu Sans'],
    'font.size': 8,
    'axes.labelsize': 8,
    'axes.titlesize': 9,
    'xtick.labelsize': 7,
    'ytick.labelsize': 7,
    'legend.fontsize': 5.2,
    'legend.title_fontsize': 5.5,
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

def get_project_root():
    script_dir = os.path.dirname(os.path.abspath(__file__))
    if os.path.basename(script_dir) == 'Analysis_Pipeline':
        return os.path.dirname(script_dir)
    return script_dir

def apply_dwell_time(state_seq, step_size, dwell_time):
    min_steps = int(np.ceil(dwell_time / step_size))
    if min_steps <= 1:
        return state_seq.copy()
        
    filtered = state_seq.copy()
    n = len(filtered)
    
    i = 1
    while i < n:
        if filtered[i] != filtered[i-1]:
            proposed_state = filtered[i]
            end_idx = min(i + min_steps, n)
            actual_steps = end_idx - i
            
            if np.all(filtered[i:end_idx] == proposed_state) and actual_steps >= min_steps:
                i += actual_steps
            else:
                filtered[i] = filtered[i-1]
                i += 1
        else:
            i += 1
    return filtered

def get_state_segments(time_points, mask):
    segments = []
    in_seg = False
    start_idx = 0
    for i, val in enumerate(mask):
        if val and not in_seg:
            start_idx = i
            in_seg = True
        elif not val and in_seg:
            segments.append((start_idx, i - 1))
            in_seg = False
    if in_seg:
        segments.append((start_idx, len(mask) - 1))
    return segments

def main():
    project_root = get_project_root()
    data_path = os.path.join(
        project_root, 
        "Jaxley-implementation", 
        "results", 
        "data", 
        "propofol_mostly_i", 
        "sim_data_propofol_mostly_i_20260714_180930_5cb624.pkl"
    )

    print(f"Loading data from: {data_path}")
    with open(data_path, 'rb') as f:
        data = pickle.load(f)

    spikes = data['spikes']
    params = data['network_params']
    tVec = np.array(spikes['tVec'])
    idVec = np.array(spikes['idVec'])

    Npy = params['Npy']
    Ninh = params['Ninh']
    Ntc = params['Ntc']
    Nre = params['Nre']
    N = Npy + Ninh + Ntc + Nre

    duration = params.get('duration', 30000.0)
    duration_s = duration / 1000.0

    print("Pre-calculating state scorers...")

    # --- 1. HMM scoring using Py population rates ---
    py_t = tVec[idVec < Npy]
    bin_size = 20.0
    window_size = 1500.0
    step_size = 200.0
    
    bins = np.arange(0, duration + bin_size, bin_size)
    counts, _ = np.histogram(py_t, bins=bins)
    
    window_bins = int(window_size / bin_size)
    step_bins = int(step_size / bin_size)
    fs = 1000.0 / bin_size
    
    ratios, time_points_ms = [], []
    for start in range(0, len(counts) - window_bins, step_bins):
        epoch = counts[start : start + window_bins]
        freqs, psd = welch(epoch, fs=fs, nperseg=len(epoch))
        
        low_mask = (freqs >= 0.5) & (freqs <= 4.0)
        high_mask = (freqs >= 8.0) & (freqs <= 20.0)
        
        low_power = np.trapezoid(psd[low_mask], freqs[low_mask])
        high_power = np.trapezoid(psd[high_mask], freqs[high_mask])
        
        ratio = low_power / high_power if high_power > 0 else 100.0
        ratios.append(ratio)
        time_points_ms.append(start * bin_size + window_size / 2.0)
        
    ratios = np.array(ratios)
    time_points_s = np.array(time_points_ms) / 1000.0
    X = ratios.reshape(-1, 1)

    # Load cache if available, else fit directly
    cache_path = os.path.join(project_root, "Jaxley-implementation", "hmm_model_cache.pkl")
    if os.path.exists(cache_path):
        print("Loading cached HMM model...")
        with open(cache_path, 'rb') as f:
            cache = pickle.load(f)
        model = cache['model']
        scaler = cache['scaler']
        c_state_label = cache['c_state_label']
        X_scaled = scaler.transform(X)
        state_seq_hmm = model.predict(X_scaled)
    else:
        print("No cached model found, fitting directly on mostly_i...")
        scaler = StandardScaler()
        X_scaled = scaler.fit_transform(X)
        model = GaussianHMM(n_components=2, covariance_type="full", n_iter=10, random_state=42, tol=1e-4)
        model.fit(X_scaled)
        state_seq_hmm = model.predict(X_scaled)
        means = scaler.inverse_transform(model.means_).flatten()
        c_state_label = int(np.argmin(means))

    c_mask_hmm = state_seq_hmm == c_state_label
    hmm_c_pct = c_mask_hmm.mean() * 100.0
    means_raw = scaler.inverse_transform(model.means_).flatten()

    # --- 2. TC Gap scoring ---
    tc_start = Npy + Ninh
    tc_end = Npy + Ninh + Ntc
    tc_spikes = np.sort(tVec[(idVec >= tc_start) & (idVec < tc_end)])

    window_starts = np.arange(0.0, duration - window_size + step_size, step_size)
    tc_state_seq = []
    max_gaps = []
    tc_time_points_s = []

    for w_start in window_starts:
        w_end = w_start + window_size
        tc_time_points_s.append((w_start + window_size / 2.0) / 1000.0)
        w_spikes = tc_spikes[(tc_spikes >= w_start) & (tc_spikes <= w_end)]
        if len(w_spikes) == 0:
            max_gap = window_size
        else:
            gaps = [w_spikes[0] - w_start]
            if len(w_spikes) > 1:
                gaps.extend(np.diff(w_spikes))
            gaps.append(w_end - w_spikes[-1])
            max_gap = np.max(gaps)
        max_gaps.append(max_gap)
        tc_state_seq.append(max_gap <= 200.0)

    tc_state_seq = np.array(tc_state_seq)
    max_gaps = np.array(max_gaps)
    tc_time_points_s = np.array(tc_time_points_s)

    # Apply 600ms dwell-time filter
    tc_state_seq_filt = apply_dwell_time(tc_state_seq, step_size, 600.0)
    tc_c_pct_raw = tc_state_seq.mean() * 100.0
    tc_c_pct = tc_state_seq_filt.mean() * 100.0

    # --- 3. Figure Layout ---
    # PLOS single column: width 12.0 cm (~4.72 in).
    fig = plt.figure(figsize=(4.72, 6.8))
    
    # 3 main rows in GridSpec: Panel A (rastergram), Panel B (HMM), Panel C (TC gap)
    # Height ratios: 4.0 for Panel A (so each of the 4 rasters has height 1.0), 1.5 for Panel B and C.
    # This makes B and C exactly 1.5x the height of a single raster row.
    # Spacing hspace=0.14 provides halved separation for panel titles and labels.
    gs_main = fig.add_gridspec(3, 1, height_ratios=[4.0, 1.5, 1.5], hspace=0.14,
                               left=0.16, right=0.96, top=0.95, bottom=0.08)
    
    # Nested GridSpec for Panel A (Rasters) with tight spacing (hspace=0.08)
    gs_raster = gs_main[0, 0].subgridspec(4, 1, hspace=0.08)
    
    axes_raster = []
    for i in range(4):
        if i == 0:
            axes_raster.append(fig.add_subplot(gs_raster[i, 0]))
        else:
            axes_raster.append(fig.add_subplot(gs_raster[i, 0], sharex=axes_raster[0]))
            
    ax_hmm = fig.add_subplot(gs_main[1, 0], sharex=axes_raster[0])
    ax_tc = fig.add_subplot(gs_main[2, 0], sharex=axes_raster[0])

    # --- Panel A: Rastergrams ---
    py_mask = idVec < Npy
    in_mask = (idVec >= Npy) & (idVec < Npy + Ninh)
    tc_mask = (idVec >= Npy + Ninh) & (idVec < Npy + Ninh + Ntc)
    re_mask = idVec >= Npy + Ninh + Ntc

    cell_types = [
        ('PY', py_mask, 0, Npy),
        ('IN', in_mask, Npy, Npy + Ninh),
        ('TC', tc_mask, Npy + Ninh, Npy + Ninh + Ntc),
        ('RE', re_mask, Npy + Ninh + Ntc, N)
    ]

    for ax, (label, mask, id_min, id_max) in zip(axes_raster, cell_types):
        t_s = tVec[mask] / 1000.0
        ids = idVec[mask]
        
        spike_dict = {}
        for ts, cid in zip(t_s, ids):
            spike_dict.setdefault(cid, []).append(ts)
            
        if spike_dict:
            cell_ids = sorted(spike_dict.keys())
            ax.eventplot([spike_dict[cid] for cid in cell_ids],
                         lineoffsets=cell_ids, colors='black',
                         linelengths=0.9, linewidths=0.12)
        else:
            ax.text(0.5, 0.5, 'No spikes', ha='center', va='center',
                    transform=ax.transAxes, color='gray')
            
        ax.set_ylim(id_min - 0.5, id_max - 0.5)
        ax.invert_yaxis()
        ax.set_ylabel(label, fontsize=7)
        ax.tick_params(axis='x', which='both', labelsize=6, width=0.5, length=3)
        ax.set_yticks([])  # Remove cell GID ticks
        ax.grid(False)     # Remove mesh grid lines

    # Label for Panel A (placed on the top raster subplot)
    axes_raster[0].set_title("High Dose Propofol Rastergram", fontsize=8, fontweight='bold', pad=8)
    axes_raster[0].text(-0.14, 1.25, 'A', transform=axes_raster[0].transAxes, fontsize=8, fontweight='bold', va='top', ha='right')

    # --- Panel B: HMM state scoring ---
    ax_hmm.plot(time_points_s, ratios, color='black', lw=0.8, label='Delta/Beta ratio')
    
    # Shade C-state (green) - I-state is left unshaded (white background)
    ax_hmm.fill_between(time_points_s, ratios.min(), ratios.max(),
                        where=c_mask_hmm, alpha=0.25, color='green', label=f'C-state (decoded, {hmm_c_pct:.1f}%)')
    
    # Means dashed lines
    ax_hmm.axhline(means_raw[c_state_label], color='green', linestyle='--', lw=0.7,
                   label=f'C-state μ={means_raw[c_state_label]:.1f}')
    ax_hmm.axhline(means_raw[1 - c_state_label], color='red', linestyle='--', lw=0.7,
                   label=f'I-state μ={means_raw[1 - c_state_label]:.1f}')
    
    ax_hmm.set_ylabel("Spectral ratio\n(delta/beta)", fontsize=7)
    ax_hmm.set_title("HMM state scoring", fontsize=8, fontweight='bold', pad=6)
    ax_hmm.legend(loc='upper right', frameon=True, facecolor='white', edgecolor='none', framealpha=0.6, borderpad=0.2, fontsize=5.2)
    ax_hmm.tick_params(axis='both', which='both', labelsize=6, width=0.5, length=3)
    ax_hmm.grid(True, linestyle=':', alpha=0.3)
    ax_hmm.text(-0.14, 1.12, 'B', transform=ax_hmm.transAxes, fontsize=8, fontweight='bold', va='top', ha='right')

    # --- Panel C: TC-cell spike-gap-based state scoring ---
    ax_tc.plot(tc_time_points_s, max_gaps, color='purple', lw=0.8, label='Max Spike Gap')
    ax_tc.axhline(200.0, color='red', linestyle='--', lw=0.7, label='Threshold (200 ms)')
    
    # Raw state sequence (forestgreen dashed, semi-transparent)
    ax_tc.step(tc_time_points_s,
               tc_state_seq.astype(int) * max_gaps.max() * 0.95,
               color='forestgreen', linestyle='--', alpha=0.5, lw=0.7, where='mid',
               label=f'C-state (raw, {tc_c_pct_raw:.1f}%)')
    
    # Shade C-state (green) - I-state is left unshaded (white background)
    ax_tc.fill_between(tc_time_points_s, max_gaps.min(), max_gaps.max(),
                        where=tc_state_seq_filt, alpha=0.25, color='green', 
                        label=f'C-state (filtered, {tc_c_pct:.1f}%)')
    
    ax_tc.set_ylabel("Max gap in\nwindow (ms)", fontsize=7)
    ax_tc.set_xlabel("Time (s)", fontsize=8)
    ax_tc.set_title("TC-cell spike-gap-based state scoring", fontsize=8, fontweight='bold', pad=6)
    ax_tc.legend(loc='upper right', frameon=True, facecolor='white', edgecolor='none', framealpha=0.6, borderpad=0.2, fontsize=5.2)
    ax_tc.tick_params(axis='both', which='both', labelsize=6, width=0.5, length=3)
    ax_tc.grid(True, linestyle=':', alpha=0.3)
    ax_tc.text(-0.14, 1.12, 'C', transform=ax_tc.transAxes, fontsize=8, fontweight='bold', va='top', ha='right')

    # Shared axis settings
    ax_tc.set_xlim(0, duration_s)
    for ax in axes_raster + [ax_hmm]:
        plt.setp(ax.get_xticklabels(), visible=False)

    # Align y-labels vertically
    fig.align_ylabels(axes_raster + [ax_hmm, ax_tc])

    # Save logic
    figures_dir = os.path.join(project_root, "Analysis_Pipeline", "figures")
    os.makedirs(figures_dir, exist_ok=True)
    
    png_path = os.path.join(figures_dir, "state_scorer_comparison.png")
    pdf_path = os.path.join(figures_dir, "state_scorer_comparison.pdf")
    
    plt.savefig(png_path, dpi=600, facecolor='white')
    plt.savefig(pdf_path)
    plt.close()
    
    print("\n[SUCCESS] Generated scorer comparison figure:")
    print(f"  -> PNG: {png_path}")
    print(f"  -> PDF: {pdf_path}")

if __name__ == '__main__':
    main()
