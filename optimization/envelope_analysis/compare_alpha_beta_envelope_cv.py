#!/usr/bin/env python
"""
Diagnostic Script: Envelope Coefficient of Variation (CV) Comparison
Bandpass Comparison: 8-20 Hz (Alpha/Low-Beta) vs 8-12 Hz (Narrow Alpha)
Data Source: NEURON propofol 30s run (sim_data_propofol_20260714_073830.pkl)
Window: Fixed C-state window (20.0s to 23.0s)
"""

import os
import sys
import pickle
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.signal import butter, sosfiltfilt, hilbert, welch

# Ensure optimization directory is in sys.path
sys.path.append(os.path.dirname(os.path.abspath(__file__)))


def butter_bandpass_coeffs(lowcut, highcut, fs, order=2):
    nyq = 0.5 * fs
    low = lowcut / nyq
    high = highcut / nyq
    sos = butter(order, [low, high], btype='band', output='sos')
    return sos


def compute_hilbert_envelope(signal):
    analytic_signal = hilbert(signal)
    envelope = np.abs(analytic_signal)
    return envelope


def compute_cv(envelope, eps=1e-12):
    mean_val = np.mean(envelope)
    std_val = np.std(envelope)
    return std_val / (mean_val + eps)


def run_envelope_cv_diagnostic():
    print("=" * 80)
    print("DIAGNOSTIC: ENVELOPE CV COMPARISON (8-20 Hz vs. 8-12 Hz)")
    print("Source: NEURON dataset sim_data_propofol_20260714_073830.pkl")
    print("=" * 80)

    # 1. Load Dataset
    pkl_filename = "sim_data_propofol_20260714_073830.pkl"
    pkl_path = os.path.abspath(os.path.join(
        os.path.dirname(__file__), "..", "..", "NEURON-implementation",
        "results", "data", "propofol", "no_stimulus", pkl_filename
    ))

    if not os.path.exists(pkl_path):
        print(f"[Error] Dataset not found at: {pkl_path}")
        sys.exit(1)

    with open(pkl_path, 'rb') as f:
        data = pickle.load(f)

    time_ms = np.array(data['eeg']['time'])
    eeg_raw = np.array(data['eeg']['signal'])
    dt_ms = time_ms[1] - time_ms[0]
    fs_native = 1000.0 / dt_ms

    print(f"\nDataset loaded:")
    print(f"  File: {pkl_filename}")
    print(f"  Duration: {time_ms[-1]/1000.0:.1f} s ({len(time_ms)} samples)")
    print(f"  Native fs: {fs_native:.0f} Hz (dt = {dt_ms:.2f} ms)")

    # 2. Extract 20-23s C-state window
    t_start, t_end = 20000.0, 23000.0
    mask_win = (time_ms >= t_start) & (time_ms <= t_end)
    t_win = time_ms[mask_win]
    eeg_win = eeg_raw[mask_win]
    eeg_win_dm = eeg_win - np.mean(eeg_win)
    win_duration_s = (t_win[-1] - t_win[0]) / 1000.0

    print(f"\nExtracted C-state Window:")
    print(f"  Time range: {t_win[0]/1000.0:.2f}s to {t_win[-1]/1000.0:.2f}s ({win_duration_s:.2f}s duration)")
    print(f"  Window samples: {len(eeg_win_dm)}")

    # 3. Setup Bandpass Filters (order=2 Butterworth)
    sos_8_20 = butter_bandpass_coeffs(8.0, 20.0, fs_native, order=2)
    sos_8_12 = butter_bandpass_coeffs(8.0, 12.0, fs_native, order=2)

    sig_8_20 = sosfiltfilt(sos_8_20, eeg_win_dm)
    sig_8_12 = sosfiltfilt(sos_8_12, eeg_win_dm)

    env_8_20_full = compute_hilbert_envelope(sig_8_20)
    env_8_12_full = compute_hilbert_envelope(sig_8_12)

    # 4. Trimming Buffer Evaluation
    buffers_ms = [200, 300, 400, 500]
    results_table = []

    print("\n" + "=" * 80)
    print("ENVELOPE CV COMPARISON TABLE (NATIVE fs = 10,000 Hz)")
    print("=" * 80)
    print(f"{'Buffer':<10} {'Trimming':<16} {'Core Win (s)':<14} {'8-20 Hz CV':<14} {'8-12 Hz CV':<14} {'Pct Diff (%)':<12}")
    print("-" * 80)

    for buf_ms in buffers_ms:
        n_buf = int(buf_ms / dt_ms)
        env_8_20 = env_8_20_full[n_buf:-n_buf]
        env_8_12 = env_8_12_full[n_buf:-n_buf]

        cv_8_20 = compute_cv(env_8_20)
        cv_8_12 = compute_cv(env_8_12)
        pct_diff = ((cv_8_12 - cv_8_20) / cv_8_20) * 100.0

        t_core_start = (t_win[0] + buf_ms) / 1000.0
        t_core_end = (t_win[-1] - buf_ms) / 1000.0
        core_str = f"{t_core_start:.1f} - {t_core_end:.1f}s"
        trim_str = f"{buf_ms} ms / side"

        results_table.append({
            'buf_ms': buf_ms,
            'core_str': core_str,
            'cv_8_20': cv_8_20,
            'cv_8_12': cv_8_12,
            'pct_diff': pct_diff,
            'env_8_20': env_8_20,
            'env_8_12': env_8_12
        })

        print(f"{buf_ms:<10} {trim_str:<16} {core_str:<14} {cv_8_20:<14.6f} {cv_8_12:<14.6f} {pct_diff:+11.2f}%")

    print("=" * 80)

    # 5. Downsampled (200 Hz) verification
    downsample_factor = 50
    eeg_win_200 = eeg_win_dm[::downsample_factor]
    fs_200 = fs_native / downsample_factor
    dt_200 = 1000.0 / fs_200

    sos_8_20_ds = butter_bandpass_coeffs(8.0, 20.0, fs_200, order=2)
    sos_8_12_ds = butter_bandpass_coeffs(8.0, 12.0, fs_200, order=2)

    sig_8_20_ds = sosfiltfilt(sos_8_20_ds, eeg_win_200)
    sig_8_12_ds = sosfiltfilt(sos_8_12_ds, eeg_win_200)

    env_8_20_ds_full = compute_hilbert_envelope(sig_8_20_ds)
    env_8_12_ds_full = compute_hilbert_envelope(sig_8_12_ds)

    print("\nENVELOPE CV COMPARISON TABLE (DOWNSAMPLED fs = 200 Hz)")
    print("=" * 80)
    print(f"{'Buffer':<10} {'Trimming':<16} {'8-20 Hz CV':<14} {'8-12 Hz CV':<14} {'Pct Diff (%)':<12}")
    print("-" * 80)

    for buf_ms in buffers_ms:
        n_buf_ds = int(buf_ms / dt_200)
        env_8_20_ds = env_8_20_ds_full[n_buf_ds:-n_buf_ds]
        env_8_12_ds = env_8_12_ds_full[n_buf_ds:-n_buf_ds]

        cv_8_20_ds = compute_cv(env_8_20_ds)
        cv_8_12_ds = compute_cv(env_8_12_ds)
        pct_diff_ds = ((cv_8_12_ds - cv_8_20_ds) / cv_8_20_ds) * 100.0
        trim_str = f"{buf_ms} ms / side"

        print(f"{buf_ms:<10} {trim_str:<16} {cv_8_20_ds:<14.6f} {cv_8_12_ds:<14.6f} {pct_diff_ds:+11.2f}%")

    print("=" * 80)

    # 6. Plotting Results (Diagnostic Figure)
    primary_res = results_table[1] # 300 ms trimming buffer
    buf_ms_pri = primary_res['buf_ms']
    n_buf_pri = int(buf_ms_pri / dt_ms)
    t_core = t_win[n_buf_pri:-n_buf_pri] / 1000.0

    fig, axes = plt.subplots(4, 1, figsize=(11, 10), sharex=False)
    fig.subplots_adjust(hspace=0.35)

    # Panel A: Raw EEG
    axes[0].plot(t_win / 1000.0, eeg_win_dm, color='#37474f', linewidth=1.2)
    axes[0].set_title('A. Raw EEG Segment (20.0s to 23.0s C-State Window)', fontsize=11, fontweight='bold', loc='left')
    axes[0].set_ylabel('Amplitude (mV)', fontsize=9)
    axes[0].grid(True, linestyle='--', alpha=0.5)
    axes[0].axvspan(20.0, 20.0 + buf_ms_pri/1000.0, color='#ffe0b2', alpha=0.5, label='Edge Buffer (300ms)')
    axes[0].axvspan(23.0 - buf_ms_pri/1000.0, 23.0, color='#ffe0b2', alpha=0.5)
    axes[0].legend(loc='upper right', fontsize=8)

    # Panel B: Filtered Signals
    axes[1].plot(t_win / 1000.0, sig_8_20, color='#1565c0', linewidth=1.0, alpha=0.7, label='8-20 Hz (Alpha/Low-Beta)')
    axes[1].plot(t_win / 1000.0, sig_8_12, color='#c62828', linewidth=1.2, label='8-12 Hz (Narrow Alpha)')
    axes[1].set_title('B. Bandpass Filtered Signals (Order 2 Butterworth)', fontsize=11, fontweight='bold', loc='left')
    axes[1].set_ylabel('Filtered (mV)', fontsize=9)
    axes[1].grid(True, linestyle='--', alpha=0.5)
    axes[1].legend(loc='upper right', fontsize=8)

    # Panel C: Hilbert Envelopes & Trimmed Core
    axes[2].plot(t_win / 1000.0, env_8_20_full, color='#1565c0', linestyle=':', linewidth=1.0, alpha=0.4, label='8-20 Hz Full Env')
    axes[2].plot(t_win / 1000.0, env_8_12_full, color='#c62828', linestyle=':', linewidth=1.0, alpha=0.4, label='8-12 Hz Full Env')
    
    axes[2].plot(t_core, primary_res['env_8_20'], color='#0d47a1', linewidth=1.8, 
                 label=f"8-20 Hz Trimmed (CV = {primary_res['cv_8_20']:.4f})")
    axes[2].plot(t_core, primary_res['env_8_12'], color='#b71c1c', linewidth=2.0, 
                 label=f"8-12 Hz Trimmed (CV = {primary_res['cv_8_12']:.4f})")

    axes[2].set_title('C. Hilbert Envelopes & Trimmed Evaluation Region (300ms Trimmed Edges)', fontsize=11, fontweight='bold', loc='left')
    axes[2].set_ylabel('Envelope Mag (mV)', fontsize=9)
    axes[2].grid(True, linestyle='--', alpha=0.5)
    axes[2].axvspan(20.0, 20.3, color='#e0e0e0', alpha=0.4)
    axes[2].axvspan(22.7, 23.0, color='#e0e0e0', alpha=0.4)
    axes[2].legend(loc='upper right', fontsize=8)

    # Panel D: Power Spectral Density (PSD)
    f_axis, psd = welch(eeg_win_dm, fs=fs_native, nperseg=int(fs_native))
    mask_f = (f_axis >= 0.5) & (f_axis <= 30.0)
    axes[3].semilogy(f_axis[mask_f], psd[mask_f], color='#2e7d32', linewidth=1.5)
    axes[3].axvspan(8.0, 12.0, color='#ef9a9a', alpha=0.4, label='8-12 Hz Band')
    axes[3].axvspan(12.0, 20.0, color='#90caf9', alpha=0.3, label='12-20 Hz Low-Beta Portion')
    axes[3].set_title('D. C-State EEG Power Spectral Density & Frequency Bands', fontsize=11, fontweight='bold', loc='left')
    axes[3].set_xlabel('Time (s) / Frequency (Hz)', fontsize=9)
    axes[3].set_ylabel('PSD (mV²/Hz)', fontsize=9)
    axes[3].grid(True, linestyle='--', alpha=0.5)
    axes[3].legend(loc='upper right', fontsize=8)

    plt.tight_layout()
    output_png = os.path.abspath(os.path.join(os.path.dirname(__file__), "compare_alpha_beta_envelope_cv.png"))
    plt.savefig(output_png, dpi=300)
    plt.close()

    print(f"\nSaved diagnostic figure to: {output_png}")
    return results_table, output_png


if __name__ == '__main__':
    run_envelope_cv_diagnostic()
