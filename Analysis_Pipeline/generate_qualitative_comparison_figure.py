#!/usr/bin/env python3
"""
generate_qualitative_comparison_figure.py
-----------------------------------------
Generates a PLOS Computational Biology standard 3x3 panel figure
for qualitative comparison of propofol simulation results across
NEURON, Brian2, and Jaxley frameworks.

Panels:
- Row 1: Rastergrams (Panels A, B, C) for NEURON, Brian2, Jaxley (no GIDs, full 30s)
- Row 2: Filtered EEG states (Panels D, E, F) for I-state (5-7s) and C-state (20-22s)
- Row 3: Voltage traces (Panels G, H, I) for I-state (5-7s) and C-state (20-22s)
"""

import os
import glob
import pickle
import numpy as np
import matplotlib.pyplot as plt
from scipy.signal import butter, sosfiltfilt

# Set PLOS Computational Biology-style plotting parameters
plt.rcParams.update({
    'font.family': 'sans-serif',
    'font.sans-serif': ['Arial', 'Helvetica', 'DejaVu Sans'],
    'font.size': 7,
    'axes.labelsize': 7,
    'axes.titlesize': 8,
    'xtick.labelsize': 6,
    'ytick.labelsize': 6,
    'legend.fontsize': 6,
    'legend.title_fontsize': 6,
    'figure.titlesize': 10,
    'savefig.bbox': 'tight',
    'savefig.dpi': 600,
    'axes.linewidth': 0.5,
    'xtick.major.width': 0.5,
    'ytick.major.width': 0.5,
    'xtick.minor.width': 0.3,
    'ytick.minor.width': 0.3,
    'svg.fonttype': 'none',
})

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
    print("LOCATING LATEST SIMULATION DATA FILES")
    print("=" * 80)
    for fw in FRAMEWORKS:
        path = find_latest_pkl(project_root, fw)
        print(f"  {fw:<8}: Loading {os.path.basename(path)}")
        with open(path, 'rb') as f:
            data[fw] = pickle.load(f)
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

# ==========================================
# 3. PANEL PLOTTING FUNCTIONS
# ==========================================

def plot_raster_panel(ax, spikes, params):
    """Plots a full 30s rastergram with PY row height compressed by half and spike widths halved."""
    tVec = np.array(spikes['tVec']) / 1000.0  # Convert to seconds
    idVec = np.array(spikes['idVec'])
    
    Npy = params['Npy']
    Ninh = params['Ninh']
    Ntc = params['Ntc']
    Nre = params['Nre']
    
    # Compress PY range by half: [0, Npy) -> [0, Npy/2) i.e. [0, 50)
    # IN range: [Npy, Npy+Ninh) -> [50, 70)
    # TC range: [Npy+Ninh, Npy+Ninh+Ntc) -> [70, 90)
    # RE range: [Npy+Ninh+Ntc, N) -> [90, 110)
    new_idVec = np.zeros_like(idVec, dtype=float)
    
    py_mask = idVec < Npy
    new_idVec[py_mask] = idVec[py_mask] * 0.5
    
    in_mask = (idVec >= Npy) & (idVec < Npy + Ninh)
    new_idVec[in_mask] = Npy * 0.5 + (idVec[in_mask] - Npy)
    
    tc_mask = (idVec >= Npy + Ninh) & (idVec < Npy + Ninh + Ntc)
    new_idVec[tc_mask] = Npy * 0.5 + Ninh + (idVec[tc_mask] - (Npy + Ninh))
    
    re_mask = idVec >= Npy + Ninh + Ntc
    new_idVec[re_mask] = Npy * 0.5 + Ninh + Ntc + (idVec[re_mask] - (Npy + Ninh + Ntc))
    
    # Plot spikes with s=0.5 (shorter) and linewidths=0.15 (halved width from 0.3)
    ax.scatter(tVec, new_idVec, marker='|', s=0.5, color='black', alpha=0.5, linewidths=0.15)
    
    # New boundaries
    b1 = Npy * 0.5
    b2 = b1 + Ninh
    b3 = b2 + Ntc
    b_total = b3 + Nre
    
    boundaries = [b1, b2, b3]
    for b in boundaries:
        ax.axhline(b, color='gray', linestyle='--', linewidth=0.4, alpha=0.7)
        
    ax.set_xlim(0.0, 30.0)
    ax.set_ylim(0, b_total)
    ax.invert_yaxis()
    
    # Label the populations in the center of their new ranges
    ax.set_yticks([b1 / 2, b1 + Ninh / 2, b2 + Ntc / 2, b3 + Nre / 2])
    ax.set_yticklabels(['PY', 'IN', 'TC', 'RE'], fontsize=6)
    ax.tick_params(axis='y', which='both', length=0)  # Hide tick marks
    ax.set_xlabel('Time (s)', fontsize=7, labelpad=2)

def plot_eeg_panel(ax_left, ax_right, time, eeg_signal):
    """Plots I-state and C-state filtered EEG side-by-side with user-specified colors."""
    dt_ms = time[1] - time[0]
    fs = 1000.0 / dt_ms
    
    # Remove DC Offset
    eeg_signal = eeg_signal - np.mean(eeg_signal)
    
    # Filter waves
    slow_wave = bandpass_filter(eeg_signal, 0.1, 1.0, fs)
    alpha_wave = bandpass_filter(eeg_signal, 8.0, 12.0, fs)
    low_beta_wave = bandpass_filter(eeg_signal, 8.0, 20.0, fs)
    
    # Color palette
    c_slow = '#E69F00'       # Orange
    c_alpha = '#008080'      # Teal blue
    c_low_beta = '#B2182B'   # Crimson/soft red
    
    t_sec = time / 1000.0
    
    # Left subplot (I-state: 5 to 7s)
    mask_i = (time >= 5000) & (time <= 7000)
    ax_left.plot(t_sec[mask_i], slow_wave[mask_i], color=c_slow, label='Slow (0.1-1Hz)', linewidth=0.8)
    ax_left.plot(t_sec[mask_i], low_beta_wave[mask_i], color=c_low_beta, label='Alpha/Low Beta (8-20Hz)', alpha=0.8, linewidth=0.6)
    ax_left.plot(t_sec[mask_i], alpha_wave[mask_i], color=c_alpha, label='Alpha (8-12Hz)', alpha=0.8, linewidth=0.6)
    ax_left.set_xlim(5.0, 7.0)
    ax_left.set_title('I-state (5-7s)', fontsize=6, pad=2)
    ax_left.set_ylabel('EEG (mV)', fontsize=7, labelpad=2)
    
    # Right subplot (C-state: 20 to 22s)
    mask_c = (time >= 20000) & (time <= 22000)
    ax_right.plot(t_sec[mask_c], slow_wave[mask_c], color=c_slow, linewidth=0.8)
    ax_right.plot(t_sec[mask_c], low_beta_wave[mask_c], color=c_low_beta, alpha=0.8, linewidth=0.6)
    ax_right.plot(t_sec[mask_c], alpha_wave[mask_c], color=c_alpha, alpha=0.8, linewidth=0.6)
    ax_right.set_xlim(20.0, 22.0)
    ax_right.set_title('C-state (20-22s)', fontsize=6, pad=2)
    
    # Format axes
    plt.setp(ax_right.get_yticklabels(), visible=False)
    ax_right.tick_params(axis='y', which='both', length=0)
    
    # Add common legend to the right subplot using handles from the left subplot
    handles, labels = ax_left.get_legend_handles_labels()
    ax_right.legend(handles, labels, loc='upper right', frameon=True, facecolor='white', edgecolor='none', borderpad=0.1, handlelength=1.0)

def plot_voltage_panel(axes_left, axes_right, voltages, time, params):
    """Plots representative voltage traces for I-state and C-state."""
    Npy = params['Npy']
    Ninh = params['Ninh']
    Ntc = params['Ntc']
    Nre = params['Nre']
    
    gids = [
        ('PY', Npy // 2),
        ('IN', Npy + (Ninh // 2)),
        ('TC', Npy + Ninh + (Ntc // 2)),
        ('RE', Npy + Ninh + Ntc + (Nre // 2))
    ]
    
    t_sec = time / 1000.0
    mask_i = (time >= 5000) & (time <= 7000)
    mask_c = (time >= 20000) & (time <= 22000)
    
    for row_idx, (cell_type, gid) in enumerate(gids):
        ax_l = axes_left[row_idx]
        ax_r = axes_right[row_idx]
        
        # Retrieve trace
        v_trace = None
        if gid in voltages:
            v_trace = voltages[gid]
        elif str(gid) in voltages:
            v_trace = voltages[str(gid)]
            
        if v_trace is not None:
            ax_l.plot(t_sec[mask_i], v_trace[mask_i], color='black', linewidth=0.4)
            ax_r.plot(t_sec[mask_c], v_trace[mask_c], color='black', linewidth=0.4)
            
        ax_l.set_ylim(-100, 50)
        ax_r.set_ylim(-100, 50)
        
        # Format labels and ticks
        ax_l.set_ylabel(f'{cell_type}\n[mV]', fontsize=5, labelpad=2, rotation=0, ha='right', va='center')
        
        # Hide right subplot's y-ticks
        plt.setp(ax_r.get_yticklabels(), visible=False)
        ax_r.tick_params(axis='y', which='both', length=0)
        
        # Subtitle at top row
        if row_idx == 0:
            ax_l.set_title('I-state (5-7s)', fontsize=6, pad=2)
            ax_r.set_title('C-state (20-22s)', fontsize=6, pad=2)
            
        # Hide x-axis ticks for intermediate rows
        if row_idx < 3:
            plt.setp(ax_l.get_xticklabels(), visible=False)
            plt.setp(ax_r.get_xticklabels(), visible=False)
            ax_l.tick_params(axis='x', which='both', length=0)
            ax_r.tick_params(axis='x', which='both', length=0)
        else:
            ax_l.set_xlabel('Time (s)', fontsize=6, labelpad=1)
            ax_r.set_xlabel('Time (s)', fontsize=6, labelpad=1)

# ==========================================
# 4. MAIN FIGURE ASSEMBLY
# ==========================================
def main():
    root = get_project_root()
    data = load_data(root)
    
    # PLOS double column size limit is 6.83 in width
    # Overall figure height reduced to maintain symmetry (from 8.0 to 7.0)
    fig = plt.figure(figsize=(6.83, 7.0))
    
    # 3x3 gridspec layout with equal heights for all rows
    # Row 0: Raster (A, B, C) - height ratio 1.0
    # Row 1: EEG (D, E, F) - height ratio 1.0
    # Row 2: Voltages (G, H, I) - height ratio 1.0
    gs = fig.add_gridspec(3, 3, wspace=0.35, hspace=0.35,
                          height_ratios=[1.0, 1.0, 1.0],
                          left=0.08, right=0.98, top=0.94, bottom=0.05)
    
    # Keep track of subplots for aligning labels
    row0_axes = []
    row1_axes_l = []
    row2_axes_l = []
    
    for col_idx, fw in enumerate(FRAMEWORKS):
        fw_data = data[fw]
        params = fw_data['network_params']
        spikes = fw_data['spikes']
        voltages = fw_data['voltages']
        time = fw_data['eeg']['time']
        eeg_signal = fw_data['eeg']['signal']
        
        # ------------------
        # Row 1: Rastergram (A, B, C)
        # ------------------
        ax_rast = fig.add_subplot(gs[0, col_idx])
        plot_raster_panel(ax_rast, spikes, params)
        ax_rast.set_title(fw, fontsize=9, fontweight='bold', pad=12)
        row0_axes.append(ax_rast)
        
        # Add Panel letters A, B, C
        letter = chr(ord('A') + col_idx)
        ax_rast.text(-0.22, 1.12, letter, transform=ax_rast.transAxes,
                     fontsize=10, fontweight='bold', va='top', ha='right')
        
        # ------------------
        # Row 2: EEG States (D, E, F)
        # ------------------
        sub_gs_eeg = gs[1, col_idx].subgridspec(1, 2, wspace=0.15)
        ax_eeg_l = fig.add_subplot(sub_gs_eeg[0, 0])
        ax_eeg_r = fig.add_subplot(sub_gs_eeg[0, 1], sharey=ax_eeg_l)
        
        plot_eeg_panel(ax_eeg_l, ax_eeg_r, time, eeg_signal)
        row1_axes_l.append(ax_eeg_l)
        
        # Add Panel letters D, E, F
        letter = chr(ord('D') + col_idx)
        ax_eeg_l.text(-0.25, 1.15, letter, transform=ax_eeg_l.transAxes,
                      fontsize=10, fontweight='bold', va='top', ha='right')
        
        # ------------------
        # Row 3: Voltages (G, H, I)
        # ------------------
        sub_gs_volt = gs[2, col_idx].subgridspec(4, 2, wspace=0.15, hspace=0.1)
        axes_volt_l = []
        axes_volt_r = []
        
        for r in range(4):
            if r == 0:
                ax_vl = fig.add_subplot(sub_gs_volt[r, 0])
                ax_vr = fig.add_subplot(sub_gs_volt[r, 1], sharey=ax_vl)
            else:
                ax_vl = fig.add_subplot(sub_gs_volt[r, 0], sharex=axes_volt_l[0])
                ax_vr = fig.add_subplot(sub_gs_volt[r, 1], sharey=ax_vl, sharex=axes_volt_r[0])
            axes_volt_l.append(ax_vl)
            axes_volt_r.append(ax_vr)
            
        plot_voltage_panel(axes_volt_l, axes_volt_r, voltages, time, params)
        row2_axes_l.append(axes_volt_l[0])
        
        # Add Panel letters G, H, I
        letter = chr(ord('G') + col_idx)
        axes_volt_l[0].text(-0.32, 1.25, letter, transform=axes_volt_l[0].transAxes,
                            fontsize=10, fontweight='bold', va='top', ha='right')
        
    # Align labels across columns
    fig.align_ylabels(row0_axes)
    fig.align_ylabels(row1_axes_l)
    
    # Save the figures
    figures_dir = os.path.join(root, 'Analysis_Pipeline', 'figures')
    os.makedirs(figures_dir, exist_ok=True)
    
    png_path = os.path.join(figures_dir, 'figure_qualitative_comparison.png')
    pdf_path = os.path.join(figures_dir, 'figure_qualitative_comparison.pdf')
    
    plt.savefig(png_path, dpi=600, bbox_inches='tight', facecolor='white')
    plt.savefig(pdf_path, bbox_inches='tight')
    
    print(f"\n[SUCCESS] Figure saved:")
    print(f"  PNG: {png_path}")
    print(f"  PDF: {pdf_path}")
    print("=" * 80)
    plt.close()

if __name__ == '__main__':
    main()
