import os
import sys
import math
import numpy as np
from scipy.signal import butter, sosfiltfilt

# Ensure optimization directory is in path
sys.path.append(os.path.dirname(os.path.abspath(__file__)))

from optimization_targets import (
    PARAM_NAMES,
    NUM_PARAMS,
    FREE_PARAMS,
    FROZEN_PARAMS,
    PARAM_DEFAULTS,
    I_WIN_MS,
    C_WIN_MS,
    ORIGINAL_MODEL_REF_RATES,
    STATE_DETECTION_CONFIG,
    OPTIMIZATION_FEATURES,
    VALIDATION_FEATURES,
)
from state_detection import detect_states_numpy


def bandpass_filter_sos(data, lowcut, highcut, fs, order=2):
    """
    Applies zero-phase 2nd-order Butterworth bandpass filter using Second-Order Sections (SOS).
    """
    nyq = 0.5 * fs
    low = lowcut / nyq
    high = highcut / nyq
    sos = butter(order, [low, high], btype='band', output='sos')
    return sosfiltfilt(sos, data)


def compute_violation_numpy(x, norm_type, band=None, single_val=None, tol=None):
    """
    Computes normalized feature violation v_k.
    When outside [low, high]: normalized distance to band boundary (delta = (high - low) / 2.0).
    When inside [low, high]: gentle quadratic center-pull (0.05 * min(1.0, ((x - center) / delta)**2)).
    Soft capped above 5.0 using log1p.
    """
    x = float(x)
    if norm_type == 'LIN':
        low, high = band
        delta = (high - low) / 2.0
        center = (high + low) / 2.0
        v_out = max(0.0, max((low - x) / delta, (x - high) / delta))
        v_in = 0.05 * min(1.0, ((x - center) / delta) ** 2)
        v = v_out + v_in
    elif norm_type == 'LOG':
        low, high = band
        la, lb = math.log10(low), math.log10(high)
        lx = math.log10(max(x, 1e-12))
        delta = (lb - la) / 2.0
        center = (lb + la) / 2.0
        v_out = max(0.0, max((la - lx) / delta, (lx - lb) / delta))
        v_in = 0.05 * min(1.0, ((lx - center) / delta) ** 2)
        v = v_out + v_in
    elif norm_type == 'ORD':
        target = float(single_val)
        divisor = float(tol) if tol is not None else abs(target)
        v = max(0.0, (target - x) / divisor)
    else:
        raise ValueError(f"Unknown norm_type: {norm_type}")

    if v < 5.0:
        return float(v)
    else:
        return float(5.0 + math.log1p(v - 5.0))


def compute_features_and_loss_numpy(
    spikes_dict,
    eeg_dict,
    Npy,
    Ninh,
    Ntc,
    Nre,
    duration_ms,
    params_log10=None,
):
    """
    Single unified feature and loss evaluator in NumPy/SciPy.
    Matches the exact biophysical loss landscape across NEURON, Brian2, and Jaxley:
    - Point spike rate targets against ORIGINAL_MODEL_REF_RATES for PY, IN, TC, RE in I & C windows.
    - State-specific fast/slow spectral ratio (LOG norm).
    - Absolute slow-wave EEG RMS amplitudes in I & C states (LOG norm).
    - Inter-state slow-wave amplitude ratio RMS_slow_I_C (LOG norm).
    - Whole-simulation state occupancy and transitions (diagnostic only, excluded from loss).
    """
    tVec = np.asarray(spikes_dict.get('tVec', []))
    idVec = np.asarray(spikes_dict.get('idVec', []))
    N = Npy + Ninh + Ntc + Nre

    # Time windows for I-state (7.5-10.0s) and C-state (20.0-22.5s); chunk-aligned scaling for short runs
    if duration_ms < 23000.0:
        scale = duration_ms / 30000.0
        t_start_I = round(I_WIN_MS[0] * scale / 5.0) * 5.0
        t_end_I   = round(I_WIN_MS[1] * scale / 5.0) * 5.0
        t_start_C = round(C_WIN_MS[0] * scale / 5.0) * 5.0
        t_end_C   = round(C_WIN_MS[1] * scale / 5.0) * 5.0
    else:
        t_start_I, t_end_I = I_WIN_MS[0], min(I_WIN_MS[1], duration_ms)
        t_start_C, t_end_C = C_WIN_MS[0], min(C_WIN_MS[1], duration_ms)

    dur_I_s = max(1e-6, (t_end_I - t_start_I) / 1000.0)
    dur_C_s = max(1e-6, (t_end_C - t_start_C) / 1000.0)

    # 1. Firing rates in I-state (half-open [t_start, t_end) matching JAX chunk slices)
    if len(tVec) > 0 and dur_I_s > 0:
        mask_I = (tVec >= t_start_I) & (tVec < t_end_I)
        id_I = idVec[mask_I]
        r_py_I = float(np.sum(id_I < Npy)) / (Npy * dur_I_s) if Npy > 0 else 0.0
        r_in_I = float(np.sum((id_I >= Npy) & (id_I < Npy + Ninh))) / (Ninh * dur_I_s) if Ninh > 0 else 0.0
        r_tc_I = float(np.sum((id_I >= Npy + Ninh) & (id_I < Npy + Ninh + Ntc))) / (Ntc * dur_I_s) if Ntc > 0 else 0.0
        r_re_I = float(np.sum((id_I >= Npy + Ninh + Ntc) & (id_I < N))) / (Nre * dur_I_s) if Nre > 0 else 0.0
    else:
        r_py_I, r_in_I, r_tc_I, r_re_I = 0.0, 0.0, 0.0, 0.0

    # 2. Firing rates in C-state (half-open [t_start, t_end))
    if len(tVec) > 0 and dur_C_s > 0:
        mask_C = (tVec >= t_start_C) & (tVec < t_end_C)
        id_C = idVec[mask_C]
        r_py_C = float(np.sum(id_C < Npy)) / (Npy * dur_C_s) if Npy > 0 else 0.0
        r_in_C = float(np.sum((id_C >= Npy) & (id_C < Npy + Ninh))) / (Ninh * dur_C_s) if Ninh > 0 else 0.0
        r_tc_C = float(np.sum((id_C >= Npy + Ninh) & (id_C < Npy + Ninh + Ntc))) / (Ntc * dur_C_s) if Ntc > 0 else 0.0
        r_re_C = float(np.sum((id_C >= Npy + Ninh + Ntc) & (id_C < N))) / (Nre * dur_C_s) if Nre > 0 else 0.0
    else:
        r_py_C, r_in_C, r_tc_C, r_re_C = 0.0, 0.0, 0.0, 0.0

    target_rates = ORIGINAL_MODEL_REF_RATES
    t_py_I, t_in_I, t_tc_I, t_re_I = target_rates['PY_I'], target_rates['IN_I'], target_rates['TC_I'], target_rates['RE_I']
    t_py_C, t_in_C, t_tc_C, t_re_C = target_rates['PY_C'], target_rates['IN_C'], target_rates['TC_C'], target_rates['RE_C']

    # 3. Relative spike rate errors per cell type (relative L1 errors)
    err_py_I = abs(r_py_I - t_py_I) / t_py_I
    err_in_I = abs(r_in_I - t_in_I) / t_in_I
    err_tc_I = abs(r_tc_I - t_tc_I) / t_tc_I
    err_re_I = abs(r_re_I - t_re_I) / t_re_I

    err_py_C = abs(r_py_C - t_py_C) / t_py_C
    err_in_C = abs(r_in_C - t_in_C) / t_in_C
    err_tc_C = abs(r_tc_C - t_tc_C) / t_tc_C
    err_re_C = abs(r_re_C - t_re_C) / t_re_C

    loss_spikes_I = err_py_I + err_in_I + err_tc_I + err_re_I
    loss_spikes_C = err_py_C + err_in_C + err_tc_C + err_re_C

    loss_cells_quad = (
        err_py_I**2 + err_in_I**2 + err_tc_I**2 + err_re_I**2 +
        err_py_C**2 + err_in_C**2 + err_tc_C**2 + err_re_C**2
    )

    # 4. EEG filtering and spectral features
    raw_eeg = None
    if eeg_dict is not None:
        if 'signal' in eeg_dict and len(eeg_dict['signal']) > 0:
            raw_eeg = eeg_dict['signal']
        elif 'eeg' in eeg_dict and len(eeg_dict['eeg']) > 0:
            raw_eeg = eeg_dict['eeg']

    if raw_eeg is not None:
        time_vec = np.asarray(eeg_dict.get('time', []))
        eeg_signal = np.asarray(raw_eeg)
        eeg_dm = eeg_signal - np.mean(eeg_signal)
        dt_ms = float(time_vec[1] - time_vec[0]) if len(time_vec) > 1 else 1.0
        fs = 1000.0 / dt_ms

        slow_wave = bandpass_filter_sos(eeg_dm, 0.1, 1.0, fs)
        fast_wave = bandpass_filter_sos(eeg_dm, 8.0, 20.0, fs)

        mask_eeg_I = (time_vec >= t_start_I) & (time_vec < t_end_I)
        mask_eeg_C = (time_vec >= t_start_C) & (time_vec < t_end_C)

        slow_win_I = slow_wave[mask_eeg_I]
        fast_win_I = fast_wave[mask_eeg_I]
        slow_win_C = slow_wave[mask_eeg_C]
        fast_win_C = fast_wave[mask_eeg_C]

        rms_slow_I = math.sqrt(np.mean(slow_win_I**2) + 1e-12) if len(slow_win_I) > 0 else 0.0
        rms_fast_I = math.sqrt(np.mean(fast_win_I**2) + 1e-12) if len(fast_win_I) > 0 else 0.0
        fast_slow_I = rms_fast_I / max(rms_slow_I, 1e-6)

        rms_slow_C = math.sqrt(np.mean(slow_win_C**2) + 1e-12) if len(slow_win_C) > 0 else 0.0
        rms_fast_C = math.sqrt(np.mean(fast_win_C**2) + 1e-12) if len(fast_win_C) > 0 else 0.0
        fast_slow_C = rms_fast_C / max(rms_slow_C, 1e-6)

        slow_I_slow_C = rms_slow_I / max(rms_slow_C, 1e-6)
    else:
        rms_slow_I, rms_fast_I, fast_slow_I = 0.0, 0.0, 0.0
        rms_slow_C, rms_fast_C, fast_slow_C = 0.0, 0.0, 0.0
        slow_I_slow_C = 0.0

    # 5. Whole-simulation state detection (diagnostic / validation only)
    if len(tVec) > 0 and duration_ms >= 1500.0:
        filtered_states, c_fraction, n_transitions, _ = detect_states_numpy(
            tVec, idVec, Npy, Ninh, Ntc,
            duration_ms=duration_ms,
            window_size_ms=STATE_DETECTION_CONFIG['window_size_ms'],
            step_size_ms=STATE_DETECTION_CONFIG['step_size_ms'],
            gap_threshold_ms=STATE_DETECTION_CONFIG['gap_threshold_ms'],
            dwell_time_ms=STATE_DETECTION_CONFIG['dwell_time_ms'],
        )
    else:
        c_fraction = 0.0
        n_transitions = 0

    # 6. Violations
    v_RMS_fast_slow_I = compute_violation_numpy(
        fast_slow_I, OPTIMIZATION_FEATURES['RMS_fast_slow']['norm'], band=OPTIMIZATION_FEATURES['RMS_fast_slow']['I_band']
    )
    v_RMS_fast_slow_C = compute_violation_numpy(
        fast_slow_C, OPTIMIZATION_FEATURES['RMS_fast_slow']['norm'], band=OPTIMIZATION_FEATURES['RMS_fast_slow']['C_band']
    )
    v_RMS_slow_I = compute_violation_numpy(
        rms_slow_I, OPTIMIZATION_FEATURES['RMS_slow_I']['norm'], band=OPTIMIZATION_FEATURES['RMS_slow_I']['band']
    )
    v_RMS_slow_C = compute_violation_numpy(
        rms_slow_C, OPTIMIZATION_FEATURES['RMS_slow_C']['norm'], band=OPTIMIZATION_FEATURES['RMS_slow_C']['band']
    )
    v_RMS_slow_I_C = compute_violation_numpy(
        slow_I_slow_C, OPTIMIZATION_FEATURES['RMS_slow_I_C']['norm'], band=OPTIMIZATION_FEATURES['RMS_slow_I_C']['band']
    )
    v_state_C_fraction = compute_violation_numpy(
        c_fraction, VALIDATION_FEATURES['state_C_fraction']['norm'], band=VALIDATION_FEATURES['state_C_fraction']['band']
    )
    v_n_transitions = compute_violation_numpy(
        float(n_transitions), VALIDATION_FEATURES['n_transitions']['norm'], band=VALIDATION_FEATURES['n_transitions']['band']
    )

    # 7. Total Loss Evaluation (state detection is diagnostic-only and excluded from training loss)
    w_spk_I  = OPTIMIZATION_FEATURES['r_spikes']['weight_I']
    w_spk_C  = OPTIMIZATION_FEATURES['r_spikes']['weight_C']
    w_quad   = OPTIMIZATION_FEATURES['r_spikes']['weight_quad']
    w_fs     = OPTIMIZATION_FEATURES['RMS_fast_slow']['weight']
    w_slow_I = OPTIMIZATION_FEATURES['RMS_slow_I']['weight']
    w_slow_C = OPTIMIZATION_FEATURES['RMS_slow_C']['weight']
    w_ic     = OPTIMIZATION_FEATURES['RMS_slow_I_C']['weight']

    total_loss = (
        w_spk_I  * loss_spikes_I +
        w_spk_C  * loss_spikes_C +
        w_quad   * loss_cells_quad +
        w_fs     * (v_RMS_fast_slow_I ** 2) +
        w_fs     * (v_RMS_fast_slow_C ** 2) +
        w_slow_I * (v_RMS_slow_I ** 2) +
        w_slow_C * (v_RMS_slow_C ** 2) +
        w_ic     * (v_RMS_slow_I_C ** 2)
    )

    max_v = max([
        err_py_I, err_in_I, err_tc_I, err_re_I,
        err_py_C, err_in_C, err_tc_C, err_re_C,
        v_RMS_fast_slow_I, v_RMS_fast_slow_C,
        v_RMS_slow_I, v_RMS_slow_C,
        v_RMS_slow_I_C,
    ])

    info = {
        'total_loss': float(total_loss),
        'fitness': float(total_loss),
        'max_v': float(max_v),

        'loss_spikes_I': float(loss_spikes_I),
        'loss_spikes_C': float(loss_spikes_C),
        'loss_cells_quad': float(loss_cells_quad),

        'r_py_I': float(r_py_I), 'r_in_I': float(r_in_I), 'r_tc_I': float(r_tc_I), 'r_re_I': float(r_re_I),
        'r_py_C': float(r_py_C), 'r_in_C': float(r_in_C), 'r_tc_C': float(r_tc_C), 'r_re_C': float(r_re_C),

        'err_py_I': float(err_py_I), 'err_in_I': float(err_in_I), 'err_tc_I': float(err_tc_I), 'err_re_I': float(err_re_I),
        'err_py_C': float(err_py_C), 'err_in_C': float(err_in_C), 'err_tc_C': float(err_tc_C), 'err_re_C': float(err_re_C),

        'rms_slow_I': float(rms_slow_I), 'rms_fast_I': float(rms_fast_I), 'fast_slow_I': float(fast_slow_I),
        'rms_slow_C': float(rms_slow_C), 'rms_fast_C': float(rms_fast_C), 'fast_slow_C': float(fast_slow_C),
        'slow_I_slow_C': float(slow_I_slow_C),

        'v_RMS_fast_slow_I': float(v_RMS_fast_slow_I),
        'v_RMS_fast_slow_C': float(v_RMS_fast_slow_C),
        'v_RMS_slow_I': float(v_RMS_slow_I),
        'v_RMS_slow_C': float(v_RMS_slow_C),
        'v_RMS_slow_I_C': float(v_RMS_slow_I_C),

        'c_fraction': float(c_fraction),
        'n_transitions': int(n_transitions),
        'v_state_C_fraction': float(v_state_C_fraction),
        'v_n_transitions': float(v_n_transitions),
    }

    return float(total_loss), info


def format_feature_report_numpy(info_dict, params_log10=None, include_params=True):
    """
    Formats structured feature information into a human-readable multi-table report.
    """
    raw_loss = float(info_dict.get('total_loss', np.nan))
    max_v = float(info_dict.get('max_v', np.nan))
    free_set = set(FREE_PARAMS)

    lines = []
    if include_params:
        lines.append("=" * 88)
        lines.append("DETAILED FEATURE & PARAMETER REPORT (NumPy/SciPy Evaluator)")
        lines.append(f"Total Loss: {raw_loss:.6f} | Max Violation (max_v): {max_v:.4f}")
        lines.append("=" * 88)

        # 1. PARAMETER VALUES
        lines.append("\n--- PARAMETER VALUES ---")
        lines.append(f"{'Idx':<4} {'Parameter':<16} {'log10':<12} {'Linear (S/cm2)':<16} {'Default':<12} {'State':<10}")
        lines.append("-" * 75)

    param_list = []
    if params_log10 is not None:
        for idx, name in enumerate(PARAM_NAMES):
            val = float(params_log10[idx]) if idx < len(params_log10) else PARAM_DEFAULTS[idx]
            lin = 10 ** val
            def_val = float(PARAM_DEFAULTS[idx])
            state = "FREE" if idx in free_set else "FROZEN"
            if include_params:
                lines.append(f"{idx:<4} {name:<16} {val:<12.6f} {lin:<16.4e} {def_val:<12.4f} {state:<10}")
            param_list.append({'idx': idx, 'name': name, 'log10': val, 'linear': lin, 'default': def_val, 'state': state})

    # 2. POINT TARGET SPIKE RATES
    lines.append("\n--- POINT TARGET SPIKE RATES (ORIGINAL MODEL REFERENCE) ---")
    lines.append(f"{'Cell / State':<16} {'Target Rate (Hz)':<20} {'Obtained Rate (Hz)':<22} {'Rel Error':<16} {'Status'}")
    lines.append("-" * 85)

    spike_specs = [
        ('PY [I]', ORIGINAL_MODEL_REF_RATES['PY_I'], 'r_py_I', 'err_py_I'),
        ('IN [I]', ORIGINAL_MODEL_REF_RATES['IN_I'], 'r_in_I', 'err_in_I'),
        ('TC [I]', ORIGINAL_MODEL_REF_RATES['TC_I'], 'r_tc_I', 'err_tc_I'),
        ('RE [I]', ORIGINAL_MODEL_REF_RATES['RE_I'], 'r_re_I', 'err_re_I'),
        ('PY [C]', ORIGINAL_MODEL_REF_RATES['PY_C'], 'r_py_C', 'err_py_C'),
        ('IN [C]', ORIGINAL_MODEL_REF_RATES['IN_C'], 'r_in_C', 'err_in_C'),
        ('TC [C]', ORIGINAL_MODEL_REF_RATES['TC_C'], 'r_tc_C', 'err_tc_C'),
        ('RE [C]', ORIGINAL_MODEL_REF_RATES['RE_C'], 'r_re_C', 'err_re_C'),
    ]

    feature_records = []
    for name, target, val_key, err_key in spike_specs:
        obtained = float(info_dict.get(val_key, np.nan))
        err = float(info_dict.get(err_key, np.nan))
        status = "PASS" if err < 0.20 else ("WARN" if err < 0.50 else "HIGH")
        lines.append(f"{name:<16} {target:<20.2f} {obtained:<22.2f} {f'{err*100:.1f}%':<16} [{status}]")
        feature_records.append({
            'name': name,
            'target': target,
            'obtained': obtained,
            'violation': err,
            'status': status,
            'is_primary': True
        })

    # 3. EEG SPECTRAL & AMPLITUDE FEATURES
    lines.append("\n--- EEG SPECTRAL & AMPLITUDE FEATURES ---")
    lines.append(f"{'Key':<18} {'Feature Name':<24} {'Target Band':<20} {'Obtained':<14} {'Violation':<14} {'Status'}")
    lines.append("-" * 96)

    eeg_specs = [
        ('RMS_fast_slow_I', 'Fast/Slow Ratio [I]', f"[{OPTIMIZATION_FEATURES['RMS_fast_slow']['I_band'][0]:.2f}, {OPTIMIZATION_FEATURES['RMS_fast_slow']['I_band'][1]:.2f}]", 'fast_slow_I', 'v_RMS_fast_slow_I'),
        ('RMS_fast_slow_C', 'Fast/Slow Ratio [C]', f"[{OPTIMIZATION_FEATURES['RMS_fast_slow']['C_band'][0]:.2f}, {OPTIMIZATION_FEATURES['RMS_fast_slow']['C_band'][1]:.2f}]", 'fast_slow_C', 'v_RMS_fast_slow_C'),
        ('RMS_slow_I',      'Slow RMS [I] (mV)',   f"[{OPTIMIZATION_FEATURES['RMS_slow_I']['band'][0]:.1f}, {OPTIMIZATION_FEATURES['RMS_slow_I']['band'][1]:.1f}]",     'rms_slow_I',  'v_RMS_slow_I'),
        ('RMS_slow_C',      'Slow RMS [C] (mV)',   f"[{OPTIMIZATION_FEATURES['RMS_slow_C']['band'][0]:.1f}, {OPTIMIZATION_FEATURES['RMS_slow_C']['band'][1]:.1f}]",     'rms_slow_C',  'v_RMS_slow_C'),
        ('RMS_slow_I_C',    'Slow Ratio I/C',      f"[{OPTIMIZATION_FEATURES['RMS_slow_I_C']['band'][0]:.2f}, {OPTIMIZATION_FEATURES['RMS_slow_I_C']['band'][1]:.2f}]", 'slow_I_slow_C', 'v_RMS_slow_I_C'),
    ]

    for key, name, band_str, val_key, v_key in eeg_specs:
        obtained = float(info_dict.get(val_key, np.nan))
        violation = float(info_dict.get(v_key, np.nan))
        status = "PASS" if violation <= 0.05 else ("WARN" if violation < 1.0 else "HIGH")
        lines.append(f"{key:<18} {name:<24} {band_str:<20} {obtained:<14.4f} {violation:<14.4f} [{status}]")
        feature_records.append({
            'key': key,
            'name': name,
            'band': band_str,
            'obtained': obtained,
            'violation': violation,
            'status': status,
            'is_primary': True
        })

    # 4. STATE DYNAMICS FEATURES (DIAGNOSTIC ONLY)
    lines.append("\n--- STATE DYNAMICS FEATURES (DIAGNOSTIC ONLY) ---")
    lines.append(f"{'Key':<18} {'Feature Name':<24} {'Target Band':<20} {'Obtained':<14} {'Violation':<14} {'Status'}")
    lines.append("-" * 96)

    dyn_specs = [
        ('state_C_fraction', 'C-State Occupancy', f"[{VALIDATION_FEATURES['state_C_fraction']['band'][0]:.2f}, {VALIDATION_FEATURES['state_C_fraction']['band'][1]:.2f}]", 'c_fraction', 'v_state_C_fraction'),
        ('n_transitions',    'State Transitions', f"[{VALIDATION_FEATURES['n_transitions']['band'][0]:.1f}, {VALIDATION_FEATURES['n_transitions']['band'][1]:.1f}]",   'n_transitions', 'v_n_transitions'),
    ]

    for key, name, band_str, val_key, v_key in dyn_specs:
        obtained = float(info_dict.get(val_key, np.nan))
        violation = float(info_dict.get(v_key, np.nan))
        lines.append(f"{key:<18} {name:<24} {band_str:<20} {obtained:<14.4f} {violation:<14.4f} [INFO]")
        feature_records.append({
            'key': key,
            'name': name,
            'band': band_str,
            'obtained': obtained,
            'violation': violation,
            'status': 'INFO',
            'is_primary': False
        })

    # 5. LOSS BREAKDOWN
    lines.append("\n--- LOSS COMPONENT BREAKDOWN ---")
    lines.append(f"{'Component':<32} {'Raw Value':<24} {'Weight':<10} {'Weighted Penalty':<18}")
    lines.append("-" * 84)

    w_spk_I  = OPTIMIZATION_FEATURES['r_spikes']['weight_I']
    w_spk_C  = OPTIMIZATION_FEATURES['r_spikes']['weight_C']
    w_quad   = OPTIMIZATION_FEATURES['r_spikes']['weight_quad']
    w_fs     = OPTIMIZATION_FEATURES['RMS_fast_slow']['weight']
    w_slow_I = OPTIMIZATION_FEATURES['RMS_slow_I']['weight']
    w_slow_C = OPTIMIZATION_FEATURES['RMS_slow_C']['weight']
    w_ic     = OPTIMIZATION_FEATURES['RMS_slow_I_C']['weight']

    lspk_I = float(info_dict.get('loss_spikes_I', np.nan))
    lspk_C = float(info_dict.get('loss_spikes_C', np.nan))
    lquad  = float(info_dict.get('loss_cells_quad', np.nan))
    v_fsi  = float(info_dict.get('v_RMS_fast_slow_I', np.nan))
    v_fsc  = float(info_dict.get('v_RMS_fast_slow_C', np.nan))
    v_sli  = float(info_dict.get('v_RMS_slow_I', np.nan))
    v_slc  = float(info_dict.get('v_RMS_slow_C', np.nan))
    v_slic = float(info_dict.get('v_RMS_slow_I_C', np.nan))

    lines.append(f"{'Spike Rate L1 (I-State)':<32} {lspk_I:<24.4f} {w_spk_I:<10.1f} {w_spk_I * lspk_I:<18.4f}")
    lines.append(f"{'Spike Rate L1 (C-State)':<32} {lspk_C:<24.4f} {w_spk_C:<10.1f} {w_spk_C * lspk_C:<18.4f}")
    lines.append(f"{'Per-Cell Quad Guardrail (L2)':<32} {lquad:<24.4f} {w_quad:<10.1f} {w_quad * lquad:<18.4f}")
    lines.append(f"{'Fast/Slow Ratio [I] (v^2)':<32} {v_fsi**2:<24.4f} {w_fs:<10.1f} {w_fs * (v_fsi**2):<18.4f}")
    lines.append(f"{'Fast/Slow Ratio [C] (v^2)':<32} {v_fsc**2:<24.4f} {w_fs:<10.1f} {w_fs * (v_fsc**2):<18.4f}")
    lines.append(f"{'Slow RMS [I] (v^2)':<32} {v_sli**2:<24.4f} {w_slow_I:<10.1f} {w_slow_I * (v_sli**2):<18.4f}")
    lines.append(f"{'Slow RMS [C] (v^2)':<32} {v_slc**2:<24.4f} {w_slow_C:<10.1f} {w_slow_C * (v_slc**2):<18.4f}")
    lines.append(f"{'Slow Ratio I/C (v^2)':<32} {v_slic**2:<24.4f} {w_ic:<10.1f} {w_ic * (v_slic**2):<18.4f}")

    lines.append("=" * 88 + "\n")
    report_str = "\n".join(lines)
    return report_str, param_list, feature_records
