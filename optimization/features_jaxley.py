import jax
import jax.numpy as jnp
import numpy as np

from optimization_targets import (
    ORIGINAL_MODEL_REF_RATES,
    STATE_DETECTION_CONFIG,
    OPTIMIZATION_FEATURES,
    VALIDATION_FEATURES,
)
from state_detection import detect_states_from_chunks_jax


def sigmoid_jax(x):
    return 1.0 / (1.0 + jnp.exp(-x))


def butter_bandpass_coeffs_jax(lowcut, highcut, fs, order=2, dtype=jnp.float32):
    from scipy.signal import butter
    nyq = 0.5 * fs
    low = lowcut / nyq
    high = highcut / nyq
    sos = butter(order, [low, high], btype='band', output='sos')
    return jnp.array(sos, dtype=dtype)


def _sosfilt_with_zi_jax(sos, x, init_sample):
    """Direct Form II Transposed SOS cascade matching scipy.signal.sosfilt & sosfilt_zi."""
    n_sections = sos.shape[0]
    y_curr = x
    scale = jnp.ones((), dtype=x.dtype)

    for i in range(n_sections):
        b0, b1, b2, _, a1, a2 = sos[i]
        # Unit-step steady-state gain through cascaded sections (exact sosfilt_zi)
        y_ss = scale * (b0 + b1 + b2) / (1.0 + a1 + a2)
        z1_0 = (y_ss - b0 * scale) * init_sample
        z2_0 = (b2 * scale - a2 * y_ss) * init_sample

        def step_fn(carry, x_t):
            z1, z2 = carry
            y_t = b0 * x_t + z1
            z1_next = b1 * x_t - a1 * y_t + z2
            z2_next = b2 * x_t - a2 * y_t
            return (z1_next, z2_next), y_t

        _, y_curr = jax.lax.scan(step_fn, (z1_0, z2_0), y_curr)
        scale = y_ss

    return y_curr


def sosfilt_jax(sos, x):
    return _sosfilt_with_zi_jax(sos, x, jnp.zeros((), dtype=x.dtype))


def sosfiltfilt_jax(sos, x):
    """Zero-phase SOS bandpass filter matching scipy.signal.sosfiltfilt (odd padding + zi)."""
    n_sections = sos.shape[0]
    padlen = 3 * (2 * n_sections + 1)

    if x.shape[0] > padlen and padlen > 0:
        left_pad = 2.0 * x[0] - x[1:padlen + 1][::-1]
        right_pad = 2.0 * x[-1] - x[-padlen - 1:-1][::-1]
        ext = jnp.concatenate([left_pad, x, right_pad])
        y_fwd = _sosfilt_with_zi_jax(sos, ext, ext[0])
        y_rev = _sosfilt_with_zi_jax(sos, y_fwd[::-1], y_fwd[-1])
        return y_rev[::-1][padlen:-padlen]

    y_fwd = _sosfilt_with_zi_jax(sos, x, x[0])
    y_rev = _sosfilt_with_zi_jax(sos, y_fwd[::-1], y_fwd[-1])
    return y_rev[::-1]


def compute_violation_jax(x, norm_type, band=None, single_val=None, tol=None):
    """
    Computes normalized violation v_k in JAX.
    When outside [low, high]: normalized distance to band boundary (delta = (high - low) / 2.0).
    When inside [low, high]: gentle quadratic center-pull (0.05 * min(1.0, ((x - center) / delta)**2)).
    Soft capped above 5.0 using log1p.
    """
    if norm_type == 'LIN':
        low, high = band
        delta = (high - low) / 2.0
        center = (high + low) / 2.0
        v_out = jnp.maximum(0.0, jnp.maximum((low - x) / delta, (x - high) / delta))
        v_in = 0.05 * jnp.minimum(1.0, ((x - center) / delta) ** 2)
        v = v_out + v_in
    elif norm_type == 'LOG':
        low, high = band
        la, lb = jnp.log10(low), jnp.log10(high)
        lx = jnp.log10(jnp.maximum(x, 1e-12))
        delta = (lb - la) / 2.0
        center = (lb + la) / 2.0
        v_out = jnp.maximum(0.0, jnp.maximum((la - lx) / delta, (lx - lb) / delta))
        v_in = 0.05 * jnp.minimum(1.0, ((lx - center) / delta) ** 2)
        v = v_out + v_in
    elif norm_type == 'ORD':
        target = single_val
        divisor = tol if tol is not None else jnp.abs(target)
        v = jnp.maximum(0.0, (target - x) / divisor)
    else:
        raise ValueError(f"Unknown norm_type: {norm_type}")
        
    return jnp.where(v < 5.0, v, 5.0 + jnp.log1p(v - 5.0))


def compute_features_and_loss_jax(
    eeg_trace,
    spike_counts_I,
    spike_counts_C,
    chunk_spike_counts,
    Npy,
    Ninh,
    Ntc,
    Nre,
    slow_sos_200,
    fast_sos_200,
    duration_I_s=2.5,
    duration_C_s=2.5,
    i_start_idx=1500,
    i_end_idx=2000,
    c_start_idx=4000,
    c_end_idx=4500,
    fs_eeg=200.0,
):
    """
    Single unified JIT-compatible differentiable feature and loss evaluator in JAX.
    Evaluates:
    1. Point spike rate targets against ORIGINAL_MODEL_REF_RATES for PY, IN, TC, RE (L1 + L2 guardrail).
    2. State-specific fast/slow spectral ratios in I and C windows (LOG norm).
    3. Absolute slow-wave EEG RMS amplitudes in I and C windows (LOG norm).
    4. Inter-state slow-wave EEG amplitude ratio RMS_slow_I_C (LOG norm).
    5. Whole-simulation state C occupancy fraction and state transitions (LIN norm).
    """
    # 1. Firing rates (Hz)
    r_py_I = spike_counts_I[0] / (float(Npy) * duration_I_s)
    r_in_I = spike_counts_I[1] / (float(Ninh) * duration_I_s)
    r_tc_I = spike_counts_I[2] / (float(Ntc) * duration_I_s)
    r_re_I = spike_counts_I[3] / (float(Nre) * duration_I_s)

    r_py_C = spike_counts_C[0] / (float(Npy) * duration_C_s)
    r_in_C = spike_counts_C[1] / (float(Ninh) * duration_C_s)
    r_tc_C = spike_counts_C[2] / (float(Ntc) * duration_C_s)
    r_re_C = spike_counts_C[3] / (float(Nre) * duration_C_s)

    t_py_I, t_in_I, t_tc_I, t_re_I = (
        ORIGINAL_MODEL_REF_RATES['PY_I'],
        ORIGINAL_MODEL_REF_RATES['IN_I'],
        ORIGINAL_MODEL_REF_RATES['TC_I'],
        ORIGINAL_MODEL_REF_RATES['RE_I'],
    )
    t_py_C, t_in_C, t_tc_C, t_re_C = (
        ORIGINAL_MODEL_REF_RATES['PY_C'],
        ORIGINAL_MODEL_REF_RATES['IN_C'],
        ORIGINAL_MODEL_REF_RATES['TC_C'],
        ORIGINAL_MODEL_REF_RATES['RE_C'],
    )

    # 2. Relative spike rate errors (L1 errors)
    err_py_I = jnp.abs(r_py_I - t_py_I) / t_py_I
    err_in_I = jnp.abs(r_in_I - t_in_I) / t_in_I
    err_tc_I = jnp.abs(r_tc_I - t_tc_I) / t_tc_I
    err_re_I = jnp.abs(r_re_I - t_re_I) / t_re_I

    err_py_C = jnp.abs(r_py_C - t_py_C) / t_py_C
    err_in_C = jnp.abs(r_in_C - t_in_C) / t_in_C
    err_tc_C = jnp.abs(r_tc_C - t_tc_C) / t_tc_C
    err_re_C = jnp.abs(r_re_C - t_re_C) / t_re_C

    loss_spikes_I = err_py_I + err_in_I + err_tc_I + err_re_I
    loss_spikes_C = err_py_C + err_in_C + err_tc_C + err_re_C

    loss_cells_quad = (
        err_py_I**2 + err_in_I**2 + err_tc_I**2 + err_re_I**2 +
        err_py_C**2 + err_in_C**2 + err_tc_C**2 + err_re_C**2
    )

    # 3. Filtered EEG slow/fast waves
    eeg_dm = eeg_trace - jnp.mean(eeg_trace)
    slow_wave = sosfiltfilt_jax(slow_sos_200, eeg_dm)
    fast_wave = sosfiltfilt_jax(fast_sos_200, eeg_dm)

    # Window extraction via dynamic slices
    len_I = i_end_idx - i_start_idx
    len_C = c_end_idx - c_start_idx

    slow_win_I = jax.lax.dynamic_slice(slow_wave, (i_start_idx,), (len_I,))
    fast_win_I = jax.lax.dynamic_slice(fast_wave, (i_start_idx,), (len_I,))
    slow_win_C = jax.lax.dynamic_slice(slow_wave, (c_start_idx,), (len_C,))
    fast_win_C = jax.lax.dynamic_slice(fast_wave, (c_start_idx,), (len_C,))

    # RMS and Ratios
    rms_slow_I = jnp.sqrt(jnp.mean(slow_win_I**2) + 1e-12)
    rms_fast_I = jnp.sqrt(jnp.mean(fast_win_I**2) + 1e-12)
    fast_slow_I = rms_fast_I / jnp.maximum(rms_slow_I, 1e-6)

    rms_slow_C = jnp.sqrt(jnp.mean(slow_win_C**2) + 1e-12)
    rms_fast_C = jnp.sqrt(jnp.mean(fast_win_C**2) + 1e-12)
    fast_slow_C = rms_fast_C / jnp.maximum(rms_slow_C, 1e-6)

    slow_I_slow_C = rms_slow_I / jnp.maximum(rms_slow_C, 1e-6)

    # 4. Whole-simulation state detection from TC chunk spikes (diagnostic only)
    tc_chunk_spikes = chunk_spike_counts[:, 2]
    _, c_fraction, n_transitions, _ = detect_states_from_chunks_jax(
        tc_chunk_spikes,
        chunk_duration_ms=5.0,
        window_size_ms=STATE_DETECTION_CONFIG['window_size_ms'],
        step_size_ms=STATE_DETECTION_CONFIG['step_size_ms'],
        gap_threshold_ms=STATE_DETECTION_CONFIG['gap_threshold_ms'],
        dwell_time_ms=STATE_DETECTION_CONFIG['dwell_time_ms'],
    )

    # 5. Violations
    v_RMS_fast_slow_I = compute_violation_jax(
        fast_slow_I, OPTIMIZATION_FEATURES['RMS_fast_slow']['norm'], band=OPTIMIZATION_FEATURES['RMS_fast_slow']['I_band']
    )
    v_RMS_fast_slow_C = compute_violation_jax(
        fast_slow_C, OPTIMIZATION_FEATURES['RMS_fast_slow']['norm'], band=OPTIMIZATION_FEATURES['RMS_fast_slow']['C_band']
    )
    v_RMS_slow_I = compute_violation_jax(
        rms_slow_I, OPTIMIZATION_FEATURES['RMS_slow_I']['norm'], band=OPTIMIZATION_FEATURES['RMS_slow_I']['band']
    )
    v_RMS_slow_C = compute_violation_jax(
        rms_slow_C, OPTIMIZATION_FEATURES['RMS_slow_C']['norm'], band=OPTIMIZATION_FEATURES['RMS_slow_C']['band']
    )
    v_RMS_slow_I_C = compute_violation_jax(
        slow_I_slow_C, OPTIMIZATION_FEATURES['RMS_slow_I_C']['norm'], band=OPTIMIZATION_FEATURES['RMS_slow_I_C']['band']
    )
    v_state_C_fraction = compute_violation_jax(
        c_fraction, VALIDATION_FEATURES['state_C_fraction']['norm'], band=VALIDATION_FEATURES['state_C_fraction']['band']
    )
    v_n_transitions = compute_violation_jax(
        n_transitions, VALIDATION_FEATURES['n_transitions']['norm'], band=VALIDATION_FEATURES['n_transitions']['band']
    )

    # 6. Total Loss (state detection is diagnostic-only and excluded from training loss)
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

    all_violations = jnp.array([
        err_py_I, err_in_I, err_tc_I, err_re_I,
        err_py_C, err_in_C, err_tc_C, err_re_C,
        v_RMS_fast_slow_I, v_RMS_fast_slow_C,
        v_RMS_slow_I, v_RMS_slow_C,
        v_RMS_slow_I_C,
    ])
    max_v = jnp.max(all_violations)

    info = {
        'total_loss': total_loss,
        'fitness': total_loss,
        'max_v': max_v,

        'loss_spikes_I': loss_spikes_I,
        'loss_spikes_C': loss_spikes_C,
        'loss_cells_quad': loss_cells_quad,

        'r_py_I': r_py_I, 'r_in_I': r_in_I, 'r_tc_I': r_tc_I, 'r_re_I': r_re_I,
        'r_py_C': r_py_C, 'r_in_C': r_in_C, 'r_tc_C': r_tc_C, 'r_re_C': r_re_C,

        'err_py_I': err_py_I, 'err_in_I': err_in_I, 'err_tc_I': err_tc_I, 'err_re_I': err_re_I,
        'err_py_C': err_py_C, 'err_in_C': err_in_C, 'err_tc_C': err_tc_C, 'err_re_C': err_re_C,

        'rms_slow_I': rms_slow_I, 'rms_fast_I': rms_fast_I, 'fast_slow_I': fast_slow_I,
        'rms_slow_C': rms_slow_C, 'rms_fast_C': rms_fast_C, 'fast_slow_C': fast_slow_C,
        'slow_I_slow_C': slow_I_slow_C,

        'v_RMS_fast_slow_I': v_RMS_fast_slow_I,
        'v_RMS_fast_slow_C': v_RMS_fast_slow_C,
        'v_RMS_slow_I': v_RMS_slow_I,
        'v_RMS_slow_C': v_RMS_slow_C,
        'v_RMS_slow_I_C': v_RMS_slow_I_C,

        'c_fraction': c_fraction,
        'n_transitions': n_transitions,
        'v_state_C_fraction': v_state_C_fraction,
        'v_n_transitions': v_n_transitions,
    }

    return total_loss, info
