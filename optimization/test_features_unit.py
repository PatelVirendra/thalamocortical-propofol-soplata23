import os
os.environ.setdefault("JAX_PLATFORMS", "cpu")
import sys
import numpy as np
import jax
import jax.numpy as jnp

sys.path.append(os.path.dirname(os.path.abspath(__file__)))

from optimization_targets import (
    ORIGINAL_MODEL_REF_RATES,
    PARAM_DEFAULTS,
    OPTIMIZATION_FEATURES,
)
from features_numpy import compute_features_and_loss_numpy
from features_jaxley import (
    butter_bandpass_coeffs_jax,
    compute_violation_jax,
    compute_features_and_loss_jax,
)
from state_detection import max_consecutive_run_jax

def test_unit_features():
    print("=" * 80)
    print("UNIT TESTING FEATURES_JAXLEY.PY (UNIFIED PIPELINE)")
    print("=" * 80)
    
    # 0. Test max_consecutive_run_jax
    arr1 = jnp.array([False, True, True, True, False, True, True, False])
    assert float(max_consecutive_run_jax(arr1)) == 3.0, f"Expected 3.0, got {max_consecutive_run_jax(arr1)}"
    
    arr2 = jnp.array([False, False, False])
    assert float(max_consecutive_run_jax(arr2)) == 0.0, f"Expected 0.0, got {max_consecutive_run_jax(arr2)}"
    
    arr3 = jnp.array([True, True, True, True])
    assert float(max_consecutive_run_jax(arr3)) == 4.0, f"Expected 4.0, got {max_consecutive_run_jax(arr3)}"
    
    print("  [✓] max_consecutive_run_jax tests PASSED.")
    
    # 1. Test compute_violation_jax
    v_lin_center = compute_violation_jax(jnp.array(4.5), 'LIN', band=[2.0, 7.0])
    assert float(v_lin_center) == 0.0, f"Expected 0.0 for center LIN, got {v_lin_center}"
    
    v_lin_in = compute_violation_jax(jnp.array(5.0), 'LIN', band=[2.0, 7.0])
    assert abs(float(v_lin_in) - 0.002) < 1e-5, f"Expected 0.002 for slightly off-center in-band LIN, got {v_lin_in}"
    
    v_lin_low = compute_violation_jax(jnp.array(1.0), 'LIN', band=[2.0, 7.0])
    assert abs(float(v_lin_low) - 0.45) < 1e-5, f"Expected 0.45 for low LIN, got {v_lin_low}"
    
    print("  [✓] Violation function tests PASSED.")
    
    # 2. Test synthetic 30s trace feature extraction & NumPy/JAX parity
    n_outer = 6000  # 30.0 s trace at 200 Hz (5 ms chunks)
    duration_ms = 30000.0
    rng = np.random.default_rng(42)
    
    # Generate synthetic EEG trace: 0.5 Hz slow + 12 Hz fast + noise
    time_ms = np.arange(n_outer, dtype=np.float64) * 5.0
    eeg_synthetic = (
        300.0 * np.sin(2 * np.pi * 0.5 * time_ms / 1000.0)
        + 30.0 * np.sin(2 * np.pi * 12.0 * time_ms / 1000.0)
        + rng.normal(0, 10, n_outer)
    )
    eeg_jax = jnp.asarray(eeg_synthetic, dtype=jnp.float32)
    
    # Build identical spike trains expressed both as point timestamps and 5ms chunk counts
    Npy, Ninh, Ntc, Nre = 100, 20, 20, 20
    spike_synthetic = np.zeros((n_outer, 4), dtype=np.int32)
    t_list, id_list = [], []

    def add_pop_spikes(chunk_slice, rate_hz, n_cells, cid_offset, pop_col, sparse_gate=False):
        c_indices = np.arange(*chunk_slice.indices(n_outer))
        counts = rng.poisson(rate_hz * n_cells * 0.005, len(c_indices))
        if sparse_gate:
            # Periodic silent gaps (>200ms) for I-state TC pattern
            counts[(c_indices % 100) >= 20] = 0
        for local_i, c_idx in enumerate(c_indices):
            cnt = int(counts[local_i])
            if cnt > 0:
                spike_synthetic[c_idx, pop_col] = cnt
                t_c = c_idx * 5.0 + 1.0
                for k_s in range(cnt):
                    t_list.append(t_c)
                    id_list.append(cid_offset + (k_s % n_cells))

    add_pop_spikes(slice(0, 3000), 6.32, Npy, 0, 0)
    add_pop_spikes(slice(3000, 6000), 7.46, Npy, 0, 0)
    add_pop_spikes(slice(0, 3000), 15.55, Ninh, Npy, 1)
    add_pop_spikes(slice(3000, 6000), 29.95, Ninh, Npy, 1)
    add_pop_spikes(slice(0, 3000), 3.23, Ntc, Npy + Ninh, 2, sparse_gate=True)
    add_pop_spikes(slice(3000, 6000), 16.22, Ntc, Npy + Ninh, 2)
    add_pop_spikes(slice(0, 3000), 23.01, Nre, Npy + Ninh + Ntc, 3)
    add_pop_spikes(slice(3000, 6000), 49.30, Nre, Npy + Ninh + Ntc, 3)

    spike_jax = jnp.asarray(spike_synthetic, dtype=jnp.float32)
    slow_sos_200 = butter_bandpass_coeffs_jax(0.1, 1.0, fs=200.0, order=2)
    fast_sos_200 = butter_bandpass_coeffs_jax(8.0, 20.0, fs=200.0, order=2)
    
    # I-window (7.5 - 10.0s = 500 chunks = 2.5s) and C-window (20.0 - 22.5s = 500 chunks = 2.5s)
    spikes_I = jnp.sum(spike_jax[1500:2000], axis=0)
    spikes_C = jnp.sum(spike_jax[4000:4500], axis=0)
    
    # Test compute_features_and_loss_jax
    jax_loss, info = compute_features_and_loss_jax(
        eeg_jax, spikes_I, spikes_C, spike_jax,
        Npy=Npy, Ninh=Ninh, Ntc=Ntc, Nre=Nre,
        slow_sos_200=slow_sos_200, fast_sos_200=fast_sos_200,
        duration_I_s=2.5, duration_C_s=2.5,
        i_start_idx=1500, i_end_idx=2000,
        c_start_idx=4000, c_end_idx=4500,
    )
    
    # Evaluate identical inputs through NumPy evaluator
    np_loss, np_info = compute_features_and_loss_numpy(
        {'tVec': np.array(t_list), 'idVec': np.array(id_list)},
        {'time': time_ms, 'signal': eeg_synthetic},
        Npy, Ninh, Ntc, Nre, duration_ms, params_log10=np.array(PARAM_DEFAULTS),
    )

    print(f"  Unified JAX Loss: {jax_loss:.6f}, NumPy Loss: {np_loss:.6f}")
    assert jnp.isfinite(jax_loss), f"Non-finite JAX loss: {jax_loss}"
    assert jax_loss > 0.0, "JAX loss must be positive"
    for k, v in info.items():
        assert jnp.isfinite(v), f"Non-finite value for {k}: {v}"

    # Verify NumPy/JAX numerical parity across all metrics
    for key in [
        'total_loss', 'max_v', 'r_py_I', 'r_in_I', 'r_tc_I', 'r_re_I',
        'r_py_C', 'r_in_C', 'r_tc_C', 'r_re_C',
        'rms_slow_I', 'rms_slow_C', 'fast_slow_I', 'fast_slow_C', 'slow_I_slow_C',
        'n_transitions',
    ]:
        jval = float(info[key])
        nval = float(np_info[key])
        rel_diff = abs(jval - nval) / max(abs(nval), 1.0)
        assert rel_diff < 1e-3, f"NumPy/JAX parity mismatch on {key}: jax={jval:.6f}, numpy={nval:.6f}"
    # 5ms chunk quantization on random Poisson gaps (~200ms) can shift at most 1 window (1/143)
    assert abs(float(info['c_fraction']) - float(np_info['c_fraction'])) <= (1.0 / 143.0 + 1e-6), (
        f"c_fraction parity mismatch: jax={float(info['c_fraction']):.6f}, numpy={float(np_info['c_fraction']):.6f}"
    )
        
    print("  [✓] Unified JAX feature extractor assertions & NumPy/JAX parity PASSED.")
    print("\n" + "=" * 80)
    print("ALL UNIT TESTS FOR FEATURES_JAXLEY.PY PASSED!")
    print("=" * 80)


if __name__ == '__main__':
    test_unit_features()
