"""
Unit test for state_detection.py.
Tests both JAX and NumPy state detection routines on synthetic spike trains.
"""
import os
os.environ.setdefault("JAX_PLATFORMS", "cpu")
import numpy as np
import jax
import jax.numpy as jnp
from state_detection import (
    apply_dwell_time_jax,
    apply_dwell_time_numpy,
    detect_states_from_chunks_jax,
    detect_states_numpy,
    max_consecutive_run_jax,
)


def test_dwell_time_debounce():
    print("Testing dwell time debounce...")
    # Synthetic states with a brief 2-step transient (should be reverted) and a 4-step real switch (should be accepted)
    # min_steps = 3
    raw = np.array([0, 0, 0, 1, 1, 0, 0, 0, 1, 1, 1, 1, 0, 0, 0], dtype=float)
    
    filt_np = apply_dwell_time_numpy(raw, step_size_ms=200.0, dwell_time_ms=600.0)
    filt_jax = apply_dwell_time_jax(jnp.array(raw), min_steps=3)
    
    np.testing.assert_array_equal(filt_np, filt_jax)
    # Check transient at idx 3,4 was suppressed
    assert filt_np[3] == 0.0 and filt_np[4] == 0.0
    # Check switch at idx 8..11 was accepted
    assert filt_np[10] == 1.0 and filt_np[11] == 1.0
    print("✓ Dwell time debounce test passed!")


def test_state_detection_synthetic():
    print("Testing state detection & NumPy/JAX parity on 30s synthetic pattern...")
    # 30s simulation = 6000 chunks (5ms each)
    n_chunks = 6000
    tc_chunks = np.zeros(n_chunks, dtype=np.float32)
    
    # First 12s (0..2400 chunks): I-state -> TC bursts every 1000ms (gap = 975ms > 200ms)
    for t_chunk in range(0, 2400, 200):
        tc_chunks[t_chunk:t_chunk+5] = 10.0
        
    # Next 18s (2400..6000 chunks): C-state -> TC tonic spikes every 20ms (gap = 20ms <= 200ms)
    for t_chunk in range(2400, 6000, 4):
        tc_chunks[t_chunk] = 1.0
        
    filtered_states, c_frac, n_trans, win_centers = detect_states_from_chunks_jax(
        jnp.array(tc_chunks),
        chunk_duration_ms=5.0,
        window_size_ms=1500.0,
        step_size_ms=200.0,
        gap_threshold_ms=200.0,
        dwell_time_ms=600.0,
    )
    
    assert len(filtered_states) == 143, f"Expected 143 windows for 30s, got {len(filtered_states)}"
    assert filtered_states[10] == 0.0, f"Expected I-state at early steps, got {filtered_states[10]}"
    assert filtered_states[-10] == 1.0, f"Expected C-state at late steps, got {filtered_states[-10]}"
    assert n_trans >= 1, f"Expected at least 1 state transition, got {n_trans}"
    assert 0.50 <= float(c_frac) <= 0.70, f"Expected C fraction ~0.6, got {c_frac}"
    
    print(f"  Detected C fraction: {c_frac:.2f}, transitions: {n_trans}, windows: {len(filtered_states)}")
    print("✓ Synthetic state detection test passed!")


def test_numpy_state_detection():
    print("Testing numpy state detection & parity with JAX at 30s...")
    # 100 PY, 20 IN, 20 TC, 20 RE. TC indices are 120..139.
    Npy, Ninh, Ntc, Nre = 100, 20, 20, 20
    
    # Generate synthetic spikes for TC matching 30s switching:
    # 0..12000 ms: burst every 1000 ms (at chunks multiples of 200 -> 1000ms)
    # 12000..30000 ms: tonic spikes every 20 ms
    spike_times = []
    spike_ids = []
    
    for t in range(0, 12000, 1000):
        for sub_t in range(0, 25, 5):
            spike_times.append(float(t + sub_t))
            spike_ids.append(125)
            
    for t in range(12000, 30000, 20):
        spike_times.append(float(t))
        spike_ids.append(125)
        
    spike_times = np.array(spike_times, dtype=float)
    spike_ids = np.array(spike_ids, dtype=int)
    
    filtered_states, c_frac, n_trans, win_centers = detect_states_numpy(
        spike_times, spike_ids, Npy, Ninh, Ntc,
        duration_ms=30000.0,
        window_size_ms=1500.0,
        step_size_ms=200.0,
        gap_threshold_ms=200.0,
        dwell_time_ms=600.0,
    )
    
    assert len(filtered_states) == 143, f"Expected 143 windows for 30s NumPy, got {len(filtered_states)}"
    assert filtered_states[10] == 0, f"Expected I-state at early steps, got {filtered_states[10]}"
    assert filtered_states[-10] == 1, f"Expected C-state at late steps, got {filtered_states[-10]}"
    assert n_trans >= 1, f"Expected at least 1 state transition, got {n_trans}"
    assert 0.50 <= float(c_frac) <= 0.70, f"Expected C fraction ~0.6, got {c_frac}"

    # Verify exact parity with JAX chunk detector on same spike timestamps
    tc_chunks = np.zeros(6000, dtype=np.float32)
    for t_spk in spike_times:
        tc_chunks[int(t_spk // 5.0)] += 1.0
    fs_jax, cf_jax, nt_jax, wc_jax = detect_states_from_chunks_jax(jnp.array(tc_chunks))
    np.testing.assert_array_equal(filtered_states, np.array(fs_jax, dtype=int))
    assert abs(c_frac - float(cf_jax)) < 1e-6
    assert n_trans == int(nt_jax)
    np.testing.assert_allclose(win_centers, np.array(wc_jax), atol=1e-6)

    print(f"  NumPy detected C fraction: {c_frac:.2f}, transitions: {n_trans}, windows: {len(filtered_states)} (exact JAX parity)")
    print("✓ NumPy state detection & parity test passed!")


if __name__ == '__main__':
    test_dwell_time_debounce()
    test_state_detection_synthetic()
    test_numpy_state_detection()
    print("\nALL STATE DETECTION UNIT TESTS PASSED!")
