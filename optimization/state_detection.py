"""
State detection module for Thalamocortical Propofol Model.

Implements TC spike gap-based I/C state scoring and minimum dwell-time debounce filtering
in both pure JAX (JIT-compatible, vectorizable) and NumPy/SciPy (exact point-process spike arrays).

Scientific Basis (Soplata et al. 2023):
- I-state: Bursting TC cells with long inter-burst silence gaps (> 200 ms).
- C-state: Continuous/tonic TC spiking without prolonged silence (max gap <= 200 ms).
- Dwell time: 600 ms persistence filter to prevent spurious state flicker.
"""

import jax
import jax.numpy as jnp
import numpy as np


# ============================================================================
# 1. JAX IMPLEMENTATION (Chunk-based, differentiable / JIT-compatible)
# ============================================================================

def max_consecutive_run_jax(boolean_chunks):
    """
    Given a 1D boolean array (True = chunk satisfies condition, e.g. is_silent),
    returns the length of the LONGEST run of consecutive True values as a float32 scalar.
    Vectorized and safe under jax.jit / jax.vmap.
    """
    def step_fn(carry, x):
        current_run, max_run = carry
        current_run = jnp.where(x, current_run + 1.0, 0.0)
        max_run = jnp.maximum(max_run, current_run)
        return (current_run, max_run), None

    init_carry = (0.0, 0.0)
    (_, max_run), _ = jax.lax.scan(step_fn, init_carry, boolean_chunks.astype(jnp.bool_))
    return max_run


def apply_dwell_time_jax(raw_states, min_steps=3):
    """
    Applies minimum dwell time filter to a binary state sequence in JAX.
    Suppresses any transient state burst with duration < min_steps.
    Matches exact behavior of apply_dwell_time in tc_gap_scorer_fixed.py.
    """
    # Pass 1: Forward run lengths
    def fwd_step(carry, x):
        prev_val, curr_len = carry
        same = (x == prev_val)
        new_len = jnp.where(same, curr_len + 1.0, 1.0)
        return (x, new_len), (x, new_len)
        
    init_fwd = (raw_states[0], 1.0)
    _, (vals, fwd_lens) = jax.lax.scan(fwd_step, init_fwd, raw_states)
    
    # Pass 2: Backward propagation of total run length
    def bwd_step(carry, item):
        next_val, next_total_len = carry
        val, fwd_len = item
        same_as_next = (val == next_val)
        total_len = jnp.where(same_as_next, next_total_len, fwd_len)
        return (val, total_len), total_len
        
    init_bwd = (-1.0, 0.0)
    _, total_lens = jax.lax.scan(bwd_step, init_bwd, (vals, fwd_lens), reverse=True)
    
    # Filter: runs with total_len < min_steps are reverted
    filtered_states = jnp.where(total_lens >= min_steps, raw_states, 1.0 - raw_states)
    return filtered_states


def detect_states_from_chunks_jax(
    tc_chunk_spikes,
    chunk_duration_ms=5.0,
    window_size_ms=1500.0,
    step_size_ms=200.0,
    gap_threshold_ms=200.0,
    dwell_time_ms=600.0,
):
    """
    Detects I and C states from 1D TC chunk spike counts using sliding window max-gap analysis.
    
    Args:
        tc_chunk_spikes: 1D jnp.ndarray of TC spike counts per chunk (e.g. shape (6000,) for 30s at 5ms chunks).
        chunk_duration_ms: chunk duration in ms (5.0 ms).
        window_size_ms: sliding window size in ms (1500.0 ms = 300 chunks).
        step_size_ms: sliding step size in ms (200.0 ms = 40 chunks).
        gap_threshold_ms: max gap threshold in ms (200.0 ms = 40 silent chunks).
        dwell_time_ms: dwell time filter persistence in ms (600.0 ms).
        
    Returns:
        filtered_states: 1D array of filtered state labels (0.0 = I-state, 1.0 = C-state) for each sliding step.
        c_fraction: fraction of simulation in C-state [0.0, 1.0].
        n_transitions: number of confirmed state switches (I <-> C).
        window_centers_ms: array of center timestamps for each sliding window.
    """
    n_chunks = tc_chunk_spikes.shape[0]
    total_duration_ms = n_chunks * chunk_duration_ms
    
    chunks_per_window = int(window_size_ms / chunk_duration_ms)   # 300
    chunks_per_step   = int(step_size_ms / chunk_duration_ms)     # 40
    min_steps = int(np.ceil(dwell_time_ms / step_size_ms))         # 3
    
    n_steps = max(1, int(np.floor((total_duration_ms - window_size_ms + 1e-6) / step_size_ms)) + 1)
    
    def eval_window(i):
        start_chunk = i * chunks_per_step
        win_chunks = jax.lax.dynamic_slice(tc_chunk_spikes, (start_chunk,), (chunks_per_window,))
        is_silent = (win_chunks == 0)
        max_silent_run = max_consecutive_run_jax(is_silent)
        max_gap_ms = max_silent_run * chunk_duration_ms
        is_c = (max_gap_ms <= gap_threshold_ms).astype(jnp.float32)
        return is_c

    step_indices = jnp.arange(n_steps)
    raw_states = jax.vmap(eval_window)(step_indices)
    
    # Apply dwell time filter
    filtered_states = apply_dwell_time_jax(raw_states, min_steps=min_steps)
    
    # State occupancy and transition count
    c_fraction = jnp.mean(filtered_states)
    
    # Count transitions: sum of |state[t] - state[t-1]|
    transitions = jnp.abs(filtered_states[1:] - filtered_states[:-1])
    n_transitions = jnp.sum(transitions)
    
    window_centers_ms = step_indices * step_size_ms + (window_size_ms / 2.0)
    
    return filtered_states, c_fraction, n_transitions, window_centers_ms


# ============================================================================
# 2. NUMPY IMPLEMENTATION (Exact point-process spike arrays, matching tc_gap_scorer_fixed.py)
# ============================================================================

def apply_dwell_time_numpy(state_seq, step_size_ms=200.0, dwell_time_ms=600.0):
    """
    Applies minimum dwell time filter to a NumPy binary state sequence.
    Matches tc_gap_scorer_fixed.py exact behavior.
    """
    min_steps = int(np.ceil(dwell_time_ms / step_size_ms))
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


def detect_states_numpy(
    spike_times,
    spike_ids,
    Npy,
    Ninh,
    Ntc,
    duration_ms=30000.0,
    window_size_ms=1500.0,
    step_size_ms=200.0,
    gap_threshold_ms=200.0,
    dwell_time_ms=600.0,
):
    """
    Computes I/C state sequence from exact spike times & cell IDs using TC spike gap scoring.
    
    Returns:
        filtered_states: 1D np.ndarray of state labels (0 = I-state, 1 = C-state)
        c_fraction: float fraction of simulation in C-state
        n_transitions: int number of state switches
        window_centers_ms: 1D np.ndarray of window center timestamps
    """
    tc_start = Npy + Ninh
    tc_end   = Npy + Ninh + Ntc
    
    tc_mask = (spike_ids >= tc_start) & (spike_ids < tc_end)
    tc_spikes = np.sort(spike_times[tc_mask])
    
    n_steps = max(1, int(np.floor((duration_ms - window_size_ms + 1e-6) / step_size_ms)) + 1)
    window_starts = np.arange(n_steps, dtype=float) * step_size_ms
    
    raw_states = []
    window_centers = []
    
    for w_start in window_starts:
        w_end = w_start + window_size_ms
        window_centers.append(w_start + window_size_ms / 2.0)
        
        w_spikes = tc_spikes[(tc_spikes >= w_start) & (tc_spikes < w_end)]
        
        if len(w_spikes) == 0:
            max_gap = window_size_ms
        else:
            gaps = [w_spikes[0] - w_start]
            if len(w_spikes) > 1:
                gaps.extend(np.diff(w_spikes))
            gaps.append(w_end - w_spikes[-1])
            max_gap = np.max(gaps)
            
        is_c = (max_gap <= gap_threshold_ms)
        raw_states.append(is_c)
        
    raw_states = np.array(raw_states, dtype=int)
    window_centers = np.array(window_centers)
    
    filtered_states = apply_dwell_time_numpy(raw_states, step_size_ms=step_size_ms, dwell_time_ms=dwell_time_ms)
    c_fraction = float(np.mean(filtered_states))
    n_transitions = int(np.sum(np.abs(np.diff(filtered_states))))
    
    return filtered_states, c_fraction, n_transitions, window_centers
