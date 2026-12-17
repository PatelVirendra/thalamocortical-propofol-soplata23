import os
import sys

# Line-buffer stdout/stderr so `nohup ... > log` shows every iteration as it happens
# (redirected Python output is otherwise block-buffered and lags by hours here).
try:
    sys.stdout.reconfigure(line_buffering=True)
    sys.stderr.reconfigure(line_buffering=True)
except AttributeError:
    pass

# Configure JAX memory allocation: disable default greedy preallocation
os.environ["XLA_PYTHON_CLIENT_PREALLOCATE"] = "false"

import time
import math
import json
import pickle
import argparse
from functools import partial

# Ensure the parent directory and Jaxley-implementation are in path
sys.path.append(os.path.dirname(os.path.abspath(__file__)))
sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "Jaxley-implementation"))

import numpy as np
import jax
# Float32 globally
jax.config.update("jax_enable_x64", False)
import jax.numpy as jnp
import optax

import config_jaxley as cfg
from network_jaxley import build_network, _cell_area_cm2, _dend_area_cm2, _normalizing_factor
from run_simulation import set_initial_conditions, pregenerate_poisson_spikes

from optimization_targets import (
    PARAM_NAMES,
    NUM_PARAMS,
    FREE_PARAMS,
    FROZEN_PARAMS,
    FREE_PARAM_NAMES,
    FROZEN_PARAM_NAMES,
    PARAM_BOUNDS,
    PARAM_DEFAULTS,
    I_WIN_MS,
    C_WIN_MS,
    ORIGINAL_MODEL_REF_RATES,
    OPTIMIZATION_FEATURES,
)
from features_jaxley import (
    butter_bandpass_coeffs_jax,
    compute_features_and_loss_jax,
)
from features_numpy import (
    format_feature_report_numpy,
)

DTYPE = jnp.float32


# ============================================================================
# 1. PARAMETER TRANSFORMATIONS & UTILITIES
# ============================================================================
def transform_params(w, low_bounds, high_bounds):
    """Maps unconstrained real weights w to bounded log10 conductances via sigmoid."""
    return low_bounds + (high_bounds - low_bounds) * jax.nn.sigmoid(w)


def inverse_transform(bounded_vals, low_bounds, high_bounds):
    """Maps bounded log10 conductances to unconstrained real weights w via logit."""
    p = (bounded_vals - low_bounds) / (high_bounds - low_bounds)
    p = jnp.clip(p, 1e-6, 1.0 - 1e-6)
    return jnp.log(p / (1.0 - p))


# ============================================================================
# 2. STIMULUS PRE-GENERATION
# ============================================================================
def get_stimulus_drive_params(dt, Npy, Ninh, Ntc, Nre, include_thalamus, params, py_dend_area_cm2, tc_area_cm2, re_area_cm2):
    """Returns per-external-input IIR exponential decays and impulse weights (length n_ext)."""
    decays = [math.exp(-dt / cfg.tau_PYdr)] * Npy
    weights = [params['gext_PYdr'] * py_dend_area_cm2 * 1e6] * Npy
    if include_thalamus:
        decays.extend([math.exp(-dt / cfg.tau_TC)] * Ntc)
        weights.extend([params['gext_TC'] * tc_area_cm2 * 1e6] * Ntc)
        decays.extend([math.exp(-dt / cfg.tau_RE)] * Nre)
        weights.extend([params['gext_RE'] * re_area_cm2 * 1e6] * Nre)
    return jnp.asarray(decays, dtype=DTYPE), jnp.asarray(weights, dtype=DTYPE)


def pregenerate_stimulus_single_seed(duration_ms, dt, Npy, Ninh, Ntc, Nre, include_thalamus, seed, params=None, py_dend_area_cm2=None, tc_area_cm2=None, re_area_cm2=None, chunk_size_ms=5.0):
    """Pregenerates bit-packed Poisson spike masks per 5ms chunk (~53 MB for 30s vs 1.68 GB float32)."""
    n_steps = int(round(duration_ms / dt))
    chunk_steps = int(round(chunk_size_ms / dt))
    n_chunks = n_steps // chunk_steps
    total_chunked_steps = n_chunks * chunk_steps

    py_spikes = pregenerate_poisson_spikes(
        Npy, cfg.baseline_PYdr, duration_ms, seed, seed_offset=1, dt=dt, n_steps=n_steps
    )
    g_py = np.zeros((Npy, total_chunked_steps), dtype=np.uint8)
    for i in range(Npy):
        idx = py_spikes[i]
        idx = idx[idx < total_chunked_steps]
        g_py[i, idx] = 1

    if include_thalamus:
        tc_spikes = pregenerate_poisson_spikes(
            Ntc, cfg.baseline_TC, duration_ms, seed, seed_offset=2, dt=dt, n_steps=n_steps
        )
        re_spikes = pregenerate_poisson_spikes(
            Nre, cfg.baseline_RE, duration_ms, seed, seed_offset=3, dt=dt, n_steps=n_steps
        )
        g_tc = np.zeros((Ntc, total_chunked_steps), dtype=np.uint8)
        for i in range(Ntc):
            idx = tc_spikes[i]
            idx = idx[idx < total_chunked_steps]
            g_tc[i, idx] = 1

        g_re = np.zeros((Nre, total_chunked_steps), dtype=np.uint8)
        for i in range(Nre):
            idx = re_spikes[i]
            idx = idx[idx < total_chunked_steps]
            g_re[i, idx] = 1

        mask_all = np.vstack([g_py, g_tc, g_re]).T  # (total_chunked_steps, n_ext)
    else:
        mask_all = g_py.T

    n_ext = mask_all.shape[1]
    mask_chunks = mask_all.reshape(n_chunks, chunk_steps, n_ext)
    n_pack_bytes = (chunk_steps + 7) // 8
    pad_steps = n_pack_bytes * 8 - chunk_steps
    if pad_steps > 0:
        mask_chunks = np.pad(mask_chunks, ((0, 0), (0, pad_steps), (0, 0)), mode='constant', constant_values=0)

    packed_chunks = np.packbits(mask_chunks, axis=1, bitorder='little')
    return jnp.asarray(packed_chunks, dtype=jnp.uint8)


# ============================================================================
# 3. SIMULATION ENVIRONMENT BUILDER
# ============================================================================
def build_simulation_env(duration_ms=30000.0, is_small=False, seed=42):
    """Builds Jaxley network and extracts constant simulation tensors."""
    import jaxley as jx
    from jaxley.integrate import build_init_and_step_fn
    import gc

    if is_small:
        cfg.Npy, cfg.Ninh, cfg.Ntc, cfg.Nre, cfg.N = 10, 2, 2, 2, 16
    else:
        cfg.Npy, cfg.Ninh, cfg.Ntc, cfg.Nre, cfg.N = 100, 20, 20, 20, 160

    net, py_cells, in_cells, tc_cells, re_cells = build_network()
    Npy, Ninh, Ntc, Nre = len(py_cells), len(in_cells), len(tc_cells), len(re_cells)
    params_dict = cfg.current_state_params.copy()

    for i in range(Npy):
        net.cell(i).branch(1).comp(0).stimulate(np.zeros(1, dtype=np.float32))
    if params_dict['include_thalamus']:
        tc_start = Npy + Ninh
        re_start = Npy + Ninh + Ntc
        for k in range(Ntc):
            net.cell(tc_start + k).branch(0).comp(0).stimulate(np.zeros(1, dtype=np.float32))
        for m in range(Nre):
            net.cell(re_start + m).branch(0).comp(0).stimulate(np.zeros(1, dtype=np.float32))

    py_dend_area = _dend_area_cm2(py_cells[0])
    py_soma_area = _cell_area_cm2(py_cells[0])
    in_area      = _cell_area_cm2(in_cells[0])

    tc_area_cm2, re_area_cm2 = 0.0, 0.0
    if params_dict['include_thalamus']:
        tc_area_cm2 = (2 * math.pi * float(tc_cells[0].branch(0).nodes["radius"].iloc[0]) * float(tc_cells[0].branch(0).nodes["length"].iloc[0]) * 1e-8)
        re_area_cm2 = (2 * math.pi * float(re_cells[0].branch(0).nodes["radius"].iloc[0]) * float(re_cells[0].branch(0).nodes["length"].iloc[0]) * 1e-8)

    _Radius = 10
    nf1  = _normalizing_factor(_Radius, Npy, Npy, remove_recurrent=True)
    nf3  = _normalizing_factor(_Radius, Npy, Ninh, remove_recurrent=False)
    nf5  = _normalizing_factor(_Radius, Ninh, Npy, remove_recurrent=False)
    nf11 = float(np.clip((2 * _Radius + 1) / (Npy / Ntc), 0, Ntc))
    nf12 = float(np.clip((2 * _Radius + 1) / (Ninh / Ntc), 0, Ntc))
    nf13 = float(np.clip((2 * _Radius + 1) / (Ntc / Npy), 0, Npy))
    nf14 = float(np.clip((2 * _Radius + 1) / (Nre / Npy), 0, Npy))

    set_initial_conditions(net, seed, Npy, Ninh, Ntc, Nre, params_dict)

    for i in range(Npy):
        net.cell(i).branch(0).comp(0).record("v")
        net.cell(i).branch(1).comp(0).record("v")
    for j in range(Ninh):
        net.cell(Npy + j).record("v")
    for k in range(Ntc):
        net.cell(Npy + Ninh + k).record("v")
    for m in range(Nre):
        net.cell(Npy + Ninh + Ntc + m).record("v")

    rec_df = net.recordings.reset_index()
    py_soma_cols, py_dend_cols, in_soma_cols, tc_soma_cols, re_soma_cols = [], [], [], [], []

    for r_idx, row in rec_df.iterrows():
        node_idx = int(row["rec_index"])
        node_info = net.nodes.loc[node_idx]
        cell_gid = int(node_info["global_cell_index"])
        branch_idx = int(node_info["local_branch_index"])

        if cell_gid < Npy:
            if branch_idx == 0: py_soma_cols.append(r_idx)
            elif branch_idx == 1: py_dend_cols.append(r_idx)
        elif cell_gid < Npy + Ninh: in_soma_cols.append(r_idx)
        elif cell_gid < Npy + Ninh + Ntc: tc_soma_cols.append(r_idx)
        else: re_soma_cols.append(r_idx)

    py_soma_cols = np.array(py_soma_cols, dtype=np.int32)
    py_dend_cols = np.array(py_dend_cols, dtype=np.int32)
    in_soma_cols = np.array(in_soma_cols, dtype=np.int32)
    tc_soma_cols = np.array(tc_soma_cols, dtype=np.int32)
    re_soma_cols = np.array(re_soma_cols, dtype=np.int32)

    net.to_jax()
    init_fn, step_fn = build_init_and_step_fn(net, solver="bwd_euler")
    initial_states, base_params = init_fn([])

    rec_inds_jax = jnp.asarray(net.recordings.rec_index.to_numpy())
    external_inds = net.external_inds.copy()

    del net, py_cells, in_cells, tc_cells, re_cells
    gc.collect()

    from network_jaxley import netcon_nearest_neighbors
    n_PY_PY = int(netcon_nearest_neighbors(2*_Radius, Npy, Npy, True).sum())
    n_PY_IN = int(netcon_nearest_neighbors(2*_Radius, Npy, Ninh, False).sum())
    n_IN_PY = int(netcon_nearest_neighbors(2*_Radius, Ninh, Npy, False).sum())
    n_IN_IN = int(netcon_nearest_neighbors(2*_Radius, Ninh, Ninh, True).sum())
    n_TC_RE = Ntc * Nre
    n_TC_PY = int(netcon_nearest_neighbors(2*_Radius, Ntc, Npy, False).sum())
    n_TC_IN = int(netcon_nearest_neighbors(2*_Radius, Ntc, Ninh, False).sum())
    n_PY_TC = int(netcon_nearest_neighbors(2*_Radius, Npy, Ntc, False).sum())
    n_PY_RE = int(netcon_nearest_neighbors(2*_Radius, Npy, Nre, False).sum())
    n_RE_RE = Nre * Nre
    n_RE_TC = Nre * Ntc

    soma_comp_inds = jnp.concatenate([
        rec_inds_jax[py_soma_cols],
        rec_inds_jax[in_soma_cols],
        rec_inds_jax[tc_soma_cols],
        rec_inds_jax[re_soma_cols]
    ])
    py_dend_comp_inds = rec_inds_jax[py_dend_cols]

    soma_thresholds = jnp.concatenate([
        jnp.full(len(py_soma_cols), -25.0, dtype=DTYPE),
        jnp.full(len(in_soma_cols), -25.0, dtype=DTYPE),
        jnp.full(len(tc_soma_cols), -15.0, dtype=DTYPE),
        jnp.full(len(re_soma_cols), -25.0, dtype=DTYPE),
    ])

    dt = cfg.time_step

    return {
        'initial_states': initial_states,
        'base_params': base_params,
        'step_fn': step_fn,
        'external_inds': external_inds,
        'soma_comp_inds': soma_comp_inds,
        'py_dend_comp_inds': py_dend_comp_inds,
        'soma_thresholds': soma_thresholds,
        'py_soma_cols': py_soma_cols,
        'py_dend_cols': py_dend_cols,
        'in_soma_cols': in_soma_cols,
        'tc_soma_cols': tc_soma_cols,
        're_soma_cols': re_soma_cols,
        'dt': dt,
        'params_dict': params_dict,
        'py_dend_area': py_dend_area,
        'tc_area_cm2': tc_area_cm2,
        're_area_cm2': re_area_cm2,
        'areas_and_nfs': (py_dend_area, py_soma_area, in_area, tc_area_cm2, re_area_cm2,
                          nf1, nf3, nf5, nf11, nf12, nf13, nf14),
        'n_PY_PY': n_PY_PY, 'n_PY_IN': n_PY_IN, 'n_IN_PY': n_IN_PY, 'n_IN_IN': n_IN_IN,
        'n_TC_RE': n_TC_RE, 'n_TC_PY': n_TC_PY, 'n_TC_IN': n_TC_IN, 'n_PY_TC': n_PY_TC, 'n_PY_RE': n_PY_RE,
        'n_RE_RE': n_RE_RE, 'n_RE_TC': n_RE_TC,
    }


# ============================================================================
# 4. DIFFERENTIABLE SIMULATION & LOSS GRAPH
# ============================================================================
def _effective_tbptt_chunks(n_win_chunks, requested):
    """Largest divisor of n_win_chunks that is <= requested (so windows split into equal TBPTT blocks)."""
    requested = max(1, min(int(requested), int(n_win_chunks)))
    for k in range(requested, 0, -1):
        if n_win_chunks % k == 0:
            return k
    return 1


def build_differentiable_sim_loss_fn(env, sigma=0.10, tbptt_chunks=1):
    """
    tbptt_chunks: truncated-BPTT horizon in 5 ms chunks inside each differentiable window.
      1   -> gradients cut at every 5 ms chunk boundary (original behaviour).
      K   -> gradients flow through K consecutive chunks (K*5 ms) before being cut.
      500 -> gradients flow through the whole 2.5 s window.
    VRAM: chunk-input carries (~0.25 MB each for the full network) are stored by the checkpointed
    scan regardless of K, so increasing K adds only one state-sized cotangent carry.

    Constructs a differentiable simulation step and loss function with 6 GB VRAM optimizations:
    - Partitioned scan architecture over 30.0s:
      * Phase 1: 0 -> 7.5s (forward-only, records stop-gradient EEG & TC spikes)
      * Phase 2: 7.5 -> 10.0s (differentiable I-state window, 2-level nested @jax.checkpoint)
      * Phase 3: 10.0 -> 20.0s (forward-only, records stop-gradient EEG & TC spikes)
      * Phase 4: 20.0 -> 22.5s (differentiable C-state window, 2-level nested @jax.checkpoint)
      * Phase 5: 22.5 -> 30.0s (forward-only remainder, records stop-gradient EEG & TC spikes)
    - Reconstructs exact continuous 30s EEG (6000 samples @ 200 Hz) from all 5 phases.
    - Unpacks bit-packed Poisson spike masks on-the-fly with in-scan exponential decay.
    """
    dt = env['dt']
    step_fn = env['step_fn']
    bp = env['base_params']
    external_inds = env['external_inds']
    soma_comp_inds = env['soma_comp_inds']
    py_dend_comp_inds = env['py_dend_comp_inds']
    soma_thresholds = env['soma_thresholds']

    (py_dend_area, py_soma_area, in_area, tc_area, re_area,
     nf1, nf3, nf5, nf11, nf12, nf13, nf14) = env['areas_and_nfs']

    Npy = len(env['py_soma_cols'])
    Ninh = len(env['in_soma_cols'])
    Ntc = len(env['tc_soma_cols'])
    Nre = len(env['re_soma_cols'])

    chunk_size_ms = 5.0
    chunk_steps = int(round(chunk_size_ms / dt))
    subchunk_steps = 50 if chunk_steps % 50 == 0 else chunk_steps
    n_subchunks = chunk_steps // subchunk_steps
    bits_u8 = jnp.arange(8, dtype=jnp.uint8)[None, :, None]

    stim_decays, stim_weights = get_stimulus_drive_params(
        dt, Npy, Ninh, Ntc, Nre, True,
        env['params_dict'], py_dend_area, tc_area, re_area
    )
    n_ext = int(stim_decays.shape[0])

    slow_sos_200 = butter_bandpass_coeffs_jax(0.1, 1.0, fs=200.0, order=2)
    fast_sos_200 = butter_bandpass_coeffs_jax(8.0, 20.0, fs=200.0, order=2)

    low_bounds = jnp.array(PARAM_BOUNDS[:, 0], dtype=DTYPE)
    high_bounds = jnp.array(PARAM_BOUNDS[:, 1], dtype=DTYPE)
    ref_defaults_jax = jnp.array(PARAM_DEFAULTS, dtype=DTYPE)

    frozen_mask = np.zeros(NUM_PARAMS, dtype=bool)
    frozen_mask[FROZEN_PARAMS] = True
    frozen_mask_jax = jnp.array(frozen_mask)

    def unpack_chunk_mask(chunk_packed):
        bits = (chunk_packed[:, None, :] >> bits_u8) & jnp.uint8(1)
        return bits.reshape(-1, n_ext)[:chunk_steps]

    def sim_loss_fn(w, stim_packed_single):
        n_chunks = stim_packed_single.shape[0]
        duration_ms = n_chunks * chunk_size_ms
        if duration_ms < 23000.0:
            scale = duration_ms / 30000.0
            i_start_ms = round(I_WIN_MS[0] * scale / 5.0) * 5.0
            i_end_ms   = round(I_WIN_MS[1] * scale / 5.0) * 5.0
            c_start_ms = round(C_WIN_MS[0] * scale / 5.0) * 5.0
            c_end_ms   = round(C_WIN_MS[1] * scale / 5.0) * 5.0
        else:
            i_start_ms, i_end_ms = I_WIN_MS[0], min(I_WIN_MS[1], duration_ms)
            c_start_ms, c_end_ms = C_WIN_MS[0], min(C_WIN_MS[1], duration_ms)

        duration_I_s = max(1e-6, (i_end_ms - i_start_ms) / 1000.0)
        duration_C_s = max(1e-6, (c_end_ms - c_start_ms) / 1000.0)

        raw_log10 = transform_params(w, low_bounds, high_bounds)
        params_log10 = jnp.where(frozen_mask_jax, jax.lax.stop_gradient(ref_defaults_jax), raw_log10)
        densities = 10 ** params_log10

        gS_PY_IN    = densities[0] * in_area * 1e6 / nf3
        gS_IN_PY    = densities[1] * py_soma_area * 1e6 / nf5
        gS_TC_IN    = densities[2] * in_area * 1e6 / nf12
        gS_TC_PY    = densities[3] * py_dend_area * 1e6 / nf11
        gS_PY_PY    = densities[4] * py_dend_area * 1e6 / nf1
        gS_PY_TC    = densities[5] * tc_area * 1e6 / nf13
        gS_PY_RE    = densities[6] * re_area * 1e6 / nf14
        gS_TC_RE    = densities[7] * re_area * 1e6 / float(Ntc)
        gS_RE_TC    = densities[8] * tc_area * 1e6 / float(Nre)
        gS_RE_RE    = densities[9] * re_area * 1e6 / float(Nre)

        new_AMPAD_gS = jnp.concatenate([
            jnp.full(env['n_PY_PY'], gS_PY_PY),
            jnp.full(env['n_PY_IN'], gS_PY_IN)
        ])
        new_GABAAD_gS = jnp.concatenate([
            jnp.full(env['n_IN_PY'], gS_IN_PY),
            bp['GABAAD_gS'][env['n_IN_PY']:]
        ])
        new_AMPA_gS = jnp.concatenate([
            jnp.full(env['n_TC_RE'], gS_TC_RE),
            jnp.full(env['n_TC_PY'], gS_TC_PY),
            jnp.full(env['n_TC_IN'], gS_TC_IN),
            jnp.full(env['n_PY_TC'], gS_PY_TC),
            jnp.full(env['n_PY_RE'], gS_PY_RE),
        ])
        new_GABAA_gS = jnp.concatenate([
            jnp.full(env['n_RE_RE'], gS_RE_RE),
            jnp.full(env['n_RE_TC'], gS_RE_TC),
        ])

        all_params = dict(bp)
        all_params['AMPAD_gS']  = new_AMPAD_gS
        all_params['GABAAD_gS'] = new_GABAAD_gS
        all_params['AMPA_gS']   = new_AMPA_gS
        all_params['GABAA_gS']  = new_GABAA_gS

        all_params_fwd = jax.tree_util.tree_map(jax.lax.stop_gradient, all_params)

        i_start_chunk = int(round(i_start_ms / chunk_size_ms))
        i_end_chunk   = int(round(i_end_ms / chunk_size_ms))
        c_start_chunk = int(round(c_start_ms / chunk_size_ms))
        c_end_chunk   = int(round(c_end_ms / chunk_size_ms))

        stim_phase1 = stim_packed_single[:i_start_chunk]
        stim_I_win  = stim_packed_single[i_start_chunk:i_end_chunk]
        stim_phase2 = stim_packed_single[i_end_chunk:c_start_chunk]
        stim_C_win  = stim_packed_single[c_start_chunk:c_end_chunk]
        stim_phase3 = stim_packed_single[c_end_chunk:]

        # 1. Forward chunk step: detaches state, accumulates discrete TC spikes and stop-grad EEG
        def run_fwd_chunk(carry, chunk_packed):
            carry_state, prev_v, carry_sz = carry
            carry_detached = jax.tree_util.tree_map(jax.lax.stop_gradient, carry_state)
            prev_v_detached = jax.lax.stop_gradient(prev_v)
            sz_detached = jax.lax.stop_gradient(carry_sz)
            chunk_mask = unpack_chunk_mask(chunk_packed)

            def body_fn(c, step_mask):
                s, p_v, s_z, tc_spk_acc, eeg_acc = c
                s_z_next = stim_decays * s_z + step_mask.astype(DTYPE) * stim_weights
                v_stim = s['v'][external_inds['i']]
                i_step = s_z_next * (0.0 - v_stim)
                ext_step = {"i": i_step}
                s = step_fn(s, all_params_fwd, ext_step, external_inds, dt)
                curr_v = s['v'][soma_comp_inds]
                is_disc = (curr_v >= soma_thresholds) & (p_v < soma_thresholds)
                tc_spk = is_disc[Npy+Ninh:Npy+Ninh+Ntc].sum()
                eeg_step = jnp.sum(s['v'][py_dend_comp_inds])
                return (s, curr_v, s_z_next, tc_spk_acc + tc_spk, eeg_acc + eeg_step), None

            init_c = (carry_detached, prev_v_detached, sz_detached, 0, jnp.float32(0.0))
            final_c, _ = jax.lax.scan(body_fn, init_c, chunk_mask)
            f_s, f_v, f_sz, f_tc_spk, f_eeg = final_c
            f_s_stopped = jax.tree_util.tree_map(jax.lax.stop_gradient, f_s)
            f_v_stopped = jax.lax.stop_gradient(f_v)
            f_sz_stopped = jax.lax.stop_gradient(f_sz)
            eeg_val = jax.lax.stop_gradient(f_eeg / chunk_steps)
            return (f_s_stopped, f_v_stopped, f_sz_stopped), (f_tc_spk, eeg_val)

        # 2. 2-level nested checkpointed differentiable chunk step (50-step subchunks -> ~10x less AD VRAM).
        #    The carry is NOT detached here: gradient truncation happens only at TBPTT block
        #    boundaries (see run_bwd_window), so gradients flow across tbptt_chunks * 5 ms.
        @jax.checkpoint
        def run_bwd_chunk(carry, chunk_packed):
            carry_state, prev_v, carry_sz = carry
            carry_detached = carry_state
            prev_v_detached = prev_v
            sz_detached = jax.lax.stop_gradient(carry_sz)
            chunk_mask = unpack_chunk_mask(chunk_packed)
            subchunk_masks = chunk_mask.reshape(n_subchunks, subchunk_steps, n_ext)

            @jax.checkpoint
            def run_bwd_subchunk(sub_carry, sub_mask):
                def body_fn(c, step_mask):
                    state, p_v, s_z, eeg_acc, spk_soft_acc, spk_disc_acc = c
                    s_z_next = jax.lax.stop_gradient(stim_decays * s_z + step_mask.astype(DTYPE) * stim_weights)
                    v_stim = state['v'][external_inds['i']]
                    i_step = s_z_next * (0.0 - v_stim)
                    ext_step = {"i": i_step}
                    state = step_fn(state, all_params, ext_step, external_inds, dt)
                    curr_v = state['v'][soma_comp_inds]

                    p_above = jax.nn.sigmoid((curr_v - soma_thresholds) / sigma)
                    p_below = jax.nn.sigmoid((soma_thresholds - p_v) / sigma)
                    soft_cross = p_above * p_below

                    spk_py_s = soft_cross[:Npy].sum()
                    spk_in_s = soft_cross[Npy:Npy+Ninh].sum()
                    spk_tc_s = soft_cross[Npy+Ninh:Npy+Ninh+Ntc].sum()
                    spk_re_s = soft_cross[Npy+Ninh+Ntc:].sum()
                    spk_soft_vec = jnp.array([spk_py_s, spk_in_s, spk_tc_s, spk_re_s], dtype=DTYPE)

                    is_disc = (curr_v >= soma_thresholds) & (p_v < soma_thresholds)
                    is_disc_f = jax.lax.stop_gradient(is_disc.astype(DTYPE))
                    spk_py_d = is_disc_f[:Npy].sum()
                    spk_in_d = is_disc_f[Npy:Npy+Ninh].sum()
                    spk_tc_d = is_disc_f[Npy+Ninh:Npy+Ninh+Ntc].sum()
                    spk_re_d = is_disc_f[Npy+Ninh+Ntc:].sum()
                    spk_disc_vec = jnp.array([spk_py_d, spk_in_d, spk_tc_d, spk_re_d], dtype=DTYPE)

                    eeg_step = jnp.sum(state['v'][py_dend_comp_inds])
                    return (state, curr_v, s_z_next, eeg_acc + eeg_step, spk_soft_acc + spk_soft_vec, spk_disc_acc + spk_disc_vec), None

                final_sub, _ = jax.lax.scan(body_fn, sub_carry, sub_mask)
                return final_sub, None

            init_c = (carry_detached, prev_v_detached, sz_detached, 0.0, jnp.zeros(4, dtype=DTYPE), jnp.zeros(4, dtype=DTYPE))
            final_c, _ = jax.lax.scan(run_bwd_subchunk, init_c, subchunk_masks)
            f_state, f_v, f_sz, f_eeg, f_spk_s, f_spk_d = final_c
            eeg_val = f_eeg / chunk_steps
            return (f_state, f_v, jax.lax.stop_gradient(f_sz)), (eeg_val, f_spk_s, f_spk_d)

        # Truncated BPTT over a differentiable window: split the window's chunks into blocks of
        # K chunks; detach the carry only at block boundaries.
        def run_bwd_window(carry, stim_win):
            n_win = int(stim_win.shape[0])
            K = _effective_tbptt_chunks(n_win, tbptt_chunks)
            n_blocks = n_win // K
            print(f"  [TBPTT] window of {n_win} chunks -> {n_blocks} block(s) of {K} chunk(s) = {K * chunk_size_ms:.0f} ms gradient horizon")
            stim_blocks = stim_win.reshape((n_blocks, K) + tuple(stim_win.shape[1:]))

            def run_block(blk_carry, blk_stim):
                blk_carry = jax.tree_util.tree_map(jax.lax.stop_gradient, blk_carry)
                return jax.lax.scan(run_bwd_chunk, blk_carry, blk_stim)

            final_carry, (eeg_b, spk_s_b, spk_d_b) = jax.lax.scan(run_block, carry, stim_blocks)
            return final_carry, (eeg_b.reshape(n_win), spk_s_b.reshape(n_win, 4), spk_d_b.reshape(n_win, 4))

        # Step 1: Forward 0 -> 7.5s (warmup to I-state)
        init_v0 = env['initial_states']['v'][soma_comp_inds]
        init_sz0 = jnp.zeros(n_ext, dtype=DTYPE)
        (state_I_init, v_I_init, sz_I_init), (tc_p1, eeg_p1) = jax.lax.scan(
            run_fwd_chunk, (env['initial_states'], init_v0, init_sz0), stim_phase1
        )

        # Step 2: Differentiable I-state window (7.5 -> 10.0s)
        (state_I_end, v_I_end, sz_I_end), (eeg_I_chunks, spk_I_soft_chunks, spk_I_disc_chunks) = run_bwd_window(
            (state_I_init, v_I_init, sz_I_init), stim_I_win
        )
        soft_spikes_I = jnp.sum(spk_I_soft_chunks, axis=0)
        disc_spikes_I = jnp.sum(spk_I_disc_chunks, axis=0)
        tc_p2 = spk_I_disc_chunks[:, 2]

        # Step 3: Forward 10.0 -> 20.0s (washout to C-state)
        (state_C_init, v_C_init, sz_C_init), (tc_p3, eeg_p2) = jax.lax.scan(
            run_fwd_chunk, (state_I_end, v_I_end, sz_I_end), stim_phase2
        )

        # Step 4: Differentiable C-state window (20.0 -> 22.5s)
        (state_C_end, v_C_end, sz_C_end), (eeg_C_chunks, spk_C_soft_chunks, spk_C_disc_chunks) = run_bwd_window(
            (state_C_init, v_C_init, sz_C_init), stim_C_win
        )
        soft_spikes_C = jnp.sum(spk_C_soft_chunks, axis=0)
        disc_spikes_C = jnp.sum(spk_C_disc_chunks, axis=0)
        tc_p4 = spk_C_disc_chunks[:, 2]

        # Step 5: Forward 22.5 -> 30.0s (remainder)
        if len(stim_phase3) > 0:
            (_, _, _), (tc_p5, eeg_p3) = jax.lax.scan(
                run_fwd_chunk, (state_C_end, v_C_end, sz_C_end), stim_phase3
            )
        else:
            tc_p5 = jnp.zeros(0, dtype=DTYPE)
            eeg_p3 = jnp.zeros(0, dtype=DTYPE)

        all_tc_chunks = jnp.concatenate([tc_p1, tc_p2, tc_p3, tc_p4, tc_p5])
        all_chunk_spikes = jnp.zeros((n_chunks, 4), dtype=DTYPE).at[:, 2].set(all_tc_chunks)

        # Continuous 30.0s EEG trace stitched across all 5 phases (no 10s->20s discontinuity)
        eeg_trace = jnp.concatenate([eeg_p1, eeg_I_chunks, eeg_p2, eeg_C_chunks, eeg_p3])

        total_loss, info = compute_features_and_loss_jax(
            eeg_trace,
            soft_spikes_I, soft_spikes_C,
            all_chunk_spikes,
            Npy, Ninh, Ntc, Nre,
            slow_sos_200, fast_sos_200,
            duration_I_s=duration_I_s, duration_C_s=duration_C_s,
            i_start_idx=i_start_chunk, i_end_idx=i_end_chunk,
            c_start_idx=c_start_chunk, c_end_idx=c_end_chunk,
            fs_eeg=200.0,
        )

        info['r_py_I_disc'] = disc_spikes_I[0] / (Npy * duration_I_s)
        info['r_in_I_disc'] = disc_spikes_I[1] / (Ninh * duration_I_s)
        info['r_tc_I_disc'] = disc_spikes_I[2] / (Ntc * duration_I_s)
        info['r_re_I_disc'] = disc_spikes_I[3] / (Nre * duration_I_s)

        info['r_py_C_disc'] = disc_spikes_C[0] / (Npy * duration_C_s)
        info['r_in_C_disc'] = disc_spikes_C[1] / (Ninh * duration_C_s)
        info['r_tc_C_disc'] = disc_spikes_C[2] / (Ntc * duration_C_s)
        info['r_re_C_disc'] = disc_spikes_C[3] / (Nre * duration_C_s)

        info['params_log10'] = params_log10

        return total_loss, info

    return sim_loss_fn


# ============================================================================
# 5. MONTE CARLO INITIAL CANDIDATE SEARCH (FOR RANDOM INIT)
# ============================================================================
def run_monte_carlo_candidate_search(env, num_candidates=50, seed=42, duration_ms=30000.0):
    """
    Monte Carlo candidate search across forward pass only (no backprop graph).
    Samples the 5 free parameters across their bounds while holding 5 thalamic params at defaults.
    """
    print("=" * 80)
    print(f"MONTE CARLO CANDIDATE SEARCH ({num_candidates} candidates, seed={seed})")
    print("=" * 80)

    ref_defaults = PARAM_DEFAULTS.copy()
    rng = np.random.default_rng(seed)
    candidates_log10 = np.tile(ref_defaults, (num_candidates, 1))

    for i in range(num_candidates):
        for p in FREE_PARAMS:
            candidates_log10[i, p] = rng.uniform(PARAM_BOUNDS[p, 0], PARAM_BOUNDS[p, 1])

    low_bounds = jnp.array(PARAM_BOUNDS[:, 0], dtype=DTYPE)
    high_bounds = jnp.array(PARAM_BOUNDS[:, 1], dtype=DTYPE)
    candidates_w = jax.vmap(partial(inverse_transform, low_bounds=low_bounds, high_bounds=high_bounds))(jnp.array(candidates_log10, dtype=DTYPE))

    dt = env['dt']
    stimulus = pregenerate_stimulus_single_seed(
        duration_ms, dt, len(env['py_soma_cols']), len(env['in_soma_cols']),
        len(env['tc_soma_cols']), len(env['re_soma_cols']), True, seed,
        env['params_dict'], env['py_dend_area'], env['tc_area_cm2'], env['re_area_cm2']
    )

    sim_loss_fn = build_differentiable_sim_loss_fn(env, sigma=0.10)
    forward_eval_batch = jax.jit(jax.vmap(sim_loss_fn, in_axes=(0, None)))

    print(f"Simulating and evaluating {num_candidates} forward candidate trajectories in parallel...")
    t0 = time.time()
    losses, infos = forward_eval_batch(candidates_w, stimulus)
    losses.block_until_ready()
    t_eval = time.time() - t0
    print(f"Candidate search completed in {t_eval:.2f}s.")

    losses_np = np.array(losses)
    valid_idx = np.where(np.isfinite(losses_np))[0]
    if len(valid_idx) == 0:
        print("[Warning] No finite candidate found in Monte Carlo init. Falling back to default parameters.")
        best_w = inverse_transform(jnp.array(ref_defaults, dtype=DTYPE), low_bounds, high_bounds)
        return best_w, float('inf')

    best_cand_idx = valid_idx[np.argmin(losses_np[valid_idx])]
    best_loss = float(losses_np[best_cand_idx])
    best_w = candidates_w[best_cand_idx]

    print(f"Best Initial Candidate #{best_cand_idx}: Loss = {best_loss:.4f}")
    best_params_log10 = np.array(infos['params_log10'][best_cand_idx])
    for p in range(NUM_PARAMS):
        state = "FREE" if p in FREE_PARAMS else "FROZEN"
        print(f"  [{p}] {PARAM_NAMES[p]:<16} = {best_params_log10[p]:.4f} (lin: {10**best_params_log10[p]:.4e}) [{state}]")
    print("=" * 80 + "\n")

    return best_w, best_loss


# ============================================================================
# 6. DETAILED REPORT GENERATION
# ============================================================================
def generate_detailed_report(raw_loss, max_v, ind_params, info_dict, grad_norms=None, lr=None):
    """
    Formats and returns detailed diagnostic report matching GA output standard with gradient norms.
    """
    lr_str = f" | LR: {lr:.6f}" if lr is not None else ""
    free_set = set(FREE_PARAMS)

    lines = []
    lines.append("=" * 88)
    lines.append("DETAILED FEATURE & PARAMETER REPORT (Jaxley GD Evaluator)")
    lines.append(f"Total Loss: {raw_loss:.6f} | Max Violation (max_v): {max_v:.4f}{lr_str}")
    lines.append("=" * 88)

    # 1. PARAMETERS TABLE
    lines.append("\n--- PARAMETER VALUES & GRADIENTS ---")
    lines.append(f"{'Idx':<4} {'Parameter':<16} {'log10':<12} {'Linear (S/cm2)':<16} {'Default':<10} {'Grad Norm':<12} {'State':<8}")
    lines.append("-" * 88)

    param_list = []
    for j in range(NUM_PARAMS):
        val_log = float(ind_params[j])
        val_lin = float(10 ** val_log)
        default_val = float(PARAM_DEFAULTS[j])
        state = "FREE" if j in free_set else "FROZEN"
        gn_str = f"{float(grad_norms[j]):.3e}" if grad_norms is not None else "N/A"
        lines.append(f"{j:<4} {PARAM_NAMES[j]:<16} {val_log:<12.6f} {val_lin:<16.4e} {default_val:<10.4f} {gn_str:<12} {state:<8}")
        param_list.append({
            'idx': j,
            'name': PARAM_NAMES[j],
            'log10': val_log,
            'linear': val_lin,
            'default_log10': default_val,
            'state': state
        })

    # Call NumPy report generator for tables 2-5 without duplicating the parameter table
    numpy_rep, _, feature_records = format_feature_report_numpy(info_dict, params_log10=ind_params, include_params=False)
    lines.append(numpy_rep)

    return "\n".join(lines), param_list, feature_records


# ============================================================================
# 7. MAIN OPTIMIZATION RUNNER
# ============================================================================
def run_optimization(args):
    max_iters = args.iterations
    duration_ms = args.duration if not args.small else 5000.0
    init_mode = args.init_mode

    out_dir = args.output if args.output else os.path.dirname(os.path.abspath(__file__))
    os.makedirs(out_dir, exist_ok=True)

    history_file = os.path.join(out_dir, "history_gd.pkl")
    archive_file = os.path.join(out_dir, "archive_gd.pkl")
    best_json_file = os.path.join(out_dir, "best_gd.json")
    detailed_report_path = os.path.join(out_dir, "detailed_report_gd.txt")
    csv_log_path = os.path.join(out_dir, "gd_log.csv")

    print("=" * 80)
    print("JAXLEY GD OPTIMIZATION — UNIFIED INHERENT PIPELINE")
    print(f"Max Iterations:            {max_iters}")
    print(f"Peak Learning Rate:        {args.lr}")
    print(f"Batch Size (Seeds):        {args.batch_size}")
    print(f"Simulation Duration:       {duration_ms/1000:.1f} s")
    print(f"Init Mode:                 {init_mode}")
    print(f"Soft Rate Sigma (σ):       {args.sigma}")
    print(f"TBPTT Horizon:             {args.tbptt_chunks} chunk(s) = {args.tbptt_chunks * 5.0:.0f} ms (rounded down to a divisor of the window length)")
    print(f"Adam b2 / Clip Norm:       {args.adam_b2} / {args.clip_norm if args.clip_norm > 0 else 'off'}")
    print(f"Rollback / Recover / Floor: {args.rollback_factor if args.rollback_factor > 1.0 else 'off'} / x{args.lr_recover} / {args.min_lr_scale}")
    print(f"Per-seed grad clip:        {args.seed_grad_norm if args.seed_grad_norm > 0 else 'off'}  | Stagnation LR decay: {('every ' + str(args.stagnation_patience)) if args.stagnation_patience > 0 else 'off'}")
    print(f"Active Parameters (Free):  {FREE_PARAM_NAMES}")
    print(f"Frozen Parameters:         {FROZEN_PARAM_NAMES}")
    print("=" * 80)

    env = build_simulation_env(duration_ms=duration_ms, is_small=args.small, seed=args.seed)
    sim_loss_fn = build_differentiable_sim_loss_fn(env, sigma=args.sigma, tbptt_chunks=args.tbptt_chunks)

    low_bounds = jnp.array(PARAM_BOUNDS[:, 0], dtype=DTYPE)
    high_bounds = jnp.array(PARAM_BOUNDS[:, 1], dtype=DTYPE)
    ref = PARAM_DEFAULTS.copy()

    stim_list = []
    print(f"Pregenerating {args.batch_size} bit-packed stimulus realization(s) (base seed: {args.seed})...")
    for b in range(args.batch_size):
        stim_b = pregenerate_stimulus_single_seed(
            duration_ms, env['dt'], len(env['py_soma_cols']), len(env['in_soma_cols']),
            len(env['tc_soma_cols']), len(env['re_soma_cols']), True, args.seed + b,
            env['params_dict'], env['py_dend_area'], env['tc_area_cm2'], env['re_area_cm2']
        )
        stim_list.append(stim_b)
    stimulus_batch = jnp.stack(stim_list, axis=0)

    w = None
    start_iter = 0
    history = []
    archive = []
    best_loss = float('inf')
    best_params_log10 = None
    best_info = None
    incumbent_w = None
    incumbent_grads = None
    incumbent_opt_state = None
    lr_scale = 1.0
    restored_opt_state = None
    stagnant_counter = 0

    resume_target = None
    if getattr(args, 'resume', False) and os.path.exists(history_file):
        resume_target = history_file
    elif args.resume_from and os.path.exists(args.resume_from):
        resume_target = args.resume_from

    if resume_target:
        try:
            with open(resume_target, 'rb') as f:
                loaded_obj = pickle.load(f)

            if isinstance(loaded_obj, list) and len(loaded_obj) > 0 and isinstance(loaded_obj[-1], dict) and 'raw_w' in loaded_obj[-1]:
                history = loaded_obj
                last_item = history[-1]
                w = jnp.array(last_item['raw_w'], dtype=DTYPE)
                start_iter = last_item['step']
                best_loss = last_item.get('best_loss', last_item.get('loss', float('inf')))
                if 'best_params_log10' in last_item and last_item['best_params_log10'] is not None:
                    best_params_log10 = np.array(last_item['best_params_log10'], dtype=np.float64)
                else:
                    best_item = min(history, key=lambda item: item.get('loss', float('inf')))
                    if 'params' in best_item:
                        best_params_log10 = np.array(best_item['params'], dtype=np.float64)
                if 'best_info' in last_item and last_item['best_info'] is not None:
                    best_info = last_item['best_info']
                else:
                    best_item = min(history, key=lambda item: item.get('loss', float('inf')))
                    best_info = best_item.get('info', None)
                if 'opt_state' in last_item and last_item['opt_state'] is not None:
                    restored_opt_state = last_item['opt_state']
                if 'incumbent_w' in last_item and last_item['incumbent_w'] is not None:
                    incumbent_w = jnp.array(last_item['incumbent_w'], dtype=DTYPE)
                if 'incumbent_grads' in last_item and last_item['incumbent_grads'] is not None:
                    incumbent_grads = jnp.array(last_item['incumbent_grads'], dtype=DTYPE)
                if 'incumbent_opt_state' in last_item and last_item['incumbent_opt_state'] is not None:
                    try:
                        incumbent_opt_state = jax.tree_util.tree_map(jnp.asarray, last_item['incumbent_opt_state'])
                    except Exception:
                        incumbent_opt_state = None
                if 'lr_scale' in last_item and last_item['lr_scale'] is not None:
                    lr_scale = float(last_item['lr_scale'])
                if 'stagnant_counter' in last_item:
                    stagnant_counter = int(last_item['stagnant_counter'])
                if os.path.exists(archive_file):
                    try:
                        with open(archive_file, 'rb') as fa:
                            archive = pickle.load(fa)
                    except Exception:
                        archive = []
                print(f"Resuming GD optimization from Iteration {start_iter + 1} using {resume_target}...")
            elif isinstance(loaded_obj, list) and len(loaded_obj) > 0 and (
                (isinstance(loaded_obj[0], dict) and 'params' in loaded_obj[0]) or isinstance(loaded_obj[0], (tuple, list))
            ):
                print(f"Warm-starting candidate from archive: {resume_target}")
                entry0 = loaded_obj[0]
                warm_candidate = np.asarray(entry0['params'] if isinstance(entry0, dict) else entry0[0]).copy()
                init_log10 = ref.copy()
                for p in FREE_PARAMS:
                    init_log10[p] = warm_candidate[p]
                w = inverse_transform(jnp.array(init_log10, dtype=DTYPE), low_bounds, high_bounds)
        except Exception as e:
            print(f"Error loading resume file {resume_target}: {e}. Initializing fresh parameters.")
            w = None

    if w is None:
        if init_mode == 'random':
            w, _ = run_monte_carlo_candidate_search(env, num_candidates=args.init_candidates, seed=args.seed, duration_ms=duration_ms)
        else:
            init_log10 = ref.copy()
            w = inverse_transform(jnp.array(init_log10, dtype=DTYPE), low_bounds, high_bounds)

    if best_params_log10 is None:
        best_params_log10 = np.array(transform_params(w, low_bounds, high_bounds), dtype=np.float64)
    if incumbent_w is None:
        incumbent_w = w
    if incumbent_opt_state is None:
        pass  # Initialized after optimizer creation below

    if start_iter >= max_iters:
        print(f"\n[Notice] Already completed all {start_iter}/{max_iters} iterations in {history_file}.")
        return

    # Per-seed value_and_grad (as in the earlier working optimize_jaxley_gd_old.py): each noise
    # realization gets its own gradient so one exploding/NaN seed can be dropped and the others
    # combined after per-seed normalisation, instead of a single gradient of the mean loss
    # that one seed with |g| ~ 1e15 dominates completely.
    grad_fn = jax.jit(jax.vmap(jax.value_and_grad(sim_loss_fn, has_aux=True), in_axes=(None, 0)))

    def combine_seed_results(losses_b, infos_b, grads_b):
        """Drop invalid seeds, normalise each seed's free-parameter gradient, average.

        Returns (mean_loss, mean_info, combined_grad, raw_norms, valid_mask) on the host.
        """
        losses_np = np.asarray(losses_b, dtype=np.float64)
        grads_np = np.asarray(grads_b, dtype=np.float64)
        grads_np[:, np.asarray(FROZEN_PARAMS, dtype=int)] = 0.0
        valid = np.isfinite(losses_np) & np.all(np.isfinite(grads_np), axis=1)
        loss_ok = np.isfinite(losses_np)
        raw_norms = np.linalg.norm(np.where(np.isfinite(grads_np), grads_np, 0.0), axis=1)
        if not np.any(loss_ok):
            return float('nan'), {}, None, raw_norms, valid
        # Loss/info: average over seeds whose simulation finished (finite loss), even if the
        # backward pass blew up for that seed: the forward value is still a valid measurement.
        mean_loss = float(np.mean(losses_np[loss_ok]))
        mean_info = {}
        for k, v in infos_b.items():
            v_np = np.asarray(v)
            if v_np.ndim >= 1 and v_np.shape[0] == losses_np.shape[0]:
                mean_info[k] = jnp.asarray(np.mean(v_np[loss_ok], axis=0))
        if not np.any(valid):
            return mean_loss, mean_info, None, raw_norms, valid
        g = grads_np[valid]
        if args.seed_grad_norm > 0:
            n = np.linalg.norm(g, axis=1, keepdims=True)
            g = g * np.minimum(1.0, args.seed_grad_norm / (n + 1e-30))
        combined = jnp.asarray(np.mean(g, axis=0), dtype=DTYPE)
        return mean_loss, mean_info, combined, raw_norms, valid

    warmup_steps = min(3, max(1, max_iters // 10))
    init_lr = min(args.lr, max(1e-4, 0.25 * args.lr))
    schedule = optax.join_schedules(
        schedules=[
            optax.linear_schedule(init_value=init_lr, end_value=args.lr, transition_steps=warmup_steps),
            optax.constant_schedule(args.lr),
        ],
        boundaries=[warmup_steps],
    )

    # Adam already normalises per parameter, so global-norm clipping (which rescales ALL
    # parameters by the largest one) is off by default. b2 defaults to 0.9 so a single
    # heavy-tailed gradient spike does not freeze a parameter for the rest of a short run.
    def _make_gd_optimizer(learning_rate):
        tx = [optax.adam(learning_rate=learning_rate, b1=0.9, b2=args.adam_b2)]
        if args.clip_norm > 0:
            tx.insert(0, optax.clip_by_global_norm(args.clip_norm))
        return optax.chain(*tx)

    optimizer = optax.inject_hyperparams(_make_gd_optimizer)(learning_rate=args.lr)
    opt_state = optimizer.init(w)

    def _same_structure(a, b):
        return jax.tree_util.tree_structure(a) == jax.tree_util.tree_structure(b)

    if restored_opt_state is not None:
        try:
            cand = jax.tree_util.tree_map(jnp.asarray, restored_opt_state)
            if not _same_structure(cand, opt_state):
                raise ValueError("optimizer structure changed (e.g. --clip-norm differs from checkpoint)")
            opt_state = cand
            print("  [Resumed] Restored Adam optimizer state (mu/nu/step).")
        except Exception as e:
            print(f"  [Warning] Could not restore optimizer state cleanly ({e}); re-initializing Adam state.")
            opt_state = optimizer.init(w)
    if incumbent_opt_state is not None and not _same_structure(incumbent_opt_state, opt_state):
        incumbent_opt_state = None
    if incumbent_opt_state is None:
        incumbent_opt_state = jax.tree_util.tree_map(lambda x: x, opt_state)

    print(f"\nJIT Compiling Jaxley GD graph (duration={duration_ms}ms)...")
    t_comp_0 = time.time()
    (dummy_loss, dummy_info), dummy_grads = grad_fn(w, stimulus_batch)
    jax.block_until_ready(dummy_grads)
    print(f"JIT Compilation complete in {time.time() - t_comp_0:.2f}s.\n")

    if start_iter == 0:
        with open(csv_log_path, "w") as f_log:
            f_log.write("iteration,loss,best_loss,max_v,lr,seconds\n")

    print("--- GRADIENT DESCENT OPTIMIZATION LOOP STARTING ---")
    frozen_indices = jnp.array(FROZEN_PARAMS, dtype=jnp.int32)
    initial_frozen_w = w[frozen_indices]
    last_good_w = w

    for it in range(start_iter + 1, max_iters + 1):
        t_it_start = time.time()

        try:
            (losses_b, infos_b), grads_b = grad_fn(w, stimulus_batch)
            jax.block_until_ready(grads_b)
            raw_loss, info_val, grads, seed_norms, seed_valid = combine_seed_results(losses_b, infos_b, grads_b)
            seed_str = ", ".join(f"{float(l):.2f}/{n:.1e}{'' if ok else '*'}"
                                 for l, n, ok in zip(np.asarray(losses_b), seed_norms, seed_valid))
            print(f"  [Seeds loss/|g|] {seed_str}  ({int(seed_valid.sum())}/{len(seed_valid)} used; * = dropped)")
        except Exception as e:
            print(f"  [Gradient Exception at iter {it}]: {e}. Reverting to incumbent parameters.")
            w = incumbent_w
            lr_scale = max(args.min_lr_scale, lr_scale * 0.5)
            opt_state = jax.tree_util.tree_map(lambda x: x, incumbent_opt_state) if incumbent_opt_state is not None else optimizer.init(w)
            continue

        if not np.isfinite(raw_loss):
            # The simulation itself blew up: this point is unusable.
            print(f"  [Warning: non-finite LOSS at iter {it}]: Loss={raw_loss}. Reverting to incumbent weights and halving LR scale.")
            with open(csv_log_path, "a") as f_log:
                f_log.write(f"{it},{raw_loss},{best_loss:.6f},nan,nan,{time.time() - t_it_start:.2f}\n")
            w = incumbent_w
            lr_scale = max(args.min_lr_scale, lr_scale * 0.5)
            opt_state = jax.tree_util.tree_map(lambda x: x, incumbent_opt_state) if incumbent_opt_state is not None else optimizer.init(w)
            continue

        # Finite loss but every seed's backward pass blew up: the loss value is still valid
        # (it can be a new best), so keep the iteration with a zero gradient; Adam's momentum
        # carries the step. Do not shrink the LR: this is gradient explosion, not overshoot.
        if grads is None:
            print(f"  [Warning: no finite seed GRADIENT at iter {it}] (loss {raw_loss:.4f} is finite): using zero gradient.")
            grads = jnp.zeros(NUM_PARAMS, dtype=DTYPE)

        last_good_w = w
        base_lr = float(schedule(it - 1))
        grad_norms = np.abs(np.array(grads))
        curr_params_log10 = np.array(transform_params(w, low_bounds, high_bounds))
        grads_free = grads.at[frozen_indices].set(0.0)

        overshoot_rolled_back = False
        if raw_loss < best_loss - 1e-4:
            best_loss = raw_loss
            best_params_log10 = curr_params_log10.copy()
            best_info = {k: float(np.array(v)) for k, v in info_val.items() if hasattr(v, 'ndim') and v.ndim == 0}
            incumbent_w = w
            incumbent_grads = grads_free
            incumbent_opt_state = jax.tree_util.tree_map(lambda x: x, opt_state)
            stagnant_counter = 0
            is_new_best = True
            # Recover step size after progress (previously lr_scale could only shrink).
            lr_scale = min(1.0, lr_scale * args.lr_recover)
            step_w, step_grads, step_opt_state = w, grads_free, opt_state
        elif (args.rollback_factor > 1.0 and best_loss < float('inf')
              and raw_loss > best_loss * args.rollback_factor and incumbent_grads is not None):
            stagnant_counter += 1
            is_new_best = False
            overshoot_rolled_back = True
            lr_scale = max(args.min_lr_scale, lr_scale * 0.5)
            step_w = incumbent_w
            step_grads = incumbent_grads
            step_opt_state = jax.tree_util.tree_map(lambda x: x, incumbent_opt_state) if incumbent_opt_state is not None else optimizer.init(incumbent_w)
            print(f"  [Overshoot Guard at iter {it}]: Loss {raw_loss:.4f} > {args.rollback_factor:.2f}x Incumbent ({best_loss:.4f}). Rolling back to incumbent and scaling LR x{lr_scale:.3f}.")
        else:
            stagnant_counter += 1
            is_new_best = False
            if args.stagnation_patience > 0 and stagnant_counter % args.stagnation_patience == 0:
                lr_scale = max(args.min_lr_scale, lr_scale * 0.7)
            step_w, step_grads, step_opt_state = w, grads_free, opt_state

        current_lr = base_lr * lr_scale
        step_opt_state = step_opt_state._replace(hyperparams={**step_opt_state.hyperparams, 'learning_rate': jnp.asarray(current_lr, dtype=DTYPE)})
        updates, opt_state = optimizer.update(step_grads, step_opt_state, step_w)
        w = optax.apply_updates(step_w, updates)
        w = w.at[frozen_indices].set(initial_frozen_w)

        archive.append({'params': curr_params_log10.copy(), 'fitness': raw_loss})
        archive.sort(key=lambda x: x['fitness'])
        archive = archive[:10]

        max_v = float(info_val.get('max_v', 0.0))
        it_time = time.time() - t_it_start

        best_tag = "[NEW BEST!]" if is_new_best else ("[ROLLBACK]" if overshoot_rolled_back else "[INCUMBENT PRESERVED]")
        print(f"Iter {it:2d}/{max_iters} [{it_time:5.1f}s] Incumbent: {best_loss:8.4f} {best_tag} | Iter Loss: {raw_loss:8.4f} | max_v: {max_v:.4f} | LR: {current_lr:.6f}")

        is_report_iter = (it == 1) or is_new_best or (it % 5 == 0) or (it == max_iters)
        if is_report_iter:
            report_str, param_list, feature_records = generate_detailed_report(
                raw_loss, max_v, curr_params_log10, info_val, grad_norms=grad_norms, lr=current_lr
            )
            print(report_str)

        with open(csv_log_path, "a") as f_log:
            f_log.write(f"{it},{raw_loss:.6f},{best_loss:.6f},{max_v:.4f},{current_lr:.6f},{it_time:.2f}\n")

        step_data = {
            'step': it,
            'loss': raw_loss,
            'best_loss': best_loss,
            'raw_w': jax.device_get(w),
            'params': [float(p) for p in curr_params_log10],
            'best_params_log10': [float(p) for p in best_params_log10],
            'info': {k: float(v) for k, v in info_val.items() if hasattr(v, 'ndim') and v.ndim == 0},
            'best_info': best_info,
            'incumbent_w': jax.device_get(incumbent_w),
            'incumbent_grads': jax.device_get(incumbent_grads) if incumbent_grads is not None else None,
            'incumbent_opt_state': jax.device_get(incumbent_opt_state) if incumbent_opt_state is not None else None,
            'lr_scale': float(lr_scale),
            'opt_state': jax.device_get(opt_state),
            'time': it_time,
            'grad_norms': [float(g) for g in grad_norms],
            'lr': current_lr,
            'stagnant_counter': stagnant_counter,
            'gd_config': {'tbptt_chunks': args.tbptt_chunks, 'adam_b2': args.adam_b2, 'clip_norm': args.clip_norm,
                          'rollback_factor': args.rollback_factor, 'lr_recover': args.lr_recover, 'min_lr_scale': args.min_lr_scale,
                          'batch_size': args.batch_size, 'seed_grad_norm': args.seed_grad_norm, 'stagnation_patience': args.stagnation_patience},
        }
        history.append(step_data)

        if (it % args.checkpoint_interval == 0) or (it == max_iters) or (best_loss < args.loss_threshold):
            with open(history_file, "wb") as f:
                pickle.dump(history, f)
            with open(archive_file, "wb") as f:
                pickle.dump(archive, f)

        if best_loss < args.loss_threshold:
            print(f"\n>>> Reached target loss threshold ({best_loss:.4f} < {args.loss_threshold:.2f}) at Iteration {it}! Completed early! <<<\n")
            break

    final_report_str, final_param_list, final_feature_records = generate_detailed_report(
        best_loss, float(best_info.get('max_v', 0.0) if best_info else 0.0),
        best_params_log10, best_info or {}, grad_norms=None, lr=None
    )

    # Save best JSON and final report (compatible with compare_basins.py and posthoc_validation.py)
    best_record = {
        'status': 'TARGET_MET' if best_loss <= args.loss_threshold else 'MAX_ITERS',
        'best_loss': float(best_loss),
        'best_fitness': float(best_loss),
        'max_v': float(best_info.get('max_v', 0.0) if best_info else 0.0),
        'best_params_log10': [float(p) for p in best_params_log10],
        'best_params_linear': [float(10.0 ** p) for p in best_params_log10],
        'param_names': PARAM_NAMES,
        'parameters': final_param_list,
        'features_breakdown': final_feature_records,
        'info': best_info or {},
        'parameters_log10': {PARAM_NAMES[i]: float(best_params_log10[i]) for i in range(NUM_PARAMS)},
        'parameters_linear': {PARAM_NAMES[i]: float(10.0 ** best_params_log10[i]) for i in range(NUM_PARAMS)},
        'iterations_run': len(history),
    }
    with open(best_json_file, 'w') as f:
        json.dump(best_record, f, indent=2)

    with open(detailed_report_path, 'w') as f_rep:
        f_rep.write(final_report_str)

    print("\n" + "=" * 80)
    print("JAXLEY GD OPTIMIZATION COMPLETED")
    print(f"Archive saved to {archive_file} ({len(archive)} candidates)")
    print(f"Detailed feature report saved to {detailed_report_path}")
    print(f"Best parameters and feature breakdown saved to {best_json_file}")
    print("=" * 80)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description="Optimize Thalamocortical parameters with Jaxley Gradient Descent (GD).")
    parser.add_argument('--iterations', '-i', type=int, default=100, help="Number of GD iterations (default: 100)")
    parser.add_argument('--lr', type=float, default=0.03, help="Peak Adam learning rate in the unconstrained (sigmoid-logit) space (default: 0.03, as in the working old GD run)")
    parser.add_argument('--batch-size', type=int, default=4, help="Number of noise seeds; each gets its own gradient (vmap), normalised and averaged (default: 4, as in the working old GD run; ~free in wall time)")
    parser.add_argument('--duration', type=float, default=30000.0, help="Simulation duration in ms (default: 30000.0)")
    parser.add_argument('--sigma', type=float, default=0.10, help="Soft spike rate sigmoid transition width (calibrated optimal default: 0.10)")
    parser.add_argument('--init-mode', type=str, default='perturbed', choices=['perturbed', 'random'], help="Parameter initialization mode: 'perturbed' or 'random'")
    parser.add_argument('--init-candidates', '--stage0-candidates', dest='init_candidates', type=int, default=50, help="Number of Monte Carlo forward candidates sampled for random init (default: 50)")
    parser.add_argument('--loss-threshold', type=float, default=1.0, help="Loss threshold for early completion (default: 1.0)")
    parser.add_argument('--resume', action='store_true', help="Resume optimization from the last history checkpoint")
    parser.add_argument('--resume-from', type=str, default=None, help="Path to archive.pkl or history.pkl to warm-start parameters")
    parser.add_argument('--small', action='store_true', help="Small network mode (16 cells) for fast local debugging")
    parser.add_argument('--seed', type=int, default=64, help="Random seed for stimulus and initialization")
    parser.add_argument('--gpu', action='store_true', help="Target GPU execution by forcing JAX platform name to gpu")
    parser.add_argument('--tbptt-chunks', type=int, default=2, help="Gradient horizon inside each differentiable window, in 5 ms chunks (default: 2 = 10 ms, as in the working old GD run). 20 (100 ms) gave |grad| ~1e14-1e18, i.e. chaos-dominated noise.")
    parser.add_argument('--seed-grad-norm', type=float, default=1.0, help="Clip each seed's gradient to this L2 norm before averaging across seeds (old GD run: 1.0); 0 disables")
    parser.add_argument('--stagnation-patience', type=int, default=0, help="Multiply LR scale by 0.7 every N non-improving iterations; 0 = constant LR (old GD run behaviour, default)")
    parser.add_argument('--adam-b2', type=float, default=0.9, help="Adam second-moment decay (default: 0.9; 0.999 lets one gradient spike freeze a parameter in a short run)")
    parser.add_argument('--clip-norm', type=float, default=0.0, help="Global-norm gradient clipping before Adam; 0 disables (default: 0)")
    parser.add_argument('--rollback-factor', type=float, default=0.0, help="Roll back to incumbent if loss > factor x incumbent; <=1 disables. Set from the measured noise floor (gd_noise_floor.py).")
    parser.add_argument('--lr-recover', type=float, default=2.0, help="Multiply LR scale by this on each new best, capped at 1.0 (default: 2.0)")
    parser.add_argument('--min-lr-scale', type=float, default=0.05, help="Floor for the LR scale (default: 0.05)")
    parser.add_argument('--checkpoint-interval', type=int, default=5, help="Save checkpoint every N iterations (default: 5)")
    parser.add_argument('--output', type=str, default=None, help="Custom output directory for results and logs")

    args, unknown = parser.parse_known_args()

    if args.gpu:
        jax.config.update("jax_platform_name", "gpu")
    else:
        jax.config.update("jax_platform_name", "cpu")

    run_optimization(args)
