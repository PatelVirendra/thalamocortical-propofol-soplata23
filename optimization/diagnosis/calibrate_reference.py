import os
import sys

os.environ["XLA_PYTHON_CLIENT_PREALLOCATE"] = "false"

import time
import math
import json
import argparse
import re
from functools import partial
import numpy as np
import jax
import jax.numpy as jnp

OPT_DIR = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
sys.path.append(os.path.dirname(os.path.abspath(__file__)))
sys.path.append(OPT_DIR)
sys.path.append(os.path.join(OPT_DIR, "..", "Jaxley-implementation"))

import config_jaxley as cfg
from network_jaxley import build_network, _cell_area_cm2, _dend_area_cm2, _normalizing_factor
from run_simulation import set_initial_conditions, pregenerate_poisson_spikes, pad_spike_indices, generate_noise_chunk_jax

from optimization_targets import (
    PARAM_NAMES,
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

DTYPE = jnp.float32


def pregenerate_stimulus_all(duration_ms, dt, Npy, Ninh, Ntc, Nre, include_thalamus, seed, params, py_dend_area_cm2, tc_area_cm2, re_area_cm2):
    from scipy.signal import lfilter
    n_steps = int(duration_ms / dt)
    py_spikes = pregenerate_poisson_spikes(
        Npy, cfg.baseline_PYdr, duration_ms, seed, seed_offset=1, dt=dt, n_steps=n_steps
    )
    decay_py = math.exp(-dt / cfg.tau_PYdr)
    weight_py = params['gext_PYdr'] * py_dend_area_cm2 * 1e6

    g_py = np.zeros((Npy, n_steps), dtype=np.float32)
    for i in range(Npy):
        idx = py_spikes[i]
        idx = idx[idx < n_steps]
        g_py[i, idx] = weight_py
    stim_py = lfilter([1.0], [1.0, -decay_py], g_py, axis=1).T

    if include_thalamus:
        tc_spikes = pregenerate_poisson_spikes(
            Ntc, cfg.baseline_TC, duration_ms, seed, seed_offset=2, dt=dt, n_steps=n_steps
        )
        re_spikes = pregenerate_poisson_spikes(
            Nre, cfg.baseline_RE, duration_ms, seed, seed_offset=3, dt=dt, n_steps=n_steps
        )
        decay_tc = math.exp(-dt / cfg.tau_TC)
        weight_tc = params['gext_TC'] * tc_area_cm2 * 1e6
        decay_re = math.exp(-dt / cfg.tau_RE)
        weight_re = params['gext_RE'] * re_area_cm2 * 1e6

        g_tc = np.zeros((Ntc, n_steps), dtype=np.float32)
        for i in range(Ntc):
            idx = tc_spikes[i]
            idx = idx[idx < n_steps]
            g_tc[i, idx] = weight_tc
        stim_tc = lfilter([1.0], [1.0, -decay_tc], g_tc, axis=1).T

        g_re = np.zeros((Nre, n_steps), dtype=np.float32)
        for i in range(Nre):
            idx = re_spikes[i]
            idx = idx[idx < n_steps]
            g_re[i, idx] = weight_re
        stim_re = lfilter([1.0], [1.0, -decay_re], g_re, axis=1).T

        stim_arr = np.hstack([stim_py, stim_tc, stim_re])
    else:
        stim_arr = stim_py

    return jnp.asarray(stim_arr, dtype=DTYPE)


def build_calibration_env(duration_ms, seed=64):
    cfg.Npy, cfg.Ninh, cfg.Ntc, cfg.Nre, cfg.N = 100, 20, 20, 20, 160
    net, py_cells, in_cells, tc_cells, re_cells = build_network()
    
    Npy, Ninh, Ntc, Nre = len(py_cells), len(in_cells), len(tc_cells), len(re_cells)
    params_dict = cfg.current_state_params.copy()
    
    for i in range(Npy):
        net.cell(i).branch(1).comp(0).stimulate(np.zeros(1, dtype=np.float32))
    if params_dict['include_thalamus']:
        tc_start, re_start = Npy + Ninh, Npy + Ninh + Ntc
        for k in range(Ntc):
            net.cell(tc_start + k).branch(0).comp(0).stimulate(np.zeros(1, dtype=np.float32))
        for m in range(Nre):
            net.cell(re_start + m).branch(0).comp(0).stimulate(np.zeros(1, dtype=np.float32))
            
    py_dend_area = _dend_area_cm2(py_cells[0])
    py_soma_area = _cell_area_cm2(py_cells[0])
    in_area      = _cell_area_cm2(in_cells[0])
    tc_area_cm2  = (2 * math.pi * float(tc_cells[0].branch(0).nodes["radius"].iloc[0]) * float(tc_cells[0].branch(0).nodes["length"].iloc[0]) * 1e-8)
    re_area_cm2  = (2 * math.pi * float(re_cells[0].branch(0).nodes["radius"].iloc[0]) * float(re_cells[0].branch(0).nodes["length"].iloc[0]) * 1e-8)
    
    Radius = 10
    nf1  = _normalizing_factor(Radius, Npy, Npy, remove_recurrent=True)
    nf3  = _normalizing_factor(Radius, Npy, Ninh, remove_recurrent=False)
    nf5  = _normalizing_factor(Radius, Ninh, Npy, remove_recurrent=False)
    nf11 = float(np.clip((2 * Radius + 1) / (Npy / Ntc), 0, Ntc))
    nf12 = float(np.clip((2 * Radius + 1) / (Ninh / Ntc), 0, Ntc))
    nf13 = float(np.clip((2 * Radius + 1) / (Ntc / Npy), 0, Npy))
    nf14 = float(np.clip((2 * Radius + 1) / (Nre / Npy), 0, Npy))
    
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
    from jaxley.integrate import build_init_and_step_fn
    init_fn, step_fn = build_init_and_step_fn(net, solver="bwd_euler")
    initial_states, base_params = init_fn([])
    
    rec_inds_jax = jnp.asarray(net.recordings.rec_index.to_numpy())
    external_inds = net.external_inds.copy()
    
    del net, py_cells, in_cells, tc_cells, re_cells
    import gc; gc.collect()
    
    dt = cfg.time_step
    stimulus_all = pregenerate_stimulus_all(
        duration_ms, dt, Npy, Ninh, Ntc, Nre, params_dict['include_thalamus'], seed,
        params_dict, py_dend_area, tc_area_cm2, re_area_cm2
    )
    
    from network_jaxley import netcon_nearest_neighbors
    n_PY_PY = int(netcon_nearest_neighbors(2*Radius, Npy, Npy, True).sum())
    n_PY_IN = int(netcon_nearest_neighbors(2*Radius, Npy, Ninh, False).sum())
    n_IN_PY = int(netcon_nearest_neighbors(2*Radius, Ninh, Npy, False).sum())
    n_IN_IN = int(netcon_nearest_neighbors(2*Radius, Ninh, Ninh, True).sum())
    n_TC_RE = Ntc * Nre
    n_TC_PY = int(netcon_nearest_neighbors(2*Radius, Ntc, Npy, False).sum())
    n_TC_IN = int(netcon_nearest_neighbors(2*Radius, Ntc, Ninh, False).sum())
    n_PY_TC = int(netcon_nearest_neighbors(2*Radius, Npy, Ntc, False).sum())
    n_PY_RE = int(netcon_nearest_neighbors(2*Radius, Npy, Nre, False).sum())
    n_RE_RE = Nre * Nre
    n_RE_TC = Nre * Ntc
    
    soma_comp_inds = jnp.concatenate([
        rec_inds_jax[py_soma_cols],
        rec_inds_jax[in_soma_cols],
        rec_inds_jax[tc_soma_cols],
        rec_inds_jax[re_soma_cols]
    ])
    py_dend_comp_inds = rec_inds_jax[py_dend_cols]
    
    # Spec 1.5: -25 mV for ALL populations including TC
    soma_thresholds = jnp.full(len(soma_comp_inds), -25.0, dtype=DTYPE)
    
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
        'stimulus_all': stimulus_all,
        'dt': dt,
        'areas_and_nfs': (py_dend_area, py_soma_area, in_area, tc_area_cm2, re_area_cm2,
                          nf1, nf3, nf5, nf11, nf12, nf13, nf14),
        'n_PY_PY': n_PY_PY, 'n_PY_IN': n_PY_IN, 'n_IN_PY': n_IN_PY, 'n_IN_IN': n_IN_IN,
        'n_TC_RE': n_TC_RE, 'n_TC_PY': n_TC_PY, 'n_TC_IN': n_TC_IN, 'n_PY_TC': n_PY_TC, 'n_PY_RE': n_PY_RE,
        'n_RE_RE': n_RE_RE, 'n_RE_TC': n_RE_TC,
    }


def run_preflight_checks():
    print("=" * 80)
    print("RUNNING GA RE-IDENTIFICATION PIPELINE PRE-FLIGHT CHECKS")
    print("=" * 80)
    
    dt = cfg.time_step
    chunk_size_ms = 5.0
    chunk_steps = int(chunk_size_ms / dt)
    
    # ------------------------------------------------------------------------
    # PRE-FLIGHT CHECK 2.1: PYso vs PYdr spike-rate consistency (30 s run)
    # ------------------------------------------------------------------------
    print("\n--- Pre-Flight Check 2.1: PYso vs PYdr Spike Rate Consistency (30s) ---")
    env_30s = build_calibration_env(duration_ms=30000.0, seed=64)
    step_fn = env_30s['step_fn']
    base_params = env_30s['base_params']
    external_inds = env_30s['external_inds']
    stimulus = env_30s['stimulus_all']
    n_outer_30s = int(30000.0 / chunk_size_ms)
    
    py_soma_comp_inds = env_30s['soma_comp_inds'][:100]
    py_dend_comp_inds = env_30s['py_dend_comp_inds']
    threshold = -25.0
    
    def check_2_1_scan(stim_arg):
        def inner_step(i, carry):
            state, prev_v_so, prev_v_dr, count_so, count_dr, step_idx = carry
            v_stim = state['v'][external_inds['i']]
            ext_step = {"i": stim_arg[step_idx] * (0.0 - v_stim)}
            state = step_fn(state, base_params, ext_step, external_inds, dt)
            curr_v_so = state['v'][py_soma_comp_inds]
            curr_v_dr = state['v'][py_dend_comp_inds]
            
            cross_so = (curr_v_so >= threshold) & (prev_v_so < threshold)
            cross_dr = (curr_v_dr >= threshold) & (prev_v_dr < threshold)
            
            count_so = count_so + cross_so.astype(jnp.int32)
            count_dr = count_dr + cross_dr.astype(jnp.int32)
            return (state, curr_v_so, curr_v_dr, count_so, count_dr, step_idx + 1)
            
        def outer_step(carry, outer_idx):
            state, prev_v_so, prev_v_dr, count_so, count_dr = carry
            init_inner = (state, prev_v_so, prev_v_dr, count_so, count_dr, outer_idx * chunk_steps)
            final_inner = jax.lax.fori_loop(0, chunk_steps, inner_step, init_inner)
            final_state, final_v_so, final_v_dr, final_c_so, final_c_dr, _ = final_inner
            return (final_state, final_v_so, final_v_dr, final_c_so, final_c_dr), None
            
        init_v_so = env_30s['initial_states']['v'][py_soma_comp_inds]
        init_v_dr = env_30s['initial_states']['v'][py_dend_comp_inds]
        init_c_so = jnp.zeros(100, dtype=jnp.int32)
        init_c_dr = jnp.zeros(100, dtype=jnp.int32)
        init_carry = (env_30s['initial_states'], init_v_so, init_v_dr, init_c_so, init_c_dr)
        
        final_carry, _ = jax.lax.scan(outer_step, init_carry, jnp.arange(n_outer_30s))
        _, _, _, final_c_so, final_c_dr = final_carry
        return final_c_so, final_c_dr
        
    check_2_1_scan_jit = jax.jit(check_2_1_scan)
    c_so, c_dr = check_2_1_scan_jit(stimulus)
    rate_PYso = float(jnp.sum(c_so)) / (100.0 * 30.0)
    rate_PYdr = float(jnp.sum(c_dr)) / (100.0 * 30.0)
    ratio_2_1 = rate_PYso / max(rate_PYdr, 1e-6)
    rel_diff_2_1 = abs(ratio_2_1 - 1.0)
    
    print(f"  PYso Spike Rate (branch 0, soma):     {rate_PYso:.4f} Hz", flush=True)
    print(f"  PYdr Spike Rate (branch 1, dendrite): {rate_PYdr:.4f} Hz", flush=True)
    print(f"  Rate Ratio (PYso / PYdr):             {ratio_2_1:.4f}", flush=True)
    print(f"  Relative Difference:                  {rel_diff_2_1 * 100:.2f}%", flush=True)
    
    if rel_diff_2_1 > 0.10:
        print(f"\n[CRITICAL FAILURE] Pre-flight Check 2.1 failed! |rate_PYso / rate_PYdr - 1| = {rel_diff_2_1:.4f} > 0.10", flush=True)
        sys.exit(1)

    print("  => Pre-flight Check 2.1 PASSED (|ratio - 1| <= 0.10).", flush=True)

    # ------------------------------------------------------------------------
    # PRE-FLIGHT CHECK 2.4: Full-Model Unified 30s Reference Reachability
    # ------------------------------------------------------------------------
    print("\n--- Pre-Flight Check 2.4: Full-Model Reference Reachability (30.0s) ---", flush=True)

    env_base = env_30s
    step_fn_s = env_base['step_fn']
    ext_inds_s = env_base['external_inds']
    soma_inds = env_base['soma_comp_inds']
    py_dend_inds = env_base['py_dend_comp_inds']
    thresh = env_base['soma_thresholds']
    Npy_len = len(env_base['py_soma_cols'])
    Nin_len = len(env_base['in_soma_cols'])
    Ntc_len = len(env_base['tc_soma_cols'])
    (py_dend_area, py_soma_area, in_area, tc_area, re_area,
     nf1, nf3, nf5, nf11, nf12, nf13, nf14) = env_base['areas_and_nfs']

    init_v = env_base['initial_states']['v'][soma_inds]
    dur_30s = 30000.0
    n_outer_30s = int(dur_30s / chunk_size_ms)

    slow_sos_200 = butter_bandpass_coeffs_jax(0.1, 1.0, fs=200.0, order=2)
    fast_sos_200 = butter_bandpass_coeffs_jax(8.0, 20.0, fs=200.0, order=2)

    i_start_step = int(I_WIN_MS[0] / dt)
    i_end_step   = int(I_WIN_MS[1] / dt)
    c_start_step = int(C_WIN_MS[0] / dt)
    c_end_step   = int(C_WIN_MS[1] / dt)
    i_start_idx  = int(I_WIN_MS[0] / chunk_size_ms)
    i_end_idx    = int(I_WIN_MS[1] / chunk_size_ms)
    c_start_idx  = int(C_WIN_MS[0] / chunk_size_ms)
    c_end_idx    = int(C_WIN_MS[1] / chunk_size_ms)

    Nre_len = len(env_base['re_soma_cols'])
    bp_base = env_base['base_params']

    def build_model_conductances(densities):
        gS_PY_IN    = densities[0] * in_area * 1e6 / nf3
        gS_IN_PY    = densities[1] * py_soma_area * 1e6 / nf5
        gS_TC_IN    = densities[2] * in_area * 1e6 / nf12
        gS_TC_PY    = densities[3] * py_dend_area * 1e6 / nf11
        gS_PY_PY    = densities[4] * py_dend_area * 1e6 / nf1
        gS_PY_TC    = densities[5] * tc_area * 1e6 / nf13
        gS_PY_RE    = densities[6] * re_area * 1e6 / nf14
        gS_TC_RE    = densities[7] * re_area * 1e6 / float(Ntc_len)
        gS_RE_TC    = densities[8] * tc_area * 1e6 / float(Nre_len)
        gS_RE_RE    = densities[9] * re_area * 1e6 / float(Nre_len)

        new_AMPAD_gS = jnp.concatenate([
            jnp.full(env_base['n_PY_PY'], gS_PY_PY),
            jnp.full(env_base['n_PY_IN'], gS_PY_IN)
        ])
        new_GABAAD_gS = jnp.concatenate([
            jnp.full(env_base['n_IN_PY'], gS_IN_PY),
            bp_base['GABAAD_gS'][env_base['n_IN_PY']:]
        ])
        new_AMPA_gS = jnp.concatenate([
            jnp.full(env_base['n_TC_RE'], gS_TC_RE),
            jnp.full(env_base['n_TC_PY'], gS_TC_PY),
            jnp.full(env_base['n_TC_IN'], gS_TC_IN),
            jnp.full(env_base['n_PY_TC'], gS_PY_TC),
            jnp.full(env_base['n_PY_RE'], gS_PY_RE),
        ])
        new_GABAA_gS = jnp.concatenate([
            jnp.full(env_base['n_RE_RE'], gS_RE_RE),
            jnp.full(env_base['n_RE_TC'], gS_RE_TC),
        ])

        all_p = dict(bp_base)
        all_p['AMPAD_gS']  = new_AMPAD_gS
        all_p['GABAAD_gS'] = new_GABAAD_gS
        all_p['AMPA_gS']   = new_AMPA_gS
        all_p['GABAA_gS']  = new_GABAA_gS
        return all_p

    def run_unified_ref_sim(custom_bp, stim_arg):
        def inner_step(step_in_chunk, carry):
            state, prev_v, eeg_sum, py_c, in_c, tc_c, re_c, py_I, in_I, tc_I, re_I, py_C, in_C, tc_C, re_C, step_idx = carry
            v_stim = state['v'][ext_inds_s['i']]
            ext_step = {"i": stim_arg[step_idx] * (0.0 - v_stim)}
            state = step_fn_s(state, custom_bp, ext_step, ext_inds_s, dt)
            curr_v = state['v'][soma_inds]
            crossings = ((curr_v >= thresh) & (prev_v < thresh)).astype(jnp.int32)

            c_py = jnp.sum(crossings[:Npy_len])
            c_in = jnp.sum(crossings[Npy_len:Npy_len+Nin_len])
            c_tc = jnp.sum(crossings[Npy_len+Nin_len:Npy_len+Nin_len+Ntc_len])
            c_re = jnp.sum(crossings[Npy_len+Nin_len+Ntc_len:])

            eeg_sum = eeg_sum + jnp.sum(state['v'][py_dend_inds])

            is_I = (step_idx >= i_start_step) & (step_idx < i_end_step)
            is_C = (step_idx >= c_start_step) & (step_idx < c_end_step)

            py_I = py_I + jnp.where(is_I, c_py, 0)
            in_I = in_I + jnp.where(is_I, c_in, 0)
            tc_I = tc_I + jnp.where(is_I, c_tc, 0)
            re_I = re_I + jnp.where(is_I, c_re, 0)

            py_C = py_C + jnp.where(is_C, c_py, 0)
            in_C = in_C + jnp.where(is_C, c_in, 0)
            tc_C = tc_C + jnp.where(is_C, c_tc, 0)
            re_C = re_C + jnp.where(is_C, c_re, 0)

            return (state, curr_v, eeg_sum, py_c + c_py, in_c + c_in, tc_c + c_tc, re_c + c_re,
                    py_I, in_I, tc_I, re_I, py_C, in_C, tc_C, re_C, step_idx + 1)

        def outer_step(carry, outer_idx):
            state, prev_v, py_I, in_I, tc_I, re_I, py_C, in_C, tc_C, re_C = carry
            init_inner = (state, prev_v, 0.0, 0, 0, 0, 0, py_I, in_I, tc_I, re_I, py_C, in_C, tc_C, re_C, outer_idx * chunk_steps)
            final_inner = jax.lax.fori_loop(0, chunk_steps, inner_step, init_inner)
            final_state, final_v, eeg_sum, f_py, f_in, f_tc, f_re, f_py_I, f_in_I, f_tc_I, f_re_I, f_py_C, f_in_C, f_tc_C, f_re_C, _ = final_inner

            eeg_val = eeg_sum / chunk_steps
            spike_counts = jnp.array([f_py, f_in, f_tc, f_re], dtype=jnp.float32)
            return (final_state, final_v, f_py_I, f_in_I, f_tc_I, f_re_I, f_py_C, f_in_C, f_tc_C, f_re_C), (eeg_val, spike_counts)

        init_carry_sub = (env_base['initial_states'], init_v, 0, 0, 0, 0, 0, 0, 0, 0)
        final_carry_sub, (eeg_trace, chunk_spike_counts) = jax.lax.scan(outer_step, init_carry_sub, jnp.arange(n_outer_30s))
        _, _, py_I, in_I, tc_I, re_I, py_C, in_C, tc_C, re_C = final_carry_sub
        spikes_I = jnp.array([py_I, in_I, tc_I, re_I], dtype=jnp.float32)
        spikes_C = jnp.array([py_C, in_C, tc_C, re_C], dtype=jnp.float32)
        return eeg_trace, spikes_I, spikes_C, chunk_spike_counts

    run_unified_ref_sim_jit = jax.jit(run_unified_ref_sim)

    defaults_dens = 10 ** PARAM_DEFAULTS.copy()
    bp_full = build_model_conductances(defaults_dens)
    eeg_t_full, spikes_I_full, spikes_C_full, chunk_spikes_full = run_unified_ref_sim_jit(bp_full, stimulus)
    ref_loss, info_full = compute_features_and_loss_jax(
        eeg_t_full, spikes_I_full, spikes_C_full, chunk_spikes_full,
        Npy=100, Ninh=20, Ntc=20, Nre=20,
        slow_sos_200=slow_sos_200, fast_sos_200=fast_sos_200,
        duration_I_s=(I_WIN_MS[1] - I_WIN_MS[0]) / 1000.0,
        duration_C_s=(C_WIN_MS[1] - C_WIN_MS[0]) / 1000.0,
        i_start_idx=i_start_idx, i_end_idx=i_end_idx,
        c_start_idx=c_start_idx, c_end_idx=c_end_idx,
    )

    passed_count = 0
    print(f"  [Full-Model Reference Check @ PARAM_DEFAULTS] Total Loss = {float(ref_loss):.4f}", flush=True)
    full_check_features = [
        ('r_py_I', ORIGINAL_MODEL_REF_RATES['PY_I'], 'err_py_I', "Hz"),
        ('r_py_C', ORIGINAL_MODEL_REF_RATES['PY_C'], 'err_py_C', "Hz"),
        ('r_tc_I', ORIGINAL_MODEL_REF_RATES['TC_I'], 'err_tc_I', "Hz"),
        ('r_tc_C', ORIGINAL_MODEL_REF_RATES['TC_C'], 'err_tc_C', "Hz"),
        ('rms_slow_I', OPTIMIZATION_FEATURES['RMS_slow_I']['band'], 'v_RMS_slow_I', "mV"),
        ('fast_slow_I', OPTIMIZATION_FEATURES['RMS_fast_slow']['I_band'], 'v_RMS_fast_slow_I', ""),
        ('fast_slow_C', OPTIMIZATION_FEATURES['RMS_fast_slow']['C_band'], 'v_RMS_fast_slow_C', ""),
    ]
    for key, target_spec, v_key, unit in full_check_features:
        val = float(info_full.get(key, np.nan))
        v_val = float(info_full.get(v_key, np.nan))
        thresh_ok = 0.20 if key.startswith('r_') else 1.0
        status = "PASS" if v_val <= thresh_ok else "WARN"
        if v_val <= thresh_ok:
            passed_count += 1
        print(f"    {key:<14}: {val:8.4f} {unit:<2} (target: {target_spec}) -> {v_key} = {v_val:.4f} [{status}]", flush=True)

    print(f"  => REFERENCE REACHABILITY: {passed_count}/{len(full_check_features)} checked metrics within tolerance at PARAM_DEFAULTS", flush=True)

    report_data = {
        'rate_PYso': rate_PYso,
        'rate_PYdr': rate_PYdr,
        'ratio_PYso_PYdr': ratio_2_1,
        'unified_ref_loss': float(ref_loss),
        'unified_ref_info': {k: float(v) for k, v in info_full.items()},
    }
    
    out_path = os.path.join(os.path.dirname(__file__), "calibration_report.json")
    with open(out_path, "w") as f:
        json.dump(report_data, f, indent=2)
    print(f"\nSaved calibration report to: {out_path}")
        
    print("\n" + "=" * 80)
    print("PRE-FLIGHT CHECKS COMPLETED SUCCESSFULLY")
    print("=" * 80)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description="Pre-flight checks for GA parameter re-identification pipeline.")
    parser.add_argument('--gpu', action='store_true', help="Target GPU execution")
    args = parser.parse_args()
    if args.gpu:
        jax.config.update("jax_platform_name", "gpu")
    run_preflight_checks()
