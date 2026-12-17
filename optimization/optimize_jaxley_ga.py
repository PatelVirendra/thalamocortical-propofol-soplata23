import os
import sys

os.environ["XLA_PYTHON_CLIENT_PREALLOCATE"] = "false"

import time
import math
import json
import pickle
import argparse
from functools import partial

# Ensure parent directory and Jaxley-implementation are in path
sys.path.append(os.path.dirname(os.path.abspath(__file__)))
sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "Jaxley-implementation"))

import numpy as np
import jax
import jax.numpy as jnp

import config_jaxley as cfg
from scipy.signal import lfilter
from network_jaxley import build_network, _cell_area_cm2, _dend_area_cm2, _normalizing_factor
from run_simulation import set_initial_conditions, pregenerate_poisson_spikes, pad_spike_indices, generate_noise_chunk_jax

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
# 1. STIMULUS PRE-GENERATION
# ============================================================================
def pregenerate_stimulus_single_seed(duration_ms, dt, Npy, Ninh, Ntc, Nre, include_thalamus, seed, params, py_dend_area_cm2, tc_area_cm2, re_area_cm2):
    n_steps = int(duration_ms / dt)
    py_spikes = pregenerate_poisson_spikes(
        Npy, cfg.baseline_PYdr, duration_ms, seed, seed_offset=1, dt=dt, n_steps=n_steps
    )
    decay_py = math.exp(-dt / cfg.tau_PYdr)
    weight_py = params['gext_PYdr'] * py_dend_area_cm2 * 1e6

    g_py = np.zeros((Npy, n_steps), dtype=np.float32)
    for i in range(Npy):
        g_py[i, py_spikes[i]] = weight_py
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
            g_tc[i, tc_spikes[i]] = weight_tc
        stim_tc = lfilter([1.0], [1.0, -decay_tc], g_tc, axis=1).T

        g_re = np.zeros((Nre, n_steps), dtype=np.float32)
        for i in range(Nre):
            g_re[i, re_spikes[i]] = weight_re
        stim_re = lfilter([1.0], [1.0, -decay_re], g_re, axis=1).T

        stim_arr = np.hstack([stim_py, stim_tc, stim_re])
    else:
        stim_arr = stim_py

    return jnp.asarray(stim_arr, dtype=DTYPE)


# ============================================================================
# 2. SIMULATION ENVIRONMENT BUILDER
# ============================================================================
def build_simulation_env(duration_ms, is_small=False, seed=64):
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
        tc_start, re_start = Npy + Ninh, Npy + Ninh + Ntc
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

    soma_thresholds = jnp.full(len(soma_comp_inds), -25.0, dtype=DTYPE)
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
# 3. SINGLE SIMULATION LOSS & FEATURE FUNCTION
# ============================================================================
def build_single_sim_loss_fn(env, duration_ms=30000.0):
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
    chunk_steps = int(chunk_size_ms / dt)

    slow_sos_200 = butter_bandpass_coeffs_jax(0.1, 1.0, fs=200.0, order=2)
    fast_sos_200 = butter_bandpass_coeffs_jax(8.0, 20.0, fs=200.0, order=2)

    if duration_ms < 23000.0:
        scale = duration_ms / 30000.0
        i_start_ms = round(I_WIN_MS[0] * scale / 5.0) * 5.0
        i_end_ms   = round(I_WIN_MS[1] * scale / 5.0) * 5.0
        c_start_ms = round(C_WIN_MS[0] * scale / 5.0) * 5.0
        c_end_ms   = round(C_WIN_MS[1] * scale / 5.0) * 5.0
    else:
        i_start_ms, i_end_ms = I_WIN_MS[0], min(I_WIN_MS[1], duration_ms)
        c_start_ms, c_end_ms = C_WIN_MS[0], min(C_WIN_MS[1], duration_ms)

    i_start_idx = int(round(i_start_ms / 5.0))
    i_end_idx = int(round(i_end_ms / 5.0))
    c_start_idx = int(round(c_start_ms / 5.0))
    c_end_idx = int(round(c_end_ms / 5.0))
    duration_I_s = max(1e-6, (i_end_ms - i_start_ms) / 1000.0)
    duration_C_s = max(1e-6, (c_end_ms - c_start_ms) / 1000.0)

    i_start_step = int(round(i_start_ms / dt))
    i_end_step   = int(round(i_end_ms / dt))
    c_start_step = int(round(c_start_ms / dt))
    c_end_step   = int(round(c_end_ms / dt))

    def single_sim_loss(params_log10, stimulus_single):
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

        def inner_step(i, carry):
            state, prev_v, eeg_sum, chk_py, chk_in, chk_tc, chk_re, py_I, in_I, tc_I, re_I, py_C, in_C, tc_C, re_C, step_idx = carry
            stim_step = stimulus_single[step_idx]
            v_stim = state['v'][external_inds['i']]
            i_step = stim_step * (0.0 - v_stim)
            ext_step = {"i": i_step}
            state = step_fn(state, all_params, ext_step, external_inds, dt)

            curr_v = state['v'][soma_comp_inds]
            is_spike = (curr_v >= soma_thresholds) & (prev_v < soma_thresholds)
            is_spike_int = is_spike.astype(jnp.int32)

            spk_py = is_spike_int[:Npy].sum()
            spk_in = is_spike_int[Npy:Npy+Ninh].sum()
            spk_tc = is_spike_int[Npy+Ninh:Npy+Ninh+Ntc].sum()
            spk_re = is_spike_int[Npy+Ninh+Ntc:].sum()

            chk_py = chk_py + spk_py
            chk_in = chk_in + spk_in
            chk_tc = chk_tc + spk_tc
            chk_re = chk_re + spk_re

            is_I = (step_idx >= i_start_step) & (step_idx < i_end_step)
            is_C = (step_idx >= c_start_step) & (step_idx < c_end_step)

            py_I = py_I + jnp.where(is_I, spk_py, 0)
            in_I = in_I + jnp.where(is_I, spk_in, 0)
            tc_I = tc_I + jnp.where(is_I, spk_tc, 0)
            re_I = re_I + jnp.where(is_I, spk_re, 0)

            py_C = py_C + jnp.where(is_C, spk_py, 0)
            in_C = in_C + jnp.where(is_C, spk_in, 0)
            tc_C = tc_C + jnp.where(is_C, spk_tc, 0)
            re_C = re_C + jnp.where(is_C, spk_re, 0)

            eeg_step = jnp.sum(state['v'][py_dend_comp_inds])
            eeg_sum = eeg_sum + eeg_step

            return (state, curr_v, eeg_sum, chk_py, chk_in, chk_tc, chk_re, py_I, in_I, tc_I, re_I, py_C, in_C, tc_C, re_C, step_idx + 1)

        def outer_step(carry, outer_idx):
            state, prev_v, py_I, in_I, tc_I, re_I, py_C, in_C, tc_C, re_C = carry
            init_inner = (state, prev_v, 0.0, 0, 0, 0, 0, py_I, in_I, tc_I, re_I, py_C, in_C, tc_C, re_C, outer_idx * chunk_steps)
            final_inner = jax.lax.fori_loop(0, chunk_steps, inner_step, init_inner)
            final_state, final_v, eeg_sum, f_chk_py, f_chk_in, f_chk_tc, f_chk_re, f_py_I, f_in_I, f_tc_I, f_re_I, f_py_C, f_in_C, f_tc_C, f_re_C, _ = final_inner

            eeg_val = eeg_sum / chunk_steps
            chunk_counts = jnp.array([f_chk_py, f_chk_in, f_chk_tc, f_chk_re], dtype=jnp.float32)
            new_carry = (final_state, final_v, f_py_I, f_in_I, f_tc_I, f_re_I, f_py_C, f_in_C, f_tc_C, f_re_C)
            return new_carry, (eeg_val, chunk_counts)

        init_v = env['initial_states']['v'][soma_comp_inds]
        init_carry = (env['initial_states'], init_v, 0, 0, 0, 0, 0, 0, 0, 0)

        n_outer = stimulus_single.shape[0] // chunk_steps
        final_carry, (eeg_trace, chunk_spike_counts) = jax.lax.scan(outer_step, init_carry, jnp.arange(n_outer))
        _, _, py_I, in_I, tc_I, re_I, py_C, in_C, tc_C, re_C = final_carry

        spike_counts_I = jnp.array([py_I, in_I, tc_I, re_I], dtype=jnp.float32)
        spike_counts_C = jnp.array([py_C, in_C, tc_C, re_C], dtype=jnp.float32)

        total_loss, info = compute_features_and_loss_jax(
            eeg_trace, spike_counts_I, spike_counts_C, chunk_spike_counts,
            Npy, Ninh, Ntc, Nre,
            slow_sos_200, fast_sos_200,
            duration_I_s=duration_I_s, duration_C_s=duration_C_s,
            i_start_idx=i_start_idx, i_end_idx=i_end_idx,
            c_start_idx=c_start_idx, c_end_idx=c_end_idx,
            fs_eeg=200.0,
        )
        return total_loss, info

    return single_sim_loss


# ============================================================================
# 4. GA BREEDING & OPERATORS
# ============================================================================
def update_archive(archive_list, new_candidate_w, new_candidate_fit, min_dist_dex=0.30, max_k=10):
    """
    Maintains top K=10 diverse solutions subject to minimum pairwise distance >= 0.30 dex.
    """
    for idx, arch in enumerate(archive_list):
        arch_params = arch['params'] if isinstance(arch, dict) else arch[0]
        arch_fit = arch['fitness'] if isinstance(arch, dict) else arch[1]
        dist = np.linalg.norm(new_candidate_w[FREE_PARAMS] - np.asarray(arch_params)[FREE_PARAMS])
        if dist < min_dist_dex:
            if float(new_candidate_fit) < float(arch_fit):
                archive_list[idx] = {'params': new_candidate_w.copy(), 'fitness': float(new_candidate_fit)}
            return archive_list

    archive_list.append({'params': new_candidate_w.copy(), 'fitness': float(new_candidate_fit)})
    archive_list.sort(key=lambda x: x['fitness'] if isinstance(x, dict) else x[1])
    return archive_list[:max_k]


def initialize_population(pop_size, init_mode='perturbed', warm_archive=None, seed=None):
    """
    Initializes population:
    - Free parameters (0..4) initialized via 'perturbed' or 'random'.
    - Frozen parameters (5..9) locked to reference defaults.
    """
    if seed is not None:
        np.random.seed(seed)

    ref = PARAM_DEFAULTS.copy()
    population = np.zeros((pop_size, NUM_PARAMS), dtype=np.float32)

    has_warm = (warm_archive is not None and len(warm_archive) > 0)
    if has_warm:
        print(f"Initializing population from warm-start archive ({len(warm_archive)} candidates)...")
        best_entry = warm_archive[0]
        best_params = np.asarray(best_entry['params'] if isinstance(best_entry, dict) else best_entry[0])

    for i in range(pop_size):
        for j in FROZEN_PARAMS:
            population[i, j] = ref[j]

        for j in FREE_PARAMS:
            span = PARAM_BOUNDS[j, 1] - PARAM_BOUNDS[j, 0]
            if has_warm:
                if i < len(warm_archive):
                    entry = warm_archive[i]
                    entry_params = np.asarray(entry['params'] if isinstance(entry, dict) else entry[0])
                    population[i, j] = entry_params[j]
                else:
                    best_val = best_params[j]
                    jitter = np.random.normal(0.0, 0.05 * span)
                    population[i, j] = np.clip(best_val + jitter, PARAM_BOUNDS[j, 0], PARAM_BOUNDS[j, 1])
            else:
                if i == 0 and init_mode == 'perturbed':
                    population[i, j] = ref[j]
                elif init_mode == 'perturbed':
                    sigma = 0.15 * span
                    population[i, j] = np.clip(ref[j] + np.random.normal(0, sigma), PARAM_BOUNDS[j, 0], PARAM_BOUNDS[j, 1])
                else:
                    population[i, j] = np.random.uniform(PARAM_BOUNDS[j, 0], PARAM_BOUNDS[j, 1])

    return population


def breed_next_generation(population, losses, pop_size, incumbent_ind, stagnant_counter=0):
    """
    Parameter-Aware GA Breeding Operator:
    - Elite preservation (top 15%, min 2: incumbent + generation best).
    - Tier 2: Fine Basin Polish (20% of slots) with small Gaussian mutations.
    - Tier 3: Global Exploration with Tournament selection, BLX crossover, and stagnation boosts.
    - Frozen parameters (5..9) strictly locked to defaults.
    """
    new_pop = np.zeros_like(population)
    sorted_idx = np.argsort(losses)
    elite_count = max(2, int(0.15 * pop_size))

    # 1. Elite preservation
    new_pop[0] = incumbent_ind.copy()
    for i in range(1, elite_count):
        new_pop[i] = population[sorted_idx[i - 1]].copy()

    is_mild_stagnant = (4 <= stagnant_counter < 8)
    is_severe_stagnant = (stagnant_counter >= 8)

    if is_severe_stagnant:
        print(f">>> Severe Stagnation (stag={stagnant_counter})! Applying 2.0x mutation boost and re-randomizing bottom 15% slots. <<<")
    elif is_mild_stagnant:
        print(f">>> Mild Stagnation (stag={stagnant_counter})! Applying 1.5x mutation boost to Tier 3. <<<")

    # 2. Tier 2: Fine Basin Polish (next ~20% slots)
    polish_count = max(1, int(0.20 * pop_size))
    polish_end = min(pop_size, elite_count + polish_count)
    p_mut_polish = 0.60

    for i in range(elite_count, polish_end):
        base_parent = new_pop[i % elite_count].copy()
        child = base_parent.copy()
        for p in FREE_PARAMS:
            span = PARAM_BOUNDS[p, 1] - PARAM_BOUNDS[p, 0]
            sigma_p = 0.03 * span
            if np.random.rand() < p_mut_polish:
                child[p] = np.clip(base_parent[p] + np.random.normal(0, sigma_p), PARAM_BOUNDS[p, 0], PARAM_BOUNDS[p, 1])

        for p in FROZEN_PARAMS:
            child[p] = PARAM_DEFAULTS[p]
        new_pop[i] = child

    # 3. Tier 3: Global Exploration & Joint BLX Crossover (remaining slots)
    blx_alpha = 0.30
    gamma_low, gamma_high = -blx_alpha, 1.0 + blx_alpha
    p_mut = 0.50

    for i in range(polish_end, pop_size):
        if is_severe_stagnant and i >= int(0.85 * pop_size):
            child = PARAM_DEFAULTS.copy()
            for p in FREE_PARAMS:
                child[p] = np.random.uniform(PARAM_BOUNDS[p, 0], PARAM_BOUNDS[p, 1])
            for p in FROZEN_PARAMS:
                child[p] = PARAM_DEFAULTS[p]
            new_pop[i] = child
            continue

        t1_idx = np.random.choice(pop_size, size=3, replace=False)
        p1_idx = t1_idx[np.argmin(losses[t1_idx])]

        t2_idx = np.random.choice(pop_size, size=3, replace=False)
        p2_idx = t2_idx[np.argmin(losses[t2_idx])]

        parent1 = population[p1_idx]
        parent2 = population[p2_idx]

        child = parent1.copy()
        for p in FREE_PARAMS:
            if np.random.rand() < 0.80:
                gamma = np.random.uniform(gamma_low, gamma_high)
                c_val = gamma * parent1[p] + (1.0 - gamma) * parent2[p]
            else:
                c_val = parent1[p] if np.random.rand() < 0.5 else parent2[p]

            span = PARAM_BOUNDS[p, 1] - PARAM_BOUNDS[p, 0]
            if is_severe_stagnant:
                mut_sigma = 0.24
            elif is_mild_stagnant:
                mut_sigma = 0.18
            else:
                mut_sigma = 0.12

            if np.random.rand() < p_mut:
                c_val += np.random.normal(0, mut_sigma * span)
            child[p] = np.clip(c_val, PARAM_BOUNDS[p, 0], PARAM_BOUNDS[p, 1])

        for p in FROZEN_PARAMS:
            child[p] = PARAM_DEFAULTS[p]

        new_pop[i] = child

    return new_pop


# ============================================================================
# 5. MAIN OPTIMIZATION RUNNER
# ============================================================================
def run_optimization(args):
    max_gens = args.generations
    pop_size = args.pop_size
    elite_size = max(2, int(0.15 * pop_size))
    duration_ms = args.duration if not args.small else 5000.0
    init_mode = args.init_mode

    out_dir = args.output if args.output else os.path.dirname(os.path.abspath(__file__))
    os.makedirs(out_dir, exist_ok=True)

    history_file = os.path.join(out_dir, "history_jaxley.pkl")
    archive_path = os.path.join(out_dir, "archive_jaxley.pkl")
    best_json_path = os.path.join(out_dir, "best_jaxley.json")
    detailed_report_path = os.path.join(out_dir, "detailed_report_jaxley.txt")
    csv_log_path = os.path.join(out_dir, "ga_log_jaxley.csv")

    print("=" * 80)
    print("JAXLEY GA OPTIMIZATION — UNIFIED INHERENT PIPELINE")
    print(f"Generations:               {max_gens}")
    print(f"Population Size:           {pop_size}")
    print(f"Elite Count / Fraction:    {elite_size} / {pop_size} ({elite_size/pop_size*100:.1f}%)")
    print(f"Simulation Duration:       {duration_ms/1000:.1f} s")
    print(f"Init Mode:                 {init_mode}")
    print(f"Active Parameters (Free):  {FREE_PARAM_NAMES}")
    print(f"Frozen Parameters:         {FROZEN_PARAM_NAMES}")
    print("=" * 80)

    env = build_simulation_env(duration_ms=duration_ms, is_small=args.small, seed=args.seed)
    single_loss_fn = build_single_sim_loss_fn(env, duration_ms=duration_ms)
    eval_batch_jit = jax.jit(jax.vmap(single_loss_fn, in_axes=(0, None)))

    print(f"Pregenerating stimulus for single training seed: {args.seed}...")
    stimulus_all = pregenerate_stimulus_single_seed(
        duration_ms, env['dt'], len(env['py_soma_cols']), len(env['in_soma_cols']),
        len(env['tc_soma_cols']), len(env['re_soma_cols']), True, args.seed,
        env['params_dict'], env['py_dend_area'], env['tc_area_cm2'], env['re_area_cm2']
    )

    start_gen = 0
    history = []
    archive = []
    stagnant_counter = 0
    best_fitness_history = []
    incumbent_fit = float('inf')
    incumbent_ind = None
    incumbent_info = None
    population = None
    warm_archive = None

    resume_target = None
    if getattr(args, 'resume', False) and os.path.exists(history_file):
        resume_target = history_file
    elif args.resume_from and os.path.exists(args.resume_from):
        resume_target = args.resume_from

    ref = PARAM_DEFAULTS.copy()

    if resume_target:
        try:
            with open(resume_target, 'rb') as f:
                loaded_obj = pickle.load(f)

            if isinstance(loaded_obj, list) and len(loaded_obj) > 0 and isinstance(loaded_obj[-1], dict) and 'population' in loaded_obj[-1]:
                history = loaded_obj
                last_item = history[-1]
                pop_key = 'next_population' if 'next_population' in last_item else 'population'
                population = np.array(last_item[pop_key], dtype=np.float32)
                if population.shape[0] != pop_size:
                    print(f"Notice: Auto-restoring population size ({population.shape[0]}) from checkpoint.")
                    pop_size = population.shape[0]
                    elite_size = max(2, int(0.15 * pop_size))
                start_gen = last_item['generation']
                raw_archive = last_item.get('archive', archive)
                archive = [
                    {'params': np.array(e['params'], dtype=np.float32), 'fitness': float(e['fitness'])}
                    if isinstance(e, dict) else {'params': np.array(e[0], dtype=np.float32), 'fitness': float(e[1])}
                    for e in raw_archive
                ]
                incumbent_fit = last_item.get('incumbent_fit', last_item.get('best_fitness', float('inf')))
                if 'incumbent_ind' in last_item:
                    incumbent_ind = np.array(last_item['incumbent_ind'], dtype=np.float32)
                else:
                    incumbent_ind = population[0].copy()
                if 'incumbent_info' in last_item:
                    incumbent_info = last_item['incumbent_info']
                best_fitness_history = [float(item.get('gen_best_fitness', item.get('best_fitness', float('inf')))) for item in history]

                if 'stagnant_counter' in last_item:
                    stagnant_counter = int(last_item['stagnant_counter'])
                else:
                    current_best = incumbent_fit
                    stagnant_counter = 0
                    for item in reversed(history[:-1]):
                        if abs(item.get('best_fitness', item.get('incumbent_fit', float('inf'))) - current_best) < 1e-4:
                            stagnant_counter += 1
                        else:
                            break
                print(f"\n[Resumed] Loaded checkpoint from {resume_target}: Generation {start_gen}/{max_gens}, Incumbent Fitness: {incumbent_fit:.6f}, Stagnation Counter: {stagnant_counter}")

            elif isinstance(loaded_obj, list) and len(loaded_obj) > 0 and (
                (isinstance(loaded_obj[0], dict) and 'params' in loaded_obj[0]) or isinstance(loaded_obj[0], (tuple, list))
            ):
                print(f"Warm-starting population from archive: {resume_target}")
                warm_archive = loaded_obj
        except Exception as e:
            print(f"Error loading resume file {resume_target}: {e}. Initializing fresh population.")
            population = None

    if population is None:
        population = initialize_population(
            pop_size, init_mode=init_mode,
            warm_archive=warm_archive, seed=args.seed
        )
        incumbent_ind = population[0].copy()

    if start_gen >= max_gens:
        print(f"\n[Notice] Already completed all {start_gen}/{max_gens} generations in {history_file}.")
        return

    if start_gen == 0:
        with open(csv_log_path, "w") as f_log:
            f_log.write("generation,best_fitness,mean_fitness,incumbent_fitness,max_v,stagnant_flag,seconds\n")

    print("\nCompiling JAX parallel simulation and feature extraction graph...")
    t_comp_start = time.time()
    pop_jax = jnp.asarray(population, dtype=DTYPE)
    losses_jax, info_comp_jax = eval_batch_jit(pop_jax, stimulus_all)
    losses_jax.block_until_ready()
    print(f"JAX Graph Compilation completed in {time.time() - t_comp_start:.1f} s.")

    if start_gen > 0 and incumbent_info is None and incumbent_ind is not None:
        inc_pop = np.tile(incumbent_ind, (pop_size, 1))
        inc_jax = jnp.asarray(inc_pop, dtype=DTYPE)
        _, inc_info_jax = eval_batch_jit(inc_jax, stimulus_all)
        info_np = {k: np.asarray(v) for k, v in inc_info_jax.items()}
        incumbent_info = {k: float(info_np[k][0]) for k in info_np.keys()}

    print("\n--- OPTIMIZATION LOOP STARTING ---")

    status_str = "COMPLETED"
    adv_reason = f"Completed max generations ({max_gens})"
    gens_run_count = 0

    for gen in range(start_gen + 1, max_gens + 1):
        t_gen_start = time.time()
        gens_run_count += 1

        population[:, FROZEN_PARAMS] = ref[FROZEN_PARAMS]

        pop_jax = jnp.asarray(population, dtype=DTYPE)
        losses_jax, info_jax = eval_batch_jit(pop_jax, stimulus_all)
        losses_jax.block_until_ready()

        losses = np.array(losses_jax)
        losses = np.where(np.isnan(losses), float('inf'), losses)

        info_np = {k: np.asarray(v) for k, v in info_jax.items()}
        info_list = [{k: float(info_np[k][i]) for k in info_np.keys()} for i in range(pop_size)]

        fit_tot = losses.copy()

        best_gen_idx = int(np.argmin(fit_tot))
        best_gen_fit = fit_tot[best_gen_idx]
        best_gen_ind = population[best_gen_idx].copy()
        best_info = info_list[best_gen_idx]

        improved = False
        if gen == start_gen + 1 and incumbent_fit == float('inf'):
            incumbent_ind = best_gen_ind.copy()
            incumbent_fit = best_gen_fit
            incumbent_info = best_info.copy()
            stagnant_counter = 0
            improved = True
        elif best_gen_fit < incumbent_fit - 1e-4:
            incumbent_ind = best_gen_ind.copy()
            incumbent_fit = best_gen_fit
            incumbent_info = best_info.copy()
            stagnant_counter = 0
            improved = True
        else:
            stagnant_counter += 1

        top_idx = np.argsort(fit_tot)[:10]
        for k in top_idx:
            archive = update_archive(archive, population[k], fit_tot[k])

        gen_sec = time.time() - t_gen_start

        if stagnant_counter >= 8:
            mode_str = f"SEVERE-STAGNATION (stag={stagnant_counter})"
        elif stagnant_counter >= 4:
            mode_str = f"MILD-STAGNATION (stag={stagnant_counter})"
        else:
            mode_str = "BLX-Scaled"

        impr_str = "[NEW BEST!]" if improved else "[INCUMBENT PRESERVED]"
        target_loss = args.loss_threshold
        status_metric = f"Target (L<={target_loss:.2f}): {'MET' if incumbent_fit <= target_loss else 'IN PROGRESS'}"
        print(f"Gen {gen:2d}/{max_gens} [{gen_sec:4.1f}s] Incumbent: {incumbent_fit:7.4f} {impr_str} | Gen Best: {best_gen_fit:7.4f} | max_v: {best_info['max_v']:.3f} | {status_metric} | Mode: {mode_str}")

        report_ind = incumbent_ind if improved else best_gen_ind
        report_info = incumbent_info if improved else best_info
        gen_report_str, _, _ = format_feature_report_numpy(report_info, params_log10=report_ind)
        print(gen_report_str)

        with open(csv_log_path, "a") as f_log:
            f_log.write(f"{gen},{best_gen_fit:.6f},{fit_tot.mean():.6f},{incumbent_fit:.6f},{best_info['max_v']:.4f},{stagnant_counter},{gen_sec:.2f}\n")

        best_fitness_history.append(best_gen_fit)

        early_stop = False
        if incumbent_fit <= args.loss_threshold:
            adv_desc = f"loss <= {args.loss_threshold:.2f}"
            print(f"\n  => TARGET LOSS ACHIEVED via {adv_desc}.")
            adv_reason = adv_desc
            status_str = "TARGET_MET"
            early_stop = True

        if not early_stop:
            advanced_b = False
            if len(best_fitness_history) >= 25:
                rel_impr = (best_fitness_history[-25] - best_fitness_history[-1]) / max(abs(best_fitness_history[-25]), 1e-6)
                if rel_impr < 0.01:
                    advanced_b = True

            if advanced_b and gen >= 40:
                print(f"\n  [Warning] Stopped via stagnation check (<1% improvement over 25 gens).")
                adv_reason = "stagnation <1% over 25 gens"
                status_str = "STAGNATION_HALT"
                early_stop = True

        next_population = breed_next_generation(
            population, fit_tot, pop_size,
            incumbent_ind, stagnant_counter=stagnant_counter
        )

        step_data = {
            'generation': gen,
            'best_fitness': float(incumbent_fit),
            'gen_best_fitness': float(best_gen_fit),
            'incumbent_fit': float(incumbent_fit),
            'incumbent_ind': incumbent_ind.tolist(),
            'incumbent_info': incumbent_info,
            'init_mode': init_mode,
            'population': population.tolist(),
            'next_population': next_population.tolist(),
            'best_params': best_gen_ind.tolist(),
            'archive': archive,
            'stagnant_counter': int(stagnant_counter),
            'time': gen_sec,
        }
        history.append(step_data)

        ckpt_interval = max(1, int(getattr(args, 'checkpoint_interval', 1)))
        if early_stop or (gen % ckpt_interval == 0) or (gen == max_gens):
            with open(history_file, "wb") as f_hist:
                pickle.dump(history, f_hist)
            with open(archive_path, "wb") as f_arch:
                pickle.dump(archive, f_arch)

        if early_stop:
            break

        population = next_population

    with open(archive_path, "wb") as f_arch:
        pickle.dump(archive, f_arch)

    final_info = incumbent_info if incumbent_info is not None else best_info
    report_str, param_list, feature_records = format_feature_report_numpy(final_info, params_log10=incumbent_ind)
    print("\n" + report_str)

    with open(detailed_report_path, "w") as f_rep:
        f_rep.write(report_str)

    best_data = {
        'status': status_str,
        'best_fitness': float(incumbent_fit),
        'max_v': float(final_info['max_v']),
        'best_params_log10': incumbent_ind.tolist(),
        'best_params_linear': (10.0**incumbent_ind).tolist(),
        'param_names': PARAM_NAMES,
        'parameters': param_list,
        'features_breakdown': feature_records,
    }
    def default_json_serializer(obj):
        if isinstance(obj, (np.floating, np.float32, np.float64)):
            return float(obj)
        if isinstance(obj, (np.integer, np.int32, np.int64)):
            return int(obj)
        if isinstance(obj, np.ndarray):
            return obj.tolist()
        raise TypeError(f"Object of type {type(obj)} is not JSON serializable")

    with open(best_json_path, "w") as f_json:
        json.dump(best_data, f_json, indent=2, default=default_json_serializer)

    print("\n" + "=" * 80)
    print("JAXLEY GA OPTIMIZATION COMPLETED")
    print(f"Archive saved to {archive_path} ({len(archive)} candidates)")
    print(f"Detailed feature report saved to {detailed_report_path}")
    print(f"Best parameters and feature breakdown saved to {best_json_path}")
    print("=" * 80)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description="Optimize Thalamocortical parameters with Jaxley GA.")
    parser.add_argument('--generations', '-g', type=int, default=30, help="Number of GA generations (default: 30)")
    parser.add_argument('--pop-size', type=int, default=64, help="Population size (default: 64)")
    parser.add_argument('--duration', type=float, default=30000.0, help="Simulation duration in ms (default: 30000.0)")
    parser.add_argument('--init-mode', type=str, default='perturbed', choices=['perturbed', 'random'], help="Parameter initialization mode: 'perturbed' or 'random'")
    parser.add_argument('--loss-threshold', type=float, default=1.0, help="Loss threshold for early completion (default: 1.0)")
    parser.add_argument('--checkpoint-interval', type=int, default=1, help="Save history/archive checkpoint every N generations (default: 1)")
    parser.add_argument('--resume', action='store_true', help="Resume optimization from the last history checkpoint")
    parser.add_argument('--resume-from', type=str, default=None, help="Path to archive.pkl or history.pkl to resume from")
    parser.add_argument('--output', type=str, default=None, help="Output directory for results and logs")
    parser.add_argument('--small', action='store_true', help="Small network mode for fast local testing")
    parser.add_argument('--seed', type=int, default=64, help="Random seed (default: 64)")
    parser.add_argument('--gpu', action='store_true', help="Target GPU execution by forcing JAX platform name to gpu")

    args, unknown = parser.parse_known_args()

    if args.gpu:
        jax.config.update("jax_platform_name", "gpu")
    else:
        jax.config.update("jax_platform_name", "cpu")

    run_optimization(args)
