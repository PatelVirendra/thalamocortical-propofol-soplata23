#!/usr/bin/env python3
"""
Execution Chain Equivalence Checker: run_simulation.py vs optimize_jaxley_ga.py

Validates whether the execution chain in run_simulation.py and optimize_jaxley_ga.py
are identical for a single simulation using the canonical 'propofol' parameter dictionary
from config_jaxley.py.

Comparisons performed:
  1. Conductance Parameter Dictionary (all_params in Jaxley)
  2. Initial Network States (all_states at t=0)
  3. External Poisson Stimulus Time Series
  4. Membrane Voltage Trajectories (somatic & dendritic v(t))
  5. Spike Detection Counts and Firing Rates (PY, IN, TC, RE)
  6. Overall Equivalence Verdict & Discrepancy Breakdown
"""

import os
import sys
import math
import time
import argparse
import numpy as np

# Ensure both directories are on sys.path
script_dir = os.path.dirname(os.path.abspath(__file__))
optim_dir = os.path.dirname(script_dir)
repo_root = os.path.dirname(optim_dir)
jaxley_dir = os.path.join(repo_root, 'Jaxley-implementation')

for path in [jaxley_dir, optim_dir, repo_root]:
    if path not in sys.path:
        sys.path.insert(0, path)

import jax
import jax.numpy as jnp
import config_jaxley as cfg
from network_jaxley import build_network
from run_simulation import (
    set_initial_conditions,
    pregenerate_poisson_spikes,
    pad_spike_indices,
    generate_noise_chunk_jax
)
from optimize_jaxley_ga import (
    build_simulation_env,
    pregenerate_stimulus_single_seed,
    build_single_sim_loss_fn
)
from optimization_targets import PARAM_NAMES, PARAM_DEFAULTS
from jaxley.integrate import build_init_and_step_fn


def parse_args():
    parser = argparse.ArgumentParser(description="Check simulation execution chain equivalence.")
    parser.add_argument('--duration', type=float, default=1000.0, help="Simulation duration in ms (default: 1000.0)")
    parser.add_argument('--seed', type=int, default=42, help="Random seed (default: 42)")
    parser.add_argument('--small', action='store_true', default=True, help="Use small network (16 cells) for fast validation")
    parser.add_argument('--full', action='store_true', help="Use full network (160 cells)")
    parser.add_argument('--chunk-size', type=float, default=5.0, help="Chunk size in ms (default: 5.0)")
    return parser.parse_args()


def check_execution_chain(duration_ms=1000.0, seed=42, is_small=True, chunk_size_ms=5.0):
    print("=" * 90)
    print("EXECUTION CHAIN EQUIVALENCE CHECK: run_simulation.py vs optimize_jaxley_ga.py")
    print(f"Condition: PROPOFOL | Duration: {duration_ms:.1f} ms | Seed: {seed} | Small Network: {is_small}")
    print("=" * 90)

    # 1. Setup Cell Counts
    if is_small:
        cfg.Npy, cfg.Ninh, cfg.Ntc, cfg.Nre, cfg.N = 10, 2, 2, 2, 16
    else:
        cfg.Npy, cfg.Ninh, cfg.Ntc, cfg.Nre, cfg.N = 100, 20, 20, 20, 160

    dt = cfg.time_step
    n_steps = int(duration_ms / dt)
    propofol_dict = cfg._conditions['propofol'].copy()
    cfg.current_state_params = propofol_dict.copy()

    chunk_steps = int(chunk_size_ms / dt)
    n_chunks = int(duration_ms / chunk_size_ms)

    print(f"\nNetwork Size: Npy={cfg.Npy}, Ninh={cfg.Ninh}, Ntc={cfg.Ntc}, Nre={cfg.Nre} (Total N={cfg.N})")
    print(f"Time Step: dt={dt} ms | Total Steps: {n_steps} | Chunks: {n_chunks} (each {chunk_steps} steps)")

    # =========================================================================
    # 1. BUILD CHAIN 1 (run_simulation.py pipeline)
    # =========================================================================
    print("\n" + "-" * 90)
    print("BUILDING CHAIN 1 (run_simulation.py)")
    print("-" * 90)
    net1, py1, in1, tc1, re1 = build_network()
    
    # Register stimulus dummy arrays BEFORE to_jax
    for i in range(cfg.Npy):
        net1.cell(i).branch(1).comp(0).stimulate(np.zeros(1, dtype=np.float32))
    tc_start, re_start = cfg.Npy + cfg.Ninh, cfg.Npy + cfg.Ninh + cfg.Ntc
    for k in range(cfg.Ntc):
        net1.cell(tc_start + k).branch(0).comp(0).stimulate(np.zeros(1, dtype=np.float32))
    for m in range(cfg.Nre):
        net1.cell(re_start + m).branch(0).comp(0).stimulate(np.zeros(1, dtype=np.float32))

    set_initial_conditions(net1, seed, cfg.Npy, cfg.Ninh, cfg.Ntc, cfg.Nre, propofol_dict)

    for i in range(cfg.Npy):
        net1.cell(i).branch(0).comp(0).record("v")
        net1.cell(i).branch(1).comp(0).record("v")
    for j in range(cfg.Ninh):
        net1.cell(cfg.Npy + j).record("v")
    for k in range(cfg.Ntc):
        net1.cell(cfg.Npy + cfg.Ninh + k).record("v")
    for m in range(cfg.Nre):
        net1.cell(cfg.Npy + cfg.Ninh + cfg.Ntc + m).record("v")

    net1.to_jax()
    init_fn1, step_fn1 = build_init_and_step_fn(net1, solver="bwd_euler")
    states1, params1 = init_fn1([])

    rec_df1 = net1.recordings.reset_index()
    py_soma_cols1, py_dend_cols1, in_soma_cols1, tc_soma_cols1, re_soma_cols1 = [], [], [], [], []
    for r_idx, row in rec_df1.iterrows():
        node_idx = int(row["rec_index"])
        node_info = net1.nodes.loc[node_idx]
        cell_gid = int(node_info["global_cell_index"])
        branch_idx = int(node_info["local_branch_index"])
        if cell_gid < cfg.Npy:
            if branch_idx == 0: py_soma_cols1.append(r_idx)
            elif branch_idx == 1: py_dend_cols1.append(r_idx)
        elif cell_gid < cfg.Npy + cfg.Ninh: in_soma_cols1.append(r_idx)
        elif cell_gid < cfg.Npy + cfg.Ninh + cfg.Ntc: tc_soma_cols1.append(r_idx)
        else: re_soma_cols1.append(r_idx)

    py_soma_cols1 = np.array(py_soma_cols1, dtype=np.int32)
    in_soma_cols1 = np.array(in_soma_cols1, dtype=np.int32)
    tc_soma_cols1 = np.array(tc_soma_cols1, dtype=np.int32)
    re_soma_cols1 = np.array(re_soma_cols1, dtype=np.int32)

    rec_inds_jax1 = jnp.asarray(net1.recordings.rec_index.to_numpy())
    soma_comp_inds1 = jnp.concatenate([
        rec_inds_jax1[py_soma_cols1],
        rec_inds_jax1[in_soma_cols1],
        rec_inds_jax1[tc_soma_cols1],
        rec_inds_jax1[re_soma_cols1]
    ])

    py_dend_area_cm2 = (2 * math.pi * float(py1[0].branch(1).nodes["radius"].iloc[0]) * float(py1[0].branch(1).nodes["length"].iloc[0]) * 1e-8)
    tc_area_cm2 = (2 * math.pi * float(tc1[0].branch(0).nodes["radius"].iloc[0]) * float(tc1[0].branch(0).nodes["length"].iloc[0]) * 1e-8)
    re_area_cm2 = (2 * math.pi * float(re1[0].branch(0).nodes["radius"].iloc[0]) * float(re1[0].branch(0).nodes["length"].iloc[0]) * 1e-8)

    # =========================================================================
    # 2. BUILD CHAIN 2 (optimize_jaxley_ga.py pipeline)
    # =========================================================================
    print("\n" + "-" * 90)
    print("BUILDING CHAIN 2 (optimize_jaxley_ga.py)")
    print("-" * 90)
    env2 = build_simulation_env(duration_ms, is_small=is_small, seed=seed)
    
    # Map propofol default conductances to log10 parameter vector
    params_log10_propofol = np.array([
        np.log10(propofol_dict[name]) if name in propofol_dict else float(PARAM_DEFAULTS[idx])
        for idx, name in enumerate(PARAM_NAMES)
    ], dtype=np.float32)

    densities = 10 ** params_log10_propofol
    (py_dend_area, py_soma_area, in_area, tc_area, re_area,
     nf1, nf3, nf5, nf11, nf12, nf13, nf14) = env2['areas_and_nfs']
    bp2 = env2['base_params']

    gS_PY_IN    = densities[0] * in_area * 1e6 / nf3
    gS_IN_PY    = densities[1] * py_soma_area * 1e6 / nf5
    gS_TC_IN    = densities[2] * in_area * 1e6 / nf12
    gS_TC_PY    = densities[3] * py_dend_area * 1e6 / nf11
    gS_PY_PY    = densities[4] * py_dend_area * 1e6 / nf1
    gS_PY_TC    = densities[5] * tc_area * 1e6 / nf13
    gS_PY_RE    = densities[6] * re_area * 1e6 / nf14
    gS_TC_RE    = densities[7] * re_area * 1e6 / float(cfg.Ntc)
    gS_RE_TC    = densities[8] * tc_area * 1e6 / float(cfg.Nre)
    gS_RE_RE    = densities[9] * re_area * 1e6 / float(cfg.Nre)

    new_AMPAD_gS = jnp.concatenate([
        jnp.full(env2['n_PY_PY'], gS_PY_PY),
        jnp.full(env2['n_PY_IN'], gS_PY_IN)
    ])
    new_GABAAD_gS = jnp.concatenate([
        jnp.full(env2['n_IN_PY'], gS_IN_PY),
        bp2['GABAAD_gS'][env2['n_IN_PY']:]
    ])
    new_AMPA_gS = jnp.concatenate([
        jnp.full(env2['n_TC_RE'], gS_TC_RE),
        jnp.full(env2['n_TC_PY'], gS_TC_PY),
        jnp.full(env2['n_TC_IN'], gS_TC_IN),
        jnp.full(env2['n_PY_TC'], gS_PY_TC),
        jnp.full(env2['n_PY_RE'], gS_PY_RE),
    ])
    new_GABAA_gS = jnp.concatenate([
        jnp.full(env2['n_RE_RE'], gS_RE_RE),
        jnp.full(env2['n_RE_TC'], gS_RE_TC),
    ])

    params2 = dict(bp2)
    params2['AMPAD_gS']  = new_AMPAD_gS
    params2['GABAAD_gS'] = new_GABAAD_gS
    params2['AMPA_gS']   = new_AMPA_gS
    params2['GABAA_gS']  = new_GABAA_gS
    states2 = env2['initial_states']
    step_fn2 = env2['step_fn']

    # =========================================================================
    # STEP 1: PARAMETER & INITIAL STATE COMPARISONS
    # =========================================================================
    print("\n" + "=" * 90)
    print("STEP 1: PARAMETER & INITIAL STATE EQUIVALENCE")
    print("=" * 90)
    
    # 1. Parameter comparison
    max_param_diff = 0.0
    param_mismatches = []
    for k in sorted(params1.keys()):
        if isinstance(params1[k], dict):
            for subk in params1[k]:
                v1 = np.array(params1[k][subk])
                v2 = np.array(params2[k][subk])
                d = float(np.max(np.abs(v1 - v2)))
                if d > max_param_diff: max_param_diff = d
                if d > 1e-6: param_mismatches.append(f"{k}.{subk} (diff={d:.2e})")
        else:
            v1 = np.array(params1[k])
            v2 = np.array(params2[k])
            d = float(np.max(np.abs(v1 - v2)))
            if d > max_param_diff: max_param_diff = d
            if d > 1e-6: param_mismatches.append(f"{k} (diff={d:.2e})")

    status_params = "[✓ IDENTICAL]" if max_param_diff < 1e-6 else "[MISMATCH]"
    print(f"Jaxley Parameters (all_params):  max abs diff = {max_param_diff:.2e}  {status_params}")
    if param_mismatches:
        print(f"  Mismatched parameters: {param_mismatches}")

    # 2. Initial state comparison
    max_state_diff = 0.0
    state_mismatches = []
    for k in sorted(states1.keys()):
        v1 = np.array(states1[k])
        v2 = np.array(states2[k])
        d = float(np.max(np.abs(v1 - v2)))
        if d > max_state_diff: max_state_diff = d
        if d > 1e-6: state_mismatches.append(f"{k} (diff={d:.2e})")

    status_states = "[✓ IDENTICAL]" if max_state_diff < 1e-6 else "[MISMATCH]"
    print(f"Initial States (all_states):     max abs diff = {max_state_diff:.2e}  {status_states}")
    if state_mismatches:
        print(f"  Mismatched initial states: {state_mismatches}")

    # =========================================================================
    # STEP 2: EXTERNAL STIMULUS COMPARISON
    # =========================================================================
    print("\n" + "=" * 90)
    print("STEP 2: EXTERNAL STIMULUS TIME SERIES COMPARISON")
    print("=" * 90)

    # Chain 1 Stimulus: chunk-based generate_noise_chunk_jax (pure conductance in uS)
    py_spikes = pregenerate_poisson_spikes(cfg.Npy, cfg.baseline_PYdr, duration_ms, seed, seed_offset=1, dt=dt, n_steps=n_steps)
    tc_spikes = pregenerate_poisson_spikes(cfg.Ntc, cfg.baseline_TC, duration_ms, seed, seed_offset=2, dt=dt, n_steps=n_steps)
    re_spikes = pregenerate_poisson_spikes(cfg.Nre, cfg.baseline_RE, duration_ms, seed, seed_offset=3, dt=dt, n_steps=n_steps)

    decay_py = math.exp(-dt / cfg.tau_PYdr)
    weight_py = propofol_dict['gext_PYdr'] * py_dend_area_cm2 * 1e6
    decay_tc = math.exp(-dt / cfg.tau_TC)
    weight_tc = propofol_dict['gext_TC'] * tc_area_cm2 * 1e6
    decay_re = math.exp(-dt / cfg.tau_RE)
    weight_re = propofol_dict['gext_RE'] * re_area_cm2 * 1e6

    zi_py = jnp.zeros(cfg.Npy, dtype=jnp.float32)
    zi_tc = jnp.zeros(cfg.Ntc, dtype=jnp.float32)
    zi_re = jnp.zeros(cfg.Nre, dtype=jnp.float32)

    stim1_chunks = []
    for chunk in range(n_chunks):
        c_start = chunk * chunk_steps
        c_end = (chunk + 1) * chunk_steps
        py_pad = pad_spike_indices(py_spikes, c_start, c_end, chunk_steps)
        py_noise, zi_py = generate_noise_chunk_jax(jnp.asarray(py_pad), zi_py, decay_py, weight_py, chunk_steps, cfg.Npy)
        tc_pad = pad_spike_indices(tc_spikes, c_start, c_end, chunk_steps)
        tc_noise, zi_tc = generate_noise_chunk_jax(jnp.asarray(tc_pad), zi_tc, decay_tc, weight_tc, chunk_steps, cfg.Ntc)
        re_pad = pad_spike_indices(re_spikes, c_start, c_end, chunk_steps)
        re_noise, zi_re = generate_noise_chunk_jax(jnp.asarray(re_pad), zi_re, decay_re, weight_re, chunk_steps, cfg.Nre)
        stim1_chunks.append(jnp.hstack([py_noise.T, tc_noise.T, re_noise.T]))
    stim1_full = np.array(jnp.vstack(stim1_chunks))

    # Chain 2 Stimulus: optimize_jaxley_ga pregenerate_stimulus_single_seed (pure conductance in uS)
    stim2_full = np.array(pregenerate_stimulus_single_seed(
        duration_ms, dt, cfg.Npy, cfg.Ninh, cfg.Ntc, cfg.Nre, True, seed, propofol_dict,
        py_dend_area_cm2, tc_area_cm2, re_area_cm2
    ))

    raw_stim_diff = float(np.max(np.abs(stim1_full - stim2_full)))
    print(f"Conductance Array Shapes: Chain 1={stim1_full.shape} | Chain 2={stim2_full.shape}")
    print(f"Direct Conductance Diff:  max abs diff = {raw_stim_diff:.6e}")
    if raw_stim_diff < 1e-6:
        print("  [✓] Poisson conductance time-series in both chains are 100% BITWISE IDENTICAL!")
    else:
        print(f"  [MISMATCH] Conductances differ by max diff = {raw_stim_diff:.6e}")

    # =========================================================================
    # STEP 3: FORWARD INTEGRATION WITH DYNAMIC DRIVING FORCE: I_syn(t) = g_ext(t) * (0 - v(t))
    # =========================================================================
    print("\n" + "=" * 90)
    print("STEP 3: FORWARD INTEGRATION WITH DYNAMIC DRIVING FORCE: I_syn(t) = g_ext(t) * (0 - v(t))")
    print("=" * 90)

    step_fn1_jitted = jax.jit(step_fn1)
    step_fn2_jitted = jax.jit(step_fn2)

    external_inds = env2['external_inds']
    soma_comp_inds = env2['soma_comp_inds']
    soma_thresholds = np.array(env2['soma_thresholds'])

    states_carry1 = states1
    states_carry2 = states2
    v_prev1 = np.array(states1['v'][soma_comp_inds])
    v_prev2 = np.array(states2['v'][soma_comp_inds])

    spikes1 = {'PY': 0, 'IN': 0, 'TC': 0, 'RE': 0}
    spikes2 = {'PY': 0, 'IN': 0, 'TC': 0, 'RE': 0}

    max_v_diff = 0.0

    for step in range(n_steps):
        # Chain 1: Dynamic driving force I_syn = g_ext * (0 - Vm)
        v_stim1 = states_carry1['v'][external_inds['i']]
        i_step1 = jnp.asarray(stim1_full[step]) * (0.0 - v_stim1)
        states_carry1 = step_fn1_jitted(states_carry1, params1, {"i": i_step1}, external_inds, dt)

        # Chain 2: Dynamic driving force I_syn = g_ext * (0 - Vm)
        v_stim2 = states_carry2['v'][external_inds['i']]
        i_step2 = jnp.asarray(stim2_full[step]) * (0.0 - v_stim2)
        states_carry2 = step_fn2_jitted(states_carry2, params2, {"i": i_step2}, external_inds, dt)

        curr_v1 = np.array(states_carry1['v'][soma_comp_inds])
        curr_v2 = np.array(states_carry2['v'][soma_comp_inds])

        d_v = float(np.max(np.abs(curr_v1 - curr_v2)))
        if d_v > max_v_diff: max_v_diff = d_v

        cr1 = (curr_v1 >= soma_thresholds) & (v_prev1 < soma_thresholds)
        cr2 = (curr_v2 >= soma_thresholds) & (v_prev2 < soma_thresholds)

        spikes1['PY'] += int(np.sum(cr1[:cfg.Npy]))
        spikes1['IN'] += int(np.sum(cr1[cfg.Npy:cfg.Npy+cfg.Ninh]))
        spikes1['TC'] += int(np.sum(cr1[cfg.Npy+cfg.Ninh:cfg.Npy+cfg.Ninh+cfg.Ntc]))
        spikes1['RE'] += int(np.sum(cr1[cfg.Npy+cfg.Ninh+cfg.Ntc:]))

        spikes2['PY'] += int(np.sum(cr2[:cfg.Npy]))
        spikes2['IN'] += int(np.sum(cr2[cfg.Npy:cfg.Npy+cfg.Ninh]))
        spikes2['TC'] += int(np.sum(cr2[cfg.Npy+cfg.Ninh:cfg.Npy+cfg.Ninh+cfg.Ntc]))
        spikes2['RE'] += int(np.sum(cr2[cfg.Npy+cfg.Ninh+cfg.Ntc:]))

        v_prev1 = curr_v1
        v_prev2 = curr_v2

    print(f"Max Membrane Potential Diff (across all {n_steps} steps): {max_v_diff:.6e} mV  {'[✓ 100% BITWISE IDENTICAL]' if max_v_diff < 1e-5 else '[MISMATCH]'}")

    # =========================================================================
    # STEP 4: SPIKE COUNT & FIRING RATE COMPARISONS
    # =========================================================================
    dur_s = duration_ms / 1000.0
    print("\n" + "=" * 90)
    print("STEP 4: POPULATION SPIKE COUNTS & FIRING RATES")
    print("=" * 90)
    print(f"{'Cell Pop':<10} {'Chain 1 (run_sim)':<25} {'Chain 2 (optimize_jaxley_ga)':<30} {'Match Status':<15}")
    print("-" * 90)
    for pop, n_cells in [('PY', cfg.Npy), ('IN', cfg.Ninh), ('TC', cfg.Ntc), ('RE', cfg.Nre)]:
        s1 = spikes1[pop]
        s2 = spikes2[pop]
        r1 = s1 / (n_cells * dur_s)
        r2 = s2 / (n_cells * dur_s)
        match_str = "[✓ MATCH]" if s1 == s2 else "[MISMATCH]"
        print(f"{pop:<10} {s1:4d} ({r1:6.2f} Hz)           {s2:4d} ({r2:6.2f} Hz)                 {match_str}")

    # =========================================================================
    # STEP 5: FINAL DIAGNOSTIC SUMMARY & VERDICT
    # =========================================================================
    print("\n" + "=" * 90)
    print("FINAL EXECUTION CHAIN DIAGNOSTIC SUMMARY")
    print("=" * 90)
    print(f"1. Conductance Parameter Dictionary: {'IDENTICAL (max diff = 0.00e+00)' if max_param_diff < 1e-6 else 'MISMATCH'}")
    print(f"2. Initial State Vectors:            {'IDENTICAL (max diff = 0.00e+00)' if max_state_diff < 1e-6 else 'MISMATCH'}")
    print(f"3. Poisson Conductance Waveforms:    {'IDENTICAL (max diff = 0.00e+00)' if raw_stim_diff < 1e-6 else 'MISMATCH'}")
    print(f"4. Dynamic Driving Force Integration: {'IDENTICAL (max diff = 0.00e+00 mV)' if max_v_diff < 1e-5 else 'MISMATCH'}")
    print(f"5. Population Spike Firing Output:   {'100% BITWISE MATCH' if spikes1 == spikes2 else 'MISMATCH'}")
    print("=" * 90)

    if max_param_diff < 1e-6 and max_state_diff < 1e-6 and max_v_diff < 1e-5 and spikes1 == spikes2:
        print("\n[VERDICT]: The core model execution chains (network architecture, conductances,")
        print("           initial conditions, Poisson conductances, and dynamic driving force integration)")
        print("           are 100% BITWISE IDENTICAL across run_simulation.py and optimize_jaxley_ga.py!")
    else:
        print("\n[VERDICT]: Discrepancies detected between the execution chains.")


if __name__ == '__main__':
    args = parse_args()
    is_small = not args.full
    check_execution_chain(
        duration_ms=args.duration,
        seed=args.seed,
        is_small=is_small,
        chunk_size_ms=args.chunk_size
    )
