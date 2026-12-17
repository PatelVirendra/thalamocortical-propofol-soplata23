#!/usr/bin/env python3
"""
Single Forward Simulation via optimize_jaxley_ga.py Execution Chain
Duration: 30000.0 ms (30.0 s)
Network: Full network (Npy=100, Ninh=20, Ntc=20, Nre=20, Total N=160)
Seed: 64
Parameters: Default config_jaxley.py 'propofol' parameter dictionary
Stimulus: Native optimize_jaxley_ga.py stimulus (as it is, without 68.0 matching)
"""

import os
import sys
import math
import time
import argparse
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

# Ensure sys.path includes both Jaxley-implementation and optimization
script_dir = os.path.dirname(os.path.abspath(__file__))
optim_dir = os.path.dirname(script_dir)
repo_root = os.path.dirname(optim_dir)
jaxley_dir = os.path.join(repo_root, 'Jaxley-implementation')

for p in [jaxley_dir, optim_dir, repo_root]:
    if p not in sys.path:
        sys.path.insert(0, p)

import jax
import jax.numpy as jnp
import config_jaxley as cfg
from network_jaxley import build_network
from optimize_jaxley_ga import (
    build_simulation_env,
    pregenerate_stimulus_single_seed,
    build_single_sim_loss_fn,
    butter_bandpass_coeffs_jax
)
from optimization_targets import (
    PARAM_NAMES,
    PARAM_DEFAULTS,
    OPTIMIZATION_FEATURES,
    I_WIN_MS,
    C_WIN_MS,
)
from features_jaxley import compute_features_and_loss_jax


def plot_and_save_raster(spike_times_flat, spike_ids_flat, Npy, Ninh, Ntc, Nre, duration_ms, output_prefix="raster_plot_ga_chain_propofol_default"):
    print("\nGenerating raster plot...")
    tVec = np.array(spike_times_flat, dtype=np.float64) / 1000.0  # seconds
    idVec = np.array(spike_ids_flat, dtype=np.int32)
    N = Npy + Ninh + Ntc + Nre

    py_mask = idVec < Npy
    in_mask = (idVec >= Npy) & (idVec < Npy + Ninh)
    tc_mask = (idVec >= Npy + Ninh) & (idVec < Npy + Ninh + Ntc)
    re_mask = idVec >= Npy + Ninh + Ntc

    cell_types = [
        ('PY (Pyramidal)', py_mask, 0, Npy, '#1565c0'),
        ('IN (Interneuron)', in_mask, Npy, Npy + Ninh, '#c62828'),
        ('TC (Thalamocortical)', tc_mask, Npy + Ninh, Npy + Ninh + Ntc, '#2e7d32'),
        ('RE (Reticular)', re_mask, Npy + Ninh + Ntc, N, '#6a1b9a')
    ]

    fig, axes = plt.subplots(4, 1, figsize=(11, 8.5), sharex=True, constrained_layout=True)

    for ax, (label, mask, id_min, id_max, color) in zip(axes, cell_types):
        t_sub = tVec[mask]
        ids_sub = idVec[mask]
        
        spike_dict = {}
        for t_s, cid in zip(t_sub, ids_sub):
            spike_dict.setdefault(cid, []).append(t_s)
            
        if spike_dict:
            cell_ids = sorted(spike_dict.keys())
            ax.eventplot([spike_dict[cid] for cid in cell_ids],
                         lineoffsets=cell_ids, colors=color,
                         linelengths=0.85, linewidths=0.75)
        else:
            ax.text(0.5, 0.5, 'No spikes detected', ha='center', va='center',
                    transform=ax.transAxes, color='gray', fontsize=10, fontstyle='italic')
            
        ax.set_ylim(id_min - 0.5, id_max - 0.5)
        ax.invert_yaxis()
        ax.set_ylabel(label, fontsize=9, fontweight='bold')
        ax.grid(True, linestyle=':', alpha=0.5)
        
        # Mark Analysis Windows (I-Window and C-Window)
        ax.axvspan(I_WIN_MS[0] / 1000.0, I_WIN_MS[1] / 1000.0, color='#bbdefb', alpha=0.3, label='I-State Window' if label.startswith('PY') else "")
        ax.axvspan(C_WIN_MS[0] / 1000.0, C_WIN_MS[1] / 1000.0, color='#ffe0b2', alpha=0.3, label='C-State Window' if label.startswith('PY') else "")

    axes[0].legend(loc='upper right', framealpha=0.85, fontsize=8)
    axes[-1].set_xlim(0, duration_ms / 1000.0)
    axes[-1].set_xlabel('Time (seconds)', fontsize=10, fontweight='bold')
    
    fig.suptitle(f"Raster Plot: optimize_jaxley_ga.py Execution Chain\nCondition: Propofol Default | Duration: {duration_ms/1000.0:.1f}s | Seed: 64 | N={N}",
                 fontsize=12, fontweight='bold')

    # Save to absolute paths
    diag_dir = os.path.dirname(os.path.abspath(__file__))
    optim_dir = os.path.dirname(diag_dir)
    os.makedirs(diag_dir, exist_ok=True)
    
    png_path_diag = os.path.join(diag_dir, f"{output_prefix}.png")
    pdf_path_diag = os.path.join(diag_dir, f"{output_prefix}.pdf")
    png_path_optim = os.path.join(optim_dir, f"{output_prefix}.png")
    pdf_path_optim = os.path.join(optim_dir, f"{output_prefix}.pdf")

    plt.savefig(png_path_diag, dpi=300, facecolor='white')
    plt.savefig(pdf_path_diag)
    plt.savefig(png_path_optim, dpi=300, facecolor='white')
    plt.savefig(pdf_path_optim)
    plt.close()
    print(f"  Raster plot saved to:\n    {png_path_diag}\n    {pdf_path_diag}\n    {png_path_optim}\n    {pdf_path_optim}")

    artifact_dir = "/home/virendra/.gemini/antigravity-ide/brain/f8d936e8-5cc3-471e-84e4-c159a3d3017b"
    if os.path.exists(artifact_dir):
        import shutil
        shutil.copy2(png_path_diag, os.path.join(artifact_dir, f"{output_prefix}.png"))
        shutil.copy2(pdf_path_diag, os.path.join(artifact_dir, f"{output_prefix}.pdf"))
        print(f"    {os.path.join(artifact_dir, f'{output_prefix}.png')}")


def run_simulation_ga_chain(duration_ms=30000.0, seed=64):
    print("=" * 85)
    print("FORWARD SIMULATION VIA optimize_jaxley_ga.py EXECUTION CHAIN")
    print(f"Duration: {duration_ms:.1f} ms ({duration_ms/1000.0:.1f} s) | Network: Full (N=160) | Seed: {seed}")
    print("Parameters: config_jaxley.py 'propofol' defaults (as in GA)")
    print("=" * 85)

    cfg.Npy, cfg.Ninh, cfg.Ntc, cfg.Nre, cfg.N = 100, 20, 20, 20, 160
    Npy, Ninh, Ntc, Nre = 100, 20, 20, 20
    dt = cfg.time_step
    n_steps = int(duration_ms / dt)
    propofol_dict = cfg._conditions['propofol'].copy()
    cfg.current_state_params = propofol_dict.copy()

    # 1. Parameter Log10 Vector
    print("\n--- 1. PROPOFOL PARAMETER VECTOR (config_jaxley.py + PARAM_DEFAULTS) ---")
    params_log10_propofol = np.array([
        np.log10(propofol_dict[name]) if name in propofol_dict else float(PARAM_DEFAULTS[idx])
        for idx, name in enumerate(PARAM_NAMES)
    ], dtype=np.float32)
    
    for idx, name in enumerate(PARAM_NAMES):
        log_val = float(params_log10_propofol[idx])
        lin_val = float(propofol_dict.get(name, 10.0 ** log_val))
        print(f"  [{idx}] {name:<16}: log10={log_val:8.4f} | Linear={lin_val:.4e} S/cm2")

    # 2. Build Environment
    print("\n--- 2. BUILDING SIMULATION ENVIRONMENT ---")
    t0_env = time.time()
    env = build_simulation_env(duration_ms, is_small=False, seed=seed)
    print(f"  Environment built in {time.time() - t0_env:.2f} s")

    # 3. Pre-generate Native Stimulus
    print("\n--- 3. PRE-GENERATING STIMULUS (NATIVE GA CHAIN) ---")
    t0_stim = time.time()
    (py_dend_area, py_soma_area, in_area, tc_area, re_area,
     nf1, nf3, nf5, nf11, nf12, nf13, nf14) = env['areas_and_nfs']

    stimulus_single = pregenerate_stimulus_single_seed(
        duration_ms, dt, Npy, Ninh, Ntc, Nre, True, seed, propofol_dict,
        py_dend_area, tc_area, re_area
    )
    print(f"  Stimulus shape: {stimulus_single.shape} | Generated in {time.time() - t0_stim:.2f} s")

    # 4. Map Conductances
    print("\n--- 4. MAPPING CONDUCTANCES ---")
    densities = 10 ** params_log10_propofol
    bp = env['base_params']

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

    # 5. Execute Simulation and Record Spikes
    print("\n--- 5. RUNNING FORWARD INTEGRATION (30.0s, 3,000,000 steps) ---")
    chunk_size_ms = 1000.0  # 1000ms chunks for fast execution and low memory
    chunk_steps = int(chunk_size_ms / dt)
    n_chunks = int(duration_ms / chunk_size_ms)
    
    external_inds = env['external_inds']
    soma_comp_inds = env['soma_comp_inds']
    py_dend_comp_inds = env['py_dend_comp_inds']
    step_fn = env['step_fn']

    # Somatic channel indices in soma_comp_inds
    soma_cell_ids = (
        list(range(0, Npy)) +
        list(range(Npy, Npy + Ninh)) +
        list(range(Npy + Ninh, Npy + Ninh + Ntc)) +
        list(range(Npy + Ninh + Ntc, Npy + Ninh + Ntc + Nre))
    )

    @jax.jit
    def run_chunk_jitted(states, chunk_stim):
        def body_fn(state, g_step):
            v_stim = state['v'][external_inds['i']]
            i_step = g_step * (0.0 - v_stim)  # Dynamic driving force: I_syn = g_ext * (0 - Vm) in nA
            ext_step = {"i": i_step}
            state = step_fn(state, all_params, ext_step, external_inds, dt)
            v_soma = state['v'][soma_comp_inds]
            v_soma = jax.lax.stop_gradient(v_soma)
            state = jax.tree.map(jax.lax.stop_gradient, state)
            return state, v_soma

        final_state, v_soma_chunk = jax.lax.scan(body_fn, states, chunk_stim)
        return final_state, v_soma_chunk

    print("Compiling JAX forward step graph...")
    t0_compile = time.time()
    dummy_stim = jnp.zeros((chunk_steps, stimulus_single.shape[1]), dtype=jnp.float32)
    dummy_res = run_chunk_jitted(env['initial_states'], dummy_stim)
    jax.tree.map(lambda x: x.block_until_ready() if hasattr(x, 'block_until_ready') else x, dummy_res)
    print(f"JAX graph compiled in {time.time() - t0_compile:.2f} s")

    states_carry = env['initial_states']
    v_prev = np.array(states_carry['v'][soma_comp_inds])

    spike_times_flat = []
    spike_ids_flat = []
    pop_spikes = {'PY': 0, 'IN': 0, 'TC': 0, 'RE': 0}

    t0_sim = time.time()
    for chunk in range(n_chunks):
        c_start = chunk * chunk_steps
        c_end = (chunk + 1) * chunk_steps
        chunk_stim = stimulus_single[c_start:c_end]

        states_carry, v_soma_chunk = run_chunk_jitted(states_carry, chunk_stim)
        v_soma_chunk_np = np.array(v_soma_chunk) # shape: (chunk_steps, N_somas)

        # Vectorized spike detection across the chunk
        v_extended = np.vstack([v_prev[None, :], v_soma_chunk_np]) # shape: (chunk_steps + 1, N_somas)
        above = v_extended >= -25.0
        diff = np.diff(above.astype(np.int32), axis=0) # 1 at upward crossing
        crossings_row, crossings_col = np.where(diff == 1)

        for row, col in zip(crossings_row, crossings_col):
            global_step = c_start + row
            t_spike = float(global_step * dt)
            cell_id = soma_cell_ids[col]
            spike_times_flat.append(t_spike)
            spike_ids_flat.append(cell_id)

            if cell_id < Npy: pop_spikes['PY'] += 1
            elif cell_id < Npy + Ninh: pop_spikes['IN'] += 1
            elif cell_id < Npy + Ninh + Ntc: pop_spikes['TC'] += 1
            else: pop_spikes['RE'] += 1

        v_prev = v_soma_chunk_np[-1]

        progress = (chunk + 1) / n_chunks * 100.0
        elapsed = time.time() - t0_sim
        print(f"  [Chunk {chunk+1:2d}/{n_chunks:2d}] {progress:5.1f}% (t={(chunk+1)*chunk_size_ms/1000.0:4.1f}s) | Elapsed: {elapsed:5.1f}s | Spikes: PY={pop_spikes['PY']:4d}, IN={pop_spikes['IN']:4d}, TC={pop_spikes['TC']:4d}, RE={pop_spikes['RE']:4d}")

    elapsed_total = time.time() - t0_sim
    print(f"\nForward simulation completed in {elapsed_total:.2f} s")

    # 6. Report Firing Rates
    dur_s = duration_ms / 1000.0
    print("\n" + "=" * 85)
    print("POPULATION SPIKE COUNTS & FIRING RATES (30.0 s)")
    print("=" * 85)
    for pop, n_cells in [('PY (Pyramidal)', Npy), ('IN (Interneuron)', Ninh), ('TC (Thalamocortical)', Ntc), ('RE (Reticular)', Nre)]:
        pop_key = pop.split(' ')[0]
        cnt = pop_spikes[pop_key]
        rate = cnt / (n_cells * dur_s)
        print(f"  {pop:<24}: {cnt:6d} spikes | Mean Rate = {rate:6.2f} Hz ({cnt/n_cells:.1f} spikes/cell)")
    print("=" * 85)

    # 7. Generate & Save Raster Plot
    plot_and_save_raster(
        spike_times_flat, spike_ids_flat, Npy, Ninh, Ntc, Nre, duration_ms,
        output_prefix="raster_plot_ga_chain_propofol_default"
    )

    print("\nDone!")


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description="Run forward simulation via optimize_jaxley_ga.py chain.")
    parser.add_argument('--duration', type=float, default=30000.0, help="Simulation duration in ms (default: 30000.0)")
    parser.add_argument('--seed', type=int, default=64, help="Random seed (default: 64)")
    parser.add_argument('--gpu', action='store_true', help="Target GPU execution (parsed by config_jaxley)")
    args, _ = parser.parse_known_args()

    run_simulation_ga_chain(duration_ms=args.duration, seed=args.seed)
