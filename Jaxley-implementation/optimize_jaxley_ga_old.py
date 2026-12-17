import os
import sys

# Configure JAX memory preallocation: disable default 75% preallocation behavior
# to allow dynamic memory growth and prevent out-of-memory (OOM) conflicts on shared GPUs.
os.environ["XLA_PYTHON_CLIENT_PREALLOCATE"] = "false"

import time
import math
import pickle
import argparse
from functools import partial

# Ensure the parent directory is in path
sys.path.append(os.path.dirname(os.path.abspath(__file__)))

import numpy as np
import jax
# Float32 globally: GPU runs float32 ~32x faster than float64 on NVIDIA hardware.
jax.config.update("jax_enable_x64", False)
import jax.numpy as jnp
from scipy.signal import butter

import jaxley as jx
from jaxley.integrate import build_init_and_step_fn
import config_jaxley as cfg
from network_jaxley import build_network, _cell_area_cm2, _dend_area_cm2, _normalizing_factor
from run_simulation import set_initial_conditions, pregenerate_poisson_spikes, pad_spike_indices, generate_noise_chunk_jax


# ============================================================================
# 1. JAX-COMPATIBLE FILTERING & UTILITIES
# ============================================================================
def butter_bandpass_coeffs(lowcut, highcut, fs, order=2):
    nyq = 0.5 * fs
    low = lowcut / nyq
    high = highcut / nyq
    sos = butter(order, [low, high], btype='band', output='sos')
    return jnp.array(sos, dtype=jnp.float32)


def sosfilt_jax(sos, x):
    n_sections = sos.shape[0]
    
    def filter_section(x_in, section_coeffs):
        b0, b1, b2, _, a1, a2 = section_coeffs
        
        def step_fn(carry, x_t):
            x1, x2, y1, y2 = carry
            y_t = b0 * x_t + b1 * x1 + b2 * x2 - a1 * y1 - a2 * y2
            return (x_t, x1, y_t, y1), y_t
            
        init_carry = (0.0, 0.0, 0.0, 0.0)
        _, y_out = jax.lax.scan(step_fn, init_carry, x_in)
        return y_out

    current_signal = x
    for i in range(n_sections):
        current_signal = filter_section(current_signal, sos[i])
    return current_signal


def sosfiltfilt_jax(sos, x):
    y = sosfilt_jax(sos, x)
    y_rev = sosfilt_jax(sos, y[::-1])
    return y_rev[::-1]


# ============================================================================
# 2. STIMULUS PRE-GENERATION
# ============================================================================
def pregenerate_stimulus_all(duration_ms, dt, Npy, Ninh, Ntc, Nre, include_thalamus, seed, params, py_dend_area_cm2, tc_area_cm2, re_area_cm2):
    n_steps = int(duration_ms / dt)
    
    # Pregenerate noise spike indices on CPU
    print("Pregenerating Poisson noise spike indices...")
    py_spikes = pregenerate_poisson_spikes(
        Npy, cfg.baseline_PYdr, duration_ms, seed, seed_offset=1, dt=dt, n_steps=n_steps
    )
    
    if include_thalamus:
        tc_spikes = pregenerate_poisson_spikes(
            Ntc, cfg.baseline_TC, duration_ms, seed, seed_offset=2, dt=dt, n_steps=n_steps
        )
        re_spikes = pregenerate_poisson_spikes(
            Nre, cfg.baseline_RE, duration_ms, seed, seed_offset=3, dt=dt, n_steps=n_steps
        )
    
    chunk_size_ms = 50.0
    chunk_steps = int(chunk_size_ms / dt)
    n_chunks = int(duration_ms / chunk_size_ms)
    
    # Compute noise filter decays and weights
    decay_py = math.exp(-dt / cfg.tau_PYdr)
    weight_py = params['gext_PYdr'] * py_dend_area_cm2 * 1e6
    
    decay_tc = 0.0
    weight_tc = 0.0
    decay_re = 0.0
    weight_re = 0.0
    
    if include_thalamus:
        decay_tc = math.exp(-dt / cfg.tau_TC)
        weight_tc = params['gext_TC'] * tc_area_cm2 * 1e6
        
        decay_re = math.exp(-dt / cfg.tau_RE)
        weight_re = params['gext_RE'] * re_area_cm2 * 1e6
    
    zi_py = jnp.zeros(Npy)
    zi_tc = jnp.zeros(Ntc) if include_thalamus else None
    zi_re = jnp.zeros(Nre) if include_thalamus else None
    
    stim_list = []
    
    for c in range(n_chunks):
        c_start = c * chunk_steps
        c_end = (c + 1) * chunk_steps
        
        # 1. PY noise
        py_indices_padded = pad_spike_indices(py_spikes, c_start, c_end, chunk_steps)
        py_noise_chunk, zi_py = generate_noise_chunk_jax(
            jnp.asarray(py_indices_padded), zi_py, decay_py, weight_py, chunk_steps, Npy
        )
        
        if include_thalamus:
            # 2. TC noise
            tc_indices_padded = pad_spike_indices(tc_spikes, c_start, c_end, chunk_steps)
            tc_noise_chunk, zi_tc = generate_noise_chunk_jax(
                jnp.asarray(tc_indices_padded), zi_tc, decay_tc, weight_tc, chunk_steps, Ntc
            )
            # 3. RE noise
            re_indices_padded = pad_spike_indices(re_spikes, c_start, c_end, chunk_steps)
            re_noise_chunk, zi_re = generate_noise_chunk_jax(
                jnp.asarray(re_indices_padded), zi_re, decay_re, weight_re, chunk_steps, Nre
            )
            chunk_stim = jnp.hstack([py_noise_chunk.T, tc_noise_chunk.T, re_noise_chunk.T])
        else:
            chunk_stim = py_noise_chunk.T
            
        stim_list.append(chunk_stim)
        
    stimulus_all = jnp.vstack(stim_list)
    print(f"Pregenerated stimulus array shape: {stimulus_all.shape}")
    return stimulus_all


# ============================================================================
# 3. BREED NEXT GENERATION WITH STAGNATION & HYPER-MUTATION
# ============================================================================
def breed_next_generation(population, losses, pop_size, PARAM_BOUNDS, stagnant=False):
    new_population = []
    num_params = population.shape[1]
    
    # Elitism
    sorted_indices = np.argsort(losses)
    elite_size = min(2, pop_size)
    for i in range(elite_size):
        new_population.append(population[sorted_indices[i]])
        
    # Breed new generation
    if stagnant:
        tournament_size = 2  # Lower selection pressure to preserve diversity
        mutation_rate = 0.5   # Higher mutation rate to force exploration
        mutation_scale = 0.25 # Larger step size to jump out of local minimum
        elite_set = set(sorted_indices[:elite_size])
        non_elite_indices = np.array([idx for idx in range(pop_size) if idx not in elite_set], dtype=int)
        if len(non_elite_indices) < 2:
            non_elite_indices = np.arange(pop_size, dtype=int)
        print(">>> Stagnation detected! Excluding elites from selection and increasing mutation (rate=0.5, scale=0.25) to escape local minimum. <<<")
    else:
        tournament_size = 3
        mutation_rate = 0.2
        mutation_scale = 0.15
        non_elite_indices = None
        
    while len(new_population) < pop_size:
        # Selection
        def select_parent():
            pool = non_elite_indices if (stagnant and non_elite_indices is not None) else range(pop_size)
            candidates = np.random.choice(pool, size=tournament_size, replace=False)
            best_candidate = candidates[np.argmin(losses[candidates])]
            return population[best_candidate]
            
        p1 = select_parent()
        p2 = select_parent()
        
        # Crossover: Blend Crossover (BLX-0.1)
        child1 = np.zeros(num_params)
        child2 = np.zeros(num_params)
        
        for j in range(num_params):
            p_min = min(p1[j], p2[j])
            p_max = max(p1[j], p2[j])
            p_range = p_max - p_min if p_max > p_min else 0.1
            
            alpha = 0.1
            low_limit = p_min - alpha * p_range
            high_limit = p_max + alpha * p_range
            
            child1[j] = np.random.uniform(low_limit, high_limit)
            child2[j] = np.random.uniform(low_limit, high_limit)
            
        # Mutation (Gaussian mutation)
        for child in [child1, child2]:
            if np.random.rand() < mutation_rate:
                for j in range(num_params):
                    if np.random.rand() < 0.5:
                        child[j] += np.random.normal(0, mutation_scale)
                        
            # Clamp child within bounds per parameter
            for j in range(num_params):
                child[j] = np.clip(child[j], PARAM_BOUNDS[j, 0], PARAM_BOUNDS[j, 1])
            
            if len(new_population) < pop_size:
                new_population.append(child)
                
    return np.array(new_population)


# ============================================================================
# 4. INITIALIZATION ROUTINES
# ============================================================================
def initialize_population(pop_size, PARAM_BOUNDS, seed=None):
    if seed is not None:
        np.random.seed(seed)
    num_params = len(PARAM_BOUNDS)
    population = np.zeros((pop_size, num_params))
    for i in range(pop_size):
        for j in range(num_params):
            population[i, j] = np.random.uniform(PARAM_BOUNDS[j, 0], PARAM_BOUNDS[j, 1])
    return population


def initialize_population_default(pop_size, PARAM_BOUNDS, seed=None):
    if seed is not None:
        np.random.seed(seed)
    num_params = len(PARAM_BOUNDS)
    DEFAULT_LOG_PARAMS = np.array([
        -4.1249387366,  # gAMPA_PY_IN = 7.5e-5 S/cm2
        -3.8239087409,  # gGABAA_IN_PY = 1.5e-4 S/cm2
        -4.1249387366,  # gAMPA_TC_IN = 7.5e-5 S/cm2
        -4.8239087409,  # gAMPA_TC_PY = 1.5e-5 S/cm2
        -5.3010300000,  # gAMPA_PY_PY = 5.0e-6 S/cm2
    ])
    population = np.zeros((pop_size, num_params))
    # Individual 0 matches default config parameters exactly
    population[0] = DEFAULT_LOG_PARAMS
    # Remaining individuals are perturbed around defaults
    for i in range(1, pop_size):
        for j in range(num_params):
            perturbed_val = DEFAULT_LOG_PARAMS[j] + np.random.normal(0, 0.20)
            population[i, j] = np.clip(perturbed_val, PARAM_BOUNDS[j, 0], PARAM_BOUNDS[j, 1])
    return population


# ============================================================================
# 5. MAIN OPTIMIZATION PROCESS
# ============================================================================
def run_optimization(args):
    print("=" * 80)
    print("JAXLEY VECTORIZED GENETIC ALGORITHM OPTIMIZATION STARTING")
    print(f"Population Size: {args.pop_size}")
    print(f"Generations:     {args.generations}")
    print(f"Sim Duration:    {args.duration} ms")
    print(f"Target GPU?     {args.gpu}")
    print("=" * 80)
    
    if args.gpu:
        jax.config.update("jax_platform_name", "gpu")
        print("Using JAX GPU backend.")
    else:
        jax.config.update("jax_platform_name", "cpu")
        print("Forced execution on CPU.")
        
    dt = cfg.time_step
    duration = args.duration
    
    # 200 Hz downsampled EEG slow/fast filter coefficients
    fs_down = 200.0  # Hz
    slow_sos = butter_bandpass_coeffs(0.1, 1.0, fs_down, order=2)
    fast_sos = butter_bandpass_coeffs(8.0, 20.0, fs_down, order=2)
    
    # Linear bounds matching NEURON GA bounds
    low_bounds = jnp.array([-5.0, -5.0, -5.0, -6.0, -6.0], dtype=jnp.float32)
    high_bounds = jnp.array([-3.0, -3.0, -3.0, -4.0, -4.0], dtype=jnp.float32)
    PARAM_BOUNDS = np.array([[-5.0, -3.0], [-5.0, -3.0], [-5.0, -3.0], [-6.0, -4.0], [-6.0, -4.0]])
    PARAM_NAMES = ['gAMPA_PY_IN', 'gGABAA_IN_PY', 'gAMPA_TC_IN', 'gAMPA_TC_PY', 'gAMPA_PY_PY']
    NUM_PARAMS = len(PARAM_BOUNDS)
    
    ground_truth_linear = jnp.array([
        7.886938e-05,  # gAMPA_PY_IN
        1.652428e-04,  # gGABAA_IN_PY
        7.707596e-05,  # gAMPA_TC_IN
        1.456789e-05,  # gAMPA_TC_PY
        5.099541e-06,  # gAMPA_PY_PY
    ], dtype=jnp.float32)
    
    # Setup static window indices based on duration
    # 5 ms downsample step (200Hz downsampled EEG)
    chunk_steps = int(5.0 / dt)
    n_outer = int(duration / 5.0)
    
    if duration < 5000.0:
        i_start_step = 0
        i_end_step = int(duration / dt)
        duration_I = duration / 1000.0
    else:
        i_start_step = int(5000.0 / dt)
        i_end_step = int(min(10000.0, duration) / dt)
        duration_I = (min(10000.0, duration) - 5000.0) / 1000.0

    if duration < 20000.0:
        c_start_step = 0
        c_end_step = int(duration / dt)
        duration_C = duration / 1000.0
    else:
        c_start_step = int(20000.0 / dt)
        c_end_step = int(min(25000.0, duration) / dt)
        duration_C = (min(25000.0, duration) - 20000.0) / 1000.0

    # 1. Build Simulation Environment
    def build_simulation_env(is_small, duration_ms):
        if is_small:
            cfg.Npy, cfg.Ninh, cfg.Ntc, cfg.Nre, cfg.N = 10, 2, 2, 2, 16
        else:
            cfg.Npy, cfg.Ninh, cfg.Ntc, cfg.Nre, cfg.N = 100, 20, 20, 20, 160
            
        net, py_cells, in_cells, tc_cells, re_cells = build_network()
        
        Npy, Ninh, Ntc, Nre = len(py_cells), len(in_cells), len(tc_cells), len(re_cells)
        params_dict = cfg.current_state_params.copy()
        
        # Setup recording & stimulation arrays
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
        in_area = _cell_area_cm2(in_cells[0])
        
        tc_area_cm2, re_area_cm2 = 0.0, 0.0
        if params_dict['include_thalamus']:
            tc_area_cm2 = (2 * math.pi * float(tc_cells[0].branch(0).nodes["radius"].iloc[0]) * float(tc_cells[0].branch(0).nodes["length"].iloc[0]) * 1e-8)
            re_area_cm2 = (2 * math.pi * float(re_cells[0].branch(0).nodes["radius"].iloc[0]) * float(re_cells[0].branch(0).nodes["length"].iloc[0]) * 1e-8)
                           
        Radius = 10
        nf1 = _normalizing_factor(Radius, Npy, Npy, remove_recurrent=True)
        nf3 = _normalizing_factor(Radius, Npy, Ninh, remove_recurrent=False)
        nf5 = _normalizing_factor(Radius, Ninh, Npy, remove_recurrent=False)
        nf11 = float(np.clip((2 * Radius + 1) / (Npy / Ntc), 0, Ntc))
        nf12 = float(np.clip((2 * Radius + 1) / (Ninh / Ntc), 0, Ntc))
        
        set_initial_conditions(net, args.seed, Npy, Ninh, Ntc, Nre, params_dict)
        
        # Somas registered for spike rate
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
        
        rec_inds = net.recordings.rec_index.to_numpy()
        rec_inds_jax = jnp.asarray(rec_inds)
        external_inds = net.external_inds.copy()
        
        del net, py_cells, in_cells, tc_cells, re_cells
        import gc; gc.collect()
        
        stimulus_all = pregenerate_stimulus_all(
            duration_ms, dt, Npy, Ninh, Ntc, Nre, params_dict['include_thalamus'], args.seed,
            params_dict, py_dend_area, tc_area_cm2, re_area_cm2
        )
        
        # Precompute boundaries for direct parameter injection
        from network_jaxley import netcon_nearest_neighbors
        _Radius = 10
        n_PY_PY = int(netcon_nearest_neighbors(2*_Radius, Npy, Npy, True).sum())
        n_PY_IN = int(netcon_nearest_neighbors(2*_Radius, Npy, Ninh, False).sum())
        n_IN_PY = int(netcon_nearest_neighbors(2*_Radius, Ninh, Npy, False).sum())
        n_IN_IN = int(netcon_nearest_neighbors(2*_Radius, Ninh, Ninh, True).sum())
        n_TC_RE = Ntc * Nre
        n_TC_PY = int(netcon_nearest_neighbors(2*_Radius, Ntc, Npy, False).sum())
        n_TC_IN = int(netcon_nearest_neighbors(2*_Radius, Ntc, Ninh, False).sum())
        
        ampa_TC_PY_start = n_TC_RE
        ampa_TC_PY_end   = n_TC_RE + n_TC_PY
        ampa_TC_IN_start = n_TC_RE + n_TC_PY
        ampa_TC_IN_end   = n_TC_RE + n_TC_PY + n_TC_IN
        ampa_total       = len(base_params['AMPA_gS'])

        return {
            'initial_states': initial_states,
            'base_params': base_params,
            'step_fn': step_fn,
            'rec_inds_jax': rec_inds_jax,
            'external_inds': external_inds,
            'py_soma_cols': py_soma_cols,
            'py_dend_cols': py_dend_cols,
            'in_soma_cols': in_soma_cols,
            'tc_soma_cols': tc_soma_cols,
            're_soma_cols': re_soma_cols,
            'stimulus_all': stimulus_all,
            'areas_and_nfs': (py_dend_area, py_soma_area, in_area, nf1, nf3, nf5, nf11, nf12),
            'n_PY_PY': n_PY_PY, 'n_PY_IN': n_PY_IN,
            'n_IN_PY': n_IN_PY, 'n_IN_IN': n_IN_IN,
            'ampa_TC_PY_start': ampa_TC_PY_start, 'ampa_TC_PY_end': ampa_TC_PY_end,
            'ampa_TC_IN_start': ampa_TC_IN_start, 'ampa_TC_IN_end': ampa_TC_IN_end,
            'ampa_total': ampa_total,
        }

    env = build_simulation_env(getattr(args, 'small', False), duration)
    
    py_dend_area, py_soma_area, in_area, nf1, nf3, nf5, nf11, nf12 = env['areas_and_nfs']
    rec_inds_jax = env['rec_inds_jax']
    external_inds = env['external_inds']
    step_fn = env['step_fn']
    
    # Soma compartment indices and thresholds
    py_soma_comp_inds = rec_inds_jax[env['py_soma_cols']]
    in_soma_comp_inds = rec_inds_jax[env['in_soma_cols']]
    tc_soma_comp_inds = rec_inds_jax[env['tc_soma_cols']]
    re_soma_comp_inds = rec_inds_jax[env['re_soma_cols']]
    py_dend_comp_inds = rec_inds_jax[env['py_dend_cols']]
    
    soma_comp_inds = jnp.concatenate([
        py_soma_comp_inds,
        in_soma_comp_inds,
        tc_soma_comp_inds,
        re_soma_comp_inds
    ])
    
    soma_thresholds = jnp.concatenate([
        jnp.full(len(py_soma_comp_inds), -25.0),
        jnp.full(len(in_soma_comp_inds), -25.0),
        jnp.full(len(tc_soma_comp_inds), -15.0),  # Soft rate TC threshold fix
        jnp.full(len(re_soma_comp_inds), -25.0)
    ])
    
    Npy, Ninh, Ntc, Nre = len(py_soma_comp_inds), len(in_soma_comp_inds), len(tc_soma_comp_inds), len(re_soma_comp_inds)
    
    # 2. Vectorized Loss Evaluation Function
    def single_sim_loss_fn(w_single, stimulus_single):
        densities = 10**w_single
        
        gS_PY_IN = densities[0] * in_area * 1e6 / nf3
        gS_IN_PY = densities[1] * py_soma_area * 1e6 / nf5
        gS_TC_IN = densities[2] * in_area * 1e6 / nf12
        gS_TC_PY = densities[3] * py_dend_area * 1e6 / nf11
        gS_PY_PY = densities[4] * py_dend_area * 1e6 / nf1
        
        bp = env['base_params']
        new_AMPAD_gS = jnp.concatenate([
            jnp.full(env['n_PY_PY'], gS_PY_PY),
            jnp.full(env['n_PY_IN'], gS_PY_IN)
        ])
        new_GABAAD_gS = jnp.concatenate([
            jnp.full(env['n_IN_PY'], gS_IN_PY),
            bp['GABAAD_gS'][env['n_IN_PY']:]
        ])
        new_AMPA_gS = jnp.concatenate([
            bp['AMPA_gS'][:env['ampa_TC_PY_start']],
            jnp.full(env['ampa_TC_PY_end'] - env['ampa_TC_PY_start'], gS_TC_PY),
            jnp.full(env['ampa_TC_IN_end'] - env['ampa_TC_IN_start'], gS_TC_IN),
            bp['AMPA_gS'][env['ampa_TC_IN_end']:]
        ])
        
        all_params = dict(bp)
        all_params['AMPAD_gS']  = new_AMPAD_gS
        all_params['GABAAD_gS'] = new_GABAAD_gS
        all_params['AMPA_gS']   = new_AMPA_gS
        
        # Inner loop body (runs 200 solver steps of 0.025ms = 5ms total)
        def inner_step(i, carry):
            state, prev_v_soma, spike_counts_I, spike_counts_C, global_step = carry
            stim_step = stimulus_single[global_step]
            ext_step = {"i": stim_step}
            state = step_fn(state, all_params, ext_step, external_inds, dt)
            curr_v_soma = state['v'][soma_comp_inds]
            
            # Detect crossings
            crossings = (curr_v_soma >= soma_thresholds) & (prev_v_soma < soma_thresholds)
            
            is_I = (global_step >= i_start_step) & (global_step < i_end_step)
            is_C = (global_step >= c_start_step) & (global_step < c_end_step)
            
            spike_counts_I = spike_counts_I + jnp.where(is_I, crossings.astype(jnp.int32), 0)
            spike_counts_C = spike_counts_C + jnp.where(is_C, crossings.astype(jnp.int32), 0)
            
            return (state, curr_v_soma, spike_counts_I, spike_counts_C, global_step + 1)
            
        # Outer loop body (runs 6000 outer scan steps at 200Hz downsampled EEG)
        def outer_step(carry, outer_idx):
            state, prev_v_soma, spike_counts_I, spike_counts_C = carry
            global_step_start = outer_idx * chunk_steps
            init_inner = (state, prev_v_soma, spike_counts_I, spike_counts_C, global_step_start)
            
            final_inner = jax.lax.fori_loop(0, chunk_steps, inner_step, init_inner)
            final_state, final_v_soma, final_spike_I, final_spike_C, _ = final_inner
            
            eeg_val = jnp.sum(final_state['v'][py_dend_comp_inds])
            
            new_carry = (final_state, final_v_soma, final_spike_I, final_spike_C)
            return new_carry, eeg_val
            
        init_v_soma = env['initial_states']['v'][soma_comp_inds]
        init_spike_I = jnp.zeros(len(soma_comp_inds), dtype=jnp.int32)
        init_spike_C = jnp.zeros(len(soma_comp_inds), dtype=jnp.int32)
        init_carry = (env['initial_states'], init_v_soma, init_spike_I, init_spike_C)
        
        final_carry, eeg_trace = jax.lax.scan(outer_step, init_carry, jnp.arange(n_outer))
        _, _, final_spike_I, final_spike_C = final_carry
        
        # Calculate cell type spike rates
        r_py_I = jnp.sum(final_spike_I[:Npy]) / (Npy * duration_I)
        r_in_I = jnp.sum(final_spike_I[Npy:Npy+Ninh]) / (Ninh * duration_I)
        r_tc_I = jnp.sum(final_spike_I[Npy+Ninh:Npy+Ninh+Ntc]) / (Ntc * duration_I)
        r_re_I = jnp.sum(final_spike_I[Npy+Ninh+Ntc:]) / (Nre * duration_I)
        
        r_py_C = jnp.sum(final_spike_C[:Npy]) / (Npy * duration_C)
        r_in_C = jnp.sum(final_spike_C[Npy:Npy+Ninh]) / (Ninh * duration_C)
        r_tc_C = jnp.sum(final_spike_C[Npy+Ninh:Npy+Ninh+Ntc]) / (Ntc * duration_C)
        r_re_C = jnp.sum(final_spike_C[Npy+Ninh+Ntc:]) / (Nre * duration_C)
        
        t_py_I, t_in_I, t_tc_I, t_re_I = 6.32, 15.55, 3.23, 23.01
        t_py_C, t_in_C, t_tc_C, t_re_C = 7.46, 29.95, 16.22, 49.30
        
        # Spike rate errors
        loss_spikes_I = (
            jnp.abs(r_py_I - t_py_I) / t_py_I +
            jnp.abs(r_in_I - t_in_I) / t_in_I +
            jnp.abs(r_tc_I - t_tc_I) / t_tc_I +
            jnp.abs(r_re_I - t_re_I) / t_re_I
        )
        loss_spikes_C = (
            jnp.abs(r_py_C - t_py_C) / t_py_C +
            jnp.abs(r_in_C - t_in_C) / t_in_C +
            jnp.abs(r_tc_C - t_tc_C) / t_tc_C +
            jnp.abs(r_re_C - t_re_C) / t_re_C
        )
        
        # EEG Spectral Ratios
        eeg_dm = eeg_trace - jnp.mean(eeg_trace)
        slow_wave = sosfiltfilt_jax(slow_sos, eeg_dm)
        fast_wave = sosfiltfilt_jax(fast_sos, eeg_dm)
        
        # EEG Slices
        if duration < 5000.0:
            slow_win_I = slow_wave
            fast_win_I = fast_wave
        else:
            slow_win_I = slow_wave[1000:min(2000, n_outer)]
            fast_win_I = fast_wave[1000:min(2000, n_outer)]
            
        if duration < 20000.0:
            slow_win_C = slow_wave
            fast_win_C = fast_wave
        else:
            slow_win_C = slow_wave[4000:min(5000, n_outer)]
            fast_win_C = fast_wave[4000:min(5000, n_outer)]
            
        # C-state RMS & Ratio
        rms_slow_C = jnp.sqrt(jnp.mean(slow_win_C**2) + 1e-12)
        rms_fast_C = jnp.sqrt(jnp.mean(fast_win_C**2) + 1e-12)
        ratio_C = rms_fast_C / rms_slow_C
        loss_eeg_C = jnp.where(ratio_C < 0.8, (0.8 - ratio_C) / 0.8,
                               jnp.where(ratio_C > 1.2, (ratio_C - 1.2) / 1.2, 0.0))
                               
        # I-state RMS & Ratio
        if duration < 5000.0:
            loss_eeg_I = 0.0
            rms_slow_I = 0.0
            rms_fast_I = 0.0
            ratio_I = 0.0
        else:
            rms_slow_I = jnp.sqrt(jnp.mean(slow_win_I**2) + 1e-12)
            rms_fast_I = jnp.sqrt(jnp.mean(fast_win_I**2) + 1e-12)
            ratio_I = rms_fast_I / rms_slow_I
            loss_eeg_I = jnp.maximum(0.0, (ratio_I - 0.25) / 0.25)
            
        # Amplitude Penalties
        loss_amp = 0.0
        if duration >= 25000.0:
            loss_amp += jnp.maximum(0.0, 100.0 - rms_slow_I)**2 / 10000.0
            loss_amp += jnp.maximum(0.0, rms_slow_I - 400.0)**2 / 160000.0
            loss_amp += jnp.maximum(0.0, rms_fast_I - 80.0)**2 / 6400.0
            loss_amp += jnp.maximum(0.0, 30.0 - rms_slow_C)**2 / 900.0
            loss_amp += jnp.maximum(0.0, rms_slow_C - 200.0)**2 / 40000.0
            loss_amp += jnp.maximum(0.0, 30.0 - rms_fast_C)**2 / 900.0
            loss_amp += jnp.maximum(0.0, rms_fast_C - 200.0)**2 / 40000.0
            
        # Weighted total loss
        total_loss = 1.5 * loss_spikes_I + 1.5 * loss_spikes_C + 3.0 * loss_eeg_C + 2.0 * loss_eeg_I + 2.0 * loss_amp
        
        info_pack = jnp.array([
            r_py_I, r_in_I, r_tc_I, r_re_I,
            r_py_C, r_in_C, r_tc_C, r_re_C,
            loss_spikes_I, loss_spikes_C,
            loss_eeg_C, loss_eeg_I, loss_amp,
            rms_slow_C, rms_fast_C, ratio_C,
            rms_slow_I, rms_fast_I, ratio_I
        ])
        
        return total_loss, info_pack

    # Compile the vectorized parallel forward evaluations over the population axis
    print("Compiling JAX graph for parallel vectorized Genetic Algorithm forward passes...")
    t0 = time.time()
    vmap_eval_loss_fn = jax.jit(jax.vmap(single_sim_loss_fn, in_axes=(0, None)))
    
    # Dry run evaluation to force compilation
    dummy_pop = jnp.zeros((args.pop_size, NUM_PARAMS), dtype=jnp.float32)
    _, _ = vmap_eval_loss_fn(dummy_pop, env['stimulus_all'])
    print(f"JAX Compilation complete in {time.time() - t0:.1f}s.")
    
    # Initialize Population
    if args.resume:
        history_file = "jaxley_ga_history.pkl"
        if os.path.exists(history_file):
            try:
                with open(history_file, "rb") as f:
                    history = pickle.load(f)
                if len(history) > 0:
                    last_item = history[-1]
                    population = np.array(last_item['population'])
                    start_gen = last_item['generation']
                    best_loss = last_item['best_loss']
                    
                    # Count stagnation count loaded from history checkpoint
                    current_best = best_loss
                    stagnant_count = 0
                    for item in reversed(history[:-1]):
                        if abs(item['best_loss'] - current_best) < 1e-4:
                            stagnant_count += 1
                        else:
                            break
                    print(f"Resuming GA optimization from Generation {start_gen + 1} with stagnation count: {stagnant_count}")
                else:
                    args.resume = False
            except Exception as e:
                print(f"Error loading checkpoint history: {e}. Starting fresh instead.")
                args.resume = False
                
    if not args.resume:
        if args.config_init:
            print("Initializing population centered around default config.py parameters...")
            population = initialize_population_default(args.pop_size, PARAM_BOUNDS, seed=args.seed)
        else:
            print("Initializing population randomly within search bounds...")
            population = initialize_population(args.pop_size, PARAM_BOUNDS, seed=args.seed)
        start_gen = 0
        stagnant_count = 0
        prev_best_loss = float('inf')
        best_loss = float('inf')
        history = []
        
    for gen in range(start_gen, args.generations):
        t_gen_start = time.time()
        print(f"\n--- Generation {gen+1}/{args.generations} ---")
        
        # Parallel evaluation using the JIT-compiled vmap function
        pop_jax = jnp.asarray(population, dtype=jnp.float32)
        losses_jax, info_packs_jax = vmap_eval_loss_fn(pop_jax, env['stimulus_all'])
        
        losses = np.array(losses_jax)
        info_packs = np.array(info_packs_jax)
        
        # Handle nan loss values
        losses = np.where(np.isnan(losses), float('inf'), losses)
        
        best_idx = np.argmin(losses)
        best_gen_loss = losses[best_idx]
        best_gen_info = info_packs[best_idx]
        best_gen_params = population[best_idx]
        
        # Check stagnation
        if gen > start_gen:
            if abs(best_gen_loss - prev_best_loss) < 1e-4:
                stagnant_count += 1
            else:
                stagnant_count = 0
                prev_best_loss = best_gen_loss
        else:
            prev_best_loss = best_gen_loss
            
        stagnant = stagnant_count >= 2
        
        gen_time = time.time() - t_gen_start
        linear_params = 10**best_gen_params
        
        print(f"Generation {gen+1} complete in {gen_time:.1f} sec. Best Loss: {best_gen_loss:.4f}")
        print(f"  Best params (linear S/cm2): gAMPA_PY_IN={linear_params[0]:.3e}, gGABAA_IN_PY={linear_params[1]:.3e}, gAMPA_TC_IN={linear_params[2]:.3e}, gAMPA_TC_PY={linear_params[3]:.3e}, gAMPA_PY_PY={linear_params[4]:.3e}")
        print(f"  Best spike rates (I-state 7.5-10.0s): PY={best_gen_info[0]:.2f} (tgt: 6.32), IN={best_gen_info[1]:.2f} (tgt: 15.55), TC={best_gen_info[2]:.2f} (tgt: 3.23), RE={best_gen_info[3]:.2f} (tgt: 23.01) Hz")
        print(f"  Best spike rates (C-state 20.0-22.5s): PY={best_gen_info[4]:.2f} (tgt: 7.46), IN={best_gen_info[5]:.2f} (tgt: 29.95), TC={best_gen_info[6]:.2f} (tgt: 16.22), RE={best_gen_info[7]:.2f} (tgt: 49.30) Hz")
        print(f"  Best EEG (RMS):       C-state (20.0-22.5s): ratio={best_gen_info[15]:.4f} (Slow RMS: {best_gen_info[13]:.2f} mV, Fast RMS: {best_gen_info[14]:.2f} mV) | I-state (7.5-10.0s): ratio={best_gen_info[18]:.4f} (Slow RMS: {best_gen_info[16]:.2f} mV, Fast RMS: {best_gen_info[17]:.2f} mV)")
        print(f"  Loss breakdown:       spikes_I={best_gen_info[8]:.3f}, spikes_C={best_gen_info[9]:.3f}, eeg_C={best_gen_info[10]:.3f}, eeg_I={best_gen_info[11]:.3f}, amp={best_gen_info[12]:.3f}")
        
        # Save history item
        step_data = {
            'generation': gen + 1,
            'best_loss': float(best_gen_loss),
            'population': population.tolist(),
            'losses': losses.tolist(),
            'best_params': best_gen_params.tolist(),
            'best_info': best_gen_info.tolist(),
            'time': gen_time
        }
        history.append(step_data)
        
        # Save history checkpoint
        with open("jaxley_ga_history.pkl", "wb") as f:
            pickle.dump(history, f)
            
        if best_gen_loss < best_loss:
            best_loss = best_gen_loss
            
        # Check termination criteria
        if best_gen_loss < 0.05:
            print("Convergence criteria met! Terminating optimization early.")
            break
            
        # Breed next population
        population = breed_next_generation(population, losses, args.pop_size, PARAM_BOUNDS, stagnant=stagnant)

    print("\n" + "=" * 80)
    print("GA OPTIMIZATION COMPLETED")
    best_overall = min(history, key=lambda x: x['best_loss'])
    best_params_overall = np.array(best_overall['best_params'])
    linear_best = 10**best_params_overall
    best_info_overall = best_overall['best_info']
    
    relative_errors = np.abs(linear_best - ground_truth_linear) / ground_truth_linear
    
    print(f"Best Loss achieved: {best_overall['best_loss']:.4f} in Generation {best_overall['generation']}")
    print("Optimal parameters (linear S/cm2):")
    for name, val, gt, err in zip(PARAM_NAMES, linear_best, ground_truth_linear, relative_errors):
        print(f"  {name} = {val:.6e} (gt: {gt:.2e}, rel err: {err:.2%})")
        
    print("\nSpike Rates (I-state 7.5-10.0s):")
    print(f"  PY: {best_info_overall[0]:.2f} Hz (target: 6.32 Hz)")
    print(f"  IN: {best_info_overall[1]:.2f} Hz (target: 15.55 Hz)")
    print(f"  TC: {best_info_overall[2]:.2f} Hz (target: 3.23 Hz)")
    print(f"  RE: {best_info_overall[3]:.2f} Hz (target: 23.01 Hz)")
    print("Spike Rates (C-state 20.0-22.5s):")
    print(f"  PY: {best_info_overall[4]:.2f} Hz (target: 7.46 Hz)")
    print(f"  IN: {best_info_overall[5]:.2f} Hz (target: 29.95 Hz)")
    print(f"  TC: {best_info_overall[6]:.2f} Hz (target: 16.22 Hz)")
    print(f"  RE: {best_info_overall[7]:.2f} Hz (target: 49.30 Hz)")
    print("EEG RMS Ratios:")
    print(f"  C-state (20.0-22.5s) Ratio: {best_info_overall[15]:.4f} (target: 0.80 - 1.20)")
    print(f"  I-state (7.5-10.0s) Ratio:  {best_info_overall[18]:.4f} (target: <= 0.25)")
    print("=" * 80)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description="Optimize Thalamocortical parameters with Jaxley parallelized GA.")
    parser.add_argument('--pop_size', type=int, default=24, help="Population size for GA")
    parser.add_argument('--generations', type=int, default=15, help="Number of GA generations")
    parser.add_argument('--duration', type=float, default=30000.0, help="Simulation duration (ms)")
    parser.add_argument('--gpu', action='store_true', help="Use GPU backend for JAX")
    parser.add_argument('--local_test', action='store_true', help="Run quick local test to check pipeline")
    parser.add_argument('--small', action='store_true', help="Use small network (16 cells) for debugging")
    parser.add_argument('--seed', type=int, default=64, help="Random seed for parameter initialization and noise generation")
    parser.add_argument('--config_init', action='store_true', help="Initialize parameters centered around config default parameters")
    parser.add_argument('--resume', action='store_true', help="Resume optimization from the last checkpoint jaxley_ga_history.pkl")
    
    args = parser.parse_args()
    
    if args.local_test:
        args.generations = 2
        args.duration = 2000.0
        args.small = True
        args.pop_size = 4
        print(">>> LOCAL TEST MODE SELECTED <<<")
        
    run_optimization(args)
