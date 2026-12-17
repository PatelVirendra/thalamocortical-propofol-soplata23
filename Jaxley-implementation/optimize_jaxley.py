import os
import sys
import time
import math
import pickle
import argparse
from functools import partial

# Ensure the parent directory is in path
sys.path.append(os.path.dirname(os.path.abspath(__file__)))

import numpy as np
import jax
jax.config.update("jax_enable_x64", True)
import jax.numpy as jnp
import optax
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
    return jnp.array(sos, dtype=jnp.float64)


def sosfilt_jax(sos, x):
    # sos shape: (n_sections, 6)
    # x shape: (ntime,)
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


def soft_spike_rate(v_trace, threshold, temp, duration_s, refractory_steps=200):
    """
    Soft spike rate estimator with refractory suppression.
    
    Naive threshold crossing (sigmoid product) over-counts because:
      1. The spike waveform crosses threshold twice (up and down).
      2. Subthreshold oscillations near threshold get soft-counted at high temp.
    
    Fix: compute upward crossings, then suppress within a refractory window
    using a max-pool over [t, t+refractory_steps] — only the peak crossing in
    each refractory window contributes. This closely matches the true spike rate
    while keeping the gradient differentiable.
    
    Args:
        v_trace: (ntime, ncells) voltage traces in mV
        threshold: spike threshold in mV (default -25.0)
        temp: surrogate temperature in mV (higher = smoother gradient)
        duration_s: simulation duration in seconds (for Hz conversion)
        refractory_steps: number of timesteps to suppress after each spike
                         (200 steps × 0.01ms/step = 2ms refractory period)
    """
    v_curr = v_trace[1:]   # shape: (T-1, ncells)
    v_prev = v_trace[:-1]  # shape: (T-1, ncells)
    
    # Soft upward crossing: high when v crosses threshold from below
    crossings = (jax.nn.sigmoid((v_curr - threshold) / temp) *
                 jax.nn.sigmoid((threshold - v_prev) / temp))  # (T-1, ncells)
    
    # Refractory suppression via non-overlapping max-pool windows.
    # Only the maximum crossing within each refractory_steps window survives,
    # which prevents double-counting the same spike waveform and suppresses
    # subthreshold oscillations that don't produce a full refractory period.
    T_minus1 = crossings.shape[0]
    ncells_dim = crossings.shape[1]
    
    # Pad with zeros to make T_minus1 divisible by refractory_steps (pure Python ints)
    pad_len = (-T_minus1) % refractory_steps   # Python int, safe outside JIT trace
    crossings_padded = jnp.pad(crossings, ((0, pad_len), (0, 0)))
    n_windows = (T_minus1 + pad_len) // refractory_steps
    
    # Reshape to (n_windows, refractory_steps, ncells) and take max per window
    crossings_reshaped = crossings_padded.reshape(n_windows, refractory_steps, ncells_dim)
    peak_per_window = jnp.max(crossings_reshaped, axis=1)  # (n_windows, ncells)
    
    # Sum peaks across time windows, average across cells, divide by duration
    spike_counts = jnp.sum(peak_per_window, axis=0)  # (ncells,)
    rate = jnp.mean(spike_counts) / duration_s
    return rate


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
            
        # 4. Apply external current pulse stimulus
        if cfg.stim_type != 'none':
            # Compute stim amps
            if cfg.stim_type == 'current':
                stim_amps_list = []
                for i in range(Npy):
                    stim_amps_list.append(cfg.stim_amp)
                if include_thalamus:
                    for k in range(Ntc):
                        stim_amps_list.append(0.0)
                    for m in range(Nre):
                        stim_amps_list.append(0.0)
            else:
                stim_amps_list = [0.0] * (Npy + (Ntc + Nre if include_thalamus else 0))
            
            stim_amps_jax = jnp.array(stim_amps_list, dtype=jnp.float64)
            
            i0 = int(cfg.stim_start / dt)
            i1 = min(int((cfg.stim_start + cfg.stim_dur) / dt), n_steps)
            overlap_start = max(c_start, i0)
            overlap_end = min(c_end, i1)
            
            if overlap_start < overlap_end:
                rel_start = overlap_start - c_start
                rel_end = overlap_end - c_start
                # Broadened update to chunk_stim
                chunk_stim = chunk_stim.at[rel_start:rel_end, :].add(stim_amps_jax)
                
        stim_list.append(chunk_stim)
        
    stimulus_all = jnp.vstack(stim_list)
    print(f"Pregenerated stimulus array shape: {stimulus_all.shape}")
    return stimulus_all


# ============================================================================
# 3. OPTIMIZATION RUNNER
# ============================================================================
def run_optimization(args):
    print("=" * 80)
    print("JAXLEY GRADIENT DESCENT OPTIMIZATION STARTING")
    print(f"Iterations:     {args.iterations}")
    print(f"Learning Rate:  {args.lr}")
    print(f"Duration:       {args.duration} ms")
    print(f"Curriculum?     {args.curriculum}")
    print(f"Target GPU?     {args.gpu}")
    print("=" * 80)
    
    if not args.gpu:
        jax.config.update("jax_platform_name", "cpu")
        print("Forced execution on CPU.")
    else:
        print("Using JAX default GPU backend.")
        
    dt = cfg.time_step
    duration = args.duration
    
    # 1. Define bounds and transform function
    # Use a soft sigmoid barrier instead of jnp.clip.
    # jnp.clip has zero gradient when w is at or beyond the boundary, which
    # permanently kills gradients for parameters initialized at the edge
    # (e.g. gAMPA_PY_IN default = -3.0 = upper bound).
    # The sigmoid smoothly maps unconstrained w into (low, high) with
    # non-vanishing gradient everywhere.
    low_bounds = jnp.array([-6.0, -6.0, -6.0, -7.0, -7.0], dtype=jnp.float64)
    high_bounds = jnp.array([-2.0, -2.0, -2.0, -3.0, -3.0], dtype=jnp.float64)
    
    def transform_params(w):
        """Soft sigmoid barrier: maps unconstrained w ∈ ℝ → (low, high)."""
        return low_bounds + (high_bounds - low_bounds) * jax.nn.sigmoid(w)
    
    def inverse_transform(bounded_vals):
        """Inverse of transform_params: maps bounded values → unconstrained w."""
        # sigmoid^{-1}(p) = log(p / (1 - p))  where p = (val - low) / (high - low)
        p = (bounded_vals - low_bounds) / (high_bounds - low_bounds)
        # Clamp p away from 0 and 1 to avoid ±inf
        p = jnp.clip(p, 1e-6, 1.0 - 1e-6)
        return jnp.log(p / (1.0 - p))
        
    # Design butterworth filters for downsampled EEG
    downsample_factor = 500
    dt_down = dt * downsample_factor
    fs_down = 1000.0 / dt_down
    sos_slow = butter_bandpass_coeffs(0.1, 1.0, fs_down, order=2)
    sos_fast = butter_bandpass_coeffs(8.0, 20.0, fs_down, order=2)
    
    # 2. Build Simulation Environment helper
    def build_simulation_env(is_small, duration_ms):
        # sets cell counts in config
        if is_small:
            cfg.Npy = 10
            cfg.Ninh = 2
            cfg.Ntc = 2
            cfg.Nre = 2
            cfg.N = 16
            print(f"Setting up SMALL network (N=16) for duration {duration_ms} ms...")
        else:
            cfg.Npy = 100
            cfg.Ninh = 20
            cfg.Ntc = 20
            cfg.Nre = 20
            cfg.N = 160
            print(f"Setting up FULL network (N=160) for duration {duration_ms} ms...")
            
        net, py_cells, in_cells, tc_cells, re_cells = build_network()
        
        Npy = len(py_cells)
        Ninh = len(in_cells)
        Ntc = len(tc_cells)
        Nre = len(re_cells)
        
        params_dict = cfg.current_state_params.copy()
        
        # Register stimulation
        for i in range(Npy):
            net.cell(i).branch(1).comp(0).stimulate(np.zeros(1, dtype=np.float64))
        if params_dict['include_thalamus']:
            tc_start = Npy + Ninh
            re_start = Npy + Ninh + Ntc
            for k in range(Ntc):
                net.cell(tc_start + k).branch(0).comp(0).stimulate(np.zeros(1, dtype=np.float64))
            for m in range(Nre):
                net.cell(re_start + m).branch(0).comp(0).stimulate(np.zeros(1, dtype=np.float64))
                
        # Areas
        py_dend_area = _dend_area_cm2(py_cells[0])
        py_soma_area = _cell_area_cm2(py_cells[0])
        in_area = _cell_area_cm2(in_cells[0])
        
        tc_area_cm2 = 0.0
        re_area_cm2 = 0.0
        if params_dict['include_thalamus']:
            tc_area_cm2 = (2 * math.pi *
                           float(tc_cells[0].branch(0).nodes["radius"].iloc[0]) *
                           float(tc_cells[0].branch(0).nodes["length"].iloc[0]) * 1e-8)
            re_area_cm2 = (2 * math.pi *
                           float(re_cells[0].branch(0).nodes["radius"].iloc[0]) *
                           float(re_cells[0].branch(0).nodes["length"].iloc[0]) * 1e-8)
                           
        Radius = 10
        nf1 = _normalizing_factor(Radius, Npy, Npy, remove_recurrent=True)
        nf3 = _normalizing_factor(Radius, Npy, Ninh, remove_recurrent=False)
        nf5 = _normalizing_factor(Radius, Ninh, Npy, remove_recurrent=False)
        nf11 = float(np.clip((2 * Radius + 1) / (Npy / Ntc), 0, Ntc))
        nf12 = float(np.clip((2 * Radius + 1) / (Ninh / Ntc), 0, Ntc))
        
        # Set initial conditions
        set_initial_conditions(net, args.seed, Npy, Ninh, Ntc, Nre, params_dict)
        
        # Set up recordings
        for i in range(Npy):
            net.cell(i).branch(0).comp(0).record("v") # soma
            net.cell(i).branch(1).comp(0).record("v") # dendrite
        for j in range(Ninh):
            net.cell(Npy + j).record("v")
        for k in range(Ntc):
            net.cell(Npy + Ninh + k).record("v")
        for m in range(Nre):
            net.cell(Npy + Ninh + Ntc + m).record("v")
            
        rec_df = net.recordings.reset_index()
        py_soma_cols = []
        py_dend_cols = []
        in_soma_cols = []
        tc_soma_cols = []
        re_soma_cols = []
        
        for r_idx, row in rec_df.iterrows():
            node_idx = int(row["rec_index"])
            node_info = net.nodes.loc[node_idx]
            cell_gid = int(node_info["global_cell_index"])
            branch_idx = int(node_info["local_branch_index"])
            
            if cell_gid < Npy:
                if branch_idx == 0:
                    py_soma_cols.append(r_idx)
                elif branch_idx == 1:
                    py_dend_cols.append(r_idx)
            elif cell_gid < Npy + Ninh:
                in_soma_cols.append(r_idx)
            elif cell_gid < Npy + Ninh + Ntc:
                tc_soma_cols.append(r_idx)
            else:
                re_soma_cols.append(r_idx)
                
        py_soma_cols = np.array(py_soma_cols, dtype=np.int32)
        py_dend_cols = np.array(py_dend_cols, dtype=np.int32)
        in_soma_cols = np.array(in_soma_cols, dtype=np.int32)
        tc_soma_cols = np.array(tc_soma_cols, dtype=np.int32)
        re_soma_cols = np.array(re_soma_cols, dtype=np.int32)
        
        # Edges controlled_by_param and make trainable
        edges_df = net.edges
        node_types = np.empty(net.nodes.index.max() + 1, dtype=object)
        
        node_is_py = (net.nodes['PYso'] == 1.0) | (net.nodes['PYdr'] == 1.0)
        node_is_in = (net.nodes['IN'] == 1.0)
        node_is_tc = (net.nodes['TC'] == 1.0)
        node_is_re = (net.nodes['RE'] == 1.0)
        
        node_types[net.nodes[node_is_py].index.to_numpy()] = 'PY'
        node_types[net.nodes[node_is_in].index.to_numpy()] = 'IN'
        node_types[net.nodes[node_is_tc].index.to_numpy()] = 'TC'
        node_types[net.nodes[node_is_re].index.to_numpy()] = 'RE'
        
        pre_node_indices = edges_df['pre_index'].to_numpy()
        post_node_indices = edges_df['post_index'].to_numpy()
        
        pre_cell_types = node_types[pre_node_indices]
        post_cell_types = node_types[post_node_indices]
        edge_syn_types = edges_df['type'].to_numpy()
        
        edges_PY_IN = np.where((pre_cell_types == 'PY') & (post_cell_types == 'IN') & (edge_syn_types == 'AMPAD'))[0].tolist()
        edges_IN_PY = np.where((pre_cell_types == 'IN') & (post_cell_types == 'PY') & (edge_syn_types == 'GABAAD'))[0].tolist()
        edges_TC_IN = np.where((pre_cell_types == 'TC') & (post_cell_types == 'IN') & (edge_syn_types == 'AMPA'))[0].tolist()
        edges_TC_PY = np.where((pre_cell_types == 'TC') & (post_cell_types == 'PY') & (edge_syn_types == 'AMPA'))[0].tolist()
        edges_PY_PY = np.where((pre_cell_types == 'PY') & (post_cell_types == 'PY') & (edge_syn_types == 'AMPAD'))[0].tolist()
        
        net.edges.loc[edges_PY_IN, 'controlled_by_param'] = 0
        net.edges.loc[edges_IN_PY, 'controlled_by_param'] = 1
        net.edges.loc[edges_TC_IN, 'controlled_by_param'] = 2
        net.edges.loc[edges_TC_PY, 'controlled_by_param'] = 3
        net.edges.loc[edges_PY_PY, 'controlled_by_param'] = 4
        
        net.select(edges=np.array(edges_PY_IN)).make_trainable("AMPAD_gS")
        net.select(edges=np.array(edges_IN_PY)).make_trainable("GABAAD_gS")
        net.select(edges=np.array(edges_TC_IN)).make_trainable("AMPA_gS")
        net.select(edges=np.array(edges_TC_PY)).make_trainable("AMPA_gS")
        net.select(edges=np.array(edges_PY_PY)).make_trainable("AMPAD_gS")
        
        net.to_jax()
        
        # Use exp_euler on GPU for speed, bwd_euler on CPU for stability
        solver = "exp_euler" if getattr(args, 'gpu', False) else "bwd_euler"
        init_fn, step_fn = build_init_and_step_fn(net, solver=solver)
        initial_states, base_params = init_fn([])
        
        # Trainable info
        synapse_param_names = set(net.synapse_param_names)
        synapse_rank = net.edges.groupby("type").rank()["global_edge_index"]
        synapse_rank_np = (synapse_rank.astype(int) - 1).to_numpy()
        
        trainable_inject_info = []
        for tp_dict, raw_inds in zip(net.trainable_params, net.indices_set_by_trainables):
            key = list(tp_dict.keys())[0]
            flat_inds = raw_inds.flatten()
            if key in synapse_param_names:
                final_inds = synapse_rank_np[flat_inds]
            else:
                final_inds = flat_inds
            trainable_inject_info.append((key, jnp.asarray(final_inds)))
            
        rec_inds = net.recordings.rec_index.to_numpy()
        rec_inds_jax = jnp.asarray(rec_inds)
        external_inds = net.external_inds.copy()
        
        del net, py_cells, in_cells, tc_cells, re_cells
        import gc; gc.collect()
        
        stimulus_all = pregenerate_stimulus_all(
            duration_ms, dt, Npy, Ninh, Ntc, Nre, params_dict['include_thalamus'], args.seed,
            params_dict, py_dend_area, tc_area_cm2, re_area_cm2
        )
        
        return {
            'initial_states': initial_states,
            'base_params': base_params,
            'trainable_inject_info': trainable_inject_info,
            'step_fn': step_fn,
            'rec_inds_jax': rec_inds_jax,
            'external_inds': external_inds,
            'py_soma_cols': py_soma_cols,
            'py_dend_cols': py_dend_cols,
            'in_soma_cols': in_soma_cols,
            'tc_soma_cols': tc_soma_cols,
            're_soma_cols': re_soma_cols,
            'stimulus_all': stimulus_all,
            'areas_and_nfs': (py_dend_area, py_soma_area, in_area, nf1, nf3, nf5, nf11, nf12)
        }

    # 3. Define the multi-phase curriculum list
    if args.local_test:
        phases = [
            {'phase': 1, 'duration': 2000.0, 'iterations': 3, 'is_small': True, 'lr': 0.01, 'loss_type': 'spikes_only', 'temp': 1.0}
        ]
    elif args.curriculum:
        # Temperature annealing schedule: start warm (wider surrogate gradient support →
        # more consistent gradient direction per iteration) and cool toward args.temp.
        # temp=0.2 is too sharp — near-zero gradient everywhere except at exact spike
        # crossings, giving sign-flipping noise each iteration (random walk in param space).
        # temp=1.0 gives ~±5mV gradient support around threshold — consistent descent.
        # temp=4.0 is too hot — inflates soft rates by counting subthreshold oscillations.
        phases = [
            {'phase': 1, 'duration': 2000.0,  'iterations': 10, 'is_small': True,  'lr': 0.005,  'loss_type': 'spikes_only',   'temp': 1.0},
            {'phase': 2, 'duration': 10000.0, 'iterations': 10, 'is_small': False, 'lr': 0.002,  'loss_type': 'spikes_slowwave','temp': 0.5},
            {'phase': 3, 'duration': 20000.0, 'iterations': 20, 'is_small': False, 'lr': 0.001,  'loss_type': 'spikes_ratios',  'temp': 0.3},
            {'phase': 4, 'duration': 30000.0, 'iterations': 40, 'is_small': False, 'lr': 0.0005, 'loss_type': 'full',           'temp': args.temp}
        ]
    else:
        phases = [
            {'phase': 1, 'duration': duration, 'iterations': args.iterations, 'is_small': getattr(args, 'small', False), 'lr': args.lr, 'loss_type': 'full', 'temp': args.temp}
        ]
        
    # 4. Initialize parameters and tracking states
    # Initialize using the default settings in the parameter dictionary for propofol
    # These are the DESIRED log10(S/cm2) values; we convert them to unconstrained
    # space via inverse_transform so that transform_params(w) ≈ desired values.
    try:
        desired_log10 = jnp.array([
            np.log10(cfg.current_state_params['gAMPA_PY_IN']),
            np.log10(cfg.current_state_params['gGABAA_IN_PY']),
            np.log10(cfg.current_state_params['gAMPA_TC_IN']),
            np.log10(cfg.current_state_params['gAMPA_TC_PY']),
            np.log10(cfg.current_state_params['gAMPA_PY_PY'])
        ], dtype=jnp.float64)
        print(f"Jaxley target init params (log10 S/cm2): {desired_log10.tolist()}")
    except Exception as e:
        desired_log10 = jnp.array([-3.0, -4.0, -4.0, -5.30103, -5.30103], dtype=jnp.float64)
        print(f"Jaxley fallback init params (log10 S/cm2): {desired_log10.tolist()} (Error: {e})")
    
    w = inverse_transform(desired_log10)
    print(f"Unconstrained w after inverse_transform: {w.tolist()}")
    print(f"Verify transform_params(w) = {transform_params(w).tolist()}")
    last_good_w = w
    
    best_loss = float('inf')
    best_params = None
    history = []
    
    # Define generic loss_fn that captures environment references via argument
    def loss_fn(w, states_carry, stim_all, cur_duration, loss_type, env, temp):
        py_dend_area, py_soma_area, in_area, nf1, nf3, nf5, nf11, nf12 = env['areas_and_nfs']
        log_densities = transform_params(w)
        densities = 10**log_densities
        
        gS_PY_IN = densities[0] * in_area * 1e6 / nf3
        gS_IN_PY = densities[1] * py_soma_area * 1e6 / nf5
        gS_TC_IN = densities[2] * in_area * 1e6 / nf12
        gS_TC_PY = densities[3] * py_dend_area * 1e6 / nf11
        gS_PY_PY = densities[4] * py_dend_area * 1e6 / nf1
        
        trainable_values = [gS_PY_IN, gS_IN_PY, gS_TC_IN, gS_TC_PY, gS_PY_PY]
        
        all_params = {k: v for k, v in env['base_params'].items()}
        for (key, inds), val in zip(env['trainable_inject_info'], trainable_values):
            all_params[key] = all_params[key].at[inds].set(val)
            
        chunk_size_ms = 50.0
        chunk_steps = int(chunk_size_ms / dt)
        cur_n_steps = int(cur_duration / dt)
        n_chunks = int(cur_duration / chunk_size_ms)
        
        stim_sliced = stim_all[:cur_n_steps]
        stim_chunks = stim_sliced.reshape(n_chunks, chunk_steps, -1)
        
        @jax.checkpoint
        def run_chunk(carry_states, chunk_stim):
            # Apply stop_gradient to carry_states at chunk boundary to enable Truncated BPTT
            # and prevent gradient explosion over long simulation times
            carry_states_detached = jax.tree_util.tree_map(jax.lax.stop_gradient, carry_states)
            def body_fn(state, stim_step):
                ext_step = {"i": stim_step}
                state = env['step_fn'](state, all_params, ext_step, env['external_inds'], dt)
                recs = state['v'][env['rec_inds_jax']]
                return state, recs
                
            final_state, recordings = jax.lax.scan(body_fn, carry_states_detached, chunk_stim)
            return final_state, recordings

        _, recordings_all = jax.lax.scan(run_chunk, states_carry, stim_chunks)
        recordings_flat = recordings_all.reshape(cur_n_steps, -1)
        
        threshold = -25.0
        cur_duration_s = cur_duration / 1000.0
        
        r_py = soft_spike_rate(recordings_flat[:, env['py_soma_cols']], threshold, temp, cur_duration_s)
        r_in = soft_spike_rate(recordings_flat[:, env['in_soma_cols']], threshold, temp, cur_duration_s)
        r_tc = soft_spike_rate(recordings_flat[:, env['tc_soma_cols']], threshold, temp, cur_duration_s)
        r_re = soft_spike_rate(recordings_flat[:, env['re_soma_cols']], threshold, temp, cur_duration_s)
        
        t_py, t_in, t_tc, t_re = 6.96, 13.60, 12.29, 43.10
        
        # Smooth L2 loss for spikes
        loss_spikes = (
            ((r_py - t_py) / t_py)**2 +
            ((r_in - t_in) / t_in)**2 +
            ((r_tc - t_tc) / t_tc)**2 +
            ((r_re - t_re) / t_re)**2
        )
        
        loss_eeg_C = 0.0
        loss_eeg_I = 0.0
        loss_amp = 0.0
        rms_slow_C = 1e-8
        rms_fast_C = 1e-8
        ratio_C = 0.0
        rms_slow_I = 1e-8
        rms_fast_I = 1e-8
        ratio_I = 0.0
        
        if loss_type != 'spikes_only':
            eeg = jnp.sum(recordings_flat[:, env['py_dend_cols']], axis=1)
            eeg_dm = eeg - jnp.mean(eeg)
            eeg_down = eeg_dm[::downsample_factor]
            
            slow_wave = sosfiltfilt_jax(sos_slow, eeg_down)
            fast_wave = sosfiltfilt_jax(sos_fast, eeg_down)
            
            cur_n_steps_down = int(cur_duration / dt_down)
            
            # C-state window: 0 to 10s, and 20 to 30s if available
            c_start_idx1 = 0
            c_end_idx1 = int(min(10000.0, cur_duration) / dt_down)
            
            if cur_duration >= 20000.0:
                c_start_idx2 = int(20000.0 / dt_down)
                c_end_idx2 = int(min(30000.0, cur_duration) / dt_down)
                slow_win_C = jnp.concatenate([slow_wave[c_start_idx1:c_end_idx1], slow_wave[c_start_idx2:c_end_idx2]])
                fast_win_C = jnp.concatenate([fast_wave[c_start_idx1:c_end_idx1], fast_wave[c_start_idx2:c_end_idx2]])
            else:
                slow_win_C = slow_wave[c_start_idx1:c_end_idx1]
                fast_win_C = fast_wave[c_start_idx1:c_end_idx1]
                
            rms_slow_C = jnp.sqrt(jnp.mean(slow_win_C**2) + 1e-8)
            rms_fast_C = jnp.sqrt(jnp.mean(fast_win_C**2) + 1e-8)
            ratio_C = rms_fast_C / (rms_slow_C + 1e-9)
            
            # Smooth C-state ratio loss
            target_ratio_C = 1.0
            loss_eeg_C = (ratio_C - target_ratio_C)**2
            
            # I-state window (10 to 20s)
            if cur_duration >= 10000.0:
                i_start_idx = int(10000.0 / dt_down)
                i_end_idx = int(min(20000.0, cur_duration) / dt_down)
                slow_win_I = slow_wave[i_start_idx:i_end_idx]
                fast_win_I = fast_wave[i_start_idx:i_end_idx]
                rms_slow_I = jnp.sqrt(jnp.mean(slow_win_I**2) + 1e-8)
                rms_fast_I = jnp.sqrt(jnp.mean(fast_win_I**2) + 1e-8)
                ratio_I = rms_fast_I / (rms_slow_I + 1e-9)
                
                # Quadratic penalty for exceeding 0.20
                loss_eeg_I = jnp.maximum(0.0, ratio_I - 0.20)**2 / (0.20**2)
                
            # Absolute amplitude penalties (for full 30s runs)
            if loss_type == 'full' and cur_duration >= 30000.0:
                loss_amp += jnp.maximum(0.0, 100.0 - rms_slow_I)**2 / 10000.0
                loss_amp += jnp.maximum(0.0, rms_slow_I - 400.0)**2 / 160000.0
                loss_amp += jnp.maximum(0.0, rms_fast_I - 80.0)**2 / 6400.0
                
                loss_amp += jnp.maximum(0.0, 30.0 - rms_slow_C)**2 / 900.0
                loss_amp += jnp.maximum(0.0, rms_slow_C - 200.0)**2 / 40000.0
                loss_amp += jnp.maximum(0.0, 30.0 - rms_fast_C)**2 / 900.0
                loss_amp += jnp.maximum(0.0, rms_fast_C - 200.0)**2 / 40000.0

        if loss_type == 'spikes_only':
            total_loss = 1.0 * loss_spikes
        elif loss_type == 'spikes_slowwave':
            total_loss = 1.0 * loss_spikes + 3.0 * loss_eeg_C
        elif loss_type == 'spikes_ratios':
            total_loss = 1.0 * loss_spikes + 3.0 * loss_eeg_C + 2.0 * loss_eeg_I
        else: # 'full'
            total_loss = 1.0 * loss_spikes + 3.0 * loss_eeg_C + 2.0 * loss_eeg_I + 2.0 * loss_amp

        info = {
            'r_py': r_py, 'r_in': r_in, 'r_tc': r_tc, 'r_re': r_re,
            'loss_spikes': loss_spikes,
            'loss_eeg_C': loss_eeg_C, 'loss_eeg_I': loss_eeg_I, 'loss_amp': loss_amp,
            'rms_slow_C': rms_slow_C, 'rms_fast_C': rms_fast_C, 'ratio_C': ratio_C,
            'rms_slow_I': rms_slow_I, 'rms_fast_I': rms_fast_I, 'ratio_I': ratio_I
        }
        return total_loss, info

    # 5. Execute each phase sequentially
    global_step = 0
    for phase_info in phases:
        p_num = phase_info['phase']
        phase_dur = phase_info['duration']
        phase_iters = phase_info['iterations']
        phase_is_small = phase_info['is_small']
        phase_lr = phase_info['lr']
        phase_loss_type = phase_info['loss_type']
        phase_temp = phase_info.get('temp', args.temp)  # Per-phase temperature schedule
        
        print("\n" + "=" * 80)
        print(f"STARTING CURRICULUM PHASE {p_num}/{len(phases)}")
        print(f"  Duration:  {phase_dur} ms")
        print(f"  Iterations: {phase_iters}")
        print(f"  Net Size:  {'Small (N=16)' if phase_is_small else 'Full (N=160)'}")
        print(f"  Loss Type: {phase_loss_type}")
        print(f"  Init LR:   {phase_lr}")
        print(f"  Surrogate Temp: {phase_temp:.2f}")
        print("=" * 80)
        
        # Build simulation environment for this phase
        env = build_simulation_env(phase_is_small, phase_dur)
        
        # Build optimizer and state
        current_lr = phase_lr
        opt = optax.chain(
            optax.clip_by_global_norm(1.0),
            optax.adam(current_lr)
        )
        opt_state = opt.init(w)
        
        # Define phase-specific function to JIT
        def phase_loss_fn(weights, states, stim):
            return loss_fn(weights, states, stim, phase_dur, phase_loss_type, env, phase_temp)
            
        phase_grad_fn = jax.jit(jax.value_and_grad(phase_loss_fn, has_aux=True))
        
        # Compile/warmup
        print("Compiling JAX graph for this phase...")
        t0 = time.time()
        _, _ = phase_grad_fn(w, env['initial_states'], env['stimulus_all'])
        print(f"Compilation complete in {time.time() - t0:.1f}s.")
        
        # Phase iteration loop
        for iter_idx in range(1, phase_iters + 1):
            global_step += 1
            step_start = time.time()
            
            # Compute gradients
            (loss_val, info), grads = phase_grad_fn(w, env['initial_states'], env['stimulus_all'])
            
            # Check for NaN
            if jnp.isnan(loss_val) or jnp.any(jnp.isnan(grads)):
                print(f"  [Warning] NaN detected at iteration {iter_idx}. Reverting params, halving LR.")
                w = last_good_w
                current_lr = current_lr * 0.5
                opt = optax.chain(
                    optax.clip_by_global_norm(1.0),
                    optax.adam(current_lr)
                )
                opt_state = opt.init(w)
                continue
                
            last_good_w = w
            
            # Apply updates
            updates, opt_state = opt.update(grads, opt_state)
            w = optax.apply_updates(w, updates)
            
            # Log results
            log_densities = transform_params(w)
            linear_params = 10**log_densities
            step_time = time.time() - step_start
            
            step_data = {
                'global_step': global_step,
                'phase': p_num,
                'step': iter_idx,
                'loss': float(loss_val),
                'duration': phase_dur,
                'params': [float(p) for p in linear_params],
                'grads': [float(g) for g in grads],
                'grad_norm': float(jnp.linalg.norm(grads)),
                'info': {k: float(v) for k, v in info.items()},
                'time': step_time
            }
            history.append(step_data)
            
            # Save checkpoints
            if global_step % args.checkpoint_interval == 0:
                with open("jaxley_opt_history.pkl", "wb") as f:
                    pickle.dump(history, f)
                    
            # Update best only on the final desired target phase/duration
            if loss_val < best_loss and phase_dur == duration and not phase_is_small:
                best_loss = float(loss_val)
                best_params = linear_params
                
            # Print status
            print(f"\n--- Phase {p_num} Iter {iter_idx}/{phase_iters} (global step {global_step}, took {step_time:.1f}s) ---")
            print(f"  Total Loss: {loss_val:.4f}")
            print(f"  Spikes Loss: {info['loss_spikes']:.4f} | EEG C Loss: {info['loss_eeg_C']:.4f} | EEG I Loss: {info['loss_eeg_I']:.4f} | Amp Loss: {info['loss_amp']:.4f}")
            print(f"  Rates (Hz): PY={info['r_py']:.2f}, IN={info['r_in']:.2f}, TC={info['r_tc']:.2f}, RE={info['r_re']:.2f}")
            if phase_loss_type != 'spikes_only':
                print(f"  Ratios:     C-state: {info['ratio_C']:.4f} | I-state: {info['ratio_I']:.4f}")
                print(f"  RMS:        C Slow: {info['rms_slow_C']:.1f}, C Fast: {info['rms_fast_C']:.1f} | I Slow: {info['rms_slow_I']:.1f}, I Fast: {info['rms_fast_I']:.1f}")
            print("  Params (linear S/cm2):")
            print(f"    gAMPA_PY_IN  = {linear_params[0]:.6e} (grad: {grads[0]:.2e})")
            print(f"    gGABAA_IN_PY = {linear_params[1]:.6e} (grad: {grads[1]:.2e})")
            print(f"    gAMPA_TC_IN  = {linear_params[2]:.6e} (grad: {grads[2]:.2e})")
            print(f"    gAMPA_TC_PY  = {linear_params[3]:.6e} (grad: {grads[3]:.2e})")
            print(f"    gAMPA_PY_PY  = {linear_params[4]:.6e} (grad: {grads[4]:.2e})")
            
    print("\n" + "=" * 80)
    print("OPTIMIZATION COMPLETED")
    # If best_params is not populated (e.g. curriculum didn't finish or target duration not hit under full net),
    # use the last active params as optimal
    opt_params = best_params if best_params is not None else linear_params
    opt_loss = best_loss if best_params is not None else float(loss_val)
    print(f"Final/Best Loss: {opt_loss:.4f}")
    print("Optimal parameters (linear S/cm2):")
    print(f"  gAMPA_PY_IN  = {opt_params[0]:.6e}")
    print(f"  gGABAA_IN_PY = {opt_params[1]:.6e}")
    print(f"  gAMPA_TC_IN  = {opt_params[2]:.6e}")
    print(f"  gAMPA_TC_PY  = {opt_params[3]:.6e}")
    print(f"  gAMPA_PY_PY  = {opt_params[4]:.6e}")
    print("=" * 80)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description="Optimize Thalamocortical parameters with Jaxley Differentiable Sim.")
    parser.add_argument('--iterations', type=int, default=100, help="Number of optimization iterations")
    parser.add_argument('--lr', type=float, default=0.01, help="Learning rate for Adam")
    parser.add_argument('--duration', type=float, default=30000.0, help="Simulation duration (ms)")
    parser.add_argument('--checkpoint_interval', type=int, default=5, help="Save history every N steps")
    parser.add_argument('--gpu', action='store_true', help="Use GPU backend for JAX")
    parser.add_argument('--curriculum', action='store_true', help="Use curriculum learning (10s to 25s)")
    parser.add_argument('--local_test', action='store_true', help="Run quick local test to check pipeline")
    parser.add_argument('--small', action='store_true', help="Use small network (16 cells) for debugging")
    parser.add_argument('--temp', type=float, default=2.0, help="Temperature for soft spike rate approximation")
    parser.add_argument('--seed', type=int, default=64, help="Random seed for parameter initialization and noise generation")
    
    args = parser.parse_args()
    
    if args.local_test:
        args.iterations = 3
        args.duration = 2000.0
        args.lr = 0.01
        args.curriculum = False
        args.small = True
        print(">>> LOCAL TEST MODE SELECTED <<<")
        
    run_optimization(args)
