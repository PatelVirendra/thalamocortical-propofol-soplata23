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
# float32 (7 sig. digits) is numerically sufficient for biophysical voltage ranges.
jax.config.update("jax_enable_x64", False)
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
    return jnp.array(sos, dtype=jnp.float32)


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


def discrete_spike_rate(v_trace, threshold, duration_s):
    # v_trace shape: (ntime, ncells)
    v_curr = v_trace[1:]
    v_prev = v_trace[:-1]
    
    # Exact crossing detection: v_curr >= threshold and v_prev < threshold
    crossings = (v_curr >= threshold) & (v_prev < threshold)
    
    # Total spikes per cell, averaged across cells, divided by duration
    spike_counts = jnp.sum(crossings, axis=0)
    rate = jnp.mean(spike_counts) / duration_s
    return rate


def soft_mean_spike_rate(v_trace, threshold, duration_s, sigma=0.2):
    # v_trace shape: (ntime, ncells)
    v_curr = v_trace[1:]
    v_prev = v_trace[:-1]
    
    # Soft crossing: probability of being above threshold NOW
    # times probability of being below threshold PREVIOUSLY
    p_above = jax.nn.sigmoid((v_curr - threshold) / sigma)
    p_below = jax.nn.sigmoid((threshold - v_prev) / sigma)
    soft_crossings = p_above * p_below
    
    # Sum crossings per cell, average across cells, divide by duration
    spike_counts = jnp.sum(soft_crossings, axis=0)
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
# 3. TARGET LOADING AND PREPROCESSING
# ============================================================================
def load_neuron_targets(pkl_path, dt_down=5.0):
    """
    Load and downsample NEURON targets.
    NEURON time array has dt=0.1 ms (10 kHz).
    We downsample to dt_down (default 5.0 ms = 200 Hz).
    """
    import pickle
    with open(pkl_path, 'rb') as f:
        data = pickle.load(f)
    
    target_eeg = data['eeg']['signal']
    target_eeg_dm = target_eeg - np.mean(target_eeg)
    
    # NEURON dt is 0.1ms, so we downsample by dt_down / 0.1
    neuron_dt = 0.1
    downsample_factor = int(round(dt_down / neuron_dt))
    target_eeg_down = target_eeg_dm[::downsample_factor]
    
    # Pre-compute window indices
    # I-state: 5-7s (2s window)
    i_start = int(5000.0 / dt_down)
    i_end = int(7000.0 / dt_down)
    target_win_I = target_eeg_down[i_start:i_end]
    target_psd_I = np.abs(np.fft.rfft(target_win_I))**2
    target_bands_I = np.array([
        np.sum(target_psd_I[1:3]),   # Slow (0.5 - 1.0 Hz)
        np.sum(target_psd_I[16:25]), # Alpha (8.0 - 12.0 Hz)
        np.sum(target_psd_I[16:41])  # Alpha/Low-Beta (8.0 - 20.0 Hz)
    ])
    
    # C-state: 13-15s (2s window)
    c_start = int(13000.0 / dt_down)
    c_end = int(15000.0 / dt_down)
    target_win_C = target_eeg_down[c_start:c_end]
    target_psd_C = np.abs(np.fft.rfft(target_win_C))**2
    target_bands_C = np.array([
        np.sum(target_psd_C[1:3]),   # Slow (0.5 - 1.0 Hz)
        np.sum(target_psd_C[16:25]), # Alpha (8.0 - 12.0 Hz)
        np.sum(target_psd_C[16:41])  # Alpha/Low-Beta (8.0 - 20.0 Hz)
    ])
    
    # Warmup (Phase 1): 0-2s
    w_start = 0
    w_end = int(2000.0 / dt_down)
    target_win_W = target_eeg_down[w_start:w_end]
    target_psd_W = np.abs(np.fft.rfft(target_win_W))**2
    target_bands_W = np.array([
        np.sum(target_psd_W[1:3]),   # Slow (0.5 - 1.0 Hz)
        np.sum(target_psd_W[16:25]), # Alpha (8.0 - 12.0 Hz)
        np.sum(target_psd_W[16:41])  # Alpha/Low-Beta (8.0 - 20.0 Hz)
    ])
    
    return {
        'eeg_down': jnp.array(target_eeg_down),
        'bands_I': jnp.array(target_bands_I),
        'bands_C': jnp.array(target_bands_C),
        'bands_W': jnp.array(target_bands_W),
    }


# ============================================================================
# 4. OPTIMIZATION RUNNER
# ============================================================================
def run_optimization(args):
    print("=" * 80)
    print("JAXLEY GRADIENT DESCENT OPTIMIZATION STARTING")
    print(f"Iterations:     {args.iterations}")
    print(f"Learning Rate:  {args.lr}")
    print(f"Duration:       {args.duration} ms")
    print(f"Target GPU?     {args.gpu}")
    print("=" * 80)
    
    if not args.gpu:
        jax.config.update("jax_platform_name", "cpu")
        print("Forced execution on CPU.")
    else:
        print("Using JAX default GPU backend.")
        
    dt = cfg.time_step
    duration = args.duration
    
    fs_down = 200.0  # Hz
    slow_sos = butter_bandpass_coeffs(0.1, 1.0, fs_down, order=2)
    fast_sos = butter_bandpass_coeffs(8.0, 20.0, fs_down, order=2)
    
    low_bounds = jnp.array([-5.0, -5.0, -5.0, -6.0, -6.0], dtype=jnp.float32)
    high_bounds = jnp.array([-2.0, -3.0, -3.0, -4.0, -4.0], dtype=jnp.float32)
    
    def transform_params(w):
        return low_bounds + (high_bounds - low_bounds) * jax.nn.sigmoid(w)
    
    def inverse_transform(bounded_vals):
        p = (bounded_vals - low_bounds) / (high_bounds - low_bounds)
        p = jnp.clip(p, 1e-6, 1.0 - 1e-6)
        return jnp.log(p / (1.0 - p))
        
    downsample_factor = 500
    dt_down = dt * downsample_factor
    
    def build_simulation_env(is_small, duration_ms):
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
        
        # WE DO NOT USE make_trainable ANYMORE - we construct trainable_params in loss_fn
        net.to_jax()
        
        solver = "bwd_euler"
        init_fn, step_fn = build_init_and_step_fn(net, solver=solver)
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
        
        # Pre-compute synapse index boundaries for direct base_params injection.
        # Ordering in AMPAD_gS: [PY->PY (conn1), PY->IN (conn3)]
        # Ordering in GABAAD_gS: [IN->PY (conn5), IN->IN (conn6 fixed)]
        # Ordering in AMPA_gS: [TC->RE (conn7 fixed), TC->PY (conn11), TC->IN (conn12), PY->TC (conn13 fixed), PY->RE (conn14 fixed)]
        from network_jaxley import netcon_nearest_neighbors
        _Radius = 10
        n_PY_PY = int(netcon_nearest_neighbors(2*_Radius, Npy, Npy, True).sum())
        n_PY_IN = int(netcon_nearest_neighbors(2*_Radius, Npy, Ninh, False).sum())
        n_IN_PY = int(netcon_nearest_neighbors(2*_Radius, Ninh, Npy, False).sum())
        n_IN_IN = int(netcon_nearest_neighbors(2*_Radius, Ninh, Ninh, True).sum())
        n_TC_RE = Ntc * Nre
        n_TC_PY = int(netcon_nearest_neighbors(2*_Radius, Ntc, Npy, False).sum())
        n_TC_IN = int(netcon_nearest_neighbors(2*_Radius, Ntc, Ninh, False).sum())
        # slice indices into AMPA_gS: [0:n_TC_RE]=fixed, [n_TC_RE:n_TC_RE+n_TC_PY]=TC_PY,
        #                             [n_TC_RE+n_TC_PY:n_TC_RE+n_TC_PY+n_TC_IN]=TC_IN, rest fixed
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
            'tc_area_cm2': tc_area_cm2,
            're_area_cm2': re_area_cm2,
            # synapse slice info for differentiable param injection
            'n_PY_PY': n_PY_PY, 'n_PY_IN': n_PY_IN,
            'n_IN_PY': n_IN_PY, 'n_IN_IN': n_IN_IN,
            'ampa_TC_PY_start': ampa_TC_PY_start, 'ampa_TC_PY_end': ampa_TC_PY_end,
            'ampa_TC_IN_start': ampa_TC_IN_start, 'ampa_TC_IN_end': ampa_TC_IN_end,
            'ampa_total': ampa_total,
        }

    target_path = args.target_pkl
    targets = None
    if target_path:
        if os.path.exists(target_path):
            print(f"Loading NEURON ground truth targets from {target_path}...")
            targets = load_neuron_targets(target_path, dt_down=dt_down)
            print("Ground truth targets successfully loaded and pre-computed.")
        else:
            sibling_path = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "NEURON-implementation", target_path)
            if os.path.exists(sibling_path):
                print(f"Loading NEURON ground truth targets from {sibling_path}...")
                targets = load_neuron_targets(sibling_path, dt_down=dt_down)
                print("Ground truth targets successfully loaded and pre-computed.")
            else:
                print(f"Warning: target pkl path {target_path} not found. Running without ground truth targets.")

    # Exact GA optimal parameters from ga_run.log (Generation 28, seed 64, Loss=0.0993)
    ground_truth_linear = jnp.array([
        7.886938e-05,  # gAMPA_PY_IN
        1.652428e-04,  # gGABAA_IN_PY
        7.707596e-05,  # gAMPA_TC_IN
        1.456789e-05,  # gAMPA_TC_PY
        5.099541e-06,  # gAMPA_PY_PY
    ], dtype=jnp.float32)
    ground_truth_log10 = jnp.log10(ground_truth_linear)
    
    batch_size = args.batch_size
    rng = np.random.default_rng(args.seed)
    config_default_linear = jnp.array([
        cfg.current_state_params['gAMPA_PY_IN'],
        cfg.current_state_params['gGABAA_IN_PY'],
        cfg.current_state_params['gAMPA_TC_IN'],
        cfg.current_state_params['gAMPA_TC_PY'],
        cfg.current_state_params['gAMPA_PY_PY']
    ], dtype=jnp.float32)
    config_default_log10 = jnp.log10(config_default_linear)

    if getattr(args, 'config_init', False):
        print("Initializing shared parameters at exact config default parameters...")
        # WARNING: config default gAMPA_PY_IN=1e-3 is AT the upper bound (log10=-3.0),
        # causing sigmoid saturation (w≈13.8, gradient≈0). Use --ga_init instead.
        w = inverse_transform(config_default_log10)
    elif getattr(args, 'ga_init', False):
        print("Initializing shared parameters at GA optimal values (mid-range, gradient-friendly)...")
        w = inverse_transform(ground_truth_log10)
    elif args.random_init or getattr(args, 'full_random_init', False):
        print("Initializing shared parameters uniformly within parameter bounds (GA-style)...")
        u = rng.uniform(0.0, 1.0, size=5)
        init_log10 = low_bounds + (high_bounds - low_bounds) * jnp.array(u, dtype=jnp.float32)
        w = inverse_transform(init_log10)
    else:
        print("Initializing shared parameters at exact GA optimal parameters (identity test)...")
        w = inverse_transform(ground_truth_log10)
    
    # Define generic loss_fn that captures environment references via argument
    def loss_fn(w, states_carry, stim_all, cur_duration, env, targets, stage='full'):
        py_dend_area, py_soma_area, in_area, nf1, nf3, nf5, nf11, nf12 = env['areas_and_nfs']
        log_densities = transform_params(w)
        densities = 10**log_densities
        
        gS_PY_IN = densities[0] * in_area * 1e6 / nf3
        gS_IN_PY = densities[1] * py_soma_area * 1e6 / nf5
        gS_TC_IN = densities[2] * in_area * 1e6 / nf12
        gS_TC_PY = densities[3] * py_dend_area * 1e6 / nf11
        gS_PY_PY = densities[4] * py_dend_area * 1e6 / nf1
        
        # Differentiable parameter injection via direct slice replacement in base_params.
        # init_fn() is NOT differentiable (it copies values via non-JAX-traceable assignment),
        # so we directly build all_params by replacing the trainable synapse conductance
        # slices with differentiable expressions derived from w.
        bp = env['base_params']
        n_PY_PY = env['n_PY_PY']; n_PY_IN = env['n_PY_IN']
        n_IN_PY = env['n_IN_PY']; n_IN_IN = env['n_IN_IN']
        ampa_ts  = env['ampa_TC_PY_start']; ampa_te  = env['ampa_TC_PY_end']
        ampa_is  = env['ampa_TC_IN_start']; ampa_ie  = env['ampa_TC_IN_end']
        ampa_tot = env['ampa_total']

        # AMPAD_gS: [PY->PY | PY->IN]
        new_AMPAD_gS = jnp.concatenate([
            jnp.full(n_PY_PY, gS_PY_PY),
            jnp.full(n_PY_IN, gS_PY_IN),
        ])
        # GABAAD_gS: [IN->PY (trainable) | IN->IN (fixed)]
        new_GABAAD_gS = jnp.concatenate([
            jnp.full(n_IN_PY, gS_IN_PY),
            bp['GABAAD_gS'][n_IN_PY:],  # fixed IN->IN portion
        ])
        # AMPA_gS: [TC->RE fixed | TC->PY trainable | TC->IN trainable | PY->TC fixed | PY->RE fixed]
        new_AMPA_gS = jnp.concatenate([
            bp['AMPA_gS'][:ampa_ts],          # TC->RE fixed
            jnp.full(ampa_te - ampa_ts, gS_TC_PY),  # TC->PY trainable
            jnp.full(ampa_ie - ampa_is, gS_TC_IN),  # TC->IN trainable
            bp['AMPA_gS'][ampa_ie:],          # PY->TC, PY->RE fixed
        ])

        all_params = dict(bp)
        all_params['AMPAD_gS']  = new_AMPAD_gS
        all_params['GABAAD_gS'] = new_GABAAD_gS
        all_params['AMPA_gS']   = new_AMPA_gS
            
        chunk_size_ms = 10.0
        chunk_steps = int(chunk_size_ms / dt)
        cur_n_steps = int(cur_duration / dt)
        n_chunks = int(cur_duration / chunk_size_ms)
        
        stim_sliced = stim_all[:cur_n_steps]
        stim_chunks = stim_sliced.reshape(n_chunks, chunk_steps, -1)
        
        # 1. Forward Pass (No gradients, pure inference for speed and memory efficiency)
        all_params_forward = jax.tree_util.tree_map(jax.lax.stop_gradient, all_params)
        
        @jax.checkpoint
        def run_chunk_forward(carry_states, chunk_stim):
            carry_states_detached = jax.tree_util.tree_map(jax.lax.stop_gradient, carry_states)
            def body_fn(state, stim_step):
                ext_step = {"i": stim_step}
                state = env['step_fn'](state, all_params_forward, ext_step, env['external_inds'], dt)
                state = jax.tree_util.tree_map(jax.lax.stop_gradient, state)
                recs = state['v'][env['rec_inds_jax']]
                return state, recs
                
            final_state, recordings = jax.lax.scan(body_fn, carry_states_detached, chunk_stim)
            final_state_stopped = jax.tree_util.tree_map(jax.lax.stop_gradient, final_state)
            recordings_stopped = jax.lax.stop_gradient(recordings)
            return final_state_stopped, (final_state_stopped, recordings_stopped)

        # Run forward pass (with zero gradients) to collect intermediate states at chunk boundaries
        _, (final_states_history, recordings_all) = jax.lax.scan(run_chunk_forward, states_carry, stim_chunks)
        recordings_flat = recordings_all.reshape(cur_n_steps, -1)
        
        # Compute exact/discrete spike rates for diagnostic prints (from forward pass)
        threshold = -25.0
        threshold_py = -25.0
        threshold_in = -25.0
        threshold_tc = -15.0
        threshold_re = -25.0
        cur_duration_s = cur_duration / 1000.0
        r_py = jax.lax.stop_gradient(discrete_spike_rate(recordings_flat[:, env['py_soma_cols']], threshold, cur_duration_s))
        r_in = jax.lax.stop_gradient(discrete_spike_rate(recordings_flat[:, env['in_soma_cols']], threshold, cur_duration_s))
        r_tc = jax.lax.stop_gradient(discrete_spike_rate(recordings_flat[:, env['tc_soma_cols']], threshold, cur_duration_s))
        r_re = jax.lax.stop_gradient(discrete_spike_rate(recordings_flat[:, env['re_soma_cols']], threshold, cur_duration_s))
        
        # 2. Backward Pass (Truncated BPTT: gradients flow through all_params at each step,
        # but the voltage carry is detached at chunk boundaries to prevent gradient explosion
        # over thousands of sequential ODE solver steps in float32.)
        @jax.checkpoint
        def run_chunk_backward(carry_states, chunk_stim):
            # Detach voltage carry at chunk boundary - only params (all_params) carry gradients
            carry_detached = jax.tree_util.tree_map(jax.lax.stop_gradient, carry_states)
            
            def body_fn(state, stim_step):
                ext_step = {"i": stim_step}
                state = env['step_fn'](state, all_params, ext_step, env['external_inds'], dt)
                recs = state['v'][env['rec_inds_jax']]
                return state, recs
            final_state, recordings = jax.lax.scan(body_fn, carry_detached, chunk_stim)
            return final_state, recordings

        if cur_duration < 20000.0:
            # Fallback/local test mode or shorter curriculum phase
            if cur_duration >= 4000.0:
                # Slice the last 2.0s window to speed up compilation and execution
                start_chunk = n_chunks - 200
                state_init = jax.tree_util.tree_map(lambda x: x[start_chunk - 1], final_states_history)
                stim_window = stim_chunks[start_chunk:n_chunks]
                _, recs_chunks = jax.lax.scan(run_chunk_backward, state_init, stim_window)
                recs_grad = recs_chunks.reshape(-1, recs_chunks.shape[-1])
                window_duration_s = 2.0
            else:
                # Local test mode (duration < 4s)
                _, recs_chunks = jax.lax.scan(run_chunk_backward, states_carry, stim_chunks)
                recs_grad = recs_chunks.reshape(-1, recs_chunks.shape[-1])
                window_duration_s = cur_duration_s
            
            r_py_soft = soft_mean_spike_rate(recs_grad[:, env['py_soma_cols']], threshold_py, window_duration_s, args.sigma)
            r_in_soft = soft_mean_spike_rate(recs_grad[:, env['in_soma_cols']], threshold_in, window_duration_s, args.sigma)
            r_tc_soft = soft_mean_spike_rate(recs_grad[:, env['tc_soma_cols']], threshold_tc, window_duration_s, args.sigma)
            r_re_soft = soft_mean_spike_rate(recs_grad[:, env['re_soma_cols']], threshold_re, window_duration_s, args.sigma)
            
            eeg = jnp.sum(recs_grad[:, env['py_dend_cols']], axis=1)
            eeg_dm = eeg - jnp.mean(eeg)
            eeg_down = eeg_dm[::downsample_factor]
            
            slow_wave = sosfiltfilt_jax(slow_sos, eeg_down)
            fast_wave = sosfiltfilt_jax(fast_sos, eeg_down)
            rms_slow = jnp.sqrt(jnp.mean(slow_wave**2) + 1e-12)
            rms_fast = jnp.sqrt(jnp.mean(fast_wave**2) + 1e-12)
            ratio = rms_fast / rms_slow
            
            loss_eeg_C = jnp.where(ratio < 0.8, (0.8 - ratio) / 0.8,
                                   jnp.where(ratio > 1.2, (ratio - 1.2) / 1.2, 0.0))
            loss_eeg_I = 0.0
            loss_amp = 0.0
            
            # Setup info placeholders for local test
            rms_slow_I = 0.0; rms_fast_I = 0.0; ratio_I = 0.0
            rms_slow_C = rms_slow; rms_fast_C = rms_fast; ratio_C = ratio
            
        else:
            # Re-simulate I-state window (5-7.5s, chunks 500 to 749)
            state_I_init = jax.tree_util.tree_map(lambda x: x[499], final_states_history)
            stim_I = stim_chunks[500:750]
            _, recs_I_chunks = jax.lax.scan(run_chunk_backward, state_I_init, stim_I)
            recs_I = recs_I_chunks.reshape(-1, recs_I_chunks.shape[-1])
            
            # Re-simulate C-state window (20-22.5s, chunks 2000 to 2249)
            state_C_init = jax.tree_util.tree_map(lambda x: x[1999], final_states_history)
            stim_C = stim_chunks[2000:2250]
            _, recs_C_chunks = jax.lax.scan(run_chunk_backward, state_C_init, stim_C)
            recs_C = recs_C_chunks.reshape(-1, recs_C_chunks.shape[-1])
            
            # 1. Differentiable mean spike rates (averaged across both 2.5s windows)
            r_py_soft = 0.5 * soft_mean_spike_rate(recs_I[:, env['py_soma_cols']], threshold_py, 2.5, args.sigma) + \
                        0.5 * soft_mean_spike_rate(recs_C[:, env['py_soma_cols']], threshold_py, 2.5, args.sigma)
            r_in_soft = 0.5 * soft_mean_spike_rate(recs_I[:, env['in_soma_cols']], threshold_in, 2.5, args.sigma) + \
                        0.5 * soft_mean_spike_rate(recs_C[:, env['in_soma_cols']], threshold_in, 2.5, args.sigma)
            r_tc_soft = 0.5 * soft_mean_spike_rate(recs_I[:, env['tc_soma_cols']], threshold_tc, 2.5, args.sigma) + \
                        0.5 * soft_mean_spike_rate(recs_C[:, env['tc_soma_cols']], threshold_tc, 2.5, args.sigma)
            r_re_soft = 0.5 * soft_mean_spike_rate(recs_I[:, env['re_soma_cols']], threshold_re, 2.5, args.sigma) + \
                        0.5 * soft_mean_spike_rate(recs_C[:, env['re_soma_cols']], threshold_re, 2.5, args.sigma)
            
            # 2. I-state EEG Ratio
            eeg_I = jnp.sum(recs_I[:, env['py_dend_cols']], axis=1)
            eeg_I_dm = eeg_I - jnp.mean(eeg_I)
            eeg_I_down = eeg_I_dm[::downsample_factor]
            slow_I = sosfiltfilt_jax(slow_sos, eeg_I_down)
            fast_I = sosfiltfilt_jax(fast_sos, eeg_I_down)
            rms_slow_I = jnp.sqrt(jnp.mean(slow_I**2) + 1e-12)
            rms_fast_I = jnp.sqrt(jnp.mean(fast_I**2) + 1e-12)
            ratio_I = rms_fast_I / rms_slow_I
            loss_eeg_I = jnp.maximum(0.0, (ratio_I - 0.25) / 0.25)
            
            # 3. C-state EEG Ratio
            eeg_C = jnp.sum(recs_C[:, env['py_dend_cols']], axis=1)
            eeg_C_dm = eeg_C - jnp.mean(eeg_C)
            eeg_C_down = eeg_C_dm[::downsample_factor]
            slow_C = sosfiltfilt_jax(slow_sos, eeg_C_down)
            fast_C = sosfiltfilt_jax(fast_sos, eeg_C_down)
            rms_slow_C = jnp.sqrt(jnp.mean(slow_C**2) + 1e-12)
            rms_fast_C = jnp.sqrt(jnp.mean(fast_C**2) + 1e-12)
            ratio_C = rms_fast_C / rms_slow_C
            loss_eeg_C = jnp.where(ratio_C < 0.8, (0.8 - ratio_C) / 0.8,
                                   jnp.where(ratio_C > 1.2, (ratio_C - 1.2) / 1.2, 0.0))
            
            # 4. EEG Amplitude Bounds
            loss_amp = 0.0
            # I-state slow RMS: [100, 400] mV
            loss_amp += jnp.maximum(0.0, 100.0 - rms_slow_I)**2 / 10000.0
            loss_amp += jnp.maximum(0.0, rms_slow_I - 400.0)**2 / 160000.0
            # I-state fast RMS: <= 80 mV
            loss_amp += jnp.maximum(0.0, rms_fast_I - 80.0)**2 / 6400.0
            # C-state slow RMS: [30, 200] mV
            loss_amp += jnp.maximum(0.0, 30.0 - rms_slow_C)**2 / 900.0
            loss_amp += jnp.maximum(0.0, rms_slow_C - 200.0)**2 / 40000.0
            # C-state fast RMS: [30, 200] mV
            loss_amp += jnp.maximum(0.0, 30.0 - rms_fast_C)**2 / 900.0
            loss_amp += jnp.maximum(0.0, rms_fast_C - 200.0)**2 / 40000.0

        # Mean rate relative abs error MSE
        t_py, t_in, t_tc, t_re = 6.96, 13.60, 12.29, 43.10
        loss_rates = (
            jnp.abs(r_py_soft - t_py) / t_py +
            jnp.abs(r_in_soft - t_in) / t_in +
            jnp.abs(r_tc_soft - t_tc) / t_tc +
            jnp.abs(r_re_soft - t_re) / t_re
        )
        
        # Weighted total loss
        # Weighted total loss
        if stage == 'rate_only':
            total_loss = loss_rates
        else:
            total_loss = 1.0 * loss_rates + 3.0 * loss_eeg_C + 2.0 * loss_eeg_I + 2.0 * loss_amp
        
        info = {
            'r_py': r_py, 'r_in': r_in, 'r_tc': r_tc, 'r_re': r_re,
            'r_py_soft': r_py_soft, 'r_in_soft': r_in_soft, 'r_tc_soft': r_tc_soft, 'r_re_soft': r_re_soft,
            'loss_rates': loss_rates,
            'loss_eeg_C': loss_eeg_C,
            'loss_eeg_I': loss_eeg_I,
            'loss_amp': loss_amp,
            'ratio_I': ratio_I,
            'ratio_C': ratio_C,
            'rms_slow_I': rms_slow_I,
            'rms_fast_I': rms_fast_I,
            'rms_slow_C': rms_slow_C,
            'rms_fast_C': rms_fast_C,
        }
        return total_loss, info

    env = build_simulation_env(getattr(args, 'small', False), duration)

    # --- Multi-seed batching: each batch element gets a different noise seed ---
    # This forces the optimizer to find parameters that robustly produce both
    # I-state and C-state across diverse noise realizations, preventing seed overfitting.
    Npy = env['base_params']['AMPAD_gS'].shape[0]  # dummy; we use cfg values
    is_small = getattr(args, 'small', False)
    _Npy  = 10 if is_small else 100
    _Ninh = 2  if is_small else 20
    _Ntc  = 2  if is_small else 20
    _Nre  = 2  if is_small else 20
    params_dict = cfg.current_state_params.copy()
    py_dend_area = env['areas_and_nfs'][0]
    # Recompute tc/re areas from env (stored as nf11/nf12; areas not stored separately)
    # We regenerate stimulus arrays for each seed.
    stim_list_batch = []
    print(f"Generating {args.batch_size} stimulus arrays with seeds {args.seed}..{args.seed + args.batch_size - 1}...")
    # Retrieve tc/re areas stored in env (recomputed from build_simulation_env geometry)
    _tc_area = env.get('tc_area_cm2', 0.0)
    _re_area = env.get('re_area_cm2', 0.0)
    for bi in range(args.batch_size):
        seed_i = args.seed + bi
        stim_i = pregenerate_stimulus_all(
            duration, dt, _Npy, _Ninh, _Ntc, _Nre,
            params_dict['include_thalamus'], seed_i, params_dict,
            env['areas_and_nfs'][0],  # py_dend_area
            _tc_area, _re_area
        )
        stim_list_batch.append(stim_i)
    # Stack: shape [batch_size, n_steps, n_neurons]
    stimulus_batch = jnp.stack(stim_list_batch, axis=0)
    print(f"Stimulus batch shape: {stimulus_batch.shape}")

    warmup_steps = min(3, max(1, args.iterations // 5))
    # Linear warmup to peak_value, then constant lr for the remainder.
    # Cosine decay was premature: the optimizer needs full lr throughout
    # to escape the chaotic high-error starting region.
    schedule = optax.join_schedules(
        schedules=[
            optax.linear_schedule(init_value=0.0, end_value=args.lr, transition_steps=warmup_steps),
            optax.constant_schedule(args.lr),
        ],
        boundaries=[warmup_steps],
    )

    opt = optax.adam(schedule)
    opt_state = opt.init(w)
    
    history_file = "jaxley_opt_history.pkl"
    history = []
    best_loss = float('inf')
    best_params = None
    start_iter = 0

    if getattr(args, 'resume', False):
        if os.path.exists(history_file):
            try:
                with open(history_file, "rb") as f:
                    history = pickle.load(f)
                if len(history) > 0:
                    last_item = history[-1]
                    start_iter = last_item['step']
                    w = jnp.array(last_item['raw_w'])
                    if w.ndim > 1:
                        print("Converting loaded vmapped weights to shared parameters...")
                        w = w[0]
                    
                    loaded_opt_state = jax.tree_util.tree_map(jnp.array, last_item['opt_state'])
                    
                    def extract_first_batch(x):
                        if hasattr(x, 'shape') and len(x.shape) > 0 and x.shape[0] == batch_size:
                            return x[0]
                        return x
                    
                    try:
                        opt_state = jax.tree_util.tree_map(extract_first_batch, loaded_opt_state)
                    except Exception:
                        print("Could not parse loaded opt_state shape, re-initializing optimizer state...")
                        opt_state = opt.init(w)
                    for item in history:
                        if item['loss'] < best_loss:
                            best_loss = item['loss']
                            best_params = jnp.array(item['params'])
                    print(f"Resuming optimization from checkpoint '{history_file}' at Iteration {start_iter + 1}")
                else:
                    print("Checkpoint is empty. Starting from scratch.")
            except Exception as e:
                print(f"Error loading checkpoint: {e}. Starting from scratch.")
        else:
            print("Checkpoint file not found. Starting from scratch.")

    # Cache for JIT-compiled gradient functions of different phases
    phase_fns = {}
    
    def get_phase_grad_fn(phase_duration, phase_stage):
        key = (phase_duration, phase_stage)
        if key not in phase_fns:
            print(f"\nCompiling JAX graph for Phase (duration={phase_duration}ms, stage={phase_stage})...")
            t0 = time.time()
            
            def phase_loss_fn(weights, stim_single):
                return loss_fn(weights, env['initial_states'], stim_single, phase_duration, env, targets, phase_stage)
                
            single_grad_fn = jax.value_and_grad(phase_loss_fn, has_aux=True)
            # vmap ONLY over stimulus_batch, keeping weights shared across seeds
            phase_grad_fn = jax.jit(jax.vmap(single_grad_fn, in_axes=(None, 0)))
            
            # Dry run to compile
            _, _ = phase_grad_fn(w, stimulus_batch)
            print(f"Compilation complete in {time.time() - t0:.1f}s.")
            phase_fns[key] = phase_grad_fn
        return phase_fns[key]

    def get_phase_config(iter_idx):
        if getattr(args, 'local_test', False):
            return 1, args.duration, 'rate_only'
        if iter_idx <= 5:
            return 1, 5000.0, 'rate_only'
        elif iter_idx <= 15:
            return 2, 10000.0, 'rate_only'
        else:
            return 3, args.duration, args.stage
    
    last_good_w = w
    
    for iter_idx in range(start_iter + 1, args.iterations + 1):
        step_start = time.time()
        
        phase_num, phase_duration, phase_stage = get_phase_config(iter_idx)
        phase_grad_fn = get_phase_grad_fn(phase_duration, phase_stage)
        
        (loss_vals, infos), grads = phase_grad_fn(w, stimulus_batch)
        
        # Check for NaNs and exploding gradients (norm > 150.0) per batch element (seed)
        is_nan_loss = jnp.isnan(loss_vals)
        is_nan_grad = jnp.any(jnp.isnan(grads), axis=-1)
        orig_grad_norms = jnp.linalg.norm(grads, axis=-1)
        
        if phase_num < 3:
            is_exploding = orig_grad_norms > 150.0
            is_invalid = is_nan_loss | is_nan_grad | is_exploding
            warning_type = "NaN/exploding"
        else:
            is_invalid = is_nan_loss | is_nan_grad
            warning_type = "NaN"
        
        valid_mask = jnp.where(is_invalid, 0.0, 1.0)
        n_valid = int(jnp.sum(valid_mask))
        
        if n_valid == 0:
            loss_str = ", ".join([f"{float(v):.4e}" for v in loss_vals])
            grad_str = ", ".join([f"{float(g):.4e}" for g in orig_grad_norms])
            print(f"  [Warning] Invalid gradients ({warning_type}) at iter {iter_idx} (All seeds invalid): losses=[{loss_str}], grad_norms=[{grad_str}]. Reverting.")
            w = last_good_w
            opt_state = opt.init(w)
            continue
        elif n_valid < len(loss_vals):
            loss_str = ", ".join([f"{float(v):.4e}" for v in loss_vals])
            grad_str = ", ".join([f"{float(g):.4e}" for g in orig_grad_norms])
            print(f"  [Warning] Invalid gradients ({warning_type}) detected at iter {iter_idx} in {len(loss_vals) - n_valid} seed(s). "
                  f"Ignoring invalid seeds and using the remaining {n_valid} valid seed(s). "
                  f"Losses=[{loss_str}], grad_norms=[{grad_str}]")
            
        last_good_w = w
        
        # Clean invalid elements
        clean_grads = jnp.where(is_invalid[:, None], 0.0, grads)
        clean_losses = jnp.where(is_invalid, 0.0, loss_vals)
        
        grad_norms = jnp.linalg.norm(clean_grads, axis=-1)  # per-batch element L2 norm (before clipping)
        
        # Per-batch gradient clipping (each batch gradient is clipped to L2 norm 1.0)
        grad_norms_keep = jnp.linalg.norm(clean_grads, axis=-1, keepdims=True)
        clip_factors = jnp.minimum(1.0, 1.0 / (grad_norms_keep + 1e-10))
        clipped_grads = clean_grads * clip_factors
        # Average the clipped gradients across only valid seeds
        avg_grad = jnp.sum(clipped_grads, axis=0) / (n_valid + 1e-10)
        
        # Single optimizer update step using the averaged clipped gradient
        updates, opt_state = opt.update(avg_grad, opt_state)
        w = optax.apply_updates(w, updates)
        
        # Reported metrics are averaged across only the valid batch elements (honest evaluation)
        mean_loss_val = float(jnp.sum(clean_losses) / (n_valid + 1e-10))
        mean_info = {}
        for k, v in infos.items():
            clean_v = jnp.where(is_invalid, 0.0, v)
            mean_info[k] = float(jnp.sum(clean_v) / (n_valid + 1e-10))
        
        linear_params = 10**transform_params(w)
        step_time = time.time() - step_start
        relative_errors = jnp.abs(linear_params - ground_truth_linear) / ground_truth_linear
        
        # Gradient diagnostics
        grad_norm_str = ", ".join([f"{float(g):.3e}" for g in grad_norms])
        raw_w_str = ", ".join([f"{float(x):.4f}" for x in w])
        
        step_data = {
            'step': iter_idx,
            'loss': mean_loss_val,
            'params': [float(p) for p in linear_params],
            'grads': [float(g) for g in avg_grad],
            'info': mean_info,
            'time': step_time,
            'raw_w': jax.device_get(w),
            'opt_state': jax.device_get(opt_state)
        }
        history.append(step_data)
        
        is_checkpoint = (iter_idx % args.checkpoint_interval == 0) or (iter_idx == args.iterations)
        if is_checkpoint:
            with open("jaxley_opt_history.pkl", "wb") as f:
                pickle.dump(history, f)
                
        if mean_loss_val < best_loss:
            best_loss = mean_loss_val
            best_params = linear_params
            
        print(f"\n--- Iter {iter_idx}/{args.iterations} (Phase {phase_num}: duration={phase_duration}ms, stage={phase_stage}) (took {step_time:.1f}s) ---")
        print(f"  Total Loss: {mean_loss_val:.4f}")
        print(f"  Learning Rate: {float(schedule(iter_idx - 1)):.6f}")
        print(f"  EEG Losses: I-ratio={mean_info['loss_eeg_I']:.4f} (ratio={mean_info['ratio_I']:.4f}), C-ratio={mean_info['loss_eeg_C']:.4f} (ratio={mean_info['ratio_C']:.4f})")
        print(f"  Rate Loss: {mean_info['loss_rates']:.4f} (PY={mean_info['r_py']:.2f} [soft={mean_info['r_py_soft']:.2f}], IN={mean_info['r_in']:.2f} [soft={mean_info['r_in_soft']:.2f}], TC={mean_info['r_tc']:.2f} [soft={mean_info['r_tc_soft']:.2f}], RE={mean_info['r_re']:.2f} [soft={mean_info['r_re_soft']:.2f}] Hz)")
        print(f"  Amplitude Loss: {mean_info['loss_amp']:.4f}")
        print(f"  RMS: I-slow={mean_info['rms_slow_I']:.2f}, I-fast={mean_info['rms_fast_I']:.2f}, C-slow={mean_info['rms_slow_C']:.2f}, C-fast={mean_info['rms_fast_C']:.2f} mV")
        print(f"  Grad norms (per batch): [{grad_norm_str}]")
        print(f"  Raw w (unconstrained): [{raw_w_str}]")
        print("  Params (linear S/cm2):")
        print(f"    gAMPA_PY_IN  = {linear_params[0]:.6e} (rel err: {relative_errors[0]:.2%})")
        print(f"    gGABAA_IN_PY = {linear_params[1]:.6e} (rel err: {relative_errors[1]:.2%})")
        print(f"    gAMPA_TC_IN  = {linear_params[2]:.6e} (rel err: {relative_errors[2]:.2%})")
        print(f"    gAMPA_TC_PY  = {linear_params[3]:.6e} (rel err: {relative_errors[3]:.2%})")
        print(f"    gAMPA_PY_PY  = {linear_params[4]:.6e} (rel err: {relative_errors[4]:.2%})")
        
    print("\n" + "=" * 80)
    print("OPTIMIZATION COMPLETED")
    linear_params = 10**transform_params(w)  # fallback: current best w
    opt_params = best_params if best_params is not None else linear_params
    opt_loss = best_loss if best_params is not None else float('inf')
    opt_relative_errors = jnp.abs(opt_params - ground_truth_linear) / ground_truth_linear
    print(f"Final/Best Loss: {opt_loss:.4f}")
    print("Optimal parameters (linear S/cm2):")
    print(f"  gAMPA_PY_IN  = {opt_params[0]:.6e} (gt: {ground_truth_linear[0]:.2e}, rel err: {opt_relative_errors[0]:.2%})")
    print(f"  gGABAA_IN_PY = {opt_params[1]:.6e} (gt: {ground_truth_linear[1]:.2e}, rel err: {opt_relative_errors[1]:.2%})")
    print(f"  gAMPA_TC_IN  = {opt_params[2]:.6e} (gt: {ground_truth_linear[2]:.2e}, rel err: {opt_relative_errors[2]:.2%})")
    print(f"  gAMPA_TC_PY  = {opt_params[3]:.6e} (gt: {ground_truth_linear[3]:.2e}, rel err: {opt_relative_errors[3]:.2%})")
    print(f"  gAMPA_PY_PY  = {opt_params[4]:.6e} (gt: {ground_truth_linear[4]:.2e}, rel err: {opt_relative_errors[4]:.2%})")
    print("=" * 80)

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description="Optimize Thalamocortical parameters with Jaxley Differentiable Sim.")
    parser.add_argument('--iterations', type=int, default=100, help="Number of optimization iterations")
    parser.add_argument('--lr', type=float, default=0.01, help="Learning rate for Adam")
    parser.add_argument('--duration', type=float, default=22500.0, help="Simulation duration (ms)")
    parser.add_argument('--checkpoint_interval', type=int, default=3, help="Save history every N steps")
    parser.add_argument('--gpu', action='store_true', help="Use GPU backend for JAX")
    parser.add_argument('--batch_size', type=int, default=1, help="Number of parallel batches")
    parser.add_argument('--local_test', action='store_true', help="Run quick local test to check pipeline")
    parser.add_argument('--small', action='store_true', help="Use small network (16 cells) for debugging")
    parser.add_argument('--seed', type=int, default=151, help="Random seed for parameter initialization and noise generation")
    parser.add_argument('--target_pkl', type=str, default=None, help="Optional path to NEURON simulation pkl for diagnostic comparison")
    parser.add_argument('--random_init', action='store_true', help="Initialize parameters uniformly randomly within parameter bounds (GA-style)")
    parser.add_argument('--full_random_init', action='store_true', help="Initialize parameters uniformly randomly within parameter bounds (GA-style)")
    parser.add_argument('--config_init', action='store_true', help="Initialize parameters from config default parameters (WARNING: gAMPA_PY_IN at upper bound)")
    parser.add_argument('--ga_init', action='store_true', help="Initialize parameters at GA optimal values (mid-range, gradient-friendly)")
    parser.add_argument('--sigma', type=float, default=0.2, help="Sigmoid transition width for differentiable soft spike rate detection")
    parser.add_argument('--resume', action='store_true', help="Resume optimization from the last checkpoint jaxley_opt_history.pkl")
    parser.add_argument('--stage', type=str, choices=['rate_only', 'full'], default='full', help="Optimization stage. rate_only focuses on matching firing rates; full optimizes both rates and EEG features.")
    
    args = parser.parse_args()
    
    if args.local_test:
        args.iterations = 3
        args.duration = 2000.0
        args.lr = 0.01
        args.small = True
        args.batch_size = 1  # single batch for quick local test
        print(">>> LOCAL TEST MODE SELECTED <<<")
        
    run_optimization(args)
