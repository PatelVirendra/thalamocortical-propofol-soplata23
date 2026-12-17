import os
import sys
import pickle
import numpy as np
import matplotlib.pyplot as plt

# Ensure parent directory and Jaxley directories are in path
sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'Jaxley-implementation'))

# Set plotting style for publication-quality figures
plt.rcParams.update({
    'font.family': 'sans-serif',
    'font.sans-serif': ['Arial', 'Helvetica', 'DejaVu Sans'],
    'font.size': 11,
    'axes.labelsize': 12,
    'axes.titlesize': 13,
    'xtick.labelsize': 10,
    'ytick.labelsize': 10,
    'legend.fontsize': 10,
    'figure.titlesize': 14,
    'savefig.bbox': 'tight',
    'savefig.dpi': 300
})

PARAM_NAMES = [
    r'$g_{AMPA}^{PY\rightarrow IN}$',
    r'$g_{GABA_A}^{IN\rightarrow PY}$',
    r'$g_{AMPA}^{TC\rightarrow IN}$',
    r'$g_{AMPA}^{TC\rightarrow PY}$',
    r'$g_{AMPA}^{PY\rightarrow PY}$'
]

PARAM_KEYS = [
    'gAMPA_PY_IN',
    'gGABAA_IN_PY',
    'gAMPA_TC_IN',
    'gAMPA_TC_PY',
    'gAMPA_PY_PY'
]

def load_histories():
    ga_path = os.path.join('..', 'NEURON-implementation', 'ga_history.pkl')
    if not os.path.exists(ga_path):
        ga_path = os.path.join('NEURON-implementation', 'ga_history.pkl')
    if not os.path.exists(ga_path):
        ga_path = 'ga_history.pkl'
        
    jaxley_path = os.path.join('..', 'Jaxley-implementation', 'jaxley_opt_history.pkl')
    if not os.path.exists(jaxley_path):
        jaxley_path = os.path.join('Jaxley-implementation', 'jaxley_opt_history.pkl')
    if not os.path.exists(jaxley_path):
        jaxley_path = 'jaxley_opt_history.pkl'
        
    ga_history = None
    jaxley_history = None
    
    if os.path.exists(ga_path):
        try:
            with open(ga_path, 'rb') as f:
                ga_history = pickle.load(f)
            print(f"Loaded GA history from {ga_path}")
        except Exception as e:
            print(f"Error loading GA history: {e}")
            
    if os.path.exists(jaxley_path):
        try:
            with open(jaxley_path, 'rb') as f:
                jaxley_history = pickle.load(f)
            print(f"Loaded Jaxley history from {jaxley_path}")
        except Exception as e:
            print(f"Error loading Jaxley history: {e}")
            
    return ga_history, jaxley_history

def analyze_ga_sensitivity(ga_hist, save_dir):
    """Analyze parameter sensitivity using correlation in the GA population."""
    if ga_hist is None:
        print("GA history not found. Skipping GA historical sensitivity analysis.")
        return
        
    # Get the final generation population (which clusters near the optimum)
    final_gen = ga_hist[-1]
    pop = np.array(final_gen['population']) # shape (pop_size, 5) in log10 S/cm2
    losses = np.array(final_gen['losses'])
    
    # Calculate Pearson correlation coefficient between each parameter and the loss
    correlations = []
    for i in range(5):
        corr = np.corrcoef(pop[:, i], losses)[0, 1]
        correlations.append(corr)
        
    fig, ax = plt.subplots(figsize=(7, 4.5))
    colors = ['#1f77b4' if c > 0 else '#ff7f0e' for c in correlations]
    bars = ax.bar(PARAM_NAMES, correlations, color=colors, edgecolor='none', width=0.6)
    
    # Annotate values
    for bar in bars:
        yval = bar.get_height()
        ax.text(bar.get_x() + bar.get_width()/2, yval + (0.02 if yval >= 0 else -0.05),
                f"{yval:.2f}", ha='center', va='bottom', fontsize=9, fontweight='bold')
                
    ax.axhline(0, color='gray', linewidth=0.8, linestyle='--')
    ax.set_ylabel('Correlation with Loss')
    ax.set_title('GA Parameter Sensitivity (Final Gen Population Correlation)')
    ax.grid(True, axis='y', linestyle=':', alpha=0.5)
    ax.set_ylim(-1.1, 1.1)
    
    plt.tight_layout()
    plt.savefig(os.path.join(save_dir, 'ga_parameter_sensitivity.png'), dpi=300)
    plt.savefig(os.path.join(save_dir, 'ga_parameter_sensitivity.pdf'))
    plt.close()
    print("Generated GA historical sensitivity plot.")

def analyze_jaxley_sensitivity(jax_hist, save_dir):
    """Analyze parameter sensitivity using gradients in Jaxley history."""
    if jax_hist is None:
        print("Jaxley history not found. Skipping Jaxley historical sensitivity analysis.")
        return
        
    # Extract absolute gradients for each parameter over the course of optimization
    steps = [item['step'] for item in jax_hist]
    grads = np.array([item['grads'] for item in jax_hist]) # shape (steps, 5)
    
    # Plot absolute gradient trajectories (log-scale)
    fig, ax = plt.subplots(figsize=(8, 4.5))
    for i in range(5):
        ax.plot(steps, np.abs(grads[:, i]), label=PARAM_NAMES[i], linewidth=2)
        
    ax.set_yscale('log')
    ax.set_xlabel('Optimization Step')
    ax.set_ylabel('Absolute Gradient Value')
    ax.set_title('Jaxley Parameter Sensitivity (Gradient Trajectories)')
    ax.grid(True, which="both", linestyle=':', alpha=0.5)
    ax.legend(frameon=True, facecolor='white', edgecolor='none')
    
    plt.tight_layout()
    plt.savefig(os.path.join(save_dir, 'jaxley_gradient_sensitivity.png'), dpi=300)
    plt.savefig(os.path.join(save_dir, 'jaxley_gradient_sensitivity.pdf'))
    plt.close()
    print("Generated Jaxley historical sensitivity plot.")

def run_live_perturbation_sweep(save_dir):
    """Run a live perturbation sweep around optimal parameters using Jaxley on a small network."""
    print("\n" + "="*80)
    print("RUNNING LIVE PERTURBATION SWEEP USING JAXLEY")
    print("="*80)
    
    # Imports inside function to avoid JAX CPU forcing unless needed
    import jax
    import jax.numpy as jnp
    from jaxley.integrate import build_init_and_step_fn
    import config_jaxley as cfg
    from network_jaxley import build_network, _cell_area_cm2, _dend_area_cm2, _normalizing_factor
    from run_simulation import set_initial_conditions
    from optimize_jaxley import pregenerate_stimulus_all, butter_bandpass_coeffs, sosfilt_jax, soft_spike_rate
    
    # Force CPU to avoid occupying GPU for quick sensitivity sweeps
    jax.config.update('jax_platform_name', 'cpu')
    
    # Configuration matches small network test
    Npy = 10; Ninh = 2; Ntc = 2; Nre = 2; N = 16
    cfg.Npy = Npy; cfg.Ninh = Ninh; cfg.Ntc = Ntc; cfg.Nre = Nre; cfg.N = N
    
    duration = 2000.0
    dt = 0.01
    
    print("Building network for sweep...")
    net, py_cells, in_cells, tc_cells, re_cells = build_network()
    
    # Expose somatic and dendritic areas for conductance conversion using cell objects
    py_soma_area = _cell_area_cm2(py_cells[0])
    py_dend_area = _dend_area_cm2(py_cells[0])
    in_area = _cell_area_cm2(in_cells[0])
    tc_area = _cell_area_cm2(tc_cells[0])
    re_area = _cell_area_cm2(re_cells[0])
    
    tc_area_cm2 = tc_area
    re_area_cm2 = re_area
    
    # Connect and stimulate on soma
    for i in range(Npy):
        net.cell(i).branch(1).comp(0).stimulate(np.zeros(1, dtype=np.float32))
    tc_start = Npy + Ninh
    re_start = Npy + Ninh + Ntc
    for k in range(Ntc):
        net.cell(tc_start + k).branch(0).comp(0).stimulate(np.zeros(1, dtype=np.float32))
    for m in range(Nre):
        net.cell(re_start + m).branch(0).comp(0).stimulate(np.zeros(1, dtype=np.float32))
        
    set_initial_conditions(net, cfg.randSeed, Npy, Ninh, Ntc, Nre, cfg.current_state_params)
    net.record('v')
    
    # Match edges configuration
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

    # Set parameters on edge views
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
    init_fn, step_fn = build_init_and_step_fn(net, solver="bwd_euler")
    
    initial_states, _ = init_fn([])
    _, base_params = init_fn([])
    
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
    
    params_dict = cfg.current_state_params.copy()
    
    stimulus_all = pregenerate_stimulus_all(
        duration, dt, Npy, Ninh, Ntc, Nre, params_dict['include_thalamus'], cfg.randSeed,
        params_dict, py_dend_area, tc_area_cm2, re_area_cm2
    )
    
    downsample_factor = 500
    dt_down = dt * downsample_factor
    fs_down = 1000.0 / dt_down
    sos_slow = butter_bandpass_coeffs(0.1, 1.0, fs_down, order=2)
    sos_fast = butter_bandpass_coeffs(8.0, 20.0, fs_down, order=2)
    
    # Load GA optimal parameters as baseline
    baseline_params = np.array([7.886938e-05, 1.652428e-04, 7.707596e-05, 1.456789e-05, 5.099541e-06])
    
    # Normalization factors (same as GA fitness function)
    Radius = 10
    nf1 = _normalizing_factor(Radius, Npy, Npy, remove_recurrent=True)
    nf3 = _normalizing_factor(Radius, Npy, Ninh, remove_recurrent=False)
    nf5 = _normalizing_factor(Radius, Ninh, Npy, remove_recurrent=False)
    
    nf11 = float(np.clip((2 * Radius + 1) / (Npy / Ntc), 0, Ntc))
    nf12 = float(np.clip((2 * Radius + 1) / (Ninh / Ntc), 0, Ntc))
    
    # Define loss function for forward run only
    def run_simulation(val_list):
        # Convert density conductances (S/cm2) to absolute conductances (uS)
        gS_PY_IN = val_list[0] * in_area * 1e6 / nf3
        gS_IN_PY = val_list[1] * py_soma_area * 1e6 / nf5
        gS_TC_IN = val_list[2] * in_area * 1e6 / nf12
        gS_TC_PY = val_list[3] * py_dend_area * 1e6 / nf11
        gS_PY_PY = val_list[4] * py_dend_area * 1e6 / nf1
        
        trainable_values = [gS_PY_IN, gS_IN_PY, gS_TC_IN, gS_TC_PY, gS_PY_PY]
        
        # Inject parameters
        all_params = {k: v for k, v in base_params.items()}
        for (key, inds), val in zip(trainable_inject_info, trainable_values):
            all_params[key] = all_params[key].at[inds].set(val)
            
        # Run step-by-step
        chunk_size_ms = 50.0
        chunk_steps = int(chunk_size_ms / dt)
        cur_n_steps = int(duration / dt)
        n_chunks = int(duration / chunk_size_ms)
        
        stim_sliced = stimulus_all[:cur_n_steps]
        stim_chunks = stim_sliced.reshape(n_chunks, chunk_steps, -1)
        
        def run_chunk(carry_states, chunk_stim):
            def body_fn(state, stim_step):
                ext_step = {"i": stim_step}
                state = step_fn(state, all_params, ext_step, external_inds, dt)
                recs = state['v'][rec_inds_jax]
                return state, recs
            final_state, recordings = jax.lax.scan(body_fn, carry_states, chunk_stim)
            return final_state, recordings
            
        _, recordings_all = jax.lax.scan(run_chunk, initial_states, stim_chunks)
        recordings_flat = recordings_all.reshape(cur_n_steps, -1)
        
        # Calculate rates
        py_trace = recordings_flat[:, :Npy]
        r_py = soft_spike_rate(py_trace, -25.0, 2.0, duration / 1000.0)
        
        # EEG
        eeg_simulated = jnp.mean(recordings_flat[:, :Npy], axis=1)
        eeg_down = eeg_simulated[::downsample_factor]
        slow_wave = sosfilt_jax(sos_slow, eeg_down)
        rms_slow = jnp.sqrt(jnp.mean(slow_wave**2) + 1e-8)
        
        # Loss: simplified metric (negative of slow wave amplitude or deviation from baseline)
        return rms_slow
        
    run_sim_jit = jax.jit(run_simulation)
    
    # ------------------------------------------------------------------------
    # Perturbation Sweep
    # ------------------------------------------------------------------------
    multipliers = np.array([0.1, 0.2, 0.5, 0.8, 1.0, 1.2, 1.5, 2.0, 5.0, 10.0])
    sweep_results = {}
    
    # First call to compile the JAX graph
    print("Compiling network for sweep...")
    run_sim_jit(baseline_params)
    print("Compilation finished.")
    
    for i in range(5):
        param_key = PARAM_KEYS[i]
        param_name = PARAM_NAMES[i]
        print(f"Sweeping parameter: {param_key} ...")
        losses = []
        for mult in multipliers:
            perturbed = baseline_params.copy()
            perturbed[i] = baseline_params[i] * mult
            loss_val = float(run_sim_jit(perturbed))
            losses.append(loss_val)
        sweep_results[param_key] = np.array(losses)
        
    # Plot 1D sensitivity curves
    fig, axes = plt.subplots(5, 1, figsize=(8, 11), sharex=True)
    for i in range(5):
        ax = axes[i]
        param_key = PARAM_KEYS[i]
        param_name = PARAM_NAMES[i]
        
        ax.plot(multipliers, sweep_results[param_key], marker='o', color='#1f77b4', linewidth=2)
        ax.axvline(1.0, color='gray', linestyle='--', alpha=0.8, label='Optimal Baseline')
        ax.set_xscale('log')
        ax.set_ylabel('EEG Amplitude\n(RMS, mV)')
        ax.set_title(f'Sensitivity Profile for {param_name}', fontsize=11)
        ax.grid(True, which="both", linestyle=':', alpha=0.5)
        if i == 0:
            ax.legend(frameon=True, loc='best')
            
    axes[-1].set_xlabel('Parameter Value Multiplier (log-scale)')
    plt.suptitle('Parameter Perturbation Sensitivity Profiles', y=0.99)
    plt.tight_layout()
    plt.savefig(os.path.join(save_dir, 'parameter_sensitivity_profiles.png'), dpi=300)
    plt.savefig(os.path.join(save_dir, 'parameter_sensitivity_profiles.pdf'))
    plt.close()
    
    # Save sweep data
    with open(os.path.join(save_dir, 'sensitivity_sweep_results.pkl'), 'wb') as f:
        pickle.dump({'multipliers': multipliers, 'results': sweep_results}, f)
    print(f"Live sensitivity profiles generated and saved to '{save_dir}'.")

if __name__ == '__main__':
    save_dir = os.path.join('..', 'results', 'figures', 'comparison')
    if not os.path.exists(save_dir):
        save_dir = os.path.join('results', 'figures', 'comparison')
    os.makedirs(save_dir, exist_ok=True)
    
    # 1. Historical sensitivity
    ga_hist, jax_hist = load_histories()
    analyze_ga_sensitivity(ga_hist, save_dir)
    analyze_jaxley_sensitivity(jax_hist, save_dir)
    
    # 2. Live sweep
    try:
        run_live_perturbation_sweep(save_dir)
    except Exception as e:
        print(f"Error running live perturbation sweep: {e}")
        import traceback
        traceback.print_exc()
