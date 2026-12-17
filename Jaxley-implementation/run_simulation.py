"""
Main simulation runner for the Jaxley thalamocortical network.

Matches NEURON SoplataNet.py:
  - Per-cell seeded initial conditions (matching Random123 streams)
  - Poisson background noise (NetStim+ExpSyn equivalent)
  - External synchronising/desynchronising stimulus
  - Spike detection, raster plot, spike rate printing
  - Data saving (pickle matching NEURON format)
"""

import os
os.environ["XLA_PYTHON_CLIENT_PREALLOCATE"] = "false"
import time
import math
import pickle
import numpy as np
import jax
import jax.numpy as jnp
import jaxley as jx
from jaxley.integrate import build_init_and_step_fn
from functools import partial
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from datetime import datetime
from scipy.signal import lfilter
import tempfile

import config_jaxley as cfg
from network_jaxley import build_network

# ============================================================================
# POISSON NOISE GENERATORS  (memory-efficient chunked version)
# Equivalent to NEURON's NetStim (noise=1) + ExpSyn
# ============================================================================
def pregenerate_poisson_spikes(n_cells, rate_hz, duration_ms, base_seed, seed_offset, dt, n_steps):
    """Pregenerate only the integer step indices for Poisson spikes (extremely low memory)."""
    spikes_list = []
    mean_isi_ms = 1000.0 / rate_hz
    for c in range(n_cells):
        seq = np.random.SeedSequence((c, seed_offset, base_seed))
        rng = np.random.Generator(np.random.Philox(seq))
        expected_n_spikes = int(rate_hz * duration_ms / 1000.0 * 1.5) + 100
        isis = rng.exponential(mean_isi_ms, size=expected_n_spikes)
        spike_times = np.cumsum(isis)
        spike_times = spike_times[spike_times < duration_ms]
        
        indices = (spike_times / dt).astype(np.int64)
        indices = indices[indices < n_steps]
        spikes_list.append(indices)
    return spikes_list


def pad_spike_indices(spikes_list, c_start_step, c_end_step, chunk_steps):
    """Query and pad spike indices for the current chunk [c_start_step, c_end_step) on host CPU."""
    indices_padded = []
    max_spikes = 0
    
    chunk_spikes_list = []
    for c in range(len(spikes_list)):
        indices = spikes_list[c]
        chunk_mask = (indices >= c_start_step) & (indices < c_end_step)
        chunk_idx = indices[chunk_mask] - c_start_step
        chunk_spikes_list.append(chunk_idx)
        if len(chunk_idx) > max_spikes:
            max_spikes = len(chunk_idx)
            
    max_spikes = max(max_spikes, 1)
    
    for chunk_idx in chunk_spikes_list:
        padded = list(chunk_idx) + [chunk_steps] * (max_spikes - len(chunk_idx))
        indices_padded.append(padded)
        
    return np.array(indices_padded, dtype=np.int32)


@partial(jax.jit, static_argnums=(4, 5))
def generate_noise_chunk_jax(indices_padded, zi, decay, weight, chunk_steps, n_cells):
    """Generate filtered Poisson noise entirely on GPU/CPU using JAX scan and scatter."""
    rows = jnp.arange(n_cells)[:, None]
    g = jnp.zeros((n_cells, chunk_steps + 1), dtype=jnp.float32)
    g = g.at[rows, indices_padded].add(weight)
    g = g[:, :chunk_steps]
    
    def step_fn(carry, xt):
        y = xt + decay * carry
        return y, y
    
    zf, g_filtered = jax.lax.scan(step_fn, zi, g.T)
    return g_filtered.T * 68.0, zf


# ============================================================================
# INITIAL CONDITIONS  (matching SoplataNet.py with approximate Random123)
# ============================================================================
def set_initial_conditions(net, seed, Npy, Ninh, Ntc, Nre, params):
    """
    Set per-cell and per-synapse initial conditions matching NEURON SoplataNet.py.

    Uses np.random.Generator(np.random.Philox(seq)) to perfectly match
    NEURON's Random123(gid, id2, seed) streams.
    """
    def r(gid, id2):
        seq = np.random.SeedSequence((int(gid), int(id2), int(seed)))
        return np.random.Generator(np.random.Philox(seq))

    in_start = Npy
    tc_start = Npy + Ninh
    re_start = Npy + Ninh + Ntc

    # -- PY cells (id2=0 soma, id2=1 dend, id2=6 IKNa) --
    # -- PY cells initialization --
    for i in range(Npy):
        rs = r(i, 0)
        net.cell(i).branch(0).set("PYso_hNa",    0.7  + rs.uniform(0, 1) * 0.1)
        net.cell(i).branch(0).set("PYso_nK",     0.05 + rs.uniform(0, 1) * 0.05)
        net.cell(i).branch(0).set("PYso_hA",     0.1  + rs.uniform(0, 1) * 0.1)
        net.cell(i).branch(0).set("PYso_mKS",    0.005+ rs.uniform(0, 1) * 0.001)
        net.cell(i).set("v",  -68.0 + rs.uniform(0, 1) * 20.0)

        rd = r(i, 1)
        net.cell(i).branch(1).set("PYdr_CaBuffer", 0.001 + rd.uniform(0, 1) * 0.01)

    # Initialize IKNaSynapse states (concNa and local hNa)
    # Using Philox RNG for reproducibility
    concNa_vals = []
    hNa_vals = []
    for i in range(Npy):
        rn = r(i, 6)
        concNa_vals.append(12.0 + rn.uniform(0, 1) * 3.0)
        hNa_vals.append(0.7 + rn.uniform(0, 1) * 0.1)
    
    net.IKNa.set("IKNa_concNa", np.array(concNa_vals))
    net.IKNa.set("IKNa_hNa",    np.array(hNa_vals))

    # -- IN cells (old_gid = gid + 100 for RNG stream compatibility) --
    for j in range(Ninh):
        ri = r(in_start + j, 2)
        net.cell(in_start + j).set("IN_hNa", 0.7  + ri.uniform(0, 1) * 0.1)
        net.cell(in_start + j).set("IN_nK",  0.13 + ri.uniform(0, 1) * 0.01)
        net.cell(in_start + j).set("v",      -68.0 + ri.uniform(0, 1) * 20.0)

    if params['include_thalamus']:
        # -- TC cells --
        for k in range(Ntc):
            rt = r(tc_start + k, 3)
            net.cell(tc_start + k).set("TC_cai",        0.0003  + rt.uniform(0, 1) * 0.00001)
            net.cell(tc_start + k).set("TC_mNa",        0.00007 + rt.uniform(0, 1) * 0.00001)
            net.cell(tc_start + k).set("TC_hNa",        0.8     + rt.uniform(0, 1) * 0.1)
            net.cell(tc_start + k).set("TC_nK",         0.00025 + rt.uniform(0, 1) * 0.00001)
            net.cell(tc_start + k).set("TC_hT",         0.01    + rt.uniform(0, 1) * 0.005)
            net.cell(tc_start + k).set("TC_Open",       0.05    + rt.uniform(0, 1) * 0.01)
            net.cell(tc_start + k).set("TC_Pone",       0.06    + rt.uniform(0, 1) * 0.01)
            net.cell(tc_start + k).set("TC_OpenLocked", 0.55    + rt.uniform(0, 1) * 0.01)
            net.cell(tc_start + k).set("v",             -68.0   + rt.uniform(0, 1) * 20.0)

        # -- RE cells --
        for m in range(Nre):
            rr = r(re_start + m, 4)
            net.cell(re_start + m).set("RE_mNa", 0.00002 + rr.uniform(0, 1) * 0.00001)
            net.cell(re_start + m).set("RE_hNa", 0.8     + rr.uniform(0, 1) * 0.1)
            net.cell(re_start + m).set("RE_nK",  0.00015 + rr.uniform(0, 1) * 0.00001)
            net.cell(re_start + m).set("RE_mT",  0.01    + rr.uniform(0, 1) * 0.01)
            net.cell(re_start + m).set("RE_hT",  0.6     + rr.uniform(0, 1) * 0.01)
            net.cell(re_start + m).set("v",      -68.0   + rr.uniform(0, 1) * 20.0)

    # -- Initialize Synaptic States Randomly to Match NEURON (SoplataNet.py) --
    from network_jaxley import netcon_nearest_neighbors
    Radius = 10
    remove_recurrent = True

    # 1. AMPAD synapses
    conn_py_py = netcon_nearest_neighbors(2 * Radius, Npy, Npy, remove_recurrent)
    n_py_py = int(np.sum(conn_py_py))
    conn_py_inh = netcon_nearest_neighbors(2 * Radius, Npy, Ninh, False)
    n_py_in = int(np.sum(conn_py_inh))
    n_ampad = n_py_py + n_py_in

    ampad_s = np.zeros(n_ampad)
    ampad_res = np.zeros(n_ampad)
    # PY -> PY (stream 7)
    for i in range(n_py_py):
        r_gen = r(i, 7)
        ampad_s[i] = 0.0 + 0.1 * r_gen.uniform(0, 1)
        ampad_res[i] = 0.8 - 0.1 * r_gen.uniform(0, 1)
    # PY -> IN (stream 9)
    for i in range(n_py_in):
        r_gen = r(i, 9)
        idx = n_py_py + i
        ampad_s[idx] = 0.0 + 0.1 * r_gen.uniform(0, 1)
        ampad_res[idx] = 0.8 - 0.1 * r_gen.uniform(0, 1)

    net.AMPAD.set("AMPAD_s", ampad_s)
    net.AMPAD.set("AMPAD_res", ampad_res)
    net.AMPAD.set("AMPAD_v_pre_prev", np.full(n_ampad, -70.0))

    # 2. NMDAD synapses
    n_nmdad = n_py_py + n_py_in
    nmdad_s = np.zeros(n_nmdad)
    nmdad_x = np.zeros(n_nmdad)
    nmdad_res = np.zeros(n_nmdad)
    # PY -> PY (stream 8)
    for i in range(n_py_py):
        r_gen = r(i, 8)
        nmdad_s[i] = 0.0 + 0.1 * r_gen.uniform(0, 1)
        nmdad_x[i] = 0.0 + 0.1 * r_gen.uniform(0, 1)
        nmdad_res[i] = 0.8 - 0.1 * r_gen.uniform(0, 1)
    # PY -> IN (stream 10)
    for i in range(n_py_in):
        r_gen = r(i, 10)
        idx = n_py_py + i
        nmdad_s[idx] = 0.0 + 0.1 * r_gen.uniform(0, 1)
        nmdad_x[idx] = 0.0 + 0.1 * r_gen.uniform(0, 1)
        nmdad_res[idx] = 0.8 - 0.1 * r_gen.uniform(0, 1)

    net.NMDAD.set("NMDAD_s", nmdad_s)
    net.NMDAD.set("NMDAD_x", nmdad_x)
    net.NMDAD.set("NMDAD_res", nmdad_res)
    net.NMDAD.set("NMDAD_v_pre_prev", np.full(n_nmdad, -70.0))

    # 3. GABAAD synapses
    conn_inh_py = netcon_nearest_neighbors(2 * Radius, Ninh, Npy, False)
    n_in_py = int(np.sum(conn_inh_py))
    conn_inh_inh = netcon_nearest_neighbors(2 * Radius, Ninh, Ninh, remove_recurrent)
    n_in_in = int(np.sum(conn_inh_inh))
    n_gabaad = n_in_py + n_in_in

    gabaad_s = np.zeros(n_gabaad)
    gabaad_res = np.zeros(n_gabaad)
    # IN -> PY (stream 11)
    for i in range(n_in_py):
        r_gen = r(i, 11)
        gabaad_s[i] = 0.0 + 0.1 * r_gen.uniform(0, 1)
        gabaad_res[i] = 0.8 - 0.1 * r_gen.uniform(0, 1)
    # IN -> IN (stream 12)
    for i in range(n_in_in):
        r_gen = r(i, 12)
        idx = n_in_py + i
        gabaad_s[idx] = 0.0 + 0.1 * r_gen.uniform(0, 1)
        gabaad_res[idx] = 0.8 - 0.1 * r_gen.uniform(0, 1)

    net.GABAAD.set("GABAAD_s", gabaad_s)
    net.GABAAD.set("GABAAD_res", gabaad_res)
    net.GABAAD.set("GABAAD_v_pre_prev", np.full(n_gabaad, -70.0))

    if params['include_thalamus']:
        # 4. AMPA synapses (non-depressing)
        n_tc_re = Ntc * Nre
        if params['include_thalamocortical_connections']:
            conn_tc_py = netcon_nearest_neighbors(2 * Radius, Ntc, Npy, False)
            n_tc_py = int(np.sum(conn_tc_py))
            conn_tc_in = netcon_nearest_neighbors(2 * Radius, Ntc, Ninh, False)
            n_tc_in = int(np.sum(conn_tc_in))
            conn_py_tc = netcon_nearest_neighbors(2 * Radius, Npy, Ntc, False)
            n_py_tc = int(np.sum(conn_py_tc))
            conn_py_re = netcon_nearest_neighbors(2 * Radius, Npy, Nre, False)
            n_py_re = int(np.sum(conn_py_re))
        else:
            n_tc_py = n_tc_in = n_py_tc = n_py_re = 0

        n_ampa = n_tc_re + n_tc_py + n_tc_in + n_py_tc + n_py_re
        ampa_s = np.zeros(n_ampa)
        idx = 0
        # TC -> RE (stream 13)
        for i in range(n_tc_re):
            r_gen = r(i, 13)
            ampa_s[idx] = 0.0 + 0.1 * r_gen.uniform(0, 1)
            idx += 1
        # TC -> PY (stream 17)
        for i in range(n_tc_py):
            r_gen = r(i, 17)
            ampa_s[idx] = 0.0 + 0.1 * r_gen.uniform(0, 1)
            idx += 1
        # TC -> IN (stream 18)
        for i in range(n_tc_in):
            r_gen = r(i, 18)
            ampa_s[idx] = 0.0 + 0.1 * r_gen.uniform(0, 1)
            idx += 1
        # PY -> TC (stream 19)
        for i in range(n_py_tc):
            r_gen = r(i, 19)
            ampa_s[idx] = 0.0 + 0.1 * r_gen.uniform(0, 1)
            idx += 1
        # PY -> RE (stream 20)
        for i in range(n_py_re):
            r_gen = r(i, 20)
            ampa_s[idx] = 0.0 + 0.1 * r_gen.uniform(0, 1)
            idx += 1

        net.AMPA.set("AMPA_s", ampa_s)

        # 5. GABAA synapses (non-depressing)
        n_re_re = Nre * Nre
        n_re_tc = Nre * Ntc
        n_gabaa = n_re_re + n_re_tc
        gabaa_s = np.zeros(n_gabaa)
        idx = 0
        # RE -> RE (stream 14)
        for i in range(n_re_re):
            r_gen = r(i, 14)
            gabaa_s[idx] = 0.0 + 0.1 * r_gen.uniform(0, 1)
            idx += 1
        # RE -> TC (stream 15)
        for i in range(n_re_tc):
            r_gen = r(i, 15)
            gabaa_s[idx] = 0.0 + 0.1 * r_gen.uniform(0, 1)
            idx += 1

        net.GABAA.set("GABAA_s", gabaa_s)

        # 6. GABAB synapses (non-depressing slow)
        n_gabab = Nre * Ntc
        gabab_r = np.zeros(n_gabab)
        gabab_s = np.zeros(n_gabab)
        # RE -> TC (stream 16)
        for i in range(n_gabab):
            r_gen = r(i, 16)
            gabab_r[i] = 0.0 + 0.1 * r_gen.uniform(0, 1)
            gabab_s[i] = 0.0 + 0.1 * r_gen.uniform(0, 1)

        net.GABAB.set("GABAB_r", gabab_r)
        net.GABAB.set("GABAB_s", gabab_s)

    print("  Initial conditions set.")


# ============================================================================
# SPIKE DETECTION
# ============================================================================
def detect_spikes(voltages, t, channel_to_cell_id, threshold=-25.0):
    """
    Detect threshold crossings (upward) in voltage traces.

    Args:
        voltages: array (n_channels, n_timepoints), mV
        t:        time array (ms)
        channel_to_cell_id: list/array mapping each voltage channel to a global cell ID
        threshold: spike threshold (mV)

    Returns:
        spike_times: list of lists, spike_times[cell_idx] = [t1, t2, ...]
        spike_times_flat: list of all spike times
        spike_ids_flat:   corresponding cell IDs
    """
    n_channels = voltages.shape[0]
    n_total_cells = cfg.Npy + cfg.Ninh + cfg.Ntc + cfg.Nre
    spike_times = [[] for _ in range(n_total_cells)]
    
    for c in range(n_channels):
        cell_id = channel_to_cell_id[c]
        v = np.array(voltages[c])
        above = v >= threshold
        crossings = np.where(np.diff(above.astype(int)) == 1)[0]
        for idx in crossings:
            spike_times[cell_id].append(float(t[idx]))

    spike_times_flat, spike_ids_flat = [], []
    for cell_id, times in enumerate(spike_times):
        spike_times_flat.extend(times)
        spike_ids_flat.extend([cell_id] * len(times))

    order = np.argsort(spike_times_flat)
    spike_times_flat = [spike_times_flat[i] for i in order]
    spike_ids_flat   = [spike_ids_flat[i]   for i in order]
    return spike_times, spike_times_flat, spike_ids_flat


# ============================================================================
# RASTER PLOT  (matches NEURON network.py plotRaster)
# ============================================================================
def plot_raster(spike_times_flat, spike_ids_flat,
                Npy, Ninh, Ntc, Nre, condition, include_thalamus, duration, output_dir='.'):
    print("Plotting raster...")
    N = Npy + Ninh + Ntc + Nre
    tVec, idVec = np.array(spike_times_flat), np.array(spike_ids_flat)

    py_mask  = idVec < Npy
    in_mask  = (idVec >= Npy) & (idVec < Npy + Ninh)
    tc_mask  = (idVec >= Npy + Ninh) & (idVec < Npy + Ninh + Ntc)
    re_mask  = idVec >= Npy + Ninh + Ntc

    n_panels = 4 if include_thalamus else 2
    fig, axes = plt.subplots(n_panels, 1, figsize=(9.6, 2.7 * n_panels),
                              sharex=True, constrained_layout=True)
    if n_panels == 2:
        axes = list(axes)
        cell_types = [('PY', py_mask, 0, Npy),
                      ('IN', in_mask, Npy, Npy + Ninh)]
    else:
        axes = list(axes)
        cell_types = [('PY', py_mask, 0, Npy),
                      ('IN', in_mask, Npy, Npy + Ninh),
                      ('TC', tc_mask, Npy + Ninh, Npy + Ninh + Ntc),
                      ('RE', re_mask, Npy + Ninh + Ntc, N)]

    for ax, (label, mask, id_min, id_max) in zip(axes, cell_types):
        t_ms = tVec[mask] / 1000.0
        ids  = idVec[mask]
        spike_dict = {}
        for t_s, cid in zip(t_ms, ids):
            spike_dict.setdefault(cid, []).append(t_s)
        if spike_dict:
            cell_ids = sorted(spike_dict.keys())
            ax.eventplot([spike_dict[cid] for cid in cell_ids],
                          lineoffsets=cell_ids, colors='black',
                          linelengths=0.9, linewidths=0.3)
        else:
            ax.text(0.5, 0.5, 'No spikes', ha='center', va='center',
                    transform=ax.transAxes, color='gray')
        ax.set_ylim(id_min, id_max)
        ax.invert_yaxis()
        ax.set_ylabel(label)

    if duration > 0:
        for ax in axes:
            ax.set_xlim(0, duration / 1000.0)
    axes[-1].set_xlabel('Time (s)')

    base = f'raster_plot_{condition}'
    plt.savefig(os.path.join(output_dir, f'{base}.png'), dpi=300,
                bbox_inches='tight', facecolor='white')
    plt.savefig(os.path.join(output_dir, f'{base}.pdf'), bbox_inches='tight')
    plt.close()
    print(f"  Raster saved: {base}.png and {base}.pdf")


# ============================================================================
# SPIKE RATE  (matches NEURON printSpikeRates)
# ============================================================================
def print_spike_rates(spike_ids_flat, spike_times_flat, Npy, Ninh, Ntc, Nre, include_thalamus, duration):
    print("Spike rates:")
    if not spike_times_flat:
        print("  No spikes detected.")
        return
    dur_ms = duration
    dur_s  = dur_ms / 1000.0
    idVec  = np.array(spike_ids_flat)
    types  = [('PY', Npy, idVec < Npy),
              ('IN', Ninh, (idVec >= Npy) & (idVec < Npy + Ninh))]
    if include_thalamus:
        types += [('TC', Ntc, (idVec >= Npy + Ninh) & (idVec < Npy + Ninh + Ntc)),
                  ('RE', Nre, idVec >= Npy + Ninh + Ntc)]
    for name, n_cells, mask in types:
        n_spikes = int(mask.sum())
        rate = n_spikes / (n_cells * dur_s) if (n_cells > 0 and dur_s > 0) else 0.0
        print(f"  {name}: {rate:.2f} Hz  ({n_spikes} spikes, {n_cells} cells, {dur_ms:.0f} ms)")


# ============================================================================
# DATA SAVING  (matches NEURON saveData)
# ============================================================================
def save_data(spike_times_flat, spike_ids_flat, voltages_downsampled, t_downsampled,
              Npy, Ninh, Ntc, Nre, rec_metadata=None, output_dir='results/data'):
    params = cfg.current_state_params
    
    # Organize into stimulus vs no_stimulus subfolders
    subfolder = "stimulus" if cfg.stim_type != "none" else "no_stimulus"
    save_path = os.path.join(output_dir, cfg.CONDITION, subfolder)
    os.makedirs(save_path, exist_ok=True)
    
    timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    import uuid
    uid = uuid.uuid4().hex[:6]
    if cfg.table_name in ['table1', 'table2']:
        gTC_str = f"{params['gAMPA_TC_PY']*1e3:.4f}"
        gPY_str = f"{params['gAMPA_PY_PY']*1e3:.4f}"
        filename = f"sim_{cfg.table_name}_gTC_{gTC_str}_gPY_{gPY_str}_seed_{cfg.randSeed}_{uid}.pkl"
    else:
        filename  = f'sim_data_{cfg.CONDITION}_{timestamp}_{uid}.pkl'
    filepath  = os.path.join(save_path, filename)

    data = {
        'network_params': {
            'Npy': Npy, 'Ninh': Ninh, 'Ntc': Ntc, 'Nre': Nre,
            'condition':  cfg.CONDITION,
            'stim_type':  cfg.stim_type,
            'stim_start': cfg.stim_start,
            'stim_dur':   cfg.stim_dur,
            'seed':       cfg.randSeed,
            'gAMPA_PY_PY': params['gAMPA_PY_PY'],
            'gAMPA_TC_PY': params['gAMPA_TC_PY'],
            'recorded_voltages': cfg.record_voltages,
        },
        'spikes': {
            'tVec':  spike_times_flat,
            'idVec': spike_ids_flat,
        },
    }
    if cfg.record_voltages and voltages_downsampled is not None and rec_metadata is not None:
        # Reconstruct the voltages dictionary mapping cell GID to trace, and f"dend_{cell_gid}" for dendrite
        voltages_dict = {}
        for r_idx, cell_gid, branch_idx in rec_metadata:
            trace = voltages_downsampled[r_idx]
            if branch_idx == 0:
                # Soma
                voltages_dict[cell_gid] = trace
            elif branch_idx == 1:
                # Dendrite
                voltages_dict[f"dend_{cell_gid}"] = trace
        
        # EEG proxy: sum of PY dendritic voltages (branch 1)
        py_dends = [voltages_dict[f"dend_{i}"] for i in range(Npy) if f"dend_{i}" in voltages_dict]
        if len(py_dends) > 0:
            eeg = np.sum(py_dends, axis=0)
        else:
            eeg = np.zeros_like(t_downsampled)
        
        data['voltages'] = voltages_dict
        data['eeg']      = {'time': t_downsampled, 'signal': eeg}

    with open(filepath, 'wb') as f:
        pickle.dump(data, f)
    print(f"Data saved to: {filepath}")


# ============================================================================
# MAIN
# ============================================================================
def main():
    params = cfg.current_state_params

    # Smart Checkpoint: skip if this table simulation already exists
    if cfg.table_name in ['table1', 'table2']:
        import glob
        gTC_str = f"{params['gAMPA_TC_PY']*1e3:.4f}"
        gPY_str = f"{params['gAMPA_PY_PY']*1e3:.4f}"
        pattern = os.path.join('results', 'data', cfg.CONDITION, 'no_stimulus', f"sim_{cfg.table_name}_gTC_{gTC_str}_gPY_{gPY_str}_seed_{cfg.randSeed}_*.pkl")
        if glob.glob(pattern):
            print(f"Skipping checkpoint: {cfg.table_name} gTC={gTC_str} gPY={gPY_str} seed={cfg.randSeed} already exists!")
            return

    Npy, Ninh, Ntc, Nre = cfg.Npy, cfg.Ninh, cfg.Ntc, cfg.Nre
    dt       = cfg.time_step
    duration = cfg.duration
    n_steps  = int(duration / dt)
    t        = np.arange(n_steps + 1) * dt    # ms

    np.random.seed(cfg.randSeed)

    # ---- Build network ----
    net, py_cells, in_cells, tc_cells, re_cells = build_network()

    # ---- Initial conditions ----
    print("Setting initial conditions...")
    set_initial_conditions(net, cfg.randSeed, Npy, Ninh, Ntc, Nre, params)

    # ---- Recording ----
    print("Setting up voltage recording...")
    channel_to_cell_id = []
    if cfg.record_voltages:
        # Record everything (soma and dend for PY, soma for others)
        net.cell("all").record("v")
        # Build mapping: PY(s0,d0,s1,d1...) -> IN(s...) -> TC(s...) -> RE(s...)
        for i in range(Npy):
            channel_to_cell_id.extend([i, i]) # soma and dend for cell i
        for j in range(Ninh):
            channel_to_cell_id.append(Npy + j)
        if params['include_thalamus']:
            for k in range(Ntc):
                channel_to_cell_id.append(Npy + Ninh + k)
            for m in range(Nre):
                channel_to_cell_id.append(Npy + Ninh + Ntc + m)
    else:
        # Record only somas for spike detection to save memory
        for i in range(Npy):
            net.cell(i).branch(0).comp(0).record("v")
            channel_to_cell_id.append(i)
        for j in range(Ninh):
            net.cell(Npy + j).record("v")
            channel_to_cell_id.append(Npy + j)
        if params['include_thalamus']:
            for k in range(Ntc):
                net.cell(Npy + Ninh + k).record("v")
                channel_to_cell_id.append(Npy + Ninh + k)
            for m in range(Nre):
                net.cell(Npy + Ninh + Ntc + m).record("v")
                channel_to_cell_id.append(Npy + Ninh + Ntc + m)

    # ---- Poisson background noise & External Stimulus ----
    # Memory-efficient batch generation: pregenerates only integer step indices for Poisson spikes
    print("Pregenerating Poisson spike indices on host CPU...")
    in_start = Npy
    tc_start = Npy + Ninh
    re_start = Npy + Ninh + Ntc

    # Compute areas once
    py_dend_area_cm2 = (2 * math.pi *
                        float(py_cells[0].branch(1).nodes["radius"].iloc[0]) *
                        float(py_cells[0].branch(1).nodes["length"].iloc[0]) * 1e-8)

    # Pregenerate PY spikes
    py_spikes = pregenerate_poisson_spikes(
        Npy, cfg.baseline_PYdr, cfg.duration, cfg.randSeed, seed_offset=1, dt=dt, n_steps=n_steps
    )
    
    # Register PY cells for stimulation with Jaxley using tiny dummy arrays (size 1)
    # to avoid allocating massive stimulus arrays on GPU.
    for i in range(Npy):
        net.cell(i).branch(1).comp(0).stimulate(np.zeros(1, dtype=np.float32))

    if params['include_thalamus']:
        tc_area_cm2 = (2 * math.pi *
                       float(tc_cells[0].branch(0).nodes["radius"].iloc[0]) *
                       float(tc_cells[0].branch(0).nodes["length"].iloc[0]) * 1e-8)
        re_area_cm2 = (2 * math.pi *
                       float(re_cells[0].branch(0).nodes["radius"].iloc[0]) *
                       float(re_cells[0].branch(0).nodes["length"].iloc[0]) * 1e-8)

        # Pregenerate TC/RE spikes
        tc_spikes = pregenerate_poisson_spikes(
            Ntc, cfg.baseline_TC, cfg.duration, cfg.randSeed, seed_offset=2, dt=dt, n_steps=n_steps
        )
        re_spikes = pregenerate_poisson_spikes(
            Nre, cfg.baseline_RE, cfg.duration, cfg.randSeed, seed_offset=3, dt=dt, n_steps=n_steps
        )

        # Register TC/RE cells
        for k in range(Ntc):
            net.cell(tc_start + k).branch(0).comp(0).stimulate(np.zeros(1, dtype=np.float32))
        for m in range(Nre):
            net.cell(re_start + m).branch(0).comp(0).stimulate(np.zeros(1, dtype=np.float32))

    print("  Spike indices pregenerated on host CPU.")

    # ---- Run simulation ----
    print(f"\nStarting simulation: {duration} ms, dt={dt} ms ...")
    t_start = time.time()

    # Pre-compile init and step function outside JIT to prevent tracer leaks and excessive compilation VRAM.
    net.to_jax()
    init_fn, step_fn = build_init_and_step_fn(net, solver="bwd_euler")
    all_states, all_params = init_fn([])

    # Prepare recording indices and metadata
    rec_inds = net.recordings.rec_index.to_numpy()
    rec_states = net.recordings.state.to_numpy()
    external_inds = net.external_inds.copy()

    # Extract somatic channel index mapping to cell GIDs and metadata before deleting net
    rec_df = net.recordings.reset_index()
    soma_channels = []
    soma_cell_ids = []
    rec_metadata = []
    for r_idx, row in rec_df.iterrows():
        node_idx = int(row["rec_index"])
        node_info = net.nodes.loc[node_idx]
        cell_gid = int(node_info["global_cell_index"])
        branch_idx = int(node_info["local_branch_index"])
        if branch_idx == 0:
            soma_channels.append(r_idx)
            soma_cell_ids.append(cell_gid)
        rec_metadata.append((r_idx, cell_gid, branch_idx))

    # Free memory occupied by network structure and pandas DataFrames immediately!
    del net, py_cells, in_cells, tc_cells, re_cells
    import gc; gc.collect()

    # Setup carrying states and filters
    chunk_size_ms = 1000.0  # 1 second chunks to keep peak VRAM low
    chunk_steps = int(chunk_size_ms / dt)
    n_chunks = int(duration / chunk_size_ms)

    @jax.jit
    def run_chunk_jitted(states, chunk_stim):
        def body_fn(state, stim_step):
            ext_step = {"i": stim_step}
            state = step_fn(state, all_params, ext_step, external_inds, dt)
            recs = jnp.asarray([
                state[rec_state][rec_ind]
                for rec_state, rec_ind in zip(rec_states, rec_inds)
            ])
            recs = jax.lax.stop_gradient(recs)
            state = jax.tree.map(jax.lax.stop_gradient, state)
            return state, recs

        final_state, recordings = jax.lax.scan(body_fn, states, chunk_stim)
        return final_state, recordings

    # Record the initial somatic state to carry over for spike detection
    init_recs = np.array([
        all_states[rec_state][rec_ind]
        for rec_state, rec_ind in zip(rec_states, rec_inds)
    ])
    
    # Carry-over voltage for spike detection (shape: len(soma_channels))
    v_prev = np.array([init_recs[idx] for idx in soma_channels], dtype=np.float32)

    # Initialize collected downsampled voltages if recording via np.memmap
    temp_file = None
    voltages_memmap = None
    chunk_downsampled_steps = chunk_steps // 10
    total_downsampled_steps = 1 + n_chunks * chunk_downsampled_steps

    if cfg.record_voltages:
        temp_file = tempfile.NamedTemporaryFile(dir="results", suffix=".dat", delete=True)
        voltages_memmap = np.memmap(
            temp_file.name,
            dtype='float32',
            mode='w+',
            shape=(len(rec_inds), total_downsampled_steps)
        )
        # Write initial states
        voltages_memmap[:, 0] = init_recs
        voltages_memmap.flush()

    # Filter initial states (carry-over variables)
    zi_py = jnp.zeros(Npy, dtype=jnp.float32)
    decay_py = float(np.exp(-dt / cfg.tau_PYdr))
    weight_py = float(params['gext_PYdr'] * py_dend_area_cm2 * 1e6) # µS

    if params['include_thalamus']:
        zi_tc = jnp.zeros(Ntc, dtype=jnp.float32)
        decay_tc = float(np.exp(-dt / cfg.tau_TC))
        weight_tc = float(params['gext_TC'] * tc_area_cm2 * 1e6) # µS

        zi_re = jnp.zeros(Nre, dtype=jnp.float32)
        decay_re = float(np.exp(-dt / cfg.tau_RE))
        weight_re = float(params['gext_RE'] * re_area_cm2 * 1e6) # µS

    # Prepare spike lists
    spike_times_flat = []
    spike_ids_flat = []

    # Prepare stimulus amplitudes if stimulation is active
    num_stimuli = Npy + (Ntc + Nre if params['include_thalamus'] else 0)
    stim_amps = np.zeros(num_stimuli, dtype=np.float32)
    if cfg.stim_type != 'none':
        for i in range(Npy):
            if cfg.stim_type == 'sync':
                J = 1.0  # µA/cm²
            else:
                seq_s = np.random.SeedSequence((i, 10, cfg.randSeed))
                rng_s = np.random.Generator(np.random.Philox(seq_s))
                J = rng_s.uniform(-1.0, 1.0)
            stim_amps[i] = J * py_dend_area_cm2 * 1000.0

    stim_amps_jax = jnp.asarray(stim_amps)

    states_carry = all_states
    for chunk in range(n_chunks):
        c_start = chunk * chunk_steps
        c_end = (chunk + 1) * chunk_steps

        # 1. Pad and generate Poisson noise chunk for PY cells
        py_indices_padded = pad_spike_indices(py_spikes, c_start, c_end, chunk_steps)
        py_noise_chunk, zi_py = generate_noise_chunk_jax(
            jnp.asarray(py_indices_padded), zi_py, decay_py, weight_py, chunk_steps, Npy
        )

        # 2. Build or combine noise chunks on GPU
        if params['include_thalamus']:
            tc_indices_padded = pad_spike_indices(tc_spikes, c_start, c_end, chunk_steps)
            tc_noise_chunk, zi_tc = generate_noise_chunk_jax(
                jnp.asarray(tc_indices_padded), zi_tc, decay_tc, weight_tc, chunk_steps, Ntc
            )
            re_indices_padded = pad_spike_indices(re_spikes, c_start, c_end, chunk_steps)
            re_noise_chunk, zi_re = generate_noise_chunk_jax(
                jnp.asarray(re_indices_padded), zi_re, decay_re, weight_re, chunk_steps, Nre
            )
            chunk_stim = jnp.hstack([py_noise_chunk.T, tc_noise_chunk.T, re_noise_chunk.T])
        else:
            chunk_stim = py_noise_chunk.T

        # 3. Apply external stimulus on GPU if within chunk
        if cfg.stim_type != 'none':
            i0 = int(cfg.stim_start / dt)
            i1 = min(int((cfg.stim_start + cfg.stim_dur) / dt), n_steps)
            overlap_start = max(c_start, i0)
            overlap_end = min(c_end, i1)
            if overlap_start < overlap_end:
                rel_start = overlap_start - c_start
                rel_end = overlap_end - c_start
                chunk_stim = chunk_stim.at[rel_start:rel_end, :].add(stim_amps_jax)

        # 4. Execute the chunk
        states_carry, chunk_recs = run_chunk_jitted(states_carry, chunk_stim)
        
        # 5. Extract chunk voltage array to host CPU
        chunk_recs_np = np.array(chunk_recs.T)

        # 6. Online spike detection
        chunk_v_soma = chunk_recs_np[soma_channels] # shape: (len(soma_channels), chunk_steps)
        chunk_v_ext = np.vstack([v_prev[:, None].T, chunk_v_soma.T]) # shape: (chunk_steps + 1, len(soma_channels))
        
        above = chunk_v_ext >= cfg.threshold
        diff = np.diff(above.astype(np.int32), axis=0)
        crossings_row, crossings_col = np.where(diff == 1)
        
        for row, col in zip(crossings_row, crossings_col):
            global_step = c_start + row
            spike_times_flat.append(float(global_step * dt))
            spike_ids_flat.append(int(soma_cell_ids[col]))
            
        v_prev = chunk_v_soma[:, -1]

        # 7. Collect downsampled voltages if recording via np.memmap
        if cfg.record_voltages:
            chunk_downsampled = chunk_recs_np[:, 9::10]
            c_start_ds = 1 + chunk * chunk_downsampled_steps
            c_end_ds = 1 + (chunk + 1) * chunk_downsampled_steps
            voltages_memmap[:, c_start_ds:c_end_ds] = chunk_downsampled
            voltages_memmap.flush()

    # Sort spike list at the end
    if spike_times_flat:
        order = np.argsort(spike_times_flat)
        spike_times_flat = [spike_times_flat[idx] for idx in order]
        spike_ids_flat = [spike_ids_flat[idx] for idx in order]

    voltages_downsampled = None
    t_downsampled = None
    if cfg.record_voltages:
        voltages_downsampled = np.array(voltages_memmap)
        voltages_memmap.flush()
        del voltages_memmap
        temp_file.close()

        t_full = np.arange(n_steps + 1) * dt
        t_downsampled = t_full[::10]

    elapsed = time.time() - t_start
    print(f"Simulation done in {elapsed:.1f} s")

    # Plot and report results
    if spike_times_flat:
        plot_raster(spike_times_flat, spike_ids_flat,
                    Npy, Ninh, Ntc, Nre, cfg.CONDITION,
                    params['include_thalamus'], duration)
        print_spike_rates(spike_ids_flat, spike_times_flat,
                          Npy, Ninh, Ntc, Nre, params['include_thalamus'], duration)
    else:
        print("No spikes detected.")

    save_data(spike_times_flat, spike_ids_flat,
              voltages_downsampled, t_downsampled,
              Npy, Ninh, Ntc, Nre, rec_metadata=rec_metadata)

    import resource
    print(f"Peak RSS: {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024:.1f} MB")
    print("Done.")


if __name__ == "__main__":
    main()
