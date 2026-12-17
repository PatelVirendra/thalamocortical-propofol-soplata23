"""
Script to simulate the thalamocortical network and plot the 'res_AMPA' variable
of one AMPA synapse from PY to IN, along with pre/postsynaptic voltages.
"""
import sys
import os
import numpy as np
import matplotlib.pyplot as plt

# 1. Setup arguments for config.py before importing
sys.argv = [sys.argv[0], '--duration', '2000', '--condition', 'propofol']

from neuron import h
import config
from network import Net
from netcon import netcon_nearest_neighbors

def get_randomizer(id1, id2, seed):
    r = h.Random()
    r.Random123(id1, id2, seed)
    return r

def set_initial_conditions(net, randSeed):
    print(f"Initializing network with Global Seed: {randSeed}")

    # loop through all PY cells and set their initial conditions uniquely
    for py_gid in net.py_gidList:
        if config.pc.gid_exists(py_gid):
            cell = config.pc.gid2cell(py_gid)
            r = get_randomizer(py_gid, 0, randSeed)
            cell.soma(0.5).hNa_PYso = 0.7 + (r.uniform(0,1)) * 0.1
            cell.soma(0.5).nK_PYso = 0.05 + (r.uniform(0,1)) * 0.05
            cell.soma(0.5).hA_PYso = 0.1 + (r.uniform(0,1)) * 0.1
            cell.soma(0.5).mKS_PYso = 0.005 + (r.uniform(0,1)) * 0.001
            cell.soma.v = -68 + (r.uniform(0,1)) * 20

            # Dendrite initialization (id2=1)
            r = get_randomizer(py_gid, 1, randSeed)
            cell.dend(0.5).CaBuffer_PYdr = 0.001 + (r.uniform(0,1)) * 0.01
            cell.dend.v = -68 + (r.uniform(0,1)) * 20

            # IKNa initialization (id2=6)
            r = get_randomizer(py_gid, 6, randSeed)
            cell.ikna.concNa = 12 + (r.uniform(0,1)) * 3

    # loop through all INH cells and set their initial conditions uniquely
    for inh_gid in net.inh_gidList:
        if config.pc.gid_exists(inh_gid):
            r = get_randomizer(inh_gid, 2, randSeed)
            config.pc.gid2cell(inh_gid).soma(0.5).hNa_IN = 0.7 + (r.uniform(0,1)) * 0.1
            config.pc.gid2cell(inh_gid).soma(0.5).nK_IN = 0.13 + (r.uniform(0,1)) * 0.01
            config.pc.gid2cell(inh_gid).soma.v = -68 + (r.uniform(0,1)) * 20

    if config.current_state_params['include_thalamus']:
        # loop through all TC cells and set their initial conditions uniquely
        for tc_gid in net.tc_gidList:
            if config.pc.gid_exists(tc_gid):
                r = get_randomizer(tc_gid, 3, randSeed)
                config.pc.gid2cell(tc_gid).soma(0.5).cai_TC = 0.0003 + (r.uniform(0,1)) * 0.00001
                config.pc.gid2cell(tc_gid).soma(0.5).mNa_TC = 0.00007 + (r.uniform(0,1)) * 0.00001
                config.pc.gid2cell(tc_gid).soma(0.5).hNa_TC = 0.8 + (r.uniform(0,1)) * 0.1
                config.pc.gid2cell(tc_gid).soma(0.5).nK_TC = 0.000250 + (r.uniform(0,1)) * 0.00001
                config.pc.gid2cell(tc_gid).soma(0.5).hT_TC = 0.01 + (r.uniform(0,1)) * 0.005
                config.pc.gid2cell(tc_gid).soma(0.5).Open_TC = 0.05 + (r.uniform(0,1)) * 0.01
                config.pc.gid2cell(tc_gid).soma(0.5).Pone_TC = 0.06 + (r.uniform(0,1)) * 0.01
                config.pc.gid2cell(tc_gid).soma(0.5).OpenLocked_TC = 0.55 + (r.uniform(0,1)) * 0.01
                config.pc.gid2cell(tc_gid).soma.v = -68 + (r.uniform(0,1)) * 20           

        # loop through all RE cells and set their initial conditions uniquely
        for re_gid in net.re_gidList:
            if config.pc.gid_exists(re_gid):
                r = get_randomizer(re_gid, 4, randSeed)
                config.pc.gid2cell(re_gid).soma(0.5).mNa_RE = 0.00002 + (r.uniform(0,1)) * 0.00001
                config.pc.gid2cell(re_gid).soma(0.5).hNa_RE = 0.8 + (r.uniform(0,1)) * 0.1
                config.pc.gid2cell(re_gid).soma(0.5).nK_RE = 0.00015 + (r.uniform(0,1)) * 0.00001
                config.pc.gid2cell(re_gid).soma(0.5).mT_RE = 0.01 + (r.uniform(0,1)) * 0.01
                config.pc.gid2cell(re_gid).soma(0.5).hT_RE = 0.6 + (r.uniform(0,1)) * 0.01
                config.pc.gid2cell(re_gid).soma.v = -68 + (r.uniform(0,1)) * 20

    # --- Intracortical synapses ---
    for i, syn in enumerate(net.AMPA_PY_PY_synapses):
        r = get_randomizer(i, 7, randSeed)
        syn.sAMPA = 0.0 + 0.1 * r.uniform(0, 1)
        syn.res_AMPA = 0.8 - 0.1 * r.uniform(0, 1)

    for i, syn in enumerate(net.NMDA_PY_PY_synapses):
        r = get_randomizer(i, 8, randSeed)
        syn.sNMDA = 0.0 + 0.1 * r.uniform(0, 1)
        syn.xNMDA = 0.0 + 0.1 * r.uniform(0, 1)
        syn.res_NMDA = 0.8 - 0.1 * r.uniform(0, 1)

    for i, syn in enumerate(net.AMPA_PY_IN_synapses):
        r = get_randomizer(i, 9, randSeed)
        syn.sAMPA = 0.0 + 0.1 * r.uniform(0, 1)
        syn.res_AMPA = 0.8 - 0.1 * r.uniform(0, 1)

    for i, syn in enumerate(net.NMDA_PY_IN_synapses):
        r = get_randomizer(i, 10, randSeed)
        syn.sNMDA = 0.0 + 0.1 * r.uniform(0, 1)
        syn.xNMDA = 0.0 + 0.1 * r.uniform(0, 1)
        syn.res_NMDA = 0.8 - 0.1 * r.uniform(0, 1)

    for i, syn in enumerate(net.GABAA_IN_PY_synapses):
        r = get_randomizer(i, 11, randSeed)
        syn.sGABAA = 0.0 + 0.1 * r.uniform(0, 1)
        syn.res_GABAA = 0.8 - 0.1 * r.uniform(0, 1)

    for i, syn in enumerate(net.GABAA_IN_IN_synapses):
        r = get_randomizer(i, 12, randSeed)
        syn.sGABAA = 0.0 + 0.1 * r.uniform(0, 1)
        syn.res_GABAA = 0.8 - 0.1 * r.uniform(0, 1)

    # --- Thalamic synapses ---
    if config.current_state_params['include_thalamus']:
        for i, syn in enumerate(net.AMPA_TC_RE_synapses):
            r = get_randomizer(i, 13, randSeed)
            syn.sAMPA = 0.0 + 0.1 * r.uniform(0, 1)

        for i, syn in enumerate(net.GABAA_RE_RE_synapses):
            r = get_randomizer(i, 14, randSeed)
            syn.sGABAA = 0.0 + 0.1 * r.uniform(0, 1)

        for i, syn in enumerate(net.GABAA_RE_TC_synapses):
            r = get_randomizer(i, 15, randSeed)
            syn.sGABAA = 0.0 + 0.1 * r.uniform(0, 1)

        for i, syn in enumerate(net.GABAB_RE_TC_synapses):
            r = get_randomizer(i, 16, randSeed)
            syn.rGABAB = 0.0 + 0.1 * r.uniform(0, 1)
            syn.sGABAB = 0.0 + 0.1 * r.uniform(0, 1)
    
    # --- Thalamocortical synapses ---
    if config.current_state_params['include_thalamocortical_connections']:
        for i, syn in enumerate(net.AMPA_TC_PY_synapses):
            r = get_randomizer(i, 17, randSeed)
            syn.sAMPA = 0.0 + 0.1 * r.uniform(0, 1)

        for i, syn in enumerate(net.AMPA_TC_IN_synapses):
            r = get_randomizer(i, 18, randSeed)
            syn.sAMPA = 0.0 + 0.1 * r.uniform(0, 1)

        for i, syn in enumerate(net.AMPA_PY_TC_synapses):
            r = get_randomizer(i, 19, randSeed)
            syn.sAMPA = 0.0 + 0.1 * r.uniform(0, 1)

        for i, syn in enumerate(net.AMPA_PY_RE_synapses):
            r = get_randomizer(i, 20, randSeed)
            syn.sAMPA = 0.0 + 0.1 * r.uniform(0, 1)
    
    print("Custom initialization complete.")

def main():
    # 1. Create the network
    net = Net(config.Npy, config.Ninh, config.Ntc, config.Nre)

    # 2. Select the first AMPA synapse from PY to IN
    # Find the presynaptic and postsynaptic indices using the same connectivity mapping
    Radius = 10
    Remove_Recurrent_Bool = False
    conn3 = netcon_nearest_neighbors(2 * Radius, config.Npy, config.Ninh, Remove_Recurrent_Bool)
    sources3, targets3 = np.where(conn3 == 1)

    if len(net.AMPA_PY_IN_synapses) == 0:
        raise ValueError("No AMPA PY->IN synapses found in the network!")

    # Let's pick index 0
    syn_index = 0
    syn = net.AMPA_PY_IN_synapses[syn_index]
    presynaptic_gid = int(sources3[syn_index])
    postsynaptic_gid = int(targets3[syn_index] + config.Npy)

    print(f"Selected AMPA PY->IN synapse at index {syn_index}:")
    print(f"  - Presynaptic PY GID: {presynaptic_gid}")
    print(f"  - Postsynaptic IN GID: {postsynaptic_gid}")

    # Get cell references
    pre_cell = config.pc.gid2cell(presynaptic_gid)
    post_cell = config.pc.gid2cell(postsynaptic_gid)

    # 3. Setup vector recording
    t_vec = h.Vector()
    t_vec.record(h._ref_t)

    res_vec = h.Vector()
    res_vec.record(syn._ref_res_AMPA)

    s_vec = h.Vector()
    s_vec.record(syn._ref_sAMPA)

    v_pre_vec = h.Vector()
    v_pre_vec.record(pre_cell.soma(0.5)._ref_v)

    v_post_vec = h.Vector()
    v_post_vec.record(post_cell.soma(0.5)._ref_v)

    # 4. Simulation configuration
    h.dt = config.time_step
    h.steps_per_ms = 1 / h.dt
    config.pc.set_maxstep(10)

    # Register initial conditions handler
    def init_wrapper():
        set_initial_conditions(net, config.randSeed)

    fih = h.FInitializeHandler(init_wrapper)

    # Initialize and run
    h.finitialize(-68)
    duration = config.duration
    print(f"Running simulation for {duration} ms...")
    h.continuerun(duration)
    print("Simulation complete.")

    # Convert recorded vectors to numpy arrays
    t_arr = np.array(t_vec)
    res_arr = np.array(res_vec)
    s_arr = np.array(s_vec)
    v_pre_arr = np.array(v_pre_vec)
    v_post_arr = np.array(v_post_vec)

    # 5. Plot results
    fig, axs = plt.subplots(3, 1, figsize=(10, 8), sharex=True)

    # Subplot 1: Presynaptic PY and Postsynaptic IN somatic voltages
    axs[0].plot(t_arr, v_pre_arr, label=f"Presynaptic PY {presynaptic_gid} Soma V", color="blue", alpha=0.8)
    axs[0].plot(t_arr, v_post_arr, label=f"Postsynaptic IN {postsynaptic_gid} Soma V", color="red", alpha=0.7)
    axs[0].set_ylabel("Voltage (mV)")
    axs[0].set_title("AMPA PY-IN Synaptic Transmission Dynamics")
    axs[0].legend(loc="upper right")
    axs[0].grid(True, linestyle="--", alpha=0.5)

    # Subplot 2: Synaptic Activation variable sAMPA
    axs[1].plot(t_arr, s_arr, label="sAMPA (Activation)", color="green")
    axs[1].set_ylabel("sAMPA")
    axs[1].legend(loc="upper right")
    axs[1].grid(True, linestyle="--", alpha=0.5)

    # Subplot 3: Synaptic depression resource variable res_AMPA
    axs[2].plot(t_arr, res_arr, label="res_AMPA (Resource / Recovery)", color="purple")
    axs[2].set_ylabel("res_AMPA")
    axs[2].set_xlabel("Time (ms)")
    axs[2].legend(loc="upper right")
    axs[2].grid(True, linestyle="--", alpha=0.5)

    plt.tight_layout()
    plot_path = "ampa_res_plot.png"
    plt.savefig(plot_path, dpi=150)
    print(f"Saved plot to {plot_path}")

    # Let's print some stats to verify it worked
    print(f"Recorded {len(t_arr)} steps.")
    print(f"res_AMPA range: [{np.min(res_arr):.4f}, {np.max(res_arr):.4f}]")
    print(f"sAMPA range: [{np.min(s_arr):.4f}, {np.max(s_arr):.4f}]")

if __name__ == "__main__":
    main()
