"""
Network connectivity for the Jaxley thalamocortical model.

Implements all 14 connection types from NEURON network.py using
vectorized/batch connections for maximum performance.

Synapse gS (µS) = g[S/cm²] * area_post[cm²] * 1e6 / normFactor
because Jaxley expects compute_current to return nA:
    nA = gS[µS] * s * (v_post - E)[mV]
"""

import math
import numpy as np
import jaxley as jx
from jaxley import Network
from cells_jaxley import PYCell, INCell, TCCell, RECell
from synapses_jaxley import (AMPASynapse, AMPADSynapse, NMDADSynapse,
                              GAABADSynapse, GABAASynapse, GABABSynapse, IKNaSynapse)
import config_jaxley as cfg


# ---------------------------------------------------------------------------
# Ported from NEURON netcon.py
# ---------------------------------------------------------------------------
def netcon_nearest_neighbors(n_neighbors, n_pre, n_post, remove_recurrent):
    conn = np.zeros((n_pre, n_post))
    n_neighbors = round(n_neighbors - (n_neighbors % 2))
    n_half = n_neighbors // 2
    if n_pre > n_neighbors or n_post > n_neighbors:
        if n_pre == n_post:
            for i in range(n_pre):
                j = [x + n_post if x < 0 else (x - n_post if x >= n_post else x)
                     for x in range(i - n_half, i + n_half + 1)]
                conn[i, j] = 1
        elif n_pre > n_post:
            spacing = round(n_pre / n_post)
            for i in range(n_pre):
                j = [x + n_post if x < 0 else (x - n_post if x >= n_post else x)
                     for x in range(round(i / spacing) - n_half, round(i / spacing) + n_half + 1)]
                conn[i, j] = 1
        else:
            spacing = round(n_post / n_pre)
            for i in range(n_pre):
                j = [x + n_post if x < 0 else (x - n_post if x >= n_post else x)
                     for x in range(i * spacing - n_half, i * spacing + n_half + 1)]
                conn[i, j] = 1
    else:
        conn = np.ones((n_pre, n_post))
    if remove_recurrent:
        conn -= np.eye(n_pre, n_post)
    return conn


def _normalizing_factor(radius, n_pre, n_post, remove_recurrent):
    """Matches NEURON AMPAD.mod INITIAL block:
    normFactor = clip((2*radius + (1 - remove_recurrent)) / (Npost/Npre), 0, Npre)
    """
    val = (2 * radius + (1 - int(remove_recurrent))) / (n_post / n_pre)
    return float(np.clip(val, 0, n_pre))


def _cell_area_cm2(cell_obj):
    """Return somatic area in cm² from a Jaxley cell (branch 0)."""
    r_um = float(cell_obj.branch(0).nodes["radius"].iloc[0])
    L_um = float(cell_obj.branch(0).nodes["length"].iloc[0])
    area_um2 = 2 * math.pi * r_um * L_um
    return area_um2 * 1e-8


def _dend_area_cm2(py_cell):
    """Return dendritic area in cm² from a PYCell (branch 1)."""
    r_um = float(py_cell.branch(1).nodes["radius"].iloc[0])
    L_um = float(py_cell.branch(1).nodes["length"].iloc[0])
    return 2 * math.pi * r_um * L_um * 1e-8


def _gS(g_Scm2, area_cm2, norm_factor=1.0):
    """Convert S/cm² conductance density to µS point-process weight."""
    return g_Scm2 * area_cm2 * 1e6 / norm_factor


def batch_connect(net, connectivity_matrix, synapse_type, 
                  pre_cell_indices, post_cell_indices, 
                  pre_branch=0, post_branch=0):
    """
    High-performance vectorized synapse connection helper.
    """
    from_idx, to_idx = np.where(connectivity_matrix)
    if len(from_idx) == 0:
        return
    pre_gids = np.array(pre_cell_indices)[from_idx]
    post_gids = np.array(post_cell_indices)[to_idx]
    
    nodes_df = net.nodes
    # Fast O(1) row lookup based on coordinate indexing
    key = nodes_df["global_cell_index"].to_numpy() * 1000 + nodes_df["local_branch_index"].to_numpy() * 10 + nodes_df["local_comp_index"].to_numpy()
    lookup = {k: idx for idx, k in enumerate(key)}
    
    pre_keys = pre_gids * 1000 + pre_branch * 10 + 0
    post_keys = post_gids * 1000 + post_branch * 10 + 0
    
    pre_indices = [lookup[k] for k in pre_keys]
    post_indices = [lookup[k] for k in post_keys]
    
    pre_rows = nodes_df.iloc[pre_indices]
    post_rows = nodes_df.iloc[post_indices]
    
    net._append_multiple_synapses(pre_rows, post_rows, synapse_type)


# ---------------------------------------------------------------------------
# Main network builder
# ---------------------------------------------------------------------------
def build_network():
    params = cfg.current_state_params
    Npy, Ninh, Ntc, Nre = cfg.Npy, cfg.Ninh, cfg.Ntc, cfg.Nre
    Radius = 10

    # --- Build cells ---
    print("Building cells...")
    gKNa = params['gKNa']
    gH   = params['gH']
    gKLeak = params['gKLeak']

    py_cells = [PYCell(gid=i, seed=cfg.randSeed, gKNa=gKNa) for i in range(Npy)]
    in_cells = [INCell() for _ in range(Ninh)]

    if params['include_thalamus']:
        tc_cells = [TCCell(gH=gH, gKLeak=gKLeak) for _ in range(Ntc)]
        re_cells = [RECell() for _ in range(Nre)]
        cells = py_cells + in_cells + tc_cells + re_cells
    else:
        tc_cells, re_cells = [], []
        cells = py_cells + in_cells

    # Global index offsets & population IDs
    py_gids = list(range(Npy))
    in_gids = list(range(Npy, Npy + Ninh))
    tc_gids = list(range(Npy + Ninh, Npy + Ninh + Ntc))
    re_gids = list(range(Npy + Ninh + Ntc, Npy + Ninh + Ntc + Nre))

    net = Network(cells)
    print(f"  Created {len(cells)} cells.")

    # Pre-compute area constants
    py_soma_area = _cell_area_cm2(py_cells[0])
    py_dend_area = _dend_area_cm2(py_cells[0])
    in_area      = _cell_area_cm2(in_cells[0])

    print("Building cortical connections...")
    remove = True

    # ------------------------------------------------------------------ #
    # 1. PY → PY  AMPAD  (onto dendrite, branch 1)                       #
    # ------------------------------------------------------------------ #
    conn1 = netcon_nearest_neighbors(2 * Radius, Npy, Npy, remove)
    nf1   = _normalizing_factor(Radius, Npy, Npy, remove)
    gS1   = _gS(params['gAMPA_PY_PY'], py_dend_area, nf1)
    
    syn1 = AMPADSynapse()
    syn1.synapse_params["AMPAD_gS"]          = gS1
    syn1.synapse_params["AMPAD_e_syn"]        = 0.0
    syn1.synapse_params["AMPAD_deprFactor"]   = cfg.deprFactor
    syn1.synapse_params["AMPAD_tauRes"]       = cfg.tauRes
    batch_connect(net, conn1, syn1, py_gids, py_gids, pre_branch=0, post_branch=1)

    # ------------------------------------------------------------------ #
    # 2. PY → PY  NMDAD  (onto dendrite, branch 1)                       #
    # ------------------------------------------------------------------ #
    conn2 = netcon_nearest_neighbors(2 * Radius, Npy, Npy, remove)
    nf2   = nf1
    gS2   = _gS(params['gNMDA_PY_PY'], py_dend_area, nf2)
    
    syn2 = NMDADSynapse()
    syn2.synapse_params["NMDAD_gS"]          = gS2
    syn2.synapse_params["NMDAD_e_syn"]        = 0.0
    syn2.synapse_params["NMDAD_deprFactor"]   = cfg.deprFactor
    syn2.synapse_params["NMDAD_tauRes"]       = cfg.tauRes
    batch_connect(net, conn2, syn2, py_gids, py_gids, pre_branch=0, post_branch=1)

    remove = False

    # ------------------------------------------------------------------ #
    # 3. PY → IN  AMPAD  (onto soma, branch 0)                           #
    # ------------------------------------------------------------------ #
    conn3 = netcon_nearest_neighbors(2 * Radius, Npy, Ninh, remove)
    nf3   = _normalizing_factor(Radius, Npy, Ninh, remove)
    gS3   = _gS(params['gAMPA_PY_IN'], in_area, nf3)
    
    syn3 = AMPADSynapse()
    syn3.synapse_params["AMPAD_gS"]          = gS3
    syn3.synapse_params["AMPAD_deprFactor"]   = cfg.deprFactor
    syn3.synapse_params["AMPAD_tauRes"]       = cfg.tauRes
    batch_connect(net, conn3, syn3, py_gids, in_gids, pre_branch=0, post_branch=0)

    # ------------------------------------------------------------------ #
    # 4. PY → IN  NMDAD                                                   #
    # ------------------------------------------------------------------ #
    conn4 = netcon_nearest_neighbors(2 * Radius, Npy, Ninh, remove)
    nf4   = nf3
    gS4   = _gS(params['gNMDA_PY_IN'], in_area, nf4)
    
    syn4 = NMDADSynapse()
    syn4.synapse_params["NMDAD_gS"]          = gS4
    syn4.synapse_params["NMDAD_deprFactor"]   = cfg.deprFactor
    syn4.synapse_params["NMDAD_tauRes"]       = cfg.tauRes
    batch_connect(net, conn4, syn4, py_gids, in_gids, pre_branch=0, post_branch=0)

    # ------------------------------------------------------------------ #
    # 5. IN → PY  GABAAD  (onto soma)                                    #
    # ------------------------------------------------------------------ #
    conn5 = netcon_nearest_neighbors(2 * Radius, Ninh, Npy, remove)
    nf5   = _normalizing_factor(Radius, Ninh, Npy, remove)
    gS5   = _gS(params['gGABAA_IN_PY'], py_soma_area, nf5)
    
    syn5 = GAABADSynapse()
    syn5.synapse_params["GABAAD_gS"]           = gS5
    syn5.synapse_params["GABAAD_e_syn"]         = -70.0
    syn5.synapse_params["GABAAD_propoCondMult"] = float(params['propoCondMult'])
    syn5.synapse_params["GABAAD_propoTauMult"]  = float(params['propoTauMult'])
    syn5.synapse_params["GABAAD_deprFactor"]    = cfg.deprFactor
    syn5.synapse_params["GABAAD_tauRes"]        = cfg.tauRes
    batch_connect(net, conn5, syn5, in_gids, py_gids, pre_branch=0, post_branch=0)

    # ------------------------------------------------------------------ #
    # 6. IN → IN  GABAAD  (self-inhibition removed)                      #
    # ------------------------------------------------------------------ #
    remove_ii = True
    conn6 = netcon_nearest_neighbors(2 * Radius, Ninh, Ninh, remove_ii)
    nf6   = _normalizing_factor(Radius, Ninh, Ninh, remove_ii)
    gS6   = _gS(0.000825e-3, in_area, nf6)
    
    syn6 = GAABADSynapse()
    syn6.synapse_params["GABAAD_gS"]           = gS6
    syn6.synapse_params["GABAAD_e_syn"]         = -70.0
    syn6.synapse_params["GABAAD_propoCondMult"] = float(params['propoCondMult'])
    syn6.synapse_params["GABAAD_propoTauMult"]  = float(params['propoTauMult'])
    syn6.synapse_params["GABAAD_deprFactor"]    = cfg.deprFactor
    syn6.synapse_params["GABAAD_tauRes"]        = cfg.tauRes
    batch_connect(net, conn6, syn6, in_gids, in_gids, pre_branch=0, post_branch=0)

    # ================================================================== #
    # THALAMIC CONNECTIONS (all-to-all)
    # ================================================================== #
    if params['include_thalamus']:
        print("Building thalamic connections...")
        tc_area = _cell_area_cm2(tc_cells[0])
        re_area = _cell_area_cm2(re_cells[0])

        # 7. TC → RE  AMPA  (all-to-all, normalizing_factor = Ntc)
        gS7 = _gS(0.4e-3, re_area, float(Ntc))
        conn7 = np.ones((Ntc, Nre), dtype=bool)
        syn7 = AMPASynapse()
        syn7.synapse_params["AMPA_gS"]    = gS7
        syn7.synapse_params["AMPA_e_syn"] = 1.0
        syn7.synapse_params["AMPA_alpha"] = 5.0
        syn7.synapse_params["AMPA_tau"]   = 2.0
        batch_connect(net, conn7, syn7, tc_gids, re_gids, pre_branch=0, post_branch=0)

        # 8. RE → RE  GABAA  (all-to-all, normalizing_factor = Nre)
        gS8 = _gS(0.1e-3, re_area, float(Nre))
        conn8 = np.ones((Nre, Nre), dtype=bool)
        syn8 = GABAASynapse()
        syn8.synapse_params["GABAA_gS"]           = gS8
        syn8.synapse_params["GABAA_e_syn"]         = -80.0
        syn8.synapse_params["GABAA_alpha"]         = 2.0
        syn8.synapse_params["GABAA_propoCondMult"] = float(params['propoCondMult'])
        syn8.synapse_params["GABAA_propoTauMult"]  = float(params['propoTauMult'])
        batch_connect(net, conn8, syn8, re_gids, re_gids, pre_branch=0, post_branch=0)

        # 9. RE → TC  GABAA  (all-to-all, normalizing_factor = Nre)
        gS9 = _gS(0.1e-3, tc_area, float(Nre))
        conn9 = np.ones((Nre, Ntc), dtype=bool)
        syn9 = GABAASynapse()
        syn9.synapse_params["GABAA_gS"]           = gS9
        syn9.synapse_params["GABAA_e_syn"]         = -80.0
        syn9.synapse_params["GABAA_alpha"]         = 2.0
        syn9.synapse_params["GABAA_propoCondMult"] = float(params['propoCondMult'])
        syn9.synapse_params["GABAA_propoTauMult"]  = float(params['propoTauMult'])
        batch_connect(net, conn9, syn9, re_gids, tc_gids, pre_branch=0, post_branch=0)

        # 10. RE → TC  GABAB  (all-to-all, normalizing_factor = Nre)
        gS10 = _gS(0.001e-3, tc_area, float(Nre))
        conn10 = np.ones((Nre, Ntc), dtype=bool)
        syn10 = GABABSynapse()
        syn10.synapse_params["GABAB_gS"]    = gS10
        syn10.synapse_params["GABAB_e_syn"] = -95.0
        batch_connect(net, conn10, syn10, re_gids, tc_gids, pre_branch=0, post_branch=0)

        # 11) PY Dendrite -> PY Soma self-connection for IKNa
        print("Connecting PY Dendrite -> PY Soma for IKNa...")
        conn_ikna = np.eye(Npy, dtype=bool)
        syn_ikna = IKNaSynapse()
        # gKNa in S/cm2 -> µS
        gS_ikna = _gS(params['gKNa'], py_soma_area, 1.0)
        syn_ikna.synapse_params["IKNa_gS"] = gS_ikna
        # These are used for local Na influx calculation inside the synapse
        syn_ikna.synapse_params["IKNa_gNa_soma"] = 0.050
        syn_ikna.synapse_params["IKNa_gNaP_dend"] = 0.0000686
        syn_ikna.synapse_params["IKNa_area_soma"] = py_soma_area
        syn_ikna.synapse_params["IKNa_area_dend"] = py_dend_area
        batch_connect(net, conn_ikna, syn_ikna, py_gids, py_gids, pre_branch=1, post_branch=0)

    # ================================================================== #
    # THALAMOCORTICAL CONNECTIONS
    # ================================================================== #
    if params['include_thalamocortical_connections']:
        print("Building thalamocortical connections...")
        tc_area = _cell_area_cm2(tc_cells[0])
        re_area = _cell_area_cm2(re_cells[0])
        remove_tc = False

        # 11. TC → PY  AMPA  (nearest neighbors, onto dendrite branch 1)
        conn11 = netcon_nearest_neighbors(2 * Radius, Ntc, Npy, remove_tc)
        nf11   = float(np.clip((2*Radius + 1) / (Npy / Ntc), 0, Ntc))
        gS11   = _gS(params['gAMPA_TC_PY'], py_dend_area, nf11)
        
        syn11 = AMPASynapse()
        syn11.synapse_params["AMPA_gS"]    = gS11
        syn11.synapse_params["AMPA_e_syn"] = 1.0
        syn11.synapse_params["AMPA_alpha"] = 5.0
        batch_connect(net, conn11, syn11, tc_gids, py_gids, pre_branch=0, post_branch=1)

        # 12. TC → IN  AMPA
        conn12 = netcon_nearest_neighbors(2 * Radius, Ntc, Ninh, remove_tc)
        nf12   = float(np.clip((2*Radius + 1) / (Ninh / Ntc), 0, Ntc))
        gS12   = _gS(params['gAMPA_TC_IN'], in_area, nf12)
        
        syn12 = AMPASynapse()
        syn12.synapse_params["AMPA_gS"]    = gS12
        syn12.synapse_params["AMPA_e_syn"] = 1.0
        syn12.synapse_params["AMPA_alpha"] = 5.0
        batch_connect(net, conn12, syn12, tc_gids, in_gids, pre_branch=0, post_branch=0)

        # 13. PY → TC  AMPA
        conn13 = netcon_nearest_neighbors(2 * Radius, Npy, Ntc, remove_tc)
        nf13   = float(np.clip((2*Radius + 1) / (Ntc / Npy), 0, Npy))
        gS13   = _gS(params['gAMPA_PY_TC'], tc_area, nf13)
        
        syn13 = AMPASynapse()
        syn13.synapse_params["AMPA_gS"]    = gS13
        syn13.synapse_params["AMPA_e_syn"] = 1.0
        syn13.synapse_params["AMPA_alpha"] = 5.0
        batch_connect(net, conn13, syn13, py_gids, tc_gids, pre_branch=0, post_branch=0)

        # 14. PY → RE  AMPA
        conn14 = netcon_nearest_neighbors(2 * Radius, Npy, Nre, remove_tc)
        nf14   = float(np.clip((2*Radius + 1) / (Nre / Npy), 0, Npy))
        gS14   = _gS(params['gAMPA_PY_RE'], re_area, nf14)
        
        syn14 = AMPASynapse()
        syn14.synapse_params["AMPA_gS"]    = gS14
        syn14.synapse_params["AMPA_e_syn"] = 1.0
        syn14.synapse_params["AMPA_alpha"] = 5.0
        batch_connect(net, conn14, syn14, py_gids, re_gids, pre_branch=0, post_branch=0)

    print(f"Network built: {len(cells)} cells, {len(net.edges)} synaptic connections.")
    return net, py_cells, in_cells, tc_cells, re_cells
