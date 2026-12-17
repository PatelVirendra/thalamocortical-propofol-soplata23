# %% [markdown]
# # Tutorial: Biophysical Thalamocortical Network (Soplata et al., 2023) in Brian 2
# 
# This notebook serves as an onboarding guide to the biophysical thalamocortical network model from Soplata et al., 2023. 
# It details the **Brian 2** implementation, which represents a modern, equation-oriented, array-based approach to modeling neural dynamics.
# 
# ### Architectural Philosophy of Brian 2
# - **Equation-Oriented Specifications:** Neuronal and synaptic models are specified directly using mathematical differential equations (as strings with physical units) rather than structured cell objects or compiled mechanisms.
# - **Vectorized Array Operations:** Populations of neurons (`NeuronGroup`) are represented as single, contiguous arrays. Connections (`Synapses`) map indices to indices, allowing highly parallelized simulation.
# - **Interactive Execution (Runtime vs Standalone):** While the production code runs in `cpp_standalone` mode for speed and OpenMP optimization, this tutorial activates the **`runtime` device** to allow interactive, cell-by-cell Jupyter execution and instant plotting of state variables.
# 
# ---
# 
# %% [markdown]
# ## Cell 1: Colab Installation (Run this cell ONLY if on Google Colab)
# 
# This cell installs the required simulation packages for running this notebook on Google Colab.
# If you are running this notebook locally, you can skip this cell.

# %%
try:
    import google.colab
    IN_COLAB = True
except ImportError:
    IN_COLAB = False

if IN_COLAB:
    print("Running on Google Colab. Installing Brian2...")
    import subprocess
    import sys
    subprocess.run([sys.executable, "-m", "pip", "install", "brian2"], check=True)

# %% [markdown]
# ## Cell 2: Environment Setup and Imports
# 
# In this cell, we set up the configuration parameters directly, import Brian 2, and switch the active device to `runtime` to allow interactive execution.

# %%
import os
import sys
import numpy as np
import matplotlib.pyplot as plt
import brian2 as b2

# Force runtime device for interactive use in notebooks
b2.set_device('runtime')

# Define local configuration class instead of importing config.py
class config:
    # Network dimensions
    Npy = 100
    Ninh = 20
    Nre = 20
    Ntc = 20
    
    threshold_mV = -25
    randSeed = 151
    
    time_step = 0.01 * b2.ms
    duration = 1000.0 * b2.ms   # ms - set to 10000 ms for stable oscillations
    stim_type = 'none'  # Options: 'none', 'sync', 'desync'
    stim_start = 200.0  # ms - set to 7500 ms to observe it in longer runs
    stim_dur = 100.0    # ms
    
    transmission_delay = 0.1 * b2.ms
    
    uM = 1e-3 * b2.mM  # 1 uM = 1e-3 mM
    
    # Poisson background noise parameters
    baseline_PYdr = 40.0 * b2.Hz
    tau_PYdr = 2.0 * b2.ms
    Eext_PYdr = 0.0 * b2.mV
    
    baseline_TC = 40.0 * b2.Hz
    tau_TC = 2.0 * b2.ms
    Eext_TC = 0.0 * b2.mV
    
    baseline_RE = 40.0 * b2.Hz
    tau_RE = 2.0 * b2.ms
    Eext_RE = 0.0 * b2.mV
    
    # Propofol condition parameters (pre-evaluated from config.py)
    current_state_params = {
        'gext_PYdr': 0.005e-3,
        'gext_TC': 0.005e-3,
        'gext_RE': 0.005e-3,
        'gH': 0.005e-3,
        'gKLeak': 0.0172e-3,
        'gKNa': 1.33e-3,
        'gAMPA_PYso_PYdr': 0.005e-3,
        'gNMDA_PYso_PYdr': 0.00257e-3,
        'gAMPA_PYso_IN': 1.0e-3,
        'gNMDA_PYso_IN': 0.0025e-3,
        'gGABAA_IN_PYso': 0.1e-3,
        'gAMPA_TC_PYdr': 0.005e-3,
        'gAMPA_TC_IN': 0.1e-3,
        'gAMPA_PYso_TC': 0.4e-3,
        'gAMPA_PYso_RE': 0.2e-3,
        'propoCondMult': 3,
        'propoTauMult': 3,
        'include_thalamus': True,
        'include_thalamocortical_connections': True
    }
    CONDITION = 'propofol'

# Set integration time step
b2.defaultclock.dt = config.time_step

print(f"Brian 2 active device: {b2.device.name}")
print(f"Clock time step (dt): {b2.defaultclock.dt}")

# %% [markdown]
# ## Cell 3: Network Connectivity Logic (Ring Topology)
# 
# The network uses local connections structured on a 1-D ring. Neurons project to their spatial nearest neighbors.
# We define `netcon_nearest_neighbors` inline and visualize a connection matrix.
# 
# > [!NOTE]
# > Ring topology creates a localized connection pattern with periodic boundary conditions (wrapping).
# > The connections are symmetric around each neuron, excluding self-connections (autapses).
# 
# %%
def netcon_nearest_neighbors(n_neighbors, n_pre, n_post, remove_recurrent_bool):
    netcon = np.zeros((n_pre, n_post))
    n_neighbors = round(n_neighbors - (n_neighbors % 2))
    n_half = n_neighbors // 2

    if n_pre > n_neighbors or n_post > n_neighbors:
        if n_pre == n_post:
            for i in range(n_pre):
                j = list(range(i - n_half, i + n_half + 1))
                j = [x + n_post if x < 0 else x for x in j]
                j = [x - n_post if x >= n_post else x for x in j]
                netcon[i, j] = 1
        elif n_pre > n_post:
            spacing = round(n_pre / n_post)
            for i in range(n_pre):
                j = list(range(round(i / spacing) - n_half, round(i / spacing) + n_half + 1))
                j = [x + n_post if x < 0 else x for x in j]
                j = [x - n_post if x >= n_post else x for x in j]
                netcon[i, j] = 1
        elif n_pre < n_post:
            spacing = round(n_post / n_pre)
            for i in range(n_pre):
                j = list(range(i * spacing - n_half, i * spacing + n_half + 1))
                j = [x + n_post if x < 0 else x for x in j]
                j = [x - n_post if x >= n_post else x for x in j]
                netcon[i, j] = 1
    else:
        netcon = np.ones((n_pre, n_post))

    if remove_recurrent_bool:
        netcon = netcon - np.eye(n_pre, n_post)

    return netcon

# Define connectivity parameters
n_pre = 100
n_post = 100
radius = 10
diameter = 2 * radius
remove_recurrent = True

# Generate connectivity matrix
conn_matrix = netcon_nearest_neighbors(diameter, n_pre, n_post, remove_recurrent)

# Plot the matrix
plt.figure(figsize=(6, 6))
plt.imshow(conn_matrix, cmap='Greys', interpolation='nearest')
plt.title(f"Ring Topology Connectivity Matrix (Radius = {radius})")
plt.xlabel("Postsynaptic Cell Index")
plt.ylabel("Presynaptic Cell Index")
plt.colorbar(label="Connection Status (0=None, 1=Connected)")
plt.tight_layout()
plt.show()

# %% [markdown]
# ## Cell 4: Cell Definitions and Biophysics
# 
# We define cell group builders inline. We instantiate all groups under the `runtime` device. 
# The variables are automatically initialized inside these builders.
# 
# ### Multi-compartmental Structure in Brian 2
# - Compartments are modeled as a single `NeuronGroup` where equations represent both somatic (`v_soma`) and dendritic (`v_dend`) compartments, connected via axial coupling currents (`gAxial * (v_dend - v_soma)`).
# - Variables are randomized using JAX-like pre-computed lists generated by `get_independent_draws`.
# 
# %%
# Robust Randomization for Reproducibility
def get_independent_draws(ids, type_id, global_seed, num_draws=1, dist='uniform', **kwargs):
    ids = np.asarray(ids, dtype=int)
    results = np.zeros((num_draws, len(ids)))
    for idx, unique_id in enumerate(ids):
        seq = np.random.SeedSequence((int(unique_id), int(type_id), int(global_seed)))
        rng = np.random.Generator(np.random.Philox(seq))
        if dist == 'uniform':
            draws = rng.uniform(kwargs.get('low', 0.0), kwargs.get('high', 1.0), size=num_draws)
        elif dist == 'normal':
            draws = rng.normal(kwargs.get('loc', 0.0), kwargs.get('scale', 1.0), size=num_draws)
        results[:, idx] = draws
    return results

def _make_poisson_drive(target_group, n_cells, baseline_rate, gext, tau, Eext, var_name):
    stim = b2.PoissonGroup(n_cells, rates=baseline_rate)
    syn = b2.Synapses(stim, target_group, on_pre=f'{var_name} += {gext!r}')
    syn.connect(j='i')
    return stim, syn

def make_PY_group(params):
    N = config.Npy
    uM = config.uM
    L_soma, d_soma = 69.1e-4, 69.1e-4
    L_dend, d_dend = 105.5e-4, 105.5e-4
    areaSO = np.pi * L_soma * d_soma * b2.cm**2
    areaDR = np.pi * L_dend * d_dend * b2.cm**2

    Cm_PYso, gLeak_PYso, ELeak_PYso = 1*b2.uF/b2.cm**2, 0.0667*b2.msiemens/b2.cm**2, -60.95*b2.mV
    gNa_PYso, ENa_PYso, phi_Na_PYso = 50*b2.msiemens/b2.cm**2, 55*b2.mV, 4
    gK_PYso, EK_PYso, phi_K_PYso = 10.5*b2.msiemens/b2.cm**2, -100*b2.mV, 4
    gA_PYso, EA_PYso, tauH_A_PYso, phi_A_PYso = 1*b2.msiemens/b2.cm**2, -100*b2.mV, 15*b2.ms, 1
    gKS_PYso, EKS_PYso, phi_KS_PYso = 0.576*b2.msiemens/b2.cm**2, -100*b2.mV, 1
    gKNa_val, EKNa = params['gKNa']*b2.siemens/b2.cm**2, -100*b2.mV
    alphaNa, RPump, eqNaPumpTerm = 0.01*1000*b2.mM/(b2.uA*b2.ms), 0.018*b2.mM/b2.ms, (9.5**3)/(9.5**3 + 15**3)

    Cm_PYdr, gLeak_PYdr, ELeak_PYdr = 1*b2.uF/b2.cm**2, 0.005*b2.msiemens/b2.cm**2, -60.95*b2.mV
    gNaP_PYdr, ENaP_PYdr = 0.0686*b2.msiemens/b2.cm**2, 55*b2.mV
    gAR_PYdr, EAR_PYdr = 0.0257*b2.msiemens/b2.cm**2, -100*b2.mV
    tauCa_PYdr, alphaCa_PYdr = 150*b2.ms, 0.005*1000*uM/(b2.uA*b2.ms)
    gKCa_PYdr, EKCa_PYdr, KD_PYdr = 0.57*b2.msiemens/b2.cm**2, -100*b2.mV, 30*uM
    gHVA_PYdr, EHVA_PYdr = 0.43*b2.msiemens/b2.cm**2, 120*b2.mV
    gext_PYdr = params['gext_PYdr']*b2.siemens/b2.cm**2

    eqs_PY = '''
    dv_soma/dt = (iLeak_PYso + iNa_PYso + iK_PYso + iA_PYso + iKS_PYso + iKNa + iAxial_soma + isyn_soma) / Cm_PYso : volt
    isyn_soma = iGABAA_IN_PYso : amp/meter**2
    iGABAA_IN_PYso : amp/meter**2
    iAxial_soma = gAxial * (v_dend - v_soma) / areaSO : amp/meter**2
    iLeak_PYso = -gLeak_PYso * (v_soma - ELeak_PYso) : amp/meter**2
    alphaM_Na = (0.1 * (v_soma/mV + 33) / (1 - exp(-(v_soma/mV + 33) / 10))) / ms : Hz
    betaM_Na = (4 * exp(-(v_soma/mV + 53.7) / 12)) / ms : Hz
    alphaH_Na = (0.07 * exp(-(v_soma/mV + 50) / 10)) / ms : Hz
    betaH_Na = (1 / (1 + exp(-(v_soma/mV + 20) / 10))) / ms : Hz
    Minf_Na = alphaM_Na / (alphaM_Na + betaM_Na) : 1
    dhNa/dt = phi_Na_PYso * (alphaH_Na * (1 - hNa) - betaH_Na * hNa) : 1
    iNa_PYso = -gNa_PYso * Minf_Na**3 * hNa * (v_soma - ENa_PYso) : amp/meter**2
    alphaM_K = (0.01 * (v_soma/mV + 34) / (1 - exp(-(v_soma/mV + 34) / 10))) / ms : Hz
    betaM_K = (0.125 * exp(-(v_soma/mV + 44) / 25)) / ms : Hz
    Minf_K = alphaM_K / (alphaM_K + betaM_K) : 1
    dnK/dt = phi_K_PYso * (alphaM_K * (1 - nK) - betaM_K * nK) : 1
    iK_PYso = -gK_PYso * nK**4 * (v_soma - EK_PYso) : amp/meter**2
    Minf_A = 1 / (1 + exp(-(v_soma/mV + 50) / 20)) : 1
    Hinf_A = 1 / (1 + exp((v_soma/mV + 80) / 6)) : 1
    dhA/dt = phi_A_PYso * (Hinf_A - hA) / tauH_A_PYso : 1
    iA_PYso = -gA_PYso * Minf_A**3 * hA * (v_soma - EA_PYso) : amp/meter**2
    Minf_KS = 1 / (1 + exp(-(v_soma/mV + 34) / 6.5)) : 1
    tauM_KS = (8 / (exp(-(v_soma/mV + 55) / 30) + exp((v_soma/mV + 55) / 30))) * ms : second
    dmKS/dt = phi_KS_PYso * (Minf_KS - mKS) / tauM_KS : 1
    iKS_PYso = -gKS_PYso * mKS**3 * (v_soma - EKS_PYso) : amp/meter**2
    dconcNa/dt = alphaNa * (areaSO * iNa_PYso + areaDR * iNaP) - RPump * ((concNa/mM)**3 / ((concNa/mM)**3 + 15**3) - eqNaPumpTerm) : mM
    iKNa = -gKNa_val * (0.37 / (1 + (38.7*mM / concNa)**3.5)) * (v_soma - EKNa) : amp/meter**2
    dv_dend/dt = (iLeak_PYdr + iNaP + iAR + iKCa + iHVA + iAxial_dend + isyn_dend + iPoisson_PYdr + iExt) / Cm_PYdr : volt
    iExt = J_ext_scale * stim_func(t) : amp/meter**2
    J_ext_scale : 1
    isyn_dend = iAMPA_PYso_PYdr + iNMDA_PYso_PYdr + iAMPA_TC_PYdr : amp/meter**2
    iAMPA_PYso_PYdr : amp/meter**2
    iNMDA_PYso_PYdr : amp/meter**2
    iAMPA_TC_PYdr : amp/meter**2
    iAxial_dend = gAxial * (v_soma - v_dend) / areaDR : amp/meter**2
    iLeak_PYdr = -gLeak_PYdr * (v_dend - ELeak_PYdr) : amp/meter**2
    Minf_NaP = 1 / (1 + exp(-(v_dend/mV + 55.7) / 7.7)) : 1
    iNaP = -gNaP_PYdr * Minf_NaP**3 * (v_dend - ENaP_PYdr) : amp/meter**2
    Hinf_AR = 1 / (1 + exp((v_dend/mV + 75) / 4)) : 1
    iAR = -gAR_PYdr * Hinf_AR * (v_dend - EAR_PYdr) : amp/meter**2
    dCaBuffer/dt = alphaCa_PYdr * areaDR * iHVA - CaBuffer / tauCa_PYdr : mM
    iKCa = -gKCa_PYdr * (CaBuffer / (CaBuffer + KD_PYdr)) * (v_dend - EKCa_PYdr) : amp/meter**2
    Minf_HVA = 1 / (1 + exp(-(v_dend/mV + 20) / 9)) : 1
    iHVA = -gHVA_PYdr * Minf_HVA**2 * (v_dend - EHVA_PYdr) : amp/meter**2
    dgPoisson_PYdr/dt = -gPoisson_PYdr / tau_PYdr : siemens/meter**2
    iPoisson_PYdr = -gPoisson_PYdr * (v_dend - Eext_PYdr) : amp/meter**2
    gAxial : siemens
    '''

    group = b2.NeuronGroup(
        N, eqs_PY, method='euler',
        threshold='v_soma > -25*mV and not_refractory',
        reset='', refractory='v_soma > -25*mV',
        namespace={
            'Cm_PYso': Cm_PYso, 'gLeak_PYso': gLeak_PYso, 'ELeak_PYso': ELeak_PYso,
            'gNa_PYso': gNa_PYso, 'ENa_PYso': ENa_PYso, 'phi_Na_PYso': phi_Na_PYso,
            'gK_PYso': gK_PYso, 'EK_PYso': EK_PYso, 'phi_K_PYso': phi_K_PYso,
            'gA_PYso': gA_PYso, 'EA_PYso': EA_PYso, 'tauH_A_PYso': tauH_A_PYso, 'phi_A_PYso': phi_A_PYso,
            'gKS_PYso': gKS_PYso, 'EKS_PYso': EKS_PYso, 'phi_KS_PYso': phi_KS_PYso,
            'gKNa_val': gKNa_val, 'EKNa': EKNa, 'alphaNa': alphaNa, 'RPump': RPump, 'eqNaPumpTerm': eqNaPumpTerm,
            'Cm_PYdr': Cm_PYdr, 'gLeak_PYdr': gLeak_PYdr, 'ELeak_PYdr': ELeak_PYdr,
            'gNaP_PYdr': gNaP_PYdr, 'ENaP_PYdr': ENaP_PYdr, 'gAR_PYdr': gAR_PYdr, 'EAR_PYdr': EAR_PYdr,
            'tauCa_PYdr': tauCa_PYdr, 'alphaCa_PYdr': alphaCa_PYdr, 'gKCa_PYdr': gKCa_PYdr, 'EKCa_PYdr': EKCa_PYdr,
            'KD_PYdr': KD_PYdr, 'gHVA_PYdr': gHVA_PYdr, 'EHVA_PYdr': EHVA_PYdr,
            'tau_PYdr': config.tau_PYdr, 'Eext_PYdr': config.Eext_PYdr,
            'areaSO': areaSO, 'areaDR': areaDR
        }, name='PY_group'
    )

    gids = np.arange(0, N)
    draws_soma = get_independent_draws(gids, type_id=0, global_seed=config.randSeed, num_draws=5)
    group.hNa = 0.7 + 0.1 * draws_soma[0]
    group.nK = 0.05 + 0.05 * draws_soma[1]
    group.hA = 0.1 + 0.1 * draws_soma[2]
    group.mKS = 0.005 + 0.001 * draws_soma[3]
    group.v_soma = (-68 + 20 * draws_soma[4]) * b2.mV

    draws_dend = get_independent_draws(gids, type_id=1, global_seed=config.randSeed, num_draws=2)
    group.CaBuffer = (0.001 + 0.01 * draws_dend[0]) * uM
    group.v_dend = (-68 + 20 * draws_dend[1]) * b2.mV
    group.gPoisson_PYdr = 0 * b2.msiemens / b2.cm**2

    draws_axial = get_independent_draws(gids, type_id=5, global_seed=config.randSeed, dist='normal')
    group.gAxial = (1.75 + 0.1 * draws_axial[0]) * b2.uS

    draws_ikna = get_independent_draws(gids, type_id=6, global_seed=config.randSeed, num_draws=2)
    group.concNa = (12.0 + 3.0 * draws_ikna[1]) * b2.mM

    poisson_stim, poisson_syn = _make_poisson_drive(
        group, N, config.baseline_PYdr, gext_PYdr, config.tau_PYdr, config.Eext_PYdr, 'gPoisson_PYdr'
    )
    return group, poisson_stim, poisson_syn

def make_IN_group(params):
    N = config.Ninh
    Cm_IN = 1*b2.uF/b2.cm**2
    gNa_IN, ENa_IN = 35*b2.msiemens/b2.cm**2, 55*b2.mV
    gK_IN, EK_IN = 9*b2.msiemens/b2.cm**2, -90*b2.mV
    gLeak_IN, ELeak_IN = 0.1025*b2.msiemens/b2.cm**2, -63.8*b2.mV

    eqs_IN = '''
    dv/dt = (iNa_IN + iK_IN + iLeak_IN + isyn_IN) / Cm_IN : volt
    isyn_IN = iAMPA_PYso_IN + iNMDA_PYso_IN + iGABAA_IN_IN + iAMPA_TC_IN : amp/meter**2
    iAMPA_PYso_IN : amp/meter**2
    iNMDA_PYso_IN : amp/meter**2
    iGABAA_IN_IN : amp/meter**2
    iAMPA_TC_IN : amp/meter**2
    iLeak_IN = -gLeak_IN * (v - ELeak_IN) : amp/meter**2
    alphaM_IN = (0.5 * (v/mV + 35) / (1 - exp(-(v/mV + 35) / 10))) / ms : Hz
    betaM_IN = (20 * exp(-(v/mV + 60) / 18)) / ms : Hz
    alphaH_IN = (0.35 * exp(-(v/mV + 58) / 20)) / ms : Hz
    betaH_IN = (5 / (1 + exp(-(v/mV + 28) / 10))) / ms : Hz
    Minf_IN = alphaM_IN / (alphaM_IN + betaM_IN) : 1
    alphaN_IN = (0.05 * (v/mV + 34) / (1 - exp(-(v/mV + 34) / 10))) / ms : Hz
    betaN_IN = (0.625 * exp(-(v/mV + 44) / 80)) / ms : Hz
    dhNa_IN/dt = alphaH_IN * (1 - hNa_IN) - betaH_IN * hNa_IN : 1
    dnK_IN/dt = alphaN_IN * (1 - nK_IN) - betaN_IN * nK_IN : 1
    iNa_IN = -gNa_IN * Minf_IN**3 * hNa_IN * (v - ENa_IN) : amp/meter**2
    iK_IN = -gK_IN * nK_IN**4 * (v - EK_IN) : amp/meter**2
    '''

    group = b2.NeuronGroup(
        N, eqs_IN, method='euler',
        threshold='v > -25*mV and not_refractory',
        reset='', refractory='v > -25*mV',
        namespace={'Cm_IN': Cm_IN, 'gNa_IN': gNa_IN, 'ENa_IN': ENa_IN, 'gK_IN': gK_IN, 'EK_IN': EK_IN, 'gLeak_IN': gLeak_IN, 'ELeak_IN': ELeak_IN},
        name='IN_group'
    )

    gids = np.arange(config.Npy, config.Npy + config.Ninh)
    draws = get_independent_draws(gids, type_id=2, global_seed=config.randSeed, num_draws=3)
    group.hNa_IN = 0.7 + 0.1 * draws[0]
    group.nK_IN = 0.13 + 0.01 * draws[1]
    group.v = (-68 + 20 * draws[2]) * b2.mV
    return group

def make_TC_group(params):
    N = config.Ntc
    uM = config.uM
    Cm_TC, gNa_TC, ENa_TC, vShiftNa_TC = 1*b2.uF/b2.cm**2, 90*b2.msiemens/b2.cm**2, 50*b2.mV, -40
    gK_TC, EK_TC, vShiftK_TC = 10*b2.msiemens/b2.cm**2, -100*b2.mV, -25
    gLeak_TC, ELeak_TC, EKLeak_TC = 0.01*b2.msiemens/b2.cm**2, -70*b2.mV, -100*b2.mV
    gT_TC, vShiftT_TC, phiH_TC, Ca_inf_TC = 2*b2.msiemens/b2.cm**2, 2, 3.73, 0.00024*b2.mM
    A_TC = (10 / (2 * 96489)) * b2.mM * b2.cm**2 / (b2.uA * b2.ms)
    tauR_TC = 5*b2.ms
    gInc_TC, EH_TC, Cac_TC, nca_TC, k2_TC, k4_TC, pc_TC, nexp_TC = 2, -40*b2.mV, 0.002*b2.mM, 4, 0.0004/b2.ms, 0.001/b2.ms, 0.007, 1
    gH_TC = params['gH']*b2.siemens/b2.cm**2
    gKLeak_TC = params['gKLeak']*b2.siemens/b2.cm**2
    gext_TC = params['gext_TC']*b2.siemens/b2.cm**2

    eqs_TC = '''
    dv/dt = (iNa_TC + iK_TC + iLeak_TC + iKLeak_TC - iT_TC + iH_TC + isyn_TC + iPoisson_TC) / Cm_TC : volt
    isyn_TC = iGABAA_RE_TC + iGABAB_RE_TC + iAMPA_PYso_TC : amp/meter**2
    iGABAA_RE_TC : amp/meter**2
    iGABAB_RE_TC : amp/meter**2
    iAMPA_PYso_TC : amp/meter**2
    iLeak_TC = -gLeak_TC * (v - ELeak_TC) : amp/meter**2
    iKLeak_TC = -gKLeak_TC * (v - EKLeak_TC) : amp/meter**2
    alphaM_TC = 0.32 * (13 - (v/mV - vShiftNa_TC)) / (exp((13 - (v/mV - vShiftNa_TC)) / 4) - 1) / ms : Hz
    betaM_TC = 0.28 * ((v/mV - vShiftNa_TC) - 40) / (exp(((v/mV - vShiftNa_TC) - 40) / 5) - 1) / ms : Hz
    alphaHNa_TC = 0.128 * exp((17 - (v/mV - vShiftNa_TC)) / 18) / ms : Hz
    betaHNa_TC = 4 / (exp((40 - (v/mV - vShiftNa_TC)) / 5) + 1) / ms : Hz
    dmNa_TC/dt = alphaM_TC * (1 - mNa_TC) - betaM_TC * mNa_TC : 1
    dhNa_TC/dt = alphaHNa_TC * (1 - hNa_TC) - betaHNa_TC * hNa_TC : 1
    iNa_TC = -gNa_TC * mNa_TC**3 * hNa_TC * (v - ENa_TC) : amp/meter**2
    alphaN_TC = 0.032 * (15 - (v/mV - vShiftK_TC)) / (exp((15 - (v/mV - vShiftK_TC)) / 5) - 1) / ms : Hz
    betaN_TC = 0.5 * exp((10 - (v/mV - vShiftK_TC)) / 40) / ms : Hz
    dnK_TC/dt = alphaN_TC * (1 - nK_TC) - betaN_TC * nK_TC : 1
    iK_TC = -gK_TC * nK_TC**4 * (v - EK_TC) : amp/meter**2
    ET_TC = (1000 * 8.31441 * (273.15 + 36) / (2 * 96846) * log((2 * mM)/ Ca_TC)) * mV : volt
    Minf_T_TC = 1 / (1 + exp((-(v/mV + vShiftT_TC + 57)) / 6.2)) : 1
    Ca_Hinf = 1 / (1 + exp((v/mV + vShiftT_TC + 81) / 4)) : 1
    tauHT_TC = ((30.8 + (211.4 + exp((v/mV + vShiftT_TC + 113.2) / 5)) / (1 + exp((v/mV + vShiftT_TC + 84) / 3.2))) / phiH_TC) * ms : second
    dhT_TC/dt = (Ca_Hinf - hT_TC) / tauHT_TC : 1
    iT_TC = gT_TC * Minf_T_TC**2 * hT_TC * (v - ET_TC) : amp/meter**2
    dCa_extra = clip(-A_TC * iT_TC, 0*mM/second, inf*mM/second) : mM/second (constant over dt)
    dCa_TC/dt = dCa_extra + (Ca_inf_TC - Ca_TC) / tauR_TC : mM
    tauS_TC = (20 + 1000 / (exp((v/mV + 71.5) / 14.2) + exp(-(v/mV + 89) / 11.6))) * ms : second
    Hinf_TC = 1 / (1 + exp((v/mV + 75) / 5.5)) : 1
    alphaH_TC = Hinf_TC / tauS_TC : Hz
    betaH_TC = (1 - Hinf_TC) / tauS_TC : Hz
    dOpen/dt = alphaH_TC * (1 - Open - OpenLocked) - betaH_TC * Open : 1
    dPone/dt = k2_TC * (Ca_TC / Cac_TC)**nca_TC * (1 - Pone) - k2_TC * Pone : 1
    dOpenLocked/dt = k4_TC * (Pone / pc_TC)**nexp_TC * Open - k4_TC * OpenLocked : 1
    iH_TC = -gH_TC * (Open + gInc_TC * OpenLocked) * (v - EH_TC) : amp/meter**2
    dgPoisson_TC/dt = -gPoisson_TC / tau_TC : siemens/meter**2
    iPoisson_TC = -gPoisson_TC * (v - Eext_TC) : amp/meter**2
    '''

    group = b2.NeuronGroup(
        N, eqs_TC, method='euler',
        threshold='v > -25*mV and not_refractory',
        reset='', refractory='v > -25*mV',
        namespace={
            'Cm_TC': Cm_TC, 'gNa_TC': gNa_TC, 'ENa_TC': ENa_TC, 'vShiftNa_TC': vShiftNa_TC,
            'gK_TC': gK_TC, 'EK_TC': EK_TC, 'vShiftK_TC': vShiftK_TC,
            'gLeak_TC': gLeak_TC, 'ELeak_TC': ELeak_TC, 'gKLeak_TC': gKLeak_TC, 'EKLeak_TC': EKLeak_TC,
            'gT_TC': gT_TC, 'vShiftT_TC': vShiftT_TC, 'phiH_TC': phiH_TC, 'Ca_inf_TC': Ca_inf_TC, 'A_TC': A_TC, 'tauR_TC': tauR_TC,
            'gH_TC': gH_TC, 'gInc_TC': gInc_TC, 'EH_TC': EH_TC, 'Cac_TC': Cac_TC, 'nca_TC': nca_TC,
            'k2_TC': k2_TC, 'k4_TC': k4_TC, 'pc_TC': pc_TC, 'nexp_TC': nexp_TC,
            'tau_TC': config.tau_TC, 'Eext_TC': config.Eext_TC
        }, name='TC_group'
    )

    gids = np.arange(config.Npy + config.Ninh, config.Npy + config.Ninh + config.Ntc)
    draws = get_independent_draws(gids, type_id=3, global_seed=config.randSeed, num_draws=9)
    group.Ca_TC = (0.0003 + 0.00001 * draws[0]) * b2.mM
    group.mNa_TC = 0.00007 + 0.00001 * draws[1]
    group.hNa_TC = 0.8 + 0.1 * draws[2]
    group.nK_TC = 0.00025 + 0.00001 * draws[3]
    group.hT_TC = 0.01 + 0.005 * draws[4]
    group.Open = 0.05 + 0.01 * draws[5]
    group.Pone = 0.06 + 0.01 * draws[6]
    group.OpenLocked = 0.55 + 0.01 * draws[7]
    group.v = (-68 + 20 * draws[8]) * b2.mV
    group.gPoisson_TC = 0 * b2.msiemens / b2.cm**2

    poisson_stim, poisson_syn = _make_poisson_drive(
        group, N, config.baseline_TC, gext_TC, config.tau_TC, config.Eext_TC, 'gPoisson_TC'
    )
    return group, poisson_stim, poisson_syn

def make_RE_group(params):
    N = config.Nre
    Cm_RE, gNa_RE, ENa_RE, vShiftNa_RE = 1*b2.uF/b2.cm**2, 200*b2.msiemens/b2.cm**2, 50*b2.mV, -55
    gK_RE, EK_RE, vShiftK_RE = 20*b2.msiemens/b2.cm**2, -100*b2.mV, -55
    gLeak_RE, ELeak_RE, gKLeak_RE, EKLeak_RE = 0.05*b2.msiemens/b2.cm**2, -90*b2.mV, 0.0*b2.msiemens/b2.cm**2, -95*b2.mV
    gT_RE, ET_RE, vShiftT_RE, phiM_RE, phiH_RE = 3*b2.msiemens/b2.cm**2, 120*b2.mV, 4, 6.81, 3.73
    gext_RE = params['gext_RE']*b2.siemens/b2.cm**2

    eqs_RE = '''
    dv/dt = (iNa_RE + iK_RE + iLeak_RE + iKLeak_RE + iT_RE + isyn_RE + iPoisson_RE) / Cm_RE : volt
    isyn_RE = iAMPA_TC_RE + iGABAA_RE_RE + iAMPA_PYso_RE : amp/meter**2
    iAMPA_TC_RE : amp/meter**2
    iGABAA_RE_RE : amp/meter**2
    iAMPA_PYso_RE : amp/meter**2
    iLeak_RE = -gLeak_RE * (v - ELeak_RE) : amp/meter**2
    iKLeak_RE = -gKLeak_RE * (v - EKLeak_RE) : amp/meter**2
    alphaM_RE = 0.32 * (13 - (v/mV - vShiftNa_RE)) / (exp((13 - (v/mV - vShiftNa_RE)) / 4) - 1) / ms : Hz
    betaM_RE = 0.28 * ((v/mV - vShiftNa_RE) - 40) / (exp(((v/mV - vShiftNa_RE) - 40) / 5) - 1) / ms : Hz
    alphaH_RE = 0.128 * exp((17 - (v/mV - vShiftNa_RE)) / 18) / ms : Hz
    betaH_RE = 4 / (exp((40 - (v/mV - vShiftNa_RE)) / 5) + 1) / ms : Hz
    dmNa_RE/dt = alphaM_RE * (1 - mNa_RE) - betaM_RE * mNa_RE : 1
    dhNa_RE/dt = alphaH_RE * (1 - hNa_RE) - betaH_RE * hNa_RE : 1
    iNa_RE = -gNa_RE * mNa_RE**3 * hNa_RE * (v - ENa_RE) : amp/meter**2
    alphaN_RE = 0.032 * (15 - (v/mV - vShiftK_RE)) / (exp((15 - (v/mV - vShiftK_RE)) / 5) - 1) / ms : Hz
    betaN_RE = 0.5 * exp((10 - (v/mV - vShiftK_RE)) / 40) / ms : Hz
    dnK_RE/dt = alphaN_RE * (1 - nK_RE) - betaN_RE * nK_RE : 1
    iK_RE = -gK_RE * nK_RE**4 * (v - EK_RE) : amp/meter**2
    Minf_T_RE = 1 / (1 + exp((-(v/mV + vShiftT_RE + 50)) / 7.4)) : 1
    tauM_T_RE = ((3.0 + 1.0 / (exp((v/mV + vShiftT_RE + 25) / 10) + exp(-(v/mV + vShiftT_RE + 100) / 15))) / phiM_RE) * ms : second
    Hinf_T_RE = 1 / (1 + exp((v/mV + vShiftT_RE + 78) / 5)) : 1
    tauH_T_RE = ((85.0 + 1.0 / (exp((v/mV + vShiftT_RE + 46) / 4) + exp(-(v/mV + vShiftT_RE + 405) / 50))) / phiH_RE) * ms : second
    dmT_RE/dt = (Minf_T_RE - mT_RE) / tauM_T_RE : 1
    dhT_RE/dt = (Hinf_T_RE - hT_RE) / tauH_T_RE : 1
    iT_RE = -gT_RE * mT_RE**2 * hT_RE * (v - ET_RE) : amp/meter**2
    dgPoisson_RE/dt = -gPoisson_RE / tau_RE : siemens/meter**2
    iPoisson_RE = -gPoisson_RE * (v - Eext_RE) : amp/meter**2
    '''

    group = b2.NeuronGroup(
        N, eqs_RE, method='euler',
        threshold='v > -25*mV and not_refractory',
        reset='', refractory='v > -25*mV',
        namespace={
            'Cm_RE': Cm_RE, 'gNa_RE': gNa_RE, 'ENa_RE': ENa_RE, 'vShiftNa_RE': vShiftNa_RE,
            'gK_RE': gK_RE, 'EK_RE': EK_RE, 'vShiftK_RE': vShiftK_RE,
            'gLeak_RE': gLeak_RE, 'ELeak_RE': ELeak_RE, 'gKLeak_RE': gKLeak_RE, 'EKLeak_RE': EKLeak_RE,
            'gT_RE': gT_RE, 'ET_RE': ET_RE, 'vShiftT_RE': vShiftT_RE, 'phiM_RE': phiM_RE, 'phiH_RE': phiH_RE,
            'tau_RE': config.tau_RE, 'Eext_RE': config.Eext_RE
        }, name='RE_group'
    )

    gids = np.arange(config.Npy + config.Ninh + config.Ntc, config.Npy + config.Ninh + config.Ntc + config.Nre)
    draws = get_independent_draws(gids, type_id=4, global_seed=config.randSeed, num_draws=6)
    group.mNa_RE = 0.00002 + 0.00001 * draws[0]
    group.hNa_RE = 0.8 + 0.1 * draws[1]
    group.nK_RE = 0.00015 + 0.00001 * draws[2]
    group.mT_RE = 0.01 + 0.01 * draws[3]
    group.hT_RE = 0.6 + 0.01 * draws[4]
    group.v = (-68 + 20 * draws[5]) * b2.mV
    group.gPoisson_RE = 0 * b2.msiemens / b2.cm**2

    poisson_stim, poisson_syn = _make_poisson_drive(
        group, N, config.baseline_RE, gext_RE, config.tau_RE, config.Eext_RE, 'gPoisson_RE'
    )
    return group, poisson_stim, poisson_syn

p = config.current_state_params

# 1. Pyramidal Cells (soma + dendrite)
PY_group, poisson_stim_PY, poisson_syn_PY = make_PY_group(p)

# 2. Cortical Interneurons
IN_group = make_IN_group(p)

# 3. Thalamocortical and Reticular Cells
if p['include_thalamus']:
    TC_group, poisson_stim_TC, poisson_syn_TC = make_TC_group(p)
    RE_group, poisson_stim_RE, poisson_syn_RE = make_RE_group(p)
else:
    TC_group, RE_group = None, None

print("Created neuron groups.")
print(f"PY group size: {len(PY_group)}")
print(f"IN group size: {len(IN_group)}")
if TC_group:
    print(f"TC group size: {len(TC_group)}")
    print(f"RE group size: {len(RE_group)}")

# %% [markdown]
# ## Cell 5: Intracortical Synapses (AMPAD, NMDAD, GABAAD)
# 
# Cortical cells are wired using local ring topology. 
# We define synapse factory functions inline and wire them.
# 
# ### Usage-dependent Short-term Depression (STP)
# - Govern by equations representing resource variables `res_AMPA` / `res_GABAA` / `res_NMDA`.
# - Implemented using an instantaneous update in the on_pre block.
# 
# %%
def _replace_voltage_refs(eqns, pre_var=None, post_var=None):
    if post_var:
        eqns = eqns.replace('v_post', f'{post_var}_post')
    if pre_var:
        eqns = eqns.replace('v_pre', f'{pre_var}_pre')
    return eqns

_AMPA_STP_EQNS = '''
normalizing_factor = clip((2*radius + (1 - int(remove_recurrent_bool))) / (Npost / Npre), 0, Npre) : 1
iAMPA_post = -(gAMPA / normalizing_factor) * res_AMPA * sAMPA * (v_post - EAMPA) : amp/meter**2 (summed)
dsAMPA/dt  = alpha_AMPA / (1 + exp(-(v_pre - 20*mV) / (2*mV))) - sAMPA / tauAMPA : 1 (clock-driven)
dres_AMPA/dt = (1 - res_AMPA) / tauRes_AMPA : 1 (clock-driven)
Npre : 1
Npost : 1
alpha_AMPA : 1/second
tauAMPA : second
deprFactor : 1
tauRes_AMPA : second
gAMPA : siemens/meter**2
EAMPA : volt
radius : 1
remove_recurrent_bool : boolean
'''

_NMDA_STP_EQNS = '''
normalizing_factor = clip((2*radius + (1 - int(remove_recurrent_bool))) / (Npost / Npre), 0, Npre) : 1
iNMDA_post = -(gNMDA / normalizing_factor) * res_NMDA * sNMDA * (v_post - ENMDA) : amp/meter**2 (summed)
dsNMDA/dt = alphaS_NMDA * xNMDA * (1 - sNMDA) - sNMDA / tauS_NMDA : 1 (clock-driven)
dxNMDA/dt = alphaX_NMDA / (1 + exp(-(v_pre - 20*mV) / (2*mV))) - xNMDA / tauX_NMDA : 1 (clock-driven)
dres_NMDA/dt = (1 - res_NMDA) / tauRes_NMDA : 1 (clock-driven)
Npre : 1
Npost : 1
alphaS_NMDA : 1/second
tauS_NMDA : second
alphaX_NMDA : 1/second
tauX_NMDA : second
deprFactor : 1
tauRes_NMDA : second
gNMDA : siemens/meter**2
ENMDA : volt
radius : 1
remove_recurrent_bool : boolean
'''

_GABAA_STP_EQNS = '''
normalizing_factor = clip((2*radius + (1 - int(remove_recurrent_bool))) / (Npost / Npre), 0, Npre) : 1
iGABAA_post = -propoCondMult * gGABAA / normalizing_factor * res_GABAA * sGABAA * (v_post - EGABAA) : amp/meter**2 (summed)
dsGABAA/dt = alpha_GABAA / (1 + exp(-(v_pre - 20*mV) / (2*mV))) - sGABAA / (tauGABAA * propoTauMult) : 1 (clock-driven)
dres_GABAA/dt = (1 - res_GABAA) / tauRes_GABAA : 1 (clock-driven)
Npre : 1
Npost : 1
alpha_GABAA : 1/second
tauGABAA : second
deprFactor : 1
tauRes_GABAA : second
gGABAA : siemens/meter**2
EGABAA : volt
radius : 1
remove_recurrent_bool : boolean
propoCondMult : 1
propoTauMult : 1
'''

def _make_synapse(source, target, template_name, params, random_seed_type_id, synapse_name, is_ampa=True, extra_eqs='', p_connect=None, delay=0.1*b2.ms, pre_var='v_soma', post_var='v_soma'):
    if template_name == 'AMPA':
        eqns = _replace_voltage_refs(_AMPA_STP_EQNS, pre_var, post_var)
        eqns = eqns.replace('iAMPA_post', f'i{synapse_name}_post')
        on_pre = 'res_AMPA = deprFactor * res_AMPA'
    elif template_name == 'NMDA':
        eqns = _replace_voltage_refs(_NMDA_STP_EQNS, pre_var, post_var)
        eqns = eqns.replace('iNMDA_post', f'i{synapse_name}_post')
        on_pre = 'res_NMDA = deprFactor * res_NMDA'
    else:
        eqns = _replace_voltage_refs(_GABAA_STP_EQNS, pre_var, post_var)
        eqns = eqns.replace('iGABAA_post', f'i{synapse_name}_post')
        on_pre = 'res_GABAA = deprFactor * res_GABAA'
    syn = b2.Synapses(source, target, model=eqns, on_pre=on_pre, delay=transmission_delay, method='euler', name=synapse_name)
    return syn

def _nn_connect(syn, n_pre, n_post, n_neighbors, remove_recurrent):
    mat = netcon_nearest_neighbors(n_neighbors * 2, n_pre, n_post, remove_recurrent)
    src, tgt = mat.nonzero()
    syn.connect(i=src, j=tgt)
    return src, tgt

def _all_to_all_connect(syn):
    syn.connect()

def make_IAMPA_PYso_PYdr(PYso_group, PYdr_group, params, n_neighbors=10, remove_recurrent=True):
    syn = _make_synapse(PYso_group, PYdr_group, 'AMPA', params, 7, 'AMPA_PYso_PYdr', pre_var='v_soma', post_var='v_dend')
    src, _ = _nn_connect(syn, config.Npy, config.Npy, n_neighbors, remove_recurrent)
    syn.Npre = len(syn.source); syn.Npost = len(syn.target)
    syn.gAMPA, syn.EAMPA, syn.alpha_AMPA, syn.tauAMPA = params['gAMPA_PYso_PYdr'] * b2.siemens / b2.cm**2, 0 * b2.mV, 3.48 / b2.ms, 2 * b2.ms
    syn.deprFactor, syn.tauRes_AMPA, syn.radius, syn.remove_recurrent_bool = 0.9, 400 * b2.ms, n_neighbors, remove_recurrent
    draws = get_independent_draws(np.arange(len(src)), type_id=7, global_seed=config.randSeed, num_draws=2)
    syn.sAMPA = 0.0 + 0.1 * draws[0]
    syn.res_AMPA = 0.8 - 0.1 * draws[1]
    return syn

def make_INMDA_PYso_PYdr(PYso_group, PYdr_group, params, n_neighbors=10, remove_recurrent=True):
    syn = _make_synapse(PYso_group, PYdr_group, 'NMDA', params, 8, 'NMDA_PYso_PYdr', pre_var='v_soma', post_var='v_dend')
    src, _ = _nn_connect(syn, config.Npy, config.Npy, n_neighbors, remove_recurrent)
    syn.Npre = len(syn.source); syn.Npost = len(syn.target)
    syn.gNMDA, syn.ENMDA, syn.alphaS_NMDA, syn.tauS_NMDA, syn.alphaX_NMDA, syn.tauX_NMDA = params['gNMDA_PYso_PYdr'] * b2.siemens / b2.cm**2, 0 * b2.mV, 0.5 / b2.ms, 100 * b2.ms, 3.48 / b2.ms, 2 * b2.ms
    syn.deprFactor, syn.tauRes_NMDA, syn.radius, syn.remove_recurrent_bool = 0.9, 400 * b2.ms, n_neighbors, remove_recurrent
    draws = get_independent_draws(np.arange(len(src)), type_id=8, global_seed=config.randSeed, num_draws=3)
    syn.sNMDA = 0.0 + 0.1 * draws[0]
    syn.xNMDA = 0.0 + 0.1 * draws[1]
    syn.res_NMDA = 0.8 - 0.1 * draws[2]
    return syn

def make_IAMPA_PYso_IN(PYso_group, IN_group, params, n_neighbors=10, remove_recurrent=False):
    syn = _make_synapse(PYso_group, IN_group, 'AMPA', params, 9, 'AMPA_PYso_IN', pre_var='v_soma', post_var='v')
    src, _ = _nn_connect(syn, config.Npy, config.Ninh, n_neighbors, remove_recurrent)
    syn.Npre = len(syn.source); syn.Npost = len(syn.target)
    syn.gAMPA, syn.EAMPA, syn.alpha_AMPA, syn.tauAMPA = params['gAMPA_PYso_IN'] * b2.siemens / b2.cm**2, 0 * b2.mV, 3.48 / b2.ms, 2 * b2.ms
    syn.deprFactor, syn.tauRes_AMPA, syn.radius, syn.remove_recurrent_bool = 0.9, 400 * b2.ms, n_neighbors, remove_recurrent
    draws = get_independent_draws(np.arange(len(src)), type_id=9, global_seed=config.randSeed, num_draws=2)
    syn.sAMPA = 0.0 + 0.1 * draws[0]
    syn.res_AMPA = 0.8 - 0.1 * draws[1]
    return syn

def make_INMDA_PYso_IN(PYso_group, IN_group, params, n_neighbors=10, remove_recurrent=False):
    syn = _make_synapse(PYso_group, IN_group, 'NMDA', params, 10, 'NMDA_PYso_IN', pre_var='v_soma', post_var='v')
    src, _ = _nn_connect(syn, config.Npy, config.Ninh, n_neighbors, remove_recurrent)
    syn.Npre = len(syn.source); syn.Npost = len(syn.target)
    syn.gNMDA, syn.ENMDA, syn.alphaS_NMDA, syn.tauS_NMDA, syn.alphaX_NMDA, syn.tauX_NMDA = params['gNMDA_PYso_IN'] * b2.siemens / b2.cm**2, 0 * b2.mV, 0.5 / b2.ms, 100 * b2.ms, 3.48 / b2.ms, 2 * b2.ms
    syn.deprFactor, syn.tauRes_NMDA, syn.radius, syn.remove_recurrent_bool = 0.9, 400 * b2.ms, n_neighbors, remove_recurrent
    draws = get_independent_draws(np.arange(len(src)), type_id=10, global_seed=config.randSeed, num_draws=3)
    syn.sNMDA = 0.0 + 0.1 * draws[0]
    syn.xNMDA = 0.0 + 0.1 * draws[1]
    syn.res_NMDA = 0.8 - 0.1 * draws[2]
    return syn

def make_IGABAA_IN_PYso(IN_group, PYso_group, params, n_neighbors=10, remove_recurrent=False):
    syn = _make_synapse(IN_group, PYso_group, 'GABAA', params, 11, 'GABAA_IN_PYso', pre_var='v', post_var='v_soma')
    src, _ = _nn_connect(syn, config.Ninh, config.Npy, n_neighbors, remove_recurrent)
    syn.Npre = len(syn.source); syn.Npost = len(syn.target)
    syn.gGABAA, syn.EGABAA, syn.alpha_GABAA, syn.tauGABAA = params['gGABAA_IN_PYso'] * b2.siemens / b2.cm**2, -70 * b2.mV, 1 / b2.ms, 5 * b2.ms
    syn.deprFactor, syn.tauRes_GABAA, syn.radius, syn.remove_recurrent_bool = 0.9, 400 * b2.ms, n_neighbors, remove_recurrent
    syn.propoCondMult, syn.propoTauMult = params['propoCondMult'], params['propoTauMult']
    draws = get_independent_draws(np.arange(len(src)), type_id=11, global_seed=config.randSeed, num_draws=2)
    syn.sGABAA = 0.0 + 0.1 * draws[0]
    syn.res_GABAA = 0.8 - 0.1 * draws[1]
    return syn

def make_IGABAA_IN_IN(IN_group, params, n_neighbors=10, remove_recurrent=True):
    syn = _make_synapse(IN_group, IN_group, 'GABAA', params, 12, 'GABAA_IN_IN', pre_var='v', post_var='v')
    src, _ = _nn_connect(syn, config.Ninh, config.Ninh, n_neighbors, remove_recurrent)
    syn.Npre = len(syn.source); syn.Npost = len(syn.target)
    syn.gGABAA, syn.EGABAA, syn.alpha_GABAA, syn.tauGABAA = 0.000825 * b2.msiemens / b2.cm**2, -70 * b2.mV, 1 / b2.ms, 5 * b2.ms
    syn.deprFactor, syn.tauRes_GABAA, syn.radius, syn.remove_recurrent_bool = 0.9, 400 * b2.ms, n_neighbors, remove_recurrent
    syn.propoCondMult, syn.propoTauMult = params['propoCondMult'], params['propoTauMult']
    draws = get_independent_draws(np.arange(len(src)), type_id=12, global_seed=config.randSeed, num_draws=2)
    syn.sGABAA = 0.0 + 0.1 * draws[0]
    syn.res_GABAA = 0.8 - 0.1 * draws[1]
    return syn

# 1. PY -> PY (AMPAD & NMDAD on dendrite)
IAMPA_PYso_PYdr = make_IAMPA_PYso_PYdr(PY_group, PY_group, p)
INMDA_PYso_PYdr = make_INMDA_PYso_PYdr(PY_group, PY_group, p)

# 2. PY -> IN (AMPAD & NMDAD on soma)
IAMPA_PYso_IN = make_IAMPA_PYso_IN(PY_group, IN_group, p)
INMDA_PYso_IN = make_INMDA_PYso_IN(PY_group, IN_group, p)

# 3. IN -> PY (GABAAD on soma)
IGABAA_IN_PYso = make_IGABAA_IN_PYso(IN_group, PY_group, p)

# 4. IN -> IN (GABAAD on soma)
IGABAA_IN_IN = make_IGABAA_IN_IN(IN_group, p)

print(f"Wired cortical synapses:")
print(f"  PY->PY AMPA: {len(IAMPA_PYso_PYdr)} connections")
print(f"  IN->PY GABAA: {len(IGABAA_IN_PYso)} connections")

# %% [markdown]
# ## Cell 6: Thalamic Synapses (AMPA, GABAA, GABAB)
# 
# Here, we wire the intrathalamic connections. 
# Unlike cortical connections, these projections are all-to-all (no spatial localization).
# 
# > [!NOTE]
# > GABAB is a slow, metabotropic synapse utilizing a multi-state reaction scheme (G-protein activation).
# > Propofol enhances GABAA conductance and prolongs GABAA decay kinetics.
# 
# %%
def make_IAMPA_TC_RE(TC_group, RE_group, params):
    eqns = '''
    iAMPA_TC_RE_post = -(gAMPA / Npre) * sAMPA * (v_post - EAMPA) : amp/meter**2 (summed)
    dsAMPA/dt = P_AMPA * (1 + tanh(v_pre / (4*mV))) * (1 - sAMPA) - sAMPA / tauAMPA : 1 (clock-driven)
    Npre : 1
    Npost : 1
    gAMPA : siemens/meter**2
    EAMPA : volt
    tauAMPA : second
    P_AMPA : 1/second
    '''
    syn = b2.Synapses(TC_group, RE_group, model=eqns, method='euler', name='IAMPA_TC_RE')
    _all_to_all_connect(syn)
    syn.Npre = len(syn.source); syn.Npost = len(syn.target)
    syn.gAMPA, syn.EAMPA, syn.tauAMPA, syn.P_AMPA = 0.4 * b2.msiemens / b2.cm**2, 1 * b2.mV, 2 * b2.ms, 5 / b2.ms
    num_synapses = config.Ntc * config.Nre
    draws = get_independent_draws(np.arange(num_synapses), type_id=13, global_seed=config.randSeed, num_draws=1)
    syn.sAMPA = 0.0 + 0.1 * draws[0]
    return syn

def make_IGABAA_RE_RE(RE_group, params):
    eqns = '''
    iGABAA_RE_RE_post = -propoCondMult * gGABAA / Npre * sGABAA * (v_post - EGABAA) : amp/meter**2 (summed)
    dsGABAA/dt = P_GABAA * (1 + tanh(v_pre / (4*mV))) * (1 - sGABAA) - sGABAA / (tauGABAA * propoTauMult) : 1 (clock-driven)
    Npre : 1
    Npost : 1
    gGABAA : siemens/meter**2
    EGABAA : volt
    tauGABAA : second
    P_GABAA : 1/second
    propoCondMult : 1
    propoTauMult : 1
    '''
    syn = b2.Synapses(RE_group, RE_group, model=eqns, method='euler', name='IGABAA_RE_RE')
    _all_to_all_connect(syn)
    syn.Npre = len(syn.source); syn.Npost = len(syn.target)
    syn.gGABAA, syn.EGABAA, syn.tauGABAA, syn.P_GABAA = 0.1 * b2.msiemens / b2.cm**2, -80 * b2.mV, 5 * b2.ms, 2 / b2.ms
    syn.propoCondMult, syn.propoTauMult = params['propoCondMult'], params['propoTauMult']
    num_synapses = config.Nre * config.Nre
    draws = get_independent_draws(np.arange(num_synapses), type_id=14, global_seed=config.randSeed, num_draws=1)
    syn.sGABAA = 0.0 + 0.1 * draws[0]
    return syn

def make_IGABAA_RE_TC(RE_group, TC_group, params):
    eqns = '''
    iGABAA_RE_TC_post = -propoCondMult * gGABAA / Npre * sGABAA * (v_post - EGABAA) : amp/meter**2 (summed)
    dsGABAA/dt = P_GABAA * (1 + tanh(v_pre / (4*mV))) * (1 - sGABAA) - sGABAA / (tauGABAA * propoTauMult) : 1 (clock-driven)
    Npre : 1
    Npost : 1
    gGABAA : siemens/meter**2
    EGABAA : volt
    tauGABAA : second
    P_GABAA : 1/second
    propoCondMult : 1
    propoTauMult : 1
    '''
    syn = b2.Synapses(RE_group, TC_group, model=eqns, method='euler', name='IGABAA_RE_TC')
    _all_to_all_connect(syn)
    syn.Npre = len(syn.source); syn.Npost = len(syn.target)
    syn.gGABAA, syn.EGABAA, syn.tauGABAA, syn.P_GABAA = 0.1 * b2.msiemens / b2.cm**2, -80 * b2.mV, 5 * b2.ms, 2 / b2.ms
    syn.propoCondMult, syn.propoTauMult = params['propoCondMult'], params['propoTauMult']
    num_synapses = config.Nre * config.Ntc
    draws = get_independent_draws(np.arange(num_synapses), type_id=15, global_seed=config.randSeed, num_draws=1)
    syn.sGABAA = 0.0 + 0.1 * draws[0]
    return syn

def make_IGABAB_RE_TC(RE_group, TC_group, params):
    eqns = '''
    iGABAB_RE_TC_post = -gGABAB / Npre * (sGABAB**4 / (sGABAB**4 + 100)) * (v_post - EGABAB) : amp/meter**2 (summed)
    drGABAB/dt = K1 * (2 * (1 + tanh(v_pre / (4*mV)))) * (1 - rGABAB) - K2 * rGABAB : 1 (clock-driven)
    dsGABAB/dt = K3 * rGABAB - K4 * sGABAB : 1 (clock-driven)
    Npre : 1
    Npost : 1
    gGABAB : siemens/meter**2
    EGABAB : volt
    K1 : 1/second
    K2 : 1/second
    K3 : 1/second
    K4 : 1/second
    '''
    syn = b2.Synapses(RE_group, TC_group, model=eqns, method='euler', name='IGABAB_RE_TC')
    _all_to_all_connect(syn)
    syn.Npre = len(syn.source); syn.Npost = len(syn.target)
    syn.gGABAB, syn.EGABAB, syn.K1, syn.K2, syn.K3, syn.K4 = 0.001 * b2.msiemens / b2.cm**2, -95 * b2.mV, 0.5 / b2.ms, 0.0012 / b2.ms, 0.18 / b2.ms, 0.034 / b2.ms
    num_synapses = config.Nre * config.Ntc
    draws = get_independent_draws(np.arange(num_synapses), type_id=16, global_seed=config.randSeed, num_draws=2)
    syn.rGABAB = 0.0 + 0.1 * draws[0]
    syn.sGABAB = 0.0 + 0.1 * draws[1]
    return syn

if p['include_thalamus']:
    # TC -> RE (AMPA on soma)
    IAMPA_TC_RE = make_IAMPA_TC_RE(TC_group, RE_group, p)
    
    # RE -> RE (GABAA on soma)
    IGABAA_RE_RE = make_IGABAA_RE_RE(RE_group, p)
    
    # RE -> TC (GABAA on soma)
    IGABAA_RE_TC = make_IGABAA_RE_TC(RE_group, TC_group, p)
    
    # RE -> TC (GABAB on soma)
    IGABAB_RE_TC = make_IGABAB_RE_TC(RE_group, TC_group, p)
    
    print("Wired intrathalamic synapses.")

# %% [markdown]
# ## Cell 7: Thalamocortical Synapses
# 
# Long-range projections connect the cortex and thalamus:
# - TC -> PY (AMPAD, on PY dendrite)
# - TC -> IN (AMPA, on IN soma)
# - PY -> TC (AMPA, on TC soma)
# - PY -> RE (AMPA, on RE soma)
# 
# These connections are wired using nearest-neighbor ring topology.
# 
# %%
def make_IAMPA_TC_PYdr(TC_group, PYdr_group, params, n_neighbors=10, remove_recurrent=False):
    eqns = '''
    normalizing_factor = clip((2*radius + (1 - int(remove_recurrent_bool))) / (Npost / Npre), 0, Npre) : 1
    iAMPA_TC_PYdr_post = -(gAMPA / normalizing_factor) * sAMPA * (v_post - EAMPA) : amp/meter**2 (summed)
    dsAMPA/dt = P_AMPA * (1 + tanh(v_pre / (4*mV))) * (1 - sAMPA) - sAMPA / tauAMPA : 1 (clock-driven)
    Npre : 1
    Npost : 1
    gAMPA : siemens/meter**2
    EAMPA : volt
    tauAMPA : second
    P_AMPA : 1/second
    radius : 1
    remove_recurrent_bool : boolean
    '''
    eqns = _replace_voltage_refs(eqns, pre_var='v', post_var='v_dend')
    syn = b2.Synapses(TC_group, PYdr_group, model=eqns, method='euler', name='IAMPA_TC_PYdr')
    src, _ = _nn_connect(syn, config.Ntc, config.Npy, n_neighbors, remove_recurrent)
    syn.Npre = len(syn.source); syn.Npost = len(syn.target)
    syn.gAMPA, syn.EAMPA, syn.tauAMPA, syn.P_AMPA, syn.radius, syn.remove_recurrent_bool = params['gAMPA_TC_PYdr'] * b2.siemens / b2.cm**2, 1 * b2.mV, 2 * b2.ms, 5 / b2.ms, n_neighbors, remove_recurrent
    draws = get_independent_draws(np.arange(len(src)), type_id=17, global_seed=config.randSeed, num_draws=1)
    syn.sAMPA = 0.0 + 0.1 * draws[0]
    return syn

def make_IAMPA_TC_IN(TC_group, IN_group, params, n_neighbors=10, remove_recurrent=False):
    eqns = '''
    normalizing_factor = clip((2*radius + (1 - int(remove_recurrent_bool))) / (Npost / Npre), 0, Npre) : 1
    iAMPA_TC_IN_post = -(gAMPA / normalizing_factor) * sAMPA * (v_post - EAMPA) : amp/meter**2 (summed)
    dsAMPA/dt = P_AMPA * (1 + tanh(v_pre / (4*mV))) * (1 - sAMPA) - sAMPA / tauAMPA : 1 (clock-driven)
    Npre : 1
    Npost : 1
    gAMPA : siemens/meter**2
    EAMPA : volt
    tauAMPA : second
    P_AMPA : 1/second
    radius : 1
    remove_recurrent_bool : boolean
    '''
    syn = b2.Synapses(TC_group, IN_group, model=eqns, method='euler', name='IAMPA_TC_IN')
    src, _ = _nn_connect(syn, config.Ntc, config.Ninh, n_neighbors, remove_recurrent)
    syn.Npre = len(syn.source); syn.Npost = len(syn.target)
    syn.gAMPA, syn.EAMPA, syn.tauAMPA, syn.P_AMPA, syn.radius, syn.remove_recurrent_bool = params['gAMPA_TC_IN'] * b2.siemens / b2.cm**2, 1 * b2.mV, 2 * b2.ms, 5 / b2.ms, n_neighbors, remove_recurrent
    draws = get_independent_draws(np.arange(len(src)), type_id=18, global_seed=config.randSeed, num_draws=1)
    syn.sAMPA = 0.0 + 0.1 * draws[0]
    return syn

def make_IAMPA_PYso_TC(PYso_group, TC_group, params, n_neighbors=10, remove_recurrent=False):
    eqns = '''
    normalizing_factor = clip((2*radius + (1 - int(remove_recurrent_bool))) / (Npost / Npre), 0, Npre) : 1
    iAMPA_PYso_TC_post = -(gAMPA / normalizing_factor) * sAMPA * (v_post - EAMPA) : amp/meter**2 (summed)
    dsAMPA/dt = P_AMPA * (1 + tanh(v_pre / (4*mV))) * (1 - sAMPA) - sAMPA / tauAMPA : 1 (clock-driven)
    Npre : 1
    Npost : 1
    gAMPA : siemens/meter**2
    EAMPA : volt
    tauAMPA : second
    P_AMPA : 1/second
    radius : 1
    remove_recurrent_bool : boolean
    '''
    eqns = _replace_voltage_refs(eqns, pre_var='v_soma', post_var='v')
    syn = b2.Synapses(PYso_group, TC_group, model=eqns, method='euler', name='IAMPA_PYso_TC')
    src, _ = _nn_connect(syn, config.Npy, config.Ntc, n_neighbors, remove_recurrent)
    syn.Npre = len(syn.source); syn.Npost = len(syn.target)
    syn.gAMPA, syn.EAMPA, syn.tauAMPA, syn.P_AMPA, syn.radius, syn.remove_recurrent_bool = params['gAMPA_PYso_TC'] * b2.siemens / b2.cm**2, 1 * b2.mV, 2 * b2.ms, 5 / b2.ms, n_neighbors, remove_recurrent
    draws = get_independent_draws(np.arange(len(src)), type_id=19, global_seed=config.randSeed, num_draws=1)
    syn.sAMPA = 0.0 + 0.1 * draws[0]
    return syn

def make_IAMPA_PYso_RE(PYso_group, RE_group, params, n_neighbors=10, remove_recurrent=False):
    eqns = '''
    normalizing_factor = clip((2*radius + (1 - int(remove_recurrent_bool))) / (Npost / Npre), 0, Npre) : 1
    iAMPA_PYso_RE_post = -(gAMPA_PYso_RE / normalizing_factor) * sAMPA_PYso_RE * (v_post - EAMPA_PYso_RE) : amp/meter**2 (summed)
    dsAMPA_PYso_RE/dt = P_AMPA * (1 + tanh(v_pre / (4*mV))) * (1 - sAMPA_PYso_RE) - sAMPA_PYso_RE / tauAMPA : 1 (clock-driven)
    Npre : 1
    Npost : 1
    gAMPA_PYso_RE : siemens/meter**2
    EAMPA_PYso_RE : volt
    tauAMPA : second
    P_AMPA : 1/second
    radius : 1
    remove_recurrent_bool : boolean
    '''
    eqns = _replace_voltage_refs(eqns, pre_var='v_soma', post_var='v')
    syn = b2.Synapses(PYso_group, RE_group, model=eqns, method='euler', name='IAMPA_PYso_RE')
    src, _ = _nn_connect(syn, config.Npy, config.Nre, n_neighbors, remove_recurrent)
    syn.Npre = len(syn.source); syn.Npost = len(syn.target)
    syn.gAMPA_PYso_RE, syn.EAMPA_PYso_RE, syn.tauAMPA, syn.P_AMPA, syn.radius, syn.remove_recurrent_bool = params['gAMPA_PYso_RE'] * b2.siemens / b2.cm**2, 1 * b2.mV, 2 * b2.ms, 5 / b2.ms, n_neighbors, remove_recurrent
    draws = get_independent_draws(np.arange(len(src)), type_id=20, global_seed=config.randSeed, num_draws=1)
    syn.sAMPA_PYso_RE = 0.0 + 0.1 * draws[0]
    return syn

if p['include_thalamocortical_connections'] and p['include_thalamus']:
    IAMPA_TC_PYdr = make_IAMPA_TC_PYdr(TC_group, PY_group, p)
    IAMPA_TC_IN = make_IAMPA_TC_IN(TC_group, IN_group, p)
    IAMPA_PYso_TC = make_IAMPA_PYso_TC(PY_group, TC_group, p)
    IAMPA_PYso_RE = make_IAMPA_PYso_RE(PY_group, RE_group, p)
    
    print("Wired thalamocortical synapses.")

# %% [markdown]
# ## Cell 8: Simulation Execution and Seeding
# 
# We set up standard spike and state monitors, compile all components into a Brian 2 `Network`, and run the simulation using the `runtime` device.
# 
# %%
# 1. Setup monitors
PY_spikemon = b2.SpikeMonitor(PY_group)
IN_spikemon = b2.SpikeMonitor(IN_group)
PY_monitor  = b2.StateMonitor(PY_group, ['v_soma', 'v_dend'], record=True, dt=10 * config.time_step)
IN_monitor  = b2.StateMonitor(IN_group, 'v', record=True, dt=10 * config.time_step)

objs = [
    PY_group, IN_group,
    poisson_stim_PY, poisson_syn_PY,
    IAMPA_PYso_PYdr, INMDA_PYso_PYdr,
    IAMPA_PYso_IN, INMDA_PYso_IN,
    IGABAA_IN_PYso, IGABAA_IN_IN,
    PY_spikemon, IN_spikemon,
    PY_monitor, IN_monitor
]

if p['include_thalamus']:
    TC_spikemon = b2.SpikeMonitor(TC_group)
    RE_spikemon = b2.SpikeMonitor(RE_group)
    TC_monitor  = b2.StateMonitor(TC_group, 'v', record=True, dt=10 * config.time_step)
    RE_monitor  = b2.StateMonitor(RE_group, 'v', record=True, dt=10 * config.time_step)
    
    objs += [
        TC_group, RE_group,
        poisson_stim_TC, poisson_syn_TC,
        poisson_stim_RE, poisson_syn_RE,
        IAMPA_TC_RE, IGABAA_RE_RE,
        IGABAA_RE_TC, IGABAB_RE_TC,
        TC_spikemon, RE_spikemon,
        TC_monitor, RE_monitor
    ]
    
if p['include_thalamocortical_connections'] and p['include_thalamus']:
    objs += [
        IAMPA_TC_PYdr, IAMPA_TC_IN,
        IAMPA_PYso_TC, IAMPA_PYso_RE
    ]

# 2. Configure external stimulus for Pyramidal cells
dt = b2.defaultclock.dt
total_steps = int(np.ceil((config.duration + 100*b2.ms) / dt))
stim_array = np.zeros(total_steps)

if config.stim_type != 'none':
    print(f"Applying {config.stim_type} stimulus starting at {config.stim_start} ms for {config.CONDITION} condition...")
    start_idx = int((config.stim_start * b2.ms) / dt)
    dur_idx = int((config.stim_dur * b2.ms) / dt)
    stim_array[start_idx:start_idx+dur_idx] = 1.0

# Create TimedArray (base unit: amp/meter**2)
stim_func = b2.TimedArray(stim_array * (b2.uamp / b2.cm**2), dt=dt)
PY_group.namespace['stim_func'] = stim_func

if config.stim_type == 'none':
    PY_group.J_ext_scale = 0.0
elif config.stim_type == 'sync':
    PY_group.J_ext_scale = 1.0
elif config.stim_type == 'desync':
    scales = np.zeros(config.Npy)
    for i in range(config.Npy):
        np.random.seed(int(i + config.randSeed))
        scales[i] = np.random.uniform(-1.0, 1.0)
    PY_group.J_ext_scale = scales

# 3. Assemble network and execute
net = b2.Network(*objs)
b2.seed(0)

print(f"Running Brian 2 simulation for {config.duration/b2.ms} ms on the runtime device...")
net.run(config.duration)
print("Simulation complete.")

# %% [markdown]
# ## Cell 9: Visualization — Voltage Traces
# 
# We plot the somatic membrane potential from one representative cell of each type (PY, IN, TC, RE) to observe single-cell biophysical patterns.
# 
# > [!NOTE]
# > For observing true macroscopic dynamics, run the simulation for at least 10000 ms.
# 
# %%
t_arr = PY_monitor.t / b2.ms

fig, axs = plt.subplots(4, 1, figsize=(10, 8), sharex=True)

# 1. PY soma
axs[0].plot(t_arr, PY_monitor.v_soma[0] / b2.mV, color='darkblue')
axs[0].set_ylabel('PY Soma (mV)')
axs[0].set_title('Membrane Potential Traces')

# 2. IN
axs[1].plot(t_arr, IN_monitor.v[0] / b2.mV, color='crimson')
axs[1].set_ylabel('IN Soma (mV)')

if p['include_thalamus']:
    # 3. TC
    axs[2].plot(t_arr, TC_monitor.v[0] / b2.mV, color='forestgreen')
    axs[2].set_ylabel('TC Soma (mV)')
    
    # 4. RE
    axs[3].plot(t_arr, RE_monitor.v[0] / b2.mV, color='goldenrod')
    axs[3].set_ylabel('RE Soma (mV)')

axs[3].set_xlabel('Time (ms)')
plt.tight_layout()
plt.show()

# %% [markdown]
# ## Cell 10: Visualization — Raster Plot
# 
# We visualize the firing patterns of all populations as a raster plot to see network-level synchronization and oscillation patterns.
# 
# %%
plt.figure(figsize=(10, 6))

plt.scatter(PY_spikemon.t / b2.ms, PY_spikemon.i, s=5, color='darkblue', label='PY')
plt.scatter(IN_spikemon.t / b2.ms, np.array(IN_spikemon.i) + config.Npy, s=5, color='crimson', label='IN')

if p['include_thalamus']:
    plt.scatter(TC_spikemon.t / b2.ms, np.array(TC_spikemon.i) + config.Npy + config.Ninh, s=5, color='forestgreen', label='TC')
    plt.scatter(RE_spikemon.t / b2.ms, np.array(RE_spikemon.i) + config.Npy + config.Ninh + config.Ntc, s=5, color='goldenrod', label='RE')

plt.xlabel('Time (ms)')
plt.ylabel('Neuron GID')
plt.title('Network Spike Raster Plot')
plt.legend(loc='upper right')
plt.tight_layout()
plt.show()

# %% [markdown]
# ## Cell 11: Quantitative Firing Rates
# 
# We calculate and display the mean firing rate (Hz) for each of the four populations.
# 
# %%
duration_s = config.duration / b2.second

print("=== Mean Firing Rates ===")
print(f"PY population: {len(PY_spikemon.t) / (config.Npy * duration_s):.2f} Hz")
print(f"IN population: {len(IN_spikemon.t) / (config.Ninh * duration_s):.2f} Hz")

if p['include_thalamus']:
    print(f"TC population: {len(TC_spikemon.t) / (config.Ntc * duration_s):.2f} Hz")
    print(f"RE population: {len(RE_spikemon.t) / (config.Nre * duration_s):.2f} Hz")
