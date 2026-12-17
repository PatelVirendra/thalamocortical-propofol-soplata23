# %% [markdown]
# # Tutorial: Biophysical Thalamocortical Network (Soplata et al., 2023) in Jaxley
# 
# This notebook serves as an onboarding guide to the biophysical thalamocortical network model from Soplata et al., 2023. 
# It details the **Jaxley** implementation, which represents a cutting-edge, functional, differentiable approach to modeling biophysical neural systems.
# 
# ### Architectural Philosophy of Jaxley
# - **Differentiable JAX Computational Graphs:** Neurons, channels, and synapses are compiled into functional JAX computational graphs. Any model parameter (e.g., synaptic conductances, channel densities) can be differentiated with respect to the output voltage traces or loss functions via backpropagation.
# - **JIT Compilation and Vectorization:** Jaxley leverages JAX's `jit` compilation and vectorized `vmap` features to run high-performance simulations on CPUs or GPUs without requiring customized C++ code generation.
# - **Functional and Inplace-Free State Advancement:** The network state is advanced step-by-step using functional transformations, adhering to JAX's pure function constraints.
# 
# ---

# %% [markdown]
# ## Cell 1: Colab Installation (Run this cell ONLY if on Google Colab)
# 
# This cell installs `jaxley` and configures the environment on Google Colab.
# To run this notebook with GPU or TPU hardware acceleration in Colab:
# 1. Go to **Runtime > Change runtime type** and select **GPU** or **TPU**.
# 2. Run this cell to install the required packages.
# 
# If you are running locally, you can skip this cell.

# %%
try:
    import google.colab
    IN_COLAB = True
except ImportError:
    IN_COLAB = False

if IN_COLAB:
    print("Running on Google Colab. Checking hardware accelerator...")
    import subprocess
    import sys
    
    # 1. Install Jaxley
    print("Installing Jaxley...")
    subprocess.run([sys.executable, "-m", "pip", "install", "jaxley"], check=True)
    
    # 2. Check for GPU (CUDA) or TPU backend and output information
    try:
        gpu_info = subprocess.run(["nvidia-smi"], capture_output=True, text=True)
        if gpu_info.returncode == 0 and "failed" not in gpu_info.stderr:
            print("NVIDIA GPU detected. Google Colab provides a pre-installed JAX version optimized for GPU usage.")
        else:
            # Check for TPU
            try:
                import torch_xla
                print("TPU detected. Google Colab provides a pre-installed JAX version optimized for TPU usage.")
            except ImportError:
                print("CPU runtime detected.")
    except Exception as e:
        print(f"Error identifying hardware accelerator: {e}")

# %% [markdown]
# ## Cell 2: Environment Setup and Imports
# 
# In this cell, we set up configuration parameters directly, configure JAX to run on the CPU platform, and import JAX, Jaxley, and other dependencies.
# 
# > [!NOTE]
# > All simulation configurations are encapsulated in the local `config` class below, making the notebook completely self-contained. 
# > You can change the condition (e.g., `'wake'`, `'propofol'`), simulation duration, and stimulus parameters directly in this cell.

# %%
import os
os.environ["XLA_PYTHON_CLIENT_PREALLOCATE"] = "false"
import sys
import math
import numpy as np
import matplotlib.pyplot as plt
import jax
import jax.numpy as jnp
from jax import Array
import jaxley as jx
from jaxley import Network
from jaxley.modules import Cell, Branch, Compartment
from jaxley.channels import Channel
from jaxley.synapses import Synapse
from jaxley.solver_gate import solve_gate_exponential
from scipy.signal import lfilter
from functools import partial
import tempfile

# Determine JAX platform dynamically (TPU/GPU if available, else CPU)
backend = jax.default_backend()
if backend == 'tpu':
    jax.config.update("jax_platform_name", "tpu")
    print("JAX Platform: TPU")
elif backend == 'gpu':
    jax.config.update("jax_platform_name", "gpu")
    print("JAX Platform: GPU")
else:
    jax.config.update("jax_platform_name", "cpu")
    print("JAX Platform: CPU")

# Define local configuration class instead of importing config_jaxley.py
class config:
    CONDITION = 'propofol'       # Options: 'wake', 'cortex_only_swo', 'propofol', 'disconnected_thalamus'
    stim_type = 'none'          # Options: 'none', 'sync', 'desync'
    stim_start = 200.0          # Start time (ms) - set to 7500 ms to observe it in longer runs
    stim_dur = 100.0            # Duration (ms)
    record_voltages = True
    randSeed = 69
    duration = 1000.0           # Simulation duration in ms - set to 10000 ms for stable oscillations
    time_step = 0.01            # Integration step dt (ms)
    
    # Cell counts
    Npy = 100
    Ninh = 20
    Ntc = 20
    Nre = 20
    N = Npy + Ninh + Ntc + Nre
    threshold = -25.0           # Spike detection threshold (mV)
    
    # Poisson background noise parameters
    baseline_PYdr = 40.0        # Hz
    tau_PYdr = 2.0              # ms
    Eext_PYdr = 0.0             # mV
    
    baseline_TC = 40.0          # Hz
    tau_TC = 2.0                # ms
    Eext_TC = 0.0               # mV
    
    baseline_RE = 40.0          # Hz
    tau_RE = 2.0                # ms
    Eext_RE = 0.0               # mV
    
    # STP (Short-Term Plasticity) parameters
    deprFactor = 0.9            # depression factor
    tauRes = 400.0              # recovery time constant (ms)
    
    # Condition-specific params (pre-evaluated for 'propofol' condition)
    current_state_params = {
        'gext_PYdr': 0.005e-3,
        'gext_TC':   0.005e-3,
        'gext_RE':   0.005e-3,
        'gH':        0.005e-3,
        'gKLeak':    0.0172e-3,
        'gKNa':      1.33e-3,
        'gAMPA_PY_PY':  0.005e-3,
        'gNMDA_PY_PY':  0.00257e-3,
        'gAMPA_PY_IN':  1.0e-3,
        'gNMDA_PY_IN':  0.0025e-3,
        'gGABAA_IN_PY': 0.1e-3,
        'gAMPA_TC_PY':  0.005e-3,
        'gAMPA_TC_IN':  0.1e-3,
        'gAMPA_PY_TC':  0.4e-3,
        'gAMPA_PY_RE':  0.2e-3,
        'propoCondMult': 3.0,
        'propoTauMult':  3.0,
        'include_thalamus': True,
        'include_thalamocortical_connections': True,
    }

print("=" * 70)
print(f"JAX Active Platform: {jax.default_backend()}")
print(f"Simulation Condition: {config.CONDITION.upper()}")
print(f"Simulation Duration: {config.duration} ms")
print(f"Time step (dt): {config.time_step} ms")
print(f"Network Size: Npy={config.Npy}, Ninh={config.Ninh}, Ntc={config.Ntc}, Nre={config.Nre}")
print("=" * 70)

# %% [markdown]
# ## Cell 3: Network Connectivity Logic (Ring Topology)
# 
# Jaxley uses a nearest-neighbor ring topology for local cortical and thalamocortical connections.
# We visualize this connection matrix.
# 
# > [!NOTE]
# > Ring topology creates a localized connection pattern with periodic boundary conditions (wrapping).
# > The connections are symmetric around each neuron, excluding self-connections (autapses).

# %%
def netcon_nearest_neighbors(n_neighbors, n_pre, n_post, remove_recurrent):
    """
    Generate a 2D connectivity matrix representing a ring topology connection pattern.
    """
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

# Generate connectivity matrix
conn_matrix = netcon_nearest_neighbors(20, 100, 100, remove_recurrent=True)

# Plot the matrix
plt.figure(figsize=(6, 6))
plt.imshow(conn_matrix, cmap='Greys', interpolation='nearest')
plt.title("Ring Topology Connectivity Matrix (Radius = 10)")
plt.xlabel("Postsynaptic Cell Index")
plt.ylabel("Presynaptic Cell Index")
plt.colorbar(label="Connection Status (0=None, 1=Connected)")
plt.tight_layout()
plt.show()

# %% [markdown]
# ## Cell 4: Cell Definitions and Biophysics
# 
# In Jaxley, cells are defined by subclassing the `Cell` class. We define the biophysical channel classes and compartment layouts.
# 
# ### Design Decision: Somato-dendritic Sodium Concentration (`IKNa`)
# In NEURON, the sodium-activated potassium adaptation channel (`IKNa`) reads intracellular sodium concentration `cai` (or `concNa`). This concentration is incremented by somatic sodium currents (`iNa`) and dendritic persistent sodium currents (`iNaP`). 
# Since Jaxley does not support multi-compartment pointer systems directly inside standard channels, we implement `IKNa` as a custom **Synapse** from the dendrite (pre) to the soma (post). 
# This synapse has access to the somatic voltage (`v_post`) and dendritic voltage (`v_pre`), allowing it to integrate both somatic and dendritic sodium influx, compute the local intracellular sodium concentration `concNa` as a synapse state variable, and apply the potassium adaptation current `iKNa` to the soma.

# %%
# ----------------------------------------------------------------------------
# Custom Channel Definitions
# ----------------------------------------------------------------------------
def safe_exp(x, max_value=20.0):
    return jnp.exp(jnp.clip(x, None, max_value))

def _vtrap(x, y):
    return jnp.where(jnp.abs(x / y) < 1e-6, y * (1.0 - x / y / 2.0), x / (safe_exp(x / y) - 1.0))

def _vtrap_neuron(x, y):
    u = x / y
    return jnp.where(jnp.abs(u) < 1e-6, y * (1.0 + u / 2.0), x / (1.0 - safe_exp(-u)))

class INChannel(Channel):
    """IN.mod — Inhibitory cortical cell channels"""
    current_name = "i_INChannel"
    def __init__(self, name="IN"):
        self.current_is_in_mA_per_cm2 = True
        super().__init__(name)
        self.current_name = f"i_{self._name}"
        p = self._name
        self.channel_params = {
            f"{p}_gNa": 0.035, f"{p}_ENa": 55.0,
            f"{p}_gK":  0.009, f"{p}_EK":  -90.0,
            f"{p}_gl":  0.0001025, f"{p}_El": -63.8,
        }
        self.channel_states = {f"{p}_hNa": 0.7, f"{p}_nK": 0.13}

    def update_states(self, states, dt, v, params):
        p = self._name
        hNa, nK = states[f"{p}_hNa"], states[f"{p}_nK"]
        alpha_h = 0.35 * safe_exp(-(v + 58) / 20)
        beta_h  = 5.0 / (1.0 + safe_exp(-(v + 28) / 10))
        alpha_n = 0.05 * _vtrap_neuron(v + 34.0, 10.0)
        beta_n  = 0.625 * safe_exp(-(v + 44) / 80)
        return {f"{p}_hNa": solve_gate_exponential(hNa, dt, alpha_h, beta_h),
                f"{p}_nK":  solve_gate_exponential(nK,  dt, alpha_n, beta_n)}

    def compute_current(self, states, v, params):
        p = self._name
        hNa, nK = states[f"{p}_hNa"], states[f"{p}_nK"]
        alpha_m = 0.5 * _vtrap_neuron(v + 35.0, 10.0)
        beta_m  = 20.0 * safe_exp(-(v + 60) / 18)
        minf = alpha_m / (alpha_m + beta_m)
        iNa   = params[f"{p}_gNa"] * (minf**3) * hNa * (v - params[f"{p}_ENa"])
        iK    = params[f"{p}_gK"]  * (nK**4)   * (v - params[f"{p}_EK"])
        ileak = params[f"{p}_gl"]  * (v - params[f"{p}_El"])
        return iNa + iK + ileak

class TCChannel(Channel):
    """TC.mod — Thalamocortical relay cell channels"""
    current_name = "i_TCChannel"
    def __init__(self, name="TC"):
        self.current_is_in_mA_per_cm2 = True
        super().__init__(name)
        self.current_name = f"i_{self._name}"
        p = self._name
        self.channel_params = {
            f"{p}_gNa": 0.090,    f"{p}_ENa": 50.0,    f"{p}_vShiftNa": -40.0,
            f"{p}_gK":  0.010,    f"{p}_EK":  -100.0,  f"{p}_vShiftK":  -25.0,
            f"{p}_gLeak": 0.00001, f"{p}_ELeak": -70.0,
            f"{p}_gKLeak": 0.0000172, f"{p}_EKLeak": -100.0,
            f"{p}_gT": 0.002,     f"{p}_vShiftT": 2.0,
            f"{p}_phiH": 3.73,    f"{p}_Ca_inf": 0.00024, f"{p}_tauR": 5.0,
            f"{p}_gH": 0.000005,  f"{p}_gInc": 2.0,    f"{p}_EH": -40.0,
            f"{p}_Cac": 0.002,    f"{p}_nca": 4.0,     f"{p}_k2": 0.0004,
            f"{p}_k4": 0.001,     f"{p}_PC": 0.007,    f"{p}_nexp": 1.0,
        }
        self.channel_states = {
            f"{p}_mNa": 0.00007, f"{p}_hNa": 0.8,
            f"{p}_nK":  0.00025, f"{p}_hT":  0.01,
            f"{p}_Open": 0.05,   f"{p}_Pone": 0.06,
            f"{p}_OpenLocked": 0.55, f"{p}_cai": 0.0003,
        }

    def update_states(self, states, dt, v, params):
        p = self._name
        mNa, hNa, nK = states[f"{p}_mNa"], states[f"{p}_hNa"], states[f"{p}_nK"]
        hT  = states[f"{p}_hT"]
        Open, Pone, OpenLocked = states[f"{p}_Open"], states[f"{p}_Pone"], states[f"{p}_OpenLocked"]
        cai = states[f"{p}_cai"]

        vNa = v - params[f"{p}_vShiftNa"]
        vK  = v - params[f"{p}_vShiftK"]
        vT  = v + params[f"{p}_vShiftT"]

        alphaM = 0.32 * _vtrap(13.0 - vNa, 4.0)
        betaM  = 0.28 * _vtrap(vNa - 40.0, 5.0)
        alphaH = 0.128 * safe_exp((17.0 - vNa) / 18.0)
        betaH  = 4.0 / (safe_exp((40.0 - vNa) / 5.0) + 1.0)
        alphaN = 0.032 * _vtrap(15.0 - vK, 5.0)
        betaN  = 0.5   * safe_exp((10.0 - vK) / 40.0)

        T_Hinf = 1.0 / (1.0 + safe_exp((vT + 81.0) / 4.0))
        tauH   = (30.8 + (211.4 + safe_exp((vT + 113.2) / 5.0)) /
                  (1.0 + safe_exp((vT + 84.0) / 3.2))) / params[f"{p}_phiH"]

        tauS = 20.0 + 1000.0 / (safe_exp((v + 71.5) / 14.2) + safe_exp(-(v + 89.0) / 11.6))
        Hinf = 1.0 / (1.0 + safe_exp((v + 75.0) / 5.5))
        alphaOpen = Hinf / tauS
        betaOpen  = (1.0 - Hinf) / tauS

        Minf = 1.0 / (1.0 + safe_exp(-(vT + 57.0) / 6.2))
        ET   = (1000.0 * 8.31441 * (273.15 + 36.0) / (2.0 * 96846.0)) * jnp.log(2.0 / jnp.maximum(1e-12, cai))
        iCa  = params[f"{p}_gT"] * (Minf**2) * hT * (v - ET)
        A    = 10000.0 / (2.0 * 96489.0)
        drive = jnp.where(-A * iCa <= 0.0, 0.0, -A * iCa)
        new_cai = cai + dt * (drive + (params[f"{p}_Ca_inf"] - cai) / params[f"{p}_tauR"])

        k2, Cac, nca = params[f"{p}_k2"], params[f"{p}_Cac"], params[f"{p}_nca"]
        k4, PC, nexp = params[f"{p}_k4"], params[f"{p}_PC"],  params[f"{p}_nexp"]

        return {
            f"{p}_mNa": solve_gate_exponential(mNa, dt, alphaM, betaM),
            f"{p}_hNa": solve_gate_exponential(hNa, dt, alphaH, betaH),
            f"{p}_nK":  solve_gate_exponential(nK,  dt, alphaN, betaN),
            f"{p}_hT":  jnp.clip(hT  + dt * (T_Hinf - hT) / tauH, 0.0, 1.0),
            f"{p}_Open":       jnp.clip(Open       + dt * (alphaOpen * (1.0 - Open - OpenLocked) - betaOpen * Open), 0.0, 1.0),
            f"{p}_Pone":       jnp.clip(Pone       + dt * (k2 * (jnp.maximum(1e-12, cai) / Cac)**nca * (1.0 - Pone) - k2 * Pone), 0.0, 1.0),
            f"{p}_OpenLocked": jnp.clip(OpenLocked + dt * (k4 * (jnp.maximum(1e-12, Pone) / PC)**nexp * Open - k4 * OpenLocked), 0.0, 1.0),
            f"{p}_cai": jnp.maximum(1e-12, new_cai),
        }

    def compute_current(self, states, v, params):
        p = self._name
        mNa, hNa, nK = states[f"{p}_mNa"], states[f"{p}_hNa"], states[f"{p}_nK"]
        hT, Open, OpenLocked, cai = (states[f"{p}_hT"], states[f"{p}_Open"],
                                      states[f"{p}_OpenLocked"], states[f"{p}_cai"])
        vT   = v + params[f"{p}_vShiftT"]
        Minf = 1.0 / (1.0 + safe_exp(-(vT + 57.0) / 6.2))
        ET   = (1000.0 * 8.31441 * (273.15 + 36.0) / (2.0 * 96846.0)) * jnp.log(2.0 / jnp.maximum(1e-12, cai))
        iNa   = params[f"{p}_gNa"]   * (mNa**3) * hNa * (v - params[f"{p}_ENa"])
        iK    = params[f"{p}_gK"]    * (nK**4)         * (v - params[f"{p}_EK"])
        ileak = params[f"{p}_gLeak"] * (v - params[f"{p}_ELeak"])
        ikleak= params[f"{p}_gKLeak"]* (v - params[f"{p}_EKLeak"])
        iCa   = params[f"{p}_gT"]    * (Minf**2) * hT  * (v - ET)
        iH    = params[f"{p}_gH"]    * (Open + params[f"{p}_gInc"] * OpenLocked) * (v - params[f"{p}_EH"])
        return iNa + iK + ileak + ikleak + iCa + iH

class REChannel(Channel):
    """RE.mod — Reticular thalamic cell channels"""
    current_name = "i_REChannel"
    def __init__(self, name="RE"):
        self.current_is_in_mA_per_cm2 = True
        super().__init__(name)
        self.current_name = f"i_{self._name}"
        p = self._name
        self.channel_params = {
            f"{p}_gNa":    0.200,  f"{p}_ENa":    50.0,   f"{p}_vShiftNa": 55.0,
            f"{p}_gK":     0.020,  f"{p}_EK":    -100.0,  f"{p}_vShiftK":  55.0,
            f"{p}_gLeak":  0.00005,f"{p}_ELeak": -90.0,
            f"{p}_gKLeak": 0.0,    f"{p}_EKLeak":-95.0,
            f"{p}_gT":     0.003,  f"{p}_ET":     120.0,  f"{p}_vShiftT":   4.0,
            f"{p}_phiM":   6.81,   f"{p}_phiH":   3.73,
        }
        self.channel_states = {
            f"{p}_mNa": 0.00002, f"{p}_hNa": 0.8,
            f"{p}_nK":  0.00015, f"{p}_mT":  0.01, f"{p}_hT": 0.6,
        }

    def update_states(self, states, dt, v, params):
        p = self._name
        mNa, hNa, nK = states[f"{p}_mNa"], states[f"{p}_hNa"], states[f"{p}_nK"]
        mT, hT = states[f"{p}_mT"], states[f"{p}_hT"]
        vNa = v + params[f"{p}_vShiftNa"]
        vK  = v + params[f"{p}_vShiftK"]
        vT  = v + params[f"{p}_vShiftT"]
        alphaM = 0.32 * _vtrap(13.0 - vNa, 4.0)
        betaM  = 0.28 * _vtrap(vNa - 40.0, 5.0)
        alphaH = 0.128 * safe_exp((17.0 - vNa) / 18.0)
        betaH  = 4.0 / (safe_exp((40.0 - vNa) / 5.0) + 1.0)
        alphaN = 0.032 * _vtrap(15.0 - vK, 5.0)
        betaN  = 0.5   * safe_exp((10.0 - vK) / 40.0)
        Minf   = 1.0 / (1.0 + safe_exp(-(vT + 50.0) / 7.4))
        tauM   = (3.0 + 1.0 / (safe_exp((vT + 25.0) / 10.0) + safe_exp(-(vT + 100.0) / 15.0))) / params[f"{p}_phiM"]
        Hinf   = 1.0 / (1.0 + safe_exp((vT + 78.0) / 5.0))
        tauH   = (85.0 + 1.0 / (safe_exp((vT + 46.0) / 4.0) + safe_exp(-(vT + 405.0) / 50.0))) / params[f"{p}_phiH"]
        return {
            f"{p}_mNa": solve_gate_exponential(mNa, dt, alphaM, betaM),
            f"{p}_hNa": solve_gate_exponential(hNa, dt, alphaH, betaH),
            f"{p}_nK":  solve_gate_exponential(nK,  dt, alphaN, betaN),
            f"{p}_mT":  jnp.clip(mT + dt * (Minf - mT) / tauM, 0.0, 1.0),
            f"{p}_hT":  jnp.clip(hT + dt * (Hinf - hT) / tauH, 0.0, 1.0),
        }

    def compute_current(self, states, v, params):
        p = self._name
        mNa, hNa, nK = states[f"{p}_mNa"], states[f"{p}_hNa"], states[f"{p}_nK"]
        mT, hT = states[f"{p}_mT"], states[f"{p}_hT"]
        iNa    = params[f"{p}_gNa"]   * (mNa**3) * hNa * (v - params[f"{p}_ENa"])
        iK     = params[f"{p}_gK"]    * (nK**4)         * (v - params[f"{p}_EK"])
        iLeak  = params[f"{p}_gLeak"] * (v - params[f"{p}_ELeak"])
        iKLeak = params[f"{p}_gKLeak"]* (v - params[f"{p}_EKLeak"])
        iCa    = params[f"{p}_gT"]    * (mT**2) * hT   * (v - params[f"{p}_ET"])
        return iNa + iK + iLeak + iKLeak + iCa

class PYsoChannel(Channel):
    """PYso.mod — Pyramidal somatic compartment channels"""
    current_name = "i_PYsoChannel"
    def __init__(self, name="PYso", gKNa: float = 1.33e-3):
        self.current_is_in_mA_per_cm2 = True
        super().__init__(name)
        self.current_name = f"i_{self._name}"
        p = self._name
        self.channel_params = {
            f"{p}_gLeak":   0.0000667, f"{p}_ELeak":  -60.95,
            f"{p}_gNa":     0.050,     f"{p}_ENa":     55.0,  f"{p}_phi_Na": 4.0,
            f"{p}_gK":      0.0105,    f"{p}_EK":    -100.0,  f"{p}_phi_K":  4.0,
            f"{p}_gA":      0.001,     f"{p}_EA":    -100.0,  f"{p}_tauH":   15.0, f"{p}_phi_A": 1.0,
            f"{p}_gKS":     0.000576,  f"{p}_EKS":   -100.0,  f"{p}_phi_KS": 1.0,
            f"{p}_gKNa":    gKNa,      f"{p}_EKNa":  -100.0,
            f"{p}_mm":      1.0,
        }
        self.channel_states = {
            f"{p}_hNa":   0.7,
            f"{p}_nK":    0.05,
            f"{p}_hA":    0.1,
            f"{p}_mKS":   0.005,
        }
    def update_states(self, states, dt, v, params):
        p = self._name
        hNa, nK, hA, mKS = states[f"{p}_hNa"], states[f"{p}_nK"], states[f"{p}_hA"], states[f"{p}_mKS"]

        alphaH_Na = 0.07 * safe_exp(-(v + 50.0) / 10.0)
        betaH_Na  = 1.0  / (1.0 + safe_exp(-(v + 20.0) / 10.0))
        alphaM_K  = 0.01 * _vtrap_neuron(v + 34.0, 10.0)
        betaM_K   = 0.125* safe_exp(-(v + 44.0) / 25.0)
        Hinf_A    = 1.0  / (1.0 + safe_exp((v + 80.0) / 6.0))
        Minf_KS   = 1.0  / (1.0 + safe_exp(-(v + 34.0) / 6.5))
        tauM_KS   = 8.0  / (safe_exp(-(v + 55.0) / 30.0) + safe_exp((v + 55.0) / 30.0))

        return {
            f"{p}_hNa":   solve_gate_exponential(hNa, dt, params[f"{p}_phi_Na"] * alphaH_Na, params[f"{p}_phi_Na"] * betaH_Na),
            f"{p}_nK":    solve_gate_exponential(nK,  dt, params[f"{p}_phi_K"]  * alphaM_K,  params[f"{p}_phi_K"]  * betaM_K),
            f"{p}_hA":    jnp.clip(hA   + dt * params[f"{p}_phi_A"]  * (Hinf_A  - hA)  / params[f"{p}_tauH"], 0.0, 1.0),
            f"{p}_mKS":   jnp.clip(mKS  + dt * params[f"{p}_phi_KS"] * (Minf_KS - mKS) / tauM_KS, 0.0, 1.0),
        }

    def compute_current(self, states, v, params):
        p = self._name
        hNa, nK, hA, mKS = (states[f"{p}_hNa"], states[f"{p}_nK"],
                                       states[f"{p}_hA"],  states[f"{p}_mKS"])
        alphaM_Na = 0.1  * _vtrap_neuron(v + 33.0, 10.0)
        betaM_Na  = 4.0  * safe_exp(-(v + 53.7) / 12.0)
        Minf_Na   = alphaM_Na / (alphaM_Na + betaM_Na)
        Minf_A    = 1.0  / (1.0 + safe_exp(-(v + 50.0) / 20.0))
        iLeak = params[f"{p}_gLeak"] * (v - params[f"{p}_ELeak"])
        iNa   = params[f"{p}_gNa"]   * (Minf_Na**3) * hNa * (v - params[f"{p}_ENa"])
        iK    = params[f"{p}_gK"]    * (nK**4)             * (v - params[f"{p}_EK"])
        iA    = params[f"{p}_gA"]    * (Minf_A**3)  * hA  * (v - params[f"{p}_EA"])
        iKS   = params[f"{p}_gKS"]   * (mKS**3)            * (v - params[f"{p}_EKS"])
        return iLeak + iNa + iK + iA + iKS

class PYdrChannel(Channel):
    """PYdr.mod — Pyramidal dendritic compartment channels"""
    current_name = "i_PYdrChannel"
    def __init__(self, name="PYdr"):
        self.current_is_in_mA_per_cm2 = True
        super().__init__(name)
        self.current_name = f"i_{self._name}"
        p = self._name
        self.channel_params = {
            f"{p}_gLeak":   0.000005,  f"{p}_ELeak":  -60.95,
            f"{p}_gNaP":    0.0000686, f"{p}_ENaP":    55.0,
            f"{p}_gAR":     0.0000257, f"{p}_EAR":   -100.0,
            f"{p}_gKCa":    0.00057,   f"{p}_EKCa":  -100.0, f"{p}_KD": 30.0,
            f"{p}_gHVA":    0.00043,   f"{p}_EHVA":   120.0,
            f"{p}_tauCa":   150.0,     f"{p}_alphaCa":5000.0,
            f"{p}_areaDR":  0.00035,
        }
        self.channel_states = {f"{p}_CaBuffer": 0.001}

    def update_states(self, states, dt, v, params):
        p = self._name
        CaBuffer = states[f"{p}_CaBuffer"]
        Minf_HVA = 1.0 / (1.0 + safe_exp(-(v + 20.0) / 9.0))
        iHVA = params[f"{p}_gHVA"] * (Minf_HVA**2) * (v - params[f"{p}_EHVA"])
        d_Ca = (-params[f"{p}_alphaCa"] * params[f"{p}_areaDR"] * iHVA
                - CaBuffer / params[f"{p}_tauCa"])
        return {f"{p}_CaBuffer": jnp.maximum(1e-12, CaBuffer + dt * d_Ca)}

    def compute_current(self, states, v, params):
        p = self._name
        CaBuffer = states[f"{p}_CaBuffer"]
        Minf_NaP = 1.0 / (1.0 + safe_exp(-(v + 55.7) / 7.7))
        Hinf_AR  = 1.0 / (1.0 + safe_exp((v + 75.0)  / 4.0))
        Minf_HVA = 1.0 / (1.0 + safe_exp(-(v + 20.0) / 9.0))
        iLeak = params[f"{p}_gLeak"] * (v - params[f"{p}_ELeak"])
        iNaP  = params[f"{p}_gNaP"]  * (Minf_NaP**3)              * (v - params[f"{p}_ENaP"])
        iAR   = params[f"{p}_gAR"]   * Hinf_AR                     * (v - params[f"{p}_EAR"])
        iKCa  = params[f"{p}_gKCa"]  * (jnp.maximum(1e-12, CaBuffer) / (jnp.maximum(1e-12, CaBuffer) + params[f"{p}_KD"])) * (v - params[f"{p}_EKCa"])
        iHVA  = params[f"{p}_gHVA"]  * (Minf_HVA**2)              * (v - params[f"{p}_EHVA"])
        return iLeak + iNaP + iAR + iKCa + iHVA


# ----------------------------------------------------------------------------
# Cell Class Definitions (linking compartments and branches)
# ----------------------------------------------------------------------------
def _compute_Ra_from_G(gid: int, seed: int) -> float:
    """
    Compute axial resistance Ra (Ohm*cm) to achieve a target somatic-dendritic coupling conductance.
    Draws G_target from a normal distribution seeded with Random123-style Philox generator.
    """
    seq = np.random.SeedSequence((gid, 5, seed))
    rng = np.random.Generator(np.random.Philox(seq))
    G_target_uS = rng.normal(1.75, 0.1)
    G_target_uS = max(G_target_uS, 0.1)

    L_soma = 69.1;  r_soma = L_soma / 2.0
    L_dend = 105.5; r_dend = L_dend / 2.0

    term_soma = L_soma / (r_soma ** 2)
    term_dend = L_dend / (r_dend ** 2)

    R_total_MOhm = 1.0 / G_target_uS
    Ra = R_total_MOhm * 2.0 * math.pi * 100.0 / (term_soma + term_dend)
    return Ra

class PYCell(Cell):
    """
    Two-compartment Pyramidal neuron model.
    branch(0) = soma (contains PYsoChannel)
    branch(1) = dendrite (contains PYdrChannel)
    """
    def __init__(self, gid: int = 0, seed: int = 101, gKNa: float = 1.33e-3):
        soma_comp = Compartment()
        dend_comp = Compartment()
        soma_branch = Branch([soma_comp])
        dend_branch = Branch([dend_comp])

        soma_branch.set("length", 69.1)
        soma_branch.set("radius", 69.1 / 2.0)
        dend_branch.set("length", 105.5)
        dend_branch.set("radius", 105.5 / 2.0)

        super().__init__([soma_branch, dend_branch], parents=[-1, 0])
        self.soma = self.branch(0)
        self.dend = self.branch(1)

        self.soma.insert(PYsoChannel(gKNa=gKNa))
        self.dend.insert(PYdrChannel())

        Ra = _compute_Ra_from_G(gid, seed)
        self.set("axial_resistivity", Ra)
        self.set("capacitance", 1.0)
        self.set("v", -68.0)

class INCell(Cell):
    """Inhibitory cortical interneuron — single soma compartment."""
    def __init__(self):
        comp = Compartment()
        branch = Branch([comp])
        branch.set("length", 80.0)
        branch.set("radius", 40.0)

        super().__init__([branch], parents=[-1])
        self.insert(INChannel())
        self.set("axial_resistivity", 100.0)
        self.set("capacitance", 1.0)
        self.set("v", -68.0)

class TCCell(Cell):
    """Thalamocortical relay cell — single soma compartment."""
    _L = math.sqrt(2.9e4 / math.pi)  # ~96.08 um
    def __init__(self, gH: float = 0.005e-3, gKLeak: float = 0.0172e-3):
        comp = Compartment()
        branch = Branch([comp])
        branch.set("length", self._L)
        branch.set("radius", self._L / 2.0)

        super().__init__([branch], parents=[-1])
        self.insert(TCChannel())
        self.set("TC_gH", gH)
        self.set("TC_gKLeak", gKLeak)
        self.set("axial_resistivity", 100.0)
        self.set("capacitance", 1.0)
        self.set("v", -68.0)

class RECell(Cell):
    """Reticular thalamic cell — single soma compartment."""
    _L = math.sqrt(1.43e4 / math.pi)  # ~67.47 um
    def __init__(self):
        comp = Compartment()
        branch = Branch([comp])
        branch.set("length", self._L)
        branch.set("radius", self._L / 2.0)

        super().__init__([branch], parents=[-1])
        self.insert(REChannel())
        self.set("axial_resistivity", 100.0)
        self.set("capacitance", 1.0)
        self.set("v", -68.0)

# Instantiate representative cells to inspect structure
py_cell = PYCell(gid=0, seed=config.randSeed, gKNa=config.current_state_params['gKNa'])
in_cell = INCell()
tc_cell = TCCell(gH=config.current_state_params['gH'], gKLeak=config.current_state_params['gKLeak'])
re_cell = RECell()

print("Representative cells built successfully:")
print(f"  PY Cell: {len(list(py_cell.branches))} branches (Soma, Dendrite)")
print(f"  IN Cell: {len(list(in_cell.branches))} branches (Soma)")
print(f"  TC Cell: {len(list(tc_cell.branches))} branches (Soma)")
print(f"  RE Cell: {len(list(re_cell.branches))} branches (Soma)")

# %% [markdown]
# ## Cell 5: Intracortical Synapses (AMPAD, NMDAD, GABAAD)
# 
# Cortical synapses are wired using spatial ring topology. 
# In Jaxley, custom synapses are implemented as child classes of `Synapse` with parameterized equations.
# 
# ### Short-Term Plasticity (STP)
# - Synapses like `AMPADSynapse` and `GAABADSynapse` incorporate variables tracking synaptic depression (`res` or recovery state).
# - Synaptic conductances ($g_S$) are scaled by somatic/dendritic surface areas and normalizing factors to convert densities (S/cm²) to absolute point-process conductances (µS).
# - A continuous sigmoid `_spike_sigmoid` is used to detect pre-synaptic action potentials and drive usage-dependent depression.

# %%
def _spike_sigmoid(v_pre, threshold=-25.0, k=0.2):
    return 1.0 / (1.0 + safe_exp(-(v_pre - threshold) / k))

class AMPADSynapse(Synapse):
    """Depressing AMPA — cortical connections PY->PY, PY->IN (AMPAD.mod)"""
    def __init__(self, name="AMPAD"):
        super().__init__(name)
        p = self._name
        self.synapse_params = {
            f"{p}_gS":          0.0,
            f"{p}_e_syn":       0.0,
            f"{p}_alpha":       3.48,  # /ms
            f"{p}_tau":         2.0,   # ms
            f"{p}_deprFactor":  0.9,
            f"{p}_tauRes":    400.0,   # ms
        }
        self.synapse_states = {
            f"{p}_s": 0.0,
            f"{p}_res": 0.9,
            f"{p}_v_pre_prev": -70.0,
        }

    def update_states(self, states, dt, v_pre, v_post, params):
        p = self._name
        s, res = states[f"{p}_s"], states[f"{p}_res"]
        v_pre_prev = states[f"{p}_v_pre_prev"]
        
        # Activation (AMPAD.mod Eq. 1): alpha/(1+exp(-(v_pre-20)/2))
        act = params[f"{p}_alpha"] / (1.0 + safe_exp(-(v_pre - 20.0) / 2.0))
        new_s = s + dt * (act - s / params[f"{p}_tau"])
        
        # Detect threshold crossing (-25 mV)
        spike_occurred = (v_pre >= -25.0) & (v_pre_prev < -25.0)
        
        # Recovery and depression
        rec = (1.0 - res) / params[f"{p}_tauRes"]
        new_res = jnp.where(
            spike_occurred,
            res * params[f"{p}_deprFactor"],
            res + dt * rec
        )
        
        return {
            f"{p}_s": new_s,
            f"{p}_res": jnp.clip(new_res, 0.0, 1.0),
            f"{p}_v_pre_prev": v_pre,
        }

    def compute_current(self, states, v_pre, v_post, params):
        p = self._name
        return params[f"{p}_gS"] * states[f"{p}_res"] * states[f"{p}_s"] * (v_post - params[f"{p}_e_syn"])

class NMDADSynapse(Synapse):
    """Depressing NMDA — cortical connections (NMDAD.mod)"""
    def __init__(self, name="NMDAD"):
        super().__init__(name)
        p = self._name
        self.synapse_params = {
            f"{p}_gS":          0.0,
            f"{p}_e_syn":       0.0,
            f"{p}_alphaS":      0.5,   # /ms
            f"{p}_tauS":      100.0,   # ms
            f"{p}_alphaX":      3.48,  # /ms
            f"{p}_tauX":        2.0,   # ms
            f"{p}_deprFactor":  0.9,
            f"{p}_tauRes":    400.0,
        }
        self.synapse_states = {
            f"{p}_s": 0.0,
            f"{p}_x": 0.0,
            f"{p}_res": 0.9,
            f"{p}_v_pre_prev": -70.0,
        }

    def update_states(self, states, dt, v_pre, v_post, params):
        p = self._name
        s, x, res = states[f"{p}_s"], states[f"{p}_x"], states[f"{p}_res"]
        v_pre_prev = states[f"{p}_v_pre_prev"]
        
        actX  = params[f"{p}_alphaX"] / (1.0 + safe_exp(-(v_pre - 20.0) / 2.0))
        new_x = x + dt * (actX - x / params[f"{p}_tauX"])
        new_s = s + dt * (params[f"{p}_alphaS"] * new_x * (1.0 - s) - s / params[f"{p}_tauS"])
        
        # Detect threshold crossing (-25 mV)
        spike_occurred = (v_pre >= -25.0) & (v_pre_prev < -25.0)
        
        # Recovery and depression
        rec   = (1.0 - res) / params[f"{p}_tauRes"]
        new_res = jnp.where(
            spike_occurred,
            res * params[f"{p}_deprFactor"],
            res + dt * rec
        )
        
        return {
            f"{p}_s": new_s,
            f"{p}_x": new_x,
            f"{p}_res": jnp.clip(new_res, 0.0, 1.0),
            f"{p}_v_pre_prev": v_pre,
        }

    def compute_current(self, states, v_pre, v_post, params):
        p = self._name
        return params[f"{p}_gS"] * states[f"{p}_res"] * states[f"{p}_s"] * (v_post - params[f"{p}_e_syn"])

class GAABADSynapse(Synapse):
    """Depressing GABAA — cortical IN→PY, IN→IN (GABAAD.mod)"""
    def __init__(self, name="GABAAD"):
        super().__init__(name)
        p = self._name
        self.synapse_params = {
            f"{p}_gS":           0.0,
            f"{p}_e_syn":      -70.0,
            f"{p}_alpha":        1.0,  # /ms
            f"{p}_tau":          5.0,  # ms
            f"{p}_propoCondMult":1.0,
            f"{p}_propoTauMult": 1.0,
            f"{p}_deprFactor":   0.9,
            f"{p}_tauRes":     400.0,
        }
        self.synapse_states = {
            f"{p}_s": 0.0,
            f"{p}_res": 0.9,
            f"{p}_v_pre_prev": -70.0,
        }

    def update_states(self, states, dt, v_pre, v_post, params):
        p = self._name
        s, res = states[f"{p}_s"], states[f"{p}_res"]
        v_pre_prev = states[f"{p}_v_pre_prev"]
        
        act   = params[f"{p}_alpha"] / (1.0 + safe_exp(-(v_pre - 20.0) / 2.0))
        tau_eff = params[f"{p}_tau"] * params[f"{p}_propoTauMult"]
        new_s = s + dt * (act - s / tau_eff)
        
        # Detect threshold crossing (-25 mV)
        spike_occurred = (v_pre >= -25.0) & (v_pre_prev < -25.0)
        
        # Recovery and depression
        rec   = (1.0 - res) / params[f"{p}_tauRes"]
        new_res = jnp.where(
            spike_occurred,
            res * params[f"{p}_deprFactor"],
            res + dt * rec
        )
        
        return {
            f"{p}_s": new_s,
            f"{p}_res": jnp.clip(new_res, 0.0, 1.0),
            f"{p}_v_pre_prev": v_pre,
        }

    def compute_current(self, states, v_pre, v_post, params):
        p = self._name
        return (params[f"{p}_gS"] * params[f"{p}_propoCondMult"]
                * states[f"{p}_res"] * states[f"{p}_s"] * (v_post - params[f"{p}_e_syn"]))

# Inspect AMPAD synapse structure
ampad = AMPADSynapse()
print("AMPAD parameters:", list(ampad.synapse_params.keys()))
print("AMPAD states:", list(ampad.synapse_states.keys()))

# %% [markdown]
# ## Cell 6: Thalamic Synapses (AMPA, GABAA, GABAB) and IKNa Adaptation
# 
# Thalamic cells (TC and RE) connect all-to-all. We define non-depressing thalamic synapses and the custom dendritic-somatic `IKNa` adaptation synapse.
# 
# > [!NOTE]
# > GABAB is a slow, metabotropic receptor modeled with G-protein binding kinetics.
# > Propofol increases the conductance and decay time constants of GABAA receptors.

# %%
class AMPASynapse(Synapse):
    """Non-depressing AMPA — for thalamic connections (TC→RE, RE→RE, PY->RE, PY->TC)"""
    def __init__(self, name="AMPA"):
        super().__init__(name)
        p = self._name
        self.synapse_params = {
            f"{p}_gS":        0.0,
            f"{p}_e_syn":     1.0,   # EAMPA = 1.0 mV in NEURON AMPA.mod
            f"{p}_alpha":     5.0,   # /ms
            f"{p}_tau":       2.0,   # ms
        }
        self.synapse_states = {f"{p}_s": 0.0}

    def update_states(self, states, dt, v_pre, v_post, params):
        p = self._name
        s = states[f"{p}_s"]
        act = params[f"{p}_alpha"] * (1.0 + jnp.tanh(v_pre / 4.0)) * (1.0 - s) - s / params[f"{p}_tau"]
        return {f"{p}_s": s + dt * act}

    def compute_current(self, states, v_pre, v_post, params):
        p = self._name
        return params[f"{p}_gS"] * states[f"{p}_s"] * (v_post - params[f"{p}_e_syn"])

class GABAASynapse(Synapse):
    """Non-depressing GABAA — thalamic RE→RE, RE→TC (GABAA.mod)"""
    def __init__(self, name="GABAA"):
        super().__init__(name)
        p = self._name
        self.synapse_params = {
            f"{p}_gS":           0.0,
            f"{p}_e_syn":      -80.0,
            f"{p}_alpha":        2.0,
            f"{p}_tau":          5.0,
            f"{p}_propoCondMult":1.0,
            f"{p}_propoTauMult": 1.0,
        }
        self.synapse_states = {f"{p}_s": 0.0}

    def update_states(self, states, dt, v_pre, v_post, params):
        p = self._name
        s = states[f"{p}_s"]
        act     = params[f"{p}_alpha"] * (1.0 + jnp.tanh(v_pre / 4.0)) * (1.0 - s)
        tau_eff = params[f"{p}_tau"] * params[f"{p}_propoTauMult"]
        return {f"{p}_s": s + dt * (act - s / tau_eff)}

    def compute_current(self, states, v_pre, v_post, params):
        p = self._name
        return (params[f"{p}_gS"] * params[f"{p}_propoCondMult"]
                * states[f"{p}_s"] * (v_post - params[f"{p}_e_syn"]))

class GABABSynapse(Synapse):
    """GABAB — slow metabotropic synapse for RE→TC (GABAB.mod)"""
    def __init__(self, name="GABAB"):
        super().__init__(name)
        p = self._name
        self.synapse_params = {
            f"{p}_gS":    0.0,
            f"{p}_e_syn":-95.0,
            f"{p}_K1":    0.5,    # /ms
            f"{p}_K2":    0.0012, # /ms
            f"{p}_K3":    0.18,   # /ms
            f"{p}_K4":    0.034,  # /ms
        }
        self.synapse_states = {f"{p}_r": 0.0, f"{p}_s": 0.0}

    def update_states(self, states, dt, v_pre, v_post, params):
        p = self._name
        r, s = states[f"{p}_r"], states[f"{p}_s"]
        Tmax = 2.0 * (1.0 + jnp.tanh(v_pre / 4.0))
        new_r = r + dt * (params[f"{p}_K1"] * Tmax * (1.0 - r) - params[f"{p}_K2"] * r)
        new_s = s + dt * (params[f"{p}_K3"] * new_r - params[f"{p}_K4"] * s)
        return {f"{p}_r": new_r, f"{p}_s": new_s}

    def compute_current(self, states, v_pre, v_post, params):
        p = self._name
        s = states[f"{p}_s"]
        return params[f"{p}_gS"] * (s**4 / (s**4 + 100.0)) * (v_post - params[f"{p}_e_syn"])

class IKNaSynapse(Synapse):
    """
    Sodium-activated Potassium current (IKNa) for Pyramidal cells.
    Connected from Dendrite (pre) to Soma (post) to access both voltages.
    It tracks somatic Na (from somatic I_Na) and dendritic Na (from dendritic I_NaP)
    to compute intracellular sodium concNa, updating potassium conductance.
    """
    def __init__(self, name="IKNa"):
        super().__init__(name)
        p = self._name
        self.synapse_params = {
            f"{p}_gS":          0.0,
            f"{p}_e_syn":     -100.0,   # EKNa
            f"{p}_alphaNa":   10000.0,
            f"{p}_RPump":       0.018,
            f"{p}_eqNa":        9.5,
            f"{p}_mm":          1.0,
            f"{p}_phi_Na":      4.0,
            f"{p}_gNa_soma":    0.050,
            f"{p}_ENa_soma":    55.0,
            f"{p}_gNaP_dend":   0.0000686,
            f"{p}_ENaP_dend":   55.0,
            f"{p}_area_soma":   0.00015,
            f"{p}_area_dend":   0.00035,
        }
        self.synapse_states = {
            f"{p}_concNa": 12.0,
            f"{p}_hNa":    0.7,
        }

    def update_states(self, states, dt, v_pre, v_post, params):
        p = self._name
        concNa, hNa = states[f"{p}_concNa"], states[f"{p}_hNa"]
        
        # Somatic Na (using v_post)
        v_soma = v_post
        alphaM_Na = 0.1 * _vtrap_neuron(v_soma + 33.0, 10.0)
        betaM_Na  = 4.0 * safe_exp(-(v_soma + 53.7) / 12.0)
        Minf_Na   = alphaM_Na / (alphaM_Na + betaM_Na)
        alphaH_Na = 0.07 * safe_exp(-(v_soma + 50.0) / 10.0)
        betaH_Na  = 1.0  / (1.0 + safe_exp(-(v_soma + 20.0) / 10.0))
        iNa_soma = params[f"{p}_gNa_soma"] * (Minf_Na**3) * hNa * (v_soma - params[f"{p}_ENa_soma"])
        
        # Dendritic NaP (using v_pre)
        v_dend = v_pre
        Minf_NaP = 1.0 / (1.0 + safe_exp(-(v_dend + 55.7) / 7.7))
        iNaP_dend = params[f"{p}_gNaP_dend"] * (Minf_NaP**3) * (v_dend - params[f"{p}_ENaP_dend"])
        
        # Na concentration dynamics
        mm, eqNa = params[f"{p}_mm"], params[f"{p}_eqNa"]
        area_soma, area_dend = params[f"{p}_area_soma"], params[f"{p}_area_dend"]
        alphaNa, RPump = params[f"{p}_alphaNa"], params[f"{p}_RPump"]
        
        eqPump = (eqNa**3) / (eqNa**3 + (15.0 * mm)**3)
        pump   = (concNa**3) / (concNa**3 + (15.0 * mm)**3)
        d_concNa = -alphaNa * (area_soma * iNa_soma + area_dend * iNaP_dend) - RPump * (pump - eqPump)
        
        return {
            f"{p}_hNa": solve_gate_exponential(hNa, dt, params[f"{p}_phi_Na"] * alphaH_Na, params[f"{p}_phi_Na"] * betaH_Na),
            f"{p}_concNa": jnp.maximum(1e-9, concNa + dt * d_concNa),
        }

    def compute_current(self, states, v_pre, v_post, params):
        p = self._name
        concNa = states[f"{p}_concNa"]
        mm = params[f"{p}_mm"]
        cond = (0.37 / (1.0 + (38.7 * mm / jnp.maximum(1e-9, concNa))**3.5))
        return params[f"{p}_gS"] * cond * (v_post - params[f"{p}_e_syn"])

gabab = GABABSynapse()
print("GABAB parameters:", list(gabab.synapse_params.keys()))

# %% [markdown]
# ## Cell 7: Thalamocortical Projections and Network Assembly
# 
# Long-range projections connect the cortex and thalamus using ring topology.
# In Jaxley, connection wiring is vectorized using our custom `batch_connect` function.
# 
# `batch_connect` maps connectivity matrices into flat global indexing, appending synapses in a single vectorized step for maximum execution speed.

# %%
def _cell_area_cm2(cell_obj):
    r_um = float(cell_obj.branch(0).nodes["radius"].iloc[0])
    L_um = float(cell_obj.branch(0).nodes["length"].iloc[0])
    area_um2 = 2 * math.pi * r_um * L_um
    return area_um2 * 1e-8

def _dend_area_cm2(py_cell):
    r_um = float(py_cell.branch(1).nodes["radius"].iloc[0])
    L_um = float(py_cell.branch(1).nodes["length"].iloc[0])
    return 2 * math.pi * r_um * L_um * 1e-8

def _gS(g_Scm2, area_cm2, norm_factor=1.0):
    return g_Scm2 * area_cm2 * 1e6 / norm_factor

def _normalizing_factor(radius, n_pre, n_post, remove_recurrent):
    val = (2 * radius + (1 - int(remove_recurrent))) / (n_post / n_pre)
    return float(np.clip(val, 0, n_pre))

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
    key = nodes_df["global_cell_index"].to_numpy() * 1000 + nodes_df["local_branch_index"].to_numpy() * 10 + nodes_df["local_comp_index"].to_numpy()
    lookup = {k: idx for idx, k in enumerate(key)}
    
    pre_keys = pre_gids * 1000 + pre_branch * 10 + 0
    post_keys = post_gids * 1000 + post_branch * 10 + 0
    
    pre_indices = [lookup[k] for k in pre_keys]
    post_indices = [lookup[k] for k in post_keys]
    
    pre_rows = nodes_df.iloc[pre_indices]
    post_rows = nodes_df.iloc[post_indices]
    
    net._append_multiple_synapses(pre_rows, post_rows, synapse_type)

def build_network():
    params = config.current_state_params
    Npy, Ninh, Ntc, Nre = config.Npy, config.Ninh, config.Ntc, config.Nre
    Radius = 10

    print("Building cells...")
    py_cells = [PYCell(gid=i, seed=config.randSeed, gKNa=params['gKNa']) for i in range(Npy)]
    in_cells = [INCell() for _ in range(Ninh)]

    if params['include_thalamus']:
        tc_cells = [TCCell(gH=params['gH'], gKLeak=params['gKLeak']) for _ in range(Ntc)]
        re_cells = [RECell() for _ in range(Nre)]
        cells = py_cells + in_cells + tc_cells + re_cells
    else:
        tc_cells, re_cells = [], []
        cells = py_cells + in_cells

    py_gids = list(range(Npy))
    in_gids = list(range(Npy, Npy + Ninh))
    tc_gids = list(range(Npy + Ninh, Npy + Ninh + Ntc))
    re_gids = list(range(Npy + Ninh + Ntc, Npy + Ninh + Ntc + Nre))

    net = Network(cells)
    print(f"  Created {len(cells)} cells.")

    py_soma_area = _cell_area_cm2(py_cells[0])
    py_dend_area = _dend_area_cm2(py_cells[0])
    in_area      = _cell_area_cm2(in_cells[0])

    print("Building cortical connections...")
    remove = True

    # 1. PY → PY AMPAD (onto dendrite branch 1)
    conn1 = netcon_nearest_neighbors(2 * Radius, Npy, Npy, remove)
    nf1   = _normalizing_factor(Radius, Npy, Npy, remove)
    gS1   = _gS(params['gAMPA_PY_PY'], py_dend_area, nf1)
    syn1 = AMPADSynapse()
    syn1.synapse_params["AMPAD_gS"]          = gS1
    syn1.synapse_params["AMPAD_deprFactor"]   = config.deprFactor
    syn1.synapse_params["AMPAD_tauRes"]       = config.tauRes
    batch_connect(net, conn1, syn1, py_gids, py_gids, pre_branch=0, post_branch=1)

    # 2. PY → PY NMDAD (onto dendrite branch 1)
    conn2 = netcon_nearest_neighbors(2 * Radius, Npy, Npy, remove)
    gS2   = _gS(params['gNMDA_PY_PY'], py_dend_area, nf1)
    syn2 = NMDADSynapse()
    syn2.synapse_params["NMDAD_gS"]          = gS2
    syn2.synapse_params["NMDAD_deprFactor"]   = config.deprFactor
    syn2.synapse_params["NMDAD_tauRes"]       = config.tauRes
    batch_connect(net, conn2, syn2, py_gids, py_gids, pre_branch=0, post_branch=1)

    remove = False

    # 3. PY → IN AMPAD (onto soma branch 0)
    conn3 = netcon_nearest_neighbors(2 * Radius, Npy, Ninh, remove)
    nf3   = _normalizing_factor(Radius, Npy, Ninh, remove)
    gS3   = _gS(params['gAMPA_PY_IN'], in_area, nf3)
    syn3 = AMPADSynapse()
    syn3.synapse_params["AMPAD_gS"]          = gS3
    syn3.synapse_params["AMPAD_deprFactor"]   = config.deprFactor
    syn3.synapse_params["AMPAD_tauRes"]       = config.tauRes
    batch_connect(net, conn3, syn3, py_gids, in_gids, pre_branch=0, post_branch=0)

    # 4. PY → IN NMDAD
    conn4 = netcon_nearest_neighbors(2 * Radius, Npy, Ninh, remove)
    gS4   = _gS(params['gNMDA_PY_IN'], in_area, nf3)
    syn4 = NMDADSynapse()
    syn4.synapse_params["NMDAD_gS"]          = gS4
    syn4.synapse_params["NMDAD_deprFactor"]   = config.deprFactor
    syn4.synapse_params["NMDAD_tauRes"]       = config.tauRes
    batch_connect(net, conn4, syn4, py_gids, in_gids, pre_branch=0, post_branch=0)

    # 5. IN → PY GABAAD (onto soma)
    conn5 = netcon_nearest_neighbors(2 * Radius, Ninh, Npy, remove)
    nf5   = _normalizing_factor(Radius, Ninh, Npy, remove)
    gS5   = _gS(params['gGABAA_IN_PY'], py_soma_area, nf5)
    syn5 = GAABADSynapse()
    syn5.synapse_params["GABAAD_gS"]           = gS5
    syn5.synapse_params["GABAAD_e_syn"]         = -70.0
    syn5.synapse_params["GABAAD_propoCondMult"] = float(params['propoCondMult'])
    syn5.synapse_params["GABAAD_propoTauMult"]  = float(params['propoTauMult'])
    syn5.synapse_params["GABAAD_deprFactor"]    = config.deprFactor
    syn5.synapse_params["GABAAD_tauRes"]        = config.tauRes
    batch_connect(net, conn5, syn5, in_gids, py_gids, pre_branch=0, post_branch=0)

    # 6. IN → IN GABAAD
    remove_ii = True
    conn6 = netcon_nearest_neighbors(2 * Radius, Ninh, Ninh, remove_ii)
    nf6   = _normalizing_factor(Radius, Ninh, Ninh, remove_ii)
    gS6   = _gS(0.000825e-3, in_area, nf6)
    syn6 = GAABADSynapse()
    syn6.synapse_params["GABAAD_gS"]           = gS6
    syn6.synapse_params["GABAAD_e_syn"]         = -70.0
    syn6.synapse_params["GABAAD_propoCondMult"] = float(params['propoCondMult'])
    syn6.synapse_params["GABAAD_propoTauMult"]  = float(params['propoTauMult'])
    syn6.synapse_params["GABAAD_deprFactor"]    = config.deprFactor
    syn6.synapse_params["GABAAD_tauRes"]        = config.tauRes
    batch_connect(net, conn6, syn6, in_gids, in_gids, pre_branch=0, post_branch=0)

    if params['include_thalamus']:
        print("Building thalamic connections...")
        tc_area = _cell_area_cm2(tc_cells[0])
        re_area = _cell_area_cm2(re_cells[0])

        # 7. TC → RE AMPA (all-to-all)
        gS7 = _gS(0.4e-3, re_area, float(Ntc))
        conn7 = np.ones((Ntc, Nre), dtype=bool)
        syn7 = AMPASynapse()
        syn7.synapse_params["AMPA_gS"]    = gS7
        syn7.synapse_params["AMPA_e_syn"] = 1.0
        syn7.synapse_params["AMPA_alpha"] = 5.0
        syn7.synapse_params["AMPA_tau"]   = 2.0
        batch_connect(net, conn7, syn7, tc_gids, re_gids, pre_branch=0, post_branch=0)

        # 8. RE → RE GABAA
        gS8 = _gS(0.1e-3, re_area, float(Nre))
        conn8 = np.ones((Nre, Nre), dtype=bool)
        syn8 = GABAASynapse()
        syn8.synapse_params["GABAA_gS"]           = gS8
        syn8.synapse_params["GABAA_e_syn"]         = -80.0
        syn8.synapse_params["GABAA_alpha"]         = 2.0
        syn8.synapse_params["GABAA_propoCondMult"] = float(params['propoCondMult'])
        syn8.synapse_params["GABAA_propoTauMult"]  = float(params['propoTauMult'])
        batch_connect(net, conn8, syn8, re_gids, re_gids, pre_branch=0, post_branch=0)

        # 9. RE → TC GABAA
        gS9 = _gS(0.1e-3, tc_area, float(Nre))
        conn9 = np.ones((Nre, Ntc), dtype=bool)
        syn9 = GABAASynapse()
        syn9.synapse_params["GABAA_gS"]           = gS9
        syn9.synapse_params["GABAA_e_syn"]         = -80.0
        syn9.synapse_params["GABAA_alpha"]         = 2.0
        syn9.synapse_params["GABAA_propoCondMult"] = float(params['propoCondMult'])
        syn9.synapse_params["GABAA_propoTauMult"]  = float(params['propoTauMult'])
        batch_connect(net, conn9, syn9, re_gids, tc_gids, pre_branch=0, post_branch=0)

        # 10. RE → TC GABAB
        gS10 = _gS(0.001e-3, tc_area, float(Nre))
        conn10 = np.ones((Nre, Ntc), dtype=bool)
        syn10 = GABABSynapse()
        syn10.synapse_params["GABAB_gS"]    = gS10
        syn10.synapse_params["GABAB_e_syn"] = -95.0
        batch_connect(net, conn10, syn10, re_gids, tc_gids, pre_branch=0, post_branch=0)

        # 11. PY Dendrite -> PY Soma self-connection for IKNa
        print("Connecting PY Dendrite -> PY Soma for IKNa...")
        conn_ikna = np.eye(Npy, dtype=bool)
        syn_ikna = IKNaSynapse()
        gS_ikna = _gS(params['gKNa'], py_soma_area, 1.0)
        syn_ikna.synapse_params["IKNa_gS"] = gS_ikna
        syn_ikna.synapse_params["IKNa_gNa_soma"] = 0.050
        syn_ikna.synapse_params["IKNa_gNaP_dend"] = 0.0000686
        syn_ikna.synapse_params["IKNa_area_soma"] = py_soma_area
        syn_ikna.synapse_params["IKNa_area_dend"] = py_dend_area
        batch_connect(net, conn_ikna, syn_ikna, py_gids, py_gids, pre_branch=1, post_branch=0)

    if params['include_thalamocortical_connections']:
        print("Building thalamocortical connections...")
        tc_area = _cell_area_cm2(tc_cells[0])
        re_area = _cell_area_cm2(re_cells[0])
        remove_tc = False

        # 11. TC → PY AMPA (onto dendrite branch 1)
        conn11 = netcon_nearest_neighbors(2 * Radius, Ntc, Npy, remove_tc)
        nf11   = float(np.clip((2*Radius + 1) / (Npy / Ntc), 0, Ntc))
        gS11   = _gS(params['gAMPA_TC_PY'], py_dend_area, nf11)
        syn11 = AMPASynapse()
        syn11.synapse_params["AMPA_gS"]    = gS11
        syn11.synapse_params["AMPA_e_syn"] = 1.0
        syn11.synapse_params["AMPA_alpha"] = 5.0
        batch_connect(net, conn11, syn11, tc_gids, py_gids, pre_branch=0, post_branch=1)

        # 12. TC → IN AMPA
        conn12 = netcon_nearest_neighbors(2 * Radius, Ntc, Ninh, remove_tc)
        nf12   = float(np.clip((2*Radius + 1) / (Ninh / Ntc), 0, Ntc))
        gS12   = _gS(params['gAMPA_TC_IN'], in_area, nf12)
        syn12 = AMPASynapse()
        syn12.synapse_params["AMPA_gS"]    = gS12
        syn12.synapse_params["AMPA_e_syn"] = 1.0
        syn12.synapse_params["AMPA_alpha"] = 5.0
        batch_connect(net, conn12, syn12, tc_gids, in_gids, pre_branch=0, post_branch=0)

        # 13. PY → TC AMPA
        conn13 = netcon_nearest_neighbors(2 * Radius, Npy, Ntc, remove_tc)
        nf13   = float(np.clip((2*Radius + 1) / (Ntc / Npy), 0, Npy))
        gS13   = _gS(params['gAMPA_PY_TC'], tc_area, nf13)
        syn13 = AMPASynapse()
        syn13.synapse_params["AMPA_gS"]    = gS13
        syn13.synapse_params["AMPA_e_syn"] = 1.0
        syn13.synapse_params["AMPA_alpha"] = 5.0
        batch_connect(net, conn13, syn13, py_gids, tc_gids, pre_branch=0, post_branch=0)

        # 14. PY → RE AMPA
        conn14 = netcon_nearest_neighbors(2 * Radius, Npy, Nre, remove_tc)
        nf14   = float(np.clip((2*Radius + 1) / (Nre / Npy), 0, Npy))
        gS14   = _gS(params['gAMPA_PY_RE'], re_area, nf14)
        syn14 = AMPASynapse()
        syn14.synapse_params["AMPA_gS"]    = gS14
        syn14.synapse_params["AMPA_e_syn"] = 1.0
        syn14.synapse_params["AMPA_alpha"] = 5.0
        batch_connect(net, conn14, syn14, py_gids, re_gids, pre_branch=0, post_branch=0)

    print(f"Network built successfully: {len(cells)} cells, {len(net.edges)} synaptic connections.")
    return net, py_cells, in_cells, tc_cells, re_cells

net_struct, _, _, _, _ = build_network()

# %% [markdown]
# ## Cell 8: Simulation Seeding, Stimulus Configuration, and Execution
# 
# We configure background Poisson noise, apply the user-specified stimulus current, set Random123-equivalent cell initial conditions, and run the Backward Euler numerical integration.
# 
# ### Stimulus Interface
# If you want to change the stimulus current:
# 1. Modify `config.stim_type` below or in Cell 1 (e.g., `'sync'`, `'desync'`, or `'none'`).
# 2. Modify `config.stim_start` and `config.stim_dur` to control the timing of the stimulus.
# 3. For custom arbitrary current shapes (e.g., sine waves, ramps, pulses), you can build a numpy array of shape `(n_steps,)` in nA and inject it using `net.cell(gid).branch(b).comp(c).stimulate(custom_array)`.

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


def set_initial_conditions(net, seed, Npy, Ninh, Ntc, Nre, params):
    """
    Seeded initial conditions matching Random123 generators in NEURON.
    """
    def r(gid, id2):
        seq = np.random.SeedSequence((int(gid), int(id2), int(seed)))
        return np.random.Generator(np.random.Philox(seq))

    in_start = Npy
    tc_start = Npy + Ninh
    re_start = Npy + Ninh + Ntc

    # PY cells
    for i in range(Npy):
        rs = r(i, 0)
        net.cell(i).branch(0).set("PYso_hNa",    0.7  + rs.uniform(0, 1) * 0.1)
        net.cell(i).branch(0).set("PYso_nK",     0.05 + rs.uniform(0, 1) * 0.05)
        net.cell(i).branch(0).set("PYso_hA",     0.1  + rs.uniform(0, 1) * 0.1)
        net.cell(i).branch(0).set("PYso_mKS",    0.005+ rs.uniform(0, 1) * 0.001)
        net.cell(i).set("v",  -68.0 + rs.uniform(0, 1) * 20.0)

        rd = r(i, 1)
        net.cell(i).branch(1).set("PYdr_CaBuffer", 0.001 + rd.uniform(0, 1) * 0.01)

    # IKNa synapse states
    concNa_vals = []
    hNa_vals = []
    for i in range(Npy):
        rn = r(i, 6)
        concNa_vals.append(12.0 + rn.uniform(0, 1) * 3.0)
        hNa_vals.append(0.7 + rn.uniform(0, 1) * 0.1)
    
    net.IKNa.set("IKNa_concNa", np.array(concNa_vals))
    net.IKNa.set("IKNa_hNa",    np.array(hNa_vals))

    # IN cells
    for j in range(Ninh):
        ri = r(in_start + j, 2)
        net.cell(in_start + j).set("IN_hNa", 0.7  + ri.uniform(0, 1) * 0.1)
        net.cell(in_start + j).set("IN_nK",  0.13 + ri.uniform(0, 1) * 0.01)
        net.cell(in_start + j).set("v",      -68.0 + ri.uniform(0, 1) * 20.0)

    if params['include_thalamus']:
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

        for m in range(Nre):
            rr = r(re_start + m, 4)
            net.cell(re_start + m).set("RE_mNa", 0.00002 + rr.uniform(0, 1) * 0.00001)
            net.cell(re_start + m).set("RE_hNa", 0.8     + rr.uniform(0, 1) * 0.1)
            net.cell(re_start + m).set("RE_nK",  0.00015 + rr.uniform(0, 1) * 0.00001)
            net.cell(re_start + m).set("RE_mT",  0.01    + rr.uniform(0, 1) * 0.01)
            net.cell(re_start + m).set("RE_hT",  0.6     + rr.uniform(0, 1) * 0.01)
            net.cell(re_start + m).set("v",      -68.0   + rr.uniform(0, 1) * 20.0)

    # -- Initialize Synaptic States Randomly to Match NEURON (SoplataNet.py) --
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

    print("Initial conditions set.")

# 1. Build the network structure
net, py_cells, in_cells, tc_cells, re_cells = build_network()
params = config.current_state_params

# 2. Set initial conditions matching Random123 seeds
set_initial_conditions(net, config.randSeed, config.Npy, config.Ninh, config.Ntc, config.Nre, params)

# 3. Setup voltage recording
net.cell("all").record("v")

# Build mapping of channel indices to global cell IDs
channel_to_cell_id = []
for i in range(config.Npy):
    channel_to_cell_id.extend([i, i]) # soma and dend
for j in range(config.Ninh):
    channel_to_cell_id.append(config.Npy + j)
if params['include_thalamus']:
    for k in range(config.Ntc):
        channel_to_cell_id.append(config.Npy + config.Ninh + k)
    for m in range(config.Nre):
        channel_to_cell_id.append(config.Npy + config.Ninh + config.Ntc + m)

# 4. Pregenerate Poisson spike indices on host CPU
n_steps = int(config.duration / config.time_step)
dt = config.time_step
py_dend_radius = float(py_cells[0].branch(1).nodes["radius"].iloc[0])
py_dend_length = float(py_cells[0].branch(1).nodes["length"].iloc[0])
py_dend_area_cm2 = 2 * np.pi * py_dend_radius * py_dend_length * 1e-8

py_spikes = pregenerate_poisson_spikes(
    config.Npy, config.baseline_PYdr, config.duration, config.randSeed, seed_offset=1, dt=dt, n_steps=n_steps
)

# Register cells for stimulation in Jaxley with tiny dummy arrays (size 1)
for i in range(config.Npy):
    net.cell(i).branch(1).comp(0).stimulate(np.zeros(1, dtype=np.float32))

if params['include_thalamus']:
    tc_radius = float(tc_cells[0].branch(0).nodes["radius"].iloc[0])
    tc_length = float(tc_cells[0].branch(0).nodes["length"].iloc[0])
    tc_area_cm2 = 2 * np.pi * tc_radius * tc_length * 1e-8
    
    re_radius = float(re_cells[0].branch(0).nodes["radius"].iloc[0])
    re_length = float(re_cells[0].branch(0).nodes["length"].iloc[0])
    re_area_cm2 = 2 * np.pi * re_radius * re_length * 1e-8

    tc_spikes = pregenerate_poisson_spikes(
        config.Ntc, config.baseline_TC, config.duration, config.randSeed, seed_offset=2, dt=dt, n_steps=n_steps
    )
    re_spikes = pregenerate_poisson_spikes(
        config.Nre, config.baseline_RE, config.duration, config.randSeed, seed_offset=3, dt=dt, n_steps=n_steps
    )

    for k in range(config.Ntc):
        net.cell(config.Npy + config.Ninh + k).branch(0).comp(0).stimulate(np.zeros(1, dtype=np.float32))
    for m in range(config.Nre):
        net.cell(config.Npy + config.Ninh + config.Ntc + m).branch(0).comp(0).stimulate(np.zeros(1, dtype=np.float32))

# 5. Integrate simulation using JIT compilation and memory-efficient chunked integration
print(f"Integrating Jaxley simulation for {config.duration} ms...")
from jaxley.integrate import build_init_and_step_fn

# Pre-compile state initialization and step functions
net.to_jax()
init_fn, step_fn = build_init_and_step_fn(net, solver="bwd_euler")
all_states, all_params = init_fn([])

# Extract indices for recording and stimulus
rec_inds = net.recordings.rec_index.to_numpy()
rec_states = net.recordings.state.to_numpy()
external_inds = net.external_inds.copy()

# Set up integration chunks (1000.0 ms) to restrict peak VRAM usage
chunk_size_ms = 1000.0
if config.duration < chunk_size_ms:
    chunk_size_ms = config.duration
chunk_steps = int(chunk_size_ms / dt)
n_chunks = int(config.duration / chunk_size_ms)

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

# GC clean up of heavy Network metadata structures to save RAM
del net, py_cells, in_cells, tc_cells, re_cells
import gc
gc.collect()

# Pre-compute static noise parameters
decay_py = float(np.exp(-dt / config.tau_PYdr))
weight_py = float(params['gext_PYdr'] * py_dend_area_cm2 * 1e6)

if params['include_thalamus']:
    decay_tc = float(np.exp(-dt / config.tau_TC))
    weight_tc = float(params['gext_TC'] * tc_area_cm2 * 1e6)
    decay_re = float(np.exp(-dt / config.tau_RE))
    weight_re = float(params['gext_RE'] * re_area_cm2 * 1e6)

# Pre-compute stimulus amplitudes on JAX array to avoid host-device copying
if config.stim_type != 'none':
    stim_amps_np = np.zeros(config.Npy, dtype=np.float32)
    for i in range(config.Npy):
        if config.stim_type == 'sync':
            J = 1.0
        else:
            seq_s = np.random.SeedSequence((i, 10, config.randSeed))
            rng_s = np.random.Generator(np.random.Philox(seq_s))
            J = rng_s.uniform(-1.0, 1.0)
        stim_amps_np[i] = J * py_dend_area_cm2 * 1000.0
    stim_amps_jax = jnp.asarray(stim_amps_np)

# Setup structures for online spike detection & downsampled recording
py_soma_indices = list(range(0, 2 * config.Npy, 2))
rest_indices = list(range(2 * config.Npy, 2 * config.Npy + config.Ninh + config.Ntc + config.Nre))
soma_channels = py_soma_indices + rest_indices
mapping_for_spikes = [channel_to_cell_id[idx] for idx in soma_channels]

spike_times_flat = []
spike_ids_flat = []

# Carry-over states for filtering noise
zi_py = jnp.zeros(config.Npy, dtype=jnp.float32)
if params['include_thalamus']:
    zi_tc = jnp.zeros(config.Ntc, dtype=jnp.float32)
    zi_re = jnp.zeros(config.Nre, dtype=jnp.float32)

# Initialize collected downsampled voltages via np.memmap to save RAM
chunk_downsampled_steps = chunk_steps // 10
total_downsampled_steps = 1 + n_chunks * chunk_downsampled_steps

temp_file = tempfile.NamedTemporaryFile(dir="results", suffix=".dat", delete=True)
voltages_memmap = np.memmap(
    temp_file.name,
    dtype='float32',
    mode='w+',
    shape=(len(rec_inds), total_downsampled_steps)
)

# Record initial states
init_recs = np.array([
    all_states[rec_state][rec_ind]
    for rec_state, rec_ind in zip(rec_states, rec_inds)
])
# Write initial states to memmap
voltages_memmap[:, 0] = init_recs
voltages_memmap.flush()

# Initial values for spike detection diff
v_prev = init_recs[soma_channels]

# Carry-over states for integration loop
states_carry = all_states

for chunk in range(n_chunks):
    c_start = chunk * chunk_steps
    c_end = (chunk + 1) * chunk_steps

    # Generate noise chunk for PY
    padded_py = pad_spike_indices(py_spikes, c_start, c_end, chunk_steps)
    py_chunk, zi_py = generate_noise_chunk_jax(padded_py, zi_py, decay_py, weight_py, chunk_steps, config.Npy)

    num_stimuli = config.Npy + (config.Ntc + config.Nre if params['include_thalamus'] else 0)
    chunk_stim = jnp.zeros((chunk_steps, num_stimuli), dtype=jnp.float32)
    chunk_stim = chunk_stim.at[:, 0:config.Npy].set(py_chunk.T)

    # Overlay external stimulus on PY cells if within chunk
    if config.stim_type != 'none':
        i0 = int(config.stim_start / config.time_step)
        i1 = min(int((config.stim_start + config.stim_dur) / config.time_step), n_steps)
        overlap_start = max(c_start, i0)
        overlap_end = min(c_end, i1)
        if overlap_start < overlap_end:
            rel_start = overlap_start - c_start
            rel_end = overlap_end - c_start
            chunk_stim = chunk_stim.at[rel_start:rel_end, 0:config.Npy].add(stim_amps_jax)

    # Generate noise chunk for TC & RE
    if params['include_thalamus']:
        padded_tc = pad_spike_indices(tc_spikes, c_start, c_end, chunk_steps)
        tc_chunk, zi_tc = generate_noise_chunk_jax(padded_tc, zi_tc, decay_tc, weight_tc, chunk_steps, config.Ntc)
        
        padded_re = pad_spike_indices(re_spikes, c_start, c_end, chunk_steps)
        re_chunk, zi_re = generate_noise_chunk_jax(padded_re, zi_re, decay_re, weight_re, chunk_steps, config.Nre)
        
        chunk_stim = chunk_stim.at[:, config.Npy:config.Npy+config.Ntc].set(tc_chunk.T)
        chunk_stim = chunk_stim.at[:, config.Npy+config.Ntc:config.Npy+config.Ntc+config.Nre].set(re_chunk.T)

    # Execute chunk
    states_carry, chunk_recs = run_chunk_jitted(states_carry, chunk_stim)
    
    # Copy chunk recordings to host
    chunk_recs_np = np.array(chunk_recs.T)

    # Online spike detection
    chunk_v_soma = chunk_recs_np[soma_channels]
    chunk_v_ext = np.vstack([v_prev[:, None].T, chunk_v_soma.T])
    
    above = chunk_v_ext >= config.threshold
    diff = np.diff(above.astype(np.int32), axis=0)
    crossings_row, crossings_col = np.where(diff == 1)
    
    for row, col in zip(crossings_row, crossings_col):
        global_step = c_start + row
        spike_times_flat.append(float(global_step * dt))
        spike_ids_flat.append(int(mapping_for_spikes[col]))
        
    v_prev = chunk_v_soma[:, -1]

    # Collect downsampled voltages for Cell 8 plotting via np.memmap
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

voltages_np = np.array(voltages_memmap)
voltages_memmap.flush()
del voltages_memmap
temp_file.close()

print("Simulation complete.")

# %% [markdown]
# ## Cell 9: Visualization — Voltage Traces
# 
# We plot the somatic membrane potential from one representative cell of each type (PY, IN, TC, RE) to observe single-cell biophysical patterns.
# 
# > [!NOTE]
# > For observing true macroscopic dynamics, run the simulation for at least 10000 ms.

# %%
t_full = np.arange(n_steps + 1) * config.time_step
t_arr = t_full[::10]

fig, axs = plt.subplots(4, 1, figsize=(10, 8), sharex=True)

py_soma_idx = 0
in_soma_idx = 2 * config.Npy
tc_soma_idx = 2 * config.Npy + config.Ninh
re_soma_idx = 2 * config.Npy + config.Ninh + config.Ntc

# 1. PY soma
axs[0].plot(t_arr, voltages_np[py_soma_idx], color='darkblue')
axs[0].set_ylabel('PY Soma (mV)')
axs[0].set_title('Membrane Potential Traces')

# 2. IN
axs[1].plot(t_arr, voltages_np[in_soma_idx], color='crimson')
axs[1].set_ylabel('IN Soma (mV)')

if params['include_thalamus']:
    # 3. TC
    axs[2].plot(t_arr, voltages_np[tc_soma_idx], color='forestgreen')
    axs[2].set_ylabel('TC Soma (mV)')
    
    # 4. RE
    axs[3].plot(t_arr, voltages_np[re_soma_idx], color='goldenrod')
    axs[3].set_ylabel('RE Soma (mV)')

axs[3].set_xlabel('Time (ms)')
plt.tight_layout()
plt.show()

# %% [markdown]
# ## Cell 10: Visualization — Raster Plot
# 
# We detect spikes by somatic voltage threshold crossings (-25 mV) and plot the raster pattern of all active populations.

# %%
# We already detected spikes online during the simulation loop to be memory-efficient.
# We populate the variables expected by the visualization and analysis cells.
spike_lists = [[] for _ in range(config.Npy + config.Ninh + config.Ntc + config.Nre)]
for t_spk, gid_spk in zip(spike_times_flat, spike_ids_flat):
    spike_lists[gid_spk].append(t_spk)

tVec, idVec = np.array(spike_times_flat), np.array(spike_ids_flat)

plt.figure(figsize=(10, 6))
py_mask = idVec < config.Npy
in_mask = (idVec >= config.Npy) & (idVec < config.Npy + config.Ninh)
plt.scatter(tVec[py_mask], idVec[py_mask], s=5, color='darkblue', label='PY')
plt.scatter(tVec[in_mask], idVec[in_mask], s=5, color='crimson', label='IN')

if params['include_thalamus']:
    tc_mask = (idVec >= config.Npy + config.Ninh) & (idVec < config.Npy + config.Ninh + config.Ntc)
    re_mask = idVec >= config.Npy + config.Ninh + config.Ntc
    plt.scatter(tVec[tc_mask], idVec[tc_mask], s=5, color='forestgreen', label='TC')
    plt.scatter(tVec[re_mask], idVec[re_mask], s=5, color='goldenrod', label='RE')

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

# %%
duration_s = config.duration / 1000.0

print("=== Mean Firing Rates ===")
py_rate = sum(len(spike_lists[i]) for i in range(config.Npy)) / (config.Npy * duration_s)
in_rate = sum(len(spike_lists[config.Npy + j]) for j in range(config.Ninh)) / (config.Ninh * duration_s)
print(f"PY population: {py_rate:.2f} Hz")
print(f"IN population: {in_rate:.2f} Hz")

if params['include_thalamus']:
    tc_rate = sum(len(spike_lists[config.Npy + config.Ninh + k]) for k in range(config.Ntc)) / (config.Ntc * duration_s)
    re_rate = sum(len(spike_lists[config.Npy + config.Ninh + config.Ntc + m]) for m in range(config.Nre)) / (config.Nre * duration_s)
    print(f"TC population: {tc_rate:.2f} Hz")
    print(f"RE population: {re_rate:.2f} Hz")
