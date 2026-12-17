# %% [markdown]
# # Tutorial: Biophysical Thalamocortical Network (Soplata et al., 2023) in NEURON
# 
# This notebook serves as an onboarding guide to the biophysical thalamocortical network model from Soplata et al., 2023. 
# It details the **NEURON** implementation, which represents a classical, structural, biophysical approach to modeling multicompartment neurons and complex, continuous/graded synaptic transmission.
# 
# ### Architectural Philosophy of NEURON
# - **Structural Object-Oriented Modeling:** Neurons are defined as physical shapes (`Section` objects) linked by cable properties (axial resistivity `Ra`, membrane capacitance `Cm`).
# - **NMODL Compiled Mechanisms:** Ion channel dynamics and synaptic equations are written in NMODL (`.mod` files) and compiled to optimized C code.
# - **Single-Core / Interactive Execution:** While the production code uses `ParallelContext` for distributed MPI clusters, this tutorial refactors the model to run on a **single-core pointer-based architecture** (`h.setpointer`) for interactive Jupyter execution, making it easier to study, modify, and debug.
# 
# ---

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
    print("Running on Google Colab. Installing NEURON...")
    import subprocess
    import sys
    subprocess.run([sys.executable, "-m", "pip", "install", "neuron"], check=True)

# %% [markdown]
# ## Cell 2: Environment Setup and Imports
# 
# In this cell, we set up configuration parameters directly, override NEURON's MPI initialization for interactive use, and import the core libraries.
# We also compile the custom pointer-based NMODL mechanisms in `mod-files-notebook` and load them.
# 
# > [!IMPORTANT]
# > If you modify any of the `.mod` files in the `mod-files-notebook` directory, you must delete the `x86_64` build directory (e.g., by running `!rm -rf x86_64` in a cell) to force NEURON to recompile the updated mechanisms.

# %%
import os
import sys
import subprocess
import numpy as np
import matplotlib.pyplot as plt

# 1. Local Configuration instead of importing config.py
class config:
    # Network dimensions
    Npy = 100
    Ninh = 20
    Nre = 20
    Ntc = 20
    
    threshold = -25.0
    randSeed = 64
    
    # Poisson background noise parameters
    baseline_PYdr = 40.0
    tau_PYdr = 2.0
    Eext_PYdr = 0.0
    
    baseline_TC = 40.0
    tau_TC = 2.0
    Eext_TC = 0.0
    
    baseline_RE = 40.0
    tau_RE = 2.0
    Eext_RE = 0.0
    
    # Simulation control
    duration = 1000.0   # ms - set to 10000 ms for stable oscillations
    stim_type = 'none'  # Options: 'none', 'sync', 'desync'
    stim_start = 200.0  # ms - set to 7500 ms to observe it in longer runs
    stim_dur = 100.0    # ms
    
    # Propofol condition parameters (pre-evaluated from config.py)
    current_state_params = {
        'gext_PYdr': 0.005e-3,
        'gext_TC': 0.005e-3,
        'gext_RE': 0.005e-3,
        'gH': 0.005e-3,
        'gKLeak': 0.0172e-3,
        'gKNa': 1.33e-3,
        'gAMPA_PY_PY': 0.005e-3,
        'gNMDA_PY_PY': 0.00257e-3,
        'gAMPA_PY_IN': 1.0e-3,
        'gNMDA_PY_IN': 0.0025e-3,
        'gGABAA_IN_PY': 0.1e-3,
        'gAMPA_TC_PY': 0.005e-3,
        'gAMPA_TC_IN': 0.1e-3,
        'gAMPA_PY_TC': 0.4e-3,
        'gAMPA_PY_RE': 0.2e-3,
        'propoCondMult': 3,
        'propoTauMult': 3,
        'include_thalamus': True,
        'include_thalamocortical_connections': True
    }
    CONDITION = 'propofol'

# 2. Compile mod files in mod-files-notebook/ if not already done
print("Checking and compiling NMODL mechanisms in mod-files-notebook...")
if not os.path.exists("x86_64/special") and not os.path.exists("x86_64/libnrnmech.so"):
    try:
        subprocess.run(["nrnivmodl", "mod-files-notebook"], check=True)
        print("NMODL compilation successful!")
    except subprocess.CalledProcessError as e:
        print(f"Error compiling mod files: {e}")
        sys.exit(1)
else:
    print("Compiled mechanisms found in x86_64/.")

# 3. Import NEURON and check loaded mechanisms
from neuron import h
h.load_file("stdrun.hoc")
h.dt = 0.01  # ms

print(f"AMPAD mechanism loaded: {'AMPAD' in dir(h)}")
print(f"IKNa mechanism loaded: {'IKNa' in dir(h)}")

# %% [markdown]
# ## Cell 3: Network Connectivity Logic (Ring Topology)
# 
# The network's local connections are structured on a 1-D ring. Neurons project to their spatial nearest neighbors. 
# We import `netcon_nearest_neighbors` from the existing `netcon.py` module and visualize a connection matrix.
# 
# > [!NOTE]
# > Ring topology creates a localized connection pattern with periodic boundary conditions (wrapping).
# > The connections are symmetric around each neuron, excluding self-connections (autapses).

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
# We import the cell classes (`PYCell`, `INCell`, `TCCell`, `RECell`) from the existing `cells.py`. 
# We instantiate all cells in a single process, using a dictionary to map GID to the corresponding cell object.
# 
# ### Multi-compartmental Structure (PY Cell)
# - **Soma:** Contains fast Na+ (`PYso.mod`), K+ (`PYso.mod`), slow K+ (`PYso.mod`), and a leak current.
# - **Dendrite:** Contains persistent Na+ (`PYdr.mod`), slow Ca2+-activated K+ (`PYdr.mod`), and background Poisson noise.
# - **IKNa Mechanism:** Placed on the soma, receives somatic and dendritic Na+ currents to update intracellular sodium concentration (`concNa`).
# 
# > [!IMPORTANT]
# > In this single-core refactoring, we use `h.setpointer` to pass the somatic sodium current (`iNa_PYso`) and dendritic persistent sodium current (`iNaP_PYdr`) to the `IKNa` mechanism's pointer variables (`ina_soma` and `ina_dend`).

# %%
# Define Cell classes inline for self-containment
class Cell(object):
    def __init__(self, gid, randSeed=None):
        self.gid = gid
        self.randSeed = randSeed if randSeed is not None else config.randSeed
        self.gid_offset = config.Npy + config.Ninh + config.Nre + config.Ntc
        self.synlist = []
        self.createSections()
        self.defineGeometry()
        self.defineBiophysics()
        self.applyPoisson()
        self.applyStimulus()
        self.createSynapses()
        self.createInDegVars()
        self.nclist = []

    def createSections(self):
        self.soma = h.Section(name='soma', cell=self)

    def defineGeometry(self):
        pass

    def defineBiophysics(self):
        pass

    def applyPoisson(self):
        pass

    def applyStimulus(self):
        pass

    def createSynapses(self):
        pass

    def createInDegVars(self):
        pass

    def createNetcon(self, thresh=0):
        nc = h.NetCon(self.soma(0.5)._ref_v, None, sec=self.soma)
        nc.threshold = config.threshold
        return nc

    def setRecording(self):
        self.soma_v_vec = h.Vector()
        self.tVec = h.Vector()
        self.soma_v_vec.record(self.soma(0.5)._ref_v, 0.1)
        self.tVec.record(h._ref_t, 0.1)

    def plotTraces(self):
        t = self.tVec.as_numpy().astype(np.float32)
        v_soma = self.soma_v_vec.as_numpy().astype(np.float32)
        
        plt.figure(figsize=(10, 4))
        plt.plot(t, v_soma, color='black', label='Soma')
        if hasattr(self, 'dend_v_vec'):
            v_dend = self.dend_v_vec.as_numpy().astype(np.float32)
            plt.plot(t, v_dend, color='blue', alpha=0.7, linestyle='--', label='Dendrite')
        
        plt.xlabel('Time (ms)')
        plt.ylabel('Membrane Potential (mV)')
        plt.title(f'{self.__class__.__name__} {self.gid} Voltage Trace')
        plt.legend(loc='upper right')
        plt.tight_layout()
        plt.savefig(f'traces_cell_{self.gid}.png')
        plt.close()

    def createIClamp(self, amp):
        self.Iext = h.IClamp(self.soma(0.5))
        self.Iext.dur = 1e9
        self.Iext.delay = 0
        self.Iext.amp = amp

    def __str__(self):
        return f'Cell[{self.gid}]'


class PYCell(Cell):
    def createSections(self):
        self.soma = h.Section(name='soma', cell=self)
        self.dend = h.Section(name='dend', cell=self)
        self.dend.connect(self.soma(1))

    def defineGeometry(self):
        self.soma.diam = self.soma.L = 69.1
        self.soma.nseg = 1
        self.dend.diam = self.dend.L = 105.5
        self.dend.nseg = 1

        r = h.Random()
        r.Random123(self.gid, 5, self.randSeed)
        G_target_uS = r.normal(1.75, 0.1**2)

        r_soma = self.soma.diam / 2.0
        r_dend = self.dend.diam / 2.0
        term_soma = self.soma.L / (r_soma ** 2)
        term_dend = self.dend.L / (r_dend ** 2)

        R_total_MOhm = 1.0 / G_target_uS
        Ra_value = R_total_MOhm * 2.0 * np.pi * 100.0 / (term_soma + term_dend)
        self.soma.Ra = Ra_value
        self.dend.Ra = Ra_value

    def defineBiophysics(self):
        self.soma.insert('PYso')
        self.dend.insert('PYdr')

        self.ikna = h.IKNa(self.soma(0.5))
        self.ikna.gKNa = config.current_state_params['gKNa']
        self.ikna.area_soma = self.soma(0.5).area() * 1e-8
        self.ikna.area_dend = self.dend(0.5).area() * 1e-8

    def applyPoisson(self):
        rate = config.baseline_PYdr
        self.ns = h.NetStim()
        self.ns.interval = 1000.0 / rate
        self.ns.number = 1e9
        self.ns.noise = 1
        self.ns.start = 0

        self.syn = h.ExpSyn(self.dend(0.5))
        self.syn.e = config.Eext_PYdr
        self.syn.tau = config.tau_PYdr

        self.nc = h.NetCon(self.ns, self.syn)
        self.nc.delay = 0.1

        area_um2 = self.dend.L * np.pi * self.dend.diam
        area_cm2 = area_um2 * 1e-8
        g_Abs_uS = config.current_state_params['gext_PYdr'] * area_cm2 * 1e6
        self.nc.weight[0] = g_Abs_uS

    def setRecording(self):
        super().setRecording()
        self.dend_v_vec = h.Vector()
        self.dend_v_vec.record(self.dend(0.5)._ref_v, 0.1)


class INCell(Cell):
    def defineGeometry(self):
        self.soma.diam = self.soma.L = 80
        self.soma.nseg = 1

    def defineBiophysics(self):
        self.soma.insert('IN')


class TCCell(Cell):
    def defineGeometry(self):
        self.soma.L = self.soma.diam = np.sqrt(2.9e4/np.pi)
        self.soma.nseg = 1

    def defineBiophysics(self):
        self.soma.insert('TC')
        self.soma(0.5).gH_TC = config.current_state_params['gH']
        self.soma(0.5).gKLeak_TC = config.current_state_params['gKLeak']

    def applyPoisson(self):
        rate = config.baseline_TC
        self.ns = h.NetStim()
        self.ns.interval = 1000.0 / rate
        self.ns.number = 1e9
        self.ns.noise = 1
        self.ns.start = 0

        self.syn = h.ExpSyn(self.soma(0.5))
        self.syn.e = config.Eext_TC
        self.syn.tau = config.tau_TC

        self.nc = h.NetCon(self.ns, self.syn)
        self.nc.delay = 0.1

        area_um2 = self.soma.L * np.pi * self.soma.diam
        area_cm2 = area_um2 * 1e-8
        g_Abs_uS = config.current_state_params['gext_TC'] * area_cm2 * 1e6
        self.nc.weight[0] = g_Abs_uS


class RECell(Cell):
    def defineGeometry(self):
        self.soma.L = self.soma.diam = np.sqrt(1.43e4/np.pi)
        self.soma.nseg = 1

    def defineBiophysics(self):
        self.soma.insert('RE')

    def applyPoisson(self):
        rate = config.baseline_RE
        self.ns = h.NetStim()
        self.ns.interval = 1000.0 / rate
        self.ns.number = 1e9
        self.ns.noise = 1
        self.ns.start = 0

        self.syn = h.ExpSyn(self.soma(0.5))
        self.syn.e = config.Eext_RE
        self.syn.tau = config.tau_RE

        self.nc = h.NetCon(self.ns, self.syn)
        self.nc.delay = 0.1

        area_um2 = self.soma.L * np.pi * self.soma.diam
        area_cm2 = area_um2 * 1e-8
        g_Abs_uS = config.current_state_params['gext_RE'] * area_cm2 * 1e6
        self.nc.weight[0] = g_Abs_uS

# Instantiate cell populations
cells_dict = {}

# 1. Pyramidal Cells (GIDs 0-99)
for gid in range(config.Npy):
    cell = PYCell(gid)
    cells_dict[gid] = cell
    
    # Single-core Refactoring: Link somatic and dendritic Na currents to IKNa via h.setpointer
    h.setpointer(cell.soma(0.5)._ref_iNa_PYso, 'ina_soma', cell.ikna)
    h.setpointer(cell.dend(0.5)._ref_iNaP_PYdr, 'ina_dend', cell.ikna)

# 2. Interneurons (GIDs 100-119)
for gid in range(config.Npy, config.Npy + config.Ninh):
    cells_dict[gid] = INCell(gid)

# 3. Thalamocortical and Reticular Cells (GIDs 120-139 and 140-159)
if config.current_state_params['include_thalamus']:
    for gid in range(config.Npy + config.Ninh, config.Npy + config.Ninh + config.Ntc):
        cells_dict[gid] = TCCell(gid)
    for gid in range(config.Npy + config.Ninh + config.Ntc, config.Npy + config.Ninh + config.Ntc + config.Nre):
        cells_dict[gid] = RECell(gid)

# Inspect a pyramidal cell
py_cell = cells_dict[0]
print(f"Created PYCell 0 with sections: {py_cell.soma.name()}, {py_cell.dend.name()}")
print(f"Soma Area: {py_cell.soma(0.5).area():.1f} um2, Dendrite Area: {py_cell.dend(0.5).area():.1f} um2")
print(f"Axial Resistance (Ra): {py_cell.soma.Ra:.1f} ohm-cm")

# %% [markdown]
# ## Cell 5: Intracortical Synapses (AMPAD, NMDAD, GABAAD)
# 
# Cortical cells are wired using local ring topology. 
# Each synaptic mechanism has usage-dependent short-term depression (STP) governed by a resource variable `res_AMPA` / `res_GABAA` / `res_NMDA`.
# 
# ### Single-core Pointer Refactoring:
# Instead of `pc.target_var` (parallel transfer), we use:
# 1. `h.setpointer` to link the presynaptic somatic voltage `_ref_v` to the synapse's `v_pre` pointer.
# 2. A standard `h.NetCon` to transmit discrete spike events (triggering the `NET_RECEIVE` block for depression).

# %%
# Synapse and NetCon storage to prevent garbage collection
synapses_list = []
netcons_list = []

Radius = 10
Remove_Recurrent = True

# 1. PY -> PY (AMPAD & NMDAD on dendrite)
conn_py_py = netcon_nearest_neighbors(2 * Radius, config.Npy, config.Npy, Remove_Recurrent)
srcs, tgts = np.where(conn_py_py == 1)

for src, tgt in zip(srcs, tgts):
    src_cell = cells_dict[src]
    tgt_cell = cells_dict[tgt]
    
    # AMPA synapse with depression
    ampad = h.AMPAD(tgt_cell.dend(0.5))
    ampad.gAMPA = config.current_state_params['gAMPA_PY_PY']
    ampad.area_post = tgt_cell.dend(0.5).area() * 1e-8
    ampad.Npre = config.Npy
    ampad.Npost = config.Npy
    
    # Connect analog voltage pointer for continuous conductance drive
    h.setpointer(src_cell.soma(0.5)._ref_v, 'v_pre', ampad)
    
    # Create spike NetCon for depression tracking
    nc_ampa = h.NetCon(src_cell.soma(0.5)._ref_v, ampad, sec=src_cell.soma)
    nc_ampa.threshold = config.threshold
    nc_ampa.delay = 0.1
    nc_ampa.weight[0] = 0
    
    synapses_list.append(ampad)
    netcons_list.append(nc_ampa)

    # NMDA synapse with depression
    nmdad = h.NMDAD(tgt_cell.dend(0.5))
    nmdad.gNMDA = config.current_state_params['gNMDA_PY_PY']
    nmdad.area_post = tgt_cell.dend(0.5).area() * 1e-8
    nmdad.Npre = config.Npy
    nmdad.Npost = config.Npy
    
    h.setpointer(src_cell.soma(0.5)._ref_v, 'v_pre', nmdad)
    nc_nmda = h.NetCon(src_cell.soma(0.5)._ref_v, nmdad, sec=src_cell.soma)
    nc_nmda.threshold = config.threshold
    nc_nmda.delay = 0.1
    nc_nmda.weight[0] = 0
    
    synapses_list.append(nmdad)
    netcons_list.append(nc_nmda)

# 2. PY -> IN (AMPAD & NMDAD on soma)
conn_py_in = netcon_nearest_neighbors(2 * Radius, config.Npy, config.Ninh, False)
srcs, tgts = np.where(conn_py_in == 1)

for src, tgt in zip(srcs, tgts):
    src_cell = cells_dict[src]
    tgt_gid = tgt + config.Npy  # GID offset for IN
    tgt_cell = cells_dict[tgt_gid]
    
    # AMPA synapse with depression
    ampad = h.AMPAD(tgt_cell.soma(0.5))
    ampad.gAMPA = config.current_state_params['gAMPA_PY_IN']
    ampad.area_post = tgt_cell.soma(0.5).area() * 1e-8
    ampad.Npre = config.Npy
    ampad.Npost = config.Ninh
    ampad.deprFactor = config.deprFactor
    ampad.tauRes = config.tauRes
    ampad.release_time = config.release_time
    ampad.radius = Radius
    ampad.remove_recurrent_bool = 0
    
    h.setpointer(src_cell.soma(0.5)._ref_v, 'v_pre', ampad)
    nc_ampa = h.NetCon(src_cell.soma(0.5)._ref_v, ampad, sec=src_cell.soma)
    nc_ampa.threshold = config.threshold
    nc_ampa.delay = 0.1
    nc_ampa.weight[0] = 0
    
    synapses_list.append(ampad)
    netcons_list.append(nc_ampa)

    # NMDA synapse with depression
    nmdad = h.NMDAD(tgt_cell.soma(0.5))
    nmdad.gNMDA = config.current_state_params['gNMDA_PY_IN']
    nmdad.area_post = tgt_cell.soma(0.5).area() * 1e-8
    nmdad.Npre = config.Npy
    nmdad.Npost = config.Ninh
    nmdad.deprFactor = config.deprFactor
    nmdad.tauRes = config.tauRes
    nmdad.release_time = config.release_time
    nmdad.radius = Radius
    nmdad.remove_recurrent_bool = 0
    
    h.setpointer(src_cell.soma(0.5)._ref_v, 'v_pre', nmdad)
    nc_nmda = h.NetCon(src_cell.soma(0.5)._ref_v, nmdad, sec=src_cell.soma)
    nc_nmda.threshold = config.threshold
    nc_nmda.delay = 0.1
    nc_nmda.weight[0] = 0
    
    synapses_list.append(nmdad)
    netcons_list.append(nc_nmda)

# 3. IN -> PY (GABAAD on soma)
conn_in_py = netcon_nearest_neighbors(2 * Radius, config.Ninh, config.Npy, False)
srcs, tgts = np.where(conn_in_py == 1)

for src, tgt in zip(srcs, tgts):
    src_gid = src + config.Npy  # GID offset for IN
    src_cell = cells_dict[src_gid]
    tgt_cell = cells_dict[tgt]
    
    gabaad = h.GABAAD(tgt_cell.soma(0.5))
    gabaad.gGABAA = config.current_state_params['gGABAA_IN_PY']
    gabaad.area_post = tgt_cell.soma(0.5).area() * 1e-8
    gabaad.Npre = config.Ninh
    gabaad.Npost = config.Npy
    gabaad.deprFactor = config.deprFactor
    gabaad.tauRes = config.tauRes
    gabaad.release_time = config.release_time
    gabaad.radius = Radius
    gabaad.remove_recurrent_bool = 0
    gabaad.propoCondMult = config.current_state_params['propoCondMult']
    gabaad.propoTauMult = config.current_state_params['propoTauMult']
    
    h.setpointer(src_cell.soma(0.5)._ref_v, 'v_pre', gabaad)
    nc = h.NetCon(src_cell.soma(0.5)._ref_v, gabaad, sec=src_cell.soma)
    nc.threshold = config.threshold
    nc.delay = 0.1
    nc.weight[0] = 0
    
    synapses_list.append(gabaad)
    netcons_list.append(nc)

# 4. IN -> IN (GABAAD on soma)
conn_in_in = netcon_nearest_neighbors(2 * Radius, config.Ninh, config.Ninh, True)
srcs, tgts = np.where(conn_in_in == 1)

for src, tgt in zip(srcs, tgts):
    src_gid = src + config.Npy  # GID offset for IN
    src_cell = cells_dict[src_gid]
    tgt_gid = tgt + config.Npy
    tgt_cell = cells_dict[tgt_gid]
    
    gabaad = h.GABAAD(tgt_cell.soma(0.5))
    gabaad.gGABAA = 0.000825e-3
    gabaad.area_post = tgt_cell.soma(0.5).area() * 1e-8
    gabaad.Npre = config.Ninh
    gabaad.Npost = config.Ninh
    gabaad.deprFactor = config.deprFactor
    gabaad.tauRes = config.tauRes
    gabaad.release_time = config.release_time
    gabaad.radius = Radius
    gabaad.remove_recurrent_bool = 1
    gabaad.propoCondMult = config.current_state_params['propoCondMult']
    gabaad.propoTauMult = config.current_state_params['propoTauMult']
    
    h.setpointer(src_cell.soma(0.5)._ref_v, 'v_pre', gabaad)
    nc = h.NetCon(src_cell.soma(0.5)._ref_v, gabaad, sec=src_cell.soma)
    nc.threshold = config.threshold
    nc.delay = 0.1
    nc.weight[0] = 0
    
    synapses_list.append(gabaad)
    netcons_list.append(nc)

print(f"Wired cortical connections: {len(synapses_list)} synapses created.")

# %% [markdown]
# ## Cell 6: Thalamic Synapses (AMPA, GABAA, GABAB)
# 
# Here, we wire the intrathalamic connections. 
# Unlike cortical connections, these projections are all-to-all (no spatial localization).
# 
# > [!NOTE]
# > GABAB is a slow, metabotropic synapse utilizing a multi-state reaction scheme (G-protein activation).
# > Propofol enhances GABAA conductance and prolongs GABAA decay kinetics.

# %%
if config.current_state_params['include_thalamus']:
    tc_gids = range(config.Npy + config.Ninh, config.Npy + config.Ninh + config.Ntc)
    re_gids = range(config.Npy + config.Ninh + config.Ntc, config.Npy + config.Ninh + config.Ntc + config.Nre)
    
    # 1. TC -> RE (AMPA on soma)
    for src in tc_gids:
        src_cell = cells_dict[src]
        for tgt in re_gids:
            tgt_cell = cells_dict[tgt]
            
            ampa = h.AMPA(tgt_cell.soma(0.5))
            ampa.gAMPA = 0.4e-3
            ampa.EAMPA = 1
            ampa.alpha = 5
            ampa.tauAMPA = 2
            ampa.area_post = tgt_cell.soma(0.5).area() * 1e-8
            ampa.normalizing_factor = config.Ntc
            
            h.setpointer(src_cell.soma(0.5)._ref_v, 'v_pre', ampa)
            synapses_list.append(ampa)
            
    # 2. RE -> RE (GABAA on soma)
    for src in re_gids:
        src_cell = cells_dict[src]
        for tgt in re_gids:
            tgt_cell = cells_dict[tgt]
            
            gabaa = h.GABAA(tgt_cell.soma(0.5))
            gabaa.gGABAA = 0.1e-3
            gabaa.EGABAA = -80
            gabaa.alpha = 2
            gabaa.tauGABAA = 5
            gabaa.area_post = tgt_cell.soma(0.5).area() * 1e-8
            gabaa.normalizing_factor = config.Nre
            gabaa.propoCondMult = config.current_state_params['propoCondMult']
            gabaa.propoTauMult = config.current_state_params['propoTauMult']
            
            h.setpointer(src_cell.soma(0.5)._ref_v, 'v_pre', gabaa)
            synapses_list.append(gabaa)

    # 3. RE -> TC (GABAA and GABAB on soma)
    for src in re_gids:
        src_cell = cells_dict[src]
        for tgt in tc_gids:
            tgt_cell = cells_dict[tgt]
            
            gabaa = h.GABAA(tgt_cell.soma(0.5))
            gabaa.gGABAA = 0.1e-3
            gabaa.EGABAA = -80
            gabaa.alpha = 2
            gabaa.tauGABAA = 5
            gabaa.area_post = tgt_cell.soma(0.5).area() * 1e-8
            gabaa.normalizing_factor = config.Nre
            gabaa.propoCondMult = config.current_state_params['propoCondMult']
            gabaa.propoTauMult = config.current_state_params['propoTauMult']
            h.setpointer(src_cell.soma(0.5)._ref_v, 'v_pre', gabaa)
            synapses_list.append(gabaa)
            
            gabab = h.GABAB(tgt_cell.soma(0.5))
            gabab.gGABAB = 0.001e-3
            gabab.EGABAB = -95
            gabab.K1 = 0.5
            gabab.K2 = 0.0012
            gabab.K3 = 0.18
            gabab.K4 = 0.034
            gabab.area_post = tgt_cell.soma(0.5).area() * 1e-8
            gabab.normalizing_factor = config.Nre
            h.setpointer(src_cell.soma(0.5)._ref_v, 'v_pre', gabab)
            synapses_list.append(gabab)

    print("Wired thalamic connections.")

# %% [markdown]
# ## Cell 7: Thalamocortical Synapses
# 
# Long-range projections connect the cortex and thalamus:
# - TC -> PY (AMPA, on PY dendrite)
# - TC -> IN (AMPA, on IN soma)
# - PY -> TC (AMPA, on TC soma)
# - PY -> RE (AMPA, on RE soma)
# 
# These connections are wired using nearest-neighbor ring topology (Radius = 10).

# %%
if config.current_state_params['include_thalamocortical_connections']:
    # 1. TC -> PY (AMPA on dendrite)
    conn_tc_py = netcon_nearest_neighbors(2 * Radius, config.Ntc, config.Npy, False)
    srcs, tgts = np.where(conn_tc_py == 1)
    for src, tgt in zip(srcs, tgts):
        src_gid = src + config.Npy + config.Ninh
        src_cell = cells_dict[src_gid]
        tgt_cell = cells_dict[tgt]
        
        ampa = h.AMPA(tgt_cell.dend(0.5))
        ampa.gAMPA = config.current_state_params['gAMPA_TC_PY']
        ampa.EAMPA = 1
        ampa.alpha = 5
        ampa.tauAMPA = 2
        ampa.area_post = tgt_cell.dend(0.5).area() * 1e-8
        ampa.normalizing_factor = np.clip((2 * Radius + 1) / (config.Npy / config.Ntc), 0, config.Ntc)
        
        h.setpointer(src_cell.soma(0.5)._ref_v, 'v_pre', ampa)
        synapses_list.append(ampa)
        
    # 2. TC -> IN (AMPA on soma)
    conn_tc_in = netcon_nearest_neighbors(2 * Radius, config.Ntc, config.Ninh, False)
    srcs, tgts = np.where(conn_tc_in == 1)
    for src, tgt in zip(srcs, tgts):
        src_gid = src + config.Npy + config.Ninh
        src_cell = cells_dict[src_gid]
        tgt_gid = tgt + config.Npy
        tgt_cell = cells_dict[tgt_gid]
        
        ampa = h.AMPA(tgt_cell.soma(0.5))
        ampa.gAMPA = config.current_state_params['gAMPA_TC_IN']
        ampa.EAMPA = 1
        ampa.alpha = 5
        ampa.tauAMPA = 2
        ampa.area_post = tgt_cell.soma(0.5).area() * 1e-8
        ampa.normalizing_factor = np.clip((2 * Radius + 1) / (config.Ninh / config.Ntc), 0, config.Ntc)
        
        h.setpointer(src_cell.soma(0.5)._ref_v, 'v_pre', ampa)
        synapses_list.append(ampa)

    # 3. PY -> TC (AMPA on soma)
    conn_py_tc = netcon_nearest_neighbors(2 * Radius, config.Npy, config.Ntc, False)
    srcs, tgts = np.where(conn_py_tc == 1)
    for src, tgt in zip(srcs, tgts):
        src_cell = cells_dict[src]
        tgt_gid = tgt + config.Npy + config.Ninh
        tgt_cell = cells_dict[tgt_gid]
        
        ampa = h.AMPA(tgt_cell.soma(0.5))
        ampa.gAMPA = config.current_state_params['gAMPA_PY_TC']
        ampa.EAMPA = 1
        ampa.alpha = 5
        ampa.tauAMPA = 2
        ampa.area_post = tgt_cell.soma(0.5).area() * 1e-8
        ampa.normalizing_factor = np.clip((2 * Radius + 1) / (config.Ntc / config.Npy), 0, config.Npy)
        
        h.setpointer(src_cell.soma(0.5)._ref_v, 'v_pre', ampa)
        synapses_list.append(ampa)

    # 4. PY -> RE (AMPA on soma)
    conn_py_re = netcon_nearest_neighbors(2 * Radius, config.Npy, config.Nre, False)
    srcs, tgts = np.where(conn_py_re == 1)
    for src, tgt in zip(srcs, tgts):
        src_cell = cells_dict[src]
        tgt_gid = tgt + config.Npy + config.Ninh + config.Ntc
        tgt_cell = cells_dict[tgt_gid]
        
        ampa = h.AMPA(tgt_cell.soma(0.5))
        ampa.gAMPA = config.current_state_params['gAMPA_PY_RE']
        ampa.EAMPA = 1
        ampa.alpha = 5
        ampa.tauAMPA = 2
        ampa.area_post = tgt_cell.soma(0.5).area() * 1e-8
        ampa.normalizing_factor = np.clip((2 * Radius + 1) / (config.Nre / config.Npy), 0, config.Npy)
        
        h.setpointer(src_cell.soma(0.5)._ref_v, 'v_pre', ampa)
        synapses_list.append(ampa)

    print("Wired thalamocortical connections.")

# %% [markdown]
# ## Cell 8: Simulation Execution and Seeding
# 
# We implement the initialization process, register the `FInitializeHandler` to set randomized initial conditions at `t=0`, and run the simulation.
# 
# > [!NOTE]
# > NEURON uses a global solver (Backward Euler) to advance the entire network.
# > We set up vector recording for spike times and cell IDs using NetCon-level recordings.

# %%
# 1. Setup spike recording vectors
t_vec = h.Vector()
id_vec = h.Vector()
spike_netcons = []

for gid, cell in cells_dict.items():
    # Setup voltage recording for single-cell traces
    cell.setRecording()
    
    # Setup spike recording
    nc = h.NetCon(cell.soma(0.5)._ref_v, None, sec=cell.soma)
    nc.threshold = config.threshold
    nc.record(t_vec, id_vec, gid)
    spike_netcons.append(nc)

# 2. Configure external stimulus for Pyramidal cells
iclamp_list = []
if config.stim_type != 'none':
    print(f"Applying {config.stim_type} stimulus starting at {config.stim_start} ms for {config.CONDITION} condition...")
    for gid in range(config.Npy):
        cell = cells_dict[gid]
        
        # Create IClamp on the dendrite
        stim = h.IClamp(cell.dend(0.5))
        stim.delay = config.stim_start
        stim.dur = config.stim_dur  # default is 100 ms
        
        # Dendrite surface area in cm^2
        area_cm2 = cell.dend(0.5).area() * 1e-8
        
        if config.stim_type == 'sync':
            J_uA_cm2 = 1.0
        elif config.stim_type == 'desync':
            np.random.seed(int(gid + config.randSeed))
            J_uA_cm2 = np.random.uniform(-1.0, 1.0)
            
        # Convert to nA: I(nA) = J(uA/cm2) * Area(cm2) * 1000
        stim.amp = J_uA_cm2 * area_cm2 * 1000.0
        iclamp_list.append(stim)

# 3. Define custom initialization for reproducibility
def get_randomizer(id1, id2, seed):
    r = h.Random()
    r.Random123(id1, id2, seed)
    return r

def set_initial_conditions():
    seed = config.randSeed
    print(f"Setting initial conditions with seed {seed}...")
    
    for gid, cell in cells_dict.items():
        if gid < config.Npy:
            r0 = get_randomizer(gid, 0, seed)
            cell.soma(0.5).hNa_PYso = 0.7 + r0.uniform(0, 1) * 0.1
            cell.soma(0.5).nK_PYso = 0.05 + r0.uniform(0, 1) * 0.05
            cell.soma(0.5).hA_PYso = 0.1 + r0.uniform(0, 1) * 0.1
            cell.soma(0.5).mKS_PYso = 0.005 + r0.uniform(0, 1) * 0.001
            cell.soma.v = -68 + r0.uniform(0, 1) * 20
            
            r1 = get_randomizer(gid, 1, seed)
            cell.dend(0.5).CaBuffer_PYdr = 0.001 + r1.uniform(0, 1) * 0.01
            cell.dend.v = -68 + r1.uniform(0, 1) * 20
            
            r6 = get_randomizer(gid, 6, seed)
            cell.ikna.concNa = 12 + r6.uniform(0, 1) * 3
            
        elif config.Npy <= gid < config.Npy + config.Ninh:
            r2 = get_randomizer(gid, 2, seed)
            cell.soma(0.5).hNa_IN = 0.7 + r2.uniform(0, 1) * 0.1
            cell.soma(0.5).nK_IN = 0.13 + r2.uniform(0, 1) * 0.01
            cell.soma.v = -68 + r2.uniform(0, 1) * 20

        elif config.Npy + config.Ninh <= gid < config.Npy + config.Ninh + config.Ntc:
            r3 = get_randomizer(gid, 3, seed)
            cell.soma(0.5).cai_TC = 0.0003 + r3.uniform(0, 1) * 0.00001
            cell.soma(0.5).mNa_TC = 0.00007 + r3.uniform(0, 1) * 0.00001
            cell.soma(0.5).hNa_TC = 0.8 + r3.uniform(0, 1) * 0.1
            cell.soma(0.5).nK_TC = 0.00025 + r3.uniform(0, 1) * 0.00001
            cell.soma(0.5).hT_TC = 0.01 + r3.uniform(0, 1) * 0.005
            cell.soma(0.5).Open_TC = 0.05 + r3.uniform(0, 1) * 0.01
            cell.soma(0.5).Pone_TC = 0.06 + r3.uniform(0, 1) * 0.01
            cell.soma(0.5).OpenLocked_TC = 0.55 + r3.uniform(0, 1) * 0.01
            cell.soma.v = -68 + r3.uniform(0, 1) * 20

        else:
            r4 = get_randomizer(gid, 4, seed)
            cell.soma(0.5).mNa_RE = 0.00002 + r4.uniform(0, 1) * 0.00001
            cell.soma(0.5).hNa_RE = 0.8 + r4.uniform(0, 1) * 0.1
            cell.soma(0.5).nK_RE = 0.00015 + r4.uniform(0, 1) * 0.00001
            cell.soma(0.5).mT_RE = 0.01 + r4.uniform(0, 1) * 0.01
            cell.soma(0.5).hT_RE = 0.6 + r4.uniform(0, 1) * 0.01
            cell.soma.v = -68 + r4.uniform(0, 1) * 20

    # Randomize synaptic initial states
    for i, syn in enumerate(synapses_list):
        r = get_randomizer(i, 7, seed)
        if hasattr(syn, 'sAMPA'):
            syn.sAMPA = 0.0 + 0.1 * r.uniform(0, 1)
        if hasattr(syn, 'res_AMPA'):
            syn.res_AMPA = 0.8 - 0.1 * r.uniform(0, 1)
        if hasattr(syn, 'sNMDA'):
            syn.sNMDA = 0.0 + 0.1 * r.uniform(0, 1)
            syn.xNMDA = 0.0 + 0.1 * r.uniform(0, 1)
            syn.res_NMDA = 0.8 - 0.1 * r.uniform(0, 1)
        if hasattr(syn, 'sGABAA'):
            syn.sGABAA = 0.0 + 0.1 * r.uniform(0, 1)
        if hasattr(syn, 'res_GABAA'):
            syn.res_GABAA = 0.8 - 0.1 * r.uniform(0, 1)
        if hasattr(syn, 'rGABAB'):
            syn.rGABAB = 0.0 + 0.1 * r.uniform(0, 1)
            syn.sGABAB = 0.0 + 0.1 * r.uniform(0, 1)

# Register handler and run
fih = h.FInitializeHandler(set_initial_conditions)
h.finitialize(-68)

duration = config.duration  # ms
print(f"Running simulation for {duration} ms...")
h.continuerun(duration)
print("Simulation complete.")

# %% [markdown]
# ## Cell 9: Visualization — Voltage Traces
# 
# We plot the somatic membrane potential from one representative cell of each type (PY, IN, TC, RE) to observe single-cell biophysical patterns.
# 
# > [!NOTE]
# > For observing true macroscopic dynamics, run the simulation for at least 10000 ms.

# %%
t_arr = cells_dict[0].tVec.as_numpy().astype(np.float32)

fig, axs = plt.subplots(4, 1, figsize=(10, 8), sharex=True)

# 1. PY soma
axs[0].plot(t_arr, cells_dict[0].soma_v_vec.as_numpy().astype(np.float32), color='darkblue')
axs[0].set_ylabel('PY Soma (mV)')
axs[0].set_title('Membrane Potential Traces')

# 2. IN
axs[1].plot(t_arr, cells_dict[config.Npy].soma_v_vec.as_numpy().astype(np.float32), color='crimson')
axs[1].set_ylabel('IN Soma (mV)')

if config.current_state_params['include_thalamus']:
    # 3. TC
    axs[2].plot(t_arr, cells_dict[config.Npy + config.Ninh].soma_v_vec.as_numpy().astype(np.float32), color='forestgreen')
    axs[2].set_ylabel('TC Soma (mV)')
    
    # 4. RE
    axs[3].plot(t_arr, cells_dict[config.Npy + config.Ninh + config.Ntc].soma_v_vec.as_numpy().astype(np.float32), color='goldenrod')
    axs[3].set_ylabel('RE Soma (mV)')

axs[3].set_xlabel('Time (ms)')
plt.tight_layout()
plt.show()

# %% [markdown]
# ## Cell 10: Visualization — Raster Plot
# 
# We visualize the firing patterns of all populations as a raster plot to see network-level synchronization and oscillation patterns.

# %%
spikes_t = t_vec.as_numpy().astype(np.float32)
spikes_id = id_vec.as_numpy().astype(np.float32)

plt.figure(figsize=(10, 6))

# Plot cortical cells
py_mask = spikes_id < config.Npy
in_mask = (spikes_id >= config.Npy) & (spikes_id < config.Npy + config.Ninh)

plt.scatter(spikes_t[py_mask], spikes_id[py_mask], s=5, color='darkblue', label='PY')
plt.scatter(spikes_t[in_mask], spikes_id[in_mask], s=5, color='crimson', label='IN')

# Plot thalamic cells
if config.current_state_params['include_thalamus']:
    tc_mask = (spikes_id >= config.Npy + config.Ninh) & (spikes_id < config.Npy + config.Ninh + config.Ntc)
    re_mask = spikes_id >= config.Npy + config.Ninh + config.Ntc
    
    plt.scatter(spikes_t[tc_mask], spikes_id[tc_mask], s=5, color='forestgreen', label='TC')
    plt.scatter(spikes_t[re_mask], spikes_id[re_mask], s=5, color='goldenrod', label='RE')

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
duration_s = duration / 1000.0

# Count spikes for each group
py_spikes = np.sum(spikes_id < config.Npy)
in_spikes = np.sum((spikes_id >= config.Npy) & (spikes_id < config.Npy + config.Ninh))

print("=== Mean Firing Rates ===")
print(f"PY population: {py_spikes / (config.Npy * duration_s):.2f} Hz")
print(f"IN population: {in_spikes / (config.Ninh * duration_s):.2f} Hz")

if config.current_state_params['include_thalamus']:
    tc_spikes = np.sum((spikes_id >= config.Npy + config.Ninh) & (spikes_id < config.Npy + config.Ninh + config.Ntc))
    re_spikes = np.sum(spikes_id >= config.Npy + config.Ninh + config.Ntc)
    print(f"TC population: {tc_spikes / (config.Ntc * duration_s):.2f} Hz")
    print(f"RE population: {re_spikes / (config.Nre * duration_s):.2f} Hz")
