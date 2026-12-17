import config
from neuron import h
import numpy as np
import matplotlib.pyplot as plt
h('load_file("stdgui.hoc")')

class Cell(object):
    """Base class for all neuron types with only a soma section."""
    def __init__(self, gid, randSeed=None):
        self.gid = gid
        self.randSeed = randSeed if randSeed is not None else config.randSeed
        self.gid_offset = config.Npy + config.Ninh + config.Nre + config.Ntc
        self.synlist = []  # List to store synapse objects
        self.createSections()
        self.defineGeometry()
        self.defineBiophysics()
        self.applyPoisson()
        self.applyStimulus()
        self.createSynapses()
        self.createInDegVars()
        self.nclist = []  # List for NetCon objects (if needed later)

    def createSections(self):
        """Create only the soma section."""
        self.soma = h.Section(name='soma', cell=self)

    def defineGeometry(self):
        """Define default geometry for the soma (overridden by subclasses if needed)."""
        pass

    def defineBiophysics(self):
        """Define biophysical properties (overridden by subclasses)."""
        pass

    def applyPoisson(self):
        """Apply background Poisson noise (empty by default, can be overridden)."""
        pass

    def applyStimulus(self):
        """Apply external current stimulus (empty by default, can be overridden)."""
        pass

    def createSynapses(self):
        """Create synapses (overridden by subclasses)."""
        pass

    def createInDegVars(self):
        """Initialize variables to track incoming connections (overridden by subclasses)."""
        pass

    def associateGid(self):
        """Assign a unique gid using parallel context."""
        config.pc.set_gid2node(self.gid, config.idhost)
        config.pc.set_gid2node(self.gid + self.gid_offset, config.idhost)
        nc = h.NetCon(self.soma(0.5)._ref_v, None, sec=self.soma)
        nc.threshold = config.threshold
        config.pc.cell(self.gid, nc)
        del nc  # NetCon is discarded after registration

    def createNetcon(self, thresh=0):
        """Create a NetCon to record spikes from the soma."""
        nc = h.NetCon(self.soma(0.5)._ref_v, None, sec=self.soma)
        nc.threshold = config.threshold
        return nc

    def setRecording(self):
        # print(f"Setting up recording for cell {self.gid}")
        """Set up voltage and time recording vectors for the soma."""
        self.soma_v_vec = h.Vector()
        self.tVec = h.Vector()
        self.soma_v_vec.record(self.soma(0.5)._ref_v, 0.1) # Add 0.1 ms sampling!
        self.tVec.record(h._ref_t, 0.1)                    # Add 0.1 ms sampling!

    def plotTraces(self):
        # Convert NEURON Vectors to NumPy arrays for the soma
        t = self.tVec.as_numpy()
        v_soma = self.soma_v_vec.as_numpy()
        
        plt.figure(figsize=(10, 4))
        plt.plot(t, v_soma, color='black', label='Soma')

        # Check if the cell is a PYCell (or has dendritic recordings)
        # We use hasattr to keep the base class flexible
        if hasattr(self, 'dend_v_vec'):
            v_dend = self.dend_v_vec.as_numpy()
            plt.plot(t, v_dend, color='blue', alpha=0.7, linestyle='--', label='Dendrite')
        
        plt.xlabel('Time (ms)')
        plt.ylabel('Membrane Potential (mV)')
        plt.title(f'{self.__class__.__name__} {self.gid} Voltage Trace')
        plt.legend(loc='upper right')
        
        # Save the plot
        plt.tight_layout()
        plt.savefig(f'traces_cell_{self.gid}.png')
        plt.close()

    def createIClamp(self, amp):
        """Add a current clamp or an external electrical stimulus to the soma."""
        self.Iext = h.IClamp(self.soma(0.5))
        self.Iext.dur = 1e9  # Effectively infinite duration
        self.Iext.delay = 0
        self.Iext.amp = amp

    def __str__(self):
        return f'Cell[{self.gid}]'


class PYCell(Cell):
    """Multicompartment pyramidal cell with soma and dendrite.
    
    Replaces the old separate PYsoCell and PYdrCell classes with a single
    native NEURON multicompartment cell. The soma contains the PYso mechanism
    and the dendrite contains the PYdr mechanism. Axial coupling is handled
    by NEURON's internal Ra instead of the external ICOM mechanism.
    
    The IKNa point process is placed on the soma and receives Na+ current
    densities from both compartments via source_var/target_var.
    """

    def createSections(self):
        """Create soma and dendrite sections, connected natively."""
        self.soma = h.Section(name='soma', cell=self)
        self.dend = h.Section(name='dend', cell=self)
        # Connect dendrite's proximal end (0) to soma's distal end (1)
        self.dend.connect(self.soma(1))

    def defineGeometry(self):
        """Set geometry for soma and dendrite.
        
        Soma dimensions match the old PYsoCell (area ≈ 0.00015 cm²).
        Dendrite dimensions match the old PYdrCell (area ≈ 0.00035 cm²).
        
        Axial resistance (Ra) is dynamically calculated to achieve the same
        absolute inter-compartmental conductance as the old ICOM mechanism:
        ~1.75 µS ± 0.1 µS (Gaussian variance, MPI-safe via Random123).
        """
        # --- Soma geometry (from old PYsoCell) ---
        self.soma.diam = self.soma.L = 69.1   # Length and diameter in microns
        self.soma.nseg = 1

        # --- Dendrite geometry (from old PYdrCell) ---
        self.dend.diam = self.dend.L = 105.5  # Length and diameter in microns
        self.dend.nseg = 1

        # --- Calculate Ra to match the old ICOM absolute conductance ---
        # Target conductance: 1.75 µS with ±0.1 µS Gaussian variance
        # Use Random123 with id2=5 to match old ICOM RNG stream exactly
        r = h.Random()
        r.Random123(self.gid, 5, self.randSeed)
        G_target_uS = r.normal(1.75, 0.1**2)  # µS, mean=1.75, var=0.01
        # G_target_uS = 1.75 # (fixed conductance across all the cells)

        # For two cylindrical sections connected end-to-end:
        # R_total = R_soma_half + R_dend_half  (resistance from midpoint to midpoint)
        # R_half = (Ra * L/2) / (pi * (diam/2)^2 * 1e4)  [MΩ, Ra in Ω·cm, L,diam in µm]
        #
        # R_total = Ra / (2 * pi * 1e4) * [L_soma/(r_soma^2) + L_dend/(r_dend^2)]
        #
        # G_target = 1 / R_total  [µS = 1/MΩ]
        # => Ra = 1/(G_target * 1e-6) * 1/(2 * pi * 1e4) / [L_soma/r_soma^2 + L_dend/r_dend^2]
        #       ... but we work in MΩ and µS so:
        # R_total [MΩ] = 1 / G_target [µS]
        # Ra = R_total * 2 * pi * 1e4 / (L_soma/r_soma^2 + L_dend/r_dend^2)

        r_soma = self.soma.diam / 2.0  # radius in µm
        r_dend = self.dend.diam / 2.0  # radius in µm

        term_soma = self.soma.L / (r_soma ** 2)
        term_dend = self.dend.L / (r_dend ** 2)

        R_total_MOhm = 1.0 / G_target_uS  # MΩ (since G in µS = 1/MΩ)
        # R_total [MΩ] = Ra [ohm-cm] * 1e-2 / (2 * pi) * (L_soma/r_soma^2 + L_dend/r_dend^2)
        # So Ra = R_total_MOhm * 2.0 * pi * 100.0 / (term_soma + term_dend)
        Ra_value = R_total_MOhm * 2.0 * np.pi * 100.0 / (term_soma + term_dend)

        # Apply the same Ra to both sections
        self.soma.Ra = Ra_value  # ohm-cm
        self.dend.Ra = Ra_value  # ohm-cm

    def defineBiophysics(self):
        """Insert PYso into soma, PYdr into dendrite, and create IKNa on soma.
        
        IKNa receives Na+ current densities from both compartments via
        source_var/target_var (wired in network.py's connectCells method).
        """
        # --- Somatic biophysics ---
        self.soma.insert('PYso')  # Mechanism defined in PYso.mod

        # --- Dendritic biophysics ---
        self.dend.insert('PYdr')  # Mechanism defined in PYdr.mod

        # --- IKNa point process on soma ---
        self.ikna = h.IKNa(self.soma(0.5))
        self.ikna.gKNa = config.current_state_params['gKNa']  # S/cm²

        # Set compartment areas dynamically from NEURON's calculated segment areas
        self.ikna.area_soma = self.soma(0.5).area() * 1e-8  # µm² to cm²
        self.ikna.area_dend = self.dend(0.5).area() * 1e-8  # µm² to cm²
        
        # NOTE: concNa initialization and dynamic wiring of ina_soma / ina_dend 
        # is handled dynamically in SoplataNet.py and network.py
    def applyPoisson(self):
        """Applies CVode-safe Poisson noise to the dendrite using NetStim and ExpSyn.
        
        This was previously in the separate PYdrCell class. The noise targets
        the dendritic compartment to provide background excitatory drive.
        """
        
        # 1. Set parameters for the noise from your config file
        rate = config.baseline_PYdr  # e.g., 40 Hz
        
        # 2. Create the NetStim spike generator
        # We attach it to `self` to prevent it from being garbage collected
        self.ns = h.NetStim()
        self.ns.interval = 1000.0 / rate  # Convert rate (Hz) to mean interval (ms)
        self.ns.number = 1e9                     # Large number for continuous firing
        self.ns.noise = 1                 # A value of 1 makes the intervals exponential (a Poisson process)
        self.ns.start = 0                 # Start generating spikes at t=0

        # 3. Create a simple exponential synapse to receive the noise
        # ExpSyn is a built-in NEURON mechanism that does exactly what your Python code did.
        # NOTE: Noise targets the DENDRITE (not soma) — same as old PYdrCell
        self.syn = h.ExpSyn(self.dend(0.5))
        self.syn.e = config.Eext_PYdr    # Reversal potential for the synapse
        
        # This is the time constant of the conductance decay.
        # It should be the SAME as the `tau` you used in your python script.
        self.syn.tau = config.tau_PYdr   # e.g., 2 ms

        # 4. Connect the spike generator to the synapse with a NetCon
        self.nc = h.NetCon(self.ns, self.syn)
        self.nc.delay = 0.1  # Use a minimal, non-zero delay for numerical stability

        # The 'weight' of the NetCon corresponds to the peak conductance increase (g_max) 
        # for a single noisy event. This is the equivalent of the 'kick' in your python script.
        # We will calculate a good starting value from your old `gext_PYdr` parameter.

        area_um2 = self.dend.L * np.pi * self.dend.diam
        area_cm2 = area_um2 * 1e-8
        
        # Convert gext (S/cm^2) to an absolute conductance weight in microsiemens (uS)
        # The final scaling factor may need to be adjusted to match the old model's firing rate.
        # The term `rate * tau * 1e-3` approximates the average conductance.
        # Let's start with a value derived from your gext parameter.
        g_Abs_uS = config.current_state_params['gext_PYdr'] * area_cm2 * 1e6 

        # The weight needs to be tuned. A good heuristic is to scale the absolute conductance
        # by a factor related to the average number of simultaneous events.
        # Let's start simple: the kick value.
        kick = 1.0 # From your getPoissonGating call
        
        # A reasonable weight is a fraction of the total absolute conductance. Let's start with a small value.
        # The exact value needs to be tuned to match the behavior of your old model.
        # A good starting point for the NetCon weight (in uS) is often a small number like 0.005 to 0.05.
        weight_uS = g_Abs_uS # (uS) <--- THIS IS THE KEY PARAMETER TO TUNE
        
        self.nc.weight[0] = weight_uS

        # print(f"Attached NetStim-based Poisson noise to PYCell dendrite {self.gid}")

    def applyStimulus(self):
        """Apply external current stimulus to the PYCell."""
        pass

    def createSynapses(self):
        pass

    def createInDegVars(self):
        pass

    def setRecording(self):
        """Records from BOTH soma and dendrite."""
        
        # This initializes self.soma_v_vec and self.tVec and starts soma recording
        super().setRecording()
        
        """
        We record dendritic voltage for EEG computation, since dendritic
        currents are the primary contributors to extracellular field potentials.
        """
        
        # Record from DENDRITE for EEG-relevant voltage traces
        self.dend_v_vec = h.Vector()
        self.dend_v_vec.record(self.dend(0.5)._ref_v, 0.1)


class INCell(Cell):
    def defineGeometry(self):
        self.soma.diam = self.soma.L = 80   # Length and diameter in microns
        self.soma.nseg = 1

    def defineBiophysics(self):
        self.soma.insert('IN')

    def createSynapses(self):
        pass

    def createInDegVars(self):
        pass


class TCCell(Cell):
    def defineGeometry(self):
        self.soma.L = self.soma.diam = np.sqrt(2.9e4/np.pi) # one compartment of 29,000 um2 
        self.soma.nseg = 1

    def defineBiophysics(self):
        self.soma.insert('TC')
        self.soma(0.5).gH_TC = config.current_state_params['gH'] # S/cm2
        self.soma(0.5).gKLeak_TC = config.current_state_params['gKLeak'] # S/cm2

    def applyPoisson(self):
        """Applies CVode-safe Poisson noise using NetStim and ExpSyn."""
        
        # 1. Set parameters for the noise from your config file
        rate = config.baseline_TC  # e.g., 40 Hz
        
        # 2. Create the NetStim spike generator
        # We attach it to `self` to prevent it from being garbage collected
        self.ns = h.NetStim()
        self.ns.interval = 1000.0 / rate  # Convert rate (Hz) to mean interval (ms)
        self.ns.number = 1e9                     # Large number for continuous firing
        self.ns.noise = 1                 # A value of 1 makes the intervals exponential (a Poisson process)
        self.ns.start = 0                 # Start generating spikes at t=0

        # 3. Create a simple exponential synapse to receive the noise
        # ExpSyn is a built-in NEURON mechanism that does exactly what your Python code did.
        self.syn = h.ExpSyn(self.soma(0.5))
        self.syn.e = config.Eext_TC   # Reversal potential for the synapse
        
        # This is the time constant of the conductance decay.
        # It should be the SAME as the `tau` you used in your python script.
        self.syn.tau = config.tau_TC   # e.g., 2 ms

        # 4. Connect the spike generator to the synapse with a NetCon
        self.nc = h.NetCon(self.ns, self.syn)
        self.nc.delay = 0.1  # Use a minimal, non-zero delay for numerical stability

        # The 'weight' of the NetCon corresponds to the peak conductance increase (g_max) 
        # for a single noisy event. This is the equivalent of the 'kick' in your python script.
        # We will calculate a good starting value from your old `gext_PYdr` parameter.

        area_um2 = self.soma.L * np.pi * self.soma.diam
        area_cm2 = area_um2 * 1e-8
        
        # Convert gext (S/cm^2) to an absolute conductance weight in microsiemens (uS)
        # The final scaling factor may need to be adjusted to match the old model's firing rate.
        # The term `rate * tau * 1e-3` approximates the average conductance.
        # Let's start with a value derived from your gext parameter.
        g_Abs_uS = config.current_state_params['gext_TC'] * area_cm2 * 1e6

        # The weight needs to be tuned. A good heuristic is to scale the absolute conductance
        # by a factor related to the average number of simultaneous events.
        # Let's start simple: the kick value.
        kick = 1.0 # From your getPoissonGating call
        
        # A reasonable weight is a fraction of the total absolute conductance. Let's start with a small value.
        # The exact value needs to be tuned to match the behavior of your old model.
        # A good starting point for the NetCon weight (in uS) is often a small number like 0.005 to 0.05.
        weight_uS = g_Abs_uS # (uS) <--- THIS IS THE KEY PARAMETER TO TUNE
        
        self.nc.weight[0] = weight_uS

        # print(f"Attached NetStim-based Poisson noise to TC cell {self.gid}")

    def createSynapses(self):
        pass

    def createInDegVars(self):
        pass

class RECell(Cell):
    def defineGeometry(self):
        self.soma.L = self.soma.diam = np.sqrt(1.43e4/np.pi) # one-compartment of 1.43e4 um2
        self.soma.nseg = 1

    def defineBiophysics(self):
        self.soma.insert('RE')

    def applyPoisson(self):
        """Applies CVode-safe Poisson noise using NetStim and ExpSyn."""
        
        # 1. Set parameters for the noise from your config file
        rate = config.baseline_RE  # e.g., 40 Hz
        
        # 2. Create the NetStim spike generator
        # We attach it to `self` to prevent it from being garbage collected
        self.ns = h.NetStim()
        self.ns.interval = 1000.0 / rate  # Convert rate (Hz) to mean interval (ms)
        self.ns.number = 1e9                     # Large number for continuous firing
        self.ns.noise = 1                 # A value of 1 makes the intervals exponential (a Poisson process)
        self.ns.start = 0                 # Start generating spikes at t=0

        # 3. Create a simple exponential synapse to receive the noise
        # ExpSyn is a built-in NEURON mechanism that does exactly what your Python code did.
        self.syn = h.ExpSyn(self.soma(0.5))
        self.syn.e = config.Eext_RE    # Reversal potential for the synapse
        
        # This is the time constant of the conductance decay.
        # It should be the SAME as the `tau` you used in your python script.
        self.syn.tau = config.tau_RE   # e.g., 2 ms

        # 4. Connect the spike generator to the synapse with a NetCon
        self.nc = h.NetCon(self.ns, self.syn)
        self.nc.delay = 0.1  # Use a minimal, non-zero delay for numerical stability

        # The 'weight' of the NetCon corresponds to the peak conductance increase (g_max) 
        # for a single noisy event. This is the equivalent of the 'kick' in your python script.
        # We will calculate a good starting value from your old `gext_PYdr` parameter.

        area_um2 = self.soma.L * np.pi * self.soma.diam
        area_cm2 = area_um2 * 1e-8
        
        # Convert gext (S/cm^2) to an absolute conductance weight in microsiemens (uS)
        # The final scaling factor may need to be adjusted to match the old model's firing rate.
        # The term `rate * tau * 1e-3` approximates the average conductance.
        # Let's start with a value derived from your gext parameter.
        g_Abs_uS = config.current_state_params['gext_RE'] * area_cm2 * 1e6

        # The weight needs to be tuned. A good heuristic is to scale the absolute conductance
        # by a factor related to the average number of simultaneous events.
        # Let's start simple: the kick value.
        kick = 1.0 # From your getPoissonGating call
        
        # A reasonable weight is a fraction of the total absolute conductance. Let's start with a small value.
        # The exact value needs to be tuned to match the behavior of your old model.
        # A good starting point for the NetCon weight (in uS) is often a small number like 0.005 to 0.05.
        weight_uS = g_Abs_uS # (uS) <--- THIS IS THE KEY PARAMETER TO TUNE
        
        self.nc.weight[0] = weight_uS

        # print(f"Attached NetStim-based Poisson noise to RE cell {self.gid}")

    def createSynapses(self):
        pass

    def createInDegVars(self):
        pass
