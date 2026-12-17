"""
network.py — Brian2 Thalamocortical Network
============================================
Defines the Net class, which assembles all NeuronGroups, Synapses, and
monitors; runs the simulation; and provides methods to plot raster plots,
print spike rates, and save data to disk.

Mirrors the structure of the NEURON network.py as closely as possible so
that post-processing and analysis scripts (HMM classifier, table scripts,
etc.) can operate on identical data formats from both simulators.
"""

import os
import pickle
from datetime import datetime

import numpy as np
import matplotlib
matplotlib.use('Agg')           # non-interactive backend for cluster use
import matplotlib.pyplot as plt
import brian2 as b2

import config
import cells
import synapses

class Net:
    """
    Full thalamocortical network for propofol anaesthesia modelling.

    Usage
    -----
    >>> net = Net()
    >>> net.run()
    >>> net.plotRaster()
    >>> net.printSpikeRates()
    >>> net.saveData()
    """

    def __init__(self):
        self.params = config.current_state_params
        self.include_cortex = True # Cortex is always included in this model
        self._build()

    # =========================================================================
    # NETWORK CONSTRUCTION
    # =========================================================================

    def _build(self):
        """Instantiate all groups, synapses, and monitors."""
        p = self.params

        # Create Neuron Groups
        if self.include_cortex:
            self.PY_group, self.poisson_stim_PY, self.poisson_syn_PY = cells.make_PY_group(self.params)
            self.IN_group = cells.make_IN_group(self.params)

        if p['include_thalamus']:
            (self.TC_group,
             self.poisson_stim_TC,
             self.poisson_syn_TC) = cells.make_TC_group(p)

            (self.RE_group,
             self.poisson_stim_RE,
             self.poisson_syn_RE) = cells.make_RE_group(p)

        # --- Compartmental / non-synaptic connections ---
        if self.include_cortex:
            self.IAMPA_PYso_PYdr = synapses.make_IAMPA_PYso_PYdr(self.PY_group, self.PY_group, self.params)
            self.INMDA_PYso_PYdr = synapses.make_INMDA_PYso_PYdr(self.PY_group, self.PY_group, self.params)
            self.IAMPA_PYso_IN   = synapses.make_IAMPA_PYso_IN(self.PY_group, self.IN_group, self.params)
            self.INMDA_PYso_IN   = synapses.make_INMDA_PYso_IN(self.PY_group, self.IN_group, self.params)
            self.IGABAA_IN_PYso  = synapses.make_IGABAA_IN_PYso(self.IN_group, self.PY_group, self.params)
            self.IGABAA_IN_IN    = synapses.make_IGABAA_IN_IN(self.IN_group, p)

        # --- Intrathalamic & thalamocortical synapses ---
        if p['include_thalamus']:
            self.IAMPA_TC_RE    = synapses.make_IAMPA_TC_RE(
                self.TC_group, self.RE_group, p)
            self.IGABAA_RE_RE   = synapses.make_IGABAA_RE_RE(
                self.RE_group, p)
            self.IGABAA_RE_TC   = synapses.make_IGABAA_RE_TC(
                self.RE_group, self.TC_group, p)
            self.IGABAB_RE_TC   = synapses.make_IGABAB_RE_TC(
                self.RE_group, self.TC_group, p)

        if p['include_thalamocortical_connections']:
            self.IAMPA_TC_PYdr = synapses.make_IAMPA_TC_PYdr(self.TC_group, self.PY_group, self.params)
            self.IAMPA_TC_IN   = synapses.make_IAMPA_TC_IN(self.TC_group, self.IN_group, self.params)
            self.IAMPA_PYso_TC = synapses.make_IAMPA_PYso_TC(self.PY_group, self.TC_group, self.params)
            self.IAMPA_PYso_RE = synapses.make_IAMPA_PYso_RE(self.PY_group, self.RE_group, self.params)

        # --- Spike and state monitors ---
        self._create_monitors()

        # --- External Stimulus ---
        self._createStims()

        # --- Assemble the Brian2 Network ---
        self._assemble_network()

    def _create_monitors(self):
        """Create spike monitors and (optionally) voltage state monitors."""
        # Spike monitors
        if self.include_cortex:
            self.PY_spikemon = b2.SpikeMonitor(self.PY_group)
            self.IN_spikemon = b2.SpikeMonitor(self.IN_group)
            
            # Record both v_soma and v_dend for the PY group
            self.PY_monitor = b2.StateMonitor(self.PY_group, ['v_soma', 'v_dend'], record=True, dt=config.record_interval)
            self.IN_monitor = b2.StateMonitor(self.IN_group, 'v', record=True, dt=config.record_interval)
            
        if self.params['include_thalamus']:
            self.TC_spikemon = b2.SpikeMonitor(self.TC_group, name='TC_spikemon')
            self.RE_spikemon = b2.SpikeMonitor(self.RE_group, name='RE_spikemon')
            self.TC_monitor = b2.StateMonitor(self.TC_group, 'v', record=True, dt=config.record_interval, name='TC_monitor')
            self.RE_monitor = b2.StateMonitor(self.RE_group, 'v', record=True, dt=config.record_interval, name='RE_monitor')

    def _createStims(self):
        """Configure external current stimulus for Pyramidal cells."""
        if not self.include_cortex:
            return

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
        self.PY_group.namespace['stim_func'] = stim_func
        
        if config.stim_type == 'none':
            self.PY_group.J_ext_scale = 0.0
        elif config.stim_type == 'sync':
            self.PY_group.J_ext_scale = 1.0
        elif config.stim_type == 'desync':
            scales = np.zeros(config.Npy)
            for i in range(config.Npy):
                # Ensure parallel reproducibility mirroring NEURON
                np.random.seed(int(i + config.randSeed))
                scales[i] = np.random.uniform(-1.0, 1.0)
            self.PY_group.J_ext_scale = scales


    def _assemble_network(self):
        """Collect all Brian2 objects into a single Network instance."""
        objs = []
        if self.include_cortex:
            objs.extend([
                self.PY_group, self.IN_group,
                self.poisson_stim_PY, self.poisson_syn_PY,
                self.IAMPA_PYso_PYdr, self.INMDA_PYso_PYdr,
                self.IAMPA_PYso_IN, self.INMDA_PYso_IN,
                self.IGABAA_IN_PYso, self.IGABAA_IN_IN,
                self.PY_spikemon, self.IN_spikemon,
                self.PY_monitor, self.IN_monitor
            ])

        if self.params['include_thalamus']:
            objs += [
                self.TC_group, self.RE_group,
                self.poisson_stim_TC, self.poisson_syn_TC,
                self.poisson_stim_RE, self.poisson_syn_RE,
                self.IAMPA_TC_RE,   self.IGABAA_RE_RE,
                self.IGABAA_RE_TC,  self.IGABAB_RE_TC,
                self.TC_spikemon,   self.RE_spikemon,
                self.TC_monitor,    self.RE_monitor
            ]

        if self.params['include_thalamocortical_connections']:
            objs += [
                self.IAMPA_TC_PYdr, self.IAMPA_TC_IN,
                self.IAMPA_PYso_TC, self.IAMPA_PYso_RE,
            ]

        self.network = b2.Network(*objs)

    # =========================================================================
    # SIMULATION EXECUTION
    # =========================================================================

    def run(self):
        print(f"\nRunning simulation for {config.duration / b2.ms:.0f} ms ...")
        b2.seed(0)
        self.network.run(config.duration)
        b2.device.build(
            directory=config.standalone_dir,
            compile=True,
            run=True,
            clean=True
        )
        print("Simulation complete.\n")

    # =========================================================================
    # ANALYSIS HELPERS
    # =========================================================================

    def _get_spike_arrays(self):
        """
        Return flat (t_ms, gid) arrays for every cell type, ordered to match
        the NEURON gid numbering convention.
        """
        t_all, id_all = [], []
        def _add(mon, offset):
            t_all.extend((mon.t / b2.ms).tolist())
            id_all.extend((np.array(mon.i) + offset).tolist())
        
        if self.include_cortex:
            _add(self.PY_spikemon, 0)
            _add(self.IN_spikemon, config.Npy)
            
        if self.params['include_thalamus']:
            _add(self.TC_spikemon, config.Npy + config.Ninh)
            _add(self.RE_spikemon, config.Npy + config.Ninh + config.Ntc)

        order   = np.argsort(t_all)
        t_arr   = np.array(t_all)[order]
        id_arr  = np.array(id_all)[order]
        return t_arr, id_arr

    # =========================================================================
    # PLOTTING
    # =========================================================================

    def plotRaster(self, output_dir='results'):
        print('Plotting raster ...')
        
        # 1. Fetch the flat arrays exactly as NEURON formats them
        tVecAll_arr, idVecAll_arr = self._get_spike_arrays()
        tVecAll = tVecAll_arr.tolist()
        idVecAll = idVecAll_arr.tolist()

        # 2. Local variables for NEURON parity
        Npy = config.Npy
        Ninh  = config.Ninh
        Ntc   = config.Ntc
        Nre   = config.Nre
        N     = Npy + Ninh + Ntc + Nre

        # Indices for each cell type based on their ID ranges
        py_indices = [i for i, val in enumerate(idVecAll) if val < Npy]
        inh_indices = [i for i, val in enumerate(idVecAll) if Npy <= val < Npy + Ninh]
        if self.params['include_thalamus']:
            tc_indices = [i for i, val in enumerate(idVecAll) if Npy + Ninh <= val < Npy + Ninh + Ntc]
            re_indices = [i for i, val in enumerate(idVecAll) if Npy + Ninh + Ntc <= val < N]

        # Spike times and IDs for each cell type
        py_tVec = [tVecAll[i] for i in py_indices]
        py_id = [idVecAll[i] for i in py_indices]
        inh_tVec = [tVecAll[i] for i in inh_indices]
        inh_id = [idVecAll[i] for i in inh_indices]
        if self.params['include_thalamus']:
            tc_tVec = [tVecAll[i] for i in tc_indices]
            tc_id = [idVecAll[i] for i in tc_indices]
            re_tVec = [tVecAll[i] for i in re_indices]
            re_id = [idVecAll[i] for i in re_indices]

        if self.params['include_thalamus']:
            # Create subplots: 4 rows (one per cell type), 1 column, share x-axis
            fig, axes = plt.subplots(4, 1, figsize=(9.6, 10.8), sharex=True, constrained_layout=True)
            cell_types = [
                (py_tVec, py_id, 'black', 'PY'),
                (inh_tVec, inh_id, 'black', 'IN'),
                (tc_tVec, tc_id, 'black', 'TC'),
                (re_tVec, re_id, 'black', 'RE')
            ]
            id_ranges = [
                (0, Npy),  
                (Npy, Npy + Ninh),  
                (Npy + Ninh, Npy + Ninh + Ntc),  
                (Npy + Ninh + Ntc, N)  
            ]
        else:
            fig, axes = plt.subplots(2, 1, figsize=(9.6, 6.48), sharex=True, constrained_layout=True)
            cell_types = [
                (py_tVec, py_id, 'black', 'PY'),
                (inh_tVec, inh_id, 'black', 'IN')
            ]
            id_ranges = [
                (0, Npy),  
                (Npy, Npy + Ninh)  
            ]

        # Plot each cell type in its subplot
        for ax, (tVec, ids, color, label), (id_min, id_max) in zip(axes, cell_types, id_ranges):
            # Group spike times by cell ID for eventplot (bars)
            spike_dict = {}
            for t, cell_id in zip(tVec, ids):
                t_sec = t / 1000.0
                if cell_id not in spike_dict:
                    spike_dict[cell_id] = []
                spike_dict[cell_id].append(t_sec)

            # Plot bars using eventplot, but only if there are spikes
            spike_times = [spike_dict[cell_id] for cell_id in sorted(spike_dict.keys())]
            cell_ids = sorted(spike_dict.keys())
            
            if spike_times:  # Check if there are any spikes to plot
                # Plot bars
                ax.eventplot(spike_times, lineoffsets=cell_ids, colors=color, linelengths=0.9, linewidths=0.3)
            else:
                # If no spikes, add a text annotation
                ax.text(0.5, 0.5, 'No spikes', horizontalalignment='center', verticalalignment='center', transform=ax.transAxes, color='gray')

            # Set y-axis limits and invert (0 at top, max at bottom)
            ax.set_ylim(id_min, id_max)
            ax.invert_yaxis()
            ax.set_ylabel(f'{label}')

        # Set x-axis label on the bottom subplot
        axes[-1].set_xlabel('Time (s)')

        # Set x-axis limits for all subplots
        if tVecAll:
            for ax in axes:
                ax.set_xlim(0, 1.01 * max(tVecAll) / 1000.0)
        
        # --- Save and close ---
        
        os.makedirs(output_dir, exist_ok=True)
        
        base_filename = f'raster_plot_{config.CONDITION}'
        if config.stim_type != 'none':
            base_filename += f'_{config.stim_type}'
            
        filepath = os.path.join(output_dir, f'{base_filename}.png')
        plt.savefig(filepath, dpi=300, bbox_inches='tight', facecolor='white', edgecolor='none')
        plt.savefig(filepath.replace('.png', '.pdf'), bbox_inches='tight')
        plt.close()
        
        print(f'Raster saved: {filepath}')

    def plotVoltageTrace(self, cell_type, cell_idx=0, ax=None, output_dir=None):
        """
        Plots the voltage trace of a single cell.
        """
        if ax is None:
            fig, ax = plt.subplots(figsize=(10, 4))
            show_plot = True if output_dir is None else False
        else:
            show_plot = False

        if cell_type == 'PY':
            t = self.PY_monitor.t / b2.ms
            v_soma = self.PY_monitor.v_soma[cell_idx] / b2.mV
            v_dend = self.PY_monitor.v_dend[cell_idx] / b2.mV
            ax.plot(t, v_soma, label=f'PY[{cell_idx}] Soma', color='black', linewidth=0.5)
            ax.plot(t, v_dend, label=f'PY[{cell_idx}] Dend', color='blue', linewidth=0.5, linestyle='--', alpha=0.7)
        elif cell_type == 'IN':
            t = self.IN_monitor.t / b2.ms
            v = self.IN_monitor.v[cell_idx] / b2.mV
            ax.plot(t, v, label=f'IN[{cell_idx}]', color='red', linewidth=0.5)
        elif cell_type == 'TC':
            t = self.TC_monitor.t / b2.ms
            v = self.TC_monitor.v[cell_idx] / b2.mV
            ax.plot(t, v, label=f'TC[{cell_idx}]', color='green', linewidth=0.5)
        elif cell_type == 'RE':
            t = self.RE_monitor.t / b2.ms
            v = self.RE_monitor.v[cell_idx] / b2.mV
            ax.plot(t, v, label=f'RE[{cell_idx}]', color='purple', linewidth=0.5)
            
        ax.set_xlabel('Time (ms)')
        ax.set_ylabel('Voltage (mV)')
        ax.legend(loc='upper right')
            
        if show_plot:
            plt.show()
        elif output_dir is not None:
            os.makedirs(output_dir, exist_ok=True)
            filepath = os.path.join(output_dir, f'voltage_trace_{cell_type}_{cell_idx}_{config.CONDITION}.png')
            ax.figure.savefig(filepath, dpi=300, bbox_inches='tight', facecolor='white', edgecolor='none')
            plt.close(ax.figure)
            print(f'Voltage trace saved: {filepath}')

    # =========================================================================
    # SPIKE RATE REPORTING
    # =========================================================================

    def printSpikeRates(self):
        """Print mean population firing rates for each cell type."""
        sim_s = config.duration / b2.second

        populations = []
        if self.include_cortex:
            populations.extend([
                ('PY', self.PY_spikemon, config.Npy),
                ('IN', self.IN_spikemon, config.Ninh),
            ])
        if self.params['include_thalamus']:
            populations.extend([
                ('TC', self.TC_spikemon, config.Ntc),
                ('RE', self.RE_spikemon, config.Nre),
            ])

        print('\n--- Population Firing Rates ---')
        for name, mon, n_cells in populations:
            n_spikes = len(mon.i)
            rate     = n_spikes / (n_cells * sim_s) if n_cells > 0 else 0.0
            print(f'  {name:5s}: {rate:7.3f} Hz  ({n_spikes} spikes, {n_cells} cells)')
        print()

    # =========================================================================
    # DATA SAVING
    # =========================================================================

    def saveData(self, output_base_dir=os.path.join('results', 'data')):
        print(f'Saving data for condition: {config.CONDITION} ...')

        t_arr, id_arr = self._get_spike_arrays()

        data = {
            'network_params': {
                'Npy'          : config.Npy,
                'Ninh'         : config.Ninh,
                'Ntc'          : config.Ntc,
                'Nre'          : config.Nre,
                'condition'    : config.CONDITION,
                'stim_type'    : config.stim_type,
                'stim_start'   : config.stim_start,
                'stim_dur'     : config.stim_dur,
                'seed'         : config.randSeed,
                'gAMPA_PY_PY'  : self.params['gAMPA_PYso_PYdr'],
                'gAMPA_TC_PY'  : self.params['gAMPA_TC_PYdr'],
                'recorded_voltages': config.record_voltages,
            },
            'spikes': {
                'tVec' : t_arr.tolist(),
                'idVec': id_arr.tolist(),
            },
        }

        if config.record_voltages and self.include_cortex:
            all_voltages = {}
            # 1. PY cells (GIDs 0 to Npy-1)
            for idx in range(config.Npy):
                all_voltages[idx] = self.PY_monitor.v_soma[idx] / b2.mV

            # 2. IN cells (GIDs Npy to Npy + Ninh - 1)
            for idx in range(config.Ninh):
                gid = config.Npy + idx
                all_voltages[gid] = self.IN_monitor.v[idx] / b2.mV

            # 3. Thalamic cells (if included)
            if self.params['include_thalamus']:
                # TC cells (GIDs Npy + Ninh to Npy + Ninh + Ntc - 1)
                for idx in range(config.Ntc):
                    gid = config.Npy + config.Ninh + idx
                    all_voltages[gid] = self.TC_monitor.v[idx] / b2.mV
                
                # RE cells (GIDs Npy + Ninh + Ntc to Npy + Ninh + Ntc + Nre - 1)
                for idx in range(config.Nre):
                    gid = config.Npy + config.Ninh + config.Ntc + idx
                    all_voltages[gid] = self.RE_monitor.v[idx] / b2.mV

            eeg_signal = np.zeros(len(self.PY_monitor.t))
            for idx in range(config.Npy):
                v_trace = self.PY_monitor.v_dend[idx] / b2.mV
                eeg_signal += v_trace

            data['voltages'] = all_voltages
            data['eeg'] = {
                'time'  : self.PY_monitor.t / b2.ms,
                'signal': eeg_signal,
            }
            print(' -> Included full voltage arrays and computed EEG proxy.')
        else:
            print(' -> Included minimal raster data only.')

        # 3. Create directory structure and save
        if hasattr(config.args, 'output_file') and config.args.output_file is not None:
            filepath = config.args.output_file
            parent_dir = os.path.dirname(filepath)
            if parent_dir:
                os.makedirs(parent_dir, exist_ok=True)
        else:
            stim_subfolder = 'no_stimulus' if config.stim_type == 'none' else 'stimulus'
            condition_dir = os.path.join(output_base_dir, config.CONDITION, stim_subfolder)
            os.makedirs(condition_dir, exist_ok=True)

            timestamp = datetime.now().strftime('%Y%m%d_%H%M%S')
            if config.args.table_name in ('table1', 'table2'):
                gTC = f"{self.params['gAMPA_TC_PYdr']*1e3:.4f}"
                gPY = f"{self.params['gAMPA_PYso_PYdr']*1e3:.4f}"
                filename = (f"sim_{config.args.table_name}"
                            f"_gTC_{gTC}_gPY_{gPY}_seed_{config.randSeed}.pkl")
            else:
                prefix = 'sim' if config.CONDITION in ['propofol_mostly_c', 'propofol_mostly_i'] else 'sim_data'
                filename = f"{prefix}_{config.CONDITION}"
                if config.stim_type != 'none':
                    filename += f"_{config.stim_type}_{int(config.stim_start)}"
                filename += f"_{timestamp}.pkl"

            filepath = os.path.join(condition_dir, filename)
        with open(filepath, 'wb') as fh:
            pickle.dump(data, fh)
        print(f'Data saved → {filepath}')
        return filepath
