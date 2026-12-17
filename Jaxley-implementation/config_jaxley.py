"""
Configuration parameters for the Jaxley thalamocortical network model.

Ported from NEURON-implementation/config.py to match exactly.
Supports all 6 conditions from the original model.
"""

import os
os.environ["XLA_PYTHON_CLIENT_PREALLOCATE"] = "false"
import numpy as np
import argparse

# ============================================================================
# COMMAND LINE CONFIGURATION
# ============================================================================
parser = argparse.ArgumentParser(description='Propofol Network Simulation (Jaxley)')
parser.add_argument('--condition', type=str, default='propofol',
                    choices=['wake', 'cortex_only_swo', 'propofol',
                             'disconnected_thalamus', 'propofol_mostly_c',
                             'propofol_mostly_i', 'tables_propofol'])
parser.add_argument('--table_name', type=str, default='none',
                    help='Identifier for table batch runs (e.g., table1, table2)')
parser.add_argument('--stim_type', type=str, default='none',
                    choices=['none', 'sync', 'desync'])
parser.add_argument('--stim_start', type=float, default=7500.0)  # ms
parser.add_argument('--record_voltages', action='store_true',
                    help='Flag to record continuous voltages')
parser.add_argument('--seed', type=int, default=69,
                    help='Random seed for reproducibility')
parser.add_argument('--gAMPA_PY_PY', type=float, default=None)
parser.add_argument('--gAMPA_TC_PY', type=float, default=None)
parser.add_argument('--gAMPA_PY_IN', type=float, default=None)
parser.add_argument('--gGABAA_IN_PY', type=float, default=None)
parser.add_argument('--gAMPA_TC_IN', type=float, default=None)
parser.add_argument('--output_file', type=str, default=None)
parser.add_argument('--gext', type=float, default=None)
parser.add_argument('--duration', type=float, default=30000.0,
                    help='Simulation duration in ms')
parser.add_argument('--small', action='store_true',
                    help='Use small network (Npy=10, Ninh=2, Ntc=2, Nre=2) for debugging')
parser.add_argument('--gpu', action='store_true',
                    help='Flag to run simulation on GPU')
parser.add_argument('--tpu', action='store_true',
                    help='Flag to run simulation on TPU')

args, unknown = parser.parse_known_args()

import jax
# Monkey-patch jaxley.solver_gate.save_exp to avoid jnp.clip keyword incompatibility (a_max vs max) across JAX versions
import jax.numpy as jnp
try:
    import jaxley.solver_gate
    def safe_save_exp(x, max_value=20.0):
        return jnp.exp(jnp.minimum(x, max_value))
    jaxley.solver_gate.save_exp = safe_save_exp
except ImportError:
    pass

if args.tpu:
    jax.config.update("jax_platform_name", "tpu")
    print("JAX Platform forced to: TPU")
elif args.gpu:
    jax.config.update("jax_platform_name", "gpu")
    print("JAX Platform forced to: GPU")
else:
    jax.config.update("jax_platform_name", "cpu")
    print("JAX Platform forced to: CPU")

# ============================================================================
# SIMULATION PARAMETERS  (identical to NEURON config.py)
# ============================================================================
CONDITION   = args.condition
stim_type   = args.stim_type
stim_start  = args.stim_start
stim_dur    = 100.0   # ms
record_voltages = args.record_voltages
randSeed    = args.seed
table_name  = args.table_name

duration    = args.duration   # ms
time_step   = 0.01            # ms  (NEURON default)

# Cell counts (small flag for fast debugging)
if args.small:
    Npy  = 10
    Ninh = 2
    Ntc  = 2
    Nre  = 2
else:
    Npy  = 100
    Ninh = 20
    Ntc  = 20
    Nre  = 20

N = Npy + Ninh + Ntc + Nre
threshold = -25.0  # mV, spike detection threshold

# ============================================================================
# POISSON NOISE PARAMETERS  (matching NEURON cells.py)
# ============================================================================
# For PYdr (dendrite of pyramidal cells)
baseline_PYdr = 40.0    # Hz
tau_PYdr      = 2.0     # ms (ExpSyn decay time constant)
Eext_PYdr     = 0.0     # mV (reversal potential)

# For TC cells
baseline_TC   = 40.0    # Hz
tau_TC        = 2.0     # ms
Eext_TC       = 0.0     # mV

# For RE cells
baseline_RE   = 40.0    # Hz
tau_RE        = 2.0     # ms
Eext_RE       = 0.0     # mV

# ============================================================================
# STP (Short-Term Plasticity) PARAMETERS  (matching NEURON config.py)
# ============================================================================
deprFactor   = 0.9          # depression factor
tauRes       = 400.0        # ms, recovery time constant

# ============================================================================
# CONDITION-SPECIFIC PARAMETERS  (exactly matching NEURON config.py)
# ============================================================================
_conditions = {
    'wake': {
        'gext_PYdr': 0.004e-3,
        'gext_TC':   0.004e-3,
        'gext_RE':   0.004e-3,
        'gH':        0.4e-3,
        'gKLeak':    0.001e-3,
        'gKNa':      0.1e-3,
        'gAMPA_PY_PY':  0.004e-3,
        'gNMDA_PY_PY':  0.00257e-3 * 0.4,
        'gAMPA_PY_IN':  1.0e-3 * 0.4,
        'gNMDA_PY_IN':  0.0025e-3 * 0.4,
        'gGABAA_IN_PY': 0.1e-3 * 0.4,
        'gAMPA_TC_PY':  0.004e-3,
        'gAMPA_TC_IN':  0.1e-3 * 0.4,
        'gAMPA_PY_TC':  0.4e-3 * 0.4,
        'gAMPA_PY_RE':  0.2e-3 * 0.4,
        'propoCondMult': 1,
        'propoTauMult':  1,
        'include_thalamus': True,
        'include_thalamocortical_connections': True,
    },
    'cortex_only_swo': {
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
        'propoCondMult': 1,
        'propoTauMult':  1,
        'include_thalamus': False,
        'include_thalamocortical_connections': False,
    },
    'propofol': {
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
        'gAMPA_TC_IN':  0.1e-03,
        'gAMPA_PY_TC':  0.4e-3,
        'gAMPA_PY_RE':  0.2e-3,
        'propoCondMult': 3,
        'propoTauMult':  3,
        'include_thalamus': True,
        'include_thalamocortical_connections': True,
    },
    'disconnected_thalamus': {
        'gext_PYdr': 0.005e-3,
        'gext_TC':   0.005e-3,
        'gext_RE':   0.005e-3,
        'gH':        0.005e-3,
        'gKLeak':    0.0172e-3,
        'gKNa':      1.33e-3,
        'gAMPA_PY_PY':  0.008e-3,
        'gNMDA_PY_PY':  0.00257e-3,
        'gAMPA_PY_IN':  1.0e-3,
        'gNMDA_PY_IN':  0.0025e-3,
        'gGABAA_IN_PY': 0.1e-3,
        'gAMPA_TC_PY':  0.0,
        'gAMPA_TC_IN':  0.0,
        'gAMPA_PY_TC':  0.0,
        'gAMPA_PY_RE':  0.0,
        'propoCondMult': 3,
        'propoTauMult':  3,
        'include_thalamus': True,
        'include_thalamocortical_connections': False,
    },
    'propofol_mostly_c': {
        'gext_PYdr': 0.005e-3, 'gext_TC': 0.005e-3, 'gext_RE': 0.005e-3,
        'gH': 0.005e-3, 'gKLeak': 0.0172e-3, 'gKNa': 1.33e-3,
        'gAMPA_PY_PY':  0.002e-3,
        'gNMDA_PY_PY':  0.00257e-3,
        'gAMPA_PY_IN':  1.0e-3, 'gNMDA_PY_IN': 0.0025e-3,
        'gGABAA_IN_PY': 0.1e-3,
        'gAMPA_TC_PY':  0.002e-3,
        'gAMPA_TC_IN':  0.1e-3, 'gAMPA_PY_TC': 0.4e-3, 'gAMPA_PY_RE': 0.2e-3,
        'propoCondMult': 3, 'propoTauMult': 3,
        'include_thalamus': True, 'include_thalamocortical_connections': True,
    },
    'propofol_mostly_i': {
        'gext_PYdr': 0.005e-3, 'gext_TC': 0.005e-3, 'gext_RE': 0.005e-3,
        'gH': 0.005e-3, 'gKLeak': 0.0172e-3, 'gKNa': 1.33e-3,
        'gAMPA_PY_PY':  0.008e-3,
        'gNMDA_PY_PY':  0.00257e-3,
        'gAMPA_PY_IN':  1.0e-3, 'gNMDA_PY_IN': 0.0025e-3,
        'gGABAA_IN_PY': 0.1e-3,
        'gAMPA_TC_PY':  0.008e-3,
        'gAMPA_TC_IN':  0.1e-3, 'gAMPA_PY_TC': 0.4e-3, 'gAMPA_PY_RE': 0.2e-3,
        'propoCondMult': 3, 'propoTauMult': 3,
        'include_thalamus': True, 'include_thalamocortical_connections': True,
    },
}

if CONDITION == 'tables_propofol':
    current_state_params = dict(_conditions['propofol'])
else:
    current_state_params = dict(_conditions[CONDITION])

# ============================================================================
# COMMAND-LINE OVERRIDES
# ============================================================================
if args.gAMPA_PY_IN is not None:
    current_state_params['gAMPA_PY_IN'] = args.gAMPA_PY_IN
if args.gGABAA_IN_PY is not None:
    current_state_params['gGABAA_IN_PY'] = args.gGABAA_IN_PY
if args.gAMPA_TC_IN is not None:
    current_state_params['gAMPA_TC_IN'] = args.gAMPA_TC_IN
if args.gAMPA_TC_PY is not None:
    current_state_params['gAMPA_TC_PY'] = args.gAMPA_TC_PY
if args.gAMPA_PY_PY is not None:
    current_state_params['gAMPA_PY_PY'] = args.gAMPA_PY_PY
if args.gext is not None:
    current_state_params['gext_PYdr'] = args.gext
    current_state_params['gext_TC']   = args.gext
    current_state_params['gext_RE']   = args.gext

# ============================================================================
# SUMMARY PRINT
# ============================================================================
print("=" * 70)
print(f"SIMULATION CONDITION: {CONDITION.upper()}")
print("=" * 70)
print(f"  Network size:  Npy={Npy}, Ninh={Ninh}, Ntc={Ntc}, Nre={Nre}  (N={N})")
print(f"  Duration:      {duration} ms,  dt={time_step} ms")
print(f"  Include thalamus: {current_state_params['include_thalamus']}")
print(f"  Include TC connections: {current_state_params['include_thalamocortical_connections']}")
print(f"  gext_PYdr:  {current_state_params['gext_PYdr']:.6e}")
print(f"  gH:         {current_state_params['gH']:.6e}")
print(f"  gKLeak:     {current_state_params['gKLeak']:.6e}")
print(f"  gKNa:       {current_state_params['gKNa']:.6e}")
print(f"  propoCondMult: {current_state_params['propoCondMult']}")
print(f"  propoTauMult:  {current_state_params['propoTauMult']}")
print(f"  Seed:       {randSeed}")
print("=" * 70)
