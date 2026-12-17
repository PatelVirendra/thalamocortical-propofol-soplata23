import numpy as np

# ============================================================================
# 1. PARAMETER NAMES (10-dimensional parameter set, index order hard-wired)
# ============================================================================
PARAM_NAMES = [
    'gAMPA_PY_IN',   # Index 0 (Active / Free)
    'gGABAA_IN_PY',  # Index 1 (Active / Free)
    'gAMPA_TC_IN',   # Index 2 (Active / Free)
    'gAMPA_TC_PY',   # Index 3 (Active / Free)
    'gAMPA_PY_PY',   # Index 4 (Active / Free)
    'gAMPA_PY_TC',   # Index 5 (Frozen at default)
    'gAMPA_PY_RE',   # Index 6 (Frozen at default)
    'gAMPA_TC_RE',   # Index 7 (Frozen at default)
    'gGABAA_RE_TC',  # Index 8 (Frozen at default)
    'gGABAA_RE_RE',  # Index 9 (Frozen at default)
]

NUM_PARAMS = len(PARAM_NAMES)

# Active (free) vs Frozen parameter indices and names
FREE_PARAMS = [0, 1, 2, 3, 4]
FROZEN_PARAMS = [5, 6, 7, 8, 9]

FREE_PARAM_NAMES = [PARAM_NAMES[i] for i in FREE_PARAMS]
FROZEN_PARAM_NAMES = [PARAM_NAMES[i] for i in FROZEN_PARAMS]

# ============================================================================
# 2. PARAMETER DEFAULTS (log10 of published conductance in S/cm2)
# ============================================================================
PARAM_DEFAULTS = np.array([
    -3.000,                  # 0: gAMPA_PY_IN   (1.0e-3 S/cm2)
    -4.000,                  # 1: gGABAA_IN_PY  (0.1e-3 S/cm2)
    -4.000,                  # 2: gAMPA_TC_IN   (0.1e-3 S/cm2)
    -5.30103,                # 3: gAMPA_TC_PY   (0.005e-3 S/cm2)
    -5.30103,                # 4: gAMPA_PY_PY   (0.005e-3 S/cm2)
    -3.39794,                # 5: gAMPA_PY_TC   (0.4e-3 S/cm2)
    -3.69897,                # 6: gAMPA_PY_RE   (0.2e-3 S/cm2)
    -3.39794,                # 7: gAMPA_TC_RE   (0.4e-3 S/cm2)
    -4.000,                  # 8: gGABAA_RE_TC  (0.1e-3 S/cm2)
    -4.000,                  # 9: gGABAA_RE_RE  (0.1e-3 S/cm2)
], dtype=np.float32)

# ============================================================================
# 3. PARAMETER BOUNDS (log10 space)
# ============================================================================
PARAM_BOUNDS = np.array([
    [-5.0, -2.0],  # 0: gAMPA_PY_IN
    [-5.0, -3.0],  # 1: gGABAA_IN_PY
    [-5.0, -3.0],  # 2: gAMPA_TC_IN
    [-6.0, -4.0],  # 3: gAMPA_TC_PY
    [-6.0, -4.0],  # 4: gAMPA_PY_PY
    [-5.0, -3.0],  # 5: gAMPA_PY_TC   (Frozen)
    [-5.0, -3.0],  # 6: gAMPA_PY_RE   (Frozen)
    [-5.0, -3.0],  # 7: gAMPA_TC_RE   (Frozen)
    [-5.0, -3.0],  # 8: gGABAA_RE_TC  (Frozen)
    [-5.0, -3.0],  # 9: gGABAA_RE_RE  (Frozen)
], dtype=np.float32)

# ============================================================================
# 4. ORIGINAL MODEL REFERENCE TARGET RATES (Soplata et al. 2023 baseline)
# ============================================================================
ORIGINAL_MODEL_REF_RATES = {
    'PY_I': 6.32,  'PY_C': 7.46,
    'IN_I': 15.55, 'IN_C': 29.95,
    'TC_I': 3.23,  'TC_C': 16.22,
    'RE_I': 23.01, 'RE_C': 49.30,
}

# ============================================================================
# 5. STATE DETECTION CONFIGURATION
# ============================================================================
# Sliding window TC spike gap analysis with 600 ms dwell-time debounce filter
STATE_DETECTION_CONFIG = {
    'window_size_ms': 1500.0,       # Sliding window size for TC spike gap calculation
    'step_size_ms': 200.0,          # Sliding step size
    'gap_threshold_ms': 200.0,      # TC spike gap threshold: gap <= 200ms -> C-state
    'dwell_time_ms': 600.0,         # Minimum state persistence filter
}

# Canonical analysis windows for I-state (7.5 - 10.0 s) and C-state (20.0 - 22.5 s)
I_WIN_MS = (7500.0, 10000.0)
C_WIN_MS = (20000.0, 22500.0)

# ============================================================================
# 6. UNIFIED OPTIMIZATION FEATURES & LOSS CONFIGURATION
# ============================================================================
OPTIMIZATION_FEATURES = {
    # 1. Point Spike Rate Targets (Matched to ORIGINAL_MODEL_REF_RATES)
    'r_spikes': {
        'name': 'r_spikes',
        'target_rates': ORIGINAL_MODEL_REF_RATES,
        'weight_I': 1.5,
        'weight_C': 1.5,
        'weight_quad': 1.0,
    },
    # 2. State-Specific Fast/Slow Spectral Ratio (log-norm)
    'RMS_fast_slow': {
        'name': 'RMS_fast_slow',
        'I_band': [0.05, 0.25],
        'C_band': [0.60, 1.40],
        'norm': 'LOG',
        'weight': 2.0,
    },
    # 3. Absolute Slow-Wave EEG RMS Amplitude in I-State (mV, log-norm)
    'RMS_slow_I': {
        'name': 'RMS_slow_I',
        'band': [250.0, 450.0],
        'norm': 'LOG',
        'weight': 1.5,
    },
    # 4. Absolute Slow-Wave EEG RMS Amplitude in C-State (mV, log-norm)
    'RMS_slow_C': {
        'name': 'RMS_slow_C',
        'band': [50.0, 150.0],
        'norm': 'LOG',
        'weight': 1.5,
    },
    # 5. Inter-State Slow-Wave EEG Amplitude Ratio (log-norm)
    'RMS_slow_I_C': {
        'name': 'RMS_slow_I_C',
        'band': [2.5, 4.5],
        'norm': 'LOG',
        'weight': 2.0,
    },
}

# ============================================================================
# 7. DIAGNOSTIC / POST-HOC VALIDATION FEATURES (NOT IN TRAINING LOSS)
# ============================================================================
VALIDATION_FEATURES = {
    # 6. Whole-Simulation State C Occupancy Fraction (lin-norm, diagnostic only)
    'state_C_fraction': {
        'name': 'state_C_fraction',
        'band': [0.25, 0.65],
        'norm': 'LIN',
        'weight': 0.0,
    },
    # 7. Whole-Simulation Confirmed State Transitions (lin-norm, diagnostic only)
    'n_transitions': {
        'name': 'n_transitions',
        'band': [1.0, 3.0],
        'norm': 'LIN',
        'weight': 0.0,
    },
}
