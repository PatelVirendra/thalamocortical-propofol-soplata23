#!/usr/bin/env python
"""
Verification script for cross-framework optimization consistency.
Asserts that all 4 optimizer scripts reference the exact same target constants
from optimization_targets.py, and validates bound definitions and feature specifications.
"""

import sys
import os
import numpy as np

# Ensure optimization directory is in path
sys.path.append(os.path.dirname(os.path.abspath(__file__)))

import optimization_targets as targets
from optimization_targets import (
    PARAM_NAMES,
    NUM_PARAMS,
    FREE_PARAMS,
    FROZEN_PARAMS,
    FREE_PARAM_NAMES,
    FROZEN_PARAM_NAMES,
    PARAM_DEFAULTS,
    PARAM_BOUNDS,
    ORIGINAL_MODEL_REF_RATES,
    OPTIMIZATION_FEATURES,
    VALIDATION_FEATURES,
    STATE_DETECTION_CONFIG,
    I_WIN_MS,
    C_WIN_MS,
)

import optimize_neuron_ga
import optimize_brian2_ga
import optimize_jaxley_ga
import optimize_jaxley_gd


def verify_all():
    print("=" * 80)
    print("OPTIMIZATION CONSISTENCY VERIFICATION — UNIFIED PIPELINE")
    print("=" * 80)

    # 1. Parameter Names & Dimensions
    assert len(PARAM_NAMES) == 10, f"Expected 10 parameter names, got {len(PARAM_NAMES)}"
    assert NUM_PARAMS == 10, f"Expected NUM_PARAMS == 10, got {NUM_PARAMS}"
    assert FREE_PARAMS == [0, 1, 2, 3, 4], f"Unexpected FREE_PARAMS: {FREE_PARAMS}"
    assert FROZEN_PARAMS == [5, 6, 7, 8, 9], f"Unexpected FROZEN_PARAMS: {FROZEN_PARAMS}"
    assert len(FREE_PARAM_NAMES) == 5, f"Unexpected FREE_PARAM_NAMES: {FREE_PARAM_NAMES}"
    assert len(FROZEN_PARAM_NAMES) == 5, f"Unexpected FROZEN_PARAM_NAMES: {FROZEN_PARAM_NAMES}"
    print(f"[SUCCESS] PARAM_NAMES has 10 elements (5 Free, 5 Frozen)")
    print(f"  Free:   {FREE_PARAM_NAMES}")
    print(f"  Frozen: {FROZEN_PARAM_NAMES}")

    # 2. Check imports across all 4 optimizer modules
    modules = [
        ('optimize_neuron_ga', optimize_neuron_ga),
        ('optimize_brian2_ga', optimize_brian2_ga),
        ('optimize_jaxley_ga', optimize_jaxley_ga),
        ('optimize_jaxley_gd', optimize_jaxley_gd),
    ]

    for name, mod in modules:
        assert mod.PARAM_NAMES is PARAM_NAMES, f"{name}.PARAM_NAMES is not shared instance!"
        assert mod.FREE_PARAMS == FREE_PARAMS, f"{name}.FREE_PARAMS mismatch!"
        assert mod.FROZEN_PARAMS == FROZEN_PARAMS, f"{name}.FROZEN_PARAMS mismatch!"
        assert np.array_equal(mod.PARAM_DEFAULTS, PARAM_DEFAULTS), f"{name}.PARAM_DEFAULTS mismatch!"
        assert np.array_equal(mod.PARAM_BOUNDS, PARAM_BOUNDS), f"{name}.PARAM_BOUNDS mismatch!"
        assert mod.ORIGINAL_MODEL_REF_RATES is ORIGINAL_MODEL_REF_RATES, f"{name}.ORIGINAL_MODEL_REF_RATES mismatch!"
        assert mod.OPTIMIZATION_FEATURES is OPTIMIZATION_FEATURES, f"{name}.OPTIMIZATION_FEATURES mismatch!"
        print(f"[SUCCESS] {name} uses shared PARAM_NAMES, FREE_PARAMS, and OPTIMIZATION_FEATURES")

    # 3. Check Shared Bounds Shape & Relaxed gAMPA_PY_IN Headroom
    assert PARAM_BOUNDS.shape == (10, 2), f"PARAM_BOUNDS shape error: {PARAM_BOUNDS.shape}"
    assert np.allclose(PARAM_BOUNDS[0], [-5.0, -2.0]), f"PARAM_BOUNDS[0] must be [-5.0, -2.0], got {PARAM_BOUNDS[0]}"
    assert not hasattr(targets, 'PARAM_BOUNDS_GD'), "PARAM_BOUNDS_GD must be removed!"
    assert not hasattr(targets, 'LAMBDA'), "Dead hyperparameter LAMBDA must be removed!"
    print("[SUCCESS] Shared PARAM_BOUNDS validated across all 4 optimizers (gAMPA_PY_IN=[-5.0, -2.0], shape=(10, 2))")

    # 4. Check Original Model Reference Target Rates
    expected_rate_keys = ['PY_I', 'PY_C', 'IN_I', 'IN_C', 'TC_I', 'TC_C', 'RE_I', 'RE_C']
    for k in expected_rate_keys:
        assert k in ORIGINAL_MODEL_REF_RATES, f"Missing rate target key: {k}"
        assert ORIGINAL_MODEL_REF_RATES[k] > 0.0, f"Non-positive rate target: {ORIGINAL_MODEL_REF_RATES[k]}"
    print(f"[SUCCESS] ORIGINAL_MODEL_REF_RATES contains all 8 point targets: {ORIGINAL_MODEL_REF_RATES}")

    # 5. Check Optimization & Validation Features Specifications
    expected_opt_weights = {
        'r_spikes': (1.5, 1.5, 1.0),
        'RMS_fast_slow': 2.0,
        'RMS_slow_I': 1.5,
        'RMS_slow_C': 1.5,
        'RMS_slow_I_C': 2.0,
    }
    assert set(OPTIMIZATION_FEATURES.keys()) == set(expected_opt_weights.keys()), (
        f"Unexpected OPTIMIZATION_FEATURES keys: {list(OPTIMIZATION_FEATURES.keys())}"
    )
    assert (
        OPTIMIZATION_FEATURES['r_spikes']['weight_I'],
        OPTIMIZATION_FEATURES['r_spikes']['weight_C'],
        OPTIMIZATION_FEATURES['r_spikes']['weight_quad'],
    ) == expected_opt_weights['r_spikes']
    for k in ('RMS_fast_slow', 'RMS_slow_I', 'RMS_slow_C', 'RMS_slow_I_C'):
        assert OPTIMIZATION_FEATURES[k]['weight'] == expected_opt_weights[k], f"Weight mismatch for {k}"

    assert set(VALIDATION_FEATURES.keys()) == {'state_C_fraction', 'n_transitions'}
    assert VALIDATION_FEATURES['state_C_fraction']['weight'] == 0.0
    assert VALIDATION_FEATURES['n_transitions']['weight'] == 0.0
    print("[SUCCESS] OPTIMIZATION_FEATURES (5 training terms) and VALIDATION_FEATURES (2 diagnostic terms) verified")

    # 6. Check Analysis Windows
    assert I_WIN_MS == (7500.0, 10000.0), f"Unexpected I_WIN_MS: {I_WIN_MS}"
    assert C_WIN_MS == (20000.0, 22500.0), f"Unexpected C_WIN_MS: {C_WIN_MS}"
    print(f"[SUCCESS] Analysis windows validated: I={I_WIN_MS} ms, C={C_WIN_MS} ms")

    # 7. Check State Detection Config
    assert STATE_DETECTION_CONFIG['window_size_ms'] == 1500.0
    assert STATE_DETECTION_CONFIG['step_size_ms'] == 200.0
    assert STATE_DETECTION_CONFIG['gap_threshold_ms'] == 200.0
    assert STATE_DETECTION_CONFIG['dwell_time_ms'] == 600.0
    print("[SUCCESS] STATE_DETECTION_CONFIG validated (1500ms win, 200ms step, 200ms gap, 600ms dwell)")

    # 8. Check that no legacy symbols remain in optimization_targets
    legacy_attrs = [
        '_'.join(['BUGGY', 'REFERENCE', 'RATES']),
        '_'.join(['STAGE', 'CONFIGS']),
        '_'.join(['PARAM', 'DEFAULTS', 'SOPLATA17', 'THALAMIC']),
        '_'.join(['FEATURES', 'FULL']),
    ]
    for attr in legacy_attrs:
        assert not hasattr(targets, attr), f"{attr} must be removed!"
    print("[SUCCESS] All legacy aliases and deprecated config tables confirmed purged")

    print("\n" + "=" * 80)
    print("SUMMARY TABLE: ACTIVE TRAINABLE vs FROZEN PARAMETERS")
    print("=" * 80)
    print(f"{'Idx':<4} {'Parameter':<16} {'log10 Default':<14} {'Bounds [log10]':<18} {'Role':<8}")
    print("-" * 65)
    for i in range(10):
        role = "ACTIVE" if i in FREE_PARAMS else "FROZEN"
        bounds_str = f"[{PARAM_BOUNDS[i, 0]:.1f}, {PARAM_BOUNDS[i, 1]:.1f}]"
        print(f"{i:<4} {PARAM_NAMES[i]:<16} {PARAM_DEFAULTS[i]:<14.4f} {bounds_str:<18} {role:<8}")
    print("=" * 80)
    print("ALL OPTIMIZATION CONSISTENCY CHECKS PASSED!\n")


if __name__ == '__main__':
    verify_all()
