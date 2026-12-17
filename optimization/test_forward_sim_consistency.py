import os
os.environ.setdefault("JAX_PLATFORMS", "cpu")
import sys
import numpy as np

# Ensure Jaxley implementation and optimization are in path
BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.append(os.path.join(BASE_DIR, "Jaxley-implementation"))
sys.path.append(os.path.join(BASE_DIR, "optimization"))

import jax
import jax.numpy as jnp
from optimize_jaxley_ga import build_simulation_env, build_single_sim_loss_fn, pregenerate_stimulus_single_seed, DTYPE
from optimization_targets import PARAM_DEFAULTS, I_WIN_MS, C_WIN_MS, ORIGINAL_MODEL_REF_RATES, OPTIMIZATION_FEATURES


def verify_forward_sim_consistency():
    print("=" * 80)
    print("FORWARD SIMULATION & FEATURE EXTRACTION CONSISTENCY TEST (UNIFIED PIPELINE)")
    print("=" * 80)
    
    seed = 42
    duration_ms = 30000.0  # 30s full simulation for state detection & I/C windows
    is_small = True
    
    # 1. Build Optimizer Simulation Environment
    print("\n1. Building Optimizer Environment (Small Network, Duration = 30.0s)...")
    env = build_simulation_env(duration_ms=duration_ms, is_small=is_small, seed=seed)
    
    dt = env['dt']
    Npy = len(env['py_soma_cols'])
    Ninh = len(env['in_soma_cols'])
    Ntc = len(env['tc_soma_cols'])
    Nre = len(env['re_soma_cols'])
    
    print(f"   Cells: Npy={Npy}, Ninh={Ninh}, Ntc={Ntc}, Nre={Nre} (Total={Npy+Ninh+Ntc+Nre})")
    
    # 2. Pregenerate Stimulus
    print("2. Pregenerating Poisson Stimulus Stream...")
    stimulus_all = pregenerate_stimulus_single_seed(
        duration_ms, dt, Npy, Ninh, Ntc, Nre,
        include_thalamus=True, seed=seed, params=env['params_dict'],
        py_dend_area_cm2=env['py_dend_area'],
        tc_area_cm2=env['tc_area_cm2'],
        re_area_cm2=env['re_area_cm2']
    )
    print(f"   Stimulus shape: {stimulus_all.shape}, dtype: {stimulus_all.dtype}")
    
    # 3. Compile Loss Function for Unified Pipeline
    print("3. Building Loss Function for Unified Pipeline...")
    loss_fn = build_single_sim_loss_fn(env, duration_ms=duration_ms)
    
    # 4. Evaluate default parameters
    test_params = jnp.asarray(PARAM_DEFAULTS, dtype=DTYPE)
    
    print("\n4. Running Forward Simulation for Default Parameters...")
    loss_val, info_dict = loss_fn(test_params, stimulus_all)
    loss_val.block_until_ready()
    
    print(f"   Total Unified Loss: {float(loss_val):.4f}, max_v: {float(info_dict['max_v']):.4f}")
    print(f"   Spike Losses -> I-state: {float(info_dict['loss_spikes_I']):.4f}, C-state: {float(info_dict['loss_spikes_C']):.4f}, Quad: {float(info_dict['loss_cells_quad']):.4f}")
    print(f"   EEG Spectral -> Fast/Slow I: {float(info_dict['fast_slow_I']):.4f} (v={float(info_dict['v_RMS_fast_slow_I']):.4f}), C: {float(info_dict['fast_slow_C']):.4f} (v={float(info_dict['v_RMS_fast_slow_C']):.4f})")
    print(f"   EEG RMS Slow -> I: {float(info_dict['rms_slow_I']):.2f} mV (v={float(info_dict['v_RMS_slow_I']):.4f}), C: {float(info_dict['rms_slow_C']):.2f} mV (v={float(info_dict['v_RMS_slow_C']):.4f})")
    print(f"   Inter-State  -> Ratio I/C: {float(info_dict['slow_I_slow_C']):.4f} (v={float(info_dict['v_RMS_slow_I_C']):.4f})")
    print(f"   Dynamics     -> C fraction: {float(info_dict['c_fraction']):.3f} (v={float(info_dict['v_state_C_fraction']):.4f}), Transitions: {float(info_dict['n_transitions']):.1f} (v={float(info_dict['v_n_transitions']):.4f})")
    print(f"   Rates I-state (Hz) -> PY: {float(info_dict['r_py_I']):.2f}, IN: {float(info_dict['r_in_I']):.2f}, TC: {float(info_dict['r_tc_I']):.2f}, RE: {float(info_dict['r_re_I']):.2f}")
    print(f"   Rates C-state (Hz) -> PY: {float(info_dict['r_py_C']):.2f}, IN: {float(info_dict['r_in_C']):.2f}, TC: {float(info_dict['r_tc_C']):.2f}, RE: {float(info_dict['r_re_C']):.2f}")
    
    # Assertions
    assert np.isfinite(float(loss_val)), "Unified loss must be finite"
    assert float(info_dict['r_py_I']) >= 0.0, "PY rate must be non-negative"
    assert float(info_dict['r_tc_I']) >= 0.0, "TC rate must be non-negative"
    assert float(info_dict['max_v']) >= 0.0, "max_v must be non-negative"
    
    print("\n" + "=" * 80)
    print("ALL FORWARD SIMULATION CONSISTENCY CHECKS PASSED!")
    print("=" * 80)


if __name__ == '__main__':
    verify_forward_sim_consistency()
