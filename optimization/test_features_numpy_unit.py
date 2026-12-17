import os
import sys
import numpy as np

sys.path.append(os.path.dirname(os.path.abspath(__file__)))

from optimization_targets import (
    ORIGINAL_MODEL_REF_RATES,
    PARAM_DEFAULTS,
    FREE_PARAMS,
    FROZEN_PARAMS,
    OPTIMIZATION_FEATURES,
)
from features_numpy import (
    compute_violation_numpy,
    compute_features_and_loss_numpy,
    format_feature_report_numpy,
)


def test_unit_features_numpy():
    print("=" * 80)
    print("UNIT TESTING FEATURES_NUMPY.PY (UNIFIED PIPELINE)")
    print("=" * 80)
    
    # 1. Test violation function
    v_lin = compute_violation_numpy(6.0, 'LIN', band=[4.0, 8.0])
    assert v_lin < 0.10, f"Expected low center-pull penalty for 6.0 in [4, 8], got {v_lin}"
    
    v_lin_out = compute_violation_numpy(2.0, 'LIN', band=[4.0, 8.0])
    assert v_lin_out >= 1.0, f"Expected violation >= 1.0 for 2.0 outside [4, 8], got {v_lin_out}"
    
    v_log = compute_violation_numpy(2.0, 'LOG', band=[1.5, 3.0])
    assert v_log < 0.10, f"Expected low center-pull penalty for 2.0 in [1.5, 3.0], got {v_log}"
    
    print("  [✓] Violation function tests PASSED.")
    
    # 2. Test synthetic simulation data (standard 30.0 s = 30000.0 ms)
    duration_ms = 30000.0
    dt_ms = 5.0
    time_vec = np.arange(0.0, duration_ms, dt_ms)
    
    # Synthetic EEG: 0.5 Hz slow wave (300 mV) + 12 Hz fast wave (30 mV)
    eeg_sig = 300.0 * np.sin(2 * np.pi * 0.5 * time_vec / 1000.0) + 30.0 * np.sin(2 * np.pi * 12.0 * time_vec / 1000.0)
    
    # Synthetic spikes (half-open [t_start, t_end) windows):
    # Let PY, IN, TC, RE fire near original reference rates in both windows
    t_spk = []
    id_spk = []
    
    Npy, Ninh, Ntc, Nre = 100, 20, 20, 20
    
    # I-window: 7.5 to 10.0s (2.5s)
    # C-window: 20.0 to 22.5s (2.5s)
    for cell_id in range(Npy):
        t_spk.extend(np.linspace(7500.0, 10000.0, int(ORIGINAL_MODEL_REF_RATES['PY_I'] * 2.5), endpoint=False).tolist())
        id_spk.extend([cell_id] * int(ORIGINAL_MODEL_REF_RATES['PY_I'] * 2.5))
        t_spk.extend(np.linspace(20000.0, 22500.0, int(ORIGINAL_MODEL_REF_RATES['PY_C'] * 2.5), endpoint=False).tolist())
        id_spk.extend([cell_id] * int(ORIGINAL_MODEL_REF_RATES['PY_C'] * 2.5))
        
    for cell_id in range(Npy, Npy + Ninh):
        t_spk.extend(np.linspace(7500.0, 10000.0, int(ORIGINAL_MODEL_REF_RATES['IN_I'] * 2.5), endpoint=False).tolist())
        id_spk.extend([cell_id] * int(ORIGINAL_MODEL_REF_RATES['IN_I'] * 2.5))
        t_spk.extend(np.linspace(20000.0, 22500.0, int(ORIGINAL_MODEL_REF_RATES['IN_C'] * 2.5), endpoint=False).tolist())
        id_spk.extend([cell_id] * int(ORIGINAL_MODEL_REF_RATES['IN_C'] * 2.5))
        
    for cell_id in range(Npy + Ninh, Npy + Ninh + Ntc):
        t_spk.extend(np.linspace(7500.0, 10000.0, int(ORIGINAL_MODEL_REF_RATES['TC_I'] * 2.5), endpoint=False).tolist())
        id_spk.extend([cell_id] * int(ORIGINAL_MODEL_REF_RATES['TC_I'] * 2.5))
        t_spk.extend(np.linspace(20000.0, 22500.0, int(ORIGINAL_MODEL_REF_RATES['TC_C'] * 2.5), endpoint=False).tolist())
        id_spk.extend([cell_id] * int(ORIGINAL_MODEL_REF_RATES['TC_C'] * 2.5))
        
    for cell_id in range(Npy + Ninh + Ntc, Npy + Ninh + Ntc + Nre):
        t_spk.extend(np.linspace(7500.0, 10000.0, int(ORIGINAL_MODEL_REF_RATES['RE_I'] * 2.5), endpoint=False).tolist())
        id_spk.extend([cell_id] * int(ORIGINAL_MODEL_REF_RATES['RE_I'] * 2.5))
        t_spk.extend(np.linspace(20000.0, 22500.0, int(ORIGINAL_MODEL_REF_RATES['RE_C'] * 2.5), endpoint=False).tolist())
        id_spk.extend([cell_id] * int(ORIGINAL_MODEL_REF_RATES['RE_C'] * 2.5))
        
    spikes_dict = {'tVec': np.array(t_spk), 'idVec': np.array(id_spk)}
    eeg_dict = {'time': time_vec, 'signal': eeg_sig}
    
    # 3. Test Unified Feature & Loss Evaluation
    test_params = np.array(PARAM_DEFAULTS)
    total_loss, info = compute_features_and_loss_numpy(
        spikes_dict, eeg_dict, Npy, Ninh, Ntc, Nre, duration_ms, params_log10=test_params
    )
    print(f"  Unified NumPy Loss: {total_loss:.4f}, max_v: {info['max_v']:.4f}")
    assert np.isfinite(total_loss), f"Non-finite loss: {total_loss}"
    assert total_loss >= 0.0, f"Loss must be non-negative"
    assert info['err_py_I'] < 0.10, f"PY I rate error too high: {info['err_py_I']}"
    assert info['err_py_C'] < 0.10, f"PY C rate error too high: {info['err_py_C']}"
    
    # 4. Test Report Generation
    rep_str, p_list, f_records = format_feature_report_numpy(info, params_log10=test_params)
    assert len(rep_str) > 100, "Report too short"
    assert "DETAILED FEATURE & PARAMETER REPORT" in rep_str
    assert "POINT TARGET SPIKE RATES" in rep_str
    assert len(p_list) == 10, f"Expected 10 params, got {len(p_list)}"
    
    print("  [✓] Unified feature extractor assertions PASSED.")
    print("  [✓] Multi-table reporter assertions PASSED.")
    print("\n" + "=" * 80)
    print("ALL UNIT TESTS FOR FEATURES_NUMPY.PY PASSED!")
    print("=" * 80)


if __name__ == '__main__':
    test_unit_features_numpy()
