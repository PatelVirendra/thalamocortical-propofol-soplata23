import pickle
import os

def print_best_parameters():
    history_file = "ga_history.pkl"
    if not os.path.exists(history_file):
        print(f"History file '{history_file}' not found. Please run the GA optimization first.")
        return

    with open(history_file, "rb") as f:
        history = pickle.load(f)

    if not history:
        print("History file is empty.")
        return

    # Find the generation item that achieved the lowest loss
    best_item = min(history, key=lambda x: x['best_loss'])
    best_op = best_item['best_params']
    best_oi = best_item['best_info']

    print("=" * 80)
    print("GA OPTIMIZATION CHECKPOINT REPORT")
    print("=" * 80)
    print(f"Best Loss achieved: {best_item['best_loss']:.4f} in Generation {best_item['generation']}")
    print("\nOptimal Parameters (linear scale):")
    print(f"  gAMPA_PY_IN  = {10**best_op[0]:.6e}")
    print(f"  gGABAA_IN_PY = {10**best_op[1]:.6e}")
    print(f"  gAMPA_TC_IN  = {10**best_op[2]:.6e}")
    if len(best_op) == 4:
        print(f"  gKLeak       = {10**best_op[3]:.6e}")
    elif len(best_op) == 5:
        print(f"  gAMPA_TC_PY  = {10**best_op[3]:.6e}")
        print(f"  gAMPA_PY_PY  = {10**best_op[4]:.6e}")
    
    if best_oi:
        print("\nSpike Rates:")
        print(f"  PY: {best_oi['r_py']:.2f} Hz (target: 6.96 Hz)")
        print(f"  IN: {best_oi['r_in']:.2f} Hz (target: 13.60 Hz)")
        print(f"  TC: {best_oi['r_tc']:.2f} Hz (target: 12.29 Hz)")
        print(f"  RE: {best_oi['r_re']:.2f} Hz (target: 43.10 Hz)")
        if 'rms_slow_C' in best_oi:
            print("\nEEG RMS Ratios:")
            print(f"  C-state (20-25s) Ratio: {best_oi['ratio_C']:.4f} (target: 0.80 - 1.20, Slow RMS: {best_oi['rms_slow_C']:.2f} mV, Fast RMS: {best_oi['rms_fast_C']:.2f} mV)")
            print(f"  I-state (5-10s) Ratio:  {best_oi['ratio_I']:.4f} (target: <= 0.25, Slow RMS: {best_oi['rms_slow_I']:.2f} mV, Fast RMS: {best_oi['rms_fast_I']:.2f} mV)")
        else:
            print("\nEEG Peak Ratios:")
            print(f"  C-state (20-25s) Ratio: {best_oi['ratio_C']:.4f} (target: ~1.00, Slow Peak: {best_oi.get('peak_slow_C', 0.0):.2f} mV, Fast Peak: {best_oi.get('peak_fast_C', 0.0):.2f} mV)")
            print(f"  I-state (5-10s) Ratio:  {best_oi['ratio_I']:.4f} (target: <= 0.30, Slow Peak: {best_oi.get('peak_slow_I', 0.0):.2f} mV, Fast Peak: {best_oi.get('peak_fast_I', 0.0):.2f} mV)")
    print("=" * 80)

if __name__ == "__main__":
    print_best_parameters()
