import os
import sys
import json
import pickle
import argparse
import numpy as np

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

# Ensure light background theme
plt.style.use('default')

sys.path.append(os.path.dirname(os.path.abspath(__file__)))

from optimization_targets import (
    PARAM_NAMES,
    PARAM_DEFAULTS,
    PARAM_BOUNDS,
    FREE_PARAMS,
    FROZEN_PARAMS,
    FREE_PARAM_NAMES,
    FROZEN_PARAM_NAMES,
    ORIGINAL_MODEL_REF_RATES,
    OPTIMIZATION_FEATURES,
    VALIDATION_FEATURES,
)


def generate_rate_target_table(final_info):
    """
    Spike rate recovery diagnostic table against published baseline reference targets.
    Reports simulated rate, published target rate, relative error percentage, and loss.
    """
    rate_keys = [
        ('PY_I', 'r_py_I'),
        ('PY_C', 'r_py_C'),
        ('TC_I', 'r_tc_I'),
        ('TC_C', 'r_tc_C'),
        ('IN_I', 'r_in_I'),
        ('IN_C', 'r_in_C'),
        ('RE_I', 'r_re_I'),
        ('RE_C', 'r_re_C'),
    ]

    markdown_lines = [
        "### Spike Rate Recovery vs Published Reference Targets",
        "",
        "| Population & State | Simulated Rate (Hz) | Published Target (Hz) | Rel Error (%) | Status |",
        "|--------------------|---------------------|-----------------------|---------------|--------|",
    ]

    w_I = OPTIMIZATION_FEATURES['r_spikes']['weight_I']
    w_C = OPTIMIZATION_FEATURES['r_spikes']['weight_C']

    for label, info_key in rate_keys:
        state = label.split('_')[1]
        weight = w_I if state == 'I' else w_C
        target = ORIGINAL_MODEL_REF_RATES[label]
        sim_val = float(final_info.get(info_key, 0.0))
        rel_err = abs(sim_val - target) / target * 100.0

        status = "EXCELLENT (<10%)" if rel_err < 10.0 else ("GOOD (<25%)" if rel_err < 25.0 else "SUBOPTIMAL")

        markdown_lines.append(
            f"| {label:18s} | {sim_val:19.2f} | {target:21.2f} | {rel_err:12.2f}% | {status:8s} |"
        )

    return "\n".join(markdown_lines)


def generate_feature_summary_table(final_info):
    """
    Diagnostic table for all secondary biophysical features (EEG spectral, amplitude, state dynamics).
    """
    markdown_lines = [
        "### Secondary Biophysical Features Diagnostic Table",
        "",
        "| Feature | Target Band | Simulated Value | Norm | Weight | In Band? |",
        "|---------|-------------|-----------------|------|--------|----------|",
    ]

    features_to_report = [
        ('RMS_fast_slow (I-state)', ('RMS_fast_slow_I', 'fast_slow_I'), OPTIMIZATION_FEATURES['RMS_fast_slow']['I_band'], 'LOG', '2.0'),
        ('RMS_fast_slow (C-state)', ('RMS_fast_slow_C', 'fast_slow_C'), OPTIMIZATION_FEATURES['RMS_fast_slow']['C_band'], 'LOG', '2.0'),
        ('RMS_slow_I (mV)', ('RMS_slow_I', 'rms_slow_I'), OPTIMIZATION_FEATURES['RMS_slow_I']['band'], 'LOG', '1.5'),
        ('RMS_slow_C (mV)', ('RMS_slow_C', 'rms_slow_C'), OPTIMIZATION_FEATURES['RMS_slow_C']['band'], 'LOG', '1.5'),
        ('RMS_slow_I_C Ratio', ('RMS_slow_I_C', 'slow_I_slow_C'), OPTIMIZATION_FEATURES['RMS_slow_I_C']['band'], 'LOG', '2.0'),
        ('State C Fraction (diag)', ('state_C_fraction', 'c_fraction'), VALIDATION_FEATURES['state_C_fraction']['band'], 'LIN', '0.0 (diag)'),
        ('State Transitions (diag)', ('n_transitions', 'n_transitions'), VALIDATION_FEATURES['n_transitions']['band'], 'LIN', '0.0 (diag)'),
    ]

    for display_name, (key, alt_key), band, norm, weight_str in features_to_report:
        val = float(final_info.get(key, final_info.get(alt_key, 0.0)))
        low, high = band[0], band[1]
        in_band = "YES" if (low <= val <= high) else "NO"
        band_str = f"[{low:.2f}, {high:.2f}]"
        markdown_lines.append(
            f"| {display_name:24s} | {band_str:11s} | {val:15.4f} | {norm:4s} | {weight_str:10s} | {in_band:8s} |"
        )

    return "\n".join(markdown_lines)


def generate_parameter_movement_table(final_params_log10, archive_list=None):
    """
    Parameter-movement table.
    Reports published default, final value, displacement in dex, and expected direction match
    for active parameters (indices 0..4), and verifies frozen status for indices 5..9.
    """
    markdown_lines = [
        "### Parameter-Movement & Compensation Table",
        "",
        "| Index | Parameter Name | Status | Published Default (dex) | Final (dex) | Final (linear S/cm²) | Shift (dex) | Predicted Direction | Match? |",
        "|-------|----------------|--------|-------------------------|-------------|----------------------|-------------|---------------------|--------|",
    ]

    predictions = [
        "DECREASE (Bug 2)",
        "INCREASE (Bug 1)",
        "unconstrained",
        "INCREASE (Bug 1)",
        "DECREASE (Bug 2)",
        "FROZEN",
        "FROZEN",
        "FROZEN",
        "FROZEN",
        "FROZEN",
    ]

    for i in range(10):
        name = PARAM_NAMES[i]
        default_dex = float(PARAM_DEFAULTS[i])
        final_dex = float(final_params_log10[i])
        final_linear = float(10**final_dex)
        shift_dex = final_dex - default_dex
        status = "ACTIVE" if i in FREE_PARAMS else "FROZEN"

        pred = predictions[i]
        if "DECREASE" in pred:
            match = "YES" if shift_dex < -1e-4 else "NO"
        elif "INCREASE" in pred:
            match = "YES" if shift_dex > 1e-4 else "NO"
        elif pred == "FROZEN":
            match = "EXACT" if abs(shift_dex) < 1e-5 else "DRIFT_ERROR"
        else:
            match = "N/A"

        markdown_lines.append(
            f"| {i:5d} | {name:14s} | {status:6s} | {default_dex:23.4f} | {final_dex:11.4f} | {final_linear:20.4e} | {shift_dex:11.4f} | {pred:19s} | {match:11s} |"
        )

    if archive_list and len(archive_list) > 0:
        arch_matrix = np.array([
            np.asarray(arch['params'] if isinstance(arch, dict) else arch[0], dtype=float)
            for arch in archive_list
        ])
        ratio_tc_py_py = 10**arch_matrix[:, 3] / 10**arch_matrix[:, 4]  # gAMPA_TC_PY / gAMPA_PY_PY
        mean_ratio = np.mean(ratio_tc_py_py)
        std_ratio = np.std(ratio_tc_py_py)

        markdown_lines.extend([
            "",
            "#### Recovered Synaptic Conductance Ratio",
            f"- **gAMPA_TC_PY : gAMPA_PY_PY Ratio**: `{mean_ratio:.4f} ± {std_ratio:.4f}` (mean ± std across top {len(archive_list)} archive solutions)",
            "  - Published nominal assumption: `1.0:1`",
            "  - Effective DynaSim published ratio (under Bug 1 inflation): `4.76:1`",
        ])

    return "\n".join(markdown_lines)


def generate_all_plots(optimizer_tag=None, output_dir="."):
    """
    Generates publication-quality diagnostic plots (fitness trajectory, parameter trajectories, archive scatter).
    """
    print(f"Generating diagnostic plots for {optimizer_tag or 'all optimizers'} in {output_dir}...")

    # Candidates for log CSV files
    log_candidates = {
        'neuron': os.path.join(output_dir, "ga_log_neuron.csv"),
        'brian2': os.path.join(output_dir, "ga_log_brian2.csv"),
        'jaxley': os.path.join(output_dir, "ga_log_jaxley.csv"),
        'gd': os.path.join(output_dir, "gd_log.csv"),
    }

    if optimizer_tag and optimizer_tag in log_candidates:
        log_candidates = {optimizer_tag: log_candidates[optimizer_tag]}

    found_logs = {k: v for k, v in log_candidates.items() if os.path.exists(v)}

    if not found_logs:
        print("No optimizer log CSV files found. Skipping trajectory plots.")
    else:
        # 1. Loss / Fitness Trajectory
        fig, ax = plt.subplots(figsize=(9, 5))
        for name, log_path in found_logs.items():
            try:
                data = np.genfromtxt(log_path, delimiter=',', names=True)
                step_col = 'iteration' if 'iteration' in data.dtype.names else 'generation'
                loss_col = 'loss' if 'loss' in data.dtype.names else ('best_fitness' if 'best_fitness' in data.dtype.names else None)
                if loss_col and step_col in data.dtype.names:
                    steps = data[step_col]
                    losses = data[loss_col]
                    ax.plot(steps, losses, label=f"{name.upper()} Best Loss", linewidth=2)
                    if 'mean_fitness' in data.dtype.names:
                        ax.plot(steps, data['mean_fitness'], '--', alpha=0.5, label=f"{name.upper()} Mean Loss")
            except Exception as e:
                print(f"Warning: Could not parse {log_path}: {e}")

        ax.set_xlabel("Iteration / Generation")
        ax.set_ylabel("Total Loss")
        ax.set_title("Optimization Loss Convergence Trajectory")
        ax.grid(True, linestyle='--', alpha=0.5)
        ax.legend()
        plt.tight_layout()
        plt.savefig(os.path.join(output_dir, "plot_loss_trajectory.png"), dpi=300)
        plt.close()

        # 2. Parameter Trajectories for Active Parameters (0..4) from history_*.pkl (CSV fallback)
        hist_candidates = {
            'neuron': os.path.join(output_dir, "history_neuron.pkl"),
            'brian2': os.path.join(output_dir, "history_brian2.pkl"),
            'jaxley': os.path.join(output_dir, "history_jaxley.pkl"),
            'gd': os.path.join(output_dir, "history_gd.pkl"),
        }
        if optimizer_tag and optimizer_tag in hist_candidates:
            hist_candidates = {optimizer_tag: hist_candidates[optimizer_tag]}

        for name, hist_path in hist_candidates.items():
            if not os.path.exists(hist_path):
                continue
            try:
                with open(hist_path, 'rb') as f:
                    hist = pickle.load(f)
                if not hist or len(hist) < 2:
                    continue
                steps = [item.get('generation', item.get('step', idx + 1)) for idx, item in enumerate(hist)]
                param_rows = []
                for item in hist:
                    vec = item.get('incumbent_ind', item.get('best_params_log10', item.get('params', item.get('best_params'))))
                    if vec is None:
                        break
                    param_rows.append(np.asarray(vec, dtype=float))
                if len(param_rows) != len(steps):
                    continue
                param_mat = np.vstack(param_rows)

                fig, ax = plt.subplots(figsize=(10, 6))
                for p_idx in FREE_PARAMS:
                    p_name = PARAM_NAMES[p_idx]
                    ax.plot(steps, param_mat[:, p_idx], label=f"{p_name} (idx {p_idx})", linewidth=1.5)
                    ax.axhline(PARAM_DEFAULTS[p_idx], linestyle=':', alpha=0.4, color='gray')

                ax.set_xlabel("Iteration / Generation")
                ax.set_ylabel("Log10 Conductance (S/cm²)")
                ax.set_title(f"Active Parameter Trajectories ({name.upper()})")
                ax.grid(True, linestyle='--', alpha=0.5)
                ax.legend(bbox_to_anchor=(1.02, 1), loc='upper left')
                plt.tight_layout()
                plt.savefig(os.path.join(output_dir, f"plot_param_trajectories_{name}.png"), dpi=300)
                plt.close()
            except Exception as e:
                print(f"Warning: Could not plot parameter trajectories for {name}: {e}")

    # 3. Archive Scatter Matrix for Active Parameters
    archive_candidates = {
        'neuron': os.path.join(output_dir, "archive_neuron.pkl"),
        'brian2': os.path.join(output_dir, "archive_brian2.pkl"),
        'jaxley': os.path.join(output_dir, "archive_jaxley.pkl"),
        'gd': os.path.join(output_dir, "archive_gd.pkl"),
    }
    if optimizer_tag and optimizer_tag in archive_candidates:
        archive_candidates = {optimizer_tag: archive_candidates[optimizer_tag]}

    for name, arch_path in archive_candidates.items():
        if os.path.exists(arch_path):
            try:
                with open(arch_path, 'rb') as f:
                    archive = pickle.load(f)
                if archive and len(archive) >= 2:
                    arch_matrix = np.array([
                        np.asarray(a['params'] if isinstance(a, dict) else a[0], dtype=float)
                        for a in archive
                    ])
                    n_free = len(FREE_PARAMS)
                    fig, axes = plt.subplots(n_free, n_free, figsize=(10, 10))
                    for i_sub, p_i in enumerate(FREE_PARAMS):
                        for j_sub, p_j in enumerate(FREE_PARAMS):
                            ax_curr = axes[i_sub, j_sub]
                            if i_sub == j_sub:
                                ax_curr.hist(arch_matrix[:, p_i], bins=max(3, len(archive)//2), color='skyblue', edgecolor='black')
                            else:
                                ax_curr.scatter(arch_matrix[:, p_j], arch_matrix[:, p_i], color='navy', s=25, alpha=0.7)
                            if j_sub == 0:
                                ax_curr.set_ylabel(PARAM_NAMES[p_i], fontsize=8)
                            if i_sub == n_free - 1:
                                ax_curr.set_xlabel(PARAM_NAMES[p_j], fontsize=8)
                            ax_curr.tick_params(labelsize=6)
                    plt.suptitle(f"Archive Scatter Matrix - Active Parameters ({name.upper()})", fontsize=12)
                    plt.tight_layout()
                    plt.savefig(os.path.join(output_dir, f"plot_archive_matrix_{name}.png"), dpi=300)
                    plt.close()
            except Exception as e:
                print(f"Warning: Could not plot archive matrix for {name}: {e}")

    print("Diagnostic plots generated successfully.")


def run_posthoc_analysis(optimizer_tag=None, output_dir=".", best_json_path=None):
    """
    Executes full post-hoc report and diagnostic generation.
    """
    best_candidates = {
        'neuron': os.path.join(output_dir, "best_neuron.json"),
        'brian2': os.path.join(output_dir, "best_brian2.json"),
        'jaxley': os.path.join(output_dir, "best_jaxley.json"),
        'gd': os.path.join(output_dir, "best_gd.json"),
    }

    if best_json_path and os.path.exists(best_json_path):
        target_json = best_json_path
    elif optimizer_tag and optimizer_tag in best_candidates and os.path.exists(best_candidates[optimizer_tag]):
        target_json = best_candidates[optimizer_tag]
    else:
        # Pick the first available
        target_json = None
        for tag, path in best_candidates.items():
            if os.path.exists(path):
                target_json = path
                optimizer_tag = tag
                break

    if target_json is None or not os.path.exists(target_json):
        print(f"No best solution JSON file found in {output_dir}. Checked candidates: {list(best_candidates.values())}")
        generate_all_plots(optimizer_tag=optimizer_tag, output_dir=output_dir)
        return

    print(f"Loading best solution from: {target_json}")
    with open(target_json, 'r') as f:
        best_data = json.load(f)

    if 'best_params_log10' in best_data:
        final_params = np.array(best_data['best_params_log10'], dtype=np.float32)
    elif 'params' in best_data:
        final_params = np.array(best_data['params'], dtype=np.float32)
    elif 'parameters_log10' in best_data:
        final_params = np.array([best_data['parameters_log10'][p] for p in PARAM_NAMES], dtype=np.float32)
    else:
        raise ValueError("Could not find parameter array in best JSON")

    final_info = dict(best_data.get('info', {}))
    if 'features_breakdown' in best_data:
        for item in best_data['features_breakdown']:
            name = item.get('name', '')
            key = item.get('key', '')
            obtained = float(item.get('obtained', 0.0))
            if 'PY [I]' in name:
                final_info['r_py_I'] = obtained
            elif 'IN [I]' in name:
                final_info['r_in_I'] = obtained
            elif 'TC [I]' in name:
                final_info['r_tc_I'] = obtained
            elif 'RE [I]' in name:
                final_info['r_re_I'] = obtained
            elif 'PY [C]' in name:
                final_info['r_py_C'] = obtained
            elif 'IN [C]' in name:
                final_info['r_in_C'] = obtained
            elif 'TC [C]' in name:
                final_info['r_tc_C'] = obtained
            elif 'RE [C]' in name:
                final_info['r_re_C'] = obtained
            if key:
                final_info[key] = obtained

    total_loss = float(best_data.get('best_fitness', best_data.get('best_loss', best_data.get('loss', 0.0))))

    # Load archive if available
    arch_path = os.path.join(output_dir, f"archive_{optimizer_tag}.pkl") if optimizer_tag else None
    archive_list = None
    if arch_path and os.path.exists(arch_path):
        with open(arch_path, 'rb') as f:
            archive_list = pickle.load(f)

    # Generate Markdown Tables
    rate_table = generate_rate_target_table(final_info)
    feature_table = generate_feature_summary_table(final_info)
    param_table = generate_parameter_movement_table(final_params, archive_list)

    full_report = "\n\n".join([
        "# POST-HOC OPTIMIZATION VALIDATION REPORT",
        f"**Optimizer**: `{optimizer_tag or 'Unknown'}`",
        f"**Total Loss**: `{total_loss:.4f}`",
        rate_table,
        feature_table,
        param_table,
    ])

    report_path = os.path.join(output_dir, f"posthoc_report_{optimizer_tag or 'opt'}.md")
    with open(report_path, 'w') as f:
        f.write(full_report)

    print(f"\n{full_report}\n")
    print(f"Report saved to: {report_path}")

    # Generate Plots
    generate_all_plots(optimizer_tag=optimizer_tag, output_dir=output_dir)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description="Post-hoc optimization analysis and diagnostic reporting")
    parser.add_argument('--optimizer', choices=['auto', 'neuron', 'brian2', 'jaxley', 'gd'], default='auto',
                        help="Optimizer framework to validate (default: auto)")
    parser.add_argument('--output-dir', type=str, default='.',
                        help="Directory containing optimization outputs (default: .)")
    parser.add_argument('--best-json', type=str, default=None,
                        help="Explicit path to best solution JSON")
    args = parser.parse_args()

    tag = None if args.optimizer == 'auto' else args.optimizer
    run_posthoc_analysis(optimizer_tag=tag, output_dir=args.output_dir, best_json_path=args.best_json)
