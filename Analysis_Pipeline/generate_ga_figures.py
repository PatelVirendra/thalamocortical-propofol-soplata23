#!/usr/bin/env python3
"""
generate_ga_figures.py
----------------------
Generates publication-quality, eLife-standard figures (Figure 5 & Figure 6)
for the unified 30s single-pipeline thalamocortical propofol optimization suite
(NEURON GA, Brian2 GA, Jaxley GA, or Jaxley GD).

Figure 5: Optimization Methodology and Convergence
  - Panel A: Unified pipeline schematic (Free 0..4 vs Frozen defaults 5..9)
  - Panel B: Convergence trajectory (incumbent & mean/iter loss vs gen/iter)
  - Panel C: Stagnation response & exploration mode diagnostic
  - Panel D: Population parameter spread narrowing (GA) or active trajectory (GD)
  - Panel E: Final feature & loss decomposition bar chart

Figure 6: Parameter Identification and Validation Diagnostics
  - Panel A: Recovered conductances vs published 2023 defaults
  - Panel B: Top archive spread / identifiability across top-10 solutions
  - Panel C: Archive-based empirical sensitivity proxy (|r| correlation with loss)
  - Panel D: Diagnostic / validation features (state_C_fraction, n_transitions)
"""

import os
import sys
import json
import pickle
import argparse
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.patches as patches
import matplotlib.gridspec as gridspec
from matplotlib.lines import Line2D

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
WORKSPACE_ROOT = os.path.abspath(os.path.join(SCRIPT_DIR, '..'))
DEFAULT_OPT_DIR = os.path.join(WORKSPACE_ROOT, 'optimization')
FIG_DIR = os.path.join(SCRIPT_DIR, 'figures')
os.makedirs(FIG_DIR, exist_ok=True)

if DEFAULT_OPT_DIR not in sys.path:
    sys.path.insert(0, DEFAULT_OPT_DIR)

from optimization_targets import (
    PARAM_NAMES,
    PARAM_DEFAULTS,
    PARAM_BOUNDS,
    FREE_PARAMS,
    FROZEN_PARAMS,
    VALIDATION_FEATURES,
)

plt.rcParams.update({
    'font.family': 'sans-serif',
    'font.sans-serif': ['Arial', 'Helvetica', 'DejaVu Sans', 'Liberation Sans'],
    'font.size': 8,
    'axes.labelsize': 8.5,
    'axes.titlesize': 9,
    'xtick.labelsize': 7.5,
    'ytick.labelsize': 7.5,
    'legend.fontsize': 7.5,
    'legend.title_fontsize': 8,
    'figure.titlesize': 11,
    'figure.dpi': 300,
    'savefig.dpi': 300,
    'savefig.bbox': 'tight',
    'axes.linewidth': 0.6,
    'xtick.major.width': 0.6,
    'ytick.major.width': 0.6,
    'xtick.minor.width': 0.4,
    'ytick.minor.width': 0.4,
    'xtick.direction': 'out',
    'ytick.direction': 'out',
    'lines.linewidth': 1.2,
    'pdf.fonttype': 42,
    'ps.fonttype': 42,
})

COLOR_PRIMARY = '#2B5C8F'
COLOR_LIGHT = '#9ECAE1'
COLOR_FREE = '#1B7837'
COLOR_FROZEN = '#7570B3'
COLOR_DEFAULT = '#636363'
COLOR_PASS = '#238B45'
COLOR_WARN = '#D95F02'
COLOR_INFO = '#542788'

PARAM_SYMBOLS = [
    r'$g_{\mathrm{AMPA}}^{\mathrm{PY}\to\mathrm{IN}}$',
    r'$g_{\mathrm{GABA}_A}^{\mathrm{IN}\to\mathrm{PY}}$',
    r'$g_{\mathrm{AMPA}}^{\mathrm{TC}\to\mathrm{IN}}$',
    r'$g_{\mathrm{AMPA}}^{\mathrm{TC}\to\mathrm{PY}}$',
    r'$g_{\mathrm{AMPA}}^{\mathrm{PY}\to\mathrm{PY}}$',
    r'$g_{\mathrm{AMPA}}^{\mathrm{PY}\to\mathrm{TC}}$',
    r'$g_{\mathrm{AMPA}}^{\mathrm{PY}\to\mathrm{RE}}$',
    r'$g_{\mathrm{AMPA}}^{\mathrm{TC}\to\mathrm{RE}}$',
    r'$g_{\mathrm{GABA}_A}^{\mathrm{RE}\to\mathrm{TC}}$',
    r'$g_{\mathrm{GABA}_A}^{\mathrm{RE}\to\mathrm{RE}}$',
]


def load_all_data(opt_dir, optimizer):
    """Loads unified pipeline artifacts for the chosen optimizer."""
    csv_name = 'gd_log.csv' if optimizer == 'gd' else f'ga_log_{optimizer}.csv'
    hist_name = f'history_{optimizer}.pkl'
    arch_name = f'archive_{optimizer}.pkl'
    json_name = f'best_{optimizer}.json'

    data = {'optimizer': optimizer}
    data['df'] = pd.read_csv(os.path.join(opt_dir, csv_name))

    with open(os.path.join(opt_dir, hist_name), 'rb') as f:
        data['history'] = pickle.load(f)

    arch_path = os.path.join(opt_dir, arch_name)
    if os.path.exists(arch_path):
        with open(arch_path, 'rb') as f:
            raw_arch = pickle.load(f)
        data['archive'] = [
            {
                'params': np.asarray(e['params'] if isinstance(e, dict) else e[0], dtype=float),
                'fitness': float(e['fitness'] if isinstance(e, dict) else e[1]),
            }
            for e in raw_arch
        ]
    else:
        data['archive'] = []

    with open(os.path.join(opt_dir, json_name), 'r') as f:
        data['best_json'] = json.load(f)

    return data


def plot_figure_5(data, fig_dir):
    """Renders Figure 5 — Unified Pipeline Methodology and Convergence."""
    fig = plt.figure(figsize=(7.5, 9.2))
    gs = gridspec.GridSpec(
        3, 2,
        height_ratios=[1.25, 1.15, 1.45],
        width_ratios=[1.0, 1.05],
        wspace=0.32,
        hspace=0.40,
        left=0.11, right=0.96, top=0.95, bottom=0.06,
    )

    opt_label = data['optimizer'].upper()
    df = data['df']
    step_col = 'iteration' if 'iteration' in df.columns else 'generation'
    inc_col = 'best_loss' if 'best_loss' in df.columns else 'incumbent_fitness'
    sec_col = 'loss' if 'loss' in df.columns else 'mean_fitness'

    # Panel A: Unified Optimization Pipeline Schematic
    ax_a = fig.add_subplot(gs[0, 0])
    ax_a.set_axis_off()
    ax_a.text(-0.08, 1.06, 'A', transform=ax_a.transAxes, fontsize=11, fontweight='bold', va='top')
    ax_a.set_title(f'Unified 30s Optimization ({opt_label})', fontsize=8.5, fontweight='bold', pad=4, loc='left')

    box_free = patches.FancyBboxPatch(
        (0.01, 0.50), 0.98, 0.46,
        boxstyle="round,pad=0.02,rounding_size=0.04",
        facecolor='#F0F4F8', edgecolor=COLOR_PRIMARY, linewidth=1.1,
    )
    ax_a.add_patch(box_free)
    ax_a.text(0.05, 0.87, 'Unified Single-Problem Calibration', fontsize=7.2, fontweight='bold', color=COLOR_PRIMARY)
    ax_a.text(0.05, 0.74, r'• Free (0–4): PY$\to$IN, IN$\to$PY, TC$\to$IN, TC$\to$PY, PY$\to$PY', fontsize=6.2)
    ax_a.text(0.05, 0.62, '• Frozen (5–9): Thalamic & CT @ published defaults', fontsize=6.2, color='#555555')
    ax_a.text(0.05, 0.52, '• Horizon: 30.0s | I=(7.5–10s), C=(20.0–22.5s)', fontsize=6.2, color=COLOR_FREE, fontweight='semibold')

    box_loss = patches.FancyBboxPatch(
        (0.01, 0.02), 0.98, 0.40,
        boxstyle="round,pad=0.02,rounding_size=0.04",
        facecolor='#F7FBF8', edgecolor=COLOR_FREE, linewidth=1.0,
    )
    ax_a.add_patch(box_loss)
    ax_a.text(0.05, 0.34, 'Unified Loss & Diagnostics', fontsize=7.0, fontweight='bold', color=COLOR_FREE)
    ax_a.text(0.05, 0.22, '• 8 Point Spike Rates (L1 + L2 Quad Guardrail)', fontsize=6.2)
    ax_a.text(0.05, 0.12, '• Spectral Fast/Slow Ratios & Slow RMS (LOG)', fontsize=6.2)
    ax_a.text(0.05, 0.03, '• State C Fraction & Transitions: Diagnostic Only', fontsize=6.2, color=COLOR_INFO)

    # Panel B: Convergence Trajectory
    ax_b = fig.add_subplot(gs[0, 1])
    ax_b.text(-0.18, 1.06, 'B', transform=ax_b.transAxes, fontsize=11, fontweight='bold', va='top')
    if sec_col in df.columns:
        ax_b.plot(df[step_col], df[sec_col], color=COLOR_LIGHT, lw=1.0, label='Mean / Iter Loss', zorder=2)
    ax_b.plot(df[step_col], df[inc_col], color=COLOR_PRIMARY, lw=1.8, marker='o', markersize=3, label='Incumbent Best', zorder=3)
    ax_b.set_title(f'{opt_label} Loss Convergence', fontsize=8.5, fontweight='bold')
    ax_b.set_xlabel('Iteration' if step_col == 'iteration' else 'Generation', fontsize=7.5)
    ax_b.set_ylabel('Total Loss', fontsize=7.5)
    ax_b.legend(frameon=True, facecolor='white', edgecolor='none', fontsize=6.2, loc='upper right')
    ax_b.grid(True, linestyle=':', alpha=0.5)

    # Panel C: Stagnation Counter
    ax_c = fig.add_subplot(gs[1, 0])
    ax_c.text(-0.16, 1.08, 'C', transform=ax_c.transAxes, fontsize=11, fontweight='bold', va='top')
    hist = data['history']
    steps = [h.get('generation', h.get('step', idx + 1)) for idx, h in enumerate(hist)]
    stags = [int(h.get('stagnant_counter', 0)) for h in hist]
    ax_c.plot(steps, stags, color=COLOR_WARN, lw=1.5, drawstyle='steps-mid', label='Stagnation Counter')
    ax_c.axhline(4, color='#888888', ls='--', lw=0.8, label='Mild Boost (stag=4)')
    ax_c.axhline(8, color='#444444', ls=':', lw=0.8, label='Severe Boost (stag=8)')
    ax_c.set_title('Stagnation Counter Trajectory', fontsize=8.5, fontweight='bold')
    ax_c.set_xlabel('Iteration / Generation', fontsize=7.5)
    ax_c.set_ylabel('Consecutive Non-Improving Steps', fontsize=7.5)
    ax_c.legend(frameon=True, facecolor='white', edgecolor='none', fontsize=6.0, loc='upper left')
    ax_c.grid(True, linestyle=':', alpha=0.5)

    # Panel D: Free Parameter Convergence (0..4)
    ax_d = fig.add_subplot(gs[1, 1])
    ax_d.text(-0.16, 1.08, 'D', transform=ax_d.transAxes, fontsize=11, fontweight='bold', va='top')
    if 'population' in hist[-1]:
        key_idx = sorted(set([0, len(hist) // 2, len(hist) - 1]))
        offsets = np.linspace(-0.22, 0.22, len(key_idx))
        colors = ['#BDC9E1', '#74A9CF', '#0570B0'][:len(key_idx)]
        for p_idx in FREE_PARAMS:
            for ig, h_idx in enumerate(key_idx):
                pop_mat = np.asarray(hist[h_idx]['population'], dtype=float)
                vals = pop_mat[:, p_idx]
                pos = p_idx + offsets[ig]
                jitter = np.random.RandomState(42 + ig).uniform(-0.04, 0.04, size=len(vals))
                ax_d.scatter(pos + jitter, vals, color=colors[ig], s=7, alpha=0.65, edgecolors='none', zorder=2)
                ax_d.plot([pos - 0.08, pos + 0.08], [np.median(vals), np.median(vals)], color='#111111', lw=1.2, zorder=3)
        ax_d.set_xticks(FREE_PARAMS)
        ax_d.set_xticklabels([PARAM_SYMBOLS[i] for i in FREE_PARAMS], fontsize=7.2)
        ax_d.set_ylabel(r'Conductance ($\log_{10}\ \mathrm{S/cm}^2$)', fontsize=7.5)
        ax_d.set_title('Population Spread (Free Params 0–4)', fontsize=8.5, fontweight='bold')
        leg_d = [
            Line2D([0], [0], marker='o', color='w', markerfacecolor=colors[i], markersize=5, label=f'Gen {steps[key_idx[i]]}')
            for i in range(len(key_idx))
        ]
        ax_d.legend(handles=leg_d, fontsize=6.0, loc='lower left', frameon=True, facecolor='white', edgecolor='none')
    else:
        for p_idx in FREE_PARAMS:
            traj = [np.asarray(h.get('params', PARAM_DEFAULTS), dtype=float)[p_idx] for h in hist]
            ax_d.plot(steps, traj, lw=1.4, label=PARAM_NAMES[p_idx])
        ax_d.set_xlabel('Iteration', fontsize=7.5)
        ax_d.set_ylabel(r'Conductance ($\log_{10}\ \mathrm{S/cm}^2$)', fontsize=7.5)
        ax_d.set_title('Active Parameter Trajectories (0–4)', fontsize=8.5, fontweight='bold')
        ax_d.legend(fontsize=5.8, loc='best', frameon=True, facecolor='white', edgecolor='none')
    ax_d.set_ylim(-6.3, -1.8)
    ax_d.grid(True, linestyle=':', alpha=0.5)

    # Panel E: Final Feature Violation Decomposition
    ax_e = fig.add_subplot(gs[2, :])
    ax_e.text(-0.10, 1.06, 'E', transform=ax_e.transAxes, fontsize=11, fontweight='bold', va='top')
    breakdown = [f for f in data['best_json'].get('features_breakdown', []) if f.get('is_primary', True)]
    if breakdown:
        sorted_feats = sorted(breakdown, key=lambda x: x.get('violation', 0.0))
        names = [f.get('key', f.get('name', '?')) for f in sorted_feats]
        viols = [float(f.get('violation', 0.0)) for f in sorted_feats]
        statuses = [f.get('status', 'PASS') for f in sorted_feats]
        bar_cols = [COLOR_WARN if s in ('WARN', 'HIGH') else COLOR_PASS for s in statuses]
        y_pos = np.arange(len(names))
        ax_e.barh(y_pos, viols, color=bar_cols, height=0.68, alpha=0.88, zorder=2)
        ax_e.axvline(0.05, color='#444444', ls='--', lw=0.9, zorder=3)
        for yp, v in zip(y_pos, viols):
            ax_e.text(v + 0.01, yp, f'{v:.4f}', va='center', fontsize=6.0)
        ax_e.set_yticks(y_pos)
        ax_e.set_yticklabels(names, fontsize=6.6)
        ax_e.set_xlabel('Feature Violation ($v_k$)', fontsize=7.5)
    best_loss_val = float(data['best_json'].get('best_fitness', data['best_json'].get('best_loss', np.nan)))
    max_v_val = float(data['best_json'].get('max_v', np.nan))
    ax_e.set_title(
        f'{opt_label} Final Feature Violations (Total Loss = {best_loss_val:.4f}, max_v = {max_v_val:.4f})',
        fontsize=8.5, fontweight='bold', pad=4,
    )
    ax_e.grid(True, axis='x', linestyle=':', alpha=0.5)

    pdf_path = os.path.join(fig_dir, 'figure5_ga_convergence.pdf')
    png_path = os.path.join(fig_dir, 'figure5_ga_convergence.png')
    plt.savefig(pdf_path)
    plt.savefig(png_path)
    plt.close()
    print(f"[Figure 5] Saved:\n  - {pdf_path}\n  - {png_path}")


def plot_figure_6(data, fig_dir):
    """Renders Figure 6 — Parameter Identification and Diagnostic Validation."""
    fig = plt.figure(figsize=(7.5, 8.0))
    gs = gridspec.GridSpec(
        2, 2,
        height_ratios=[1.2, 1.0],
        width_ratios=[1.15, 1.0],
        wspace=0.32,
        hspace=0.36,
        left=0.11, right=0.96, top=0.94, bottom=0.06,
    )

    opt_label = data['optimizer'].upper()
    bj = data['best_json']
    best_params = np.asarray(
        bj.get('best_params_log10', [bj.get('parameters_log10', {}).get(n, PARAM_DEFAULTS[i]) for i, n in enumerate(PARAM_NAMES)]),
        dtype=float,
    )

    # Panel A: Recovered Conductances vs Published Defaults
    ax_a = fig.add_subplot(gs[0, 0])
    ax_a.text(-0.16, 1.08, 'A', transform=ax_a.transAxes, fontsize=11, fontweight='bold', va='top')
    y_pos = np.arange(10)[::-1]
    ax_a.axhspan(-0.5, 4.5, facecolor='#F3E5F5', alpha=0.45, zorder=0)
    ax_a.axhspan(4.5, 9.5, facecolor='#E8F5E9', alpha=0.45, zorder=0)
    for i in range(10):
        yp = y_pos[i]
        ax_a.plot([PARAM_DEFAULTS[i], best_params[i]], [yp, yp], color='#999999', lw=1.0, ls=':', zorder=2)
        ax_a.scatter(PARAM_DEFAULTS[i], yp, color=COLOR_DEFAULT, marker='s', s=26, zorder=3, edgecolors='black', linewidths=0.5)
        is_free = i in FREE_PARAMS
        ax_a.scatter(
            best_params[i], yp,
            color=COLOR_FREE if is_free else COLOR_FROZEN,
            marker='o' if is_free else 'D',
            s=34, zorder=5, edgecolors='black', linewidths=0.6,
        )
    ax_a.set_yticks(y_pos)
    ax_a.set_yticklabels([f"{PARAM_SYMBOLS[i]} ({i})" for i in range(10)], fontsize=7.2)
    ax_a.set_xlabel(r'Conductance ($\log_{10}\ \mathrm{S/cm}^2$)', fontsize=7.5)
    ax_a.set_title(f'Recovered Conductances ({opt_label})', fontsize=8.5, fontweight='bold')
    ax_a.set_xlim(-6.2, -1.8)
    ax_a.grid(True, axis='x', linestyle=':', alpha=0.5)

    # Panel B: Archive Spread across Free Params (0..4)
    ax_b = fig.add_subplot(gs[0, 1])
    ax_b.text(-0.16, 1.08, 'B', transform=ax_b.transAxes, fontsize=11, fontweight='bold', va='top')
    arch = data['archive']
    if arch:
        arch_params = np.array([e['params'] for e in arch])
        arch_fit = np.array([e['fitness'] for e in arch])
        free_y = np.arange(len(FREE_PARAMS))[::-1]
        for row_i, p_idx in enumerate(FREE_PARAMS):
            yp = free_y[row_i]
            vals = arch_params[:, p_idx]
            spread = vals.max() - vals.min()
            ax_b.plot([vals.min(), vals.max()], [yp, yp], color=COLOR_FREE, lw=2.2, alpha=0.4, zorder=2)
            ax_b.scatter(vals, np.full_like(vals, yp), color=COLOR_FREE, s=24, alpha=0.85, edgecolors='black', linewidths=0.5, zorder=3)
            ax_b.text(vals.max() + 0.05, yp, rf"$\Delta={spread:.3f}$", va='center', fontsize=6.2)
        ax_b.set_yticks(free_y)
        ax_b.set_yticklabels([PARAM_SYMBOLS[i] for i in FREE_PARAMS], fontsize=7.2)
        ax_b.set_xlim(PARAM_BOUNDS[FREE_PARAMS, 0].min() - 0.2, PARAM_BOUNDS[FREE_PARAMS, 1].max() + 0.7)
    ax_b.set_xlabel(r'Conductance ($\log_{10}\ \mathrm{S/cm}^2$)', fontsize=7.5)
    ax_b.set_title('Archive Spread (Free Params 0–4)', fontsize=8.5, fontweight='bold')
    ax_b.grid(True, axis='x', linestyle=':', alpha=0.5)

    # Panel C: Empirical Sensitivity Proxy
    ax_c = fig.add_subplot(gs[1, 0])
    ax_c.text(-0.16, 1.08, 'C', transform=ax_c.transAxes, fontsize=11, fontweight='bold', va='top')
    if len(arch) >= 3:
        corrs = []
        for p_idx in FREE_PARAMS:
            vals = arch_params[:, p_idx]
            r = np.corrcoef(vals, arch_fit)[0, 1] if np.std(vals) > 1e-9 and np.std(arch_fit) > 1e-9 else 0.0
            corrs.append(abs(float(r)))
        y_c = np.arange(len(FREE_PARAMS))[::-1]
        ax_c.barh(y_c, corrs, color=COLOR_PRIMARY, height=0.62, edgecolor='black', linewidth=0.5)
        for yp, rv in zip(y_c, corrs):
            ax_c.text(rv + 0.02, yp, f"{rv:.3f}", va='center', fontsize=6.5)
        ax_c.set_yticks(y_c)
        ax_c.set_yticklabels([PARAM_SYMBOLS[i] for i in FREE_PARAMS], fontsize=7.2)
        ax_c.set_xlim(0, 1.15)
    ax_c.set_xlabel(r'Sensitivity Proxy $|r(\theta_i, \mathrm{Loss})|$', fontsize=7.5)
    ax_c.set_title('Empirical Archive Sensitivity', fontsize=8.5, fontweight='bold')
    ax_c.grid(True, axis='x', linestyle=':', alpha=0.5)

    # Panel D: Diagnostic / Validation Features (Held Out from Loss)
    ax_d = fig.add_subplot(gs[1, 1])
    ax_d.text(-0.16, 1.08, 'D', transform=ax_d.transAxes, fontsize=11, fontweight='bold', va='top')
    info_map = dict(bj.get('info', {}))
    for rec in bj.get('features_breakdown', []):
        if 'key' in rec:
            info_map[rec['key']] = rec.get('obtained', np.nan)

    diag_specs = [
        ('state_C_fraction', 'C-State Fraction', VALIDATION_FEATURES['state_C_fraction']['band']),
        ('n_transitions', 'State Transitions', VALIDATION_FEATURES['n_transitions']['band']),
    ]
    y_d = np.arange(len(diag_specs))[::-1]
    for idx_d, (key, label, band) in enumerate(diag_specs):
        yp = y_d[idx_d]
        val = float(info_map.get(key, info_map.get('c_fraction' if key == 'state_C_fraction' else key, 0.0)))
        norm_val = (val - band[0]) / max(band[1] - band[0], 1e-6)
        ax_d.plot([0.0, 1.0], [yp, yp], color='#D1C4E9', lw=6.5, solid_capstyle='round', zorder=2)
        ax_d.scatter(norm_val, yp, color=COLOR_INFO, s=42, edgecolors='black', linewidths=0.6, zorder=4)
        ax_d.text(1.08, yp, f"{val:.3f} (ref: [{band[0]:.2f}, {band[1]:.2f}])", va='center', fontsize=6.4, color=COLOR_INFO)
    ax_d.set_yticks(y_d)
    ax_d.set_yticklabels([s[1] for s in diag_specs], fontsize=7.5)
    ax_d.set_xticks([0.0, 0.5, 1.0])
    ax_d.set_xticklabels(['Band Min', 'Mid', 'Band Max'], fontsize=7.0)
    ax_d.set_xlim(-0.2, 2.2)
    ax_d.set_ylim(-0.6, 1.6)
    ax_d.set_title('Diagnostic State Dynamics (Held Out)', fontsize=8.5, fontweight='bold')
    ax_d.grid(True, axis='x', linestyle=':', alpha=0.4)

    pdf_path = os.path.join(fig_dir, 'figure6_parameter_identification.pdf')
    png_path = os.path.join(fig_dir, 'figure6_parameter_identification.png')
    plt.savefig(pdf_path)
    plt.savefig(png_path)
    plt.close()
    print(f"[Figure 6] Saved:\n  - {pdf_path}\n  - {png_path}")


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description="Generate unified Figure 5 and Figure 6 from optimization artifacts.")
    parser.add_argument('--optimizer', choices=['neuron', 'brian2', 'jaxley', 'gd'], default='neuron', help="Optimizer outputs to plot (default: neuron)")
    parser.add_argument('--opt-dir', type=str, default=DEFAULT_OPT_DIR, help="Directory containing optimization outputs")
    args = parser.parse_args()

    print("=" * 70)
    print(f"Generating Figure 5 and Figure 6 for {args.optimizer.upper()} Unified Pipeline")
    print("=" * 70)

    loaded = load_all_data(args.opt_dir, args.optimizer)
    plot_figure_5(loaded, FIG_DIR)
    plot_figure_6(loaded, FIG_DIR)
