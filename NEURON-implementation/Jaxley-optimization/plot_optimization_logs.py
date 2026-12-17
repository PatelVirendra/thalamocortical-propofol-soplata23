import os
import re
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import FormatStrFormatter

# Set style for publication quality plots
plt.rcParams.update({
    'font.family': 'serif',
    'font.size': 11,
    'axes.labelsize': 12,
    'axes.titlesize': 12,
    'xtick.labelsize': 10,
    'ytick.labelsize': 10,
    'legend.fontsize': 10,
    'figure.titlesize': 14,
    'lines.linewidth': 1.8,
    'axes.grid': True,
    'grid.alpha': 0.3,
    'grid.linestyle': '--'
})

# Ground truth values from NEURON genetic algorithm configuration
GROUND_TRUTH = {
    'gAMPA_PY_IN': 7.886936e-05,
    'gGABAA_IN_PY': 1.652428e-04,
    'gAMPA_TC_IN': 7.707589e-05,
    'gAMPA_TC_PY': 1.456788e-05,
    'gAMPA_PY_PY': 5.099540e-06
}

LOG_FILES = {
    'identity_with_fix': 'jaxley_opt_identity_test_with_soft_rate_fix.log',
    'identity_without_fix': 'jaxley_opt_identity_test_without_soft_rate_fix.log',
    'no_curriculum': 'jaxley_opt_no_curriculum_config_init.log',
    'curriculum_config_init': 'jaxley_opt_curriculum_config_init.log',
    'curriculum_random_init': 'jaxley_opt_curriculum_random_init.log',
    'divergent': 'jaxley_opt_curriculum_config_init_divergent.log'
}

PARAM_KEYS = list(GROUND_TRUTH.keys())

PRETTY_LABELS = {
    'gAMPA_PY_IN': r'$g_{AMPA, PY\rightarrow IN}$',
    'gGABAA_IN_PY': r'$g_{GABAA, IN\rightarrow PY}$',
    'gAMPA_TC_IN': r'$g_{AMPA, TC\rightarrow IN}$',
    'gAMPA_TC_PY': r'$g_{AMPA, TC\rightarrow PY}$',
    'gAMPA_PY_PY': r'$g_{AMPA, PY\rightarrow PY}$'
}

def parse_log_file(filepath):
    """
    Parses a jaxley optimization log file and returns a dictionary of lists containing:
    - iteration index
    - total loss, rate loss, EEG ratio losses, amplitude loss
    - parameters and relative errors
    - grad norms
    - phase index (1, 2, or 3)
    - discrete and soft firing rates per cell type
    """
    data = {
        'iter': [], 'phase': [], 'loss': [], 'rate_loss': [], 
        'eeg_i_ratio': [], 'eeg_c_ratio': [], 'amp_loss': [],
        'gAMPA_PY_IN': [], 'gGABAA_IN_PY': [], 'gAMPA_TC_IN': [], 'gAMPA_TC_PY': [], 'gAMPA_PY_PY': [],
        'err_gAMPA_PY_IN': [], 'err_gGABAA_IN_PY': [], 'err_gAMPA_TC_IN': [], 'err_gAMPA_TC_PY': [], 'err_gAMPA_PY_PY': [],
        'grad_norms': [],
        # Firing rates per cell type
        'PY_discrete': [], 'PY_soft': [],
        'IN_discrete': [], 'IN_soft': [],
        'TC_discrete': [], 'TC_soft': [],
        'RE_discrete': [], 'RE_soft': []
    }
    
    if not os.path.exists(filepath):
        print(f"Warning: File {filepath} not found.")
        return data

    with open(filepath, 'r') as f:
        content = f.read()

    # Split into iterations
    iter_blocks = re.split(r'--- Iter ', content)
    
    for block in iter_blocks[1:]:
        lines = block.split('\n')
        header = lines[0]
        
        # Parse iteration number
        iter_match = re.match(r'(\d+)/', header)
        if not iter_match:
            continue
        it = int(iter_match.group(1))
        
        # Parse phase if present
        phase = 3
        if 'Phase' in header:
            phase_match = re.search(r'Phase (\d+)', header)
            if phase_match:
                phase = int(phase_match.group(1))
            
        # Parse values
        loss_val = np.nan
        rate_loss = np.nan
        eeg_i = np.nan
        eeg_c = np.nan
        amp = np.nan
        grads = []
        
        # Firing rates
        rates = {'PY': (np.nan, np.nan), 'IN': (np.nan, np.nan), 
                 'TC': (np.nan, np.nan), 'RE': (np.nan, np.nan)}
        
        params = {k: np.nan for k in GROUND_TRUTH}
        errs = {k: np.nan for k in GROUND_TRUTH}
        
        for line in lines[1:]:
            line = line.strip()
            if line.startswith('Total Loss:'):
                m = re.match(r'Total Loss:\s*([\d\.e\-nan]+)', line)
                if m and m.group(1) != 'nan':
                    loss_val = float(m.group(1))
            elif line.startswith('Rate Loss:'):
                m = re.match(r'Rate Loss:\s*([\d\.e\-nan]+)', line)
                if m and m.group(1) != 'nan':
                    rate_loss = float(m.group(1))
                # Parse per-cell-type rates: PY=7.46 [soft=7.60], IN=13.35 [soft=13.11], ...
                for cell in ['PY', 'IN', 'TC', 'RE']:
                    m_rate = re.search(rf'{cell}=([\d\.]+)\s*\[soft=([\d\.]+)\]', line)
                    if m_rate:
                        rates[cell] = (float(m_rate.group(1)), float(m_rate.group(2)))
            elif line.startswith('EEG Losses:'):
                m_i = re.search(r'I-ratio=([\d\.e\-nan]+)', line)
                m_c = re.search(r'C-ratio=([\d\.e\-nan]+)', line)
                if m_i and m_i.group(1) != 'nan':
                    eeg_i = float(m_i.group(1))
                if m_c and m_c.group(1) != 'nan':
                    eeg_c = float(m_c.group(1))
            elif line.startswith('Amplitude Loss:'):
                m = re.match(r'Amplitude Loss:\s*([\d\.e\-nan]+)', line)
                if m and m.group(1) != 'nan':
                    amp = float(m.group(1))
            elif line.startswith('Grad norms (per batch):'):
                m = re.match(r'Grad norms \(per batch\):\s*\[(.*)\]', line)
                if m:
                    parts = m.group(1).split(',')
                    for p in parts:
                        p = p.strip()
                        if p != 'nan':
                            try:
                                grads.append(float(p))
                            except ValueError:
                                pass
            elif '=' in line and any(k in line for k in GROUND_TRUTH):
                for k in GROUND_TRUTH:
                    if k in line:
                        m = re.search(rf'{k}\s*=\s*([\d\.e\-]+)\s*\(rel err:\s*([\d\.]+)%\)', line)
                        if m:
                            params[k] = float(m.group(1))
                            errs[k] = float(m.group(2))
                            
        # Append parsed data
        data['iter'].append(it)
        data['phase'].append(phase)
        data['loss'].append(loss_val)
        data['rate_loss'].append(rate_loss)
        data['eeg_i_ratio'].append(eeg_i)
        data['eeg_c_ratio'].append(eeg_c)
        data['amp_loss'].append(amp)
        data['grad_norms'].append(grads)
        
        for k in GROUND_TRUTH:
            data[k].append(params[k])
            data['err_' + k].append(errs[k])
            
        for cell in ['PY', 'IN', 'TC', 'RE']:
            data[f'{cell}_discrete'].append(rates[cell][0])
            data[f'{cell}_soft'].append(rates[cell][1])
            
    return data

def plot_rate_loss(parsed_data, save_dir):
    """
    Figure 1: Rate Loss Convergence Comparison
    """
    plt.figure(figsize=(7, 4.5))
    
    d_curr = parsed_data['curriculum_config_init']
    if d_curr['iter']:
        plt.plot(d_curr['iter'], d_curr['rate_loss'], label='Curriculum (Config Init)', color='#1f77b4', zorder=3)
        phases = np.array(d_curr['phase'])
        iters = np.array(d_curr['iter'])
        p2_idx = np.where(phases == 2)[0]
        p3_idx = np.where(phases == 3)[0]
        if len(p2_idx) > 0:
            plt.axvline(x=iters[p2_idx[0]], color='grey', linestyle=':', alpha=0.7)
            plt.text(iters[p2_idx[0]]-0.5, 4.2, 'Phase 2 (10s)', rotation=90, verticalalignment='top', fontsize=9, color='grey')
        if len(p3_idx) > 0:
            plt.axvline(x=iters[p3_idx[0]], color='grey', linestyle=':', alpha=0.7)
            plt.text(iters[p3_idx[0]]-0.5, 4.2, 'Phase 3 (22.5s)', rotation=90, verticalalignment='top', fontsize=9, color='grey')

    d_rand = parsed_data['curriculum_random_init']
    if d_rand['iter']:
        plt.plot(d_rand['iter'], d_rand['rate_loss'], label='Curriculum (Random Init)', color='#2ca02c', zorder=2)
        
    d_no_curr = parsed_data['no_curriculum']
    if d_no_curr['iter']:
        plt.plot(d_no_curr['iter'], d_no_curr['rate_loss'], label='No Curriculum (Config Init)', color='#ff7f0e', linestyle='--', alpha=0.9, zorder=1)

    plt.xlabel('Optimization Iteration')
    plt.ylabel('Rate Matching Loss (soft-spike rates)')
    plt.title('Rate Loss Convergence Comparison')
    plt.legend(loc='upper right')
    plt.tight_layout()
    
    plt.savefig(os.path.join(save_dir, 'rate_loss_convergence.png'), dpi=300)
    plt.savefig(os.path.join(save_dir, 'rate_loss_convergence.pdf'))
    plt.close()

def plot_parameter_panel(parsed_data, save_dir):
    """
    Figure 2: 5-row parameter trajectory panel comparing curriculum runs
    """
    fig, axes = plt.subplots(5, 1, figsize=(8, 11), sharex=True)
    
    d_curr = parsed_data['curriculum_config_init']
    d_rand = parsed_data['curriculum_random_init']
    
    for idx, k in enumerate(PARAM_KEYS):
        ax = axes[idx]
        gt_val = GROUND_TRUTH[k]
        
        ax.axhline(y=np.log10(gt_val), color='red', linestyle='--', label='Ground Truth', alpha=0.8)
        
        if d_curr['iter']:
            valid_idx = [i for i, val in enumerate(d_curr[k]) if not np.isnan(val)]
            iters = [d_curr['iter'][i] for i in valid_idx]
            vals = [np.log10(d_curr[k][i]) for i in valid_idx]
            ax.plot(iters, vals, label='Curriculum (Config Init)', color='#1f77b4')
            
        if d_rand['iter']:
            valid_idx = [i for i, val in enumerate(d_rand[k]) if not np.isnan(val)]
            iters = [d_rand['iter'][i] for i in valid_idx]
            vals = [np.log10(d_rand[k][i]) for i in valid_idx]
            ax.plot(iters, vals, label='Curriculum (Random Init)', color='#2ca02c')
            
        ax.set_ylabel(r'$\log_{10}(g)$ $(S/cm^2)$')
        ax.set_title(PRETTY_LABELS[k])
        ax.yaxis.set_major_formatter(FormatStrFormatter('%.2f'))
        
        if idx == 0:
            ax.legend(loc='upper right', ncol=3, framealpha=0.9)
            
        if d_curr['iter']:
            phases = np.array(d_curr['phase'])
            curr_iters = np.array(d_curr['iter'])
            p2_idx = np.where(phases == 2)[0]
            p3_idx = np.where(phases == 3)[0]
            if len(p2_idx) > 0:
                ax.axvline(x=curr_iters[p2_idx[0]], color='grey', linestyle=':', alpha=0.4)
            if len(p3_idx) > 0:
                ax.axvline(x=curr_iters[p3_idx[0]], color='grey', linestyle=':', alpha=0.4)
                
    axes[-1].set_xlabel('Optimization Iteration')
    plt.suptitle('Synaptic Conductance Trajectories during Curriculum Learning', y=0.99)
    plt.tight_layout()
    
    plt.savefig(os.path.join(save_dir, 'parameter_trajectories.png'), dpi=300)
    plt.savefig(os.path.join(save_dir, 'parameter_trajectories.pdf'))
    plt.close()

def plot_gradient_norms(parsed_data, save_dir):
    """
    Figure 3: Gradient Norm Distribution across Curriculum Phases
    """
    d_curr = parsed_data['curriculum_config_init']
    if not d_curr['iter']:
        return
        
    phase_1_norms = []
    phase_2_norms = []
    phase_3_norms = []
    
    for i, phase in enumerate(d_curr['phase']):
        norms = d_curr['grad_norms'][i]
        if not norms:
            continue
        norms = [n for n in norms if not np.isnan(n)]
        if phase == 1:
            phase_1_norms.extend(norms)
        elif phase == 2:
            phase_2_norms.extend(norms)
        elif phase == 3:
            phase_3_norms.extend(norms)
            
    plt.figure(figsize=(6.5, 4.5))
    
    data_to_plot = []
    labels = []
    if phase_1_norms:
        data_to_plot.append(phase_1_norms)
        labels.append('Phase 1 (5s)\nRate-Only')
    if phase_2_norms:
        data_to_plot.append(phase_2_norms)
        labels.append('Phase 2 (10s)\nRate-Only')
    if phase_3_norms:
        data_to_plot.append(phase_3_norms)
        labels.append('Phase 3 (22.5s)\nFull Loss')
        
    if not data_to_plot:
        plt.close()
        return
        
    plt.boxplot(data_to_plot, tick_labels=labels, patch_artist=True,
                boxprops=dict(facecolor='#1f77b4', alpha=0.6, color='#1f77b4'),
                medianprops=dict(color='black', linewidth=1.5),
                flierprops=dict(marker='o', markerfacecolor='red', markersize=4, linestyle='none', alpha=0.5))
                
    plt.yscale('log')
    plt.ylabel('Gradient L2 Norm per Seed (Log Scale)')
    plt.title('Exploding Gradient Distribution Across Curriculum Phases')
    plt.tight_layout()
    
    plt.savefig(os.path.join(save_dir, 'gradient_norm_distributions.png'), dpi=300)
    plt.savefig(os.path.join(save_dir, 'gradient_norm_distributions.pdf'))
    plt.close()

def plot_lr_sensitivity(parsed_data, save_dir):
    """
    Figure 4: Learning Rate Sensitivity (LR=0.03 vs LR=0.10)
    """
    plt.figure(figsize=(6.5, 4))
    
    d_curr = parsed_data['curriculum_config_init']
    d_div = parsed_data['divergent']
    
    if d_curr['iter']:
        iters_c = [it for it in d_curr['iter'] if it <= 5]
        loss_c = d_curr['loss'][:len(iters_c)]
        plt.plot(iters_c, loss_c, marker='o', label='Stable (LR = 0.03)', color='#1f77b4')
        
    if d_div['iter']:
        iters_d = [it for it in d_div['iter'] if it <= 5]
        loss_d = d_div['loss'][:len(iters_d)]
        plt.plot(iters_d, loss_d, marker='x', linestyle='--', label='Divergent (LR = 0.10)', color='red')
        
    plt.xlabel('Optimization Iteration')
    plt.ylabel('Total Firing Rate Loss')
    plt.title('Learning Rate Sensitivity in Chaotic Spiking Regime')
    plt.xticks(range(1, 6))
    plt.legend()
    plt.tight_layout()
    
    plt.savefig(os.path.join(save_dir, 'learning_rate_sensitivity.png'), dpi=300)
    plt.savefig(os.path.join(save_dir, 'learning_rate_sensitivity.pdf'))
    plt.close()

def plot_identity_test_comparison(parsed_data, save_dir):
    """
    Figure 5: Identity Test Comparison — Without vs With Soft Rate Fix.
    Top panel: TC soft vs discrete rate mismatch.
    Bottom panel: Maximum parameter relative error across iterations.
    """
    d_nofix = parsed_data.get('identity_without_fix', {})
    d_fix = parsed_data.get('identity_with_fix', {})
    
    if not d_nofix.get('iter') or not d_fix.get('iter'):
        print("Warning: Identity test log files not found, skipping Figure 5.")
        return
        
    fig, axes = plt.subplots(2, 1, figsize=(8, 7), sharex=True)
    
    # --- Top panel: TC soft vs discrete rate ---
    ax1 = axes[0]
    
    # Without fix: TC soft and discrete
    ax1.plot(d_nofix['iter'], d_nofix['TC_soft'], color='red', linestyle='-', marker='x', markersize=5,
             label='TC Soft Rate (without fix)')
    ax1.plot(d_nofix['iter'], d_nofix['TC_discrete'], color='red', linestyle='--', alpha=0.6,
             label='TC Discrete Rate (without fix)')
    
    # With fix: TC soft and discrete
    ax1.plot(d_fix['iter'], d_fix['TC_soft'], color='#1f77b4', linestyle='-', marker='o', markersize=4,
             label='TC Soft Rate (with fix)')
    ax1.plot(d_fix['iter'], d_fix['TC_discrete'], color='#1f77b4', linestyle='--', alpha=0.6,
             label='TC Discrete Rate (with fix)')
    
    ax1.set_ylabel('TC Firing Rate (Hz)')
    ax1.set_title('TC Cell Soft vs Discrete Rate: Effect of Threshold Fix ($-25$ mV $\\rightarrow$ $-15$ mV)')
    ax1.legend(loc='upper left', fontsize=9)
    
    # --- Bottom panel: Max relative error across all 5 parameters ---
    ax2 = axes[1]
    
    # Compute max rel error per iteration for each run
    def get_max_errors(d):
        max_errs = []
        for i in range(len(d['iter'])):
            errs = [d[f'err_{k}'][i] for k in PARAM_KEYS if not np.isnan(d[f'err_{k}'][i])]
            max_errs.append(max(errs) if errs else np.nan)
        return max_errs
    
    max_err_nofix = get_max_errors(d_nofix)
    max_err_fix = get_max_errors(d_fix)
    
    ax2.plot(d_nofix['iter'], max_err_nofix, color='red', marker='x', markersize=5,
             label='Without Soft Rate Fix')
    ax2.plot(d_fix['iter'], max_err_fix, color='#1f77b4', marker='o', markersize=4,
             label='With Soft Rate Fix')
    ax2.axhline(y=10.0, color='green', linestyle=':', alpha=0.7, label='10% Error Threshold')
    
    ax2.set_ylabel('Max Relative Error (%)')
    ax2.set_xlabel('Optimization Iteration')
    ax2.set_title('Parameter Stability at Ground Truth: Identity Test')
    ax2.legend(loc='upper left', fontsize=9)
    
    plt.suptitle('Identity Test: Diagnosing and Resolving TC Soft-Spike Rate Bias', y=0.99)
    plt.tight_layout()
    
    plt.savefig(os.path.join(save_dir, 'identity_test_comparison.png'), dpi=300)
    plt.savefig(os.path.join(save_dir, 'identity_test_comparison.pdf'))
    plt.close()

def print_summary_table(parsed_data):
    """
    Prints a markdown table highlighting the final parameters and errors.
    """
    print("\n### Final Parameters and Relative Errors (at end of available iterations)\n")
    print("| Parameter | Ground Truth | No-Curriculum (Iter 50) | Curriculum Config-Init (Iter 50) | Curriculum Random-Init (Iter 50) |")
    print("| :--- | :---: | :---: | :---: | :---: |")
    
    for k in GROUND_TRUTH:
        gt = GROUND_TRUTH[k]
        
        def get_last_info(data_dict):
            valid_idx = [i for i, val in enumerate(data_dict[k]) if not np.isnan(val)]
            if not valid_idx:
                return "N/A", "N/A"
            idx = valid_idx[-1]
            val = data_dict[k][idx]
            err = data_dict['err_' + k][idx]
            return f"{val:.4e}", f"{err:.1f}%"
            
        no_curr_val, no_curr_err = get_last_info(parsed_data['no_curriculum'])
        curr_c_val, curr_c_err = get_last_info(parsed_data['curriculum_config_init'])
        curr_r_val, curr_r_err = get_last_info(parsed_data['curriculum_random_init'])
        
        print(f"| `{k}` | {gt:.4e} | {no_curr_val} ({no_curr_err}) | {curr_c_val} ({curr_c_err}) | {curr_r_val} ({curr_r_err}) |")

if __name__ == '__main__':
    script_dir = os.path.dirname(os.path.abspath(__file__))
    
    # Parse all logs
    parsed_data = {}
    for name, filename in LOG_FILES.items():
        filepath = os.path.join(script_dir, filename)
        parsed_data[name] = parse_log_file(filepath)
        print(f"Parsed {len(parsed_data[name]['iter'])} iterations from {filename}")
        
    # Generate figures
    plot_rate_loss(parsed_data, script_dir)
    plot_parameter_panel(parsed_data, script_dir)
    plot_gradient_norms(parsed_data, script_dir)
    plot_lr_sensitivity(parsed_data, script_dir)
    plot_identity_test_comparison(parsed_data, script_dir)
    
    print("\nVisualizations successfully generated in PNG and PDF formats.")
    print_summary_table(parsed_data)
