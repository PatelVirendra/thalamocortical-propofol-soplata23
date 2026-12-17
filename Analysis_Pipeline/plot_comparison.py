import os
import pickle
import numpy as np
import matplotlib.pyplot as plt

# Set plotting style for publication-quality figures
plt.rcParams.update({
    'font.family': 'sans-serif',
    'font.sans-serif': ['Arial', 'Helvetica', 'DejaVu Sans'],
    'font.size': 11,
    'axes.labelsize': 12,
    'axes.titlesize': 13,
    'xtick.labelsize': 10,
    'ytick.labelsize': 10,
    'legend.fontsize': 10,
    'figure.titlesize': 14,
    'savefig.bbox': 'tight',
    'savefig.dpi': 300
})

PARAM_NAMES = [
    r'$g_{AMPA}^{PY\rightarrow IN}$',
    r'$g_{GABA_A}^{IN\rightarrow PY}$',
    r'$g_{AMPA}^{TC\rightarrow IN}$',
    r'$g_{AMPA}^{TC\rightarrow PY}$',
    r'$g_{AMPA}^{PY\rightarrow PY}$'
]

PARAM_KEYS = [
    'gAMPA_PY_IN',
    'gGABAA_IN_PY',
    'gAMPA_TC_IN',
    'gAMPA_TC_PY',
    'gAMPA_PY_PY'
]

BOUNDS = [
    (1e-5, 1e-3), # PY_IN
    (1e-5, 1e-3), # IN_PY
    (1e-5, 1e-3), # TC_IN
    (1e-6, 1e-4), # TC_PY
    (1e-6, 1e-4)  # PY_PY
]

def load_histories():
    ga_path = os.path.join('..', 'NEURON-implementation', 'ga_history.pkl')
    if not os.path.exists(ga_path):
        ga_path = 'ga_history.pkl'
        
    jaxley_paths = [
        os.path.join('..', 'Jaxley-implementation', 'jaxley_opt_history.pkl'),
        os.path.join('..', 'NEURON-implementation', 'jaxley_opt_history.pkl'),
        'jaxley_opt_history.pkl'
    ]
    
    ga_history = None
    jaxley_history = None
    
    if os.path.exists(ga_path):
        try:
            with open(ga_path, 'rb') as f:
                ga_history = pickle.load(f)
            print(f"Loaded GA history with {len(ga_history)} generations.")
        except Exception as e:
            print(f"Error loading GA history: {e}")
            
    for jp in jaxley_paths:
        if os.path.exists(jp):
            try:
                with open(jp, 'rb') as f:
                    jaxley_history = pickle.load(f)
                print(f"Loaded Jaxley history with {len(jaxley_history)} steps from {jp}.")
                break
            except Exception as e:
                print(f"Error loading Jaxley history from {jp}: {e}")
                
    return ga_history, jaxley_history

def plot_convergence(ga_hist, jax_hist, save_dir):
    """Plot Best Loss Convergence Comparison."""
    fig, ax = plt.subplots(figsize=(8, 5))
    
    if ga_hist is not None:
        gens = [item['generation'] for item in ga_hist]
        best_losses = [item['best_loss'] for item in ga_hist]
        
        # Plot population loss range (min, max, mean)
        pop_losses = [item['losses'] for item in ga_hist]
        min_losses = [np.min(l) for l in pop_losses]
        max_losses = [np.max(l) for l in pop_losses]
        
        ax.fill_between(gens, min_losses, max_losses, color='#1f77b4', alpha=0.15, label='GA Pop Range')
        ax.plot(gens, best_losses, color='#1f77b4', linewidth=2.5, marker='o', label='GA (Best)')
        
    if jax_hist is not None:
        steps = [item['step'] for item in jax_hist]
        losses = [item['loss'] for item in jax_hist]
        ax.plot(steps, losses, color='#d62728', linewidth=2.5, linestyle='--', label='Jaxley (Grad Descent)')
        
    ax.set_xlabel('Optimization Progress (Generation / Step)')
    ax.set_ylabel('Loss Value')
    ax.set_title('Optimization Convergence Comparison')
    ax.grid(True, linestyle=':', alpha=0.6)
    ax.legend(frameon=True, facecolor='white', edgecolor='none')
    
    os.makedirs(save_dir, exist_ok=True)
    plt.savefig(os.path.join(save_dir, 'convergence_comparison.png'), dpi=300)
    plt.savefig(os.path.join(save_dir, 'convergence_comparison.pdf'))
    plt.close()

def plot_parameter_trajectories(ga_hist, jax_hist, save_dir):
    """Plot trajectories of each parameter over optimization runs."""
    fig, axes = plt.subplots(5, 1, figsize=(10, 12), sharex=False)
    
    for i in range(5):
        ax = axes[i]
        param_name = PARAM_NAMES[i]
        low, high = BOUNDS[i]
        
        # Plot GA best individual trajectories
        if ga_hist is not None:
            gens = [item['generation'] for item in ga_hist]
            # best_params in GA are in log10 scale
            ga_vals = [10**(item['best_params'][i]) for item in ga_hist]
            ax.plot(gens, ga_vals, color='#1f77b4', linewidth=2, marker='o', label='GA Best')
            
            # Spread of population
            pop_vals = []
            for item in ga_hist:
                vals = [10**(ind[i]) for ind in item['population']]
                pop_vals.append(vals)
            pop_vals = np.array(pop_vals)
            ax.fill_between(gens, np.percentile(pop_vals, 25, axis=1), np.percentile(pop_vals, 75, axis=1), 
                            color='#1f77b4', alpha=0.15, label='GA IQR (50%)')
            
        # Plot Jaxley trajectory
        if jax_hist is not None:
            steps = [item['step'] for item in jax_hist]
            # params in Jaxley are already in linear scale
            jax_vals = [item['params'][i] for item in jax_hist]
            ax.plot(steps, jax_vals, color='#d62728', linewidth=2, linestyle='--', label='Jaxley')
            
        ax.set_ylabel(f"{param_name}\n(S/cm²)")
        ax.set_yscale('log')
        ax.set_ylim(low * 0.8, high * 1.2)
        ax.grid(True, which="both", linestyle=':', alpha=0.5)
        if i == 0:
            ax.legend(loc='upper right', frameon=True, ncol=3)
        if i == 4:
            ax.set_xlabel('Optimization Step / Generation')
            
    plt.suptitle('Parameter Search Space Trajectories', y=0.99)
    plt.tight_layout()
    plt.savefig(os.path.join(save_dir, 'parameter_trajectories.png'), dpi=300)
    plt.savefig(os.path.join(save_dir, 'parameter_trajectories.pdf'))
    plt.close()

def plot_final_comparison(ga_hist, jax_hist, save_dir):
    """Plot final bar chart comparing optimized parameters."""
    if ga_hist is None or jax_hist is None:
        print("Skipping final bar comparison (requires both GA and Jaxley history).")
        return
        
    ga_final_log = ga_hist[-1]['best_params']
    ga_final = [10**x for x in ga_final_log]
    jax_final = jax_hist[-1]['params']
    
    fig, ax = plt.subplots(figsize=(9, 5))
    x = np.arange(5)
    width = 0.35
    
    ax.bar(x - width/2, ga_final, width, label='Genetic Algorithm (NEURON)', color='#1f77b4')
    ax.bar(x + width/2, jax_final, width, label='Jaxley Gradient Descent', color='#d62728')
    
    ax.set_ylabel('Conductance Value (S/cm²)')
    ax.set_title('Final Optimized Parameter Values Comparison')
    ax.set_xticks(x)
    ax.set_xticklabels(PARAM_NAMES)
    ax.set_yscale('log')
    ax.set_ylim(1e-6, 2e-3)
    ax.grid(True, which="both", linestyle=':', alpha=0.5)
    ax.legend(frameon=True)
    
    plt.savefig(os.path.join(save_dir, 'final_parameters_comparison.png'), dpi=300)
    plt.savefig(os.path.join(save_dir, 'final_parameters_comparison.pdf'))
    plt.close()

def plot_ratio_clustering(ga_hist, jax_hist, save_dir):
    """Plot Excitation vs Inhibition (E/I) parameter clustering."""
    fig, ax = plt.subplots(figsize=(6, 5.5))
    
    # We plot gAMPA_PY_IN (index 0) vs gGABAA_IN_PY (index 1)
    if ga_hist is not None:
        # Final generation population spread
        final_pop = ga_hist[-1]['population']
        ga_x = [10**ind[0] for ind in final_pop]
        ga_y = [10**ind[1] for ind in final_pop]
        ax.scatter(ga_x, ga_y, color='#1f77b4', alpha=0.5, s=40, edgecolors='k', label='GA Pop (Gen 30)')
        
        # Best solution
        best_x = 10**ga_hist[-1]['best_params'][0]
        best_y = 10**ga_hist[-1]['best_params'][1]
        ax.scatter(best_x, best_y, color='gold', s=120, edgecolors='k', zorder=5, marker='*', label='GA Best')
        
    if jax_hist is not None:
        # Jaxley path
        jax_x = [step['params'][0] for step in jax_hist]
        jax_y = [step['params'][1] for step in jax_hist]
        ax.plot(jax_x, jax_y, color='#d62728', marker='.', markersize=8, linewidth=1.5, alpha=0.8, label='Jaxley Path')
        ax.scatter(jax_x[-1], jax_y[-1], color='cyan', s=120, edgecolors='k', zorder=5, marker='d', label='Jaxley Final')
        
    ax.set_xlabel(r'Excitation ($g_{AMPA}^{PY\rightarrow IN}$)')
    ax.set_ylabel(r'Inhibition ($g_{GABA_A}^{IN\rightarrow PY}$)')
    ax.set_xscale('log')
    ax.set_yscale('log')
    ax.set_xlim(1e-5, 1e-3)
    ax.set_ylim(1e-5, 1e-3)
    ax.set_title('E/I Balance Parameter Space Clustering')
    ax.grid(True, which="both", linestyle=':', alpha=0.5)
    ax.legend(frameon=True, loc='best')
    
    plt.savefig(os.path.join(save_dir, 'ei_parameter_clustering.png'), dpi=300)
    plt.savefig(os.path.join(save_dir, 'ei_parameter_clustering.pdf'))
    plt.close()

if __name__ == '__main__':
    print("=" * 80)
    print("COMPILING OPTIMIZATION HISTORY COMPARISONS")
    print("=" * 80)
    
    ga_hist, jax_hist = load_histories()
    
    if ga_hist is None and jax_hist is None:
        print("Error: No history files (ga_history.pkl or jaxley_opt_history.pkl) found!")
        exit(1)
        
    save_dir = os.path.join('..', 'results', 'figures', 'comparison')
    if not os.path.exists(save_dir):
        save_dir = os.path.join('results', 'figures', 'comparison')
        
    print(f"Generating plots and saving to: {os.path.abspath(save_dir)}")
    
    plot_convergence(ga_hist, jax_hist, save_dir)
    plot_parameter_trajectories(ga_hist, jax_hist, save_dir)
    plot_final_comparison(ga_hist, jax_hist, save_dir)
    plot_ratio_clustering(ga_hist, jax_hist, save_dir)
    
    print("Plots generated successfully!")
    print("=" * 80)
