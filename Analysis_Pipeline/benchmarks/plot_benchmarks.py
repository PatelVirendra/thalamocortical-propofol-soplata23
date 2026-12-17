#!/usr/bin/env python3
"""
plot_benchmarks.py
Parses the benchmark JSON file and generates a systematic 6-panel performance figure
following the layout and publication-standard style of generate_cross_framework_figure.py.
"""

import os
import sys
import json
import argparse
import glob
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

# Set PLOS Computational Biology-style plotting parameters (matching cross-framework figure)
plt.rcParams.update({
    'font.family': 'sans-serif',
    'font.sans-serif': ['Arial', 'Helvetica', 'DejaVu Sans'],
    'font.size': 8,
    'axes.labelsize': 8,
    'axes.titlesize': 9,
    'xtick.labelsize': 7,
    'ytick.labelsize': 7,
    'legend.fontsize': 7,
    'legend.title_fontsize': 7,
    'figure.titlesize': 11,
    'savefig.bbox': 'tight',
    'savefig.dpi': 600,
    'axes.linewidth': 0.5,
    'xtick.major.width': 0.5,
    'ytick.major.width': 0.5,
    'xtick.minor.width': 0.3,
    'ytick.minor.width': 0.3,
    'svg.fonttype': 'none',
})

# Color Palette (matching cross-framework colors)
COLORS = {
    "neuron": "#2166AC",  # steel blue
    "brian2": "#B2182B",  # crimson
    "jaxley": "#1B7837"   # forest green
}

GPU_HATCH = "//"
REF_COLOR = "#808080"  # Gray reference lines

# Shorthands and Names
FW_SHORT = {
    "neuron": "N",
    "brian2": "B",
    "jaxley": "J"
}

def get_project_root():
    script_dir = os.path.dirname(os.path.abspath(__file__))
    if os.path.basename(script_dir) == 'benchmarks':
        return os.path.abspath(os.path.join(script_dir, "..", ".."))
    elif os.path.basename(script_dir) == 'Analysis_Pipeline':
        return os.path.abspath(os.path.join(script_dir, ".."))
    return os.path.abspath(script_dir)

def load_data(json_path):
    """Loads benchmark JSON results."""
    with open(json_path, 'r') as f:
        return json.load(f)

def get_mean_std(runs, fw, device, size, key):
    """Computes mean and std of a key for a given fw, device, and size."""
    matching = [r for r in runs if r["framework"] == fw and r["device"] == device and r["size"] == size and r["exit_code"] == 0]
    if not matching:
        return 0.0, 0.0
    vals = [r[key] for r in matching]
    return np.mean(vals), np.std(vals)

def get_sweep_mean_std(runs, fw, size, threads, key):
    """Computes mean and std of a key for CPU sweeps."""
    matching = [r for r in runs if r["framework"] == fw and r["size"] == size and r["threads"] == threads and r["exit_code"] == 0]
    if not matching:
        return 0.0, 0.0
    vals = [r[key] for r in matching]
    return np.mean(vals), np.std(vals)

def main():
    root = get_project_root()
    default_input_dir = os.path.join(root, "Analysis_Pipeline", "benchmarks")
    default_output_dir = os.path.join(root, "Analysis_Pipeline", "figures")
    
    parser = argparse.ArgumentParser(description="Plot benchmark figures.")
    parser.add_argument("--input", type=str, default=None, help="Path to input JSON file.")
    parser.add_argument("--output_dir", type=str, default=default_output_dir, help="Directory to save figures.")
    args = parser.parse_args()
    
    # Auto-detect latest JSON if input is not specified
    if args.input is None:
        files = glob.glob(os.path.join(default_input_dir, "*.json"))
        if not files:
            print(f"Error: No benchmark JSON files found in {default_input_dir}")
            sys.exit(1)
        # Select latest modified file
        args.input = max(files, key=os.path.getmtime)
        
    print(f"Loading data from {args.input}...")
    data = load_data(args.input)
    
    os.makedirs(args.output_dir, exist_ok=True)
    
    # Extract run categories
    sweeps = data.get("cpu_sweeps", [])
    scaling = data.get("scaling_runs", [])
    memory = data.get("memory_runs", [])
    best_threads = data.get("best_thread_counts", {"neuron": 1, "brian2": 1, "jaxley": 1})
    
    duration_ms = data["metadata"]["duration_ms"]
    gpu_enabled = data["metadata"]["gpu_enabled"]
    
    # Setup Figure (2x3 grid, matching PLOS double-column dimensions: 7.1 x 5.2 inches)
    fig = plt.figure(figsize=(7.1, 5.2))
    gs = fig.add_gridspec(2, 3, wspace=0.38, hspace=0.45,
                          left=0.08, right=0.98, top=0.92, bottom=0.09)
    
    # Unique network sizes
    sizes = sorted(list(set(r["size"] for r in scaling)))
    if not sizes:
        sizes = [80]
        
    # -------------------------------------------------------------------------
    # PANEL A: Wall-Clock vs Network Size (Log-Log)
    # -------------------------------------------------------------------------
    ax_a = fig.add_subplot(gs[0, 0])
    ax_a.set_title(r"$\bf{A}$  Wall-Clock Scaling", fontsize=8.5, loc='left', pad=4)
    
    for fw, color in COLORS.items():
        s_lbl = FW_SHORT[fw]
        # CPU 1 thread
        means_cpu, stds_cpu = [], []
        for s in sizes:
            m, sd = get_mean_std(scaling, fw, "cpu_1", s, "wall_time")
            means_cpu.append(m)
            stds_cpu.append(sd)
        if any(means_cpu):
            ax_a.errorbar(sizes, means_cpu, yerr=stds_cpu, fmt="-o", color=color, label=f"{s_lbl} (CPU 1th)", markersize=2.5, lw=0.8, capsize=1.5)
            
        # GPU (if enabled)
        if gpu_enabled:
            means_gpu, stds_gpu = [], []
            for s in sizes:
                m, sd = get_mean_std(scaling, fw, "gpu", s, "wall_time")
                means_gpu.append(m)
                stds_gpu.append(sd)
            if any(means_gpu):
                ax_a.errorbar(sizes, means_gpu, yerr=stds_gpu, fmt="--s", color=color, label=f"{s_lbl} (GPU)", markersize=2.5, lw=0.8, capsize=1.5)
                
    # Add O(N) and O(N^2) reference lines
    if len(sizes) > 1:
        ref_x = np.array(sizes)
        y0_n = means_cpu[0] if any(means_cpu) else 1.0
        ref_y_n = y0_n * (ref_x / ref_x[0])
        ax_a.plot(ref_x, ref_y_n, "--", color=REF_COLOR, alpha=0.5, label=r"$\mathcal{O}(N)$", lw=0.7)
        ref_y_n2 = y0_n * ((ref_x / ref_x[0]) ** 2)
        ax_a.plot(ref_x, ref_y_n2, ":", color=REF_COLOR, alpha=0.5, label=r"$\mathcal{O}(N^2)$", lw=0.7)
        
    ax_a.set_xscale("log")
    ax_a.set_yscale("log")
    ax_a.set_xlabel("Network Size ($N$)", labelpad=2)
    ax_a.set_ylabel("Total Wall-Clock Time (s)", labelpad=2)
    ax_a.set_xticks(sizes)
    ax_a.set_xticklabels([str(s) for s in sizes])
    ax_a.legend(frameon=True, facecolor="white", edgecolor="none", ncol=2, fontsize=5.5, borderpad=0.2, labelspacing=0.2, columnspacing=0.5, loc="upper left")
    ax_a.grid(True, which="both", ls="-", alpha=0.2, lw=0.4)
    
    # -------------------------------------------------------------------------
    # PANEL B: Compilation vs Execution Stacked Bar (N=160, 1th vs GPU)
    # -------------------------------------------------------------------------
    ax_b = fig.add_subplot(gs[0, 1])
    ax_b.set_title(r"$\bf{B}$  Build & Exec Time ($N=160$)", fontsize=8.5, loc='left', pad=4)
    
    bar_width = 0.55
    bar_positions = []
    bar_labels = []
    
    pos = 0
    for fw in COLORS.keys():
        s_lbl = FW_SHORT[fw]
        # CPU 1th
        c_init, _ = get_mean_std(scaling, fw, "cpu_1", 160, "init_time")
        c_exec, _ = get_mean_std(scaling, fw, "cpu_1", 160, "exec_time")
        
        ax_b.bar(pos, c_init, bar_width, color=COLORS[fw], alpha=0.4, edgecolor="black", linewidth=0.4)
        ax_b.bar(pos, c_exec, bar_width, bottom=c_init, color=COLORS[fw], edgecolor="black", linewidth=0.4)
        bar_positions.append(pos)
        bar_labels.append(f"{s_lbl}\nCPU")
        pos += 1
        
        # GPU
        if gpu_enabled:
            g_init, _ = get_mean_std(scaling, fw, "gpu", 160, "init_time")
            g_exec, _ = get_mean_std(scaling, fw, "gpu", 160, "exec_time")
            
            ax_b.bar(pos, g_init, bar_width, color=COLORS[fw], alpha=0.3, edgecolor="black", linewidth=0.4, hatch=GPU_HATCH)
            ax_b.bar(pos, g_exec, bar_width, bottom=g_init, color=COLORS[fw], alpha=0.8, edgecolor="black", linewidth=0.4, hatch=GPU_HATCH)
            bar_positions.append(pos)
            bar_labels.append(f"{s_lbl}\nGPU")
            pos += 1
            
    # Draw custom legend for stacked bar
    import matplotlib.patches as mpatches
    comp_patch = mpatches.Patch(color="gray", alpha=0.4, label="Build / Compile")
    exec_patch = mpatches.Patch(color="gray", alpha=1.0, label="Simulation Run")
    ax_b.legend(handles=[comp_patch, exec_patch], frameon=True, fontsize=5.8, borderpad=0.2, labelspacing=0.2, loc="upper left")
    
    ax_b.set_ylabel("Time (s)", labelpad=2)
    ax_b.set_xticks(bar_positions)
    ax_b.set_xticklabels(bar_labels, fontsize=6)
    ax_b.grid(True, axis="y", ls="-", alpha=0.2, lw=0.4)
    
    # -------------------------------------------------------------------------
    # PANEL C: Multi-Thread/MPI Speedup (N=160 vs N=1280)
    # -------------------------------------------------------------------------
    ax_c = fig.add_subplot(gs[0, 2])
    ax_c.set_title(r"$\bf{C}$  Multi-Thread Speedup", fontsize=8.5, loc='left', pad=4)
    
    sweep_threads = sorted(list(set(r["threads"] for r in sweeps)))
    if not sweep_threads:
        sweep_threads = [1]
        
    for fw, color in COLORS.items():
        s_lbl = FW_SHORT[fw]
        # Speedup for N=1280
        t1_1280, _ = get_sweep_mean_std(sweeps, fw, 1280, 1, "exec_time")
        if t1_1280 > 0:
            speedups_1280 = []
            for th in sweep_threads:
                te, _ = get_sweep_mean_std(sweeps, fw, 1280, th, "exec_time")
                speedups_1280.append(t1_1280 / te if te > 0 else 0)
            ax_c.plot(sweep_threads, speedups_1280, "-o", color=color, label=f"{s_lbl} (1280)", markersize=2.5, lw=0.8)
            
        # Speedup for N=160
        t1_160, _ = get_sweep_mean_std(sweeps, fw, 160, 1, "exec_time")
        if t1_160 > 0:
            speedups_160 = []
            for th in sweep_threads:
                te, _ = get_sweep_mean_std(sweeps, fw, 160, th, "exec_time")
                speedups_160.append(t1_160 / te if te > 0 else 0)
            ax_c.plot(sweep_threads, speedups_160, "--^", color=color, label=f"{s_lbl} (160)", markersize=2.5, lw=0.8)
            
    # Ideal line
    ax_c.plot(sweep_threads, sweep_threads, "--", color=REF_COLOR, alpha=0.5, label="Ideal", lw=0.7)
    ax_c.set_xlabel("Threads / MPI Ranks", labelpad=2)
    ax_c.set_ylabel("Speedup ($T_1 / T_n$)", labelpad=2)
    ax_c.legend(frameon=True, facecolor="white", edgecolor="none", ncol=2, fontsize=5.5, borderpad=0.2, labelspacing=0.2, columnspacing=0.5, loc="upper left")
    ax_c.grid(True, ls="-", alpha=0.2, lw=0.4)
    
    # -------------------------------------------------------------------------
    # PANEL D: Peak Memory Footprint (Solid: CPU RAM, Dashed: GPU VRAM)
    # -------------------------------------------------------------------------
    ax_d = fig.add_subplot(gs[1, 0])
    ax_d.set_title(r"$\bf{D}$  Peak Memory Footprint", fontsize=8.5, loc='left', pad=4)
    
    for fw, color in COLORS.items():
        s_lbl = FW_SHORT[fw]
        # CPU Memory (at best thread count)
        means_mem_cpu, stds_mem_cpu = [], []
        for s in sizes:
            m, sd = get_mean_std(memory, fw, "cpu_best", s, "peak_rss")
            # Convert MB to GB
            means_mem_cpu.append(m / 1024.0)
            stds_mem_cpu.append(sd / 1024.0)
        if any(means_mem_cpu):
            ax_d.errorbar(sizes, means_mem_cpu, yerr=stds_mem_cpu, fmt="-o", color=color, label=f"{s_lbl} (RAM)", markersize=2.5, lw=0.8, capsize=1.5)
            
        # GPU Memory (if enabled)
        if gpu_enabled:
            means_mem_gpu, stds_mem_gpu = [], []
            for s in sizes:
                m, sd = get_mean_std(memory, fw, "gpu", s, "peak_vram")
                # Convert MB to GB
                means_mem_gpu.append(m / 1024.0)
                stds_mem_gpu.append(sd / 1024.0)
            if any(means_mem_gpu):
                ax_d.errorbar(sizes, means_mem_gpu, yerr=stds_mem_gpu, fmt="--s", color=color, label=f"{s_lbl} (VRAM)", markersize=2.5, lw=0.8, capsize=1.5)
                
    ax_d.set_xscale("log")
    ax_d.set_yscale("log")
    ax_d.set_xlabel("Network Size ($N$)", labelpad=2)
    ax_d.set_ylabel("Peak Memory (GB)", labelpad=2)
    ax_d.set_xticks(sizes)
    ax_d.set_xticklabels([str(s) for s in sizes])
    ax_d.legend(frameon=True, facecolor="white", edgecolor="none", ncol=2, fontsize=5.5, borderpad=0.2, labelspacing=0.2, columnspacing=0.5, loc="upper left")
    ax_d.grid(True, which="both", ls="-", alpha=0.2, lw=0.4)
    
    # -------------------------------------------------------------------------
    # PANEL E: GPU Speedup Factor ($T_{CPU, best} / T_{GPU}$)
    # -------------------------------------------------------------------------
    ax_e = fig.add_subplot(gs[1, 1])
    ax_e.set_title(r"$\bf{E}$  GPU Speedup Factor", fontsize=8.5, loc='left', pad=4)
    
    if gpu_enabled:
        for fw, color in COLORS.items():
            s_lbl = FW_SHORT[fw]
            gpu_speedups = []
            for s in sizes:
                cpu_time, _ = get_mean_std(scaling, fw, "cpu_best", s, "exec_time")
                gpu_time, _ = get_mean_std(scaling, fw, "gpu", s, "exec_time")
                gpu_speedups.append(cpu_time / gpu_time if gpu_time > 0 else 0)
            if any(gpu_speedups):
                ax_e.plot(sizes, gpu_speedups, "-o", color=color, label=f"{s_lbl} ({fw.capitalize()})", markersize=2.5, lw=0.8)
                
    # Break-even line
    ax_e.axhline(1.0, linestyle="--", color=REF_COLOR, alpha=0.7, label="Break-even (1.0)", lw=0.7)
    ax_e.set_xscale("log")
    ax_e.set_xlabel("Network Size ($N$)", labelpad=2)
    ax_e.set_ylabel(r"Speedup ($T_{\mathrm{CPU, best}} / T_{\mathrm{GPU}}$)", labelpad=2)
    ax_e.set_xticks(sizes)
    ax_e.set_xticklabels([str(s) for s in sizes])
    ax_e.legend(frameon=True, facecolor="white", edgecolor="none", fontsize=5.8, borderpad=0.2, labelspacing=0.2, loc="upper left")
    ax_e.grid(True, which="both", ls="-", alpha=0.2, lw=0.4)
    
    # -------------------------------------------------------------------------
    # PANEL F: Simulation Throughput (N=160)
    # -------------------------------------------------------------------------
    ax_f = fig.add_subplot(gs[1, 2])
    ax_f.set_title(r"$\bf{F}$  Throughput ($N=160$)", fontsize=8.5, loc='left', pad=4)
    
    # Y-axis configurations
    configs = []
    throughputs = []
    bar_colors = []
    hatch_patterns = []
    
    # Put them in order: NEURON (CPU 1, CPU best, GPU) -> Brian2 -> Jaxley
    for fw in ["neuron", "brian2", "jaxley"]:
        s_lbl = FW_SHORT[fw]
        # CPU 1th
        t_exec, _ = get_mean_std(scaling, fw, "cpu_1", 160, "exec_time")
        thru = duration_ms / t_exec if t_exec > 0 else 0
        configs.append(f"{s_lbl}: CPU (1th)")
        throughputs.append(thru)
        bar_colors.append(COLORS[fw])
        hatch_patterns.append("")
        
        # CPU best
        t_exec_best, _ = get_mean_std(scaling, fw, "cpu_best", 160, "exec_time")
        thru_best = duration_ms / t_exec_best if t_exec_best > 0 else 0
        configs.append(f"{s_lbl}: CPU ({best_threads[fw]}th)")
        throughputs.append(thru_best)
        bar_colors.append(COLORS[fw])
        hatch_patterns.append("")
        
        # GPU
        if gpu_enabled:
            t_exec_gpu, _ = get_mean_std(scaling, fw, "gpu", 160, "exec_time")
            thru_gpu = duration_ms / t_exec_gpu if t_exec_gpu > 0 else 0
            configs.append(f"{s_lbl}: GPU")
            throughputs.append(thru_gpu)
            bar_colors.append(COLORS[fw])
            hatch_patterns.append(GPU_HATCH)
            
    y_pos = np.arange(len(configs))
    bars = ax_f.barh(y_pos, throughputs, align='center', color=bar_colors, edgecolor="black", linewidth=0.4, height=0.65)
    
    # Apply hatch to GPU bars
    for bar, hatch in zip(bars, hatch_patterns):
        if hatch:
            bar.set_hatch(hatch)
            bar.set_alpha(0.7)
            
    ax_f.set_yticks(y_pos)
    ax_f.set_yticklabels(configs, fontsize=6)
    ax_f.invert_yaxis()  # top-down order
    ax_f.set_xlabel("Throughput (bio ms / wall s)", labelpad=2)
    ax_f.grid(True, axis="x", ls="-", alpha=0.2, lw=0.4)
    
    # -------------------------------------------------------------------------
    # Align Y-labels & Save
    # -------------------------------------------------------------------------
    fig.align_ylabels([ax_a, ax_d])
    fig.align_ylabels([ax_b, ax_e])
    fig.align_ylabels([ax_c, ax_f])
    fig.align_xlabels([ax_a, ax_b, ax_c])
    fig.align_xlabels([ax_d, ax_e, ax_f])
    
    png_path = os.path.join(args.output_dir, "benchmark_figure.png")
    pdf_path = os.path.join(args.output_dir, "benchmark_figure.pdf")
    
    plt.savefig(png_path, dpi=600, bbox_inches='tight', facecolor='white')
    plt.savefig(pdf_path, bbox_inches='tight')
    plt.close()
    
    print("----------------------------------------------------------------------")
    print(f"Figures generated successfully!")
    print(f"  PNG format (600 DPI): {png_path}")
    print(f"  PDF format:          {pdf_path}")
    print("----------------------------------------------------------------------")

if __name__ == "__main__":
    main()
