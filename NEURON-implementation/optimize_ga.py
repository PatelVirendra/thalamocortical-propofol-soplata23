#!/usr/bin/env python
"""
Genetic Algorithm parameter optimization for the thalamocortical network.
Optimizes 'gAMPA_PY_IN', 'gGABAA_IN_PY', and 'gAMPA_TC_IN' to achieve:
1. EEG C-state characteristics (comparable low-beta/alpha vs slow-wave amplitude during 20-25s).
2. Targeted mean spike rates for PY, IN, TC, RE cells.
"""

import os
import sys
import time
import pickle
import argparse
import subprocess
import shutil
import numpy as np
from scipy.signal import butter, sosfiltfilt
from concurrent.futures import ProcessPoolExecutor

# ============================================================================
# 1. EEG FILTERING (From Analysis Pipeline)
# ============================================================================
def bandpass_filter(data, lowcut, highcut, fs, order=2):
    """Applies a Butterworth bandpass filter (Order 2 as per paper)."""
    nyq = 0.5 * fs
    low = lowcut / nyq
    high = highcut / nyq
    sos = butter(order, [low, high], btype='band', output='sos')
    y = sosfiltfilt(sos, data)
    return y

# ============================================================================
# 2. FITNESS AND LOSS CALCULATION
# ============================================================================
def calculate_loss(data, duration_ms):
    """
    Computes loss based on target spike rates and EEG wave ratios.
    """
    params = data['network_params']
    spikes = data['spikes']
    tVec = np.array(spikes['tVec'])
    idVec = np.array(spikes['idVec'])
    duration_s = duration_ms / 1000.0
    
    Npy = params['Npy']
    Ninh = params['Ninh']
    Ntc = params['Ntc']
    Nre = params['Nre']
    N = Npy + Ninh + Ntc + Nre
    
    # Calculate cell-type spike rates
    py_spikes = np.sum(idVec < Npy)
    in_spikes = np.sum((idVec >= Npy) & (idVec < Npy + Ninh))
    tc_spikes = np.sum((idVec >= Npy + Ninh) & (idVec < Npy + Ninh + Ntc))
    re_spikes = np.sum((idVec >= Npy + Ninh + Ntc) & (idVec < N))
    
    r_py = py_spikes / (Npy * duration_s) if Npy > 0 else 0.0
    r_in = in_spikes / (Ninh * duration_s) if Ninh > 0 else 0.0
    r_tc = tc_spikes / (Ntc * duration_s) if Ntc > 0 else 0.0
    r_re = re_spikes / (Nre * duration_s) if Nre > 0 else 0.0
    
    # Target rates
    t_py = 6.96
    t_in = 13.60
    t_tc = 12.29
    t_re = 43.10
    
    # Spike rate loss (sum of absolute relative errors)
    loss_spikes = (
        abs(r_py - t_py) / t_py +
        abs(r_in - t_in) / t_in +
        abs(r_tc - t_tc) / t_tc +
        abs(r_re - t_re) / t_re
    )
    
    # EEG analysis
    if 'eeg' not in data:
        # If voltages were not recorded for some reason, penalize heavily
        return loss_spikes + 30.0, {
            'r_py': r_py, 'r_in': r_in, 'r_tc': r_tc, 'r_re': r_re,
            'loss_spikes': loss_spikes, 'loss_eeg_C': 10.0, 'loss_eeg_I': 10.0, 'loss_amp': 10.0,
            'rms_slow_C': 0.0, 'rms_fast_C': 0.0, 'ratio_C': 0.0,
            'rms_slow_I': 0.0, 'rms_fast_I': 0.0, 'ratio_I': 0.0
        }
        
    time_vec = np.array(data['eeg']['time'])
    eeg_signal = np.array(data['eeg']['signal'])
    
    # Remove DC offset
    eeg_signal = eeg_signal - np.mean(eeg_signal)
    
    # Calculate sampling frequency
    dt_ms = time_vec[1] - time_vec[0]
    fs = 1000.0 / dt_ms
    
    # Apply bandpass filters
    slow_wave = bandpass_filter(eeg_signal, 0.1, 1.0, fs)
    fast_wave = bandpass_filter(eeg_signal, 8.0, 20.0, fs)  # Alpha/Low Beta
    
    # ----------------------------------------------------
    # C-state evaluation (0 to 10s and 20 to 30s)
    # ----------------------------------------------------
    mask_C = ((time_vec >= 0.0) & (time_vec <= 10000.0)) | ((time_vec >= 20000.0) & (time_vec <= 30000.0))
    
    # Fallback for short simulation durations (e.g. local test mode)
    if duration_ms < 10000.0:
        mask_C = (time_vec >= 0.0) & (time_vec <= duration_ms)
        
    slow_win_C = slow_wave[mask_C]
    fast_win_C = fast_wave[mask_C]
    
    if len(slow_win_C) == 0 or len(fast_win_C) == 0:
        loss_eeg_C = 10.0
        rms_slow_C = 0.0
        rms_fast_C = 0.0
        ratio_C = 0.0
    else:
        # Use RMS (Root Mean Square) amplitude to capture typical energy
        rms_slow_C = np.sqrt(np.mean(slow_win_C**2))
        rms_fast_C = np.sqrt(np.mean(fast_win_C**2))
        
        if rms_slow_C < 1e-9:
            loss_eeg_C = 10.0
            ratio_C = 0.0
        else:
            ratio_C = rms_fast_C / rms_slow_C
            # Target C-state ratio: 1.0 (smooth quadratic loss matching Jaxley)
            loss_eeg_C = (ratio_C - 1.0)**2
            
    # ----------------------------------------------------
    # I-state evaluation (10 to 20s)
    # ----------------------------------------------------
    if duration_ms < 10000.0:
        # Skip I-state check if simulation is too short (e.g., local test mode)
        loss_eeg_I = 0.0
        rms_slow_I = 0.0
        rms_fast_I = 0.0
        ratio_I = 0.0
    else:
        mask_I = (time_vec > 10000.0) & (time_vec <= 20000.0)
        # Fallback if duration is between 10s and 20s
        if duration_ms < 20000.0:
            mask_I = (time_vec > 10000.0) & (time_vec <= duration_ms)
            
        slow_win_I = slow_wave[mask_I]
        fast_win_I = fast_wave[mask_I]
        
        if len(slow_win_I) == 0 or len(fast_win_I) == 0:
            loss_eeg_I = 10.0
            rms_slow_I = 0.0
            rms_fast_I = 0.0
            ratio_I = 0.0
        else:
            rms_slow_I = np.sqrt(np.mean(slow_win_I**2))
            rms_fast_I = np.sqrt(np.mean(fast_win_I**2))
            
            if rms_slow_I < 1e-9:
                loss_eeg_I = 10.0
                ratio_I = 0.0
            else:
                ratio_I = rms_fast_I / rms_slow_I
                # Quadratic penalty for exceeding 0.20 (smooth quadratic loss matching Jaxley)
                loss_eeg_I = max(0.0, ratio_I - 0.20)**2 / (0.20**2)
                
    # ----------------------------------------------------
    # EEG absolute amplitude penalties (Figure 3 reference using RMS)
    # ----------------------------------------------------
    loss_amp = 0.0
    if duration_ms >= 30000.0:
        # I-state Slow Wave RMS amplitude range: [100.0, 400.0] mV
        loss_amp += max(0.0, 100.0 - rms_slow_I)**2 / 10000.0
        loss_amp += max(0.0, rms_slow_I - 400.0)**2 / 160000.0
            
        # I-state Fast Wave RMS amplitude limit: <= 80.0 mV
        loss_amp += max(0.0, rms_fast_I - 80.0)**2 / 6400.0
            
        # C-state Slow Wave RMS amplitude range: [30.0, 200.0] mV
        loss_amp += max(0.0, 30.0 - rms_slow_C)**2 / 900.0
        loss_amp += max(0.0, rms_slow_C - 200.0)**2 / 40000.0
            
        # C-state Fast Wave RMS amplitude range: [30.0, 200.0] mV
        loss_amp += max(0.0, 30.0 - rms_fast_C)**2 / 900.0
        loss_amp += max(0.0, rms_fast_C - 200.0)**2 / 40000.0
            
    # Apply weighted losses
    total_loss = 1.0 * loss_spikes + 3.0 * loss_eeg_C + 2.0 * loss_eeg_I + 2.0 * loss_amp
    
    info = {
        'r_py': r_py, 'r_in': r_in, 'r_tc': r_tc, 'r_re': r_re,
        'loss_spikes': loss_spikes, 
        'loss_eeg_C': loss_eeg_C, 'loss_eeg_I': loss_eeg_I, 'loss_amp': loss_amp,
        'rms_slow_C': rms_slow_C, 'rms_fast_C': rms_fast_C, 'ratio_C': ratio_C,
        'rms_slow_I': rms_slow_I, 'rms_fast_I': rms_fast_I, 'ratio_I': ratio_I
    }
    
    return total_loss, info

# ============================================================================
# 3. SEARCH SPACE CONFIGURATION & INDIVIDUAL EVALUATION (RUN SUBPROCESS)
# ============================================================================
PARAM_NAMES = ['gAMPA_PY_IN', 'gGABAA_IN_PY', 'gAMPA_TC_IN', 'gAMPA_TC_PY', 'gAMPA_PY_PY']
PARAM_BOUNDS = np.array([
    [-5.0, -3.0],  # gAMPA_PY_IN
    [-5.0, -3.0],  # gGABAA_IN_PY
    [-5.0, -3.0],  # gAMPA_TC_IN
    [-6.0, -4.0],  # gAMPA_TC_PY
    [-6.0, -4.0],  # gAMPA_PY_PY
])
NUM_PARAMS = 5

def run_individual(idx, log_params, duration_ms, seed, temp_dir, timeout, mpi_procs=1):
    """
    Runs a single simulation via NEURON subprocess and evaluates fitness.
    """
    params = [10**p for p in log_params]
    gAMPA_PY_IN, gGABAA_IN_PY, gAMPA_TC_IN, gAMPA_TC_PY, gAMPA_PY_PY = params
    
    output_file = os.path.join(temp_dir, f"ind_{idx}_{int(time.time()*1000) % 100000}.pkl")
    
    # Build subprocess command. Use mpiexec only if mpi_procs > 1.
    if mpi_procs > 1:
        cmd = [
            "mpiexec", "--mca", "btl", "self,vader", "-n", str(mpi_procs), "--bind-to", "none",
            "nrniv", "-mpi", "-python", "SoplataNet.py",
            "--record_voltages",
            "--duration", f"{duration_ms:.1f}",
            "--gAMPA_PY_IN", f"{gAMPA_PY_IN:.8e}",
            "--gGABAA_IN_PY", f"{gGABAA_IN_PY:.8e}",
            "--gAMPA_TC_IN", f"{gAMPA_TC_IN:.8e}",
            "--gAMPA_TC_PY", f"{gAMPA_TC_PY:.8e}",
            "--gAMPA_PY_PY", f"{gAMPA_PY_PY:.8e}",
            "--output_file", output_file,
            "--seed", str(seed)
        ]
    else:
        cmd = [
            "nrniv", "-python", "SoplataNet.py",
            "--record_voltages",
            "--duration", f"{duration_ms:.1f}",
            "--gAMPA_PY_IN", f"{gAMPA_PY_IN:.8e}",
            "--gGABAA_IN_PY", f"{gGABAA_IN_PY:.8e}",
            "--gAMPA_TC_IN", f"{gAMPA_TC_IN:.8e}",
            "--gAMPA_TC_PY", f"{gAMPA_TC_PY:.8e}",
            "--gAMPA_PY_PY", f"{gAMPA_PY_PY:.8e}",
            "--output_file", output_file,
            "--seed", str(seed)
        ]
    
    try:
        res = subprocess.run(cmd, stdin=subprocess.DEVNULL, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, timeout=timeout)
        
        if res.returncode != 0:
            print(f"[Error] Ind {idx} process exited with non-zero return code {res.returncode}.")
            
        if not os.path.exists(output_file):
            print(f"[Error] Ind {idx} finished but output file was not found.")
            err_msg = res.stderr.strip().split('\n')[-10:]
            print(f"  Last stderr: {err_msg}")
            return float('inf'), None
            
        with open(output_file, 'rb') as f:
            data = pickle.load(f)
            
        try:
            os.remove(output_file)
        except:
            pass
            
        return calculate_loss(data, duration_ms)
        
    except subprocess.TimeoutExpired:
        print(f"[Timeout] Ind {idx} execution exceeded timeout limit.")
        return float('inf'), None
    except Exception as e:
        print(f"[Error] Ind {idx} exception: {e}")
        return float('inf'), None

# ============================================================================
# 4. BREED NEXT GENERATION
# ============================================================================
def breed_next_generation(population, losses, pop_size, PARAM_BOUNDS):
    new_population = []
    num_params = population.shape[1]
    
    # Elitism
    sorted_indices = np.argsort(losses)
    elite_size = min(2, pop_size)
    for i in range(elite_size):
        new_population.append(population[sorted_indices[i]])
        
    # Breed new generation
    tournament_size = 3
    while len(new_population) < pop_size:
        # Selection
        def select_parent():
            candidates = np.random.choice(range(pop_size), size=tournament_size, replace=False)
            best_candidate = candidates[np.argmin(losses[candidates])]
            return population[best_candidate]
            
        p1 = select_parent()
        p2 = select_parent()
        
        # Crossover: Blend Crossover (BLX-0.1)
        child1 = np.zeros(num_params)
        child2 = np.zeros(num_params)
        
        for j in range(num_params):
            p_min = min(p1[j], p2[j])
            p_max = max(p1[j], p2[j])
            p_range = p_max - p_min if p_max > p_min else 0.1
            
            alpha = 0.1
            low_limit = p_min - alpha * p_range
            high_limit = p_max + alpha * p_range
            
            child1[j] = np.random.uniform(low_limit, high_limit)
            child2[j] = np.random.uniform(low_limit, high_limit)
            
        # Mutation (Gaussian mutation)
        mutation_rate = 0.2
        mutation_scale = 0.15
        
        for child in [child1, child2]:
            if np.random.rand() < mutation_rate:
                for j in range(num_params):
                    if np.random.rand() < 0.5:
                        child[j] += np.random.normal(0, mutation_scale)
                        
            # Clamp child within bounds per parameter
            for j in range(num_params):
                child[j] = np.clip(child[j], PARAM_BOUNDS[j, 0], PARAM_BOUNDS[j, 1])
            
            if len(new_population) < pop_size:
                new_population.append(child)
                
    return np.array(new_population)

def initialize_population(pop_size, PARAM_BOUNDS):
    population = np.zeros((pop_size, NUM_PARAMS))
    try:
        import config
        default_p = config.current_state_params
        default_params = np.array([
            np.log10(default_p['gAMPA_PY_IN']),
            np.log10(default_p['gGABAA_IN_PY']),
            np.log10(default_p['gAMPA_TC_IN']),
            np.log10(default_p['gAMPA_TC_PY']),
            np.log10(default_p['gAMPA_PY_PY']),
        ])
        print(f"Population seeded with default propofol params (log10): {default_params}")
    except Exception as e:
        default_params = np.array([-3.0, -4.0, -4.0, -5.30103, -5.30103])
        print(f"Population seeded with fallback default propofol params (log10): {default_params} (Error: {e})")
        
    population[0] = default_params
    for i in range(1, pop_size):
        for j in range(NUM_PARAMS):
            population[i, j] = np.random.uniform(PARAM_BOUNDS[j, 0], PARAM_BOUNDS[j, 1])
    return population

# ============================================================================
# 5. GENETIC ALGORITHM RUNNER
# ============================================================================
def run_optimization(args):
    temp_dir = "ga_temp"
    os.makedirs(temp_dir, exist_ok=True)
    
    pop_size = args.pop_size
    generations = args.generations
    duration_ms = args.duration
    seed = args.seed
    cores = args.cores
    mpi_procs = args.mpi_procs
    
    print("=" * 80)
    print("GENETIC ALGORITHM OPTIMIZATION STARTING")
    print(f"Population Size: {pop_size}")
    print(f"Generations:     {generations}")
    print(f"Sim Duration:    {duration_ms} ms")
    print(f"Parallel Cores:  {cores} (using {mpi_procs} MPI procs per simulation)")
    print("Bounds (linear):")
    for name, bounds in zip(PARAM_NAMES, PARAM_BOUNDS):
        print(f"  {name}: [{10**bounds[0]:.1e}, {10**bounds[1]:.1e}]")
    print("=" * 80)
    
    # 4. Initialize population
    np.random.seed(seed)
    history = []
    start_gen = 0
    
    history_file = "ga_history.pkl"
    if args.resume:
        if os.path.exists(history_file):
            try:
                with open(history_file, "rb") as f:
                    history = pickle.load(f)
                if len(history) > 0:
                    start_gen = len(history)
                    print(f"Resuming from checkpoint '{history_file}' at Generation {start_gen + 1}")
                    last_pop = history[-1]['population']
                    last_losses = history[-1]['losses']
                    if len(last_pop) != pop_size:
                        print(f"Warning: Population size in checkpoint ({len(last_pop)}) does not match current pop_size ({pop_size}). Initiating new population instead.")
                        population = initialize_population(pop_size, PARAM_BOUNDS)
                        start_gen = 0
                        history = []
                    elif last_pop.shape[1] != NUM_PARAMS:
                        print(f"Warning: Number of parameters in checkpoint ({last_pop.shape[1]}) does not match current {NUM_PARAMS}-parameter search space. Initiating new population instead.")
                        population = initialize_population(pop_size, PARAM_BOUNDS)
                        start_gen = 0
                        history = []
                    else:
                        print("Breeding offspring population from the resumed checkpoint...")
                        population = breed_next_generation(last_pop, last_losses, pop_size, PARAM_BOUNDS)
                else:
                    print("Checkpoint is empty. Initializing new population.")
                    population = initialize_population(pop_size, PARAM_BOUNDS)
            except Exception as e:
                print(f"Error loading checkpoint: {e}. Initializing new population.")
                population = initialize_population(pop_size, PARAM_BOUNDS)
        else:
            print("Checkpoint file not found. Initializing new population.")
            population = initialize_population(pop_size, PARAM_BOUNDS)
    else:
        population = initialize_population(pop_size, PARAM_BOUNDS)
        
    for gen in range(start_gen, generations):
        t_start = time.time()
        print(f"\n--- Generation {gen+1}/{generations} ---")
        
        # Evaluate fitness (loss) in parallel
        max_workers = max(1, cores // mpi_procs)
        with ProcessPoolExecutor(max_workers=max_workers) as executor:
            futures = [
                executor.submit(run_individual, i, population[i], duration_ms, seed, temp_dir, args.timeout, mpi_procs)
                for i in range(pop_size)
            ]
            eval_results = [f.result() for f in futures]
            
        losses = np.array([res[0] for res in eval_results])
        infos = [res[1] for res in eval_results]
        
        # Handle cases where all crashed (infinite loss)
        valid_indices = np.where(losses < float('inf'))[0]
        if len(valid_indices) == 0:
            print("CRITICAL ERROR: Entire population crashed or timed out!")
            sys.exit(1)
            
        # Get best individual
        best_idx = np.argmin(losses)
        best_loss = losses[best_idx]
        best_params = population[best_idx]
        best_info = infos[best_idx]
        
        gen_time = time.time() - t_start
        
        # Print generation summary
        print(f"Generation {gen+1} complete in {gen_time:.1f} sec. Best Loss: {best_loss:.4f}")
        if best_info:
            print(f"  Best params (linear): "
                  f"gAMPA_PY_IN={10**best_params[0]:.3e}, "
                  f"gGABAA_IN_PY={10**best_params[1]:.3e}, "
                  f"gAMPA_TC_IN={10**best_params[2]:.3e}, "
                  f"gAMPA_TC_PY={10**best_params[3]:.3e}, "
                  f"gAMPA_PY_PY={10**best_params[4]:.3e}")
            print(f"  Best spike rates:     "
                  f"PY={best_info['r_py']:.2f} Hz, "
                  f"IN={best_info['r_in']:.2f} Hz, "
                  f"TC={best_info['r_tc']:.2f} Hz, "
                  f"RE={best_info['r_re']:.2f} Hz")
            print(f"  Best EEG (RMS):       "
                  f"C-state (20-25s): ratio={best_info['ratio_C']:.4f} (Slow RMS: {best_info['rms_slow_C']:.2f} mV, Fast RMS: {best_info['rms_fast_C']:.2f} mV) | "
                  f"I-state (5-10s): ratio={best_info['ratio_I']:.4f} (Slow RMS: {best_info['rms_slow_I']:.2f} mV, Fast RMS: {best_info['rms_fast_I']:.2f} mV)")
            print(f"  Loss breakdown:       "
                  f"spikes={best_info['loss_spikes']:.3f}, eeg_C={best_info['loss_eeg_C']:.3f}, eeg_I={best_info['loss_eeg_I']:.3f}, amp={best_info['loss_amp']:.3f}")
        
        # Save history item
        history_item = {
            'generation': gen + 1,
            'population': population.copy(),
            'losses': losses,
            'infos': infos,
            'best_params': best_params,
            'best_loss': best_loss,
            'best_info': best_info
        }
        history.append(history_item)
        
        # Save history checkpoint
        with open("ga_history.pkl", "wb") as f:
            pickle.dump(history, f)
            
        # Check convergence: if loss is extremely low or target is reached
        if best_loss < 0.05:
            print("Convergence criteria met! Terminating optimization early.")
            break
            
        # Breed next generation for the next loop iteration
        population = breed_next_generation(population, losses, pop_size, PARAM_BOUNDS)
        
    # Clean up temp folder
    try:
        shutil.rmtree(temp_dir)
    except:
        pass
        
    print("\n" + "=" * 80)
    print("OPTIMIZATION COMPLETED")
    # Load history file and print final best
    best_overall_item = min(history, key=lambda x: x['best_loss'])
    best_op = best_overall_item['best_params']
    best_oi = best_overall_item['best_info']
    print(f"Best Loss achieved: {best_overall_item['best_loss']:.4f} in Generation {best_overall_item['generation']}")
    print(f"Optimal parameters (linear):")
    print(f"  gAMPA_PY_IN  = {10**best_op[0]:.6e}")
    print(f"  gGABAA_IN_PY = {10**best_op[1]:.6e}")
    print(f"  gAMPA_TC_IN  = {10**best_op[2]:.6e}")
    if len(best_op) == 5:
        print(f"  gAMPA_TC_PY  = {10**best_op[3]:.6e}")
        print(f"  gAMPA_PY_PY  = {10**best_op[4]:.6e}")
    else:
        print(f"  gKLeak       = {10**best_op[3]:.6e}")
    if best_oi:
        print(f"Spike Rates:")
        print(f"  PY: {best_oi['r_py']:.2f} Hz (target: 6.96 Hz)")
        print(f"  IN: {best_oi['r_in']:.2f} Hz (target: 13.60 Hz)")
        print(f"  TC: {best_oi['r_tc']:.2f} Hz (target: 12.29 Hz)")
        print(f"  RE: {best_oi['r_re']:.2f} Hz (target: 43.10 Hz)")
        print(f"EEG RMS Ratios:")
        print(f"  C-state (20-25s) Ratio: {best_oi['ratio_C']:.4f} (target: 0.80 - 1.20)")
        print(f"  I-state (5-10s) Ratio:  {best_oi['ratio_I']:.4f} (target: <= 0.25)")
    print("=" * 80)

# ============================================================================
# MAIN
# ============================================================================
if __name__ == '__main__':
    parser = argparse.ArgumentParser(description="Optimize Thalamocortical parameters with Genetic Algorithm.")
    parser.add_argument('--pop_size', type=int, default=24, help="Size of the population")
    parser.add_argument('--generations', type=int, default=12, help="Number of generations")
    parser.add_argument('--duration', type=float, default=30000.0, help="Simulation duration (ms)")
    parser.add_argument('--seed', type=int, default=64, help="Random seed for replication")
    parser.add_argument('--cores', type=int, default=24, help="Number of parallel subprocess workers")
    parser.add_argument('--mpi_procs', type=int, default=2, help="Number of MPI processes per individual simulation")
    parser.add_argument('--resume', action='store_true', help="Resume optimization from the last checkpoint ga_history.pkl")
    parser.add_argument('--local_test', action='store_true', help="Run quick 2-generation test to check workflow")
    parser.add_argument('--timeout', type=float, default=14400.0, help="Timeout for each simulation in seconds (default: 4 hours)")
    
    args = parser.parse_args()
    
    if args.local_test:
        args.pop_size = 4
        args.generations = 2
        args.duration = 2000.0  # ms
        # Autodetect CPU cores up to 4 for local test to avoid hogging resources
        args.cores = min(4, os.cpu_count() or 1)
        args.mpi_procs = 1
        args.timeout = 600.0  # 10 minutes is sufficient for 2000 ms local test runs
        print(">>> LOCAL TEST MODE SELECTED <<<")
        
    run_optimization(args)
