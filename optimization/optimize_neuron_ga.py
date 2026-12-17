#!/usr/bin/env python
"""
Genetic Algorithm (GA) parameter optimization for NEURON thalamocortical network.
Unified Single Inherent Optimization Pipeline:
- Active trainable parameters: 0..4 (gAMPA_PY_IN, gGABAA_IN_PY, gAMPA_TC_IN, gAMPA_TC_PY, gAMPA_PY_PY).
- Frozen parameters: 5..9 held at published defaults.
- Evaluates unified physiological point rate targets and EEG spectral/dynamic features.
"""

import os
import sys
import time
import math
import pickle
import json
import argparse
import subprocess
import shutil
import numpy as np
from concurrent.futures import ProcessPoolExecutor

# Ensure parent directory and optimization directory are in path
BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OPT_DIR = os.path.dirname(os.path.abspath(__file__))
NEURON_DIR = os.path.join(BASE_DIR, "NEURON-implementation")
sys.path.append(OPT_DIR)
sys.path.append(NEURON_DIR)

from optimization_targets import (
    PARAM_NAMES,
    NUM_PARAMS,
    FREE_PARAMS,
    FROZEN_PARAMS,
    FREE_PARAM_NAMES,
    FROZEN_PARAM_NAMES,
    PARAM_BOUNDS,
    PARAM_DEFAULTS,
    I_WIN_MS,
    C_WIN_MS,
    ORIGINAL_MODEL_REF_RATES,
    OPTIMIZATION_FEATURES,
)
from features_numpy import (
    compute_features_and_loss_numpy,
    format_feature_report_numpy,
)


def update_archive(archive, ind, fitness, max_size=10, min_dist=0.05):
    """Maintains a diverse archive of the top max_size distinct parameter sets."""
    for idx, entry in enumerate(archive):
        archived_ind = entry['params'] if isinstance(entry, dict) else entry[0]
        archived_fit = entry['fitness'] if isinstance(entry, dict) else entry[1]
        if np.linalg.norm(ind[FREE_PARAMS] - np.asarray(archived_ind)[FREE_PARAMS]) < min_dist:
            if float(fitness) < float(archived_fit):
                archive[idx] = {'params': ind.copy(), 'fitness': float(fitness)}
            return archive
    archive.append({'params': ind.copy(), 'fitness': float(fitness)})
    archive.sort(key=lambda x: x['fitness'] if isinstance(x, dict) else x[1])
    return archive[:max_size]


def initialize_population(pop_size, init_mode='perturbed', warm_archive=None, seed=None):
    """
    Initializes a population for optimization:
    - Free parameters (0..4) initialized via 'perturbed' or 'random'.
    - Frozen parameters (5..9) locked to reference defaults.
    """
    if seed is not None:
        np.random.seed(seed)

    ref = PARAM_DEFAULTS.copy()
    pop = np.tile(ref, (pop_size, 1))

    if warm_archive is not None and len(warm_archive) > 0:
        print(f"Initializing population using warm-start archive (pop_size={pop_size}, archive_size={len(warm_archive)})...")
        for i in range(pop_size):
            entry = warm_archive[i % len(warm_archive)]
            if isinstance(entry, dict):
                parent_ind = entry['params']
            elif isinstance(entry, (tuple, list)):
                parent_ind = entry[0]
            else:
                parent_ind = entry
            pop[i, FREE_PARAMS] = parent_ind[FREE_PARAMS]
            if i >= len(warm_archive):
                for p in FREE_PARAMS:
                    span = PARAM_BOUNDS[p, 1] - PARAM_BOUNDS[p, 0]
                    pop[i, p] += np.random.normal(0, 0.05 * span)
                    pop[i, p] = np.clip(pop[i, p], PARAM_BOUNDS[p, 0], PARAM_BOUNDS[p, 1])
    else:
        print(f"Initializing population (init_mode='{init_mode}')...")
        for i in range(pop_size):
            for p in FREE_PARAMS:
                span = PARAM_BOUNDS[p, 1] - PARAM_BOUNDS[p, 0]
                if init_mode == 'random':
                    pop[i, p] = np.random.uniform(PARAM_BOUNDS[p, 0], PARAM_BOUNDS[p, 1])
                else:
                    if i == 0:
                        pop[i, p] = ref[p]
                    else:
                        sigma = 0.15 * span
                        pop[i, p] = np.clip(ref[p] + np.random.normal(0, sigma), PARAM_BOUNDS[p, 0], PARAM_BOUNDS[p, 1])

    for p in FROZEN_PARAMS:
        pop[:, p] = ref[p]

    return pop


def breed_next_generation(population, fitnesses, pop_size, incumbent_ind, stagnant_counter=0):
    """
    Parameter-Aware GA Breeding Operator:
    - Tier 1: Elite preservation (top 15%, min 2: incumbent + generation best).
    - Tier 2: Fine Basin Polish (20% of slots) with small Gaussian mutations around top elites.
    - Tier 3: Global Joint Search with Tournament selection, BLX crossover, and stagnation boosts.
    - Frozen parameters (5..9) strictly locked to defaults.
    """
    new_pop = np.zeros_like(population)
    sorted_idx = np.argsort(fitnesses)
    elite_count = max(2, int(0.15 * pop_size))

    # 1. Elite preservation
    new_pop[0] = incumbent_ind.copy() if incumbent_ind is not None else population[sorted_idx[0]].copy()
    for i in range(1, elite_count):
        new_pop[i] = population[sorted_idx[i - 1]].copy()

    is_mild_stagnant = (4 <= stagnant_counter < 8)
    is_severe_stagnant = (stagnant_counter >= 8)

    if is_severe_stagnant:
        print(f">>> Severe Stagnation (stag={stagnant_counter})! Applying 2.0x mutation boost and re-randomizing bottom 15% slots. <<<")
    elif is_mild_stagnant:
        print(f">>> Mild Stagnation (stag={stagnant_counter})! Applying 1.5x mutation boost to Tier 3. <<<")

    # 2. Tier 2: Fine Basin Polish (next ~20% slots)
    polish_count = max(1, int(0.20 * pop_size))
    polish_end = min(pop_size, elite_count + polish_count)
    p_mut_polish = 0.60

    for i in range(elite_count, polish_end):
        base_parent = new_pop[i % elite_count].copy()
        child = base_parent.copy()
        for p in FREE_PARAMS:
            if np.random.rand() < p_mut_polish:
                span = PARAM_BOUNDS[p, 1] - PARAM_BOUNDS[p, 0]
                sigma_p = 0.03 * span
                child[p] = np.clip(base_parent[p] + np.random.normal(0, sigma_p), PARAM_BOUNDS[p, 0], PARAM_BOUNDS[p, 1])

        for p in FROZEN_PARAMS:
            child[p] = PARAM_DEFAULTS[p]
        new_pop[i] = child

    # 3. Tier 3: Global Exploration & Joint BLX Crossover (remaining slots)
    n_free = len(FREE_PARAMS)
    blx_alpha = 0.30
    gamma_low, gamma_high = -blx_alpha, 1.0 + blx_alpha
    p_mut = 0.50

    for i in range(polish_end, pop_size):
        if is_severe_stagnant and i >= int(0.85 * pop_size):
            child = PARAM_DEFAULTS.copy()
            for p in FREE_PARAMS:
                child[p] = np.random.uniform(PARAM_BOUNDS[p, 0], PARAM_BOUNDS[p, 1])
            for p in FROZEN_PARAMS:
                child[p] = PARAM_DEFAULTS[p]
            new_pop[i] = child
            continue

        t1_idx = np.random.choice(pop_size, size=3, replace=False)
        p1_idx = t1_idx[np.argmin(fitnesses[t1_idx])]

        t2_idx = np.random.choice(pop_size, size=3, replace=False)
        p2_idx = t2_idx[np.argmin(fitnesses[t2_idx])]

        parent1 = population[p1_idx]
        parent2 = population[p2_idx]

        child = parent1.copy()
        for p in FREE_PARAMS:
            if np.random.rand() < 0.80:
                gamma = np.random.uniform(gamma_low, gamma_high)
                c_val = gamma * parent1[p] + (1.0 - gamma) * parent2[p]
            else:
                c_val = parent1[p] if np.random.rand() < 0.5 else parent2[p]

            span = PARAM_BOUNDS[p, 1] - PARAM_BOUNDS[p, 0]
            if is_severe_stagnant:
                mut_sigma = 0.24
            elif is_mild_stagnant:
                mut_sigma = 0.18
            else:
                mut_sigma = 0.12

            if np.random.rand() < p_mut:
                c_val += np.random.normal(0, mut_sigma * span)
            child[p] = np.clip(c_val, PARAM_BOUNDS[p, 0], PARAM_BOUNDS[p, 1])

        for p in FROZEN_PARAMS:
            child[p] = PARAM_DEFAULTS[p]

        new_pop[i] = child

    return new_pop


def run_neuron_individual(idx, log_params, duration_ms, seed, temp_dir, timeout, mpi_procs=1, coreneuron=False):
    """
    Subprocess worker evaluating one candidate individual in NEURON.
    """
    params_linear = 10.0 ** log_params
    output_file = os.path.join(temp_dir, f"ind_{idx}_{int(time.time()*1000) % 100000}.pkl")
    soplata_script = os.path.join(NEURON_DIR, "SoplataNet.py")

    param_args = []
    for p_idx in FREE_PARAMS:
        name = PARAM_NAMES[p_idx]
        val = params_linear[p_idx]
        param_args.extend([f"--{name}", f"{val:.8e}"])

    base_cmd = [
        "--record_voltages",
        "--duration", f"{duration_ms:.1f}",
        "--output_file", output_file,
        "--seed", str(seed)
    ]
    if coreneuron:
        base_cmd.append("--coreneuron")

    full_cmd = base_cmd + param_args

    if mpi_procs > 1:
        cmd = [
            "mpiexec", "--mca", "btl", "self,vader", "-n", str(mpi_procs), "--bind-to", "none",
            sys.executable, soplata_script
        ] + full_cmd
    else:
        cmd = [sys.executable, soplata_script] + full_cmd

    try:
        res = subprocess.run(
            cmd, cwd=NEURON_DIR, stdin=subprocess.DEVNULL,
            stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, timeout=timeout
        )

        if not os.path.exists(output_file):
            print(f"[Worker Error] Ind {idx} failed to generate output file.")
            err_msg = res.stderr.strip().split('\n')[-6:]
            print("  Stderr tail:\n" + "\n".join(err_msg))
            return idx, None

        with open(output_file, 'rb') as f:
            data = pickle.load(f)

        try:
            os.remove(output_file)
        except OSError:
            pass

        return idx, data

    except subprocess.TimeoutExpired:
        print(f"[Worker Timeout] Ind {idx} timed out after {timeout} seconds.")
        return idx, None
    except Exception as e:
        print(f"[Worker Exception] Ind {idx} error: {e}")
        return idx, None


def run_optimization(args):
    """
    Main NEURON GA optimization routine.
    """
    max_gens = args.generations
    pop_size = args.pop_size
    elite_size = max(2, int(0.15 * pop_size))
    duration_ms = args.duration if not args.small else 2000.0
    init_mode = args.init_mode

    total_cores = getattr(args, 'cores', None) or os.cpu_count() or 4
    mpi_procs = getattr(args, 'mpi_procs', 1)
    workers = getattr(args, 'workers', None)
    if workers is None:
        workers = max(1, total_cores // mpi_procs)

    out_dir = args.output if args.output else OPT_DIR
    os.makedirs(out_dir, exist_ok=True)

    history_file = os.path.join(out_dir, "history_neuron.pkl")
    archive_path = os.path.join(out_dir, "archive_neuron.pkl")
    best_json_path = os.path.join(out_dir, "best_neuron.json")
    detailed_report_path = os.path.join(out_dir, "detailed_report_neuron.txt")
    csv_log_path = os.path.join(out_dir, "ga_log_neuron.csv")

    print("=" * 80)
    print("NEURON GA OPTIMIZATION — UNIFIED INHERENT PIPELINE")
    print(f"Generations:               {max_gens}")
    print(f"Population Size:           {pop_size}")
    print(f"Elite Count / Fraction:    {elite_size} / {pop_size} ({elite_size/pop_size*100:.1f}%)")
    print(f"Simulation Duration:       {duration_ms/1000:.1f} s")
    print(f"CoreNEURON Enabled:        {getattr(args, 'coreneuron', False)}")
    print(f"Parallel Workers:          {workers} (MPI ranks/sim: {mpi_procs}, Total core budget: {total_cores})")
    print(f"Init Mode:                 {init_mode}")
    print(f"Active Parameters (Free):  {FREE_PARAM_NAMES}")
    print(f"Frozen Parameters:         {FROZEN_PARAM_NAMES}")
    print("=" * 80)

    start_gen = 0
    history = []
    archive = []
    stagnant_counter = 0
    best_fitness_history = []
    incumbent_fit = float('inf')
    incumbent_ind = None
    incumbent_info = None
    population = None
    warm_start_archive = None

    resume_target = None
    if getattr(args, 'resume', False) and os.path.exists(history_file):
        resume_target = history_file
    elif args.resume_from and os.path.exists(args.resume_from):
        resume_target = args.resume_from

    ref = PARAM_DEFAULTS.copy()

    if resume_target:
        try:
            with open(resume_target, 'rb') as f:
                loaded_obj = pickle.load(f)
            if isinstance(loaded_obj, list) and len(loaded_obj) > 0 and isinstance(loaded_obj[-1], dict) and 'population' in loaded_obj[-1]:
                history = loaded_obj
                last_item = history[-1]
                pop_key = 'next_population' if 'next_population' in last_item else 'population'
                population = np.array(last_item[pop_key], dtype=np.float64)
                if population.shape[0] != pop_size:
                    print(f"Notice: Auto-restoring population size ({population.shape[0]}) from checkpoint.")
                    pop_size = population.shape[0]
                    elite_size = max(2, int(0.15 * pop_size))
                start_gen = last_item['generation']
                raw_archive = last_item.get('archive', archive)
                archive = [
                    {'params': np.array(e['params'], dtype=np.float64), 'fitness': float(e['fitness'])}
                    if isinstance(e, dict) else {'params': np.array(e[0], dtype=np.float64), 'fitness': float(e[1])}
                    for e in raw_archive
                ]
                incumbent_fit = last_item.get('incumbent_fit', last_item.get('best_fitness', float('inf')))
                if 'incumbent_ind' in last_item:
                    incumbent_ind = np.array(last_item['incumbent_ind'], dtype=np.float64)
                else:
                    incumbent_ind = population[0].copy()
                if 'incumbent_info' in last_item:
                    incumbent_info = last_item['incumbent_info']
                if 'stagnant_counter' in last_item:
                    stagnant_counter = int(last_item['stagnant_counter'])
                else:
                    current_best = incumbent_fit
                    stagnant_counter = 0
                    for item in reversed(history[:-1]):
                        if abs(item.get('best_fitness', item.get('incumbent_fit', float('inf'))) - current_best) < 1e-4:
                            stagnant_counter += 1
                        else:
                            break

                best_fitness_history = [float(item.get('gen_best_fitness', item.get('best_fitness', float('inf')))) for item in history]
                print(f"\n[Resumed] Loaded checkpoint from {resume_target}: Generation {start_gen}/{max_gens}, Incumbent Fitness: {incumbent_fit:.6f}, Stagnation Counter: {stagnant_counter}")
            elif isinstance(loaded_obj, list) and len(loaded_obj) > 0 and (
                (isinstance(loaded_obj[0], dict) and 'params' in loaded_obj[0]) or isinstance(loaded_obj[0], (tuple, list))
            ):
                warm_start_archive = loaded_obj
                print(f"\n[Warm-Start] Loaded archive from {resume_target} with {len(warm_start_archive)} candidates.")
        except Exception as e:
            print(f"[Warning] Failed to load checkpoint {resume_target}: {e}. Initializing fresh population.")
            population = None

    if population is None:
        population = initialize_population(
            pop_size, init_mode=init_mode,
            warm_archive=warm_start_archive, seed=args.seed
        )
        incumbent_ind = population[0].copy()

    if start_gen >= max_gens:
        print(f"\n[Notice] Already completed all {start_gen}/{max_gens} generations in {history_file}.")
        return

    if start_gen == 0:
        with open(csv_log_path, "w") as f_log:
            f_log.write("generation,best_fitness,mean_fitness,incumbent_fitness,max_v,stagnant_flag,seconds\n")

    temp_dir = os.path.join(out_dir, f"tmp_neuron_{int(time.time())}")
    os.makedirs(temp_dir, exist_ok=True)

    adv_reason = "Reached maximum generations"
    status_str = "MAX_GENS"
    gens_run_count = 0

    print("\n--- OPTIMIZATION LOOP STARTING ---")
    try:
        for gen in range(start_gen + 1, max_gens + 1):
            t_gen_start = time.time()
            gens_run_count += 1

            losses = np.zeros(pop_size, dtype=np.float64)
            info_list = [None] * pop_size

            gen_seed = args.seed

            with ProcessPoolExecutor(max_workers=workers) as executor:
                futures = [
                    executor.submit(
                        run_neuron_individual,
                        i, population[i], duration_ms, gen_seed,
                        temp_dir, args.timeout, mpi_procs, getattr(args, 'coreneuron', False)
                    )
                    for i in range(pop_size)
                ]
                for fut in futures:
                    idx, data = fut.result()
                    if data is None:
                        losses[idx] = 999.0
                        info_list[idx] = {'total_loss': 999.0, 'max_v': 10.0, 'fitness': 999.0}
                        continue

                    spikes = data.get('spikes', {})
                    eeg = data.get('eeg', None)
                    Npy = data.get('network_params', {}).get('Npy', 100)
                    Ninh = data.get('network_params', {}).get('Ninh', 20)
                    Ntc = data.get('network_params', {}).get('Ntc', 20)
                    Nre = data.get('network_params', {}).get('Nre', 20)

                    loss_val, info_dict = compute_features_and_loss_numpy(
                        spikes, eeg, Npy, Ninh, Ntc, Nre, duration_ms, params_log10=population[idx]
                    )

                    losses[idx] = float(loss_val)
                    info_list[idx] = info_dict

            fit_tot = losses.copy()

            best_gen_idx = int(np.argmin(fit_tot))
            best_gen_fit = fit_tot[best_gen_idx]
            best_gen_ind = population[best_gen_idx].copy()
            best_info = info_list[best_gen_idx]

            improved = False
            if gen == start_gen + 1 and incumbent_fit == float('inf'):
                incumbent_ind = best_gen_ind.copy()
                incumbent_fit = best_gen_fit
                incumbent_info = best_info.copy()
                stagnant_counter = 0
                improved = True
            elif best_gen_fit < incumbent_fit - 1e-4:
                incumbent_ind = best_gen_ind.copy()
                incumbent_fit = best_gen_fit
                incumbent_info = best_info.copy()
                stagnant_counter = 0
                improved = True
            else:
                stagnant_counter += 1

            # Update archive
            top_idx = np.argsort(fit_tot)[:10]
            for k in top_idx:
                archive = update_archive(archive, population[k], fit_tot[k])

            gen_sec = time.time() - t_gen_start

            if stagnant_counter >= 8:
                mode_str = f"SEVERE-STAGNATION (stag={stagnant_counter})"
            elif stagnant_counter >= 4:
                mode_str = f"MILD-STAGNATION (stag={stagnant_counter})"
            else:
                mode_str = "BLX-Scaled"

            impr_str = "[NEW BEST!]" if improved else "[INCUMBENT PRESERVED]"
            target_loss = args.loss_threshold
            status_metric = f"Target (L<={target_loss:.2f}): {'MET' if incumbent_fit <= target_loss else 'IN PROGRESS'}"

            print(f"Gen {gen:2d}/{max_gens} [{gen_sec:4.1f}s] Incumbent: {incumbent_fit:7.4f} {impr_str} | Gen Best: {best_gen_fit:7.4f} | max_v: {best_info['max_v']:.3f} | {status_metric} | Mode: {mode_str}")

            report_ind = incumbent_ind if improved else best_gen_ind
            report_info = incumbent_info if improved else best_info
            gen_report_str, _, _ = format_feature_report_numpy(report_info, params_log10=report_ind)
            print(gen_report_str)

            with open(csv_log_path, "a") as f_log:
                f_log.write(f"{gen},{best_gen_fit:.6f},{fit_tot.mean():.6f},{incumbent_fit:.6f},{best_info['max_v']:.4f},{stagnant_counter},{gen_sec:.2f}\n")

            best_fitness_history.append(best_gen_fit)

            early_stop = False
            if incumbent_fit <= args.loss_threshold:
                adv_desc = f"loss <= {args.loss_threshold:.2f}"
                print(f"\n  => TARGET LOSS ACHIEVED via {adv_desc}.")
                adv_reason = adv_desc
                status_str = "TARGET_MET"
                early_stop = True

            if not early_stop:
                advanced_b = False
                if len(best_fitness_history) >= 25:
                    rel_impr = (best_fitness_history[-25] - best_fitness_history[-1]) / max(abs(best_fitness_history[-25]), 1e-6)
                    if rel_impr < 0.01:
                        advanced_b = True

                if advanced_b and gen >= 40:
                    print(f"\n  [Warning] Stopped via stagnation check (<1% improvement over 25 gens).")
                    adv_reason = "stagnation <1% over 25 gens"
                    status_str = "STAGNATION_HALT"
                    early_stop = True

            next_population = breed_next_generation(
                population, fit_tot, pop_size,
                incumbent_ind, stagnant_counter=stagnant_counter
            )

            step_data = {
                'generation': gen,
                'best_fitness': float(incumbent_fit),
                'gen_best_fitness': float(best_gen_fit),
                'incumbent_fit': float(incumbent_fit),
                'incumbent_ind': incumbent_ind.tolist(),
                'incumbent_info': incumbent_info,
                'init_mode': init_mode,
                'population': population.tolist(),
                'next_population': next_population.tolist(),
                'best_params': best_gen_ind.tolist(),
                'archive': archive,
                'stagnant_counter': int(stagnant_counter),
                'time': gen_sec,
            }
            history.append(step_data)

            ckpt_interval = max(1, int(getattr(args, 'checkpoint_interval', 1)))
            if early_stop or (gen % ckpt_interval == 0) or (gen == max_gens):
                with open(history_file, "wb") as f_hist:
                    pickle.dump(history, f_hist)
                with open(archive_path, "wb") as f_arch:
                    pickle.dump(archive, f_arch)

            if early_stop:
                break

            population = next_population

    finally:
        shutil.rmtree(temp_dir, ignore_errors=True)

    with open(archive_path, "wb") as f_arch:
        pickle.dump(archive, f_arch)

    final_info = incumbent_info if incumbent_info is not None else best_info
    report_str, param_list, feature_records = format_feature_report_numpy(final_info, params_log10=incumbent_ind)
    print("\n" + report_str)

    with open(detailed_report_path, "w") as f_rep:
        f_rep.write(report_str)

    best_data = {
        'status': status_str,
        'best_fitness': float(incumbent_fit),
        'max_v': float(final_info['max_v']),
        'best_params_log10': incumbent_ind.tolist(),
        'best_params_linear': (10.0**incumbent_ind).tolist(),
        'param_names': PARAM_NAMES,
        'parameters': param_list,
        'features_breakdown': feature_records,
    }
    def default_json_serializer(obj):
        if isinstance(obj, (np.floating, np.float32, np.float64)):
            return float(obj)
        if isinstance(obj, (np.integer, np.int32, np.int64)):
            return int(obj)
        if isinstance(obj, np.ndarray):
            return obj.tolist()
        raise TypeError(f"Object of type {type(obj)} is not JSON serializable")

    with open(best_json_path, "w") as f_json:
        json.dump(best_data, f_json, indent=2, default=default_json_serializer)

    print("\n" + "=" * 80)
    print("NEURON GA OPTIMIZATION COMPLETED")
    print(f"Archive saved to {archive_path} ({len(archive)} candidates)")
    print(f"Detailed feature report saved to {detailed_report_path}")
    print(f"Best parameters and feature breakdown saved to {best_json_path}")
    print("=" * 80)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description="Optimize Thalamocortical parameters with NEURON GA.")
    parser.add_argument('--generations', '-g', type=int, default=30, help="Number of GA generations (default: 30)")
    parser.add_argument('--pop-size', type=int, default=64, help="Population size (default: 64)")
    parser.add_argument('--duration', type=float, default=30000.0, help="Simulation duration in ms (default: 30000.0)")
    parser.add_argument('--init-mode', type=str, default='perturbed', choices=['perturbed', 'random'], help="Parameter initialization mode: 'perturbed' or 'random'")
    parser.add_argument('--loss-threshold', type=float, default=1.0, help="Loss threshold for early completion (default: 1.0)")
    parser.add_argument('--checkpoint-interval', type=int, default=1, help="Save history/archive checkpoint every N generations (default: 1)")
    parser.add_argument('--resume', action='store_true', help="Resume optimization from the last history checkpoint")
    parser.add_argument('--resume-from', type=str, default=None, help="Path to archive.pkl or history.pkl to resume from")
    parser.add_argument('--output', type=str, default=None, help="Output directory for results and logs")
    parser.add_argument('--small', action='store_true', help="Small network mode for fast local testing")
    parser.add_argument('--seed', type=int, default=64, help="Random seed (default: 64)")
    parser.add_argument('--workers', type=int, default=None, help="Number of parallel worker processes")
    parser.add_argument('--cores', '--total-cores', type=int, default=None, dest='cores', help="Total CPU core budget across workers")
    parser.add_argument('--mpi-procs', type=int, default=1, help="Number of MPI processes per individual NEURON simulation (default: 1)")
    parser.add_argument('--coreneuron', action='store_true', help="Enable CoreNEURON for faster simulation execution")
    parser.add_argument('--timeout', type=int, default=1800, help="Timeout in seconds per simulation (default: 1800)")

    args, unknown = parser.parse_known_args()
    run_optimization(args)
