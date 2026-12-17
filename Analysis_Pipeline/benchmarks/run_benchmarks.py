#!/usr/bin/env python
"""
run_benchmarks.py
Orchestrates CPU/GPU benchmarking sweeps for NEURON, Brian2, and Jaxley.
Generates a JSON output file containing execution times and memory footprints.
"""

import os
import sys
import time
import json
import argparse
import subprocess
import shutil
import resource
import threading
import psutil

# GPU VRAM tracking globals
vram_logging = False
peak_vram_value = 0.0

def get_current_vram():
    """Queries nvidia-smi for current VRAM usage (in MB)."""
    try:
        out = subprocess.check_output(
            ["nvidia-smi", "--query-gpu=memory.used", "--format=csv,noheader,nounits"],
            text=True
        )
        return float(out.strip().split()[0])
    except Exception:
        return 0.0

def monitor_vram_thread():
    """Background thread function to query VRAM usage at high frequency."""
    global vram_logging, peak_vram_value
    while vram_logging:
        try:
            val = get_current_vram()
            peak_vram_value = max(peak_vram_value, val)
        except Exception:
            pass
        time.sleep(0.1)

def compile_neuron_mods():
    """Cleans old compilation and runs nrnivmodl with CoreNEURON flag."""
    print("----------------------------------------------------------------------")
    print("Compiling NEURON mod files with CoreNEURON support...")
    x86_path = os.path.abspath("NEURON-implementation/x86_64")
    if os.path.exists(x86_path):
        print(f"Removing old compilation directory: {x86_path}")
        shutil.rmtree(x86_path)
    
    cmd = ["nrnivmodl", "-coreneuron", "mod-files"]
    res = subprocess.run(cmd, cwd="NEURON-implementation", stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    if res.returncode != 0:
        print("NEURON compilation FAILED!")
        print("stdout:", res.stdout)
        print("stderr:", res.stderr)
        raise RuntimeError("NEURON mod compilation failed")
    print("NEURON compilation successful.")
    print("----------------------------------------------------------------------")

def run_and_monitor(cmd, cwd, env=None, track_gpu=False, timeout=5400):
    """
    Spawns child subprocess, monitors memory (peak RSS and peak VRAM),
    and parses custom timing markers from stdout.
    Supports a timeout (in seconds) to kill hung processes.
    """
    global vram_logging, peak_vram_value
    
    # Setup VRAM monitoring
    peak_vram_value = 0.0
    baseline_vram = 0.0
    vram_thread = None
    if track_gpu:
        baseline_vram = get_current_vram()
        vram_logging = True
        vram_thread = threading.Thread(target=monitor_vram_thread, daemon=True)
        vram_thread.start()
        
    t_start = time.time()
    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, cwd=cwd, env=env)
    
    # Set stdout/stderr to non-blocking to prevent deadlock on large output buffers (64KB pipe limit)
    import os
    try:
        os.set_blocking(proc.stdout.fileno(), False)
        os.set_blocking(proc.stderr.fileno(), False)
    except Exception:
        pass
        
    stdout_chunks = []
    stderr_chunks = []
    
    peak_rss = 0.0
    try:
        ps_proc = psutil.Process(proc.pid)
    except psutil.NoSuchProcess:
        ps_proc = None
        
    # Poll process and its children for memory usage and output
    timed_out = False
    while proc.poll() is None:
        # Read available stdout without blocking
        try:
            chunk = proc.stdout.read()
            if chunk:
                stdout_chunks.append(chunk.decode('utf-8', errors='ignore'))
        except (IOError, ValueError):
            pass
            
        # Read available stderr without blocking
        try:
            chunk = proc.stderr.read()
            if chunk:
                stderr_chunks.append(chunk.decode('utf-8', errors='ignore'))
        except (IOError, ValueError):
            pass

        if time.time() - t_start > timeout:
            print(f" TIMEOUT (exceeded {timeout}s). Terminating process...")
            # Terminate descendants recursively
            if ps_proc is not None:
                try:
                    for child in ps_proc.children(recursive=True):
                        try:
                            child.terminate()
                        except Exception:
                            pass
                except Exception:
                    pass
            proc.terminate()
            try:
                proc.wait(timeout=5)
            except subprocess.TimeoutExpired:
                # Force kill if termination failed
                if ps_proc is not None:
                    try:
                        for child in ps_proc.children(recursive=True):
                            try:
                                child.kill()
                            except Exception:
                                pass
                    except Exception:
                        pass
                proc.kill()
            timed_out = True
            break
            
        if ps_proc is not None:
            try:
                # Sum memory of process + descendants
                total_rss = ps_proc.memory_info().rss
                for child in ps_proc.children(recursive=True):
                    try:
                        total_rss += child.memory_info().rss
                    except (psutil.NoSuchProcess, psutil.AccessDenied):
                        pass
                peak_rss = max(peak_rss, total_rss / (1024 * 1024))  # Convert to MB
            except (psutil.NoSuchProcess, psutil.AccessDenied):
                pass
        time.sleep(0.05)
        
    # Drain any remaining output from the pipes after the process exits or times out
    try:
        chunk = proc.stdout.read()
        if chunk:
            stdout_chunks.append(chunk.decode('utf-8', errors='ignore'))
    except (IOError, ValueError):
        pass
    try:
        chunk = proc.stderr.read()
        if chunk:
            stderr_chunks.append(chunk.decode('utf-8', errors='ignore'))
    except (IOError, ValueError):
        pass
        
    stdout = "".join(stdout_chunks)
    stderr = "".join(stderr_chunks)

    if timed_out:
        t_end = time.time()
        ret_code = -15  # SIGTERM
        if not stderr:
            stderr = f"Process timed out after exceeding limit of {timeout} seconds."
    else:
        try:
            proc.stdout.close()
            proc.stderr.close()
        except Exception:
            pass
        t_end = time.time()
        ret_code = proc.returncode
    
    if track_gpu:
        vram_logging = False
        if vram_thread is not None:
            vram_thread.join()
            
    # Calculate net peak VRAM usage
    net_peak_vram = max(0.0, peak_vram_value - baseline_vram)
    
    # Parse custom timing markers from stdout
    init_time = None
    exec_time = None
    for line in stdout.splitlines():
        if "BENCHMARK_INIT_TIME:" in line:
            try:
                init_time = float(line.split("BENCHMARK_INIT_TIME:")[-1].strip())
            except ValueError:
                pass
        elif "BENCHMARK_EXEC_TIME:" in line:
            try:
                exec_time = float(line.split("BENCHMARK_EXEC_TIME:")[-1].strip())
            except ValueError:
                pass
                
    # Fallback to total elapsed time if parsing failed
    total_wall = t_end - t_start
    if init_time is None:
        init_time = 0.0
    if exec_time is None:
        exec_time = total_wall - init_time
        
    return {
        "init_time": init_time,
        "exec_time": exec_time,
        "wall_time": total_wall,
        "peak_rss": peak_rss,
        "peak_vram": net_peak_vram,
        "exit_code": ret_code,
        "stdout": stdout,
        "stderr": stderr
    }

def save_results(path, data):
    """Safely writes results to a JSON file."""
    temp_path = path + ".tmp"
    try:
        with open(temp_path, "w") as f:
            json.dump(data, f, indent=2)
        os.replace(temp_path, path)
    except Exception as e:
        print(f"Warning: Failed to save results to {path} ({e})")

def get_cell_counts(size):
    """Proportions: 62.5% PY, 12.5% each for IN, TC, RE."""
    Npy = int(size * 0.625)
    Ninh = int(size * 0.125)
    Ntc = int(size * 0.125)
    Nre = int(size * 0.125)
    return Npy, Ninh, Ntc, Nre

def main():
    parser = argparse.ArgumentParser(description="Run full computational benchmarks.")
    parser.add_argument("--test", action="store_true", help="Run local short test suite (CPU only).")
    parser.add_argument("--test-gpu", action="store_true", help="Run local short GPU test suite.")
    parser.add_argument("--duration", type=float, default=5000.0, help="Simulation duration (ms).")
    parser.add_argument("--repeats", type=int, default=3, help="Number of repeats per condition.")
    parser.add_argument("--gpu", action="store_true", default=None, help="Explicitly enable/disable GPU runs.")
    parser.add_argument("--output", type=str, default=None, help="JSON output file name.")
    args = parser.parse_args()
    
    # Auto-detect GPU presence if not specified
    if args.gpu is None:
        args.gpu = shutil.which("nvidia-smi") is not None
        
    if args.test:
        print("Running in TEST mode (CPU only)...")
        duration = 1000.0
        repeats = 1
        cpu_sweep_sizes = [80]
        cpu_sweep_threads = [1, 2]
        scaling_sizes = [80]
        run_gpu = False
        output_file = args.output or "Analysis_Pipeline/benchmarks/test_benchmarks.json"
    elif args.test_gpu:
        print("Running in TEST-GPU mode...")
        duration = 1000.0
        repeats = 1
        cpu_sweep_sizes = [] # skip CPU sweeps
        cpu_sweep_threads = []
        scaling_sizes = [80]
        run_gpu = True
        output_file = args.output or "Analysis_Pipeline/benchmarks/test_gpu_benchmarks.json"
    else:
        print("Running in FULL BENCHMARK mode...")
        duration = args.duration
        repeats = args.repeats
        cpu_sweep_sizes = [160, 1280]
        cpu_sweep_threads = [1, 2, 4, 8, 12]
        scaling_sizes = [80, 160, 320, 640, 1280]
        run_gpu = args.gpu
        output_file = args.output or "Analysis_Pipeline/benchmarks/full_benchmarks.json"
        
    os.makedirs(os.path.dirname(output_file), exist_ok=True)
    
    # Compile NEURON mods
    compile_neuron_mods()
    
    # Load existing results for resuming if the file exists
    existing_results = None
    if os.path.exists(output_file):
        try:
            with open(output_file, "r") as f:
                existing_results = json.load(f)
            print(f"Found existing results file: {output_file}. Resuming from previous run...")
        except Exception as e:
            print(f"Warning: Could not parse existing results file ({e}). Starting fresh.")

    if existing_results is not None:
        results = existing_results
        # Ensure all keys exist
        for key in ["cpu_sweeps", "scaling_runs", "memory_runs"]:
            if key not in results:
                results[key] = []
        if "best_thread_counts" not in results:
            results["best_thread_counts"] = {}
        # Update metadata timestamp
        if "metadata" not in results:
            results["metadata"] = {}
        results["metadata"].update({
            "duration_ms": duration,
            "repeats": repeats,
            "gpu_enabled": run_gpu,
            "resume_timestamp": time.strftime("%Y-%m-%d %H:%M:%S")
        })
    else:
        results = {
            "metadata": {
                "duration_ms": duration,
                "repeats": repeats,
                "gpu_enabled": run_gpu,
                "timestamp": time.strftime("%Y-%m-%d %H:%M:%S")
            },
            "cpu_sweeps": [],
            "scaling_runs": [],
            "memory_runs": [],
            "best_thread_counts": {}
        }
    
    # -------------------------------------------------------------------------
    # 1. RUN CPU THREAD SWEEPS (N=160 and N=1280)
    # -------------------------------------------------------------------------
    print("\n======================================================================")
    print("STEP 1: Running CPU Thread Sweeps to identify best thread counts...")
    print("======================================================================")
    
    # Frameworks to benchmark
    frameworks = ["neuron", "brian2", "jaxley"]
    
    for fw in frameworks:
        # Determine CPU sweep sizes for this framework
        if args.test:
            fw_sizes = [80]
        elif args.test_gpu:
            fw_sizes = []
        else:
            fw_sizes = [160, 1280]
                
        for size in fw_sizes:
            Npy, Ninh, Ntc, Nre = get_cell_counts(size)
            for th in cpu_sweep_threads:
                for rep in range(repeats):
                    # Check if this run was already executed and succeeded
                    existing = [
                        r for r in results["cpu_sweeps"]
                        if r["framework"] == fw and r["size"] == size and r["threads"] == th and r["repeat"] == rep and r["exit_code"] == 0
                    ]
                    if existing:
                        print(f"[Sweep] Fw: {fw}, N: {size}, Threads/Ranks: {th}, Rep: {rep+1}/{repeats}... Done (Resumed)")
                        continue
                        
                    print(f"[Sweep] Fw: {fw}, N: {size}, Threads/Ranks: {th}, Rep: {rep+1}/{repeats}...", end="", flush=True)
                    
                    # Prepare command
                    cmd = []
                    cwd = ""
                    env = os.environ.copy()
                    
                    if fw == "neuron":
                        cwd = "NEURON-implementation"
                        cmd = [
                            "mpiexec", "--oversubscribe", "-n", str(th),
                            "nrniv", "-mpi", "-python", "SoplataNet.py",
                            "--condition", "propofol",
                            "--duration", str(duration),
                            "--coreneuron",
                            "--Npy", str(Npy),
                            "--Ninh", str(Ninh),
                            "--Ntc", str(Ntc),
                            "--Nre", str(Nre),
                            "--downsample", "1",
                            "--seed", str(42 + rep)
                        ]
                    elif fw == "brian2":
                        cwd = "Brian2-implementation"
                        cmd = [
                            "python", "KopellNet.py",
                            "--condition", "propofol",
                            "--duration", str(duration),
                            "--Npy", str(Npy),
                            "--Ninh", str(Ninh),
                            "--Ntc", str(Ntc),
                            "--Nre", str(Nre),
                            "--downsample", "1",
                            "--openmp_threads", str(th),
                            "--seed", str(42 + rep)
                        ]
                    elif fw == "jaxley":
                        cwd = "Jaxley-implementation"
                        # Set Jax/XLA environment variables for JAX execution control
                        multi_thread_eigen = "true" if th > 1 else "false"
                        env["XLA_FLAGS"] = f"--xla_cpu_multi_thread_eigen={multi_thread_eigen}"
                        env["OMP_NUM_THREADS"] = str(th)
                        env["MKL_NUM_THREADS"] = str(th)
                        env["OPENBLAS_NUM_THREADS"] = str(th)
                        cmd = [
                            "python", "run_simulation.py",
                            "--condition", "propofol",
                            "--duration", str(duration),
                            "--Npy", str(Npy),
                            "--Ninh", str(Ninh),
                            "--Ntc", str(Ntc),
                            "--Nre", str(Nre),
                            "--downsample", "1",
                            "--threads", str(th),
                            "--seed", str(42 + rep)
                        ]
                        
                    res = run_and_monitor(cmd, cwd=cwd, env=env, track_gpu=False)
                    if res["exit_code"] != 0:
                        print(f" ERROR (code {res['exit_code']})")
                        print(res["stderr"])
                    else:
                        print(f" Done. Init={res['init_time']:.2f}s, Exec={res['exec_time']:.2f}s, RSS={res['peak_rss']:.1f}MB")
                        
                    # Remove any existing failure run before appending
                    results["cpu_sweeps"] = [
                        r for r in results["cpu_sweeps"]
                        if not (r["framework"] == fw and r["size"] == size and r["threads"] == th and r["repeat"] == rep)
                    ]
                    
                    results["cpu_sweeps"].append({
                        "framework": fw,
                        "size": size,
                        "threads": th,
                        "repeat": rep,
                        "init_time": res["init_time"],
                        "exec_time": res["exec_time"],
                        "wall_time": res["wall_time"],
                        "peak_rss": res["peak_rss"],
                        "peak_vram": 0.0,
                        "exit_code": res["exit_code"]
                    })
                    save_results(output_file, results)
                    
    # -------------------------------------------------------------------------
    # 2. IDENTIFY BEST THREAD COUNT FOR EACH FRAMEWORK
    # -------------------------------------------------------------------------
    print("\n======================================================================")
    print("STEP 2: Identifying best thread count from sweeps...")
    print("======================================================================")
    
    best_threads = {}
    if cpu_sweep_sizes:
        for fw in frameworks:
            mean_times = {}
            # Find the largest size that has sweep runs for this framework
            avail_sizes = sorted(list(set(r["size"] for r in results["cpu_sweeps"] if r["framework"] == fw and r["exit_code"] == 0)))
            if avail_sizes:
                analysis_size = avail_sizes[-1]
                for th in cpu_sweep_threads:
                    runs = [r for r in results["cpu_sweeps"] if r["framework"] == fw and r["size"] == analysis_size and r["threads"] == th and r["exit_code"] == 0]
                    if runs:
                        mean_times[th] = sum(r["exec_time"] for r in runs) / len(runs)
                        
                if mean_times:
                    best_th = min(mean_times, key=mean_times.get)
                    best_threads[fw] = best_th
                    print(f"Optimal thread/rank count for {fw.upper()} (at N={analysis_size}): {best_th} threads/ranks (mean exec={mean_times[best_th]:.2f}s)")
                else:
                    best_threads[fw] = 1
                    print(f"Warning: No successful sweep runs for {fw.upper()}. Defaulting best thread count to 1.")
            else:
                best_threads[fw] = 1
                print(f"Warning: No sweep runs found for {fw.upper()}. Defaulting best thread count to 1.")
    else:
        for fw in frameworks:
            best_threads[fw] = 1
            print(f"Defaulting best thread count for {fw.upper()} to 1 (CPU sweeps skipped).")
            
    results["best_thread_counts"] = best_threads
    save_results(output_file, results)
    
    # -------------------------------------------------------------------------
    # 3. RUN SCALING SWEEPS (CPU at best thread count and GPU if available)
    # -------------------------------------------------------------------------
    print("\n======================================================================")
    print("STEP 3: Running Scaling Sweeps across network sizes...")
    print("======================================================================")
    
    devices = ["cpu_1", "cpu_best"]
    if run_gpu:
        devices.append("gpu")
        
    for fw in frameworks:
        for dev in devices:
            for size in scaling_sizes:
                # Determine thread count
                if dev == "cpu_1":
                    th = 1
                elif dev == "cpu_best":
                    th = best_threads[fw]
                else:
                    th = 1
                    
                Npy, Ninh, Ntc, Nre = get_cell_counts(size)
                
                for rep in range(repeats):
                    # Check if this scaling run has already been recorded successfully
                    existing_scaling = [
                        r for r in results["scaling_runs"]
                        if r["framework"] == fw and r["device"] == dev and r["size"] == size and r["threads"] == th and r["repeat"] == rep and r["exit_code"] == 0
                    ]
                    if existing_scaling:
                        print(f"[Scaling] Fw: {fw}, Dev: {dev}, N: {size}, Rep: {rep+1}/{repeats}... Done (Resumed)")
                        continue

                    # For CPU, if the run was already executed in Step 1 (e.g. for N=160 or N=1280), we can reuse it!
                    existing = [r for r in results["cpu_sweeps"] if r["framework"] == fw and r["size"] == size and r["threads"] == th and r["repeat"] == rep and r["exit_code"] == 0]
                    if dev.startswith("cpu") and existing:
                        print(f"[Scaling] Fw: {fw}, Dev: {dev}, N: {size}, Rep: {rep+1}/{repeats} (Reused from Step 1)")
                        # Remove any existing failure run before appending
                        results["scaling_runs"] = [
                            r for r in results["scaling_runs"]
                            if not (r["framework"] == fw and r["device"] == dev and r["size"] == size and r["threads"] == th and r["repeat"] == rep)
                        ]
                        results["scaling_runs"].append({
                            "framework": fw,
                            "device": dev,
                            "size": size,
                            "threads": th,
                            "repeat": rep,
                            "init_time": existing[0]["init_time"],
                            "exec_time": existing[0]["exec_time"],
                            "wall_time": existing[0]["wall_time"],
                            "peak_rss": existing[0]["peak_rss"],
                            "peak_vram": 0.0,
                            "exit_code": existing[0]["exit_code"]
                        })
                        save_results(output_file, results)
                        continue
                        
                    print(f"[Scaling] Fw: {fw}, Dev: {dev}, N: {size}, Rep: {rep+1}/{repeats}...", end="", flush=True)
                    
                    cmd = []
                    cwd = ""
                    env = os.environ.copy()
                    track_gpu = (dev == "gpu")
                    
                    if fw == "neuron":
                        cwd = "NEURON-implementation"
                        cmd = [
                            "mpiexec", "--oversubscribe", "-n", str(th),
                            "nrniv", "-mpi", "-python", "SoplataNet.py",
                            "--condition", "propofol",
                            "--duration", str(duration),
                            "--coreneuron",
                            "--Npy", str(Npy),
                            "--Ninh", str(Ninh),
                            "--Ntc", str(Ntc),
                            "--Nre", str(Nre),
                            "--downsample", "1",
                            "--seed", str(42 + rep)
                        ]
                        if dev == "gpu":
                            cmd.append("--gpu")
                    elif fw == "brian2":
                        cwd = "Brian2-implementation"
                        cmd = [
                            "python", "KopellNet.py",
                            "--condition", "propofol",
                            "--duration", str(duration),
                            "--Npy", str(Npy),
                            "--Ninh", str(Ninh),
                            "--Ntc", str(Ntc),
                            "--Nre", str(Nre),
                            "--downsample", "1",
                            "--openmp_threads", str(th),
                            "--seed", str(42 + rep)
                        ]
                        if dev == "gpu":
                            cmd.append("--gpu")
                    elif fw == "jaxley":
                        cwd = "Jaxley-implementation"
                        if dev == "cpu" or dev.startswith("cpu"):
                            multi_thread_eigen = "true" if th > 1 else "false"
                            env["XLA_FLAGS"] = f"--xla_cpu_multi_thread_eigen={multi_thread_eigen}"
                            env["OMP_NUM_THREADS"] = str(th)
                            env["MKL_NUM_THREADS"] = str(th)
                            env["OPENBLAS_NUM_THREADS"] = str(th)
                            cmd = [
                                "python", "run_simulation.py",
                                "--condition", "propofol",
                                "--duration", str(duration),
                                "--Npy", str(Npy),
                                "--Ninh", str(Ninh),
                                "--Ntc", str(Ntc),
                                "--Nre", str(Nre),
                                "--downsample", "1",
                                "--threads", str(th),
                                "--seed", str(42 + rep)
                            ]
                        else:
                            cmd = [
                                "python", "run_simulation.py",
                                "--condition", "propofol",
                                "--duration", str(duration),
                                "--Npy", str(Npy),
                                "--Ninh", str(Ninh),
                                "--Ntc", str(Ntc),
                                "--Nre", str(Nre),
                                "--downsample", "1",
                                "--gpu",
                                "--seed", str(42 + rep)
                            ]
                            
                    res = run_and_monitor(cmd, cwd=cwd, env=env, track_gpu=track_gpu)
                    if res["exit_code"] != 0:
                        print(f" ERROR (code {res['exit_code']})")
                        print(res["stderr"])
                    else:
                        print(f" Done. Init={res['init_time']:.2f}s, Exec={res['exec_time']:.2f}s, RSS={res['peak_rss']:.1f}MB, VRAM={res['peak_vram']:.1f}MB")
                        
                    # Remove any existing failure run before appending
                    results["scaling_runs"] = [
                        r for r in results["scaling_runs"]
                        if not (r["framework"] == fw and r["device"] == dev and r["size"] == size and r["threads"] == th and r["repeat"] == rep)
                    ]
                    
                    results["scaling_runs"].append({
                        "framework": fw,
                        "device": dev,
                        "size": size,
                        "threads": th,
                        "repeat": rep,
                        "init_time": res["init_time"],
                        "exec_time": res["exec_time"],
                        "wall_time": res["wall_time"],
                        "peak_rss": res["peak_rss"],
                        "peak_vram": res["peak_vram"],
                        "exit_code": res["exit_code"]
                    })
                    save_results(output_file, results)
                    
    # -------------------------------------------------------------------------
    # 4. RUN MEMORY FOOTPRINT SWEEPS WITH VOLTAGE RECORDING
    # -------------------------------------------------------------------------
    print("\n======================================================================")
    print("STEP 4: Running Memory Footprint Sweeps with Voltage Recording (--record_voltages)...")
    print("======================================================================")
    
    mem_devices = ["cpu_best"]
    if run_gpu:
        mem_devices.append("gpu")
        
    for fw in frameworks:
        for dev in mem_devices:
            for size in scaling_sizes:
                th = best_threads[fw] if dev == "cpu_best" else 1
                
                Npy, Ninh, Ntc, Nre = get_cell_counts(size)
                
                for rep in range(repeats):
                    # Check if this memory run has already been recorded successfully
                    existing_mem = [
                        r for r in results["memory_runs"]
                        if r["framework"] == fw and r["device"] == dev and r["size"] == size and r["threads"] == th and r["repeat"] == rep and r["exit_code"] == 0
                    ]
                    if existing_mem:
                        print(f"[Memory] Fw: {fw}, Dev: {dev}, N: {size}, Rep: {rep+1}/{repeats}... Done (Resumed)")
                        continue
                        
                    print(f"[Memory] Fw: {fw}, Dev: {dev}, N: {size}, Rep: {rep+1}/{repeats}...", end="", flush=True)
                    
                    cmd = []
                    cwd = ""
                    env = os.environ.copy()
                    track_gpu = (dev == "gpu")
                    
                    if fw == "neuron":
                        cwd = "NEURON-implementation"
                        cmd = [
                            "mpiexec", "--oversubscribe", "-n", str(th),
                            "nrniv", "-mpi", "-python", "SoplataNet.py",
                            "--condition", "propofol",
                            "--duration", str(duration),
                            "--coreneuron",
                            "--Npy", str(Npy),
                            "--Ninh", str(Ninh),
                            "--Ntc", str(Ntc),
                            "--Nre", str(Nre),
                            "--downsample", "1",
                            "--record_voltages",
                            "--seed", str(42 + rep)
                        ]
                        if dev == "gpu":
                            cmd.append("--gpu")
                    elif fw == "brian2":
                        cwd = "Brian2-implementation"
                        cmd = [
                            "python", "KopellNet.py",
                            "--condition", "propofol",
                            "--duration", str(duration),
                            "--Npy", str(Npy),
                            "--Ninh", str(Ninh),
                            "--Ntc", str(Ntc),
                            "--Nre", str(Nre),
                            "--downsample", "1",
                            "--record_voltages",
                            "--openmp_threads", str(th),
                            "--seed", str(42 + rep)
                        ]
                        if dev == "gpu":
                            cmd.append("--gpu")
                    elif fw == "jaxley":
                        cwd = "Jaxley-implementation"
                        if dev == "cpu" or dev.startswith("cpu"):
                            multi_thread_eigen = "true" if th > 1 else "false"
                            env["XLA_FLAGS"] = f"--xla_cpu_multi_thread_eigen={multi_thread_eigen}"
                            env["OMP_NUM_THREADS"] = str(th)
                            env["MKL_NUM_THREADS"] = str(th)
                            env["OPENBLAS_NUM_THREADS"] = str(th)
                            cmd = [
                                "python", "run_simulation.py",
                                "--condition", "propofol",
                                "--duration", str(duration),
                                "--Npy", str(Npy),
                                "--Ninh", str(Ninh),
                                "--Ntc", str(Ntc),
                                "--Nre", str(Nre),
                                "--downsample", "1",
                                "--record_voltages",
                                "--un_optimized",  # Use in-memory numpy array for fair comparison
                                "--threads", str(th),
                                "--seed", str(42 + rep)
                            ]
                        else:
                            cmd = [
                                "python", "run_simulation.py",
                                "--condition", "propofol",
                                "--duration", str(duration),
                                "--Npy", str(Npy),
                                "--Ninh", str(Ninh),
                                "--Ntc", str(Ntc),
                                "--Nre", str(Nre),
                                "--downsample", "1",
                                "--record_voltages",
                                "--un_optimized",
                                "--gpu",
                                "--seed", str(42 + rep)
                            ]
                            
                    res = run_and_monitor(cmd, cwd=cwd, env=env, track_gpu=track_gpu)
                    if res["exit_code"] != 0:
                        print(f" ERROR (code {res['exit_code']})")
                        print(res["stderr"])
                    else:
                        print(f" Done. RSS={res['peak_rss']:.1f}MB, VRAM={res['peak_vram']:.1f}MB")
                        
                    # Remove any existing failure run before appending
                    results["memory_runs"] = [
                        r for r in results["memory_runs"]
                        if not (r["framework"] == fw and r["device"] == dev and r["size"] == size and r["threads"] == th and r["repeat"] == rep)
                    ]
                    
                    results["memory_runs"].append({
                        "framework": fw,
                        "device": dev,
                        "size": size,
                        "threads": th,
                        "repeat": rep,
                        "peak_rss": res["peak_rss"],
                        "peak_vram": res["peak_vram"],
                        "exit_code": res["exit_code"]
                    })
                    save_results(output_file, results)
                    
    # Final write to JSON results just to be sure
    save_results(output_file, results)
        
    print(f"\n======================================================================")
    print(f"BENCHMARK RUN COMPLETED successfully! Output written to {output_file}")
    print("======================================================================")
 
if __name__ == "__main__":
    main()
