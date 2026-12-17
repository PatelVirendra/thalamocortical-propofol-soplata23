# Biophysical Modeling of Thalamocortical Dynamics Under Propofol Anesthesia

This project develops a large-scale biophysical thalamocortical network model replicating the oscillatory dynamics and network state transitions observed under propofol-induced unconsciousness, as described in:

> **Rapid thalamocortical network switching mediated by cortical synchronization underlies propofol-induced EEG signatures: a biophysical model.**
> *Austin E. Soplata, Elie Adam, Emery N. Brown, Patrick L. Purdon, Michelle M. McCarthy, and Nancy Kopell. (Journal of Neurophysiology, 2023).*

The same network (100 PYso/PYdr pyramidal cells, 20 IN, 20 TC, 20 RE) is implemented in **three simulators**, plus a shared analysis pipeline and a parameter-optimization framework built on top of all three:

| Engine | Directory | Best for | Parallelism | Backend |
|---|---|---|---|---|
| **NEURON + CoreNEURON** | `NEURON-implementation/` | Full-scale CPU/HPC runs, reference results | MPI (`ParallelContext`) + CoreNEURON, optional GPU | Compiled NMODL (`.mod`) |
| **Brian2** | `Brian2-implementation/` | Readable equations, rapid prototyping | OpenMP (`cpp_standalone`) | Generated C++ |
| **Jaxley** | `Jaxley-implementation/` | Differentiable simulation, GPU, gradient-based fitting | JAX (`jit` / `vmap`) on CPU/GPU/TPU | XLA |

---

## Table of Contents

- [Scientific Background](#scientific-background)
- [Repository Structure](#repository-structure)
- [Prerequisites](#prerequisites)
- [Installation From Scratch](#installation-from-scratch)
  - [Step 0: System packages](#step-0-system-packages)
  - [Step 1: Miniconda](#step-1-miniconda)
  - [Step 2: Clone the repository and create the conda environment](#step-2-clone-the-repository-and-create-the-conda-environment)
  - [Step 3: Additional Python packages](#step-3-additional-python-packages)
  - [Step 4: NEURON + CoreNEURON (built from source)](#step-4-neuron--coreneuron-built-from-source)
  - [Step 5: Brian2](#step-5-brian2)
  - [Step 6: Jaxley / JAX](#step-6-jaxley--jax)
  - [Step 7: Verify everything](#step-7-verify-everything)
- [Path Reference: Where to Run What](#path-reference-where-to-run-what)
- [Running the Simulations](#running-the-simulations)
- [Batch Experiments (Figures 4-5, Tables 1-2)](#batch-experiments-figures-4-5-tables-1-2)
- [Generating Figures & Analysis](#generating-figures--analysis)
- [Parameter Optimization (GA & Gradient Descent)](#parameter-optimization-ga--gradient-descent)
- [Benchmarks](#benchmarks)
- [Tutorial Notebooks](#tutorial-notebooks)
- [Running Many GPU Jobs (NVIDIA MPS)](#running-many-gpu-jobs-nvidia-mps)
- [Troubleshooting](#troubleshooting)
- [HPC Optimizations (CoreNEURON)](#hpc-optimizations-coreneuron)
- [Key Observations](#key-observations)
- [Key Issues in the Original DynaSim Code](#key-issues-in-the-original-dynasim-code)
- [Credits](#credits)
- [Author](#author)
- [License](#license)

---

## Scientific Background

Propofol-mediated unconsciousness is characterized by strong alpha/low-beta (8-20 Hz) and slow (0.1-1 Hz) oscillations in the EEG. As the anesthetic dose increases, the spectral signature shifts, indicating deeper levels of unconsciousness.

This model explains these transitions by showing that the thalamocortical network fluctuates between two mutually exclusive states:

1. **C-state (Continuous):** Characterized by continuous alpha/low-beta spiking in the thalamus, low cortical synchrony, and positive corticothalamic feedback.
2. **I-state (Interrupted):** Characterized by highly synchronized cortical slow waves that periodically interrupt thalamic spiking, forcing a homeostatic feedback loop.

As propofol dose increases (modeled by changes in thalamocortical and intracortical synaptic conductances driven by reduced cholinergic tone), the network spends more time in the I-state, recapitulating the clinical EEG phenomenology.

Available simulation conditions (identical names in all three engines, selected with `--condition`):
`wake`, `cortex_only_swo`, `propofol` (default), `disconnected_thalamus`, `propofol_mostly_c`, `propofol_mostly_i`, `tables_propofol`.

---

## Repository Structure

```text
thalamocortical-propofol-soplata23/          ← PROJECT ROOT (run Analysis_Pipeline scripts from here)
├── environment.yml                          # Conda environment "anesthesia" (simulation + analysis deps)
├── README.md
│
├── NEURON-implementation/                   # NEURON + CoreNEURON engine (MPI, optional GPU)
│   ├── mod-files/                           # NMODL mechanisms: PYso, PYdr, IN, TC, RE, IKNa,
│   │                                        #   AMPA, AMPAD, GABAA, GABAAD, GABAB, NMDAD
│   ├── config.py                            # CLI flags, global parameters, condition tables
│   ├── cells.py                             # Cell classes (PYso, PYdr, IN, TC, RE)
│   ├── netcon.py                            # Nearest-neighbour connectivity
│   ├── network.py                           # Synapses, spike/EEG gathering, raster plot, data saving
│   ├── SoplataNet.py                        # ▶ Main entry point
│   ├── generate_parameter_sweep.sh          # Writes jobs_list.txt (Tables 1 & 2, 1,340 jobs)
│   ├── run_tables.sh                        # Runs jobs_list.txt via GNU Parallel
│   ├── generate_perturbations.sh            # Writes perturbations_list.txt (Figs. 4 & 5, 300 jobs)
│   ├── run_perturbations_parallel.sh        # Runs perturbations_list.txt via GNU Parallel
│   ├── run_perturbations_serial.sh          # Same 300 jobs, serially, 8 MPI ranks each
│   ├── run_perturbations_neuron_gpu         # Same 300 jobs on CoreNEURON-GPU (Python driver)
│   ├── hmm_state_scorer.py / tune_hmm.py    # HMM C/I-state scorer and its tuning script
│   ├── tc_gap_state_scorer.py               # Alternative TC-spike-gap state scorer
│   ├── optimize_ga.py                       # (legacy) per-engine GA; superseded by optimization/
│   ├── Tutorial_NEURON.py                   # Script version of the NEURON tutorial notebook
│   └── .env                                 # VS Code PYTHONPATH (edit to your conda prefix)
│
├── Brian2-implementation/                   # Brian2 engine (cpp_standalone + OpenMP)
│   ├── config.py                            # CLI flags, parameters, Brian2 device/clock setup
│   ├── utils.py                             # RNG helpers mimicking NEURON's Random123
│   ├── cells.py / synapses.py / netcon.py   # Cell equations, synapses, connectivity
│   ├── network.py                           # Builds/assembles the model; raster + data saving
│   ├── KopellNet.py                         # ▶ Main entry point
│   ├── generate_parameter_sweep.sh, run_tables.sh, generate_perturbations.sh,
│   │   run_perturbations_{parallel,serial}.sh, run_perturbations_brian2_gpu
│   └── hmm_state_scorer.py, tc_gap_state_scorer.py, Tutorial_Brian2.py
│
├── Jaxley-implementation/                   # Jaxley / JAX engine (differentiable, CPU/GPU/TPU)
│   ├── config_jaxley.py                     # CLI flags, parameters, JAX platform selection
│   ├── channels_jaxley.py                   # Ion-channel definitions
│   ├── cells_jaxley.py / synapses_jaxley.py # Cells and synapses
│   ├── network_jaxley.py                    # Network assembly
│   ├── run_simulation.py                    # ▶ Main entry point
│   ├── optimize_jaxley.py                   # (legacy) gradient-descent fitting; see optimization/
│   ├── generate_parameter_sweep.sh, run_tables.sh, generate_perturbations.sh,
│   │   run_perturbations_{parallel,serial}.sh, run_perturbations_jaxley_gpu, run_server_fits.sh
│   └── hmm_state_scorer.py, tc_gap_state_scorer.py, tc_gap_scorer_fixed.py, Tutorial_Jaxley.py
│
├── Analysis_Pipeline/                       # Shared analysis (run from PROJECT ROOT)
│   ├── analysis.py                          # Figs. 2 & 3: EEG, spectrogram, raster, micro-variables
│   ├── analyze_perturbations.py             # Figs. 4 & 5: HMM scoring of sync/desync stimuli
│   ├── analyze_tables.py                    # Tables 1 & 2: HMM scoring of gPY × gTC sweeps
│   ├── generate_cross_framework_figure.py   # NEURON vs Brian2 vs Jaxley agreement figure
│   ├── generate_qualitative_comparison_figure.py, plot_comparison.py, generate_summary_table.py
│   ├── state_scorer_comparison.py           # HMM vs TC-gap scorer comparison
│   ├── parameter_sensitivity.py             # Jaxley gradient-based sensitivity analysis
│   ├── generate_ga_figures.py               # Optimization convergence / parameter-ID figures
│   ├── benchmarks/                          # run_benchmarks.py, plot_benchmarks.py, *.json results
│   └── figures/                             # Output of the cross-framework / GA / benchmark scripts
│
├── optimization/                            # Unified optimization pipeline (all engines)
│   ├── optimization_targets.py              # Single source of truth: targets, windows, bounds
│   ├── features_numpy.py / features_jaxley.py   # Loss features (NumPy for NEURON/Brian2, JAX for Jaxley)
│   ├── state_detection.py                   # Whole-simulation C/I-state detection (validation)
│   ├── optimize_neuron_ga.py                # GA driving NEURON-implementation/SoplataNet.py
│   ├── optimize_brian2_ga.py                # GA driving Brian2-implementation/KopellNet.py
│   ├── optimize_jaxley_ga.py                # GA on Jaxley (in-process, GPU-batched)
│   ├── optimize_jaxley_gd.py                # Gradient descent (Adam) through Jaxley
│   ├── gd_noise_floor.py, compare_basins.py, posthoc_validation.py, verify_optimization_consistency.py
│   ├── test_*.py                            # Unit / parity tests (pytest)
│   ├── diagnosis/, pac_analysis/, envelope_analysis/   # Follow-up diagnostic studies + reports
│   └── THALAMOCORTICAL_PROPOFOL_OPTIMIZATION_SUMMARY.md  # Design document for the pipeline
│
└── jupyter-notebooks/                       # Self-contained tutorials (local or Google Colab)
    ├── Tutorial_NEURON.ipynb, Tutorial_Brian2.ipynb, Tutorial_Jaxley.ipynb
    ├── mod-files-notebook/                  # NMODL files compiled by the NEURON notebook
    └── instructions.md
```

Generated at runtime inside each engine directory (and git-ignored): `results/data/…` (`.pkl`), `x86_64/` (compiled NEURON mechanisms), `brian2_standalone_output_<pid>/` (Brian2 C++ build), `jobs_list.txt` / `perturbations_list.txt`, logs.

---

## Prerequisites

| Requirement | Needed for | Notes |
|---|---|---|
| Linux x86_64 (Ubuntu) | everything | Developed on an Ubuntu workstation and an Ubuntu cloud VM; macOS/Windows untested |
| `git`, `wget`, C/C++ toolchain (`build-essential`), `cmake`, `flex`, `bison` | NEURON build | `cmake`, `flex`, `bison` are also installed in the conda env |
| OpenMPI (`libopenmpi-dev`, `openmpi-bin`) | NEURON MPI runs | The conda env also ships `openmpi` + `mpi4py` |
| `libncurses-dev`, `python3-dev`, `libgsl-dev` | NEURON build / Brian2 | |
| GNU Parallel (`parallel`) | batch sweeps | `run_tables.sh`, `run_perturbations_parallel.sh` |
| Miniconda / Anaconda | Python environment | Environment name: **`anesthesia`** |
| *(GPU only)* NVIDIA GPU + driver | CoreNEURON-GPU, Jaxley-GPU, brian2cuda | Developed on an RTX 4050 (6 GB) laptop and an NVIDIA cloud GPU server |
| *(GPU only)* NVIDIA HPC SDK (`nvc`, `nvc++`, `nvcc`) | CoreNEURON-GPU build, brian2cuda | Used version: **26.5** (`nvhpc-26-5-cuda-multi`) |

Disk: ~2 GB for the NEURON source build, 10+ GB for the NVIDIA HPC SDK, plus simulation output (a full Table 1 + 2 sweep produces thousands of `.pkl` files).

---

## Installation From Scratch

The steps below reproduce the setup used for this project (recorded on a fresh Ubuntu cloud VM). Throughout, **`PROJECT_ROOT`** is the folder where you cloned this repository:

```bash
export PROJECT_ROOT=$HOME/thalamocortical-propofol-soplata23   # change if you cloned elsewhere
```

> Paths containing spaces work, but always quote them (`cd "$PROJECT_ROOT"`).

### Step 0: System packages

```bash
sudo apt update && sudo apt upgrade -y
sudo apt install -y git wget cmake build-essential gcc g++ python3-dev flex bison \
    libncurses-dev libopenmpi-dev openmpi-bin libgsl-dev parallel
# Optional monitoring tools
sudo apt install -y htop nvtop
```

**GPU machines only:** install the NVIDIA driver and the NVIDIA HPC SDK (provides `nvc`, `nvc++`, `nvcc` and CUDA):

```bash
# NVIDIA driver
sudo apt install -y ubuntu-drivers-common
sudo ubuntu-drivers autoinstall          # reboot afterwards, then check with: nvidia-smi

# NVIDIA HPC SDK 26.5 (apt repository)
curl https://developer.download.nvidia.com/hpc-sdk/ubuntu/DEB-GPG-KEY-NVIDIA-HPC-SDK \
  | sudo gpg --dearmor -o /usr/share/keyrings/nvidia-hpcsdk-archive-keyring.gpg
echo 'deb [signed-by=/usr/share/keyrings/nvidia-hpcsdk-archive-keyring.gpg] https://developer.download.nvidia.com/hpc-sdk/ubuntu/amd64 /' \
  | sudo tee /etc/apt/sources.list.d/nvhpc.list
sudo apt-get update -y
sudo apt-get install -y nvhpc-26-5-cuda-multi
```

Add the HPC SDK to your shell (append to `~/.bashrc`; adjust `26.5` if you install another version):

```bash
cat >> ~/.bashrc << 'EOF'
# --- NVIDIA HPC SDK ---
export NVARCH=`uname -s`_`uname -m`
export NVCOMPILERS=/opt/nvidia/hpc_sdk
export PATH=$NVCOMPILERS/$NVARCH/26.5/compilers/bin:$PATH
export LD_LIBRARY_PATH=$NVCOMPILERS/$NVARCH/26.5/compilers/lib:$LD_LIBRARY_PATH
EOF
source ~/.bashrc

which nvc nvc++ && nvcc --version   # all three must resolve
```

### Step 1: Miniconda

Skip if you already have conda/Anaconda.

```bash
cd ~
wget https://repo.anaconda.com/miniconda/Miniconda3-latest-Linux-x86_64.sh
bash Miniconda3-latest-Linux-x86_64.sh -b -u     # installs to ~/miniconda3
rm Miniconda3-latest-Linux-x86_64.sh
~/miniconda3/bin/conda init bash
source ~/.bashrc
conda config --set auto_activate_base false
conda --version
```

### Step 2: Clone the repository and create the conda environment

```bash
cd ~
git clone https://github.com/PatelVirendra/thalamocortical-propofol-soplata23.git
cd "$PROJECT_ROOT"

conda env create -f environment.yml
conda activate anesthesia
```

`environment.yml` provides Python 3.13, OpenMPI/`mpi4py`, `cmake`/`flex`/`bison`/`cython`/`jinja2`, Brian2 2.10.1, NumPy/SciPy/Matplotlib, MNE (multitaper spectrograms), the HMM state-scoring stack (`hmmlearn`, `scikit-learn`, `joblib`), `pandas`/`seaborn`/`statsmodels`, `reportlab`, `pytest`, Jupyter, `tqdm`, and **CPU** builds of JAX 0.10.1 + Jaxley 0.13.0 + optax 0.2.8. GPU support for JAX is added in Step 6.

> **Always `conda activate anesthesia` before building, compiling or running anything below.** NEURON is installed *into* this environment (`$CONDA_PREFIX`), so every path below depends on it being active.

### Step 3: Additional Python packages

Everything the Python code imports is in `environment.yml` except **`pyspike`**, which is only used by `Analysis_Pipeline/generate_cross_framework_figure.py`. It compiles from source (needs `cython` and a C compiler), so it is left out of the environment file to keep `conda env create` from failing:

```bash
conda activate anesthesia
pip install pyspike          # optional, only needed for the cross-framework figure
```

If you are updating an **existing** `anesthesia` environment instead of creating a new one, sync it with:

```bash
conda env update -n anesthesia -f environment.yml
```

### Step 4: NEURON + CoreNEURON (built from source)

The `pip install neuron` wheel does **not** include CoreNEURON with MPI/GPU support, so NEURON is compiled from source and installed into the conda environment. Choose **4A (CPU)** or **4B (GPU)**, or both in two environments (see [Having both a CPU and a GPU build](#having-both-a-cpu-and-a-gpu-build)).

Check out the NEURON commit this project was developed and validated with (`nrniv --version` → `9.0.1-40-g9a25a5719`). The default branch keeps changing, so an unpinned clone may no longer build or behave the same way:

```bash
conda activate anesthesia
cd ~
git clone https://github.com/neuronsimulator/nrn.git
cd nrn
git checkout 9a25a5719                 # validated commit (9.0.1 + 40 commits)
git submodule update --init --recursive
mkdir -p build && cd build
```

What each build can run:

| Build | `--coreneuron` (CPU) | `--coreneuron --gpu` | plain NEURON / `--record_voltages` | CPU speed |
|---|---|---|---|---|
| 4A (gcc, `MATH_OPT=ON`) | ✅ | ❌ | ✅ | fastest |
| 4B (nvc/nvc++, `MATH_OPT=OFF`) | ✅ | ✅ | ✅ | slower (no SIMD math optimizations) |

#### 4A: CPU build (MPI + CoreNEURON + SIMD math)

```bash
cmake .. \
    -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_INSTALL_PREFIX=$CONDA_PREFIX \
    -DNRN_ENABLE_CORENEURON=ON \
    -DNRN_ENABLE_MPI=ON \
    -DNRN_ENABLE_MATH_OPT=ON \
    -DNRN_ENABLE_PYTHON=ON \
    -DNRN_ENABLE_PYTHON_DYNAMIC=ON \
    -DPYTHON_EXECUTABLE=$(which python) \
    -DNRN_ENABLE_INTERVIEWS=OFF \
    -DNRN_ENABLE_RX3D=OFF
```

#### 4B: GPU build (CoreNEURON on CUDA via NVIDIA HPC compilers)

Requires the HPC SDK from Step 0 (`which nvc nvc++` must succeed). `NRN_ENABLE_MATH_OPT` must be **OFF** with the NVIDIA compilers.

```bash
cmake .. \
    -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_INSTALL_PREFIX=$CONDA_PREFIX \
    -DNRN_ENABLE_CORENEURON=ON \
    -DCORENRN_ENABLE_GPU=ON \
    -DNRN_ENABLE_MPI=ON \
    -DNRN_ENABLE_PYTHON=ON \
    -DNRN_ENABLE_PYTHON_DYNAMIC=ON \
    -DNRN_ENABLE_INTERVIEWS=OFF \
    -DNRN_ENABLE_RX3D=OFF \
    -DPYTHON_EXECUTABLE=$(which python) \
    -DCMAKE_C_COMPILER=nvc \
    -DCMAKE_CXX_COMPILER=nvc++ \
    -DCMAKE_CUDA_ARCHITECTURES=native \
    -DNRN_ENABLE_MATH_OPT=OFF
```

> If CMake fails part-way, delete the cache before retrying: `rm CMakeCache.txt` (or `rm -rf ~/nrn/build/*`). `$(which python)` must point to `…/envs/anesthesia/bin/python`.

#### Compile and install (both builds)

```bash
make -j $(nproc)
make install          # installs nrniv, nrnivmodl, mpiexec wrappers and the Python module into $CONDA_PREFIX
```

#### Environment variables (conda activation hooks)

NEURON's Python module is installed to `$CONDA_PREFIX/lib/python`, and `nrnivmodl` needs to find `libpython`. Put these variables into conda activation hooks so they are set automatically on `conda activate anesthesia` and removed on deactivate (nothing is added to `~/.bashrc`):

```bash
conda activate anesthesia
mkdir -p "$CONDA_PREFIX/etc/conda/activate.d" "$CONDA_PREFIX/etc/conda/deactivate.d"

# Detect the env's Python version (e.g. 3.13) so the libpython path is correct
PYVER=$(python -c 'import sys; print(f"{sys.version_info[0]}.{sys.version_info[1]}")')

cat > "$CONDA_PREFIX/etc/conda/activate.d/neuron_env.sh" << EOF
#!/bin/bash
export OLD_PYTHONPATH="\${PYTHONPATH:-}"
export PYTHONPATH="\$CONDA_PREFIX/lib/python:\${PYTHONPATH:-}"
export NMODL_PYLIB="\$CONDA_PREFIX/lib/libpython${PYVER}.so"
export NMODLHOME="\$CONDA_PREFIX"
EOF

cat > "$CONDA_PREFIX/etc/conda/deactivate.d/neuron_env.sh" << 'EOF'
#!/bin/bash
export PYTHONPATH="$OLD_PYTHONPATH"
unset OLD_PYTHONPATH NMODL_PYLIB NMODLHOME
EOF

chmod +x "$CONDA_PREFIX"/etc/conda/{activate,deactivate}.d/neuron_env.sh

# Reload the environment so the hooks take effect
conda deactivate && conda activate anesthesia
echo "$PYTHONPATH"; echo "$NMODL_PYLIB"; ls "$NMODL_PYLIB"    # the .so must exist
```

#### Compile the NMODL mechanisms

`nrnivmodl` must be run **inside `NEURON-implementation/`**: it creates `x86_64/` there, and NEURON only loads mechanisms from an `x86_64/` folder in the current working directory.

```bash
cd "$PROJECT_ROOT/NEURON-implementation"
rm -rf x86_64                          # always clean before recompiling

nrnivmodl -coreneuron mod-files        # for --coreneuron / --gpu runs (recommended)
# nrnivmodl mod-files                  # plain NEURON, required for --record_voltages runs
```

A successful build leaves `x86_64/special` and `x86_64/libnrnmech.so`. Re-run this step whenever you edit a `.mod` file, switch between the CoreNEURON and plain build, rebuild NEURON, or switch to an environment with a different NEURON build.

#### Having both a CPU and a GPU build

One environment holds one NEURON install, so 4A and 4B need separate conda environments. Clone the environment **after Step 3 and before building NEURON**, then build one variant in each:

```bash
conda create -n anesthesia-gpu --clone anesthesia

# CPU build (4A) in "anesthesia"
conda activate anesthesia
cd ~/nrn && mkdir -p build-cpu && cd build-cpu   # run the 4A cmake command, then make -j $(nproc) && make install

# GPU build (4B) in "anesthesia-gpu"
conda activate anesthesia-gpu
cd ~/nrn && mkdir -p build-gpu && cd build-gpu   # run the 4B cmake command, then make -j $(nproc) && make install
```

Create the activation hooks (above) once **in each environment**, since they are written to that environment's `$CONDA_PREFIX`. Both environments compile mechanisms into the same `NEURON-implementation/x86_64/`, so after switching environments run `rm -rf x86_64 && nrnivmodl -coreneuron mod-files` again. Install the JAX CUDA plugin (Step 6) and brian2cuda (Step 5) in `anesthesia-gpu` only.

#### VS Code (optional)

The `.env` files in `NEURON-implementation/`, `Brian2-implementation/` and `Jaxley-implementation/` hold a `PYTHONPATH` for VS Code / Pylance. Replace the path with **your** prefix (output of `echo $CONDA_PREFIX/lib/python`), e.g.:

```text
PYTHONPATH=/home/<user>/miniconda3/envs/anesthesia/lib/python
```

### Step 5: Brian2

**CPU (default):** nothing to do, since `brian2==2.10.1` comes from `environment.yml`. The model runs in Brian2's `cpp_standalone` mode, which compiles C++ code with the system `g++` into `Brian2-implementation/brian2_standalone_output_<pid>/` (deleted automatically after a successful run).

**GPU (optional, experimental, via brian2cuda):** run with `python KopellNet.py --gpu`, which switches Brian2 to brian2cuda's `cuda_standalone` device (`--openmp_threads` is ignored on the GPU). It was run on the GPU server only. `brian2cuda` pins its own compatible `brian2`, so remove the stock one first:

```bash
conda activate anesthesia
pip uninstall -y brian2
pip install brian2cuda
sudo apt install -y gcc-12 g++-12      # nvcc only supports certain host-GCC versions; installed while getting brian2cuda to build
```

Two source patches were needed with HPC SDK 26.5 / CUDA 13.2 (keep backups; re-apply after upgrading either package):

```bash
# 1) CUB header: unqualified data() call fails to compile
CUB_HDR=/opt/nvidia/hpc_sdk/Linux_x86_64/26.5/cuda/13.2/targets/x86_64-linux/include/cccl/cub/block/block_load_to_shared.cuh
sudo cp "$CUB_HDR"{,.bak}
sudo sed -i -e 's/data(smem_dst)/::cuda::std::data(smem_dst)/g' "$CUB_HDR"

# 2) brian2cuda template: missing thrust::pair include
B2C_DIR=$(python -c "import brian2cuda, os; print(os.path.dirname(brian2cuda.__file__))")
cp "$B2C_DIR/templates/synapses_push_spikes.cu"{,.bak}
sed -i '40a #include <thrust/pair.h>' "$B2C_DIR/templates/synapses_push_spikes.cu"
```

> **Note:** without brian2cuda installed, `--gpu` stops with an install hint rather than falling back to the CPU. brian2cuda needs `nvcc` on `PATH` (from the HPC SDK or a CUDA toolkit). The patches above were needed with HPC SDK 26.5 / CUDA 13.2; other versions may need none or different ones.

### Step 6: Jaxley / JAX

```bash
conda activate anesthesia

# CPU: nothing to do, jax/jaxlib 0.10.1, jaxley 0.13.0 and optax 0.2.8 come from environment.yml.

# GPU: add the CUDA 12 plugin (the wheels bundle their own CUDA runtime, so only the NVIDIA driver is needed)
pip install "jax[cuda12]==0.10.1"

python -c "import jax; print('JAX', jax.__version__, '| backend:', jax.default_backend(), '|', jax.devices())"
```

The GPU line should print `backend: gpu`. If the CUDA plugin and `jaxlib` versions disagree after an upgrade, re-pin them together (e.g. `pip install jax==0.10.0 jaxlib==0.10.0 jax-cuda12-plugin==0.10.0` was used as a fallback on the server). `config_jaxley.py` disables JAX's greedy VRAM pre-allocation (`XLA_PYTHON_CLIENT_PREALLOCATE=false`) and patches `jaxley.solver_gate.save_exp` for cross-version compatibility, so no further configuration is required.

### Step 7: Verify everything

```bash
conda activate anesthesia

# NEURON + MPI
python -c "from neuron import h; pc = h.ParallelContext(); print('MPI ranks:', pc.nhost())"
mpiexec -n 4 python -c "from neuron import h; pc = h.ParallelContext(); print(f'Rank {pc.id()} of {pc.nhost()}')"
nrniv --version

# Brian2, Jaxley, analysis deps
python -c "import brian2, jaxley, optax, hmmlearn, sklearn, mne; print('brian2', brian2.__version__, '| jaxley OK')"

# Short smoke tests (1 s of simulated time each)
cd "$PROJECT_ROOT/NEURON-implementation" && mpiexec -n 2 nrniv -mpi -python SoplataNet.py --coreneuron --duration 1000
cd "$PROJECT_ROOT/Brian2-implementation" && python KopellNet.py --duration 1000 --openmp_threads 2
cd "$PROJECT_ROOT/Jaxley-implementation" && python run_simulation.py --duration 1000 --small     # add --gpu on a GPU machine
```

---

## Path Reference: Where to Run What

Most scripts use paths **relative to the current working directory**, so the directory you launch from matters.

| What | Run from | Reads | Writes |
|---|---|---|---|
| `nrnivmodl …` | `NEURON-implementation/` | `mod-files/` | `x86_64/` |
| `SoplataNet.py` | `NEURON-implementation/` | `x86_64/` (must exist in cwd) | `results/data/<condition>/<stim>/sim_data_*.pkl`, `raster_plot_<condition>*.png/pdf` |
| `KopellNet.py` | `Brian2-implementation/` | nothing | `brian2_standalone_output_<pid>/` (temp), `results/data/<condition>/<stim>/*.pkl`, `results/raster_plot_*.png/pdf` |
| `run_simulation.py` | `Jaxley-implementation/` | nothing | `results/data/<condition>/<stim>/*.pkl`, raster plots |
| `generate_*.sh`, `run_*.sh`, `run_perturbations_*_gpu` | the engine's own directory | job lists in cwd | job lists, GNU Parallel logs, results as above |
| `Analysis_Pipeline/analysis.py`, `analyze_perturbations.py`, `analyze_tables.py` | **`PROJECT_ROOT`** | `<engine>/results/data/…` | `<engine>/results/figures/…`, `<engine>/results/models/hmm_model.pkl` |
| `Analysis_Pipeline/benchmarks/run_benchmarks.py` | **`PROJECT_ROOT`** | all three engines | `Analysis_Pipeline/benchmarks/*.json` |
| `Analysis_Pipeline/generate_*.py`, `plot_benchmarks.py` | `PROJECT_ROOT` (paths resolved from the script location) | engine results / `optimization/` | `Analysis_Pipeline/figures/` |
| `optimization/*.py` | `optimization/` (recommended; engine paths are resolved from the script location) | `NEURON-implementation/`, `Brian2-implementation/`, `Jaxley-implementation/` | `optimization/` (or `--output DIR`) |
| Notebooks | `jupyter-notebooks/` | `mod-files-notebook/` | nothing |

Environment variables that must be set (all handled by Step 4's activation hooks / Step 0's `~/.bashrc` block):

| Variable | Value | Why |
|---|---|---|
| `PYTHONPATH` | `$CONDA_PREFIX/lib/python:…` | `import neuron` resolves to the source-built NEURON |
| `NMODL_PYLIB` | `$CONDA_PREFIX/lib/libpython3.X.so` | `nrnivmodl` / NMODL needs the Python shared library |
| `NMODLHOME` | `$CONDA_PREFIX` | NMODL install root |
| `PATH`, `LD_LIBRARY_PATH` (GPU) | `/opt/nvidia/hpc_sdk/Linux_x86_64/26.5/compilers/{bin,lib}` | `nvc`/`nvc++`/`nvcc` and their runtime libraries |
| `CUDA_VISIBLE_DEVICES` (optional) | e.g. `0` | Select the GPU for CoreNEURON / JAX / MPS |

---

## Running the Simulations

All three engines share the same core CLI: `--condition`, `--stim_type {none,sync,desync}`, `--stim_start <ms>` (default 7500), `--duration <ms>` (default 30000), `--seed`, `--record_voltages`, `--output_file`, and conductance overrides `--gAMPA_PY_PY`, `--gAMPA_TC_PY`, `--gAMPA_PY_IN`, `--gGABAA_IN_PY`, `--gAMPA_TC_IN`, `--gext`, `--table_name`. See each engine's `config.py` / `config_jaxley.py` for all options and the condition tables.

### NEURON + CoreNEURON (reference engine)

```bash
cd "$PROJECT_ROOT/NEURON-implementation"

# CPU, CoreNEURON, 8 MPI ranks (adjust -n to your physical cores)
mpiexec -n 8 nrniv -mpi -python SoplataNet.py --coreneuron

# Another condition / stimulus
mpiexec -n 8 nrniv -mpi -python SoplataNet.py --coreneuron --condition propofol_mostly_c --stim_type sync --stim_start 9000

# GPU (requires build 4B and a CoreNEURON compile)
mpiexec -n 1 nrniv -mpi -python SoplataNet.py --coreneuron --gpu --duration 15000

# Voltage traces (plain NEURON only; recompile first with: rm -rf x86_64 && nrnivmodl mod-files)
mpiexec -n 8 nrniv -mpi -python SoplataNet.py --record_voltages
```

NEURON-only flags: `--coreneuron`, `--gpu`, `--gKLeak`. Default seed: 64. Results are bitwise identical for the same seed **and** the same number of MPI ranks.

### Brian2

```bash
cd "$PROJECT_ROOT/Brian2-implementation"
python KopellNet.py                                   # propofol, 4 OpenMP threads (default)
python KopellNet.py --condition cortex_only_swo --openmp_threads 2
python KopellNet.py --condition wake --openmp_threads 1   # single-threaded (best for sweeps)
python KopellNet.py --gpu                             # NVIDIA GPU via brian2cuda (Step 5)
```

Brian2-only flags: `--openmp_threads` (default 4), `--gpu`. Default seed: 151.

### Jaxley

```bash
cd "$PROJECT_ROOT/Jaxley-implementation"
python run_simulation.py --gpu                        # propofol on GPU
python run_simulation.py                              # CPU
python run_simulation.py --small --duration 2000      # tiny network (Npy=10, Ninh=Ntc=Nre=2) for debugging
python run_simulation.py --gpu --record_voltages
```

Jaxley-only flags: `--gpu`, `--tpu`, `--small`. Default seed: 69.

---

## Batch Experiments (Figures 4-5, Tables 1-2)

Each engine directory has the same set of helpers (run them **from that directory**; `chmod +x *.sh` if needed). NEURON shown; Brian2 and Jaxley are analogous.

```bash
cd "$PROJECT_ROOT/NEURON-implementation"

# Tables 1 & 2: 1,340 jobs over the gPY × gTC grid and random seeds
./generate_parameter_sweep.sh          # → jobs_list.txt (NEURON: 4 MPI ranks per job)
./run_tables.sh                        # GNU Parallel; edit CONCURRENT_JOBS (≈ physical cores / 4 − 1)

# Figures 4 & 5: 300 sync/desync perturbations, stim_start 7500…14900 ms
./generate_perturbations.sh            # → perturbations_list.txt (1 rank per job)
./run_perturbations_parallel.sh        # nproc concurrent jobs
# or: ./run_perturbations_serial.sh    # one at a time, 8 ranks each
# or (GPU): ./run_perturbations_neuron_gpu --jobs 24 --background --log perturbations_neuron_gpu.log
```

Notes:
- The Jaxley job lists use `--gpu`; the Brian2/Jaxley GPU drivers are `run_perturbations_brian2_gpu` and `run_perturbations_jaxley_gpu` (same `--jobs/--background/--log/--seed` options).
- Only run one compute-heavy batch at a time per machine.

---

## Generating Figures & Analysis

All engines save spike times, EEG, (optionally) voltages and micro-variables as `.pkl` files under `results/data/<CONDITION>/<stim>/`. The shared scripts below must be run **from `PROJECT_ROOT`**; they default to `NEURON-implementation`, so pass `--engine Brian2-implementation` or `--engine Jaxley-implementation` to analyze the other engines.

#### `analysis.py` → Figures 2 & 3

Butterworth band-pass filtering, Welch PSD and multitaper spectrograms (MNE). Output goes to `<engine>/results/figures/<CONDITION>/`: full EEG overview, zoomed raster, spectrogram (Fig. 2) and I-/C-state micro-variables, rasters and filtered EEG (Fig. 3). Fig. 3 voltage panels need a `--record_voltages` run.

```bash
cd "$PROJECT_ROOT"
python Analysis_Pipeline/analysis.py
python Analysis_Pipeline/analysis.py --engine Brian2-implementation
```

#### `analyze_perturbations.py` → Figures 4 & 5

Computes the delta/beta ratio from pyramidal spikes and classifies each window as C- or I-state with a Gaussian HMM trained on a reference propofol run. Output: stacked bar charts of C→I / I→C conversion after sync/desync inputs.

```bash
cd "$PROJECT_ROOT"
python Analysis_Pipeline/analyze_perturbations.py
# or pick the reference run explicitly:
python Analysis_Pipeline/analyze_perturbations.py --ref sim_data_propofol_YYYYMMDD_HHMMSS.pkl
```

#### `analyze_tables.py` → Tables 1 & 2

Scores every file of the `tables_propofol` sweep with the same HMM and prints mean ± std of C-/I-state occupancy across seeds for the `gPY` × `gTC` grid.

```bash
cd "$PROJECT_ROOT"
python Analysis_Pipeline/analyze_tables.py
```

> **Reference run for the HMM:** the HMM is trained on a 30 s `propofol` / `no_stimulus` run from `<engine>/results/data/propofol/no_stimulus/`. By default the scripts use the most recent `sim_data_propofol_*.pkl` there; `--ref <file name>` selects a specific one. So run a baseline simulation first (e.g. `mpiexec -n 8 nrniv -mpi -python SoplataNet.py --coreneuron` in `NEURON-implementation/`). The trained HMM is cached in `<engine>/results/models/hmm_model.pkl` and reused, so both scripts score with the same model. Delete the cache to retrain.

> **Note on automation:** The original DynaSim code generates simulation files but relies on manual scoring of I-state and C-state percentages. Here, both states are scored automatically using an HMM trained and parameter-tuned on a standard propofol simulation from the paper.

#### Cross-framework and comparison figures

```bash
cd "$PROJECT_ROOT"
python Analysis_Pipeline/generate_cross_framework_figure.py        # NEURON vs Brian2 vs Jaxley (needs a propofol run in each)
python Analysis_Pipeline/generate_qualitative_comparison_figure.py
python Analysis_Pipeline/generate_summary_table.py                 # → figures/summary_table.{md,tex}
python Analysis_Pipeline/state_scorer_comparison.py                # HMM vs TC-gap state scorer
```

These pick the most recent `sim_data_propofol_*.pkl` of each engine and write to `Analysis_Pipeline/figures/`.

---

## Parameter Optimization (GA & Gradient Descent)

`optimization/` fits 5 free synaptic conductances (`gAMPA_PY_IN`, `gGABAA_IN_PY`, `gAMPA_TC_IN`, `gAMPA_TC_PY`, `gAMPA_PY_PY`, in log10 S/cm²) to spike-rate and EEG targets in fixed I-state (7.5-10 s) and C-state (20-22.5 s) windows of a 30 s simulation. All four drivers share one problem definition in `optimization_targets.py`. Full design notes: [`optimization/THALAMOCORTICAL_PROPOFOL_OPTIMIZATION_SUMMARY.md`](optimization/THALAMOCORTICAL_PROPOFOL_OPTIMIZATION_SUMMARY.md).

```bash
conda activate anesthesia
cd "$PROJECT_ROOT/optimization"
mkdir -p logs

# Genetic algorithm, NEURON (requires compiled x86_64/ in NEURON-implementation; add --coreneuron if compiled with -coreneuron)
nohup python -u optimize_neuron_ga.py --pop-size 64 --generations 30 --cores 40 --mpi-procs 2 --coreneuron > logs/neuron_ga.log 2>&1 &

# Genetic algorithm, Brian2
nohup python -u optimize_brian2_ga.py --pop-size 64 --generations 30 --openmp-threads 1 > logs/brian2_ga.log 2>&1 &

# Genetic algorithm, Jaxley (GPU-batched)
nohup python -u optimize_jaxley_ga.py --gpu --pop-size 48 --generations 24 > logs/jaxley_ga.log 2>&1 &

# Gradient descent (Adam) through Jaxley, tuned for a 6 GB GPU
nohup python -u optimize_jaxley_gd.py --gpu --iterations 24 --batch-size 4 --lr 0.025 > logs/jaxley_gd.log 2>&1 &

tail -f logs/jaxley_gd.log
```

Common GA flags: `--pop-size`, `--generations`, `--init-mode {perturbed,random}`, `--duration`, `--seed`, `--resume`, `--resume-from`, `--checkpoint-interval`, `--output DIR`, `--small`. GD extras: `--lr`, `--batch-size`, `--sigma`, `--tbptt-chunks`, `--clip-norm`, `--init-candidates`. Outputs (`history_*.pkl`, `archive_*.pkl`, `best_*.json`, `detailed_report_*.txt`, `*_log.csv`) go to `optimization/` unless `--output` is given.

Post-processing and tests:

```bash
cd "$PROJECT_ROOT/optimization"
python posthoc_validation.py --optimizer auto
python verify_optimization_consistency.py
python -m pytest test_features_numpy_unit.py test_features_unit.py test_state_detection.py
cd "$PROJECT_ROOT" && python Analysis_Pipeline/generate_ga_figures.py --optimizer gd   # neuron | brian2 | jaxley | gd
```

---

## Benchmarks

`Analysis_Pipeline/benchmarks/run_benchmarks.py` compiles the NEURON mechanisms and times all three engines (CPU threads/ranks and GPU), recording wall time, peak RAM and peak VRAM.

```bash
cd "$PROJECT_ROOT"
python Analysis_Pipeline/benchmarks/run_benchmarks.py --test          # quick CPU check
python Analysis_Pipeline/benchmarks/run_benchmarks.py --test-gpu      # quick GPU check
nohup python -u Analysis_Pipeline/benchmarks/run_benchmarks.py > benchmark_run.log 2>&1 &   # full sweep → full_benchmarks.json
python Analysis_Pipeline/benchmarks/plot_benchmarks.py                # → Analysis_Pipeline/figures/benchmark_figure.{png,pdf}
```

---

## Tutorial Notebooks

`jupyter-notebooks/` contains self-contained, step-by-step tutorials for each engine (`Tutorial_NEURON.ipynb`, `Tutorial_Brian2.ipynb`, `Tutorial_Jaxley.ipynb`). Locally:

```bash
conda activate anesthesia
cd "$PROJECT_ROOT/jupyter-notebooks"
jupyter notebook          # skip each notebook's Colab install cell
```

On Google Colab, the first cell installs the simulator with `pip`; for NEURON, clone the repository and `%cd` into `jupyter-notebooks/` first so `mod-files-notebook/` is available. See [`jupyter-notebooks/instructions.md`](jupyter-notebooks/instructions.md).

---

## Running Many GPU Jobs (NVIDIA MPS)

When running dozens of CoreNEURON-GPU / Jaxley jobs concurrently on one GPU (e.g. `run_perturbations_neuron_gpu -j 24`), the NVIDIA Multi-Process Service avoids context-switch overhead:

```bash
# Start
sudo nvidia-smi -i 0 -c EXCLUSIVE_PROCESS
export CUDA_VISIBLE_DEVICES=0
sudo CUDA_VISIBLE_DEVICES=0 nvidia-cuda-mps-control -d

# … run the GPU batch …

# Stop and restore the default compute mode
echo quit | sudo nvidia-cuda-mps-control
sudo nvidia-smi -i 0 -c DEFAULT
```

On the test server we had to bring the concurrency down step by step, from 300 to about 20-24 simultaneous jobs before the sweep ran reliably. Check `ulimit -n` if jobs fail with "too many open files".

---

## Troubleshooting

| Symptom | Fix |
|---|---|
| `ModuleNotFoundError: neuron` or an old pip NEURON is imported | `conda activate anesthesia`; check `echo $PYTHONPATH` contains `$CONDA_PREFIX/lib/python` (Step 4 hooks); `pip uninstall neuron` if a wheel is also installed |
| `nrnivmodl` cannot find libpython | Run `ls $NMODL_PYLIB`; the file name must match the env's Python version; re-create the activation hook |
| `argument not a density mechanism name` (or other unknown-mechanism errors) in `SoplataNet.py` | You are not in `NEURON-implementation/`, or `x86_64/` is missing/stale → `rm -rf x86_64 && nrnivmodl -coreneuron mod-files` |
| `--record_voltages` fails or records nothing | Voltage recording needs plain NEURON: `nrnivmodl mod-files` and run without `--coreneuron`/`--gpu` |
| CoreNEURON GPU run fails after code changes | Recompile mechanisms (`nrnivmodl -coreneuron mod-files`); confirm NEURON was built with 4B |
| `--coreneuron --gpu` fails on a NEURON built with 4A (no GPU support) | You are in the 4A (CPU) environment; `conda activate anesthesia-gpu` and recompile the mechanisms |
| `analyze_*.py`: "No cached HMM … and no reference simulation found" | Run a baseline `propofol` simulation for that engine first, or pass `--ref` |
| Brian2 build errors / stale code | Delete leftover `brian2_standalone_output_*` and `__pycache__` folders in `Brian2-implementation/` |
| JAX shows `backend: cpu` on a GPU machine | `nvidia-smi` must work; reinstall matching `jax`, `jaxlib` and `jax-cuda12-plugin` versions |
| JAX out-of-memory on a 6 GB GPU | Reduce `--batch-size` / `--pop-size`; run one GPU job at a time |
| `mpiexec` refuses to run as root / oversubscribes | Use a normal user; add `--bind-to none` when many jobs share cores (as in the job lists) |

---

## HPC Optimizations (CoreNEURON)

The NEURON engine is purpose-built for HPC environments with the following design decisions:

**Usage-Dependent Synaptic Depression (hybrid continuous + event-driven)**
The depressing synapses (`AMPAD`, `GABAAD`, `NMDAD`) combine two mechanisms. The gating variable (e.g. `sAMPA`) is a continuous ODE driven by the presynaptic voltage `v_pre`, which arrives through `pc.target_var`. The resource variable (`res_AMPA`, `res_GABAA`, `res_NMDA`) recovers continuously toward 1 (`res' = (1 - res) / tauRes`, `tauRes = 400 ms`). Each presynaptic spike, delivered as a `NetCon` event, scales it in `NET_RECEIVE` by `res = res * deprFactor` (`deprFactor = 0.9`). This matches the instantaneous `on_pre` depression in the Brian2 implementation. An alternative formulation that spreads the depression over a short `spike_activity` pulse inside the ODE (`release_time = 2·dt`) is kept, commented out, in each `.mod` file. Because the model mixes continuous voltage transfer with discrete events, use the fixed-step integrator (see [Key Observations](#key-observations)).

**Cell-Relative Stable RNG**
Random number generation uses the `Random123` generator keyed to stable `(Cell_GID, Synapse_ID)` tuples. Results are **mathematically deterministic and bitwise identical** provided the same number of MPI ranks (`nhost`) is used each time.

**SIMD & SoA Memory Layout**
Compiled with Structure of Arrays (SoA) layout and SIMD math optimizations (`-DNRN_ENABLE_MATH_OPT=ON`) to maximize CPU cache line efficiency. In practice, this yields nearly twice the throughput of a standard NEURON build.

**Clean Terminal Output**
`sys.stdout` silencing wrappers suppress C++ build banners while displaying a real-time simulation progress bar.

---

## Key Observations

A few non-obvious behaviors encountered during development that may save time for future contributors:

**CVode is incompatible with this model**
This model drives synapses via both continuous voltage transfer *and* discrete spike events simultaneously, which is an uncommon pattern in NEURON. When `ParallelContext` is active, CVode fails because it cannot synchronize variable-timestep voltage transfers across MPI ranks. CVode was found to work with either continuous *or* discrete transfer alone, but not both combined. Use the fixed `dt` integrator.

**`--record_voltages` and `--coreneuron` are mutually exclusive**
CoreNEURON is designed for memory efficiency and only transfers spike data back to NEURON. Voltage recording requires the standard NEURON backend. Recompile with `nrnivmodl mod-files` (no `-coreneuron`) and run without the `--coreneuron` flag when voltage traces are needed.

**MPI scaling and optimal core allocation**
NEURON with MPI provides superior single-simulation performance. Speedup scales roughly linearly with core count until voltage/spike transfer overhead across ranks dominates, typically around 8 cores for this model size. For parameter sweeps, running each simulation on 4-8 cores and distributing jobs across the remaining cores via GNU Parallel is more efficient than saturating all cores on a single run. For example, on a 48-core machine: 11 simultaneous simulations × 4 cores each, with 4 cores reserved for OS buffer activity. Brian2 supports parallelization only via OpenMP, and scaling is poor with increasing thread count for individual simulations. For Brian2 parameter sweeps, omit OpenMP (`--openmp_threads 1`) and use GNU Parallel to distribute single-threaded jobs across all physical cores.

**GPU execution**
CoreNEURON-GPU (build 4B) and Jaxley (`--gpu`) both run the full model on NVIDIA GPUs; Jaxley additionally makes the model differentiable, which the gradient-descent optimizer relies on. See [Benchmarks](#benchmarks) for measured CPU/GPU throughput.

**Higher IN cell spike rate in Brian2**
With identical configuration, random seeds, and the `euler` solver, IN cells in Brian2 exhibit approximately twice the spike rate seen in NEURON. No numerical discrepancy source was identified, and the difference is likely attributable to architectural differences between the two simulators. If a closer match is required, apply an empirical scaling constant to the conductance of the AMPA synapses from `PYso→IN`.

---

## Key Issues in the Original DynaSim Code

Most published results appear correct; however, several errors in the original code and minor discrepancies with the paper were identified during replication:

**Critical bug in `netcon_nearest_neighbors`**
The original DynaSim function uses an `and` condition to compare pre- and postsynaptic population sizes in the initial `if` block. This produces an all-to-all connectivity matrix whenever the two populations differ in size. Changing the condition to `or` restores the nearest-neighbor algorithm described in the paper and is required to replicate the reported results.

**Fixed axial conductance between pyramidal compartments**
The original DynaSim code uses a fixed soma-dendrite axial conductance of 1.75 µS for all pyramidal cells. With this value (and the corrected connectivity), the propofol condition produces only an I-state with no C-state. The source paper by Benita et al. (2012), from which the cortical model was adapted, specifies that axial conductance varies normally across cells (σ = ±0.1 µS). Implementing this cell-to-cell variability restores the expected alternating C-state/I-state dynamics. The compartmental coupling equations in the supplementary material of Soplata et al. are also slightly incorrect.

**Discrepancy in Table 1 Poisson conductance**
The paper states that Poisson input conductance covaries with the AMPA conductances (`PYso→PYdr` and `TC→PYdr`) as propofol dose increases. Implementing this logic produced results inconsistent with the paper's hypothesis. As shown below (`tables_propofol_BAD`), C-state percentage *increases* with dose instead of decreasing, which is the opposite of the expected clinical trend:

```
TABLE 1 (BAD): varying Poisson conductance, as described in the paper
gTC = gPY   mean C-state %   std %
0.0020       28.66           25.23
0.0040       30.41           29.55
0.0060       29.23           29.62
0.0080       37.88           33.12
0.0100       50.90           28.47
0.0120       67.40           23.91     ← C-state increases with dose (wrong)
```

Table 2 in the paper uses a fixed Poisson conductance of 0.004 mS/cm². Applying a fixed value of 0.005 mS/cm² (the original propofol-state value) to *both* tables restores the expected behavior: the C-state proportion decreases monotonically with increasing dose:

```
TABLE 1 (CORRECTED): fixed Poisson conductance = 0.005 mS/cm²
gTC = gPY   mean C-state %   std %
0.0020       63.42           21.51
0.0040       36.55           29.90
0.0060       21.62           28.26
0.0080       12.71           22.01
0.0100        5.71           15.15
0.0120        2.87            9.55     ← C-state decreases with dose (correct)

TABLE 2 (CORRECTED): fixed Poisson conductance = 0.005 mS/cm²
gTC \ gPY    0.0040        0.0060        0.0080        0.0100
0.0040     38.7±29.9     32.7±33.9     24.2±27.1     22.1±28.2
0.0060     26.4±32.2     22.8±29.1     14.0±25.9     11.2±20.9
0.0080     20.0±28.4     10.8±20.0     14.5±22.5      7.0±13.7
0.0100     12.2±25.9      8.3±16.9      9.2±21.3      4.1±10.9
```

This suggests that the AMPA conductance change alone is sufficient to model propofol dose escalation, and that the Poisson conductance should be held fixed. Both datasets are included in the full-data archive (see Credits): `tables_propofol_BAD/` (varying Poisson, as described in the paper) and `tables_propofol/` (fixed Poisson at 0.005 mS/cm², corrected method).

---

## Credits

- Original paper: [Rapid thalamocortical network switching mediated by cortical synchronization underlies propofol-induced EEG signatures: a biophysical model](https://doi.org/10.1152/jn.00068.2022)
- Original DynaSim code: [soplata-2023-thalcort-code](https://github.com/asoplata/soplata-2023-thalcort-code)
- Simulators: [NEURON / CoreNEURON](https://github.com/neuronsimulator/nrn), [Brian2](https://briansimulator.org/) / [brian2cuda](https://github.com/brian-team/brian2cuda), [Jaxley](https://github.com/jaxleyverse/jaxley) on [JAX](https://github.com/jax-ml/jax)
- The model was translated from DynaSim to NEURON, Brian2 and Jaxley with new analysis and optimization scripts. Code refactoring and documentation were assisted by **Gemini Pro** along with some parts of this README ;)
- Complete model with data: [thalamocortical-propofol-soplata23-drive](https://drive.google.com/file/d/1dj6pCTzdF7-JF-nQTx-jgqLy_QSZEy24/view?usp=sharing)

---

## Author

**Virendra Patel**
Master of Science by Research (MSR), Electrical Engineering
Indian Institute of Technology (IIT) Delhi
*Focus: Computational Neuroscience, Biophysical Thalamocortical Modeling, Signal Processing, Machine Learning*

Feel free to open an issue or reach out directly if you encounter problems during installation or with the model itself.

---

## License

This project is licensed under the **MIT License**. See the [LICENSE](LICENSE) file for details.
