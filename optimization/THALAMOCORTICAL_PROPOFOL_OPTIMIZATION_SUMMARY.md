# Thalamocortical Propofol Model: Unified Optimization Architecture Summary
**Project:** Thalamocortical Propofol Anesthesia Computational Model (Soplata et al. 2017, 2023)  
**Location:** `/optimization/THALAMOCORTICAL_PROPOFOL_OPTIMIZATION_SUMMARY.md`  
**Scope:** Single Unified 30s Optimization Pipeline Across Jaxley (GA & GD), NEURON (GA), and Brian2 (GA)

---

## 1. Unified Pipeline Design

All 4 optimization drivers solve **one identical optimization problem** defined in `optimization/optimization_targets.py`:
- **Simulation Horizon:** `30000.0 ms` (`30.0 s`) at `dt = 0.01 ms`.
- **Canonical State Analysis Windows:**
  - **I-State Window (`I_WIN_MS`):** `(7500.0, 10000.0) ms`
  - **C-State Window (`C_WIN_MS`):** `(20000.0, 22500.0) ms`
- **NumPy / SciPy & JAX Numerical Parity:**
  - `features_numpy.py` (used by `optimize_neuron_ga.py` and `optimize_brian2_ga.py`) and `features_jaxley.py` (used by `optimize_jaxley_ga.py` and `optimize_jaxley_gd.py`) implement identical violation norms (`LIN`, `LOG`, `ORD`), identical weights, exact `scipy.signal.sosfiltfilt` odd reflection + steady-state `sosfilt_zi` initialization, and aligned window indexing.

---

## 2. Parameter Space (5 Free / 5 Frozen)

Conductances are parameterized in $\log_{10}(\text{S/cm}^2)$:

| Index | Parameter Name | Pathway | Published Default ($\log_{10}$) | Search Bounds (`PARAM_BOUNDS`) | Optimization Role |
|:---:|:---|:---|:---:|:---:|:---|
| **0** | `gAMPA_PY_IN` | PY → IN | `-3.0000` | `[-5.0, -2.0]` | **FREE** |
| **1** | `gGABAA_IN_PY` | IN → PY | `-4.0000` | `[-5.0, -3.0]` | **FREE** |
| **2** | `gAMPA_TC_IN` | TC → IN | `-4.0000` | `[-5.0, -3.0]` | **FREE** |
| **3** | `gAMPA_TC_PY` | TC → PY | `-5.3010` | `[-6.0, -4.0]` | **FREE** |
| **4** | `gAMPA_PY_PY` | PY → PY | `-5.3010` | `[-6.0, -4.0]` | **FREE** |
| **5** | `gAMPA_PY_TC` | PY → TC | `-3.3979` | `[-5.0, -3.0]` | **FROZEN** (default) |
| **6** | `gAMPA_PY_RE` | PY → RE | `-3.6990` | `[-5.0, -3.0]` | **FROZEN** (default) |
| **7** | `gAMPA_TC_RE` | TC → RE | `-3.3979` | `[-5.0, -3.0]` | **FROZEN** (default) |
| **8** | `gGABAA_RE_TC` | RE → TC | `-4.0000` | `[-5.0, -3.0]` | **FROZEN** (default) |
| **9** | `gGABAA_RE_RE` | RE → RE | `-4.0000` | `[-5.0, -3.0]` | **FROZEN** (default) |

---

## 3. Target Features & Loss Formulation

### Training Objective Terms (`OPTIMIZATION_FEATURES`)
1. **Point Target Spike Rates (`r_spikes`):** Matched against `ORIGINAL_MODEL_REF_RATES` (`PY_I=6.32`, `PY_C=7.46`, `IN_I=15.55`, `IN_C=29.95`, `TC_I=3.23`, `TC_C=16.22`, `RE_I=23.01`, `RE_C=49.30` Hz); L1 weights `w_I=1.5`, `w_C=1.5`, plus per-cell quadratic guardrail `w_quad=1.0`.
2. **Spectral Fast/Slow Ratio (`RMS_fast_slow`):** Fast (`8–20 Hz`) / Slow (`0.1–1 Hz`), `I` in `[0.05, 0.25]`, `C` in `[0.60, 1.40]`, LOG norm, `weight=2.0`.
3. **Slow-Wave Amplitude in I-State (`RMS_slow_I`):** `[250.0, 450.0] mV`, LOG norm, `weight=1.5`.
4. **Slow-Wave Amplitude in C-State (`RMS_slow_C`):** `[50.0, 150.0] mV`, LOG norm, `weight=1.5`.
5. **Inter-State Slow-Wave Ratio (`RMS_slow_I_C`):** `[2.5, 4.5]`, LOG norm, `weight=2.0`.

### Diagnostic / Validation-Only Metrics (`VALIDATION_FEATURES`, `weight = 0.0`)
Whole-simulation state detection (`state_detection.py`: `1500 ms` window, `200 ms` step, `200 ms` TC spike gap threshold, `600 ms` dwell debounce) computes:
- `state_C_fraction` (reference band `[0.25, 0.65]`, LIN norm)
- `n_transitions` (reference band `[1.0, 3.0]`, LIN norm)

These are reported in Table 4 (`[INFO]`) and `posthoc_validation.py` without contributing to `total_loss`, `max_v`, or gradients.

---

## 4. Optimizer Implementations & CLI Reference

### Genetic Algorithms (`optimize_neuron_ga.py`, `optimize_brian2_ga.py`, `optimize_jaxley_ga.py`)
- **Common CLI:** `--pop-size` (64), `--generations` (30), `--loss-threshold` (1.0), `--init-mode` (`perturbed`|`random`), `--duration` (30000.0), `--resume`, `--resume-from`, `--checkpoint-interval` (1), `--seed` (64), `--output`, `--small`.
- **Framework Flags:** NEURON keeps `--coreneuron`, `--workers`, `--mpi-procs`; Brian2 keeps `--workers`, `--openmp-threads`; Jaxley keeps `--gpu`.
- **Outputs (`X` = `neuron`, `brian2`, `jaxley`):** `history_X.pkl`, `archive_X.pkl`, `best_X.json`, `detailed_report_X.txt`, `ga_log_X.csv`.
- **Resumption:** Restores `stagnant_counter`, `best_fitness_history`, `next_population`, `archive`, and `incumbent_*` identically.

### Jaxley Gradient Descent (`optimize_jaxley_gd.py`)
- **Partitioned Scan over Continuous 30s EEG:**
  - Phase 1 (`0–7.5 s`) forward-only (`stop_gradient` EEG + TC spikes)
  - Phase 2 (`7.5–10.0 s`) differentiable I-window (`2-level nested @jax.checkpoint` over `50`-step sub-chunks, TC spike threshold `-15.0 mV`)
  - Phase 3 (`10.0–20.0 s`) forward-only
  - Phase 4 (`20.0–22.5 s`) differentiable C-window (`2-level nested @jax.checkpoint`)
  - Phase 5 (`22.5–30.0 s`) forward-only
- **6 GB VRAM Optimizations:** Nested 50-step checkpointing cuts peak ODE autodiff memory ~10×, and bit-packed `uint8` Poisson spike masks (`~53 MB`) with in-scan exponential decay replace the `~1.68 GB` `float32` stimulus array.
- **Optimizer:** Continuous Adam (`--lr` 0.002, global-norm gradient clipping `clip_by_global_norm(1.0)` + overshoot incumbent rollback/halving), full `opt_state` & `best_params_log10` restoration on `--resume`.
- **Outputs:** `history_gd.pkl`, `archive_gd.pkl`, `best_gd.json`, `detailed_report_gd.txt`, `gd_log.csv`.

---

## 5. Verification & Post-Hoc Tooling
- `optimization/verify_optimization_consistency.py`: Checks shared config consistency across all 4 drivers.
- `optimization/test_features_numpy_unit.py`, `optimization/test_features_unit.py`, `optimization/test_state_detection.py`: Unit & cross-backend NumPy/JAX parity suites.
- `optimization/compare_basins.py`: Pairwise dex distance comparison across the 5 free parameters.
- `optimization/posthoc_validation.py`: Summary markdown reports and convergence/parameter diagnostic plots.
- `Analysis_Pipeline/generate_ga_figures.py`: Publication Figure 5 & Figure 6 generator (`--optimizer neuron|brian2|jaxley|gd`).
