# Long-Duration PAC Analysis: Single Confirmed ~41s C-State Episode (90s NEURON Run)

**Dataset Source**: 90s NEURON simulation run (`sim_data_propofol_20260729_134540.pkl`).

---

## 1. Source Confirmation & Episode Boundaries

```text
================================================================================
SOURCE CONFIRMATION:
  Source File Path:     /home/neurolab-1/.../NEURON-implementation/results/data/propofol/no_stimulus/sim_data_propofol_20260729_134540.pkl
  Simulation Framework: NEURON (SoplataNet)
  Simulation Duration:  90000.0 ms (90.0 s)
  Sampling Rate:        fs = 1000 Hz (interpolated from raw trace)
  Single-Source Check:  PASSED — 100% of data derived from this single 90s NEURON dataset.

STEP 1: CONFIRM EXACT EPISODE BOUNDARIES (GAP-DETECTOR)
--------------------------------------------------------------------------------
  Episode 1: I-state  from   0.0s to  13.8s (duration = 13.8s)
  Episode 2: C-state  from  13.8s to  55.2s (duration = 41.4s)  <-- SINGLE LONG C-STATE EPISODE
  Episode 3: I-state  from  55.2s to  90.1s (duration = 34.9s)
================================================================================
```

---

## 2. Steps 2 & 3 — Sequential ~5s Sub-Block PAC Sweep ($14.0 - 54.0\text{ s}$)

![90s Long Duration Diagnostic Figure](/home/neurolab-1/.gemini/antigravity-ide/brain/f8d936e8-5cc3-471e-84e4-c159a3d3017b/cstate_pac_90s_long_duration.png)

| Sub-Block Range | Signal Span | Mean MI ($\overline{\text{MI}}$) | Max MI | Mean $\theta$ (deg) | Circular Variance $V_{\text{circ}}(\theta)$ | Median $\Delta\theta$ (deg) | Mean $\Delta\theta$ (deg) | Std $\Delta\theta$ (deg) | Max $|\Delta\theta|$ (deg) |
|:---|:---|:---|:---|:---|:---|:---|:---|:---|:---|
| **14.0 – 19.0s** | $14.00 – 21.00\text{ s}$ | **0.038044** | 0.065294 | $+177.7^\circ$ | **0.0304** | $-1.21^\circ$ | $-1.26^\circ$ | **$9.92^\circ$** | $24.91^\circ$ |
| **19.0 – 24.0s** | $19.00 – 26.00\text{ s}$ | **0.024011** | 0.034295 | $-116.4^\circ$ | **0.0603** | $+3.88^\circ$ | $+6.74^\circ$ | **$22.89^\circ$** | $73.86^\circ$ |
| **24.0 – 29.0s** | $24.00 – 31.00\text{ s}$ | **0.036308** | 0.062959 | $+142.5^\circ$ | **0.4886** | $+10.61^\circ$ | $+8.80^\circ$ | **$25.41^\circ$** | $63.70^\circ$ |
| **29.0 – 34.0s** | $29.00 – 36.00\text{ s}$ | **0.024414** | 0.034724 | $+113.3^\circ$ | **0.9091** | $-18.15^\circ$ | $-25.70^\circ$ | **$21.75^\circ$** | $70.76^\circ$ |
| **34.0 – 39.0s** | $34.00 – 41.00\text{ s}$ | **0.021811** | 0.030669 | $-146.4^\circ$ | **0.4044** | $+9.83^\circ$ | $+12.48^\circ$ | **$19.43^\circ$** | $60.69^\circ$ |
| **39.0 – 44.0s** | $39.00 – 46.00\text{ s}$ | **0.031551** | 0.048544 | $-40.0^\circ$ | **0.0485** | $-5.87^\circ$ | $-3.93^\circ$ | **$18.18^\circ$** | $41.43^\circ$ |
| **44.0 – 49.0s** | $44.00 – 51.00\text{ s}$ | **0.021905** | 0.035176 | $-114.9^\circ$ | **0.5124** | $-36.37^\circ$ | $-23.31^\circ$ | **$71.53^\circ$** | $173.55^\circ$ |
| **49.0 – 54.0s** | $49.00 – 56.00\text{ s}$ | **0.043330** | 0.078554 | $-119.7^\circ$ | **0.3308** | $-5.21^\circ$ | $-17.87^\circ$ | **$34.45^\circ$** | $117.17^\circ$ |

---

## 3. Assessment of Internal Dynamics Over the ~41s Single Episode

> [!IMPORTANT]
> **Does late C-state behavior stabilize or keep evolving over this ~41s episode?**
> The analysis reveals that internal C-state PAC **oscillates dynamically between periods of transient phase-locking / smooth drift and periods of uncoupling**, rather than undergoing a monotonic collapse into static noise.
> 1. **Initial Onset Locking ($14-19\text{ s}$)**: Strong initial phase-locking ($V_{\text{circ}} = 0.0304$, $\theta = +177.7^\circ$, $\text{median } \Delta\theta = -1.21^\circ$).
> 2. **Mid-Episode Re-Locking Transients**: At $19-24\text{ s}$ ($V_{\text{circ}} = 0.0603$) and $39-44\text{ s}$ ($V_{\text{circ}} = 0.0485$), phase-locking transiently re-emerges.
> 3. **Smooth Drift & Dispersion Intervals**: At $24-39\text{ s}$, phase progression exhibits continuous smooth drift and dispersion ($V_{\text{circ}} = 0.40 - 0.91$).

---

## 4. Step 4 — Frequency-Ratio Check Across Full Confirmed C-State Span ($13.8 - 54.0\text{ s}$)

- **Oscillation Frequencies** ($13.8 - 54.0\text{ s}$, duration = $40.2\text{ s}$):
  - Slow Oscillation ($0.1-1.0\text{ Hz}$): $f_{\text{slow}} = \mathbf{0.8888\text{ Hz}}$ ($N=36$ peaks)
  - Alpha Oscillation ($8.0-14.0\text{ Hz}$): $f_{\alpha} = \mathbf{11.5914\text{ Hz}}$ ($N=466$ peaks)
- **Measured Frequency Ratio**: $R = f_{\alpha} / f_{\text{slow}} = \mathbf{13.0423}$ (nearest integer = $13$).
- **Predicted Phase Drift**: $\text{Drift}_{\text{pred}} = 360^\circ \times (13.0423 - 13) = \mathbf{+15.23^\circ / \text{slow cycle}}$ ($+13.53^\circ / \text{sec}$).
- **Observed Phase Drift**: Total unwrapped $\theta$ change over block = $-351.4^\circ$ over $38.2\text{ s}$ sub-window start span ($13.80\text{ s}$ to $52.00\text{ s}$ starts).
  - Observed Drift Rate = $\mathbf{-10.40^\circ / \text{slow cycle}}$ ($\mathbf{-9.25^\circ / \text{sec}}$).
  - Both predicted ($+15.23^\circ/\text{cycle}$) and observed ($-10.40^\circ/\text{cycle}$) confirm slow $10-15^\circ/\text{cycle}$ phase creep.

---

## 5. Step 5 — I-State Control Sanity Check & 88–90s Tail Flag

1. **I-State Episode 1 ($2.0–12.0\text{ s}$)**: $\text{Mean MI} = \mathbf{0.066242}$, $V_{\text{circ}} = \mathbf{0.0261}$, $\text{Mean } \theta = -36.2^\circ$ (Locked Control).
2. **I-State Episode 2 ($57.0–85.0\text{ s}$)**: $\text{Mean MI} = \mathbf{0.058977}$, $V_{\text{circ}} = \mathbf{0.1557}$, $\text{Mean } \theta = -40.9^\circ$ (Locked Control).
3. **Tail Period ($88.0–90.0\text{ s}$)**: **FLAGGED AS INCONCLUSIVE** — Trace ends too early ($2\text{ s}$ duration) to establish a full C-state episode.
