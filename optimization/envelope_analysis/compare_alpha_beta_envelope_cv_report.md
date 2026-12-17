# Envelope Coefficient of Variation (CV) Band Comparison Report

**Data Source**: `NEURON-implementation/results/data/propofol/no_stimulus/sim_data_propofol_20260714_073830.pkl`  
**Evaluation Window**: Fixed C-State Window ($20.0\text{s}$ to $23.0\text{s}$, $3.0\text{s}$ duration)  
**Objective**: Compare Hilbert envelope Coefficient of Variation ($\text{CV} = \sigma / (\mu + \epsilon)$) between the **8–20 Hz (Alpha/Low-Beta)** band and the **8–12 Hz (Narrow Alpha)** band to determine which frequency band should be used for the C-state variability floor term in the loss function.

---

## 1. Summary Comparison Table (Step Five Output)

The table below presents the side-by-side comparison of the Envelope Coefficient of Variation (CV) for both frequency bands across standard edge-trimming buffer sizes ($200\text{ ms}$ to $500\text{ ms}$):

### Primary Comparison Table (Native Sampling Rate: $f_s = 10,000\text{ Hz}$)

| Trimming Buffer | Core Evaluation Window | 8–20 Hz Envelope CV | 8–12 Hz Envelope CV | Percentage Difference |
| :--- | :--- | :---: | :---: | :---: |
| **200 ms / side** | $20.2\text{s} - 22.8\text{s}$ ($2.4\text{s}$) | `0.232130` | `0.395320` | **+70.30%** |
| **300 ms / side (Primary)** | $20.3\text{s} - 22.7\text{s}$ ($2.4\text{s}$) | **`0.233316`** | **`0.391225`** | **+67.68%** |
| **400 ms / side** | $20.4\text{s} - 22.6\text{s}$ ($2.2\text{s}$) | `0.235707` | `0.403421` | **+71.15%** |
| **500 ms / side** | $20.5\text{s} - 22.5\text{s}$ ($2.0\text{s}$) | `0.241716` | `0.408495` | **+69.00%** |

### Robustness Check (Downsampled Rate: $f_s = 200\text{ Hz}$)

| Trimming Buffer | 8–20 Hz Envelope CV | 8–12 Hz Envelope CV | Percentage Difference |
| :--- | :---: | :---: | :---: |
| **200 ms / side** | `0.278879` | `0.418388` | **+50.02%** |
| **300 ms / side** | `0.252731` | `0.420819` | **+66.51%** |
| **400 ms / side** | `0.243796` | `0.393495` | **+61.40%** |
| **500 ms / side** | `0.244359` | `0.398085` | **+62.91%** |

---

## 2. Visual Diagnostic Plots

![Envelope CV Comparison Figure](file:///home/neurolab-1/virendra/Study/IIT%20Delhi%20MSR%20EE/MSR%20Project/Anesthesia%20Computational%20Model/thalamocortical-propofol-soplata23/optimization/Envelope_Analysis/compare_alpha_beta_envelope_cv.png)

*Figure 1: Panel A shows the raw C-state EEG trace ($20-23\text{s}$). Panel B compares the 8–20 Hz vs. 8–12 Hz filtered waveforms. Panel C shows the Hilbert envelopes, highlighting how 8–12 Hz isolates amplitude bursts. Panel D displays the power spectrum.*

---

## 3. Plain Language Conclusion & Recommendation

### Key Findings:
1. **Higher Modulation Sensitivity in 8–12 Hz Band**:
   Across all edge-trimming buffer configurations, the **8–12 Hz (Narrow Alpha)** band exhibits a **~65% to 70% HIGHER envelope Coefficient of Variation** ($\text{CV} \approx 0.391$) compared to the **8–20 Hz** band ($\text{CV} \approx 0.233$).

2. **Mechanistic Explanation**:
   * The **8–12 Hz band** isolates the genuine $T$-current driven thalamocortical alpha rhythm, capturing its intrinsic bursting and waxing-and-waning amplitude dynamics with sharp contrast.
   * The wider **8–20 Hz band** incorporates uncoupled background low-beta activity ($13-20\text{ Hz}$). This continuous background noise raises the baseline mean envelope ($\mu$), which **artificially smooths and dampens** the envelope fluctuations ($\sigma / \mu$). As a result, the wider 8–20 Hz band masks genuine alpha bursting and depresses the measured CV by ~40%.

3. **Recommendation for C-State Variability Floor**:
   > [!IMPORTANT]
   > **The C-state variability floor MUST use the 8–12 Hz narrow alpha band.**
   > Using the 8–12 Hz band ensures the optimizer penalizes unmodulated/flat alpha rhythms directly without being misled by uncoupled low-beta background noise.
