"""
Synapses for the Jaxley thalamocortical network.

All synapse dynamics faithfully reproduce the NEURON .mod ODEs.

NEURON point-process current formula (nA):
    i_nA = (g [S/cm²] / normFactor) * s * (v_post - E) * 1e6 * area_post [cm²]
         = gS [µS] * s * (v_post - E)       where gS = g * area_post * 1e6 / normFactor

Jaxley convention: compute_current returns nA; Jaxley divides by area [µm²] * 1e-5
to convert to µA/cm². So we return nA directly, exactly matching NEURON.

Activation functions (from mod files):
  AMPA/GABAB thalamic:  alpha * (1 + tanh(v_pre/4)) * (1 - s) - s/tau
  AMPAD/GABAAD cortical: alpha / (1 + exp(-(v_pre - 20)/2)) - s/tau
  NMDAD:  x'=alphaX/(1+exp(-(v_pre-20)/2)) - x/tauX; s'=alphaS*x*(1-s) - s/tauS

Depression approximation (AMPAD, NMDAD, GABAAD):
  NEURON fires spike_activity=1 for release_time ms on each spike, during which
  the res variable evolves as: res' ≈ (deprFactor*res - res)/dt  i.e. res→res*deprFactor
  We approximate with: res' = (1-res)/tauRes - spike_sig*(1-deprFactor)*res/release_time
  where spike_sig = sigmoid(v_pre, threshold, k_steep).
"""

import jax.numpy as jnp
from jax import Array
from jaxley.synapses import Synapse
from jaxley.solver_gate import solve_gate_exponential

def safe_exp(x, max_value=20.0):
    return jnp.exp(jnp.minimum(x, max_value))

def _vtrap_neuron(x, y):
    u = x / y
    denom = 1.0 - safe_exp(-u)
    safe_denom = jnp.where(jnp.abs(u) < 1e-6, 1.0, denom)
    div_branch = x / safe_denom
    linear_branch = y * (1.0 + u / 2.0)
    return jnp.where(jnp.abs(u) < 1e-6, linear_branch, div_branch)

def _spike_sigmoid(v_pre, threshold=-25.0, k=1):
    """Smooth continuous spike detector matching NEURON CVode-compatible continuous depression logic."""
    return 1.0 / (1.0 + safe_exp(-(v_pre - threshold) / k))


# ---------------------------------------------------------------------------
# AMPA — thalamic, no depression  (AMPA.mod)
# sAMPA' = alpha*(1+tanh(v_pre/4))*(1-sAMPA) - sAMPA/tau
# i_nA   = gS_uS * sAMPA * (v_post - EAMPA)
# ---------------------------------------------------------------------------
class AMPASynapse(Synapse):
    """Non-depressing AMPA — for thalamic connections (TC→RE, RE→RE etc.)"""
    def __init__(self, name="AMPA"):
        super().__init__(name)
        p = self._name
        self.synapse_params = {
            f"{p}_gS":        0.0,   # µS  (= g[S/cm²] * area_post[cm²] * 1e6 / normFactor)
            f"{p}_e_syn":     1.0,   # mV  (EAMPA = 1 in NEURON AMPA.mod)
            f"{p}_alpha":     5.0,   # /ms
            f"{p}_tau":       2.0,   # ms
        }
        self.synapse_states = {f"{p}_s": 0.0}

    def update_states(self, states, dt, v_pre, v_post, params):
        p = self._name
        s = states[f"{p}_s"]
        act = params[f"{p}_alpha"] * (1.0 + jnp.tanh(v_pre / 4.0)) * (1.0 - s) - s / params[f"{p}_tau"]
        return {f"{p}_s": s + dt * act}

    def compute_current(self, states, v_pre, v_post, params):
        p = self._name
        return params[f"{p}_gS"] * states[f"{p}_s"] * (v_post - params[f"{p}_e_syn"])


# ---------------------------------------------------------------------------
# AMPAD — cortical depressing AMPA  (AMPAD.mod)
# sAMPA' = alpha/(1+exp(-(v_pre-20)/2)) - sAMPA/tau
# res'   = (1-res)/tauRes - spike*(1-deprFactor)*res/release_time
# i_nA   = gS_uS * res * sAMPA * (v_post - EAMPA)
# ---------------------------------------------------------------------------
class AMPADSynapse(Synapse):
    """Depressing AMPA — cortical connections PY→PY, PY→IN (AMPAD.mod)"""
    def __init__(self, name="AMPAD"):
        super().__init__(name)
        p = self._name
        self.synapse_params = {
            f"{p}_gS":          0.0,   # µS
            f"{p}_e_syn":       0.0,   # mV
            f"{p}_alpha":       3.48,  # /ms
            f"{p}_tau":         2.0,   # ms
            f"{p}_deprFactor":  0.9,
            f"{p}_tauRes":    400.0,   # ms
        }
        self.synapse_states = {
            f"{p}_s": 0.0,
            f"{p}_res": 0.9,
            f"{p}_v_pre_prev": -70.0,
        }

    def update_states(self, states, dt, v_pre, v_post, params):
        p = self._name
        s, res = states[f"{p}_s"], states[f"{p}_res"]
        v_pre_prev = states[f"{p}_v_pre_prev"]
        
        # Activation (AMPAD.mod Eq. 1): alpha/(1+exp(-(v_pre-20)/2))
        act = params[f"{p}_alpha"] / (1.0 + safe_exp(-(v_pre - 20.0) / 2.0))
        new_s = s + dt * (act - s / params[f"{p}_tau"])
        
        # Detect threshold crossing (-25 mV)
        spike_occurred = (v_pre >= -25.0) & (v_pre_prev < -25.0)
        
        # Recovery and depression
        rec = (1.0 - res) / params[f"{p}_tauRes"]
        new_res = jnp.where(
            spike_occurred,
            res * params[f"{p}_deprFactor"],
            res + dt * rec
        )
        
        return {
            f"{p}_s": new_s,
            f"{p}_res": jnp.clip(new_res, 0.0, 1.0),
            f"{p}_v_pre_prev": v_pre,
        }

    def compute_current(self, states, v_pre, v_post, params):
        p = self._name
        return params[f"{p}_gS"] * states[f"{p}_res"] * states[f"{p}_s"] * (v_post - params[f"{p}_e_syn"])


# ---------------------------------------------------------------------------
# NMDAD — cortical depressing NMDA  (NMDAD.mod)
# xNMDA' = alphaX/(1+exp(-(v_pre-20)/2)) - xNMDA/tauX
# sNMDA' = alphaS*xNMDA*(1-sNMDA) - sNMDA/tauS
# res'   same as AMPAD
# i_nA   = gS_uS * res * sNMDA * (v_post - ENMDA)   [no Mg block in NEURON version]
# ---------------------------------------------------------------------------
class NMDADSynapse(Synapse):
    """Depressing NMDA — cortical connections (NMDAD.mod)"""
    def __init__(self, name="NMDAD"):
        super().__init__(name)
        p = self._name
        self.synapse_params = {
            f"{p}_gS":          0.0,
            f"{p}_e_syn":       0.0,
            f"{p}_alphaS":      0.5,   # /ms
            f"{p}_tauS":      100.0,   # ms
            f"{p}_alphaX":      3.48,  # /ms
            f"{p}_tauX":        2.0,   # ms
            f"{p}_deprFactor":  0.9,
            f"{p}_tauRes":    400.0,
        }
        self.synapse_states = {
            f"{p}_s": 0.0,
            f"{p}_x": 0.0,
            f"{p}_res": 0.9,
            f"{p}_v_pre_prev": -70.0,
        }

    def update_states(self, states, dt, v_pre, v_post, params):
        p = self._name
        s, x, res = states[f"{p}_s"], states[f"{p}_x"], states[f"{p}_res"]
        v_pre_prev = states[f"{p}_v_pre_prev"]
        
        actX  = params[f"{p}_alphaX"] / (1.0 + safe_exp(-(v_pre - 20.0) / 2.0))
        new_x = x + dt * (actX - x / params[f"{p}_tauX"])
        new_s = s + dt * (params[f"{p}_alphaS"] * new_x * (1.0 - s) - s / params[f"{p}_tauS"])
        
        # Detect threshold crossing (-25 mV)
        spike_occurred = (v_pre >= -25.0) & (v_pre_prev < -25.0)
        
        # Recovery and depression
        rec   = (1.0 - res) / params[f"{p}_tauRes"]
        new_res = jnp.where(
            spike_occurred,
            res * params[f"{p}_deprFactor"],
            res + dt * rec
        )
        
        return {
            f"{p}_s": new_s,
            f"{p}_x": new_x,
            f"{p}_res": jnp.clip(new_res, 0.0, 1.0),
            f"{p}_v_pre_prev": v_pre,
        }

    def compute_current(self, states, v_pre, v_post, params):
        p = self._name
        return params[f"{p}_gS"] * states[f"{p}_res"] * states[f"{p}_s"] * (v_post - params[f"{p}_e_syn"])


# ---------------------------------------------------------------------------
# GABAAD — cortical depressing GABAA  (GABAAD.mod)
# sGABAA' = alpha/(1+exp(-(v_pre-20)/2)) - sGABAA/(tau*propoTauMult)
# res'    same as AMPAD
# i_nA    = gS_uS * propoCondMult * res * sGABAA * (v_post - EGABAA)
# ---------------------------------------------------------------------------
class GAABADSynapse(Synapse):
    """Depressing GABAA — cortical IN→PY, IN→IN (GABAAD.mod)"""
    def __init__(self, name="GABAAD"):
        super().__init__(name)
        p = self._name
        self.synapse_params = {
            f"{p}_gS":           0.0,
            f"{p}_e_syn":      -70.0,  # mV (EGABAA in GABAAD.mod)
            f"{p}_alpha":        1.0,  # /ms
            f"{p}_tau":          5.0,  # ms
            f"{p}_propoCondMult":1.0,
            f"{p}_propoTauMult": 1.0,
            f"{p}_deprFactor":   0.9,
            f"{p}_tauRes":     400.0,
        }
        self.synapse_states = {
            f"{p}_s": 0.0,
            f"{p}_res": 0.9,
            f"{p}_v_pre_prev": -70.0,
        }

    def update_states(self, states, dt, v_pre, v_post, params):
        p = self._name
        s, res = states[f"{p}_s"], states[f"{p}_res"]
        v_pre_prev = states[f"{p}_v_pre_prev"]
        
        act   = params[f"{p}_alpha"] / (1.0 + safe_exp(-(v_pre - 20.0) / 2.0))
        tau_eff = params[f"{p}_tau"] * params[f"{p}_propoTauMult"]
        new_s = s + dt * (act - s / tau_eff)
        
        # Detect threshold crossing (-25 mV)
        spike_occurred = (v_pre >= -25.0) & (v_pre_prev < -25.0)
        
        # Recovery and depression
        rec   = (1.0 - res) / params[f"{p}_tauRes"]
        new_res = jnp.where(
            spike_occurred,
            res * params[f"{p}_deprFactor"],
            res + dt * rec
        )
        
        return {
            f"{p}_s": new_s,
            f"{p}_res": jnp.clip(new_res, 0.0, 1.0),
            f"{p}_v_pre_prev": v_pre,
        }

    def compute_current(self, states, v_pre, v_post, params):
        p = self._name
        return (params[f"{p}_gS"] * params[f"{p}_propoCondMult"]
                * states[f"{p}_res"] * states[f"{p}_s"] * (v_post - params[f"{p}_e_syn"]))


# ---------------------------------------------------------------------------
# GABAA — thalamic non-depressing  (GABAA.mod)
# sGABAA' = alpha*(1+tanh(v_pre/4))*(1-sGABAA) - sGABAA/(tau*propoTauMult)
# i_nA    = gS_uS * propoCondMult * sGABAA * (v_post - EGABAA)
# ---------------------------------------------------------------------------
class GABAASynapse(Synapse):
    """Non-depressing GABAA — thalamic RE→RE, RE→TC (GABAA.mod)"""
    def __init__(self, name="GABAA"):
        super().__init__(name)
        p = self._name
        self.synapse_params = {
            f"{p}_gS":           0.0,
            f"{p}_e_syn":      -80.0,   # mV
            f"{p}_alpha":        2.0,   # /ms
            f"{p}_tau":          5.0,   # ms
            f"{p}_propoCondMult":1.0,
            f"{p}_propoTauMult": 1.0,
        }
        self.synapse_states = {f"{p}_s": 0.0}

    def update_states(self, states, dt, v_pre, v_post, params):
        p = self._name
        s = states[f"{p}_s"]
        act     = params[f"{p}_alpha"] * (1.0 + jnp.tanh(v_pre / 4.0)) * (1.0 - s)
        tau_eff = params[f"{p}_tau"] * params[f"{p}_propoTauMult"]
        return {f"{p}_s": s + dt * (act - s / tau_eff)}

    def compute_current(self, states, v_pre, v_post, params):
        p = self._name
        return (params[f"{p}_gS"] * params[f"{p}_propoCondMult"]
                * states[f"{p}_s"] * (v_post - params[f"{p}_e_syn"]))


# ---------------------------------------------------------------------------
# GABAB — thalamic  (GABAB.mod)
# rGABAB' = K1*2*(1+tanh(v_pre/4))*(1-rGABAB) - K2*rGABAB
# sGABAB' = K3*rGABAB - K4*sGABAB
# i_nA    = gS_uS * (s^4/(s^4+100)) * (v_post - EGABAB)
# ---------------------------------------------------------------------------
class GABABSynapse(Synapse):
    """GABAB — thalamic RE→TC (GABAB.mod)"""
    def __init__(self, name="GABAB"):
        super().__init__(name)
        p = self._name
        self.synapse_params = {
            f"{p}_gS":    0.0,
            f"{p}_e_syn":-95.0,
            f"{p}_K1":    0.5,    # /ms
            f"{p}_K2":    0.0012, # /ms
            f"{p}_K3":    0.18,   # /ms
            f"{p}_K4":    0.034,  # /ms
        }
        self.synapse_states = {f"{p}_r": 0.0, f"{p}_s": 0.0}

    def update_states(self, states, dt, v_pre, v_post, params):
        p = self._name
        r, s = states[f"{p}_r"], states[f"{p}_s"]
        Tmax = 2.0 * (1.0 + jnp.tanh(v_pre / 4.0))
        new_r = r + dt * (params[f"{p}_K1"] * Tmax * (1.0 - r) - params[f"{p}_K2"] * r)
        new_s = s + dt * (params[f"{p}_K3"] * new_r - params[f"{p}_K4"] * s)
        return {f"{p}_r": new_r, f"{p}_s": new_s}

    def compute_current(self, states, v_pre, v_post, params):
        p = self._name
        s = states[f"{p}_s"]
        return params[f"{p}_gS"] * (s**4 / (s**4 + 100.0)) * (v_post - params[f"{p}_e_syn"])


# ---------------------------------------------------------------------------
# IKNa — Pyramidal sodium-activated adaptation (IKNa.mod)
# Implemented as a self-synapse from Dendrite (pre) to Soma (post).
# ---------------------------------------------------------------------------
class IKNaSynapse(Synapse):
    """
    Sodium-activated Potassium current (IKNa) for Pyramidal cells.
    Connected from Dendrite (pre) to Soma (post) to access both voltages.
    """
    def __init__(self, name="IKNa"):
        super().__init__(name)
        p = self._name
        self.synapse_params = {
            f"{p}_gS":          0.0,    # gKNa in S/cm2 (scaled in network builder)
            f"{p}_e_syn":     -100.0,   # EKNa
            f"{p}_alphaNa":   10000.0,
            f"{p}_RPump":       0.018,
            f"{p}_eqNa":        9.5,
            f"{p}_mm":          1.0,
            f"{p}_phi_Na":      4.0,    # phi_Na for somatic hNa
            f"{p}_gNa_soma":    0.050,
            f"{p}_ENa_soma":    55.0,
            f"{p}_gNaP_dend":   0.0000686,
            f"{p}_ENaP_dend":   55.0,
            f"{p}_area_soma":   0.00015,
            f"{p}_area_dend":   0.00035,
        }
        self.synapse_states = {
            f"{p}_concNa": 12.0,
            f"{p}_hNa":    0.7,   # local state for somatic Na inactivation
        }

    def update_states(self, states, dt, v_pre, v_post, params):
        p = self._name
        concNa, hNa = states[f"{p}_concNa"], states[f"{p}_hNa"]
        
        # Somatic Na (using v_post)
        v_soma = v_post
        alphaM_Na = 0.1 * _vtrap_neuron(v_soma + 33.0, 10.0)
        betaM_Na  = 4.0 * safe_exp(-(v_soma + 53.7) / 12.0)
        Minf_Na   = alphaM_Na / (alphaM_Na + betaM_Na)
        alphaH_Na = 0.07 * safe_exp(-(v_soma + 50.0) / 10.0)
        betaH_Na  = 1.0  / (1.0 + safe_exp(-(v_soma + 20.0) / 10.0))
        iNa_soma = params[f"{p}_gNa_soma"] * (Minf_Na**3) * hNa * (v_soma - params[f"{p}_ENa_soma"])
        
        # Dendritic NaP (using v_pre)
        v_dend = v_pre
        Minf_NaP = 1.0 / (1.0 + safe_exp(-(v_dend + 55.7) / 7.7))
        iNaP_dend = params[f"{p}_gNaP_dend"] * (Minf_NaP**3) * (v_dend - params[f"{p}_ENaP_dend"])
        
        # Na concentration dynamics
        mm, eqNa = params[f"{p}_mm"], params[f"{p}_eqNa"]
        area_soma, area_dend = params[f"{p}_area_soma"], params[f"{p}_area_dend"]
        alphaNa, RPump = params[f"{p}_alphaNa"], params[f"{p}_RPump"]
        
        eqPump = (eqNa**3) / (eqNa**3 + (15.0 * mm)**3)
        pump   = (concNa**3) / (concNa**3 + (15.0 * mm)**3)
        d_concNa = -alphaNa * (area_soma * iNa_soma + area_dend * iNaP_dend) - RPump * (pump - eqPump)
        
        return {
            f"{p}_hNa": solve_gate_exponential(hNa, dt, params[f"{p}_phi_Na"] * alphaH_Na, params[f"{p}_phi_Na"] * betaH_Na),
            f"{p}_concNa": jnp.maximum(1e-9, concNa + dt * d_concNa),
        }

    def compute_current(self, states, v_pre, v_post, params):
        p = self._name
        concNa = states[f"{p}_concNa"]
        mm = params[f"{p}_mm"]
        # iKNa = gS * (0.37 / (1 + (38.7/concNa)^3.5)) * (v_post - EKNa)
        # Note: gS here is already absolute (µS) if set correctly in network builder.
        cond = (0.37 / (1.0 + (38.7 * mm / jnp.maximum(1e-9, concNa))**3.5))
        return params[f"{p}_gS"] * cond * (v_post - params[f"{p}_e_syn"])
