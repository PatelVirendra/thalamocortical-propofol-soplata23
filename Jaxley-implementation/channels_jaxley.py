"""
Channels for the Jaxley thalamocortical network.
Renamed from *Full to match cells_jaxley.py imports.
TC accepts condition-dependent gH/gKLeak.
"""

import jax.numpy as jnp
from jax import Array
from jaxley.channels import Channel
from jaxley.solver_gate import solve_gate_exponential

def safe_exp(x, max_value=20.0):
    return jnp.exp(jnp.minimum(x, max_value))

def _vtrap(x, y):
    u = x / y
    denom = safe_exp(u) - 1.0
    safe_denom = jnp.where(jnp.abs(u) < 1e-6, 1.0, denom)
    div_branch = x / safe_denom
    linear_branch = y * (1.0 - u / 2.0)
    return jnp.where(jnp.abs(u) < 1e-6, linear_branch, div_branch)

def _vtrap_neuron(x, y):
    u = x / y
    denom = 1.0 - safe_exp(-u)
    safe_denom = jnp.where(jnp.abs(u) < 1e-6, 1.0, denom)
    div_branch = x / safe_denom
    linear_branch = y * (1.0 + u / 2.0)
    return jnp.where(jnp.abs(u) < 1e-6, linear_branch, div_branch)


class INChannel(Channel):
    """IN.mod — Inhibitory cortical cell"""
    current_name = "i_INChannel"
    def __init__(self, name="IN"):
        self.current_is_in_mA_per_cm2 = True
        super().__init__(name)
        self.current_name = f"i_{self._name}"
        p = self._name
        self.channel_params = {
            f"{p}_gNa": 0.035, f"{p}_ENa": 55.0,
            f"{p}_gK":  0.009, f"{p}_EK":  -90.0,
            f"{p}_gl":  0.0001025, f"{p}_El": -63.8,
        }
        self.channel_states = {f"{p}_hNa": 0.7, f"{p}_nK": 0.13}

    def update_states(self, states, dt, v, params):
        p = self._name
        hNa, nK = states[f"{p}_hNa"], states[f"{p}_nK"]
        alpha_h = 0.35 * safe_exp(-(v + 58) / 20)
        beta_h  = 5.0 / (1.0 + safe_exp(-(v + 28) / 10))
        alpha_n = 0.05 * _vtrap_neuron(v + 34.0, 10.0)
        beta_n  = 0.625 * safe_exp(-(v + 44) / 80)
        return {f"{p}_hNa": solve_gate_exponential(hNa, dt, alpha_h, beta_h),
                f"{p}_nK":  solve_gate_exponential(nK,  dt, alpha_n, beta_n)}

    def compute_current(self, states, v, params):
        p = self._name
        hNa, nK = states[f"{p}_hNa"], states[f"{p}_nK"]
        alpha_m = 0.5 * _vtrap_neuron(v + 35.0, 10.0)
        beta_m  = 20.0 * safe_exp(-(v + 60) / 18)
        minf = alpha_m / (alpha_m + beta_m)
        iNa   = params[f"{p}_gNa"] * (minf**3) * hNa * (v - params[f"{p}_ENa"])
        iK    = params[f"{p}_gK"]  * (nK**4)   * (v - params[f"{p}_EK"])
        ileak = params[f"{p}_gl"]  * (v - params[f"{p}_El"])
        return iNa + iK + ileak


class TCChannel(Channel):
    """TC.mod — Thalamocortical relay cell. gH and gKLeak set per condition."""
    current_name = "i_TCChannel"
    def __init__(self, name="TC"):
        self.current_is_in_mA_per_cm2 = True
        super().__init__(name)
        self.current_name = f"i_{self._name}"
        p = self._name
        self.channel_params = {
            f"{p}_gNa": 0.090,    f"{p}_ENa": 50.0,    f"{p}_vShiftNa": -40.0,
            f"{p}_gK":  0.010,    f"{p}_EK":  -100.0,  f"{p}_vShiftK":  -25.0,
            f"{p}_gLeak": 0.00001, f"{p}_ELeak": -70.0,
            f"{p}_gKLeak": 0.0000172, f"{p}_EKLeak": -100.0,
            f"{p}_gT": 0.002,     f"{p}_vShiftT": 2.0,
            f"{p}_phiH": 3.73,    f"{p}_Ca_inf": 0.00024, f"{p}_tauR": 5.0,
            f"{p}_gH": 0.000005,  f"{p}_gInc": 2.0,    f"{p}_EH": -40.0,
            f"{p}_Cac": 0.002,    f"{p}_nca": 4.0,     f"{p}_k2": 0.0004,
            f"{p}_k4": 0.001,     f"{p}_PC": 0.007,    f"{p}_nexp": 1.0,
        }
        self.channel_states = {
            f"{p}_mNa": 0.00007, f"{p}_hNa": 0.8,
            f"{p}_nK":  0.00025, f"{p}_hT":  0.01,
            f"{p}_Open": 0.05,   f"{p}_Pone": 0.06,
            f"{p}_OpenLocked": 0.55, f"{p}_cai": 0.0003,
        }

    def update_states(self, states, dt, v, params):
        p = self._name
        mNa, hNa, nK = states[f"{p}_mNa"], states[f"{p}_hNa"], states[f"{p}_nK"]
        hT  = states[f"{p}_hT"]
        Open, Pone, OpenLocked = states[f"{p}_Open"], states[f"{p}_Pone"], states[f"{p}_OpenLocked"]
        cai = states[f"{p}_cai"]

        vNa = v - params[f"{p}_vShiftNa"]
        vK  = v - params[f"{p}_vShiftK"]
        vT  = v + params[f"{p}_vShiftT"]

        alphaM = 0.32 * _vtrap(13.0 - vNa, 4.0)
        betaM  = 0.28 * _vtrap(vNa - 40.0, 5.0)
        alphaH = 0.128 * safe_exp((17.0 - vNa) / 18.0)
        betaH  = 4.0 / (safe_exp((40.0 - vNa) / 5.0) + 1.0)
        alphaN = 0.032 * _vtrap(15.0 - vK, 5.0)
        betaN  = 0.5   * safe_exp((10.0 - vK) / 40.0)

        T_Hinf = 1.0 / (1.0 + safe_exp((vT + 81.0) / 4.0))
        tauH   = (30.8 + (211.4 + safe_exp((vT + 113.2) / 5.0)) /
                  (1.0 + safe_exp((vT + 84.0) / 3.2))) / params[f"{p}_phiH"]

        tauS = 20.0 + 1000.0 / (safe_exp((v + 71.5) / 14.2) + safe_exp(-(v + 89.0) / 11.6))
        Hinf = 1.0 / (1.0 + safe_exp((v + 75.0) / 5.5))
        alphaOpen = Hinf / tauS
        betaOpen  = (1.0 - Hinf) / tauS

        Minf = 1.0 / (1.0 + safe_exp(-(vT + 57.0) / 6.2))
        ET   = (1000.0 * 8.31441 * (273.15 + 36.0) / (2.0 * 96846.0)) * jnp.log(2.0 / jnp.maximum(1e-12, cai))
        iCa  = params[f"{p}_gT"] * (Minf**2) * hT * (v - ET)
        A    = 10000.0 / (2.0 * 96489.0)
        drive = jnp.where(-A * iCa <= 0.0, 0.0, -A * iCa)
        new_cai = cai + dt * (drive + (params[f"{p}_Ca_inf"] - cai) / params[f"{p}_tauR"])

        k2, Cac, nca = params[f"{p}_k2"], params[f"{p}_Cac"], params[f"{p}_nca"]
        k4, PC, nexp = params[f"{p}_k4"], params[f"{p}_PC"],  params[f"{p}_nexp"]

        return {
            f"{p}_mNa": solve_gate_exponential(mNa, dt, alphaM, betaM),
            f"{p}_hNa": solve_gate_exponential(hNa, dt, alphaH, betaH),
            f"{p}_nK":  solve_gate_exponential(nK,  dt, alphaN, betaN),
            f"{p}_hT":  jnp.clip(hT  + dt * (T_Hinf - hT) / tauH, 0.0, 1.0),
            f"{p}_Open":       jnp.clip(Open       + dt * (alphaOpen * (1.0 - Open - OpenLocked) - betaOpen * Open), 0.0, 1.0),
            f"{p}_Pone":       jnp.clip(Pone       + dt * (k2 * (jnp.maximum(1e-12, cai) / Cac)**nca * (1.0 - Pone) - k2 * Pone), 0.0, 1.0),
            f"{p}_OpenLocked": jnp.clip(OpenLocked + dt * (k4 * (jnp.maximum(1e-12, Pone) / PC)**nexp * Open - k4 * OpenLocked), 0.0, 1.0),
            f"{p}_cai": jnp.maximum(1e-12, new_cai),
        }

    def compute_current(self, states, v, params):
        p = self._name
        mNa, hNa, nK = states[f"{p}_mNa"], states[f"{p}_hNa"], states[f"{p}_nK"]
        hT, Open, OpenLocked, cai = (states[f"{p}_hT"], states[f"{p}_Open"],
                                      states[f"{p}_OpenLocked"], states[f"{p}_cai"])
        vT   = v + params[f"{p}_vShiftT"]
        Minf = 1.0 / (1.0 + safe_exp(-(vT + 57.0) / 6.2))
        ET   = (1000.0 * 8.31441 * (273.15 + 36.0) / (2.0 * 96846.0)) * jnp.log(2.0 / jnp.maximum(1e-12, cai))
        iNa   = params[f"{p}_gNa"]   * (mNa**3) * hNa * (v - params[f"{p}_ENa"])
        iK    = params[f"{p}_gK"]    * (nK**4)         * (v - params[f"{p}_EK"])
        ileak = params[f"{p}_gLeak"] * (v - params[f"{p}_ELeak"])
        ikleak= params[f"{p}_gKLeak"]* (v - params[f"{p}_EKLeak"])
        iCa   = params[f"{p}_gT"]    * (Minf**2) * hT  * (v - ET)
        iH    = params[f"{p}_gH"]    * (Open + params[f"{p}_gInc"] * OpenLocked) * (v - params[f"{p}_EH"])
        return iNa + iK + ileak + ikleak + iCa + iH


class REChannel(Channel):
    """RE.mod — Reticular thalamic cell"""
    current_name = "i_REChannel"
    def __init__(self, name="RE"):
        self.current_is_in_mA_per_cm2 = True
        super().__init__(name)
        self.current_name = f"i_{self._name}"
        p = self._name
        self.channel_params = {
            f"{p}_gNa":    0.200,  f"{p}_ENa":    50.0,   f"{p}_vShiftNa": 55.0,
            f"{p}_gK":     0.020,  f"{p}_EK":    -100.0,  f"{p}_vShiftK":  55.0,
            f"{p}_gLeak":  0.00005,f"{p}_ELeak": -90.0,
            f"{p}_gKLeak": 0.0,    f"{p}_EKLeak":-95.0,
            f"{p}_gT":     0.003,  f"{p}_ET":     120.0,  f"{p}_vShiftT":   4.0,
            f"{p}_phiM":   6.81,   f"{p}_phiH":   3.73,
        }
        self.channel_states = {
            f"{p}_mNa": 0.00002, f"{p}_hNa": 0.8,
            f"{p}_nK":  0.00015, f"{p}_mT":  0.01, f"{p}_hT": 0.6,
        }

    def update_states(self, states, dt, v, params):
        p = self._name
        mNa, hNa, nK = states[f"{p}_mNa"], states[f"{p}_hNa"], states[f"{p}_nK"]
        mT, hT = states[f"{p}_mT"], states[f"{p}_hT"]
        vNa = v + params[f"{p}_vShiftNa"]
        vK  = v + params[f"{p}_vShiftK"]
        vT  = v + params[f"{p}_vShiftT"]
        alphaM = 0.32 * _vtrap(13.0 - vNa, 4.0)
        betaM  = 0.28 * _vtrap(vNa - 40.0, 5.0)
        alphaH = 0.128 * safe_exp((17.0 - vNa) / 18.0)
        betaH  = 4.0 / (safe_exp((40.0 - vNa) / 5.0) + 1.0)
        alphaN = 0.032 * _vtrap(15.0 - vK, 5.0)
        betaN  = 0.5   * safe_exp((10.0 - vK) / 40.0)
        Minf   = 1.0 / (1.0 + safe_exp(-(vT + 50.0) / 7.4))
        tauM   = (3.0 + 1.0 / (safe_exp((vT + 25.0) / 10.0) + safe_exp(-(vT + 100.0) / 15.0))) / params[f"{p}_phiM"]
        Hinf   = 1.0 / (1.0 + safe_exp((vT + 78.0) / 5.0))
        tauH   = (85.0 + 1.0 / (safe_exp((vT + 46.0) / 4.0) + safe_exp(-(vT + 405.0) / 50.0))) / params[f"{p}_phiH"]
        return {
            f"{p}_mNa": solve_gate_exponential(mNa, dt, alphaM, betaM),
            f"{p}_hNa": solve_gate_exponential(hNa, dt, alphaH, betaH),
            f"{p}_nK":  solve_gate_exponential(nK,  dt, alphaN, betaN),
            f"{p}_mT":  jnp.clip(mT + dt * (Minf - mT) / tauM, 0.0, 1.0),
            f"{p}_hT":  jnp.clip(hT + dt * (Hinf - hT) / tauH, 0.0, 1.0),
        }

    def compute_current(self, states, v, params):
        p = self._name
        mNa, hNa, nK = states[f"{p}_mNa"], states[f"{p}_hNa"], states[f"{p}_nK"]
        mT, hT = states[f"{p}_mT"], states[f"{p}_hT"]
        iNa    = params[f"{p}_gNa"]   * (mNa**3) * hNa * (v - params[f"{p}_ENa"])
        iK     = params[f"{p}_gK"]    * (nK**4)         * (v - params[f"{p}_EK"])
        iLeak  = params[f"{p}_gLeak"] * (v - params[f"{p}_ELeak"])
        iKLeak = params[f"{p}_gKLeak"]* (v - params[f"{p}_EKLeak"])
        iCa    = params[f"{p}_gT"]    * (mT**2) * hT   * (v - params[f"{p}_ET"])
        return iNa + iK + iLeak + iKLeak + iCa


class PYsoChannel(Channel):
    """
    PYso.mod + IKNa.mod merged into a single Jaxley channel.
    concNa dynamics use ina_soma (this compartment) + iNaP_dend (passed as param placeholder).
    Since Jaxley cannot wire cross-compartment pointers, we carry concNa as a state
    and use the somatic iNa for the Na-influx term. The dendritic iNaP contribution
    is approximated using the dendritic voltage from the same cell (best approximation).
    """
    current_name = "i_PYsoChannel"
    def __init__(self, name="PYso", gKNa: float = 1.33e-3):
        self.current_is_in_mA_per_cm2 = True
        super().__init__(name)
        self.current_name = f"i_{self._name}"
        p = self._name
        self.channel_params = {
            f"{p}_gLeak":   0.0000667, f"{p}_ELeak":  -60.95,
            f"{p}_gNa":     0.050,     f"{p}_ENa":     55.0,  f"{p}_phi_Na": 4.0,
            f"{p}_gK":      0.0105,    f"{p}_EK":    -100.0,  f"{p}_phi_K":  4.0,
            f"{p}_gA":      0.001,     f"{p}_EA":    -100.0,  f"{p}_tauH":   15.0, f"{p}_phi_A": 1.0,
            f"{p}_gKS":     0.000576,  f"{p}_EKS":   -100.0,  f"{p}_phi_KS": 1.0,
            f"{p}_gKNa":    gKNa,      f"{p}_EKNa":  -100.0,
            f"{p}_mm":      1.0,
        }
        self.channel_states = {
            f"{p}_hNa":   0.7,
            f"{p}_nK":    0.05,
            f"{p}_hA":    0.1,
            f"{p}_mKS":   0.005,
        }
    def update_states(self, states, dt, v, params):
        p = self._name
        hNa, nK, hA, mKS = states[f"{p}_hNa"], states[f"{p}_nK"], states[f"{p}_hA"], states[f"{p}_mKS"]

        alphaH_Na = 0.07 * safe_exp(-(v + 50.0) / 10.0)
        betaH_Na  = 1.0  / (1.0 + safe_exp(-(v + 20.0) / 10.0))
        alphaM_K  = 0.01 * _vtrap_neuron(v + 34.0, 10.0)
        betaM_K   = 0.125* safe_exp(-(v + 44.0) / 25.0)
        Hinf_A    = 1.0  / (1.0 + safe_exp((v + 80.0) / 6.0))
        Minf_KS   = 1.0  / (1.0 + safe_exp(-(v + 34.0) / 6.5))
        tauM_KS   = 8.0  / (safe_exp(-(v + 55.0) / 30.0) + safe_exp((v + 55.0) / 30.0))

        return {
            f"{p}_hNa":   solve_gate_exponential(hNa, dt, params[f"{p}_phi_Na"] * alphaH_Na, params[f"{p}_phi_Na"] * betaH_Na),
            f"{p}_nK":    solve_gate_exponential(nK,  dt, params[f"{p}_phi_K"]  * alphaM_K,  params[f"{p}_phi_K"]  * betaM_K),
            f"{p}_hA":    jnp.clip(hA   + dt * params[f"{p}_phi_A"]  * (Hinf_A  - hA)  / params[f"{p}_tauH"], 0.0, 1.0),
            f"{p}_mKS":   jnp.clip(mKS  + dt * params[f"{p}_phi_KS"] * (Minf_KS - mKS) / tauM_KS, 0.0, 1.0),
        }

    def compute_current(self, states, v, params):
        p = self._name
        hNa, nK, hA, mKS = (states[f"{p}_hNa"], states[f"{p}_nK"],
                                       states[f"{p}_hA"],  states[f"{p}_mKS"])
        alphaM_Na = 0.1  * _vtrap_neuron(v + 33.0, 10.0)
        betaM_Na  = 4.0  * safe_exp(-(v + 53.7) / 12.0)
        Minf_Na   = alphaM_Na / (alphaM_Na + betaM_Na)
        Minf_A    = 1.0  / (1.0 + safe_exp(-(v + 50.0) / 20.0))
        iLeak = params[f"{p}_gLeak"] * (v - params[f"{p}_ELeak"])
        iNa   = params[f"{p}_gNa"]   * (Minf_Na**3) * hNa * (v - params[f"{p}_ENa"])
        iK    = params[f"{p}_gK"]    * (nK**4)             * (v - params[f"{p}_EK"])
        iA    = params[f"{p}_gA"]    * (Minf_A**3)  * hA  * (v - params[f"{p}_EA"])
        iKS   = params[f"{p}_gKS"]   * (mKS**3)            * (v - params[f"{p}_EKS"])
        return iLeak + iNa + iK + iA + iKS


class PYdrChannel(Channel):
    """PYdr.mod — Pyramidal dendritic compartment"""
    current_name = "i_PYdrChannel"
    def __init__(self, name="PYdr"):
        self.current_is_in_mA_per_cm2 = True
        super().__init__(name)
        self.current_name = f"i_{self._name}"
        p = self._name
        self.channel_params = {
            f"{p}_gLeak":   0.000005,  f"{p}_ELeak":  -60.95,
            f"{p}_gNaP":    0.0000686, f"{p}_ENaP":    55.0,
            f"{p}_gAR":     0.0000257, f"{p}_EAR":   -100.0,
            f"{p}_gKCa":    0.00057,   f"{p}_EKCa":  -100.0, f"{p}_KD": 30.0,
            f"{p}_gHVA":    0.00043,   f"{p}_EHVA":   120.0,
            f"{p}_tauCa":   150.0,     f"{p}_alphaCa":5000.0,
            f"{p}_areaDR":  0.00035,
        }
        self.channel_states = {f"{p}_CaBuffer": 0.001}

    def update_states(self, states, dt, v, params):
        p = self._name
        CaBuffer = states[f"{p}_CaBuffer"]
        Minf_HVA = 1.0 / (1.0 + safe_exp(-(v + 20.0) / 9.0))
        iHVA = params[f"{p}_gHVA"] * (Minf_HVA**2) * (v - params[f"{p}_EHVA"])
        d_Ca = (-params[f"{p}_alphaCa"] * params[f"{p}_areaDR"] * iHVA
                - CaBuffer / params[f"{p}_tauCa"])
        return {f"{p}_CaBuffer": jnp.maximum(1e-12, CaBuffer + dt * d_Ca)}

    def compute_current(self, states, v, params):
        p = self._name
        CaBuffer = states[f"{p}_CaBuffer"]
        Minf_NaP = 1.0 / (1.0 + safe_exp(-(v + 55.7) / 7.7))
        Hinf_AR  = 1.0 / (1.0 + safe_exp((v + 75.0)  / 4.0))
        Minf_HVA = 1.0 / (1.0 + safe_exp(-(v + 20.0) / 9.0))
        iLeak = params[f"{p}_gLeak"] * (v - params[f"{p}_ELeak"])
        iNaP  = params[f"{p}_gNaP"]  * (Minf_NaP**3)              * (v - params[f"{p}_ENaP"])
        iAR   = params[f"{p}_gAR"]   * Hinf_AR                     * (v - params[f"{p}_EAR"])
        iKCa  = params[f"{p}_gKCa"]  * (jnp.maximum(1e-12, CaBuffer) / (jnp.maximum(1e-12, CaBuffer) + params[f"{p}_KD"])) * (v - params[f"{p}_EKCa"])
        iHVA  = params[f"{p}_gHVA"]  * (Minf_HVA**2)              * (v - params[f"{p}_EHVA"])
        return iLeak + iNaP + iAR + iKCa + iHVA
