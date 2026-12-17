NEURON {
    POINT_PROCESS IKNa
    NONSPECIFIC_CURRENT iKNa  : Only iKNa affects postsynaptic v
    RANGE gKNa, EKNa, concNaIC, concNaNoiseIC, alphaNa, RPump, eqNa
    POINTER ina_soma, ina_dend  : Sodium current densities received from PYso and PYdr mechanisms
    RANGE area_soma, area_dend  : Compartment areas (cm2) set dynamically from Python
    RANGE concNa  : Sodium concentration state variable (exposed for initialization)
}

UNITS {
    (nA) = (nanoamp)
    (mA) = (milliamp)
    (mV) = (millivolt)
    (S) = (siemens)
    (molar) = (1/liter)
    (mM) = (millimolar)
    (uM) = (micromolar)
}

PARAMETER {
    gKNa = 0.00133 (S/cm2)
    EKNa = -100 (mV)
    concNaIC = 12 (mM)
    concNaNoiseIC = 3 (mM)
    alphaNa = 10000 (mM/mA/ms)  : Adjusted for NEURON units
    RPump = 0.018 (mM/ms)
    eqNa = 9.5 (mM)
    : Compartment areas (cm2); set dynamically from Python using segment.area() * 1e-8
    area_soma = 1.0 (cm2)
    area_dend = 1.0 (cm2)
    mm = 1 (mM)
}

ASSIGNED {
    v (mV)  : Postsynaptic voltage (soma, where IKNa is placed)
    iKNa (nA)  : Current affecting v (in nA for POINT_PROCESS)
    ina_soma (mA/cm2)
    ina_dend (mA/cm2)
    eqNaPumpTerm (1)   : Equilibrium pump term (computed once in INITIAL)
}

STATE {
    concNa (mM)  : Intracellular sodium concentration
}

INITIAL {
    : Initialize with default values (can be overridden by Python via syn.concNa = ...)
    concNa = concNa

    : Compute the equilibrium pump term once (it's constant)
    eqNaPumpTerm = pow(eqNa, 3) / (pow(eqNa, 3) + pow(15 * mm, 3))
}

BREAKPOINT {
    : Solve the sodium concentration ODE using derivimplicit (required for cubic pump term)
    SOLVE states METHOD derivimplicit

    : K(Na) current: depends on concNa and somatic voltage
    : Output in nA (POINT_PROCESS convention): multiply by 1e6 * area_soma to convert S/cm2 * mV to nA
    iKNa = gKNa * (0.37 / (1 + pow(38.7 * mm / concNa, 3.5))) * (v - EKNa) * 1e6 * area_soma
}

DERIVATIVE states {
    LOCAL pumpTerm, eqPumpTerm

    : Sodium concentration dynamics
    : Na+ influx from somatic Na channels (ina_soma) and dendritic persistent Na channels (ina_dend),
    : each scaled by their respective compartment area.
    : Pump term provides homeostatic restoration toward equilibrium concentration.
    eqPumpTerm = pow(eqNa, 3) / (pow(eqNa, 3) + pow(15 * mm, 3))
    pumpTerm = pow(concNa, 3) / (pow(concNa, 3) + pow(15 * mm, 3))

    concNa' = -alphaNa * (area_soma * ina_soma + area_dend * ina_dend) - RPump * (pumpTerm - eqPumpTerm)
}

COMMENT
================================================================================
IKNa - Sodium-dependent Potassium Current (Optimized Version)

This mechanism computes the K(Na) current based on intracellular sodium
concentration, which is modulated by Na+ influx through voltage-gated
and persistent sodium channels.

OPTIMIZATION:
In the previous version, this mechanism locally recalculated the somatic
Na+ current (using alphaM, betaM, Minf, hNalocal gating variables) and
the dendritic persistent Na+ current (using v_pre and Minf_NaP).
This was redundant since both currents are already computed by the PYso
and PYdr distributed mechanisms inserted into the soma and dendrite.

The optimized version uses two RANGE variables (ina_soma and ina_dend)
that receive the actual sodium current densities from PYso and PYdr
via NEURON's source_var/target_var parallel transfer mechanism.
This eliminates redundant gating calculations and ensures consistency
between the currents driving voltage and the currents driving sodium
concentration dynamics.

SOLVE METHOD:
Uses 'derivimplicit' instead of 'cnexp' because the concNa' equation
contains cubic terms that are not compatible with cnexp. The derivimplicit
method works well with CVode for complex, potentially stiff equations.

RANGE VARIABLES (ina_soma, ina_dend):
These receive sodium current densities from PYso.iNa and PYdr.iNaP
respectively, via source_var/target_var for MPI-safe parallel transfer.
Each is scaled by its compartment area (area_soma, area_dend) to compute
total Na+ influx into the intracellular pool.

USAGE IN PYTHON:
    # IKNa is created inside PYCell during cell construction
    ikna = h.IKNa(cell.soma(0.5))
    ikna.gKNa = config.current_state_params['gKNa']
    ikna.area_soma = cell.soma(0.5).area() * 1e-8  # um2 to cm2
    ikna.area_dend = cell.dend(0.5).area() * 1e-8  # um2 to cm2
    ikna.concNa = 12 + random * 3  # Initial sodium concentration

    # Wire sodium current densities via source_var/target_var
    pc.source_var(cell.soma(0.5)._ref_iNa_PYso, soma_ina_gid, sec=cell.soma)
    pc.source_var(cell.dend(0.5)._ref_iNaP_PYdr, dend_ina_gid, sec=cell.dend)
    pc.target_var(ikna, ikna._ref_ina_soma, soma_ina_gid)
    pc.target_var(ikna, ikna._ref_ina_dend, dend_ina_gid)

================================================================================
ENDCOMMENT
