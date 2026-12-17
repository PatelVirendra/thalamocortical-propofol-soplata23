"""
Cell definitions for the Jaxley thalamocortical network.

Geometries exactly match the NEURON implementation (cells.py):
  - PYCell:  soma L=diam=69.1 µm, dend L=diam=105.5 µm
             Ra computed from seeded Gaussian coupling conductance G ~ N(1.75, 0.1²) µS
  - INCell:  soma L=diam=80 µm  (area = πx80² ≈ 20,106 µm²)
  - TCCell:  soma L=diam=sqrt(29000/π) ≈ 96.08 µm  (area = 29,000 µm²)
  - RECell:  soma L=diam=sqrt(14300/π) ≈ 67.47 µm  (area = 14,300 µm²)
"""

import math
import numpy as np
from jaxley.modules import Cell, Branch, Compartment
from channels_jaxley import INChannel, TCChannel, REChannel, PYsoChannel, PYdrChannel


def _compute_Ra_from_G(gid: int, seed: int) -> float:
    """
    Compute axial resistance Ra (Ω·cm) that yields a target coupling conductance.

    NEURON cells.py uses Random123(gid, 5, seed) to draw:
        G_target ~ Normal(mean=1.75 µS, var=0.01 µS²)

    Then Ra is computed to make the half-length conductance between soma mid
    and dend mid equal to G_target.

    For two cylindrical sections connected end-to-end (each has length=diam so r=L/2):
        R_total [MΩ] = Ra/(2πx100) x (L_soma/r_soma² + L_dend/r_dend²)
        G_target [µS] = 1 / R_total [MΩ]
    So:
        Ra = 1/G_target x 2πx100 / (L_soma/r_soma² + L_dend/r_dend²)
    """
    # Match NEURON Random123(id1, id2, seed) logic using Philox
    seq = np.random.SeedSequence((gid, 5, seed))
    rng = np.random.Generator(np.random.Philox(seq))
    G_target_uS = rng.normal(1.75, 0.1)
    G_target_uS = max(G_target_uS, 0.1)  # Clamp to positive

    L_soma = 69.1;  r_soma = L_soma / 2.0
    L_dend = 105.5; r_dend = L_dend / 2.0

    term_soma = L_soma / (r_soma ** 2)
    term_dend = L_dend / (r_dend ** 2)

    R_total_MOhm = 1.0 / G_target_uS
    Ra = R_total_MOhm * 2.0 * math.pi * 100.0 / (term_soma + term_dend)
    return Ra


class PYCell(Cell):
    """
    Multicompartment pyramidal cell.
    branch(0) = soma  (PYsoChannel)
    branch(1) = dend  (PYdrChannel, connected proximally to soma distal)
    """
    def __init__(self, gid: int = 0, seed: int = 101,
                 gKNa: float = 1.33e-3):
        soma_comp = Compartment()
        dend_comp = Compartment()

        soma_branch = Branch([soma_comp])
        dend_branch = Branch([dend_comp])

        soma_branch.set("length", 69.1)   # µm — matches NEURON PYCell.defineGeometry()
        soma_branch.set("radius", 69.1 / 2.0)

        dend_branch.set("length", 105.5)  # µm — matches NEURON PYCell.defineGeometry()
        dend_branch.set("radius", 105.5 / 2.0)

        # parents=[-1, 0]: dend connects to soma
        super().__init__([soma_branch, dend_branch], parents=[-1, 0])

        self.soma = self.branch(0)
        self.dend = self.branch(1)

        self.soma.insert(PYsoChannel(gKNa=gKNa))
        self.dend.insert(PYdrChannel())

        # Per-cell axial resistivity matching NEURON's Gaussian Ra calculation
        Ra = _compute_Ra_from_G(gid, seed)
        self.set("axial_resistivity", Ra)
        self.set("capacitance", 1.0)   # µF/cm²
        self.set("v", -68.0)


class INCell(Cell):
    """
    Inhibitory cortical interneuron — single soma compartment.
    Soma: L = diam = 80 µm  → area = π x 80² ≈ 20,106 µm²
    Matches NEURON INCell.defineGeometry(): self.soma.diam = self.soma.L = 80
    """
    def __init__(self):
        comp   = Compartment()
        branch = Branch([comp])
        branch.set("length", 80.0)
        branch.set("radius", 40.0)

        super().__init__([branch], parents=[-1])
        self.insert(INChannel())

        self.set("axial_resistivity", 100.0)
        self.set("capacitance", 1.0)
        self.set("v", -68.0)


class TCCell(Cell):
    """
    Thalamocortical relay cell — single soma compartment.
    NEURON: self.soma.L = self.soma.diam = np.sqrt(2.9e4 / np.pi)
    Area = 29,000 µm²  → L = diam ≈ 96.08 µm
    """
    _L = math.sqrt(2.9e4 / math.pi)  # ≈ 96.08 µm

    def __init__(self, gH: float = 0.005e-3, gKLeak: float = 0.0172e-3):
        comp   = Compartment()
        branch = Branch([comp])
        branch.set("length", self._L)
        branch.set("radius", self._L / 2.0)

        super().__init__([branch], parents=[-1])
        self.insert(TCChannel())

        # Override condition-dependent conductances
        self.set("TC_gH",     gH)
        self.set("TC_gKLeak", gKLeak)

        self.set("axial_resistivity", 100.0)
        self.set("capacitance", 1.0)
        self.set("v", -68.0)


class RECell(Cell):
    """
    Reticular thalamic cell — single soma compartment.
    NEURON: self.soma.L = self.soma.diam = np.sqrt(1.43e4 / np.pi)
    Area = 14,300 µm²  → L = diam ≈ 67.47 µm
    """
    _L = math.sqrt(1.43e4 / math.pi)  # ≈ 67.47 µm

    def __init__(self):
        comp   = Compartment()
        branch = Branch([comp])
        branch.set("length", self._L)
        branch.set("radius", self._L / 2.0)

        super().__init__([branch], parents=[-1])
        self.insert(REChannel())

        self.set("axial_resistivity", 100.0)
        self.set("capacitance", 1.0)
        self.set("v", -68.0)
