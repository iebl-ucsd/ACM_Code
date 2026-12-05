"""Fibre geometry: the MRG morphological table, and 3-D placement along a polyline.

The diameter table is transcribed from MRGaxon.hoc (McIntyre, Richardson & Grill 2002,
J Neurophysiol 87:995-1006; ModelDB accession 3810, file MRGaxon.hoc, proc dependent_var).
It was downloaded and parsed in the session that generated this scaffold -- it is NOT
recalled from memory. Provenance tag: VERIFIED_SOURCE.

Accession re-checked against the ModelDB API (modeldb.science/api/v1/models/3810), which
returns "Spinal Motor Neuron (McIntyre et al 2002)". The number is confirmed, not quoted
from memory -- worth stating explicitly because an earlier draft of this project did carry
a fabricated ModelDB accession for a different mechanism.

Units throughout: length um, resistivity Ohm-cm, capacitance uF/cm2, conductance S/cm2.
"""
from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

# --- global MRG parameters (MRGaxon.hoc, proc model_globels) -------------------
PARALENGTH1 = 3.0        # um, MYSA length
NODELENGTH = 1.0         # um
SPACE_P1 = 0.002         # um, periaxonal space, MYSA
SPACE_P2 = 0.004         # um, periaxonal space, FLUT
SPACE_I = 0.004          # um, periaxonal space, STIN
RHOA = 0.7e6             # Ohm-um, axoplasmic resistivity
MYCM = 0.1               # uF/cm2 per lamella membrane
MYGM = 0.001             # S/cm2 per lamella membrane
V_REST_AXON = -80.0      # mV
CM_NODE = 2.0            # uF/cm2

# --- diameter-dependent table (MRGaxon.hoc, proc dependent_var) ----------------
MRG_TABLE = {
    5.7:  dict(g=0.605, axonD=3.4,  nodeD=1.9, paraD1=1.9, paraD2=3.4,  deltax=500,  paralength2=35, nl=80),
    7.3:  dict(g=0.630, axonD=4.6,  nodeD=2.4, paraD1=2.4, paraD2=4.6,  deltax=750,  paralength2=38, nl=100),
    8.7:  dict(g=0.661, axonD=5.8,  nodeD=2.8, paraD1=2.8, paraD2=5.8,  deltax=1000, paralength2=40, nl=110),
    10.0: dict(g=0.690, axonD=6.9,  nodeD=3.3, paraD1=3.3, paraD2=6.9,  deltax=1150, paralength2=46, nl=120),
    11.5: dict(g=0.700, axonD=8.1,  nodeD=3.7, paraD1=3.7, paraD2=8.1,  deltax=1250, paralength2=50, nl=130),
    12.8: dict(g=0.719, axonD=9.2,  nodeD=4.2, paraD1=4.2, paraD2=9.2,  deltax=1350, paralength2=54, nl=135),
    14.0: dict(g=0.739, axonD=10.4, nodeD=4.7, paraD1=4.7, paraD2=10.4, deltax=1400, paralength2=56, nl=140),
    15.0: dict(g=0.767, axonD=11.5, nodeD=5.0, paraD1=5.0, paraD2=11.5, deltax=1450, paralength2=58, nl=145),
    16.0: dict(g=0.791, axonD=12.7, nodeD=5.5, paraD1=5.5, paraD2=12.7, deltax=1500, paralength2=60, nl=150),
}
MRG_MIN_D, MRG_MAX_D = 5.7, 16.0
_KEYS = ("g", "axonD", "nodeD", "paraD1", "paraD2", "deltax", "paralength2", "nl")


def mrg_params(fiberD: float, allow_extrapolation: bool = False) -> dict:
    """Morphological parameters for a fibre of diameter `fiberD` (um).

    Exact table values for the nine tabulated diameters; linear interpolation in
    between (a modelling choice, not something MRG 2002 sanctions). Diameters outside
    5.7-16.0 um are EXTRAPOLATED and validated by nothing -- see VALUE_CHECKLIST G-3.
    """
    ds = np.array(sorted(MRG_TABLE))
    if fiberD in MRG_TABLE:
        out = dict(MRG_TABLE[fiberD])
    else:
        if (fiberD < MRG_MIN_D or fiberD > MRG_MAX_D) and not allow_extrapolation:
            raise ValueError(
                f"fiberD={fiberD} um is outside the MRG validated range "
                f"[{MRG_MIN_D}, {MRG_MAX_D}]. Pass allow_extrapolation=True and record "
                f"the decision in docs/VALUE_CHECKLIST.md."
            )
        out = {k: float(np.interp(fiberD, ds, [MRG_TABLE[d][k] for d in ds])) for k in _KEYS}
        out["nl"] = max(1.0, out["nl"])
    out["fiberD"] = float(fiberD)
    out["extrapolated"] = not (MRG_MIN_D <= fiberD <= MRG_MAX_D)
    # derived quantities, MRGaxon.hoc proc dependent_var
    out["Rpn0"] = (RHOA * 0.01) / (math.pi * (((out["nodeD"] / 2) + SPACE_P1) ** 2 - (out["nodeD"] / 2) ** 2))
    out["Rpn1"] = (RHOA * 0.01) / (math.pi * (((out["paraD1"] / 2) + SPACE_P1) ** 2 - (out["paraD1"] / 2) ** 2))
    out["Rpn2"] = (RHOA * 0.01) / (math.pi * (((out["paraD2"] / 2) + SPACE_P2) ** 2 - (out["paraD2"] / 2) ** 2))
    out["Rpx"] = (RHOA * 0.01) / (math.pi * (((out["axonD"] / 2) + SPACE_I) ** 2 - (out["axonD"] / 2) ** 2))
    out["interlength"] = (out["deltax"] - NODELENGTH - 2 * PARALENGTH1 - 2 * out["paralength2"]) / 6.0
    if out["interlength"] <= 0:
        raise ValueError(f"fiberD={fiberD}: non-positive STIN length; the extrapolation is invalid here.")
    return out


@dataclass
class Polyline:
    """Ordered 3-D points (um) defining a fibre trajectory.

    `at(s)` returns xyz at arclength s (um) from the first point. Arclengths past the
    end are clamped, so an over-long cable trips an explicit length check rather than
    silently running off into a constant field.
    """

    pts: np.ndarray

    def __post_init__(self):
        self.pts = np.asarray(self.pts, dtype=float)
        if self.pts.ndim != 2 or self.pts.shape[1] != 3 or len(self.pts) < 2:
            raise ValueError("Polyline needs an (N>=2, 3) array of xyz points in um.")
        seg = np.linalg.norm(np.diff(self.pts, axis=0), axis=1)
        self.cum = np.concatenate([[0.0], np.cumsum(seg)])

    @property
    def length(self) -> float:
        return float(self.cum[-1])

    def at(self, s):
        s = np.clip(np.atleast_1d(np.asarray(s, dtype=float)), 0.0, self.length)
        return np.stack([np.interp(s, self.cum, self.pts[:, k]) for k in range(3)], axis=-1)

    @classmethod
    def straight(cls, start, direction, length_um):
        start = np.asarray(start, float)
        d = np.asarray(direction, float)
        return cls(np.stack([start, start + d / np.linalg.norm(d) * length_um]))

    @classmethod
    def bent(cls, start, mid, end):
        """Two-segment path -- use for the dorsal-root entry-zone bend."""
        return cls(np.stack([np.asarray(start, float), np.asarray(mid, float), np.asarray(end, float)]))


def dlambda_nseg(sec, freq_hz: float = 100.0, d_lambda: float = 0.1) -> int:
    """Odd nseg satisfying the d-lambda rule at `freq_hz` (Hines & Carnevale 1997)."""
    from neuron import h

    lam = h.lambda_f(freq_hz, sec=sec)
    return int((sec.L / (d_lambda * lam) + 0.9) // 2) * 2 + 1
