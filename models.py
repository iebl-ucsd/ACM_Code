"""The model classes.

Two biophysical classes cover eight of the nine spinal elements; a third small class
covers the DRG (which needs a T-junction), and a fourth is the single-compartment patch
used for the operating-regime S-curve.

    MyelinatedAxon   MRG double cable          -> dr_afferent_Ia, dc_axon, lissauer_fiber,
                                                  vr_motor_axon, cauda_fiber
    CompactNeuron    soma + dends + AIS + axon -> motoneuron, dh_interneuron, iz_interneuron
    DRGNeuron        soma + stem + T-junction  -> drg_soma
    PatchModel       one isopotential segment  -> scurve_patch

Every model exposes the same interface, which is what the field/measure/validate layers
rely on:

    .sections      list of all nrn Sections
    .segxyz        list of (segment, xyz_um) for extracellular coupling
    .spike_site    segment used for spike detection
    .record_site   segment used for Vm recording
    .drive_site    segment for intracellular current injection
    .describe()    dict of geometry/electrical summary
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from neuron import h

from . import geom

h.load_file("stdrun.hoc")

MECH_AVAILABLE = {}


def check_mechanisms():
    """Populate MECH_AVAILABLE. Call after mechanisms are loaded (see loader.py)."""
    mt = h.MechanismType(0)
    names = []
    name = h.ref("")
    for i in range(int(mt.count())):
        mt.select(i)
        mt.selected(name)
        names.append(name[0])
    for m in ("axnode", "motoneuron", "pas", "extracellular", "hh"):
        MECH_AVAILABLE[m] = m in names
    return MECH_AVAILABLE


def _short_periaxonal(sec):
    """Make the extracellular layer-0 track e_extracellular exactly.

    Unmyelinated compartments have no periaxonal space, but NEURON's `extracellular`
    defaults (xg=1e9, xraxial=1e9) differ from the MRG values used in the axon. That
    mismatch makes layer-0 potential differ between compartments, which drives a real
    axial current in layer 0 -- so a spatially UNIFORM applied field produces a
    spurious transmembrane deflection at the junction. Shorting layer 0 removes it.
    """
    for seg in sec:
        seg.xraxial[0], seg.xg[0], seg.xc[0] = 1e9, 1e10, 0.0


class BaseModel:
    kind = "base"

    def __init__(self, name: str):
        self.name = name
        self.sections: list = []
        self.segxyz: list = []
        self.spike_site = None
        self.record_site = None
        self.drive_site = None
        self.meta: dict = {}

    # -- helpers ---------------------------------------------------------------
    def _place(self, sec, s0: float, path: geom.Polyline):
        """Assign xyz to each segment of `sec`, starting at arclength s0 along `path`."""
        for seg in sec:
            s = s0 + seg.x * sec.L
            self.segxyz.append((seg, path.at(s)[0]))
        return s0 + sec.L

    def total_length(self) -> float:
        return float(sum(s.L for s in self.sections))

    def nseg_total(self) -> int:
        return int(sum(s.nseg for s in self.sections))

    def describe(self) -> dict:
        d = dict(name=self.name, kind=self.kind, n_sections=len(self.sections),
                 n_segments=self.nseg_total(), total_length_um=round(self.total_length(), 1))
        d.update(self.meta)
        return d

    # -- resting state ---------------------------------------------------------
    #   (mechanism, conductance attr, reversal attr) -- searched in this order
    LEAKS = (("pas", "g", "e"), ("axnode", "gl", "el"),
             ("motoneuron", "gl", "el"), ("hh", "gl", "el"))

    def balance_rest(self, v_rest=None, celsius=37.0, max_shift_mV=60.0):
        """Adjust each compartment's leak reversal so net membrane current is zero at
        `v_rest`, making the model sit still with no stimulus.

        Why this is not optional: an unbalanced model drifts, and a drifting model
        fails the uniform-field null test for a reason that has nothing to do with the
        field -- it is simply firing on its own. Every spurious "activation" you then
        measure is the drift, not the stimulus. MRG axons are already balanced at
        -80 mV by construction; assembled grey-matter models are not.

        Method: finitialize, read the net membrane current with fast_imem, then set
        e_leak += i_net / g_leak. Shifts larger than `max_shift_mV` are reported --
        they mean the conductance set is far from equilibrium at your chosen v_rest
        and the fix is the parameters, not the reversal potential.
        """
        v_rest = self.v_rest if v_rest is None else v_rest
        h.celsius = celsius
        h.cvode.use_fast_imem(1)
        h.finitialize(v_rest)
        h.fcurrent()
        shifts = []
        for sec in self.sections:
            for mech, gname, ename in self.LEAKS:
                if not h.ismembrane(mech, sec=sec):
                    continue
                for seg in sec:
                    m = getattr(seg, mech)
                    g = getattr(m, gname)
                    if g <= 0:
                        continue
                    # i_membrane_ is nA; /area(um2)*100 -> mA/cm2
                    i = seg.i_membrane_ * 100.0 / seg.area()
                    new_e = getattr(m, ename) + i / g
                    shifts.append(abs(new_e - getattr(m, ename)))
                    setattr(m, ename, new_e)
                break
        self.meta["balanced_at_mV"] = float(v_rest)
        self.meta["max_leak_shift_mV"] = float(max(shifts)) if shifts else 0.0
        if shifts and max(shifts) > max_shift_mV:
            print(f"[{self.name}] WARNING: leak reversal shifted by "
                  f"{max(shifts):.1f} mV to balance at {v_rest} mV -- the conductance "
                  f"set is far from equilibrium there. Fix the parameters, not e_leak.")
        return self.meta["max_leak_shift_mV"]


# ---------------------------------------------------------------------------
class MyelinatedAxon(BaseModel):
    """MRG double-cable myelinated fibre (McIntyre, Richardson & Grill 2002).

    Geometry and passive parameters follow MRGaxon.hoc exactly (see geom.py).
    The only active mechanism is `axnode` at the nodes; myelin is represented by the
    second layer of NEURON's `extracellular` mechanism, which is what makes this a
    *double* cable and what gives the model its recovery cycle.

    `kinetics` selects the nodal parameter set:
        "motor"   -> AXNODE.mod as published (MRG 2002 is a motor axon model)
        "sensory" -> AXNODE.mod plus the overrides in `sensory_overrides`, which are
                     EMPTY by default. Populate them from Gaines et al. 2018
                     (J Comput Neurosci, PMID 29946922) before making any
                     sensory-vs-motor claim. See VALUE_CHECKLIST item M-7.
    """

    kind = "myelinated_axon"

    def __init__(self, name, fiberD=10.0, n_nodes=21, path=None, kinetics="motor",
                 sensory_overrides=None, allow_extrapolation=False, v_rest=None,
                 seal_distal_end=False):
        super().__init__(name)
        p = geom.mrg_params(fiberD, allow_extrapolation=allow_extrapolation)
        self.p = p
        self.fiberD = fiberD
        self.kinetics = kinetics
        self.n_nodes = n_nodes
        self.v_rest = geom.V_REST_AXON if v_rest is None else v_rest
        self.sensory_overrides = dict(sensory_overrides or {})

        self.nodes, self.mysa, self.flut, self.stin = [], [], [], []
        n_int = n_nodes - 1
        for i in range(n_nodes):
            s = h.Section(name=f"{name}_node{i}")
            s.nseg, s.diam, s.L = 1, p["nodeD"], geom.NODELENGTH
            s.Ra, s.cm = geom.RHOA / 10000.0, geom.CM_NODE
            s.insert("axnode")
            s.insert("extracellular")
            for seg in s:
                seg.xraxial[0], seg.xg[0], seg.xc[0] = p["Rpn0"], 1e10, 0.0
            self.nodes.append(s)
        for i in range(2 * n_int):
            s = h.Section(name=f"{name}_mysa{i}")
            s.nseg, s.diam, s.L = 1, fiberD, geom.PARALENGTH1
            s.Ra = geom.RHOA * (1 / (p["paraD1"] / fiberD) ** 2) / 10000.0
            s.cm = 2 * p["paraD1"] / fiberD
            s.insert("pas")
            for seg in s:
                seg.pas.g, seg.pas.e = 0.001 * p["paraD1"] / fiberD, self.v_rest
            s.insert("extracellular")
            for seg in s:
                seg.xraxial[0] = p["Rpn1"]
                seg.xg[0] = geom.MYGM / (p["nl"] * 2)
                seg.xc[0] = geom.MYCM / (p["nl"] * 2)
            self.mysa.append(s)
        for i in range(2 * n_int):
            s = h.Section(name=f"{name}_flut{i}")
            s.nseg, s.diam, s.L = 1, fiberD, p["paralength2"]
            s.Ra = geom.RHOA * (1 / (p["paraD2"] / fiberD) ** 2) / 10000.0
            s.cm = 2 * p["paraD2"] / fiberD
            s.insert("pas")
            for seg in s:
                seg.pas.g, seg.pas.e = 0.0001 * p["paraD2"] / fiberD, self.v_rest
            s.insert("extracellular")
            for seg in s:
                seg.xraxial[0] = p["Rpn2"]
                seg.xg[0] = geom.MYGM / (p["nl"] * 2)
                seg.xc[0] = geom.MYCM / (p["nl"] * 2)
            self.flut.append(s)
        for i in range(6 * n_int):
            s = h.Section(name=f"{name}_stin{i}")
            s.nseg, s.diam, s.L = 1, fiberD, p["interlength"]
            s.Ra = geom.RHOA * (1 / (p["axonD"] / fiberD) ** 2) / 10000.0
            s.cm = 2 * p["axonD"] / fiberD
            s.insert("pas")
            for seg in s:
                seg.pas.g, seg.pas.e = 0.0001 * p["axonD"] / fiberD, self.v_rest
            s.insert("extracellular")
            for seg in s:
                seg.xraxial[0] = p["Rpx"]
                seg.xg[0] = geom.MYGM / (p["nl"] * 2)
                seg.xc[0] = geom.MYCM / (p["nl"] * 2)
            self.stin.append(s)

        # MRGaxon.hoc connectivity
        for i in range(n_int):
            self.mysa[2 * i].connect(self.nodes[i](1))
            self.flut[2 * i].connect(self.mysa[2 * i](1))
            self.stin[6 * i].connect(self.flut[2 * i](1))
            for k in range(1, 6):
                self.stin[6 * i + k].connect(self.stin[6 * i + k - 1](1))
            self.flut[2 * i + 1].connect(self.stin[6 * i + 5](1))
            self.mysa[2 * i + 1].connect(self.flut[2 * i + 1](1))
            self.nodes[i + 1].connect(self.mysa[2 * i + 1](1))

        if kinetics == "sensory":
            self.apply_kinetics(self.sensory_overrides)

        # ordered section list along the fibre, for placement
        ordered = [self.nodes[0]]
        for i in range(n_int):
            ordered += [self.mysa[2 * i], self.flut[2 * i]] + self.stin[6 * i:6 * i + 6] + \
                       [self.flut[2 * i + 1], self.mysa[2 * i + 1], self.nodes[i + 1]]
        self.sections = ordered
        self.ordered = ordered

        self.path = path or geom.Polyline.straight([0, 0, 0], [1, 0, 0], self.total_length())
        if self.path.length < self.total_length() - 1e-6:
            raise ValueError(
                f"{name}: trajectory is {self.path.length:.0f} um but the fibre is "
                f"{self.total_length():.0f} um. Lengthen the polyline: a clamped path "
                f"would put the distal fibre in a constant field.")
        s0 = 0.0
        for sec in ordered:
            s0 = self._place(sec, s0, self.path)

        self.spike_site = self.nodes[-1](0.5)
        self.record_site = self.nodes[n_nodes // 2](0.5)
        self.drive_site = self.nodes[n_nodes // 2](0.5)
        self.seal_distal_end = seal_distal_end
        self.meta = dict(fiberD_um=fiberD, n_nodes=n_nodes, kinetics=kinetics,
                         internodal_length_um=p["deltax"], nodeD_um=p["nodeD"],
                         extrapolated_geometry=bool(p["extrapolated"]),
                         sensory_overrides_applied=bool(self.sensory_overrides))

    def apply_kinetics(self, overrides: dict):
        for k, v in (overrides or {}).items():
            for s in self.nodes:
                for seg in s:
                    setattr(seg.axnode, k, v)

    def node_arclengths(self):
        pos, s0 = [], 0.0
        for sec in self.ordered:
            if sec in self.nodes:
                pos.append(s0 + sec.L / 2)
            s0 += sec.L
        return np.array(pos)


# ---------------------------------------------------------------------------
class CompactNeuron(BaseModel):
    """Grey-matter neuron: soma + equivalent dendrites + AIS + short myelinated axon.

    The axon is NOT optional. Aberra, Peterchev & Grill 2018 (PMID 30127100) found
    that for compact neurons in an extracellular field the axon, not the soma,
    sets the activation threshold -- a soma-only model gives both the wrong threshold
    and the wrong time-constant dependence. `spike_origin()` reports where the spike
    actually started, and the validation battery requires that it be reported.
    """

    kind = "compact_neuron"

    def __init__(self, name, soma_L=50.0, soma_diam=50.0, n_dend=6, dend_L=500.0,
                 dend_diam=3.0, ais_L=20.0, ais_diam=2.0, n_axon_nodes=5,
                 axon_fiberD=8.7, soma_mech="motoneuron", soma_params=None,
                 dend_gpas=1e-4, dend_epas=-70.0, Ra=70.0, cm=1.0, v_rest=-70.0,
                 soma_xyz=(0.0, 0.0, 0.0), dend_axis=(0.0, 0.0, 1.0),
                 axon_dir=(1.0, 0.0, 0.0), allow_extrapolation=False, balance=True):
        super().__init__(name)
        self.v_rest = v_rest
        soma_xyz = np.asarray(soma_xyz, float)
        dend_axis = np.asarray(dend_axis, float) / np.linalg.norm(dend_axis)
        axon_dir = np.asarray(axon_dir, float) / np.linalg.norm(axon_dir)

        self.soma = h.Section(name=f"{name}_soma")
        self.soma.L, self.soma.diam, self.soma.Ra, self.soma.cm = soma_L, soma_diam, Ra, cm
        self.soma.nseg = 1
        if soma_mech == "motoneuron":
            self.soma.insert("motoneuron")
        elif soma_mech == "hh":
            self.soma.insert("hh")
        else:
            raise ValueError(f"unknown soma_mech {soma_mech!r}")
        self.soma.insert("extracellular")
        _short_periaxonal(self.soma)
        for k, v in (soma_params or {}).items():
            for seg in self.soma:
                setattr(getattr(seg, soma_mech), k, v)

        self.dends = []
        for i in range(n_dend):
            d = h.Section(name=f"{name}_dend{i}")
            d.L, d.diam, d.Ra, d.cm = dend_L, dend_diam, Ra, cm
            d.insert("pas")
            d.insert("extracellular")
            d.connect(self.soma(0.5 if i % 2 else 0.0))
            d.nseg = geom.dlambda_nseg(d)
            for seg in d:
                seg.pas.g, seg.pas.e = dend_gpas, dend_epas
            _short_periaxonal(d)
            self.dends.append(d)

        self.ais = h.Section(name=f"{name}_ais")
        self.ais.L, self.ais.diam, self.ais.Ra, self.ais.cm = ais_L, ais_diam, Ra, geom.CM_NODE
        self.ais.insert("axnode")
        self.ais.insert("extracellular")
        self.ais.connect(self.soma(1.0))
        self.ais.nseg = geom.dlambda_nseg(self.ais)
        _short_periaxonal(self.ais)

        self.axon = MyelinatedAxon(
            f"{name}_axon", fiberD=axon_fiberD, n_nodes=n_axon_nodes,
            path=geom.Polyline.straight(soma_xyz + axon_dir * (soma_L + ais_L), axon_dir, 1e6),
            allow_extrapolation=allow_extrapolation)
        self.axon.nodes[0].connect(self.ais(1.0))

        self.sections = [self.soma] + self.dends + [self.ais] + self.axon.sections
        for seg in self.soma:
            self.segxyz.append((seg, soma_xyz))
        for i, d in enumerate(self.dends):
            sign = 1.0 if i % 2 == 0 else -1.0
            rot = np.roll(dend_axis, i // 2) * sign
            for seg in d:
                self.segxyz.append((seg, soma_xyz + rot * seg.x * d.L))
        for seg in self.ais:
            self.segxyz.append((seg, soma_xyz + axon_dir * (soma_L / 2 + seg.x * self.ais.L)))
        self.segxyz += self.axon.segxyz

        self.spike_site = self.soma(0.5)
        self.record_site = self.soma(0.5)
        self.drive_site = self.soma(0.5)
        self.spike_watch = {"soma": self.soma(0.5), "ais": self.ais(0.5),
                            "node0": self.axon.nodes[0](0.5),
                            "node_last": self.axon.nodes[-1](0.5)}
        self.meta = dict(soma_mech=soma_mech, n_dend=n_dend, dend_L_um=dend_L,
                         axon_fiberD_um=axon_fiberD, n_axon_nodes=n_axon_nodes)
        if balance:
            self.balance_rest(v_rest)

    def spike_origin(self, threshold=-10.0):
        """Return (site_name, t_ms) of the earliest suprathreshold crossing."""
        first = None
        for nm, rec in getattr(self, "_watch_rec", {}).items():
            v, t = np.asarray(rec["v"]), np.asarray(rec["t"])
            idx = np.nonzero(v > threshold)[0]
            if len(idx) and (first is None or t[idx[0]] < first[1]):
                first = (nm, float(t[idx[0]]))
        return first

    def watch(self):
        self._watch_rec = {}
        for nm, seg in self.spike_watch.items():
            self._watch_rec[nm] = {"v": h.Vector().record(seg._ref_v),
                                   "t": h.Vector().record(h._ref_t)}
        return self._watch_rec


# ---------------------------------------------------------------------------
class DRGNeuron(BaseModel):
    """Pseudounipolar DRG cell: soma -- stem -- T-junction -- {peripheral, central}.

    The T-junction is the point of the model: it is a low-pass filter and a site of
    propagation failure (Gemes et al. 2013, PMID 23148321; Du et al. 2014, PMID 25168672).
    Include this element only if your array has lateral/foraminal contacts; otherwise
    the DRG is far outside the field and the honest move is to exclude it and say so.
    """

    kind = "drg_neuron"

    def __init__(self, name, soma_diam=40.0, stem_L=100.0, stem_diam=2.0,
                 fiberD=10.0, n_nodes_periph=8, n_nodes_central=8, soma_mech="motoneuron",
                 soma_xyz=(0.0, 0.0, 0.0), periph_dir=(1.0, 0.0, 0.0),
                 central_dir=(-1.0, 0.0, 0.0), Ra=70.0, v_rest=-80.0,
                 allow_extrapolation=False, balance=True):
        super().__init__(name)
        self.v_rest = v_rest
        soma_xyz = np.asarray(soma_xyz, float)
        self.soma = h.Section(name=f"{name}_soma")
        self.soma.L = self.soma.diam = soma_diam
        self.soma.Ra, self.soma.cm, self.soma.nseg = Ra, 1.0, 1
        # NOT axnode: an isolated MRG node is spontaneously active at 37 C (~500 Hz).
        # It is stable inside the MRG cable only because the internodes load it.
        self.soma.insert(soma_mech)
        self.soma.insert("extracellular")
        _short_periaxonal(self.soma)

        self.stem = h.Section(name=f"{name}_stem")
        self.stem.L, self.stem.diam, self.stem.Ra, self.stem.cm = stem_L, stem_diam, Ra, geom.CM_NODE
        self.stem.insert(soma_mech)
        self.stem.insert("extracellular")
        self.stem.nseg = geom.dlambda_nseg(self.stem)
        _short_periaxonal(self.stem)
        self.stem.connect(self.soma(1.0))

        pd = np.asarray(periph_dir, float) / np.linalg.norm(periph_dir)
        cd = np.asarray(central_dir, float) / np.linalg.norm(central_dir)
        tj = soma_xyz + pd * (soma_diam + stem_L)
        self.peripheral = MyelinatedAxon(f"{name}_periph", fiberD=fiberD, n_nodes=n_nodes_periph,
                                         path=geom.Polyline.straight(tj, pd, 1e6),
                                         allow_extrapolation=allow_extrapolation)
        self.central = MyelinatedAxon(f"{name}_central", fiberD=fiberD, n_nodes=n_nodes_central,
                                      path=geom.Polyline.straight(tj, cd, 1e6),
                                      allow_extrapolation=allow_extrapolation)
        self.peripheral.nodes[0].connect(self.stem(1.0))
        self.central.nodes[0].connect(self.stem(1.0))

        self.sections = [self.soma, self.stem] + self.peripheral.sections + self.central.sections
        for seg in self.soma:
            self.segxyz.append((seg, soma_xyz))
        for seg in self.stem:
            self.segxyz.append((seg, soma_xyz + pd * (soma_diam / 2 + seg.x * stem_L)))
        self.segxyz += self.peripheral.segxyz + self.central.segxyz

        self.spike_site = self.central.nodes[-1](0.5)
        self.record_site = self.soma(0.5)
        self.drive_site = self.peripheral.nodes[-1](0.5)
        self.t_junction = self.stem(1.0)
        self.meta = dict(soma_diam_um=soma_diam, stem_L_um=stem_L, fiberD_um=fiberD,
                         soma_mech=soma_mech)
        if balance:
            self.balance_rest(v_rest)


# ---------------------------------------------------------------------------
class PatchModel(BaseModel):
    """Single isopotential compartment with tau_m as the swept parameter.

    SCOPE, which must be stated wherever this model is used: an isopotential
    compartment in a uniform field has zero drive. This is therefore NOT a model of a
    neuron in a field -- it is a model of the spike-initiating membrane patch at the
    location where the activating function is largest, driven by an injected current
    proportional to that local activating function.

    tau_m is set by g_pas alone: tau_m[ms] = cm[uF/cm2] / (g_pas[S/cm2] * 1000).
    When an active mechanism is inserted its own leak is zeroed so that tau_m stays
    under the control of the single swept parameter.
    """

    kind = "patch"

    TAU_MODES = ("gpas", "cm")

    def __init__(self, name="patch", tau_m_ms=1.0, cm=1.0, diam=20.0, L=20.0,
                 active=None, v_rest=-80.0, tau_mode=None, balance=True):
        """
        active    None         passive patch -- EXACT, reproduces the closed form.
                               This is what the F3C panel needs.
                  "motoneuron" spiking patch, stable in isolation across the whole
                               tau range; use for the suprathreshold extension.
                  "hh"         squid kinetics; a negative control only.
                  "axnode"     ALLOWED BUT UNSTABLE IN ISOLATION -- an MRG node on
                               its own fires ~500 Hz spontaneously at 37 C. It is
                               stable inside the MRG cable because the internodes
                               load it. Do not use it as a lone patch.

        tau_mode  "gpas"  tau_m = cm / g_pas, with any active leak zeroed.
                          Exact for a passive patch; destabilises a spiking one,
                          because the leak that damps the channels is what you removed.
                  "cm"    tau_m = cm / g_leak, with the active mechanism's own leak
                          KEPT and cm scaled instead. Channel densities -- and hence
                          threshold in current density -- are unchanged; the spike
                          waveform slows in proportion, which is the honest price of
                          asking "what if this membrane were slower".
                  default: "gpas" when passive, "cm" when active.
        """
        super().__init__(name)
        self.v_rest = v_rest
        self.active = active
        if active not in (None, "none", "axnode", "motoneuron", "hh"):
            raise ValueError(f"unknown active mech {active!r}")
        self.tau_mode = tau_mode or ("gpas" if active in (None, "none") else "cm")
        if self.tau_mode not in self.TAU_MODES:
            raise ValueError(f"tau_mode must be one of {self.TAU_MODES}")
        if active == "axnode":
            print(f"[{name}] WARNING: an isolated axnode patch is spontaneously active "
                  f"at 37 C (~500 Hz). Use active='motoneuron' for a lone patch.")

        self.sec = h.Section(name=name)
        self.sec.L, self.sec.diam, self.sec.nseg, self.sec.Ra = L, diam, 1, 100.0
        self.sec.cm = cm
        self._cm0 = cm
        self.sec.insert("pas")
        for seg in self.sec:
            seg.pas.g, seg.pas.e = 0.0, v_rest
        if active not in (None, "none"):
            self.sec.insert(active)
        self.sec.insert("extracellular")
        _short_periaxonal(self.sec)
        self.set_tau(tau_m_ms)
        for seg in self.sec:
            self.segxyz.append((seg, np.zeros(3)))
        self.sections = [self.sec]
        self.spike_site = self.record_site = self.drive_site = self.sec(0.5)
        self.meta = dict(active=str(active), tau_mode=self.tau_mode)
        if balance:
            self.balance_rest(v_rest)

    def _active_leak(self):
        if self.active in (None, "none"):
            return 0.0
        m = getattr(self.sec(0.5), self.active)
        return float(getattr(m, "gl", 0.0))

    def set_tau(self, tau_m_ms: float):
        """Set the membrane time constant by the configured knob."""
        self.tau_m_ms = float(tau_m_ms)
        if self.tau_mode == "gpas":
            if self.active not in (None, "none"):
                for seg in self.sec:                     # zero the active leak
                    setattr(getattr(seg, self.active), "gl", 0.0)
            self.sec.cm = self._cm0
            g = self.sec.cm / (tau_m_ms * 1000.0)
            for seg in self.sec:
                seg.pas.g, seg.pas.e = g, self.v_rest
        else:                                            # "cm"
            g = self._active_leak()
            if g <= 0:
                raise ValueError("tau_mode='cm' needs an active mechanism with a leak")
            for seg in self.sec:
                seg.pas.g = 0.0
            self.sec.cm = tau_m_ms * g * 1000.0
        self.meta.update(tau_m_ms=self.tau_m_ms, cm_uF_cm2=float(self.sec.cm),
                         g_leak_S_cm2=float(self._active_leak() + self.sec(0.5).pas.g))
        return self.sec(0.5).pas.g + self._active_leak()

    @property
    def area_cm2(self):
        return np.pi * self.sec.diam * self.sec.L * 1e-8
