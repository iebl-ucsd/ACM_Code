"""Membrane response to square vs sinusoidal carriers of EQUAL PEAK amplitude.

This is the panel-A experiment of the operating-regime figure, for one chosen membrane
time constant and one chosen carrier frequency, rather than the whole sweep.

    python scurve_response.py                        # tau_m = 2 ms, 1 kHz carrier
    python scurve_response.py --tau_m 0.5 --freq 1000
    python scurve_response.py --tau_m 2 --freq 250 --amp 0.02

IS THE RESPONSE AN ACTION POTENTIAL?  No, and this script demonstrates it rather than
asserting it. Two independent reasons:

  1. The default patch is PASSIVE (`active=None`, i.e. only `pas`). It has no
     voltage-gated conductances, so it CANNOT fire, at any amplitude. What panel A shows
     is the RC membrane filtering the carrier: at short tau it FOLLOWS the waveform, at
     long tau it INTEGRATES it. The square/sine peak ratio R(x) is a statement about
     that filtering and nothing else.
  2. Run with `--active` and the same patch gets the Capogrosso soma mechanism. At the
     drive amplitude used for the ratio it still produces ZERO spikes, and the script
     reports how many times larger the amplitude would have to be before it does. That
     margin is the quantitative version of "this is subthreshold".

The distinction matters for the paper: the operating-regime curve is a SUBTHRESHOLD
filtering claim. It says which membranes preferentially convert a square carrier into
depolarisation, not which ones fire. Recruitment is a separate measurement (thresholds
in mA, `validate_elements.py` E5).

WHAT IS PLOTTED, AND ITS SCOPE. The patch is driven by an INJECTED CURRENT proportional
to the waveform. That is the documented scope of `PatchModel`: it stands for the
spike-initiating patch of membrane driven by a current proportional to the local
activating function. An isopotential compartment in a uniform extracellular field has
exactly zero drive, so this is not "a neuron in a field" -- see the PatchModel docstring
and docs/ELEMENTS_AND_VALIDATION.md.

x = tau_m / T is the operating-regime abscissa, where T = 1/f_carrier. At 1 kHz, T = 1 ms
and x is numerically tau_m in ms. tau_m = 2 ms at 1 kHz therefore sits at x = 2, in the
integrator region, where the closed form predicts R = 1.5676 -- already 99.8% of the
pi/2 ceiling.
"""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
import sys

sys.path.insert(0, str(ROOT))

from acmneuron.loader import ensure_mechanisms  # noqa: E402

ensure_mechanisms(verbose=False)

from neuron import h  # noqa: E402

from acmneuron import measure, stimuli  # noqa: E402
from acmneuron.models import PatchModel  # noqa: E402

CEL = 37.0
SPIKE = -10.0


def scurve_ratio(x):
    x = np.asarray(x, float)
    return np.tanh(1.0 / (4.0 * x)) * np.sqrt(1.0 + (2.0 * np.pi * x) ** 2)


def run(tau_ms, f_Hz, waveform, amp_nA, n_cycles=12, dt=0.002, active=None):
    """Drive one patch with a unit-peak waveform scaled to amp_nA. Returns traces."""
    T = 1000.0 / f_Hz
    tstop = n_cycles * T
    m = PatchModel("patch", tau_m_ms=tau_ms, active=active, balance=False)
    tv = stimuli.timebase(tstop, dt)
    w = stimuli.square(tv, f_Hz) if waveform == "square" else stimuli.sine(tv, f_Hz)
    ic = h.IClamp(m.sec(0.5))
    ic.delay, ic.dur, ic.amp = 0.0, tstop, 0.0
    vec = h.Vector(amp_nA * w)
    tvec = h.Vector(tv)
    vec.play(ic._ref_amp, tvec, 1)
    vrec = h.Vector().record(m.sec(0.5)._ref_v)
    trec = h.Vector().record(h._ref_t)
    measure.simulate(tstop, dt_ms=dt, celsius=CEL, v_init=m.v_rest)
    t = np.array(trec, float, copy=True)
    v = np.array(vrec, float, copy=True)
    vec.play_remove()
    steady = t > tstop - 5 * T                      # discard the charging transient
    n_spikes = int(np.sum((v[:-1] < SPIKE) & (v[1:] >= SPIKE)))
    out = dict(t=t, v=v, w=amp_nA * w, v_rest=float(m.v_rest),
               peak=float(v[steady].max() - m.v_rest),
               trough=float(v[steady].min() - m.v_rest),
               vmax=float(v.max()), n_spikes=n_spikes, T_ms=T, tstop=tstop)
    for s in list(h.allsec()):
        h.delete_section(sec=s)
    return out


def spike_margin(tau_ms, f_Hz, amp_nA, hi=100.0, iters=18):
    """How many times the ratio-measurement amplitude before the ACTIVE patch fires.

    Returns (multiplier, threshold_nA) or (None, None) if it never fires up to `hi` nA.
    """
    def fires(a):
        return run(tau_ms, f_Hz, "square", a, n_cycles=12, active="motoneuron")["n_spikes"] > 0

    if not fires(hi):
        return None, None
    lo = amp_nA
    if fires(lo):
        return 1.0, lo
    for _ in range(iters):
        mid = np.sqrt(lo * hi)
        if fires(mid):
            hi = mid
        else:
            lo = mid
    return float(hi / amp_nA), float(hi)


def main(tau_ms=2.0, f_Hz=1000.0, amp_nA=0.02, n_cycles=12, do_active=True):
    T = 1000.0 / f_Hz
    x = tau_ms / T
    R_an = float(scurve_ratio(x))
    print("tau_m = %.4g ms | carrier %.4g Hz (T = %.4g ms) | x = tau/T = %.4f"
          % (tau_ms, f_Hz, T, x))
    print("closed form R(x) = tanh(1/4x)*sqrt(1+(2 pi x)^2) = %.4f" % R_an)

    sq = run(tau_ms, f_Hz, "square", amp_nA, n_cycles)
    si = run(tau_ms, f_Hz, "sine", amp_nA, n_cycles)
    R_sim = sq["peak"] / si["peak"]
    print("\nPASSIVE patch, equal peak drive %.4g nA:" % amp_nA)
    print("  square  peak %+.5f mV   trough %+.5f mV   spikes %d"
          % (sq["peak"], sq["trough"], sq["n_spikes"]))
    print("  sine    peak %+.5f mV   trough %+.5f mV   spikes %d"
          % (si["peak"], si["trough"], si["n_spikes"]))
    print("  ratio simulated %.4f vs closed form %.4f  (rel. error %.2e)"
          % (R_sim, R_an, abs(R_sim - R_an) / R_an))

    res = dict(tau_m_ms=tau_ms, f_Hz=f_Hz, T_ms=T, x=x, amp_nA=amp_nA,
               peak_square_mV=sq["peak"], peak_sine_mV=si["peak"],
               ratio_simulated=float(R_sim), ratio_closed_form=R_an,
               rel_error=float(abs(R_sim - R_an) / R_an),
               passive_spikes_square=sq["n_spikes"], passive_spikes_sine=si["n_spikes"])

    if do_active:
        asq = run(tau_ms, f_Hz, "square", amp_nA, n_cycles, active="motoneuron")
        mult, thr = spike_margin(tau_ms, f_Hz, amp_nA)
        print("\nACTIVE patch (Capogrosso soma mechanism), SAME %.4g nA drive:" % amp_nA)
        print("  spikes %d   peak Vm %.3f mV (threshold for detection %.1f mV)"
              % (asq["n_spikes"], asq["vmax"], SPIKE))
        if mult is None:
            print("  never fires up to 100 nA at this tau and carrier")
        else:
            print("  first fires at %.4g nA = %.0fx the amplitude used for the ratio"
                  % (thr, mult))
        res.update(active_spikes_at_ratio_amp=asq["n_spikes"],
                   active_peak_Vm_mV=asq["vmax"],
                   spike_threshold_nA=thr, spike_margin_multiplier=mult)

    (ROOT / "results").mkdir(exist_ok=True)
    tag = ("tau%g_f%g" % (tau_ms, f_Hz)).replace(".", "p")
    np.savez(ROOT / "results" / ("scurve_response_%s.npz" % tag),
             t=sq["t"], v_square=sq["v"], v_sine=si["v"], w_square=sq["w"],
             w_sine=si["w"], v_rest=sq["v_rest"], tau_m_ms=tau_ms, f_Hz=f_Hz, x=x,
             R_sim=R_sim, R_an=R_an)
    with open(ROOT / "results" / ("scurve_response_%s.csv" % tag), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(res))
        w.writeheader()
        w.writerow(res)
    json.dump(res, open(ROOT / "results" / ("scurve_response_%s.json" % tag), "w"), indent=1)
    print("\nwrote results/scurve_response_%s.{npz,csv,json}" % tag)
    return res


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--tau_m", type=float, default=2.0, help="membrane time constant, ms")
    ap.add_argument("--freq", type=float, default=1000.0, help="carrier frequency, Hz")
    ap.add_argument("--amp", type=float, default=0.02, help="peak injected current, nA")
    ap.add_argument("--cycles", type=int, default=12)
    ap.add_argument("--no-active", action="store_true",
                    help="skip the active-patch subthreshold demonstration")
    a = ap.parse_args()
    main(tau_ms=a.tau_m, f_Hz=a.freq, amp_nA=a.amp, n_cycles=a.cycles,
         do_active=not a.no_active)
