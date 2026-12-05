"""Membrane response vs tau_m/T -- the operating-regime axis for F3C.

x = tau_m / T, where T = 1/f_carrier. At a 1 kHz carrier T = 1 ms, so x is numerically
tau_m in ms. The claim the axis supports: a membrane whose time constant is short
compared with the carrier period FOLLOWS the carrier; one whose time constant is long
INTEGRATES it. Square and sinusoidal carriers of equal peak amplitude therefore produce
different peak depolarisations, and the ratio depends only on x.

Closed form, for a single-pole (passive, isopotential) membrane:

    square peak / sine peak  =  R(x) = tanh(1/(4x)) * sqrt(1 + (2 pi x)^2)

    x -> 0    R -> 1        (follower: both carriers give the same peak)
    x -> inf  R -> pi/2     = 1.5708 (integrator)
    R = 1.25  at x = 0.136

Run:  python scurve_tau_ratios.py     -> figures/scurve_tau_ratios.png
                                      -> results/scurve_tau_ratios.csv
"""
from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))

from acmneuron.loader import ensure_mechanisms  # noqa: E402

ensure_mechanisms(verbose=False)

from neuron import h  # noqa: E402

from acmneuron import measure, stimuli  # noqa: E402
from acmneuron.models import PatchModel  # noqa: E402

F_CARRIER = 1000.0          # Hz
T_MS = 1000.0 / F_CARRIER   # ms -> 1.0 ms
CEL = 37.0

# --- what each band of x means -------------------------------------------------
# tau values are either COMPUTED from a mechanism's own published parameters
# (tau = cm/gl, an upper bound on the local patch constant, since conductances open at
# rest only add to g) or MEASURED from the settled model. Nothing here is transcribed
# from a paper -- the `reference` column names where to read the experimental value,
# which you should do before any of these numbers enters a Methods table.
BANDS = [
    dict(label="node of Ranvier (MRG axnode)", tau_ms=2.0 / (0.007 * 1000),
         basis="COMPUTED cm/gl from AXNODE.mod: cm=2.0 uF/cm2, gl=0.007 S/cm2",
         regime="follower", reference="McIntyre, Richardson & Grill 2002, PMID 11826063"),
    dict(label="Capogrosso motoneuron soma", tau_ms=1.0 / (0.002 * 1000),
         basis="COMPUTED cm/gl from MOTONEURON.mod: cm=1.0 uF/cm2, gl=0.002 S/cm2",
         regime="intermediate", reference="Jack & Redman 1971, PMID 5145722 (motoneurone "
                                         "electrical description); read tau_m at the source"),
    dict(label="motoneuron, whole cell", tau_ms=1.48,
         basis="MEASURED on registry row 'motoneuron' from the settled state, "
               "-0.5 nA / 300 ms at the soma, 63% rise; Rin = 5.77 MOhm",
         regime="intermediate", reference="Ulrich 1994, PMID 7983541 (electrotonic "
                                         "structure of motoneurons); read tau_m at the source"),
    dict(label="intermediate-zone interneuron, whole cell", tau_ms=2.50,
         basis="MEASURED on registry row 'iz_interneuron', -0.2 nA; Rin = 17.03 MOhm",
         regime="integrator", reference="no canonical rat lumbar interneuron model exists "
                                        "-- sweep tau_m rather than asserting it "
                                        "(VALUE_CHECKLIST M-4)"),
    dict(label="MRG MYSA paranode", tau_ms=2.0,
         basis="COMPUTED cm/gl from the MRG paranodal scaling at fiberD=5.7 um",
         regime="integrator", reference="Richardson, McIntyre & Grill 2000, PMID 10984943 "
                                        "(myelin sheath governs the response to a field)"),
    dict(label="equivalent dendrite (registry default)", tau_ms=1.0 / (1e-4 * 1000),
         basis="COMPUTED cm/g_pas with the registry's dend_gpas = 1e-4 S/cm2 "
               "(PROVISIONAL, not sourced)",
         regime="integrator", reference="VALUE_CHECKLIST M-6"),
]


def scurve_ratio(x):
    x = np.asarray(x, float)
    return np.tanh(1.0 / (4.0 * x)) * np.sqrt(1.0 + (2.0 * np.pi * x) ** 2)


def peak_response(tau_ms, waveform, amp_nA=0.02, n_cycles=60, dt=0.002):
    """Steady-state peak depolarisation of a passive patch driven by a unit-peak wave.

    The patch is driven by INJECTED CURRENT proportional to the waveform, which is the
    documented scope of PatchModel: it stands for the spike-initiating membrane patch
    driven by a current proportional to the local activating function, not for a
    neuron sitting in a field (an isopotential compartment in a uniform field has zero
    drive). Amplitude is small and the mechanism is passive, so the response is linear
    and the ratio is amplitude-independent.
    """
    tstop = n_cycles * T_MS
    m = PatchModel("patch", tau_m_ms=tau_ms, active=None, balance=False)
    tv = stimuli.timebase(tstop, dt)
    w = (stimuli.square(tv, F_CARRIER) if waveform == "square"
         else stimuli.sine(tv, F_CARRIER))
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
    last = t > tstop - 5 * T_MS                      # steady state only
    out = dict(t=t, v=v, peak=float(v[last].max() - m.v_rest),
               trough=float(v[last].min() - m.v_rest))
    for s in list(h.allsec()):
        h.delete_section(sec=s)
    return out


def main():
    (ROOT / "figures").mkdir(exist_ok=True)
    (ROOT / "results").mkdir(exist_ok=True)

    xs = np.logspace(np.log10(0.02), np.log10(20.0), 16)
    rows = []
    for x in xs:
        sq = peak_response(x * T_MS, "square")
        si = peak_response(x * T_MS, "sine")
        r_sim = sq["peak"] / si["peak"]
        r_an = float(scurve_ratio(x))
        rows.append(dict(x_tau_over_T=float(x), tau_m_ms=float(x * T_MS),
                         peak_square_mV=sq["peak"], peak_sine_mV=si["peak"],
                         ratio_simulated=float(r_sim), ratio_closed_form=r_an,
                         rel_error=float(abs(r_sim - r_an) / r_an)))
        print("  x=%8.4f  tau=%8.4f ms   square %8.4f mV  sine %8.4f mV   "
              "ratio sim %.4f vs closed form %.4f   err %.2e"
              % (x, x * T_MS, sq["peak"], si["peak"], r_sim, r_an, rows[-1]["rel_error"]),
              flush=True)

    traces = {}
    for x in (0.05, 0.5, 5.0):
        traces[x] = dict(square=peak_response(x * T_MS, "square", n_cycles=12),
                         sine=peak_response(x * T_MS, "sine", n_cycles=12))

    with open(ROOT / "results" / "scurve_tau_ratios.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader(); w.writerows(rows)
    np.savez(ROOT / "results" / "scurve_tau_ratios.npz",
             xs=xs, ratio_sim=[r["ratio_simulated"] for r in rows],
             ratio_an=[r["ratio_closed_form"] for r in rows],
             **{f"tr_{k}_{wf}_{q}": traces[k][wf][q]
                for k in traces for wf in ("square", "sine") for q in ("t", "v")},
             band_tau=[b["tau_ms"] for b in BANDS],
             band_label=[b["label"] for b in BANDS])
    json.dump(BANDS, open(ROOT / "results" / "scurve_bands.json", "w"), indent=1)
    # carrier frequency that puts each element at the steepest part of the curve.
    # x = tau/T, so T = tau/x and f = 1000/T. Computed, never written as prose:
    # reporting T in ms as though it were a frequency in kHz is a 4.4x error.
    from scipy.optimize import brentq
    x_steep = brentq(lambda z: scurve_ratio(z) - 1.25, 1e-3, 10.0)
    print(f"\nR = 1.25 at x = {x_steep:.4f}. Carrier that puts each element there:")
    for b in sorted(BANDS, key=lambda z: z["tau_ms"]):
        T = b["tau_ms"] / x_steep
        print("   %-42s T = %7.3f ms -> f = %7.1f Hz   (at 1 kHz: x = %.3f, R = %.4f)"
              % (b["label"], T, 1000.0 / T, b["tau_ms"] / T_MS,
                 float(scurve_ratio(b["tau_ms"] / T_MS))))

    err = max(r["rel_error"] for r in rows)
    print(f"\nmax relative error vs the closed form: {err:.4f}")
    print(f"wrote results/scurve_tau_ratios.csv and .npz")
    return 0 if err < 0.02 else 1


if __name__ == "__main__":
    raise SystemExit(main())
