"""Four separate response panels: {square, sine} x {integrator tau, follower tau}.

Each panel shows ONE waveform driving ONE membrane, with the injected carrier drawn in
its own strip above the response rather than overlaid on it. This is the panel-a/b
content of scurve_response_tau2.png, split apart.

    python scurve_panels.py                          # tau = 2.0 and 0.2 ms, 1 kHz
    python scurve_panels.py --tau_slow 5 --tau_fast 0.1 --freq 1000
    python scurve_panels.py --cycles 6 --amp 0.02

Writes figures/scurve_panels.png and results/scurve_panels.npz.

Reading the result: the SQUARE response at long tau is triangular, not square. That is
the signature of integration — the membrane charges linearly through each half-cycle
instead of tracking the drive. At short tau both responses converge on the shape of
their own carrier, which is why the square/sine peak ratio falls towards 1 there.

Nothing here is suprathreshold: the patch is passive (no voltage-gated conductances), so
it cannot spike at any amplitude. See scurve_response.py --active for the demonstration
that even a channel-bearing patch needs ~53x this amplitude to fire.
"""
from __future__ import annotations

import argparse
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from scurve_response import run, scurve_ratio          # re-simulates; no stale inputs

SQ, SI, GREY = "#C2372D", "#4C72B0", "#6E6E6E"


def build(tau_slow=2.0, tau_fast=0.2, f_Hz=1000.0, amp_nA=0.02, cycles=12, show=6):
    T = 1000.0 / f_Hz
    data = {}
    for tau in (tau_slow, tau_fast):
        for wf in ("square", "sine"):
            data[(tau, wf)] = run(tau, f_Hz, wf, amp_nA, n_cycles=cycles)

    fig = plt.figure(figsize=(10.6, 7.4))
    # one SUBFIGURE per tau, so the two row-groups do not share vertical spacing and
    # the lower titles cannot land on the upper panels' tick labels
    subfigs = fig.subfigures(2, 1, hspace=0.10)
    letters = iter("abcd")
    axes = {}
    for r, tau in enumerate((tau_slow, tau_fast)):
        sf = subfigs[r]
        gs = sf.add_gridspec(2, 2, height_ratios=[0.32, 1.0], hspace=0.10, wspace=0.26)
        for c, wf in enumerate(("square", "sine")):
            axS = sf.add_subplot(gs[0, c])
            axV = sf.add_subplot(gs[1, c], sharex=axS)
            d = data[(tau, wf)]
            t = d["t"]
            m = t >= t.max() - show * T
            tt = t[m] - t[m].min()
            col = SQ if wf == "square" else SI

            axS.plot(tt, d["w"][m] * 1e3, color=GREY, lw=1.0)
            axS.set_ylabel("I (pA)", fontsize=6)
            axS.tick_params(labelbottom=False, labelsize=6)
            axS.set_ylim(-1.35 * abs(d["w"]).max() * 1e3, 1.35 * abs(d["w"]).max() * 1e3)
            axS.set_yticks([-20, 0, 20])

            axV.plot(tt, d["v"][m] - d["v_rest"], color=col, lw=1.6)
            axV.axhline(0, color=GREY, lw=0.6, ls=":")
            axV.set_xlabel("time (ms)")
            axV.set_ylabel("ΔV$_m$ (mV)")
            axV.margins(0.04)
            axV.set_ylim(-0.48, 0.48)

            x = tau / T
            regime = "integrates" if x >= 1 else "follows"
            axS.set_title("%s carrier, τ$_m$ = %g ms  (x = %.2f, membrane %s)\n"
                          "peak ΔV$_m$ = %+.3f mV" % (wf, tau, x, regime, d["peak"]),
                          fontsize=7.5)
            L = next(letters)
            axS.text(-0.14, 1.55, L, transform=axS.transAxes, fontsize=10,
                     fontweight="bold", va="top", ha="left")
            axes[(tau, wf)] = (axS, axV)

    for tau in (tau_slow, tau_fast):
        rs = data[(tau, "square")]["peak"] / data[(tau, "sine")]["peak"]
        ra = float(scurve_ratio(tau / T))
        print("tau = %.4g ms (x = %.4g): square %.4f mV / sine %.4f mV = %.4f "
              "(closed form %.4f, rel. err %.2e)"
              % (tau, tau / T, data[(tau, "square")]["peak"],
                 data[(tau, "sine")]["peak"], rs, ra, abs(rs - ra) / ra))

    (ROOT / "figures").mkdir(exist_ok=True)
    (ROOT / "results").mkdir(exist_ok=True)
    fig.savefig(ROOT / "figures" / "scurve_panels.png", dpi=300, bbox_inches="tight")

    # render-then-verify: same-axes, non-tick text collisions only
    import matplotlib as _mpl
    _r = fig.canvas.get_renderer()
    _tx = [(q, q.get_window_extent(_r), q.axes) for q in fig.findobj(_mpl.text.Text)
           if q.get_text().strip() and q.get_visible()]
    _tl = {a: set(a.get_xticklabels(which="both") + a.get_yticklabels(which="both"))
           for a in fig.axes}
    _ov = [(a.get_text()[:30], b.get_text()[:30]) for i, (a, ba, aa) in enumerate(_tx)
           for b, bb, ab in _tx[i + 1:]
           if ba.overlaps(bb) and not (a in _tl.get(aa, set()) or b in _tl.get(ab, set()))]
    print("text collisions:", len(_ov), _ov[:5])
    np.savez(ROOT / "results" / "scurve_panels.npz",
             **{f"{wf}_{tau}_{k}": v for (tau, wf), d in data.items()
                for k, v in d.items() if isinstance(v, np.ndarray)},
             tau_slow=tau_slow, tau_fast=tau_fast, f_Hz=f_Hz, amp_nA=amp_nA)
    print("wrote figures/scurve_panels.png and results/scurve_panels.npz")
    return fig, data


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--tau_slow", type=float, default=2.0)
    ap.add_argument("--tau_fast", type=float, default=0.2)
    ap.add_argument("--freq", type=float, default=1000.0)
    ap.add_argument("--amp", type=float, default=0.02)
    ap.add_argument("--cycles", type=int, default=12)
    ap.add_argument("--show", type=int, default=6, help="cycles to display")
    a = ap.parse_args()
    build(a.tau_slow, a.tau_fast, a.freq, a.amp, a.cycles, a.show)
