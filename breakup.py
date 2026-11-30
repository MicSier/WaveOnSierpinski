"""
How long does a wave-bound pair survive in periodic Cantor time?

Same model as two_body.py, in a box 8^3 that resolves |k| <= 4 pi (momentum gaps near pi, 2 pi, 3 pi, 4 pi),
separation 2, masses 1 and 2, relative speed 0.25.  Breakup = separation above 1.5 times the initial one
(the control d = 1 stays within a few percent).

Model: the field modes in momentum gap g (wavenumber k_g, growth rate Lambda_g) are seeded by the orbit with
energy ~ exp(-k_g^2 sigma^2) (the cloud's form factor, squared) and grow like exp(2 Lambda_g t).  They act back
on the particles through the same form factor once more, so the pair breaks when
exp(2 Lambda_g t - 2 k_g^2 sigma^2) reaches a fixed ratio e^C for the fastest gap:

    t_break = min_g (C + 2 k_g^2 sigma^2) / (2 Lambda_g)        (one fitted constant C)

The factor 2 in front of k_g^2 sigma^2 is checked by also fitting it freely.

Run:  python breakup.py      (prints a table, writes breakup.png, about 15 minutes)
"""
import time
import numpy as np
import cantor_time as ct
from voigt import dispersion
from two_body import Box, simulate

L, N, D = 8.0, 32, 2.0
SIGMAS = [0.4, 0.55, 0.7]
DIMS = [0.868, 0.92, 0.95]
T_MAX = 400
STOP = 1.5


def a_of(d):
    return 2.0 ** (-1.0 / d)


def gap_rates(a, box):
    """For each gap near n*pi (n = 1..4): largest growth rate Lambda over the box's |k| shells, and its k."""
    shells = np.unique(np.round(np.sqrt(box.k2), 9))
    lam = dispersion(np.r_[1e-3, shells], a)[1][1:]
    out = []
    for n in range(1, 5):
        near = np.abs(shells - n * np.pi) < 0.8
        if near.any() and lam[near].max() > 0:
            j = np.flatnonzero(near)[np.argmax(lam[near])]
            out.append((n, shells[j], lam[j]))
    return out


def run_one(d, sigma, T_end=T_MAX):
    a = 0.5 if d == 1 else a_of(d)
    box = Box(L=L, N=N, sigma=sigma)
    bands = [(n * np.pi - 0.8, n * np.pi + 0.8) for n in range(1, 5)]
    t0 = time.time()
    s = simulate(a, T_end=T_end, D=D, vcm=0.0, box=box, stop_sep=STOP, bands=bands)
    sep = np.linalg.norm(s["X"][:, 1] - s["X"][:, 0], axis=1)
    broke = sep[-1] > STOP * D
    return dict(d=d, a=a, sigma=sigma, t_break=s["t"][-1] if broke else np.nan, t_end=s["t"][-1],
                sep=sep, t=s["t"], Eband=s["Eband"], E=s["E"], gaps=gap_rates(a, box), secs=time.time() - t0)


def predict(r, C, f=2.0, which=False):
    times = {n: (C + f * k**2 * r["sigma"]**2) / (2 * lam) for n, k, lam in r["gaps"]}
    n = min(times, key=times.get)
    return (times[n], n) if which else times[n]


def fit(runs, fs=(2.0,), Cs=np.linspace(0, 200, 20001)):
    meas = np.log([r["t_break"] for r in runs])
    best = None
    for f in fs:
        for C in Cs:
            e = np.sqrt(np.mean((np.log([predict(r, C, f) for r in runs]) - meas)**2))
            if best is None or e < best[0]:
                best = (e, f, C)
    return best


def run():
    runs = [run_one(1, 0.55, T_end=300)]
    c = runs[0]
    print(f"control d = 1, sigma = 0.55: separation stays in [{c['sep'].min() / D:.3f}, {c['sep'].max() / D:.3f}] x initial "
          f"for {c['t_end']:.0f} time units, max|E/E0 - 1| = {np.abs(c['E'] / c['E'][0] - 1).max():.1e}")
    for d in DIMS:
        for sigma in SIGMAS:
            runs.append(run_one(d, sigma))
    runs.append(run_one(0.972, 0.55, T_end=600))
    meas = [r for r in runs[1:] if np.isfinite(r["t_break"])]
    e1, _, C1 = fit(meas, fs=(1.0,))
    err, _, C = fit(meas)
    ef, f_free, C_free = fit(meas, fs=np.linspace(0.5, 4, 141), Cs=np.linspace(0, 120, 1201))
    print(f"\nfit with the form factor once  (f = 1): C = {C1:.2f}, rms log error {e1:.3f}")
    print(f"fit with the form factor twice (f = 2): C = {C:.2f}, rms log error {err:.3f}")
    print(f"free fit of f:                          f = {f_free:.2f}, C = {C_free:.2f}, rms log error {ef:.3f}")
    print(f"\n{'d':>6s} {'sigma':>6s} {'t_break':>8s} {'predicted':>9s} {'fastest gap':>12s}   gaps: k, Lambda")
    for r in runs[1:]:
        tb = f"{r['t_break']:.0f}" if np.isfinite(r["t_break"]) else f">{r['t_end']:.0f}"
        tp, n = predict(r, C, which=True)
        g = "; ".join(f"{m}pi: {k:.2f}, {lam:.3f}" for m, k, lam in r["gaps"])
        print(f"{r['d']:6.3f} {r['sigma']:6.2f} {tb:>8s} {tp:9.0f} {n:>10d}pi   {g}")
    return runs, C


def plot(runs, C, fname="breakup.png"):
    import matplotlib.pyplot as plt
    ink, ink2, grid, axis = "#191919", "#666666", "#e7e7e7", "#c2c2c2"
    col = {0.4: "#84b9f3", 0.55: "#338ced", 0.7: "#0e3d7e"}
    mk = {0.868: "o", 0.92: "s", 0.95: "^", 0.972: "D"}
    fig, ax = plt.subplots(1, 2, figsize=(12, 4.8))
    a0 = ax[0]
    for r in runs[1:]:
        if np.isfinite(r["t_break"]):
            a0.plot(predict(r, C), r["t_break"], marker=mk[r["d"]], color=col[r["sigma"]], ms=8, ls="none")
    lim = [10, 1000]
    a0.plot(lim, lim, color=ink2, lw=1, ls="--")
    a0.set_xscale("log"); a0.set_yscale("log")
    a0.set_xlim(lim); a0.set_ylim(lim)
    a0.set_xlabel("predicted  min_g (C + 2k_g²σ²) / (2Λ_g)", color=ink2)
    a0.set_ylabel("measured breakup time", color=ink2)
    a0.set_title("Breakup time: one fitted constant", fontsize=11, color=ink, loc="left")
    for s, c in col.items():
        a0.plot([], [], color=c, marker="o", ls="none", label=f"σ = {s}")
    for d, m in mk.items():
        a0.plot([], [], color=ink2, marker=m, ls="none", label=f"d = {d}")
    a0.legend(frameon=False, fontsize=8, labelcolor=ink2, loc="upper left", ncol=2)

    a1 = ax[1]
    for r in runs[1:]:
        if r["d"] == 0.92:
            a1.plot(r["t"], r["sep"] / D, color=col[r["sigma"]], lw=1.8, label=f"d = 0.92, σ = {r['sigma']}")
    a1.plot(runs[0]["t"], runs[0]["sep"] / D, color=ink2, lw=2.5, label="d = 1 (control)")
    a1.axhline(STOP, color=ink2, lw=0.8, ls="--")
    a1.set_ylim(0, 2)
    a1.set_xlabel("time t (blocks)", color=ink2)
    a1.set_ylabel("separation / initial separation", color=ink2)
    a1.set_title("Smaller particles break up sooner", fontsize=11, color=ink, loc="left")
    a1.legend(frameon=False, fontsize=8, labelcolor=ink2, loc="lower left")
    for a in ax:
        a.grid(color=grid, lw=0.6, which="both")
        a.set_axisbelow(True)
        a.tick_params(colors=ink2, labelsize=9)
        for side in ["top", "right"]:
            a.spines[side].set_visible(False)
        for side in ["left", "bottom"]:
            a.spines[side].set_color(axis)
    fig.tight_layout()
    fig.savefig(fname, dpi=150, facecolor="white")
    print(f"\nwrote {fname}")


if __name__ == "__main__":
    plot(*run())
