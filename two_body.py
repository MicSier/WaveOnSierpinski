"""
Two particles in 3D space, periodic Cantor time, interacting through a wave field (not instantaneously).

Action, with kinetic terms on Lebesgue time dt and everything else on the Cantor measure dmu:

    S = int [ 1/2 phi_t^2 dt - 1/2 |grad phi|^2 dmu ] d^3x
        + sum_a 1/2 M_a |X_a'|^2 dt  +  sum_a q_a int phi_sigma(X_a) dmu

(phi_sigma = phi smoothed over a Gaussian cloud of width sigma). Euler-Lagrange on the Cantor time graph
is one kick-drift march for field and particles together:

    drift (time edge dt_i):   phi += dt_i phi_t,                 X_a += dt_i P_a / M_a
    kick  (node, mass m_i):   phi_t += m_i (lap phi + rho),      P_a += m_i q_a grad phi_sigma(X_a)

Static limit: lap phi = -rho, i.e. the Coulomb/Newton potential q/(4 pi r) and an attractive 1/r^2 force,
for every Cantor dimension d (a constant field has L_T phi = 0).  Space is homogeneous, so total momentum
(particles + field momentum -int phi_t grad phi) is conserved exactly; time is not, so energy is not.

Part 1 (exact, per Fourier mode): field of a charge that appears at t = 0.
Part 2 (simulation): two charges in a periodic box, field kept in Fourier space.

Run:  python two_body.py      (prints tables, writes two_body.png, about 3 minutes)
"""
import time
import numpy as np
from scipy.special import erf
import cantor_time as ct
from voigt import dispersion

A_RUNS = [0.5, 0.495, 0.49, 0.45]               # d = 1, 0.986, 0.972, 0.868
SIGMA = 0.5                                     # width of each charge cloud
LEVEL = 7                                       # time-graph level per block (128 nodes)


# ---------------------------------------------------------------- part 1: field of a sudden charge
def sudden_charge(a, times, sigma=SIGMA, kmax=16.0, nk=16001, r=np.linspace(0.05, 30, 600)):
    """phi_hat(k,t) = rho_hat (1 - T11(k,t)) / k^2 at integer t; radial transform to phi(r,t)."""
    k = np.linspace(1e-4, kmax, nk)
    dk = k[1] - k[0]
    rho = np.exp(-k**2 * sigma**2 / 2)
    T, logs = ct.transfer_exact(k**2, a)
    T = T * np.exp(logs)[:, None, None]
    P = np.broadcast_to(np.eye(2), T.shape).copy()
    out, n = {}, 0
    for N in sorted(times):
        while n < N:
            P = T @ P; n += 1
        T11, T21 = P[:, 0, 0], P[:, 1, 0]
        phi_hat = rho * (1 - T11) / k**2
        phi = (np.sin(np.outer(r, k)) * (k * phi_hat)).sum(1) * dk / (2 * np.pi**2 * r)
        # energy in the field minus its static Coulomb part
        e = 0.5 * 4 * np.pi * k**2 / (2 * np.pi)**3 * rho**2 / k**2 * (T21**2 + k**2 * T11**2)
        out[N] = dict(phi=phi, Edev=e.sum() * dk)
    coulomb = erf(r / (np.sqrt(2) * sigma)) / (4 * np.pi * r)
    return r, coulomb, out


# ---------------------------------------------------------------- part 2: two bodies in a box
class Box:
    """Periodic box [0, L)^3; field modes 0 < |k| <= pi N / L, Gaussian clouds of width sigma."""

    def __init__(self, L=16.0, N=32, sigma=SIGMA):
        k1 = 2 * np.pi * np.fft.fftfreq(N, d=L / N)
        kx, ky, kz = np.meshgrid(k1, k1, k1, indexing="ij")
        k2 = kx**2 + ky**2 + kz**2
        keep = (k2 > 0) & (k2 <= (np.pi * N / L)**2)
        self.k = np.stack([kx[keep], ky[keep], kz[keep]], 1)
        self.k2 = k2[keep]
        self.G = np.exp(-self.k2 * sigma**2 / 2)
        self.V, self.L = L**3, L


def static_force_per_q2(box, D):
    ph = np.exp(-1j * box.k[:, 0] * D) * box.G / box.k2          # field of a unit charge at (D,0,0)
    return (1j * box.k[:, 0] * ph * box.G).sum().real / box.V     # x-force on a unit charge at 0


def simulate(a, T_end=150, level=LEVEL, D=4.0, Ms=(1.0, 2.0), vrel=0.25, vcm=0.05, box=None,
             stop_sep=None, bands=()):
    """Unequal masses, equal charges, drifting centre of mass; field starts as the static field.
    stop_sep: stop once the separation exceeds stop_sep * D.  bands: (k_lo, k_hi) ranges of |k| whose
    field energy (above the instantaneous static field) is recorded in "Eband"."""
    box = box or Box()
    M = np.array(Ms)[:, None]
    mu = Ms[0] * Ms[1] / sum(Ms)
    q = np.sqrt(mu * vrel**2 / D / static_force_per_q2(box, D))   # circular orbit for the static force
    qa = np.array([q, q])
    c = box.L / 2
    X = np.array([[c - D * Ms[1] / sum(Ms), c, c], [c + D * Ms[0] / sum(Ms), c, c]])
    P = M * np.array([[vcm, -vrel * Ms[1] / sum(Ms), 0], [vcm, vrel * Ms[0] / sum(Ms), 0]])
    rho = lambda X: (qa[:, None] * np.exp(-1j * X @ box.k.T)).sum(0) * box.G
    phi = rho(X) / box.k2
    vphi = np.zeros_like(phi)
    nodes, m, dt = ct.cantor_graph(a, level)
    shell_pi = np.isclose(np.sqrt(box.k2), np.pi)                   # |k| = pi: inside the first momentum gap
    rec = {key: [] for key in ["t", "X", "E", "Ppart", "Pfield", "Epi", "Eband"]}
    kabs = np.sqrt(box.k2)
    band_masks = [(kabs >= lo) & (kabs <= hi) for lo, hi in bands]

    def record(t):
        r = rho(X)
        psi = phi - r / box.k2                                      # field minus instantaneous static field
        rec["t"].append(t)
        rec["X"].append(X.copy())
        rec["E"].append((P**2 / (2 * M)).sum() + (np.abs(vphi)**2 + box.k2 * np.abs(phi)**2).sum() / (2 * box.V)
                        - (phi * np.conj(r)).sum().real / box.V)
        rec["Ppart"].append(P.sum(0).copy())
        rec["Pfield"].append(-(np.conj(vphi)[:, None] * 1j * box.k * phi[:, None]).sum(0).real / box.V)
        erad = (np.abs(vphi)**2 + box.k2 * np.abs(psi)**2) / (2 * box.V)
        rec["Epi"].append(erad[shell_pi].sum())
        rec["Eband"].append([erad[mk].sum() for mk in band_masks])

    record(0.0)
    for b in range(T_end):
        for i in range(len(nodes)):
            phi += dt[i] * vphi                                     # drift
            X += dt[i] * P / M
            ph = np.exp(-1j * X @ box.k.T)                          # kick
            F = qa[:, None] * ((ph.conj() * phi * box.G)[:, :, None] * 1j * box.k[None]).sum(1).real / box.V
            vphi += m[i] * (-box.k2 * phi + (qa[:, None] * ph).sum(0) * box.G)
            P += m[i] * F
        phi += dt[-1] * vphi
        X += dt[-1] * P / M
        record(b + 1.0)
        if stop_sep is not None and np.linalg.norm(X[1] - X[0]) > stop_sep * D:
            break
    out = {key: np.array(v) for key, v in rec.items()}
    out["q"] = q
    out["static_kick"] = np.abs(-box.k2 * (rho(X) / box.k2) + rho(X)).max()   # 0: Coulomb is static
    return out


# ---------------------------------------------------------------- run and report
def run():
    res = {}
    print("part 1: field of a charge (sigma = 0.5) that appears at t = 0")
    times = [4, 8, 16, 24]
    res["field"] = {}
    for a in [0.5, 0.49, 0.45]:
        r, coulomb, out = sudden_charge(a, list(range(0, 25)))
        res["field"][a] = (r, coulomb, out)
        row = []
        for N in times:
            ratio = out[N]["phi"] / coulomb
            inside, outside = r < N - 1.5, r > N + 1.5
            row.append(f"t={N}: in {np.abs(ratio[inside] - 1).max():.3f} / out {np.abs(out[N]['phi'][outside]).max() / coulomb.max():.1e}")
        print(f"  d={ct.dim(a):.3f}  max|phi/Coulomb - 1| inside r<t-1.5 / max|phi| outside r>t+1.5:  " + ";  ".join(row))
        print(f"           field energy above static: " + ", ".join(f"t={N}: {out[N]['Edev']:.4g}" for N in [0, 8, 16, 24]))

    print("\npart 2: two bodies (M = 1, 2; equal charges; separation 4; relative speed 0.25; box 16^3)")
    box = Box()
    print(f"  {len(box.k2)} field modes; static force per q^2 at distance 4: {static_force_per_q2(box, 4.0):.5f} "
          f"(free space 1/(4 pi 16) = {1 / (64 * np.pi):.5f}, the difference is the periodic images and the cloud size)")
    res["sim"] = {}
    for a in A_RUNS:
        t0 = time.time()
        s = simulate(a, box=box)
        res["sim"][a] = s
        Ptot = s["Ppart"] + s["Pfield"]
        scale = np.abs(s["Ppart"]).max()
        print(f"  d={ct.dim(a):.3f} ({time.time() - t0:.0f} s): max|E/E0 - 1| = {np.abs(s['E'] / s['E'][0] - 1).max():.2e}, "
              f"total momentum drift / max particle momentum = {np.abs(Ptot - Ptot[0]).max() / scale:.1e}, "
              f"particle P_x in [{s['Ppart'][:, 0].min():.4f}, {s['Ppart'][:, 0].max():.4g}]")
    print(f"  static field gives zero kick: {res['sim'][0.5]['static_kick']:.1e}")

    print("\ngrowth of the |k| = pi shell (first momentum gap) vs prediction 2 Lambda(pi); orbit breakup")
    ref = res["sim"][0.5]
    sep0 = np.linalg.norm(ref["X"][:, 1] - ref["X"][:, 0], axis=1)
    for a in A_RUNS[1:]:
        s = res["sim"][a]
        t, Epi = s["t"], s["Epi"]
        w = (t >= 30) & (Epi < 1e8 * Epi[30])
        rate = np.polyfit(t[w], np.log(Epi[w]), 1)[0]
        lam = dispersion(np.array([1e-3, np.pi]), a)[1][-1]
        sep = np.linalg.norm(s["X"][:, 1] - s["X"][:, 0], axis=1)
        dev = np.abs(sep / sep0 - 1)
        tb = f"t = {t[np.argmax(dev > 0.1)]:.0f}" if (dev > 0.1).any() else "none by t = 150"
        print(f"  d={ct.dim(a):.3f}: measured {rate:.4f}, predicted {2 * lam:.4f};  separation off the control by >10%: {tb}")
    return res


# ---------------------------------------------------------------- figure
def plot(res, fname="two_body.png"):
    import matplotlib.pyplot as plt
    ink, ink2, grid, axis = "#191919", "#666666", "#e7e7e7", "#c2c2c2"
    col = {0.5: ink2, 0.495: "#84b9f3", 0.49: "#338ced", 0.45: "#0e3d7e"}
    lab = lambda a: f"d = {ct.dim(a):.3f}" if a != 0.5 else "d = 1 (control)"
    fig, ax = plt.subplots(2, 3, figsize=(15, 8.8))

    a0 = ax[0, 0]
    for a in [0.5, 0.49, 0.45]:
        r, coulomb, out = res["field"][a]
        a0.plot(r, out[16]["phi"] / coulomb, color=col[a], lw=1.8, label=lab(a))
    a0.axvline(16, color=ink2, lw=0.8, ls="--")
    a0.annotate("light cone r = t", (16.3, 1.25), color=ink2, fontsize=8)
    a0.set_ylim(-0.6, 1.6)
    a0.set_xlabel("distance r", color=ink2)
    a0.set_ylabel("φ(r, t) / Coulomb", color=ink2)
    a0.set_title("Field of a charge created at t = 0, seen at t = 16", fontsize=10.5, color=ink, loc="left")
    a0.legend(frameon=False, fontsize=8, labelcolor=ink2, loc="lower left")

    ref = res["sim"][0.5]
    a1 = ax[0, 1]
    for a in [0.5, 0.49, 0.45]:
        s = res["sim"][a]
        rel = s["X"][:, 1] - s["X"][:, 0]
        n = len(rel) if a != 0.45 else int(np.argmax(np.linalg.norm(rel, axis=1) > 8)) or len(rel)
        a1.plot(rel[:n, 0], rel[:n, 1], color=col[a], lw=1.4 if a != 0.5 else 3, label=lab(a), zorder=3 if a != 0.5 else 1)
    a1.set_aspect("equal")
    a1.set_xlim(-8, 8); a1.set_ylim(-8, 8)
    a1.set_xlabel("relative position x", color=ink2)
    a1.set_ylabel("relative position y", color=ink2)
    a1.set_title("Orbit of particle 2 around particle 1", fontsize=10.5, color=ink, loc="left")
    a1.legend(frameon=False, fontsize=8, labelcolor=ink2, loc="lower left")

    a2 = ax[0, 2]
    for a in A_RUNS:
        s = res["sim"][a]
        sep = np.linalg.norm(s["X"][:, 1] - s["X"][:, 0], axis=1)
        a2.plot(s["t"], sep, color=col[a], lw=1.6 if a != 0.5 else 3, label=lab(a), zorder=3 if a != 0.5 else 1)
    a2.set_ylim(0, 10)
    a2.set_xlabel("time t (blocks)", color=ink2)
    a2.set_ylabel("separation", color=ink2)
    a2.set_title("Separation: unchanged near d = 1, breakup at d = 0.87", fontsize=10.5, color=ink, loc="left")
    a2.legend(frameon=False, fontsize=8, labelcolor=ink2, loc="upper left")

    a3 = ax[1, 0]
    for a in A_RUNS:
        s = res["sim"][a]
        a3.semilogy(s["t"][1:], np.abs(s["E"][1:] / s["E"][0] - 1), color=col[a], lw=1.6, label=lab(a))
    a3.set_ylim(1e-9, 1e17)
    a3.set_xlabel("time t (blocks)", color=ink2)
    a3.set_ylabel("|E(t) / E(0) − 1|", color=ink2)
    a3.set_title("Energy: conserved only for d = 1", fontsize=10.5, color=ink, loc="left")
    a3.legend(frameon=False, fontsize=8, labelcolor=ink2, loc="upper left")

    a4 = ax[1, 1]
    s = res["sim"][0.49]
    a4.plot(s["t"], s["Ppart"][:, 0], color="#338ced", lw=1.6, label="particles, P_x")
    a4.plot(s["t"], s["Pfield"][:, 0] + s["Ppart"][0, 0], color="#f47230", lw=1.6, label="field, P_x  (shifted by P_x(0))")
    a4.plot(s["t"], (s["Ppart"] + s["Pfield"])[:, 0], color=ink, lw=2.2, label="total, P_x")
    a4.set_xlabel("time t (blocks)", color=ink2)
    a4.set_ylabel("momentum (x component)", color=ink2)
    a4.set_title("Momentum: exchanged with the field, total exact (d = 0.972)", fontsize=10.5, color=ink, loc="left")
    a4.legend(frameon=False, fontsize=8, labelcolor=ink2, loc="upper center", bbox_to_anchor=(0.5, -0.13), ncol=3)

    a5 = ax[1, 2]
    for a in A_RUNS:
        s = res["sim"][a]
        a5.semilogy(s["t"], s["Epi"], color=col[a], lw=1.6, label=lab(a))
        if a != 0.5:
            lam = dispersion(np.array([1e-3, np.pi]), a)[1][-1]
            t = s["t"]
            a5.semilogy(t, s["Epi"][60] * np.exp(2 * lam * (t - 60)), color=col[a], lw=0.8, ls="--")
    a5.set_ylim(1e-7, 1e15)
    a5.set_xlabel("time t (blocks)", color=ink2)
    a5.set_ylabel("field energy in the |k| = π shell", color=ink2)
    a5.set_title("Momentum gap at k = π grows like e^{2Λt} (dashed)".replace("e^{2Λt}", r"$e^{2\Lambda t}$"),
                 fontsize=10.5, color=ink, loc="left")
    a5.legend(frameon=False, fontsize=8, labelcolor=ink2, loc="upper left")

    for a in ax.ravel():
        a.grid(color=grid, lw=0.6)
        a.set_axisbelow(True)
        a.tick_params(colors=ink2, labelsize=9)
        for side in ["top", "right"]:
            a.spines[side].set_visible(False)
        for side in ["left", "bottom"]:
            a.spines[side].set_color(axis)
    fig.suptitle("Two particles in 3D with periodic Cantor time, interacting through a wave field", color=ink,
                 fontsize=12, x=0.02, ha="left")
    fig.tight_layout()
    fig.savefig(fname, dpi=150, facecolor="white")
    print(f"\nwrote {fname}")


if __name__ == "__main__":
    plot(run())
