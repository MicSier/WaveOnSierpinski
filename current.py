"""
Energy current on the Sierpinski gasket and what is (not) conserved.

For  M u'' + L u = 0  with edge weights w_ij (= A_ij / r^l on the gasket) define

    node energy     e_i  = 1/2 m_i u_i'^2 + 1/4 sum_j w_ij (u_i - u_j)^2
    edge current    J_ij = 1/2 w_ij (u_i - u_j)(u_i' + u_j')          (energy flowing i -> j)

Then  e_i' = - sum_j J_ij  exactly (local conservation, no symmetry needed),
E = sum_i e_i is conserved (time-translation symmetry), and the momentum-like total

    P = sum_edges J_ij (y_j - y_i)

(y = position of the node) is conserved only when space has translations.
On the gasket with Kusuoka masses we take y = Phi, the harmonic coordinates, where the
light-cone experiment found speed 1; there |P| <= E is the relativistic bound.

Systems compared:
  * gasket, Kusuoka masses, P in harmonic coordinates (levels 4..7)
  * gasket, uniform masses, P in Euclidean coordinates
  * flat triangular-lattice torus (control: translations exist, P must be conserved)

Initial data on the gasket: u(0) = tent at A, u'(0) = tent at B, piecewise-harmonic
tents of level 2 (the same finite-energy functions at every level l).

Run:  python current.py      (prints a table, writes current.png)
"""
import numpy as np
from scipy.linalg import eigh
import lightcone as lc

LEVELS = [4, 5, 6, 7]
TENT_LEVEL = 2
A = np.array([0.25, 0.0])        # u(0)  = tent at A
B = np.array([0.50, 0.0])        # u'(0) = tent at B
T_END = 1.5
SNAP_TIMES = [0.05, 0.25, 0.5]   # times of the current snapshots in the figure


# ---------------------------------------------------------------- dynamics
class Wave:
    """Exact solution of M u'' + K u = 0 from the generalised eigenproblem K phi = lam M phi."""

    def __init__(self, K, m, u0, v0):
        lam, ph = eigh(K, np.diag(m))                    # ph^T M ph = I
        self.w = np.sqrt(np.clip(lam, 0, None))[:, None]
        self.ph = ph
        self.a = (ph.T @ (m * u0))[:, None]
        self.b = (ph.T @ (m * v0))[:, None]

    def __call__(self, t):
        w, wt = self.w, self.w * t[None, :]
        with np.errstate(divide="ignore", invalid="ignore"):
            sinc = np.where(w > 1e-9, np.sin(wt) / w, t[None, :])
        U = self.ph @ (self.a * np.cos(wt) + self.b * sinc)
        V = self.ph @ (-self.a * w * np.sin(wt) + self.b * np.cos(wt))
        return U, V


def node_energy(U, V, m, edges, w):
    i, j = edges[:, 0], edges[:, 1]
    e = 0.5 * m[:, None] * V**2
    half_pot = 0.25 * w[:, None] * (U[i] - U[j])**2     # each edge gives half its energy to each end
    np.add.at(e, i, half_pot)
    np.add.at(e, j, half_pot)
    return e


def edge_current(U, V, edges, w):
    i, j = edges[:, 0], edges[:, 1]
    return 0.5 * w[:, None] * (U[i] - U[j]) * (V[i] + V[j])


def divergence(J, edges, n):
    d = np.zeros((n, J.shape[1]))
    np.add.at(d, edges[:, 0], J)
    np.add.at(d, edges[:, 1], -J)
    return d


def analyse(K, m, edges, disp, u0, v0, t, h=1e-7):
    """Energy E(t), momentum P(t), current J and the local-balance residual for one system."""
    w = -K[edges[:, 0], edges[:, 1]]
    wave = Wave(K, m, u0, v0)
    U, V = wave(t)
    e = node_energy(U, V, m, edges, w)
    J = edge_current(U, V, edges, w)
    # local balance  e_i' + div J = 0, with e_i' from a centred difference in time
    de = (node_energy(*wave(t + h), m, edges, w) - node_energy(*wave(t - h), m, edges, w)) / (2 * h)
    resid = np.abs(de + divergence(J, edges, len(m))).max() / np.abs(de).max()
    return dict(t=t, E=e.sum(0), P=J.T @ disp, J=J, resid=resid)


# ---------------------------------------------------------------- systems
def gasket(level, t):
    S = lc.setup(level)
    vk = lc.sierpinski_cells(TENT_LEVEL)[0]
    bk = np.array([S["index"][lc._key(p)] for p in vk])
    tent = lambda p: lc.harmonic_extension(S["K"], bk, (np.linalg.norm(vk - p, axis=1) < 1e-12).astype(float))
    u0, v0 = tent(A), tent(B)
    e = S["edges"]
    dPhi = S["Phi"][e[:, 1]] - S["Phi"][e[:, 0]]
    dx = S["pos"][e[:, 1]] - S["pos"][e[:, 0]]
    out = {"kusuoka": analyse(S["K"], S["masses"]["kusuoka"], e, dPhi, u0, v0, t),
           "uniform": analyse(S["K"], S["masses"]["uniform"], e, dx, u0, v0, t)}
    return S, out


def triangular_torus(N):
    """N x N triangular lattice with periodic boundary: positions, edges, edge vectors."""
    a, b = np.meshgrid(np.arange(N), np.arange(N), indexing="ij")
    a, b = a.ravel(), b.ravel()
    idx = lambda p, q: (p % N) + N * (q % N)
    steps = [((1, 0), (1.0, 0.0)), ((0, 1), (0.5, np.sqrt(3) / 2)), ((-1, 1), (-0.5, np.sqrt(3) / 2))]
    edges = np.vstack([np.column_stack([idx(a, b), idx(a + da, b + db)]) for (da, db), _ in steps])
    disp = np.vstack([np.tile(vec, (N * N, 1)) for _, vec in steps])
    pos = np.column_stack([a + 0.5 * b, np.sqrt(3) / 2 * b])
    return pos, edges, disp


def flat(t_frac, N=40):
    """Control: same kind of data (u(0) bump at A, u'(0) bump at B) on a flat torus."""
    pos, edges, disp = triangular_torus(N)
    K = np.zeros((N * N, N * N))
    K[edges[:, 0], edges[:, 1]] = K[edges[:, 1], edges[:, 0]] = -1
    K[np.diag_indices(N * N)] = -K.sum(1)
    c = np.sqrt(1.5)                                      # long-wave speed of this lattice
    centre = pos.mean(0)
    bump = lambda x0: np.exp(-np.sum((pos - x0)**2, 1) / (2 * 2.5**2))
    u0, v0 = bump(centre), c * bump(centre + [4.0, 0.0]) / 4.0
    return analyse(K, np.ones(N * N), edges, disp, u0, v0, t_frac * N / (2 * c))


def along_P0(P):
    """Component of P(t) along the initial direction P(0)/|P(0)|."""
    return P @ (P[0] / np.linalg.norm(P[0]))


def run(levels=LEVELS, nt=601):
    t = np.linspace(0, T_END, nt)
    res, S_all = {}, {}
    for level in levels:
        S_all[level], out = gasket(level, t)
        for name, r in out.items():
            res[name, level] = r
    res["flat"] = flat(t / T_END)
    return S_all, res


def report(res, levels=LEVELS):
    print(f"{'system':9s} {'level':>5s} {'max|E/E0-1|':>12s} {'balance':>9s} {'|P(0)|/E':>9s} "
          f"{'P.P^(0)/E  min':>15s} {'max':>6s} {'max|P|/E':>9s} {'rms diff to top level':>22s}")
    rows = [("flat", None)] + [(n, l) for n in ["kusuoka", "uniform"] for l in levels]
    for name, level in rows:
        r = res[name] if level is None else res[name, level]
        E, P = r["E"], r["P"]
        q = along_P0(P) / E
        diff = ""
        if level is not None and level != levels[-1]:
            top = res[name, levels[-1]]
            d = np.linalg.norm(P / E[:, None] - top["P"] / top["E"][:, None], axis=1)
            diff = f"{np.sqrt(np.mean(d**2)):.3f}"
        print(f"{name:9s} {'' if level is None else level:>5} {np.abs(E / E[0] - 1).max():12.1e} "
              f"{r['resid']:9.1e} {np.linalg.norm(P[0]) / E[0]:9.3f} {q.min():15.3f} {q.max():6.3f} "
              f"{(np.linalg.norm(P, axis=1) / E).max():9.3f} {diff:>22s}")


def plot(S_all, res, levels=LEVELS, draw_level=6, fname="current.png"):
    import matplotlib.pyplot as plt
    from matplotlib.collections import LineCollection
    from matplotlib.colors import LinearSegmentedColormap
    ink, ink2, grid, axis = "#191919", "#666666", "#e7e7e7", "#c2c2c2"
    diverging = LinearSegmentedColormap.from_list(
        "blue_red", ["#0e3d7e", "#338ced", "#b6d5f8", "#efefef", "#f7b9b9", "#ec4647", "#9e1f20"])
    shades = {5: "#84b9f3", 6: "#257de0", 7: "#0e3d7e"}
    orange = "#f47230"

    fig, ax = plt.subplot_mosaic([["a", "a", "b", "b", "c", "c"], ["p", "p", "p", "e", "e", "e"]],
                                 figsize=(11, 8.2), height_ratios=[1, 1.05])

    # top row: energy current on the edges, Kusuoka masses
    S, r = S_all[draw_level], res["kusuoka", draw_level]
    pos, edges, t = S["pos"], S["edges"], r["t"]
    segs = pos[edges]
    k_snap = [int(np.argmin(np.abs(t - s))) for s in SNAP_TIMES]
    # colour = rightward component of the flow on each edge: red to the right, blue to the left
    ex = (segs[:, 1, 0] - segs[:, 0, 0]) / np.linalg.norm(segs[:, 1] - segs[:, 0], axis=1)
    flow = r["J"] * ex[:, None]
    vmax = max(np.abs(flow[:, k]).max() for k in k_snap)
    signed_sqrt = lambda x: np.sign(x) * np.sqrt(np.abs(x) / vmax)   # sqrt scale shows weaker flow too
    for key, k in zip("abc", k_snap):
        a = ax[key]
        a.add_collection(LineCollection(segs, colors=grid, linewidths=0.5))
        f = flow[:, k]
        show = np.flatnonzero(np.abs(f) > 0.005 * vmax)
        show = show[np.argsort(np.abs(f[show]))]                 # strongest drawn on top
        a.add_collection(LineCollection(segs[show], array=signed_sqrt(f[show]), cmap=diverging,
                                        norm=plt.Normalize(-1, 1), linewidths=1.8))
        for p, lab in [(A, "A"), (B, "B")]:
            a.annotate(lab, p, xytext=(0, -11), textcoords="offset points", ha="center", fontsize=9, color=ink2)
        P = r["P"][k]
        a.set_title(f"t = {t[k]:.2f}    |P| / E = {np.linalg.norm(P) / r['E'][k]:.2f}",
                    fontsize=10, color=ink, loc="left")
        a.set_xlim(-0.03, 1.03)
        a.set_ylim(-0.08, 0.9)
        a.set_aspect("equal")
        a.axis("off")

    # bottom left: momentum along its initial direction
    a = ax["p"]
    f = res["flat"]
    a.plot(t, along_P0(f["P"]) / f["E"], color=ink2, lw=2, label="flat lattice (control, time rescaled)")
    for level in [l for l in levels if l in shades]:
        q = res["kusuoka", level]
        a.plot(t, along_P0(q["P"]) / q["E"], color=shades[level], lw=2,
               label=f"gasket, Kusuoka masses, level {level}")
    q = res["uniform", levels[-1]]
    a.plot(t, along_P0(q["P"]) / q["E"], color=orange, lw=2,
           label=f"gasket, uniform masses, level {levels[-1]}")
    a.axhline(0, color=axis, lw=0.8)
    a.set_xlabel("time t", color=ink2)
    a.set_ylabel("momentum along its initial direction,  P(t)·P̂(0) / E", color=ink2)
    a.set_title("Momentum: conserved only on the flat lattice", fontsize=11, color=ink, loc="left")
    a.legend(frameon=False, fontsize=8, labelcolor=ink2, loc="upper center", bbox_to_anchor=(0.5, -0.13),
             ncol=2)

    # bottom right: energy drift
    a = ax["e"]
    for q, col, lab in [(res["flat"], ink2, "flat lattice"),
                        (res["kusuoka", levels[-1]], shades.get(levels[-1], "#0e3d7e"), f"Kusuoka, level {levels[-1]}"),
                        (res["uniform", levels[-1]], orange, f"uniform, level {levels[-1]}")]:
        a.semilogy(t[1:], np.maximum(np.abs(q["E"][1:] / q["E"][0] - 1), 1e-17), color=col, lw=1.5, label=lab)
    a.set_ylim(1e-17, 1e-2)
    a.set_xlabel("time t", color=ink2)
    a.set_ylabel("|E(t) / E(0) − 1|", color=ink2)
    a.set_title("Energy: conserved everywhere (round-off level)", fontsize=11, color=ink, loc="left")
    a.legend(frameon=False, fontsize=8, labelcolor=ink2, loc="upper right")

    for key in "pe":
        a = ax[key]
        a.grid(color=grid, lw=0.6)
        a.set_axisbelow(True)
        a.tick_params(colors=ink2, labelsize=9)
        for side in ["top", "right"]:
            a.spines[side].set_visible(False)
        for side in ["left", "bottom"]:
            a.spines[side].set_color(axis)
    fig.suptitle(f"Energy current J on the edges, Kusuoka masses, level {draw_level}:  "
                 f"red = energy flowing right, blue = flowing left (square-root scale)",
                 color=ink, fontsize=12, x=0.02, ha="left")
    fig.tight_layout()
    fig.savefig(fname, dpi=150, facecolor="white")
    print(f"\nwrote {fname}")


if __name__ == "__main__":
    S_all, res = run()
    report(res)
    plot(S_all, res)
