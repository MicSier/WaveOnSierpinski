"""
Light-cone experiment for the d'Alembertian on the Sierpinski gasket.

We solve  M u'' + K u = 0  (i.e. Box u = u'' + M^{-1} K u = 0)  on the level-l
gasket graph, with K = (5/3)^l L the renormalised energy matrix (as in main.py)
and two choices of the mass matrix M in the kinetic energy  1/2 u'^T M u':

  * "uniform"  - the standard self-similar measure, mass 3^-l per cell
  * "kusuoka"  - the Kusuoka energy measure nu = nu_h1 + nu_h2

Initial data: u(0) = 0, u'(0) = v, where v is a fixed piecewise-harmonic tent
supported in the corner cell of level K_LEVEL (same function on every level l).

For each vertex we record the arrival time T_eps = first t with |u(t,x)| >= eps*max|u|
and compare it with d_H(x, supp v), the geodesic distance on the harmonic gasket.
A finite-speed (relativistic) wave has T_eps -> d_H / c as eps -> 0;
an infinite-speed wave has T_eps -> 0 everywhere.

Run:  python lightcone.py [max_level]   (default 7; prints a table, writes lightcone.png)
"""
import numpy as np
from scipy.linalg import eigh
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import dijkstra

S3 = np.sqrt(3)
V0 = np.array([[0.0, 0.0], [1.0, 0.0], [0.5, S3 / 2]])
R = 3 / 5            # energy renormalisation factor r
K_LEVEL = 2          # level of the corner cell carrying the initial velocity
LEVELS = [4, 5, 6, 7]
EPS = [1e-2, 1e-4, 1e-6, 1e-8]


# ---------------------------------------------------------------- geometry
def _key(p):
    return tuple(np.round(np.asarray(p) * 1e8).astype(np.int64))


def sierpinski_cells(level):
    """Level-l gasket graph: positions (n,2), edges (m,2), cells (3^l,3)."""
    tris = [V0.copy()]
    for _ in range(level):
        tris = [0.5 * t + 0.5 * V0[i] for t in tris for i in range(3)]
    index, pos, cells = {}, [], []
    for t in tris:
        ids = []
        for p in t:
            k = _key(p)
            if k not in index:
                index[k] = len(pos)
                pos.append(p)
            ids.append(index[k])
        cells.append(ids)
    cells = np.array(cells)
    edges = np.unique(np.sort(np.vstack([cells[:, [0, 1]], cells[:, [1, 2]],
                                         cells[:, [2, 0]]]), axis=1), axis=0)
    return np.array(pos), edges, cells, index


def graph_laplacian(n, edges):
    A = np.zeros((n, n))
    A[edges[:, 0], edges[:, 1]] = A[edges[:, 1], edges[:, 0]] = 1
    return np.diag(A.sum(1)) - A


def harmonic_extension(L, bnd, vals):
    """Solve L_II h_I = -L_IB h_B: the (piecewise) harmonic function with given values."""
    n = L.shape[0]
    h = np.zeros(n)
    h[bnd] = vals
    inner = np.setdiff1d(np.arange(n), bnd)
    h[inner] = np.linalg.solve(L[np.ix_(inner, inner)], -L[np.ix_(inner, bnd)] @ vals)
    return h


def lump(n, cells, cell_mass):
    """Vertex masses: each cell gives a third of its mass to each corner."""
    m = np.zeros(n)
    np.add.at(m, cells.ravel(), np.repeat(cell_mass / 3, 3))
    return m


# ---------------------------------------------------------------- one level
def setup(level):
    pos, edges, cells, index = sierpinski_cells(level)
    n = len(pos)
    L = graph_laplacian(n, edges)
    K = L / R**level                                   # E(u) = u^T K u

    # harmonic embedding Phi = (h1, h2), E-orthonormal basis of harmonic functions mod constants
    b0 = np.array([index[_key(p)] for p in V0])
    h1 = harmonic_extension(L, b0, np.array([1, -1, 0]) / np.sqrt(6))
    h2 = harmonic_extension(L, b0, np.array([1, 1, -2]) / np.sqrt(18))
    Phi = np.column_stack([h1, h2])

    # cell measures
    mu_cell = np.full(len(cells), 3.0**-level)
    dPhi2 = sum(np.sum((Phi[cells[:, a]] - Phi[cells[:, b]])**2, axis=1)
                for a, b in [(0, 1), (1, 2), (2, 0)])
    nu_cell = dPhi2 / R**level                         # nu(cell) = energy of h1 and h2 on the cell
    masses = {"uniform": lump(n, cells, mu_cell), "kusuoka": lump(n, cells, nu_cell)}

    # geodesic distance on the harmonic gasket, edge length |Phi(x) - Phi(y)|
    w = np.linalg.norm(Phi[edges[:, 0]] - Phi[edges[:, 1]], axis=1)
    G = csr_matrix((np.r_[w, w], (np.r_[edges[:, 0], edges[:, 1]], np.r_[edges[:, 1], edges[:, 0]])),
                   shape=(n, n))

    # initial velocity: tent at corner 0 of level K_LEVEL, harmonically extended
    vk = sierpinski_cells(K_LEVEL)[0]
    bk = np.array([index[_key(p)] for p in vk])
    v = harmonic_extension(L, bk, (np.linalg.norm(vk, axis=1) < 1e-12).astype(float))
    x, y = pos[:, 0], pos[:, 1]
    tol, s = 1e-9, 0.5**K_LEVEL                         # closed corner cell of side s
    in_cell = (y >= -tol) & (y <= S3 * x + tol) & (y <= S3 * (s - x) + tol)
    d_H = dijkstra(G, indices=np.flatnonzero(in_cell), min_only=True)

    return dict(n=n, K=K, masses=masses, v=v, d_H=d_H, nu_total=nu_cell.sum(),
                pos=pos, edges=edges, Phi=Phi, index=index)


def arrival_times(K, m, v, t, eps_list):
    """Spectral solution of M u'' + K u = 0, u(0)=0, u'(0)=v; first-passage times."""
    lam, ph = eigh(K, np.diag(m))                      # K ph = lam M ph,  ph^T M ph = I
    lam = np.clip(lam, 0, None)
    c = ph.T @ (m * v)
    w = np.sqrt(lam)
    with np.errstate(divide="ignore", invalid="ignore"):
        S = np.where(w[:, None] > 1e-9, np.sin(np.outer(w, t)) / w[:, None], t[None, :])
    U = np.abs(ph @ (c[:, None] * S))                  # |u(x, t)|, shape (n, nt)
    A = U.max()
    T = {}
    for eps in eps_list:
        hit = U >= eps * A
        T[eps] = np.where(hit.any(1), t[hit.argmax(1)], np.nan)
    return T, lam[1:4]


def run(levels=LEVELS, eps_list=EPS, nt=1500):
    out = {}
    for level in levels:
        S = setup(level)
        t = np.linspace(0, 1.25 * S["d_H"].max(), nt)
        for name, m in S["masses"].items():
            T, lam = arrival_times(S["K"], m, S["v"], t, eps_list)
            out[name, level] = dict(T=T, lam=lam, d=S["d_H"])
        print(f"level {level}: n = {S['n']}, nu(K) = {S['nu_total']:.6f}, "
              f"lambda_1..3 uniform = {np.round(out['uniform', level]['lam'], 3)}, "
              f"kusuoka = {np.round(out['kusuoka', level]['lam'], 3)}")
    return out


def speed_table(out, levels=LEVELS, eps_list=EPS):
    """Median of d_H / T_eps over vertices with d_H > 0.3 * max d_H (apparent speed)."""
    print("\napparent speed  median(d_H / T_eps)  over far vertices")
    print(f"{'measure':8s} {'level':>5s} " + " ".join(f"{e:>9.0e}" for e in eps_list))
    for name in ["uniform", "kusuoka"]:
        for level in levels:
            r = out[name, level]
            far = r["d"] > 0.3 * r["d"].max()
            row = [np.nanmedian(r["d"][far] / r["T"][e][far]) for e in eps_list]
            print(f"{name:8s} {level:5d} " + " ".join(f"{s:9.3f}" for s in row))


def plot(out, levels=LEVELS, eps_list=EPS, fname="lightcone.png"):
    import matplotlib.pyplot as plt
    ink, ink2, grid = "#191919", "#666666", "#e7e7e7"
    shades = ["#84b9f3", "#338ced", "#1b64be", "#0e3d7e"]   # one hue, light -> dark = eps large -> small
    titles = {"uniform": "Uniform masses (self-similar measure)",
              "kusuoka": "Kusuoka masses (energy measure)"}
    fig, ax = plt.subplots(2, 2, figsize=(10, 8), sharey="row")
    top = levels[-1]
    for j, name in enumerate(["uniform", "kusuoka"]):
        # top row: arrival time vs distance at the finest level (median per distance bin)
        r = out[name, top]
        bins = np.linspace(0, r["d"].max(), 26)
        mid = 0.5 * (bins[1:] + bins[:-1])
        which = np.digitize(r["d"], bins[1:-1])
        a = ax[0, j]
        for eps, col in zip(eps_list, shades):
            med = [np.nanmedian(r["T"][eps][which == b]) if np.any(which == b) else np.nan
                   for b in range(len(mid))]
            a.plot(mid, med, color=col, lw=2, label=f"ε = {eps:.0e}")
        a.plot([0, bins[-1]], [0, bins[-1]], color=ink2, lw=1, ls="--", label="speed 1:  T = d_H")
        a.set_title(f"{titles[name]}, level {top}", color=ink, fontsize=11, loc="left")
        a.set_xlabel("distance from the source cell, d_H", color=ink2)
        # bottom row: apparent speed vs level
        b = ax[1, j]
        ends = []
        for eps, col in zip(eps_list, shades):
            s = []
            for level in levels:
                q = out[name, level]
                far = q["d"] > 0.3 * q["d"].max()
                s.append(np.nanmedian(q["d"][far] / q["T"][eps][far]))
            b.plot(levels, s, color=col, lw=2, marker="o", ms=5)
            ends.append((s[-1], f"ε = {eps:.0e}"))
        b.plot([levels[0] - 0.2, levels[-1]], [1, 1], color=ink2, lw=1, ls="--")
        ends.sort()
        ys = [e[0] for e in ends]
        for k in range(1, len(ys)):                       # keep end labels apart
            ys[k] = max(ys[k], ys[k - 1] + 0.12)
        for (y_end, text), y_lab in zip(ends, ys):
            b.annotate(text, (levels[-1], y_end), xytext=(levels[-1] + 0.15, y_lab),
                       va="center", fontsize=8, color=ink2)
        b.set_xticks(levels)
        b.set_xlim(levels[0] - 0.2, levels[-1] + 0.9)
        b.set_xlabel("gasket level ℓ", color=ink2)
    ax[0, 0].set_ylabel("arrival time T_ε", color=ink2)
    ax[1, 0].set_ylabel("apparent speed  median(d_H / T_ε)", color=ink2)
    ax[0, 0].legend(frameon=False, fontsize=9, labelcolor=ink2)
    for a in ax.ravel():
        a.grid(color=grid, lw=0.6)
        a.set_axisbelow(True)
        a.tick_params(colors=ink2, labelsize=9)
        for side in ["top", "right"]:
            a.spines[side].set_visible(False)
        for side in ["left", "bottom"]:
            a.spines[side].set_color("#c2c2c2")
    fig.suptitle("First arrival of a wave started in the corner cell: a light cone appears only with Kusuoka masses",
                 color=ink, fontsize=12, x=0.02, ha="left")
    fig.tight_layout()
    fig.savefig(fname, dpi=150, facecolor="white")
    print(f"\nwrote {fname}")


if __name__ == "__main__":
    import sys
    top = int(sys.argv[1]) if len(sys.argv) > 1 else 7   # level 8: ~10k vertices, several minutes, ~5 GB RAM
    levels = list(range(4, top + 1))
    out = run(levels)
    speed_table(out, levels)
    plot(out, levels)
