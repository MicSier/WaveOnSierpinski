"""
Waves with fractal time: time is the middle-gap Cantor set C_a (dimension d = log 2 / log(1/a) < 1),
space is the real line.  a = 1/2 gives C_a = [0, 1] (d = 1) and the ordinary wave equation.

Time graph at level n: 2^n nodes at the centres of the level-n intervals of C_a, each carrying
mass m_i = 2^-n (the Cantor measure mu), joined by time edges of length dt_i (weight 1/dt_i).
With L_T the Laplacian of this graph and M_T = diag(m_i), the action

    S = integral dx [ 1/2 sum_edges (u_{i+1} - u_i)^2 / dt_i  -  1/2 sum_i m_i (d_x u_i)^2 ]

gives  L_T u + M_T d_x^2 u = 0.  For a Fourier mode e^{ikx} this is a kick-drift march in time:

    v <- v - k^2 m_i u     at each node (the Cantor mass couples space)
    u <- u + dt_i v        along each time edge (free drift: nothing couples different x)

Both steps have determinant 1, so the symplectic form (Wronskian) is conserved exactly;
the energy E = 1/2 integral (u_t^2 + u_x^2) dx is conserved only for a = 1/2.

The exact (n -> infinity) transfer matrix over [0,1] follows from self-similarity:
T(k) = A G A,  A = D T(k') D^-1,  k'^2 = (a/2) k^2,  G = drift over the middle gap,  D = diag(1, 1/a).

Run:  python cantor_time.py      (prints tables, writes cantor_time.png, about 30 s)
"""
import numpy as np

A_LIST = [0.5, 0.49, 0.45, 0.4, 1 / 3]          # d = 1, 0.97, 0.87, 0.76, 0.63
LEVEL = 14                                       # time-graph level for the pulses
SIGMA, XL = 0.15, 3.0                            # Gaussian pulse width, space period [-XL, XL]


def dim(a):
    return np.log(2) / np.log(1 / a)


# ---------------------------------------------------------------- time graph and march
def cantor_graph(a, n):
    """Node times (interval centres), masses 2^-n, and edge lengths (from 0, between nodes, to 1)."""
    lefts = np.array([0.0])
    for _ in range(n):
        lefts = np.concatenate([a * lefts, a * lefts + 1 - a])
    nodes = lefts + a**n / 2
    return nodes, np.full(len(nodes), 0.5**n), np.diff(np.r_[0.0, nodes, 1.0])


def march(a, n, k, every=1):
    """Transfer matrices T(k, t) on the level-n time graph, recorded every `every` nodes.
    Returns times and T with shape (n_times, 2, 2, n_k)."""
    nodes, m, dt = cantor_graph(a, n)
    k2 = k**2
    T = np.zeros((2, 2) + k.shape)
    T[0, 0] = T[1, 1] = 1                                   # rows: (u, v); columns: initial (u, v)
    ts, rec = [0.0], [T.copy()]
    for i in range(len(nodes)):
        T[0] += dt[i] * T[1]                                # drift
        if i % every == 0:
            ts.append(nodes[i]); rec.append(T.copy())
        T[1] -= k2 * m[i] * T[0]                            # kick
    T[0] += dt[-1] * T[1]
    ts.append(1.0); rec.append(T.copy())
    return np.array(ts), np.array(rec)


def taylor_coefficients(a, order=16):
    """C_j with T(k) = sum_j C_j (k^2)^j, from the self-similarity T(k) = A G A solved order by order."""
    q = a / 2
    D, Di = np.diag([1, 1 / a]), np.diag([1, a])
    G = np.array([[1, 1 - 2 * a], [0, 1]])
    Es2 = ((1 - a) * a / 2 + (1 - a)**2 / 2) / (1 - a**2)          # second moment of mu
    C = np.zeros((order + 1, 2, 2))
    C[0] = [[1, 1], [0, 1]]                                         # k = 0: free drift over [0,1]
    C[1] = [[-0.5, -(0.5 - Es2)], [-1, -0.5]]                       # first order: moments of mu
    A0 = D @ C[0] @ Di
    basis = np.eye(4).reshape(4, 2, 2)
    for j in range(2, order + 1):
        Aj = [q**i * D @ C[i] @ Di for i in range(j)]
        src = sum(Aj[i] @ G @ Aj[j - i] for i in range(1, j))
        lin = np.array([(q**j * (D @ X @ Di @ G @ A0 + A0 @ G @ D @ X @ Di)).ravel() for X in basis]).T
        C[j] = np.linalg.solve(np.eye(4) - lin, src.ravel()).reshape(2, 2)
    return C


def transfer_exact(k2, a, order=16):
    """Exact T(k) over [0,1] as (That, log scale): T = exp(log scale) * That. k2 may be negative.
    Start from the Taylor series at |k^2| <= 1 and apply T(k) = A G A as often as needed."""
    k2 = np.asarray(k2, dtype=float)
    q = a / 2
    C = taylor_coefficients(a, order)
    depth = np.maximum(0, np.ceil(np.log(np.maximum(np.abs(k2), 1e-300)) / np.log(1 / q))).astype(int)
    kk = k2 * q**depth
    T = np.tensordot(kk[..., None] ** np.arange(order + 1), C, axes=(-1, 0))
    logs = np.zeros(k2.shape)
    D, Di = np.diag([1, 1 / a]), np.diag([1, a])
    G = np.array([[1, 1 - 2 * a], [0, 1]])
    for step in range(1, depth.max() + 1 if depth.size else 1):
        on = depth >= step
        A = D @ T[on] @ Di
        Tn = A @ G @ A
        s = np.abs(Tn).max(axis=(-2, -1))
        T[on] = Tn / s[..., None, None]
        logs[on] = 2 * logs[on] + np.log(s)
    return T, logs


def log_energy_gain(T, logs, k):
    """log of the largest energy gain ||diag(k,1) T diag(1/k,1)||^2 over all initial data."""
    A = np.empty_like(T)
    A[..., 0, 0], A[..., 0, 1] = T[..., 0, 0], k * T[..., 0, 1]
    A[..., 1, 0], A[..., 1, 1] = T[..., 1, 0] / k, T[..., 1, 1]
    return 2 * (logs + np.log(np.linalg.norm(A, ord=2, axis=(-2, -1))))


# ---------------------------------------------------------------- experiments
def pulse(a, n=LEVEL, every=32):
    """u(x,0) = Gaussian, u_t(x,0) = 0 on the periodic line [-XL, XL]."""
    k = np.pi * np.arange(int(np.ceil(60 * XL / np.pi)) + 1) / XL
    c = SIGMA * np.sqrt(2 * np.pi) / XL * np.exp(-k**2 * SIGMA**2 / 2)
    c[0] /= 2                                                       # cosine series of u(x,0)
    ts, T = march(a, n, k, every)
    uh, vh = T[:, 0, 0] * c, T[:, 1, 0] * c
    x = np.linspace(-XL, XL, 601)
    u = uh @ np.cos(np.outer(k, x))
    E = (XL / 2) * (vh**2 + (k * uh)**2)[:, 1:].sum(1)              # Parseval
    return dict(x=x, t=ts, u=u, E=E / E[0])


def checks():
    k = np.array([3.0, 10.0, 50.0, 100.0])
    print("checks: graph (level 18) vs exact transfer matrix, Wronskian, classical case")
    for a in A_LIST:
        T, logs = transfer_exact(k**2, a)
        Te = T * np.exp(logs)[:, None, None]
        _, Tg = march(a, 18, k, every=10**9)
        Tg = np.moveaxis(Tg[-1], -1, 0)
        rel = (np.linalg.norm(Te - Tg, axis=(1, 2)) / np.linalg.norm(Te, axis=(1, 2))).max()
        wr = np.abs(np.linalg.det(T) - np.exp(-2 * logs)).max() / 1.0
        extra = f", |T11 - cos k| = {np.abs(Te[:, 0, 0] - np.cos(k)).max():.1e}" if a == 0.5 else ""
        print(f"  a={a:.3f}: graph vs exact {rel:.1e}, |det T - 1| / |T|^2 = {wr:.1e}{extra}")


def effective_speed(a, kappa):
    """log|T11(i kappa)| / kappa: propagation speed seen at spatial resolution 1/kappa (exponential type)."""
    T, logs = transfer_exact(-kappa**2, a)
    return (logs + np.log(np.abs(T[:, 0, 0]))) / kappa


def growth_exponent(a, kappa=np.logspace(6, 10, 40)):
    T, logs = transfer_exact(-kappa**2, a)
    return np.polyfit(np.log(kappa), np.log(logs + np.log(np.abs(T[:, 0, 0]))), 1)[0]


def run():
    checks()
    res = {"pulse": {a: pulse(a) for a in A_LIST}}
    print("\npulse sigma = 0.15 (level 14): energy and where the right pulse is at t = 1")
    for a, p in res["pulse"].items():
        right = p["x"] > 0
        print(f"  a={a:.3f} d={dim(a):.3f}: max|E/E0 - 1| = {np.abs(p['E'] - 1).max():8.3g}, "
              f"E(1)/E0 = {p['E'][-1]:8.3g}, peak at x = {p['x'][right][np.argmax(np.abs(p['u'][-1][right]))]:.2f}")

    kappa = np.logspace(0, 10, 41)
    res["kappa"] = kappa
    res["speed"] = {a: effective_speed(a, kappa) for a in A_LIST}
    print("\neffective speed log|T11(i kappa)|/kappa at resolution 1/kappa")
    sel = [0, 8, 16, 24, 32, 40]
    print("  kappa       " + " ".join(f"{kappa[i]:8.0e}" for i in sel))
    for a in A_LIST:
        print(f"  a={a:.3f}     " + " ".join(f"{res['speed'][a][i]:8.3f}" for i in sel))

    print("\ngrowth exponent of log|T(i kappa)| (kappa = 1e6..1e10) vs 2d/(1+d)")
    for a in A_LIST[1:] + [0.25]:
        d = dim(a)
        print(f"  a={a:.3f} d={d:.3f}: {growth_exponent(a):.4f}  vs  {2 * d / (1 + d):.4f}")

    print("\nreal k: exponent of the upper envelope of log(energy gain), k = 1e4..1e8, vs 2d/(1+d)")
    k = np.logspace(1, 8, 20000)
    bins = np.logspace(1, 8, 15)
    mid = np.sqrt(bins[1:] * bins[:-1])
    for a in A_LIST[2:]:
        lg = log_energy_gain(*transfer_exact(k**2, a), k)
        env = [lg[(k >= bins[i]) & (k < bins[i + 1])].max() for i in range(14)]
        d = dim(a)
        print(f"  a={a:.3f} d={d:.3f}: {np.polyfit(np.log(mid[6:]), np.log(env[6:]), 1)[0]:.3f}  vs  {2 * d / (1 + d):.3f}")

    print("\nlimit d -> 1")
    a_lim = [0.4995, 0.499, 0.498, 0.495, 0.49, 0.48, 0.47, 0.45]
    res["one_minus_d"] = np.array([1 - dim(a) for a in a_lim])
    res["pulse_dev"] = np.array([np.abs(pulse(a, n=16, every=64)["E"] - 1).max() for a in a_lim])
    print("  1-d                " + " ".join(f"{x:7.4f}" for x in res["one_minus_d"]))
    print("  pulse max|dE/E|/(1-d) " + " ".join(f"{x:7.2f}" for x in res["pulse_dev"] / res["one_minus_d"]))
    for kk in [2.0, 5.0, 10.0]:
        g = [log_energy_gain(*transfer_exact(np.array([kk**2]), a), kk)[0] for a in a_lim]
        print(f"  mode k={kk:4.0f} (gain-1)/(1-d) " + " ".join(f"{x:7.2f}" for x in np.expm1(g) / res["one_minus_d"]))
    return res


# ---------------------------------------------------------------- figure
def plot(res, fname="cantor_time.png"):
    import matplotlib.pyplot as plt
    from matplotlib.colors import LinearSegmentedColormap
    ink, ink2, grid, axis = "#191919", "#666666", "#e7e7e7", "#c2c2c2"
    diverging = LinearSegmentedColormap.from_list(
        "blue_red", ["#0e3d7e", "#338ced", "#b6d5f8", "#efefef", "#f7b9b9", "#ec4647", "#9e1f20"])
    col = dict(zip(A_LIST, [ink2, "#84b9f3", "#338ced", "#1b64be", "#0e3d7e"]))   # d = 1 grey, then darker = smaller d

    fig = plt.figure(figsize=(14, 8.6))
    gs = fig.add_gridspec(2, 15, height_ratios=[1, 1], hspace=0.42, wspace=1.2)
    for j, a in enumerate(A_LIST):
        ax = fig.add_subplot(gs[0, 3 * j:3 * j + 3])
        p = res["pulse"][a]
        vm = np.abs(p["u"]).max()
        ax.pcolormesh(p["x"], p["t"], p["u"], cmap=diverging, vmin=-vm, vmax=vm, shading="auto",
                      rasterized=True)
        ax.plot([0, 1], [0, 1], color=ink2, lw=0.8, ls="--")
        ax.plot([0, -1], [0, 1], color=ink2, lw=0.8, ls="--")
        ax.set_xlim(-2, 2)
        ax.set_title(f"a = {a:.3g},  d = {dim(a):.2f}\nE(1)/E(0) = {p['E'][-1]:.3g}", fontsize=10, color=ink, loc="left")
        ax.set_xlabel("x", color=ink2)
        if j == 0:
            ax.set_ylabel("t  (Cantor time)", color=ink2)
        ax.tick_params(colors=ink2, labelsize=8)

    ax1 = fig.add_subplot(gs[1, 0:5])
    for a in A_LIST:
        p = res["pulse"][a]
        ax1.semilogy(p["t"], p["E"], color=col[a], lw=2, label=f"d = {dim(a):.2f}")
    ax1.set_xlabel("t", color=ink2)
    ax1.set_ylabel("E(t) / E(0)", color=ink2)
    ax1.set_title("Energy of the pulse", fontsize=11, color=ink, loc="left")
    ax1.legend(frameon=False, fontsize=8, labelcolor=ink2)

    ax2 = fig.add_subplot(gs[1, 5:10])
    for a in A_LIST:
        ax2.semilogx(res["kappa"], res["speed"][a], color=col[a], lw=2, label=f"d = {dim(a):.2f}")
    ax2.set_ylim(0, 1.05)
    ax2.set_xlabel("spatial resolution  κ = 1 / length", color=ink2)
    ax2.set_ylabel("propagation speed  log|T₁₁(iκ)| / κ", color=ink2)
    ax2.set_title("Light cone at coarse scales only", fontsize=11, color=ink, loc="left")
    ax2.legend(frameon=False, fontsize=8, labelcolor=ink2, loc="lower left")

    ax3 = fig.add_subplot(gs[1, 10:15])
    x = res["one_minus_d"]
    ax3.loglog(x, res["pulse_dev"], color="#1b64be", lw=2, marker="o", ms=5, label="pulse, max |E/E(0) − 1|")
    ax3.loglog(x, x, color=ink2, lw=1, ls="--", label="1 − d")
    ax3.set_xlabel("1 − d", color=ink2)
    ax3.set_ylabel("energy violation", color=ink2)
    ax3.set_title("Energy conservation returns as d → 1", fontsize=11, color=ink, loc="left")
    ax3.legend(frameon=False, fontsize=8, labelcolor=ink2, loc="upper left")

    for ax in (ax1, ax2, ax3):
        ax.grid(color=grid, lw=0.6)
        ax.set_axisbelow(True)
        ax.tick_params(colors=ink2, labelsize=9)
        for side in ["top", "right"]:
            ax.spines[side].set_visible(False)
        for side in ["left", "bottom"]:
            ax.spines[side].set_color(axis)
    fig.suptitle("Wave equation with Cantor time (dimension d) and space ℝ: a Gaussian pulse u(x, t), "
                 "dashed = light cone |x| = t", color=ink, fontsize=12, x=0.02, ha="left")
    fig.savefig(fname, dpi=150, facecolor="white", bbox_inches="tight")
    print(f"\nwrote {fname}")


if __name__ == "__main__":
    plot(run())
