"""
Voigt's test for Cantor time: repeat the Cantor block periodically (time = C_a + Z) and ask whether
plane waves keep their form, i.e. whether a boost can survive.

For wavenumber k the one-block transfer matrix T(k) (det T = 1) moves (u, v) from t = N to t = N + 1.
  * |tr T| < 2  (band):  eigenvalues e^{+-i theta}, the mode is a Bloch wave e^{ikx - i theta t} p(t)
                          with p 1-periodic; theta(k) is the dispersion relation.
  * |tr T| > 2  (gap):   eigenvalues e^{+-Lambda}, the mode grows like e^{Lambda t}.
A boost maps the dispersion curve to itself only if theta = k (the light cone), and maps a Bloch wave
to a plane wave only if p is constant.  So Voigt's argument survives where theta(k) ~ k and p ~ const.

theta(k) is unfolded by counting the turning points of tr T(k)/2 (one per gap, open or closed).

Run:  python voigt.py      (prints tables, writes voigt.png, about 30 s)
"""
import numpy as np
import cantor_time as ct

A_LIST = ct.A_LIST                                 # d = 1, 0.97, 0.87, 0.76, 0.63
J = np.array([[0.0, 1.0], [-1.0, 0.0]])


def dispersion(k, a):
    """Unfolded quasi-frequency theta(k), growth rate Lambda(k) (0 in bands) and tr T / 2."""
    T, logs = ct.transfer_exact(k**2, a)
    tr = T[:, 0, 0] + T[:, 1, 1]
    sgn, logc = np.sign(tr), logs + np.log(np.abs(tr) / 2)
    c = sgn * np.exp(np.minimum(logc, 50))
    f = sgn * np.log1p(np.exp(np.minimum(logc, 700)))          # monotone in c, safe for huge |c|
    df = np.sign(np.diff(f))
    n = np.r_[0, np.cumsum(np.r_[0, (df[1:] != df[:-1]).astype(int)])]
    ac = np.arccos(np.clip(c, -1, 1))
    theta = n * np.pi + np.where(n % 2 == 0, ac, np.pi - ac)
    lam = np.where(logc > 0, logc + np.log1p(np.sqrt(np.clip(-np.expm1(-2 * np.minimum(logc, 350)), 0, None))), 0.0)
    return theta, lam, c


def beta_exact(a):
    """theta/k - 1 = beta k^2 + ... for long waves: beta = 1/24 - (coefficient of k^4 in tr T / 2)."""
    C = ct.taylor_coefficients(a)
    return 1 / 24 - (C[2, 0, 0] + C[2, 1, 1]) / 2


def gaps(k, lam):
    g = lam > 0
    e = np.flatnonzero(np.diff(g.astype(int)))
    return [(k[e[i] + 1], k[e[i + 1]], lam[e[i] + 1:e[i + 1] + 1].max()) for i in range(0, len(e) - 1, 2)]


def bloch_deviation(a, k, n=14):
    """max |p - <p>| / |<p>| for the Bloch wave of the first band (theta in (0, pi)), on the level-n graph."""
    ts, Tg = ct.march(a, n, np.array([k]))
    T = Tg[-1][..., 0]
    ev, V = np.linalg.eig(T)
    j = np.argmax(ev.imag)
    theta, w = np.angle(ev[j]), V[:, j]
    u = Tg[:, 0, :, 0] @ w
    t = np.linspace(0, 1, 20001)                                  # u is linear in t between nodes
    p = (np.interp(t, ts, u.real) + 1j * np.interp(t, ts, u.imag)) * np.exp(-1j * theta * t)
    return np.abs(p - p.mean()).max() / abs(p.mean())


def floquet_energy(a, k, blocks=500):
    """Standard energy E and the invariant form Q = x^T S x, S = sym(J T), over many blocks (band k)."""
    T, logs = ct.transfer_exact(np.array([k**2]), a)
    T = T[0] * np.exp(logs[0])
    S = (J @ T - T.T @ J) / 2
    S = S if np.linalg.eigvalsh(S)[0] > 0 else -S
    x, E, Q = np.array([1.0, 0.0]), [], []
    for _ in range(blocks):
        E.append(0.5 * (x[1]**2 + (k * x[0])**2)); Q.append(x @ S @ x)
        x = T @ x
    return np.array(E) / E[0], np.array(Q) / Q[0]


def run():
    res = {}
    k = np.linspace(1e-3, 40, 400001)
    res["k"] = k
    res["disp"] = {a: dispersion(k, a) for a in A_LIST}

    print("long waves: theta/k - 1 = beta k^2 (exact vs fit), Bloch-wave deviation eta at k = 1, 2")
    for a in A_LIST[1:] + [0.499, 0.495, 0.48]:
        th = res["disp"][a][0] if a in res["disp"] else dispersion(k, a)[0]
        sm = (k > 0.02) & (k < 0.3)
        fit = np.polyfit(k[sm]**2, th[sm] / k[sm] - 1, 2)[1]
        b, d = beta_exact(a), ct.dim(a)
        eta = [bloch_deviation(a, kk) for kk in (1.0, 2.0)]
        print(f"  a={a:.3f} 1-d={1-d:.4f}: beta={b:.3e} (fit {fit:.3e}), beta/(1-d)^2={b/(1-d)**2:.4f};  "
              f"eta(1)={eta[0]:.2e}, eta(2)={eta[1]:.2e}, eta(1)/(1-d)={eta[0]/(1-d):.3f}")

    print("\nfirst momentum gaps (k-intervals with |tr T| > 2) and largest growth rate Lambda in each")
    for a in [0.499, 0.495] + A_LIST[1:]:
        lam = res["disp"][a][1] if a in res["disp"] else dispersion(k, a)[1]
        g = gaps(k, lam)
        d = ct.dim(a)
        txt = ", ".join(f"[{g0:.3f}, {g1:.3f}] Λ={L:.3f}" for g0, g1, L in g[:3])
        print(f"  a={a:.3f} 1-d={1-d:.4f}: first-gap width/(1-d) = {(g[0][1]-g[0][0])/(1-d):.2f};  {txt}")

    print("\nfraction of k in stable bands, and first k where |theta/k - 1| > 1%")
    for a in [0.499] + A_LIST:
        th, lam, _ = res["disp"][a] if a in res["disp"] else dispersion(k, a)
        band = lam == 0
        dev = np.abs(th / k - 1) > 0.01
        kv = f"{k[np.argmax(dev)]:.2f}" if dev.any() else "none below 40"
        print(f"  a={a:.3f} d={ct.dim(a):.3f}: k<5: {band[k<5].mean():.3f}, 5-20: {band[(k>5)&(k<20)].mean():.3f}, "
              f"20-40: {band[k>20].mean():.3f};  1% deviation from k = {kv}")

    print("\nconservation over 500 blocks: band modes keep Q = x^T S x, the ordinary energy E oscillates")
    res["floquet"] = {}
    for a, kk in [(0.45, 2.5), (1 / 3, 1.0), (1 / 3, 2.5), (1 / 3, 4.0)]:
        E, Q = floquet_energy(a, kk)
        res["floquet"][a, kk] = (E, Q)
        print(f"  a={a:.3f} k={kk}: max|Q/Q0 - 1| = {np.abs(Q - 1).max():.1e},  E/E0 in [{E.min():.3f}, {E.max():.3f}]")
    for a, kk in [(0.45, 3.2), (1 / 3, 3.2)]:
        T, logs = ct.transfer_exact(np.array([kk**2]), a)
        T = T[0] * np.exp(logs[0])
        x, E = np.array([1.0, 0.0]), []
        for _ in range(60):
            E.append(0.5 * (x[1]**2 + (kk * x[0])**2)); x = T @ x
        print(f"  a={a:.3f} k={kk} (gap): measured growth rate {np.log(E[-1] / E[-21]) / 40:.3f}, "
              f"Lambda = {np.arccosh(abs(np.trace(T)) / 2):.3f}")
    return res


def plot(res, fname="voigt.png"):
    import matplotlib.pyplot as plt
    ink, ink2, grid, axis = "#191919", "#666666", "#e7e7e7", "#c2c2c2"
    col = dict(zip(A_LIST, [ink2, "#84b9f3", "#338ced", "#1b64be", "#0e3d7e"]))
    k = res["k"]
    show = k <= 30
    fig, ax = plt.subplots(2, 2, figsize=(12, 8.6))

    a0 = ax[0, 0]
    for a in A_LIST:
        th = res["disp"][a][0]
        a0.plot(k[show], th[show], color=col[a], lw=1.6, label=f"d = {ct.dim(a):.2f}")
    a0.plot([0, 30], [0, 30], color=ink2, lw=1, ls="--")
    a0.annotate("light cone θ = k", (21, 23.5), color=ink2, fontsize=9, rotation=38)
    a0.set_xlabel("spatial wavenumber k", color=ink2)
    a0.set_ylabel("quasi-frequency θ per unit time", color=ink2)
    a0.set_title("Dispersion: on the light cone for long waves, staircase for short ones",
                 fontsize=11, color=ink, loc="left")
    a0.legend(frameon=False, fontsize=8, labelcolor=ink2, loc="upper left")

    a1 = ax[0, 1]
    for a in A_LIST[1:]:
        lam = res["disp"][a][1]
        a1.plot(k[show], lam[show], color=col[a], lw=1.2, label=f"d = {ct.dim(a):.2f}")
    a1.set_xlabel("spatial wavenumber k", color=ink2)
    a1.set_ylabel("growth rate Λ per unit time", color=ink2)
    a1.set_title(r"Momentum gaps: modes grow like $e^{\Lambda t}$", fontsize=11, color=ink, loc="left")
    a1.legend(frameon=False, fontsize=8, labelcolor=ink2, loc="upper left")

    a2 = ax[1, 0]
    edges = np.linspace(0, 40, 11)
    mid = (edges[1:] + edges[:-1]) / 2
    for a in A_LIST:
        band = res["disp"][a][1] == 0
        frac = [band[(k >= edges[i]) & (k < edges[i + 1])].mean() for i in range(10)]
        a2.plot(mid, frac, color=col[a], lw=2, marker="o", ms=4, label=f"d = {ct.dim(a):.2f}")
    a2.set_ylim(0, 1.05)
    a2.set_xlabel("spatial wavenumber k (bins of width 4)", color=ink2)
    a2.set_ylabel("fraction of k in stable bands", color=ink2)
    a2.set_title("Where a dispersion relation exists at all", fontsize=11, color=ink, loc="left")
    a2.legend(frameon=False, fontsize=8, labelcolor=ink2, loc="center left")

    a3 = ax[1, 1]
    E, Q = res["floquet"][1 / 3, 2.5]
    N = np.arange(len(E))
    a3.plot(N[:120], E[:120], color="#1b64be", lw=1.6, label="ordinary energy E")
    a3.plot(N[:120], Q[:120], color="#f47230", lw=2, label="Floquet energy Q = xᵀ S x")
    a3.set_xlabel("block number N  (time t = N)", color=ink2)
    a3.set_ylabel("value / value at N = 0", color=ink2)
    a3.set_title("In a band a modified energy is conserved (d = 0.63, k = 2.5)", fontsize=11, color=ink, loc="left")
    a3.set_ylim(0.1, 1.3)
    a3.legend(frameon=False, fontsize=8, labelcolor=ink2, loc="upper center", ncol=2)

    for a in ax.ravel():
        a.grid(color=grid, lw=0.6)
        a.set_axisbelow(True)
        a.tick_params(colors=ink2, labelsize=9)
        for side in ["top", "right"]:
            a.spines[side].set_visible(False)
        for side in ["left", "bottom"]:
            a.spines[side].set_color(axis)
    fig.suptitle("Periodic Cantor time (C_a + ℤ): Floquet dispersion and Voigt's test", color=ink,
                 fontsize=12, x=0.02, ha="left")
    fig.tight_layout()
    fig.savefig(fname, dpi=150, facecolor="white")
    print(f"\nwrote {fname}")


if __name__ == "__main__":
    plot(run())
