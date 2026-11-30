"""
Confronting periodic Cantor time with observations.

The model has two parameters: the Cantor dimension d < 1 (epsilon = 1 - d) and the block length T (the period of
the Cantor time, in seconds).  Assume that photons and gravitational waves obey the model's wave equation in Cantor
time, every Fourier mode with the transfer matrices of cantor_time.py.  In units c = T = 1 the model gives:

  * long waves (k c T << pi): the light cone is bent, theta/k - 1 = beta k^2 with beta -> 0.0179 eps^2,
    so the group velocity exceeds c by 3 beta (k c T)^2;
  * gaps (k c T >= pi): modes grow like e^{Lambda t}.  The largest growth rate near wavenumber k is
    Lambda = c1 eps c k with c1 ~ 0.35 at the first gaps and 1.3 to 4.9 for k c T = 1e2 .. 1e8 (measured below),
    log-periodic in k by self-similarity, which is what justifies extrapolating it to k c T ~ 1e40;
  * bound pairs (breakup.py): t_break = min_g (C + 2 k_g^2 sigma^2) / (2 Lambda_g), C = 19.8.

Each observation excludes part of the (T, eps) plane:

  photons   GRB 221009A (LHAASO): photons 0.2-13 TeV from z = 0.151.  Below the first gap: time-of-flight bound
            E_QG,2 > 7.0e11 GeV (superluminal, quadratic).  Above it: no exponential amplification in the spectrum.
  gravity   GW170817: speed of gravity within +7e-16 of c over 40 Mpc, frequencies ~100 Hz.  Same two regimes.
  orbits    Earth around the Sun for 4.5 Gyr, Earth as a Gaussian cloud of width R_earth (the most lenient choice).
  theory    if field modes exist down to the Planck length, they must not grow over the age of the universe.

Run:  python observations.py      (prints tables, writes observations.png, about 1 minute)
"""
import numpy as np
import cantor_time as ct

HBAR = 6.582119569e-25            # GeV s
C_LIGHT = 2.99792458e8            # m / s
T_PLANCK, L_PLANCK = 5.391e-44, 1.616e-35
YEAR = 3.156e7
T_UNIVERSE = 13.8e9 * YEAR
MPC = 3.0857e22
H0 = 67.7 * 1e3 / MPC             # 1/s
BETA0 = 0.0179                    # beta / eps^2 as d -> 1 (voigt.py)
C_BREAK = 19.8                    # breakup.py
C1_FIRST, C1_HIGH = 0.35, 1.0     # conservative growth coefficients: first gaps, and k c T >= 100

GRB = dict(E_min=0.2e3, E_max=13e3, z=0.151, E_QG2=7.0e11)               # GeV
GW = dict(f=100.0, D=40 * MPC, dc=7e-16)
ORBIT = dict(sigma=6.371e6, age=4.5e9 * YEAR)


def lookback_time(z, Om=0.31):
    zz = np.linspace(0, z, 20001)
    H = H0 * np.sqrt(Om * (1 + zz)**3 + 1 - Om)
    f = 1 / ((1 + zz) * H)
    return np.sum((f[1:] + f[:-1]) / 2 * np.diff(zz))


# ---------------------------------------------------------------- the model's growth coefficient c1
def growth_coefficients(eps_list=(1e-3, 1e-5), k_list=(1e2, 1e4, 1e6, 1e8), centres=1000):
    """Largest Lambda / (eps k) among `centres` consecutive gap centres k = n pi near each k (c = T = 1)."""
    def lam(k, a):
        T, logs = ct.transfer_exact(k**2, a)
        logc = logs + np.log(np.abs(T[:, 0, 0] + T[:, 1, 1]) / 2)
        return np.where(logc > 0, logc + np.log1p(np.sqrt(np.clip(-np.expm1(-2 * np.minimum(logc, 350)), 0, None))), 0.0)
    out = {}
    for eps in eps_list:
        a = 2.0 ** (-1.0 / (1 - eps))
        for k0 in k_list:
            k = np.pi * np.arange(int(k0 / np.pi), int(k0 / np.pi) + centres)
            L = lam(k, a)
            j = int(np.argmax(L))
            kk = np.linspace(k[j] * (1 - 3 * eps), k[j] * (1 + 3 * eps), 4001)
            out[eps, k0] = max(L.max(), lam(kk, a).max()) / (eps * k[j])
    return out


# ---------------------------------------------------------------- exclusion curves eps_max(T)
def c1_of(kcT):
    return np.where(kcT < 100, C1_FIRST, C1_HIGH)


def wave_bound(T, k_lo, k_hi, t, dc_max):
    """eps_max for a wave band [k_lo, k_hi] (rad/m) observed after travel time t, speed within dc_max of c."""
    if k_hi * C_LIGHT * T < np.pi:                                  # below the first gap: dispersion only
        return np.sqrt(dc_max / (3 * BETA0)) / (k_hi * C_LIGHT * T)
    n_hi = np.floor(k_hi * C_LIGHT * T / np.pi)                     # highest gap centre in the band grows fastest
    k_g = n_hi * np.pi / (C_LIGHT * T)
    growth = c1_of(n_hi * np.pi) * k_g * C_LIGHT * t                # Lambda t / eps
    return 1.0 / growth                                             # require Lambda t <= 1


def photon_bound(T, t_grb):
    k_lo, k_hi = GRB["E_min"] / (HBAR * C_LIGHT), GRB["E_max"] / (HBAR * C_LIGHT)
    dc = 1.5 * (GRB["E_max"] / GRB["E_QG2"])**2                     # LHAASO quadratic bound at 13 TeV
    return wave_bound(T, k_lo, k_hi, t_grb, dc)


def gw_bound(T):
    k = 2 * np.pi * GW["f"] / C_LIGHT
    return wave_bound(T, 0.3 * k, 3 * k, GW["D"] / C_LIGHT, GW["dc"])


def orbit_bound(T, C=C_BREAK):
    """eps_max such that t_break >= age of the Earth's orbit, with the breakup law of breakup.py."""
    sigma, age = ORBIT["sigma"], ORBIT["age"]
    k_min = np.pi / (C_LIGHT * T)                                   # first gap
    k_opt = np.sqrt(C / 2) / sigma                                  # optimum of (C + 2 k^2 sigma^2) / k
    k = np.logspace(np.log10(k_min), np.log10(max(k_min, k_opt)) + 3, 4000)
    t_eps = (C + 2 * k**2 * sigma**2) / (2 * c1_of(k * C_LIGHT * T) * k * C_LIGHT)   # t_break * eps
    return t_eps.min() / age


def planck_bound(T):
    """Theory: field modes down to the Planck length must not grow by more than e^100 over the age of the universe."""
    k_P = 1 / L_PLANCK
    if k_P * C_LIGHT * T < np.pi:
        return np.inf
    return 100 / (c1_of(k_P * C_LIGHT * T) * k_P * C_LIGHT * T_UNIVERSE)


def run():
    print("growth coefficient c1 = Lambda_max / ((1-d) k) at gap centres (units c = T = 1)")
    c1 = growth_coefficients()
    for (eps, k0), v in c1.items():
        print(f"  1-d = {eps:.0e}, k ~ {k0:.0e}: c1 = {v:.2f}")
    t_grb = lookback_time(GRB["z"])
    print(f"\nGRB 221009A: travel time {t_grb / YEAR / 1e9:.2f} Gyr; 13 TeV photons sit below the first gap if "
          f"T < {np.pi * HBAR / GRB['E_max']:.2e} s")
    Ts = np.logspace(-45, 19, 1281)
    curves = {"photons (GRB 221009A)": [photon_bound(T, t_grb) for T in Ts],
              "gravitational waves (GW170817)": [gw_bound(T) for T in Ts],
              "Earth's orbit (4.5 Gyr)": [orbit_bound(T) for T in Ts],
              "theory: Planck-scale modes stable": [planck_bound(T) for T in Ts]}
    curves = {key: np.minimum(np.array(v), 1.0) for key, v in curves.items()}
    data = np.minimum.reduce([curves[k] for k in list(curves)[:3]])

    fits = [("Planck time", T_PLANCK), ("1e-35 s", 1e-35), ("1e-30 s", 1e-30), ("1e-27 s", 1e-27),
            ("1 ns", 1e-9), ("1 s", 1.0), ("1 year", YEAR), ("2 pi / H0 (MOND: c/T ~ a0)", 2 * np.pi / H0)]
    print(f"\n{'block length T':>30s} {'largest 1-d allowed by data':>28s}  {'binding constraint':<34s} {'with Planck-scale theory':>24s}")
    rows = []
    for name, T in fits:
        vals = {k: float(np.interp(np.log10(T), np.log10(Ts), np.log10(v))) for k, v in curves.items()}
        datakeys = list(curves)[:3]
        best = min(datakeys, key=lambda k: vals[k])
        eps_data = 10**vals[best]
        eps_all = min(eps_data, 10**vals["theory: Planck-scale modes stable"])
        rows.append((name, T, eps_data, best, eps_all))
        print(f"{name + f' ({T:.1e} s)':>30s} {eps_data:28.1e}  {best:<34s} {eps_all:24.1e}")
    a0 = C_LIGHT * H0 / (2 * np.pi)
    print(f"\nMOND check: c H0 / 2 pi = {a0:.2e} m/s^2 (a0 = 1.2e-10 m/s^2)")
    return dict(Ts=Ts, curves=curves, data=data, fits=rows, c1=c1)


def plot(res, fname="observations.png"):
    import matplotlib.pyplot as plt
    ink, ink2, grid, axis = "#191919", "#666666", "#e7e7e7", "#c2c2c2"
    col = {"photons (GRB 221009A)": "#257de0", "gravitational waves (GW170817)": "#f47230",
           "Earth's orbit (4.5 Gyr)": "#00b894", "theory: Planck-scale modes stable": ink2}
    fig, ax = plt.subplots(figsize=(11, 6.2))
    x = np.log10(res["Ts"])
    ax.fill_between(x, np.log10(res["data"]), 1, color="#efefef", zorder=0)
    for key, v in res["curves"].items():
        ls = "--" if key.startswith("theory") else "-"
        ax.plot(x, np.log10(v), color=col[key], lw=2, ls=ls, label=key)
    for name, T, eps, _, _ in res["fits"]:
        ax.plot(np.log10(T), np.log10(eps), "o", color=ink, ms=5, zorder=5)
        ax.annotate(name.split(" (")[0], (np.log10(T), np.log10(eps)), xytext=(4, 6), textcoords="offset points",
                    fontsize=8, color=ink)
    ax.set_xlim(-45, 21)
    ax.set_ylim(-62, 5)
    ax.set_xlabel("block length T of the Cantor time  [log10 s]", color=ink2)
    ax.set_ylabel("1 − d  [log10]", color=ink2)
    ax.set_title("Where d < 1 survives: below every curve (grey = excluded by data; dashed = theory)",
                 fontsize=11, color=ink, loc="left")
    ax.legend(frameon=False, fontsize=8.5, labelcolor=ink2, loc="center left", bbox_to_anchor=(0.01, 0.42))
    ax.grid(color=grid, lw=0.6)
    ax.set_axisbelow(True)
    ax.tick_params(colors=ink2, labelsize=9)
    for side in ["top", "right"]:
        ax.spines[side].set_visible(False)
    for side in ["left", "bottom"]:
        ax.spines[side].set_color(axis)
    fig.tight_layout()
    fig.savefig(fname, dpi=150, facecolor="white")
    print(f"\nwrote {fname}")


if __name__ == "__main__":
    plot(run())
