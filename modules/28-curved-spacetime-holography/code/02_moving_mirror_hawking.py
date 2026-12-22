"""Module 28, script 02: Hawking radiation from a moving mirror, and black-hole numbers.

What the script computes
------------------------
1. A massless scalar in 1+1 dimensions with a perfectly reflecting mirror whose trajectory is
   written as the map v = p(u) between retarded time u = t - x and advanced time v = t + x on
   the mirror.  The in-vacuum (no incoming quanta) makes the outgoing field phi_out(u) = -phi_in(p(u)),
   so its two-point function is (README Section 4.4)

       G_in(u1, u2) = <d_u phi(u1) d_u phi(u2)> = -(1/4 pi) p'(u1) p'(u2) / (p(u1) - p(u2))^2 .

   We use the smooth trajectory p(u) = -(1/kappa) ln(1 + exp(-kappa u)): a mirror at rest for
   u -> -inf that accelerates and asymptotes to the null ray v = 0, so that at late times
   p(u) -> -(1/kappa) exp(-kappa u), the same exponential map that a collapsing star imposes on
   outgoing rays (README eq. 4.2).

   Checks:
   (a) the energy flux <T_uu>(u) from numerical point splitting, lim_{Delta->0}[G_in - G_0],
       against the Schwarzian formula F = -(1/24 pi){p, u} (README eq. 4.7), and the late-time
       value kappa^2/(48 pi) = (pi/12) T_H^2 with T_H = kappa/2 pi;
   (b) the time-resolved occupation number n(omega; u_c), the windowed cosine transform of
       G_in - G_0 about the time u_c, which approaches the Planck spectrum 1/(exp(omega/T_H) - 1)
       at late times (and vanishes before the mirror accelerates);
   (c) the energy flux recovered by integrating the late-time spectrum, int d omega omega n / 2 pi.

2. Numbers for real black holes (SI units, scipy.constants): Hawking temperature, Bekenstein-
   Hawking entropy, photon-only Stefan-Boltzmann evaporation time (README eqs. 4.5, 5.2, 5.4),
   the mass whose Hawking temperature equals the CMB temperature, and the Page time for a
   radiation-to-black-hole entropy ratio of 4/3 (README Section 7.2).

Units: part 1 uses hbar = c = 1 and measures times in units of 1/kappa; part 2 is SI.

Expect: all assertions pass in about 10 s; figure figures/moving_mirror_hawking.png.

Run from the repository root:
  .venv/bin/python modules/28-curved-spacetime-holography/code/02_moving_mirror_hawking.py
"""
# %%
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import scipy.constants as const
from scipy.special import expit

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)

# %% [markdown]
# ## Part 1: the mirror

# %%
kappa = 1.0  # "surface gravity" of the mirror: inverse time scale of the exponential redshift
T_H = kappa / (2 * np.pi)  # Hawking temperature (energy units, hbar = k_B = 1)


def p(u):
    """Mirror trajectory v = p(u)."""
    return -np.logaddexp(0.0, -kappa * u) / kappa


def dp(u):
    """p'(u) = 1/(1 + e^{kappa u}), between 0 and 1: the mirror moves slower than light."""
    return expit(-kappa * u)  # computed without cancellation at late times


def flux_schwarzian(u):
    """F(u) = -(1/24 pi){p,u} for this trajectory: (kappa^2/24 pi)(t + 1/2)/(1 + t)^2 with t = e^{-kappa u}."""
    u = np.asarray(u, dtype=float)
    t = np.exp(-kappa * np.clip(u, -300 / kappa, None))
    s_ = np.exp(kappa * np.clip(u, None, 300 / kappa))
    late = (t + 0.5) / (1 + t) ** 2
    early = s_ * (1 + s_ / 2) / (1 + s_) ** 2
    return kappa**2 / (24 * np.pi) * np.where(u > 0, late, early)


def log_L(u):
    """ln[ln(1 + e^{-kappa u})] = ln[-kappa p(u)], evaluated without overflow or underflow."""
    u = np.asarray(u, dtype=float)
    x = np.exp(-kappa * np.clip(u, 0, None))  # for u > 0: ln(1+x) = x (ln(1+x)/x)
    ratio = np.where(x > 1e-12, np.log1p(x) / np.where(x > 0, x, 1.0), 1.0 - x / 2)
    late = -kappa * u + np.log(ratio)
    early = np.log(np.logaddexp(0.0, -kappa * np.clip(u, None, 0)))
    return np.where(u > 0, late, early)


def G_diff(uc, D):
    """[G_in - G_0](uc + D/2, uc - D/2) for an array of separations D (D != 0).

    The ratio p'(u1) p'(u2)/(p(u1) - p(u2))^2 is assembled from logarithms, so that it stays
    accurate when p' and p - p(+inf) are both as small as e^{-kappa u} at late times.
    """
    u1, u2 = uc + D / 2, uc - D / 2
    hi, lo = np.maximum(u1, u2), np.minimum(u1, u2)
    # |p(u1) - p(u2)| = (1/kappa) [L(lo) - L(hi)] with L = -kappa p decreasing
    lLhi, lLlo = log_L(hi), log_L(lo)
    log_dp = lLlo + np.log(-np.expm1(lLhi - lLlo)) - np.log(kappa)
    log_pp = -np.logaddexp(0.0, kappa * u1) - np.logaddexp(0.0, kappa * u2)  # ln p'(u1) + ln p'(u2)
    return (1.0 / (4 * np.pi)) * (1.0 / D**2 - np.exp(log_pp - 2 * log_dp))


# (a) energy flux by point splitting
us = np.linspace(-6, 12, 37)
# Richardson extrapolation of the symmetric point split: G_diff = F + O(Delta^2)
F_split = np.array([(4 * np.mean(G_diff(u, np.array([0.01, -0.01]))) - np.mean(G_diff(u, np.array([0.02, -0.02])))) / 3
                    for u in us])
F_exact = flux_schwarzian(us)
err = np.max(np.abs(F_split - F_exact)) / (kappa**2 / (48 * np.pi))
print("Part 1(a): energy flux, point splitting vs Schwarzian")
print(f"  max |difference| / (kappa^2/48pi) = {err:.1e}")
print(f"  late-time flux {F_exact[-1]:.6f}, kappa^2/48pi = {kappa**2/(48*np.pi):.6f}, "
      f"(pi/12) T_H^2 = {np.pi/12*T_H**2:.6f}")
assert err < 1e-6
assert abs(F_exact[-1] / (kappa**2 / (48 * np.pi)) - 1) < 1e-4

# (b) time-resolved spectrum.  A Gaussian window of width sigma in the separation Delta trades
# time resolution (sigma) against frequency resolution (1/sigma), as in any windowed Fourier analysis.
omegas = np.linspace(0.05, 2.0, 40) * kappa  # outgoing frequencies


def occupation(sigma, uc=None):
    """Windowed occupation n(omega; uc) = (2/omega) int dDelta cos(omega Delta) W(Delta) [G_in - G_0].

    uc=None evaluates the exactly thermal correlator (p = -e^{-kappa u}/kappa) instead of the mirror.
    """
    D = np.arange(-8 * sigma, 8 * sigma, 4e-3 / kappa) + 2e-3 / kappa  # separations, avoiding 0
    W = np.exp(-(D**2) / (2 * sigma**2))
    small = np.abs(D) < 2e-2 / kappa  # round-off-dominated points: use the Delta -> 0 limit
    if uc is None:
        g = (1.0 / (4 * np.pi)) * (1.0 / D**2 - (kappa / 2) ** 2 / np.sinh(kappa * D / 2) ** 2)
        g[small] = kappa**2 / (48 * np.pi)
    else:
        g = G_diff(uc, D)
        g[small] = flux_schwarzian(uc)
    dD = D[1] - D[0]
    return np.array([(2 / w) * np.sum(np.cos(w * D) * W * g) * dD for w in omegas])


planck = 1.0 / np.expm1(omegas / T_H)
sig_t = 12.0 / kappa  # window for the time-resolved spectra
n_th12 = occupation(sig_t)  # thermal state seen through the same window
times = [-10.0, -2.0, 0.0, 2.0, 25.0]  # window centres u_c (units of 1/kappa)
spectra = {uc: occupation(sig_t, uc) for uc in times}
print("\nPart 1(b): time-resolved occupation number at omega = 0.5 kappa (window sigma = 12/kappa)")
i5 = np.argmin(np.abs(omegas - 0.5 * kappa))
for uc in times:
    print(f"  u_c = {uc:5.1f}/kappa: n = {spectra[uc][i5]:.5f}")
print(f"  thermal state through the same window = {n_th12[i5]:.5f};  Planck = {planck[i5]:.5f}")
assert np.max(np.abs(spectra[25.0] - n_th12)) < 1e-7  # late times: exactly the thermal state
n_early = occupation(sig_t, -300.0)
print(f"  long before the acceleration (u_c = -300/kappa): max |n| = {np.max(np.abs(n_early)):.1e}")
assert np.max(np.abs(n_early)) < 1e-6
n_th60 = occupation(60.0 / kappa)  # a wide window resolves the Planck spectrum itself
sel = omegas > 0.3 * kappa
dev = np.max(np.abs(n_th60[sel] - planck[sel]) / planck[sel])
print(f"  wide window (sigma = 60/kappa): max relative deviation from Planck for omega > 0.3 kappa = {dev:.2%}")
assert dev < 0.015
late60 = occupation(60.0 / kappa, 600.0)
assert np.max(np.abs(late60 - n_th60)) < 1e-7

# (c) energy flux from the spectrum: int_0^inf (d omega / 2 pi) omega n(omega) = kappa^2/(48 pi)
wf = np.linspace(1e-6, 40, 400001) * kappa
flux_planck = np.trapezoid(wf / np.expm1(wf / T_H), wf) / (2 * np.pi)
print(f"\nPart 1(c): int d omega omega n / 2pi = {flux_planck:.6f}; kappa^2/48pi = {kappa**2/(48*np.pi):.6f}")
assert abs(flux_planck / (kappa**2 / (48 * np.pi)) - 1) < 1e-5

# Exponential redshift: an outgoing quantum of frequency omega at time u was an incoming quantum
# of frequency omega / p'(u) ~ omega e^{kappa u}: the trans-Planckian problem.
print(f"  blueshift factor 1/p'(u) at u = 25/kappa: {1/dp(25.0):.3e}")

# %% [markdown]
# ## Part 2: real black holes

# %%
hbar, c, G, kB = const.hbar, const.c, const.G, const.k
M_sun = 1.98892e30  # solar mass (kg)
yr = const.Julian_year  # s


def hawking_T(M):
    """Hawking temperature (K) of a Schwarzschild black hole of mass M (kg)."""
    return hbar * c**3 / (8 * np.pi * G * M * kB)


def bh_entropy(M):
    """Bekenstein-Hawking entropy S/k_B = A c^3/(4 G hbar) = 4 pi G M^2/(hbar c)."""
    return 4 * np.pi * G * M**2 / (hbar * c)


def tau_photons(M):
    """Lifetime (s) if the hole radiates photons as a black body of area 4 pi r_s^2: 5120 pi G^2 M^3/(hbar c^4)."""
    return 5120 * np.pi * G**2 * M**3 / (hbar * c**4)


print("\nPart 2: black-hole numbers")
print(f"  {'object':28s} {'M (kg)':>10s} {'r_s (m)':>10s} {'T_H (K)':>10s} {'S/k_B':>10s} {'tau (yr)':>10s}")
objects = [("1 solar mass", M_sun), ("GW150914 remnant, 62 M_sun", 62 * M_sun),
           ("Sgr A*, 4.3e6 M_sun", 4.3e6 * M_sun), ("M87*, 6.5e9 M_sun", 6.5e9 * M_sun),
           ("asteroid-mass, 1e12 kg", 1e12)]
for name, M in objects:
    print(f"  {name:28s} {M:10.3e} {2*G*M/c**2:10.3e} {hawking_T(M):10.3e} {bh_entropy(M):10.3e} {tau_photons(M)/yr:10.3e}")

# Checks against the closed forms quoted in the README
assert abs(hawking_T(M_sun) / 6.17e-8 - 1) < 1e-3
assert abs(bh_entropy(M_sun) / 1.05e77 - 1) < 1e-2
# Consistency: dS = dM c^2 / T  (first law), numerically
M0 = 10 * M_sun
dM = 1e-4 * M0
dS_num = (bh_entropy(M0 + dM) - bh_entropy(M0)) * kB
assert abs(dS_num / (dM * c**2 / hawking_T(M0 + dM / 2)) - 1) < 1e-6
M_cmb = hbar * c**3 / (8 * np.pi * G * kB * 2.7255)
print(f"  mass with T_H = T_CMB = 2.7255 K: {M_cmb:.3e} kg  (Moon: 7.35e22 kg)")
t_univ = 13.787e9 * yr
M_today = (t_univ / tau_photons(1.0)) ** (1 / 3)
print(f"  photon-only lifetime equal to 13.787 Gyr for M = {M_today:.2e} kg")
lP = np.sqrt(hbar * G / c**3)
print(f"  Planck length {lP:.4e} m; Planck mass {np.sqrt(hbar*c/G):.4e} kg; "
      f"E_P = {np.sqrt(hbar*c**5/G)/const.e/1e9:.4e} GeV")

# Page time for a radiation/black-hole entropy ratio r (Section 7): S_BH(t) = S0 (1 - t/tau)^(2/3),
# coarse-grained radiation entropy r (S0 - S_BH); they cross when S_BH = r S0/(1 + r).
for r in [1.0, 4.0 / 3.0]:
    sbh = r / (1 + r)
    tP = 1 - sbh**1.5
    print(f"  ratio r = {r:.3f}: Page time at S_BH/S0 = {sbh:.4f}, M/M0 = {np.sqrt(sbh):.4f}, t/tau = {tP:.4f}")
assert abs((1 - (4 / 7) ** 1.5) - 0.5680) < 1e-3

# %% [markdown]
# ## Figure

# %%
fig, ax = plt.subplots(1, 3, figsize=(15, 4.3))
uu = np.linspace(-6, 12, 400)
ax[0].plot(uu, flux_schwarzian(uu) / (kappa**2 / (48 * np.pi)), lw=2, label=r"Schwarzian $-\{p,u\}/24\pi$")
ax[0].plot(us, F_split / (kappa**2 / (48 * np.pi)), "o", ms=4, label="point splitting")
ax[0].plot(uu, dp(uu), "k:", lw=1, label=r"$p'(u)$ (mirror redshift factor)")
ax[0].set_xlabel(r"retarded time $\kappa u$")
ax[0].set_ylabel(r"$\langle T_{uu}\rangle/(\kappa^2/48\pi)$")
ax[0].set_title("energy flux switches on and saturates")
ax[0].legend(fontsize=8)

for uc in times:
    ax[1].plot(omegas / kappa, omegas * spectra[uc] / kappa, lw=1.6, label=rf"$\kappa u_c={uc:g}$")
ax[1].plot(omegas / kappa, omegas * planck / kappa, "k--", lw=1.2, label=r"Planck, $T=\kappa/2\pi$")
ax[1].plot(omegas / kappa, omegas * n_th60 / kappa, "k.", ms=3, label=r"thermal, wide window")
ax[1].set_xlabel(r"$\omega/\kappa$")
ax[1].set_ylabel(r"$\omega\,n(\omega;u_c)/\kappa$")
ax[1].set_title("time-resolved spectrum (window $12/\kappa$)")
ax[1].legend(fontsize=8)

Ms = np.logspace(10, 32, 200)
ax[2].loglog(Ms, hawking_T(Ms), lw=2, label=r"$T_H$ (K)")
ax[2].loglog(Ms, tau_photons(Ms) / yr, lw=2, label=r"$\tau$ (yr, photons only)")
ax[2].axhline(2.7255, color="C2", lw=1, ls="--", label="CMB temperature")
ax[2].axhline(13.787e9, color="C3", lw=1, ls=":", label="age of the universe")
ax[2].axvline(M_sun, color="gray", lw=0.8)
ax[2].text(M_sun * 1.5, 1e-25, r"$M_\odot$", fontsize=9)
ax[2].set_xlabel("black-hole mass (kg)")
ax[2].set_title("Hawking temperature and lifetime")
ax[2].legend(fontsize=8)
fig.tight_layout()
fig.savefig(FIG / "moving_mirror_hawking.png", dpi=150, bbox_inches="tight")
print("\nSaved", FIG / "moving_mirror_hawking.png")
print("All checks passed.")
