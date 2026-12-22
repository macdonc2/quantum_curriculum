"""Module 23, script 03: the R ratio in e+ e- annihilation, and what it does for muon g-2.

What the script does
--------------------
1. Evaluates the perturbative-QCD prediction (README eq. E2.1)
       R(s) = N_c sum_q Q_q^2 [1 + a + c2 a^2 + c3 a^3],    a = alpha_s(sqrt(s))/pi,
   with c2 = 365/24 - 11 zeta(3) - nf (11/12 - 2 zeta(3)/3) = 1.9857 - 0.1153 nf and
   c3 = -6.6369 - 1.2001 nf - 0.0052 nf^2 - 1.240 eta, eta = (sum Q_q)^2 / (3 sum Q_q^2),
   for nf = 3, 4, 5 active flavours.
2. Compares with measurements between the resonances:
     - BESIII, 14 energies from 2.2324 to 3.6710 GeV (Phys. Rev. Lett. 128, 062004 (2022));
     - CLEO at 10.52 GeV, R = 3.56 +- 0.01 +- 0.07 (Phys. Rev. D 57, 1350 (1998)).
   The data sit at N_c = 3 and exclude N_c = 1 or 2 by a wide margin.
3. Hadronic vacuum polarisation in the muon anomaly (README eq. A.1):
       a_mu(HVP, LO) = (alpha^2 / 3 pi^2) int ds K(s) R(s) / s ,
       K(s) = int_0^1 dx x^2 (1 - x) / (x^2 + (1 - x) s / m_mu^2).
   Checks: K against its closed form; the whole formula against the exact two-loop QED
   result for a muon loop, (alpha/pi)^2 (119/36 - pi^2/3).  Then the part of the integral
   above 1.8 GeV is evaluated with perturbative R and compared with the total, 7132(61)e-11
   (2025 White Paper, lattice average): perturbation theory supplies only about 7 per cent.

Units: energies in GeV; R, alpha_s and a_mu are dimensionless.

Expect: every assertion passes; figure figures/r_ratio.png with two panels.

Run from the repository root:
  .venv/bin/python modules/23-gauge-theories/code/03_r_ratio.py
"""
# %%
from pathlib import Path

import matplotlib
import matplotlib.ticker

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.special import zeta

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)

ZETA3 = zeta(3.0)  # Riemann zeta(3) (dimensionless)
ALPHA_EM = 1 / 137.035999  # fine-structure constant at zero momentum (dimensionless)
M_MU = 0.1056584  # muon mass (GeV)
M_Z = 91.1880  # Z boson mass (GeV)
M_C, M_B = 1.27, 4.18  # MS-bar charm and bottom masses m_q(m_q) (GeV)
ALPHA_MZ = 0.1180  # alpha_s(M_Z), PDG 2024 world average (dimensionless)
TWO_M_D = 3.7297  # open-charm threshold 2 m(D0) (GeV)
TWO_M_B = 10.559  # open-bottom threshold 2 m(B) (GeV)
CHARGES = {3: [2 / 3, -1 / 3, -1 / 3], 4: [2 / 3, -1 / 3, -1 / 3, 2 / 3],
           5: [2 / 3, -1 / 3, -1 / 3, 2 / 3, -1 / 3]}  # quark charges Q_q (units of e)

# %% [markdown]
# ## 1. The coupling with a fixed number of flavours
#
# Same four-loop evolution as script 02, in compact form.  alpha_nf(mu, nf) is the coupling
# of the theory with nf active flavours, which is what the nf-flavour formula for R needs.


# %%
def beta_coeffs(nf: int) -> np.ndarray:
    """MS-bar beta coefficients for a = alpha_s/(4 pi): da/dln(mu^2) = -sum b_k a^(k+2)."""
    return np.array([
        11.0 - 2.0 * nf / 3.0,
        102.0 - 38.0 * nf / 3.0,
        2857.0 / 2.0 - 5033.0 * nf / 18.0 + 325.0 * nf**2 / 54.0,
        (149753.0 / 6.0 + 3564.0 * ZETA3) - (1078361.0 / 162.0 + 6508.0 * ZETA3 / 27.0) * nf
        + (50065.0 / 162.0 + 6472.0 * ZETA3 / 81.0) * nf**2 + 1093.0 * nf**3 / 729.0,
    ])


def evolve(alpha0: float, mu0: float, mu: float, nf: int) -> float:
    """alpha_s(mu) from alpha_s(mu0) at fixed nf (four loops)."""
    if mu == mu0:
        return alpha0
    b = beta_coeffs(nf)
    sol = solve_ivp(lambda _t, a: -sum(c * a ** (k + 2) for k, c in enumerate(b)),
                    (0.0, np.log(mu**2 / mu0**2)), [alpha0 / (4 * np.pi)],
                    rtol=1e-10, atol=1e-13, method="DOP853")
    return float(sol.y[0, -1] * 4 * np.pi)


A5_MB = evolve(ALPHA_MZ, M_Z, M_B, 5)  # alpha_s^(5)(m_b)
A4_MB = A5_MB * (1 + 11 / 72 * (A5_MB / np.pi) ** 2)  # decoupling of the b quark
A4_MC = evolve(A4_MB, M_B, M_C, 4)  # alpha_s^(4)(m_c)
A3_MC = A4_MC * (1 + 11 / 72 * (A4_MC / np.pi) ** 2)  # decoupling of the c quark


def alpha_nf(mu: float, nf: int) -> float:
    """alpha_s of the nf-flavour theory at scale mu (GeV)."""
    start = {5: (ALPHA_MZ, M_Z), 4: (A4_MB, M_B), 3: (A3_MC, M_C)}[nf]
    return evolve(start[0], start[1], mu, nf)


# %% [markdown]
# ## 2. The perturbative R ratio


# %%
def r_coeffs(nf: int) -> tuple:
    """(c2, c3) of the QCD correction factor for nf active flavours (MS-bar, mu^2 = s)."""
    q = np.array(CHARGES[nf])
    eta = q.sum() ** 2 / (3 * (q**2).sum())  # singlet ("light-by-light") weight
    c2 = 365 / 24 - 11 * ZETA3 - nf * (11 / 12 - 2 * ZETA3 / 3)  # = 1.9857 - 0.1153 nf
    c3 = -6.63694 - 1.20013 * nf - 0.00518 * nf**2 - 1.240 * eta
    return c2, c3


def r_parton(nf: int, n_colours: int = 3) -> float:
    """Zeroth-order R = N_c sum Q_q^2."""
    return n_colours * float(np.sum(np.array(CHARGES[nf]) ** 2))


def n_active(sqrt_s: float) -> int:
    """Number of flavours that can be pair-produced at centre-of-mass energy sqrt_s (GeV)."""
    return 3 if sqrt_s < TWO_M_D else (4 if sqrt_s < TWO_M_B else 5)


def r_pqcd(sqrt_s: float, order: int = 3, nf: int | None = None) -> float:
    """Perturbative R at centre-of-mass energy sqrt_s (GeV), massless quarks, photon exchange."""
    nf = n_active(sqrt_s) if nf is None else nf
    a = alpha_nf(sqrt_s, nf) / np.pi
    c2, c3 = r_coeffs(nf)
    series = [1.0, a, c2 * a**2, c3 * a**3]
    return r_parton(nf) * sum(series[: order + 1])


# the second-order coefficient in the decimal form usually quoted
for nf in (3, 4, 5):
    assert abs(r_coeffs(nf)[0] - (1.9857 - 0.1153 * nf)) < 1e-4
assert abs(r_parton(3) - 2) < 1e-12 and abs(r_parton(4) - 10 / 3) < 1e-12
assert abs(r_parton(5) - 11 / 3) < 1e-12

print("sqrt(s) (GeV)  nf  alpha_s   R(parton)  +O(a)    +O(a^2)  +O(a^3)")
for e in (2.0, 3.0, 3.65, 5.0, 10.52, 14.0, 34.0):
    nf = n_active(e)
    vals = [r_pqcd(e, order=k) for k in range(4)]
    print(f"  {e:6.2f}       {nf}   {alpha_nf(e, nf):.4f}    " + "   ".join(f"{v:.4f}" for v in vals))

# %% [markdown]
# ## 3. Comparison with measurements

# %%
# BESIII 2022, Table II: sqrt(s) (GeV), R, statistical and systematic uncertainty
BES = np.array([
    [2.2324, 2.286, 0.008, 0.037], [2.4000, 2.260, 0.008, 0.042], [2.8000, 2.233, 0.008, 0.055],
    [3.0500, 2.252, 0.004, 0.052], [3.0600, 2.255, 0.004, 0.054], [3.0800, 2.277, 0.003, 0.046],
    [3.4000, 2.330, 0.014, 0.058], [3.5000, 2.327, 0.010, 0.062], [3.5424, 2.319, 0.006, 0.060],
    [3.5538, 2.342, 0.008, 0.064], [3.5611, 2.338, 0.010, 0.066], [3.6002, 2.339, 0.006, 0.065],
    [3.6500, 2.352, 0.009, 0.067], [3.6710, 2.405, 0.010, 0.067],
])
bes_err = np.hypot(BES[:, 2], BES[:, 3])  # total uncertainty (dimensionless)
bes_pred = np.array([r_pqcd(e, nf=3) for e in BES[:, 0]])
print("\nBESIII (2022) against three-flavour perturbative QCD:")
print("  sqrt(s)    R measured          R pQCD   (meas-pQCD)/sigma")
for (e, r, _st, _sy), err, pred in zip(BES, bes_err, bes_pred):
    print(f"  {e:.4f}   {r:.3f} +- {err:.3f}     {pred:.3f}     {(r - pred) / err:+.2f}")
low = BES[:, 0] < 3.1
print(f"  mean measured/pQCD below 3.1 GeV: {np.mean(BES[low, 1] / bes_pred[low]):.3f}; "
      f"above 3.4 GeV: {np.mean(BES[~low, 1] / bes_pred[~low]):.3f}")
assert np.all(np.abs(BES[low, 1] / bes_pred[low] - 1) < 0.06)

CLEO_E, CLEO_R, CLEO_ERR = 10.52, 3.56, np.hypot(0.01, 0.07)  # CLEO 1998
cleo_pred = r_pqcd(CLEO_E, nf=4)
print(f"\nCLEO at {CLEO_E} GeV: R = {CLEO_R} +- {CLEO_ERR:.2f};  four-flavour pQCD: {cleo_pred:.3f} "
      f"(parton model {r_parton(4):.3f})")
assert abs(cleo_pred - CLEO_R) < 2 * CLEO_ERR
# the data determine the number of colours
for n_c in (1, 2, 3, 4):
    pull = (CLEO_R - n_c / 3 * cleo_pred) / CLEO_ERR
    print(f"  N_c = {n_c}: prediction {n_c / 3 * cleo_pred:.2f}, pull {pull:+.1f} sigma")
# inverting the CLEO number for alpha_s (first-order sensitivity is weak: dR/R = d alpha_s/pi)
print(f"  QCD correction factor measured: {CLEO_R / r_parton(4):.3f} +- {CLEO_ERR / r_parton(4):.3f}; "
      f"predicted: {cleo_pred / r_parton(4):.3f}")

# %% [markdown]
# ## 4. Hadronic vacuum polarisation in muon g-2
#
# The same R(s), weighted by a kernel that falls like m_mu^2/(3 s), gives the leading
# hadronic contribution to a_mu = (g-2)/2.


# %%
def kernel(s: float) -> float:
    """K(s) = int_0^1 dx x^2 (1-x) / (x^2 + (1-x) s/m_mu^2)  (dimensionless), s in GeV^2."""
    ratio = s / M_MU**2
    val, _ = quad(lambda x: x**2 * (1 - x) / (x**2 + (1 - x) * ratio), 0.0, 1.0,
                  epsabs=1e-15, epsrel=1e-12)
    return val


def kernel_closed(s: float) -> float:
    """Closed form of K(s) for s > 4 m_mu^2 (Brodsky and de Rafael 1968)."""
    beta = np.sqrt(1 - 4 * M_MU**2 / s)
    x = (1 - beta) / (1 + beta)
    return (x**2 * (1 - x**2 / 2)
            + (1 + x) ** 2 * (1 + 1 / x**2) * (np.log1p(x) - x + x**2 / 2)
            + (1 + x) / (1 - x) * x**2 * np.log(x))


for s_test in (0.08, 0.6, 3.24, 100.0):
    assert abs(kernel(s_test) / kernel_closed(s_test) - 1) < 1e-7
assert abs(kernel(0.0) - 0.5) < 1e-12  # massless photon: Schwinger's alpha/(2 pi)
k_hat = lambda s: 3 * s * kernel(s) / M_MU**2  # tends to 1 at large s
print(f"\nK_hat(s) = 3 s K(s)/m_mu^2:  {k_hat(4 * 0.13957**2):.3f} at the two-pion threshold, "
      f"{k_hat(0.775**2):.3f} at the rho, {k_hat(1.8**2):.3f} at 1.8 GeV, {k_hat(1e4):.4f} at 100 GeV")
assert abs(k_hat(1e6) - 1) < 1e-3

PREF = ALPHA_EM**2 / (3 * np.pi**2)  # prefactor alpha^2/(3 pi^2) (dimensionless)

# exact check: a muon loop inserted in the photon line
def r_lepton(s: float) -> float:
    """sigma(e+e- -> mu+mu-) with the muon mass kept, over the massless point cross section."""
    return (1 + 2 * M_MU**2 / s) * np.sqrt(1 - 4 * M_MU**2 / s)


val, _ = quad(lambda ln_s: kernel(np.exp(ln_s)) * r_lepton(np.exp(ln_s)),
              np.log(4 * M_MU**2), np.log(4 * M_MU**2) + 40.0, epsabs=0, epsrel=1e-10, limit=400)
a_muon_loop = PREF * val
exact_muon_loop = (ALPHA_EM / np.pi) ** 2 * (119 / 36 - np.pi**2 / 3)
print(f"muon-loop vacuum polarisation: dispersion integral {a_muon_loop:.6e}, "
      f"exact (alpha/pi)^2 (119/36 - pi^2/3) = {exact_muon_loop:.6e}")
assert abs(a_muon_loop / exact_muon_loop - 1) < 1e-6


def a_mu_pqcd(e_lo: float, e_hi: float) -> float:
    """Contribution to a_mu(HVP, LO) from perturbative R between two energies (GeV)."""
    edges = [e_lo] + [t for t in (TWO_M_D, TWO_M_B) if e_lo < t < e_hi] + [e_hi]
    total = 0.0
    for lo, hi in zip(edges[:-1], edges[1:]):
        nf = n_active(0.5 * (lo + hi))
        grid = np.geomspace(lo, hi, 60)  # sqrt(s) nodes (GeV); R is smooth, so few are needed
        r_vals = np.array([r_pqcd(e, nf=nf) for e in grid])
        k_vals = np.array([kernel(e**2) for e in grid])
        # ds/s = 2 d ln sqrt(s)
        total += np.trapezoid(2 * k_vals * r_vals, np.log(grid))
    return PREF * total


a_18_37 = a_mu_pqcd(1.8, 3.7)
a_above = a_mu_pqcd(1.8, 1.0e3)
A_TOTAL = 7132e-11  # leading-order HVP, 2025 White Paper (lattice average), +- 61e-11
print(f"\nperturbative-QCD contribution to a_mu(HVP, LO):")
print(f"  1.8 to 3.7 GeV (u, d, s):        {1e10 * a_18_37:6.2f} e-10   "
      "(Davier et al. 2020, same method: 33.45 +- 0.71)")
print(f"  1.8 GeV to 1 TeV, continuum only: {1e10 * a_above:6.2f} e-10")
print(f"  total from experiment-free lattice QCD: {1e10 * A_TOTAL:.1f} +- 6.1 e-10")
print(f"  fraction supplied by perturbation theory above 1.8 GeV: {100 * a_above / A_TOTAL:.1f}%")
assert abs(1e10 * a_18_37 - 33.45) < 1.5
assert 0.05 < a_above / A_TOTAL < 0.09

# %% [markdown]
# ## 5. Figure

# %%
e_grid = np.concatenate([np.geomspace(1.8, TWO_M_D * 0.999, 40),
                         np.geomspace(TWO_M_D * 1.001, TWO_M_B * 0.999, 40),
                         np.geomspace(TWO_M_B * 1.001, 45.0, 40)])  # sqrt(s) (GeV)
r_curve = np.array([r_pqcd(e) for e in e_grid])
r_naive = np.array([r_parton(n_active(e)) for e in e_grid])

fig, axes = plt.subplots(1, 2, figsize=(13.5, 4.8))
ax = axes[0]
ax.plot(e_grid, r_naive, "k:", lw=1.2, label=r"parton model, $N_c\sum Q_q^2$ with $N_c=3$")
ax.plot(e_grid, r_naive / 3, color="gray", ls=":", lw=1.2, label=r"the same with $N_c=1$")
ax.plot(e_grid, r_curve, "C0-", lw=2, label=r"QCD to $O(\alpha_s^3)$")
ax.errorbar(BES[:, 0], BES[:, 1], yerr=bes_err, fmt="o", color="C3", ms=3, capsize=2,
            label="BESIII (2022)")
ax.errorbar([CLEO_E], [CLEO_R], yerr=[CLEO_ERR], fmt="s", color="C1", ms=5, capsize=3,
            label="CLEO (1998)")
for lo, hi, name in ((3.0, 3.1, r"$J/\psi$"), (3.68, 4.6, r"$\psi$ states"),
                     (9.4, 11.1, r"$\Upsilon$ states")):
    ax.axvspan(lo, hi, color="C2", alpha=0.15)
    ax.text(np.sqrt(lo * hi), 4.55, name, ha="center", fontsize=8, color="C2")
ax.set_xscale("log")
ax.set_xlim(1.8, 45)
ax.set_ylim(0, 5)
ax.set_xticks([2, 3, 5, 10, 20, 40])
ax.set_xticklabels(["2", "3", "5", "10", "20", "40"])
ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
ax.set_xlabel(r"$\sqrt{s}$ (GeV)")
ax.set_ylabel(r"$R=\sigma(e^+e^-\to{\rm hadrons})/\sigma_{\rm pt}$")
ax.set_title("(a) the R ratio between the resonances")
ax.legend(fontsize=8, loc="lower right")

ax = axes[1]
s_grid = np.geomspace(4 * 0.13957**2, 1e4, 200)  # s (GeV^2)
ax.loglog(np.sqrt(s_grid), [kernel(s) for s in s_grid], "C0-", lw=2, label=r"$K(s)$")
ax.loglog(np.sqrt(s_grid), M_MU**2 / (3 * s_grid), "k:", label=r"$m_\mu^2/3s$")
ax.axvline(0.775, color="C3", lw=1, ls="--")
ax.text(0.80, 2e-6, r"$\rho(770)$", color="C3")
ax.axvspan(1.8, 100, color="C1", alpha=0.15)
ax.text(2.2, 3e-2, "perturbative QCD\n" + f"{100 * a_above / A_TOTAL:.0f}% of the total", fontsize=9)
ax.set_xlabel(r"$\sqrt{s}$ (GeV)")
ax.set_ylabel(r"kernel $K(s)$")
ax.set_title(r"(b) weight of $R(s)$ in the muon $g-2$ integral")
ax.legend(fontsize=8, loc="lower left")

fig.tight_layout()
fig.savefig(FIG / "r_ratio.png", dpi=150, bbox_inches="tight")
print(f"\nfigure saved to {FIG / 'r_ratio.png'}")
print("All checks passed.")
