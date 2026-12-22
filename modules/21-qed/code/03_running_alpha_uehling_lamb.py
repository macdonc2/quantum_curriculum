"""Module 21, script 03: vacuum polarisation, the running of alpha, the Uehling potential,
the hydrogen Lamb shift and the electron anomaly.

What the script does
--------------------
1. The renormalised one-loop vacuum-polarisation function Pi_2(q^2) (README eq. 9.3), evaluated by
   quadrature over the Feynman parameter, is compared with its small-|q^2| expansion
   (README eq. 9.5) and its large-|q^2| logarithm (README eq. 9.6).  The leptonic one-loop
   shift Delta alpha(M_Z^2) is computed and alpha_eff(q^2) = alpha / (1 - Pi_2(q^2)) is plotted
   (README eq. 9.4).
2. The Uehling potential (README eq. 9.8), computed by quadrature, is checked against its short-
   and long-distance limits (README eq. 9.9).
3. Vacuum-polarisation shifts of the n = 2 levels of hydrogen and of muonic hydrogen, computed
   with exact Schroedinger wavefunctions.  Hydrogen 2S is checked against the contact formula
   (README eq. 9.10); for muonic hydrogen the contact formula fails and the full integral gives the
   ~205 meV that dominates the muonic Lamb shift.
4. The hydrogen 2S1/2 - 2P1/2 Lamb shift from the order alpha (Z alpha)^4 and alpha (Z alpha)^5
   formulae (README eqs. 13.2-13.4), compared with the measured 1057.8 MHz.
5. The electron anomaly: the analytic two-loop coefficient (README eq. 14.2) and the QED series
   compared with the 2023 measurement.

Units: natural units, hbar = c = 1, energies in MeV unless stated; frequencies in MHz via
E / h.  Constants from scipy.constants (CODATA 2022).

Expect: all assertions pass; figure figures/running_alpha_uehling.png.

Run from the repository root:
  .venv/bin/python modules/21-qed/code/03_running_alpha_uehling_lamb.py
"""
# %%
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import constants as sc
from scipy.integrate import quad
from scipy.special import zeta

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)

ALPHA = sc.fine_structure  # fine-structure constant (CODATA 2022), dimensionless
ME = sc.physical_constants["electron mass energy equivalent in MeV"][0]  # MeV
MMU = sc.physical_constants["muon mass energy equivalent in MeV"][0]  # MeV
MTAU = sc.physical_constants["tau mass energy equivalent in MeV"][0]  # MeV
MP = sc.physical_constants["proton mass energy equivalent in MeV"][0]  # MeV
MZ = 91188.0  # Z mass, MeV (PDG 2024: 91.1880 GeV)
H_MEV_S = sc.h / sc.e * 1e-6  # Planck constant h in MeV s
EULER_GAMMA = np.euler_gamma

# %% [markdown]
# ## 1. Vacuum polarisation and the running coupling


# %%
def pi2(q2, m, alpha=ALPHA):
    """Real part of the renormalised one-loop Pi_2(q^2) for a lepton of mass m (eq. 9.3).

    q2 in MeV^2 (positive = timelike).  Pi_2(0) = 0 by the on-shell renormalisation condition.
    """
    f = lambda x: x * (1 - x) * np.log(abs(1 - x * (1 - x) * q2 / m**2))
    # the integrand has integrable log singularities when q2 > 4 m^2; tell quad where they are
    pts = None
    if q2 > 4 * m**2:
        r = np.sqrt(1 - 4 * m**2 / q2)
        pts = [(1 - r) / 2, (1 + r) / 2]
    return (2 * alpha / np.pi) * quad(f, 0, 1, points=pts, limit=200)[0]


# small |q^2|: Pi_2 = -alpha q^2 / (15 pi m^2)   (eq. 9.5)
for q2 in (-1e-3 * ME**2, 1e-3 * ME**2):
    exact, approx = pi2(q2, ME), -ALPHA * q2 / (15 * np.pi * ME**2)
    print(f"q^2 = {q2/ME**2:+.0e} m^2: Pi_2 = {exact:.6e}, -alpha q^2/(15 pi m^2) = {approx:.6e}")
    assert abs(exact / approx - 1) < 1e-3

# large spacelike |q^2|: Pi_2 -> (alpha/3pi) [ln(Q^2/m^2) - 5/3]   (eq. 9.6)
for Q2 in (1e4 * ME**2, 1e8 * ME**2):
    exact, approx = pi2(-Q2, ME), ALPHA / (3 * np.pi) * (np.log(Q2 / ME**2) - 5 / 3)
    print(f"Q^2 = {Q2/ME**2:.0e} m^2: Pi_2 = {exact:.8f}, log formula = {approx:.8f}")
    assert abs(exact - approx) < 2 * ALPHA / np.pi * ME**2 / Q2 * (1 + np.log(Q2 / ME**2))

# leptonic one-loop shift at the Z pole (timelike, real part)
dalpha = {name: pi2(MZ**2, m) for name, m in (("e", ME), ("mu", MMU), ("tau", MTAU))}
dalpha_log = {name: ALPHA / (3 * np.pi) * (np.log(MZ**2 / m**2) - 5 / 3) for name, m in (("e", ME), ("mu", MMU), ("tau", MTAU))}
tot = sum(dalpha.values())
print("\none-loop leptonic Delta alpha(M_Z^2):")
for k in dalpha:
    print(f"   {k:3s}: {dalpha[k]:.6f}   (log formula {dalpha_log[k]:.6f})")
print(f"   sum  {tot:.5f};  1/alpha(0) = {1/ALPHA:.3f}  ->  1/alpha(M_Z) with leptons only = {(1-tot)/ALPHA:.3f}")
assert abs(tot - 0.03142) < 2e-4  # leptonic one-loop value; the full three-loop value is 0.031498
# with the hadronic part Delta alpha_had^(5)(M_Z^2) ~ 0.0276 (data-driven, PDG) and the top quark
# (negligible here) one obtains 1/alpha(M_Z) ~ 128.9
dal_had = 0.02766  # hadronic five-flavour contribution, dimensionless (PDG review value, rounded)
print(f"   adding Delta alpha_had ~ {dal_had}: 1/alpha(M_Z) ~ {(1-0.031498-dal_had)/ALPHA:.2f}")

# %% [markdown]
# ## 2. The Uehling potential


# %%
def uehling_K(x):
    """K(x) with V(r) = -(Z alpha/r) [1 + (2 alpha/3pi) K(2 m r)]; x = 2 m r  (eq. 9.8)."""
    f = lambda u: np.exp(-x * u) * (1 + 1 / (2 * u**2)) * np.sqrt(u**2 - 1) / u**2
    return quad(f, 1, np.inf, limit=200)[0]


for mr in (1e-4, 1e-3):  # m r, dimensionless
    short = -np.log(mr) - EULER_GAMMA - 5 / 6
    print(f"m r = {mr:.0e}: K = {uehling_K(2*mr):.6f}, short-distance form ln(1/mr) - gamma - 5/6 = {short:.6f}")
    assert abs(uehling_K(2 * mr) - short) < 10 * mr * (1 + abs(np.log(mr)))
for mr in (5.0, 10.0):
    # (2 alpha/3pi) K -> (alpha / (4 sqrt(pi))) e^{-2mr} / (mr)^{3/2}, i.e. K -> (3 sqrt(pi)/8) e^{-2mr}/(mr)^{3/2}
    longf = 3 * np.sqrt(np.pi) / 8 * np.exp(-2 * mr) / mr**1.5
    print(f"m r = {mr:4.1f}: K = {uehling_K(2*mr):.6e}, long-distance form = {longf:.6e}, ratio {uehling_K(2*mr)/longf:.4f}")
    assert abs(uehling_K(2 * mr) / longf - 1) < 2.0 / mr  # corrections O(1/(m r))

# %% [markdown]
# ## 3. Vacuum-polarisation level shifts in hydrogen and muonic hydrogen


# %%
def vp_shift(n_l, m_orb, m_nuc, m_loop=ME, Z=1):
    """<n l | delta V_Uehling | n l> in MeV for 2S or 2P, exact Schroedinger wavefunctions.

    The r-integral is done analytically: for e^{-2 m_loop u r}, with lambda = 1/a + 2 m_loop u,
      2S: int r^2 R^2 (1/r) e^{-2 m u r} dr = (1/2a^3) [1/lam^2 - 2/(a lam^3) + 6/(4 a^2 lam^4)]
      2P: = (1/24 a^3) * 6 / (a^2 lam^4)
    """
    mr = m_orb * m_nuc / (m_orb + m_nuc)  # reduced mass, MeV
    a = 1 / (Z * ALPHA * mr)  # Bohr radius, MeV^-1

    def radial(u):
        lam = 1 / a + 2 * m_loop * u
        if n_l == "2S":
            return (1 / (2 * a**3)) * (1 / lam**2 - 2 / (a * lam**3) + 6 / (4 * a**2 * lam**4))
        return (1 / (24 * a**3)) * 6 / (a**2 * lam**4)

    weight = lambda u: (1 + 1 / (2 * u**2)) * np.sqrt(u**2 - 1) / u**2
    integral = quad(lambda u: weight(u) * radial(u), 1, np.inf, limit=200)[0]
    return -Z * ALPHA * (2 * ALPHA / (3 * np.pi)) * integral


def contact(n, m_orb, m_nuc, Z=1):
    """Contact (delta-function) approximation for an nS level, eq. 9.10, in MeV."""
    mr = m_orb * m_nuc / (m_orb + m_nuc)
    return -4 * ALPHA * (Z * ALPHA) ** 4 * mr**3 / (15 * np.pi * n**3 * ME**2)


to_MHz = lambda E: E / H_MEV_S / 1e6  # MeV -> MHz
dS, dP = vp_shift("2S", ME, MP), vp_shift("2P", ME, MP)
cS = contact(2, ME, MP)
mr_H = ME * MP / (ME + MP)
print(f"\nhydrogen: Uehling shift 2S = {to_MHz(dS):.3f} MHz, 2P = {to_MHz(dP):.5f} MHz, contact formula 2S = {to_MHz(cS):.3f} MHz")
expected_ratio = 1 - (75 * np.pi / 192) * ALPHA * mr_H / ME  # next term: A50(VP) = 5 pi/48 relative to A40 = -4/15
print(f"   ratio exact/contact = {dS/cS:.5f}; expected 1 - (75 pi/192) Z alpha m_r/m = {expected_ratio:.5f}")
assert abs(dS / cS - expected_ratio) < 2e-4
uS, uP = vp_shift("2S", MMU, MP), vp_shift("2P", MMU, MP)
lamb_mu_vp = (uP - uS) * 1e9  # meV
print(f"muonic hydrogen: Uehling E(2P) - E(2S) = {lamb_mu_vp:.3f} meV; contact formula would give {-contact(2, MMU, MP)*1e9:.1f} meV")
assert 204.8 < lamb_mu_vp < 205.2  # literature: 205.0 meV for the one-loop electron VP

# finite proton size: Delta E(2S) = (2/3n^3)(Z alpha)^4 m_r^3 r_p^2 = (Z alpha)^4 m_r^3 r_p^2 / 12 for n = 2
mr_mu = MMU * MP / (MMU + MP)
HBARC_FM = sc.hbar * sc.c / sc.e * 1e-6 * 1e15  # hbar c in MeV fm
coef_mu = (ALPHA**4 * mr_mu**3 / 12) / HBARC_FM**2 * 1e9  # meV per fm^2
coef_H = (ALPHA**4 * mr_H**3 / 12) / HBARC_FM**2 / H_MEV_S / 1e6  # MHz per fm^2
print(f"finite-size coefficient: muonic H {coef_mu:.4f} meV/fm^2 (literature 5.2275 incl. small corrections), H {coef_H:.4f} MHz/fm^2")
assert abs(coef_mu - 5.20) < 0.05

# %% [markdown]
# ## 4. The hydrogen Lamb shift at orders alpha (Z alpha)^4 and alpha (Z alpha)^5

# %%
LNK0_2S, LNK0_2P = 2.811769893, -0.030016709  # Bethe logarithms ln(k0/Ry) for n=2 (Drake and Swainson 1990)
unit = ALPHA / np.pi * ALPHA**4 * ME / 8 * (mr_H / ME) ** 3  # (alpha/pi)(Z alpha)^4 m_r^3/(m^2 n^3), n = 2, in MeV
A41 = 4 / 3
A40_S = -4 / 3 * LNK0_2S + 10 / 9 - 4 / 15  # self-energy + vacuum polarisation
A40_P = -4 / 3 * LNK0_2P - 1 / 6  # 2P1/2: anomalous-moment term -1/(2 kappa (2l+1)), kappa = 1
A50_S = 4 * np.pi * (139 / 128 - np.log(2) / 2) + 5 * np.pi / 48  # self-energy + vacuum polarisation
L = np.log(1 / ALPHA**2)
lamb4 = to_MHz(unit * (A41 * L + A40_S - A40_P))
lamb5 = to_MHz(unit * ALPHA * A50_S)
print(f"\nLamb shift 2S1/2 - 2P1/2 in hydrogen:")
print(f"   unit (alpha/pi) alpha^4 m_r^3/(8 m^2) = {to_MHz(unit):.3f} MHz")
print(f"   order alpha(Z alpha)^4: {lamb4:.2f} MHz  [log term {to_MHz(unit*A41*L):.1f}, Bethe logs {to_MHz(unit*4/3*(LNK0_2P-LNK0_2S)):.1f}]")
print(f"   order alpha(Z alpha)^5: {lamb5:.2f} MHz;  sum {lamb4+lamb5:.2f} MHz;  measured 1057.8 MHz")
assert abs(lamb4 + lamb5 - 1057.8) < 3.0
vp_part = to_MHz(unit * (-4 / 15))
print(f"   of which vacuum polarisation (A40 = -4/15): {vp_part:.2f} MHz (compare section 3: {to_MHz(dS-dP):.2f} MHz)")

# %% [markdown]
# ## 5. The electron anomaly


# %%
C4 = 197 / 144 + np.pi**2 / 12 - np.pi**2 / 2 * np.log(2) + 3 / 4 * zeta(3)  # Petermann, Sommerfield 1957
print(f"\nC4 (two-loop, mass independent) = {C4:.12f}")
assert abs(C4 - (-0.328478965579)) < 1e-11
C6 = 1.181241456587  # Laporta and Remiddi 1996, analytic
C8 = -1.912245764  # Laporta 2017, semi-analytic
A_E_EXP = 0.00115965218059  # Fan et al. 2023, uncertainty 0.00000000000013
x = ALPHA / np.pi
partial = [0.5 * x, C4 * x**2, C6 * x**3, C8 * x**4]
run = 0.0
for k, t in enumerate(partial, start=1):
    run += t
    print(f"   through (alpha/pi)^{k}: a_e = {run:.15f}, minus experiment = {run-A_E_EXP:+.2e}")
print(f"   size of the next term ~ 6 (alpha/pi)^5 = {6*x**5:.1e}; mass-dependent and hadronic terms ~ 4e-12")
assert abs(run - A_E_EXP) < 1e-11
print(f"   Schwinger term alone alpha/2pi = {0.5*x:.8f}: {(0.5*x/A_E_EXP-1)*100:+.3f}% from experiment")

# %% [markdown]
# ## Figure

# %%
fig, axes = plt.subplots(1, 3, figsize=(16, 4.6))
ax = axes[0]
Q = np.geomspace(1e-3, 1e5, 300)  # MeV, spacelike Q = sqrt(-q^2)
inv_alpha = []  # 1/alpha_eff(-Q^2) with e, mu and tau loops, dimensionless
for Qv in Q:
    p = sum(pi2(-Qv**2, m) for m in (ME, MMU, MTAU))
    inv_alpha.append((1 - p) / ALPHA)
ax.semilogx(Q, inv_alpha, "C3-", label="one loop, e + mu + tau")
ax.semilogx(Q[Q > 10 * ME], [(1 - ALPHA / (3 * np.pi) * (np.log(Qv**2 / ME**2) - 5 / 3)) / ALPHA for Qv in Q[Q > 10 * ME]], "k:", label="electron only, log formula")
ax.axhline(1 / ALPHA, color="gray", lw=0.8)
ax.set_xlabel(r"$Q=\sqrt{-q^2}$  [MeV]")
ax.set_ylabel(r"$1/\alpha_{\rm eff}(q^2)$ (leptons only)")
ax.set_title("Running coupling")
ax.legend()

ax = axes[1]
mr_grid = np.geomspace(1e-3, 3, 200)
K = np.array([uehling_K(2 * v) for v in mr_grid])
ax.loglog(mr_grid, K, "C3-", label=r"$K(2mr)$ exact")
ax.loglog(mr_grid[mr_grid < 0.3], -np.log(mr_grid[mr_grid < 0.3]) - EULER_GAMMA - 5 / 6, "k--", label=r"$\ln(1/mr)-\gamma_E-5/6$")
mm = mr_grid[mr_grid > 0.5]
ax.loglog(mm, 3 * np.sqrt(np.pi) / 8 * np.exp(-2 * mm) / mm**1.5, "k:", label=r"$\frac{3\sqrt{\pi}}{8}e^{-2mr}(mr)^{-3/2}$")
ax.set_ylim(1e-4, 10)
ax.set_xlabel(r"$m_e r$")
ax.set_ylabel(r"relative correction $\times\, 3\pi/2\alpha$")
ax.set_title("Uehling potential")
ax.legend(fontsize=8)

ax = axes[2]
r = np.geomspace(1e-3, 10, 300)  # in units of 1/m_e = 386 fm
a_mu = 1 / (ALPHA * mr_mu) * ME  # muonic Bohr radius in units of 1/m_e
R2S = lambda rr, a: (1 / (2 * a**3)) * (1 - rr / (2 * a)) ** 2 * np.exp(-rr / a)  # 2S radial density
dens = r**3 * R2S(r, a_mu)  # probability per unit ln r
ax.semilogx(r, dens / dens.max(), "C3-", label=r"$\mu$p 2S: $r^3R_{20}^2$ (per unit $\ln r$, peak = 1)")
ax.semilogx(r, np.array([2 * ALPHA / (3 * np.pi) * uehling_K(2 * v) for v in r]) * 100, "C0-", label=r"Uehling relative correction $\times 100$")
ax.axvline(a_mu, color="C3", ls=":", lw=0.8)
ax.set_xlabel(r"$m_e r$  (1 = 386 fm)")
ax.set_title(f"Muonic hydrogen: Bohr radius = {a_mu:.2f}/m_e")
ax.legend(fontsize=8)
fig.tight_layout()
fig.savefig(FIG / "running_alpha_uehling.png", dpi=150, bbox_inches="tight")
print(f"\nsaved {FIG / 'running_alpha_uehling.png'}")
print("all checks passed")
