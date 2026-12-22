"""Module 19, script 02: the Casimir effect with explicit regulators.

What the script does
--------------------
1. One space dimension, massless scalar field with Dirichlet walls a distance L apart
   (README section 5.1).  The regulated zero-point energy is
       E(L, Lambda) = (pi/2L) sum_{n>=1} n f(n pi/(L Lambda)),
   and the script shows, for three smooth cutoff functions f, that
       E = (L Lambda^2/2 pi) int_0^inf x f(x) dx  -  pi/(24 L)  +  O(1/Lambda^2)
   (README eq. 5.3): the term that survives is independent of f.  A sharp cutoff is
   included to show that it does NOT converge.
2. The same quantity with a physical cutoff: a chain of N masses and springs with fixed
   ends, whose exact zero-point energy is (1/2a)[cot(pi/(4(N+1))) - 1].  Its expansion in
   a/L is bulk + surface - pi/(24 L) + ... (README eq. 5.5): the lattice reproduces the
   universal term with no regulator put in by hand.
3. The electromagnetic field between perfectly conducting parallel plates (README
   section 5.2): the regulated mode sum minus the mode integral tends to
   E/A = -pi^2/(720 a^3) for two different regulators (README eqs. 5.6-5.7).
4. Real metals: the zero-temperature Lifshitz formula with plasma-model reflection
   coefficients, integrated numerically.  Checks: perfect reflectors give Casimir's
   result; the small-(delta/a) expansions 1 - (16/3) delta/a (pressure) and
   1 - 4 delta/a (energy, hence sphere-plate force) are reproduced (README eq. 5.8).
5. Numbers in SI units: pressure between ideal plates, the sphere-plate force in the
   geometry of Mohideen and Roy (1998), the proximity-force approximation checked by
   direct integration over the sphere, and the thermal length hbar c/(k_B T).

Units: parts 1-3 are in natural units (hbar = c = 1) and are dimensionless after scaling
by the plate separation; parts 4-5 use SI units with scipy.constants.

Notation: in part 1 the wall separation is written L here; it is the a of README eqs.
5.1-5.4, and eps = pi/(L Lambda) is the README's epsilon = pi/(a Lambda).  In part 2 the
lattice spacing (d in README eq. 5.5) is the unit of length and L is the distance between
the clamped ends, as in the README.  In parts 3-5, a is the plate separation.

Expect: every assertion passes; figure figures/casimir_regularisation.png with four panels.

Run from the repository root:
  .venv/bin/python modules/19-free-quantum-fields/code/02_casimir_regularised.py
"""
# %%
import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import constants as const
from scipy.special import erfc, zeta

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)

# %% [markdown]
# ## 1. One dimension: regulator independence of -pi/(24 L)
#
# With eps = pi/(L Lambda) the regulated energy is (pi/2L) S(eps), S = sum_n n f(n eps).
# The Euler-Maclaurin formula gives S = I1/eps^2 - 1/12 + O(eps^2) with I1 = int x f dx,
# for any smooth f with f(0) = 1 that falls off fast enough.

# %%
REGULATORS = {
    # name: (cutoff function f(x), I1 = int_0^inf x f(x) dx)
    "exponential  exp(-x)": (lambda x: np.exp(-x), 1.0),
    "Gaussian  exp(-x^2)": (lambda x: np.exp(-x**2), 0.5),
    "rational  (1+x^2)^-2": (lambda x: (1.0 + x**2) ** -2, 0.5),
}


def residual_1d(f, i1, eps, x_max=2.0e4):
    """S(eps) - I1/eps^2 for the regulated sum S = sum_{n>=1} n f(n eps).

    eps = pi/(L Lambda) (dimensionless).  The sum is cut at n eps = x_max, far in the tail;
    for the rational regulator the neglected tail is int_{x_max}^inf x f dx / eps^2,
    which is added back analytically below.
    """
    n = np.arange(1, int(x_max / eps) + 1, dtype=float)
    return math.fsum(n * f(n * eps)) - i1 / eps**2


eps_values = np.array([0.4, 0.2, 0.1, 0.05, 0.025])  # pi/(L Lambda)
print("1. 1D scalar field: S(eps) - I1/eps^2, which should tend to -1/12 = -0.083333")
print("   eps      " + "   ".join(f"{name:>22s}" for name in REGULATORS))
table_1d = {}
for name, (f, i1) in REGULATORS.items():
    vals = []
    for eps in eps_values:
        if name.startswith("rational"):
            x_max = 2.0e3  # tail beyond x_max: int_X^inf x (1+x^2)^-2 dx = 1/(2 (1+X^2))
            n_max = int(x_max / eps)
            x_edge = (n_max + 0.5) * eps  # midpoint rule edge of the summed range
            tail = 0.5 / (1.0 + x_edge**2) / eps**2
            vals.append(residual_1d(f, i1, eps, x_max=x_max) + tail)
        else:
            vals.append(residual_1d(f, i1, eps, x_max=60.0))
    table_1d[name] = np.array(vals)
for i, eps in enumerate(eps_values):
    print(f"   {eps:5.3f}    " + "   ".join(f"{table_1d[name][i]:22.8f}" for name in REGULATORS))
for name, vals in table_1d.items():
    assert abs(vals[-1] + 1.0 / 12.0) < 2e-5, name  # eps = 0.025: error ~ eps^2/100
    # the approach is quadratic in eps: halving eps divides the error by about 4
    ratio = (vals[-2] + 1 / 12) / (vals[-1] + 1 / 12)
    assert 3.5 < ratio < 4.5, (name, ratio)

# closed form for the exponential regulator: sum n e^{-n eps} = e^{-eps}/(1-e^{-eps})^2
closed = np.exp(-eps_values) / (1.0 - np.exp(-eps_values)) ** 2 - 1.0 / eps_values**2
assert np.allclose(closed, table_1d["exponential  exp(-x)"], atol=1e-9)

# a sharp cutoff theta(1 - x) does not converge: the residual jumps by O(1/eps)
sharp = []
for eps in (0.0101, 0.0100, 0.0099, 0.00985):
    n = np.arange(1, int(math.floor(1.0 / eps)) + 1, dtype=float)
    sharp.append(n.sum() - 0.5 / eps**2)
print("   sharp cutoff, eps = 0.0101, 0.0100, 0.0099, 0.00985:", np.round(sharp, 3))
assert np.ptp(sharp) > 10.0  # scatter of order 1/eps instead of a limit

# %% [markdown]
# ## 2. A physical cutoff: the chain with fixed ends
#
# N masses between two clamped ends, spacing a = 1, wave speed 1: omega_n =
# 2 sin(n pi/(2(N+1))), n = 1..N.  With L = (N+1) a the zero-point energy is
#   E0 = (1/2) sum omega_n = (1/2)[cot(pi/(4(N+1))) - 1]
#      = 2L/pi - 1/2 - pi/(24 L) - ...
# bulk (proportional to L), surface (independent of L), then the Casimir term.


# %%
def chain_zero_point(n_masses):
    """Zero-point energy of the clamped chain by direct diagonalisation (units 1/a)."""
    k_mat = 2.0 * np.eye(n_masses) - np.eye(n_masses, k=1) - np.eye(n_masses, k=-1)
    return 0.5 * np.sum(np.sqrt(np.linalg.eigvalsh(k_mat)))


print("2. clamped chain: [E0 - 2L/pi + 1/2] * (-24 L/pi), which should tend to 1")
chain_n = np.array([4, 8, 16, 32, 64, 128, 256])
chain_ratio = []
for n_masses in chain_n:
    length = n_masses + 1.0  # L in units of a
    e_num = chain_zero_point(n_masses)
    e_cot = 0.5 * (1.0 / math.tan(math.pi / (4.0 * length)) - 1.0)
    assert abs(e_num - e_cot) < 1e-9 * length
    chain_ratio.append((e_cot - 2.0 * length / math.pi + 0.5) * (-24.0 * length / math.pi))
    print(f"   N = {n_masses:4d}   E0 = {e_num:12.6f}   ratio = {chain_ratio[-1]:.6f}")
chain_ratio = np.array(chain_ratio)
# next term of the cotangent series: ratio = 1 + (pi^2/240)/(N+1)^2
assert np.allclose(chain_ratio, 1.0 + (math.pi**2 / 240.0) / (chain_n + 1.0) ** 2, rtol=1e-5)

# piston: a clamped atom at position L inside a chain of total length L_tot.
# E(L) + E(L_tot - L): bulk and surface terms are independent of L, the rest is the Casimir energy.
L_TOT = 400  # total number of bonds
pos = np.arange(10, 200, 10)  # piston position L (bonds)
e_piston = np.array([0.5 * (1 / math.tan(math.pi / (4 * l)) - 1)
                     + 0.5 * (1 / math.tan(math.pi / (4 * (L_TOT - l))) - 1) for l in pos])
e_pred = 2 * L_TOT / math.pi - 1.0 - (math.pi / 24) * (1 / pos + 1 / (L_TOT - pos))
assert np.max(np.abs(e_piston - e_pred)) < 2e-5
print("   piston in a chain of 400 bonds: E(L) - const = -(pi/24)(1/L + 1/(L_tot-L)) to 2e-5")

# %% [markdown]
# ## 3. Electromagnetic field between perfect plates
#
# With plate separation a and eps = pi/(a Lambda), the energy per unit area is
#   E/A = [F(0)/2 + sum_{n>=1} F(n)] - int_0^inf F(n) dn,
#   F(n) = (Lambda^3/2 pi) g(n eps),   g(y) = int_y^inf w^2 f(w) dw,
# (two polarisations for n >= 1, one for n = 0), so that
#   E/A = (pi^2/(2 a^3)) c(eps),   c = [g(0)/2 + sum g(n eps) - (1/eps) int g] / eps^3 .
# Euler-Maclaurin: c -> g'''(0)/720 = -2/720, i.e. E/A = -pi^2/(720 a^3).

# %%
PLATE_REGULATORS = {
    # name: (g(y), int_0^inf g(y) dy = int_0^inf w^3 f(w) dw)
    "exponential": (lambda y: (y**2 + 2.0 * y + 2.0) * np.exp(-y), 6.0),
    "Gaussian": (lambda y: 0.5 * y * np.exp(-y**2) + 0.25 * math.sqrt(math.pi) * erfc(y), 0.5),
}


def plate_coefficient(g, g_int, eps):
    """c(eps) defined above; the Casimir value is -1/360."""
    n = np.arange(1, int(80.0 / eps) + 1, dtype=float)
    total = math.fsum(g(n * eps)) + 0.5 * float(g(0.0))
    return (total - g_int / eps) / eps**3


eps_plate = np.array([0.4, 0.2, 0.1, 0.05])
print("3. parallel plates: -720 a^3 (E/A) / pi^2, which should tend to 1")
plate_table = {}
for name, (g, g_int) in PLATE_REGULATORS.items():
    plate_table[name] = np.array([-360.0 * plate_coefficient(g, g_int, e) for e in eps_plate])
for i, eps in enumerate(eps_plate):
    print(f"   eps = {eps:5.3f}   " + "   ".join(f"{name}: {plate_table[name][i]:.6f}" for name in plate_table))
for name, vals in plate_table.items():
    assert abs(vals[-1] - 1.0) < 2e-3, name

# %% [markdown]
# ## 4. Real metals: Lifshitz formula with the plasma model
#
# At zero temperature, for two identical half-spaces a distance a apart,
#   P/P_0 = (15/(2 pi^4)) int_0^inf dx x^3 int_0^1 dt sum_p [ e^x / r_p^2 - 1 ]^-1 ,
#   E/E_0 = -(45/(2 pi^4)) int_0^inf dx x^2 int_0^1 dt sum_p ln(1 - r_p^2 e^-x) ,
# where x = 2 kappa a, kappa^2 = k^2 + xi^2/c^2 (k: in-plane wavenumber, xi: imaginary
# frequency), t = xi/(c kappa), and P_0, E_0 are Casimir's ideal values.  For the plasma
# model eps(i xi) = 1 + omega_p^2/xi^2, with delta = c/omega_p the penetration depth,
#   r_TE = (kappa - kappa')/(kappa + kappa'),  r_TM = (eps kappa - kappa')/(eps kappa + kappa'),
#   kappa' = sqrt(kappa^2 + 1/delta^2).

# %%
XG, WXG = np.polynomial.laguerre.laggauss(80)  # Gauss-Laguerre nodes for int_0^inf dx e^-x ...
TG, WTG = np.polynomial.legendre.leggauss(80)
TG, WTG = 0.5 * (TG + 1.0), 0.5 * WTG  # Gauss-Legendre nodes on t in (0, 1)


def lifshitz_ratios(delta_over_a):
    """Return (P/P_0, E/E_0) for the plasma model at T = 0; delta_over_a = c/(omega_p a).

    delta_over_a = 0 gives perfect reflectors.
    """
    x = XG[:, None]  # 2 kappa a (dimensionless)
    t = TG[None, :]  # xi/(c kappa) (dimensionless)
    if delta_over_a == 0.0:
        r2_te = np.ones_like(x * t)
        r2_tm = np.ones_like(x * t)
    else:
        kap = x / 2.0  # kappa a
        kap_p = np.sqrt(kap**2 + 1.0 / delta_over_a**2)  # kappa' a
        eps = 1.0 + 1.0 / (delta_over_a * kap * t) ** 2  # permittivity at imaginary frequency
        r2_te = ((kap - kap_p) / (kap + kap_p)) ** 2 * np.ones_like(t)
        r2_tm = ((eps * kap - kap_p) / (eps * kap + kap_p)) ** 2
    p_sum = sum(1.0 / (np.exp(x) / r2 - 1.0) for r2 in (r2_te, r2_tm))
    e_sum = sum(np.log1p(-r2 * np.exp(-x)) for r2 in (r2_te, r2_tm))
    # Gauss-Laguerre weights include e^-x, so multiply the integrand by e^x
    wx = (WXG * np.exp(XG))[:, None]
    p_ratio = 15.0 / (2.0 * math.pi**4) * np.sum(wx * x**3 * p_sum * WTG[None, :])
    e_ratio = -45.0 / (2.0 * math.pi**4) * np.sum(wx * x**2 * e_sum * WTG[None, :])
    return p_ratio, e_ratio


p_ideal, e_ideal = lifshitz_ratios(0.0)
print(f"4. Lifshitz formula, perfect reflectors: P/P_0 = {p_ideal:.8f}, E/E_0 = {e_ideal:.8f}")
assert abs(p_ideal - 1.0) < 1e-6 and abs(e_ideal - 1.0) < 1e-6

print("   plasma model:  delta/a     P/P_0    1-(16/3)d+24d^2     E/E_0    1-4d+(72/5)d^2")
for d in (0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2):
    p_r, e_r = lifshitz_ratios(d)
    p_series = 1.0 - 16.0 / 3.0 * d + 24.0 * d**2
    e_series = 1.0 - 4.0 * d + 72.0 / 5.0 * d**2
    print(f"                  {d:6.3f}   {p_r:8.5f}      {p_series:8.5f}       {e_r:8.5f}     {e_series:8.5f}")
# first-order coefficients from a finite difference at small delta/a
d_small = 0.002
p_r, e_r = lifshitz_ratios(d_small)
slope_p = (1.0 - p_r) / d_small  # -> 16/3 as delta/a -> 0 (next term -24 delta/a)
slope_e = (1.0 - e_r) / d_small  # -> 4   as delta/a -> 0 (next term -(72/5) delta/a)
print(f"   first-order coefficients: pressure {slope_p:.4f} (16/3 = {16 / 3:.4f}),"
      f" energy {slope_e:.4f} (4)")
assert abs(slope_p + 24.0 * d_small - 16.0 / 3.0) < 5e-3
assert abs(slope_e + 14.4 * d_small - 4.0) < 5e-3

# %% [markdown]
# ## 5. Numbers
#
# Ideal plates: P_0 = pi^2 hbar c/(240 a^4).  Sphere of radius R at closest distance a from a
# plate, proximity-force approximation (PFA): F = 2 pi R (E/A) = pi^3 hbar c R/(360 a^3).

# %%
HBARC = const.hbar * const.c  # hbar c (J m)


def casimir_pressure(a):
    """Magnitude of the ideal Casimir pressure (Pa) at plate separation a (m)."""
    return math.pi**2 * HBARC / (240.0 * a**4)


def casimir_energy_area(a):
    """Magnitude of the ideal Casimir energy per unit area (J/m^2) at separation a (m)."""
    return math.pi**2 * HBARC / (720.0 * a**3)


print("5. ideal parallel plates:")
for a_nm in (10.0, 100.0, 1000.0, 10000.0):
    a_m = a_nm * 1e-9
    print(f"   a = {a_nm:7.0f} nm   P_0 = {casimir_pressure(a_m):10.3e} Pa"
          f"   E_0/A = {casimir_energy_area(a_m):10.3e} J/m^2")
assert abs(casimir_pressure(1e-6) - 1.3001e-3) < 1e-6  # 1.30 mPa at one micron
A_ATM = (math.pi**2 * HBARC / (240 * const.atm)) ** 0.25  # separation at which P_0 = 1 atm (m)
assert abs(A_ATM * 1e9 - 10.6) < 0.05  # the 10.6 nm quoted in README section 5.2
print(f"   separation at which P_0 equals 1 atm: "
      f"{(math.pi**2 * HBARC / (240 * const.atm)) ** 0.25 * 1e9:.1f} nm")

# geometry of Mohideen and Roy (1998): aluminium-coated sphere of diameter 196 um
R_SPHERE = 98e-6  # sphere radius (m)
LAMBDA_P_AL = 100e-9  # plasma wavelength of aluminium used in that analysis (m)
DELTA_AL = LAMBDA_P_AL / (2.0 * math.pi)  # penetration depth c/omega_p (m)
A_ROUGH = 35e-9  # reported average roughness amplitude A_r (m)
print(f"   Al: delta = c/omega_p = {DELTA_AL * 1e9:.2f} nm, hbar omega_p = "
      f"{const.h * const.c / LAMBDA_P_AL / const.e:.1f} eV")
print("   sphere-plate force, R = 98 um (pN):")
print("      a (nm)   ideal PFA   x plasma (Lifshitz)   x plasma (2nd-order series)   x roughness")
for a_nm in (120.0, 200.0, 300.0, 500.0, 900.0):
    a_m = a_nm * 1e-9
    f_ideal = 2.0 * math.pi * R_SPHERE * casimir_energy_area(a_m)
    d = DELTA_AL / a_m
    _, e_r = lifshitz_ratios(d)
    series = 1.0 - 4.0 * d + 14.4 * d**2
    rough = 1.0 + 6.0 * (A_ROUGH / a_m) ** 2
    print(f"      {a_nm:6.0f}   {f_ideal * 1e12:9.2f}   {f_ideal * e_r * 1e12:12.2f}"
          f"   {f_ideal * series * 1e12:19.2f}   {f_ideal * series * rough * 1e12:18.2f}")
f120 = 2.0 * math.pi * R_SPHERE * casimir_energy_area(120e-9)  # ideal PFA force at 120 nm (N)
assert abs(f120 - math.pi**3 * HBARC * R_SPHERE / (360.0 * (120e-9) ** 3)) < 1e-18
# the numbers quoted in README worked example 1
D120 = DELTA_AL / 120e-9  # delta/a at the smallest separation (dimensionless)
E120 = lifshitz_ratios(D120)[1]  # plasma-model reduction of the energy, hence of the PFA force
S120 = 1.0 - 4.0 * D120 + 14.4 * D120**2  # second-order series used in the 1998 analysis
assert abs(casimir_energy_area(120e-9) - 2.51e-7) < 0.005e-7  # E/A = 2.51e-7 J/m^2
assert abs(f120 * 1e12 - 154.4) < 0.1  # 154 pN
assert abs(D120 - 0.133) < 5e-4 and abs(S120 - 0.72) < 5e-3 and abs(E120 - 0.65) < 5e-3
assert abs(f120 * S120 * 1e12 - 112.0) < 0.5 and abs(f120 * E120 * 1e12 - 100.0) < 0.5
assert abs(1.0 + 6.0 * (A_ROUGH / 120e-9) ** 2 - 1.51) < 5e-3

# PFA checked against direct integration of the plate-plate pressure over the sphere:
# F = int_0^R P_0(a + R - sqrt(R^2 - r^2)) 2 pi r dr, substituting h = R - sqrt(R^2 - r^2),
# r dr = (R - h) dh, so F = 2 pi int_0^R P_0(a + h) (R - h) dh.
a_m = 120e-9
h = np.concatenate(([0.0], np.geomspace(1e-11, R_SPHERE, 200001)))  # height above closest point (m)
integrand = 2.0 * math.pi * casimir_pressure(a_m + h) * (R_SPHERE - h)
f_direct = np.sum(0.5 * (integrand[1:] + integrand[:-1]) * np.diff(h))
print(f"   PFA check at a = 120 nm: direct integral {f_direct * 1e12:.3f} pN,"
      f" 2 pi R E/A {f120 * 1e12:.3f} pN, ratio {f_direct / f120:.5f}"
      f"  (expected 1 - a/(2R) = {1 - a_m / (2 * R_SPHERE):.5f} to leading order)")
assert abs(f_direct / f120 - 1.0) < 2.0 * a_m / R_SPHERE

T_ROOM = 300.0  # temperature (K)
lam_t = HBARC / (const.k * T_ROOM)  # thermal length hbar c/(k_B T) (m)
print(f"   thermal length hbar c/(k_B T) at 300 K: {lam_t * 1e6:.2f} um")
a_cross = math.pi**3 * lam_t / (60.0 * zeta(3))  # separation where the T = 0 ideal pressure equals
#                                               the classical limit zeta(3) k_B T/(4 pi a^3) (m)
print(f"   ideal-metal pressure: T=0 law equals the classical limit zeta(3) k_B T/(4 pi a^3)"
      f" at a = {a_cross * 1e6:.2f} um")
assert abs(casimir_pressure(a_cross) / (zeta(3) * const.k * T_ROOM / (4 * math.pi * a_cross**3)) - 1) < 1e-9
assert abs(lam_t * 1e6 - 7.63) < 0.005 and abs(a_cross * 1e6 - 3.28) < 0.005  # README section 5.3

# gold, hbar omega_p = 9.0 eV (README section 5.3): penetration depth and pressure reduction
DELTA_AU = HBARC / (9.0 * const.e)  # penetration depth c/omega_p of gold (m)
p_au_1um = lifshitz_ratios(DELTA_AU / 1e-6)[0]  # P/P_0 at a = 1 um (dimensionless)
p_au_100nm = lifshitz_ratios(DELTA_AU / 100e-9)[0]  # P/P_0 at a = 100 nm (dimensionless)
print(f"   gold: delta = {DELTA_AU * 1e9:.1f} nm; plasma-model P/P_0 = {p_au_1um:.3f} at 1 um,"
      f" {p_au_100nm:.3f} at 100 nm")
assert abs(DELTA_AU * 1e9 - 21.9) < 0.05
assert 0.88 < p_au_1um < 0.91  # "about 10% too large at 1 um"
assert 0.40 < p_au_100nm < 0.50  # "wrong by a factor of two near 100 nm"

# %% [markdown]
# ## Figure

# %%
fig, axes = plt.subplots(2, 2, figsize=(11, 8.5))

ax = axes[0, 0]
eps_fine = np.geomspace(0.02, 1.0, 40)
for name, (f, i1) in REGULATORS.items():
    if name.startswith("rational"):
        continue  # needs the tail correction; its values are in the printed table
    vals = np.array([residual_1d(f, i1, e, x_max=60.0) for e in eps_fine])
    ax.loglog(eps_fine, np.abs(vals + 1 / 12), label=name)
ax.loglog(eps_values, np.abs(table_1d["rational  (1+x^2)^-2"] + 1 / 12), "s", ms=4,
          label="rational  (1+x^2)^-2")
eps_sharp = np.geomspace(0.02, 1.0, 1500)
sharp_vals = np.array([np.arange(1, int(np.floor(1 / e)) + 1).sum() - 0.5 / e**2 for e in eps_sharp])
ax.loglog(eps_sharp, np.abs(sharp_vals + 1 / 12), lw=0.5, color="0.6", label="sharp cutoff")
ax.loglog(eps_fine, eps_fine**2 / 240, "k:", label=r"$\varepsilon^2/240$")
ax.set_ylim(1e-7, 1e2)
ax.set_xlabel(r"$\varepsilon=\pi/(a\Lambda)$  ($a$: wall separation)")
ax.set_ylabel(r"$|\,\sum_n n f(n\varepsilon) - I_1/\varepsilon^2 + 1/12\,|$")
ax.set_title("(a) 1D: distance of the regulated sum from $-1/12$")
ax.legend(fontsize=8)

ax = axes[0, 1]
ax.loglog(chain_n + 1, np.abs(chain_ratio - 1.0), "o-", label="clamped chain")
ax.loglog(chain_n + 1, (math.pi**2 / 240) / (chain_n + 1.0) ** 2, "k:", label=r"$(\pi^2/240)(d/L)^2$")
ax.set_xlabel(r"$L/d$  ($d$: lattice spacing)")
ax.set_ylabel(r"$|\,E_{\rm Cas}^{\rm lattice}/(-\pi/24L) - 1\,|$")
ax.set_title("(b) lattice cutoff: approach to $-\\pi/24L$")
ax.legend()

ax = axes[1, 0]
d_grid = np.geomspace(0.003, 1.0, 40)
ratios = np.array([lifshitz_ratios(d) for d in d_grid])
ax.semilogx(d_grid, ratios[:, 0], label=r"pressure $P/P_0$ (Lifshitz, plasma model)")
ax.semilogx(d_grid, ratios[:, 1], label=r"energy $E/E_0$")
ax.semilogx(d_grid, 1 - 16 / 3 * d_grid, "k:", label=r"$1-\frac{16}{3}\delta/a$")
ax.semilogx(d_grid, 1 - 4 * d_grid, "k--", lw=0.8, label=r"$1-4\,\delta/a$")
ax.set_ylim(0, 1.05)
ax.set_xlabel(r"$\delta/a = c/(\omega_p a)$")
ax.set_ylabel("reduction factor")
ax.set_title("(c) finite conductivity")
ax.legend(fontsize=8)

ax = axes[1, 1]
a_grid = np.geomspace(50e-9, 5e-6, 200)  # separations (m)
ax.loglog(a_grid * 1e9, [casimir_pressure(a) for a in a_grid], label="ideal plates, $T=0$")
ax.loglog(a_grid * 1e9, [casimir_pressure(a) * lifshitz_ratios(DELTA_AU / a)[0] for a in a_grid],
          label=r"gold, plasma model ($\hbar\omega_p=9$ eV)")
ax.loglog(a_grid * 1e9, zeta(3) * const.k * T_ROOM / (4 * math.pi * a_grid**3), "k:",
          label=r"classical limit $\zeta(3)k_BT/4\pi a^3$, 300 K")
ax.set_xlabel("separation $a$ (nm)")
ax.set_ylabel("attractive pressure (Pa)")
ax.set_title("(d) Casimir pressure in SI units")
ax.legend(fontsize=8)

fig.tight_layout()
fig.savefig(FIG / "casimir_regularisation.png", dpi=150, bbox_inches="tight")
print("figure written:", FIG / "casimir_regularisation.png")
