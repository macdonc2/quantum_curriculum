"""The Dirac spectrum of hydrogen-like atoms, checked three ways, and what it
says about heavy elements.

What it computes
----------------
1. The exact Dirac energy (8.6),
       E = m [1 + (Z alpha)^2 / (n - delta_j)^2]^(-1/2),
   expanded symbolically in Z alpha and compared with the Bohr energy plus the
   fine-structure shift of Module 06, eq. (6.6) (README eq. 8.7).  The
   remainder is of order (Z alpha)^6 m and its coefficient is checked.
2. A direct numerical solution of the radial Dirac equations (8.3) for a
   hydrogen-like ion with Z = 80 by two-sided shooting.  No use is made of the
   analytic formula in the search; the eigenvalues found are then compared
   with (8.6).
3. The 1s state of heavy ions: binding energy, mean radius (the relativistic
   contraction), and the bound-electron g-factor
       g = (2/3) (1 + 2 sqrt(1 - (Z alpha)^2))        (Breit 1928)
   evaluated by quadrature of the radial functions and compared with the
   Penning-trap measurement on hydrogen-like tin, 118Sn49+ (Morgner et al.,
   Nature 622, 53 (2023)): g = 1.910 562 059(1).
4. The K-alpha doublet (2p3/2 -> 1s and 2p1/2 -> 1s) of the elements from Cu to
   U: measured splittings against the lowest-order formula (Z-s)^4 alpha^4 m/32
   and against the exact Dirac difference with the same screening constant.

Measured values used (hard-coded, with sources)
-----------------------------------------------
- K-alpha1 and K-alpha2 photon energies: X-Ray Data Booklet (LBNL), Table 1-2
  (Bearden 1967 values), in eV.
- g(118Sn49+) = 1.910 562 059(1): Morgner et al. 2023.

Units: natural units with energies in eV or in units of the electron mass m;
lengths in units of the reduced Compton wavelength 1/m unless stated.

Expected output: four printed tables, every comparison asserted, and the figure
dirac_hydrogen_heavy_atoms.png.  Run time: a few seconds.
"""

# %%
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import sympy as sp
from scipy import constants as const
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq
from scipy.special import gamma as gamma_fn

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)

ALPHA = const.alpha  # fine-structure constant (dimensionless)
M_EV = const.m_e * const.c**2 / const.e  # electron rest energy m (eV)
COMPTON_FM = const.hbar / (const.m_e * const.c) * 1e15  # reduced Compton wavelength 1/m (fm)
A0_FM = COMPTON_FM / ALPHA  # Bohr radius 1/(alpha m) (fm)
print(f"alpha = 1/{1 / ALPHA:.6f},  m = {M_EV:.3f} eV,  1/m = {COMPTON_FM:.3f} fm,  a_0 = {A0_FM / 1e5:.6f} Angstrom")

# %% [markdown]
# ## 1. The Dirac formula and its expansion


# %%
def kappa_of(l, j):
    """Dirac quantum number: kappa = -(j+1/2) for j = l+1/2, +(j+1/2) for j = l-1/2."""
    return int(round(-(j + 0.5))) if j > l else int(round(j + 0.5))


def dirac_energy(n, j, za):
    """Exact Dirac energy in units of m, including the rest energy; eq. (8.6)."""
    k = j + 0.5
    delta = k - np.sqrt(k**2 - za**2)
    return 1.0 / np.sqrt(1.0 + za**2 / (n - delta) ** 2)


def dirac_binding(n, j, za):
    """E - m in units of m from (8.6), arranged so that nothing is lost to cancellation.

    For hydrogen E/m differs from 1 by 1e-5 and the fine structure is a part in 1e-10 of
    E, so subtracting two values of dirac_energy() in double precision is good only to
    about 1e-16 m = 0.01 MHz.  Here delta_j = (Z alpha)^2 / (k + sqrt(k^2 - (Z alpha)^2))
    and E/m - 1 = -x / (sqrt(1 + x) (1 + sqrt(1 + x))) with x = (Z alpha)^2/(n - delta_j)^2.
    """
    k = j + 0.5
    delta = za**2 / (k + np.sqrt(k**2 - za**2))  # relativistic defect of n (dimensionless)
    x = za**2 / (n - delta) ** 2
    return -x / (np.sqrt(1 + x) * (1 + np.sqrt(1 + x)))


def pauli_energy(n, j, za):
    """Rest energy + Bohr energy + first-order fine structure, in units of m; eq. (8.7)."""
    k = j + 0.5
    return 1.0 - za**2 / (2 * n**2) - za**4 / (2 * n**4) * (n / k - 0.75)


# Symbolic expansion of (8.6) to order (Z alpha)^6.
a_s, n_s, k_s = sp.symbols("a n k", positive=True)
E_sym = 1 / sp.sqrt(1 + a_s**2 / (n_s - k_s + sp.sqrt(k_s**2 - a_s**2)) ** 2)
series = sp.series(E_sym, a_s, 0, 8).removeO()
c2 = sp.simplify(series.coeff(a_s, 2))
c4 = sp.simplify(series.coeff(a_s, 4))
c6 = sp.simplify(series.coeff(a_s, 6))
c4_expected = -(n_s / k_s - sp.Rational(3, 4)) / (2 * n_s**4)
c6_expected = -(
    1 / (8 * k_s**3) + 3 / (8 * n_s * k_s**2) - 3 / (4 * n_s**2 * k_s) + sp.Rational(5, 16) / n_s**3
) / n_s**3
print("\n1. Expansion of the Dirac energy in (Z alpha), with k = j + 1/2")
print("  coefficient of (Z alpha)^2:", c2)
print("  coefficient of (Z alpha)^4:", sp.factor(c4))
print("  coefficient of (Z alpha)^6:", sp.factor(c6))
assert sp.simplify(c2 + 1 / (2 * n_s**2)) == 0
assert sp.simplify(c4 - c4_expected) == 0
assert sp.simplify(c6 - c6_expected) == 0
assert series.coeff(a_s, 1) == 0 and series.coeff(a_s, 3) == 0 and series.coeff(a_s, 5) == 0
print("  -> orders 2 and 4 are the Bohr energy and Module 06 eq. (6.6); order 6 matches (8.7).")

# Numbers for hydrogen, Z = 1.
HZ_PER_EV = const.e / const.h  # frequency per unit energy (Hz/eV)
print("\n  Hydrogen (Z = 1, point nucleus of infinite mass), energies relative to m:")
print(f"  {'level':8s} {'Dirac - m (eV)':>18s} {'Bohr (eV)':>14s} {'fine structure (ueV)':>22s} {'Dirac - Pauli (MHz)':>20s}")
LEVELS = [(1, 0, 0.5, "1S1/2"), (2, 0, 0.5, "2S1/2"), (2, 1, 0.5, "2P1/2"), (2, 1, 1.5, "2P3/2"),
          (3, 0, 0.5, "3S1/2"), (3, 1, 1.5, "3P3/2"), (3, 2, 2.5, "3D5/2")]  # (n, l, j, name)
for n, l, j, name in LEVELS:
    k = j + 0.5
    e_dirac = M_EV * dirac_binding(n, j, ALPHA)  # E - m (eV), free of cancellation error
    e_bohr = -M_EV * ALPHA**2 / (2 * n**2)
    e_fs = -M_EV * ALPHA**4 / (2 * n**4) * (n / k - 0.75)
    resid = e_dirac - e_bohr - e_fs
    resid6 = M_EV * ALPHA**6 * float(c6.subs({n_s: n, k_s: k}))
    print(f"  {name:8s} {e_dirac:18.10f} {e_bohr:14.8f} {e_fs * 1e6:22.4f} {resid * HZ_PER_EV / 1e6:20.4f}")
    assert abs(resid - resid6) < 1e-3 * abs(resid6) + 1e-13

split_n2 = M_EV * (dirac_binding(2, 1.5, ALPHA) - dirac_binding(2, 0.5, ALPHA)) * HZ_PER_EV  # exact Dirac 2P splitting (Hz)
split_lead = M_EV * ALPHA**4 / 32 * HZ_PER_EV  # lowest-order splitting alpha^4 m/32 (Hz)
split_next = 5 * M_EV * ALPHA**6 / 256 * HZ_PER_EV  # next order, from the (Z alpha)^6 term of (8.7) (Hz)
print(f"  2P3/2 - 2P1/2 (Dirac, infinite nuclear mass): {split_n2 / 1e6:.3f} MHz;  alpha^4 m/32 = {split_lead / 1e6:.3f} MHz;"
      f"  + 5 alpha^6 m/256 = {(split_lead + split_next) / 1e6:.3f} MHz")
# the order-6 coefficient of the splitting is c6(n=2, k=2) - c6(n=2, k=1) = 5/256
assert sp.simplify(c6.subs({n_s: 2, k_s: 2}) - c6.subs({n_s: 2, k_s: 1}) - sp.Rational(5, 256)) == 0
assert abs(split_n2 - split_lead - split_next) < 1e-4 * split_next, "exact 2P splitting should be alpha^4 m/32 + 5 alpha^6 m/256 + O(alpha^8)"
assert abs(split_n2 / 1e6 - 10949.648) < 2e-3  # 10 949.648 MHz with CODATA alpha and m (40-digit check)
# 2S1/2 and 2P1/2 share (n, j) and are exactly degenerate in (8.6); the Lamb shift (Module 21) separates them.

# Scaling of the remainder with Z: slope 6 on a log-log plot.
ZS = np.arange(1, 101)  # nuclear charges (dimensionless)
resid_1s = np.array([abs(dirac_energy(1, 0.5, z * ALPHA) - pauli_energy(1, 0.5, z * ALPHA)) for z in ZS])
slope = np.polyfit(np.log(ZS[:10]), np.log(resid_1s[:10]), 1)[0]
print(f"  log-log slope of |Dirac - Pauli| against Z for 1S, Z = 1..10: {slope:.3f} (expect 6)")
assert abs(slope - 6) < 0.02

# %% [markdown]
# ## 2. Numerical solution of the radial Dirac equations, Z = 80
#
# dG/dr = -(kappa/r) G + (E + m - V) F,   dF/dr = (kappa/r) F - (E - m - V) G,
# with V = -Z alpha / r, in units m = 1.  The outward solution starts from the
# power law r^gamma, the inward one from exp(-lambda r).  An eigenvalue is a
# zero of the Wronskian-like mismatch G_out F_in - F_out G_in at the matching
# radius.

# %%
Z_HEAVY = 80  # nuclear charge of the test ion (mercury, hydrogen-like)
ZA = Z_HEAVY * ALPHA  # coupling Z alpha (dimensionless)


def rhs(r, y, energy, kappa, za):
    G, F = y
    V = -za / r
    return [-kappa / r * G + (energy + 1.0 - V) * F, kappa / r * F - (energy - 1.0 - V) * G]


def mismatch(energy, kappa, za, n_guess):
    """G_out F_in - F_out G_in at the matching radius, normalised to be O(1)."""
    gam = np.sqrt(kappa**2 - za**2)  # exponent of the power law at the origin
    lam = np.sqrt(1.0 - energy**2)  # decay constant at large r (units of m)
    r0 = 1e-7 / za  # inner starting radius (units of 1/m)
    r_match = 1.2 * n_guess**2 / za  # near the outer classical turning region
    r_max = (40.0 + 12.0 * n_guess) / lam  # far in the evanescent region
    y0 = [1.0, (gam + kappa) / za]  # leading term of the series: (gamma + kappa) a_0 = Z alpha b_0
    out = solve_ivp(rhs, [r0, r_match], y0, args=(energy, kappa, za), method="DOP853", rtol=1e-11, atol=1e-14)
    yin0 = [1.0, -np.sqrt((1.0 - energy) / (1.0 + energy))]
    inn = solve_ivp(rhs, [r_max, r_match], yin0, args=(energy, kappa, za), method="DOP853", rtol=1e-11, atol=1e-14)
    Go, Fo = out.y[:, -1]
    Gi, Fi = inn.y[:, -1]
    return (Go * Fi - Fo * Gi) / (np.hypot(Go, Fo) * np.hypot(Gi, Fi))


def find_levels(kappa, za, n_max):
    """All bound states with principal quantum number <= n_max for this kappa.

    The search variable is the effective radial quantum number
    nu = Z alpha E / lambda - gamma, which runs over the whole bound spectrum
    as E goes from 0 to m; the scan knows nothing about where the zeros are.
    """
    gam = np.sqrt(kappa**2 - za**2)

    def energy_of(nu):
        return 1.0 / np.sqrt(1.0 + za**2 / (nu + gam) ** 2)

    nus = np.arange(-0.37, n_max - abs(kappa) + 0.5, 0.23)  # scan grid, deliberately incommensurate with integers
    vals = [mismatch(energy_of(v), kappa, za, max(1, int(round(v)) + abs(kappa))) for v in nus]
    roots = []
    for a, b, fa, fb in zip(nus[:-1], nus[1:], vals[:-1], vals[1:]):
        if fa * fb < 0:
            n_guess = max(1, int(round(0.5 * (a + b))) + abs(kappa))
            nu = brentq(lambda v: mismatch(energy_of(v), kappa, za, n_guess), a, b, xtol=1e-12)
            roots.append(energy_of(nu))
    return roots


print(f"\n2. Shooting solution of the radial Dirac equations, Z = {Z_HEAVY}, Z alpha = {ZA:.5f}")
print(f"  {'state':8s} {'kappa':>5s} {'E/m numerical':>16s} {'E/m formula':>16s} {'difference':>12s} {'binding (keV)':>14s}")
SPEC = {-1: "s1/2", 1: "p1/2", -2: "p3/2", 2: "d3/2", -3: "d5/2"}  # kappa -> name
max_err = 0.0
for kappa in (-1, 1, -2, -3):
    j = abs(kappa) - 0.5
    levels = find_levels(kappa, ZA, 3)
    n_first = abs(kappa) if kappa < 0 else abs(kappa) + 1  # n_r = 0 is allowed only for kappa < 0
    assert len(levels) == 3 - n_first + 1, f"wrong number of states for kappa = {kappa}"
    for n, e_num in zip(range(n_first, 4), levels):
        e_ana = dirac_energy(n, j, ZA)
        max_err = max(max_err, abs(e_num - e_ana))
        print(f"  {str(n) + SPEC[kappa]:8s} {kappa:5d} {e_num:16.10f} {e_ana:16.10f} {e_num - e_ana:12.1e} {(1 - e_num) * M_EV / 1e3:14.3f}")
assert max_err < 1e-8, "shooting eigenvalues disagree with the Dirac formula"
print(f"  largest |numerical - formula| = {max_err:.1e} m.  No n_r = 0 state was found for kappa = +1, as section 8 predicts.")

# %% [markdown]
# ## 3. The 1s state of heavy hydrogen-like ions


# %%
def ground_state(za):
    """Normalised radial functions G, F of the 1s1/2 state (kappa = -1), units m = 1.

    G = N r^gamma exp(-Z alpha r),  F = -sqrt((1-gamma)/(1+gamma)) G,  with
    int (G^2 + F^2) dr = 1.
    """
    gam = np.sqrt(1 - za**2)
    norm2 = (2 * za) ** (2 * gam + 1) / gamma_fn(2 * gam + 1) * (1 + gam) / 2  # N^2

    def G(r):
        return np.sqrt(norm2) * r**gam * np.exp(-za * r)

    def F(r):
        return -np.sqrt((1 - gam) / (1 + gam)) * G(r)

    return G, F, gam


print("\n3. Ground state of hydrogen-like ions")
print(f"  {'Z':>3s} {'Z alpha':>8s} {'gamma':>8s} {'B Dirac (keV)':>14s} {'B Schr. (keV)':>14s} {'<r>_D/<r>_S':>12s} {'small-comp. weight':>19s} {'g (Breit)':>10s}")
for Z in (1, 29, 47, 50, 79, 80, 82, 92):
    za = Z * ALPHA
    G, F, gam = ground_state(za)
    upper = 20.0 / za  # upper limit of the radial integrals (units of 1/m)
    norm = quad(lambda r: G(r) ** 2 + F(r) ** 2, 0, upper, epsabs=1e-13, epsrel=1e-12)[0]
    r_mean = quad(lambda r: r * (G(r) ** 2 + F(r) ** 2), 0, upper, epsabs=1e-13, epsrel=1e-12)[0]
    small = quad(lambda r: F(r) ** 2, 0, upper, epsabs=1e-13, epsrel=1e-12)[0]
    g_num = -8.0 / 3.0 * quad(lambda r: r * G(r) * F(r), 0, upper, epsabs=1e-13, epsrel=1e-12)[0]  # eq. (8.9)
    g_breit = 2.0 / 3.0 * (1 + 2 * gam)
    assert abs(norm - 1) < 1e-9
    assert abs(r_mean - (1 + 2 * gam) / (2 * za)) < 1e-8 * r_mean  # <r> = (1 + 2 gamma)/(2 Z alpha m)
    assert abs(small - (1 - gam) / 2) < 1e-9
    assert abs(g_num - g_breit) < 1e-9
    b_dirac = (1 - gam) * M_EV / 1e3
    b_schr = za**2 / 2 * M_EV / 1e3
    print(f"  {Z:3d} {za:8.4f} {gam:8.4f} {b_dirac:14.3f} {b_schr:14.3f} {(1 + 2 * gam) / 3:12.4f} {small:19.4f} {g_breit:10.6f}")

G_SN_MEASURED = 1.910562059  # bound-electron g-factor of 118Sn49+ (Morgner et al. 2023), uncertainty 1 in the last digit
g_sn_dirac = 2.0 / 3.0 * (1 + 2 * np.sqrt(1 - (50 * ALPHA) ** 2))
print(f"\n  118Sn49+: Dirac (Breit) g = {g_sn_dirac:.6f};  measured g = {G_SN_MEASURED:.9f}")
print(f"  measured - Dirac = {G_SN_MEASURED - g_sn_dirac:.6f};  leading free-electron QED term alpha/pi = {ALPHA / np.pi:.6f}")
print(f"  binding correction to g: Dirac g - 2 = {g_sn_dirac - 2:.5f}  (lowest order -(2/3)(Z alpha)^2 = {-2 / 3 * (50 * ALPHA) ** 2:.5f})")
assert abs((G_SN_MEASURED - g_sn_dirac) - ALPHA / np.pi) < 3e-4  # the remainder is QED and nuclear size, of order alpha/pi

# %% [markdown]
# ## 4. The K-alpha doublet from copper to uranium

# %%
# Z: (K-alpha1, K-alpha2) photon energies in eV, X-Ray Data Booklet Table 1-2.
K_ALPHA = {
    29: (8047.78, 8027.83), 32: (9886.42, 9855.32), 35: (11924.2, 11877.6), 38: (14165.0, 14097.9),
    42: (17479.34, 17374.3), 47: (22162.92, 21990.3), 50: (25271.3, 25044.0), 56: (32193.6, 31817.1),
    60: (37361.0, 36847.4), 64: (42996.2, 42308.9), 68: (49127.7, 48221.1), 74: (59318.24, 57981.7),
    79: (68803.7, 66989.5), 82: (74969.4, 72804.2), 86: (83780.0, 81070.0), 90: (93350.0, 89953.0),
    92: (98439.0, 94665.0),
}
SCREEN = 3.5  # screening constant of the 2p doublet (Sommerfeld's value), dimensionless


def doublet_exact(z_eff):
    """E(2p3/2) - E(2p1/2) from (8.6) for effective charge z_eff, in eV."""
    za = z_eff * ALPHA
    return M_EV * (np.sqrt(1 - za**2 / 4) - np.sqrt((1 + np.sqrt(1 - za**2)) / 2))


def doublet_leading(z_eff):
    """Lowest-order fine-structure splitting of n = 2: (Z alpha)^4 m / 32, in eV."""
    return (z_eff * ALPHA) ** 4 * M_EV / 32


print(f"\n4. K-alpha doublet splitting, screening constant {SCREEN}")
print(f"  {'Z':>3s} {'measured (eV)':>14s} {'lowest order':>13s} {'exact Dirac':>12s} {'exact/meas':>11s} {'lowest/meas':>12s}")
z_list = np.array(sorted(K_ALPHA))
meas = np.array([K_ALPHA[z][0] - K_ALPHA[z][1] for z in z_list])
exact = doublet_exact(z_list - SCREEN)
lead = doublet_leading(z_list - SCREEN)
for z, d, le, ex in zip(z_list, meas, lead, exact):
    print(f"  {z:3d} {d:14.1f} {le:13.1f} {ex:12.1f} {ex / d:11.3f} {le / d:12.3f}")
assert np.all(np.abs(exact / meas - 1) < 0.025), "exact Dirac doublet should match within 2.5%"
assert lead[-1] / meas[-1] < 0.8, "the lowest-order formula should fail badly at uranium"
print(f"  exact Dirac with one screening constant: within {100 * np.abs(exact / meas - 1).max():.1f}% from Cu to U.")
print(f"  lowest order at U: {100 * (1 - lead[-1] / meas[-1]):.0f}% too small.")

# %% [markdown]
# ## Figures

# %%
fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.2))

# (a) n = 2 and 3 fine structure of hydrogen, Dirac
ax = axes[0]
for n, x0 in ((2, 0.0), (3, 1.6)):
    e_bohr = -M_EV * ALPHA**2 / (2 * n**2)
    ax.hlines(0.0, x0, x0 + 0.5, color="0.6", lw=1.5)
    ax.text(x0 + 0.25, 0.25, f"Bohr $n={n}$", ha="center", fontsize=8, color="0.4")
    for j in np.arange(0.5, n, 1.0):
        shift = (M_EV * dirac_binding(n, j, ALPHA) - e_bohr) * 1e6  # micro-eV
        ax.hlines(shift, x0 + 0.7, x0 + 1.3, color="C0", lw=2)
        names = [f"{n}{'SPD'[l]}" for l in range(n) if abs(l - j) == 0.5]
        ax.text(x0 + 1.0, shift + 0.6, ", ".join(names) + f"  $j={int(2 * j)}/2$", ha="center", fontsize=7.5)
ax.set_xlim(-0.2, 3.1)
ax.set_xticks([])
ax.set_ylabel(r"$E - E_{\rm Bohr}$ ($\mu$eV)")
ax.set_title("Hydrogen: Dirac fine structure")

# (b) K-alpha doublet
ax = axes[1]
ax.semilogy(z_list, meas, "ko", ms=5, label=r"measured K$\alpha_1$ $-$ K$\alpha_2$")
zz = np.linspace(26, 95, 200)
ax.semilogy(zz, doublet_exact(zz - SCREEN), "C3-", lw=1.6, label=f"exact Dirac, $Z_{{\\rm eff}}=Z-{SCREEN}$")
ax.semilogy(zz, doublet_leading(zz - SCREEN), "C0--", lw=1.4, label=r"lowest order $(Z_{\rm eff}\alpha)^4 m/32$")
ax.set_xlabel("atomic number $Z$")
ax.set_ylabel(r"$2p_{3/2} - 2p_{1/2}$ splitting (eV)")
ax.set_title(r"K$\alpha$ doublet, Cu to U")
ax.legend(frameon=False, fontsize=8)
ax.grid(alpha=0.3, which="both")

# (c) 1s radial density of hydrogen-like mercury, Dirac against Schroedinger
ax = axes[2]
za = 80 * ALPHA
G, F, gam = ground_state(za)
r = np.linspace(1e-4, 8 / za, 600)  # radius (units of 1/m)
r_pm = r * COMPTON_FM / 1e3  # radius (pm)
dens_d = (G(r) ** 2 + F(r) ** 2) / (COMPTON_FM / 1e3)  # Dirac radial density (1/pm)
dens_s = 4 * za**3 * r**2 * np.exp(-2 * za * r) / (COMPTON_FM / 1e3)  # Schroedinger 1s radial density (1/pm)
ax.plot(r_pm, dens_s, "C0--", lw=1.6, label="Schrödinger")
ax.plot(r_pm, dens_d, "C3-", lw=1.6, label="Dirac")
ax.axvline(1.5 / za * COMPTON_FM / 1e3, color="C0", ls=":", lw=1)
ax.axvline((1 + 2 * gam) / (2 * za) * COMPTON_FM / 1e3, color="C3", ls=":", lw=1)
ax.set_xlabel("$r$ (pm)")
ax.set_ylabel(r"radial density (pm$^{-1}$)")
ax.set_title("1s of Hg$^{79+}$: relativistic contraction")
ax.legend(frameon=False, fontsize=8)
fig.savefig(FIG / "dirac_hydrogen_heavy_atoms.png", dpi=150, bbox_inches="tight")
plt.close(fig)

print("\nAll checks passed.")
