"""Module 21, script 04: bremsstrahlung, pair production, the radiation length, and the physics of
muon radiography of volcanoes and pyramids.

What the script does
--------------------
1. Radiation lengths from Tsai's formula (README eq. 7.3) for elements, water and PDG "standard
   rock" (Z = 11, A = 22), compared with the PDG tabulation and with the compact fit
   X0 = 716.4 A / (Z (Z+1) ln(287/sqrt Z)) g/cm^2.
2. The complete-screening bremsstrahlung and pair-production spectra (README eqs. 7.2, 7.4):
   the energy-weighted bremsstrahlung integral equals 1/X0 and the pair cross section is
   (7/9) A / (N_A X0).
3. Muon energy loss in standard rock: the Bethe formula with the high-energy density-effect
   correction (README eq. 16.1), checked against the PDG minimum ionisation of silicon and water,
   plus a radiative term b E (README eq. 16.2).  The range-energy relation is integrated
   numerically and checked against the closed form for constant a and b (README eq. 16.3).
4. Muography: minimum energy to cross a given opacity, the transmitted vertical flux from
   Gaisser's parametrisation of the sea-level spectrum, and the exposure needed to see a
   void, with the numbers for a 100 m path through limestone (the Khufu geometry) and a 1 km
   path through andesite (a volcano edifice).

Approximations stated plainly: the radiative-loss coefficient b is taken constant,
b = 4e-6 cm^2/g, the round high-energy value for standard rock tabulated by Groom, Mokhov
and Striganov (2001); in reality b rises from ~3e-6 at 10 GeV to ~4e-6 above 1 TeV.  The
density effect uses only its high-energy asymptote.  Gaisser's formula ignores muon decay
and the Earth's curvature and is meant for E > ~100/cos(theta) GeV; below that it overestimates
the flux.  The results are therefore good to tens of per cent, which is the level at which
survey design is done before a detector-specific simulation.

Units: energies in GeV unless stated, column density ("opacity") in g/cm^2 (1 m of water
= 100 g/cm^2), flux in cm^-2 s^-1 sr^-1 inside the code, printed per m^2 and per day.

Expect: all assertions pass; figure figures/muography.png.

Run from the repository root:
  .venv/bin/python modules/21-qed/code/04_radiation_length_and_muography.py
"""
# %%
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import constants as sc
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)

ALPHA = sc.fine_structure  # dimensionless
R_E = sc.physical_constants["classical electron radius"][0] * 1e2  # cm
N_A = sc.N_A  # 1/mol
ME = sc.physical_constants["electron mass energy equivalent in MeV"][0]  # MeV
MMU = sc.physical_constants["muon mass energy equivalent in MeV"][0]  # MeV

# %% [markdown]
# ## 1. Radiation length (Tsai)


# %%
def coulomb_f(Z):
    """Coulomb correction f(Z) to the Born approximation (Davies, Bethe, Maximon)."""
    a2 = (ALPHA * Z) ** 2
    return a2 * (1 / (1 + a2) + 0.20206 - 0.0369 * a2 + 0.0083 * a2**2 - 0.002 * a2**3)


def X0_element(Z, A):
    """Radiation length in g/cm^2 (Tsai 1974, PDG eq. 34.26).  A in g/mol."""
    if Z == 1:
        Lrad, Lprad = 5.31, 6.144
    elif Z == 2:
        Lrad, Lprad = 4.79, 5.621
    elif Z == 3:
        Lrad, Lprad = 4.74, 5.805
    elif Z == 4:
        Lrad, Lprad = 4.71, 5.924
    else:
        Lrad, Lprad = np.log(184.15 * Z ** (-1 / 3)), np.log(1194 * Z ** (-2 / 3))
    inv = 4 * ALPHA * R_E**2 * N_A / A * (Z**2 * (Lrad - coulomb_f(Z)) + Z * Lprad)
    return 1 / inv


def X0_compound(parts):
    """parts: list of (Z, A, mass fraction).  1/X0 = sum w_j / X0_j."""
    return 1 / sum(w / X0_element(Z, A) for Z, A, w in parts)


def X0_fit(Z, A):
    return 716.4 * A / (Z * (Z + 1) * np.log(287 / np.sqrt(Z)))


w_H = 2 * 1.008 / 18.015  # mass fraction of H in water
PDG_X0 = {  # name: (our value, PDG table value in g/cm^2)
    "carbon": (X0_element(6, 12.011), 42.70),
    "oxygen": (X0_element(8, 15.999), 34.24),
    "aluminium": (X0_element(13, 26.982), 24.01),
    "silicon": (X0_element(14, 28.085), 21.82),
    "calcium": (X0_element(20, 40.078), 16.14),
    "iron": (X0_element(26, 55.845), 13.84),
    "lead": (X0_element(82, 207.2), 6.37),
    "water": (X0_compound([(1, 1.008, w_H), (8, 15.999, 1 - w_H)]), 36.08),
    "standard rock": (X0_element(11, 22.0), 26.54),
}
print("radiation lengths [g/cm^2]: Tsai formula, PDG table, compact fit")
for name, (ours, pdg) in PDG_X0.items():
    print(f"   {name:14s} {ours:7.3f}   {pdg:6.2f}   ", end="")
    if name not in ("water",):
        Zs = {"carbon": (6, 12.011), "oxygen": (8, 15.999), "aluminium": (13, 26.982), "silicon": (14, 28.085),
              "calcium": (20, 40.078), "iron": (26, 55.845), "lead": (82, 207.2), "standard rock": (11, 22.0)}[name]
        print(f"{X0_fit(*Zs):6.2f}")
    else:
        print()
    assert abs(ours / pdg - 1) < 0.006, name
X0_ROCK = PDG_X0["standard rock"][0]
RHO_ROCK = 2.65  # g/cm^3, PDG standard rock
print(f"standard rock: X0 = {X0_ROCK:.2f} g/cm^2 = {X0_ROCK/RHO_ROCK:.2f} cm; critical energy ~ 610 MeV/(Z+1.24) = {610/(11+1.24):.1f} MeV")

# %% [markdown]
# ## 2. Complete-screening spectra


# %%
brems_shape = lambda y: 4 / 3 - 4 / 3 * y + y**2  # k dsigma/dk in units of A/(X0 N_A); y = k/E
pair_shape = lambda x: 1 - 4 / 3 * x * (1 - x)  # dsigma/dx in units of A/(X0 N_A); x = E_+/k
I_b = quad(brems_shape, 0, 1)[0]  # energy-weighted bremsstrahlung integral: (1/E) int k dsigma/dk dk
I_p = quad(pair_shape, 0, 1)[0]
print(f"\nint_0^1 (4/3 - 4y/3 + y^2) dy = {I_b:.12f}   (defines X0: dE/dX = -E/X0)")
print(f"int_0^1 (1 - 4x(1-x)/3) dx = {I_p:.12f} = 7/9   (pair mean free path = 9 X0/7)")
assert abs(I_b - 1) < 1e-12 and abs(I_p - 7 / 9) < 1e-12

# %% [markdown]
# ## 3. Muon energy loss


# %%
K_BETHE = 0.307075  # 4 pi N_A r_e^2 m_e c^2, MeV cm^2/mol


def sternheimer_delta(bg, Cbar, x0, x1, a, k, delta0=0.0):
    """Density-effect correction delta(beta gamma), Sternheimer parametrisation (PDG eq. 34.7)."""
    x = np.log10(bg)
    return np.where(
        x >= x1,
        2 * np.log(10) * x - Cbar,
        np.where(x >= x0, 2 * np.log(10) * x - Cbar + a * np.clip(x1 - x, 0, None) ** k, delta0 * 10 ** (2 * (x - x0))),
    )


def bethe(E_GeV, Z_over_A, I_eV, stern, M=MMU):
    """Mean ionisation loss -dE/dX in MeV cm^2/g for a singly charged particle of mass M (MeV).

    E_GeV is the total energy; stern = (Cbar, x0, x1, a, k, delta0) density-effect parameters.
    """
    E = E_GeV * 1e3
    gamma = E / M
    bg2 = gamma**2 - 1
    beta2 = bg2 / gamma**2
    Wmax = 2 * ME * bg2 / (1 + 2 * gamma * ME / M + (ME / M) ** 2)  # maximum energy transfer, MeV
    delta = sternheimer_delta(np.sqrt(bg2), *stern)
    I = I_eV * 1e-6  # mean excitation energy, MeV
    return K_BETHE * Z_over_A / beta2 * (0.5 * np.log(2 * ME * bg2 * Wmax / I**2) - beta2 - delta / 2)


# Sternheimer, Berger and Seltzer (1984) parameters (Cbar, x0, x1, a, k, delta0), as tabulated by the PDG
STERN = {
    "silicon": (4.4351, 0.2014, 2.8715, 0.14921, 3.2546, 0.14),
    "water": (3.5017, 0.2400, 2.8004, 0.09116, 3.4773, 0.0),
    "standard rock": (3.7738, 0.0492, 3.0549, 0.08301, 3.4120, 0.0),
}
# self-consistency of the rock parameters: delta is continuous at x0 when a = (Cbar - 2 ln10 x0)/(x1 - x0)^k
Cb, x0_, x1_, a_, k_, _ = STERN["standard rock"]
assert abs((Cb - 2 * np.log(10) * x0_) / (x1_ - x0_) ** k_ / a_ - 1) < 0.01
# and the asymptote Cbar = 2 ln(I / hbar omega_p) + 1 with hbar omega_p = 28.816 sqrt(rho Z/A) eV
for name, ZA, I_eV, rho in (("silicon", 0.49848, 173.0, 2.33), ("water", 0.55509, 75.0, 1.0), ("standard rock", 0.5, 136.4, 2.65)):
    Cbar_calc = 2 * np.log(I_eV / (28.816 * np.sqrt(rho * ZA))) + 1
    print(f"{name}: Cbar from I and plasma energy = {Cbar_calc:.4f}, tabulated {STERN[name][0]:.4f}")
    assert abs(Cbar_calc - STERN[name][0]) < 0.06

# minimum ionisation checks (PDG: Si 1.664, water 1.992 MeV cm^2/g)
for name, ZA, I_eV, ref in (("silicon", 0.49848, 173.0, 1.664), ("water", 0.55509, 75.0, 1.992)):
    Eg = np.geomspace(0.12, 10, 2000)
    loss = bethe(Eg, ZA, I_eV, STERN[name])
    print(f"{name}: minimum ionisation {loss.min():.3f} MeV cm^2/g at p = {np.sqrt(Eg[loss.argmin()]**2 - (MMU/1e3)**2):.2f} GeV/c (PDG {ref})")
    assert abs(loss.min() / ref - 1) < 0.005

ROCK = dict(Z_over_A=0.5, I_eV=136.4, stern=STERN["standard rock"])  # PDG standard rock
B_RAD = 4.0e-6  # radiative loss coefficient b, cm^2/g (round high-energy value, see docstring)
a_of_E = lambda E: bethe(E, **ROCK) * 1e-3  # GeV cm^2/g
for E in (1.0, 10.0, 100.0, 1000.0):
    print(f"   standard rock, E = {E:6.0f} GeV: a = {a_of_E(E)*1e3:.3f} MeV cm^2/g, b E = {B_RAD*E*1e3:.3f} MeV cm^2/g")
Ec_mu = brentq(lambda E: a_of_E(E) - B_RAD * E, 50, 5000)
print(f"   muon critical energy (a = bE) with this model: {Ec_mu:.0f} GeV (PDG tabulation for standard rock: about 0.7 TeV)")
assert 500 < Ec_mu < 900


def range_numeric(E0, Emin=0.12):
    """Column density X (g/cm^2) to slow a muon from E0 to Emin (GeV) under dE/dX = -(a(E) + bE)."""
    return quad(lambda E: 1 / (a_of_E(E) + B_RAD * E), Emin, E0, limit=200)[0]


# closed form for constant a: R = ln(1 + b E/a)/b
a_const = 2.5e-3  # GeV cm^2/g
sol = solve_ivp(lambda X, E: -(a_const + B_RAD * E), (0, 2e5), [1000.0], rtol=1e-10, atol=1e-12, dense_output=True)
E_after = sol.sol(1e5)[0]
E_closed = (1000.0 + a_const / B_RAD) * np.exp(-B_RAD * 1e5) - a_const / B_RAD
print(f"\nODE check: 1 TeV muon after 1e5 g/cm^2, constant a: numeric {E_after:.4f} GeV, closed form {E_closed:.4f} GeV")
assert abs(E_after - E_closed) < 1e-6

# minimum energy to traverse a column density X: invert the range relation
X_grid = np.geomspace(1e3, 1e6, 60)  # g/cm^2
E_grid = np.geomspace(0.15, 1e5, 4000)  # GeV
R_grid = np.array([range_numeric(E) for E in E_grid[::40]])
Emin_of_X = lambda X: np.exp(np.interp(np.log(X), np.log(R_grid), np.log(E_grid[::40])))

# %% [markdown]
# ## 4. Muography


# %%
def gaisser(E, costh=1.0):
    """Sea-level muon differential flux, cm^-2 s^-1 sr^-1 GeV^-1 (Gaisser; PDG cosmic-ray review)."""
    return 0.14 * E**-2.7 * (1 / (1 + 1.1 * E * costh / 115) + 0.054 / (1 + 1.1 * E * costh / 850))


def integral_flux(Emin, costh=1.0):
    return quad(lambda lnE: gaisser(np.exp(lnE), costh) * np.exp(lnE), np.log(Emin), np.log(1e6), limit=200)[0]


# check the integration against the closed form in the regime E >> 850 GeV, where
# dN/dE -> 0.14 (115/1.1 + 0.054*850/1.1) E^-3.7 and the integral is elementary
c_hi = 0.14 * (115 / 1.1 + 0.054 * 850 / 1.1)  # cm^-2 s^-1 sr^-1 GeV^2.7
for Em in (1e5, 3e5):
    num, ana = integral_flux(Em), c_hi / 2.7 * Em**-2.7 * (1 - (Em / 1e6) ** 2.7)
    print(f"integral flux above {Em:.0e} GeV: quadrature {num:.4e}, asymptotic closed form {ana:.4e}")
    assert abs(num / ana - 1) < 0.02
# Gaisser's formula is not meant for low energies: above 1 GeV it gives ~850 m^-2 s^-1 sr^-1, while
# the measured vertical intensity above 1 GeV/c is ~70 (PDG).  It is used here only for E_min > ~50 GeV.
print(f"(Gaisser above 1 GeV would give {integral_flux(1.0)*1e4:.0f} m^-2 s^-1 sr^-1; measured ~70: outside its range)")

cases = {  # name: (opacity g/cm^2, density g/cm^3, void length along the line of sight cm,
           #        void transverse size cm, distance detector-void cm)
    "Khufu: 100 m of limestone": (100e2 * 2.6, 2.6, 10e2, 5e2, 60e2),
    "volcano: 1 km of andesite": (1000e2 * 2.5, 2.5, 100e2, 100e2, 1000e2),
}
results = {}
for name, (X, rho, L_void, w_void, dist) in cases.items():
    Em = Emin_of_X(X)  # GeV
    Em_closed = (a_of_E(Em) / B_RAD) * (np.exp(B_RAD * X) - 1)  # constant-a estimate, eq. 16.4
    flux = integral_flux(Em)  # cm^-2 s^-1 sr^-1
    flux_void = integral_flux(Emin_of_X(X - rho * L_void))  # the void removes rho*L of opacity
    contrast = flux_void / flux - 1  # fractional excess, dimensionless
    N_needed = (5 / contrast) ** 2  # muons through the rock for a 5 sigma excess: N c / sqrt(N) = 5
    exposure = N_needed / flux  # cm^2 sr s
    omega = (w_void / dist) ** 2  # solid angle subtended by the void, sr
    days_1m2 = exposure / (1e4 * omega) / 86400  # days with a 1 m^2 detector
    results[name] = (X, Em, flux, contrast)
    print(f"{name}: X = {X:.3g} g/cm^2, E_min = {Em:.1f} GeV (constant-a estimate {Em_closed:.1f}),")
    print(f"   transmitted vertical flux {flux*1e4*86400:.3g} m^-2 sr^-1 day^-1; a {L_void/100:.0f} m void raises it by {100*contrast:.1f}%")
    print(f"   5 sigma needs N = {N_needed:.0f} muons = {exposure/1e4:.3g} m^2 sr s; void subtends {omega:.2g} sr"
          f" -> {days_1m2:.2g} days with a 1 m^2 detector (vertical flux; inclined lines of sight are slower)")
assert 40 < results["Khufu: 100 m of limestone"][1] < 80
assert 500 < results["volcano: 1 km of andesite"][1] < 1500

# %% [markdown]
# ## Figure

# %%
fig, axes = plt.subplots(1, 3, figsize=(16, 4.6))
ax = axes[0]
Eg = np.geomspace(0.15, 1e4, 300)
ax.loglog(Eg, a_of_E(Eg) * 1e3, "C0-", label=r"ionisation $a(E)$ (Bethe)")
ax.loglog(Eg, B_RAD * Eg * 1e3, "C3-", label=r"radiative $bE$, $b=4\times10^{-6}$ cm$^2$/g")
ax.loglog(Eg, (a_of_E(Eg) + B_RAD * Eg) * 1e3, "k--", label="total")
ax.axvline(Ec_mu, color="gray", ls=":", lw=0.8)
ax.set_xlabel("muon energy  [GeV]")
ax.set_ylabel(r"$-dE/dX$  [MeV cm$^2$/g]")
ax.set_title("Muon energy loss in standard rock")
ax.legend(fontsize=8)

ax = axes[1]
ax.loglog(X_grid / 100 / RHO_ROCK, [Emin_of_X(X) for X in X_grid], "C3-")
ax.set_xlabel("thickness of standard rock  [m]")
ax.set_ylabel(r"$E_{\min}$  [GeV]")
ax.set_title("Minimum energy to cross the rock")
ax.grid(True, which="both", lw=0.3)

ax = axes[2]
Xf = np.geomspace(1e3, 6e5, 60)
ax.loglog(Xf / 100 / RHO_ROCK, [integral_flux(Emin_of_X(X)) * 1e4 * 86400 for X in Xf], "C3-")
for name, (X, Em, flux, c) in results.items():
    ax.plot(X / 100 / RHO_ROCK, flux * 1e4 * 86400, "ko")
    ax.annotate(name.split(":")[0], (X / 100 / RHO_ROCK, flux * 1e4 * 86400), textcoords="offset points", xytext=(6, 4))
ax.set_xlabel("thickness of standard rock  [m]")
ax.set_ylabel(r"vertical flux  [m$^{-2}$ sr$^{-1}$ day$^{-1}$]")
ax.set_title("Transmitted muon flux (Gaisser spectrum)")
ax.grid(True, which="both", lw=0.3)
fig.tight_layout()
fig.savefig(FIG / "muography.png", dpi=150, bbox_inches="tight")
print(f"\nsaved {FIG / 'muography.png'}")
print("all checks passed")
