"""Einstein and Debye heat capacities compared with tabulated calorimetry.

What this script computes
-------------------------
1. The Einstein function (README eq. 7.4) and the Debye function (eq. 11.4),
   with their limits checked: Dulong-Petit 3 N k_B at high temperature, the
   T^3 law (eq. 11.5) at low temperature, and the first high-temperature
   correction 1 - (theta/T)^2 / 20.
2. Debye temperatures of MgO (periclase), Mg2SiO4 (forsterite) and bcc iron
   computed from seismic velocities and density alone (eq. 11.3).
3. A comparison with the NIST-JANAF thermochemical tables (Chase 1998) for MgO
   and alpha-iron: heat capacity from 100 K upward, the entropy S(298.15 K)
   and the enthalpy increment H(298.15 K) - H(0).
4. The "calorimetric" Debye temperature theta(T) that reproduces the measured
   heat capacity at each temperature. If the Debye model were exact it would be
   constant and equal to the elastic value; it is neither.

Data
----
JANAF values typed in below were read from https://janaf.nist.gov (tables
Mg-008 and Fe-004). Elastic and thermodynamic inputs are representative
ambient-condition values (aggregate velocities as in Bass 1995, AGU Reference
Shelf 2; Grueneisen parameters and bulk moduli as in Anderson 1995) and are
good to roughly a percent, which is all the comparison needs.

What to expect
--------------
All assertions pass; one figure, ../figures/debye_heat_capacity.png.
The elastic Debye temperature of MgO (about 940 K) underestimates its heat
capacity by 43% at 100 K and 13% at 298 K; the measured curve corresponds to
theta of about 765 K over that range, because much of the real vibrational
spectrum lies below where the Debye spectrum puts it. For iron, lattice plus
electronic terms fall 5% short at room temperature and 17% short at 700 K,
where magnetic disorder (Curie point 1043 K) contributes.

Run from the repository root:
  .venv/bin/python modules/04-harmonic-oscillator/code/03_debye_heat_capacity.py
"""

# %%
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import constants as const
from scipy.integrate import quad
from scipy.optimize import brentq

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)

R = const.R  # molar gas constant (J / mol K)
kB = const.k  # Boltzmann constant (J / K)
hbar = const.hbar  # reduced Planck constant (J s)
NA = const.N_A  # Avogadro constant (1 / mol)

# %% [markdown]
# ## 1. Einstein and Debye functions
#
# Both are written per oscillator in units of k_B, so that the molar heat
# capacity of a solid with nu atoms per formula unit is 3 nu R times the function.

# %%


def einstein_cv(x):
    """C_V / k_B of one oscillator; x = hbar omega / k_B T (dimensionless)."""
    x = np.asarray(x, dtype=float)
    return x**2 * np.exp(x) / np.expm1(x) ** 2


def debye_cv(x):
    """Debye heat-capacity function f_D(x) = (3/x^3) int_0^x t^4 e^t/(e^t-1)^2 dt; x = theta_D / T."""
    # e^t/(e^t-1)^2 written as e^{-t}/(1-e^{-t})^2 so that large t cannot overflow
    val = quad(lambda t: t**4 * np.exp(-t) / np.expm1(-t) ** 2, 0.0, x, epsabs=1e-13, epsrel=1e-12,
               limit=200)[0]
    return 3.0 * val / x**3


def debye_energy(x):
    """Thermal energy function D_3(x) = (3/x^3) int_0^x t^3/(e^t-1) dt; U_th = 3 N k_B T D_3."""
    val = quad(lambda t: t**3 * np.exp(-t) / -np.expm1(-t), 0.0, x, epsabs=1e-13, epsrel=1e-12,
               limit=200)[0]
    return 3.0 * val / x**3


def debye_entropy(x):
    """Entropy per oscillator in units of k_B: (4/3) D_3(x) - ln(1 - e^{-x})."""
    return 4.0 / 3.0 * debye_energy(x) - np.log(-np.expm1(-x))


# Limits
assert abs(debye_cv(1e-3) - 1.0) < 1e-6  # Dulong-Petit
assert abs(einstein_cv(1e-3) - 1.0) < 1e-6
x_small = 0.4
assert abs(debye_cv(x_small) - (1 - x_small**2 / 20)) < 2e-4  # first quantum correction
assert abs(einstein_cv(x_small) - (1 - x_small**2 / 12)) < 2e-4
x_big = 40.0
t3 = 4 * np.pi**4 / (5 * x_big**3)  # T^3 law
assert abs(debye_cv(x_big) / t3 - 1) < 1e-6
print("Debye function: f_D -> 1 (x -> 0), 1 - x^2/20 (small x), 4 pi^4 / 5 x^3 (large x): verified")
print(f"   f_D(1) = {debye_cv(1.0):.4f}  (heat capacity is 95% of Dulong-Petit at T = theta_D)")
assert abs(debye_cv(1.0) - 0.9517) < 1e-3
# Thermodynamic consistency: C = dU/dT and S = int C/T dT
x0 = 2.7
h = 1e-4
dU = (debye_energy(x0 / (1 + h)) * (1 + h) - debye_energy(x0 / (1 - h)) * (1 - h)) / (2 * h)
assert abs(dU - debye_cv(x0)) < 1e-6
T_lo, T_hi = 1.0 / 30.0, 1.0 / x0  # temperatures in units of theta_D
S_int = quad(lambda T: debye_cv(1.0 / T) / T, T_lo, T_hi, epsabs=1e-12, epsrel=1e-11)[0]
assert abs(S_int - (debye_entropy(1 / T_hi) - debye_entropy(1 / T_lo))) < 1e-8
print("   C_V = dU/dT and S = int C_V dT/T consistent")

# %% [markdown]
# ## 2. Debye temperatures from seismic velocities
#
# theta_D = (hbar v_D / k_B) (6 pi^2 n)^{1/3},   3 / v_D^3 = 1 / v_P^3 + 2 / v_S^3,
# with n the number density of ATOMS (not formula units).

# %%
minerals = {
    # name: v_P (m/s), v_S (m/s), density (kg/m^3), molar mass (kg/mol), atoms per formula unit,
    #       literature Debye temperature (K)
    "MgO (periclase)": dict(vp=9.71e3, vs=6.05e3, rho=3584.0, M=40.304e-3, nu=2, lit=945.0),
    "Mg2SiO4 (forsterite)": dict(vp=8.59e3, vs=5.02e3, rho=3222.0, M=140.69e-3, nu=7, lit=760.0),
    "Fe (bcc)": dict(vp=5.94e3, vs=3.23e3, rho=7874.0, M=55.845e-3, nu=1, lit=470.0),
}


def debye_temperature(vp, vs, rho, M, nu, **_):
    """Elastic Debye temperature (K), Debye velocity (m/s), atomic number density (1/m^3)."""
    n = nu * NA * rho / M  # atoms per m^3
    v_D = (3.0 / (1.0 / vp**3 + 2.0 / vs**3)) ** (1.0 / 3.0)  # Debye mean velocity (m/s)
    k_D = (6 * np.pi**2 * n) ** (1.0 / 3.0)  # Debye wavenumber (rad/m)
    return hbar * v_D * k_D / kB, v_D, n


print("\nElastic Debye temperatures from v_P, v_S and density:")
theta_el = {}
for name, p in minerals.items():
    th, vD, n = debye_temperature(**p)
    theta_el[name] = th
    f_D = kB * th / const.h  # Debye cutoff frequency (Hz)
    lam_min = 2 * np.pi / (6 * np.pi**2 * n) ** (1 / 3)  # shortest Debye wavelength (m)
    print(f"   {name:22s} v_D = {vD:6.0f} m/s, n = {n:.3e} m^-3, theta_D = {th:5.0f} K"
          f" (literature ~{p['lit']:.0f} K), cutoff {f_D / 1e12:.1f} THz, lambda_min = {lam_min * 1e10:.2f} A")
    assert abs(th / p["lit"] - 1) < 0.03

# %% [markdown]
# ## 3. Comparison with NIST-JANAF tables
#
# C_p in J/(mol K) per mole of formula units. C_p - C_V is the dilation term
# gamma alpha T C_V with alpha = gamma C_V / (K_T V) (Grueneisen), so
# C_p = C_V (1 + gamma^2 C_V T / (K_T V)). For iron add the electronic term
# gamma_el T.

# %%
janaf_MgO = np.array([  # T (K), C_p (J/mol K)
    [100, 7.802], [200, 26.681], [298.15, 37.106], [300, 37.244], [400, 42.561], [500, 45.544],
    [600, 47.430], [700, 48.748], [800, 49.740], [900, 50.539], [1000, 51.208], [1200, 52.325],
    [1500, 53.693], [2000, 55.651]])
janaf_Fe = np.array([  # T (K), C_p (J/mol K); alpha (bcc) iron, Curie point 1043 K
    [100, 12.101], [200, 21.588], [250, 23.742], [298.15, 25.094], [300, 25.140], [350, 26.287],
    [400, 27.386], [450, 28.518], [500, 29.702], [600, 32.049], [700, 34.602]])
S298_MgO, dH298_MgO = 26.924, 5159.0  # JANAF: S(298.15) (J/mol K), H(298.15)-H(0) (J/mol)
S298_Fe, dH298_Fe = 27.321, 4507.0

thermo = {
    # Grueneisen parameter (dimensionless), isothermal bulk modulus (Pa), molar volume (m^3/mol),
    # electronic heat-capacity coefficient (J / mol K^2)
    "MgO (periclase)": dict(gamma=1.54, KT=160e9, V=40.304e-3 / 3584.0, gamma_el=0.0),
    "Fe (bcc)": dict(gamma=1.7, KT=165e9, V=55.845e-3 / 7874.0, gamma_el=4.98e-3),
}


def cp_model(T, theta, nu, gamma, KT, V, gamma_el):
    """Quasi-harmonic Debye-Grueneisen C_p (J/mol K) at temperature T (K)."""
    cv = 3 * nu * R * debye_cv(theta / T)
    return cv * (1 + gamma**2 * cv * T / (KT * V)) + gamma_el * T


def theta_from_cp(T, cp, nu, gamma, KT, V, gamma_el):
    """Debye temperature (K) that reproduces a measured C_p at temperature T; NaN if none exists."""
    g = lambda th: cp_model(T, th, nu, gamma, KT, V, gamma_el) - cp
    if g(1.0) < 0:  # measured C_p exceeds the quasi-harmonic ceiling
        return np.nan
    return brentq(g, 1.0, 5000.0)


print("\nMgO: JANAF C_p against the Debye model with the ELASTIC Debye temperature")
key = "MgO (periclase)"
th_MgO = theta_el[key]
theta_cal_MgO = []
for T, cp in janaf_MgO:
    model = cp_model(T, th_MgO, 2, **thermo[key])
    th_cal = theta_from_cp(T, cp, 2, **thermo[key])
    theta_cal_MgO.append(th_cal)
    print(f"   T = {T:7.2f} K: JANAF {cp:6.3f}, Debye({th_MgO:.0f} K) {model:6.3f} "
          f"({100 * (model / cp - 1):+5.1f}%), calorimetric theta = {th_cal:6.0f} K")
theta_cal_MgO = np.array(theta_cal_MgO)

# The elastic theta_D is the T -> 0 limit; at 100-300 K the model is far too stiff.
i100, i298 = 0, 2
assert cp_model(100.0, th_MgO, 2, **thermo[key]) < 0.65 * janaf_MgO[i100, 1]
assert cp_model(298.15, th_MgO, 2, **thermo[key]) < 0.90 * janaf_MgO[i298, 1]
assert 740 < theta_cal_MgO[i298] < 790
# A single calorimetric theta fitted at 298 K reproduces 100-1000 K to within a few percent.
th_fit = theta_cal_MgO[i298]
resid = [cp_model(T, th_fit, 2, **thermo[key]) / cp - 1 for T, cp in janaf_MgO if T <= 1000]
print(f"   single theta = {th_fit:.0f} K (fitted at 298 K): max |residual| for 100-1000 K ="
      f" {100 * np.max(np.abs(resid)):.1f}%")
assert np.max(np.abs(resid)) < 0.05

# Integral quantities at 298.15 K (harmonic Debye; the dilation term changes them by ~1%)
for label, th in (("elastic", th_MgO), ("calorimetric", th_fit)):
    x = th / 298.15
    S = 6 * R * debye_entropy(x)
    dH = 6 * R * 298.15 * debye_energy(x)
    print(f"   {label:12s} theta = {th:4.0f} K: S(298) = {S:6.2f} J/mol K (JANAF {S298_MgO}),"
          f" H(298)-H(0) = {dH / 1e3:5.3f} kJ/mol (JANAF {dH298_MgO / 1e3})")
S_cal = 6 * R * debye_entropy(th_fit / 298.15)
assert abs(S_cal / S298_MgO - 1) < 0.05

# Low-temperature T^3 law for MgO with the elastic Debye temperature
c10 = 6 * R * debye_cv(th_MgO / 10.0)
c10_t3 = 6 * R * 4 * np.pi**4 / 5 * (10.0 / th_MgO) ** 3
assert abs(c10 / c10_t3 - 1) < 1e-3
print(f"   T = 10 K: C_V = {c10 * 1e3:.2f} mJ/mol K, T^3 law {c10_t3 * 1e3:.2f} mJ/mol K"
      f"  ({c10 / (6 * R):.1e} of Dulong-Petit)")

# Einstein model fitted at 298 K
cv298 = brentq(lambda c: c * (1 + thermo[key]["gamma"] ** 2 * c * 298.15 /
                              (thermo[key]["KT"] * thermo[key]["V"])) - janaf_MgO[i298, 1], 1, 60)
theta_E = brentq(lambda th: 6 * R * einstein_cv(th / 298.15) - cv298, 50, 3000)
print(f"   C_V(298 K) = {cv298:.2f} J/mol K = {cv298 / (6 * R):.3f} of Dulong-Petit;"
      f" Einstein temperature fitted there: {theta_E:.0f} K")
ein100 = 6 * R * einstein_cv(theta_E / 100.0)
deb100 = 6 * R * debye_cv(th_fit / 100.0)
print(f"   at 100 K: Einstein {ein100:.2f}, Debye {deb100:.2f}, JANAF {janaf_MgO[i100, 1]:.2f} J/mol K")
assert abs(deb100 - janaf_MgO[i100, 1]) < abs(ein100 - janaf_MgO[i100, 1])

print("\nalpha-Fe: JANAF C_p against Debye(elastic) + dilation + electronic term")
key = "Fe (bcc)"
th_Fe = theta_el[key]
theta_cal_Fe = []
for T, cp in janaf_Fe:
    model = cp_model(T, th_Fe, 1, **thermo[key])
    th_cal = theta_from_cp(T, cp, 1, **thermo[key])
    theta_cal_Fe.append(th_cal)
    print(f"   T = {T:7.2f} K: JANAF {cp:6.3f}, model {model:6.3f} ({100 * (model / cp - 1):+5.1f}%)")
theta_cal_Fe = np.array(theta_cal_Fe)
# Within 6% from 200 to 400 K; the shortfall then grows towards the Curie point (magnetic
# disorder), and at 100 K the real spectrum is again softer than the elastic Debye one.
for T, cp in janaf_Fe:
    if 200 <= T <= 400:
        assert abs(cp_model(T, th_Fe, 1, **thermo[key]) / cp - 1) < 0.06
assert cp_model(700.0, th_Fe, 1, **thermo[key]) < 0.90 * janaf_Fe[-1, 1]
assert janaf_Fe[-1, 1] > 3 * R  # measured C_p exceeds Dulong-Petit by 39% at 700 K
S_Fe = 3 * R * debye_entropy(th_Fe / 298.15) + thermo[key]["gamma_el"] * 298.15
print(f"   S(298): Debye + electronic = {S_Fe:.2f} J/mol K, JANAF {S298_Fe}"
      f" ({100 * (S_Fe / S298_Fe - 1):+.1f}%; entropy weights the low-frequency modes most)")
assert abs(S_Fe / S298_Fe - 1) < 0.10
print(f"   calorimetric theta at 100 K: {theta_cal_Fe[0]:.0f} K (elastic {th_Fe:.0f} K)")

# %%
fig, axes = plt.subplots(1, 3, figsize=(15, 4.3))
T_plot = np.linspace(5, 2000, 400)  # temperature (K)

ax = axes[0]
key = "MgO (periclase)"
ax.plot(janaf_MgO[:, 0], janaf_MgO[:, 1], "ko", ms=5, label="NIST-JANAF $C_p$")
ax.plot(T_plot, [cp_model(T, th_MgO, 2, **thermo[key]) for T in T_plot], "C0-",
        label=rf"Debye, elastic $\theta_D$ = {th_MgO:.0f} K")
ax.plot(T_plot, [cp_model(T, th_fit, 2, **thermo[key]) for T in T_plot], "C3-",
        label=rf"Debye, $\theta_D$ = {th_fit:.0f} K")
ax.plot(T_plot, [6 * R * debye_cv(th_fit / T) for T in T_plot], "C3:", lw=1,
        label=r"same, $C_V$ only (no dilation term)")
ax.plot(T_plot, 6 * R * einstein_cv(theta_E / T_plot), "C2--", lw=1.2,
        label=rf"Einstein, $\theta_E$ = {theta_E:.0f} K")
ax.axhline(6 * R, color="0.5", lw=0.8)
ax.text(1500, 6 * R - 2.3, r"$6R$ (Dulong–Petit)", fontsize=8, color="0.3")
ax.set_xlabel("T (K)")
ax.set_ylabel(r"heat capacity (J mol$^{-1}$ K$^{-1}$)")
ax.set_title("MgO (periclase)")
ax.legend(fontsize=7.5, loc="lower right")

ax = axes[1]
key = "Fe (bcc)"
Tp = np.linspace(5, 750, 300)
ax.plot(janaf_Fe[:, 0], janaf_Fe[:, 1], "ko", ms=5, label="NIST-JANAF $C_p$")
ax.plot(Tp, [3 * R * debye_cv(th_Fe / T) for T in Tp], "C0:", label=rf"Debye $C_V$, $\theta_D$ = {th_Fe:.0f} K")
ax.plot(Tp, [cp_model(T, th_Fe, 1, **thermo[key]) for T in Tp], "C0-",
        label="+ dilation + electronic $\\gamma_{el}T$")
ax.axhline(3 * R, color="0.5", lw=0.8)
ax.text(40, 3 * R + 0.4, r"$3R$", fontsize=8, color="0.3")
ax.set_xlabel("T (K)")
ax.set_ylabel(r"heat capacity (J mol$^{-1}$ K$^{-1}$)")
ax.set_title(r"$\alpha$-Fe: lattice and electrons fall short")
ax.legend(fontsize=7.5, loc="lower right")

ax = axes[2]
# Shown only where the lattice term dominates the measurement: above ~1000 K (MgO) the heat
# capacity is within 2% of its ceiling and theta is ill-determined; above ~300 K (Fe) the
# magnetic contribution makes the inversion meaningless.
sel = janaf_MgO[:, 0] <= 1000
ax.plot(janaf_MgO[sel, 0], theta_cal_MgO[sel], "C3o-", label="MgO, from JANAF $C_p$")
ax.axhline(th_MgO, color="C3", ls="--", lw=1, label=rf"MgO elastic ($T\to0$) value, {th_MgO:.0f} K")
sel = janaf_Fe[:, 0] <= 300
ax.plot(janaf_Fe[sel, 0], theta_cal_Fe[sel], "C0s-", label=r"$\alpha$-Fe, from JANAF $C_p$")
ax.axhline(th_Fe, color="C0", ls="--", lw=1, label=rf"Fe elastic value, {th_Fe:.0f} K")
ax.set_xscale("log")
ax.set_xlim(80, 1300)
ax.set_ylim(0, 1100)
ax.set_xlabel("T (K)")
ax.set_ylabel(r"calorimetric $\theta_D(T)$ (K)")
ax.set_title("Debye temperature needed to fit each datum")
ax.legend(fontsize=7.5, loc="lower right")
fig.tight_layout()
fig.savefig(FIG / "debye_heat_capacity.png", dpi=150, bbox_inches="tight")
plt.close(fig)

print("\nAll checks passed.")
