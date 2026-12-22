"""
Module 03, script 4: alpha decay as tunnelling. Gamow half-lives against
measured half-lives over 29 decades, and the Geiger-Nuttall law.

What it computes
----------------
For 23 even-even alpha emitters (ground state to ground state, zero orbital
angular momentum) it evaluates the Gamow model

    T_half = ln 2 / (nu * exp(-2 G)),      nu = v / (2 R),

with the barrier exponent of a pure Coulomb barrier outside a nuclear radius
R = r0 (A_d^(1/3) + 4^(1/3)),

    2 G = (2 b / hbar) sqrt(2 mu Q) [ arccos(sqrt(x)) - sqrt(x (1 - x)) ],
    x = R / b,   b = 2 Z_d e^2 / (4 pi eps0 Q)      (outer turning point),

and compares with measured half-lives.  One parameter, r0, is fitted to the
whole data set.

Equations used (README numbering)
---------------------------------
* Gamow exponent for a slowly varying barrier:  eq. (4.7)
* Coulomb-barrier closed form:                  eq. (W3.1) in worked example 3
* Geiger-Nuttall form:                          eq. (W3.2)

Self-checks (asserted)
----------------------
1. the closed-form exponent equals direct numerical quadrature;
2. the two-term expansion that gives the Geiger-Nuttall law reproduces the
   exact exponent to 5 %, and to 1 % with the next term (which is why the
   expansion explains the law but should not be used for half-lives);
3. with a single fitted r0 the model reproduces every half-life to within a
   factor of 30 and has an rms error below 0.6 decades, over a range of
   measured half-lives exceeding 29 decades;
4. the slope of log10(T_half) against Z_d / sqrt(Q) across all 23 nuclides
   is within 15 % of the leading-order prediction 2 pi alpha sqrt(2 mu c^2) / ln 10.

Data: Q-values (MeV) and half-lives from the evaluated nuclear data
(AME2020 / NUBASE2020 as tabulated in standard decay-chain tables); the
U-238 and Th-232 half-lives are the values used in geochronology
(Jaffey et al. 1971; Steiger and Jager 1977).

Run from the repository root:
    .venv/bin/python modules/03-one-dimensional-systems/code/04_gamow_alpha_decay.py
"""

# %%
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import constants as const
from scipy.integrate import quad
from scipy.optimize import minimize_scalar

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)

# %% [markdown]
# ## Constants (nuclear units: MeV, fm, s)

# %%
HBARC = const.hbar * const.c / const.e * 1e9  # hbar c, MeV fm  (197.327)
ALPHA_FS = const.fine_structure  # fine-structure constant, dimensionless
E2 = ALPHA_FS * HBARC  # e^2/(4 pi eps0), MeV fm  (1.43996)
U_MEV = const.physical_constants["atomic mass constant energy equivalent in MeV"][0]  # u c^2, MeV
M_ALPHA = const.physical_constants["alpha particle mass energy equivalent in MeV"][0]  # m_alpha c^2, MeV
C_FM_S = const.c * 1e15  # speed of light, fm/s
YEAR = 365.25 * 86400.0  # Julian year, s
DAY = 86400.0  # s
print(f"hbar c = {HBARC:.3f} MeV fm, e^2/(4 pi eps0) = {E2:.5f} MeV fm, m_alpha c^2 = {M_ALPHA:.3f} MeV")

# %% [markdown]
# ## Data
#
# (label, Z of parent, A of parent, Q_alpha in MeV, measured half-life in s)

# %%
DATA = [
    ("Nd-144", 60, 144, 1.903, 2.29e15 * YEAR),
    ("Po-210", 84, 210, 5.407, 138.376 * DAY),
    ("Po-212", 84, 212, 8.954, 294.4e-9),
    ("Po-214", 84, 214, 7.833, 163.5e-6),
    ("Po-216", 84, 216, 6.906, 0.144),
    ("Po-218", 84, 218, 6.115, 3.097 * 60),
    ("Rn-218", 86, 218, 7.262, 33.75e-3),
    ("Rn-220", 86, 220, 6.405, 55.6),
    ("Rn-222", 86, 222, 5.590, 3.8215 * DAY),
    ("Ra-224", 88, 224, 5.789, 3.632 * DAY),
    ("Ra-226", 88, 226, 4.871, 1600 * YEAR),
    ("Th-228", 90, 228, 5.520, 1.9125 * YEAR),
    ("Th-230", 90, 230, 4.770, 7.54e4 * YEAR),
    ("Th-232", 90, 232, 4.082, 1.40e10 * YEAR),
    ("U-234", 92, 234, 4.858, 2.455e5 * YEAR),
    ("U-236", 92, 236, 4.573, 2.342e7 * YEAR),
    ("U-238", 92, 238, 4.270, 4.468e9 * YEAR),
    ("Pu-238", 94, 238, 5.593, 87.7 * YEAR),
    ("Pu-240", 94, 240, 5.256, 6561 * YEAR),
    ("Pu-242", 94, 242, 4.984, 3.75e5 * YEAR),
    ("Pu-244", 94, 244, 4.666, 8.13e7 * YEAR),
    ("Cm-246", 96, 246, 5.475, 4760 * YEAR),
    ("Cf-250", 98, 250, 6.128, 13.08 * YEAR),
]
label = np.array([d[0] for d in DATA])
Z_p = np.array([d[1] for d in DATA])  # parent proton number
A_p = np.array([d[2] for d in DATA])  # parent mass number
Q = np.array([d[3] for d in DATA])  # decay energy (relative kinetic energy at infinity), MeV
T_meas = np.array([d[4] for d in DATA])  # measured half-life, s
Z_d = Z_p - 2  # daughter proton number
A_d = A_p - 4  # daughter mass number
mu_c2 = M_ALPHA * A_d * U_MEV / (M_ALPHA + A_d * U_MEV)  # reduced mass energy, MeV (daughter mass ~ A_d u)
print(f"{len(DATA)} nuclides; measured half-lives span {np.log10(T_meas.max()/T_meas.min()):.1f} decades")


# %% [markdown]
# ## The model

# %%
def gamow_exponent(Q, Z_d, mu_c2, R):
    """2G for a Coulomb barrier between R and b = 2 Z_d e^2 / Q.  All energies MeV, lengths fm."""
    b = 2 * Z_d * E2 / Q  # outer classical turning point, fm
    x = R / b  # dimensionless
    return 2 * b / HBARC * np.sqrt(2 * mu_c2 * Q) * (np.arccos(np.sqrt(x)) - np.sqrt(x * (1 - x)))


def half_life(Q, Z_d, A_d, mu_c2, r0):
    """Gamow half-life in seconds for radius parameter r0 (fm)."""
    R = r0 * (A_d ** (1 / 3) + 4 ** (1 / 3))  # channel radius, fm
    v = np.sqrt(2 * Q / mu_c2) * C_FM_S  # relative speed outside the barrier, fm/s
    nu = v / (2 * R)  # assault frequency, 1/s
    return np.log(2) / (nu * np.exp(-gamow_exponent(Q, Z_d, mu_c2, R)))


# %% [markdown]
# ## Check 1: closed form against quadrature (U-238)

# %%
iU = int(np.where(label == "U-238")[0][0])
R_U = 1.4 * (A_d[iU] ** (1 / 3) + 4 ** (1 / 3))  # fm, illustrative radius
b_U = 2 * Z_d[iU] * E2 / Q[iU]  # fm
integrand = lambda r: np.sqrt(2 * mu_c2[iU] * (2 * Z_d[iU] * E2 / r - Q[iU])) / HBARC  # kappa(r), 1/fm
twoG_quad = 2 * quad(integrand, R_U, b_U, epsabs=1e-12, epsrel=1e-12)[0]
twoG_formula = gamow_exponent(Q[iU], Z_d[iU], mu_c2[iU], R_U)
print(f"\nU-238 with R = {R_U:.3f} fm, b = {b_U:.2f} fm: 2G = {twoG_formula:.6f} (closed form), {twoG_quad:.6f} (quadrature)")
assert abs(twoG_formula - twoG_quad) < 1e-6

# %% [markdown]
# ## Check 2: the expansion behind the Geiger-Nuttall law
#
# For x = R/b << 1:  arccos(sqrt x) - sqrt(x(1-x)) = pi/2 - 2 sqrt(x) + O(x^(3/2)), so
# 2G ~ 2 pi alpha Z_d sqrt(2 mu c^2 / Q) - 8 sqrt(alpha Z_d mu c^2 R / (hbar c)).

# %%
term1 = 2 * np.pi * ALPHA_FS * Z_d[iU] * np.sqrt(2 * mu_c2[iU] / Q[iU])  # Sommerfeld term 2 pi eta
term2 = 8 * np.sqrt(ALPHA_FS * Z_d[iU] * mu_c2[iU] * R_U / HBARC)  # finite-radius correction
term3 = 2 * b_U / HBARC * np.sqrt(2 * mu_c2[iU] * Q[iU]) * (R_U / b_U) ** 1.5 / 3  # next term, O(x^(3/2))
print(f"  expansion: {term1:.2f} - {term2:.2f} = {term1-term2:.2f}, + next term {term3:.2f} = {term1-term2+term3:.2f}  (exact {twoG_formula:.2f}); x = R/b = {R_U/b_U:.3f}")
assert abs(term1 - term2 - twoG_formula) / twoG_formula < 0.05
assert abs(term1 - term2 + term3 - twoG_formula) / twoG_formula < 0.01

# %% [markdown]
# ## Fit the single parameter r0 and compare

# %%
def rms_log_error(r0):
    return np.sqrt(np.mean(np.log10(half_life(Q, Z_d, A_d, mu_c2, r0) / T_meas) ** 2))


fit = minimize_scalar(rms_log_error, bounds=(1.0, 1.8), method="bounded")
r0_fit = fit.x  # fm
T_calc = half_life(Q, Z_d, A_d, mu_c2, r0_fit)
resid = np.log10(T_calc / T_meas)  # decades
print(f"\nbest-fit r0 = {r0_fit:.3f} fm; rms error = {fit.fun:.2f} decades; worst = {np.max(np.abs(resid)):.2f} decades")
print(f"(for comparison, rms error with r0 = 1.20 fm: {rms_log_error(1.2):.2f} decades)")
print("\n nuclide    Q(MeV)  R(fm)   b(fm)    2G     T_meas (s)   T_Gamow (s)  log10 ratio")
for i in np.argsort(T_meas):
    R_i = r0_fit * (A_d[i] ** (1 / 3) + 4 ** (1 / 3))
    b_i = 2 * Z_d[i] * E2 / Q[i]
    print(
        f" {label[i]:8s}  {Q[i]:6.3f}  {R_i:5.2f}  {b_i:6.2f}  {gamow_exponent(Q[i], Z_d[i], mu_c2[i], R_i):6.2f}"
        f"   {T_meas[i]:10.3e}   {T_calc[i]:10.3e}   {resid[i]:+6.2f}"
    )
assert np.log10(T_meas.max() / T_meas.min()) > 29
assert fit.fun < 0.6
assert np.max(np.abs(resid)) < np.log10(30)

# %% [markdown]
# ## Numbers quoted in the README for U-238 and Th-232

# %%
for name in ("U-238", "Th-232"):
    i = int(np.where(label == name)[0][0])
    R_i = r0_fit * (A_d[i] ** (1 / 3) + 4 ** (1 / 3))
    b_i = 2 * Z_d[i] * E2 / Q[i]
    v_i = np.sqrt(2 * Q[i] / mu_c2[i]) * const.c
    twoG = gamow_exponent(Q[i], Z_d[i], mu_c2[i], R_i)
    V_top = 2 * Z_d[i] * E2 / R_i  # Coulomb barrier height at R, MeV
    print(
        f"\n{name}: mu c^2 = {mu_c2[i]:.1f} MeV, R = {R_i:.2f} fm, b = {b_i:.2f} fm, barrier top = {V_top:.1f} MeV, "
        f"v = {v_i:.3e} m/s, nu = {v_i/(2*R_i*1e-15):.3e} /s"
    )
    print(f"  2G = {twoG:.2f}, P = exp(-2G) = {np.exp(-twoG):.2e}, T_half = {T_calc[i]/YEAR:.3e} yr (measured {T_meas[i]/YEAR:.3e} yr)")
    dQ = 1e-4  # MeV, step for the logarithmic derivative
    dlog = (np.log10(half_life(Q[i] + dQ, Z_d[i], A_d[i], mu_c2[i], r0_fit)) - np.log10(half_life(Q[i] - dQ, Z_d[i], A_d[i], mu_c2[i], r0_fit))) / (2 * dQ)
    T_up = half_life(1.1 * Q[i], Z_d[i], A_d[i], mu_c2[i], r0_fit) * T_meas[i] / T_calc[i]
    print(f"  d log10(T)/dQ = {dlog:.2f} per MeV; a 10 % larger Q would give T_half ~ {T_up/YEAR:.2e} yr")

# heat production from the alpha decays of each chain (alpha Q-values summed along the chain, MeV)
Q_ALPHA_CHAIN = {
    "U-238": 4.270 + 4.858 + 4.770 + 4.871 + 5.590 + 6.115 + 7.833 + 5.407,
    "Th-232": 4.082 + 5.520 + 5.789 + 6.405 + 6.906 + 0.6406 * 8.954 + 0.3594 * 6.207,
}
print()
for name, molar in (("U-238", 238.05), ("Th-232", 232.04)):
    i = int(np.where(label == name)[0][0])
    activity = np.log(2) / T_meas[i] * const.N_A / (molar * 1e-3)  # decays per second per kg
    power = activity * Q_ALPHA_CHAIN[name] * 1e6 * const.e  # W/kg from alpha decays in secular equilibrium
    print(f"{name}: specific activity {activity:.3e} Bq/kg, alpha energy per chain {Q_ALPHA_CHAIN[name]:.2f} MeV, alpha heating {power*1e6:.1f} microW/kg")

# %% [markdown]
# ## Check 4: Geiger-Nuttall slope

# %%
xgn = Z_d / np.sqrt(Q)  # Geiger-Nuttall abscissa, MeV^-1/2
slope, intercept = np.polyfit(xgn, np.log10(T_meas), 1)
slope_theory = 2 * np.pi * ALPHA_FS * np.sqrt(2 * np.mean(mu_c2)) / np.log(10)  # leading-order slope, MeV^1/2
print(f"\nGeiger-Nuttall: log10 T = {slope:.3f} Z_d/sqrt(Q) + ({intercept:.2f}); leading-order slope {slope_theory:.3f}")
assert abs(slope - slope_theory) / slope_theory < 0.15

# %%
fig, ax = plt.subplots(1, 3, figsize=(15, 4.6))
lim = [1e-8, 1e24]
ax[0].loglog(T_meas, T_calc, "o", ms=5)
ax[0].loglog(lim, lim, "k-", lw=0.8)
ax[0].loglog(lim, [10 * l for l in lim], "k:", lw=0.6)
ax[0].loglog(lim, [0.1 * l for l in lim], "k:", lw=0.6)
OFFSETS = {  # label offsets in points, chosen by hand to avoid overlaps
    "Po-212": (6, -10), "Po-210": (6, -12), "Rn-222": (-44, 4), "Ra-226": (6, -10),
    "U-238": (-40, 6), "Th-232": (6, -10), "Nd-144": (-46, -4), "Pu-238": (6, -10),
}
for i in range(len(DATA)):
    if label[i] in OFFSETS:
        ax[0].annotate(label[i], (T_meas[i], T_calc[i]), textcoords="offset points", xytext=OFFSETS[label[i]], fontsize=7)
ax[0].set_xlim(lim)
ax[0].set_ylim(lim)
ax[0].set_xlabel("measured half-life (s)")
ax[0].set_ylabel("Gamow half-life (s)")
ax[0].set_title(f"One parameter: $r_0$ = {r0_fit:.3f} fm (dotted: factor 10)")
heavy = sorted(set(Z_p[Z_p > 80]))  # Nd-144 (a single point far to the right) is left off this panel
for Z, col in zip(heavy, plt.cm.viridis(np.linspace(0, 0.95, len(heavy)))):
    sel = Z_p == Z
    order = np.argsort(Q[sel])
    name = label[sel][0].split("-")[0]
    ax[1].semilogy(1 / np.sqrt(Q[sel][order]), T_meas[sel][order], "o-", color=col, label=f"{name} ($Z$={Z})")
ax[1].set_xlabel(r"$Q^{-1/2}$ (MeV$^{-1/2}$)")
ax[1].set_ylabel("measured half-life (s)")
ax[1].set_title("Geiger-Nuttall lines by element")
ax[1].legend(fontsize=7)
N_p = A_p - Z_p  # parent neutron number
ax[2].axhline(0, color="k", lw=0.8)
ax[2].plot(N_p, resid, "o")
for i in range(len(DATA)):
    if abs(resid[i]) > 0.5 or label[i] in ("U-238", "Th-232", "Po-212"):
        off = (-36, 6) if label[i] == "Th-232" else (5, 5)
        ax[2].annotate(label[i], (N_p[i], resid[i]), textcoords="offset points", xytext=off, fontsize=7)
ax[2].axvline(126, color="0.6", lw=0.8, ls="--")
ax[2].set_xlabel("parent neutron number $N$")
ax[2].set_ylabel(r"$\log_{10}(T_{\rm Gamow}/T_{\rm measured})$")
ax[2].set_title("Residuals: nuclear structure ($N$ = 126 dashed)")
fig.tight_layout()
fig.savefig(FIG / "gamow_half_lives.png", dpi=150, bbox_inches="tight")
plt.close(fig)

print("all checks passed")
