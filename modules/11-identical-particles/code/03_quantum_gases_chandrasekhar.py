"""Module 11, script 03: ideal quantum gases -- metals, white dwarfs and Bose-Einstein condensation.

What the script does
--------------------
1. Free Fermi gas at T = 0 for sodium, copper and aluminium: Fermi energy (README eq. 5.4),
   Fermi temperature, degeneracy pressure (eq. 5.6) and the bulk modulus it implies.
2. Finite temperature: solves N = sum f(eps) for the chemical potential and checks the
   Sommerfeld results mu = E_F [1 - (pi^2/12)(T/T_F)^2] and C_V = (pi^2/2) N k_B T/T_F (eq. 5.8).
3. White dwarfs: checks the closed-form pressure of a cold, fully degenerate electron gas of
   arbitrary relativity (eq. 5.9) against its defining integral, its two limits and the
   Gibbs-Duhem relation, then integrates hydrostatic equilibrium (eq. 5.11).  With
   y = sqrt(1 + x^2), x = p_F/(m_e c), the structure equations are
       dy/ds = -u/s^2,     du/ds = s^2 (y^2 - 1)^(3/2),
   in units of length l and mass 4 pi rho_0 l^3 defined in the code.  Checks:
   (a) the mass tends to the Chandrasekhar mass (eq. 5.12) as the central density grows,
   (b) at low density the star is an n = 3/2 polytrope with M R^3 = constant,
   (c) the radius predicted for the measured mass of Sirius B is within 5 % of the measured radius.
4. Ideal Bose gas: critical temperature (eq. 5.14) for liquid 4He density and for a dilute
   87Rb gas; chemical potential, condensate fraction (eq. 5.15) and the heat capacity,
   whose closed form is checked against a numerical derivative of the energy; the
   harmonic-trap integral and critical temperature of Worked Example 4 (eq. W4.1).

Units: SI throughout (scipy.constants), with dimensionless reduced variables where stated.

Expect: every assertion passes; figure figures/quantum_gases.png with three panels.
"""
# %%
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import constants as const
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq
from scipy.special import gamma, zeta

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)

hbar = const.hbar  # J s
kB = const.k  # J/K
me = const.m_e  # kg
mu_atomic = const.atomic_mass  # atomic mass constant m_u (kg)
c = const.c  # m/s
G = const.G  # m^3 kg^-1 s^-2
eV = const.e  # J
M_SUN = 1.98841e30  # solar mass (kg), from GM_sun = 1.3271244e20 m^3/s^2 and CODATA G
R_SUN = 6.957e8  # nominal solar radius (m), IAU 2015

# %% [markdown]
# ## 1. Free Fermi gas at T = 0: three metals

# %%
metals = {  # conduction-electron number density n (m^-3) and measured bulk modulus (GPa)
    "Na": (2.65e28, 6.42),  # values tabulated by Ashcroft and Mermin, tables 1.1 and 2.2
    "Cu": (8.47e28, 134.3),
    "Al": (18.1e28, 76.0),
}
print("1. free-electron metals (T = 0)")
print("   metal   n (m^-3)    k_F (1/A)  E_F (eV)  T_F (K)    v_F (m/s)   P_deg (GPa)  B_free (GPa)  B_meas (GPa)")
results = {}
for name, (n, B_meas) in metals.items():
    kF = (3 * np.pi**2 * n) ** (1 / 3)  # Fermi wavenumber (rad/m)
    EF = hbar**2 * kF**2 / (2 * me)  # Fermi energy (J)
    P = 0.4 * n * EF  # degeneracy pressure (Pa)
    B = 5 * P / 3  # bulk modulus of the free gas, -V dP/dV (Pa)
    # the same pressure from the closed form of eq. (5.6), P = (hbar^2/5m)(3 pi^2)^(2/3) n^(5/3)
    assert abs(P / (hbar**2 / (5 * me) * (3 * np.pi**2) ** (2 / 3) * n ** (5 / 3)) - 1) < 1e-12
    results[name] = EF / eV
    print(f"   {name:5s}   {n:.2e}    {kF * 1e-10:.3f}      {EF / eV:5.2f}    {EF / kB:.2e}   {hbar * kF / me:.2e}    {P / 1e9:6.1f}       {B / 1e9:6.1f}        {B_meas:6.1f}")
assert abs(results["Na"] - 3.24) < 0.02 and abs(results["Cu"] - 7.04) < 0.03 and abs(results["Al"] - 11.7) < 0.1

# %% [markdown]
# ## 2. Finite temperature: the Sommerfeld expansion
#
# Reduced variables: energies in units of E_F, tau = T/T_F.  The density of states per
# particle is (3/2) sqrt(eps), so  1 = int (3/2) sqrt(eps) f(eps) d eps  fixes mu(tau).

# %%
def fermi(eps, mu, tau):
    return 0.5 * (1 - np.tanh((eps - mu) / (2 * tau)))  # 1/(exp((eps-mu)/tau)+1), overflow-safe


def n_of_mu(mu, tau):
    upper = mu + 40 * tau  # beyond this the occupation is below exp(-40)
    return quad(lambda e: 1.5 * np.sqrt(e) * fermi(e, mu, tau), 0, upper, points=[mu], limit=200)[0]


def u_of_tau(tau):
    mu = brentq(lambda m: n_of_mu(m, tau) - 1, 0.5, 1.5, xtol=1e-14)
    upper = mu + 40 * tau
    return quad(lambda e: 1.5 * e**1.5 * fermi(e, mu, tau), 0, upper, points=[mu], limit=200)[0], mu


print("2. Sommerfeld expansion, reduced units")
print("   T/T_F    mu/E_F (numerical)   1 - (pi^2/12) tau^2    C_V/(N k_B) (numerical)   (pi^2/2) tau")
for tau in (0.01, 0.03, 0.05):
    u0, mu0 = u_of_tau(tau)
    d = 0.02 * tau
    cv = (u_of_tau(tau + d)[0] - u_of_tau(tau - d)[0]) / (2 * d)  # heat capacity per particle (k_B)
    mu_s = 1 - np.pi**2 / 12 * tau**2
    cv_s = np.pi**2 / 2 * tau
    print(f"   {tau:.2f}     {mu0:.8f}           {mu_s:.8f}             {cv:.6f}                  {cv_s:.6f}")
    assert abs(mu0 - mu_s) < 2 * tau**4  # next term is -(pi^4/80) tau^4
    assert abs(cv / cv_s - 1) < 0.01  # leading (linear) term alone: 1 % at T = 0.05 T_F
    assert abs(cv - (cv_s - 3 * np.pi**4 / 20 * tau**3)) < 1e-4  # with the next term, -(3 pi^4/20) tau^3
    assert abs(u0 - (0.6 + np.pi**2 / 4 * tau**2)) < 5 * tau**4  # next term is -(3 pi^4/80) tau^4

# electronic heat capacity coefficient gamma = pi^2 k_B^2 N_A / (2 E_F) per mole of electrons
for name, zval, gamma_meas in (("Na", 1, 1.38), ("Cu", 1, 0.695)):
    gam = np.pi**2 * kB * const.R * zval / (2 * results[name] * eV) * 1e3  # mJ mol^-1 K^-2
    print(f"   {name}: free-electron gamma = {gam:.3f} mJ/(mol K^2); measured {gamma_meas} mJ/(mol K^2)")

# %% [markdown]
# ## 3. White dwarfs and the Chandrasekhar mass
#
# Cold degenerate electrons supply the pressure, nuclei supply the mass:
# rho = mu_e m_u n_e with mu_e nucleons per electron.  Hydrostatic equilibrium
# dP/dr = -G m rho/r^2 together with dP = n_e d(mu_chem) (T = 0) gives
#     d/dr [ m_e c^2 sqrt(1 + x^2) ] = -G m mu_e m_u / r^2 ,
# i.e. the electron chemical potential plus the gravitational energy of the nucleons
# that accompany each electron is constant through the star.

# %%
def pressure_closed(x):
    """Pressure of a cold electron gas in units of m_e c^2 / lambda_C^3, closed form of eq. (5.9)."""
    return (x * (2 * x**2 / 3 - 1) * np.sqrt(1 + x**2) + np.arcsinh(x)) / (8 * np.pi**2)


def pressure_quad(x):
    """The same pressure from its definition, P = (1/3) int p v dn, with p in units of m_e c:
    dn = p^2 dp / pi^2 (both spins) and v/c = p / sqrt(1 + p^2)."""
    return quad(lambda p: p**4 / np.sqrt(1 + p**2), 0, x)[0] / (3 * np.pi**2)


for x_ in (0.05, 0.5, 1.0, 2.5, 30.0):  # relativity parameter p_F/(m_e c)
    assert abs(pressure_closed(x_) / pressure_quad(x_) - 1) < 1e-7
    # Gibbs-Duhem at T = 0: dP/dx = n_e d(mu)/dx with n_e = x^3/(3 pi^2), mu = sqrt(1 + x^2)
    dPdx = (pressure_closed(x_ * (1 + 1e-5)) - pressure_closed(x_ * (1 - 1e-5))) / (2e-5 * x_)
    assert abs(dPdx / (x_**3 / (3 * np.pi**2) * x_ / np.sqrt(1 + x_**2)) - 1) < 1e-5
# limits quoted in eq. (5.9): x^5/(15 pi^2) for x << 1 (leading correction -5x^2/14), x^4/(12 pi^2) for x >> 1
assert abs(pressure_quad(0.01) / (0.01**5 / (15 * np.pi**2)) - 1) < 1e-4
assert abs(pressure_quad(300.0) / (300.0**4 / (12 * np.pi**2)) - 1) < 1e-4
lambda_C = hbar / (me * c)  # reduced Compton wavelength of the electron (m)
print("3. cold electron gas of arbitrary relativity")
print(f"   lambda_C = {lambda_C * 1e15:.2f} fm; x = 1 at n_e = {1 / (3 * np.pi**2 * lambda_C**3):.3e} m^-3")
print("   closed-form P(x) of eq. (5.9) agrees with (1/3) int p v dn and with dP = n_e d(mu); both limits checked")


def wd_units(mu_e):
    """Density, length and mass units for the white-dwarf structure equations."""
    rho0 = mu_e * mu_atomic * (me * c / hbar) ** 3 / (3 * np.pi**2)  # mass density at x = 1 (kg/m^3)
    ell = np.sqrt(me * c**2 / (4 * np.pi * G * rho0 * mu_e * mu_atomic))  # length unit (m)
    m0 = 4 * np.pi * rho0 * ell**3  # mass unit (kg)
    return rho0, ell, m0


def white_dwarf(xc):
    """Integrate the structure equations for central x_c; return (s_1, u_1) at the surface."""
    yc = np.sqrt(1 + xc**2)
    s0 = 1e-4 / max(xc, 1.0) ** 1.0 * min(1.0, 1 / np.sqrt(xc))  # small starting radius
    y0 = yc - xc**3 * s0**2 / 6  # series solution near the centre
    u0 = xc**3 * s0**3 / 3

    def rhs(s, w):
        y, u = w
        x2 = max(y * y - 1.0, 0.0)
        return [-u / s**2, s**2 * x2**1.5]

    def surface(s, w):
        return w[0] - 1.0

    surface.terminal = True
    surface.direction = -1
    sol = solve_ivp(rhs, [s0, 1e3], [y0, u0], events=surface, rtol=1e-11, atol=1e-14, method="DOP853")
    assert sol.status == 1, "surface not reached"
    return sol.t_events[0][0], sol.y_events[0][0][1]


def lane_emden(n_poly):
    """Return (xi_1, -xi_1^2 theta'(xi_1)) for the Lane-Emden equation of index n."""

    def rhs(xi, w):
        th, dth = w
        return [dth, -max(th, 0.0) ** n_poly - 2 * dth / xi]

    def zero(xi, w):
        return w[0]

    zero.terminal = True
    zero.direction = -1
    xi0 = 1e-4
    sol = solve_ivp(rhs, [xi0, 50], [1 - xi0**2 / 6, -xi0 / 3], events=zero, rtol=1e-12, atol=1e-14, method="DOP853")
    xi1 = sol.t_events[0][0]
    return xi1, -(xi1**2) * sol.y_events[0][0][1]


xi1_3, w3 = lane_emden(3.0)
xi1_32, w32 = lane_emden(1.5)
print("   Lane-Emden constants")
print(f"   n = 3  : xi_1 = {xi1_3:.5f}, -xi_1^2 theta'(xi_1) = {w3:.5f}   (tabulated 6.89685, 2.01824)")
print(f"   n = 3/2: xi_1 = {xi1_32:.5f}, -xi_1^2 theta'(xi_1) = {w32:.5f}   (tabulated 3.65375, 2.71406)")
assert abs(xi1_3 - 6.89685) < 1e-4 and abs(w3 - 2.01824) < 1e-4
assert abs(xi1_32 - 3.65375) < 1e-4 and abs(w32 - 2.71406) < 1e-4

MU_E = 2.0  # nucleons per electron for 4He, 12C, 16O
rho0, ell, m0 = wd_units(MU_E)
M_ch = m0 * w3  # Chandrasekhar mass (kg)
M_ch_formula = np.sqrt(3 * np.pi) / 2 * w3 * (hbar * c / G) ** 1.5 / (MU_E * mu_atomic) ** 2
assert abs(M_ch / M_ch_formula - 1) < 1e-12
print(f"   units for mu_e = 2: rho_0 = {rho0:.4e} kg/m^3, l = {ell / 1e3:.1f} km, 4 pi rho_0 l^3 = {m0 / M_SUN:.4f} M_sun")
print(f"   Chandrasekhar mass: {M_ch / M_SUN:.4f} M_sun for mu_e = 2;  = {M_ch / M_SUN * 4:.3f}/mu_e^2 M_sun")
print(f"   for 56Fe (mu_e = 56/26): {M_ch / M_SUN * 4 / (56 / 26) ** 2:.3f} M_sun")
assert abs(M_ch / M_SUN - 1.456) < 0.003

xcs = np.logspace(-1.7, 3.0, 120)  # central relativity parameter x_c = p_F/(m_e c)
s1 = np.zeros_like(xcs)
u1 = np.zeros_like(xcs)
for k, xc in enumerate(xcs):
    s1[k], u1[k] = white_dwarf(xc)
mass = m0 * u1 / M_SUN  # stellar mass (M_sun)
radius = ell * s1 / R_SUN  # stellar radius (R_sun)
rho_c = rho0 * xcs**3  # central density (kg/m^3)

# (a) ultra-relativistic limit
print(f"   x_c = {xcs[-1]:.0f}: M = {mass[-1]:.5f} M_sun, M/M_Ch = {mass[-1] / (M_ch / M_SUN):.6f}")
assert np.all(np.diff(mass) > 0) and mass[-1] < M_ch / M_SUN
assert abs(mass[-1] / (M_ch / M_SUN) - 1) < 1e-4
# (b) non-relativistic limit: u s^3 -> w32 xi1^3 / 8
print(f"   x_c = {xcs[0]:.3f}: u_1 s_1^3 = {u1[0] * s1[0] ** 3:.4f};  n = 3/2 polytrope: {w32 * xi1_32**3 / 8:.4f}")
assert abs(u1[0] * s1[0] ** 3 / (w32 * xi1_32**3 / 8) - 1) < 2e-3
# (c) Sirius B (Bond et al. 2017): M = 1.018 +/- 0.011 M_sun, R = 0.008098 +/- 0.000046 R_sun
M_SIRIUS_B, R_SIRIUS_B = 1.018, 0.008098
xc_sb = brentq(lambda x: m0 * white_dwarf(x)[1] / M_SUN - M_SIRIUS_B, 0.5, 20)
R_sb = ell * white_dwarf(xc_sb)[0] / R_SUN
print(f"   Sirius B, M = {M_SIRIUS_B} M_sun: x_c = {xc_sb:.3f}, rho_c = {rho0 * xc_sb**3:.3e} kg/m^3,")
print(f"       model radius {R_sb:.5f} R_sun = {R_sb * R_SUN / 1e3:.0f} km; measured {R_SIRIUS_B:.5f} R_sun ({(R_sb / R_SIRIUS_B - 1) * 100:+.1f} %)")
assert abs(R_sb / R_SIRIUS_B - 1) < 0.05
# non-relativistic estimate of the same radius, for comparison
R_nr = ell * (w32 * xi1_32**3 / 8 / (M_SIRIUS_B * M_SUN / m0)) ** (1 / 3) / R_SUN
print(f"       n = 3/2 (non-relativistic) radius for the same mass: {R_nr:.5f} R_sun")

# %% [markdown]
# ## 4. Ideal Bose gas
#
# Bose functions g_s(z) = sum_k z^k / k^s.  Near z = 1 the series converges slowly, so for
# z = exp(-a) with a < 1 use Robinson's expansion
#   g_s(e^-a) = Gamma(1-s) a^(s-1) + sum_k zeta(s-k) (-a)^k / k!     (non-integer s).

# %%
def bose_g(s, a):
    """Bose function g_s(exp(-a)) for a > 0 and non-integer s."""
    if a < 1.0:
        k = np.arange(0, 30)
        fact = np.cumprod(np.concatenate(([1.0], np.arange(1, 30))))
        return gamma(1 - s) * a ** (s - 1) + np.sum(zeta(s - k) * (-a) ** k / fact)
    k = np.arange(1, 400)
    return np.sum(np.exp(-a * k) / k**s)


# the two branches must agree where they meet
for s_ in (0.5, 1.5, 2.5):
    k = np.arange(1, 400)
    assert abs(bose_g(s_, 0.999999) - np.sum(np.exp(-0.999999 * k) / k**s_)) < 1e-10
Z32, Z52 = zeta(1.5), zeta(2.5)


def bose_state(t):
    """For t = T/T_c return (alpha = -mu/k_B T, condensate fraction, U/(N k_B T_c))."""
    if t <= 1.0:
        return 0.0, 1 - t**1.5, 1.5 * Z52 / Z32 * t**2.5
    target = Z32 / t**1.5
    alpha = brentq(lambda a: bose_g(1.5, a) - target, 1e-12, 50.0, xtol=1e-15)
    return alpha, 0.0, 1.5 * t * bose_g(2.5, alpha) / bose_g(1.5, alpha)


def bose_cv(t):
    """Closed form for C_V/(N k_B)."""
    if t <= 1.0:
        return 3.75 * Z52 / Z32 * t**1.5
    alpha = bose_state(t)[0]
    return 3.75 * bose_g(2.5, alpha) / bose_g(1.5, alpha) - 2.25 * bose_g(1.5, alpha) / bose_g(0.5, alpha)


print("4. ideal Bose gas")
print(f"   zeta(3/2) = {Z32:.5f}, zeta(5/2) = {Z52:.5f};  C_V/(N k_B) at T_c: {3.75 * Z52 / Z32:.4f}")
for t in (0.5, 0.9, 1.2, 2.0, 5.0):
    d = 1e-4
    cv_num = (bose_state(t + d)[2] - bose_state(t - d)[2]) / (2 * d)
    assert abs(cv_num - bose_cv(t)) < 1e-5, (t, cv_num, bose_cv(t))
print("   closed-form heat capacity agrees with dU/dT on both sides of T_c")
assert abs(bose_cv(50.0) - 1.5) < 2e-3  # classical limit 3/2


def bose_tc(n, m):
    """Condensation temperature (K) of a uniform ideal Bose gas of density n (m^-3), mass m (kg)."""
    return 2 * np.pi * hbar**2 / (m * kB) * (n / Z32) ** (2 / 3)


m_he4 = 4.002602 * mu_atomic  # mass of a 4He atom (kg)
m_rb87 = 86.909180 * mu_atomic  # mass of a 87Rb atom (kg)
n_he = 145.0 / m_he4  # number density of liquid 4He at saturated vapour pressure (rho = 145 kg/m^3)
n_rb = 2.5e18  # number density of a dilute alkali gas, 2.5e12 cm^-3 (m^-3)
print(f"   liquid 4He, n = {n_he:.3e} m^-3: ideal-gas T_c = {bose_tc(n_he, m_he4):.2f} K (lambda point 2.17 K)")
print(f"   87Rb, n = {n_rb:.1e} m^-3: T_c = {bose_tc(n_rb, m_rb87) * 1e9:.1f} nK")
# harmonic trap: k_B T_c = hbar omega_bar (N/zeta(3))^(1/3)
N_TRAP = 4.0e4  # atoms
F_BAR = (132.0**2 * 373.0) ** (1 / 3)  # geometric-mean trap frequency (Hz) for 132 Hz radial, 373 Hz axial
Tc_trap = hbar * 2 * np.pi * F_BAR * (N_TRAP / zeta(3.0)) ** (1 / 3) / kB
print(f"   harmonic trap, N = {N_TRAP:.0e}, mean frequency {F_BAR:.1f} Hz: T_c = {Tc_trap * 1e9:.0f} nK")
assert abs(bose_tc(n_he, m_he4) - 3.13) < 0.02
# harmonic-trap integral of eq. (W4.1): int_0^inf (x^2/2)/(e^x - 1) dx = zeta(3)
trap_integral = quad(lambda x: 0.5 * x**2 / np.expm1(x), 0, 60)[0]
assert abs(trap_integral - zeta(3.0)) < 1e-9
assert abs(Tc_trap * 1e9 - 288.1) < 0.5  # value quoted in Worked Example 4 (nK)
# at T_c the uniform-gas criterion n lambda_T^3 = zeta(3/2) must hold identically
lam_he = np.sqrt(2 * np.pi * hbar**2 / (m_he4 * kB * bose_tc(n_he, m_he4)))  # thermal wavelength at T_c (m)
assert abs(n_he * lam_he**3 / Z32 - 1) < 1e-12

# %%
ts = np.concatenate((np.linspace(0.02, 1.0, 60), np.linspace(1.0005, 3.0, 120)))  # T/T_c
cvs = np.array([bose_cv(t) for t in ts])
n0 = np.array([bose_state(t)[1] for t in ts])

fig, ax = plt.subplots(1, 3, figsize=(14, 4.1))
ax[0].plot(mass, radius, label="cold degenerate electrons, $\\mu_e=2$")
mm = np.linspace(0.15, 1.3, 50)
ax[0].plot(mm, ell * (w32 * xi1_32**3 / 8 / (mm * M_SUN / m0)) ** (1 / 3) / R_SUN, "k:", label="non-relativistic, $R\\propto M^{-1/3}$")
ax[0].axvline(M_ch / M_SUN, color="C3", ls="--", lw=1)
ax[0].text(M_ch / M_SUN - 0.02, 0.019, "$M_{\\rm Ch}$", color="C3", ha="right")
stars = {  # dynamical mass (M_sun), radius (R_sun) and their uncertainties
    "Sirius B": (1.018, 0.011, 0.008098, 0.000046),
    "Procyon B": (0.592, 0.006, 0.01232, 0.00032),
    "40 Eri B": (0.573, 0.018, 0.01308, 0.00020),
}
for name, (m_, dm_, r_, dr_) in stars.items():
    ax[0].errorbar(m_, r_, xerr=dm_, yerr=dr_, fmt="o", ms=4, capsize=2, label=name)
ax[0].set_xlim(0, 1.6)
ax[0].set_ylim(0, 0.03)
ax[0].set_xlabel("mass / $M_\\odot$")
ax[0].set_ylabel("radius / $R_\\odot$")
ax[0].set_title("White-dwarf mass-radius relation")
ax[0].legend(fontsize=7.5)

ax[1].semilogx(rho_c, mass)
ax[1].axhline(M_ch / M_SUN, color="C3", ls="--", lw=1)
ax[1].axvline(rho0, color="gray", lw=0.6)
ax[1].text(rho0 * 1.3, 0.1, "$p_F = m_ec$", fontsize=8, color="gray")
ax[1].set_xlabel("central density (kg m$^{-3}$)")
ax[1].set_ylabel("mass / $M_\\odot$")
ax[1].set_title("Approach to the Chandrasekhar mass")

ax[2].plot(ts, cvs, label="$C_V/Nk_B$")
ax[2].plot(ts, n0, label="condensate fraction $N_0/N$")
ax[2].axhline(1.5, color="gray", lw=0.6)
ax[2].set_xlabel("$T/T_c$")
ax[2].set_ylabel("$C_V/Nk_B$;  $N_0/N$  (dimensionless)")
ax[2].set_title("Ideal Bose gas")
ax[2].legend(fontsize=8)
fig.tight_layout()
fig.savefig(FIG / "quantum_gases.png", dpi=150, bbox_inches="tight")
print("figure written:", FIG / "quantum_gases.png")
