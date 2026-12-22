# %% [markdown]
# # Matter-wave scales, the COW gravity phase, and symbolic checks
#
# Module 01, script 4. Computes every matter-wave number quoted in the README
# from CODATA constants, evaluates the Colella-Overhauser-Werner phase, and
# verifies the module's closed-form results symbolically.

# %%
"""
Matter-wave scales and the Colella-Overhauser-Werner (COW) experiment.

What it computes
----------------
1. de Broglie wavelengths lambda = h/p (README eq. 2.1, with the relativistic
   momentum of eq. 2.3 for electrons) for the experiments discussed in the
   module, the Davisson-Germer surface-grating check (worked example 1) and
   the electron-microscope numbers of worked example 5.
2. Compton shifts (README eq. 1.8) for Mo K-alpha X-rays (worked example 2).
3. The gravitational phase of a neutron interferometer,
       Delta Phi = q sin(phi),  q = 2 pi lambda m_n^2 g A / h^2   (README eq. W4.2),
   both from that first-order formula and from the exact wavenumber
   k(z) = sqrt(2 m (E - m g z))/hbar, and a simulated tilt scan.
4. Wave-packet spreading times t_s = 2 m sigma0^2 / hbar (README eq. 9.5)
   and the widths of worked example 3.
5. Symbolic verification (sympy) that the Gaussian packet (9.3) and the free
   propagator (8.2) satisfy the Schrodinger equation, that the propagator
   carries the Gaussian at t = 0 into the Gaussian at time t (by quadrature),
   and that the packet's density and current satisfy the continuity
   equation (6.3).
6. The energy-domain (retarded) Green's function of the free particle,
   README eq. (8.8): the momentum integral of 1/(E + i eps - p^2/2m) is
   evaluated numerically at complex energy and compared with
   m exp(i k |x - x'|) / (i hbar^2 k); the Helmholtz equation and the unit
   jump in slope at the source are checked symbolically.

The matter-wave, Compton, COW, spreading and microscope numbers quoted in the
README (sections 1.3, 2, worked examples 1 to 5) are asserted here against the
values quoted. The tilt-scan panel of the figure is simulated, not data.
"""
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import sympy as sp
from scipy import constants as C
from scipy.integrate import quad

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)

h, hbar, c = C.h, C.hbar, C.c  # J s, J s, m/s
m_e, m_n = C.m_e, C.m_n  # electron and neutron masses, kg
u = C.atomic_mass  # 1 Da in kg
eV = C.e  # 1 eV in J
g = 9.800  # local gravitational acceleration at Columbia, Missouri (COW experiment), m/s^2


def lam_electron(E_eV):
    """Electron de Broglie wavelength (m) for kinetic energy E_eV (eV), relativistic."""
    E = E_eV * eV
    return h / np.sqrt(2 * m_e * E * (1 + E / (2 * m_e * c**2)))


def lam_mv(mass_kg, v):
    """Non-relativistic de Broglie wavelength (m) for mass (kg) and speed (m/s)."""
    return h / (mass_kg * v)


# %% [markdown]
# ## 1. de Broglie wavelengths of the experiments in this module

# %%
rows = [
    # label, mass (kg), wavelength (m), note
    ("Davisson-Germer 1927, e- 54 eV", m_e, lam_electron(54), "Ni surface rows 2.15 A"),
    ("Bach et al. 2013, e- 600 eV", m_e, lam_electron(600), "slits 272 nm apart"),
    ("Tonomura et al. 1989, e- 50 keV", m_e, lam_electron(50e3), "electron biprism"),
    ("TEM, e- 300 keV", m_e, lam_electron(300e3), "atomic-resolution imaging"),
    ("thermal neutron, 25 meV", m_n, h / np.sqrt(2 * m_n * 0.025 * eV), "reactor moderator at 290 K"),
    ("COW 1975, neutron 1.445 A", m_n, 1.445e-10, "Si perfect-crystal interferometer"),
    ("C60 at 220 m/s (Arndt 1999)", 720.6 * u, lam_mv(720.6 * u, 220.0), "100 nm grating"),
    ("25 kDa oligoporphyrin (Fein 2019)", 25000 * u, 53e-15, "wavelength as published"),
    ("170 kDa Na cluster at 160 m/s (2026)", 170000 * u, lam_mv(170000 * u, 160.0), "published range 10-22 fm"),
]
print("--- de Broglie wavelengths ---")
print(f"{'system':40s} {'mass (kg)':>11s} {'lambda (m)':>12s} {'speed (m/s)':>12s}")
for lab, mass, lam, note in rows:
    if mass == m_e:
        speed = c * np.sqrt(1 - 1 / (1 + (h / lam) ** 2 / (m_e * c) ** 2))  # v = pc^2/E
    else:
        speed = h / (mass * lam)
    print(f"{lab:40s} {mass:11.3e} {lam:12.4e} {speed:12.4e}   {note}")

# asserts on the values quoted in the README
assert abs(lam_electron(54) * 1e10 - 1.669) < 5e-4
assert abs(lam_electron(600) * 1e12 - 50.05) < 5e-3
assert abs(lam_electron(300e3) * 1e12 - 1.969) < 5e-4
assert abs(lam_electron(100e3) * 1e12 - 3.701) < 5e-4
assert abs(h / np.sqrt(2 * m_e * eV) * 1e9 - 1.2264) < 5e-5  # nm sqrt(V)
assert abs(h / np.sqrt(2 * m_n * 0.025 * eV) * 1e10 - 1.809) < 5e-4
assert abs(lam_mv(720.6 * u, 220.0) * 1e12 - 2.52) < 5e-3
assert 10e-15 < lam_mv(170000 * u, 160.0) < 22e-15
assert abs(m_e * c**2 / eV / 1e3 - 511.0) < 0.05  # electron rest energy, keV
assert abs(m_e * c**2 / h / 1.24e20 - 1) < 5e-3  # rest-energy "carrier" frequency of section 3.3, Hz
# non-relativistic formula (2.2) against the relativistic (2.3): 5 % too long at 100 kV, 14 % at 300 kV
lam_nr = lambda E_eV: h / np.sqrt(2 * m_e * E_eV * eV)  # m
assert abs(lam_nr(300e3) * 1e12 - 2.239) < 5e-4
assert abs(lam_nr(100e3) / lam_electron(100e3) - 1.048) < 1e-3 and abs(lam_nr(300e3) / lam_electron(300e3) - 1.137) < 1e-3

# Worked example 5: Scherzer optimum aperture and point resolution of a 300 kV microscope
C_s = 1e-3  # spherical aberration coefficient, m
lam_300 = lam_electron(300e3)  # m
alpha_opt = 1.41 * (lam_300 / C_s) ** 0.25  # optimum aperture semi-angle, rad
d_scherzer = 0.66 * C_s**0.25 * lam_300**0.75  # Scherzer point resolution, m
print(f"\nTEM 300 kV, C_s = 1 mm: optimum semi-angle {alpha_opt * 1e3:.1f} mrad, "
      f"Scherzer resolution {d_scherzer * 1e9:.3f} nm = {d_scherzer / lam_300:.0f} wavelengths")
assert abs(alpha_opt * 1e3 - 9.4) < 0.05 and abs(d_scherzer * 1e9 - 0.195) < 5e-4

# Davisson-Germer: first-order surface-grating condition d sin(theta) = lambda
d_Ni = 2.15e-10  # spacing of atomic rows on the Ni(111) face, m
theta_DG = np.radians(50.0)  # angle of the 54 eV peak
lam_bragg = d_Ni * np.sin(theta_DG)
print(f"\nDavisson-Germer: d sin(theta) = {lam_bragg * 1e10:.3f} A, h/p = {lam_electron(54) * 1e10:.3f} A, "
      f"difference {100 * (lam_electron(54) / lam_bragg - 1):.1f} %")
assert abs(lam_electron(54) / lam_bragg - 1) < 0.02
assert abs(np.degrees(np.arcsin(lam_electron(54) / d_Ni)) - 50.9) < 0.05  # predicted peak angle, degrees
assert abs(lam_bragg * 1e9 - 0.165) < 5e-4  # wavelength implied by the observed 50 degrees, nm

# %% [markdown]
# ## 2. Compton scattering of Mo K-alpha X-rays

# %%
lam_C = h / (m_e * c)  # Compton wavelength of the electron, m
lam_Mo = 0.07107e-9  # Mo K-alpha (intensity-weighted mean of K-alpha1,2), m
print("\n--- Compton scattering, Mo K-alpha 71.07 pm (17.45 keV) ---")
print(f"Compton wavelength h/(m_e c) = {lam_C * 1e12:.4f} pm")
compton = {}  # scattering angle (deg) -> (shift in pm, scattered wavelength in pm, recoil energy in eV)
for th in (45, 90, 135, 180):
    dlam = lam_C * (1 - np.cos(np.radians(th)))  # wavelength shift, m
    T_e = h * c / lam_Mo - h * c / (lam_Mo + dlam)  # electron recoil energy, J
    compton[th] = (dlam * 1e12, (lam_Mo + dlam) * 1e12, T_e / eV)
    print(f"theta = {th:3d} deg: shift {dlam * 1e12:.3f} pm, scattered {((lam_Mo + dlam) * 1e12):.2f} pm, "
          f"recoil energy {T_e / eV:.0f} eV")
    # independent check: solve energy and momentum conservation for the photon momentum p' directly
    p_in = h / lam_Mo  # incident photon momentum, kg m/s
    f_cons = lambda pp: (p_in * c + m_e * c**2 - pp * c) ** 2 - (
        (p_in**2 + pp**2 - 2 * p_in * pp * np.cos(np.radians(th))) * c**2 + m_e**2 * c**4)
    lo, hi = 0.5 * p_in, p_in  # bracket for the scattered photon momentum
    for _ in range(200):  # bisection (f_cons changes sign once in the bracket)
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if f_cons(lo) * f_cons(mid) > 0 else (lo, mid)
    assert abs(h / lo - (lam_Mo + dlam)) < 1e-9 * lam_Mo, "eq. (1.8) follows from the conservation laws"
assert abs(lam_C * 1e12 - 2.4263) < 5e-5
assert abs(h * c / lam_Mo / eV / 1e3 - 17.45) < 5e-3  # photon energy, keV
# worked example 2
assert abs(compton[90][0] - 2.426) < 5e-4 and abs(compton[135][0] - 4.142) < 5e-4
assert abs(compton[90][1] - 73.50) < 5e-3 and abs(compton[135][1] - 75.21) < 5e-3
assert abs(compton[90][2] - 576) < 0.5 and abs(compton[135][2] - 961) < 0.5

# %% [markdown]
# ## 3. The COW gravitational phase

# %%
lam_n = 1.445e-10  # neutron wavelength, m
A_cow = 10.52e-4  # area enclosed by the two beam paths, m^2
q_cow = 2 * np.pi * lam_n * m_n**2 * g * A_cow / h**2  # rad
v_n = h / (m_n * lam_n)  # neutron speed, m/s
E_n = 0.5 * m_n * v_n**2  # kinetic energy, J

# Exact phase for an illustrative split of the area into a horizontal segment of
# length L_seg and a perpendicular separation H of the two horizontal segments.
L_seg = 3.5e-2  # m
H = A_cow / L_seg  # m
k_n = 2 * np.pi / lam_n  # rad/m
phi_tilt = np.radians(np.linspace(-40, 40, 401))  # tilt of the interferometer about the incident beam
k_upper = np.sqrt(k_n**2 - 2 * m_n**2 * g * H * np.sin(phi_tilt) / hbar**2)  # exact, energy conservation
dphi_exact = (k_n - k_upper) * L_seg
dphi_first = q_cow * np.sin(phi_tilt)
rel = np.max(np.abs(dphi_exact - dphi_first)) / q_cow

print("\n--- Colella-Overhauser-Werner ---")
print(f"neutron speed {v_n:.1f} m/s, kinetic energy {E_n / eV * 1e3:.2f} meV")
print(f"gravitational potential difference m g H = {m_n * g * H / eV * 1e9:.2f} neV for H = {H * 1e2:.2f} cm")
print(f"q = 2 pi lambda m^2 g A / h^2 = {q_cow:.2f} rad = {q_cow / (2 * np.pi):.2f} fringes for a 90 degree tilt")
print(f"first-order formula vs exact k(z): max difference {rel:.1e} of q   (order m g H / 4E = "
      f"{m_n * g * H / (4 * E_n):.1e})")
print(f"transit time of the horizontal segment: {L_seg / v_n * 1e6:.1f} us; "
      f"classical free fall in that time: {0.5 * g * (L_seg / v_n) ** 2 * 1e9:.2f} nm")
Omega_E = 7.292115e-5  # Earth's rotation rate, rad/s
print(f"Sagnac phase 2 m Omega A / hbar for A normal parallel to Earth's axis: {2 * m_n * Omega_E * A_cow / hbar:.2f} rad")
assert abs(q_cow - 59.8) < 0.05, "theoretical q for the 1975 geometry (59.8 rad in Rauch and Werner's tabulation)"
assert abs(q_cow - m_n * g * A_cow / (hbar * v_n)) < 1e-9 * q_cow, "the two forms of eq. (W4.2) agree"
assert rel < 1e-6
# numbers quoted in worked example 4
assert abs(v_n - 2738) < 1 and abs(E_n / eV * 1e3 - 39.2) < 0.1
assert abs(m_n * g * H / eV * 1e9 - 3.1) < 0.1 and abs(H * 1e2 - 3.0) < 0.05
assert abs(q_cow / (2 * np.pi) - 9.5) < 0.05
assert abs(L_seg / v_n * 1e6 - 12.8) < 0.1 and abs(0.5 * g * (L_seg / v_n) ** 2 * 1e9 - 0.8) < 0.05
assert 1.0 < 2 * m_n * Omega_E * 10e-4 / hbar < 3.0  # Sagnac phase "of order a radian" for a 10 cm^2 loop

# %% [markdown]
# ## 4. Spreading times of Gaussian packets

# %%
print("\n--- spreading time t_s = 2 m sigma0^2 / hbar, and width after 1 s ---")
cases = [
    ("electron, sigma0 = 0.1 nm", m_e, 1e-10),
    ("electron, sigma0 = 1 um", m_e, 1e-6),
    ("neutron, sigma0 = 1 um", m_n, 1e-6),
    ("C60, sigma0 = 100 nm", 720.6 * u, 1e-7),
    ("170 kDa cluster, sigma0 = 100 nm", 170000 * u, 1e-7),
    ("1 pg grain, sigma0 = 1 nm", 1e-15, 1e-9),
    ("1 g marble, sigma0 = 1 um", 1e-3, 1e-6),
]
for lab, mass, s0 in cases:
    ts = 2 * mass * s0**2 / hbar  # spreading time, s
    print(f"{lab:34s} t_s = {ts:10.3e} s   sigma(1 s) = {s0 * np.sqrt(1 + (1 / ts) ** 2):10.3e} m")
assert abs(2 * m_e * 1e-20 / hbar / 1.728e-16 - 1) < 1e-3


def t_spread(mass, s0):
    """Spreading time t_s = 2 m sigma0^2 / hbar (s), README eq. (9.5)."""
    return 2 * mass * s0**2 / hbar


def width(mass, s0, t):
    """sigma(t) of README eq. (9.4), m."""
    return s0 * np.sqrt(1 + (t / t_spread(mass, s0)) ** 2)


# the table of worked example 3 (value, quoted value, relative tolerance)
table = [
    (t_spread(m_e, 1e-10), 1.7e-16, 0.03), (width(m_e, 1e-10, 1e-9), 0.58e-3, 0.01),
    (hbar / (2 * m_e * 1e-10), 580e3, 0.01),  # asymptotic spreading speed, m/s
    (t_spread(m_n, 1e-6), 32e-6, 0.02), (width(m_n, 1e-6, 1.0), 3.1e-2, 0.02),
    (t_spread(720.6 * u, 1e-7), 0.23e-3, 0.02), (width(720.6 * u, 1e-7, 1.0 / 220.0), 2.0e-6, 0.02),
    (t_spread(170000 * u, 1e-7), 54e-3, 0.02), (width(170000 * u, 1e-7, 60e-3), 0.15e-6, 0.02),
    (t_spread(1e-15, 1e-9), 19.0, 0.01), (width(1e-15, 1e-9, 19.0), 1.4e-9, 0.02),
    (t_spread(1e-3, 1e-6), 1.9e19, 0.01),
]
for value, quoted, tol in table:
    assert abs(value / quoted - 1) < tol, (value, quoted)
age_universe = 13.8e9 * 3.156e7  # s
assert abs(t_spread(1e-3, 1e-6) / age_universe - 44) < 1

# %% [markdown]
# ## 5. Symbolic checks of the closed-form results

# %%
x, xp, t, m, hb, s0, p0 = sp.symbols("x x' t m hbar sigma_0 p_0", positive=True)
tau = hb * t / (2 * m * s0**2)
psi = (
    (2 * sp.pi * s0**2) ** sp.Rational(-1, 4)
    / sp.sqrt(1 + sp.I * tau)
    * sp.exp(-((x - p0 * t / m) ** 2) / (4 * s0**2 * (1 + sp.I * tau)) + sp.I * p0 * x / hb - sp.I * p0**2 * t / (2 * m * hb))
)
residual = sp.simplify((sp.I * hb * sp.diff(psi, t) + hb**2 / (2 * m) * sp.diff(psi, x, 2)) / psi)
print("\n--- symbolic checks ---")
print("Gaussian packet (9.3): (i hbar d_t + hbar^2/2m d_x^2) psi / psi =", residual)
assert residual == 0

K = sp.sqrt(m / (2 * sp.pi * sp.I * hb * t)) * sp.exp(sp.I * m * (x - xp) ** 2 / (2 * hb * t))
resK = sp.simplify((sp.I * hb * sp.diff(K, t) + hb**2 / (2 * m) * sp.diff(K, x, 2)) / K)
print("free propagator (8.2): (i hbar d_t + hbar^2/2m d_x^2) K / K =", resK)
assert resK == 0

# Continuity: rho = |psi|^2 (Gaussian of width sigma(t)), j = (hbar/m) Im(psi^* d_x psi)
sig2 = s0**2 * (1 + tau**2)
rho = sp.exp(-((x - p0 * t / m) ** 2) / (2 * sig2)) / sp.sqrt(2 * sp.pi * sig2)
phase = (
    -sp.atan(tau) / 2
    + tau * (x - p0 * t / m) ** 2 / (4 * s0**2 * (1 + tau**2))
    + p0 * x / hb
    - p0**2 * t / (2 * m * hb)
)  # arg(psi), real
j = rho * hb / m * sp.diff(phase, x)
resC = sp.simplify((sp.diff(rho, t) + sp.diff(j, x)) / rho)
print("continuity (6.3) for the packet: (d_t rho + d_x j)/rho =", resC)
assert resC == 0

# Numerical check that rho and phase above really are |psi|^2 and arg(psi), and that the
# propagator maps the t = 0 packet onto the packet at time t (README eq. 8.1).
vals = {m: C.m_e, hb: C.hbar, s0: 2e-9, p0: 1.7e-25, t: 1.1e-13}
f_psi = sp.lambdify(x, psi.subs(vals), "numpy")
f_rho = sp.lambdify(x, rho.subs(vals), "numpy")
f_phase = sp.lambdify(x, phase.subs(vals), "numpy")
xs = np.linspace(-10e-9, 50e-9, 7)
assert np.allclose(np.abs(f_psi(xs)) ** 2, f_rho(xs), rtol=1e-10)
assert np.allclose(np.exp(1j * f_phase(xs)), f_psi(xs) / np.abs(f_psi(xs)), rtol=1e-8)

xq = np.linspace(-40e-9, 40e-9, 40001)  # quadrature grid for x', m
psi0_num = (2 * np.pi * 2e-9**2) ** -0.25 * np.exp(-(xq**2) / (4 * 2e-9**2) + 1j * 1.7e-25 * xq / C.hbar)
tt = 1.1e-13
for x_obs in (0.0, 15e-9, 30e-9):
    Kq = np.sqrt(C.m_e / (2j * np.pi * C.hbar * tt)) * np.exp(1j * C.m_e * (x_obs - xq) ** 2 / (2 * C.hbar * tt))
    val = np.trapezoid(Kq * psi0_num, xq)
    assert abs(val - f_psi(x_obs)) < 1e-6 * np.max(np.abs(f_psi(xs)))
print("propagator integral reproduces the packet at t = 110 fs (three observation points)")

# %% [markdown]
# ## 6. Energy-domain Green's function of the free particle (README eq. 8.8)

# %%
# G_0(x, x'; E) = integral dp/(2 pi hbar) exp(i p X / hbar) / (E + i eps - p^2/2m) = m exp(i k |X|) / (i hbar^2 k),
# with X = x - x' and k = sqrt(2 m (E + i eps)) / hbar, Im k > 0 (outgoing wave).
# Numerically, in units hbar = m = 1 and with a finite eps so that the integrand is smooth:
E_c = 1.0 + 0.2j  # complex energy E + i*eps (dimensionless units)
k_c = np.sqrt(2 * E_c)  # principal root has Im k > 0: the retarded (outgoing) branch
assert k_c.imag > 0
for X in (0.0, 0.7, 2.5):  # separations x - x' (dimensionless units)
    integrand = lambda p_: 1.0 / (E_c - 0.5 * p_**2) / np.pi  # even in p, so integrate cos(pX) over p > 0
    if X == 0.0:
        re = quad(lambda p_: integrand(p_).real, 0, np.inf, limit=400)[0]
        im = quad(lambda p_: integrand(p_).imag, 0, np.inf, limit=400)[0]
    else:
        re = quad(lambda p_: integrand(p_).real, 0, np.inf, weight="cos", wvar=X, limit=400)[0]
        im = quad(lambda p_: integrand(p_).imag, 0, np.inf, weight="cos", wvar=X, limit=400)[0]
    G_num = re + 1j * im
    G_an = np.exp(1j * k_c * abs(X)) / (1j * k_c)
    assert abs(G_num - G_an) < 1e-6 * abs(G_an), (X, G_num, G_an)
# Symbolically: for x > x' it solves (E + hbar^2/2m d_x^2) G = 0, it is continuous at x = x',
# and its slope jumps there by 2m/hbar^2, which is what the delta function on the right-hand side requires.
kk, X_ = sp.symbols("k X", positive=True)
G_right = m * sp.exp(sp.I * kk * X_) / (sp.I * hb**2 * kk)  # x > x'
G_left = m * sp.exp(-sp.I * kk * X_) / (sp.I * hb**2 * kk)  # x < x'
E_sym = hb**2 * kk**2 / (2 * m)
assert sp.simplify(E_sym * G_right + hb**2 / (2 * m) * sp.diff(G_right, X_, 2)) == 0
jump = sp.diff(G_right, X_).subs(X_, 0) - sp.diff(G_left, X_).subs(X_, 0)
assert sp.simplify(jump - 2 * m / hb**2) == 0
# -(1/pi) Im G_0(x, x; E + i0) is the density of states per unit length and energy, m/(pi hbar^2 k)
assert sp.simplify(-sp.im(G_right.subs(X_, 0)) / sp.pi - m / (sp.pi * hb**2 * kk)) == 0
print("retarded Green's function (8.8): momentum integral, Helmholtz equation, slope jump and density of states verified")

# %% [markdown]
# ## Figures

# %%
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13, 4.6))
offsets = [(8, 12), (8, -12), (8, 3), (8, -3), (8, 0), (8, -14), (8, 3), (-150, -4), (-175, -4)]  # label offsets, points
for (lab, mass, lam, note), off in zip(rows, offsets):
    ax1.loglog(mass / u, lam, "o", ms=6)
    ax1.annotate(lab, (mass / u, lam), textcoords="offset points", xytext=off, fontsize=7.5)
ax1.set_xlabel("mass (Da)")
ax1.set_ylabel("de Broglie wavelength (m)")
ax1.set_xlim(1e-4, 1e7)
ax1.set_ylim(3e-15, 1e-9)
ax1.set_title("Matter-wave experiments: wavelength versus mass")
ax1.grid(alpha=0.3, which="both", lw=0.4)

rng = np.random.default_rng(1975)
contrast = 0.35  # illustrative fringe contrast (dimensionless; an assumed value, not from the 1975 data)
N0 = 2000  # mean counts per angular step
phi_scan = np.radians(np.arange(-32, 33, 1.0))  # tilt angles of the simulated scan, rad
model = N0 * (1 + contrast * np.cos(q_cow * np.sin(phi_scan)))
counts = rng.poisson(model)
fine = np.radians(np.linspace(-32, 32, 2000))
ax2.plot(np.degrees(fine), N0 * (1 + contrast * np.cos(q_cow * np.sin(fine))), "k-", lw=0.9,
         label=f"$N_0[1+C\\cos(q\\sin\\phi)]$, q = {q_cow:.1f} rad")
ax2.errorbar(np.degrees(phi_scan), counts, yerr=np.sqrt(counts), fmt="o", ms=3, color="C0",
             label="simulated counts (Poisson)")
ax2.axhline(N0, color="r", ls="--", lw=0.9, label="no gravitational phase")
ax2.set_xlabel("tilt angle $\\phi$ (degrees)")
ax2.set_ylabel("neutron counts")
ax2.set_title("COW tilt scan, $\\lambda$ = 1.445 A, A = 10.52 cm$^2$ (simulated)")
ax2.set_ylim(500, 3000)
ax2.legend(frameon=False, fontsize=8, loc="lower left")
fig.savefig(FIG / "matter_wave_scales_cow.png", dpi=150, bbox_inches="tight")
plt.close(fig)

print("\nAll checks passed. Figure: matter_wave_scales_cow.png")
