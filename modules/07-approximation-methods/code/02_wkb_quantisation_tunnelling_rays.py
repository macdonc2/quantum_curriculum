"""Module 07, script 02: WKB against exact results, and the mode-ray duality.

Equations used (README numbering):
  (5.3)  WKB wavefunction  psi ~ p^(-1/2) exp(+- i int p dx / hbar)
  (5.7)  Bohr-Sommerfeld:  int_{x1}^{x2} p dx = (n + mu/4) pi hbar,
         mu = 2 for two soft turning points, 3 for one soft + one hard wall
  (5.8)  tunnelling:       T ~ exp(-2 gamma),  Kemble form T = 1/(1 + exp(2 gamma))
  (5.10) toroidal modes of a sphere: omega * int sqrt(1/beta^2 - p^2/r^2) dr = (n + 1/4) pi,
         with the Jeans relation  omega p = l + 1/2

Parts
-----
A. Bohr-Sommerfeld energies against exact ones for
     (i)   the pure quartic oscillator  H = p^2/2 + x^4  (dimensionless),
     (ii)  a Morse model of the H2 molecule (real spectroscopic constants; WKB is exact),
     (iii) an ultracold neutron bouncing on a mirror in the Earth's gravity
           (Nesvizhevsky et al., Nature 415, 297 (2002)); exact levels are Airy zeros,
     (iv)  the hydrogen radial problem, with and without the Langer replacement
           l(l+1) -> (l+1/2)^2.
B. The WKB wavefunction of the n = 12 oscillator state against the exact one, and the
   uniform Airy (Langer) approximation that repairs the turning points.
C. Tunnelling through the Eckart barrier V0/cosh^2(x/a): exact transmission against
   exp(-2 gamma) and the Kemble formula.
D. Mode-ray duality: exact toroidal eigenfrequencies of a homogeneous elastic sphere
   against the ray-theoretical (WKB) quantisation condition.

Expect: all assertions pass; figure figures/wkb_vs_exact.png (four panels).
"""
# %%
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import constants as const
from scipy.integrate import quad
from scipy.linalg import eigh_tridiagonal, eigvalsh
from scipy.optimize import brentq
from scipy.special import ai_zeros, airy, eval_hermite, gammaln, spherical_jn

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)

HBAR = const.hbar  # J s
EV = const.e  # J per eV
CM1 = const.h * const.c * 100.0  # J per cm^-1 (energy of a 1 cm^-1 photon)

# %% [markdown]
# ## A. Bohr-Sommerfeld quantisation against exact spectra


# %%
def action(E, V, x1, x2, two_m=2.0):
    """int_{x1}^{x2} sqrt(two_m (E - V(x))) dx between classical turning points.

    The substitution x = xm + xr sin(theta) removes the square-root endpoint behaviour.
    """
    xm, xr = 0.5 * (x1 + x2), 0.5 * (x2 - x1)

    def f(th):
        x = xm + xr * np.sin(th)
        return np.sqrt(max(two_m * (E - V(x)), 0.0)) * xr * np.cos(th)

    return quad(f, -np.pi / 2, np.pi / 2, epsabs=1e-13, epsrel=1e-12, limit=200)[0]


# (i) pure quartic oscillator, hbar = m = 1:  H = p^2/2 + x^4
def quartic_exact(nlev, nbasis=260):
    n = np.arange(nbasis)
    a = np.diag(np.sqrt(n[1:]), 1)
    x = (a + a.T) / np.sqrt(2)  # position in oscillator units (basis frequency 1)
    p2 = -((a - a.T) @ (a - a.T)) / 2  # p^2
    x2 = x @ x
    return eigvalsh(p2 / 2 + x2 @ x2)[:nlev]


def quartic_wkb(n):
    def cond(E):
        xt = E**0.25  # turning point, V(xt) = E
        return action(E, lambda x: x**4, -xt, xt) - (n + 0.5) * np.pi

    return brentq(cond, 1e-3, 500.0, xtol=1e-13)


NQ = 9  # number of quartic levels compared
eq_exact = quartic_exact(NQ)
eq_wkb = np.array([quartic_wkb(n) for n in range(NQ)])
rel_q = (eq_wkb - eq_exact) / eq_exact
print("Quartic oscillator H = p^2/2 + x^4 (hbar = m = 1)")
print("  n   exact        WKB          relative error")
for n in range(NQ):
    print(f"  {n}  {eq_exact[n]:11.6f}  {eq_wkb[n]:11.6f}  {rel_q[n]:+.2e}")
assert abs(eq_exact[0] - 0.667986259) < 1e-7  # literature ground-state energy of p^2/2 + x^4
assert abs(rel_q[0]) > 0.1 and abs(rel_q[8]) < 1e-3  # WKB is poor at n = 0, excellent at n = 8
assert np.all(np.diff(np.abs(rel_q)) < 0)  # error falls monotonically with n

# (ii) Morse model of H2: V(r) = De (1 - exp(-a (r - re)))^2
MU_H2 = const.m_p / 2  # reduced mass of H2 (two protons; electron mass neglected), kg
DE_H2 = 4.748 * EV  # well depth D_e of H2 (about 38 290 cm^-1), J
WE_H2 = 4401.21 * CM1  # harmonic quantum hbar*omega_e of H2, J
RE_H2 = 0.7414e-10  # equilibrium bond length, m
A_MORSE = (WE_H2 / HBAR) * np.sqrt(MU_H2 / (2 * DE_H2))  # Morse range parameter a, 1/m


def morse(r):
    return DE_H2 * (1 - np.exp(-A_MORSE * (r - RE_H2))) ** 2


def morse_exact(n):
    """Exact Morse levels: E_n = hw (n+1/2) - (hw)^2 (n+1/2)^2 / (4 De)."""
    return WE_H2 * (n + 0.5) - (WE_H2 * (n + 0.5)) ** 2 / (4 * DE_H2)


def morse_wkb(n):
    def cond(E):
        s = np.sqrt(E / DE_H2)
        r1 = RE_H2 - np.log(1 + s) / A_MORSE  # inner turning point
        r2 = RE_H2 - np.log(1 - s) / A_MORSE  # outer turning point
        return action(E, morse, r1, r2, two_m=2 * MU_H2) / HBAR - (n + 0.5) * np.pi

    return brentq(cond, 1e-6 * DE_H2, (1 - 1e-9) * DE_H2, xtol=1e-34, rtol=1e-13)


# independent finite-difference check of the "exact" formula
r_grid = np.linspace(0.2e-10, 6.0e-10, 6001)  # radial grid, m
dr = r_grid[1] - r_grid[0]
kin = HBAR**2 / (2 * MU_H2 * dr**2)  # finite-difference kinetic scale, J
e_fd = eigh_tridiagonal(2 * kin + morse(r_grid), -kin * np.ones(r_grid.size - 1), select="i", select_range=(0, 5))[0]
nmax_morse = int(np.floor(2 * DE_H2 / WE_H2 - 0.5))  # highest bound Morse level
print(f"\nMorse model of H2: a = {A_MORSE*1e-10:.4f} 1/Angstrom, bound levels n = 0..{nmax_morse}")
print("  n   exact (cm^-1)   WKB (cm^-1)   finite difference (cm^-1)")
for n in range(6):
    ew = morse_wkb(n)
    print(f"  {n}   {morse_exact(n)/CM1:11.3f}   {ew/CM1:11.3f}   {e_fd[n]/CM1:11.3f}")
    assert abs(ew - morse_exact(n)) / morse_exact(n) < 1e-8  # Bohr-Sommerfeld is exact for Morse
    assert abs(e_fd[n] - morse_exact(n)) / morse_exact(n) < 2e-4
print(f"  fundamental 0->1: {(morse_exact(1)-morse_exact(0))/CM1:.1f} cm^-1 (observed H2: 4161.2 cm^-1)")

# (iii) neutron bouncer: V = m g z for z > 0, hard mirror at z = 0
G_ACC = const.g  # standard gravitational acceleration, m/s^2
M_N = const.m_n  # neutron mass, kg
Z0 = (HBAR**2 / (2 * M_N**2 * G_ACC)) ** (1 / 3)  # gravitational length scale, m
E0 = M_N * G_ACC * Z0  # gravitational energy scale, J
airy_zeros = -ai_zeros(6)[0]  # exact: E_n = E0 * |a_n|, a_n the zeros of Ai
n_b = np.arange(1, 7)
wkb_zeros = (1.5 * np.pi * (n_b - 0.25)) ** (2 / 3)  # Bohr-Sommerfeld with mu = 3
print(f"\nNeutron bouncer: z0 = {Z0*1e6:.3f} um, E0 = {E0/EV*1e12:.4f} peV")
print("  n   E exact (peV)  E WKB (peV)   classical turning height (um)")
for n in n_b:
    print(
        f"  {n}   {airy_zeros[n-1]*E0/EV*1e12:8.4f}      {wkb_zeros[n-1]*E0/EV*1e12:8.4f}"
        f"      {airy_zeros[n-1]*Z0*1e6:7.2f}"
    )
assert abs(airy_zeros[0] * E0 / EV * 1e12 - 1.41) < 0.01  # 1.41 peV, as measured at the ILL
assert abs(wkb_zeros[0] / airy_zeros[0] - 1) < 0.01  # WKB is within 1 % even for the ground state
assert abs(wkb_zeros[5] / airy_zeros[5] - 1) < 2e-4

# (iv) hydrogen radial problem in atomic units, with and without the Langer replacement
def hydrogen_wkb(n_r, lam2):
    """Solve int sqrt(2E + 2/r - lam2/r^2) dr = (n_r + 1/2) pi for E (hartree)."""

    def cond(E):
        disc = np.sqrt(1 + 2 * E * lam2)
        r1, r2 = (-1 + disc) / (2 * E), (-1 - disc) / (2 * E)
        return action(E, lambda r: -1 / r + lam2 / (2 * r**2), r1, r2) - (n_r + 0.5) * np.pi

    return brentq(cond, -0.5 / lam2 * (1 - 1e-10), -1e-5, xtol=1e-15)


print("\nHydrogen, Bohr-Sommerfeld radial quantisation (hartree):")
print("  n  l   exact       Langer (l+1/2)^2   naive l(l+1)")
for n_r, l in [(0, 1), (1, 1), (0, 2), (2, 1), (3, 3)]:
    n = n_r + l + 1
    e_l = hydrogen_wkb(n_r, (l + 0.5) ** 2)
    e_n = hydrogen_wkb(n_r, l * (l + 1.0))
    print(f"  {n}  {l}  {-0.5/n**2:+.6f}   {e_l:+.6f}          {e_n:+.6f}")
    assert abs(e_l + 0.5 / n**2) < 1e-9  # exact with the Langer replacement
    assert abs(e_n + 0.5 / n**2) > 1e-4  # visibly wrong without it

# %% [markdown]
# ## B. WKB wavefunction, turning points, and the uniform Airy approximation

# %%
N_HO = 12  # oscillator level shown (dimensionless units hbar = m = omega = 1)
E_HO = N_HO + 0.5
XT = np.sqrt(2 * E_HO)  # classical turning point
xs = np.linspace(0, XT + 2.0, 1400)
psi_exact = eval_hermite(N_HO, xs) * np.exp(-xs**2 / 2 - 0.5 * (N_HO * np.log(2) + gammaln(N_HO + 1) + 0.5 * np.log(np.pi)))


def phase_from_turning_point(x):
    """(1/hbar) |int_x^XT p dx'| for the oscillator, analytic; valid on both sides of XT."""
    if x < XT:
        return 0.5 * (XT**2 * np.arccos(x / XT) - x * np.sqrt(XT**2 - x**2))
    return 0.5 * (x * np.sqrt(x**2 - XT**2) - XT**2 * np.arccosh(x / XT))


w = np.array([phase_from_turning_point(x) for x in xs])
pabs = np.sqrt(np.abs(XT**2 - xs**2)) + 1e-300
C_WKB = np.sqrt(2 / np.pi)  # WKB normalisation: C^2 = 2 m omega / pi (period-average of 1/p)
psi_wkb = np.where(
    xs < XT,
    C_WKB / np.sqrt(pabs) * np.cos(w - np.pi / 4),  # allowed region, README eq. (5.6)
    0.5 * C_WKB / np.sqrt(pabs) * np.exp(-w),  # forbidden region
)
# uniform (Langer) approximation: psi = C sqrt(pi) (zeta/p^2)^(1/4) Ai(-+zeta), (2/3) zeta^(3/2) = w
zeta = (1.5 * w) ** (2 / 3)
psi_unif = C_WKB * np.sqrt(np.pi) * (zeta / pabs**2) ** 0.25 * airy(np.where(xs < XT, -zeta, zeta))[0]
sign = np.sign(psi_exact[0] * psi_wkb[0]) if psi_exact[0] != 0 else 1.0
psi_exact = psi_exact * sign
inner = xs < 0.8 * XT
print(f"\nOscillator n = {N_HO}: max |WKB - exact| for |x| < 0.8 x_t: {np.max(np.abs(psi_wkb-psi_exact)[inner]):.4f}")
print(f"  max |uniform Airy - exact| over the whole range: {np.nanmax(np.abs(psi_unif-psi_exact)):.4f}")
assert np.max(np.abs(psi_wkb - psi_exact)[inner]) < 0.02  # WKB good to 2e-2 away from the turning point
assert np.nanmax(np.abs(psi_unif - psi_exact)) < 0.002  # uniform approximation good everywhere

# %% [markdown]
# ## C. Tunnelling through the Eckart barrier V0 / cosh^2(x/a)
#
# Real numbers: an electron, barrier height 1 eV, width parameter a = 0.3 nm and 1 nm.
# Exact:  T = sinh^2(pi k a) / (sinh^2(pi k a) + cosh^2((pi/2) sqrt(s - 1))),  s = 8 m V0 a^2/hbar^2.
# WKB:    gamma = pi a (sqrt(2 m V0) - sqrt(2 m E)) / hbar = (pi/2) sqrt(s) - pi k a.
# Comparing exponents, T_WKB / T_exact -> exp(-pi (sqrt(s) - sqrt(s-1))) ~ 1 - pi/(2 sqrt(s)):
# the WKB exponent is right and the prefactor error is O(hbar), i.e. O(1/sqrt(s)).

# %%
V0 = 1.0 * EV  # barrier height, J
M_E = const.m_e  # electron mass, kg
energies = np.linspace(0.02, 0.98, 97) * V0  # incident energies below the barrier top, J
k = np.sqrt(2 * M_E * energies) / HBAR  # asymptotic wavenumber, 1/m


def eckart(a_b):
    """Return (s, T_exact, gamma, T_WKB, T_Kemble) for width parameter a_b (m)."""
    s = 8 * M_E * V0 * a_b**2 / HBAR**2  # dimensionless barrier strength
    sh2 = np.sinh(np.pi * k * a_b) ** 2
    t_exact = sh2 / (sh2 + np.cosh(0.5 * np.pi * np.sqrt(s - 1)) ** 2)
    gam = np.pi * a_b * (np.sqrt(2 * M_E * V0) - np.sqrt(2 * M_E * energies)) / HBAR  # barrier integral
    return s, t_exact, gam, np.exp(-2 * gam), 1 / (1 + np.exp(2 * gam))


# check the analytic gamma against quadrature at one energy
A_TEST, E_TEST = 0.3e-9, 0.3 * V0
xt = A_TEST * np.arccosh(np.sqrt(V0 / E_TEST))
gam_num = action(-E_TEST, lambda x: -V0 / np.cosh(x / A_TEST) ** 2, -xt, xt, two_m=2 * M_E) / HBAR
assert abs(gam_num - np.pi * A_TEST * (np.sqrt(2 * M_E * V0) - np.sqrt(2 * M_E * E_TEST)) / HBAR) < 1e-8

A_LIST = [0.3e-9, 1.0e-9]  # barrier width parameters a, m
tunnel = {}
i30 = np.argmin(np.abs(energies - 0.3 * V0))
print("\nEckart barrier, electron, V0 = 1 eV; values at E = 0.3 V0:")
print("  a (nm)    s      gamma    T exact     exp(-2 gamma)  ratio   exp(-pi(sqrt(s)-sqrt(s-1)))")
for a_b in A_LIST:
    s, t_exact, gam, t_wkb, t_kemble = eckart(a_b)
    tunnel[a_b] = (s, t_exact, gam, t_wkb, t_kemble)
    predicted = np.exp(-np.pi * (np.sqrt(s) - np.sqrt(s - 1)))  # predicted prefactor error
    print(
        f"  {a_b*1e9:4.1f}   {s:7.2f}  {gam[i30]:7.3f}  {t_exact[i30]:.4e}  {t_wkb[i30]:.4e}"
        f"    {t_wkb[i30]/t_exact[i30]:.3f}   {predicted:.3f}"
    )
    sel = (gam > 2.0) & (np.pi * k * a_b > 2.0)  # deep tunnelling, and k a not small
    assert np.max(np.abs(t_wkb[sel] / t_exact[sel] / predicted - 1)) < 0.08  # prefactor understood to 8 %
# the prefactor error shrinks as the barrier becomes more semiclassical (larger s)
r_thin = tunnel[A_LIST[0]][3][i30] / tunnel[A_LIST[0]][1][i30]
r_thick = tunnel[A_LIST[1]][3][i30] / tunnel[A_LIST[1]][1][i30]
assert abs(r_thick - 1) < abs(r_thin - 1) and abs(r_thick - 1) < 0.16
# Kemble's uniform formula 1/(1 + exp(2 gamma)) stays within 15 % of the exact transmission of the
# thick barrier at every energy up to the barrier top, where plain exp(-2 gamma) overshoots by > 50 %
_, t_ex_thick, _, t_wkb_thick, t_kem_thick = tunnel[A_LIST[1]]
print(
    f"  a = 1.0 nm: Kemble/exact between {np.min(t_kem_thick/t_ex_thick):.3f} and {np.max(t_kem_thick/t_ex_thick):.3f};"
    f"  exp(-2 gamma)/exact at E = 0.98 V0: {t_wkb_thick[-1]/t_ex_thick[-1]:.2f}"
)
assert np.max(np.abs(t_kem_thick / t_ex_thick - 1)) < 0.15
assert t_wkb_thick[-1] / t_ex_thick[-1] > 1.5

# %% [markdown]
# ## D. Mode-ray duality: toroidal modes of a homogeneous sphere
#
# Exact: W(r) = j_l(omega r / beta), traction-free surface d/dr (W/r) = 0 at r = a, i.e.
# (l - 1) j_l(x) - x j_{l+1}(x) = 0 with x = omega a / beta.
# WKB / ray theory (README eq. 5.10):
#     sqrt(x^2 - nu^2) - nu arccos(nu/x) = (n + 1/4) pi,     nu = l + 1/2 = omega p.
# A ray with parameter p = nu/omega turns at radius r_t = p beta, so r_t/a = nu/x.
# The "+1/4" is a turning-point (caustic) phase loss of pi/2 and no phase loss at the free
# surface.  The free surface is not exactly a Neumann boundary for u = r W (it demands
# u'/u = 2/a), which gives the O(1/omega) refinement
#     ... = (n + 1/4) pi - arctan( [2 + nu^2 / (2 (x^2 - nu^2))] / sqrt(x^2 - nu^2) ).

# %%
A_EARTH = 6371e3  # radius of the model sphere, m
BETA = 5.0e3  # shear-wave speed of the model sphere, m/s (uniform; illustrative)


def toroidal_exact(l, nroots):
    """First nroots roots x = omega a/beta of the exact toroidal-mode secular equation."""
    f = lambda x: (l - 1) * spherical_jn(l, x) - x * spherical_jn(l + 1, x)
    xs_scan = np.linspace(0.5 * (l + 0.5), l + 0.5 + 10 * nroots + 30, 6000 * nroots)
    vals = f(xs_scan)
    roots = [brentq(f, xs_scan[i], xs_scan[i + 1]) for i in np.where(vals[:-1] * vals[1:] < 0)[0]]
    return np.array(roots[:nroots])


def toroidal_wkb(l, n, boundary_correction=False):
    """Root of the ray-theoretical quantisation condition for branch n and degree l."""
    nu = l + 0.5

    def cond(x):
        kr = np.sqrt(x**2 - nu**2)  # radial wavenumber at the surface, times a
        rhs = (n + 0.25) * np.pi
        if boundary_correction:
            rhs -= np.arctan((2 + nu**2 / (2 * kr**2)) / kr)
        return kr - nu * np.arccos(nu / x) - rhs

    return brentq(cond, nu * (1 + 1e-9), nu + 10 * (n + 2) + 5 * nu ** (1 / 3))


L_LIST = [2, 5, 10, 20, 40, 80]  # angular degrees l
N_OVER = 6  # number of overtone branches n = 0..5
err_modes = np.zeros((len(L_LIST), N_OVER))  # relative error of leading-order WKB
err_corr = np.zeros((len(L_LIST), N_OVER))  # relative error with the boundary correction
print("\nToroidal modes of a homogeneous sphere (a = 6371 km, beta = 5 km/s): x = omega a / beta")
print("  l   n   exact x    WKB x     rel. error  (with b.c. corr.)  period (s)   r_t/a")
for i, l in enumerate(L_LIST):
    x_ex = toroidal_exact(l, N_OVER)
    assert x_ex.size == N_OVER
    for n in range(N_OVER):
        x_w = toroidal_wkb(l, n)
        err_modes[i, n] = x_w / x_ex[n] - 1
        if n >= 1:
            err_corr[i, n] = toroidal_wkb(l, n, True) / x_ex[n] - 1
        else:
            err_corr[i, n] = np.nan  # turning point at the surface: correction not meaningful
        if l in (2, 20, 80) and n in (0, 1, 5):
            period = 2 * np.pi * A_EARTH / (BETA * x_ex[n])  # eigenperiod, s
            corr_txt = f"{err_corr[i, n]:+.2e}" if n >= 1 else "   n/a   "  # no correction on the n = 0 branch
            print(
                f"  {l:2d}  {n}  {x_ex[n]:9.4f}  {x_w:9.4f}  {err_modes[i, n]:+.2e}   {corr_txt}"
                f"       {period:9.1f}    {(l+0.5)/x_ex[n]:.3f}"
            )
assert abs(toroidal_exact(2, 1)[0] - 2.5011) < 1e-3  # 0T2 of a uniform sphere, classic value
assert np.max(np.abs(err_modes[:, 1:])) < 0.05  # overtones: leading-order ray theory within 5 %
assert np.max(np.abs(err_modes[:, 3:])) < 0.012  # n >= 3: about 1 % or better
assert np.max(np.abs(err_modes[3:, 1:])) < 0.007  # l >= 20 overtones: better than 0.7 %
assert np.nanmax(np.abs(err_corr[:, 2:])) < 1.5e-3  # boundary-corrected: 0.15 % or better for n >= 2
assert np.all(np.abs(err_modes[1:, 0]) < 0.2)  # fundamental (surface-wave-like) branch: poor but bounded

# %% [markdown]
# ## Figure

# %%
fig, axes = plt.subplots(2, 2, figsize=(12.5, 9))

ax = axes[0, 0]
ax.semilogy(range(NQ), np.abs(rel_q), "o-", label=r"quartic $p^2/2+x^4$")
ax.semilogy(n_b, np.abs(wkb_zeros / airy_zeros - 1), "s-", label="neutron bouncer (n = 1, 2, ...)")
ax.set_xlabel("quantum number n")
ax.set_ylabel(r"relative error $|E_{\rm WKB}/E_{\rm exact} - 1|$ of Bohr-Sommerfeld energy")
ax.set_title("A. WKB energies against exact")
ax.legend()

ax = axes[0, 1]
ax.plot(xs, psi_exact, "k-", lw=2, label="exact")
ax.plot(xs, np.clip(psi_wkb, -1.2, 1.2), "r--", lw=1.2, label="WKB (5.3), (5.6)")
ax.plot(xs, psi_unif, "c:", lw=2, label="uniform Airy")
ax.axvline(XT, color="gray", lw=0.7)
ax.text(XT + 0.05, -0.55, "turning point\n(caustic)", fontsize=8)
ax.set_ylim(-0.7, 0.9)
ax.set_xlabel(r"$x / \sqrt{\hbar/m\omega}$")
ax.set_ylabel(r"$\psi_{12}(x)$  (units of $(m\omega/\hbar)^{1/4}$)")
ax.set_title("B. Oscillator n = 12: WKB fails only at the turning point")
ax.legend(loc="upper left")

ax = axes[1, 0]
for a_b, col in zip(A_LIST, ("C0", "C3")):
    s, t_exact, gam, t_wkb, t_kemble = tunnel[a_b]
    ax.semilogy(energies / V0, t_exact, "-", color=col, lw=2, label=f"exact, a = {a_b*1e9:.1f} nm (s = {s:.0f})")
    ax.semilogy(energies / V0, t_wkb, "--", color="k", lw=1)
    ax.semilogy(energies / V0, t_kemble, ":", color="gray", lw=2)
ax.plot([], [], "k--", lw=1, label=r"WKB $e^{-2\gamma}$")
ax.plot([], [], ":", color="gray", lw=2, label=r"Kemble $1/(1+e^{2\gamma})$")
ax.set_xlabel(r"$E/V_0$")
ax.set_ylabel("transmission probability T")
ax.set_title(r"C. Electron through an Eckart barrier, $V_0 = 1$ eV")
ax.legend(fontsize=8)

ax = axes[1, 1]
for n in range(N_OVER):
    (line,) = ax.loglog(L_LIST, np.abs(err_modes[:, n]), "o-", label=f"n = {n}")
    if n >= 1:
        ax.loglog(L_LIST, np.abs(err_corr[:, n]), "x--", color=line.get_color(), lw=0.8)
ax.plot([], [], "kx--", lw=0.8, label="with surface b.c. correction")
ax.set_xticks(L_LIST)
ax.set_xticklabels([str(l) for l in L_LIST])
ax.minorticks_off()
ax.set_xlabel(r"angular degree $\ell$")
ax.set_ylabel(r"relative error $|\omega_{\rm ray}/\omega_{\rm exact} - 1|$ of ray-theoretical eigenfrequency")
ax.set_title(r"D. Toroidal modes ${}_nT_\ell$ of a uniform sphere: rays against modes")
ax.legend(ncol=2, fontsize=7)

fig.tight_layout()
fig.savefig(FIG / "wkb_vs_exact.png", dpi=150, bbox_inches="tight")
print("\nAll checks passed.")
