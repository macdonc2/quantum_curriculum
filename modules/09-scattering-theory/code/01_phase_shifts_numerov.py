"""
Module 09, script 1: phase shifts by integrating the radial equation.

What it computes
----------------
The partial-wave phase shifts delta_l(k) of a central potential, by Numerov
integration of the reduced radial equation

    u'' + [k^2 - U(r) - l(l+1)/r^2] u = 0,     U = 2 m V / hbar^2,   (README 5.2)

matched beyond the range of the potential to

    u  ->  kr [cos(delta) j_l(kr) - sin(delta) n_l(kr)]             (README 5.3)

and from them cross sections (5.6), scattering lengths and effective ranges
(6.1), and the absolute phase needed for Levinson's theorem (7.7).

Self-checks (asserted)
----------------------
1. hard sphere: delta_l = arctan[j_l(ka)/n_l(ka)], l = 0..6        (README 5.9)
2. square well: closed-form delta_l from the logarithmic derivative, l = 0..3
3. Numerov converges as h^4 on a smooth (Gaussian) potential
4. neutron-proton triplet channel: a square well fitted to the measured
   scattering length and effective range reproduces both numerically and
   predicts the deuteron binding energy to 2 %
5. Levinson's theorem: delta_0(0) - delta_0(infinity) = n_b * pi for wells
   holding n_b = 0, 1, 2, 3 s-wave bound states
6. hard-sphere total cross section: 4 pi a^2 at ka -> 0 and
   approaching 2 pi a^2 at large ka
7. Ramsauer-Townsend minimum of argon: a polarisation potential with the
   measured polarisability, cut off to give the measured scattering length,
   (a) reproduces the low-energy expansions of modified effective-range
   theory for l = 0..3 (README 6.8), and (b) has delta_0 = 0 mod pi at a
   few tenths of an eV, where the total cross section is several times
   smaller than at zero energy

Expect: every check prints PASS; two figures are written to ../figures.
Run time: a few seconds.
"""

# %%
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import constants as const
from scipy.optimize import brentq, fsolve
from scipy.special import spherical_jn, spherical_yn

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)


def report(name, value, target, tol):
    """Print a comparison and assert |value - target| <= tol."""
    err = float(np.max(np.abs(np.asarray(value) - np.asarray(target))))
    assert err <= tol, f"{name}: error {err} exceeds {tol}"
    print(f"  {name:<58s} max err = {err:9.2e}  (tol {tol:.0e})  PASS")


# %% [markdown]
# ## The integrator
#
# Lengths are in a unit `L` chosen per problem (the sphere radius, fm, or
# angstrom); wavenumbers are in 1/L and the reduced potential U = 2mV/hbar^2
# is in 1/L^2.  The function is vectorised over k.


# %%
def numerov_phase(U, k, ell, r_max, n, r_min=0.0, U_m1=0.0):
    """Phase shift delta_l(k), modulo pi, in (-pi/2, pi/2].

    U      : callable, reduced potential U(r) = 2 m V(r) / hbar^2   [1/L^2]
    k      : array of wavenumbers                                    [1/L]
    ell    : orbital quantum number                                  [-]
    r_max  : matching radius, beyond the range of U                  [L]
    n      : number of grid intervals                                [-]
    r_min  : radius of a hard core, where u = 0 (0 for none)         [L]
    U_m1   : coefficient of a 1/r singularity of U at the origin     [1/L]
    """
    k = np.atleast_1d(np.asarray(k, dtype=float))
    h = (r_max - r_min) / n                      # grid step [L]
    r = r_min + h * np.arange(n + 1)             # radial grid [L]
    Ur = np.zeros(n + 1)
    Ur[1:] = U(r[1:])
    cent = np.zeros(n + 1)                       # centrifugal term [1/L^2]
    cent[1:] = ell * (ell + 1) / r[1:] ** 2

    def w(j):                                    # k_local^2 at grid point j
        return k**2 - Ur[j] - cent[j]

    if r_min > 0.0:
        # hard core: u(r_min) = 0, arbitrary slope
        u_prev = np.zeros_like(k)
        u_curr = np.full_like(k, h)
        j0 = 1
        f_prev = np.zeros_like(k)                # u_0 = 0, so the term drops
    else:
        # regular solution u ~ r^(l+1) [1 + c1 r + c2 r^2], started at r=h, 2h
        c1 = U_m1 / (2.0 * (ell + 1))
        s1, s2 = h, 2.0 * h
        if U_m1 == 0.0:
            c2_1 = -(k**2 - Ur[1]) / (4 * ell + 6)
            c2_2 = -(k**2 - Ur[2]) / (4 * ell + 6)
        else:
            c2_1 = c2_2 = 0.0
        u_prev = (1.0 + c1 * s1 + c2_1 * s1**2) * np.ones_like(k)
        u_curr = 2.0 ** (ell + 1) * (1.0 + c1 * s2 + c2_2 * s2**2) * np.ones_like(k)
        j0 = 2
        f_prev = 1.0 + h**2 * w(1) / 12.0
    f_curr = 1.0 + h**2 * w(j0) / 12.0
    u_before_last = None
    for j in range(j0, n):
        f_next = 1.0 + h**2 * w(j + 1) / 12.0
        u_next = ((12.0 - 10.0 * f_curr) * u_curr - f_prev * u_prev) / f_next
        u_prev, u_curr = u_curr, u_next
        f_prev, f_curr = f_curr, f_next
        if j == n - 21:
            u_before_last = u_curr.copy()        # u at grid point n-20
        # keep the numbers in range in the classically forbidden region
        big = np.abs(u_curr) > 1e200
        if np.any(big):
            scale = np.where(big, 1e-200, 1.0)
            u_prev, u_curr = u_prev * scale, u_curr * scale
            if u_before_last is not None:
                u_before_last = u_before_last * scale
    r1, r2 = r[n - 20], r[n]                     # two matching radii [L]
    G = u_curr / u_before_last                   # u(r2)/u(r1)
    j1, j2 = k * r1 * spherical_jn(ell, k * r1), k * r2 * spherical_jn(ell, k * r2)
    n1, n2 = k * r1 * spherical_yn(ell, k * r1), k * r2 * spherical_yn(ell, k * r2)
    return np.arctan((G * j1 - j2) / (G * n1 - n2))


def mod_pi(x):
    """Reduce an angle to (-pi/2, pi/2]."""
    return (x + np.pi / 2) % np.pi - np.pi / 2


def unwrap_from_high_k(delta):
    """Make delta(k) continuous, fixing delta -> 0 at the largest k."""
    cont = 0.5 * np.unwrap(2.0 * delta[::-1])[::-1]
    return cont - np.round(cont[-1] / np.pi) * np.pi


# %% [markdown]
# ## Check 1: the hard sphere
#
# u(a) = 0 gives tan(delta_l) = j_l(ka)/n_l(ka); for l = 0, delta_0 = -ka.

# %%
print("Check 1: hard sphere of radius a (lengths in units of a)")
ka = np.array([0.1, 0.5, 1.0, 2.0, 5.0, 10.0])   # dimensionless k a
for ell in range(7):
    exact = np.arctan(spherical_jn(ell, ka) / spherical_yn(ell, ka))
    num = numerov_phase(lambda r: 0.0 * r, ka, ell, r_max=3.0, n=4000, r_min=1.0)
    report(f"l = {ell}: delta_l vs arctan(j_l/n_l)", mod_pi(num - exact), 0.0, 1e-8)

# %% [markdown]
# ## Check 2: the attractive square well
#
# Inside, u = K r j_l(K r) with K^2 = k^2 + K0^2.  Matching the logarithmic
# derivative at r = R gives README eq. (5.8).


# %%
def square_well_delta(k, K0, R, ell):
    """Closed-form phase shift (mod pi) of a well of depth K0^2 and radius R."""
    k = np.asarray(k, dtype=float)
    K = np.sqrt(k**2 + K0**2)                    # interior wavenumber [1/L]
    # gamma = R'/R of the interior radial function at r = R  [1/L]
    gamma = K * spherical_jn(ell, K * R, derivative=True) / spherical_jn(ell, K * R)
    num = k * spherical_jn(ell, k * R, derivative=True) - gamma * spherical_jn(ell, k * R)
    den = k * spherical_yn(ell, k * R, derivative=True) - gamma * spherical_yn(ell, k * R)
    return np.arctan(num / den)


print("Check 2: square well, K0 R = 2.5 (lengths in units of R)")
K0, R = 2.5, 1.0                                 # well strength [1/R], radius [R]
n_grid = 6000
h_grid = 2.0 / n_grid
# put the discontinuity half-way between grid points: error is then O(h^2)
R_eff = (round(R / h_grid) + 0.5) * h_grid
kk = np.array([0.05, 0.3, 1.0, 2.0, 4.0, 8.0])
for ell in range(4):
    exact = square_well_delta(kk, K0, R_eff, ell)
    num = numerov_phase(lambda r: -(K0**2) * (r < R_eff), kk, ell, 2.0, n_grid)
    report(f"l = {ell}: Numerov vs log-derivative formula", mod_pi(num - exact), 0.0, 2e-6)

# %% [markdown]
# ## Check 3: order of convergence on a smooth potential

# %%
print("Check 3: Numerov order of convergence, Gaussian well U = -4 exp(-r^2), k = 2")
U_gauss = lambda r: -4.0 * np.exp(-(r**2))
k_test = np.array([2.0])
# differences between successive grid halvings shrink by 2^order
res = [numerov_phase(U_gauss, k_test, 0, 8.0, n_steps)[0] for n_steps in (200, 400, 800, 1600)]
diffs = [abs(mod_pi(res[i] - res[i + 1])) for i in range(3)]
order = np.log2(diffs[0] / diffs[1]), np.log2(diffs[1] / diffs[2])
print(f"  successive differences {diffs[0]:.2e}, {diffs[1]:.2e}, {diffs[2]:.2e}; observed order {order[0]:.2f}, {order[1]:.2f}")
assert 3.7 < order[0] < 4.4 and 3.7 < order[1] < 4.4
print("  order is 4 within 0.4                                                        PASS")

# %% [markdown]
# ## Check 4: neutron-proton scattering in the triplet channel
#
# Fit a square well to the measured triplet scattering length and effective
# range, then (a) recover both from the numerically integrated phase shift
# and (b) predict the deuteron binding energy.

# %%
print("Check 4: neutron-proton triplet channel (fm, MeV)")
hbarc = const.hbar * const.c / const.e / 1e6 * 1e15      # hbar c [MeV fm]
mp = const.physical_constants["proton mass energy equivalent in MeV"][0]    # [MeV]
mn = const.physical_constants["neutron mass energy equivalent in MeV"][0]   # [MeV]
mu = mp * mn / (mp + mn)                                   # reduced mass [MeV/c^2]
h2m = hbarc**2 / (2.0 * mu)                                # hbar^2/2mu [MeV fm^2]
a_t, r_t = 5.424, 1.759                                    # measured triplet a, r_e [fm] (README worked example 2)
B_d = 2.2246                                               # deuteron binding [MeV]


def well_a_re(K0, R):
    """Scattering length and effective range of a square well (README 6.3, 6.4)."""
    a = R * (1.0 - np.tan(K0 * R) / (K0 * R))
    re = R * (1.0 - R**2 / (3.0 * a**2) - 1.0 / (K0**2 * a * R))
    return a, re


K0_np, R_np = fsolve(lambda p: np.subtract(well_a_re(*p), (a_t, r_t)), (0.9, 2.0))
V0_np = h2m * K0_np**2                                     # well depth [MeV]
print(f"  fitted well: depth V0 = {V0_np:.2f} MeV, radius R = {R_np:.3f} fm, K0 R = {K0_np*R_np:.4f}")

# numerical phase shifts at low k, then a fit of k cot(delta) = -1/a + r_e k^2/2
n_np = 20000
h_np = 12.0 / n_np
R_np_grid = (round(R_np / h_np) + 0.5) * h_np               # edge at a half step [fm]
k_low = np.linspace(0.01, 0.12, 12)                        # [1/fm]
d_low = numerov_phase(lambda r: -(K0_np**2) * (r < R_np_grid), k_low, 0, 12.0, n_np)
coef = np.polyfit(k_low**2, k_low / np.tan(d_low), 2)      # includes a k^4 term
a_num, re_num = -1.0 / coef[2], 2.0 * coef[1]
a_grid, re_grid = well_a_re(K0_np, R_np_grid)
report("scattering length from Numerov vs closed form [fm]", a_num, a_grid, 2e-4)
report("effective range from Numerov vs closed form [fm]", re_num, re_grid, 2e-3)

# deuteron: bound state of the same well, K cot(K R) = -kappa
kappa = brentq(
    lambda q: np.sqrt(K0_np**2 - q**2) / np.tan(np.sqrt(K0_np**2 - q**2) * R_np) + q,
    1e-4, 0.5,
)
B_well = h2m * kappa**2                                    # predicted binding [MeV]
# the same from the effective-range expansion alone: kappa = 1/a + r_e kappa^2 / 2
kappa_ere = (1.0 - np.sqrt(1.0 - 2.0 * r_t / a_t)) / r_t
B_ere = h2m * kappa_ere**2
print(f"  deuteron binding: square well {B_well:.3f} MeV, effective-range formula {B_ere:.3f} MeV, measured {B_d} MeV")
assert abs(B_well - B_d) / B_d < 0.02 and abs(B_ere - B_d) / B_d < 0.02
print("  both within 2 % of the measured value                                        PASS")

# %% [markdown]
# ## Check 5: Levinson's theorem

# %%
print("Check 5: Levinson's theorem for s-wave square wells (units of R)")
k_lev = np.concatenate([np.linspace(0.002, 0.2, 100), np.linspace(0.2, 400.0, 16000)[1:]])
lev_curves = {}
for K0R in (1.2, 3.0, 6.0, 9.0):
    nb = int(np.floor(K0R / np.pi + 0.5))       # s-wave bound states: K0 R > (n - 1/2) pi
    delta = unwrap_from_high_k(square_well_delta(k_lev, K0R, 1.0, 0))
    lev_curves[K0R] = (nb, delta)
    report(f"K0 R = {K0R}: delta_0(k->0)/pi vs n_b = {nb}", delta[0] / np.pi, nb, 3e-3)
    # the same from the Numerov phases on a coarser grid
    k_num = np.concatenate([np.linspace(0.002, 0.2, 40), np.linspace(0.2, 60.0, 1500)[1:]])
    d_num = numerov_phase(lambda r: -(K0R**2) * (r < 1.0 + 0.5 * 2.0 / 4000), k_num, 0, 2.0, 4000)
    d_num = 0.5 * np.unwrap(2.0 * d_num[::-1])[::-1]
    d_num -= np.round((d_num[-1] - (-0.0)) / np.pi) * np.pi   # delta(60) is within pi/2 of 0
    report(f"K0 R = {K0R}: same, from Numerov", d_num[0] / np.pi, nb, 3e-3)

# %% [markdown]
# ## Check 6: hard-sphere cross section from low to high energy

# %%
print("Check 6: hard-sphere total cross section")


def hard_sphere_sigma(ka):
    """Total cross section in units of pi a^2, summed over partial waves."""
    lmax = int(ka + 6.0 * ka ** (1.0 / 3.0) + 12)
    ell = np.arange(lmax + 1)
    d = np.arctan(spherical_jn(ell, ka) / spherical_yn(ell, ka))
    return 4.0 / ka**2 * np.sum((2 * ell + 1) * np.sin(d) ** 2)


ka_grid = np.logspace(-2, 2.3, 300)
sig_hs = np.array([hard_sphere_sigma(x) for x in ka_grid])
report("sigma/(pi a^2) at ka = 0.01 vs 4", sig_hs[0], 4.0, 1e-3)
# leading correction to the short-wavelength limit: 2 [1 + 0.99615 (ka)^(-2/3)]
asym = 2.0 * (1.0 + 0.99615 * ka_grid[-1] ** (-2.0 / 3.0))
report(f"sigma/(pi a^2) at ka = {ka_grid[-1]:.0f} vs 2[1 + 0.996 (ka)^(-2/3)]", sig_hs[-1], asym, 5e-3)

# %% [markdown]
# ## Check 7: the Ramsauer-Townsend minimum of argon
#
# Below about 1 eV an electron sees a noble-gas atom mainly through the
# polarisation potential V = -alpha_d e^2 / (8 pi eps0 r^4).  Model: cut the
# r^-4 tail off smoothly at a radius d (a Buckingham potential),
#
#     U(r) = -alpha_d / (r^2 + d^2)^2      (atomic units: bohr, U in bohr^-2),
#
# with the measured polarisability of argon, and fix d by the measured
# scattering length.  The model then predicts where delta_0 returns to a
# multiple of pi.  Because the potential falls off only as r^-4, the
# low-energy expansions are those of modified effective-range theory
# (README eq. 6.8), which the numerics must reproduce.

# %%
print("Check 7: Ramsauer-Townsend minimum, electron on argon (atomic units)")
a0 = const.physical_constants["Bohr radius"][0] * 1e10     # Bohr radius [angstrom]
Ry = const.physical_constants["Rydberg constant times hc in eV"][0]   # [eV]
alpha_Ar = 11.08                                           # polarisability of Ar [bohr^3]
A_Ar = -1.45                                               # e-Ar scattering length [bohr]
r_m, n_m = 1000.0, 50000                                   # matching radius [bohr], steps


def U_pol(d):
    return lambda r: -alpha_Ar / (r**2 + d**2) ** 2


def scattering_length_pol(d):
    """Zero-energy scattering length [bohr], with the r > r_m tail added to first order."""
    k0 = np.array([1e-6])
    a_m = -np.tan(numerov_phase(U_pol(d), k0, 0, r_m, n_m)[0]) / k0[0]
    return a_m - alpha_Ar * (1.0 / r_m - a_m / r_m**2 + a_m**2 / (3.0 * r_m**3))


d_Ar = brentq(lambda d: scattering_length_pol(d) - A_Ar, 1.0, 1.2)   # cut-off [bohr]
print(f"  cut-off radius fitted to the scattering length: d = {d_Ar:.4f} bohr")

# modified effective-range theory at very low k
k_s = np.array([0.003])                                    # [1/bohr]
t0 = np.tan(numerov_phase(U_pol(d_Ar), k_s, 0, r_m, n_m))[0]
mert0 = -A_Ar * k_s[0] - np.pi * alpha_Ar * k_s[0] ** 2 / 3.0
report("tan(delta_0) vs -A k - pi alpha k^2/3 at k = 0.003", t0 / mert0, 1.0, 5e-3)
k_p = np.array([0.02])
for ell in (1, 2, 3):
    tl = np.tan(numerov_phase(U_pol(d_Ar), k_p, ell, r_m, n_m))[0]
    born = np.pi * alpha_Ar * k_p[0] ** 2 / ((2 * ell + 3) * (2 * ell + 1) * (2 * ell - 1))
    report(f"tan(delta_{ell}) / [pi alpha k^2/((2l+3)(2l+1)(2l-1))] at k = 0.02", tl / born, 1.0, 0.05 if ell == 1 else 0.01)

E_rt = np.linspace(0.005, 3.0, 600)                        # electron energy [eV]
k_rt = np.sqrt(E_rt / Ry)                                  # wavenumber [1/bohr]
d_rt = np.array([numerov_phase(U_pol(d_Ar), k_rt, ell, r_m, n_m) for ell in range(6)])
ells = np.arange(6)[:, None]
part = 4.0 * np.pi / k_rt**2 * (2 * ells + 1) * np.sin(d_rt) ** 2 * a0**2   # [angstrom^2]
sig_rt = part.sum(axis=0)
i_min = np.argmin(sig_rt)
i_zero = np.where(np.diff(np.sign(d_rt[0])) < 0)[0][0]     # delta_0 falls through 0 (mod pi)
E_zero = np.interp(0.0, -d_rt[0][i_zero : i_zero + 2], E_rt[i_zero : i_zero + 2])
E_mert = Ry * (3.0 * A_Ar / (np.pi * alpha_Ar)) ** 2       # zero of the two-term expansion [eV]
sig_zero_E = 4.0 * np.pi * (A_Ar * a0) ** 2                # 4 pi A^2 [angstrom^2]
print(f"  sigma(E->0) = 4 pi A^2 = {sig_zero_E:.2f} A^2")
print(f"  delta_0 = 0 (mod pi) at E = {E_zero:.3f} eV   (two-term MERT estimate {E_mert:.3f} eV)")
print(f"  total cross section minimum {sig_rt[i_min]:.2f} A^2 at E = {E_rt[i_min]:.3f} eV; "
      f"of which l=0: {part[0, i_min]:.2f}, l=1: {part[1, i_min]:.2f}, l=2: {part[2, i_min]:.3f} A^2")
print(f"  sigma at 3 eV = {sig_rt[-1]:.1f} A^2")
assert 0.1 < E_zero < 0.6
assert sig_rt[i_min] < 0.2 * sig_zero_E and sig_rt[i_min] < 0.1 * sig_rt[-1]
assert part[0, i_zero] < 1e-3 * sig_zero_E
print("  minimum is > 5x below sigma(0) and > 10x below sigma(3 eV)                   PASS")

# %% [markdown]
# ## Figures

# %%
fig, axes = plt.subplots(1, 3, figsize=(15, 4.4))

ax = axes[0]
ka_plot = np.linspace(0.01, 8.0, 400)
for ell in range(5):
    exact = np.arctan(spherical_jn(ell, ka_plot) / spherical_yn(ell, ka_plot))
    cont = 0.5 * np.unwrap(2.0 * exact)
    cont -= np.round(cont[0] / np.pi) * np.pi
    ax.plot(ka_plot, cont, label=f"$\\ell={ell}$")
    ks = np.linspace(0.5, 7.5, 8)
    num = numerov_phase(lambda r: 0.0 * r, ks, ell, 3.0, 2000, r_min=1.0)
    ref_s = np.interp(ks, ka_plot, cont)
    ax.plot(ks, ref_s + mod_pi(num - ref_s), "k.", ms=5)
ax.set_xlabel("$ka$")
ax.set_ylabel("$\\delta_\\ell$ (rad)")
ax.set_title("Hard sphere: analytic (lines), Numerov (dots)")
ax.legend(fontsize=8)

ax = axes[1]
ax.loglog(ka_grid, sig_hs, "C0")
ax.axhline(4.0, color="gray", ls=":", lw=1)
ax.axhline(2.0, color="gray", ls=":", lw=1)
ax.text(0.012, 4.25, "$4\\pi a^2$ (s-wave, four times geometric)", fontsize=8)
ax.text(0.012, 1.72, "$2\\pi a^2$ (geometric + shadow)", fontsize=8)
ax.set_ylim(1.5, 5.0)
ax.set_yticks([2, 3, 4, 5])
ax.set_yticklabels(["2", "3", "4", "5"])
ax.set_xlabel("$ka$")
ax.set_ylabel("$\\sigma_{\\rm tot}/\\pi a^2$")
ax.set_title("Hard-sphere total cross section")

ax = axes[2]
for K0R, (nb, delta) in lev_curves.items():
    ax.semilogx(k_lev, delta / np.pi, label=f"$K_0R={K0R}$, $n_b={nb}$")
ax.set_xlabel("$kR$")
ax.set_ylabel("$\\delta_0/\\pi$")
ax.set_title("Levinson: $\\delta_0(0)-\\delta_0(\\infty)=n_b\\pi$")
ax.set_xlim(2e-3, 400)
ax.legend(fontsize=8)
fig.tight_layout()
fig.savefig(FIG / "phase_shifts_checks.png", dpi=150, bbox_inches="tight")
plt.close(fig)

fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))
ax = axes[0]
for ell in range(3):
    ax.plot(E_rt, d_rt[ell], label=f"$\\delta_{ell}$ (mod $\\pi$)")
ax.plot(E_rt, np.arctan(-A_Ar * k_rt - np.pi * alpha_Ar * k_rt**2 / 3.0), "k:", lw=1,
        label="$\\delta_0$, two-term MERT")
ax.axhline(0.0, color="gray", lw=0.8)
ax.axvline(E_zero, color="gray", ls="--", lw=1)
ax.set_xlim(0, 3)
ax.set_xlabel("electron energy (eV)")
ax.set_ylabel("phase shift (rad)")
ax.set_title("e$^-$ + Ar model: $\\delta_0$ crosses zero at %.2f eV" % E_zero)
ax.legend(fontsize=8)
ax = axes[1]
ax.semilogy(E_rt, sig_rt, "k", lw=2, label="total")
for ell in range(3):
    ax.semilogy(E_rt, part[ell], label=f"$\\ell={ell}$")
ax.axhline(sig_zero_E, color="gray", ls=":", lw=1)
ax.text(1.9, sig_zero_E * 1.12, "$4\\pi A^2$", fontsize=8)
ax.set_ylim(1e-2, 4e1)
ax.set_xlim(0, 3)
ax.set_xlabel("electron energy (eV)")
ax.set_ylabel("cross section ($\\mathrm{\\AA}^2$)")
ax.set_title("Ramsauer-Townsend minimum")
ax.legend(fontsize=8)
fig.tight_layout()
fig.savefig(FIG / "ramsauer_townsend.png", dpi=150, bbox_inches="tight")
plt.close(fig)

print("All checks passed. Figures: phase_shifts_checks.png, ramsauer_townsend.png")
