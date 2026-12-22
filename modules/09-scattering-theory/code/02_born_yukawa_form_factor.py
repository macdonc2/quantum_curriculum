"""
Module 09, script 2: the Born approximation against exact results, and form factors.

What it computes
----------------
Part A.  Scattering by a Yukawa potential.  In units of the screening length
1/mu the reduced potential is

    U(r) = 2 m V(r) / hbar^2 = g exp(-r) / r,        g > 0 repulsive, g < 0 attractive.

The first Born amplitude is f_B = -g / (q^2 + 1), q = 2 k sin(theta/2)   (README 3.4)
and the Born total cross section is sigma_B = 4 pi g^2 / (4 k^2 + 1)     (README 3.5).
Exact results come from Numerov integration of the radial equation (5.2),
phase shifts from the matching (5.3), cross sections from (5.5) and (5.6).

Part B.  The Born series at zero energy.  The s-wave Lippmann-Schwinger
equation at k = 0 is u(r) = r - int_0^inf min(r, r') U(r') u(r') dr'; its
iteration is the Born series for the scattering length.  The series converges
only if the largest eigenvalue of the kernel has modulus below 1.

Part C.  Form factors F(q) = int rho(r) exp(-i q.r) d^3r (README 4.2) of a
uniform sphere, an exponential distribution and the Fermi distribution of
lead-208.

Self-checks (asserted)
----------------------
1. Born phase shifts (5.11) of the Yukawa potential in closed form (l = 0) and
   by quadrature (l > 0) agree with Numerov at weak coupling.
2. The partial-wave sum of Born phase shifts reproduces -g/(q^2 + 1).
3. Exact total cross section -> Born when |g| << 1 (within 25 % at all k for
   |g| = 0.2) and when k >> |g| (within 0.02 |g| at k = 8 mu); at low energy
   it exceeds Born by a factor > 30 for g = -1.5 and falls below a quarter of
   Born for g = +3.
4. Optical theorem at second order: Im f(0) -> k sigma_B / 4 pi as g -> 0,
   although the first Born amplitude itself is real.  The limit is taken by
   Richardson extrapolation in g and must equal 1 to 5e-4.
5. Zero-energy bound state of the attractive Yukawa potential at g = -1.6798.
6. Born series for the scattering length: a = g - g^2/2 + ..., convergent for
   |g| < 1.6798 and divergent beyond it, for either sign of g.
7. Form factors: uniform sphere 3 j1(qR)/(qR); exponential -> dipole;
   <r^2> = -6 dF/d(q^2) at q = 0; rms charge radius of Pb-208.

Expect: every check prints PASS; two figures are written to ../figures.
Run time: about 5 seconds.
"""

# %%
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import eval_legendre, spherical_jn, spherical_yn

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)


def report(name, value, target, tol):
    """Print a comparison and assert |value - target| <= tol."""
    err = float(np.max(np.abs(np.asarray(value) - np.asarray(target))))
    assert err <= tol, f"{name}: error {err} exceeds {tol}"
    print(f"  {name:<62s} max err = {err:9.2e}  (tol {tol:.1e})  PASS")


# %% [markdown]
# ## Phase shifts of the Yukawa potential for many l and k at once
#
# Lengths are in units of 1/mu, wavenumbers in units of mu.  The integrator is
# the Numerov scheme of script 01, vectorised over both l (rows) and k
# (columns).  The 1/r singularity is handled by starting from the series
# u = r^(l+1) [1 + g r / (2l + 2) + ...].


# %%
def yukawa_phases(g, k, lmax, r_max=40.0, n=16000):
    """Phase shifts delta_l(k), shape (lmax+1, len(k)), each in (-pi/2, pi/2].

    g     : coupling of U = g exp(-r)/r                [dimensionless]
    k     : wavenumbers                                 [mu]
    lmax  : largest orbital quantum number              [-]
    r_max : matching radius                             [1/mu]
    n     : number of grid intervals                    [-]
    """
    k = np.atleast_1d(np.asarray(k, dtype=float))[None, :]
    ell = np.arange(lmax + 1, dtype=float)[:, None]
    h = r_max / n                                    # grid step [1/mu]
    r = h * np.arange(n + 1)                         # radial grid [1/mu]
    Ur = np.zeros(n + 1)
    Ur[1:] = g * np.exp(-r[1:]) / r[1:]              # reduced potential [mu^2]
    inv_r2 = np.zeros(n + 1)
    inv_r2[1:] = 1.0 / r[1:] ** 2

    def f(j):                                        # Numerov weight at grid point j
        return 1.0 + h**2 * (k**2 - Ur[j] - ell * (ell + 1) * inv_r2[j]) / 12.0

    c1 = g / (2.0 * (ell + 1))                       # series coefficient [mu]
    u_prev = (1.0 + c1 * h) * np.ones_like(k)        # u(h) / h^(l+1)
    u_curr = 2.0 ** (ell + 1) * (1.0 + 2.0 * c1 * h) * np.ones_like(k)
    f_prev, f_curr = f(1), f(2)
    u_mark = None
    for j in range(2, n):
        f_next = f(j + 1)
        u_next = ((12.0 - 10.0 * f_curr) * u_curr - f_prev * u_prev) / f_next
        u_prev, u_curr = u_curr, u_next
        f_prev, f_curr = f_curr, f_next
        if j == n - 41:
            u_mark = u_curr.copy()                   # u at grid point n-40
        if j % 8 == 0:                               # rescale rows that have grown
            big = np.abs(u_curr).max(axis=1, keepdims=True) > 1e150
            if big.any():
                s = np.where(big, 1e-150, 1.0)
                u_prev, u_curr = u_prev * s, u_curr * s
                if u_mark is not None:
                    u_mark = u_mark * s
    r1, r2 = r[n - 40], r[n]                         # matching radii [1/mu]
    G = u_curr / u_mark
    out = np.empty_like(G)
    for i in range(lmax + 1):
        kk = k[0]
        j1, j2 = kk * r1 * spherical_jn(i, kk * r1), kk * r2 * spherical_jn(i, kk * r2)
        n1, n2 = kk * r1 * spherical_yn(i, kk * r1), kk * r2 * spherical_yn(i, kk * r2)
        out[i] = np.arctan((G[i] * j1 - j2) / (G[i] * n1 - n2))
    return out


def born_phase(g, k, ell):
    """First Born phase shift (README 5.11): tan(delta_l) = -k int U j_l^2 r^2 dr."""
    if ell == 0:
        return np.arctan(-g * np.log1p(4.0 * k**2) / (4.0 * k))
    val = quad(lambda r: np.exp(-r) * r * spherical_jn(ell, k * r) ** 2, 0.0, 60.0, limit=400)[0]
    return np.arctan(-g * k * val)


def sigma_total(delta, k):
    """Total cross section (README 5.6) in units of 1/mu^2; delta has shape (L, K)."""
    ell = np.arange(delta.shape[0])[:, None]
    return 4.0 * np.pi / k**2 * np.sum((2 * ell + 1) * np.sin(delta) ** 2, axis=0)


def amplitude(delta, k, cos_theta):
    """f(theta) from (README 5.5) for one k; delta has shape (L,). Units 1/mu."""
    ell = np.arange(delta.shape[0])
    coef = (2 * ell + 1) * np.exp(1j * delta) * np.sin(delta) / k
    return np.sum(coef[:, None] * eval_legendre(ell[:, None], cos_theta[None, :]), axis=0)


def sigma_born(g, k):
    """Born total cross section (README 3.5), units 1/mu^2."""
    return 4.0 * np.pi * g**2 / (4.0 * k**2 + 1.0)


# %% [markdown]
# ## Check 1: Born phase shifts at weak coupling

# %%
print("Check 1: Born phase shifts of a weak Yukawa potential, g = 0.01")
g_weak = 0.01
k_chk = np.array([0.3, 1.0, 3.0])
d_num = yukawa_phases(g_weak, k_chk, 4)
for ell in range(5):
    d_born = np.array([born_phase(g_weak, kk, ell) for kk in k_chk])
    # the neglected second-order term is O(g^2); compare relative to the Born value
    report(f"l = {ell}: delta_l(Numerov)/delta_l(Born) - 1", d_num[ell] / d_born, 1.0, 1.5e-2)

# %% [markdown]
# ## Check 2: the partial-wave sum of Born phase shifts is the Born amplitude

# %%
print("Check 2: sum over l of (2l+1) delta_l^B P_l / k  vs  -g/(q^2+1), k = 1.5")
k2 = 1.5
ct = np.linspace(-1.0, 1.0, 9)                       # cos(theta)
tanB = np.array([np.tan(born_phase(1.0, k2, ell)) for ell in range(40)])   # per unit g
ell_arr = np.arange(40)
f_sum = np.sum(((2 * ell_arr + 1) * tanB / k2)[:, None] * eval_legendre(ell_arr[:, None], ct[None, :]), axis=0)
f_closed = -1.0 / (2.0 * k2**2 * (1.0 - ct) + 1.0)
report("partial-wave Born sum vs closed form (per unit g)", f_sum, f_closed, 1e-7)

# %% [markdown]
# ## Check 3: exact against Born total cross sections

# %%
print("Check 3: exact / Born total cross section")
k_grid = np.concatenate([np.linspace(0.05, 1.0, 20), np.linspace(1.25, 8.0, 28)])   # [mu]
LMAX = 110                                            # enough for k = 8 (delta_l ~ 1e-7 beyond)
couplings = [0.2, -0.2, 1.0, -1.0, 3.0, -1.5]
ratio = {}
phases = {}
for g in couplings:
    d = yukawa_phases(g, k_grid, LMAX)
    phases[g] = d
    ratio[g] = sigma_total(d, k_grid) / sigma_born(g, k_grid)
    print(f"  g = {g:+.1f}: sigma/sigma_B = {ratio[g][0]:8.3f} at k = {k_grid[0]:.2f}, "
          f"{ratio[g][19]:6.3f} at k = 1, {ratio[g][-1]:6.4f} at k = {k_grid[-1]:.0f}")
for g in (0.2, -0.2):
    # README Section 3.2: "within 25 % at all energies" for |g| = 0.2
    report(f"g = {g:+.1f}: |sigma/sigma_B - 1| at all k", ratio[g], 1.0, 0.25)
for g in couplings:
    # the leading correction at high energy is of relative order g mu / k
    report(f"g = {g:+.1f}: |sigma/sigma_B - 1| at k = 8", ratio[g][-1], 1.0, 0.02 * abs(g))
assert ratio[-1.5][0] > 30.0, "near-threshold attraction should exceed Born by a large factor"
assert ratio[3.0][0] < 0.25, "strong repulsion should fall well below Born at low energy"
assert ratio[-1.0][0] > 1.0 > ratio[1.0][0]
print(f"  low-energy failure: g = -1.5 exceeds Born by x{ratio[-1.5][0]:.0f}; g = +3 is x{ratio[3.0][0]:.3f} of Born   PASS")

# %% [markdown]
# ## Check 4: the optical theorem needs the second Born term
#
# The first Born amplitude is real, so Im f_B(0) = 0 while sigma_B > 0.  The
# exact amplitude obeys Im f(0) = k sigma / 4 pi; to lowest order in g the
# right-hand side is k sigma_B / 4 pi, of order g^2.

# %%
print("Check 4: Im f(0) / (k sigma_B / 4 pi) -> 1 as g -> 0  (k = 1)")
k4 = np.array([1.0])
r4_all = []                                           # ratios at successively quartered g
for g in (0.2, 0.05, 0.0125):
    d = yukawa_phases(g, k4, 40)[:, 0]
    im_f0 = amplitude(d, 1.0, np.array([1.0])).imag[0]
    r4 = im_f0 / (1.0 * sigma_born(g, 1.0) / (4.0 * np.pi))
    r4_all.append(r4)
    print(f"  g = {g:<7}: ratio = {r4:.5f}")
report("ratio at g = 0.0125", r4, 1.0, 1e-2)
# The deviation from 1 is the third-order term, linear in g.  Removing it by
# Richardson extrapolation between g = 0.05 and g = 0.0125 isolates the
# second-order statement Im f^(2)(0) = k sigma_B / 4 pi itself.
r4_extrap = (4.0 * r4_all[2] - r4_all[1]) / 3.0
report("ratio extrapolated to g = 0 (second Born term alone)", r4_extrap, 1.0, 5e-4)

# %% [markdown]
# ## Check 5: where the attractive Yukawa potential first binds
#
# The scattering length diverges when a zero-energy s-wave bound state
# appears.  It is computed here from the zero-energy solution on a grid.

# %%
print("Check 5: zero-energy bound state of the attractive Yukawa potential")
N0, RM0 = 2000, 40.0                                  # grid points, cut-off [1/mu]
r0 = (np.arange(N0) + 0.5) * RM0 / N0                 # midpoint grid [1/mu]
w0 = RM0 / N0                                         # quadrature weight [1/mu]
shape0 = np.exp(-r0) / r0                             # U(r)/g  [mu^2]
kernel0 = -np.minimum.outer(r0, r0) * shape0[None, :] * w0   # M/g for u = r + M u


def scattering_length(g):
    """a = int r U u dr with u solving the zero-energy Lippmann-Schwinger equation."""
    u = np.linalg.solve(np.eye(N0) - g * kernel0, r0)
    return g * np.sum(r0 * shape0 * u) * w0


g_crit = brentq(lambda g: 1.0 / scattering_length(g), -1.8, -1.5)
report("critical coupling g_c vs -1.6798", g_crit, -1.6798, 2e-3)
# kernel0 = -A D with A = min(r, r') symmetric and D = diag(shape0 w) positive, so it is
# similar to the symmetric matrix -D^(1/2) A D^(1/2): its eigenvalues are real and negative
sqrtD = np.sqrt(shape0 * w0)
eig = np.linalg.eigvalsh(-sqrtD[:, None] * np.minimum.outer(r0, r0) * sqrtD[None, :])
assert np.all(eig < 0.0)
rho_unit = np.max(np.abs(eig))                        # spectral radius per unit |g|
print(f"  all eigenvalues of the kernel are negative: the series in g has its singularities at g < 0 only")
report("spectral radius of the kernel per unit g vs 1/|g_c|", rho_unit, 1.0 / abs(g_crit), 1e-4)

# %% [markdown]
# ## Check 6: the Born series for the scattering length

# %%
print("Check 6: Born series a = a1 + a2 + ... at zero energy")
a_series = {}
for g in (0.05, 1.0, -1.0, 2.5):
    term = r0.copy()                                  # zeroth-order wavefunction u = r
    partial = []
    total = 0.0
    for order in range(1, 31):
        total += g * np.sum(r0 * shape0 * term) * w0  # contribution of this order to a
        partial.append(total)
        term = g * kernel0 @ term                     # next order of the wavefunction
    a_series[g] = (np.array(partial), scattering_length(g))
    print(f"  g = {g:+.2f}: 1st Born {partial[0]:+.4f}, 2nd {partial[1]:+.4f}, 5th {partial[4]:+.4f}, "
          f"30th {partial[29]:+.3e}; exact a = {a_series[g][1]:+.5f}")
p, a_ex = a_series[0.05]
report("g = 0.05: second-order series g - g^2/2", p[1], 0.05 - 0.05**2 / 2.0, 1e-5)
for g in (1.0, -1.0):
    p, a_ex = a_series[g]
    report(f"g = {g:+.1f}: 30-term Born series vs exact a", p[-1], a_ex, 1e-5 * abs(a_ex) + 1e-6)
p, a_ex = a_series[2.5]
assert abs(p[-1]) > 1e3 * abs(a_ex) and abs(a_ex) < 2.5
print("  g = +2.5 (repulsive): the series diverges although a is finite and modest    PASS")

# %% [markdown]
# ## Part C: form factors
#
# For a spherically symmetric density normalised to int rho d^3r = 1,
# F(q) = (4 pi / q) int_0^inf rho(r) sin(q r) r dr.

# %%
print("Check 7: form factors")


def form_factor(rho, q, r_max, n=40000):
    """F(q) of a spherical density rho(r) (any normalisation), by the trapezoid rule."""
    r = np.linspace(0.0, r_max, n + 1)                # radius [fm]
    w = np.full(n + 1, r_max / n)                     # weights [fm]
    w[0] = w[-1] = 0.5 * r_max / n
    dens = rho(r)
    norm = np.sum(4.0 * np.pi * r**2 * dens * w)
    q = np.atleast_1d(q)
    # sin(qr)/(qr) = sinc(qr/pi) in numpy's convention; finite at q = 0
    return (4.0 * np.pi * (r**2 * dens * w)[None, :] * np.sinc(np.outer(q, r) / np.pi)).sum(axis=1) / norm


def rms_radius(rho, r_max, n=40000):
    """Root-mean-square radius [fm] of a spherical density."""
    r = np.linspace(0.0, r_max, n + 1)
    dens = rho(r)
    return np.sqrt(np.trapezoid(r**4 * dens, r) / np.trapezoid(r**2 * dens, r))


q = np.linspace(1e-3, 3.5, 700)                       # momentum transfer / hbar [1/fm]

# (a) uniform sphere
R_u = 7.1                                             # sphere radius [fm]
F_u = form_factor(lambda r: (r < R_u).astype(float), q, R_u, n=71000)
report("uniform sphere: F(q) vs 3 j1(qR)/(qR)", F_u, 3.0 * spherical_jn(1, q * R_u) / (q * R_u), 2e-5)

# (b) exponential density -> dipole form factor, the standard fit to the proton
Lam2 = 0.71 / 0.0389379                               # dipole parameter 0.71 GeV^2 in fm^-2
a_exp = 1.0 / np.sqrt(Lam2)                           # decay length [fm]
F_e = form_factor(lambda r: np.exp(-r / a_exp), q, 30.0 * a_exp)
report("exponential density: F(q) vs (1 + q^2 a^2)^-2", F_e, (1.0 + q**2 * a_exp**2) ** -2, 1e-6)
rms_dipole = np.sqrt(12.0) * a_exp
report("dipole rms radius sqrt(12) a vs numerical [fm]", rms_radius(lambda r: np.exp(-r / a_exp), 40 * a_exp), rms_dipole, 1e-5)
print(f"  dipole with Lambda^2 = 0.71 GeV^2: rms charge radius {rms_dipole:.3f} fm (proton, measured: 0.84 fm)")

# (c) two-parameter Fermi distribution of Pb-208
c_Pb, a_Pb = 6.624, 0.549                             # half-density radius, diffuseness [fm]
rho_Pb = lambda r: 1.0 / (1.0 + np.exp((r - c_Pb) / a_Pb))
rms_Pb = rms_radius(rho_Pb, 20.0)
F_Pb = form_factor(rho_Pb, q, 20.0)
# slope at q -> 0: F = 1 - q^2 <r^2>/6 + q^4 <r^4>/120
q_s = np.array([0.01, 0.02])
F_s = form_factor(rho_Pb, q_s, 20.0)
slope = (1.0 - F_s) / q_s**2
r2_from_F = 6.0 * (4.0 * slope[0] - slope[1]) / 3.0   # Richardson: removes the q^4 term
report("Pb-208: <r^2> from -6 dF/d(q^2) vs direct integral [fm^2]", r2_from_F, rms_Pb**2, 1e-3)
report("Pb-208: rms radius of the Fermi fit vs measured 5.50 fm", rms_Pb, 5.50, 0.05)
R_eq = np.sqrt(5.0 / 3.0) * rms_Pb                    # uniform sphere with the same rms [fm]
i_min = np.where((np.abs(F_Pb[1:-1]) < np.abs(F_Pb[:-2])) & (np.abs(F_Pb[1:-1]) < np.abs(F_Pb[2:])))[0] + 1
q_min = q[i_min]
print(f"  Pb-208 Fermi distribution: rms radius {rms_Pb:.3f} fm; equivalent uniform radius {R_eq:.3f} fm")
print(f"  zeros of F at q = {', '.join(f'{x:.3f}' for x in q_min[:4])} fm^-1; "
      f"uniform sphere of radius R_eq: {', '.join(f'{z / R_eq:.3f}' for z in (4.4934, 7.7253, 10.9041, 14.0662))}")
assert abs(q_min[0] - 4.4934 / R_eq) < 0.08 * q_min[0]
assert abs(q_min[0] - 4.4934 / c_Pb) < 0.03 * q_min[0]
hbarc = 197.327                                       # hbar c [MeV fm]
E_e = 502.0                                           # electron beam energy [MeV]
theta_min = 2.0 * np.degrees(np.arcsin(q_min[:3] * hbarc / (2.0 * E_e)))
print(f"  at {E_e:.0f} MeV the first three minima fall at theta = {', '.join(f'{t:.1f}' for t in theta_min)} degrees")
print("  first minimum within 8 % of 4.493/R_eq and within 3 % of 4.493/c             PASS")

# %% [markdown]
# ## Figures

# %%
fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.4))

ax = axes[0]
for g, style in zip(couplings, ["C0-", "C0--", "C1-", "C1--", "C3-", "C2--"]):
    ax.loglog(k_grid, ratio[g], style, label=f"$g={g:+.1f}$")
ax.axhline(1.0, color="gray", lw=0.8)
ax.set_xlabel("$k/\\mu$")
ax.set_ylabel("$\\sigma_{\\rm exact}/\\sigma_{\\rm Born}$")
ax.set_title("Yukawa: exact total cross section over Born")
ax.legend(fontsize=8, ncol=2)

ax = axes[1]
theta = np.linspace(0.0, np.pi, 181)
for kk, col in ((0.3, "C0"), (2.0, "C1"), (8.0, "C2")):
    ik = np.argmin(np.abs(k_grid - kk))
    kv = k_grid[ik]
    f_ex = amplitude(phases[-1.5][:, ik], kv, np.cos(theta))
    f_b = 1.5 / (4.0 * kv**2 * np.sin(theta / 2) ** 2 + 1.0)
    ax.semilogy(np.degrees(theta), np.abs(f_ex) ** 2, col, label=f"exact, $k/\\mu={kv:.1f}$")
    ax.semilogy(np.degrees(theta), f_b**2, col + "--", lw=1)
ax.set_xlabel("$\\theta$ (degrees)")
ax.set_ylabel("$d\\sigma/d\\Omega$  ($\\mu^{-2}$)")
ax.set_title("$g=-1.5$: exact (solid) and Born (dashed)")
ax.legend(fontsize=8)

ax = axes[2]
orders = np.arange(1, 31)
for g, col in ((1.0, "C1"), (-1.0, "C0"), (2.5, "C3")):
    p, a_ex = a_series[g]
    ax.semilogy(orders, np.abs(p - a_ex), col + "o-", ms=3, label=f"$g={g:+.1f}$, exact $a={a_ex:+.3f}/\\mu$")
ax.set_xlabel("order of the Born series")
ax.set_ylabel("$|a_{\\rm series}-a_{\\rm exact}|\\,\\mu$")
ax.set_title("Born series for the scattering length")
ax.legend(fontsize=8)
fig.tight_layout()
fig.savefig(FIG / "born_vs_exact_yukawa.png", dpi=150, bbox_inches="tight")
plt.close(fig)

fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))
ax = axes[0]
rr = np.linspace(0.0, 11.0, 400)
ax.plot(rr, rho_Pb(rr), "C0", label="Fermi, $c=6.624$ fm, $a=0.549$ fm")
ax.plot(rr, (rr < R_eq) * rho_Pb(0.0) * (np.trapezoid(rr**2 * rho_Pb(rr), rr) / (R_eq**3 / 3.0)) / rho_Pb(0.0),
        "C1--", label=f"uniform sphere, $R={R_eq:.2f}$ fm (same rms)")
ax.set_xlabel("$r$ (fm)")
ax.set_ylabel("$\\rho(r)/\\rho_{\\rm Fermi}(0)$")
ax.set_title("Charge density of $^{208}$Pb (models)")
ax.legend(fontsize=8)
ax = axes[1]
ax.semilogy(q, F_Pb**2, "C0", label="Fermi")
ax.semilogy(q, (3.0 * spherical_jn(1, q * R_eq) / (q * R_eq)) ** 2, "C1--", lw=1, label="uniform sphere")
ax.semilogy(q, np.exp(-(q**2) * rms_Pb**2 / 3.0), "k:", lw=1, label="$\\exp(-q^2\\langle r^2\\rangle/3)$")
ax.set_ylim(1e-12, 2.0)
ax.set_xlabel("$q$ (fm$^{-1}$)")
ax.set_ylabel("$|F(q)|^2$")
ax.set_title("Form factor: diffraction minima measure the radius")
ax.legend(fontsize=8)
fig.tight_layout()
fig.savefig(FIG / "form_factor.png", dpi=150, bbox_inches="tight")
plt.close(fig)

print("All checks passed. Figures: born_vs_exact_yukawa.png, form_factor.png")
