"""Radial Schrodinger solver, checked on four exactly solvable central potentials.

What it computes
----------------
The reduced radial equation (README eq. 1.3)

    -(hbar^2/2m) u'' + [V(r) + hbar^2 l(l+1)/(2 m r^2)] u = E u,   u(0) = 0,

is discretised with second-order central differences on a uniform grid
r_i = i h, i = 1..N.  The Hamiltonian is then a real symmetric tridiagonal
matrix whose lowest eigenpairs come from scipy.linalg.eigh_tridiagonal.
Two grids (h and h/2) are combined by Richardson extrapolation, which removes
the leading O(h^2) error.

Checks (all asserted)
---------------------
1. Hydrogen: E_n = -E_h/(2 n^2) (eq. 4.4) for n <= 4, and the expectation values
   <r>, <1/r>, <1/r^2>, <1/r^3> of eqs. (4.8)-(4.11).
2. Infinite spherical well: E_nl = hbar^2 z_nl^2 / (2 m a^2) with z_nl the zeros
   of the spherical Bessel function j_l (eq. 2.2).
3. Isotropic oscillator: E = hbar omega (2 n_r + l + 3/2) (eq. 3.2).
4. Deuteron as a finite spherical well: the depth V0 that binds the n-p system
   by 2.2246 MeV for a well radius of 2.1 fm (Worked example 1), and the
   probability of finding the nucleons outside the well, from the analytic
   matching condition (eq. 2.3) and again from the numerical eigenfunction.

It also draws the mode diagram of the homogeneous sphere: zeros of j_l for the
quantum well (Dirichlet wall) against the toroidal free oscillations of a
homogeneous elastic sphere (traction-free surface), which use the same radial
functions with a different boundary condition.

Units: parts 1-3 are dimensionless (atomic units for hydrogen, well units and
oscillator units for the others).  Part 4 is in MeV and fm.

Expected run time: a few seconds.
"""

# %%
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import constants as const
from scipy.linalg import eigh_tridiagonal
from scipy.optimize import brentq
from scipy.special import eval_genlaguerre, factorial, spherical_jn

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)

# %% [markdown]
# ## The solver
#
# In units where hbar^2/m = 1 the radial equation is
# -u''/2 + [V(r) + l(l+1)/(2 r^2)] u = E u.  Central differences give a
# tridiagonal matrix with diagonal 1/h^2 + V_eff(r_i) and off-diagonal
# -1/(2 h^2).  Dropping the points r = 0 and r = r_max imposes u = 0 there.


# %%
def radial_eigs(V, l, r_max, n_points, n_states):
    """Lowest eigenpairs of the radial equation with hbar^2/m = 1.

    V        : callable, potential energy V(r) in the chosen energy unit
    l        : orbital angular momentum quantum number (dimensionless)
    r_max    : outer wall radius, u(r_max) = 0 (chosen length unit)
    n_points : number of interior grid points (dimensionless)
    n_states : number of eigenpairs wanted (dimensionless)
    Returns (E, r, u): energies, grid, and u(r) normalised so sum(u^2) h = 1.
    """
    h = r_max / (n_points + 1)  # grid spacing (length unit)
    r = h * np.arange(1, n_points + 1)  # interior grid points (length unit)
    diag = 1.0 / h**2 + V(r) + 0.5 * l * (l + 1) / r**2  # energy unit
    off = -0.5 / h**2 * np.ones(n_points - 1)  # energy unit
    E, u = eigh_tridiagonal(diag, off, select="i", select_range=(0, n_states - 1))
    u = u / np.sqrt(h)  # normalise: integral of u^2 dr = 1
    return E, r, u


def richardson(V, l, r_max, n_points, n_states):
    """Energies extrapolated to h -> 0 from grids with spacing h and h/2.

    The discretisation error is c h^2 + O(h^4), so (4 E(h/2) - E(h)) / 3
    cancels the leading term.  Grid sizes N and 2N+1 give exactly h and h/2.
    """
    E1, _, _ = radial_eigs(V, l, r_max, n_points, n_states)
    E2, r, u = radial_eigs(V, l, r_max, 2 * n_points + 1, n_states)
    return (4.0 * E2 - E1) / 3.0, r, u


# %% [markdown]
# ## 1. Hydrogen in atomic units
#
# Length unit a_0, energy unit E_h, V(r) = -1/r.  The exact spectrum is
# E_n = -1/(2 n^2) with n = n_r + l + 1.

# %%
R_MAX_H = 120.0  # outer wall (a_0); far outside the n = 4 orbitals
N_H = 12000  # coarse-grid points; h = 0.01 a_0


def coulomb(r):
    """Coulomb potential energy in Hartree, r in Bohr radii."""
    return -1.0 / r


print("Hydrogen energies (Hartree): numerical vs -1/(2 n^2)")
print(" n  l    E_numeric        E_exact       error")
max_err = 0.0
for l in range(0, 4):
    n_states = 4 - l
    E, r, u = richardson(coulomb, l, R_MAX_H, N_H, n_states)
    for k in range(n_states):
        n = k + l + 1
        exact = -0.5 / n**2
        err = abs(E[k] - exact)
        max_err = max(max_err, err)
        print(f" {n}  {l}  {E[k]: .9f}  {exact: .9f}  {err:.1e}")
# Richardson extrapolation leaves an O(h^4) error; observed about 2e-10 E_h
assert max_err < 2e-9, "hydrogen energies disagree with -1/(2n^2)"

# %% [markdown]
# Expectation values test the eigenfunctions, not just the eigenvalues.
# Exact results (atomic units, Z = 1):
# <r> = [3n^2 - l(l+1)]/2, <1/r> = 1/n^2, <1/r^2> = 1/[n^3 (l+1/2)],
# <1/r^3> = 1/[n^3 l (l+1/2)(l+1)].

# %%
print("\nExpectation values in hydrogen (atomic units), fine grid h = 0.005 a_0")
print(" n  l   <r>       exact     <1/r>     exact     <1/r^2>    exact     <1/r^3>    exact")
for n, l in [(1, 0), (2, 0), (2, 1), (3, 1), (3, 2)]:
    E, r, u = radial_eigs(coulomb, l, R_MAX_H, 2 * N_H + 1, n - l)
    h = r[1] - r[0]  # grid spacing (a_0)
    w = u[:, n - l - 1] ** 2 * h  # probability in each radial cell (dimensionless)
    mean_r = np.sum(w * r)
    mean_inv = np.sum(w / r)
    mean_inv2 = np.sum(w / r**2)
    ex_r = 0.5 * (3 * n**2 - l * (l + 1))
    ex_inv = 1.0 / n**2
    ex_inv2 = 1.0 / (n**3 * (l + 0.5))
    line = (
        f" {n}  {l}  {mean_r:8.5f}  {ex_r:8.5f}  {mean_inv:8.6f}  {ex_inv:8.6f}"
        f"  {mean_inv2:9.6f}  {ex_inv2:9.6f}"
    )
    # single grid, so errors are O(h^2) ~ 1e-5 relative
    assert abs(mean_r - ex_r) < 5e-5 * ex_r
    assert abs(mean_inv - ex_inv) < 5e-5 * ex_inv
    # <1/r^2> for l = 0: the integrand tends to |R(0)|^2 != 0 at the origin and the
    # sum omits the half-weight end point there, so the error is O(h), not O(h^2)
    assert abs(mean_inv2 - ex_inv2) < (2e-2 if l == 0 else 2e-4) * ex_inv2
    if l > 0:
        mean_inv3 = np.sum(w / r**3)
        ex_inv3 = 1.0 / (n**3 * l * (l + 0.5) * (l + 1))
        assert abs(mean_inv3 - ex_inv3) < 2e-3 * ex_inv3
        line += f"  {mean_inv3:9.6f}  {ex_inv3:9.6f}"
    print(line)


# %% [markdown]
# Analytic radial functions (eq. 4.6), used for the figure and as a direct
# check of the numerical eigenfunction.


# %%
def R_nl(n, l, r):
    """Hydrogen radial function R_nl(r) in atomic units (a_0^{-3/2}), Z = 1."""
    rho = 2.0 * r / n
    norm = np.sqrt((2.0 / n) ** 3 * factorial(n - l - 1) / (2.0 * n * factorial(n + l)))
    return norm * np.exp(-rho / 2) * rho**l * eval_genlaguerre(n - l - 1, 2 * l + 1, rho)


E, r, u = radial_eigs(coulomb, 1, R_MAX_H, 2 * N_H + 1, 2)
u31_exact = r * R_nl(3, 1, r)
u31_num = u[:, 1] * np.sign(u[np.argmax(np.abs(u[:, 1])), 1]) * np.sign(
    u31_exact[np.argmax(np.abs(u[:, 1]))]
)
dev = np.max(np.abs(u31_num - u31_exact))
print(f"\nmax |u_31(numeric) - u_31(exact)| = {dev:.1e} a_0^(-1/2)")
assert dev < 1e-4

# %%
fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))
ax = axes[0]
rr = np.linspace(0.05, 25, 2000)  # radius (a_0)
for l, colour in zip(range(3), ["C0", "C1", "C2"]):
    ax.plot(rr, -1 / rr + 0.5 * l * (l + 1) / rr**2, colour, label=rf"$V_{{\rm eff}}$, $\ell={l}$")
for n in range(1, 5):
    ax.axhline(-0.5 / n**2, color="k", lw=0.6, ls=":")
    ax.text(25.3, -0.5 / n**2, f"n={n}", va="center", fontsize=8)
ax.set_ylim(-0.6, 0.25)
ax.set_xlim(0, 25)
ax.set_xlabel(r"$r/a_0$")
ax.set_ylabel(r"energy / $E_h$")
ax.set_title("Effective potential and levels of hydrogen")
ax.legend(loc="lower right", fontsize=8)

ax = axes[1]
for (n, l), ls in zip([(1, 0), (2, 0), (2, 1), (3, 0), (3, 1), (3, 2)], ["-", "-", "--", "-", "--", ":"]):
    ax.plot(rr, (rr * R_nl(n, l, rr)) ** 2, ls, label=f"{n}{'spd'[l]}")
ax.set_xlabel(r"$r/a_0$")
ax.set_ylabel(r"$|u_{n\ell}(r)|^2\ a_0$")
ax.set_title("Radial probability densities")
ax.legend(fontsize=8)
fig.tight_layout()
fig.savefig(FIG / "hydrogen_radial.png", dpi=150, bbox_inches="tight")
plt.close(fig)

# %% [markdown]
# ## 2. Infinite spherical well and the zeros of j_l
#
# Units: length a (well radius), energy hbar^2/(m a^2).  Then
# E_nl = z_nl^2 / 2, where j_l(z_nl) = 0.


# %%
def bessel_zeros(func, l, n_zeros, x_max=40.0):
    """First n_zeros positive roots of func(l, x), found by bracketing on a fine grid."""
    x = np.linspace(1e-6, x_max, 40001)
    f = func(l, x)
    roots = []
    for i in np.nonzero(np.sign(f[:-1]) * np.sign(f[1:]) < 0)[0]:
        root = brentq(lambda t: func(l, t), x[i], x[i + 1])
        if root > 0.5:  # skip the trivial behaviour at the origin
            roots.append(root)
        if len(roots) == n_zeros:
            break
    return np.array(roots)


def dirichlet(l, x):
    """Quantum well with a hard wall: j_l(x) = 0."""
    return spherical_jn(l, x)


def traction_free(l, x):
    """Toroidal modes of a homogeneous elastic sphere: d/dr [j_l(kr)/r] = 0 at r = a.

    Using j_l' = (l/x) j_l - j_{l+1}, the condition is (l-1) j_l(x) - x j_{l+1}(x) = 0.
    """
    return (l - 1) * spherical_jn(l, x) - x * spherical_jn(l + 1, x)


def free_particle(r):
    """V = 0 inside the well."""
    return np.zeros_like(r)


print("\nInfinite spherical well: z_nl from the solver vs zeros of j_l")
print(" l  n   z_numeric    z_exact")
well_err = 0.0
for l in range(0, 4):
    E, _, _ = richardson(free_particle, l, 1.0, 2000, 3)
    z_num = np.sqrt(2 * E)
    z_ex = bessel_zeros(dirichlet, l, 3)
    for k in range(3):
        print(f" {l}  {k + 1}  {z_num[k]:10.6f}  {z_ex[k]:10.6f}")
    well_err = max(well_err, np.max(np.abs(z_num - z_ex)))
assert well_err < 1e-5, "spherical-well levels disagree with Bessel zeros"
assert abs(bessel_zeros(dirichlet, 0, 1)[0] - np.pi) < 1e-10  # z_10 = pi exactly

# %% [markdown]
# Mode diagram: the same picture a seismologist draws as frequency against
# angular degree.  For the well, E is proportional to z^2; for toroidal modes of
# a homogeneous sphere of shear speed beta, omega = beta z / a.

# %%
fig, ax = plt.subplots(figsize=(6.4, 4.6))
ls_ = np.arange(0, 9)
for l in ls_:
    zq = bessel_zeros(dirichlet, l, 4)
    ax.plot([l] * len(zq), zq, "o", color="C0", label="quantum well: $j_\\ell(z)=0$" if l == 0 else None)
    if l >= 1:
        zt = bessel_zeros(traction_free, l, 4)
        zt = zt[zt > 1.0]
        ax.plot(
            [l + 0.15] * len(zt),
            zt,
            "s",
            color="C3",
            mfc="none",
            label="elastic sphere, toroidal: traction-free" if l == 1 else None,
        )
ax.plot(ls_, ls_ + 0.5, "k--", lw=0.8, label=r"$z=\ell+\frac{1}{2}$ (turning point at the surface)")
ax.set_xlabel(r"angular degree $\ell$")
ax.set_ylabel(r"$z = ka$")
ax.set_title("Modes of a homogeneous sphere")
ax.legend(fontsize=8, loc="upper left")
fig.tight_layout()
fig.savefig(FIG / "sphere_modes.png", dpi=150, bbox_inches="tight")
plt.close(fig)

# %% [markdown]
# ## 3. Isotropic oscillator
#
# Units: length sqrt(hbar/(m omega)), energy hbar omega.  V = r^2/2 and
# E = 2 n_r + l + 3/2.


# %%
def oscillator(r):
    """Isotropic oscillator potential energy in units of hbar omega."""
    return 0.5 * r**2


print("\nIsotropic oscillator: E/(hbar omega) vs 2 n_r + l + 3/2")
osc_err = 0.0
for l in range(0, 4):
    E, _, _ = richardson(oscillator, l, 12.0, 3000, 3)
    exact = 2 * np.arange(3) + l + 1.5
    osc_err = max(osc_err, np.max(np.abs(E - exact)))
    print(f" l={l}: ", np.round(E, 7), " exact ", exact)
assert osc_err < 1e-6, "oscillator levels disagree"

# %% [markdown]
# ## 4. The deuteron as a finite spherical well (Worked example 1)
#
# Given the measured binding energy B and an assumed range a, the s-wave
# matching condition K cot(K a) = -kappa fixes the depth V0.

# %%
MEV = const.e * 1e6  # J per MeV
HBARC = const.hbar * const.c / MEV * 1e15  # hbar c (MeV fm)
MP = const.physical_constants["proton mass energy equivalent in MeV"][0]  # MeV
MN = const.physical_constants["neutron mass energy equivalent in MeV"][0]  # MeV
MD = const.physical_constants["deuteron mass energy equivalent in MeV"][0]  # MeV
B_D = MP + MN - MD  # deuteron binding energy (MeV)
M_RED = MP * MN / (MP + MN)  # reduced mass energy (MeV)
A_WELL = 2.1  # assumed well radius (fm)
KAPPA = np.sqrt(2 * M_RED * B_D) / HBARC  # exterior decay constant (1/fm)


def matching(V0):
    """K cot(K a) + kappa, zero at the correct depth V0 (MeV)."""
    K = np.sqrt(2 * M_RED * (V0 - B_D)) / HBARC  # interior wavenumber (1/fm)
    return K / np.tan(K * A_WELL) + KAPPA


V0_MIN = (np.pi * HBARC) ** 2 / (8 * M_RED * A_WELL**2)  # threshold depth for a bound state (MeV)
V0 = brentq(matching, V0_MIN + B_D + 1e-6, 4 * V0_MIN)  # depth giving binding B_D (MeV)
K_IN = np.sqrt(2 * M_RED * (V0 - B_D)) / HBARC  # interior wavenumber (1/fm)
# Probability outside the well, from the analytic interior and exterior solutions
inside = A_WELL / 2 - np.sin(2 * K_IN * A_WELL) / (4 * K_IN)
outside = np.sin(K_IN * A_WELL) ** 2 / (2 * KAPPA)
P_OUT = outside / (inside + outside)

print(f"\nDeuteron: B = {B_D:.4f} MeV, reduced mass = {M_RED:.3f} MeV/c^2")
print(f"  decay length 1/kappa      = {1 / KAPPA:.3f} fm")
print(f"  threshold depth           = {V0_MIN:.2f} MeV")
print(f"  required depth V0         = {V0:.2f} MeV")
print(f"  K a                       = {K_IN * A_WELL:.4f} rad  (pi/2 = {np.pi / 2:.4f})")
print(f"  probability outside well  = {P_OUT:.3f}")

# Verify with the numerical solver: hbar^2/m_red = HBARC^2/M_RED in MeV fm^2.
SCALE = HBARC**2 / M_RED  # hbar^2 / reduced mass (MeV fm^2)


def well_scaled(r):
    """Square well in units where hbar^2/m = 1 (energies divided by SCALE).

    The grid is chosen so that r = a is a grid point, where V takes the mean of
    its two one-sided values; this keeps the discretisation error O(h^2).
    """
    V = np.where(r < A_WELL, -V0 / SCALE, 0.0)
    V[np.isclose(r, A_WELL)] = -0.5 * V0 / SCALE
    return V


R_MAX_D = 30 * A_WELL  # outer wall (fm), about 15 decay lengths
N_D = 30 * 1000 - 1  # interior points; h = a/1000 so r = a is on the grid
E_num, r_d, u_d = radial_eigs(well_scaled, 0, R_MAX_D, N_D, 1)
print(f"  solver binding energy     = {-E_num[0] * SCALE:.4f} MeV")
assert abs(-E_num[0] * SCALE - B_D) < 1e-4, "deuteron well does not reproduce B"
# Outside probability from the numerical eigenfunction (trapezoid: half weight at r = a)
h_d = r_d[1] - r_d[0]  # grid spacing (fm)
prob_d = u_d[:, 0] ** 2 * h_d  # probability per radial cell (dimensionless)
at_wall = np.isclose(r_d, A_WELL)
P_OUT_NUM = prob_d[r_d > A_WELL + 0.5 * h_d].sum() + 0.5 * prob_d[at_wall].sum()
print(f"  solver probability outside = {P_OUT_NUM:.4f}  (analytic {P_OUT:.4f})")
assert abs(P_OUT_NUM - P_OUT) < 1e-3, "outside probability: solver and analytic matching disagree"
assert abs(V0 - 33.73) < 0.02 and abs(P_OUT - 0.628) < 2e-3  # numbers quoted in Worked example 1

print("\nAll checks passed.")
