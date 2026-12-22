"""
Module 03, script 2: bound states by finite differences and by Numerov shooting.

What it computes
----------------
Two independent numerical routes to the discrete spectrum of
    -(hbar^2 / 2m) psi'' + V(x) psi = E psi,
and four applications of them.

Equations used (README numbering)
---------------------------------
* infinite well levels:                                      eq. (3.1)
* finite well, even/odd transcendental conditions:           eq. (3.3)
* second-order finite-difference Hamiltonian and its exact
  eigenvalues on the infinite well:                          eqs. (9.1), (9.2)
* Numerov recurrence and node counting (Sturm):              eq. (9.3), section 2
* tunnelling splitting of a symmetric double well:           section 7

Self-checks (asserted)
----------------------
1. infinite well: the tridiagonal eigenvalues equal the closed form (9.2)
   to rounding error and converge to (3.1) as h^2;
2. finite GaAs/AlGaAs quantum well: finite-difference levels agree with the
   roots of the transcendental equations (3.3);
3. node theorem: the n-th computed eigenfunction has exactly n - 1 nodes;
4. Numerov shooting on the Poschl-Teller well V = -V0 / cosh^2(x/w), whose
   levels are known in closed form: fourth-order convergence;
5. square double well: finite-difference doublet splitting agrees with the
   exact even/odd transcendental equations.

It then applies the solver to a quartic model of the ammonia inversion
potential and prints the NH3 and ND3 tunnelling splittings next to the
measured ones (0.79 and 0.053 cm^-1).  The model has no fitted parameter and
the absolute splittings are only expected to agree within a factor of a few,
so the only assertions there are the node counts of the doublet and that the
NH3/ND3 isotope ratio is within a factor 1.5 of the measured 14.9.

Run from the repository root:
    .venv/bin/python modules/03-one-dimensional-systems/code/02_bound_states_numerics.py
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

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)

HBAR = const.hbar  # J s
M_E = const.m_e  # kg
EV = const.e  # J per eV
C2 = HBAR**2 / (2 * M_E) / EV * 1e18  # hbar^2/(2 m_e) in eV nm^2


# %% [markdown]
# ## Finite-difference Hamiltonian
#
# On a uniform grid x_j = x_0 + j h with psi = 0 at both ends, the three-point
# Laplacian turns H into a real symmetric tridiagonal matrix:
# diagonal 2 c / h^2 + V_j, off-diagonal -c / h^2, with c = hbar^2 / (2m).

# %%
def fd_levels(V_interior, h, c, n_levels, vectors=False):
    """Lowest eigenvalues of the tridiagonal Hamiltonian.

    V_interior : potential at the interior grid points (energy units)
    h          : grid spacing (length units)
    c          : hbar^2 / (2m) in energy * length^2
    """
    diag = 2 * c / h**2 + V_interior
    off = -c / h**2 * np.ones(len(V_interior) - 1)
    if vectors:
        E, U = eigh_tridiagonal(diag, off, select="i", select_range=(0, n_levels - 1))
        return E, U / np.sqrt(h)  # normalised so that sum |psi|^2 h = 1
    return eigh_tridiagonal(diag, off, select="i", select_range=(0, n_levels - 1), eigvals_only=True)


def count_nodes(psi):
    """Number of sign changes of a real array, ignoring exponentially small tails."""
    p = psi[np.abs(psi) > 1e-6 * np.max(np.abs(psi))]
    return int(np.sum(p[1:] * p[:-1] < 0))


# %% [markdown]
# ## Check 1: infinite well
#
# The discrete problem is solvable exactly: the eigenvectors are sampled
# sines and E_n = (4c/h^2) sin^2(n pi h / 2L).  Expanding the sine gives the
# continuum value times (1 - (n pi h / L)^2 / 12 + ...): second-order
# convergence, from below.

# %%
L_box = 1.0  # well width, nm
c_e = C2  # hbar^2/(2 m_e), eV nm^2
n = np.arange(1, 6)  # quantum numbers
E_exact = c_e * (n * np.pi / L_box) ** 2  # eq. (3.1), eV
print(f"electron in a {L_box:.0f} nm infinite well: E_1 = {E_exact[0]:.4f} eV")
errs = []
N_grid = [50, 100, 200, 400, 800]  # number of grid intervals
for N in N_grid:
    h = L_box / N  # grid spacing, nm
    E_fd = fd_levels(np.zeros(N - 1), h, c_e, 5)
    E_fd_formula = 4 * c_e / h**2 * np.sin(n * np.pi * h / (2 * L_box)) ** 2  # eq. (9.2)
    assert np.max(np.abs(E_fd - E_fd_formula)) < 1e-9 * E_exact[-1]
    errs.append(abs(E_fd[0] - E_exact[0]) / E_exact[0])
    lead = (np.pi * h / L_box) ** 2 / 12  # predicted leading relative error for n = 1
    print(f"  N = {N:4d}: relative error of E_1 = {errs[-1]:.3e}  (predicted {lead:.3e})")
order_fd = -np.polyfit(np.log(N_grid), np.log(errs), 1)[0]
print(f"  convergence order: {order_fd:.3f} (expected 2)")
assert abs(order_fd - 2) < 0.02

# %% [markdown]
# ## Check 2: a real finite well
#
# An 8 nm GaAs layer between Al(0.3)Ga(0.7)As barriers: V0 = 0.23 eV for
# conduction electrons with m* = 0.067 m_e (uniform mass assumed).

# %%
M_STAR = 0.067  # GaAs conduction-band effective mass, m_e
V0 = 0.23  # well depth, eV
a = 8.0  # well width, nm
c_w = C2 / M_STAR  # hbar^2/(2 m*), eV nm^2
z0 = (a / 2) * np.sqrt(V0 / c_w)  # dimensionless well strength (a/2) sqrt(2 m V0)/hbar
n_bound = int(np.floor(2 * z0 / np.pi)) + 1  # number of bound states
print(f"\nGaAs quantum well: z0 = {z0:.4f}, number of bound states = {n_bound}")


def finite_well_levels(z0):
    """Roots z = k a / 2 of z tan z = sqrt(z0^2 - z^2) (even) and -z cot z = sqrt(...) (odd)."""
    roots = []
    for j in range(int(np.floor(2 * z0 / np.pi)) + 1):
        lo = j * np.pi / 2 + 1e-12
        hi = min((j + 1) * np.pi / 2 - 1e-12, z0)
        if j % 2 == 0:
            f = lambda z: z * np.sin(z) - np.sqrt(z0**2 - z**2) * np.cos(z)  # even parity
        else:
            f = lambda z: z * np.cos(z) + np.sqrt(z0**2 - z**2) * np.sin(z)  # odd parity
        roots.append(brentq(f, lo, hi))
    return np.array(roots)


z_n = finite_well_levels(z0)
E_well = c_w * (2 * z_n / a) ** 2  # levels above the well bottom, eV
E_inf = c_w * (np.arange(1, n_bound + 1) * np.pi / a) ** 2  # infinite-well values, eV

X_MAX = 40.0  # half-width of the computational box, nm (tails are < 1e-9 there)
N_FD = 16000  # grid intervals; chosen so that the well edges fall midway between grid points
h = 2 * X_MAX / N_FD  # nm
x = -X_MAX + h * np.arange(1, N_FD)  # interior grid points, nm
V = np.where(np.abs(x) < a / 2, 0.0, V0)  # eV
V[np.isclose(np.abs(x), a / 2)] = V0 / 2  # a grid point exactly on the edge gets the mean value
E_fd, U = fd_levels(V, h, c_w, n_bound, vectors=True)
print("  n   exact (meV)   finite diff (meV)   infinite well (meV)   nodes")
for i in range(n_bound):
    nodes = count_nodes(U[:, i])
    print(f"  {i+1}   {E_well[i]*1e3:10.4f}   {E_fd[i]*1e3:14.4f}   {E_inf[i]*1e3:16.3f}   {nodes:5d}")
    assert nodes == i  # node theorem: n-th state has n - 1 nodes
assert np.max(np.abs(E_fd - E_well)) < 2e-5  # 0.02 meV
kappa1 = np.sqrt((V0 - E_well[0]) / c_w)  # decay constant of the ground state in the barrier, nm^-1
inside = np.abs(x) < a / 2
P_out = 1 - np.sum(U[inside, 0] ** 2) * h  # probability of finding the electron in the barriers
print(f"  ground state: penetration depth 1/kappa = {1/kappa1:.3f} nm, probability outside the well = {P_out:.4f}")
print(f"  e1 -> e2 intersubband transition: {1e3*(E_well[1]-E_well[0]):.2f} meV, wavelength {const.h*const.c/((E_well[1]-E_well[0])*EV)*1e6:.2f} micron")

# %%
fig, ax = plt.subplots(figsize=(7, 4.5))
ax.plot(x, V * 1e3, "k", lw=1.2)
scale = 70.0  # plotting scale for the wavefunctions, meV per nm^-1/2
for i in range(n_bound):
    psi = U[:, i] * np.sign(U[np.argmax(np.abs(U[:, i])), i])
    ax.axhline(E_fd[i] * 1e3, color="0.8", lw=0.8)
    ax.plot(x, E_fd[i] * 1e3 + scale * psi, lw=1.6, label=f"$n$ = {i+1}: {E_fd[i]*1e3:.1f} meV, nodes: {count_nodes(U[:, i])}")
ax.set_xlim(-15, 15)
ax.set_ylim(-10, 260)
ax.set_xlabel("$x$ (nm)")
ax.set_ylabel("energy (meV); wavefunctions offset to their levels")
ax.set_title("8 nm GaAs / Al$_{0.3}$Ga$_{0.7}$As quantum well")
ax.legend(loc="upper center", fontsize=8, ncol=2)
fig.tight_layout()
fig.savefig(FIG / "finite_well_states.png", dpi=150, bbox_inches="tight")
plt.close(fig)


# %% [markdown]
# ## Numerov shooting with node counting
#
# Write the equation as psi'' = -f(x) psi with f = (E - V) / c.  Numerov's
# recurrence is
#
#     (1 + h^2 f_{j+1}/12) psi_{j+1} = 2 (1 - 5 h^2 f_j / 12) psi_j - (1 + h^2 f_{j-1}/12) psi_{j-1},
#
# with local error O(h^6).  Integrate from deep inside the left forbidden
# region and count the nodes: by the Sturm oscillation theorem the number of
# nodes of the shot solution equals the number of eigenvalues below the trial
# energy.  Bisection on that count brackets the n-th level; the level itself
# is then the root of an outward/inward matching condition at an interior
# point, which avoids following the growing solution into the far barrier.

# %%
def numerov(f, h, psi0, psi1):
    """March psi'' = -f psi along a uniform grid.  Returns the whole array."""
    w = 1 + h**2 * f / 12
    psi = np.empty_like(f)
    psi[0], psi[1] = psi0, psi1
    for j in range(1, len(f) - 1):
        psi[j + 1] = (2 * (1 - 5 * h**2 * f[j] / 12) * psi[j] - w[j - 1] * psi[j - 1]) / w[j + 1]
        if abs(psi[j + 1]) > 1e200:  # rescale to avoid overflow in the forbidden region
            psi[: j + 2] /= 1e200
    return psi


def nodes_below(E, V, h, c):
    """Number of nodes of the solution shot from the left edge at energy E."""
    psi = numerov((E - V) / c, h, 0.0, 1e-30)
    return int(np.sum(psi[1:-1] * psi[2:] < 0))


def mismatch(E, V, h, c, jm):
    """Jump in the logarithmic derivative at grid index jm between outward and inward solutions."""
    f = (E - V) / c
    out = numerov(f[: jm + 2], h, 0.0, 1e-30)
    inn = numerov(f[jm - 1 :][::-1], h, 0.0, 1e-30)[::-1]  # inn[0] is index jm-1
    d_out = (out[jm + 1] - out[jm - 1]) / (2 * h * out[jm])
    d_in = (inn[2] - inn[0]) / (2 * h * inn[1])
    return d_out - d_in


def numerov_level(n, V, h, c, E_lo, E_hi, jm):
    """Energy of the state with n nodes (n = 0 is the ground state), bracketed by node counting."""
    lo, hi = E_lo, E_hi
    for _ in range(60):  # bisect until the bracket contains exactly the wanted level
        mid = 0.5 * (lo + hi)
        if nodes_below(mid, V, h, c) > n:
            hi = mid
        else:
            lo = mid
        if hi - lo < 1e-3 * abs(E_hi - E_lo):
            break
    # refine with the matching condition inside a slightly widened bracket
    grid = np.linspace(lo - 2 * (hi - lo), hi + 2 * (hi - lo), 41)
    vals = np.array([mismatch(e, V, h, c, jm) for e in grid])
    best = None
    for i in range(len(grid) - 1):
        if vals[i] * vals[i + 1] < 0 and abs(vals[i]) < 1e3 and abs(vals[i + 1]) < 1e3:
            root = brentq(mismatch, grid[i], grid[i + 1], args=(V, h, c, jm), xtol=1e-15, rtol=1e-14)
            if best is None or abs(root - 0.5 * (lo + hi)) < abs(best - 0.5 * (lo + hi)):
                best = root
    return best


# %% [markdown]
# ## Check 4: Poschl-Teller well
#
# V = -V0 / cosh^2(x/w) with V0 = c lam (lam + 1) / w^2 has levels
# E_n = -(c / w^2) (lam - n)^2, n = 0, 1, ... < lam.  The potential is smooth,
# so Numerov shows its full fourth-order accuracy (a square well would not:
# the discontinuity in V degrades the formal order).

# %%
LAM = 3.5  # Poschl-Teller strength parameter, dimensionless
w_pt = 1.0  # width parameter (dimensionless units, c = 1)
c_pt = 1.0  # hbar^2 / (2m) in these units
V0_pt = c_pt * LAM * (LAM + 1) / w_pt**2  # depth
E_pt_exact = -c_pt / w_pt**2 * (LAM - np.arange(4)) ** 2  # four bound states
X_PT = 22.0  # half-width of the integration interval (box-truncation error ~ exp(-2 kappa X) < 1e-9)
err_num = []
N_num = [300, 600, 1200, 2400]  # grid intervals
for N in N_num:
    h = 2 * X_PT / N
    xg = -X_PT + h * np.arange(N + 1)
    Vg = -V0_pt / np.cosh(xg / w_pt) ** 2
    jm = int(np.argmin(np.abs(xg - 0.37)))  # matching point, away from the nodes of low states
    E_num = np.array([numerov_level(k, Vg, h, c_pt, -V0_pt, -1e-6, jm) for k in range(4)])
    err_num.append(np.max(np.abs(E_num - E_pt_exact)))
    print(f"Numerov, N = {N:5d}: levels {np.array2string(E_num, precision=8)}  max error {err_num[-1]:.2e}")
print(f"exact levels:        {np.array2string(E_pt_exact, precision=8)}")
order_num = -np.polyfit(np.log(N_num), np.log(err_num), 1)[0]
print(f"Numerov convergence order: {order_num:.2f} (expected 4)")
assert 3.7 < order_num < 4.3
assert err_num[-1] < 1e-6

# finite differences on the same problem, for the convergence figure
err_fd_pt = []
for N in N_num:
    h = 2 * X_PT / N
    xg = -X_PT + h * np.arange(1, N)
    E_fd_pt, U_pt = fd_levels(-V0_pt / np.cosh(xg / w_pt) ** 2, h, c_pt, 4, vectors=True)
    assert [count_nodes(U_pt[:, i]) for i in range(4)] == [0, 1, 2, 3]  # node theorem on a smooth well
    err_fd_pt.append(np.max(np.abs(E_fd_pt - E_pt_exact)))
order_fd_pt = -np.polyfit(np.log(N_num), np.log(err_fd_pt), 1)[0]
print(f"finite differences on the same well: max errors {', '.join(f'{e:.1e}' for e in err_fd_pt)}, order {order_fd_pt:.2f} (expected 2)")
assert 1.9 < order_fd_pt < 2.1

fig, ax = plt.subplots(figsize=(6, 4.2))
hs = 2 * X_PT / np.array(N_num)
ax.loglog(hs, err_fd_pt, "o-", label="3-point finite differences")
ax.loglog(hs, err_num, "s-", label="Numerov shooting")
ax.loglog(hs, err_fd_pt[0] * (hs / hs[0]) ** 2, "k:", lw=1, label="$h^2$")
ax.loglog(hs, err_num[0] * (hs / hs[0]) ** 4, "k--", lw=1, label="$h^4$")
ax.set_xlabel("grid spacing $h/w$")
ax.set_ylabel(r"max level error, units of $\hbar^2/2mw^2$")
ax.set_title("P\u00f6schl-Teller well, $\\lambda$ = 3.5: convergence")
ax.legend()
fig.tight_layout()
fig.savefig(FIG / "convergence_fd_numerov.png", dpi=150, bbox_inches="tight")
plt.close(fig)

# %% [markdown]
# ## Check 5: tunnelling splitting in a square double well
#
# Hard walls at x = +-L/2, a central barrier of height Vb and width cb.
# Exact conditions for E < Vb, with k in the wells of width ww and kappa in the
# barrier:
#     even:  kappa tanh(kappa cb / 2) = -k cot(k ww)
#     odd:   kappa coth(kappa cb / 2) = -k cot(k ww)

# %%
Vb = 0.30  # central barrier height, eV
cb = 4.0  # central barrier width, nm
ww = 6.0  # width of each well, nm
L_dw = 2 * ww + cb  # total width, nm


def dw_condition(E, parity):
    k = np.sqrt(E / c_w)
    kap = np.sqrt((Vb - E) / c_w)
    th = np.tanh(kap * cb / 2)
    lhs = kap * th if parity == "even" else kap / th
    return lhs * np.sin(k * ww) + k * np.cos(k * ww)


E_single = c_w * (np.pi / ww) ** 2  # ground level of an isolated hard-wall well of width ww, eV
E_even = brentq(dw_condition, 0.5 * E_single, 0.999 * E_single, args=("even",))
E_odd = brentq(dw_condition, 0.5 * E_single, 0.999 * E_single, args=("odd",))
split_exact = E_odd - E_even  # eV
N_dw = 8000  # grid intervals (edges of the barrier fall midway between grid points)
h = L_dw / N_dw
xd = -L_dw / 2 + h * np.arange(1, N_dw)
Vd = np.where(np.abs(xd) < cb / 2, Vb, 0.0)
Vd[np.isclose(np.abs(xd), cb / 2)] = Vb / 2
E_dw, U_dw = fd_levels(Vd, h, c_w, 2, vectors=True)
assert count_nodes(U_dw[:, 0]) == 0 and count_nodes(U_dw[:, 1]) == 1  # even state below odd state
split_fd = E_dw[1] - E_dw[0]
print(f"\nsquare double well: E_even = {E_even*1e3:.5f} meV, E_odd = {E_odd*1e3:.5f} meV")
print(f"  splitting exact = {split_exact*1e6:.3f} micro-eV, finite differences = {split_fd*1e6:.3f} micro-eV")
print(f"  tunnelling (oscillation) period h / splitting = {const.h/(split_exact*EV)*1e12:.2f} ps")
assert abs(split_fd - split_exact) / split_exact < 5e-3

# %% [markdown]
# ## Application: the inversion doublet of ammonia
#
# One-dimensional model: the height x of the N atom above the H3 plane moves
# in V(x) = Vb (x^2/x0^2 - 1)^2 with barrier Vb = 2020 cm^-1 and minima at
# x0 = 0.38 angstrom, and the reduced mass is mu = 3 m_H m_N / (3 m_H + m_N).
# The measured ground-state splittings are 0.79 cm^-1 (23.8 GHz) for NH3 and
# 0.053 cm^-1 (1.6 GHz) for ND3.  The model has no fitted parameter, and the
# real inversion coordinate is not a rigid one-dimensional motion with
# constant reduced mass, so agreement to within a factor of a few is all that
# should be expected; the point is the size of the isotope effect.

# %%
CM = const.h * const.c * 100  # 1 cm^-1 in J
U_AMU = const.atomic_mass  # kg
V_NH3 = 2020.0  # inversion barrier, cm^-1
X0 = 0.38e-10  # equilibrium height of N above the H3 plane, m
M_N = 14.003  # mass of 14N, u
results = {}
for label, m_h in (("NH3", 1.008), ("ND3", 2.014)):
    mu = 3 * m_h * M_N / (3 * m_h + M_N) * U_AMU  # reduced mass for the inversion coordinate, kg
    c_nh3 = HBAR**2 / (2 * mu) / CM  # hbar^2/(2 mu) in cm^-1 m^2
    N_nh = 4000
    x_nh = np.linspace(-1.2e-10, 1.2e-10, N_nh + 1)[1:-1]  # m
    h_nh = x_nh[1] - x_nh[0]
    V_nh = V_NH3 * ((x_nh / X0) ** 2 - 1) ** 2  # cm^-1
    E_nh, U_nh = fd_levels(V_nh, h_nh, c_nh3, 4, vectors=True)
    results[label] = (mu / U_AMU, E_nh, U_nh, x_nh, V_nh)
    omega = np.sqrt(8 * V_NH3 * CM / (mu * X0**2))  # small-oscillation angular frequency in one well, rad/s
    print(
        f"{label}: mu = {mu/U_AMU:.3f} u, harmonic quantum hbar*omega = {HBAR*omega/CM:.0f} cm^-1, "
        f"ground doublet splitting = {E_nh[1]-E_nh[0]:.3f} cm^-1 = {(E_nh[1]-E_nh[0])*const.c*100/1e9:.2f} GHz, "
        f"first excited doublet = {E_nh[3]-E_nh[2]:.1f} cm^-1"
    )
ratio = (results["NH3"][1][1] - results["NH3"][1][0]) / (results["ND3"][1][1] - results["ND3"][1][0])
print(f"model isotope ratio of splittings NH3/ND3 = {ratio:.1f}; measured 0.79/0.053 = {0.79/0.053:.1f}")
assert count_nodes(results["NH3"][2][:, 0]) == 0 and count_nodes(results["NH3"][2][:, 1]) == 1
assert 14.9 / 1.5 < ratio < 14.9 * 1.5  # isotope effect within a factor 1.5 of the measured ratio

fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
mu_u, E_nh, U_nh, x_nh, V_nh = results["NH3"]
ax[0].plot(x_nh * 1e10, V_nh, "k", lw=1.2)
for i, col in zip(range(4), ("C0", "C1", "C0", "C1")):
    psi = U_nh[:, i] * np.sign(U_nh[-len(x_nh) // 4, i])
    ax[0].plot(x_nh * 1e10, E_nh[i] + 1.2e-3 * psi, col, lw=1.4)
ax[0].set_ylim(0, 3200)
ax[0].set_xlim(-0.9, 0.9)
ax[0].set_xlabel(r"N height above H$_3$ plane, $x$ ($\AA$)")
ax[0].set_ylabel("energy (cm$^{-1}$)")
ax[0].set_title("NH$_3$ inversion: quartic double-well model")
labels = list(results)
model = [results[k][1][1] - results[k][1][0] for k in labels]
measured = [0.79, 0.053]
ax[1].bar(np.arange(2) - 0.18, model, 0.36, label="quartic model")
ax[1].bar(np.arange(2) + 0.18, measured, 0.36, label="measured")
ax[1].set_yscale("log")
ax[1].set_xticks(np.arange(2), ["NH$_3$", "ND$_3$"])
ax[1].set_ylabel("ground-state inversion splitting (cm$^{-1}$)")
ax[1].set_title("Isotope effect on the tunnelling splitting")
ax[1].legend()
fig.tight_layout()
fig.savefig(FIG / "ammonia_double_well.png", dpi=150, bbox_inches="tight")
plt.close(fig)

print("all checks passed")
