# %% [markdown]
# # Module 02, script 04: uncertainty relations checked numerically
#
# Robertson, Schrodinger and Mandelstam-Tamm bounds evaluated for families of
# states, including the cases where each is and is not saturated.

# %%
"""Numerical checks of the Robertson, Schrodinger and Mandelstam-Tamm relations.

What it computes
----------------
1. Spin-1/2: for random pure states and random pairs of spin components the
   Robertson relation (README eq. 5.2) holds and the Schrodinger relation
   (eq. 5.1) is an *equality*, because the orthogonal complement of a state in
   a two-dimensional space is one-dimensional (section 5.2).
2. Spin-1: for random states both relations hold as strict inequalities in
   general; Robertson's bound is often far from tight.
3. Position and momentum on a grid, for an electron:
   (a) a free Gaussian packet, initial width 1 nm. The product
       Delta x Delta p grows as (hbar/2) sqrt(1 + (t/tau)^2), but the
       Schrodinger relation stays saturated at all times because the growth is
       entirely x-p covariance (eq. 5.5);
   (b) a superposition of two separated Gaussians;
   (c) the Hermite-Gauss functions n = 0..5, for which
       Delta x Delta p = (n + 1/2) hbar.
4. Mandelstam-Tamm (eq. 6.8): the survival probability of a random state of a
   random six-level Hamiltonian stays above cos^2(Delta E t / hbar); the
   ammonia state |L> (an equal superposition of two levels) saturates it.

What to expect
--------------
All assertions pass; ../figures/uncertainty_relations.png is written.
"""
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from numpy.polynomial.hermite import hermval
from scipy import constants as C
from scipy.special import factorial

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)
rng = np.random.default_rng(1927)  # seeded

HBAR = C.hbar  # J s
M_E = C.m_e  # kg


def moments(psi, A, B):
    """Return (var A, var B, cov, comm) for state psi and Hermitian matrices A, B.

    cov  = (1/2)<{dA, dB}>            (real; symmetrised covariance)
    comm = (1/2i)<[A, B]>             (real)
    Schrodinger: varA * varB >= cov^2 + comm^2.   Robertson: varA * varB >= comm^2.
    """
    ea = np.real(psi.conj() @ A @ psi)
    eb = np.real(psi.conj() @ B @ psi)
    var_a = np.real(psi.conj() @ A @ A @ psi) - ea**2
    var_b = np.real(psi.conj() @ B @ B @ psi) - eb**2
    ab = psi.conj() @ A @ B @ psi  # <AB> = cov + <A><B> + i comm
    return var_a, var_b, ab.real - ea * eb, ab.imag


def random_state(dim):
    v = rng.normal(size=dim) + 1j * rng.normal(size=dim)
    return v / np.linalg.norm(v)


# %% [markdown]
# ## 1. Spin-1/2: Schrodinger's relation is an equality for every pure state

# %%
SX = np.array([[0, 1], [1, 0]], dtype=complex)
SY = np.array([[0, -1j], [1j, 0]], dtype=complex)
SZ = np.array([[1, 0], [0, -1]], dtype=complex)


def spin_component(n):
    """n . sigma for a unit vector n (dimensionless observable, eigenvalues +/-1)."""
    return n[0] * SX + n[1] * SY + n[2] * SZ


qubit_pts = []
for _ in range(2000):
    psi = random_state(2)
    a = rng.normal(size=3); a /= np.linalg.norm(a)
    b = rng.normal(size=3); b /= np.linalg.norm(b)
    va, vb, cov, comm = moments(psi, spin_component(a), spin_component(b))
    assert va * vb >= comm**2 - 1e-12  # Robertson
    assert abs(va * vb - (cov**2 + comm**2)) < 1e-12  # Schrodinger, saturated
    qubit_pts.append((np.sqrt(va * vb), abs(comm), np.sqrt(cov**2 + comm**2)))
qubit_pts = np.array(qubit_pts)
print("spin-1/2, 2000 random states and observable pairs:")
print(f"  Robertson holds; max |LHS - Schrodinger bound| = "
      f"{np.max(np.abs(qubit_pts[:, 0] ** 2 - qubit_pts[:, 2] ** 2)):.1e} (equality)")

# A state that saturates Robertson's bound: |+x> with A = sigma_y, B = sigma_z (zero covariance)
psi_x = np.array([1, 1], dtype=complex) / np.sqrt(2)
va, vb, cov, comm = moments(psi_x, SY, SZ)
print(f"  |+x>, A = sigma_y, B = sigma_z: Delta A Delta B = {np.sqrt(va * vb):.3f}, "
      f"Robertson bound = {abs(comm):.3f}")
assert abs(cov) < 1e-12 and abs(np.sqrt(va * vb) - abs(comm)) < 1e-12 and abs(abs(comm) - 1) < 1e-12
# and one where the bound is zero although neither uncertainty is: |+x> with A = sigma_y, B = (sx+sy)/sqrt2
va, vb, cov, comm = moments(psi_x, SY, (SX + SY) / np.sqrt(2))
print(f"  |+x>, A = sigma_y, B = (sigma_x+sigma_y)/sqrt2: Delta A Delta B = {np.sqrt(va * vb):.3f}, "
      f"Robertson bound = {abs(comm):.3f}, Schrodinger bound = {np.sqrt(cov**2 + comm**2):.3f}")
assert abs(comm) < 1e-12 and abs(np.sqrt(va * vb) - 1 / np.sqrt(2)) < 1e-12  # README section 5.2
assert abs(abs(cov) - 1 / np.sqrt(2)) < 1e-12  # all of the product is covariance

# %% [markdown]
# ## 2. Spin-1: strict inequalities

# %%
S1X = np.array([[0, 1, 0], [1, 0, 1], [0, 1, 0]], dtype=complex) / np.sqrt(2)  # S_x/hbar
S1Y = np.array([[0, -1j, 0], [1j, 0, -1j], [0, 1j, 0]], dtype=complex) / np.sqrt(2)  # S_y/hbar
S1Z = np.diag([1.0, 0.0, -1.0]).astype(complex)  # S_z/hbar
assert np.allclose(S1X @ S1Y - S1Y @ S1X, 1j * S1Z)  # [S_x, S_y] = i hbar S_z

spin1_pts = []
for _ in range(2000):
    psi = random_state(3)
    va, vb, cov, comm = moments(psi, S1X, S1Y)
    assert va * vb >= cov**2 + comm**2 - 1e-12
    spin1_pts.append((np.sqrt(va * vb), abs(comm), np.sqrt(cov**2 + comm**2)))
spin1_pts = np.array(spin1_pts)
# Analytic anchor: the S_z eigenstate m = +1 has Delta S_x = Delta S_y = hbar/sqrt2, zero covariance and
# (1/2i)<[S_x, S_y]> = hbar^2/2, so it saturates Robertson's bound for this pair.
va, vb, cov, comm = moments(np.array([1, 0, 0], dtype=complex), S1X, S1Y)
assert np.allclose([va, vb, cov, comm], [0.5, 0.5, 0.0, 0.5], atol=1e-12)
# and m = 0 has Delta S_x Delta S_y = hbar^2 with a Robertson bound of zero.
va, vb, cov, comm = moments(np.array([0, 1, 0], dtype=complex), S1X, S1Y)
assert np.allclose([va, vb, cov, comm], [1.0, 1.0, 0.0, 0.0], atol=1e-12)
print("spin-1, 2000 random states, A = S_x, B = S_y (units of hbar):")
print(f"  min (LHS - Schrodinger bound) = {np.min(spin1_pts[:, 0] - spin1_pts[:, 2]):.2e} >= 0;"
      f"  median LHS/Robertson = {np.median(spin1_pts[:, 0] / spin1_pts[:, 1]):.2f}")

# %% [markdown]
# ## 3. Position and momentum for an electron on a grid

# %%
N = 4096  # grid points
L_BOX = 400e-9  # grid length, m
x = (np.arange(N) - N // 2) * (L_BOX / N)  # positions, m
dx = x[1] - x[0]  # m
p = 2 * np.pi * HBAR * np.fft.fftfreq(N, d=dx)  # momenta conjugate to the grid, kg m/s


def xp_moments(psi):
    """Delta x, Delta p and the symmetrised covariance (1/2)<{dx, dp}> for a wavefunction on the grid."""
    psi = psi / np.sqrt(np.sum(np.abs(psi) ** 2) * dx)
    rho_x = np.abs(psi) ** 2 * dx  # position probabilities
    phi = np.fft.fft(psi)
    rho_p = np.abs(phi) ** 2 / np.sum(np.abs(phi) ** 2)  # momentum probabilities
    ex, ep = np.sum(rho_x * x), np.sum(rho_p * p)
    sig_x = np.sqrt(np.sum(rho_x * (x - ex) ** 2))
    sig_p = np.sqrt(np.sum(rho_p * (p - ep) ** 2))
    p_psi = np.fft.ifft(p * phi)  # (p psi)(x) by spectral differentiation
    cov = np.real(np.sum(psi.conj() * x * p_psi) * dx) - ex * ep  # Re<x p> - <x><p>
    return sig_x, sig_p, cov


SIGMA0 = 1.0e-9  # initial rms width of the packet, m
TAU = 2 * M_E * SIGMA0**2 / HBAR  # spreading time, s
print(f"\nfree electron packet: sigma_0 = {SIGMA0 * 1e9:.1f} nm, spreading time tau = {TAU:.3e} s")
psi0 = np.exp(-x**2 / (4 * SIGMA0**2)).astype(complex)
phi0 = np.fft.fft(psi0)
t_list = np.linspace(0, 6, 25) * TAU  # s
rob, sch = [], []
for t in t_list:
    psi_t = np.fft.ifft(phi0 * np.exp(-1j * p**2 * t / (2 * M_E * HBAR)))  # exact free evolution
    sx, sp, cov = xp_moments(psi_t)
    s = t / TAU
    assert abs(sx / (SIGMA0 * np.sqrt(1 + s**2)) - 1) < 1e-6  # width, analytic
    assert abs(sp / (HBAR / (2 * SIGMA0)) - 1) < 1e-6  # momentum width is constant
    assert abs(cov / (HBAR / 2) - s) < 1e-6  # covariance grows linearly
    rob.append(sx * sp / (HBAR / 2))
    sch.append(np.sqrt((sx * sp) ** 2 - cov**2) / (HBAR / 2))
rob, sch = np.array(rob), np.array(sch)
assert np.allclose(rob, np.sqrt(1 + (t_list / TAU) ** 2), rtol=1e-6)
assert np.allclose(sch, 1.0, rtol=1e-5)  # Schrodinger relation saturated at all times
print(f"  Delta x Delta p / (hbar/2) at t = 0, 3 tau, 6 tau: {rob[0]:.4f}, {rob[12]:.4f}, {rob[24]:.4f}")
print(f"  sqrt(var_x var_p - cov^2) / (hbar/2) stays at {sch.min():.6f} .. {sch.max():.6f}")

# (b) two separated Gaussians
print("  two-Gaussian superposition (separation d, each of width sigma_0):")
for d_over_sigma in (0.0, 2.0, 6.0, 20.0):
    d = d_over_sigma * SIGMA0
    psi_cat = np.exp(-(x - d / 2) ** 2 / (4 * SIGMA0**2)) + np.exp(-(x + d / 2) ** 2 / (4 * SIGMA0**2))
    sx, sp, cov = xp_moments(psi_cat.astype(complex))
    assert sx * sp >= HBAR / 2 * (1 - 1e-9)
    print(f"    d = {d_over_sigma:4.1f} sigma_0: Delta x Delta p = {sx * sp / (HBAR / 2):6.3f} x hbar/2")

# (c) Hermite-Gauss functions
print("  Hermite-Gauss functions:")
for n in range(6):
    xi = x / (np.sqrt(2) * SIGMA0)  # dimensionless coordinate; n = 0 has rms width sigma_0
    coeffs = np.zeros(n + 1); coeffs[n] = 1
    psi_n = hermval(xi, coeffs) * np.exp(-xi**2 / 2) / np.sqrt(2.0**n * factorial(n))
    sx, sp, cov = xp_moments(psi_n.astype(complex))
    print(f"    n = {n}: Delta x Delta p = {sx * sp / HBAR:.6f} hbar  (expected {n + 0.5})")
    assert abs(sx * sp / HBAR - (n + 0.5)) < 1e-6
    assert abs(cov) < 1e-9 * HBAR

# %% [markdown]
# ## 4. Mandelstam-Tamm bound on the survival probability

# %%
dim = 6
energies = np.sort(rng.uniform(0.0, 1.0, dim)) * 1e-3 * C.e  # six levels spread over 1 meV, J
c = random_state(dim)  # amplitudes of the initial state in the energy eigenbasis (dimensionless)
prob = np.abs(c) ** 2  # populations of the energy eigenstates
dE = np.sqrt(np.sum(prob * energies**2) - np.sum(prob * energies) ** 2)  # energy uncertainty, J
t_perp = np.pi * HBAR / (2 * dE)  # earliest possible time of orthogonality, s
t_mt = np.linspace(0, 3 * t_perp, 600)  # s
survival = np.abs(np.exp(-1j * np.outer(t_mt, energies) / HBAR) @ prob) ** 2
bound = np.where(t_mt <= t_perp, np.cos(dE * t_mt / HBAR) ** 2, 0.0)
assert np.all(survival >= bound - 1e-12)
# the same test for 200 further random spectra and states (dimension 2 to 8), not plotted
for _ in range(200):
    d_r = int(rng.integers(2, 9))  # Hilbert-space dimension
    e_r = rng.uniform(0.0, 1.0, d_r) * 1e-3 * C.e  # energy levels, J
    p_r = np.abs(random_state(d_r)) ** 2  # populations of the energy eigenstates
    de_r = np.sqrt(np.sum(p_r * e_r**2) - np.sum(p_r * e_r) ** 2)  # energy uncertainty, J
    t_r = np.linspace(0, np.pi * HBAR / (2 * de_r), 200)  # s, up to the Mandelstam-Tamm time
    s_r = np.abs(np.exp(-1j * np.outer(t_r, e_r) / HBAR) @ p_r) ** 2
    assert np.all(s_r >= np.cos(de_r * t_r / HBAR) ** 2 - 1e-12)
print(f"\nMandelstam-Tamm: six-level state, Delta E = {dE / C.e * 1e3:.4f} meV, "
      f"pi hbar/(2 Delta E) = {t_perp * 1e12:.3f} ps; survival >= cos^2 bound at all {t_mt.size} times")
# short-time expansion S = 1 - (dE t/hbar)^2 + O(t^4)
t_small = 0.02 * t_perp
s_small = np.abs(np.sum(prob * np.exp(-1j * energies * t_small / HBAR))) ** 2
assert abs((1 - s_small) / (dE * t_small / HBAR) ** 2 - 1) < 2e-3

# Ammonia: |L> = (|S> + |A>)/sqrt2, splitting 2A = h * 23.870 GHz
NU_INV = 23.870e9  # Hz
A_amm = 0.5 * C.h * NU_INV  # J
t_amm = np.linspace(0, 1.5 / NU_INV, 600)  # one and a half inversion periods, s
surv_amm = np.abs(0.5 * (np.exp(1j * A_amm * t_amm / HBAR) + np.exp(-1j * A_amm * t_amm / HBAR))) ** 2
dE_amm = A_amm  # energy uncertainty of an equal superposition of E0 -/+ A
t_perp_amm = np.pi * HBAR / (2 * dE_amm)
mask = t_amm <= t_perp_amm
assert np.allclose(surv_amm[mask], np.cos(dE_amm * t_amm[mask] / HBAR) ** 2, atol=1e-12)  # saturated
print(f"ammonia |L>: Delta E = A = {A_amm / C.e * 1e6:.2f} micro-eV; first orthogonal to itself at "
      f"{t_perp_amm * 1e12:.2f} ps = 1/(2 nu) = {0.5 / NU_INV * 1e12:.2f} ps (bound saturated)")

# %% [markdown]
# ## Figure

# %%
fig, axes = plt.subplots(1, 3, figsize=(15, 4.3))
ax = axes[0]
ax.plot(spin1_pts[:, 1], spin1_pts[:, 0], ".", ms=2, color="C0", alpha=0.5, label="spin-1 vs Robertson bound")
ax.plot(spin1_pts[:, 2], spin1_pts[:, 0], ".", ms=2, color="C3", alpha=0.5, label="spin-1 vs Schrödinger bound")
ax.plot(qubit_pts[::8, 2], qubit_pts[::8, 0], "k+", ms=4, label="spin-1/2 vs Schrödinger bound")
ax.plot([0, 1], [0, 1], "k-", lw=0.8)
ax.set_xlabel("bound on $\\Delta A\\,\\Delta B$ (spin 1: units of $\\hbar^2$; spin 1/2: dimensionless)", fontsize=8)
ax.set_ylabel("$\\Delta A\\,\\Delta B$ (same units)")
ax.set_title("(a) random states: all points on or above the diagonal"); ax.legend(fontsize=7, loc="lower right")
ax.set_xlim(0, 1); ax.set_ylim(0, 1.05)

ax = axes[1]
ax.plot(t_list / TAU, rob, "C0o-", ms=3, label=r"$\Delta x\,\Delta p\,/\,(\hbar/2)$")
ax.plot(t_list / TAU, sch, "C3s-", ms=3, label=r"$\sqrt{\Delta x^2\Delta p^2-\mathrm{cov}^2}\,/\,(\hbar/2)$")
ax.plot(t_list / TAU, np.sqrt(1 + (t_list / TAU) ** 2), "k:", lw=0.8, label=r"$\sqrt{1+(t/\tau)^2}$")
ax.set_xlabel(r"$t/\tau$, with $\tau = 2m\sigma_0^2/\hbar$ = %.1f fs" % (TAU * 1e15))
ax.set_ylabel("in units of $\\hbar/2$")
ax.set_title("(b) free electron packet, $\\sigma_0$ = 1 nm"); ax.legend(fontsize=7)

ax = axes[2]
ax.plot(t_mt / t_perp, survival, "C0", label="six-level random state")
ax.plot(t_mt / t_perp, bound, "k--", lw=0.8, label=r"$\cos^2(\Delta E\,t/\hbar)$")
ax.plot(t_amm / t_perp_amm, surv_amm, "C3", lw=1, label=r"NH$_3$ $\vert L\rangle$ (saturates)")
ax.set_xlim(0, 3)
ax.set_xlabel(r"$t\,/\,(\pi\hbar/2\Delta E)$"); ax.set_ylabel(r"survival probability $\vert\langle\psi(0)\vert\psi(t)\rangle\vert^2$")
ax.set_title("(c) Mandelstam–Tamm bound"); ax.legend(fontsize=7, loc="upper right")
fig.tight_layout()
fig.savefig(FIG / "uncertainty_relations.png", dpi=150, bbox_inches="tight")
plt.close(fig)

print("\nAll checks passed; figure written to", FIG / "uncertainty_relations.png")
