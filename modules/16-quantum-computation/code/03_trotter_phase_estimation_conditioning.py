"""Module 16, script 03: Trotter error, energies by phase estimation, and the conditioning caveat of HHL.

What the script does
--------------------
Part A: Hamiltonian simulation by product formulas (README Section 7.1)
1. Builds the antiferromagnetic Heisenberg chain of n = 8 spins-1/2 with exchange J/h = 1 kHz
   (a typical scale for an optical-lattice or trapped-ion simulator), split as H = A + B into
   even and odd bonds.  Each part is a sum of commuting two-qubit terms, so exp(-iA tau/hbar)
   is a layer of two-qubit gates.
2. Measures the spectral-norm error of the first-order and second-order (Strang) product
   formulas against the exact propagator as a function of the number of steps r, checks the
   slopes -1 and -2, and checks the commutator bounds of eqs. (7.2) and (7.3).
3. Converts a target error into a gate count.

Part B: phase estimation of the spectrum (README Sections 4.2 and 7.3)
4. Computes the outcome distribution of t-bit phase estimation started from the Neel state
   |01010101>.  The weight landing on the ground-state energy is the squared overlap
   |<E_0|Neel>|^2: phase estimation projects, it does not find the ground state for you.
5. Shows that the ground-state energy read from a second-order Trotter step is biased by an
   amount proportional to tau^2.

Part C: the condition number of a discretised Laplacian (README Section 8)
6. Checks kappa = cot^2(pi / (2(n+1))) ~ 4 (n+1)^2 / pi^2 for the second-difference operator with
   n points per side, in one and two dimensions, and tabulates what this does to the scaling of
   a quantum linear solver (linear in kappa) against conjugate gradients and multigrid.

Units: energies in joules via scipy.constants, reported as frequencies E/h in kHz; times in ms.

Expect: every assertion passes; figure figures/trotter_qpe_conditioning.png with three panels.
"""
# %%
from math import pi
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.constants import h as h_planck  # Planck constant (J s)
from scipy.constants import hbar  # reduced Planck constant (J s)
from scipy.linalg import eigh, eigvalsh, eigvalsh_tridiagonal, expm

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)

# %% [markdown]
# ## A. Product formulas for the Heisenberg chain

# %%
I2 = np.eye(2, dtype=complex)
X = np.array([[0, 1], [1, 0]], dtype=complex)
Y = np.array([[0, -1j], [1j, 0]], dtype=complex)
Z = np.array([[1, 0], [0, -1]], dtype=complex)

n = 8  # number of spins
J = h_planck * 1.0e3  # exchange energy (J); J/h = 1 kHz
wJ = J / hbar  # exchange angular frequency (rad/s)


def op(single, site):
    """Single-site operator `single` acting on `site` (0 = leftmost) of the n-spin chain."""
    mats = [I2] * n
    mats[site] = single
    out = mats[0]
    for m in mats[1:]:
        out = np.kron(out, m)
    return out


def bond(j):
    """S_j . S_{j+1} / hbar^2 = (XX + YY + ZZ)/4 on sites j, j+1 (dimensionless)."""
    return sum(op(P, j) @ op(P, j + 1) for P in (X, Y, Z)) / 4


# Work with H/hbar in rad/s so that the propagator is exp(-i (H/hbar) t).
A = wJ * sum(bond(j) for j in range(0, n - 1, 2))  # even bonds (rad/s)
B = wJ * sum(bond(j) for j in range(1, n - 1, 2))  # odd bonds (rad/s)
Hh = A + B  # H / hbar (rad/s)


def norm2(M):
    """Spectral norm (largest singular value)."""
    return np.linalg.norm(M, 2)


def comm(P, Q):
    return P @ Q - Q @ P


t_evol = 1.0e-3  # evolution time (s): J t / hbar = 2 pi
U_exact = expm(-1j * Hh * t_evol)
c1 = norm2(comm(A, B))  # ||[A,B]|| / hbar^2 (rad^2/s^2)
c2 = norm2(comm(B, comm(B, A))) / 12 + norm2(comm(A, comm(A, B))) / 24  # (rad^3/s^3)

rs = np.array([4, 8, 16, 32, 64, 128, 256])  # numbers of Trotter steps
err1, err2 = [], []
for r in rs:
    tau = t_evol / r  # step (s)
    eA, eB, eA2 = expm(-1j * A * tau), expm(-1j * B * tau), expm(-1j * A * tau / 2)
    err1.append(norm2(np.linalg.matrix_power(eA @ eB, r) - U_exact))
    err2.append(norm2(np.linalg.matrix_power(eA2 @ eB @ eA2, r) - U_exact))
err1, err2 = np.array(err1), np.array(err2)
bound1 = t_evol**2 * c1 / (2 * rs)  # eq. (7.2)
bound2 = t_evol**3 * c2 / rs**2  # eq. (7.3)
slope1 = np.polyfit(np.log(rs[2:]), np.log(err1[2:]), 1)[0]
slope2 = np.polyfit(np.log(rs[2:]), np.log(err2[2:]), 1)[0]
assert np.all(err1 <= bound1 * (1 + 1e-9)) and np.all(err2 <= bound2 * (1 + 1e-9))
assert abs(slope1 + 1) < 0.05 and abs(slope2 + 2) < 0.05
print(f"A. Heisenberg chain, n = {n}, J/h = 1 kHz, t = 1 ms (Jt/hbar = {wJ * t_evol:.3f} rad)")
print(f"   ||[A,B]|| t^2 = {c1 * t_evol**2:.2f}; first-order error slope {slope1:.3f}, "
      f"second-order slope {slope2:.3f}")
print("      r    first order   bound (7.2)   second order   bound (7.3)")
for r, e1, b1, e2, b2 in zip(rs, err1, bound1, err2, bound2):
    print(f"   {r:4d}    {e1:.3e}     {b1:.3e}     {e2:.3e}      {b2:.3e}")

eps_target = 1e-3  # target spectral-norm error of the propagator
r1_needed = int(np.ceil(t_evol**2 * c1 / (2 * eps_target)))  # from eq. (7.2)
r2_needed = int(np.ceil(np.sqrt(t_evol**3 * c2 / eps_target)))  # from eq. (7.3)
gates1 = r1_needed * (n - 1)  # one two-qubit gate per bond per step
gates2 = r2_needed * (n - 1) + n // 2  # adjacent half-steps of A merge
# the bounds are sufficient, not necessary: the true requirement from the measured prefactors
r1_true = int(np.ceil(err1[-1] * rs[-1] / eps_target))
r2_true = int(np.ceil(np.sqrt(err2[-1] * rs[-1] ** 2 / eps_target)))
assert r1_true <= r1_needed and r2_true <= r2_needed
print(f"   error 1e-3 at t = 1 ms: first order, bound (7.2) asks for r = {r1_needed} "
      f"(measured prefactor: {r1_true}), {gates1} two-qubit gates; second order, bound (7.3) asks "
      f"for r = {r2_needed} (measured: {r2_true}), {gates2} gates")

# %% [markdown]
# ## B. Phase estimation of the energy spectrum

# %%
E_over_hbar, V = eigh(Hh)  # eigenvalues of H/hbar (rad/s) and eigenvectors
E_khz = E_over_hbar / (2 * pi * 1e3)  # energies E/h (kHz)
lam = (n - 1) * 0.75  # bound on ||H||/J: each bond has norm 3/4 (dimensionless)
assert E_khz.min() > -lam and E_khz.max() < lam

neel = np.zeros(2**n, dtype=complex)
neel[int("01" * (n // 2), 2)] = 1.0  # |01010101>
weights = np.abs(V.conj().T @ neel) ** 2  # |<E_j|Neel>|^2
overlap0 = weights[0]  # squared overlap with the ground state

t_bits = 7  # counting qubits
Tdim = 2**t_bits
phases = (E_khz + lam) / (2 * lam)  # eigenphase in turns, in (0, 1); U = exp(+i 2 pi (H + lam J)/(2 lam J))


def kernel(phi, Tdim):
    """Eq. (4.4)."""
    d = phi - np.arange(Tdim) / Tdim
    num, den = np.sin(pi * Tdim * d) ** 2, (Tdim * np.sin(pi * d)) ** 2
    return np.where(den < 1e-30, 1.0, num / np.maximum(den, 1e-30))


P_qpe = sum(w * kernel(ph, Tdim) for w, ph in zip(weights, phases) if w > 1e-14)
assert abs(P_qpe.sum() - 1) < 1e-9
m0 = phases[0] * Tdim  # ground-state phase in units of the bin
near = [int(np.floor(m0)) % Tdim, int(np.ceil(m0)) % Tdim]
mass0 = P_qpe[near].sum()
assert mass0 >= 8 / pi**2 * overlap0 - 1e-12
resolution_khz = 2 * lam / Tdim  # energy per bin (kHz)
print(f"B. ground state E_0/h = {E_khz[0]:.4f} kHz; |<E_0|Neel>|^2 = {overlap0:.4f}; "
      f"t = {t_bits} bits resolve {resolution_khz * 1e3:.1f} Hz per bin")
print(f"   probability within one bin of E_0: {mass0:.4f} "
      f"(between (8/pi^2) x overlap = {8 / pi**2 * overlap0:.4f} and about the overlap)")

# Trotter bias of the ground-state energy from a second-order step
taus = np.array([0.4, 0.2, 0.1, 0.05]) * 1e-3 / (2 * pi)  # step sizes (s): J tau/hbar = 0.4 .. 0.05
bias = []
for tau in taus:
    eA2, eB = expm(-1j * A * tau / 2), expm(-1j * B * tau)
    ev, vec = np.linalg.eig(eA2 @ eB @ eA2)
    k = np.argmax(np.abs(vec.conj().T @ V[:, 0]))  # eigenvector continuously connected to |E_0>
    E_trot = -np.angle(ev[k]) / tau  # effective energy / hbar (rad/s); no wrap for these tau
    bias.append(abs(E_trot - E_over_hbar[0]) / wJ)
bias = np.array(bias)
slope_bias = np.polyfit(np.log(taus), np.log(bias), 1)[0]
assert abs(slope_bias - 2) < 0.1
print(f"   Trotter bias of E_0 (units of J) for J tau/hbar = 0.4, 0.2, 0.1, 0.05: "
      + ", ".join(f"{b:.2e}" for b in bias) + f"; slope {slope_bias:.3f}")

# %% [markdown]
# ## C. Condition number of the discretised Laplacian

# %%


def kappa_formula(npts):
    """Condition number of the n-point second-difference matrix with Dirichlet ends."""
    return 1.0 / np.tan(pi / (2 * (npts + 1))) ** 2


sizes = np.array([10, 30, 100, 300, 1000])  # grid points per side
kap_1d = []
for npts in sizes:
    ev = eigvalsh_tridiagonal(2.0 * np.ones(npts), -1.0 * np.ones(npts - 1))
    kap_1d.append(ev[-1] / ev[0])
kap_1d = np.array(kap_1d)
assert np.allclose(kap_1d, kappa_formula(sizes), rtol=1e-6)
assert abs(kap_1d[-1] / (4 * (sizes[-1] + 1) ** 2 / pi**2) - 1) < 1e-3

n2 = 20  # points per side for the two-dimensional check
L1 = 2 * np.eye(n2) - np.eye(n2, k=1) - np.eye(n2, k=-1)
L2 = np.kron(L1, np.eye(n2)) + np.kron(np.eye(n2), L1)  # five-point Laplacian, 400 unknowns
ev2 = eigvalsh(L2)
assert abs(ev2[-1] / ev2[0] - kappa_formula(n2)) < 1e-6 * kappa_formula(n2)
print(f"C. kappa of the second-difference operator: n = 1000 points per side gives "
      f"{kap_1d[-1]:.3e} = 4(n+1)^2/pi^2; same per-side value in 2-D (checked for {n2} x {n2})")
print("   scaling with the total number of unknowns N = n^d (sparse, 2d+1 entries per row):")
print("     d   kappa      quantum solver ~ kappa   conjugate gradients ~ N sqrt(kappa)   multigrid")
for d in (1, 2, 3):
    print(f"     {d}   N^({2}/{d})    N^{2 / d:.2f} polylog N        N^{1 + 1 / d:.2f}"
          f"                             N^1.00")

# %% [markdown]
# ## Figure

# %%
fig, ax = plt.subplots(1, 3, figsize=(15, 4.2))

ax[0].loglog(rs, err1, "o-", color="tab:blue", label="first order (measured)")
ax[0].loglog(rs, bound1, "--", color="tab:blue", label="bound (7.2)")
ax[0].loglog(rs, err2, "s-", color="tab:orange", label="second order (measured)")
ax[0].loglog(rs, bound2, "--", color="tab:orange", label="bound (7.3)")
ax[0].set_xlabel("Trotter steps $r$")
ax[0].set_ylabel(r"$\Vert U_{\rm Trotter}-U_{\rm exact}\Vert$")
ax[0].set_title(rf"Heisenberg chain, $n={n}$, $Jt/\hbar=2\pi$")
ax[0].legend(fontsize=8)

energy_axis = np.arange(Tdim) / Tdim * 2 * lam - lam  # energy of each bin (kHz)
ax[1].bar(energy_axis, P_qpe, width=2 * lam / Tdim, color="tab:blue", label=f"{t_bits}-bit phase estimation")
big = weights > 5e-3
ax[1].vlines(E_khz[big], 0, weights[big], color="tab:red", lw=1.2, label=r"$\vert\langle E_j\vert{\rm N\acute eel}\rangle\vert^2$")
ax[1].set_xlim(-4, 1.5)
ax[1].set_xlabel("energy $E/h$ (kHz)")
ax[1].set_ylabel("probability")
ax[1].set_title("Phase estimation started from the Néel state")
ax[1].legend(fontsize=8)

Ntot = np.logspace(1, 9, 100)  # total unknowns
for d, col in zip((1, 2, 3), ("tab:blue", "tab:orange", "tab:green")):
    ax[2].loglog(Ntot, 4 * Ntot ** (2 / d) / pi**2, color=col, label=rf"$d={d}$: $\kappa\propto N^{{2/{d}}}$")
ax[2].loglog(sizes, kap_1d, "o", color="tab:blue", ms=5)
ax[2].loglog([n2**2], [ev2[-1] / ev2[0]], "s", color="tab:orange", ms=6)
ax[2].set_xlabel("number of unknowns $N$")
ax[2].set_ylabel(r"condition number $\kappa$")
ax[2].set_title("Discretised Laplacian: the cost hidden in HHL")
ax[2].legend(fontsize=8)

fig.tight_layout()
fig.savefig(FIG / "trotter_qpe_conditioning.png", dpi=150, bbox_inches="tight")
plt.close(fig)
print("figure saved: figures/trotter_qpe_conditioning.png")
