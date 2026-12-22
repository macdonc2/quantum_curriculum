"""
Module 00, script 3: Baker-Campbell-Hausdorff, the Hadamard lemma and operator
splitting.

What it computes
----------------
1. The Hadamard lemma, README eq. (5.9):
       exp(A) B exp(-A) = B + [A,B] + [A,[A,B]]/2! + ...
   summed to convergence for random matrices and compared with the left side.
2. The Baker-Campbell-Hausdorff series, README eq. (5.12):
       log(exp(X) exp(Y)) = X + Y + [X,Y]/2 + ([X,[X,Y]] + [Y,[Y,X]])/12
                            - [Y,[X,[X,Y]]]/24 + ...
   With X = eps*A and Y = eps*B the error of the series truncated after order n
   must scale as eps^(n+1).  The script measures those exponents.
3. The special case [X,[X,Y]] = [Y,[X,Y]] = 0, README eq. (5.11), where the
   series stops after the first commutator.  Checked exactly with the 3x3
   Heisenberg-algebra matrices.
4. The exponent of the symmetric (Strang) product, README eq. (5.13b):
       log(exp(X/2) exp(Y) exp(X/2)) = X + Y - ([X,[X,Y]] + 2 [Y,[X,Y]])/24 + O(5),
   with no second- or fourth-degree term.  Checked with random matrices: the
   residual after the third-degree term must scale as eps^5.
5. Operator splitting for an electron in a harmonic well (the same system as
   script 1): Lie-Trotter and Strang products of exp(-i T dt/hbar) and
   exp(-i V dt/hbar) compared with the exact propagator, README eqs. (5.13a,b).
   Errors must scale as 1/n and 1/n^2 in the number of steps n.  This is the
   split-step Fourier method of seismic migration applied to the Schrodinger
   equation.  The Strang step used here puts the potential on the outside
   (V/2, T, V/2), i.e. eq. (5.13b) with the roles of A and B exchanged; the
   order of accuracy is the same.  The script also shows a trap: over exactly
   one oscillator period the first-order error of Lie-Trotter cancels and it
   looks second order.

What to expect
--------------
Fitted exponents 2, 3, 4, 5 for the BCH truncations, 3 and 5 for the Strang
exponent, -1 and -2 for the two splittings, all asserted.
Figure: figures/bch_and_splitting.png.
"""

# %% [markdown]
# ## Setup

# %%
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker
import numpy as np
from scipy import constants as const
from scipy.linalg import expm, logm

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)

rng = np.random.default_rng(20260)  # seeded generator: results are reproducible


def comm(A, B):
    """Commutator [A, B] = AB - BA."""
    return A @ B - B @ A


def random_matrix(d):
    """Random complex d x d matrix with spectral norm 1 [dimensionless]."""
    Mat = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
    return Mat / np.linalg.norm(Mat, 2)


d = 6  # matrix dimension [dimensionless]
A = random_matrix(d)
B = random_matrix(d)

# %% [markdown]
# ## Hadamard lemma

# %%
lhs = expm(A) @ B @ expm(-A)
term = B.copy()  # current nested commutator ad_A^k(B)/k!
rhs = B.copy()
partial_errors = [np.linalg.norm(lhs - rhs, 2)]  # error after keeping k nested commutators
for k in range(1, 40):
    term = comm(A, term) / k
    rhs = rhs + term
    partial_errors.append(np.linalg.norm(lhs - rhs, 2))
print("Hadamard lemma: || exp(A) B exp(-A) - sum_k ad_A^k(B)/k! ||")
for k in (0, 1, 2, 4, 8, 16, 30):
    print(f"   terms up to k = {k:2d}: {partial_errors[k]:.3e}")
assert partial_errors[30] < 1e-12

# %% [markdown]
# ## BCH series, order by order


# %%
def bch_terms(X, Y):
    """Return the BCH terms of total degree 1..4 in X and Y as a list."""
    xy = comm(X, Y)
    z1 = X + Y
    z2 = xy / 2
    z3 = (comm(X, xy) + comm(Y, comm(Y, X))) / 12
    z4 = -comm(Y, comm(X, xy)) / 24
    return [z1, z2, z3, z4]


epsilons = np.array([0.4, 0.2, 0.1, 0.05, 0.025])  # scaling of the exponents [dimensionless]
errors = np.zeros((4, len(epsilons)))  # errors[n-1, i]: truncation after degree n
for i, eps in enumerate(epsilons):
    X, Y = eps * A, eps * B
    Z_exact = logm(expm(X) @ expm(Y))
    partial = np.zeros_like(X)
    for n, z in enumerate(bch_terms(X, Y)):
        partial = partial + z
        errors[n, i] = np.linalg.norm(Z_exact - partial, 2)

print("\nBCH truncation error || log(e^X e^Y) - (series through degree n) ||, X = eps A, Y = eps B")
print("   eps    " + "   ".join(f"degree {n}" for n in range(1, 5)))
for i, eps in enumerate(epsilons):
    print(f"  {eps:5.3f}  " + "  ".join(f"{errors[n, i]:.3e}" for n in range(4)))
slopes = [np.polyfit(np.log(epsilons[1:]), np.log(errors[n, 1:]), 1)[0] for n in range(4)]
for n, s in enumerate(slopes, start=1):
    print(f"  truncation after degree {n}: error ~ eps^{s:.2f}  (expected eps^{n + 1})")
    assert abs(s - (n + 1)) < 0.25

# The fourth-degree term is a real test of the coefficient -1/24 and of the
# bracket structure: with the sign flipped the degree-4 error would not drop
# below the degree-3 error by a factor ~eps.
assert np.all(errors[3] < errors[2])

# %% [markdown]
# ## The symmetric (Strang) product, eq. (5.13b)
#
# log(e^{X/2} e^{Y} e^{X/2}) = X + Y - ([X,[X,Y]] + 2 [Y,[X,Y]])/24 + (degree 5).
# A palindromic product has no even-degree terms, so the residual after the
# degree-1 term scales as eps^3 and after the degree-3 term as eps^5.

# %%
strang_res1 = []  # || Z - (X + Y) || for each eps
strang_res3 = []  # || Z - (X + Y + degree-3 term) || for each eps
for eps in epsilons:
    X, Y = eps * A, eps * B
    Z_sym = logm(expm(X / 2) @ expm(Y) @ expm(X / 2))
    xy = comm(X, Y)
    z3_sym = -(comm(X, xy) + 2 * comm(Y, xy)) / 24
    strang_res1.append(np.linalg.norm(Z_sym - (X + Y), 2))
    strang_res3.append(np.linalg.norm(Z_sym - (X + Y + z3_sym), 2))
slope_s1 = np.polyfit(np.log(epsilons[1:]), np.log(strang_res1[1:]), 1)[0]
slope_s3 = np.polyfit(np.log(epsilons[1:]), np.log(strang_res3[1:]), 1)[0]
print("\nStrang exponent log(e^{X/2} e^Y e^{X/2}), eq. (5.13b):")
print(f"  residual after X + Y            ~ eps^{slope_s1:.2f}  (expected eps^3: no degree-2 term)")
print(f"  residual after the degree-3 term ~ eps^{slope_s3:.2f}  (expected eps^5: no degree-4 term)")
assert abs(slope_s1 - 3) < 0.25
assert abs(slope_s3 - 5) < 0.25

# %% [markdown]
# ## The terminating case: Heisenberg algebra
#
# X = a E_12 and Y = b E_23 have [X, Y] = a b E_13, which commutes with both.
# Then exp(X) exp(Y) = exp(X + Y + [X,Y]/2) exactly, and
# exp(X) exp(Y) = exp([X,Y]) exp(Y) exp(X)  (the Weyl relation).

# %%
a_coef, b_coef = 0.7, -1.3  # arbitrary coefficients [dimensionless]
X3 = np.zeros((3, 3))
X3[0, 1] = a_coef
Y3 = np.zeros((3, 3))
Y3[1, 2] = b_coef
C3 = comm(X3, Y3)
assert np.allclose(comm(X3, C3), 0) and np.allclose(comm(Y3, C3), 0)
res_glauber = np.abs(expm(X3) @ expm(Y3) - expm(X3 + Y3 + C3 / 2)).max()
res_weyl = np.abs(expm(X3) @ expm(Y3) - expm(C3) @ expm(Y3) @ expm(X3)).max()
print(f"\nHeisenberg algebra: residual of e^X e^Y = e^(X+Y+[X,Y]/2): {res_glauber:.1e}; "
      f"of e^X e^Y = e^[X,Y] e^Y e^X: {res_weyl:.1e}")
assert res_glauber < 1e-14 and res_weyl < 1e-14

# %% [markdown]
# ## Operator splitting for an electron in a harmonic well
#
# H = T + V with T = p^2/2m diagonal in the Fourier basis and V diagonal on the
# grid.  The split-step propagators are
#   Lie-Trotter:  [exp(-i T dt/hbar) exp(-i V dt/hbar)]^n
#   Strang:       [exp(-i V dt/2hbar) exp(-i T dt/hbar) exp(-i V dt/2hbar)]^n
# with dt = t/n.  The Strang step has the potential outside, which is eq.
# (5.13b) with A and B exchanged (A = -i V t/hbar, B = -i T t/hbar); either
# ordering is second order, and this one needs a single FFT pair per step.

# %%
hbar = const.hbar  # reduced Planck constant [J s]
m_e = const.m_e  # electron mass [kg]
eV = const.e  # one electronvolt [J]
omega = 0.1 * eV / hbar  # oscillator angular frequency, hbar*omega = 0.1 eV [rad/s]
ell = np.sqrt(hbar / (m_e * omega))  # oscillator length [m]

N = 64  # grid points [dimensionless]
L = 20 * ell  # box length [m]
h = L / N  # grid spacing [m]
x = -L / 2 + h * np.arange(N)  # grid [m]
k = 2 * np.pi * np.fft.fftfreq(N, d=h)  # wavenumbers [rad/m]
F = np.fft.fft(np.eye(N), axis=0) / np.sqrt(N)  # unitary DFT matrix
T_k = (hbar * k) ** 2 / (2 * m_e)  # kinetic energy in the Fourier basis [J]
V_x = 0.5 * m_e * omega**2 * x**2  # potential on the grid [J]
T_mat = F.conj().T @ np.diag(T_k) @ F  # kinetic-energy matrix [J]
H_mat = T_mat + np.diag(V_x)  # Hamiltonian matrix [J]

period = 2 * np.pi / omega  # classical oscillation period [s]

# initial state: ground-state Gaussian displaced by 2 ell (a coherent state)
psi0 = np.exp(-((x - 2 * ell) ** 2) / (2 * ell**2)).astype(complex)
psi0 /= np.linalg.norm(psi0)

# sanity check of the exact propagator: after one period a coherent state returns
# to itself up to the phase exp(-i pi) = -1
return_err = np.linalg.norm(expm(-1j * H_mat * period / hbar) @ psi0 + psi0)
print(f"\ncoherent state after one period: || psi(T) + psi(0) || = {return_err:.2e}")
assert return_err < 1e-8


def split_step(psi, t_total, n_steps, scheme):
    """Propagate psi over t_total [s] with n_steps of the chosen splitting; returns the final state."""
    dt = t_total / n_steps  # time step [s]
    kin = np.exp(-1j * T_k * dt / hbar)  # kinetic phase screen in k space
    if scheme == "lie":
        pot = np.exp(-1j * V_x * dt / hbar)
        for _ in range(n_steps):
            psi = np.fft.ifft(kin * np.fft.fft(pot * psi))
    else:  # Strang
        half = np.exp(-1j * V_x * dt / (2 * hbar))
        for _ in range(n_steps):
            psi = half * np.fft.ifft(kin * np.fft.fft(half * psi))
    return psi


def splitting_errors(t_total, steps):
    """State errors of both splittings at time t_total [s] for each step count."""
    psi_exact = expm(-1j * H_mat * t_total / hbar) @ psi0
    e_lie = np.array([np.linalg.norm(split_step(psi0, t_total, n, "lie") - psi_exact) for n in steps])
    e_strang = np.array([np.linalg.norm(split_step(psi0, t_total, n, "strang") - psi_exact) for n in steps])
    return e_lie, e_strang


steps = np.array([50, 100, 200, 400, 800, 1600])  # number of time steps [dimensionless]
t_total = 0.3 * period  # propagation time: a generic fraction of the period [s]
err_lie, err_strang = splitting_errors(t_total, steps)
slope_lie = np.polyfit(np.log(steps), np.log(err_lie), 1)[0]
slope_strang = np.polyfit(np.log(steps), np.log(err_strang), 1)[0]
print(f"propagation over t = 0.3 periods = {t_total * 1e15:.2f} fs")
print("  steps   omega*dt    Lie-Trotter error   Strang error")
for n, e1, e2 in zip(steps, err_lie, err_strang):
    print(f"  {n:5d}   {omega * t_total / n:8.5f}     {e1:.3e}          {e2:.3e}")
print(f"  fitted exponents: Lie-Trotter {slope_lie:.2f} (expected -1), Strang {slope_strang:.2f} (expected -2)")
assert abs(slope_lie + 1) < 0.1
assert abs(slope_strang + 2) < 0.1

# A trap worth knowing.  The Lie-Trotter product is the Strang product conjugated
# by half a potential step: (e^A e^B)^n = e^(-B/2) (e^(B/2) e^A e^(B/2))^n e^(B/2).
# Its first-order error is therefore the commutator of exp(-i V dt / 2 hbar) with
# the propagator.  After exactly one period the oscillator propagator is -1 on
# the low-lying states, the commutator vanishes, and Lie-Trotter LOOKS second order.
err_lie_T, err_strang_T = splitting_errors(period, steps)
slope_lie_T = np.polyfit(np.log(steps), np.log(err_lie_T), 1)[0]
print(f"propagation over exactly one period: Lie-Trotter exponent {slope_lie_T:.2f} "
      f"(accidentally second order), errors equal to Strang within "
      f"{np.abs(err_lie_T / err_strang_T - 1).max():.1e}")
assert abs(slope_lie_T + 2) < 0.1

# Both splittings are exactly unitary whatever the step: norm is conserved.
norm_drift = abs(np.linalg.norm(split_step(psi0, t_total, 50, "lie")) - 1)
print(f"  norm drift of the 50-step Lie-Trotter run: {norm_drift:.1e}")
assert norm_drift < 1e-12

# %% [markdown]
# ## Figure

# %%
fig, axes = plt.subplots(1, 3, figsize=(15, 4.3))

ax = axes[0]
ax.semilogy(np.arange(len(partial_errors)), np.maximum(partial_errors, 1e-17), "o-", ms=3)
ax.set_xlabel("number of nested commutators kept")
ax.set_ylabel(r"$\Vert e^{A}Be^{-A} - \mathrm{partial\ sum}\Vert$")
ax.set_title("Hadamard lemma")

ax = axes[1]
for n in range(4):
    ax.loglog(epsilons, errors[n], "o-", label=f"through degree {n + 1}: slope {slopes[n]:.2f}")
ax.set_xticks([0.025, 0.05, 0.1, 0.2, 0.4])
ax.set_xticklabels(["0.025", "0.05", "0.1", "0.2", "0.4"])
ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
ax.set_xlabel(r"$\epsilon$  ($X=\epsilon A$, $Y=\epsilon B$, dimensionless)")
ax.set_ylabel(r"$\Vert \log(e^Xe^Y) - \mathrm{BCH\ partial\ sum}\Vert$")
ax.set_title("BCH truncation error")
ax.legend(fontsize=8)

ax = axes[2]
ax.loglog(steps, err_lie, "o-", label=f"Lie-Trotter: slope {slope_lie:.2f}")
ax.loglog(steps, err_strang, "s-", label=f"Strang: slope {slope_strang:.2f}")
ax.set_xlabel("number of time steps in 0.3 period")
ax.set_ylabel(r"$\Vert\psi_{\mathrm{split}} - \psi_{\mathrm{exact}}\Vert$")
ax.set_title("Split-step propagation, electron in a 0.1 eV well")
ax.legend(fontsize=8)

fig.tight_layout()
fig.savefig(FIG / "bch_and_splitting.png", dpi=150, bbox_inches="tight")
print(f"\nsaved {FIG / 'bch_and_splitting.png'}")
