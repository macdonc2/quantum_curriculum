# %% [markdown]
# # Module 17, script 01: Fisher information for Ramsey interferometry with N atoms
#
# Product states, GHZ states and spin-squeezed states, with and without dephasing.
# The script shows the standard quantum limit, the Heisenberg limit, and why
# independent dephasing brings every state back to 1/sqrt(N) scaling.

# %%
"""Classical and quantum Fisher information for Ramsey interferometry.

What it computes
----------------
1. Classical Fisher information (README eq. 1.1) of the Ramsey signal
   P = (1 + V cos(phi))/2 measured on N independent atoms, against the closed form
   F = N V^2 sin^2(phi) / (1 - V^2 cos^2(phi)) (eq. 1.3). The definition (1.1) is
   also evaluated directly, as a sum over the N + 1 possible atom counts of the
   binomial distribution with a numerical derivative, which tests the additivity
   over atoms that (1.3) assumes. A Monte Carlo maximum-likelihood estimate of phi
   is shown to reach the Cramer-Rao bound (eq. 1.2).
2. Quantum Fisher information (eq. 1.6) of N-qubit states for the phase encoded by
   exp(-i phi J_z), computed from the eigen-decomposition of the density matrix:
   coherent spin state F_Q = N (eq. 2.5), GHZ state F_Q = N^2 (eq. 2.6).
3. The same states after independent dephasing of every atom (single-atom coherence
   multiplied by exp(-gamma T)). Checks F_Q = N exp(-2 gamma T) for the product state
   and F_Q = N^2 exp(-2 N gamma T) for GHZ (eqs. 3.2, 3.3).
4. Frequency estimation in a fixed total time tau: the variance is
   1/(tau T F_Q(T)), minimised over the Ramsey time T. Product and GHZ states both
   give 2 e gamma/(N tau) (eq. 3.3); a spin-squeezed state does better, but no state
   beats 2 gamma/(N tau) (eq. 3.5). The script verifies the bound
   F_Q <= N V^2/(1 - V^2) for every state it builds.
5. The error-propagation formula for a squeezed state with dephasing (eq. 3.4),
   compared with the exact quantum Fisher information for small N, and evaluated
   for large N.

Units
-----
Phases in rad. Time in units of 1/gamma, where gamma = 1/T_2 is the single-atom
dephasing rate; frequencies in units of gamma.

What to expect
--------------
All assertions pass. figures/fisher_ramsey.png has four panels: (a) classical Fisher
information across the fringe, (b) F_Q against N for the three families, (c) the
frequency variance against Ramsey time, (d) the best achievable variance against N,
lying between the product-state value and the bound, a factor e apart.
"""
from math import comb
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.linalg import expm
from scipy.optimize import minimize, minimize_scalar
from scipy.stats import binom

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)
rng = np.random.default_rng(17)

# %% [markdown]
# ## 1. Classical Fisher information of a Ramsey fringe, and the Cramér–Rao bound


# %%
def fisher_binomial(phi, V, N):
    """Classical Fisher information (rad^-2) about phi of N independent atoms,
    each found in |1> with probability P = (1 + V cos phi)/2. README eq. (1.1)."""
    P = 0.5 * (1 + V * np.cos(phi))  # excitation probability (dimensionless)
    dP = -0.5 * V * np.sin(phi)  # dP/dphi (rad^-1)
    return N * dP**2 / (P * (1 - P))


def fisher_from_definition(phi, V, N, dphi=1e-5):
    """README eq. (1.1) evaluated directly (rad^-2): the sum over the N + 1 possible
    counts n of [d p(n|phi)/d phi]^2 / p(n|phi), with p(n|phi) the binomial distribution
    of the number of atoms found in |1>. The derivative is a central difference of
    step dphi (rad). No use is made of the additivity of Fisher information."""
    n = np.arange(N + 1)  # possible numbers of atoms detected in |1>
    P = lambda x: 0.5 * (1 + V * np.cos(x))  # single-atom excitation probability
    p0 = binom.pmf(n, N, P(phi))
    dp = (binom.pmf(n, N, P(phi + dphi)) - binom.pmf(n, N, P(phi - dphi))) / (2 * dphi)  # rad^-1
    keep = p0 > 1e-300  # outcomes of negligible probability contribute nothing
    return float(np.sum(dp[keep] ** 2 / p0[keep]))


phi_grid = np.linspace(0.02, np.pi - 0.02, 400)  # Ramsey phase, rad
N_atoms = 1000  # atoms per shot (dimensionless)
print("1. Classical Fisher information of the Ramsey signal, N = 1000 atoms")
for V in (1.0, 0.9, 0.5):  # fringe visibility (dimensionless)
    F_num = fisher_binomial(phi_grid, V, N_atoms)
    F_closed = N_atoms * V**2 * np.sin(phi_grid) ** 2 / (1 - V**2 * np.cos(phi_grid) ** 2)
    assert np.allclose(F_num, F_closed, rtol=1e-10)
    print(f"   V = {V:.1f}: F/N at mid-fringe = {fisher_binomial(np.pi/2, V, 1):.4f} (V^2 = {V**2:.4f}),"
          f" at phi = 0.1 rad = {fisher_binomial(0.1, V, 1):.4f}")
assert np.allclose(fisher_binomial(phi_grid, 1.0, N_atoms), N_atoms)  # V = 1: F = N at every phase
# Independent test of eq. (1.3): the definition (1.1) summed over the full binomial distribution.
worst = 0.0  # largest relative deviation found
for V in (1.0, 0.9, 0.5):
    for phi in (0.3, 1.1, np.pi / 2, 2.6):  # rad
        F_def = fisher_from_definition(phi, V, N_atoms)
        F_13 = N_atoms * V**2 * np.sin(phi) ** 2 / (1 - V**2 * np.cos(phi) ** 2)  # eq. (1.3)
        worst = max(worst, abs(F_def / F_13 - 1))
        assert np.isclose(F_def, F_13, rtol=1e-5)
print(f"   eq. (1.1) summed over all {N_atoms + 1} outcomes agrees with eq. (1.3): largest relative deviation {worst:.1e}")

# Maximum-likelihood estimation from simulated data.
phi_true = 1.1  # true phase, rad
V_mc = 0.9  # visibility
n_trials = 20000  # number of simulated experiments
P_true = 0.5 * (1 + V_mc * np.cos(phi_true))
counts = rng.binomial(N_atoms, P_true, size=n_trials)  # atoms detected in |1> in each experiment
cos_hat = np.clip((2 * counts / N_atoms - 1) / V_mc, -1, 1)
phi_hat = np.arccos(cos_hat)  # maximum-likelihood estimate on (0, pi), rad
var_mle = phi_hat.var()
crb = 1.0 / fisher_binomial(phi_true, V_mc, N_atoms)  # Cramer-Rao bound, rad^2
print(f"   MLE of phi from {n_trials} simulated shots: variance {var_mle:.4e} rad^2,"
      f" Cramer-Rao bound {crb:.4e} rad^2, ratio {var_mle/crb:.3f}")
assert abs(var_mle / crb - 1) < 0.04  # the estimator is efficient to within sampling error

# %% [markdown]
# ## 2. Quantum Fisher information of N-qubit states
#
# Convention: |0> has Z = +1, J_z = (1/2) sum Z_i (dimensionless), the phase is
# encoded by U = exp(-i phi J_z). A basis state is labelled by an integer whose bits
# are the qubit values; J_z is diagonal with value N/2 - (number of ones).


# %%
def popcount(x):
    """Number of set bits of each integer in the array x."""
    x = np.asarray(x).copy()
    c = np.zeros_like(x)
    while np.any(x):
        c += x & 1
        x >>= 1
    return c


def jz_diag(N):
    """Diagonal of J_z in the computational basis of N qubits (dimensionless)."""
    return N / 2 - popcount(np.arange(2**N))


def dephase(rho, N, gT):
    """Independent dephasing of every qubit: the element between bit strings x and y is
    multiplied by exp(-gT * d(x, y)), d the Hamming distance. gT = gamma * T."""
    idx = np.arange(2**N)
    d = popcount(idx[:, None] ^ idx[None, :])
    return rho * np.exp(-gT * d)


def qfi(rho, G_diag):
    """Quantum Fisher information, README eq. (1.6), for a generator diagonal in the
    computational basis. rho is a density matrix; returns rad^-2."""
    p, vecs = np.linalg.eigh(rho)
    drho = -1j * (G_diag[:, None] - G_diag[None, :]) * rho  # d rho / d phi = -i [G, rho]
    A = vecs.conj().T @ drho @ vecs
    s = p[:, None] + p[None, :]
    mask = s > 1e-12
    return float(2 * np.sum(np.abs(A[mask]) ** 2 / s[mask]))


def css_x(N):
    """Coherent spin state along +x: every qubit in (|0> + |1>)/sqrt(2)."""
    return np.full(2**N, 2 ** (-N / 2), dtype=complex)


def ghz(N):
    psi = np.zeros(2**N, dtype=complex)
    psi[0] = psi[-1] = 1 / np.sqrt(2)
    return psi


def spin_matrices(N):
    """J_x, J_y, J_z (dimensionless) in the symmetric subspace, basis |J, m>, m = J..-J."""
    J = N / 2
    m = J - np.arange(N + 1)
    jp = np.zeros((N + 1, N + 1))
    for i in range(1, N + 1):  # J_+ |m> = sqrt(J(J+1) - m(m+1)) |m+1>
        jp[i - 1, i] = np.sqrt(J * (J + 1) - m[i] * (m[i] + 1))
    return 0.5 * (jp + jp.T), -0.5j * (jp - jp.T), np.diag(m)


def oat_symmetric(N, mu, nu):
    """One-axis-twisted state exp(-i nu J_x) exp(-i (mu/2) J_z^2) |CSS along x>
    in the symmetric subspace (README eq. 4.2 with mu = 2 chi t)."""
    Jx, _, Jz = spin_matrices(N)
    k = np.arange(N + 1)  # number of qubits in |1>; m = N/2 - k
    c = np.sqrt(np.array([comb(N, int(i)) for i in k], dtype=float)) / 2 ** (N / 2)
    c = np.exp(-0.5j * mu * np.diag(Jz) ** 2) * c
    return expm(-1j * nu * Jx) @ c


def embed(c_sym, N):
    """Write a symmetric-subspace state (Dicke amplitudes c_k) in the 2^N basis."""
    k = popcount(np.arange(2**N))
    norm = np.sqrt(np.array([comb(N, int(i)) for i in range(N + 1)], dtype=float))
    return (c_sym / norm)[k]


def proj(psi):
    return np.outer(psi, psi.conj())


print("2. Quantum Fisher information without noise")
Ns = np.arange(2, 9)  # atom numbers used for exact density-matrix calculations
F_css, F_ghz = [], []
for N in Ns:
    G = jz_diag(N)
    f1, f2 = qfi(proj(css_x(N)), G), qfi(proj(ghz(N)), G)
    assert np.isclose(f1, N, rtol=1e-9) and np.isclose(f2, N**2, rtol=1e-9)
    # pure-state formula F_Q = 4 Var(J_z), eq. (1.5)
    for psi, f in ((css_x(N), f1), (ghz(N), f2)):
        w = np.abs(psi) ** 2
        assert np.isclose(4 * (w @ G**2 - (w @ G) ** 2), f, rtol=1e-9)
    F_css.append(f1)
    F_ghz.append(f2)
    print(f"   N = {N}: product state F_Q = {f1:.6f} (N = {N}),  GHZ F_Q = {f2:.6f} (N^2 = {N**2})")

# %% [markdown]
# ## 3. Independent dephasing

# %%
print("3. Quantum Fisher information with independent dephasing, gamma T = 0.2")
gT_demo = 0.2  # gamma * T (dimensionless)
for N in Ns:
    G = jz_diag(N)
    f1 = qfi(dephase(proj(css_x(N)), N, gT_demo), G)
    f2 = qfi(dephase(proj(ghz(N)), N, gT_demo), G)
    assert np.isclose(f1, N * np.exp(-2 * gT_demo), rtol=1e-8)
    assert np.isclose(f2, N**2 * np.exp(-2 * N * gT_demo), rtol=1e-8)
    bound = N * np.exp(-2 * gT_demo) / (1 - np.exp(-2 * gT_demo))  # eq. (3.5)
    assert f1 <= bound and f2 <= bound
    print(f"   N = {N}: product {f1:.4f} = N e^(-2gT);  GHZ {f2:.4f} = N^2 e^(-2NgT);  bound {bound:.3f}")

# The dephased GHZ state: the parity measurement attains its quantum Fisher information
# only where the fringe is steepest.
N = 6
V_N = np.exp(-N * gT_demo)  # GHZ fringe visibility after dephasing
phi_par = np.linspace(0.01, np.pi / N - 0.01, 200)
F_parity = N**2 * V_N**2 * np.sin(N * phi_par) ** 2 / (1 - V_N**2 * np.cos(N * phi_par) ** 2)
assert np.isclose(F_parity.max(), N**2 * V_N**2, rtol=1e-3)

# %% [markdown]
# ## 4. Frequency estimation in a fixed total time
#
# With nu = tau/T repetitions of a Ramsey sequence of duration T, the variance of the
# frequency estimate is 1/(nu T^2 F_phi(T)) = 1/(tau T F_phi(T)). Below, the quantity
# R = (N tau / 2 gamma) * variance is used: R = e for product and GHZ states at their
# optimal T, and R >= 1 for every state (eq. 3.5).


# %%
def R_of(F_phi, N, gT):
    """Normalised frequency variance N tau var(omega) / (2 gamma) for phase information F_phi
    obtained in an interrogation time T = gT / gamma."""
    return N / (2 * gT * F_phi)


gT_grid = np.linspace(0.005, 1.5, 600)  # gamma * T
N_show = 8
R_css_curve = R_of(N_show * np.exp(-2 * gT_grid), N_show, gT_grid)
R_ghz_curve = R_of(N_show**2 * np.exp(-2 * N_show * gT_grid), N_show, gT_grid)
R_bound_curve = R_of(N_show * np.exp(-2 * gT_grid) / (1 - np.exp(-2 * gT_grid)), N_show, gT_grid)
i1, i2 = R_css_curve.argmin(), R_ghz_curve.argmin()
print("4. Frequency estimation with dephasing, N = 8")
print(f"   product state: optimum gamma T = {gT_grid[i1]:.3f} (1/2 = 0.5), R = {R_css_curve[i1]:.4f} (e = {np.e:.4f})")
print(f"   GHZ state:     optimum gamma T = {gT_grid[i2]:.4f} (1/2N = {0.5/N_show:.4f}), R = {R_ghz_curve[i2]:.4f}")
assert abs(R_css_curve[i1] - np.e) < 2e-3 and abs(R_ghz_curve[i2] - np.e) < 2e-3
assert abs(gT_grid[i1] - 0.5) < 5e-3 and abs(gT_grid[i2] - 0.5 / N_show) < 5e-3
assert np.all(R_bound_curve > 1.0)  # the bound tends to 1 only as T -> 0


def R_squeezed(params, N, G):
    """R for a one-axis-twisted state with twist mu, orientation nu, Ramsey time gT."""
    mu, nu, gT = params
    if gT <= 1e-4 or gT > 3 or mu < 0:
        return 1e6
    rho = dephase(proj(embed(oat_symmetric(N, mu, nu), N)), N, gT)
    return R_of(qfi(rho, G), N, gT)


R_sq_opt, gT_sq_opt = [], []
for N in Ns:
    G = jz_diag(N)
    best = None
    for start in ([1.2 * N ** (-2 / 3), 0.5, 0.3], [0.6 * N ** (-2 / 3), 1.0, 0.4]):
        res = minimize(R_squeezed, start, args=(N, G), method="Nelder-Mead",
                       options={"xatol": 1e-3, "fatol": 1e-5, "maxiter": 220})
        if best is None or res.fun < best.fun:
            best = res
    R_sq_opt.append(best.fun)
    gT_sq_opt.append(best.x[2])
    # every state obeys the channel bound, and here does no worse than the product state
    assert 1.0 < best.fun <= np.e + 1e-6
    print(f"   N = {N}: best twisted state R = {best.fun:.4f} at mu = {best.x[0]:.3f},"
          f" gamma T = {best.x[2]:.3f}   (product: e = 2.7183, bound: 1)")
R_sq_opt = np.array(R_sq_opt)
assert R_sq_opt[-1] < R_sq_opt[0]  # the advantage grows with N but stays below a factor e

# %% [markdown]
# ## 5. Error propagation for a squeezed state with dephasing, eq. (3.4)
#
# Measuring J_y after the Ramsey sequence gives
# var(phi) = [xi^2 + exp(2 gamma T) - 1]/N for a state with squeezing parameter xi^2
# and nearly full polarisation. The exact quantum Fisher information can only be larger.


# %%
def moments_variance(N, mu, gT):
    """Phase variance (rad^2) from measuring the optimally oriented spin component of a
    twisted state after dephasing: Var(J_perp)/<J_x>^2 with dephased moments."""
    Jx, Jy, Jz = spin_matrices(N)
    best = np.inf
    for nu in np.linspace(0, np.pi, 361):
        c = oat_symmetric(N, mu, nu)
        mean_x = np.real(c.conj() @ Jx @ c)
        var_y = np.real(c.conj() @ Jy @ Jy @ c) - np.real(c.conj() @ Jy @ c) ** 2
        mean_x_d = np.exp(-gT) * mean_x  # <J_x> after dephasing
        var_y_d = np.exp(-2 * gT) * var_y + 0.25 * N * (1 - np.exp(-2 * gT))  # Var(J_y) after dephasing
        v = var_y_d / mean_x_d**2
        if v < best:
            best, nu_best = v, nu
    return best, nu_best


N = 8
mu_test, gT_test = 0.35, 0.1
v_mom, nu_mom = moments_variance(N, mu_test, gT_test)
rho = dephase(proj(embed(oat_symmetric(N, mu_test, nu_mom), N)), N, gT_test)
f_exact = qfi(rho, jz_diag(N))
print("5. Squeezed state with dephasing, N = 8, mu = 0.35, gamma T = 0.1")
print(f"   error propagation: var(phi) = {v_mom:.5f} rad^2;  1/F_Q = {1/f_exact:.5f} rad^2;"
      f"  bound (1 - V^2)/(N V^2) = {(np.exp(2*gT_test) - 1)/N:.5f} rad^2")
assert 1 / f_exact <= v_mom * (1 + 1e-9)  # quantum Cramer-Rao bound
assert 1 / f_exact >= (np.exp(2 * gT_test) - 1) / N  # channel bound, eq. (3.5)


def R_formula(xi2, gT):
    """Eq. (3.4): normalised frequency variance for squeezing parameter xi2 (large N)."""
    return (xi2 + np.expm1(2 * gT)) / (2 * gT)


print("   large-N formula (3.4): optimum over T for given squeezing")
for dB in (0, 3, 10, 20):
    xi2 = 10 ** (-dB / 10)
    r = minimize_scalar(lambda g: R_formula(xi2, g), bounds=(1e-4, 2), method="bounded")
    print(f"   {dB:2d} dB of squeezing: best gamma T = {r.x:.3f}, R = {r.fun:.3f},"
          f" gain in variance over the product state = {np.e/r.fun:.3f} (limit e = 2.718)")
    assert 1.0 < r.fun <= np.e + 1e-9

# %% [markdown]
# ## Figure

# %%
fig, ax = plt.subplots(2, 2, figsize=(11, 8.4))

a = ax[0, 0]
for V, col in ((1.0, "k"), (0.9, "C0"), (0.5, "C3")):
    a.plot(phi_grid / np.pi, fisher_binomial(phi_grid, V, 1), color=col, label=f"V = {V}")
a.set_xlabel(r"Ramsey phase $\phi/\pi$")
a.set_ylabel(r"classical Fisher information per atom, $F/N$")
a.set_title("(a) Where on the fringe the information is")
a.legend()

a = ax[0, 1]
a.loglog(Ns, F_css, "o-", label="product state, no noise ($N$)")
a.loglog(Ns, F_ghz, "s-", label="GHZ, no noise ($N^2$)")
F_css_d = [N * np.exp(-2 * gT_demo) for N in Ns]
F_ghz_d = [N**2 * np.exp(-2 * N * gT_demo) for N in Ns]
a.loglog(Ns, F_css_d, "o--", color="C0", alpha=0.6, label=r"product, $\gamma T=0.2$")
a.loglog(Ns, F_ghz_d, "s--", color="C1", alpha=0.6, label=r"GHZ, $\gamma T=0.2$")
a.loglog(Ns, Ns * np.exp(-2 * gT_demo) / (1 - np.exp(-2 * gT_demo)), "k:", label=r"bound (3.5), $\gamma T=0.2$")
a.set_xlabel("number of atoms $N$")
a.set_ylabel(r"quantum Fisher information $F_Q$ (rad$^{-2}$)")
a.set_xticks(Ns)
a.set_xticks([], minor=True)
a.set_xticklabels([str(n) for n in Ns])
a.set_title("(b) Heisenberg scaling and its loss")
a.legend(fontsize=8)

a = ax[1, 0]
a.semilogy(gT_grid, R_css_curve, label="product state")
a.semilogy(gT_grid, R_ghz_curve, label="GHZ")
a.semilogy(gT_grid, R_bound_curve, "k:", label="bound (3.5)")
a.axhline(np.e, color="gray", lw=0.8)
a.axhline(1.0, color="gray", lw=0.8)
a.set_ylim(0.7, 30)
a.set_xlabel(r"Ramsey time $\gamma T$")
a.set_ylabel(r"$N\tau\,\mathrm{var}(\omega)/2\gamma$")
a.set_title(f"(c) Frequency variance against Ramsey time, N = {N_show}")
a.legend()

a = ax[1, 1]
a.plot(Ns, np.full(len(Ns), np.e), "o-", label="product state and GHZ (= e)")
a.plot(Ns, R_sq_opt, "^-", label="best one-axis-twisted state (exact $F_Q$)")
for dB, ls in ((10, "--"), (20, "-.")):  # large-N values from eq. (3.4)
    r = minimize_scalar(lambda g: R_formula(10 ** (-dB / 10), g), bounds=(1e-4, 2), method="bounded")
    a.axhline(r.fun, color="C2", ls=ls, lw=1.0, label=f"eq. (3.4), {dB} dB of squeezing, large $N$")
a.axhline(1.0, color="k", ls=":", label="bound for any state (= 1)")
a.set_xlabel("number of atoms $N$")
a.set_ylabel(r"optimised $N\tau\,\mathrm{var}(\omega)/2\gamma$")
a.set_ylim(0.8, 3.0)
a.set_title("(d) Entanglement buys at most a factor e")
a.legend(fontsize=8)

fig.tight_layout()
fig.savefig(FIG / "fisher_ramsey.png", dpi=150, bbox_inches="tight")
print("figure saved:", FIG / "fisher_ramsey.png")
