"""Module 07, script 01: the divergent perturbation series of the quartic anharmonic oscillator.

Hamiltonian (dimensionless: energies in units of hbar*omega, lengths in units of
sqrt(hbar/(m*omega))):

    H = p^2/2 + x^2/2 + g x^4,        E_0(g) ~ 1/2 + sum_{n>=1} eps_n g^n      (README eq. 7.1)

What the script does
--------------------
1. Computes the Rayleigh-Schrodinger coefficients eps_n EXACTLY (rational arithmetic)
   to order 60 with the Bender-Wu recursion, and checks the first four against the
   textbook values 3/4, -21/8, 333/16, -30885/128 (README eq. 7.2).
2. Checks the large-order law  eps_n -> (-1)^(n+1) sqrt(6)/pi^(3/2) 3^n Gamma(n+1/2)
   (README eq. 7.3), including its leading 1/n correction.
3. Computes the "exact" E_0(g) by diagonalising H in a harmonic-oscillator basis
   (converged in basis size) and compares with partial sums of the series:
   the error first falls, reaches a minimum near order n* ~ 1/(3g), then grows
   without bound.  The minimum error is compared with exp(-1/(3g)) (README eq. 7.5).
4. Borel-sums the same coefficients (README eq. 7.6), continuing the Borel transform
   with a conformal map, and shows that the divergent series nevertheless determines
   E_0(g), even at g = 1.

Expect: assertions pass; figure figures/anharmonic_divergence.png with three panels.
"""
# %%
from fractions import Fraction
from math import comb, exp, factorial, gamma, pi, sqrt
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import quad
from scipy.linalg import eigvalsh

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)

# %% [markdown]
# ## 1. Exact Rayleigh-Schrodinger coefficients (Bender-Wu recursion)
#
# Write psi(x) = exp(-x^2/2) * sum_n g^n B_n(x), with B_n(x) = sum_j b[n][j] x^(2j)
# a polynomial of degree 4n, normalised by psi(0) = 1 (b[0][0] = 1, b[n][0] = 0).
# Substituting into H psi = E psi and collecting powers of g and x gives
#
#   2j b[n][j] = (j+1)(2j+1) b[n][j+1] - b[n-1][j-2] + sum_{k=1}^{n-1} eps_k b[n-k][j],
#   eps_n = -b[n][1].

# %%
NMAX = 60  # highest perturbative order computed (dimensionless)


def bender_wu(nmax):
    """Return [eps_1, ..., eps_nmax] as exact Fractions (units of hbar*omega)."""
    b = [[Fraction(0)] * (2 * nmax + 3) for _ in range(nmax + 1)]  # b[n][j], coefficient of g^n x^(2j)
    b[0][0] = Fraction(1)
    eps = [Fraction(0)] * (nmax + 1)  # eps[n], coefficient of g^n in E_0
    for n in range(1, nmax + 1):
        for j in range(2 * n, 0, -1):
            acc = (j + 1) * (2 * j + 1) * b[n][j + 1]
            if j >= 2:
                acc -= b[n - 1][j - 2]
            for k in range(1, n):
                if j <= 2 * (n - k):
                    acc += eps[k] * b[n - k][j]
            b[n][j] = acc / (2 * j)
        eps[n] = -b[n][1]
    return eps[1:]


eps = bender_wu(NMAX)  # exact coefficients eps_1..eps_60
known = [Fraction(3, 4), Fraction(-21, 8), Fraction(333, 16), Fraction(-30885, 128)]
print("First coefficients eps_n of E_0(g) = 1/2 + sum eps_n g^n:")
for n, (c, k) in enumerate(zip(eps, known), start=1):
    print(f"  eps_{n} = {c}   (textbook {k})")
    assert c == k, "Bender-Wu recursion disagrees with the known low-order coefficients"
print(f"  eps_5 = {eps[4]},  eps_6 = {eps[5]}")

# %% [markdown]
# ## 2. Large-order behaviour
#
# Bender and Wu (1969, 1973): eps_n ~ (-1)^(n+1) sqrt(6)/pi^(3/2) 3^n Gamma(n+1/2) * (1 - 95/(72 n) + ...).

# %%
orders = np.arange(1, NMAX + 1)  # perturbative order n
bw_leading = np.array(
    [(-1) ** (n + 1) * sqrt(6) / pi**1.5 * 3.0**n * gamma(n + 0.5) for n in orders]
)  # leading asymptotic form of eps_n
ratio = np.array([float(c) for c in eps]) / bw_leading  # should tend to 1 as n -> infinity
print("\nRatio eps_n / (Bender-Wu leading asymptote):")
for n in (5, 10, 20, 40, 60):
    print(f"  n = {n:2d}: ratio = {ratio[n-1]:.5f},   1 - 95/(72 n) = {1 - 95/(72*n):.5f}")
assert abs(ratio[-1] - 1) < 0.03, "large-order law not approached"
assert abs(ratio[-1] - (1 - 95 / (72 * NMAX))) < 1e-3, "1/n correction to the large-order law is off"
# consecutive ratio eps_{n+1}/eps_n -> -3 (n + 1/2): zero radius of convergence
r_consec = float(eps[-1] / eps[-2])
print(f"  eps_60/eps_59 = {r_consec:.3f};  -3(n+1/2) at n=59 is {-3*59.5:.1f}")

# %% [markdown]
# ## 3. Exact energies by matrix diagonalisation

# %%


def exact_levels(g, nbasis=220, nlev=1):
    """Lowest eigenvalues of p^2/2 + x^2/2 + g x^4 in an oscillator basis of size nbasis."""
    n = np.arange(nbasis)
    a = np.diag(np.sqrt(n[1:]), 1)  # annihilation operator
    x = (a + a.T) / sqrt(2)  # position operator in oscillator units
    x2 = x @ x
    h = np.diag(n + 0.5) + g * (x2 @ x2)
    # the last few rows of x^4 are corrupted by truncation; the low levels do not notice
    return eigvalsh(h)[:nlev]


G_LIST = [0.02, 0.05, 0.1, 0.2]  # couplings g used for the partial-sum plot (dimensionless)
exact = {}
for g in G_LIST + [0.5, 1.0]:
    e_a = exact_levels(g, 160)[0]
    e_b = exact_levels(g, 220)[0]
    assert abs(e_a - e_b) < 1e-11, "basis not converged"
    exact[g] = e_b
    print(f"  exact E_0(g={g}) = {e_b:.12f}")
# literature value for g = 1 (e.g. Bender & Wu; Vinette & Cizek): 0.803770651234...
assert abs(exact[1.0] - 0.803770651234) < 1e-10

# %% [markdown]
# ## 4. Partial sums: convergence, optimal truncation, divergence

# %%
fig, axes = plt.subplots(1, 3, figsize=(16, 4.6))
ax = axes[0]
best = {}
for g in G_LIST:
    partial = Fraction(1, 2)
    gq = Fraction(g).limit_denominator(10**6)
    err = []
    for c in eps:
        partial += c * gq ** (len(err) + 1)
        err.append(abs(float(partial) - exact[g]))
    err = np.array(err)
    nstar = int(np.argmin(err)) + 1
    best[g] = (nstar, err[nstar - 1], err[39])
    ax.semilogy(orders, err, "o-", ms=3, label=f"g = {g}")
    ax.axvline(1 / (3 * g), color=ax.lines[-1].get_color(), ls=":", lw=0.8)
ax.set_ylim(1e-12, 1e6)
ax.set_xlim(0, 45)
ax.set_xlabel("order of truncation N")
ax.set_ylabel(r"$|E_0^{(N)}(g) - E_0^{\rm exact}(g)|$  (units of $\hbar\omega$)")
ax.set_title("Partial sums of the perturbation series")
ax.legend()

print("\nOptimal truncation (dotted lines in the figure mark 1/(3g)):")
for g in G_LIST:
    nstar, emin, _ = best[g]
    print(
        f"  g = {g:5.2f}: best order N* = {nstar:2d} (1/(3g) = {1/(3*g):5.1f}), "
        f"min error = {emin:.2e}, exp(-1/(3g)) = {exp(-1/(3*g)):.2e}"
    )
    # optimal order tracks 1/(3g) and the best error tracks exp(-1/(3g)) within a modest prefactor
    assert abs(nstar - 1 / (3 * g)) <= 2.5
    assert 0.02 < emin / exp(-1 / (3 * g)) < 5
# the series really diverges: at g = 0.1 the best partial sum (order 2) is good to 1e-2,
# while the 40th partial sum is wrong by more than 1e20
print(f"  g = 0.1: error of the 40th partial sum = {best[0.1][2]:.2e}")
assert best[0.1][1] < 2e-2 and best[0.1][2] > 1e20

ax = axes[1]
ax.plot(orders, ratio, "ko", ms=3, label=r"exact $\epsilon_n$ / leading asymptote")
ax.plot(orders, 1 - 95 / (72 * orders), "r-", lw=1, label=r"$1 - 95/(72n)$")
ax.axhline(1, color="gray", lw=0.6)
ax.set_ylim(0.5, 1.05)
ax.set_xlabel("order n")
ax.set_ylabel(r"$\epsilon_n \,/\, [(-1)^{n+1}\sqrt{6}\,\pi^{-3/2}\,3^n\,\Gamma(n+\frac{1}{2})]$")
ax.set_title("Large-order (Bender-Wu) behaviour")
ax.legend()

# %% [markdown]
# ## 5. Borel summation
#
# Borel transform  B(t) = sum_n eps_n t^n / n!  has radius of convergence 1/3, with its
# nearest singularity at t = -1/3 (from the large-order law).  To continue it along the
# whole positive axis, map the t plane cut along (-inf, -1/3] onto the unit disc,
#
#     w(t) = (sqrt(1 + 3t) - 1) / (sqrt(1 + 3t) + 1),      t = 4 w / (3 (1 - w)^2),
#
# and re-expand B in powers of w.  Every t >= 0 has 0 <= w < 1, inside the disc of
# convergence, so the re-expanded series converges on the whole integration range of
#
#     E_0(g) = 1/2 + int_0^inf exp(-t) B(g t) dt.                       (README eq. 7.6)
#
# From t^n = (4/3)^n w^n (1 - w)^(-2n):  B = sum_j d_j w^j with
#     d_j = sum_{n=1}^{j} (eps_n / n!) (4/3)^n C(n + j - 1, j - n).

# %%
borel = [Fraction(0)] + [eps[n - 1] / factorial(n) for n in range(1, NMAX + 1)]  # eps_n / n!
d_conf = np.array(
    [
        float(sum(borel[n] * Fraction(4, 3) ** n * comb(n + j - 1, j - n) for n in range(1, j + 1)))
        for j in range(NMAX + 1)
    ]
)  # coefficients of B in powers of the conformal variable w (computed exactly, then floated)


def borel_sum(g, nterms):
    """Borel sum of the series using only its first `nterms` coefficients eps_1..eps_nterms."""

    def integrand(t):
        root = np.sqrt(1 + 3 * g * t)
        w = (root - 1) / (root + 1)
        return np.exp(-t) * np.polyval(d_conf[nterms::-1], w)

    # exp(-60) ~ 1e-26, so truncating the Laplace integral at t = 60 is harmless
    return 0.5 + quad(integrand, 0, 60, limit=400, epsabs=1e-13, epsrel=1e-12)[0]


ax = axes[2]
n_list = np.arange(2, NMAX + 1, 2)  # number of perturbative coefficients used
print("\nBorel summation (conformal mapping) of the same divergent series:")
for g in (0.1, 0.5, 1.0):
    errs = np.array([abs(borel_sum(g, n) - exact[g]) for n in n_list])
    ax.semilogy(n_list, np.maximum(errs, 1e-17), "s-", ms=3, label=f"g = {g}")
    print(
        f"  g = {g}: 12 terms -> error {errs[5]:.1e}, 30 terms -> {errs[14]:.1e}, 60 terms -> {errs[-1]:.1e}"
        f"   (E_0 = {borel_sum(g, NMAX):.10f}, exact {exact[g]:.10f})"
    )
ax.set_xlabel("number of series coefficients used")
ax.set_ylabel(r"|Borel sum − exact|  (units of $\hbar\omega$)")
ax.set_title("Borel summation of the same divergent series")
ax.legend()
fig.tight_layout()
fig.savefig(FIG / "anharmonic_divergence.png", dpi=150, bbox_inches="tight")

assert abs(borel_sum(0.1, 30) - exact[0.1]) < 1e-12
assert abs(borel_sum(1.0, 30) - exact[1.0]) < 1e-5  # g = 1: raw series useless, Borel sum good to 1e-5
assert abs(borel_sum(1.0, 60) - exact[1.0]) < 1e-7
print("\nAll checks passed.")
