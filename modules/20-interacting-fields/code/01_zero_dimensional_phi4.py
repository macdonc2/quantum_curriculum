"""Module 20, script 01: zero-dimensional phi^4 theory.

What the script does
--------------------
The "path integral" of a field theory with no spacetime at all is one ordinary integral,

    Z(lam) = int dphi/sqrt(2 pi) exp(-phi^2/2 - lam phi^4/4!)            (README eq. 4.1)

Every step of perturbation theory can be carried out on it and checked against the exact
answer, which in a real field theory is never available.

1. Exact Z by quadrature against the closed form with a modified Bessel function,
       Z = sqrt(3/(2 pi lam)) exp(3/(4 lam)) K_{1/4}(3/(4 lam)).
2. The perturbation series Z ~ sum_n a_n lam^n with a_n = (-1)^n (4n-1)!!/(n! 24^n)
   (README eq. 4.2), and a brute-force enumeration of Wick pairings at orders 1 and 2 that
   sorts the pairings by diagram and recovers the symmetry factors 1/8, 1/16, 1/48.
3. ln Z (connected vacuum diagrams only, README eq. 4.3) and the two-point function
   G = <phi^2>, whose inverse gives the self-energy Sigma = 1/G - 1, the sum of
   one-particle-irreducible diagrams (README eq. 4.4).
4. Large orders: a_n -> (-2/3)^n (n-1)!/(sqrt(2) pi) (README eq. 4.5).  The series
   diverges for every lam; the partial sums are best at order n* ~ 3/(2 lam), where the
   error is of order exp(-3/(2 lam)).
5. Borel summation (README eq. 4.6).  The Borel transform is the hypergeometric function
   2F1(1/4, 3/4; 1; -2t/3), singular at t = -3/2.  Integrating it against exp(-t) returns
   the exact Z.  The same is done using only the first N coefficients, continued by the
   conformal map t = 6w/(1-w)^2 that sends the cut t-plane to the unit disc.

Units: none.  phi and lam are pure numbers; the "propagator" is 1.

Expect: every assertion passes; figure figures/zero_dimensional_phi4.png with four panels.

Run from the repository root:
  .venv/bin/python modules/20-interacting-fields/code/01_zero_dimensional_phi4.py
"""
# %%
from fractions import Fraction
from itertools import combinations
from math import comb, exp, factorial, pi, sqrt
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import quad
from scipy.special import hyp2f1, kve

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)

# %% [markdown]
# ## 1. The exact integral


# %%
def z_quad(lam):
    """Z(lam) by direct quadrature (dimensionless)."""
    val, _ = quad(lambda p: np.exp(-0.5 * p * p - lam * p**4 / 24.0), -np.inf, np.inf,
                  epsabs=1e-14, epsrel=1e-13)
    return val / sqrt(2.0 * pi)


def z_exact(lam):
    """Closed form: sqrt(3/(2 pi lam)) e^{3/(4 lam)} K_{1/4}(3/(4 lam)).

    kve(v, x) = K_v(x) e^{x}, so the exponential never overflows."""
    return sqrt(3.0 / (2.0 * pi * lam)) * kve(0.25, 3.0 / (4.0 * lam))


def g_exact(lam):
    """Exact two-point function G = <phi^2> (dimensionless)."""
    num, _ = quad(lambda p: p * p * np.exp(-0.5 * p * p - lam * p**4 / 24.0), -np.inf, np.inf,
                  epsabs=1e-14, epsrel=1e-13)
    return num / sqrt(2.0 * pi) / z_quad(lam)


print("1. Exact Z(lam): quadrature against the Bessel-function closed form")
for lam in (0.01, 0.1, 1.0, 10.0):
    zq, zb = z_quad(lam), z_exact(lam)
    print(f"   lam = {lam:6.2f}   quad = {zq:.12f}   Bessel = {zb:.12f}")
    assert abs(zq - zb) < 1e-10

# %% [markdown]
# ## 2. The perturbation series and what its coefficients count
#
# Expanding exp(-lam phi^4/4!) and using <phi^{2k}> = (2k-1)!! (the number of ways of
# pairing 2k objects, which is Wick's theorem with propagator 1) gives a_n exactly.


# %%
def double_factorial_odd(k):
    """(2k-1)!! = number of complete pairings of 2k objects."""
    out = 1
    for j in range(1, 2 * k, 2):
        out *= j
    return out


def a_coeff(n):
    """Coefficient of lam^n in Z, as an exact fraction."""
    return Fraction((-1) ** n * double_factorial_odd(2 * n), factorial(n) * 24**n)


NMAX = 60  # highest order kept
A = [a_coeff(n) for n in range(NMAX + 1)]
print("\n2. Series coefficients a_n of Z:", ", ".join(str(a) for a in A[:5]))
assert A[1] == Fraction(-1, 8) and A[2] == Fraction(35, 384)


def all_pairings(points):
    """Generate every complete pairing of a list of labelled points."""
    if not points:
        yield []
        return
    first = points[0]
    for i in range(1, len(points)):
        rest = points[1:i] + points[i + 1:]
        for tail in all_pairings(rest):
            yield [(first, points[i])] + tail


def classify_order_two():
    """Sort the 105 pairings of two phi^4 vertices by diagram.

    Each vertex has four legs; a point is (vertex, leg).  A pairing is characterised by the
    number of lines joining vertex 0 to vertex 1: 0 (two separate figure-eights),
    2 (two vertices joined by two lines, one self-loop each) or 4 (four lines)."""
    pts = [(v, leg) for v in range(2) for leg in range(4)]
    counts = {0: 0, 2: 0, 4: 0}
    for pairing in all_pairings(pts):
        n_cross = sum(1 for a, b in pairing if a[0] != b[0])
        counts[n_cross] += 1
    return counts


n1 = sum(1 for _ in all_pairings([(0, leg) for leg in range(4)]))
c2 = classify_order_two()
print(f"   order 1: {n1} pairings -> weight {Fraction(n1, 24)} = 1/S with S = 8 (figure-eight)")
print(f"   order 2: pairings by number of lines joining the two vertices: {c2}")
norm2 = factorial(2) * 24**2  # 1/n! from the exponential and (1/4!)^n from the vertices
w_disc, w_two, w_four = (Fraction(c2[k], norm2) for k in (0, 2, 4))
print(f"            weights: disconnected {w_disc}, two-line {w_two}, four-line {w_four}")
assert n1 == 3 and c2 == {0: 9, 2: 72, 4: 24}
assert w_disc == Fraction(1, 2) * Fraction(1, 8) ** 2  # (figure-eight)^2 / 2!
assert w_two == Fraction(1, 16) and w_four == Fraction(1, 48)
assert w_disc + w_two + w_four == A[2]

# %% [markdown]
# ## 3. Connected diagrams (ln Z) and one-particle-irreducible diagrams (Sigma)
#
# Power-series logarithm and inverse in exact rational arithmetic.


# %%
def series_log(a, nmax):
    """Coefficients of ln(sum a_n x^n) with a_0 = 1, to order nmax."""
    out = [Fraction(0)] * (nmax + 1)
    for n in range(1, nmax + 1):
        s = n * a[n]
        for k in range(1, n):
            s -= k * out[k] * a[n - k]
        out[n] = s / n
    return out


def series_div(num, den, nmax):
    """Coefficients of num(x)/den(x), den_0 = 1, to order nmax."""
    out = [Fraction(0)] * (nmax + 1)
    for n in range(nmax + 1):
        s = num[n]
        for k in range(1, n + 1):
            s -= den[k] * out[n - k]
        out[n] = s
    return out


NS = 8
W = series_log(A, NS)  # ln Z: sum of connected vacuum diagrams
# <phi^2 phi^{4n}> = (4n+1)!!, so the numerator of G has coefficients
B2 = [Fraction((-1) ** n * double_factorial_odd(2 * n + 1), factorial(n) * 24**n)
      for n in range(NS + 1)]
G = series_div(B2, A, NS)  # full two-point function: vacuum bubbles divide out
INV_G = series_div([Fraction(1)] + [Fraction(0)] * NS, G, NS)
SIGMA = [INV_G[0] - 1] + INV_G[1:]  # G = 1/(1 + Sigma)

print("\n3. ln Z   :", ", ".join(str(w) for w in W[:5]))
print("   G      :", ", ".join(str(g) for g in G[:5]))
print("   Sigma  :", ", ".join(str(s) for s in SIGMA[:5]))
assert W[1] == Fraction(-1, 8)
assert W[2] == Fraction(1, 16) + Fraction(1, 48)  # the two connected two-vertex diagrams
assert G[1] == Fraction(-1, 2)  # tadpole, S = 2
assert G[2] == Fraction(1, 4) + Fraction(1, 4) + Fraction(1, 6)  # chain, nested, sunset
assert SIGMA[1] == Fraction(1, 2)
assert SIGMA[2] == -(Fraction(1, 4) + Fraction(1, 6))  # only the two 1PI diagrams survive
lam_small = 0.05
g_series = sum(float(G[n]) * lam_small**n for n in range(NS + 1))
print(f"   G(lam = {lam_small}): exact {g_exact(lam_small):.10f}, series to order {NS} {g_series:.10f}")
assert abs(g_series - g_exact(lam_small)) < 1e-7  # size of the first omitted term

# %% [markdown]
# ## 4. Large orders, divergence and optimal truncation

# %%
def a_large_order(n):
    """Leading large-order form (-2/3)^n (n-1)!/(sqrt(2) pi)."""
    return (-2.0 / 3.0) ** n * factorial(n - 1) / (sqrt(2.0) * pi)


ratios = np.array([float(A[n]) / a_large_order(n) for n in range(1, NMAX + 1)])
print("\n4. a_n / [(-2/3)^n (n-1)!/(sqrt2 pi)] at n = 10, 30, 60:",
      ", ".join(f"{ratios[n - 1]:.5f}" for n in (10, 30, 60)))
assert abs(ratios[-1] - 1.0) < 0.005
# the first correction is -3/(16 n): check it
assert abs((ratios[-1] - 1.0) * NMAX + 3.0 / 16.0) < 0.01

LAMS = (0.1, 0.3, 1.0)  # couplings shown in the figure
partial_err = {}
print("   optimal truncation:")
for lam in LAMS:
    exact = z_exact(lam)
    partial = np.cumsum([float(A[n]) * lam**n for n in range(NMAX + 1)])
    err = np.abs(partial - exact)
    partial_err[lam] = err
    n_best = int(np.argmin(err))
    print(f"   lam = {lam:4.1f}: best order {n_best:2d} (3/(2 lam) = {1.5 / lam:5.1f}), "
          f"smallest error {err[n_best]:.2e}, exp(-3/(2 lam)) = {exp(-1.5 / lam):.2e}")
    assert abs(n_best - 1.5 / lam) <= 2.0
    assert err[-1] > 1e3 * err[n_best]  # the series has long since diverged
    assert 0.02 * exp(-1.5 / lam) < err[n_best] < 2.0 * exp(-1.5 / lam)

# %% [markdown]
# ## 5. Borel summation
#
# B(t) = sum a_n t^n/n! = 2F1(1/4, 3/4; 1; -2t/3) converges for |t| < 3/2 and continues to
# the whole positive axis.  Z(lam) = int_0^inf e^{-t} B(lam t) dt.


# %%
def borel_exact(lam):
    """Borel sum using the closed-form Borel transform."""
    val, _ = quad(lambda t: np.exp(-t) * hyp2f1(0.25, 0.75, 1.0, -2.0 * lam * t / 3.0),
                  0.0, np.inf, epsabs=1e-13, epsrel=1e-12, limit=200)
    return val


def conformal_coeffs(n_terms):
    """Re-expand B(t) in w, where t = 6 w/(1-w)^2, using a_0..a_{n_terms}.

    t^n = 6^n w^n (1-w)^{-2n} and (1-w)^{-2n} = sum_j C(2n+j-1, j) w^j, so the coefficient
    of w^k is sum_n (a_n/n!) 6^n C(n+k-1, k-n).  Exact rational arithmetic throughout."""
    c = [Fraction(0)] * (n_terms + 1)
    c[0] = A[0]
    for k in range(1, n_terms + 1):
        c[k] = sum(A[n] / factorial(n) * 6**n * comb(n + k - 1, k - n) for n in range(1, k + 1))
    return [float(x) for x in c]


def borel_from_coeffs(lam, n_terms):
    """Borel sum of the first n_terms coefficients through the conformal map."""
    c = conformal_coeffs(n_terms)

    def integrand(t):
        root = np.sqrt(1.0 + 2.0 * lam * t / 3.0)
        w = (root - 1.0) / (root + 1.0)  # inverse of t = 6w/(1-w)^2 scaled by lam
        return np.exp(-t) * np.polynomial.polynomial.polyval(w, c)

    val, _ = quad(integrand, 0.0, np.inf, epsabs=1e-13, epsrel=1e-12, limit=200)
    return val


print("\n5. Borel sum with the exact Borel transform:")
for lam in (0.1, 1.0, 10.0):
    zb, ze = borel_exact(lam), z_exact(lam)
    print(f"   lam = {lam:5.1f}: Borel {zb:.10f}   exact {ze:.10f}")
    assert abs(zb - ze) < 1e-8

N_LIST = [2, 4, 6, 8, 12, 16, 20, 30, 40]  # numbers of coefficients used
borel_err = {lam: [abs(borel_from_coeffs(lam, n) - z_exact(lam)) for n in N_LIST]
             for lam in (1.0, 10.0)}
print("   Borel sum from the first N coefficients (conformal map), error at lam = 1:")
print("   " + ", ".join(f"N={n}: {e:.1e}" for n, e in zip(N_LIST, borel_err[1.0])))
assert borel_err[1.0][N_LIST.index(20)] < 1e-6
assert borel_err[10.0][N_LIST.index(40)] < 1e-5
best_partial = partial_err[1.0].min()
print(f"   best partial sum at lam = 1 has error {best_partial:.2e}")
assert borel_err[1.0][N_LIST.index(20)] < 1e-4 * best_partial

# %% [markdown]
# ## Figure

# %%
fig, axes = plt.subplots(2, 2, figsize=(11, 8))

ax = axes[0, 0]
lam_grid = np.logspace(-2, 1.3, 120)  # coupling values
ax.semilogx(lam_grid, [z_exact(l) for l in lam_grid], "k", lw=2, label="exact")
for order, style in ((1, ":"), (2, "--"), (5, "-.")):
    ps = [sum(float(A[n]) * l**n for n in range(order + 1)) for l in lam_grid]
    ax.semilogx(lam_grid, ps, style, label=f"series to order {order}")
ax.set_ylim(0.4, 1.2)
ax.set_xlabel(r"$\lambda$")
ax.set_ylabel(r"$Z(\lambda)$")
ax.set_title("(a) exact integral and partial sums")
ax.legend(fontsize=8)

ax = axes[0, 1]
for lam in LAMS:
    ax.semilogy(range(NMAX + 1), partial_err[lam], "o-", ms=3, label=rf"$\lambda={lam}$")
    ax.axvline(1.5 / lam, color="gray", ls=":", lw=0.8)
ax.set_ylim(1e-9, 1e6)
ax.set_xlim(0, 40)
ax.set_xlabel("order $N$ of partial sum")
ax.set_ylabel("|partial sum $-$ exact|")
ax.set_title(r"(b) asymptotic series: best at $N\approx3/2\lambda$")
ax.legend(fontsize=8)

ax = axes[1, 0]
ns = np.arange(1, NMAX + 1)
ax.plot(ns, ratios, "o", ms=3, label="exact / leading large-order form")
ax.plot(ns, 1.0 - 3.0 / (16.0 * ns), "r-", lw=1, label=r"$1-3/16n$")
ax.set_xlabel("order $n$")
ax.set_ylabel(r"$a_n\,/\,[(-2/3)^n (n-1)!/\sqrt{2}\pi]$")
ax.set_title("(c) factorial growth of the coefficients")
ax.legend(fontsize=8)

ax = axes[1, 1]
for lam in (1.0, 10.0):
    ax.semilogy(N_LIST, borel_err[lam], "s-", label=rf"Borel sum, $\lambda={lam:g}$")
ax.axhline(best_partial, color="gray", ls="--", lw=0.8)
ax.text(22, best_partial * 0.25, r"best partial sum, $\lambda=1$", fontsize=8, va="top")
ax.set_xlabel("number of coefficients used $N$")
ax.set_ylabel("|Borel sum $-$ exact|")
ax.set_title("(d) Borel summation with a conformal map")
ax.legend(fontsize=8)

fig.tight_layout()
fig.savefig(FIG / "zero_dimensional_phi4.png", dpi=150, bbox_inches="tight")
print("\nSaved", FIG / "zero_dimensional_phi4.png")
