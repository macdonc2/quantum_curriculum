"""Module 23, script 01: functional integrals you can do exactly.

What the script does
--------------------
1. Grassmann (Berezin) integrals.  A Grassmann algebra with 2n generators
   theta_1, thetabar_1, ..., theta_n, thetabar_n is built explicitly: an element is a
   dictionary {monomial: coefficient}, a monomial is a bitmask, and the product carries the
   reordering sign.  With the convention  int dthetabar dtheta  theta thetabar = 1
   (README eq. 3.1) the script evaluates
       int prod_i dthetabar_i dtheta_i  exp(-thetabar A theta)            = det A        (3.2)
       int prod_i dthetabar_i dtheta_i  theta_k thetabar_l exp(-thetabar A theta)
                                                                          = det A (A^-1)_kl  (3.3)
   for random complex matrices of size n = 1..5 and compares with numpy.linalg.  It also checks
   the real-fermion (Majorana) version  int d^{2n}theta exp(theta^T M theta / 2) = Pf(M),
   with Pf(M)^2 = det M.
2. The bosonic counterpart  int prod_i d^2 z_i / pi  exp(-z^dagger A z) = 1/det A  is done by
   brute-force quadrature for n = 2, so that (fermion integral) x (boson integral) = 1: the
   cancellation that the Faddeev-Popov ghosts exploit (README section 5).
3. Zero-dimensional phi^4 theory, the "field theory" with one integration variable,
       Z(J) = int dphi/sqrt(2 pi) exp(-phi^2/2 - lam phi^4/4! + J phi).
   (a) The Schwinger-Dyson equations  n <phi^(n-1)> = <phi^(n+1)> + (lam/6) <phi^(n+3)>
       (README eq. 2.4) are verified by quadrature.
   (b) The perturbation series  Z(0) = sum_k (-lam/24)^k (4k-1)!!/k!  (the sum of vacuum
       Feynman diagrams with their symmetry factors) is compared with the exact integral.
       It is asymptotic: the error falls until order k ~ 3/(2 lam) and then grows.
   (c) The effective action Gamma(phi_c) = J phi_c - W(J), W = ln Z, is computed exactly by
       a numerical Legendre transform and compared with the tree-level action S(phi_c) and
       with the one-loop formula S + (1/2) ln[S''(phi_c)/S''(0)] (README eq. 1.6, Euclidean).

Units: everything here is dimensionless.

Expect: every assertion passes; figure figures/grassmann_zero_dim.png with three panels.

Run from the repository root:
  .venv/bin/python modules/23-gauge-theories/code/01_grassmann_and_zero_dim_integrals.py
"""
# %%
from math import factorial
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import quad

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)

rng = np.random.default_rng(23)  # seeded generator: the script is deterministic

# %% [markdown]
# ## 1. A Grassmann algebra on the computer
#
# Generators g_0, g_1, ..., g_{N-1} with g_a g_b = -g_b g_a.  A monomial is stored as a
# bitmask (bit a set means g_a is present) and always means the product in increasing order
# of a.  Multiplying two monomials gives zero if they share a generator; otherwise the sign
# is (-1)^(number of pairs that have to be swapped to restore increasing order).


# %%
def monomial_sign(mask_a: int, mask_b: int) -> int:
    """Sign picked up when the ordered monomial b is moved to the right of a and merged.

    Counts pairs (i in a, j in b) with i > j: each is one transposition.
    """
    swaps = 0  # number of transpositions (dimensionless)
    b = mask_b
    while b:
        low = b & -b  # lowest generator still in b
        swaps += bin(mask_a & ~(low | (low - 1))).count("1")  # generators of a above it
        b ^= low
    return -1 if swaps & 1 else 1


def gmul(x: dict, y: dict) -> dict:
    """Product of two Grassmann-algebra elements stored as {bitmask: coefficient}."""
    out: dict = {}
    for ma, ca in x.items():
        for mb, cb in y.items():
            if ma & mb:
                continue  # a repeated generator squares to zero
            m = ma | mb
            out[m] = out.get(m, 0.0) + monomial_sign(ma, mb) * ca * cb
    return out


def gen(a: int) -> dict:
    """The generator g_a as an algebra element."""
    return {1 << a: 1.0}


def theta(i: int) -> dict:
    """theta_i  (stored as generator 2i)."""
    return gen(2 * i)


def thetabar(i: int) -> dict:
    """thetabar_i  (stored as generator 2i+1)."""
    return gen(2 * i + 1)


def exp_bilinear(a_mat: np.ndarray) -> dict:
    """exp(-sum_ij thetabar_i A_ij theta_j) as an algebra element.

    Every term thetabar_i theta_j is even (commutes with everything) and squares to zero,
    so the exponential is the finite product prod_ij (1 - A_ij thetabar_i theta_j).
    """
    n = a_mat.shape[0]
    result = {0: 1.0}
    for i in range(n):
        for j in range(n):
            pair = gmul(thetabar(i), theta(j))
            factor = {0: 1.0}
            for m, c in pair.items():
                factor[m] = -a_mat[i, j] * c
            result = gmul(result, factor)
    return result


def berezin(x: dict, n: int) -> complex:
    """int prod_i dthetabar_i dtheta_i  x.

    With int dthetabar dtheta theta thetabar = 1, and because each pair theta_i thetabar_i is
    even, the integral is the coefficient of theta_1 thetabar_1 ... theta_n thetabar_n, which
    is exactly the monomial with every bit set in the storage order chosen above.
    """
    return x.get((1 << (2 * n)) - 1, 0.0)


# anticommutation and nilpotency, checked directly
t0, t1 = theta(0), theta(1)
anti = gmul(t0, t1)
anti_rev = gmul(t1, t0)
assert all(abs(anti[m] + anti_rev[m]) < 1e-15 for m in anti)
assert gmul(t0, t0) == {}
print("Grassmann algebra: theta_1 theta_2 = -theta_2 theta_1 and theta^2 = 0 verified")

# %% [markdown]
# ## 2. The Gaussian Grassmann integral is a determinant

# %%
print("\n n   |Berezin integral - det A| / |det A|   max |<theta thetabar> - det A A^-1| (rel.)")
sizes = [1, 2, 3, 4, 5]  # matrix dimension n (dimensionless)
berezin_vals, det_vals = [], []
for n in sizes:
    a_mat = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))  # random complex matrix
    expo = exp_bilinear(a_mat)
    integral = berezin(expo, n)
    det_a = np.linalg.det(a_mat)
    # two-point function: insert theta_k thetabar_l in front of the exponential
    two_pt = np.zeros((n, n), dtype=complex)
    for k in range(n):
        for l in range(n):
            insert = gmul(theta(k), thetabar(l))
            two_pt[k, l] = berezin(gmul(insert, expo), n)
    target = det_a * np.linalg.inv(a_mat)
    err_det = abs(integral - det_a) / abs(det_a)
    err_two = np.max(np.abs(two_pt - target)) / np.max(np.abs(target))
    print(f" {n}   {err_det:10.2e}                             {err_two:10.2e}")
    assert err_det < 1e-10 and err_two < 1e-10
    berezin_vals.append(integral)
    det_vals.append(det_a)
berezin_vals = np.array(berezin_vals)
det_vals = np.array(det_vals)

# %% [markdown]
# ### Real (Majorana) Grassmann variables: the Pfaffian
#
# With N = 2n real generators and the measure normalised so that
# int d^N theta  theta_1 theta_2 ... theta_N = 1,
# int d^N theta exp(theta^T M theta / 2) = Pf(M) for antisymmetric M.


# %%
def pfaffian(m_mat: np.ndarray) -> complex:
    """Pfaffian by expansion along the first row (fine for the small sizes used here)."""
    n_dim = m_mat.shape[0]
    if n_dim == 0:
        return 1.0
    total = 0.0
    for j in range(1, n_dim):
        keep = [k for k in range(n_dim) if k not in (0, j)]
        total += (-1) ** (j - 1) * m_mat[0, j] * pfaffian(m_mat[np.ix_(keep, keep)])
    return total


for n_dim in (2, 4, 6):
    raw = rng.normal(size=(n_dim, n_dim))
    m_mat = raw - raw.T  # antisymmetric matrix
    element = {0: 1.0}
    for i in range(n_dim):
        for j in range(i + 1, n_dim):
            # exp(sum_{i<j} M_ij g_i g_j) = prod (1 + M_ij g_i g_j)
            element = gmul(element, {0: 1.0, (1 << i) | (1 << j): m_mat[i, j]})
    grassmann_pf = element.get((1 << n_dim) - 1, 0.0)
    pf = pfaffian(m_mat)
    print(f"Pfaffian, N = {n_dim}: Grassmann integral {grassmann_pf:+.6f}, Pf(M) {pf:+.6f}, "
          f"Pf^2/det = {pf**2 / np.linalg.det(m_mat):.12f}")
    assert abs(grassmann_pf - pf) < 1e-10 * max(1.0, abs(pf))
    assert abs(pf**2 / np.linalg.det(m_mat) - 1) < 1e-9

# %% [markdown]
# ## 3. Bosons give the inverse determinant
#
# int d^2z_1 d^2z_2 / pi^2 exp(-z^dagger A z) = 1/det A when the Hermitian part of A is
# positive definite.  Trapezoidal quadrature on a 4-dimensional grid converges exponentially
# for a Gaussian integrand.

# %%
h_raw = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
a_bos = h_raw @ h_raw.conj().T + 1.5 * np.eye(2)  # Hermitian, positive definite
a_bos = a_bos + 0.4j * np.array([[0.3, 1.0], [1.0, -0.2]])  # plus a non-Hermitian part
grid = np.linspace(-6.0, 6.0, 61)  # integration grid for Re z and Im z (dimensionless)
dx = grid[1] - grid[0]
x1, y1, x2, y2 = np.meshgrid(grid, grid, grid, grid, indexing="ij", sparse=True)
z1 = x1 + 1j * y1
z2 = x2 + 1j * y2
quad_form = (np.conj(z1) * (a_bos[0, 0] * z1 + a_bos[0, 1] * z2)
             + np.conj(z2) * (a_bos[1, 0] * z1 + a_bos[1, 1] * z2))
boson_integral = np.sum(np.exp(-quad_form)) * dx**4 / np.pi**2
fermion_integral = berezin(exp_bilinear(a_bos), 2)
print(f"\nboson integral   = {boson_integral:.8f}")
print(f"1/det A          = {1 / np.linalg.det(a_bos):.8f}")
print(f"fermion integral = {fermion_integral:.8f}  (det A = {np.linalg.det(a_bos):.8f})")
print(f"boson x fermion  = {boson_integral * fermion_integral:.8f}  (should be 1)")
assert abs(boson_integral * np.linalg.det(a_bos) - 1) < 1e-6
assert abs(boson_integral * fermion_integral - 1) < 1e-6

# %% [markdown]
# ## 4. Zero-dimensional phi^4 theory
#
# One integration variable instead of one per spacetime point.  The "propagator" is 1, the
# vertex is -lam, and every Feynman diagram is just its symmetry factor.

# %%
def moment(n: int, lam: float, source: float = 0.0) -> float:
    """Unnormalised moment  int dphi/sqrt(2 pi) phi^n exp(-phi^2/2 - lam phi^4/24 + J phi)."""
    def integrand(phi):
        return phi**n * np.exp(-0.5 * phi**2 - lam * phi**4 / 24.0 + source * phi)
    val, _ = quad(integrand, -np.inf, np.inf, epsabs=1e-13, epsrel=1e-13, limit=400)
    return val / np.sqrt(2 * np.pi)


def double_factorial_odd(k: int) -> int:
    """(4k-1)!! = <phi^(4k)> for a unit Gaussian: the number of complete Wick pairings."""
    return factorial(4 * k) // (2 ** (2 * k) * factorial(2 * k))


# (a) Schwinger-Dyson equations
LAM = 0.5  # quartic coupling lambda (dimensionless)
z0 = moment(0, LAM)
print(f"\nZ(0) at lambda = {LAM}: {z0:.10f}")
print(" n   n<phi^(n-1)>     <phi^(n+1)> + (lam/6)<phi^(n+3)>")
for n in (1, 3, 5, 7):
    lhs = n * moment(n - 1, LAM) / z0
    rhs = (moment(n + 1, LAM) + LAM / 6.0 * moment(n + 3, LAM)) / z0
    print(f" {n}   {lhs:12.8f}     {rhs:12.8f}")
    assert abs(lhs - rhs) < 1e-8 * max(1.0, abs(lhs))

# second-order perturbative solution of the Schwinger-Dyson hierarchy for the propagator
lam_small = 0.02  # a weak coupling for the perturbative check (dimensionless)
prop_exact = moment(2, lam_small) / moment(0, lam_small)
prop_pert = 1 - lam_small / 2 + 2 * lam_small**2 / 3
print(f"<phi^2> at lambda = {lam_small}: exact {prop_exact:.8f}, "
      f"1 - lam/2 + 2 lam^2/3 = {prop_pert:.8f}")
assert abs(prop_exact - prop_pert) < 20 * lam_small**3

# (b) the perturbation series is asymptotic
orders = np.arange(0, 26)  # perturbative order k (dimensionless)
lams = [0.2, 0.5, 1.0]  # couplings to display (dimensionless)
series_err = {}
for lam in lams:
    exact = moment(0, lam)
    terms = np.array([(-lam / 24.0) ** int(k) * double_factorial_odd(int(k)) / factorial(int(k))
                      for k in orders])
    partial = np.cumsum(terms)
    series_err[lam] = np.abs(partial - exact)
    k_best = int(np.argmin(series_err[lam]))
    print(f"lambda = {lam}: exact Z = {exact:.10f}; best truncation at order {k_best} "
          f"(estimate 3/(2 lam) = {1.5 / lam:.1f}), error {series_err[lam][k_best]:.2e}; "
          f"error at order 25: {series_err[lam][-1]:.2e}")
    assert series_err[lam][-1] > series_err[lam][k_best]  # the series eventually diverges
    assert abs(k_best - 1.5 / lam) <= 2  # optimal order ~ 3/(2 lam)
# first two coefficients = vacuum diagrams with symmetry factors 8, and (16, 48, 128 ...)
assert abs(double_factorial_odd(1) / 24.0 - 1 / 8) < 1e-15
ln_z_second = 35.0 / 384.0 - 0.5 * (1 / 8) ** 2  # lambda^2 coefficient of ln Z
assert abs(ln_z_second - (1 / 16 + 1 / 48)) < 1e-15  # two connected two-vertex diagrams
print("ln Z = -lam/8 + lam^2 (1/16 + 1/48) + ...: connected vacuum diagrams reproduced")

# (c) the effective action by an exact Legendre transform
sources = np.linspace(0.0, 4.0, 81)  # source J (dimensionless)
w_of_j = np.array([np.log(moment(0, LAM, j)) for j in sources])  # W(J) = ln Z(J)
phi_c = np.array([moment(1, LAM, j) / moment(0, LAM, j) for j in sources])  # W'(J)
gamma_exact = sources * phi_c - w_of_j
gamma_exact -= gamma_exact[0]  # Gamma(phi_c) - Gamma(0)
s_tree = 0.5 * phi_c**2 + LAM * phi_c**4 / 24.0  # classical action S(phi_c)
s_one_loop = s_tree + 0.5 * np.log(1 + LAM * phi_c**2 / 2.0)  # + (1/2) ln[S''(phi)/S''(0)]
err_tree = np.max(np.abs(gamma_exact - s_tree))
err_loop = np.max(np.abs(gamma_exact - s_one_loop))
print(f"\neffective action on 0 <= phi_c <= {phi_c[-1]:.2f} at lambda = {LAM}:")
print(f"  max |Gamma - S|          = {err_tree:.4f}")
print(f"  max |Gamma - S_one-loop| = {err_loop:.4f}")
assert err_loop < 0.35 * err_tree
# Gamma'(phi_c) = J: the quantum equation of motion
dgamma = np.gradient(gamma_exact, phi_c)
assert np.max(np.abs(dgamma[2:-2] - sources[2:-2])) < 2e-3
print("  dGamma/dphi_c = J verified (max deviation "
      f"{np.max(np.abs(dgamma[2:-2] - sources[2:-2])):.1e})")

# %% [markdown]
# ## 5. Figure

# %%
fig, axes = plt.subplots(1, 3, figsize=(15, 4.4))

ax = axes[0]
ax.plot(np.abs(det_vals), np.abs(berezin_vals), "o", ms=9, mfc="none", mec="C0", mew=2,
        label="Berezin integral")
lims = [0.5 * np.min(np.abs(det_vals)), 2 * np.max(np.abs(det_vals))]
ax.plot(lims, lims, "k-", lw=1, label=r"$\det A$")
for n, d in zip(sizes, det_vals):
    ax.annotate(f"n={n}", (abs(d), abs(d)), textcoords="offset points", xytext=(8, -12))
ax.set_xscale("log")
ax.set_yscale("log")
ax.set_xlabel(r"$\vert\det A\vert$ from numpy")
ax.set_ylabel(r"$\vert\int d\bar\theta\,d\theta\; e^{-\bar\theta A\theta}\vert$")
ax.set_title("(a) Gaussian Grassmann integral = determinant")
ax.legend()

ax = axes[1]
for lam, color in zip(lams, ("C0", "C1", "C3")):
    ax.semilogy(orders, series_err[lam], "o-", color=color, ms=4, label=rf"$\lambda={lam}$")
    ax.axvline(1.5 / lam, color=color, ls=":", lw=1)
ax.set_xlabel("order of perturbation theory $k$")
ax.set_ylabel(r"$\vert$partial sum $-$ exact$\vert$")
ax.set_title(r"(b) zero-dimensional $\phi^4$: asymptotic series")
ax.set_ylim(1e-6, 1e4)
ax.legend()

ax = axes[2]
ax.plot(phi_c, gamma_exact, "k-", lw=2, label=r"exact $\Gamma(\phi_c)-\Gamma(0)$")
ax.plot(phi_c, s_tree, "C0--", label=r"tree level: $S(\phi_c)$")
ax.plot(phi_c, s_one_loop, "C3-.", label=r"one loop: $S+\frac{1}{2}\ln[S''(\phi_c)/S''(0)]$")
ax.set_xlabel(r"classical field $\phi_c=\langle\phi\rangle_J$")
ax.set_ylabel("effective action")
ax.set_title(rf"(c) effective action, $\lambda={LAM}$")
ax.legend()

fig.tight_layout()
fig.savefig(FIG / "grassmann_zero_dim.png", dpi=150, bbox_inches="tight")
print(f"\nfigure saved to {FIG / 'grassmann_zero_dim.png'}")
print("All checks passed.")
