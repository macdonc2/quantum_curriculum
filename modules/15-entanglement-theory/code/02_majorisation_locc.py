"""Module 15, script 02: LOCC convertibility of pure states by majorisation.

What the script does
--------------------
1. Implements the majorisation test (README eq. 1.2) and Nielsen's criterion (eq. 1.3):
   |psi> -> |phi> by LOCC with certainty  iff  lambda(psi) is majorised by lambda(phi).
2. Constructs an explicit protocol for a convertible pair, following the proof in Section 1.2:
   writes  lambda(psi) = sum_j p_j P_j lambda(phi)  as a mixture of permutations (T-transforms
   followed by a Birkhoff decomposition), builds Alice's measurement operators
   M_j = sqrt(p_j) rho_phi^{1/2} P_j^T rho_psi^{-1/2}, checks sum_j M_j^dag M_j = 1, and checks
   that every outcome leaves a state that Alice and Bob rotate into |phi> with unit fidelity.
3. Checks the worked numbers of Worked example 1: an incomparable pair, Vidal's optimal
   conversion probability (eq. 1.4), and the Jonathan-Plenio catalysis example.
4. Estimates how often two random pure states of two qudits are comparable, as a function of
   the local dimension d (Nielsen's observation that incomparability is generic).
5. Entanglement concentration (eq. 1.5): for n copies of sqrt(1-q)|00> + sqrt(q)|11>, Alice's
   measurement of the Hamming weight k yields a maximally entangled state of rank C(n,k).
   The mean yield per copy is compared with the entropy of entanglement h(q).

Units: dimensionless; entanglement in ebits.

Expect: every assertion passes; figure figures/majorisation_locc.png with three panels.
"""
# %%
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import linear_sum_assignment
from scipy.special import gammaln

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)

rng = np.random.default_rng(1502)  # seeded generator
TOL = 1e-12  # numerical tolerance on partial sums

# %% [markdown]
# ## 1. Majorisation and Nielsen's criterion

# %%
def majorised_by(x, y, tol=TOL):
    """True if x is majorised by y (x 'more mixed' than y): every partial sum of the
    decreasingly ordered x is <= that of y, with equal totals (eq. 1.2)."""
    xs, ys = np.sort(x)[::-1], np.sort(y)[::-1]
    n = max(len(xs), len(ys))
    xs, ys = np.pad(xs, (0, n - len(xs))), np.pad(ys, (0, n - len(ys)))
    return bool(abs(xs.sum() - ys.sum()) < 1e-9 and np.all(np.cumsum(xs) <= np.cumsum(ys) + tol))


def locc_convertible(lam_psi, lam_phi):
    """Nielsen (eq. 1.3): psi -> phi with certainty iff lam_psi is majorised by lam_phi.
    lam_* are the squared Schmidt coefficients (eigenvalues of the reduced state)."""
    return majorised_by(lam_psi, lam_phi)


def vidal_probability(lam_psi, lam_phi):
    """Largest probability of psi -> phi under LOCC (eq. 1.4)."""
    a, b = np.sort(lam_psi)[::-1], np.sort(lam_phi)[::-1]
    n = max(len(a), len(b))
    a, b = np.pad(a, (0, n - len(a))), np.pad(b, (0, n - len(b)))
    tail_a = np.cumsum(a[::-1])[::-1]  # E_l(psi) = sum_{i >= l} a_i
    tail_b = np.cumsum(b[::-1])[::-1]
    mask = tail_b > 1e-15
    return float(min(1.0, np.min(tail_a[mask] / tail_b[mask])))


def entropy_bits(lam):
    lam = np.asarray(lam, dtype=float)
    lam = lam[lam > 0]
    return float(-(lam * np.log2(lam)).sum())


# elementary checks
bell = np.array([0.5, 0.5])
assert locc_convertible(bell, [0.9, 0.1])  # a Bell pair makes any two-qubit pure state
assert not locc_convertible([0.9, 0.1], bell)  # but not the reverse
assert locc_convertible([1 / 3] * 3, [0.5, 0.5])  # maximally entangled qutrits -> Bell pair
assert abs(vidal_probability([0.9, 0.1], bell) - 0.2) < 1e-12  # 2 * (smaller coefficient)
print("elementary majorisation checks                                  OK")

# %% [markdown]
# ## 2. An explicit LOCC protocol from the proof of Nielsen's theorem

# %%
def doubly_stochastic_map(x, y):
    """For decreasingly ordered x majorised by y, return a doubly stochastic D with x = D y,
    built as a product of at most d-1 T-transforms (each mixes two components)."""
    x, y = np.asarray(x, float), np.asarray(y, float).copy()
    d = len(x)
    D = np.eye(d)
    for _ in range(d):
        diff = y - x
        if np.max(np.abs(diff)) < 1e-13:
            break
        j = np.max(np.where(diff > 1e-13)[0])  # largest index with y_j > x_j
        k = j + 1 + np.min(np.where(diff[j + 1:] < -1e-13)[0])  # next index with y_k < x_k
        delta = min(diff[j], -diff[k])  # amount moved from component j to component k
        t = 1 - delta / (y[j] - y[k])  # T = t*1 + (1-t)*swap(j,k)
        T = np.eye(d)
        T[j, j] = T[k, k] = t
        T[j, k] = T[k, j] = 1 - t
        y = T @ y
        D = T @ D
    assert np.allclose(y, x, atol=1e-12)
    return D


def birkhoff(D, tol=1e-12):
    """Decompose a doubly stochastic matrix as sum_j p_j P_j (Birkhoff's theorem), greedily."""
    D = D.copy()
    out = []
    while D.max() > tol:
        cost = np.where(D > tol, 0.0, 1.0)  # look for a permutation inside the support of D
        rows, cols = linear_sum_assignment(cost)
        assert cost[rows, cols].sum() == 0, "no permutation in the support"
        p = D[rows, cols].min()
        P = np.zeros_like(D)
        P[rows, cols] = 1.0
        out.append((p, P))
        D = D - p * P
    return out


def nielsen_protocol(alpha, beta):
    """Measurement operators M_j for Alice that take the state with Schmidt weights alpha to
    the state with Schmidt weights beta (both decreasing, alpha majorised by beta, alpha > 0)."""
    D = doubly_stochastic_map(alpha, beta)
    terms = birkhoff(D)
    rho_psi_inv_sqrt = np.diag(alpha**-0.5)
    sqrt_rho_phi = np.diag(np.sqrt(beta))
    return [(p, np.sqrt(p) * sqrt_rho_phi @ P.T @ rho_psi_inv_sqrt) for p, P in terms]


alpha = np.array([0.40, 0.30, 0.20, 0.10])  # squared Schmidt coefficients of |psi>
beta = np.array([0.55, 0.30, 0.15, 0.00])  # squared Schmidt coefficients of |phi>
assert locc_convertible(alpha, beta)

ops = nielsen_protocol(alpha, beta)
completeness = sum(M.conj().T @ M for _, M in ops)
assert np.allclose(completeness, np.eye(4), atol=1e-10), "sum M^dag M != 1"

psi_mat = np.diag(np.sqrt(alpha))  # coefficient matrix c_ab of |psi> = sum c_ab |a>|b>
phi_mat = np.diag(np.sqrt(beta))
total_prob = 0.0
for p, M in ops:
    out = M @ psi_mat  # (M x 1)|psi>, unnormalised
    prob = np.linalg.norm(out) ** 2
    total_prob += prob
    assert abs(prob - p) < 1e-10  # outcome probability equals the mixing weight
    out /= np.sqrt(prob)
    U, s, Vh = np.linalg.svd(out)  # out = U diag(s) Vh
    assert np.allclose(s**2, beta, atol=1e-10)  # Schmidt weights are those of |phi>
    # Alice applies U^dagger, Bob applies the correction (Vh)^* told to him by one classical
    # message; the coefficient matrix becomes U^dag out Vh^dag = diag(s).
    final = U.conj().T @ out @ Vh.conj().T
    fidelity = abs(np.vdot(phi_mat, final)) ** 2
    assert abs(fidelity - 1) < 1e-10
assert abs(total_prob - 1) < 1e-10
print(f"explicit protocol {alpha} -> {beta}: {len(ops)} outcomes, "
      f"probabilities {np.round([p for p, _ in ops], 4)}, fidelity 1 for each      OK")
print(f"   entropy of entanglement falls from {entropy_bits(alpha):.4f} to {entropy_bits(beta):.4f} ebits")

# %% [markdown]
# ## 3. Worked example 1: incomparable states, optimal probability, catalysis

# %%
lam1 = np.array([0.40, 0.40, 0.10, 0.10])  # |psi_1>
lam2 = np.array([0.50, 0.25, 0.25, 0.00])  # |psi_2>
assert not locc_convertible(lam1, lam2) and not locc_convertible(lam2, lam1)
print("partial sums  psi_1:", np.cumsum(lam1), "  psi_2:", np.cumsum(lam2))
P12 = vidal_probability(lam1, lam2)
P21 = vidal_probability(lam2, lam1)
assert abs(P12 - 0.8) < 1e-12 and abs(P21 - 0.0) < 1e-12
print(f"incomparable pair: P(psi_1 -> psi_2) = {P12:.3f}, P(psi_2 -> psi_1) = {P21:.3f}")
print(f"   entropies: E(psi_1) = {entropy_bits(lam1):.4f}, E(psi_2) = {entropy_bits(lam2):.4f} ebits")

cat = np.array([0.6, 0.4])  # catalyst |c>
lam1c, lam2c = np.kron(lam1, cat), np.kron(lam2, cat)
assert locc_convertible(lam1c, lam2c), "catalysis failed"
print("with catalyst (0.6, 0.4): psi_1 x c -> psi_2 x c is possible with certainty")
print("   partial sums:", np.round(np.cumsum(np.sort(lam1c)[::-1]), 3),
      "\n            vs:", np.round(np.cumsum(np.sort(lam2c)[::-1]), 3))

# A real-number example for the text: a non-maximally entangled two-qubit state to a Bell pair
lam_q = np.array([0.8, 0.2])
print(f"(0.8, 0.2) -> Bell pair: P_max = {vidal_probability(lam_q, bell):.3f}; "
      f"entropy {entropy_bits(lam_q):.4f} ebits")

# %% [markdown]
# ## 4. How often are two random states comparable?

# %%
def random_schmidt_weights(d):
    """Squared Schmidt coefficients of a Haar-random pure state of two qudits of dimension d."""
    G = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
    s = np.linalg.svd(G, compute_uv=False) ** 2
    return s / s.sum()


dims = np.array([2, 3, 4, 6, 8, 12, 16, 24, 32])  # local dimension
n_pairs = 4000  # random pairs per dimension
frac_comparable = []
for d in dims:
    count = 0
    for _ in range(n_pairs):
        a, b = random_schmidt_weights(d), random_schmidt_weights(d)
        count += locc_convertible(a, b) or locc_convertible(b, a)
    frac_comparable.append(count / n_pairs)
frac_comparable = np.array(frac_comparable)
assert frac_comparable[0] == 1.0  # for two qubits majorisation is a total order
assert np.all(np.diff(frac_comparable) < 0) and frac_comparable[-1] < 0.2  # falls steadily with d
print("fraction of comparable random pairs:",
      ", ".join(f"d={d}: {f:.3f}" for d, f in zip(dims, frac_comparable)))

# %% [markdown]
# ## 5. Entanglement concentration: yield per copy against h(q)

# %%
def h2(x):
    return -(x * np.log2(x) + (1 - x) * np.log2(1 - x))


def concentration_yield(n, q):
    """Mean number of ebits per copy when Alice measures the Hamming weight k of n copies of
    sqrt(1-q)|00> + sqrt(q)|11>:  sum_k Binom(n,k) q^k (1-q)^(n-k) log2 C(n,k) / n."""
    k = np.arange(n + 1)
    log_binom = gammaln(n + 1) - gammaln(k + 1) - gammaln(n - k + 1)  # ln C(n,k)
    log_prob = log_binom + k * np.log(q) + (n - k) * np.log(1 - q)
    prob = np.exp(log_prob)
    assert abs(prob.sum() - 1) < 1e-9
    return float((prob * log_binom).sum() / np.log(2) / n)


q = 0.2  # weight of |11>; the state is the (0.8, 0.2) state of Worked example 1
ns = np.unique(np.round(np.logspace(0, 4, 60)).astype(int))  # numbers of copies
yields = np.array([concentration_yield(n, q) for n in ns])
target = float(h2(q))  # entropy of entanglement (ebits per copy)
assert np.all(yields < target)  # never exceeds the entropy
assert abs(yields[-1] - target) < 2e-3  # within 0.002 ebit at n = 10^4
# leading correction: yield ~ h - (1/2n) log2(2 pi e n q (1-q))
n_big = ns[-1]
corr = 0.5 * np.log2(2 * np.pi * np.e * n_big * q * (1 - q)) / n_big
assert abs((target - yields[-1]) - corr) < 0.05 * corr
print(f"concentration: h({q}) = {target:.5f} ebit; yield/copy at n = 1, 10, 100, 1000, 10000: "
      + ", ".join(f"{concentration_yield(n, q):.4f}" for n in (1, 10, 100, 1000, 10000)))
print(f"   single-copy optimum (Vidal): {vidal_probability([1 - q, q], bell):.3f} ebit on average")

# %% [markdown]
# ## 6. Figure

# %%
fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.5))

ax = axes[0]
kk = np.arange(0, 5)
for lam, lab, st in ((lam1, r"$\psi_1$: (0.4, 0.4, 0.1, 0.1)", "o-"),
                     (lam2, r"$\psi_2$: (0.5, 0.25, 0.25, 0)", "s-"),
                     (np.full(4, 0.25), "maximally entangled", "k:"),
                     (np.array([1.0, 0, 0, 0]), "product state", "k--")):
    ax.plot(kk, np.concatenate([[0], np.cumsum(np.sort(lam)[::-1])]), st, label=lab)
ax.set_xlabel("number of largest Schmidt weights summed, $k$")
ax.set_ylabel("partial sum")
ax.set_title("Lorenz curves: crossing curves = incomparable")
ax.legend(fontsize=8, loc="lower right")
ax.set_xticks(kk)

ax = axes[1]
ax.loglog(dims, np.maximum(frac_comparable, 1 / n_pairs), "o-")
ax.set_xticks(dims)
ax.set_xticklabels([str(v) for v in dims])
ax.minorticks_off()
ax.set_xlabel("local dimension $d$")
ax.set_ylabel("fraction of comparable pairs")
ax.set_title("Random pairs of two-qudit pure states")
ax.grid(alpha=0.3, which="both")

ax = axes[2]
ax.semilogx(ns, yields, "o", ms=3, label="Hamming-weight measurement")
ax.axhline(target, color="k", lw=1, label=f"$h({q})$ = {target:.3f} ebit")
ax.axhline(vidal_probability([1 - q, q], bell), color="tab:red", ls="--", lw=1,
           label="best single-copy average (0.4)")
ax.semilogx(ns[ns > 5], target - 0.5 * np.log2(2 * np.pi * np.e * ns[ns > 5] * q * (1 - q)) / ns[ns > 5],
            "-", lw=1, color="tab:orange", label=r"$h-\frac{1}{2n}\log_2(2\pi e\,n q(1-q))$")
ax.set_xlabel("number of copies $n$")
ax.set_ylabel("ebits per copy")
ax.set_title("Entanglement concentration")
ax.legend(fontsize=8, loc="lower right")

fig.tight_layout()
fig.savefig(FIG / "majorisation_locc.png", dpi=150, bbox_inches="tight")
print("saved", FIG / "majorisation_locc.png")
