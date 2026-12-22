"""Module 16, script 04: repetition, Steane and surface codes; Monte Carlo and exact thresholds.

What the script does
--------------------
Part A: repetition code (README Section 10.1)
1. Majority-vote decoding of the distance-d repetition code under independent bit flips of
   probability p.  Monte Carlo against the exact binomial sum of eq. (10.2); the three-qubit
   case is 3p^2 - 2p^3; all curves cross at the threshold p = 1/2.

Part B: Steane [[7,1,3]] code (README Sections 10.3 to 10.5 and 10.7)
2. Builds the code space from its six stabiliser generators as a 128-dimensional projector,
   checks the Knill-Laflamme conditions (10.4) for all single-qubit Pauli errors, and checks
   that transversal H and S act as logical H and logical S-dagger while transversal T leaves
   the code space.
3. Enumerates all 4^7 Pauli errors to get the exact logical failure probability under
   depolarising noise with a syndrome look-up decoder, checks the leading term 147 (p/3)^2,
   compares with Monte Carlo, finds the pseudo-threshold, and iterates the map p -> f(p) to
   show the double-exponential suppression of concatenation, eq. (10.9).

Part C: rotated surface code, d = 3, 5, 7 (README Section 10.6)
4. Builds the checks, verifies that X and Z checks commute and k = 1 for d = 3, 5, 7, and that
   the lightest undetectable logical X has weight d (breadth-first search, d = 3 and 5).
5. Computes the EXACT logical failure probability of maximum-likelihood decoding under
   independent X errors (measurement assumed perfect: "code-capacity" noise).  The coset
   probabilities are obtained with a fast Walsh-Hadamard transform over the group of
   (syndrome, logical class) labels, so no sampling is needed even for d = 7 (2^25 cosets).
6. Cross-checks with Monte Carlo sampling of errors decoded by the same decision table,
   compares a minimum-weight decoder with the maximum-likelihood one for d = 3 and 5, checks
   the low-p exponent (d+1)/2 of eq. (10.8) and that the exact failure probability respects
   the counting bound of eq. (10.7) where that bound is below 1, and locates the crossings of
   the curves, which approach the known threshold of 10.9 % for this noise model.

Units: all quantities are probabilities (dimensionless).

Expect: every assertion passes in about 20 s; figure figures/qec_thresholds.png, three panels.
Memory: about 1 GB while the d = 7 surface code is processed.
"""
# %%
from itertools import product
from math import comb
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.linalg import hadamard
from scipy.optimize import brentq

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)

rng = np.random.default_rng(1995)  # seeded generator (1995: Shor's nine-qubit code)

# %% [markdown]
# ## A. Repetition code

# %%


def repetition_exact(d, p):
    """Eq. (10.2): majority vote fails when more than half of the d bits are flipped."""
    return sum(comb(d, k) * p**k * (1 - p) ** (d - k) for k in range((d + 1) // 2, d + 1))


p_grid = np.array([0.02, 0.05, 0.1, 0.2, 0.3, 0.4, 0.45])  # physical bit-flip probabilities
shots_rep = 200_000  # Monte Carlo samples per point
rep_mc = {}
for d in (3, 5, 9, 17):
    rates = []
    for p in p_grid:
        flips = rng.random((shots_rep, d)) < p  # which bits flipped
        fail = flips.sum(axis=1) > d // 2  # majority vote decodes wrongly
        rate = fail.mean()
        exact = repetition_exact(d, p)
        sigma = np.sqrt(exact * (1 - exact) / shots_rep)
        assert abs(rate - exact) < 5 * sigma + 3 / shots_rep, (d, p, rate, exact)
        rates.append(rate)
    rep_mc[d] = np.array(rates)
p_test = 0.1
assert abs(repetition_exact(3, p_test) - (3 * p_test**2 - 2 * p_test**3)) < 1e-15
assert all(abs(repetition_exact(d, 0.5) - 0.5) < 1e-12 for d in (3, 5, 9, 17, 33))
assert repetition_exact(17, 0.1) < repetition_exact(9, 0.1) < repetition_exact(3, 0.1)
assert repetition_exact(17, 0.6) > repetition_exact(9, 0.6) > repetition_exact(3, 0.6)
print("A. repetition code: Monte Carlo agrees with the binomial sum for d = 3, 5, 9, 17;")
print(f"   P_L(d=3, p=0.1) = {repetition_exact(3, 0.1):.4f} = 3p^2 - 2p^3; threshold at p = 1/2")

# %% [markdown]
# ## B. Steane code

# %%
I2 = np.eye(2, dtype=complex)
PX = np.array([[0, 1], [1, 0]], dtype=complex)
PY = np.array([[0, -1j], [1j, 0]], dtype=complex)
PZ = np.array([[1, 0], [0, -1]], dtype=complex)
Hd = np.array([[1, 1], [1, -1]], dtype=complex) / np.sqrt(2)
Sg = np.diag([1, 1j]).astype(complex)
Tg = np.diag([1, np.exp(1j * np.pi / 4)])

# parity-check matrix of the [7,4,3] Hamming code: column j is the binary expansion of j+1
H_ham = np.array([[1, 0, 1, 0, 1, 0, 1],
                  [0, 1, 1, 0, 0, 1, 1],
                  [0, 0, 0, 1, 1, 1, 1]], dtype=np.uint8)
assert not ((H_ham.astype(int) @ H_ham.T) % 2).any()  # H H^T = 0: the CSS condition (10.6)


def kron_all(mats):
    out = mats[0]
    for m in mats[1:]:
        out = np.kron(out, m)
    return out


def pauli_string(P, support):
    """Tensor product with P on the qubits where support = 1 and identity elsewhere."""
    return kron_all([P if b else I2 for b in support])


gens = [pauli_string(PX, row) for row in H_ham] + [pauli_string(PZ, row) for row in H_ham]
proj = np.eye(128, dtype=complex)
for g in gens:
    proj = proj @ (np.eye(128) + g) / 2  # projector onto the simultaneous +1 eigenspace
assert abs(np.trace(proj).real - 2) < 1e-10  # 2^(7-6) = 2 dimensions: one logical qubit
zero_L = proj[:, 0] / np.linalg.norm(proj[:, 0])  # P|0000000>, normalised
one_L = pauli_string(PX, [1] * 7) @ zero_L  # logical X = X on every qubit
code = np.stack([zero_L, one_L], axis=1)  # 128 x 2 matrix of codewords

# Knill-Laflamme: <i_L| E_a^dag E_b |j_L> = c_ab delta_ij for all single-qubit Paulis
errors = [np.eye(128, dtype=complex)]
for q in range(7):
    for P in (PX, PY, PZ):
        s = [0] * 7
        s[q] = 1
        errors.append(pauli_string(P, s))
worst_kl = 0.0
for Ea in errors:
    for Eb in errors:
        M = code.conj().T @ Ea.conj().T @ Eb @ code  # 2 x 2 matrix; must be c_ab * identity
        worst_kl = max(worst_kl, abs(M[0, 1]), abs(M[1, 0]), abs(M[0, 0] - M[1, 1]))
assert worst_kl < 1e-12
# a weight-3 logical operator exists (distance 3): X on qubits 1, 2, 3 flips the logical qubit
x123 = pauli_string(PX, [1, 1, 1, 0, 0, 0, 0])
assert abs(abs(one_L.conj() @ x123 @ zero_L) - 1) < 1e-12

# transversal gates
H7, S7, T7 = kron_all([Hd] * 7), kron_all([Sg] * 7), kron_all([Tg] * 7)
logical_H = code.conj().T @ H7 @ code
logical_S = code.conj().T @ S7 @ code
assert np.allclose(logical_H, Hd) and np.allclose(logical_S, Sg.conj().T)
plus_L = (zero_L + one_L) / np.sqrt(2)
leak_T = 1 - np.linalg.norm(proj @ T7 @ plus_L) ** 2  # weight outside the code space
assert leak_T > 0.1
print(f"B. Steane code: Knill-Laflamme holds for all 22 single-qubit errors (max deviation "
      f"{worst_kl:.1e});")
print(f"   H^(x7) = logical H, S^(x7) = logical S-dagger; T^(x7) leaks {leak_T:.3f} of |+_L> "
      f"out of the code space")

# exact logical failure probability under depolarising noise (each Pauli with probability p/3)
vals = np.arange(128)
bits = (vals[:, None] >> np.arange(7)[None, :]) & 1  # bit q of the pattern = error on qubit q
synd = (bits @ H_ham.T) % 2  # 3-bit syndrome of each 7-bit pattern
synd_val = synd @ np.array([1, 2, 4])  # the syndrome read as an integer is the qubit number
residual = bits.copy()
has = synd_val > 0
residual[has, synd_val[has] - 1] ^= 1  # look-up decoder: flip the qubit the syndrome points to
assert not ((residual @ H_ham.T) % 2).any()  # the residual is always a Hamming codeword
fail_1d = (residual.sum(axis=1) % 2).astype(bool)  # odd weight = logical operator
weight = np.array([bin(v).count("1") for v in range(128)])
xx, zz = np.meshgrid(vals, vals, indexing="ij")  # X part and Z part of each Pauli error
w_pauli = weight[xx | zz]  # number of qubits with a non-identity Pauli
fail_pauli = fail_1d[xx] | fail_1d[zz]  # either the X or the Z correction fails
N_fail = np.array([np.sum(fail_pauli & (w_pauli == w)) for w in range(8)])  # failing patterns by weight
assert N_fail[0] == 0 and N_fail[1] == 0 and N_fail[2] == 147


def steane_fail(p):
    """Exact logical failure probability of one level of the Steane code, depolarising rate p."""
    p = np.asarray(p, dtype=float)
    return sum(N_fail[w] * (p / 3) ** w * (1 - p) ** (7 - w) for w in range(8))


shots_st = 400_000  # Monte Carlo samples
for p in (0.01, 0.03, 0.10):
    r = rng.random((shots_st, 7))
    kind = np.where(r < p, rng.integers(1, 4, size=(shots_st, 7)), 0)  # 0 = I, 1 = X, 2 = Y, 3 = Z
    xval = ((kind == 1) | (kind == 2)) @ (1 << np.arange(7))
    zval = ((kind == 3) | (kind == 2)) @ (1 << np.arange(7))
    rate = (fail_1d[xval] | fail_1d[zval]).mean()
    exact = float(steane_fail(p))
    sigma = np.sqrt(exact * (1 - exact) / shots_st)
    assert abs(rate - exact) < 5 * sigma, (p, rate, exact)
p_star = brentq(lambda p: steane_fail(p) - p, 1e-4, 0.3)  # pseudo-threshold f(p*) = p*
levels = {}
for p0 in (0.01, 0.04, 0.10):
    seq = [p0]
    for _ in range(4):
        seq.append(float(steane_fail(seq[-1])))  # treat each level's failure as the next level's p
    levels[p0] = seq
assert levels[0.01][4] < 1e-12 and levels[0.10][4] > 0.10
c_lead = 147 / 9  # leading coefficient: P_L = (49/3) p^2 + O(p^3)
assert abs(float(steane_fail(1e-4)) / (c_lead * 1e-8) - 1) < 2e-3  # leading term dominates at small p
# eq. (10.9) with p_th = 1/c is an upper bound on the exact iteration below the pseudo-threshold
k_lev = np.arange(5)
assert np.all(np.array(levels[0.01]) <= (1 / c_lead) * (c_lead * 0.01) ** (2.0**k_lev) * (1 + 1e-12))
print(f"   failing Pauli patterns by weight: {N_fail.tolist()}; P_L = {c_lead:.2f} p^2 + ...; "
      f"pseudo-threshold p* = {p_star:.4f} (leading-order estimate 1/c = {1 / c_lead:.4f})")
for p0, seq in levels.items():
    print(f"   concatenation from p = {p0}: " + " -> ".join(f"{v:.2e}" for v in seq))

# %% [markdown]
# ## C. Rotated surface code

# %%


def gf2_rank(M):
    """Rank over GF(2) by Gaussian elimination."""
    M = (np.array(M, dtype=np.uint8) % 2).copy()
    rank = 0
    for c in range(M.shape[1]):
        piv = np.nonzero(M[rank:, c])[0]
        if piv.size == 0:
            continue
        piv = piv[0] + rank
        M[[rank, piv]] = M[[piv, rank]]
        others = np.nonzero(M[:, c])[0]
        others = others[others != rank]
        M[others] ^= M[rank]
        rank += 1
        if rank == M.shape[0]:
            break
    return rank


def surface_code(d):
    """X-check and Z-check matrices of the rotated surface code on a d x d grid of data qubits."""
    HX, HZ = [], []
    for r in range(-1, d):
        for c in range(-1, d):
            cells = ((r, c), (r, c + 1), (r + 1, c), (r + 1, c + 1))
            qs = [rr * d + cc for rr, cc in cells if 0 <= rr < d and 0 <= cc < d]
            if len(qs) < 2:
                continue  # corners
            kind = "X" if (r + c) % 2 == 0 else "Z"  # checkerboard
            if len(qs) == 2:  # boundary plaquettes: X type on top and bottom, Z type on the sides
                on_top_or_bottom = r in (-1, d - 1)
                if (kind == "X") != on_top_or_bottom:
                    continue
            row = np.zeros(d * d, dtype=np.uint8)
            row[qs] = 1
            (HX if kind == "X" else HZ).append(row)
    return np.array(HX), np.array(HZ)


def wht(a):
    """Fast Walsh-Hadamard transform (unnormalised) of an array of length 2^m.

    The transform is a Hadamard matrix acting on each of the m bits.  Eight bits at a time are
    done with one matrix product, which is faster in numpy than m separate butterfly passes.
    """
    m = a.size.bit_length() - 1
    a = np.asarray(a, dtype=float).reshape(-1)
    done = 0
    while done < m:
        step = min(8, m - done)
        a = a.reshape(-1, 1 << step, 1 << done)
        a = np.matmul(hadamard(1 << step).astype(float), a)  # acts on bits done .. done+step-1
        done += step
    return a.reshape(-1)


class SurfaceDecoder:
    """Exact coset probabilities for X errors on the distance-d rotated surface code.

    Every X error e has a label g(e) = (syndrome of the Z checks, parity with logical Z), an
    element of the group Z_2^(m+1).  Errors with the same label differ by an X stabiliser and
    act identically on the code.  For independent flips the distribution of g is a convolution
    of n two-point distributions, whose Walsh-Hadamard transform is the product
    prod_i [(1-p) + p chi_u(g_i)] = (1-2p)^c(u), with c(u) the number of qubits whose label has
    odd overlap with u.
    """

    def __init__(self, d):
        self.d, self.n = d, d * d
        HX, HZ = surface_code(d)
        assert HX.shape[0] + HZ.shape[0] == d * d - 1
        assert not ((HX.astype(int) @ HZ.T) % 2).any()  # CSS condition (10.6)
        rank_x, rank_z = gf2_rank(HX), gf2_rank(HZ)
        assert self.n - rank_x - rank_z == 1  # one logical qubit
        logical_z = np.zeros(self.n, dtype=np.uint8)
        logical_z[:d] = 1  # Z on the top row
        assert not ((HX.astype(int) @ logical_z) % 2).any()  # commutes with every X check
        assert gf2_rank(np.vstack([HZ, logical_z])) == rank_z + 1  # not a product of Z checks
        self.m = HZ.shape[0]  # number of syndrome bits
        label_bits = np.vstack([HZ, logical_z]).astype(np.int64)  # (m+1) x n; top bit = logical
        self.masks = (label_bits * (1 << np.arange(self.m + 1))[:, None]).sum(axis=0)
        self.size = 1 << (self.m + 1)
        ind = np.zeros(self.size)
        np.add.at(ind, self.masks, 1.0)
        self.c = np.rint((self.n - wht(ind)) / 2).astype(np.int16)  # c(u) for every character u

    def coset_probabilities(self, p):
        """Array [logical class, syndrome] of total probabilities of all errors with that label."""
        powers = (1.0 - 2.0 * p) ** np.arange(self.n + 1)  # (1-2p)^c for c = 0..n
        return (wht(powers[self.c]) / self.size).reshape(2, -1)

    def ml_failure(self, p):
        """Maximum-likelihood decoding picks the likelier class; failure is the other one."""
        return np.minimum(*self.coset_probabilities(p)).sum()

    def min_weights(self):
        """Breadth-first search: minimum weight of an error with each label (small d only)."""
        dist = np.full(self.size, -1, dtype=np.int16)
        dist[0] = 0
        frontier = np.array([0], dtype=np.int64)
        level = 0
        while frontier.size:
            level += 1
            nxt = np.unique((frontier[:, None] ^ self.masks[None, :]).ravel())
            nxt = nxt[dist[nxt] < 0]
            dist[nxt] = level
            frontier = nxt
        return dist.reshape(2, -1)

    def sample_labels(self, p, shots):
        """Monte Carlo: labels (as integers) of `shots` random X errors."""
        flips = rng.random((shots, self.n)) < p
        return np.bitwise_xor.reduce(np.where(flips, self.masks[None, :], 0), axis=1)


p_curve = np.array([0.01, 0.02, 0.04, 0.06, 0.08, 0.09, 0.10, 0.11, 0.12, 0.14, 0.17, 0.20])
decoders = {d: SurfaceDecoder(d) for d in (3, 5, 7)}
ml = {d: np.array([dec.ml_failure(p) for p in p_curve]) for d, dec in decoders.items()}

# distance, and minimum-weight versus maximum-likelihood decoding, for d = 3 and 5
mw = {}
for d in (3, 5):
    dec = decoders[d]
    dist = dec.min_weights()
    assert dist[1, 0] == d  # lightest undetectable logical X has weight d
    choose1 = dist[1] < dist[0]  # minimum-weight decoder: pick the class of the lightest error
    rates = []
    for p in p_curve:
        P = dec.coset_probabilities(p)
        rates.append(np.where(choose1, P[0], P[1]).sum())  # probability the true class is the other
    mw[d] = np.array(rates)
    assert np.all(mw[d] >= ml[d] - 1e-13)  # no decoder beats maximum likelihood

# Monte Carlo cross-check using the same decision rule
shots_sc = 200_000
mc_points = {}
for d, plist in ((3, (0.04, 0.10, 0.17)), (5, (0.04, 0.10, 0.17)), (7, (0.06, 0.10))):
    dec = decoders[d]
    pts = []
    for p in plist:
        P = dec.coset_probabilities(p)
        guess1 = P[1] > P[0]  # decision table: guessed logical class for every syndrome
        labels = dec.sample_labels(p, shots_sc)
        syndrome, true_class = labels & ((1 << dec.m) - 1), labels >> dec.m
        rate = (guess1[syndrome] != true_class.astype(bool)).mean()
        exact = np.minimum(P[0], P[1]).sum()
        sigma = np.sqrt(exact * (1 - exact) / shots_sc)
        assert abs(rate - exact) < 5 * sigma, (d, p, rate, exact)
        pts.append((p, rate))
    mc_points[d] = pts

# low-p exponent: P_L ~ p^((d+1)/2)
exponents = {}
for d, (pa, pb) in ((3, (0.001, 0.002)), (5, (0.002, 0.004)), (7, (0.005, 0.01))):
    fa, fb = decoders[d].ml_failure(pa), decoders[d].ml_failure(pb)
    exponents[d] = np.log(fb / fa) / np.log(pb / pa)
    assert abs(exponents[d] - (d + 1) / 2) < 0.2, (d, exponents[d])

# the Peierls-type bound of eq. (10.7), P_L <= d sum_{l >= d} (6 sqrt(p))^l = d x^d / (1 - x) with
# x = 6 sqrt(p), must lie above the exact (optimal-decoder) failure probability
for d in (3, 5, 7):
    for p in (1e-4, 1e-3, 5e-3):
        x = 6 * np.sqrt(p)  # the ratio of the geometric series in eq. (10.7); needs x < 1
        peierls = d * x**d / (1 - x)
        assert decoders[d].ml_failure(p) <= peierls, (d, p)

# crossings of successive curves
cross = {}
for d1, d2 in ((3, 5), (5, 7)):
    cross[(d1, d2)] = brentq(lambda p: decoders[d1].ml_failure(p) - decoders[d2].ml_failure(p),
                             0.085, 0.11, xtol=1e-4)
    assert 0.08 < cross[(d1, d2)] < 0.115
assert cross[(5, 7)] > cross[(3, 5)]  # the crossings drift upwards towards the threshold
i01 = int(np.argmin(np.abs(p_curve - 0.01)))
assert ml[7][i01] < ml[5][i01] < ml[3][i01] and ml[7][-1] > ml[5][-1] > ml[3][-1]
print("C. rotated surface code, independent X errors, perfect syndrome measurement:")
print("   p       d=3 (ML)    d=5 (ML)    d=7 (ML)    d=3 (min-wt) d=5 (min-wt)")
for i, p in enumerate(p_curve):
    print(f"   {p:.2f}   {ml[3][i]:.3e}   {ml[5][i]:.3e}   {ml[7][i]:.3e}   {mw[3][i]:.3e}    {mw[5][i]:.3e}")
print("   low-p exponents: " + ", ".join(f"d={d}: {e:.2f} (expect {(d + 1) / 2:.0f})" for d, e in exponents.items()))
print(f"   crossings: d=3/5 at p = {cross[(3, 5)]:.4f}, d=5/7 at p = {cross[(5, 7)]:.4f} "
      f"(threshold for d -> infinity: 0.109)")
print(f"   suppression factors at p = 1 %: Lambda(3->5) = {ml[3][i01] / ml[5][i01]:.1f}, "
      f"Lambda(5->7) = {ml[5][i01] / ml[7][i01]:.1f}")

# %% [markdown]
# ## Figure

# %%
fig, ax = plt.subplots(1, 3, figsize=(15, 4.4))
pf = np.linspace(0.005, 0.6, 300)
cols = {3: "tab:blue", 5: "tab:orange", 7: "tab:green", 9: "tab:green", 17: "tab:red"}
for d in (3, 5, 9, 17):
    ax[0].semilogy(pf, [repetition_exact(d, p) for p in pf], color=cols[d], lw=1, label=f"$d={d}$")
    ax[0].semilogy(p_grid, rep_mc[d], "o", ms=3.5, color=cols[d])
ax[0].axvline(0.5, color="gray", ls=":", lw=0.8)
ax[0].set_ylim(1e-6, 1)
ax[0].set_xlabel("bit-flip probability $p$")
ax[0].set_ylabel("logical failure probability")
ax[0].set_title("Repetition code: exact (lines), Monte Carlo (dots)")
ax[0].legend(fontsize=8)

pp = np.logspace(-3, -0.5, 200)
f1 = steane_fail(pp)
f2 = steane_fail(f1)
f3 = steane_fail(f2)
ax[1].loglog(pp, pp, "k--", lw=1, label="unencoded")
ax[1].loglog(pp, f1, color="tab:blue", label="Steane code, 1 level (exact)")
ax[1].loglog(pp, f2, color="tab:orange", label="2 levels")
ax[1].loglog(pp, f3, color="tab:green", label="3 levels")
ax[1].axvline(p_star, color="gray", ls=":", lw=0.8)
ax[1].set_ylim(1e-16, 1)
ax[1].set_xlabel("depolarising probability $p$")
ax[1].set_ylabel("logical failure probability")
ax[1].set_title(rf"Concatenation: pseudo-threshold $p^*={p_star:.3f}$")
ax[1].legend(fontsize=8)

for d in (3, 5, 7):
    ax[2].semilogy(p_curve, ml[d], "-", color=cols[d], lw=1.2, label=f"$d={d}$, maximum likelihood (exact)")
    ax[2].semilogy(*zip(*mc_points[d]), "o", ms=4.5, color=cols[d])
ax[2].axvline(0.109, color="gray", ls=":", lw=0.8)
ax[2].set_xlabel("X-error probability $p$")
ax[2].set_ylabel("logical failure probability")
ax[2].set_title("Surface code (dots: Monte Carlo); dotted line: 10.9 %")
ax[2].legend(fontsize=8, loc="lower right")

fig.tight_layout()
fig.savefig(FIG / "qec_thresholds.png", dpi=150, bbox_inches="tight")
plt.close(fig)
print("figure saved: figures/qec_thresholds.png")
