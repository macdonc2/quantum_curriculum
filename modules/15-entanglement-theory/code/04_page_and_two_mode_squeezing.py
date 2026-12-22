"""Module 15, script 04: entanglement of random states (Page's theorem) and of two-mode squeezed light.

What the script does
--------------------
Part A: random pure states (README Section 10.3)
1. Samples Haar-random pure states of an m x n system and compares the mean entanglement
   entropy with Page's exact formula (eq. 10.4)
       <S> = sum_{k=n+1}^{mn} 1/k - (m-1)/(2n)   nats,   m <= n,
   and the mean purity with (m+n)/(mn+1) (eq. 10.3).  Small dimensions test the exact formula
   with many samples; a 12-qubit register gives the "Page curve" over all cuts.
2. Shows the concentration of measure: the sample-to-sample standard deviation of S at the half
   cut falls as about 0.5 * 2^(-N/2) nat for N qubits.
3. Compares with two structured 12-qubit states: the GHZ state (1 bit across every cut) and a
   one-dimensional cluster state (1 bit across every contiguous cut of the open chain), and
   checks the graph-state entropy formula S = rank over GF(2) of the adjacency block (eq. 5.5)
   on contiguous and non-contiguous bipartitions of the cluster state.

Part B: two-mode squeezed vacuum (README Section 8)
4. Builds the two-mode squeezed vacuum (eq. 8.1) in a truncated Fock basis and checks the
   quadrature variances (eq. 8.2), the Duan sum (eq. 8.3), the entropy of entanglement, and the
   logarithmic negativity E_N = 2r / ln 2 (eq. 8.5).
5. Sends both modes through loss of transmission eta (exact Kraus operators in Fock space) and
   compares the logarithmic negativity of the resulting mixed state with the Gaussian formula
       E_N = -log2[1 - eta (1 - e^{-2r})]
   obtained from the smallest symplectic eigenvalue of the partially transposed covariance
   matrix (eqs. 8.4-8.5), which is also computed numerically from the covariance matrix.
6. Worked example 3: the numbers for 10 dB of two-mode squeezing.

Conventions: dimensionless quadratures x = (a + a^dag)/sqrt(2), p = (a - a^dag)/(i sqrt(2)),
so [x, p] = i and the vacuum variance is 1/2.  Entropies in nats for Page's formula (as in the
original) and in bits elsewhere; the code says which.

Expect: every assertion passes; figure figures/page_and_squeezing.png with three panels.
"""
# %%
from math import comb
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)

rng = np.random.default_rng(1993)  # seeded generator

# %% [markdown]
# ## A1. Page's formula against sampling

# %%
def page_entropy(m, n):
    """Mean entanglement entropy (nats) of a Haar-random pure state on C^m x C^n, m <= n (eq. 10.4)."""
    m, n = min(m, n), max(m, n)
    return sum(1.0 / k for k in range(n + 1, m * n + 1)) - (m - 1) / (2 * n)


def random_schmidt_weights(m, n, size=1):
    """Eigenvalues of the reduced state of `size` Haar-random pure states on C^m x C^n."""
    G = rng.normal(size=(size, m, n)) + 1j * rng.normal(size=(size, m, n))  # Gaussian = Haar direction
    s = np.linalg.svd(G, compute_uv=False) ** 2
    return s / s.sum(axis=1, keepdims=True)


def entropy_nats(lam):
    lam = np.clip(lam, 1e-300, None)
    return -(lam * np.log(lam)).sum(axis=-1)


# the simplest case, two qubits: <S> = 1/3 nat
assert abs(page_entropy(2, 2) - 1 / 3) < 1e-14
print("small systems (2e5 samples each):   m  n   <S> sampled   Page exact   <purity> sampled  (m+n)/(mn+1)")
for m, n in ((2, 2), (2, 3), (3, 3), (2, 8), (4, 6)):
    lam = random_schmidt_weights(m, n, size=200_000)
    S = entropy_nats(lam)
    pur = (lam**2).sum(axis=1)
    err_S = S.std() / np.sqrt(len(S))  # standard error of the mean
    err_P = pur.std() / np.sqrt(len(pur))
    assert abs(S.mean() - page_entropy(m, n)) < 5 * err_S, (m, n)
    assert abs(pur.mean() - (m + n) / (m * n + 1)) < 5 * err_P, (m, n)
    print(f"                                    {m}  {n}   {S.mean():.5f}       {page_entropy(m, n):.5f}"
          f"      {pur.mean():.5f}           {(m + n) / (m * n + 1):.5f}")

# large-n asymptote: <S> ~ ln m - m/(2n)
for m, n in ((16, 64), (32, 32), (64, 1024)):
    assert abs(page_entropy(m, n) - (np.log(m) - m / (2 * n))) < 1.0 / (m * n)
print("asymptote  <S> = ln m - m/(2n) + O(1/mn)                              OK")

# %% [markdown]
# ## A2. The Page curve of a 12-qubit register

# %%
N_Q = 12  # number of qubits
n_samples = 12  # random states (sample-to-sample spread is about 0.01 bit, see A3)
cuts = np.arange(1, N_Q)  # number of qubits in subsystem A
S_page = np.array([page_entropy(2**k, 2 ** (N_Q - k)) for k in cuts]) / np.log(2)  # bits
S_samples = np.zeros((n_samples, len(cuts)))  # bits
for i in range(n_samples):
    psi = rng.normal(size=2**N_Q) + 1j * rng.normal(size=2**N_Q)
    psi /= np.linalg.norm(psi)
    for j, kq in enumerate(cuts):
        s = np.linalg.svd(psi.reshape(2**kq, 2 ** (N_Q - kq)), compute_uv=False) ** 2
        S_samples[i, j] = entropy_nats(s) / np.log(2)
assert np.max(np.abs(S_samples.mean(axis=0) - S_page)) < 0.02  # 4 standard errors at the half cut
deficit_half = N_Q / 2 - S_page[N_Q // 2 - 1]  # bits short of maximal at the half cut
assert abs(deficit_half - 0.5 / np.log(2)) < 1e-3  # -> 1/(2 ln 2) = 0.7213 bit
print(f"12 qubits: max deviation of sampled mean from Page = "
      f"{np.max(np.abs(S_samples.mean(axis=0) - S_page)):.2e} bit; "
      f"half-cut entropy {S_page[N_Q // 2 - 1]:.4f} bit = 6 - {deficit_half:.4f}")


def cut_entropy_bits(psi, kq):
    s = np.linalg.svd(psi.reshape(2**kq, -1), compute_uv=False) ** 2
    return float(entropy_nats(s[s > 1e-14]) / np.log(2))


ghz = np.zeros(2**N_Q)
ghz[0] = ghz[-1] = 1 / np.sqrt(2)
# 1D cluster state: CZ on every neighbouring pair applied to |+>^N; amplitude (-1)^(number of
# adjacent 11 pairs) / 2^(N/2)
idx = np.arange(2**N_Q)
bits = (idx[:, None] >> np.arange(N_Q - 1, -1, -1)) & 1  # bit j of basis state, qubit 0 leftmost
cluster = (-1.0) ** (bits[:, :-1] * bits[:, 1:]).sum(axis=1) / 2 ** (N_Q / 2)
S_ghz = np.array([cut_entropy_bits(ghz, kq) for kq in cuts])
S_cluster = np.array([cut_entropy_bits(cluster, kq) for kq in cuts])
assert np.allclose(S_ghz, 1) and np.allclose(S_cluster, 1)
print("GHZ and 1D cluster states: exactly 1 bit across every contiguous cut      OK")


# Graph-state entropy from the graph (eq. 5.5): S(rho_A) = rank over GF(2) of the block of the
# adjacency matrix that connects A to its complement.  Tested on the line graph for cuts that
# are NOT contiguous, where the answer is no longer 1 bit.
def gf2_rank(M):
    """Rank of a 0/1 matrix with arithmetic modulo 2 (Gaussian elimination)."""
    M = (np.array(M, dtype=np.uint8) % 2).copy()
    rank = 0
    for col in range(M.shape[1]):
        pivots = np.nonzero(M[rank:, col])[0]
        if len(pivots) == 0:
            continue
        piv = rank + pivots[0]
        M[[rank, piv]] = M[[piv, rank]]
        for row in range(M.shape[0]):
            if row != rank and M[row, col]:
                M[row] ^= M[rank]
        rank += 1
        if rank == M.shape[0]:
            break
    return rank


def subset_entropy_bits(psi, subset, n_qubits):
    """Entanglement entropy (bits) between the qubits in `subset` (0 = leftmost) and the rest."""
    rest = [q for q in range(n_qubits) if q not in subset]
    t = psi.reshape([2] * n_qubits).transpose(list(subset) + rest).reshape(2 ** len(subset), -1)
    s = np.linalg.svd(t, compute_uv=False) ** 2
    return float(entropy_nats(s[s > 1e-14]) / np.log(2))


adjacency = np.zeros((N_Q, N_Q), dtype=np.uint8)  # line graph 0-1-2-...-11
for q in range(N_Q - 1):
    adjacency[q, q + 1] = adjacency[q + 1, q] = 1
graph_cuts = {
    "first 5 qubits": [0, 1, 2, 3, 4],
    "qubits 3-6 (interior block)": [3, 4, 5, 6],
    "qubits 0 and 6": [0, 6],
    "qubits 0, 1, 6, 7": [0, 1, 6, 7],
    "even qubits": [0, 2, 4, 6, 8, 10],
}
print("graph-state entropy of the 12-qubit line graph: S from the state vector, rank_GF(2) of Gamma_AB")
for name, sub in graph_cuts.items():
    rest = [q for q in range(N_Q) if q not in sub]
    rank = gf2_rank(adjacency[np.ix_(sub, rest)])
    S_sub = subset_entropy_bits(cluster, sub, N_Q)
    assert abs(S_sub - rank) < 1e-9, (name, S_sub, rank)
    print(f"   {name:28s}: S = {S_sub:.6f} bit, rank = {rank}")
expected_ranks = [1, 2, 2, 3, 6]  # counted by hand from the graph
assert [gf2_rank(adjacency[np.ix_(s, [q for q in range(N_Q) if q not in s])])
        for s in graph_cuts.values()] == expected_ranks

# %% [markdown]
# ## A3. Concentration of measure

# %%
qubits = np.arange(2, 13, 2)  # total number of qubits, half-and-half cut
spread = []
for nq in qubits:
    m = 2 ** (nq // 2)
    reps = 4000 if nq <= 8 else 200
    S = entropy_nats(random_schmidt_weights(m, m, size=reps)) / np.log(2)
    spread.append(S.std())
spread = np.array(spread)
assert np.all(np.diff(spread) < 0)  # the distribution of S narrows as N grows
assert np.all(np.abs(spread[2:] * 2.0 ** (qubits[2:] / 2) * np.log(2) - 0.5) < 0.08)  # std ~ 0.5 * 2^(-N/2) nat
print("std of half-cut entropy (bits):", ", ".join(f"N={n}: {s:.1e}" for n, s in zip(qubits, spread)))

# %% [markdown]
# ## B1. Two-mode squeezed vacuum in Fock space

# %%
def tmsv_coefficients(r, cutoff):
    """Schmidt coefficients c_n = sqrt(1 - lam^2) lam^n, lam = tanh r, of eq. (8.1)."""
    lam = np.tanh(r)
    return np.sqrt(1 - lam**2) * lam ** np.arange(cutoff)


def log_negativity(rho, dA, dB):
    """E_N = log2 ||rho^{T_B}||_1 (eq. 3.3)."""
    pt = rho.reshape(dA, dB, dA, dB).transpose(0, 3, 2, 1).reshape(dA * dB, dA * dB)
    return float(np.log2(np.abs(np.linalg.eigvalsh(pt)).sum()))


r = 0.6  # squeeze parameter (dimensionless); 5.2 dB
NC = 60  # Fock-space cutoff per mode
c = tmsv_coefficients(r, NC)
assert abs((c**2).sum() - 1) < 1e-10  # truncation error is negligible
a = np.diag(np.sqrt(np.arange(1, NC)), 1)  # annihilation operator
x = (a + a.T) / np.sqrt(2)  # position quadrature
p = (a - a.T) / (1j * np.sqrt(2))  # momentum quadrature
psi = np.diag(c).astype(complex)  # coefficient matrix psi[nA, nB]


def expect2(opA, opB):
    """<psi| opA x opB |psi> for the coefficient matrix psi."""
    return np.vdot(psi, opA @ psi @ opB.T)


I_N = np.eye(NC)
var_xm = (expect2(x @ x, I_N) + expect2(I_N, x @ x) - 2 * expect2(x, x)).real  # Var(xA - xB)
var_pp = (expect2(p @ p, I_N) + expect2(I_N, p @ p) + 2 * expect2(p, p)).real  # Var(pA + pB)
assert abs(var_xm - np.exp(-2 * r)) < 1e-6 and abs(var_pp - np.exp(-2 * r)) < 1e-6
nbar = (c**2 * np.arange(NC)).sum()  # mean photon number per mode
assert abs(nbar - np.sinh(r) ** 2) < 1e-8
S_bits = float(entropy_nats(c**2) / np.log(2))
S_formula = (np.cosh(r) ** 2 * np.log2(np.cosh(r) ** 2) - np.sinh(r) ** 2 * np.log2(np.sinh(r) ** 2))
assert abs(S_bits - S_formula) < 1e-8
EN_pure = 2 * np.log2(c.sum())  # for a pure state ||rho^T||_1 = (sum of Schmidt coefficients)^2
assert abs(EN_pure - 2 * r / np.log(2)) < 1e-6
print(f"TMSV r = {r}: Var(xA-xB) = Var(pA+pB) = {var_xm:.5f} = e^(-2r); Duan sum {var_xm + var_pp:.4f} < 2; "
      f"nbar = {nbar:.4f}; S = {S_bits:.4f} bit; E_N = {EN_pure:.4f} = 2r/ln2")

# %% [markdown]
# ## B2. Loss on both arms: Fock space against the covariance-matrix formula

# %%
def loss_kraus(eta, cutoff):
    """Kraus operators of a pure-loss channel of transmission eta:
    K_k |n> = sqrt(C(n,k) eta^(n-k) (1-eta)^k) |n-k>,  k = number of photons lost."""
    ops = []
    for k in range(cutoff):
        K = np.zeros((cutoff, cutoff))
        for n in range(k, cutoff):
            K[n - k, n] = np.sqrt(comb(n, k) * eta ** (n - k) * (1 - eta) ** k)
        ops.append(K)
    return ops


def en_gaussian(r, eta):
    """Log-negativity (bits) of a TMSV with transmission eta on each arm (eqs. 8.4-8.5)."""
    nu_minus = (1 - eta * (1 - np.exp(-2 * r))) / 2  # smallest symplectic eigenvalue of the PT state
    return np.maximum(0.0, -np.log2(2 * nu_minus))


def symplectic_min_pt(sigma):
    """Smallest symplectic eigenvalue of the partially transposed two-mode covariance matrix.
    Ordering (xA, pA, xB, pB); partial transposition flips the sign of pB."""
    flip = np.diag([1.0, 1.0, 1.0, -1.0])
    sig = flip @ sigma @ flip
    Omega = np.kron(np.eye(2), np.array([[0.0, 1.0], [-1.0, 0.0]]))  # symplectic form
    return float(np.min(np.abs(np.linalg.eigvals(1j * Omega @ sig))))


def tmsv_cov(r, eta=1.0):
    """Covariance matrix of the TMSV after loss eta on each arm (vacuum variance 1/2)."""
    ch, sh = np.cosh(2 * r) / 2, np.sinh(2 * r) / 2
    Zm = np.diag([1.0, -1.0])
    sigma = np.block([[ch * np.eye(2), sh * Zm], [sh * Zm, ch * np.eye(2)]])
    return eta * sigma + (1 - eta) * np.eye(4) / 2


r_l, NCL = 0.5, 26  # squeezing and cutoff for the lossy check (tanh(0.5)^26 ~ 2e-9)
cl = tmsv_coefficients(r_l, NCL)
for eta in (1.0, 0.7, 0.4, 0.1):
    Ks = loss_kraus(eta, NCL)
    rho = np.zeros((NCL * NCL, NCL * NCL))
    for KA in Ks:
        for KB in Ks:
            v = (KA @ np.diag(cl) @ KB.T).reshape(-1)  # (K_A x K_B)|psi>
            if v @ v > 1e-16:
                rho += np.outer(v, v)
    assert abs(np.trace(rho) - 1) < 1e-7
    en_fock = log_negativity(rho, NCL, NCL)
    en_cm = en_gaussian(r_l, eta)
    nu = symplectic_min_pt(tmsv_cov(r_l, eta))
    assert abs(nu - (1 - eta * (1 - np.exp(-2 * r_l))) / 2) < 1e-12  # closed form of nu_minus
    assert abs(en_fock - en_cm) < 2e-5, (eta, en_fock, en_cm)
    duan = 2 * (1 - eta * (1 - np.exp(-2 * r_l)))  # Var(xA-xB) + Var(pA+pB) after loss
    assert duan < 2 or eta == 0
    print(f"   eta = {eta:.1f}: E_N Fock = {en_fock:.5f}, Gaussian formula = {en_cm:.5f}; Duan sum = {duan:.4f}")
print("lossy TMSV: Fock-space log-negativity = covariance-matrix formula          OK")

# %% [markdown]
# ## B3. Worked example 3: 10 dB of two-mode squeezing

# %%
dB = 10.0  # two-mode squeezing in decibels: variance of (xA - xB) relative to two vacuum units
r10 = dB * np.log(10) / 20  # e^{-2r} = 10^{-dB/10}
lam10 = np.tanh(r10)
S10 = np.cosh(r10) ** 2 * np.log2(np.cosh(r10) ** 2) - np.sinh(r10) ** 2 * np.log2(np.sinh(r10) ** 2)
print(f"10 dB: r = {r10:.4f}, tanh r = {lam10:.4f}, nbar = sinh^2 r = {np.sinh(r10) ** 2:.3f}, "
      f"Duan sum = {2 * np.exp(-2 * r10):.3f}, E_N = {2 * r10 / np.log(2):.3f} ebit, "
      f"S = {S10:.3f} ebit")
for km, eta in ((0, 1.0), (15, 10 ** (-0.2 * 15 / 10)), (50, 10 ** (-0.2 * 50 / 10))):
    print(f"   {km:3d} km of 0.2 dB/km fibre per arm: eta = {eta:.3f}, "
          f"Duan sum = {2 * (1 - eta * (1 - np.exp(-2 * r10))):.3f}, E_N = {en_gaussian(r10, eta):.3f} ebit, "
          f"limit r->inf: {-np.log2(1 - eta) if eta < 1 else np.inf:.3f}")
assert abs(r10 - 1.1513) < 1e-4

# %% [markdown]
# ## Figure

# %%
fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.5))

ax = axes[0]
for i in range(n_samples):
    ax.plot(cuts, S_samples[i], ".", color="tab:blue", ms=4, alpha=0.5,
            label="random states (12 samples)" if i == 0 else None)
ax.plot(cuts, S_page, "-", color="tab:blue", lw=1, label="Page, eq. (10.4)")
ax.plot(cuts, np.minimum(cuts, N_Q - cuts), "k:", label="maximum, $\\min(k, N-k)$")
ax.plot(cuts, S_ghz, "s-", color="tab:red", ms=4, label="GHZ")
ax.plot(cuts, S_cluster, "^--", color="tab:green", ms=4, label="1D cluster state")
ax.set_xlabel("qubits in subsystem $A$, $k$")
ax.set_ylabel("entanglement entropy (bits)")
ax.set_title(f"Page curve, $N={N_Q}$ qubits")
ax.set_ylim(0, 8.6)
ax.legend(fontsize=8, loc="upper center", ncol=2)

ax = axes[1]
ax.semilogy(qubits, spread, "o-", label="std of $S$ at the half cut")
ax.semilogy(qubits, [qq / 2 - page_entropy(2 ** (qq // 2), 2 ** (qq // 2)) / np.log(2) for qq in qubits],
            "s--", label="mean deficit $N/2-\\langle S\\rangle$")
ax.axhline(0.5 / np.log(2), color="0.5", lw=0.8)
ax.text(8.5, 0.5 / np.log(2) * 0.72, "$1/(2\\ln 2)$ bit", fontsize=8)
ax.set_xlabel("total number of qubits $N$")
ax.set_ylabel("bits")
ax.set_title("Typical states: nearly maximal, sharply concentrated")
ax.legend(fontsize=8)
ax.grid(alpha=0.3, which="both")

ax = axes[2]
dBs = np.linspace(0, 15, 200)  # squeezing (dB)
rs = dBs * np.log(10) / 20
for eta, st in ((1.0, "-"), (0.9, "-"), (0.5, "-"), (0.1, "-")):
    line, = ax.plot(dBs, en_gaussian(rs, eta), st, label=f"$\\eta={eta}$")
    if eta < 1:
        ax.axhline(-np.log2(1 - eta), color=line.get_color(), ls=":", lw=0.8)
ax.plot([10], [2 * r10 / np.log(2)], "ko", ms=5)
ax.annotate("10 dB (Eberle et al. 2013)", (10, 2 * r10 / np.log(2)), (3.2, 4.2),
            arrowprops=dict(arrowstyle="->", lw=0.7), fontsize=8)
ax.set_xlabel("two-mode squeezing (dB)")
ax.set_ylabel("logarithmic negativity $E_N$ (ebits)")
ax.set_title("Two-mode squeezed vacuum, transmittance $\\eta$ per arm")
ax.legend(fontsize=8, loc="upper left")

fig.tight_layout()
fig.savefig(FIG / "page_and_squeezing.png", dpi=150, bbox_inches="tight")
print("saved", FIG / "page_and_squeezing.png")
