"""
Module 13, script 4: detecting entanglement in mixed states. Werner states,
the PPT criterion, concurrence, a witness and the CHSH threshold.

What it computes
----------------
For the two-qubit Werner state rho_W(p) = p |Psi-><Psi-| + (1-p) 1/4,
README eq. (10.2):

1. Eigenvalues of the partial transpose, (1+p)/4 three times and (1-3p)/4,
   README eq. (10.4); negativity max(0, (3p-1)/4).
2. Wootters' concurrence, README eq. (10.6), equal to max(0, (3p-1)/2), and
   the entanglement of formation (10.7). Cross-checked against QuTiP.
3. The witness W = 1/2 - |Psi-><Psi-| = (1 + XX + YY + ZZ)/4, README eq.
   (10.8): Tr(W rho_W) = (1-3p)/4, and W >= 0 on product states.
4. The largest CHSH value from the Horodecki criterion, README eq. (10.9):
   S_max = 2 sqrt(2) p, also found by brute-force optimisation of settings.
   The same comparison is made for three random mixed states and a dephased
   Bell state, so that (10.9) is tested away from the Werner family, and the
   numbers of README Worked example 4 are reproduced.
5. An explicit separable decomposition of rho_W(1/3), README eq. (10.5).
6. The entropies S(AB), S(A) and the conditional entropy S(AB) - S(A),
   which turns negative at p = 0.7476.
7. For 20 000 random two-qubit mixed states (Hilbert-Schmidt measure): the
   PPT criterion and the concurrence agree on which states are entangled
   (Peres-Horodecki theorem), and the negativity N lies between the bounds
   [sqrt((1-C)^2 + C^2) - (1-C)]/2 <= N <= C/2 (Verstraete et al. 2001).
   The separable fraction is compared with 8/33 (Slater's conjecture; a
   proof was reported in 2024).

What to expect
--------------
Every analytic formula is reproduced to 1e-10 (1e-7 for the concurrence,
which involves square roots of near-zero eigenvalues; 1e-6 for the
brute-force optimisations). The sampled separable fraction agrees with 8/33
within 5 standard errors. Figure:
figures/werner_entanglement.png, showing the three thresholds
p = 1/3 (entangled), 1/sqrt(2) (violates CHSH) and 0.7476 (negative
conditional entropy).

Units: everything is dimensionless; entropies in bits where stated.
"""

# %%
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import qutip
from scipy.optimize import brentq, minimize

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)

rng = np.random.default_rng(1989)  # seeded: deterministic output
TOL = 1e-10  # tolerance for analytic comparisons (dimensionless)

I2 = np.eye(2, dtype=complex)
X = np.array([[0, 1], [1, 0]], dtype=complex)
Y = np.array([[0, -1j], [1j, 0]], dtype=complex)
Z = np.array([[1, 0], [0, -1]], dtype=complex)
PAULI = np.array([X, Y, Z])
PSI_M = np.array([0, 1, -1, 0], dtype=complex) / np.sqrt(2)  # singlet
P_SINGLET = np.outer(PSI_M, PSI_M.conj())
YY = np.kron(Y, Y)


# %% [markdown]
# ## Functions

# %%
def werner(p):
    """Werner state, README eq. (10.2); p is the visibility (dimensionless)."""
    return p * P_SINGLET + (1 - p) * np.eye(4) / 4


def partial_transpose(rho):
    """Transpose on the second qubit, README eq. (10.3)."""
    return rho.reshape(2, 2, 2, 2).transpose(0, 3, 2, 1).reshape(4, 4)


def negativity(rho):
    """Sum of the absolute values of the negative eigenvalues of rho^{T_B}."""
    ev = np.linalg.eigvalsh(partial_transpose(rho))
    return float(max(0.0, -ev[ev < 0].sum()))


def concurrence(rho):
    """Wootters' concurrence of a two-qubit state, README eq. (10.6)."""
    rho_tilde = YY @ rho.conj() @ YY  # spin-flipped state
    lam = np.sqrt(np.clip(np.linalg.eigvals(rho @ rho_tilde).real, 0, None))
    lam = np.sort(lam)[::-1]
    return float(max(0.0, lam[0] - lam[1] - lam[2] - lam[3]))


def h2(x):
    """Binary entropy in bits."""
    x = np.clip(x, 1e-300, 1 - 1e-16)
    return float(-x * np.log2(x) - (1 - x) * np.log2(1 - x))


def eof(C):
    """Entanglement of formation in ebits from the concurrence, README eq. (10.7)."""
    return h2((1 + np.sqrt(1 - C**2)) / 2) if C > 0 else 0.0


def entropy_bits(rho):
    """Von Neumann entropy in bits, README eq. (4.1) divided by ln 2."""
    lam = np.linalg.eigvalsh(rho)
    lam = lam[lam > 1e-15]
    return float(-np.sum(lam * np.log2(lam)))


def corr_matrix(rho):
    """T_ij = Tr(rho sigma_i x sigma_j), a real 3x3 matrix."""
    return np.array([[np.trace(rho @ np.kron(PAULI[i], PAULI[j])).real for j in range(3)] for i in range(3)])


def chsh_max(rho):
    """Horodecki criterion, README eq. (10.9): 2 sqrt(m1 + m2)."""
    T = corr_matrix(rho)
    m = np.sort(np.linalg.eigvalsh(T.T @ T))[::-1]
    return float(2 * np.sqrt(m[0] + m[1]))


def unit(th, ph):
    """Unit 3-vector with polar angle th and azimuth ph (rad)."""
    return np.array([np.sin(th) * np.cos(ph), np.sin(th) * np.sin(ph), np.cos(th)])


def chsh_brute(rho, starts=8):
    """Maximise |S| over the four measurement directions numerically."""
    T = corr_matrix(rho)

    def neg_S(x):
        a0, a1, b0, b1 = (unit(x[2 * k], x[2 * k + 1]) for k in range(4))
        return -abs(a0 @ T @ (b0 + b1) + a1 @ T @ (b0 - b1))

    best = 0.0
    for _ in range(starts):
        res = minimize(neg_S, rng.uniform(0, np.pi, 8), method="Nelder-Mead",
                       options={"xatol": 1e-9, "fatol": 1e-12, "maxiter": 20000})
        best = max(best, -res.fun)
    return best


# %% [markdown]
# ## 1-4. Werner states against the analytic formulas

# %%
p_grid = np.linspace(0, 1, 101)  # visibility
min_pt, neg, conc, EoF, wit, Smax = (np.empty_like(p_grid) for _ in range(6))
W = 0.5 * np.eye(4) - P_SINGLET  # entanglement witness
assert np.allclose(W, (np.eye(4) + np.kron(X, X) + np.kron(Y, Y) + np.kron(Z, Z)) / 4, atol=1e-12)

for i, p in enumerate(p_grid):
    rho = werner(p)
    ev_pt = np.sort(np.linalg.eigvalsh(partial_transpose(rho)))
    assert np.allclose(ev_pt, np.sort([(1 - 3 * p) / 4] + [(1 + p) / 4] * 3), atol=TOL)  # (10.4)
    min_pt[i] = ev_pt[0]
    neg[i] = negativity(rho)
    conc[i] = concurrence(rho)
    EoF[i] = eof(conc[i])
    wit[i] = np.trace(W @ rho).real
    Smax[i] = chsh_max(rho)
    # QuTiP cross-check of the concurrence
    q = qutip.Qobj(rho, dims=[[2, 2], [2, 2]])
    assert abs(qutip.concurrence(q) - conc[i]) < 1e-7

assert np.allclose(neg, np.maximum(0, (3 * p_grid - 1) / 4), atol=TOL)
assert np.allclose(conc, np.maximum(0, (3 * p_grid - 1) / 2), atol=1e-7)
assert np.allclose(wit, (1 - 3 * p_grid) / 4, atol=TOL)
assert np.allclose(Smax, 2 * np.sqrt(2) * p_grid, atol=TOL)
for p in (0.5, 0.8, 1.0):
    assert abs(chsh_brute(werner(p)) - 2 * np.sqrt(2) * p) < 1e-6
# The Horodecki formula (10.9) against brute-force optimisation for states that are
# NOT Werner states: three random mixed states and the dephased Bell state of Problem 13.
PHI_P = np.array([1, 0, 0, 1], dtype=complex) / np.sqrt(2)
PHI_M = np.array([1, 0, 0, -1], dtype=complex) / np.sqrt(2)
test_states = []
for _ in range(3):
    G = rng.normal(size=(4, 2)) + 1j * rng.normal(size=(4, 2))  # rank-2 random state
    test_states.append(G @ G.conj().T / np.trace(G @ G.conj().T).real)
q_deph = 0.2  # dephasing probability
test_states.append((1 - q_deph) * np.outer(PHI_P, PHI_P.conj()) + q_deph * np.outer(PHI_M, PHI_M.conj()))
for rho in test_states:
    assert abs(chsh_brute(rho) - chsh_max(rho)) < 1e-6
assert abs(chsh_max(test_states[-1]) - 2 * np.sqrt(1 + (1 - 2 * q_deph) ** 2)) < TOL
assert abs(concurrence(test_states[-1]) - abs(1 - 2 * q_deph)) < 1e-7

# Numbers of README Worked example 4 (Micius, S = 2.37 modelled as a Werner state)
p_micius = 2.37 / (2 * np.sqrt(2))  # visibility
C_micius = concurrence(werner(p_micius))
assert abs(p_micius - 0.838) < 5e-4 and abs(C_micius - 0.757) < 5e-4
assert abs(eof(C_micius) - 0.665) < 5e-4
assert abs(np.vdot(PSI_M, werner(p_micius) @ PSI_M).real - 0.878) < 5e-4  # Bell-state fidelity

print("1-4. Werner state rho_W(p): numerical values against analytic formulas")
print("   p      min eig PT   negativity  concurrence  E_F (ebit)  Tr(W rho)   S_max")
for p in (0.0, 1 / 3, 0.5, 1 / np.sqrt(2), 0.8, 1.0):
    rho = werner(p)
    C = concurrence(rho)
    print(f"   {p:.4f}  {np.linalg.eigvalsh(partial_transpose(rho)).min():+.4f}      "
          f"{negativity(rho):.4f}      {C:.4f}       {eof(C):.4f}      "
          f"{np.trace(W @ rho).real:+.4f}     {chsh_max(rho):.4f}")

# The witness is non-negative on every product state: <a b|W|a b> = 1/2 - |<a b|Psi->|^2 >= 0
w_min = np.inf
for _ in range(20000):
    a = rng.normal(size=2) + 1j * rng.normal(size=2)
    b = rng.normal(size=2) + 1j * rng.normal(size=2)
    ab = np.kron(a / np.linalg.norm(a), b / np.linalg.norm(b))
    w_min = min(w_min, np.vdot(ab, W @ ab).real)
assert w_min >= -1e-12
print(f"   smallest <a b|W|a b> over 20000 random product states: {w_min:.2e} (>= 0)")

# %% [markdown]
# ## 5. Explicit separable decomposition at p = 1/3
#
# rho_W(1/3) = (1/6) sum over n in {+-x, +-y, +-z} of |n><n| (x) |-n><-n|.

# %%
rho_sep = np.zeros((4, 4), dtype=complex)
for i in range(3):
    for sgn in (+1, -1):
        up = (I2 + sgn * PAULI[i]) / 2  # projector on spin up along +-axis i
        dn = (I2 - sgn * PAULI[i]) / 2  # projector on the opposite direction
        rho_sep += np.kron(up, dn) / 6
assert np.allclose(rho_sep, werner(1 / 3), atol=1e-12)  # README eq. (10.5)
print("\n5. rho_W(1/3) equals an equal mixture of six anti-aligned product states: separable.")

# %% [markdown]
# ## 6. Entropies

# %%
S_AB = np.array([entropy_bits(werner(p)) for p in p_grid])  # joint entropy (bits)
S_A = 1.0  # each reduced state is 1/2: one bit


def cond_entropy(p):
    return entropy_bits(werner(p)) - S_A


p_cond = brentq(cond_entropy, 0.5, 0.99)  # where S(AB) = S(A)
lam = np.array([(1 + 3 * p_cond) / 4] + [(1 - p_cond) / 4] * 3)
assert abs(-np.sum(lam * np.log2(lam)) - 1) < 1e-9
print(f"\n6. S(AB) - S(A) changes sign at p = {p_cond:.4f}; above it the whole is more ordered than a part.")

# %% [markdown]
# ## 7. Random two-qubit mixed states

# %%
n_rand = 20_000  # number of random density matrices
C_rand = np.empty(n_rand)
N_rand = np.empty(n_rand)
for i in range(n_rand):
    G = rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4))  # Ginibre matrix
    rho = G @ G.conj().T
    rho /= np.trace(rho).real  # Hilbert-Schmidt-distributed density matrix
    C_rand[i] = concurrence(rho)
    N_rand[i] = negativity(rho)
eps = 1e-9
ppt = N_rand < eps  # positive partial transpose
zero_c = C_rand < eps  # zero concurrence
n_disagree = int(np.sum(ppt != zero_c))
frac_sep = ppt.mean()
se_frac = np.sqrt(frac_sep * (1 - frac_sep) / n_rand)
print(f"\n7. {n_rand} random states: PPT and zero concurrence disagree in {n_disagree} cases.")
print(f"   separable fraction = {frac_sep:.4f} +/- {se_frac:.4f}   (exact value 8/33 = {8 / 33:.4f})")
lower = (np.sqrt((1 - C_rand) ** 2 + C_rand**2) - (1 - C_rand)) / 2  # Verstraete et al. bound on N
ent_mask = ~ppt  # the bounds are trivial (0 = 0) for separable states: report entangled ones only
print(f"   entangled states: smallest C/2 - N = {np.min(C_rand[ent_mask] / 2 - N_rand[ent_mask]):.2e};  "
      f"smallest N - lower bound = {np.min((N_rand - lower)[ent_mask]):.2e}")
assert n_disagree == 0
assert np.all(C_rand >= 2 * N_rand - 1e-8)  # N <= C/2
assert np.all(N_rand >= lower - 1e-8)  # N >= [sqrt((1-C)^2 + C^2) - (1-C)]/2
assert abs(frac_sep - 8 / 33) < 5 * se_frac

# %% [markdown]
# ## Figure

# %%
fig, axs = plt.subplots(1, 2, figsize=(12.5, 4.6))
ax = axs[0]
ax.plot(p_grid, conc, lw=2, label="concurrence $C=(3p-1)/2$")
ax.plot(p_grid, EoF, lw=2, label="entanglement of formation (ebits)")
ax.plot(p_grid, 4 * min_pt, lw=2, ls="--", label=r"$4\times$ min eigenvalue of $\rho^{T_B}$ $=1-3p$")
ax.plot(p_grid, Smax / 2, lw=2, ls="-.", label=r"$S_{\max}/2=\sqrt{2}\,p$")
ax.plot(p_grid, S_AB - S_A, lw=1.5, ls=":", color="k", label="$S(AB)-S(A)$ (bits)")
ax.axhline(0, color="k", lw=0.8)
ax.axhline(1, color="gray", lw=0.8)
for xv, lab in ((1 / 3, "1/3"), (1 / np.sqrt(2), r"$1/\sqrt{2}$"), (p_cond, f"{p_cond:.3f}")):
    ax.axvline(xv, color="gray", lw=1, ls=":")
    ax.text(xv + 0.008, -1.9, lab, fontsize=8, rotation=90, va="bottom")
ax.axvspan(0, 1 / 3, color="C2", alpha=0.10)
ax.axvspan(1 / 3, 1 / np.sqrt(2), color="C1", alpha=0.10)
ax.axvspan(1 / np.sqrt(2), 1, color="C3", alpha=0.10)
ax.text(0.03, 1.72, "separable", fontsize=9)
ax.text(0.36, 1.72, "entangled,\nno CHSH violation", fontsize=9, va="center")
ax.text(0.74, 1.72, "violates CHSH", fontsize=9)
ax.set_ylim(-2.05, 1.95)
ax.set_xlabel("visibility $p$")
ax.set_ylabel("dimensionless")
ax.set_title(r"Werner state $p\,|\Psi^-\rangle\langle\Psi^-|+(1-p)\,\mathbb{1}/4$")
ax.legend(fontsize=8, loc="lower left", bbox_to_anchor=(0.0, 0.08))
ax.grid(alpha=0.25)

ax = axs[1]
ent = ~ppt
ax.scatter(C_rand[ent][::4], N_rand[ent][::4], s=3, alpha=0.4, label="random entangled states")
cc = np.linspace(0, 1, 100)
ax.plot(cc, cc / 2, "k-", lw=1.2, label="$N=C/2$ (upper bound; pure and Werner states)")
ax.plot(cc, (np.sqrt((1 - cc) ** 2 + cc**2) - (1 - cc)) / 2, "k--", lw=1.2,
        label="lower bound (Verstraete et al. 2001)")
ax.plot(conc, neg, color="C3", lw=2, label="Werner states")
ax.set_xlim(0, 0.6)
ax.set_ylim(0, 0.3)
ax.set_xlabel("concurrence $C$")
ax.set_ylabel(r"negativity $N$")
ax.set_title(f"Random two-qubit states: {100 * (1 - frac_sep):.1f}% entangled")
ax.legend(fontsize=8)
ax.grid(alpha=0.25)
fig.tight_layout()
fig.savefig(FIG / "werner_entanglement.png", dpi=150, bbox_inches="tight")
plt.close(fig)

print("\nAll checks passed. Figure written to", FIG / "werner_entanglement.png")
