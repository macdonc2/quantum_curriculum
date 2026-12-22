"""Module 15, script 01: entanglement measures across families of states, bound entanglement, monogamy.

What the script does
--------------------
1. Implements the partial transpose (README eq. 3.1), negativity and logarithmic negativity
   (eq. 3.3), Wootters' concurrence and the entanglement of formation (eq. 3.5),
   and checks them against closed forms on three two-qubit families:
     - pure states cos(theta)|00> + sin(theta)|11>:  C = sin(2 theta), N = C/2, E_F = h(cos^2 theta);
     - Werner states (eq. 3.2):  C = max(0, (3p-1)/2), N = max(0, (3p-1)/4);
     - a Bell pair with amplitude damping of strength gamma on one qubit:
       C = sqrt(1-gamma), N = (1-gamma)/2.
2. Checks the Werner-state thresholds of the hierarchy in Section 6: entangled for p > 1/3
   (PPT criterion), CHSH-violating for p > 1/sqrt(2) (Horodecki criterion, S_max = 2 sqrt(2) p),
   and verifies by Monte Carlo the local-hidden-state model that reproduces every projective
   measurement at p = 1/2.
3. Samples random two-qubit mixed states and checks the bounds
   sqrt((1-C)^2 + C^2) - (1-C) <= 2N <= C  (Verstraete et al. 2001).
4. Builds the 3x3 bound-entangled state from the "Tiles" unextendible product basis
   (Bennett et al. 1999): checks that it is PPT (so undistillable) and that the realignment
   criterion (eq. 3.9) detects its entanglement.
5. Checks the Coffman-Kundu-Wootters inequality (eq. 4.1) on GHZ, W and random three-qubit
   states, and that the residual equals the three-tangle computed from the hyperdeterminant
   (eq. 4.2).

Units: everything is dimensionless; entropies are in bits (ebits).

Expect: every assertion passes; figure figures/entanglement_measures.png with three panels.
"""
# %%
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)

rng = np.random.default_rng(15)  # seeded generator: the script is deterministic

# %% [markdown]
# ## 1. Tools: partial transpose, negativity, concurrence, entanglement of formation

# %%
I2 = np.eye(2)  # single-qubit identity
X = np.array([[0, 1], [1, 0]], dtype=complex)  # Pauli X
Y = np.array([[0, -1j], [1j, 0]], dtype=complex)  # Pauli Y
Z = np.array([[1, 0], [0, -1]], dtype=complex)  # Pauli Z
PAULI = [X, Y, Z]


def ket(*amps):
    """Column vector from amplitudes (not normalised automatically)."""
    return np.array(amps, dtype=complex)


def proj(v):
    """Projector |v><v| / <v|v>."""
    v = np.asarray(v, dtype=complex)
    return np.outer(v, v.conj()) / np.vdot(v, v).real


def partial_transpose(rho, dA, dB):
    """Transpose on subsystem B of a (dA*dB)-dimensional density matrix (eq. 3.1)."""
    r = rho.reshape(dA, dB, dA, dB)  # indices (i, j, k, l) = <i j| rho |k l>
    return r.transpose(0, 3, 2, 1).reshape(dA * dB, dA * dB)


def negativity(rho, dA, dB):
    """N = (||rho^{T_B}||_1 - 1)/2 = sum of |negative eigenvalues| of rho^{T_B} (eq. 3.3)."""
    ev = np.linalg.eigvalsh(partial_transpose(rho, dA, dB))
    return float(-ev[ev < 0].sum())


def log_negativity(rho, dA, dB):
    """E_N = log2 ||rho^{T_B}||_1 in ebits (eq. 3.3)."""
    return float(np.log2(2 * negativity(rho, dA, dB) + 1))


def concurrence(rho):
    """Wootters' concurrence of a two-qubit state (eq. 3.5)."""
    yy = np.kron(Y, Y)
    R = rho @ yy @ rho.conj() @ yy  # rho * rho-tilde
    lam = np.sqrt(np.abs(np.sort(np.linalg.eigvals(R).real)[::-1]))  # decreasing
    return float(max(0.0, lam[0] - lam[1] - lam[2] - lam[3]))


def h2(x):
    """Binary entropy in bits, with h2(0) = h2(1) = 0."""
    x = np.clip(np.asarray(x, dtype=float), 1e-300, 1 - 1e-16)
    return -(x * np.log2(x) + (1 - x) * np.log2(1 - x))


def eof_from_concurrence(C):
    """Entanglement of formation of two qubits from the concurrence (eq. 3.5), in ebits."""
    return h2((1 + np.sqrt(1 - np.asarray(C) ** 2)) / 2)


def entropy_bits(rho):
    """von Neumann entropy in bits."""
    ev = np.linalg.eigvalsh(rho)
    ev = ev[ev > 1e-14]
    return float(-(ev * np.log2(ev)).sum())


def ptrace_B(rho, dA, dB):
    """Reduced state of A."""
    return np.einsum("ijkj->ik", rho.reshape(dA, dB, dA, dB))


# Bell states
PSI_MINUS = ket(0, 1, -1, 0) / np.sqrt(2)  # singlet (|01> - |10>)/sqrt(2)
PHI_PLUS = ket(1, 0, 0, 1) / np.sqrt(2)  # (|00> + |11>)/sqrt(2)

# %% [markdown]
# ## 2. Three two-qubit families against closed forms

# %%
# (a) pure states cos(theta)|00> + sin(theta)|11>
thetas = np.linspace(0, np.pi / 2, 41)  # Schmidt angle (rad)
for th in thetas:
    rho = proj(ket(np.cos(th), 0, 0, np.sin(th)))
    C = concurrence(rho)
    assert abs(C - np.sin(2 * th)) < 1e-7
    assert abs(negativity(rho, 2, 2) - np.sin(2 * th) / 2) < 1e-10
    S_A = entropy_bits(ptrace_B(rho, 2, 2))  # entropy of entanglement (bits)
    assert abs(eof_from_concurrence(C) - S_A) < 1e-6
print("pure states: C = sin(2 theta), N = C/2, E_F = S(rho_A)      OK")


# (b) Werner states
def werner(p):
    """rho_W(p) = p |psi-><psi-| + (1-p) 1/4  (eq. 3.2); p is the singlet weight ('visibility')."""
    return p * proj(PSI_MINUS) + (1 - p) * np.eye(4) / 4


ps = np.linspace(0, 1, 201)  # Werner visibility (dimensionless)
C_w = np.array([concurrence(werner(p)) for p in ps])
N_w = np.array([negativity(werner(p), 2, 2) for p in ps])
assert np.allclose(C_w, np.maximum(0, (3 * ps - 1) / 2), atol=1e-7)
assert np.allclose(N_w, np.maximum(0, (3 * ps - 1) / 4), atol=1e-10)
EF_w = eof_from_concurrence(C_w)
EN_w = np.log2(2 * N_w + 1)
print("Werner states: C = (3p-1)/2, N = (3p-1)/4 for p > 1/3        OK")


# (c) Bell pair with amplitude damping on qubit B
def damped_bell(gamma):
    """|Phi+> after an amplitude-damping channel of strength gamma on qubit B (Module 14)."""
    K0 = np.array([[1, 0], [0, np.sqrt(1 - gamma)]], dtype=complex)  # no-decay Kraus operator
    K1 = np.array([[0, np.sqrt(gamma)], [0, 0]], dtype=complex)  # decay |1> -> |0>
    rho0 = proj(PHI_PLUS)
    return sum(np.kron(I2, K) @ rho0 @ np.kron(I2, K).conj().T for K in (K0, K1))


gammas = np.linspace(0, 1, 101)  # decay probability (dimensionless)
C_ad = np.array([concurrence(damped_bell(g)) for g in gammas])
N_ad = np.array([negativity(damped_bell(g), 2, 2) for g in gammas])
assert np.allclose(C_ad, np.sqrt(1 - gammas), atol=1e-6)
assert np.allclose(N_ad, (1 - gammas) / 2, atol=1e-10)
print("damped Bell pair: C = sqrt(1-gamma), N = (1-gamma)/2          OK")

# Two states with the same concurrence but different negativity: the measures do not
# order states in the same way.
p_half = 2 / 3  # Werner state with C = 1/2
g_half = 3 / 4  # damped Bell pair with C = 1/2
print(f"same C = 0.5:  Werner N = {negativity(werner(p_half), 2, 2):.4f},"
      f"  damped Bell N = {negativity(damped_bell(g_half), 2, 2):.4f}")

# %% [markdown]
# ## 3. Werner-state hierarchy: entanglement, steering, CHSH

# %%
def chsh_max(rho):
    """Largest CHSH value over all projective settings (Horodecki criterion):
    S_max = 2 sqrt(m1 + m2), with m1, m2 the two largest eigenvalues of T^T T,
    T_ij = Tr[rho sigma_i x sigma_j]."""
    T = np.array([[np.trace(rho @ np.kron(a, b)).real for b in PAULI] for a in PAULI])
    m = np.sort(np.linalg.eigvalsh(T.T @ T))[::-1]
    return 2 * np.sqrt(m[0] + m[1])


S_w = np.array([chsh_max(werner(p)) for p in ps])
assert np.allclose(S_w, 2 * np.sqrt(2) * ps, atol=1e-10)
P_ENT = 1 / 3  # entanglement threshold (PPT)
P_STEER = 1 / 2  # steering threshold (projective measurements, and all POVMs)
P_LHV_LO, P_LHV_HI = 1 / 1.4546, 1 / 1.4367  # bounds on 1/K_G(3) (Designolle et al. 2023)
P_CHSH = 1 / np.sqrt(2)  # CHSH threshold
print(f"thresholds: entangled p > {P_ENT:.4f}; steerable p > {P_STEER:.4f}; "
      f"Bell-nonlocal (projective) for p above a value in [{P_LHV_LO:.4f}, {P_LHV_HI:.4f}]; "
      f"CHSH p > {P_CHSH:.4f}")

# Local-hidden-state model at p = 1/2 (Section 6): hidden variable = unit vector lam, uniform on
# the sphere; Bob holds the pure state with Bloch vector lam; Alice, asked to measure along a,
# announces  -sign(a . lam).  The assemblage it produces must equal that of the Werner state:
#   sigma_{+|a} = (1/4)(1 - p a.sigma)  (eq. 6.3),  i.e. Bloch vector of the normalised state = -p a.
n_mc = 400_000  # Monte Carlo samples of the hidden variable
lam = rng.normal(size=(n_mc, 3))
lam /= np.linalg.norm(lam, axis=1, keepdims=True)
for a in (np.array([0, 0, 1.0]), np.array([1, 1, 0]) / np.sqrt(2), np.array([1, -2, 2]) / 3):
    plus = -np.sign(lam @ a) > 0  # hidden variables for which Alice announces +1
    prob_plus = plus.mean()  # should be 1/2
    bloch_B = lam[plus].mean(axis=0)  # Bob's conditional Bloch vector; should be -a/2
    assert abs(prob_plus - 0.5) < 5e-3
    assert np.linalg.norm(bloch_B - (-0.5 * a)) < 5e-3
print("local-hidden-state model reproduces the p = 1/2 Werner assemblage  OK")

# %% [markdown]
# ## 4. Random two-qubit states: concurrence against negativity

# %%
def random_density_matrix(d, rank=None):
    """Random state from the Hilbert-Schmidt (rank=d) or induced measure: G G^dagger / Tr."""
    k = d if rank is None else rank
    G = rng.normal(size=(d, k)) + 1j * rng.normal(size=(d, k))
    rho = G @ G.conj().T
    return rho / np.trace(rho).real


n_rand = 3000  # number of random states
CN = np.array([(concurrence(r), negativity(r, 2, 2))
               for r in (random_density_matrix(4, rank=rng.integers(1, 5)) for _ in range(n_rand))])
C_r, N_r = CN[:, 0], CN[:, 1]
lower = np.sqrt((1 - C_r) ** 2 + C_r**2) - (1 - C_r)  # Verstraete et al. lower bound on 2N
assert np.all(2 * N_r <= C_r + 1e-7), "2N <= C violated"
assert np.all(2 * N_r >= lower - 1e-7), "lower bound on 2N violated"
# PPT is necessary and sufficient for two qubits: C > 0 exactly when N > 0
assert np.all((C_r > 1e-6) == (N_r > 1e-9))
print(f"{n_rand} random two-qubit states: bounds on 2N in terms of C hold; "
      f"fraction entangled = {(N_r > 1e-9).mean():.3f}")

# %% [markdown]
# ## 5. Bound entanglement from an unextendible product basis

# %%
e = np.eye(3)  # qutrit basis |0>, |1>, |2>
s2 = np.sqrt(2)
tiles = [
    np.kron(e[0], (e[0] - e[1]) / s2),
    np.kron(e[2], (e[1] - e[2]) / s2),
    np.kron((e[0] - e[1]) / s2, e[2]),
    np.kron((e[1] - e[2]) / s2, e[0]),
    np.kron(e.sum(0) / np.sqrt(3), e.sum(0) / np.sqrt(3)),
]  # the five "Tiles" product states
gram = np.array([[abs(np.vdot(a, b)) for b in tiles] for a in tiles])
assert np.allclose(gram, np.eye(5), atol=1e-12), "Tiles states are not orthonormal"
rho_be = (np.eye(9) - sum(proj(v) for v in tiles)) / 4  # normalised projector on the complement
assert abs(np.trace(rho_be) - 1) < 1e-12 and np.linalg.matrix_rank(rho_be, tol=1e-10) == 4

min_pt = np.linalg.eigvalsh(partial_transpose(rho_be, 3, 3)).min()
assert min_pt > -1e-12, "state is not PPT"


def realignment_norm(rho, dA, dB):
    """Trace norm of the realigned matrix R_{(i k),(j l)} = <i j| rho |k l>  (eq. 3.9).
    Separable states have norm <= 1."""
    R = rho.reshape(dA, dB, dA, dB).transpose(0, 2, 1, 3).reshape(dA * dA, dB * dB)
    return float(np.linalg.svd(R, compute_uv=False).sum())


ccnr = realignment_norm(rho_be, 3, 3)
assert ccnr > 1 + 1e-3, "realignment criterion does not detect the state"
# sanity checks of the criterion: product state gives exactly 1, a Bell state gives 2
assert abs(realignment_norm(proj(np.kron(e[0], e[1])), 3, 3) - 1) < 1e-12
assert abs(realignment_norm(proj(PHI_PLUS), 2, 2) - 2) < 1e-12
print(f"Tiles state: min eigenvalue of partial transpose = {min_pt:.2e} (PPT, negativity 0); "
      f"realignment norm = {ccnr:.4f} > 1 (entangled)  ->  bound entangled")

# %% [markdown]
# ## 6. Monogamy: the Coffman-Kundu-Wootters inequality

# %%
def reduced_pair(psi, keep):
    """Two-qubit reduced state of a three-qubit pure state; keep = (0,1), (0,2) or (1,2)."""
    t = psi.reshape(2, 2, 2)
    drop = ({0, 1, 2} - set(keep)).pop()
    t = np.moveaxis(t, drop, 2).reshape(4, 2)
    return t @ t.conj().T


def three_tangle(psi):
    """tau = 4 |Det_3(psi)|, Cayley's hyperdeterminant (eq. 4.2)."""
    a = psi.reshape(2, 2, 2)
    d1 = (a[0, 0, 0] ** 2 * a[1, 1, 1] ** 2 + a[0, 0, 1] ** 2 * a[1, 1, 0] ** 2
          + a[0, 1, 0] ** 2 * a[1, 0, 1] ** 2 + a[1, 0, 0] ** 2 * a[0, 1, 1] ** 2)
    d2 = (a[0, 0, 0] * a[1, 1, 1] * a[0, 1, 1] * a[1, 0, 0]
          + a[0, 0, 0] * a[1, 1, 1] * a[1, 0, 1] * a[0, 1, 0]
          + a[0, 0, 0] * a[1, 1, 1] * a[1, 1, 0] * a[0, 0, 1]
          + a[0, 1, 1] * a[1, 0, 0] * a[1, 0, 1] * a[0, 1, 0]
          + a[0, 1, 1] * a[1, 0, 0] * a[1, 1, 0] * a[0, 0, 1]
          + a[1, 0, 1] * a[0, 1, 0] * a[1, 1, 0] * a[0, 0, 1])
    d3 = (a[0, 0, 0] * a[1, 1, 0] * a[1, 0, 1] * a[0, 1, 1]
          + a[1, 1, 1] * a[0, 0, 1] * a[0, 1, 0] * a[1, 0, 0])
    return float(4 * abs(d1 - 2 * d2 + 4 * d3))


def ckw_terms(psi):
    """(C^2_{A|BC}, C^2_AB, C^2_AC) for a three-qubit pure state."""
    t = psi.reshape(2, 4)
    rho_A = t @ t.conj().T
    C2_A_BC = 4 * np.linalg.det(rho_A).real  # tangle of A with the rest
    return C2_A_BC, concurrence(reduced_pair(psi, (0, 1))) ** 2, concurrence(reduced_pair(psi, (0, 2))) ** 2


GHZ = np.zeros(8, dtype=complex)
GHZ[0] = GHZ[7] = 1 / np.sqrt(2)  # (|000> + |111>)/sqrt(2)
W = np.zeros(8, dtype=complex)
W[1] = W[2] = W[4] = 1 / np.sqrt(3)  # (|001> + |010> + |100>)/sqrt(3)

t_ghz, t_w = ckw_terms(GHZ), ckw_terms(W)
assert np.allclose(t_ghz, (1, 0, 0), atol=1e-7) and abs(three_tangle(GHZ) - 1) < 1e-12
assert np.allclose(t_w, (8 / 9, 4 / 9, 4 / 9), atol=1e-7) and three_tangle(W) < 1e-12
print(f"GHZ: C2_A|BC, C2_AB, C2_AC = {np.round(t_ghz, 6)}, three-tangle = {three_tangle(GHZ):.3f}")
print(f"W  : C2_A|BC, C2_AB, C2_AC = {np.round(t_w, 6)}, three-tangle = {three_tangle(W):.3f}")

n3 = 2000  # random three-qubit pure states (Haar)
ckw = np.zeros((n3, 3))
for i in range(n3):
    psi = rng.normal(size=8) + 1j * rng.normal(size=8)
    psi /= np.linalg.norm(psi)
    ckw[i] = ckw_terms(psi)
    residual = ckw[i, 0] - ckw[i, 1] - ckw[i, 2]
    assert residual > -1e-6, "CKW inequality violated"
    assert abs(residual - three_tangle(psi)) < 1e-5, "residual tangle != hyperdeterminant"
print(f"{n3} random three-qubit states: CKW holds and residual = three-tangle; "
      f"mean three-tangle = {np.mean(ckw[:, 0] - ckw[:, 1] - ckw[:, 2]):.3f}")

# %% [markdown]
# ## 7. Figure

# %%
fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.6))

ax = axes[0]
ax.plot(ps, C_w, label="concurrence $C$")
ax.plot(ps, 2 * N_w, "--", label="$2\\mathcal{N}$ (coincides with $C$)")
ax.plot(ps, EF_w, label="$E_F$ (ebits)")
ax.plot(ps, EN_w, label="$E_N$ (ebits)")
ax.plot(ps, np.maximum(S_w - 2, 0) / (2 * np.sqrt(2) - 2), ":", color="k",
        label="CHSH excess $(S-2)/(2\\sqrt{2}-2)$")
ax.axvspan(0, P_ENT, color="0.85", lw=0)
ax.axvspan(P_LHV_LO, P_LHV_HI, color="tab:red", alpha=0.35, lw=0)
for x_thr, name in ((P_ENT, "entangled"), (P_STEER, "steerable"), (P_CHSH, "CHSH")):
    ax.axvline(x_thr, color="0.4", lw=0.8)
    ax.text(x_thr + 0.01, 1.0, name, rotation=90, va="top", fontsize=8)
ax.set_xlabel("Werner visibility $p$")
ax.set_ylabel("measure")
ax.set_title("Werner states: measures and thresholds")
ax.legend(fontsize=7.5, loc="upper left", bbox_to_anchor=(0.0, 0.70))
ax.set_xlim(0, 1)
ax.set_ylim(0, 1.02)

ax = axes[1]
ax.scatter(C_r, 2 * N_r, s=3, alpha=0.35, color="tab:blue", label="random mixed states")
cc = np.linspace(0, 1, 200)
ax.plot(cc, cc, "k-", lw=1, label="upper bound $2\\mathcal{N}=C$ (pure, Werner)")
ax.plot(cc, np.sqrt((1 - cc) ** 2 + cc**2) - (1 - cc), "k--", lw=1, label="lower bound")
ax.plot(C_ad, 2 * N_ad, color="tab:orange", lw=1.5, label="damped Bell pair, $2\\mathcal{N}=C^2$")
ax.set_xlabel("concurrence $C$")
ax.set_ylabel("$2\\mathcal{N}$")
ax.set_title("Two measures, two orderings")
ax.legend(fontsize=8)

ax = axes[2]
ax.scatter(ckw[:, 0], ckw[:, 1] + ckw[:, 2], s=3, alpha=0.35, label="random pure states")
ax.plot([0, 1], [0, 1], "k-", lw=1, label="CKW bound")
ax.plot(*[t_ghz[0], t_ghz[1] + t_ghz[2]], "s", color="tab:red", ms=8, label="GHZ")
ax.plot(*[t_w[0], t_w[1] + t_w[2]], "^", color="tab:green", ms=9, label="W (saturates)")
ax.set_xlabel("$C^2_{A|BC}$")
ax.set_ylabel("$C^2_{AB}+C^2_{AC}$")
ax.set_title("Monogamy of three qubits")
ax.legend(fontsize=8, loc="upper left")

fig.tight_layout()
fig.savefig(FIG / "entanglement_measures.png", dpi=150, bbox_inches="tight")
print("saved", FIG / "entanglement_measures.png")
