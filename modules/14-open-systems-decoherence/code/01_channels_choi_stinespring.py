# %% [markdown]
# # Module 14, script 01: quantum channels, the Choi matrix and the Stinespring dilation
#
# Kraus maps for the standard qubit channels, the test of complete positivity,
# the dilation to a unitary on system plus environment, and the reason
# T2 cannot exceed 2 T1.

# %%
"""Kraus maps, Choi matrices and Stinespring dilations for qubit channels.

What it computes
----------------
1. The dephasing, amplitude-damping and depolarising channels from their Kraus
   operators (README eqs. 2.1 to 2.3). For each it checks trace preservation
   (eq. 1.3), builds the Choi matrix (eq. 1.5), checks that it is positive
   semidefinite, and recovers a Kraus set from its eigenvectors (eq. 1.6) that
   reproduces the channel on random states.
2. The transpose map. It is positive and trace preserving, but its Choi matrix is
   the SWAP operator, which has eigenvalue -1: it is not completely positive.
   Applied to half of a Bell pair it produces an operator with eigenvalue -1/2.
3. The Stinespring isometry V = sum_k K_k (x) |k> (eq. 1.7): V^dagger V = 1 and
   tracing out the environment reproduces the channel; tracing out the system
   gives the complementary channel, whose output for a dephasing channel is the
   state of the environment that "knows" which basis state the qubit was in.
4. The family of depolarising maps rho -> (1-p) rho + p 1/2. The Choi
   eigenvalues are p/2 (three times) and 2 - 3p/2, so the map is completely
   positive only for 0 <= p <= 4/3; p = 2 (the "universal NOT") is not physical.
5. The phenomenological Bloch-equation map with relaxation time T1 and coherence
   time T2. Its Choi matrix has the eigenvalue pair
       1 - p/2 +- sqrt(p^2/4 + c^2),   p = 1 - exp(-t/T1),  c = exp(-t/T2),
   and the lower one is negative at short times unless T2 <= 2 T1 (README
   Section 3.4).
6. The Lindblad generator (eq. 3.8) for a qubit with decay rate gamma and pure
   dephasing rate gamma_phi, exponentiated as a 4x4 matrix. The resulting map
   must equal amplitude damping followed by dephasing with the parameters of
   eq. (3.12), and must compose as a semigroup.

What to expect
--------------
All assertions pass. The figure figures/channels_choi.png has three panels: the
images of the Bloch sphere under the three channels, the Choi spectrum of the
depolarising family, and the lowest Choi eigenvalue of the T1-T2 map.
"""
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.linalg import expm

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)

rng = np.random.default_rng(14)  # seeded generator for random test states

# Pauli matrices and the qubit basis (|0> is the ground state, Z|0> = +|0>); dimensionless
I2 = np.eye(2, dtype=complex)
X = np.array([[0, 1], [1, 0]], dtype=complex)
Y = np.array([[0, -1j], [1j, 0]], dtype=complex)
Z = np.array([[1, 0], [0, -1]], dtype=complex)
SM = np.array([[0, 1], [0, 0]], dtype=complex)  # sigma_minus = |0><1|, lowers the excitation


# %% [markdown]
# ## Kraus operators of the standard channels


# %%
def kraus_dephasing(p):
    """Phase-flip channel, README eq. (2.1). p = probability of a Z error (dimensionless)."""
    return [np.sqrt(1 - p) * I2, np.sqrt(p) * Z]


def kraus_amplitude_damping(g):
    """Amplitude damping, README eq. (2.2). g = probability that |1> has decayed (dimensionless)."""
    k0 = np.array([[1, 0], [0, np.sqrt(1 - g)]], dtype=complex)
    k1 = np.sqrt(g) * SM
    return [k0, k1]


def kraus_depolarising(p):
    """Depolarising channel rho -> (1-p) rho + p 1/2, README eq. (2.3). Valid Kraus set for 0 <= p <= 1."""
    return [np.sqrt(1 - 3 * p / 4) * I2, np.sqrt(p / 4) * X, np.sqrt(p / 4) * Y, np.sqrt(p / 4) * Z]


def apply_kraus(kraus, rho):
    """E(rho) = sum_k K rho K^dagger, README eq. (1.2)."""
    return sum(k @ rho @ k.conj().T for k in kraus)


def choi(channel, d=2):
    """Choi matrix J = sum_ij |i><j| (x) E(|i><j|), README eq. (1.5); trace d."""
    J = np.zeros((d * d, d * d), dtype=complex)
    for i in range(d):
        for j in range(d):
            eij = np.zeros((d, d), dtype=complex)
            eij[i, j] = 1.0
            J += np.kron(eij, channel(eij))
    return J


def kraus_from_choi(J, d=2, tol=1e-12):
    """Kraus operators from the eigenvectors of a positive Choi matrix, README eq. (1.6)."""
    w, v = np.linalg.eigh(J)
    out = []
    for lam, vec in zip(w, v.T):
        if lam > tol:
            # vec has components <i, a | v>; K_{a i} = sqrt(lam) <i, a | v>
            out.append(np.sqrt(lam) * vec.reshape(d, d).T)
    return out


def random_state(d=2):
    """A random full-rank density matrix (dimensionless)."""
    a = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
    rho = a @ a.conj().T
    return rho / np.trace(rho)


def ptrace_out(J, d=2):
    """Partial trace over the second (output) factor of a d^2 x d^2 matrix."""
    return np.einsum("iaja->ij", J.reshape(d, d, d, d))


# %% [markdown]
# ## 1. The three channels are completely positive and trace preserving

# %%
channels = {
    "dephasing p=0.3": kraus_dephasing(0.3),
    "amplitude damping g=0.4": kraus_amplitude_damping(0.4),
    "depolarising p=0.5": kraus_depolarising(0.5),
}
print("1. Standard channels")
for name, ks in channels.items():
    completeness = sum(k.conj().T @ k for k in ks)
    assert np.allclose(completeness, I2, atol=1e-13), name
    J = choi(lambda r, ks=ks: apply_kraus(ks, r))
    evals = np.linalg.eigvalsh(J)
    assert evals.min() > -1e-13, name  # completely positive
    assert np.allclose(ptrace_out(J), I2, atol=1e-13), name  # trace preserving
    ks_rec = kraus_from_choi(J)
    assert len(ks_rec) == np.sum(evals > 1e-12)
    for _ in range(5):
        rho = random_state()
        assert np.allclose(apply_kraus(ks, rho), apply_kraus(ks_rec, rho), atol=1e-12)
    print(f"   {name:26s} Choi eigenvalues {np.round(evals, 4)}  Kraus rank {len(ks_rec)}")

# Bloch-vector form of amplitude damping: (x, y, z) -> (sqrt(1-g) x, sqrt(1-g) y, g + (1-g) z)
g = 0.4
rho = random_state()
out = apply_kraus(kraus_amplitude_damping(g), rho)
bloch = lambda r: np.real([np.trace(r @ X), np.trace(r @ Y), np.trace(r @ Z)])
x, y, z = bloch(rho)
assert np.allclose(bloch(out), [np.sqrt(1 - g) * x, np.sqrt(1 - g) * y, g + (1 - g) * z], atol=1e-13)
print("   amplitude damping acts on the Bloch vector as an affine map: checked")

# %% [markdown]
# ## 2. The transpose is positive but not completely positive

# %%
J_T = choi(lambda r: r.T)
swap = np.array([[1, 0, 0, 0], [0, 0, 1, 0], [0, 1, 0, 0], [0, 0, 0, 1]], dtype=complex)
assert np.allclose(J_T, swap)
ev_T = np.linalg.eigvalsh(J_T)
assert np.isclose(ev_T.min(), -1.0)
# positivity on single-qubit states: transpose keeps the spectrum
for _ in range(5):
    rho = random_state()
    assert np.allclose(np.linalg.eigvalsh(rho.T), np.linalg.eigvalsh(rho))
# act on the second qubit of a Bell pair: (1 (x) T)(|Phi+><Phi+|) = SWAP / 2
phi = np.array([1, 0, 0, 1], dtype=complex) / np.sqrt(2)
bell = np.outer(phi, phi.conj())
pt = bell.reshape(2, 2, 2, 2).transpose(0, 3, 2, 1).reshape(4, 4)  # partial transpose on qubit 2
assert np.isclose(np.linalg.eigvalsh(pt).min(), -0.5)
print("2. Transpose map: Choi matrix = SWAP, eigenvalues", np.round(ev_T, 3))
print("   partial transpose of a Bell state has lowest eigenvalue", np.linalg.eigvalsh(pt).min().round(3))

# %% [markdown]
# ## 3. Stinespring dilation and the complementary channel
#
# V maps the system into system (x) environment; the environment needs one
# dimension per Kraus operator.

# %%
print("3. Stinespring dilation")
for name, ks in channels.items():
    n_env = len(ks)
    V = np.zeros((2 * n_env, 2), dtype=complex)  # ordering: system index major, environment minor
    for k, K in enumerate(ks):
        e_k = np.zeros(n_env)
        e_k[k] = 1.0
        V += np.kron(K, e_k.reshape(-1, 1))
    assert np.allclose(V.conj().T @ V, I2, atol=1e-13)  # isometry
    rho = random_state()
    big = (V @ rho @ V.conj().T).reshape(2, n_env, 2, n_env)
    rho_s = np.einsum("ikjk->ij", big)  # trace over the environment
    rho_e = np.einsum("kikj->ij", big)  # trace over the system: complementary channel
    assert np.allclose(rho_s, apply_kraus(ks, rho), atol=1e-13)
    assert np.isclose(np.trace(rho_e).real, 1.0)
    print(f"   {name:26s} environment dimension {n_env}: V^dag V = 1 and Tr_E reproduces the channel")

# Full dephasing as a CNOT onto an environment qubit: the environment ends up
# holding a copy of the Z-basis populations (README eq. 1.1 with <E_0|E_1> = 0).
ks = [np.diag([1, 0]).astype(complex), np.diag([0, 1]).astype(complex)]  # K_k = |k><k|
V = np.kron(ks[0], np.array([[1], [0]])) + np.kron(ks[1], np.array([[0], [1]]))
psi = np.array([np.sqrt(0.3), np.sqrt(0.7) * np.exp(0.4j)])
big = (V @ np.outer(psi, psi.conj()) @ V.conj().T).reshape(2, 2, 2, 2)
rho_s = np.einsum("ikjk->ij", big)
rho_e = np.einsum("kikj->ij", big)
assert np.allclose(rho_s, np.diag([0.3, 0.7])) and np.allclose(rho_e, np.diag([0.3, 0.7]))
print("   full dephasing: system and environment both end in diag(0.3, 0.7)")

# %% [markdown]
# ## 4. Which depolarising maps are physical?

# %%
p_grid = np.linspace(-0.2, 2.2, 241)  # depolarising parameter (dimensionless)
spec_dep = np.array([np.linalg.eigvalsh(choi(lambda r, p=p: (1 - p) * r + p * np.trace(r) * I2 / 2)) for p in p_grid])
for p, ev in zip(p_grid, spec_dep):
    expected = np.sort([p / 2, p / 2, p / 2, 2 - 1.5 * p])
    assert np.allclose(ev, expected, atol=1e-12)
cp_range = p_grid[spec_dep.min(axis=1) > -1e-12]
assert np.isclose(cp_range.min(), 0.0, atol=1e-9) and np.isclose(cp_range.max(), 4 / 3, atol=0.011)
print(f"4. Depolarising family is completely positive for {cp_range.min():.2f} <= p <= {cp_range.max():.2f} (analytic: 0 to 4/3)")

# %% [markdown]
# ## 5. T2 <= 2 T1 from complete positivity


# %%
def t1t2_map(rho, p, c):
    """Bloch-equation map at zero temperature: |1> decays with probability p, coherence is multiplied by c."""
    out = np.zeros((2, 2), dtype=complex)
    out[0, 0] = rho[0, 0] + p * rho[1, 1]
    out[1, 1] = (1 - p) * rho[1, 1]
    out[0, 1] = c * rho[0, 1]
    out[1, 0] = c * rho[1, 0]
    return out


def min_choi_t1t2(t, T1, T2):
    """Lowest eigenvalue of the Choi matrix of the T1-T2 map after time t (t, T1, T2 in the same units)."""
    p, c = 1 - np.exp(-t / T1), np.exp(-t / T2)
    return np.linalg.eigvalsh(choi(lambda r: t1t2_map(r, p, c))).min()


T1 = 1.0  # relaxation time (arbitrary units; only ratios matter)
ratios = np.linspace(0.5, 3.0, 251)  # T2 / T1
times = [0.05, 0.3, 1.0]  # t / T1
min_ev = np.array([[min_choi_t1t2(t, T1, r * T1) for r in ratios] for t in times])
for row, t in zip(min_ev, times):
    p = 1 - np.exp(-t / T1)
    c = np.exp(-t / (ratios * T1))
    analytic = np.minimum(1 - p / 2 - np.sqrt(p**2 / 4 + c**2), 0.0)
    assert np.allclose(row, analytic, atol=1e-12)
    physical = ratios[row > -1e-12]
    assert physical.max() <= 2.0 + 1e-9
assert min_choi_t1t2(0.05, T1, 2.0 * T1) > -1e-12  # T2 = 2 T1 is allowed
assert min_choi_t1t2(0.05, T1, 2.2 * T1) < -1e-4  # T2 > 2 T1 is not
print("5. T1-T2 map: Choi matrix positive for all t only if T2 <= 2 T1 (checked against the analytic eigenvalue)")

# %% [markdown]
# ## 6. From the Lindblad generator to the channel
#
# Row-stacking vectorisation: vec(A rho B) = (A (x) B^T) vec(rho).


# %%
def liouvillian(H_over_hbar, c_ops):
    """Matrix of the GKSL generator, README eq. (3.8), acting on row-stacked rho. Units: 1/time."""
    d = H_over_hbar.shape[0]
    Id = np.eye(d)
    L = -1j * (np.kron(H_over_hbar, Id) - np.kron(Id, H_over_hbar.T))
    for c in c_ops:
        cdc = c.conj().T @ c
        L += np.kron(c, c.conj()) - 0.5 * np.kron(cdc, Id) - 0.5 * np.kron(Id, cdc.T)
    return L


gamma = 1.0 / 80.0  # energy decay rate, 1/microsecond (T1 = 80 microseconds, a typical transmon)
gamma_phi = 1.0 / 150.0  # pure dephasing rate, 1/microsecond
c_ops = [np.sqrt(gamma) * SM, np.sqrt(gamma_phi / 2) * Z]
Lmat = liouvillian(np.zeros((2, 2)), c_ops)
t = 30.0  # elapsed time, microseconds
semigroup = lambda r, tt=t: (expm(Lmat * tt) @ r.reshape(-1)).reshape(2, 2)

J_L = choi(semigroup)
assert np.linalg.eigvalsh(J_L).min() > -1e-13
g_t = 1 - np.exp(-gamma * t)  # damping probability, README eq. (3.12)
p_t = 0.5 * (1 - np.exp(-gamma_phi * t))  # phase-flip probability, README eq. (3.12)
composed = lambda r: apply_kraus(kraus_dephasing(p_t), apply_kraus(kraus_amplitude_damping(g_t), r))
for _ in range(5):
    rho = random_state()
    assert np.allclose(semigroup(rho), composed(rho), atol=1e-12)
    assert np.allclose(semigroup(semigroup(rho, 10.0), 20.0), semigroup(rho, 30.0), atol=1e-12)
T1_us, T2_us = 1 / gamma, 1 / (gamma / 2 + gamma_phi)
print(f"6. exp(Lt) = dephasing(p={p_t:.4f}) o amplitude damping(g={g_t:.4f}); T1 = {T1_us:.0f} us, T2 = {T2_us:.1f} us")
print(f"   Kraus rank of the 30 us channel: {len(kraus_from_choi(J_L))}")

# %% [markdown]
# ## Figure

# %%
fig, axes = plt.subplots(1, 3, figsize=(14, 4.2))

ax = axes[0]
th = np.linspace(0, 2 * np.pi, 400)  # polar angle on the great circle y = 0 (rad)
ax.plot(np.sin(th), np.cos(th), "k:", lw=1, label="pure states")
for name, ks, col in [
    ("dephasing, $p=0.3$", kraus_dephasing(0.3), "C0"),
    ("amplitude damping, $\\gamma=0.4$", kraus_amplitude_damping(0.4), "C3"),
    ("depolarising, $p=0.5$", kraus_depolarising(0.5), "C2"),
]:
    pts = []
    for a in th:
        psi = np.array([np.cos(a / 2), np.sin(a / 2)], dtype=complex)
        b = bloch(apply_kraus(ks, np.outer(psi, psi.conj())))
        pts.append([b[0], b[2]])
    pts = np.array(pts)
    ax.plot(pts[:, 0], pts[:, 1], color=col, label=name)
ax.set_aspect("equal")
ax.set_xlabel(r"$r_x$")
ax.set_ylabel(r"$r_z$  ($\vert 0\rangle$ at top)")
ax.set_title("Image of the Bloch sphere (section $r_y=0$)")
ax.legend(fontsize=7, loc="lower left")

ax = axes[1]
ax.plot(p_grid, spec_dep[:, 0], "C3", label="lowest eigenvalue")
ax.plot(p_grid, spec_dep[:, -1], "C0", label="highest eigenvalue")
ax.axhline(0, color="k", lw=0.5)
ax.axvspan(0, 4 / 3, color="C2", alpha=0.15, label="completely positive")
ax.set_xlabel(r"$p$ in $\rho\to(1-p)\rho+p\,\mathbb{1}/2$")
ax.set_ylabel("Choi eigenvalues")
ax.set_title("Depolarising family")
ax.legend(fontsize=8)

ax = axes[2]
for row, t in zip(min_ev, times):
    ax.plot(ratios, row, label=f"$t/T_1={t}$")
ax.axvline(2.0, color="k", ls="--", lw=0.8)
ax.axhline(0, color="k", lw=0.5)
ax.set_xlabel(r"$T_2/T_1$")
ax.set_ylabel("lowest Choi eigenvalue")
ax.set_title(r"Bloch-equation map: physical only for $T_2\leq 2T_1$")
ax.legend(fontsize=8)

fig.tight_layout()
fig.savefig(FIG / "channels_choi.png", dpi=150, bbox_inches="tight")
print("figure saved:", FIG / "channels_choi.png")
