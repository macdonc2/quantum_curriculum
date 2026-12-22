"""
Module 13, script 1: density matrices, ensembles, partial trace, Schmidt
decomposition and entanglement entropy.

What it computes
----------------
1. Two different ensembles of pure qubit states with the same density matrix
   (README eq. 1.1), and the unitary W of README eq. (1.7) that relates
   them (it is the Hadamard matrix). Measurement records are SAMPLED from
   each ensemble along several axes and shown to follow the same statistics,
   p(+1) = (1 + n.r)/2, README eq. (1.6).
2. The thermal density matrix of a proton spin in the Earth's field (README
   Worked example 1): polarisation tanh(hbar*omega/2kT), purity and entropy
   deficit, with real constants (CODATA values from scipy.constants). The
   same formula at 3 T and 310 K gives the MRI number of Problem 2.
3. The partial trace, README eq. (2.2), written with einsum and checked
   against QuTiP.
4. The Schmidt decomposition as a singular value decomposition, README
   eq. (3.2): reconstruction, equality of the nonzero spectra of rho_A and
   rho_B (3.3), and the entanglement entropy (4.3) of
   cos(theta)|00> + sin(theta)|11> against the binary entropy.
5. Purification, README eq. (3.4), and steering between the two ensembles
   of part 1 by a choice of measurement on the purifying qubit (3.5).
6. The mean entanglement entropy of Haar-random states of a 4 x 8 system
   against Page's formula (quoted in README section 4.2).

What to expect
--------------
All algebraic checks agree to 1e-12. Sampled frequencies agree with the Born
rule within 5 standard errors. The numbers quoted in Worked examples 1 and 2
are reproduced to the quoted precision. The sampled Page average agrees with
the formula within 5 standard errors of the mean (about 0.006 nat). Two
figures are written: figures/bloch_ensembles.png and
figures/schmidt_entropy.png.

Units: all states and density matrices are dimensionless. Entropies are in
nats unless a variable name ends in _bits.
"""

# %%
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import qutip
from scipy import constants as const

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)

rng = np.random.default_rng(13)  # seeded generator: the script is deterministic
TOL = 1e-12  # absolute tolerance for algebraic identities (dimensionless)

# Pauli matrices (dimensionless), basis order |0>, |1> with Z|0> = +|0>
I2 = np.eye(2, dtype=complex)
X = np.array([[0, 1], [1, 0]], dtype=complex)
Y = np.array([[0, -1j], [1j, 0]], dtype=complex)
Z = np.array([[1, 0], [0, -1]], dtype=complex)
PAULI = np.array([X, Y, Z])


# %% [markdown]
# ## Helper functions

# %%
def ket_from_bloch(r):
    """Pure qubit state (2-vector) whose Bloch vector is the unit vector r."""
    r = np.asarray(r, dtype=float)
    theta = np.arccos(np.clip(r[2], -1.0, 1.0))  # polar angle (rad)
    phi = np.arctan2(r[1], r[0])  # azimuth (rad)
    return np.array([np.cos(theta / 2), np.exp(1j * phi) * np.sin(theta / 2)])


def rho_from_bloch(r):
    """Density matrix (1 + r.sigma)/2, README eq. (1.5); r dimensionless, |r| <= 1."""
    return 0.5 * (I2 + np.einsum("i,ijk->jk", np.asarray(r, dtype=complex), PAULI))


def bloch_from_rho(rho):
    """Bloch vector r_i = Tr(rho sigma_i) (dimensionless)."""
    return np.real(np.einsum("jk,ikj->i", rho, PAULI))


def entropy(rho):
    """Von Neumann entropy -Tr rho ln rho in nats, README eq. (4.1)."""
    lam = np.linalg.eigvalsh(rho)  # eigenvalues (probabilities, dimensionless)
    lam = lam[lam > 1e-15]  # 0 ln 0 = 0
    return float(-np.sum(lam * np.log(lam)))


def binary_entropy(p):
    """h(p) = -p ln p - (1-p) ln(1-p) in nats; p is a probability."""
    p = np.clip(np.asarray(p, dtype=float), 1e-300, 1 - 1e-16)
    return -p * np.log(p) - (1 - p) * np.log1p(-p)


def partial_trace(rho, dA, dB, keep):
    """Reduced state of a bipartite density matrix, README eq. (2.2).

    rho has shape (dA*dB, dA*dB) with index (m n),(m' n') and the first
    subsystem leftmost (notation.md). keep = 'A' or 'B'.
    """
    t = rho.reshape(dA, dB, dA, dB)  # t[m, n, m', n']
    if keep == "A":
        return np.einsum("mnpn->mp", t)  # sum over the B index n = n'
    return np.einsum("mnmq->nq", t)  # sum over the A index m = m'


def schmidt(psi, dA, dB):
    """Schmidt decomposition by SVD, README eqs. (3.1)-(3.2).

    Returns (s, u, v): singular values s_k, and arrays whose columns are the
    Schmidt vectors |u_k> of A and |v_k> of B, so that
    psi = sum_k s_k |u_k> (x) |v_k>.
    """
    c = psi.reshape(dA, dB)  # coefficient matrix c[m, n]
    U, s, Vh = np.linalg.svd(c, full_matrices=False)  # c = U diag(s) Vh
    return s, U, Vh.T  # |v_k> has components (Vh)_{k n}, i.e. column k of Vh^T


def haar_state(dim):
    """Haar-random normalised state vector of dimension dim."""
    z = rng.normal(size=dim) + 1j * rng.normal(size=dim)
    return z / np.linalg.norm(z)


# %% [markdown]
# ## 1. Two ensembles, one density matrix
#
# Ensemble E1: |0> with probability 0.8, |1> with probability 0.2.
# Ensemble E2: two non-orthogonal pure states with Bloch vectors
# (+0.8, 0, 0.6) and (-0.8, 0, 0.6), probability 1/2 each.
# Both have Bloch vector r = (0, 0, 0.6).

# %%
r_target = np.array([0.0, 0.0, 0.6])  # Bloch vector of the mixed state (dimensionless)

ens1_p = np.array([0.8, 0.2])  # probabilities of ensemble 1
ens1_r = np.array([[0, 0, 1.0], [0, 0, -1.0]])  # Bloch vectors of its members
ens2_p = np.array([0.5, 0.5])  # probabilities of ensemble 2
ens2_r = np.array([[0.8, 0, 0.6], [-0.8, 0, 0.6]])  # Bloch vectors of its members


def rho_of_ensemble(p, rs):
    """rho = sum_i p_i |psi_i><psi_i|, README eq. (1.1)."""
    return sum(pi * np.outer(ket_from_bloch(ri), ket_from_bloch(ri).conj()) for pi, ri in zip(p, rs))


rho1 = rho_of_ensemble(ens1_p, ens1_r)
rho2 = rho_of_ensemble(ens2_p, ens2_r)
assert np.allclose(rho1, rho2, atol=TOL)
assert np.allclose(rho1, rho_from_bloch(r_target), atol=TOL)
purity = np.real(np.trace(rho1 @ rho1))  # Tr rho^2 (dimensionless)
assert abs(purity - (1 + 0.6**2) / 2) < TOL  # README eq. (1.6)
print("1. Two ensembles give the same density matrix:")
print(np.round(rho1.real, 6))
print(f"   purity Tr rho^2 = {purity:.4f} (analytic (1+r^2)/2 = {(1 + 0.36) / 2:.4f})")
print(f"   entropy = {entropy(rho1):.6f} nat = {entropy(rho1) / np.log(2):.6f} bit")
assert abs(entropy(rho1) - binary_entropy(0.8)) < TOL

# README eq. (1.7): sqrt(q_j)|phi_j> = sum_i W_ji sqrt(p_i)|psi_i> with W unitary.
# Rows of `amp1`, `amp2` are the sub-normalised members sqrt(p)|psi> of each ensemble.
amp1 = np.array([np.sqrt(pi) * ket_from_bloch(ri) for pi, ri in zip(ens1_p, ens1_r)])
amp2 = np.array([np.sqrt(qj) * ket_from_bloch(rj) for qj, rj in zip(ens2_p, ens2_r)])
W_hjw = amp2 @ np.linalg.inv(amp1)  # solves amp2 = W amp1 (amp1 is invertible here)
assert np.allclose(W_hjw @ W_hjw.conj().T, I2, atol=TOL)  # W is unitary
assert np.allclose(W_hjw, np.array([[1, 1], [1, -1]]) / np.sqrt(2), atol=TOL)  # Hadamard
print("   the two ensembles are related by the unitary W of eq. (1.7) = Hadamard matrix")


def sample_ensemble(p, rs, n_axis, shots):
    """Simulate `shots` runs: draw a member of the ensemble, measure n.sigma.

    Returns the observed frequency of the outcome +1 (dimensionless).
    """
    member = rng.choice(len(p), size=shots, p=p)  # which pure state was prepared
    p_plus = 0.5 * (1 + rs[member] @ n_axis)  # Born rule for that pure state
    return np.mean(rng.random(shots) < p_plus)


shots = 200_000  # number of simulated measurements per axis and ensemble
axes = {
    "z": np.array([0, 0, 1.0]),
    "x": np.array([1.0, 0, 0]),
    "y": np.array([0, 1.0, 0]),
    "(x+z)/sqrt2": np.array([1.0, 0, 1.0]) / np.sqrt(2),
}
print("   axis          Born p(+1)   ensemble 1   ensemble 2")
for name, n_axis in axes.items():
    p_born = 0.5 * (1 + n_axis @ r_target)  # README eq. (1.6)
    f1 = sample_ensemble(ens1_p, ens1_r, n_axis, shots)
    f2 = sample_ensemble(ens2_p, ens2_r, n_axis, shots)
    se = np.sqrt(p_born * (1 - p_born) / shots)  # binomial standard error
    assert abs(f1 - p_born) < 5 * se and abs(f2 - p_born) < 5 * se
    print(f"   {name:12s}  {p_born:.4f}       {f1:.4f}       {f2:.4f}")

# %% [markdown]
# ## 2. Thermal state of a proton spin in the Earth's field
#
# H = -(hbar*omega_L/2) Z, rho = exp(-H/kT)/Tr(...). The Bloch vector has
# length tanh(hbar*omega_L / 2kT).

# %%
gamma_p = const.physical_constants["shielded proton gyromag. ratio"][0]  # rad s^-1 T^-1
B_earth = 50e-6  # magnetic flux density (T), mid-latitude total field
T_room = 293.0  # temperature (K), as in README Worked example 1
omega_L = gamma_p * B_earth  # Larmor angular frequency (rad/s)
x_th = const.hbar * omega_L / (2 * const.k * T_room)  # hbar*omega/2kT (dimensionless)
pol = np.tanh(x_th)  # polarisation |r| (dimensionless)
rho_th = np.diag(np.exp(np.array([x_th, -x_th])))  # unnormalised Boltzmann weights
rho_th = rho_th / np.trace(rho_th)
assert abs(bloch_from_rho(rho_th.astype(complex))[2] - pol) < 1e-15
deficit = pol**2 / 2  # ln2 - S to leading order in the polarisation (nat)
# ln2 - S cannot be evaluated in double precision at r ~ 1e-10, so the expansion
# h((1+r)/2) = ln2 - r^2/2 - r^4/12 - ... is checked at r = 1e-3 instead.
r_chk = 1e-3  # test polarisation (dimensionless)
assert abs((np.log(2) - float(binary_entropy((1 + r_chk) / 2))) / (r_chk**2 / 2) - 1) < 1e-6
# numbers quoted in README Worked example 1 (3 significant figures)
assert abs(omega_L / (2 * np.pi) - 2129) < 0.5  # Larmor frequency (Hz)
assert abs(x_th / 1.74e-10 - 1) < 5e-3 and abs(deficit / 1.5e-20 - 1) < 0.02
n_protons_cm3 = 2 * 1.00 / 18.015 * const.N_A  # protons in 1 cm^3 of water (dimensionless)
assert abs(n_protons_cm3 / 6.7e22 - 1) < 0.01 and abs(n_protons_cm3 * pol / 1.2e13 - 1) < 0.05
print("\n2. Proton spins in the Earth's field (50 uT, 293 K):")
print(f"   Larmor frequency  f = {omega_L / (2 * np.pi):.1f} Hz")
print(f"   hbar*omega/2kT      = {x_th:.3e}")
print(f"   polarisation |r|    = {pol:.3e}")
print(f"   purity - 1/2 = r^2/2 = {pol**2 / 2:.2e}")
print(f"   entropy deficit ln2 - S ~ r^2/2 = {deficit:.2e} nat")
B_mri = 3.0  # clinical MRI field (T)
T_body = 310.0  # body temperature (K)
pol_mri = np.tanh(const.hbar * gamma_p * B_mri / (2 * const.k * T_body))
assert abs(pol_mri / 9.89e-6 - 1) < 1e-3  # Problem 2(c)
print(f"   net aligned protons in 1 cm^3 of water: {n_protons_cm3 * pol:.2e} of {n_protons_cm3:.2e}")
print(f"   for comparison, 3 T and 310 K: |r| = {pol_mri:.3e}")

# %% [markdown]
# ## 3. Partial trace
#
# Checked on a random 3 x 4 mixed state against QuTiP's ptrace.

# %%
dA, dB = 3, 4  # dimensions of subsystems A and B
G = rng.normal(size=(dA * dB, dA * dB)) + 1j * rng.normal(size=(dA * dB, dA * dB))
rho_AB = G @ G.conj().T
rho_AB /= np.trace(rho_AB)  # random full-rank density matrix
q = qutip.Qobj(rho_AB, dims=[[dA, dB], [dA, dB]])
rho_A = partial_trace(rho_AB, dA, dB, "A")
rho_B = partial_trace(rho_AB, dA, dB, "B")
assert np.allclose(rho_A, q.ptrace(0).full(), atol=TOL)
assert np.allclose(rho_B, q.ptrace(1).full(), atol=TOL)
# Defining property: Tr(rho_A M) = Tr(rho_AB (M x 1)) for every M on A
M = rng.normal(size=(dA, dA)) + 1j * rng.normal(size=(dA, dA))
lhs = np.trace(rho_A @ M)
rhs = np.trace(rho_AB @ np.kron(M, np.eye(dB)))
assert abs(lhs - rhs) < TOL
# A local unitary on B leaves rho_A unchanged, README eq. (2.5)
UB = qutip.rand_unitary(dB, seed=7).full()
rho_rot = np.kron(np.eye(dA), UB) @ rho_AB @ np.kron(np.eye(dA), UB).conj().T
assert np.allclose(partial_trace(rho_rot, dA, dB, "A"), rho_A, atol=TOL)
print("\n3. Partial trace agrees with QuTiP; Tr(rho_A M) = Tr(rho_AB M x 1);")
print("   a unitary on B leaves rho_A unchanged.")

# %% [markdown]
# ## 4. Schmidt decomposition by SVD

# %%
# (a) a random pure state of a 4 x 8 system
dA, dB = 4, 8
psi = haar_state(dA * dB)
s, u, v = schmidt(psi, dA, dB)
recon = sum(s[k] * np.kron(u[:, k], v[:, k]) for k in range(len(s)))
assert np.allclose(recon, psi, atol=TOL)  # README eq. (3.2)
assert np.allclose(u.conj().T @ u, np.eye(len(s)), atol=TOL)  # Schmidt vectors of A orthonormal
assert np.allclose(v.conj().T @ v, np.eye(len(s)), atol=TOL)  # Schmidt vectors of B orthonormal
assert abs(np.sum(s**2) - 1) < TOL  # normalisation
rho = np.outer(psi, psi.conj())
eigA = np.sort(np.linalg.eigvalsh(partial_trace(rho, dA, dB, "A")))[::-1]
eigB = np.sort(np.linalg.eigvalsh(partial_trace(rho, dA, dB, "B")))[::-1]
assert np.allclose(eigA, s**2, atol=TOL)  # README eq. (3.3)
assert np.allclose(eigB[:dA], s**2, atol=TOL) and np.allclose(eigB[dA:], 0, atol=TOL)
S_A = entropy(partial_trace(rho, dA, dB, "A"))
S_B = entropy(partial_trace(rho, dA, dB, "B"))
assert abs(S_A - S_B) < 1e-10
print("\n4. Random pure state of 4 x 8:")
print("   Schmidt coefficients s_k   =", np.round(s, 4))
print("   eigenvalues of rho_A       =", np.round(eigA, 4))
print("   first 4 eigenvalues rho_B  =", np.round(eigB[:4], 4))
print(f"   S_A = {S_A:.6f} nat, S_B = {S_B:.6f} nat (equal for a pure state)")

# (b) cos(theta)|00> + sin(theta)|11>: entropy is the binary entropy of cos^2
thetas = np.linspace(0, np.pi / 2, 91)  # mixing angle (rad)
S_theta = np.empty_like(thetas)
for i, th in enumerate(thetas):
    ps = np.array([np.cos(th), 0, 0, np.sin(th)], dtype=complex)  # |00>,|01>,|10>,|11>
    sk, _, _ = schmidt(ps, 2, 2)
    lam = sk**2
    lam = lam[lam > 1e-15]
    S_theta[i] = -np.sum(lam * np.log(lam))
assert np.allclose(S_theta, binary_entropy(np.cos(thetas) ** 2), atol=1e-10)
assert abs(S_theta[45] - np.log(2)) < 1e-12  # Bell state: one ebit

# (c) the state of the 2015 NIST Bell test (Worked example 2)
a_nist = np.array([0.961, 0.276])  # amplitudes of |HH> and |VV> quoted by Shalm et al.
norm_nist = np.sum(a_nist**2)  # the quoted three-figure amplitudes give 0.9997
lam_nist = a_nist**2 / norm_nist  # Schmidt probabilities
S_nist = float(binary_entropy(lam_nist[1]))
C_nist = 2 * np.prod(a_nist) / norm_nist  # concurrence 2 s_1 s_2, README eq. (10.6)
psi_nist = np.array([a_nist[0], 0, 0, a_nist[1]], dtype=complex) / np.sqrt(norm_nist)  # |HH>,|HV>,|VH>,|VV>
s_nist, _, _ = schmidt(psi_nist, 2, 2)  # independent route: SVD of the coefficient matrix
assert np.allclose(s_nist**2, lam_nist, atol=TOL)
assert abs(entropy(partial_trace(np.outer(psi_nist, psi_nist.conj()), 2, 2, "A")) - S_nist) < 1e-10
assert abs(C_nist - 2 * abs(np.linalg.det(psi_nist.reshape(2, 2)))) < TOL  # C = 2|ad - bc|
# values quoted in README Worked example 2
assert abs(lam_nist[1] - 0.0762) < 5e-5 and abs(S_nist - 0.269) < 5e-4
assert abs(S_nist / np.log(2) - 0.389) < 5e-4 and abs(C_nist - 0.531) < 5e-4
assert abs(2 * np.sqrt(1 + C_nist**2) - 2.264) < 5e-4
print("   NIST 2015 state 0.961|HH> + 0.276|VV>:")
print(f"   sum of squares = {norm_nist:.4f}; Schmidt probabilities = {lam_nist.round(4)}")
print(f"   entanglement entropy = {S_nist:.4f} nat = {S_nist / np.log(2):.4f} bit")
print(f"   concurrence 2 s1 s2  = {C_nist:.4f}")
print(f"   max CHSH 2 sqrt(1+C^2) = {2 * np.sqrt(1 + C_nist**2):.4f}")

# (d) a state used in problems: (|00> + |01> + |10>)/sqrt(3)
psi3 = np.array([1, 1, 1, 0], dtype=complex) / np.sqrt(3)
s3, _, _ = schmidt(psi3, 2, 2)
lam_exact = np.array([(3 + np.sqrt(5)) / 6, (3 - np.sqrt(5)) / 6])
assert np.allclose(s3**2, lam_exact, atol=TOL)
assert abs(2 * s3[0] * s3[1] - 2 / 3) < TOL  # concurrence 2 s1 s2 = 2|det c| = 2/3 (Problem 4)
print(f"   (|00>+|01>+|10>)/sqrt3: s_k^2 = {np.round(s3**2, 6)}, "
      f"S = {float(np.sum(binary_entropy(lam_exact[1]))):.6f} nat")

# %% [markdown]
# ## 5. Purification and steering between ensembles
#
# |Psi> = sqrt(0.8)|00> + sqrt(0.2)|11> purifies rho = diag(0.8, 0.2).
# Measuring the purifying qubit R in the Z basis leaves the system in
# ensemble 1; measuring it in the X basis leaves it in ensemble 2.

# %%
Psi = np.array([np.sqrt(0.8), 0, 0, np.sqrt(0.2)], dtype=complex)  # system (x) R
rho_sys = partial_trace(np.outer(Psi, Psi.conj()), 2, 2, "A")
assert np.allclose(rho_sys, rho1, atol=TOL)  # README eq. (3.4)


def steer(Psi, basis_R):
    """Ensemble of the system produced by measuring R in the given basis.

    basis_R: list of 2-vectors |j>. Returns probabilities q_j and Bloch
    vectors of the conditional system states, README eq. (3.5).
    """
    c = Psi.reshape(2, 2)  # c[m, n], n is the index of R
    probs, blochs = [], []
    for b in basis_R:
        phi = c @ b.conj()  # unnormalised system state <j|_R |Psi>
        qj = np.vdot(phi, phi).real
        probs.append(qj)
        blochs.append(bloch_from_rho(np.outer(phi, phi.conj()) / qj))
    return np.array(probs), np.array(blochs)


zbasis = [np.array([1, 0], dtype=complex), np.array([0, 1], dtype=complex)]
xbasis = [np.array([1, 1], dtype=complex) / np.sqrt(2), np.array([1, -1], dtype=complex) / np.sqrt(2)]
qz, rz = steer(Psi, zbasis)
qx, rx = steer(Psi, xbasis)
assert np.allclose(qz, ens1_p, atol=TOL) and np.allclose(rz, ens1_r, atol=TOL)
assert np.allclose(qx, ens2_p, atol=TOL) and np.allclose(rx, ens2_r, atol=TOL)
print("\n5. Measuring the purifying qubit in Z gives ensemble 1, in X gives ensemble 2:")
print("   Z:", qz.round(3), rz.round(3).tolist())
print("   X:", qx.round(3), rx.round(3).tolist())

# %% [markdown]
# ## 6. Page's formula for the mean entanglement entropy of random states
#
# For a Haar-random pure state of an m x n system with m <= n,
# <S_A> = sum_{k=n+1}^{mn} 1/k - (m-1)/(2n)   (Page 1993).

# %%
m_dim, n_dim = 4, 8  # subsystem dimensions, m <= n
n_samples = 4000  # number of random states
S_samples = np.empty(n_samples)
for i in range(n_samples):
    sk = np.linalg.svd(haar_state(m_dim * n_dim).reshape(m_dim, n_dim), compute_uv=False)
    lam = sk**2
    S_samples[i] = -np.sum(lam * np.log(lam))
S_page = sum(1.0 / k for k in range(n_dim + 1, m_dim * n_dim + 1)) - (m_dim - 1) / (2 * n_dim)
S_mean = S_samples.mean()
S_sem = S_samples.std(ddof=1) / np.sqrt(n_samples)  # standard error of the mean (nat)
print("\n6. Mean entanglement entropy of random 4 x 8 states:")
print(f"   sampled  {S_mean:.4f} +/- {S_sem:.4f} nat")
print(f"   Page     {S_page:.4f} nat;   maximum ln 4 = {np.log(4):.4f} nat")
assert abs(S_mean - S_page) < 5 * S_sem  # agreement within sampling error
assert abs(S_page - (np.log(m_dim) - m_dim / (2 * n_dim))) < 0.02  # large-n approximation in README 4.2

# %% [markdown]
# ## Figures

# %%
fig, axs = plt.subplots(1, 2, figsize=(11, 4.6))

ax = axs[0]
circle = plt.Circle((0, 0), 1.0, fill=False, color="k", lw=1.2)
ax.add_patch(circle)
ax.plot([0, 0], [1, -1], "o", color="C0", ms=9, label="ensemble 1: 0.8, 0.2")
ax.plot([0.8, -0.8], [0.6, 0.6], "s", color="C3", ms=9, label="ensemble 2: 0.5, 0.5")
ax.plot([0, 0], [1, -1], "-", color="C0", lw=1, alpha=0.6)
ax.plot([0.8, -0.8], [0.6, 0.6], "-", color="C3", lw=1, alpha=0.6)
ax.plot(0, 0.6, "*", color="k", ms=16, label=r"$\rho$: $\mathbf{r}=(0,0,0.6)$")
ax.annotate(r"$|0\rangle$", (0.05, 1.03))
ax.annotate(r"$|1\rangle$", (0.05, -1.13))
ax.set_xlim(-1.25, 1.25)
ax.set_ylim(-1.25, 1.25)
ax.set_aspect("equal")
ax.set_xlabel(r"$r_x$")
ax.set_ylabel(r"$r_z$")
ax.set_title("x-z section of the Bloch ball")
ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.14), fontsize=8, ncol=3, framealpha=0.9)

ax = axs[1]
rr = np.linspace(0, 1, 201)  # Bloch-vector length (dimensionless)
ax.plot(rr, (1 + rr**2) / 2, label=r"purity $\mathrm{Tr}\,\rho^2=(1+r^2)/2$")
ax.plot(rr, binary_entropy((1 + rr) / 2) / np.log(2), label=r"entropy $S(\rho)$ (bits)")
ax.axvline(0.6, color="k", ls=":", lw=1)
ax.set_xlabel(r"Bloch-vector length $r=|\mathbf{r}|$")
ax.set_ylabel("dimensionless")
ax.set_title("Purity and entropy of a qubit")
ax.legend(fontsize=9)
ax.grid(alpha=0.3)
fig.tight_layout()
fig.savefig(FIG / "bloch_ensembles.png", dpi=150, bbox_inches="tight")
plt.close(fig)

fig, axs = plt.subplots(1, 3, figsize=(14, 4.2))
ax = axs[0]
ax.plot(np.degrees(thetas), S_theta / np.log(2), lw=2)
th_nist = np.degrees(np.arctan2(a_nist[1], a_nist[0]))  # mixing angle of the NIST state (deg)
ax.plot(th_nist, S_nist / np.log(2), "o", color="C3", label="NIST 2015 state")
ax.plot(45, 1, "s", color="k", label="Bell state")
ax.set_xlabel(r"$\theta$ (degrees)")
ax.set_ylabel("entanglement entropy (bits)")
ax.set_title(r"$\cos\theta\,|00\rangle+\sin\theta\,|11\rangle$")
ax.legend(fontsize=9)
ax.grid(alpha=0.3)

ax = axs[1]
ax.bar(np.arange(1, dA + 1) - 0.2, s**2, width=0.4, label=r"$s_k^2$ from SVD")
ax.bar(np.arange(1, dA + 1) + 0.2, eigA, width=0.4, label=r"eigenvalues of $\rho_A$")
ax.set_xticks(np.arange(1, dA + 1))
ax.set_xlabel("Schmidt index $k$")
ax.set_ylabel("probability")
ax.set_title(r"Schmidt spectrum, random $4\times8$ state")
ax.legend(fontsize=9)

ax = axs[2]
ax.hist(S_samples, bins=50, color="C0", alpha=0.8)
ax.axvline(S_page, color="C3", lw=2, label=f"Page: {S_page:.3f}")
ax.axvline(np.log(4), color="k", ls="--", lw=1.5, label=r"$\ln 4$" + f" = {np.log(4):.3f}")
ax.set_xlabel(r"$S_A$ (nats)")
ax.set_ylabel("count")
ax.set_title(r"Random $4\times8$ states and Page's average")
ax.legend(fontsize=9)
fig.tight_layout()
fig.savefig(FIG / "schmidt_entropy.png", dpi=150, bbox_inches="tight")
plt.close(fig)

print("\nAll checks passed. Figures written to", FIG)
