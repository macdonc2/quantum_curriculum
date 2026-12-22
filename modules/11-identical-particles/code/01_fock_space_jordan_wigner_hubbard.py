"""Module 11, script 01: second-quantised operators as matrices, Jordan-Wigner, and the Hubbard dimer.

What the script does
--------------------
1. Builds fermion annihilation operators c_j for M modes as 2^M x 2^M matrices with the
   Jordan-Wigner construction  c_j = Z_1 ... Z_{j-1} (X_j + i Y_j)/2   (README eq. 3.14)
   and checks the canonical anticommutation relations (README eq. 3.5).
2. Builds truncated boson operators and checks [a, a^dagger] = 1 below the cut-off
   (README eq. 3.3).
3. Checks that c^dagger_{phi_1} ... c^dagger_{phi_N} |0> has Slater-determinant amplitudes
   (README eq. 1.6) and that the boson analogue has permanent amplitudes (README eq. 1.7).
4. Checks the second-quantised one- and two-body operators (README eqs. 3.9, 3.11):
   the N-particle spectrum of a one-body operator is a sum of single-particle energies;
   the interaction energy of a determinant is (1/2) sum (direct - exchange) (README eq. 4.1);
   and the density-density correlations of a determinant obey Wick's theorem (README eq. 8.6).
5. Checks the Jordan-Wigner image of the hopping chain against an independent construction
   from Pauli matrices (README eq. 3.15).
6. Diagonalises the two-site Hubbard model (README eq. 7.1) and compares all six
   two-electron levels, the double occupancy and the singlet-triplet gap with the
   closed forms (README eqs. 7.2-7.4), the strong-coupling series of the gap term by term,
   and the energy of single determinants (restricted and symmetry-broken Hartree-Fock,
   README section 7 and Problem 6) evaluated with the same matrices.

Units: the Hubbard part is in units of the hopping amplitude t; everything else is dimensionless.

Expect: every assertion passes; figure figures/hubbard_dimer.png with two panels.
"""
# %%
from functools import reduce
from itertools import combinations, permutations
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)

rng = np.random.default_rng(11)  # seeded generator: the script is deterministic

# %% [markdown]
# ## 1. Fermion operators from the Jordan-Wigner construction
#
# One mode has the basis (|0>, |1>) = (empty, occupied).  With the qubit convention of
# the notation page, Z|0> = +|0>, so Z = (-1)^n and n = (1 - Z)/2.

# %%
I2 = np.eye(2)  # single-mode identity (dimensionless)
X = np.array([[0.0, 1.0], [1.0, 0.0]])  # Pauli X
Y = np.array([[0.0, -1.0j], [1.0j, 0.0]])  # Pauli Y
Z = np.array([[1.0, 0.0], [0.0, -1.0]])  # Pauli Z = (-1)^n
LOWER = (X + 1j * Y) / 2  # |0><1|: removes the particle from one mode


def kron_all(mats):
    """Tensor product of a list of single-mode matrices, first mode leftmost."""
    return reduce(np.kron, mats)


def fermion_ops(M):
    """Return [c_0, ..., c_{M-1}] as dense 2^M x 2^M matrices (dimensionless)."""
    return [kron_all([Z] * j + [LOWER] + [I2] * (M - j - 1)) for j in range(M)]


def anticomm(A, B):
    return A @ B + B @ A


def comm(A, B):
    return A @ B - B @ A


M = 4  # number of fermion modes
c = fermion_ops(M)
cd = [op.conj().T for op in c]
dim = 2**M  # dimension of the fermion Fock space
worst = 0.0  # largest violation of the anticommutation relations found
for i in range(M):
    for j in range(M):
        worst = max(worst, np.abs(anticomm(c[i], cd[j]) - (i == j) * np.eye(dim)).max())
        worst = max(worst, np.abs(anticomm(c[i], c[j])).max())
print(f"1. fermions, M = {M}: max violation of {{c_i, c_j^dag}} = delta_ij and {{c_i, c_j}} = 0: {worst:.1e}")
assert worst < 1e-14

# number operators have eigenvalues 0 and 1 only; the vacuum is annihilated by every c_j
nop = [cd[j] @ c[j] for j in range(M)]
assert all(np.allclose(n @ n, n) for n in nop)
vac = np.zeros(dim)
vac[0] = 1.0  # |0000>: with first mode leftmost, index 0 is the all-empty state
assert all(np.allclose(op @ vac, 0) for op in c)
# Pauli exclusion as an operator identity
assert all(np.allclose(op @ op, 0) for op in cd)
print("   (c_j^dag)^2 = 0 for every mode: Pauli exclusion is an operator identity")

# %% [markdown]
# ## 2. Truncated boson operators
#
# A boson mode has an infinite ladder.  Truncating at n_max gives matrices for which
# [a, a^dagger] = 1 holds on every state below the cut-off and fails only in the top state.

# %%
NMAX = 6  # largest boson occupation kept per mode
a1 = np.diag(np.sqrt(np.arange(1, NMAX + 1)), k=1)  # single-mode annihilation operator
Ib = np.eye(NMAX + 1)
a = np.kron(a1, Ib)  # mode a of a two-mode system
b = np.kron(Ib, a1)  # mode b
ccr = comm(a1, a1.conj().T)
print("2. bosons: diagonal of [a, a^dag] in the truncated space:", np.round(np.diag(ccr), 12))
assert np.allclose(np.diag(ccr)[:-1], 1.0) and np.isclose(np.diag(ccr)[-1], -NMAX)
assert np.allclose(comm(a, b.conj().T), 0) and np.allclose(comm(a, b), 0)
print("   = 1 below the cut-off, -n_max in the top state (the trace of a commutator must vanish)")

# %% [markdown]
# ## 3. Slater determinants and permanents
#
# N fermions in orthonormal orbitals phi_a = sum_i U[i, a] |i>.  The amplitude of
# c^dag_{phi_1} ... c^dag_{phi_N} |0> on the ordered basis state c^dag_{i_1} ... c^dag_{i_N} |0>
# (i_1 < ... < i_N) must be the N x N determinant of the rows i_1..i_N of U.

# %%
M, N = 6, 3  # modes and particles
c = fermion_ops(M)
cd = [op.conj().T for op in c]
dim = 2**M
vac = np.zeros(dim, dtype=complex)
vac[0] = 1.0
Q, _ = np.linalg.qr(rng.normal(size=(M, M)) + 1j * rng.normal(size=(M, M)))
U = Q[:, :N]  # N orthonormal orbitals as columns
cd_phi = [sum(U[i, k] * cd[i] for i in range(M)) for k in range(N)]
state = reduce(lambda v, op: op @ v, reversed(cd_phi), vac)  # c^dag_1 c^dag_2 c^dag_3 |0>
assert np.isclose(np.vdot(state, state).real, 1.0)
worst = 0.0
for occ in combinations(range(M), N):
    basis = reduce(lambda v, op: op @ v, [cd[i] for i in reversed(occ)], vac)
    worst = max(worst, abs(np.vdot(basis, state) - np.linalg.det(U[list(occ), :])))
print(f"3. Slater determinant: max |amplitude - det| over {len(list(combinations(range(M), N)))} configurations: {worst:.1e}")
assert worst < 1e-13


def permanent(A):
    """Permanent of a small square matrix by direct summation over permutations."""
    n = A.shape[0]
    return sum(np.prod([A[i, p[i]] for i in range(n)]) for p in permutations(range(n)))


# bosons: two particles in two orthonormal orbitals over three modes, occupations up to 2
nb = 2  # boson cut-off; exact for N = 2 particles
ab1 = np.diag(np.sqrt(np.arange(1, nb + 1)), k=1)
Ib = np.eye(nb + 1)
Mb = 3  # boson modes
amode = [kron_all([Ib] * j + [ab1] + [Ib] * (Mb - j - 1)) for j in range(Mb)]
admode = [op.conj().T for op in amode]
vacb = np.zeros((nb + 1) ** Mb, dtype=complex)
vacb[0] = 1.0
Qb, _ = np.linalg.qr(rng.normal(size=(Mb, Mb)) + 1j * rng.normal(size=(Mb, Mb)))
Ub = Qb[:, :2]
ad_phi = [sum(Ub[i, k] * admode[i] for i in range(Mb)) for k in range(2)]
stateb = ad_phi[0] @ ad_phi[1] @ vacb
worst = 0.0
for i in range(Mb):
    for j in range(i, Mb):
        nvec = np.zeros(Mb, dtype=int)
        nvec[i] += 1
        nvec[j] += 1
        idx = int(sum(nvec[k] * (nb + 1) ** (Mb - 1 - k) for k in range(Mb)))
        norm = np.sqrt(np.prod([1, 1, 2][nvec.max()]))  # sqrt(prod n_k!)
        worst = max(worst, abs(stateb[idx] - permanent(Ub[[i, j], :]) / norm))
print(f"   boson permanent: max |amplitude - perm/sqrt(prod n!)|: {worst:.1e}")
assert worst < 1e-13

# %% [markdown]
# ## 4. One- and two-body operators, and Wick's theorem for a determinant

# %%
h = rng.normal(size=(M, M)) + 1j * rng.normal(size=(M, M))
h = (h + h.conj().T) / 2  # random Hermitian one-body matrix (arbitrary energy units)
Hone = sum(h[i, j] * cd[i] @ c[j] for i in range(M) for j in range(M))
Ntot = sum(cd[i] @ c[i] for i in range(M))
assert np.allclose(comm(Hone, Ntot), 0)  # particle number is conserved
eps, W = np.linalg.eigh(h)  # single-particle energies and orbitals
nvals = np.rint(np.diag(Ntot).real).astype(int)
for Np in (1, 2, 3):
    sector = np.where(nvals == Np)[0]
    got = np.linalg.eigvalsh(Hone[np.ix_(sector, sector)])
    want = np.sort([sum(eps[list(s)]) for s in combinations(range(M), Np)])
    assert np.allclose(got, want)
print("4. one-body operator: N-particle levels are sums of N distinct single-particle energies (N = 1, 2, 3)")

# commutator algebra of the bilinears: [c_i^dag c_j, c_k^dag c_l] = delta_jk c_i^dag c_l - delta_il c_k^dag c_j
i_, j_, k_, l_ = 0, 2, 2, 4
lhs = comm(cd[i_] @ c[j_], cd[k_] @ c[l_])
rhs = (j_ == k_) * cd[i_] @ c[l_] - (i_ == l_) * cd[k_] @ c[j_]
assert np.allclose(lhs, rhs)

# two-body operator V = (1/2) sum v[i,j,k,l] c_i^dag c_j^dag c_l c_k with v[i,j,k,l] = <ij|v|kl>
g = rng.normal(size=(M, M, M, M)) + 1j * rng.normal(size=(M, M, M, M))
v = g + g.transpose(1, 0, 3, 2)  # symmetry under exchange of the two particles
v = v + v.transpose(2, 3, 0, 1).conj()  # Hermiticity
Vtwo = sum(
    0.5 * v[i, j, k, l] * cd[i] @ cd[j] @ c[l] @ c[k]
    for i in range(M)
    for j in range(M)
    for k in range(M)
    for l in range(M)
)
assert np.allclose(Vtwo, Vtwo.conj().T)
# determinant built from the N lowest orbitals of h
occ_orb = W[:, :N]
cd_occ = [sum(occ_orb[i, k] * cd[i] for i in range(M)) for k in range(N)]
det = reduce(lambda vec, op: op @ vec, reversed(cd_occ), vac)
E_int = np.vdot(det, Vtwo @ det).real
vmo = np.einsum("ia,jb,ijkl,kc,ld->abcd", occ_orb.conj(), occ_orb.conj(), v, occ_orb, occ_orb)
direct = sum(vmo[p, q, p, q] for p in range(N) for q in range(N)).real
exchange = sum(vmo[p, q, q, p] for p in range(N) for q in range(N)).real
print(f"   <V> in a determinant: {E_int:+.10f};  (1/2) sum (direct - exchange): {0.5 * (direct - exchange):+.10f}")
assert np.isclose(E_int, 0.5 * (direct - exchange))

# Wick: <n_i n_j> - <n_i><n_j> = -|<c_i^dag c_j>|^2 for i != j in any determinant
G = np.array([[np.vdot(det, cd[i] @ c[j] @ det) for j in range(M)] for i in range(M)])
worst = 0.0
for i in range(M):
    for j in range(M):
        if i != j:
            nn = np.vdot(det, cd[i] @ c[i] @ cd[j] @ c[j] @ det).real
            worst = max(worst, abs(nn - (G[i, i].real * G[j, j].real - abs(G[i, j]) ** 2)))
print(f"   Wick's theorem for the density correlations of a determinant: max error {worst:.1e}")
assert worst < 1e-13

# %% [markdown]
# ## 5. Jordan-Wigner image of a hopping chain
#
# For an open chain,  -t sum_j (c_j^dag c_{j+1} + h.c.)  must equal
# -(t/2) sum_j (X_j X_{j+1} + Y_j Y_{j+1}),  with no string left over.  A hop between
# sites j and j+2 keeps one Z:  c_j^dag c_{j+2} + h.c. = (X_j Z_{j+1} X_{j+2} + Y_j Z_{j+1} Y_{j+2})/2.

# %%
def pauli_at(P, j, M):
    return kron_all([I2] * j + [P] + [I2] * (M - j - 1))


Hhop = -sum(cd[j] @ c[j + 1] + cd[j + 1] @ c[j] for j in range(M - 1))
Hxy = -0.5 * sum(pauli_at(X, j, M) @ pauli_at(X, j + 1, M) + pauli_at(Y, j, M) @ pauli_at(Y, j + 1, M) for j in range(M - 1))
assert np.allclose(Hhop, Hxy)
hop2 = cd[0] @ c[2] + cd[2] @ c[0]
xzx = 0.5 * (pauli_at(X, 0, M) @ pauli_at(Z, 1, M) @ pauli_at(X, 2, M) + pauli_at(Y, 0, M) @ pauli_at(Z, 1, M) @ pauli_at(Y, 2, M))
assert np.allclose(hop2, xzx)
# ground-state energy of the XY chain from free fermions: fill the negative levels -2 cos(k pi/(M+1))
levels = -2 * np.cos(np.arange(1, M + 1) * np.pi / (M + 1))
E0_xy = np.linalg.eigvalsh(Hxy)[0]
print(f"5. XY chain, M = {M}: ground energy {E0_xy:.10f}; free-fermion sum {levels[levels < 0].sum():.10f}")
assert np.isclose(E0_xy, levels[levels < 0].sum())

# %% [markdown]
# ## 6. The Hubbard dimer
#
# Modes in the order (1 up, 1 down, 2 up, 2 down).  Energies in units of t.

# %%
def hubbard_dimer(t, U):
    """Full 16 x 16 Hamiltonian of the two-site Hubbard model, and its fermion operators."""
    ops = fermion_ops(4)
    dag = [op.conj().T for op in ops]
    n = [dag[k] @ ops[k] for k in range(4)]
    H = -t * (dag[0] @ ops[2] + dag[2] @ ops[0] + dag[1] @ ops[3] + dag[3] @ ops[1]) + U * (n[0] @ n[1] + n[2] @ n[3])
    return H, ops, dag, n


t = 1.0  # hopping amplitude (the unit of energy)
Us = np.linspace(0.0, 12.0, 121)  # on-site repulsion U/t
spectra = np.zeros((len(Us), 6))  # the six two-electron levels, in units of t
docc = np.zeros(len(Us))  # ground-state double occupancy <n_up n_down> on one site
gap = np.zeros(len(Us))  # singlet-triplet gap, in units of t
for m, U_ in enumerate(Us):
    H, ops, dag, n = hubbard_dimer(t, U_)
    Nop = sum(n)
    sec = np.where(np.rint(np.diag(Nop).real) == 2)[0]
    E, V = np.linalg.eigh(H[np.ix_(sec, sec)])
    spectra[m] = E
    root = np.sqrt(U_**2 + 16 * t**2)
    exact = np.sort([(U_ - root) / 2, 0.0, 0.0, 0.0, U_, (U_ + root) / 2])
    assert np.allclose(E, exact, atol=1e-12)
    gs = np.zeros(16, dtype=complex)
    gs[sec] = V[:, 0]
    docc[m] = np.vdot(gs, n[0] @ n[1] @ gs).real
    assert np.isclose(docc[m], 0.25 * (1 - U_ / root))
    gap[m] = 0.0 - E[0]
    # total spin of the ground state: S^2 = 0
    Sp = dag[0] @ ops[1] + dag[2] @ ops[3]  # S^+ = sum_i c_i,up^dag c_i,down
    Sz = 0.5 * (n[0] - n[1] + n[2] - n[3])
    S2 = Sp @ Sp.conj().T + Sz @ Sz - Sz
    assert abs(np.vdot(gs, S2 @ gs)) < 1e-12
print("6. Hubbard dimer: all six N = 2 levels, the double occupancy and S = 0 agree with the closed forms for 121 values of U/t")
U_big = 12.0
print(f"   U/t = {U_big:.0f}: singlet-triplet gap {gap[-1]:.5f} t;  4t^2/U = {4 / U_big:.5f} t;  4t^2/U - 16t^4/U^3 = {4 / U_big - 16 / U_big**3:.5f} t")
# strong-coupling series of (7.4): 4/U - 16/U^3 + 128/U^5 - 1280/U^7 + ... (units of t).
# Each truncation must be wrong by less than twice the first term it omits.
assert abs(gap[-1] - 4 / U_big) < 2 * 16 / U_big**3
assert abs(gap[-1] - (4 / U_big - 16 / U_big**3)) < 2 * 128 / U_big**5
assert abs(gap[-1] - (4 / U_big - 16 / U_big**3 + 128 / U_big**5)) < 2 * 1280 / U_big**7

# half-filled dimer in Hartree-Fock (restricted): both electrons in the bonding orbital
E_rhf = -2 * t + Us / 2  # energy of the bonding-orbital determinant, units of t
E_exact = spectra[:, 0]
print(f"   U/t = 4: exact {E_exact[40]:+.4f} t, restricted Hartree-Fock {E_rhf[40]:+.4f} t, correlation energy {E_exact[40] - E_rhf[40]:+.4f} t")


def dimer_determinant_energy(alpha_mix, U_):
    """<H> (units of t) in the determinant with the up electron in cos(a)|1> + sin(a)|2> and the
    down electron in sin(a)|1> + cos(a)|2>, evaluated with the 16 x 16 matrices.
    a = pi/4 is restricted Hartree-Fock (both electrons in the bonding orbital)."""
    H, ops, dag, n = hubbard_dimer(t, U_)
    vac4 = np.zeros(16)
    vac4[0] = 1.0  # empty dimer
    up = np.cos(alpha_mix) * dag[0] + np.sin(alpha_mix) * dag[2]  # creates the up-spin orbital
    down = np.sin(alpha_mix) * dag[1] + np.cos(alpha_mix) * dag[3]  # creates the down-spin orbital
    det2 = up @ down @ vac4
    return np.vdot(det2, H @ det2).real / np.vdot(det2, det2).real


# single-determinant energy E(s) = -2 t s + U s^2 / 2 with s = sin(2 alpha) (Problem 6);
# s = 1 is the restricted Hartree-Fock line -2t + U/2 drawn in the figure
for U_ in (0.0, 1.0, 4.0, 12.0):
    for alpha_mix in (np.pi / 4, 0.6, 0.3, 0.0):
        s_mix = np.sin(2 * alpha_mix)
        assert abs(dimer_determinant_energy(alpha_mix, U_) - (-2 * t * s_mix + 0.5 * U_ * s_mix**2)) < 1e-12
    assert abs(dimer_determinant_energy(np.pi / 4, U_) - (-2 * t + U_ / 2)) < 1e-12
# unrestricted Hartree-Fock: minimise over alpha on a fine grid; closed form -2t^2/U for U > 2t
alphas = np.linspace(0.0, np.pi / 4, 20001)  # orbital mixing angle (rad)
for U_ in (1.0, 4.0, 12.0):
    E_uhf_num = (-2 * t * np.sin(2 * alphas) + 0.5 * U_ * np.sin(2 * alphas) ** 2).min()
    E_uhf = -2 * t + U_ / 2 if U_ <= 2 * t else -2 * t**2 / U_
    assert abs(E_uhf_num - E_uhf) < 1e-7
    assert E_uhf >= 0.5 * (U_ - np.sqrt(U_**2 + 16 * t**2)) - 1e-12  # variational bound
print("   single determinants: matrix <H> = -2ts + Us^2/2 (s = sin 2 alpha); RHF = -2t + U/2; UHF = -2t^2/U for U > 2t")
E_uhf_4 = -2 * t**2 / 4.0  # unrestricted Hartree-Fock energy at U = 4t (units of t)
print(f"   U/t = 4: unrestricted Hartree-Fock {E_uhf_4:+.4f} t, which is {E_uhf_4 / E_exact[40] * 100:.0f} % of the exact ground-state energy")

# %%
fig, ax = plt.subplots(1, 2, figsize=(10.5, 4.0))
labels = ["singlet (ground)", "triplet (x3)", None, None, "ionic singlet, odd", "ionic singlet, even"]
colors = ["C0", "C3", "C3", "C3", "C2", "C1"]
for kk in range(6):
    ax[0].plot(Us, spectra[:, kk], color=colors[kk], label=labels[kk])
ax[0].plot(Us, E_rhf, "k--", lw=1, label="restricted Hartree-Fock")
ax[0].set_xlabel("$U/t$")
ax[0].set_ylabel("energy / $t$")
ax[0].set_title("Two electrons on two sites")
ax[0].legend(fontsize=8)
ax[1].plot(Us, gap, label="singlet-triplet gap / $t$")
ax[1].plot(Us[10:], 4 / Us[10:], "k:", label="$4t^2/U$ (superexchange)")
ax[1].plot(Us, docc, label=r"double occupancy $\langle n_\uparrow n_\downarrow\rangle$")
ax[1].axhline(0.25, color="gray", lw=0.6)
ax[1].text(8.3, 0.27, "uncorrelated value 1/4", fontsize=8, color="gray")
ax[1].set_ylim(0, 2.1)
ax[1].set_xlabel("$U/t$")
ax[1].set_ylabel("gap / $t$;  double occupancy (dimensionless)")
ax[1].set_title("From molecular orbital to Heitler-London")
ax[1].legend(fontsize=8)
fig.tight_layout()
fig.savefig(FIG / "hubbard_dimer.png", dpi=150, bbox_inches="tight")
print("figure written:", FIG / "hubbard_dimer.png")
