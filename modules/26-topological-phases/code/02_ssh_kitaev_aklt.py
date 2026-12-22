# %% [markdown]
# # Module 26, script 02: one-dimensional topology — SSH chain, Kitaev chain, AKLT chain
#
# Three end-state phenomena in one dimension: a fermion zero mode protected by chiral
# symmetry, a Majorana zero mode protected by fermion parity, and a spin-1/2 at the
# end of a spin-1 chain protected by (for example) spin-rotation symmetry.

# %%
"""End states of one-dimensional topological phases, checked against analytic results.

What it computes
----------------
1. SSH chain, README eqs. (3.1)-(3.4). Winding number of d(k) = (v + w cos k, w sin k)
   for v < w (W = 1) and v > w (W = 0). Open chain of N cells: two states inside the
   gap for v < w, whose energy splitting falls as (v/w)^N (eq. 3.4), and whose
   amplitude on the A sublattice decays as (-v/w)^n (eq. 3.3). Disorder in the
   hoppings (which respects chiral symmetry) leaves them at zero energy; on-site
   disorder (which breaks it) moves them.
2. Kitaev chain, README eqs. (9.1)-(9.4). The bulk BdG spectrum against
   E(k) = +/- sqrt((2t cos k + mu)^2 + 4 Delta^2 sin^2 k); the winding number of the
   BdG vector (1 for |mu| < 2t); exact zero modes at the sweet spot mu = 0, Delta = t;
   and the splitting of the two end Majoranas, which falls as |x_max|^N with x_max the
   larger root of (t + Delta) x^2 + mu x + (t - Delta) = 0 (eq. 9.4).
3. AKLT chain, README eqs. (10.1)-(10.2). Exact diagonalisation of an open chain of
   L spin-1 sites: ground energy -(2/3)(L-1) and four-fold degeneracy (two free
   spin-1/2 ends). From the exact matrix-product state: spin correlation
   (4/3)(-1/3)^r and string order -4/9.

Units: energies in units of the largest hopping (dimensionless); lengths in lattice sites.

What to expect
--------------
All assertions pass in a few seconds; figures/ssh_kitaev_aklt.png has six panels.
"""
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)
rng = np.random.default_rng(26)


def winding(dx, dy):
    """Number of times the closed curve (dx(k), dy(k)), k: -pi -> pi, winds around 0."""
    ang = np.unwrap(np.arctan2(dy, dx))
    return (ang[-1] - ang[0]) / (2 * np.pi)


# %% [markdown]
# ## 1. SSH chain

# %%
def ssh_open(N, v, w, onsite=None):
    """Open SSH chain of N cells, sites ordered A1 B1 A2 B2 ... (eq. 3.1).
    v, w: scalars or arrays of length N and N-1 (intra-cell and inter-cell hoppings)."""
    v = np.broadcast_to(v, (N,))
    w = np.broadcast_to(w, (N - 1,))
    H = np.zeros((2 * N, 2 * N))
    for n in range(N):
        H[2 * n, 2 * n + 1] = H[2 * n + 1, 2 * n] = v[n]
    for n in range(N - 1):
        H[2 * n + 1, 2 * n + 2] = H[2 * n + 2, 2 * n + 1] = w[n]
    if onsite is not None:
        H += np.diag(onsite)
    return H


k = np.linspace(-np.pi, np.pi, 2001)
for v, w, W_expect in ((0.5, 1.0, 1), (1.0, 0.5, 0)):
    W = winding(v + w * np.cos(k), w * np.sin(k))
    print(f"SSH v = {v}, w = {w}: winding number W = {W:+.6f} (expect {W_expect})")
    assert abs(W - W_expect) < 1e-9

v0, w0 = 0.5, 1.0
N_list = np.arange(4, 25)
E_split_ssh = []
for N in N_list:
    E = np.linalg.eigvalsh(ssh_open(N, v0, w0))
    E_split_ssh.append(2 * np.min(np.abs(E)))
E_split_ssh = np.array(E_split_ssh)
slope_ssh = np.polyfit(N_list[5:], np.log(E_split_ssh[5:]), 1)[0]
print(f"SSH splitting: d ln(dE)/dN = {slope_ssh:.6f}, analytic ln(v/w) = {np.log(v0 / w0):.6f}")
assert abs(slope_ssh - np.log(v0 / w0)) < 1e-3
# leading asymptotic form (eq. 3.4): dE ~ 2 w (1 - (v/w)^2) (v/w)^N
pred = 2 * w0 * (1 - (v0 / w0) ** 2) * (v0 / w0) ** N_list
print(f"  ratio numerical/asymptotic at N = {N_list[-1]}: {E_split_ssh[-1] / pred[-1]:.6f}")
assert abs(E_split_ssh[-1] / pred[-1] - 1) < 1e-3

# edge-state profile: zero mode on the A sublattice decays as (-v/w)^n (eq. 3.3)
N_prof = 20
E, V = np.linalg.eigh(ssh_open(N_prof, v0, w0))
i0 = np.argsort(np.abs(E))[:2]
psiL = (V[:, i0[0]] + V[:, i0[1]]) / np.sqrt(2)  # combination living on the left end
if np.abs(psiL[: N_prof]).sum() < np.abs(psiL[N_prof:]).sum():
    psiL = (V[:, i0[0]] - V[:, i0[1]]) / np.sqrt(2)
amp_A = psiL[0::2]
ratios = amp_A[1:6] / amp_A[:5]
print(f"SSH zero-mode A-sublattice ratios psi_(n+1)/psi_n = {np.round(ratios, 6)}, expect {-v0 / w0}")
assert np.allclose(ratios, -v0 / w0, atol=1e-6)
print(f"  weight on B sublattice of the left-end state: {np.sum(np.abs(psiL[1::2][: N_prof // 2]) ** 2):.2e} (expect ~0)")

# chiral-symmetric versus chiral-breaking disorder
N_dis = 40
v_dis = 0.5 + 0.2 * (2 * rng.random(N_dis) - 1)
w_dis = 1.0 + 0.2 * (2 * rng.random(N_dis - 1) - 1)
E_bond = np.sort(np.abs(np.linalg.eigvalsh(ssh_open(N_dis, v_dis, w_dis))))[:2]
eps = 0.2 * (2 * rng.random(2 * N_dis) - 1)
E_site = np.sort(np.abs(np.linalg.eigvalsh(ssh_open(N_dis, v_dis, w_dis, onsite=eps))))[:2]
print(f"SSH, random hoppings (chiral symmetric): end-state |E| = {E_bond}")
print(f"SSH, plus random on-site energies (chiral broken): end-state |E| = {E_site}")
assert np.all(E_bond < 1e-9) and np.all(E_site > 1e-3)

v_scan = np.linspace(0, 2, 201)
spec_ssh = np.array([np.linalg.eigvalsh(ssh_open(20, vv, 1.0)) for vv in v_scan])

# %% [markdown]
# ## 2. Kitaev chain

# %%
def kitaev_bdg(N, mu, t, Delta, periodic=False):
    """BdG matrix of the Kitaev chain (eq. 9.1) in the basis (c_1..c_N, c_1^dag..c_N^dag),
    H = (1/2) Psi^dag H_BdG Psi + const. Open chain unless periodic=True (a ring)."""
    shift = np.eye(N, k=1)  # bond j -> j+1
    if periodic:
        shift[N - 1, 0] = 1.0
    h = -mu * np.eye(N) - t * (shift + shift.T)
    D = Delta * (shift.T - shift)  # antisymmetric pairing block: Delta (c_{j+1}^dag c_j^dag + h.c.)
    return np.block([[h, D], [-D.conj(), -h.conj()]])


t, Delta = 1.0, 0.5
# bulk spectrum: a ring of N sites versus eq. (9.3)
Nring = 64
Hring = kitaev_bdg(Nring, 0.7, t, Delta, periodic=True)
E_num = np.sort(np.linalg.eigvalsh(Hring))
kk = 2 * np.pi * np.arange(Nring) / Nring
E_ana = np.sqrt((2 * t * np.cos(kk) + 0.7) ** 2 + 4 * Delta ** 2 * np.sin(kk) ** 2)
E_ana = np.sort(np.concatenate([E_ana, -E_ana]))
print(f"Kitaev ring: max |E_num - E_analytic| = {np.max(np.abs(E_num - E_ana)):.2e}")
assert np.max(np.abs(E_num - E_ana)) < 1e-10

for mu, W_expect in ((0.5, 1), (1.5, 1), (2.5, 0), (-2.5, 0)):
    W = winding(-2 * t * np.cos(k) - mu, 2 * Delta * np.sin(k))
    print(f"Kitaev mu = {mu:+.1f}: BdG winding number |W| = {abs(W):.6f} (expect {W_expect})")
    assert abs(abs(W) - W_expect) < 1e-9

E_sweet = np.sort(np.abs(np.linalg.eigvalsh(kitaev_bdg(12, 0.0, 1.0, 1.0))))
print(f"Kitaev sweet spot mu=0, Delta=t, N=12: two lowest |E| = {E_sweet[:2]}, next = {E_sweet[2]:.6f} (expect 0, 0, 2t)")
assert E_sweet[1] < 1e-12 and abs(E_sweet[2] - 2.0) < 1e-12

mu_k = 1.8  # real roots, so the splitting decays without oscillation
roots = np.roots([t + Delta, mu_k, t - Delta])
x_max = np.max(np.abs(roots))
NK = np.arange(10, 41, 2)
split_k = np.array([2 * np.min(np.abs(np.linalg.eigvalsh(kitaev_bdg(N, mu_k, t, Delta)))) for N in NK])
slope_k = np.polyfit(NK[4:], np.log(split_k[4:]), 1)[0]
print(f"Kitaev splitting at mu = {mu_k}: d ln(dE)/dN = {slope_k:.5f}, analytic ln|x_max| = {np.log(x_max):.5f}")
assert abs(slope_k - np.log(x_max)) < 2e-3

mu_scan = np.linspace(-3, 3, 241)
spec_k = np.array([np.linalg.eigvalsh(kitaev_bdg(30, m, t, Delta)) for m in mu_scan])

# Majorana wavefunctions: zero mode at mu = 1.0, written in the Majorana basis
NM = 40
Ek, Vk = np.linalg.eigh(kitaev_bdg(NM, 1.0, t, Delta))
iz = np.argsort(np.abs(Ek))[0]
u, vv = Vk[:NM, iz], Vk[NM:, iz]
# the quasiparticle is sum_j (u_j c_j + v_j c_j^dag); with c = (gA + i gB)/2 its Majorana weights are
gA = np.abs(u + vv) ** 2  # weight on gamma_A
gB = np.abs(u - vv) ** 2  # weight on gamma_B
gA, gB = gA / (gA + gB).sum(), gB / (gA + gB).sum()
print(f"Kitaev zero mode at mu = 1: gamma_A weight in left half = {gA[:NM // 2].sum():.4f}, "
      f"gamma_B weight in right half = {gB[NM // 2:].sum():.4f}")
assert (gA[:NM // 2].sum() > 0.49 and gB[NM // 2:].sum() > 0.49) or (gB[:NM // 2].sum() > 0.49 and gA[NM // 2:].sum() > 0.49)

# %% [markdown]
# ## 3. AKLT chain

# %%
s2 = np.sqrt(2)
Sp1 = np.array([[0, s2, 0], [0, 0, s2], [0, 0, 0]])  # S^+ for spin 1, basis (m = +1, 0, -1)
Sz1 = np.diag([1.0, 0.0, -1.0])
Sm1 = Sp1.T


def aklt_open(L):
    """Sparse AKLT Hamiltonian, eq. (10.1): sum_i [S_i.S_{i+1} + (1/3)(S_i.S_{i+1})^2]."""
    SdotS = np.kron(Sz1, Sz1) + 0.5 * (np.kron(Sp1, Sm1) + np.kron(Sm1, Sp1))
    hb = sp.csr_matrix(SdotS + SdotS @ SdotS / 3)
    H = sp.csr_matrix((3 ** L, 3 ** L))
    for i in range(L - 1):
        H = H + sp.kron(sp.kron(sp.identity(3 ** i), hb), sp.identity(3 ** (L - i - 2)), format="csr")
    return H


L = 8
H_aklt = aklt_open(L)
evals = np.sort(spla.eigsh(H_aklt, k=8, which="SA", tol=1e-12)[0])
print(f"AKLT open chain L = {L}: lowest energies {np.round(evals[:6], 8)}")
print(f"  expected ground energy -(2/3)(L-1) = {-2 / 3 * (L - 1):.8f}, four-fold degenerate")
assert np.allclose(evals[:4], -2 / 3 * (L - 1), atol=1e-8)
assert evals[4] - evals[3] > 0.1
gap_open = evals[4] - evals[0]

# exact MPS of the AKLT state (eq. 10.2)
Ap = np.sqrt(2 / 3) * np.array([[0, 1], [0, 0]])
A0 = -np.sqrt(1 / 3) * np.diag([1.0, -1.0])
Am = -np.sqrt(2 / 3) * np.array([[0, 0], [1, 0]])
A = {1: Ap, 0: A0, -1: Am}
assert np.allclose(sum(a.conj().T @ a for a in A.values()), np.eye(2))  # left-normalised
assert np.allclose(sum(a @ a.conj().T for a in A.values()), np.eye(2))  # and right-normalised


def transfer(weight):
    """Transfer matrix sum_m weight(m) A^m (x) conj(A^m) for an operator diagonal in m."""
    return sum(weight(m) * np.kron(A[m], A[m].conj()) for m in A)


E1 = transfer(lambda m: 1.0)
Ez = transfer(lambda m: m)
Es = transfer(lambda m: (-1.0) ** abs(m))  # exp(i pi S^z) is -1 for m = +-1, +1 for m = 0
lvec = rvec = np.eye(2).reshape(-1)
norm = lvec @ rvec
r_vals = np.arange(1, 9)
corr = np.array([lvec @ Ez @ np.linalg.matrix_power(E1, r - 1) @ Ez @ rvec / norm for r in r_vals])
string = np.array([lvec @ Ez @ np.linalg.matrix_power(Es, r - 1) @ Ez @ rvec / norm for r in r_vals])
corr_exact = 4 / 3 * (-1 / 3) ** r_vals
print(f"AKLT <Sz_0 Sz_r>, r = 1..4: {np.round(corr[:4], 8)}; exact (4/3)(-1/3)^r = {np.round(corr_exact[:4], 8)}")
print(f"AKLT string order, r = 1..4: {np.round(string[:4], 8)}; exact -4/9 = {-4 / 9:.8f}")
assert np.allclose(corr, corr_exact, atol=1e-12) and np.allclose(string, -4 / 9, atol=1e-12)
xi = -1 / np.log(np.sort(np.abs(np.linalg.eigvals(E1)))[-2])
print(f"AKLT correlation length from the transfer matrix: {xi:.6f} sites (exact 1/ln 3 = {1 / np.log(3):.6f})")
assert abs(xi - 1 / np.log(3)) < 1e-10

# %% [markdown]
# ## Figure

# %%
fig, ax = plt.subplots(2, 3, figsize=(15, 8.5))
ax[0, 0].plot(v_scan, spec_ssh, "k-", lw=0.4)
ax[0, 0].axvline(1, color="tab:red", ls="--", lw=1)
ax[0, 0].set(xlabel="$v/w$", ylabel="energy / $w$", title="SSH, open chain of 20 cells")

n_idx = np.arange(N_prof)
ax[0, 1].bar(n_idx - 0.2, np.abs(psiL[0::2]) ** 2, width=0.4, label="A sublattice")
ax[0, 1].bar(n_idx + 0.2, np.abs(psiL[1::2]) ** 2, width=0.4, label="B sublattice")
ax[0, 1].plot(n_idx, np.abs(psiL[0]) ** 2 * (v0 / w0) ** (2 * n_idx), "k--", lw=1, label=r"$(v/w)^{2n}$")
ax[0, 1].set(xlabel="cell $n$", ylabel=r"$\vert\psi\vert^2$", title=f"SSH left end state, v/w = {v0}", xlim=(-0.5, 10))
ax[0, 1].legend()

ax[0, 2].semilogy(N_list, E_split_ssh, "o", label="SSH, v/w = 0.5")
ax[0, 2].semilogy(N_list, pred, "k-", lw=1, label="eq. (3.4)")
ax[0, 2].semilogy(NK, split_k, "s", label=fr"Kitaev, $\mu$ = {mu_k}, $\Delta$ = {Delta}")
ax[0, 2].semilogy(NK, split_k[-1] * x_max ** (NK - NK[-1]), "k--", lw=1, label=r"$\propto\vert x_{\max}\vert^N$")
ax[0, 2].set(xlabel="chain length $N$ (cells or sites)", ylabel="end-mode splitting", title="Exponential protection")
ax[0, 2].legend(fontsize=8)

ax[1, 0].plot(mu_scan, spec_k, "k-", lw=0.3)
ax[1, 0].axvline(-2, color="tab:red", ls="--", lw=1)
ax[1, 0].axvline(2, color="tab:red", ls="--", lw=1)
ax[1, 0].set(xlabel=r"$\mu/t$", ylabel="BdG energy / $t$", ylim=(-2, 2), title=fr"Kitaev chain, 30 sites, $\Delta$ = {Delta}t")

ax[1, 1].plot(np.arange(NM), gA, "o-", ms=3, label=r"$\gamma_A$ weight")
ax[1, 1].plot(np.arange(NM), gB, "s-", ms=3, label=r"$\gamma_B$ weight")
ax[1, 1].set(xlabel="site $j$", ylabel="weight", title=r"Majorana end modes ($\mu$ = t, $\Delta$ = 0.5t)")
ax[1, 1].legend()

ax[1, 2].plot(r_vals, corr, "o", label=r"$\langle S^z_0 S^z_r\rangle$")
ax[1, 2].plot(r_vals, corr_exact, "k-", lw=0.8)
ax[1, 2].plot(r_vals, string, "s", label="string correlator")
ax[1, 2].axhline(-4 / 9, color="k", ls="--", lw=0.8)
ax[1, 2].set(xlabel="separation $r$", title="AKLT: no Néel order, hidden string order")
ax[1, 2].legend()
fig.tight_layout()
fig.savefig(FIG / "ssh_kitaev_aklt.png", dpi=150, bbox_inches="tight")
print(f"AKLT open-chain gap above the four ground states (L = {L}): {gap_open:.4f}")
print("saved figures/ssh_kitaev_aklt.png")
