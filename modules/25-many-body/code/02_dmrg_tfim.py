"""Module 25, script 02: a two-site DMRG for the transverse-field Ising chain.

What the script does
--------------------
A compact finite-size, two-site DMRG (README section 7.3) written from scratch in numpy:
matrix product state (README eq. 7.2), matrix product operator for

    H = -J sum_{i=1}^{L-1} Z_i Z_{i+1} - h sum_{i=1}^{L} X_i       (open chain, README eq. 6.1),

left and right environments, a Lanczos (scipy eigsh) solve of the two-site effective
Hamiltonian, and an SVD truncated to bond dimension chi.

The open chain is still a free-fermion problem. After Jordan-Wigner it is
H = i sum_{jk} T_{jk} a_j b_k with Majorana operators a_j, b_j and T_jj = h, T_{j+1,j} = -J,
so the exact ground energy is E0 = -sum_n s_n, with s_n the singular values of the L x L
matrix T, and the exact entanglement entropy of the first l sites follows from the Majorana
correlation matrix <i a_j b_k> = -(U V^T)_{jk} (T = U S V^T). Checks, all asserted:

1. The free-fermion formula equals sparse exact diagonalisation for L = 10.
2. DMRG equals exact diagonalisation for L = 10 to 1e-10 J.
3. DMRG at L = 60, chi = 40 matches the exact energy to better than 1e-8 J relative, both at
   the critical point h = J and in the gapped phase h = 1.5 J.
4. DMRG entanglement entropies at every bond agree with the exact free-fermion values to 1e-5.
5. At h = J the entropy profile follows S(l) = (c/6) ln[(2L/pi) sin(pi l/L)] + const with
   c = 1/2 (README eq. 7.4) to 0.03.
Also shown (not asserted): the energy error as a function of chi, critical versus gapped, and
the Schmidt spectrum at the central bond. The gapped chain needs a far smaller chi for the
same accuracy: that is the area law at work (README section 7.2).

Units: energies in units of J (J = 1); entropies in nats.

Expect: all assertions pass; figures/dmrg_tfim.png. Run time about 20-40 s.

Run from the repository root:
  .venv/bin/python modules/25-many-body/code/02_dmrg_tfim.py
"""
# %%
import time
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import LinearOperator, eigsh

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)
rng = np.random.default_rng(25)

J = 1.0  # Ising coupling, energy unit
X = np.array([[0.0, 1.0], [1.0, 0.0]])
Z = np.array([[1.0, 0.0], [0.0, -1.0]])
I2 = np.eye(2)

# %% [markdown]
# ## 1. Exact references: free fermions and exact diagonalisation


# %%
def exact_free_fermion(L, h):
    """Exact ground energy and block entropies S(l), l = 1..L-1, of the open TFIM chain."""
    T = h * np.eye(L) - J * np.eye(L, k=-1)  # T_jj = h, T_{j+1,j} = -J
    U, s, Vt = np.linalg.svd(T)
    E0 = -s.sum()
    G = -(U @ Vt)  # <i a_j b_k>
    S = []
    for l in range(1, L):
        M = np.zeros((2 * l, 2 * l))
        M[:l, l:] = G[:l, :l]
        M[l:, :l] = -G[:l, :l].T
        nu = np.linalg.eigvalsh(1j * M)[l:]  # eigenvalues come in +-nu pairs; keep the l >= 0
        p = np.clip((1 + nu) / 2, 1e-16, 1 - 1e-16)
        S.append(float(-(p * np.log(p) + (1 - p) * np.log(1 - p)).sum()))
    return E0, np.array(S)


def ed_open(L, h):
    """Sparse exact diagonalisation of the open chain (Z basis)."""
    def op(o, i):
        mats = [sp.identity(2, format="csr")] * L
        mats[i] = sp.csr_matrix(o)
        out = mats[0]
        for m in mats[1:]:
            out = sp.kron(out, m, format="csr")
        return out
    H = sp.csr_matrix((2**L, 2**L))
    for i in range(L - 1):
        H = H - J * op(Z, i) @ op(Z, i + 1)
    for i in range(L):
        H = H - h * op(X, i)
    return eigsh(H, k=1, which="SA", return_eigenvectors=False)[0]


for h in (0.5, 1.0, 1.5):
    e_ff, _ = exact_free_fermion(10, h)
    e_ed = ed_open(10, h)
    print(f"Check 1: L=10 h={h}: free fermions {e_ff:.12f}, ED {e_ed:.12f}")
    assert abs(e_ff - e_ed) < 1e-10

# %% [markdown]
# ## 2. The MPO and the DMRG sweep
#
# MPO tensor $W[a,b,s,s']$ with bond dimension 3. The left boundary selects row 2, the right
# boundary column 0, so that the product of $W$'s generates every term of $H$ once.


# %%
def tfim_mpo(L, h):
    W = np.zeros((3, 3, 2, 2))
    W[0, 0] = I2
    W[1, 0] = Z
    W[2, 0] = -h * X
    W[2, 1] = -J * Z
    W[2, 2] = I2
    Ws = [W.copy() for _ in range(L)]
    Ws[0] = W[2:3, :, :, :]  # left boundary: row vector
    Ws[-1] = W[:, 0:1, :, :]  # right boundary: column vector
    return Ws


def random_mps(L, chi, d=2):
    """Random right-canonical MPS with bond dimensions capped at chi."""
    dims = [1]
    for i in range(1, L):
        dims.append(min(chi, d**i, d ** (L - i)))
    dims.append(1)
    A = [rng.standard_normal((dims[i], d, dims[i + 1])) for i in range(L)]
    for i in range(L - 1, 0, -1):  # right-canonicalise by LQ (QR of transpose)
        Dl, dd, Dr = A[i].shape
        Q, R = np.linalg.qr(A[i].reshape(Dl, dd * Dr).T)
        A[i] = Q.T.reshape(-1, dd, Dr)
        A[i - 1] = np.einsum("asb,bc->asc", A[i - 1], R.T)
    A[0] /= np.linalg.norm(A[0])
    return A


def update_left(Lenv, A, W):
    """Lenv[a,w,c] A[a,s,b] W[w,v,s,t] conj(A)[c,t,d] -> new Lenv[b,v,d]."""
    tmp = np.tensordot(Lenv, A, axes=([0], [0]))  # [w,c,s,b]
    tmp = np.tensordot(tmp, W, axes=([0, 2], [0, 2]))  # [c,b,v,t]
    return np.tensordot(tmp, A.conj(), axes=([0, 3], [0, 1]))  # [b,v,d]


def update_right(Renv, B, W):
    """Renv[b,v,d] B[a,s,b] W[w,v,s,t] conj(B)[c,t,d] -> new Renv[a,w,c]."""
    tmp = np.tensordot(B, Renv, axes=([2], [0]))  # [a,s,v,d]
    tmp = np.tensordot(tmp, W, axes=([1, 2], [2, 1]))  # [a,d,w,t]
    return np.tensordot(tmp, B.conj(), axes=([1, 3], [2, 1]))  # [a,w,c]


def dmrg(L, h, chi, sweeps=6, tol=1e-12):
    W = tfim_mpo(L, h)
    A = random_mps(L, chi)
    Lenv = [None] * (L + 1)
    Renv = [None] * (L + 1)
    Lenv[0] = np.ones((1, 1, 1))
    Renv[L] = np.ones((1, 1, 1))
    for i in range(L - 1, 0, -1):
        Renv[i] = update_right(Renv[i + 1], A[i], W[i])
    energy = None
    entropies = np.zeros(L - 1)
    spectrum_mid = None

    def two_site(i, direction):
        nonlocal energy, spectrum_mid
        theta0 = np.einsum("asb,btc->astc", A[i], A[i + 1])
        shape = theta0.shape
        Le, Re, W1, W2 = Lenv[i], Renv[i + 2], W[i], W[i + 1]

        def matvec(x):
            t = x.reshape(shape)  # theta[a,s,t,d]
            out = np.tensordot(Le, t, axes=([0], [0]))  # [w,c,s,t,d]
            out = np.tensordot(out, W1, axes=([0, 2], [0, 2]))  # [c,t,d,v,x]
            out = np.tensordot(out, W2, axes=([3, 1], [0, 2]))  # [c,d,x,u,y]
            out = np.tensordot(out, Re, axes=([1, 3], [0, 1]))  # [c,x,y,f]
            return out.ravel()

        n = int(np.prod(shape))
        Heff = LinearOperator((n, n), matvec=matvec, dtype=float)
        if n <= 4:
            Hd = np.array([matvec(e) for e in np.eye(n)]).T
            w, v = np.linalg.eigh(Hd)
            energy, vec = w[0], v[:, 0]
        else:
            w, v = eigsh(Heff, k=1, which="SA", v0=theta0.ravel(), tol=tol)
            energy, vec = w[0], v[:, 0]
        Dl, d1, d2, Dr = shape
        U, s, Vt = np.linalg.svd(vec.reshape(Dl * d1, d2 * Dr), full_matrices=False)
        keep = min(chi, int((s > 1e-14).sum()))
        U, s, Vt = U[:, :keep], s[:keep], Vt[:keep]
        s = s / np.linalg.norm(s)
        p = s**2
        entropies[i] = float(-(p * np.log(p)).sum())
        if i == L // 2 - 1:
            spectrum_mid = s.copy()
        if direction == "right":
            A[i] = U.reshape(Dl, d1, keep)
            A[i + 1] = (np.diag(s) @ Vt).reshape(keep, d2, Dr)
            Lenv[i + 1] = update_left(Lenv[i], A[i], W[i])
        else:
            A[i] = (U @ np.diag(s)).reshape(Dl, d1, keep)
            A[i + 1] = Vt.reshape(keep, d2, Dr)
            Renv[i + 1] = update_right(Renv[i + 2], A[i + 1], W[i + 1])

    for _ in range(sweeps):
        for i in range(0, L - 1):
            two_site(i, "right")
        for i in range(L - 2, -1, -1):
            two_site(i, "left")
    return energy, entropies, spectrum_mid


# %% [markdown]
# ## 3. Checks against exact diagonalisation and free fermions

# %%
for h in (0.5, 1.0):
    e_d, _, _ = dmrg(10, h, chi=32, sweeps=4)
    e_ed = ed_open(10, h)
    print(f"Check 2: L=10 h={h}: DMRG {e_d:.12f}, ED {e_ed:.12f}, diff {e_d - e_ed:.1e}")
    assert abs(e_d - e_ed) < 1e-10

Lbig = 60
results = {}
t0 = time.time()
for h in (1.0, 1.5):
    e_ex, S_ex = exact_free_fermion(Lbig, h)
    e_d, S_d, spec = dmrg(Lbig, h, chi=40, sweeps=5)
    rel = abs(e_d - e_ex) / abs(e_ex)
    print(f"Check 3: L={Lbig} h={h} chi=40: DMRG {e_d:.12f}, exact {e_ex:.12f}, rel. error {rel:.1e}")
    assert rel < 1e-8
    dS = np.max(np.abs(S_d - S_ex))
    print(f"Check 4: max |S_DMRG - S_exact| over all bonds = {dS:.1e}")
    assert dS < 1e-5
    results[h] = (S_d, S_ex, spec)
print(f"  (two L={Lbig} runs took {time.time() - t0:.1f} s)")

ls = np.arange(1, Lbig)
S_crit = results[1.0][0]
x = np.log((2 * Lbig / np.pi) * np.sin(np.pi * ls / Lbig))
sel = (ls >= 8) & (ls <= Lbig - 8) & (ls % 2 == 0)  # even l: avoid the open-chain parity oscillation
slope, icpt = np.polyfit(x[sel], S_crit[sel], 1)
c_fit = 6 * slope
print(f"Check 5: central charge from the open-chain profile: c = {c_fit:.4f} (exact 1/2)")
assert abs(c_fit - 0.5) < 0.03

# %% [markdown]
# ## 4. Accuracy versus bond dimension

# %%
Lchi = 40
chis = [2, 4, 6, 8, 12, 16, 24]
err = {1.0: [], 1.5: []}
for h in err:
    e_ex, _ = exact_free_fermion(Lchi, h)
    for chi in chis:
        e_d, _, _ = dmrg(Lchi, h, chi=chi, sweeps=4)
        err[h].append(max(abs(e_d - e_ex) / abs(e_ex), 1e-16))
    print(f"h={h}: relative energy error vs chi {chis}:")
    print("   " + "  ".join(f"{e:.1e}" for e in err[h]))
assert err[1.5][-1] < err[1.0][-1] or err[1.5][-1] < 1e-13

# %% [markdown]
# ## 5. Figure

# %%
fig, ax = plt.subplots(1, 3, figsize=(15, 4.3))
for h, col in ((1.0, "C3"), (1.5, "C0")):
    S_d, S_ex, _ = results[h]
    ax[0].plot(ls, S_ex, "-", color=col, lw=1, label=f"exact, $h/J={h}$")
    ax[0].plot(ls, S_d, "o", ms=3, color=col, label=rf"DMRG $\chi=40$, $h/J={h}$")
ax[0].plot(ls, slope * x + icpt, "k--", lw=1, label=f"$(c/6)\\ln[\\dots]$, $c={c_fit:.3f}$")
ax[0].set_xlabel(r"bond position $\ell$")
ax[0].set_ylabel(r"$S(\ell)$ (nats)")
ax[0].set_title(f"(a) entanglement profile, open chain $L={Lbig}$")
ax[0].legend(fontsize=7)

for h, col in ((1.0, "C3"), (1.5, "C0")):
    ax[1].semilogy(chis, err[h], "o-", color=col, label=f"$h/J={h}$")
ax[1].set_xlabel(r"bond dimension $\chi$")
ax[1].set_ylabel(r"$\vert E_{\rm DMRG}-E_0\vert/\vert E_0\vert$")
ax[1].set_title(f"(b) energy error, $L={Lchi}$")
ax[1].legend()

for h, col in ((1.0, "C3"), (1.5, "C0")):
    spec = results[h][2]
    ax[2].semilogy(np.arange(1, spec.size + 1), spec**2, "o", ms=3, color=col, label=f"$h/J={h}$")
ax[2].set_xlabel("Schmidt index $n$")
ax[2].set_ylabel(r"$\lambda_n^2$")
ax[2].set_ylim(1e-17, 2)
ax[2].set_title("(c) Schmidt spectrum at the central bond")
ax[2].legend()
fig.tight_layout()
fig.savefig(FIG / "dmrg_tfim.png", dpi=150, bbox_inches="tight")
print("all checks passed; figure saved to figures/dmrg_tfim.png")
