"""Module 27, script 01: entanglement of free fermions from the correlation matrix (Peschel's method).

What the script computes
------------------------
For a Gaussian (free-fermion) state, Wick's theorem makes the reduced density matrix of a block A
Gaussian, rho_A = exp(-sum_k eps_k f_k^dag f_k)/Z, and everything is fixed by the block
correlation matrix C_ij = <c_i^dag c_j>, i, j in A (README eqs. 2.2-2.5):

    S_A = - sum_k [ nu_k ln nu_k + (1 - nu_k) ln(1 - nu_k) ],   nu_k = eigenvalues of C_A,
    eps_k = ln[(1 - nu_k)/nu_k]                                   (single-particle entanglement energies).

Checks, each asserted:
1. Peschel's formula equals the entropy of the reduced density matrix obtained by brute-force
   exact diagonalisation of a 10-site chain (no free-fermion assumption in the brute-force route).
2. Infinite hopping chain at half filling: S(l) = (c/3) ln l + const with c = 1 (README eq. 3.12).
3. Finite ring of N sites: S = (1/3) ln[(N/pi) sin(pi l/N)] + const (README eq. 3.14).
4. Finite temperature: S = (1/3) ln[(v/(pi T)) sinh(pi T l/v)] + const, and the slope at large l
   equals the thermal entropy density s(T) (README eq. 3.15).
5. Mutual information of two intervals is cutoff-independent and equals the Dirac-fermion
   result (1/3) ln[(l1+d)(l2+d)/(d(l1+l2+d))] (README eq. 4.14).
6. Bisognano-Wichmann on a lattice: for the transverse-field Ising chain, the half-chain
   entanglement spectrum is exactly equally spaced, eps_j = (2j+1) eps with
   eps = pi K(k')/K(k) (corner-transfer-matrix result, README eq. 4.8).
7. Fermi-surface violation of the area law in two dimensions: for a strip of width l on a
   cylinder of circumference L_y, S grows as (L_y - 2)/3 * ln l (README eq. 5.4, Widom/Gioev-Klich).

Units: lattice spacing a = 1, hopping amplitude sets the energy unit (hbar = k_B = 1).
Entropies in nats.

Expect: all assertions pass in about 10 s; figure figures/free_fermion_entanglement.png.

Run from the repository root:
  .venv/bin/python modules/27-entanglement-in-field-theory/code/01_free_fermion_entanglement.py
"""
# %%
from itertools import combinations
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.special import ellipk

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)


# %% [markdown]
# ## Tools


# %%
def binary_entropy(nu):
    """Sum over modes of -nu ln nu - (1-nu) ln(1-nu); nu are occupation eigenvalues in [0, 1]."""
    nu = np.clip(nu, 1e-300, 1.0)
    nu = nu[(nu > 1e-15) & (nu < 1 - 1e-15)]
    return float(-np.sum(nu * np.log(nu) + (1 - nu) * np.log(1 - nu)))


def peschel_entropy(c_block):
    """Entanglement entropy (nats) of a block from its correlation matrix C_ij = <c_i^dag c_j>."""
    return binary_entropy(np.linalg.eigvalsh(c_block))


def corr_infinite(kf, sites):
    """<c_i^dag c_j> for the infinite chain with Fermi momentum kf (all |k| < kf filled)."""
    d = sites[:, None] - sites[None, :]
    with np.errstate(invalid="ignore", divide="ignore"):
        c = np.sin(kf * d) / (np.pi * d)
    c[d == 0] = kf / np.pi
    return c


# %% [markdown]
# ## 1. Peschel's formula against brute-force exact diagonalisation
#
# Ten-site open chain, H = -(1/2) sum (c_i^dag c_{i+1} + h.c.), five particles.  The many-body
# ground state is found in the 252-dimensional fixed-number sector; the reduced density matrix of
# the first l sites is built from the amplitudes by a partial trace.

# %%
N_ED = 10  # number of sites
N_PART = 5  # number of fermions
basis = [sum(1 << s for s in occ) for occ in combinations(range(N_ED), N_PART)]  # bit strings
index = {b: i for i, b in enumerate(basis)}
H_ED = np.zeros((len(basis), len(basis)))  # many-body Hamiltonian (energy units of the hopping)
for b in basis:
    for s in range(N_ED - 1):
        # hop between s and s+1; adjacent sites so the Jordan-Wigner string is trivial
        if ((b >> s) & 1) != ((b >> (s + 1)) & 1):
            b2 = b ^ (1 << s) ^ (1 << (s + 1))
            H_ED[index[b2], index[b]] += -0.5
evals, evecs = np.linalg.eigh(H_ED)
psi = evecs[:, 0]  # ground state amplitudes

# single-particle route: correlation matrix of the Slater determinant
h1 = -0.5 * (np.eye(N_ED, k=1) + np.eye(N_ED, k=-1))  # one-body hopping matrix
e1, v1 = np.linalg.eigh(h1)
C_open = v1[:, :N_PART] @ v1[:, :N_PART].T  # C_ij = <c_i^dag c_j> (real here)
assert abs(evals[0] - e1[:N_PART].sum()) < 1e-12, "many-body and single-particle energies differ"

print("1. Peschel formula versus exact diagonalisation (10 sites, 5 fermions)")
for l in range(1, 6):
    # Reduced density matrix of sites 0..l-1.  Write each basis state as (left bits, right bits).
    # Fermionic signs drop out of rho_A for a block at the start of the Jordan-Wigner ordering.
    mask = (1 << l) - 1
    left_states = sorted({b & mask for b in basis})
    right_states = sorted({b >> l for b in basis})
    li = {x: i for i, x in enumerate(left_states)}
    ri = {x: i for i, x in enumerate(right_states)}
    m = np.zeros((len(left_states), len(right_states)))
    for b, amp in zip(basis, psi):
        m[li[b & mask], ri[b >> l]] = amp
    p = np.linalg.svd(m, compute_uv=False) ** 2  # Schmidt probabilities
    p = p[p > 1e-16]
    s_ed = float(-np.sum(p * np.log(p)))
    s_pe = peschel_entropy(C_open[:l, :l])
    print(f"   l = {l}:  S_ED = {s_ed:.12f}   S_Peschel = {s_pe:.12f}")
    assert abs(s_ed - s_pe) < 1e-10

# %% [markdown]
# ## 2. Infinite chain at half filling: the logarithm and c = 1

# %%
KF = np.pi / 2  # Fermi momentum at half filling (1/a)
ls = np.unique(np.round(np.geomspace(8, 512, 25)).astype(int))
ls = ls + (ls % 2)  # even l: removes the (-1)^l oscillating correction
S_inf = np.array([peschel_entropy(corr_infinite(KF, np.arange(l))) for l in ls])
c_fit, const_fit = np.polyfit(np.log(ls), S_inf, 1)
c_fit *= 3.0
print(f"\n2. Infinite chain: fitted central charge c = {c_fit:.4f} (CFT: 1)")
print(f"   non-universal constant c'_1 = {const_fit:.4f} nats")
assert abs(c_fit - 1.0) < 0.01

# local slope 3 dS/d ln l between successive points (the 'running' c)
c_running = 3 * np.diff(S_inf) / np.diff(np.log(ls))

# %% [markdown]
# ## 3. Finite ring: the chord length

# %%
N_RING = 202  # ring length; N = 4m+2 gives a closed shell at half filling (no degeneracy)
k = 2 * np.pi * (np.arange(N_RING) - N_RING // 2) / N_RING  # allowed wavenumbers (1/a)
occ = -np.cos(k) < 0  # filled modes; 101 of them
assert occ.sum() == N_RING // 2
x = np.arange(N_RING)
C_ring_row = (np.exp(1j * np.outer(x, k[occ])).sum(axis=1) / N_RING).real  # <c_0^dag c_x>
l_ring = np.arange(2, N_RING - 1, 2)
S_ring = []
for l in l_ring:
    idx = np.arange(l)
    S_ring.append(peschel_entropy(C_ring_row[np.abs(idx[:, None] - idx[None, :])]))
S_ring = np.array(S_ring)
chord = np.log((N_RING / np.pi) * np.sin(np.pi * l_ring / N_RING))  # ln of chord length
resid = S_ring - chord / 3
print(f"\n3. Ring of {N_RING} sites: S - (1/3) ln[(N/pi) sin(pi l/N)] has spread "
      f"{resid[3:-3].max() - resid[3:-3].min():.4f} nats over l = 8 ... N-8")
assert resid[3:-3].max() - resid[3:-3].min() < 0.01

# %% [markdown]
# ## 4. Finite temperature: crossover from entanglement to thermal entropy

# %%
T = 0.02  # temperature (units of the hopping; k_B = 1)
V_F = 1.0  # Fermi velocity sin(k_F) for eps_k = -cos k (a/time)
kk = np.linspace(-np.pi, np.pi, 40001)[:-1]  # quadrature grid for the infinite chain
fermi = 1.0 / (np.exp(-np.cos(kk) / T) + 1.0)  # occupation of mode k
dk = kk[1] - kk[0]


def corr_thermal_row(dmax):
    """<c_0^dag c_d> at temperature T for d = 0..dmax (infinite chain)."""
    d = np.arange(dmax + 1)
    return (np.cos(np.outer(d, kk)) @ fermi) * dk / (2 * np.pi)


l_T = np.unique(np.round(np.geomspace(4, 800, 30)).astype(int))
l_T = l_T + (l_T % 2)
row_T = corr_thermal_row(l_T.max())
S_T = []
for l in l_T:
    idx = np.arange(l)
    S_T.append(peschel_entropy(row_T[np.abs(idx[:, None] - idx[None, :])]))
S_T = np.array(S_T)
s_thermal = -np.sum(fermi * np.log(fermi + 1e-300) + (1 - fermi) * np.log(1 - fermi + 1e-300)) * dk / (2 * np.pi)
slope = (S_T[-1] - S_T[-2]) / (l_T[-1] - l_T[-2])
print(f"\n4. T = {T}: large-l slope dS/dl = {slope:.6f}; thermal entropy density s = {s_thermal:.6f};"
      f" CFT pi c T/(3v) = {np.pi * T / 3:.6f}")
assert abs(slope / s_thermal - 1) < 1e-3
assert abs(s_thermal / (np.pi * T / 3) - 1) < 0.01
cft_T = np.log((V_F / (np.pi * T)) * np.sinh(np.pi * T * l_T / V_F)) / 3
off = np.median(S_T - cft_T)
dev = np.abs(S_T - cft_T - off)
print(f"   max deviation from (1/3) ln[(v/pi T) sinh(pi T l/v)] + const: {dev[l_T >= 8].max():.4f} nats")
assert dev[l_T >= 8].max() < 0.02

# %% [markdown]
# ## 5. Mutual information of two intervals: finite and universal

# %%
L1 = L2 = 60  # interval lengths (a)
d_vals = np.array([2, 4, 6, 10, 16, 24, 40, 60, 100])  # separations (a)
I_lat = []
for d in d_vals:
    A = np.arange(L1)
    B = np.arange(L1 + d, L1 + d + L2)
    AB = np.concatenate([A, B])
    sA = peschel_entropy(corr_infinite(KF, A))
    sB = peschel_entropy(corr_infinite(KF, B))
    sAB = peschel_entropy(corr_infinite(KF, AB))
    I_lat.append(sA + sB - sAB)
I_lat = np.array(I_lat)
I_cft = np.log((L1 + d_vals) * (L2 + d_vals) / (d_vals * (L1 + L2 + d_vals))) / 3
print("\n5. Mutual information, l1 = l2 = 60:")
for d, a, b in zip(d_vals, I_lat, I_cft):
    print(f"   d = {d:4d}:  lattice {a:.4f}   Dirac CFT {b:.4f}")
assert np.max(np.abs(I_lat - I_cft)[d_vals >= 4]) < 0.02

# %% [markdown]
# ## 6. Bisognano-Wichmann on a lattice: the transverse-field Ising chain
#
# H = -sum_i sigma^z_i - lam sum_i sigma^x_i sigma^x_{i+1}.  Majorana correlations of the ground
# state follow from the singular-value decomposition of A - B (Lieb, Schultz and Mattis).  The
# half-chain entanglement spectrum is that of a boost generator: equally spaced levels.


# %%
def tfim_half_chain_levels(lam, n_sites=400):
    """Single-particle entanglement energies of the left half of an open TFIM chain."""
    a_mat = -2.0 * np.eye(n_sites) - lam * (np.eye(n_sites, k=1) + np.eye(n_sites, k=-1))
    b_mat = -lam * (np.eye(n_sites, k=1) - np.eye(n_sites, k=-1))
    u, _, vt = np.linalg.svd(a_mat - b_mat)
    g = vt.T @ u.T  # Majorana correlation matrix (orthogonal); restrict to the block
    nu = np.linalg.svd(g[: n_sites // 2, : n_sites // 2], compute_uv=False)
    return np.sort(2 * np.arctanh(np.clip(nu, 0, 1 - 1e-16)))


print("\n6. Transverse-field Ising half chain versus corner transfer matrix (eps_j = (2j+1) eps or 2j eps):")
bw_rows = []
for lam in [0.5, 0.8, 0.95, 1.25, 2.0]:
    lev = tfim_half_chain_levels(lam)
    kmod = lam if lam < 1 else 1 / lam  # elliptic modulus
    eps0 = np.pi * ellipk(1 - kmod**2) / ellipk(kmod**2)  # scipy ellipk takes m = k^2
    pattern = (2 * np.arange(4) + 1) if lam < 1 else 2 * np.arange(4)
    pred = pattern * eps0
    print(f"   lambda = {lam}: numerics {np.round(lev[:4], 6)}  CTM {np.round(pred, 6)}")
    assert np.max(np.abs(lev[:3] - pred[:3])) < 1e-5  # higher levels hit double-precision limits
    bw_rows.append((lam, lev[:8], eps0))

# the same structure for a block of the critical XX chain: odd multiples, spacing pi^2/ln l
print("   critical XX chain, interval of length l: ratio of the two lowest positive levels (CFT: 3)")
xx_ratio = {}
for l in [32, 128, 512]:
    nu = np.clip(np.linalg.eigvalsh(corr_infinite(KF, np.arange(l))), 1e-15, 1 - 1e-15)
    eps = np.sort(np.abs(np.log((1 - nu) / nu)))
    xx_ratio[l] = eps[2] / eps[0]  # levels come in +- pairs
    print(f"   l = {l}: eps_1/eps_0 = {xx_ratio[l]:.4f}")
assert abs(xx_ratio[512] - 3) < 0.15

# %% [markdown]
# ## 7. Fermi surface in two dimensions: L ln L
#
# Square lattice, H = -sum_<ij> (c_i^dag c_j + h.c.), half filling, periodic in y with L_y sites.
# A strip of width l (all y) decouples into one-dimensional chains labelled by k_y, each with
# Fermi momentum k_F(k_y) = pi - |k_y|.

# %%
L_Y = 32  # circumference of the cylinder (sites)
ky = 2 * np.pi * np.arange(L_Y) / L_Y - np.pi
kf_y = np.pi - np.abs(ky)  # Fermi momentum of each transverse channel
l_strip = np.array([8, 16, 32, 64, 128, 256])
S_strip = np.array([sum(peschel_entropy(corr_infinite(kf, np.arange(l))) for kf in kf_y) for l in l_strip])
n_cross = int(np.sum((kf_y > 1e-12) & (kf_y < np.pi - 1e-12)))
slope_2d = np.polyfit(np.log(l_strip[-3:]), S_strip[-3:], 1)[0]
print(f"\n7. Strip on a {L_Y}-site cylinder: dS/d ln l = {slope_2d:.3f};"
      f" Widom prediction (number of Fermi crossings)/3 = {n_cross / 3:.3f}")
assert abs(slope_2d / (n_cross / 3) - 1) < 0.03

# %% [markdown]
# ## Figure

# %%
fig, ax = plt.subplots(2, 2, figsize=(11, 8.5))

a = ax[0, 0]
a.semilogx(ls, S_inf, "o", label="infinite chain, block of $l$ sites")
a.semilogx(ls, np.log(ls) / 3 + const_fit, "k-", lw=1, label=r"$\frac{1}{3}\ln l + c_1'$")
a.semilogx(l_T, S_T, "s", ms=4, label=f"$T={T}$")
a.semilogx(l_T, cft_T + off, "r--", lw=1, label=r"$\frac{1}{3}\ln[\frac{v}{\pi T}\sinh\frac{\pi T l}{v}]$+const")
a.set_xlabel("block length $l$ (sites)")
a.set_ylabel("$S$ (nats)")
a.set_title("(a) Critical chain: logarithm, then thermal volume law")
a.legend(fontsize=8)

a = ax[0, 1]
a.plot(chord, S_ring, ".", label=f"ring, $N={N_RING}$")
a.plot(chord, chord / 3 + np.median(resid), "k-", lw=1, label="slope 1/3")
a.set_xlabel(r"$\ln[(N/\pi)\sin(\pi l/N)]$")
a.set_ylabel("$S$ (nats)")
a.set_title("(b) Finite ring collapses onto the chord length")
a.legend(fontsize=8)

a = ax[1, 0]
a.semilogx(d_vals, I_lat, "o", label="lattice, $l_1=l_2=60$")
dd = np.geomspace(1, 200, 200)
a.semilogx(dd, np.log((L1 + dd) * (L2 + dd) / (dd * (L1 + L2 + dd))) / 3, "k-", lw=1, label="Dirac fermion CFT")
a.set_xlabel("separation $d$ (sites)")
a.set_ylabel("$I(A{:}B)$ (nats)")
a.set_title("(c) Mutual information: no cutoff dependence")
a.legend(fontsize=8)

a = ax[1, 1]
for lam, lev, eps0 in bw_rows[:3]:
    ok = lev < 25  # levels above ~25 lie below double precision (1 - nu < 1e-11) and are not resolved
    a.plot(np.arange(len(lev))[ok], lev[ok] / eps0, "o-", ms=4, label=rf"TFIM $\lambda={lam}$")
a.plot(np.arange(8), 2 * np.arange(8) + 1, "k:", lw=1, label="$2j+1$")
a.set_xlabel("level index $j$")
a.set_ylabel(r"$\varepsilon_j/\varepsilon$")
a.set_ylim(0, 17)
a.set_title("(d) Half-chain entanglement spectrum: equally spaced (BW)")
a.legend(fontsize=8)

fig.tight_layout()
fig.savefig(FIG / "free_fermion_entanglement.png", dpi=150, bbox_inches="tight")
print("\nAll checks passed; figure saved to", FIG / "free_fermion_entanglement.png")
