"""Module 25, script 01: exact diagonalisation of the transverse-field Ising chain.

What the script does
--------------------
The transverse-field Ising chain (README eq. 6.1)

    H = -J sum_i Z_i Z_{i+1} - h sum_i X_i ,      periodic boundary conditions,

is built as a sparse matrix in the X eigenbasis, where the spin-flip parity P = prod_i X_i
is diagonal, and diagonalised separately in the two parity sectors for L = 4 ... 14 sites.
The results are checked against the exact free-fermion solution of README section 6
(Jordan-Wigner plus Bogoliubov), including the boundary-condition subtlety:

    even sector (P = +1):  E = -(1/2) sum_{k in NS} eps_k,     k = pi(2n+1)/L
    odd sector  (P = -1):  E = -(1/2) sum_{k in R, k != 0} eps_k + (h - J),
                                                               k = 2 pi n / L
    eps_k = 2 sqrt(J^2 + h^2 - 2 J h cos k)                     (README eq. 6.3)

(the k = 0 mode in the odd sector is unpaired and must be occupied, contributing +(h - J)
instead of -|h - J|).  Checks, all asserted:

1. Both sector ground energies agree with the formulas to 1e-9 J for every L and h.
2. The ground-state energy per site at L = 14 approaches the thermodynamic value
   e0 = -(1/2pi) int_0^{2pi} eps_k/2 dk, which equals -4J/pi at h = J.
3. The gap between sectors is exponentially small for h < J (two nearly degenerate ordered
   states) and tends to 2|h - J| for h > J (README eq. 6.4).
4. Deep in the ordered phase the long-distance correlation <Z_0 Z_{L/2}> equals
   m^2 = (1 - (h/J)^2)^(1/4) (README eq. 6.5) to 1e-3.
5. At the critical point the entanglement entropy of a block of l sites follows the
   Calabrese-Cardy form S = (c/3) ln[(L/pi) sin(pi l/L)] + const with central charge c = 1/2
   (README eq. 7.4); the fitted c is within 0.03 of 1/2.

Units: energies in units of J (J = 1). All quantities dimensionless.

Expect: a table of comparisons, all assertions passing, figures/tfim_exact_diagonalisation.png.
Run time about 10 s.

Run from the repository root:
  .venv/bin/python modules/25-many-body/code/01_tfim_exact_diagonalisation.py
"""
# %%
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import scipy.sparse as sp
from scipy.integrate import quad
from scipy.sparse.linalg import eigsh

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)

J = 1.0  # Ising coupling (energy unit)

# %% [markdown]
# ## 1. The Hamiltonian in the X basis, sector by sector
#
# In the eigenbasis of every $X_i$ a basis state is a bit string $b$ with $X_i = 1-2b_i$.
# The field term is diagonal; $Z_iZ_{i+1}$ flips bits $i$ and $i+1$ and so conserves the
# parity $P=\prod_i X_i$.


# %%
def tfim_sector(L, h, parity):
    """Sparse H in the parity sector (+1 or -1) of the periodic chain; also returns the basis."""
    states = np.arange(2**L)
    bits = (states[:, None] >> np.arange(L)) & 1  # bits[s, i] = b_i
    xvals = 1 - 2 * bits  # eigenvalues of X_i
    par = np.prod(xvals, axis=1)
    basis = states[par == parity]
    index = -np.ones(2**L, dtype=np.int64)
    index[basis] = np.arange(basis.size)
    diag = -h * xvals[basis].sum(axis=1)
    rows, cols, vals = [np.arange(basis.size)], [np.arange(basis.size)], [diag]
    for i in range(L):
        mask = (1 << i) | (1 << ((i + 1) % L))
        flipped = basis ^ mask
        rows.append(np.arange(basis.size))
        cols.append(index[flipped])
        vals.append(-J * np.ones(basis.size))
    H = sp.csr_matrix(
        (np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
        shape=(basis.size, basis.size),
    )
    return H, basis


def eps(k, h):
    """Bogoliubov quasiparticle energy eps_k = 2 sqrt(J^2 + h^2 - 2 J h cos k)  (units of J)."""
    return 2.0 * np.sqrt(J**2 + h**2 - 2 * J * h * np.cos(k))


def exact_sector_energies(L, h):
    k_ns = np.pi * (2 * np.arange(L) + 1) / L  # antiperiodic fermions: even spin parity
    k_r = 2 * np.pi * np.arange(L) / L  # periodic fermions: odd spin parity
    E_even = -0.5 * eps(k_ns, h).sum()
    E_odd = -0.5 * eps(k_r[1:], h).sum() + (h - J)  # k = 0 mode occupied
    return E_even, E_odd


# %% [markdown]
# ## 2. Check 1: ED against the free-fermion formulas

# %%
print("Check 1: sector ground energies, ED vs free fermions (units of J)")
print(f"{'L':>3} {'h':>5} {'E_even ED':>14} {'E_even exact':>14} {'E_odd ED':>14} {'E_odd exact':>14}")
max_err = 0.0
for L in (4, 6, 8, 10, 12, 14):
    for h in (0.3, 0.8, 1.0, 1.5):
        Ee_ex, Eo_ex = exact_sector_energies(L, h)
        He, _ = tfim_sector(L, h, +1)
        Ho, _ = tfim_sector(L, h, -1)
        Ee = eigsh(He, k=1, which="SA", return_eigenvectors=False)[0]
        Eo = eigsh(Ho, k=1, which="SA", return_eigenvectors=False)[0]
        max_err = max(max_err, abs(Ee - Ee_ex), abs(Eo - Eo_ex))
        if L in (8, 14):
            print(f"{L:3d} {h:5.2f} {Ee:14.10f} {Ee_ex:14.10f} {Eo:14.10f} {Eo_ex:14.10f}")
print(f"largest discrepancy: {max_err:.2e} J")
assert max_err < 1e-9

# %% [markdown]
# ## 3. Check 2: approach to the thermodynamic limit


# %%
def e0_infinite(h):
    """Ground-state energy per site in the thermodynamic limit (units of J)."""
    val, _ = quad(lambda k: -0.5 * eps(k, h), 0, 2 * np.pi, limit=200)
    return val / (2 * np.pi)


e0c = e0_infinite(1.0)
print(f"\nCheck 2: e0(h=J) = {e0c:.10f} J, -4/pi = {-4 / np.pi:.10f}")
assert abs(e0c + 4 / np.pi) < 1e-10
E14 = exact_sector_energies(14, 1.0)[0] / 14
print(f"         L = 14: E0/L = {E14:.6f} J; finite-size error {E14 - e0c:.2e} "
      f"(CFT predicts -pi c v /(6 L^2) = {-np.pi * 0.5 * 2 / (6 * 14**2):.2e})")
# Finite-size correction at criticality: E0/L = e0 - pi c v/(6 L^2), c = 1/2, v = 2J
assert abs((E14 - e0c) - (-np.pi * 0.5 * 2.0 / (6 * 14**2))) < 2e-4

# %% [markdown]
# ## 4. Check 3: the gap, and Check 4: the order parameter

# %%
hs = np.linspace(0.05, 2.0, 40)
L_list = (8, 10, 12, 14)
gaps = {L: [] for L in L_list}
for L in L_list:
    for h in hs:
        Ee, Eo = exact_sector_energies(L, h)
        gaps[L].append(Eo - Ee)
for L in L_list:
    gaps[L] = np.array(gaps[L])

# ED cross-check of the sector gap at L = 12 on a coarse grid
for h in (0.5, 1.0, 1.7):
    He, _ = tfim_sector(12, h, +1)
    Ho, _ = tfim_sector(12, h, -1)
    g_ed = (eigsh(Ho, k=1, which="SA", return_eigenvectors=False)[0]
            - eigsh(He, k=1, which="SA", return_eigenvectors=False)[0])
    Ee, Eo = exact_sector_energies(12, h)
    assert abs(g_ed - (Eo - Ee)) < 1e-9

print("\nCheck 3: sector gap at L = 14 vs thermodynamic 2|h - J|")
for h in (0.5, 1.5, 2.0):
    Ee, Eo = exact_sector_energies(14, h)
    print(f"  h = {h:.1f}: gap = {Eo - Ee:.3e} J, 2|h-J| = {2 * abs(h - J):.3e} J")
Ee, Eo = exact_sector_energies(14, 2.0)
assert abs((Eo - Ee) - 2.0) < 1e-3  # paramagnet: single quasiparticle at k = 0
Ee, Eo = exact_sector_energies(14, 0.5)
assert (Eo - Ee) < 1e-3  # ferromagnet: exponentially small tunnelling splitting


def ground_state_full(L, h):
    """Ground state (even sector) embedded in the full 2^L space, X basis."""
    He, basis = tfim_sector(L, h, +1)
    w, v = eigsh(He, k=1, which="SA")
    psi = np.zeros(2**L)
    psi[basis] = v[:, 0]
    return psi


def zz_correlation(psi, L, r):
    """<Z_0 Z_r> in the X basis: Z_0 Z_r flips bits 0 and r."""
    states = np.arange(2**L)
    return float(psi @ psi[states ^ (1 | (1 << r))])


L = 14
print("\nCheck 4: <Z_0 Z_{L/2}> vs m^2 = (1-(h/J)^2)^(1/4), L = 14")
for h in (0.2, 0.3):
    psi = ground_state_full(L, h)
    c = zz_correlation(psi, L, L // 2)
    m2 = (1 - (h / J) ** 2) ** 0.25
    print(f"  h = {h:.1f}: ED {c:.6f}, exact m^2 {m2:.6f}")
    assert abs(c - m2) < 1e-3

hs_m = np.linspace(0.05, 1.6, 24)
corr_L = {}
for Lc in (8, 14):
    corr_L[Lc] = [zz_correlation(ground_state_full(Lc, h), Lc, Lc // 2) for h in hs_m]

# %% [markdown]
# ## 5. Check 5: entanglement entropy at the critical point


# %%
def block_entropy(psi, L, l):
    """Von Neumann entropy (nats) of sites 0..l-1. Basis index has site i at bit i, so a
    reshape to (2^(L-l), 2^l) puts sites 0..l-1 in the column index."""
    M = psi.reshape(2 ** (L - l), 2**l)
    s = np.linalg.svd(M, compute_uv=False)
    p = s**2
    p = p[p > 1e-15]
    return float(-(p * np.log(p)).sum())


psi_c = ground_state_full(L, 1.0)
ls = np.arange(1, L)
S = np.array([block_entropy(psi_c, L, l) for l in ls])
xcc = np.log((L / np.pi) * np.sin(np.pi * ls / L))
sel = (ls >= 2) & (ls <= L - 2)
slope, intercept = np.polyfit(xcc[sel], S[sel], 1)
c_fit = 3 * slope
print(f"\nCheck 5: central charge from S(l) at h = J, L = 14: c = {c_fit:.4f} (exact 1/2)")
assert abs(c_fit - 0.5) < 0.03
psi_o = ground_state_full(L, 0.5)
S_off = np.array([block_entropy(psi_o, L, l) for l in ls])

# %% [markdown]
# ## 6. Figure

# %%
fig, ax = plt.subplots(2, 2, figsize=(11, 8.5))
k = np.linspace(-np.pi, np.pi, 400)
for h, col in ((0.5, "C0"), (1.0, "C3"), (1.5, "C2")):
    ax[0, 0].plot(k, eps(k, h), color=col, label=f"$h/J={h}$")
ax[0, 0].set_xlabel("$k$ (rad per site)")
ax[0, 0].set_ylabel(r"$\varepsilon_k/J$")
ax[0, 0].set_title("(a) quasiparticle dispersion, eq. (6.3)")
ax[0, 0].legend()

for L_, mk in zip(L_list, ("o", "s", "^", "D")):
    ax[0, 1].semilogy(hs, gaps[L_], mk, ms=3, label=f"$L={L_}$")
ax[0, 1].semilogy(hs, 2 * np.abs(hs - J), "k-", lw=1, label=r"$2\vert h-J\vert$")
ax[0, 1].set_ylim(1e-6, 5)
ax[0, 1].set_xlabel("$h/J$")
ax[0, 1].set_ylabel(r"$E_{\rm odd}-E_{\rm even}$ ($J$)")
ax[0, 1].set_title("(b) gap between parity sectors")
ax[0, 1].legend(fontsize=8)

hh = np.linspace(0, 1, 200)
ax[1, 0].plot(hh, (1 - hh**2) ** 0.25, "k-", label=r"$m^2=(1-h^2/J^2)^{1/4}$, $L=\infty$")
for Lc, mk in ((8, "s"), (14, "o")):
    ax[1, 0].plot(hs_m, corr_L[Lc], mk, ms=4, label=rf"ED $\langle Z_0Z_{{L/2}}\rangle$, $L={Lc}$")
ax[1, 0].set_xlabel("$h/J$")
ax[1, 0].set_ylabel("correlation")
ax[1, 0].set_title("(c) order parameter squared")
ax[1, 0].legend(fontsize=8)

ax[1, 1].plot(xcc, S, "o", label="$h=J$ (critical)")
ax[1, 1].plot(xcc, slope * xcc + intercept, "k-", lw=1, label=f"fit: $c={c_fit:.3f}$")
ax[1, 1].plot(xcc, S_off, "s", label="$h=J/2$ (ordered)")
ax[1, 1].set_xlabel(r"$\ln[(L/\pi)\sin(\pi\ell/L)]$")
ax[1, 1].set_ylabel(r"$S(\ell)$ (nats)")
ax[1, 1].set_title(r"(d) block entanglement entropy, $L=14$")
ax[1, 1].legend(fontsize=8)
fig.tight_layout()
fig.savefig(FIG / "tfim_exact_diagonalisation.png", dpi=150, bbox_inches="tight")
print("\nall checks passed; figure saved to figures/tfim_exact_diagonalisation.png")
