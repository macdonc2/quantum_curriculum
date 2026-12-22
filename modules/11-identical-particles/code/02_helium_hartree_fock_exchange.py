"""Module 11, script 02: helium three ways -- exchange integrals, Hartree-Fock, and exact
diagonalisation in an s-wave basis (ortho and para states).

What the script does
--------------------
1. First-order perturbation theory for the 1s2s configuration: computes the direct and
   exchange integrals J and K of README eq. (2.3) by radial quadrature with hydrogenic
   Z = 2 orbitals and checks them against the closed forms (17/81) Z E_h and (16/729) Z E_h.
2. Restricted Hartree-Fock for the helium ground state in an even-tempered basis of
   s-type Gaussians, solving the Roothaan equations F C = S C eps (README eq. 4.7)
   self-consistently.  All integrals are in closed form.  Checks: the Hartree-Fock
   limit -2.86168 E_h, the orbital energy -0.91796 E_h (Koopmans, README eq. 4.5) and
   the virial theorem.
3. Exact diagonalisation of the two-electron Hamiltonian in the same one-particle basis,
   separately in the exchange-symmetric (singlet, para) and exchange-antisymmetric
   (triplet, ortho) spatial sectors (README section 2.2).  Because the basis has only
   s functions this converges to the "s-wave limit", which lacks angular correlation.
   Checks: ground state against the known s-limit -2.87903 E_h; the 2 3S and 2 1S
   levels against the exact non-relativistic energies; the ortho-para splitting
   against the measured 0.796 eV.

Units: Hartree atomic units inside the integrals (energies in E_h, lengths in a_0);
results are converted to eV with CODATA constants.

Expect: every assertion passes; figure figures/helium_exchange.png with three panels.
"""
# %%
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import constants as const
from scipy.integrate import cumulative_trapezoid, trapezoid
from scipy.linalg import eigh

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)

EH_EV = const.physical_constants["Hartree energy in eV"][0]  # E_h in eV
Z = 2  # nuclear charge number of helium

# %% [markdown]
# ## 1. Direct and exchange integrals for 1s2s with hydrogenic orbitals
#
# For two s orbitals a, b with radial functions R_a, R_b (normalised, int R^2 r^2 dr = 1):
#   J = int int |R_a(r1)|^2 |R_b(r2)|^2 / r_>  r1^2 r2^2 dr1 dr2
#   K = int int R_a(r1) R_b(r1) R_a(r2) R_b(r2) / r_>  r1^2 r2^2 dr1 dr2
# because only the monopole of 1/r12 survives the angular integration.

# %%
r = np.linspace(1e-6, 40.0, 400001)  # radial grid (a_0)
R1s = 2 * Z**1.5 * np.exp(-Z * r)  # hydrogenic 1s radial function (a_0^-3/2)
R2s = (Z**1.5 / np.sqrt(2)) * (1 - Z * r / 2) * np.exp(-Z * r / 2)  # hydrogenic 2s


def monopole_potential(rho_r2):
    """Potential (E_h) of a spherical charge density, given rho(r) r^2 on the grid."""
    inner = cumulative_trapezoid(rho_r2, r, initial=0.0)  # charge inside r
    outer = cumulative_trapezoid((rho_r2 / r)[::-1], r[::-1], initial=0.0)[::-1]  # int_r^inf rho r' dr'
    return inner / r - outer


assert abs(trapezoid(R1s**2 * r**2, r) - 1) < 1e-8 and abs(trapezoid(R2s**2 * r**2, r) - 1) < 1e-8
assert abs(trapezoid(R1s * R2s * r**2, r)) < 1e-8
J_1s2s = trapezoid(R2s**2 * r**2 * monopole_potential(R1s**2 * r**2), r)  # direct integral (E_h)
K_1s2s = trapezoid(R1s * R2s * r**2 * monopole_potential(R1s * R2s * r**2), r)  # exchange integral (E_h)
J_1s1s = trapezoid(R1s**2 * r**2 * monopole_potential(R1s**2 * r**2), r)  # ground-state repulsion (E_h)
print("1. hydrogenic Z = 2 orbitals")
print(f"   J(1s,1s) = {J_1s1s:.6f} E_h   closed form 5Z/8      = {5 * Z / 8:.6f}")
print(f"   J(1s,2s) = {J_1s2s:.6f} E_h   closed form 17Z/81    = {17 * Z / 81:.6f}")
print(f"   K(1s,2s) = {K_1s2s:.6f} E_h   closed form 16Z/729   = {16 * Z / 729:.6f}")
assert abs(J_1s1s - 5 * Z / 8) < 1e-6 and abs(J_1s2s - 17 * Z / 81) < 1e-6 and abs(K_1s2s - 16 * Z / 729) < 1e-6
E0_1s2s = -(Z**2) / 2 * (1 + 1 / 4)  # zeroth-order energy of 1s2s (E_h)
E_trip_pt = E0_1s2s + J_1s2s - K_1s2s  # first-order triplet energy (E_h)
E_sing_pt = E0_1s2s + J_1s2s + K_1s2s  # first-order singlet energy (E_h)
print(f"   first order: E(2 3S) = {E_trip_pt:.5f} E_h, E(2 1S) = {E_sing_pt:.5f} E_h, splitting 2K = {2 * K_1s2s * EH_EV:.3f} eV")

# %% [markdown]
# ## 2. Restricted Hartree-Fock in s-type Gaussians
#
# Basis functions g_k(r) = exp(-alpha_k r^2), unnormalised.  With p = a + b, q = c + d:
#   S_ab = (pi/p)^(3/2),  T_ab = 3ab/p * S_ab,  V_ab = -2 pi Z / p,
#   (ab|cd) = 2 pi^(5/2) / (p q sqrt(p + q)).

# %%
def gaussian_integrals(alpha, Znuc):
    """Overlap S, core Hamiltonian h and two-electron integrals (ab|cd) for s Gaussians."""
    p = alpha[:, None] + alpha[None, :]
    S = (np.pi / p) ** 1.5
    T = 3 * alpha[:, None] * alpha[None, :] / p * S
    V = -2 * np.pi * Znuc / p
    P4 = p[:, :, None, None]
    Q4 = p[None, None, :, :]
    eri = 2 * np.pi**2.5 / (P4 * Q4 * np.sqrt(P4 + Q4))  # chemists' notation (ab|cd)
    return S, T, V, eri


def rhf_two_electrons(S, h, eri, tol=1e-12, maxit=200):
    """Closed-shell Hartree-Fock for two electrons: F = h + J[phi], E = 2<h> + J."""
    eps, C = eigh(h, S)
    cvec = C[:, 0]
    E_old = 0.0
    for it in range(maxit):
        D = np.outer(cvec, cvec)  # density matrix of ONE electron in the orbital
        Jmat = np.einsum("abcd,cd->ab", eri, D)  # Coulomb matrix of that one electron
        F = h + Jmat  # 2J - K = J for a doubly occupied orbital
        E = 2 * cvec @ h @ cvec + cvec @ Jmat @ cvec
        eps, C = eigh(F, S)
        cvec = C[:, 0]
        if abs(E - E_old) < tol:
            break
        E_old = E
    return E, eps, C, it + 1


NB = 18  # number of Gaussian primitives
alpha = 0.006 * 2.5 ** np.arange(NB)  # even-tempered exponents (a_0^-2), 0.006 ... 3.5e4
S, T, V, eri = gaussian_integrals(alpha, Z)
h = T + V
E_hf, eps_hf, C_hf, niter = rhf_two_electrons(S, h, eri)
c0 = C_hf[:, 0]
T_hf = 2 * c0 @ T @ c0  # kinetic energy (E_h)
V_hf = E_hf - T_hf  # total potential energy (E_h)
E_HF_LIMIT = -2.8616800  # Hartree-Fock limit for helium (E_h)
EPS_HF_LIMIT = -0.917956  # 1s orbital energy at the Hartree-Fock limit (E_h)
IP_EXP_EV = 24.58739  # measured first ionisation energy of helium (eV)
print(f"2. Hartree-Fock, {NB} s Gaussians, converged in {niter} iterations")
print(f"   E_HF     = {E_hf:.7f} E_h   (limit {E_HF_LIMIT:.7f})")
print(f"   eps_1s   = {eps_hf[0]:.6f} E_h    (limit {EPS_HF_LIMIT:.6f})")
print(f"   -V/T     = {-V_hf / T_hf:.6f}       (virial theorem: 2)")
print(f"   Koopmans ionisation energy {-eps_hf[0] * EH_EV:.3f} eV;  Delta-SCF {(-(Z**2) / 2 - E_hf) * EH_EV:.3f} eV;  measured {IP_EXP_EV:.3f} eV")
assert abs(E_hf - E_HF_LIMIT) < 5e-5
assert abs(eps_hf[0] - EPS_HF_LIMIT) < 1e-4
assert abs(-V_hf / T_hf - 2) < 1e-4

# one-zeta comparison: best single exponential has E = -(Z - 5/16)^2 = -2.84766 E_h
print(f"   for comparison, screened hydrogenic product: {-(Z - 5 / 16) ** 2:.5f} E_h")

# %% [markdown]
# ## 3. Exact diagonalisation in the s-wave basis: para and ortho helium
#
# Orthonormalise the one-particle basis, write the spatial two-electron Hamiltonian
#   H[(pq),(rs)] = h_pr delta_qs + delta_pr h_qs + (pr|qs)
# and diagonalise it separately on functions symmetric and antisymmetric under r1 <-> r2.
# A symmetric spatial function goes with the spin singlet, an antisymmetric one with the triplet.

# %%
C = C_hf  # Hartree-Fock orbitals as the orthonormal one-particle basis (columns)
h_mo = C.T @ h @ C
eri_mo = np.einsum("ap,bq,cr,ds,abcd->pqrs", C, C, C, C, eri, optimize=True)
n = NB
H2 = (
    np.einsum("pr,qs->pqrs", h_mo, np.eye(n))
    + np.einsum("pr,qs->pqrs", np.eye(n), h_mo)
    + eri_mo.transpose(0, 2, 1, 3)  # (pr|qs) placed at index [p, q, r, s]
).reshape(n * n, n * n)

sym_vecs, asym_vecs = [], []
for p_ in range(n):
    for q_ in range(p_, n):
        vec = np.zeros((n, n))
        if p_ == q_:
            vec[p_, p_] = 1.0
            sym_vecs.append(vec.ravel())
        else:
            vec[p_, q_] = vec[q_, p_] = 1 / np.sqrt(2)
            sym_vecs.append(vec.ravel())
            vec2 = np.zeros((n, n))
            vec2[p_, q_], vec2[q_, p_] = 1 / np.sqrt(2), -1 / np.sqrt(2)
            asym_vecs.append(vec2.ravel())
Bs, Ba = np.array(sym_vecs).T, np.array(asym_vecs).T  # columns span the two sectors
Es, Vs = np.linalg.eigh(Bs.T @ H2 @ Bs)  # singlet (para) levels (E_h)
Ea, Va = np.linalg.eigh(Ba.T @ H2 @ Ba)  # triplet (ortho) levels (E_h)

E_S_LIMIT = -2.879028  # s-wave (radial) limit of the helium ground state (E_h)
E_EXACT = {"1 1S": -2.903724, "2 3S": -2.175229, "2 1S": -2.145974}  # non-relativistic, infinite nuclear mass (E_h)
SPLIT_EXP_EV = 20.61577 - 19.81961  # measured 2 1S_0 - 2 3S_1 interval (eV)
split = (Es[1] - Ea[0]) * EH_EV  # computed ortho-para splitting (eV)
print(f"3. exact diagonalisation, s-wave basis: {Bs.shape[1]} singlet and {Ba.shape[1]} triplet functions")
print(f"   1 1S: {Es[0]:.6f} E_h   s-limit {E_S_LIMIT:.6f};  exact {E_EXACT['1 1S']:.6f}")
print(f"   2 3S: {Ea[0]:.6f} E_h   exact {E_EXACT['2 3S']:.6f}")
print(f"   2 1S: {Es[1]:.6f} E_h   exact {E_EXACT['2 1S']:.6f}")
print(f"   ortho-para splitting 2 1S - 2 3S: {split:.4f} eV;  measured {SPLIT_EXP_EV:.4f} eV;  first-order 2K = {2 * K_1s2s * EH_EV:.3f} eV")
print(f"   correlation energy recovered by radial correlation: {(Es[0] - E_hf) / (E_EXACT['1 1S'] - E_hf) * 100:.0f} % of {(E_EXACT['1 1S'] - E_hf) * EH_EV:.3f} eV")
assert abs(Es[0] - E_S_LIMIT) < 2e-4
assert Es[0] > E_EXACT["1 1S"] and Ea[0] > E_EXACT["2 3S"] and Es[1] > E_EXACT["2 1S"]  # variational bounds
assert abs(Ea[0] - E_EXACT["2 3S"]) < 2e-3 and abs(Es[1] - E_EXACT["2 1S"]) < 3e-3
assert abs(split - SPLIT_EXP_EV) / SPLIT_EXP_EV < 0.05
assert Ea[0] < Es[1]  # the triplet lies below the singlet of the same configuration

# where does the triplet's advantage come from?  Decompose both energies.
T_mo = C.T @ T @ C
V_mo = C.T @ V @ C


def decompose(vec_sector, Bsec):
    """Kinetic, electron-nucleus and electron-electron energies (E_h) of a two-electron state."""
    psi = (Bsec @ vec_sector).reshape(n, n)
    kin = 2 * np.einsum("pq,pr,rq->", psi, T_mo, psi)
    nuc = 2 * np.einsum("pq,pr,rq->", psi, V_mo, psi)
    ee = np.einsum("pq,prqs,rs->", psi, eri_mo, psi)
    return kin, nuc, ee, psi


kin_t, nuc_t, ee_t, psi_t = decompose(Va[:, 0], Ba)
kin_s, nuc_s, ee_s, psi_s = decompose(Vs[:, 1], Bs)
print("   energy components (E_h):      kinetic   e-nucleus   e-e")
print(f"   2 3S (ortho)                 {kin_t:8.4f}   {nuc_t:8.4f}   {ee_t:7.4f}")
print(f"   2 1S (para)                  {kin_s:8.4f}   {nuc_s:8.4f}   {ee_s:7.4f}")
assert abs(kin_t + nuc_t + ee_t - Ea[0]) < 1e-9 and abs(kin_s + nuc_s + ee_s - Es[1]) < 1e-9
# In accurate wavefunctions the triplet has the LARGER electron-electron repulsion;
# it wins on the electron-nucleus attraction (less screening of the outer electron).
assert ee_t > ee_s and nuc_t < nuc_s

# %% [markdown]
# ## Figure: the exchange node, and the level scheme

# %%
rr = np.linspace(0.02, 9.0, 220)  # radius grid for plotting (a_0)
gto = np.exp(-np.outer(alpha, rr**2))  # primitives on the grid
orb = C.T @ gto  # orthonormal orbitals on the grid, shape (n, len(rr))
dens_t = (orb.T @ psi_t @ orb) ** 2 * np.outer(rr**2, rr**2)  # |Psi(r1,r2)|^2 r1^2 r2^2 (triplet)
dens_s = (orb.T @ psi_s @ orb) ** 2 * np.outer(rr**2, rr**2)  # same for the 2 1S state

fig, ax = plt.subplots(1, 3, figsize=(13.5, 4.0))
for axis, dens, title in ((ax[0], dens_s, r"para $2\,{}^1S$: symmetric in $r_1\leftrightarrow r_2$"), (ax[1], dens_t, r"ortho $2\,{}^3S$: node on $r_1=r_2$")):
    axis.contourf(rr, rr, dens / dens.max(), levels=np.linspace(0, 1, 15), cmap="viridis")
    axis.plot(rr, rr, "w--", lw=0.8)
    axis.set_xlabel("$r_1/a_0$")
    axis.set_ylabel("$r_2/a_0$")
    axis.set_title(title, fontsize=10)
    axis.set_xlim(0, 9)
    axis.set_ylim(0, 9)
E_ION = -(Z**2) / 2  # energy of He+ (1s) plus a free electron at rest (E_h)
rows = [
    ("1st-order PT", E_trip_pt, E_sing_pt),
    ("s-wave exact diag.", Ea[0], Es[1]),
    ("exact (non-rel.)", E_EXACT["2 3S"], E_EXACT["2 1S"]),
]
for k_, (lab, e_t, e_s) in enumerate(rows):
    ax[2].hlines((e_t - E_ION) * EH_EV, k_ - 0.3, k_ + 0.3, color="C3", lw=2, label="triplet $2\\,{}^3S$" if k_ == 0 else None)
    ax[2].hlines((e_s - E_ION) * EH_EV, k_ - 0.3, k_ + 0.3, color="C0", lw=2, label="singlet $2\\,{}^1S$" if k_ == 0 else None)
ax[2].set_xticks(range(3))
ax[2].set_xticklabels([row[0] for row in rows], fontsize=8)
ax[2].set_ylabel("energy relative to He$^+$(1s) + e$^-$  (eV)")
ax[2].set_title("1s2s levels of helium", fontsize=10)
ax[2].legend(fontsize=8)
fig.tight_layout()
fig.savefig(FIG / "helium_exchange.png", dpi=150, bbox_inches="tight")
print("figure written:", FIG / "helium_exchange.png")
