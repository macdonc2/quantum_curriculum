"""
Module 10, script 2: time reversal as an antiunitary operator and a numerical
demonstration of Kramers degeneracy.

What it computes
----------------
1. The time-reversal operator Theta = U K of README eq. (3.4), with K complex
   conjugation in the standard basis and U = exp(-i pi S_y / hbar) on each
   spin. Checks: Theta is antiunitary, Theta^2 = (-1)^N for N spin-1/2
   particles (README eq. (3.5)), and Theta S Theta^-1 = -S.
2. Random time-reversal-invariant Hamiltonians of N = 2, 3, 4, 5 spins-1/2
   (all couplings bilinear in the spins, so T-even). For odd N every level is
   at least doubly degenerate, whatever the couplings (Kramers' theorem,
   README eq. (3.6)); for even N a generic Hamiltonian has no degeneracy.
   A magnetic field (T-odd) lifts the degeneracy; a further T-even
   perturbation does not.
3. Spin Hamiltonians with real numbers: H = D[S_z^2 - S(S+1)/3] + E(S_x^2 -
   S_y^2). For S = 3/2 (Cr3+ in ruby, 2|D|/h = 11.49 GHz) the levels are
   +-sqrt(D^2 + 3E^2), each a Kramers doublet for any rhombicity E. For S = 1
   the levels D/3 +- E and -2D/3 are three singlets.
4. A 3d^1 ion (Ti3+, spin-orbit constant zeta = 154 cm^-1, octahedral
   splitting 20 300 cm^-1) in a crystal field: ten states. In exactly
   octahedral symmetry the t2g level splits into a quartet at -zeta/2 and a
   doublet at +zeta; the quartet has g = 0 and the doublet |g| = 2 (for
   g_s = 2; exactly (g_s - 2)/3 and (4 + g_s)/3, checked in the limit of
   large Delta_o, where mixing with e_g of order zeta/Delta_o vanishes). With
   an arbitrary low-symmetry distortion there are five Kramers doublets, each
   split linearly by a magnetic field.

What to expect
--------------
Degeneracies hold to 1e-9 of the level spacing; the time reverse of every
eigenvector is an orthogonal eigenvector of the same energy; the analytic spin-Hamiltonian
levels agree to machine precision; the octahedral spin-orbit levels agree to
the expected second-order correction zeta^2/Delta, about 1 cm^-1.

Units: section 2 is dimensionless (couplings of order 1). Sections 3 and 4
use GHz and cm^-1 as stated; magnetic field in tesla.
"""

# %%
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import constants as const

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)

rng = np.random.default_rng(1930)  # Kramers' theorem was published in 1930

SX = np.array([[0, 1], [1, 0]], complex) / 2  # spin-1/2 operators in units of hbar
SY = np.array([[0, -1j], [1j, 0]], complex) / 2
SZ = np.array([[1, 0], [0, -1]], complex) / 2
MU_B_CM = const.physical_constants["Bohr magneton in inverse meter per tesla"][0] / 100  # cm^-1 / T


# %% [markdown]
# ## 1. The antiunitary operator Theta = U K

# %%
def spin_matrices(s):
    """(Sx, Sy, Sz) for spin s in units of hbar; basis m = s, s-1, ..., -s."""
    dim = int(round(2 * s + 1))
    m = s - np.arange(dim)
    sp = np.zeros((dim, dim), complex)
    for c in range(1, dim):
        sp[c - 1, c] = np.sqrt(s * (s + 1) - m[c] * (m[c] + 1))
    return (sp + sp.conj().T) / 2, (sp - sp.conj().T) / 2j, np.diag(m).astype(complex)


def u_time_reversal(s):
    """U = exp(-i pi S_y) for spin s: the unitary part of Theta = U K."""
    _, sy, _ = spin_matrices(s)
    w, v = np.linalg.eigh(sy)
    return (v * np.exp(-1j * np.pi * w)) @ v.conj().T


def theta(u, psi):
    """Apply Theta = U K to a state vector."""
    return u @ psi.conj()


def kron_all(mats):
    """Tensor product of a list of matrices."""
    out = np.array([[1.0 + 0j]])
    for m in mats:
        out = np.kron(out, m)
    return out


def site_op(op, i, n):
    """Operator `op` acting on spin i of n spins-1/2."""
    return kron_all([op if k == i else np.eye(2) for k in range(n)])


for s in (0.5, 1.0, 1.5, 2.0, 2.5):
    u = u_time_reversal(s)
    # Theta^2 psi = U K U K psi = U U* psi, so Theta^2 = U U*
    sign = (-1) ** int(round(2 * s))
    assert np.allclose(u @ u.conj(), sign * np.eye(len(u)), atol=1e-12), "Theta^2 = (-1)^(2s)"
    for op in spin_matrices(s):  # Theta S Theta^-1 = U S* U^dagger = -S
        assert np.allclose(u @ op.conj() @ u.conj().T, -op, atol=1e-12)
    # antiunitarity: <Theta a | Theta b> = <b | a>
    a, b = (rng.normal(size=len(u)) + 1j * rng.normal(size=len(u)) for _ in range(2))
    assert abs(np.vdot(theta(u, a), theta(u, b)) - np.vdot(b, a)) < 1e-12
assert np.allclose(u_time_reversal(0.5), -1j * 2 * SY, atol=1e-12)  # U = -i sigma_y for spin 1/2
print("Theta = exp(-i pi S_y) K: Theta^2 = (-1)^(2s), Theta S Theta^-1 = -S, antiunitary: verified for s = 1/2 ... 5/2")


# %% [markdown]
# ## 2. Random T-invariant Hamiltonians of N spins-1/2

# %%
def random_t_even(n, scale=1.0):
    """Sum over pairs of J_ab S_i^a S_j^b with random real J_ab: even under T."""
    dim = 2**n
    h = np.zeros((dim, dim), complex)
    for i in range(n):
        for j in range(i + 1, n):
            jab = scale * rng.normal(size=(3, 3))
            for a, sa in enumerate((SX, SY, SZ)):
                for b, sb in enumerate((SX, SY, SZ)):
                    h += jab[a, b] * site_op(sa, i, n) @ site_op(sb, j, n)
    return h


def zeeman(n, bvec):
    """Sum over spins of B . S_i (T-odd)."""
    return sum(bvec[a] * site_op(s, i, n) for i in range(n) for a, s in enumerate((SX, SY, SZ)))


def min_gap(levels):
    """Smallest spacing between adjacent levels divided by the mean spacing."""
    d = np.diff(np.sort(levels))
    return d.min() / d.mean()


def pair_gap(levels):
    """Largest spacing within consecutive pairs (0,1), (2,3), ... over mean spacing."""
    e = np.sort(levels)
    return np.max(e[1::2] - e[0::2]) / np.diff(e).mean()


spectra = {}
print("\n N   Theta^2   largest gap inside pairs   smallest gap overall   (units of mean spacing)")
for n in (2, 3, 4, 5):
    h0 = random_t_even(n)
    u = kron_all([u_time_reversal(0.5)] * n)
    assert np.allclose(u @ u.conj(), (-1) ** n * np.eye(2**n))
    assert np.allclose(u @ h0.conj() @ u.conj().T, h0, atol=1e-12), "H must commute with Theta"
    e0 = np.linalg.eigvalsh(h0)
    spectra[n] = e0
    print(f" {n}    {(-1) ** n:+d}        {pair_gap(e0):.2e}                  {min_gap(e0):.2e}")
    if n % 2:
        assert pair_gap(e0) < 1e-9, "odd N: every level must be (at least) doubly degenerate"
        # the Kramers partner Theta|psi> of an eigenvector |psi> is orthogonal to it, is itself an
        # eigenvector with the same eigenvalue, and together with |psi> spans the whole doublet
        _, vec = np.linalg.eigh(h0)
        for lvl in range(0, 2**n, 2):  # one eigenvector from each doublet
            psi = vec[:, lvl]
            partner = theta(u, psi)
            assert abs(np.vdot(psi, partner)) < 1e-12, "<psi|Theta psi> = 0 when Theta^2 = -1"
            assert np.linalg.norm(h0 @ partner - e0[lvl] * partner) < 1e-10, "Theta|psi> must be an eigenvector, same E"
            span = np.column_stack([psi, partner, vec[:, lvl + 1]])
            assert np.linalg.matrix_rank(span, tol=1e-8) == 2, "|psi> and Theta|psi> span the doublet"
        # T-even perturbation: degeneracy survives.  T-odd (magnetic field): it does not.
        assert pair_gap(np.linalg.eigvalsh(h0 + 0.3 * random_t_even(n))) < 1e-9
        assert pair_gap(np.linalg.eigvalsh(h0 + 0.3 * zeeman(n, [0.3, -0.5, 0.8]))) > 1e-3
    else:
        assert min_gap(e0) > 1e-4, "even N: a generic Hamiltonian has no degeneracy"


# %% [markdown]
# ## 3. Zero-field splitting: S = 3/2 (ruby) against S = 1

# %%
def zfs(s, d, e):
    """H = D [S_z^2 - S(S+1)/3] + E (S_x^2 - S_y^2), same units as D and E."""
    sx, sy, sz = spin_matrices(s)
    return d * (sz @ sz - s * (s + 1) / 3 * np.eye(len(sz))) + e * (sx @ sx - sy @ sy)


D_RUBY = -5.745  # axial parameter D/h of Cr3+ in Al2O3, GHz (zero-field splitting 2|D| = 11.49 GHz)
ratios = np.linspace(0, 1 / 3, 41)  # rhombicity E/D, dimensionless (0 axial ... 1/3 fully rhombic)
lev32 = np.array([np.linalg.eigvalsh(zfs(1.5, D_RUBY, r * D_RUBY)) for r in ratios])
lev1 = np.array([np.linalg.eigvalsh(zfs(1.0, D_RUBY, r * D_RUBY)) for r in ratios])
for r, l32, l1 in zip(ratios, lev32, lev1):
    e = r * D_RUBY
    root = np.sqrt(D_RUBY**2 + 3 * e**2)
    assert np.allclose(l32, [-root, -root, root, root], atol=1e-10), "S=3/2: two Kramers doublets"
    assert np.allclose(l1, sorted([D_RUBY / 3 + e, D_RUBY / 3 - e, -2 * D_RUBY / 3]), atol=1e-10)
print(f"\nS = 3/2, D/h = {D_RUBY} GHz: zero-field splitting 2 sqrt(D^2 + 3E^2) = {2 * abs(D_RUBY):.2f} GHz at E = 0;"
      " both levels stay doubly degenerate for every E.")
print("S = 1: levels D/3 + E, D/3 - E, -2D/3: three singlets as soon as E is non-zero.")


# %% [markdown]
# ## 4. A 3d^1 ion with spin-orbit coupling in a crystal field
#
# Orbital basis |l=2, m>, m = 2..-2; spin basis up, down; product basis
# orbital x spin (dimension 10). The crystal field is built in the basis of
# real d orbitals, where a T-invariant potential is a real symmetric matrix.

# %%
ZETA = 154.0  # spin-orbit constant of Ti3+ (free ion), cm^-1
DELTA_O = 20300.0  # octahedral splitting of Ti(H2O)6 3+, cm^-1 (absorption near 493 nm)

LX, LY, LZ = spin_matrices(2.0)  # orbital angular momentum l = 2, units of hbar
I2, I5 = np.eye(2), np.eye(5)

# real d orbitals: row a holds the coefficients c_{a,m} of |a> = sum_m c_{a,m} |m>,
# in the basis m = 2, 1, 0, -1, -2 (Condon-Shortley phases)
r2 = 1 / np.sqrt(2)
REAL_D = np.array([
    [0, 0, 1, 0, 0],            # d_z2
    [r2, 0, 0, 0, r2],          # d_x2-y2
    [-1j * r2, 0, 0, 0, 1j * r2],  # d_xy
    [0, -r2, 0, r2, 0],         # d_xz
    [0, 1j * r2, 0, 1j * r2, 0],   # d_yz
], complex)
assert np.allclose(REAL_D @ REAL_D.conj().T, I5)

# orbital time reversal: Y_l^m* = (-1)^m Y_l^{-m}, so U_orb[-m, m] = (-1)^m
U_ORB = np.zeros((5, 5), complex)
for idx, m in enumerate((2, 1, 0, -1, -2)):
    U_ORB[4 - idx, idx] = (-1) ** m
for op in (LX, LY, LZ):
    assert np.allclose(U_ORB @ op.conj() @ U_ORB.conj().T, -op, atol=1e-12), "Theta L Theta^-1 = -L"
for row in REAL_D:  # a real orbital is its own time reverse: U_orb conj(c) = c
    assert np.allclose(U_ORB @ row.conj(), row, atol=1e-12)
U10 = np.kron(U_ORB, u_time_reversal(0.5))
assert np.allclose(U10 @ U10.conj(), -np.eye(10)), "one electron: Theta^2 = -1"


def crystal_field(v_real):
    """5x5 real symmetric matrix in the real-orbital basis -> operator in the |m> basis."""
    return REAL_D.T @ v_real @ REAL_D.conj()  # sum_ab |a> V_ab <b|


def h_ion(v_real, bvec=(0.0, 0.0, 0.0)):
    """Crystal field + zeta L.S + mu_B B.(L + g_s S), all in cm^-1; B in tesla."""
    g_s = 2.00232  # electron spin g-factor
    h = np.kron(crystal_field(v_real), I2)
    h += ZETA * sum(np.kron(l, s) for l, s in zip((LX, LY, LZ), (SX, SY, SZ)))
    h += MU_B_CM * sum(b * (np.kron(l, I2) + g_s * np.kron(I5, s))
                       for b, l, s in zip(bvec, (LX, LY, LZ), (SX, SY, SZ)))
    return h


V_OCT = np.diag([0.6, 0.6, -0.4, -0.4, -0.4]) * DELTA_O  # e_g at +0.6 Delta, t2g at -0.4 Delta
assert np.allclose(U10 @ h_ion(V_OCT).conj() @ U10.conj().T, h_ion(V_OCT), atol=1e-9)

# --- exactly octahedral: quartet at -zeta/2 and doublet at +zeta relative to t2g
e_oct = np.linalg.eigvalsh(h_ion(V_OCT)) + 0.4 * DELTA_O
second_order = ZETA**2 / DELTA_O  # size of the neglected t2g-eg mixing, cm^-1
print(f"\nOctahedral 3d^1, zeta = {ZETA} cm^-1, Delta_o = {DELTA_O} cm^-1 (energies relative to t2g):")
print("   numerical :", np.round(e_oct[:6], 3), " cm^-1")
print(f"   analytic  : quartet {-ZETA / 2:.1f}, doublet {ZETA:.1f}  (to within ~ zeta^2/Delta = {second_order:.2f} cm^-1)")
assert np.allclose(e_oct[:4], -ZETA / 2, atol=3 * second_order)
assert np.allclose(e_oct[4:6], ZETA, atol=3 * second_order)
assert np.ptp(e_oct[:4]) < 1e-8 and np.ptp(e_oct[4:6]) < 1e-8, "cubic symmetry: quartet and doublet exactly degenerate"

# --- g-factors in the octahedral limit: quartet g = 0, doublet |g| = 2
B_TEST = 1.0  # T
e_b = np.linalg.eigvalsh(h_ion(V_OCT, (0, 0, B_TEST)))
g_quartet = np.ptp(e_b[:4]) / (MU_B_CM * B_TEST)
g_doublet = (e_b[5] - e_b[4]) / (MU_B_CM * B_TEST)
print(f"   Zeeman splitting at 1 T: quartet spread/mu_B B = {g_quartet:.3f}, doublet g = {g_doublet:.3f}"
      "  (analytic 0 and 2, up to t2g-e_g mixing of order zeta/Delta_o)")
assert g_quartet < 0.08 and abs(g_doublet - 2) < 0.08  # corrections are of order zeta/Delta
# Limit Delta_o -> infinity (t2g-e_g mixing switched off), where the Lande formula for l_eff = 1 with
# L = -L_eff gives exactly: doublet |g| = (4 + g_s)/3, quartet g_J = (g_s - 2)/3, spread 3 g_J = g_s - 2.
# A weak field is used so that the second-order Zeeman mixing of quartet and doublet, of relative
# size mu_B B / zeta, is negligible.
G_S = 2.00232  # electron spin g-factor, as used in h_ion
B_WEAK = 0.01  # T
e_lim = np.linalg.eigvalsh(h_ion(1e4 * V_OCT, (0, 0, B_WEAK)))  # Delta_o = 2.03e8 cm^-1
g_quartet_lim = np.ptp(e_lim[:4]) / (MU_B_CM * B_WEAK)
g_doublet_lim = (e_lim[5] - e_lim[4]) / (MU_B_CM * B_WEAK)
print(f"   Delta_o x 1e4, B = {B_WEAK} T: quartet spread = {g_quartet_lim:.5f} (analytic g_s - 2 = {G_S - 2:.5f}),"
      f" doublet g = {g_doublet_lim:.5f} (analytic (4 + g_s)/3 = {(4 + G_S) / 3:.5f})")
assert abs(g_quartet_lim - (G_S - 2)) < 2e-4 and abs(g_doublet_lim - (4 + G_S) / 3) < 2e-4

# --- arbitrary low-symmetry distortion: five Kramers doublets
dist = rng.normal(size=(5, 5))
V_LOW = V_OCT + 1500.0 * (dist + dist.T) / 2  # distortion of order 1500 cm^-1, no symmetry at all
assert np.allclose(U10 @ h_ion(V_LOW).conj() @ U10.conj().T, h_ion(V_LOW), atol=1e-9)
e_low = np.linalg.eigvalsh(h_ion(V_LOW))
print("\nLow-symmetry field, B = 0: levels (cm^-1)", np.round(e_low - e_low[0], 2))
assert np.max(e_low[1::2] - e_low[0::2]) < 1e-8, "five Kramers doublets"
assert np.min(e_low[2::2] - e_low[1:-1:2]) > 10.0, "no other degeneracy survives"

fields = np.linspace(0, 10, 21)  # magnetic field along z, T
split = np.array([np.linalg.eigvalsh(h_ion(V_LOW, (0, 0, b)))[1::2] - np.linalg.eigvalsh(h_ion(V_LOW, (0, 0, b)))[0::2]
                  for b in fields])  # splitting of each doublet, cm^-1
g_eff = split[1] / (MU_B_CM * fields[1])  # effective g-factor of each doublet along z
print("   effective g-factors of the five doublets along z:", np.round(g_eff, 3))
lin = split[-1] / (g_eff * MU_B_CM * fields[-1])
assert np.allclose(lin, 1.0, atol=2e-2), "doublet splitting should be linear in B"
# reversing B gives the same spectrum (Theta maps H(B) to H(-B))
assert np.allclose(np.linalg.eigvalsh(h_ion(V_LOW, (0, 0, 3.0))), np.linalg.eigvalsh(h_ion(V_LOW, (0, 0, -3.0))), atol=1e-9)


# %% [markdown]
# ## 5. Figure

# %%
fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.2))

ax = axes[0]
for k, n in enumerate((2, 3, 4, 5)):
    e = spectra[n]
    e = (e - e.min()) / (e.max() - e.min())
    col = "#c44e52" if n % 2 else "#4c72b0"
    for val in e:
        ax.plot([k - 0.32, k + 0.32], [val, val], color=col, lw=1.2)
    ax.text(k, 1.06, f"{len(e)} states\n{len(np.unique(np.round(e, 9)))} levels", ha="center", fontsize=8)
ax.set_xticks(range(4))
ax.set_xticklabels([f"N = {n}" for n in (2, 3, 4, 5)])
ax.set_ylim(-0.03, 1.2)
ax.set_ylabel("energy (rescaled to 0–1)")
ax.set_title("Random T-invariant spin-½ Hamiltonians\nodd N (red): every level doubled", fontsize=10)

ax = axes[1]
for col in range(4):
    ax.plot(ratios, lev32[:, col], color="#c44e52", lw=2.5 if col in (0, 2) else 0, label="S = 3/2 (two doublets)" if col == 0 else None)
for col in range(3):
    ax.plot(ratios, lev1[:, col], color="#4c72b0", lw=1.3, ls="--", label="S = 1 (three singlets)" if col == 0 else None)
ax.set_xlabel("rhombicity E/D")
ax.set_ylabel("energy / h (GHz)")
ax.set_title("Zero-field levels, D/h = −5.745 GHz (ruby)\nlow symmetry cannot split a Kramers doublet", fontsize=10)
ax.legend(fontsize=8, loc="center left")

ax = axes[2]
for k in range(5):
    ax.plot(fields, split[:, k], lw=1.6, label=f"doublet {k + 1}: g = {g_eff[k]:.2f}")
ax.set_xlabel("magnetic field B (T)")
ax.set_ylabel("splitting of each doublet (cm$^{-1}$)")
ax.set_title("3d$^1$ ion, no spatial symmetry, with spin–orbit coupling\na T-odd field splits each doublet linearly", fontsize=10)
ax.legend(fontsize=8)
fig.tight_layout()
fig.savefig(FIG / "kramers_degeneracy.png", dpi=150, bbox_inches="tight")
plt.close(fig)
print("\nfigure saved:", FIG / "kramers_degeneracy.png")
