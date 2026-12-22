"""Zeeman and Stark effects in the n = 2 and n = 3 manifolds of hydrogen.

What it computes
----------------
Within a single shell n the script builds, in the uncoupled basis
|l, m_l, m_s>, the matrices of

  H_fs    fine structure: kinetic + Darwin terms (diagonal in l) plus
          xi_nl L.S / hbar^2 (eqs. 6.2, 6.4, 6.5),
  H_Z     Zeeman term mu_B B (L_z + g_s S_z)/hbar            (eq. 8.1),
  H_S     Stark term e E z                                   (eq. 8.5),

and diagonalises their sum.  All energies are handled as frequencies E/h.

Checks (all asserted)
---------------------
1. Zero field: eigenvalues equal the fine-structure formula (eq. 6.6) with
   degeneracy 2j+1 for each (l, j).
2. Weak magnetic field: shifts equal g_J m_j mu_B B with the Lande factor (eq. 8.3).
3. Strong magnetic field (Paschen-Back): energies approach
   mu_B B (m_l + 2 m_s) + <H_fs> (eq. 8.4).
4. Intermediate field: the l = 1, m_j = 1/2 pair follows the analytic 2x2 result.
5. Radial dipole integrals <n,l-1| r |n,l> = -(3/2) n sqrt(n^2 - l^2) a_0.
6. Linear Stark effect without spin: eigenvalues of z in shell n are
   (3/2) n k a_0 with integer k = -(n-1)..(n-1) and multiplicity n - |k| (eq. 8.6),
   the pattern predicted by the SO(4) structure of section 5.
7. n = 2 with fine structure and the measured Lamb shift: at low field the
   2S1/2-2P1/2 pair follows the two-level formula sqrt(L^2 + 12 (e a_0 E)^2),
   i.e. a quadratic Stark shift that turns linear once sqrt(3) e a_0 E >> L/2.

8. The operator identities behind the SO(4) symmetry (eqs. 5.3-5.5), applied
   to a generic test function and evaluated at a generic point with sympy:
   [H, A_z] = 0, A.L = 0, [L_x, A_y] = i hbar A_z,
   [A_x, A_y] = -2 m i hbar H L_z, and A^2 = 2 m H (L^2 + hbar^2) + m^2 gamma^2,
   where gamma = Z e^2/(4 pi eps0).

Approximations: infinite nuclear mass, g_s = 2 exactly, no hyperfine
structure, no diamagnetic term (its size is printed), no mixing between
different n.

Expected run time: about 10 seconds (most of it the symbolic check).
"""

# %%
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import constants as const
from scipy.integrate import quad
from scipy.special import eval_genlaguerre, factorial
import sympy as sp

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)

# %%
ALPHA = const.alpha  # fine-structure constant (dimensionless)
H = const.h  # Planck constant (J s)
EH_GHZ = const.physical_constants["Hartree energy"][0] / H / 1e9  # Hartree energy / h (GHz)
FS_UNIT = ALPHA**2 * EH_GHZ  # alpha^2 E_h / h (GHz)
MUB_GHZ_T = const.physical_constants["Bohr magneton in Hz/T"][0] / 1e9  # mu_B / h (GHz per tesla)
A0 = const.physical_constants["Bohr radius"][0]  # Bohr radius (m)
EA0_GHZ = const.e * A0 / H / 1e9  # e a_0 / h (GHz per V/m)
LAMB_2S_GHZ = 1.057845  # measured 2S1/2 - 2P1/2 Lamb shift (GHz), Lundeen and Pipkin 1981
B_AU = const.physical_constants["atomic unit of mag. flux density"][0]  # hbar/(e a_0^2) (T)
print(f"mu_B/h = {MUB_GHZ_T:.4f} GHz/T,  e a_0/h = {EA0_GHZ * 1e5:.4f} MHz per (V/cm),  alpha^2 E_h/h = {FS_UNIT:.2f} GHz")

# %% [markdown]
# ## Basis and operators
#
# States are labelled (l, m_l, m_s).  Angular-momentum matrices are in units of
# hbar; L.S = L_z S_z + (L_+ S_- + L_- S_+)/2.


# %%
def basis(n, spin=True):
    """List of (l, m_l, m_s) for shell n; m_s is omitted (set to 0) if spin=False."""
    out = []
    for l in range(n):
        for ml in range(-l, l + 1):
            for ms in ((0.5, -0.5) if spin else (0.0,)):
                out.append((l, ml, ms))
    return out


def R_nl(n, l, r):
    """Hydrogen radial function in atomic units (a_0^{-3/2}), eq. (4.6)."""
    rho = 2.0 * r / n
    norm = np.sqrt((2.0 / n) ** 3 * factorial(n - l - 1) / (2.0 * n * factorial(n + l)))
    return norm * np.exp(-rho / 2) * rho**l * eval_genlaguerre(n - l - 1, 2 * l + 1, rho)


def radial_dipole(n, l):
    """<n, l-1| r |n, l> in units of a_0, by quadrature."""
    val, _ = quad(lambda r: R_nl(n, l - 1, r) * R_nl(n, l, r) * r**3, 0, np.inf, epsabs=1e-13, epsrel=1e-12)
    return val


def z_matrix(n, spin=True):
    """Matrix of z/a_0 within shell n.

    <l+1, m| cos(theta) |l, m> = sqrt(((l+1)^2 - m^2) / ((2l+1)(2l+3))),
    diagonal in m_l and m_s, zero unless l changes by one (parity).
    """
    bas = basis(n, spin)
    Z = np.zeros((len(bas), len(bas)))
    rad = {l: radial_dipole(n, l) for l in range(1, n)}
    for a, (la, mla, msa) in enumerate(bas):
        for b, (lb, mlb, msb) in enumerate(bas):
            if mla == mlb and msa == msb and la == lb + 1:
                ang = np.sqrt(((lb + 1) ** 2 - mlb**2) / ((2 * lb + 1) * (2 * lb + 3)))
                Z[a, b] = Z[b, a] = rad[la] * ang
    return Z


def ls_matrix(n):
    """Matrix of L.S / hbar^2 within shell n (uncoupled basis)."""
    bas = basis(n)
    M = np.zeros((len(bas), len(bas)))
    idx = {s: i for i, s in enumerate(bas)}
    for (l, ml, ms), i in idx.items():
        M[i, i] = ml * ms
        # (1/2) L_+ S_- : raises m_l, lowers m_s
        if ml < l and ms == 0.5:
            jdx = idx[(l, ml + 1, -0.5)]
            M[jdx, i] = M[i, jdx] = 0.5 * np.sqrt(l * (l + 1) - ml * (ml + 1))
    return M


def fine_structure_matrix(n, lamb_shift=0.0):
    """H_fs / h in GHz within shell n; lamb_shift (GHz) is added to the S states by hand."""
    bas = basis(n)
    diag = np.zeros(len(bas))
    xi = np.zeros(len(bas))
    for i, (l, ml, ms) in enumerate(bas):
        e_n2 = 1.0 / (8 * n**4)  # E_n^2/(2 m c^2) in units of alpha^2 E_h
        kinetic = -e_n2 * (4 * n / (l + 0.5) - 3)
        darwin = e_n2 * 4 * n if l == 0 else 0.0
        diag[i] = (kinetic + darwin) * FS_UNIT + (lamb_shift if l == 0 else 0.0)
        xi[i] = FS_UNIT / (2 * n**3 * l * (l + 0.5) * (l + 1)) if l > 0 else 0.0
    return np.diag(diag) + np.sqrt(np.outer(xi, xi)) * ls_matrix(n)


def zeeman_diag(n, g_s=2.0):
    """Diagonal of (L_z + g_s S_z)/hbar within shell n."""
    return np.array([ml + g_s * ms for (l, ml, ms) in basis(n)])


def fs_formula(n, j):
    """Eq. (6.6) in GHz."""
    return -FS_UNIT / (2 * n**3) * (1.0 / (j + 0.5) - 3.0 / (4 * n))


def lande(l, j, s=0.5):
    """Lande g-factor for g_s = 2 (eq. 8.3)."""
    return 1.0 + (j * (j + 1) + s * (s + 1) - l * (l + 1)) / (2 * j * (j + 1))


# %% [markdown]
# ## 1-2. Zero field and weak field

# %%
for n in (2, 3):
    Hfs = fine_structure_matrix(n)
    ev = np.linalg.eigvalsh(Hfs)
    expect = sorted(fs_formula(n, j) for l in range(n) for j in ([0.5] if l == 0 else [l - 0.5, l + 0.5]) for _ in range(int(2 * j + 1)))
    assert np.allclose(ev, expect, atol=1e-9), f"zero-field levels wrong for n={n}"
    print(f"n={n}: zero-field levels (GHz):", np.unique(np.round(ev, 4)))

    B_weak = 1e-4  # magnetic flux density (T); mu_B B / h = 1.4 MHz << fine structure
    ev = np.linalg.eigvalsh(Hfs + np.diag(zeeman_diag(n)) * MUB_GHZ_T * B_weak)
    expect = sorted(
        fs_formula(n, j) + lande(l, j) * mj * MUB_GHZ_T * B_weak
        for l in range(n)
        for j in ([0.5] if l == 0 else [l - 0.5, l + 0.5])
        for mj in np.arange(-j, j + 1)
    )
    assert np.allclose(ev, expect, atol=5e-6), f"Lande pattern wrong for n={n}"
print("Weak-field Zeeman shifts match g_J m_j mu_B B for n = 2 and 3.")
print("  g_J: S1/2 = 2, P1/2 = 2/3, P3/2 = 4/3, D3/2 = 4/5, D5/2 = 6/5")
for (l, j), g in {(0, 0.5): 2, (1, 0.5): 2 / 3, (1, 1.5): 4 / 3, (2, 1.5): 4 / 5, (2, 2.5): 6 / 5}.items():
    assert abs(lande(l, j) - g) < 1e-12

# %% [markdown]
# ## 3-4. Strong and intermediate field

# %%
n = 2
Hfs = fine_structure_matrix(n)
B_strong = 20.0  # T; mu_B B / h = 280 GHz >> 11 GHz
ev = np.linalg.eigvalsh(Hfs + np.diag(zeeman_diag(n)) * MUB_GHZ_T * B_strong)
pb = np.sort(np.diag(Hfs) + zeeman_diag(n) * MUB_GHZ_T * B_strong)  # Paschen-Back, first order in H_fs
xi_2p = FS_UNIT / (2 * 8 * 1 * 1.5 * 2)  # spin-orbit constant of 2p (GHz)
tol = 2 * xi_2p**2 / (MUB_GHZ_T * B_strong)  # size of the neglected second-order term (GHz)
print(f"\nPaschen-Back at B = {B_strong} T: max deviation {np.max(np.abs(ev - pb)):.4f} GHz (allowed {tol:.4f})")
assert np.max(np.abs(ev - pb)) < tol

# Analytic 2x2 block: l = 1, m_j = +1/2, basis {|m_l=0, up>, |m_l=1, down>}
B_mid = 0.6  # T, comparable to the fine-structure crossover field
beta = MUB_GHZ_T * B_mid  # mu_B B / h (GHz)
kin_2p = -(1.0 / 128) * (4 * 2 / 1.5 - 3) * FS_UNIT  # kinetic correction of the 2p states (GHz)
pair = kin_2p + 0.5 * (beta - xi_2p / 2) + np.array([-1, 1]) * np.sqrt((0.5 * (beta + xi_2p / 2)) ** 2 + xi_2p**2 / 2)
ev = np.linalg.eigvalsh(Hfs + np.diag(zeeman_diag(2)) * beta)
for target in pair:
    assert np.min(np.abs(ev - target)) < 1e-9, "2x2 intermediate-field formula not reproduced"
print(f"Intermediate field B = {B_mid} T: analytic m_j = 1/2 pair {np.round(pair, 4)} GHz found in the spectrum.")
print(f"Crossover field xi-scale: (E(2P3/2)-E(2P1/2))/mu_B = {(fs_formula(2, 1.5) - fs_formula(2, 0.5)) / MUB_GHZ_T:.3f} T")

# Size of the neglected diamagnetic term e^2 B^2 <x^2+y^2>/(8 m) for 2s: <x^2+y^2> = (2/3)<r^2> = 28 a_0^2
dia = (B_strong / B_AU) ** 2 / 8 * 28 * EH_GHZ
print(f"Neglected diamagnetic shift of 2s at {B_strong} T: about {dia:.3f} GHz")

# %%
fig, ax = plt.subplots(figsize=(6.6, 4.6))
Bs = np.linspace(0, 2.0, 201)  # magnetic flux density (T)
levels = np.array([np.linalg.eigvalsh(Hfs + np.diag(zeeman_diag(2)) * MUB_GHZ_T * B) for B in Bs])
ax.plot(Bs, levels, "C0", lw=1)
ax.set_xlabel("magnetic flux density B (T)")
ax.set_ylabel("energy/h relative to the Bohr n = 2 level (GHz)")
ax.set_title("Hydrogen n = 2: Zeeman to Paschen-Back")
ax.text(0.02, fs_formula(2, 1.5) + 1.0, r"$j=3/2$", fontsize=9)
ax.text(0.02, fs_formula(2, 0.5) - 3.5, r"$j=1/2$ (2S, 2P)", fontsize=9)
fig.tight_layout()
fig.savefig(FIG / "zeeman_n2.png", dpi=150, bbox_inches="tight")
plt.close(fig)

# %% [markdown]
# ## 5-6. Linear Stark effect in a degenerate shell (no spin, no fine structure)

# %%
for n in (2, 3, 4):
    for l in range(1, n):
        exact = -1.5 * n * np.sqrt(n**2 - l**2)
        assert abs(radial_dipole(n, l) - exact) < 1e-9, (n, l)
    Z = z_matrix(n, spin=False)
    ev = np.linalg.eigvalsh(Z)
    expect = sorted(1.5 * n * k for k in range(-(n - 1), n) for _ in range(n - abs(k)))
    assert np.allclose(ev, expect, atol=1e-9), f"Stark pattern wrong for n={n}"
    vals, counts = np.unique(np.round(ev, 6) + 0.0, return_counts=True)
    print(f"n={n}: eigenvalues of z/a_0: {vals}, multiplicities {counts}")
print("Radial integrals equal -(3/2) n sqrt(n^2 - l^2) a_0; z has eigenvalues (3/2) n k a_0.")

E_field = 1e5  # electric field (V/m) = 1 kV/cm
print(f"At E = 1 kV/cm: 3 e a_0 E / h = {3 * EA0_GHZ * E_field:.3f} GHz  (n = 2 linear Stark shift)")

# %% [markdown]
# ## 7. n = 2 with fine structure and Lamb shift
#
# In real hydrogen 2S1/2 lies 1058 MHz above 2P1/2, so the Stark effect starts
# quadratic.  The coupling between 2S1/2 and 2P1/2 with the same m_j is
# sqrt(3) e a_0 E; between 2S1/2 and 2P3/2 it is sqrt(6) e a_0 E.

# %%
H0 = fine_structure_matrix(2, lamb_shift=LAMB_2S_GHZ)
Z2 = z_matrix(2)
E_low = 1e3  # V/m = 10 V/cm
ev = np.linalg.eigvalsh(H0 + EA0_GHZ * E_low * Z2)
gap_numeric = ev[3] - ev[0]  # 2S1/2 (upper pair) minus 2P1/2 (lower pair)
gap_two_level = np.sqrt(LAMB_2S_GHZ**2 + 12 * (EA0_GHZ * E_low) ** 2)
# 2P3/2 lies 9.9 GHz above 2S1/2 and pushes it down by 6 (e a_0 E)^2 / (that interval)
p32_push = 6 * (EA0_GHZ * E_low) ** 2 / (fs_formula(2, 1.5) - fs_formula(2, 0.5) - LAMB_2S_GHZ)
print(f"\nE = 10 V/cm: 2S1/2-2P1/2 gap numeric {gap_numeric * 1e3:.4f} MHz;")
print(f"  two-level formula {gap_two_level * 1e3:.4f} MHz, minus 2P3/2 repulsion {p32_push * 1e3:.4f} MHz = {(gap_two_level - p32_push) * 1e3:.4f} MHz")
assert abs(gap_numeric - (gap_two_level - p32_push)) < 1e-5 * gap_two_level
E_cross = LAMB_2S_GHZ / (2 * np.sqrt(3) * EA0_GHZ)  # field where sqrt(3) e a0 E = L/2 (V/m)
print(f"Quadratic-to-linear crossover field L/(2 sqrt(3) e a_0) = {E_cross / 100:.0f} V/cm")

fig, axes = plt.subplots(1, 2, figsize=(11, 4.4))
Es = np.linspace(0, 5e5, 251)  # electric field (V/m), up to 5 kV/cm
lv = np.array([np.linalg.eigvalsh(H0 + EA0_GHZ * E * Z2) for E in Es])
axes[0].plot(Es / 1e5, lv, "C0", lw=1)
axes[0].set_xlabel(r"electric field $\mathcal{E}$ (kV/cm)")
axes[0].set_ylabel("energy/h relative to the Bohr n = 2 level (GHz)")
axes[0].set_title("n = 2 with fine structure and Lamb shift")
Z3 = z_matrix(3, spin=False)
lv3 = np.array([np.linalg.eigvalsh(EA0_GHZ * E * Z3) for E in Es])
axes[1].plot(Es / 1e5, lv3, "C1", lw=1)
axes[1].set_xlabel(r"electric field $\mathcal{E}$ (kV/cm)")
axes[1].set_ylabel("energy/h (GHz)")
axes[1].set_title(r"n = 3, degenerate shell: $\frac{3}{2}n\,k\,ea_0\mathcal{E}$, $k=-2..2$")
fig.tight_layout()
fig.savefig(FIG / "stark_n2_n3.png", dpi=150, bbox_inches="tight")
plt.close(fig)

# %% [markdown]
# ## 8. The Runge-Lenz identities, checked symbolically
#
# The operators act on an arbitrary smooth test function f(x, y, z) by exact
# differentiation.  Proving the identities for all f would need a symbolic
# simplification that is slow; instead both sides are evaluated in exact
# rational arithmetic at a generic point, for generic values of hbar, m and gamma.
# An identity between differential operators that held only by accident at one
# generic point for one generic function would be a miracle.

# %%
xs, ys, zs = sp.symbols("x y z", real=True)
HB, MS, KS = sp.Rational(7, 5), sp.Rational(3, 2), sp.Rational(5, 7)  # hbar, mass, gamma = Z e^2/(4 pi eps0); arbitrary units
rs = sp.sqrt(xs**2 + ys**2 + zs**2)
XS = [xs, ys, zs]


def p_op(i, f):
    """Momentum component p_i = -i hbar d/dx_i."""
    return -sp.I * HB * sp.diff(f, XS[i])


def L_op(i, f):
    """Orbital angular momentum component L_i = (r x p)_i."""
    j, k = (i + 1) % 3, (i + 2) % 3
    return XS[j] * p_op(k, f) - XS[k] * p_op(j, f)


def H_op(f):
    """Coulomb Hamiltonian p^2/2m - gamma/r."""
    return -(HB**2) / (2 * MS) * sum(sp.diff(f, q, 2) for q in XS) - KS / rs * f


def A_op(i, f):
    """Runge-Lenz component A_i = (p x L - L x p)_i / 2 - m gamma x_i / r  (eq. 5.2)."""
    j, k = (i + 1) % 3, (i + 2) % 3
    p_cross_L = p_op(j, L_op(k, f)) - p_op(k, L_op(j, f))
    L_cross_p = L_op(j, p_op(k, f)) - L_op(k, p_op(j, f))
    return sp.Rational(1, 2) * (p_cross_L - L_cross_p) - MS * KS * XS[i] / rs * f


f_test = sp.exp(-sp.Rational(2, 3) * xs**2 - ys**2 / 2 - zs**2 / 3 + xs * ys / 5) * (1 + xs * ys + zs**2 + xs * ys * zs + sp.I * ys)
point = {xs: sp.Rational(3, 10), ys: -sp.Rational(7, 10), zs: sp.Rational(11, 10)}


def value(expr):
    """Evaluate a symbolic expression at the test point to 30 digits."""
    return complex(expr.subs(point).evalf(30))


Hf = H_op(f_test)
checks = {
    "[H, A_z] = 0": (H_op(A_op(2, f_test)) - A_op(2, Hf), H_op(A_op(2, f_test))),
    "A.L = 0": (sum(A_op(i, L_op(i, f_test)) for i in range(3)), A_op(0, L_op(0, f_test))),
    "[L_x, A_y] = i hbar A_z": (
        L_op(0, A_op(1, f_test)) - A_op(1, L_op(0, f_test)) - sp.I * HB * A_op(2, f_test),
        A_op(2, f_test),
    ),
    "[A_x, A_y] = -2 m i hbar H L_z": (
        A_op(0, A_op(1, f_test)) - A_op(1, A_op(0, f_test)) + 2 * MS * sp.I * HB * H_op(L_op(2, f_test)),
        H_op(L_op(2, f_test)),
    ),
    "A^2 = 2mH(L^2 + hbar^2) + m^2 gamma^2": (
        sum(A_op(i, A_op(i, f_test)) for i in range(3))
        - 2 * MS * H_op(sum(L_op(i, L_op(i, f_test)) for i in range(3)) + HB**2 * f_test)
        - MS**2 * KS**2 * f_test,
        MS**2 * KS**2 * f_test,
    ),
}
print("\nRunge-Lenz identities at a generic point (residual / scale):")
for name, (residual, scale) in checks.items():
    ratio = abs(value(residual)) / abs(value(scale))
    print(f"  {name:40s} {ratio:.1e}")
    assert ratio < 1e-20, name

print("\nAll checks passed.")
