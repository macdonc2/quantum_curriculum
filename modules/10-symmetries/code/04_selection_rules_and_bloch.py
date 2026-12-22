"""
Module 10, script 4: selection rules from numerical matrix elements. The
Wigner-Eckart theorem for SO(3) and for the octahedral group, and Bloch's
theorem as the representation theory of translations.

What it computes
----------------
1. Electric-dipole matrix elements <n'l'm'| r_q |n l m> of hydrogen by
   numerical quadrature, for every m', q, m. Checks:
     - the selection rules l' = l +- 1 (parity and triangle rule), m' = m + q;
     - the Wigner-Eckart theorem, README eq. (5.3): each non-zero element
       divided by (-1)^(l'-m') (l' 1 l; -m' q m) gives the SAME number, the
       reduced matrix element, equal to
       (-1)^l' sqrt((2l'+1)(2l+1)) (l' 1 l; 0 0 0) * (radial integral);
     - the consequence that the total decay rate is the same for every m;
     - the 2p -> 1s radial integral 2^7 sqrt(6) / 3^5 a0 and the 2p lifetime
       1.596 ns (README Worked example 5).
2. The same theorem for a finite group, README eqs (5.2), (5.4), (5.5). Shells
   l = 0 ... 4 are split by a cubic field into levels labelled by irreps of
   the octahedral group O (with parity (-1)^l). For every pair of levels the
   block of dipole matrix elements <a i'| x_c |b i> is computed and compared
   with the group-theoretical count
       n = (1/|G|) sum_g chi_a(g)* chi_vec(g) chi_b(g),
   the number of independent reduced matrix elements. n = 0 means forbidden.
   The block is shown to be invariant under the group and the invariant
   subspace to have dimension n (this is the proof of the theorem, done
   numerically). Expect: d(e_g) <-> f(a_2u) is forbidden although l changes
   by one, and every d <-> d element vanishes by parity (Laporte's rule).
3. An electron on a ring of N = 12 cells of a periodic potential with no
   inversion centre (a = 4 angstrom). The translation operator commutes with
   H; the projectors of README eq. (4.5) onto the N irreducible
   representations of the translation group block-diagonalise H, and each
   eigenvector obeys Bloch's condition README eq. (8.1). Checks: the
   free-particle dispersion of the grid; the nearly-free-electron gap
   2|V_G|; E_n(k) = E_n(-k) from time reversal although V(x) != V(-x); a
   magnetic flux through the ring breaks E(k) = E(-k), shifts k by
   (2 pi/L)(Phi/Phi_0), and returns the spectrum exactly at Phi = Phi_0 = h/e
   (README section 7); the Green's function (z - H)^-1 is symmetric under
   exchange of source and receiver without flux and with an absorbing
   potential, and obeys G(x, x'; Phi) = G(x', x; -Phi) with flux (README
   eq. (3.7)); a perturbation cos(q0 x) connects k only to k +- q0 modulo a
   reciprocal-lattice vector (README eq. (8.2)).

Units: hydrogen in bohr radii and seconds; ring in angstrom and eV.
"""

# %%
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import sympy as sp
from scipy import constants as const
from scipy.integrate import quad
from scipy.special import sph_harm_y
from sympy.physics.hydrogen import R_nl
from sympy.physics.wigner import wigner_3j

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)

rng = np.random.default_rng(1931)  # Wigner's book on group theory appeared in 1931

# quadrature on the unit sphere: Gauss-Legendre in cos(theta), uniform in phi.
# Exact for polynomials of degree < 2*NTH in cos(theta) and Fourier orders |m| < NPH.
NTH, NPH = 20, 40
_x, _w = np.polynomial.legendre.leggauss(NTH)
_phi = np.arange(NPH) * 2 * np.pi / NPH
THETA, PHI = np.meshgrid(np.arccos(_x), _phi, indexing="ij")  # polar and azimuthal angles, rad
WEIGHT = np.outer(_w, np.full(NPH, 2 * np.pi / NPH))  # solid-angle weights, sr
NX, NY, NZ = np.sin(THETA) * np.cos(PHI), np.sin(THETA) * np.sin(PHI), np.cos(THETA)  # unit vector


def ylm(l):
    """Array [m index, theta, phi] of Y_l^m on the grid, m = l, l-1, ..., -l."""
    return np.array([sph_harm_y(l, m, THETA, PHI) for m in range(l, -l - 1, -1)])


def angular_matrix(lp, f, l):
    """Matrix <lp m'| f(theta, phi) |l m> by quadrature; rows m' = lp..-lp, columns m = l..-l."""
    return np.einsum("atp,tp,btp->ab", ylm(lp).conj(), WEIGHT * f, ylm(l))


# %% [markdown]
# ## 1. Hydrogen: selection rules and the Wigner-Eckart theorem for SO(3)

# %%
_r = sp.symbols("r", positive=True)


def radial_integral(n2, l2, n1, l1):
    """Integral of R_{n2 l2}(r) r R_{n1 l1}(r) r^2 dr in bohr radii: numerical and exact."""
    expr = R_nl(n2, l2, _r, 1) * R_nl(n1, l1, _r, 1) * _r**3
    f = sp.lambdify(_r, expr, "numpy")
    numeric, _ = quad(f, 0, np.inf, epsabs=1e-13, epsrel=1e-13)
    exact = sp.integrate(expr, (_r, 0, sp.oo))
    assert abs(numeric - float(exact)) < 1e-9
    return numeric, exact


# spherical components of the unit vector: n_q = sqrt(4 pi / 3) Y_1^q, q = +1, 0, -1
N_SPH = {q: np.sqrt(4 * np.pi / 3) * sph_harm_y(1, q, THETA, PHI) for q in (1, 0, -1)}

print("Hydrogen dipole matrix elements <n'l'm'| r_q |nlm> (units of a0)")
print("  transition   radial integral   reduced element <n'l'||r||nl>: numerical (spread)   analytic")
reduced = {}
for (n2, l2), (n1, l1) in (((1, 0), (2, 1)), ((2, 0), (3, 1)), ((2, 1), (3, 0)), ((2, 1), (3, 2)),
                           ((1, 0), (2, 0)), ((1, 0), (3, 2)), ((2, 1), (3, 1)), ((2, 0), (3, 2))):
    rad, rad_exact = radial_integral(n2, l2, n1, l1)
    ratios, total_by_m = [], np.zeros(2 * l1 + 1)
    for q in (1, 0, -1):
        block = rad * angular_matrix(l2, N_SPH[q], l1)  # <n2 l2 m'| r_q |n1 l1 m>
        for i, mp in enumerate(range(l2, -l2 - 1, -1)):
            for j, m in enumerate(range(l1, -l1 - 1, -1)):
                three_j = float(wigner_3j(l2, 1, l1, -mp, q, m))
                if abs(three_j) < 1e-14:  # m' != m + q or triangle rule: the element must vanish
                    assert abs(block[i, j]) < 1e-12, "selection rule violated"
                else:  # README eq. (5.3)
                    ratios.append(block[i, j] / ((-1) ** (l2 - mp) * three_j))
                total_by_m[j] += abs(block[i, j]) ** 2
    tag = f"  {n1}{'spdf'[l1]} -> {n2}{'spdf'[l2]}"
    if abs(l2 - l1) != 1:
        # Delta l = 0 passes the triangle rule but fails parity: the REDUCED element is zero.
        # Delta l = 2 fails the triangle rule. Either way every element vanishes,
        # although the radial integral does not.
        assert np.allclose(total_by_m, 0, atol=1e-20), "forbidden transition must vanish identically"
        why = "parity" if l2 == l1 else "triangle rule"
        print(f"{tag}       {rad:+.6f}          forbidden by {why}: all {3 * (2 * l1 + 1) * (2 * l2 + 1)}"
              f" elements vanish")
        continue
    ratios = np.array(ratios)
    analytic = (-1) ** l2 * np.sqrt((2 * l2 + 1) * (2 * l1 + 1)) * float(wigner_3j(l2, 1, l1, 0, 0, 0)) * rad
    assert np.allclose(ratios.imag, 0, atol=1e-12) and np.ptp(ratios.real) < 1e-10, "ratios must all be equal"
    assert abs(ratios.real.mean() - analytic) < 1e-10
    # sum over q and m' of |<...>|^2 is the same for every initial m: |reduced|^2 / (2 l1 + 1)
    assert np.allclose(total_by_m, analytic**2 / (2 * l1 + 1), atol=1e-10), "decay rate must not depend on m"
    reduced[(n2, l2, n1, l1)] = (analytic, rad, rad_exact)
    print(f"{tag}       {rad:+.6f}          {ratios.real.mean():+.6f} ({np.ptp(ratios.real):.0e}) from "
          f"{len(ratios)} non-zero elements   {analytic:+.6f}")

# 2p -> 1s: closed forms and the lifetime
_, rad_21, rad_21_exact = reduced[(1, 0, 2, 1)]
assert sp.simplify(rad_21_exact - sp.Integer(2) ** 7 * sp.sqrt(6) / 3**5) == 0
z_21 = rad_21 / np.sqrt(3)  # <1s| z |2p, m=0>
assert abs(z_21 - 2**7 * np.sqrt(2) / 3**5) < 1e-12
A0 = const.physical_constants["Bohr radius"][0]  # m
E_H = const.physical_constants["Hartree energy"][0]  # J
MU_RATIO = 1 / (1 + const.m_e / const.m_p)  # reduced mass / electron mass: energies scale by it, lengths by its inverse
omega_21 = 0.375 * E_H * MU_RATIO / const.hbar  # Lyman-alpha angular frequency, rad/s
# A = (4 alpha omega^3 / 3 c^2) sum_{q, m'} |<1s m'| r_q |2p m>|^2, and the sum is rad^2 / 3
rate_21 = 4 * const.alpha * omega_21**3 / (3 * const.c**2) * (rad_21 * A0 / MU_RATIO) ** 2 / 3  # s^-1
print(f"\n<1s|z|2p0> = {z_21:.6f} a0 = 2^7 sqrt(2)/3^5 a0;  A(2p->1s) = {rate_21:.4e} s^-1,"
      f" lifetime {1e9 / rate_21:.3f} ns")
assert abs(rate_21 - 6.2649e8) / 6.2649e8 < 2e-4, "2p decay rate should be 6.2649e8 s^-1"


# %% [markdown]
# ## 2. The octahedral group: which dipole transitions survive in a cubic field

# %%
def rot(axis, angle):
    """Proper rotation matrix about `axis` by `angle` (rad)."""
    n = np.asarray(axis, float) / np.linalg.norm(axis)
    kx = np.array([[0, -n[2], n[1]], [n[2], 0, -n[0]], [-n[1], n[0], 0]])
    return np.eye(3) + np.sin(angle) * kx + (1 - np.cos(angle)) * kx @ kx


def close_group(generators):
    """All products of the generators (list of 3x3 matrices)."""
    elems, frontier = [np.eye(3)], [np.eye(3)]
    while frontier:
        new = []
        for a in frontier:
            for g in generators:
                c = g @ a
                if not any(np.allclose(c, e, atol=1e-8) for e in elems):
                    elems.append(c)
                    new.append(c)
        frontier = new
    return elems


O_GROUP = close_group([rot([0, 0, 1], np.pi / 2), rot([1, 1, 1], 2 * np.pi / 3)])
assert len(O_GROUP) == 24
XYZ = np.stack([NX, NY, NZ], axis=-1)  # unit vectors on the grid


def rep_l(l, g):
    """(2l+1)-dimensional unitary matrix of the rotation g: (U(g) f)(n) = f(g^-1 n)."""
    back = XYZ @ g  # rows are g^T n = g^-1 n
    th, ph = np.arccos(np.clip(back[..., 2], -1, 1)), np.arctan2(back[..., 1], back[..., 0])
    rotated = np.array([sph_harm_y(l, m, th, ph) for m in range(l, -l - 1, -1)])
    return np.einsum("atp,tp,btp->ab", ylm(l).conj(), WEIGHT, rotated)


def angle_of(g):
    """Rotation angle (rad) of a proper rotation matrix."""
    return np.arccos(np.clip((np.trace(g) - 1) / 2, -1, 1))


# cubic field: the two lowest cubic invariants beyond the sphere, x^4+y^4+z^4 and x^2 y^2 z^2
V_CUBIC = NX**4 + NY**4 + NZ**4 + 2.7 * NX**2 * NY**2 * NZ**2  # dimensionless

O_IRREP = {(1, 1): "A1", (1, -1): "A2", (2, 0): "E", (3, 1): "T1", (3, -1): "T2"}  # (dimension, chi(C4))
C4 = rot([0, 0, 1], np.pi / 2)
EXPECTED = {0: ["A1"], 1: ["T1"], 2: ["E", "T2"], 3: ["A2", "T1", "T2"], 4: ["A1", "E", "T1", "T2"]}

levels = []  # one entry per crystal-field level: dict(l, name, basis (columns in the |l m> basis), reps)
for l in range(5):
    reps = [rep_l(l, g) for g in O_GROUP]
    for g, d in zip(O_GROUP, reps):  # the representation is unitary and has the character of README eq. (4.6)
        assert np.allclose(d @ d.conj().T, np.eye(2 * l + 1), atol=1e-9)
        phi = angle_of(g)
        assert abs(np.trace(d) - sum(np.cos(m * phi) for m in range(-l, l + 1))) < 1e-9
    h = angular_matrix(l, V_CUBIC, l)
    assert all(np.allclose(d @ h, h @ d, atol=1e-9) for d in reps), "cubic field must commute with O"
    w, v = np.linalg.eigh(h)
    edges = [0] + [i for i in range(1, len(w)) if w[i] - w[i - 1] > 1e-8] + [len(w)]
    found = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        basis = v[:, lo:hi]
        small = [basis.conj().T @ d @ basis for d in reps]  # irreducible matrices D_a(g)
        chi = np.array([np.trace(s) for s in small])
        assert abs(np.sum(np.abs(chi) ** 2) / 24 - 1) < 1e-9, "each level must be a single irrep, eq. (4.2)"
        name = O_IRREP[(hi - lo, int(round(np.trace(basis.conj().T @ rep_l(l, C4) @ basis).real)))]
        found.append(name)
        levels.append(dict(l=l, name=name + ("g" if l % 2 == 0 else "u"), basis=basis, reps=small, chi=chi,
                           shell="spdfg"[l]))
    assert sorted(found) == EXPECTED[l], (l, found)
print("\nCubic-field levels: " + ";  ".join(f"{'spdfg'[l]}: " + " + ".join(EXPECTED[l]) for l in range(5)))

CHI_VEC = np.array([np.trace(g) for g in O_GROUP])  # character of the vector representation (T1) on O
DIPOLE = {(lp, l): [angular_matrix(lp, comp, l) for comp in (NX, NY, NZ)] for lp in range(5) for l in range(5)}

nlev = len(levels)
norm = np.zeros((nlev, nlev))  # Frobenius norm of each block of dipole matrix elements
count = np.zeros((nlev, nlev), int)  # number of independent reduced matrix elements predicted
for ia, a in enumerate(levels):
    for ib, b in enumerate(levels):
        block = np.array([a["basis"].conj().T @ comp @ b["basis"] for comp in DIPOLE[(a["l"], b["l"])]])
        norm[ia, ib] = np.linalg.norm(block)
        parity_ok = (a["l"] + b["l"]) % 2 == 1  # the vector is odd: g <-> u only
        n_o = np.sum(a["chi"].conj() * CHI_VEC * b["chi"]).real / 24  # multiplicity in O
        count[ia, ib] = int(round(n_o)) if parity_ok else 0
        # (i) invariance of the block, README eq. (5.5):
        #     M[c,i',i] = sum_{d,j',j} g[d,c] D_a[j',i']* D_b[j,i] M[d,j',j]   for every g
        for g, da, db in zip(O_GROUP, a["reps"], b["reps"]):
            moved = np.einsum("dc,ji,lk,djl->cik", g, da.conj(), db, block)
            assert np.allclose(moved, block, atol=1e-9), "block must be an invariant tensor"
        # (ii) dimension of the invariant subspace = trace of the group-average projector
        dim = np.sum([np.trace(g) * np.trace(da).conj() * np.trace(db)
                      for g, da, db in zip(O_GROUP, a["reps"], b["reps"])]).real / 24
        assert abs(dim - n_o) < 1e-9
        # (iii) selection rule: the block vanishes if n = 0.  Shells are single l, so a block with n > 0
        # may still vanish when the SO(3) triangle rule |l' - l| = 1 forbids it.
        if count[ia, ib] == 0:
            assert norm[ia, ib] < 1e-9, f"{a['shell']}{a['name']} <-> {b['shell']}{b['name']} should vanish"
        elif abs(a["l"] - b["l"]) == 1:
            assert norm[ia, ib] > 1e-3, f"{a['shell']}{a['name']} <-> {b['shell']}{b['name']} should be allowed"
assert np.all(count <= 1), "the vector representation of O gives at most one reduced matrix element"
names = [f"{lv['shell']} {lv['name']}" for lv in levels]
forbidden_dl1 = [(names[i], names[j]) for i in range(nlev) for j in range(i) if count[i, j] == 0
                 and abs(levels[i]["l"] - levels[j]["l"]) == 1]
print("Pairs with Delta l = 1 that the cubic group nevertheless forbids:")
for pair in forbidden_dl1:
    print(f"   {pair[1]:7s} <-> {pair[0]}")
assert ("f A2u", "d Eg") in forbidden_dl1
dd = [norm[i, j] for i in range(nlev) for j in range(nlev) if levels[i]["l"] == levels[j]["l"] == 2]
assert max(dd) < 1e-12, "d-d dipole elements vanish by parity (Laporte)"
print(f"Largest d-d dipole matrix element: {max(dd):.1e} (Laporte's rule)")


# %% [markdown]
# ## 3. Bloch's theorem as representation theory: an electron on a ring

# %%
HB2_2M = const.hbar**2 / (2 * const.m_e) / const.e * 1e20  # hbar^2 / 2 m_e, eV angstrom^2 (3.81)
A_LAT = 4.0  # lattice constant, angstrom
N_CELL, M_PTS = 12, 16  # number of cells on the ring; grid points per cell
N_TOT = N_CELL * M_PTS
H_GRID = A_LAT / M_PTS  # grid spacing, angstrom
L_RING = N_CELL * A_LAT  # circumference, angstrom
X = np.arange(N_TOT) * H_GRID  # grid coordinates, angstrom
T_HOP = HB2_2M / H_GRID**2  # finite-difference hopping energy, eV


def hamiltonian(v1, v2, flux=0.0):
    """H = p^2/2m + V on the ring, second-order finite differences, in eV.

    V = v1 cos(G x) + v2 cos(2 G x + 1.0), G = 2 pi / a: no inversion centre when v2 != 0.
    flux: magnetic flux through the ring in units of Phi_0 = h/e, entering as a
    Peierls phase exp(i 2 pi flux h / L) on each bond (uniform tangential vector potential).
    """
    g = 2 * np.pi / A_LAT
    v = v1 * np.cos(g * X) + v2 * np.cos(2 * g * X + 1.0)
    hop = -T_HOP * np.exp(2j * np.pi * flux * H_GRID / L_RING)  # element <j+1| H |j>
    h = np.diag(2 * T_HOP + v).astype(complex)
    idx = np.arange(N_TOT)
    h[(idx + 1) % N_TOT, idx] += hop
    h[idx, (idx + 1) % N_TOT] += np.conj(hop)
    return h


# translation by one lattice constant: (T psi)(x) = psi(x - a)
T_OP = np.zeros((N_TOT, N_TOT))
T_OP[(np.arange(N_TOT) + M_PTS) % N_TOT, np.arange(N_TOT)] = 1.0
T_POW = [np.linalg.matrix_power(T_OP, n) for n in range(N_CELL)]
K_INT = np.arange(N_CELL)  # irreps of the translation group Z_N: k = 2 pi j / (N a), j = 0..N-1
# projector onto irrep k, README eq. (4.5): characters chi_k(T^n) = exp(-i k n a)
PROJ = [sum(np.exp(2j * np.pi * j * n / N_CELL) * T_POW[n] for n in range(N_CELL)) / N_CELL for j in K_INT]
for j in K_INT:
    assert np.allclose(PROJ[j] @ PROJ[j], PROJ[j], atol=1e-12) and abs(np.trace(PROJ[j]).real - M_PTS) < 1e-9
    assert np.allclose(PROJ[j] @ PROJ[(j + 1) % N_CELL], 0, atol=1e-12)
assert np.allclose(sum(PROJ), np.eye(N_TOT), atol=1e-12)


def bands(h):
    """Block-diagonalise h with the projectors: E[j, n] (eV) and Bloch vectors vec[j][:, n]."""
    assert np.allclose(h @ T_OP, T_OP @ h, atol=1e-12), "H must commute with the lattice translation"
    energies, vectors = [], []
    for j in K_INT:
        w, v = np.linalg.eigh(PROJ[j] @ h @ PROJ[j])
        # the projector has rank M_PTS: its range carries the M_PTS non-trivial eigenvalues
        keep = np.argsort(np.linalg.norm(PROJ[j] @ v, axis=0))[-M_PTS:]
        keep = keep[np.argsort(w[keep])]
        energies.append(w[keep])
        vectors.append(v[:, keep])
    return np.array(energies), vectors


V1, V2 = 2.0, 1.0  # Fourier amplitudes of the potential, eV
h0 = hamiltonian(V1, V2)
assert np.allclose(h0.imag, 0), "no flux: H is real (time-reversal invariant)"
e_k, vec_k = bands(h0)
assert np.allclose(np.sort(e_k.ravel()), np.linalg.eigvalsh(h0), atol=1e-9), "the blocks exhaust the spectrum"
for j in K_INT:  # Bloch's condition, README eq. (8.1): psi(x + a) = exp(i k a) psi(x)
    psi = vec_k[j][:, 0]
    assert np.allclose(np.roll(psi, -M_PTS), np.exp(2j * np.pi * j / N_CELL) * psi, atol=1e-9)
# time reversal: E_n(k) = E_n(-k) although the potential has no inversion centre
assert np.allclose(e_k, e_k[(-K_INT) % N_CELL], atol=1e-9)
v_asym = V1 * np.cos(2 * np.pi * X / A_LAT) + V2 * np.cos(4 * np.pi * X / A_LAT + 1.0)
assert min(np.max(np.abs(v_asym - np.roll(v_asym[::-1], s))) for s in range(N_TOT)) > 0.1, "V has no inversion centre"
print(f"\nRing of {N_CELL} cells, a = {A_LAT} A: H commutes with T; {N_CELL} blocks of {M_PTS}; Bloch condition holds;")
print("   E_n(k) = E_n(-k) to 1e-9 eV although V(x) has no inversion centre (time reversal).")

# free particle on the grid: E = 2 t (1 - cos(kappa h)), kappa = 2 pi s / L
e_free, _ = bands(hamiltonian(0.0, 0.0))
kappa = 2 * np.pi * np.fft.fftfreq(N_TOT, d=H_GRID)  # all wavenumbers on the ring, rad/angstrom
assert np.allclose(np.sort(e_free.ravel()), np.sort(2 * T_HOP * (1 - np.cos(kappa * H_GRID))), atol=1e-9)
# nearly-free-electron gap at the zone boundary: 2 |V_G| = v1 for a weak potential v1 cos(G x)
V_WEAK = 0.2  # eV
e_weak, _ = bands(hamiltonian(V_WEAK, 0.0))
gap = e_weak[N_CELL // 2, 1] - e_weak[N_CELL // 2, 0]
e_zb = HB2_2M * (np.pi / A_LAT) ** 2  # free-electron energy at the zone boundary, eV
print(f"   weak potential {V_WEAK} eV cos(Gx): gap at k = pi/a is {gap:.4f} eV (first order: {V_WEAK} eV);"
      f" kinetic energy there {e_zb:.3f} eV")
assert abs(gap - V_WEAK) / V_WEAK < 0.02

# flux through the ring: T-odd.  k -> k - (2 pi / L) Phi / Phi_0
FLUX = 0.25  # units of Phi_0 = h/e
e_flux, _ = bands(hamiltonian(V1, V2, FLUX))
asym = np.max(np.abs(e_flux[:, 0] - e_flux[(-K_INT) % N_CELL, 0]))  # lowest band, eV
assert asym > 1e-3, "flux must break E(k) = E(-k)"
# the flux only shifts k: on the empty ring E = 2t[1 - cos((kappa - 2 pi Phi/(Phi_0 L)) h)] exactly
assert np.allclose(np.linalg.eigvalsh(hamiltonian(0.0, 0.0, FLUX)),
                   np.sort(2 * T_HOP * (1 - np.cos((kappa - 2 * np.pi * FLUX / L_RING) * H_GRID))), atol=1e-9)
assert np.allclose(np.linalg.eigvalsh(hamiltonian(V1, V2, 1.0)), np.linalg.eigvalsh(h0), atol=1e-9), \
    "one flux quantum h/e is a pure gauge: the spectrum returns exactly"
assert np.allclose(np.linalg.eigvalsh(hamiltonian(V1, V2, FLUX)), np.linalg.eigvalsh(hamiltonian(V1, V2, -FLUX)), atol=1e-9), \
    "reversing the flux (time reversal) leaves the set of levels unchanged"
phi0 = const.h / const.e  # flux quantum of a single charge e, Wb
b_ring = phi0 / (np.pi * (L_RING * 1e-10 / (2 * np.pi)) ** 2)  # field that puts h/e through this ring, T
print(f"   flux {FLUX} Phi_0: lowest band, max |E(k) - E(-k)| = {asym:.4f} eV;  spectrum periodic in flux with period "
      f"h/e = {phi0:.4e} Wb")
print(f"   (for this ring of radius {L_RING / (2 * np.pi):.2f} A one flux quantum needs B = {b_ring:.0f} T)")

# Green's function reciprocity, README eq. (3.7).  G(z) = (z - H)^-1 on the grid, in eV^-1;
# G[i, j] is the response at grid point i to a unit source at grid point j.
Z_PROBE = 5.0 + 0.05j  # complex energy E + i eps in the first gap region, eV (retarded for Im z > 0)


def green(h, z):
    """Resolvent matrix (z - h)^-1, eV^-1."""
    return np.linalg.inv(z * np.eye(N_TOT) - h)


g_ret = green(h0, Z_PROBE)
assert np.allclose(g_ret, g_ret.T, atol=1e-12), "T-invariant, spinless: G(x, x') = G(x', x)"
assert np.allclose(green(h0, np.conj(Z_PROBE)), g_ret.conj(), atol=1e-12), "advanced = conj(retarded)"
# absorption: a complex potential makes H non-Hermitian and breaks time reversal, but not reciprocity
W_ABS = 0.5 * (1 + np.cos(2 * np.pi * X / L_RING + 0.7))  # absorption profile, eV (non-negative)
h_abs = h0 - 1j * np.diag(W_ABS)
g_abs = green(h_abs, Z_PROBE)
assert not np.allclose(h_abs, h_abs.conj().T) and np.allclose(g_abs, g_abs.T, atol=1e-12)
# flux: H is Hermitian but not symmetric; reciprocity fails and is restored by reversing the flux
g_plus, g_minus = green(hamiltonian(V1, V2, FLUX), Z_PROBE), green(hamiltonian(V1, V2, -FLUX), Z_PROBE)
nonrec = np.max(np.abs(g_plus - g_plus.T)) / np.max(np.abs(g_plus))  # dimensionless
assert nonrec > 1e-2, "flux must break G(x, x') = G(x', x)"
assert np.allclose(g_plus, g_minus.T, atol=1e-12), "G(x, x'; Phi) = G(x', x; -Phi)"
print(f"   Green's function: G(x,x') = G(x',x) without flux and with absorption; with flux {FLUX} Phi_0 the"
      f" asymmetry is {nonrec:.2f} of max|G|, and G(x,x';Phi) = G(x',x;-Phi)")

# crystal-momentum selection rule: W = cos(q0 x + 0.3), q0 = 2 pi P / (N a)
P_Q = 5  # perturbation wavenumber index
w_pert = np.diag(np.cos(2 * np.pi * P_Q * X / L_RING + 0.3))
strength = np.array([[np.linalg.norm(vec_k[jp].conj().T @ w_pert @ vec_k[j]) ** 2 for j in K_INT] for jp in K_INT])
allowed = np.array([[(jp - j) % N_CELL in (P_Q % N_CELL, (-P_Q) % N_CELL) for j in K_INT] for jp in K_INT])
assert strength[~allowed].max() < 1e-18 and strength[allowed].min() > 1e-3
# summed over all bands the strength is Tr(P_k' W P_k W) = M_PTS / 4 for every allowed pair
assert np.allclose(strength[allowed], M_PTS / 4, atol=1e-9)
N_LOW = 2  # number of low bands kept for the figure
strength_low = np.array([[np.linalg.norm(vec_k[jp][:, :N_LOW].conj().T @ w_pert @ vec_k[j][:, :N_LOW]) ** 2
                          for j in K_INT] for jp in K_INT])
K_FOLD = np.where(K_INT > N_CELL // 2, K_INT - N_CELL, K_INT)  # k in the first Brillouin zone, (-N/2, N/2]
# umklapp: k + q0 (or k - q0) leaves the first zone and is brought back by a reciprocal-lattice vector
is_umklapp = np.array([[allowed[jp, j] and abs(K_FOLD[jp] - K_FOLD[j]) != P_Q for j in K_INT] for jp in K_INT])
umklapp = int(is_umklapp.sum())
print(f"   cos(q0 x), q0 = {P_Q} (2 pi / N a): <n'k'|W|nk> non-zero only for k' = k +- q0 mod 2 pi / a;"
      f" {umklapp} of the {allowed.sum()} allowed (k, k') pairs are umklapp")


# %% [markdown]
# ## 4. Figure

# %%
fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.9))

ax = axes[0]
shown = np.where(norm > 1e-9, norm, np.nan)
im = ax.imshow(shown, cmap="Blues", vmin=0, vmax=np.nanmax(shown))
for i in range(nlev):
    for j in range(nlev):
        if abs(levels[i]["l"] - levels[j]["l"]) == 1 and count[i, j] == 0:
            ax.text(j, i, "×", ha="center", va="center", color="#c44e52", fontsize=13, fontweight="bold")
ax.set_xticks(range(nlev))
ax.set_yticks(range(nlev))
ax.set_xticklabels(names, rotation=90, fontsize=8)
ax.set_yticklabels(names, fontsize=8)
for edge in np.cumsum([len(EXPECTED[l]) for l in range(4)]) - 0.5:
    ax.axhline(edge, color="0.6", lw=0.6)
    ax.axvline(edge, color="0.6", lw=0.6)
fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04, label="norm of the dipole block")
ax.set_title("Dipole matrix elements between cubic-field levels\nwhite: zero; × : $\\Delta l = 1$ but forbidden by $O_h$", fontsize=10)

ax = axes[1]
k_plot = K_FOLD
order = np.argsort(k_plot)
for n in range(3):
    ax.plot(k_plot[order] * 2 / N_CELL, e_k[order, n], "o-", color="#4c72b0", ms=4, lw=1.2,
            label="no flux" if n == 0 else None)
    ax.plot(k_plot[order] * 2 / N_CELL, e_flux[order, n], "s--", color="#c44e52", ms=3.5, lw=1.0,
            label=f"flux {FLUX} $h/e$ through the ring" if n == 0 else None)
ax.set_xlabel("crystal momentum $k$ (units of $\\pi/a$)")
ax.set_ylabel("energy (eV)")
ax.set_title("Lowest three bands, potential without inversion centre\n$E(k)=E(-k)$ by time reversal; flux breaks it", fontsize=10)
ax.legend(fontsize=8)

ax = axes[2]
folded = strength_low[np.ix_(order, order)]  # rows and columns in order of increasing folded k
ext = (K_FOLD.min() - 0.5, K_FOLD.max() + 0.5, K_FOLD.min() - 0.5, K_FOLD.max() + 0.5)
im = ax.imshow(np.where(allowed[np.ix_(order, order)], folded, np.nan), cmap="Blues", origin="lower", extent=ext,
               vmin=0)
for jp in K_INT:
    for j in K_INT:
        if is_umklapp[jp, j]:
            ax.plot(K_FOLD[j], K_FOLD[jp], marker="s", mfc="none", mec="#c44e52", ms=13, mew=1.5)
ax.set_xlabel("initial $k$ (units of $2\\pi/Na$)")
ax.set_ylabel("final $k'$ (units of $2\\pi/Na$)")
fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04,
             label="$\\sum_{n,n'\\leq 2}\\vert\\langle n'k'\\vert W\\vert nk\\rangle\\vert^2$ (two lowest bands)")
ax.set_title(f"Perturbation $\\cos(q_0x)$, $q_0 = {P_Q}\\times 2\\pi/Na$\nred boxes: umklapp ($k' = k \\pm q_0 \\mp 2\\pi/a$)", fontsize=10)
fig.tight_layout()
fig.savefig(FIG / "selection_rules_and_bloch.png", dpi=150, bbox_inches="tight")
plt.close(fig)
print("\nfigure saved:", FIG / "selection_rules_and_bloch.png")
