"""
Module 10, script 3: Neumann's principle twice. The crystal-field splitting
of d orbitals, the spin crossover of iron under pressure, and the number of
independent elastic constants in each crystal class.

What it computes
----------------
1. The 5x5 matrix of the potential of point-charge ligands in the l = 2
   shell, from the multipole expansion (README eq. (W3.1)) with the angular
   integrals done by exact quadrature. Octahedral (6 ligands), tetrahedral (4)
   and cubic (8) coordination. Checks against the analytic results of README
   Worked example 3:
     Delta_o = (5/3) Z e^2 <r^4> / (4 pi eps0 a^5),  e_g above t_2g,
     Delta_t = -(4/9) Delta_o,   Delta_cube = -(8/9) Delta_o,
   and the barycentre rule (the mean of the five levels is unshifted by the
   k = 4 term).
2. The same splitting from group theory alone: the character of the l = 2
   representation restricted to the point group, and the number of distinct
   levels it predicts (README eq. (4.4)); the Hamiltonian commutes with every
   group element. A tetragonal elongation lowers O_h to D_4h and splits
   3 + 2 into 1 + 1 + 1 + 2.
3. A schematic model of the high-spin to low-spin crossover of Fe2+ (3d^6) in
   ferropericlase: E_LS - E_HS = 2 Pi - 2 Delta, Delta = Delta_0 (V0/V)^(5/3),
   a Birch-Murnaghan equation of state, and Boltzmann populations with
   multiplicities 15 (high spin) and 1 (low spin). README eq. (W3.3).
4. The number of independent elastic constants for the eleven proper point
   groups (Laue classes), for transverse isotropy and for full isotropy, two
   ways: (a) the character formula README eq. (8.3); (b) the rank of the
   explicit group-averaging projector on the 21-dimensional space of elastic
   tensors. Expected: 21, 13, 9, 7, 6, 7, 6, 5, 5, 3, 3, then 5 and 2.

What to expect
--------------
All symmetry statements hold to 1e-10. The point-charge model gives the right
level ORDER and RATIOS exactly but, with free-ion radial integrals, only about
a third of the observed Delta_o of Fe2+ in an oxide (0.4 eV against 1.3 eV):
covalency is not in the model. The crossover model puts the transition at
tens of GPa and broadens it from a few GPa at 300 K to tens of GPa at mantle
temperatures.

Units: energies in eV, lengths in metres (angstrom or bohr where stated),
pressure in GPa, temperature in K.
"""

# %%
from itertools import product
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import constants as const
from scipy.optimize import brentq
from scipy.special import sph_harm_y

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)

A0 = const.physical_constants["Bohr radius"][0]  # bohr radius, m
E2_4PIEPS0 = const.e**2 / (4 * np.pi * const.epsilon_0)  # e^2/(4 pi eps0), J m
EV = const.e  # one electronvolt, J
KB_EV = const.k / const.e  # Boltzmann constant, eV/K
TOL = 1e-10

# %% [markdown]
# ## 1. Point-charge crystal field in the d shell

# %%
# quadrature on the sphere: Gauss-Legendre in cos(theta), uniform in phi (exact here)
_x, _w = np.polynomial.legendre.leggauss(24)
_phi = np.arange(48) * 2 * np.pi / 48
THETA, PHI = np.meshgrid(np.arccos(_x), _phi, indexing="ij")  # polar and azimuthal angles, rad
WEIGHT = np.outer(_w, np.full(48, 2 * np.pi / 48))  # solid-angle weights, sr
M_VALUES = (2, 1, 0, -1, -2)  # order of the |l=2, m> basis


def gaunt_d(k, q):
    """5x5 matrix <2 m| Y_k^q |2 m'> by quadrature."""
    yk = sph_harm_y(k, q, THETA, PHI)
    y2 = [sph_harm_y(2, m, THETA, PHI) for m in M_VALUES]
    return np.array([[np.sum(WEIGHT * ya.conj() * yk * yb) for yb in y2] for ya in y2])


GAUNT = {(k, q): gaunt_d(k, q) for k in (0, 2, 4) for q in range(-k, k + 1)}


def crystal_field(ligands, charges, r2, r4):
    """Energy matrix (J) of one d electron in the field of point-charge ligands.

    ligands : (n, 3) positions, m.   charges : ligand charges in units of -e
    (so a positive entry is an anion and repels the electron).
    r2, r4  : radial averages <r^2>, <r^4> of the d orbital, m^2 and m^4.
    Multipole expansion of 1/|r - R| for r < R, README eq. (W3.1); only
    k = 0, 2, 4 contribute between d states.
    """
    h = np.zeros((5, 5), complex)
    rk = {0: 1.0, 2: r2, 4: r4}
    for pos, z in zip(ligands, charges):
        dist = np.linalg.norm(pos)
        th, ph = np.arccos(pos[2] / dist), np.arctan2(pos[1], pos[0])
        for k in (0, 2, 4):
            for q in range(-k, k + 1):
                h += (z * E2_4PIEPS0 * rk[k] / dist ** (k + 1) * 4 * np.pi / (2 * k + 1)
                      * np.conj(sph_harm_y(k, q, th, ph)) * GAUNT[(k, q)])
    assert np.allclose(h, h.conj().T, atol=1e-25)
    return h


def levels_with_degeneracy(h, tol=1e-6):
    """Distinct eigenvalues (eV) and their degeneracies."""
    w = np.linalg.eigvalsh(h) / EV
    out = []
    for val in w:
        if out and abs(val - out[-1][0]) < tol:
            out[-1][1] += 1
        else:
            out.append([val, 1])
    return [(v, d) for v, d in out]


# Fe2+ (3d^6) in an oxide.  Radial integrals: free-ion Hartree-Fock values
# (Freeman and Watson, as tabulated by Abragam and Bleaney): about 1.39 and 4.5 a.u.
R2 = 1.39 * A0**2  # <r^2>, m^2
R4 = 4.5 * A0**4  # <r^4>, m^4
A_LIG = 2.11e-10  # metal-oxygen distance in MgO (half the lattice constant 4.21 A), m
Z_LIG = 2.0  # ligand charge in units of -e (O^2-)

OCT = A_LIG * np.array([[1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0], [0, 0, 1], [0, 0, -1]], float)
TET = A_LIG * np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], float) / np.sqrt(3)
CUBE = A_LIG * np.array(list(product((1, -1), repeat=3)), float) / np.sqrt(3)

delta_o_analytic = 5 / 3 * Z_LIG * E2_4PIEPS0 * R4 / A_LIG**5 / EV  # eV
print(f"Point-charge model, Z = {Z_LIG:.0f}, a = {A_LIG * 1e10:.2f} A, <r^4> = {R4 / A0**4:.1f} a0^4")
print(f"   analytic Delta_o = (5/3) Z e^2 <r^4> / (4 pi eps0 a^5) = {delta_o_analytic:.4f} eV "
      f"= {delta_o_analytic * EV / (const.h * const.c * 100):.0f} cm^-1")

results = {}
for name, lig, ratio in (("octahedral", OCT, 1.0), ("tetrahedral", TET, -4 / 9), ("cubic (8)", CUBE, -8 / 9)):
    h = crystal_field(lig, np.full(len(lig), Z_LIG), R2, R4)
    lv = levels_with_degeneracy(h)
    mono = len(lig) * Z_LIG * E2_4PIEPS0 / A_LIG / EV  # k = 0 term: uniform shift, eV
    assert len(lv) == 2, f"{name}: expected two levels"
    (e_lo, d_lo), (e_hi, d_hi) = lv
    # signed splitting: E(e-type doublet) - E(t2-type triplet)
    signed = (e_hi - e_lo) if d_hi == 2 else (e_lo - e_hi)
    bary = (d_lo * e_lo + d_hi * e_hi) / 5 - mono
    print(f"   {name:12s}: levels {d_lo}-fold at {e_lo - mono:+.4f} eV, {d_hi}-fold at {e_hi - mono:+.4f} eV;"
          f" E(e) - E(t2) = {signed:+.4f} eV = {signed / delta_o_analytic:+.4f} Delta_o")
    assert abs(signed / delta_o_analytic - ratio) < 1e-9, "splitting ratio disagrees with the analytic value"
    assert abs(bary) < 1e-9, "barycentre rule violated"
    results[name] = (e_lo - mono, d_lo, e_hi - mono, d_hi)

# the octahedral e_g eigenvectors are d_z2 and d_x2-y2: check by projecting
h_oct = crystal_field(OCT, np.full(6, Z_LIG), R2, R4)
dz2 = np.array([0, 0, 1, 0, 0], complex)
dx2y2 = np.array([1, 0, 0, 0, 1], complex) / np.sqrt(2)
e_top = np.linalg.eigvalsh(h_oct)[-1]
for orb in (dz2, dx2y2):
    assert np.allclose(h_oct @ orb, e_top * orb, atol=1e-28), "e_g orbitals point at the ligands and lie highest"


# %% [markdown]
# ## 2. The same result from characters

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


EX, EY, EZ = np.eye(3)
INV = -np.eye(3)
GROUPS = {  # proper point groups, one per Laue class, with their generators
    "C1": [np.eye(3)],
    "C2": [rot(EZ, np.pi)],
    "D2": [rot(EZ, np.pi), rot(EX, np.pi)],
    "C4": [rot(EZ, np.pi / 2)],
    "D4": [rot(EZ, np.pi / 2), rot(EX, np.pi)],
    "C3": [rot(EZ, 2 * np.pi / 3)],
    "D3": [rot(EZ, 2 * np.pi / 3), rot(EX, np.pi)],
    "C6": [rot(EZ, np.pi / 3)],
    "D6": [rot(EZ, np.pi / 3), rot(EX, np.pi)],
    "T": [rot(EZ, np.pi), rot([1, 1, 1], 2 * np.pi / 3)],
    "O": [rot(EZ, np.pi / 2), rot([1, 1, 1], 2 * np.pi / 3)],
}
GROUPS = {k: close_group(v) for k, v in GROUPS.items()}
assert [len(GROUPS[k]) for k in GROUPS] == [1, 2, 4, 4, 8, 3, 6, 6, 12, 12, 24]

# orthonormal basis of symmetric 3x3 matrices (Kelvin/Mandel): xx, yy, zz, yz, xz, xy
_s = 1 / np.sqrt(2)
KELVIN = np.array([np.outer(EX, EX), np.outer(EY, EY), np.outer(EZ, EZ),
                   _s * (np.outer(EY, EZ) + np.outer(EZ, EY)),
                   _s * (np.outer(EX, EZ) + np.outer(EZ, EX)),
                   _s * (np.outer(EX, EY) + np.outer(EY, EX))])


def rep_sym2(g):
    """6x6 orthogonal matrix of g acting on symmetric second-rank tensors, S -> g S g^T."""
    return np.array([[np.sum(a * (g @ b @ g.T)) for b in KELVIN] for a in KELVIN])


def chi_l(l, g):
    """Character of the angular momentum l representation for a proper rotation g, README eq. (4.6)."""
    return sum(np.cos(m * np.arccos(np.clip((np.trace(g) - 1) / 2, -1, 1))) for m in range(-l, l + 1))


def n_irreps_squared(l, elems):
    """(1/|G|) sum |chi|^2 = sum over irreps of (multiplicity)^2."""
    return sum(chi_l(l, g) ** 2 for g in elems) / len(elems)


# d functions are the traceless part of Sym^2: chi_{l=2}(g) = tr rep_sym2(g) - 1
for g in GROUPS["O"]:
    assert abs(np.trace(rep_sym2(g)) - 1 - chi_l(2, g)) < 1e-9
# O: l = 2 -> E + T2, two distinct irreps, sum of squares = 2 -> two levels
assert abs(n_irreps_squared(2, GROUPS["O"]) - 2) < 1e-9
# D4: l = 2 -> A1 + B1 + B2 + E, four levels
assert abs(n_irreps_squared(2, GROUPS["D4"]) - 4) < 1e-9
# l = 3 (f orbitals) in O: A2 + T1 + T2, three levels; l = 1 stays whole
assert abs(n_irreps_squared(3, GROUPS["O"]) - 3) < 1e-9 and abs(n_irreps_squared(1, GROUPS["O"]) - 1) < 1e-9
print("\nCharacters: l=2 splits into 2 levels in O, 4 in D4; l=3 into 3 in O; l=1 does not split in O.")


def rep_d(g):
    """5x5 unitary matrix of the rotation g on the |2, m> basis (from the quadratic forms)."""
    # values of Y_2^m at rotated points: (D(g) f)(r) = f(g^-1 r); fit on quadrature nodes
    xyz = np.stack([np.sin(THETA) * np.cos(PHI), np.sin(THETA) * np.sin(PHI), np.cos(THETA)], axis=-1)
    back = xyz @ g  # rows are g^-1 r = g^T r
    th, ph = np.arccos(np.clip(back[..., 2], -1, 1)), np.arctan2(back[..., 1], back[..., 0])
    return np.array([[np.sum(WEIGHT * sph_harm_y(2, ma, THETA, PHI).conj() * sph_harm_y(2, mb, th, ph))
                      for mb in M_VALUES] for ma in M_VALUES])


for g in GROUPS["O"]:
    dg = rep_d(g)
    assert np.allclose(dg @ dg.conj().T, np.eye(5), atol=1e-9)
    assert abs(np.trace(dg) - chi_l(2, g)) < 1e-9
    assert np.allclose(dg @ h_oct, h_oct @ dg, atol=1e-9 * abs(e_top)), "H must commute with the group"
print("The octahedral point-charge Hamiltonian commutes with all 24 rotations of O.")

# tetragonal elongation: axial ligands move out, equatorial in (volume-conserving to first order)
strains = np.linspace(0.0, 0.05, 26)  # fractional elongation of the axial bonds, dimensionless
# the five real d orbitals in the |2, m> basis (m = 2, 1, 0, -1, -2), with their D4h labels
_r = 1 / np.sqrt(2)
REAL_D = {
    "$b_{1g}$ ($d_{x^2-y^2}$)": np.array([_r, 0, 0, 0, _r], complex),
    "$a_{1g}$ ($d_{z^2}$)": np.array([0, 0, 1, 0, 0], complex),
    "$b_{2g}$ ($d_{xy}$)": np.array([-1j * _r, 0, 0, 0, 1j * _r], complex),
    "$e_g$ ($d_{xz}, d_{yz}$)": np.array([0, -_r, 0, _r, 0], complex),
}
tetragonal = {lab: [] for lab in REAL_D}  # energy of each orbital relative to the barycentre, eV
for s in strains:
    lig = OCT.copy()
    lig[:4] *= 1 - s / 2
    lig[4:] *= 1 + s
    h = crystal_field(lig, np.full(6, Z_LIG), R2, R4)
    bary = np.trace(h).real / 5
    for lab, orb in REAL_D.items():
        e_orb = np.vdot(orb, h @ orb).real
        # in D4h the four species occur once each in l = 2, so the real orbitals ARE the eigenvectors
        assert np.allclose(h @ orb, e_orb * orb, atol=1e-9 * abs(e_top))
        tetragonal[lab].append((e_orb - bary) / EV)
    if s > 0:
        assert [d for _, d in levels_with_degeneracy(h)].count(2) == 1 and len(levels_with_degeneracy(h)) == 4
        assert all(np.allclose(rep_d(g) @ h, h @ rep_d(g), atol=1e-9 * abs(e_top)) for g in GROUPS["D4"])
tetragonal = {lab: np.array(v) for lab, v in tetragonal.items()}
# elongation along z lowers the orbitals with z character and raises those in the xy plane
assert tetragonal["$a_{1g}$ ($d_{z^2}$)"][-1] < tetragonal["$b_{1g}$ ($d_{x^2-y^2}$)"][-1]
assert tetragonal["$e_g$ ($d_{xz}, d_{yz}$)"][-1] < tetragonal["$b_{2g}$ ($d_{xy}$)"][-1]
print("Tetragonal elongation: 3 + 2 -> 1 + 1 + 1 + 2 levels, as D4h requires; "
      "d_z2 below d_x2-y2 and (d_xz, d_yz) below d_xy.")

# %% [markdown]
# ## 3. Spin crossover of Fe2+ in ferropericlase (schematic)

# %%
DELTA_0 = 1.3  # octahedral splitting of Fe2+ in (Mg,Fe)O at ambient pressure, eV (optical spectra)
K0, K0P = 160.0, 4.0  # bulk modulus (GPa) and its pressure derivative for MgO-rich ferropericlase
G_HS, G_LS = 15, 1  # multiplicities: 5T2g (3 orbital x 5 spin) and 1A1g


def pressure_bm3(x):
    """Third-order Birch-Murnaghan pressure (GPa) at volume ratio x = V/V0."""
    return 1.5 * K0 * (x ** (-7 / 3) - x ** (-5 / 3)) * (1 + 0.75 * (K0P - 4) * (x ** (-2 / 3) - 1))


def volume_ratio(p):
    """V/V0 at pressure p (GPa)."""
    return brentq(lambda x: pressure_bm3(x) - p, 0.5, 1.0) if p > 0 else 1.0


def delta_of_p(p):
    """Crystal-field splitting (eV) at pressure p, Delta ~ a^-5 ~ V^(-5/3)."""
    return DELTA_0 * volume_ratio(p) ** (-5 / 3)


def n_low_spin(p, temp, pairing):
    """Low-spin fraction: Boltzmann with E_LS - E_HS = 2 Pi - 2 Delta(p)."""
    d_e = 2 * pairing - 2 * delta_of_p(p)  # eV
    return 1.0 / (1.0 + G_HS / G_LS * np.exp(d_e / (KB_EV * temp)))


pressures = np.linspace(0, 140, 281)  # GPa
print("\nSpin crossover model: Delta_0 = 1.3 eV, Delta ~ V^(-5/3), K0 = 160 GPa, K0' = 4")
crossover = {}
for pairing in (1.75, 2.2):  # pairing energy Pi, eV: crystal (reduced) and free-ion values
    x_c = (pairing / DELTA_0) ** (-3 / 5)  # volume ratio where Delta = Pi
    p_c = pressure_bm3(x_c)
    crossover[pairing] = p_c
    print(f"   Pi = {pairing:.2f} eV: Delta = Pi at V/V0 = {x_c:.3f}, P = {p_c:.0f} GPa")
    assert abs(delta_of_p(p_c) - pairing) < 1e-9
assert 35 < crossover[1.75] < 50 and 85 < crossover[2.2] < 105

PAIRING = 1.9  # eV, value used for the figure
curves, widths = {}, {}
for temp in (300.0, 1000.0, 2000.0, 3000.0):
    n = np.array([n_low_spin(p, temp, PAIRING) for p in pressures])
    curves[temp] = n
    p10, p50, p90 = (np.interp(f, n, pressures) for f in (0.1, 0.5, 0.9))
    widths[temp] = p90 - p10
    # analytic midpoint: 2 Delta - 2 Pi = k_B T ln(15)
    d_mid = PAIRING + 0.5 * KB_EV * temp * np.log(G_HS / G_LS)
    p_mid = pressure_bm3((d_mid / DELTA_0) ** (-3 / 5))
    print(f"   T = {temp:6.0f} K: 10-50-90 % low spin at {p10:5.1f}, {p50:5.1f}, {p90:5.1f} GPa "
          f"(analytic midpoint {p_mid:5.1f} GPa)")
    assert abs(p50 - p_mid) < 0.3, "numerical midpoint disagrees with 2(Delta - Pi) = kT ln 15"
assert widths[300.0] < widths[1000.0] < widths[2000.0] < widths[3000.0], "crossover must broaden with temperature"

# %% [markdown]
# ## 4. Independent elastic constants in each symmetry class

# %%
# basis of the 21-dimensional space of symmetric 6x6 matrices (elastic tensors in Kelvin form)
SYM6 = []
for i in range(6):
    for j in range(i, 6):
        b = np.zeros((6, 6))
        b[i, j] = b[j, i] = 1.0 if i == j else _s
        SYM6.append(b)
SYM6 = np.array(SYM6)


def chi_elastic(g):
    """Character of g on elastic tensors: symmetric square of the symmetric square, README eq. (8.3)."""
    t1, t2, t4 = np.trace(g), np.trace(g @ g), np.trace(g @ g @ g @ g)
    w1 = (t1**2 + t2) / 2  # character on Sym^2(V) for g
    w2 = (t2**2 + t4) / 2  # character on Sym^2(V) for g^2
    return (w1**2 + w2) / 2


def count_by_projector(elems):
    """Rank of the group average acting on the 21-dimensional space of elastic tensors."""
    proj = np.zeros((21, 21))
    for g in elems:
        q = rep_sym2(g)
        proj += np.array([[np.sum(a * (q @ b @ q.T)) for b in SYM6] for a in SYM6])
    proj /= len(elems)
    assert np.allclose(proj @ proj, proj, atol=1e-9), "the group average must be a projector"
    return int(round(np.trace(proj))), proj


EXPECTED = {"C1": 21, "C2": 13, "D2": 9, "C4": 7, "D4": 6, "C3": 7, "D3": 6, "C6": 5, "D6": 5, "T": 3, "O": 3}
SYSTEM = {"C1": "triclinic", "C2": "monoclinic", "D2": "orthorhombic", "C4": "tetragonal (4, -4, 4/m)",
          "D4": "tetragonal (422 ... 4/mmm)", "C3": "trigonal (3, -3)", "D3": "trigonal (32, 3m, -3m)",
          "C6": "hexagonal", "D6": "hexagonal", "T": "cubic", "O": "cubic"}
print("\nIndependent elastic constants (character formula / projector rank):")
counts = {}
for name, elems in GROUPS.items():
    n_char = sum(chi_elastic(g) for g in elems) / len(elems)
    n_proj, _ = count_by_projector(elems)
    # adding inversion changes nothing: the elastic tensor has even rank
    n_inv = sum(chi_elastic(s * g) for g in elems for s in (1, -1)) / (2 * len(elems))
    print(f"   {name:3s} (order {len(elems):2d})  {n_char:5.1f} / {n_proj:2d}   {SYSTEM[name]}")
    assert abs(n_char - EXPECTED[name]) < 1e-9 and n_proj == EXPECTED[name] and abs(n_inv - n_char) < 1e-9
    counts[name] = n_proj

# continuous groups: average the class function over the group manifold
ang = (np.arange(4000) + 0.5) * np.pi / 4000  # rotation angles, rad (midpoint rule)
chi_ang = np.array([chi_elastic(rot(EZ, a)) for a in ang])
n_iso = np.sum((1 - np.cos(ang)) * chi_ang) * (np.pi / 4000) / np.pi  # SO(3) Haar measure (1 - cos)/pi
n_ti = np.sum(chi_ang) * (np.pi / 4000) / np.pi  # rotations about one axis: uniform in angle
print(f"   isotropic, SO(3): {n_iso:.6f}   (lambda and mu)")
print(f"   transversely isotropic, SO(2): {n_ti:.6f}   (A, C, F, L, N of PREM)")
assert abs(n_iso - 2) < 1e-6 and abs(n_ti - 5) < 1e-6

# the cubic invariant tensor has the familiar Voigt pattern: C11, C12, C44
_, proj_o = count_by_projector(GROUPS["O"])
c_rand = np.random.default_rng(3).normal(size=21)
c_cub = np.tensordot(proj_o @ c_rand, SYM6, axes=1)  # Kelvin 6x6 matrix
assert np.allclose(c_cub[:3, 3:], 0) and np.allclose(c_cub[3:, 3:], c_cub[3, 3] * np.eye(3))
assert np.allclose(np.diag(c_cub)[:3], c_cub[0, 0]) and np.allclose([c_cub[0, 1], c_cub[0, 2], c_cub[1, 2]], c_cub[0, 1])

# %% [markdown]
# ## 5. Figure

# %%
fig, axes = plt.subplots(2, 2, figsize=(11.5, 8.6))

ax = axes[0, 0]
ax.plot([0.1, 0.9], [0, 0], color="k", lw=2)
ax.text(0.5, 0.04, "free ion: 5 × d", ha="center", fontsize=9)
for k, (name, lab_e, lab_t) in enumerate((("octahedral", "$e_g$", "$t_{2g}$"), ("tetrahedral", "$e$", "$t_2$"),
                                          ("cubic (8)", "$e_g$", "$t_{2g}$"))):
    e_lo, d_lo, e_hi, d_hi = results[name]
    for e, d in ((e_lo, d_lo), (e_hi, d_hi)):
        y = e / delta_o_analytic
        ax.plot([k + 1.1, k + 1.9], [y, y], color="#c44e52" if d == 2 else "#4c72b0", lw=2.5)
        ax.text(k + 1.5, y + 0.04, f"{lab_e if d == 2 else lab_t}  ({d})  {y:+.3f}", ha="center", fontsize=9)
ax.set_xticks([0.5, 1.5, 2.5, 3.5])
ax.set_xticklabels(["spherical", "octahedral\n6 ligands", "tetrahedral\n4 ligands", "cubic\n8 ligands"])
ax.set_ylabel(r"energy / $\Delta_o$ (barycentre at 0)")
ax.set_ylim(-0.75, 0.8)
ax.set_title("Point-charge crystal field, same ligand distance", fontsize=10)

ax = axes[0, 1]
for lab, energies in tetragonal.items():
    ax.plot(100 * strains, energies, color="k", lw=2.4 if lab.startswith("$e_g") else 1.4)
    ax.text(5.1, energies[-1], lab, fontsize=8, va="center")
ax.set_xlabel("axial elongation (%)")
ax.set_ylabel("energy relative to barycentre (eV)")
ax.set_title("Tetragonal elongation: $O_h \\to D_{4h}$, 3 + 2 → 1 + 1 + 1 + 2", fontsize=10)
ax.set_xlim(0, 6.9)

ax = axes[1, 0]
for temp, col in zip(curves, ("#4c72b0", "#55a868", "#dd8452", "#c44e52")):
    ax.plot(pressures, curves[temp], color=col, lw=1.8, label=f"{temp:.0f} K")
ax.axvspan(40, 70, color="0.9", zorder=0)
ax.text(41, 0.55, "observed\nat 300 K:\n40–70 GPa", ha="left", fontsize=8)
ax.set_xlabel("pressure (GPa)")
ax.set_ylabel("low-spin fraction of Fe$^{2+}$")
ax.set_title(f"Schematic spin crossover, $\\Delta_0$ = {DELTA_0} eV, $\\Pi$ = {PAIRING} eV", fontsize=10)
ax.legend(fontsize=8, loc="lower right")

ax = axes[1, 1]
names = list(counts) + ["SO(2)", "SO(3)"]
vals = list(counts.values()) + [5, 2]
ax.bar(range(len(names)), vals, color=["#4c72b0"] * len(counts) + ["#c44e52"] * 2)
for i, v in enumerate(vals):
    ax.text(i, v + 0.4, str(v), ha="center", fontsize=9)
ax.set_xticks(range(len(names)))
ax.set_xticklabels(names, fontsize=8)
ax.set_ylabel("independent elastic constants")
ax.set_ylim(0, 24)
ax.set_title("Invariant elastic tensors: triclinic 21 … isotropic 2", fontsize=10)
fig.tight_layout()
fig.savefig(FIG / "crystal_field_and_elastic_classes.png", dpi=150, bbox_inches="tight")
plt.close(fig)
print("\nfigure saved:", FIG / "crystal_field_and_elastic_classes.png")
