"""
Module 05, script 1: Clebsch-Gordan coefficients three ways.

What it computes
----------------
1. Angular-momentum matrices J_x, J_y, J_z for any j from the ladder-operator
   matrix elements, README eq. (2.6), and checks the algebra
   [J_x, J_y] = i hbar J_z, README eq. (1.4), and J^2 = j(j+1) hbar^2.
2. The coupled basis |J M> of two angular momenta j1 and j2, obtained
   NUMERICALLY by diagonalising J^2 = (J_1 + J_2)^2 on the product space and
   fixing phases with the Condon-Shortley convention (README section 6.3).
3. The same coefficients ANALYTICALLY from sympy, and the comparison.
4. Checks of the orthogonality relations, README eq. (6.7), and of
   J_1.J_2 = [J(J+1) - j1(j1+1) - j2(j2+1)]/2, README eq. (6.5), on the
   numerical coupled basis; of the 3j relation, README eq. (6.8), using the
   NUMERICAL Clebsch-Gordan coefficients against sympy's 3j symbols; of the
   Gaunt integral, README eq. (8.6), by quadrature on the sphere; of the
   normal-mode splitting-matrix element of README section 8.4 (selection
   rules, the 3 m^2 - l(l+1) pattern and the diagonal sum rule); and of the
   Wigner-Eckart theorem, README eq. (8.4), for the vector operator J itself.

What to expect
--------------
Every comparison agrees to 1e-10 or better (the tolerance is stated at each
assert). The figure shows the unitary matrix of Clebsch-Gordan coefficients for
2 x 1 (block-diagonal in M) and the spectrum of J^2 with its degeneracies 2J+1.

Units: hbar = 1 throughout this script (angular momenta in units of hbar).
"""

# %%
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.special import sph_harm_y
from sympy import Rational, S
from sympy.physics.wigner import clebsch_gordan, gaunt, wigner_3j

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)

TOL = 1e-11  # absolute tolerance for all matrix comparisons (dimensionless)


# %% [markdown]
# ## 1. Angular-momentum matrices from the ladder operators

# %%
def jmatrices(j):
    """Return (Jx, Jy, Jz) for spin j in units of hbar.

    Basis order: m = j, j-1, ..., -j (row/column index 0 is m = +j).
    Uses J_+ |j m> = sqrt(j(j+1) - m(m+1)) |j m+1>, README eq. (2.6).
    """
    dim = int(round(2 * j + 1))  # dimension of the representation
    m = j - np.arange(dim)  # magnetic quantum numbers, dimensionless
    jp = np.zeros((dim, dim), dtype=complex)  # raising operator J_+
    for col in range(1, dim):  # column index of |j m>, row index of |j m+1>
        jp[col - 1, col] = np.sqrt(j * (j + 1) - m[col] * (m[col] + 1))
    jm = jp.conj().T  # lowering operator J_-
    jx = (jp + jm) / 2
    jy = (jp - jm) / (2j)
    jz = np.diag(m).astype(complex)
    return jx, jy, jz


for j in [0.5, 1, 1.5, 2, 3.5]:
    jx, jy, jz = jmatrices(j)
    comm = jx @ jy - jy @ jx  # should equal i Jz
    j2 = jx @ jx + jy @ jy + jz @ jz  # should equal j(j+1) * identity
    assert np.allclose(comm, 1j * jz, atol=TOL)
    assert np.allclose(j2, j * (j + 1) * np.eye(len(jz)), atol=TOL)
print("Algebra [Jx,Jy] = i Jz and J^2 = j(j+1) verified for j = 1/2, 1, 3/2, 2, 7/2")

# Pauli matrices are 2 * J for j = 1/2
sx, sy, sz = [2 * a for a in jmatrices(0.5)]
assert np.allclose(sx, [[0, 1], [1, 0]]) and np.allclose(sy, [[0, -1j], [1j, 0]])
assert np.allclose(sz, [[1, 0], [0, -1]])


# %% [markdown]
# ## 2. Coupled basis by diagonalising J^2 on the product space

# %%
def coupled_basis(j1, j2):
    """Numerically construct the coupled basis of j1 (x) j2.

    Returns a dict {(J, M): vector} where each vector has components
    <j1 m1; j2 m2 | J M> in the product basis ordered with m1 = j1..-j1 (outer)
    and m2 = j2..-j2 (inner), i.e. numpy.kron ordering.

    Method: (i) the eigenvalues J(J+1) of J^2 on the whole product space give
    the allowed J; (ii) for each J, the stretched state |J, M=J> is the
    eigenvector of J^2 restricted to the M = J subspace (J_z is diagonal in the
    product basis, so that subspace is just a set of product states);
    (iii) its phase is fixed by the Condon-Shortley rule
    <j1 j1; j2 (J - j1) | J J> > 0; (iv) the rest of the multiplet is generated
    with J_- so that relative phases inside a multiplet follow README eq. (2.6).

    Also returns the list of allowed J and the eigenvalues of J^2 (units hbar^2).
    """
    a = jmatrices(j1)
    b = jmatrices(j2)
    d1, d2 = len(a[0]), len(b[0])
    # total angular momentum components J_i = J1_i (x) 1 + 1 (x) J2_i
    jtot = [np.kron(a[i], np.eye(d2)) + np.kron(np.eye(d1), b[i]) for i in range(3)]
    jsq = sum(c @ c for c in jtot)  # total J^2 (units hbar^2)
    jminus = jtot[0] - 1j * jtot[1]

    evals = np.linalg.eigvalsh(jsq)
    # allowed J from the eigenvalues J(J+1): solve J = (-1 + sqrt(1 + 4 lam)) / 2
    jvals = sorted({round((-1 + np.sqrt(1 + 4 * lam)) / 2 * 2) / 2 for lam in evals})

    m1 = j1 - np.arange(d1)
    m2 = j2 - np.arange(d2)
    mtot = (m1[:, None] + m2[None, :]).ravel()  # M of each product state

    basis = {}
    for jj in jvals:
        # stretched state |J, M=J>: the unique vector with J^2 = J(J+1) and M = J.
        # Project a generic vector in the M = J subspace onto the J^2 eigenspace.
        idx = np.where(np.isclose(mtot, jj))[0]
        sub = jsq[np.ix_(idx, idx)]
        w, v = np.linalg.eigh(sub)
        k = np.argmin(abs(w - jj * (jj + 1)))
        assert abs(w[k] - jj * (jj + 1)) < 1e-9
        vec = np.zeros(d1 * d2, dtype=complex)
        vec[idx] = v[:, k]
        # Condon-Shortley phase: component with m1 = j1, m2 = J - j1 real positive
        i_ref = 0 * d2 + int(round(j2 - (jj - j1)))
        vec *= np.exp(-1j * np.angle(vec[i_ref]))
        mm = jj
        basis[(jj, mm)] = vec
        while mm > -jj + 1e-9:
            vec = jminus @ vec / np.sqrt(jj * (jj + 1) - mm * (mm - 1))
            mm -= 1
            basis[(jj, mm)] = vec
    return basis, jvals, evals


def cg_sympy(j1, m1, j2, m2, jj, mm):
    """Exact Clebsch-Gordan coefficient <j1 m1; j2 m2 | J M> as a float."""
    r = lambda x: Rational(int(round(2 * x)), 2)
    return float(clebsch_gordan(r(j1), r(j2), r(jj), r(m1), r(m2), r(mm)))


cases = [(0.5, 0.5), (1, 0.5), (1, 1), (1.5, 1), (2, 1), (2, 1.5), (3.5, 0.5)]
print("\n  j1   j2   allowed J            max |numeric - sympy|")
for j1, j2 in cases:
    basis, jvals, evals = coupled_basis(j1, j2)
    # triangle rule: J = |j1-j2| ... j1+j2 in integer steps, each once
    expected = list(np.arange(abs(j1 - j2), j1 + j2 + 0.5, 1.0))
    assert np.allclose(jvals, expected), (jvals, expected)
    # dimension count: sum (2J+1) = (2 j1 + 1)(2 j2 + 1)
    assert sum(2 * jj + 1 for jj in jvals) == (2 * j1 + 1) * (2 * j2 + 1)
    d1, d2 = int(2 * j1 + 1), int(2 * j2 + 1)
    err = 0.0
    for (jj, mm), vec in basis.items():
        for a in range(d1):
            for b in range(d2):
                m1, m2 = j1 - a, j2 - b
                exact = cg_sympy(j1, m1, j2, m2, jj, mm)
                err = max(err, abs(vec[a * d2 + b] - exact))
    assert err < 1e-10, err
    # README eq. (6.7): the coupled states form a complete orthonormal set (unitary change of basis)
    cmat = np.array([basis[k] for k in basis])  # rows = coupled states, columns = product states
    assert cmat.shape == (d1 * d2, d1 * d2)
    assert np.allclose(cmat @ cmat.conj().T, np.eye(d1 * d2), atol=TOL)
    assert np.max(np.abs(cmat.imag)) < TOL  # Condon-Shortley coefficients are real
    # README eq. (6.5): J1.J2 is diagonal in the coupled basis with eigenvalue
    # [J(J+1) - j1(j1+1) - j2(j2+1)]/2 (units hbar^2)
    ja, jb = jmatrices(j1), jmatrices(j2)
    j1dotj2 = sum(np.kron(ja[i], jb[i]) for i in range(3))
    for (jj, mm), vec in basis.items():
        expected_dot = 0.5 * (jj * (jj + 1) - j1 * (j1 + 1) - j2 * (j2 + 1))
        assert np.allclose(j1dotj2 @ vec, expected_dot * vec, atol=1e-10)
    print(f"  {j1:<4} {j2:<4} {str(jvals):<20} {err:.2e}")

# %% [markdown]
# ## 3. Explicit tables used in the README

# %%
# Two spin-1/2 (README eq. 6.4): triplet and singlet
basis, _, _ = coupled_basis(0.5, 0.5)
s = 1 / np.sqrt(2)
assert np.allclose(basis[(1.0, 1.0)], [1, 0, 0, 0], atol=TOL)
assert np.allclose(basis[(1.0, 0.0)], [0, s, s, 0], atol=TOL)
assert np.allclose(basis[(1.0, -1.0)], [0, 0, 0, 1], atol=TOL)
assert np.allclose(basis[(0.0, 0.0)], [0, s, -s, 0], atol=TOL)
print("\nTwo spin-1/2: triplet (|ud>+|du>)/sqrt2 and singlet (|ud>-|du>)/sqrt2 confirmed")

# l (x) 1/2 (README eq. 6.6): coefficients sqrt((l +- m + 1/2)/(2l+1))
for ell in [1, 2, 3]:
    basis, _, _ = coupled_basis(ell, 0.5)
    for mm in np.arange(-ell + 0.5, ell, 1.0):
        up = np.sqrt((ell + mm + 0.5) / (2 * ell + 1))  # <l, M-1/2; 1/2, +1/2 | l+1/2, M>
        dn = np.sqrt((ell - mm + 0.5) / (2 * ell + 1))  # <l, M+1/2; 1/2, -1/2 | l+1/2, M>
        a_up = int(round(ell - (mm - 0.5)))  # index of m_l = M - 1/2
        a_dn = int(round(ell - (mm + 0.5)))  # index of m_l = M + 1/2
        v_plus = basis[(ell + 0.5, mm)]
        v_minus = basis[(ell - 0.5, mm)]
        assert abs(v_plus[a_up * 2 + 0] - up) < TOL and abs(v_plus[a_dn * 2 + 1] - dn) < TOL
        assert abs(v_minus[a_up * 2 + 0] + dn) < TOL and abs(v_minus[a_dn * 2 + 1] - up) < TOL
print("l (x) 1/2 closed form, README eq. (6.6), confirmed for l = 1, 2, 3")

# %% [markdown]
# ## 4. 3j symbols, the Gaunt integral and Wigner-Eckart

# %%
# 3j <-> CG, README eq. (6.8). The Clebsch-Gordan coefficient on the right-hand side is the
# NUMERICAL one from coupled_basis (not sympy's), so this is an independent test of the phase
# (-1)^(j1 - j2 - m3) and of the factor 1/sqrt(2 j3 + 1).
worst = 0.0
for (j1, j2) in [(1, 1), (2, 1), (1.5, 1), (2, 1.5)]:
    basis, _, _ = coupled_basis(j1, j2)
    d2 = int(round(2 * j2 + 1))
    r = lambda x: Rational(int(round(2 * x)), 2)
    for (jj, mm), vec in basis.items():
        for a in range(int(round(2 * j1 + 1))):
            m1 = j1 - a
            m2 = mm - m1
            if abs(m2) > j2 + 1e-9:
                continue
            cg_num = vec[a * d2 + int(round(j2 - m2))].real  # <j1 m1; j2 m2 | J M>, numerical
            m3 = -mm  # the 3j symbol carries m3 = -M
            rhs = (-1.0) ** int(round(j1 - j2 - m3)) / np.sqrt(2 * jj + 1) * cg_num
            lhs = float(wigner_3j(r(j1), r(j2), r(jj), r(m1), r(m2), r(m3)))
            worst = max(worst, abs(lhs - rhs))
assert worst < 1e-10, worst
print(f"\n3j symbol relation, README eq. (6.8): numerical CG vs sympy 3j, max error {worst:.1e}")


def ylm(ell, m, theta, phi):
    """Complex orthonormal spherical harmonic with Condon-Shortley phase.

    theta = colatitude (rad), phi = longitude (rad)."""
    return sph_harm_y(ell, m, theta, phi)


# Gauss-Legendre in cos(theta) x uniform in phi: exact for band-limited integrands
NTH, NPH = 40, 80  # number of quadrature nodes in colatitude and longitude
xg, wg = np.polynomial.legendre.leggauss(NTH)  # nodes in cos(theta), weights
theta_g = np.arccos(xg)  # colatitude nodes, rad
phi_g = 2 * np.pi * np.arange(NPH) / NPH  # longitude nodes, rad
TH, PH = np.meshgrid(theta_g, phi_g, indexing="ij")
WQ = wg[:, None] * (2 * np.pi / NPH) * np.ones_like(PH)  # quadrature weights, sr


def sphere_integral(f):
    return np.sum(WQ * f)


worst = 0.0
for (l1, m1, l2, m2, l3, m3) in [(2, 1, 2, -1, 2, 0), (2, 2, 2, -2, 4, 0), (3, 1, 2, 1, 5, -2),
                                 (2, 0, 2, 0, 3, 0), (1, 1, 1, -1, 2, 0), (4, -3, 2, 2, 4, 1)]:
    num = sphere_integral(ylm(l1, m1, TH, PH) * ylm(l2, m2, TH, PH) * ylm(l3, m3, TH, PH))
    formula = float(
        ((2 * l1 + 1) * (2 * l2 + 1) * (2 * l3 + 1) / (4 * np.pi)) ** 0.5
        * wigner_3j(l1, l2, l3, 0, 0, 0) * wigner_3j(l1, l2, l3, m1, m2, m3)
    )
    assert abs(float(gaunt(l1, l2, l3, m1, m2, m3)) - formula) < 1e-12
    worst = max(worst, abs(num - formula))
    assert abs(num - formula) < 1e-12
print(f"Gaunt integral, README eq. (8.6): quadrature vs 3j formula, max error {worst:.1e}")
print("  (2,0;2,0;3,0) vanishes by parity: l1+l2+l3 odd ->",
      float(gaunt(2, 2, 3, 0, 0, 0)))

# Splitting-matrix element of README section 8.4:
#   int conj(Y_l^m) Y_s^t Y_l^m' dOmega
#     = (-1)^m (2l+1) sqrt((2s+1)/4pi) (l s l; 0 0 0) (l s l; -m t m').
# Checked by quadrature for l = 2 and every (s, t) up to s = 5, which also exhibits the selection
# rules: t = m - m', s even, s <= 2l.
ELL = 2  # angular degree of the multiplet (e.g. 0S2), dimensionless
worst = 0.0
for s_deg in range(0, 6):
    for t in range(-s_deg, s_deg + 1):
        hmat = np.zeros((2 * ELL + 1, 2 * ELL + 1), dtype=complex)  # rows m, columns m' (descending)
        for a in range(2 * ELL + 1):
            for b in range(2 * ELL + 1):
                m, mp = ELL - a, ELL - b
                num = sphere_integral(np.conj(ylm(ELL, m, TH, PH)) * ylm(s_deg, t, TH, PH) * ylm(ELL, mp, TH, PH))
                formula = float((-1) ** m * (2 * ELL + 1) * ((2 * s_deg + 1) / (4 * np.pi)) ** 0.5
                                * wigner_3j(ELL, s_deg, ELL, 0, 0, 0) * wigner_3j(ELL, s_deg, ELL, -m, t, mp))
                worst = max(worst, abs(num - formula))
                hmat[a, b] = num
                if t != m - mp or s_deg % 2 == 1 or s_deg > 2 * ELL:
                    assert abs(num) < 1e-12  # selection rules
        # diagonal sum rule: only s = 0 has a non-zero trace, equal to (2l+1)/sqrt(4 pi)
        trace_expected = (2 * ELL + 1) / np.sqrt(4 * np.pi) if s_deg == 0 else 0.0
        assert abs(np.trace(hmat) - trace_expected) < 1e-12
        if (s_deg, t) == (2, 0):
            # axisymmetric degree-2 structure: diagonal shifts proportional to 3 m^2 - l(l+1)
            mvals = ELL - np.arange(2 * ELL + 1)
            pattern = 3 * mvals**2 - ELL * (ELL + 1)
            diag = np.diag(hmat).real
            assert np.allclose(diag / diag[0], pattern / pattern[0], atol=1e-12)
assert worst < 1e-12, worst
print(f"Splitting-matrix element, README section 8.4: quadrature vs 3j formula, max error {worst:.1e};")
print("  selection rules t = m - m', s even, s <= 2l; trace only from s = 0; s = 2, t = 0 gives 3m^2 - l(l+1)")

# Wigner-Eckart for the vector operator J (Edmonds convention, README eq. 8.4):
# <j m'| J_q |j m> = (-1)^(j-m') (j 1 j; -m' q m) * sqrt(j(j+1)(2j+1))
for j in [S(1) / 2, 1, S(3) / 2, 2]:
    jf = float(j)
    jx, jy, jz = jmatrices(jf)
    sph = {+1: -(jx + 1j * jy) / np.sqrt(2), 0: jz, -1: (jx - 1j * jy) / np.sqrt(2)}
    red = float((j * (j + 1) * (2 * j + 1)) ** S.Half)  # reduced matrix element <j||J||j>
    dim = len(jz)
    for q, op in sph.items():
        for a in range(dim):
            for b in range(dim):
                mp, m = j - a, j - b
                we = float((-1) ** (j - mp) * wigner_3j(j, 1, j, -mp, q, m)) * red
                assert abs(op[a, b] - we) < TOL
print("Wigner-Eckart theorem, README eq. (8.4), confirmed for T = J with <j||J||j> = sqrt(j(j+1)(2j+1))")

# %% [markdown]
# ## 5. Figure: the Clebsch-Gordan matrix for 2 (x) 1 and the spectrum of J^2

# %%
j1, j2 = 2, 1
basis, jvals, evals = coupled_basis(j1, j2)
d1, d2 = 2 * j1 + 1, 2 * j2 + 1
# order coupled states by M (descending), then J (descending): shows the M blocks
keys = sorted(basis.keys(), key=lambda k: (-k[1], -k[0]))
# order product states by M = m1 + m2 (descending), then m1
prod = sorted([(j1 - a, j2 - b) for a in range(d1) for b in range(d2)],
              key=lambda t: (-(t[0] + t[1]), -t[0]))
cgmat = np.array([[basis[k][int((j1 - m1) * d2 + (j2 - m2))].real for k in keys] for (m1, m2) in prod])
assert np.allclose(cgmat @ cgmat.T, np.eye(d1 * d2), atol=TOL)  # orthogonal (real unitary)

fig, ax = plt.subplots(1, 2, figsize=(11, 4.6))
im = ax[0].imshow(cgmat, cmap="RdBu_r", vmin=-1, vmax=1)
ax[0].set_xticks(range(len(keys)))
ax[0].set_xticklabels([f"{int(k[0])},{int(k[1]):+d}" for k in keys], rotation=90, fontsize=7)
ax[0].set_yticks(range(len(prod)))
ax[0].set_yticklabels([f"{m1:+d},{m2:+d}" for m1, m2 in prod], fontsize=7)
ax[0].set_xlabel(r"coupled state $J, M$")
ax[0].set_ylabel(r"product state $m_1, m_2$")
ax[0].set_title(r"$\langle 2\,m_1;1\,m_2\,|\,J\,M\rangle$: block-diagonal in $M=m_1+m_2$")
fig.colorbar(im, ax=ax[0], fraction=0.046)

lam = np.sort(evals)
ax[1].plot(np.arange(len(lam)), lam, "o", ms=5)
for jj in jvals:
    ax[1].axhline(jj * (jj + 1), color="0.7", lw=0.8)
    ax[1].text(len(lam) - 0.5, jj * (jj + 1) + 0.25, f"J={int(jj)}: {int(2 * jj + 1)} states",
               ha="right", fontsize=9)
ax[1].set_xlabel("eigenvalue index")
ax[1].set_ylabel(r"eigenvalue of $\mathbf{J}^2/\hbar^2$")
ax[1].set_title(r"Spectrum of $(\mathbf{J}_1+\mathbf{J}_2)^2$ on $2\otimes1$: $J(J+1)=2,6,12$")
fig.tight_layout()
fig.savefig(FIG / "clebsch_gordan_2x1.png", dpi=150, bbox_inches="tight")
print(f"\nSaved {FIG / 'clebsch_gordan_2x1.png'}")
print("All checks passed.")
