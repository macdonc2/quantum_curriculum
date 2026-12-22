"""
Module 05, script 3: Wigner D-matrices, SU(2) versus SO(3), and the rotation of
spherical-harmonic expansions, including the real geodesy-normalised harmonics.

What it computes
----------------
1. D^j(alpha, beta, gamma) = exp(-i alpha J_z) exp(-i beta J_y) exp(-i gamma J_z),
   README eq. (7.2); unitarity; the closed forms of d^(1/2) and d^1, README eq. (7.5).
2. The 2-to-1 map SU(2) -> SO(3), README eq. (4.6): R_ij = Tr(sigma_i U sigma_j U^dagger)/2
   equals the Euler rotation matrix; U and -U give the same R; a 2 pi rotation is
   -1 for half-integer j and +1 for integer j.
3. Rotation of an expansion: if f = sum c_lm Y_l^m then the actively rotated field
   f'(r) = f(R^-1 r) has coefficients c'_lm' = sum_m D^l_{m'm}(R) c_lm, README eq. (7.7).
   Verified pointwise on the sphere for a random band-limited real field, together
   with invariance of the degree power.
4. D^l_{m0} = sqrt(4 pi/(2l+1)) conj(Y_l^m(beta, alpha)), README eq. (7.8), and the
   addition theorem, README eq. (7.9).
5. Conversion between complex orthonormal coefficients and real 4 pi-normalised
   (geodesy) coefficients, README eq. (3.12)-(3.13), checked by quadrature, and
   applied to the Earth's degree-2 gravity field: the longitude of the principal
   equatorial axis follows from C22 and S22, and a D-matrix rotation about z by
   that angle removes S22. A purely zonal degree-2 field tilted about y is
   checked against c'_2m = c_20 d^2_{m0}(beta), a consequence of README eq. (7.7).
6. The orthogonality of the D-matrix elements over the rotation group,
   README eq. (7.10), by quadrature for a few integer j.

What to expect
--------------
All checks agree to about 1e-12 (the tolerance is stated at each assert). The
principal equatorial axis of the degree-2 geoid comes out near 14.9 degrees west.

Units: angles in radians; angular momenta in units of hbar; gravity coefficients
are dimensionless (fully normalised).
"""

# %%
from math import factorial
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.linalg import expm
from scipy.special import lpmv, sph_harm_y

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)
rng = np.random.default_rng(5)  # seeded generator: the script is deterministic
TOL = 1e-11  # absolute tolerance for comparisons (dimensionless)


# %% [markdown]
# ## 1. D-matrices from the generators

# %%
def jmatrices(j):
    """(Jx, Jy, Jz) in units of hbar; basis order m = j, j-1, ..., -j. README eq. (2.6)."""
    dim = int(round(2 * j + 1))
    m = j - np.arange(dim)
    jp = np.zeros((dim, dim), dtype=complex)
    for col in range(1, dim):
        jp[col - 1, col] = np.sqrt(j * (j + 1) - m[col] * (m[col] + 1))
    return (jp + jp.conj().T) / 2, (jp - jp.conj().T) / (2j), np.diag(m).astype(complex)


def small_d(j, beta):
    """d^j(beta) = exp(-i beta J_y): real orthogonal matrix, rows m', columns m."""
    return expm(-1j * beta * jmatrices(j)[1]).real


def wigner_D(j, alpha, beta, gamma):
    """D^j_{m'm}(alpha, beta, gamma) = e^{-i m' alpha} d^j_{m'm}(beta) e^{-i m gamma}, README eq. (7.3)."""
    m = j - np.arange(int(round(2 * j + 1)))
    return np.exp(-1j * m[:, None] * alpha) * small_d(j, beta) * np.exp(-1j * m[None, :] * gamma)


def wigner_small_d_formula(j, mp, m, beta):
    """Wigner's explicit sum, README eq. (7.4)."""
    total = 0.0
    for k in range(int(round(2 * j)) + 1):
        a, b, c, d = j + m - k, k, j - k - mp, k - m + mp
        if min(a, b, c, d) < -1e-9:
            continue
        a, b, c, d = (int(round(x)) for x in (a, b, c, d))
        total += ((-1) ** (k - m + mp) / (factorial(a) * factorial(b) * factorial(c) * factorial(d))
                  * np.cos(beta / 2) ** (2 * j - 2 * k + m - mp) * np.sin(beta / 2) ** (2 * k - m + mp))
    pref = np.sqrt(factorial(int(round(j + m))) * factorial(int(round(j - m)))
                   * factorial(int(round(j + mp))) * factorial(int(round(j - mp))))
    return float(np.real(pref * total))


ALPHA, BETA, GAMMA = 0.7, 1.1, -0.4  # Euler angles (z-y-z, active), rad

for j in [0.5, 1, 1.5, 2, 4]:
    dim = int(round(2 * j + 1))
    jx, jy, jz = jmatrices(j)
    D = wigner_D(j, ALPHA, BETA, GAMMA)
    D_direct = expm(-1j * ALPHA * jz) @ expm(-1j * BETA * jy) @ expm(-1j * GAMMA * jz)
    assert np.allclose(D, D_direct, atol=TOL)  # README eq. (7.2) = (7.3)
    assert np.allclose(D.conj().T @ D, np.eye(dim), atol=TOL)  # unitary
    d_formula = np.array([[wigner_small_d_formula(j, j - a, j - b, BETA) for b in range(dim)] for a in range(dim)])
    assert np.allclose(small_d(j, BETA), d_formula, atol=TOL)  # README eq. (7.4)
    # symmetry d_{m'm}(beta) = (-1)^{m'-m} d_{m m'}(beta) = d_{-m,-m'}(beta)
    d = small_d(j, BETA)
    mvals = j - np.arange(dim)
    sign = (-1.0) ** np.round(mvals[:, None] - mvals[None, :])
    assert np.allclose(d, sign * d.T, atol=TOL) and np.allclose(d, d[::-1, ::-1].T, atol=TOL)
print("D^j = exp(-i a Jz) exp(-i b Jy) exp(-i c Jz): unitarity, Wigner formula and symmetries verified")

# closed forms, README eq. (7.5)
c, s = np.cos(BETA / 2), np.sin(BETA / 2)
assert np.allclose(small_d(0.5, BETA), [[c, -s], [s, c]], atol=TOL)
cb, sb = np.cos(BETA), np.sin(BETA)
d1 = np.array([[(1 + cb) / 2, -sb / np.sqrt(2), (1 - cb) / 2],
               [sb / np.sqrt(2), cb, -sb / np.sqrt(2)],
               [(1 - cb) / 2, sb / np.sqrt(2), (1 + cb) / 2]])
assert np.allclose(small_d(1, BETA), d1, atol=TOL)
print("Closed forms of d^(1/2) and d^1, README eq. (7.5), verified")

# %% [markdown]
# ## 2. SU(2) covers SO(3) twice

# %%
def rot_z(a):
    return np.array([[np.cos(a), -np.sin(a), 0], [np.sin(a), np.cos(a), 0], [0, 0, 1]])


def rot_y(b):
    return np.array([[np.cos(b), 0, np.sin(b)], [0, 1, 0], [-np.sin(b), 0, np.cos(b)]])


def euler_matrix(alpha, beta, gamma):
    """Active rotation R = R_z(alpha) R_y(beta) R_z(gamma) acting on Cartesian vectors."""
    return rot_z(alpha) @ rot_y(beta) @ rot_z(gamma)


SIG = [2 * a for a in jmatrices(0.5)]  # Pauli matrices
U = wigner_D(0.5, ALPHA, BETA, GAMMA)  # element of SU(2)
assert abs(np.linalg.det(U) - 1) < TOL
R_from_U = np.array([[0.5 * np.trace(SIG[i] @ U @ SIG[j] @ U.conj().T).real for j in range(3)] for i in range(3)])
R = euler_matrix(ALPHA, BETA, GAMMA)
assert np.allclose(R_from_U, R, atol=TOL)
R_from_minusU = np.array([[0.5 * np.trace(SIG[i] @ (-U) @ SIG[j] @ (-U).conj().T).real for j in range(3)]
                          for i in range(3)])
assert np.allclose(R_from_minusU, R, atol=TOL)
print("SU(2) -> SO(3): R_ij = Tr(sigma_i U sigma_j U^+)/2 reproduces the Euler matrix; U and -U give the same R")

for j in [0.5, 1, 1.5, 2]:
    dim = int(round(2 * j + 1))
    two_pi = wigner_D(j, 0, 2 * np.pi, 0)
    expected = (-1) ** int(round(2 * j)) * np.eye(dim)
    assert np.allclose(two_pi, expected, atol=TOL)
print("Rotation by 2 pi: D^j = (-1)^(2j) * identity  (minus sign for spinors)")

# the spin-1 (l = 1) representation is the Cartesian rotation matrix in the spherical basis:
# e_{+1} = -(x + i y)/sqrt2, e_0 = z, e_{-1} = (x - i y)/sqrt2   (columns = Cartesian components)
E = np.array([[-1, -1j, 0], [0, 0, np.sqrt(2)], [1, -1j, 0]]) / np.sqrt(2)  # rows: q = +1, 0, -1
D1 = wigner_D(1, ALPHA, BETA, GAMMA)
# R e_q = sum_q' e_q' D^1_{q'q}  <=>  E R^T = D1^T E  <=> D1 = (E R^T E^+)^T
assert np.allclose(D1, (E @ R.T @ E.conj().T).T, atol=TOL)
print("D^1 is the 3x3 rotation matrix written in the spherical basis")


# %% [markdown]
# ## 3. Rotating a spherical-harmonic expansion

# %%
def ylm(ell, m, theta, phi):
    """Complex orthonormal harmonic with Condon-Shortley phase; theta colatitude, phi longitude (rad)."""
    return sph_harm_y(ell, m, theta, phi)


def synth(coeffs, theta, phi):
    """Evaluate f = sum_lm c_lm Y_l^m. coeffs: dict {l: array over m = l..-l}."""
    out = np.zeros(np.broadcast(theta, phi).shape, dtype=complex)
    for ell, cl in coeffs.items():
        for a, cm in enumerate(cl):
            out = out + cm * ylm(ell, ell - a, theta, phi)
    return out


def random_real_field(lmax):
    """Random coefficients obeying the reality condition c_{l,-m} = (-1)^m conj(c_lm)."""
    coeffs = {}
    for ell in range(lmax + 1):
        cl = np.zeros(2 * ell + 1, dtype=complex)
        cl[ell] = rng.normal()  # m = 0
        for m in range(1, ell + 1):
            z = (rng.normal() + 1j * rng.normal()) / np.sqrt(2)
            cl[ell - m] = z  # index of +m
            cl[ell + m] = (-1) ** m * np.conj(z)  # index of -m
        coeffs[ell] = cl / (1 + ell) ** 1.5  # red spectrum, like a geophysical field
    return coeffs


LMAX = 8
coeffs = random_real_field(LMAX)
rotated = {ell: wigner_D(ell, ALPHA, BETA, GAMMA) @ cl for ell, cl in coeffs.items()}  # README eq. (7.7)

# test points on the sphere
npts = 500
th_t = np.arccos(rng.uniform(-1, 1, npts))  # colatitude, rad
ph_t = rng.uniform(0, 2 * np.pi, npts)  # longitude, rad
xyz = np.stack([np.sin(th_t) * np.cos(ph_t), np.sin(th_t) * np.sin(ph_t), np.cos(th_t)])
xyz_back = R.T @ xyz  # R^{-1} r
th_b = np.arccos(np.clip(xyz_back[2], -1, 1))
ph_b = np.arctan2(xyz_back[1], xyz_back[0])

f_rot_coeff = synth(rotated, th_t, ph_t)  # sum c' Y(r)
f_rot_direct = synth(coeffs, th_b, ph_b)  # f(R^-1 r)
err = np.max(np.abs(f_rot_coeff - f_rot_direct))
print(f"\nRotated field: max |sum_lm c'_lm Y_lm(r) - f(R^-1 r)| over {npts} points = {err:.1e}")
assert err < 1e-12
assert np.max(np.abs(f_rot_coeff.imag)) < 1e-12  # a real field stays real

power_before = np.array([np.sum(np.abs(coeffs[ell]) ** 2) for ell in range(LMAX + 1)])
power_after = np.array([np.sum(np.abs(rotated[ell]) ** 2) for ell in range(LMAX + 1)])
assert np.allclose(power_before, power_after, atol=TOL)
print("Degree power sum_m |c_lm|^2 is rotation invariant (D^l is unitary)")

# README eq. (7.8): D^l_{m0}(alpha, beta, gamma) = sqrt(4 pi/(2l+1)) conj(Y_l^m(beta, alpha))
for ell in [1, 2, 5]:
    D = wigner_D(ell, ALPHA, BETA, GAMMA)
    col0 = D[:, ell]  # column m = 0
    rhs = np.array([np.sqrt(4 * np.pi / (2 * ell + 1)) * np.conj(ylm(ell, ell - a, BETA, ALPHA))
                    for a in range(2 * ell + 1)])
    assert np.allclose(col0, rhs, atol=TOL)
# README eq. (7.9), addition theorem
ell = 6
t1, p1, t2, p2 = 0.9, 0.3, 2.1, 4.0  # two directions (colatitude, longitude), rad
cosg = np.cos(t1) * np.cos(t2) + np.sin(t1) * np.sin(t2) * np.cos(p1 - p2)  # cosine of the angle between them
lhs = lpmv(0, ell, cosg)
rhs = 4 * np.pi / (2 * ell + 1) * sum(ylm(ell, m, t1, p1) * np.conj(ylm(ell, m, t2, p2)) for m in range(-ell, ell + 1))
assert abs(lhs - rhs) < TOL
print("D^l_{m0} = sqrt(4pi/(2l+1)) Y_l^m*(beta, alpha) and the addition theorem verified")

# README eq. (7.10): orthogonality over the rotation group for integer j,
#   int dalpha sin(beta) dbeta dgamma conj(D^j_{m'm}) D^j'_{n'n} = 8 pi^2/(2j+1) delta_jj' delta_m'n' delta_mn.
# The alpha and gamma integrals of e^{i(m'-n')alpha} e^{i(m-n)gamma} give (2 pi)^2 delta delta exactly,
# so what remains to test is int_0^pi d^j_{m'm} d^j'_{m'm} sin(beta) dbeta = 2/(2j+1) delta_jj',
# done here by Gauss-Legendre quadrature in cos(beta) (exact for these polynomial integrands).
xq, wq = np.polynomial.legendre.leggauss(24)  # nodes in cos(beta) and weights
dq = {j: np.array([small_d(j, b) for b in np.arccos(xq)]) for j in (1, 2, 3)}  # d^j at the nodes
worst_orth = 0.0
for j in (1, 2, 3):
    for jp in (1, 2, 3):
        for mp in range(-min(j, jp), min(j, jp) + 1):
            for m in range(-min(j, jp), min(j, jp) + 1):
                integral = np.sum(wq * dq[j][:, j - mp, j - m] * dq[jp][:, jp - mp, jp - m])
                expected = 2.0 / (2 * j + 1) if j == jp else 0.0
                worst_orth = max(worst_orth, abs(integral - expected))
assert worst_orth < 1e-12, worst_orth
print(f"Orthogonality of D-matrix elements, README eq. (7.10): max error {worst_orth:.1e}")


# %% [markdown]
# ## 4. Real geodesy-normalised harmonics and the conversion formulas

# %%
def pbar(ell, m, x):
    """Fully normalised (4 pi) associated Legendre function of geodesy, README eq. (3.10).

    scipy's lpmv includes the Condon-Shortley phase (-1)^m; geodesy's P_lm does not."""
    plm = (-1) ** m * lpmv(m, ell, x)
    norm = np.sqrt((2 - (m == 0)) * (2 * ell + 1) * factorial(ell - m) / factorial(ell + m))
    return norm * plm


# quadrature grid, exact for the band limits used here
NTH, NPH = 48, 96
xg, wg = np.polynomial.legendre.leggauss(NTH)
TH, PH = np.meshgrid(np.arccos(xg), 2 * np.pi * np.arange(NPH) / NPH, indexing="ij")
WQ = wg[:, None] * (2 * np.pi / NPH) * np.ones_like(PH)  # weights, steradian

# (a) 4 pi normalisation: mean square over the sphere equals 1
for ell, m in [(2, 0), (2, 2), (5, 3), (8, 8)]:
    cosfun = pbar(ell, m, np.cos(TH)) * np.cos(m * PH)
    ms = np.sum(WQ * cosfun**2) / (4 * np.pi)
    assert abs(ms - 1) < 1e-12, (ell, m, ms)
    if m > 0:
        sinfun = pbar(ell, m, np.cos(TH)) * np.sin(m * PH)
        assert abs(np.sum(WQ * sinfun**2) / (4 * np.pi) - 1) < 1e-12
        # README eq. (3.11): Y_l^m = (-1)^m Pbar_lm e^{i m phi} / sqrt(8 pi)
        assert np.allclose(ylm(ell, m, TH, PH), (-1) ** m * pbar(ell, m, np.cos(TH)) * np.exp(1j * m * PH)
                           / np.sqrt(8 * np.pi), atol=1e-12)
print("\nGeodesy harmonics: mean square over the sphere = 1 (4 pi normalisation) verified")


def complex_to_geodesy(cl):
    """README eq. (3.13). cl: complex coefficients for one degree, ordered m = l..-l.
    Returns arrays Cbar[m], Sbar[m] for m = 0..l."""
    ell = (len(cl) - 1) // 2
    cbar, sbar = np.zeros(ell + 1), np.zeros(ell + 1)
    cbar[0] = cl[ell].real / np.sqrt(4 * np.pi)
    for m in range(1, ell + 1):
        cbar[m] = (-1) ** m * cl[ell - m].real / np.sqrt(2 * np.pi)
        sbar[m] = -((-1) ** m) * cl[ell - m].imag / np.sqrt(2 * np.pi)
    return cbar, sbar


def geodesy_to_complex(cbar, sbar):
    """README eq. (3.12). Inverse of complex_to_geodesy."""
    ell = len(cbar) - 1
    cl = np.zeros(2 * ell + 1, dtype=complex)
    cl[ell] = np.sqrt(4 * np.pi) * cbar[0]
    for m in range(1, ell + 1):
        cl[ell - m] = (-1) ** m * np.sqrt(2 * np.pi) * (cbar[m] - 1j * sbar[m])
        cl[ell + m] = np.sqrt(2 * np.pi) * (cbar[m] + 1j * sbar[m])
    return cl


def synth_geodesy(cs, theta, phi):
    """f = sum_l sum_{m>=0} Pbar_lm(cos theta) [Cbar_lm cos(m phi) + Sbar_lm sin(m phi)]."""
    out = np.zeros(np.broadcast(theta, phi).shape)
    for ell, (cbar, sbar) in cs.items():
        for m in range(ell + 1):
            out = out + pbar(ell, m, np.cos(theta)) * (cbar[m] * np.cos(m * phi) + sbar[m] * np.sin(m * phi))
    return out


cs = {ell: complex_to_geodesy(cl) for ell, cl in coeffs.items()}
f_complex = synth(coeffs, th_t, ph_t)
f_geodesy = synth_geodesy(cs, th_t, ph_t)
err = np.max(np.abs(f_complex - f_geodesy))
print(f"Complex vs geodesy synthesis of the same field: max difference {err:.1e}")
assert err < 1e-12
for ell, cl in coeffs.items():
    assert np.allclose(geodesy_to_complex(*cs[ell]), cl, atol=TOL)
    # Parseval: sum_m |c_lm|^2 = 4 pi sum_m (Cbar^2 + Sbar^2)
    assert abs(np.sum(np.abs(cl) ** 2) - 4 * np.pi * np.sum(cs[ell][0] ** 2 + cs[ell][1] ** 2)) < TOL
print("Round trip complex <-> geodesy and Parseval relation verified")

# %% [markdown]
# ## 5. Application: the Earth's degree-2 gravity field
#
# Fully normalised coefficients, rounded to the digits on which the EGM96 and EGM2008
# models agree (tide-free C20). C21 and S21 are of order 1e-10 to 1e-9 and are set to zero.

# %%
C20, C22, S22 = -4.8417e-4, 2.439e-6, -1.400e-6  # dimensionless, fully normalised
J2 = -np.sqrt(5) * C20  # conventional unnormalised zonal coefficient
print(f"\nEarth degree 2: J2 = -sqrt(5) Cbar_20 = {J2:.4e}")
assert abs(J2 - 1.0826e-3) < 1e-7  # the accepted value of J2, 1.0826e-3, to the digits quoted

c2 = geodesy_to_complex(np.array([C20, 0.0, C22]), np.array([0.0, 0.0, S22]))
print("  complex orthonormal coefficients c_2m, m = 2..-2:")
for a, val in enumerate(c2):
    print(f"    m = {2 - a:+d}: {val.real:+.4e} {val.imag:+.4e} i")

# longitude of the principal equatorial axis: the m = 2 term is A cos(2(phi - phi_0))
lam0 = 0.5 * np.arctan2(S22, C22)  # rad
amp22 = np.hypot(C22, S22)
print(f"  principal equatorial axis at longitude {np.degrees(lam0):.2f} deg (i.e. {abs(np.degrees(lam0)):.1f} W), "
      f"amplitude sqrt(C22^2 + S22^2) = {amp22:.4e}")
assert abs(np.degrees(lam0) + 14.93) < 0.02

# Rotate the FIELD actively by -lam0 about z (bring the bulge to the Greenwich meridian).
# For a z-rotation D^l_{m'm} = exp(-i m alpha) delta_{m'm}.
D2 = wigner_D(2, -lam0, 0.0, 0.0)
cbar_r, sbar_r = complex_to_geodesy(D2 @ c2)
print(f"  after rotating by {-np.degrees(lam0):+.2f} deg about z: C22' = {cbar_r[2]:.4e}, S22' = {sbar_r[2]:.1e}")
# tolerances are 1e-12 relative to the coefficient size (the coefficients themselves are ~1e-6)
assert abs(sbar_r[2]) < 1e-12 * amp22 and abs(cbar_r[2] - amp22) < 1e-12 * amp22
assert abs(cbar_r[0] - C20) < 1e-12 * abs(C20)

# A tilt: rotate the purely zonal J2 field about y by the obliquity. README eq. (7.8) predicts
# c'_2m = c_20 d^2_{m0}(beta).
beta_tilt = np.radians(23.44)  # obliquity of the ecliptic, rad
c_zonal = geodesy_to_complex(np.array([C20, 0.0, 0.0]), np.zeros(3))
c_tilt = wigner_D(2, 0.0, beta_tilt, 0.0) @ c_zonal
cb, sb = np.cos(beta_tilt), np.sin(beta_tilt)
d2_m0 = np.array([np.sqrt(3 / 8) * sb**2, -np.sqrt(3 / 2) * sb * cb, (3 * cb**2 - 1) / 2,
                  np.sqrt(3 / 2) * sb * cb, np.sqrt(3 / 8) * sb**2])  # d^2_{m0}, m = 2..-2
assert np.allclose(c_tilt, c_zonal[2] * d2_m0, rtol=0, atol=1e-12 * abs(c_zonal[2]))
# degree power is unchanged by the tilt: sum_m |c'_2m|^2 = |c_20|^2
assert abs(np.sum(np.abs(c_tilt) ** 2) / abs(c_zonal[2]) ** 2 - 1) < 1e-12
ct, st = complex_to_geodesy(c_tilt)
print(f"  zonal field tilted by 23.44 deg about y: Cbar_20' = {ct[0]:.4e}, Cbar_21' = {ct[1]:.4e}, "
      f"Cbar_22' = {ct[2]:.4e}")

# %% [markdown]
# ## 6. Figure

# %%
lat = np.linspace(-89.5, 89.5, 120)  # latitude, deg
lon = np.linspace(-180, 180, 241)  # longitude, deg
LON, LAT = np.meshgrid(np.radians(lon), np.radians(lat))
COLAT = np.pi / 2 - LAT
f0 = synth(coeffs, COLAT, LON).real
f1 = synth(rotated, COLAT, LON).real
# direct evaluation of f(R^-1 r) on the map grid
xyz = np.stack([np.sin(COLAT) * np.cos(LON), np.sin(COLAT) * np.sin(LON), np.cos(COLAT)])
xb = np.einsum("ij,jkl->ikl", R.T, xyz)
f1_direct = synth(coeffs, np.arccos(np.clip(xb[2], -1, 1)), np.arctan2(xb[1], xb[0])).real
assert np.max(np.abs(f1 - f1_direct)) < 1e-12

fig, ax = plt.subplots(2, 2, figsize=(12, 7))
vmax = np.max(np.abs(f0))
for a, (field, title) in zip(ax[0], [(f0, r"original field $f$, degrees 0-8"),
                                     (f1, r"rotated coefficients $c'_{\ell m'}=\sum_m D^{\ell}_{m'm}c_{\ell m}$")]):
    im = a.pcolormesh(lon, lat, field, cmap="RdBu_r", vmin=-vmax, vmax=vmax, shading="auto")
    a.set_title(title, fontsize=10)
    a.set_xlabel("longitude (deg)")
    a.set_ylabel("latitude (deg)")
    fig.colorbar(im, ax=a, fraction=0.025, label="field value (arbitrary units)")
im = ax[1, 0].pcolormesh(lon, lat, (f1 - f1_direct) * 1e15, cmap="RdBu_r", shading="auto")
ax[1, 0].set_title(r"difference from direct evaluation $f(R^{-1}\hat{\mathbf{r}})$ (rounding error)", fontsize=10)
ax[1, 0].set_xlabel("longitude (deg)")
ax[1, 0].set_ylabel("latitude (deg)")
fig.colorbar(im, ax=ax[1, 0], fraction=0.025, label=r"difference ($10^{-15}$, same units)")

betas = np.linspace(0, np.pi, 200)
dcurves = np.array([small_d(2, b) for b in betas])
labels = {(2, 2): r"$d^2_{0,0}=P_2(\cos\beta)$", (0, 2): r"$d^2_{2,0}$", (1, 2): r"$d^2_{1,0}$",
          (0, 0): r"$d^2_{2,2}$", (0, 4): r"$d^2_{2,-2}$"}
for (a_, b_), lab in labels.items():
    ax[1, 1].plot(np.degrees(betas), dcurves[:, a_, b_], label=lab)
ax[1, 1].axhline(0, color="0.7", lw=0.6)
ax[1, 1].set_xlabel(r"$\beta$ (deg)")
ax[1, 1].set_ylabel(r"$d^{2}_{m'm}(\beta)$ (dimensionless)")
ax[1, 1].set_title("Reduced rotation matrix elements for degree 2", fontsize=10)
ax[1, 1].legend(fontsize=8, ncol=2)
fig.tight_layout()
fig.savefig(FIG / "wigner_d_rotation.png", dpi=150, bbox_inches="tight")
print(f"\nSaved {FIG / 'wigner_d_rotation.png'}")
print("All checks passed.")
