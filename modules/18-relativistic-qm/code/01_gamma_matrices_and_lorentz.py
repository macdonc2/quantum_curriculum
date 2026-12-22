"""Gamma matrices, the Lorentz group on spinors, plane-wave spinors and C, P, T.

What it computes
----------------
Everything in sections 2, 4, 5, 6 and 10 of the README that can be checked by
multiplying 4x4 matrices, in natural units (hbar = c = 1), metric (+,-,-,-).

1. Gamma matrices in the Dirac, Weyl and Majorana bases: the Clifford algebra
   (4.5), Hermiticity, the unitary maps between bases, gamma^5, the trace and
   contraction identities (4.8)-(4.9), and the linear independence of the 16
   products.
2. The Lorentz algebra (2.2)-(2.3) in the vector and spinor representations,
   its split into two commuting su(2) algebras (2.5), and for a random finite
   transformation the covariance identity (5.2)
       Lambda_half^{-1} gamma^mu Lambda_half = Lambda^mu_nu gamma^nu,
   the pseudo-unitarity (5.5), and the sign change under a 2 pi rotation.
3. Plane-wave spinors u(p,s), v(p,s) of (6.2): Dirac equation, normalisation,
   spin sums (6.4), the boost from rest, the Gordon identity (7.4), and the
   transformation of the current u-bar gamma^mu u as a four-vector.
4. The Wigner rotation: two perpendicular boosts compose to a boost times a
   rotation by theta_W with tan(theta_W/2) = tanh(zeta_1/2) tanh(zeta_2/2).
   For small rapidities theta_W = zeta_1 zeta_2 / 2, the Thomas factor 1/2.
5. Helicity against chirality (6.6): a positive-helicity spinor of energy E
   has left-handed weight (E - p)/2E.
6. C, P and T on spinors (section 10): their action on the gamma matrices and
   on u and v, T^2 = -1, CPT = gamma^5, and the signs of the scalar,
   pseudoscalar, vector, axial-vector and tensor bilinears in the table of
   section 10.

Expected output: a list of checks, each printed with its residual; the script
asserts every one.  Two figures: helicity_chirality.png and
wigner_rotation.png.  Run time: about a second.
"""

# %%
from itertools import permutations, product
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.linalg import expm, sqrtm

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)

RNG = np.random.default_rng(18)  # seeded generator for the random Lorentz transformations
TOL = 1e-10  # tolerance for exact matrix identities (dimensionless)

ETA = np.diag([1.0, -1.0, -1.0, -1.0])  # Minkowski metric eta_{mu nu} = eta^{mu nu} (dimensionless)
I2 = np.eye(2, dtype=complex)  # 2x2 identity
I4 = np.eye(4, dtype=complex)  # 4x4 identity
Z2 = np.zeros((2, 2), dtype=complex)  # 2x2 zero block
SIG = [
    np.array([[0, 1], [1, 0]], dtype=complex),
    np.array([[0, -1j], [1j, 0]], dtype=complex),
    np.array([[1, 0], [0, -1]], dtype=complex),
]  # Pauli matrices sigma^1, sigma^2, sigma^3 (dimensionless)


def check(name, residual, tol=TOL):
    """Print a residual and assert that it is below tol."""
    print(f"  {name:<66s} residual = {residual:.2e}")
    assert residual < tol, f"FAILED: {name}"


def comm(a, b):
    return a @ b - b @ a


def acomm(a, b):
    return a @ b + b @ a


# %% [markdown]
# ## 1. Three bases for the gamma matrices

# %%
def gammas_dirac():
    """Dirac (standard) basis: gamma^0 diagonal. Used for the non-relativistic limit."""
    g0 = np.block([[I2, Z2], [Z2, -I2]])
    return [g0] + [np.block([[Z2, s], [-s, Z2]]) for s in SIG]


def gammas_weyl():
    """Weyl (chiral) basis: gamma^5 diagonal. Used for Lorentz transformations."""
    g0 = np.block([[Z2, I2], [I2, Z2]])
    return [g0] + [np.block([[Z2, s], [-s, Z2]]) for s in SIG]


def gammas_majorana():
    """Majorana basis: all four gamma matrices purely imaginary."""
    s1, s2, s3 = SIG
    return [
        np.block([[Z2, s2], [s2, Z2]]),
        np.block([[1j * s3, Z2], [Z2, 1j * s3]]),
        np.block([[Z2, -s2], [s2, Z2]]),
        np.block([[-1j * s1, Z2], [Z2, -1j * s1]]),
    ]


def gamma5(g):
    return 1j * g[0] @ g[1] @ g[2] @ g[3]


def levi_civita_upper():
    """epsilon^{mu nu rho sigma} with epsilon_{0123} = +1, hence epsilon^{0123} = -1."""
    eps = np.zeros((4, 4, 4, 4))
    for perm in permutations(range(4)):
        sign = np.linalg.det(np.eye(4)[list(perm)])
        eps[perm] = -sign
    return eps


EPS_UP = levi_civita_upper()

print("1. Gamma-matrix algebra")
for label, g in [("Dirac", gammas_dirac()), ("Weyl", gammas_weyl()), ("Majorana", gammas_majorana())]:
    g5 = gamma5(g)
    res = max(np.abs(acomm(g[m], g[n]) - 2 * ETA[m, n] * I4).max() for m in range(4) for n in range(4))
    check(f"[{label}] Clifford algebra {{g^mu, g^nu}} = 2 eta^(mu nu)", res)
    res = max(np.abs(g[m].conj().T - g[0] @ g[m] @ g[0]).max() for m in range(4))
    check(f"[{label}] (g^mu)^dagger = g^0 g^mu g^0", res)
    res = max(np.abs(acomm(g5, g[m])).max() for m in range(4)) + np.abs(g5 @ g5 - I4).max()
    check(f"[{label}] g5 anticommutes with g^mu and squares to 1", res)
    # traces
    res = max(abs(np.trace(g[m] @ g[n]) - 4 * ETA[m, n]) for m in range(4) for n in range(4))
    check(f"[{label}] Tr(g^mu g^nu) = 4 eta^(mu nu)", res)
    res = 0.0
    res5 = 0.0
    for m, n, r, s in product(range(4), repeat=4):
        tr = np.trace(g[m] @ g[n] @ g[r] @ g[s])
        expect = 4 * (ETA[m, n] * ETA[r, s] - ETA[m, r] * ETA[n, s] + ETA[m, s] * ETA[n, r])
        res = max(res, abs(tr - expect))
        tr5 = np.trace(g5 @ g[m] @ g[n] @ g[r] @ g[s])
        res5 = max(res5, abs(tr5 - 4j * EPS_UP[m, n, r, s]))
    check(f"[{label}] Tr of four gammas (4.8)", res)
    check(f"[{label}] Tr(g5 g^mu g^nu g^rho g^sigma) = 4i eps^(mu nu rho sigma)", res5)
    res = max(abs(np.trace(g[m] @ g[n] @ g[r])) for m, n, r in product(range(4), repeat=3))
    check(f"[{label}] trace of three gammas vanishes", res)
    # contraction identities (4.9): g^mu ... g_mu, with g_mu = eta_{mu mu} g^mu
    glow = [ETA[m, m] * g[m] for m in range(4)]
    res = np.abs(sum(g[m] @ glow[m] for m in range(4)) - 4 * I4).max()
    for n in range(4):
        res = max(res, np.abs(sum(g[m] @ g[n] @ glow[m] for m in range(4)) + 2 * g[n]).max())
        for r in range(4):
            lhs = sum(g[m] @ g[n] @ g[r] @ glow[m] for m in range(4))
            res = max(res, np.abs(lhs - 4 * ETA[n, r] * I4).max())
    check(f"[{label}] contraction identities (4.9)", res)

# The 16 matrices 1, g^mu, sigma^{mu nu} (mu<nu), g^mu g5, g5 span all 4x4 matrices.
g = gammas_dirac()
g5 = gamma5(g)
basis16 = [I4] + g + [0.5j * comm(g[m], g[n]) for m in range(4) for n in range(m + 1, 4)] + [x @ g5 for x in g] + [g5]
rank = np.linalg.matrix_rank(np.array([b.flatten() for b in basis16]))
print(f"  rank of the 16 products 1, g, sigma, g g5, g5: {rank}")
assert rank == 16

# Unitary maps between bases: g_W = U g_D U^dagger, g_M = U_M g_D U_M^dagger.
U_DW = np.block([[I2, -I2], [I2, I2]]) / np.sqrt(2)  # Dirac -> Weyl
res = max(np.abs(U_DW @ a @ U_DW.conj().T - b).max() for a, b in zip(gammas_dirac(), gammas_weyl()))
check("Weyl basis = U (Dirac basis) U^dagger, U = [[1,-1],[1,1]]/sqrt2", res)
s2 = SIG[1]
U_DM = np.block([[I2, s2], [s2, -I2]]) / np.sqrt(2)  # Dirac -> Majorana
res = max(np.abs(U_DM @ a @ U_DM.conj().T - b).max() for a, b in zip(gammas_dirac(), gammas_majorana()))
check("Majorana basis = U_M (Dirac basis) U_M^dagger", res)
res = max(np.abs(x.real).max() for x in gammas_majorana())
check("Majorana basis: all gamma^mu purely imaginary", res)
print("  gamma^5 in the Weyl basis:", np.real(np.diag(gamma5(gammas_weyl()))))

# %% [markdown]
# ## 2. The Lorentz algebra in the vector and spinor representations

# %%
def vector_generators():
    """(J^{mu nu})^alpha_beta = i (eta^{mu alpha} delta^nu_beta - eta^{nu alpha} delta^mu_beta)."""
    J = np.zeros((4, 4, 4, 4), dtype=complex)
    for m, n, a, b in product(range(4), repeat=4):
        J[m, n, a, b] = 1j * (ETA[m, a] * (n == b) - ETA[n, a] * (m == b))
    return J


def spinor_generators(g):
    """S^{mu nu} = (i/4) [gamma^mu, gamma^nu], eq. (5.3)."""
    S = np.zeros((4, 4, 4, 4), dtype=complex)
    for m, n in product(range(4), repeat=2):
        S[m, n] = 0.25j * comm(g[m], g[n])
    return S


def lorentz_algebra_residual(J):
    """Residual of (2.2): [J^{mn}, J^{rs}] = i(eta^{nr} J^{ms} - eta^{mr} J^{ns} - eta^{ns} J^{mr} + eta^{ms} J^{nr})."""
    res = 0.0
    for m, n, r, s in product(range(4), repeat=4):
        lhs = comm(J[m, n], J[r, s])
        rhs = 1j * (ETA[n, r] * J[m, s] - ETA[m, r] * J[n, s] - ETA[n, s] * J[m, r] + ETA[m, s] * J[n, r])
        res = max(res, np.abs(lhs - rhs).max())
    return res


def rot_boost(J):
    """J^i = (1/2) eps^{ijk} J^{jk},  K^i = J^{0i}."""
    rot = [J[2, 3], J[3, 1], J[1, 2]]
    boost = [J[0, 1], J[0, 2], J[0, 3]]
    return rot, boost


EPS3 = np.zeros((3, 3, 3))  # three-dimensional Levi-Civita symbol
for i, j, k in permutations(range(3)):
    EPS3[i, j, k] = np.linalg.det(np.eye(3)[[i, j, k]])

G_W = gammas_weyl()
J_VEC = vector_generators()
S_SPIN = spinor_generators(G_W)

print("\n2. Lorentz algebra")
check("vector representation satisfies (2.2)", lorentz_algebra_residual(J_VEC))
check("spinor representation S = (i/4)[g,g] satisfies (2.2)", lorentz_algebra_residual(S_SPIN))

for label, gen in [("vector", J_VEC), ("spinor", S_SPIN)]:
    rot, boost = rot_boost(gen)
    res = 0.0
    for i, j in product(range(3), repeat=2):
        res = max(res, np.abs(comm(rot[i], rot[j]) - 1j * sum(EPS3[i, j, k] * rot[k] for k in range(3))).max())
        res = max(res, np.abs(comm(rot[i], boost[j]) - 1j * sum(EPS3[i, j, k] * boost[k] for k in range(3))).max())
        res = max(res, np.abs(comm(boost[i], boost[j]) + 1j * sum(EPS3[i, j, k] * rot[k] for k in range(3))).max())
    check(f"[{label}] [J,J]=iJ, [J,K]=iK, [K,K]=-iJ  (2.3)", res)
    # two commuting su(2): N_pm = (J +- iK)/2
    Np = [(rot[i] + 1j * boost[i]) / 2 for i in range(3)]
    Nm = [(rot[i] - 1j * boost[i]) / 2 for i in range(3)]
    res = 0.0
    for i, j in product(range(3), repeat=2):
        res = max(res, np.abs(comm(Np[i], Nm[j])).max())
        res = max(res, np.abs(comm(Np[i], Np[j]) - 1j * sum(EPS3[i, j, k] * Np[k] for k in range(3))).max())
        res = max(res, np.abs(comm(Nm[i], Nm[j]) - 1j * sum(EPS3[i, j, k] * Nm[k] for k in range(3))).max())
    check(f"[{label}] N_+ and N_- are commuting su(2) algebras (2.5)", res)
    cas_p = sum(x @ x for x in Np)
    cas_m = sum(x @ x for x in Nm)
    print(f"    Casimir N_+^2 eigenvalues: {np.round(np.linalg.eigvals(cas_p).real, 6)}")
    print(f"    Casimir N_-^2 eigenvalues: {np.round(np.linalg.eigvals(cas_m).real, 6)}")

# In the Weyl basis the rotation generator is Sigma/2 and the boost generator is -+ i sigma/2.
rot, boost = rot_boost(S_SPIN)
res = max(np.abs(rot[i] - 0.5 * np.block([[SIG[i], Z2], [Z2, SIG[i]]])).max() for i in range(3))
res += max(np.abs(boost[i] + 0.5j * np.block([[SIG[i], Z2], [Z2, -SIG[i]]])).max() for i in range(3))
check("Weyl basis: S^{ij} = eps^{ijk} Sigma^k / 2,  S^{0i} = -(i/2) diag(sigma^i, -sigma^i)", res)


def omega_from(theta, zeta):
    """Antisymmetric omega_{mu nu} for rotation vector theta and rapidity vector zeta.

    omega_{ij} = eps_{ijk} theta^k, omega_{0i} = zeta^i, so that
    -(i/2) omega_{mu nu} J^{mu nu} = -i theta.J - i zeta.K .
    """
    om = np.zeros((4, 4))
    for i in range(3):
        om[0, i + 1] = zeta[i]
        om[i + 1, 0] = -zeta[i]
        for j in range(3):
            om[i + 1, j + 1] = sum(EPS3[i, j, k] * theta[k] for k in range(3))
    return om


def finite(J, om):
    """exp(-(i/2) omega_{mu nu} J^{mu nu})."""
    gen = sum(om[m, n] * J[m, n] for m in range(4) for n in range(4))
    return expm(-0.5j * gen)


print("\n   Finite transformations")
theta = RNG.normal(size=3)  # rotation vector (rad)
zeta = RNG.normal(size=3)  # rapidity vector (dimensionless)
om = omega_from(theta, zeta)
LAM = finite(J_VEC, om).real  # Lambda^mu_nu
LAM_HALF = finite(S_SPIN, om)  # Lambda_{1/2}
check("Lambda^T eta Lambda = eta", np.abs(LAM.T @ ETA @ LAM - ETA).max())
LH_INV = np.linalg.inv(LAM_HALF)
res = max(np.abs(LH_INV @ G_W[m] @ LAM_HALF - sum(LAM[m, n] * G_W[n] for n in range(4))).max() for m in range(4))
check("Lambda_half^-1 g^mu Lambda_half = Lambda^mu_nu g^nu  (5.2)", res)
check("Lambda_half^dagger g^0 Lambda_half = g^0  (5.5)", np.abs(LAM_HALF.conj().T @ G_W[0] @ LAM_HALF - G_W[0]).max())
nonunit = np.abs(LAM_HALF.conj().T @ LAM_HALF - I4).max()
print(f"  Lambda_half is not unitary for a boost: max|L^dag L - 1| = {nonunit:.3f}")
assert nonunit > 1e-3

# Explicit boost along x with rapidity zeta: t' = t cosh + x sinh.
z0 = 0.7  # rapidity (dimensionless)
Lx = finite(J_VEC, omega_from([0, 0, 0], [z0, 0, 0])).real
expect = np.eye(4)
expect[0, 0] = expect[1, 1] = np.cosh(z0)
expect[0, 1] = expect[1, 0] = np.sinh(z0)
check("boost along x is [[cosh, sinh],[sinh, cosh]] (active)", np.abs(Lx - expect).max())
# Rotation by theta about z is counter-clockwise (active).
t0 = 0.4  # rotation angle (rad)
Rz = finite(J_VEC, omega_from([0, 0, t0], [0, 0, 0])).real
expect = np.eye(4)
expect[1, 1] = expect[2, 2] = np.cos(t0)
expect[1, 2] = -np.sin(t0)
expect[2, 1] = np.sin(t0)
check("rotation about z is the active counter-clockwise rotation", np.abs(Rz - expect).max())
# 2 pi rotation: +1 on vectors, -1 on spinors.
om2pi = omega_from([0, 0, 2 * np.pi], [0, 0, 0])
check("rotation by 2 pi on a vector = +1", np.abs(finite(J_VEC, om2pi) - np.eye(4)).max())
check("rotation by 2 pi on a spinor = -1", np.abs(finite(S_SPIN, om2pi) + I4).max())

# %% [markdown]
# ## 3. Plane-wave spinors

# %%
M = 1.0  # particle mass (energy units; everything below is in units of M)
SIG4 = [I2] + SIG  # sigma^mu = (1, sigma)
SIGBAR4 = [I2] + [-s for s in SIG]  # sigma-bar^mu = (1, -sigma)


def fourvec(p3, m=M):
    """On-shell four-momentum p^mu = (E, p) for three-momentum p3."""
    p3 = np.asarray(p3, dtype=float)
    return np.concatenate([[np.sqrt(m**2 + p3 @ p3)], p3])


def p_dot(mats, p):
    """p.sigma = p^0 - p.sigma (for mats = SIG4) or p.sigma-bar = p^0 + p.sigma (for SIGBAR4)."""
    return p[0] * mats[0] - sum(p[i] * mats[i] for i in (1, 2, 3))


def u_spinor(p, xi):
    """u(p) = (sqrt(p.sigma) xi, sqrt(p.sigma-bar) xi) in the Weyl basis, eq. (6.2)."""
    return np.concatenate([sqrtm(p_dot(SIG4, p)) @ xi, sqrtm(p_dot(SIGBAR4, p)) @ xi])


def v_spinor(p, eta):
    """v(p) = (sqrt(p.sigma) eta, -sqrt(p.sigma-bar) eta) in the Weyl basis, eq. (6.2)."""
    return np.concatenate([sqrtm(p_dot(SIG4, p)) @ eta, -sqrtm(p_dot(SIGBAR4, p)) @ eta])


def slash(p, g=G_W):
    """p-slash = gamma^mu p_mu."""
    return p[0] * g[0] - sum(p[i] * g[i] for i in (1, 2, 3))


def bar(w, g=G_W):
    """Dirac adjoint w-bar = w^dagger gamma^0 (a row vector)."""
    return w.conj() @ g[0]


XI = [np.array([1, 0], dtype=complex), np.array([0, 1], dtype=complex)]  # spin up/down along z
p = fourvec([0.3, -1.1, 0.8])  # a generic on-shell momentum (units of M)
us = [u_spinor(p, x) for x in XI]
vs = [v_spinor(p, x) for x in XI]

print("\n3. Plane-wave spinors, p =", np.round(p, 4))
check("(p-slash - m) u = 0", max(np.abs((slash(p) - M * I4) @ w).max() for w in us))
check("(p-slash + m) v = 0", max(np.abs((slash(p) + M * I4) @ w).max() for w in vs))
res = max(abs(bar(us[r]) @ us[s] - 2 * M * (r == s)) for r in range(2) for s in range(2))
res += max(abs(bar(vs[r]) @ vs[s] + 2 * M * (r == s)) for r in range(2) for s in range(2))
check("u-bar u = 2m, v-bar v = -2m", res)
res = max(abs(us[r].conj() @ us[s] - 2 * p[0] * (r == s)) for r in range(2) for s in range(2))
res += max(abs(vs[r].conj() @ vs[s] - 2 * p[0] * (r == s)) for r in range(2) for s in range(2))
check("u^dag u = v^dag v = 2E", res)
res = max(abs(bar(us[r]) @ vs[s]) for r in range(2) for s in range(2))
check("u-bar v = 0", res)
sum_u = sum(np.outer(w, bar(w)) for w in us)
sum_v = sum(np.outer(w, bar(w)) for w in vs)
check("spin sum: sum u u-bar = p-slash + m  (6.4)", np.abs(sum_u - (slash(p) + M * I4)).max())
check("spin sum: sum v v-bar = p-slash - m  (6.4)", np.abs(sum_v - (slash(p) - M * I4)).max())
res = max(np.abs(np.array([bar(w) @ G_W[m] @ w for m in range(4)]) - 2 * p).max() for w in us + vs)
check("current u-bar g^mu u = v-bar g^mu v = 2 p^mu", res)

# u(p) is the boost of the rest-frame spinor sqrt(m) (xi, xi).
phat = p[1:] / np.linalg.norm(p[1:])
rap = np.arctanh(np.linalg.norm(p[1:]) / p[0])  # rapidity of the momentum (dimensionless)
boost_half = finite(S_SPIN, omega_from([0, 0, 0], rap * phat))
res = max(np.abs(boost_half @ u_spinor(fourvec([0, 0, 0]), x) - u_spinor(p, x)).max() for x in XI)
check("u(p) = Lambda_half(boost) u(rest)", res)

# General Lorentz transformation: Lambda_half u(p) solves the Dirac equation at Lambda p,
# and u-bar gamma^mu u transforms as a vector.
p_new = LAM @ p
w = LAM_HALF @ us[0]
check("Lambda_half u(p) satisfies (p'-slash - m) u' = 0 with p' = Lambda p", np.abs((slash(p_new) - M * I4) @ w).max())
cur = np.array([bar(w) @ G_W[m] @ w for m in range(4)])
check("current of the transformed spinor = 2 Lambda p", np.abs(cur - 2 * p_new).max())
check("scalar u-bar u unchanged by Lambda_half", abs(bar(w) @ w - 2 * M))

# Dirac-basis form (6.3): u = sqrt(E+m) (xi, sigma.p/(E+m) xi).
E = p[0]
sp = sum(p[i + 1] * SIG[i] for i in range(3))
res = 0.0
for x, w in zip(XI, us):
    u_dirac = np.sqrt(E + M) * np.concatenate([x, sp @ x / (E + M)])
    res = max(res, np.abs(U_DW.conj().T @ w - u_dirac).max())
check("Dirac-basis form u = sqrt(E+m) (xi, sigma.p xi/(E+m))  (6.3)", res)
res = 0.0
for x, w in zip(XI, vs):
    v_dirac = -np.sqrt(E + M) * np.concatenate([sp @ x / (E + M), x])
    res = max(res, np.abs(U_DW.conj().T @ w - v_dirac).max())
check("Dirac-basis form v = -sqrt(E+m) (sigma.p eta/(E+m), eta)  (6.3)", res)

# Gordon identity (7.4).
p2 = fourvec([-0.6, 0.2, 1.4])
q = p2 - p  # momentum transfer q = p' - p
SIGMA_MN = [[0.5j * comm(G_W[m], G_W[n]) for n in range(4)] for m in range(4)]  # sigma^{mu nu}
q_low = ETA @ q
res = 0.0
for x1, x2 in product(XI, repeat=2):
    ua, ub = u_spinor(p, x1), u_spinor(p2, x2)
    for m in range(4):
        lhs = bar(ub) @ G_W[m] @ ua
        mag = sum(1j * SIGMA_MN[m][n] * q_low[n] for n in range(4))
        rhs = bar(ub) @ ((p + p2)[m] * I4 + mag) @ ua / (2 * M)
        res = max(res, abs(lhs - rhs))
check("Gordon identity (7.4)", res)

# %% [markdown]
# ## 4. Wigner rotation of two perpendicular boosts

# %%
def wigner_angle(z1, z2):
    """Rotation angle left over when a boost z1 along x is followed by a boost z2 along y.

    Lambda = B_y(z2) B_x(z1) = R(theta_W) B(single boost).  Extracted from the spinor
    representation by a polar decomposition: Lambda_half = U P with U unitary (the
    rotation) and P Hermitian positive (the boost).
    """
    lh = finite(S_SPIN, omega_from([0, 0, 0], [0, z2, 0])) @ finite(S_SPIN, omega_from([0, 0, 0], [z1, 0, 0]))
    pos = sqrtm(lh.conj().T @ lh)
    uni = lh @ np.linalg.inv(pos)
    # uni = exp(-i theta_W Sigma_z / 2): a rotation by +theta_W about z. Read the angle off the (0,0) entry.
    return -2 * np.angle(uni[0, 0])


print("\n4. Wigner rotation")
ZS = np.linspace(0.02, 3.0, 60)  # rapidities (dimensionless)
num = np.array([wigner_angle(z, z) for z in ZS])
ana = 2 * np.arctan(np.tanh(ZS / 2) ** 2)
check("tan(theta_W/2) = tanh(z1/2) tanh(z2/2), equal rapidities", np.abs(num - ana).max(), 1e-8)
z_small = 1e-3
ratio = wigner_angle(z_small, z_small) / (0.5 * z_small**2)
print(f"  small rapidities: theta_W / (z1 z2 / 2) = {ratio:.8f}   (Thomas factor 1/2, from [K^1,K^2] = -i J^3)")
assert abs(ratio - 1) < 1e-5

fig, ax = plt.subplots(figsize=(5.4, 3.8))
vel = np.tanh(ZS)  # speed of each boost in units of c
ax.plot(vel, np.degrees(num), "k-", lw=1.8, label="numerical (polar decomposition)")
ax.plot(vel, np.degrees(ana), "C1--", lw=1.2, label=r"$2\arctan[\tanh^2(\zeta/2)]$")
ax.plot(vel, np.degrees(0.5 * vel**2), "C0:", lw=1.2, label=r"Thomas limit $v^2/2$")
ax.set_xlabel("speed of each boost, $v/c$")
ax.set_ylabel("Wigner rotation angle (degrees)")
ax.set_title("Two perpendicular boosts leave a rotation")
ax.legend(frameon=False, fontsize=8)
ax.grid(alpha=0.3)
fig.savefig(FIG / "wigner_rotation.png", dpi=150, bbox_inches="tight")
plt.close(fig)

# %% [markdown]
# ## 5. Helicity against chirality

# %%
G5_W = gamma5(G_W)
P_L = (I4 - G5_W) / 2  # left-chirality projector
P_R = (I4 + G5_W) / 2  # right-chirality projector

print("\n5. Helicity and chirality")
PS = np.logspace(-2, 3, 200)  # momentum in units of m
left_weight = np.empty_like(PS)
for i, pz in enumerate(PS):
    pp = fourvec([0, 0, pz])
    w = u_spinor(pp, XI[0])  # spin along +z = positive helicity for p along +z
    left_weight[i] = np.real(w.conj() @ P_L @ w) / np.real(w.conj() @ w)
EN = np.sqrt(1 + PS**2)
check("left-chirality weight of a positive-helicity spinor = (E-p)/2E  (6.6)", np.abs(left_weight - (EN - PS) / (2 * EN)).max())
# helicity operator commutes with the free Hamiltonian, chirality does not
pp = fourvec([0.2, 0.5, -0.9])
alpha = [G_W[0] @ G_W[i] for i in (1, 2, 3)]
H_free = sum(pp[i + 1] * alpha[i] for i in range(3)) + M * G_W[0]
Sigma = [np.block([[s, Z2], [Z2, s]]) for s in SIG]
hel = 0.5 * sum(pp[i + 1] * Sigma[i] for i in range(3)) / np.linalg.norm(pp[1:])
check("[H, helicity] = 0", np.abs(comm(H_free, hel)).max())
check("[H, gamma5] = 2 m gamma^0 gamma5", np.abs(comm(H_free, G5_W) - 2 * M * G_W[0] @ G5_W).max())
w10 = u_spinor(fourvec([0, 0, 10.0]), XI[0])  # positive-helicity spinor at p = 10 m
frac10 = np.real(w10.conj() @ P_L @ w10) / np.real(w10.conj() @ w10)
print(f"  wrong-chirality weight at p = 10 m: {frac10:.4e}   (m^2/4p^2 = {1 / 400:.4e})")

fig, ax = plt.subplots(figsize=(5.4, 3.8))
ax.loglog(PS, left_weight, "k-", lw=1.8, label="left-chirality weight, $(E-p)/2E$")
ax.loglog(PS, 1 - left_weight, "C3-", lw=1.8, label="right-chirality weight, $(E+p)/2E$")
ax.loglog(PS, 1 / (4 * PS**2), "C0:", lw=1.2, label=r"$m^2/4p^2$")
ax.set_xlabel("momentum $p/m$")
ax.set_ylabel("weight in a positive-helicity $u(p)$")
ax.set_ylim(1e-7, 2)
ax.set_title("Helicity equals chirality only as $m/E \\to 0$")
ax.legend(frameon=False, fontsize=8)
ax.grid(alpha=0.3, which="both")
fig.savefig(FIG / "helicity_chirality.png", dpi=150, bbox_inches="tight")
plt.close(fig)

# %% [markdown]
# ## 6. C, P and T

# %%
print("\n6. Discrete symmetries (Weyl basis; the same matrices work in the Dirac basis)")
C_MAT = -1j * G_W[2]  # psi_C = C_MAT psi^*  (eq. 10.2)
T_MAT = G_W[1] @ G_W[3]  # psi_T(t,x) = T_MAT psi^*(-t,x)
P_MAT = G_W[0]  # psi_P(t,x) = P_MAT psi(t,-x)

# C: (-i g^2) g^mu* (-i g^2)^-1 = -g^mu, which reverses the sign of the charge in (i D-slash - m) psi = 0.
res = max(np.abs(C_MAT @ G_W[m].conj() @ np.linalg.inv(C_MAT) + G_W[m]).max() for m in range(4))
check("C g^mu* C^-1 = -g^mu", res)
check("charge conjugation twice is the identity: C C^* = 1", np.abs(C_MAT @ C_MAT.conj() - I4).max())
# C maps u(p, xi) to v(p, eta) with eta = -i sigma^2 xi^*: the spin-flipped two-spinor.
res = 0.0
for x in XI:
    eta = -1j * SIG[1] @ x.conj()
    res = max(res, np.abs(C_MAT @ u_spinor(p, x).conj() - v_spinor(p, eta)).max())
check("-i g^2 u(p,xi)^* = v(p, -i sigma^2 xi^*)", res)
# P: g^0 u(p-tilde) = u(p),  g^0 v(p-tilde) = -v(p): opposite intrinsic parity.
p_tilde = p * np.array([1, -1, -1, -1])
res = max(np.abs(P_MAT @ u_spinor(p_tilde, x) - u_spinor(p, x)).max() for x in XI)
res += max(np.abs(P_MAT @ v_spinor(p_tilde, x) + v_spinor(p, x)).max() for x in XI)
check("g^0 u(-p) = +u(p),  g^0 v(-p) = -v(p)", res)
res = max(np.abs(P_MAT @ G_W[m] @ P_MAT - (1 if m == 0 else -1) * G_W[m]).max() for m in range(4))
check("g^0 g^mu g^0 = (g^0, -g^i)", res)
# T: T g^mu* T^-1 = (g^0, -g^i);  antiunitary T = T_MAT K squares to -1 (Kramers).
T_INV = np.linalg.inv(T_MAT)
res = max(np.abs(T_MAT @ G_W[m].conj() @ T_INV - (1 if m == 0 else -1) * G_W[m]).max() for m in range(4))
check("T g^mu* T^-1 = (g^0, -g^i)", res)
check("(T K)^2 = T T^* = -1", np.abs(T_MAT @ T_MAT.conj() + I4).max())
# T reverses momentum and spin: T u(p,xi)^* is proportional to u(p-tilde, flipped spin).
res = 0.0
for x in XI:
    flipped = -1j * SIG[1] @ x.conj()
    a = T_MAT @ u_spinor(p, x).conj()
    b = u_spinor(p_tilde, flipped)
    phase = (b.conj() @ a) / (b.conj() @ b)
    res = max(res, np.abs(a - phase * b).max() + abs(abs(phase) - 1))
check("g^1 g^3 u(p,xi)^* = phase x u(-p, flipped spin)", res)
# CPT acts on the wavefunction as gamma^5 (times a phase), with no complex conjugation left over.
cpt = P_MAT @ C_MAT @ T_MAT.conj()
phase = cpt[np.nonzero(G5_W)][0] / G5_W[np.nonzero(G5_W)][0]
check("P C T = phase x gamma5", np.abs(cpt - phase * G5_W).max() + abs(abs(phase) - 1))

# Transformation of the bilinears (section 10 table), checked on a random c-number spinor.
# Columns: scalar, pseudoscalar, vector (mu = 0, i), axial vector (mu = 0, i),
# tensor (sigma^{01}: one time index; sigma^{12}: two space indices).
psi = RNG.normal(size=4) + 1j * RNG.normal(size=4)  # a random spinor


def bilinears(w):
    """(S, P, V^0, V^1, A^0, A^1, T^01, T^12) for the spinor w; all eight are real."""
    mats = [I4, 1j * G5_W, G_W[0], G_W[1], G_W[0] @ G5_W, G_W[1] @ G5_W, SIGMA_MN[0][1], SIGMA_MN[1][2]]
    return np.real(np.array([bar(w) @ mat @ w for mat in mats]))


base = bilinears(psi)
assert np.abs(base).min() > 1e-3, "a bilinear of the test spinor is accidentally zero; the sign checks would be vacuous"
SIGNS_P = np.array([+1, -1, +1, -1, -1, +1, -1, +1])  # parity
SIGNS_T = np.array([+1, -1, +1, -1, +1, -1, +1, -1])  # time reversal
SIGNS_C_FIELD = np.array([+1, +1, -1, -1, +1, +1, -1, -1])  # charge conjugation of the quantised field
check("P on bilinears: S +, P -, V (+,-), A (-,+), T (-,+)", np.abs(bilinears(P_MAT @ psi) - SIGNS_P * base).max())
check("T on bilinears: S +, P -, V (+,-), A (+,-), T (+,-)", np.abs(bilinears(T_MAT @ psi.conj()) - SIGNS_T * base).max())
# CPT row of the table: the product of the three rows; on the wavefunction CPT is gamma^5 psi(-x).
SIGNS_CPT = SIGNS_P * SIGNS_T * SIGNS_C_FIELD
assert np.array_equal(SIGNS_CPT, [+1, +1, -1, -1, -1, -1, +1, +1])
# gamma^5 alone gives minus these signs on a c-number spinor, for the same reason as C below.
check("gamma5 on c-number bilinears = -(CPT signs of the table)", np.abs(bilinears(G5_W @ psi) + SIGNS_CPT * base).max())
# For a c-number wavefunction every C sign is opposite to the field-theory one: the density
# psi^dagger psi of the conjugate solution is still positive.  The extra minus sign of the
# quantised theory comes from anticommuting the two fields (Module 19).
check("C on c-number bilinears = -(field-theory signs)", np.abs(bilinears(C_MAT @ psi.conj()) + SIGNS_C_FIELD * base).max())
# A Majorana spinor (psi_L, i sigma^2 psi_L^*) is its own charge conjugate.
chi_l = RNG.normal(size=2) + 1j * RNG.normal(size=2)
psi_m = np.concatenate([chi_l, 1j * SIG[1] @ chi_l.conj()])
check("Majorana spinor: -i g^2 psi_M^* = psi_M", np.abs(C_MAT @ psi_m.conj() - psi_m).max())

print("\nAll checks passed.")
