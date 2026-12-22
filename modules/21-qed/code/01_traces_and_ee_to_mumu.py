"""Module 21, script 01: trace technology and e+ e- -> mu+ mu- with explicit matrices.

What the script does
--------------------
1. Builds the Dirac matrices in the Dirac and Weyl bases and checks, with random four-vectors,
   the trace and contraction identities of README section 3 (eqs. 3.3-3.5).  Every identity is
   basis independent, so both bases must give the same numbers.
2. Builds explicit spinors u(p,s), v(p,s), checks the spin sums (README eq. 3.1), then computes
   the e+ e- -> mu+ mu- amplitude (README eq. 4.1) for all 16 spin configurations, with both
   masses kept.  The brute-force spin average is compared with the trace result (README eq. 4.3)
   and, for m_e -> 0, with the centre-of-mass formula (README eq. 4.4).
3. Helicity amplitudes at high energy: only four of the sixteen survive, with
   |M|^2 = e^4 (1 +- cos theta)^2 (README eq. 4.6).
4. Total cross section (README eq. 4.5) by numerical integration; the value in nb at several
   collider energies.
5. Data: the JADE angular distributions at sqrt(s) = 13.8, 22.0, 34.4 and 42.4 GeV
   (JADE collaboration, Z. Phys. C 26, 507 (1985), numbers as tabulated in J. S. Wilson,
   arXiv:2407.03468, tables 1 and 2).  Compared with lowest-order QED, alpha^2 (1+cos^2)/4,
   and with the lowest-order electroweak formula including Z exchange (README eq. 4.7).
   Caveat on the normalisation: Wilson's captions label the numbers (s/w) dsigma/dcos(theta);
   their size (about 5 nb GeV^2 at cos(theta) = 0) matches s dsigma/dOmega, which is how they
   are used here (the other reading would put every point 2 pi below QED).  Whether the table
   is corrected for initial-state radiation I have not been able to check; treat agreement at
   the 5 per cent level as the meaningful statement.
6. The numerator algebra of the one-loop vertex (README eq. 10.4), checked between on-shell
   spinors for random Feynman parameters, and the Gordon identity (README eq. 10.2).

Units: natural units, hbar = c = 1; energies in GeV, cross sections converted with
(hbar c)^2 = 0.3894 mb GeV^2.

Expect: all assertions pass; figure figures/ee_mumu.png with three panels.

Run from the repository root:
  .venv/bin/python modules/21-qed/code/01_traces_and_ee_to_mumu.py
"""
# %%
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import constants as sc
from scipy.integrate import quad

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)
rng = np.random.default_rng(21)

# %% [markdown]
# ## Constants

# %%
ALPHA = sc.fine_structure  # fine-structure constant, dimensionless
E2 = 4 * np.pi * ALPHA  # e^2 in Heaviside-Lorentz natural units, dimensionless
HBARC = sc.hbar * sc.c / sc.e / 1e9 * 1e15  # hbar c in GeV fm
GEV2_TO_NB = HBARC**2 * 1e7  # (hbar c)^2 in nb GeV^2 (1 fm^2 = 10 mb = 1e7 nb)
M_E = sc.physical_constants["electron mass energy equivalent in MeV"][0] / 1e3  # GeV
M_MU = sc.physical_constants["muon mass energy equivalent in MeV"][0] / 1e3  # GeV
print(f"alpha^-1 = {1/ALPHA:.6f},  (hbar c)^2 = {GEV2_TO_NB:.5e} nb GeV^2")

ETA = np.diag([1.0, -1.0, -1.0, -1.0])  # metric, mostly minus
I2 = np.eye(2, dtype=complex)
Z2 = np.zeros((2, 2), dtype=complex)
SIG = [
    np.array([[0, 1], [1, 0]], dtype=complex),
    np.array([[0, -1j], [1j, 0]], dtype=complex),
    np.array([[1, 0], [0, -1]], dtype=complex),
]  # Pauli matrices


def gammas(basis):
    """Return [gamma^0..gamma^3] (upper index) in the Dirac or Weyl basis."""
    if basis == "dirac":
        g0 = np.block([[I2, Z2], [Z2, -I2]])
    else:
        g0 = np.block([[Z2, I2], [I2, Z2]])
    return [g0] + [np.block([[Z2, s], [-s, Z2]]) for s in SIG]


def slash(G, a):
    """a-slash = gamma^mu a_mu for a four-vector with upper components a."""
    al = ETA @ a
    return sum(al[mu] * G[mu] for mu in range(4))


def dot(a, b):
    """Minkowski product a.b of two four-vectors (upper components)."""
    return a @ ETA @ b


# %% [markdown]
# ## 1. Trace and contraction identities

# %%
a, b, c, d, f, h = rng.normal(size=(6, 4))  # random real four-vectors, arbitrary units
max_err = 0.0
for basis in ("dirac", "weyl"):
    G = gammas(basis)
    g5 = 1j * G[0] @ G[1] @ G[2] @ G[3]
    sa, sb, sc_, sd, sf, sh = (slash(G, v) for v in (a, b, c, d, f, h))
    one = np.eye(4)
    checks = {}
    # Clifford algebra
    checks["Clifford"] = max(
        np.abs(G[m] @ G[n] + G[n] @ G[m] - 2 * ETA[m, n] * one).max() for m in range(4) for n in range(4)
    )
    checks["Tr(ab) = 4 a.b"] = abs(np.trace(sa @ sb) - 4 * dot(a, b))
    checks["Tr(abc) = 0"] = abs(np.trace(sa @ sb @ sc_))
    t4 = 4 * (dot(a, b) * dot(c, d) - dot(a, c) * dot(b, d) + dot(a, d) * dot(b, c))
    checks["Tr(abcd)"] = abs(np.trace(sa @ sb @ sc_ @ sd) - t4)
    # six gammas: recursion Tr(a1...a6) = sum_k (-1)^k (a1.ak) Tr(rest)
    vecs = [a, b, c, d, f, h]

    def tr4(w, x, y, z):
        return 4 * (dot(w, x) * dot(y, z) - dot(w, y) * dot(x, z) + dot(w, z) * dot(x, y))

    t6 = 0.0
    for k in range(1, 6):
        rest = [vecs[j] for j in range(1, 6) if j != k]
        t6 += (-1) ** (k + 1) * dot(vecs[0], vecs[k]) * tr4(*rest)
    checks["Tr(abcdfh)"] = abs(np.trace(sa @ sb @ sc_ @ sd @ sf @ sh) - t6)
    checks["Tr(g5 ab) = 0"] = abs(np.trace(g5 @ sa @ sb))
    # Tr(g5 a b c d) = 4 i eps^{mu nu rho sigma} a_mu b_nu c_rho d_sigma with eps^{0123} = -1,
    # equivalently -4 i eps with eps^{0123} = +1 (README eq. 3.4)
    lower = np.array([ETA @ v for v in (a, b, c, d)])
    eps_contr = -np.linalg.det(lower)  # eps^{0123} = -1
    checks["Tr(g5 abcd)"] = abs(np.trace(g5 @ sa @ sb @ sc_ @ sd) - 4j * eps_contr)
    # contractions
    Gl = [ETA[m, m] * G[m] for m in range(4)]  # gamma_mu
    checks["g^mu g_mu = 4"] = np.abs(sum(G[m] @ Gl[m] for m in range(4)) - 4 * one).max()
    checks["g^mu a g_mu = -2a"] = np.abs(sum(G[m] @ sa @ Gl[m] for m in range(4)) + 2 * sa).max()
    checks["g^mu ab g_mu = 4 a.b"] = np.abs(sum(G[m] @ sa @ sb @ Gl[m] for m in range(4)) - 4 * dot(a, b) * one).max()
    checks["g^mu abc g_mu = -2cba"] = np.abs(sum(G[m] @ sa @ sb @ sc_ @ Gl[m] for m in range(4)) + 2 * sc_ @ sb @ sa).max()
    print(f"basis = {basis}")
    for name, err in checks.items():
        print(f"   {name:24s} residual {err:.2e}")
        max_err = max(max_err, err)
assert max_err < 1e-11, "a trace or contraction identity failed"

# %% [markdown]
# ## 2. Explicit spinors and the spin-summed amplitude

# %%
G = gammas("dirac")
G0 = G[0]
CHI = [np.array([1, 0], dtype=complex), np.array([0, 1], dtype=complex)]  # spin up/down along z


def u_spinor(p, m, chi):
    """Positive-energy spinor, Dirac basis, normalised u^dagger u = 2E."""
    E, pv = p[0], p[1:]
    sp = sum(pv[i] * SIG[i] for i in range(3))
    return np.sqrt(E + m) * np.concatenate([chi, sp @ chi / (E + m)])


def v_spinor(p, m, chi):
    """Negative-energy spinor, Dirac basis, normalised v^dagger v = 2E."""
    E, pv = p[0], p[1:]
    sp = sum(pv[i] * SIG[i] for i in range(3))
    return np.sqrt(E + m) * np.concatenate([sp @ chi / (E + m), chi])


def bar(w):
    return w.conj() @ G0


def onshell(m, pvec):
    pvec = np.asarray(pvec, dtype=float)
    return np.concatenate([[np.sqrt(m * m + pvec @ pvec)], pvec])


# spin sums: sum u ubar = pslash + m, sum v vbar = pslash - m
ptest = onshell(M_MU, [0.31, -0.22, 0.47])
su = sum(np.outer(u_spinor(ptest, M_MU, x), bar(u_spinor(ptest, M_MU, x))) for x in CHI)
sv = sum(np.outer(v_spinor(ptest, M_MU, x), bar(v_spinor(ptest, M_MU, x))) for x in CHI)
err_u = np.abs(su - (slash(G, ptest) + M_MU * np.eye(4))).max()
err_v = np.abs(sv - (slash(G, ptest) - M_MU * np.eye(4))).max()
print(f"spin sums: |sum u ubar - (pslash+m)| = {err_u:.1e}, |sum v vbar - (pslash-m)| = {err_v:.1e}")
assert max(err_u, err_v) < 1e-12


def kinematics(sqrt_s, costh, m_in, m_out):
    """CM momenta for e-(p) e+(pp) -> mu-(k) mu+(kp); beam along z, scattering in x-z plane."""
    E = sqrt_s / 2
    pin = np.sqrt(E * E - m_in**2)
    pout = np.sqrt(E * E - m_out**2)
    sinth = np.sqrt(1 - costh**2)
    p = np.array([E, 0, 0, pin])
    pp = np.array([E, 0, 0, -pin])
    k = np.array([E, pout * sinth, 0, pout * costh])
    kp = np.array([E, -pout * sinth, 0, -pout * costh])
    return p, pp, k, kp


def msq_bruteforce(sqrt_s, costh, m_in, m_out):
    """(1/4) sum over the 16 spin configurations of |M|^2, from explicit spinors (eq. 4.1)."""
    p, pp, k, kp = kinematics(sqrt_s, costh, m_in, m_out)
    s = dot(p + pp, p + pp)
    Gl = [ETA[m, m] * G[m] for m in range(4)]
    total = 0.0
    for x1 in CHI:
        for x2 in CHI:
            ue, ve = u_spinor(p, m_in, x1), v_spinor(pp, m_in, x2)
            Jin = np.array([bar(ve) @ G[mu] @ ue for mu in range(4)])  # vbar gamma^mu u
            for x3 in CHI:
                for x4 in CHI:
                    um, vm = u_spinor(k, m_out, x3), v_spinor(kp, m_out, x4)
                    Jout = np.array([bar(um) @ Gl[mu] @ vm for mu in range(4)])  # ubar gamma_mu v
                    M = E2 / s * (Jin @ Jout)  # overall phase i dropped
                    total += abs(M) ** 2
    return total / 4


def msq_trace(sqrt_s, costh, m_in, m_out):
    """Trace result with both masses kept (eq. 4.3)."""
    p, pp, k, kp = kinematics(sqrt_s, costh, m_in, m_out)
    s = dot(p + pp, p + pp)
    return (8 * E2**2 / s**2) * (
        dot(p, k) * dot(pp, kp)
        + dot(p, kp) * dot(pp, k)
        + m_out**2 * dot(p, pp)
        + m_in**2 * dot(k, kp)
        + 2 * m_in**2 * m_out**2
    )


def msq_cm(sqrt_s, costh, m_out):
    """Centre-of-mass form for a massless electron (eq. 4.4)."""
    r = 4 * m_out**2 / sqrt_s**2  # m_mu^2 / E^2
    return E2**2 * ((1 + r) + (1 - r) * costh**2)


print("\n(1/4) sum |M|^2: brute force over spins vs trace formula")
worst = 0.0
for sqrt_s in (0.25, 0.5, 3.0):  # GeV
    for costh in (-0.8, 0.1, 0.6):
        bf = msq_bruteforce(sqrt_s, costh, M_E, M_MU)
        tr = msq_trace(sqrt_s, costh, M_E, M_MU)
        cm = msq_cm(sqrt_s, costh, M_MU)
        worst = max(worst, abs(bf / tr - 1))
        print(f"   sqrt(s) = {sqrt_s:5.2f} GeV, cos = {costh:+.1f}: brute {bf:.8e}  trace {tr:.8e}  m_e=0 form {cm:.8e}")
        assert abs(cm / tr - 1) < 1e-4  # electron mass matters at the (m_e/E)^2 level only
assert worst < 1e-10
# a case where both masses matter: "electron" and "muon" masses comparable to the energy
bf = msq_bruteforce(3.0, 0.3, 0.9, 1.2)
tr = msq_trace(3.0, 0.3, 0.9, 1.2)
print(f"   heavy test masses (0.9, 1.2 GeV at 3 GeV): brute {bf:.10e}  trace {tr:.10e}")
assert abs(bf / tr - 1) < 1e-10

# %% [markdown]
# ## 3. Helicity amplitudes in the high-energy limit

# %%


def helicity_spinor(theta, phi, h):
    """Two-component eigenvector of sigma.n with eigenvalue h = +1 or -1."""
    if h > 0:
        return np.array([np.cos(theta / 2), np.exp(1j * phi) * np.sin(theta / 2)])
    return np.array([-np.exp(-1j * phi) * np.sin(theta / 2), np.cos(theta / 2)])


def angles(pvec):
    r = np.linalg.norm(pvec)
    return np.arccos(pvec[2] / r), np.arctan2(pvec[1], pvec[0])


def hel_u(p, m, h):
    return u_spinor(p, m, helicity_spinor(*angles(p[1:]), h))


def hel_v(p, m, h):
    # an antiparticle of helicity h is described by v built on the two-spinor of helicity -h
    return v_spinor(p, m, helicity_spinor(*angles(p[1:]), -h))


sqrt_s = 200.0  # GeV: both leptons ultra-relativistic
costh = 0.37
p, pp, k, kp = kinematics(sqrt_s, costh, M_E, M_MU)
Gl = [ETA[m, m] * G[m] for m in range(4)]
print(f"\nhelicity amplitudes at sqrt(s) = {sqrt_s} GeV, cos(theta) = {costh}:  |M|^2 / e^4")
table = {}
for he in (+1, -1):
    for hp in (+1, -1):
        for hm in (+1, -1):
            for hmp in (+1, -1):
                Jin = np.array([bar(hel_v(pp, M_E, hp)) @ G[mu] @ hel_u(p, M_E, he) for mu in range(4)])
                Jout = np.array([bar(hel_u(k, M_MU, hm)) @ Gl[mu] @ hel_v(kp, M_MU, hmp) for mu in range(4)])
                table[(he, hp, hm, hmp)] = abs(E2 / sqrt_s**2 * (Jin @ Jout)) ** 2 / E2**2
lab = {1: "R", -1: "L"}
for key, val in table.items():
    if val > 1e-6:
        print(f"   e-_{lab[key[0]]} e+_{lab[key[1]]} -> mu-_{lab[key[2]]} mu+_{lab[key[3]]}: {val:.6f}")
assert abs(table[(1, -1, 1, -1)] - (1 + costh) ** 2) < 1e-4
assert abs(table[(-1, 1, -1, 1)] - (1 + costh) ** 2) < 1e-4
assert abs(table[(1, -1, -1, 1)] - (1 - costh) ** 2) < 1e-4
assert abs(table[(-1, 1, 1, -1)] - (1 - costh) ** 2) < 1e-4
others = sum(v for key, v in table.items() if key[0] == key[1] or key[2] == key[3])
print(f"   sum of the twelve helicity-violating |M|^2/e^4: {others:.2e}  (order m^2/E^2)")
assert others < 1e-5
print(f"   expected (1+cos)^2 = {(1+costh)**2:.6f}, (1-cos)^2 = {(1-costh)**2:.6f}")

# %% [markdown]
# ## 4. Total cross section


# %%
def sigma_total(sqrt_s, m_out=M_MU):
    """Analytic total cross section in nb (eq. 4.5), massless electron."""
    s = sqrt_s**2
    beta2 = 1 - 4 * m_out**2 / s
    if beta2 <= 0:
        return 0.0
    beta = np.sqrt(beta2)
    return 4 * np.pi * ALPHA**2 / (3 * s) * beta * (3 - beta2) / 2 * GEV2_TO_NB


def sigma_numeric(sqrt_s, m_out=M_MU):
    """Integrate |M|^2 from the trace formula over the two-body phase space, in nb."""
    s = sqrt_s**2
    beta = np.sqrt(1 - 4 * m_out**2 / s)
    # dsigma/dOmega = |M|^2 beta / (64 pi^2 s) for massless initial particles
    f = lambda c: msq_trace(sqrt_s, c, 0.0, m_out) * beta / (64 * np.pi**2 * s) * 2 * np.pi
    return quad(f, -1, 1)[0] * GEV2_TO_NB


print(f"\npoint cross section 4 pi alpha^2/(3 s) = {4*np.pi*ALPHA**2/3*GEV2_TO_NB:.3f} nb GeV^2 / s")
assert abs(4 * np.pi * ALPHA**2 / 3 * GEV2_TO_NB - 86.86) < 0.02
print("sqrt(s) [GeV]   sigma analytic [nb]   sigma numeric [nb]")
for sqrt_s in (0.22, 0.3, 1.0, 3.097, 10.58, 34.4):
    sa_, sn_ = sigma_total(sqrt_s), sigma_numeric(sqrt_s)
    print(f"   {sqrt_s:7.3f}        {sa_:12.5f}        {sn_:12.5f}")
    assert abs(sa_ / sn_ - 1) < 1e-8

# %% [markdown]
# ## 5. Comparison with the JADE data
#
# The data are used as s dsigma/dOmega in nb GeV^2 (see the caveat in the docstring) and compared
# with the lowest-order formulae; radiative corrections are of order a few per cent.

# %%
# bin edges in cos(theta) and values with one-sigma errors [nb GeV^2]
EDGES_8 = np.linspace(-0.8, 0.8, 9)
JADE = {
    13.8: (EDGES_8, [6.91, 6.53, 5.00, 5.23, 6.30, 4.92, 7.49, 7.37], [0.93, 0.95, 0.76, 0.80, 0.85, 0.79, 0.94, 0.96]),
    22.0: (EDGES_8, [6.95, 7.06, 6.99, 4.29, 4.68, 6.87, 5.17, 5.34], [1.11, 1.17, 1.11, 0.88, 0.95, 1.12, 0.94, 0.99]),
    34.4: (
        np.array([-1.0, -0.8, -0.64, -0.48, -0.32, -0.16, 0.0, 0.16, 0.32, 0.48, 0.64, 0.8, 1.0]),
        [9.15, 8.56, 7.57, 6.58, 5.62, 5.93, 4.91, 5.24, 5.40, 5.84, 6.30, 8.30],
        [1.10, 0.47, 0.45, 0.38, 0.33, 0.37, 0.36, 0.41, 0.36, 0.39, 0.40, 1.04],
    ),
    42.4: (EDGES_8, [8.58, 7.53, 7.10, 5.37, 5.57, 4.54, 7.57, 4.81], [1.06, 0.90, 0.94, 0.83, 0.83, 0.78, 0.91, 0.79]),
}

M_Z = 91.1880  # Z mass, GeV (PDG)
GAMMA_Z = 2.4955  # Z width, GeV (PDG)
SIN2W = 0.2312  # effective weak mixing angle, dimensionless
G_V = -0.5 + 2 * SIN2W  # lepton vector coupling to the Z
G_A = -0.5  # lepton axial coupling to the Z


def ew_factors(sqrt_s):
    """F1, F2 of eq. 4.7: s dsigma/dOmega = (alpha^2/4) [F1 (1+c^2) + 2 F2 c]."""
    s = sqrt_s**2
    chi = s / (s - M_Z**2 + 1j * M_Z * GAMMA_Z) / (4 * SIN2W * (1 - SIN2W))
    F1 = 1 + 2 * G_V**2 * chi.real + (G_V**2 + G_A**2) ** 2 * abs(chi) ** 2
    F2 = 2 * G_A**2 * chi.real + 4 * G_V**2 * G_A**2 * abs(chi) ** 2
    return F1, F2


def binned_prediction(edges, F1, F2):
    """Bin-averaged s dsigma/dOmega in nb GeV^2."""
    lo, hi = edges[:-1], edges[1:]
    avg_sym = 1 + (hi**3 - lo**3) / (3 * (hi - lo))  # mean of 1 + c^2
    avg_c = (hi + lo) / 2  # mean of c
    return ALPHA**2 / 4 * GEV2_TO_NB * (F1 * avg_sym + 2 * F2 * avg_c)


print(f"\nQED normalisation alpha^2 (hbar c)^2/4 = {ALPHA**2/4*GEV2_TO_NB:.4f} nb GeV^2")
print("sqrt(s)  chi2(QED)/N   chi2(EW)/N    fitted R = sigma/sigma_QED   fitted A_FB    A_FB(EW tree)")
fit_R, fit_A = {}, {}
chi2_qed_tot = chi2_ew_tot = 0.0
nbins_tot = 0
for rs, (edges, vals, errs) in JADE.items():
    vals, errs = np.array(vals), np.array(errs)
    qed = binned_prediction(edges, 1.0, 0.0)
    F1, F2 = ew_factors(rs)
    ew = binned_prediction(edges, F1, F2)
    chi2_qed = np.sum(((vals - qed) / errs) ** 2)
    chi2_ew = np.sum(((vals - ew) / errs) ** 2)
    # linear least squares for R (1+c^2) + 2 R (4/3) A c: s dsigma/dOmega = N0 [R(1+c^2) + (8/3) R A c]
    lo, hi = edges[:-1], edges[1:]
    N0 = ALPHA**2 / 4 * GEV2_TO_NB
    X = np.column_stack([N0 * (1 + (hi**3 - lo**3) / (3 * (hi - lo))), N0 * (hi + lo) / 2])
    W = 1 / errs**2
    cov = np.linalg.inv(X.T @ (W[:, None] * X))
    coef = cov @ (X.T @ (W * vals))
    R, R_err = coef[0], np.sqrt(cov[0, 0])
    A = 3 * coef[1] / (8 * coef[0])
    A_err = 3 / 8 * np.sqrt(cov[1, 1]) / coef[0]
    fit_R[rs], fit_A[rs] = (R, R_err), (A, A_err)
    chi2_qed_tot += chi2_qed
    chi2_ew_tot += chi2_ew
    nbins_tot += len(vals)
    print(
        f"  {rs:5.1f}   {chi2_qed:5.1f}/{len(vals):<2d}     {chi2_ew:5.1f}/{len(vals):<2d}        "
        f"{R:.3f} +- {R_err:.3f}          {A:+.3f} +- {A_err:.3f}     {0.75*F2/F1:+.3f}"
    )
print(f"  all     {chi2_qed_tot:5.1f}/{nbins_tot}     {chi2_ew_tot:5.1f}/{nbins_tot}")
# The normalisation agrees with QED at every energy; at 34.4 GeV the asymmetry is non-zero.
for rs in JADE:
    assert abs(fit_R[rs][0] - 1) < 3 * fit_R[rs][1] + 0.05
assert fit_A[34.4][0] < -2 * fit_A[34.4][1], "the 34.4 GeV data should show a negative asymmetry"
assert chi2_ew_tot < chi2_qed_tot

# %% [markdown]
# ## 6. The one-loop vertex numerator and the Gordon identity

# %%
m = 1.0  # fermion mass (sets the unit)
p = onshell(m, [0.3, -0.2, 0.5])
pp = onshell(m, [-0.7, 0.4, 0.1])
q = pp - p
q2 = dot(q, q)
ql = ETA @ q
sigma_mn = lambda mu, nu: 0.5j * (G[mu] @ G[nu] - G[nu] @ G[mu])
worst_vertex = worst_gordon = 0.0
for _ in range(20):
    yv, zv = rng.dirichlet([1, 1, 1])[:2]
    xv = 1 - yv - zv
    xi_in = rng.normal(size=2) + 1j * rng.normal(size=2)
    xi_out = rng.normal(size=2) + 1j * rng.normal(size=2)
    U, Ub = u_spinor(p, m, xi_in), bar(u_spinor(pp, m, xi_out))
    kk = -yv * q + zv * p  # loop momentum at l = 0
    kkp = kk + q
    for mu in range(4):
        sig_q = sum(sigma_mn(mu, nu) * ql[nu] for nu in range(4))
        lhs = Ub @ (slash(G, kk) @ G[mu] @ slash(G, kkp) + m * m * G[mu] - 2 * m * (kk + kkp)[mu] * np.eye(4)) @ U
        rhs = Ub @ (
            G[mu] * ((1 - xv) * (1 - yv) * q2 + (1 - 4 * zv + zv * zv) * m * m)
            + 1j * sig_q / (2 * m) * (2 * m * m * zv * (1 - zv))
            + q[mu] * m * (zv - 2) * (xv - yv) * np.eye(4)
        ) @ U
        worst_vertex = max(worst_vertex, abs(lhs - rhs))
        gordon = Ub @ G[mu] @ U - Ub @ ((pp + p)[mu] * np.eye(4) + 1j * sig_q) @ U / (2 * m)
        worst_gordon = max(worst_gordon, abs(gordon))
print(f"\nvertex numerator identity (eq. 10.4): max residual {worst_vertex:.1e}")
print(f"Gordon identity (eq. 10.2):           max residual {worst_gordon:.1e}")
assert worst_vertex < 1e-10 and worst_gordon < 1e-10
# the Feynman-parameter integral for F2(0): int dz int_0^{1-z} dy 2 z (1-z)/(1-z)^2 = 1
F2_coeff = quad(lambda z: 2 * z, 0, 1)[0]
print(f"F2(0) / (alpha/2pi) = {F2_coeff:.12f}  ->  a = alpha/(2 pi) = {ALPHA/(2*np.pi):.10f}")
assert abs(F2_coeff - 1) < 1e-12

# %% [markdown]
# ## Figure

# %%
fig, axes = plt.subplots(1, 3, figsize=(16, 4.6))

ax = axes[0]
cgrid = np.linspace(-1, 1, 201)
for rs_, col in ((0.22, "C3"), (0.3, "C1"), (10.0, "C0")):
    r = 4 * M_MU**2 / rs_**2
    shape = ((1 + r) + (1 - r) * cgrid**2) / 2
    ax.plot(cgrid, shape, color=col, label=rf"$\sqrt{{s}}$ = {rs_} GeV")
ax.set_xlabel(r"$\cos\theta$")
ax.set_ylabel(r"$\frac{1}{4}\sum|\mathcal{M}|^2 / 2e^4$")
ax.set_title(r"$e^+e^-\to\mu^+\mu^-$: angular distribution")
ax.legend()

ax = axes[1]
edges, vals, errs = JADE[34.4]
centres = (edges[:-1] + edges[1:]) / 2
ax.errorbar(centres, vals, yerr=errs, xerr=np.diff(edges) / 2, fmt="ko", ms=4, label="JADE, 34.4 GeV")
N0 = ALPHA**2 / 4 * GEV2_TO_NB
ax.plot(cgrid, N0 * (1 + cgrid**2), "C0-", label=r"QED: $\frac{\alpha^2}{4}(1+\cos^2\theta)$")
F1, F2 = ew_factors(34.4)
ax.plot(cgrid, N0 * (F1 * (1 + cgrid**2) + 2 * F2 * cgrid), "C3--", label=r"with $\gamma$-$Z$ interference")
ax.set_xlabel(r"$\cos\theta$")
ax.set_ylabel(r"$s\,d\sigma/d\Omega$  [nb GeV$^2$]")
ax.set_title("Data at PETRA")
ax.legend(fontsize=8)

ax = axes[2]
rs_grid = np.geomspace(0.2114, 150, 600)
ax.loglog(rs_grid, [sigma_total(x) for x in rs_grid], "C0-", label=r"QED, eq. (4.5)")
sig_ew = [sigma_total(x) * ew_factors(x)[0] for x in rs_grid]
ax.loglog(rs_grid, sig_ew, "C3--", label=r"with $Z$ exchange (tree level)")
for rs_, (R, R_err) in fit_R.items():
    ax.errorbar(rs_, R * sigma_total(rs_), yerr=R_err * sigma_total(rs_), fmt="ko", ms=4)
ax.errorbar([], [], yerr=[], fmt="ko", ms=4, label="JADE (normalisation fitted here)")
ax.set_xlabel(r"$\sqrt{s}$  [GeV]")
ax.set_ylabel(r"$\sigma(e^+e^-\to\mu^+\mu^-)$  [nb]")
ax.set_title("Total cross section")
ax.legend(fontsize=8)

fig.tight_layout()
fig.savefig(FIG / "ee_mumu.png", dpi=150, bbox_inches="tight")
print(f"\nsaved {FIG / 'ee_mumu.png'}")
print("all checks passed")
