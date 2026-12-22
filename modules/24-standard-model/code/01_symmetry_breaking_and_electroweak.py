"""Module 24, script 01: spontaneous symmetry breaking, the electroweak gauge-boson masses,
anomaly cancellation, Z and Higgs widths, and the CKM matrix.

What the script does
--------------------
1. Higgs potential (README eqs. 3.2, 7.1): minimises V = -mu^2 Phi^dag Phi + lambda (Phi^dag Phi)^2
   for the doublet written as four real fields, and diagonalises the Hessian at the minimum.
   Checks: three zero modes (Goldstone's theorem, eq. 1.5, with dim G - dim H = 4 - 1 = 3) and
   one massive mode with m_h^2 = 2 lambda v^2 (eq. 3.3).
2. Gauge-boson masses (README eqs. 2.2, 3.4-3.6): builds the 4x4 mass matrix of (W^1, W^2, W^3, B)
   symbolically from |D_mu <Phi>|^2 with sympy and checks the eigenvalues g^2 v^2/4 (twice),
   (g^2 + g'^2) v^2/4 and 0, the photon eigenvector and e = g g'/sqrt(g^2 + g'^2).
   The same for the abelian Higgs model: m_A = q e v.
3. Tree-level electroweak relations (README eqs. 3.8, 8.1): v from G_F, sin^2 theta_W and m_W from
   (alpha, G_F, m_Z), the size of the radiative correction Delta r, and the top-quark
   contribution to Delta rho (eq. 8.1).
4. Anomaly cancellation (README eq. 4.3) in exact rational arithmetic for one generation.
5. Z partial widths (README eq. 3.12) and the number of light neutrinos from the invisible width.
6. Higgs partial widths to fermions (README eq. 7.2).
7. CKM matrix (README eqs. 5.2-5.4) from the PDG 2026 Wolfenstein fit: unitarity, the Jarlskog
   invariant, the unitarity-triangle angles.
8. Figure figures/higgs_potential_and_ut.png: the potential and the unitarity triangle.

Units: natural units, masses and energies in GeV.

Expect: all assertions pass in about two seconds.

Run from the repository root:
  .venv/bin/python modules/24-standard-model/code/01_symmetry_breaking_and_electroweak.py
"""
# %%
from fractions import Fraction as Fr
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import sympy as sp
from scipy.optimize import minimize

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)

G_F = 1.1663788e-5  # Fermi constant from the muon lifetime (GeV^-2)
ALPHA0 = 1 / 137.035999  # fine-structure constant at q^2 = 0 (dimensionless)
ALPHA_MZ_OS = 1 / 128.94  # on-shell alpha(m_Z^2) = alpha / (1 - Delta alpha) (dimensionless)
M_Z = 91.1876  # Z mass (GeV)
M_W = 80.3625  # W mass, PDG 2026 average without CDF (GeV)
M_H = 125.20  # Higgs mass, PDG 2025 (GeV)
M_T = 172.6  # top-quark mass, direct measurements (GeV)
ALPHA_S = 0.1180  # strong coupling at m_Z (dimensionless)
S2_EFF = 0.23154  # effective leptonic weak mixing angle, SM fit (dimensionless)

# %% [markdown]
# ## 1. The Higgs potential and Goldstone modes

# %%
v = (np.sqrt(2) * G_F) ** -0.5  # Higgs vacuum expectation value (GeV), eq. 3.8
lam = M_H**2 / (2 * v**2)  # quartic coupling (dimensionless)
mu2 = lam * v**2  # mu^2 (GeV^2)
print(f"v = {v:.3f} GeV, lambda = {lam:.4f}, mu = {np.sqrt(mu2):.2f} GeV")
assert abs(v - 246.22) < 0.01


def V(phi):  # phi = four real components (GeV); Phi^dag Phi = |phi|^2 / 2
    r2 = 0.5 * np.dot(phi, phi)
    return -mu2 * r2 + lam * r2**2


# minimise in the scaled variable phi/v so that the optimiser sees numbers of order one
res = minimize(lambda x: V(x * v) / v**4, x0=np.array([0.04, 0.08, 0.02, 0.4]), tol=1e-14, method="BFGS")
phi0 = res.x * v
assert abs(np.linalg.norm(phi0) - v) < 1e-3  # minimum on the sphere |phi| = v
# Hessian d^2V/dphi_i dphi_j = (-mu^2 + 2 lambda r2) delta_ij + 2 lambda phi_i phi_j, at the numerical minimum
r2_0 = 0.5 * phi0 @ phi0
Hess = (-mu2 + 2 * lam * r2_0) * np.eye(4) + 2 * lam * np.outer(phi0, phi0)
ev = np.sort(np.linalg.eigvalsh(Hess))
print("Hessian eigenvalues (GeV^2):", np.round(ev, 3))
assert np.all(np.abs(ev[:3]) < 1e-6 * M_H**2)  # three massless Goldstone modes
assert abs(np.sqrt(ev[3]) - M_H) < 1e-3  # m_h^2 = 2 lambda v^2

# %% [markdown]
# ## 2. Gauge-boson mass matrices from |D_mu <Phi>|^2
#
# D_mu = d_mu - i g W^a_mu T^a - i g' Y B_mu with T^a = sigma^a / 2 and Y(Phi) = 1/2.
# The mass term is (1/2) M^2_{ij} V_i V_j with V = (W^1, W^2, W^3, B).

# %%
g, gp, vv = sp.symbols("g gprime v", positive=True)
W = sp.symbols("W1 W2 W3 B", real=True)
sig = [sp.Matrix([[0, 1], [1, 0]]), sp.Matrix([[0, -sp.I], [sp.I, 0]]), sp.Matrix([[1, 0], [0, -1]])]
Phi0 = sp.Matrix([0, vv / sp.sqrt(2)])
A = sum((g * W[a] * sig[a] / 2 for a in range(3)), sp.zeros(2)) + gp * sp.Rational(1, 2) * W[3] * sp.eye(2)
vec = A * Phi0  # (-i) dropped: |(-i) A Phi0|^2 = |A Phi0|^2
kin = sp.expand((vec.H * vec)[0])
M2 = sp.Matrix(4, 4, lambda i, j: sp.diff(kin, W[i], W[j]))
eig = M2.eigenvals()
print("mass-squared eigenvalues:", {sp.simplify(k): m for k, m in eig.items()})
expected = {sp.simplify(g**2 * vv**2 / 4): 2, sp.simplify((g**2 + gp**2) * vv**2 / 4): 1, 0: 1}
assert {sp.simplify(k): m for k, m in eig.items()} == expected
photon = sp.Matrix([0, 0, gp, g]) / sp.sqrt(g**2 + gp**2)
assert sp.simplify(M2 * photon) == sp.zeros(4, 1)
# electric charge: coupling of the photon component = g sin(theta) = g g'/sqrt(g^2+g'^2)
e_sym = g * gp / sp.sqrt(g**2 + gp**2)
print("massless combination A = (g' W3 + g B)/sqrt(g^2+g'^2); e =", e_sym)

# Abelian Higgs model: D = d + i q e A, <phi> = v/sqrt2 -> m_A^2 = q^2 e^2 v^2
q, e, Av = sp.symbols("q e A", real=True)
kinU1 = sp.expand(sp.Abs(sp.I * q * e * Av * vv / sp.sqrt(2)) ** 2)
mA2 = sp.diff(kinU1, Av, 2)
assert sp.simplify(mA2 - q**2 * e**2 * vv**2) == 0
print("abelian Higgs: m_A^2 =", mA2)

# %% [markdown]
# ## 3. Tree-level relations and the size of radiative corrections

# %%
for label, alpha in [("alpha(0)", ALPHA0), ("alpha(m_Z) on-shell", ALPHA_MZ_OS)]:
    x = np.pi * alpha / (np.sqrt(2) * G_F * M_Z**2)  # = s^2 c^2 at tree level
    s2 = 0.5 * (1 - np.sqrt(1 - 4 * x))
    mw = M_Z * np.sqrt(1 - s2)
    print(f"tree level with {label:20s}: sin^2 theta_W = {s2:.4f}, m_W = {mw:.3f} GeV")
s2_os = 1 - M_W**2 / M_Z**2  # on-shell definition
dr = 1 - np.pi * ALPHA0 / (np.sqrt(2) * G_F * M_W**2 * s2_os)
print(f"on-shell sin^2 theta_W = 1 - m_W^2/m_Z^2 = {s2_os:.5f}; Delta r = {dr:.4f}")
assert abs(s2_os - 0.2234) < 0.0005 and 0.030 < dr < 0.045
drho_top = 3 * G_F * M_T**2 / (8 * np.sqrt(2) * np.pi**2)
print(f"top-quark Delta rho = 3 G_F m_t^2/(8 sqrt2 pi^2) = {drho_top:.5f}")
assert abs(drho_top - 0.0094) < 0.0002
g2 = 2 * M_W / v  # SU(2) coupling from m_W = g v/2
yt = np.sqrt(2) * M_T / v
print(f"g = {g2:.4f}, top Yukawa y_t = {yt:.4f}")

# %% [markdown]
# ## 4. Anomaly cancellation for one generation (left-handed Weyl fields)
#
# Fields: Q (3,2)_{1/6}, u^c (3bar,1)_{-2/3}, d^c (3bar,1)_{1/3}, L (1,2)_{-1/2}, e^c (1,1)_{1}.

# %%
fields = [  # (name, colour dim, SU(2) dim, Y, colour index T(R) sign for SU(3)^3 anomaly A(R))
    ("Q", 3, 2, Fr(1, 6), 1),
    ("u^c", 3, 1, Fr(-2, 3), -1),
    ("d^c", 3, 1, Fr(1, 3), -1),
    ("L", 1, 2, Fr(-1, 2), 0),
    ("e^c", 1, 1, Fr(1), 0),
]
Y3 = sum(c * w * Y**3 for _, c, w, Y, _ in fields)
Ygrav = sum(c * w * Y for _, c, w, Y, _ in fields)
SU2Y = sum(c * Y for _, c, w, Y, _ in fields if w == 2)  # T(doublet) = 1/2 common factor dropped
SU3Y = sum(w * Y for _, c, w, Y, _ in fields if c == 3)  # T(triplet) = 1/2 common factor dropped
SU3cubed = sum(w * a for _, c, w, Y, a in fields if c == 3)  # A(3) = 1, A(3bar) = -1
n_doublets = sum(c for _, c, w, Y, _ in fields if w == 2)
print(f"anomalies: U(1)^3 {Y3}, grav^2 U(1) {Ygrav}, SU(2)^2 U(1) {SU2Y}, SU(3)^2 U(1) {SU3Y}, "
      f"SU(3)^3 {SU3cubed}; SU(2) doublets per generation {n_doublets} (even: no Witten anomaly)")
assert Y3 == 0 and Ygrav == 0 and SU2Y == 0 and SU3Y == 0 and SU3cubed == 0 and n_doublets % 2 == 0
# Q = T3 + Y gives the right charges
assert Fr(1, 2) + Fr(1, 6) == Fr(2, 3) and -Fr(1, 2) + Fr(1, 6) == -Fr(1, 3)

# %% [markdown]
# ## 5. Z partial widths and the number of neutrinos
#
# Gamma(Z -> f fbar) = N_c G_F m_Z^3 / (6 sqrt2 pi) (g_V^2 + g_A^2) (1 + QCD) with
# g_V = T3 - 2 Q s^2, g_A = T3, in the "improved Born" approximation with s^2 = sin^2 theta_eff.

# %%


def gamma_Z(T3, Q, Nc=1, qcd=False):
    gv, ga = T3 - 2 * Q * S2_EFF, T3
    corr = 1 + ALPHA_S / np.pi if qcd else 1.0
    return Nc * G_F * M_Z**3 / (6 * np.sqrt(2) * np.pi) * (gv**2 + ga**2) * corr


G_nu = gamma_Z(0.5, 0)
G_l = gamma_Z(-0.5, -1)
G_u = gamma_Z(0.5, 2 / 3, 3, True)
G_d = gamma_Z(-0.5, -1 / 3, 3, True)
G_had = 2 * G_u + 3 * G_d
G_tot = 3 * G_nu + 3 * G_l + G_had
print(f"Gamma(nu nubar) = {G_nu*1e3:.1f} MeV, Gamma(l+l-) = {G_l*1e3:.2f} MeV, Gamma(had) = {G_had*1e3:.0f} MeV")
print(f"Gamma_Z = {G_tot*1e3:.0f} MeV (measured 2495.5 +- 2.3), R_l = {G_had/G_l:.2f} (measured 20.77)")
assert abs(G_tot / 2.4955 - 1) < 0.01
ratio_SM = G_nu / G_l
N_nu = 5.942 / ratio_SM  # LEP: Gamma_inv / Gamma_ll = 5.942 +- 0.016
print(f"Gamma_nu/Gamma_l (SM, this approximation) = {ratio_SM:.4f}; N_nu = 5.942 / ratio = {N_nu:.3f}")
assert abs(N_nu - 3) < 0.03

# %% [markdown]
# ## 6. Higgs decays to fermion pairs
#
# Gamma(h -> f fbar) = N_c G_F m_h m_f^2 beta^3 / (4 sqrt2 pi),  beta = sqrt(1 - 4 m_f^2/m_h^2).
# For quarks m_f is the MS-bar mass at mu = m_h and QCD corrections multiply by about 1.2.

# %%


def gamma_h_ff(mf, Nc=1):
    beta = np.sqrt(1 - 4 * mf**2 / M_H**2)
    return Nc * G_F * M_H * mf**2 * beta**3 / (4 * np.sqrt(2) * np.pi)


G_tau = gamma_h_ff(1.77693)
G_mu = gamma_h_ff(0.1056584)
G_b0 = gamma_h_ff(2.79, 3)  # m_b(m_h) ~ 2.79 GeV (MS-bar)
as_h = 0.113  # alpha_s(m_h)
G_b = G_b0 * (1 + 5.67 * as_h / np.pi + 35.94 * (as_h / np.pi) ** 2)
print(f"Gamma(h->tau tau) = {G_tau*1e3:.3f} MeV, Gamma(h->mu mu) = {G_mu*1e6:.2f} keV, "
      f"Gamma(h->b b) = {G_b0*1e3:.2f} MeV (tree) -> {G_b*1e3:.2f} MeV (with QCD)")
print(f"BR(mu mu)/BR(tau tau) = (m_mu/m_tau)^2 = {G_mu/G_tau:.5f}")
# Reference (LHC Higgs WG, m_h = 125 GeV): Gamma_tot = 4.1 MeV, BR(tau tau) = 6.3 %, BR(bb) = 58 %
assert abs(G_tau / (0.063 * 4.1e-3) - 1) < 0.05
assert abs(G_b / (0.58 * 4.1e-3) - 1) < 0.07

# %% [markdown]
# ## 7. The CKM matrix from the Wolfenstein parameters (PDG 2026 fit)

# %%
lam_w, A_w, rhob, etab = 0.22517, 0.826, 0.1576, 0.3556
s12 = lam_w
s23 = A_w * lam_w**2
z = rhob + 1j * etab
s13e = A_w * lam_w**3 * z * np.sqrt(1 - A_w**2 * lam_w**4) / (np.sqrt(1 - lam_w**2) * (1 - A_w**2 * lam_w**4 * z))
s13, delta = abs(s13e), np.angle(s13e)
c12, c23, c13 = np.sqrt(1 - s12**2), np.sqrt(1 - s23**2), np.sqrt(1 - s13**2)
ed = np.exp(1j * delta)
Vckm = np.array([
    [c12 * c13, s12 * c13, s13 / ed],
    [-s12 * c23 - c12 * s23 * s13 * ed, c12 * c23 - s12 * s23 * s13 * ed, s23 * c13],
    [s12 * s23 - c12 * c23 * s13 * ed, -c12 * s23 - s12 * c23 * s13 * ed, c23 * c13],
])
assert np.allclose(Vckm @ Vckm.conj().T, np.eye(3), atol=1e-14)
print("|V_CKM| =\n", np.round(np.abs(Vckm), 5))
J = np.imag(Vckm[0, 1] * Vckm[1, 2] * np.conj(Vckm[0, 2]) * np.conj(Vckm[1, 1]))
print(f"delta_KM = {np.degrees(delta):.1f} deg, J = {J:.3e} (PDG 2026: 3.16e-5)")
assert abs(J / 3.16e-5 - 1) < 0.04
# rho-bar + i eta-bar = -V_ud V_ub^* / (V_cd V_cb^*) by construction
apex = -Vckm[0, 0] * np.conj(Vckm[0, 2]) / (Vckm[1, 0] * np.conj(Vckm[1, 2]))
assert abs(apex - z) < 1e-12
beta = np.angle(-Vckm[1, 0] * np.conj(Vckm[1, 2]) / (Vckm[2, 0] * np.conj(Vckm[2, 2])))
alpha_ut = np.angle(-Vckm[2, 0] * np.conj(Vckm[2, 2]) / (Vckm[0, 0] * np.conj(Vckm[0, 2])))
gamma_ut = np.angle(-Vckm[0, 0] * np.conj(Vckm[0, 2]) / (Vckm[1, 0] * np.conj(Vckm[1, 2])))
print(f"unitarity triangle: alpha = {np.degrees(alpha_ut):.1f}, beta = {np.degrees(beta):.1f}, "
      f"gamma = {np.degrees(gamma_ut):.1f} deg; sin 2beta = {np.sin(2*beta):.3f} (measured 0.710 +- 0.011)")
assert abs(np.degrees(alpha_ut + beta + gamma_ut) - 180) < 1e-9
assert abs(np.sin(2 * beta) - 0.710) < 0.03
# J equals twice the area of the triangle with base 1 scaled by |V_cd V_cb^*|^2
assert abs(J - etab * abs(Vckm[1, 0] * Vckm[1, 2]) ** 2) / J < 1e-10

# %% [markdown]
# ## 8. Figure

# %%
fig, ax = plt.subplots(1, 2, figsize=(11, 4))
phi = np.linspace(-1.6 * v, 1.6 * v, 400)
for m2, lab in [(-mu2, r"$\mu^2<0$: unbroken"), (mu2, r"$\mu^2>0$: broken, minimum at $|h|=v$")]:
    Vr = -m2 * phi**2 / 2 + lam * phi**4 / 4
    ax[0].plot(phi, Vr / 1e8, label=lab)
ax[0].axvline(v, color="0.5", ls=":")
ax[0].axvline(-v, color="0.5", ls=":")
ax[0].set_ylim(-1.6, 3)
ax[0].set_xlabel(r"$h$ along one direction of $\Phi$ (GeV)")
ax[0].set_ylabel(r"$V$ ($10^8$ GeV$^4$)")
ax[0].set_title(rf"Higgs potential, $\lambda={lam:.3f}$, $v={v:.1f}$ GeV")
ax[0].legend(fontsize=8)
ax[1].plot([0, 1, rhob, 0], [0, 0, etab, 0], "k-")
ax[1].plot(rhob, etab, "ko")
ax[1].text(rhob + 0.02, etab + 0.01, rf"$(\bar\rho,\bar\eta)=({rhob},{etab})$", fontsize=9)
ax[1].text(0.04, 0.02, rf"$\gamma={np.degrees(gamma_ut):.0f}^\circ$")
ax[1].text(0.80, 0.02, rf"$\beta={np.degrees(beta):.0f}^\circ$")
ax[1].text(rhob - 0.03, etab - 0.07, rf"$\alpha={np.degrees(alpha_ut):.0f}^\circ$")
ax[1].set_aspect("equal")
ax[1].set_xlim(-0.1, 1.1)
ax[1].set_ylim(-0.05, 0.5)
ax[1].set_xlabel(r"$\bar\rho$")
ax[1].set_ylabel(r"$\bar\eta$")
ax[1].set_title("CKM unitarity triangle (PDG 2026 fit)")
fig.tight_layout()
fig.savefig(FIG / "higgs_potential_and_ut.png", dpi=150, bbox_inches="tight")
print("saved figures/higgs_potential_and_ut.png")
