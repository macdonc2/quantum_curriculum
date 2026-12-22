"""Module 24, script 04: one-loop running of the three gauge couplings, grand unification and
proton decay.

What the script does
--------------------
1. Computes the one-loop coefficients b_i (README eq. 10.1) from the field content, with the
   grand-unified normalisation alpha_1 = (5/3) alpha_Y:
       b_i = -(11/3) C_2(G_i) + (2/3) sum_{Weyl fermions} T_i(R) + (1/3) sum_{complex scalars} T_i(R).
   Checks the Standard Model values (41/10, -19/6, -7) and the MSSM values (33/5, 1, -3).
2. Converts the measured inputs at m_Z (MS-bar alpha^-1 = 127.95, sin^2 theta = 0.23122,
   alpha_s = 0.1180) into alpha_1, alpha_2, alpha_3 and runs them with the closed-form one-loop
   solution (README eq. 10.1), checked against numerical integration of the beta functions.
3. Reports where pairs of SM couplings cross, and the near-unification in the MSSM with
   superpartners at 1 TeV; predicts sin^2 theta_W(m_Z) from alpha and alpha_s under the
   unification hypothesis in each case (README section 10.1).
4. Order-of-magnitude proton lifetime tau ~ M_X^4 / (alpha_G^2 m_p^5) (README eq. 10.2),
   compared with the Super-Kamiokande limit tau(p -> e+ pi0) > 2.4e34 yr.
5. Figure figures/gauge_coupling_running.png.

Units: energies in GeV; lifetimes converted with hbar = 6.582e-25 GeV s.

Expect: all assertions pass; SM pairwise crossings spread over 10^13-10^17 GeV; MSSM unification
near 1e16-2.5e16 GeV with alpha_G^-1 near 26; run time about a second.

Run from the repository root:
  .venv/bin/python modules/24-standard-model/code/04_gauge_coupling_running.py
"""
# %%
from fractions import Fraction as Fr
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import solve_ivp

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)

M_Z = 91.1876  # GeV
ALPHA_INV_MZ = 127.95  # MS-bar 1/alpha(m_Z) (dimensionless)
S2_MZ = 0.23122  # MS-bar sin^2 theta_W(m_Z) (dimensionless)
ALPHA_S_MZ = 0.1180  # alpha_s(m_Z) (dimensionless)
M_SUSY = 1000.0  # common superpartner mass for the MSSM curves (GeV)
M_P = 0.93827  # proton mass (GeV)
HBAR_GEV_S = 6.582119569e-25  # hbar (GeV s)
YEAR = 3.15576e7  # s

# %% [markdown]
# ## 1. Beta-function coefficients from the field content
#
# Each entry: (SU(3) rep dimension, SU(2) rep dimension, Y, multiplicity) for left-handed Weyl
# fermions per generation, and for complex scalars.  T(fundamental) = 1/2, C_2(SU(N)) = N.
# For U(1) with GUT normalisation, T_1 = (3/5) Y^2 per component.

# %%
WEYL_GEN = [(3, 2, Fr(1, 6)), (3, 1, Fr(-2, 3)), (3, 1, Fr(1, 3)), (1, 2, Fr(-1, 2)), (1, 1, Fr(1))]
HIGGS = [(1, 2, Fr(1, 2))]


def T_index(dim):
    return Fr(1, 2) if dim > 1 else Fr(0)


def b_coeffs(weyl, scalars, adj_weyl=(0, 0, 0)):
    """One-loop b_i.  adj_weyl: number of adjoint Weyl fermions (gauginos) for (U1, SU2, SU3)."""
    b = []
    for i, (C2, idx) in enumerate([(0, None), (2, 1), (3, 0)]):
        val = Fr(-11, 3) * C2
        for rep, coef in [(weyl, Fr(2, 3)), (scalars, Fr(1, 3))]:
            for c, w, Y in rep:
                if i == 0:
                    val += coef * Fr(3, 5) * Y**2 * c * w
                else:
                    dim, other = (w, c) if i == 1 else (c, w)
                    val += coef * T_index(dim) * other
        val += Fr(2, 3) * C2 * adj_weyl[i]  # adjoint Weyl fermion: T(adj) = C_2
        b.append(val)
    return b


b_SM = b_coeffs(WEYL_GEN * 3, HIGGS)
print("SM   b_i =", [str(x) for x in b_SM])
assert b_SM == [Fr(41, 10), Fr(-19, 6), Fr(-7)]
# MSSM: every SM fermion gets a complex scalar partner, two Higgs doublets each with a Weyl
# higgsino, and one adjoint Weyl gaugino per gauge group.
H_u, H_d = (1, 2, Fr(1, 2)), (1, 2, Fr(-1, 2))
b_MSSM = b_coeffs(WEYL_GEN * 3 + [H_u, H_d], WEYL_GEN * 3 + [H_u, H_d], adj_weyl=(0, 1, 1))
print("MSSM b_i =", [str(x) for x in b_MSSM])
assert b_MSSM == [Fr(33, 5), Fr(1), Fr(-3)]
b_SM_f = np.array([float(x) for x in b_SM])
b_MSSM_f = np.array([float(x) for x in b_MSSM])

# %% [markdown]
# ## 2. Inputs at m_Z and one-loop running (README eq. 10.1)
#
# alpha_1 = (5/3) alpha / cos^2, alpha_2 = alpha / sin^2.  One loop:
# 1/alpha_i(mu) = 1/alpha_i(m_Z) - (b_i / 2 pi) ln(mu / m_Z).

# %%
a_inv_MZ = np.array([(3 / 5) * (1 - S2_MZ) * ALPHA_INV_MZ, S2_MZ * ALPHA_INV_MZ, 1 / ALPHA_S_MZ])
print("1/alpha_i(m_Z) =", np.round(a_inv_MZ, 3))


def a_inv(mu, susy=False):
    """Closed-form one-loop inverse couplings; SM below M_SUSY, MSSM above it if susy."""
    mu = np.atleast_1d(mu)
    t = np.log(mu / M_Z)
    out = a_inv_MZ[:, None] - b_SM_f[:, None] / (2 * np.pi) * t
    if susy:
        ts = np.log(M_SUSY / M_Z)
        above = mu > M_SUSY
        out[:, above] = (a_inv_MZ[:, None] - b_SM_f[:, None] / (2 * np.pi) * ts
                         - b_MSSM_f[:, None] / (2 * np.pi) * (t[above] - ts))
    return out


# numerical check: d alpha_i / d ln mu = b_i alpha_i^2 / (2 pi)
sol = solve_ivp(lambda t, a: b_SM_f * a**2 / (2 * np.pi), [0, np.log(1e17 / M_Z)], 1 / a_inv_MZ,
                rtol=1e-11, atol=1e-14, dense_output=True)
for mu in [1e3, 1e10, 1e16]:
    assert np.allclose(1 / sol.sol(np.log(mu / M_Z)), a_inv(mu)[:, 0], rtol=1e-8)
print("closed-form one-loop running agrees with numerical integration")

# %% [markdown]
# ## 3. Crossings and unification

# %%


def crossing(i, j, susy=False):
    """Scale where 1/alpha_i = 1/alpha_j (bisection in ln mu)."""
    f = lambda lm: (a_inv(np.exp(lm), susy)[i] - a_inv(np.exp(lm), susy)[j])[0]
    lo, hi = np.log(M_Z * 1.01), np.log(1e20)
    assert f(lo) * f(hi) < 0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if f(lo) * f(mid) > 0 else (lo, mid)
    mu = np.exp(0.5 * (lo + hi))
    return mu, a_inv(mu, susy)[i][0]


names = ["1", "2", "3"]
for susy in [False, True]:
    tag = "MSSM" if susy else "SM  "
    out = []
    for i, j in [(0, 1), (0, 2), (1, 2)]:
        mu, ai = crossing(i, j, susy)
        out.append((mu, ai))
        print(f"{tag}: alpha_{names[i]} = alpha_{names[j]} at mu = {mu:.2e} GeV, 1/alpha = {ai:.2f}")
    if not susy:
        spread_SM = np.log10(max(m for m, _ in out) / min(m for m, _ in out))
        assert spread_SM > 2.5  # no unification in the SM
    else:
        M_GUT, aG_inv = out[0]
        spread = np.log10(max(m for m, _ in out) / min(m for m, _ in out))
        assert spread < 0.5 and 5e15 < M_GUT < 3e16 and 24 < aG_inv < 28
        print(f"MSSM: the three crossings span a factor {10**spread:.1f} in scale")

# Prediction of sin^2 theta_W(m_Z) from alpha and alpha_s assuming exact one-loop unification:
# three linear equations in the unknowns (sin^2 theta_W, ln(M_X/m_Z), 1/alpha_G).


def predict_s2(b):
    # unknowns: s2, L = ln(M_X/m_Z), aG.  Equations: a_i(m_Z)^-1 - b_i L/(2 pi) = aG for i = 1, 2, 3.
    # Linear in (s2, L, aG) because a_1^-1 = (3/5)(1 - s2)/alpha, a_2^-1 = s2/alpha.
    ai = ALPHA_INV_MZ
    M = np.array([[-(3 / 5) * ai, -b[0] / (2 * np.pi), -1.0],
                  [ai, -b[1] / (2 * np.pi), -1.0],
                  [0.0, -b[2] / (2 * np.pi), -1.0]])
    rhs = np.array([-(3 / 5) * ai, 0.0, -1 / ALPHA_S_MZ])
    s2, L, aG_inv = np.linalg.solve(M, rhs)
    return s2, M_Z * np.exp(L), aG_inv


s2_SM, MX_SM, aGinv_SM = predict_s2(b_SM_f)
print(f"unification hypothesis, SM running:   sin^2 theta_W(m_Z) = {s2_SM:.4f} (measured {S2_MZ}), M_X = {MX_SM:.1e} GeV")
# For the MSSM with M_SUSY = m_Z the same formula applies with b_MSSM
s2_MS, MX_MS, aGinv_MS = predict_s2(b_MSSM_f)
print(f"unification hypothesis, MSSM running: sin^2 theta_W(m_Z) = {s2_MS:.4f}, M_X = {MX_MS:.1e} GeV, 1/alpha_G = {aGinv_MS:.1f}")
assert abs(s2_SM - S2_MZ) > 0.015 and abs(s2_MS - S2_MZ) < 0.005
# Tree-level GUT boundary value: sin^2 = 3/8 at M_X (alpha_1 = alpha_2)
assert abs(3 / 5 * (1 - 3 / 8) / (3 / 8) - 1) < 1e-15

# %% [markdown]
# ## 4. Proton decay: an order-of-magnitude estimate (README eq. 10.2)

# %%


def tau_p_years(MX, alphaG_inv):
    return MX**4 * alphaG_inv**2 / M_P**5 * HBAR_GEV_S / YEAR


print(f"minimal SU(5) with SM running (M_X = {MX_SM:.1e} GeV, 1/alpha_G = {aGinv_SM:.1f}): "
      f"tau_p ~ {tau_p_years(MX_SM, aGinv_SM):.1e} yr")
print(f"MSSM (M_X = {M_GUT:.1e} GeV): tau_p ~ {tau_p_years(M_GUT, aG_inv):.1e} yr")
print("Super-Kamiokande (2020): tau(p -> e+ pi0) > 2.4e34 yr (90 % CL)")
assert tau_p_years(MX_SM, aGinv_SM) < 2.4e34 < tau_p_years(M_GUT, aG_inv)

# %% [markdown]
# ## 5. Figure

# %%
mu = np.logspace(np.log10(M_Z), 19, 600)
fig, ax = plt.subplots(1, 2, figsize=(11, 4), sharey=True)
labels = [r"$\alpha_1^{-1}$ (GUT norm.)", r"$\alpha_2^{-1}$", r"$\alpha_3^{-1}$"]
for k, susy in enumerate([False, True]):
    A = a_inv(mu, susy)
    for i in range(3):
        ax[k].plot(mu, A[i], f"C{i}", label=labels[i])
    ax[k].set_xscale("log")
    ax[k].set_xlabel(r"$\mu$ (GeV)")
    ax[k].set_title("Standard Model, one loop" if not susy else r"MSSM above $M_{\rm SUSY}=1$ TeV, one loop")
    ax[k].grid(alpha=0.3)
ax[1].axvline(M_SUSY, color="0.5", ls=":")
ax[0].set_ylabel(r"$\alpha_i^{-1}$")
ax[0].legend()
fig.tight_layout()
fig.savefig(FIG / "gauge_coupling_running.png", dpi=150, bbox_inches="tight")
print("saved figures/gauge_coupling_running.png")
