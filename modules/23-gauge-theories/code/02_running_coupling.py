"""Module 23, script 02: the running of the strong coupling, compared with measurements.

What the script does
--------------------
1. Integrates the renormalisation-group equation (README eq. 6.3)
       d a / d ln mu^2 = -(b0 a^2 + b1 a^3 + b2 a^4 + b3 a^5),      a = alpha_s / (4 pi),
   with the MS-bar coefficients b0 = 11 - 2 nf/3, b1 = 102 - 38 nf/3 (README eq. 6.4) and
   the known three- and four-loop terms, changing the number of active flavours nf at the
   charm and bottom thresholds.
2. Self-checks: the numerical one-loop solution against the closed form (README eq. 6.5);
   the numerical two-loop solution against its exact implicit solution; b0 > 0 only for
   nf < 16.5; the "paramagnetic minus diamagnetic" bookkeeping of b0 (README eq. 6.2).
3. Starts from the world average alpha_s(M_Z) = 0.1180 +- 0.0009 (Particle Data Group 2024)
   and evolves down to m_tau and up to 2 TeV.  The curve is compared with
     - hadronic tau decays: published determinations of alpha_s(m_tau) span roughly
       0.31 to 0.34, the spread coming mainly from how the perturbative series is resummed
       (fixed-order versus contour-improved); the script draws that range, not one result;
     - the five CMS inclusive-jet points at <Q> = 103 to 1600 GeV
       (CMS, Phys. Lett. B 868 (2025) 139651, arXiv:2412.16665).
4. Computes the QCD scale Lambda_MSbar for nf = 5, 4, 3 from the exact definition, and the
   one-loop Lambda for comparison.

Units: energies in GeV; alpha_s is dimensionless.

Expect: every assertion passes; alpha_s(m_tau) close to 0.32, Lambda(nf=5) close to 0.21 GeV,
Lambda(nf=3) close to 0.33 GeV; figure figures/running_alpha_s.png with two panels.

Run from the repository root:
  .venv/bin/python modules/23-gauge-theories/code/02_running_coupling.py
"""
# %%
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.special import zeta

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)

ZETA3 = zeta(3.0)  # Riemann zeta(3) = 1.2020569 (dimensionless)
M_Z = 91.1880  # Z boson mass (GeV)
M_TAU = 1.77693  # tau lepton mass (GeV)
M_C = 1.27  # charm quark MS-bar mass m_c(m_c) (GeV)
M_B = 4.18  # bottom quark MS-bar mass m_b(m_b) (GeV)
M_T = 162.5  # top quark MS-bar mass m_t(m_t) (GeV)
ALPHA_MZ = 0.1180  # world-average alpha_s(M_Z), PDG 2024 (dimensionless)
DALPHA_MZ = 0.0009  # its uncertainty (dimensionless)

# %% [markdown]
# ## 1. Beta-function coefficients
#
# Convention: a = alpha_s/(4 pi) and da/dln(mu^2) = -(b0 a^2 + b1 a^3 + b2 a^4 + b3 a^5).
# b0 and b1 do not depend on the renormalisation scheme; b2 and b3 are the MS-bar values.


# %%
def beta_coeffs(nf: int) -> np.ndarray:
    """MS-bar beta-function coefficients (b0, b1, b2, b3) for nf quark flavours."""
    b0 = 11.0 - 2.0 * nf / 3.0
    b1 = 102.0 - 38.0 * nf / 3.0
    b2 = 2857.0 / 2.0 - 5033.0 * nf / 18.0 + 325.0 * nf**2 / 54.0
    b3 = ((149753.0 / 6.0 + 3564.0 * ZETA3)
          - (1078361.0 / 162.0 + 6508.0 * ZETA3 / 27.0) * nf
          + (50065.0 / 162.0 + 6472.0 * ZETA3 / 81.0) * nf**2
          + 1093.0 * nf**3 / 729.0)
    return np.array([b0, b1, b2, b3])


def b0_from_spins(n_colours: int, nf: int) -> float:
    """b0 from the rule: each pair of helicity states of spin S in representation R adds
    (-1)^(2S) [(2S)^2 - 1/3] T(R)   (README eq. 6.2).

    Gluons: S = 1, T = C_A = N.  Quarks: two Weyl fermions per flavour, S = 1/2, T = 1/2.
    """
    gluon = (+1) * (4.0 - 1.0 / 3.0) * n_colours
    quark = 2 * nf * (-1) * (1.0 - 1.0 / 3.0) * 0.5
    return gluon + quark


for nf in range(0, 7):
    assert abs(b0_from_spins(3, nf) - beta_coeffs(nf)[0]) < 1e-12
assert beta_coeffs(16)[0] > 0 > beta_coeffs(17)[0]  # asymptotic freedom lost for nf >= 17
print("nf    b0        b1        b2         b3")
for nf in (3, 4, 5, 6):
    print(f"{nf}   " + "  ".join(f"{c:9.3f}" for c in beta_coeffs(nf)))
assert abs(beta_coeffs(5)[3] - 4826.16) < 0.05  # known four-loop value for nf = 5

# %% [markdown]
# ## 2. Solving the renormalisation-group equation


# %%
def run_fixed_nf(alpha0: float, mu0: float, mu: np.ndarray, nf: int, loops: int = 4) -> np.ndarray:
    """alpha_s(mu) for an array of scales mu (GeV), fixed nf, starting from alpha_s(mu0)."""
    coeffs = beta_coeffs(nf)[:loops]

    def rhs(_t, a):
        return -sum(c * a ** (k + 2) for k, c in enumerate(coeffs))

    mu = np.atleast_1d(np.asarray(mu, dtype=float))
    out = np.empty_like(mu)
    for side in (mu >= mu0, mu < mu0):  # integrate upward and downward separately
        if not np.any(side):
            continue
        t_eval = np.log(mu[side] ** 2 / mu0**2)
        order = np.argsort(np.abs(t_eval))
        t_sorted = t_eval[order]
        span_end = t_sorted[-1] if t_sorted[-1] != 0 else 1e-12
        sol = solve_ivp(rhs, (0.0, span_end), [alpha0 / (4 * np.pi)], t_eval=t_sorted,
                        rtol=1e-11, atol=1e-14, method="DOP853")
        vals = np.empty_like(t_sorted)
        vals[:] = sol.y[0] * 4 * np.pi
        tmp = np.empty_like(vals)
        tmp[order] = vals
        out[side] = tmp
    return out


def decouple_down(alpha_above: float) -> float:
    """alpha_s with nf-1 flavours from alpha_s with nf flavours at mu = m_q(m_q).

    The matching is continuous through one loop at this scale; the first correction is
    +(11/72)(alpha_s/pi)^2 (Chetyrkin, Kniehl and Steinhauser 1997).
    """
    return alpha_above * (1 + 11.0 / 72.0 * (alpha_above / np.pi) ** 2)


def decouple_up(alpha_below: float) -> float:
    """Inverse of decouple_down to the same order."""
    return alpha_below * (1 - 11.0 / 72.0 * (alpha_below / np.pi) ** 2)


def alpha_s(mu, alpha_mz: float = ALPHA_MZ, loops: int = 4, nf_max: int = 5) -> np.ndarray:
    """alpha_s(mu) (dimensionless) at scales mu (GeV) from alpha_s(M_Z) with nf = 5.

    nf = 4 between m_c and m_b, nf = 3 below m_c.  If nf_max = 6 the top quark is switched on
    above m_t; with the default nf_max = 5 the five-flavour coupling is used at all higher
    scales, which is the convention of the LHC jet analyses.
    """
    mu = np.atleast_1d(np.asarray(mu, dtype=float))
    out = np.empty_like(mu)
    a_mb5 = run_fixed_nf(alpha_mz, M_Z, np.array([M_B]), 5, loops)[0]
    a_mb4 = decouple_down(a_mb5)
    a_mc4 = run_fixed_nf(a_mb4, M_B, np.array([M_C]), 4, loops)[0]
    a_mc3 = decouple_down(a_mc4)
    upper5 = np.inf if nf_max == 5 else M_T
    sel = (mu >= M_B) & (mu < upper5)
    if np.any(sel):
        out[sel] = run_fixed_nf(alpha_mz, M_Z, mu[sel], 5, loops)
    sel = mu >= upper5
    if np.any(sel):
        a_mt5 = run_fixed_nf(alpha_mz, M_Z, np.array([M_T]), 5, loops)[0]
        out[sel] = run_fixed_nf(decouple_up(a_mt5), M_T, mu[sel], 6, loops)
    sel = (mu >= M_C) & (mu < M_B)
    if np.any(sel):
        out[sel] = run_fixed_nf(a_mb4, M_B, mu[sel], 4, loops)
    sel = mu < M_C
    if np.any(sel):
        out[sel] = run_fixed_nf(a_mc3, M_C, mu[sel], 3, loops)
    return out


# %% [markdown]
# ## 3. Checks against closed forms

# %%
mu_test = np.array([5.0, 20.0, 200.0, 2000.0])  # test scales (GeV), all with nf = 5
b0_5, b1_5 = beta_coeffs(5)[:2]

# one loop: alpha(mu) = alpha0 / (1 + b0 alpha0/(4 pi) ln(mu^2/mu0^2))
one_loop_num = run_fixed_nf(ALPHA_MZ, M_Z, mu_test, 5, loops=1)
one_loop_exact = ALPHA_MZ / (1 + b0_5 * ALPHA_MZ / (4 * np.pi) * np.log(mu_test**2 / M_Z**2))
print("\none-loop running, numerical vs closed form:")
for m, n_, e_ in zip(mu_test, one_loop_num, one_loop_exact):
    print(f"  mu = {m:7.1f} GeV   {n_:.10f}   {e_:.10f}")
assert np.max(np.abs(one_loop_num / one_loop_exact - 1)) < 1e-8

# two loops: ln(mu^2/mu0^2) = (1/b0)[1/a - 1/a0 + c ln( a (1 + c a0) / (a0 (1 + c a)) )],  c = b1/b0
two_loop_num = run_fixed_nf(ALPHA_MZ, M_Z, mu_test, 5, loops=2) / (4 * np.pi)
a0 = ALPHA_MZ / (4 * np.pi)
c1 = b1_5 / b0_5
implicit = (1 / two_loop_num - 1 / a0
            + c1 * np.log(two_loop_num * (1 + c1 * a0) / (a0 * (1 + c1 * two_loop_num)))) / b0_5
assert np.max(np.abs(implicit - np.log(mu_test**2 / M_Z**2))) < 1e-7
print("two-loop running satisfies its exact implicit solution to 1e-7")

# %% [markdown]
# ## 4. The coupling from 1 GeV to 2 TeV

# %%
print("\n  scale (GeV)        1 loop    2 loops   4 loops")
table_scales = {"1.0": 1.0, "m_tau": M_TAU, "2.0": 2.0, "3.0": 3.0, "m_b": M_B, "10.52": 10.52,
                "34": 34.0, "M_Z": M_Z, "1000": 1000.0}
for name, scale in table_scales.items():
    vals = [alpha_s(scale, loops=k)[0] for k in (1, 2, 4)]
    print(f"  {name:>6s} = {scale:8.3f}   " + "   ".join(f"{v:.4f}" for v in vals))

a_tau = alpha_s(M_TAU)[0]
a_tau_hi = alpha_s(M_TAU, ALPHA_MZ + DALPHA_MZ)[0]
a_tau_lo = alpha_s(M_TAU, ALPHA_MZ - DALPHA_MZ)[0]
print(f"\nalpha_s(m_tau) = {a_tau:.4f} +{a_tau_hi - a_tau:.4f} -{a_tau - a_tau_lo:.4f} "
      "from alpha_s(M_Z) = 0.1180 +- 0.0009")
TAU_MEAS, TAU_ERR = 0.325, 0.015  # centre and half-width of the 0.31-0.34 range of tau analyses
assert 0.31 < a_tau < 0.325
assert abs(a_tau - TAU_MEAS) < TAU_ERR
print(f"  hadronic tau decays: {TAU_MEAS - TAU_ERR:.2f} to {TAU_MEAS + TAU_ERR:.2f} across analyses")
print(f"  the 0.8% uncertainty at M_Z has become {100 * (a_tau_hi - a_tau_lo) / (2 * a_tau):.1f}% "
      "at m_tau, and the coupling has grown by a factor "
      f"{a_tau / ALPHA_MZ:.2f}")

# CMS inclusive jets, arXiv:2412.16665 (alpha_s(Q) per jet-pT bin): <Q> (GeV), alpha_s(Q), +err, -err
CMS = np.array([
    [103.06, 0.1160, 0.0014, 0.0012],
    [266.63, 0.1019, 0.0008, 0.0009],
    [464.31, 0.0947, 0.0009, 0.0008],
    [753.66, 0.0898, 0.0008, 0.0007],
    [1600.5, 0.0821, 0.0010, 0.0008],
])
pred_cms = alpha_s(CMS[:, 0])
print("\nCMS inclusive jets (nf = 5 evolution from the world average):")
print("   Q (GeV)   measured            predicted   pull")
for (q, meas, up, dn), pred in zip(CMS, pred_cms):
    sigma = up if pred > meas else dn
    pull = (meas - pred) / np.hypot(sigma, 0.0009 * pred / ALPHA_MZ)
    print(f"  {q:7.1f}   {meas:.4f} +{up:.4f} -{dn:.4f}   {pred:.4f}    {pull:+.2f}")
    assert abs(pull) < 3.0
ratio_span = alpha_s(M_TAU)[0] / alpha_s(1600.5)[0]
print(f"alpha_s falls by a factor {ratio_span:.2f} between m_tau and 1.6 TeV")

# %% [markdown]
# ## 5. The scale Lambda: dimensional transmutation
#
# Lambda is defined by
#   ln(mu^2/Lambda^2) = 1/(b0 a) + (b1/b0^2) ln(b0 a)
#                       + (1/b0) int_0^a dx [ 1/x^2 - c1/x - 1/(x^2 (1 + c1 x + c2 x^2 + c3 x^3)) ]
# with c_k = b_k/b0, which is the MS-bar convention (no constant term in the 1/ln expansion).


# %%
def lambda_msbar(alpha: float, mu: float, nf: int, loops: int = 4) -> float:
    """Lambda_MSbar (GeV) for nf flavours from alpha_s(mu)."""
    b = beta_coeffs(nf)
    c = np.zeros(4)
    c[:loops] = b[:loops] / b[0]  # c[0] = 1
    a = alpha / (4 * np.pi)

    def integrand(x):
        poly = 1 + c[1] * x + c[2] * x**2 + c[3] * x**3
        # 1/x^2 - c1/x - 1/(x^2 poly) with the singular terms cancelled by hand
        return ((c[2] - c[1] ** 2) + (c[3] - c[1] * c[2]) * x - c[1] * c[3] * x**2) / poly

    integral, _ = quad(integrand, 0.0, a, epsabs=1e-13, epsrel=1e-12)
    log_ratio = 1 / (b[0] * a) + c[1] / b[0] * np.log(b[0] * a) + integral / b[0]
    return mu * np.exp(-0.5 * log_ratio)


lam5 = lambda_msbar(ALPHA_MZ, M_Z, 5)
a_mb5 = run_fixed_nf(ALPHA_MZ, M_Z, np.array([M_B]), 5)[0]
lam4 = lambda_msbar(decouple_down(a_mb5), M_B, 4)
a_mc4 = run_fixed_nf(decouple_down(a_mb5), M_B, np.array([M_C]), 4)[0]
lam3 = lambda_msbar(decouple_down(a_mc4), M_C, 3)
lam5_one_loop = M_Z * np.exp(-2 * np.pi / (b0_5 * ALPHA_MZ))
print(f"\nLambda_MSbar(nf=5) = {1e3 * lam5:.0f} MeV,  (nf=4) = {1e3 * lam4:.0f} MeV,  "
      f"(nf=3) = {1e3 * lam3:.0f} MeV")
print(f"one-loop Lambda(nf=5) = M_Z exp(-2 pi/(b0 alpha_s)) = {1e3 * lam5_one_loop:.0f} MeV")
# Lambda does not depend on the scale at which it is extracted (renormalisation-group invariance)
lam5_other = lambda_msbar(run_fixed_nf(ALPHA_MZ, M_Z, np.array([20.0]), 5)[0], 20.0, 5)
assert abs(lam5_other / lam5 - 1) < 1e-6
assert 0.19 < lam5 < 0.23 and 0.30 < lam3 < 0.36
# sensitivity: d ln(Lambda) / d ln(alpha_s) is large
lam5_hi = lambda_msbar(ALPHA_MZ + DALPHA_MZ, M_Z, 5)
print(f"a {100 * DALPHA_MZ / ALPHA_MZ:.2f}% change of alpha_s(M_Z) changes Lambda(nf=5) by "
      f"{100 * (lam5_hi / lam5 - 1):.1f}%")

# %% [markdown]
# ## 6. Figure

# %%
mu_grid = np.geomspace(1.0, 2500.0, 400)  # renormalisation scale (GeV)
central = alpha_s(mu_grid)
upper = alpha_s(mu_grid, ALPHA_MZ + DALPHA_MZ)
lower = alpha_s(mu_grid, ALPHA_MZ - DALPHA_MZ)
one_loop_curve = alpha_s(mu_grid, loops=1)
six_flavour = alpha_s(mu_grid[mu_grid > M_T], nf_max=6)

fig, axes = plt.subplots(1, 2, figsize=(13, 4.8))
ax = axes[0]
ax.fill_between(mu_grid, lower, upper, color="C0", alpha=0.35,
                label=r"4-loop evolution of $\alpha_s(M_Z)=0.1180\pm0.0009$")
ax.plot(mu_grid, central, "C0-", lw=1.2)
ax.plot(mu_grid, one_loop_curve, "k:", lw=1, label="1-loop evolution")
ax.plot(mu_grid[mu_grid > M_T], six_flavour, "C0--", lw=1, label=r"$n_f=6$ above $m_t$")
ax.errorbar([M_TAU], [TAU_MEAS], yerr=[TAU_ERR], fmt="s", color="C3", capsize=3,
            label=r"hadronic $\tau$ decays (range of analyses)")
ax.errorbar(CMS[:, 0], CMS[:, 1], yerr=[CMS[:, 3], CMS[:, 2]], fmt="o", color="C1", capsize=3,
            ms=5, label="CMS inclusive jets (2025)")
ax.plot([M_Z], [ALPHA_MZ], "k*", ms=12, label=r"world average at $M_Z$")
for m_q, name in ((M_C, r"$m_c$"), (M_B, r"$m_b$")):
    ax.axvline(m_q, color="gray", lw=0.6, ls="--")
    ax.text(m_q * 1.05, 0.46, name, color="gray")
ax.set_xscale("log")
ax.set_xlabel(r"$Q$ (GeV)")
ax.set_ylabel(r"$\alpha_s(Q)$")
ax.set_ylim(0.05, 0.5)
ax.set_title("(a) running of the strong coupling")
ax.legend(fontsize=8)

ax = axes[1]
ax.plot(np.log(mu_grid), 1 / central, "C0-", label=r"$1/\alpha_s$, 4 loops")
ax.plot(np.log(mu_grid), 1 / one_loop_curve, "k:", label=r"$1/\alpha_s$, 1 loop")
ax.errorbar(np.log(CMS[:, 0]), 1 / CMS[:, 1],
            yerr=[CMS[:, 2] / CMS[:, 1] ** 2, CMS[:, 3] / CMS[:, 1] ** 2],
            fmt="o", color="C1", capsize=3, ms=5)
ax.errorbar([np.log(M_TAU)], [1 / TAU_MEAS], yerr=[TAU_ERR / TAU_MEAS**2], fmt="s", color="C3",
            capsize=3)
ax.axvline(np.log(lam5), color="C2", ls="-.", lw=1)
ax.text(np.log(lam5) + 0.1, 11, r"$\Lambda^{(5)}_{\overline{\rm MS}}$", color="C2")
ax.set_xlim(-2, 8)
ax.set_ylim(0, 13)
ax.set_xlabel(r"$\ln(Q/\mathrm{GeV})$")
ax.set_ylabel(r"$1/\alpha_s(Q)$")
ax.set_title(r"(b) $1/\alpha_s$ is nearly linear in $\ln Q$: slope $b_0/2\pi$")
ax.legend(fontsize=8)

fig.tight_layout()
fig.savefig(FIG / "running_alpha_s.png", dpi=150, bbox_inches="tight")
print(f"\nfigure saved to {FIG / 'running_alpha_s.png'}")
print("All checks passed.")
