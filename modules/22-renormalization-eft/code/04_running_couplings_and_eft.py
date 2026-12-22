"""Module 22, script 04: running couplings, decoupling and effective-field-theory truncation.

What the script does
--------------------
1. QED.  The exact one-loop renormalised vacuum polarisation of a charged lepton
   (README eq. 5.9),
       Pi(Q^2) = (2 alpha/pi) int_0^1 dx x(1-x) ln(1 + x(1-x) Q^2/m^2),   Q^2 = -q^2 > 0,
   gives the effective coupling alpha_eff(Q) = alpha/(1 - Pi).  Checks: for Q >> m the result
   tends to (alpha/3 pi)[ln(Q^2/m^2) - 5/3] (the leading-log running of eq. 5.8); for Q << m
   it tends to alpha Q^2/(15 pi m^2) (the Uehling term): the heavy lepton decouples
   (Appelquist-Carazzone).  The lepton contribution to Delta alpha(m_Z) is computed.
2. Landau poles.  The one-loop solutions of the phi^4 and QED beta functions (eqs. 5.3, 5.7)
   are checked against direct numerical integration, and the Wilsonian shell flow of
   script 02 at eps = 0 is shown to be the same beta function (K_4 = 1/(8 pi^2)).
3. QCD.  alpha_s is run from alpha_s(m_Z) = 0.1180 at one and two loops (eq. 5.10) with
   flavour thresholds at the MS-bar masses m_b = 4.18 GeV and m_c = 1.27 GeV.  The one-loop
   Lambda parameter is computed, and mu exp(-2 pi/(b0 alpha_s(mu))) is verified to be
   constant along the flow: dimensional transmutation (eq. 5.11).
4. EFT truncation.  The W-exchange amplitude g^2/(q^2 - m_W^2) is compared with its
   expansion in local operators: dimension 6 (Fermi theory, eq. 6.3) and dimension 8.  The
   truncation error scales as (q^2/m_W^2)^n, the power counting of eq. (6.1).

Units: natural units, energies in GeV.  Couplings are dimensionless.

Expect: all assertions pass; figures/running_couplings.png.  Run time a few seconds.

Run from the repository root:
  .venv/bin/python modules/22-renormalization-eft/code/04_running_couplings_and_eft.py
"""
# %%
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import quad, solve_ivp

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)

ALPHA0 = 1 / 137.035999084  # fine-structure constant at q^2 = 0 (CODATA 2018)
M_LEP = {"e": 0.51099895e-3, "mu": 0.1056583755, "tau": 1.77686}  # lepton masses (GeV)
M_Z = 91.1876  # Z mass (GeV)
M_W = 80.369  # W mass (GeV), PDG 2024 average
G_F = 1.1663788e-5  # Fermi constant (GeV^-2)

# %% [markdown]
# ## 1. Vacuum polarisation and decoupling


# %%
def Pi_lepton(Q2, m, alpha=ALPHA0):
    """Renormalised one-loop vacuum polarisation (on-shell scheme) at spacelike Q^2 > 0, GeV^2."""
    f = lambda x: x * (1 - x) * np.log1p(x * (1 - x) * Q2 / m**2)  # noqa: E731
    return 2 * alpha / np.pi * quad(f, 0, 1, epsabs=1e-15, epsrel=1e-12)[0]


m = M_LEP["mu"]
for Q in (1e-3 * m, 1e-2 * m):  # Q << m: Uehling limit
    exact, uehling = Pi_lepton(Q**2, m), ALPHA0 * Q**2 / (15 * np.pi * m**2)
    print(f"Q/m = {Q / m:.0e}:  Pi = {exact:.6e}   alpha Q^2/(15 pi m^2) = {uehling:.6e}")
    assert abs(exact / uehling - 1) < (Q / m) ** 2 + 1e-8  # next term is O(Q^2/m^2)
for Q in (1e3 * m, 1e5 * m):  # Q >> m: leading log
    exact = Pi_lepton(Q**2, m)
    ll = ALPHA0 / (3 * np.pi) * (np.log(Q**2 / m**2) - 5 / 3)
    print(f"Q/m = {Q / m:.0e}:  Pi = {exact:.8e}   (alpha/3pi)[ln Q^2/m^2 - 5/3] = {ll:.8e}")
    assert abs(exact - ll) < 1e-6 * ll

dalpha_lep = sum(Pi_lepton(M_Z**2, ml) for ml in M_LEP.values())
dalpha_lep_ll = sum(ALPHA0 / (3 * np.pi) * (np.log(M_Z**2 / ml**2) - 5 / 3) for ml in M_LEP.values())
print(f"\nDelta alpha_lep(m_Z), one loop (spacelike Q = m_Z): {dalpha_lep:.6f}   leading-log formula {dalpha_lep_ll:.6f}")
assert abs(dalpha_lep - dalpha_lep_ll) < 2e-5
DALPHA_HAD = 0.0276  # hadronic contribution from e+e- data (quoted, five flavours)
DALPHA_LEP_3LOOP = 0.031498  # leptons to three loops (quoted)
inv_alpha_mZ = (1 - DALPHA_LEP_3LOOP - DALPHA_HAD) / ALPHA0
print(f"1/alpha(m_Z) = 137.036 x (1 - {DALPHA_LEP_3LOOP} - {DALPHA_HAD}) = {inv_alpha_mZ:.2f}")
assert abs(inv_alpha_mZ - 128.93) < 0.05

Qgrid = np.logspace(-6, 3, 200)  # GeV
inv_alpha_exact = np.array([(1 - sum(Pi_lepton(Q**2, ml) for ml in M_LEP.values())) / ALPHA0 for Q in Qgrid])


def inv_alpha_steps(Q):
    """Leading-log running with each lepton switched on at Q = m e^{5/6} (step decoupling)."""
    s = 0.0
    for ml in M_LEP.values():
        thr = ml * np.exp(5 / 6)
        if Q > thr:
            s += 2 / (3 * np.pi) * np.log(Q / thr)
    return 1 / ALPHA0 - s


inv_alpha_ll = np.array([inv_alpha_steps(Q) for Q in Qgrid])
assert abs(inv_alpha_ll[-1] - inv_alpha_exact[-1]) < 2e-3  # same at Q >> all masses

# %% [markdown]
# ## 2. Landau poles and the phi^4 beta function


# %%
def lam_one_loop(mu, lam0, mu0):
    """phi^4 one loop: d lam/d ln mu = 3 lam^2/(16 pi^2)."""
    return lam0 / (1 - 3 * lam0 / (16 * np.pi**2) * np.log(mu / mu0))


lam0 = 1.0  # lambda at mu0 (dimensionless)
sol = solve_ivp(lambda t, y: [3 * y[0] ** 2 / (16 * np.pi**2)], [0, 40], [lam0], rtol=1e-12, atol=1e-14)
assert abs(sol.y[0, -1] - lam_one_loop(np.exp(40), lam0, 1.0)) < 1e-9
t_pole_phi4 = 16 * np.pi**2 / (3 * lam0)
print(f"\nphi^4 with lambda(mu0) = 1: Landau pole at ln(mu/mu0) = 16 pi^2/3 = {t_pole_phi4:.2f}")

# Wilson's shell flow at eps = 0, r = 0: du/dl = -(3/2) u^2 with u = K_4 lambda, K_4 = 1/(8 pi^2);
# l = ln(Lambda0/Lambda) runs towards the infrared, so d lam/d ln mu = +(3/2) K_4 lam^2 = 3 lam^2/(16 pi^2).
K4 = 1 / (8 * np.pi**2)
assert abs(1.5 * K4 - 3 / (16 * np.pi**2)) < 1e-15
print("Wilsonian shell coefficient (3/2) K_4 equals 3/(16 pi^2): checked")

ln_pole_qed = 3 * np.pi / (2 * ALPHA0)  # electron only
print(f"QED with the electron only: Landau pole at ln(mu/m_e) = 3 pi/(2 alpha) = {ln_pole_qed:.1f}, "
      f"mu ~ 10^{np.log10(M_LEP['e']) + ln_pole_qed / np.log(10):.0f} GeV")

# %% [markdown]
# ## 3. QCD: asymptotic freedom and dimensional transmutation


# %%
def b0(nf):
    return 11 - 2 * nf / 3


def b1(nf):
    return 102 - 38 * nf / 3


def beta_qcd(lnmu, a, nf, loops):
    """d alpha_s / d ln mu at one or two loops."""
    r = -b0(nf) * a[0] ** 2 / (2 * np.pi)
    if loops == 2:
        r -= b1(nf) * a[0] ** 3 / (8 * np.pi**2)
    return [r]


AS_MZ = 0.1180  # alpha_s(m_Z), PDG 2024 world average
THRESH = {"b": 4.18, "c": 1.27}  # MS-bar quark masses (GeV) used as matching scales


def run_alpha_s(mu, loops):
    """alpha_s(mu) from alpha_s(m_Z), continuous at thresholds (leading-order matching)."""
    a, mu_now, nf = AS_MZ, M_Z, 5
    steps = []
    if mu < THRESH["b"]:
        steps.append((THRESH["b"], 4))
        if mu < THRESH["c"]:
            steps.append((THRESH["c"], 3))
    for mu_thr, nf_next in steps:
        a = solve_ivp(beta_qcd, [np.log(mu_now), np.log(mu_thr)], [a], args=(nf, loops), rtol=1e-11, atol=1e-13).y[0, -1]
        mu_now, nf = mu_thr, nf_next
    return solve_ivp(beta_qcd, [np.log(mu_now), np.log(mu)], [a], args=(nf, loops), rtol=1e-11, atol=1e-13).y[0, -1]


# one-loop analytic check above m_b
for mu in (10.0, 1000.0):
    analytic = AS_MZ / (1 + AS_MZ * b0(5) / (2 * np.pi) * np.log(mu / M_Z))
    assert abs(run_alpha_s(mu, 1) - analytic) < 1e-9

M_TAU = M_LEP["tau"]
print("\nalpha_s:            one loop    two loops")
for mu in (M_TAU, THRESH["b"], 10.0, M_Z, 1000.0, 1e4):
    print(f"  mu = {mu:9.2f} GeV   {run_alpha_s(mu, 1):.4f}      {run_alpha_s(mu, 2):.4f}")
as_tau_2 = run_alpha_s(M_TAU, 2)
assert 0.30 < as_tau_2 < 0.34

Lam5 = M_Z * np.exp(-2 * np.pi / (b0(5) * AS_MZ))  # one-loop Lambda, five flavours (GeV)
print(f"One-loop Lambda^(5) = {1000 * Lam5:.1f} MeV (the four-loop MS-bar value is about 0.2 GeV)")
for mu in (10.0, 50.0, 500.0, 5000.0):
    inv = mu * np.exp(-2 * np.pi / (b0(5) * run_alpha_s(mu, 1)))
    assert abs(inv / Lam5 - 1) < 1e-8, "Lambda must be RG invariant"
print("mu exp(-2 pi/(b0 alpha_s(mu))) is the same at 10, 50, 500, 5000 GeV: checked")

# %% [markdown]
# ## 4. Fermi theory as a truncated expansion
#
# Tree-level W exchange: A(q^2) = g^2/(8 (q^2 - m_W^2)) x (spinor structure).  Expanding,
# -g^2/(8 m_W^2) [1 + q^2/m_W^2 + (q^2/m_W^2)^2 + ...].  The leading term is G_F/sqrt 2
# (dimension-6 contact interaction); the next is a dimension-8 operator with two derivatives.

# %%
g2 = 8 * M_W**2 * G_F / np.sqrt(2)  # SU(2) coupling squared from matching (dimensionless)
print(f"\nMatching G_F/sqrt 2 = g^2/(8 m_W^2): g = {np.sqrt(g2):.4f}, alpha_W = g^2/4pi = {g2 / (4 * np.pi):.5f}")
x = np.logspace(-6, -0.2, 80)  # |q^2|/m_W^2 (spacelike: q^2 = -x m_W^2)
full = 1 / (1 + x)  # A(q^2)/A(0) for q^2 = -x m_W^2
dim6 = np.ones_like(x)
dim8 = 1 - x
err6, err8 = np.abs(dim6 / full - 1), np.abs(dim8 / full - 1)
s6 = np.polyfit(np.log(x[x < 1e-2]), np.log(err6[x < 1e-2]), 1)[0]
s8 = np.polyfit(np.log(x[x < 1e-2]), np.log(err8[x < 1e-2]), 1)[0]
print(f"truncation error ~ x^n: dimension 6 gives n = {s6:.3f}, dimension 8 gives n = {s8:.3f}")
assert abs(s6 - 1) < 1e-2 and abs(s8 - 2) < 1e-2
# muon decay: q^2 <= m_mu^2, so the dimension-8 correction is below (m_mu/m_W)^2
print(f"  in muon decay |q^2|/m_W^2 <= (m_mu/m_W)^2 = {(M_LEP['mu'] / M_W) ** 2:.2e}")

# %% [markdown]
# ## Figure

# %%
fig, ax = plt.subplots(2, 2, figsize=(11.5, 8.8))

a = ax[0, 0]
a.semilogx(Qgrid, inv_alpha_exact, "C0", label="one-loop vacuum polarisation (e, μ, τ)")
a.semilogx(Qgrid, inv_alpha_ll, "C1--", label="leading log with step thresholds")
for name, ml in M_LEP.items():
    a.axvline(ml, color="0.7", lw=0.8, ls=":")
    a.text(ml * 1.1, 137.1, name, color="0.4")
a.set_xlabel("spacelike momentum transfer Q (GeV)")
a.set_ylabel(r"$1/\alpha_{\rm eff}(Q)$, leptons only")
a.set_title("(a) QED: running and decoupling")
a.legend(fontsize=8, loc="lower left")

a = ax[0, 1]
mus = np.logspace(np.log10(1.0), 4, 120)
a.semilogx(mus, [run_alpha_s(mu, 1) for mu in mus], "C0", label="one loop")
a.semilogx(mus, [run_alpha_s(mu, 2) for mu in mus], "C3", label="two loops")
a.plot([M_Z], [AS_MZ], "ko", label=r"input $\alpha_s(m_Z)=0.118$")
for thr in THRESH.values():
    a.axvline(thr, color="0.7", lw=0.8, ls=":")
a.set_xlabel(r"$\mu$ (GeV)")
a.set_ylabel(r"$\alpha_s(\mu)$")
a.set_title("(b) QCD: asymptotic freedom")
a.legend(fontsize=8)

a = ax[1, 0]
a.loglog(x, err6, "C0", label="dimension 6 (Fermi theory)")
a.loglog(x, err8, "C3", label="dimension 6 + 8")
a.axvline((M_LEP["mu"] / M_W) ** 2, color="0.6", ls=":")
a.text((M_LEP["mu"] / M_W) ** 2 * 1.2, 1e-5, r"muon decay, $q^2\leq m_\mu^2$", color="0.4", fontsize=8)
a.set_xlim(1e-6, 1)
a.set_xlabel(r"$\vert q^2\vert/m_W^2$")
a.set_ylabel("relative error of the EFT amplitude")
a.set_title("(c) Power counting: error $\\propto (q^2/m_W^2)^n$")
xx = np.logspace(-6, 0, 50)
a.loglog(xx, xx, "C0:", lw=0.8)
a.loglog(xx, xx**2, "C3:", lw=0.8)
a.legend(fontsize=8)

a = ax[1, 1]
tt = np.linspace(0, t_pole_phi4 * 0.995, 400)
a.plot(tt, lam_one_loop(np.exp(tt), lam0, 1.0), "C2", label=r"$\phi^4$, $\lambda(\mu_0)=1$")
a.axvline(t_pole_phi4, color="C2", ls=":")
a.set_ylim(0, 30)
a.set_xlabel(r"$\ln(\mu/\mu_0)$")
a.set_ylabel(r"$\lambda(\mu)$")
a.set_title(rf"(d) Landau pole of $\phi^4$ at $\ln(\mu/\mu_0)=16\pi^2/3\lambda_0$ = {t_pole_phi4:.1f}")
a.legend(fontsize=8)
fig.tight_layout()
fig.savefig(FIG / "running_couplings.png", dpi=150, bbox_inches="tight")
plt.close(fig)
print("\nSaved figures/running_couplings.png")
