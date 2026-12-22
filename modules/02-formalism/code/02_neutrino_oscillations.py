# %% [markdown]
# # Module 02, script 02: neutrino oscillations as a two-state problem
#
# The two-flavour oscillation probability against L/E, with the baselines and
# energies of real experiments, and the avoided crossing produced by matter.

# %%
"""Neutrino flavour oscillations with real mixing parameters and baselines.

What it computes
----------------
1. The numerical coefficient in the two-flavour formula (README eq. W1.3),
       P(a -> b) = sin^2(2 theta) sin^2( dm2 c^4 L / (4 hbar c E) )
                 = sin^2(2 theta) sin^2( 1.267 dm2[eV^2] L[km] / E[GeV] ),
   from CODATA constants.
2. The same probability from the propagator exp(-i H t / hbar) of the 2x2
   flavour-basis Hamiltonian in SI units (eq. W1.2), for the T2K baseline.
3. The exact three-flavour vacuum survival probability of reactor
   antineutrinos from a 3x3 matrix exponential, compared with its closed form,
   and with the two-flavour approximations that hold at Daya Bay (theta_13
   sector) and at KamLAND/JUNO (theta_12 sector).
4. The effect of finite L/E resolution: oscillations wash out to the
   incoherent average 1 - (1/2) sin^2(2 theta).
5. Matter effects as an avoided crossing (README section 8.3 and Applications):
   the mixing in matter, and the resonance energies for electron densities
   typical of the Earth's crust, mantle and outer core.

Parameters
----------
Mixing parameters are the NuFIT 6.0 (2024) best-fit values for normal
ordering, from the variant of the fit that includes the Super-Kamiokande
atmospheric data (Esteban et al., JHEP 12 (2024) 216, Table 1), rounded as
quoted there. The variant without those data has sin^2(theta_23) = 0.561 and
dm2_31 = 2.534e-3 eV^2; the other parameters barely move.
Baselines and typical energies are those of the named experiments.

What to expect
--------------
All assertions pass; ../figures/neutrino_oscillations.png is written.
"""
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import constants as C
from scipy.linalg import expm

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)

# ---- constants -------------------------------------------------------------
HBARC_EV_M = C.hbar * C.c / C.e  # hbar c in eV m (1.97327e-7)
G_F_GEV2 = C.physical_constants["Fermi coupling constant"][0]  # G_F/(hbar c)^3, GeV^-2

# ---- oscillation parameters, NuFIT 6.0 (2024), normal ordering --------------
DM2_21 = 7.49e-5  # solar mass-squared splitting, eV^2 (c = 1 in the unit name)
DM2_31 = 2.513e-3  # atmospheric mass-squared splitting, eV^2
DM2_32 = DM2_31 - DM2_21  # eV^2
S12SQ = 0.308  # sin^2(theta_12)
S13SQ = 0.02215  # sin^2(theta_13)
S23SQ = 0.470  # sin^2(theta_23)
TH12, TH13, TH23 = (np.arcsin(np.sqrt(s)) for s in (S12SQ, S13SQ, S23SQ))  # rad

# %% [markdown]
# ## 1. The coefficient 1.267

# %%
# phase = dm2[eV^2] * L[m] / (4 * hbar c [eV m] * E[eV]); convert L to km and E to GeV
COEFF = 1.0e3 / (4 * HBARC_EV_M * 1.0e9)  # rad per (eV^2 km / GeV)
print(f"coefficient = {COEFF:.5f} rad per (eV^2 km/GeV)")
assert abs(COEFF - 1.267) < 5e-4


def p_two_flavour(l_over_e, dm2, sin2_2theta):
    """Transition probability; l_over_e in km/GeV, dm2 in eV^2."""
    return sin2_2theta * np.sin(COEFF * dm2 * l_over_e) ** 2


def l_osc_km(e_gev, dm2):
    """Oscillation length (full period of the probability), km."""
    return np.pi * e_gev / (COEFF * dm2)


# %% [markdown]
# ## 2. Two flavours from the propagator, in SI units (T2K)

# %%
L_T2K = 295.0e3  # baseline, m
E_T2K = 0.6e9 * C.e  # neutrino energy, J
theta = TH23  # two-flavour mixing angle, rad
dm2_kg2 = DM2_32 * (C.e / C.c**2) ** 2  # mass-squared difference, kg^2
# flavour-basis Hamiltonian with the part proportional to the identity removed (eq. W1.2)
k = dm2_kg2 * C.c**4 / (4 * E_T2K)  # J
H_fl = k * np.array([[-np.cos(2 * theta), np.sin(2 * theta)], [np.sin(2 * theta), np.cos(2 * theta)]])
t_flight = L_T2K / C.c  # s
U_fl = expm(-1j * H_fl * t_flight / C.hbar)
p_num = abs(U_fl[1, 0]) ** 2
p_ana = p_two_flavour(295.0 / 0.6, DM2_32, np.sin(2 * theta) ** 2)
print(f"T2K two-flavour: P(numu->nutau) propagator = {p_num:.6f}, formula = {p_ana:.6f}")
print(f"T2K: phase = {COEFF * DM2_32 * 295 / 0.6:.4f} rad (pi/2 = {np.pi / 2:.4f}); "
      f"L_osc(0.6 GeV) = {l_osc_km(0.6, DM2_32):.1f} km")
assert abs(p_num - p_ana) < 1e-9
assert abs(np.trace(U_fl.conj().T @ U_fl) - 2) < 1e-12  # unitarity

# %% [markdown]
# ## 3. Three flavours exactly, and when two flavours suffice

# %%
def pmns(th12, th13, th23, delta=0.0):
    """Mixing matrix U (flavour index first, mass index second), standard parametrisation."""
    c12, s12, c13, s13, c23, s23 = np.cos(th12), np.sin(th12), np.cos(th13), np.sin(th13), np.cos(th23), np.sin(th23)
    r23 = np.array([[1, 0, 0], [0, c23, s23], [0, -s23, c23]], dtype=complex)
    u13 = np.array([[c13, 0, s13 * np.exp(-1j * delta)], [0, 1, 0], [-s13 * np.exp(1j * delta), 0, c13]])
    r12 = np.array([[c12, s12, 0], [-s12, c12, 0], [0, 0, 1]], dtype=complex)
    return r23 @ u13 @ r12


def p_three_flavour(l_over_e, alpha, beta, delta=0.0):
    """Exact vacuum probability nu_alpha -> nu_beta (0 = e, 1 = mu, 2 = tau) by matrix exponential."""
    U = pmns(TH12, TH13, TH23, delta)
    phases = 2 * COEFF * np.array([0.0, DM2_21, DM2_31]) * l_over_e  # m_i^2 c^4 L / (2 hbar c E), rad
    H_phase = U @ np.diag(phases) @ U.conj().T  # H L / (hbar c) in the flavour basis
    return abs(expm(-1j * H_phase)[beta, alpha]) ** 2


def p_ee_closed(l_over_e):
    """Closed-form three-flavour electron (anti)neutrino survival probability in vacuum."""
    d21, d31, d32 = (COEFF * d * l_over_e for d in (DM2_21, DM2_31, DM2_32))
    c13sq = 1 - S13SQ
    return (1 - c13sq**2 * 4 * S12SQ * (1 - S12SQ) * np.sin(d21) ** 2
            - 4 * S13SQ * c13sq * ((1 - S12SQ) * np.sin(d31) ** 2 + S12SQ * np.sin(d32) ** 2))


loe_test = np.array([50.0, 412.5, 1.5e4, 4.5e4])  # km/GeV
for x in loe_test:
    pe_num = p_three_flavour(x, 0, 0, delta=1.2)  # P_ee does not depend on delta
    assert abs(pe_num - p_ee_closed(x)) < 1e-10
    assert abs(sum(p_three_flavour(x, 0, b) for b in range(3)) - 1) < 1e-10  # probabilities sum to 1
print("three-flavour P_ee: matrix exponential agrees with the closed form to 1e-10")

SIN2_2TH13 = 4 * S13SQ * (1 - S13SQ)
SIN2_2TH12 = 4 * S12SQ * (1 - S12SQ)
SIN2_2TH_MUMU = 4 * (1 - S13SQ) * S23SQ * (1 - (1 - S13SQ) * S23SQ)  # effective nu_mu disappearance amplitude
print(f"sin^2(2 theta_13) = {SIN2_2TH13:.4f}, sin^2(2 theta_12) = {SIN2_2TH12:.4f}, "
      f"effective sin^2(2 theta_mumu) = {SIN2_2TH_MUMU:.4f}")

# T2K, NOvA, DUNE: the two-flavour nu_mu survival formula with the effective amplitude and dm2_32
# against the exact three-flavour vacuum probability. The residual is the neglected dm2_21 phase.
for name, loe_acc in [("T2K", 295 / 0.6), ("NOvA", 810 / 2.0), ("DUNE", 1300 / 2.5)]:  # L/E in km/GeV
    p_mm_exact = p_three_flavour(loe_acc, 1, 1)
    p_mm_2fl = 1 - p_two_flavour(loe_acc, DM2_32, SIN2_2TH_MUMU)
    print(f"{name:9s} L/E = {loe_acc:7.1f} km/GeV: P_mumu exact = {p_mm_exact:.4f}, two-flavour = {p_mm_2fl:.4f}")
    assert abs(p_mm_exact - p_mm_2fl) < 0.02

# Daya Bay far hall: L ~ 1.65 km, E ~ 4 MeV
loe_db = 1.65 / 4.0e-3
p_db_exact = p_ee_closed(loe_db)
p_db_2fl = 1 - p_two_flavour(loe_db, DM2_31, SIN2_2TH13)
print(f"Daya Bay  L/E = {loe_db:7.1f} km/GeV: P_ee exact = {p_db_exact:.4f}, two-flavour = {p_db_2fl:.4f}")
assert abs(p_db_exact - p_db_2fl) < 3e-3

# KamLAND: flux-weighted baseline ~ 180 km, E ~ 4 MeV. The theta_13 oscillation is unresolved and averages.
loe_kl = 180.0 / 4.0e-3
c13sq = 1 - S13SQ
p_kl_2fl = c13sq**2 * (1 - p_two_flavour(loe_kl, DM2_21, SIN2_2TH12)) + S13SQ**2
window = np.linspace(0.97, 1.03, 2001) * loe_kl  # +/-3% spread in L/E
p_kl_exact_avg = np.mean(p_ee_closed(window))
print(f"KamLAND   L/E = {loe_kl:7.0f} km/GeV: <P_ee> exact (3% window) = {p_kl_exact_avg:.4f}, "
      f"averaged two-flavour form = {p_kl_2fl:.4f}")
assert abs(p_kl_exact_avg - np.mean(c13sq**2 * (1 - p_two_flavour(window, DM2_21, SIN2_2TH12)) + S13SQ**2)) < 3e-3

# JUNO: 52.5 km. Energy at which the theta_12 oscillation is at its first maximum.
e_juno_max = COEFF * DM2_21 * 52.5 / (np.pi / 2) * 1e3  # MeV
print(f"JUNO      L = 52.5 km: first theta_12 maximum at E = {e_juno_max:.2f} MeV; "
      f"phase at 3 MeV = {COEFF * DM2_21 * 52.5 / 3e-3:.3f} rad")
for name, L_km, E_gev, dm2 in [("T2K", 295, 0.6, DM2_32), ("NOvA", 810, 2.0, DM2_32), ("DUNE", 1300, 2.5, DM2_32),
                               ("Daya Bay", 1.65, 4e-3, DM2_31), ("KamLAND", 180, 4e-3, DM2_21), ("JUNO", 52.5, 3e-3, DM2_21)]:
    print(f"  {name:9s} L/E = {L_km / E_gev:9.1f} km/GeV, phase = {COEFF * dm2 * L_km / E_gev:6.3f} rad, "
          f"L_osc = {l_osc_km(E_gev, dm2):9.2f} km")

# %% [markdown]
# ## 4. Finite resolution in L/E washes the oscillation out

# %%
def smeared(prob_func, l_over_e, frac):
    """Average prob_func over a Gaussian spread in L/E of fractional width frac (1 sigma)."""
    z = np.linspace(-4, 4, 401)
    w = np.exp(-0.5 * z**2)
    w /= w.sum()
    return np.array([np.sum(w * prob_func(x * (1 + frac * z))) for x in np.atleast_1d(l_over_e)])


loe_far = np.array([2.0e5])  # many oscillation lengths of the atmospheric splitting
p_avg = smeared(lambda x: 1 - p_two_flavour(x, DM2_32, SIN2_2TH_MUMU), loe_far, 0.10)[0]
print(f"washed-out nu_mu survival = {p_avg:.4f}; incoherent average 1 - sin^2(2theta)/2 = {1 - SIN2_2TH_MUMU / 2:.4f}")
assert abs(p_avg - (1 - SIN2_2TH_MUMU / 2)) < 2e-3

# %% [markdown]
# ## 5. Matter effects: an avoided crossing inside the Earth

# %%
N_A = C.N_A  # Avogadro constant, 1/mol


def matter_potential_ev(rho_gcc, y_e):
    """V = sqrt(2) G_F n_e in eV, for mass density rho (g/cm^3) and electron fraction y_e (electrons per nucleon)."""
    n_e = rho_gcc * 1.0e6 * y_e * N_A  # electrons per m^3 (1 g of matter holds N_A nucleons to 1%)
    hbarc_gev_m = HBARC_EV_M * 1e-9  # GeV m
    return np.sqrt(2) * G_F_GEV2 * hbarc_gev_m**3 * n_e * 1e9  # eV


V_UNIT = matter_potential_ev(1.0, 1.0)
print(f"\nV = {V_UNIT:.3e} eV x rho[g/cm^3] x Y_e")
assert abs(V_UNIT - 7.63e-14) < 0.01e-14


def matter_mixing(e_gev, v_ev, dm2, th):
    """Return sin^2(2 theta_m) and the splitting of the matter eigenvalues in units of dm2/(2E)."""
    a = 2 * e_gev * 1e9 * v_ev / dm2  # dimensionless ratio 2 E V / (dm2 c^4)
    root = np.sqrt((np.cos(2 * th) - a) ** 2 + np.sin(2 * th) ** 2)
    return np.sin(2 * th) ** 2 / root**2, root


layers = {"crust": (2.8, 0.50), "mantle": (4.5, 0.496), "outer core": (11.0, 0.467)}  # (rho g/cm^3, Y_e)
E_res = {}
for name, (rho, ye) in layers.items():
    v = matter_potential_ev(rho, ye)
    e_res = DM2_31 * np.cos(2 * TH13) / (2 * v) / 1e9  # resonance energy, GeV
    E_res[name] = e_res
    # numerical check: diagonalise the 2x2 matter Hamiltonian at resonance
    k_ev = DM2_31 / (4 * e_res * 1e9)  # eV
    Hm = k_ev * np.array([[-np.cos(2 * TH13), np.sin(2 * TH13)], [np.sin(2 * TH13), np.cos(2 * TH13)]]) + np.diag([v, 0.0])
    vals, vecs = np.linalg.eigh(Hm)
    s2 = 4 * vecs[0, 0] ** 2 * vecs[1, 0] ** 2  # sin^2(2 theta_m) from the eigenvector
    gap = vals[1] - vals[0]
    assert abs(s2 - 1) < 1e-9
    assert abs(gap - 2 * k_ev * np.sin(2 * TH13)) < 1e-12 * gap + 1e-25
    l_res = 2 * np.pi * HBARC_EV_M / gap / 1e3  # oscillation length at resonance, km
    print(f"  {name:10s} rho = {rho:4.1f}, Y_e = {ye:.3f}: V = {v:.3e} eV, E_res = {e_res:5.2f} GeV, "
          f"gap at resonance = {gap:.3e} eV, oscillation length there = {l_res:7.0f} km")
    # off resonance: the closed forms in matter_mixing() against direct diagonalisation
    for e_test in (0.3 * e_res, 0.8 * e_res, 1.5 * e_res, 4.0 * e_res):  # GeV
        kt = DM2_31 / (4 * e_test * 1e9)  # dm2 c^4 / 4E, eV
        Ht = kt * np.array([[-np.cos(2 * TH13), np.sin(2 * TH13)], [np.sin(2 * TH13), np.cos(2 * TH13)]]) + np.diag([v, 0.0])
        vt, wt = np.linalg.eigh(Ht)
        s2_num = 4 * wt[0, 0] ** 2 * wt[1, 0] ** 2  # sin^2(2 theta_m) = 4 |<nu_e|1m>|^2 |<nu_x|1m>|^2
        s2_ana, root_ana = matter_mixing(e_test, v, DM2_31, TH13)
        assert abs(s2_num - s2_ana) < 1e-9
        assert abs((vt[1] - vt[0]) / (2 * kt) - root_ana) < 1e-9
    # full width at half maximum of sin^2(2 theta_m) in energy: 2 tan(2 theta) E_res
    e_half = e_res * (1 + np.array([-1.0, 1.0]) * np.tan(2 * TH13))  # GeV
    assert np.allclose(matter_mixing(e_half, v, DM2_31, TH13)[0], 0.5, atol=1e-12)

# %% [markdown]
# ## Figure

# %%
fig, axes = plt.subplots(2, 2, figsize=(12.5, 8.6))

# (a) nu_mu disappearance
ax = axes[0, 0]
loe = np.logspace(1, 4.0, 1500)  # km/GeV
ax.plot(loe, 1 - p_two_flavour(loe, DM2_32, SIN2_2TH_MUMU), "C0", lw=1, label="two-flavour formula")
ax.plot(loe, [p_three_flavour(x, 1, 1) for x in loe], "k:", lw=0.8, label="exact three-flavour (vacuum)")
ax.plot(loe, smeared(lambda x: 1 - p_two_flavour(x, DM2_32, SIN2_2TH_MUMU), loe, 0.15), "C3", lw=1.5,
        label="15% resolution in $L/E$")
for name, xv, xt, yt in [("NOvA: 810 km, 2 GeV", 810 / 2.0, 60, 0.62), ("T2K: 295 km, 0.6 GeV", 295 / 0.6, 60, 0.50),
                         ("DUNE: 1300 km, 2.5 GeV", 1300 / 2.5, 60, 0.38)]:
    ax.axvline(xv, color="0.5", lw=0.6)
    ax.annotate(name, xy=(xv, yt), xytext=(xt, yt), fontsize=7, ha="center", va="center",
                arrowprops=dict(arrowstyle="->", lw=0.6, color="0.3"))
ax.axvspan(15, 12742, color="C2", alpha=0.08)
ax.text(17, 1.04, "atmospheric at 1 GeV: 15 km (down-going) to 12 742 km (up-going)", fontsize=7, color="C2")
ax.set_xscale("log"); ax.set_ylim(0, 1.1)
ax.set_xlabel("$L/E$ (km/GeV)"); ax.set_ylabel(r"$P(\nu_\mu\to\nu_\mu)$")
ax.set_title(r"(a) $\nu_\mu$ survival, $\Delta m^2_{32}$ sector"); ax.legend(fontsize=7, loc="lower left")

# (b) reactor antineutrino survival
ax = axes[0, 1]
loe = np.logspace(1.5, 5, 4000)
short = loe < 2500
ax.plot(loe, p_ee_closed(loe), "C0", lw=0.6, label="exact three-flavour")
ax.plot(loe[short], 1 - p_two_flavour(loe[short], DM2_31, SIN2_2TH13), "C1", lw=1.4, ls="--",
        label=r"two-flavour, $\theta_{13}$, $\Delta m^2_{31}$")
ax.plot(loe, c13sq**2 * (1 - p_two_flavour(loe, DM2_21, SIN2_2TH12)) + S13SQ**2, "C3", lw=1.2,
        label=r"two-flavour, $\theta_{12}$, $\Delta m^2_{21}$ (fast term averaged)")
for name, xv, xt, yt in [("Daya Bay far hall\n1.65 km, 4 MeV", 1.65 / 4e-3, 110, 0.70), ("JUNO\n52.5 km, 3 MeV", 52.5 / 3e-3, 3500, 0.55),
                         ("KamLAND\n180 km, 4 MeV", 180 / 4e-3, 3500, 0.27)]:
    ax.axvline(xv, color="0.5", lw=0.6)
    ax.annotate(name, xy=(xv, yt), xytext=(xt, yt), fontsize=7, ha="center", va="center",
                arrowprops=dict(arrowstyle="->", lw=0.6, color="0.3"))
ax.set_xscale("log"); ax.set_ylim(0, 1.1)
ax.set_xlabel("$L/E$ (km/GeV = m/MeV)"); ax.set_ylabel(r"$P(\bar\nu_e\to\bar\nu_e)$")
ax.set_title(r"(b) reactor $\bar\nu_e$ survival: two frequencies"); ax.legend(fontsize=7, loc="lower left")

# (c) matter: resonant mixing
ax = axes[1, 0]
e_gev = np.logspace(-0.3, 1.7, 600)
for (name, (rho, ye)), col in zip(layers.items(), ["C2", "C1", "C3"]):
    s2m, _ = matter_mixing(e_gev, matter_potential_ev(rho, ye), DM2_31, TH13)
    ax.plot(e_gev, s2m, col, label=rf"{name}: $\rho={rho}$ g/cm$^3$, $E_{{\rm res}}={E_res[name]:.1f}$ GeV")
ax.axhline(SIN2_2TH13, color="k", ls=":", lw=0.8)
ax.text(22, SIN2_2TH13 + 0.02, r"vacuum $\sin^2 2\theta_{13}$", fontsize=7)
ax.set_xscale("log"); ax.set_ylim(0, 1.05)
ax.set_xlabel("neutrino energy $E$ (GeV)"); ax.set_ylabel(r"$\sin^2 2\theta_m$")
ax.set_title("(c) mixing in Earth matter (neutrinos, normal ordering)"); ax.legend(fontsize=7, loc="upper right")

# (d) matter: the avoided crossing itself
ax = axes[1, 1]
a = np.linspace(0, 2, 300)  # 2 E V / (dm2 c^4)
root = np.sqrt((np.cos(2 * TH13) - a) ** 2 + np.sin(2 * TH13) ** 2)
ax.plot(a, a + root, "C3", lw=1.5, label="upper matter eigenvalue")
ax.plot(a, a - root, "C0", lw=1.5, label="lower matter eigenvalue")
ax.plot(a, 2 * a - np.cos(2 * TH13), "k:", lw=0.8, label=r"flavour-basis diagonal elements ($\nu_e$ rising, $\nu_x$ flat)")
ax.plot(a, np.full_like(a, np.cos(2 * TH13)), "k:", lw=0.8)
ax.axvline(np.cos(2 * TH13), color="0.5", lw=0.6)
ax.text(np.cos(2 * TH13) + 0.03, -0.8, r"resonance: $2EV = \Delta m^2c^4\cos2\theta$" + "\n" + r"gap $=\Delta m^2c^4\sin2\theta/2E$", fontsize=8)
ax.set_xlabel(r"$2EV/\Delta m^2 c^4$ (proportional to electron density $\times$ energy)")
ax.set_ylabel(r"energy relative to vacuum mean, units of $\Delta m^2c^4/4E$")
ax.set_title("(d) the level structure behind (c): an avoided crossing"); ax.legend(fontsize=7, loc="upper left")
fig.tight_layout()
fig.savefig(FIG / "neutrino_oscillations.png", dpi=150, bbox_inches="tight")
plt.close(fig)

print("\nAll checks passed; figure written to", FIG / "neutrino_oscillations.png")
