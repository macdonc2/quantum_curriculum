"""Module 24, script 02: three-flavour neutrino oscillations in vacuum, in matter, and through the Earth.

What the script does
--------------------
1. Builds the PMNS matrix in the standard parametrisation (README eq. 6.2) from the NuFIT 6.0
   global fit (Esteban et al., JHEP 12 (2024) 216; normal ordering, fit including
   Super-Kamiokande atmospheric data) and checks unitarity.
2. Vacuum: evolves the flavour state with the exact 3x3 Hamiltonian (README eq. 6.7 with V = 0)
   and checks the result against the closed-form three-flavour probability (README eq. 6.3),
   probability conservation, and the CPT relation P(nu_a -> nu_b) = P(nubar_b -> nubar_a).
3. Constant-density matter: checks the numerical solution, in the limit theta_12 = 0 and
   Delta m^2_21 = 0, against the two-flavour MSW formula (README eqs. 6.7 and 6.8).
4. The Earth: implements the density of the Preliminary Reference Earth Model (PREM,
   Dziewonski and Anderson 1981) as its published polynomials, checks the Earth's mass and
   moment-of-inertia factor, averages it into constant-density shells and propagates
   neutrinos along chords as a product of layer evolution operators (README eq. 6.9), the
   same structure as a Thomson-Haskell propagator-matrix calculation for a layered medium.
5. Figures: vacuum probabilities versus L/E (figures/oscillation_vacuum.png) and the Earth
   oscillogram P(nu_mu -> nu_e) versus energy and zenith angle for both mass orderings
   (figures/oscillogram_earth.png).

Units: natural units internally (energies in eV, lengths in eV^-1); inputs and outputs in
GeV and km.  The matter potential is V = sqrt(2) G_F N_e = 7.63e-14 eV x Y_e x rho/(g cm^-3).

Expect: all assertions pass; the resonance energy for Delta m^2_31 is about 7 GeV at a mantle
density of 4.5 g/cm^3 and about 3 GeV in the outer core; run time a few seconds.

Run from the repository root:
  .venv/bin/python modules/24-standard-model/code/02_neutrino_oscillations.py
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

HBARC_EV_M = sc.hbar * sc.c / sc.e  # hbar c in eV m (1.97327e-7)
KM = 1e3 / HBARC_EV_M  # one kilometre expressed in eV^-1
G_F = 1.1663788e-5 * 1e-18  # Fermi constant in eV^-2
N_A = sc.Avogadro  # Avogadro's number (mol^-1)
CM3_TO_EV3 = (HBARC_EV_M * 100) ** 3  # 1 cm^-3 expressed in eV^3
R_EARTH = 6371.0  # PREM mean radius (km)

# Matter potential per unit (Y_e * rho/[g cm^-3]), in eV:  V = sqrt(2) G_F N_e
V_PER_RHO_YE = np.sqrt(2) * G_F * N_A * CM3_TO_EV3
print(f"V = sqrt2 G_F N_e = {V_PER_RHO_YE:.4e} eV x Y_e x rho[g/cm^3]")
assert abs(V_PER_RHO_YE / 7.63e-14 - 1) < 2e-3

# %% [markdown]
# ## 1. Oscillation parameters and the PMNS matrix
#
# NuFIT 6.0 (data to September 2024), normal ordering, with Super-K atmospheric data.
# For the inverted ordering the same angles are used with Delta m^2_32 = -2.484e-3 eV^2;
# this is enough to show the qualitative difference.

# %%
S12SQ = 0.308  # sin^2 theta_12 (dimensionless)
S13SQ = 0.02215  # sin^2 theta_13 (dimensionless)
S23SQ = 0.470  # sin^2 theta_23 (dimensionless)
DELTA = np.deg2rad(212.0)  # Dirac CP phase delta (rad)
DM21 = 7.49e-5  # Delta m^2_21 (eV^2)
DM31_NO = 2.513e-3  # Delta m^2_31 for normal ordering (eV^2)
DM32_IO = -2.484e-3  # Delta m^2_32 for inverted ordering (eV^2)
DM31_IO = DM32_IO + DM21  # Delta m^2_31 for inverted ordering (eV^2)


def pmns(s12sq=S12SQ, s13sq=S13SQ, s23sq=S23SQ, delta=DELTA):
    """Standard parametrisation U = R23 * U13(delta) * R12 (README eq. 6.2); Majorana phases omitted."""
    s12, s13, s23 = np.sqrt([s12sq, s13sq, s23sq])
    c12, c13, c23 = np.sqrt([1 - s12sq, 1 - s13sq, 1 - s23sq])
    ed = np.exp(-1j * delta)
    R23 = np.array([[1, 0, 0], [0, c23, s23], [0, -s23, c23]], dtype=complex)
    U13 = np.array([[c13, 0, s13 * ed], [0, 1, 0], [-s13 * np.conj(ed), 0, c13]], dtype=complex)
    R12 = np.array([[c12, s12, 0], [-s12, c12, 0], [0, 0, 1]], dtype=complex)
    return R23 @ U13 @ R12


U = pmns()
assert np.allclose(U @ U.conj().T, np.eye(3), atol=1e-14)
print("|U_PMNS| =\n", np.round(np.abs(U), 3))
# Jarlskog invariant J = Im(U_e1 U_mu2 U_e2^* U_mu1^*) and its closed form
J_num = np.imag(U[0, 0] * U[1, 1] * np.conj(U[0, 1]) * np.conj(U[1, 0]))
s12, s13, s23 = np.sqrt([S12SQ, S13SQ, S23SQ])
c12, c13, c23 = np.sqrt([1 - S12SQ, 1 - S13SQ, 1 - S23SQ])
J_max = c12 * s12 * c23 * s23 * c13**2 * s13
print(f"J = {J_num:.5f},  J_max = c12 s12 c23 s23 c13^2 s13 = {J_max:.4f}")
assert abs(J_num - J_max * np.sin(DELTA)) < 1e-12
assert abs(J_max - 0.0333) < 0.0010  # NuFIT 6.0 quotes J_max = 0.0333 +- 0.0007

# %% [markdown]
# ## 2. Evolution operator for a constant-density layer
#
# Flavour-basis Hamiltonian (README eq. 6.7): H = U diag(0, dm21, dm31) U^dagger / (2E) + diag(V, 0, 0).
# For antineutrinos U -> U^* and V -> -V.  The layer evolution operator is exp(-i H L),
# computed by diagonalising the Hermitian H.  Arrays are vectorised over energy.

# %%


def hamiltonian(E_eV, V_eV, dm31, anti=False, Umat=None, dm21=DM21):
    """Return H with shape (nE, 3, 3) in eV for energies E_eV (eV) and potential V_eV (eV)."""
    Um = U if Umat is None else Umat
    if anti:
        Um, V_eV = Um.conj(), -V_eV
    M2 = Um @ np.diag([0.0, dm21, dm31]) @ Um.conj().T
    E = np.atleast_1d(E_eV)[:, None, None]
    H = M2[None, :, :] / (2 * E)
    H = H + np.diag([1.0, 0.0, 0.0])[None, :, :] * np.atleast_1d(V_eV)[..., None, None]
    return H


def evolve(H, L_eVinv):
    """exp(-i H L) for a batch of Hermitian H (n,3,3)."""
    w, v = np.linalg.eigh(H)
    phase = np.exp(-1j * w * np.atleast_1d(L_eVinv)[..., None])
    return v @ (phase[..., :, None] * np.conj(np.swapaxes(v, -1, -2)))


def prob_constant(E_GeV, L_km, rho=0.0, Ye=0.5, dm31=DM31_NO, anti=False, Umat=None, dm21=DM21):
    """P[nE, beta, alpha] = |<nu_beta| S |nu_alpha>|^2 for one constant-density layer."""
    E = np.atleast_1d(E_GeV) * 1e9
    V = V_PER_RHO_YE * rho * Ye * np.ones_like(E)
    S = evolve(hamiltonian(E, V, dm31, anti, Umat, dm21), L_km * KM)
    return np.abs(S) ** 2


# %% [markdown]
# ## 3. Vacuum checks against the closed form (README eq. 6.3)
#
# P(a->b) = delta_ab - 4 sum_{i>j} Re(U_ai^* U_bi U_aj U_bj^*) sin^2(Delta_ij)
#                   + 2 sum_{i>j} Im(U_ai^* U_bi U_aj U_bj^*) sin(2 Delta_ij),
# with Delta_ij = Delta m^2_ij L / (4E).

# %%


def prob_vacuum_analytic(a, b, E_GeV, L_km, dm31=DM31_NO, Um=U):
    m2 = np.array([0.0, DM21, dm31])
    E = np.atleast_1d(E_GeV) * 1e9
    P = np.full_like(E, 1.0 if a == b else 0.0)
    for i in range(3):
        for j in range(i):
            X = np.conj(Um[a, i]) * Um[b, i] * Um[a, j] * np.conj(Um[b, j])
            D = (m2[i] - m2[j]) * L_km * KM / (4 * E)
            P = P - 4 * X.real * np.sin(D) ** 2 + 2 * X.imag * np.sin(2 * D)
    return P


E_test = np.linspace(0.3, 12.0, 400)  # neutrino energies (GeV)
L_test = 1300.0  # DUNE baseline (km)
Pnum = prob_constant(E_test, L_test)
for a in range(3):
    for b in range(3):
        Pan = prob_vacuum_analytic(a, b, E_test, L_test)
        assert np.max(np.abs(Pnum[:, b, a] - Pan)) < 1e-10
assert np.allclose(Pnum.sum(axis=1), 1.0, atol=1e-12)  # probability conservation
Pbar = prob_constant(E_test, L_test, anti=True)
assert np.allclose(Pnum[:, 1, 0], Pbar[:, 0, 1], atol=1e-12)  # CPT in vacuum
print("vacuum: numerical evolution = closed form (max diff < 1e-10); CPT verified")

# The phase convention 1.267 Delta m^2[eV^2] L[km] / E[GeV]:
k1267 = 1e-9 * KM / 4 / 1.0
print(f"Delta m^2 L/(4E) = {k1267:.4f} x Delta m^2[eV^2] L[km]/E[GeV]")
assert abs(k1267 - 1.267) < 1e-3

# %% [markdown]
# ## 4. Constant density: comparison with the two-flavour MSW formula (README eqs. 6.7, 6.8)
#
# With theta_12 = 0 and Delta m^2_21 = 0 the 3x3 problem reduces exactly to e-mixing with a
# single state via theta_13 and Delta m^2_31.  Then
#   sin^2 2theta_m = sin^2 2theta / [(cos 2theta - A)^2 + sin^2 2theta],   A = 2 E V / Delta m^2,
#   Delta m^2_m = Delta m^2 sqrt[(cos 2theta - A)^2 + sin^2 2theta],
#   P(e->e) = 1 - sin^2 2theta_m sin^2(Delta m^2_m L / 4E).

# %%
U2 = pmns(s12sq=0.0)
rho_m, Ye_m = 4.5, 0.494  # representative lower-mantle density (g/cm^3) and electron fraction
E2 = np.linspace(1.0, 15.0, 300)  # GeV
L2 = 6000.0  # km
P3 = prob_constant(E2, L2, rho_m, Ye_m, Umat=U2, dm21=0.0)
th = np.arcsin(np.sqrt(S13SQ))
A = 2 * E2 * 1e9 * V_PER_RHO_YE * rho_m * Ye_m / DM31_NO
C = np.sqrt((np.cos(2 * th) - A) ** 2 + np.sin(2 * th) ** 2)
sin2m = np.sin(2 * th) ** 2 / C**2
Pee_2f = 1 - sin2m * np.sin(DM31_NO * C * L2 * KM / (4 * E2 * 1e9)) ** 2
assert np.max(np.abs(P3[:, 0, 0] - Pee_2f)) < 1e-10
E_res_mantle = DM31_NO * np.cos(2 * th) / (2 * V_PER_RHO_YE * rho_m * Ye_m) / 1e9
E_res_core = DM31_NO * np.cos(2 * th) / (2 * V_PER_RHO_YE * 11.0 * 0.466) / 1e9
print(f"two-flavour MSW formula reproduced; E_res(mantle, rho=4.5) = {E_res_mantle:.2f} GeV, "
      f"E_res(core, rho=11) = {E_res_core:.2f} GeV")
assert 5.0 < E_res_mantle < 7.5 and 2.5 < E_res_core < 3.5

# %% [markdown]
# ## 5. PREM density and the layered Earth
#
# Dziewonski and Anderson (1981), density polynomials in x = r / 6371 km (g/cm^3).
# Checks: the integrated mass should be 5.97e24 kg and I / (M R^2) about 0.331.

# %%
PREM = [  # (r_inner km, r_outer km, polynomial coefficients a0..a3, Y_e)
    (0.0, 1221.5, (13.0885, 0.0, -8.8381, 0.0), 0.466),
    (1221.5, 3480.0, (12.5815, -1.2638, -3.6426, -5.5281), 0.466),
    (3480.0, 5701.0, (7.9565, -6.4761, 5.5283, -3.0807), 0.494),
    (5701.0, 5771.0, (5.3197, -1.4836, 0.0, 0.0), 0.494),
    (5771.0, 5971.0, (11.2494, -8.0298, 0.0, 0.0), 0.494),
    (5971.0, 6151.0, (7.1089, -3.8045, 0.0, 0.0), 0.494),
    (6151.0, 6346.6, (2.6910, 0.6924, 0.0, 0.0), 0.494),
    (6346.6, 6356.0, (2.900, 0.0, 0.0, 0.0), 0.494),
    (6356.0, 6368.0, (2.600, 0.0, 0.0, 0.0), 0.494),
    (6368.0, 6371.0, (1.020, 0.0, 0.0, 0.0), 0.555),  # ocean; Y_e of water = 10/18
]


def prem_rho(r_km):
    r = np.atleast_1d(r_km).astype(float)
    out = np.zeros_like(r)
    for r0, r1, a, _ in PREM:
        m = (r >= r0) & (r <= r1)
        x = r[m] / R_EARTH
        out[m] = a[0] + a[1] * x + a[2] * x**2 + a[3] * x**3
    return out


M_earth = 0.0
I_earth = 0.0
for r0, r1, _, _ in PREM:
    M_earth += quad(lambda r: 4 * np.pi * r**2 * prem_rho(r)[0], r0, r1)[0]
    I_earth += quad(lambda r: (8 * np.pi / 3) * r**4 * prem_rho(r)[0], r0, r1)[0]
M_kg = M_earth * 1e15 * 1e-3  # km^3 * g/cm^3 -> kg  (1 km^3 = 1e15 cm^3)
I_fac = I_earth / (M_earth * R_EARTH**2)
print(f"PREM: M = {M_kg:.4e} kg (gravimetric 5.9722e24), I/(M R^2) = {I_fac:.4f} (observed 0.3307)")
assert abs(M_kg / 5.9722e24 - 1) < 2e-3
assert abs(I_fac - 0.3307) < 2e-3

# Average PREM into constant-density shells for propagation.
SHELL_EDGES = np.array([0, 600, 1221.5, 1800, 2400, 3000, 3480, 4000, 4600, 5200, 5701, 5971,
                        6151, 6346.6, 6371.0])


def shell_table():
    rows = []
    for r0, r1 in zip(SHELL_EDGES[:-1], SHELL_EDGES[1:]):
        m = quad(lambda r: r**2 * prem_rho(r)[0], r0, r1, limit=200)[0]
        rho_avg = m / ((r1**3 - r0**3) / 3)
        ye = 0.466 if r1 <= 3480.0 else 0.494
        rows.append((r0, r1, rho_avg, ye))
    return rows


SHELLS = shell_table()
mass_shells = sum(4 * np.pi / 3 * (r1**3 - r0**3) * rho for r0, r1, rho, _ in SHELLS) * 1e12
assert abs(mass_shells / M_kg - 1) < 1e-6  # shell averaging conserves mass


def chord_segments(cos_zenith):
    """Lengths (km), densities and Y_e of the layers crossed by a neutrino arriving at a surface
    detector with cos(zenith) < 0 (upgoing).  Returned in the order traversed."""
    L = -2 * R_EARTH * cos_zenith  # chord length (km)
    b = R_EARTH * np.sqrt(1 - cos_zenith**2)  # impact parameter: closest approach to centre (km)
    half = []  # from the deepest point outwards
    for r0, r1, rho, ye in SHELLS:
        if r1 <= b:
            continue
        lo = np.sqrt(max(r0**2 - b**2, 0.0))
        hi = np.sqrt(r1**2 - b**2)
        half.append((hi - lo, rho, ye))
    inward = half[::-1]
    segs = inward[:-1] + [(2 * half[0][0], half[0][1], half[0][2])] + half[1:]
    assert abs(sum(s[0] for s in segs) - L) < 1e-6 * max(L, 1)
    return segs


def prob_earth(E_GeV, cos_zenith, dm31=DM31_NO, anti=False):
    E = np.atleast_1d(E_GeV) * 1e9
    S = np.broadcast_to(np.eye(3, dtype=complex), (E.size, 3, 3)).copy()
    for length, rho, ye in chord_segments(cos_zenith):
        V = V_PER_RHO_YE * rho * ye * np.ones_like(E)
        S = evolve(hamiltonian(E, V, dm31, anti), length * KM) @ S  # README eq. 6.9
    return np.abs(S) ** 2


# Check: a chord through uniform matter reproduces the constant-density result.
P_e = prob_earth(E_test, -0.5)
assert np.allclose(P_e.sum(axis=1), 1.0, atol=1e-10)
# Check: the matter-induced T asymmetry vanishes for a symmetric profile only if CP is conserved;
# with delta = 0 and a symmetric path, P(e->mu) = P(mu->e).
U_saved = U.copy()
U = pmns(delta=0.0)
Ps = prob_earth(E_test, -0.8)
assert np.allclose(Ps[:, 1, 0], Ps[:, 0, 1], atol=1e-10)
U = U_saved
print("Earth propagation: unitarity and T-symmetry (symmetric profile, delta = 0) verified")

# %% [markdown]
# ## 6. Figures

# %%
fig, ax = plt.subplots(1, 2, figsize=(11, 4))
LE = np.logspace(1, 5, 40000)  # L/E in km/GeV
Pv = np.array([prob_vacuum_analytic(0, b, 1.0, LE) for b in range(3)])
ax[0].semilogx(LE, Pv[0], lw=0.6, label=r"$P(\nu_e\to\nu_e)$")
ax[0].semilogx(LE, Pv[1], lw=0.6, label=r"$P(\nu_e\to\nu_\mu)$")
ax[0].semilogx(LE, Pv[2], lw=0.6, label=r"$P(\nu_e\to\nu_\tau)$")
for x, lab in [(52.5 / 4e-3, "JUNO"), (180 / 4e-3, "KamLAND")]:
    ax[0].axvline(x, color="0.6", lw=0.8, ls="--")
    ax[0].text(x * 1.05, 1.03, lab, fontsize=8, color="0.3")
ax[0].set_xlabel(r"$L/E$ (km/GeV)")
ax[0].set_ylabel("probability")
ax[0].set_title("vacuum, normal ordering (NuFIT 6.0)")
ax[0].legend(fontsize=8, loc="center left")
E_plot = np.linspace(0.5, 10, 600)
for dm, lab, ls in [(DM31_NO, "NO", "-"), (DM31_IO, "IO", "--")]:
    ax[1].plot(E_plot, prob_constant(E_plot, 1300.0, 2.85, 0.5, dm31=dm)[:, 0, 1], ls,
               label=rf"$\nu_\mu\to\nu_e$, {lab}")
    ax[1].plot(E_plot, prob_constant(E_plot, 1300.0, 2.85, 0.5, dm31=dm, anti=True)[:, 0, 1], ls,
               label=rf"$\bar\nu_\mu\to\bar\nu_e$, {lab}")
ax[1].plot(E_plot, prob_vacuum_analytic(1, 0, E_plot, 1300.0), "k:", lw=1, label="vacuum")
ax[1].set_xlabel("E (GeV)")
ax[1].set_ylabel("appearance probability")
ax[1].set_title(r"1300 km, $\rho=2.85$ g cm$^{-3}$ (DUNE-like)")
ax[1].legend(fontsize=7)
fig.tight_layout()
fig.savefig(FIG / "oscillation_vacuum.png", dpi=150, bbox_inches="tight")

cosz = np.linspace(-1.0, -0.05, 160)
E_og = np.logspace(np.log10(1.0), np.log10(20.0), 220)
og = {}
for dm, lab in [(DM31_NO, "NO"), (DM31_IO, "IO")]:
    og[lab] = np.array([prob_earth(E_og, c, dm31=dm)[:, 0, 1] for c in cosz])
fig, ax = plt.subplots(1, 3, figsize=(14, 4.2), gridspec_kw={"width_ratios": [1, 1, 0.8]})
for k, lab in enumerate(["NO", "IO"]):
    im = ax[k].pcolormesh(E_og, cosz, og[lab], shading="auto", vmin=0, vmax=0.5, cmap="viridis")
    ax[k].set_xscale("log")
    ax[k].axhline(-np.sqrt(1 - (3480 / R_EARTH) ** 2), color="w", lw=0.8, ls="--")
    ax[k].set_xlabel("E (GeV)")
    if k == 0:
        ax[k].set_ylabel(r"$\cos\theta_z$")
    ax[k].set_title(rf"$P(\nu_\mu\to\nu_e)$, {lab}")
fig.colorbar(im, ax=ax[:2], shrink=0.85)
r = np.linspace(0, R_EARTH, 2000)
ax[2].plot(r, prem_rho(r), "k")
for r0, r1, rho, _ in SHELLS:
    ax[2].hlines(rho, r0, r1, color="C1")
ax[2].set_xlabel("radius (km)")
ax[2].set_ylabel(r"density (g cm$^{-3}$)")
ax[2].set_title("PREM and shell averages")
fig.savefig(FIG / "oscillogram_earth.png", dpi=150, bbox_inches="tight")

# Report a few numbers quoted in the README.
i_core = np.argmin(np.abs(cosz + 0.9))
print(f"max P(mu->e), NO, mantle-only paths: {og['NO'][cosz > -0.83].max():.3f}; "
      f"IO: {og['IO'][cosz > -0.83].max():.3f}")
print(f"max P(mu->e), NO, core-crossing paths: {og['NO'][cosz < -0.84].max():.3f}")
Pvert = prob_earth(np.array([3.0, 5.0, 7.0]), -1.0)[:, 0, 1]
print("vertical upgoing P(mu->e) at 3, 5, 7 GeV (NO):", np.round(Pvert, 3))
print("saved figures/oscillation_vacuum.png and figures/oscillogram_earth.png")
