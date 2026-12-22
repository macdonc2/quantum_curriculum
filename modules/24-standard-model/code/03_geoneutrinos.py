"""Module 24, script 03: geoneutrinos from uranium and thorium, and what they say about the Earth's heat.

What the script does
--------------------
1. Specific antineutrino luminosity and radiogenic heat per kilogram of natural U, Th and K
   from half-lives, isotopic abundances and the chain Q-values (README eq. 11.1).  Checked
   against the values tabulated by Fiorentini, Lissia and Mantovani, Phys. Rep. 453 (2007) 117.
2. The flux at the surface from a uniform spherical shell (README eq. 11.3): the closed form
   is checked against direct numerical integration of 1/(4 pi d^2) over the shell.
3. The oscillation-averaged survival probability <P_ee> (README eq. 11.4), checked against
   the time-averaged three-flavour vacuum probability.
4. An approximate detected spectrum: allowed beta shapes for the few branches of each chain with
   endpoints above the inverse-beta-decay (IBD) threshold, times the IBD cross-section
   (README eq. 11.5).  Its spectrum-weighted cross-section is checked, to 5 %, against the
   standard conversions 1 TNU = 7.8e4 (U) and 2.5e5 (Th) antineutrinos cm^-2 s^-1.
5. A simple Earth: bulk silicate Earth (BSE) with U = 20 ppb, Th = 80 ppb, K = 240 ppm
   (McDonough and Sun 1995); continental crust with U = 1.3 ppm, Th = 5.6 ppm, K = 1.5 %
   (Rudnick and Gao 2003); the remainder in a uniform mantle.  Computes heat, fluxes and the
   signal in TNU at a continental site, and the mantle signal per terawatt of mantle U+Th heat.
6. Figure figures/geoneutrinos.png: approximate detected spectra, and predicted signal versus
   radiogenic heat compared with the Borexino measurement.

Units: SI for geophysical quantities (kg, m, W); MeV for particle energies; fluxes in cm^-2 s^-1.
1 TNU = one IBD event per 1e32 free protons per year at 100 % efficiency.

Expect: all assertions pass; BSE heat close to 20 TW; continental-site signal of order 40 TNU,
mantle about 10 TNU; run time about a second.

Run from the repository root:
  .venv/bin/python modules/24-standard-model/code/03_geoneutrinos.py
"""
# %%
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import constants as sc
from scipy.integrate import quad
from scipy.special import loggamma

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)

YEAR = 365.25 * 86400  # Julian year (s)
MEV = sc.e * 1e6  # 1 MeV in J
N_A = sc.Avogadro  # mol^-1
M_E = 0.51099895  # electron mass (MeV)
ALPHA = sc.fine_structure  # fine-structure constant (dimensionless)
R_E = 6.371e6  # Earth radius (m)

# %% [markdown]
# ## 1. Specific luminosity and heat (README eq. 11.1)
#
# For a parent of half-life T, molar mass A and atomic abundance f in the natural element,
# the decay rate per kg of element is f N_A (1000/A_elem) ln2/T.  Each decay of the full U-238
# chain emits 6 antineutrinos and deposits Q - <E_nu> = 47.7 MeV of heat (Q = 51.7 MeV);
# Th-232: 4 antineutrinos, 40.4 MeV heat (Q = 42.7 MeV); U-235: 4 antineutrinos, 44.0 MeV heat.
# K-40: 89.28 % beta-minus (one antineutrino), 10.72 % electron capture; mean heat per decay
# about 0.66 MeV.

# %%
ISOTOPES = {
    #  name: (element molar mass g/mol, atomic abundance, half-life yr, antineutrinos/decay, heat MeV/decay)
    "U238": (238.0289, 0.992742, 4.468e9, 6.0, 47.7),
    "U235": (238.0289, 0.007204, 7.04e8, 4.0, 44.0),
    "Th232": (232.0377, 1.0, 1.405e10, 4.0, 40.4),
    "K40": (39.0983, 1.17e-4, 1.248e9, 0.8928, 0.66),
}


def specific(name):
    A, f, T, nnu, heat = ISOTOPES[name]
    rate = f * N_A * 1000.0 / A * np.log(2) / (T * YEAR)  # decays per kg of element per s
    return rate, rate * nnu, rate * heat * MEV  # (Bq/kg, antineutrinos/kg/s, W/kg)


spec = {k: specific(k) for k in ISOTOPES}
L_U = spec["U238"][1] + spec["U235"][1]  # antineutrinos per kg natural U per s
H_U = spec["U238"][2] + spec["U235"][2]  # W per kg natural U
L_Th, H_Th = spec["Th232"][1], spec["Th232"][2]
L_K, H_K = spec["K40"][1], spec["K40"][2]
print(f"U : {spec['U238'][0]:.3e} Bq/kg(U-238), nu-bar luminosity {L_U:.3e} /kg/s, heat {H_U*1e6:.1f} uW/kg")
print(f"Th: {spec['Th232'][0]:.3e} Bq/kg, nu-bar luminosity {L_Th:.3e} /kg/s, heat {H_Th*1e6:.1f} uW/kg")
print(f"K : {spec['K40'][0]:.3e} Bq/kg, nu-bar luminosity {L_K:.3e} /kg/s, heat {H_K*1e9:.2f} nW/kg")
# Fiorentini et al. (2007): U-238 chain 7.46e7 /kg/s and 94.6 uW/kg per kg U-238;
# natural U 98.5 uW/kg; Th 1.62e7 /kg/s and 26.3 uW/kg; natural K 3.33 nW/kg.
assert abs(spec["U238"][1] / 0.992742 / 7.46e7 - 1) < 0.01
assert abs(H_U / 98.5e-6 - 1) < 0.01
assert abs(L_Th / 1.62e7 - 1) < 0.01 and abs(H_Th / 26.3e-6 - 1) < 0.01
assert abs(H_K / 3.33e-9 - 1) < 0.03

# %% [markdown]
# ## 2. Flux from a uniform shell (README eq. 11.3)
#
# A source of a emissions per unit volume per second filling r1 < r < r2, seen from a point at
# distance D >= r2 from the centre, gives Phi = (a / 2D) [F(r2) - F(r1)] with
# F(r) = rD + (r^2 - D^2)/2 ln[(D+r)/(D-r)].  For a full ball seen from its surface Phi = a R / 2.
# Independent check: in observer-centred coordinates dV/(4 pi s^2) = ds dOmega/(4 pi), so
# Phi = (a/2) int_0^1 dc [chord length inside the shell along direction c = cos(angle to nadir)].

# %%


def _F(r, D):
    if r == 0:
        return 0.0
    if r == D:
        return D**2
    return r * D + 0.5 * (r**2 - D**2) * np.log((D + r) / (D - r))


def shell_flux(a, r1, r2=R_E, D=R_E):
    """Flux (per m^2 per s if a is per m^3 per s) at distance D from the centre."""
    return a / (2 * D) * (_F(r2, D) - _F(r1, D))


def shell_flux_numeric(a, r1, r2=R_E, D=R_E):
    chord = lambda rho, c: 2 * np.sqrt(max(rho**2 - D**2 * (1 - c**2), 0.0))
    f = lambda c: chord(r2, c) - chord(r1, c)
    pts = [np.sqrt(1 - (r / D) ** 2) for r in (r1, r2) if 0 < r < D]
    return 0.5 * a * quad(f, 0, 1, points=pts or None, epsabs=0, epsrel=1e-11, limit=200)[0]


for r1, r2 in [(0.0, R_E), (3.48e6, R_E), (6.336e6, R_E), (3.48e6, 6.336e6)]:
    an, nu = shell_flux(1.0, r1, r2), shell_flux_numeric(1.0, r1, r2)
    print(f"shell {r1/1e3:6.0f}-{r2/1e3:6.0f} km: closed form {an:.6e} m, numerical {nu:.6e} m")
    assert abs(an / nu - 1) < 1e-6
assert abs(shell_flux(1.0, 0.0) - R_E / 2) < 1e-6
# thin-shell limit Phi ~ (a h / 2)[1 + ln(2R/h)]
h = 3.5e4
assert abs(shell_flux(1.0, R_E - h) / (0.5 * h * (1 + np.log(2 * R_E / h))) - 1) < 0.01

# %% [markdown]
# ## 3. Averaged survival probability (README eq. 11.4)
#
# Geoneutrino baselines (tens to thousands of km at 2-3 MeV) are far beyond the oscillation
# lengths 4 pi E / Delta m^2 (about 100 km for Delta m^2_21), so the probability averages:
# <P_ee> = c13^4 (1 - sin^2 2theta12 / 2) + s13^4.

# %%
S12SQ, S13SQ = 0.308, 0.02215  # NuFIT 6.0
c12sq, c13sq = 1 - S12SQ, 1 - S13SQ
Pee = c13sq**2 * (1 - 2 * S12SQ * c12sq) + S13SQ**2
# check against the long-time average of |sum_i |U_ei|^2 exp(-i m_i^2 L/2E)|^2
Ue2 = np.array([c12sq * c13sq, S12SQ * c13sq, S13SQ])
assert abs(np.sum(Ue2**2) - Pee) < 1e-12
print(f"<P_ee> = {Pee:.4f}")
L_osc_21 = 4 * np.pi * 3.0e6 / 7.49e-5 * (sc.hbar * sc.c / sc.e) / 1e3  # km, for E = 3 MeV
print(f"oscillation length for Delta m^2_21 at 3 MeV: {L_osc_21:.0f} km")

# %% [markdown]
# ## 4. Approximate detected spectrum (README eq. 11.5)
#
# IBD: nubar_e + p -> e+ + n, threshold 1.806 MeV.  Zeroth-order cross-section
# sigma = 9.52e-44 cm^2 (E_e p_e / MeV^2), E_e = E_nu - 1.293 MeV (Vogel and Beacom 1999).
# Branches above threshold (approximate absolute intensities per chain decay, from nuclear data
# tables): U chain: Pa-234m (endpoint 2.27 MeV, 0.98), Bi-214 (3.27 MeV, 0.19; 1.89 MeV, 0.07);
# Th chain: Bi-212 (2.25 MeV, 0.555), Ac-228 (2.07 MeV, 0.10).  Shapes are allowed beta spectra
# with the relativistic Fermi function (important for Z = 84-92).  With rounded intensities the
# close agreement below is partly fortuitous.  Published spectra (Enomoto and collaborators) sum
# hundreds of branches with forbidden-transition shape factors; this is a teaching approximation.

# %%
DELTA_NP = 1.293  # neutron-proton mass difference (MeV)
E_THR = ((M_E + 939.565) ** 2 - 938.272**2) / (2 * 938.272)  # IBD threshold (MeV)
assert abs(E_THR - 1.806) < 1e-3


def sigma_ibd(E):
    Ee = E - DELTA_NP
    pe = np.sqrt(np.clip(Ee**2 - M_E**2, 0, None))
    return np.where(E > E_THR, 9.52e-44 * Ee * pe, 0.0)  # cm^2


def fermi_function(Z, W):
    """Relativistic Fermi function for beta-minus decay to a daughter of charge Z.
    W: total electron energy in units of m_e c^2.  Point-charge Coulomb wavefunction evaluated
    at the nuclear radius R = 1.2 A^(1/3) fm with A = 2.5 Z."""
    W = np.asarray(W, dtype=float)
    p = np.sqrt(np.clip(W**2 - 1, 1e-12, None))  # momentum in m_e c
    g = np.sqrt(1 - (ALPHA * Z) ** 2)
    eta = ALPHA * Z * W / p
    R = 1.2 * (2.5 * Z) ** (1 / 3) / 386.159  # nuclear radius in units of hbar/(m_e c)
    lg = loggamma(g + 1j * eta).real
    logF = (np.log(2 * (1 + g)) + (2 * g - 2) * np.log(2 * p * R) + np.pi * eta + 2 * lg
            - 2 * loggamma(2 * g + 1).real)
    return np.exp(logF)


def beta_nu_spectrum(Enu, Q, Z_daughter):
    """Allowed antineutrino spectrum (normalised to 1) for endpoint kinetic energy Q (MeV)."""
    def shape(En):
        W = (Q + M_E - En) / M_E  # total electron energy in m_e
        ok = (En > 0) & (En < Q)
        Wc = np.where(ok, W, 2.0)
        val = np.sqrt(Wc**2 - 1) * Wc * En**2 * fermi_function(Z_daughter, Wc)
        return np.where(ok, val, 0.0)
    En = np.linspace(0, Q, 4001)
    return shape(np.asarray(Enu, dtype=float)) / np.trapezoid(shape(En), En)


BRANCHES = {  # (endpoint MeV, daughter Z, intensity per chain decay)
    "U": [(2.27, 92, 0.98), (3.27, 84, 0.19), (1.89, 84, 0.07)],
    "Th": [(2.25, 84, 0.555), (2.07, 90, 0.10)],
}
N_NU = {"U": 6.0, "Th": 4.0}  # antineutrinos per chain decay
E = np.linspace(1.0, 3.4, 2401)  # MeV
spectra = {}
for chain, brs in BRANCHES.items():
    # spectrum per emitted antineutrino (all energies), above 1 MeV
    spectra[chain] = sum(I * beta_nu_spectrum(E, Q, Z) for Q, Z, I in brs) / N_NU[chain]
NP_T = 1e32 * YEAR  # target protons x seconds in one TNU exposure
conv = {}
for chain in spectra:
    sig_avg = np.trapezoid(sigma_ibd(E) * spectra[chain], E)  # cm^2 per emitted antineutrino
    conv[chain] = NP_T * sig_avg * 1e6  # TNU per (1e6 cm^-2 s^-1) of nubar_e flux
print(f"spectrum-weighted IBD: U {conv['U']:.2f} TNU per 1e6/cm2/s (reference 12.8), "
      f"Th {conv['Th']:.2f} (reference 4.04)")
assert abs(conv["U"] / 12.8 - 1) < 0.05 and abs(conv["Th"] / 4.04 - 1) < 0.05
CONV_U, CONV_TH = 12.8, 4.04  # use the reference conversions (Fiorentini et al. 2007) below

# %% [markdown]
# ## 5. A simple Earth

# %%
M_EARTH = 5.972e24  # kg
M_CORE = 1.932e24  # PREM core mass (kg)
M_BSE = M_EARTH - M_CORE  # bulk silicate Earth = mantle + crust (kg)
M_CC = 2.1e22  # continental crust mass (kg), approximate
RHO_CC, H_CC = 2800.0, 3.5e4  # continental crust density (kg/m^3) and thickness (m)
R_CMB = 3.48e6  # core-mantle boundary radius (m)

BSE = {"U": 20e-9, "Th": 80e-9, "K": 240e-6}  # mass fractions
CC = {"U": 1.3e-6, "Th": 5.6e-6, "K": 1.5e-2}
HEAT = {"U": H_U, "Th": H_Th, "K": H_K}
LUM = {"U": spec["U238"][1], "Th": L_Th}  # only U-238 and Th-232 chains give IBD-detectable nubar

mantle = {}
M_MANTLE = M_BSE - M_CC
for el in BSE:
    mantle[el] = (BSE[el] * M_BSE - CC[el] * M_CC) / M_MANTLE
heat_bse = {el: BSE[el] * M_BSE * HEAT[el] / 1e12 for el in BSE}
heat_cc = {el: CC[el] * M_CC * HEAT[el] / 1e12 for el in BSE}
print("mantle abundances: U %.1f ppb, Th %.1f ppb, K %.0f ppm" % (mantle["U"] * 1e9, mantle["Th"] * 1e9, mantle["K"] * 1e6))
print("BSE heat (TW): " + ", ".join(f"{k} {v:.2f}" for k, v in heat_bse.items()) + f", total {sum(heat_bse.values()):.1f}")
print("continental crust heat (TW): " + ", ".join(f"{k} {v:.2f}" for k, v in heat_cc.items()) + f", total {sum(heat_cc.values()):.1f}")
assert 18 < sum(heat_bse.values()) < 22  # 'medium-Q' BSE, about 20 TW

rho_mantle = M_MANTLE / (4 * np.pi / 3 * (R_E**3 - R_CMB**3))  # mean mantle density (kg/m^3)
print(f"mean mantle density {rho_mantle:.0f} kg/m^3")


def signal(abund_mantle, abund_crust):
    """Signal (TNU) and oscillated fluxes (cm^-2 s^-1) at a continental site."""
    out = {}
    for el, cv in [("U", CONV_U), ("Th", CONV_TH)]:
        a_m = abund_mantle[el] * rho_mantle * LUM[el]  # m^-3 s^-1
        a_c = abund_crust[el] * RHO_CC * LUM[el]
        phi_m = shell_flux(a_m, R_CMB, R_E - H_CC) * 1e-4 * Pee  # cm^-2 s^-1 (mantle below the crust)
        phi_c = shell_flux(a_c, R_E - H_CC) * 1e-4 * Pee
        out[el] = (phi_m, phi_c, cv * phi_m / 1e6, cv * phi_c / 1e6)
    return out


sig = signal(mantle, CC)
S_mantle = sig["U"][2] + sig["Th"][2]
S_crust = sig["U"][3] + sig["Th"][3]
print(f"continental site: crust {S_crust:.1f} TNU, mantle {S_mantle:.1f} TNU, total {S_crust + S_mantle:.1f} TNU")
print(f"  unoscillated U+Th flux {(sum(v[0] + v[1] for v in sig.values())) / Pee:.2e} cm^-2 s^-1")
assert 25 < S_crust + S_mantle < 50 and 5 < S_mantle < 15
heat_mantle_UTh = (mantle["U"] * H_U + mantle["Th"] * H_Th) * M_MANTLE / 1e12
tnu_per_tw = S_mantle / heat_mantle_UTh
print(f"mantle U+Th heat {heat_mantle_UTh:.1f} TW -> {tnu_per_tw:.2f} TNU per TW (Th/U = {mantle['Th']/mantle['U']:.2f})")
# Borexino (2020): mantle 21.2 TNU <-> 24.6 TW, i.e. 0.86 TNU/TW for its mantle models
assert 0.6 < tnu_per_tw < 1.1

# %% [markdown]
# ## 6. Figure

# %%
fig, ax = plt.subplots(1, 2, figsize=(11, 4))
NPY = 1e32 * YEAR
for chain, abund, col in [("U", CC["U"], "C0"), ("Th", CC["Th"], "C1")]:
    a_c = abund * RHO_CC * LUM[chain]
    phi = shell_flux(a_c, R_E - H_CC) * 1e-4 * Pee * N_NU[chain] / N_NU[chain]
    rate = NPY * phi * sigma_ibd(E) * spectra[chain]  # events per MeV per 1e32 p per yr
    ax[0].plot(E, rate, col, label=f"{chain} chain (crust)")
ax[0].axvline(E_THR, color="0.5", ls=":", lw=0.8)
ax[0].set_xlabel(r"$E_{\bar\nu}$ (MeV)")
ax[0].set_ylabel(r"events MeV$^{-1}$ per $10^{32}$ p per yr")
ax[0].set_title("approximate detected spectra")
ax[0].legend()

H_tot = np.linspace(5, 45, 200)  # total radiogenic heat of BSE (TW)
crust_heat = sum(heat_cc.values())
mantle_heat = np.clip(H_tot - crust_heat, 0, None)
# scale the reference mantle (all of U, Th, K in proportion) to the requested mantle heat
ref_mantle_heat = sum(mantle[el] * M_MANTLE * HEAT[el] for el in mantle) / 1e12
S_tot = S_crust + S_mantle * mantle_heat / ref_mantle_heat
ax[1].plot(H_tot, S_tot, "k", label="model: crust fixed, mantle scaled")
ax[1].axhspan(47.0 - 8.0, 47.0 + 8.7, color="C2", alpha=0.3, label="Borexino 2020 (68 %)")
ax[1].axvline(sum(heat_bse.values()), color="0.5", ls="--", lw=0.8)
ax[1].text(sum(heat_bse.values()) + 0.5, 31, "BSE\n(20 ppb U)", fontsize=8)
ax[1].axvline(46, color="C3", ls="--", lw=0.8)
ax[1].text(41.2, 31, "surface\nheat flow", fontsize=8, color="C3")
ax[1].set_xlabel("radiogenic heat of the silicate Earth (TW)")
ax[1].set_ylabel("U + Th signal at a continental site (TNU)")
ax[1].legend(fontsize=8, loc="upper left")
fig.tight_layout()
fig.savefig(FIG / "geoneutrinos.png", dpi=150, bbox_inches="tight")
print("saved figures/geoneutrinos.png")
