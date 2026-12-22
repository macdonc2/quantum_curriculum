# %% [markdown]
# # Module 30, script 02: neutrinos, dark energy and the scales of the frontier
#
# The numbers behind README Sections 3, 4 and 8: how a reactor experiment at
# 52.5 km tells the neutrino mass orderings apart, what the double-beta-decay
# limits mean for the effective Majorana mass, what DESI's preferred dark energy
# does as a function of redshift, the energy scale of inflation allowed by the
# tensor-to-scalar bound, the vacuum energy density, and the thorium-229 nuclear
# clock transition.

# %%
"""Frontier numbers in particle physics and cosmology, with self-checks.

What it computes
----------------
1. The reactor electron-antineutrino survival probability (README eq. 3.1) for the
   normal and inverted orderings, checked against direct evaluation of
   |sum_i |U_ei|^2 exp(-i m_i^2 L / 2E)|^2 with the full PMNS matrix, and checked
   to make the orderings indistinguishable when Delta m^2_21 -> 0. The expected
   visible-energy spectra at L = 52.5 km use an approximate reactor flux
   (Vogel and Engel 1989, uranium-235 only), the inverse-beta-decay cross section
   at leading order, and 3 per cent / sqrt(E) resolution: illustrative shapes,
   not a JUNO sensitivity calculation.
2. The effective Majorana mass m_bb (eq. 3.2) as a band against the lightest
   neutrino mass for both orderings, scanning the Majorana phases; checked against
   the analytic extremes of the inverted band at m_3 = 0. The minimal mass sums
   for the two orderings. The conversion (eq. 3.3) of the KamLAND-Zen half-life
   limit to m_bb for a range of nuclear matrix elements.
3. Dark energy in the CPL parametrisation (eq. 4.3): rho_DE(a) in closed form,
   checked by integrating the continuity equation numerically; w(z), the redshift of
   phantom crossing, and H(z)/H_LCDM(z) for the DESI DR2 + CMB + DESY5 best fit.
4. The inflationary energy scale V^(1/4) for a tensor-to-scalar ratio r
   (eq. 4.4), the vacuum energy density rho_Lambda^(1/4) (eq. 4.5) and its ratio to
   the reduced Planck scale to the fourth power, and the axion mass-to-frequency
   conversion.
5. The thorium-229 isomer energy and wavelength from the frequency measured by
   Zhang et al. (2024) (Section 8.2).

Units: natural units (eV, GeV) for particle physics and cosmology, with explicit
conversions through scipy.constants; reactor baselines in m and energies in MeV.

What to expect
--------------
All assertions pass in a few seconds. figures/neutrinos_cosmology.png:
(a) reactor spectra for the two orderings, (b) the m_bb bands with current limits,
(c) w(z) and H(z)/H_LCDM for DESI's best fit, (d) V^(1/4) against r.
"""
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import constants as C
from scipy.integrate import solve_ivp

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)
rng = np.random.default_rng(3002)

hbar_c_eV_m = C.hbar * C.c / C.e        # hbar c in eV m
GeV = 1e9                                # eV per GeV

# %% [markdown]
# ## 1. Reactor oscillations and the mass ordering

# %%
# Representative oscillation parameters, close to the 2024-2026 global fits
s12sq = 0.307        # sin^2 theta_12
s13sq = 0.0220       # sin^2 theta_13
dm21 = 7.50e-5       # Delta m^2_21, eV^2
dm31_NO = 2.530e-3   # Delta m^2_31 in the normal ordering, eV^2
# Inverted ordering: choose |Delta m^2_32| so that the "effective" splitting
# Delta m^2_ee = cos^2(th12)|dm31| + sin^2(th12)|dm32| is the same as for NO
c12sq = 1 - s12sq
dmee = c12sq * dm31_NO + s12sq * (dm31_NO - dm21)
dm32_IO = -(dmee - c12sq * dm21)   # then dm31_IO = dm32_IO + dm21
dm31_IO = dm32_IO + dm21

k_osc = 1e-6 / (4 * hbar_c_eV_m)   # Delta = k_osc * dm2[eV^2] * L[m] / E[MeV]  (phase dm2 L / 4E)
print(f"Oscillation phase constant: {k_osc:.5f} (the textbook 1.267)")
assert abs(k_osc - 1.26693) < 1e-4


def p_ee(L, E, s12sq, s13sq, dm21, dm31):
    """Survival probability of reactor antineutrinos in vacuum (eq. 3.1). L in m, E in MeV."""
    dm32 = dm31 - dm21
    c12sq, c13sq = 1 - s12sq, 1 - s13sq
    s2_2t12 = 4 * s12sq * c12sq
    s2_2t13 = 4 * s13sq * c13sq
    D21, D31, D32 = (k_osc * dm * L / E for dm in (dm21, dm31, dm32))
    return (1 - c13sq**2 * s2_2t12 * np.sin(D21) ** 2
            - s2_2t13 * (c12sq * np.sin(D31) ** 2 + s12sq * np.sin(D32) ** 2))


def p_ee_matrix(L, E, s12sq, s13sq, dm21, dm31):
    """Same from |sum_i |U_ei|^2 exp(-i m_i^2 L / 2E)|^2 (only the first row of U matters)."""
    c12sq, c13sq = 1 - s12sq, 1 - s13sq
    Ue2 = np.array([c12sq * c13sq, s12sq * c13sq, s13sq])   # |U_e1|^2, |U_e2|^2, |U_e3|^2
    m2 = np.array([0.0, dm21, dm31])                        # m_i^2 up to a common constant, eV^2
    ph = np.exp(-1j * 2 * k_osc * np.outer(L / E, m2))      # m^2 L / 2E = 2 * (m^2 L / 4E)
    return np.abs(ph @ Ue2) ** 2


L = 52.5e3                        # JUNO mean baseline, m
E = np.linspace(1.85, 9.0, 3000)  # antineutrino energy, MeV
for dm31 in (dm31_NO, dm31_IO):
    a = p_ee(L, E, s12sq, s13sq, dm21, dm31)
    b = p_ee_matrix(L, E, s12sq, s13sq, dm21, dm31)
    assert np.max(abs(a - b)) < 1e-12
    assert a.min() >= 0 and a.max() <= 1
print("Analytic three-flavour P_ee equals the PMNS-matrix evaluation (1e-12)")

# With Delta m^2_21 -> 0 the two orderings must coincide (no interference to tell them apart)
tiny = 0.0
pa = p_ee(L, E, s12sq, s13sq, tiny, dmee)
pb = p_ee(L, E, s12sq, s13sq, tiny, -dmee)
assert np.max(abs(pa - pb)) < 1e-9
print("Orderings indistinguishable when Delta m^2_21 -> 0: verified")

# Visible spectra
Ee = E - 1.293                    # positron energy (neutron recoil neglected), MeV
pe = np.sqrt(np.clip(Ee**2 - 0.511**2, 0, None))
sigma_ibd = Ee * pe               # leading-order IBD cross section up to a constant
flux = np.exp(0.870 - 0.160 * E - 0.0910 * E**2)   # Vogel-Engel 235U shape
Evis = Ee + 0.511                 # visible energy, MeV


def smear(spec, Evis, res=0.03):
    out = np.zeros_like(spec)
    dE = Evis[1] - Evis[0]
    for i, e0 in enumerate(Evis):
        s = res * np.sqrt(e0)
        out += spec[i] * np.exp(-0.5 * ((Evis - e0) / s) ** 2) / (np.sqrt(2 * np.pi) * s) * dE
    return out


spec_NO = smear(flux * sigma_ibd * p_ee(L, E, s12sq, s13sq, dm21, dm31_NO), Evis)
spec_IO = smear(flux * sigma_ibd * p_ee(L, E, s12sq, s13sq, dm21, dm31_IO), Evis)
spec_0 = smear(flux * sigma_ibd, Evis)
norm = spec_0.max()
diff = np.max(abs(spec_NO - spec_IO)) / norm
print(f"Largest NO-IO difference in the smeared spectrum: {100 * diff:.1f} % of the unoscillated peak")

# %% [markdown]
# ## 2. Neutrinoless double-beta decay

# %%
def masses(m_light, ordering):
    if ordering == "NO":
        m1 = m_light
        return m1, np.sqrt(m1**2 + dm21), np.sqrt(m1**2 + dm31_NO)
    m3 = m_light
    m1 = np.sqrt(m3**2 - dm31_IO)            # dm31_IO < 0
    return m1, np.sqrt(m1**2 + dm21), m3


def mbb_band(m_light, ordering, nphase=181):
    m1, m2, m3 = masses(m_light, ordering)
    U1, U2, U3 = (1 - s12sq) * (1 - s13sq), s12sq * (1 - s13sq), s13sq
    al = np.linspace(0, 2 * np.pi, nphase)
    A, B = np.meshgrid(al, al)
    val = np.abs(U1 * m1 + U2 * m2 * np.exp(1j * A) + U3 * m3 * np.exp(1j * B))
    return val.min(), val.max()


mlight = np.logspace(-4, 0, 160)   # lightest neutrino mass, eV
band = {o: np.array([mbb_band(m, o) for m in mlight]) for o in ("NO", "IO")}

# Analytic extremes of the IO band at m3 = 0
m1, m2, _ = masses(0.0, "IO")
c13sq = 1 - s13sq
lo_an = c13sq * abs((1 - s12sq) * m1 - s12sq * m2)
hi_an = c13sq * ((1 - s12sq) * m1 + s12sq * m2)
lo_num, hi_num = mbb_band(0.0, "IO", nphase=721)
assert abs(lo_num - lo_an) < 2e-4 and abs(hi_num - hi_an) < 1e-6
print(f"IO band at m3 = 0: {1e3 * lo_an:.1f} to {1e3 * hi_an:.1f} meV (analytic = numerical)")

sum_NO = sum(masses(0.0, "NO"))
sum_IO = sum(masses(0.0, "IO"))
print(f"Minimal sums: NO {sum_NO:.4f} eV, IO {sum_IO:.4f} eV")
assert abs(sum_NO - 0.059) < 0.002 and abs(sum_IO - 0.099) < 0.003

# Half-life to m_bb: 1/T = G gA^4 |M|^2 (m_bb/m_e)^2
G0v_Xe = 14.58e-15     # phase-space factor for 136Xe, 1/yr (Kotila and Iachello 2012)
gA = 1.27              # axial coupling, unquenched
T_KZ = 3.8e26          # KamLAND-Zen 90 % CL lower limit, yr
me_eV = C.m_e * C.c**2 / C.e
for M in (4.8, 1.1):
    mbb = me_eV / np.sqrt(G0v_Xe * gA**4 * M**2 * T_KZ)
    print(f"  |M| = {M}: m_bb < {1e3 * mbb:.0f} meV")
mbb_hi = me_eV / np.sqrt(G0v_Xe * gA**4 * 1.1**2 * T_KZ)
mbb_lo = me_eV / np.sqrt(G0v_Xe * gA**4 * 4.8**2 * T_KZ)
assert abs(1e3 * mbb_lo - 28) < 1.5 and abs(1e3 * mbb_hi - 122) < 3
# Half-life needed to reach the bottom of the IO band with the least favourable matrix element
T_needed = me_eV**2 / (G0v_Xe * gA**4 * 1.1**2 * lo_an**2)
print(f"To reach m_bb = {1e3 * lo_an:.0f} meV in 136Xe with |M| = 1.1 needs T > {T_needed:.1e} yr")

# %% [markdown]
# ## 3. Dark energy in the CPL parametrisation

# %%
w0, wa = -0.752, -0.86       # DESI DR2 + CMB + DESY5 (DESI Collaboration 2025)
Om = 0.31                    # matter density parameter used for illustration


def rho_de(a, w0, wa):
    """rho_DE(a)/rho_DE(1) for w(a) = w0 + wa (1 - a)."""
    return a ** (-3 * (1 + w0 + wa)) * np.exp(-3 * wa * (1 - a))


# Numerical check: d ln rho / d ln a = -3 (1 + w)
sol = solve_ivp(lambda lna, y: [-3 * (1 + w0 + wa * (1 - np.exp(lna)))], [0, np.log(0.2)], [0.0],
                rtol=1e-11, atol=1e-12, dense_output=True)
a_chk = np.array([0.9, 0.6, 0.3, 0.2])
num = np.exp(sol.sol(np.log(a_chk))[0])
assert np.max(abs(num / rho_de(a_chk, w0, wa) - 1)) < 1e-8
print("CPL dark-energy density: closed form = integrated continuity equation")

a_cross = 1 - (-1 - w0) / wa
z_cross = 1 / a_cross - 1
print(f"Phantom crossing (w = -1) at a = {a_cross:.3f}, z = {z_cross:.2f}")
z = np.linspace(0, 3, 300)
a = 1 / (1 + z)
H_cpl = np.sqrt(Om * (1 + z) ** 3 + (1 - Om) * rho_de(a, w0, wa))
H_lcdm = np.sqrt(Om * (1 + z) ** 3 + (1 - Om))
ratio = H_cpl / H_lcdm
print(f"Largest |H_CPL/H_LCDM - 1| for z < 3 at fixed Omega_m: {100 * np.max(abs(ratio - 1)):.1f} %")

# %% [markdown]
# ## 4. Energy scales: inflation, vacuum energy, axions

# %%
Mpl_red = np.sqrt(C.hbar * C.c / (8 * np.pi * C.G)) * C.c**2 / C.e / GeV   # reduced Planck mass, GeV
As = 2.1e-9                                                               # scalar amplitude
print(f"Reduced Planck mass {Mpl_red:.4e} GeV")
assert abs(Mpl_red - 2.435e18) / 2.435e18 < 1e-3


def V14(r):
    return (1.5 * np.pi**2 * As * r) ** 0.25 * Mpl_red


print(f"V^(1/4) for r = 0.036: {V14(0.036):.2e} GeV; for r = 0.001: {V14(0.001):.2e} GeV")
assert abs(V14(0.036) / 1.41e16 - 1) < 0.02

# Vacuum energy density from Omega_Lambda and H0
H0 = 67.4 * 1e3 / (C.parsec * 1e6)            # s^-1
rho_c = 3 * H0**2 / (8 * np.pi * C.G)        # kg/m^3
OL = 0.685
rho_L_J = OL * rho_c * C.c**2                 # J/m^3
# energy density in natural units: (E^4) = rho * (hbar c)^3
rho_L_eV4 = rho_L_J / C.e * hbar_c_eV_m**3    # eV^4
print(f"rho_crit = {rho_c:.3e} kg/m^3; rho_Lambda = {rho_L_J:.2e} J/m^3 = ({rho_L_eV4 ** 0.25 * 1e3:.2f} meV)^4")
assert abs(rho_L_eV4**0.25 * 1e3 - 2.24) < 0.03
ratio_pl = (Mpl_red * GeV) ** 4 / rho_L_eV4
print(f"(reduced Planck mass)^4 / rho_Lambda = 10^{np.log10(ratio_pl):.1f}")

# Axion mass to frequency
f_per_ueV = 1e-6 * C.e / C.h
print(f"Axion: 1 micro-eV <-> {f_per_ueV / 1e6:.1f} MHz")
assert abs(f_per_ueV / 1e6 - 241.8) < 0.1

# %% [markdown]
# ## 5. The thorium-229 isomer

# %%
nu_Th = 2_020_407_384_335e3    # Hz (Zhang et al. 2024)
E_Th = C.h * nu_Th / C.e
lam_Th = C.c / nu_Th
print(f"229Th isomer: E = {E_Th:.5f} eV, lambda = {lam_Th * 1e9:.3f} nm, Q at 30 kHz linewidth = {nu_Th / 3e4:.1e}")
assert abs(E_Th - 8.3557) < 1e-3 and abs(lam_Th * 1e9 - 148.382) < 1e-2

# %% [markdown]
# ## 6. Figure

# %%
fig, ax = plt.subplots(2, 2, figsize=(11, 9))
ax[0, 0].plot(Evis, spec_0 / norm, color="0.6", label="no oscillation")
ax[0, 0].plot(Evis, spec_NO / norm, "tab:blue", label="normal ordering")
ax[0, 0].plot(Evis, spec_IO / norm, "tab:red", ls="--", label="inverted ordering")
ax[0, 0].set_xlim(1, 8)
ax[0, 0].set_xlabel("visible energy (MeV)")
ax[0, 0].set_ylabel("events per MeV (arbitrary)")
ax[0, 0].set_title("(a) reactor spectrum at 52.5 km, 3 %/$\\sqrt{E}$")
ax[0, 0].legend(fontsize=8)

for o, col in (("NO", "tab:blue"), ("IO", "tab:red")):
    ax[0, 1].fill_between(mlight, band[o][:, 0] + 1e-5, band[o][:, 1], color=col, alpha=0.4, label=o)
ax[0, 1].axhspan(1e3 * 0, 1, alpha=0)  # keep log scaling sane
ax[0, 1].axhspan(mbb_lo, mbb_hi, color="0.5", alpha=0.3, label="KamLAND-Zen limit range")
ax[0, 1].set_xscale("log")
ax[0, 1].set_yscale("log")
ax[0, 1].set_ylim(1e-4, 1)
ax[0, 1].set_xlabel("lightest neutrino mass (eV)")
ax[0, 1].set_ylabel("$m_{\\beta\\beta}$ (eV)")
ax[0, 1].set_title("(b) effective Majorana mass")
ax[0, 1].legend(fontsize=8, loc="upper left")

ax[1, 0].plot(z, w0 + wa * (1 - a), "k-", label="w(z), DESI+CMB+DESY5 best fit")
ax[1, 0].axhline(-1, color="0.5", ls=":")
ax[1, 0].set_xlabel("redshift z")
ax[1, 0].set_ylabel("w")
ax2 = ax[1, 0].twinx()
ax2.plot(z, ratio, "tab:green", label="H/H$_{\\Lambda CDM}$")
ax2.set_ylabel("H(z)/H$_{\\Lambda CDM}$(z)", color="tab:green")
ax[1, 0].set_title("(c) CPL dark energy; H ratio at fixed H$_0$, $\\Omega_m$")
ax[1, 0].legend(fontsize=8, loc="upper right")

rr = np.logspace(-4, -1, 100)
ax[1, 1].loglog(rr, V14(rr), "k-")
ax[1, 1].axvline(0.036, color="tab:red", ls="--", label="BICEP/Keck + Planck: r < 0.036")
ax[1, 1].axvline(0.001, color="tab:blue", ls=":", label="next-generation target r ~ 0.001")
ax[1, 1].set_xlabel("tensor-to-scalar ratio r")
ax[1, 1].set_ylabel("V$^{1/4}$ (GeV)")
ax[1, 1].set_title("(d) energy scale of inflation")
ax[1, 1].legend(fontsize=8)
fig.tight_layout()
fig.savefig(FIG / "neutrinos_cosmology.png", dpi=150, bbox_inches="tight")
print("Saved figures/neutrinos_cosmology.png")
