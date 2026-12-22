"""Module 21, script 02: Compton scattering, the Klein-Nishina formula and gamma rays in rock.

What the script does
--------------------
1. Computes the Compton amplitude (README eq. 5.1) with explicit Dirac matrices, spinors and
   polarisation vectors, sums over the 16 spin/polarisation configurations and compares with
   the trace result (README eq. 5.3) and, in the electron rest frame, with the Klein-Nishina
   formula (README eq. 5.6).  Replacing a polarisation vector by the photon momentum must give
   zero: the Ward identity (README eq. 6.1).
2. Integrates Klein-Nishina over angle and compares with the closed-form total cross section
   (README eq. 5.7); checks the Thomson limit 8 pi r_e^2/3 and the high-energy form.
3. Gamma rays in rock.  For water, quartz, calcite, dolomite, anhydrite, halite and barite:
   electrons per gram, the Compton mass attenuation coefficient at 662 keV (Cs-137) and
   1.25 MeV (Co-60), the electron-density index and the "apparent" bulk density read by a
   gamma-gamma density tool, and the photoelectric index Pe (README section 15.1).
   Water is checked against the NIST XCOM incoherent-scattering coefficients.
4. Attenuation coefficient of calcite and quartz from 20 keV to 20 MeV split into
   photoelectric, Compton and pair-production parts, showing the three regimes.

Approximations in part 4, stated plainly: Compton scattering uses free electrons at rest
(binding matters below ~100 keV); the photoelectric cross section is the empirical fit used in
log analysis, tau = 12.1 E[keV]^-3.15 Z^4.6 barn/atom (Bertozzi, Ellis and Wahl, Geophysics
46, 1439 (1981)), good to tens of per cent between ~40 and ~150 keV and an extrapolation
elsewhere; pair production is the unscreened Born (Bethe-Heitler) cross section in the nuclear
field in Maximon's series form, which neglects screening (a few per cent at 20 MeV in light
elements) and the Coulomb correction; pair production on atomic electrons is included by the
common replacement Z^2 -> Z(Z+1) above its 2.04 MeV threshold.  The resulting total for water
is compared with the NIST (Hubbell-Seltzer) table from 0.3 to 20 MeV and agrees to 1.5%.

Units: photon energies in MeV, cross sections in barn (1e-24 cm^2), mass attenuation
coefficients in cm^2/g, densities in g/cm^3.

Expect: all assertions pass; figures figures/klein_nishina.png and figures/rock_attenuation.png.

Run from the repository root:
  .venv/bin/python modules/21-qed/code/02_klein_nishina_and_rock_attenuation.py
"""
# %%
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import constants as sc
from scipy.integrate import quad
from scipy.special import zeta

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)
rng = np.random.default_rng(5)

ALPHA = sc.fine_structure  # fine-structure constant
E2 = 4 * np.pi * ALPHA  # e^2, Heaviside-Lorentz natural units
ME = sc.physical_constants["electron mass energy equivalent in MeV"][0]  # electron mass, MeV
R_E = sc.physical_constants["classical electron radius"][0] * 1e2  # classical electron radius, cm
BARN = 1e-24  # cm^2
SIGMA_T = 8 * np.pi * R_E**2 / 3 / BARN  # Thomson cross section, barn
N_A = sc.N_A  # Avogadro constant, 1/mol
print(f"r_e = {R_E:.6e} cm, Thomson cross section = {SIGMA_T:.5f} b")
assert abs(SIGMA_T - 0.66525) < 1e-4

# %% [markdown]
# ## 1. Compton amplitude with explicit matrices

# %%
ETA = np.diag([1.0, -1.0, -1.0, -1.0])
I2, Z2 = np.eye(2, dtype=complex), np.zeros((2, 2), dtype=complex)
SIG = [
    np.array([[0, 1], [1, 0]], dtype=complex),
    np.array([[0, -1j], [1j, 0]], dtype=complex),
    np.array([[1, 0], [0, -1]], dtype=complex),
]
G = [np.block([[I2, Z2], [Z2, -I2]])] + [np.block([[Z2, s], [-s, Z2]]) for s in SIG]
ONE = np.eye(4, dtype=complex)
CHI = [np.array([1, 0], dtype=complex), np.array([0, 1], dtype=complex)]


def slash(a):
    al = ETA @ a
    return sum(al[mu] * G[mu] for mu in range(4))


def dot(a, b):
    return a @ ETA @ b


def u_spinor(p, m, chi):
    E, pv = p[0], p[1:]
    sp = sum(pv[i] * SIG[i] for i in range(3))
    return np.sqrt(E + m) * np.concatenate([chi, sp @ chi / (E + m)])


def compton_kinematics(omega, costh, m=1.0):
    """Electron at rest; photon along z, scattered into the x-z plane.  Units of m."""
    sinth = np.sqrt(1 - costh**2)
    omega_p = omega / (1 + omega / m * (1 - costh))  # Compton formula, eq. 5.5
    p = np.array([m, 0, 0, 0.0])
    k = omega * np.array([1, 0, 0, 1.0])
    kp = omega_p * np.array([1, sinth, 0, costh])
    pp = p + k - kp
    # transverse linear polarisations
    eps_in = [np.array([0, 1, 0, 0.0]), np.array([0, 0, 1, 0.0])]
    eps_out = [np.array([0, costh, 0, -sinth]), np.array([0, 0, 1, 0.0])]
    return p, k, pp, kp, eps_in, eps_out, omega_p


def compton_amplitude(p, k, pp, kp, eps, eps_p, chi, chi_p, m=1.0):
    """M (up to an overall phase) for given polarisation vectors and two-spinors, eq. 5.1."""
    s_prop = (slash(p + k) + m * ONE) / (dot(p + k, p + k) - m * m)
    u_prop = (slash(p - kp) + m * ONE) / (dot(p - kp, p - kp) - m * m)
    mat = slash(eps_p.conj()) @ s_prop @ slash(eps) + slash(eps) @ u_prop @ slash(eps_p.conj())
    ub = u_spinor(pp, m, chi_p).conj() @ G[0]
    return E2 * (ub @ mat @ u_spinor(p, m, chi))


def msq_bruteforce(omega, costh):
    p, k, pp, kp, eps_in, eps_out, _ = compton_kinematics(omega, costh)
    tot = 0.0
    for e1 in eps_in:
        for e2 in eps_out:
            for c1 in CHI:
                for c2 in CHI:
                    tot += abs(compton_amplitude(p, k, pp, kp, e1, e2, c1, c2)) ** 2
    return tot / 4


def msq_trace(omega, costh, m=1.0):
    """Eq. 5.3 in invariant form."""
    p, k, pp, kp, *_ = compton_kinematics(omega, costh, m)
    pk, pkp = dot(p, k), dot(p, kp)
    return 2 * E2**2 * (pkp / pk + pk / pkp + 2 * m**2 * (1 / pk - 1 / pkp) + m**4 * (1 / pk - 1 / pkp) ** 2)


def kn_dsigma_domega(x, costh):
    """Klein-Nishina dsigma/dOmega in units of r_e^2; x = omega/m.  Eq. 5.6."""
    ratio = 1 / (1 + x * (1 - costh))  # omega'/omega
    return 0.5 * ratio**2 * (ratio + 1 / ratio - (1 - costh**2))


print("\nCompton (1/4) sum |M|^2: explicit matrices vs trace formula vs Klein-Nishina bracket")
worst = 0.0
for x in (0.01, 0.3, 1.295, 5.0, 40.0):  # omega/m; 1.295 is the Cs-137 line
    for costh in (-0.9, -0.2, 0.5, 0.95):
        bf, tr = msq_bruteforce(x, costh), msq_trace(x, costh)
        ratio = 1 / (1 + x * (1 - costh))
        kn = 2 * E2**2 * (ratio + 1 / ratio - (1 - costh**2))
        worst = max(worst, abs(bf / tr - 1), abs(kn / tr - 1))
    print(f"   omega/m = {x:6.3f}: last angle brute {bf:.8e}  trace {tr:.8e}  KN {kn:.8e}")
print(f"   worst relative difference: {worst:.1e}")
assert worst < 1e-10

# Ward identity: eps(k) -> k and eps'(k') -> k' give zero for every spin configuration
p, k, pp, kp, eps_in, eps_out, _ = compton_kinematics(1.295, 0.3)
ward = 0.0
norm = 0.0
for c1 in CHI:
    for c2 in CHI:
        for e2 in eps_out:
            ward = max(ward, abs(compton_amplitude(p, k, pp, kp, k, e2, c1, c2)))
            norm = max(norm, abs(compton_amplitude(p, k, pp, kp, eps_in[0], e2, c1, c2)))
        for e1 in eps_in:
            ward = max(ward, abs(compton_amplitude(p, k, pp, kp, e1, kp, c1, c2)))
print(f"Ward identity: max |k_mu M^mu| = {ward:.1e}  (typical |M| = {norm:.2e})")
assert ward < 1e-12 * max(norm, 1)

# each diagram separately is NOT gauge invariant: show the s-channel piece alone
s_only = (slash(eps_out[0]) @ (slash(p + k) + ONE) @ slash(k)) / (dot(p + k, p + k) - 1)
piece = abs(E2 * (u_spinor(pp, 1.0, CHI[0]).conj() @ G[0] @ s_only @ u_spinor(p, 1.0, CHI[0])))
print(f"   s-channel diagram alone with eps -> k: {piece:.3e}  (non-zero; only the sum vanishes)")
assert piece > 1e-3

# %% [markdown]
# ## 2. Total Klein-Nishina cross section


# %%
def kn_total(x):
    """Total Klein-Nishina cross section in units of r_e^2 (eq. 5.7)."""
    x = np.asarray(x, dtype=float)
    L = np.log1p(2 * x)
    return 2 * np.pi * ((1 + x) / x**2 * (2 * (1 + x) / (1 + 2 * x) - L / x) + L / (2 * x) - (1 + 3 * x) / (1 + 2 * x) ** 2)


def kn_total_numeric(x):
    return quad(lambda c: 2 * np.pi * kn_dsigma_domega(x, c), -1, 1, epsabs=1e-13, epsrel=1e-13)[0]


def kn_total_barn(E_MeV):
    """Total Compton cross section per free electron, barn."""
    x = np.asarray(E_MeV, dtype=float) / ME
    small = x < 1e-3  # the closed form loses precision; use the series 8pi/3 (1 - 2x + 5.2 x^2)
    xs = np.where(small, 1.0, x)
    val = np.where(small, 8 * np.pi / 3 * (1 - 2 * x + 5.2 * x**2), kn_total(xs))
    return val * R_E**2 / BARN


print("\nomega/m     sigma_KN/sigma_T (closed form)   (numerical integral)")
for x in (0.01, 0.1, 0.5, 1.295, 2.446, 10.0, 100.0):
    a, b = kn_total(x) / (8 * np.pi / 3), kn_total_numeric(x) / (8 * np.pi / 3)
    print(f"  {x:8.3f}        {a:.8f}                    {b:.8f}")
    assert abs(a / b - 1) < 1e-8
# limits
assert abs(kn_total(1e-3) / (8 * np.pi / 3) - (1 - 2e-3 + 5.2e-6)) < 1e-7  # Thomson, first corrections
xh = 1e4
high = np.pi / xh * (np.log(2 * xh) + 0.5)
print(f"high-energy form pi r_e^2 (ln 2x + 1/2)/x at x = 1e4: ratio to exact = {high/kn_total(xh):.5f}")
assert abs(high / kn_total(xh) - 1) < 2e-3

E_CS, E_CO = 0.6617, 1.25  # Cs-137 line and mean Co-60 line, MeV
print(f"sigma_KN(662 keV) = {kn_total_barn(E_CS):.4f} b/electron, sigma_KN(1.25 MeV) = {kn_total_barn(E_CO):.4f} b/electron")
# mean fraction of the photon energy given to the electron at 662 keV
x_cs = E_CS / ME
num = quad(lambda c: 2 * np.pi * kn_dsigma_domega(x_cs, c) * (1 - 1 / (1 + x_cs * (1 - c))), -1, 1)[0]
print(f"mean fractional energy loss per Compton scattering at 662 keV: {num/kn_total(x_cs):.3f}")

# %% [markdown]
# ## 3. Rocks: electron density, Compton attenuation, density-log response, Pe

# %%
ELEMENTS = {  # symbol: (Z, standard atomic weight in g/mol)
    "H": (1, 1.008),
    "C": (6, 12.011),
    "O": (8, 15.999),
    "Na": (11, 22.990),
    "Mg": (12, 24.305),
    "Si": (14, 28.085),
    "S": (16, 32.06),
    "Cl": (17, 35.45),
    "Ca": (20, 40.078),
    "Ba": (56, 137.327),
}
MINERALS = {  # name: (formula as {element: count}, grain density in g/cm^3)
    "water": ({"H": 2, "O": 1}, 1.000),
    "quartz": ({"Si": 1, "O": 2}, 2.654),
    "calcite": ({"Ca": 1, "C": 1, "O": 3}, 2.710),
    "dolomite": ({"Ca": 1, "Mg": 1, "C": 2, "O": 6}, 2.870),
    "anhydrite": ({"Ca": 1, "S": 1, "O": 4}, 2.960),
    "halite": ({"Na": 1, "Cl": 1}, 2.165),
    "barite": ({"Ba": 1, "S": 1, "O": 4}, 4.480),
}
PE_HANDBOOK = {  # photoelectric index quoted in log-interpretation charts, barn/electron
    "water": 0.358,
    "quartz": 1.81,
    "calcite": 5.08,
    "dolomite": 3.14,
    "anhydrite": 5.05,
    "halite": 4.65,
    "barite": 267.0,
}


def composition(formula):
    """Return (electrons per molecule, molar mass in g/mol)."""
    zsum = sum(n * ELEMENTS[el][0] for el, n in formula.items())
    msum = sum(n * ELEMENTS[el][1] for el, n in formula.items())
    return zsum, msum


def pe_index(formula):
    """Pe = electron-weighted mean of (Z/10)^3.6, barn/electron (eq. 15.3)."""
    zsum = sum(n * ELEMENTS[el][0] for el, n in formula.items())
    return sum(n * ELEMENTS[el][0] * (ELEMENTS[el][0] / 10) ** 3.6 for el, n in formula.items()) / zsum


print("\nmineral     2Z/A    n_e/g [1e23]  mu_C/rho(662keV)  mu_C/rho(1.25MeV)  rho_e   rho_log   Pe(calc)  Pe(chart)")
props = {}
for name, (formula, rho) in MINERALS.items():
    zsum, msum = composition(formula)
    two_z_over_a = 2 * zsum / msum
    ne_per_g = N_A * zsum / msum  # electrons per gram
    mu_cs = ne_per_g * kn_total_barn(E_CS) * BARN  # cm^2/g
    mu_co = ne_per_g * kn_total_barn(E_CO) * BARN  # cm^2/g
    rho_e = rho * two_z_over_a  # electron-density index, g/cm^3
    rho_log = 1.0704 * rho_e - 0.1883  # tool calibration: exact for water-filled limestone
    pe = pe_index(formula)
    props[name] = dict(ne=ne_per_g, mu_cs=mu_cs, mu_co=mu_co, rho=rho, rho_e=rho_e, rho_log=rho_log, pe=pe)
    print(
        f"{name:10s} {two_z_over_a:6.4f}   {ne_per_g/1e23:6.4f}       {mu_cs:.5f}          {mu_co:.5f}        "
        f"{rho_e:5.3f}   {rho_log:5.3f}    {pe:7.3f}   {PE_HANDBOOK[name]:7.3f}"
    )
    assert abs(pe / PE_HANDBOOK[name] - 1) < 0.02, name

# NIST (Hubbell and Seltzer) total mass attenuation coefficient of liquid water, cm^2/g.
# Between 0.3 and 1.5 MeV it is >99% Compton scattering, so free-electron Klein-Nishina
# should reproduce it to better than a per cent (the remainder is coherent scattering,
# binding and photoabsorption).
NIST_WATER_TOTAL = {0.3: 0.1186, 0.5: 0.09687, 0.6: 0.08956, 0.8: 0.07865, 1.0: 0.07072, 1.25: 0.06323, 1.5: 0.05754}
print("\nwater: free-electron Klein-Nishina vs NIST total mass attenuation coefficient")
for E, ref in NIST_WATER_TOTAL.items():
    val = props["water"]["ne"] * kn_total_barn(E) * BARN
    print(f"   E = {E:4.2f} MeV: KN {val:.5f} cm^2/g, NIST {ref:.5f} cm^2/g, ratio {val/ref:.4f}")
    assert abs(val / ref - 1) < 0.01
# density-log calibration reproduces the true density of calcite and water by construction
assert abs(props["calcite"]["rho_log"] - 2.710) < 0.005 and abs(props["water"]["rho_log"] - 1.000) < 0.005

# a 20%-porosity, water-filled quartz sandstone
phi = 0.20  # porosity, dimensionless
rho_b = (1 - phi) * props["quartz"]["rho"] + phi * props["water"]["rho"]  # bulk density, g/cm^3
mu_lin = ((1 - phi) * props["quartz"]["rho"] * props["quartz"]["mu_cs"] + phi * props["water"]["mu_cs"])  # 1/cm
print(f"\n20% porosity water-filled sandstone: rho_b = {rho_b:.3f} g/cm^3, mu(662 keV) = {mu_lin:.4f} /cm, mean free path = {1/mu_lin:.2f} cm")
rho_e_mix = (1 - phi) * props["quartz"]["rho_e"] + phi * props["water"]["rho_e"]
print(f"   electron-density index {rho_e_mix:.4f}, log density {1.0704*rho_e_mix-0.1883:.4f} g/cm^3 (true {rho_b:.4f})")

# %% [markdown]
# ## 4. Three regimes: photoelectric, Compton, pair production


# %%
def sigma_pe_barn(Z, E_MeV):
    """Empirical photoelectric cross section per atom, barn (Bertozzi, Ellis, Wahl 1981)."""
    return 12.1 * (np.asarray(E_MeV) * 1e3) ** (-3.15) * Z**4.6


def sigma_pair_barn(Z, E_MeV):
    """Unscreened Born pair-production cross section in the nuclear field, barn/atom.

    Maximon's two series (threshold expansion for k < 4, high-energy expansion for k >= 4),
    k = photon energy / electron mass.  The leading high-energy term is eq. 7.5.
    """
    k = np.atleast_1d(np.asarray(E_MeV, dtype=float)) / ME
    out = np.zeros_like(k)
    lo = (k > 2) & (k < 4)
    hi = k >= 4
    kl = k[lo]
    eps = (2 * kl - 4) / (2 + kl + 2 * np.sqrt(2 * kl))
    out[lo] = 2 * np.pi / 3 * ((kl - 2) / kl) ** 3 * (1 + eps / 2 + 23 * eps**2 / 40 + 11 * eps**3 / 60 + 29 * eps**4 / 960)
    kh = k[hi]
    L = np.log(2 * kh)
    out[hi] = (
        28 / 9 * L
        - 218 / 27
        + (2 / kh) ** 2 * (6 * L - 3.5 + 2 / 3 * L**3 - L**2 - np.pi**2 / 3 * L + 2 * zeta(3) + np.pi**2 / 6)
        - (2 / kh) ** 4 * (3 / 16 * L + 1 / 8)
        - (2 / kh) ** 6 * (29 / 2304 * L - 77 / 13824)
    )
    return ALPHA * Z**2 * R_E**2 / BARN * out


# the two series must join smoothly at k = 4
j_lo = sigma_pair_barn(1, 3.9999 * ME)[0]
j_hi = sigma_pair_barn(1, 4.0001 * ME)[0]
print(f"\npair-production series at k = 4: {j_lo:.6e} b (threshold series) vs {j_hi:.6e} b (high-energy series)")
assert abs(j_lo / j_hi - 1) < 1e-3
# leading-log behaviour at high energy
k_big = 2000.0
lead = ALPHA * R_E**2 / BARN * (28 / 9 * np.log(2 * k_big) - 218 / 27)
assert abs(sigma_pair_barn(1, k_big * ME)[0] / lead - 1) < 1e-3


def attenuation_parts(formula, E_MeV):
    """Mass attenuation coefficients (photoelectric, Compton, pair) in cm^2/g."""
    zsum, msum = composition(formula)
    E = np.asarray(E_MeV, dtype=float)
    pe = sum(n * sigma_pe_barn(ELEMENTS[el][0], E) for el, n in formula.items()) * BARN * N_A / msum
    co = zsum * kn_total_barn(E) * BARN * N_A / msum
    # pair production in the nuclear field (Z^2) plus, above its threshold 4 m_e, the electron
    # field ("triplet production"), approximated by the common replacement Z^2 -> Z(Z+1)
    trip = np.where(E >= 4 * ME, 1.0, 0.0)
    pp_ = sum(n * sigma_pair_barn(ELEMENTS[el][0], E) * (1 + trip / ELEMENTS[el][0]) for el, n in formula.items()) * BARN * N_A / msum
    return pe, co, pp_


# how good is the three-term model?  compare water with NIST at energies where pair production matters
NIST_WATER_HIGH = {2.0: 0.04942, 3.0: 0.03969, 5.0: 0.03031, 10.0: 0.02219, 20.0: 0.01813}  # cm^2/g
print("\nwater, model (photo + KN + unscreened pair, Z(Z+1)) vs NIST total:")
for E, ref in NIST_WATER_HIGH.items():
    pe, co, pp_ = attenuation_parts(MINERALS["water"][0], np.array([E]))
    tot = float(pe[0] + co[0] + pp_[0])
    print(f"   E = {E:4.1f} MeV: model {tot:.5f}, NIST {ref:.5f}, ratio {tot/ref:.4f}  (pair fraction {float(pp_[0])/tot:.3f})")
    # neglected screening and the crude triplet term each push the model up by ~1%
    assert abs(tot / ref - 1) < 0.02

E_grid = np.geomspace(0.02, 20, 400)  # MeV
print("\nregime boundaries (photoelectric = Compton, Compton = pair):")
crossings = {}
for name in ("quartz", "calcite", "barite"):
    pe, co, pp_ = attenuation_parts(MINERALS[name][0], E_grid)
    i1 = np.argmin(np.abs(np.log(pe / co)))
    ratio = np.where(pp_ > 0, pp_ / co, 1e-30)
    i2 = np.argmin(np.abs(np.log(ratio)))
    crossings[name] = (E_grid[i1], E_grid[i2])
    more = "" if E_grid[i2] < 19.9 else " (beyond the 20 MeV grid)"
    print(f"   {name:8s}: photoelectric = Compton at ~{E_grid[i1]*1e3:5.0f} keV; pair = Compton at ~{E_grid[i2]:4.1f} MeV{more}")
# Compton dominance at the logging source energies in common rock-forming minerals
for name in ("quartz", "calcite", "dolomite"):
    pe, co, pp_ = attenuation_parts(MINERALS[name][0], np.array([E_CS, E_CO]))
    assert np.all(co / (pe + co + pp_) > 0.99), name
print("   Compton fraction of the attenuation at 662 keV exceeds 99% in quartz, calcite and dolomite")

# %% [markdown]
# ## Figures

# %%
fig, axes = plt.subplots(1, 3, figsize=(16, 4.6))
ax = axes[0]
theta = np.linspace(0, np.pi, 361)
for E, col in ((0.01, "C0"), (0.1, "C2"), (0.6617, "C3"), (2.615, "C1"), (10.0, "C4")):
    ax.plot(np.degrees(theta), kn_dsigma_domega(E / ME, np.cos(theta)) * R_E**2 / BARN * 1e3, color=col, label=f"{E*1e3:.0f} keV" if E < 1 else f"{E:g} MeV")
ax.set_xlabel(r"scattering angle $\theta$  [deg]")
ax.set_ylabel(r"$d\sigma/d\Omega$  [mb/sr per electron]")
ax.set_title("Klein-Nishina angular distribution")
ax.legend(title="photon energy")

ax = axes[1]
Eg = np.geomspace(1e-3, 1e3, 400)
ax.loglog(Eg, kn_total_barn(Eg), "C3-", label="Klein-Nishina")
ax.axhline(SIGMA_T, color="C0", ls=":", label=r"Thomson, $8\pi r_e^2/3$")
xg = Eg / ME
ax.loglog(Eg[xg > 5], np.pi * (np.log(2 * xg[xg > 5]) + 0.5) / xg[xg > 5] * R_E**2 / BARN, "k--", label=r"$\pi r_e^2(\ln 2x+\frac{1}{2})/x$")
for E, lab in ((0.6617, "Cs-137"), (1.25, "Co-60")):
    ax.plot(E, kn_total_barn(E), "ko")
    ax.annotate(lab, (E, kn_total_barn(E)), textcoords="offset points", xytext=(6, 6))
ax.set_xlabel("photon energy  [MeV]")
ax.set_ylabel(r"$\sigma$  [b per electron]")
ax.set_title("Total Compton cross section")
ax.legend()

ax = axes[2]
x_cs = E_CS / ME
frac = 1 / (1 + x_cs * (1 - np.cos(theta)))
ax.plot(np.degrees(theta), frac * E_CS * 1e3, "C3-", label="662 keV")
x_co = E_CO / ME
ax.plot(np.degrees(theta), E_CO * 1e3 / (1 + x_co * (1 - np.cos(theta))), "C1-", label="1.25 MeV")
ax.axhline(ME * 1e3 / 2, color="gray", ls=":", label=r"$m_e/2$ (backscatter limit)")
ax.set_xlabel(r"scattering angle $\theta$  [deg]")
ax.set_ylabel("scattered photon energy  [keV]")
ax.set_title("Compton kinematics")
ax.legend()
fig.tight_layout()
fig.savefig(FIG / "klein_nishina.png", dpi=150, bbox_inches="tight")

fig, axes = plt.subplots(1, 3, figsize=(16, 4.6))
for ax, name in zip(axes[:2], ("quartz", "calcite")):
    pe, co, pp_ = attenuation_parts(MINERALS[name][0], E_grid)
    ax.loglog(E_grid, pe, "C2-", label="photoelectric (empirical fit)")
    ax.loglog(E_grid, co, "C3-", label="Compton (Klein-Nishina)")
    ax.loglog(E_grid[pp_ > 0], pp_[pp_ > 0], "C0-", label="pair production (Born, unscreened)")
    ax.loglog(E_grid, pe + co + pp_, "k--", lw=1, label="sum")
    for E in (E_CS, E_CO):
        ax.axvline(E, color="gray", lw=0.8, ls=":")
    ax.set_ylim(1e-4, 1e1)
    ax.set_xlabel("photon energy  [MeV]")
    ax.set_ylabel(r"$\mu/\rho$  [cm$^2$/g]")
    ax.set_title(f"{name}: three regimes")
    ax.legend(fontsize=8)
ax = axes[2]
names = list(MINERALS)
ax.scatter([props[n]["rho"] for n in names], [props[n]["rho_log"] for n in names], c="C3", zorder=3)
for n in names:
    ax.annotate(n, (props[n]["rho"], props[n]["rho_log"]), textcoords="offset points", xytext=(5, -10), fontsize=8)
ax.plot([0.9, 4.6], [0.9, 4.6], "k:", lw=1, label="log density = true density")
ax.set_xlabel(r"true density  [g/cm$^3$]")
ax.set_ylabel(r"density read by a Compton tool  [g/cm$^3$]")
ax.set_title("Density logging measures electrons")
ax.legend()
fig.tight_layout()
fig.savefig(FIG / "rock_attenuation.png", dpi=150, bbox_inches="tight")
print(f"\nsaved {FIG / 'klein_nishina.png'} and {FIG / 'rock_attenuation.png'}")
print("all checks passed")
