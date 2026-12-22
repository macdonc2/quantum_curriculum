# %% [markdown]
# # Module 14, script 04: decoherence by scattering, and NMR relaxation in porous rock
#
# Two calculations with numbers. Part A: how fast photons and gas molecules destroy a
# spatial superposition (Joos and Zeh's estimates, recomputed). Part B: how the
# transverse relaxation of proton spins in a water-filled rock encodes pore size,
# and how a T2 distribution is recovered from a spin-echo train.

# %%
"""Scattering decoherence rates and NMR T2 distributions in porous rock.

Part A: scattering decoherence (README Section 6.2)
----------------------------------------------------
The localisation constant of README eq. (6.4),
    Lambda = n <v q^2 sigma_tr> / (3 hbar^2),
is evaluated by numerical integration over the thermal distribution of the scatterers
and compared with the closed forms
    photons (Rayleigh scattering by a dielectric sphere of radius a, eq. 6.5):
        Lambda = 8! * 8 zeta(9) c a^6 K^2 (k_B T / hbar c)^9 / (9 pi),  K = (eps-1)/(eps+2)
    gas molecules (geometric cross-section pi a^2, eq. 6.6):
        Lambda = (8 / 3 hbar^2) n a^2 sqrt(2 pi m) (k_B T)^(3/2).
It prints the table of Lambda for three grain sizes and four environments (the
table in README Section 6.2; where k a is not small the photon cross-section is
capped at pi a^2, and the result is checked against the geometric-limit closed
form and, to an order of magnitude, against Joos and Zeh's published table). It
evaluates the full decoherence rate F(dx) of eq. (6.3) for isotropic scattering,
which grows as Lambda dx^2 for dx much smaller than the thermal wavelength of
the scatterers and saturates at the collision rate for large dx. Finally it
evaluates the effective cross-section and "decoherence pressure" of the C70
interferometer of Hornberger et al. (PRL 90, 160401, 2003) from the van der
Waals coefficients tabulated in that paper (README Worked example 1).

Part B: NMR relaxation in pores (README Worked example 4 and Applications)
-------------------------------------------------------------------------
1. The lowest diffusion eigenmode of a spherical pore with a relaxing wall
   (Brownstein and Tarr 1979): xi cot(xi) = 1 - rho2 a / D, T2 = a^2 / (D xi^2).
   In the fast-diffusion limit this must reduce to 1/T2 = rho2 S/V = 3 rho2 / a,
   with first correction (1 - rho2 a / 5D); in the slow-diffusion limit to
   T2 = a^2 / (pi^2 D).
2. A synthetic CPMG echo train from a bimodal pore-size distribution with noise,
   inverted for the T2 distribution by non-negative least squares with Tikhonov
   regularisation chosen by the discrepancy principle. The total porosity, the
   bound-fluid fraction below the 33 ms sandstone cutoff and the log-mean T2 must
   be recovered within stated tolerances.

What to expect
--------------
All assertions pass. The figure figures/scattering_nmr.png has four panels.
"""
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import constants as C
from scipy.integrate import quad
from scipy.optimize import brentq, nnls
from scipy.special import gamma as gamma_fn
from scipy.special import zeta

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)

hbar, c, kB = C.hbar, C.c, C.k  # J s, m/s, J/K

# %% [markdown]
# ## A1. Localisation constant Lambda: numerical integral against closed form


# %%
def lambda_photon_closed(a, T, K=1.0):
    """README eq. (6.5). a: sphere radius (m); T: radiation temperature (K); K = (eps-1)/(eps+2). Returns m^-2 s^-1."""
    return 40320 * 8 * zeta(9) * c * a**6 * K**2 / (9 * np.pi) * (kB * T / (hbar * c)) ** 9


def lambda_photon_numeric(a, T, K=1.0):
    """Lambda = (1/3) int dk n(k) c k^2 sigma_tr(k), with the Planck density n(k) = k^2 / (pi^2 (e^x - 1))."""
    kT = kB * T / (hbar * c)  # thermal wavenumber, 1/m

    def integrand(x):  # x = k / kT, dimensionless
        k = x * kT
        n_k = k**2 / (np.pi**2 * np.expm1(x))  # photons per unit volume per unit wavenumber, m^-2
        sigma_tr = (8 * np.pi / 3) * k**4 * a**6 * K**2  # Rayleigh transport cross-section, m^2
        return n_k * c * k**2 * sigma_tr * kT / 3.0

    val, _ = quad(integrand, 1e-8, 80.0, epsabs=0, epsrel=1e-10)
    return val


def lambda_photon_capped(a, T, K=1.0):
    """Order-of-magnitude extension beyond the Rayleigh regime: the transport cross-section is
    capped at the geometric value pi a^2 once k a is no longer small. Returns m^-2 s^-1."""
    kT = kB * T / (hbar * c)

    def integrand(x):
        k = x * kT
        n_k = k**2 / (np.pi**2 * np.expm1(x))
        sigma_tr = min((8 * np.pi / 3) * k**4 * a**6 * K**2, np.pi * a**2)
        return n_k * c * k**2 * sigma_tr * kT / 3.0

    k_cross = (3.0 / (8 * K**2)) ** 0.25 / a / kT  # x at which the two forms of sigma_tr meet
    pts = [k_cross] if 1e-8 < k_cross < 80.0 else None
    val, _ = quad(integrand, 1e-8, 80.0, points=pts, epsabs=0, epsrel=1e-9, limit=200)
    return val


def lambda_gas_closed(a, n, m, T):
    """README eq. (6.6). a: radius (m); n: number density (m^-3); m: molecular mass (kg); T (K). Returns m^-2 s^-1."""
    return 8.0 / (3 * hbar**2) * n * a**2 * np.sqrt(2 * np.pi * m) * (kB * T) ** 1.5


def maxwell_speed_pdf(v, m, T):
    """Maxwell-Boltzmann speed density, s/m."""
    return 4 * np.pi * v**2 * (m / (2 * np.pi * kB * T)) ** 1.5 * np.exp(-m * v**2 / (2 * kB * T))


def lambda_gas_numeric(a, n, m, T):
    """Lambda = n pi a^2 m^2 <v^3> / (3 hbar^2) by quadrature over the Maxwell distribution."""
    v_th = np.sqrt(kB * T / m)
    val, _ = quad(lambda s: maxwell_speed_pdf(s * v_th, m, T) * v_th * (s * v_th) ** 3, 0, 12, epsrel=1e-11)
    return n * np.pi * a**2 * m**2 * val / (3 * hbar**2)


m_air = 28.96 * C.atomic_mass  # mean molecular mass of air, kg
T_room, T_cmb = 300.0, 2.725  # K
n_air = C.atm / (kB * T_room)  # number density of air at 1 atm and 300 K, m^-3
n_uhv = 1.0e12  # m^-3: 10^6 molecules per cm^3, Joos and Zeh's "laboratory vacuum" (4e-11 mbar at 300 K)

for a_test in (1e-5, 1e-8):
    for T in (T_cmb, T_room):
        assert np.isclose(lambda_photon_numeric(a_test, T), lambda_photon_closed(a_test, T), rtol=1e-8)
    assert np.isclose(lambda_gas_numeric(a_test, n_air, m_air, T_room), lambda_gas_closed(a_test, n_air, m_air, T_room), rtol=1e-8)
print("A1. Closed forms (6.5), (6.6) agree with numerical integration of eq. (6.4)")

# The Rayleigh formula needs k a << 1 for the photons that dominate the integral, k ~ 8 k_B T / hbar c.
k_dom = lambda T: 8 * kB * T / (hbar * c)  # wavenumber at the peak of the k^8 Planck integrand, 1/m
radii = {"dust grain, a = 10 um": 1e-5, "dust particle, a = 100 nm": 1e-7, "large molecule, a = 10 nm": 1e-8}  # radii, m
# The photon columns take K = (eps-1)/(eps+2) = 1 (eps -> infinity); a dielectric with K < 1 has Lambda smaller by K^2.
print("\n    Localisation constant Lambda in m^-2 s^-1 (multiply by 1e-4 for cm^-2 s^-1); photon columns for K = 1")
print(f"    {'':28s}{'CMB 2.725 K':>14s}{'300 K photons':>15s}{'UHV 1e12 m^-3':>15s}{'air 1 atm':>12s}")
table = {}
for name, a in radii.items():
    row = (
        lambda_photon_capped(a, T_cmb),
        lambda_photon_capped(a, T_room),
        lambda_gas_closed(a, n_uhv, m_air, T_room),
        lambda_gas_closed(a, n_air, m_air, T_room),
    )
    table[name] = row
    flag = "  (300 K photons: geometric regime, k a = %.0f)" % (k_dom(T_room) * a) if k_dom(T_room) * a > 1 else ""
    print(f"    {name:28s}{row[0]:14.1e}{row[1]:15.1e}{row[2]:15.1e}{row[3]:12.1e}{flag}")
    # where k a << 1 the capped integral must reduce to the Rayleigh closed form
    if k_dom(T_cmb) * a < 0.2:
        assert np.isclose(row[0], lambda_photon_closed(a, T_cmb), rtol=1e-3)
    if k_dom(T_room) * a < 0.2:
        assert np.isclose(row[1], lambda_photon_closed(a, T_room), rtol=1e-3)
# geometric limit for the 10 um grain at 300 K: Lambda -> 8 zeta(5) c a^2 (k_B T / hbar c)^5 / pi
geo = 8 * zeta(5) * c * (1e-5) ** 2 * (kB * T_room / (hbar * c)) ** 5 / np.pi
assert np.isclose(table["dust grain, a = 10 um"][1], geo, rtol=0.05)
# Joos and Zeh's table (cm^-2 s^-1) for a = 1e-3 cm: CMB 1e6, laboratory vacuum 1e23, air 1e36
jz_cgs = np.array([1e6, 1e23, 1e36])
ours_cgs = np.array(table["dust grain, a = 10 um"])[[0, 2, 3]] * 1e-4
assert np.all(np.abs(np.log10(ours_cgs / jz_cgs)) < 1.0)

lam_photon_300 = 2 * np.pi * hbar * c / (kB * T_room)  # thermal photon wavelength h c / k_B T, m
lam_photon_cmb = 2 * np.pi * hbar * c / (kB * T_cmb)
lam_air = 2 * np.pi * hbar / np.sqrt(2 * np.pi * m_air * kB * T_room)  # thermal de Broglie wavelength of air, m
print(f"\n    validity of Lambda dx^2: dx << {lam_photon_cmb*1e3:.1f} mm (CMB), {lam_photon_300*1e6:.0f} um (300 K photons), {lam_air*1e12:.0f} pm (air)")

# %% [markdown]
# ## A2. Worked numbers: decoherence times for a superposition of two positions

# %%
a_grain = 1e-5  # grain radius, m
rho_grain = 2200.0  # density of silica, kg/m^3
m_grain = 4 / 3 * np.pi * a_grain**3 * rho_grain  # kg
dx = 1e-6  # separation of the two positions, m (smaller than both photon wavelengths)
tau_cmb = 1.0 / (table["dust grain, a = 10 um"][0] * dx**2)
tau_300 = 1.0 / (table["dust grain, a = 10 um"][1] * dx**2)
v_mean_air = np.sqrt(8 * kB * T_room / (np.pi * m_air))  # mean speed of air molecules, m/s
rate_air_sat = n_air * np.pi * a_grain**2 * v_mean_air  # collision rate with air: saturated decoherence rate, 1/s
rate_uhv_sat = n_uhv * np.pi * a_grain**2 * v_mean_air
print(f"A2. 10 um grain (mass {m_grain:.1e} kg), superposition of positions 1 um apart:")
print(f"    CMB photons:   tau_D = {tau_cmb:.1e} s")
print(f"    300 K photons: tau_D = {tau_300:.1e} s")
print(f"    air, 1 atm:    tau_D = 1/(collision rate) = {1/rate_air_sat:.1e} s  (dx >> {lam_air*1e12:.0f} pm: every collision resolves the position)")
print(f"    UHV 1e12 m^-3: tau_D = {1/rate_uhv_sat:.1e} s")
assert 10 < tau_cmb < 1000 and 1e-14 < tau_300 < 1e-11

# %% [markdown]
# ## A3. From the quadratic regime to saturation
#
# For isotropic scattering with cross-section sigma, eq. (6.3) reduces to
# F(dx) = n sigma < v [1 - sinc^2(m v dx / hbar)] >, the average being over the Maxwell
# distribution of the gas.

# %%
m_gas, T_gas = m_air, T_room
v_th = np.sqrt(kB * T_gas / m_gas)  # thermal velocity scale, m/s
lam_bar = hbar / (m_gas * v_th)  # reduced thermal wavelength hbar / sqrt(m k_B T), m


def F_over_rate(dx):
    """Decoherence rate divided by the total collision rate n sigma <v> (dimensionless)."""

    def integrand(s):
        u = s * dx / lam_bar
        return maxwell_speed_pdf(s * v_th, m_gas, T_gas) * v_th * s * (1 - np.sinc(u / np.pi) ** 2)

    num, _ = quad(integrand, 0, 12, limit=400, epsrel=1e-9)
    mean_s = np.sqrt(8 / np.pi)  # <v>/v_th
    return num / mean_s


dx_grid = lam_bar * np.logspace(-2, 2, 81)  # separations, m
F_grid = np.array([F_over_rate(d) for d in dx_grid])
# small-dx limit: F = Lambda dx^2 with Lambda = n sigma m^2 <v^3> / (3 hbar^2)
small = (dx_grid / lam_bar) ** 2 * (8 * np.sqrt(2 / np.pi)) / 3 / np.sqrt(8 / np.pi)
assert np.allclose(F_grid[:10], small[:10], rtol=2e-3)
assert abs(F_grid[-1] - 1.0) < 2e-3  # saturation: one collision is enough
print(f"A3. Isotropic scattering: F -> Lambda dx^2 for dx << {lam_bar*1e12:.1f} pm and F -> collision rate for dx >> it; checked")

# %% [markdown]
# ## A4. Collisional decoherence of C70 in a Talbot-Lau interferometer
#
# Hornberger et al. (2003): gratings of period 991 nm separated by L = 0.22 m, C70 at
# 117 m/s for the methane data, visibility V = V0 exp(-p/p0) with
# p0 = k_B T / (2 L sigma_eff) (their eq. 5) and, for a van der Waals potential -C6/r^6,
#     sigma_eff = (C6/hbar)^(2/5) v_g^(3/5) / v_m * (8.4946 + 1.6989 v_m^2 / v_g^2)   (their eq. 6),
# with v_g the most probable speed of the gas and v_m the speed of the molecule. The C6
# coefficients are those of their Table I (meV nm^6).

# %%
L_grat = 0.22  # grating separation, m
v_m = 117.0  # C70 velocity, m/s
meV_nm6 = 1e-3 * C.e * 1e-54  # 1 meV nm^6 in J m^6
# gas: (C6 with C70 in meV nm^6 from Table I of the paper, molecular mass in u)
gases = {"CH4": (3.3, 16.04), "N2": (2.1, 28.01), "H2": (0.80, 2.016), "He": (0.31, 4.003), "Ne": (0.71, 20.18)}


def sigma_eff_vdw(C6, m_gas, T=T_room, v_mol=v_m):
    """Effective cross-section (m^2) of eq. (6) of Hornberger et al. C6 in J m^6, m_gas in kg, T in K, v_mol in m/s."""
    v_g = np.sqrt(2 * kB * T / m_gas)  # most probable speed of the gas, m/s
    # the coefficient 8.4946 is 4 pi Gamma(9/10) (3 pi / 2)^(2/5) / (5 sin(pi/5)); the second is one fifth of it
    return (C6 / hbar) ** 0.4 * v_g**0.6 / v_mol * (8.4946 + 1.6989 * v_mol**2 / v_g**2)


assert np.isclose(4 * np.pi * gamma_fn(0.9) * (1.5 * np.pi) ** 0.4 / (5 * np.sin(np.pi / 5)), 8.4946, atol=1e-4)
sig = {g: sigma_eff_vdw(c6 * meV_nm6, mu * C.atomic_mass) for g, (c6, mu) in gases.items()}  # m^2
# abscissae of Fig. 3 of the paper (nm^2), read from the figure to about 2 nm^2
fig3_nm2 = {"CH4": 98.0, "N2": 69.0, "H2": 103.0, "He": 57.0, "Ne": 50.0}
for g, val in fig3_nm2.items():
    assert abs(sig[g] * 1e18 - val) < 3.0, (g, sig[g] * 1e18)
sigma_eff = sig["CH4"]  # m^2
p0 = kB * T_room / (2 * L_grat * sigma_eff)  # decoherence pressure for methane, Pa
sigma_geo = np.pi * (0.5e-9 + 0.19e-9) ** 2  # geometric cross-section from hard-sphere radii of C70 and CH4, m^2
print("A4. C70 in a Talbot-Lau interferometer (Hornberger et al. 2003), eq. (6) with the C6 of their Table I:")
print("    " + ", ".join(f"{g}: {sig[g]*1e18:.0f} nm^2" for g in gases))
print(f"    methane: sigma_eff = {sigma_eff:.2e} m^2 ({sigma_eff/sigma_geo:.0f} x geometric), p0 = k_B T/(2 L sigma_eff) = {p0*1e-2:.2e} mbar")
print("    (the paper's full calculation and its measurement both give about 0.8e-6 mbar for methane)")
assert 0.7e-6 < p0 * 1e-2 < 1.2e-6  # within 25 % of the measured decoherence pressure, about 0.8e-6 mbar
assert sigma_eff / sigma_geo > 50  # far larger than the geometric cross-section
assert 991e-9 / lam_air > 1e4  # path separation >> gas wavelength: every collision gives full which-path information

# %% [markdown]
# ## B1. Relaxation of spins diffusing in a spherical pore with a relaxing wall

# %%
D_w = 2.3e-9  # self-diffusion coefficient of water at 25 C, m^2/s
rho2 = 10e-6  # transverse surface relaxivity, m/s (typical of sandstones: a few to a few tens of um/s)
T2_bulk = 2.5  # bulk transverse relaxation time of water, s
gamma_p = C.physical_constants["proton gyromag. ratio"][0]  # rad s^-1 T^-1
G_tool = 0.17  # static field gradient of a gradient-type logging tool, T/m (17 G/cm)
T_E = 1.2e-3  # echo spacing, s


def t2_surface_exact(a, rho=rho2, D=D_w):
    """Lowest Brownstein-Tarr mode of a sphere of radius a (m): returns the surface T2 in s."""
    kap = rho * a / D  # dimensionless wall-relaxation strength
    xi = brentq(lambda x: 1 - x / np.tan(x) - kap, 1e-9, np.pi - 1e-9)
    return a**2 / (D * xi**2)


print("B1. Spherical pore, rho2 = 10 um/s, D = 2.3e-9 m^2/s")
for a in (1e-7, 1e-6, 1e-5, 1e-4):
    kap = rho2 * a / D_w
    exact = t2_surface_exact(a)
    fast = a / (3 * rho2)
    corrected = fast / (1 - kap / 5)
    print(f"    a = {a*1e6:7.1f} um: rho a/D = {kap:.4f}, T2 exact = {exact*1e3:9.3f} ms, a/(3 rho) = {fast*1e3:9.3f} ms")
    if kap < 0.1:
        assert np.isclose(exact, corrected, rtol=2e-3)  # fast diffusion with first correction
assert np.isclose(t2_surface_exact(1e-3, rho=1.0), (1e-3) ** 2 / (np.pi**2 * D_w), rtol=0.01)  # slow-diffusion limit

rate_diff = D_w * (gamma_p * G_tool * T_E) ** 2 / 12  # diffusion-in-gradient relaxation rate, 1/s
print(f"    diffusion in the tool gradient: D (gamma G T_E)^2 / 12 = {rate_diff:.3f} 1/s")


def t2_total(a):
    """Observed T2 (s) of water in a spherical pore of radius a (m): bulk + surface + diffusion, README eq. (W4.1)."""
    return 1.0 / (1.0 / T2_bulk + 3 * rho2 / a + rate_diff)


for a in (1e-6, 1e-5):
    print(f"    a = {a*1e6:4.0f} um: T2 = {t2_total(a)*1e3:.1f} ms")
a_cut = 3 * rho2 / (1 / 0.033 - 1 / T2_bulk - rate_diff)
print(f"    the 33 ms cutoff corresponds to pore radius {a_cut*1e6:.2f} um")

# %% [markdown]
# ## B2. Echo train from a distribution of pore sizes, and its inversion

# %%
rng = np.random.default_rng(33)
log_a = np.linspace(np.log10(3e-8), np.log10(3e-4), 400)  # log10 of pore radius in m
a_axis = 10**log_a


def lognormal(log_x, centre, width):
    return np.exp(-0.5 * ((log_x - np.log10(centre)) / width) ** 2)


# porosity density per unit log10(a): small capillary-bound pores and large producible pores
phi_true = 0.08 * lognormal(log_a, 0.4e-6, 0.22) / (0.22 * np.sqrt(2 * np.pi)) + 0.14 * lognormal(log_a, 2.0e-5, 0.20) / (
    0.20 * np.sqrt(2 * np.pi)
)
d_log = log_a[1] - log_a[0]
porosity_true = phi_true.sum() * d_log  # total porosity (fraction of rock volume), about 0.22
T2_pores = t2_total(a_axis)  # s
bound_true = phi_true[T2_pores < 0.033].sum() * d_log  # bound-fluid porosity

n_echo = 1000  # number of echoes
t_echo = T_E * np.arange(1, n_echo + 1)  # echo times, s
signal_clean = (phi_true * d_log) @ np.exp(-t_echo[None, :] / T2_pores[:, None])
sigma_noise = 0.004  # noise per echo in porosity units (0.4 p.u.)
signal = signal_clean + sigma_noise * rng.normal(size=n_echo)

T2_bins = np.logspace(np.log10(3e-4), np.log10(3.0), 48)  # s
Kmat = np.exp(-t_echo[:, None] / T2_bins[None, :])  # forward operator: echo amplitude per unit porosity in each bin


def invert(alpha):
    """Tikhonov-regularised non-negative least squares: min |K f - d|^2 + alpha^2 |f|^2, f >= 0."""
    A = np.vstack([Kmat, alpha * np.eye(len(T2_bins))])
    b = np.concatenate([signal, np.zeros(len(T2_bins))])
    f, _ = nnls(A, b, maxiter=20000)
    misfit = np.sqrt(np.mean((Kmat @ f - signal) ** 2))
    return f, misfit


# discrepancy principle: the largest alpha whose rms misfit does not exceed the noise level by more than 2 %
alphas = np.logspace(1, -3, 33)
chosen = None
for al in alphas:
    f_rec, misfit = invert(al)
    if misfit <= 1.02 * sigma_noise:
        chosen = al
        break
assert chosen is not None
porosity_rec = f_rec.sum()
bound_rec = f_rec[T2_bins < 0.033].sum()
t2lm_true = np.exp(np.sum(phi_true * d_log * np.log(T2_pores)) / porosity_true)  # log-mean T2, s
t2lm_rec = np.exp(np.sum(f_rec * np.log(T2_bins)) / porosity_rec)
print("B2. T2 inversion of a 1000-echo train, noise 0.4 p.u.")
print(f"    regularisation alpha = {chosen:.3g}, rms misfit {misfit:.4f} (noise {sigma_noise})")
print(f"    total porosity: true {porosity_true:.4f}, recovered {porosity_rec:.4f}")
print(f"    bound fluid (T2 < 33 ms): true {bound_true:.4f}, recovered {bound_rec:.4f}")
print(f"    log-mean T2: true {t2lm_true*1e3:.1f} ms, recovered {t2lm_rec*1e3:.1f} ms")
assert abs(porosity_rec - porosity_true) < 0.005  # half a porosity unit
assert abs(bound_rec - bound_true) < 0.005
assert abs(np.log(t2lm_rec / t2lm_true)) < 0.15
# ill-posedness: condition number of the forward operator
sv = np.linalg.svd(Kmat, compute_uv=False)
n_above_noise = int(np.sum(sv / sv[0] > sigma_noise / np.linalg.norm(signal)))
print(f"    singular values of the kernel above the noise floor: {n_above_noise} of {len(sv)} (the inversion is ill-posed)")
assert n_above_noise < 12

# %% [markdown]
# ## Figure

# %%
fig, axes = plt.subplots(2, 2, figsize=(12.5, 8.5))

ax = axes[0, 0]
a_line = np.logspace(-8.5, -4.5, 50)  # radius, m
ax.loglog(a_line * 1e6, [lambda_photon_capped(x, T_cmb) for x in a_line], "C0", label="CMB photons, 2.725 K")
ax.loglog(a_line * 1e6, [lambda_photon_capped(x, T_room) for x in a_line], "C3", label="thermal photons, 300 K")
ax.loglog(a_line * 1e6, lambda_photon_closed(a_line, T_room), "C3:", lw=0.8, label=r"Rayleigh $a^6$ law extrapolated")
ax.loglog(a_line * 1e6, lambda_gas_closed(a_line, n_uhv, m_air, T_room), "C2", label=r"gas, $10^{12}\ {\rm m^{-3}}$ (UHV)")
ax.loglog(a_line * 1e6, lambda_gas_closed(a_line, n_air, m_air, T_room), "C1", label="air, 1 atm")
ax.set_xlabel(r"radius $a$ ($\mu$m)")
ax.set_ylabel(r"$\Lambda$ (m$^{-2}$ s$^{-1}$)")
ax.set_title(r"Localisation constant: $\tau_D^{-1}=\Lambda(\Delta x)^2$")
ax.legend(fontsize=8)

ax = axes[0, 1]
ax.loglog(dx_grid / lam_bar, F_grid, "k", label="eq. (6.3), isotropic scattering")
ax.loglog(dx_grid / lam_bar, small, "C3--", label=r"$\Lambda(\Delta x)^2$")
ax.axhline(1.0, color="C0", ls=":", label="collision rate")
ax.set_ylim(1e-4, 3)
ax.set_xlabel(r"$\Delta x\,/\,(\hbar/\sqrt{m k_BT})$")
ax.set_ylabel("decoherence rate / collision rate")
ax.set_title("Quadratic growth, then saturation")
ax.legend(fontsize=8)

ax = axes[1, 0]
ax.semilogx(t_echo * 1e3, signal, ".", ms=2, color="0.6", label="synthetic echoes (noise 0.4 p.u.)")
ax.semilogx(t_echo * 1e3, Kmat @ f_rec, "C3", lw=1, label="fit from the recovered distribution")
ax.set_xlabel("time (ms)")
ax.set_ylabel("echo amplitude (porosity units)")
ax.set_title(r"CPMG echo train, $T_E=1.2$ ms")
ax.legend(fontsize=8)

ax = axes[1, 1]
dlogT_bins = np.log10(T2_bins[1] / T2_bins[0])
order = np.argsort(T2_pores)
dlogT_true = np.gradient(np.log10(T2_pores[order]))
ax.semilogx(T2_pores[order] * 1e3, phi_true[order] * d_log / dlogT_true, "k", label="true")
ax.step(T2_bins * 1e3, f_rec / dlogT_bins, where="mid", color="C3", label="recovered")
ax.axvline(33, color="C0", ls="--", lw=0.8)
ax.text(36, ax.get_ylim()[1] * 0.9, "33 ms cutoff", fontsize=8, color="C0")
ax.set_xlim(0.3, 3000)
ax.set_xlabel(r"$T_2$ (ms)")
ax.set_ylabel(r"porosity per decade of $T_2$")
ax.set_title(r"$T_2$ distribution; pore radius $a\approx 3\rho_2T_2$")
secax = ax.secondary_xaxis("top", functions=(lambda t: 3 * rho2 * t * 1e-3 * 1e6, lambda r: r / (3 * rho2 * 1e6) * 1e3))
secax.set_xlabel(r"pore radius $3\rho_2T_2$ ($\mu$m), surface term only")
ax.legend(fontsize=8, loc="center left")

fig.tight_layout()
fig.savefig(FIG / "scattering_nmr.png", dpi=150, bbox_inches="tight")
print("figure saved:", FIG / "scattering_nmr.png")
