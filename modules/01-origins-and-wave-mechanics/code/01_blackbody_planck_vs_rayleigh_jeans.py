# %% [markdown]
# # Blackbody radiation: Planck versus Rayleigh-Jeans
#
# Module 01, script 1. Tests the Planck law, README eq. (1.3), and its classical
# limit, the Rayleigh-Jeans law, eq. (1.1), against the best blackbody ever
# measured (the cosmic microwave background, COBE/FIRAS) and against the Sun.

# %%
"""
Blackbody radiation: Planck versus Rayleigh-Jeans.

What it computes
----------------
1. Fits the COBE/FIRAS monopole spectrum of the cosmic microwave background
   with the Planck spectral radiance (README eq. 1.4)

       B_nu(T) = (2 h nu^3 / c^2) / (exp(h nu / k_B T) - 1)

   and with the classical Rayleigh-Jeans law B_nu = 2 nu^2 k_B T / c^2
   (README eq. 1.1 times c/4pi).
2. Fits the same absolute spectrum with BOTH h and T free, which is what
   Planck did in 1900: the shape fixes h/(k_B T), the amplitude fixes h.
3. Checks the Rayleigh-Jeans limit of the Planck function (h nu << k_B T),
   Wien's displacement law, the Stefan-Boltzmann law (README eq. 1.5,
   including the closed form of sigma_SB) and the photon number density by
   root finding and direct numerical integration of the Planck function, and
   asserts the numbers quoted in README section 1.1.
4. Plots the solar spectrum as a 5772 K blackbody and recovers the solar
   constant at 1 au.

Data
----
FIRAS monopole spectrum, Table 4 of Fixsen et al. 1996, ApJ 473, 576, as
distributed by NASA LAMBDA (firas_monopole_spec_v1.txt). Column 2 of that
file is a 2.725 K blackbody plus the measured residuals, so the fit returns
2.725 K by construction; the physics content is the size of the residuals
(tens of kJy/sr on a 380 MJy/sr peak, i.e. parts in 10^4 to 10^5).

What to expect
--------------
T = 2.725 K, reduced chi-squared of order one for Planck, and a chi-squared
larger by about ten orders of magnitude for Rayleigh-Jeans (the assert demands
more than six). The fitted T (and h in fit 2) are circular checks, because the
table was built from a 2.725 K Planck curve; the independent content of the
fits is the chi-squared and the size of the residuals. The analytic checks in
part 3 are independent of the data. All self-checks are asserts; the script
exits 0 only if they hold.
"""
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import constants as C
from scipy.integrate import quad
from scipy.optimize import brentq, curve_fit
from scipy.special import zeta

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)

h = C.h  # Planck constant, J s
c = C.c  # speed of light, m/s
kB = C.k  # Boltzmann constant, J/K
hbar = C.hbar  # reduced Planck constant, J s
MJY = 1e-20  # 1 MJy/sr in W m^-2 Hz^-1 sr^-1


# %% [markdown]
# ## The two laws

# %%
def planck_B_nu(nu, T, h_=h):
    """Planck spectral radiance B_nu, W m^-2 Hz^-1 sr^-1. nu in Hz, T in K."""
    x = h_ * nu / (kB * T)  # dimensionless photon energy / thermal energy
    return 2.0 * h_ * nu**3 / c**2 / np.expm1(x)


def rayleigh_jeans_B_nu(nu, T):
    """Classical (equipartition) spectral radiance, W m^-2 Hz^-1 sr^-1."""
    return 2.0 * nu**2 * kB * T / c**2


# %% [markdown]
# ## FIRAS data
# Columns: wavenumber (cm^-1), monopole spectrum (MJy/sr), 1-sigma error (kJy/sr).

# %%
FIRAS = np.array(
    [
        [2.27, 200.723, 14], [2.72, 249.508, 19], [3.18, 293.024, 25],
        [3.63, 327.770, 23], [4.08, 354.081, 22], [4.54, 372.079, 21],
        [4.99, 381.493, 18], [5.45, 383.478, 18], [5.90, 378.901, 16],
        [6.35, 368.833, 14], [6.81, 354.063, 13], [7.26, 336.278, 12],
        [7.71, 316.076, 11], [8.17, 293.924, 10], [8.62, 271.432, 11],
        [9.08, 248.239, 12], [9.53, 225.940, 14], [9.98, 204.327, 16],
        [10.44, 183.262, 18], [10.89, 163.830, 22], [11.34, 145.750, 22],
        [11.80, 128.835, 23], [12.25, 113.568, 23], [12.71, 99.451, 23],
        [13.16, 87.036, 22], [13.61, 75.876, 21], [14.07, 65.766, 20],
        [14.52, 57.008, 19], [14.97, 49.223, 19], [15.43, 42.267, 19],
        [15.88, 36.352, 21], [16.34, 31.062, 23], [16.79, 26.580, 26],
        [17.24, 22.644, 28], [17.70, 19.255, 30], [18.15, 16.391, 32],
        [18.61, 13.811, 33], [19.06, 11.716, 35], [19.51, 9.921, 41],
        [19.97, 8.364, 55], [20.42, 7.087, 88], [20.87, 5.801, 155],
        [21.33, 4.523, 282],
    ]
)
nu = FIRAS[:, 0] * 100.0 * c  # frequency, Hz (wavenumber in m^-1 times c)
I_obs = FIRAS[:, 1]  # spectral radiance, MJy/sr
I_err = FIRAS[:, 2] * 1e-3  # 1-sigma uncertainty, MJy/sr

# %% [markdown]
# ## Fit 1: Planck with T free; Rayleigh-Jeans with T free

# %%
(T_fit,), cov = curve_fit(
    lambda f, T: planck_B_nu(f, T) / MJY, nu, I_obs, p0=[3.0], sigma=I_err, absolute_sigma=True
)
T_err = np.sqrt(cov[0, 0])  # formal 1-sigma error on T, K
resid = I_obs - planck_B_nu(nu, T_fit) / MJY  # data minus Planck fit, MJy/sr
chi2_planck = np.sum((resid / I_err) ** 2)  # dimensionless
dof = len(nu) - 1  # degrees of freedom
# weighted rms residual relative to the peak (dimensionless); Fixsen et al. 1996 quote 50 ppm
rms_w = np.sqrt(np.sum(resid**2 / I_err**2) / np.sum(1 / I_err**2)) / I_obs.max()

# Rayleigh-Jeans has the same single parameter. Give it its best chance: fit only
# the four lowest-frequency channels, where h nu / k_B T is smallest (1.2 to 1.9).
LOW = slice(0, 4)
(T_rj,), _ = curve_fit(
    lambda f, T: rayleigh_jeans_B_nu(f, T) / MJY, nu[LOW], I_obs[LOW], p0=[1.0],
    sigma=I_err[LOW], absolute_sigma=True,
)
chi2_rj = np.sum(((I_obs - rayleigh_jeans_B_nu(nu, T_rj) / MJY) / I_err) ** 2)  # dimensionless
x_low = h * nu[0] / (kB * T_fit)  # h nu / k_B T at the lowest FIRAS channel

print("--- COBE/FIRAS monopole spectrum ---")
print(f"Planck fit:          T = {T_fit:.5f} +/- {T_err:.5f} K   chi2/dof = {chi2_planck:.1f}/{dof}")
print(f"Rayleigh-Jeans fit to the 4 lowest channels: T = {T_rj:.3f} K; chi2 over all channels = {chi2_rj:.3e}")
print(f"h nu / k_B T at the lowest channel = {x_low:.2f}: FIRAS never reaches the classical regime")
print(f"largest |residual| / peak intensity = {np.max(np.abs(I_obs - planck_B_nu(nu, T_fit) / MJY)[:-3]) / I_obs.max():.1e}"
      "  (excluding the three noisiest channels)")
print(f"error-weighted rms residual / peak intensity = {rms_w:.1e}  (Fixsen et al. 1996 quote 50 parts per million)")

assert abs(T_fit - 2.725) < 1e-3, "Planck temperature should be 2.725 K"
assert chi2_planck / dof < 2.0, "Planck law should fit within the quoted errors"
assert chi2_rj / chi2_planck > 1e6, "Rayleigh-Jeans must fail catastrophically"
assert rms_w < 1e-4, "weighted rms deviation from a blackbody is below 1e-4 of the peak"
assert 1.1 < x_low < 1.3, "lowest FIRAS channel is not in the Rayleigh-Jeans regime"

# %% [markdown]
# ## Fit 2: Planck's own analysis, h and T both free
# An absolute spectrum determines two numbers. The position of the peak gives
# h/(k_B T) and the height gives h (given c and k_B), so h itself can be read
# off a thermal spectrum.

# %%
(h_fit, T2_fit), cov2 = curve_fit(
    lambda f, h34, T: planck_B_nu(f, T, h34 * 1e-34) / MJY,
    nu, I_obs, p0=[6.0, 3.0], sigma=I_err, absolute_sigma=True,
)
h_fit *= 1e-34  # fitted Planck constant, J s
h_err = np.sqrt(cov2[0, 0]) * 1e-34  # its formal 1-sigma error, J s
print(f"two-parameter fit:   h = {h_fit:.5e} +/- {h_err:.1e} J s   (defined value {h:.5e})")
print(f"                     T = {T2_fit:.5f} K")
assert abs(h_fit / h - 1) < 1e-3, "h recovered from the spectrum should match the SI value"

# %% [markdown]
# ## Analytic checks on the Planck function

# %%
# Rayleigh-Jeans limit: for x = h nu / k_B T << 1, B_nu(Planck)/B_nu(RJ) = x/(e^x - 1) = 1 - x/2 + x^2/12 - ...
T_rj_test = 300.0  # K
for x_test in (1e-3, 1e-2, 1e-1):  # dimensionless h nu / k_B T
    nu_test = x_test * kB * T_rj_test / h  # Hz
    ratio = planck_B_nu(nu_test, T_rj_test) / rayleigh_jeans_B_nu(nu_test, T_rj_test)
    assert abs(ratio - (1 - x_test / 2 + x_test**2 / 12)) < x_test**4, "Planck -> Rayleigh-Jeans as x -> 0"
# and the opposite (Wien) limit: mean mode energy h nu e^{-x}, README text below eq. (1.2)
assert abs(planck_B_nu(30 * kB * 300.0 / h, 300.0) / (2 * h * (30 * kB * 300.0 / h) ** 3 / c**2 * np.exp(-30.0)) - 1) < 1e-12

# Wien displacement: maximum of B_nu at x = h nu / k_B T solving 3(1 - e^-x) = x,
# maximum of B_lambda at x = hc / (lambda k_B T) solving 5(1 - e^-x) = x.
x_nu = brentq(lambda x: 3 * (1 - np.exp(-x)) - x, 1, 5)
x_lam = brentq(lambda x: 5 * (1 - np.exp(-x)) - x, 1, 10)
b_wien = h * c / (x_lam * kB)  # Wien displacement constant, m K
print("\n--- Analytic checks ---")
print(f"x_nu = {x_nu:.6f}, x_lambda = {x_lam:.6f}")
print(f"Wien constant b = {b_wien:.6e} m K   (CODATA {C.Wien:.6e})")
assert abs(b_wien / C.Wien - 1) < 1e-9
assert abs(x_nu - 2.821) < 5e-4 and abs(x_lam - 4.9651) < 5e-5  # values quoted in README section 1.1
assert abs(b_wien - 2.898e-3) < 5e-7  # README eq. (1.5), m K
# the roots really are maxima: compare with a brute-force search on a fine grid
xx = np.linspace(0.5, 12, 200001)  # dimensionless x grid
assert abs(xx[np.argmax(xx**3 / np.expm1(xx))] - x_nu) < 1e-4
assert abs(xx[np.argmax(xx**5 / np.expm1(xx))] - x_lam) < 1e-4

# Stefan-Boltzmann: exitance M = pi * integral B_nu d nu = sigma T^4.
T_test = 5772.0  # K, IAU nominal solar effective temperature
integral, _ = quad(lambda f: planck_B_nu(f, T_test), 1e9, 60 * kB * T_test / h, limit=400)
M_num = np.pi * integral  # W/m^2
M_sb = C.sigma * T_test**4  # W/m^2
sigma_formula = 2 * np.pi**5 * kB**4 / (15 * h**3 * c**2)  # README eq. (1.5), W m^-2 K^-4
assert abs(sigma_formula / C.sigma - 1) < 1e-9
assert abs(M_sb / 6.29e7 - 1) < 1e-3  # README: M = 6.29e7 W/m^2 at 5772 K
assert abs(C.Wien / T_test * 1e9 - 502) < 0.5  # README: lambda_max = 502 nm
print(f"pi * int B_nu dnu at {T_test:.0f} K = {M_num:.6e} W/m^2,  sigma T^4 = {M_sb:.6e}")
assert abs(M_num / M_sb - 1) < 1e-6

# Photon number density n = (2 zeta(3) / pi^2) (k_B T / hbar c)^3.
T_cmb = 2.7255  # K, Fixsen 2009
n_num, _ = quad(lambda f: 4 * np.pi / c * planck_B_nu(f, T_cmb) / (h * f), 1e6, 60 * kB * T_cmb / h, limit=400)
n_an = 2 * zeta(3) / np.pi**2 * (kB * T_cmb / (hbar * c)) ** 3
print(f"CMB photon density: numeric {n_num * 1e-6:.2f} cm^-3, analytic {n_an * 1e-6:.2f} cm^-3")
print(f"CMB peak of B_nu: {x_nu * kB * T_cmb / h / 1e9:.2f} GHz;  peak of B_lambda: {C.Wien / T_cmb * 1e3:.3f} mm")
assert abs(n_num / n_an - 1) < 1e-5
assert abs(n_an * 1e-6 - 411) < 0.5  # README: 411 photons per cm^3
assert abs(x_nu * kB * T_cmb / h / 1e9 - 160.2) < 0.05  # README: B_nu peaks at 160.2 GHz

# Solar constant from a 5772 K blackbody of radius R_sun seen from 1 au.
R_sun = 6.957e8  # m, IAU nominal solar radius
AU = 1.495978707e11  # m
S = M_sb * (R_sun / AU) ** 2  # irradiance at 1 au, W/m^2
print(f"Solar constant from T_eff: {S:.1f} W/m^2 (measured total solar irradiance is about 1361 W/m^2)")
assert abs(S - 1361.0) < 5.0


# Fraction of solar blackbody power between 400 and 700 nm.
def planck_B_lambda(lam, T):
    """Spectral radiance per unit wavelength, W m^-2 m^-1 sr^-1."""
    return 2 * h * c**2 / lam**5 / np.expm1(h * c / (lam * kB * T))


vis, _ = quad(lambda l: planck_B_lambda(l, T_test), 400e-9, 700e-9)  # W m^-2 sr^-1
# consistency of the two forms: integral of B_lambda over all wavelengths equals sigma T^4 / pi
tot_lam, _ = quad(lambda l: planck_B_lambda(l, T_test), 20e-9, 1e-3, limit=400, points=[5e-7, 5e-6, 5e-5])
assert abs(np.pi * tot_lam / M_sb - 1) < 1e-4
print(f"Fraction of a 5772 K blackbody's power in 400-700 nm: {np.pi * vis / M_sb:.3f}")

# %% [markdown]
# ## Figures

# %%
fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(7.5, 7), sharex=True, gridspec_kw={"height_ratios": [3, 1.4]})
f_plot = np.linspace(0.3, 22.5, 600) * 100 * c  # Hz
ax1.plot(f_plot / 1e9, planck_B_nu(f_plot, T_fit) / MJY, "k-", lw=1.2, label=f"Planck, T = {T_fit:.3f} K")
ax1.plot(f_plot / 1e9, rayleigh_jeans_B_nu(f_plot, T_fit) / MJY, "r--", lw=1.2,
         label="Rayleigh-Jeans, same T")
ax1.plot(f_plot / 1e9, rayleigh_jeans_B_nu(f_plot, T_rj) / MJY, "r:", lw=1.2,
         label=f"Rayleigh-Jeans fitted to 4 lowest channels ({T_rj:.2f} K)")
ax1.errorbar(nu / 1e9, I_obs, yerr=I_err * 400, fmt="o", ms=3.5, color="C0",
             label="FIRAS (error bars x 400)")
ax1.set_ylim(0, 480)
ax1.set_ylabel("spectral radiance $B_\\nu$  (MJy/sr)")
ax1.legend(frameon=False, fontsize=9)
ax1.set_title("Cosmic microwave background: COBE/FIRAS monopole spectrum")
ax2.errorbar(nu / 1e9, (I_obs - planck_B_nu(nu, T_fit) / MJY) * 1e3, yerr=I_err * 1e3, fmt="o", ms=3, color="C0")
ax2.axhline(0, color="k", lw=0.8)
ax2.set_ylim(-150, 150)
ax2.set_xlabel("frequency (GHz)")
ax2.set_ylabel("data $-$ Planck  (kJy/sr)")
fig.savefig(FIG / "blackbody_firas.png", dpi=150, bbox_inches="tight")
plt.close(fig)

fig, ax = plt.subplots(figsize=(7.5, 4.5))
lam = np.linspace(100e-9, 3000e-9, 800)  # wavelength, m
scale = np.pi * (R_sun / AU) ** 2 * 1e-9  # radiance -> irradiance at 1 au per nm
ax.plot(lam * 1e9, planck_B_lambda(lam, T_test) * scale, "k-", label="Planck, 5772 K")
ax.plot(lam * 1e9, 2 * c * kB * T_test / lam**4 * scale, "r--", label="Rayleigh-Jeans, 5772 K")
ax.axvspan(400, 700, color="gold", alpha=0.25, label="visible band")
ax.axvline(C.Wien / T_test * 1e9, color="gray", ls=":", label=f"Wien peak {C.Wien / T_test * 1e9:.0f} nm")
ax.set_ylim(0, 2.5)
ax.set_xlabel("wavelength (nm)")
ax.set_ylabel("spectral irradiance at 1 au  (W m$^{-2}$ nm$^{-1}$)")
ax.set_title("The Sun as a blackbody")
ax.legend(frameon=False)
fig.savefig(FIG / "blackbody_sun.png", dpi=150, bbox_inches="tight")
plt.close(fig)

print("\nAll blackbody checks passed. Figures: blackbody_firas.png, blackbody_sun.png")
