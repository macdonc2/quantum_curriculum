# %% [markdown]
# # Module 30, script 03: the sensitivity landscape for gravity sensors
#
# Where each gravimeter sits against the geophysical signals it is meant to see,
# in the two coordinates that decide the choice of instrument: averaging time
# (stability) and depth of the source (gravimeter against gradiometer).

# %%
"""Sensitivity landscape for terrestrial gravity sensors (README Section 9.1, Figure).

What it computes
----------------
1. Model Allan deviations sigma_g(tau) for five classes of gravimeter, each the sum
   in quadrature of white noise sigma_1/sqrt(tau), a flicker floor, and a drift
   term d*tau/sqrt(2) (Module 17, eq. 8.1 and its table). The closed forms for
   white noise and for linear drift are checked against the overlapping Allan
   deviation of synthetic time series.
2. Boxes in the (tau, amplitude) plane for geophysical signals: tides, free
   oscillations, cavity surveys, hydrology, volcanic mass change, glacial
   isostatic adjustment.
3. Peak vertical anomaly G M / z^2 and peak vertical gradient 2 G M / z^3 of a
   buried sphere against depth, checked by numerical differentiation of the
   anomaly, and compared with the per-station noise of a field atom gravimeter and
   a field atom gradiometer. The crossover depth below which the gradiometer
   wins is computed (README eq. 9.2).
4. The Bouguer slab constant 2 pi G rho for water, checked against 41.9 microGal
   per metre.

Instrument numbers are rounded published or manufacturers' figures as tabulated
in Module 17, Section 6.2; they depend strongly on the site and are meant to show
the shape of the landscape, not to rank products.

Units: SI internally; plots in microGal (1e-8 m/s^2) and Eotvos (1e-9 s^-2).

What to expect
--------------
All assertions pass in a few seconds. figures/gravity_sensor_landscape.png has two
panels: (a) stability against averaging time with signal boxes, (b) signal and
noise against source depth for gravimeter and gradiometer.
"""
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Rectangle
from scipy import constants as C

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)
rng = np.random.default_rng(3003)

G = C.G             # m^3 kg^-1 s^-2
uGal = 1e-8         # m/s^2
E = 1e-9            # Eotvos, s^-2
day = 86400.0       # s
year = 365.25 * day  # s

# %% [markdown]
# ## 1. Allan deviation: check the closed forms

# %%


def oadev(y, m):
    """Overlapping Allan deviation of a series y sampled at unit interval, averaging m samples."""
    c = np.concatenate([[0.0], np.cumsum(y)])
    ybar = (c[m:] - c[:-m]) / m
    d = ybar[m:] - ybar[:-m]
    return np.sqrt(0.5 * np.mean(d**2))


n = 2**18
sig1 = 1.0                      # white-noise level per sample (arbitrary units)
yw = sig1 * rng.standard_normal(n)
for m in [1, 16, 256]:
    num = oadev(yw, m)
    ana = sig1 / np.sqrt(m)
    assert abs(num / ana - 1) < 0.05, (m, num, ana)
drift = 1e-3                    # drift per sample
yd = drift * np.arange(n)
for m in [10, 1000]:
    num = oadev(yd, m)
    ana = drift * m / np.sqrt(2)
    assert abs(num / ana - 1) < 1e-9
print("Allan deviation: white noise sigma_1/sqrt(tau) and drift d tau/sqrt(2) verified")

# %% [markdown]
# ## 2. Instrument models and signal boxes

# %%
# (name, white sigma_1 in microGal*sqrt(s), flicker floor in microGal, drift in microGal/day, colour)
instruments = [
    ("spring relative meter (after linear drift removal)", 40.0, 2.0, 5.0, "tab:brown"),
    ("falling corner cube (laboratory class)", 15.0, 0.5, 0.0, "tab:orange"),
    ("field atom gravimeter", 50.0, 0.5, 0.0, "tab:blue"),
    ("laboratory atom gravimeter", 5.0, 0.3, 0.0, "tab:cyan"),
    ("superconducting gravimeter", 0.2, 0.02, 3.0 / 365.25, "tab:purple"),
]


def sigma_model(tau, s1, floor, drift_per_day):
    return np.sqrt((s1 / np.sqrt(tau)) ** 2 + floor**2 + (drift_per_day / day * tau / np.sqrt(2)) ** 2)


tau = np.logspace(0, np.log10(10 * year), 400)  # averaging time, s

# Signal boxes: (label, tau_min, tau_max, amp_min, amp_max) with amplitudes in microGal
signals = [
    ("solid-Earth and ocean tides", 0.3 * day, 1.2 * day, 50, 300),
    ("free oscillations,\ngreat earthquakes", 300, 3300, 0.005, 1),
    ("cavity or ore-body\nsurvey station", 60, 1800, 5, 100),
    ("groundwater storage", 1 * day, 1 * year, 1, 30),
    ("volcanic mass change", 1 * day, 3 * year, 5, 200),
    ("glacial isostatic\nadjustment", 1 * year, 10 * year, 0.3, 3),
]

# Bouguer slab constant for water
slab = 2 * np.pi * G * 1000.0 / uGal  # microGal per metre of water
print(f"Bouguer slab, water: {slab:.2f} microGal per metre")
assert abs(slab - 41.9) < 0.05

# Where each instrument reaches 1 microGal
for name, s1, fl, dr, _ in instruments:
    s = sigma_model(tau, s1, fl, dr)
    below = tau[s < 1.0]
    t1 = below[0] if below.size else np.nan
    print(f"  {name:52s} reaches 1 microGal after {t1:9.0f} s" if below.size
          else f"  {name:52s} never reaches 1 microGal")

# %% [markdown]
# ## 3. Gravimeter or gradiometer: dependence on source depth

# %%
M = -1.0e7     # anomalous mass of a small cavity (script 04), kg
z = np.logspace(0.0, 2.7, 400)    # source depth, m
dg_peak = G * abs(M) / z**2       # peak vertical anomaly, m/s^2
gzz_peak = 2 * G * abs(M) / z**3  # peak vertical gradient, s^-2

# Check the gradient by numerical differentiation of the on-axis anomaly with height
z_test, hstep = 40.0, 1e-3
g_up = G * abs(M) / (z_test + hstep) ** 2
g_dn = G * abs(M) / (z_test - hstep) ** 2
gzz_num = (g_dn - g_up) / (2 * hstep)
assert abs(gzz_num / (2 * G * abs(M) / z_test**3) - 1) < 1e-6
print("Peak vertical gradient 2 G M / z^3 verified by finite difference")

tau_station = 600.0                       # occupation per station, s
noise_grav = 50.0 * uGal / np.sqrt(tau_station)   # field atom gravimeter at a quiet site, m/s^2
noise_grav_noisy = 10 * noise_grav                # the same instrument at a noisy (urban) site, m/s^2
noise_grad = 466.0 * E / np.sqrt(tau_station)     # Birmingham field atom gradiometer (Stray et al. 2022), s^-2
# Equal peak signal-to-noise: G M / z^2 / n_g = 2 G M / z^3 / n_Gamma  ->  z = 2 n_g / n_Gamma
snr_grad = gzz_peak / noise_grad
for label, ng in [("quiet site", noise_grav), ("noisy site", noise_grav_noisy)]:
    snr_grav = dg_peak / ng
    z_cross = 2 * ng / noise_grad
    i = np.argmin(abs(np.log(snr_grav / snr_grad)))
    assert abs(z[i] / z_cross - 1) < 0.02, (z[i], z_cross)
    print(f"{label}: gravimeter {ng / uGal:.2f} microGal, gradiometer {noise_grad / E:.1f} E per station "
          f"({tau_station:.0f} s); equal SNR at z = 2 n_g / n_Gamma = {z_cross:.1f} m")
z_cross_quiet = 2 * noise_grav / noise_grad
z_cross_noisy = 2 * noise_grav_noisy / noise_grad
print("The gradiometer wins only for sources shallower than the crossover depth; its practical")
print("advantage is rejection of ground vibration, which is what makes the noisy-site case realistic.")

# %% [markdown]
# ## 4. Figure

# %%
fig, ax = plt.subplots(1, 2, figsize=(13, 5.4))
for name, s1, fl, dr, col in instruments:
    ax[0].loglog(tau, sigma_model(tau, s1, fl, dr), color=col, lw=2, label=name)
for lab, t0, t1, a0, a1 in signals:
    ax[0].add_patch(Rectangle((t0, a0), t1 - t0, a1 - a0, fc="0.85", ec="0.5", alpha=0.5, zorder=0))
    ax[0].text(np.sqrt(t0 * t1), np.sqrt(a0 * a1), lab, ha="center", va="center", fontsize=7)
for t, lab in [(60, "1 min"), (3600, "1 h"), (day, "1 d"), (30 * day, "1 mo"), (year, "1 yr")]:
    ax[0].axvline(t, color="0.8", lw=0.6, zorder=0)
    ax[0].text(t, 1.3e3, lab, fontsize=7, ha="center")
ax[0].set_xlim(1, 10 * year)
ax[0].set_ylim(3e-3, 2e3)
ax[0].set_xlabel("averaging time or signal time scale (s)")
ax[0].set_ylabel("Allan deviation or signal amplitude (microGal)")
ax[0].set_title("(a) stability of gravimeters and the signals they target")
ax[0].legend(fontsize=7, loc="upper center", bbox_to_anchor=(0.5, -0.13), ncol=2)

ax[1].loglog(z, dg_peak / noise_grav, "tab:blue", lw=2, label="atom gravimeter, quiet site")
ax[1].loglog(z, dg_peak / noise_grav_noisy, "tab:blue", lw=2, ls="--", label="atom gravimeter, noisy site (10x)")
ax[1].loglog(z, gzz_peak / noise_grad, "tab:red", lw=2, label="atom gradiometer (vibration rejected)")
ax[1].axhline(5, color="k", ls=":", label="SNR = 5")
for zc in [z_cross_quiet, z_cross_noisy]:
    ax[1].axvline(zc, color="0.5", ls="--", lw=0.8)
    ax[1].text(zc * 1.05, 2e-3, f"{zc:.0f} m", fontsize=8)
ax[1].set_xlabel("depth of a $10^7$ kg mass deficit, point-mass scaling (m)")
ax[1].set_ylabel(f"peak signal-to-noise, {tau_station / 60:.0f} min per station")
ax[1].set_title("(b) gravimeter or gradiometer?")
ax[1].legend(fontsize=8)
fig.tight_layout()
fig.savefig(FIG / "gravity_sensor_landscape.png", dpi=150, bbox_inches="tight")
print("Saved figures/gravity_sensor_landscape.png")
