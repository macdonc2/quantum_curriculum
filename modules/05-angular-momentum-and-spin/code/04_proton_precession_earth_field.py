"""
Module 05, script 4: the proton precession magnetometer in the Earth's field.

What it computes
----------------
1. The proton gyromagnetic ratio from g_p, the nuclear magneton and hbar,
   README eq. (5.2), against the CODATA value; the conversion 23.487 nT per Hz.
2. The Larmor frequency f = gamma_p B / 2 pi, README eq. (5.5), over the range of
   the geomagnetic field, using the centred-dipole part of IGRF-14 (epoch 2025.0)
   for the variation with geomagnetic latitude.
3. Thermal polarisation of water protons, README eq. (5.9), in the Earth's field
   and in a 10 mT prepolarising field, the resulting magnetisation, and the
   thermal polarisation of electron spins in the same field (larger by
   gamma_e/gamma_p = 658, the reservoir an Overhauser magnetometer draws on).
4. A simulated free-precession signal (damped sinusoid plus white noise), the
   frequency estimated by nonlinear least squares, and a Monte Carlo test that the
   scatter of the estimate matches the Cramer-Rao bound computed from the exact
   Fisher matrix. The frequency error is converted to a field error.
5. The dephasing caused by a field gradient across the sensor (spread of Larmor
   frequencies and the time of the first null of the summed signal), which is
   why proton magnetometers lose signal in strong gradients.

What to expect
--------------
Frequencies from about 0.9 kHz (South Atlantic Anomaly, 22 uT) to 2.9 kHz
(near Antarctica, 67 uT). With an initial amplitude signal-to-noise ratio of 1
per sample (sampling at 20 kHz, i.e. a 10 kHz noise bandwidth) and T2* = 1 s,
one 2 s shot determines the field to about 0.13 nT, which is the resolution
class of real proton magnetometers.

Units: SI throughout.
"""

# %%
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import constants as const
from scipy.optimize import curve_fit

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)
rng = np.random.default_rng(2026)  # seeded: deterministic output

# %% [markdown]
# ## 1. Gyromagnetic ratio of the proton

# %%
G_P = const.physical_constants["proton g factor"][0]  # dimensionless
MU_N = const.physical_constants["nuclear magneton"][0]  # J/T
GAMMA_P = G_P * MU_N / const.hbar  # rad s^-1 T^-1, README eq. (5.2)
GAMMA_P_CODATA = const.physical_constants["proton gyromag. ratio"][0]  # rad s^-1 T^-1
GAMMA_P_SHIELDED = const.physical_constants["shielded proton gyromag. ratio"][0]  # rad s^-1 T^-1; in water, 25 C
GAMMA_E = abs(const.physical_constants["electron gyromag. ratio"][0])  # rad s^-1 T^-1
assert abs(GAMMA_P / GAMMA_P_CODATA - 1) < 1e-8
HZ_PER_NT = GAMMA_P_SHIELDED / (2 * np.pi) * 1e-9  # Hz per nT for protons in water
print(f"gamma_p = g_p mu_N / hbar = {GAMMA_P:.6e} rad/s/T  (CODATA {GAMMA_P_CODATA:.6e})")
print(f"gamma_p/2pi = {GAMMA_P / 2 / np.pi / 1e6:.4f} MHz/T (free), "
      f"{GAMMA_P_SHIELDED / 2 / np.pi / 1e6:.4f} MHz/T (shielded, in water)")
print(f"  shielding correction {(1 - GAMMA_P_SHIELDED / GAMMA_P_CODATA) * 1e6:.1f} ppm")
print(f"  {HZ_PER_NT:.6f} Hz per nT, i.e. {1 / HZ_PER_NT:.4f} nT per Hz")
assert abs(1 / HZ_PER_NT - 23.4872) < 1e-3
# the diamagnetic shielding of protons in water is 25.7 ppm (README worked example 1)
assert abs((1 - GAMMA_P_SHIELDED / GAMMA_P_CODATA) * 1e6 - 25.7) < 0.1

# %% [markdown]
# ## 2. Larmor frequency across the geomagnetic field

# %%
# IGRF-14 degree-1 Gauss coefficients at epoch 2025.0 (nT), Schmidt quasi-normalised
G10, G11, H11 = -29350.0, -1410.3, 4545.5
B_EQ = np.sqrt(G10**2 + G11**2 + H11**2) * 1e-9  # equatorial field of the centred dipole, T
R_E = 6371.2e3  # geomagnetic reference radius, m
DIPOLE_MOMENT = 4 * np.pi * R_E**3 * B_EQ / const.mu_0  # A m^2
tilt = np.degrees(np.arccos(-G10 * 1e-9 / B_EQ))  # angle between dipole axis and rotation axis, deg
print(f"\nCentred dipole (IGRF-14, 2025.0): B_eq = {B_EQ * 1e9:.0f} nT, moment = {DIPOLE_MOMENT:.3e} A m^2, "
      f"tilt = {tilt:.2f} deg")

lat_m = np.linspace(-90, 90, 361)  # geomagnetic latitude, deg
b_dipole = B_EQ * np.sqrt(1 + 3 * np.sin(np.radians(lat_m)) ** 2)  # |B| of a dipole at the surface, T
f_dipole = GAMMA_P_SHIELDED * b_dipole / (2 * np.pi)  # Hz

B_MIN, B_MAX = 22e-6, 67e-6  # approximate extremes of the actual surface field, T
table = [("South Atlantic Anomaly minimum", B_MIN), ("dipole equator", B_EQ), ("mid-latitude", 50e-6),
         ("dipole pole", 2 * B_EQ), ("maximum near Antarctica", B_MAX)]
print("  location                          B (uT)   f_p (Hz)")
for name, b in table:
    print(f"  {name:<32} {b * 1e6:7.2f}  {GAMMA_P_SHIELDED * b / 2 / np.pi:8.1f}")
f_lo = GAMMA_P_SHIELDED * B_MIN / (2 * np.pi)
f_hi = GAMMA_P_SHIELDED * B_MAX / (2 * np.pi)
assert 930 < f_lo < 940 and 2850 < f_hi < 2856
# the dipole formula doubles the field from equator to pole
assert abs(b_dipole[-1] / b_dipole[180] - 2) < 1e-12
# cross-check of |B| = B_eq sqrt(1 + 3 sin^2(lat)) against the field components of a point dipole,
# B_r = -2 B_eq sin(lat), B_theta = B_eq cos(lat) (magnitudes), at 45 deg geomagnetic latitude
lat_chk = np.radians(45.0)  # rad
assert abs(np.hypot(2 * B_EQ * np.sin(lat_chk), B_EQ * np.cos(lat_chk)) / b_dipole[270] - 1) < 1e-12
# geomagnetic pole of the centred dipole (IGRF-14, 2025.0): 80.8 N, 72.8 W
pole_lon = np.degrees(np.arctan2(-H11, -G11))  # east longitude of the north geomagnetic pole, deg
assert abs((90 - tilt) - 80.8) < 0.05 and abs(pole_lon + 72.8) < 0.05

# %% [markdown]
# ## 3. Thermal polarisation: why the signal is small and how it is enhanced

# %%
T_ROOM = 293.0  # sample temperature, K
B_TYP = 50e-6  # typical field, T
N_H = 2 * 998.0 / 18.015e-3 * const.N_A  # proton number density of water at 20 C, m^-3


def polarisation(b, temperature=T_ROOM, gamma=GAMMA_P_CODATA):
    """Spin-1/2 thermal polarisation tanh(hbar gamma B / 2 k T), README eq. (5.9)."""
    return np.tanh(const.hbar * gamma * b / (2 * const.k * temperature))


p_earth = polarisation(B_TYP)
p_prepol = polarisation(10e-3)  # 10 mT prepolarising coil
p_electron = polarisation(B_TYP, gamma=GAMMA_E)
m0_earth = N_H * (const.hbar * GAMMA_P_CODATA / 2) * p_earth  # equilibrium magnetisation, A/m
curie = N_H * GAMMA_P_CODATA**2 * const.hbar**2 * B_TYP / (4 * const.k * T_ROOM)  # Curie law, A/m
assert abs(m0_earth / curie - 1) < 1e-6  # tanh x = x to this accuracy
print(f"\nWater protons at {T_ROOM:.0f} K, n = {N_H:.3e} m^-3:")
print(f"  polarisation in 50 uT            : {p_earth:.3e}")
print(f"  polarisation in 10 mT prepolariser: {p_prepol:.3e}  (gain {p_prepol / p_earth:.0f})")
print(f"  electron polarisation in 50 uT    : {p_electron:.3e}  (ratio gamma_e/gamma_p = {GAMMA_E / GAMMA_P_CODATA:.1f})")
print(f"  equilibrium magnetisation in 50 uT: {m0_earth:.3e} A/m  (mu_0 M = {const.mu_0 * m0_earth * 1e15:.2f} fT)")
print(f"  mu_0 M after 10 mT prepolarisation: {const.mu_0 * m0_earth * p_prepol / p_earth * 1e12:.2f} pT")
assert abs(GAMMA_E / GAMMA_P_CODATA - 658.21) < 0.01
assert abs(p_earth / 1.7435e-10 - 1) < 1e-3
# polarisation is linear in B at these fields: the 10 mT prepolariser gains exactly B_p/B_0 = 200
assert abs(p_prepol / p_earth - 200) < 1e-6
# order-of-magnitude numbers quoted in README worked example 1
assert abs(m0_earth / 1.64e-7 - 1) < 0.01 and abs(const.mu_0 * m0_earth * 200 / 41.2e-12 - 1) < 0.01

# %% [markdown]
# ## 4. One measurement: free-precession signal, frequency estimate, Cramer-Rao bound

# %%
F_TRUE = GAMMA_P_SHIELDED * B_TYP / (2 * np.pi)  # true Larmor frequency, Hz
T2_STAR = 1.0  # effective transverse decay time of the signal, s
FS = 20000.0  # sampling rate, Hz
T_OBS = 2.0  # record length, s
AMP = 1.0  # initial signal amplitude (arbitrary units, e.g. microvolts)
SIGMA = AMP / 1.0  # r.m.s. noise per sample: initial amplitude signal-to-noise ratio 1 (10 kHz bandwidth)
PHASE = 0.4  # initial phase, rad
t = np.arange(int(FS * T_OBS)) / FS  # sample times, s


def fid(tt, amp, freq, phase, t2):
    """Damped sinusoid: the voltage induced in the pickup coil by precessing magnetisation."""
    return amp * np.exp(-tt / t2) * np.cos(2 * np.pi * freq * tt + phase)


# Cramer-Rao bound from the exact Fisher matrix for parameters (amp, freq, phase, t2)
theta0 = np.array([AMP, F_TRUE, PHASE, T2_STAR])
env = np.exp(-t / T2_STAR)
arg = 2 * np.pi * F_TRUE * t + PHASE
jac = np.stack([env * np.cos(arg),
                -AMP * env * np.sin(arg) * 2 * np.pi * t,
                -AMP * env * np.sin(arg),
                AMP * env * np.cos(arg) * t / T2_STAR**2], axis=1)  # d(signal)/d(theta)
fisher = jac.T @ jac / SIGMA**2
crb_f = np.sqrt(np.linalg.inv(fisher)[1, 1])  # standard deviation bound on frequency, Hz
crb_b = crb_f / HZ_PER_NT  # corresponding field uncertainty, nT
print(f"\nSingle shot: f = {F_TRUE:.3f} Hz, T2* = {T2_STAR} s, initial SNR = {AMP / SIGMA:.0f}, "
      f"{T_OBS} s at {FS / 1e3:.0f} kHz")
print(f"  Cramer-Rao bound: sigma_f = {crb_f * 1e3:.3f} mHz  ->  sigma_B = {crb_b:.3f} nT")


def estimate_frequency(signal):
    """FFT peak for a starting value, then nonlinear least squares on the full model."""
    spec = np.abs(np.fft.rfft(signal * np.hanning(len(signal)), n=4 * len(signal)))
    freqs = np.fft.rfftfreq(4 * len(signal), 1 / FS)
    f0 = freqs[np.argmax(spec)]
    # phase starting value from the analytic projection at f0
    z = np.sum(signal * np.exp(-2j * np.pi * f0 * t) * env)
    p0 = [2 * abs(z) / np.sum(env**2), f0, np.angle(z), T2_STAR]
    popt, _ = curve_fit(fid, t, signal, p0=p0)
    return popt[1]


N_TRIALS = 200
f_est = np.array([estimate_frequency(fid(t, *theta0) + SIGMA * rng.normal(size=t.size)) for _ in range(N_TRIALS)])
bias = f_est.mean() - F_TRUE
scatter = f_est.std(ddof=1)
print(f"  Monte Carlo ({N_TRIALS} shots): bias = {bias * 1e3:+.3f} mHz, scatter = {scatter * 1e3:.3f} mHz "
      f"({scatter / crb_f:.2f} x CRB)")
# the least-squares estimator is efficient: scatter within 15% of the bound, bias within 3 sigma of zero
assert 0.85 < scatter / crb_f < 1.15
assert abs(bias) < 3 * crb_f / np.sqrt(N_TRIALS)
b_est = f_est / HZ_PER_NT  # field estimates, nT
print(f"  field: {b_est.mean():.3f} +- {b_est.std(ddof=1):.3f} nT (true {B_TYP * 1e9:.3f} nT)")

# %% [markdown]
# ## 5. Gradient tolerance

# %%
SENSOR_SIZE = 0.10  # linear size of the sample bottle, m
print("\nDephasing by a uniform gradient across a 10 cm sample (spread of Larmor frequencies):")
for grad in [1.0, 10.0, 100.0, 1000.0]:  # nT/m
    spread_hz = HZ_PER_NT * grad * SENSOR_SIZE  # full spread of precession frequencies, Hz
    # uniform distribution of full width W (Hz): envelope sinc(W t); first zero at t = 1/W
    print(f"  {grad:7.0f} nT/m: spread {spread_hz:7.4f} Hz, signal first null at {1 / spread_hz:8.2f} s")
spread_1000 = HZ_PER_NT * 1000.0 * SENSOR_SIZE
assert abs(spread_1000 - 4.2576) < 1e-3

# %% [markdown]
# ## 6. Figure

# %%
fig, ax = plt.subplots(2, 2, figsize=(11.5, 8))

ax[0, 0].plot(lat_m, f_dipole, color="C0", label="centred dipole, IGRF-14 (2025.0)")
ax[0, 0].axhspan(f_lo, f_hi, color="C1", alpha=0.15, label="range of the actual surface field (22-67 µT)")
ax[0, 0].set_xlabel("geomagnetic latitude (deg)")
ax[0, 0].set_ylabel("proton precession frequency (Hz)")
ax[0, 0].set_xlim(-90, 90)
ax[0, 0].legend(fontsize=8, loc="upper center")
sec = ax[0, 0].secondary_yaxis("right", functions=(lambda f: f / HZ_PER_NT / 1e3, lambda b: b * 1e3 * HZ_PER_NT))
sec.set_ylabel("field strength (µT)")
ax[0, 0].set_title(r"$f_p=\gamma_p' B/2\pi$: 23.487 nT per Hz")

one = fid(t, *theta0) + SIGMA * rng.normal(size=t.size)
ax[0, 1].plot(t, one, lw=0.3, color="C0", alpha=0.6, label="raw samples (SNR 1)")
ax[0, 1].plot(t, fid(t, *theta0), lw=0.3, color="C3", label="noise-free signal")
ax[0, 1].plot(t, AMP * env, "k--", lw=1, label=r"envelope $e^{-t/T_2^*}$")
ax[0, 1].set_xlabel("time (s)")
ax[0, 1].set_ylabel("coil signal (arb. units)")
ax[0, 1].set_title(f"Simulated free-precession signal, {F_TRUE:.1f} Hz")
ax[0, 1].set_ylim(-8.5, 8.5)
ax[0, 1].legend(fontsize=7, loc="upper right", ncol=3, handlelength=1.5, columnspacing=1.0)
inset = ax[0, 1].inset_axes([0.30, 0.07, 0.65, 0.27])
sel = t < 0.004
inset.plot(t[sel] * 1e3, one[sel], lw=0.8, alpha=0.6)
inset.plot(t[sel] * 1e3, fid(t[sel], *theta0), lw=0.8, color="C3")
inset.set_title("first 4 ms (time in ms)", fontsize=7, pad=2)
inset.tick_params(labelsize=7)

spec = np.abs(np.fft.rfft(one, n=8 * len(one))) ** 2
freqs = np.fft.rfftfreq(8 * len(one), 1 / FS)
sel = (freqs > F_TRUE - 3) & (freqs < F_TRUE + 3)
ax[1, 0].plot(freqs[sel] - F_TRUE, spec[sel] / spec[sel].max(), label="power spectrum")
lor = 1 / (1 + (2 * np.pi * (freqs[sel] - F_TRUE) * T2_STAR) ** 2)
ax[1, 0].plot(freqs[sel] - F_TRUE, lor, "k--", lw=1, label=r"Lorentzian, FWHM $1/\pi T_2^*$")
ax[1, 0].set_xlabel(r"$f - f_p$ (Hz)")
ax[1, 0].set_ylabel("normalised power")
ax[1, 0].set_title("Line shape: width set by $T_2^*$, centre known far better")
ax[1, 0].legend(fontsize=8)

ax[1, 1].hist((f_est - F_TRUE) * 1e3, bins=20, density=True, alpha=0.6, label=f"{N_TRIALS} simulated shots")
xx = np.linspace(-4, 4, 200) * crb_f * 1e3
ax[1, 1].plot(xx, np.exp(-xx**2 / (2 * (crb_f * 1e3) ** 2)) / (np.sqrt(2 * np.pi) * crb_f * 1e3), "k-",
              label=f"Cramér-Rao: {crb_f * 1e3:.2f} mHz = {crb_b:.2f} nT")
ax[1, 1].set_xlabel("frequency error (mHz)")
ax[1, 1].set_ylabel("probability density (1/mHz)")
ax[1, 1].set_title("Precision of one shot")
ax[1, 1].legend(fontsize=8)

fig.tight_layout()
fig.savefig(FIG / "proton_precession_earth_field.png", dpi=150, bbox_inches="tight")
print(f"\nSaved {FIG / 'proton_precession_earth_field.png'}")
print("All checks passed.")
