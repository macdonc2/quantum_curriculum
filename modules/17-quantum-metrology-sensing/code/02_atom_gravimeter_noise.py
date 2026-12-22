# %% [markdown]
# # Module 17, script 02: a light-pulse atom gravimeter, shot by shot
#
# Fringes of a three-pulse rubidium-87 interferometer, its response to vibration,
# quantum projection noise, and the sensitivity in microGal per root hertz that
# results. One simulated day of data with an Earth tide is analysed with the
# Allan deviation.

# %%
"""Atom-gravimeter phase, sensitivity function, noise and Allan deviation.

What it computes
----------------
1. The interferometer phase phi_1 - 2 phi_2 + phi_3 (README eq. 5.3) for atoms on
   free-fall trajectories with arbitrary initial position and velocity, with the
   Raman frequency difference chirped at a rate alpha. It must equal
   (k_eff g - 2 pi alpha) T^2 (eq. 5.4), independent of the initial conditions.
2. The response to acceleration of the reference mirror. The phase is
   k_eff * integral of w(t) a(t) dt with a triangular weight w (eq. 5.6); this is
   checked against the second difference of the doubly integrated acceleration for a
   random record. The modulus of the Fourier transform of w must equal
   4 sin^2(omega T/2)/omega^2 (eq. 5.7). For white acceleration noise of one-sided
   spectral density S_a the phase variance must be k_eff^2 S_a T^3/3 (eq. 5.8),
   checked by Monte Carlo.
3. One day of gravity measurements at 1.85 shots per second: binomial detection
   noise of N atoms (quantum projection noise, eq. 5.5), white vibration noise, a
   narrow-band microseism and a tidal signal. Gravity is estimated shot by shot at
   mid-fringe.
4. The Allan deviation (eq. 8.1) of the residuals. At long averaging times it must
   follow sigma_1 sqrt(T_c/tau) with sigma_1 the single-shot noise, which gives the
   sensitivity in microGal per root hertz.

Parameters are those of a compact field instrument of the kind described by
Menoret et al. (2018): T = 60 ms, 1.85 Hz cycle rate. Atom number, contrast and
vibration level are illustrative choices that reproduce the order of magnitude of
the published sensitivity (about 50 microGal per root hertz).

Units: SI throughout; 1 microGal = 1e-8 m/s^2.

What to expect
--------------
All assertions pass. figures/atom_gravimeter.png has four panels: (a) fringes
against chirp rate for three values of T, (b) the acceleration transfer function,
(c) a day of data with the tide, (d) the Allan deviation.
"""
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import constants as C

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)
rng = np.random.default_rng(1702)

uGal = 1e-8  # one microGal in m/s^2

# %% [markdown]
# ## 1. The phase of the three-pulse interferometer

# %%
lam = 780.241e-9  # wavelength of the rubidium-87 D2 line, m
m_Rb = 86.909180520 * C.atomic_mass  # mass of rubidium-87, kg
k_eff = 4 * np.pi / lam  # effective wavevector of counter-propagating Raman beams, rad/m
v_rec = C.hbar * k_eff / m_Rb  # velocity change in a Raman transition, m/s
g0 = 9.805000  # local gravity used in the simulation, m/s^2
alpha0 = k_eff * g0 / (2 * np.pi)  # chirp rate that nulls the phase, Hz/s

print("1. Rubidium-87 gravimeter")
print(f"   k_eff = {k_eff:.5e} rad/m, two-photon recoil velocity = {v_rec*1e3:.3f} mm/s")
print(f"   chirp rate compensating gravity, k_eff g / 2 pi = {alpha0/1e6:.4f} MHz/s")


def laser_phase(t, zeta, alpha):
    """Raman laser phase (rad) seen by an atom that has fallen a distance zeta (m) at
    time t (s), for a frequency difference chirped at alpha (Hz/s)."""
    return k_eff * zeta - np.pi * alpha * t**2


def interferometer_phase(T, g, alpha, zeta0=0.0, v0=0.0):
    """phi_1 - 2 phi_2 + phi_3 for a free-fall trajectory zeta(t) = zeta0 + v0 t + g t^2/2
    (zeta measured downwards, along k_eff). README eq. (5.3)."""
    t = np.array([0.0, T, 2 * T])
    zeta = zeta0 + v0 * t + 0.5 * g * t**2
    ph = laser_phase(t, zeta, alpha)
    return ph[0] - 2 * ph[1] + ph[2]


T_int = 0.060  # time between pulses, s
for zeta0, v0 in ((0.0, 0.0), (0.013, -0.7), (-0.2, 3.1)):
    for alpha in (0.0, alpha0, 0.999 * alpha0):
        num = interferometer_phase(T_int, g0, alpha, zeta0, v0)
        ana = (k_eff * g0 - 2 * np.pi * alpha) * T_int**2  # eq. (5.4)
        assert abs(num - ana) < 1e-6 * max(1.0, abs(ana))
print(f"   k_eff g T^2 at T = {T_int*1e3:.0f} ms: {k_eff*g0*T_int**2:.6e} rad"
      f" = {k_eff*g0*T_int**2/(2*np.pi):.1f} fringes; independent of launch position and velocity")
scale = k_eff * T_int**2  # scale factor, rad per (m/s^2)
print(f"   scale factor k_eff T^2 = {scale:.4e} rad/(m/s^2) = {scale*uGal*1e3:.4f} mrad per microGal")

# Fringes against chirp rate for three interrogation times (panel a).
contrast = 0.40  # fringe contrast (dimensionless)
dalpha = np.linspace(-1500, 1500, 1201)  # chirp-rate offset from alpha0, Hz/s
T_list = (0.020, 0.040, 0.060)  # s
fringes = {T: 0.5 * (1 - contrast * np.cos(np.array([interferometer_phase(T, g0, alpha0 + d) for d in dalpha])))
           for T in T_list}
for T in T_list:  # the dark fringe at alpha0 is common to all T
    assert np.isclose(fringes[T][600], 0.5 * (1 - contrast), atol=1e-9)

# %% [markdown]
# ## 2. Response to vibration: the sensitivity function


# %%
def weight(t, T):
    """Acceleration weight function w(t) (s): a triangle of height T on (0, 2T). Eq. (5.6)."""
    return np.where(t < T, t, 2 * T - t) * ((t >= 0) & (t <= 2 * T))


dt = 1e-4  # sampling interval of the simulated acceleration record, s
t_rec = (np.arange(int(round(2 * T_int / dt))) + 0.5) * dt  # mid-points of the samples, s
n_T = len(t_rec) // 2  # samples per interval T

# (i) second difference of position against the weighted integral, one random record
a_rec = rng.normal(0.0, 1e-5, len(t_rec))  # acceleration of the mirror, m/s^2
v_rec_series = np.concatenate(([0.0], np.cumsum(a_rec) * dt))  # velocity at sample edges, m/s
x_edges = np.concatenate(([0.0], np.cumsum(0.5 * (v_rec_series[1:] + v_rec_series[:-1])) * dt))  # position, m
second_diff = x_edges[0] - 2 * x_edges[n_T] + x_edges[2 * n_T]
weighted = np.sum(weight(t_rec, T_int) * a_rec) * dt
print("2. Sensitivity function")
print(f"   second difference of mirror position {second_diff:.6e} m; weighted integral {weighted:.6e} m")
assert np.isclose(second_diff, weighted, rtol=1e-9)

# (ii) transfer function
f_tf = np.logspace(-1, 2.2, 400)  # vibration frequency, Hz
om = 2 * np.pi * f_tf
t_fine = (np.arange(24000) + 0.5) * (2 * T_int / 24000)
H_num = np.array([abs(np.sum(weight(t_fine, T_int) * np.exp(1j * w * t_fine)) * (2 * T_int / 24000)) for w in om])
H_ana = 4 * np.sin(om * T_int / 2) ** 2 / om**2  # eq. (5.7), s^2
assert np.allclose(H_num, H_ana, rtol=2e-4, atol=1e-9)
assert np.isclose(H_ana[0], T_int**2, rtol=2e-3)  # low-frequency limit: phase = k_eff a T^2
print(f"   |H(f)| -> T^2 at low frequency: {H_ana[0]:.5e} s^2 (T^2 = {T_int**2:.5e}); zeros at f = n/T = {1/T_int:.2f} Hz, ...")

# (iii) white acceleration noise
S_a = (2.5e-7) ** 2  # one-sided spectral density of residual mirror acceleration, (m/s^2)^2/Hz
n_mc = 6000  # Monte Carlo realisations
a_white = rng.normal(0.0, np.sqrt(S_a / (2 * dt)), (n_mc, len(t_rec)))  # samples of band-limited white noise
phase_mc = k_eff * (a_white @ weight(t_rec, T_int)) * dt  # rad
var_formula = k_eff**2 * S_a * T_int**3 / 3  # eq. (5.8), rad^2
print(f"   white noise sqrt(S_a) = {np.sqrt(S_a):.2e} m/s^2/rtHz: phase variance Monte Carlo {phase_mc.var():.4e},"
      f" k^2 S_a T^3/3 = {var_formula:.4e} rad^2")
assert abs(phase_mc.var() / var_formula - 1) < 0.08
sig_vib_shot = np.sqrt(S_a / (3 * T_int))  # equivalent single-shot gravity noise, m/s^2
print(f"   single-shot gravity noise from vibration, sqrt(S_a/3T) = {sig_vib_shot/uGal:.1f} microGal")

# %% [markdown]
# ## 3. One day of measurements

# %%
N_at = 200_000  # atoms detected per shot (dimensionless)
T_c = 1 / 1.85  # cycle time, s
n_shots = int(86400 / T_c)  # shots in one day
t_shot = np.arange(n_shots) * T_c  # time of each shot, s

# Tide: three constituents with illustrative mid-latitude amplitudes.
tide_terms = ((12.4206012, 60.0, 0.3), (25.8193417, 30.0, 1.1), (23.9344696, 40.0, 2.0))  # period h, amplitude microGal, phase rad
tide = sum(A * uGal * np.cos(2 * np.pi * t_shot / (P * 3600) + ph) for P, A, ph in tide_terms)  # m/s^2
g_true = g0 + tide

# Microseism: a narrow-band Gaussian process built from 60 sinusoids between 0.12 and 0.30 Hz.
# For a sinusoid the three-pulse phase is exact: k_eff * |H(omega)| * a(t + T).
a_ms_rms = 3e-7  # rms microseismic acceleration, m/s^2
f_ms = rng.uniform(0.12, 0.30, 60)  # Hz
ph_ms = rng.uniform(0, 2 * np.pi, 60)
amp_ms = a_ms_rms * np.sqrt(2 / 60)  # amplitude of each component, m/s^2
phase_ms = np.zeros(n_shots)
for f, ph in zip(f_ms, ph_ms):
    w = 2 * np.pi * f
    phase_ms += k_eff * amp_ms * (4 * np.sin(w * T_int / 2) ** 2 / w**2) * np.cos(w * (t_shot + T_int) + ph)

phase_vib = rng.normal(0.0, np.sqrt(var_formula), n_shots)  # white vibration noise, independent between shots, rad
side = np.where(np.arange(n_shots) % 2 == 0, 1.0, -1.0)  # alternate sides of the fringe
delta = scale * (g_true - g0) + phase_vib + phase_ms  # phase away from the null at alpha0, rad
P_exc = 0.5 * (1 + side * contrast * np.sin(delta))  # mid-fringe: total phase = delta + side * pi/2
n_exc = rng.binomial(N_at, P_exc)  # detected atoms in the upper state: quantum projection noise
delta_hat = np.arcsin(np.clip(side * (2 * n_exc / N_at - 1) / contrast, -1, 1))  # estimated phase, rad
g_hat = g0 + delta_hat / scale  # gravity estimate from each shot, m/s^2

sig_qpn_shot = 1 / (contrast * np.sqrt(N_at) * scale)  # eq. (5.5), m/s^2
sig_ms_shot = np.std(phase_ms) / scale
sig_white_shot = np.hypot(sig_qpn_shot, sig_vib_shot)
resid = g_hat - g_true
print("3. One simulated day")
print(f"   shots: {n_shots}; per-shot noise: projection {sig_qpn_shot/uGal:.2f}, white vibration {sig_vib_shot/uGal:.1f},"
      f" microseism {sig_ms_shot/uGal:.1f} microGal; observed scatter {resid.std()/uGal:.1f} microGal")
assert abs(resid.std() / np.sqrt(sig_white_shot**2 + sig_ms_shot**2) - 1) < 0.03
print(f"   sensitivity: projection noise alone {sig_qpn_shot*np.sqrt(T_c)/uGal:.2f} microGal/rtHz;"
      f" with white vibration {sig_white_shot*np.sqrt(T_c)/uGal:.1f} microGal/rtHz")
print(f"   mean of (estimate - truth) over the day: {resid.mean()/uGal:+.3f} microGal"
      f" (expected standard error {sig_white_shot/np.sqrt(n_shots)/uGal:.3f})")
assert abs(resid.mean()) < 5 * sig_white_shot / np.sqrt(n_shots)

n_bin = int(600 / T_c)  # shots in a ten-minute average
n_full = (n_shots // n_bin) * n_bin
g_binned = g_hat[:n_full].reshape(-1, n_bin).mean(axis=1)
t_binned = t_shot[:n_full].reshape(-1, n_bin).mean(axis=1)
tide_binned = tide[:n_full].reshape(-1, n_bin).mean(axis=1)
rms_10min = np.std(g_binned - g0 - tide_binned)
print(f"   ten-minute averages: rms deviation from the tide {rms_10min/uGal:.2f} microGal"
      f" (white-noise prediction {sig_white_shot/np.sqrt(n_bin)/uGal:.2f})")
assert rms_10min < 1.4 * sig_white_shot / np.sqrt(n_bin)

# %% [markdown]
# ## 4. Allan deviation of the residuals


# %%
def allan_deviation(y, m_list):
    """Overlapping Allan deviation (README eq. 8.1) of equally spaced samples y for
    averaging factors m (averaging time m * sample interval). Same units as y."""
    x = np.concatenate(([0.0], np.cumsum(y)))  # running sum
    out = []
    for m in m_list:
        d = x[2 * m:] - 2 * x[m:-m] + x[:-2 * m]
        out.append(np.sqrt(0.5 * np.mean(d**2)) / m)
    return np.array(out)


m_list = np.unique(np.round(np.logspace(0, np.log10(n_shots / 8), 40)).astype(int))
tau = m_list * T_c  # averaging time, s
adev = allan_deviation(resid, m_list)
adev_white = sig_white_shot * np.sqrt(T_c / tau)  # white-noise prediction
adev_qpn = sig_qpn_shot * np.sqrt(T_c / tau)
long = (tau > 100) & (tau < 3000)
ratio = adev[long] / adev_white[long]
print("4. Allan deviation of g")
print(f"   ratio to sigma_1 sqrt(T_c/tau) for 100 s < tau < 3000 s: mean {ratio.mean():.3f}, range {ratio.min():.3f} to {ratio.max():.3f}")
assert np.all(np.abs(ratio - 1) < 0.2)
tau_1uGal = T_c * (sig_white_shot / uGal) ** 2  # averaging time to reach 1 microGal, s
print(f"   averaging time to reach 1 microGal: {tau_1uGal:.0f} s = {tau_1uGal/60:.0f} min")
adev_raw = allan_deviation(g_hat - g0, m_list)  # without removing the tide

# %% [markdown]
# ## Figure

# %%
fig, ax = plt.subplots(2, 2, figsize=(11.5, 8.4))

a = ax[0, 0]
for T in T_list:
    a.plot(dalpha, fringes[T], label=f"T = {T*1e3:.0f} ms")
a.axvline(0, color="k", lw=0.6)
a.set_xlabel(r"chirp rate $\alpha-k_{\rm eff}g/2\pi$ (Hz/s)")
a.set_ylabel("probability of the upper state")
a.set_title("(a) The fringe common to all T locates g")
a.legend(fontsize=8)

a = ax[0, 1]
a.loglog(f_tf, H_num / T_int**2, lw=2.5, color="C1", label="numerical Fourier transform of $w(t)$")
a.loglog(f_tf, H_ana / T_int**2, "k--", lw=1, label=r"$4\sin^2(\omega T/2)/\omega^2T^2$")
a.set_ylim(1e-5, 2)
a.set_xlabel("vibration frequency (Hz)")
a.set_ylabel(r"$|H(\omega)|/T^2$")
a.set_title(f"(b) Response to mirror acceleration, T = {T_int*1e3:.0f} ms")
a.legend(fontsize=8)

a = ax[1, 0]
step = 40
a.plot(t_shot[::step] / 3600, (g_hat[::step] - g0) / uGal, ".", ms=1.5, color="0.7", label="single shots (1 in 40)")
a.plot(t_binned / 3600, (g_binned - g0) / uGal, "o", ms=3, color="C0", label="10 min averages")
a.plot(t_shot[::200] / 3600, tide[::200] / uGal, "k-", lw=1, label="tide put in")
a.set_ylim(-260, 260)
a.set_xlabel("time (h)")
a.set_ylabel(r"$g-g_0$ ($\mu$Gal)")
a.set_title("(c) One day of data")
a.legend(fontsize=8, loc="upper right")

a = ax[1, 1]
a.loglog(tau, adev / uGal, "o", ms=4, label="simulated, tide removed")
a.loglog(tau, adev_raw / uGal, "x", ms=4, color="C3", label="simulated, tide left in")
a.loglog(tau, adev_white / uGal, "k-", lw=1, label="projection + white vibration")
a.loglog(tau, adev_qpn / uGal, "k:", lw=1, label="projection noise alone")
a.axhline(1.0, color="gray", lw=0.6)
a.set_xlabel(r"averaging time $\tau$ (s)")
a.set_ylabel(r"Allan deviation of $g$ ($\mu$Gal)")
a.set_title("(d) Averaging down")
a.legend(fontsize=8)

fig.tight_layout()
fig.savefig(FIG / "atom_gravimeter.png", dpi=150, bbox_inches="tight")
print("figure saved:", FIG / "atom_gravimeter.png")
