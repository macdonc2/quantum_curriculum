# %% [markdown]
# # Module 17, script 04: clock stability, the Allan deviation, and clocks as height meters
#
# The Allan deviation of the standard noise types, the projection-noise limit of a
# Ramsey clock, the gravitational redshift in geodetic units, and a simulated
# comparison of two optical clocks read as a measurement of height.

# %%
"""Allan deviation, quantum-projection-noise-limited clocks and chronometric levelling.

What it computes
----------------
1. The overlapping Allan deviation (README eq. 8.1) of simulated white frequency
   noise, flicker frequency noise and random-walk frequency noise, against the
   closed forms sigma_y^2 = sigma_0^2 / m, 2 ln2 h_-1, and sigma_w^2 (2 m^2 + 1)/(6 m)
   (m = averaging factor).
2. A Ramsey clock operated at mid-fringe with N atoms per cycle. The simulated
   Allan deviation must follow eq. (8.2),
   sigma_y(tau) = [1/(2 pi nu_0 T C)] sqrt(T_c/(N tau)).
   Evaluated for a caesium fountain and a strontium optical lattice clock.
3. The gravitational redshift (eq. 8.3) per metre of height, the height equivalent
   of a fractional frequency of 1e-18, and the shift over 450 m at the strontium
   clock frequency.
4. The degree-2 tidal potential of the Moon and the Sun, checked against the exact
   tide-generating potential, and the fractional frequency change of a clock on
   the deforming Earth, (1 + k_2 - h_2) W_2 / c^2.
5. A day-long comparison of two optical clocks, each with white frequency noise of
   1e-16 at one second and a flicker floor. One clock stands 12.0 cm above the
   other and is raised by a further 3.0 cm half-way through. The height difference
   and the step are recovered from the frequency ratio, with uncertainties that must
   agree with the white-noise prediction. The Allan deviation of the pair is
   checked against sqrt(2) [sigma_1^2/tau + floor^2]^(1/2) for tau < 300 s.

Units: SI. Fractional frequencies are dimensionless.

What to expect
--------------
All assertions pass. figures/clocks_allan.png has four panels.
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
rng = np.random.default_rng(1704)

# %% [markdown]
# ## 1. The Allan deviation of three noise types


# %%
def allan_deviation(y, m_list):
    """Overlapping Allan deviation, README eq. (8.1), of equally spaced fractional-frequency
    samples y, for averaging factors m (averaging time m * sample interval)."""
    x = np.concatenate(([0.0], np.cumsum(y)))  # running sum (proportional to the time error)
    out = []
    for m in m_list:
        d = x[2 * m:] - 2 * x[m:-m] + x[:-2 * m]
        out.append(np.sqrt(0.5 * np.mean(d**2)) / m)
    return np.array(out)


def noise_from_psd(psd_one_sided, n, fs):
    """Gaussian time series of length n, sampled at fs (Hz), with the given one-sided
    power spectral density (a function of frequency in Hz, units^2/Hz)."""
    f = np.fft.rfftfreq(n, 1 / fs)
    S = np.zeros_like(f)
    S[1:] = psd_one_sided(f[1:])
    Y = np.sqrt(S * n * fs / 2) * (rng.normal(size=len(f)) + 1j * rng.normal(size=len(f))) / np.sqrt(2)
    return np.fft.irfft(Y, n)


n = 2**18  # samples
tau0 = 1.0  # sample interval, s
m_list = np.unique(np.round(np.logspace(0, np.log10(n / 16), 30)).astype(int))
tau = m_list * tau0

sig0 = 1e-16  # white frequency noise: standard deviation of one-second averages
y_white = rng.normal(0, sig0, n)
ad_white = allan_deviation(y_white, m_list)
ad_white_th = sig0 / np.sqrt(m_list)

h_m1 = (3e-18) ** 2 / (2 * np.log(2))  # flicker coefficient for a floor of 3e-18, S_y = h_-1 / f
y_flicker = noise_from_psd(lambda f: h_m1 / f, n, 1 / tau0)
ad_flicker = allan_deviation(y_flicker, m_list)
ad_flicker_th = np.sqrt(2 * np.log(2) * h_m1) * np.ones(len(m_list))

sig_w = 2e-19  # random-walk frequency noise: standard deviation of the step per sample
y_rw = np.cumsum(rng.normal(0, sig_w, n))
ad_rw = allan_deviation(y_rw, m_list)
ad_rw_th = sig_w * np.sqrt((2 * m_list**2 + 1) / (6 * m_list))

sel = m_list <= n // 256  # averaging factors with enough independent samples for a tight test
print("1. Allan deviation of simulated noise against closed forms (ratio simulated/analytic)")
for name, ad, th, tol in (("white FM", ad_white, ad_white_th, 0.05), ("flicker FM", ad_flicker, ad_flicker_th, 0.25),
                          ("random-walk FM", ad_rw, ad_rw_th, 0.12)):
    ratio = ad[sel] / th[sel]
    use = slice(4, None) if name == "flicker FM" else slice(None)  # the flicker value holds for m >> 1
    print(f"   {name:15s}: ratio between {ratio[use].min():.3f} and {ratio[use].max():.3f}")
    assert np.all(np.abs(ratio[use] - 1) < tol)
slope_white = np.polyfit(np.log(tau[sel]), np.log(ad_white[sel]), 1)[0]
slope_rw = np.polyfit(np.log(tau[sel][3:]), np.log(ad_rw[sel][3:]), 1)[0]
print(f"   log-log slopes: white {slope_white:+.3f} (-1/2), random walk {slope_rw:+.3f} (+1/2)")
assert abs(slope_white + 0.5) < 0.03 and abs(slope_rw - 0.5) < 0.06

# %% [markdown]
# ## 2. The projection-noise limit of a Ramsey clock


# %%
def ramsey_clock(nu0, T, T_c, N, contrast, n_cycles):
    """Simulate n_cycles interrogations at mid-fringe of a perfect oscillator and return
    the fractional-frequency estimates. The excitation probability is
    P = (1 + s C sin(2 pi dnu T))/2 with s = +-1 the side of the fringe; here dnu = 0."""
    side = np.where(np.arange(n_cycles) % 2 == 0, 1.0, -1.0)
    counts = rng.binomial(N, 0.5, n_cycles)  # projection noise at P = 1/2
    dnu_hat = side * (2 * counts / N - 1) / (contrast * 2 * np.pi * T)  # linearised estimate, Hz
    return dnu_hat / nu0


def qpn_stability(nu0, T, T_c, N, contrast, tau):
    """README eq. (8.2)."""
    return np.sqrt(T_c / (N * tau)) / (2 * np.pi * nu0 * T * contrast)


nu_Cs = 9_192_631_770.0  # caesium hyperfine frequency (exact, defines the SI second), Hz
nu_Sr = 429_228_004_229_873.0  # strontium-87 clock transition, Hz
clocks = {
    "Cs fountain": dict(nu0=nu_Cs, T=0.5, T_c=1.5, N=1_000_000, contrast=1.0),
    "Sr lattice": dict(nu0=nu_Sr, T=0.5, T_c=1.0, N=10_000, contrast=1.0),
}
print("2. Projection-noise-limited stability, eq. (8.2)")
clock_adev = {}
for name, p in clocks.items():
    y = ramsey_clock(n_cycles=400_000, **p)
    mm = np.unique(np.round(np.logspace(0, 3.0, 18)).astype(int))
    ad = allan_deviation(y, mm)
    th = qpn_stability(tau=mm * p["T_c"], **p)
    clock_adev[name] = (mm * p["T_c"], ad, th)
    q = p["nu0"] * 2 * p["T"]  # line Q for a fringe of full width 1/(2T)
    print(f"   {name:12s}: line Q = {q:.2e}; sigma_y(1 s) = {qpn_stability(tau=1.0, **p):.2e};"
          f" simulated/analytic between {np.min(ad/th):.3f} and {np.max(ad/th):.3f}")
    assert np.all(np.abs(ad / th - 1) < 0.08)

# %% [markdown]
# ## 3. The gravitational redshift in geodetic units

# %%
g_n = 9.80665  # standard gravity, m/s^2
shift_per_m = g_n / C.c**2  # fractional frequency per metre of height, 1/m
print("3. Gravitational redshift")
print(f"   g/c^2 = {shift_per_m:.4e} per metre; 1e-18 corresponds to {1e-18/shift_per_m*100:.3f} cm;"
      f" 1 cm to {shift_per_m*0.01:.3e}")
print(f"   geopotential difference for 1e-18: {1e-18*C.c**2:.4f} m^2/s^2")
dh_tower = 450.0  # height difference, m
print(f"   {dh_tower:.0f} m: fractional shift {shift_per_m*dh_tower:.3e} = {shift_per_m*dh_tower*nu_Sr:.2f} Hz at the Sr frequency")
print(f"   0.33 m: {shift_per_m*0.33:.2e};  1 mm: {shift_per_m*1e-3:.2e}")
assert np.isclose(1e-18 / shift_per_m, 0.009165, rtol=1e-3)

# %% [markdown]
# ## 4. Tides seen by a clock

# %%
GM_moon = 4.9028e12  # m^3/s^2
GM_sun = 1.32712e20  # m^3/s^2
d_moon = 3.844e8  # mean Earth-Moon distance, m
d_sun = 1.495979e11  # mean Earth-Sun distance, m
R_E = 6.371e6  # mean Earth radius, m
h2, k2 = 0.61, 0.30  # degree-2 Love numbers (rounded)
print("4. Degree-2 tidal potential W_2 = (GM R^2/d^3) P_2(cos psi)")
total_pp = 0.0
psi_grid = np.linspace(0, np.pi, 1801)  # angular distance from the sub-body point, rad
for body, GM, d in (("Moon", GM_moon, d_moon), ("Sun", GM_sun, d_sun)):
    amp = GM * R_E**2 / d**3  # value at the sub-body point, m^2/s^2
    pp = 1.5 * amp  # P_2 ranges from -1/2 to 1
    # The degree-2 term against the exact tide-generating potential
    # GM [1/|r - d| - 1/d - R cos(psi)/d^2]; they differ by terms of relative order R/d.
    exact = GM * (1 / np.sqrt(R_E**2 + d**2 - 2 * R_E * d * np.cos(psi_grid)) - 1 / d - R_E * np.cos(psi_grid) / d**2)
    assert abs(np.ptp(exact) / pp - 1) < 3 * R_E / d
    total_pp += pp
    print(f"   {body}: GM R^2/d^3 = {amp:.3f} m^2/s^2; peak-to-peak {pp:.3f} m^2/s^2"
          f" -> rigid-Earth clock shift {pp/C.c**2:.2e}; equilibrium tide height {pp/g_n*100:.1f} cm")
factor = 1 + k2 - h2
print(f"   on the deforming Earth the potential at a surface clock changes by (1 + k2 - h2) = {factor:.2f} of this:"
      f" up to {factor*total_pp/C.c**2:.1e} peak to peak at spring tide, relative to the geocentre")
assert 2e-17 < factor * total_pp / C.c**2 < 8e-17
# README worked example 4: 3.5 and 1.6 m^2/s^2 for Moon and Sun, 6e-17 peak to peak
assert np.isclose(GM_moon * R_E**2 / d_moon**3, 3.50, rtol=0.01) and np.isclose(GM_sun * R_E**2 / d_sun**3, 1.61, rtol=0.01)
assert np.isclose(factor * total_pp / C.c**2, 5.9e-17, rtol=0.02)

# %% [markdown]
# ## 5. Two clocks as a levelling instrument

# %%
n_day = 86_400  # one-second samples in a day
sig_clock = 1e-16  # white frequency noise of each clock at 1 s
floor = 3e-19  # flicker floor of each clock
dh0, dh_step = 0.120, 0.030  # initial height difference and later step, m
t = np.arange(n_day) * 1.0  # s
height = dh0 + dh_step * (t >= n_day / 2)  # true height difference, m


def clock_noise():
    return rng.normal(0, sig_clock, n_day) + noise_from_psd(lambda f: floor**2 / (2 * np.log(2)) / f, n_day, 1.0)


# fractional frequency difference (upper clock minus lower clock)
y_diff = shift_per_m * height + clock_noise() - clock_noise()
h_est = y_diff / shift_per_m  # each one-second sample read as a height, m

half = n_day // 2
h1, h2_ = h_est[:half].mean(), h_est[half:].mean()
sig_half = np.sqrt(2) * sig_clock / np.sqrt(half) / shift_per_m  # white-noise standard error of each half-day mean, m
sig_floor = np.sqrt(2) * floor / shift_per_m  # height equivalent of the flicker floor of the pair, m
print("5. Chronometric levelling with two clocks of 1e-16/sqrt(tau)")
print(f"   single one-second sample: {np.sqrt(2)*sig_clock/shift_per_m:.2f} m rms")
print(f"   first half-day:  {h1*100:.2f} cm (true {dh0*100:.2f});  second: {h2_*100:.2f} cm (true {(dh0+dh_step)*100:.2f})")
print(f"   white-noise standard error of each mean: {sig_half*100:.2f} cm; flicker floor of the pair: {sig_floor*100:.2f} cm")
print(f"   step: {100*(h2_-h1):.2f} cm (true {dh_step*100:.2f}), white-noise uncertainty {np.sqrt(2)*sig_half*100:.2f} cm")
tol = 4 * np.hypot(sig_half, sig_floor)
assert abs(h1 - dh0) < tol and abs(h2_ - dh0 - dh_step) < tol
assert abs((h2_ - h1) - dh_step) < np.sqrt(2) * tol
tau_1cm = 2 * (sig_clock / (shift_per_m * 0.01)) ** 2  # averaging time for 1 cm with this pair, s
print(f"   averaging time for a 1 cm (one-sigma) height difference: {tau_1cm:.0f} s = {tau_1cm/3600:.1f} h")

ad_pair = allan_deviation(y_diff - shift_per_m * height, m_list[m_list < n_day // 8])
tau_pair = m_list[m_list < n_day // 8] * 1.0
ad_pair_th = np.sqrt(2) * np.hypot(sig_clock / np.sqrt(tau_pair), floor)
short = tau_pair < 300
assert np.all(np.abs(ad_pair[short] / ad_pair_th[short] - 1) < 0.06)

n_bin = 7200  # two-hour bins
h_binned = h_est[: (n_day // n_bin) * n_bin].reshape(-1, n_bin).mean(axis=1)
t_binned = t[: (n_day // n_bin) * n_bin].reshape(-1, n_bin).mean(axis=1)

# %% [markdown]
# ## Figure

# %%
fig, ax = plt.subplots(2, 2, figsize=(11.5, 8.4))

a = ax[0, 0]
for name, ad, th, col in (("white FM", ad_white, ad_white_th, "C0"), ("flicker FM", ad_flicker, ad_flicker_th, "C1"),
                          ("random-walk FM", ad_rw, ad_rw_th, "C2")):
    a.loglog(tau, ad, "o", ms=3.5, color=col, label=name)
    a.loglog(tau, th, "-", lw=1, color=col)
a.set_xlabel(r"averaging time $\tau$ (s)")
a.set_ylabel(r"Allan deviation $\sigma_y(\tau)$")
a.set_title("(a) Noise types (lines: closed forms)")
a.legend(fontsize=8)

a = ax[0, 1]
for (name, (tt, ad, th)), col in zip(clock_adev.items(), ("C4", "C3")):
    a.loglog(tt, ad, "o", ms=3.5, color=col, label=name + ", simulated")
    a.loglog(tt, th, "-", lw=1, color=col, label="eq. (8.2)")
a.set_xlabel(r"averaging time $\tau$ (s)")
a.set_ylabel(r"$\sigma_y(\tau)$")
a.set_title("(b) Projection-noise limit of a Ramsey clock")
a.legend(fontsize=8)

a = ax[1, 0]
a.plot(t_binned / 3600, h_binned * 100, "o", ms=4, label="2 h averages")
a.plot(t / 3600, height * 100, "k-", lw=1, label="true height difference")
err_bin = np.sqrt(2) * sig_clock / np.sqrt(n_bin) / shift_per_m * 100
a.fill_between(t / 3600, height * 100 - err_bin, height * 100 + err_bin, color="0.85", label=r"$\pm1\sigma$ per bin")
a.set_xlabel("time (h)")
a.set_ylabel("height difference from the redshift (cm)")
a.set_title("(c) A 3 cm step seen by two clocks")
a.legend(fontsize=8, loc="upper left")

a = ax[1, 1]
tt = np.logspace(0, 6, 100)
for s1, col in ((1e-15, "C0"), (1e-16, "C1"), (1e-17, "C2")):
    a.loglog(tt, np.sqrt(2) * s1 / np.sqrt(tt) / shift_per_m * 100, color=col,
             label=rf"$\sigma_y = {s1:.0e}/\sqrt{{\tau}}$ per clock")
a.loglog(tau_pair, ad_pair / shift_per_m * 100, "k.", ms=4, label="simulated pair (with flicker floor)")
a.loglog(tt, np.sqrt(2) * np.hypot(sig_clock / np.sqrt(tt), floor) / shift_per_m * 100, "k--", lw=1,
         label="white noise + flicker floor of the simulated pair")
a.axhline(1.0, color="gray", lw=0.8)
a.text(1.5, 1.2, "1 cm", color="gray", fontsize=8)
a.set_ylim(1e-2, 1e4)
a.set_xlabel(r"averaging time $\tau$ (s)")
a.set_ylabel("height resolution (cm)")
a.set_title("(d) Height resolution of a clock pair")
a.legend(fontsize=8)

fig.tight_layout()
fig.savefig(FIG / "clocks_allan.png", dpi=150, bbox_inches="tight")
print("figure saved:", FIG / "clocks_allan.png")
