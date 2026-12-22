# %% [markdown]
# # The electron double slit, one detection at a time
#
# Module 01, script 3. Propagates an electron through two slits with the free
# propagator (README eq. 8.2), then draws individual detection events from the
# Born-rule density (README eq. 6.1) and watches the fringes build up.

# %%
"""
Single-electron double-slit interference with the parameters of Bach, Pope,
Liou and Batelaan, New J. Phys. 15, 033018 (2013): 600 eV electrons, two slits
62 nm wide with 272 nm centre-to-centre separation.

Equations
---------
Transverse wavefunction a distance L behind the slits (paraxial; t = L/v), from
the free propagator, README eq. (8.2), written with t = L/v:

    psi(x, L) = (i lambda L)^(-1/2) * integral psi(x', 0) exp(i pi (x - x')^2 / (lambda L)) dx'

Far field (Fraunhofer limit, README eq. 8.5), for slit width a, separation d:

    P(x) = (2a / lambda L) cos^2(pi d x / lambda L) sinc^2(pi a x / lambda L)

Each electron is detected at one point, drawn from P(x) (Born rule).

The slit-to-detector distance is not given in the paper (the pattern was
magnified with an electrostatic lens); L = 0.24 m is our choice. The pattern
depends on x and L only through x / (lambda L) in the far field.

Self-checks (asserted)
----------------------
1. The numerically evaluated Fresnel integral at L = 0.24 m agrees with the
   analytic Fraunhofer formula, and the Fraunhofer density integrates to 1.
2. Probability is conserved by propagation: the norm inside a finite detector
   window in the near field is 1 to within the weight of the 1/x^2 diffraction
   tails outside the window (under 1 per cent).
3. The interference term integrates to zero: interference moves probability
   around but creates none.
4. A histogram of 200,000 sampled detections is statistically consistent with
   P(x) (chi-squared test; this tests the sampler, since the events are drawn
   from P), and the fringe period recovered from the events alone, by a
   Fourier transform of the histogram, equals lambda L / d.
"""
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import constants as C
from scipy.integrate import cumulative_trapezoid
from scipy.stats import chi2 as chi2_dist

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)
rng = np.random.default_rng(1927)  # seeded: Davisson and Germer's year

# %% [markdown]
# ## Parameters

# %%
E_kin = 600.0 * C.e  # electron kinetic energy, J
mc2 = C.m_e * C.c**2  # electron rest energy, J
p = np.sqrt(2 * C.m_e * E_kin * (1 + E_kin / (2 * mc2)))  # relativistic momentum, kg m/s
lam = C.h / p  # de Broglie wavelength, m
v = p / (C.m_e * (1 + E_kin / mc2))  # velocity, m/s
a = 62e-9  # slit width, m
d = 272e-9  # slit centre-to-centre separation, m
L = 0.24  # slit-to-detector distance, m (assumed, see docstring)
fringe = lam * L / d  # far-field fringe period, m
envelope = lam * L / a  # first zero of the single-slit envelope, m

print("--- parameters ---")
print(f"de Broglie wavelength {lam * 1e12:.2f} pm, velocity {v:.3e} m/s = {v / C.c:.4f} c")
print(f"time of flight over L: {L / v * 1e9:.1f} ns; at 1 detection per second the mean spacing between")
print(f"  electrons is {v * 1.0 / 1e3:.0f} km, so there is never more than one in the apparatus")
print(f"fringe period lambda L/d = {fringe * 1e6:.2f} um; envelope zero lambda L/a = {envelope * 1e6:.1f} um")
print(f"Fresnel number (d+a)^2/(lambda L) = {(d + a) ** 2 / (lam * L):.1e}  (<< 1: Fraunhofer regime)")


# %% [markdown]
# ## Propagation from the slits by the free propagator (Fresnel integral)

# %%
def aperture(n_per_slit, which="both"):
    """Sample points x' (m), weights dx' and amplitude psi(x',0) (m^-1/2) in the slit plane."""
    xs, amps = [], []
    centres = {"both": (-d / 2, d / 2), "left": (-d / 2,), "right": (d / 2,)}[which]
    norm = 1.0 / np.sqrt(len(centres) * a)  # uniform illumination, unit total probability
    for cc in centres:
        edges = np.linspace(cc - a / 2, cc + a / 2, n_per_slit + 1)
        xs.append(0.5 * (edges[1:] + edges[:-1]))  # midpoint rule
        amps.append(np.full(n_per_slit, norm))
    return np.concatenate(xs), a / n_per_slit, np.concatenate(amps)


def fresnel(x_det, L_, which="both", n_per_slit=None):
    """psi(x, L) from the free propagator; x_det in m, returns m^-1/2."""
    if n_per_slit is None:
        # resolve the quadratic phase: at least 12 points per 2*pi of phase across a slit
        rate = 2 * np.pi * (np.max(np.abs(x_det)) + d) / (lam * L_)  # rad/m
        n_per_slit = int(max(200, 12 * rate * a / (2 * np.pi)))
    xp, dxp, amp = aperture(n_per_slit, which)
    out = np.empty(x_det.size, dtype=complex)
    for i0 in range(0, x_det.size, 512):  # chunk to bound memory
        xx = x_det[i0 : i0 + 512, None]
        out[i0 : i0 + 512] = (np.exp(1j * np.pi * (xx - xp[None, :]) ** 2 / (lam * L_)) * amp).sum(axis=1) * dxp
    return out / np.sqrt(1j * lam * L_)


def fraunhofer_P(x_det, L_):
    """Analytic far-field probability density, m^-1."""
    u = np.pi * x_det / (lam * L_)
    return 2 * a / (lam * L_) * np.cos(d * u) ** 2 * np.sinc(a * u / np.pi) ** 2


# Far field: compare Fresnel integral with the Fraunhofer formula
x_far = np.linspace(-3 * envelope, 3 * envelope, 6001)  # detector coordinate, m
psi_far = fresnel(x_far, L)
P_far = np.abs(psi_far) ** 2
P_an = fraunhofer_P(x_far, L)
err_far = np.max(np.abs(P_far - P_an)) / P_an.max()
print("\n--- propagation checks ---")
print(f"Fresnel integral vs Fraunhofer formula at L = {L} m: max |dP| / P_max = {err_far:.2e}")
assert err_far < 1e-4, "Fresnel number ~1e-2: Fresnel and Fraunhofer patterns agree"
# Normalisation of eq. (8.5): the density integrates to 1 (the 1/x^2 tails beyond
# +-200 envelope widths hold about 1/(200 pi^2) = 5e-4 of the probability).
x_norm = np.linspace(-200 * envelope, 200 * envelope, 2_000_001)  # m
norm_far = np.trapezoid(fraunhofer_P(x_norm, L), x_norm)
print(f"integral of the Fraunhofer density over +-200 envelope widths: {norm_far:.5f}")
assert abs(norm_far - 1) < 1e-3
assert abs(lam * 1e12 - 50.05) < 0.01 and abs(fringe * 1e6 - 44.2) < 0.05  # numbers quoted in the README

# Near field: probability conservation
for L_near, half_width in [(20e-6, 1.2e-6), (1e-3, 25e-6)]:
    xn = np.linspace(-half_width, half_width, 4001)
    Pn = np.abs(fresnel(xn, L_near)) ** 2
    norm_n = np.trapezoid(Pn, xn)
    print(f"L = {L_near * 1e6:7.0f} um: Fresnel number a^2/(lambda L) = {a**2 / (lam * L_near):.3f}, "
          f"norm inside window = {norm_n:.4f}")
    assert abs(norm_n - 1) < 0.01

# Interference term: P_both = (P_left + P_right)/2 + Re(psi_L^* psi_R)
x_wide = np.linspace(-40 * envelope, 40 * envelope, 40001)
psi_L = fresnel(x_wide, L, "left")
psi_R = fresnel(x_wide, L, "right")
cross = np.trapezoid((np.conj(psi_L) * psi_R).real, x_wide)  # Re <psi_L | psi_R>
norm_L = np.trapezoid(np.abs(psi_L) ** 2, x_wide)
print(f"single-slit norm inside +-40 envelope widths: {norm_L:.4f} (remainder is in the 1/x^2 tails)")
print(f"integral of the interference term Re(psi_L^* psi_R): {cross:+.2e}  (exactly 0 for the full line)")
assert abs(cross) < 5e-3 and abs(norm_L - 1) < 0.01

# %% [markdown]
# ## Born rule: sample single detection events

# %%
x_grid = np.linspace(-2.5 * envelope, 2.5 * envelope, 20001)  # detector window, m
P_grid = fraunhofer_P(x_grid, L)  # probability density on the window, m^-1
cdf = cumulative_trapezoid(P_grid, x_grid, initial=0.0)  # cumulative probability, starts at exactly 0
cdf /= cdf[-1]  # condition on detection inside the window (dimensionless, 0 to 1)


def detect(n_events):
    """Draw n_events detector hits (x in m) from the Born-rule density by inverse-CDF sampling."""
    return np.interp(rng.random(n_events), cdf, x_grid)


N_big = 200_000  # number of simulated detections
hits = detect(N_big)  # detection positions, m
nbins = 250  # histogram bins for the chi-squared test
counts, edges = np.histogram(hits, bins=nbins, range=(x_grid[0], x_grid[-1]))
centres = 0.5 * (edges[1:] + edges[:-1])
# expected counts: integrate P over each bin
cdf_edges = np.interp(edges, x_grid, cdf)
expected = N_big * np.diff(cdf_edges)
keep = expected > 20  # chi-squared needs adequately populated bins
chi2 = np.sum((counts[keep] - expected[keep]) ** 2 / expected[keep])
ndf = keep.sum() - 1
p_value = chi2_dist.sf(chi2, ndf)

# fringe period from the Fourier spectrum of the fine histogram
fine, fe = np.histogram(hits, bins=4000, range=(x_grid[0], x_grid[-1]))
spec = np.abs(np.fft.rfft(fine - fine.mean()))
freqs = np.fft.rfftfreq(fine.size, d=fe[1] - fe[0])  # cycles per metre
band = freqs > 0.5 / fringe  # exclude the envelope's low-frequency content
j = np.argmax(spec * band)
# three-point parabolic refinement of the spectral peak
y0, y1, y2 = spec[j - 1 : j + 2]
f_peak = freqs[j] + 0.5 * (y0 - y2) / (y0 - 2 * y1 + y2) * (freqs[1] - freqs[0])
print("\n--- detection statistics ---")
print(f"{N_big} events: chi2 = {chi2:.1f} for {ndf} degrees of freedom, p-value = {p_value:.3f}")
print(f"fringe period from histogram spectrum: {1 / f_peak * 1e6:.2f} um; lambda L/d = {fringe * 1e6:.2f} um")
assert p_value > 1e-3, "sampled events must be consistent with |psi|^2"
assert abs(1 / f_peak / fringe - 1) < 0.01

# %% [markdown]
# ## Figures

# %%
stages = [7, 209, 1004, 6235]  # the electron counts shown by Bach et al. (2013), Fig. 3
all_hits = detect(stages[-1])
all_y = rng.random(stages[-1])  # uniform along the slit direction (arbitrary units)
fig = plt.figure(figsize=(13, 7))
gs = fig.add_gridspec(2, 4, height_ratios=[1, 1.1])
for i, n_ in enumerate(stages):
    ax = fig.add_subplot(gs[0, i])
    ax.plot(all_hits[:n_] * 1e6, all_y[:n_], ".", color="k", ms=2.5 if n_ < 300 else 1.2)
    ax.set_xlim(-250, 250)
    ax.set_yticks([])
    ax.set_xlabel("x (um)")
    ax.set_title(f"{n_} electrons")
ax = fig.add_subplot(gs[1, :2])
cnt, ed = np.histogram(all_hits, bins=120, range=(-250e-6, 250e-6))
bw = ed[1] - ed[0]
ax.bar(0.5 * (ed[1:] + ed[:-1]) * 1e6, cnt, width=bw * 1e6, color="C0", alpha=0.6, label="6235 detections")
xs = np.linspace(-250e-6, 250e-6, 2000)
ax.plot(xs * 1e6, stages[-1] * fraunhofer_P(xs, L) * bw, "k-", lw=1.1, label="$N\\,|\\psi|^2\\,\\Delta x$, both slits open")
single = 2 * a / (lam * L) * 0.5 * np.sinc(a * xs / (lam * L)) ** 2  # (P_left + P_right)/2
ax.plot(xs * 1e6, stages[-1] * single * bw, "r--", lw=1.1, label="sum of single-slit patterns (no interference)")
ax.set_xlabel("x (um)")
ax.set_ylabel("counts per bin")
ax.legend(frameon=False, fontsize=8)
ax.set_title(f"Far field, L = {L} m: fringe period {fringe * 1e6:.1f} um")

ax = fig.add_subplot(gs[1, 2:])
xn = np.linspace(-0.6e-6, 0.6e-6, 4001)
for L_near, lab in [(20e-6, "20 um"), (200e-6, "200 um"), (1e-3, "1 mm")]:
    Pn = np.abs(fresnel(xn, L_near)) ** 2
    ax.plot(xn * 1e6, Pn * 1e-6, lw=0.9, label=f"L = {lab},  $d^2/\\lambda L$ = {d**2 / (lam * L_near):.1f}")
ax.set_xlabel("x (um)")
ax.set_ylabel("$|\\psi|^2$ (um$^{-1}$)")
ax.set_title("Near field: geometric shadows turning into fringes")
ax.legend(frameon=False, fontsize=8)
fig.suptitle("600 eV electrons through two 62 nm slits 272 nm apart: build-up from single detection events", y=1.0)
fig.tight_layout()
fig.savefig(FIG / "double_slit_buildup.png", dpi=150, bbox_inches="tight")
plt.close(fig)

print("\nAll double-slit checks passed. Figure: double_slit_buildup.png")
