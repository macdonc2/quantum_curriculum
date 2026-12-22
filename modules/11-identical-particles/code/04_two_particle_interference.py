"""Module 11, script 04: two-particle interference -- Hong-Ou-Mandel, Hanbury Brown-Twiss
and the exchange hole.

What the script does
--------------------
1. Beam splitter in Fock space.  Builds U = exp[theta (a^dag b - b^dag a)] for two boson
   modes and for two fermion modes and sends in one particle per port.  Checks the
   coincidence probability P(1,1) = cos^2(2 theta) for bosons (zero at 50:50,
   README eq. 8.3) and P(1,1) = 1 for fermions at every theta.
2. The Hong-Ou-Mandel dip with wavepackets.  For a two-photon joint spectral amplitude
   f(w1, w2) the coincidence probability behind a 50:50 splitter is (README eq. 8.4)
       P_c(tau) = 1/2 - 1/2 Re  int int f*(w1, w2) f(w2, w1) exp[-i (w1 - w2) tau] dw1 dw2 .
   Evaluated on a frequency grid for (a) two independent Gaussian photons, checked
   against 1/2 [1 - exp(-sigma^2 tau^2)] (eq. 8.5), (b) a frequency-anticorrelated
   pair of the kind produced by parametric down-conversion, and (c) two photons offset in
   centre frequency so that their squared overlap is V = 0.8, checked against
   1/2 [1 - V exp(-sigma^2 tau^2)].
3. Hanbury Brown-Twiss.  Simulates chaotic light from a uniform disc of independent
   emitters, correlates the intensities at two detectors a baseline d apart and checks
   g2(d) = 1 + |2 J_1(x)/x|^2, x = pi theta d / lambda (README eq. 8.8), using the
   angular diameter of Sirius.
4. The exchange hole of the free Fermi gas: sums over a discrete Fermi sphere and checks
   g_parallel(r) = 1 - [3 j_1(k_F r)/(k_F r)]^2 (README eq. 8.7).

Units: SI where a physical system is named (wavelengths in m, times in s); otherwise dimensionless.

Expect: every assertion passes; figure figures/two_particle_interference.png with three panels.
"""
# %%
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import constants as const
from scipy.linalg import expm
from scipy.special import j1, spherical_jn

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)
rng = np.random.default_rng(1956)  # seeded generator

# %% [markdown]
# ## 1. Beam splitter acting on Fock states
#
# In the Heisenberg picture the splitter mixes the mode operators,
# a -> a cos(theta) + b sin(theta), b -> -a sin(theta) + b cos(theta); transmittance
# T = cos^2(theta).  The same unitary rotation is applied to boson and to fermion modes.

# %%
NB = 2  # boson cut-off per mode; the splitter conserves N, so N <= 2 is treated exactly
a1 = np.diag(np.sqrt(np.arange(1, NB + 1)), k=1)
Ib = np.eye(NB + 1)
a_b, b_b = np.kron(a1, Ib), np.kron(Ib, a1)  # boson modes a and b


def index_b(na, nb):
    return na * (NB + 1) + nb


Zm = np.diag([1.0, -1.0])
low = np.array([[0.0, 1.0], [0.0, 0.0]])
a_f, b_f = np.kron(low, np.eye(2)), np.kron(Zm, low)  # fermion modes (Jordan-Wigner)

thetas = np.linspace(0, np.pi / 2, 19)  # beam-splitter mixing angle (rad)
print("1. one particle into each port of a beam splitter")
for th in thetas:
    Ub = expm(th * (a_b.T @ b_b - b_b.T @ a_b))
    out = Ub @ np.eye((NB + 1) ** 2)[index_b(1, 1)]
    p11 = abs(out[index_b(1, 1)]) ** 2
    assert abs(p11 - np.cos(2 * th) ** 2) < 1e-12
    assert abs(abs(out[index_b(2, 0)]) ** 2 - 0.5 * np.sin(2 * th) ** 2) < 1e-12
    Uf = expm(th * (a_f.T @ b_f - b_f.T @ a_f))
    outf = Uf @ np.eye(4)[3]  # |1,1> is the last basis state
    assert abs(abs(outf[3]) ** 2 - 1) < 1e-12
Ub = expm(np.pi / 4 * (a_b.T @ b_b - b_b.T @ a_b))
out = Ub @ np.eye((NB + 1) ** 2)[index_b(1, 1)]
print(f"   bosons, 50:50: P(2,0) = {abs(out[index_b(2, 0)])**2:.3f}, P(1,1) = {abs(out[index_b(1, 1)])**2:.3f}, P(0,2) = {abs(out[index_b(0, 2)])**2:.3f}")
print("   bosons, any theta: P(1,1) = cos^2(2 theta) = (T - R)^2;  fermions: P(1,1) = 1")

# %% [markdown]
# ## 2. The Hong-Ou-Mandel dip
#
# Photons near 702 nm.  The rms bandwidth sigma of each photon's spectral intensity is
# chosen so that the dip is about 100 fs wide (full width at half maximum), the value
# reported by Hong, Ou and Mandel (1987), where it was set by an interference filter.

# %%
LAMBDA0 = 702e-9  # centre wavelength (m)
w0 = 2 * np.pi * const.c / LAMBDA0  # centre angular frequency (rad/s)
FWHM_DIP = 100e-15  # target full width at half maximum of the dip (s)
sigma = 2 * np.sqrt(np.log(2)) / FWHM_DIP  # rms width of |phi(w)|^2 (rad/s): exp(-sigma^2 tau^2) = 1/2 at tau = FWHM/2
dlam = LAMBDA0**2 * sigma / (2 * np.pi * const.c)  # the same bandwidth as a wavelength spread (m)
print("2. Hong-Ou-Mandel dip")
print(f"   centre frequency {w0:.3e} rad/s; rms bandwidth sigma = {sigma:.3e} rad/s = {dlam * 1e9:.2f} nm rms ({2.3548 * dlam * 1e9:.1f} nm FWHM)")

NW = 400  # frequency grid points per photon
w = w0 + np.linspace(-6, 6, NW) * sigma  # frequency grid (rad/s)
dw = w[1] - w[0]
phi = np.exp(-((w - w0) ** 2) / (4 * sigma**2))  # single-photon spectral amplitude
phi /= np.sqrt(np.sum(phi**2) * dw)

taus = np.linspace(-250e-15, 250e-15, 101)  # delay between the photons (s)


def hom_coincidence(f, tau):
    """Coincidence probability for joint spectral amplitude f[w1, w2] and delay tau."""
    phase = np.exp(-1j * (w[:, None] - w[None, :]) * tau)
    return 0.5 - 0.5 * np.real(np.sum(np.conj(f) * f.T * phase)) * dw * dw


f_sep = np.outer(phi, phi)  # two independent, identical photons
pc_sep = np.array([hom_coincidence(f_sep, t_) for t_ in taus])
pc_exact = 0.5 * (1 - np.exp(-(sigma**2) * taus**2))
print(f"   separable Gaussian photons: max |numerical - analytic| = {np.abs(pc_sep - pc_exact).max():.2e}")
assert np.abs(pc_sep - pc_exact).max() < 1e-8
half = taus[np.argmin(np.abs(pc_sep[: len(taus) // 2] - 0.25))]
print(f"   dip FWHM = {2 * abs(half) * 1e15:.0f} fs, i.e. a path difference of {2 * abs(half) * const.c * 1e6:.0f} micrometres")

# frequency-anticorrelated pair: narrow pump (w1 + w2 fixed to within sigma_p), broad difference
sigma_p = sigma / 20  # rms pump bandwidth (rad/s), much narrower than the photon bandwidth
W1, W2 = np.meshgrid(w, w, indexing="ij")
f_spdc = np.exp(-((W1 + W2 - 2 * w0) ** 2) / (4 * (2 * sigma_p**2))) * np.exp(-((W1 - W2) ** 2) / (4 * (2 * sigma**2)))
f_spdc /= np.sqrt(np.sum(np.abs(f_spdc) ** 2) * dw * dw)
pc_spdc = np.array([hom_coincidence(f_spdc, t_) for t_ in taus])
# analytic: w_- = w1 - w2 has variance 2 sigma^2 in |f|^2, so <exp(-i w_- tau)> = exp(-sigma^2 tau^2)
assert np.abs(pc_spdc - pc_exact).max() < 2e-4
print("   anticorrelated (down-conversion) pair with a 20x narrower pump: same dip to 2e-4;")
print(f"   the pump coherence time 1/sigma_p = {1 / sigma_p * 1e15:.0f} fs does not enter")

# partially distinguishable photons: orthogonal polarisation component of weight (1 - V)
vis = 0.8  # indistinguishability |<1|2>|^2 of the two photons' other degrees of freedom
pc_partial = 0.5 * (1 - vis * np.exp(-(sigma**2) * taus**2))
# test of the visibility factor with a degree of freedom the grid does contain: give the two
# photons the same Gaussian spectrum but centre frequencies differing by delta.  Their
# squared overlap is |<phi_1|phi_2>|^2 = exp(-delta^2 / (4 sigma^2)); choose delta so that it is V.
delta = 2 * sigma * np.sqrt(-np.log(vis))  # centre-frequency offset (rad/s)
phi_a = np.exp(-((w - w0 - delta / 2) ** 2) / (4 * sigma**2))
phi_b = np.exp(-((w - w0 + delta / 2) ** 2) / (4 * sigma**2))
phi_a /= np.sqrt(np.sum(phi_a**2) * dw)
phi_b /= np.sqrt(np.sum(phi_b**2) * dw)
overlap_sq = (np.sum(phi_a * phi_b) * dw) ** 2  # squared overlap on the truncated grid
assert abs(overlap_sq - vis) < 1e-6
pc_offset = np.array([hom_coincidence(np.outer(phi_a, phi_b), t_) for t_ in taus])
print(f"   photons offset in frequency by {delta / sigma:.3f} sigma (overlap V = {vis}): max |numerical - (1 - V e^(-sigma^2 tau^2))/2| = {np.abs(pc_offset - pc_partial).max():.1e}")
assert np.abs(pc_offset - pc_partial).max() < 1e-6  # limited by truncating the grid at 6 sigma
assert abs(pc_offset.min() - 0.5 * (1 - vis)) < 1e-6  # dip depth measures V

# %% [markdown]
# ## 3. Hanbury Brown-Twiss: intensity correlations of chaotic light
#
# A uniform disc of angular diameter theta made of independent emitters with random
# complex Gaussian amplitudes.  Two detectors a baseline d apart see fields E_1, E_2;
# average I_1 I_2 over realisations of the source.

# %%
MAS = np.pi / 180 / 3600 / 1000  # one milliarcsecond (rad)
THETA_SIRIUS = 6.0 * MAS  # angular diameter of Sirius A (rad); limb-darkened value about 6.0 mas
LAMBDA_HBT = 500e-9  # observing wavelength (m)
NEM = 300  # number of independent emitters on the disc
NREAL = 40000  # number of realisations of the chaotic source
idx = np.arange(NEM)
rad = 0.5 * THETA_SIRIUS * np.sqrt((idx + 0.5) / NEM)  # emitters on a sunflower lattice: uniform over the disc
az = idx * np.pi * (3 - np.sqrt(5))  # successive emitters turned by the golden angle (rad)
ang_x = rad * np.cos(az)  # angular offset of each emitter along the baseline (rad)
amps = (rng.normal(size=(NREAL, NEM)) + 1j * rng.normal(size=(NREAL, NEM))) / np.sqrt(2 * NEM)
baselines = np.linspace(0.0, 40.0, 21)  # detector separation (m)
I1 = np.abs(amps.sum(axis=1)) ** 2  # intensity at detector 1 for every realisation
g2_sim = np.zeros_like(baselines)
for k, d in enumerate(baselines):
    E2 = (amps * np.exp(1j * 2 * np.pi * d * ang_x / LAMBDA_HBT)).sum(axis=1)
    I2 = np.abs(E2) ** 2
    g2_sim[k] = np.mean(I1 * I2) / (np.mean(I1) * np.mean(I2))
xarg = np.pi * THETA_SIRIUS * baselines / LAMBDA_HBT
gamma1 = np.where(xarg > 0, 2 * j1(np.maximum(xarg, 1e-12)) / np.maximum(xarg, 1e-12), 1.0)  # van Cittert-Zernike
# the finite set of emitters has its own exact coherence function; compare with that and with the disc
gamma_exact = np.array([np.mean(np.exp(1j * 2 * np.pi * d * ang_x / LAMBDA_HBT)) for d in baselines])
print("3. Hanbury Brown-Twiss, uniform disc of angular diameter 6.0 mas at 500 nm")
print(f"   g2(0) = {g2_sim[0]:.3f} (chaotic light: 2);  first zero of the coherence at d = 1.22 lambda/theta = {1.22 * LAMBDA_HBT / THETA_SIRIUS:.1f} m")
print(f"   max |g2 - (1 + |gamma|^2)|: {np.abs(g2_sim - 1 - np.abs(gamma_exact) ** 2).max():.3f} (emitter set), {np.abs(g2_sim - 1 - gamma1**2).max():.3f} (ideal disc)")
assert abs(g2_sim[0] - 2) < 0.05
assert np.abs(g2_sim - 1 - np.abs(gamma_exact) ** 2).max() < 0.05
assert np.abs(g2_sim - 1 - gamma1**2).max() < 0.05
# coherent light for contrast: one emitter of fixed amplitude and random phase gives constant
# intensities at both detectors, so g2 = 1 at every baseline (no bunching)
E_coh = np.exp(1j * rng.uniform(0, 2 * np.pi, size=1000))  # unit-amplitude field, random phase
for d in (0.0, 10.0, 30.0):
    I1c = np.abs(E_coh) ** 2
    I2c = np.abs(E_coh * np.exp(1j * 2 * np.pi * d * ang_x[0] / LAMBDA_HBT)) ** 2
    assert abs(np.mean(I1c * I2c) / (np.mean(I1c) * np.mean(I2c)) - 1) < 1e-12

# %% [markdown]
# ## 4. The exchange hole of the free Fermi gas
#
# For non-interacting fermions of one spin species, Wick's theorem gives
# g(r) = 1 - |G(r)|^2/n^2 with G(r) = (1/V) sum_{|k|<k_F} exp(i k.r).  Sum over the
# discrete k-points of a large periodic box and compare with 3 j_1(x)/x, x = k_F r.

# %%
NK = 28  # the Fermi sphere has radius NK grid spacings (dimensionless)
kk = np.arange(-NK, NK + 1)
KX, KY, KZ = np.meshgrid(kk, kk, kk, indexing="ij")
inside = KX**2 + KY**2 + KZ**2 <= NK**2  # occupied states
kz_occ = KZ[inside]  # only k_z is needed for r along z
xs = np.linspace(0.05, 12.0, 120)  # x = k_F r (dimensionless)
G_num = np.array([np.mean(np.cos(kz_occ * x_ / NK)) for x_ in xs])  # G(r)/n
G_exact = 3 * spherical_jn(1, xs) / xs
g_num = 1 - G_num**2
g_exact = 1 - G_exact**2
print("4. exchange hole")
print(f"   {inside.sum()} occupied k-points; max |G_num - 3 j_1(x)/x| = {np.abs(G_num - G_exact).max():.1e}")
assert np.abs(G_num - G_exact).max() < 5e-3
# the hole removes exactly one particle:  n int [1 - g(r)] d^3r = 1  ->  (2/(3 pi)) int [3 j1(x)/x]^2 x^2 dx = 1
xx = np.linspace(1e-6, 4000.0, 2000001)
hole = 2 / (3 * np.pi) * np.sum((3 * spherical_jn(1, xx) / xx) ** 2 * xx**2) * (xx[1] - xx[0])
print(f"   particles missing from the exchange hole: {hole:.4f} (exact: 1)")
assert abs(hole - 1) < 2e-3

# %%
fig, ax = plt.subplots(1, 3, figsize=(14, 4.1))
tfs = taus * 1e15
ax[0].plot(tfs, pc_exact, "C0", label="identical photons (bosons)")
ax[0].plot(tfs[::4], pc_sep[::4], "C0o", ms=3, label="frequency-grid evaluation")
ax[0].plot(tfs, pc_partial, "C1--", label="overlap $|\\langle 1|2\\rangle|^2 = 0.8$")
ax[0].plot(tfs, 0.5 * (1 + np.exp(-(sigma**2) * taus**2)), "C3", label="identical fermions")
ax[0].axhline(0.5, color="gray", lw=0.6)
ax[0].text(-245, 0.53, "distinguishable", fontsize=8, color="gray")
ax[0].set_xlabel("delay $\\tau$ (fs)")
ax[0].set_ylabel("coincidence probability")
ax[0].set_ylim(0, 1.05)
ax[0].set_title("Hong-Ou-Mandel: one particle per input port")
ax[0].legend(fontsize=7, loc="upper right")

dd = np.linspace(0, 40, 300)
xd = np.pi * THETA_SIRIUS * dd / LAMBDA_HBT
ax[1].plot(dd, 1 + (2 * j1(np.maximum(xd, 1e-12)) / np.maximum(xd, 1e-12)) ** 2, label="$1+|2J_1(x)/x|^2$")
ax[1].plot(baselines, g2_sim, "o", ms=4, label="simulated chaotic source")
ax[1].axhline(1.0, color="gray", lw=0.6)
ax[1].text(39.5, 1.03, "coherent light: $g^{(2)}=1$", fontsize=8, color="gray", ha="right")
ax[1].set_xlabel("baseline $d$ (m)")
ax[1].set_ylabel("$g^{(2)}(d)$")
ax[1].set_title("Hanbury Brown-Twiss: 6.0 mas disc, 500 nm")
ax[1].legend(fontsize=8)

ax[2].plot(xs, g_exact, label="fermions, same spin: $1-[3j_1(x)/x]^2$")
ax[2].plot(xs[::5], g_num[::5], "o", ms=3, label="sum over the Fermi sphere")
ax[2].axhline(1.0, color="gray", lw=0.6)
ax[2].text(11.8, 1.03, "opposite spins / classical particles", fontsize=8, color="gray", ha="right")
ax[2].set_xlabel("$k_Fr$")
ax[2].set_ylabel("pair distribution $g(r)$")
ax[2].set_ylim(0, 1.15)
ax[2].set_title("Exchange hole of the free Fermi gas")
ax[2].legend(fontsize=8, loc="lower right")
fig.tight_layout()
fig.savefig(FIG / "two_particle_interference.png", dpi=150, bbox_inches="tight")
print("figure written:", FIG / "two_particle_interference.png")
