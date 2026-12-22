"""
Module 00, script 4: Fourier conventions, Gaussian and Fresnel integrals, and
delta-normalised states.

What it computes
----------------
1. The curriculum's Fourier convention, README eq. (7.1), implemented with the
   FFT for a Rb-87 wave packet of width 1 micrometre moving at one photon-recoil
   velocity.  The FFT result is compared with the analytic transform, README
   eq. (7.6), and Parseval's theorem is checked.
2. The Gaussian integral with complex coefficients, README eq. (7.3):
       int exp(-a x^2 + b x) dx = sqrt(pi/a) exp(b^2 / 4a),   Re a > 0,
   by direct quadrature, and its Fresnel limit Re a -> 0+, README eq. (7.4):
       int exp(i alpha x^2) dx = sqrt(i pi / alpha).
   The truncated Fresnel integral traces the Cornu spiral and converges only
   as 1/X in the cut-off X.
3. The free-particle propagator (a Fresnel kernel, README eq. (7.7)) applied to
   the Rb-87 packet by direct quadrature, compared with the analytic spreading
   law sigma(t) = sigma0 sqrt(1 + (hbar t / 2 m sigma0^2)^2), README eq. (7.8).
   The same propagation is repeated by the FFT route (a phase screen
   exp(-i p^2 t / 2 m hbar) in momentum space) as an independent check.
4. Delta normalisation, README eq. (4.9): the overlap of two plane waves
   restricted to a box of length L is sin((p-p')L/2hbar)/(pi (p-p')), which
   acts on a smooth test function more and more like delta(p-p') as L grows.
5. The multivariate Gaussian integral and its second moments, README eq. (7.5):
       int exp(-x.A.x/2) d^n x = (2 pi)^(n/2) / sqrt(det A),  <x_i x_j> = (A^-1)_ij.

What to expect
--------------
All assertions pass.  Figure: figures/fourier_gaussian_fresnel.png (momentum-space
wavefunction, Cornu spiral, spreading wave packet, nascent delta function).
"""

# %% [markdown]
# ## Setup: a rubidium-87 atom

# %%
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import constants as const
from scipy import integrate
from scipy.special import fresnel

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)

hbar = const.hbar  # reduced Planck constant [J s]
kB = const.k  # Boltzmann constant [J/K]
m_Rb = 86.909180531 * const.atomic_mass  # mass of Rb-87 [kg]
lam_D2 = 780.241e-9  # Rb D2 transition wavelength [m]
k_L = 2 * np.pi / lam_D2  # optical wavenumber [rad/m]
v_rec = hbar * k_L / m_Rb  # single-photon recoil velocity [m/s]
sigma0 = 1.0e-6  # initial rms width of the probability density |psi|^2 [m]
p0 = hbar * k_L  # mean momentum: one photon recoil [kg m/s]

sigma_p = hbar / (2 * sigma0)  # rms momentum width of a minimum-uncertainty packet [kg m/s]
t_spread = 2 * m_Rb * sigma0**2 / hbar  # time for the width to grow by sqrt(2) [s]
print(f"Rb-87: m = {m_Rb:.4e} kg, recoil velocity = {v_rec * 1e3:.3f} mm/s")
print(f"sigma_x = {sigma0 * 1e6:.2f} um -> sigma_p = {sigma_p:.3e} kg m/s, "
      f"sigma_v = {sigma_p / m_Rb * 1e3:.4f} mm/s, sigma_p/(hbar k_L) = {sigma_p / p0:.4f}")
print(f"equivalent 1D temperature m sigma_v^2 / k_B = {sigma_p**2 / (m_Rb * kB) * 1e9:.3f} nK")
print(f"spreading time 2 m sigma^2 / hbar = {t_spread * 1e3:.3f} ms")


def psi_x(xv):
    """Gaussian wave packet, README eq. (7.6): normalised so that int |psi|^2 dx = 1 [m^-1/2]."""
    return (2 * np.pi * sigma0**2) ** -0.25 * np.exp(-(xv**2) / (4 * sigma0**2) + 1j * p0 * xv / hbar)


def psi_p_analytic(pv):
    """Its transform under README eq. (7.1) [(kg m/s)^-1/2]."""
    return (2 * sigma0**2 / (np.pi * hbar**2)) ** 0.25 * np.exp(-(sigma0**2) * (pv - p0) ** 2 / hbar**2)


# %% [markdown]
# ## 1. The Fourier convention with the FFT
#
# psi~(p_k) = (1/sqrt(2 pi hbar)) * h * exp(-i p_k x_0/hbar) * FFT[psi(x_j)]_k.

# %%
N = 4096  # grid points [dimensionless]
Lbox = 80e-6  # box length [m]
h = Lbox / N  # grid spacing [m]
x = -Lbox / 2 + h * np.arange(N)  # position grid [m]
p = 2 * np.pi * hbar * np.fft.fftfreq(N, d=h)  # momentum grid, FFT ordering [kg m/s]
dp = 2 * np.pi * hbar / Lbox  # momentum spacing [kg m/s]

psi = psi_x(x)
psi_p_fft = h / np.sqrt(2 * np.pi * hbar) * np.exp(-1j * p * x[0] / hbar) * np.fft.fft(psi)
err_ft = np.abs(psi_p_fft - psi_p_analytic(p)).max() / np.abs(psi_p_analytic(p)).max()
norm_x = np.sum(np.abs(psi) ** 2) * h  # int |psi(x)|^2 dx [dimensionless]
norm_p = np.sum(np.abs(psi_p_fft) ** 2) * dp  # int |psi~(p)|^2 dp [dimensionless]
mean_p = np.sum(p * np.abs(psi_p_fft) ** 2) * dp  # <p> [kg m/s]
var_p = np.sum((p - mean_p) ** 2 * np.abs(psi_p_fft) ** 2) * dp  # variance of p [(kg m/s)^2]
var_x = np.sum(x**2 * np.abs(psi) ** 2) * h  # variance of x (mean is zero) [m^2]
print(f"\nFFT transform vs analytic: max relative error {err_ft:.2e}")
print(f"Parseval: int|psi|^2 dx = {norm_x:.12f}, int|psi~|^2 dp = {norm_p:.12f}")
print(f"<p>/(hbar k_L) = {mean_p / p0:.10f}; sigma_x sigma_p / hbar = {np.sqrt(var_x * var_p) / hbar:.10f}")
assert err_ft < 1e-10
assert abs(norm_x - 1) < 1e-10 and abs(norm_p - 1) < 1e-10
assert abs(mean_p / p0 - 1) < 1e-9
assert abs(np.sqrt(var_x * var_p) / hbar - 0.5) < 1e-9

# %% [markdown]
# ## 2. Gaussian integrals with complex coefficients, and the Fresnel limit


# %%
def gaussian_numeric(a, b, X=60.0):
    """int_{-X}^{X} exp(-a x^2 + b x) dx by quadrature (dimensionless variables)."""
    f = lambda xv: np.exp(-a * xv**2 + b * xv)
    re = integrate.quad(lambda xv: f(xv).real, -X, X, limit=2000)[0]
    im = integrate.quad(lambda xv: f(xv).imag, -X, X, limit=2000)[0]
    return re + 1j * im


print("\nint exp(-a x^2 + b x) dx against sqrt(pi/a) exp(b^2/4a), principal square root")
for a, b in [(1.0, 0.0), (2.0, 1.5), (1.0 + 2.0j, 0.5 - 1.0j), (0.3 - 1.0j, 0.7j), (0.05 - 1.0j, 0.0)]:
    num = gaussian_numeric(a, b, X=30.0 if a.real >= 0.3 else 25.0)
    ana = np.sqrt(np.pi / a) * np.exp(b**2 / (4 * a))
    print(f"  a = {a!s:>12}, b = {b!s:>10}: numeric {num:.8f}, analytic {ana:.8f}")
    assert abs(num - ana) < 1e-6 * max(1, abs(ana))

# Fresnel limit: a = eps - i alpha with eps -> 0+.
alpha_f = 1.0  # coefficient of the quadratic phase [dimensionless]
fresnel_exact = np.sqrt(1j * np.pi / alpha_f)  # sqrt(i pi / alpha) = sqrt(pi/alpha) exp(i pi/4)
print(f"\nFresnel integral int exp(i x^2) dx = sqrt(i pi) = {fresnel_exact:.8f}")
reg_distance = []  # |regulated integral - Fresnel limit| for each eps
for eps in (0.3, 0.1, 0.03, 0.01):
    reg = np.sqrt(np.pi / (eps - 1j * alpha_f))
    reg_distance.append(abs(reg - fresnel_exact))
    print(f"  regulated, eps = {eps:5.2f}: {reg:.6f}, distance from limit {reg_distance[-1]:.2e}")
    if eps >= 0.1:  # the damped integral is cheap to do by brute force: check the closed form
        assert abs(gaussian_numeric(eps - 1j * alpha_f, 0.0, X=30.0) - reg) < 1e-6
# The regulated integral approaches the limit linearly in eps:
# sqrt(pi/(eps - i alpha)) = sqrt(i pi/alpha) (1 - i eps/(2 alpha) + ...), distance ~ sqrt(pi) eps/2.
assert abs(reg_distance[-1] / (np.sqrt(np.pi) * 0.01 / 2) - 1) < 0.02

# Truncated integral via the tabulated Fresnel functions:
# int_{-X}^{X} exp(i x^2) dx = sqrt(2 pi) [C(u) + i S(u)],  u = X sqrt(2/pi).
X_cut = np.linspace(0.0, 12.0, 2401)  # cut-off [dimensionless]
S_f, C_f = fresnel(X_cut * np.sqrt(2 / np.pi))
truncated = np.sqrt(2 * np.pi) * (C_f + 1j * S_f)
tail = np.abs(truncated - fresnel_exact)  # distance from the limit
# stationary-phase / integration-by-parts estimate of the tail: |error| ~ 1/X
ratio = tail[-1] * X_cut[-1]
print(f"  truncated at X = {X_cut[-1]:.0f}: {truncated[-1]:.5f}; |error| * X = {ratio:.4f} (asymptotically 1)")
assert abs(ratio - 1) < 0.02
# cross-check the spiral against brute-force quadrature at one cut-off
brute = gaussian_numeric(-1j, 0.0, X=6.0)
idx6 = np.argmin(np.abs(X_cut - 6.0))
assert abs(brute - truncated[idx6]) < 1e-8

# %% [markdown]
# ## 3. Free propagation is a Fresnel integral
#
# psi(x, t) = int K(x - x', t) psi(x', 0) dx',
# K(x, t) = sqrt(m / (2 pi i hbar t)) exp(i m x^2 / (2 hbar t)).

# %%
t = 10e-3  # propagation time [s]
x_src = np.linspace(-12e-6, 12e-6, 6001)  # source grid x' [m]
dx_src = x_src[1] - x_src[0]  # source grid spacing [m]
x_obs = np.linspace(-30e-6, 30e-6, 241) + p0 * t / m_Rb  # observation grid centred on the classical position [m]
kernel = np.sqrt(m_Rb / (2j * np.pi * hbar * t)) * np.exp(
    1j * m_Rb * (x_obs[:, None] - x_src[None, :]) ** 2 / (2 * hbar * t))  # propagator [1/m]
psi_t = (kernel * psi_x(x_src)[None, :]).sum(axis=1) * dx_src  # propagated wavefunction [m^-1/2]

sigma_t = sigma0 * np.sqrt(1 + (hbar * t / (2 * m_Rb * sigma0**2)) ** 2)  # analytic width at time t [m]
x_c = p0 * t / m_Rb  # classical displacement p0 t / m [m]
prob_analytic = np.exp(-((x_obs - x_c) ** 2) / (2 * sigma_t**2)) / np.sqrt(2 * np.pi * sigma_t**2)
err_prop = np.abs(np.abs(psi_t) ** 2 - prob_analytic).max() / prob_analytic.max()
print(f"\nfree propagation of the Rb-87 packet for t = {t * 1e3:.0f} ms:")
print(f"  centre moves p0 t/m = {x_c * 1e6:.3f} um; width {sigma0 * 1e6:.2f} um -> {sigma_t * 1e6:.4f} um")
print(f"  max relative error of |psi|^2 from the Fresnel quadrature: {err_prop:.2e}")
assert err_prop < 1e-8

# Independent route (the split-step "kinetic" factor): multiply psi~(p) by the
# free phase exp(-i p^2 t / 2 m hbar), README section 7.4, and transform back
# with the inverse of the FFT convention of part 1.  The FFT grid is periodic
# with period Lbox = 80 um, so the packet, which has moved 58.8 um, re-enters
# from the left edge: positions are compared modulo Lbox, using the circular
# mean, rather than pointwise.
psi_p_t = psi_p_fft * np.exp(-1j * p**2 * t / (2 * m_Rb * hbar))  # psi~(p, t) [(kg m/s)^-1/2]
psi_x_t = np.fft.ifft(psi_p_t * np.exp(1j * p * x[0] / hbar)) * np.sqrt(2 * np.pi * hbar) / h  # psi(x, t) [m^-1/2]
theta = 2 * np.pi * (x - x[0]) / Lbox  # position mapped to an angle [rad]
circ = np.sum(np.exp(1j * theta) * np.abs(psi_x_t) ** 2) * h  # first circular moment [dimensionless]
x_mean_fft = (np.angle(circ) % (2 * np.pi)) * Lbox / (2 * np.pi) + x[0]  # mean position modulo Lbox [m]
x_expected = (x_c - x[0]) % Lbox + x[0]  # classical position wrapped into the box [m]
print(f"  FFT route: mean position (mod box) {x_mean_fft * 1e6:.3f} um, expected {x_expected * 1e6:.3f} um; "
      f"norm {np.sum(np.abs(psi_x_t) ** 2) * h:.12f}")
assert abs(x_mean_fft - x_expected) < 1e-3 * sigma0
assert abs(np.sum(np.abs(psi_x_t) ** 2) * h - 1) < 1e-10
# rms width about the wrapped centre
dx_wrapped = (x - x_mean_fft + Lbox / 2) % Lbox - Lbox / 2  # displacement from the centre, wrapped [m]
sigma_fft = np.sqrt(np.sum(dx_wrapped**2 * np.abs(psi_x_t) ** 2) * h)  # rms width from the FFT route [m]
print(f"  FFT route: rms width {sigma_fft * 1e6:.4f} um, eq. (7.8) gives {sigma_t * 1e6:.4f} um")
assert abs(sigma_fft / sigma_t - 1) < 1e-6

# %% [markdown]
# ## 4. Delta normalisation as a limit
#
# In a box of length L centred on the origin,
#   (1/(2 pi hbar)) int_{-L/2}^{L/2} exp(i (p - p') x / hbar) dx = sin((p-p')L/2hbar) / (pi (p-p')).
# Applied to a smooth test function f(p') it returns f(p) as L -> infinity.

# %%
def nascent_delta(q, Lb):
    """sin(q Lb / 2 hbar) / (pi q) [1/(kg m/s)], finite at q = 0."""
    return Lb / (2 * np.pi * hbar) * np.sinc(q * Lb / (2 * np.pi * hbar))


p_eval = p0 + 0.7 * sigma_p  # momentum at which the test function is sampled [kg m/s]
f_test = lambda pv: np.abs(psi_p_analytic(pv)) ** 2  # test function: the momentum density [1/(kg m/s)]
pp = np.linspace(p0 - 40 * sigma_p, p0 + 40 * sigma_p, 400001)  # integration grid p' [kg m/s]
dpp = pp[1] - pp[0]
print("\nnascent delta function acting on the momentum density of the packet")
box_lengths = np.array([2.0, 4.0, 8.0, 16.0, 32.0]) * sigma0  # box lengths [m]
delta_err = []
for Lb in box_lengths:
    val = np.sum(nascent_delta(p_eval - pp, Lb) * f_test(pp)) * dpp
    delta_err.append(abs(val / f_test(p_eval) - 1))
    print(f"  L = {Lb / sigma0:4.1f} sigma0: integral / f(p) = {val / f_test(p_eval):.8f}")
# The momentum density exp(-2 sigma0^2 (p-p0)^2/hbar^2) is the transform of a
# Gaussian in x of rms width 2 sigma0, so the box must satisfy L/2 >> 2 sigma0;
# beyond that the convergence is faster than any power of 1/L.
assert delta_err[-1] < 1e-6
assert delta_err[0] > delta_err[2] > delta_err[4]

# %% [markdown]
# ## 5. Multivariate Gaussian: determinant and second moments

# %%
A_mat = np.array([[2.0, 0.6], [0.6, 1.0]])  # symmetric positive-definite matrix [dimensionless]
g = np.linspace(-12, 12, 1201)  # quadrature grid [dimensionless]
dg = g[1] - g[0]
G1, G2 = np.meshgrid(g, g, indexing="ij")
weight = np.exp(-0.5 * (A_mat[0, 0] * G1**2 + 2 * A_mat[0, 1] * G1 * G2 + A_mat[1, 1] * G2**2))
Z_num = weight.sum() * dg**2
Z_ana = 2 * np.pi / np.sqrt(np.linalg.det(A_mat))
cov_num = np.array([[(weight * u * v).sum() * dg**2 / Z_num for v in (G1, G2)] for u in (G1, G2)])
print(f"\n2D Gaussian: Z numeric {Z_num:.10f}, (2 pi)/sqrt(det A) = {Z_ana:.10f}")
print("  <x_i x_j> numeric:\n", cov_num, "\n  inverse of A:\n", np.linalg.inv(A_mat))
assert abs(Z_num / Z_ana - 1) < 1e-10
assert np.allclose(cov_num, np.linalg.inv(A_mat), atol=1e-10)
# fourth moment by Wick's rule: <x1^2 x2^2> = <x1^2><x2^2> + 2 <x1 x2>^2
m4_num = (weight * G1**2 * G2**2).sum() * dg**2 / Z_num
Ainv = np.linalg.inv(A_mat)
m4_wick = Ainv[0, 0] * Ainv[1, 1] + 2 * Ainv[0, 1] ** 2
print(f"  <x1^2 x2^2> numeric {m4_num:.10f}, Wick pairing {m4_wick:.10f}")
assert abs(m4_num - m4_wick) < 1e-9

# %% [markdown]
# ## Figure

# %%
fig, axes = plt.subplots(2, 2, figsize=(12, 8.5))

ax = axes[0, 0]
order = np.argsort(p)
ax.plot(p[order] / p0, np.abs(psi_p_fft[order]) ** 2 * p0, "o", ms=3, label="FFT with eq. (7.1) scaling")
pfine = np.linspace(p0 - 6 * sigma_p, p0 + 6 * sigma_p, 400)
ax.plot(pfine / p0, np.abs(psi_p_analytic(pfine)) ** 2 * p0, "k-", lw=1, label="analytic")
ax.set_xlim((p0 - 6 * sigma_p) / p0, (p0 + 6 * sigma_p) / p0)
ax.set_xlabel(r"$p/\hbar k_L$")
ax.set_ylabel(r"$\vert\tilde\psi(p)\vert^2\,\hbar k_L$")
ax.set_title(r"Rb-87 packet, $\sigma_x=1\ \mu$m: momentum density")
ax.legend(fontsize=8)

ax = axes[0, 1]
ax.plot(truncated.real, truncated.imag, lw=0.8)
ax.plot(fresnel_exact.real, fresnel_exact.imag, "r*", ms=12, label=r"$\sqrt{i\pi}$")
ax.set_aspect("equal")
ax.set_xlabel(r"Re $\int_{-X}^{X}e^{ix^2}dx$")
ax.set_ylabel(r"Im $\int_{-X}^{X}e^{ix^2}dx$")
ax.set_title("Cornu spiral: the Fresnel integral converges as 1/X")
ax.legend(fontsize=9)

ax = axes[1, 0]
xs0 = np.linspace(-6e-6, 6e-6, 400)
ax.plot(xs0 * 1e6, np.abs(psi_x(xs0)) ** 2 * 1e-6, "C0-", label="t = 0")
ax.plot(x_obs * 1e6, np.abs(psi_t) ** 2 * 1e-6, "C1o", ms=3, label="t = 10 ms, Fresnel quadrature")
ax.plot(x_obs * 1e6, prob_analytic * 1e-6, "k-", lw=0.8, label="t = 10 ms, analytic")
ax.set_xlabel(r"$x$ [$\mu$m]")
ax.set_ylabel(r"$\vert\psi\vert^2$ [$\mu$m$^{-1}$]")
ax.set_title("Free spreading of the packet")
ax.legend(fontsize=8)

ax = axes[1, 1]
q = np.linspace(-12, 12, 1201) * sigma_p  # momentum difference p - p' [kg m/s]
for Lb in (2.0 * sigma0, 8.0 * sigma0, 32.0 * sigma0):
    ax.plot(q / sigma_p, nascent_delta(q, Lb) * sigma_p, label=f"L = {Lb / sigma0:.0f} $\\sigma_0$")
ax.set_xlabel(r"$(p-p')/\sigma_p$")
ax.set_ylabel(r"$\sigma_p\,\sin[(p-p')L/2\hbar]/\pi(p-p')$")
ax.set_title(r"Box-normalised overlap $\to\ \delta(p-p')$")
ax.legend(fontsize=8)

fig.tight_layout()
fig.savefig(FIG / "fourier_gaussian_fresnel.png", dpi=150, bbox_inches="tight")
print(f"\nsaved {FIG / 'fourier_gaussian_fresnel.png'}")
