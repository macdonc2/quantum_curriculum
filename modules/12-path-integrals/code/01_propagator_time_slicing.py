"""Module 12, script 01: the propagator as a product of short-time kernels.

Equations used (README numbering):
  (1.3)  symmetric (Strang) splitting of exp(-i H eps / hbar), local error O(eps^3)
  (1.4)  short-time kernel  K_eps = sqrt(m / 2 pi i hbar eps)
                                    exp{(i/hbar)[m (x-x')^2 / 2 eps - eps (V(x) + V(x'))/2]}
  (1.5)  K(T) = product of N short-time kernels with N - 1 intermediate integrations
  (2.3)-(2.5) oscillator kernel (Mehler)
  (2.7)  caustics at omega T = n pi, each contributing a phase exp(-i pi / 2)
  (3.2)  Fresnel radius: intermediate points with S - S_cl < pi hbar
  (5.1), (5.5)  Euclidean kernel and Z = Tr exp(-beta H) = int dx K_E(x, x; beta hbar)

Units: hbar = m = omega = 1 throughout (lengths in sqrt(hbar/m omega), times in 1/omega,
energies in hbar omega).

Parts
-----
A. Real time. On a periodic grid of N points and length L the sampled free kernel is an
   exactly unitary matrix when eps = m L dx / (2 pi hbar) (a sampling condition for the
   chirp). With the potential split symmetrically, repeated multiplication reproduces the
   exact evolution of a coherent state to O(eps^2) (the error is checked to fall by 4
   when eps is halved, and to equal the dephasing predicted by the exactly known
   frequency of the sliced oscillator, (2/eps) arcsin(omega eps/2)), the refocusing of
   a point-like source at omega t = pi, and the caustic phases exp(-i pi/2) per half
   period.
B. Imaginary time. Powers of the Euclidean short-time kernel give Z(beta) for the
   oscillator, checked against the exact finite-P result 1/[2 sinh(P u/2)],
   2 sinh(u/2) = beta hbar omega / P; the Trotter error falls as 1/P^2; the largest
   eigenvalues of the short-time kernel give the ground-state energy and the tunnel
   splitting of a double well, with an error that falls as eps^2.
C. Fresnel zones. The composition integral over one intermediate point, cut off at a
   half-width w, traces the Cornu spiral; the first zone alone overshoots the full
   amplitude by 26 per cent.

Expect: all assertions pass; figure figures/propagator_time_slicing.png (four panels).
"""
# %%
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import quad
from scipy.linalg import eigh
from scipy.special import fresnel

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)

# %% [markdown]
# ## A. Real-time slicing with an exactly unitary sampled kernel

# %%
N = 1024  # grid points (even)
STEPS_PER_QUARTER = 16  # time steps in a quarter period
EPS = (np.pi / 2) / STEPS_PER_QUARTER  # time step (1/omega)
L = np.sqrt(2 * np.pi * N * EPS)  # box length chosen so that eps = L dx / 2 pi (osc. lengths)
DX = L / N  # grid spacing
x = (np.arange(N) - N // 2) * DX  # grid, centred on 0
assert abs(EPS - L * DX / (2 * np.pi)) < 1e-14

# sampled free kernel (1.4) with V = 0, times the integration weight dx
d = np.arange(N)[:, None] - np.arange(N)[None, :]
K_free = np.sqrt(1.0 / (2j * np.pi * EPS)) * np.exp(1j * (d * DX) ** 2 / (2 * EPS)) * DX
unit_err = np.max(np.abs(K_free.conj().T @ K_free - np.eye(N)))
print(f"A. N = {N}, L = {L:.3f}, dx = {DX:.4f}, eps = {EPS:.5f}: sampled free kernel, max |K^dag K - 1| = {unit_err:.1e}")
assert unit_err < 1e-10

# its eigenvalues are exp(-i hbar k^2 eps / 2m) on the grid wavenumbers k = 2 pi q / L
q = np.fft.fftfreq(N, d=1.0 / N)  # integer mode numbers
lam_fft = np.fft.fft(K_free[:, 0])  # eigenvalues of a circulant matrix
lam_exact = np.exp(-0.5j * (2 * np.pi * q / L) ** 2 * EPS)
print(f"   eigenvalues vs exp(-i k^2 eps/2): max difference {np.max(np.abs(lam_fft - lam_exact)):.1e}")
assert np.max(np.abs(lam_fft - lam_exact)) < 1e-10

V_ho = 0.5 * x**2  # oscillator potential (hbar omega)
half = np.exp(-0.5j * V_ho * EPS)
U_eps = half[:, None] * K_free * half[None, :]  # symmetric short-time kernel (1.4)


def coherent(xg, x0, p0, t=0.0):
    """Exact wavefunction exp(-iHt)|alpha> with alpha = (x0 + i p0)/sqrt(2) at t = 0.

    Uses |alpha> = D(alpha)|0>, whose wavefunction is
    pi^(-1/4) exp(-(x - xc)^2/2 + i pc x - i xc pc/2), and exp(-iHt)|alpha> =
    exp(-i omega t/2) |alpha exp(-i omega t)>  (Module 04).
    """
    alpha = (x0 + 1j * p0) / np.sqrt(2.0) * np.exp(-1j * t)
    xc, pc = np.sqrt(2.0) * alpha.real, np.sqrt(2.0) * alpha.imag  # mean position, momentum
    psi = np.pi**-0.25 * np.exp(-0.5 * (xg - xc) ** 2 + 1j * pc * xg - 0.5j * xc * pc)
    return psi * np.exp(-0.5j * t)


X0, P0 = 2.0, 0.7  # initial mean position and momentum (osc. units)
psi0 = coherent(x, X0, P0)
assert abs(np.sum(np.abs(psi0) ** 2) * DX - 1.0) < 1e-12

psi = psi0.copy()
overlap_err = {}
for step in range(1, 4 * STEPS_PER_QUARTER + 1):
    psi = U_eps @ psi
    if step % STEPS_PER_QUARTER == 0:
        t_now = step * EPS
        exact = coherent(x, X0, P0, t_now)
        overlap_err[step] = np.sqrt(np.sum(np.abs(psi - exact) ** 2) * DX)
print("   coherent state: L2 error after 1/4, 1/2, 3/4, 1 period:", ", ".join(f"{e:.2e}" for e in overlap_err.values()))
assert max(overlap_err.values()) < 1e-2


def one_period_error(steps_per_quarter):
    """L2 error of the sliced evolution of the coherent state after one period, for a
    time step eps = pi / (2 steps_per_quarter), on the grid matched to that step."""
    eps = (np.pi / 2) / steps_per_quarter
    box = np.sqrt(2 * np.pi * N * eps)
    dx = box / N
    xs = (np.arange(N) - N // 2) * dx
    kf = np.sqrt(1.0 / (2j * np.pi * eps)) * np.exp(1j * (d * dx) ** 2 / (2 * eps)) * dx
    hk = np.exp(-0.25j * xs**2 * eps)
    u_period = np.linalg.matrix_power(hk[:, None] * kf * hk[None, :], 4 * steps_per_quarter)
    out = u_period @ coherent(xs, X0, P0)
    return np.sqrt(np.sum(np.abs(out - coherent(xs, X0, P0, 2 * np.pi)) ** 2) * dx)


err16, err32 = one_period_error(16), one_period_error(32)
print(f"   one-period error: {err16:.2e} (16 slices per quarter period), {err32:.2e} (32); ratio {err16 / err32:.2f} (O(eps^2) predicts 4)")
assert 3.6 < err16 / err32 < 4.4

# The sliced oscillator is itself an exact oscillator with a shifted frequency:
# omega_eff = (2/eps) arcsin(omega eps / 2). Check that the error is explained by it.
omega_eff = 2.0 / EPS * np.arcsin(EPS / 2.0)  # frequency of the sliced oscillator (units of omega)
print(f"   effective frequency of the sliced oscillator: {omega_eff:.6f} omega (Trotter shift {omega_eff - 1:.1e})")
# After one period each number state |n> is out of phase by 2 pi (omega_eff - omega)(n + 1/2).
# For a coherent state n is Poisson with mean nbar = |alpha|^2, so the L2 error is
# 2 pi (omega_eff - 1) sqrt(<(n + 1/2)^2>) with <(n + 1/2)^2> = nbar^2 + 2 nbar + 1/4.
NBAR = 0.5 * (X0**2 + P0**2)  # mean number of quanta of the coherent state (dimensionless)
err_predicted = 2 * np.pi * (omega_eff - 1.0) * np.sqrt(NBAR**2 + 2 * NBAR + 0.25)
print(f"   one-period error predicted from the frequency shift: {err_predicted:.2e} (found {overlap_err[4 * STEPS_PER_QUARTER]:.2e})")
assert abs(overlap_err[4 * STEPS_PER_QUARTER] / err_predicted - 1.0) < 0.05

# Caustics: after half a period the kernel is exp(-i pi/2) delta(x_b + x_a)
U_half = np.linalg.matrix_power(U_eps, 2 * STEPS_PER_QUARTER)
psi_h = U_half @ psi0
mirror = -1j * psi0[::-1]
mirror = np.roll(mirror, 1)  # x -> -x on this grid maps index j to N - j
err_half = np.sqrt(np.sum(np.abs(psi_h - mirror) ** 2) * DX)
psi_f = U_half @ psi_h
err_full = np.sqrt(np.sum(np.abs(psi_f + psi0) ** 2) * DX)
print(f"   half period: |U psi - (-i) psi(-x)| = {err_half:.2e};  full period: |U psi - (-1) psi| = {err_full:.2e}")
assert err_half < 1e-2 and err_full < 1e-2

# density of a nearly point-like source (narrow Gaussian) through one period
SIGMA_SRC = 0.25  # initial rms width of |psi|^2 (osc. lengths)
X_SRC = 2.0  # source position
src = (2 * np.pi * SIGMA_SRC**2) ** -0.25 * np.exp(-((x - X_SRC) ** 2) / (4 * SIGMA_SRC**2))
dens = [np.abs(src) ** 2]
phi = src.astype(complex)
for step in range(4 * STEPS_PER_QUARTER):
    phi = U_eps @ phi
    dens.append(np.abs(phi) ** 2)
dens = np.array(dens)
width_half = np.sqrt(np.sum((x + X_SRC) ** 2 * dens[2 * STEPS_PER_QUARTER]) * DX)
print(f"   narrow source at x = {X_SRC}: rms width {SIGMA_SRC} -> {width_half:.3f} about x = -{X_SRC} at omega t = pi (refocused)")
assert abs(width_half - SIGMA_SRC) < 0.005

# %% [markdown]
# ## B. Imaginary time: partition function and ground state

# %%
NG = 400  # grid points for the Euclidean kernels
XMAX = 8.0  # half-width of the grid (osc. lengths)
xg = np.linspace(-XMAX, XMAX, NG)
dxg = xg[1] - xg[0]


def euclid_kernel(eps, vg):
    """Symmetric Euclidean short-time kernel (5.1) on the grid, times dx; eps in 1/omega."""
    diff = xg[:, None] - xg[None, :]
    w = np.exp(-0.5 * eps * vg)
    return w[:, None] * np.sqrt(1.0 / (2 * np.pi * eps)) * np.exp(-(diff**2) / (2 * eps)) * w[None, :] * dxg


BETA = 4.0  # beta hbar omega
Z_exact = 1.0 / (2.0 * np.sinh(BETA / 2.0))
P_list = np.array([4, 8, 16, 32, 64, 128])
Z_num, Z_slice = [], []
for P in P_list:
    eps = BETA / P
    M = euclid_kernel(eps, 0.5 * xg**2)
    Z_num.append(np.trace(np.linalg.matrix_power(M, P)))
    # the sliced oscillator has frequency (2/eps) arcsinh(omega eps/2): exact finite-P result
    w_eff = 2.0 / eps * np.arcsinh(eps / 2.0)
    Z_slice.append(1.0 / (2.0 * np.sinh(BETA * w_eff / 2.0)))
Z_num, Z_slice = np.array(Z_num), np.array(Z_slice)
print(f"B. oscillator, beta hbar omega = {BETA}: exact Z = {Z_exact:.6f}")
for P, zn, zs in zip(P_list, Z_num, Z_slice):
    print(f"   P = {P:4d}: Z from kernel product {zn:.6f}, finite-P formula {zs:.6f}, relative Trotter error {zn / Z_exact - 1:+.2e}")
assert np.max(np.abs(Z_num / Z_slice - 1.0)) < 1e-6
slope = np.polyfit(np.log(P_list[2:]), np.log(np.abs(Z_num[2:] / Z_exact - 1.0)), 1)[0]
print(f"   Trotter error scales as P^{slope:.2f} (expected -2)")
assert abs(slope + 2.0) < 0.05

# thermal density from the diagonal of the kernel
M = euclid_kernel(BETA / 128, 0.5 * xg**2)
rho = np.diag(np.linalg.matrix_power(M, 128)) / dxg
rho /= np.sum(rho) * dxg
x2 = np.sum(xg**2 * rho) * dxg
print(f"   <x^2> = {x2:.5f};  (1/2) coth(beta/2) = {0.5 / np.tanh(BETA / 2):.5f}")
assert abs(x2 - 0.5 / np.tanh(BETA / 2)) < 2e-4

# double well: ground-state energy from the largest eigenvalue of the short-time kernel
A_DW = 2.5  # minima at +-2.5 osc. lengths (S0/hbar = 4.17)
v_dw = (xg**2 - A_DW**2) ** 2 / (8 * A_DW**2)
idx = np.arange(NG)
dd = idx[:, None] - idx[None, :]
kin = np.where(dd == 0, np.pi**2 / 3.0, 2.0 * (-1.0) ** dd / np.where(dd == 0, 1, dd) ** 2) / (2 * dxg**2)
E_dvr = eigh(kin + np.diag(v_dw), eigvals_only=True, subset_by_index=[0, 1])
print(f"   double well a = {A_DW}: exact E0 = {E_dvr[0]:.6f}, E1 - E0 = {E_dvr[1] - E_dvr[0]:.6f}")
e0_err = []  # error of E0 at each time step (hbar omega)
for eps in (0.2, 0.1, 0.05):
    lam = eigh(euclid_kernel(eps, v_dw), eigvals_only=True, subset_by_index=[NG - 2, NG - 1])
    E0, E1 = -np.log(lam[1]) / eps, -np.log(lam[0]) / eps
    e0_err.append(E0 - E_dvr[0])
    print(f"   eps = {eps:4.2f}: E0 = {E0:.6f} (error {E0 - E_dvr[0]:+.1e}), gap = {E1 - E0:.6f}")
assert abs(E0 - E_dvr[0]) < 2e-4 and abs((E1 - E0) - (E_dvr[1] - E_dvr[0])) < 2e-4
# the symmetric splitting (1.3) makes the error of the energies O(eps^2): halving eps divides it by 4
assert 3.7 < e0_err[0] / e0_err[1] < 4.3 and 3.7 < e0_err[1] / e0_err[2] < 4.3
print(f"   error ratios on halving eps: {e0_err[0] / e0_err[1]:.2f}, {e0_err[1] / e0_err[2]:.2f} (O(eps^2) predicts 4)")

# %% [markdown]
# ## C. Fresnel zones in the composition integral
#
# Free particle from a to b in time 2t through an intermediate point c at time t. The
# classical path passes c_cl = (a+b)/2. With y = c - c_cl the phase is S/hbar = S_cl/hbar +
# m y^2/(hbar t), so the Fresnel radius is r_F = sqrt(pi hbar t / m) and
# int_{-w}^{w} K K dc / K(2t) = [C(u) + i S(u)] sqrt(2) exp(-i pi/4),  u = sqrt(2) w / r_F.

# %%
T_HALF = 1.0  # time of each leg (arbitrary units with hbar = m = 1)
A_PT, B_PT = -0.3, 1.1  # end points
R_F = np.sqrt(np.pi * T_HALF)  # Fresnel radius


def k_free(xb, xa, t):
    """Free propagator (2.1), hbar = m = 1."""
    return np.sqrt(1.0 / (2j * np.pi * t)) * np.exp(1j * (xb - xa) ** 2 / (2 * t))


c_cl = 0.5 * (A_PT + B_PT)
k_full = k_free(B_PT, A_PT, 2 * T_HALF)
for w_over_rf in (0.5, 1.0, np.sqrt(2.0), 3.0):
    w = w_over_rf * R_F
    f = lambda c: k_free(B_PT, c, T_HALF) * k_free(c, A_PT, T_HALF)
    re = quad(lambda c: f(c).real, c_cl - w, c_cl + w, limit=400)[0]
    im = quad(lambda c: f(c).imag, c_cl - w, c_cl + w, limit=400)[0]
    s_u, c_u = fresnel(np.sqrt(2.0) * w_over_rf)
    predicted = (c_u + 1j * s_u) * np.sqrt(2.0) * np.exp(-0.25j * np.pi)
    numeric = (re + 1j * im) / k_full
    print(f"C. w = {w_over_rf:.3f} r_F: truncated integral / K = {numeric:.4f} (|.| = {abs(numeric):.4f}); Fresnel formula {predicted:.4f}")
    assert abs(numeric - predicted) < 1e-6
s1, c1 = fresnel(np.sqrt(2.0))
first_zone = abs((c1 + 1j * s1) * np.sqrt(2.0))
print(f"   first zone alone: |amplitude| = {first_zone:.3f} of the full value")
assert abs(first_zone - 1.256) < 2e-3

# %% [markdown]
# ## Figure

# %%
fig, ax = plt.subplots(2, 2, figsize=(11, 8))

tt = np.arange(dens.shape[0]) * EPS
sel = np.abs(x) < 4.5
pcm = ax[0, 0].pcolormesh(tt / np.pi, x[sel], np.minimum(dens[:, sel].T, 0.5), cmap="magma", shading="auto")
fig.colorbar(pcm, ax=ax[0, 0], label=r"$\vert\psi\vert^2$ / $\sqrt{m\omega/\hbar}$ (clipped at 0.5)")
ax[0, 0].plot(tt / np.pi, X_SRC * np.cos(tt), "c--", lw=0.8)
ax[0, 0].set_xlabel(r"$\omega t/\pi$")
ax[0, 0].set_ylabel(r"$x$ / $\sqrt{\hbar/m\omega}$")
ax[0, 0].set_title(r"(a) narrow source in an oscillator: refocusing at $\omega t = n\pi$")

ax[0, 1].plot(x, psi_h.real, "C0", label=r"Re $\psi(x,\pi/\omega)$, 32 slices")
ax[0, 1].plot(x, psi_h.imag, "C3", label=r"Im $\psi(x,\pi/\omega)$")
ax[0, 1].plot(x[::12], mirror.real[::12], "k.", ms=3, label=r"$-i\,\psi(-x,0)$")
ax[0, 1].plot(x[::12], mirror.imag[::12], "k.", ms=3)
ax[0, 1].set_xlim(-6, 3)
ax[0, 1].set_xlabel(r"$x$ / $\sqrt{\hbar/m\omega}$")
ax[0, 1].set_ylabel(r"$\psi$ / $(m\omega/\hbar)^{1/4}$")
ax[0, 1].legend(fontsize=8)
ax[0, 1].set_title("(b) half period: mirror image with caustic phase $e^{-i\\pi/2}$")

ax[1, 0].loglog(P_list, np.abs(Z_num / Z_exact - 1.0), "ko-", label="kernel product")
ax[1, 0].loglog(P_list, np.abs(Z_slice / Z_exact - 1.0), "C0x", ms=9, label="finite-$P$ formula")
ax[1, 0].loglog(P_list, 0.6 * (BETA / P_list) ** 2 / 4, "C2--", label=r"$\propto P^{-2}$")
ax[1, 0].set_xlabel("number of slices $P$")
ax[1, 0].set_ylabel(r"$\vert Z_P/Z - 1\vert$")
ax[1, 0].legend(fontsize=8)
ax[1, 0].set_title(r"(c) Trotter error of $Z$, $\beta\hbar\omega=4$")

u = np.linspace(0, 5, 2000)
s_u, c_u = fresnel(u)
ax[1, 1].plot(c_u, s_u, "C0")
ax[1, 1].plot(-c_u, -s_u, "C0")
for n_zone in (1, 2, 3):
    un = np.sqrt(2.0 * n_zone)
    sn, cn = fresnel(un)
    ax[1, 1].plot([cn], [sn], "o", color=f"C{n_zone}", label=f"zone {n_zone} edge, $w=\\sqrt{{{n_zone}}}\\,r_F$")
ax[1, 1].plot([0.5, -0.5], [0.5, -0.5], "k+", ms=10)
ax[1, 1].annotate("", xy=(0.5, 0.5), xytext=(-0.5, -0.5), arrowprops=dict(arrowstyle="->", color="0.4"))
ax[1, 1].set_aspect("equal")
ax[1, 1].set_xlabel(r"$C(u)$")
ax[1, 1].set_ylabel(r"$S(u)$")
ax[1, 1].legend(fontsize=8, loc="upper left")
ax[1, 1].set_title("(d) Cornu spiral: sum over intermediate points")

fig.tight_layout()
fig.savefig(FIG / "propagator_time_slicing.png", dpi=150, bbox_inches="tight")
print("figure written:", FIG / "propagator_time_slicing.png")
