"""Coherent, squeezed, thermal, number and cat states: dynamics and Wigner functions.

What this script computes
-------------------------
Everything is in units with omega = 1 and phase-space coordinates
  beta = x / (2 x_zpf) + i p / (2 p_zpf)        (README eq. 8.4),
so that the vacuum Wigner function is W(beta) = (2/pi) exp(-2 |beta|^2) and
integrates to 1 over d^2 beta. In SI, W(x, p) = W(beta) / (2 hbar).

1. Coherent states (README section 5): eigenvalue equation (5.1), Poisson number
   statistics (5.2), zero-point variances (5.3), the displacement operator and
   its composition law (5.5, 5.6), the overlap formula and the completeness
   relation (5.8), and time evolution alpha(t) = alpha e^{-i omega t} (5.7).
2. Squeezed states (README section 6): the Bogoliubov transformation (6.2) for
   complex xi, variances e^{-2r}, e^{+2r} and mean number sinh^2 r (6.3), the
   even-number expansion (6.4) including its phases, and the variance of x
   oscillating at 2 omega under free evolution (6.5).
3. Thermal states (README section 7): number variance nbar^2 + nbar (7.2) and
   the entropy (7.5).
4. Wigner functions (README section 8): normalisation, the Laguerre formula
   for number states (eq. 8.7), the value at the origin (2/pi)(-1)^n, the
   Gaussians of eq. (8.5), the cat state (eq. 8.8), the overlap formula (8.3),
   the displaced-parity formula (8.6), and the negativity volume of number and
   cat states.
5. The forced oscillator (README section 9): a force pulse F(t) acting on the
   ground state produces, at every instant, exactly the coherent state with
   alpha(t) = (i x_zpf / hbar) * integral_0^t F(t') e^{-i omega (t - t')} dt'
   (eqs. 9.3, 9.4), whatever the pulse shape; the final number distribution is
   Poissonian (9.5).

What to expect
--------------
All assertions pass; three figures are written to ../figures/:
  wigner_gallery.png        six Wigner functions
  quadrature_dynamics.png   <x>(t) and Delta x(t) for coherent and squeezed states
  forced_oscillator.png     <n>(t) during a force pulse and the final P(n)

Run from the repository root:
  .venv/bin/python modules/04-harmonic-oscillator/code/02_coherent_squeezed_wigner.py
"""

# %%
from math import factorial
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import qutip as qt
from scipy.integrate import quad
from scipy.special import eval_laguerre

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)

N = 80  # Fock-space truncation (dimensionless)
a = qt.destroy(N)  # annihilation operator
X = a + a.dag()  # x / x_zpf  (vacuum variance 1)
P = -1j * (a - a.dag())  # p / p_zpf  (vacuum variance 1)
num = a.dag() * a  # number operator
H0 = num  # H / (hbar omega), zero-point energy dropped (it is a global phase)

# %% [markdown]
# ## 1. Coherent states

# %%
alpha = 2.0 + 1.0j  # coherent amplitude (dimensionless); <n> = |alpha|^2 = 5
coh = qt.coherent(N, alpha)

# Eigenvalue equation a|alpha> = alpha|alpha>
resid = (a * coh - alpha * coh).norm()
assert resid < 1e-10
print(f"|| a|alpha> - alpha|alpha> || = {resid:.1e}")

# Poisson statistics
p_n = np.abs(coh.full().ravel()) ** 2  # P(n)
nbar = abs(alpha) ** 2
poisson = np.array([np.exp(-nbar) * nbar**n / factorial(n) for n in range(25)])
assert np.allclose(p_n[:25], poisson, atol=1e-12)
mean_n = qt.expect(num, coh)
var_n = qt.expect(num * num, coh) - mean_n**2
assert abs(mean_n - nbar) < 1e-9 and abs(var_n - nbar) < 1e-8
print(f"<n> = {mean_n:.6f}, Var n = {var_n:.6f}  (Poisson: both equal |alpha|^2 = {nbar})")

# Minimum uncertainty with the vacuum variances
vx = qt.variance(X, coh)
vp = qt.variance(P, coh)
assert abs(vx - 1) < 1e-9 and abs(vp - 1) < 1e-9
print(f"Var X = {vx:.6f}, Var P = {vp:.6f}  (zero-point values, independent of alpha)")

# Non-orthogonality: |<alpha|beta>|^2 = exp(-|alpha - beta|^2)
beta_ = -0.5 + 1.5j
ov = abs(coh.overlap(qt.coherent(N, beta_))) ** 2
assert abs(ov - np.exp(-abs(alpha - beta_) ** 2)) < 1e-10
print(f"|<alpha|beta>|^2 = {ov:.6e} = exp(-|alpha-beta|^2)")

# Displacement operator: D(alpha)|0> = |alpha>, D^dag a D = a + alpha
D = qt.displace(N, alpha)
assert (D * qt.basis(N, 0) - coh).norm() < 1e-9
shifted = (D.dag() * a * D - a - alpha).full()
err_low = np.abs(shifted[:25, :25]).max()  # low-lying block: exact to rounding
err_edge = np.abs(shifted[:50, :50]).max()  # nearer the truncation edge: badly wrong
assert err_low < 1e-10
print(f"D(alpha)|0> = |alpha>; D^dag a D = a + alpha to {err_low:.1e} on levels < 25"
      f" (but off by {err_edge:.1f} on levels < 50: truncation error grows towards the edge)")

# Composition law (5.6): D(alpha) D(beta) = exp[(alpha beta* - alpha* beta)/2] D(alpha + beta).
# Small amplitudes, so that the low-lying block is free of truncation error.
al1, al2 = 0.7 + 0.4j, -0.3 + 0.9j  # two displacements (dimensionless)
lhs = (qt.displace(N, al1) * qt.displace(N, al2)).full()
phase = np.exp((al1 * np.conj(al2) - np.conj(al1) * al2) / 2)  # exp(i Im(al1 al2*))
rhs = (phase * qt.displace(N, al1 + al2)).full()
err_comp = np.abs(lhs - rhs)[:25, :25].max()
assert err_comp < 1e-10
assert abs(phase - np.exp(1j * (al1 * np.conj(al2)).imag)) < 1e-14
print(f"D(a)D(b) = exp(i Im(a b*)) D(a+b) to {err_comp:.1e}; phase angle = {np.angle(phase):.4f} rad"
      " = -(area of the triangle spanned in the (x, p) plane) / hbar")

# Completeness (5.8): (1/pi) int d^2 alpha |alpha><alpha| = identity, checked on levels 0..11
# by direct quadrature over a grid in the complex plane.
n_cmp = 12  # number of Fock levels on which completeness is tested
g_cmp = np.linspace(-7.0, 7.0, 141)  # grid for Re(alpha) and Im(alpha) (dimensionless)
dg = g_cmp[1] - g_cmp[0]
AL = (g_cmp[:, None] + 1j * g_cmp[None, :]).ravel()  # all grid points alpha
n_c = np.arange(n_cmp)
coef = (np.exp(-np.abs(AL[:, None]) ** 2 / 2) * AL[:, None] ** n_c
        / np.sqrt([float(factorial(k)) for k in n_c]))  # <n|alpha> for each grid point
resolution = coef.T @ coef.conj() * dg**2 / np.pi
err_res = np.abs(resolution - np.eye(n_cmp)).max()
assert err_res < 1e-6
print(f"(1/pi) int d^2alpha |alpha><alpha| = 1 on levels 0..{n_cmp - 1} to {err_res:.1e} (overcomplete basis)")

# Time evolution: alpha(t) = alpha exp(-i t)
tlist = np.linspace(0, 4 * np.pi, 201)  # time in units of 1/omega
res_c = qt.sesolve(H0, coh, tlist, e_ops=[X, X * X])
mean_x_c = np.array(res_c.expect[0])
std_x_c = np.sqrt(np.array(res_c.expect[1]) - mean_x_c**2)
classical_x = 2 * (alpha * np.exp(-1j * tlist)).real
assert np.allclose(mean_x_c, classical_x, atol=1e-5)
assert np.allclose(std_x_c, 1.0, atol=1e-5)
print("coherent state: <X>(t) = 2 Re(alpha e^{-it}) and Delta X = 1 at all times")

# %% [markdown]
# ## 2. Squeezed states
#
# qutip's squeeze(N, xi) is S(xi) = exp[(xi* a^2 - xi a^dag^2)/2], the convention
# of README eq. 6.1. For real xi = r it reduces the X variance to e^{-2r}.

# %%
r = 0.8  # squeeze parameter (dimensionless); 20 log10(e) r = 6.9 dB
S = qt.squeeze(N, r)
sq_vac = S * qt.basis(N, 0)
vx, vp = qt.variance(X, sq_vac), qt.variance(P, sq_vac)
assert abs(vx - np.exp(-2 * r)) < 1e-6 and abs(vp - np.exp(2 * r)) < 1e-6
assert abs(qt.expect(num, sq_vac) - np.sinh(r) ** 2) < 1e-6
print(f"\nsqueezed vacuum r = {r}: Var X = {vx:.5f} (e^-2r = {np.exp(-2 * r):.5f}),"
      f" Var P = {vp:.5f}, <n> = {qt.expect(num, sq_vac):.5f} (sinh^2 r = {np.sinh(r)**2:.5f})")
print(f"   squeezing = {-10 * np.log10(vx):.2f} dB below the zero-point variance")

# Bogoliubov transformation (6.2) for complex xi = r e^{i theta}:
#   S^dag a S = a cosh r - a^dag e^{i theta} sinh r.
# Squeezing spreads population towards the truncation edge much faster than displacement
# does, so the identity is tested on the lowest 8 levels only.
r_c, th_c = 0.6, 0.9  # squeeze parameter and squeeze angle (rad) for the complex-xi tests
S_c = qt.squeeze(N, r_c * np.exp(1j * th_c))
bog = (S_c.dag() * a * S_c - (a * np.cosh(r_c) - a.dag() * np.exp(1j * th_c) * np.sinh(r_c))).full()
err_bog, err_bog_edge = np.abs(bog[:8, :8]).max(), np.abs(bog[:25, :25]).max()
assert err_bog < 1e-9
# Number-basis amplitudes (6.4), including the phase (-e^{i theta} tanh r)^k
amp = (S_c * qt.basis(N, 0)).full().ravel()
amp_exact = np.array([(-np.exp(1j * th_c) * np.tanh(r_c)) ** k * np.sqrt(factorial(2 * k))
                      / (2**k * factorial(k)) / np.sqrt(np.cosh(r_c)) for k in range(8)])
assert np.allclose(amp[0:16:2], amp_exact, atol=1e-10)
print(f"   S^dag a S = a cosh r - a^dag e^(i theta) sinh r to {err_bog:.1e} on levels < 8"
      f" (error {err_bog_edge:.1e} on levels < 25: truncation); amplitudes of eq. (6.4) verified")

# Only even number states are populated: P(2m) = (2m)! tanh^{2m} r / (4^m m!^2 cosh r)
p_sq = np.abs(sq_vac.full().ravel()) ** 2
assert p_sq[1::2].max() < 1e-12
m_idx = np.arange(8)
p_even = np.array([factorial(2 * m) * np.tanh(r) ** (2 * m) / (4**m * factorial(m) ** 2 * np.cosh(r))
                   for m in m_idx])
assert np.allclose(p_sq[0:16:2], p_even, atol=1e-10)
print("   only even n populated; P(2m) matches the analytic formula")

# Displaced squeezed state under free evolution: the mean follows the classical
# orbit; the X variance breathes at 2 omega.
alpha_s = 2.5
sq = qt.displace(N, alpha_s) * sq_vac
res_s = qt.sesolve(H0, sq, tlist, e_ops=[X, X * X])
mean_x_s = np.array(res_s.expect[0])
var_x_s = np.array(res_s.expect[1]) - mean_x_s**2
var_theory = np.exp(-2 * r) * np.cos(tlist) ** 2 + np.exp(2 * r) * np.sin(tlist) ** 2
assert np.allclose(mean_x_s, 2 * alpha_s * np.cos(tlist), atol=1e-4)
assert np.allclose(var_x_s, var_theory, atol=1e-4)
print("   displaced squeezed state: Var X(t) = e^-2r cos^2 t + e^2r sin^2 t verified")

fig, ax = plt.subplots(figsize=(8, 3.8))
ax.plot(tlist / (2 * np.pi), mean_x_c, "C0", lw=1.5, label="coherent, $\\langle x\\rangle$")
ax.fill_between(tlist / (2 * np.pi), mean_x_c - std_x_c, mean_x_c + std_x_c, color="C0", alpha=0.25)
ax.plot(tlist / (2 * np.pi), mean_x_s, "C3", lw=1.5, label="squeezed ($r=0.8$), $\\langle x\\rangle$")
ax.fill_between(tlist / (2 * np.pi), mean_x_s - np.sqrt(var_x_s), mean_x_s + np.sqrt(var_x_s),
                color="C3", alpha=0.25)
ax.set_xlabel(r"time / period, $\omega t/2\pi$")
ax.set_ylabel(r"$x/x_{\rm zpf}$   (band: $\pm\Delta x$)")
ax.set_title("Mean follows the classical orbit; squeezed width breathes at $2\\omega$")
ax.legend(fontsize=8, loc="upper right")
ax.grid(alpha=0.3)
fig.tight_layout()
fig.savefig(FIG / "quadrature_dynamics.png", dpi=150, bbox_inches="tight")
plt.close(fig)

# %% [markdown]
# ## 3. Wigner functions
#
# qutip.wigner(state, xvec, yvec, g=2) uses a = (g/2)(x + i y), so with g = 2 the
# axes are Re(beta) and Im(beta) and the function integrates to 1 over d^2 beta.

# %%
bvec = np.linspace(-5, 5, 251)  # grid for Re(beta) and Im(beta) (dimensionless)
db = bvec[1] - bvec[0]
BR, BI = np.meshgrid(bvec, bvec)
rho2 = 4 * (BR**2 + BI**2)  # 4 |beta|^2


def wig(state):
    """Wigner function on the (Re beta, Im beta) grid; rows index Im beta."""
    return qt.wigner(state, bvec, bvec, g=2)


def negativity_volume(W):
    """Integral of |W| minus 1; zero if and only if W is nowhere negative."""
    return np.abs(W).sum() * db**2 - 1.0


# Number states against the Laguerre formula, eq. (8.7)
print()
for n in range(5):
    W = wig(qt.basis(N, n))
    W_exact = (2 / np.pi) * (-1) ** n * np.exp(-rho2 / 2) * eval_laguerre(n, rho2)
    assert np.allclose(W, W_exact, atol=1e-6)
    assert abs(W.sum() * db**2 - 1) < 1e-6
    centre = W[len(bvec) // 2, len(bvec) // 2]
    assert abs(centre - (2 / np.pi) * (-1) ** n) < 1e-6
    print(f"|{n}>: W(0) = {centre:+.5f} = (2/pi)(-1)^n, integral = {W.sum() * db**2:.6f},"
          f" negativity volume = {negativity_volume(W):.4f}")
assert abs(negativity_volume(wig(qt.basis(N, 0)))) < 1e-6
# Analytic negativity volume of |1>: 4 e^{-1/2} - 2
nv1 = negativity_volume(wig(qt.basis(N, 1)))
assert abs(nv1 - (4 * np.exp(-0.5) - 2)) < 1e-3
print(f"negativity volume of |1>: {nv1:.5f}, analytic 4/sqrt(e) - 2 = {4 * np.exp(-0.5) - 2:.5f}")

# Coherent, squeezed and thermal states: Gaussian and nowhere negative
W_coh = wig(coh)
W_coh_exact = (2 / np.pi) * np.exp(-2 * ((BR - alpha.real) ** 2 + (BI - alpha.imag) ** 2))
assert np.allclose(W_coh, W_coh_exact, atol=1e-6)
W_sq = wig(sq_vac)
W_sq_exact = (2 / np.pi) * np.exp(-2 * (np.exp(2 * r) * BR**2 + np.exp(-2 * r) * BI**2))
assert np.allclose(W_sq, W_sq_exact, atol=1e-6)
n_th = 1.5  # thermal occupation (dimensionless)
thermal = qt.thermal_dm(N, n_th)
W_th = wig(thermal)
W_th_exact = (2 / (np.pi * (2 * n_th + 1))) * np.exp(-2 * (BR**2 + BI**2) / (2 * n_th + 1))
assert np.allclose(W_th, W_th_exact, atol=1e-6)
for name, W in (("coherent", W_coh), ("squeezed", W_sq), ("thermal", W_th)):
    assert W.min() > -1e-6  # zero to within the truncation error of the Fock basis
    print(f"{name:9s}: min W = {W.min():+.1e} (non-negative Gaussian), matches closed form")
# Thermal state, eqs. (7.2) and (7.5): super-Poissonian number variance and entropy
var_n_th = qt.expect(num * num, thermal) - qt.expect(num, thermal) ** 2
S_th = qt.entropy_vn(thermal)  # von Neumann entropy (nats)
assert abs(var_n_th - (n_th**2 + n_th)) < 1e-8
assert abs(S_th - ((n_th + 1) * np.log(n_th + 1) - n_th * np.log(n_th))) < 1e-8
print(f"thermal  : Var n = {var_n_th:.4f} = nbar^2 + nbar (Poisson would give {n_th});"
      f" entropy = {S_th:.4f} nats = (nbar+1) ln(nbar+1) - nbar ln(nbar)")

# Overlap formula (8.3): Tr(rho1 rho2) = pi * int W1 W2 d^2beta in these units
# (2 pi hbar int W1 W2 dx dp with dx dp = 2 hbar d^2beta and W(x,p) = W(beta) / 2 hbar).
coh_near = qt.coherent(N, 0.5 + 0.3j)  # a coherent state close enough to overlap appreciably
ov_wig = np.pi * (wig(coh_near) * W_sq).sum() * db**2
ov_dir = abs(coh_near.overlap(sq_vac)) ** 2
assert abs(ov_wig - ov_dir) < 1e-6
orth = np.pi * (wig(qt.basis(N, 1)) * wig(qt.basis(N, 2))).sum() * db**2  # orthogonal states
assert abs(orth) < 1e-6
print(f"overlap from Wigner functions: {ov_wig:.6f} = |<0.5+0.3i|squeezed>|^2 = {ov_dir:.6f};"
      f" for |1>, |2>: {orth:.1e} (orthogonal, so W1 W2 integrates to zero)")

# Displaced parity (8.6): W(beta) = (2/pi) <D(beta) Pi D^dag(beta)>, tested at a few points
parity = (1j * np.pi * num).expm()  # (-1)^n
for state, label in ((qt.basis(N, 3), "|3>"), (sq_vac, "squeezed vacuum")):
    for b_pt in (0.0, 0.6 - 0.8j, -1.1 + 0.3j):
        D_b = qt.displace(N, b_pt)
        w_par = (2 / np.pi) * qt.expect(D_b * parity * D_b.dag(), state).real
        w_dir = qt.wigner(state, [np.real(b_pt)], [np.imag(b_pt)], g=2)[0, 0]
        assert abs(w_par - w_dir) < 1e-8
print("W(beta) = (2/pi) <D(beta) Pi D^dag(beta)> verified for |3> and the squeezed vacuum")

# Marginal of the Wigner function = position probability density (number state 3)
W3 = wig(qt.basis(N, 3))
marg = W3.sum(axis=0) * db  # integrate over Im beta -> density in Re beta
q_over_ell = np.sqrt(2) * bvec  # x / ell = sqrt(2) Re(beta)
H3 = 8 * q_over_ell**3 - 12 * q_over_ell
psi3 = H3 * np.exp(-q_over_ell**2 / 2) / np.sqrt(2**3 * factorial(3) * np.sqrt(np.pi))
assert np.allclose(marg, np.sqrt(2) * psi3**2, atol=1e-6)
print("marginal of W_3 over momentum equals |psi_3(x)|^2")

# Schrodinger cat: (|gamma> + |-gamma>)/norm
gamma = 2.0  # cat amplitude (dimensionless)
cat = (qt.coherent(N, gamma) + qt.coherent(N, -gamma)).unit()
mix = 0.5 * (qt.ket2dm(qt.coherent(N, gamma)) + qt.ket2dm(qt.coherent(N, -gamma)))
W_cat, W_mix = wig(cat), wig(mix)
# Closed form, eq. (8.8): two Gaussians plus an interference term
norm2 = 2 * (1 + np.exp(-2 * gamma**2))  # squared norm of |gamma> + |-gamma>
W_cat_exact = (2 / np.pi) / norm2 * (
    np.exp(-2 * ((BR - gamma) ** 2 + BI**2))
    + np.exp(-2 * ((BR + gamma) ** 2 + BI**2))
    + 2 * np.exp(-2 * (BR**2 + BI**2)) * np.cos(4 * gamma * BI)
)
assert np.allclose(W_cat, W_cat_exact, atol=1e-6)
c0 = len(bvec) // 2
assert abs(W_cat[c0, c0] - 2 / np.pi) < 1e-6
assert W_mix.min() > -1e-6 and W_cat.min() < -0.3
print(f"cat state gamma = {gamma}: matches eq. (8.8); W(0) = {W_cat[c0, c0]:.4f} (even cat: +2/pi),"
      f" min W = {W_cat.min():.4f}, negativity volume = {negativity_volume(W_cat):.4f}")
print(f"   the 50/50 mixture of the same two coherent states has min W = {W_mix.min():.1e};"
      f" fringe period in Im beta = pi/(2 gamma) = {np.pi / (2 * gamma):.3f}")

fig, axes = plt.subplots(2, 3, figsize=(11, 7.2))
panels = [
    (wig(qt.basis(N, 0)), r"vacuum $\vert 0\rangle$"),
    (W_coh, r"coherent $\vert\alpha=2+i\rangle$"),
    (W_sq, r"squeezed vacuum, $r=0.8$"),
    (W_th, r"thermal, $\bar n=1.5$"),
    (W3, r"number state $\vert 3\rangle$"),
    (W_cat, r"cat $\propto\vert 2\rangle+\vert{-2}\rangle$"),
]
vmax = 2 / np.pi
for ax, (W, title) in zip(axes.ravel(), panels):
    im = ax.pcolormesh(bvec, bvec, W, cmap="RdBu_r", vmin=-vmax, vmax=vmax, shading="auto",
                       rasterized=True)
    ax.set_title(title, fontsize=10)
    ax.set_aspect("equal")
    ax.set_xlim(-4, 4)
    ax.set_ylim(-4, 4)
for ax in axes[1]:
    ax.set_xlabel(r"Re $\beta = x/2x_{\rm zpf}$")
for ax in axes[:, 0]:
    ax.set_ylabel(r"Im $\beta = p/2p_{\rm zpf}$")
cbar = fig.colorbar(im, ax=axes, shrink=0.8, label=r"$W(\beta)$  (blue: negative)")
fig.savefig(FIG / "wigner_gallery.png", dpi=150, bbox_inches="tight")
plt.close(fig)

# %% [markdown]
# ## 4. Forced oscillator
#
# H(t)/hbar = omega a^dag a - f(t) (a + a^dag), with f(t) = F(t) x_zpf / hbar.
# Prediction (eq. 9.3): starting from |0>, the state at any time is coherent with
#   alpha(t) = i e^{-i omega t} * integral_0^t f(t') e^{i omega t'} dt'.

# %%
f0, t0, tau = 1.6, 8.0, 1.5  # pulse amplitude (units of omega), centre and width (units of 1/omega)


def f_pulse(t):
    """Dimensionless force f(t) = F(t) x_zpf / (hbar omega): a Gaussian pulse."""
    return f0 * np.exp(-((t - t0) ** 2) / (2 * tau**2))


def alpha_classical(t):
    """Classical amplitude alpha(t) of eq. (9.3), by quadrature (omega = 1)."""
    re_ = quad(lambda s: f_pulse(s) * np.cos(s), 0, t, epsabs=1e-12, epsrel=1e-12)[0]
    im_ = quad(lambda s: f_pulse(s) * np.sin(s), 0, t, epsabs=1e-12, epsrel=1e-12)[0]
    return 1j * np.exp(-1j * t) * (re_ + 1j * im_)


t_force = np.linspace(0, 16, 321)  # time (units of 1/omega)
H_forced = [H0, [-(a + a.dag()), f_pulse]]
res_f = qt.sesolve(H_forced, qt.basis(N, 0), t_force, e_ops=[num],
                   options={"store_states": True, "atol": 1e-10, "rtol": 1e-10, "nsteps": 20000})
alpha_T = alpha_classical(t_force[-1])  # predicted final amplitude
final = res_f.states[-1]
fidelity = abs(final.overlap(qt.coherent(N, alpha_T))) ** 2
assert fidelity > 1 - 1e-6
# The state is coherent at EVERY instant, not only after the pulse: check during it,
# including the moment of maximum <n>, where the oscillator holds more quanta than it keeps.
i_check = [120, 160, int(np.argmax(res_f.expect[0])), 220]  # indices into t_force
fid_mid = [abs(res_f.states[i].overlap(qt.coherent(N, alpha_classical(t_force[i])))) ** 2
           for i in i_check]
assert min(fid_mid) > 1 - 1e-6
assert np.allclose([res_f.expect[0][i] for i in i_check],
                   [abs(alpha_classical(t_force[i])) ** 2 for i in i_check], atol=1e-5)
print("\nforced oscillator: fidelity with |alpha(t)> during the pulse, at omega t = "
      + ", ".join(f"{t_force[i]:.1f}" for i in i_check) + ": "
      + ", ".join(f"{f:.7f}" for f in fid_mid))
# Closed form for a Gaussian pulse contained in the window (here to +-5.3 tau):
# |alpha|^2 = 2 pi f0^2 tau^2 exp(-omega^2 tau^2)
n_closed = 2 * np.pi * f0**2 * tau**2 * np.exp(-(tau**2))
assert abs(abs(alpha_T) ** 2 - n_closed) < 1e-4
assert abs(res_f.expect[0][-1] - n_closed) < 1e-4
print(f"   after the pulse: fidelity with predicted coherent state = {fidelity:.8f}")
print(f"   <n> final = {res_f.expect[0][-1]:.5f}; |F~(omega)|^2 / (2 m hbar omega) = {n_closed:.5f}")

p_final = np.abs(final.full().ravel()) ** 2
n_show = np.arange(14)
pois = np.array([np.exp(-n_closed) * n_closed**n / factorial(n) for n in n_show])
assert np.allclose(p_final[:14], pois, atol=1e-6)
print(f"   P(0) = {p_final[0]:.5f} = exp(-<n>) = {np.exp(-n_closed):.5f}"
      "  (the zero-quantum, 'recoil-free' probability)")

fig, axes = plt.subplots(1, 2, figsize=(11, 3.8))
ax = axes[0]
ax.plot(t_force, res_f.expect[0], "C0", label=r"$\langle n\rangle(t)$")
ax.plot(t_force, f_pulse(t_force), "k--", lw=1, label=r"force $F(t)x_{\rm zpf}/\hbar\omega$")
ax.axhline(n_closed, color="C3", lw=0.8, ls=":", label=r"$\vert\tilde F(\omega)\vert^2/2m\hbar\omega$")
ax.set_xlabel(r"$\omega t$")
ax.set_ylabel(r"quanta $\langle n\rangle$;  force ($\hbar\omega/x_{\rm zpf}$)")
ax.legend(fontsize=8)
ax.set_title("Quanta deposited by a force pulse")
ax = axes[1]
ax.bar(n_show, p_final[:14], width=0.6, label="numerical $P(n)$")
ax.plot(n_show, pois, "ko", ms=4, label="Poisson")
ax.set_xlabel("n")
ax.set_ylabel("probability")
ax.set_title("Final state is coherent: Poisson number distribution")
ax.legend(fontsize=8)
fig.tight_layout()
fig.savefig(FIG / "forced_oscillator.png", dpi=150, bbox_inches="tight")
plt.close(fig)

print("\nAll checks passed.")
