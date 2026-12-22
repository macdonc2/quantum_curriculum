"""Module 20, script 04: the one-loop integrals of phi^4 theory, numerically.

What the script does
--------------------
1. Wick rotation on one mode: the Minkowski frequency integral of the Feynman propagator,
   done along the real axis with a finite i*eps, equals the Euclidean integral
   int dk4/(2 pi) 1/(k4^2 + E^2) = 1/(2E).
2. The tadpole (README eqs. 8.1-8.2),
       I1 = int d^4k_E/(2 pi)^4 1/(k_E^2 + m^2),   Sigma = lambda I1/2,
   with a four-dimensional cutoff against (1/16 pi^2)[L^2 - m^2 ln(1 + L^2/m^2)], and with
   a cutoff on the spatial momentum only.  The quadratically divergent coefficient depends
   on the regulator; the coefficient of m^2 ln m^2 does not.
3. The bubble (README eqs. 8.3-8.5).  The subtracted integral
       B(p_E^2) - B(0) = int d^4l/(2 pi)^4 [1/((l^2+m^2)((l+p)^2+m^2)) - 1/(l^2+m^2)^2]
   is finite.  It is evaluated directly as a two-dimensional integral over |l| and the
   angle, with no Feynman parameter, and compared with the Feynman-parameter form
   -(1/16 pi^2) int_0^1 dx ln(1 + x(1-x) p_E^2/m^2) and with the closed form.
4. Continuation to all real s = p^2: L(s) = int_0^1 dx ln(1 - x(1-x) s/m^2 - i eps) against
   the closed forms below, between and above s = 0 and the threshold s = 4 m^2.  Above
   threshold Im L = -pi beta, beta = sqrt(1 - 4m^2/s).
5. Optical theorem (README eqs. 9.2-9.3): Im M(forward) = lambda^2 beta/(32 pi)
   = 2 E_cm p_cm sigma_tot with sigma_tot = lambda^2/(32 pi s).
6. Dispersion relation (README eq. 9.5): the real part of L rebuilt from its imaginary
   part, a Kramers-Kronig relation in the variable s.
7. Regulators: the d-dimensional master formula (README eq. 8.6) checked by radial
   quadrature at non-integer d and expanded near d = 4; cutoff and dimensional
   regularisation give the same s-dependence.
8. The renormalised amplitude (README eq. 8.8) and the logarithmic growth of the effective
   coupling, d(-Re M)/d ln s -> 3 lambda^2/(32 pi^2).

Units: natural units with the mass m = 1 as the unit of energy.  I1 has mass dimension 2;
the bubble, L and the amplitude M are dimensionless.

Expect: every assertion passes; figure figures/one_loop_integrals.png with four panels.

Run from the repository root:
  .venv/bin/python modules/20-interacting-fields/code/04_one_loop_integrals.py
"""
# %%
from math import asinh, atan, gamma, log, pi, sqrt
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import quad

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)

M = 1.0  # field mass: the unit of energy
EULER_GAMMA = 0.5772156649015329  # Euler-Mascheroni constant

# %% [markdown]
# ## 1. Wick rotation on a single mode

# %%
E_MODE = 1.3  # mode energy sqrt(k^2 + m^2) (units of m)
EPS = 1e-3  # finite i*epsilon (units of m^2)


def mink_integrand(k0):
    """i/(2 pi (k0^2 - E^2 + i eps)): integrand of the Minkowski frequency integral."""
    return 1j / (2.0 * pi * (k0 * k0 - E_MODE**2 + 1j * EPS))


def real_axis(part):
    """2 * int_0^inf of one part of the integrand; the near-pole region is split off."""
    near = quad(lambda k: part(mink_integrand(k)), 0.0, 2.0 * E_MODE, points=[E_MODE],
                limit=800, epsabs=1e-12, epsrel=1e-11)[0]
    far = quad(lambda k: part(mink_integrand(k)), 2.0 * E_MODE, np.inf, limit=400,
               epsabs=1e-12, epsrel=1e-11)[0]
    return 2.0 * (near + far)


mink = real_axis(np.real) + 1j * real_axis(np.imag)
eucl = quad(lambda k4: 1.0 / (2.0 * pi * (k4 * k4 + E_MODE**2)), -np.inf, np.inf)[0]
finite_eps = 1.0 / (2.0 * np.sqrt(E_MODE**2 - 1j * EPS))
print("1. Wick rotation, one mode")
print(f"   Minkowski, real axis, eps = {EPS}: {mink:.6f}   (1/(2 sqrt(E^2 - i eps)) = {finite_eps:.6f})")
print(f"   Euclidean: {eucl:.6f}   1/(2E) = {0.5 / E_MODE:.6f}")
assert abs(mink - finite_eps) < 1e-6
assert abs(eucl - 0.5 / E_MODE) < 1e-10
assert abs(mink - eucl) < EPS  # they agree as eps -> 0

# %% [markdown]
# ## 2. The tadpole with two different cutoffs


# %%
def tadpole_4d_numeric(cut):
    """I1 with |k_E| < cut by radial quadrature; the 3-sphere has area 2 pi^2."""
    val, _ = quad(lambda k: k**3 / (k * k + M * M), 0.0, cut, epsrel=1e-12)
    return 2.0 * pi**2 * val / (2.0 * pi) ** 4


def tadpole_4d_exact(cut, m=M):
    """(1/16 pi^2)[cut^2 - m^2 ln(1 + cut^2/m^2)]."""
    return (cut**2 - m * m * log(1.0 + cut**2 / (m * m))) / (16.0 * pi**2)


def tadpole_3d_exact(cut, m=M):
    """<phi^2> = int d^3p/((2 pi)^3 2 E_p) with |p| < cut: the k0 integral done first."""
    return (cut * sqrt(cut**2 + m * m) - m * m * asinh(cut / m)) / (8.0 * pi**2)


print("\n2. Tadpole integral I1 (units of m^2)")
for cut in (10.0, 100.0, 1000.0):
    num, exact = tadpole_4d_numeric(cut), tadpole_4d_exact(cut)
    num3 = quad(lambda p: p * p / np.sqrt(p * p + M * M), 0.0, cut, epsrel=1e-12)[0] / (4.0 * pi**2)
    print(f"   cutoff {cut:6.0f}: 4D numeric {num:.6e}, closed form {exact:.6e}; 3D cutoff {num3:.6e}")
    assert abs(num / exact - 1.0) < 1e-9
    assert abs(num3 / tadpole_3d_exact(cut) - 1.0) < 1e-9
cut = 1.0e3
ratio_quadratic = tadpole_3d_exact(cut) / tadpole_4d_exact(cut)
print(f"   ratio of the two at cutoff 1000: {ratio_quadratic:.4f} (the Lambda^2 coefficients differ by 2)")
assert abs(ratio_quadratic - 2.0) < 1e-3


def second_derivative_in_m2(fun, cut, h=1e-3):
    """d^2 fun/d(m^2)^2 at m = 1 by central differences."""
    f = [fun(cut, sqrt(1.0 + j * h)) for j in (-1, 0, 1)]
    return (f[0] - 2.0 * f[1] + f[2]) / h**2


d2_4, d2_3 = (second_derivative_in_m2(fn, cut) for fn in (tadpole_4d_exact, tadpole_3d_exact))
print(f"   d^2 I1/d(m^2)^2: 4D cutoff {d2_4:.6e}, 3D cutoff {d2_3:.6e}, universal +1/(16 pi^2 m^2) = "
      f"{1 / (16 * pi**2):.6e}")
assert abs(d2_4 * 16 * pi**2 - 1.0) < 1e-3 and abs(d2_3 * 16 * pi**2 - 1.0) < 1e-3

# %% [markdown]
# ## 3. The bubble at Euclidean momentum: direct integration against Feynman parameters

# %%
# Gauss-Legendre nodes for the angle (theta in [0, pi]) and the mapped radius
N_TH, N_R = 160, 600
th_nodes, th_w = np.polynomial.legendre.leggauss(N_TH)
theta = 0.5 * pi * (th_nodes + 1.0)
th_w = 0.5 * pi * th_w
u_nodes, u_w = np.polynomial.legendre.leggauss(N_R)
u = 0.5 * (u_nodes + 1.0)  # u in (0, 1), radius l = u/(1-u)
u_w = 0.5 * u_w
ell = u / (1.0 - u)
jac = 1.0 / (1.0 - u) ** 2


def bubble_subtracted_direct(p_e):
    """B(p_E^2) - B(0) as a 2D integral; d^4l = 4 pi l^3 dl sin^2(theta) dtheta."""
    l2 = ell[:, None] ** 2
    lp2 = l2 + p_e**2 + 2.0 * ell[:, None] * p_e * np.cos(theta)[None, :]
    integrand = 1.0 / ((l2 + M * M) * (lp2 + M * M)) - 1.0 / (l2 + M * M) ** 2
    angular = (integrand * (np.sin(theta) ** 2 * th_w)[None, :]).sum(axis=1)
    radial = np.sum(angular * ell**3 * jac * u_w)
    return 4.0 * pi * radial / (2.0 * pi) ** 4


def bubble_subtracted_feynman(p_e):
    """-(1/16 pi^2) int_0^1 dx ln(1 + x(1-x) p_E^2/m^2)."""
    val, _ = quad(lambda x: log(1.0 + x * (1.0 - x) * p_e**2 / M**2), 0.0, 1.0, epsrel=1e-12)
    return -val / (16.0 * pi**2)


def l_closed(s):
    """Closed form of L(s) = int_0^1 dx ln(1 - x(1-x)s/m^2 - i eps), complex, any real s."""
    if abs(s) < 1e-12:
        return 0.0 + 0.0j
    if s < 0.0:
        beta = sqrt(1.0 - 4.0 * M * M / s)
        return complex(-2.0 + beta * log((beta + 1.0) / (beta - 1.0)))
    if s < 4.0 * M * M:
        a = sqrt(4.0 * M * M / s - 1.0)
        return complex(-2.0 + 2.0 * a * atan(1.0 / a))
    beta = sqrt(1.0 - 4.0 * M * M / s)
    if beta == 0.0:
        return complex(-2.0)
    return -2.0 + beta * log((1.0 + beta) / (1.0 - beta)) - 1j * pi * beta


print("\n3. Subtracted bubble B(p_E^2) - B(0) at Euclidean momentum")
P_E_LIST = (0.5, 1.0, 2.0, 5.0, 10.0)  # Euclidean momenta |p_E| (units of m)
direct_vals, feyn_vals = [], []
for p_e in P_E_LIST:
    direct = bubble_subtracted_direct(p_e)
    feyn = bubble_subtracted_feynman(p_e)
    closed = -l_closed(-p_e**2).real / (16.0 * pi**2)
    direct_vals.append(direct)
    feyn_vals.append(feyn)
    print(f"   |p_E| = {p_e:5.1f}: direct 4D {direct:.8e}, Feynman parameter {feyn:.8e}, closed form {closed:.8e}")
    assert abs(direct / feyn - 1.0) < 2e-5
    assert abs(feyn / closed - 1.0) < 1e-9

# %% [markdown]
# ## 4. All real s: threshold and the imaginary part


# %%
def l_numeric(s, eps=1e-7):
    """L(s) by quadrature of the complex logarithm with a small i*eps."""
    pts = None
    if s > 4.0 * M * M:
        beta = sqrt(1.0 - 4.0 * M * M / s)
        pts = [0.5 * (1.0 - beta), 0.5 * (1.0 + beta)]
    re = quad(lambda x: np.log(1.0 - x * (1.0 - x) * s / M**2 - 1j * eps).real, 0.0, 1.0,
              points=pts, limit=400, epsabs=1e-11, epsrel=1e-11)[0]
    im = quad(lambda x: np.log(1.0 - x * (1.0 - x) * s / M**2 - 1j * eps).imag, 0.0, 1.0,
              points=pts, limit=400, epsabs=1e-11, epsrel=1e-11)[0]
    return re + 1j * im


print("\n4. L(s) for real s (threshold at s = 4)")
for s in (-50.0, -3.0, 1.0, 3.9, 4.1, 9.0, 100.0):
    num, closed = l_numeric(s), l_closed(s)
    print(f"   s = {s:6.1f}: numeric {num.real:+.6f} {num.imag:+.6f}i   closed {closed.real:+.6f} {closed.imag:+.6f}i")
    assert abs(num - closed) < 2e-5
assert abs(l_closed(3.999999).real - l_closed(4.000001).real) < 1e-2  # continuous across threshold
# small-s expansion: L = -s/(6 m^2) - s^2/(60 m^4) + ...
assert abs(l_closed(0.01).real + 0.01 / 6.0 + 0.01**2 / 60.0) < 1e-8
# large-s behaviour: L -> ln(s/m^2) - 2 - i pi
assert abs(l_closed(1e8) - (log(1e8) - 2.0 - 1j * pi)) < 1e-6

# %% [markdown]
# ## 5. The optical theorem at order lambda^2
#
# M = -lambda - (lambda^2/32 pi^2)[L(s) + L(t) + L(u) + const].  In the forward direction
# t = 0, u = 4m^2 - s < 0, and only L(s) has an imaginary part.

# %%
LAM = 0.776  # coupling (dimensionless); the Higgs-like value of script 02
print("\n5. Optical theorem")
for s in (5.0, 16.0, 400.0):
    beta = sqrt(1.0 - 4.0 / s)
    im_forward = -(LAM**2 / (32.0 * pi**2)) * l_numeric(s).imag
    p_cm, e_cm = 0.5 * sqrt(s) * beta, sqrt(s)
    sigma_tot = LAM**2 / (32.0 * pi * s)  # lowest-order total cross section (units of 1/m^2)
    rhs = 2.0 * e_cm * p_cm * sigma_tot
    print(f"   s = {s:6.1f}: Im M(forward) = {im_forward:.8f},  2 E_cm p_cm sigma_tot = {rhs:.8f}")
    assert abs(im_forward / rhs - 1.0) < 1e-5

# %% [markdown]
# ## 6. Dispersion relation: the real part from the imaginary part
#
# L(s) = (s/pi) int_{4m^2}^inf ds' Im L(s')/(s'(s' - s)),  Im L(s') = -pi beta(s').


# %%
def l_dispersive(s):
    """Real part of L(s) from the once-subtracted dispersion integral (principal value)."""
    def spectral(sp):
        return -sqrt(1.0 - 4.0 / sp) / sp  # Im L/(pi s')

    if s < 4.0:
        val = quad(lambda sp: spectral(sp) / (sp - s), 4.0, np.inf, limit=400, epsrel=1e-11)[0]
    else:
        near = quad(spectral, 4.0, 2.0 * s, weight="cauchy", wvar=s, limit=400, epsrel=1e-11)[0]
        far = quad(lambda sp: spectral(sp) / (sp - s), 2.0 * s, np.inf, limit=400, epsrel=1e-11)[0]
        val = near + far
    return s * val


print("\n6. Dispersion relation")
S_DISP = (-20.0, -3.0, 2.0, 9.0, 50.0)  # values of s (units of m^2)
for s in S_DISP:
    disp, closed = l_dispersive(s), l_closed(s).real
    print(f"   s = {s:6.1f}: dispersive {disp:+.7f}   closed form {closed:+.7f}")
    assert abs(disp - closed) < 1e-6

# %% [markdown]
# ## 7. Regulators


# %%
def master_numeric(d, delta):
    """int d^dl/(2 pi)^d 1/(l^2 + Delta)^2 by radial quadrature (converges for d < 4)."""
    area = 2.0 * pi ** (d / 2.0) / gamma(d / 2.0)
    val, _ = quad(lambda l: l ** (d - 1.0) / (l * l + delta) ** 2, 0.0, np.inf, epsrel=1e-12)
    return area * val / (2.0 * pi) ** d


def master_formula(d, delta):
    """Gamma(2 - d/2) Delta^{d/2-2}/(4 pi)^{d/2}."""
    return gamma(2.0 - d / 2.0) * delta ** (d / 2.0 - 2.0) / (4.0 * pi) ** (d / 2.0)


print("\n7. Dimensional regularisation")
for d in (2.0, 3.0, 3.5, 3.9):
    num, form = master_numeric(d, 1.7), master_formula(d, 1.7)
    print(f"   d = {d:3.1f}: radial quadrature {num:.8e}, Gamma-function formula {form:.8e}")
    assert abs(num / form - 1.0) < 1e-8
eps_d = 1e-3  # 4 - d
delta_test = 1.7
pole_form = (2.0 / eps_d - EULER_GAMMA + log(4.0 * pi) - log(delta_test)) / (16.0 * pi**2)
print(f"   d = 4 - {eps_d}: formula {master_formula(4.0 - eps_d, delta_test):.6f}, "
      f"(1/16 pi^2)(2/eps - gamma + ln 4 pi - ln Delta) = {pole_form:.6f}")
assert abs(master_formula(4.0 - eps_d, delta_test) - pole_form) < 1e-4


def v_cutoff(s, cut):
    """V(s) with a cutoff on the shifted Euclidean loop momentum, for s < 4 m^2."""
    def f(x):
        delta = M * M - x * (1.0 - x) * s
        return log(1.0 + cut**2 / delta) - cut**2 / (cut**2 + delta)

    return -quad(f, 0.0, 1.0, epsrel=1e-12)[0] / (32.0 * pi**2)


CUT = 1.0e4  # cutoff (units of m)
for s in (-30.0, -2.0, 3.0):
    diff_cut = v_cutoff(s, CUT) - v_cutoff(0.0, CUT)
    diff_dr = l_closed(s).real / (32.0 * pi**2)
    assert abs(diff_cut - diff_dr) < 1e-8
print(f"   V(s) - V(0) is the same with a cutoff of {CUT:.0e} m and in dimensional regularisation;")
print(f"   V(0) itself: cutoff {v_cutoff(0.0, CUT):.5f} = -(1/32 pi^2)[ln(Lambda^2/m^2) - 1] = "
      f"{-(log(CUT**2) - 1.0) / (32 * pi**2):.5f}")
assert abs(v_cutoff(0.0, CUT) + (log(CUT**2) - 1.0) / (32.0 * pi**2)) < 1e-8

# %% [markdown]
# ## 8. The renormalised amplitude and the growth of the coupling
#
# Renormalisation condition: M = -lambda at s = 4m^2, t = u = 0.


# %%
def amplitude(s, cos_theta, lam=LAM):
    """One-loop 2 -> 2 amplitude M(s, t, u), renormalised at threshold (dimensionless)."""
    t = -0.5 * (s - 4.0) * (1.0 - cos_theta)
    u = -0.5 * (s - 4.0) * (1.0 + cos_theta)
    bracket = (l_closed(s) - l_closed(4.0)) + l_closed(t) + l_closed(u)
    return -lam - lam**2 * bracket / (32.0 * pi**2)


assert abs(amplitude(4.0, 0.0) + LAM) < 1e-12
s_hi = np.array([1e6, 1e7])
slope = (-(amplitude(s_hi[1], 0.0).real) + amplitude(s_hi[0], 0.0).real) / log(s_hi[1] / s_hi[0])
print("\n8. Renormalised amplitude at 90 degrees")
print(f"   d(-Re M)/d ln s at large s: {slope:.6e};  3 lambda^2/(32 pi^2) = {3 * LAM**2 / (32 * pi**2):.6e}")
assert abs(slope / (3.0 * LAM**2 / (32.0 * pi**2)) - 1.0) < 1e-4
for rs in (2.0, 3.0, 10.0, 100.0):
    amp = amplitude(rs * rs, 0.0)
    print(f"   sqrt(s) = {rs:5.1f} m: M = {amp.real:+.5f} {amp.imag:+.5f}i   (tree level {-LAM:+.5f})")

# %% [markdown]
# ## Figure

# %%
fig, axes = plt.subplots(2, 2, figsize=(11, 8.5))

ax = axes[0, 0]
cuts = np.logspace(0.3, 3, 60)
ax.loglog(cuts, [tadpole_4d_exact(c) for c in cuts], label="4D Euclidean cutoff")
ax.loglog(cuts, [tadpole_3d_exact(c) for c in cuts], "--", label="cutoff on spatial momentum")
ax.loglog(cuts, cuts**2 / (16 * pi**2), "k:", lw=0.8, label=r"$\Lambda^2/16\pi^2$")
ax.set_xlabel(r"cutoff $\Lambda/m$")
ax.set_ylabel(r"$I_1/m^2=2\Sigma/\lambda m^2$")
ax.set_title("(a) tadpole: quadratic divergence, regulator dependent")
ax.legend(fontsize=8)

ax = axes[0, 1]
pe_grid = np.linspace(0.05, 10.0, 80)
ax.plot(pe_grid, [-(16 * pi**2) * bubble_subtracted_feynman(p) for p in pe_grid], "k-", lw=1,
        label="Feynman parameter")
ax.plot(P_E_LIST, -(16 * pi**2) * np.array(direct_vals), "ro", label="direct 4D quadrature")
ax.plot(pe_grid, np.log(pe_grid**2) - 2.0, "b:", lw=1, label=r"$\ln(p_E^2/m^2)-2$")
ax.set_ylim(-0.5, 3.2)
ax.set_xlabel(r"Euclidean momentum $|p_E|/m$")
ax.set_ylabel(r"$-16\pi^2\,[B(p_E^2)-B(0)]$")
ax.set_title("(b) subtracted bubble: finite, regulator independent")
ax.legend(fontsize=8)

ax = axes[1, 0]
s_grid = np.concatenate([np.linspace(-20, 3.99, 200), np.linspace(4.0, 55, 300)])
l_vals = np.array([l_closed(s) for s in s_grid])
ax.plot(s_grid, l_vals.real, "C0", label=r"Re $L(s)$")
ax.plot(s_grid, l_vals.imag, "C3", label=r"Im $L(s)=-\pi\beta\,\theta(s-4m^2)$")
ax.plot(S_DISP, [l_dispersive(s) for s in S_DISP], "ko", ms=5, label="Re $L$ from dispersion integral")
ax.axvline(4.0, color="gray", ls=":", lw=0.8)
ax.set_xlabel(r"$s/m^2$")
ax.set_ylabel(r"$L(s)$")
ax.set_title("(c) threshold at $s=4m^2$: cusp and imaginary part")
ax.legend(fontsize=8)

ax = axes[1, 1]
rs_grid = np.logspace(np.log10(2.0), 3, 200)
amps = np.array([amplitude(r * r, 0.0) for r in rs_grid])
ax.semilogx(rs_grid, -amps.real / LAM, "C0", label=r"$-\mathrm{Re}\,\mathcal{M}/\lambda$")
ax.semilogx(rs_grid, amps.imag / LAM, "C3", label=r"$\mathrm{Im}\,\mathcal{M}/\lambda$")
ax.semilogx(rs_grid, np.ones_like(rs_grid), "k:", lw=0.8, label="tree level")
ax.set_xlabel(r"$\sqrt{s}/m$")
ax.set_ylabel("amplitude at $90^\\circ$ in units of $\\lambda$")
ax.set_title(rf"(d) one-loop amplitude, $\lambda={LAM}$")
ax.legend(fontsize=8)

fig.tight_layout()
fig.savefig(FIG / "one_loop_integrals.png", dpi=150, bbox_inches="tight")
print("\nSaved", FIG / "one_loop_integrals.png")
