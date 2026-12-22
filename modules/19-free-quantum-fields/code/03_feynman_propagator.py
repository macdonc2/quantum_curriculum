"""Module 19, script 03: the Feynman propagator computed numerically.

What the script does
--------------------
1. One mode of frequency E (a field at fixed wavevector is one oscillator).  The frequency
   integral  D_F(t) = int dw/(2 pi) i exp(-i w t)/(w^2 - E^2 + i eps)  is done on the real
   axis with a finite eps and compared with exp(-i E_eps |t|)/(2 E_eps),
   E_eps = sqrt(E^2 - i eps), which tends to exp(-i E |t|)/(2E) (README eqs. 3.8-3.9).
   The retarded prescription, w -> w + i eps, is integrated the same way and gives
   theta(t) sin(E t)/E.  The identity D_F(t) = -i G_R(t) + D(-t) (README eq. 3.11) is checked.
   The advanced (w -> w - i eps) and anti-time-ordered (E^2 -> E^2 + i eps) prescriptions are
   integrated too and give G_A(t) = G_R(-t) and -i D_F(t)^*, completing the table of
   README section 3.3.
2. Position space in 3+1 dimensions.  The momentum integral
       D(t, r) = (1/(4 pi^2 r)) int_0^inf dp p sin(p r) exp(-i E_p (|t| - i eta))/E_p
   is evaluated numerically with a small convergence factor eta and compared with the
   closed form  m K_1(m s)/(4 pi^2 s),  s = sqrt(r^2 - (|t| - i eta)^2)  (README eq. 3.3).
   Then eta -> 0: at spacelike separation D_F is real and decays as exp(-m r); at timelike
   separation it is (i m/(8 pi tau)) H_1^(2)(m tau), tau = sqrt(t^2 - r^2), a purely
   positive-frequency wave.  The imaginary part vanishing outside the light cone is
   microcausality (README eq. 3.6).
3. Frequency domain: D_F(w, r) = int d^3p/(2 pi)^3 i exp(i p.x)/(w^2 - p^2 - m^2 + i eps)
   against  -i exp(i kappa r)/(4 pi r),  kappa = sqrt(w^2 - m^2 + i eps) with Im kappa > 0
   (README eq. 3.12): the Helmholtz Green's function, outgoing for w > 0 and, unlike the
   retarded function, with the same exp(+i|k| r) for w < 0.

Units: natural units hbar = c = 1; the mass m = 1 sets the scale.  Times and lengths are in
1/m, frequencies and momenta in m.  The 3+1-dimensional two-point function has mass
dimension 2 (units m^2); the single-mode function has units 1/m.

Expect: every assertion passes; figure figures/feynman_propagator.png with four panels.

Run from the repository root:
  .venv/bin/python modules/19-free-quantum-fields/code/03_feynman_propagator.py
"""
# %%
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import simpson
from scipy.special import hankel2, kv

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)

M = 1.0  # field mass (unit of energy)

# %% [markdown]
# ## 1. One mode: the i-epsilon prescription on the real frequency axis
#
# The integrand has poles at w = +-sqrt(E^2 - i eps): the positive one just below the real
# axis, the negative one just above.  No contour deformation is used here: the integral is
# done by brute force along the real axis with eps finite.

# %%
E_MODE = 1.0  # mode frequency E (m)
W_MAX = 400.0  # half-width of the frequency window (m)
N_W = 1_600_001  # number of frequency samples (odd, for Simpson's rule)
w = np.linspace(-W_MAX, W_MAX, N_W)  # real frequency grid (m)


def feynman_numeric(t, eps):
    """int dw/(2 pi) i e^{-iwt}/(w^2 - E^2 + i eps) on the real axis; t (1/m), eps (m^2)."""
    integrand = 1j * np.exp(-1j * w * t) / (w**2 - E_MODE**2 + 1j * eps)
    return simpson(integrand, x=w) / (2.0 * np.pi)


def feynman_exact(t, eps):
    """Residue evaluation at finite eps: e^{-i E_eps |t|}/(2 E_eps), Im E_eps < 0."""
    e_eps = np.sqrt(E_MODE**2 - 1j * eps)  # principal branch: Re > 0, Im < 0
    return np.exp(-1j * e_eps * np.abs(t)) / (2.0 * e_eps)


def retarded_numeric(t, eps):
    """-int dw/(2 pi) e^{-iwt}/((w + i eps)^2 - E^2): both poles below the real axis."""
    integrand = -np.exp(-1j * w * t) / ((w + 1j * eps) ** 2 - E_MODE**2)
    return simpson(integrand, x=w) / (2.0 * np.pi)


print("1. single mode, E = 1:")
print("     t      eps    numerical D_F              exact at finite eps        eps -> 0 limit")
t_values = np.array([-3.0, -0.7, 0.7, 3.0])  # times (1/E)
for eps in (0.2, 0.05):
    for t in t_values:
        num = feynman_numeric(t, eps)
        ex = feynman_exact(t, eps)
        lim = np.exp(-1j * E_MODE * abs(t)) / (2.0 * E_MODE)
        print(f"   {t:5.1f}   {eps:5.2f}   {num.real:+.5f}{num.imag:+.5f}i"
              f"         {ex.real:+.5f}{ex.imag:+.5f}i         {lim.real:+.5f}{lim.imag:+.5f}i")
        # truncation of the frequency window leaves an error of order 1/(pi W^2 |t|)
        assert abs(num - ex) < 1e-5

# convergence to the eps -> 0 limit is linear in eps (the pole sits eps/2E from the axis)
errs = [abs(feynman_exact(3.0, e) - np.exp(-3.0j) / 2.0) for e in (0.04, 0.02, 0.01)]
print(f"   |D_F(eps) - D_F(0)| at t = 3: {errs[0]:.4f}, {errs[1]:.4f}, {errs[2]:.4f}  (halves with eps)")
assert 1.9 < errs[0] / errs[1] < 2.1 and 1.9 < errs[1] / errs[2] < 2.1

EPS_R = 0.02  # damping used for the retarded function (m)
for t in t_values:
    num = retarded_numeric(t, EPS_R)
    ex = (t > 0) * np.sin(E_MODE * t) / E_MODE * np.exp(-EPS_R * t)
    assert abs(num - ex) < 1e-4, (t, num, ex)
    # identity D_F = -i G_R + D(-t), with D(-t) = e^{+iEt}/(2E), in the limit eps -> 0
    lhs = np.exp(-1j * E_MODE * abs(t)) / (2 * E_MODE)
    rhs = -1j * (t > 0) * np.sin(E_MODE * t) / E_MODE + np.exp(1j * E_MODE * t) / (2 * E_MODE)
    assert abs(lhs - rhs) < 1e-12
print("   retarded prescription gives theta(t) sin(Et)/E;  D_F = -i G_R + D(-t) verified")


def advanced_numeric(t, eps):
    """-int dw/(2 pi) e^{-iwt}/((w - i eps)^2 - E^2): both poles above the real axis."""
    integrand = -np.exp(-1j * w * t) / ((w - 1j * eps) ** 2 - E_MODE**2)
    return simpson(integrand, x=w) / (2.0 * np.pi)


def anti_time_ordered_numeric(t, eps):
    """-int dw/(2 pi) e^{-iwt}/(w^2 - E^2 - i eps): pole +E above the axis, -E below."""
    integrand = -np.exp(-1j * w * t) / (w**2 - E_MODE**2 - 1j * eps)
    return simpson(integrand, x=w) / (2.0 * np.pi)


# the other two rows of the table in README section 3.3 (all four are Green's functions of
# d^2/dt^2 + E^2; Feynman's is i D_F and the anti-time-ordered one is -i D_F^*)
for t in t_values:
    adv = advanced_numeric(t, EPS_R)
    adv_exact = -float(t < 0) * np.sin(E_MODE * t) / E_MODE * np.exp(EPS_R * t)  # G_A(t) = G_R(-t)
    assert abs(adv - adv_exact) < 1e-4, (t, adv, adv_exact)
    assert abs(adv - retarded_numeric(-t, EPS_R)) < 1e-4
    anti = anti_time_ordered_numeric(t, 0.05)
    assert abs(anti - (-1j) * np.conj(feynman_exact(t, 0.05))) < 1e-5, (t, anti)
    # i D_F itself, for comparison: the Feynman row of the table
    assert abs(1j * feynman_numeric(t, 0.05) - 1j * feynman_exact(t, 0.05)) < 1e-5
print("   advanced prescription gives G_R(-t); anti-time-ordered gives -i D_F^*: table of section 3.3 verified")

# %% [markdown]
# ## 2. Position space in 3+1 dimensions
#
# For t > 0 the Feynman propagator is the Wightman function
# D(x) = int d^3p/(2 pi)^3 e^{-ip.x}/(2 E_p); for t < 0 it is D(-x); both are covered by |t|.
# After the angular integral one radial integral is left.  It converges only as a
# distribution, so |t| is given a small negative imaginary part -i eta, which is the
# position-space form of the i-epsilon prescription.


# %%
def wightman_numeric(t, r, eta, p_max=None, n_p=400_001):
    """Radial momentum integral for D(|t| - i eta, r); t, r, eta in 1/m.  Units m^2."""
    if p_max is None:
        p_max = 45.0 / eta  # e^{-eta p} < 3e-20 beyond this
    p = np.linspace(0.0, p_max, n_p)  # momentum grid (m)
    e_p = np.sqrt(p**2 + M**2)  # energy (m)
    integrand = p * np.sin(p * r) * np.exp(-1j * e_p * (abs(t) - 1j * eta)) / e_p
    return simpson(integrand, x=p) / (4.0 * np.pi**2 * r)


def wightman_closed(t, r, eta):
    """m K_1(m s)/(4 pi^2 s), s = sqrt(r^2 - (|t| - i eta)^2), principal branch (Re s > 0)."""
    s = np.sqrt(r**2 - (abs(t) - 1j * eta) ** 2 + 0j)
    return M * kv(1, M * s) / (4.0 * np.pi**2 * s)


ETA = 0.05  # convergence parameter (1/m)
print("2. 3+1 dimensions, eta = 0.05/m:")
print("      t      r     numerical integral            closed form (K_1)")
points = [(0.0, 1.0), (0.5, 2.0), (1.9, 2.0), (2.1, 2.0), (4.0, 1.0), (-4.0, 1.0), (6.0, 0.3)]
for t, r in points:
    num = wightman_numeric(t, r, ETA)
    ex = wightman_closed(t, r, ETA)
    print(f"   {t:5.1f}  {r:5.1f}   {num.real:+.6e}{num.imag:+.6e}i   {ex.real:+.6e}{ex.imag:+.6e}i")
    assert abs(num - ex) < 1e-7 * max(1.0, abs(ex) / 1e-3), (t, r)

# eta -> 0 limits
ETA0 = 1e-9
# spacelike: real, positive, and equal to m K_1(m sqrt(r^2-t^2))/(4 pi^2 sqrt(r^2-t^2))
t_s, r_s = 1.0, 3.0
d_space = wightman_closed(t_s, r_s, ETA0)
sig = np.sqrt(r_s**2 - t_s**2)
assert abs(d_space.imag) < 1e-9 and abs(d_space.real - M * kv(1, M * sig) / (4 * np.pi**2 * sig)) < 1e-12
print(f"   spacelike (t=1, r=3): D_F = {d_space.real:.6e} + {d_space.imag:.1e} i  -> real:"
      " the commutator D(x) - D(-x) = 2i Im D vanishes")
# timelike: (i m/(8 pi tau)) H_1^(2)(m tau)
t_t, r_t = 5.0, 3.0
tau = np.sqrt(t_t**2 - r_t**2)
d_time = wightman_closed(t_t, r_t, ETA0)
d_hankel = 1j * M / (8.0 * np.pi * tau) * hankel2(1, M * tau)
print(f"   timelike  (t=5, r=3): D_F = {d_time.real:+.6e}{d_time.imag:+.6e}i,"
      f"  (i m/8 pi tau) H1^(2)(m tau) = {d_hankel.real:+.6e}{d_hankel.imag:+.6e}i")
assert abs(d_time - d_hankel) < 1e-8
# massless limit: 1/(4 pi^2 (r^2 - t^2)) at spacelike separation
m_small = 1e-5
s0 = np.sqrt(r_s**2 - t_s**2)
assert abs(m_small * kv(1, m_small * s0) / (4 * np.pi**2 * s0) - 1.0 / (4 * np.pi**2 * s0**2)) < 1e-9
# large spacelike separation: exponential decay with the Compton wavelength
r_far = 12.0
asym = M**2 / (4 * np.pi**2) * np.sqrt(np.pi / 2) * (M * r_far) ** -1.5 * np.exp(-M * r_far)
assert abs(wightman_closed(0.0, r_far, ETA0).real / asym - 1.0) < 0.04  # next term is 3/(8 m r)
print(f"   equal-time correlation at m r = 12: {wightman_closed(0.0, r_far, ETA0).real:.3e}"
      f"  (asymptote ~ exp(-m r): {asym:.3e})")

# %% [markdown]
# ## 3. Frequency domain: the Helmholtz Green's function with a Feynman boundary condition
#
# D_F(w, r) = (i/(2 pi^2 r)) int_0^inf dp p sin(p r)/(kappa^2 - p^2), kappa^2 = w^2 - m^2 + i eps.
# The integrand falls only as 1/p, so split p/(kappa^2 - p^2) = -1/p + kappa^2/(p (kappa^2 - p^2));
# the first piece is int_0^inf sin(p r)/p dp = pi/2 exactly, the rest converges absolutely.


# %%
def feynman_freq_numeric(omega, r, eps, p_max=4000.0, n_p=4_000_001):
    """Numerical D_F(omega, r) at finite eps; omega (m), r (1/m), eps (m^2).  Units m."""
    kappa2 = omega**2 - M**2 + 1j * eps
    p = np.linspace(0.0, p_max, n_p)[1:]  # skip p = 0, where the integrand has a finite limit
    integrand = kappa2 * np.sin(p * r) / (p * (kappa2 - p**2))
    limit0 = r + 0j  # value of the integrand at p -> 0: kappa2 * r / kappa2
    full = np.concatenate(([limit0], integrand))
    rest = simpson(full, x=np.linspace(0.0, p_max, n_p))
    return 1j / (2.0 * np.pi**2 * r) * (-np.pi / 2.0 + rest)


def feynman_freq_closed(omega, r, eps):
    """-i e^{i kappa r}/(4 pi r) with Im kappa > 0."""
    kappa = np.sqrt(omega**2 - M**2 + 1j * eps + 0j)  # principal branch has Im kappa > 0 for eps > 0
    return -1j * np.exp(1j * kappa * r) / (4.0 * np.pi * r)


def retarded_freq_closed(omega, r, eps):
    """Peskin's D_R(w, r) = -i G_R: -i e^{i kappa_R r}/(4 pi r), kappa_R = sqrt((w + i eps)^2 - m^2)."""
    kappa = np.sqrt((omega + 1j * eps) ** 2 - M**2 + 0j)
    kappa = np.where(kappa.imag < 0, -kappa, kappa)  # decaying root
    return -1j * np.exp(1j * kappa * r) / (4.0 * np.pi * r)


EPS3 = 0.1  # finite epsilon (m^2)
R3 = 2.5  # radius (1/m)
print("3. frequency domain, r = 2.5/m, eps = 0.1 m^2:")
for omega in (1.6, -1.6, 0.5):
    num = feynman_freq_numeric(omega, R3, EPS3)
    ex = feynman_freq_closed(omega, R3, EPS3)
    print(f"   omega = {omega:+.1f} m: numerical {num.real:+.6f}{num.imag:+.6f}i,"
          f"  -i e^(i kappa r)/(4 pi r) = {ex.real:+.6f}{ex.imag:+.6f}i")
    assert abs(num - ex) < 2e-6
# Feynman: same function for +omega and -omega; retarded: complex conjugate wavenumber
f_plus, f_minus = feynman_freq_closed(1.6, R3, 1e-9), feynman_freq_closed(-1.6, R3, 1e-9)
r_plus, r_minus = retarded_freq_closed(1.6, R3, 1e-9), retarded_freq_closed(-1.6, R3, 1e-9)
k_real = np.sqrt(1.6**2 - M**2)  # real wavenumber |k| (m)
assert abs(f_plus - f_minus) < 1e-8
assert abs(r_plus - f_plus) < 1e-8  # positive frequencies: Feynman = retarded
assert abs(r_minus - (-1j) * np.exp(-1j * k_real * R3) / (4 * np.pi * R3)) < 1e-8  # e^{-i|k|r} for w<0
print("   Feynman: exp(+i|k|r) for both signs of omega; retarded: exp(+i|k|r) for omega > 0,"
      " exp(-i|k|r) for omega < 0")
# below threshold the field is evanescent with decay length 1/sqrt(m^2 - w^2)
ev = feynman_freq_closed(0.5, R3, 1e-12)
assert abs(ev - (-1j) * np.exp(-np.sqrt(M**2 - 0.25) * R3) / (4 * np.pi * R3)) < 1e-10

# %% [markdown]
# ## Figure

# %%
fig, axes = plt.subplots(2, 2, figsize=(11, 8.5))

ax = axes[0, 0]
tt = np.linspace(-12, 12, 481)
ax.plot(tt, (np.exp(-1j * E_MODE * np.abs(tt)) / 2).real, "k-", lw=2, label=r"$\epsilon\to0$: Re $e^{-iE|t|}/2E$")
for eps, ls in ((0.4, ":"), (0.1, "--")):
    ax.plot(tt, feynman_exact(tt, eps).real, ls, label=rf"Feynman, $\epsilon={eps}$")
ax.plot(tt, (tt > 0) * np.sin(E_MODE * tt) / E_MODE / 2, color="C3", lw=1,
        label=r"retarded $\frac{1}{2}\theta(t)\sin(Et)/E$")
ax.set_xlabel("$Et$")
ax.set_ylabel("propagator of one mode (units $1/E$)")
ax.set_title("(a) one mode: Feynman versus retarded")
ax.legend(fontsize=8)

ax = axes[0, 1]
for label, pts, mk in (("retarded", [(-1, -0.25), (1, -0.25)], "v"),
                       ("advanced", [(-1, 0.25), (1, 0.25)], "^"),
                       ("Feynman", [(-1, 0.12), (1, -0.12)], "o"),
                       ("anti-time-ordered", [(-1, -0.12), (1, 0.12)], "s")):
    xs, ys = zip(*pts)
    ax.plot(xs, ys, mk, ms=9, label=label, fillstyle="none" if label != "Feynman" else "full")
ax.axhline(0, color="k", lw=0.8)
ax.axvline(0, color="k", lw=0.8)
ax.set_xlim(-2, 2)
ax.set_ylim(-0.6, 0.6)
ax.set_xticks([-1, 1])
ax.set_xticklabels([r"$-E_{\mathbf{p}}$", r"$+E_{\mathbf{p}}$"])
ax.set_yticks([])
ax.set_xlabel(r"Re $p^0$")
ax.set_ylabel(r"Im $p^0$")
ax.set_title("(b) pole positions for the four prescriptions")
ax.legend(fontsize=8, loc="upper center", ncol=2)

ax = axes[1, 0]
r_fix = 3.0  # fixed spatial separation (1/m)
t_line = np.linspace(0.0, 9.0, 901)
d_line = np.array([wightman_closed(t, r_fix, 0.02) for t in t_line])
ax.plot(t_line, d_line.real * 1e3, label="Re $D_F$")
ax.plot(t_line, d_line.imag * 1e3, label="Im $D_F$")
ax.axvline(r_fix, color="k", ls=":", lw=0.8)
ax.set_ylim(-12, 12)
ax.set_xlabel("$mt$   (light cone at $mt=3$)")
ax.set_ylabel(r"$D_F(t,r)\times10^{3}$  (units $m^2$)")
ax.set_title(r"(c) $D_F$ at $mr=3$: real outside the cone ($\eta=0.02/m$)")
ax.legend()

ax = axes[1, 1]
rr = np.linspace(0.3, 12, 400)
om = 1.6
ax.plot(rr, (4 * np.pi * rr * feynman_freq_closed(om, rr, 1e-9) * 1j).real, label=r"Feynman, $\omega=\pm1.6m$: Re")
ax.plot(rr, (4 * np.pi * rr * feynman_freq_closed(om, rr, 1e-9) * 1j).imag, label=r"Feynman, $\omega=\pm1.6m$: Im")
ax.plot(rr, (4 * np.pi * rr * retarded_freq_closed(-om, rr, 1e-9) * 1j).imag, "--",
        label=r"retarded, $\omega=-1.6m$: Im")
ax.plot(rr, (4 * np.pi * rr * feynman_freq_closed(0.5, rr, 1e-9) * 1j).real, "k:", label=r"$\omega=0.5m$ (evanescent)")
ax.set_xlabel("$mr$")
ax.set_ylabel(r"$4\pi r\, i\,\tilde D(\omega,r) = e^{i\kappa r}$")
ax.set_title("(d) frequency domain: boundary condition at large $r$")
ax.legend(fontsize=8)

fig.tight_layout()
fig.savefig(FIG / "feynman_propagator.png", dpi=150, bbox_inches="tight")
print("figure written:", FIG / "feynman_propagator.png")
