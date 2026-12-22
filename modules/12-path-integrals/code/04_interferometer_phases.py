"""Module 12, script 04: interferometer phases from the action.

Equations used (README numbering):
  (2.8)  classical action in a uniform field: S = m(zb-za)^2/2T - m g (za+zb) T/2 - m g^2 T^3/24
  (W1.1) phase of a light-pulse interferometer:
         Delta phi = (S_1 - S_2)/hbar + (laser phases) + (separation phase)
  (W1.2) uniform gravity: Delta phi = -k g T^2
  (W1.3) with a gravity gradient: Delta phi = -k T^2 [ g - G (z0 + vbar0 T) + (7/12) G g T^2 ]
  (4.3)  Aharonov-Bohm phase q Phi / hbar between two classes of paths
  (4.5)  superconducting flux quantum Phi_s = h/2e
  (4.6)  dc SQUID critical current 2 I_0 |cos(pi Phi / Phi_s)|

Parts
-----
A. Symbolic (sympy): the action along the two arms of a pi/2 - pi - pi/2 interferometer in
   uniform gravity is the same, and the laser phases sum to -k g T^2.
B. Numerical, caesium fountain of Peters, Chung and Chu (T = 160 ms): the full phase with a
   gravity gradient, from actions + laser phases + separation phase, against the midpoint
   rule k [zbar(0) - 2 zbar(T) + zbar(2T)] and the first-order formula (W1.3). Also checks
   that propagation + separation phases sum to -(k/2)(z2 - z1) at the last pulse, the
   identity behind the midpoint rule.
C. Aharonov-Bohm: two-slit pattern of 150 keV electrons from the free propagator, with a
   flux between the slits. Fringes shift under a fixed envelope; flux h/e restores the pattern.
D. Flux quantum and the dc SQUID interference pattern: (4.6) is checked against a direct
   numerical maximisation of I_0 (sin delta_1 + sin delta_2) at fixed delta_1 - delta_2.

Expect: all assertions pass; figure figures/interferometer_phases.png (four panels).
"""
# %%
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import sympy as sp
from scipy import constants as const
from scipy.special import fresnel

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)

HBAR = const.hbar  # J s
H = const.h  # J s
E_CH = const.e  # C

# %% [markdown]
# ## A. Uniform gravity, symbolically
#
# Arm 1 takes the photon momentum hbar k at t = 0 and gives it back at t = T. Arm 2 takes it
# at t = T and gives it back at t = 2T. Absorbing a photon at height z multiplies the
# amplitude by exp(+i k z); emitting one multiplies it by exp(-i k z).

# %%
m, g, T, k, hb, z0, v0, t = sp.symbols("m g T k hbar z0 v0 t", positive=True)
vr = hb * k / m  # recoil velocity (m/s)


def fall(za, va, tt):
    """Height and velocity after free fall for a time tt from (za, va) in uniform gravity."""
    return za + va * tt - g * tt**2 / 2, va - g * tt


def action(za, va):
    """Action int_0^T (m v^2/2 - m g z) dt along the free-fall path from (za, va)."""
    z_t, v_t = fall(za, va, t)
    return sp.integrate(m * v_t**2 / 2 - m * g * z_t, (t, 0, T))


z1T, v1T = fall(z0, v0 + vr, T)  # arm 1 at the mirror pulse
z2T, v2T = fall(z0, v0, T)  # arm 2 at the mirror pulse
z1f, v1f = fall(z1T, v1T - vr, T)  # arm 1 at the last pulse
z2f, v2f = fall(z2T, v2T + vr, T)  # arm 2 at the last pulse
S1 = action(z0, v0 + vr) + action(z1T, v1T - vr)
S2 = action(z0, v0) + action(z2T, v2T + vr)

assert sp.simplify(z1f - z2f) == 0  # the interferometer closes
assert sp.simplify(S1 - S2) == 0  # equal actions: no propagation phase
laser = sp.simplify(k * (z0 - z1T) - k * (z2T - z2f))
assert sp.simplify(laser + k * g * T**2) == 0
print("A. uniform gravity: S_1 - S_2 = 0, arms close, laser phase =", laser)

# the action (2.8) between fixed end points, checked against the direct integral
za_s, zb_s = sp.symbols("z_a z_b", real=True)
va_needed = (zb_s - za_s) / T + g * T / 2  # launch velocity that reaches zb at time T
S_formula = m * (zb_s - za_s) ** 2 / (2 * T) - m * g * (za_s + zb_s) * T / 2 - m * g**2 * T**3 / 24
assert sp.simplify(action(za_s, va_needed) - S_formula) == 0
print("   classical action (2.8) for the linear potential verified")

# %% [markdown]
# ## B. A real gravimeter, with the Earth's gravity gradient
#
# With g(z) = g0 - G z the Lagrangian is L = m v^2/2 - m g0 z + m G z^2/2, still quadratic,
# so the semiclassical phase is exact. The arms no longer close; the separation phase is
# pbar (z2 - z1)/hbar with pbar the mean final momentum.

# %%
M_CS = 132.905452 * const.atomic_mass  # mass of 133Cs (kg)
LAMBDA = 852.347e-9  # Cs D2 wavelength (m)
K_EFF = 4.0 * np.pi / LAMBDA  # effective two-photon wavenumber (rad/m)
G0 = 9.80  # local gravity at z = 0 (m/s^2); illustrative value
GRAD = 3.086e-6  # free-air gradient of g (s^-2): g decreases by 308.6 microGal per metre
T_P = 0.160  # time between pulses (s), Peters, Chung & Chu 1999
V_REC = HBAR * K_EFF / M_CS  # two-photon recoil velocity (m/s)


def evolve(z_a, v_a, tt, grad, g0=G0):
    """Exact classical motion in g(z) = g0 - grad*z: returns z, v after time tt."""
    if grad == 0.0:
        return z_a + v_a * tt - 0.5 * g0 * tt**2, v_a - g0 * tt
    s = np.sqrt(grad)  # 1/s
    zeq = g0 / grad  # height at which the force would vanish (m)
    sh = np.sinh(s * tt)
    chm1 = 2.0 * np.sinh(0.5 * s * tt) ** 2  # cosh(s t) - 1 without cancellation
    return z_a + (z_a - zeq) * chm1 + v_a / s * sh, (z_a - zeq) * s * sh + v_a * (1.0 + chm1)


def action_num(z_a, v_a, tt, grad, n=20001):
    """Action int L dt (J s) along the classical path, by Simpson's rule."""
    ts = np.linspace(0.0, tt, n)
    z, v = evolve(z_a, v_a, ts, grad)
    lag = 0.5 * M_CS * v**2 - M_CS * G0 * z + 0.5 * M_CS * grad * z**2
    h = ts[1] - ts[0]
    return h / 3.0 * (lag[0] + lag[-1] + 4.0 * lag[1:-1:2].sum() + 2.0 * lag[2:-1:2].sum())


def interferometer_phase(z_0, v_0, grad):
    """Total phase (rad): propagation + laser + separation. Returns the three parts too."""
    a1z, a1v = evolve(z_0, v_0 + V_REC, T_P, grad)
    a2z, a2v = evolve(z_0, v_0, T_P, grad)
    b1z, b1v = evolve(a1z, a1v - V_REC, T_P, grad)
    b2z, b2v = evolve(a2z, a2v + V_REC, T_P, grad)
    b2v -= V_REC  # last pulse returns arm 2 to the same momentum state as arm 1
    s1 = action_num(z_0, v_0 + V_REC, T_P, grad) + action_num(a1z, a1v - V_REC, T_P, grad)
    s2 = action_num(z_0, v_0, T_P, grad) + action_num(a2z, a2v + V_REC, T_P, grad)
    prop = (s1 - s2) / HBAR
    laser = K_EFF * (z_0 - a1z) - K_EFF * (a2z - b2z)
    sep = 0.5 * M_CS * (b1v + b2v) * (b2z - b1z) / HBAR
    return prop + laser + sep, prop, laser, sep, b2z - b1z


def midpoint_phase(z_0, v_0, grad):
    """k [zbar(0) - 2 zbar(T) + zbar(2T)] along the mean trajectory (launch v0 + v_rec/2)."""
    zT, _ = evolve(z_0, v_0 + 0.5 * V_REC, T_P, grad)
    z2T, _ = evolve(z_0, v_0 + 0.5 * V_REC, 2 * T_P, grad)
    return K_EFF * (z_0 - 2.0 * zT + z2T)


z_launch, v_launch = 0.0, G0 * T_P  # fountain: apex at the mirror pulse (m, m/s)
phi0, prop0, las0, sep0, gap0 = interferometer_phase(z_launch, v_launch, 0.0)
print(f"B. Cs fountain, T = {T_P*1e3:.0f} ms, k_eff = {K_EFF:.4e} rad/m, v_rec = {V_REC*1e3:.3f} mm/s,"
      f" arm separation {V_REC*T_P*1e3:.2f} mm")
print(f"   uniform g: phase = {phi0:.3f} rad;  -k g T^2 = {-K_EFF*G0*T_P**2:.3f} rad;"
      f" propagation part {prop0:.1e} rad")
assert abs(phi0 + K_EFF * G0 * T_P**2) < 1e-3 and abs(prop0) < 1e-3

phi, prop, las, sep, gap = interferometer_phase(z_launch, v_launch, GRAD)
mid = midpoint_phase(z_launch, v_launch, GRAD)
vbar0 = v_launch + 0.5 * V_REC
first_order = -K_EFF * T_P**2 * (G0 - GRAD * (z_launch + vbar0 * T_P) + 7.0 / 12.0 * GRAD * G0 * T_P**2)
print(f"   with gradient {GRAD:.3e} s^-2: propagation {prop:+.4f}, laser {las:+.4f}, separation {sep:+.4f} rad;"
      f" arms miss by {gap*1e9:.2f} nm")
print(f"   total {phi:.4f} rad; midpoint rule {mid:.4f} rad; first-order formula {first_order:.4f} rad")
assert abs(phi - mid) < 2e-3  # exact identity for quadratic Lagrangians (limited by quadrature)
assert abs(phi - first_order) < 1e-3  # O(G^2) remainder
# propagation and separation phases do not cancel separately: they sum to -(k/2)(z2 - z1)
print(f"   propagation + separation = {prop + sep:+.5f} rad;  -(k/2)(z2 - z1) = {-0.5 * K_EFF * gap:+.5f} rad")
assert abs((prop + sep) + 0.5 * K_EFF * gap) < 1e-4
assert abs(gap - (-GRAD * V_REC * T_P**3)) < 0.02 * abs(gap)  # arms miss by -Gamma v_rec T^3 to first order
shift = phi - phi0
print(f"   gradient changes the phase by {shift:+.3f} rad = {shift/phi0:.2e} of the total"
      f" (a fractional error in g of {abs(shift/phi0):.1e} if ignored)")
dphi_res = 3e-9 * abs(phi0)
print(f"   a resolution of 3e-9 g corresponds to {dphi_res*1e3:.1f} mrad;  chirp rate k g / 2 pi = {K_EFF*G0/(2*np.pi)/1e6:.3f} MHz/s")
# values quoted in README Worked example 1
assert abs(K_EFF - 1.474e7) < 5e3 and abs(V_REC - 7.0e-3) < 1e-4
assert abs(abs(phi0) - 3.70e6) < 5e3 and abs(shift - 0.12) < 0.005 and abs(dphi_res - 0.011) < 5e-4
assert abs(5.0 / 12.0 * G0 * T_P**2 - 0.10) < 0.005  # effective height (m) for z0 = 0, vbar0 = g T

# %% [markdown]
# ## C. Aharonov-Bohm shift of a two-slit pattern
#
# Sum over the two classes of paths with the free propagator (the Fresnel kernel). Paths
# through slit 2 carry the extra phase factor exp(i q Phi / hbar) relative to slit 1.

# %%
E_KIN = 150e3 * E_CH  # electron kinetic energy (J): 150 keV
MC2 = const.m_e * const.c**2  # electron rest energy (J)
P_EL = np.sqrt(E_KIN**2 + 2.0 * E_KIN * MC2) / const.c  # relativistic momentum (kg m/s)
LAM_E = H / P_EL  # de Broglie wavelength (m)
D_SLIT = 2.0e-6  # slit separation (m)
W_SLIT = 0.4e-6  # slit width (m)
L_SCR = 2.0  # slit-to-screen distance (m)
PHI_HE = H / E_CH  # h/e (Wb)
PHI_S = H / (2.0 * E_CH)  # superconducting flux quantum h/2e (Wb)


def slit_amplitude(x, centre):
    """Fresnel integral of the free propagator over one slit: int exp(i pi (x-x')^2/(lam L)) dx'."""
    scale = np.sqrt(2.0 / (LAM_E * L_SCR))  # 1/m
    u1 = scale * (centre - W_SLIT / 2 - x)
    u2 = scale * (centre + W_SLIT / 2 - x)
    s1, c1 = fresnel(u1)
    s2, c2 = fresnel(u2)
    return ((c2 - c1) + 1j * (s2 - s1)) / scale


def pattern(x, flux):
    """Intensity on the screen for charge -e and enclosed flux `flux` (Wb)."""
    ab = -E_CH * flux / HBAR  # Aharonov-Bohm phase q Phi / hbar (rad)
    amp = slit_amplitude(x, -D_SLIT / 2) + np.exp(1j * ab) * slit_amplitude(x, +D_SLIT / 2)
    return np.abs(amp) ** 2


x_scr = np.linspace(-12e-6, 12e-6, 4801)  # screen coordinate (m)
fringe = LAM_E * L_SCR / D_SLIT  # fringe spacing (m)
I0 = pattern(x_scr, 0.0)
I_half = pattern(x_scr, PHI_S)  # one superconducting flux quantum: phase pi
I_full = pattern(x_scr, PHI_HE)  # h/e: phase 2 pi
I_quarter = pattern(x_scr, 0.5 * PHI_S)
centre = len(x_scr) // 2
print(f"C. 150 keV electrons: lambda = {LAM_E*1e12:.3f} pm, fringe spacing {fringe*1e6:.3f} um,"
      f" Fresnel number w^2/(lambda L) = {W_SLIT**2/(LAM_E*L_SCR):.3f}")
print(f"   centre intensity / max: no flux {I0[centre]/I0.max():.3f}, flux h/2e {I_half[centre]/I0.max():.2e},"
      f" flux h/e {I_full[centre]/I0.max():.3f}")
assert I_half[centre] < 1e-20 * I0.max()  # central maximum becomes a zero
assert np.allclose(I_full, I0, rtol=1e-9, atol=1e-12 * I0.max())  # h/e is unobservable
# position of the central fringe for a quarter-period shift: Delta x = (phase/2 pi) * fringe
env = np.abs(slit_amplitude(x_scr, 0.0)) ** 2
near = np.abs(x_scr) < 0.6 * fringe
x_peak = x_scr[near][np.argmax(I_quarter[near] / env[near])]
print(f"   flux h/4e: central fringe moves by {x_peak/fringe:+.3f} fringe (expected +-0.250)")
assert abs(abs(x_peak) / fringe - 0.25) < 0.01

# %% [markdown]
# ## D. Flux quantum and the dc SQUID

# %%
assert abs(PHI_S / const.physical_constants["mag. flux quantum"][0] - 1.0) < 1e-12
AREA = (100e-6) ** 2  # SQUID loop area (m^2): 100 um square
B_PERIOD = PHI_S / AREA  # field that threads one flux quantum (T)
FLUX_NOISE = 1e-6 * PHI_S  # flux noise in 1 Hz bandwidth (Wb), a typical low-Tc figure
print(f"D. Phi_s = h/2e = {PHI_S:.6e} Wb;  period in field for a (100 um)^2 loop: {B_PERIOD*1e9:.1f} nT")
print(f"   1 micro-Phi_s per root Hz is {FLUX_NOISE/AREA*1e15:.0f} fT per root Hz in the bare loop")
flux_axis = np.linspace(-2.5, 2.5, 1001)  # applied flux in units of Phi_s
I_c = 2.0 * np.abs(np.cos(np.pi * flux_axis))  # critical current in units of I_0 per junction, eq. (4.6)
# Check (4.6) by brute force: maximise I_0 (sin d1 + sin d2) over d1 with d1 - d2 = 2 pi Phi / Phi_s.
d1 = np.linspace(0.0, 2.0 * np.pi, 20001)  # phase difference across junction 1 (rad)
flux_test = flux_axis[::20]  # a subset of the flux values (units of Phi_s)
I_brute = np.array([np.max(np.sin(d1) + np.sin(d1 - 2.0 * np.pi * f)) for f in flux_test])
print(f"   SQUID: max over junction phases vs 2|cos(pi Phi/Phi_s)|: max difference {np.max(np.abs(I_brute - I_c[::20])):.1e} I_0")
assert np.max(np.abs(I_brute - I_c[::20])) < 1e-6
assert abs(B_PERIOD - 206.8e-9) < 0.1e-9 and abs(FLUX_NOISE / AREA - 207e-15) < 1e-15  # README Applications

# %% [markdown]
# ## Figure

# %%
fig, ax = plt.subplots(2, 2, figsize=(11, 8))

ts = np.linspace(0, T_P, 60)
zs_u1, _ = evolve(z_launch, v_launch + V_REC, ts, 0.0)
zs_l1, _ = evolve(z_launch, v_launch, ts, 0.0)
zu, vu = evolve(z_launch, v_launch + V_REC, T_P, 0.0)
zl, vl = evolve(z_launch, v_launch, T_P, 0.0)
zs_u2, _ = evolve(zu, vu - V_REC, ts, 0.0)
zs_l2, _ = evolve(zl, vl + V_REC, ts, 0.0)
mean1, mean2 = 0.5 * (zs_u1 + zs_l1), 0.5 * (zs_u2 + zs_l2)
ax[0, 0].plot(ts * 1e3, (zs_u1 - mean1) * 1e3, "C0", label="arm 1")
ax[0, 0].plot((ts + T_P) * 1e3, (zs_u2 - mean2) * 1e3, "C0")
ax[0, 0].plot(ts * 1e3, (zs_l1 - mean1) * 1e3, "C3", label="arm 2")
ax[0, 0].plot((ts + T_P) * 1e3, (zs_l2 - mean2) * 1e3, "C3")
for tp in (0, T_P * 1e3, 2 * T_P * 1e3):
    ax[0, 0].axvline(tp, color="0.6", ls=":")
ax[0, 0].set_xlabel("time (ms)")
ax[0, 0].set_ylabel("height relative to mean path (mm)")
ax[0, 0].legend(fontsize=8)
ax2 = ax[0, 0].twinx()
ax2.plot(np.r_[ts, ts + T_P] * 1e3, np.r_[mean1, mean2] * 1e2, "k--", lw=0.8)
ax2.set_ylabel("mean height (cm), dashed")
ax[0, 0].set_title(r"(a) Cs fountain interferometer, $T$ = 160 ms")

alpha = np.linspace(-150.0, 150.0, 1201)  # chirp-rate offset from k g / 2 pi (Hz/s)
for Tp, col in ((0.04, "C0"), (0.08, "C1"), (0.16, "C2")):
    ax[0, 1].plot(alpha, 0.5 * (1 + np.cos(2 * np.pi * alpha * Tp**2)), col, label=f"T = {Tp*1e3:.0f} ms")
ax[0, 1].set_xlabel(r"chirp rate $-\ k g/2\pi$ (Hz/s)")
ax[0, 1].set_ylabel("output-port population")
ax[0, 1].legend(fontsize=8)
ax[0, 1].set_title("(b) fringes: the null common to all $T$ gives $g$")

ax[1, 0].plot(x_scr * 1e6, I0 / I0.max(), "k", label=r"$\Phi=0$")
ax[1, 0].plot(x_scr * 1e6, I_quarter / I0.max(), "C1", lw=0.9, label=r"$\Phi=h/4e$")
ax[1, 0].plot(x_scr * 1e6, I_half / I0.max(), "C3", lw=0.9, label=r"$\Phi=h/2e$")
ax[1, 0].plot(x_scr * 1e6, 4 * env / I0.max(), "0.5", ls="--", lw=0.8, label="envelope")
ax[1, 0].set_xlim(-10, 10)
ax[1, 0].set_xlabel(r"screen position ($\mu$m)")
ax[1, 0].set_ylabel("intensity (normalised)")
ax[1, 0].legend(fontsize=8)
ax[1, 0].set_title("(c) Aharonov-Bohm: fringes shift, envelope does not")

ax[1, 1].plot(flux_axis, I_c, "C0")
ax[1, 1].set_xlabel(r"applied flux $\Phi/\Phi_s$,  $\Phi_s=h/2e$")
ax[1, 1].set_ylabel(r"critical current / $I_0$")
ax[1, 1].set_title(r"(d) dc SQUID: $I_c = 2I_0\,\vert\cos(\pi\Phi/\Phi_s)\vert$")

fig.tight_layout()
fig.savefig(FIG / "interferometer_phases.png", dpi=150, bbox_inches="tight")
print("figure written:", FIG / "interferometer_phases.png")
