# %% [markdown]
# # Module 08, script 01: Rabi and Ramsey lineshapes, optical Bloch equations, Floquet quasienergies
#
# Four views of a driven two-level system: one long pulse, two short pulses,
# a damped atom in steady state, and the exact periodic-drive problem.

# %%
"""Rabi and Ramsey fringes, optical Bloch equations and the Floquet spectrum of a driven two-level atom.

What it computes
----------------
1. Rabi lineshape. Excitation probability after one square pi pulse of duration tau
   against detuning, from the rotating-wave propagator (README eq. 5.2). The full
   width at half maximum must be 0.7987/tau; for a weak pulse (the first-order
   sinc^2 line of eq. 2.5) it must be 0.8859/tau.
2. Ramsey fringes for a caesium fountain. Two pi/2 pulses of duration tau separated
   by a free flight T, with numbers of a real fountain: transition frequency
   9 192 631 770 Hz, apogee 0.30 m above the microwave cavity. The product of the
   three propagators is checked against the closed form (README eq. 5.6), and the
   central fringe must have full width 1/(2T) (eq. 5.7) up to a correction of
   order tau/T.
3. Optical Bloch equations (README eq. 5.4) for the sodium D2 line
   (Gamma = 2 pi x 9.79 MHz): the damped Rabi transient on resonance against
   Torrey's closed form, and the steady-state excited population against the
   saturated Lorentzian (eq. 5.5), whose width must be Gamma sqrt(1 + s0).
4. Floquet quasienergies (README Section 9) of
       H(t) = hbar w0 |e><e| + hbar Omega cos(w t) (|e><g| + |g><e|)
   from the one-period propagator, with no rotating-wave approximation. The
   quasienergy gap has its minimum at the true resonance, displaced from w0 by the
   Bloch-Siegert shift Omega^2/(4 w0) (eq. 9.3).

What to expect
--------------
All assertions pass; the figure figures/rabi_ramsey_bloch_floquet.png has four panels.
"""
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import constants as C
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, minimize_scalar

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)

# %% [markdown]
# ## Rotating-wave propagator
#
# In the frame rotating at the drive frequency, basis (|g>, |e>), the Hamiltonian is
# H/hbar = [[0, Omega/2], [Omega/2, -delta]] with delta = w - w0 (README eq. 5.1).


# %%
def u_rwa(omega_r, delta, t):
    """Propagator exp(-i H t / hbar) for the rotating-frame Hamiltonian.

    omega_r : Rabi angular frequency, rad/s (scalar or array)
    delta   : detuning w - w0, rad/s (scalar or array)
    t       : duration, s
    Returns the four matrix elements (ugg, uge, ueg, uee), each broadcast over the inputs.
    The overall phase exp(+i delta t / 2) is kept so that pulses compose correctly.
    """
    omega_r, delta = np.broadcast_arrays(np.asarray(omega_r, float), np.asarray(delta, float))
    gen = np.sqrt(omega_r**2 + delta**2)  # generalised Rabi frequency, rad/s
    half = 0.5 * gen * t  # half the rotation angle, rad
    c = np.cos(half)
    s_over = 0.5 * t * np.sinc(half / np.pi)  # sin(gen t/2)/gen, finite as gen -> 0; s
    ph = np.exp(0.5j * delta * t)  # from the traceless decomposition of H
    ugg = ph * (c - 1j * delta * s_over)
    uee = ph * (c + 1j * delta * s_over)
    uge = ph * (-1j * omega_r * s_over)
    return ugg, uge, uge, uee


def fwhm(x, y):
    """Full width at half maximum of the central peak of y(x), x symmetric about 0 and y(0) the maximum."""
    i0 = np.argmax(y)
    half = 0.5 * y[i0]
    right = np.where(y[i0:] < half)[0][0] + i0  # first sample below half on the right
    f = lambda xx: np.interp(xx, x, y) - half
    xr = brentq(f, x[right - 1], x[right])
    return 2 * (xr - x[i0])


# %% [markdown]
# ## 1. One pi pulse: the Rabi lineshape

# %%
tau_pi = 1.0  # pulse duration, s (the lineshape scales as 1/tau)
omega_pi = np.pi / tau_pi  # Rabi frequency giving a pi pulse on resonance, rad/s
df = np.linspace(-4, 4, 80001) / tau_pi  # detuning from resonance, Hz
_, _, ueg, _ = u_rwa(omega_pi, 2 * np.pi * df, tau_pi)
p_rabi = np.abs(ueg) ** 2  # excitation probability, dimensionless
gen = np.sqrt(omega_pi**2 + (2 * np.pi * df) ** 2)
p_rabi_formula = omega_pi**2 / gen**2 * np.sin(0.5 * gen * tau_pi) ** 2  # eq. (5.2)
assert np.allclose(p_rabi, p_rabi_formula, atol=1e-12)
w_rabi = fwhm(df, p_rabi)  # Hz
# independent value: solve pi^2/(pi^2+x^2) sin^2(sqrt(pi^2+x^2)/2) = 1/2 for x = 2 pi f tau
x_half = brentq(lambda x: np.pi**2 / (np.pi**2 + x**2) * np.sin(0.5 * np.sqrt(np.pi**2 + x**2)) ** 2 - 0.5, 0.1, 4.0)
RABI_FWHM = x_half / np.pi  # FWHM x tau for a pi pulse, dimensionless: 0.7987
print(f"Rabi pi pulse: FWHM x tau = {w_rabi * tau_pi:.4f}  (root of the lineshape: {RABI_FWHM:.4f})")
assert abs(w_rabi * tau_pi - RABI_FWHM) < 1e-4
assert abs(RABI_FWHM - 0.7987) < 1e-4  # the value quoted in README Section 5.1

# weak pulse (Omega tau << 1): first-order theory, eq. (2.5), gives a sinc^2 line of width 0.8859/tau
omega_weak = 0.01 * np.pi / tau_pi  # Rabi frequency of a pulse of area 0.01 pi, rad/s
p_weak = np.abs(u_rwa(omega_weak, 2 * np.pi * df, tau_pi)[2]) ** 2  # excitation probability, dimensionless
p_first_order = (omega_weak * tau_pi / 2) ** 2 * np.sinc(df * tau_pi) ** 2  # eq. (2.5) with V_fi = hbar Omega/2
assert np.max(np.abs(p_weak - p_first_order)) < 1e-3 * p_first_order.max()  # corrections are O((Omega tau)^2)
w_weak = fwhm(df, p_weak)  # Hz
x_sinc = brentq(lambda x: np.sinc(x / np.pi) ** 2 - 0.5, 0.5, 2.0)  # half-maximum of (sin x / x)^2, rad
print(f"Weak pulse: FWHM x tau = {w_weak * tau_pi:.4f}  (sinc^2: {2 * x_sinc / np.pi:.4f})")
assert abs(w_weak * tau_pi - 2 * x_sinc / np.pi) < 1e-3
assert abs(2 * x_sinc / np.pi - 0.8859) < 1e-4

# %% [markdown]
# ## 2. Ramsey fringes in a caesium fountain

# %%
NU_CS = 9_192_631_770.0  # caesium hyperfine frequency, Hz (exact: it defines the SI second)
H_APOGEE = 0.30  # height of the apogee above the microwave cavity, m
L_CAV = 0.020  # length of the interaction region in the cavity, m
v_cav = np.sqrt(2 * C.g * H_APOGEE)  # speed of the atoms at the cavity, m/s
T_free = 2 * v_cav / C.g  # time between the two cavity passages, s
tau = L_CAV / v_cav  # duration of each passage, s
omega_half = (np.pi / 2) / tau  # Rabi frequency for a pi/2 pulse per passage, rad/s
print(f"Fountain: v = {v_cav:.3f} m/s, T = {T_free:.4f} s, tau = {tau * 1e3:.2f} ms, "
      f"Omega/2pi = {omega_half / 2 / np.pi:.2f} Hz")


def ramsey_numeric(delta, omega_r, tau, T):
    """P_e after pulse (tau) - free flight (T) - pulse (tau), by multiplying propagators."""
    agg, age, aeg, aee = u_rwa(omega_r, delta, tau)
    fgg, _, _, fee = u_rwa(0.0, delta, T)  # free flight: Omega = 0
    # amplitude <e| U_pulse U_free U_pulse |g>
    amp = aeg * fgg * agg + aee * fee * aeg
    return np.abs(amp) ** 2


def ramsey_formula(delta, omega_r, tau, T):
    """Ramsey's closed form, README eq. (5.6)."""
    gen = np.sqrt(omega_r**2 + delta**2)
    s, c = np.sin(0.5 * gen * tau), np.cos(0.5 * gen * tau)
    return 4 * omega_r**2 / gen**2 * s**2 * (c * np.cos(0.5 * delta * T) - delta / gen * s * np.sin(0.5 * delta * T)) ** 2


f_wide = np.linspace(-150, 150, 60001)  # detuning, Hz
p_wide = ramsey_numeric(2 * np.pi * f_wide, omega_half, tau, T_free)
err = np.max(np.abs(p_wide - ramsey_formula(2 * np.pi * f_wide, omega_half, tau, T_free)))
print(f"Ramsey: max |propagator product - closed form| = {err:.2e}")
assert err < 1e-10

f_zoom = np.linspace(-3, 3, 60001)  # Hz
p_zoom = ramsey_numeric(2 * np.pi * f_zoom, omega_half, tau, T_free)
w_ramsey = fwhm(f_zoom, p_zoom)  # Hz
w_ideal = 1 / (2 * T_free)  # eq. (5.7), Hz
w_corr = 1 / (2 * (T_free + 4 * tau / np.pi))  # with the finite-pulse correction, Hz
print(f"Ramsey central fringe: FWHM = {w_ramsey:.4f} Hz; 1/(2T) = {w_ideal:.4f} Hz; "
      f"1/(2(T + 4 tau/pi)) = {w_corr:.4f} Hz")
print(f"Line Q = nu/FWHM = {NU_CS / w_ramsey:.3e}")
assert abs(w_ramsey - w_ideal) / w_ideal < 0.03  # correction is of order 4 tau/(pi T) = 2 %
assert abs(w_ramsey - w_corr) / w_corr < 2e-3
# a single pi pulse lasting the whole flight would give a line 1.6 times wider
print(f"Rabi line of the same total duration: {RABI_FWHM / T_free:.3f} Hz, ratio {RABI_FWHM * 2:.2f}")

# %% [markdown]
# ## 3. Optical Bloch equations: sodium D2

# %%
GAMMA = 2 * np.pi * 9.79e6  # spontaneous decay rate of Na 3p 2P3/2, rad/s (lifetime 16.25 ns)


def obe_rhs(t, y, omega_r, delta, gamma):
    """Optical Bloch equations (5.4) for (u, v, w); purely radiative damping."""
    u, v, w = y
    return [delta * v - 0.5 * gamma * u,
            -delta * u - omega_r * w - 0.5 * gamma * v,
            omega_r * v - gamma * (w + 1.0)]


def rho_ee_steady(omega_r, delta, gamma):
    """Steady-state excited population, README eq. (5.5)."""
    return 0.25 * omega_r**2 / (delta**2 + 0.25 * gamma**2 + 0.5 * omega_r**2)


# transient on resonance against Torrey's solution
omega_tr = 5 * GAMMA  # Rabi frequency, rad/s
t_tr = np.linspace(0, 8 / GAMMA, 2000)  # s
sol = solve_ivp(obe_rhs, (0, t_tr[-1]), [0, 0, -1], t_eval=t_tr, args=(omega_tr, 0.0, GAMMA),
                rtol=1e-10, atol=1e-12)
rho_ee_num = 0.5 * (sol.y[2] + 1)
lam = np.sqrt(omega_tr**2 - GAMMA**2 / 16)  # oscillation frequency of the transient, rad/s
rho_ee_torrey = omega_tr**2 / (2 * omega_tr**2 + GAMMA**2) * (
    1 - np.exp(-0.75 * GAMMA * t_tr) * (np.cos(lam * t_tr) + 0.75 * GAMMA / lam * np.sin(lam * t_tr)))
err = np.max(np.abs(rho_ee_num - rho_ee_torrey))
print(f"Bloch transient vs Torrey solution: max difference {err:.2e}")
assert err < 1e-7

# steady-state lineshape for three saturation parameters s0 = 2 Omega^2 / Gamma^2
det = np.linspace(-8, 8, 321) * GAMMA  # detuning, rad/s
lines = {}
for s0 in (0.1, 1.0, 10.0):
    omega_r = GAMMA * np.sqrt(s0 / 2)
    num = []
    for d in det[::16]:  # integrate to steady state at a subset of detunings
        s = solve_ivp(obe_rhs, (0, 60 / GAMMA), [0, 0, -1], args=(omega_r, d, GAMMA), rtol=1e-9, atol=1e-12)
        num.append(0.5 * (s.y[2, -1] + 1))
    ana = rho_ee_steady(omega_r, det, GAMMA)
    assert np.allclose(num, ana[::16], atol=1e-6), "steady state disagrees with eq. (5.5)"
    width = fwhm(det, ana) / GAMMA
    print(f"s0 = {s0:5.1f}: rho_ee(0) = {ana[len(det) // 2]:.4f}, FWHM/Gamma = {width:.4f} "
          f"(expected {np.sqrt(1 + s0):.4f})")
    assert abs(width - np.sqrt(1 + s0)) < 5e-3
    lines[s0] = (ana, det[::16], np.array(num))

# saturation intensity of a closed two-level transition, I_sat = pi h c Gamma / (3 lambda^3)
LAMBDA_NA = 589.16e-9  # vacuum wavelength of the D2 line, m
i_sat = np.pi * C.h * C.c * GAMMA / (3 * LAMBDA_NA**3)  # W/m^2
print(f"Na D2 saturation intensity: {i_sat / 10:.2f} mW/cm^2 (literature: 6.26)")
assert abs(i_sat / 10 - 6.26) < 0.05

# %% [markdown]
# ## 4. Floquet quasienergies and the Bloch-Siegert shift
#
# No rotating-wave approximation. Units: w0 = 1.

# %%
W0 = 1.0  # transition angular frequency (sets the unit of frequency)
NSTEP = 400  # time steps per drive period for the propagator


def quasienergy_gap(w, omega_r, w0=W0, nstep=NSTEP):
    """Gap between the two Floquet quasienergies (units of hbar w0), folded into [0, w/2].

    The one-period propagator is a product of exact 2x2 exponentials of the Hamiltonian
    frozen at the midpoint of each step (second-order accurate in the step).
    H(t)/hbar = (w0/2)(-sz) + omega_r cos(w t) sx, traceless, basis (|g>, |e>) -> shifted by w0/2.
    """
    period = 2 * np.pi / w
    dt = period / nstep
    tm = (np.arange(nstep) + 0.5) * dt
    hx = omega_r * np.cos(w * tm)  # coefficient of sigma_x, rad/s
    hz = -0.5 * w0  # coefficient of sigma_z, rad/s
    norm = np.sqrt(hx**2 + hz**2)
    c, s = np.cos(norm * dt), np.sin(norm * dt)
    u = np.eye(2, dtype=complex)
    for k in range(nstep):
        step = np.array([[c[k] - 1j * s[k] * hz / norm[k], -1j * s[k] * hx[k] / norm[k]],
                         [-1j * s[k] * hx[k] / norm[k], c[k] + 1j * s[k] * hz / norm[k]]])
        u = step @ u
    # det u = 1, so the eigenvalues are exp(-+ i eps T): eps = arccos(Re tr u / 2) / T
    eps = np.arccos(np.clip(0.5 * np.real(np.trace(u)), -1, 1)) / period  # in [0, w/2]
    gap = 2 * eps
    return min(gap, w - gap)  # quasienergies are defined modulo w


# RWA prediction for the gap: sqrt(delta^2 + Omega^2); minimum Omega at w = w0
ratios = np.array([0.02, 0.04, 0.08, 0.16])  # Omega / w0
shifts = []
for r in ratios:
    res = minimize_scalar(quasienergy_gap, bracket=(W0 - 0.5 * r, W0, W0 + 0.5 * r), args=(r * W0,),
                          tol=1e-12)
    shifts.append(res.x - W0)
shifts = np.array(shifts)
bs = ratios**2 * W0 / 4  # Bloch-Siegert shift, eq. (9.3)
for r, sh, b in zip(ratios, shifts, bs):
    print(f"Omega/w0 = {r:4.2f}: resonance shift = {sh:.6e} w0, Omega^2/(4 w0) = {b:.6e} w0, ratio {sh / b:.4f}")
# the next term of (9.3) is of relative order (Omega/w0)^2: 4e-4 and 1.6e-3 for the two weakest drives
assert abs(shifts[0] / bs[0] - 1) < 2e-3
assert abs(shifts[1] / bs[1] - 1) < 5e-3
assert np.all(np.abs(shifts / bs - 1) < 0.6 * ratios**2)  # and the deviation shrinks as (Omega/w0)^2
slope = np.polyfit(np.log(ratios), np.log(shifts), 1)[0]
print(f"Shift scales as (Omega/w0)^{slope:.3f} (expected 2)")
assert abs(slope - 2) < 0.03

# quasienergy gap across the resonance for a strong drive, for the figure
r_plot = 0.16
w_scan = np.linspace(0.7, 1.3, 241)
gap_exact = np.array([quasienergy_gap(w, r_plot * W0) for w in w_scan])
gap_rwa = np.sqrt((w_scan - W0) ** 2 + (r_plot * W0) ** 2)

# %% [markdown]
# ## Figure

# %%
fig, ax = plt.subplots(2, 2, figsize=(11, 8))

a = ax[0, 0]
a.plot(f_wide, p_wide, lw=0.6, color="C0")
a.set_xlabel("detuning from 9 192 631 770 Hz (Hz)")
a.set_ylabel("transition probability")
a.set_title(f"(a) Ramsey pattern, Cs fountain: T = {T_free:.3f} s, tau = {tau * 1e3:.1f} ms")
a.set_ylim(-0.05, 2.05)  # head-room so that the inset does not cover the fringes
a.set_yticks(np.linspace(0, 1, 6))
ins = a.inset_axes([0.2, 0.67, 0.6, 0.3])
ins.plot(f_zoom, p_zoom, color="C0", label="Ramsey")
ins.plot(f_zoom, np.abs(u_rwa(np.pi / T_free, 2 * np.pi * f_zoom, T_free)[2]) ** 2, color="C3", ls="--", label="Rabi")
ins.set_xlim(-3, 3)
ins.set_xlabel("detuning (Hz)", fontsize=8, labelpad=1)
ins.set_ylabel("probability", fontsize=8)
ins.tick_params(labelsize=7)
ins.legend(fontsize=6, loc="upper right")

a = ax[0, 1]
a.plot(df * tau_pi, p_rabi, color="C3")
a.axhline(0.5, color="0.6", lw=0.5)
a.set_xlim(-4, 4)
a.set_xlabel(r"detuning $\times$ pulse duration, $(\omega-\omega_0)\tau/2\pi$")
a.set_ylabel("transition probability")
a.set_title(r"(b) Rabi lineshape for a $\pi$ pulse: FWHM = 0.799/$\tau$")

a = ax[1, 0]
for s0, (ana, dsub, num) in lines.items():
    a.plot(det / GAMMA, ana, label=f"$s_0$ = {s0:g}")
    a.plot(dsub / GAMMA, num, "k.", ms=4)
a.set_xlabel(r"detuning $\delta/\Gamma$")
a.set_ylabel(r"steady-state $\rho_{ee}$")
a.set_title("(c) Optical Bloch equations: saturation and power broadening")
a.legend()
ins = a.inset_axes([0.07, 0.5, 0.28, 0.38])
ins.plot(t_tr * GAMMA, rho_ee_num, color="C4")
ins.set_xlabel(r"$\Gamma t$", fontsize=8)
ins.set_title(r"transient $\rho_{ee}(t)$, $\Omega = 5\Gamma$", fontsize=7)
ins.tick_params(labelsize=7)

a = ax[1, 1]
a.plot(w_scan, gap_exact, color="C0", label="Floquet (exact)")
a.plot(w_scan, gap_rwa, color="C3", ls="--", label="rotating-wave approx.")
a.axvline(1 + r_plot**2 / 4, color="0.5", lw=0.7)
a.set_xlabel(r"drive frequency $\omega/\omega_0$")
a.set_ylabel(r"quasienergy gap / $\hbar\omega_0$")
a.set_title(rf"(d) Bloch-Siegert shift, $\Omega/\omega_0$ = {r_plot}")
a.legend()

fig.tight_layout()
fig.savefig(FIG / "rabi_ramsey_bloch_floquet.png", dpi=150, bbox_inches="tight")
print("Saved", FIG / "rabi_ramsey_bloch_floquet.png")
