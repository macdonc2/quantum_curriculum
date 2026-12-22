"""
Module 05, script 2: Larmor precession, Rabi resonance and the Bloch equations.

What it computes
----------------
1. Larmor precession of a proton spin in a 50 microtesla field (a typical
   mid-latitude geomagnetic field): the quantum expectation value <S>(t) from the
   exact propagator against the classical solution of dS/dt = gamma S x B,
   README eq. (5.4).
2. Magnetic resonance: the Schroedinger equation is integrated in the LAB frame
   with a rotating transverse field and compared with the Rabi formula,
   README eq. (5.8), for three detunings.
3. A resonant pulse on a spin-3/2 nucleus: populations after a pulse of area
   theta equal |d^j_{m'm}(theta)|^2 with d^j from Wigner's formula, README eq. (7.4).
   A resonant pulse IS a rotation, for any j.
4. Bloch equations with relaxation, README eq. (5.11): free-induction decay after
   a pi/2 pulse, and the steady-state absorption/dispersion line shapes against
   the analytic solution, README eq. (5.12), including the width of the
   absorption line, 1/(pi T2) in Hz for weak drive, broadened by saturation.

What to expect
--------------
All comparisons agree to the tolerances stated at each assert (1e-6 or better,
limited by the ODE integrator). The Larmor frequency printed for 50 uT is
2128.87 Hz; this script uses the gyromagnetic ratio of the FREE proton, CODATA
"proton gyromag. ratio". Protons in water precess 25.7 ppm slower (2128.82 Hz),
the value used in script 04 and in the README's worked example.

Units: SI throughout. Spin operators are stored in units of hbar.
"""

# %%
from math import factorial
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import constants as const
from scipy.integrate import solve_ivp
from scipy.linalg import expm

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)

GAMMA_P = const.physical_constants["proton gyromag. ratio"][0]  # rad s^-1 T^-1
B0 = 50e-6  # static field along z, tesla (typical mid-latitude Earth field)
OMEGA0 = -GAMMA_P * B0  # signed Larmor angular velocity about +z, rad/s (README eq. 5.5)
F_LARMOR = abs(OMEGA0) / (2 * np.pi)  # Larmor frequency, Hz
print(f"Proton in B0 = {B0 * 1e6:.0f} uT: omega_0 = {OMEGA0:.2f} rad/s, f_L = {F_LARMOR:.2f} Hz")
# independent route to the same number: f_L = g_p mu_N B0 / h, README eq. (5.2) and (5.5)
F_FROM_G = (const.physical_constants["proton g factor"][0] * const.physical_constants["nuclear magneton"][0]
            * B0 / const.h)  # Hz
assert abs(F_LARMOR / F_FROM_G - 1) < 1e-8
assert abs(F_LARMOR - 2128.87) < 0.01

# Pauli matrices; S = (hbar/2) sigma, stored here as sigma/2 (units of hbar)
SX = np.array([[0, 1], [1, 0]], dtype=complex) / 2
SY = np.array([[0, -1j], [1j, 0]], dtype=complex) / 2
SZ = np.array([[1, 0], [0, -1]], dtype=complex) / 2


def expect(op, psi):
    """Expectation value <psi|op|psi> for a normalised column vector psi."""
    return np.real(np.vdot(psi, op @ psi))


# %% [markdown]
# ## 1. Larmor precession: quantum expectation value equals the classical gyroscope

# %%
# H = -gamma B0 S_z = omega_0 S_z (in units where S carries hbar, H/hbar = omega_0 * SZ)
psi0 = np.array([1, 1], dtype=complex) / np.sqrt(2)  # spin along +x
t1 = np.linspace(0, 3 / F_LARMOR, 400)  # three Larmor periods, s
s_quantum = np.array([[expect(op, expm(-1j * OMEGA0 * SZ * t) @ psi0) for op in (SX, SY, SZ)] for t in t1])

# classical: dS/dt = gamma S x B = omega_vec x S with omega_vec = -gamma B = OMEGA0 z_hat.
# Solution for S(0) = x_hat/2: S = (cos(omega_0 t), sin(omega_0 t), 0)/2.
s_classical = 0.5 * np.stack([np.cos(OMEGA0 * t1), np.sin(OMEGA0 * t1), 0 * t1], axis=1)
err = np.max(np.abs(s_quantum - s_classical))
print(f"Larmor precession: max |<S>_quantum - S_classical| = {err:.1e} (units of hbar)")
assert err < 1e-12
# sense of rotation: for gamma > 0 the spin goes from +x towards -y (clockwise seen from +z)
assert s_quantum[5, 1] < 0

# %% [markdown]
# ## 2. Rabi resonance, integrated in the lab frame

# %%
B1 = 1.0e-6  # amplitude of the rotating transverse field, tesla
OMEGA1 = -GAMMA_P * B1  # signed Rabi angular frequency, rad/s (README eq. 5.6)
T_PI = np.pi / abs(OMEGA1)  # duration of a resonant pi pulse, s
print(f"\nB1 = {B1 * 1e6:.1f} uT: Rabi frequency |Omega_1|/2pi = {abs(OMEGA1) / 2 / np.pi:.2f} Hz, "
      f"pi-pulse = {T_PI * 1e3:.2f} ms")


def flip_probability_lab(omega, t_eval):
    """Integrate i d(psi)/dt = [omega_0 S_z + Omega_1 (S_x cos wt + S_y sin wt)] psi
    in the lab frame from spin-up; return P(down) at the times t_eval.

    omega: signed angular velocity of the rotating field about +z, rad/s."""

    def rhs(t, y):
        h = OMEGA0 * SZ + OMEGA1 * (SX * np.cos(omega * t) + SY * np.sin(omega * t))
        return -1j * (h @ y)

    sol = solve_ivp(rhs, (0, t_eval[-1]), np.array([1, 0], dtype=complex), t_eval=t_eval,
                    rtol=1e-10, atol=1e-12, method="DOP853")
    return np.abs(sol.y[1]) ** 2


def rabi_formula(delta, t):
    """README eq. (5.8): P_flip = (Omega_1^2 / Omega^2) sin^2(Omega t / 2)."""
    big = np.sqrt(delta**2 + OMEGA1**2)  # generalised Rabi frequency, rad/s
    return OMEGA1**2 / big**2 * np.sin(big * t / 2) ** 2


t2 = np.linspace(0, 3 * T_PI, 300)  # s
detunings = [0.0, 1.0, 2.0]  # (omega - omega_0) in units of |Omega_1|
rabi_curves = []
for d in detunings:
    delta = d * abs(OMEGA1)  # detuning, rad/s
    p_num = flip_probability_lab(OMEGA0 + delta, t2)
    p_ana = rabi_formula(delta, t2)
    err = np.max(np.abs(p_num - p_ana))
    print(f"  detuning {d:.0f} Omega_1: max |P_numeric - P_Rabi| = {err:.1e}, max P = {p_num.max():.4f}")
    assert err < 1e-6
    rabi_curves.append((d, p_num, p_ana))
# on resonance a pi pulse inverts the spin completely
assert abs(rabi_formula(0.0, T_PI) - 1) < 1e-14

# A field rotating in the WRONG sense (omega = -omega_0) is far off resonance:
p_wrong = flip_probability_lab(-OMEGA0, t2)
print(f"  counter-rotating field at |omega| = |omega_0|: max P = {p_wrong.max():.2e} "
      f"(Rabi formula bound {OMEGA1**2 / (4 * OMEGA0**2 + OMEGA1**2):.2e})")
assert p_wrong.max() < 1.1 * OMEGA1**2 / (4 * OMEGA0**2 + OMEGA1**2)

# %% [markdown]
# ## 3. A resonant pulse is a rotation: spin 3/2 and the Wigner d-matrix

# %%
def jmatrices(j):
    """(Jx, Jy, Jz) in units of hbar, basis m = j..-j, README eq. (2.6)."""
    dim = int(round(2 * j + 1))
    m = j - np.arange(dim)
    jp = np.zeros((dim, dim), dtype=complex)
    for col in range(1, dim):
        jp[col - 1, col] = np.sqrt(j * (j + 1) - m[col] * (m[col] + 1))
    return (jp + jp.conj().T) / 2, (jp - jp.conj().T) / (2j), np.diag(m).astype(complex)


def wigner_small_d(j, mp, m, beta):
    """Wigner's formula for d^j_{m'm}(beta), README eq. (7.4)."""
    total = 0.0
    for k in range(int(round(2 * j)) + 1):
        a, b, c, d = j + m - k, k, j - k - mp, k - m + mp
        if min(a, b, c, d) < -1e-9:
            continue
        a, b, c, d = (int(round(x)) for x in (a, b, c, d))
        total += ((-1) ** (k - m + mp) / (factorial(a) * factorial(b) * factorial(c) * factorial(d))
                  * np.cos(beta / 2) ** (2 * j - 2 * k + m - mp) * np.sin(beta / 2) ** (2 * k - m + mp))
    pref = np.sqrt(factorial(int(round(j + m))) * factorial(int(round(j - m)))
                   * factorial(int(round(j + mp))) * factorial(int(round(j - mp))))
    return float(np.real(pref * total))


J = 1.5  # spin quantum number (e.g. 23Na, 7Li, 39K nuclei), dimensionless
jx, jy, jz = jmatrices(J)
theta_pulse = np.linspace(0, 2 * np.pi, 9)  # pulse areas |Omega_1| t, rad
worst = 0.0
for th in theta_pulse:
    # Rotating frame on resonance: H/hbar = Omega_1 J_x, so after a time t the propagator is
    # exp(-i th J_x) with th = Omega_1 t: a rotation by th about x. Rotations about x and y by
    # the same angle differ by a z-rotation (a phase on each |m>), so the populations are
    # |d^j_{m'm}(th)|^2.
    u = expm(-1j * th * jx)
    pops = np.abs(u[:, 0]) ** 2  # start in m = +3/2
    pops_d = np.array([wigner_small_d(J, J - a, J, th) ** 2 for a in range(4)])
    worst = max(worst, np.max(np.abs(pops - pops_d)))
print(f"\nSpin-3/2 pulse populations vs |d^(3/2)_(m',3/2)(theta)|^2: max difference {worst:.1e}")
assert worst < 1e-12
# d-matrix itself against expm(-i beta J_y)
for beta in [0.3, 1.1, 2.5]:
    dnum = expm(-1j * beta * jy).real
    dfor = np.array([[wigner_small_d(J, J - a, J - b, beta) for b in range(4)] for a in range(4)])
    assert np.allclose(dnum, dfor, atol=1e-12)
print("Wigner formula for d^(3/2)(beta) equals exp(-i beta J_y) to 1e-12")

# %% [markdown]
# ## 4. Bloch equations: free-induction decay and steady-state line shapes

# %%
T1 = 2.0  # longitudinal relaxation time, s (order of magnitude for water protons)
T2 = 0.5  # transverse relaxation time, s (shortened here by field inhomogeneity)
M0 = 1.0  # equilibrium magnetisation, arbitrary units


def bloch_rhs(t, mvec, delta, omega1):
    """Rotating-frame Bloch equations, README eq. (5.11).

    mvec = (u, v, w): magnetisation components in the rotating frame.
    delta = omega_0 - omega: residual precession angular velocity, rad/s.
    omega1: signed Rabi angular frequency of the drive (along rotating x), rad/s."""
    u, v, w = mvec
    return [-delta * v - u / T2,
            delta * u - omega1 * w - v / T2,
            omega1 * v - (w - M0) / T1]


# (a) Free-induction decay: an ideal pi/2 pulse about the rotating x axis tips M0 z_hat into the
#     transverse plane. Start from (u, v, w) = (0, M0, 0); the choice of transverse phase is immaterial.
delta_fid = 2 * np.pi * 8.0  # offset between Larmor and reference frequency, rad/s (8 Hz)
t3 = np.linspace(0, 3.0, 3000)  # s
sol = solve_ivp(bloch_rhs, (0, t3[-1]), [0.0, M0, 0.0], t_eval=t3, args=(delta_fid, 0.0),
                rtol=1e-10, atol=1e-12)
u_fid, v_fid, w_fid = sol.y
# analytic: transverse part rotates at delta and decays as exp(-t/T2); w recovers as 1 - exp(-t/T1)
u_ana = -M0 * np.sin(delta_fid * t3) * np.exp(-t3 / T2)
v_ana = M0 * np.cos(delta_fid * t3) * np.exp(-t3 / T2)
w_ana = M0 * (1 - np.exp(-t3 / T1))
err = max(np.max(np.abs(u_fid - u_ana)), np.max(np.abs(v_fid - v_ana)), np.max(np.abs(w_fid - w_ana)))
print(f"\nFree-induction decay: max deviation from analytic solution {err:.1e}")
assert err < 1e-7

# (b) Steady state under weak continuous drive: Lorentzian absorption, README eq. (5.12)
omega1_cw = 0.5  # weak drive, rad/s (saturation parameter Omega_1^2 T1 T2 = 0.25)
deltas = 2 * np.pi * np.linspace(-3, 3, 61)  # rad/s
u_ss, v_ss, w_ss = [], [], []
for dl in deltas:
    # steady state from the linear system A m = b (exact), then confirm by integration at one point
    a = np.array([[-1 / T2, -dl, 0], [dl, -1 / T2, -omega1_cw], [0, omega1_cw, -1 / T1]])
    b = np.array([0, 0, -M0 / T1])
    uu, vv, ww = np.linalg.solve(a, b)
    u_ss.append(uu), v_ss.append(vv), w_ss.append(ww)
u_ss, v_ss, w_ss = map(np.array, (u_ss, v_ss, w_ss))
den = 1 + (deltas * T2) ** 2 + omega1_cw**2 * T1 * T2
u_th = M0 * omega1_cw * deltas * T2**2 / den
v_th = -M0 * omega1_cw * T2 / den
w_th = M0 * (1 + (deltas * T2) ** 2) / den
assert np.allclose(u_ss, u_th, atol=1e-12) and np.allclose(v_ss, v_th, atol=1e-12)
assert np.allclose(w_ss, w_th, atol=1e-12)
# time integration reaches the same steady state
sol = solve_ivp(bloch_rhs, (0, 40 * T1), [0, 0, M0], args=(deltas[40], omega1_cw), rtol=1e-10, atol=1e-12)
assert np.allclose(sol.y[:, -1], [u_th[40], v_th[40], w_th[40]], atol=1e-7)
# full width at half maximum of the absorption line in Hz: sqrt(1 + Omega_1^2 T1 T2) / (pi T2)
fwhm = np.sqrt(1 + omega1_cw**2 * T1 * T2) / (np.pi * T2)
# check the width against the steady state solved numerically at delta = +- pi * fwhm (rad/s):
# the absorption there must be half its value on resonance.
def absorption_numeric(dl):
    """Steady-state v (rotating-frame y component) from the linear system, for offset dl in rad/s."""
    a = np.array([[-1 / T2, -dl, 0], [dl, -1 / T2, -omega1_cw], [0, omega1_cw, -1 / T1]])
    return np.linalg.solve(a, np.array([0, 0, -M0 / T1]))[1]


assert abs(absorption_numeric(np.pi * fwhm) / absorption_numeric(0.0) - 0.5) < 1e-12
assert abs(absorption_numeric(-np.pi * fwhm) / absorption_numeric(0.0) - 0.5) < 1e-12
# saturation: on resonance w/M0 = 1/(1 + Omega_1^2 T1 T2)
assert abs(w_th[30] / M0 - 1 / (1 + omega1_cw**2 * T1 * T2)) < 1e-12 and abs(deltas[30]) < 1e-12
print(f"Steady-state line shapes match README eq. (5.12); absorption FWHM = {fwhm:.3f} Hz "
      f"(unsaturated limit 1/(pi T2) = {1 / (np.pi * T2):.3f} Hz)")

# %% [markdown]
# ## 5. Figure

# %%
fig, ax = plt.subplots(2, 2, figsize=(11, 8))

ax[0, 0].plot(t1 * 1e3, s_quantum[:, 0], label=r"$\langle S_x\rangle/\hbar$ quantum")
ax[0, 0].plot(t1 * 1e3, s_quantum[:, 1], label=r"$\langle S_y\rangle/\hbar$ quantum")
ax[0, 0].plot(t1[::12] * 1e3, s_classical[::12, 0], "k.", ms=4, label="classical gyroscope")
ax[0, 0].plot(t1[::12] * 1e3, s_classical[::12, 1], "k.", ms=4)
ax[0, 0].set_xlabel("time (ms)")
ax[0, 0].set_ylabel(r"spin component (units of $\hbar$)")
ax[0, 0].set_title(f"Proton Larmor precession in 50 µT: {F_LARMOR:.1f} Hz")
ax[0, 0].set_ylim(-0.55, 0.85)
ax[0, 0].legend(fontsize=8, loc="upper right", ncol=3)

for d, p_num, p_ana in rabi_curves:
    line, = ax[0, 1].plot(t2 * 1e3, p_ana, label=rf"$\Delta = {d:.0f}\,\Omega_1$")
    ax[0, 1].plot(t2[::10] * 1e3, p_num[::10], "o", ms=3, color=line.get_color())
ax[0, 1].axvline(T_PI * 1e3, color="0.6", ls=":", lw=1)
ax[0, 1].text(T_PI * 1e3 * 1.03, 0.62, r"$\pi$ pulse", fontsize=8)
ax[0, 1].set_xlabel("pulse duration (ms)")
ax[0, 1].set_ylabel("spin-flip probability")
ax[0, 1].set_title(r"Rabi oscillations, $B_1 = 1$ µT: lab-frame ODE (dots) vs eq. (5.8)")
ax[0, 1].legend(fontsize=8)

ax[1, 0].plot(t3, v_fid, lw=0.8, label="transverse component $v(t)$")
ax[1, 0].plot(t3, M0 * np.exp(-t3 / T2), "k--", lw=1, label=r"envelope $e^{-t/T_2}$")
ax[1, 0].plot(t3, w_fid, lw=1.2, label=r"$M_z(t)$, recovery with $T_1$")
ax[1, 0].set_xlabel("time (s)")
ax[1, 0].set_ylabel(r"magnetisation / $M_0$ (rotating frame, offset 8 Hz)")
ax[1, 0].set_title(r"Free-induction decay after a $\pi/2$ pulse ($T_1$ = 2 s, $T_2$ = 0.5 s)")
ax[1, 0].legend(fontsize=8)

ax[1, 1].plot(deltas / 2 / np.pi, -v_ss, label=r"absorption $-v$")
ax[1, 1].plot(deltas / 2 / np.pi, u_ss, label=r"dispersion $u$")
ax[1, 1].axhline(0, color="0.7", lw=0.6)
ax[1, 1].set_xlabel(r"detuning $(\omega_0-\omega)/2\pi$ (Hz)")
ax[1, 1].set_ylabel(r"steady-state magnetisation / $M_0$")
ax[1, 1].set_title(f"Continuous-wave line shapes, FWHM = {fwhm:.2f} Hz")
ax[1, 1].legend(fontsize=8)

fig.tight_layout()
fig.savefig(FIG / "spin_precession_resonance.png", dpi=150, bbox_inches="tight")
print(f"\nSaved {FIG / 'spin_precession_resonance.png'}")
print("All checks passed.")
