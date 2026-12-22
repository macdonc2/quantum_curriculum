# %% [markdown]
# # Module 08, script 02: Landau-Zener transitions and STIRAP
#
# Two tests of adiabatic following: a two-level avoided crossing swept at a finite
# rate, and population transfer through a three-level "dark" state.

# %%
"""Landau-Zener transitions against the exact formula, and stimulated Raman adiabatic passage.

What it computes
----------------
1. Landau-Zener. The Schrodinger equation for
       H(t) = [[ alpha t / 2, W ], [ W, -alpha t / 2 ]]            (README eq. 6.1)
   is integrated through the crossing for a range of the dimensionless coupling
   w = W / sqrt(hbar alpha). The probability of staying on the initial diabatic state
   must equal exp(-2 pi w^2) (eq. 6.3). For weak coupling the transferred probability
   must approach the first-order result 2 pi w^2 (eq. 6.2).
2. Stuckelberg interference. A double passage through the same crossing, with the
   two transits separated so that they do not overlap, gives a final transfer
   probability 4 P (1 - P) sin^2(Phi_St) (eq. 6.4), where Phi_St is half the
   dynamical phase difference accumulated between the passages plus the Stokes
   phase pi/4 + d (ln d - 1) + arg Gamma(1 - i d), d = W^2/(hbar alpha). The
   numerical result must follow this formula point by point and fill the envelope.
3. STIRAP in a three-level Lambda system (README Worked example 4) with Gaussian
   pulses of peak Rabi frequency 2 pi x 20 MHz and width 1 microsecond:
     * coincident pulses reproduce the analytic bright-state Rabi result
       P_3 = sin^4( sqrt(pi/8) Omega0 T );
     * the counter-intuitive order (Stokes first) transfers more than 99.99 % of the
       population, with less than 0.1 % ever in the intermediate state;
     * with the intermediate state decaying at 2 pi x 6 MHz the counter-intuitive
       order still transfers more than 98 %, the intuitive order less than 5 %, and
       the residual loss scales as Gamma / (Omega0^2 T).

What to expect
--------------
All assertions pass; figure figures/landau_zener_stirap.png (four panels).
"""
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.special import loggamma

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)

# %% [markdown]
# ## 1. Landau-Zener
#
# Dimensionless variables: s = t sqrt(alpha/hbar), w = W/sqrt(hbar alpha). Then
# i d(psi)/ds = [[s/2, w], [w, -s/2]] psi, and the only parameter is w.


# %%
def lz_rhs(s, psi, w):
    """Right-hand side of the Landau-Zener equation in dimensionless form."""
    return [-1j * (0.5 * s * psi[0] + w * psi[1]), -1j * (w * psi[0] - 0.5 * s * psi[1])]


def adiabatic_states(s, w):
    """Instantaneous eigenvectors of [[s/2, w], [w, -s/2]]; columns = (lower, upper)."""
    _, vec = np.linalg.eigh(np.array([[0.5 * s, w], [w, -0.5 * s]]))
    return vec


def lz_run(w, s_max=50.0, dense=False):
    """Start on the lower adiabatic state at -s_max; return P(stay on the initial DIABATIC state).

    At s -> -infinity the lower adiabatic state is diabatic state 1 (energy +s/2 < 0).
    Staying on diabatic state 1 means ending on the UPPER adiabatic state at +s_max.
    Projecting on adiabatic states removes the slowly decaying O(w/s) admixture.
    """
    psi0 = adiabatic_states(-s_max, w)[:, 0].astype(complex)
    sol = solve_ivp(lz_rhs, (-s_max, s_max), psi0, args=(w,), method="DOP853", rtol=1e-10, atol=1e-12,
                    dense_output=dense)
    upper = adiabatic_states(s_max, w)[:, 1]
    p_diabatic = abs(np.vdot(upper, sol.y[:, -1])) ** 2
    return p_diabatic, sol


w_values = np.array([0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.8, 1.0])  # W / sqrt(hbar alpha)
p_num = np.array([lz_run(w)[0] for w in w_values])
p_lz = np.exp(-2 * np.pi * w_values**2)  # eq. (6.3)
print("   w      numerical P_dia   exp(-2 pi w^2)   difference")
for w, pn, pl in zip(w_values, p_num, p_lz):
    print(f"  {w:4.2f}   {pn:.6f}          {pl:.6f}         {pn - pl:+.1e}")
assert np.max(np.abs(p_num - p_lz)) < 5e-5, "Landau-Zener formula not reproduced"
assert np.max(np.abs(np.log(p_num / p_lz))) < 2e-3  # relative agreement, down to P = 2e-3

# weak coupling: transferred probability -> 2 pi w^2 (first-order perturbation theory)
w_small = 0.02
p_transfer = 1 - lz_run(w_small)[0]
print(f"w = {w_small}: transferred probability {p_transfer:.6e}, first order 2 pi w^2 = {2 * np.pi * w_small**2:.6e}")
assert abs(p_transfer / (2 * np.pi * w_small**2) - 1) < 0.01  # corrections are O(w^2)

# time-resolved transition for the figure (diabatic populations)
curves = {}
for w in (0.2, 0.5, 1.0):
    _, sol = lz_run(w, s_max=40.0, dense=True)
    s_grid = np.linspace(-15, 40, 3000)
    curves[w] = (s_grid, np.abs(sol.sol(s_grid)[0]) ** 2)

# %% [markdown]
# ## 2. Double passage: Stuckelberg oscillations
#
# Sweep the detuning as eps(s) = A cos(2 pi s / S) so that it crosses zero twice.
# Between the crossings the two paths accumulate a relative phase; the final
# transfer probability is 4 P (1 - P) sin^2(Phi_St) with P = exp(-2 pi w^2 / v),
# v = |d eps / ds| at the crossing (README eq. 6.4). The check is that the pattern
# fills the envelope 4 P (1 - P), never exceeds it, and follows the formula with
# Phi_St = (1/2) int (E_+ - E_-) ds + phi_S between the two crossings.

# %%
def double_passage(w, amp, period):
    """Transfer probability after one full cycle of the detuning eps(s) = amp cos(2 pi s / period).

    The detuning starts at +amp, crosses zero at s = period/4 and again at 3 period/4,
    and returns to +amp. w, amp in units of sqrt(hbar alpha0); s, period in units of sqrt(hbar/alpha0).
    Returns the probability of NOT being in the initial adiabatic state at the end.
    """
    def rhs(s, psi):
        eps = amp * np.cos(2 * np.pi * s / period)
        return [-1j * (0.5 * eps * psi[0] + w * psi[1]), -1j * (w * psi[0] - 0.5 * eps * psi[1])]

    psi0 = np.linalg.eigh(np.array([[0.5 * amp, w], [w, -0.5 * amp]]))[1][:, 1].astype(complex)  # upper state at eps = +amp
    sol = solve_ivp(rhs, (0, period), psi0, method="DOP853", rtol=1e-9, atol=1e-11)
    return 1 - abs(np.vdot(psi0, sol.y[:, -1])) ** 2


w_st = 0.35  # coupling
period = 40.0  # duration of the cycle
amps = np.linspace(20.0, 26.0, 97)  # sweep amplitude; changing it changes the Stuckelberg phase
p_double = np.array([double_passage(w_st, a, period) for a in amps])
v_cross = amps * 2 * np.pi / period  # |d eps/ds| at each crossing
p_single = np.exp(-2 * np.pi * w_st**2 / v_cross)  # Landau-Zener with the local sweep rate
envelope = 4 * p_single * (1 - p_single)
print(f"Stuckelberg: max of P_double/envelope = {np.max(p_double / envelope):.4f}, min = {np.min(p_double / envelope):.4f}")
assert np.max(p_double / envelope) < 1.01  # never above 4 P (1 - P)
assert np.max(p_double / envelope) > 0.97  # constructive interference reaches the envelope
assert np.min(p_double / envelope) < 0.03  # destructive interference cancels the transfer


def stuckelberg_prediction(w, amp, period):
    """Eq. (6.4) with the local sweep rate at the crossings and the Stokes phase."""
    delta = w**2 / (amp * 2 * np.pi / period)  # W^2/(hbar alpha) at the crossing, dimensionless
    p = np.exp(-2 * np.pi * delta)  # Landau-Zener jump probability
    gap = lambda s: np.sqrt((amp * np.cos(2 * np.pi * s / period)) ** 2 + 4 * w**2)  # E_+ - E_-
    zeta = 0.5 * quad(gap, 0.25 * period, 0.75 * period, limit=200)[0]  # half the dynamical phase, rad
    phi_s = np.pi / 4 + delta * (np.log(delta) - 1) + loggamma(1 - 1j * delta).imag  # Stokes phase, rad
    return 4 * p * (1 - p) * np.sin(zeta + phi_s) ** 2


p_formula = np.array([stuckelberg_prediction(w_st, a, period) for a in amps])
print(f"Stuckelberg: max |numerical - eq. (6.4)| = {np.max(np.abs(p_double - p_formula)):.4f}")
assert np.max(np.abs(p_double - p_formula)) < 0.01

# %% [markdown]
# ## 3. STIRAP
#
# Rotating-wave Hamiltonian on two-photon resonance, basis (|1>, |2>, |3>):
# H/hbar = [[0, Op/2, 0], [Op/2, Delta - i Gamma/2, Os/2], [0, Os/2, 0]].
# The non-Hermitian term describes loss from |2> out of the three-level system.

# %%
OMEGA0 = 2 * np.pi * 20.0e6  # peak Rabi frequency of both pulses, rad/s
T_PULSE = 1.0e-6  # Gaussian width parameter: Omega(t) = Omega0 exp(-(t - t0)^2 / T^2), s
GAMMA2 = 2 * np.pi * 6.0e6  # decay rate of the intermediate state when switched on, rad/s


def stirap(delay, gamma=0.0, delta=0.0, n_t=1500, omega0=OMEGA0):
    """Integrate the three-level equations.

    delay : t_pump - t_stokes, s. Positive = Stokes pulse first (counter-intuitive order).
    gamma : loss rate of |2>, rad/s.   delta : one-photon detuning, rad/s.
    omega0 : peak Rabi frequency of both pulses, rad/s.
    Returns times (s), populations (3 x n_t), mixing angle theta(t) (rad).
    """
    t0p, t0s = 0.5 * delay, -0.5 * delay
    pump = lambda t: omega0 * np.exp(-((t - t0p) / T_PULSE) ** 2)
    stokes = lambda t: omega0 * np.exp(-((t - t0s) / T_PULSE) ** 2)

    def rhs(t, c):
        op, os_ = pump(t), stokes(t)
        return [-0.5j * op * c[1],
                -0.5j * (op * c[0] + os_ * c[2]) - 1j * (delta - 0.5j * gamma) * c[1],
                -0.5j * os_ * c[1]]

    t_span = (-4 * T_PULSE - abs(delay), 4 * T_PULSE + abs(delay))
    t_eval = np.linspace(*t_span, n_t)
    sol = solve_ivp(rhs, t_span, np.array([1, 0, 0], dtype=complex), t_eval=t_eval, method="DOP853", rtol=1e-9, atol=1e-11)
    theta = np.arctan2(pump(t_eval), stokes(t_eval))  # mixing angle of the dark state
    return t_eval, np.abs(sol.y) ** 2, theta


# coincident pulses: bright-state Rabi oscillation, analytic
OMEGA_CHECK = 2 * np.pi * 5.0e6  # a weaker pulse for this check, so that P3 is of order one, rad/s
_, pops, _ = stirap(0.0, omega0=OMEGA_CHECK)
p3_analytic = np.sin(np.sqrt(np.pi / 8) * OMEGA_CHECK * T_PULSE) ** 4
print(f"Coincident pulses (Omega0 = 2 pi x 5 MHz): P3 = {pops[2, -1]:.6f}, analytic sin^4 = {p3_analytic:.6f}")
assert abs(pops[2, -1] - p3_analytic) < 1e-5

# counter-intuitive order, delay = 1.2 T
t_ci, pops_ci, theta_ci = stirap(1.2 * T_PULSE)
print(f"Counter-intuitive (Omega0 T = {OMEGA0 * T_PULSE:.1f}): P3 = {pops_ci[2, -1]:.6f}, max P2 = {pops_ci[1].max():.2e}")
assert pops_ci[2, -1] > 0.9999
assert pops_ci[1].max() < 1e-3
# the populations follow the dark state cos(theta)|1> - sin(theta)|3>
assert np.max(np.abs(pops_ci[0] - np.cos(theta_ci) ** 2)) < 0.03

# with decay of the intermediate state
p3_ci_loss = stirap(1.2 * T_PULSE, gamma=GAMMA2)[1][2, -1]
p3_int_loss = stirap(-1.2 * T_PULSE, gamma=GAMMA2)[1][2, -1]
print(f"With Gamma2 = 2 pi x 6 MHz: counter-intuitive P3 = {p3_ci_loss:.4f}, intuitive P3 = {p3_int_loss:.4f}")
assert p3_ci_loss > 0.98
assert p3_int_loss < 0.05
# the loss is non-adiabatic population of |2> times Gamma: it scales as Gamma / (Omega0^2 T)
loss_1 = 1 - p3_ci_loss
loss_2 = 1 - stirap(1.2 * T_PULSE, gamma=GAMMA2, omega0=2 * OMEGA0)[1][2, -1]
print(f"Loss at Omega0: {loss_1:.4f} = {loss_1 * OMEGA0**2 * T_PULSE / GAMMA2:.2f} Gamma/(Omega0^2 T); "
      f"at 2 Omega0: {loss_2:.4f}; ratio {loss_1 / loss_2:.2f} (expected 4)")
assert abs(loss_1 / loss_2 - 4) < 0.4

# transfer efficiency against delay, with and without loss
delays = np.linspace(-3, 3, 121) * T_PULSE
eff = np.array([stirap(d, n_t=200)[1][2, -1] for d in delays])
eff_loss = np.array([stirap(d, gamma=GAMMA2, n_t=200)[1][2, -1] for d in delays])

# %% [markdown]
# ## Figure

# %%
fig, ax = plt.subplots(2, 2, figsize=(11, 8))

a = ax[0, 0]
for w, (s_grid, p1) in curves.items():
    line, = a.plot(s_grid, p1, label=f"w = {w}")
    a.axhline(np.exp(-2 * np.pi * w**2), color=line.get_color(), ls=":", lw=0.8)
a.set_xlabel(r"time $t\sqrt{\alpha/\hbar}$")
a.set_ylabel("population of initial diabatic state")
a.set_title("(a) Passage through the crossing (dotted: Landau-Zener)")
a.legend()

a = ax[0, 1]
ww = np.linspace(0, 1.05, 200)
a.semilogy(ww**2, np.exp(-2 * np.pi * ww**2), color="0.3", label=r"$e^{-2\pi W^2/\hbar\alpha}$")
a.semilogy(w_values**2, p_num, "o", color="C3", label="numerical")
a.set_xlabel(r"$W^2/\hbar\alpha$")
a.set_ylabel("diabatic (jump) probability")
a.set_title("(b) Landau-Zener formula")
a.legend()

a = ax[1, 0]
a.plot(t_ci * 1e6, pops_ci[0], label=r"$P_1$")
a.plot(t_ci * 1e6, pops_ci[1], label=r"$P_2$")
a.plot(t_ci * 1e6, pops_ci[2], label=r"$P_3$")
a.plot(t_ci * 1e6, np.cos(theta_ci) ** 2, "k:", lw=0.8, label=r"$\cos^2\theta$ (dark state)")
a2 = a.twinx()
a2.fill_between(t_ci * 1e6, OMEGA0 * np.exp(-((t_ci + 0.6 * T_PULSE) / T_PULSE) ** 2) / 2 / np.pi / 1e6, color="C4", alpha=0.15)
a2.fill_between(t_ci * 1e6, OMEGA0 * np.exp(-((t_ci - 0.6 * T_PULSE) / T_PULSE) ** 2) / 2 / np.pi / 1e6, color="C1", alpha=0.15)
a2.set_ylabel(r"$\Omega/2\pi$ (MHz): Stokes (purple), pump (orange)")
a.set_xlabel(r"time ($\mu$s)")
a.set_ylabel("population")
a.set_title("(c) STIRAP, Stokes pulse first")
a.legend(loc="center left", fontsize=8)

a = ax[1, 1]
a.plot(delays / T_PULSE, eff, label="no loss")
a.plot(delays / T_PULSE, eff_loss, label=r"$\Gamma_2 = 2\pi\times 6$ MHz")
a.axvline(0, color="0.6", lw=0.5)
a.set_xlabel(r"pulse delay $(t_{\rm pump}-t_{\rm Stokes})/T$")
a.set_ylabel(r"final $P_3$")
a.set_title("(d) Transfer efficiency against pulse order")
a.legend()

fig.tight_layout()
fig.savefig(FIG / "landau_zener_stirap.png", dpi=150, bbox_inches="tight")
print("Saved", FIG / "landau_zener_stirap.png")
