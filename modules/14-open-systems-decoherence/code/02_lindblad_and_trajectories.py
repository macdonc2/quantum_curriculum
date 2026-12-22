# %% [markdown]
# # Module 14, script 02: the Lindblad equation and its unravelling into quantum trajectories
#
# A qubit with relaxation, thermal excitation and pure dephasing, solved three ways:
# QuTiP's master-equation solver, closed forms, and an average over stochastic
# wavefunction trajectories written out explicitly.

# %%
"""Lindblad evolution of a qubit against analytic results, and quantum trajectories against the master equation.

What it computes
----------------
1. Free relaxation of a transmon-like qubit (frequency 5 GHz, bath at 50 mK,
   zero-temperature decay time 80 microseconds, pure dephasing time 150
   microseconds) with QuTiP's mesolve. The excited population must follow
       P_e(t) = P_eq + (P_e(0) - P_eq) exp(-t/T1),   1/T1 = gamma_0 (2 nbar + 1),
   and the coherence must decay as exp(-t/T2) with 1/T2 = 1/(2 T1) + gamma_phi
   (README eqs. 3.10 and 3.11). The stationary state must be the Gibbs state.
2. A resonantly driven, decaying two-level atom (resonance fluorescence). The
   steady-state excited population must equal the saturation formula
       P_e = (Omega^2/4) / (delta^2 + Gamma^2/4 + Omega^2/2)
   of Module 08, eq. (5.5), which README Section 3.4 derives from the Lindblad
   equation.
3. Quantum trajectories (README Section 4) for the same driven atom, written out
   with numpy: between jumps the state evolves under the non-Hermitian
   H_eff = H - (i hbar/2) Gamma sigma_+ sigma_- (eq. 4.2); a jump (eq. 4.1)
   occurs when the squared norm of the unnormalised state falls below a uniform
   random number, which is the waiting-time form of the same rule. The average
   over 2000 trajectories must agree with the master equation within the
   statistical error (the master equation itself is checked against Torrey's
   closed form), the mean number of jumps must equal Gamma times the
   time-integrated excited population, and the photon count must be
   sub-Poissonian.
4. Waiting-time distribution of the jumps from one long trajectory record,
   compared with the analytic density
       w(tau) = Gamma (Omega^2 / 4 mu^2) exp(-Gamma tau / 2) sin^2(mu tau),
       mu = sqrt(Omega^2 - Gamma^2/4) / 2
   of resonance fluorescence (Problem 7) by a Kolmogorov-Smirnov test; it
   vanishes at tau = 0 (photon antibunching).
5. The no-jump evolution of an undriven superposition: a detector that sees no
   photon nevertheless changes the state (eq. 4.3).
6. QuTiP's own Monte Carlo solver as an independent cross-check.

What to expect
--------------
All assertions pass. The figure figures/lindblad_trajectories.png has four panels.
"""
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import qutip as qt
from scipy import constants as C
from scipy.linalg import expm

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)

# %% [markdown]
# ## 1. Relaxation and dephasing of a qubit in a thermal bath
#
# Basis: |0> = ground (Z = +1), |1> = excited. Rotating frame at the qubit frequency,
# so the Hamiltonian is zero. Times in microseconds, rates in 1/microsecond.

# %%
f_q = 5.0e9  # qubit transition frequency, Hz
T_bath = 0.050  # effective bath temperature, K
nbar = 1.0 / np.expm1(C.h * f_q / (C.k * T_bath))  # thermal occupation at the qubit frequency (dimensionless)
gamma0 = 1.0 / 80.0  # zero-temperature decay rate, 1/us
gamma_phi = 1.0 / 150.0  # pure dephasing rate, 1/us

sm = qt.basis(2, 0) * qt.basis(2, 1).dag()  # sigma_minus = |0><1|
sz = qt.sigmaz()
proj_e = qt.basis(2, 1) * qt.basis(2, 1).dag()  # projector on the excited state
c_ops = [
    np.sqrt(gamma0 * (nbar + 1)) * sm,  # emission into the bath
    np.sqrt(gamma0 * nbar) * sm.dag(),  # absorption from the bath
    np.sqrt(gamma_phi / 2) * sz,  # pure dephasing
]

T1 = 1.0 / (gamma0 * (2 * nbar + 1))  # us, README eq. (3.10)
T2 = 1.0 / (0.5 / T1 + gamma_phi)  # us, README eq. (3.11)
P_eq = nbar / (2 * nbar + 1)  # equilibrium excited population (dimensionless)

psi0 = (qt.basis(2, 0) + 2 * qt.basis(2, 1)).unit()  # initial state with P_e = 0.8 and coherence 0.4
tlist = np.linspace(0.0, 400.0, 401)  # us
res = qt.mesolve(0 * sz, psi0, tlist, c_ops, e_ops=[proj_e, sm], options={"atol": 1e-12, "rtol": 1e-10})
Pe_num, coh_num = res.expect[0], np.abs(res.expect[1])
Pe_exact = P_eq + (0.8 - P_eq) * np.exp(-tlist / T1)
coh_exact = 0.4 * np.exp(-tlist / T2)
err_pop = np.max(np.abs(Pe_num - Pe_exact))
err_coh = np.max(np.abs(coh_num - coh_exact))
assert err_pop < 1e-7 and err_coh < 1e-7

rho_ss = qt.steadystate(0 * sz, c_ops)
boltz = np.exp(-C.h * f_q / (C.k * T_bath))
assert np.isclose(rho_ss[1, 1].real / rho_ss[0, 0].real, boltz, rtol=1e-8)  # detailed balance, eq. (3.9)

print("1. Qubit in a thermal bath")
print(f"   nbar(5 GHz, 50 mK) = {nbar:.4e};  T1 = {T1:.2f} us,  T2 = {T2:.2f} us,  2 T1 = {2*T1:.1f} us")
print(f"   max |P_e - analytic| = {err_pop:.1e},  max |coherence - analytic| = {err_coh:.1e}")
print(f"   steady state P_e/P_g = {rho_ss[1,1].real/rho_ss[0,0].real:.4e},  Boltzmann factor = {boltz:.4e}")

# %% [markdown]
# ## 2. Driven atom: steady state against the saturation formula
#
# The sodium D2 line, Gamma = 2 pi x 9.79 MHz. Frame rotating at the laser frequency:
# H/hbar = delta |e><e| + (Omega/2)(sigma_+ + sigma_-) with delta = omega_0 - omega_laser.
# Times in units of 1/Gamma.

# %%
Gamma = 1.0  # spontaneous decay rate (unit of rate); for Na D2, 2 pi x 9.79 MHz = 6.15e7 1/s
print("2. Driven two-level atom, steady state")
for Omega, delta in [(0.3, 0.0), (1.0, 0.5), (3.0, -2.0)]:
    H = delta * proj_e + 0.5 * Omega * (sm + sm.dag())
    pe = qt.expect(proj_e, qt.steadystate(H, [np.sqrt(Gamma) * sm]))
    pe_formula = (Omega**2 / 4) / (delta**2 + Gamma**2 / 4 + Omega**2 / 2)
    assert np.isclose(pe, pe_formula, rtol=1e-8)
    print(f"   Omega = {Omega:.1f} Gamma, delta = {delta:+.1f} Gamma:  P_e = {pe:.6f}  formula {pe_formula:.6f}")

# %% [markdown]
# ## 3. Quantum trajectories for resonance fluorescence
#
# Each trajectory is a pure state. The waiting-time form of the algorithm is used:
# propagate with exp(-i H_eff t / hbar), which is exact for a constant H_eff, and
# jump when the squared norm has fallen to a uniformly distributed random number.

# %%
Omega = 3.0  # Rabi frequency in units of Gamma
H_np = 0.5 * Omega * np.array([[0, 1], [1, 0]], dtype=complex)  # H/hbar on resonance, units of Gamma
L_np = np.sqrt(Gamma) * np.array([[0, 1], [0, 0]], dtype=complex)  # jump operator sqrt(Gamma) sigma_minus
H_eff = H_np - 0.5j * L_np.conj().T @ L_np  # README eq. (4.2), divided by hbar; units of Gamma

dt = 0.01  # time step, units of 1/Gamma
n_steps = 1000  # total time 10/Gamma
U_step = expm(-1j * H_eff * dt)  # one-step no-jump propagator (not unitary)
t_traj = dt * np.arange(n_steps + 1)


def run_trajectory(rng):
    """One trajectory starting in the ground state. Returns P_e(t) and the list of jump times."""
    psi = np.array([1.0, 0.0], dtype=complex)  # unnormalised state between jumps
    threshold = rng.random()  # the jump happens when <psi|psi> falls to this value
    pe = np.empty(n_steps + 1)
    jumps = []
    pe[0] = 0.0
    for n in range(1, n_steps + 1):
        psi = U_step @ psi
        norm2 = np.vdot(psi, psi).real
        if norm2 < threshold:
            psi = L_np @ psi  # the photon is emitted: the atom is put in the ground state
            psi /= np.linalg.norm(psi)
            norm2 = 1.0
            threshold = rng.random()
            jumps.append(n * dt)
        pe[n] = abs(psi[1]) ** 2 / norm2
    return pe, jumps


rng = np.random.default_rng(2014)
n_traj = 2000  # number of trajectories
pe_all = np.empty((n_traj, n_steps + 1))
n_jumps = np.empty(n_traj)
for k in range(n_traj):
    pe_all[k], jl = run_trajectory(rng)
    n_jumps[k] = len(jl)
pe_mean = pe_all.mean(axis=0)
pe_sem = pe_all.std(axis=0, ddof=1) / np.sqrt(n_traj)  # standard error of the mean

res_me = qt.mesolve(
    0.5 * Omega * (sm + sm.dag()), qt.basis(2, 0), t_traj, [np.sqrt(Gamma) * sm], e_ops=[proj_e],
    options={"atol": 1e-12, "rtol": 1e-10},
)
pe_me = res_me.expect[0]

# Torrey's closed form for the resonant transient (Module 08), valid for Omega > Gamma/4
lam = np.sqrt(Omega**2 - Gamma**2 / 16)
pe_ss = (Omega**2 / 4) / (Gamma**2 / 4 + Omega**2 / 2)
pe_torrey = pe_ss * (1 - np.exp(-0.75 * Gamma * t_traj) * (np.cos(lam * t_traj) + 0.75 * Gamma / lam * np.sin(lam * t_traj)))
assert np.max(np.abs(pe_me - pe_torrey)) < 1e-7

# The discrete jump test delays each jump by up to dt, a bias of order Gamma*dt; allow for it.
dev = np.abs(pe_mean - pe_me)
tol = 4.5 * pe_sem + 2.0 * Gamma * dt
assert np.all(dev[1:] < tol[1:]), f"trajectory average off by {np.max(dev / np.maximum(tol, 1e-12)):.2f} tolerances"
chi2 = np.mean((dev[50:] / pe_sem[50:]) ** 2)  # mean squared z-score; 1 for unbiased sampling (points are correlated in time)
assert chi2 < 4.0

mean_jumps = n_jumps.mean()
expected_jumps = Gamma * np.trapezoid(pe_me, t_traj)  # mean photon count = Gamma * integral of P_e
sem_jumps = n_jumps.std(ddof=1) / np.sqrt(n_traj)
assert abs(mean_jumps - expected_jumps) < 4.5 * sem_jumps + 0.05
print("3. Quantum trajectories, Omega = 3 Gamma, 2000 trajectories")
print(f"   master equation vs Torrey closed form: max diff {np.max(np.abs(pe_me - pe_torrey)):.1e}")
print(f"   max |<P_e>_traj - P_e| = {dev.max():.4f}  (typical standard error {pe_sem[200:].mean():.4f}); mean squared z-score {chi2:.2f}")
print(f"   mean number of jumps {mean_jumps:.3f} +- {sem_jumps:.3f};  Gamma * int P_e dt = {expected_jumps:.3f}")
# the Fano factor of the photon count is below 1: sub-Poissonian light
fano = n_jumps.var(ddof=1) / n_jumps.mean()
assert fano < 1.0
print(f"   variance/mean of the jump count = {fano:.3f} (< 1: sub-Poissonian)")

# %% [markdown]
# ## 4. Waiting-time distribution
#
# After a jump the atom is in the ground state. The probability density that the next
# jump comes a time tau later is w(tau) = Gamma |<e|exp(-i H_eff tau)|g>|^2.

# %%
rng_w = np.random.default_rng(77)
waits = []
psi = np.array([1.0, 0.0], dtype=complex)
threshold, last = rng_w.random(), 0.0
for n in range(1, 400_001):  # one long record, 4000/Gamma
    psi = U_step @ psi
    if np.vdot(psi, psi).real < threshold:
        waits.append(n * dt - last)
        last = n * dt
        psi = np.array([1.0, 0.0], dtype=complex)
        threshold = rng_w.random()
waits = np.array(waits)
tau = np.linspace(0, 40, 4001)  # delay, units of 1/Gamma
amp_e = np.array([(expm(-1j * H_eff * s) @ np.array([1.0, 0.0]))[1] for s in tau])
w_exact = Gamma * np.abs(amp_e) ** 2  # waiting-time density, units of Gamma
mu = 0.5 * np.sqrt(Omega**2 - Gamma**2 / 4)  # oscillation frequency of the no-jump amplitude, units of Gamma
w_closed = Gamma * Omega**2 / (4 * mu**2) * np.exp(-Gamma * tau / 2) * np.sin(mu * tau) ** 2  # Problem 7(c)
assert np.allclose(w_exact, w_closed, atol=1e-12)
assert np.isclose(np.trapezoid(w_exact, tau), 1.0, atol=2e-3)  # a jump eventually happens
mean_wait_exact = np.trapezoid(tau * w_exact, tau)
assert np.isclose(mean_wait_exact, 1.0 / (Gamma * pe_ss), rtol=5e-3)  # mean spacing = 1 / (steady-state rate)
assert np.isclose(waits.mean(), mean_wait_exact, rtol=0.05)
# Kolmogorov-Smirnov distance between the simulated waiting times and the analytic distribution
cdf_exact = np.concatenate([[0.0], np.cumsum(0.5 * (w_exact[1:] + w_exact[:-1]) * np.diff(tau))])
waits_sorted = np.sort(waits)
ks = np.max(np.abs(np.arange(1, len(waits) + 1) / len(waits) - np.interp(waits_sorted, tau, cdf_exact)))
ks_crit = 1.63 / np.sqrt(len(waits))  # 1 % significance level
assert ks < ks_crit, (ks, ks_crit)
hist, edges = np.histogram(waits, bins=60, range=(0, 6), density=True)
centres = 0.5 * (edges[1:] + edges[:-1])
assert hist[0] < 0.2 * hist.max()  # antibunching: no two photons in quick succession
print(f"4. Waiting times: {len(waits)} jumps, mean {waits.mean():.3f}/Gamma, analytic {mean_wait_exact:.3f}/Gamma = 1/(Gamma P_e,ss)")
print(f"   Kolmogorov-Smirnov distance from the analytic w(tau): {ks:.4f} (1 % critical value {ks_crit:.4f})")

# %% [markdown]
# ## 5. A null result is information
#
# Undriven atom prepared in a|g> + b|e>. If no photon has been seen up to time t the
# conditional state is (a|g> + b exp(-Gamma t/2)|e>)/norm, README eq. (4.3).

# %%
a0, b0 = np.sqrt(0.5), np.sqrt(0.5)  # initial amplitudes (dimensionless)
t_nj = np.linspace(0, 6, 301)  # units of 1/Gamma
H_eff0 = -0.5j * L_np.conj().T @ L_np
pe_nojump = np.empty_like(t_nj)
p_nojump = np.empty_like(t_nj)
for i, s in enumerate(t_nj):
    psi = expm(-1j * H_eff0 * s) @ np.array([a0, b0], dtype=complex)
    p_nojump[i] = np.vdot(psi, psi).real
    pe_nojump[i] = abs(psi[1]) ** 2 / p_nojump[i]
pe_nojump_exact = b0**2 * np.exp(-Gamma * t_nj) / (a0**2 + b0**2 * np.exp(-Gamma * t_nj))
assert np.allclose(pe_nojump, pe_nojump_exact, atol=1e-12)
assert np.allclose(p_nojump, a0**2 + b0**2 * np.exp(-Gamma * t_nj), atol=1e-12)
# averaging the two branches (no jump: conditional state; jump: ground state) returns the master equation
assert np.allclose(p_nojump * pe_nojump, b0**2 * np.exp(-Gamma * t_nj), atol=1e-12)
print("5. No-jump evolution: conditional P_e follows eq. (4.3); weighted by the no-jump probability it gives exp(-Gamma t)/2")

# %% [markdown]
# ## 6. Cross-check with QuTiP's Monte Carlo solver

# %%
t_mc = np.linspace(0, 10, 101)
res_mc = qt.mcsolve(
    0.5 * Omega * (sm + sm.dag()), qt.basis(2, 0), t_mc, [np.sqrt(Gamma) * sm], e_ops=[proj_e],
    ntraj=500, options={"progress_bar": "", "map": "serial"}, seeds=5,
)
pe_mc = np.asarray(res_mc.expect[0])
pe_me_coarse = np.interp(t_mc, t_traj, pe_me)
rms_mc = np.sqrt(np.mean((pe_mc - pe_me_coarse) ** 2))
assert rms_mc < 0.03  # expected about 0.5/sqrt(500) = 0.02
print(f"6. qutip.mcsolve, 500 trajectories: rms deviation from the master equation {rms_mc:.4f}")

# %% [markdown]
# ## Figure

# %%
fig, axes = plt.subplots(2, 2, figsize=(12, 8))

ax = axes[0, 0]
ax.plot(tlist, Pe_num, "C3", label=r"$P_e$ (mesolve)")
ax.plot(tlist[::25], Pe_exact[::25], "ko", ms=3, label=r"$P_{eq}+(P_e(0)-P_{eq})e^{-t/T_1}$")
ax.plot(tlist, coh_num, "C0", label=r"$\vert\rho_{01}\vert$ (mesolve)")
ax.plot(tlist[::25], coh_exact[::25], "ks", ms=3, label=r"$\vert\rho_{01}(0)\vert e^{-t/T_2}$")
ax.set_xlabel(r"time ($\mu$s)")
ax.set_ylabel(r"excited population $P_e$, coherence $\vert\rho_{01}\vert$")
ax.set_title(rf"Qubit in a 50 mK bath: $T_1={T1:.1f}\ \mu$s, $T_2={T2:.1f}\ \mu$s")
ax.legend(fontsize=8)

ax = axes[0, 1]
for k, col in zip(range(3), ["C0", "C1", "C2"]):
    ax.plot(t_traj, pe_all[k] + 1.15 * k, col, lw=0.9)
    ax.axhline(1.15 * k, color="k", lw=0.3)
ax.set_xlabel(r"time ($1/\Gamma$)")
ax.set_ylabel(r"$P_e$ along one trajectory (offset)")
ax.set_yticks([])
ax.set_title(r"Three trajectories, $\Omega=3\Gamma$: Rabi cycles interrupted by jumps")

ax = axes[1, 0]
ax.fill_between(t_traj, pe_mean - 2 * pe_sem, pe_mean + 2 * pe_sem, color="C1", alpha=0.4, label=r"mean of 2000 trajectories $\pm2\sigma$")
ax.plot(t_traj, pe_me, "k", lw=1, label="master equation")
ax.axhline(pe_ss, color="gray", ls=":", lw=0.8)
ax.set_xlabel(r"time ($1/\Gamma$)")
ax.set_ylabel(r"$P_e$")
ax.set_title("Ensemble average reproduces the Lindblad equation")
ax.legend(fontsize=8)

ax = axes[1, 1]
ax.bar(centres, hist, width=edges[1] - edges[0], color="C0", alpha=0.5, label="waiting times from one record")
ax.plot(tau, w_exact, "k", lw=1, label=r"$w(\tau)=\Gamma\vert\langle e\vert e^{-iH_{\rm eff}\tau/\hbar}\vert g\rangle\vert^2$")
ax2 = ax.twinx()
ax2.plot(t_nj, pe_nojump, "C3--", label=r"$P_e$ given no click (undriven, right axis)")
ax2.set_ylim(0, 0.55)
ax2.set_ylabel(r"conditional $P_e$", color="C3")
ax.set_xlim(0, 6)
ax.set_xlabel(r"delay $\tau$ or time ($1/\Gamma$)")
ax.set_ylabel(r"$w(\tau)/\Gamma$")
ax.set_title("Waiting-time distribution; null-result evolution")
h1, l1 = ax.get_legend_handles_labels()
h2, l2 = ax2.get_legend_handles_labels()
ax.legend(h1 + h2, l1 + l2, fontsize=7, loc="upper right")

fig.tight_layout()
fig.savefig(FIG / "lindblad_trajectories.png", dpi=150, bbox_inches="tight")
print("figure saved:", FIG / "lindblad_trajectories.png")
