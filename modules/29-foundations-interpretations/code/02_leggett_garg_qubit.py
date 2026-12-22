# %% [markdown]
# # Module 29, script 02: the Leggett-Garg inequality for a driven qubit
#
# A qubit is driven at Rabi angular frequency Omega and measured projectively in
# the Z basis at pairs of times. The Leggett-Garg combination
# K = C12 + C23 - C13 is estimated from simulated runs (each correlator from its
# own runs, as in an experiment), compared with the analytic result, and with a
# macrorealist (classical telegraph) model. Pure dephasing is then added.

# %%
"""Leggett-Garg inequality: quantum violation, macrorealist bound, dephasing.

Equations used (README numbering)
---------------------------------
(7.8)  K = C12 + C23 - C13 <= 1 for macrorealism per se + noninvasive measurability
(7.9)  quantum two-time correlator for H = (hbar Omega/2) sigma_x, Q = sigma_z:
       C(tau) = cos(Omega tau), state independent; K = 2 cos(Omega tau) - cos(2 Omega tau),
       maximum 3/2 at Omega tau = pi/3
(7.10) with pure dephasing at rate gamma (Lindblad operator sqrt(gamma/2) sigma_z):
       C(tau) = e^{-gamma tau/2} [cos(w tau) + (gamma/(2 w)) sin(w tau)],  w = sqrt(Omega^2 - gamma^2/4)
(7.11) no-signalling in time: measuring Q at t1 changes P(Q at t2) by sin^2(Omega tau)/2
       for an initial Z eigenstate.

Checks
------
1. Monte Carlo estimates of C12, C23, C13 (Lueders rule, separate runs) agree with
   cos(Omega tau) within 5 standard errors; K_max = 3/2 at Omega tau = pi/3.
2. qutip master-equation correlators agree with (7.10) to 1e-6.
3. The telegraph (macrorealist, noninvasive) model satisfies K <= 1 for every tau,
   both analytically, K = 2e^{-x} - e^{-2x} = 1 - (1-e^{-x})^2, and in simulation.
4. Dephasing never removes the violation completely: at short times
   K = 1 + Omega^2 tau^2 (1 - gamma tau) + ..., and for gamma >> Omega the
   maximum tends to K_max - 1 = (Omega/gamma)^2 (checked at gamma = 50 Omega).
5. NSIT difference equals sin^2(Omega tau)/2.

What to expect
--------------
All assertions pass. Figure figures/leggett_garg.png. Runtime ~10 s.
"""
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import qutip as qt
from scipy.optimize import minimize_scalar

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)
rng = np.random.default_rng(29)

Omega = 2 * np.pi * 10e6      # rad/s, Rabi angular frequency (a 10 MHz drive)
sx, sz = qt.sigmax(), qt.sigmaz()
H = 0.5 * Omega * sx          # Hamiltonian / hbar (rad/s)
P = {+1: qt.basis(2, 0).proj(), -1: qt.basis(2, 1).proj()}   # Z projectors, Z|0> = +|0>


def evolve(rho, t, gamma=0.0):
    """Density matrix after time t (s) under H and dephasing at rate gamma (s^-1)."""
    if t == 0:
        return rho
    c_ops = [np.sqrt(gamma / 2) * sz] if gamma > 0 else []
    return qt.mesolve(H, rho, [0, t], c_ops=c_ops, options={"atol": 1e-12, "rtol": 1e-10}).states[-1]


# %% [markdown]
# ## 1. Two-time correlators by sampling, Lueders rule

# %%
def sample_pair(rho0, t_a, t_b, n, gamma=0.0):
    """Sample n runs: measure Z at t_a and t_b only. Returns mean of the product and its s.e."""
    rho_a = evolve(rho0, t_a, gamma)
    p_plus = qt.expect(P[+1], rho_a).real
    q1 = np.where(rng.random(n) < p_plus, 1, -1)
    prods = np.empty(n)
    for s in (+1, -1):
        post = (P[s] * rho_a * P[s]).unit()          # Lueders update
        post_b = evolve(post, t_b - t_a, gamma)
        pb = qt.expect(P[+1], post_b).real
        idx = q1 == s
        q2 = np.where(rng.random(idx.sum()) < pb, 1, -1)
        prods[idx] = s * q2
    return prods.mean(), prods.std(ddof=1) / np.sqrt(n)


rho0 = qt.ket2dm((qt.basis(2, 0) + 0.3 * qt.basis(2, 1)).unit())   # arbitrary initial state
tau_star = np.pi / (3 * Omega)                                     # s
n_runs = 40000
C12, e12 = sample_pair(rho0, 0.0, tau_star, n_runs)
C23, e23 = sample_pair(rho0, tau_star, 2 * tau_star, n_runs)
C13, e13 = sample_pair(rho0, 0.0, 2 * tau_star, n_runs)
K_mc = C12 + C23 - C13
eK = np.sqrt(e12**2 + e23**2 + e13**2)
print(f"sampled at Omega tau = pi/3: C12={C12:.4f} C23={C23:.4f} C13={C13:.4f}  K = {K_mc:.4f} +- {eK:.4f}")
for c, e, ana in [(C12, e12, 0.5), (C23, e23, 0.5), (C13, e13, -0.5)]:
    assert abs(c - ana) < 5 * e
assert abs(K_mc - 1.5) < 5 * eK
print(f"violation of K <= 1 by {(K_mc-1)/eK:.0f} standard errors")

# %% [markdown]
# ## 2. Correlator with dephasing: master equation vs eq. (7.10)

# %%
def C_exact(tau, gamma):
    """Two-time correlator (dimensionless), eq. (7.10). For gamma > 2 Omega, w is imaginary
    and the same expression (evaluated in complex arithmetic) gives the overdamped solution."""
    w = np.sqrt(complex(Omega**2 - gamma**2 / 4))
    if abs(w) < 1e-12 * Omega:        # critical damping
        return np.exp(-gamma * tau / 2) * (1 + gamma * tau / 2)
    return (np.exp(-gamma * tau / 2) * (np.cos(w * tau) + gamma / (2 * w) * np.sin(w * tau))).real


def C_master(tau, gamma):
    """C(tau) = z(tau) starting from +z, computed with qutip (state independent for unital dynamics)."""
    return qt.expect(sz, evolve(P[+1], tau, gamma)).real


for g in [0.0, 0.2 * Omega, 1.0 * Omega, 5.0 * Omega]:
    for tau in [0.3 / Omega, 1.0 / Omega, 2.5 / Omega]:
        assert abs(C_master(tau, g) - C_exact(tau, g)) < 1e-6
# state independence of the Lueders correlator: compare two initial states exactly
def C_lueders(rho, tau, gamma):
    tot = 0.0
    for s in (+1, -1):
        p = qt.expect(P[s], rho).real
        post = evolve((P[s] * rho * P[s]).unit(), tau, gamma)
        tot += s * p * qt.expect(sz, post).real
    return tot


for rho in [rho0, qt.ket2dm((qt.basis(2, 0) + 1j * qt.basis(2, 1)).unit())]:
    assert abs(C_lueders(rho, 0.7 / Omega, 0.3 * Omega) - C_exact(0.7 / Omega, 0.3 * Omega)) < 1e-6
print("master-equation correlators agree with eq. (7.10); correlator is state independent")


def K_of(tau, gamma):
    return 2 * C_exact(tau, gamma) - C_exact(2 * tau, gamma)


def K_max(gamma):
    """Maximum over tau of K; returns (K_max, Omega tau at the maximum). Grid then refine."""
    xg = np.logspace(-4, np.log10(3.0), 1500)
    Kg = np.array([K_of(x / Omega, gamma) for x in xg])
    i = int(np.argmax(Kg))
    lo, hi = xg[max(i - 1, 0)], xg[min(i + 1, len(xg) - 1)]
    res = minimize_scalar(lambda x: -K_of(x / Omega, gamma), bounds=(lo, hi), method="bounded",
                          options={"xatol": 1e-12})
    return -res.fun, res.x


Kmax0, x0 = K_max(0.0)
assert abs(Kmax0 - 1.5) < 1e-9 and abs(x0 - np.pi / 3) < 1e-4
# short-time expansion K = 1 + (Omega tau)^2 (1 - gamma tau)
g_test, tau_s = 3.0 * Omega, 1e-3 / Omega
assert abs((K_of(tau_s, g_test) - 1) / ((Omega * tau_s) ** 2 * (1 - g_test * tau_s)) - 1) < 1e-2
# strong dephasing: K_max - 1 -> (Omega/gamma)^2
for ratio in [10.0, 50.0]:
    Km, xm = K_max(ratio * Omega)
    print(f"gamma/Omega = {ratio:.0f}: K_max - 1 = {Km-1:.3e}, (Omega/gamma)^2 = {1/ratio**2:.3e}, "
          f"at gamma tau = {xm*ratio:.1f}")
assert abs((K_max(50 * Omega)[0] - 1) * 50**2 - 1) < 0.1

# A real qubit: Omega/2pi = 10 MHz, T2 = 20 us  (gamma = 1/T2 is the coherence decay rate)
gam_real = 1 / 20e-6
Kr, xr = K_max(gam_real)
print(f"qubit with Omega/2pi = 10 MHz and T2 = 20 us: gamma/Omega = {gam_real/Omega:.2e}, "
      f"K_max = {Kr:.5f} at Omega tau = {xr:.4f}")

# %% [markdown]
# ## 3. Macrorealist telegraph model and 4. no-signalling in time

# %%
def telegraph_K(x):
    """K for a symmetric telegraph process with flip rate r, x = 2 r tau: C = e^{-x}."""
    return 2 * np.exp(-x) - np.exp(-2 * x)


xs_t = np.linspace(0, 5, 501)
assert np.all(telegraph_K(xs_t) <= 1 + 1e-15)
assert np.allclose(telegraph_K(xs_t), 1 - (1 - np.exp(-xs_t)) ** 2)
# simulate the telegraph process: one trajectory per run, sampled at t1, t2, t3 (noninvasive)
r_flip = 0.5 * Omega          # s^-1
tau_tel = 1.0 / Omega
n = 200000
q1 = rng.choice([-1, 1], n)
flip12 = rng.random(n) < 0.5 * (1 - np.exp(-2 * r_flip * tau_tel))
flip23 = rng.random(n) < 0.5 * (1 - np.exp(-2 * r_flip * tau_tel))
q2 = q1 * np.where(flip12, -1, 1)
q3 = q2 * np.where(flip23, -1, 1)
K_tel = np.mean(q1 * q2) + np.mean(q2 * q3) - np.mean(q1 * q3)
print(f"telegraph model (x = {2*r_flip*tau_tel:.1f}): K = {K_tel:.4f}, analytic {telegraph_K(2*r_flip*tau_tel):.4f}")
assert abs(K_tel - telegraph_K(2 * r_flip * tau_tel)) < 0.01
# any per-run assignment of +-1 values gives q1q2 + q2q3 - q1q3 <= 1
for a in (-1, 1):
    for b in (-1, 1):
        for c in (-1, 1):
            assert a * b + b * c - a * c <= 1

# NSIT: start in |0>, compare P(Q=+1 at 2 tau) with and without a measurement at tau
for tau in [0.4 / Omega, np.pi / (3 * Omega), 1.3 / Omega]:
    rho = P[+1]
    p_no = qt.expect(P[+1], evolve(rho, 2 * tau)).real
    rho_tau = evolve(rho, tau)
    rho_meas = P[+1] * rho_tau * P[+1] + P[-1] * rho_tau * P[-1]
    p_yes = qt.expect(P[+1], evolve(rho_meas, tau)).real
    assert abs((p_yes - p_no) - np.sin(Omega * tau) ** 2 / 2) < 1e-8
print("no-signalling-in-time violation equals sin^2(Omega tau)/2")

# %% [markdown]
# ## Figure

# %%
x = np.linspace(0, 2 * np.pi, 400)
fig, axs = plt.subplots(1, 2, figsize=(11, 4.2))
ax = axs[0]
for gr, ls in [(0.0, "-"), (0.3, "--"), (1.0, "-."), (3.0, ":")]:
    ax.plot(x, [K_of(xx / Omega, gr * Omega) for xx in x], ls, label=fr"$\gamma/\Omega$ = {gr:.3g}")
ax.plot(x, telegraph_K(x), color="grey", lw=2, alpha=0.6, label=r"telegraph model, $x = 2r\tau$")
ax.errorbar([np.pi / 3], [K_mc], yerr=[eK], fmt="ko", ms=4, label="sampled, 40 000 runs per correlator")
ax.axhline(1, color="k", lw=0.8)
ax.set_xlabel(r"$\Omega\tau$ (rad)   [telegraph: $2r\tau$]")
ax.set_ylabel(r"$K = C_{12}+C_{23}-C_{13}$")
ax.set_ylim(-3.2, 1.7)
ax.legend(fontsize=7, loc="upper center", bbox_to_anchor=(0.5, -0.15), ncol=3)
ax.set_title("Leggett-Garg combination")
ax = axs[1]
gs = np.logspace(-2, 2, 40)
ax.loglog(gs, [K_max(g * Omega)[0] - 1 for g in gs], label="exact, eq. (7.10)")
ax.loglog(gs[gs > 1], 1 / gs[gs > 1] ** 2, "k--", lw=0.8, label=r"$(\Omega/\gamma)^2$")
ax.set_ylim(5e-5, 1)
ax.set_xlabel(r"dephasing rate $\gamma/\Omega$")
ax.set_ylabel(r"max$_\tau K - 1$")
ax.set_title("violation shrinks but survives Markovian dephasing")
ax.legend(fontsize=8)
fig.tight_layout()
fig.savefig(FIG / "leggett_garg.png", dpi=150, bbox_inches="tight")
plt.close(fig)
print("figure written; all checks passed")
