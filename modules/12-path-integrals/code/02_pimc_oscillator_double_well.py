"""Module 12, script 02: path-integral Monte Carlo for the oscillator and the double well.

Equations used (README numbering):
  (5.6)  ring-polymer form of Z: P beads, springs m P / (beta hbar)^2, potential V/P per bead
  (5.7)  exact <x^2> of the P-bead oscillator: (1 / beta m) sum_k 1 / (omega^2 + omega_k^2),
         omega_k = (2P / beta hbar) sin(pi k / P)
  (7.1)  Metropolis acceptance min(1, exp(-Delta S_E / hbar))
  (7.2)  energy estimators: thermodynamic and virial
  (5.8)  imaginary-time correlation function and the gap E_1 - E_0
  (6.5)  dilute instanton gas: mean number of kinks (beta Delta E / 2) tanh(beta Delta E / 2)

Units: hbar = m = omega = k_B = 1 (lengths in sqrt(hbar/m omega), energies in hbar omega).

Algorithm
---------
Many independent ring polymers are updated at once. A move cuts every ring into blocks,
holds the first bead of each block fixed, redraws the interior beads from the free-particle
bridge between the fixed beads (the Levy construction, which samples the kinetic action
exactly), and accepts each block with probability min(1, exp(-eps * Delta sum V)).
Error bars are standard errors over the independent rings.

Parts
-----
A. Oscillator at beta hbar omega = 6 for P = 2 ... 64 beads against the exact finite-P
   result (5.7) and the P -> infinity limit (1/2) coth(beta/2).
B. Oscillator energy against temperature, thermodynamic and virial estimators, asserted
   against the exact energy of the P-bead oscillator,
   E_P = (1/2) coth(P u/2) / cosh(u/2) with 2 sinh(u/2) = beta/P, which tends to
   (1/2) coth(beta/2) as P -> infinity; the classical value T is recovered at high
   temperature. The variance of the thermodynamic estimator exceeds that of the virial
   one at large P.
C. Double well (a = 2.5, S0/hbar = 4.17) at beta = 40: thermal position density, <x^2>,
   energy and the correlation function <x(0) x(tau)> against exact diagonalisation; the
   tunnel splitting from the decay of the correlation function; kink count against the
   dilute-gas value.

Statistical checks use 4.5 standard errors (the run is seeded, so the outcome is
reproducible); where a tolerance is added to that, the comment beside it says what
systematic effect it covers.

Expect: all assertions pass (seeded); figure figures/pimc_oscillator_double_well.png.
Run time about 20 s.
"""
# %%
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.linalg import eigh
from scipy.optimize import brentq

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)

rng = np.random.default_rng(20261220)

# %% [markdown]
# ## The sampler


# %%
def bridge_sweep(paths, eps, pot, block):
    """One Levy-bridge Metropolis move on every block of every ring.

    paths : array (rings, P) of bead positions
    eps   : imaginary-time step beta*hbar/P
    pot   : potential function V(x)
    block : block length in beads (must divide P); block - 1 interior beads are redrawn
    Returns the updated array and the acceptance fraction.
    """
    rings, nbead = paths.shape
    offset = rng.integers(nbead)  # random origin so that the fixed beads change every sweep
    work = np.roll(paths, -offset, axis=1).reshape(rings, nbead // block, block)
    left = work[:, :, 0]  # fixed bead at the start of each block
    right = np.roll(left, -1, axis=1)  # fixed bead at the start of the next block
    new = np.empty_like(work)
    new[:, :, 0] = left
    noise = rng.standard_normal(work.shape)
    for k in range(1, block):
        remaining = block - k + 1  # steps left to the right-hand fixed bead
        mean = new[:, :, k - 1] + (right - new[:, :, k - 1]) / remaining
        new[:, :, k] = mean + np.sqrt(eps * (remaining - 1) / remaining) * noise[:, :, k]
    d_action = eps * (pot(new[:, :, 1:]).sum(axis=-1) - pot(work[:, :, 1:]).sum(axis=-1))
    accept = np.log(rng.random(d_action.shape)) < -d_action
    work = np.where(accept[:, :, None], new, work)
    return np.roll(work.reshape(rings, nbead), offset, axis=1), accept.mean()


def run_pimc(pot, dpot, beta, nbead, rings, blocks, n_equil, n_meas, x_init=0.0, flip=False, shift=0.0):
    """Sample ring polymers and return per-ring averages of the basic estimators.

    blocks : list of block lengths used in turn by bridge_sweep
    shift  : rms size of a rigid translation of the whole ring, tried once per sweep
             (0 disables it). It moves the centroid, which bridge moves do only slowly
             when the ring is small compared with the thermal spread (high temperature).
    flip   : also apply the reflection x -> -x at random (a symmetry of the double well).
    Returns a dict with arrays over rings: x2, e_virial, e_thermo; the mean correlation
    function per ring (rings, P); and the final configurations.
    """
    eps = beta / nbead
    paths = x_init + 0.1 * rng.standard_normal((rings, nbead))
    acc = {b: [] for b in blocks}
    x2 = np.zeros(rings)
    e_vir = np.zeros(rings)
    e_thermo = np.zeros(rings)
    corr = np.zeros((rings, nbead))
    hist_samples = []
    for it in range(n_equil + n_meas):
        for b in blocks:
            paths, a = bridge_sweep(paths, eps, pot, b)
            acc[b].append(a)
        if shift > 0.0:  # rigid translation: only the potential part of the action changes
            trial = paths + shift * rng.standard_normal((rings, 1))
            d_act = eps * (pot(trial).sum(axis=1) - pot(paths).sum(axis=1))
            ok = np.log(rng.random(rings)) < -d_act
            paths = np.where(ok[:, None], trial, paths)
        if flip:  # global reflection x -> -x: a symmetry of the double well, always accepted
            paths = paths * np.where(rng.random((rings, 1)) < 0.5, -1.0, 1.0)
        if it >= n_equil:
            x2 += (paths**2).mean(axis=1)
            e_vir += (pot(paths) + 0.5 * paths * dpot(paths)).mean(axis=1)
            dxs = np.roll(paths, -1, axis=1) - paths
            e_thermo += 0.5 / eps - (dxs**2).mean(axis=1) / (2 * eps**2) + pot(paths).mean(axis=1)
            fx = np.fft.rfft(paths, axis=1)
            corr += np.fft.irfft(np.abs(fx) ** 2, n=nbead, axis=1) / nbead
            if it % 10 == 0:
                hist_samples.append(paths[:, ::8].ravel().copy())
    out = dict(x2=x2 / n_meas, e_virial=e_vir / n_meas, e_thermo=e_thermo / n_meas, corr=corr / n_meas,
               paths=paths, acc={b: float(np.mean(v)) for b, v in acc.items()},
               samples=np.concatenate(hist_samples) if hist_samples else None)
    return out


def mean_err(per_ring):
    """Mean and standard error over independent rings."""
    return per_ring.mean(axis=0), per_ring.std(axis=0, ddof=1) / np.sqrt(per_ring.shape[0])


def x2_finite_p(beta, nbead):
    """Exact <x^2> of the P-bead oscillator, eq. (5.7), in units hbar/(m omega)."""
    k = np.arange(nbead)
    omega_k = 2.0 * nbead / beta * np.sin(np.pi * k / nbead)
    return np.sum(1.0 / (1.0 + omega_k**2)) / beta


def energy_finite_p(beta, nbead):
    """Exact internal energy of the P-bead oscillator, in units hbar*omega.

    Z_P = 1 / [2 sinh(P u / 2)] with 2 sinh(u/2) = beta/P (solutions, Problem 14a), so
    E_P = -d ln Z_P / d beta = (1/2) coth(P u / 2) / cosh(u / 2).
    """
    u = 2.0 * np.arcsinh(0.5 * beta / nbead)
    return 0.5 / np.tanh(0.5 * nbead * u) / np.cosh(0.5 * u)


# the two exact finite-P results are tied together by the virial theorem E = m omega^2 <x^2>
for _beta, _p in ((6.0, 1), (6.0, 7), (0.5, 8), (10.0, 160)):
    assert abs(energy_finite_p(_beta, _p) - x2_finite_p(_beta, _p)) < 1e-12
assert abs(energy_finite_p(3.0, 100000) - 0.5 / np.tanh(1.5)) < 1e-9


# %% [markdown]
# ## A. Oscillator: convergence in the number of beads

# %%
v_ho = lambda xx: 0.5 * xx**2
dv_ho = lambda xx: xx

BETA_A = 6.0  # beta hbar omega
x2_cont = 0.5 / np.tanh(BETA_A / 2)  # P -> infinity
x2_classical = 1.0 / BETA_A  # P = 1: classical equipartition
P_A = [2, 4, 8, 16, 32, 64]
res_A = []
print(f"A. oscillator, beta hbar omega = {BETA_A}: <x^2> continuum {x2_cont:.5f}, classical {x2_classical:.5f}")
assert abs(x2_finite_p(BETA_A, 1) - x2_classical) < 1e-14
assert abs(x2_finite_p(BETA_A, 4096) - x2_cont) < 1e-6
for P in P_A:
    out = run_pimc(v_ho, dv_ho, BETA_A, P, rings=1500, blocks=[P] if P <= 8 else [8, P // 2], n_equil=60, n_meas=240, shift=0.5)
    m, e = mean_err(out["x2"])
    exact_p = x2_finite_p(BETA_A, P)
    res_A.append((P, m, e, exact_p))
    print(f"   P = {P:3d}: PIMC {m:.4f} +- {e:.4f}, exact finite-P {exact_p:.4f}, deviation {(m - exact_p) / e:+.1f} sigma")
    assert abs(m - exact_p) < 4.5 * e

# %% [markdown]
# ## B. Oscillator: energy against temperature, two estimators

# %%
T_B = np.array([0.1, 0.2, 0.35, 0.5, 0.75, 1.0, 1.5, 2.0])  # k_B T / hbar omega
res_B = []
print("B. oscillator energy:  T    exact    exact(P)  virial            thermodynamic")
for temp in T_B:
    beta = 1.0 / temp
    P = int(max(8, 8 * np.ceil(2 * beta)))  # eps <= 1/16
    out = run_pimc(v_ho, dv_ho, beta, P, rings=800, blocks=[8, P // 2] if P > 8 else [8], n_equil=60, n_meas=200,
                   shift=np.sqrt(temp))
    ev, eve = mean_err(out["e_virial"])
    et, ete = mean_err(out["e_thermo"])
    exact = 0.5 / np.tanh(0.5 * beta)  # P -> infinity
    exact_p = energy_finite_p(beta, P)  # what the sampler should give at this P
    res_B.append((temp, exact, ev, eve, et, ete))
    print(f"   {temp:5.2f}  {exact:.4f}   {exact_p:.4f}    {ev:.4f} +- {eve:.4f}   {et:.4f} +- {ete:.4f}   (P = {P})")
    # both estimators have the same mean at every P: compare with the exact finite-P energy,
    # with no allowance for Trotter bias
    assert abs(ev - exact_p) < 4.5 * eve and abs(et - exact_p) < 4.5 * ete
    assert abs(exact_p / exact - 1.0) < 2e-3  # the Trotter bias itself is small at eps <= 1/16
res_B = np.array(res_B)
ratio_var = (res_B[0, 5] / res_B[0, 3]) ** 2
ratio_hot = (res_B[-1, 5] / res_B[-1, 3]) ** 2
print(f"   variance ratio thermodynamic/virial: {ratio_var:.1f} at T = 0.1 (P = 160), {ratio_hot:.2f} at T = 2 (P = 8)")
assert ratio_var > 2.5

# %% [markdown]
# ## C. Double well: tunnelling in imaginary time

# %%
A_DW = 2.5  # minima at +-a (osc. lengths); S0/hbar = (2/3) a^2 = 4.17
v_dw = lambda xx: (xx**2 - A_DW**2) ** 2 / (8 * A_DW**2)
dv_dw = lambda xx: xx * (xx**2 - A_DW**2) / (2 * A_DW**2)
BETA_C, P_C = 40.0, 400  # eps = 0.1
EPS_C = BETA_C / P_C

# exact reference by diagonalisation (sinc DVR)
NG = 400
xg = np.linspace(-8.0, 8.0, NG)
dxg = xg[1] - xg[0]
ii = np.arange(NG)
dd = ii[:, None] - ii[None, :]
kin = np.where(dd == 0, np.pi**2 / 3.0, 2.0 * (-1.0) ** dd / np.where(dd == 0, 1, dd) ** 2) / (2 * dxg**2)
en, vec = eigh(kin + np.diag(v_dw(xg)))
en, vec = en[:40], vec[:, :40] / np.sqrt(dxg)
boltz = np.exp(-BETA_C * (en - en[0]))
Z = boltz.sum()
dens_exact = (vec**2 * boltz).sum(axis=1) / Z  # thermal position density
x2_exact = np.sum(xg**2 * dens_exact) * dxg
e_exact = np.sum(en * boltz) / Z
xmat = vec.T @ (xg[:, None] * vec) * dxg  # matrix elements <n|x|m>
taus = np.arange(P_C) * EPS_C


def corr_exact(tau):
    """<x(0) x(tau)> at inverse temperature BETA_C from the spectral sum (5.8)."""
    w = np.exp(-(BETA_C - tau) * (en[:, None] - en[0]) - tau * (en[None, :] - en[0]))
    return np.sum(w * xmat**2) / Z


c_exact = np.array([corr_exact(t) for t in taus])
gap_exact = en[1] - en[0]

out = run_pimc(v_dw, dv_dw, BETA_C, P_C, rings=400, blocks=[8, 40, 100], n_equil=400, n_meas=1600,
               x_init=A_DW, flip=True)
x2m, x2e = mean_err(out["x2"])
evm, eve = mean_err(out["e_virial"])
etm, ete = mean_err(out["e_thermo"])
cm, ce = mean_err(out["corr"])
print(f"C. double well a = {A_DW}, beta = {BETA_C}, P = {P_C}; acceptance by block length: "
      + ", ".join(f"{b}: {a:.2f}" for b, a in out["acc"].items()))
print(f"   <x^2>: PIMC {x2m:.4f} +- {x2e:.4f}, exact {x2_exact:.4f}")
print(f"   E: virial {evm:.4f} +- {eve:.4f}, thermodynamic {etm:.4f} +- {ete:.4f}, exact {e_exact:.4f}")
# added tolerances cover the O(eps^2) Trotter bias at eps = 0.1 (the reference is the P -> infinity value)
assert abs(x2m - x2_exact) < 4.5 * x2e + 5e-3
assert abs(evm - e_exact) < 4.5 * eve + 2e-3
assert abs(etm - e_exact) < 4.5 * ete + 2e-3
half = P_C // 2
print(f"   C(beta/2): PIMC {cm[half]:.3f} +- {ce[half]:.3f}, exact {c_exact[half]:.3f}")
assert abs(cm[half] - c_exact[half]) < 4.5 * ce[half] + 0.01

# gap from the correlation function: for tau >~ 5 only the doublet survives and
# C(tau) / C(beta/2) = cosh(Delta (beta/2 - tau)); solve at tau = 6
i6 = int(round(6.0 / EPS_C))
target = cm[i6] / cm[half]
gap_pimc = brentq(lambda g: np.cosh(g * (BETA_C / 2 - taus[i6])) - target, 1e-4, 1.0)
# error by propagating the ring-to-ring scatter of the ratio
ratios = out["corr"][:, i6].reshape(20, -1).mean(axis=1) / out["corr"][:, half].reshape(20, -1).mean(axis=1)
gaps = [brentq(lambda g: np.cosh(g * (BETA_C / 2 - taus[i6])) - max(r, 1.0001), 1e-5, 1.0) for r in ratios]
gap_err = np.std(gaps, ddof=1) / np.sqrt(len(gaps))
S0 = 2.0 * A_DW**2 / 3.0
gap_inst = 2.0 * np.sqrt(6.0 * S0 / np.pi) * np.exp(-S0)
print(f"   tunnel splitting: PIMC {gap_pimc:.4f} +- {gap_err:.4f}, exact {gap_exact:.4f}, one-loop instanton {gap_inst:.4f}")
assert abs(gap_pimc - gap_exact) < 4.5 * gap_err + 2e-3

# kinks: count sign changes of the path smoothed over 2 time units
win = 20  # beads in the smoothing window
smooth = out["paths"].reshape(out["paths"].shape[0], P_C // win, win).mean(axis=2)
sgn = np.sign(smooth)
kinks = (sgn != np.roll(sgn, -1, axis=1)).sum(axis=1)
y = BETA_C * gap_exact / 2
print(f"   kinks per path: counted {kinks.mean():.2f} +- {kinks.std(ddof=1) / np.sqrt(len(kinks)):.2f};"
      f" dilute gas (beta dE/2) tanh(beta dE/2) = {y * np.tanh(y):.2f}; all even: {bool(np.all(kinks % 2 == 0))}")
assert np.all(kinks % 2 == 0)  # a closed path crosses the barrier an even number of times
# The dilute-gas value is only a guide here: at S0/hbar = 4.2 the gas is not very dilute and
# the count depends on the smoothing window, so the tolerance is loose (30 per cent).
assert abs(kinks.mean() - y * np.tanh(y)) < 0.35

# %% [markdown]
# ## Figure

# %%
fig, ax = plt.subplots(2, 2, figsize=(11, 8))

res_A = np.array(res_A)
pp = np.arange(1, 81)
ax[0, 0].semilogx(pp, [x2_finite_p(BETA_A, p) for p in pp], "C0-", label="exact, $P$ beads (5.7)")
ax[0, 0].errorbar(res_A[:, 0], res_A[:, 1], yerr=res_A[:, 2], fmt="ko", ms=4, capsize=3, label="PIMC")
ax[0, 0].axhline(x2_cont, color="C3", ls="--", label=r"quantum, $\frac{1}{2}\coth(\beta\hbar\omega/2)$")
ax[0, 0].axhline(x2_classical, color="C2", ls=":", label=r"classical, $k_BT/m\omega^2$")
ax[0, 0].set_xlabel("beads $P$")
ax[0, 0].set_ylabel(r"$\langle x^2\rangle$ / $(\hbar/m\omega)$")
ax[0, 0].legend(fontsize=8)
ax[0, 0].set_title(r"(a) oscillator, $\beta\hbar\omega=6$")

tfine = np.linspace(0.05, 2.1, 200)
ax[0, 1].plot(tfine, 0.5 / np.tanh(0.5 / tfine), "C3-", label="exact")
ax[0, 1].plot(tfine, tfine, "C2:", label="classical $k_BT$")
ax[0, 1].errorbar(res_B[:, 0] * 1.02, res_B[:, 4], yerr=res_B[:, 5], fmt="s", color="0.5", ms=4, capsize=2, label="thermodynamic")
ax[0, 1].errorbar(res_B[:, 0], res_B[:, 2], yerr=res_B[:, 3], fmt="ko", ms=4, capsize=2, label="virial")
ax[0, 1].set_xlabel(r"$k_BT/\hbar\omega$")
ax[0, 1].set_ylabel(r"$E$ / $\hbar\omega$")
ax[0, 1].legend(fontsize=8)
ax[0, 1].set_title("(b) oscillator energy, two estimators")

ax[1, 0].hist(out["samples"], bins=90, range=(-5, 5), density=True, color="0.8", label="PIMC beads")
ax[1, 0].plot(xg, dens_exact, "C3", label=r"exact $\sum_n e^{-\beta E_n}\vert\psi_n\vert^2/Z$")
ax[1, 0].set_xlim(-5, 5)
ax[1, 0].set_xlabel(r"$x$ / $\sqrt{\hbar/m\omega}$")
ax[1, 0].set_ylabel(r"position density / $\sqrt{m\omega/\hbar}$")
ax[1, 0].legend(fontsize=8, loc="upper center")
ins = ax[1, 0].inset_axes([0.36, 0.12, 0.3, 0.42])
ins.errorbar(taus[: half + 1 : 10], cm[: half + 1 : 10], yerr=ce[: half + 1 : 10], fmt="k.", ms=3)
ins.plot(taus[: half + 1], c_exact[: half + 1], "C3", lw=1)
ins.set_xlabel(r"$\omega\tau$", fontsize=7)
ins.set_ylabel(r"$\langle x(0)x(\tau)\rangle$", fontsize=7)
ins.tick_params(labelsize=6)
ax[1, 0].set_title(r"(c) double well, $\beta\hbar\omega=40$; inset: correlation function")

tau_smooth = (np.arange(P_C // win) + 0.5) * win * EPS_C  # centres of the smoothing windows
for n_kink, col in ((0, "C0"), (2, "C3")):
    pick = np.flatnonzero(kinks == n_kink)[0]  # first ring with this number of kinks
    ax[1, 1].plot(taus, out["paths"][pick], col, lw=0.5, alpha=0.6)
    ax[1, 1].plot(tau_smooth, smooth[pick], col, lw=2, label=f"{n_kink} kinks (thick: smoothed)")
ax[1, 1].legend(fontsize=8, loc="center right")
ax[1, 1].axhline(A_DW, color="0.6", ls=":")
ax[1, 1].axhline(-A_DW, color="0.6", ls=":")
ax[1, 1].set_xlabel(r"imaginary time $\omega\tau$")
ax[1, 1].set_ylabel(r"$x(\tau)$ / $\sqrt{\hbar/m\omega}$")
ax[1, 1].set_title("(d) sampled paths: instanton and anti-instanton")

fig.tight_layout()
fig.savefig(FIG / "pimc_oscillator_double_well.png", dpi=150, bbox_inches="tight")
print("figure written:", FIG / "pimc_oscillator_double_well.png")
