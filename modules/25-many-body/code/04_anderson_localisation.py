"""Module 25, script 04: Anderson localisation in one dimension by transfer matrices.

What the script does
--------------------
Part A, the 1D Anderson model (README eq. 9.1): a tight-binding chain with hopping |t| = 1 and
on-site energies eps_n drawn uniformly from [-W/2, W/2]. The Schroedinger equation
psi_{n+1} = (E - eps_n) psi_n - psi_{n-1} is iterated as a 2x2 transfer-matrix product, and
the Lyapunov exponent gamma = lim (1/N) ln|psi_N| (the inverse localisation length,
xi = 1/gamma, in lattice units) is computed, many disorder realisations in parallel.
Checks, all asserted:
  A1. Away from the band centre gamma agrees with the weak-disorder (Thouless) result
      gamma = W^2 / (24 (4 t^2 - E^2))  (README eq. 9.4) to 5 % at W = 0.6.
  A2. At the band centre E = 0 the perturbative result fails by the Kappus-Wegner factor:
      gamma(0) = 0.9139 W^2/96, i.e. xi(0) = 105.0/W^2 (README section 9.2), to 4 %.
  A3. The transmission of a finite disordered segment between clean leads obeys
      <ln T> = -2 L gamma (README eq. 9.5): slope within 4 %. ln T is broadly
      distributed: its variance grows as 4 L gamma, twice as fast as -<ln T> (single-parameter
      scaling, README eq. 9.5; asserted to 10 % from the slope at L >= 200), so <T> and
      exp<ln T> differ.

Part B, a classical counterpart: a plane acoustic wave at normal incidence on a randomly
layered medium of constant density (README section 9.4). Layers of thickness d have sound
speeds c_j = c_bar (1 + s u_j), u_j uniform on [-1, 1]. Pressure p and dp/dx are continuous
at the interfaces, so each layer contributes an exact 2x2 propagator and the problem is
the Helmholtz equation p'' + (omega/c(x))^2 p = 0. Writing (c_0/c)^2 = 1 + eta(x) with
c_0^{-2} = <c^{-2}>, the weak-disorder Lyapunov exponent per unit length is
    gamma = k_0^2 S_eta(2 k_0) / 8,   S_eta(q) = <eta^2> d sinc^2(q d / 2),     k_0 = omega/c_0
(README eq. 9.7). Check B1: the transfer-matrix gamma agrees with this to 5 % for
k_0 d <= 1. At low frequency gamma grows as omega^2: thin layering looks like attenuation
with an apparent Q that falls as 1/omega (the O'Doherty-Anstey effect, README section 9.4).

Units: Part A dimensionless (energies in units of t, lengths in lattice spacings).
Part B: lengths in metres, speeds in m/s, frequencies in Hz.

Expect: all assertions pass; figures/anderson_localisation.png. Run time about 20 s.

Run from the repository root:
  .venv/bin/python modules/25-many-body/code/04_anderson_localisation.py
"""
# %%
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.special import gamma as Gamma

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)
rng = np.random.default_rng(2025)

# %% [markdown]
# ## Part A. The 1D Anderson model


# %%
def lyapunov(E, W, N, samples):
    """Lyapunov exponent for arrays of energies E and disorder widths W (same shape),
    averaged over `samples` independent chains of N sites each. Returns mean and std error."""
    E = np.repeat(np.atleast_1d(E)[:, None], samples, axis=1)
    W = np.repeat(np.atleast_1d(W)[:, None], samples, axis=1)
    psi_prev = np.zeros_like(E)
    psi = np.ones_like(E)
    logsum = np.zeros_like(E)
    block = 50
    for n in range(N):
        eps = W * (rng.random(E.shape) - 0.5)
        psi, psi_prev = (E - eps) * psi - psi_prev, psi
        if n % block == block - 1:  # renormalise to avoid overflow
            norm = np.sqrt(psi**2 + psi_prev**2)
            logsum += np.log(norm)
            psi /= norm
            psi_prev /= norm
    logsum += np.log(np.sqrt(psi**2 + psi_prev**2))
    g = logsum / N
    return g.mean(axis=1), g.std(axis=1) / np.sqrt(samples)


W0 = 0.6
Es = np.array([0.0, 0.5, 1.5, 1.8])
gam, err = lyapunov(Es, np.full(Es.shape, W0), N=100_000, samples=48)
thouless = W0**2 / (24 * (4 - Es**2))
kw = 8 * (Gamma(0.75) / Gamma(0.25)) ** 2  # Kappus-Wegner factor at E = 0
print(f"Kappus-Wegner factor 8 Gamma(3/4)^2/Gamma(1/4)^2 = {kw:.4f}; "
      f"xi(0) W^2 = 96/{kw:.4f} = {96 / kw:.2f}")
print(f"A1/A2: W = {W0}")
for E, g_, e_, th in zip(Es, gam, err, thouless):
    print(f"   E = {E:.1f}: gamma = {g_:.4e} +- {e_:.1e}; Thouless {th:.4e}; ratio {g_ / th:.4f}")
assert abs(gam[1] / thouless[1] - 1) < 0.05
assert abs(gam[2] / thouless[2] - 1) < 0.05
assert abs(gam[0] / (kw * thouless[0]) - 1) < 0.04

# xi(E) across the band for the figure
E_scan = np.linspace(-2.6, 2.6, 53)
W_scan = 1.0
g_scan, _ = lyapunov(E_scan, np.full(E_scan.shape, W_scan), N=20_000, samples=16)

# %% [markdown]
# ### A3. Transmission of a finite segment between clean leads


# %%
def transmission(E, W, L, samples):
    """Transmission probability through L disordered sites (n = 1..L) between clean leads.
    Lattice equation psi_{n+1} + psi_{n-1} + eps_n psi_n = E psi_n, so E = 2 cos k in the
    leads. Impose a single plane wave e^{ikn} on the right (sites L+1, L+2), iterate
    backwards with psi_{n-1} = (E - eps_n) psi_n - psi_{n+1}, and decompose the left-lead
    solution (sites 0, 1 obey the clean equation at site 0) as A e^{ikn} + B e^{-ikn}.
    Then T = 1/|A|^2."""
    k = np.arccos(E / 2)
    psi_hi = np.exp(1j * k * (L + 2)) * np.ones(samples)  # psi_{n+1}
    psi = np.exp(1j * k * (L + 1)) * np.ones(samples)  # psi_n, starting at n = L+1
    for n in range(L + 1, 0, -1):
        eps = W * (rng.random(samples) - 0.5) if n <= L else 0.0
        psi, psi_hi = (E - eps) * psi - psi_hi, psi  # (psi_{n-1}, psi_n)
    # now psi = psi_0, psi_hi = psi_1
    M = np.array([[1.0, 1.0], [np.exp(1j * k), np.exp(-1j * k)]])
    AB = np.linalg.solve(M, np.vstack([psi, psi_hi]))
    return 1.0 / np.abs(AB[0]) ** 2


# sanity: a clean segment (W = 0) is perfectly transmitting
assert np.allclose(transmission(0.7, 0.0, 50, 4), 1.0, atol=1e-10)

E_t, W_t = 0.5, 1.0
gam_t, _ = lyapunov(np.array([E_t]), np.array([W_t]), N=100_000, samples=32)
Ls = np.array([50, 100, 200, 400, 800])
mean_lnT, var_lnT = [], []
for L in Ls:
    T = transmission(E_t, W_t, L, 4000)
    mean_lnT.append(np.mean(np.log(T)))
    var_lnT.append(np.var(np.log(T)))
mean_lnT, var_lnT = np.array(mean_lnT), np.array(var_lnT)
slope = np.polyfit(Ls, mean_lnT, 1)[0]
print(f"\nA3: E = {E_t}, W = {W_t}: slope d<ln T>/dL = {slope:.4e}; -2 gamma = {-2 * gam_t[0]:.4e}")
print(f"    var(ln T)/(-<ln T>) at L = {Ls[-1]}: {var_lnT[-1] / -mean_lnT[-1]:.2f} "
      "(single-parameter scaling predicts 2 for L >> xi)")
assert abs(slope / (-2 * gam_t[0]) - 1) < 0.04
var_slope = np.polyfit(Ls[2:], var_lnT[2:], 1)[0]  # d var(ln T)/dL from L = 200, 400, 800
print(f"    d var(ln T)/dL = {var_slope:.4e} = {var_slope / -slope:.3f} x (-d<ln T>/dL); predicted 2")
assert abs(var_slope / (-slope) / 2 - 1) < 0.10
T_last = transmission(E_t, W_t, 800, 4000)

# %% [markdown]
# ## Part B. Seismic analogue: a randomly layered acoustic medium


# %%
d = 1.0  # layer thickness (m)
c_bar = 3000.0  # mean sound speed (m/s)
s_rel = 0.15  # relative half-width of the speed distribution
n_burn = 10_000  # layers discarded before measuring (removes the O(1) start-up transient)
n_layers = 80_000  # layers over which the growth rate is measured (80 km of section)
samples = 2000  # independent realisations, run in parallel
# reference speed with <eta> = 0, from the exact moments of the uniform distribution:
# <c^-2> = (1/c_bar^2) / ((1 - s)(1 + s))
c0 = c_bar * np.sqrt(1 - s_rel**2)  # (m/s)
u = np.linspace(-1, 1, 200_001)
eta_u = (c0 / (c_bar * (1 + s_rel * u))) ** 2 - 1
eta2 = np.trapezoid(eta_u**2, u) / 2  # <eta^2>, dimensionless
assert abs(np.trapezoid(eta_u, u) / 2) < 1e-9  # <eta> = 0 by construction


def layered_lyapunov(f):
    """Lyapunov exponent per metre of the layered medium at frequency f (Hz)."""
    w = 2 * np.pi * f  # angular frequency (rad/s)
    k0 = w / c0  # reference wavenumber (1/m)
    p = np.ones(samples)  # pressure (arbitrary units)
    dp = np.zeros(samples)  # dp/dx divided by k0 (same units as p)
    logsum = np.zeros(samples)
    for j in range(n_burn + n_layers):
        kap = w / (c_bar * (1 + s_rel * (2 * rng.random(samples) - 1)))  # 1/m
        cK, sK = np.cos(kap * d), np.sin(kap * d)
        p, dp = cK * p + sK * (k0 / kap) * dp, -(kap / k0) * sK * p + cK * dp
        if j % 50 == 49 or j == n_burn - 1:
            nrm = np.sqrt(p**2 + dp**2)
            if j >= n_burn:
                logsum += np.log(nrm)
            p, dp = p / nrm, dp / nrm
    logsum += np.log(np.sqrt(p**2 + dp**2))
    g = logsum / (n_layers * d)
    return g.mean(), g.std() / np.sqrt(samples)


freqs = np.array([50.0, 100.0, 200.0, 300.0, 477.0])  # Hz; k0 d from 0.1 to 1
g_lay, g_th, g_se = [], [], []
for f in freqs:
    k0 = 2 * np.pi * f / c0
    gm, ge = layered_lyapunov(f)
    g_lay.append(gm)
    g_se.append(ge)
    g_th.append(k0**2 * eta2 * d * np.sinc(k0 * d / np.pi) ** 2 / 8)  # np.sinc(x)=sin(pi x)/(pi x)
g_lay, g_th = np.array(g_lay), np.array(g_th)
print(f"\nB1: layered medium, d = {d} m, c0 = {c0:.1f} m/s, <eta^2> = {eta2:.5f}")
for f, a, b, e in zip(freqs, g_lay, g_th, g_se):
    print(f"   f = {f:6.1f} Hz (k0 d = {2 * np.pi * f / c0 * d:.3f}): gamma = {a:.3e} +- {e:.1e} /m, "
          f"theory {b:.3e} /m, xi = {1 / a / 1e3:8.2f} km, ratio {a / b:.3f}")
assert np.all(np.abs(g_lay / g_th - 1) < 0.05)

# %% [markdown]
# ## Figure

# %%
fig, ax = plt.subplots(1, 3, figsize=(15, 4.3))
Eb = np.linspace(-1.98, 1.98, 300)
ax[0].semilogy(E_scan, 1 / g_scan, "o", ms=3, label=f"transfer matrix, $W={W_scan}t$")
ax[0].semilogy(Eb, 24 * (4 - Eb**2) / W_scan**2, "k-", lw=1, label=r"$24(4t^2-E^2)/W^2$")
ax[0].axvspan(-2, 2, color="0.9", zorder=0)
ax[0].set_xlabel("$E/t$")
ax[0].set_ylabel(r"localisation length $\xi$ (sites)")
ax[0].set_title("(a) 1D Anderson model: every state localised")
ax[0].legend(fontsize=8)

ax[1].plot(Ls, -mean_lnT, "o-", label=r"$-\langle\ln T\rangle$")
ax[1].plot(Ls, var_lnT, "s-", label=r"var$(\ln T)$")
ax[1].plot(Ls, 2 * gam_t[0] * Ls, "k--", lw=1, label=r"$2L/\xi$")
ax[1].set_xlabel("segment length $L$ (sites)")
ax[1].set_title(rf"(b) transmission, $E={E_t}t$, $W={W_t}t$")
ax[1].legend(fontsize=8)
ins = ax[1].inset_axes([0.14, 0.45, 0.34, 0.27])
ins.hist(np.log10(T_last), bins=40, color="C2")
ins.set_xlabel(r"$\log_{10}T$, $L=800$", fontsize=7)
ins.tick_params(labelsize=6)

ff = np.geomspace(10, 600, 200)
k0f = 2 * np.pi * ff / c0
ax[2].loglog(ff, 1 / (k0f**2 * eta2 * d * np.sinc(k0f * d / np.pi) ** 2 / 8) / 1e3, "k-", lw=1,
             label=r"$8/[k_0^2 S_\eta(2k_0)]$")
ax[2].loglog(freqs, 1 / g_lay / 1e3, "o", color="C3", label="transfer matrix")
ax[2].set_xlabel("frequency (Hz)")
ax[2].set_ylabel(r"localisation length (km)")
ax[2].set_title(rf"(c) 1 m layers, $\pm{int(s_rel * 100)}$% speed, $c\approx3$ km/s")
ax[2].legend(fontsize=8)
fig.tight_layout()
fig.savefig(FIG / "anderson_localisation.png", dpi=150, bbox_inches="tight")
print("\nall checks passed; figure saved to figures/anderson_localisation.png")
