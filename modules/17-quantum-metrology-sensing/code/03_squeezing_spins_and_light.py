# %% [markdown]
# # Module 17, script 03: squeezing of spins and of light
#
# One-axis twisting of N spins with QuTiP, checked against the closed forms of
# Kitagawa and Ueda; then the quantum noise of an interferometer with a movable
# mirror, with frequency-independent and frequency-dependent squeezed light.

# %%
"""Spin squeezing by one-axis twisting, and squeezed light in a displacement measurement.

What it computes
----------------
1. The state exp(-i (mu/2) J_z^2)|CSS along x> for N spin-1/2 particles (README
   eq. 4.2, mu = 2 chi t) with QuTiP. The mean spin and the smallest and largest
   variances perpendicular to it are compared with the exact expressions (4.4), and
   the squeezing parameter xi^2 (eq. 4.1) with the short-time shearing formula (4.3).
2. The best squeezing against N from (4.4), up to N = 10^6. The exponent must be
   close to -2/3 and the prefactor must approach 3^(2/3)/2.
3. The quantum Fisher information F_Q = 4 * (largest eigenvalue of the covariance
   matrix of J) of the twisted state. It must satisfy F_Q >= N/xi^2, and equal N^2
   at mu = pi for even N, where the state is a GHZ state.
4. The Husimi Q function of the twisted state on the sphere.
5. Displacement noise of a free mirror read out with light (eqs. 4.6 to 4.8):
   S_x/S_SQL = (1/2)[V_2/K + V_1 K], K = (Omega_SQL/Omega)^2, with V_1, V_2 the
   variances of the amplitude and phase quadratures relative to vacuum. Checks:
   the imprecision and back-action densities of eq. (4.6), evaluated in SI units
   for a 1 g mirror and 1 W of 1064 nm light, have the product hbar^2, their sum
   never goes below 2 hbar/(m Omega^2) and touches it at Omega_SQL = sqrt(8kP/mc);
   frequency-independent squeezing moves the noise curve but still only touches the
   limit; for a squeezed vacuum of arbitrary squeeze angle the variance of the
   noise quadrature X_2 - K X_1 is computed from the covariance matrix and
   minimised numerically over the angle, which must give the angle arctan K and
   exp(-2r) times the coherent-light noise; optical loss 1 - eta replaces V by
   eta V + 1 - eta (eq. 3.6).
6. The rotation of the squeezed quadrature on reflection from a detuned cavity,
   theta = [alpha(+Omega) + alpha(-Omega)]/2, against arctan K for a cavity with
   detuning = half-linewidth = Omega_SQL/sqrt(2) (eq. 4.9).
7. The standard-quantum-limit strain of a 4 km interferometer with 40 kg mirrors.

Units: collective spin operators dimensionless; SI elsewhere.

What to expect
--------------
All assertions pass. figures/squeezing.png has six panels.
"""
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import qutip as qt
from scipy import constants as C
from scipy.optimize import minimize_scalar

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)

# %% [markdown]
# ## 1. One-axis twisting with QuTiP against the exact formulas


# %%
def ku_formulas(N, mu):
    """Kitagawa-Ueda results for the twisted state, README eq. (4.4).
    Returns (V_minus, V_plus, <J_x>): smallest and largest variance perpendicular to
    the mean spin, and the mean spin length. Dimensionless."""
    J = N / 2
    A = 1 - np.cos(mu) ** (N - 2)
    B = 4 * np.sin(mu / 2) * np.cos(mu / 2) ** (N - 2)
    root = np.sqrt(A**2 + B**2)
    v_minus = (J / 2) * (1 + 0.5 * (J - 0.5) * (A - root))
    v_plus = (J / 2) * (1 + 0.5 * (J - 0.5) * (A + root))
    return v_minus, v_plus, J * np.cos(mu / 2) ** (N - 1)


def twisted_state(N, mu):
    """exp(-i (mu/2) J_z^2) applied to the coherent spin state along +x."""
    J = N / 2
    Jz = qt.jmat(J, "z")
    return (-0.5j * mu * Jz * Jz).expm() * qt.spin_coherent(J, np.pi / 2, 0.0)


def covariance(psi, ops):
    """Symmetrised covariance matrix of a list of operators in the state psi."""
    n = len(ops)
    mean = np.array([qt.expect(o, psi) for o in ops])
    cov = np.zeros((n, n))
    for i in range(n):
        for j in range(i, n):
            cov[i, j] = cov[j, i] = 0.5 * qt.expect(ops[i] * ops[j] + ops[j] * ops[i], psi) - mean[i] * mean[j]
    return mean, cov


N = 100  # number of spin-1/2 particles
J = N / 2
Jx, Jy, Jz = qt.jmat(J, "x"), qt.jmat(J, "y"), qt.jmat(J, "z")
mu_grid = np.linspace(0.0, 0.5, 101)  # twisting angle mu = 2 chi t, rad
xi2_num, fq_num = [], []
for mu in mu_grid:
    psi = twisted_state(N, mu)
    mean, cov = covariance(psi, [Jx, Jy, Jz])
    v = np.linalg.eigvalsh(cov[1:, 1:])  # variances in the plane perpendicular to x
    v_m, v_p, mx = ku_formulas(N, mu)
    assert abs(mean[1]) < 1e-9 and abs(mean[2]) < 1e-9  # the mean spin stays along x
    assert np.isclose(mean[0], mx, rtol=1e-8, atol=1e-9)
    assert np.isclose(v[0], v_m, rtol=1e-6, atol=1e-8) and np.isclose(v[1], v_p, rtol=1e-6)
    xi2_num.append(N * v[0] / mean[0] ** 2)  # Wineland parameter, eq. (4.1)
    fq_num.append(4 * np.linalg.eigvalsh(cov)[-1])  # QFI maximised over rotation axes
xi2_num, fq_num = np.array(xi2_num), np.array(fq_num)
i_best = xi2_num.argmin()
print(f"1. One-axis twisting, N = {N}: QuTiP agrees with eq. (4.4) at all {len(mu_grid)} twist angles")
print(f"   best squeezing xi^2 = {xi2_num[i_best]:.5f} = {-10*np.log10(xi2_num[i_best]):.2f} dB at mu = {mu_grid[i_best]:.3f}")
assert np.all(fq_num >= N / xi2_num * (1 - 1e-9))  # F_Q >= N/xi^2

kappa = N * mu_grid / 2  # shear parameter
xi2_shear = 1 + kappa**2 / 2 - kappa * np.sqrt(1 + kappa**2 / 4)  # eq. (4.3)
early = mu_grid <= 0.04
print(f"   shearing formula (4.3) against exact for mu <= 0.04: max relative error"
      f" {np.max(np.abs(xi2_shear[early]/xi2_num[early] - 1)):.3f}")
assert np.max(np.abs(xi2_shear[early] / xi2_num[early] - 1)) < 0.08

# %% [markdown]
# ## 2. Scaling of the best squeezing with N

# %%
N_list = np.array([10, 30, 100, 300, 1000, 3000, 10_000, 100_000, 1_000_000])
xi2_best, mu_best = [], []
for n in N_list:
    f = lambda mu: n * ku_formulas(n, mu)[0] / ku_formulas(n, mu)[2] ** 2
    r = minimize_scalar(f, bounds=(1e-7, 4 * n ** (-2 / 3)), method="bounded", options={"xatol": 1e-13})
    xi2_best.append(r.fun)
    mu_best.append(r.x)
xi2_best, mu_best = np.array(xi2_best), np.array(mu_best)
slope = np.polyfit(np.log(N_list[4:]), np.log(xi2_best[4:]), 1)[0]
print("2. Best one-axis-twisting squeezing against N")
for n, x, m_ in zip(N_list, xi2_best, mu_best):
    print(f"   N = {n:>8d}: xi^2 = {x:.3e} ({-10*np.log10(x):5.1f} dB), xi^2 N^(2/3) = {x*n**(2/3):.3f},"
          f" mu N^(2/3) = {m_*n**(2/3):.3f}")
print(f"   fitted exponent for N >= 1000: {slope:.3f} (asymptotically -2/3);"
      f" 3^(2/3)/2 = {3**(2/3)/2:.4f}, 2*3^(1/6) = {2*3**(1/6):.4f}")
assert -0.71 < slope < -0.66
assert abs(xi2_best[-1] * N_list[-1] ** (2 / 3) / (3 ** (2 / 3) / 2) - 1) < 0.02
i100 = list(N_list).index(100)
assert abs(xi2_best[i100] - xi2_num[i_best]) < 2e-3  # grid minimum of section 1 agrees

# %% [markdown]
# ## 3. Quantum Fisher information over a full twisting period

# %%
N_q = 20  # even N, so that mu = pi gives a GHZ state
Jq = [qt.jmat(N_q / 2, a) for a in "xyz"]
mu_long = np.linspace(0, np.pi, 315)
fq_long = np.array([4 * np.linalg.eigvalsh(covariance(twisted_state(N_q, mu), Jq)[1])[-1] for mu in mu_long])
print(f"3. Quantum Fisher information, N = {N_q}: F_Q(0)/N = {fq_long[0]/N_q:.4f},"
      f" plateau F_Q/N^2 = {np.median(fq_long[100:250])/N_q**2:.4f} (N(N+1)/2N^2 = {(N_q+1)/(2*N_q):.4f}),"
      f" F_Q(pi)/N^2 = {fq_long[-1]/N_q**2:.6f}")
assert np.isclose(fq_long[0], N_q, rtol=1e-8)
assert np.isclose(fq_long[-1], N_q**2, rtol=1e-8)
assert np.isclose(np.median(fq_long[100:250]), N_q * (N_q + 1) / 2, rtol=1e-3)

# %% [markdown]
# ## 4. Husimi Q function on the sphere

# %%
theta = np.linspace(0, np.pi, 121)  # polar angle, rad
phi = np.linspace(-np.pi, np.pi, 241)  # azimuth, rad
q_maps = {}
for label, mu in (("coherent", 0.0), ("best squeezing", mu_grid[i_best]), ("oversqueezed", 4 * mu_grid[i_best])):
    Q, THETA, PHI = qt.spin_q_function(twisted_state(N, mu), theta, phi)
    Q = np.real(Q)
    q_maps[label] = Q if Q.shape == (len(theta), len(phi)) else Q.T  # rows: theta, columns: phi
# the coherent state along +x has its maximum at theta = pi/2, phi = 0
i_t, i_p = np.unravel_index(q_maps["coherent"].argmax(), q_maps["coherent"].shape)
assert abs(theta[i_t] - np.pi / 2) < 0.03 and abs(phi[i_p]) < 0.03

# %% [markdown]
# ## 5. Quantum noise of a displacement measurement, with squeezed light


# %%
def noise_ratio(K, V1=1.0, V2=1.0):
    """S_x / S_SQL for a free mass, eq. (4.8): shot noise V2/(2K) plus radiation-pressure
    noise V1 K/2. V1, V2: variances of the amplitude and phase quadratures of the light
    entering the dark port, in units of the vacuum variance."""
    return 0.5 * (V2 / K + V1 * K)


def with_loss(V, eta):
    """Variance after a fraction 1 - eta of the light is replaced by vacuum, eq. (3.6)."""
    return eta * V + 1 - eta


def noise_ratio_angle(K, r, theta, eta=1.0):
    """S_x / S_SQL when the vacuum entering the dark port is squeezed by r (dimensionless)
    with its squeezed quadrature at angle theta (rad) from the phase quadrature X_2, and a
    fraction 1 - eta of it is then replaced by vacuum. The measured signal carries the noise
    X_2 - K X_1 (Section 4.3), whose variance is n^T Sigma n with n = (-K, 1) and Sigma the
    covariance matrix of (X_1, X_2) in vacuum units; S_x/S_SQL is that variance over 2K."""
    u = np.array([-np.sin(theta), np.cos(theta)])  # squeezed direction in the (X_1, X_2) plane
    v = np.array([np.cos(theta), np.sin(theta)])  # anti-squeezed direction
    Sigma = (eta * np.exp(-2 * r) + 1 - eta) * np.outer(u, u) + (eta * np.exp(2 * r) + 1 - eta) * np.outer(v, v)
    n_vec = np.array([-K, 1.0])
    return float(n_vec @ Sigma @ n_vec) / (2 * K)


# Eq. (4.6) to (4.8) in SI units for a single reflection from a free mirror.
lam_L = 1064e-9  # laser wavelength, m
k_L = 2 * np.pi / lam_L  # wavenumber, rad/m
P_L = 1.0  # optical power on the mirror, W
m_small = 1e-3  # mirror mass, kg
R_ph = P_L / (C.hbar * C.c * k_L)  # photon flux, 1/s
S_imp = 1 / (8 * k_L**2 * R_ph)  # imprecision noise, m^2/Hz (one-sided)
S_ba = 8 * C.hbar**2 * k_L**2 * R_ph  # back-action force noise, N^2/Hz (one-sided)
assert np.isclose(S_imp, C.hbar * C.c * lam_L / (16 * np.pi * P_L), rtol=1e-12)
assert np.isclose(S_ba, 16 * np.pi * C.hbar * P_L / (C.c * lam_L), rtol=1e-12)
assert np.isclose(S_imp * S_ba, C.hbar**2, rtol=1e-12)  # eq. (4.6)
Om_SQL_small = np.sqrt(8 * k_L * P_L / (m_small * C.c))  # rad/s, eq. (4.8)
Om_test = Om_SQL_small * np.logspace(-1, 1, 401)  # rad/s; the grid contains Om_SQL exactly
S_total = S_imp + S_ba / (m_small**2 * Om_test**4)  # displacement noise, m^2/Hz
S_sql = 2 * C.hbar / (m_small * Om_test**2)  # eq. (4.7), m^2/Hz
assert np.all(S_total >= S_sql * (1 - 1e-12))
assert np.isclose((S_total / S_sql).min(), 1.0, rtol=1e-10) and np.isclose(Om_test[(S_total / S_sql).argmin()], Om_SQL_small)
assert np.allclose(S_total / S_sql, noise_ratio((Om_SQL_small / Om_test) ** 2), rtol=1e-10)  # eq. (4.8)

f_SQL = 40.0  # frequency at which shot noise equals radiation-pressure noise, Hz (illustrative)
f = np.logspace(0.7, 3.3, 600)  # signal frequency, Hz
K = (f_SQL / f) ** 2  # ratio of radiation-pressure to shot noise for coherent light
r = 0.5 * np.log(10) * 10 / 10  # squeeze parameter for 10 dB: exp(-2r) = 0.1

vac = noise_ratio(K)
phase_sq = noise_ratio(K, V1=np.exp(2 * r), V2=np.exp(-2 * r))  # frequency-independent phase squeezing
fd_sq = noise_ratio(K) * np.exp(-2 * r)  # squeezing at angle arctan K at every frequency
eta = 0.80  # total optical efficiency (1 - loss)
fd_sq_loss = noise_ratio(K) * with_loss(np.exp(-2 * r), eta)

print("5. Displacement noise relative to the standard quantum limit")
print(f"   1 g mirror, 1 W at 1064 nm: sqrt(S_imp) = {np.sqrt(S_imp):.2e} m/rtHz, sqrt(S_ba) = {np.sqrt(S_ba):.2e} N/rtHz,"
      f" product/hbar = {np.sqrt(S_imp*S_ba)/C.hbar:.6f}; Omega_SQL/2pi = {Om_SQL_small/(2*np.pi):.2f} Hz")
# The squeeze angle that minimises the noise, found numerically from the covariance matrix.
th_grid = np.linspace(-np.pi / 2, np.pi / 2, 18001)  # candidate squeeze angles, rad
worst_angle, worst_level = 0.0, 0.0
for K_test in (0.05, 0.3, 1.0, 4.0, 25.0):  # ratio of back-action to imprecision amplitude
    vals = np.array([noise_ratio_angle(K_test, r, th) for th in th_grid])
    th_opt = th_grid[vals.argmin()]
    worst_angle = max(worst_angle, abs(th_opt - np.arctan(K_test)))
    worst_level = max(worst_level, abs(vals.min() / (noise_ratio(K_test) * np.exp(-2 * r)) - 1))
    assert abs(th_opt - np.arctan(K_test)) < 2e-4  # the optimum is the angle arctan K
    assert np.isclose(vals.min(), noise_ratio(K_test) * np.exp(-2 * r), rtol=1e-6)  # full squeezing factor
    # theta = 0 is fixed phase squeezing, case 2 of Section 4.3
    assert np.isclose(noise_ratio_angle(K_test, r, 0.0), noise_ratio(K_test, V1=np.exp(2 * r), V2=np.exp(-2 * r)))
    # with loss, squeezing at arctan K leaves eta e^(-2r) + 1 - eta of the coherent-light noise
    assert np.isclose(noise_ratio_angle(K_test, r, np.arctan(K_test), eta), noise_ratio(K_test) * with_loss(np.exp(-2 * r), eta))
print(f"   best squeeze angle from the covariance matrix: within {worst_angle:.1e} rad of arctan K;"
      f" noise within {worst_level:.1e} of e^(-2r) times the coherent value")
print(f"   coherent light: minimum S/S_SQL = {vac.min():.4f} at f = {f[vac.argmin()]:.1f} Hz")
print(f"   10 dB phase squeezing, fixed angle: minimum {phase_sq.min():.4f} at f = {f[phase_sq.argmin()]:.1f} Hz"
      f" (f_SQL e^r = {f_SQL*np.exp(r):.1f} Hz); at 1 kHz {10*np.log10(phase_sq[np.searchsorted(f, 1000)]/vac[np.searchsorted(f, 1000)]):.2f} dB;"
      f" at 10 Hz {10*np.log10(phase_sq[np.searchsorted(f, 10)]/vac[np.searchsorted(f, 10)]):+.2f} dB")
print(f"   frequency-dependent 10 dB squeezing: S/S_SQL at f_SQL = {np.interp(f_SQL, f, fd_sq):.4f};"
      f" with 20% loss: {np.interp(f_SQL, f, fd_sq_loss):.4f} = {10*np.log10(with_loss(np.exp(-2*r), eta)):.2f} dB")
assert abs(vac.min() - 1) < 1e-4 and abs(phase_sq.min() - 1) < 1e-3
assert np.all(vac >= 1 - 1e-12) and np.all(phase_sq >= 1 - 1e-12)
assert np.isclose(np.interp(f_SQL, f, fd_sq), np.exp(-2 * r), rtol=1e-3)
assert np.isclose(with_loss(np.exp(-2 * r), eta), 0.28, atol=1e-12)
# however strong the squeezing, loss 1 - eta leaves a variance of at least 1 - eta
assert np.isclose(with_loss(0.0, eta), 1 - eta)
for dB_in in (6, 10, 15, 20):
    out = with_loss(10 ** (-dB_in / 10), 0.75)
    print(f"   {dB_in:2d} dB injected, 25% loss -> {-10*np.log10(out):.2f} dB observed")
print(f"   observed 5.8 dB needs loss below {10**(-0.58):.3f}; observed 3 dB needs loss below {10**(-0.3):.3f}")

# %% [markdown]
# ## 6. Filter cavity: rotation of the squeezed quadrature

# %%
Om = 2 * np.pi * f  # signal angular frequency, rad/s
Om_SQL = 2 * np.pi * f_SQL
gam_fc = Om_SQL / np.sqrt(2)  # filter-cavity half-linewidth, rad/s
det_fc = gam_fc  # detuning of the carrier from the filter-cavity resonance, rad/s


def refl_phase(delta, gam):
    """Phase (rad) of the amplitude reflection coefficient (gam + i delta)/(gam - i delta)
    of a lossless one-port cavity, at detuning delta from resonance."""
    return 2 * np.arctan2(delta, gam)


theta_fc = 0.5 * (refl_phase(det_fc + Om, gam_fc) + refl_phase(det_fc - Om, gam_fc))  # quadrature rotation, rad
theta_needed = np.arctan(K)
print("6. Filter cavity with detuning = half-linewidth = Omega_SQL/sqrt(2)")
print(f"   max |rotation - arctan K| = {np.max(np.abs(theta_fc - theta_needed)):.2e} rad;"
      f" half-linewidth = {gam_fc/(2*np.pi):.1f} Hz")
assert np.allclose(theta_fc, theta_needed, atol=1e-10)
L_fc = 300.0  # filter-cavity length, m
fsr = C.c / (2 * L_fc)  # free spectral range, Hz
finesse = fsr / (2 * gam_fc / (2 * np.pi))  # free spectral range over full linewidth
print(f"   a {L_fc:.0f} m cavity has free spectral range {fsr/1e3:.1f} kHz; full linewidth {2*gam_fc/(2*np.pi):.1f} Hz"
      f" needs finesse {finesse:.0f} and storage time {1/(2*gam_fc)*1e3:.2f} ms")

# %% [markdown]
# ## 7. The standard quantum limit of a 4 km interferometer

# %%
m_mirror = 40.0  # mass of each test mass, kg
L_arm = 3995.0  # arm length, m
print("7. Standard quantum limit, 40 kg mirrors, 4 km arms")
for f0 in (10.0, 40.0, 100.0):
    Om0 = 2 * np.pi * f0
    h_sql = np.sqrt(8 * C.hbar / (m_mirror * Om0**2 * L_arm**2))  # strain, 1/sqrt(Hz), eq. (4.7)
    x_sql = np.sqrt(2 * C.hbar / (m_mirror * Om0**2))  # single free mass, m/sqrt(Hz)
    print(f"   f = {f0:5.0f} Hz: h_SQL = {h_sql:.3e} /rtHz; single 40 kg mass x_SQL = {x_sql:.3e} m/rtHz")
h100 = np.sqrt(8 * C.hbar / (m_mirror * (2 * np.pi * 100) ** 2 * L_arm**2))
assert 1.7e-24 < h100 < 1.9e-24

# %% [markdown]
# ## Figure

# %%
fig, ax = plt.subplots(2, 3, figsize=(15, 8.6))

a = ax[0, 0]
a.semilogy(mu_grid, xi2_num, lw=2.5, color="C0", label="QuTiP")
xi2_ku = np.array([N * ku_formulas(N, m_)[0] / ku_formulas(N, m_)[2] ** 2 for m_ in mu_grid])
a.semilogy(mu_grid, xi2_ku, "k--", lw=1, label="eq. (4.4)")
a.semilogy(mu_grid[1:40], xi2_shear[1:40], "C3:", lw=1.5, label="shearing, eq. (4.3)")
a.axhline(1.0, color="gray", lw=0.6)
a.set_ylim(0.03, 30)
a.set_xlabel(r"twist $\mu=2\chi t$ (rad)")
a.set_ylabel(r"squeezing parameter $\xi^2$")
a.set_title(f"(a) One-axis twisting, N = {N}")
a.legend(fontsize=8)

a = ax[0, 1]
a.loglog(N_list, xi2_best, "o-", label="best $\\xi^2$ from eq. (4.4)")
a.loglog(N_list, 3 ** (2 / 3) / 2 * N_list ** (-2 / 3), "k--", lw=1, label=r"$(3^{2/3}/2)N^{-2/3}$")
a.loglog(N_list, 1 / N_list.astype(float), "k:", lw=1, label=r"Heisenberg limit $1/N$")
a.set_xlabel("number of atoms $N$")
a.set_ylabel(r"$\xi^2_{\min}$")
a.set_title("(b) Scaling of the best squeezing")
a.legend(fontsize=8)

a = ax[0, 2]
a.plot(mu_long / np.pi, fq_long / N_q**2)
a.axhline(1 / N_q, color="gray", lw=0.6)
a.axhline((N_q + 1) / (2 * N_q), color="gray", lw=0.6, ls="--")
a.set_xlabel(r"twist $\mu/\pi$")
a.set_ylabel(r"$F_Q/N^2$")
a.set_title(f"(c) Quantum Fisher information, N = {N_q}")

a = ax[1, 0]
im = a.pcolormesh(np.degrees(phi), np.degrees(theta), q_maps["best squeezing"], shading="auto", cmap="viridis")
a.contour(np.degrees(phi), np.degrees(theta), q_maps["coherent"], levels=[0.5 * q_maps["coherent"].max()], colors="w", linewidths=1)
a.contour(np.degrees(phi), np.degrees(theta), q_maps["oversqueezed"], levels=[0.5 * q_maps["oversqueezed"].max()],
          colors="C1", linewidths=1)
a.set_xlim(-90, 90)
a.set_ylim(140, 40)
a.set_xlabel("azimuth (deg)")
a.set_ylabel("polar angle (deg)")
a.set_title("(d) Q function at best squeezing; white: coherent,\norange: four times the best twist (half-maximum contours)", fontsize=10)

a = ax[1, 1]
a.loglog(f, np.sqrt(vac), "k-", label="coherent light")
a.loglog(f, np.sqrt(phase_sq), "C0-", label="10 dB phase squeezing, fixed angle")
a.loglog(f, np.sqrt(fd_sq), "C3-", label="10 dB, frequency-dependent angle")
a.loglog(f, np.sqrt(fd_sq_loss), "C3--", label="same with 20% loss")
a.axhline(1.0, color="gray", lw=0.8)
a.text(5.2, 0.8, "standard quantum limit", fontsize=8, color="gray")
a.set_xlabel("frequency (Hz)")
a.set_ylabel(r"$\sqrt{S_x/S_x^{\rm SQL}}$")
a.set_ylim(0.2, 30)
a.set_title(f"(e) Quantum noise of a free-mass readout, $f_{{SQL}}$ = {f_SQL:.0f} Hz")
a.legend(fontsize=8)

a = ax[1, 2]
a.semilogx(f, np.degrees(theta_needed), lw=2.5, color="C1", label=r"needed: $\arctan K$")
a.semilogx(f, np.degrees(theta_fc), "k--", lw=1, label="detuned filter cavity")
a.set_xlabel("frequency (Hz)")
a.set_ylabel("rotation of the squeezed quadrature (deg)")
a.set_title("(f) Frequency-dependent squeeze angle")
a.legend(fontsize=8)

fig.tight_layout()
fig.savefig(FIG / "squeezing.png", dpi=150, bbox_inches="tight")
print("figure saved:", FIG / "squeezing.png")
