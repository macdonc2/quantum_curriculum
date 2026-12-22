# %% [markdown]
# # Split-step Fourier propagation: one solver for Schrodinger and for the paraxial wave equation
#
# Module 01, script 2. The same twelve lines of code propagate an electron wave
# packet in time and an acoustic beam in range, because the two equations are
# the same equation (README section 5).

# %%
"""
Split-step Fourier solver for

    i du/ds = -(kappa/2) d^2u/dx^2 + W(x) u                       (README eq. 5.4)

which is
  * the Schrodinger equation, README eq. (3.3), with s = t, kappa = hbar/m,
    W = V/hbar;
  * the narrow-angle parabolic (paraxial) wave equation, README eq. (5.3), with
    s = z (range or depth), kappa = 1/k0, W = k0 (1 - n^2)/2.

One Strang step of length ds is                               (README eq. 5.6)

    u <- exp(-i W ds/2) . IFFT[ exp(-i kappa k^2 ds/2) . FFT[ exp(-i W ds/2) u ] ]

Self-checks (all asserted)
--------------------------
A. Free electron Gaussian packet against the exact solution, README eq. (9.3):
   full complex wavefunction, width sigma(t) of eq. (9.4), norm, the constant
   momentum width hbar/(2 sigma0) with the growing product sigma_x sigma_p,
   and reversibility (conjugating the wavefunction makes the packet re-contract).
B. Electron in a uniform electric field: Ehrenfest's theorem, eq. (10.3), is
   exact, the width evolves as if the particle were free, and the density is
   independent of the step size (for a linear potential the splitting error is
   a pure phase).
C. Electron in a parabolic well: centroid follows the classical orbit, the
   width breathes as predicted, the splitting error is second order in ds, and
   the norm is conserved to round-off even with a coarse step.
D. Acoustic Gaussian beam at 100 Hz in water: the same function reproduces the
   Rayleigh-range spreading w(z) = w0 sqrt(1 + (z/zR)^2), and comparison with
   the exact one-way (phase-shift) propagator shows where the paraxial
   approximation fails.

Runs in a few seconds.
"""
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import constants as C

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)

hbar = C.hbar  # reduced Planck constant, J s
m_e = C.m_e  # electron mass, kg
eV = C.e  # 1 eV in J (also the elementary charge in C)


# %% [markdown]
# ## The solver and the exact Gaussian

# %%
def split_step(u0, x, W, kappa, ds, nsteps, store_every=0):
    """Propagate u0(x) through nsteps Strang steps of length ds.

    u0     complex array, field at s = 0 (units m^-1/2 for a 1-D wavefunction)
    x      uniform periodic grid, m
    W      real array, V/hbar (rad/s) or k0 (1 - n^2)/2 (rad/m)
    kappa  hbar/m (m^2/s) or 1/k0 (m)
    ds     step in s (s or m)
    Returns the final field, and a list of stored snapshots if store_every > 0.
    """
    dx = x[1] - x[0]
    k = 2 * np.pi * np.fft.fftfreq(x.size, d=dx)  # transverse wavenumber, rad/m
    half_W = np.exp(-0.5j * W * ds)  # half step of the "thin lens" / potential term
    kinetic = np.exp(-0.5j * kappa * k**2 * ds)  # full step of the diffraction / kinetic term
    u = u0.astype(complex)
    snaps = [u.copy()] if store_every else []
    for n in range(1, nsteps + 1):
        u = half_W * np.fft.ifft(kinetic * np.fft.fft(half_W * u))
        if store_every and n % store_every == 0:
            snaps.append(u.copy())
    return (u, snaps) if store_every else u


def gaussian_packet(x, s, x0, k0, sigma0, kappa):
    """Exact free solution, README eq. (9.3), written for general kappa.

    x0 initial centre (m), k0 carrier wavenumber p0/hbar (rad/m),
    sigma0 initial rms width of |u|^2 (m).
    """
    tau = kappa * s / (2 * sigma0**2)  # s in units of the spreading scale 2 sigma0^2/kappa
    xc = x0 + kappa * k0 * s  # centre moves at the group velocity kappa*k0
    return (
        (2 * np.pi * sigma0**2) ** -0.25
        / np.sqrt(1 + 1j * tau)
        * np.exp(-((x - xc) ** 2) / (4 * sigma0**2 * (1 + 1j * tau)) + 1j * k0 * (x - x0) - 0.5j * kappa * k0**2 * s)
    )


def moments(u, x):
    """Norm, mean position and rms width of |u|^2 on the grid."""
    dx = x[1] - x[0]
    rho = np.abs(u) ** 2
    norm = rho.sum() * dx
    mean = (x * rho).sum() * dx / norm
    sig = np.sqrt((((x - mean) ** 2) * rho).sum() * dx / norm)
    return norm, mean, sig


def mean_k(u, x):
    """Mean wavenumber <k> = <p>/hbar (rad/m) from the Fourier transform of u."""
    k = 2 * np.pi * np.fft.fftfreq(x.size, d=x[1] - x[0])
    uk2 = np.abs(np.fft.fft(u)) ** 2
    return (k * uk2).sum() / uk2.sum()


def sigma_k(u, x):
    """Rms spread of wavenumber, sigma_p/hbar (rad/m), from the Fourier transform of u."""
    k = 2 * np.pi * np.fft.fftfreq(x.size, d=x[1] - x[0])
    uk2 = np.abs(np.fft.fft(u)) ** 2
    kbar = (k * uk2).sum() / uk2.sum()
    return np.sqrt((((k - kbar) ** 2) * uk2).sum() / uk2.sum())


# %% [markdown]
# ## A. Free electron packet against the exact solution

# %%
kappa_e = hbar / m_e  # kappa of eq. (5.4) for an electron, m^2/s
sigma0 = 2e-9  # initial rms width, m
E_kin = 0.1 * eV  # mean kinetic energy, J
k0 = np.sqrt(2 * m_e * E_kin) / hbar  # carrier wavenumber, rad/m
v0 = kappa_e * k0  # group velocity, m/s
t_s = 2 * m_e * sigma0**2 / hbar  # spreading time, README eq. (9.5), s
x0 = -100e-9  # initial centre, m

N = 8192  # grid points
Lbox = 800e-9  # periodic box length, m
x = (np.arange(N) - N // 2) * (Lbox / N)  # grid, m
W_free = np.zeros(N)  # V/hbar for a free particle, rad/s

nsteps = 300  # number of time steps
t_end = 3 * t_s  # final time, s
dt = t_end / nsteps  # time step, s
psi0 = gaussian_packet(x, 0.0, x0, k0, sigma0, kappa_e)
psiT, snaps = split_step(psi0, x, W_free, kappa_e, dt, nsteps, store_every=1)
times = np.arange(nsteps + 1) * dt  # snapshot times, s

exact = gaussian_packet(x, t_end, x0, k0, sigma0, kappa_e)
err_A = np.max(np.abs(psiT - exact)) / np.max(np.abs(exact))
sig_num = np.array([moments(s_, x)[2] for s_ in snaps])
sig_an = sigma0 * np.sqrt(1 + (times / t_s) ** 2)
norm_T = moments(psiT, x)[0]
# momentum width never changes (eq. 7.2); the product sigma_x sigma_p grows as sqrt(1 + (t/t_s)^2)
sig_p0 = hbar * sigma_k(psi0, x)  # kg m/s
sig_pT = hbar * sigma_k(psiT, x)  # kg m/s
# reversibility (README section 9, point 5): conjugate, propagate for the same time, recover sigma0
psi_back = split_step(np.conj(psiT), x, W_free, kappa_e, dt, nsteps)
err_back = np.max(np.abs(np.conj(psi_back) - psi0)) / np.max(np.abs(psi0))

print("--- A. free electron Gaussian packet ---")
print(f"de Broglie wavelength {2 * np.pi / k0 * 1e9:.3f} nm, group velocity {v0:.4e} m/s, phase velocity {v0 / 2:.4e} m/s")
print(f"spreading time t_s = 2 m sigma0^2 / hbar = {t_s * 1e15:.2f} fs")
print(f"max |psi_num - psi_exact| / max|psi|  at t = 3 t_s : {err_A:.2e}")
print(f"sigma(3 t_s): numeric {sig_num[-1] * 1e9:.6f} nm, analytic {sig_an[-1] * 1e9:.6f} nm (= sqrt(10) sigma0)")
print(f"norm at t_end: {norm_T:.14f}")
assert err_A < 1e-9, "free propagation by one Fourier multiplier is exact"
assert np.max(np.abs(sig_num / sig_an - 1)) < 1e-9
print(f"sigma_p: initial {sig_p0:.6e}, final {sig_pT:.6e}, hbar/(2 sigma0) = {hbar / (2 * sigma0):.6e} kg m/s")
print(f"sigma_x sigma_p / (hbar/2) at 3 t_s: {sig_num[-1] * sig_pT / (hbar / 2):.6f}  (sqrt(10) = {np.sqrt(10):.6f})")
print(f"time reversal by conjugation: max |psi_back^* - psi_0| / max|psi_0| = {err_back:.2e}")
assert abs(norm_T - 1) < 1e-12
assert abs(sig_p0 / (hbar / (2 * sigma0)) - 1) < 1e-9 and abs(sig_pT / sig_p0 - 1) < 1e-9
assert abs(sig_num[-1] * sig_pT / (hbar / 2) - np.sqrt(10)) < 1e-8
assert err_back < 1e-9, "free evolution is reversible: the conjugated packet re-contracts"
assert abs(v0 / 1.8755e5 - 1) < 1e-4 and abs(t_s / 69.10e-15 - 1) < 1e-3  # numbers quoted in the README lab section

# %% [markdown]
# ## B. Uniform force: Ehrenfest's theorem is exact, and the width does not notice

# %%
E_field = 1.0e7  # electric field along +x, V/m
F = -eV * E_field  # force on the electron, N
V_lin = -F * x  # potential energy, J  (V = +e E x)
psiB, snapsB = split_step(psi0, x, V_lin / hbar, kappa_e, dt, nsteps, store_every=1)
mean_num = np.array([moments(s_, x)[1] for s_ in snapsB])
sigB_num = np.array([moments(s_, x)[2] for s_ in snapsB])
mean_cl = x0 + v0 * times + 0.5 * F / m_e * times**2  # classical trajectory, m
p_num = hbar * mean_k(psiB, x)  # <p> at t_end, kg m/s
p_cl = hbar * k0 + F * t_end  # classical momentum at t_end, kg m/s
# For a potential linear in x the Strang splitting error is a position-independent phase
# (README section 5.3): |psi|^2 from 10 coarse steps must equal |psi|^2 from 300 fine ones.
psiB_coarse = split_step(psi0, x, V_lin / hbar, kappa_e, t_end / 10, 10)
dens_diff = np.max(np.abs(np.abs(psiB_coarse) ** 2 - np.abs(psiB) ** 2)) / np.max(np.abs(psiB) ** 2)

print("\n--- B. electron in a uniform field of 10 V/um ---")
print(f"<x>(t_end): numeric {mean_num[-1] * 1e9:.6f} nm, classical {mean_cl[-1] * 1e9:.6f} nm")
print(f"<p>(t_end): numeric {p_num:.6e}, classical {p_cl:.6e} kg m/s")
print(f"max |sigma_field(t) - sigma_free(t)| / sigma0 = {np.max(np.abs(sigB_num - sig_an)) / sigma0:.2e}")
assert np.max(np.abs(mean_num - mean_cl)) < 1e-6 * sigma0
assert abs(p_num / p_cl - 1) < 1e-8
print(f"density from 10 steps vs 300 steps: max relative difference {dens_diff:.2e}")
assert np.max(np.abs(sigB_num - sig_an)) < 1e-6 * sigma0
assert dens_diff < 1e-8, "linear potential: splitting error is a pure phase"

# %% [markdown]
# ## C. Parabolic well: classical centroid, breathing width, second-order convergence

# %%
hw = 10e-3 * eV  # level spacing hbar*omega of the well, J (10 meV)
omega = hw / hbar  # angular frequency of the well, rad/s
Nc, Lc = 2048, 240e-9  # grid points; periodic box length, m
xc = (np.arange(Nc) - Nc // 2) * (Lc / Nc)  # grid, m
W_ho = 0.5 * m_e * omega**2 * xc**2 / hbar  # V/hbar, rad/s
xc0 = 30e-9  # initial displacement, m
psiC0 = gaussian_packet(xc, 0.0, xc0, 0.0, sigma0, kappa_e)  # packet at rest, m^-1/2
T_half = np.pi / omega  # half a classical period, s

ref = split_step(psiC0, xc, W_ho, kappa_e, T_half / 12800, 12800)
errs, steps = [], [50, 100, 200, 400, 800]
for n_ in steps:
    out = split_step(psiC0, xc, W_ho, kappa_e, T_half / n_, n_)
    errs.append(np.sqrt(np.sum(np.abs(out - ref) ** 2) * (Lc / Nc)))  # L2 error
orders = np.log2(np.array(errs[:-1]) / np.array(errs[1:]))  # observed convergence order
norm_coarse = moments(split_step(psiC0, xc, W_ho, kappa_e, T_half / 50, 50), xc)[0]  # norm after 50 coarse steps

# Quarter period: width should be hbar / (2 m omega sigma0), centroid at 0.
quarter = split_step(psiC0, xc, W_ho, kappa_e, T_half / 1600, 800)
_, mean_q, sig_q = moments(quarter, xc)
sig_q_an = hbar / (2 * m_e * omega * sigma0)
_, mean_h, sig_h = moments(ref, xc)

print("\n--- C. electron in a 10 meV parabolic well ---")
print("steps per half period:", steps)
print("L2 error vs reference:", " ".join(f"{e_:.2e}" for e_ in errs))
print("observed order:       ", " ".join(f"{o:.3f}" for o in orders))
print(f"quarter period: <x> = {mean_q * 1e9:+.2e} nm (classical 0), sigma = {sig_q * 1e9:.5f} nm "
      f"(analytic {sig_q_an * 1e9:.5f} nm)")
print(f"half period:    <x> = {mean_h * 1e9:.5f} nm (classical {-xc0 * 1e9:.5f}), sigma = {sig_h * 1e9:.5f} nm")
print(f"norm after 50 coarse steps: {norm_coarse:.14f}")
assert np.all(np.abs(orders - 2) < 0.1), "Strang splitting is second order"
assert abs(norm_coarse - 1) < 1e-12, "every factor has unit modulus: norm conserved for any step"
assert abs(mean_q) < 1e-4 * xc0 and abs(sig_q / sig_q_an - 1) < 1e-4
assert abs(mean_h + xc0) < 1e-4 * xc0 and abs(sig_h / sigma0 - 1) < 1e-4

# %% [markdown]
# ## D. The same function propagates an acoustic beam (paraxial equation)

# %%
c0 = 1500.0  # sound speed in water, m/s
f = 100.0  # frequency, Hz
kw = 2 * np.pi * f / c0  # reference wavenumber k0, rad/m
lam_ac = c0 / f  # acoustic wavelength, m


def beam_run(w0, nz=300, n_rayleigh=3.0):
    """Propagate a Gaussian beam of waist radius w0 (1/e^2 intensity radius, m)."""
    s0 = w0 / 2  # rms width of |u|^2, m
    zR = kw * w0**2 / 2  # Rayleigh range, m
    Nb = 8192  # transverse grid points
    Lb = 120 * max(w0, lam_ac)  # transverse aperture, m
    xb = (np.arange(Nb) - Nb // 2) * (Lb / Nb)  # transverse grid, m
    u0 = gaussian_packet(xb, 0.0, 0.0, 0.0, s0, 1 / kw)  # beam at its waist (normalised, m^-1/2)
    z_end = n_rayleigh * zR  # final range, m
    uz, snaps_b = split_step(u0, xb, np.zeros(Nb), 1 / kw, z_end / nz, nz, store_every=1)
    # Exact one-way propagator of the Helmholtz equation (phase-shift migration operator)
    kx = 2 * np.pi * np.fft.fftfreq(Nb, d=Lb / Nb)  # transverse wavenumber, rad/m
    kz = np.sqrt((kw**2 - kx**2).astype(complex))  # imaginary for evanescent components
    u_exact = np.fft.ifft(np.exp(1j * (kz - kw) * z_end) * np.fft.fft(u0))
    return xb, np.linspace(0, z_end, nz + 1), snaps_b, uz, u_exact, zR


xb, zb, snaps_b, uz, u_ex, zR = beam_run(100.0)
w_num = 2 * np.array([moments(s_, xb)[2] for s_ in snaps_b])
w_an = 100.0 * np.sqrt(1 + (zb / zR) ** 2)
err_wide = np.max(np.abs(uz - u_ex)) / np.max(np.abs(u_ex))

N_RAY_NARROW = 20.0  # propagate the narrow beam to 20 Rayleigh ranges (28 wavelengths)
xb2, zb2, snaps_b2, uz2, u_ex2, zR2 = beam_run(10.0, n_rayleigh=N_RAY_NARROW)
err_narrow = np.max(np.abs(uz2 - u_ex2)) / np.max(np.abs(u_ex2))
# Gouy phase on axis (README section 9, point 4): arg u(0, z) = -(1/2) arctan(z/zR) in one transverse dimension
gouy_num = np.unwrap(np.angle(np.array([s_[xb.size // 2] for s_ in snaps_b])))
gouy_an = -0.5 * np.arctan(zb / zR)

print("\n--- D. 100 Hz acoustic Gaussian beam in water (paraxial equation) ---")
print(f"k0 = {kw:.4f} rad/m, wavelength {lam_ac:.1f} m")
print(f"w0 = 100 m: Rayleigh range zR = k0 w0^2/2 = {zR:.1f} m; w(3 zR) numeric {w_num[-1]:.4f} m, analytic {w_an[-1]:.4f} m")
print(f"            paraxial vs exact one-way propagator, max relative difference {err_wide:.2e}"
      f"  (divergence half-angle {np.degrees(2 / (kw * 100.0)):.1f} deg)")
print(f"w0 =  10 m: zR = {zR2:.1f} m; at z = {N_RAY_NARROW:.0f} zR paraxial vs exact, max relative difference {err_narrow:.2e}"
      f"  (divergence half-angle {np.degrees(2 / (kw * 10.0)):.1f} deg)")
print(f"w0 = 100 m: on-axis Gouy phase at 3 zR: numeric {gouy_num[-1]:.6f} rad, -(1/2) arctan(3) = {gouy_an[-1]:.6f} rad")
assert np.max(np.abs(w_num / w_an - 1)) < 1e-9
assert np.max(np.abs(gouy_num - gouy_an)) < 1e-9
assert err_wide < 0.01, "narrow-angle beam: paraxial equation is accurate"
assert err_narrow > 0.1, "wide-angle beam: paraxial equation visibly fails"

# %% [markdown]
# ## Figures

# %%
fig, axes = plt.subplots(1, 3, figsize=(14, 4.2))
ax = axes[0]
for j, lab in zip([0, 100, 300], ["t = 0", "t = t_s", "t = 3 t_s"]):
    ax.plot(x * 1e9, np.abs(snaps[j]) ** 2 * 1e-9, label=f"$|\\psi|^2$, ${lab}$")
ax.plot(x * 1e9, np.abs(exact) ** 2 * 1e-9, "k--", lw=0.9, label="exact, eq. (9.3)")
ax.plot(x * 1e9, 0.05 + 0.04 * snaps[300].real / np.abs(snaps[300]).max(), color="gray", lw=0.6,
        label="Re $\\psi$ at $3t_s$ (scaled)")
ax.set_xlim(-115, -35)
ax.set_xlabel("x (nm)")
ax.set_ylabel("probability density (nm$^{-1}$)")
ax.set_title("A. Free electron, 0.1 eV, $\\sigma_0$ = 2 nm")
ax.legend(frameon=False, fontsize=8)

ax = axes[1]
ax.plot(times / t_s, sig_num * 1e9, "C0-", lw=2, label="split-step")
ax.plot(times / t_s, sig_an * 1e9, "k--", lw=1, label="$\\sigma_0\\sqrt{1+(t/t_s)^2}$")
ax.plot(times / t_s, sigma0 * times / t_s * 1e9, "r:", label="ballistic asymptote $\\sigma_p t/m$")
ax.set_xlabel("$t/t_s$")
ax.set_ylabel("$\\sigma_x$ (nm)")
ax.set_title(f"Width versus time ($t_s$ = {t_s * 1e15:.1f} fs)")
ax.legend(frameon=False, fontsize=8)

ax = axes[2]
dts = T_half / np.array(steps) * 1e15
ax.loglog(dts, errs, "o-", label="L2 error at half period")
ax.loglog(dts, errs[0] * (dts / dts[0]) ** 2, "k--", lw=0.9, label="slope 2")
ax.set_xticks(dts)
ax.set_xticks([], minor=True)
ax.set_xticklabels([f"{v_:.2g}" for v_ in dts])
ax.set_xlabel("time step (fs)")
ax.set_ylabel("error (dimensionless)")
ax.set_title("C. Strang splitting, 10 meV parabolic well")
ax.legend(frameon=False, fontsize=8)
fig.savefig(FIG / "split_step_gaussian.png", dpi=150, bbox_inches="tight")
plt.close(fig)

fig, axes = plt.subplots(1, 3, figsize=(14, 4.2))
ax = axes[0]
dens = np.abs(np.array(snaps[::3])) ** 2
sel = (x > -115e-9) & (x < -30e-9)
ax.pcolormesh(x[sel] * 1e9 - x0 * 1e9 - 0, times[::3] * 1e15, dens[:, sel], cmap="magma", shading="auto")
ax.set_xlabel("$x - x_0$ (nm)")
ax.set_ylabel("t (fs)")
ax.set_title("Electron packet $|\\psi(x,t)|^2$", fontsize=10)

ax = axes[1]
densb = np.abs(np.array(snaps_b[::3])) ** 2
selb = np.abs(xb) < 700
ax.pcolormesh(xb[selb], zb[::3] / 1e3, densb[:, selb], cmap="magma", shading="auto")
ax.plot(w_an, zb / 1e3, "w--", lw=0.8)
ax.plot(-w_an, zb / 1e3, "w--", lw=0.8)
ax.set_xlabel("x (m)")
ax.set_ylabel("range z (km)")
ax.set_title("100 Hz acoustic beam $|u(x,z)|^2$, $w_0$ = 100 m", fontsize=10)

ax = axes[2]
ax.plot(xb2, uz2.real, "C0-", label="paraxial (Schrodinger form)")
ax.plot(xb2, u_ex2.real, "k--", label="exact one-way, $k_z=\\sqrt{k_0^2-k_x^2}$")
ax.set_xlim(-600, 600)
ax.set_xlabel("x (m)")
ax.set_ylabel("Re $u$ (m$^{-1/2}$)")
ax.set_title("$w_0$ = 10 m at $z = 20 z_R$: paraxial phase error", fontsize=10)
ax.set_ylim(-0.085, 0.07)
ax.legend(frameon=False, fontsize=8, loc="lower center", ncol=2)
fig.tight_layout()
fig.savefig(FIG / "paraxial_identity.png", dpi=150, bbox_inches="tight")
plt.close(fig)

print("\nAll split-step checks passed. Figures: split_step_gaussian.png, paraxial_identity.png")
