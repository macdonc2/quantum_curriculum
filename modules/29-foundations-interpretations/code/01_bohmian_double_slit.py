# %% [markdown]
# # Module 29, script 01: de Broglie-Bohm trajectories for a C60 double slit
#
# Two Gaussian wave packets, one from each slit, evolve freely in the transverse
# coordinate x while the molecule flies along z at constant speed (paraxial
# picture, z = v t). Bohmian trajectories are integrated from the guidance
# equation and compared with the quantum density. A which-way marker and the
# consistent-histories decoherence functional are added at the end.

# %%
"""Bohmian trajectories, equivariance, which-way marking and consistent histories.

Equations used (README numbering)
---------------------------------
(4.1)  guidance equation  v = (hbar/m) Im(d_x psi / psi)
(4.2)  continuity / equivariance: rho = |psi|^2 is transported by v
(4.4)  spinor-valued guidance with a which-way marker,
       v = (hbar/m) Im(Psi^dag d_x Psi) / (Psi^dag Psi)
(6.2)  decoherence functional D(alpha, beta) = Tr(C_alpha rho C_beta^dag)

Physical system
---------------
C60 (m = 720 u) at v_z = 200 m/s, two slits 200 nm apart, each modelled as a
Gaussian packet of rms width 5 nm in x (an idealised geometry; the mass and
speed are those of the 1999 Vienna experiment). A free Gaussian packet of initial
width sigma0 evolves as exp[-(x-a)^2 / (4 sigma0 s_t)] with s_t = sigma0 + i hbar t/(2 m sigma0).

Checks
------
1. A single Gaussian packet: Bohm trajectories are x(t) = a + (x0-a) sigma(t)/sigma0.
2. Equivariance: trajectories started at the quantiles of |psi(x,0)|^2 stay at
   the same quantiles of |psi(x,t)|^2 at every later time (1D flows preserve order).
3. Trajectories never cross each other or the symmetry axis x = 0.
4. Far-field fringe spacing h t / (m d) (the double-slit formula lambda z / d).
5. With a marker of overlap gamma the fringe visibility at the centre equals gamma.
6. Consistent histories: Re D(slit+, slit-; bin) is nonzero for fine bins and is
   proportional to gamma; it shrinks when bins are much wider than a fringe.

What to expect
--------------
All assertions pass; figure figures/bohm_double_slit.png. Runtime ~5 s.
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

hbar = C.hbar
m = 720 * C.atomic_mass      # kg, C60
vz = 200.0                   # m/s, forward speed
d = 200e-9                   # m, slit separation
sig0 = 5e-9                  # m, rms width of each slit packet
t_spread = 2 * m * sig0**2 / hbar   # s, spreading time of one packet
print(f"lambda_dB = {C.h/(m*vz)*1e12:.2f} pm, spreading time {t_spread*1e6:.2f} us "
      f"(z = {vz*t_spread*1e3:.2f} mm)")


# %% [markdown]
# ## Wave function and velocity field

# %%
def packet(x, t, a):
    """Free Gaussian packet centred at a (m^-1/2) and its x-derivative."""
    s = sig0 + 1j * hbar * t / (2 * m * sig0)
    psi = (2 * np.pi * sig0**2) ** (-0.25) * np.sqrt(sig0 / s) * np.exp(-(x - a) ** 2 / (4 * sig0 * s))
    dpsi = -(x - a) / (2 * sig0 * s) * psi
    return psi, dpsi


def fields(x, t, gamma, phi=0.0):
    """Density rho (m^-1) and current j (s^-1) for the two-slit state with marker overlap gamma.

    Psi = N (psi_+ chi_+ + e^{i phi} psi_- chi_-), <chi_+|chi_-> = gamma (real, 0 <= gamma <= 1).
    """
    pp, dpp = packet(x, t, +d / 2)
    pm, dpm = packet(x, t, -d / 2)
    pm, dpm = np.exp(1j * phi) * pm, np.exp(1j * phi) * dpm
    # normalisation: <Psi|Psi> = 2 + 2 gamma Re(e^{i phi}<psi_+|psi_->) ; <psi_+|psi_-> = exp(-d^2/8 sig0^2)
    N2 = 1.0 / (2 + 2 * gamma * np.cos(phi) * np.exp(-d**2 / (8 * sig0**2)))
    rho = N2 * (abs(pp) ** 2 + abs(pm) ** 2 + 2 * gamma * np.real(np.conj(pp) * pm))
    psi_d = np.conj(pp) * dpp + np.conj(pm) * dpm + gamma * (np.conj(pp) * dpm + np.conj(pm) * dpp)
    j = N2 * hbar / m * np.imag(psi_d)
    return rho, j


def velocity(x, t, gamma):
    rho, j = fields(x, t, gamma)
    return j / rho


def integrate(x0, t_end, gamma, nsteps=4000, single=None):
    """RK4 for many trajectories at once; returns times (s) and positions (m)."""
    ts = np.linspace(0, t_end, nsteps + 1)
    xs = np.empty((nsteps + 1, len(x0)))
    xs[0] = x0
    if single is None:
        v = lambda x, t: velocity(x, t, gamma)
    else:  # single packet centred at `single`
        def v(x, t):
            p, dp = packet(x, t, single)
            return hbar / m * np.imag(dp / p)
    x = x0.copy()
    for k in range(nsteps):
        t, h = ts[k], ts[k + 1] - ts[k]
        k1 = v(x, t); k2 = v(x + h * k1 / 2, t + h / 2)
        k3 = v(x + h * k2 / 2, t + h / 2); k4 = v(x + h * k3, t + h)
        x = x + h * (k1 + 2 * k2 + 2 * k3 + k4) / 6
        xs[k + 1] = x
    return ts, xs


# %% [markdown]
# ## Check 1: single Gaussian packet

# %%
x0 = np.linspace(-3 * sig0, 3 * sig0, 7)
ts, xs = integrate(x0, 5 * t_spread, 1.0, nsteps=2000, single=0.0)
sig_t = sig0 * np.sqrt(1 + (ts / t_spread) ** 2)
err = np.max(np.abs(xs - np.outer(sig_t / sig0, x0)))
print(f"single packet: max deviation from x0 sigma(t)/sigma0 = {err:.2e} m")
assert err < 1e-6 * sig0

# %% [markdown]
# ## Checks 2-4: double slit

# %%
t_end = 6e-5                                   # s  (z = 12 mm)
xg = np.linspace(-12e-6, 12e-6, 120001)        # m, grid for CDFs
dxg = xg[1] - xg[0]


def cdf(t, gamma):
    rho, _ = fields(xg, t, gamma)
    F = np.concatenate([[0], np.cumsum(0.5 * (rho[1:] + rho[:-1]) * dxg)])
    return F


F0 = cdf(0.0, 1.0)
assert abs(F0[-1] - 1) < 1e-6
# quantile sampling of the initial density
Ns = 801
u = (np.arange(Ns) + 0.5) / Ns
x_init = np.interp(u, F0, xg)
results = {}
for gamma in [1.0, 0.0]:
    ts, xs = integrate(x_init, t_end, gamma, nsteps=4000)
    results[gamma] = (ts, xs)
    for tk in [len(ts) // 4, len(ts) // 2, len(ts) - 1]:
        Ft = cdf(ts[tk], gamma)
        uq = np.interp(xs[tk], xg, Ft)
        dev = np.max(np.abs(uq - u))
        assert dev < 2e-3, dev
    print(f"gamma={gamma}: equivariance holds, max quantile deviation at t_end = {dev:.1e}")
    # ordering preserved and nobody crosses the axis
    assert np.all(np.diff(xs, axis=1) > 0)
    assert np.all(np.sign(xs[-1]) == np.sign(x_init))

# fringe spacing: the relative phase of the two packets is linear in x with slope
# k = (m d / hbar t) / (1 + (t_spread/t)^2); far field gives spacing h t/(m d) = lambda z / d.
xc = np.linspace(-1e-6, 1e-6, 2001)
pp, _ = packet(xc, t_end, +d / 2)
pm, _ = packet(xc, t_end, -d / 2)
phase = np.unwrap(np.angle(np.conj(pp) * pm))   # arg(psi_-) - arg(psi_+), increasing in x
k_fit = np.polyfit(xc, phase, 1)[0]
k_exact = m * d / (hbar * t_end) / (1 + (t_spread / t_end) ** 2)
spacing = 2 * np.pi / k_fit
spacing_ff = C.h * t_end / (m * d)
print(f"fringe spacing: from phase {spacing*1e6:.4f} um, far-field h t/(m d) = {spacing_ff*1e6:.4f} um; "
      f"envelope rms width {sig0*np.sqrt(1+(t_end/t_spread)**2)*1e6:.3f} um")
assert abs(k_fit / k_exact - 1) < 1e-6
assert abs(spacing / spacing_ff - 1) < 1e-3

# %% [markdown]
# ## Check 5: visibility equals marker overlap
#
# Visibility measured as an experimenter would, by scanning the relative phase phi of
# the two slit amplitudes and recording the density at the centre of the screen.

# %%
for gamma in [1.0, 0.5, 0.2]:
    bright = fields(np.array([0.0]), t_end, gamma, 0.0)[0][0]
    dark = fields(np.array([0.0]), t_end, gamma, np.pi)[0][0]
    V = (bright - dark) / (bright + dark)
    print(f"marker overlap {gamma}: central fringe visibility {V:.6f}")
    assert abs(V - gamma) < 1e-4

# %% [markdown]
# ## Check 6: consistent histories for {slit, final bin}

# %%
def decoherence_functional(t, gamma, width):
    """Elements of D for the history set {slit s, final bin j}, eq. (6.2).

    Returns bin centres, Re D(+,-;j), D(+,+;j), D(-,-;j). The class operator of
    history (s, j) is P_j U(t) P_s, so D((s,j),(s',j)) = N^2 <chi_s'|chi_s> Int_j psi_s'^* psi_s dx.
    """
    pp, _ = packet(xg, t, +d / 2)
    pm, _ = packet(xg, t, -d / 2)
    N2 = 1.0 / (2 + 2 * gamma * np.exp(-d**2 / (8 * sig0**2)))
    edges = np.arange(-8e-6, 8e-6 + width / 2, width)
    idx = np.searchsorted(xg, edges)

    def binned(f):
        return np.array([np.trapezoid(f[i0:i1], xg[i0:i1]) for i0, i1 in zip(idx[:-1], idx[1:])])

    Dpm = binned(N2 * gamma * np.real(np.conj(pm) * pp))
    Dpp = binned(N2 * abs(pp) ** 2)
    Dmm = binned(N2 * abs(pm) ** 2)
    return 0.5 * (edges[1:] + edges[:-1]), Dpm, Dpp, Dmm


def consistency_violation(t, gamma, width):
    """max_j |Re D(+,-;j)| / sqrt(D(+,+;j) D(-,-;j)) over bins holding probability > 1e-3."""
    _, Dpm, Dpp, Dmm = decoherence_functional(t, gamma, width)
    keep = (Dpp + Dmm) > 1e-3
    return np.max(np.abs(Dpm[keep]) / np.sqrt(Dpp[keep] * Dmm[keep]))


widths = np.logspace(np.log10(0.05 * spacing_ff), np.log10(6 * spacing_ff), 25)
eps = np.array([consistency_violation(t_end, 1.0, w) for w in widths])
eps_half = consistency_violation(t_end, 0.5, 0.05 * spacing_ff)
eps_zero = consistency_violation(t_end, 0.0, 0.05 * spacing_ff)
print(f"consistency violation, fine bins: gamma=1 {eps[0]:.3f}, gamma=0.5 {eps_half:.3f}, gamma=0 {eps_zero:.1e}")
print(f"consistency violation, bins of {widths[-1]/spacing_ff:.0f} fringes: {eps[-1]:.3f}")
assert abs(eps[0] - 1) < 0.02 and abs(eps_half - 0.5) < 0.01 and eps_zero == 0.0
# bins that cover whole fringes average the interference term away (but not exactly,
# because the envelope is only a few fringes wide)
assert eps[-1] < 0.5 * eps[0]

# %% [markdown]
# ## Figure

# %%
fig, axs = plt.subplots(1, 3, figsize=(13, 4.4))
for ax, gamma in zip(axs[:2], [1.0, 0.0]):
    ts, xs = results[gamma]
    tt = np.linspace(0, t_end, 300)
    X = np.linspace(-1.6e-6, 1.6e-6, 800)
    dens = np.array([fields(X, t, gamma)[0] for t in tt]).T
    dens /= dens.max(axis=0, keepdims=True)
    ax.pcolormesh(vz * tt * 1e3, X * 1e6, dens, shading="auto", cmap="Greys", vmax=1.2)
    for i in range(0, Ns, 20):
        ax.plot(vz * ts * 1e3, xs[:, i] * 1e6, lw=0.6, color="tab:blue")
    ax.set_xlabel("z = v t (mm)"); ax.set_ylabel(r"x ($\mu$m)")
    ax.set_title("no which-way marker" if gamma == 1 else "orthogonal which-way marker")
    ax.set_ylim(-1.6, 1.6)
axs[2].semilogx(widths / spacing_ff, eps, "o-")
axs[2].set_xlabel("bin width / fringe spacing")
axs[2].set_ylabel(r"max$_j$ $\vert$Re $D_{+-}\vert/\sqrt{D_{++}D_{--}}$")
axs[2].set_title("consistency of {slit, bin} histories")
fig.tight_layout()
fig.savefig(FIG / "bohm_double_slit.png", dpi=150, bbox_inches="tight")
plt.close(fig)
print("figure written; all checks passed")
