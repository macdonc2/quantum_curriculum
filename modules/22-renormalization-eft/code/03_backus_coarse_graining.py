"""Module 22, script 03: Backus averaging as an explicit coarse-graining step.

What the script does
--------------------
A finely layered elastic medium is replaced by a homogeneous transversely isotropic (VTI)
medium whose five stiffnesses are given by Backus (1962), README eq. (9.2):

    C33 = <1/C33>^-1,   C44 = <1/C44>^-1,   C66 = <C66>,
    C13 = <C13/C33> C33,
    C11 = <C11 - C13^2/C33> + <C13/C33>^2 C33,

with <.> the thickness-weighted average.  For isotropic layers C11 = C33 = lambda + 2 mu,
C13 = lambda, C44 = C66 = mu.

1. Checks of the formula itself: identical layers give back the isotropic medium; the
   average is exact under regrouping (Backus of Backus averages = Backus of everything),
   the semigroup property that makes it a renormalisation-group step; the effective medium
   is stable (positive-definite stiffness) and C66 >= C44 always.
2. Check against wave physics with no averaging at all: the 4 x 4 P-SV propagator
   (Thomson-Haskell) matrix of one period of a two-layer stack is computed exactly, and the
   vertical Bloch wavenumbers it implies are compared with those of the Backus medium, for
   several horizontal slownesses, as the wavelength grows.  The error falls as
   (period/wavelength)^2: the leading irrelevant correction.
3. The other end of the scale: a random 1D stack of thin layers.  The phase velocity of the
   transmitted vertical P wave goes from the Backus value at long wavelength to the
   time-averaged (ray-theory) value at short wavelength.
4. Upscaling a synthetic well log (10 cm sand/shale layers) with running Backus windows of
   increasing length: the coarse-grained Thomsen anisotropy parameters converge as the
   window grows, the way coupling constants converge onto a fixed point.

Units: SI throughout (Pa, kg/m^3, m/s, m, rad/s).  Thomsen parameters are dimensionless.

Expect: all assertions pass; figures/backus_coarse_graining.png.  Run time a few seconds.

Run from the repository root:
  .venv/bin/python modules/22-renormalization-eft/code/03_backus_coarse_graining.py
"""
# %%
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker
import numpy as np
from scipy.linalg import expm

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)
rng = np.random.default_rng(2222)  # seeded: the run is deterministic

# %% [markdown]
# ## 1. The Backus average


# %%
def iso_to_vti(vp, vs, rho):
    """Isotropic layer -> (C11, C13, C33, C44, C66) in Pa.  vp, vs in m/s, rho in kg/m^3."""
    mu = rho * vs**2  # shear modulus (Pa)
    lam = rho * vp**2 - 2 * mu  # Lame lambda (Pa)
    M = lam + 2 * mu  # P-wave modulus (Pa)
    return np.array([M, lam, M, mu, mu]) * np.ones((5,) + np.shape(vp))


def backus(C, h):
    """Backus average of VTI layers.  C: array (5, n) of (C11, C13, C33, C44, C66) in Pa;
    h: thicknesses (m).  Returns the five effective stiffnesses (Pa)."""
    w = np.asarray(h, float) / np.sum(h)  # thickness fractions
    C11, C13, C33, C44, C66 = C
    c33 = 1.0 / np.sum(w / C33)
    c44 = 1.0 / np.sum(w / C44)
    c66 = np.sum(w * C66)
    r = np.sum(w * C13 / C33)  # <C13/C33>
    c13 = r * c33
    c11 = np.sum(w * (C11 - C13**2 / C33)) + r**2 * c33
    return np.array([c11, c13, c33, c44, c66])


def thomsen(C, rho):
    """Thomsen (1986) parameters (epsilon, gamma, delta) and vertical velocities (m/s)."""
    c11, c13, c33, c44, c66 = C
    eps = (c11 - c33) / (2 * c33)
    gam = (c66 - c44) / (2 * c44)
    dlt = ((c13 + c44) ** 2 - (c33 - c44) ** 2) / (2 * c33 * (c33 - c44))
    return eps, gam, dlt, np.sqrt(c33 / rho), np.sqrt(c44 / rho)


# Two representative rocks (values typical of a shallow clastic section; not a specific well)
SHALE = dict(vp=2900.0, vs=1400.0, rho=2450.0)  # m/s, m/s, kg/m^3
SAND = dict(vp=3600.0, vs=2200.0, rho=2200.0)  # m/s, m/s, kg/m^3
LIME = dict(vp=5500.0, vs=2900.0, rho=2650.0)  # m/s, m/s, kg/m^3 (tight limestone)
C_sh, C_sd = iso_to_vti(**SHALE), iso_to_vti(**SAND)

# identical layers: nothing changes
Cid = backus(np.stack([C_sh, C_sh, C_sh], axis=1), [0.3, 1.0, 0.2])
assert np.allclose(Cid, C_sh, rtol=1e-13)

# 50/50 stack
C2 = np.stack([C_sh, C_sd], axis=1)  # (5, 2)
h2 = np.array([0.5, 0.5])  # m (only the fractions matter for the average)
rho_eff = np.average([SHALE["rho"], SAND["rho"]], weights=h2)  # kg/m^3
Ceff = backus(C2, h2)
eps, gam, dlt, vp0, vs0 = thomsen(Ceff, rho_eff)
print("50/50 shale-sand stack, Backus medium:")
print("  C11, C13, C33, C44, C66 (GPa):", np.round(Ceff / 1e9, 4))
print(f"  Vp0 = {vp0:.1f} m/s, Vs0 = {vs0:.1f} m/s, epsilon = {eps:.4f}, gamma = {gam:.4f}, delta = {dlt:.4f}")

# Stability and the inequality C66 >= C44 (arithmetic mean >= harmonic mean)
c11, c13, c33, c44, c66 = Ceff
assert c66 >= c44 and c11 >= c33 * (1 - 1e-12)
Cmat = np.array([[c11, c11 - 2 * c66, c13], [c11 - 2 * c66, c11, c13], [c13, c13, c33]])
assert np.all(np.linalg.eigvalsh(Cmat) > 0) and c44 > 0 and c66 > 0

# Semigroup (regrouping) property: average groups first, then average the groups
n_layers = 60
vp_r = rng.uniform(2500, 4500, n_layers)  # m/s
vs_r = vp_r / rng.uniform(1.6, 2.2, n_layers)  # m/s
rho_r = rng.uniform(2100, 2600, n_layers)  # kg/m^3
h_r = rng.uniform(0.05, 0.4, n_layers)  # m
C_r = iso_to_vti(vp_r, vs_r, rho_r)
direct = backus(C_r, h_r)
groups = np.array_split(np.arange(n_layers), 7)
C_blocks = np.stack([backus(C_r[:, g], h_r[g]) for g in groups], axis=1)
h_blocks = np.array([h_r[g].sum() for g in groups])
two_step = backus(C_blocks, h_blocks)
print(f"  regrouping check: max relative difference = {np.max(np.abs(two_step / direct - 1)):.2e}")
assert np.allclose(two_step, direct, rtol=1e-12)

# %% [markdown]
# ## 2. Exact propagator of a periodic stack against the Backus medium
#
# Fields vary as exp(i(k x - omega t)).  The P-SV state vector b = (u_x, u_z, s_xz, s_zz)
# obeys db/dz = A b with, for a VTI layer,
#
#   d u_x/dz  = s_xz/C44 - i k u_z
#   d u_z/dz  = (s_zz - i k C13 u_x)/C33
#   d s_xz/dz = (k^2 (C11 - C13^2/C33) - rho omega^2) u_x - i k (C13/C33) s_zz
#   d s_zz/dz = -rho omega^2 u_z - i k s_xz .


# %%
def A_matrix(C, rho, k, omega):
    """4 x 4 system matrix of a homogeneous VTI layer (SI units)."""
    c11, c13, c33, c44, _ = C
    return np.array(
        [
            [0, -1j * k, 1 / c44, 0],
            [-1j * k * c13 / c33, 0, 0, 1 / c33],
            [k**2 * (c11 - c13**2 / c33) - rho * omega**2, 0, 0, -1j * k * c13 / c33],
            [0, -rho * omega**2, -1j * k, 0],
        ],
        dtype=complex,
    )


def bloch_kz(layers, k, omega):
    """Vertical Bloch wavenumbers of a periodic stack: P = exp(i K D) eigenvalues.
    layers: list of (C, rho, h).  Returns sorted |Re K| of the propagating modes (rad/m)."""
    P = np.eye(4, dtype=complex)
    D = 0.0
    for C, rho, h in layers:
        P = expm(A_matrix(C, rho, k, omega) * h) @ P
        D += h
    mu = np.linalg.eigvals(P)
    K = np.log(mu) / (1j * D)  # principal branch: valid while |K D| < pi
    return np.sort(np.abs(K.real))[::2]  # +-K pairs -> two values (qSV has larger K)


def homog_kz(C, rho, k, omega):
    """Vertical wavenumbers (rad/m) of the homogeneous medium: eigenvalues of A are i k_z."""
    kz = np.linalg.eigvals(A_matrix(C, rho, k, omega)) / 1j
    return np.sort(np.abs(kz.real))[::2]


D = 1.0  # period of the two-layer stack (m)
layers = [(C_sh, SHALE["rho"], 0.5 * D), (C_sd, SAND["rho"], 0.5 * D)]
print("\nBloch wavenumbers of the periodic stack against the Backus medium:")
print("  p (s/km)   lambda/D   rel. error qP    rel. error qSV")
errs = {}
for p in (0.0, 0.1, 0.2):  # horizontal slowness (s/m after /1000)
    errs[p] = []
    for ratio in (5, 10, 20, 40, 80):  # vertical P wavelength / period
        omega = 2 * np.pi * vp0 / (ratio * D)  # rad/s
        k = omega * p / 1000.0  # horizontal wavenumber (rad/m)
        Kb = bloch_kz(layers, k, omega)
        Kh = homog_kz(Ceff, rho_eff, k, omega)
        e = np.abs(Kb / Kh - 1)
        errs[p].append((ratio, *e))
        print(f"  {p:5.2f}       {ratio:4d}       {e[0]:.2e}          {e[1]:.2e}")
    r = np.array(errs[p])
    slope = np.polyfit(np.log(r[1:, 0]), np.log(r[1:, 1:].max(axis=1)), 1)[0]
    print(f"           log-log slope of the error against lambda/D: {slope:.3f}  (expected -2)")
    assert r[-1, 1:].max() < 2e-4, "Backus medium must reproduce the long-wavelength limit"
    assert abs(slope + 2) < 0.1

# %% [markdown]
# ## 3. Random stack: effective medium at long wavelength, ray theory at short wavelength


# %%
def transmission_phase(vp, rho, h, omegas, v_host, rho_host):
    """Vertical P-wave transmission through a stack embedded in a host medium.

    State vector (u, sigma_zz) with sigma = M du/dz; a down-going wave has sigma = +i w Z u,
    an up-going one sigma = -i w Z u.  Top: unit incident plus reflection R; bottom: the
    transmitted wave T.  Returns the unwrapped phase of T (rad), vectorised over omegas."""
    w = omegas
    Zh = rho_host * v_host  # host impedance (Pa s/m)
    M = np.broadcast_to(np.eye(2, dtype=complex), (w.size, 2, 2)).copy()
    for v, r, d in zip(vp, rho, h):
        kd, wZ = w * d / v, w * r * v  # phase thickness (rad), omega * impedance
        P = np.empty_like(M)
        P[:, 0, 0] = np.cos(kd)
        P[:, 0, 1] = np.sin(kd) / wZ
        P[:, 1, 0] = -wZ * np.sin(kd)
        P[:, 1, 1] = np.cos(kd)
        M = P @ M
    a = M @ np.stack([np.ones_like(w), 1j * w * Zh], axis=1)[:, :, None].astype(complex)  # incident
    b = M @ np.stack([np.ones_like(w), -1j * w * Zh], axis=1)[:, :, None].astype(complex)  # reflected
    # a + R b = T (1, i w Zh): solve the 2 x 2 system for (R, T) at every frequency
    A = np.zeros((w.size, 2, 2), dtype=complex)
    A[:, :, 0] = b[:, :, 0]
    A[:, 0, 1] = -1.0
    A[:, 1, 1] = -1j * w * Zh
    RT = np.linalg.solve(A, -a)[:, :, 0]
    return np.unwrap(np.angle(RT[:, 1])), np.abs(RT[:, 1])


# A shale/limestone alternation: high impedance contrast, so the two limits differ visibly
n_rand = 100
f_shale = 0.5
is_sh = rng.random(n_rand) < f_shale
vp_s = np.where(is_sh, SHALE["vp"], LIME["vp"])  # m/s
rho_s = np.where(is_sh, SHALE["rho"], LIME["rho"])  # kg/m^3
h_s = rng.exponential(0.25, n_rand)  # m, mean thickness 0.25 m
Ltot = h_s.sum()  # total thickness (m)
v_backus = np.sqrt(1.0 / np.sum(h_s / Ltot / (rho_s * vp_s**2)) / np.average(rho_s, weights=h_s))
v_ray = Ltot / np.sum(h_s / vp_s)  # time-average velocity (m/s)
v_host = v_backus  # host matched to the long-wavelength medium
rho_host = np.average(rho_s, weights=h_s)
freqs = np.arange(1.0, 60000.0, 2.0)  # Hz; 2 Hz steps keep phase increments ~0.1 rad
omegas = 2 * np.pi * freqs
ph, absT = transmission_phase(vp_s, rho_s, h_s, omegas, v_host, rho_host)
v_phase = omegas * Ltot / ph  # phase velocity across the stack (m/s)
lam_over_h = v_backus / freqs / h_s.mean()  # wavelength / mean layer thickness
print(f"\nRandom stack: {n_rand} layers, total {Ltot:.1f} m, mean layer {h_s.mean():.3f} m")
print(f"  Backus (effective medium) velocity  {v_backus:.1f} m/s")
print(f"  time-average (ray) velocity          {v_ray:.1f} m/s")
lo = v_phase[freqs < 5].mean()
hi = v_phase[(lam_over_h < 0.25)].mean()
print(f"  phase velocity at lambda/h > {lam_over_h[freqs < 5].min():.0f}: {lo:.1f} m/s")
print(f"  phase velocity at lambda/h < 0.25: {hi:.1f} m/s")
gap = v_ray - v_backus  # the two limits differ by a few per cent here
print(f"  ray - Backus = {gap:.1f} m/s ({100 * gap / v_backus:.2f} %)")
assert gap / v_backus > 0.02
assert abs(lo - v_backus) < 0.02 * gap, "long-wavelength phase velocity must equal the Backus value"
assert abs(hi - v_ray) < 0.1 * gap, "short-wavelength phase velocity must approach the ray value"

# %% [markdown]
# ## 4. Upscaling a synthetic well log with growing Backus windows


# %%
dz = 0.1  # log sample interval = layer thickness (m)
z = np.arange(0, 600.0, dz)  # depth (m)
# a sand/shale sequence whose shale fraction varies slowly with depth (cycles of 150 m)
f_sh_z = 0.5 + 0.3 * np.sin(2 * np.pi * z / 150.0)
lith = rng.random(z.size) < f_sh_z  # True = shale
vp_log = np.where(lith, SHALE["vp"], SAND["vp"]) * (1 + 0.03 * rng.standard_normal(z.size))
vs_log = np.where(lith, SHALE["vs"], SAND["vs"]) * (1 + 0.03 * rng.standard_normal(z.size))
rho_log = np.where(lith, SHALE["rho"], SAND["rho"]) * (1 + 0.01 * rng.standard_normal(z.size))
C_log = iso_to_vti(vp_log, vs_log, rho_log)


def running_backus(Lwin):
    """Backus average in non-overlapping windows of length Lwin (m)."""
    n = int(round(Lwin / dz))
    nwin = z.size // n
    out = []
    for i in range(nwin):
        s = slice(i * n, (i + 1) * n)
        Ce = backus(C_log[:, s], np.full(n, dz))
        out.append((z[s].mean(), *thomsen(Ce, rho_log[s].mean())))
    return np.array(out)


windows = [1.0, 5.0, 25.0]  # m
ups = {L: running_backus(L) for L in windows}
# Coarse-graining a coarse-grained log equals coarse-graining the original (semigroup)
L1, L2 = 5.0, 25.0
n1 = int(L1 / dz)
blocks = [backus(C_log[:, i * n1 : (i + 1) * n1], np.full(n1, dz)) for i in range(z.size // n1)]
C_b = np.stack(blocks, axis=1)
k = int(L2 / L1)
again = np.array([backus(C_b[:, j * k : (j + 1) * k], np.full(k, L1)) for j in range(C_b.shape[1] // k)])
direct = np.array(
    [backus(C_log[:, j * int(L2 / dz) : (j + 1) * int(L2 / dz)], np.full(int(L2 / dz), dz)) for j in range(len(again))]
)
assert np.allclose(again, direct, rtol=1e-12)
print("\nWell-log upscaling: 25 m Backus of 5 m Backus logs equals 25 m Backus of the raw log (checked).")
for L in windows:
    print(f"  window {L:5.1f} m:  epsilon range {ups[L][:, 1].min():+.3f} .. {ups[L][:, 1].max():+.3f},"
          f"  gamma range {ups[L][:, 2].min():+.3f} .. {ups[L][:, 2].max():+.3f}")

# %% [markdown]
# ## Figure

# %%
fig = plt.figure(figsize=(12, 8.5))
gs = fig.add_gridspec(2, 3, width_ratios=[1, 1, 1.15])

a = fig.add_subplot(gs[0, 0])
for p, mk in zip(errs, ("o", "s", "^")):
    r = np.array(errs[p])
    a.loglog(r[:, 0], r[:, 1], mk + "-", label=f"qP, p = {p} s/km")
    a.loglog(r[:, 0], r[:, 2], mk + "--", label=f"qSV, p = {p} s/km", alpha=0.7)
a.loglog([5, 80], [0.5 * 5**-2 * 25 / 25, 0.5 * 80**-2], "k:", lw=1, label=r"$\propto(D/\lambda)^2$")
a.set_xlabel(r"wavelength / period $\lambda/D$")
a.set_ylabel("relative error of Backus $k_z$")
a.set_title("(a) Periodic stack vs Backus medium")
a.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
a.legend(fontsize=7)

a = fig.add_subplot(gs[0, 1:])
a.semilogx(lam_over_h, v_phase, "C0", lw=1)
a.axhline(v_backus, color="C3", ls="--", label=f"Backus (effective medium) {v_backus:.0f} m/s")
a.axhline(v_ray, color="C2", ls="--", label=f"time average (ray theory) {v_ray:.0f} m/s")
a.set_xlabel(r"wavelength / mean layer thickness")
a.set_ylabel("phase velocity across the stack (m/s)")
a.set_xlim(lam_over_h.min(), lam_over_h.max())
a.set_title(f"(b) Random shale/limestone stack, {n_rand} layers: two limits of one medium")
a.legend()

zmax = 150.0  # show the top 150 m of the log


def blocky(zc, val, L):
    """Piecewise-constant curve (x, depth) for window centres zc (m), window length L (m)."""
    zz = np.column_stack([zc - L / 2, zc + L / 2]).ravel()
    return np.repeat(val, 2), zz


sel = z < zmax
a = fig.add_subplot(gs[1, 0])
a.plot(vp_log[sel], z[sel], color="0.6", lw=0.4, label="raw log (0.1 m)")
for L, c in zip(windows, ("C0", "C1", "C3")):
    u = ups[L]
    s = u[:, 0] < zmax
    a.plot(*blocky(u[s, 0], u[s, 4], L), color=c, label=f"Backus Vp0, {L:g} m")
a.invert_yaxis()
a.set_xlabel("Vp (m/s)")
a.set_ylabel("depth (m)")
a.set_title("(c) Upscaled vertical Vp")
a.legend(fontsize=7, loc="lower left")

a = fig.add_subplot(gs[1, 1])
for L, c in zip(windows, ("C0", "C1", "C3")):
    u = ups[L]
    s = u[:, 0] < zmax
    a.plot(*blocky(u[s, 0], u[s, 2], L), color=c, label=rf"$\gamma$, {L:g} m")
a.invert_yaxis()
a.set_xlabel(r"Thomsen $\gamma$ (SH anisotropy)")
a.set_title(r"(d) Anisotropy emerges on coarse-graining")
a.legend(fontsize=7)

a = fig.add_subplot(gs[1, 2])
fs = np.linspace(0, 1, 101)
th = np.array([thomsen(backus(np.stack([C_sh, C_sd], axis=1), [f, 1 - f]), f * SHALE["rho"] + (1 - f) * SAND["rho"])[:3]
               for f in fs])
a.plot(fs, th[:, 0], label=r"$\epsilon$")
a.plot(fs, th[:, 1], label=r"$\gamma$")
a.plot(fs, th[:, 2], label=r"$\delta$")
a.axhline(0, color="k", lw=0.6)
a.set_xlabel("shale fraction")
a.set_title("(e) Thomsen parameters of a two-component stack")
a.legend()
fig.tight_layout()
fig.savefig(FIG / "backus_coarse_graining.png", dpi=150, bbox_inches="tight")
plt.close(fig)
print("\nSaved figures/backus_coarse_graining.png")
