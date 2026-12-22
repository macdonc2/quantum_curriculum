# %% [markdown]
# # Module 26, script 04: the topological origin of equatorial Kelvin and Yanai waves
#
# The linear rotating shallow-water equations are a three-band "Hamiltonian" problem.
# The Coriolis parameter changes sign at the equator, the bands carry Chern numbers
# +/-2, and exactly two modes (Kelvin and Yanai) cross the frequency gap.

# %%
"""Rotating shallow-water waves on the equatorial beta plane, after Delplace, Marston and Venaille (2017).

What it computes
----------------
1. f-plane bands. For constant Coriolis parameter f the 3x3 Hermitian matrix of
   README eq. (12.2) has eigenfrequencies 0 and +/- sqrt(f^2 + c^2 k^2) (Poincare waves
   and the geostrophic flat band).
2. Chern numbers. Treat (kx, ky, f) as a three-dimensional parameter space. The bands
   touch only at kx = ky = f = 0. The Chern numbers of the three bands on a sphere
   surrounding that point are computed by the FHS method; they must be (-2, 0, +2)
   for the (negative, zero, positive) frequency bands in the convention of eq. (1.2)
   (README eq. 12.3).
3. Equatorial beta plane, f = beta y, discretised on a staggered grid between walls at
   y = +/- L. The eigenfrequencies are compared with Matsuno's (1966) analytic modes:
       Kelvin:  omega = c k
       Yanai:   omega = c k/2 + sqrt(c^2 k^2/4 + beta c)
       n >= 1:  omega^3/c^2 - (k^2 + (2n+1) beta/c) omega - beta k = 0   (README eq. 12.5)
4. Spectral flow. For a frequency level omega* above the Rossby band, the number of
   equatorially trapped branches crossing omega* with positive group velocity minus
   those crossing with negative group velocity must equal the Chern number, 2. The
   wall-trapped (coastal Kelvin) modes contribute the opposite, -2, so the total over
   the closed basin is zero.

Units: nondimensional with c = beta = 1, so lengths are in units of the equatorial
deformation radius L_eq = sqrt(c/beta) and times in units of 1/sqrt(beta c). The script
also prints dimensional values for the first baroclinic mode of the equatorial Pacific.

What to expect
--------------
All assertions pass in about 20-30 s; figures/equatorial_waves.png has two panels.
"""
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)

C_WAVE = 1.0  # gravity-wave speed c (nondimensional)
BETA = 1.0  # df/dy (nondimensional)


def h_fplane(kx, ky, f, c=C_WAVE):
    """README eq. (12.2): omega psi = H psi for psi = (h', u, v), with h' = (g/c) eta."""
    return np.array([[0, c * kx, c * ky],
                     [c * kx, 0, 1j * f],
                     [c * ky, -1j * f, 0]], dtype=complex)


# %% [markdown]
# ## 1. f-plane bands

# %%
rng = np.random.default_rng(12)
for _ in range(5):
    kx, ky, f = rng.normal(size=3)
    w = np.linalg.eigvalsh(h_fplane(kx, ky, f))
    wp = np.sqrt(f ** 2 + C_WAVE ** 2 * (kx ** 2 + ky ** 2))
    assert np.allclose(w, [-wp, 0, wp], atol=1e-12)
print("f-plane: eigenfrequencies 0, +/- sqrt(f^2 + c^2 k^2) verified")

# %% [markdown]
# ## 2. Chern numbers on a sphere around the band touching

# %%
def sphere_cherns(hfun, nth=60, nph=60):
    """FHS Chern number of every band on the unit sphere in (kx, ky, f) space."""
    ths = np.linspace(0, np.pi, nth + 1)
    phs = np.arange(nph) * 2 * np.pi / nph
    dim = 3
    U = np.empty((nth + 1, nph, dim, dim), dtype=complex)
    for i, th in enumerate(ths):
        for j, ph in enumerate(phs):
            U[i, j] = np.linalg.eigh(hfun(np.sin(th) * np.cos(ph), np.sin(th) * np.sin(ph), np.cos(th)))[1]
    U[0, :] = U[0, 0]
    U[-1, :] = U[-1, 0]
    out = []
    for b in range(dim):
        tot = 0.0
        for i in range(nth):
            for j in range(nph):
                a, bb = U[i, j, :, b], U[i + 1, j, :, b]
                cc, d = U[i + 1, (j + 1) % nph, :, b], U[i, (j + 1) % nph, :, b]
                tot += -np.angle(np.vdot(a, bb) * np.vdot(bb, cc) * np.vdot(cc, d) * np.vdot(d, a))
        out.append(tot / (2 * np.pi))
    return np.array(out)


C_bands = sphere_cherns(h_fplane)
print(f"Chern numbers (omega < 0, omega = 0, omega > 0) on a sphere around k = 0, f = 0: {np.round(C_bands, 10)}")
assert np.allclose(C_bands, [-2, 0, 2], atol=1e-8)

# %% [markdown]
# ## 3. The equatorial beta plane

# %%
L_HALF = 10.0  # walls at y = -L_HALF, +L_HALF (units of L_eq)
NY = 220  # cells
dy = 2 * L_HALF / NY
yc = -L_HALF + (np.arange(NY) + 0.5) * dy  # cell centres: h', u
yf = -L_HALF + (np.arange(NY - 1) + 1.0) * dy  # interior faces: v (v = 0 on the walls)
D = (np.eye(NY, NY - 1) - np.eye(NY, NY - 1, k=-1)) / dy  # d/dy, faces -> centres
P = 0.5 * (np.eye(NY, NY - 1) + np.eye(NY, NY - 1, k=-1))  # average, faces -> centres
F = np.diag(BETA * yf)  # Coriolis parameter on faces


def h_beta(kx, c=C_WAVE):
    """Discretised eq. (12.2) with f = beta y and ky -> -i d/dy. Hermitian by construction:
    the centre->face gradient is -D^T and the face->centre average is P."""
    Z = np.zeros((NY, NY))
    Zf = np.zeros((NY - 1, NY - 1))
    return np.block([[Z, c * kx * np.eye(NY), -1j * c * D],
                     [c * kx * np.eye(NY), Z, 1j * P @ F],
                     [1j * c * D.T, -1j * F @ P.T, Zf]])


def modes(kx):
    w, V = np.linalg.eigh(h_beta(kx))
    dens = np.zeros((len(w), NY))
    dens += np.abs(V[:NY]).T ** 2 + np.abs(V[NY:2 * NY]).T ** 2
    dens[:, :-1] += 0.5 * np.abs(V[2 * NY:]).T ** 2
    dens[:, 1:] += 0.5 * np.abs(V[2 * NY:]).T ** 2
    ybar = dens @ np.abs(yc) / dens.sum(axis=1)  # mean distance from the equator
    return w, ybar


def matsuno_roots(k, n):
    """Roots of omega^3 - (k^2 + 2n + 1) omega - k = 0 (c = beta = 1)."""
    return np.sort(np.roots([1, 0, -(k * k + 2 * n + 1), -k]).real)


for k in (-2.0, -0.5, 0.7, 2.0):
    w, yb = modes(k)
    eq = yb < L_HALF / 3
    we = w[eq]
    kel = C_WAVE * k
    yan = C_WAVE * k / 2 + np.sqrt(C_WAVE ** 2 * k ** 2 / 4 + BETA * C_WAVE)
    n1 = matsuno_roots(k, 1)
    errs = [np.min(np.abs(we - x)) for x in (kel, yan, *n1)]
    print(f"k = {k:+.1f}: Kelvin {kel:+.5f}, Yanai {yan:+.5f}, n=1 roots {np.round(n1, 5)}; "
          f"max |numerical - Matsuno| = {max(errs):.2e}")
    assert max(errs) < 3e-3

# %% [markdown]
# ## 4. Spectral flow

# %%
kgrid = np.linspace(-6, 6, 161)
W, YB = [], []
for k in kgrid:
    w, yb = modes(k)
    W.append(w)
    YB.append(yb)
W, YB = np.array(W), np.array(YB)

max_rossby = np.max(np.abs(matsuno_roots(-1 / np.sqrt(3), 1)[1]))  # n=1 Rossby maximum, at k = -1/sqrt(3)


def signed_crossings(level, select):
    """Sum of sign(d omega/dk) over the crossings of omega = level by modes selected by
    select(ybar). Sorted eigenvalues at successive k are followed as branches; the k grid
    must be fine enough that a selected branch is not crossed by another branch within
    one grid step at the level (true here: equatorial and wall modes are far apart in y
    and cross the levels used at different k)."""
    count = 0
    for i in range(len(kgrid) - 1):
        for n in range(W.shape[1]):
            if ((W[i, n] < level) != (W[i + 1, n] < level)) and select(YB[i, n]):  # half-open test
                count += np.sign(W[i + 1, n] - W[i, n])
    return int(count)


for level in (0.8, 1.5, 2.5):
    n_eq = signed_crossings(level, lambda yb: yb < L_HALF / 3)
    n_wall = signed_crossings(level, lambda yb: yb > 2 * L_HALF / 3)
    print(f"omega* = {level}: net equatorial crossings = {n_eq:+d} (expect +2), "
          f"net wall-trapped crossings = {n_wall:+d} (expect -2)")
    assert level > max_rossby and n_eq == 2 and n_wall == -2

# dimensional numbers: first baroclinic mode of the equatorial Pacific
Omega_E, R_E = 7.2921e-5, 6.371e6  # Earth rotation rate (rad/s), mean radius (m)
beta_E = 2 * Omega_E / R_E  # 1/(m s)
c_ocean = 2.8  # m/s, first baroclinic gravity-wave speed
L_eq = np.sqrt(c_ocean / beta_E)
print(f"beta = {beta_E:.4e} 1/(m s); c = {c_ocean} m/s -> L_eq = {L_eq / 1e3:.0f} km, "
      f"time unit 1/sqrt(beta c) = {1 / np.sqrt(beta_E * c_ocean) / 86400:.2f} days")
width = 140 * np.pi / 180 * R_E
print(f"Kelvin-wave crossing time over 140 degrees of longitude: {width / c_ocean / 86400:.0f} days")

# %% [markdown]
# ## Figure

# %%
fig, ax = plt.subplots(1, 2, figsize=(13, 5.5))
eqmask = YB < L_HALF / 3
wallmask = YB > 2 * L_HALF / 3
KK = np.broadcast_to(kgrid[:, None], W.shape)
ax[0].plot(KK[~eqmask & ~wallmask], W[~eqmask & ~wallmask], ".", ms=0.5, color="0.75")
ax[0].plot(KK[eqmask], W[eqmask], ".", ms=1.2, color="k", label="equatorially trapped")
ax[0].plot(KK[wallmask], W[wallmask], ".", ms=1.2, color="tab:green", label="trapped at the walls")
kk = np.linspace(-6, 6, 400)
ax[0].plot(kk, C_WAVE * kk, "-", color="tab:red", lw=1.2, label="Kelvin, $\\omega = ck$")
ax[0].plot(kk, kk / 2 + np.sqrt(kk ** 2 / 4 + 1), "-", color="tab:blue", lw=1.2, label="Yanai")
ax[0].plot(kk, kk / 2 - np.sqrt(kk ** 2 / 4 + 1), "-", color="tab:blue", lw=1.2)
ax[0].set(xlabel=r"zonal wavenumber $k\,L_{eq}$", ylabel=r"frequency $\omega/\sqrt{\beta c}$", ylim=(-4, 4), xlim=(-6, 6),
          title="Rotating shallow water on the equatorial beta plane")
ax[0].legend(loc="lower right", fontsize=8)

k_show = 1.0
w, V = np.linalg.eigh(h_beta(k_show))
for target, lab, col in ((C_WAVE * k_show, "Kelvin", "tab:red"),
                         (k_show / 2 + np.sqrt(k_show ** 2 / 4 + 1), "Yanai", "tab:blue")):
    i = np.argmin(np.abs(w - target))
    vec = V[:, i] * np.exp(-1j * np.angle(V[np.argmax(np.abs(V[:NY])), i]))
    ax[1].plot(yc, vec[:NY].real / np.abs(vec[:NY]).max(), "-", color=col, label=f"{lab}: height $\\eta$")
    ax[1].plot(yf, vec[2 * NY:].imag / np.abs(vec[:NY]).max(), "--", color=col, label=f"{lab}: meridional $v$ (Im)")
ax[1].set(xlim=(-4, 4), xlabel=r"latitude coordinate $y/L_{eq}$", ylabel="amplitude (normalised)",
          title=f"Mode structure at $k L_{{eq}}$ = {k_show}")
ax[1].legend(fontsize=8)
fig.tight_layout()
fig.savefig(FIG / "equatorial_waves.png", dpi=150, bbox_inches="tight")
print("saved figures/equatorial_waves.png")
