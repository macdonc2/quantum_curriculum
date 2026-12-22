# %% [markdown]
# # Module 30, script 04: an atom-gravimeter survey over a karst cavity, and its inversion
#
# Capstone starter code (README Section 11, Capstone A). A field atom gravimeter
# occupies a grid of stations above an air-filled cavity in limestone. The noise
# model is built from the instrument physics of Module 17: white noise from
# vibration and projection noise averaged over the occupation time, a station
# height error, and a tidal-correction residual. There is no instrument drift,
# which is the property that distinguishes an atom gravimeter from a spring meter.
# The data are then inverted three ways.

# %%
"""Forward-model and invert a microgravity survey made with an atom gravimeter.

What it computes
----------------
1. The vertical gravity anomaly of a uniform sphere (README eq. 9.1) on a
   21 x 21 station grid, and checks it against direct numerical integration over
   the sphere's volume (the shell theorem says they agree outside the sphere).
2. Gauss's theorem for the anomaly (eq. 9.3): the integral of delta g over a
   disc of radius A centred above a point mass M at depth z equals
   2 pi G M [1 - z / sqrt(A^2 + z^2)]. Checked by quadrature, and then used to
   estimate the cavity's mass deficit from the noisy gridded data.
3. Synthetic data with the noise model of eq. (9.4): white noise
   sigma_1 / sqrt(tau_occ) with sigma_1 = 50 microGal per root hertz, a height
   error of 1 mm (0.31 microGal), and a 1 microGal tidal residual.
4. A four-parameter nonlinear least-squares fit (x0, y0, z0, M). The covariance
   (J^T C_d^-1 J)^-1 is the Cramer-Rao bound (Module 17, Section 1.1); a Monte
   Carlo over 200 noise realisations must reproduce its standard deviations to
   within 20 per cent.
5. A linear voxel inversion with depth weighting and Tikhonov regularisation
   (Li and Oldenburg 1998), with the trade-off parameter chosen by the
   discrepancy principle, chi^2 = N. The assertion checks that the chosen model
   meets chi^2 = N to 2 per cent.

Units: SI throughout, gravity anomalies reported in microGal (1e-8 m/s^2).

What to expect
--------------
All assertions pass in a few seconds. figures/gravimeter_survey_inversion.png:
(a) the noisy anomaly map, (b) the residual after the parametric fit,
(c) a vertical section through the voxel inversion with the true cavity outline,
(d) the Monte Carlo scatter of the fitted depth and mass against the Cramer-Rao
ellipse.
"""
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import constants as C
from scipy.optimize import least_squares

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)
rng = np.random.default_rng(3004)

G = C.G            # gravitational constant, m^3 kg^-1 s^-2
uGal = 1e-8        # one microGal, m/s^2

# %% [markdown]
# ## 1. The target and its anomaly

# %%
a_cav = 10.0               # cavity radius, m
z_cav = 40.0               # depth of cavity centre below the survey plane, m
x_cav, y_cav = 12.0, -7.0  # horizontal position of the centre, m
drho = -2400.0             # density contrast: air in limestone of 2400 kg/m^3, kg/m^3
M_cav = 4.0 / 3.0 * np.pi * a_cav**3 * drho  # anomalous mass, kg (negative)


def dg_point(x, y, x0, y0, z0, M):
    """Vertical gravity anomaly (positive down) of a point mass M at depth z0, m/s^2."""
    r2 = (x - x0) ** 2 + (y - y0) ** 2 + z0**2
    return G * M * z0 / r2**1.5


# Station grid: 21 x 21 at 10 m spacing
spacing = 10.0                              # station spacing, m
xs = np.arange(-100.0, 100.0 + 1e-9, spacing)
X, Y = np.meshgrid(xs, xs)
x_st, y_st = X.ravel(), Y.ravel()
N = x_st.size

dg_true = dg_point(x_st, y_st, x_cav, y_cav, z_cav, M_cav)

# Check 1: brute-force volume integration over the sphere at a few stations
nq = 60
u = (np.arange(nq) + 0.5) / nq * 2 - 1      # midpoint grid on [-1, 1]
UX, UY, UZ = np.meshgrid(u, u, u, indexing="ij")
inside = UX**2 + UY**2 + UZ**2 <= 1.0
dV = (2 * a_cav / nq) ** 3                   # voxel volume, m^3
px = x_cav + a_cav * UX[inside]
py = y_cav + a_cav * UY[inside]
pz = z_cav + a_cav * UZ[inside]
dm = drho * dV                               # mass per quadrature voxel, kg
for k in [0, N // 2, N // 2 + 3, N - 1]:
    num = np.sum(G * dm * pz / ((x_st[k] - px) ** 2 + (y_st[k] - py) ** 2 + pz**2) ** 1.5)
    # The quadrature mass differs slightly from the exact sphere mass; compare per unit mass
    num *= M_cav / (dm * inside.sum())
    rel = abs(num - dg_true[k]) / abs(dg_true[k])
    assert rel < 2e-3, rel
print(f"Peak anomaly {dg_true.min() / uGal:.1f} microGal; anomalous mass {M_cav:.3e} kg")
print("Sphere = point mass outside the sphere: checked by volume quadrature (< 0.2 %)")

# %% [markdown]
# ## 2. Gauss's theorem for the gravity anomaly

# %%


def gauss_disc(Mass, z0, A):
    """Integral of dg_point over a disc of radius A centred above the mass, m^3 s^-2."""
    return 2 * np.pi * G * Mass * (1 - z0 / np.sqrt(A**2 + z0**2))


A_disc = 300.0
r = np.linspace(0, A_disc, 20001)
integrand = dg_point(r, 0.0, 0.0, 0.0, z_cav, M_cav) * 2 * np.pi * r
num = np.trapezoid(integrand, r)
ana = gauss_disc(M_cav, z_cav, A_disc)
assert abs(num - ana) / abs(ana) < 1e-6
print(f"Gauss disc integral: numerical {num:.6e}, analytic {ana:.6e} (m^3 s^-2)")
frac = 1 - z_cav / np.sqrt(A_disc**2 + z_cav**2)
print(f"  A {A_disc:.0f} m disc captures {100 * frac:.1f} % of 2 pi G M")

# %% [markdown]
# ## 3. Synthetic survey with an atom-gravimeter noise model

# %%
sigma_1 = 50.0 * uGal    # white-noise level, m/s^2 per root hertz (field instrument, quiet site)
tau_occ = 300.0          # occupation time per station, s
sigma_h = 1.0e-3         # station height error, m
grad_fa = 3.086e-6       # free-air gradient, s^-2
sigma_tide = 1.0 * uGal  # residual after tidal and pressure correction, m/s^2

sigma_white = sigma_1 / np.sqrt(tau_occ)
sigma_height = grad_fa * sigma_h
sigma_tot = np.sqrt(sigma_white**2 + sigma_height**2 + sigma_tide**2)
print(f"Per-station noise: white {sigma_white / uGal:.2f}, height {sigma_height / uGal:.2f}, "
      f"tide {sigma_tide / uGal:.2f} -> total {sigma_tot / uGal:.2f} microGal")
print(f"Survey time: {N} stations x {tau_occ / 60:.0f} min = {N * tau_occ / 3600:.1f} h of occupation")


def survey(rng):
    return dg_true + sigma_tot * rng.standard_normal(N)


d_obs = survey(rng)
snr_peak = abs(dg_true).max() / sigma_tot
print(f"Peak signal-to-noise per station: {snr_peak:.1f}")

# %% [markdown]
# ## 4. Parametric fit and the Cramer-Rao bound

# %%


def resid(p, d):
    x0, y0, z0, Mm = p
    return (dg_point(x_st, y_st, x0, y0, z0, Mm * 1e6) - d) / sigma_tot


p0 = np.array([0.0, 0.0, 30.0, -5.0])  # starting guess; mass in units of 1e6 kg
fit = least_squares(resid, p0, args=(d_obs,), x_scale=[10, 10, 10, 1])
J = fit.jac
cov = np.linalg.inv(J.T @ J)
sd_cr = np.sqrt(np.diag(cov))
chi2 = np.sum(fit.fun**2)
print(f"Fit: x0={fit.x[0]:.2f}, y0={fit.x[1]:.2f}, z0={fit.x[2]:.2f} m, M={fit.x[3]:.3f}e6 kg; "
      f"chi2/N = {chi2 / N:.3f}")
print(f"Cramer-Rao standard deviations: {sd_cr[0]:.2f}, {sd_cr[1]:.2f}, {sd_cr[2]:.2f} m, "
      f"{sd_cr[3]:.3f}e6 kg")

n_mc = 200
P = np.empty((n_mc, 4))
for i in range(n_mc):
    f = least_squares(resid, fit.x, args=(survey(rng),), x_scale=[10, 10, 10, 1])
    P[i] = f.x
sd_mc = P.std(axis=0, ddof=1)
print("Monte Carlo standard deviations: " + ", ".join(f"{s:.3f}" for s in sd_mc))
assert np.all(np.abs(sd_mc / sd_cr - 1) < 0.2), sd_mc / sd_cr
print("Monte Carlo scatter agrees with the Cramer-Rao bound to 20 %")

# Depth-mass correlation: the classic gravity ambiguity, here resolved by the
# shape of the anomaly
rho_zM = cov[2, 3] / (sd_cr[2] * sd_cr[3])
print(f"Correlation of depth and mass in the fit: {rho_zM:.2f}")

# Gauss's theorem on the gridded data: sum * cell area, corrected for the finite
# square. The fraction of 2 pi G M the square captures depends on the source depth,
# taken here from the parametric fit (a source-independent alternative is to
# extend the grid until the correction is negligible).
cell = spacing**2
S_obs = d_obs.sum() * cell
frac_square = (dg_point(x_st, y_st, fit.x[0], fit.x[1], fit.x[2], 1.0).sum() * cell) / (2 * np.pi * G)
M_gauss = S_obs / (2 * np.pi * G * frac_square)
sig_M_gauss = sigma_tot * np.sqrt(N) * cell / (2 * np.pi * G * frac_square)
print(f"Gauss's-theorem mass from the data: {M_gauss:.3e} +/- {sig_M_gauss:.1e} kg "
      f"(true {M_cav:.3e}; the square captures {100 * frac_square:.1f} %)")
assert abs(M_gauss - M_cav) < 4 * sig_M_gauss

# %% [markdown]
# ## 5. Voxel inversion with depth weighting and the discrepancy principle

# %%
h = 10.0                                   # voxel size, m
vx = np.arange(-95.0, 95.0 + 1e-9, h)      # voxel centres, m
vz = np.arange(5.0, 95.0 + 1e-9, h)        # voxel centre depths, m
VX, VY, VZ = np.meshgrid(vx, vx, vz, indexing="ij")
cx, cy, cz = VX.ravel(), VY.ravel(), VZ.ravel()
Mvox = cx.size
# Sensitivity of each datum to the density of each voxel (point-mass approximation), m^3 s^-2 / (kg/m^3)
Gm = G * h**3 * cz[None, :] / ((x_st[:, None] - cx[None, :]) ** 2
                              + (y_st[:, None] - cy[None, :]) ** 2 + cz[None, :] ** 2) ** 1.5
Gw = Gm / sigma_tot                        # noise-weighted kernel
dw = d_obs / sigma_tot
z_ref = h / 2
beta = 2.0
wz2 = (cz + z_ref) ** (-beta)              # depth weighting squared (Li and Oldenburg)
Dinv = 1.0 / wz2                           # inverse of the diagonal model-norm matrix
K = (Gw * Dinv[None, :]) @ Gw.T            # data-space Gram matrix, N x N


def model_for(lam):
    alpha = np.linalg.solve(K + lam * np.eye(N), dw)
    return Dinv * (Gw.T @ alpha)


def misfit(lam):
    m = model_for(lam)
    return np.sum((Gw @ m - dw) ** 2)


lo, hi = -6.0, 6.0                          # bracket in log10(lambda)
for _ in range(60):
    mid = 0.5 * (lo + hi)
    if misfit(10**mid) > N:
        hi = mid
    else:
        lo = mid
lam = 10 ** (0.5 * (lo + hi))
m_rec = model_for(lam)
chi2_rec = misfit(lam)
print(f"Tikhonov: lambda = {lam:.3g}, chi2 = {chi2_rec:.1f} for N = {N}")
assert abs(chi2_rec / N - 1) < 0.02
M_rec = m_rec.sum() * h**3
print(f"Total anomalous mass in the recovered model: {M_rec:.3e} kg (true {M_cav:.3e})")
iz_peak = np.unravel_index(np.argmin(m_rec), (vx.size, vx.size, vz.size))
print(f"Most negative voxel at x={vx[iz_peak[0]]:.0f}, y={vx[iz_peak[1]]:.0f}, z={vz[iz_peak[2]]:.0f} m")

# %% [markdown]
# ## 6. Figure

# %%
fig, ax = plt.subplots(2, 2, figsize=(11, 9))
ext = [xs[0] - 5, xs[-1] + 5, xs[0] - 5, xs[-1] + 5]
im = ax[0, 0].imshow(d_obs.reshape(X.shape) / uGal, origin="lower", extent=ext, cmap="RdBu_r",
                     vmin=-45, vmax=45)
ax[0, 0].plot(x_cav, y_cav, "k+", ms=12)
ax[0, 0].set_title(f"(a) observed anomaly, {tau_occ / 60:.0f} min per station")
ax[0, 0].set_xlabel("x (m)")
ax[0, 0].set_ylabel("y (m)")
plt.colorbar(im, ax=ax[0, 0], label="microGal")

res = (d_obs - dg_point(x_st, y_st, fit.x[0], fit.x[1], fit.x[2], fit.x[3] * 1e6)) / uGal
im = ax[0, 1].imshow(res.reshape(X.shape), origin="lower", extent=ext, cmap="RdBu_r", vmin=-8, vmax=8)
ax[0, 1].set_title(f"(b) residual after sphere fit, chi2/N = {chi2 / N:.2f}")
ax[0, 1].set_xlabel("x (m)")
plt.colorbar(im, ax=ax[0, 1], label="microGal")

iy = np.argmin(abs(vx - y_cav))
sec = m_rec.reshape(VX.shape)[:, iy, :].T
im = ax[1, 0].imshow(sec, origin="upper", extent=[vx[0] - 5, vx[-1] + 5, vz[-1] + 5, 0],
                     cmap="RdBu_r", vmin=-abs(sec).max(), vmax=abs(sec).max(), aspect="auto")
th = np.linspace(0, 2 * np.pi, 200)
ax[1, 0].plot(x_cav + a_cav * np.cos(th), z_cav + a_cav * np.sin(th), "k-")
ax[1, 0].set_title(f"(c) depth-weighted Tikhonov model, section y = {vx[iy]:.0f} m")
ax[1, 0].set_xlabel("x (m)")
ax[1, 0].set_ylabel("depth (m)")
plt.colorbar(im, ax=ax[1, 0], label="density contrast (kg/m$^3$)")

ax[1, 1].plot(P[:, 2], P[:, 3], ".", ms=4, alpha=0.6, label="Monte Carlo fits")
c2 = cov[np.ix_([2, 3], [2, 3])]
w, V = np.linalg.eigh(c2)
ell = (V @ (np.sqrt(w)[:, None] * np.vstack([np.cos(th), np.sin(th)]))) * np.sqrt(5.991)
ax[1, 1].plot(z_cav + ell[0], M_cav / 1e6 + ell[1], "k-", label="Cramer-Rao 95 % ellipse about truth")
ax[1, 1].plot(z_cav, M_cav / 1e6, "r*", ms=12, label="truth")
ax[1, 1].set_xlabel("depth of centre (m)")
ax[1, 1].set_ylabel("anomalous mass (10$^6$ kg)")
ax[1, 1].set_title("(d) depth-mass trade-off")
ax[1, 1].legend(fontsize=8)
fig.tight_layout()
fig.savefig(FIG / "gravimeter_survey_inversion.png", dpi=150, bbox_inches="tight")
print("Saved figures/gravimeter_survey_inversion.png")
