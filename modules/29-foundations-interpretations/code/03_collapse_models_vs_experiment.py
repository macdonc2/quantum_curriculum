# %% [markdown]
# # Module 29, script 03: collapse-model predictions against experiment
#
# The continuous spontaneous localisation (CSL) model and the Diosi-Penrose (DP)
# model make definite predictions that differ from quantum mechanics. This script
# evaluates them for real systems and sets them against published experiments.

# %%
"""Collapse-model decoherence rates, heating and force noise, and experimental bounds.

Equations used (README numbering)
---------------------------------
(5.2)  GRW: each hit multiplies rho(x, x') by exp(-(x - x')^2 / 4 r_C^2).
(5.4)  CSL decoherence function for the centre of mass of a rigid body,
         Gamma(dx) = lam (4 pi)^{3/2} r_C^3 / m0^2
                     * Int d^3k/(2 pi)^3 exp(-k^2 r_C^2) |mu~(k)|^2 (1 - exp(i k.dx)).
(5.5)  Small-dx limit Gamma = Lambda dx^2.
(5.6)  Heating of any body of mass M: dE/dt = 3 lam hbar^2 M / (4 m0^2 r_C^2).
(5.8)  Diosi-Penrose: tau = hbar / E_Delta, E_Delta for homogeneous spheres.
(8.1)  CSL force noise on a cube of side L, density rho (LISA Pathfinder).

What it computes and checks
---------------------------
1. Gamma(dx) for a homogeneous sphere by numerical k-integration, checked
   against three analytic limits: point particle (R << r_C), large sphere and
   large separation, and the quadratic small-dx law.
2. The CSL heating rate per nucleon and per kilogram for GRW and Adler values.
3. The LISA Pathfinder bound on lambda at r_C = 100 nm from the 2016 relative
   acceleration noise 5.2 fm s^-2 Hz^-1/2 and the 1.928 kg test masses. It must
   reproduce the published value 2.96e-8 s^-1 (Helou et al. 2017) within 10 %.
   The finite-r_C cube formula is checked against its L >> r_C limit.
4. The X-ray bound of the Majorana Demonstrator (lam / r_C^2 < 0.494 s^-1 m^-2,
   coherent nuclear emission, white-noise CSL) as a line in (r_C, lam).
5. A rough interferometric bound from the 172 kDa sodium-cluster experiment
   (Pedalino et al., Nature 2026): Gamma(d) * t < 1 with d = 133 nm and
   t = 2L/v. This is an order-of-magnitude estimate made here, not the
   published analysis.
6. The DP energy E_Delta for two displaced homogeneous spheres: continuity at
   dx = 2R and the small-dx limit G M^2 dx^2 / (2 R^3); DP times for several
   systems.

What to expect
--------------
All assertions pass. Figures: figures/collapse_parameter_space.png and
figures/collapse_rates_vs_mass.png. Runtime a few seconds.
"""
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import constants as C
from scipy.integrate import quad
from scipy.special import erf

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)

hbar = C.hbar          # J s
G = C.G                # m^3 kg^-1 s^-2
m0 = C.atomic_mass     # kg, CSL reference mass (one atomic mass unit)

LAM_GRW, RC_GRW = 1e-16, 1e-7      # s^-1, m  (Ghirardi, Rimini, Weber 1986)
LAM_ADLER = 1e-8                   # s^-1 at r_C = 1e-7 m (Adler 2007), uncertain by 10^{+-2}


# %% [markdown]
# ## 1. CSL decoherence function for a homogeneous sphere, eq. (5.4)
#
# For a sphere the Fourier transform of the mass density is
# M * 3 j1(kR)/(kR), which depends only on |k|, so the angular integral gives
# sin(k dx)/(k dx). With u = k r_C the remaining radial integral is
# dimensionless.

# %%
def form_factor(x):
    """3 j1(x)/x for a homogeneous sphere (dimensionless); -> 1 as x -> 0."""
    x = np.asarray(x, dtype=float)
    out = np.ones_like(x)
    small = x < 1e-3
    xs = x[~small]
    out[~small] = 3.0 * (np.sin(xs) - xs * np.cos(xs)) / xs**3
    out[small] = 1.0 - x[small] ** 2 / 10.0
    return out


def sinc(x):
    """sin(x)/x with the removable singularity handled (dimensionless)."""
    x = np.asarray(x, dtype=float)
    return np.where(np.abs(x) < 1e-6, 1.0 - x**2 / 6.0, np.sin(x) / np.where(x == 0, 1, x))


def gamma_csl_sphere(dx, M, R, rC, lam):
    """CSL centre-of-mass decoherence rate (s^-1), eq. (5.4), homogeneous sphere.

    dx  : separation of the two branches (m)
    M   : mass (kg);  R : radius (m)
    rC  : CSL correlation length (m);  lam : CSL rate for one m0 (s^-1)
    """
    # Gamma = lam (4pi)^{3/2} rC^3 (M/m0)^2 /(2 pi^2) Int k^2 dk e^{-k^2 rC^2} F^2 (1 - sinc)
    # with u = k rC:  = lam (M/m0)^2 (4pi)^{3/2}/(2 pi^2) Int u^2 du e^{-u^2} F(uR/rC)^2 (1 - sinc(u dx/rC))
    a, b = R / rC, dx / rC

    def integrand(u):
        return u**2 * np.exp(-u**2) * form_factor(u * a) ** 2 * (1.0 - sinc(u * b))

    # the integrand is confined to u < ~6 by the Gaussian; split for oscillations
    pts = np.linspace(0, 8, 41)
    val = sum(quad(integrand, pts[i], pts[i + 1], limit=200)[0] for i in range(len(pts) - 1))
    return lam * (M / m0) ** 2 * (4 * np.pi) ** 1.5 / (2 * np.pi**2) * val


def Lambda_csl_sphere(M, R, rC, lam):
    """Small-dx localisation constant Lambda (m^-2 s^-1), eq. (5.5), sphere."""
    a = R / rC
    # 1 - sinc(x) -> x^2/6 ; Gamma -> Lambda dx^2
    val = quad(lambda u: u**4 * np.exp(-u**2) * form_factor(u * a) ** 2 / 6.0, 0, 10, limit=200)[0]
    return lam * (M / m0) ** 2 * (4 * np.pi) ** 1.5 / (2 * np.pi**2) * val / rC**2


# Check 1a: point particle, Gamma = lam (M/m0)^2 (1 - exp(-dx^2/4rC^2))  [eq. (5.2) amplified]
M_test, R_test = 1e5 * m0, 1e-10
for dx in [3e-8, 1e-7, 3e-7, 1e-6]:
    num = gamma_csl_sphere(dx, M_test, R_test, RC_GRW, LAM_GRW)
    ana = LAM_GRW * (M_test / m0) ** 2 * (1 - np.exp(-dx**2 / (4 * RC_GRW**2)))
    print(f"point-particle limit dx={dx:.0e} m: numeric {num:.4e}  analytic {ana:.4e} s^-1")
    assert abs(num / ana - 1) < 1e-3

# Check 1b: large sphere (R >> rC), dx >> R: Gamma -> lam (4pi)^{3/2} rC^3 rho M / m0^2
rho_si = 2200.0                         # kg m^-3, fused silica
R_big = 2e-6                            # m
M_big = 4 / 3 * np.pi * R_big**3 * rho_si
num = gamma_csl_sphere(50 * R_big, M_big, R_big, RC_GRW, LAM_GRW)
ana = LAM_GRW * (4 * np.pi) ** 1.5 * RC_GRW**3 * rho_si * M_big / m0**2
# Leading surface correction: the Gaussian kernel e^{-k^2 rC^2} has variance 2 rC^2 per axis in
# real space, and the overlap of a half-space with its smeared self loses rC/sqrt(pi) per unit
# area, so the ratio is 1 - (A/V) rC/sqrt(pi) = 1 - 3 rC/(sqrt(pi) R).
corr = 1 - 3 * RC_GRW / (np.sqrt(np.pi) * R_big)
print(f"large-sphere limit: numeric {num:.4e}  analytic {ana:.4e} s^-1  "
      f"(ratio {num/ana:.4f}; with surface correction {corr:.4f})")
assert abs(num / (ana * corr) - 1) < 0.01

# Check 1c: quadratic law at small dx
Lam = Lambda_csl_sphere(M_big, R_big, RC_GRW, LAM_GRW)
num = gamma_csl_sphere(1e-9, M_big, R_big, RC_GRW, LAM_GRW)
print(f"small-dx law: Gamma(1 nm) = {num:.4e}, Lambda dx^2 = {Lam*1e-18:.4e} s^-1")
assert abs(num / (Lam * 1e-18) - 1) < 1e-3
# Point-particle Lambda = lam (M/m0)^2 / (4 rC^2)
Lam_pt = Lambda_csl_sphere(M_test, R_test, RC_GRW, LAM_GRW)
assert abs(Lam_pt / (LAM_GRW * (M_test / m0) ** 2 / (4 * RC_GRW**2)) - 1) < 1e-4

# %% [markdown]
# ## 2. Heating, eq. (5.6)

# %%
def heating_rate(M, rC, lam):
    """CSL energy increase (W) of a body of mass M (kg), eq. (5.6)."""
    return 3 * lam * hbar**2 * M / (4 * m0**2 * rC**2)


for name, lam in [("GRW", LAM_GRW), ("Adler", LAM_ADLER)]:
    per_nucleon = heating_rate(m0, RC_GRW, lam)
    per_kg = heating_rate(1.0, RC_GRW, lam)
    print(f"{name}: dE/dt = {per_nucleon:.2e} W per nucleon = {per_kg:.2e} W/kg")
# Single nucleon, GRW: 3 lam hbar^2 /(4 m0 rC^2)
# Independent route: per axis d<p^2>/dt = 2 hbar^2 Lambda with Lambda = lam/(4 rC^2) for one nucleon,
# so dE/dt = 3 * 2 hbar^2 Lambda / (2 m0).
alt = 3 * 2 * hbar**2 * (LAM_GRW / (4 * RC_GRW**2)) / (2 * m0)
assert abs(heating_rate(m0, RC_GRW, LAM_GRW) / alt - 1) < 1e-12
year = 3.156e7  # s
# temperature rise per year of a solid with heat capacity ~ 3 k_B per atom of mass A m0 (Dulong-Petit)
for A in [12, 28, 197]:
    dT = heating_rate(A * m0, RC_GRW, LAM_GRW) * year / (3 * C.k)
    print(f"  GRW heating of a solid, atomic mass {A}: dT/dt = {dT:.1e} K per year")

# %% [markdown]
# ## 3. LISA Pathfinder bound, eq. (8.1)
#
# The force on a cube of side L from CSL noise along x has two-sided spectral
# density 2 hbar^2 Lambda, i.e. one-sided S_F = 4 hbar^2 Lambda. Two independent
# test masses: the relative-acceleration one-sided PSD is twice the single-mass one.

# %%
def f_side(L, rC):
    """Int dk/2pi e^{-k^2 rC^2} [2 sin(kL/2)/k]^2 (m), closed form."""
    return L * erf(L / (2 * rC)) + 2 * rC / np.sqrt(np.pi) * (np.exp(-L**2 / (4 * rC**2)) - 1)


def f_side_numeric(L, rC):
    g = lambda k: np.exp(-k**2 * rC**2) * (2 * np.sin(k * L / 2) / k) ** 2 / (2 * np.pi)
    kmax = 8 / rC
    edges = np.linspace(1e-30, kmax, 4001)
    return 2 * sum(quad(g, edges[i], edges[i + 1])[0] for i in range(len(edges) - 1))


def Lambda_cube(L, rho, rC, lam):
    """CSL Lambda (m^-2 s^-1) for x-motion of a homogeneous cube, eq. (8.1)."""
    Ix = (1 - np.exp(-L**2 / (4 * rC**2))) / (np.sqrt(np.pi) * rC)   # m^-1
    return lam * (4 * np.pi) ** 1.5 * rC**3 * rho**2 / (2 * m0**2) * Ix * f_side(L, rC) ** 2


# closed form of the side integral against quadrature (small L/rC so quadrature is easy)
for L_, r_ in [(3e-7, 1e-7), (1e-6, 1e-6)]:
    a_, b_ = f_side(L_, r_), f_side_numeric(L_, r_)
    assert abs(a_ / b_ - 1) < 1e-4, (a_, b_)

M_LPF = 1.928                 # kg, Au-Pt test mass
L_LPF = 0.046                 # m, cube side
rho_LPF = M_LPF / L_LPF**3    # kg m^-3
Sa_rel = (5.2e-15) ** 2       # m^2 s^-4 Hz^-1, one-sided, relative acceleration (Armano et al. 2016)
Sa_single = Sa_rel / 2        # one test mass


def lpf_bound(rC):
    Lam1 = Lambda_cube(L_LPF, rho_LPF, rC, 1.0)      # Lambda per unit lambda
    return M_LPF**2 * Sa_single / (4 * hbar**2 * Lam1)


lam_lpf = lpf_bound(1e-7)
lam_lpf_closed = Sa_single * L_LPF**4 * m0**2 / (16 * np.pi * hbar**2 * (1e-7) ** 2)
print(f"LISA Pathfinder: lambda < {lam_lpf:.3e} s^-1 at r_C = 100 nm "
      f"(L>>r_C closed form {lam_lpf_closed:.3e}; published 2.96e-8)")
assert abs(lam_lpf / lam_lpf_closed - 1) < 1e-4
assert abs(lam_lpf / 2.96e-8 - 1) < 0.10

# %% [markdown]
# ## 4. Majorana X-ray bound and 5. a rough interferometric bound

# %%
def majorana_bound(rC):
    """lam < 0.494 rC^2 (s^-1, rC in m): coherent nuclear emission, white CSL (Arnquist et al. 2022)."""
    return 0.494 * rC**2


# Sodium clusters, Pedalino et al. (Nature 649, 866, 2026)
M_cl = 172e3 * m0             # kg
rho_Na = 968.0                # kg m^-3
R_cl = (3 * M_cl / (4 * np.pi * rho_Na)) ** (1 / 3)   # m
d_gr = 133e-9                 # m, grating period (taken as the branch separation)
L_gr = 0.983                  # m, grating separation
v_cl = 160.0                  # m/s
t_cl = 2 * L_gr / v_cl        # s, time from first to third grating
lam_dB = C.h / (M_cl * v_cl)
print(f"Na cluster: R = {R_cl*1e9:.2f} nm, lambda_dB = {lam_dB*1e15:.1f} fm, "
      f"Talbot length d^2/lambda = {d_gr**2/lam_dB:.2f} m, t = {t_cl*1e3:.1f} ms")


def interf_bound(rC):
    return 1.0 / (t_cl * gamma_csl_sphere(d_gr, M_cl, R_cl, rC, 1.0))


lam_int = interf_bound(1e-7)
print(f"rough interferometric bound at r_C = 100 nm: lambda < {lam_int:.1e} s^-1")
print(f"Majorana X-ray bound at r_C = 100 nm: lambda < {majorana_bound(1e-7):.1e} s^-1")
assert 1e-9 < lam_int < 1e-7

# %% [markdown]
# ## 6. Diosi-Penrose, eqs. (5.7)-(5.8)

# %%
def E_DP_spheres(dx, M, R):
    """DP gravitational self-energy difference (J) for two homogeneous spheres displaced by dx."""
    s = dx / R
    if s <= 2:
        return G * M**2 / R * (s**2 / 2 - 3 * s**3 / 16 + s**5 / 160)
    return G * M**2 * (6 / (5 * R) - 1 / dx)


M1, R1 = 1e-15, 1e-6
assert abs(E_DP_spheres(2 * R1 * (1 - 1e-12), M1, R1) / E_DP_spheres(2 * R1 * (1 + 1e-12), M1, R1) - 1) < 1e-9
assert abs(E_DP_spheres(1e-4 * R1, M1, R1) / (G * M1**2 * (1e-4 * R1) ** 2 / (2 * R1**3)) - 1) < 1e-3

systems = [
    ("C60 (Arndt 1999)", 720 * m0, 0.5e-9, 100e-9),
    ("Na cluster 172 kDa", M_cl, R_cl, d_gr),
    ("silica sphere R=1 um, dx=R", 4 / 3 * np.pi * (1e-6) ** 3 * rho_si, 1e-6, 1e-6),
]
for name, M, R, dx in systems:
    tau = hbar / E_DP_spheres(dx, M, R)
    print(f"DP time, {name}: {tau:.2e} s")

# %% [markdown]
# ## Figures

# %%
rC_grid = np.logspace(-8, -4, 60)   # m; below ~10 nm the homogeneous-density model of the bodies fails
lpf = np.array([lpf_bound(r) for r in rC_grid])
interf = np.array([interf_bound(r) for r in rC_grid])
maj = majorana_bound(rC_grid)

fig, ax = plt.subplots(figsize=(6.4, 4.8))
ax.fill_between(rC_grid, lpf, 1e2, color="tab:blue", alpha=0.25, label="LISA Pathfinder 2016 (force noise)")
ax.fill_between(rC_grid, maj, 1e2, color="tab:red", alpha=0.15, label="Majorana X-rays (white CSL only)")
ax.plot(rC_grid, interf, "k--", lw=1.2, label="172 kDa interferometry (rough estimate here)")
ax.plot([RC_GRW], [LAM_GRW], "o", color="tab:green", ms=7, label="GRW 1986 values")
ax.errorbar([1e-7, 1e-6], [1e-8, 1e-6], yerr=[[1e-8 * 0.99, 1e-6 * 0.99], [99e-8, 99e-6]],
            fmt="s", color="tab:purple", capsize=3, label="Adler 2007 (factor 100 band)")
ax.set_xscale("log"); ax.set_yscale("log")
ax.set_xlim(1e-8, 1e-4); ax.set_ylim(1e-20, 1e2)
ax.set_xlabel(r"$r_C$ (m)"); ax.set_ylabel(r"$\lambda$ (s$^{-1}$)")
ax.set_title("CSL parameter space: shaded regions excluded")
ax.legend(fontsize=7, loc="lower right")
fig.savefig(FIG / "collapse_parameter_space.png", dpi=150, bbox_inches="tight")
plt.close(fig)

# Decoherence rates versus mass, dx = 100 nm, density 2200 kg/m^3 (silica-like)
masses_u = np.logspace(2, 12, 41)
dx_fix = 100e-9
g_grw, g_adler, g_dp = [], [], []
for mu in masses_u:
    M = mu * m0
    R = (3 * M / (4 * np.pi * rho_si)) ** (1 / 3)
    g = gamma_csl_sphere(dx_fix, M, R, RC_GRW, 1.0)
    g_grw.append(g * LAM_GRW); g_adler.append(g * LAM_ADLER)
    g_dp.append(E_DP_spheres(dx_fix, M, R) / hbar)
fig, ax = plt.subplots(figsize=(6.4, 4.6))
ax.loglog(masses_u, g_grw, label="CSL, GRW values")
ax.loglog(masses_u, g_adler, label="CSL, Adler value")
ax.loglog(masses_u, g_dp, label="Diosi-Penrose, homogeneous sphere")
for mu, lab in [(720, "C60\n1999"), (2.5e4, "25 kDa\n2019"), (1.72e5, "172 kDa\n2026")]:
    ax.axvline(mu, color="grey", lw=0.8, ls=":")
    ax.text(mu * 1.15, 1e-20, lab, fontsize=7)
ax.axhline(1 / t_cl, color="k", lw=0.8, ls="--")
ax.text(1e2 * 1.3, 1 / t_cl * 2, "1 / (time in 2026 interferometer)", fontsize=7)
ax.set_xlabel("mass (u)"); ax.set_ylabel(r"decoherence rate (s$^{-1}$) for $\Delta x$ = 100 nm")
ax.set_ylim(1e-24, 1e8)
ax.legend(fontsize=8)
fig.savefig(FIG / "collapse_rates_vs_mass.png", dpi=150, bbox_inches="tight")
plt.close(fig)
print("figures written; all checks passed")
