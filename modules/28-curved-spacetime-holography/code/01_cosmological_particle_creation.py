"""Module 28, script 01: particle creation by an expanding universe.

What the script computes
------------------------
1. The exactly solvable "tanh universe" (Bernard and Duncan 1977; Birrell and Davies, section 3.4).
   A conformally coupled scalar of mass m in a spatially flat FRW universe with conformal scale
   factor a(eta)^2 = A + B tanh(rho*eta).  With phi = chi/a each Fourier mode obeys (README eq. 2.8)

       chi_k'' + [k^2 + m^2 a(eta)^2] chi_k = 0 .

   The script integrates this ODE from the in-region (eta -> -inf), starting in the positive-
   frequency in-mode, reads off the Bogoliubov coefficients in the out-region, and compares
   |beta_k|^2 with the exact result (README eq. 2.9)

       |beta_k|^2 = sinh^2(pi w_-/rho) / [sinh(pi w_in/rho) sinh(pi w_out/rho)],
       w_in = sqrt(k^2 + m^2 (A-B)),  w_out = sqrt(k^2 + m^2 (A+B)),  w_- = (w_out - w_in)/2.

   It also checks the normalisation |alpha|^2 - |beta|^2 = 1 and the sudden limit
   |beta|^2 -> (w_out - w_in)^2 / (4 w_in w_out).

2. Quantum fluctuations in de Sitter space (inflation).  A minimally coupled scalar of mass m,
   with a = -1/(H eta), has chi'' + [k^2 - (nu^2 - 1/4)/eta^2] chi = 0, nu^2 = 9/4 - m^2/H^2
   (README eq. 6.1).  Starting in the Bunch-Davies vacuum deep inside the horizon, the script
   integrates to far outside it and checks
     (a) the massless power spectrum  Delta_phi^2 = (H/2 pi)^2 (1 + k^2 eta^2)  (README eq. 6.2);
     (b) the spectral tilt d ln Delta^2 / d ln k = 3 - 2 nu for a light field;
     (c) the occupation number relative to instantaneous Minkowski modes, |beta_k|^2 = 1/(4 k^4 eta^4),
         which grows as a^4 once the mode leaves the horizon (squeezing).

Units: natural units hbar = c = 1.  Part 1 measures everything in units of the mass m (m = 1);
part 2 in units of the Hubble rate H (H = 1).  Conformal time eta and comoving wavenumber k.

Expect: all assertions pass in a few seconds; figure figures/cosmological_particle_creation.png.

Run from the repository root:
  .venv/bin/python modules/28-curved-spacetime-holography/code/01_cosmological_particle_creation.py
"""
# %%
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import solve_ivp

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)

# %% [markdown]
# ## Part 1: the tanh universe
#
# Integrate the complex mode function as four real ODEs.  The in-mode is
# chi = exp(-i w_in eta)/sqrt(2 w_in) at eta -> -infinity.  At late times write
# chi = [alpha exp(-i w eta) + beta exp(+i w eta)]/sqrt(2 w), so
# alpha = sqrt(w/2) exp(+i w eta) (chi + i chi'/w),  beta = sqrt(w/2) exp(-i w eta) (chi - i chi'/w).

# %%
m = 1.0  # field mass (unit of energy)
A, B = 2.0, 1.0  # a^2 goes from A-B = 1 to A+B = 3 (dimensionless); volume grows by 3^(3/2)


def bogoliubov_tanh(k, rho):
    """Numerical (alpha, beta) for comoving wavenumber k and expansion rate rho (units of m)."""
    w_in = np.sqrt(k**2 + m**2 * (A - B))
    w_out = np.sqrt(k**2 + m**2 * (A + B))
    eta0 = 22.0 / rho  # tanh is saturated to e^-44 at |eta| = eta0
    chi0 = np.exp(-1j * w_in * (-eta0)) / np.sqrt(2 * w_in)
    dchi0 = -1j * w_in * chi0

    def rhs(eta, y):
        chi = y[0] + 1j * y[1]
        w2 = k**2 + m**2 * (A + B * np.tanh(rho * eta))
        dd = -w2 * chi
        return [y[2], y[3], dd.real, dd.imag]

    sol = solve_ivp(rhs, (-eta0, eta0), [chi0.real, chi0.imag, dchi0.real, dchi0.imag],
                    method="DOP853", rtol=1e-11, atol=1e-13)
    chi = sol.y[0, -1] + 1j * sol.y[1, -1]
    dchi = sol.y[2, -1] + 1j * sol.y[3, -1]
    eta = sol.t[-1]
    alpha = np.sqrt(w_out / 2) * np.exp(1j * w_out * eta) * (chi + 1j * dchi / w_out)
    beta = np.sqrt(w_out / 2) * np.exp(-1j * w_out * eta) * (chi - 1j * dchi / w_out)
    return alpha, beta


def beta2_exact(k, rho):
    """Exact |beta_k|^2 for the tanh universe (README eq. 2.9)."""
    w_in = np.sqrt(k**2 + m**2 * (A - B))
    w_out = np.sqrt(k**2 + m**2 * (A + B))
    wm = 0.5 * (w_out - w_in)
    return np.sinh(np.pi * wm / rho) ** 2 / (np.sinh(np.pi * w_in / rho) * np.sinh(np.pi * w_out / rho))


ks = np.linspace(0.05, 3.0, 25)  # comoving wavenumbers (units of m)
rhos = [0.5, 1.0, 3.0, 30.0]  # expansion rates (units of m)
print("Part 1: tanh universe, |beta_k|^2 numerical vs exact")
worst = 0.0
results = {}
for rho in rhos:
    num = []
    for k in ks:
        al, be = bogoliubov_tanh(k, rho)
        norm = abs(al) ** 2 - abs(be) ** 2
        assert abs(norm - 1) < 1e-7, f"normalisation |a|^2-|b|^2 = {norm}"
        num.append(abs(be) ** 2)
    num = np.array(num)
    ex = beta2_exact(ks, rho)
    big = ex > 1e-12  # relative error where |beta|^2 is resolvable, absolute error elsewhere
    rel = max(np.max(np.abs(num[big] - ex[big]) / ex[big]), np.max(np.abs(num[~big] - ex[~big]), initial=0) / 1e-12)
    worst = max(worst, rel)
    results[rho] = (num, ex)
    print(f"  rho = {rho:5.1f}:  |beta|^2 at k=0.05: num {num[0]:.6e}  exact {ex[0]:.6e};  max rel. error {rel:.1e}")
assert worst < 1e-5, worst

# Sudden limit: rho -> infinity gives |beta|^2 = (w_out - w_in)^2/(4 w_in w_out)
k = 0.5
w_in, w_out = np.sqrt(k**2 + m**2 * (A - B)), np.sqrt(k**2 + m**2 * (A + B))
sudden = (w_out - w_in) ** 2 / (4 * w_in * w_out)
print(f"  sudden limit at k = 0.5: exact formula at rho=1e4 {beta2_exact(k, 1e4):.6e}, sudden {sudden:.6e}")
assert abs(beta2_exact(k, 1e4) / sudden - 1) < 1e-3
# Adiabatic limit: rho -> 0 gives |beta|^2 ~ exp(-2 pi w_in / rho)
rho = 0.1
print(f"  adiabatic limit at k = 0.5, rho = 0.1: ln|beta|^2 = {np.log(beta2_exact(k, rho)):.3f}, "
      f"-2 pi w_in/rho = {-2*np.pi*w_in/rho:.3f}")
assert abs(np.log(beta2_exact(k, rho)) + 2 * np.pi * w_in / rho) < 0.01 * 2 * np.pi * w_in / rho

# Number density of created particles per comoving volume, n = int d^3k/(2 pi)^3 |beta_k|^2
kk = np.linspace(1e-4, 40, 40001)
for rho in [1.0, 3.0]:
    n = np.trapezoid(kk**2 * beta2_exact(kk, rho), kk) / (2 * np.pi**2)
    print(f"  rho = {rho}: created comoving number density n/m^3 = {n:.4e}")

# %% [markdown]
# ## Part 2: de Sitter space and the Bunch-Davies vacuum

# %%
H = 1.0  # Hubble rate (unit of energy)


def ds_mode(k, nu, eta_start, eta_end):
    """Integrate chi'' + [k^2 - (nu^2 - 1/4)/eta^2] chi = 0 from the Bunch-Davies initial state."""
    # Initial condition: the exact BD solution is (sqrt(pi)/2) e^{i(nu+1/2)pi/2} sqrt(-eta) H^(1)_nu(-k eta);
    # deep inside the horizon it is e^{-i k eta}/sqrt(2k) up to a constant phase and O(1/(k eta)) corrections.
    # Use the WKB-improved start, accurate to O((k eta)^-2), with eta_start = -2000/k.
    x0 = k * eta_start
    mu = nu**2 - 0.25
    chi0 = np.exp(-1j * x0) / np.sqrt(2 * k) * (1 - 1j * mu / (2 * x0))
    dchi0 = np.exp(-1j * x0) / np.sqrt(2 * k) * (-1j * k * (1 - 1j * mu / (2 * x0)) + 1j * mu / (2 * x0 * eta_start))

    def rhs(eta, y):
        chi = y[0] + 1j * y[1]
        dd = -(k**2 - mu / eta**2) * chi
        return [y[2], y[3], dd.real, dd.imag]

    etas = -np.logspace(np.log10(-eta_start), np.log10(-eta_end), 400)
    etas[0], etas[-1] = eta_start, eta_end
    sol = solve_ivp(rhs, (eta_start, eta_end), [chi0.real, chi0.imag, dchi0.real, dchi0.imag],
                    method="DOP853", rtol=1e-10, atol=1e-14, t_eval=etas)
    chi = sol.y[0] + 1j * sol.y[1]
    dchi = sol.y[2] + 1j * sol.y[3]
    return sol.t, chi, dchi


k = 1.0  # comoving wavenumber (units of H; only k*eta matters)
eta, chi, dchi = ds_mode(k, 1.5, -2000.0 / k, -1e-3 / k)
a = -1.0 / (H * eta)  # scale factor
Delta2 = k**3 * np.abs(chi / a) ** 2 / (2 * np.pi**2)  # power spectrum of phi
Delta2_exact = (H / (2 * np.pi)) ** 2 * (1 + (k * eta) ** 2)
rel = np.max(np.abs(Delta2 - Delta2_exact) / Delta2_exact)
print("\nPart 2: de Sitter, massless field")
print(f"  late-time Delta_phi^2 / (H/2pi)^2 = {Delta2[-1] / (H/(2*np.pi))**2:.6f}  (exact {1 + (k*eta[-1])**2:.6f})")
print(f"  max relative deviation from (H/2pi)^2 (1 + k^2 eta^2) along the evolution: {rel:.1e}")
assert rel < 2e-4

# Instantaneous occupation relative to e^{-ik eta}/sqrt(2k): |beta|^2 = 1/(4 k^4 eta^4)
beta_inst = np.sqrt(k / 2) * np.exp(-1j * k * eta) * (chi - 1j * dchi / k)
nb = np.abs(beta_inst) ** 2
nb_exact = 1.0 / (4 * (k * eta) ** 4)
sel = np.abs(k * eta) < 0.3
print(f"  |beta|^2 at k eta = {k*eta[-1]:.0e}: {nb[-1]:.4e}  (1/4k^4eta^4 = {nb_exact[-1]:.4e})")
assert np.max(np.abs(nb[sel] / nb_exact[sel] - 1)) < 1e-3

# Light massive field: tilt 3 - 2 nu
m_over_H = 0.3
nu = np.sqrt(2.25 - m_over_H**2)
eta_end = -1e-4
spec = []
kgrid = np.array([0.5, 1.0, 2.0])
for kq in kgrid:
    e, c, _ = ds_mode(kq, nu, -2000.0 / kq, eta_end)
    spec.append(kq**3 * np.abs(c[-1] * H * e[-1]) ** 2 / (2 * np.pi**2))
tilt = np.polyfit(np.log(kgrid), np.log(spec), 1)[0]
print(f"  m/H = {m_over_H}: nu = {nu:.5f}, measured tilt {tilt:.5f}, predicted 3 - 2 nu = {3-2*nu:.5f}")
assert abs(tilt - (3 - 2 * nu)) < 2e-3

# %% [markdown]
# ## Figure

# %%
fig, ax = plt.subplots(1, 3, figsize=(15, 4.3))
for rho, col in zip(rhos, ["C0", "C1", "C2", "C3"]):
    num, ex = results[rho]
    kf = np.linspace(0.01, 3, 300)
    ax[0].semilogy(kf, beta2_exact(kf, rho), color=col, lw=1.2, label=rf"$\rho/m={rho:g}$")
    ax[0].semilogy(ks, num, "o", color=col, ms=3.5)
ax[0].set_xlabel(r"comoving wavenumber $k/m$")
ax[0].set_ylabel(r"$|\beta_k|^2$ (particles per mode)")
ax[0].set_title("tanh universe: ODE (dots) vs exact (lines)")
ax[0].legend(fontsize=8)

ax[1].loglog(-k * eta, Delta2 / (H / (2 * np.pi)) ** 2, lw=2, label="numerical")
ax[1].loglog(-k * eta, 1 + (k * eta) ** 2, "k--", lw=1, label=r"$1+k^2\eta^2$")
ax[1].axvline(1, color="gray", lw=0.8)
ax[1].text(1.2, 3e5, "horizon\ncrossing", fontsize=8)
ax[1].invert_xaxis()
ax[1].set_xlabel(r"$-k\eta = k/(aH)$  (time runs to the right)")
ax[1].set_ylabel(r"$\Delta_\phi^2/(H/2\pi)^2$")
ax[1].set_title("de Sitter: freeze-out at $(H/2\\pi)^2$")
ax[1].legend(fontsize=8)

ax[2].loglog(-k * eta, nb, lw=2, label="numerical")
ax[2].loglog(-k * eta, nb_exact, "k--", lw=1, label=r"$1/(4k^4\eta^4)$")
ax[2].invert_xaxis()
ax[2].set_xlabel(r"$-k\eta$")
ax[2].set_ylabel(r"$|\beta_k|^2$ vs instantaneous modes")
ax[2].set_title("superhorizon modes are highly squeezed")
ax[2].legend(fontsize=8)
fig.tight_layout()
fig.savefig(FIG / "cosmological_particle_creation.png", dpi=150, bbox_inches="tight")
print("\nSaved", FIG / "cosmological_particle_creation.png")
print("All checks passed.")
