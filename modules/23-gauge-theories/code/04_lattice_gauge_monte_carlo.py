"""Module 23, script 04: Monte Carlo for lattice gauge theory, with Wilson loops.

What the script does
--------------------
1. Compact U(1) gauge theory in two Euclidean dimensions with the Wilson action
   (README eq. 7.4),  S = beta sum_P (1 - cos theta_P),  on a periodic L x L lattice, sampled
   with a Metropolis algorithm.  Rectangular Wilson loops W(R, T) are measured and compared
   with the exact result (README eq. 7.7)
       W(R, T) = [I_1(beta) / I_0(beta)]^(R T),
   an area law at every coupling, with string tension sigma a^2 = -ln[I_1(beta)/I_0(beta)].
2. Z_2 gauge theory in three dimensions (links +-1, heat-bath updates).  This theory has a
   genuine phase transition at beta_c = 0.7614 (fixed by duality with the 3D Ising model):
   below it Wilson loops fall with the area (confinement), above it with the perimeter.
   Checks: the average plaquette against the strong-coupling series tanh(beta) + 2 tanh^5(beta)
   at small beta and against 1 - 8 exp(-8 beta) at large beta; the Creutz ratio (README eq.
   7.8), a lattice estimate of the string tension, is large in the confined phase and
   consistent with zero in the deconfined phase.

Units: lattice units throughout (lattice spacing a = 1); beta, plaquettes and Wilson loops are
dimensionless, and string tensions are in units of 1/a^2.

Expect: every assertion passes; figure figures/lattice_wilson_loops.png with three panels.
Run time about 20 seconds.

Run from the repository root:
  .venv/bin/python modules/23-gauge-theories/code/04_lattice_gauge_monte_carlo.py
"""
# %%
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.special import iv

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)

rng = np.random.default_rng(2023)  # seeded generator: the run is reproducible

# %% [markdown]
# ## 1. Two-dimensional compact U(1)
#
# Link angles theta[mu, x, y] live on the link leaving site (x, y) in direction mu.  The
# plaquette angle is the lattice curl,
#   theta_P(x, y) = theta_x(x, y) + theta_y(x+1, y) - theta_x(x, y+1) - theta_y(x, y),
# which is a^2 g F_xy in the continuum limit.  An x-link touches the plaquettes at (x, y) and
# (x, y-1), so all x-links with even y can be updated at once, then those with odd y; the
# same for y-links with even and odd x.


# %%
def plaquette_angles(theta: np.ndarray) -> np.ndarray:
    """Plaquette angles theta_P[x, y] of a 2D U(1) configuration."""
    return (theta[0] + np.roll(theta[1], -1, axis=0)
            - np.roll(theta[0], -1, axis=1) - theta[1])


def metropolis_sweep_u1(theta: np.ndarray, beta: float, step: float) -> float:
    """One Metropolis sweep over all links; returns the acceptance rate."""
    size = theta.shape[1]
    coords = np.arange(size)
    accepted = 0
    for mu in (0, 1):
        for parity in (0, 1):
            # x-links: mask on y; y-links: mask on x
            mask = ((coords[None, :] if mu == 0 else coords[:, None]) % 2 == parity)
            mask = np.broadcast_to(mask, (size, size))
            proposal = theta.copy()
            delta = rng.uniform(-step, step, size=(size, size)) * mask
            proposal[mu] += delta
            d_plaq = -beta * (np.cos(plaquette_angles(proposal)) - np.cos(plaquette_angles(theta)))
            # change of the action for each updated link: its two plaquettes
            d_action = d_plaq + np.roll(d_plaq, 1, axis=1 - mu)
            accept = mask & (rng.random((size, size)) < np.exp(-d_action))
            theta[mu] = np.where(accept, proposal[mu], theta[mu])
            accepted += accept.sum()
    return accepted / (2 * size * size)


def wilson_loops_u1(theta: np.ndarray, r_max: int) -> np.ndarray:
    """W[R-1, T-1] = lattice average of cos(sum of plaquette angles inside an R x T rectangle).

    For an abelian group the loop phase is exactly the sum of the enclosed plaquette angles
    (the lattice Stokes theorem).
    """
    plaq = plaquette_angles(theta)
    out = np.empty((r_max, r_max))
    strip = np.zeros_like(plaq)
    for r in range(1, r_max + 1):
        strip = strip + np.roll(plaq, -(r - 1), axis=0)  # sum over R columns
        block = np.zeros_like(plaq)
        for t in range(1, r_max + 1):
            block = block + np.roll(strip, -(t - 1), axis=1)  # sum over T rows
            out[r - 1, t - 1] = np.cos(block).mean()
    return out


def binned_error(samples: np.ndarray, n_bins: int = 20) -> np.ndarray:
    """Standard error of the mean from bin averages (allows for autocorrelation)."""
    usable = (samples.shape[0] // n_bins) * n_bins
    bins = samples[:usable].reshape(n_bins, -1, *samples.shape[1:]).mean(axis=1)
    return bins.std(axis=0, ddof=1) / np.sqrt(n_bins)


L_U1 = 16  # lattice extent in each direction (sites)
R_MAX = 4  # largest loop side measured (lattice units)
BETAS_U1 = [1.0, 2.0, 4.0]  # couplings beta = 1/(g^2 a^2) (dimensionless)
N_THERM, N_MEAS = 300, 3000  # thermalisation and measurement sweeps
u1_results = {}
print("2D compact U(1), L = 16: Wilson loops against [I_1(beta)/I_0(beta)]^area")
for beta in BETAS_U1:
    theta = rng.uniform(-np.pi, np.pi, size=(2, L_U1, L_U1))  # hot start
    step = min(np.pi, 2.2 / np.sqrt(beta))  # proposal half-width (rad), ~50% acceptance
    for _ in range(N_THERM):
        metropolis_sweep_u1(theta, beta, step)
    samples = np.empty((N_MEAS, R_MAX, R_MAX))
    acc = 0.0
    for k in range(N_MEAS):
        acc += metropolis_sweep_u1(theta, beta, step)
        samples[k] = wilson_loops_u1(theta, R_MAX)
    mean, err = samples.mean(axis=0), binned_error(samples)
    ratio = iv(1, beta) / iv(0, beta)  # exact plaquette expectation value
    areas = np.outer(np.arange(1, R_MAX + 1), np.arange(1, R_MAX + 1))
    exact = ratio**areas
    u1_results[beta] = (areas, mean, err, exact)
    print(f"\n beta = {beta}: acceptance {acc / N_MEAS:.2f}, I_1/I_0 = {ratio:.5f}")
    print("   R x T    Monte Carlo            exact      deviation/sigma")
    for r, t in ((1, 1), (1, 2), (2, 2), (2, 3), (3, 3), (3, 4), (4, 4)):
        m, e, x = mean[r - 1, t - 1], err[r - 1, t - 1], exact[r - 1, t - 1]
        print(f"   {r} x {t}    {m:.5f} +- {e:.5f}    {x:.5f}    {(m - x) / e:+.2f}")
        assert abs(m - x) < 5 * e + 2e-4
    # string tension from a straight-line fit of -ln W against area (loops with a clear signal)
    good = (mean > 8 * err) & (areas <= 9)
    slope = np.polyfit(areas[good], -np.log(mean[good]), 1, w=(mean / err)[good])[0]
    print(f"   string tension: fitted {slope:.4f}, exact -ln(I_1/I_0) = {-np.log(ratio):.4f}")
    assert abs(slope / -np.log(ratio) - 1) < 0.03
    u1_results[beta] += (slope,)

# weak-coupling check of the continuum limit: sigma a^2 -> 1/(2 beta) = g^2 a^2 / 2
for beta in (10.0, 40.0):
    sigma = -np.log(iv(1, beta) / iv(0, beta))
    print(f"beta = {beta}: sigma a^2 = {sigma:.5f}, 1/(2 beta) = {0.5 / beta:.5f}")
assert abs(-np.log(iv(1, 40.0) / iv(0, 40.0)) * 80.0 - 1) < 0.02

# %% [markdown]
# ## 2. Three-dimensional Z_2 gauge theory
#
# Links s[mu, x, y, z] = +-1, action S = -beta sum_P s s s s.  A link in direction mu shares
# plaquettes only with links whose coordinate sum has the other parity or whose direction is
# different, so the lattice is updated in six independent sets.  The heat bath sets a link to
# +1 with probability 1/(1 + exp(-2 beta * staple sum)).


# %%
def staple_sum(s: np.ndarray, mu: int) -> np.ndarray:
    """Sum over the four staples attached to every link of direction mu."""
    total = np.zeros(s.shape[1:], dtype=np.int64)
    for nu in range(3):
        if nu == mu:
            continue
        s_nu_fwd = np.roll(s[nu], -1, axis=mu)  # s_nu(n + mu)
        # forward staple: s_nu(n+mu) s_mu(n+nu) s_nu(n)
        total += s_nu_fwd * np.roll(s[mu], -1, axis=nu) * s[nu]
        # backward staple: s_nu(n+mu-nu) s_mu(n-nu) s_nu(n-nu)
        total += (np.roll(s_nu_fwd, 1, axis=nu) * np.roll(s[mu], 1, axis=nu)
                  * np.roll(s[nu], 1, axis=nu))
    return total


def heatbath_sweep_z2(s: np.ndarray, beta: float, parity_masks: tuple) -> None:
    """One heat-bath sweep of the 3D Z_2 gauge theory (in place)."""
    for mu in range(3):
        for mask in parity_masks:
            p_up = 1.0 / (1.0 + np.exp(-2.0 * beta * staple_sum(s, mu)))
            new = np.where(rng.random(mask.shape) < p_up, 1, -1).astype(np.int8)
            s[mu] = np.where(mask, new, s[mu])


def line_product(s_mu: np.ndarray, axis: int, length: int) -> np.ndarray:
    """Product of `length` consecutive links along `axis`, starting at each site."""
    out = np.ones_like(s_mu)
    for k in range(length):
        out = out * np.roll(s_mu, -k, axis=axis)
    return out


def wilson_loops_z2(s: np.ndarray, r_max: int) -> np.ndarray:
    """W[R-1, T-1]: R x T Wilson loops averaged over sites and the three planes."""
    out = np.zeros((r_max, r_max))
    for mu in range(3):
        for nu in range(mu + 1, 3):
            for r in range(1, r_max + 1):
                side_mu = line_product(s[mu], mu, r)
                for t in range(1, r_max + 1):
                    side_nu = line_product(s[nu], nu, t)
                    loop = (side_mu * np.roll(side_nu, -r, axis=mu)
                            * np.roll(side_mu, -t, axis=nu) * side_nu)
                    out[r - 1, t - 1] += loop.mean() / 3.0
    return out


def creutz(w: np.ndarray, r: int) -> float:
    """Creutz ratio chi(r, r) = -ln[W(r,r) W(r-1,r-1) / (W(r,r-1) W(r-1,r))]."""
    w_small = 1.0 if r == 1 else w[r - 2, r - 2]
    w_mixed = 1.0 if r == 1 else w[r - 1, r - 2] * w[r - 2, r - 1]
    return float(-np.log(w[r - 1, r - 1] * w_small / w_mixed))


L_Z2 = 10  # lattice extent (sites)
grid_idx = np.indices((L_Z2, L_Z2, L_Z2)).sum(axis=0)
MASKS = (grid_idx % 2 == 0, grid_idx % 2 == 1)
BETA_C = -0.5 * np.log(np.tanh(0.2216546))  # dual of the 3D Ising critical coupling
print(f"\n3D Z_2 gauge theory, L = {L_Z2}; critical coupling from Ising duality: {BETA_C:.4f}")
assert abs(BETA_C - 0.7614) < 2e-4

betas_z2 = np.array([0.2, 0.35, 0.5, 0.6, 0.68, 0.74, 0.80, 0.9, 1.0, 1.2])  # couplings
z2_plaq, z2_plaq_err, z2_chi2, z2_w = [], [], [], {}
print(" beta    <plaquette>            strong / weak coupling     chi(2,2)")
for beta in betas_z2:
    # cold start above the transition, hot start below: both are then close to equilibrium
    if beta > BETA_C:
        s = np.ones((3, L_Z2, L_Z2, L_Z2), dtype=np.int8)
    else:
        s = rng.choice(np.array([-1, 1], dtype=np.int8), size=(3, L_Z2, L_Z2, L_Z2))
    n_therm, n_meas = 150, 400
    for _ in range(n_therm):
        heatbath_sweep_z2(s, beta, MASKS)
    samples = np.empty((n_meas, 3, 3))
    for k in range(n_meas):
        heatbath_sweep_z2(s, beta, MASKS)
        samples[k] = wilson_loops_z2(s, 3)
    w_mean, w_err = samples.mean(axis=0), binned_error(samples)
    z2_w[float(beta)] = (w_mean, w_err)
    z2_plaq.append(w_mean[0, 0])
    z2_plaq_err.append(w_err[0, 0])
    chi2 = creutz(w_mean, 2) if w_mean[1, 1] > 3 * w_err[1, 1] else np.nan
    z2_chi2.append(chi2)
    t = np.tanh(beta)
    reference = t + 2 * t**5 if beta < BETA_C else 1 - 8 * np.exp(-8 * beta)
    print(f" {beta:4.2f}   {w_mean[0, 0]:.5f} +- {w_err[0, 0]:.5f}     {reference:.5f}"
          f"                  {chi2:.4f}")
z2_plaq, z2_plaq_err, z2_chi2 = map(np.array, (z2_plaq, z2_plaq_err, z2_chi2))

# strong-coupling check at beta = 0.2 and weak-coupling check at beta = 1.2
t_small = np.tanh(0.2)
assert abs(z2_plaq[0] - (t_small + 2 * t_small**5)) < 5 * z2_plaq_err[0] + 3e-4
assert abs(z2_plaq[-1] - (1 - 8 * np.exp(-8 * 1.2))) < 5 * z2_plaq_err[-1] + 3e-4
# confinement below beta_c, none above
chi_confined = z2_chi2[np.argmin(np.abs(betas_z2 - 0.6))]
w_dec, w_dec_err = z2_w[1.0]
chi_deconfined = creutz(w_dec, 3)
print(f"Creutz ratio chi(2,2) at beta = 0.6: {chi_confined:.3f}  "
      f"(strong coupling -ln tanh(beta) - 2 tanh^4(beta) = "
      f"{-np.log(np.tanh(0.6)) - 2 * np.tanh(0.6) ** 4:.3f})")
print(f"Creutz ratio chi(3,3) at beta = 1.0: {chi_deconfined:.5f}  (perimeter law: zero)")
assert chi_confined > 0.3
assert abs(chi_deconfined) < 0.01
# perimeter law at beta = 1.0: -ln W is linear in the perimeter 2(R+T)
perims = np.array([4, 6, 8, 10, 12])
logs = -np.log(np.array([w_dec[0, 0], w_dec[0, 1], w_dec[1, 1], w_dec[1, 2], w_dec[2, 2]]))
per_fit = np.polyfit(perims, logs, 1)
resid = np.max(np.abs(np.polyval(per_fit, perims) - logs))
print(f"beta = 1.0: -ln W = {per_fit[0]:.5f} x perimeter {per_fit[1]:+.5f}; "
      f"largest residual {resid:.1e}")
assert resid < 2e-3

# %% [markdown]
# ## 3. Figure

# %%
fig, axes = plt.subplots(1, 3, figsize=(16, 4.6))

ax = axes[0]
for beta, color in zip(BETAS_U1, ("C0", "C1", "C3")):
    areas, mean, err, exact, slope = u1_results[beta]
    good = mean > 3 * err
    ax.errorbar(areas[good], -np.log(mean[good]), yerr=(err / mean)[good], fmt="o", color=color,
                ms=4, capsize=2, label=rf"Monte Carlo, $\beta={beta}$")
    a_line = np.linspace(0, 16, 50)
    ax.plot(a_line, -np.log(iv(1, beta) / iv(0, beta)) * a_line, color=color, lw=1)
ax.plot([], [], "k-", lw=1, label=r"exact: $-A\,\ln[I_1(\beta)/I_0(\beta)]$")
ax.set_xlabel(r"loop area $A=RT$ (units of $a^2$)")
ax.set_ylabel(r"$-\ln W(R,T)$")
ax.set_xlim(0, 16.5)
ax.set_ylim(0, 7)
ax.set_title("(a) 2D compact U(1): area law at every coupling")
ax.legend(fontsize=8)

ax = axes[1]
b_line = np.linspace(0.05, 1.3, 200)
ax.errorbar(betas_z2, z2_plaq, yerr=z2_plaq_err, fmt="o", color="C0", ms=5, label="Monte Carlo")
strong = np.tanh(b_line) + 2 * np.tanh(b_line) ** 5
ax.plot(b_line[b_line < 0.8], strong[b_line < 0.8], "C1--",
        label=r"strong coupling: $t+2t^5$, $t=\tanh\beta$")
ax.plot(b_line[b_line > 0.6], (1 - 8 * np.exp(-8 * b_line))[b_line > 0.6], "C3-.",
        label=r"weak coupling: $1-8e^{-8\beta}$")
ax.axvline(BETA_C, color="gray", ls=":")
ax.text(BETA_C + 0.02, 0.45, r"$\beta_c=0.7614$", color="gray")
ax.set_xlabel(r"$\beta$")
ax.set_ylabel("average plaquette")
ax.set_ylim(0, 1.05)
ax.set_title(r"(b) 3D $Z_2$ gauge theory: plaquette")
ax.legend(fontsize=8, loc="lower right")

ax = axes[2]
ax.plot(betas_z2, z2_chi2, "o-", color="C0", label=r"Creutz ratio $\chi(2,2)$")
ax.plot(b_line, -np.log(np.tanh(b_line)), "C1--", label=r"$-\ln\tanh\beta$")
ax.plot(b_line, -np.log(np.tanh(b_line)) - 2 * np.tanh(b_line) ** 4, "C1:",
        label=r"$-\ln t-2t^4$")
ax.axvline(BETA_C, color="gray", ls=":")
ax.axhline(0, color="k", lw=0.5)
ax.set_xlabel(r"$\beta$")
ax.set_ylabel(r"string tension estimate ($1/a^2$)")
ax.set_ylim(-0.1, 2.0)
ax.set_title(r"(c) 3D $Z_2$: confined below $\beta_c$, deconfined above")
ax.legend(fontsize=8)

fig.tight_layout()
fig.savefig(FIG / "lattice_wilson_loops.png", dpi=150, bbox_inches="tight")
print(f"\nfigure saved to {FIG / 'lattice_wilson_loops.png'}")
print("All checks passed.")
