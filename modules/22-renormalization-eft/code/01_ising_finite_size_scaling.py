"""Module 22, script 01: the 2D Ising model at its critical point, by Monte Carlo.

What the script does
--------------------
The nearest-neighbour Ising model on an L x L periodic square lattice (README eq. 2.1),

    -H/T = K * sum_<ij> s_i s_j ,   s_i = +-1 ,   K = J/T ,

is sampled with the Swendsen-Wang cluster algorithm.  The exact critical coupling is
K_c = (1/2) ln(1 + sqrt 2) = 0.440687 (Kramers-Wannier / Onsager).

1. Exact checks of the sampler.  Kaufman's closed form for the partition function of the
   finite torus is validated against brute-force enumeration of all 2^16 states of the
   4 x 4 lattice, and the Monte Carlo energy per site is then compared with Kaufman's exact
   value for every L.  Below T_c the magnetisation of the largest lattice is compared with
   the Onsager-Yang result m = (1 - sinh^-4 2K)^(1/8).
2. Finite-size scaling at K_c (README eq. 3.4).  With b = L in the scaling law (3.2),
       <m^2>  ~ L^(-2 beta/nu),   chi = L^2 <m^2> ~ L^(gamma/nu),   dU/dK ~ L^(1/nu),
   where U = 1 - <m^4>/(3 <m^2>^2) is the Binder cumulant.  The fitted exponents are compared
   with the exact 2D Ising values beta/nu = 1/8, gamma/nu = 7/4, nu = 1.
3. Single-histogram reweighting of the K_c runs gives U(K) and <|m|>(K) in a window around
   K_c: the Binder curves for different L cross at K_c, and <|m|> L^(beta/nu) plotted
   against (K - K_c) L^(1/nu) collapses onto one curve.
4. Block spins (README section 2.1).  A 486 x 486 configuration at 0.96 T_c, T_c and
   1.08 T_c is coarse-grained twice by the majority rule with b = 3.  Away from T_c the
   blocked pictures flow to the ordered or the disordered fixed point; at T_c they are
   statistically unchanged.

Units: K is dimensionless; lengths are in lattice spacings; T is in units of J (k_B = 1).

Expect: all assertions pass; figures/ising_finite_size_scaling.png and
figures/ising_block_spins.png.  Run time about 20 s.

Run from the repository root:
  .venv/bin/python modules/22-renormalization-eft/code/01_ising_finite_size_scaling.py
"""
# %%
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)

KC = 0.5 * np.log(1.0 + np.sqrt(2.0))  # exact critical coupling J/T_c (dimensionless)
TC = 1.0 / KC  # critical temperature in units of J: 2.269185
rng = np.random.default_rng(22)  # seeded generator: the run is deterministic

# %% [markdown]
# ## 1. Exact results for the finite torus
#
# Kaufman (1949): for an m x n torus with isotropic coupling K,
#
#   Z = (1/2) (2 sinh 2K)^(mn/2) * [ prod_r 2cosh(m g_{2r+1}/2) + prod_r 2sinh(m g_{2r+1}/2)
#                                  + prod_r 2cosh(m g_{2r}/2)   + prod_r 2sinh(m g_{2r}/2) ],
#
# r = 0..n-1, with cosh g_l = cosh 2K coth 2K - cos(pi l/n) and g_0 = 2K + ln tanh K
# (g_0 changes sign at K_c).


# %%
def kaufman_lnZ(K: float, m: int, n: int) -> float:
    """ln Z of the m x n periodic Ising lattice at coupling K (dimensionless)."""
    ell = np.arange(2 * n)  # mode index l = 0..2n-1
    cosh_g = np.cosh(2 * K) / np.tanh(2 * K) - np.cos(np.pi * ell / n)
    g = np.arccosh(np.maximum(cosh_g, 1.0))  # g_l >= 0 for l != 0
    g[0] = 2 * K + np.log(np.tanh(K))  # signed
    odd, even = g[1::2], g[0::2]
    # work with logs of the four products to avoid overflow
    lc_odd = np.sum(np.log(2 * np.cosh(m * odd / 2)))
    ls_odd = np.sum(np.log(2 * np.sinh(m * odd / 2)))
    lc_even = np.sum(np.log(2 * np.cosh(m * even / 2)))
    sign_even = np.prod(np.sign(even))  # the even sinh product is negative for K < K_c
    ls_even = np.sum(np.log(2 * np.abs(np.sinh(m * even / 2)) + 1e-300))
    ref = max(lc_odd, ls_odd, lc_even, ls_even)
    total = (
        np.exp(lc_odd - ref)
        + np.exp(ls_odd - ref)
        + np.exp(lc_even - ref)
        + sign_even * np.exp(ls_even - ref)
    )
    return -np.log(2.0) + 0.5 * m * n * np.log(2 * np.sinh(2 * K)) + ref + np.log(total)


def kaufman_energy(K: float, L: int) -> float:
    """Exact <sum_<ij> s_i s_j> / L^2 = (1/N) d lnZ/dK, by central difference."""
    h = 1e-5
    return (kaufman_lnZ(K + h, L, L) - kaufman_lnZ(K - h, L, L)) / (2 * h * L * L)


def brute_force_4x4(K: float):
    """Enumerate all 65536 states of the 4 x 4 torus: lnZ, bond energy per site, <m^2>, <|m|>."""
    L = 4
    states = ((np.arange(2 ** (L * L))[:, None] >> np.arange(L * L)) & 1) * 2 - 1
    s = states.reshape(-1, L, L)
    bonds = (s * np.roll(s, -1, axis=1)).sum(axis=(1, 2)) + (s * np.roll(s, -1, axis=2)).sum(axis=(1, 2))
    w = np.exp(K * bonds)
    Z = w.sum()
    mag = s.mean(axis=(1, 2))
    return np.log(Z), (w * bonds).sum() / Z / L**2, (w * mag**2).sum() / Z, (w * np.abs(mag)).sum() / Z


lnZ_bf, e_bf, m2_bf, mabs_bf = brute_force_4x4(KC)
lnZ_k = kaufman_lnZ(KC, 4, 4)
print("4 x 4 torus at K_c:")
print(f"  ln Z  brute force = {lnZ_bf:.10f}   Kaufman = {lnZ_k:.10f}")
print(f"  bond energy/site  brute force = {e_bf:.8f}   Kaufman = {kaufman_energy(KC, 4):.8f}")
assert abs(lnZ_bf - lnZ_k) < 1e-9
assert abs(e_bf - kaufman_energy(KC, 4)) < 1e-6
for K_test in (0.2, 0.7):  # one point in each phase
    assert abs(brute_force_4x4(K_test)[0] - kaufman_lnZ(K_test, 4, 4)) < 1e-9

# %% [markdown]
# ## 2. Swendsen-Wang sampler
#
# Each sweep: put a bond on every satisfied link with probability p = 1 - exp(-2K), find the
# connected clusters, and give every cluster a fresh random spin.  Detailed balance holds and
# the dynamic exponent is about 0.2, against 2.17 for single-spin flips, so a few thousand
# sweeps suffice at K_c.


# %%
def sw_run(L: int, K: float, n_therm: int, n_meas: int, s0=None):
    """Swendsen-Wang run.  Returns (bond sum per sweep, magnetisation per site per sweep, final spins)."""
    N = L * L  # number of sites
    idx = np.arange(N).reshape(L, L)
    right = np.roll(idx, -1, axis=1)  # index of the neighbour in +x
    down = np.roll(idx, -1, axis=0)  # index of the neighbour in +y
    p = 1.0 - np.exp(-2.0 * K)  # bond probability
    s = rng.choice(np.array([-1, 1]), size=(L, L)) if s0 is None else s0.copy()
    bonds = np.empty(n_meas)  # sum over links of s_i s_j
    mags = np.empty(n_meas)  # magnetisation per site
    for sweep in range(n_therm + n_meas):
        br = (s == np.roll(s, -1, axis=1)) & (rng.random((L, L)) < p)
        bd = (s == np.roll(s, -1, axis=0)) & (rng.random((L, L)) < p)
        rows = np.concatenate([idx[br], idx[bd]])
        cols = np.concatenate([right[br], down[bd]])
        graph = coo_matrix((np.ones(rows.size, dtype=np.int8), (rows, cols)), shape=(N, N))
        n_clusters, labels = connected_components(graph, directed=False)
        new_spin = rng.integers(0, 2, size=n_clusters) * 2 - 1
        s = new_spin[labels].reshape(L, L)
        if sweep >= n_therm:
            i = sweep - n_therm
            bonds[i] = (s * np.roll(s, -1, axis=1)).sum() + (s * np.roll(s, -1, axis=0)).sum()
            mags[i] = s.mean()
    return bonds, mags, s


def jackknife(func, data, n_blocks=20):
    """Jackknife mean and error of func(*data) with data split into n_blocks blocks."""
    n = (len(data[0]) // n_blocks) * n_blocks
    blocks = [np.array_split(d[:n], n_blocks) for d in data]
    full = func(*[d[:n] for d in data])
    reps = []
    for b in range(n_blocks):
        reps.append(func(*[np.concatenate(bl[:b] + bl[b + 1 :]) for bl in blocks]))
    reps = np.array(reps)
    return full, np.sqrt((n_blocks - 1) * np.mean((reps - reps.mean(axis=0)) ** 2, axis=0))


# L = 4 against exact enumeration
b4, m4, _ = sw_run(4, KC, 500, 20000)
print("\nL = 4 Monte Carlo against enumeration:")
print(f"  <m^2>  MC = {np.mean(m4**2):.4f}   exact = {m2_bf:.4f}")
print(f"  <|m|>  MC = {np.mean(np.abs(m4)):.4f}   exact = {mabs_bf:.4f}")
assert abs(np.mean(m4**2) - m2_bf) < 0.01
assert abs(np.mean(np.abs(m4)) - mabs_bf) < 0.01

# %% [markdown]
# ## 3. Finite-size scaling at K_c

# %%
SIZES = [8, 16, 32, 64]  # linear sizes L (lattice spacings)
N_MEAS = {8: 20000, 16: 20000, 32: 20000, 64: 16000}  # measurement sweeps per size
runs = {}
print("\nRuns at K_c:      L   e_MC (bond/site)    e_exact (Kaufman)   <m^2>        U")
m2_mean, m2_err, slope_mean, slope_err, U_mean = [], [], [], [], []


def binder(m):
    return 1.0 - np.mean(m**4) / (3.0 * np.mean(m**2) ** 2)


def dU_dK(bond, m):
    """dU/dK from fluctuations: d<O>/dK = <O B> - <O><B>, with B the bond sum."""
    m2, m4 = np.mean(m**2), np.mean(m**4)
    dm2 = np.mean(m**2 * bond) - m2 * np.mean(bond)
    dm4 = np.mean(m**4 * bond) - m4 * np.mean(bond)
    return -(dm4 / (3 * m2**2)) + 2 * m4 * dm2 / (3 * m2**3)


for L in SIZES:
    bond, mag, _ = sw_run(L, KC, 600, N_MEAS[L])
    runs[L] = (bond, mag)
    e_mc, e_err = jackknife(lambda b: np.mean(b) / L**2, [bond])
    e_ex = kaufman_energy(KC, L)
    m2, dm2 = jackknife(lambda m: np.mean(m**2), [mag])
    U, dU = jackknife(binder, [mag])
    sl, dsl = jackknife(dU_dK, [bond, mag])
    m2_mean.append(m2)
    m2_err.append(dm2)
    slope_mean.append(sl)
    slope_err.append(dsl)
    U_mean.append(U)
    print(f"              {L:5d}   {e_mc:.5f} +- {e_err:.5f}   {e_ex:.5f}          {m2:.5f}    {U:.4f}")
    assert abs(e_mc - e_ex) < max(5 * e_err, 2e-3), "Monte Carlo energy disagrees with Kaufman"

m2_mean, m2_err = np.array(m2_mean), np.array(m2_err)
slope_mean, slope_err = np.array(slope_mean), np.array(slope_err)
logL = np.log(SIZES)


def wfit(y, dy):
    """Weighted straight-line fit of ln y against ln L; returns slope and its error."""
    w = y / dy  # weights for ln y
    A = np.vstack([logL, np.ones_like(logL)]).T * w[:, None]
    coef, *_ = np.linalg.lstsq(A, np.log(y) * w, rcond=None)
    cov = np.linalg.inv(A.T @ A)
    return coef[0], np.sqrt(cov[0, 0]), coef[1]


s_m2, ds_m2, c_m2 = wfit(m2_mean, m2_err)
chi = np.array(SIZES) ** 2 * m2_mean  # susceptibility T*chi per site at K_c
s_chi, ds_chi, c_chi = wfit(chi, np.array(SIZES) ** 2 * m2_err)
s_nu, ds_nu, c_nu = wfit(slope_mean, slope_err)
beta_over_nu, gamma_over_nu, nu_fit = -s_m2 / 2, s_chi, 1.0 / s_nu

print("\nFinite-size-scaling exponents (fit over L = 8..64) against exact 2D Ising values:")
print(f"  beta/nu  = {beta_over_nu:.4f} +- {ds_m2 / 2:.4f}    exact 0.125")
print(f"  gamma/nu = {gamma_over_nu:.4f} +- {ds_chi:.4f}    exact 1.75")
print(f"  1/nu     = {s_nu:.4f} +- {ds_nu:.4f}    exact 1      (nu = {nu_fit:.3f})")
print(f"  Binder cumulant at K_c, L = 64: {U_mean[-1]:.4f}    (torus fixed-point value 0.6107)")
assert abs(beta_over_nu - 0.125) < 0.015
assert abs(gamma_over_nu - 1.75) < 0.03
assert abs(s_nu - 1.0) < 0.08
assert abs(U_mean[-1] - 0.6107) < 0.01

# %% [markdown]
# ## 4. Onsager-Yang magnetisation below T_c

# %%
K_low = 0.5  # T = 2.0 J, about 0.88 T_c
_, m_low, _ = sw_run(64, K_low, 300, 3000, s0=np.ones((64, 64), dtype=int))
m_mc = np.mean(np.abs(m_low))
m_exact = (1.0 - np.sinh(2 * K_low) ** -4) ** 0.125
print(f"\nSpontaneous magnetisation at K = 0.5:  MC (L = 64) = {m_mc:.4f}   Onsager-Yang = {m_exact:.4f}")
assert abs(m_mc - m_exact) < 0.005

# %% [markdown]
# ## 5. Histogram reweighting: Binder crossing and data collapse
#
# A run at K_c samples configurations with weight exp(K_c B).  Expectation values at a nearby
# K follow by reweighting each sample with exp((K - K_c) B).  The window in which this works
# shrinks as L^(-1/nu), which is exactly the scaling window.


# %%
def reweight(bond, mag, K):
    lw = (K - KC) * (bond - bond.mean())
    w = np.exp(lw - lw.max())
    w /= w.sum()
    m2, m4 = np.sum(w * mag**2), np.sum(w * mag**4)
    return 1.0 - m4 / (3 * m2**2), np.sum(w * np.abs(mag))


x_scaled = np.linspace(-0.6, 0.6, 41)  # scaling variable (K - K_c) L^(1/nu), dimensionless
curves = {}
for L in SIZES:
    Ks = KC + x_scaled / L
    curves[L] = (Ks, np.array([reweight(*runs[L], K) for K in Ks]))

# Binder crossing of the two largest lattices, located by root-finding on the reweighted curves
from scipy.optimize import brentq  # noqa: E402

cross = brentq(
    lambda K: reweight(*runs[32], K)[0] - reweight(*runs[64], K)[0], KC - 0.5 / 64, KC + 0.5 / 64
)
print(f"\nBinder crossing of L = 32 and 64: K = {cross:.5f}   exact K_c = {KC:.5f}")
assert abs(cross - KC) < 0.003

# %% [markdown]
# ## 6. Block spins: the Kadanoff picture


# %%
def block3(s):
    """Majority-rule block spin with b = 3 (nine spins per block: no ties)."""
    L = s.shape[0] // 3
    return np.sign(s.reshape(L, 3, L, 3).sum(axis=(1, 3))).astype(int)


L_BIG = 486  # 2 * 3^5 sites per side
temps = [0.96 * TC, TC, 1.08 * TC]  # temperatures in units of J
labels_T = [r"$T=0.96\,T_c$", r"$T=T_c$", r"$T=1.08\,T_c$"]
configs = []
for T in temps:
    start = np.ones((L_BIG, L_BIG), dtype=int) if T < TC else None
    _, mag_big, s_big = sw_run(L_BIG, 1.0 / T, 60, 1, s0=start)
    if s_big.mean() < 0:
        s_big = -s_big
    lev1 = block3(s_big)
    lev2 = block3(lev1)
    configs.append((s_big, lev1, lev2))
    print(
        f"T/T_c = {T / TC:.2f}:  <|m|> of the 486^2, 162^2 and 54^2 lattices: "
        f"{abs(s_big.mean()):.3f}, {abs(lev1.mean()):.3f}, {abs(lev2.mean()):.3f}"
    )
# below T_c blocking drives m towards 1; above T_c the nearest-neighbour correlation of
# the blocked lattice decays towards zero
nn = lambda s: np.mean(s * np.roll(s, 1, axis=0))  # noqa: E731
assert abs(configs[0][2].mean()) > abs(configs[0][0].mean())
assert nn(configs[2][2]) < nn(configs[2][0])

# %% [markdown]
# ## Figures

# %%
fig, ax = plt.subplots(2, 2, figsize=(11, 8.5))
colors = plt.cm.viridis(np.linspace(0.1, 0.85, len(SIZES)))

a = ax[0, 0]
for L, c in zip(SIZES, colors):
    Ks, vals = curves[L]
    a.plot(1 / Ks / TC, vals[:, 0], color=c, label=f"L = {L}")
a.axvline(1.0, color="k", lw=0.8, ls=":")
a.axhline(0.6107, color="k", lw=0.8, ls=":")
a.set_xlim(0.92, 1.08)
a.set_ylim(0.5, 0.67)
a.set_xlabel(r"$T/T_c$")
a.set_ylabel(r"Binder cumulant $U$")
a.set_title("(a) Binder cumulants cross at the fixed point")
a.legend()

a = ax[0, 1]
Lf = np.array([6, 80])
a.errorbar(SIZES, m2_mean, yerr=m2_err, fmt="o", color="C0", label=r"$\langle m^2\rangle$")
a.plot(Lf, np.exp(c_m2) * Lf**s_m2, "C0-", lw=1)
a.plot(SIZES, chi, "s", color="C3", label=r"$\chi T=L^2\langle m^2\rangle$")
a.plot(Lf, np.exp(c_chi) * Lf**s_chi, "C3-", lw=1)
a.plot(SIZES, slope_mean, "^", color="C2", label=r"$dU/dK$")
a.plot(Lf, np.exp(c_nu) * Lf**s_nu, "C2-", lw=1)
a.set_xscale("log")
a.set_yscale("log")
a.set_xticks(SIZES)
a.set_xticklabels([str(L) for L in SIZES])
a.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
a.set_xlabel("L (lattice spacings)")
a.set_title(
    rf"(b) $\beta/\nu$={beta_over_nu:.3f} (1/8), $\gamma/\nu$={gamma_over_nu:.3f} (7/4), $1/\nu$={s_nu:.2f} (1)"
)
a.legend()

a = ax[1, 0]
for L, c in zip(SIZES, colors):
    Ks, vals = curves[L]
    a.plot(1 / Ks / TC, vals[:, 1], color=c, label=f"L = {L}")
a.set_xlim(0.92, 1.08)
a.set_xlabel(r"$T/T_c$")
a.set_ylabel(r"$\langle\vert m\vert\rangle$")
a.set_title("(c) Magnetisation, unscaled")
a.legend()

a = ax[1, 1]
for L, c in zip(SIZES, colors):
    Ks, vals = curves[L]
    a.plot((Ks - KC) * L, vals[:, 1] * L**0.125, color=c, label=f"L = {L}")
a.set_xlabel(r"$(K-K_c)\,L^{1/\nu}$, $\nu=1$")
a.set_ylabel(r"$\langle\vert m\vert\rangle\,L^{\beta/\nu}$, $\beta/\nu=1/8$")
a.set_title("(d) The same data collapsed with the exact exponents")
a.legend()
fig.tight_layout()
fig.savefig(FIG / "ising_finite_size_scaling.png", dpi=150, bbox_inches="tight")
plt.close(fig)

fig, ax = plt.subplots(3, 3, figsize=(9.5, 9.8))
W = 54  # every panel shows a 54 x 54 window of sites at its own level
for row, (cfg, lab) in enumerate(zip(configs, labels_T)):
    for col, s in enumerate(cfg):
        a = ax[row, col]
        a.imshow(s[:W, :W], cmap="gray", vmin=-1, vmax=1, interpolation="nearest")
        a.set_xticks([])
        a.set_yticks([])
        if col == 0:
            a.set_ylabel(lab, fontsize=12)
        if row == 0:
            a.set_title(["original spins", "blocked once (b = 3)", "blocked twice (b = 9)"][col])
fig.suptitle("54 x 54 sites at each level of coarse-graining (majority rule)", y=0.995)
fig.tight_layout()
fig.savefig(FIG / "ising_block_spins.png", dpi=150, bbox_inches="tight")
plt.close(fig)
print("\nSaved figures/ising_finite_size_scaling.png and figures/ising_block_spins.png")
