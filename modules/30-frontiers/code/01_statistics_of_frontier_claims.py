# %% [markdown]
# # Module 30, script 01: the statistics behind "evidence", "discovery" and "tension"
#
# Most frontier claims are statements about a p-value. This script makes the
# conversions explicit, checks the asymptotic formula for the significance of a
# counting experiment against Monte Carlo, simulates the look-elsewhere effect,
# and computes the tensions quoted in README Sections 3 and 4.

# %%
"""Significance, the look-elsewhere effect and tension between measurements.

What it computes
----------------
1. One-sided p-values for Z = 3 and Z = 5 (README eq. 1.1) and the inverse map.
2. For a counting experiment with known background b and signal s, the
   likelihood-ratio significance Z = sqrt(2[(n ln(n/b) - (n - b))]) and its
   Asimov value Z_A (eq. 1.2), obtained by setting n = s + b. Monte Carlo over
   Poisson outcomes must give a median Z within 0.15 of Z_A, and Z_A must tend to
   s/sqrt(b) when s << b.
3. The look-elsewhere effect (eq. 1.3): a bump search over K independent windows
   of a background-only spectrum. The fraction of pseudo-experiments whose most
   significant window exceeds a local threshold p_loc must equal
   1 - (1 - p_loc)^K within its binomial error.
4. The tension (eq. 1.4) between pairs of Gaussian measurements: the Hubble
   constant (Section 4.3) and the muon anomalous moment (Section 3.3), with the
   values cited in the README.

Units: H0 in km/s/Mpc; a_mu in units of 1e-11.

What to expect
--------------
All assertions pass in under ten seconds. figures/statistics_of_claims.png:
(a) p against Z, (b) Asimov against Monte Carlo significance, (c) local against
global p-value, (d) a compilation of H0 measurements.
"""
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import stats

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)
rng = np.random.default_rng(3001)

# %% [markdown]
# ## 1. p-values and Z

# %%
for Z in [1, 2, 3, 5]:
    print(f"Z = {Z}: one-sided p = {stats.norm.sf(Z):.3e}, two-sided p = {2 * stats.norm.sf(Z):.3e}")
assert abs(stats.norm.sf(5) - 2.867e-7) < 1e-10
assert abs(stats.norm.sf(3) - 1.350e-3) < 1e-6
assert abs(stats.norm.isf(2.867e-7) - 5.0) < 1e-4

# %% [markdown]
# ## 2. Counting experiment: likelihood ratio and the Asimov significance

# %%


def z_lr(n, b):
    """Discovery significance from the likelihood ratio for n observed, b expected (n > b)."""
    n = np.asarray(n, float)
    q0 = np.where(n > b, 2 * (n * np.log(np.where(n > 0, n, 1) / b) - (n - b)), 0.0)
    return np.sqrt(q0)


def z_asimov(s, b):
    return np.sqrt(2 * ((s + b) * np.log(1 + s / b) - s))


cases = [(10.5, 4.2), (19.3, 10.1), (50.7, 100.3), (7.6, 1.3)]  # non-integer s + b, so the median is not trivially Z_A
print("\n   s     b   Z_Asimov  median Z (MC)   s/sqrt(b)")
asi, med = [], []
for s, b in cases:
    n = rng.poisson(s + b, 200000)
    zmc = np.median(z_lr(n, b))
    za = z_asimov(s, b)
    asi.append(za)
    med.append(zmc)
    print(f"{s:5.1f} {b:5.1f} {za:9.3f} {zmc:14.3f} {s / np.sqrt(b):11.3f}")
    assert abs(zmc - za) < 0.15, (s, b, zmc, za)
# small-signal limit
assert abs(z_asimov(1.0, 1e6) / (1.0 / np.sqrt(1e6)) - 1) < 1e-3
print("Asimov formula agrees with the Monte Carlo median and tends to s/sqrt(b) for s << b")

# %% [markdown]
# ## 3. The look-elsewhere effect

# %%
K = 50          # number of independent search windows
bkg = 25.0      # expected background per window
n_pe = 40000    # pseudo-experiments
counts = rng.poisson(bkg, (n_pe, K))
p_local_min = stats.poisson.sf(counts - 1, bkg).min(axis=1)  # P(N >= n) for the most significant window
for z_loc in [2.5, 3.0, 3.5]:
    thr = stats.norm.sf(z_loc)
    # Discreteness: the attainable local p-values are a lattice. Use the exact
    # per-window probability of reaching the threshold.
    n_thr = stats.poisson.isf(thr, bkg) + 1           # smallest n with P(N >= n) <= thr
    p_window = stats.poisson.sf(n_thr - 1, bkg)
    p_glob_mc = np.mean(p_local_min <= p_window)
    p_glob_th = 1 - (1 - p_window) ** K
    err = np.sqrt(p_glob_th * (1 - p_glob_th) / n_pe)
    print(f"local Z = {z_loc}: per-window p = {p_window:.2e}; global p MC {p_glob_mc:.4f}, "
          f"formula {p_glob_th:.4f}; global Z = {stats.norm.isf(p_glob_th):.2f}")
    assert abs(p_glob_mc - p_glob_th) < 4 * err
print(f"With K = {K} windows a local 3-sigma excess is a global "
      f"{stats.norm.isf(1 - (1 - stats.norm.sf(3)) ** K):.2f}-sigma one")

# %% [markdown]
# ## 4. Tensions

# %%


def tension(a, sa, b, sb):
    return abs(a - b) / np.hypot(sa, sb)


# Hubble constant, km/s/Mpc (sources in README Section 4.3)
H0 = {
    "Planck 2018 CMB (LCDM)": (67.36, 0.54),
    "SPT-3G D1 CMB (LCDM), 2025": (66.66, 0.60),
    "DESI DR2 BAO+BBN+theta* (LCDM), 2025": (68.45, 0.47),
    "CCHP TRGB, HST+JWST, 2025": (70.39, float(np.sqrt(1.22**2 + 1.33**2 + 0.70**2))),
    "SH0ES Cepheids, 2022": (73.04, 1.04),
    "Local Distance Network, 2026": (73.50, 0.81),
}
pl = H0["Planck 2018 CMB (LCDM)"]
for k, v in H0.items():
    print(f"  {k:40s} {v[0]:6.2f} +/- {v[1]:.2f}   tension with Planck {tension(*v, *pl):.1f} sigma")
t_ldn = tension(*H0["Local Distance Network, 2026"], *pl)
assert 6.0 < t_ldn < 6.8
t_cchp_ldn = tension(*H0["CCHP TRGB, HST+JWST, 2025"], *H0["Local Distance Network, 2026"])
print(f"  CCHP against Local Distance Network: {t_cchp_ldn:.1f} sigma")

# Muon g-2, units 1e-11 (README Section 3.3; Module 21, Section 14.2)
a_exp = (116592071.5, 14.5)
a_wp25 = (116592033.0, 62.0)
a_wp20 = (116591810.0, 43.0)
t25 = tension(*a_exp, *a_wp25)
t20 = tension(*a_exp, *a_wp20)
print(f"Muon g-2: final experiment vs 2025 White Paper {t25:.1f} sigma; vs 2020 White Paper {t20:.1f} sigma")
assert abs(t25 - 0.6) < 0.05

# %% [markdown]
# ## 5. Figure

# %%
fig, ax = plt.subplots(2, 2, figsize=(11, 9))
Zg = np.linspace(0, 6, 300)
ax[0, 0].semilogy(Zg, stats.norm.sf(Zg), "k-")
for Zm, lab in [(3, "evidence, 3$\\sigma$"), (5, "discovery, 5$\\sigma$")]:
    ax[0, 0].axvline(Zm, ls="--", color="0.5")
    ax[0, 0].text(Zm + 0.08, 1e-8, lab, rotation=90, fontsize=8)
ax[0, 0].set_xlabel("Z (standard deviations)")
ax[0, 0].set_ylabel("one-sided p-value")
ax[0, 0].set_title("(a) the significance scale")

sb = np.linspace(0.05, 7, 200)
for b in [1, 10, 100]:
    s = sb * np.sqrt(b)
    ax[0, 1].plot(s / np.sqrt(b), z_asimov(s, b), label=f"Asimov, b = {b}")
ax[0, 1].plot(sb, sb, "k--", label="s/$\\sqrt{b}$")
ax[0, 1].plot([s / np.sqrt(b) for s, b in cases], med, "ko", label="Monte Carlo median, four cases")
ax[0, 1].plot([s / np.sqrt(b) for s, b in cases], asi, "kx", ms=9, label="Asimov, same four cases")
ax[0, 1].set_xlabel("s/$\\sqrt{b}$")
ax[0, 1].set_ylabel("expected significance Z")
ax[0, 1].set_title("(b) counting experiment")
ax[0, 1].legend(fontsize=8)

pl_grid = np.logspace(-7, -1, 200)
for KK in [1, 10, 100, 1000]:
    ax[1, 0].loglog(pl_grid, 1 - (1 - pl_grid) ** KK, label=f"K = {KK}")
ax[1, 0].axvline(stats.norm.sf(3), color="0.5", ls="--")
ax[1, 0].set_xlabel("local p-value")
ax[1, 0].set_ylabel("global p-value")
ax[1, 0].set_title("(c) look-elsewhere effect, K independent windows")
ax[1, 0].legend(fontsize=8)

names = list(H0)
for i, k in enumerate(names):
    v, e = H0[k]
    col = "tab:blue" if v < 69 else ("tab:green" if v < 72 else "tab:red")
    ax[1, 1].errorbar(v, i, xerr=e, fmt="o", color=col, capsize=3)
ax[1, 1].set_yticks(range(len(names)))
ax[1, 1].set_yticklabels(names, fontsize=7)
ax[1, 1].set_xlabel("$H_0$ (km s$^{-1}$ Mpc$^{-1}$)")
ax[1, 1].set_title("(d) the Hubble tension, December 2026")
ax[1, 1].invert_yaxis()
fig.tight_layout()
fig.savefig(FIG / "statistics_of_claims.png", dpi=150, bbox_inches="tight")
print("Saved figures/statistics_of_claims.png")
