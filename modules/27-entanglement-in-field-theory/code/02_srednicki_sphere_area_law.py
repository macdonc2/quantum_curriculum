"""Module 27, script 02: Srednicki's calculation -- the entropy of a ball of vacuum grows as its area.

What the script computes
------------------------
A free massless scalar field in three dimensions, regularised on a radial lattice of spacing a
(Srednicki 1993).  Expanding phi(x) = sum_lm phi_lm(r) Y_lm / r and discretising r = j a,
j = 1..N, the Hamiltonian splits into independent chains of coupled oscillators, one for each
angular momentum l, each appearing (2l+1) times (README eq. 1.6):

    H_l = (1/2a) sum_j [ pi_j^2 + (j + 1/2)^2 (phi_j/j - phi_{j+1}/(j+1))^2 + l(l+1) phi_j^2 / j^2 ].

Each chain is in its Gaussian ground state, X = <phi phi> = K^{-1/2}/2 and P = <pi pi> = K^{1/2}/2
(K is the coupling matrix), and the entropy of the first n radial sites -- a ball of radius
R = (n + 1/2) a -- follows from the symplectic eigenvalues of X_A P_A (README eq. 1.4).
The total is S(R) = sum_l (2l+1) S_l(R).  For large l the chains decouple and perturbation
theory gives S_l ~ xi_l (1 - ln xi_l) with xi_l = n(n+1)(2n+1)^2 / [64 l^2 (l+1)^2]
(Srednicki 1993); the script sums l < L0 exactly and the tail with this formula, corrected at
O(1/l^2) by matching at l = L0 - 1.

Checks, each asserted:
1. A pure global state: S(ball) = S(complement) for every chain.
2. The fit S = kappa (R/a)^2 + s_log ln(R/a) + const gives kappa = 0.2954 (consistent with the value 0.295 of
   Lohmayer, Neuberger, Schwimmer and Theisen 2010) and s_log = -1/90, the universal,
   regulator-independent coefficient fixed by the trace anomaly of the conformal scalar
   (README eq. 1.10).  A volume law (R^3) term is absent.
3. The partial waves that carry the entropy are those with l up to about R/a: the number of
   angular modes resolvable on the boundary sphere grows as R^2, which is the area law.

Units: hbar = c = 1, lengths in units of the lattice spacing a; entropies in nats.

Expect: all assertions pass in about 15 s; figure figures/srednicki_sphere.png.

Run from the repository root:
  .venv/bin/python modules/27-entanglement-in-field-theory/code/02_srednicki_sphere_area_law.py
"""
# %%
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)

N_RAD = 300  # number of radial sites (outer radius N a); must be well beyond the largest ball
L0 = 1000  # partial waves l < L0 are summed exactly, l >= L0 from the asymptotic formula
NS = np.arange(10, 61, 5)  # ball radii in sites; R = (n + 1/2) a
R = NS + 0.5  # ball radius (units of a)


# %% [markdown]
# ## The radial chain for angular momentum l


# %%
def coupling_matrix(n_sites, ell):
    """K for H_l = (1/2) pi.pi + (1/2) phi.K.phi on the radial lattice (units 1/a^2)."""
    j = np.arange(1, n_sites + 1, dtype=float)
    diag = (j + 0.5) ** 2 / j**2 + (j - 0.5) ** 2 / j**2 + ell * (ell + 1) / j**2
    diag[0] = 9.0 / 4.0 + ell * (ell + 1)  # no bond to the left of j = 1
    off = -((j[:-1] + 0.5) ** 2) / (j[:-1] * (j[:-1] + 1))
    return np.diag(diag) + np.diag(off, 1) + np.diag(off, -1)


def gaussian_entropy(x_a, p_a):
    """Entropy (nats) from symplectic eigenvalues nu, nu^2 = eig(X_A P_A)."""
    chol = np.linalg.cholesky(x_a)
    nu = np.sqrt(np.clip(np.linalg.eigvalsh(chol.T @ p_a @ chol), 0.25, None))
    nu = nu[nu > 0.5 + 1e-14]
    return float(np.sum((nu + 0.5) * np.log(nu + 0.5) - (nu - 0.5) * np.log(nu - 0.5)))


def chain_entropies(ell, ns, complement=False):
    """S_l for balls of n sites, n in ns (or of their complements)."""
    w, v = np.linalg.eigh(coupling_matrix(N_RAD, ell))
    x = 0.5 * (v / np.sqrt(w)) @ v.T  # <phi_j phi_k>
    p = 0.5 * (v * np.sqrt(w)) @ v.T  # <pi_j pi_k>
    if complement:
        return np.array([gaussian_entropy(x[n:, n:], p[n:, n:]) for n in ns])
    return np.array([gaussian_entropy(x[:n, :n], p[:n, :n]) for n in ns])


def s_asymptotic(n, ell):
    """Large-l perturbative entropy of chain l for a ball of n sites (Srednicki 1993)."""
    xi = n * (n + 1) * (2 * n + 1) ** 2 / (64.0 * ell**2 * (ell + 1) ** 2)
    return xi * (1.0 - np.log(xi))


# %% [markdown]
# ## Check 1: purity of the global state

# %%
for ell in [0, 3, 40]:
    s_in = chain_entropies(ell, [20, 45])
    s_out = chain_entropies(ell, [20, 45], complement=True)
    assert np.allclose(s_in, s_out, rtol=1e-8, atol=1e-10), (s_in, s_out)
print("1. S(ball) = S(complement) for l = 0, 3, 40: the vacuum of each chain is pure.")

# %% [markdown]
# ## Sum over partial waves

# %%
S_total = np.zeros(len(NS))  # S(R), nats
per_l = np.zeros((L0, len(NS)))  # (2l+1) S_l, for the figure
for ell in range(L0):
    s = chain_entropies(ell, NS)
    per_l[ell] = (2 * ell + 1) * s
    S_total += per_l[ell]
# O(1/l^2) correction to the asymptotic formula, matched at l = L0 - 1
ratio = per_l[L0 - 1] / ((2 * L0 - 1) * s_asymptotic(NS, L0 - 1)) - 1.0
ell_tail = np.arange(L0, 10**7, dtype=float)
tail = np.array(
    [np.sum((2 * ell_tail + 1) * s_asymptotic(n, ell_tail) * (1 + r * ((L0 - 1) / ell_tail) ** 2)) for n, r in zip(NS, ratio)]
)
S_total += tail
print(f"   tail l >= {L0} contributes {tail[-1]:.3f} of {S_total[-1]:.1f} nats at R = {R[-1]} a;"
      f" O(1/l^2) correction at l = {L0 - 1}: {ratio[-1]:.2e}")

# %% [markdown]
# ## Check 2: area law, its coefficient and the universal logarithm

# %%
design = np.vstack([R**2, np.log(R), np.ones_like(R)]).T
kappa, s_log, s0 = np.linalg.lstsq(design, S_total, rcond=None)[0]
print(f"\n2. Fit S = kappa R^2 + s_log ln R + const over R = {R[0]}..{R[-1]} a")
print(f"   kappa = {kappa:.5f}   (literature: 0.295; Srednicki 1993 quoted 0.30)")
print(f"   s_log = {s_log:.5f}   (trace anomaly of the conformal scalar: -1/90 = {-1 / 90:.5f})")
print(f"   const = {s0:.3f} (non-universal)")
assert abs(kappa - 0.2954) < 0.001
assert abs(s_log / (-1 / 90) - 1) < 0.05
# a volume term would show up as a nonzero R^3 coefficient
design3 = np.vstack([R**3, R**2, np.log(R), np.ones_like(R)]).T
c3 = np.linalg.lstsq(design3, S_total, rcond=None)[0][0]
print(f"   coefficient of R^3 if allowed in the fit: {c3:.2e} (volume law would give O(1))")
assert abs(c3) < 1e-4

# %% [markdown]
# ## Check 3: which partial waves carry the entropy

# %%
# l below which 90 percent of the entropy is carried, for each R
cum = np.cumsum(per_l, axis=0) / S_total
l90 = np.array([np.searchsorted(cum[:, i], 0.9) for i in range(len(NS))])
slope_l90 = np.polyfit(R, l90, 1)[0]
print(f"\n3. 90% of S comes from l < l_90 with l_90 ~ {slope_l90:.2f} R/a "
      f"(so ~ l_90^2 ~ R^2 angular modes contribute)")
assert 1.0 < slope_l90 < 6.0

# %% [markdown]
# ## Figure

# %%
fig, ax = plt.subplots(1, 3, figsize=(14, 4.2))
a = ax[0]
a.plot(R**2, S_total, "o", label="radial lattice, $N=300$")
a.plot(R**2, kappa * R**2 + s_log * np.log(R) + s0, "k-", lw=1, label=rf"${kappa:.4f}\,R^2{s_log:+.4f}\ln R{s0:+.2f}$")
a.set_xlabel("$(R/a)^2$")
a.set_ylabel("$S$ (nats)")
a.set_title("(a) Entropy of a ball: proportional to its area")
a.legend(fontsize=8)

a = ax[1]
resid = S_total - kappa * R**2 - s0
a.plot(np.log(R), resid, "o", label=r"$S-\kappa R^2-$const")
a.plot(np.log(R), s_log * np.log(R), "k-", lw=1, label=f"slope {s_log:.4f}")
a.plot(np.log(R), -np.log(R) / 90 + np.mean(resid + np.log(R) / 90), "r--", lw=1, label="slope $-1/90$")
a.set_xlabel(r"$\ln(R/a)$")
a.set_ylabel("nats")
a.set_title("(b) The universal logarithm")
a.legend(fontsize=8)

a = ax[2]
for i in [0, 4, 10]:
    a.loglog(np.arange(1, L0), per_l[1:, i], label=f"$R={R[i]}a$")
a.set_xlabel("angular momentum $l$")
a.set_ylabel(r"$(2l+1)S_l$ (nats)")
a.set_title("(c) Partial-wave content: flat to $l\\sim R/a$, then $\\sim l^{-3}\\ln l$")
a.legend(fontsize=8)
fig.tight_layout()
fig.savefig(FIG / "srednicki_sphere.png", dpi=150, bbox_inches="tight")
print("\nAll checks passed; figure saved to", FIG / "srednicki_sphere.png")
