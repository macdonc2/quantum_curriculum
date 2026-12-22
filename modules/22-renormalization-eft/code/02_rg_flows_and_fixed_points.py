"""Module 22, script 02: renormalisation-group flows and their fixed points.

What the script does
--------------------
Four renormalisation-group maps are iterated, their fixed points located and the exponents
read from the linearised flow (README eq. 3.1: an eigenvalue b^y of the linearised map gives
the scaling exponent y, and nu = 1/y_t).

1. Exact decimation of the 1D Ising chain (README eq. 2.4): K' = (1/2) ln cosh 2K, equivalent
   to tanh K' = tanh^2 K.  Checks: the recursion against a brute-force partial trace; the
   correlation length xi = -1/ln tanh K halves at every step; the free energy summed along
   the flow equals ln(2 cosh K).  The only fixed points are K = 0 and K = infinity: no
   transition at finite temperature.
2. Migdal-Kadanoff bond moving in d dimensions (README eq. 2.5): tanh K' = tanh^b(b^(d-1) K).
   For d = 2 the fixed point and nu are compared with Onsager's K_c = 0.4407 and nu = 1, for
   b = 2 and in the limit b -> 1, where the flow is
       dK/dl = (d-1) K + (1/2) sinh 2K ln tanh K
   and reproduces K_c exactly (a consequence of self-duality) with nu = 1.327.  In
   d = 1 + eps the fixed point runs off to K* = 1/(2 eps) with y_t = eps.
3. Percolation by cell renormalisation (README eq. 9.3): site percolation on the triangular
   lattice, p' = p^3 + 3p^2(1-p), and bond percolation on the square lattice with the
   Wheatstone-bridge cell, p' = 2p^2 + 2p^3 - 5p^4 + 2p^5 (derived here by enumerating all 32
   bond configurations).  Both give the exact threshold 1/2 and nu within 7 % of 4/3.
4. Wilson's one-loop momentum-shell flow for phi^4 theory in d = 4 - eps (README eq. 4.5):
       dr/dl = 2r + u/(2(1+r)),      du/dl = eps*u - 3u^2/(2(1+r)^2).
   The Wilson-Fisher fixed point and its eigenvalues are found numerically and compared with
   the closed forms r* = -eps/(6+eps), u* = (2 eps/3)(1+r*)^2 and y_t = 2 - eps/3 + O(eps^2).
   The exponent nu is then *measured* from the flow, as the rate at which the number of RG
   steps needed to leave the critical region grows when r approaches its critical value, for
   two different bare couplings u0: the same nu comes out (universality).

Units: K, p are dimensionless.  r and u are measured in units of the cutoff (README eq. 4.4),
so they too are dimensionless; l = ln b is the logarithm of the length rescaling factor.

Expect: all assertions pass; figures/rg_flows.png with four panels.  Run time a few seconds.

Run from the repository root:
  .venv/bin/python modules/22-renormalization-eft/code/02_rg_flows_and_fixed_points.py
"""
# %%
from itertools import product
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, fsolve

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)

# %% [markdown]
# ## 1. Decimation of the Ising chain


# %%
def decimate_1d(K):
    """One decimation step of the 1D Ising chain, b = 2: returns K' and ln A (README eq. 2.4)."""
    return 0.5 * np.log(np.cosh(2 * K)), np.log(2.0) + 0.5 * np.log(np.cosh(2 * K))


def brute_force_decimation(K):
    """Sum over the middle spin of a three-spin segment and fit A exp(K' s1 s3)."""
    w_par = sum(np.exp(K * s * (1 + 1)) for s in (-1, 1))  # s1 = s3 = +1
    w_anti = sum(np.exp(K * s * (1 - 1)) for s in (-1, 1))  # s1 = -s3
    return 0.5 * np.log(w_par / w_anti), 0.5 * np.log(w_par * w_anti)


K0 = 1.3  # starting coupling J/T (dimensionless)
Kp, lnA = decimate_1d(K0)
Kp_bf, lnA_bf = brute_force_decimation(K0)
print("1D decimation at K = 1.3:")
print(f"  K'   formula = {Kp:.10f}   brute force = {Kp_bf:.10f}")
assert abs(Kp - Kp_bf) < 1e-12 and abs(lnA - lnA_bf) < 1e-12
assert abs(np.tanh(Kp) - np.tanh(K0) ** 2) < 1e-12

xi = lambda K: -1.0 / np.log(np.tanh(K))  # correlation length in lattice spacings  # noqa: E731
print(f"  xi(K) = {xi(K0):.5f},  xi(K') = {xi(Kp):.5f},  ratio = {xi(K0) / xi(Kp):.10f}  (b = 2)")
assert abs(xi(K0) / xi(Kp) - 2.0) < 1e-10

# free energy: ln Z / N = sum_n 2^-(n+1) ln A(K_n)
f_sum, K, flow_1d = 0.0, K0, [K0]
for n in range(60):
    Knext, lnA_n = decimate_1d(K)
    f_sum += lnA_n / 2 ** (n + 1)
    K = Knext
    flow_1d.append(K)
f_exact = np.log(2 * np.cosh(K0))
print(f"  ln Z / N from the flow = {f_sum:.12f}   exact ln(2 cosh K) = {f_exact:.12f}")
assert abs(f_sum - f_exact) < 1e-12

# %% [markdown]
# ## 2. Migdal-Kadanoff


# %%
def mk_map(K, b=2, d=2):
    """Migdal-Kadanoff recursion: move bonds (K -> b^(d-1) K), then decimate b-1 spins."""
    return np.arctanh(np.tanh(b ** (d - 1) * K) ** b)


def mk_fixed_point(b, d):
    Kstar = brentq(lambda K: mk_map(K, b, d) - K, 1e-3, 2.0)
    h = 1e-6
    slope = (mk_map(Kstar + h, b, d) - mk_map(Kstar - h, b, d)) / (2 * h)
    return Kstar, np.log(slope) / np.log(b)  # K*, y_t


def ln_tanh(K):
    """ln tanh K, written so that it stays accurate at large K."""
    return np.log1p(-2.0 / (np.exp(2 * K) + 1.0))


def mk_flow_rhs(K, d):
    """Infinitesimal (b -> 1) Migdal-Kadanoff flow dK/dl."""
    return (d - 1) * K + 0.5 * np.sinh(2 * K) * ln_tanh(K)


def mk_flow_slope(K, d):
    """d(dK/dl)/dK = (d-1) + cosh(2K) ln tanh K + 1: the exponent y_t at a fixed point."""
    return d + np.cosh(2 * K) * ln_tanh(K)


KC_EXACT = 0.5 * np.log(1 + np.sqrt(2))  # Onsager critical coupling, 2D square lattice
print("\nMigdal-Kadanoff, d = 2:          K*        y_t       nu       (exact: 0.44069, 1, 1)")
mk_rows = []
for b in (3, 2, 1.5, 1.1, 1.01):
    Ks, yt = mk_fixed_point(b, 2)
    mk_rows.append((b, Ks, 1 / yt))
    print(f"   b = {b:<5}                   {Ks:.5f}   {yt:.4f}   {1 / yt:.4f}")
Ks_inf = brentq(lambda K: mk_flow_rhs(K, 2), 0.1, 2.0)
yt_inf = mk_flow_slope(Ks_inf, 2)
assert abs(yt_inf - (mk_flow_rhs(Ks_inf + 1e-6, 2) - mk_flow_rhs(Ks_inf - 1e-6, 2)) / 2e-6) < 1e-8
yt_inf_analytic = 2 + np.sqrt(2) * np.log(np.sqrt(2) - 1)  # 2 + cosh(2K_c) ln tanh K_c
print(f"   b -> 1                       {Ks_inf:.5f}   {yt_inf:.4f}   {1 / yt_inf:.4f}")
assert abs(Ks_inf - KC_EXACT) < 1e-10, "infinitesimal MK should give the exact self-dual point"
assert abs(yt_inf - yt_inf_analytic) < 1e-9
Ks2, yt2 = mk_fixed_point(2, 2)
assert abs(Ks2 - 0.30469) < 1e-4 and abs(1 / yt2 - 1.338) < 2e-3

Ks3, yt3 = mk_fixed_point(2, 3)
print(f"Migdal-Kadanoff, d = 3, b = 2:   K* = {Ks3:.5f}, nu = {1 / yt3:.4f}   (3D Ising: K_c = 0.22165, nu = 0.62997)")

print("Near the lower critical dimension, d = 1 + eps (b -> 1):")
for eps in (0.2, 0.1, 0.05):
    Ks_e = brentq(lambda K: mk_flow_rhs(K, 1 + eps), 0.2, 50.0)
    yt_e = mk_flow_slope(Ks_e, 1 + eps)
    print(f"   eps = {eps:<5} K* = {Ks_e:.4f}  (1/(2 eps) = {0.5 / eps:.4f})   y_t/eps = {yt_e / eps:.4f}")
assert abs(Ks_e * 2 * 0.05 - 1) < 0.01 and abs(yt_e / 0.05 - 1) < 0.01

# %% [markdown]
# ## 3. Percolation


# %%
def wheatstone_polynomial():
    """Probability that the 5-bond Wheatstone bridge connects top to bottom, as coefficients
    c_n of p^n(1-p)^(5-n), by enumerating all 32 configurations.
    Bonds: 0: top-A, 1: top-B, 2: A-B (bridge), 3: A-bottom, 4: B-bottom."""
    edges = [("t", "A"), ("t", "B"), ("A", "B"), ("A", "bot"), ("B", "bot")]
    counts = np.zeros(6, dtype=int)
    for occ in product((0, 1), repeat=5):
        reached, frontier = {"t"}, ["t"]
        while frontier:
            node = frontier.pop()
            for (u, v), o in zip(edges, occ):
                if o:
                    for x, y in ((u, v), (v, u)):
                        if x == node and y not in reached:
                            reached.add(y)
                            frontier.append(y)
        if "bot" in reached:
            counts[sum(occ)] += 1
    return counts


counts = wheatstone_polynomial()
print(f"\nWheatstone bridge: number of spanning configurations with n bonds, n = 0..5: {counts}")
assert list(counts) == [0, 0, 2, 8, 5, 1]


def perc_bond(p):
    return sum(c * p**n * (1 - p) ** (5 - n) for n, c in enumerate(counts))


def perc_site_tri(p):
    return p**3 + 3 * p**2 * (1 - p)


pgrid = np.linspace(0, 1, 11)
assert np.allclose(perc_bond(pgrid), 2 * pgrid**2 + 2 * pgrid**3 - 5 * pgrid**4 + 2 * pgrid**5)

for name, f, b in (("triangular site, b = sqrt 3", perc_site_tri, np.sqrt(3)), ("square bond, b = 2", perc_bond, 2.0)):
    pstar = brentq(lambda p: f(p) - p, 0.2, 0.8)
    lam = (f(pstar + 1e-6) - f(pstar - 1e-6)) / 2e-6
    nu_p = np.log(b) / np.log(lam)
    print(f"  {name:28s} p* = {pstar:.6f} (exact 0.5)   lambda = {lam:.4f}   nu = {nu_p:.4f}  (exact 4/3)")
    assert abs(pstar - 0.5) < 1e-9
    assert abs(nu_p - 4 / 3) / (4 / 3) < 0.08
assert abs(np.log(np.sqrt(3)) / np.log(1.5) - 1.3547) < 1e-4
assert abs(np.log(2) / np.log(13 / 8) - 1.4277) < 1e-4

# %% [markdown]
# ## 4. Wilson-Fisher fixed point from the one-loop shell flow


# %%
def shell_flow(l, y, eps):
    """One-loop flow of the dimensionless mass term r and quartic coupling u (README eq. 4.5)."""
    r, u = y
    return [2 * r + u / (2 * (1 + r)), eps * u - 1.5 * u**2 / (1 + r) ** 2]


def wf_fixed_point(eps):
    rs, us = fsolve(lambda y: shell_flow(0, y, eps), [-eps / 6, 2 * eps / 3], xtol=1e-12)
    J = np.array(
        [
            [2 - us / (2 * (1 + rs) ** 2), 1 / (2 * (1 + rs))],
            [3 * us**2 / (1 + rs) ** 3, eps - 3 * us / (1 + rs) ** 2],
        ]
    )
    ev, evec = np.linalg.eig(J)
    assert np.all(np.abs(ev.imag) < 1e-12)  # both eigenvalues are real at this fixed point
    ev, evec = ev.real, evec.real
    order = np.argsort(ev)[::-1]
    return rs, us, ev[order], evec[:, order]


print("\nWilson-Fisher fixed point of the truncated one-loop flow:")
print("   eps      r*          u*         y_t        (2 - y_t)/eps   y_u/eps")
for eps in (1.0, 0.5, 0.1, 0.01):
    rs, us, ev, _ = wf_fixed_point(eps)
    print(f"   {eps:<6}  {rs:+.6f}   {us:.6f}   {ev[0]:.6f}   {(2 - ev[0]) / eps:.5f}         {ev[1] / eps:+.5f}")
    assert abs(rs + eps / (6 + eps)) < 1e-10
    assert abs(us - (2 * eps / 3) * (1 + rs) ** 2) < 1e-10
rs_s, us_s, ev_s, _ = wf_fixed_point(0.01)
assert abs((2 - ev_s[0]) / 0.01 - 1 / 3) < 5e-3, "y_t should approach 2 - eps/3"
assert abs(ev_s[1] / 0.01 + 1) < 5e-3, "the irrelevant eigenvalue should approach -eps"

EPS = 1.0  # d = 3
r_star, u_star, ev1, evec1 = wf_fixed_point(EPS)
nu_trunc = 1 / ev1[0]
nu_eps1 = 0.5 + EPS / 12
nu_eps2 = nu_eps1 + 7 * EPS**2 / 162
print(f"\nnu in d = 3:  mean field 0.5 | O(eps) {nu_eps1:.4f} | O(eps^2) {nu_eps2:.4f} | "
      f"truncated flow at eps = 1: {nu_trunc:.4f} | conformal bootstrap 0.62997")


# Measure nu from the flow itself.  Start at (r0, u0); the trajectory leaves the neighbourhood
# of the fixed point after l_exit ~ (1/y_t) ln(1/|r0 - r_c|), so xi = exp(l_exit) ~ |t|^-nu.
def exit_time(r0, u0, eps=EPS):
    hit = lambda l, y, e: abs(y[0]) - 0.5  # noqa: E731
    hit.terminal = True
    sol = solve_ivp(shell_flow, [0, 80], [r0, u0], args=(eps,), events=hit, rtol=1e-11, atol=1e-13)
    return sol.t_events[0][0], np.sign(sol.y[0, -1])


def critical_r(u0):
    """Bisection for the critical surface r_c(u0): below it the flow runs to r -> -infinity."""
    lo, hi = -0.45, 0.2
    for _ in range(70):
        mid = 0.5 * (lo + hi)
        if exit_time(mid, u0)[1] > 0:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)


nu_measured = {}
for u0 in (0.2, 1.5):
    rc = critical_r(u0)
    ts = np.array([1e-4, 1e-5, 1e-6, 1e-7])  # reduced distance from the critical surface
    lex = np.array([exit_time(rc + t, u0)[0] for t in ts])
    nu_m = -np.polyfit(np.log(ts), lex, 1)[0]
    nu_measured[u0] = (rc, nu_m, ts, lex)
    print(f"  bare u0 = {u0}:  r_c = {rc:+.6f},  nu measured from the flow = {nu_m:.4f}   (1/y_t = {nu_trunc:.4f})")
    assert abs(nu_m - nu_trunc) < 0.01, "different bare couplings must give the same exponent"

# %% [markdown]
# ## Figure

# %%
fig, ax = plt.subplots(2, 2, figsize=(11.5, 9))

a = ax[0, 0]
Kg = np.linspace(0, 1.6, 400)
a.plot(Kg, Kg, "k:", lw=0.8)
a.plot(Kg, decimate_1d(Kg)[0], "C0", label=r"$d=1$ decimation: $K'=\frac{1}{2}\ln\cosh 2K$")
a.plot(Kg, mk_map(Kg, 2, 2), "C3", label=r"$d=2$ Migdal–Kadanoff, $b=2$")
a.plot([Ks2], [Ks2], "C3o")
a.axvline(KC_EXACT, color="gray", lw=0.8, ls="--")
a.text(KC_EXACT + 0.01, 0.05, "Onsager $K_c$", color="gray")
K = 1.3  # cobweb for the chain
for _ in range(6):
    Kn = decimate_1d(K)[0]
    a.plot([K, K, Kn], [K, Kn, Kn], "C0", lw=0.7, alpha=0.7)
    K = Kn
a.set_xlim(0, 1.6)
a.set_ylim(0, 1.6)
a.set_xlabel("K")
a.set_ylabel("K'")
a.set_title("(a) Real-space maps: no fixed point in d = 1, one in d = 2")
a.legend(loc="upper left", fontsize=8.5)

a = ax[0, 1]
pg = np.linspace(0, 1, 300)
a.plot(pg, pg, "k:", lw=0.8)
a.plot(pg, perc_site_tri(pg), "C2", label=r"triangular site: $p'=3p^2-2p^3$")
a.plot(pg, perc_bond(pg), "C4", label=r"square bond: $p'=2p^2+2p^3-5p^4+2p^5$")
a.plot([0.5], [0.5], "ko")
p = 0.56
for _ in range(5):
    pn = perc_bond(p)
    a.plot([p, p, pn], [p, pn, pn], "C4", lw=0.7, alpha=0.7)
    p = pn
p = 0.44
for _ in range(5):
    pn = perc_bond(p)
    a.plot([p, p, pn], [p, pn, pn], "C4", lw=0.7, alpha=0.7)
    p = pn
a.set_xlabel("occupation probability p")
a.set_ylabel("p' of the renormalised cell")
a.set_title("(b) Percolation: unstable fixed point at $p_c=1/2$")
a.legend(loc="upper left", fontsize=8.5)

a = ax[1, 0]
rr, uu = np.meshgrid(np.linspace(-0.45, 0.3, 40), np.linspace(-0.05, 1.6, 40))
dr = 2 * rr + uu / (2 * (1 + rr))
du = EPS * uu - 1.5 * uu**2 / (1 + rr) ** 2
a.streamplot(rr, uu, dr, du, color="0.6", density=1.1, linewidth=0.7, arrowsize=0.8)
# Critical surface = the trajectories that end on the fixed point.  Integrating the flow
# backwards (towards short distances) from just beside the fixed point along the irrelevant
# eigenvector traces it out; backwards, the relevant direction is the contracting one.
v_irr = evec1[:, 1] / np.linalg.norm(evec1[:, 1])
for sgn in (+1, -1):
    y0 = np.array([r_star, u_star]) + sgn * 1e-5 * v_irr
    stop = (lambda l, y: y[1] - 1.7) if sgn * v_irr[1] > 0 else (lambda l, y: y[1] - 1e-3)
    stop.terminal = True
    back = solve_ivp(lambda l, y: [-f for f in shell_flow(l, y, EPS)], [0, 40], y0, rtol=1e-10, atol=1e-12,
                     events=stop)
    a.plot(back.y[0], back.y[1], "C3", lw=2, label="critical surface" if sgn > 0 else None)
for u_chk in (0.2, 1.5):  # the bisection values of r_c lie on the traced surface
    a.plot(nu_measured[u_chk][0], u_chk, "C3x", ms=8)
a.plot([0], [0], "ks", ms=7, label="Gaussian fixed point")
a.plot([r_star], [u_star], "C3o", ms=8, label="Wilson–Fisher fixed point")
a.set_xlim(-0.45, 0.3)
a.set_ylim(-0.05, 1.6)
a.set_xlabel(r"$\bar r=r/\Lambda^2$")
a.set_ylabel(r"$\bar u=K_d\Lambda^{-\epsilon}u$")
a.set_title(r"(c) One-loop flow in $d=3$ ($\epsilon=1$), towards long wavelengths")
a.legend(loc="upper right", fontsize=8.5)

a = ax[1, 1]
for (u0, (rc, nu_m, ts, lex)), c in zip(nu_measured.items(), ("C0", "C1")):
    a.semilogx(ts, lex, "o", color=c, label=rf"bare $\bar u_0={u0}$: slope gives $\nu={nu_m:.3f}$")
    a.semilogx(ts, np.polyval(np.polyfit(np.log(ts), lex, 1), np.log(ts)), color=c, lw=1)
a.set_xlabel(r"distance from criticality $t=\bar r_0-\bar r_c$")
a.set_ylabel(r"$\ln\xi$ = RG time to leave the fixed point")
a.set_title(r"(d) $\xi\sim t^{-\nu}$ with the same $\nu$ for different microscopic couplings")
a.legend(fontsize=8.5)
fig.tight_layout()
fig.savefig(FIG / "rg_flows.png", dpi=150, bbox_inches="tight")
plt.close(fig)
print("\nSaved figures/rg_flows.png")
