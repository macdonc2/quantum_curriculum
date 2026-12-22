"""Module 28, script 03: the Page curve, and the Ryu-Takayanagi formula in AdS3.

What the script computes
------------------------
1. Page curve of a qubit "black hole" (README Section 7).  N = 14 qubits start in a product state
   (the star that collapsed).  Before each emission the qubits still in the hole are scrambled by
   a brickwork circuit of Haar-random two-qubit gates; then one qubit is moved to the radiation R.
   The entanglement entropy S(R) after k emissions is compared with
     - Page's exact average for a Haar-random state (README eq. 7.1)
         <S_k> = sum_{j=n+1}^{mn} 1/j - (m-1)/(2n),  m = 2^min(k,N-k), n = 2^max(k,N-k);
     - Hawking's semiclassical answer, k ln 2 (each emitted qubit entangled with a partner inside);
     - the coarse-grained black-hole entropy (N - k) ln 2, which bounds S(R) if evolution is unitary.
   It then converts the curve to time for a 4D Schwarzschild hole: S_BH(t) = S0 (1 - t/tau)^(2/3)
   and coarse-grained radiation entropy r (S0 - S_BH) with r = 4/3 (black-body emission).

2. Holographic entanglement entropy (README Section 9).  On a constant-time slice of the planar BTZ
   black hole, ds^2 = (L^2/z^2)(dz^2/f(z) + dx^2), f = 1 - z^2/z_h^2 (Poincare AdS3 when z_h -> inf),
   the script finds the geodesic anchored at x = +-l/2 on the cutoff surface z = eps by quadrature
   of the first integral, computes its regulated length, and checks the RT formula
   S = Length/4G against the CFT results with c = 3L/2G (Brown-Henneaux, README eq. 9.2):
       vacuum:       S = (c/3) ln(l/eps)
       temperature:  S = (c/3) ln[(beta/(pi eps)) sinh(pi l/beta)],  beta = 2 pi z_h.
   On a circle of circumference Lc the homology constraint makes S(A) = min(S_conn(l), S_conn(Lc - l) + S_BH),
   the "entanglement plateau", and the Araki-Lieb inequality |S_A - S_Ac| <= S_thermal is saturated.

Units: entropies in nats; in part 2 lengths are in units of the AdS radius L = 1 and c/3 = L/2G.

Expect: all assertions pass in about 15 s; figure figures/page_curve_and_rt.png.

Run from the repository root:
  .venv/bin/python modules/28-curved-spacetime-holography/code/03_page_curve_and_ryu_takayanagi.py
"""
# %%
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)
rng = np.random.default_rng(28)

# %% [markdown]
# ## Part 1: Page curve of a scrambling qubit black hole


# %%
def haar_unitary(dim):
    """Haar-random unitary (QR of a complex Gaussian matrix, with the phase fix)."""
    z = (rng.normal(size=(dim, dim)) + 1j * rng.normal(size=(dim, dim))) / np.sqrt(2)
    q, r = np.linalg.qr(z)
    return q * (np.diag(r) / np.abs(np.diag(r)))


def apply_2q(psi, gate, i, n):
    """Apply a 4x4 gate to qubits (i, i+1) of an n-qubit state stored as a tensor of shape (2,)*n."""
    g = gate.reshape(2, 2, 2, 2)
    psi = np.tensordot(g, psi, axes=([2, 3], [i, i + 1]))
    return np.moveaxis(psi, [0, 1], [i, i + 1])


def scramble(psi, qubits, depth):
    """Brickwork of Haar two-qubit gates on the listed (contiguous) qubits."""
    q0, q1 = qubits[0], qubits[-1]
    for layer in range(depth):
        for i in range(q0 + layer % 2, q1, 2):
            psi = apply_2q(psi, haar_unitary(4), i, psi.ndim)
    return psi


def entropy_first_k(psi, k):
    """Entanglement entropy (nats) of qubits 0..k-1 (the radiation) with the rest."""
    n = psi.ndim
    if k in (0, n):
        return 0.0
    s = np.linalg.svd(psi.reshape(2**k, 2 ** (n - k)), compute_uv=False) ** 2
    s = s[s > 1e-15]
    return float(-np.sum(s * np.log(s)))


def page_mean(k, N):
    """Page's exact mean entanglement entropy of k qubits out of N in a Haar-random state."""
    m, n = 2 ** min(k, N - k), 2 ** max(k, N - k)
    return np.sum(1.0 / np.arange(n + 1, m * n + 1)) - (m - 1) / (2 * n)


N = 14  # qubits in the system (black hole + radiation)
runs = 8
S_evap = np.zeros((runs, N + 1))
for r in range(runs):
    psi = np.zeros((2,) * N, dtype=complex)
    psi[(0,) * N] = 1.0  # product state: the collapsing star
    # Radiation is qubits 0..k-1; the hole is qubits k..N-1.  Emission = moving the boundary by one.
    for k in range(N + 1):
        S_evap[r, k] = entropy_first_k(psi, k)
        if k < N - 1:
            psi = scramble(psi, list(range(k, N)), depth=N - k)  # scramble what is still inside
S_mean = S_evap.mean(axis=0)
S_page = np.array([page_mean(k, N) for k in range(N + 1)])
ks = np.arange(N + 1)
print("Part 1: Page curve, N = 14 qubits, mean over", runs, "evaporation runs")
print("   k   S(R) sim   Page mean   Hawking k ln2   (N-k) ln2")
for k in ks:
    print(f"  {k:2d}   {S_mean[k]:8.4f}   {S_page[k]:9.4f}   {k*np.log(2):12.4f}   {(N-k)*np.log(2):9.4f}")
assert np.max(np.abs(S_mean - S_page)) < 0.05
assert abs(page_mean(7, 14) - (7 * np.log(2) - 0.5)) < 2e-3  # ln m - m/(2n) at the midpoint

# 4D Schwarzschild in time: Page time for r = 4/3
r_ratio = 4.0 / 3.0
t = np.linspace(0, 1, 1001)  # t / tau_evap
S_bh = (1 - t) ** (2 / 3)  # S_BH / S0
S_hawk = r_ratio * (1 - S_bh)  # coarse-grained radiation entropy / S0
S_pagecurve = np.minimum(S_hawk, S_bh)
t_page = 1 - (r_ratio / (1 + r_ratio)) ** 1.5
print(f"  4D Schwarzschild, r = 4/3: Page time t/tau = {t_page:.4f}, peak S(R)/S0 = {r_ratio/(1+r_ratio):.4f}")
assert abs(t[np.argmax(S_pagecurve)] - t_page) < 2e-3

# %% [markdown]
# ## Part 2: Ryu-Takayanagi in AdS3


# %%
def geodesic(zstar, zh, eps):
    """Boundary separation l and regulated length (units of L) of the BTZ geodesic with turning point zstar.

    With z = zstar sin(theta), the first integral x' = z / (sqrt(f) sqrt(zstar^2 - z^2)) gives
      l/2      = int_0^{pi/2} zstar sin(theta) / sqrt(f) d theta
      Length/2 = int_{theta_eps}^{pi/2} d theta / (sin(theta) sqrt(f)),  sin(theta_eps) = eps/zstar.
    The divergent part int d theta / sin theta = -ln tan(theta_eps/2) is done analytically.
    """
    f = (lambda z: 1.0) if zh is None else (lambda z: 1.0 - (z / zh) ** 2)
    half_l = quad(lambda th: zstar * np.sin(th) / np.sqrt(f(zstar * np.sin(th))), 0, np.pi / 2, limit=200)[0]
    finite = quad(lambda th: (1 / np.sqrt(f(zstar * np.sin(th))) - 1) / np.sin(th) if th > 0 else 0.0,
                  0, np.pi / 2, limit=200)[0]
    th_eps = np.arcsin(eps / zstar)
    half_len = -np.log(np.tan(th_eps / 2)) + finite
    # the cutoff also removes the slice theta < theta_eps from the finite integral: O(eps^2) correction
    return 2 * half_l, 2 * half_len


def length_for_l(l, zh, eps):
    """Regulated geodesic length for boundary interval length l (root-find the turning point)."""
    zmax = 4 * l if zh is None else zh * (1 - 1e-12)
    zs = brentq(lambda z: geodesic(z, zh, eps)[0] - l, 1.01 * eps, zmax, xtol=1e-13)
    return geodesic(zs, zh, eps)[1]


eps = 1e-6  # UV cutoff (units of L); finite-cutoff corrections are O(eps^2/l^2)
c_over_3 = 1.0  # we quote S in units of c/3 = L/(2G), i.e. S = Length / 2 when L = 1
print("\nPart 2: geodesic lengths vs CFT entanglement entropies (S in units of c/3)")
ls = np.array([0.01, 0.03, 0.1, 0.3, 1.0])
worst = 0.0
for l in ls:
    S_num = length_for_l(l, None, eps) / 2  # Length/4G = (Length/L)(c/6) = (c/3)(Length/2)
    S_cft = np.log(l / eps)
    worst = max(worst, abs(S_num - S_cft))
    print(f"  vacuum   l = {l:5.2f}:  Length/2 = {S_num:.6f}   ln(l/eps) = {S_cft:.6f}")
assert worst < 1e-5

zh = 0.25  # horizon: beta = 2 pi zh
beta = 2 * np.pi * zh
lb = np.linspace(0.02, 4.0, 40)
S_btz = np.array([length_for_l(l, zh, eps) / 2 for l in lb])
S_btz_cft = np.log(beta / (np.pi * eps) * np.sinh(np.pi * lb / beta))
err = np.max(np.abs(S_btz - S_btz_cft))
print(f"  BTZ (beta = {beta:.4f}): max |Length/2 - ln[(beta/pi eps) sinh(pi l/beta)]| = {err:.1e} over l in [0.02, 4]")
assert err < 1e-5
s_th = np.pi / beta  # thermal entropy density in units of c/3: (pi c/3)(1/beta)
slope = np.polyfit(lb[lb > 2.5], S_btz[lb > 2.5], 1)[0]
print(f"  large-l slope dS/dl = {slope:.6f}, thermal entropy density pi/beta = {s_th:.6f} (units of c/3)")
assert abs(slope - s_th) < 1e-4  # coth(pi l/beta) - 1 < 1e-4 for l > 2.5

# Compact boundary of circumference Lc: homology constraint and the entanglement plateau
Lc = 2.0
S_BH = s_th * Lc  # horizon length / 4G, the Cardy entropy, in units of c/3


def S_conn(l):
    return np.log(beta / (np.pi * eps) * np.sinh(np.pi * l / beta))


lfrac = np.linspace(0.005, 0.995, 400)
SA = np.minimum(S_conn(lfrac * Lc), S_conn((1 - lfrac) * Lc) + S_BH)
SAc = np.minimum(S_conn((1 - lfrac) * Lc), S_conn(lfrac * Lc) + S_BH)
l_switch = brentq(lambda x: S_conn(x * Lc) - S_conn((1 - x) * Lc) - S_BH, 0.5, 0.9999)
print(f"  circle Lc = {Lc}: RT surface switches to (complement + horizon) at l/Lc = {l_switch:.4f}")
assert np.all(np.abs(SA - SAc) <= S_BH + 1e-12)  # Araki-Lieb
assert np.isclose(np.max(np.abs(SA - SAc)), S_BH, rtol=1e-9)  # saturated on the plateau

# %% [markdown]
# ## Figure

# %%
fig, ax = plt.subplots(1, 3, figsize=(15, 4.3))
for r in range(runs):
    ax[0].plot(ks, S_evap[r], color="C0", alpha=0.25, lw=0.8)
ax[0].plot(ks, S_mean, "o", color="C0", label="scrambling qubit hole (runs, mean)")
ax[0].plot(ks, S_page, "k-", lw=1.2, label="Page average")
ax[0].plot(ks, ks * np.log(2), "C3--", label=r"Hawking: $k\ln 2$")
ax[0].plot(ks, (N - ks) * np.log(2), "C2:", label=r"$S_{\rm BH}=(N-k)\ln 2$")
ax[0].set_ylim(0, 6)
ax[0].set_xlabel("qubits emitted $k$")
ax[0].set_ylabel(r"$S(R)$ (nats)")
ax[0].set_title(f"Page curve, N = {N}")
ax[0].legend(fontsize=7.5)

ax[1].plot(t, S_bh, "C2:", label=r"$S_{\rm BH}(t)/S_0$")
ax[1].plot(t, S_hawk, "C3--", label=r"Hawking radiation, $(4/3)(S_0-S_{\rm BH})$")
ax[1].plot(t, S_pagecurve, "k-", lw=2, label="unitary bound (Page curve)")
ax[1].axvline(t_page, color="gray", lw=0.8)
ax[1].text(t_page + 0.01, 1.05, f"Page time\n{t_page:.3f} $\\tau$", fontsize=8)
ax[1].set_xlabel(r"$t/\tau_{\rm evap}$")
ax[1].set_ylabel("entropy / $S_0$")
ax[1].set_title("4D Schwarzschild evaporation")
ax[1].legend(fontsize=7.5)

ax[2].plot(lfrac, SA - np.log(Lc / eps), "k-", lw=2, label=r"$S_A$ (RT with homology)")
ax[2].plot(lfrac, S_conn(lfrac * Lc) - np.log(Lc / eps), "C0--", lw=1, label="connected geodesic only")
ax[2].plot(lfrac, S_conn((1 - lfrac) * Lc) + S_BH - np.log(Lc / eps), "C1:", lw=1, label="complement + horizon")
ax[2].set_ylim(-4, 7)
ax[2].set_xlabel(r"$l/L_c$")
ax[2].set_ylabel(r"$S_A/(c/3) - \ln(L_c/\epsilon)$")
ax[2].set_title(f"BTZ on a circle, $L_c/\\beta$ = {Lc/beta:.2f}: entanglement plateau")
ax[2].legend(fontsize=7.5)
fig.tight_layout()
fig.savefig(FIG / "page_curve_and_rt.png", dpi=150, bbox_inches="tight")
print("\nSaved", FIG / "page_curve_and_rt.png")
print("All checks passed.")
