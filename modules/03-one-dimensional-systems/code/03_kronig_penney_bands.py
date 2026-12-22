"""
Module 03, script 3: Bloch bands of the Kronig-Penney model and the stop
bands of a finite periodic stack.

What it computes
----------------
Energy bands of a periodic array of rectangular wells and barriers (a
GaAs/AlGaAs superlattice), three independent ways, and the transmission of a
finite stack of N periods.

Equations used (README numbering)
---------------------------------
* Bloch condition cos(q a) = Tr M / 2 = F(E):                eq. (8.2)
* Kronig-Penney function F(E):                               eq. (8.3)
* Dirac-comb limit cos(qa) = cos(ka) + P sin(ka)/(ka):       eq. (8.4)
* effective mass from F'(E) at a band edge:                  eq. (8.6)
* N-period transmission (Chebyshev identity):                eq. (8.7)
* tight-binding band E0 - 2 t cos(q a):                      eq. (8.8)

Self-checks (asserted)
----------------------
1. the closed-form F(E) equals half the trace of the unit-cell propagator;
2. band energies from F(E) = cos(qa) agree with a direct diagonalisation of a
   finite-difference Hamiltonian with Bloch-periodic boundary conditions;
3. thin, tall barriers at fixed area reproduce the Dirac-comb formula;
4. the band-edge effective mass from F'(E) agrees with the numerical
   curvature of E(q);
5. the transmission of N periods computed by multiplying N propagators equals
   the Chebyshev closed form, and is exponentially small inside the gaps;
6. the lowest miniband is a cosine to within a few per cent of its width
   (tight-binding limit).

Run from the repository root:
    .venv/bin/python modules/03-one-dimensional-systems/code/03_kronig_penney_bands.py
"""

# %%
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import constants as const
from scipy.optimize import brentq

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)

HBAR = const.hbar  # J s
M_E = const.m_e  # kg
EV = const.e  # J per eV
C2 = HBAR**2 / (2 * M_E) / EV * 1e18  # hbar^2/(2 m_e), eV nm^2

# %% [markdown]
# ## The superlattice
#
# Period a = w + b: a GaAs well of width w (V = 0) and an Al(0.3)Ga(0.7)As
# barrier of width b (V = V0).  Uniform effective mass.

# %%
M_STAR = 0.067  # effective mass, m_e
C = C2 / M_STAR  # hbar^2/(2 m*), eV nm^2
V0 = 0.23  # barrier height, eV
w = 5.0  # well width, nm
b = 2.0  # barrier width, nm
a = w + b  # period, nm


def kp_function(E, V0=V0, w=w, b=b, c=C):
    """Kronig-Penney function F(E) = cos(q a), eq. (8.3).  Valid above and below the barrier."""
    E = np.asarray(E, dtype=complex)
    k = np.sqrt(E / c)  # wavenumber in the well, nm^-1
    k2 = np.sqrt((E - V0) / c)  # wavenumber in the barrier (i kappa below V0), nm^-1
    F = np.cos(k * w) * np.cos(k2 * b) - (k**2 + k2**2) / (2 * k * k2) * np.sin(k * w) * np.sin(k2 * b)
    return F.real


def cell_propagator(E, V0=V0, w=w, b=b, c=C):
    """Propagator of (psi, psi') across one period: well then barrier.  E array -> (..., 2, 2)."""
    E = np.asarray(E, dtype=complex)

    def layer(V, d):
        k = np.sqrt((E - V) / c)
        P = np.empty(E.shape + (2, 2), dtype=complex)
        P[..., 0, 0] = np.cos(k * d)
        P[..., 0, 1] = d * np.sinc(k * d / np.pi)
        P[..., 1, 0] = -(k**2) * d * np.sinc(k * d / np.pi)
        P[..., 1, 1] = np.cos(k * d)
        return P

    return layer(V0, b) @ layer(0.0, w)


# %% [markdown]
# ## Check 1: F(E) is half the trace of the unit-cell propagator

# %%
E = np.linspace(1e-4, 1.3, 26001)  # energies, eV
E = E[np.abs(E - V0) > 1e-9]
F = kp_function(E)
M = cell_propagator(E)
half_trace = 0.5 * (M[..., 0, 0] + M[..., 1, 1]).real
assert np.max(np.abs(F - half_trace)) < 1e-10
assert np.max(np.abs(np.linalg.det(M) - 1)) < 1e-9  # unimodular: flux conservation
print("F(E) = Tr M / 2 verified; det M = 1")


# %% [markdown]
# ## Band edges
#
# Allowed energies have |F| <= 1.  Edges are the roots of F = +1 (zone centre,
# q = 0) and F = -1 (zone boundary, q = pi/a).

# %%
def band_edges(E, F, func):
    """Refine every crossing of F = +-1 on the sampled grid.  Returns sorted (energy, sign) pairs."""
    edges = []
    for s in (+1.0, -1.0):
        g = F - s
        for i in np.where(g[:-1] * g[1:] < 0)[0]:
            edges.append((brentq(lambda e: func(e) - s, E[i], E[i + 1], xtol=1e-14), s))
    return sorted(edges)


edges = band_edges(E, F, kp_function)
bands = [(edges[i][0], edges[i + 1][0]) for i in range(0, len(edges) - 1, 2)]
print("\nminibands of the 5 nm / 2 nm GaAs/AlGaAs superlattice (energies from the GaAs band edge):")
for j, (lo, hi) in enumerate(bands):
    gap = f", gap above = {1e3*(bands[j+1][0]-hi):7.2f} meV" if j + 1 < len(bands) else ""
    print(f"  band {j+1}: {lo*1e3:8.3f} to {hi*1e3:8.3f} meV, width {1e3*(hi-lo):7.3f} meV{gap}")


def band_energy(q, lo, hi):
    """E(q) in the band [lo, hi] from F(E) = cos(q a).  F is monotonic inside a band."""
    target = np.cos(q * a)
    f_lo, f_hi = kp_function(lo) - target, kp_function(hi) - target
    if f_lo * f_hi >= 0:  # q sits on a band edge (to rounding error)
        return lo if abs(f_lo) < abs(f_hi) else hi
    return brentq(lambda e: kp_function(e) - target, lo, hi, xtol=1e-15)


# %% [markdown]
# ## Check 2: direct diagonalisation with Bloch boundary conditions
#
# Write psi = exp(i q x) u(x) with u periodic.  On one period with N grid
# points the finite-difference Hamiltonian is tridiagonal plus two corner
# elements carrying the Bloch phases exp(+-i q a).

# %%
def bloch_fd_levels(q, N, n_levels):
    h = a / N  # grid spacing, nm
    x = (np.arange(N) + 0.5) * h  # cell-centred grid so that both interfaces lie midway between points
    V = np.where(x < w, 0.0, V0)
    H = np.zeros((N, N), dtype=complex)
    idx = np.arange(N)
    H[idx, idx] = 2 * C / h**2 + V
    H[idx[:-1], idx[1:]] = -C / h**2
    H[idx[1:], idx[:-1]] = -C / h**2
    H[0, N - 1] = -C / h**2 * np.exp(-1j * q * a)  # psi_{-1} = exp(-i q a) psi_{N-1}
    H[N - 1, 0] = -C / h**2 * np.exp(+1j * q * a)  # psi_{N}  = exp(+i q a) psi_{0}
    return np.linalg.eigvalsh(H)[:n_levels]


q_test = np.array([0.0, 0.25, 0.5, 0.75, 1.0]) * np.pi / a  # Bloch wavenumbers, nm^-1
max_err = 0.0
for q in q_test:
    E_fd = bloch_fd_levels(q, 700, 3)
    E_kp = np.array([band_energy(q, lo, hi) for lo, hi in bands[:3]])
    max_err = max(max_err, np.max(np.abs(E_fd - E_kp)))
print(f"\nBloch finite differences vs Kronig-Penney, 3 bands, 5 q values: max difference = {max_err*1e3:.4f} meV")
assert max_err < 1e-4  # 0.1 meV

# %% [markdown]
# ## Check 3: Dirac-comb limit
#
# b -> 0 and V0 -> infinity at fixed g = V0 b gives
# cos(q a) = cos(k a) + P sin(k a) / (k a), with P = m g a / hbar^2.

# %%
g = V0 * b  # barrier area, eV nm
a_comb = a  # period, nm
P_comb = g * a_comb / (2 * C)  # dimensionless comb strength m g a / hbar^2
E_c = np.linspace(0.005, 0.6, 400)
k_c = np.sqrt(E_c / C)
F_comb = np.cos(k_c * a_comb) + P_comb * np.sin(k_c * a_comb) / (k_c * a_comb)
print(f"\nDirac comb with the same barrier area: P = {P_comb:.3f}")
prev = None
for b_thin in (0.2, 0.02, 0.002):
    F_thin = kp_function(E_c, V0=g / b_thin, w=a_comb - b_thin, b=b_thin)
    err = np.max(np.abs(F_thin - F_comb))
    print(f"  barrier width {b_thin:5.3f} nm: max |F - F_comb| = {err:.2e}")
    if prev is not None:
        assert err < 0.2 * prev  # first-order convergence in b
    prev = err
assert prev < 2e-3

# %% [markdown]
# ## Check 4: effective mass at the band edges
#
# Near an edge E_0, cos(q a) = F(E) expands to
# E - E_0 = hbar^2 (q - q_0)^2 / (2 m_eff) with m_eff = -/+ hbar^2 F'(E_0) / a^2
# (upper sign at q_0 = 0, lower at q_0 = pi/a), eq. (8.6).

# %%
def dF(E0, dE=1e-7):
    return (kp_function(E0 + dE) - kp_function(E0 - dE)) / (2 * dE)


print("\nband-edge effective masses (units of the bulk m* = 0.067 m_e):")
for j, (lo, hi) in enumerate(bands[:2]):
    for E0, where in ((lo, "bottom"), (hi, "top")):
        s = np.sign(kp_function(E0))  # +1: q0 = 0, -1: q0 = pi/a
        q0 = 0.0 if s > 0 else np.pi / a
        m_formula = -s * 2 * C * dF(E0) / a**2  # m_eff / m*  (hbar^2 = 2 C m*)
        dq = 0.004 * np.pi / a  # small offset in q, nm^-1
        E1 = band_energy(q0 + dq if s > 0 else q0 - dq, lo, hi)
        m_numeric = C * dq**2 / (E1 - E0)  # from E - E0 = C dq^2 / (m_eff/m*)
        print(f"  band {j+1} {where:6s} (q0 a/pi = {q0*a/np.pi:.0f}): m_eff/m* = {m_formula:8.3f} (F'), {m_numeric:8.3f} (curvature)")
        assert abs(m_formula - m_numeric) / abs(m_formula) < 0.01

# %% [markdown]
# ## Check 5: a finite stack of N periods
#
# With leads at V = 0 on both sides, T_N = 1 / (1 + |M12|^2-type term); the
# Chebyshev identity for powers of a unimodular matrix gives
# 1/T_N = 1 + (1/T_1 - 1) [sin(N q a) / sin(q a)]^2,
# with q complex in a gap, where the ratio grows like exp(N |Im q| a).

# %%
def transmission_from_propagator(P, E):
    """T for leads at V = 0 on both sides: |t|^2 with t = 2 i k / (i k (p11 + p22) - p21 + k^2 p12)."""
    k = np.sqrt(np.asarray(E, dtype=complex) / C)
    t = 2j * k / (1j * k * (P[..., 0, 0] + P[..., 1, 1]) - P[..., 1, 0] + k**2 * P[..., 0, 1])
    return np.abs(t) ** 2


# symmetric cell: half well, barrier, half well, so that the stack starts and ends in GaAs
def symmetric_cell(E):
    E = np.asarray(E, dtype=complex)

    def layer(V, d):
        k = np.sqrt((E - V) / C)
        P = np.empty(E.shape + (2, 2), dtype=complex)
        P[..., 0, 0] = np.cos(k * d)
        P[..., 0, 1] = d * np.sinc(k * d / np.pi)
        P[..., 1, 0] = -(k**2) * d * np.sinc(k * d / np.pi)
        P[..., 1, 1] = np.cos(k * d)
        return P

    return layer(0.0, w / 2) @ layer(V0, b) @ layer(0.0, w / 2)


Et = np.linspace(1e-3, 0.6, 6000)  # energies, eV
Et = Et[np.abs(Et - V0) > 1e-9]
M1 = symmetric_cell(Et)
T1 = transmission_from_propagator(M1, Et)
Ft = kp_function(Et)
qa = np.arccos(Ft.astype(complex))  # complex Bloch phase q a
T_stack = {}
for N in (2, 5, 20):
    MN = np.linalg.matrix_power(M1, N)
    T_direct = transmission_from_propagator(MN, Et)
    ratio = np.sin(N * qa) / np.sin(qa)
    T_cheb = 1.0 / (1.0 + (1.0 / T1 - 1.0) * np.abs(ratio) ** 2)
    ok = np.abs(np.abs(Ft) - 1) > 1e-4  # skip the removable 0/0 at the band edges
    err = np.max(np.abs(T_direct[ok] - T_cheb[ok]))
    print(f"N = {N:2d} periods: max |T_direct - T_Chebyshev| = {err:.2e}")
    assert err < 1e-7
    T_stack[N] = T_direct
in_gap = (Et > bands[0][1] + 0.01) & (Et < bands[1][0] - 0.01)
print(f"largest T inside the first gap for N = 20: {np.max(T_stack[20][in_gap]):.2e}")
assert np.max(T_stack[20][in_gap]) < 1e-6
# decay per period in mid-gap: |Im q| a = arccosh|F|
E_mid = 0.5 * (bands[0][1] + bands[1][0])
print(f"mid-gap energy {E_mid*1e3:.1f} meV: |F| = {abs(kp_function(E_mid)):.3f}, amplitude decay per period exp(-{np.arccosh(abs(kp_function(E_mid))):.3f})")

# %% [markdown]
# ## Check 6: tight-binding limit
#
# With thick barriers each well keeps its own level E_0 and neighbouring wells
# are coupled by a small tunnelling amplitude t: E(q) = E_0 - 2 t cos(q a),
# eq. (8.8).  Two such wells in isolation form a doublet split by 2t (section
# 7), so the miniband width 4t should be twice the double-well splitting.

# %%
def cosine_fit(lo, hi, b_here):
    """Sample E(q) across the band and return (max deviation from a cosine)/(band width), and v_max."""
    a_here = w + b_here
    qs = np.linspace(0, np.pi / a_here, 41)  # Bloch wavenumbers across half the zone, nm^-1
    Eq = [lo]
    for q in qs[1:-1]:
        Eq.append(brentq(lambda e: kp_function(e, b=b_here) - np.cos(q * a_here), lo, hi, xtol=1e-15))
    Eq = np.array(Eq + [hi])
    E_tb = 0.5 * (lo + hi) - 0.5 * (hi - lo) * np.cos(qs * a_here)
    v_max = np.max(np.gradient(Eq, qs)) * EV * 1e-9 / HBAR  # maximum group velocity (1/hbar) dE/dq, m/s
    return np.max(np.abs(Eq - E_tb)) / (hi - lo), v_max


def double_well_splitting(b_here):
    """Ground doublet of two wells (width w) separated by a barrier b_here, outer barriers infinitely thick."""

    def condition(E, parity):
        k = np.sqrt(E / C)
        kap = np.sqrt((V0 - E) / C)
        A = np.cosh(kap * b_here / 2) if parity == "even" else np.sinh(kap * b_here / 2)  # psi at barrier edge
        B = (kap / k) * (np.sinh(kap * b_here / 2) if parity == "even" else np.cosh(kap * b_here / 2))  # psi'/k
        psi = A * np.cos(k * w) + B * np.sin(k * w)  # at the outer edge of the well
        dpsi = k * (-A * np.sin(k * w) + B * np.cos(k * w))
        return dpsi + kap * psi  # zero when the solution decays outside

    E_top = C * (np.pi / w) ** 2  # infinite-well level: upper bound for the ground doublet, eV
    E_grid = np.linspace(1e-4, min(E_top, V0) - 1e-4, 4000)
    out = []
    for parity in ("even", "odd"):
        vals = condition(E_grid, parity)
        i = np.where(vals[:-1] * vals[1:] < 0)[0][0]
        out.append(brentq(condition, E_grid[i], E_grid[i + 1], args=(parity,), xtol=1e-15))
    return out[1] - out[0]


dev_thin, v_max = cosine_fit(*bands[0], b)
print(f"\nlowest miniband, b = {b:.0f} nm: width {1e3*(bands[0][1]-bands[0][0]):.2f} meV, deviation from a cosine {100*dev_thin:.1f} % of the width")
print(f"  maximum group velocity (1/hbar) dE/dq = {v_max:.3e} m/s")
b_thick = 5.0  # thick barrier, nm
E_thick = np.linspace(1e-4, 0.2, 40001)
edges_thick = band_edges(E_thick, kp_function(E_thick, b=b_thick), lambda e: kp_function(e, b=b_thick))
lo_t, hi_t = edges_thick[0][0], edges_thick[1][0]
dev_thick, _ = cosine_fit(lo_t, hi_t, b_thick)
split = double_well_splitting(b_thick)
print(f"lowest miniband, b = {b_thick:.0f} nm: {lo_t*1e3:.3f} to {hi_t*1e3:.3f} meV, width 4t = {1e3*(hi_t-lo_t):.3f} meV")
print(f"  deviation from a cosine {100*dev_thick:.2f} % of the width; 2 x double-well splitting = {2e3*split:.3f} meV")
assert dev_thick < 0.06 and dev_thick < dev_thin / 2
assert abs((hi_t - lo_t) - 2 * split) / (hi_t - lo_t) < 0.05

# %%
fig, ax = plt.subplots(1, 3, figsize=(14, 4.6), sharey=True)
Ep = Et * 1e3
ax[0].plot(Ft, Ep, lw=1.4)
ax[0].axvline(1, color="k", lw=0.8)
ax[0].axvline(-1, color="k", lw=0.8)
ax[0].set_xlim(-4, 4)
ax[0].set_xlabel(r"$F(E) = \frac{1}{2}\mathrm{Tr}\,M$")
ax[0].set_ylabel("$E$ (meV)")
ax[0].set_title("Kronig-Penney function")
for lo_, hi_ in bands:
    for axis in ax:
        axis.axhspan(lo_ * 1e3, min(hi_, 0.6) * 1e3, color="C0", alpha=0.12)
for lo_, hi_ in bands:  # E(q) band by band, sampled from edge to edge so the curves close at q = 0 and pi/a
    E_band = np.linspace(lo_, min(hi_, 0.6), 400)  # energies within the band, eV
    q_band = np.arccos(np.clip(kp_function(E_band), -1, 1)) / np.pi  # q a / pi in [0, 1]
    q_full = np.concatenate([-q_band, q_band])
    E_full = np.concatenate([E_band, E_band]) * 1e3  # meV
    order_q = np.argsort(q_full)
    ax[1].plot(q_full[order_q], E_full[order_q], "C0", lw=1.6)
k_free = np.sqrt(Et / C) * a / np.pi  # free-particle k a / pi folded into the first zone
folded = np.abs(((k_free + 1) % 2) - 1)
ax[1].plot(folded, Ep, "k:", lw=0.8)
ax[1].plot(-folded, Ep, "k:", lw=0.8, label="free particle (folded)")
ax[1].set_xlabel(r"$qa/\pi$")
ax[1].set_title("Bands in the reduced zone")
ax[1].legend(loc="upper center", fontsize=8)
for N, col in ((2, "C2"), (5, "C1"), (20, "C3")):
    ax[2].semilogx(np.maximum(T_stack[N], 1e-12), Ep, col, lw=1.0, label=f"$N$ = {N}")
ax[2].set_xlim(1e-10, 3)
ax[2].set_xlabel("transmission of $N$ periods")
ax[2].set_title("Stop bands of a finite stack")
ax[2].legend(loc="lower left", fontsize=8)
ax[0].set_ylim(0, 600)
fig.tight_layout()
fig.savefig(FIG / "kronig_penney_bands.png", dpi=150, bbox_inches="tight")
plt.close(fig)

print("all checks passed")
