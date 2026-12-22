"""
Module 03, script 1: transfer matrices, tunnelling and resonant tunnelling.

What it computes
----------------
A general transfer-matrix (propagator) solver for the time-independent
Schrodinger equation in an arbitrary piecewise-constant ("layered") potential,
with an optional layer-dependent effective mass.  This is the quantum twin of
the Thomson-Haskell propagator for SH waves or acoustic waves in a stack of
homogeneous layers.

Equations used (README numbering)
---------------------------------
* layer propagator for the state vector (psi, psi'/m):      eq. (5.1)
* reflection/transmission amplitudes from the propagator:   eq. (5.3)
* rectangular barrier, analytic transmission:               eqs. (4.4), (4.5)
* Fabry-Perot composition of two scatterers:                eq. (6.1)
* Gamow / WKB exponent and the Fowler-Nordheim exponent:    eqs. (4.7), (W5.1)
* Green's function from the scattering solutions:           eqs. (5.7)-(5.9)

Self-checks (asserted)
----------------------
1. potential step and rectangular barrier against the closed forms;
2. flux conservation R + T = 1 for every structure;
3. a staircase approximation to the smooth sech^2 (Eckart) barrier converges
   to the exact transmission as (number of slabs)^-2;
4. double barrier: the full propagator equals the Fabry-Perot composition of
   two single barriers; the resonance has T = 1 and its width agrees with
   (T1 + T2) / (d phi / dE);
5. field emission: the slope of ln T against 1/F for a triangular barrier
   reproduces the Fowler-Nordheim constant b = (4/3) sqrt(2 m_e) / (e hbar)
   to 3 % (the residual is the field dependence of the prefactor);
6. flash memory: the closed-form Gamow exponent of a trapezoidal oxide barrier
   equals direct quadrature of eq. (4.7);
7. scanning tunnelling microscope: the exact transmission of a 4.5 eV vacuum
   gap falls by exp(2 kappa * 1 angstrom) = 8.8 per angstrom of gap;
8. Green's function: the retarded G(x, x'; E), computed independently by
   inverting the finite-difference Hamiltonian with exact outgoing-wave
   (lead self-energy) boundaries, equals the closed form for a free particle
   and returns the transfer-matrix transmission amplitude through eq. (5.9);
   the Dyson equation for a delta barrier gives t = 1/(1 + i beta).

It also prints the numbers quoted in the README for worked examples 1, 4
and 5.

Run from the repository root:
    .venv/bin/python modules/03-one-dimensional-systems/code/01_transfer_matrix_tunnelling.py
"""

# %%
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import constants as const
from scipy.optimize import brentq, minimize_scalar

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)

# %% [markdown]
# ## Units
#
# Lengths in nm, energies in eV.  The only dimensional constant needed is
# hbar^2 / (2 m_e) in eV nm^2, so that k = sqrt(m_rel (E - V) / C2) is in nm^-1.

# %%
HBAR = const.hbar  # reduced Planck constant, J s
M_E = const.m_e  # electron mass, kg
EV = const.e  # 1 eV in J (also the elementary charge in C)
C2 = HBAR**2 / (2 * M_E) / EV * 1e18  # hbar^2/(2 m_e), eV nm^2  (= 0.0381)
print(f"hbar^2/(2 m_e) = {C2:.6f} eV nm^2")


# %% [markdown]
# ## The solver
#
# In a layer of constant potential V_j, mass m_j and thickness d_j the state
# vector (psi, psi'/m) is carried across by the real, unimodular matrix
#
#     P_j = [[cos(k d),         (m/k) sin(k d)],
#            [-(k/m) sin(k d),   cos(k d)     ]],     k = sqrt(2 m (E - V)) / hbar.
#
# For E < V the wavenumber is imaginary, k = i kappa, and the same formula
# gives cosh and sinh automatically.  Continuity of psi and psi'/m at the
# interfaces means the matrices simply multiply.

# %%
def wavenumber(E, V, m_rel=1.0):
    """Complex wavenumber k (nm^-1) for energy E (eV) in potential V (eV), mass m_rel (m_e)."""
    return np.sqrt(m_rel * (np.asarray(E, dtype=complex) - V) / C2)


def layer_propagator(E, V, d, m_rel=1.0):
    """Propagator of (psi, psi'/m_rel) across one layer.  E may be an array; returns (..., 2, 2)."""
    k = wavenumber(E, V, m_rel)  # nm^-1, complex
    c = np.cos(k * d)  # dimensionless
    s_over_k = d * np.sinc(k * d / np.pi)  # sin(k d)/k, nm; finite as k -> 0
    P = np.empty(np.shape(k) + (2, 2), dtype=complex)
    P[..., 0, 0] = c
    P[..., 0, 1] = m_rel * s_over_k
    P[..., 1, 0] = -(k**2) * s_over_k / m_rel
    P[..., 1, 1] = c
    return P


def stack_propagator(E, V_layers, d_layers, m_layers=None):
    """Product P_N ... P_2 P_1 for layers listed from left to right."""
    if m_layers is None:
        m_layers = np.ones(len(V_layers))
    P = np.zeros(np.shape(E) + (2, 2), dtype=complex)
    P[..., 0, 0] = 1.0
    P[..., 1, 1] = 1.0
    for V, d, m in zip(V_layers, d_layers, m_layers):
        P = layer_propagator(E, V, d, m) @ P
    return P


def scatter(E, V_layers, d_layers, V_left=0.0, V_right=0.0, m_layers=None, m_left=1.0, m_right=1.0):
    """Amplitudes for a wave incident from the left.

    Left lead:  psi = exp(i kL x) + r exp(-i kL x),   x measured from the left edge.
    Right lead: psi = t exp(i kR (x - L)),            L the total thickness.
    Returns r, t, R = |r|^2 and T = (kR/mR)/(kL/mL) |t|^2 (the flux ratio).
    """
    P = stack_propagator(E, V_layers, d_layers, m_layers)
    qL = wavenumber(E, V_left, m_left) / m_left  # k/m in the left lead
    qR = wavenumber(E, V_right, m_right) / m_right  # k/m in the right lead
    p11, p12, p21, p22 = P[..., 0, 0], P[..., 0, 1], P[..., 1, 0], P[..., 1, 1]
    # (t, i qR t) = P (1 + r, i qL (1 - r))  ->  two linear equations for r and t
    a = p11 - 1j * qL * p12
    b = p11 + 1j * qL * p12
    c = p21 - 1j * qL * p22
    d = p21 + 1j * qL * p22
    r = (d - 1j * qR * b) / (1j * qR * a - c)
    t = b + a * r
    R = np.abs(r) ** 2
    T = np.real(qR) / np.real(qL) * np.abs(t) ** 2
    return r, t, R, T


def wavefunction(E, x, V_layers, d_layers, V_left=0.0, V_right=0.0, m_rel=1.0):
    """psi(x) for unit incident amplitude from the left; uniform mass m_rel (m_e); x in nm, scalar E."""
    m_layers = [m_rel] * len(V_layers)
    r, t, _, _ = scatter(E, V_layers, d_layers, V_left, V_right, m_layers, m_rel, m_rel)
    kL = wavenumber(E, V_left, m_rel)
    kR = wavenumber(E, V_right, m_rel)
    edges = np.concatenate([[0.0], np.cumsum(d_layers)])  # interface positions, nm
    psi = np.empty_like(x, dtype=complex)
    left = x < 0
    psi[left] = np.exp(1j * kL * x[left]) + r * np.exp(-1j * kL * x[left])
    right = x >= edges[-1]
    psi[right] = t * np.exp(1j * kR * (x[right] - edges[-1]))
    state = np.array([1 + r, 1j * kL * (1 - r) / m_rel])  # (psi, psi'/m) at x = 0
    for j, (V, d) in enumerate(zip(V_layers, d_layers)):
        inside = (x >= edges[j]) & (x < edges[j + 1])
        for i in np.where(inside)[0]:
            psi[i] = (layer_propagator(E, V, x[i] - edges[j], m_rel) @ state)[0]
        state = layer_propagator(E, V, d, m_rel) @ state
    return psi


# %% [markdown]
# ## Check 1: potential step and rectangular barrier

# %%
def barrier_T_exact(E, V0, a, m_rel=1.0):
    """Analytic transmission of a rectangular barrier, README eqs. (4.4)-(4.5); works for E <> V0."""
    k2 = wavenumber(E, V0, m_rel)  # i kappa below the barrier
    s2 = np.real(np.sin(k2 * a) ** 2 * V0**2 / (4 * E * (E - V0 + 0j)))  # V0^2 sin^2(k2 a) / (4E(E-V0))
    return 1.0 / (1.0 + s2)


V0 = 1.0  # barrier height, eV
a = 1.0  # barrier width, nm
E = np.linspace(0.005, 4.0, 1600)  # incident energies, eV
E = E[np.abs(E - V0) > 1e-9]  # the closed form is 0/0 exactly at E = V0
r, t, R, T = scatter(E, [V0], [a])
T_exact = barrier_T_exact(E, V0, a)
err_barrier = np.max(np.abs(T - T_exact))
print(f"rectangular barrier: max |T_numeric - T_analytic| = {err_barrier:.2e}")
assert err_barrier < 1e-10
assert np.max(np.abs(R + T - 1)) < 1e-10

# value exactly at E = V0: T = 1 / (1 + m V0 a^2 / (2 hbar^2))
T_top = scatter(np.array([V0]), [V0], [a])[3][0]
T_top_exact = 1.0 / (1.0 + V0 * a**2 / (4 * C2))
print(f"at E = V0: T = {T_top:.6f}, analytic {T_top_exact:.6f}")
assert abs(T_top - T_top_exact) < 1e-10

# potential step of height Vs: zero-thickness stack, different leads
Vs = 1.0  # step height, eV
Es = np.linspace(1.01, 5.0, 200)  # energies above the step, eV
k1, k2 = np.real(wavenumber(Es, 0.0)), np.real(wavenumber(Es, Vs))
r_s, t_s, R_s, T_s = scatter(Es, [], [], V_left=0.0, V_right=Vs)
assert np.max(np.abs(r_s - (k1 - k2) / (k1 + k2))) < 1e-12
assert np.max(np.abs(T_s - 4 * k1 * k2 / (k1 + k2) ** 2)) < 1e-12
assert np.max(np.abs(R_s + T_s - 1)) < 1e-12  # flux conservation with different leads
# below the step: total reflection with phase -2 arctan(kappa/k)
Eb = np.linspace(0.05, 0.95, 50)  # energies below the step, eV
r_b = scatter(Eb, [], [], V_left=0.0, V_right=Vs)[0]
kb, kapb = np.real(wavenumber(Eb, 0.0)), np.imag(wavenumber(Eb, Vs))
assert np.max(np.abs(np.abs(r_b) - 1)) < 1e-12
assert np.max(np.abs(np.angle(r_b) + 2 * np.arctan(kapb / kb))) < 1e-12
print("potential step: r, T above the step and the total-reflection phase agree with the closed forms")

# %%
fig, ax = plt.subplots(1, 2, figsize=(11, 4))
ax[0].plot(E / V0, T, lw=2, label="transfer matrix")
ax[0].plot(E[::40] / V0, T_exact[::40], "o", ms=4, label="analytic, eqs. (4.4)-(4.5)")
ax[0].plot([0, 1, 1, 4], [0, 0, 1, 1], "k--", lw=1, label="classical particle")
for n in (1, 2, 3):  # transmission resonances k2 a = n pi
    ax[0].axvline(1 + n**2 * np.pi**2 * C2 / (a**2 * V0), color="0.7", lw=0.8)
ax[0].set_xlabel("$E/V_0$")
ax[0].set_ylabel("transmission $T$")
ax[0].set_title(f"Rectangular barrier, $V_0$ = {V0:.0f} eV, $a$ = {a:.0f} nm")
ax[0].legend(loc="lower right")
below = E < V0
kappa = np.imag(wavenumber(E[below], V0))  # decay constant in the barrier, nm^-1
ax[1].semilogy(E[below] / V0, T[below], lw=2, label="exact")
ax[1].semilogy(E[below] / V0, 16 * (E[below] / V0) * (1 - E[below] / V0) * np.exp(-2 * kappa * a), "--", label="opaque limit, eq. (4.6)")
ax[1].semilogy(E[below] / V0, np.exp(-2 * kappa * a), ":", label=r"bare $e^{-2\kappa a}$")
ax[1].set_xlabel("$E/V_0$")
ax[1].set_ylabel("$T$ (log scale)")
ax[1].set_ylim(1e-10, 2)
ax[1].set_title("Tunnelling regime")
ax[1].legend(loc="lower right")
fig.tight_layout()
fig.savefig(FIG / "barrier_transmission.png", dpi=150, bbox_inches="tight")
plt.close(fig)

# %% [markdown]
# ## Check 2: a smooth barrier as a stack of thin layers
#
# The Eckart barrier V(x) = V0 / cosh^2(x / w) has the exact transmission
# (Landau and Lifshitz, section 25, problem 4)
#
#     T = sinh^2(pi k w) / [ sinh^2(pi k w) + cosh^2( (pi/2) sqrt(8 m V0 w^2 / hbar^2 - 1) ) ].
#
# Replacing it by N slabs, each with the potential at its midpoint, is exactly
# what a seismologist does to a velocity gradient.  The error should fall as
# N^-2.

# %%
def eckart_T_exact(E, V0, w):
    k = np.real(wavenumber(E, 0.0))  # nm^-1
    s = np.sqrt(4 * V0 * w**2 / C2 - 1 + 0j)  # sqrt(8 m V0 w^2/hbar^2 - 1)
    return np.sinh(np.pi * k * w) ** 2 / (np.sinh(np.pi * k * w) ** 2 + np.real(np.cosh(np.pi * s / 2) ** 2))


V0e = 1.0  # Eckart barrier height, eV
we = 0.3  # Eckart width parameter, nm
half = 12 * we  # half-width of the truncated stack, nm (V is ~1e-10 V0 there)
Ee = np.linspace(0.05, 2.5, 300)  # energies, eV
Te_exact = eckart_T_exact(Ee, V0e, we)
N_list = [25, 50, 100, 200, 400, 800]  # number of slabs
err_list = []
for N in N_list:
    xm = -half + (np.arange(N) + 0.5) * (2 * half / N)  # slab midpoints, nm
    _, _, Re, Te = scatter(Ee, V0e / np.cosh(xm / we) ** 2, np.full(N, 2 * half / N))
    assert np.max(np.abs(Re + Te - 1)) < 1e-9  # flux conservation for every staircase
    err_list.append(np.max(np.abs(Te - Te_exact)))
    print(f"Eckart barrier, N = {N:4d} slabs: max |T - T_exact| = {err_list[-1]:.3e}")
order = -np.polyfit(np.log(N_list[1:]), np.log(err_list[1:]), 1)[0]
print(f"observed convergence order in N: {order:.2f} (expected 2)")
assert err_list[-1] < 1e-4
assert 1.8 < order < 2.2

# %% [markdown]
# ## Check 3: resonant tunnelling through a double barrier
#
# GaAs well between two AlGaAs barriers, uniform effective mass 0.067 m_e
# (the BenDaniel-Duke mass discontinuity is switched off here so that the
# closed forms of the README apply exactly; set m_layers to switch it on).

# %%
M_GAAS = 0.067  # conduction-band effective mass of GaAs, units of m_e
V_B = 0.23  # Al(0.3)Ga(0.7)As / GaAs conduction-band offset, eV
b_w = 5.0  # barrier thickness, nm
w_w = 5.0  # well width, nm
m3 = [M_GAAS] * 3  # masses of barrier, well, barrier (m_e)


def T_double(E):
    return scatter(E, [V_B, 0.0, V_B], [b_w, w_w, b_w], m_layers=m3, m_left=M_GAAS, m_right=M_GAAS)[3]


def R_double(E):
    return scatter(E, [V_B, 0.0, V_B], [b_w, w_w, b_w], m_layers=m3, m_left=M_GAAS, m_right=M_GAAS)[2]


def single(E):
    return scatter(E, [V_B], [b_w], m_layers=[M_GAAS], m_left=M_GAAS, m_right=M_GAAS)


Ed = np.linspace(1e-4, 0.229, 40000)  # energies below the barrier top, eV
Td = T_double(Ed)
assert np.max(np.abs(R_double(Ed) + Td - 1)) < 1e-9  # flux conservation
r1, t1, R1, T1 = single(Ed)
kd = np.real(wavenumber(Ed, 0.0, M_GAAS))  # wavenumber in the well, nm^-1
phi = 2 * kd * w_w + 2 * np.angle(r1)  # round-trip phase, rad
T_fp = np.abs(t1) ** 4 / np.abs(1 - r1**2 * np.exp(2j * kd * w_w)) ** 2  # Fabry-Perot formula (6.1)
err_fp = np.max(np.abs(Td - T_fp) / T_fp)
print(f"double barrier: max relative difference propagator vs Fabry-Perot composition = {err_fp:.2e}")
assert err_fp < 1e-8

# locate the lowest resonance precisely
i0 = np.argmax(Td)
res = minimize_scalar(lambda e: -T_double(np.array([e]))[0], bracket=(Ed[i0 - 1], Ed[i0], Ed[i0 + 1]), tol=1e-14)
E_res, T_peak = res.x, -res.fun
half_lo = brentq(lambda e: T_double(np.array([e]))[0] - T_peak / 2, E_res - 0.01, E_res)
half_hi = brentq(lambda e: T_double(np.array([e]))[0] - T_peak / 2, E_res, E_res + 0.01)
fwhm = half_hi - half_lo  # full width at half maximum, eV
T1_res = single(np.array([E_res]))[3][0]  # single-barrier transmission at the resonance
dE = 1e-6  # eV, step for the numerical derivative of the round-trip phase


def round_trip_phase(e):
    r_, _, _, _ = single(np.array([e]))
    return 2 * np.real(wavenumber(e, 0.0, M_GAAS)) * w_w + 2 * np.angle(r_[0])


dphi_dE = (round_trip_phase(E_res + dE) - round_trip_phase(E_res - dE)) / (2 * dE)  # rad/eV
gamma_fp = 2 * T1_res / dphi_dE  # predicted FWHM (T1 + T2)/phi' for T1 << 1, eV
tau = HBAR / (fwhm * EV)  # lifetime of the quasi-bound state, s
k_res = np.real(wavenumber(E_res, 0.0, M_GAAS))  # nm^-1
kap_res = np.imag(wavenumber(E_res, V_B, M_GAAS))  # nm^-1
v_res = HBAR * k_res * 1e9 / (M_GAAS * M_E)  # velocity in the well, m/s
gamma_simple = HBAR * v_res / (2 * (w_w + 2 / kap_res) * 1e-9) * 2 * T1_res / EV  # hbar * attempt rate * (T1+T2), eV
print(f"lowest resonance: E_r = {E_res*1e3:.3f} meV, peak T = {T_peak:.6f}")
print(f"  single-barrier T1 at E_r = {T1_res:.4e}")
print(f"  FWHM (numerical)         = {fwhm*1e6:.2f} micro-eV")
print(f"  FWHM (T1+T2)/phi'        = {gamma_fp*1e6:.2f} micro-eV")
print(f"  FWHM, hbar v (T1+T2)/(2 w_eff), w_eff = w + 2/kappa: {gamma_simple*1e6:.2f} micro-eV")
print(f"  lifetime hbar/Gamma      = {tau*1e12:.2f} ps (numerical width), {HBAR/(gamma_simple*EV)*1e12:.2f} ps (eq. 6.3);  round-trip phase/2pi at E_r = {round_trip_phase(E_res)/(2*np.pi):.4f}")
assert abs(T_peak - 1) < 1e-6
assert abs(fwhm - gamma_fp) / fwhm < 0.03  # (6.3) with the exact d(phi)/dE; error is O(T1)
assert abs(gamma_simple - gamma_fp) / gamma_fp < 0.01  # w_eff = w + 2/kappa reproduces d(phi)/dE to 1 %
assert abs(round_trip_phase(E_res) / (2 * np.pi) - round(round_trip_phase(E_res) / (2 * np.pi))) < 1e-3

# the resonance sits at the level of the isolated finite well (thick-barrier limit)
def even_condition(e):
    k = np.real(wavenumber(e, 0.0, M_GAAS))
    kap = np.imag(wavenumber(e, V_B, M_GAAS))
    return k * np.tan(k * w_w / 2) - kap


E_well = brentq(even_condition, 1e-4, 0.5 * np.pi**2 * C2 / (M_GAAS * w_w**2))
print(f"  ground level of the isolated 5 nm finite well: {E_well*1e3:.3f} meV")
assert abs(E_well - E_res) < 2e-3

# %%
x = np.linspace(-8, 2 * b_w + w_w + 8, 1400)  # positions, nm
psi_on = wavefunction(E_res, x, [V_B, 0, V_B], [b_w, w_w, b_w], m_rel=M_GAAS)
psi_off = wavefunction(0.6 * E_res, x, [V_B, 0, V_B], [b_w, w_w, b_w], m_rel=M_GAAS)

fig, ax = plt.subplots(1, 2, figsize=(11, 4))
ax[0].semilogy(Ed * 1e3, Td, lw=1.5, label="double barrier")
ax[0].semilogy(Ed * 1e3, T1, "--", label="one barrier, $T_1$")
ax[0].semilogy(Ed * 1e3, T1**2, ":", label="$T_1^2$ (incoherent guess)")
ax[0].axvline(E_well * 1e3, color="0.6", lw=0.8)
ax[0].set_xlabel("$E$ (meV)")
ax[0].set_ylabel("transmission")
ax[0].set_ylim(1e-9, 3)
ax[0].set_title("GaAs/AlGaAs double barrier: 5 nm / 5 nm / 5 nm")
ax[0].legend(loc="lower right")
ax[1].semilogy(x, np.abs(psi_on) ** 2, lw=1.5, label=f"on resonance, {E_res*1e3:.1f} meV")
ax[1].semilogy(x, np.abs(psi_off) ** 2, lw=1.5, label=f"off resonance, {0.6*E_res*1e3:.1f} meV")
for x0 in (0, b_w, b_w + w_w, 2 * b_w + w_w):
    ax[1].axvline(x0, color="0.7", lw=0.8)
ax[1].set_xlabel("$x$ (nm)")
ax[1].set_ylabel(r"$|\psi|^2$ (incident amplitude 1)")
ax[1].set_title("Probability density")
ax[1].legend(loc="lower left")
fig.tight_layout()
fig.savefig(FIG / "double_barrier_resonance.png", dpi=150, bbox_inches="tight")
plt.close(fig)

# %% [markdown]
# ## Check 4: field emission and the Fowler-Nordheim exponent
#
# Metal with Fermi energy E_F and work function phi_w, field F outside:
# V(x) = E_F + phi_w - e F x for x > 0.  Electrons at the Fermi level see a
# triangular barrier whose Gamow exponent is b phi_w^(3/2) / F with
# b = (4/3) sqrt(2 m_e) / (e hbar).  We build the barrier from 4000 slabs and
# fit the slope of ln T against 1/F.

# %%
B_FN = 4 / 3 * np.sqrt(2 * M_E) / (EV * HBAR) * EV**1.5 * 1e-9  # second FN constant, eV^-3/2 V nm^-1
A_FN = EV**3 / (8 * np.pi * const.h) / EV  # first FN constant e^3/(8 pi h), A eV V^-2
print(f"Fowler-Nordheim constants: a = {A_FN:.6e} A eV V^-2,  b = {B_FN:.6f} eV^-3/2 V/nm")

E_F = 7.0  # Fermi energy measured from the band bottom, eV (order of magnitude for a metal)
PHI_W = 4.5  # work function of tungsten, eV
N_SLAB = 4000  # number of slabs in the staircase
F_list = np.linspace(2.0, 8.0, 13)  # applied field, V/nm
lnT = []
for F in F_list:
    L = (E_F + PHI_W) / F  # distance at which V has fallen to the band bottom, nm
    xm = (np.arange(N_SLAB) + 0.5) * L / N_SLAB  # slab midpoints, nm
    _, _, R_F, T_F = scatter(np.array([E_F]), E_F + PHI_W - F * xm, np.full(N_SLAB, L / N_SLAB))
    assert abs(R_F[0] + T_F[0] - 1) < 1e-9  # flux conservation through 4000 slabs
    lnT.append(np.log(T_F[0]))
lnT = np.array(lnT)
slope, intercept = np.polyfit(1 / F_list, lnT, 1)
print(f"slope of ln T vs 1/F: {slope:.3f} V/nm;  -b phi^(3/2) = {-B_FN*PHI_W**1.5:.3f} V/nm")
print(f"prefactor exp(intercept) = {np.exp(intercept):.3f};  4 sqrt(E_F phi)/(E_F + phi) = {4*np.sqrt(E_F*PHI_W)/(E_F+PHI_W):.3f}")
assert abs(slope + B_FN * PHI_W**1.5) / (B_FN * PHI_W**1.5) < 0.03
for F in (3.0, 5.0):
    J = A_FN * F**2 * 1e18 / PHI_W * np.exp(-B_FN * PHI_W**1.5 / F)  # elementary FN current density, A/m^2
    print(f"  F = {F:.0f} V/nm: exponent = {B_FN*PHI_W**1.5/F:.2f}, J_FN = {J:.3e} A/m^2")

# %% [markdown]
# ## Numbers for flash memory (worked example 5)
#
# Electrons tunnel from silicon into the conduction band of SiO2 through a
# barrier PHI_B with effective mass M_OX.  For an oxide of thickness t_ox in a
# field F the Gamow exponent, eq. (4.7), of the trapezoidal barrier is
#     2G = b' [PHI_B^(3/2) - (PHI_B - F t_ox)^(3/2)] / F,   b' = b sqrt(M_OX),
# with the second term dropped when F t_ox > PHI_B (triangular barrier:
# Fowler-Nordheim regime).

# %%
PHI_B = 3.15  # Si/SiO2 conduction-band barrier, eV
M_OX = 0.42  # tunnelling effective mass in SiO2, units of m_e
B_OX = B_FN * np.sqrt(M_OX)  # eV^-3/2 V/nm


def oxide_exponent(F, t_ox):
    """Gamow exponent 2G for oxide field F (V/nm) and thickness t_ox (nm)."""
    drop = F * t_ox  # potential-energy drop across the oxide, eV
    inner = max(PHI_B - drop, 0.0) ** 1.5
    return B_OX * (PHI_B**1.5 - inner) / F


print(f"\nflash memory: b' phi^(3/2) = {B_OX*PHI_B**1.5:.2f} V/nm; decay constant at zero field kappa = {np.sqrt(M_OX*PHI_B/C2):.2f} /nm")
for F_ox, t_ox, tag in ((1.0, 8.0, "program/erase, 10 MV/cm"), (0.25, 8.0, "retention, 2.5 MV/cm"), (0.25, 4.0, "retention, thin oxide")):
    twoG_ox = oxide_exponent(F_ox, t_ox)
    J_ox = A_FN * (F_ox * 1e9) ** 2 / (PHI_B * M_OX) * np.exp(-twoG_ox)  # A/m^2 (FN prefactor used as a scale)
    print(f"  {tag:26s}: F = {F_ox:.2f} V/nm, t_ox = {t_ox:.0f} nm, 2G = {twoG_ox:6.2f}, exp(-2G) = {np.exp(-twoG_ox):.2e}, J ~ {J_ox:.2e} A/m^2")
# independent check of the trapezoid exponent by quadrature
F_chk, t_chk = 0.25, 4.0  # V/nm, nm
xs = np.linspace(0, t_chk, 20001)
kap = np.sqrt(M_OX * (PHI_B - F_chk * xs) / C2)  # local decay constant, 1/nm
twoG_num = 2 * np.sum(0.5 * (kap[1:] + kap[:-1]) * np.diff(xs))  # trapezoidal rule
assert abs(twoG_num - oxide_exponent(F_chk, t_chk)) < 1e-4 * twoG_num

# %% [markdown]
# ## Numbers for the scanning tunnelling microscope

# %%
E_F_STM = 7.0  # Fermi energy of the electrodes measured from the band bottom, eV (illustrative)
for phi_stm in (4.0, 4.5, 5.0):  # effective barrier height above the Fermi level, eV
    kappa_stm = np.sqrt(phi_stm / C2) / 10  # decay constant of psi, 1/angstrom
    # exact rectangular-barrier transmission at the Fermi level for gaps of 5 and 6 angstrom (0.5, 0.6 nm)
    T_5, T_6 = (scatter(np.array([E_F_STM]), [E_F_STM + phi_stm], [gap])[3][0] for gap in (0.5, 0.6))
    ratio_exact = T_5 / T_6  # current ratio for a 1 angstrom change of gap, dimensionless
    assert abs(ratio_exact / np.exp(2 * kappa_stm) - 1) < 1e-3  # opaque limit: exp(2 kappa * 1 A)
    print(
        f"STM, barrier {phi_stm:.1f} eV: kappa = {kappa_stm:.3f} /A, decay length of |psi|^2 = {1/(2*kappa_stm):.3f} A, "
        f"current ratio per 1 A = {np.exp(2*kappa_stm):.2f} (exact barrier: {ratio_exact:.2f}), per 0.1 A = {np.exp(0.2*kappa_stm):.3f}, "
        f"per 1 pm = {np.exp(0.02*kappa_stm):.4f}"
    )

# %% [markdown]
# ## Check 5: the retarded Green's function, eqs. (5.7)-(5.9)
#
# G(x, x'; E) is the kernel of (E + i0 - H)^-1.  For x' to the left of the
# stack and x to its right, eq. (5.8) reduces to
#
#     G(x, x'; E) = t exp(i k (x - a)) exp(-i k x') / (i hbar v),    hbar v = hbar^2 k / m,
#
# so the transmission amplitude is the Green's function across the stack,
# eq. (5.9).  Here G is computed independently of the transfer matrices, by
# inverting (E - H - Sigma) for the finite-difference Hamiltonian (9.1).  The
# two semi-infinite leads are replaced exactly by the self-energy
# Sigma = -(c/h^2) exp(i theta) on the end sites, with E = (2c/h^2)(1 - cos theta):
# a perfectly absorbing (outgoing-wave) boundary condition for the discrete
# chain.  The retarded prescription is the choice Im(theta) >= 0.

# %%
from scipy.linalg import solve_banded


def greens_column(E, V_grid, h, c, j_src):
    """Column G(x_j, x_src; E) of the retarded Green's function on a grid, in 1/(eV nm).

    V_grid : potential at the grid points (eV); the leads beyond both ends have V = 0
    h      : grid spacing (nm);  c : hbar^2/(2m) in eV nm^2;  j_src : index of the source point
    """
    n = len(V_grid)
    hop = c / h**2  # hopping energy of the discrete chain, eV
    theta = np.arccos(1 - E / (2 * hop) + 0j)  # k h of the discrete lead, rad (E > 0 here)
    sigma = -hop * np.exp(1j * theta)  # lead self-energy, eV
    ab = np.zeros((3, n), dtype=complex)  # banded form of (E - H - Sigma)
    ab[0, 1:] = hop
    ab[2, :-1] = hop
    ab[1, :] = E - 2 * hop - V_grid
    ab[1, 0] -= sigma
    ab[1, -1] -= sigma
    rhs = np.zeros(n, dtype=complex)
    rhs[j_src] = 1.0 / h  # discrete delta function, 1/nm
    return solve_banded((1, 1), ab, rhs)


h_g = 5e-4  # grid spacing, nm
x_g = -1.0 + h_g * (np.arange(6000) + 0.5)  # grid from -1 nm to 2 nm; barrier edges fall midway between points
j_src, j_obs = 200, 5800  # source to the left of the barrier, observation point to the right
E_g = np.array([0.3, 0.7, 1.5, 2.6])  # energies below and above the 1 eV barrier, eV
t_exact = scatter(E_g, [V0], [a])[1]  # transmission amplitudes from the transfer matrix
for E_i, t_i in zip(E_g, t_exact):
    k_i = np.sqrt(E_i / C2)  # lead wavenumber, 1/nm
    hbar_v = 2 * C2 * k_i  # hbar v = hbar^2 k / m, eV nm
    # free particle: closed form G0 = exp(i k |x - x'|) / (i hbar v)
    G0 = greens_column(E_i, np.zeros_like(x_g), h_g, C2, j_src)
    G0_exact = np.exp(1j * k_i * np.abs(x_g - x_g[j_src])) / (1j * hbar_v)
    assert np.max(np.abs(G0 - G0_exact)) < 1e-4 * np.abs(G0_exact[0])
    # local density of states -Im G(x,x)/pi = 1/(pi hbar v) per unit length and energy
    ldos = -G0[j_src].imag / np.pi  # 1/(eV nm)
    assert abs(ldos * np.pi * hbar_v - 1) < 1e-4
    # barrier: t = i hbar v G(x, x') with the lead phases removed, eq. (5.9)
    G = greens_column(E_i, np.where((x_g > 0) & (x_g < a), V0, 0.0), h_g, C2, j_src)
    t_green = 1j * hbar_v * G[j_obs] * np.exp(-1j * k_i * (x_g[j_obs] - a)) * np.exp(1j * k_i * x_g[j_src])
    print(f"Green's function, E = {E_i:.1f} eV: t = {t_green:.5f} (from G), {t_i:.5f} (transfer matrix)")
    assert abs(t_green - t_i) < 2e-4
# Dyson equation for a delta barrier g delta(x): t = 1 / (1 - g G0(0,0)) = 1 / (1 + i beta), beta = m g / (hbar^2 k)
g_delta = 0.5  # strength of the delta barrier, eV nm
E_d = 0.4  # energy, eV
k_d = np.sqrt(E_d / C2)  # 1/nm
t_dyson = 1 / (1 - g_delta / (1j * 2 * C2 * k_d))  # from G0(0,0) = 1/(i hbar v)
t_thin = scatter(np.array([E_d]), [g_delta / 1e-5], [1e-5])[1][0] * np.exp(1j * k_d * 1e-5)  # 1e-5 nm barrier of the same area
print(f"delta barrier: t = {t_dyson:.6f} (Dyson), {t_thin:.6f} (thin-barrier limit of the transfer matrix)")
assert abs(t_dyson - t_thin) < 1e-4

print("all checks passed")
