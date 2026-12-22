"""Klein tunnelling: the Dirac equation at a potential step, in a uniform field,
and in graphene.

What it computes
----------------
One numerical routine does everything.  The stationary Dirac equation in one
dimension with a matrix "mass" term M,

    [-i sigma_x d/dx + M + V(x)] psi = E psi,      M = m sigma_z  or  k_y sigma_y,

is integrated from the far side of the barrier, where the solution is a single
outgoing wave, back to the near side, where it is split into incident and
reflected waves.  Outgoing means carrying current j = psi^dagger sigma_x psi > 0
(README eq. 9.3); the sign of the wavenumber is not used, which is the whole
point of the Klein problem.

1. The sharp step (README eq. 9.2): R and T against step height in the three
   regimes  V0 < E - m  (ordinary),  E - m < V0 < E + m  (total reflection),
   V0 > E + m  (Klein).  Checked against T = 4 rho/(1 + rho)^2 and the
   limit T -> 2p/(E + p) as V0 -> infinity.
2. The smooth (Sauter) step V = (V0/2)(1 + tanh(x/L)): checked against Sauter's
   closed form (9.4).
3. A uniform field F = eE acting over a finite length: T = exp(-pi m^2/F)
   (README eq. 9.5), the Sauter-Schwinger exponent, which is the Landau-Zener
   formula of Module 08 with x in the role of time.
4. Graphene (massless, with k_y in the role of the mass): the rectangular
   barrier of Katsnelson, Novoselov and Geim (2006) against their closed form
   (9.7), perfect transmission at normal incidence, and the smooth p-n junction
   of Cheianov and Fal'ko (2006), T = exp(-pi k_F d sin^2 phi), eq. (9.8).

Units: parts 1-3 use natural units with m = 1 (energies in units of the
electron mass, lengths in reduced Compton wavelengths).  Part 4 uses meV and
nm with hbar v_F = 658.2 meV nm for v_F = 10^6 m/s.

Expected run time: a few seconds.
"""

# %%
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import constants as const
from scipy.integrate import solve_ivp

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)

SX = np.array([[0, 1], [1, 0]], dtype=complex)  # sigma_x
SY = np.array([[0, -1j], [1j, 0]], dtype=complex)  # sigma_y
SZ = np.array([[1, 0], [0, -1]], dtype=complex)  # sigma_z
ONE = np.eye(2, dtype=complex)  # 2x2 identity


# %% [markdown]
# ## The solver

# %%
def modes(energy, v, mass_matrix):
    """Right- and left-going plane waves where the potential is the constant v.

    psi' = A psi with A = i sigma_x (E - v - M).  Propagating solutions have
    imaginary eigenvalues; they are returned normalised to unit current
    magnitude and labelled by the sign of the current.  Returns None when the
    region is evanescent.
    """
    A = 1j * SX @ ((energy - v) * ONE - mass_matrix)
    w, vecs = np.linalg.eig(A)
    if np.max(np.abs(w.real)) > 1e-9 or np.min(np.abs(w.imag)) < 1e-9:
        return None  # evanescent, or exactly at a threshold where the wavenumber vanishes
    out = {}
    for i in range(2):
        vec = vecs[:, i]
        cur = np.real(vec.conj() @ SX @ vec)  # probability current of this mode
        out["right" if cur > 0 else "left"] = vec / np.sqrt(abs(cur))
    return out


def transmission(energy, v_func, mass_matrix, x_left, x_right, rtol=1e-10):
    """Transmission and reflection probabilities for a wave incident from the left.

    v_func(x) must be constant for x < x_left and for x > x_right.
    """
    m_right = modes(energy, v_func(x_right), mass_matrix)
    m_left = modes(energy, v_func(x_left), mass_matrix)
    if m_left is None:
        raise ValueError("no propagating wave on the incident side")
    if m_right is None:
        return 0.0, 1.0  # evanescent on the far side: total reflection

    def rhs(x, y):
        return 1j * SX @ (((energy - v_func(x)) * ONE - mass_matrix) @ y)

    sol = solve_ivp(rhs, [x_right, x_left], m_right["right"], method="DOP853", rtol=rtol, atol=1e-13)
    a, b = np.linalg.solve(np.column_stack([m_left["right"], m_left["left"]]), sol.y[:, -1])
    return 1.0 / abs(a) ** 2, abs(b) ** 2 / abs(a) ** 2


# %% [markdown]
# ## 1. The sharp step

# %%
M_E = 1.0  # electron mass (unit of energy)
MASS = M_E * SZ  # mass term of the 1D Dirac equation
E_INC = 2.0  # total energy of the incident electron, including rest energy (units of m)
P_INC = np.sqrt(E_INC**2 - M_E**2)  # incident momentum (units of m)


def step_T_analytic(energy, v0, m=M_E):
    """Transmission of a sharp step, eq. (9.2). Zero in the window of total reflection."""
    if abs(energy - v0) <= m:
        return 0.0
    p = np.sqrt(energy**2 - m**2)
    # momentum beyond the step, signed so that the group velocity p'/(E - V0) is positive
    p2 = np.sign(energy - v0) * np.sqrt((energy - v0) ** 2 - m**2)
    kap = (p2 / p) * (energy + m) / (energy - v0 + m)
    return 4 * kap / (1 + kap) ** 2


print("1. Sharp step, E = 2 m")
print(f"  {'V0/m':>6s} {'T numerical':>12s} {'T (9.2)':>10s} {'R + T':>8s}")
V0S = np.concatenate([np.linspace(0.02, 0.98, 25), np.linspace(1.0, 3.0, 9), np.linspace(3.02, 12, 60)])  # step heights (units of m)
T_num = np.empty_like(V0S)
T_ana = np.empty_like(V0S)
WIDTH = 1e-4  # width of the numerical "sharp" step (units of 1/m)
for i, v0 in enumerate(V0S):
    T_num[i], R = transmission(E_INC, lambda x, v0=v0: 0.5 * v0 * (1 + np.tanh(x / WIDTH)), MASS, -40 * WIDTH, 40 * WIDTH)
    T_ana[i] = step_T_analytic(E_INC, v0)
    assert abs(T_num[i] + R - 1) < 1e-8, "current not conserved"
    if i % 12 == 0:
        print(f"  {v0:6.2f} {T_num[i]:12.6f} {T_ana[i]:10.6f} {T_num[i] + R:8.5f}")
assert np.max(np.abs(T_num - T_ana)) < 2e-3  # the finite width of the numerical step costs O(V0 * WIDTH)
T_inf = 2 * P_INC / (E_INC + P_INC)
print(f"  limit V0 -> infinity: 2p/(E+p) = {T_inf:.6f};  formula at V0 = 1e6 m: {step_T_analytic(E_INC, 1e6):.6f}")
assert abs(step_T_analytic(E_INC, 1e9) - T_inf) < 1e-6
# With the 'naive' sign p' > 0 in the Klein region the reflection coefficient exceeds one.  This is the
# form of the paradox given in many textbooks; Klein's 1929 paper fixed the sign by the group velocity.
v0 = 5.0
p2_naive = +np.sqrt((E_INC - v0) ** 2 - M_E**2)
kap_naive = (p2_naive / P_INC) * (E_INC + M_E) / (E_INC - v0 + M_E)
R_naive = ((1 - kap_naive) / (1 + kap_naive)) ** 2
print(f"  V0 = 5 m with the wrong sign of p': R = {R_naive:.3f} > 1;  with the right sign: R = {1 - step_T_analytic(E_INC, v0):.3f}")
assert R_naive > 1

# %% [markdown]
# ## 2. The Sauter step

# %%
def sauter_T(energy, v0, L, m=M_E):
    """Sauter's transmission for V = (V0/2)(1 + tanh(x/L)) in the Klein regime, eq. (9.4)."""
    p = np.sqrt(energy**2 - m**2)
    p2 = np.sqrt((v0 - energy) ** 2 - m**2)
    num = np.sinh(np.pi * p * L) * np.sinh(np.pi * p2 * L)
    den = np.sinh(np.pi * (v0 + p - p2) * L / 2) * np.sinh(np.pi * (v0 - p + p2) * L / 2)
    return num / den


print("\n2. Sauter step, E = 2.5 m, V0 = 6 m")
print(f"  {'L (1/m)':>8s} {'T numerical':>13s} {'T Sauter (9.4)':>15s} {'exp(-pi m^2/F_max)':>19s}")
for L in (0.05, 0.3, 1.0, 2.0, 4.0):
    T, R = transmission(2.5, lambda x, L=L: 3.0 * (1 + np.tanh(x / L)), MASS, -30 * L, 30 * L)
    T_s = sauter_T(2.5, 6.0, L)
    f_max = 6.0 / (2 * L)  # largest force eE on the step (units of m^2)
    print(f"  {L:8.2f} {T:13.6e} {T_s:15.6e} {np.exp(-np.pi / f_max):19.3e}")
    assert abs(T - T_s) < 1e-6 * max(T_s, 1e-3)
assert abs(sauter_T(2.5, 6.0, 1e-6) - step_T_analytic(2.5, 6.0)) < 1e-6  # L -> 0 recovers the sharp step

# %% [markdown]
# ## 3. Uniform field: the Sauter-Schwinger exponent

# %%
E_CRIT = const.m_e**2 * const.c**3 / (const.e * const.hbar)  # Schwinger critical field m^2/e (V/m)
print(f"\n3. Uniform field.  Critical field m^2/e = {E_CRIT:.4e} V/m")
print(f"  {'F/m^2':>7s} {'T numerical':>13s} {'exp(-pi m^2/F)':>15s} {'ratio':>9s}")
FS = np.array([0.25, 0.35, 0.5, 0.7, 1.0, 1.5, 2.0, 3.0, 5.0])  # force eE in units of m^2, i.e. field in units of the critical field
T_field = np.empty_like(FS)
V_TOT = 40.0  # total potential rise (units of m); the electron enters at E = V_TOT/2
for i, F in enumerate(FS):
    length = V_TOT / F  # length of the field region (units of 1/m)
    T_field[i], R = transmission(V_TOT / 2, lambda x, F=F: np.clip(F * x, 0.0, V_TOT), MASS, -1.0, length + 1.0, rtol=1e-11)
    ratio = T_field[i] / np.exp(-np.pi * M_E**2 / F)
    print(f"  {F:7.2f} {T_field[i]:13.6e} {np.exp(-np.pi / F):15.6e} {ratio:9.5f}")
    assert abs(ratio - 1) < 2e-3, "uniform-field transmission should equal exp(-pi m^2/F)"
I_LASER = 1.1e23 * 1e4  # peak laser intensity of Yoon et al. 2021 (W/m^2)
E_LASER = np.sqrt(2 * I_LASER / (const.epsilon_0 * const.c))  # peak electric field of that intensity (V/m)
print(f"  peak field at 1.1e23 W/cm^2: {E_LASER:.2e} V/m = {E_LASER / E_CRIT:.1e} of critical; exponent -pi m^2/eE = {-np.pi * E_CRIT / E_LASER:.0f}")

# %% [markdown]
# ## 4. Graphene

# %%
V_F = 1.0e6  # Fermi velocity of graphene (m/s)
HBAR_VF = const.hbar * V_F / const.e * 1e12  # hbar v_F (meV nm)
N_OUT = 0.5e12 * 1e4  # electron density outside the barrier (m^-2)
K_F = np.sqrt(np.pi * N_OUT) * 1e-9  # Fermi wavevector outside (1/nm)
E_F = HBAR_VF * K_F  # Fermi energy outside (meV)
D_BARRIER = 100.0  # barrier width (nm)
print(f"\n4. Graphene: hbar v_F = {HBAR_VF:.1f} meV nm, k_F = {K_F:.4f} /nm, E_F = {E_F:.1f} meV, lambda_F = {2 * np.pi / K_F:.1f} nm")


def knG_T(phi, energy, v0, width):
    """Katsnelson-Novoselov-Geim transmission through a rectangular barrier, eq. (9.7).

    phi: angle of incidence (rad); energy, v0 in meV; width in nm.
    """
    k = abs(energy) / HBAR_VF
    ky = k * np.sin(phi)
    kin = (energy - v0) / HBAR_VF  # signed wavenumber scale inside the barrier
    qx2 = kin**2 - ky**2
    if qx2 <= 0:
        return np.nan  # evanescent inside; not needed for the cases plotted
    qx = np.sqrt(qx2)
    theta = np.arctan2(ky, qx)  # refraction angle inside
    ss = np.sign(energy) * np.sign(energy - v0)  # +1 same band, -1 electron-to-hole
    num = (np.cos(phi) * np.cos(theta)) ** 2
    den = (np.cos(qx * width) * np.cos(phi) * np.cos(theta)) ** 2 + np.sin(qx * width) ** 2 * (1 - ss * np.sin(phi) * np.sin(theta)) ** 2
    return num / den


def graphene_T_numeric(phi, energy, v_func, x_left, x_right):
    """Same quantity from the ODE solver. Lengths in nm, energies converted to 1/nm."""
    ky = abs(energy) / HBAR_VF * np.sin(phi)
    T, R = transmission(energy / HBAR_VF, lambda x: v_func(x) / HBAR_VF, ky * SY, x_left, x_right)
    assert abs(T + R - 1) < 1e-7
    return T


PHIS = np.radians(np.linspace(-89, 89, 179))  # angles of incidence (rad)
barrier_curves = {}
EDGE = 0.02  # width of the numerically smoothed barrier edges (nm), much less than lambda_F
for v0 in (200.0, 285.0):  # barrier heights (meV) used by Katsnelson et al.
    ana = np.array([knG_T(ph, E_F, v0, D_BARRIER) for ph in PHIS])
    idx = np.arange(0, len(PHIS), 6)
    num = np.array([
        graphene_T_numeric(
            PHIS[i], E_F,
            lambda x, v0=v0: 0.5 * v0 * (np.tanh(x / EDGE) - np.tanh((x - D_BARRIER) / EDGE)),
            -30 * EDGE, D_BARRIER + 30 * EDGE,
        )
        for i in idx
    ])
    err = np.nanmax(np.abs(num - ana[idx]))
    n_holes = ((v0 - E_F) / HBAR_VF) ** 2 / np.pi * 1e18 / 1e4  # hole density inside the barrier (cm^-2)
    print(f"  barrier V0 = {v0:.0f} meV (hole density {n_holes:.2e} cm^-2): max |numerical - (9.7)| = {err:.1e}; T(0) = {knG_T(0.0, E_F, v0, D_BARRIER):.6f}")
    assert err < 5e-3
    assert abs(knG_T(0.0, E_F, v0, D_BARRIER) - 1) < 1e-12
    barrier_curves[v0] = ana

# A non-chiral massive particle through the same barrier, for contrast (Module 03): T ~ exp(-2 kappa D).
for m_eff, label in ((1.0, "free electron mass"), (0.05, "m* = 0.05 m_e")):
    kap = np.sqrt(2 * m_eff * const.m_e * (200.0 - E_F) * 1e-3 * const.e) / const.hbar * 1e-9  # decay constant (1/nm)
    print(f"  Schroedinger particle ({label}), V0 = 200 meV, D = 100 nm: 2 kappa D = {2 * kap * D_BARRIER:.0f}, T ~ 1e{-2 * kap * D_BARRIER / np.log(10):.0f}")

# Smooth p-n junction: potential rises linearly from 0 to 2 E_F over a width 2d.
print("  smooth p-n junction, numerical T against exp(-pi k_F d sin^2 phi):")
junction_curves = {}
for d in (10.0, 40.0):  # half-width of the junction (nm)
    T_j = np.array([
        graphene_T_numeric(ph, E_F, lambda x, d=d: np.clip(E_F * x / d, 0.0, 2 * E_F), -1.0, 2 * d + 1.0)
        for ph in PHIS[1::4]
    ])
    cf = np.exp(-np.pi * K_F * d * np.sin(PHIS[1::4]) ** 2)
    junction_curves[d] = (PHIS[1::4], T_j, cf)
    sel = np.abs(np.degrees(PHIS[1::4])) < 30
    err = np.max(np.abs(T_j[sel] - cf[sel]))
    print(f"    d = {d:4.0f} nm, k_F d = {K_F * d:5.2f}: max |T - CF| for |phi| < 30 deg = {err:.3f}; half-width of the transmitted beam = {np.degrees(np.arcsin(np.sqrt(np.log(2) / (np.pi * K_F * d)))):.1f} deg")
    assert abs(np.degrees(PHIS[1::4][len(T_j) // 2])) < 1e-9 and abs(T_j[len(T_j) // 2] - 1) < 1e-6  # normal incidence
    if K_F * d > 3:
        assert err < 0.02

# %% [markdown]
# ## Figure

# %%
fig = plt.figure(figsize=(14.5, 4.3))

ax = fig.add_subplot(1, 3, 1)
order = np.argsort(V0S)
ax.plot(V0S[order], T_ana[order], "C3-", lw=1.8, label="$T$, eq. (9.2)")
ax.plot(V0S[order], 1 - T_ana[order], "C0-", lw=1.8, label="$R$")
ax.plot(V0S[order][::3], T_num[order][::3], "k.", ms=4, label="numerical $T$")
ax.axvspan(E_INC - M_E, E_INC + M_E, color="0.88")
ax.axhline(T_inf, color="C3", ls=":", lw=1)
ax.text(1.2, 0.62, "total\nreflection", fontsize=8)
ax.text(4.6, 0.62, "Klein region\n$V_0 > E + m$", fontsize=8)
ax.text(8.5, T_inf + 0.02, "$2p/(E+p)$", fontsize=8, color="C3")
ax.set_xlabel("step height $V_0/m$")
ax.set_ylabel("probability")
ax.set_title("Dirac electron, $E = 2m$, at a sharp step")
ax.legend(frameon=False, fontsize=8, loc="center right")

ax = fig.add_subplot(1, 3, 2)
ff = np.linspace(0.2, 5.2, 200)
ax.semilogy(ff, np.exp(-np.pi / ff), "C3-", lw=1.6, label=r"$\exp(-\pi m^2/eE)$")
ax.semilogy(FS, T_field, "ko", ms=5, label="numerical, finite field region")
ax.set_xlabel(r"field strength $eE/m^2 = E/E_{\rm crit}$")
ax.set_ylabel("transmission into the negative-energy continuum")
ax.set_title("Uniform field: Sauter–Schwinger exponent")
ax.legend(frameon=False, fontsize=8)
ax.grid(alpha=0.3, which="both")

ax = fig.add_subplot(1, 3, 3, projection="polar")
for v0, style in ((200.0, "C3-"), (285.0, "C0-")):
    ax.plot(PHIS, barrier_curves[v0], style, lw=1.5, label=f"barrier {v0:.0f} meV, 100 nm")
ph, T_j, cf = junction_curves[40.0]
ax.plot(ph, T_j, "k--", lw=1.3, label="smooth p–n junction, $d=40$ nm")
ax.set_thetamin(-90)
ax.set_thetamax(90)
ax.set_theta_zero_location("N")
ax.set_title("Graphene: $T(\\phi)$ against angle of incidence $\\phi$, $E_F = 82$ meV", fontsize=10)
ax.legend(frameon=False, fontsize=7, loc="lower center", bbox_to_anchor=(0.5, -0.12))
fig.savefig(FIG / "klein_tunnelling.png", dpi=150, bbox_inches="tight")
plt.close(fig)

print("\nAll checks passed.")
