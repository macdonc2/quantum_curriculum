"""Module 12, script 03: the instanton and the tunnel splitting of the double well.

Equations used (README numbering):
  (6.1)  V(x) = (m omega^2 / 8 a^2) (x^2 - a^2)^2
  (6.3)  instanton  x(tau) = a tanh(omega (tau - tau0) / 2),  action S0 = (2/3) m omega a^2
  (6.6)  one-loop prefactor  K = sqrt(S0 / 2 pi hbar) [det'(-d^2 + W) / det(-d^2 + omega^2)]^(-1/2)
  (6.7)  splitting  Delta E = 2 hbar omega sqrt(6 S0 / pi hbar) exp(-S0 / hbar)
  (3.4)  Gel'fand-Yaglom: a fluctuation determinant is the end value of an initial-value problem

Parts
-----
A. Integrate the Euclidean equation of motion m x'' = +V'(x) numerically and compare the
   path with the tanh profile; integrate its action and compare with S0.
B. Compute the ratio of fluctuation determinants with the Gel'fand-Yaglom method, remove
   the quasi-zero mode, and recover det'/det0 = 1 / (12 omega^2).
C. Diagonalise the double well for S0/hbar between 3 and 20 and compare the exact splitting
   with (6.7), with the two-loop corrected form (1 - 71 / (72 S0/hbar)), and with the WKB
   estimate (hbar omega_cl / pi) exp(-gamma) of Module 07.
D. Ammonia: a one-dimensional quartic model of the umbrella inversion of NH3 and ND3
   (barrier 2020 cm^-1, minima at +-0.38 angstrom), in SI units (README Worked example 3).
E. A compressed hydrogen bond (README Worked example 4): proton and deuteron in the same
   double well (barrier 100 meV, minima 0.40 angstrom apart) at 300 K; thermal density at
   the midpoint from exact diagonalisation against the classical Boltzmann value.

Expect: all assertions pass; figure figures/instanton_double_well.png (four panels).
"""
# %%
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import constants as const
from scipy.integrate import quad, solve_ivp
from scipy.linalg import eigh, eigh_tridiagonal

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)

# %% [markdown]
# ## Units
# Parts A-C use oscillator units: lengths in sqrt(hbar / m omega), energies in hbar omega,
# imaginary time in 1/omega, actions in hbar. In these units (6.1) reads
# V(x) = (x^2 - a^2)^2 / (8 a^2) and S0 = (2/3) a^2.


# %%
def V(x, a):
    """Double-well potential (6.1), energy in hbar*omega; x and a in sqrt(hbar/m omega)."""
    return (x**2 - a**2) ** 2 / (8.0 * a**2)


def dV(x, a):
    """dV/dx, in hbar*omega per unit length."""
    return x * (x**2 - a**2) / (2.0 * a**2)


def levels(a, nlev=4, npts=600, pad=8.0):
    """Lowest eigenvalues of H = p^2/2 + V by the sinc discrete-variable representation.

    a    : position of the minima (oscillator lengths)
    npts : number of grid points; pad: extra half-width beyond the minima
    Returns energies (hbar*omega) and the grid, with eigenvectors.
    """
    half = a + pad  # half-width of the grid (oscillator lengths)
    x = np.linspace(-half, half, npts)
    dx = x[1] - x[0]  # grid spacing
    idx = np.arange(npts)
    d = idx[:, None] - idx[None, :]
    safe = np.where(d == 0, 1, d)
    kin = np.where(d == 0, np.pi**2 / 3.0, 2.0 * (-1.0) ** d / safe**2) / (2.0 * dx**2)
    ham = kin + np.diag(V(x, a))
    en, vec = eigh(ham, subset_by_index=[0, nlev - 1])
    return en, x, vec / np.sqrt(dx)


# %% [markdown]
# ## A. The instanton as a classical path in the inverted potential

# %%
a_demo = 3.0  # minima at +-3 oscillator lengths
S0_demo = 2.0 * a_demo**2 / 3.0  # instanton action (6.3), units of hbar

# Start just off the hilltop of -V at x = -a(1 - delta) with the zero-energy velocity
# x' = +sqrt(2 V), and integrate m x'' = +V'(x).
delta = 1e-6  # fractional offset from the hilltop (dimensionless)
x_start = -a_demo * (1.0 - delta)
sol = solve_ivp(
    lambda tau, y: [y[1], dV(y[0], a_demo)],
    (0.0, 60.0),
    [x_start, np.sqrt(2.0 * V(x_start, a_demo))],
    events=lambda tau, y: y[0],  # centre of the instanton, x = 0
    rtol=1e-11,
    atol=1e-13,
    dense_output=True,
)
tau_centre = sol.t_events[0][0]  # imaginary time at which x = 0 (units 1/omega)
tau = np.linspace(-8.0, 8.0, 401)  # imaginary time relative to the centre
x_num = sol.sol(tau + tau_centre)[0]
x_tanh = a_demo * np.tanh(tau / 2.0)
err_path = np.max(np.abs(x_num - x_tanh))
print(f"A. instanton path: max |numerical - a tanh(omega tau/2)| = {err_path:.2e} (a = {a_demo})")
assert err_path < 1e-4

# Euclidean action of the path: S_E = int (x'^2/2 + V) dtau = int x'^2 dtau at zero energy
xdot_num = sol.sol(tau + tau_centre)[1]
S_num = np.trapezoid(0.5 * xdot_num**2 + V(x_num, a_demo), tau)
S_wkb = quad(lambda x: np.sqrt(2.0 * V(x, a_demo)), -a_demo, a_demo)[0]
print(f"   action: numerical {S_num:.6f}, int sqrt(2V) dx {S_wkb:.6f}, (2/3) a^2 {S0_demo:.6f}  (hbar)")
assert abs(S_num - S0_demo) < 2e-3 and abs(S_wkb - S0_demo) < 1e-9

# %% [markdown]
# ## B. The fluctuation determinant by the Gel'fand-Yaglom method
#
# The operator of second variations about the instanton is -d^2/dtau^2 + W(tau) with
# W = V''(x_inst)/m = omega^2 [1 - (3/2) sech^2(omega tau / 2)]. On the interval
# [-T/2, T/2] with Dirichlet ends, det(-d^2 + W)/det(-d^2 + omega^2) = psi(T/2)/psi0(T/2),
# where psi'' = W psi, psi(-T/2) = 0, psi'(-T/2) = 1 (README eq. 3.4). The lowest
# eigenvalue lam0 is exponentially small (the would-be zero mode); dividing it out gives
# det'/det0, which should tend to 1/(12 omega^2).


# %%
def W(tau):
    """V''(x_inst(tau))/m in units of omega^2."""
    return 1.0 - 1.5 / np.cosh(tau / 2.0) ** 2


def gy_ratio(T_box):
    """det(-d^2+W)/det(-d^2+1) on [-T/2, T/2] from the Gel'fand-Yaglom initial-value problem."""
    s = solve_ivp(
        lambda t, y: [y[1], W(t) * y[0]],
        (-T_box / 2, T_box / 2),
        [0.0, 1.0],
        rtol=1e-12,
        atol=1e-300,  # psi grows like exp(omega tau): control the relative error only
        first_step=1e-4,
    )
    return s.y[0, -1] / np.sinh(T_box)


def lowest_eigenvalue(T_box, n=6000):
    """Lowest Dirichlet eigenvalue of -d^2 + W on [-T/2, T/2], by finite differences with
    Richardson extrapolation in the grid spacing (the eigenvalue is ~1e-5, so the O(h^2)
    discretisation error has to be removed)."""

    def lam(npts):
        t = np.linspace(-T_box / 2, T_box / 2, npts + 2)[1:-1]
        h = t[1] - t[0]  # grid spacing in imaginary time (1/omega)
        return eigh_tridiagonal(
            2.0 / h**2 + W(t), -np.ones(npts - 1) / h**2, select="i", select_range=(0, 0)
        )[0][0], h

    l1, h1 = lam(n)
    l2, h2 = lam(2 * n + 1)  # exactly half the spacing
    return (4.0 * l2 - l1) / 3.0


print("B. Gel'fand-Yaglom determinant ratio (omega = 1):")
for T_box in (12.0, 16.0, 20.0):
    ratio_full = gy_ratio(T_box)  # includes the quasi-zero mode
    lam0 = lowest_eigenvalue(T_box)  # units omega^2
    detprime = ratio_full / lam0  # units 1/omega^2
    print(
        f"   T = {T_box:4.1f}: det/det0 = {ratio_full:.4e} (2 e^-T = {2*np.exp(-T_box):.4e}),"
        f" lam0 = {lam0:.4e} (24 e^-T = {24*np.exp(-T_box):.4e}), det'/det0 = {detprime:.5f}"
    )
assert abs(detprime - 1.0 / 12.0) < 2e-3
K_over_omega = np.sqrt(S0_demo / (2 * np.pi)) / np.sqrt(detprime)  # prefactor K / omega
print(f"   K/omega = {K_over_omega:.4f}; sqrt(6 S0/pi) = {np.sqrt(6*S0_demo/np.pi):.4f}")
assert abs(K_over_omega / np.sqrt(6 * S0_demo / np.pi) - 1.0) < 0.01

# %% [markdown]
# ## C. Instanton, two-loop and WKB splittings against exact diagonalisation


# %%
def splitting_instanton(S0):
    """One-loop instanton splitting (6.7) in units of hbar*omega; S0 in units of hbar."""
    return 2.0 * np.sqrt(6.0 * S0 / np.pi) * np.exp(-S0)


def splitting_wkb(a, E):
    """(hbar omega_cl / pi) exp(-gamma) of Module 07 at energy E (hbar*omega)."""
    root = np.sqrt(8.0 * a**2 * E)
    b_in, b_out = np.sqrt(a**2 - root), np.sqrt(a**2 + root)  # turning points of one well
    # barrier integral; x = b_in sin(theta) removes the endpoint square roots
    gamma = quad(
        lambda th: np.sqrt(max(2.0 * (V(b_in * np.sin(th), a) - E), 0.0)) * b_in * np.cos(th),
        -np.pi / 2,
        np.pi / 2,
        epsabs=1e-13,
        epsrel=1e-12,
    )[0]
    xm, xr = 0.5 * (b_in + b_out), 0.5 * (b_out - b_in)
    period = 2.0 * quad(
        lambda th: xr * np.cos(th) / np.sqrt(max(2.0 * (E - V(xm + xr * np.sin(th), a)), 1e-300)),
        -np.pi / 2,
        np.pi / 2,
        epsabs=1e-12,
        epsrel=1e-11,
        limit=200,
    )[0]
    return (2.0 * np.pi / period) / np.pi * np.exp(-gamma)


S0_list = np.array([3.0, 4.0, 5.0, 6.0, 8.0, 10.0, 12.0, 15.0, 20.0])  # S0/hbar
exact, inst, wkb = [], [], []
print("C.  S0/hbar   exact        instanton    ratio    (ratio-1)*S0   WKB/exact")
for S0 in S0_list:
    a = np.sqrt(1.5 * S0)
    en, _, _ = levels(a)
    dE = en[1] - en[0]
    exact.append(dE)
    inst.append(splitting_instanton(S0))
    wkb.append(splitting_wkb(a, 0.5 * (en[0] + en[1])))
    r = dE / inst[-1]
    print(f"   {S0:6.1f}  {dE:.5e}  {inst[-1]:.5e}  {r:.4f}   {(r - 1) * S0:+.4f}       {wkb[-1] / dE:.4f}")
exact, inst, wkb = map(np.array, (exact, inst, wkb))
ratio = exact / inst

# The one-loop formula is asymptotically exact: the ratio tends to 1 ...
assert abs(ratio[-1] - 1.0) < 0.06
# ... and the leading correction is the two-loop coefficient -71/72 (Wohler & Shuryak 1994)
big = S0_list >= 8.0
resid = (ratio[big] - (1.0 - 71.0 / (72.0 * S0_list[big]))) * S0_list[big] ** 2
print(f"   residual after two-loop term, times S0^2: {np.round(resid, 3)} (three-loop: about -0.61)")
assert np.all((resid < -0.5) & (resid > -0.95))
# WKB with the textbook prefactor omega_cl/pi is low by sqrt(e/pi) = 0.930 for large barriers
print(f"   WKB/exact at S0 = 20: {wkb[-1] / exact[-1]:.4f};  sqrt(e/pi) = {np.sqrt(np.e / np.pi):.4f}")
assert abs(wkb[-1] / exact[-1] - np.sqrt(np.e / np.pi)) < 0.02

# %% [markdown]
# ## D. Ammonia inversion: NH3 and ND3

# %%
HBAR = const.hbar  # J s
U = const.atomic_mass  # kg
CM1 = const.h * const.c * 100.0  # J per cm^-1

V0 = 2020.0 * CM1  # barrier height of the inversion potential (J); Swalen & Ibers 1962
a_N = 0.38e-10  # height of N above the H3 plane at equilibrium (m)
m_H, m_D, m_N = 1.007825, 2.014102, 14.003074  # atomic masses (u)
observed = {"NH3": 0.79, "ND3": 0.053}  # observed ground-state inversion splittings (cm^-1)

results = {}
for name, mh in (("NH3", m_H), ("ND3", m_D)):
    mu = 3.0 * mh * m_N / (3.0 * mh + m_N) * U  # reduced mass of the umbrella motion (kg)
    omega = np.sqrt(8.0 * V0 / (mu * a_N**2))  # well frequency from V0 = m omega^2 a^2 / 8 (rad/s)
    S0 = 2.0 * mu * omega * a_N**2 / (3.0 * HBAR)  # instanton action / hbar (dimensionless)
    dE_inst = splitting_instanton(S0) * HBAR * omega / CM1  # cm^-1
    a_osc = a_N / np.sqrt(HBAR / (mu * omega))  # a in oscillator lengths
    en, xg, vec = levels(a_osc)
    dE_exact = (en[1] - en[0]) * HBAR * omega / CM1  # exact splitting of the model (cm^-1)
    results[name] = dict(mu=mu, omega=omega, S0=S0, inst=dE_inst, exact=dE_exact, en=en, x=xg, vec=vec, a=a_osc)
    print(
        f"D. {name}: mu = {mu / U:.3f} u, hbar omega = {HBAR * omega / CM1:7.1f} cm^-1, S0/hbar = {S0:.2f},"
        f" Delta E: instanton {dE_inst:.3f}, model exact {dE_exact:.3f}, observed {observed[name]} cm^-1"
    )
    # S0/hbar = (16/3) V0 / (hbar omega) is an identity for the quartic well
    assert abs(S0 - 16.0 * V0 / (3.0 * HBAR * omega)) < 1e-9 * S0
    # a two-parameter quartic model is expected to land within a factor of about 2
    assert 0.5 < dE_exact / observed[name] < 2.5
    # the one-loop formula overshoots the model's exact splitting by the two-loop factor of (6.7)
    assert abs(dE_exact / dE_inst - (1.0 - 71.0 / (72.0 * S0))) < 0.02

iso_model = results["NH3"]["exact"] / results["ND3"]["exact"]
iso_inst = results["NH3"]["inst"] / results["ND3"]["inst"]
iso_obs = observed["NH3"] / observed["ND3"]
print(f"   isotope ratio Delta E(NH3)/Delta E(ND3): instanton {iso_inst:.1f}, model exact {iso_model:.1f}, observed {iso_obs:.1f}")
assert abs(iso_model / iso_obs - 1.0) < 0.35
# values quoted in README Worked example 3
assert abs(results["NH3"]["S0"] - 8.75) < 0.01 and abs(results["ND3"]["S0"] - 11.39) < 0.01
assert abs(results["NH3"]["inst"] - 1.60) < 0.01 and abs(results["NH3"]["exact"] - 1.40) < 0.01
assert abs(results["ND3"]["inst"] - 0.099) < 0.001 and abs(results["ND3"]["exact"] - 0.090) < 0.001
period_ps = const.h / (results["NH3"]["exact"] * CM1) * 1e12
print(f"   NH3 model inversion period h/Delta E = {period_ps:.1f} ps (observed: {1e12 / (observed['NH3'] * const.c * 100):.0f} ps)")

# %% [markdown]
# ## E. A compressed hydrogen bond: proton against deuteron in one double well
#
# Illustrative parameters (not fitted to a material): barrier 100 meV, minima 0.40 angstrom
# apart. Classical nuclei at 300 K sit in one well or the other whatever their mass; the
# quantum proton is nearly centred, the deuteron less so.

# %%
V0_HB = 0.100 * const.e  # barrier height (J)
A_HB = 0.20e-10  # half the distance between the two minima (m)
T_HB = 300.0  # temperature (K)
kT = const.k * T_HB  # J
classical_dip = np.exp(-V0_HB / kT)  # classical density at the barrier top relative to the minima
print(f"E. hydrogen-bond model: V0 = 100 meV, 2a = 0.40 A, T = 300 K; classical rho(0)/rho_max = {classical_dip:.3f} for any mass")
hb = {}
for name, mass in (("H", const.m_p), ("D", const.physical_constants["deuteron mass"][0])):
    omega = np.sqrt(8.0 * V0_HB / (mass * A_HB**2))  # rad/s
    S0 = 16.0 * V0_HB / (3.0 * HBAR * omega)  # instanton action / hbar
    a_osc = A_HB / np.sqrt(HBAR / (mass * omega))
    en, xg, vec = levels(a_osc, nlev=12)
    w = np.exp(-(en - en[0]) * HBAR * omega / kT)  # Boltzmann weights
    rho = (vec**2 * w).sum(axis=1) / w.sum()  # thermal position density (per osc. length)
    dip = rho[len(xg) // 2] / rho.max()  # density at the midpoint relative to the maximum
    e0_over_v0 = en[0] * HBAR * omega / V0_HB
    # the thermal density is normalised, and 12 levels are enough at this temperature
    assert abs(np.sum(rho) * (xg[1] - xg[0]) - 1.0) < 1e-9 and w[-1] < 1e-8
    hb[name] = dict(x=xg * np.sqrt(HBAR / (mass * omega)) * 1e10, rho=rho / np.sqrt(HBAR / (mass * omega)) / 1e10,
                    dip=dip, S0=S0, e0=e0_over_v0)
    print(f"   {name}: hbar omega = {HBAR*omega/const.e*1e3:.0f} meV, S0/hbar = {S0:.2f}, E0/V0 = {e0_over_v0:.2f},"
          f" (E1-E0) = {(en[1]-en[0])*HBAR*omega/const.e*1e3:.0f} meV, rho(0)/rho_max = {dip:.2f}")
assert hb["H"]["dip"] > hb["D"]["dip"] > 10 * classical_dip
# values quoted in README Worked example 4
assert abs(classical_dip - 0.021) < 5e-4
assert abs(hb["H"]["dip"] - 0.96) < 0.01 and abs(hb["D"]["dip"] - 0.60) < 0.01
assert abs(hb["H"]["e0"] - 0.88) < 0.01 and abs(hb["D"]["e0"] - 0.71) < 0.01
assert abs(hb["H"]["S0"] - 1.85) < 0.01 and abs(hb["D"]["S0"] - 2.62) < 0.01
assert abs(hb["D"]["S0"] / hb["H"]["S0"] - np.sqrt(const.physical_constants["deuteron mass"][0] / const.m_p)) < 1e-12

# %% [markdown]
# ## Figure

# %%
fig, ax = plt.subplots(2, 2, figsize=(11, 8))

xx = np.linspace(-1.5 * a_demo, 1.5 * a_demo, 400)
ax[0, 0].plot(xx, V(xx, a_demo), "k", label=r"$V(x)$")
ax[0, 0].plot(xx, -V(xx, a_demo), "C3--", label=r"$-V(x)$ (Euclidean)")
ax[0, 0].set_ylim(-1.6, 1.6)
ax[0, 0].set_xlim(-4.8, 10.5)
ax[0, 0].set_xlabel(r"$x$ / $\sqrt{\hbar/m\omega}$")
ax[0, 0].set_ylabel(r"energy / $\hbar\omega$")
ax[0, 0].legend(loc="upper right", fontsize=8)
ins = ax[0, 0].inset_axes([0.69, 0.2, 0.29, 0.42])
ins.plot(tau, x_num, "C0", lw=2)
ins.plot(tau[::20], x_tanh[::20], "k.", ms=3)
ins.set_xlabel(r"$\omega\tau$", fontsize=7)
ins.set_ylabel(r"$x(\tau)$", fontsize=7)
ins.tick_params(labelsize=6)
ax[0, 0].set_title(f"(a) double well, $S_0/\\hbar$ = {S0_demo:.0f}; inset: instanton")

ax[0, 1].semilogy(S0_list, exact, "ko", label="exact diagonalisation")
ax[0, 1].semilogy(S0_list, inst, "C0-", label="instanton, one loop (6.7)")
ax[0, 1].semilogy(S0_list, wkb, "C2--", label=r"WKB $(\hbar\omega_{cl}/\pi)e^{-\gamma}$")
ax[0, 1].set_xlabel(r"$S_0/\hbar$")
ax[0, 1].set_ylabel(r"$\Delta E$ / $\hbar\omega$")
ax[0, 1].legend(fontsize=8)
ax[0, 1].set_title("(b) tunnel splitting")

ax[1, 0].plot(1.0 / S0_list, ratio, "ko", label="exact / one-loop")
inv = np.linspace(0, 0.34, 50)
ax[1, 0].plot(inv, 1.0 - 71.0 / 72.0 * inv, "C0-", label=r"$1-\frac{71}{72}\,\hbar/S_0$ (two loops)")
ax[1, 0].plot(1.0 / S0_list, wkb / exact, "C2s", ms=4, label="WKB / exact")
ax[1, 0].axhline(np.sqrt(np.e / np.pi), color="C2", ls=":", lw=1)
ax[1, 0].set_xlabel(r"$\hbar/S_0$")
ax[1, 0].set_ylabel("ratio")
ax[1, 0].legend(fontsize=8)
ax[1, 0].set_title("(c) approach to the semiclassical limit")

res = results["NH3"]
x_ang = res["x"] * np.sqrt(HBAR / (res["mu"] * res["omega"])) * 1e10  # grid in angstrom
hw = HBAR * res["omega"] / CM1  # hbar*omega in cm^-1
ax[1, 1].plot(x_ang, V(res["x"], res["a"]) * hw, "k")
for n, col in zip(range(4), ("C0", "C3", "C0", "C3")):
    ax[1, 1].axhline(res["en"][n] * hw, color=col, lw=0.8)
for n, col in zip(range(2), ("C0", "C3")):
    psi = res["vec"][:, n] * np.sign(res["vec"][np.argmax(np.abs(res["vec"][:, n])), n])
    ax[1, 1].plot(x_ang, res["en"][n] * hw + 450.0 * psi, col, label=("even" if n == 0 else "odd"))
ax[1, 1].set_xlim(-0.8, 0.8)
ax[1, 1].set_ylim(0, 3200)
ax[1, 1].set_xlabel(r"N height above H$_3$ plane (angstrom)")
ax[1, 1].set_ylabel(r"energy (cm$^{-1}$)")
ax[1, 1].legend(fontsize=8, loc="upper center")
ax[1, 1].set_title(f"(d) NH$_3$ model: $\\Delta E$ = {res['exact']:.2f} cm$^{{-1}}$ (obs. 0.79)")

fig.tight_layout()
fig.savefig(FIG / "instanton_double_well.png", dpi=150, bbox_inches="tight")
print("figure written:", FIG / "instanton_double_well.png")
