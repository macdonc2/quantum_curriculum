# %% [markdown]
# # Module 02, script 01: two-level dynamics on the Bloch sphere
#
# Everything a two-level system can do is rigid precession of its Bloch vector.

# %%
"""Two-level dynamics on the Bloch sphere, Rabi oscillation and the avoided crossing.

What it computes
----------------
1. Precession of the Bloch vector r = <sigma> under H = eps0 + (hbar/2) Omega.sigma
   (README eq. 8.3) and the equation of motion dr/dt = Omega x r (eq. 8.5).
   The propagator from a matrix exponential, the solution from QuTiP's
   Schrodinger solver and Rodrigues' rotation formula must all agree.
2. The Rabi formula (eq. 8.7) for the static two-level problem, for three
   detunings, checked against the propagator. The same problem through its
   resolvent: G_00(z) = <0|(z - H)^-1|0> from a direct matrix inverse against
   the Dyson/self-energy form (eq. 8.10) and the pole expansion (eq. 8.11),
   and the Born series (eq. 6.14) summed to high order where it converges.
3. The avoided crossing (eq. 8.6), illustrated with the ammonia inversion
   doublet in a static electric field (Worked example 2): levels
   E0 +/- sqrt(A^2 + (mu E)^2) with 2A = h * 23.870 GHz and mu = 1.47 D.
4. A driven two-level system, H(t) = -(hbar w0/2) sigma_z + hbar W cos(w t) sigma_x,
   integrated without approximation and compared with the rotating-wave
   result (eq. 8.9). The residual is the effect of the counter-rotating term
   of eq. (8.8): a ripple at twice the drive frequency whose amplitude in the
   population is about W/(4 w0) on resonance (0.005 for W/w0 = 0.02) and is
   first order in W/w0 (checked by halving the drive strength). The ripple is
   too small to see on the scale of the population curves, so panel (c) of
   the figure carries an inset of the difference exact - RWA.

What to expect
--------------
All assertions pass; two figures are written to ../figures:
bloch_rabi.png and avoided_crossing.png.
"""
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import qutip as qt
from scipy import constants as C
from scipy.integrate import solve_ivp
from scipy.linalg import expm

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)

# Pauli matrices (dimensionless); basis order (|0>, |1>) with sigma_z|0> = +|0>
SX = np.array([[0, 1], [1, 0]], dtype=complex)
SY = np.array([[0, -1j], [1j, 0]], dtype=complex)
SZ = np.array([[1, 0], [0, -1]], dtype=complex)
SIGMA = np.array([SX, SY, SZ])
KET0 = np.array([1, 0], dtype=complex)  # north pole of the Bloch sphere
KET1 = np.array([0, 1], dtype=complex)  # south pole


def bloch_vector(psi):
    """Bloch vector r_i = <psi|sigma_i|psi> (dimensionless, |r| = 1 for a pure state)."""
    return np.real(np.array([psi.conj() @ s @ psi for s in SIGMA]))


def rodrigues(r0, omega_vec, t):
    """Rotate r0 about the axis omega_vec by the angle |omega_vec| t (right-handed)."""
    w = np.linalg.norm(omega_vec)  # rad/s
    n = omega_vec / w  # unit rotation axis
    a = w * t  # rotation angle, rad
    return r0 * np.cos(a) + np.cross(n, r0) * np.sin(a) + n * np.dot(n, r0) * (1 - np.cos(a))


# %% [markdown]
# ## 1. Precession: three independent calculations of the same Bloch vector

# %%
# Work in angular-frequency units: H/hbar = (1/2) Omega.sigma, with Omega in rad/s.
OMEGA = np.array([0.6, -0.3, 0.8]) * 2 * np.pi * 1.0e3  # precession vector, rad/s (kHz scale)
theta0, phi0 = 0.7, 1.9  # polar and azimuthal angles of the initial state, rad
psi0 = np.array([np.cos(theta0 / 2), np.exp(1j * phi0) * np.sin(theta0 / 2)])
r0 = bloch_vector(psi0)
assert np.allclose(r0, [np.sin(theta0) * np.cos(phi0), np.sin(theta0) * np.sin(phi0), np.cos(theta0)])

H_over_hbar = 0.5 * np.einsum("i,ijk->jk", OMEGA, SIGMA)  # rad/s
times = np.linspace(0.0, 2.0e-3, 201)  # s

r_expm = np.array([bloch_vector(expm(-1j * H_over_hbar * t) @ psi0) for t in times])
r_rot = np.array([rodrigues(r0, OMEGA, t) for t in times])

# QuTiP: solve the Schrodinger equation and record <sigma_x>, <sigma_y>, <sigma_z>
res = qt.sesolve(
    qt.Qobj(H_over_hbar),
    qt.Qobj(psi0),
    times,
    e_ops=[qt.sigmax(), qt.sigmay(), qt.sigmaz()],
    options={"atol": 1e-12, "rtol": 1e-10, "nsteps": 20000},
)
r_qutip = np.array(res.expect).T

err_rot = np.max(np.abs(r_expm - r_rot))
err_qutip = np.max(np.abs(r_expm - r_qutip))
print(f"Precession: max |r_expm - r_Rodrigues| = {err_rot:.2e}")
print(f"Precession: max |r_expm - r_QuTiP|     = {err_qutip:.2e}")
assert err_rot < 1e-10
assert err_qutip < 1e-6

# The component of r along Omega is conserved (it is <H - eps0> up to a factor).
proj = r_expm @ (OMEGA / np.linalg.norm(OMEGA))
assert np.ptp(proj) < 1e-10

# %% [markdown]
# ## 2. The Rabi formula for a static coupling

# %%
W = 2 * np.pi * 1.0e3  # coupling W/hbar, rad/s (real and positive here)
detunings = np.array([0.0, 1.0, 3.0]) * 2 * W  # (E_0 - E_1)/hbar in rad/s; 0, 2W, 6W
t_rabi = np.linspace(0, 2.0e-3, 401)  # s


def rabi_formula(t, delta, w):
    """P(0 -> 1) for H/hbar = (delta/2) sigma_z + w sigma_x  (README eq. 8.7)."""
    omega = np.sqrt(delta**2 + 4 * w**2)  # generalised Rabi angular frequency, rad/s
    return (4 * w**2 / omega**2) * np.sin(omega * t / 2) ** 2


rabi_curves = []
for delta in detunings:
    Hd = 0.5 * delta * SZ + W * SX
    p_num = np.array([abs(KET1.conj() @ expm(-1j * Hd * t) @ KET0) ** 2 for t in t_rabi])
    p_ana = rabi_formula(t_rabi, delta, W)
    err = np.max(np.abs(p_num - p_ana))
    print(f"Rabi: detuning/(2W) = {delta / (2 * W):.1f}, max amplitude {p_ana.max():.4f}, "
          f"max |numeric - formula| = {err:.2e}")
    assert err < 1e-10
    rabi_curves.append(p_num)

# %% [markdown]
# ## 2b. The same problem through its resolvent (eqs. 6.14, 8.10, 8.11)

# %%
# Work with H/hbar, so every "energy" below is an angular frequency in rad/s and G has units of s/rad.
W_c = W * np.exp(0.7j)  # complex coupling <0|H|1>/hbar, rad/s (the phase must drop out of G_00)
max_err_dyson = max_err_poles = 0.0
for delta in detunings:
    e0, e1 = 0.5 * delta, -0.5 * delta  # uncoupled levels E_0/hbar, E_1/hbar, rad/s
    H2 = np.array([[e0, W_c], [np.conj(W_c), e1]])  # H/hbar, rad/s
    e_minus, e_plus = np.linalg.eigvalsh(H2)  # exact levels E_-/hbar, E_+/hbar, rad/s
    omega = np.sqrt(delta**2 + 4 * W**2)  # splitting (E_+ - E_-)/hbar, rad/s
    assert abs((e_plus - e_minus) - omega) < 1e-9 * omega  # eq. (8.6)
    cos2 = 0.5 * (1 + delta / omega)  # cos^2(vartheta/2): weight of |0> in the upper eigenstate
    for z in W * np.array([0.3 + 0.2j, -1.7 + 0.05j, 4.0 - 1.0j, 0.1 + 3.0j]):  # complex test energies, rad/s
        g00_inverse = np.linalg.inv(z * np.eye(2) - H2)[0, 0]
        sigma = W**2 / (z - e1)  # self-energy Sigma(z)/hbar, rad/s
        g00_dyson = 1 / (z - e0 - sigma)  # eq. (8.10)
        g00_poles = cos2 / (z - e_plus) + (1 - cos2) / (z - e_minus)  # eq. (8.11)
        max_err_dyson = max(max_err_dyson, abs(g00_dyson / g00_inverse - 1))
        max_err_poles = max(max_err_poles, abs(g00_poles / g00_inverse - 1))
print(f"Resolvent: max relative error of G_00, self-energy form (8.10): {max_err_dyson:.1e}; "
      f"pole expansion (8.11): {max_err_poles:.1e}")
assert max_err_dyson < 1e-12 and max_err_poles < 1e-12

# Born series (6.14): G = G0 + G0 V G0 + ... converges only where |W|^2 < |z - E_0||z - E_1|.
delta = detunings[1]
e0, e1 = 0.5 * delta, -0.5 * delta  # rad/s
V2 = np.array([[0, W_c], [np.conj(W_c), 0]])  # coupling V/hbar, rad/s
H2 = np.diag([e0, e1]) + V2
for z, converges in [(W * (4.0 + 1.0j), True), (W * (0.5 + 0.2j), False)]:  # far from, and between, the levels
    G0 = np.diag([1 / (z - e0), 1 / (z - e1)])  # unperturbed resolvent, s/rad
    ratio = W**2 / abs((z - e0) * (z - e1))  # modulus of the geometric ratio of the series for G_00
    term, born = G0.copy(), G0.copy()
    for _ in range(60):
        term = G0 @ V2 @ term
        born = born + term
    err_born = abs(born[0, 0] / np.linalg.inv(z * np.eye(2) - H2)[0, 0] - 1)
    print(f"Born series at z = ({z.real / W:.1f} + {z.imag / W:.1f}i) W: ratio {ratio:.3f}, "
          f"relative error after 60 terms {err_born:.1e}")
    assert (ratio < 1) == converges
    assert (err_born < 1e-10) if converges else (err_born > 1.0)

# %% [markdown]
# ## 3. Avoided crossing: ammonia in a static electric field

# %%
NU_INV = 23.870e9  # NH3 (J,K)=(3,3) inversion frequency, Hz
A = 0.5 * C.h * NU_INV  # tunnelling matrix element, J (splitting is 2A)
DEBYE = 1e-21 / C.c  # 1 debye in C m
MU = 1.47 * DEBYE  # NH3 electric dipole moment, C m
print(f"\nAmmonia: 2A = {2 * A / C.e * 1e6:.2f} micro-eV, A = {A / C.e * 1e6:.2f} micro-eV")
print(f"Ammonia: mu = {MU:.3e} C m; field at which mu*E = A: {A / MU:.3e} V/m")

E_field = np.linspace(-3.0e6, 3.0e6, 601)  # static field, V/m
levels = np.empty((E_field.size, 2))  # eigenvalues relative to E0, J
weight_L = np.empty((E_field.size, 2))  # |<L|eigenstate>|^2
for i, Ef in enumerate(E_field):
    # basis (|L>, |R>): dipole energies +mu*E and -mu*E, tunnelling -A
    Hm = np.array([[MU * Ef, -A], [-A, -MU * Ef]])
    vals, vecs = np.linalg.eigh(Hm)
    levels[i] = vals
    weight_L[i] = np.abs(vecs[0, :]) ** 2
analytic = np.sqrt(A**2 + (MU * E_field) ** 2)  # half the level splitting, J (eq. W2.1)
assert np.allclose(levels[:, 1], analytic, rtol=1e-12)
assert np.allclose(levels[:, 0], -analytic, rtol=1e-12)
# Eigenvector check: the upper state has weight (1/2)(1 + mu E / sqrt(A^2 + mu^2 E^2)) on |L>,
# i.e. cos^2(vartheta/2) with tan(vartheta) = 2|W|/Delta = A/(mu E) (eq. 8.6); the lower state has the rest.
weight_upper_analytic = 0.5 * (1 + MU * E_field / analytic)  # dimensionless
assert np.allclose(weight_L[:, 1], weight_upper_analytic, atol=1e-12)
assert np.allclose(weight_L[:, 0], 1 - weight_upper_analytic, atol=1e-12)
gap_min = np.min(levels[:, 1] - levels[:, 0])
print(f"Ammonia: minimum gap = {gap_min / C.h / 1e9:.3f} GHz (should be 23.870)")
assert abs(gap_min / C.h - NU_INV) < 1e-6 * NU_INV

Ef_demo = 1.0e6  # V/m (10 kV/cm), a representative focuser field
shift = np.sqrt(A**2 + (MU * Ef_demo) ** 2) - A  # Stark shift of the upper level, J
print(f"Ammonia: at {Ef_demo:.1e} V/m, mu*E/A = {MU * Ef_demo / A:.3f}, "
      f"upper-level shift = {shift / C.e * 1e6:.2f} micro-eV = {shift / C.h / 1e9:.2f} GHz")

# %% [markdown]
# ## 4. A resonant drive without the rotating-wave approximation

# %%
w0 = 2 * np.pi * 1.0e6  # transition angular frequency, rad/s
Wd = 0.02 * w0  # drive strength (Rabi angular frequency on resonance), rad/s


def driven_population(delta, t_end, n_out=4001, wd=Wd):
    """Integrate i d(psi)/dt = [-(w0/2) sz + wd cos(w t) sx] psi from |0>; return t, P1(t).

    delta: detuning w - w0 (rad/s); t_end: duration (s); wd: drive strength (rad/s).
    n_out output times; the default resolves the ripple at 2w (20 points per ripple period
    for wd/w0 = 0.02 over two Rabi periods).
    """
    w = w0 + delta  # drive angular frequency, rad/s

    def rhs(t, y):
        psi = y[:2] + 1j * y[2:]
        dpsi = -1j * ((-0.5 * w0) * (SZ @ psi) + wd * np.cos(w * t) * (SX @ psi))
        return np.concatenate([dpsi.real, dpsi.imag])

    t_eval = np.linspace(0, t_end, n_out)
    sol = solve_ivp(rhs, (0, t_end), [1, 0, 0, 0], t_eval=t_eval, rtol=1e-9, atol=1e-11, method="DOP853")
    return sol.t, sol.y[1] ** 2 + sol.y[3] ** 2


def rwa_population(t, delta, wd=Wd):
    """Rotating-wave result, README eq. (8.9); wd is the Rabi angular frequency (rad/s)."""
    om = np.sqrt(wd**2 + delta**2)  # generalised Rabi angular frequency, rad/s
    return (wd**2 / om**2) * np.sin(om * t / 2) ** 2


driven = {}
for delta in (0.0, Wd, 3 * Wd):
    t_d, p_d = driven_population(delta, 2 * 2 * np.pi / Wd)
    p_rwa = rwa_population(t_d, delta)
    err = np.max(np.abs(p_d - p_rwa))
    driven[delta] = (t_d, p_d, p_rwa)
    print(f"Driven: detuning = {delta / Wd:.0f} W, max |exact - RWA| = {err:.4f} "
          f"= {err / (Wd / (4 * w0)):.2f} x W/(4 w0)")
    # the counter-rotating term must be visible (lower bound) and small (upper bound)
    assert 0.5 * Wd / (4 * w0) < err < 4 * Wd / (4 * w0)

# On resonance the ripple amplitude is W/(4 w0) to leading order, and it is first order in W/w0:
# halving the drive strength (over the same two Rabi periods) halves the deviation from the RWA.
err_full = np.max(np.abs(driven[0.0][1] - driven[0.0][2]))
t_h, p_h = driven_population(0.0, 2 * 2 * np.pi / (0.5 * Wd), n_out=8001, wd=0.5 * Wd)
err_half = np.max(np.abs(p_h - rwa_population(t_h, 0.0, wd=0.5 * Wd)))
print(f"Driven, on resonance: ripple = {err_full:.5f} (W/4w0 = {Wd / (4 * w0):.5f}); "
      f"with W/2: {err_half:.5f}; ratio = {err_full / err_half:.2f} (expected 2)")
assert abs(err_full / (Wd / (4 * w0)) - 1) < 0.15
assert abs(err_full / err_half - 2) < 0.3

# %% [markdown]
# ## Figures

# %%
fig = plt.figure(figsize=(12.5, 4.2))

# (a) Bloch-sphere trajectories for the three detunings of section 2
ax = fig.add_subplot(1, 3, 1, projection="3d")
u, v = np.meshgrid(np.linspace(0, 2 * np.pi, 40), np.linspace(0, np.pi, 20))
ax.plot_wireframe(np.cos(u) * np.sin(v), np.sin(u) * np.sin(v), np.cos(v), color="0.85", lw=0.4)
colors = ["C0", "C1", "C2"]
for delta, col in zip(detunings, colors):
    om_vec = np.array([2 * W, 0.0, delta])
    traj = np.array([rodrigues(np.array([0, 0, 1.0]), om_vec, t) for t in np.linspace(0, 2 * np.pi / np.linalg.norm(om_vec), 200)])
    ax.plot(*traj.T, color=col, lw=2)
    n = om_vec / np.linalg.norm(om_vec)
    ax.plot([0, n[0]], [0, n[1]], [0, n[2]], color=col, ls="--", lw=1)
ax.set_xlabel(r"$r_x$"); ax.set_ylabel(r"$r_y$"); ax.set_zlabel(r"$r_z$")
ax.set_title("(a) precession about $\\mathbf{\\Omega}$ (dashed)")
ax.set_box_aspect((1, 1, 1))
ax.view_init(elev=18, azim=-60)

# (b) Rabi oscillation
ax = fig.add_subplot(1, 3, 2)
for delta, col, curve in zip(detunings, colors, rabi_curves):
    ax.plot(t_rabi * 1e3, curve, color=col, label=rf"$\Delta/2\vert W\vert = {delta / (2 * W):.0f}$")
ax.set_xlabel("time (ms)"); ax.set_ylabel(r"$P_{0\to1}(t)$")
ax.set_title("(b) Rabi oscillation, static coupling"); ax.legend(fontsize=8, loc="upper right")
ax.set_ylim(0, 1.05)

# (c) driven system: exact vs rotating-wave
ax = fig.add_subplot(1, 3, 3)
for (delta, (t_d, p_d, p_rwa)), col in zip(driven.items(), colors):
    ax.plot(t_d * Wd / (2 * np.pi), p_d, color=col, lw=1.2, label=rf"exact, $\delta = {delta / Wd:.0f}\,\Omega_R$")
    ax.plot(t_d * Wd / (2 * np.pi), p_rwa, color="k", lw=0.8, ls=":")
ax.set_xlabel(r"$\Omega_R t / 2\pi$"); ax.set_ylabel(r"$P_{0\to1}(t)$")
ax.set_title("(c) resonant drive: exact (colour) vs RWA (dotted)"); ax.legend(fontsize=7, loc="upper right")
ax.set_ylim(0, 1.05)
# inset: the counter-rotating ripple itself, exact minus RWA on resonance, over a tenth of a Rabi period
t_d, p_d, p_rwa = driven[0.0]
x_in = t_d * Wd / (2 * np.pi)  # time in Rabi periods (dimensionless)
sel = (x_in >= 0.20) & (x_in <= 0.30)
axin = ax.inset_axes([0.40, 0.56, 0.24, 0.26])
axin.plot(x_in[sel], (p_d[sel] - p_rwa[sel]) * 1e3, "C0", lw=0.8)
axin.axhline(Wd / (4 * w0) * 1e3, color="k", ls=":", lw=0.6)
axin.axhline(-Wd / (4 * w0) * 1e3, color="k", ls=":", lw=0.6)
axin.set_title(r"(exact $-$ RWA) $\times10^{3}$, $\delta=0$;" + "\n" + r"dotted: $\pm\Omega_R/4\omega_0$", fontsize=6)
axin.set_xlabel(r"$\Omega_R t/2\pi$", fontsize=6, labelpad=1)
axin.tick_params(labelsize=6)
fig.tight_layout()
fig.savefig(FIG / "bloch_rabi.png", dpi=150, bbox_inches="tight")
plt.close(fig)

fig, axes = plt.subplots(1, 2, figsize=(10, 4))
ax = axes[0]
ax.plot(E_field / 1e6, levels[:, 1] / C.e * 1e6, "C3", label="upper (low-field seeking)")
ax.plot(E_field / 1e6, levels[:, 0] / C.e * 1e6, "C0", label="lower (high-field seeking)")
ax.plot(E_field / 1e6, MU * E_field / C.e * 1e6, "k:", lw=0.8, label=r"uncoupled $\pm\mu\mathcal{E}$")
ax.plot(E_field / 1e6, -MU * E_field / C.e * 1e6, "k:", lw=0.8)
ax.annotate("", xy=(0, A / C.e * 1e6), xytext=(0, -A / C.e * 1e6), arrowprops=dict(arrowstyle="<->"))
ax.text(0.1, 0, r"$2A = h\times 23.870$ GHz", fontsize=8, va="center")
ax.set_xlabel(r"static field $\mathcal{E}$ (MV/m)"); ax.set_ylabel(r"$E - E_0$ ($\mu$eV)")
ax.set_title("NH$_3$ inversion doublet: avoided crossing"); ax.legend(fontsize=8, loc="lower left")
ax = axes[1]
ax.plot(E_field / 1e6, weight_L[:, 1], "C3", label=r"upper state: $\vert\langle L\vert +\rangle\vert^2$")
ax.plot(E_field / 1e6, weight_L[:, 0], "C0", label=r"lower state: $\vert\langle L\vert -\rangle\vert^2$")
ax.set_xlabel(r"static field $\mathcal{E}$ (MV/m)"); ax.set_ylabel("weight on $\\vert L\\rangle$")
ax.set_title("eigenstates exchange character"); ax.legend(fontsize=8)
fig.tight_layout()
fig.savefig(FIG / "avoided_crossing.png", dpi=150, bbox_inches="tight")
plt.close(fig)

print("\nAll checks passed; figures written to", FIG)
