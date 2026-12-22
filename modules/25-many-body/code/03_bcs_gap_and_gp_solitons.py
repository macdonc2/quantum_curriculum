"""Module 25, script 03: two macroscopic wavefunctions, solved numerically.

What the script does
--------------------
Part A, the BCS gap equation (README eqs. 3.9 and 3.12). In units where the cutoff
energy hbar*omega_D = 1 and k_B = 1, with dimensionless coupling lam = N(0) V,

    1/lam = int_0^1 dxi tanh(E/2T)/E,      E = sqrt(xi^2 + Delta^2).

Checks, all asserted:
  A1. The T = 0 root equals the closed form Delta_0 = 1/sinh(1/lam) to 1e-10.
  A2. The root of the Delta -> 0 equation equals the weak-coupling
      k_B T_c = (2 e^gamma / pi) hbar omega_D e^{-1/lam} to 1e-6 (relative), lam = 0.2.
  A3. Delta_0 / k_B T_c -> pi / e^gamma = 1.764 (to 1e-4 at lam = 0.2).
  A4. Near T_c, Delta(T) = 3.063 k_B T_c sqrt(1 - T/T_c) (to 1 % at T = 0.995 T_c).
  A5. The specific-heat jump Delta C / C_n = 12 / (7 zeta(3)) = 1.426 (to 1 %), obtained
      from the slope of Delta^2 at T_c.

Part B, the Gross-Pitaevskii equation (README eq. 1.11) in 1D, solved by the split-step
Fourier method (second-order Strang splitting). Units hbar = m = 1 and g n_0 = 1, so that the
sound speed c = 1 and the healing length xi = 1/sqrt(2) (README eqs. 1.6, 1.7).

  B1. Bogoliubov dispersion. A uniform condensate is given a small density modulation at
      wavenumber q; the measured oscillation frequency of the q Fourier component equals
      omega_q = sqrt(e_q (e_q + 2 g n_0)), e_q = q^2/2 (README eq. 1.5), to 0.1 %.
  B2. Grey solitons. Two grey solitons (README eq. 1.13) with velocities +v and -v (their
      phase jumps cancel, so the pair fits a periodic box) keep their shape; the measured
      density minimum is n_0 v^2/c^2 and the measured speed is v, both to 1 %.
  B3. A black soliton (v = 0) pair is stationary; the density profile at t = 20 differs from
      the initial tanh^2 profile by less than 1e-3.
  B4. Norm and energy are conserved to 1e-8 and 1e-5 (relative).
  B5. Bright soliton of the attractive gas (g < 0, README eq. 1.14): sech profile moving at velocity v keeps
      its peak density to 1e-3 and its centre moves at v to 1e-3.

Expect: all assertions pass; figures/bcs_gap.png and figures/gp_solitons.png.
Run time a few seconds.

Run from the repository root:
  .venv/bin/python modules/25-many-body/code/03_bcs_gap_and_gp_solitons.py
"""
# %%
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq, curve_fit
from scipy.special import zeta

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)
EG = np.euler_gamma  # Euler's constant, 0.5772...

# %% [markdown]
# ## Part A. The BCS gap equation


# %%
def gap_rhs(Delta, T):
    """int_0^1 tanh(E/2T)/E dxi (dimensionless; energies in units of hbar omega_D)."""
    if T == 0:
        f = lambda xi: 1.0 / np.sqrt(xi**2 + Delta**2)
    elif Delta == 0:
        f = lambda xi: np.tanh(xi / (2 * T)) / xi if xi > 0 else 1 / (2 * T)
    else:
        f = lambda xi: np.tanh(np.sqrt(xi**2 + Delta**2) / (2 * T)) / np.sqrt(xi**2 + Delta**2)
    pts = [Delta, T] if T > 0 else [Delta]
    pts = [p for p in pts if 0 < p < 1]
    val, _ = quad(f, 0, 1, points=pts or None, limit=400, epsabs=1e-14, epsrel=1e-13)
    return val


def solve_gap(lam, T):
    """Delta(T) for coupling lam; returns 0 above T_c."""
    g = lambda D: gap_rhs(D, T) - 1 / lam
    if g(1e-14) < 0:
        return 0.0
    return brentq(g, 1e-14, 5.0, xtol=1e-15, rtol=1e-14)


def solve_Tc(lam):
    return brentq(lambda T: gap_rhs(0.0, T) - 1 / lam, 1e-8, 1.0, xtol=1e-16, rtol=1e-14)


lam = 0.2  # N(0)V, weak coupling (aluminium is about 0.17)
D0 = solve_gap(lam, 0.0)
D0_exact = 1 / np.sinh(1 / lam)
print(f"A1: Delta_0 = {D0:.12e}, 1/sinh(1/lam) = {D0_exact:.12e}")
assert abs(D0 - D0_exact) < 1e-10 * D0_exact

Tc = solve_Tc(lam)
Tc_wc = 2 * np.exp(EG) / np.pi * np.exp(-1 / lam)
print(f"A2: k_B T_c = {Tc:.10e}, (2e^gamma/pi) e^(-1/lam) = {Tc_wc:.10e}, "
      f"2e^gamma/pi = {2 * np.exp(EG) / np.pi:.5f}")
assert abs(Tc / Tc_wc - 1) < 1e-6

ratio = D0 / Tc
print(f"A3: Delta_0/k_B T_c = {ratio:.6f}; pi/e^gamma = {np.pi / np.exp(EG):.6f}; "
      f"2 Delta_0/k_B T_c = {2 * ratio:.4f}")
assert abs(ratio - np.pi / np.exp(EG)) < 1e-4

coef = np.sqrt(8 * np.pi**2 / (7 * zeta(3)))  # Delta ~ coef * T_c sqrt(1 - T/T_c)
t = 0.995
Dn = solve_gap(lam, t * Tc)
print(f"A4: Delta(0.995 T_c)/(k_B T_c sqrt(1-t)) = {Dn / (Tc * np.sqrt(1 - t)):.4f}; "
      f"sqrt(8 pi^2/7 zeta(3)) = {coef:.4f}")
assert abs(Dn / (Tc * np.sqrt(1 - t)) / coef - 1) < 0.01

# Specific-heat jump: Delta C = N(0) (-d Delta^2/dT) at T_c; C_n = (2 pi^2/3) N(0) k_B^2 T_c
t1, t2 = 0.998, 0.996
slope = -(solve_gap(lam, t1 * Tc) ** 2 - solve_gap(lam, t2 * Tc) ** 2) / ((t1 - t2) * Tc)
jump = slope / (2 * np.pi**2 / 3 * Tc)
print(f"A5: Delta C/C_n = {jump:.4f}; 12/(7 zeta(3)) = {12 / (7 * zeta(3)):.4f}")
assert abs(jump / (12 / (7 * zeta(3))) - 1) < 0.01

ts = np.linspace(0.0, 1.0, 61)
Dcurve = np.array([solve_gap(lam, ti * Tc) if ti > 0 else D0 for ti in ts])
# strong-ish coupling for comparison: the universal curve is nearly unchanged in BCS theory
lam2 = 0.4
Tc2, D02 = solve_Tc(lam2), solve_gap(lam2, 0.0)
Dcurve2 = np.array([solve_gap(lam2, ti * Tc2) if ti > 0 else D02 for ti in ts])
print(f"    lam = 0.4: 2 Delta_0/k_B T_c = {2 * D02 / Tc2:.4f} (cutoff corrections)")

# %%
fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
ax[0].plot(ts, Dcurve / D0, "C0-", label=rf"$\lambda={lam}$")
ax[0].plot(ts, Dcurve2 / D02, "C1--", label=rf"$\lambda={lam2}$")
tt = np.linspace(0.8, 1, 50)
ax[0].plot(tt, coef * np.sqrt(1 - tt) * Tc / D0, "k:", label=r"$3.06\,k_BT_c\sqrt{1-T/T_c}$")
ax[0].set_xlabel("$T/T_c$")
ax[0].set_ylabel(r"$\Delta(T)/\Delta(0)$")
ax[0].set_title("(a) solution of the BCS gap equation")
ax[0].set_ylim(0, 1.1)
ax[0].legend()
xi = np.linspace(-6, 6, 400)  # xi_k in units of Delta_0
E = np.sqrt(xi**2 + 1)
ax[1].plot(xi, E, "C0-", label=r"$E_k=\sqrt{\xi_k^2+\Delta^2}$")
ax[1].plot(xi, np.abs(xi), "k:", label=r"normal metal $\vert\xi_k\vert$")
ax[1].plot(xi, 0.5 * (1 - xi / E) * 4, "C2-", label=r"$4v_k^2$ (occupation $\times4$)")
ax[1].set_xlabel(r"$\xi_k/\Delta$")
ax[1].set_ylabel(r"energy ($\Delta$)")
ax[1].set_title("(b) Bogoliubov quasiparticles and occupation")
ax[1].legend()
fig.tight_layout()
fig.savefig(FIG / "bcs_gap.png", dpi=150, bbox_inches="tight")

# %% [markdown]
# ## Part B. The Gross-Pitaevskii equation by split-step Fourier
#
# $i\partial_t\psi = -\tfrac12\partial_x^2\psi + (g\lvert\psi\rvert^2-\mu)\psi$, with
# Strang splitting: half a nonlinear step, a full kinetic step in Fourier space, half a
# nonlinear step. The nonlinear sub-step is exact because it conserves $\lvert\psi\rvert^2$.


# %%
def make_grid(Lbox, N):
    x = (np.arange(N) - N // 2) * (Lbox / N)  # position (units of hbar/(m c))
    k = 2 * np.pi * np.fft.fftfreq(N, d=Lbox / N)  # wavenumber
    return x, k


def evolve(psi, k, g, mu, dt, nsteps, record=None, every=1):
    kin = np.exp(-0.5j * k**2 * dt)
    out = []
    for n in range(nsteps):
        psi = psi * np.exp(-0.5j * dt * (g * np.abs(psi) ** 2 - mu))
        psi = np.fft.ifft(kin * np.fft.fft(psi))
        psi = psi * np.exp(-0.5j * dt * (g * np.abs(psi) ** 2 - mu))
        if record is not None and n % every == 0:
            out.append(record(psi))
    return psi, out


def energy(psi, k, g, dx):
    psik = np.fft.fft(psi)
    kinetic = 0.5 * np.sum(k**2 * np.abs(psik) ** 2) * dx / psi.size
    return kinetic + 0.5 * g * np.sum(np.abs(psi) ** 4) * dx


g, n0 = 1.0, 1.0  # g n0 = 1: c = 1, healing length xi = 1/sqrt(2)
mu = g * n0

# B1: Bogoliubov dispersion
Lbox, N = 80.0, 512
x, k = make_grid(Lbox, N)
dt, T_run = 0.005, 100.0
nsteps = int(T_run / dt)
modes = [2, 3, 5, 8, 12, 16, 24]
q_meas, w_meas = [], []
for m in modes:
    q = 2 * np.pi * m / Lbox
    psi0 = np.sqrt(n0) * (1 + 1e-4 * np.cos(q * x)).astype(complex)
    _, rec = evolve(psi0, k, g, mu, dt, nsteps,
                    record=lambda p: np.sum(np.abs(p) ** 2 * np.cos(q * x)), every=1)
    sig = np.array(rec)
    tt = dt * (np.arange(sig.size) + 1)  # record() is called after each step
    # A real initial perturbation starts at rest, so linear theory gives
    # delta n_q(t) = A cos(omega t) + B. First guess from the zero-padded FFT peak,
    # then a least-squares fit of the three parameters.
    spec = np.abs(np.fft.rfft(sig - sig.mean(), n=16 * sig.size))
    w_guess = 2 * np.pi * np.fft.rfftfreq(16 * sig.size, d=dt)[np.argmax(spec)]
    popt, _ = curve_fit(lambda t_, A, w, B: A * np.cos(w * t_) + B, tt, sig,
                        p0=[sig[0] - sig.mean(), w_guess, sig.mean()])
    q_meas.append(q)
    w_meas.append(abs(popt[1]))
q_meas, w_meas = np.array(q_meas), np.array(w_meas)
w_bog = np.sqrt(0.5 * q_meas**2 * (0.5 * q_meas**2 + 2 * g * n0))
print("\nB1: Bogoliubov dispersion from GP evolution")
for q, wm, wb in zip(q_meas, w_meas, w_bog):
    print(f"   q = {q:6.3f}: omega measured {wm:.5f}, Bogoliubov {wb:.5f}, ratio {wm / wb:.5f}")
assert np.all(np.abs(w_meas / w_bog - 1) < 1e-3)

# B2: grey soliton pair, velocities +v and -v
Lbox, N = 120.0, 1024
x, k = make_grid(Lbox, N)
dx = Lbox / N
v = 0.5  # soliton speed in units of c
gam = np.sqrt(1 - v**2)
x1, x2 = -30.0, 30.0


def grey(xx, vv):
    gg = np.sqrt(1 - vv**2)
    return 1j * vv + gg * np.tanh(gg * xx)  # README eq. 1.13 with c = 1, sqrt(2) xi = 1


psi0 = np.sqrt(n0) * grey(x - x1, v) * grey(x - x2, -v)
# the soliton at x2 moves at -v and its phase jump cancels that of the first, so the product
# tends to sqrt(n0) at both ends of the box and fits periodic boundary conditions.
dt, T_run = 0.002, 20.0
nsteps = int(T_run / dt)
N0 = np.sum(np.abs(psi0) ** 2) * dx
E0 = energy(psi0, k, g, dx) - mu * N0
psiT, _ = evolve(psi0, k, g, mu, dt, nsteps)
nT = np.abs(psiT) ** 2
left = x < 0
i1 = np.argmin(np.where(left, nT, np.inf))
# refine the minimum by a parabola through three points
y0, y1, y2 = nT[i1 - 1], nT[i1], nT[i1 + 1]
off = 0.5 * (y0 - y2) / (y0 - 2 * y1 + y2)
xmin = x[i1] + off * dx
nmin = y1 - 0.25 * (y0 - y2) * off
v_meas = (xmin - x1) / T_run
print(f"\nB2: grey soliton: measured speed {v_meas:.5f} (v = {v}), "
      f"minimum density {nmin:.5f} (n0 v^2/c^2 = {n0 * v**2:.5f})")
assert abs(v_meas / v - 1) < 0.01
assert abs(nmin / (n0 * v**2) - 1) < 0.01
N1 = np.sum(nT) * dx
E1 = energy(psiT, k, g, dx) - mu * N1
print(f"B4: relative norm change {abs(N1 / N0 - 1):.1e}, relative energy change "
      f"{abs(E1 / E0 - 1):.1e}")
assert abs(N1 / N0 - 1) < 1e-8 and abs(E1 / E0 - 1) < 1e-5
grey_snapshots = []
psi = psi0.copy()
for j in range(5):
    grey_snapshots.append(np.abs(psi) ** 2)
    psi, _ = evolve(psi, k, g, mu, dt, int(10.0 / dt))

# B3: black soliton pair is stationary
psib = np.sqrt(n0) * np.tanh(x - x1) * np.tanh(x - x2)
psibT, _ = evolve(psib.astype(complex), k, g, mu, dt, nsteps)
dev = np.max(np.abs(np.abs(psibT) ** 2 - np.abs(psib) ** 2))
print(f"B3: black soliton pair, max density change over t = {T_run}: {dev:.1e}")
assert dev < 1e-3

# B5: bright soliton, attractive interaction
gb = -1.0  # attractive coupling
n_peak = 1.0  # peak density
wb = 1 / np.sqrt(abs(gb) * n_peak)  # width hbar/sqrt(m |g| n_p)
vb = 0.8
Lbox, N = 80.0, 1024
x, k = make_grid(Lbox, N)
psi_b = np.sqrt(n_peak) / np.cosh(x / wb) * np.exp(1j * vb * x)
T_b = 25.0
psi_bT, _ = evolve(psi_b, k, gb, 0.0, 0.002, int(T_b / 0.002))
nb = np.abs(psi_bT) ** 2
xc = (x + Lbox / 2 - vb * T_b) % Lbox - Lbox / 2  # coordinate relative to expected centre
centre_offset = np.sum(xc * nb) / np.sum(nb)
print(f"B5: bright soliton: peak density {nb.max():.5f} (initial {n_peak}), "
      f"centre offset from x = v t: {centre_offset:.1e}")
assert abs(nb.max() - n_peak) < 1e-3 and abs(centre_offset) < 1e-3

# %%
fig, ax = plt.subplots(1, 3, figsize=(15, 4.2))
qq = np.linspace(0, 1.05 * q_meas.max(), 200)
ax[0].plot(qq, np.sqrt(0.5 * qq**2 * (0.5 * qq**2 + 2)), "k-", label="Bogoliubov, eq. (1.5)")
ax[0].plot(qq, qq, "k:", label="phonon $cq$")
ax[0].plot(qq, 0.5 * qq**2 + 1, "k--", lw=0.8, label=r"$\hbar q^2/2m+gn_0$")
ax[0].plot(q_meas, w_meas, "o", color="C3", label="GP split-step")
ax[0].set_xlabel(r"$q$ (units of $mc/\hbar$)")
ax[0].set_ylabel(r"$\omega_q$ (units of $mc^2/\hbar$)")
ax[0].set_title("(a) Bogoliubov dispersion from GP dynamics")
ax[0].set_ylim(0, 1.1 * w_meas.max())
ax[0].legend(fontsize=8)
xg = make_grid(120.0, 1024)[0]
for j, snap in enumerate(grey_snapshots):
    ax[1].plot(xg, snap + 0.0 * j, lw=1, label=f"$t={10 * j}$")
ax[1].axhline(v**2, color="k", ls=":", lw=0.8)
ax[1].set_xlim(-45, 45)
ax[1].set_xlabel(r"$x$ (units of $\hbar/mc$)")
ax[1].set_ylabel(r"$n/n_0$")
ax[1].set_title(r"(b) grey solitons, $v=\pm c/2$: depth $n_0v^2/c^2$")
ax[1].legend(fontsize=7, loc="lower left")
ax[2].plot(x, n_peak / np.cosh((x - vb * T_b) / wb) ** 2, "k-", label="exact sech$^2$")
ax[2].plot(x, nb, "C3--", label=f"GP at $t={T_b:.0f}$")
ax[2].plot(x, np.abs(psi_b) ** 2, "C0:", label="$t=0$")
ax[2].set_xlabel("$x$")
ax[2].set_ylabel("density")
ax[2].set_title(r"(c) bright soliton, $g<0$, moving at $v=0.8$")
ax[2].legend(fontsize=8)
fig.tight_layout()
fig.savefig(FIG / "gp_solitons.png", dpi=150, bbox_inches="tight")
print("\nall checks passed; figures saved to figures/bcs_gap.png and figures/gp_solitons.png")
