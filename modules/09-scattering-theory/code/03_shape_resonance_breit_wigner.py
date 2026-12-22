"""
Module 09, script 3: a shape resonance seen four ways.

What it computes
----------------
An s-wave particle in the potential

    V(r) = V0 (r/L)^2 exp(-r/L),      V0 = 7.5 hbar^2 / (m L^2),

a well at the origin behind a barrier of height 4.06 hbar^2/(m L^2) at r = 2L.
Units: hbar = m = L = 1, so E = k^2/2, energies are in hbar^2/(m L^2) and
times in m L^2 / hbar.  This potential is a standard benchmark for resonance
calculations; its lowest s-wave resonance is at E = 3.42639 - 0.012774 i.

The same resonance is extracted in four independent ways:

1. as a pole of the S-matrix: the complex k at which the regular solution of
   the radial equation (README 5.2) is purely outgoing, i.e. a zero of the
   Jost function (README 8.2);
2. from the phase shift on the real axis: a Breit-Wigner fit (README 7.1);
3. from the Wigner time delay 2 hbar d(delta)/dE, whose peak is 4 hbar/Gamma
   (README 7.5), and from the probability inside the barrier, which is a
   Lorentzian of full width Gamma;
4. in the time domain: a state released inside the barrier decays as
   exp(-Gamma t / hbar) (README 7.4).  This is the leaky mode.

Self-checks (asserted)
----------------------
- pole position vs the benchmark value;
- Breit-Wigner E_r and Gamma vs the pole;
- peak time delay vs 4/Gamma plus background;
- width of the interior probability vs Gamma;
- decay rate of the survival probability vs Gamma;
- the phase rises by pi across the resonance and sin^2(delta) reaches 1.

Expect: every check prints PASS; one figure is written to ../figures.
Run time: about 6 seconds.
"""

# %%
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.linalg import eigh_tridiagonal, solve_banded
from scipy.optimize import curve_fit

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)

V0 = 7.5                                              # potential strength [hbar^2/(m L^2)]
E_BENCH = 3.42639 - 0.012774j                         # benchmark pole [hbar^2/(m L^2)]


def V(r):
    """Potential energy [hbar^2/(m L^2)] at radius r [L]."""
    return V0 * r**2 * np.exp(-r)


def report(name, value, target, tol):
    """Assert |value - target| <= tol and print the comparison."""
    err = float(np.max(np.abs(np.asarray(value) - np.asarray(target))))
    assert err <= tol, f"{name}: error {err} exceeds {tol}"
    print(f"  {name:<58s} max err = {err:9.2e}  (tol {tol:.0e})  PASS")


# %% [markdown]
# ## Numerov integration of u'' + [k^2 - 2V(r)] u = 0 for real or complex k


# %%
def integrate(k, r_max=30.0, n=12000, keep=False):
    """Regular solution u(r) with u ~ r at the origin, for an array of (complex) k.

    Returns (r, u) with u of shape (n+1, len(k)) if keep, else the last two
    columns needed for matching: (r_a, r_b, u_a, u_b).
    """
    k = np.atleast_1d(k)
    h = r_max / n                                     # step [L]
    r = h * np.arange(n + 1)                          # grid [L]
    w = k[None, :] ** 2 - 2.0 * V(r)[:, None]         # local k^2 [1/L^2]
    f = 1.0 + h**2 * w / 12.0
    u = np.zeros((n + 1, k.size), dtype=complex) if keep else None
    u_prev = np.zeros(k.size, dtype=complex)
    u_curr = h * (1.0 - (k**2) * h**2 / 6.0) + 0j     # series: u = r - k^2 r^3/6 (V ~ r^2 enters at r^5)
    if keep:
        u[1] = u_curr
    u_a = None
    for j in range(1, n):
        u_next = ((12.0 - 10.0 * f[j]) * u_curr - f[j - 1] * u_prev) / f[j + 1]
        u_prev, u_curr = u_curr, u_next
        if keep:
            u[j + 1] = u_curr
        if j + 1 == n - 40:
            u_a = u_curr.copy()
    if keep:
        return r, u
    return r[n - 40], r[n], u_a, u_curr


def incoming_coefficient(k):
    """Coefficient b of exp(-ikr) in u = a exp(ikr) + b exp(-ikr) at large r.

    b is proportional to the Jost function; b = 0 is the outgoing-wave
    condition that defines bound states (Im k > 0) and resonances (Im k < 0).
    """
    r_a, r_b, u_a, u_b = integrate(k)
    k = np.atleast_1d(k)
    # solve the 2x2 system at the two matching radii
    det = np.exp(1j * k * (r_a - r_b)) - np.exp(-1j * k * (r_a - r_b))
    return (u_b * np.exp(1j * k * r_a) - u_a * np.exp(1j * k * r_b)) / det


def phase_shift(E):
    """delta_0(E), continuous in E; the first (smallest) energy is taken in (-pi/2, pi/2]."""
    k = np.sqrt(2.0 * np.asarray(E, dtype=float))
    r_a, r_b, u_a, u_b = integrate(k)
    G = (u_b / u_a).real
    d = np.arctan((G * np.sin(k * r_a) - np.sin(k * r_b)) / (np.cos(k * r_b) - G * np.cos(k * r_a)))
    return 0.5 * np.unwrap(2.0 * d)


# %% [markdown]
# ## 1. The pole: outgoing-wave condition at complex k

# %%
print("1. S-matrix pole from the outgoing-wave condition")
k_p = np.sqrt(2.0 * 3.4) - 0.003j                     # starting guess [1/L]
for it in range(12):                                  # Newton iteration with a numerical derivative
    dk = 1e-5
    b0, b1 = incoming_coefficient(np.array([k_p, k_p + dk]))
    step = b0 / ((b1 - b0) / dk)
    k_p = k_p - step
    if abs(step) < 1e-12:
        break
E_p = k_p**2 / 2.0
E_r_pole, Gamma_pole = E_p.real, -2.0 * E_p.imag
print(f"  pole at k = {k_p.real:.6f} {k_p.imag:+.6f} i   ->   E = {E_p.real:.6f} {E_p.imag:+.6f} i")
print(f"  E_r = {E_r_pole:.5f}, Gamma = {Gamma_pole:.6f}, Q = E_r/Gamma = {E_r_pole / Gamma_pole:.0f}, "
      f"lifetime hbar/Gamma = {1.0 / Gamma_pole:.2f}")
report("Re E(pole) vs benchmark 3.42639", E_p.real, E_BENCH.real, 2e-5)
report("Im E(pole) vs benchmark -0.012774", E_p.imag, E_BENCH.imag, 2e-6)

# %% [markdown]
# ## 2. Breit-Wigner fit to the phase shift on the real axis

# %%
print("2. Breit-Wigner fit to delta_0(E)")
# start close to E = 0, where delta_0 -> -k a -> 0, so that the continuous phase is absolute
E_wide = np.concatenate([np.geomspace(1e-4, 0.05, 80), np.linspace(0.05, 7.0, 1400)[1:]])
d_wide = phase_shift(E_wide)                          # [rad]
a_scatt = -d_wide[0] / np.sqrt(2.0 * E_wide[0])       # scattering length [L]
print(f"  delta_0 at E = 1e-4: {d_wide[0]:+.4f} rad, i.e. scattering length a = {a_scatt:.2f} L (repulsive)")
print(f"  delta_0 just below the resonance: {np.interp(E_r_pole - 5 * Gamma_pole, E_wide, d_wide) / np.pi:+.3f} pi; "
      f"at E = 7: {d_wide[-1] / np.pi:+.3f} pi")
assert -0.3 < d_wide[0] < 0.0
E_fit = np.linspace(E_r_pole - 12 * Gamma_pole, E_r_pole + 12 * Gamma_pole, 961)
d_fit = phase_shift(E_fit)


def bw_phase(E, E_r, Gamma, bg0, bg1):
    """delta = background + arctan[(Gamma/2)/(E_r - E)], continuous through E_r."""
    return bg0 + bg1 * (E - E_r) + np.arctan2(Gamma / 2.0, E_r - E)


popt, _ = curve_fit(bw_phase, E_fit, d_fit - d_fit[0], p0=[3.43, 0.03, 0.0, 0.0])
E_r_fit, Gamma_fit, bg0_fit, bg1_fit = popt
print(f"  fit: E_r = {E_r_fit:.5f}, Gamma = {Gamma_fit:.6f}, background slope = {bg1_fit:+.4f} rad per unit E")
report("(E_r(fit) - E_r(pole)) / Gamma", (E_r_fit - E_r_pole) / Gamma_pole, 0.0, 2e-2)
report("Gamma (fit) / Gamma (pole)", Gamma_fit / Gamma_pole, 1.0, 1e-2)
rise = d_fit[-1] - d_fit[0] - bg1_fit * (E_fit[-1] - E_fit[0])
report("rise of delta across +-12 Gamma, background removed, vs pi", rise / np.pi, 1.0, 0.06)
report("max of sin^2(delta_0) near the resonance vs 1 (unitarity limit)", np.max(np.sin(d_fit) ** 2), 1.0, 1e-4)

# %% [markdown]
# ## 3. Time delay and the probability inside the barrier

# %%
print("3. Time delay and interior probability")
delay = 2.0 * np.gradient(d_fit, E_fit)               # Wigner delay [m L^2/hbar]
delay_peak_pred = 4.0 / Gamma_pole + 2.0 * bg1_fit
print(f"  peak delay = {delay.max():.2f}; 4/Gamma + background = {delay_peak_pred:.2f}; "
      f"free transit time across the barrier region 2 r_top / v = {4.0 / k_p.real:.2f}")
report("peak time delay / (4 hbar/Gamma + background)", delay.max() / delay_peak_pred, 1.0, 1e-2)

# probability inside r < r_top = 2 for unit-amplitude asymptotic normalisation
k_in = np.sqrt(2.0 * E_fit)
r_grid, u_all = integrate(k_in, keep=True)
n_far = len(r_grid) - 1
# amplitude C of u -> C sin(kr + delta): C^2 = u^2 + (u'/k)^2 at large r
du = (u_all[n_far] - u_all[n_far - 2]) / (r_grid[n_far] - r_grid[n_far - 2])
C2 = (u_all[n_far - 1] ** 2 + (du / k_in) ** 2).real
inside = r_grid <= 2.0
P_in = np.trapezoid((u_all[inside].real) ** 2, r_grid[inside], axis=0) / C2
i_pk = int(np.argmax(P_in))
half_max = 0.5 * P_in[i_pk]
E_lo = np.interp(half_max, P_in[: i_pk + 1], E_fit[: i_pk + 1])           # rising side
E_hi = np.interp(half_max, P_in[i_pk:][::-1], E_fit[i_pk:][::-1])         # falling side
fwhm = E_hi - E_lo                                    # full width at half maximum
P_free = 1.0 - np.sin(4.0 * k_p.real) / (4.0 * k_p.real)   # int_0^2 sin^2(kr) dr for a free wave [L]
print(f"  interior probability / free-wave value: {P_in.max() / P_free:.0f} at the peak, "
      f"1/{P_free / P_in[0]:.0f} at 12 Gamma below; FWHM = {fwhm:.5f}")
assert P_in.max() > 50.0 * P_free and P_in[0] < 0.2 * P_free
report("FWHM of interior probability / Gamma", fwhm / Gamma_pole, 1.0, 2e-2)

# %% [markdown]
# ## 4. Time domain: decay of a state released inside the barrier
#
# Initial state: the lowest eigenstate of the potential with the barrier made
# infinitely thick (V held at its maximum for r > 2).  Evolution by
# Crank-Nicolson in a box large enough that nothing returns from the wall.

# %%
print("4. Decay in the time domain (Crank-Nicolson)")
R_box, N = 260.0, 13000                               # box radius [L], interior grid points
h = R_box / (N + 1)                                   # step [L]
r = h * np.arange(1, N + 1)                           # grid [L]
V_trap = np.where(r < 2.0, V(r), V(2.0))              # barrier made infinitely thick
n_trap = int(40.0 / h)
E0, vec = eigh_tridiagonal(1.0 / h**2 + V_trap[:n_trap], -0.5 / h**2 * np.ones(n_trap - 1),
                           select="i", select_range=(0, 0))
psi0 = np.zeros(N, dtype=complex)
psi0[:n_trap] = vec[:, 0] / np.sqrt(np.sum(vec[:, 0] ** 2) * h)
print(f"  trapped-state energy {E0[0]:.4f} (resonance at {E_r_pole:.4f}; barrier top {V(2.0):.4f})")

dt = 0.02                                             # time step [m L^2/hbar]
n_steps = 6000                                        # total time 120 = about 3 lifetimes
diag = 1.0 / h**2 + V(r)                              # Hamiltonian diagonal
off = -0.5 / h**2                                     # Hamiltonian off-diagonal
A = np.zeros((3, N), dtype=complex)                   # (1 + i H dt/2) in banded form
A[0, 1:] = 0.5j * dt * off
A[1, :] = 1.0 + 0.5j * dt * diag
A[2, :-1] = 0.5j * dt * off
psi = psi0.copy()
times = dt * np.arange(n_steps + 1)
survival = np.empty(n_steps + 1)
survival[0] = 1.0
for step in range(1, n_steps + 1):
    rhs = (1.0 - 0.5j * dt * diag) * psi
    rhs[1:] -= 0.5j * dt * off * psi[:-1]
    rhs[:-1] -= 0.5j * dt * off * psi[1:]
    psi = solve_banded((1, 1), A, rhs)
    survival[step] = abs(np.sum(psi0.conj() * psi) * h) ** 2
window = (times > 25.0) & (times < 110.0)
slope, intercept = np.polyfit(times[window], np.log(survival[window]), 1)
print(f"  survival probability decays at rate {-slope:.5f}; Gamma/hbar from the pole = {Gamma_pole:.5f}")
print(f"  norm remaining in the box: {np.sum(np.abs(psi) ** 2) * h:.6f}")
report("decay rate / Gamma", -slope / Gamma_pole, 1.0, 3e-2)

# %% [markdown]
# ## Figure

# %%
fig, axes = plt.subplots(2, 2, figsize=(11.5, 8.2))

ax = axes[0, 0]
rr = np.linspace(0.0, 14.0, 500)
ax.plot(rr, V(rr), "k", label="$V(r)$")
i_res = np.argmin(np.abs(E_fit - E_r_pole))
i_off = 0
for idx, col, lab in ((i_res, "C3", "on resonance"), (i_off, "C0", "12 $\\Gamma$ below")):
    scale = 1.0 if idx == i_off else 0.08
    ax.plot(r_grid, E_fit[idx] + scale * u_all[:, idx].real / np.sqrt(C2[idx]), col, lw=1,
            label=f"$u(r)$ {lab}" + ("" if idx == i_off else " ($\\times 0.08$)"))
ax.axhline(E_r_pole, color="gray", ls=":", lw=0.8)
ax.set_xlim(0, 14)
ax.set_ylim(-0.2, 5.6)
ax.set_xlabel("$r/L$")
ax.set_ylabel("energy ($\\hbar^2/mL^2$)")
ax.set_title("Potential and scattering states")
ax.legend(fontsize=8, loc="upper right")

ax = axes[0, 1]
ax.plot(E_wide, d_wide / np.pi, "C0")
ax.axvline(E_r_pole, color="gray", ls=":", lw=0.8)
ax.set_xlabel("$E$ ($\\hbar^2/mL^2$)")
ax.set_ylabel("$\\delta_0/\\pi$")
ax.set_title("Phase shift: a jump of $\\pi$ on a smooth background")
ins = ax.inset_axes([0.5, 0.5, 0.44, 0.4])
ins.plot((E_fit - E_r_pole) / Gamma_pole, (d_fit - d_fit[0]) / np.pi, "C0", lw=2)
ins.plot((E_fit - E_r_pole) / Gamma_pole, bw_phase(E_fit, *popt) / np.pi, "k--", lw=1)
ins.set_xlim(-6, 6)
ins.set_xlabel("$(E-E_r)/\\Gamma$", fontsize=8)
ins.set_title("Breit-Wigner fit (dashed)", fontsize=8)
ins.tick_params(labelsize=7)

ax = axes[1, 0]
x = (E_fit - E_r_pole) / Gamma_pole
ax.plot(x, delay * Gamma_pole / 4.0, "C0", label="time delay $\\times\\,\\Gamma/4\\hbar$")
ax.plot(x, P_in / P_in.max(), "C1--", label="interior probability (normalised)")
ax.plot(x, np.sin(d_fit) ** 2, "C2:", label="$\\sin^2\\delta_0$")
ax.plot(x, 0.25 / (x**2 + 0.25), "k", lw=0.6, label="Lorentzian, FWHM $\\Gamma$")
ax.set_xlim(-6, 6)
ax.set_xlabel("$(E-E_r)/\\Gamma$")
ax.set_ylabel("normalised to peak value 1")
ax.set_title("Two Lorentzians of width $\\Gamma$ and a Fano profile")
ax.legend(fontsize=8)

ax = axes[1, 1]
ax.semilogy(times, survival, "C0", label="$|\\langle\\psi_0|\\psi(t)\\rangle|^2$")
ax.semilogy(times, np.exp(intercept - Gamma_pole * times), "k--", lw=1,
            label="$\\propto e^{-\\Gamma t/\\hbar}$, $\\Gamma$ from the pole")
ax.set_xlabel("$t$ ($mL^2/\\hbar$)")
ax.set_ylabel("survival probability")
ax.set_title("Decay of the quasi-bound state (leaky mode)")
ax.legend(fontsize=8)
fig.tight_layout()
fig.savefig(FIG / "shape_resonance.png", dpi=150, bbox_inches="tight")
plt.close(fig)

print("All checks passed. Figure: shape_resonance.png")
