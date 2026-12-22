# %% [markdown]
# # Module 14, script 03: decoherence of a Schrödinger-cat state of a cavity field
#
# The damped harmonic oscillator, with the parameters of the Paris cavity-QED
# experiment of Deléglise et al. (Nature 455, 510, 2008): the interference fringes
# of the Wigner function die long before the field loses its energy.

# %%
"""Decay of the Wigner-function negativity of a cat state in a lossy cavity.

What it computes
----------------
The Lindblad equation of a damped oscillator (README eq. 3.13),
    d rho/dt = kappa (nb + 1) D[a] rho + kappa nb D[a^dag] rho,
in the frame rotating at the cavity frequency, for the states
    |cat+-> = (|alpha> +- |-alpha>) / N+-.
Parameters from the experiment: cavity damping time T_c = 1/kappa = 0.13 s,
cavity frequency 51.1 GHz, temperature 0.8 K (nb = 0.05), cat "size"
D^2 = |2 alpha|^2 = 11.8 photons.

Checks
------
1. At zero temperature the state stays of the form (README eq. 3.15)
       rho(t) = [ |a_t><a_t| + |-a_t><-a_t| +- f(t)(|a_t><-a_t| + h.c.) ] / N^2,
       a_t = alpha exp(-kappa t/2),   f(t) = exp[-2 |alpha|^2 (1 - exp(-kappa t))],
   so the numerical density matrix must agree with this to solver precision.
2. The photon-number parity of the even cat, which is pi/2 times its Wigner function
   at the origin, must equal [exp(-2|a_t|^2) + f(t)] / [1 + exp(-2|alpha|^2)].
3. With a thermal bath, the fringe amplitude at the centre of phase space, measured
   as the parity difference of the even and odd cats, must follow (README eq. 3.16)
       F(t)/F(0) = exp[-(2 nb + 1) 2|alpha|^2 u / (1 + 2 nb u)] / (1 + 2 nb u),
       u = 1 - exp(-kappa t),
   whose initial decay time is T_D = 2 T_c / [D^2 (1 + 2 nb) + 4 nb]: 22.0 ms at
   nb = 0 and 19.8 ms at nb = 0.049. The paper quotes 22 ms and 19.5 ms from the
   same formula, and measures 17 +- 3 ms.
4. The energy decays on the much longer time T_c: <n>(t) = <n>(0) e^{-kappa t} + nb (1 - e^{-kappa t}).
5. The negative volume of the Wigner function, integral of (|W| - W)/2, decays on
   the timescale T_D, not T_c, and vanishes identically after
   t = T_c ln[(2 + 2 nb)/(1 + 2 nb)] (T_c ln 2 at zero temperature: half the energy lost).

What to expect
--------------
All assertions pass. The figure figures/cat_decoherence.png shows four Wigner
snapshots of the odd cat and the decay curves.
"""
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import qutip as qt
from scipy import constants as C

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)

# %% [markdown]
# ## Parameters of the experiment

# %%
T_c = 0.13  # cavity energy damping time, s
kappa = 1.0 / T_c  # energy decay rate, 1/s
f_c = 51.1e9  # cavity frequency, Hz
T_cav = 0.8  # cavity temperature, K
nb = 1.0 / np.expm1(C.h * f_c / (C.k * T_cav))  # mean number of thermal photons (dimensionless)
D2 = 11.8  # squared distance between the two coherent components, in photons
alpha = np.sqrt(D2) / 2  # amplitude of each component (dimensionless), |alpha|^2 = 2.95 photons
N = 40  # Fock-space truncation; the population above n = 40 is below 1e-20 for these states

Q_factor = 2 * np.pi * f_c * T_c  # cavity quality factor
print(f"cavity: T_c = {T_c*1e3:.0f} ms, Q = {Q_factor:.2e}, thermal photons nb = {nb:.4f}")
print(f"cat: alpha = {alpha:.4f}, |alpha|^2 = {alpha**2:.3f}, D^2 = {D2}")
assert abs(nb - 0.05) < 0.002  # the value quoted in the paper

a = qt.destroy(N)
parity = (1j * np.pi * a.dag() * a).expm()  # photon-number parity operator (-1)^n
num = a.dag() * a


def cat(alpha, sign):
    """Even (sign=+1) or odd (sign=-1) cat state."""
    return (qt.coherent(N, alpha) + sign * qt.coherent(N, -alpha)).unit()


def c_ops(nb):
    """Collapse operators of the damped oscillator in a bath with nb thermal photons (units s^-1/2)."""
    ops = [np.sqrt(kappa * (nb + 1)) * a]
    if nb > 0:
        ops.append(np.sqrt(kappa * nb) * a.dag())
    return ops


H0 = 0 * num  # rotating frame: no Hamiltonian
tlist = np.linspace(0.0, 0.10, 201)  # s
opts = {"atol": 1e-12, "rtol": 1e-10, "nsteps": 20000, "store_states": True}

# %% [markdown]
# ## 1 and 2. Zero temperature: the exact solution

# %%
res0_even = qt.mesolve(H0, cat(alpha, +1), tlist, c_ops(0.0), e_ops=[parity, num], options=opts)
res0_odd = qt.mesolve(H0, cat(alpha, -1), tlist, c_ops(0.0), e_ops=[parity, num], options=opts)


def rho_exact_T0(t, sign):
    """README eq. (3.15): the damped cat at zero temperature."""
    a_t = alpha * np.exp(-kappa * t / 2)
    f = np.exp(-2 * alpha**2 * (1 - np.exp(-kappa * t)))
    kp, km = qt.coherent(N, a_t), qt.coherent(N, -a_t)
    norm2 = 2 * (1 + sign * np.exp(-2 * alpha**2))
    return (kp * kp.dag() + km * km.dag() + sign * f * (kp * km.dag() + km * kp.dag())) / norm2


max_err = 0.0
for idx in [0, 20, 40, 100, 200]:
    for res, sign in [(res0_even, +1), (res0_odd, -1)]:
        diff = (res.states[idx] - rho_exact_T0(tlist[idx], sign)).full()
        max_err = max(max_err, np.abs(diff).max())
assert max_err < 1e-7
u = 1 - np.exp(-kappa * tlist)
f_T0 = np.exp(-2 * alpha**2 * u)
parity_even_exact = (np.exp(-2 * alpha**2 * np.exp(-kappa * tlist)) + f_T0) / (1 + np.exp(-2 * alpha**2))
assert np.allclose(res0_even.expect[0], parity_even_exact, atol=1e-7)
print(f"1. T = 0: max element-wise error of rho(t) against eq. (3.15): {max_err:.1e}")
print(f"2. parity of the even cat against the closed form: max error {np.abs(res0_even.expect[0]-parity_even_exact).max():.1e}")

# %% [markdown]
# ## 3. Thermal bath: fringe amplitude and the decoherence time


# %%
def fringe_exact(t, nb):
    """README eq. (3.16): normalised fringe amplitude at the centre of phase space."""
    u = 1 - np.exp(-kappa * t)
    return np.exp(-(2 * nb + 1) * 2 * alpha**2 * u / (1 + 2 * nb * u)) / (1 + 2 * nb * u)


def T_D_formula(nb):
    """Initial decay time of the fringes, s."""
    return 2 * T_c / (D2 * (1 + 2 * nb) + 4 * nb)


res_even = qt.mesolve(H0, cat(alpha, +1), tlist, c_ops(nb), e_ops=[parity, num], options=opts)
res_odd = qt.mesolve(H0, cat(alpha, -1), tlist, c_ops(nb), e_ops=[parity, num], options=opts)


def fringe_numeric(r_even, r_odd):
    """Coefficient of the interference term in the parity, from the even and odd cats.

    rho_+- = (M +- C)/N_+-^2 with M the mixture part and C the coherence part, so
    Tr(C Pi) = [N_+^2 P_+ - N_-^2 P_-]/2.
    """
    Np2, Nm2 = 2 * (1 + np.exp(-2 * alpha**2)), 2 * (1 - np.exp(-2 * alpha**2))
    F = 0.5 * (Np2 * r_even.expect[0] - Nm2 * r_odd.expect[0])
    return F / F[0]


F_th = fringe_numeric(res_even, res_odd)
F_0 = fringe_numeric(res0_even, res0_odd)
assert np.allclose(F_0, fringe_exact(tlist, 0.0), atol=1e-7)
assert np.allclose(F_th, fringe_exact(tlist, nb), atol=1e-6)

# initial logarithmic slope from the first few points
slope_th = -np.polyfit(tlist[:4], np.log(F_th[:4]), 1)[0]
slope_0 = -np.polyfit(tlist[:4], np.log(F_0[:4]), 1)[0]
TD_0, TD_th = T_D_formula(0.0), T_D_formula(nb)
assert np.isclose(1 / slope_0, TD_0, rtol=0.02) and np.isclose(1 / slope_th, TD_th, rtol=0.02)
assert abs(TD_0 * 1e3 - 22.0) < 0.1 and abs(TD_th * 1e3 - 19.5) < 0.4  # 19.5 ms is the paper's rounded value
print("3. Fringe amplitude against eq. (3.16): max error", f"{np.abs(F_th - fringe_exact(tlist, nb)).max():.1e}")
print(f"   decoherence time T_D: nb=0: formula {TD_0*1e3:.1f} ms, numerical slope {1e3/slope_0:.1f} ms")
print(f"                         nb={nb:.3f}: formula {TD_th*1e3:.1f} ms, numerical slope {1e3/slope_th:.1f} ms   (measured 17 +- 3 ms)")
print(f"   ratio T_c / T_D = {T_c/TD_th:.1f}")

# %% [markdown]
# ## 4. Energy decays on the slow timescale

# %%
n0 = qt.expect(num, cat(alpha, -1))
n_exact = n0 * np.exp(-kappa * tlist) + nb * (1 - np.exp(-kappa * tlist))
assert np.allclose(res_odd.expect[1], n_exact, atol=1e-6)
print(f"4. <n>(t) = <n>(0) e^(-kappa t) + nb (1 - e^(-kappa t)) checked; <n>(0) = {n0:.3f}, <n>(50 ms) = {res_odd.expect[1][100]:.3f}")

# %% [markdown]
# ## 5. Wigner functions and negative volume
#
# qutip.wigner with g = 2 uses coordinates (Re beta, Im beta) and normalises
# W so that its integral over d^2 beta is 1 and W(0) = (2/pi) <parity>.

# %%
xv = np.linspace(-4.0, 4.0, 161)  # Re(beta) and Im(beta) grid (dimensionless)
dA = (xv[1] - xv[0]) ** 2  # area element d^2 beta


def wigner_fn(rho):
    return qt.wigner(rho, xv, xv, g=2)


neg_idx = np.arange(0, 201, 4)  # every 2 ms
neg_vol = np.empty(len(neg_idx))
for j, idx in enumerate(neg_idx):
    W = wigner_fn(res_odd.states[idx])
    if j == 0:
        assert np.isclose(W.sum() * dA, 1.0, atol=1e-3)  # normalisation
        assert np.isclose(W[80, 80], -2 / np.pi, atol=1e-6)  # odd cat: parity -1 at the origin
    neg_vol[j] = 0.5 * (np.abs(W) - W).sum() * dA
t_neg = tlist[neg_idx]
# the negativity is gone (below 10 % of its initial value) well before one damping time
t_10 = t_neg[np.argmax(neg_vol < 0.1 * neg_vol[0])]
assert t_10 < 0.5 * T_c
assert np.all(np.diff(neg_vol) < 1e-9)  # monotonic decay
print(f"5. negative volume: {neg_vol[0]:.4f} at t=0, falls below 10 % at t = {t_10*1e3:.0f} ms = {t_10/T_c:.2f} T_c")

# Loss plus thermal noise convolves the (rescaled) Wigner function with a Gaussian. Once
# (2 nb + 1)(1 - e^{-kappa t}) >= e^{-kappa t} the Gaussian is at least as wide as the vacuum,
# the result is a (smoothed) Husimi Q function, and no negativity can survive for any state:
t_pos = T_c * np.log((2 + 2 * nb) / (1 + 2 * nb))  # s; equals T_c ln 2 = 90 ms at nb = 0
i_before = np.searchsorted(tlist, t_pos - 0.006)
i_after = np.searchsorted(tlist, t_pos + 0.002)
W_before, W_after = wigner_fn(res_odd.states[i_before]), wigner_fn(res_odd.states[i_after])
assert W_before.min() < -1e-5 and W_after.min() > -1e-7
t_pos0 = T_c * np.log(2.0)
W0_before = wigner_fn(res0_odd.states[np.searchsorted(tlist, t_pos0 - 0.006)])
W0_after = wigner_fn(res0_odd.states[np.searchsorted(tlist, t_pos0 + 0.002)])
assert W0_before.min() < -1e-5 and W0_after.min() > -1e-7
print(f"   W >= 0 everywhere after t = T_c ln[(2+2nb)/(1+2nb)] = {t_pos*1e3:.1f} ms ({t_pos0*1e3:.1f} ms at nb = 0): checked")

# %% [markdown]
# ## Figure

# %%
fig = plt.figure(figsize=(13, 6.5))
snap_t = [0.0, 0.010, 0.020, 0.050]  # s
for k, ts in enumerate(snap_t):
    idx = int(round(ts / (tlist[1] - tlist[0])))
    W = wigner_fn(res_odd.states[idx])
    ax = fig.add_subplot(2, 4, k + 1)
    im = ax.pcolormesh(xv, xv, W, cmap="RdBu_r", vmin=-2 / np.pi, vmax=2 / np.pi, shading="auto")
    ax.set_aspect("equal")
    ax.set_title(f"$t$ = {ts*1e3:.0f} ms")
    ax.set_xlabel(r"Re $\beta$")
    if k == 0:
        ax.set_ylabel(r"Im $\beta$")
cax = fig.add_axes([0.92, 0.56, 0.012, 0.32])
fig.colorbar(im, cax=cax, label=r"$W(\beta)$")

ax = fig.add_subplot(2, 2, 3)
ax.plot(tlist * 1e3, F_th, "C3", label=r"fringe amplitude, $n_b=0.05$ (mesolve)")
ax.plot(tlist[::10] * 1e3, fringe_exact(tlist[::10], nb), "ko", ms=3, label="eq. (3.16)")
ax.plot(tlist * 1e3, F_0, "C0--", label=r"fringe amplitude, $n_b=0$")
ax.plot(tlist * 1e3, res_odd.expect[1] / n0, "C2", label=r"energy $\langle n\rangle/\langle n\rangle_0$")
ax.axvline(TD_th * 1e3, color="gray", ls=":", lw=0.8)
ax.text(TD_th * 1e3 + 1, 0.9, rf"$T_D={TD_th*1e3:.1f}$ ms", fontsize=8)
ax.set_xlabel("time (ms)")
ax.set_ylabel("fraction of initial value")
ax.set_title(r"Coherence dies $D^2/2\approx 6$ times faster than the energy")
ax.legend(fontsize=8)

ax = fig.add_subplot(2, 2, 4)
ax.semilogy(t_neg * 1e3, neg_vol, "C4", label=r"negative volume $\int\frac{1}{2}(\vert W\vert-W)\,d^2\beta$")
ax.semilogy(tlist * 1e3, neg_vol[0] * F_th, "k:", label="initial value x fringe amplitude")
ax.axvline(t_pos * 1e3, color="gray", ls=":", lw=0.8)
ax.text(t_pos * 1e3 - 1, 0.3, r"$W\geq0$ from here", fontsize=8, ha="right")
ax.set_ylim(1e-4, 1)
ax.set_xlabel("time (ms)")
ax.set_ylabel("negative volume (dimensionless)")
ax.set_title("Wigner negativity of the odd cat")
ax.legend(fontsize=8)

fig.subplots_adjust(hspace=0.38, wspace=0.3)
fig.savefig(FIG / "cat_decoherence.png", dpi=150, bbox_inches="tight")
print("figure saved:", FIG / "cat_decoherence.png")
