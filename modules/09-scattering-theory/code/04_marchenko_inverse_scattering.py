"""
Module 09, script 4: exact inverse scattering on the line (Marchenko), Born
inversion, and single-sided focusing.

What it computes
----------------
The reduced Schroedinger equation on the line, psi'' + [k^2 - U(x)] psi = 0,
is the fixed-frequency form of the wave equation w_tt - w_xx + U(x) w = 0
(unit wave speed, omega = k).  A wave exp(-ikx) arriving from x = +infinity is
reflected with amplitude R(k) (README 12.2).  Its Fourier transform

    F(X) = (1/2 pi) int R(k) exp(ikX) dk                       (README 12.3)

is the reflection impulse response as a function of X = x - t.  The Marchenko
equation

    K(x,y) + F(x+y) + int_x^inf K(x,z) F(z+y) dz = 0,  y > x   (README 12.6)

is solved for K, and the potential follows from U(x) = -2 dK(x,x)/dx (12.5).
The first Born (single-scattering) inversion is U_B(x) = 4 F'(2x) (12.7).

Self-checks (asserted)
----------------------
1. Forward solver: |T|^2 of U0 sech^2(x) against the closed form, and
   |R|^2 + |T|^2 = 1.
2. Marchenko solver on analytic data with a bound state: the reflectionless
   kernel F = 2 exp(-X) returns U = -2 sech^2(x) (the one-soliton potential).
3. Marchenko solver on the delta-barrier response F = -(g/2) exp(gX/2) for
   X < 0: K(x,y) = g/2 for x < y < -x (worked example 5).
4. Causality: F(X) = 0 for X beyond twice the right edge of the potential.
5. Round trip for two barriers: Marchenko recovers U(x) to better than 1 %.
   Born inversion gets the leading edge of the first barrier, follows each
   barrier with a spurious negative tail (the low-wavenumber failure worked
   out in worked example 5) and loses the second barrier almost entirely.
6. Focusing: sending in a pulse followed by the coda K(x_f, .) makes the
   wavefield at t = 0 a single pulse at x_f and zero elsewhere (README 12.8),
   although x_f lies behind both barriers.  Without the coda it does not.

Expect: every check prints PASS; one figure is written to ../figures.
Run time: about 3 seconds.
"""

# %%
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)


def report(name, value, target, tol):
    """Assert |value - target| <= tol and print the comparison."""
    err = float(np.max(np.abs(np.asarray(value) - np.asarray(target))))
    assert err <= tol, f"{name}: error {err} exceeds {tol}"
    print(f"  {name:<60s} max err = {err:9.2e}  (tol {tol:.1e})  PASS")


# %% [markdown]
# ## Forward problem: reflection from the right by Numerov integration
#
# Lengths in a unit L, wavenumbers in 1/L, U in 1/L^2.


# %%
def scatter_from_right(U, k, x_lim, n, keep_every=0):
    """Scattering state for a wave exp(-ikx) incident from x = +x_lim.

    U         : callable, reduced potential U(x)                    [1/L^2]
    k         : array of wavenumbers (> 0)                          [1/L]
    x_lim     : the potential is negligible for |x| > x_lim         [L]
    n         : number of grid intervals on [-x_lim, x_lim]         [-]
    keep_every: if > 0, also return psi on every keep_every-th point
    Returns R(k), T(k) and optionally (x_kept, psi_kept[x, k]) with
    psi -> exp(-ikx) + R exp(ikx) on the right, T exp(-ikx) on the left.
    """
    k = np.asarray(k, dtype=float)
    h = 2.0 * x_lim / n                               # step [L]
    x = -x_lim + h * np.arange(n + 1)                 # grid [L]
    Ux = U(x)
    f = 1.0 + h**2 * (k[None, :] ** 2 - Ux[:, None]) / 12.0     # Numerov weights
    u_prev = np.exp(-1j * k * x[0])                   # transmitted wave only, on the left
    u_curr = np.exp(-1j * k * x[1])
    store = []
    if keep_every:
        store.append(u_prev)
    for j in range(1, n):
        u_next = ((12.0 - 10.0 * f[j]) * u_curr - f[j - 1] * u_prev) / f[j + 1]
        if j == n - 20:
            u_a = u_curr                              # u at grid point n-20
        u_prev, u_curr = u_curr, u_next
        if keep_every and (j % keep_every == 0):
            store.append(u_prev)
    xa, xb = x[n - 20], x[n]
    # u = A exp(-ikx) + B exp(ikx) at the two right-hand points
    det = np.exp(-1j * k * (xa - xb)) - np.exp(1j * k * (xa - xb))
    A = (u_a * np.exp(1j * k * xb) - u_curr * np.exp(1j * k * xa)) / det
    B = (u_curr * np.exp(-1j * k * xa) - u_a * np.exp(-1j * k * xb)) / det
    R, T = B / A, 1.0 / A
    if keep_every:
        psi = np.array(store) / A[None, :]
        return R, T, x[: n : keep_every][: psi.shape[0]], psi
    return R, T


def impulse_response(R, k, dk, X, derivative=False):
    """F(X) = (1/2 pi) int R(k) exp(ikX) dk using R(-k) = R(k)^*; midpoint rule in k."""
    phase = np.exp(1j * np.outer(X, k))
    if derivative:
        return (dk / np.pi) * (phase * (1j * k * R)[None, :]).real.sum(axis=1)
    return (dk / np.pi) * (phase * R[None, :]).real.sum(axis=1)


# %% [markdown]
# ## Inverse problem: the Marchenko equation
#
# For each x the unknown is K(x, y) on y = x + j h.  The kernel depends only
# on F(2x + (i + j) h), so one array of F values serves every x.


# %%
def marchenko(F_func, x_values, h, X_max):
    """Solve (12.6) for each x; return K(x, x) and the full K(x, .) of the last x.

    F_func   : callable returning F(X) for an array X
    x_values : positions at which to solve                         [L]
    h        : quadrature step in y                                 [L]
    X_max    : F(X) is negligible for X > X_max                     [L]
    """
    K_diag = np.empty(len(x_values))
    for i, x in enumerate(x_values):
        M = max(int(np.ceil((X_max - 2.0 * x) / h)), 2)
        Fv = F_func(2.0 * x + h * np.arange(2 * M + 1))   # F(2x + n h)
        idx = np.arange(M + 1)
        Fm = Fv[idx[:, None] + idx[None, :]]              # F(y_i + y_j)
        w = np.full(M + 1, h)                             # trapezoid weights [L]
        w[0] = w[-1] = 0.5 * h
        Kx = np.linalg.solve(np.eye(M + 1) + Fm * w[None, :], -Fv[: M + 1])
        K_diag[i] = Kx[0]
    return K_diag, (x + h * np.arange(M + 1), Kx, w)


# %% [markdown]
# ## Check 1: the forward solver against the sech^2 barrier

# %%
print("Check 1: forward solver, U = U0 sech^2(x), U0 = 2")
U0 = 2.0                                              # barrier height [1/L^2]
k1 = np.linspace(0.05, 4.0, 80)
R1, T1 = scatter_from_right(lambda x: U0 / np.cosh(x) ** 2, k1, 22.0, 11000)
T2_exact = np.sinh(np.pi * k1) ** 2 / (np.sinh(np.pi * k1) ** 2 + np.cosh(0.5 * np.pi * np.sqrt(4.0 * U0 - 1.0)) ** 2)
report("|T|^2 vs closed form", np.abs(T1) ** 2, T2_exact, 1e-7)
report("|R|^2 + |T|^2 vs 1", np.abs(R1) ** 2 + np.abs(T1) ** 2, 1.0, 1e-10)

# %% [markdown]
# ## Check 2: a reflectionless potential with one bound state
#
# For U = -2 sech^2(x), R(k) = 0 and the only contribution to F is the bound
# state at kappa = 1 with norming constant c^2 = 2: F(X) = 2 exp(-X).

# %%
print("Check 2: Marchenko with bound-state data F = 2 exp(-X)")
x2 = np.linspace(-3.0, 3.0, 121)                      # [L]
Kd2, _ = marchenko(lambda X: 2.0 * np.exp(-X), x2, 0.02, 20.0)
report("K(x,x) vs -2/(1 + exp(2x))", Kd2, -2.0 / (1.0 + np.exp(2.0 * x2)), 5e-4)
U2 = -2.0 * np.gradient(Kd2, x2)
report("U(x) vs -2 sech^2(x) (interior points)", U2[2:-2], (-2.0 / np.cosh(x2) ** 2)[2:-2], 3e-3)
Rr, Tr = scatter_from_right(lambda x: -2.0 / np.cosh(x) ** 2, np.array([0.3, 1.0, 3.0]), 22.0, 11000)
report("forward solver: |R| of -2 sech^2 vs 0 (reflectionless)", np.abs(Rr), 0.0, 1e-6)

# %% [markdown]
# ## Check 3: the delta barrier (worked example 5)

# %%
print("Check 3: Marchenko with the delta-barrier response, g = 1.5")
g = 1.5                                               # strength of U = g delta(x) [1/L]
h3 = 0.01
x3 = np.array([-2.0025, -1.0025, -0.5025])            # 2x + n h never hits X = 0: the step falls between nodes
F_delta = lambda X: np.where(X < 0.0, -0.5 * g * np.exp(0.5 * g * np.minimum(X, 0.0)), 0.0)
for xv in x3:
    _, (y3, K3, _) = marchenko(F_delta, np.array([xv]), h3, 0.5)
    inside = y3 < -xv - 2 * h3
    report(f"x = {xv}: K(x,y) vs g/2 for x < y < -x", K3[inside], 0.5 * g, 5e-3)

# %% [markdown]
# ## The test medium: two strong barriers, illuminated from the right

# %%
H1, H2 = 1.2, 1.0                                     # barrier heights [1/L^2]


def U_true(x):
    """Two Gaussian barriers [1/L^2]; no bound states because U >= 0."""
    return H1 * np.exp(-((x - 1.5) ** 2) / (2 * 0.35**2)) + H2 * np.exp(-((x + 1.0) ** 2) / (2 * 0.35**2))


X_LIM, N_X = 8.0, 6400                                # half-width of domain [L], grid intervals
K_MAX, N_K = 12.0, 3000                               # band limit [1/L], number of wavenumbers
dk = K_MAX / N_K
k = (np.arange(N_K) + 0.5) * dk                       # midpoint grid in k [1/L]
R, T, x_keep, psi = scatter_from_right(U_true, k, X_LIM, N_X, keep_every=16)
report("two barriers: |R|^2 + |T|^2 vs 1", np.abs(R) ** 2 + np.abs(T) ** 2, 1.0, 1e-9)
print(f"  |R| at k = {k[0]:.3f}: {abs(R[0]):.6f} (-> 1 as k -> 0);  |R| at k = {k[-1]:.1f}: {abs(R[-1]):.1e}")

# %% [markdown]
# ## Check 4: causality of the reflection response

# %%
print("Check 4: causality of F(X)")
h = 0.02                                              # quadrature step for Marchenko [L]
X_grid = np.arange(-12.0, 10.0 + h / 2, h)            # two-way coordinate X = x - t [L]
F_grid = impulse_response(R, k, dk, X_grid)
right_edge = 1.5 + 6 * 0.35                           # potential < 1e-7 beyond this [L]
late = X_grid > 2.0 * right_edge
report("F(X) for X > 2 x_edge vs 0", F_grid[late], 0.0, 1e-5)
print(f"  max |F| = {np.max(np.abs(F_grid)):.3f}")

# %% [markdown]
# ## Check 5: Marchenko inversion against Born inversion

# %%
print("Check 5: reconstruction of the two-barrier potential")
X0 = X_grid[0]


def F_interp(X):
    """F on the precomputed grid (X values fall on grid nodes); zero beyond the grid."""
    idx = np.rint((X - X0) / h).astype(int)
    out = np.zeros_like(X, dtype=float)
    ok = (idx >= 0) & (idx < F_grid.size)
    out[ok] = F_grid[idx[ok]]
    return out


x_rec = np.arange(-5.0, 4.0 + 1e-9, h)                # reconstruction points [L]; 2x lies on the X grid
K_diag, _ = marchenko(F_interp, x_rec, h, 2.0 * right_edge + 0.4)
U_march = -2.0 * np.gradient(K_diag, x_rec)
U_born = 4.0 * impulse_response(R, k, dk, 2.0 * x_rec, derivative=True)
U_ref = U_true(x_rec)
err_m = np.max(np.abs(U_march - U_ref)[3:-3])
err_b = np.max(np.abs(U_born - U_ref))
i_second = np.argmin(np.abs(x_rec + 1.0))
behind = (x_rec > -4.5) & (x_rec < -2.5)             # behind both barriers, where U = 0
print(f"  max error: Marchenko {err_m:.4f}, Born {err_b:.3f}  (peak of U = {H1})")
print(f"  first barrier  (true height {H1:.2f}): Marchenko {U_march[np.argmin(np.abs(x_rec - 1.5))]:.3f}, "
      f"Born {U_born[np.argmin(np.abs(x_rec - 1.5))]:.3f}")
print(f"  second barrier (true height {H2:.2f}): Marchenko {U_march[i_second]:.3f}, Born {U_born[i_second]:.3f}")
print(f"  spurious structure behind both barriers (true U = 0): Born {np.max(np.abs(U_born[behind])):.3f}, "
      f"Marchenko {np.max(np.abs(U_march[behind])):.4f}")
report("Marchenko: max |U_rec - U| / max U", err_m / H1, 0.0, 1.5e-2)
assert err_b > 20 * err_m and np.max(np.abs(U_born[behind])) > 0.1
assert np.max(np.abs(U_march[behind])) < 0.01 and abs(U_born[i_second] - H2) > 0.5 * H2
print("  Born error exceeds Marchenko error by > 20x; second barrier lost by Born     PASS")

# %% [markdown]
# ## Check 6: single-sided focusing
#
# Incident wave from the right, in the frequency domain A(k) exp(-ikx) with
# A(k) = f_+(x_f, k) = exp(ik x_f) + int K(x_f, y) exp(iky) dy: a pulse timed
# to reach x_f at t = 0, followed by the coda K(x_f, x + t).  The spectrum is
# tapered by a Gaussian so that the "delta function" is a Gaussian pulse.

# %%
print("Check 6: focusing at x_f behind both barriers")
x_f = -2.5                                            # focal point [L]
_, (y_f, K_f, w_f) = marchenko(F_interp, np.array([x_f]), h, 2.0 * right_edge + 0.4)
sigma_k = 3.0                                         # taper width [1/L]
taper = np.exp(-(k**2) / (2.0 * sigma_k**2))
A_direct = np.exp(1j * k * x_f)
A_coda = (np.exp(1j * np.outer(k, y_f)) * (K_f * w_f)[None, :]).sum(axis=1)


def wavefield(A, t):
    """w(x, t) = (1/2 pi) int A(k) psi(x, k) exp(-ikt) dk on the kept x grid; t is an array."""
    spec = psi * (A * taper)[None, :]
    return (dk / np.pi) * (spec @ np.exp(-1j * np.outer(k, t))).real


pulse = sigma_k / np.sqrt(2.0 * np.pi) * np.exp(-0.5 * sigma_k**2 * (x_keep - x_f) ** 2)   # tapered delta
w0_focus = wavefield(A_direct + A_coda, np.array([0.0]))[:, 0]
w0_plain = wavefield(A_direct, np.array([0.0]))[:, 0]
res_focus = np.max(np.abs(w0_focus - pulse)) / pulse.max()
res_plain = np.max(np.abs(w0_plain - pulse)) / pulse.max()
print(f"  residual at t = 0 relative to the pulse height: with coda {res_focus:.4f}, without {res_plain:.3f}")
report("focused field at t = 0 vs a single pulse at x_f (relative)", res_focus, 0.0, 2e-2)
assert res_plain > 0.2
print("  without the coda the field at t = 0 is not a single pulse                    PASS")

# %% [markdown]
# ## Figure

# %%
fig, axes = plt.subplots(2, 2, figsize=(12, 8.4))

ax = axes[0, 0]
ax.plot(X_grid, F_grid, "C0")
ax.set_xlim(-12, 8)
ax.set_xlabel("$X = x - t$ (units of $L$; later times to the left)")
ax.set_ylabel("$F(X)$ ($L^{-1}$)")
ax.set_title("Reflection impulse response, source and receiver on the right")
ax.set_ylim(-1.15 * np.max(np.abs(F_grid)), 0.75 * np.max(np.abs(F_grid)))
for Xp, lab in ((3.0, "barrier 1\n($X=2x_1$)"), (-2.0, "barrier 2\n($X=2x_2$)")):
    ax.axvline(Xp, color="gray", lw=0.8, ls=":")
    ax.text(Xp, 0.55 * np.max(np.abs(F_grid)), lab, ha="center", fontsize=8,
            bbox=dict(fc="white", ec="none", pad=1.0))

ax = axes[0, 1]
ax.plot(x_rec, U_ref, "k", lw=3, alpha=0.3, label="true $U(x)$")
ax.plot(x_rec, U_born, "C3", lw=1, label="Born inversion $4F'(2x)$")
ax.plot(x_rec, U_march, "C0--", lw=1.5, label="Marchenko")
ax.set_xlabel("$x$ (units of $L$)")
ax.set_ylabel("$U$ ($L^{-2}$)")
ax.set_title("Inversion of the reflection response")
ax.legend(fontsize=8)

ax = axes[1, 0]
t_img = np.linspace(-9.0, 5.0, 281)
w_img = wavefield(A_direct + A_coda, t_img)
vmax = 0.6 * pulse.max()
im = ax.imshow(w_img.T, extent=[x_keep[0], x_keep[-1], t_img[0], t_img[-1]], origin="lower", aspect="auto",
               cmap="RdBu_r", vmin=-vmax, vmax=vmax)
fig.colorbar(im, ax=ax, label="$w$ (1/L; colour scale clipped at 0.6 of the pulse height)")
for xc in (1.5, -1.0):
    ax.axvline(xc, color="k", lw=0.6, ls=":")
ax.axhline(0.0, color="k", lw=0.6)
ax.plot([x_f], [0.0], "ko", ms=4, mfc="none")
ax.set_xlabel("$x$ (units of $L$)")
ax.set_ylabel("$t$ (units of $L$; wave speed 1)")
ax.set_title("Focusing wavefield $w(x,t)$; barriers dotted")

ax = axes[1, 1]
ax.plot(x_keep, w0_plain, "C3", lw=1, label="pulse only")
ax.plot(x_keep, w0_focus, "C0", lw=1.5, label="pulse + Marchenko coda")
ax.plot(x_keep, pulse, "k:", lw=1, label="band-limited $\\delta(x-x_f)$")
ax.set_xlim(-8, 8)
ax.set_xlabel("$x$ (units of $L$)")
ax.set_ylabel("$w(x, t=0)$ ($L^{-1}$)")
ax.set_title("Snapshot at the focal time")
ax.legend(fontsize=8)
fig.tight_layout()
fig.savefig(FIG / "marchenko_inversion.png", dpi=150, bbox_inches="tight")
plt.close(fig)

print("All checks passed. Figure: marchenko_inversion.png")
