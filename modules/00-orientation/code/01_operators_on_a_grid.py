"""
Module 00, script 1: position and momentum operators on a grid.

What it computes
----------------
1. Matrix representations of x and p for an electron on a periodic grid, with p
   built two ways: second-order central finite differences and the Fourier
   (pseudo-spectral) derivative.  Both are checked to be Hermitian.
2. The commutator [x, p] for both discretisations, and for x and p written in a
   truncated harmonic-oscillator basis.  README eq. (5.14) says [x, p] = i*hbar;
   README eq. (5.15) (the trace argument) says no finite matrices can satisfy
   this.  The script shows how each discretisation evades the contradiction:
   the commutator acts as i*hbar on smooth, localised vectors and as something
   else on the rest of the space, so that the trace still vanishes.  The
   eigenvalue structure is asserted: for central differences N-2 eigenvalues
   follow cos(k h) inside [-1, 1] and two wrap-around outliers sit near
   +-(N-1)/2; for the spectral operator most eigenvalues are exactly +1; in
   the truncated oscillator basis the commutator is diag(1, ..., 1, -(M-1)).
3. The Weyl (exponentiated) form of the commutation relation, README eq. (5.17),
   which DOES hold exactly on a periodic grid: the one-step translation
   exp(-i p h / hbar) and the phase ramp exp(i 2 pi x / L) are the "shift" and
   "clock" matrices.
4. Eigenvalues of the harmonic-oscillator Hamiltonian from both discretisations
   compared with hbar*omega*(n + 1/2): finite differences converge as h^2, the
   spectral method converges faster than any power of h.
5. The resolvent of the free-particle Hamiltonian on the grid, README eq. (5.4):
   (z - p^2/2m)^-1 applied to a Gaussian source with the spectral operator,
   compared with the outgoing Green's function of README eq. (5.4a),
   G(x, x'; z) = (m / (i hbar^2 k)) exp(i k |x - x'|), k = sqrt(2 m z)/hbar with
   Im k > 0, integrated against the same source by quadrature.

What to expect
--------------
All assertions pass; the figure figures/commutator_on_grid.png has three panels:
the structure of the finite-difference commutator matrix, the eigenvalues of
[x, p]/(i hbar) for the three constructions, and the convergence of the
oscillator spectrum.
"""

# %% [markdown]
# ## Setup: an electron in a harmonic well with hbar*omega = 0.1 eV

# %%
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker
import numpy as np
from scipy import constants as const
from scipy import integrate
from scipy.linalg import eigh, expm

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)

hbar = const.hbar  # reduced Planck constant [J s]
m_e = const.m_e  # electron mass [kg]
eV = const.e  # one electronvolt [J]

E_quantum = 0.1 * eV  # oscillator quantum hbar*omega [J]
omega = E_quantum / hbar  # oscillator angular frequency [rad/s]
ell = np.sqrt(hbar / (m_e * omega))  # oscillator length sqrt(hbar/(m omega)) [m]
p_ell = hbar / ell  # natural momentum scale hbar/ell [kg m/s]

print(f"hbar*omega = {E_quantum / eV:.3f} eV, omega = {omega:.4e} rad/s")
print(f"oscillator length ell = {ell * 1e9:.4f} nm, hbar/ell = {p_ell:.4e} kg m/s")


# %% [markdown]
# ## Grid operators
#
# The grid is periodic with N points x_j = -L/2 + j*h, h = L/N.

# %%
def grid(N, L):
    """Return grid points x [m] and spacing h [m] for N points on [-L/2, L/2)."""
    h = L / N  # grid spacing [m]
    x = -L / 2 + h * np.arange(N)  # grid coordinates [m]
    return x, h


def p_finite_difference(N, h):
    """Central-difference momentum matrix, p = -i hbar (f_{j+1}-f_{j-1})/(2h) [kg m/s]."""
    D = np.zeros((N, N))  # first-derivative matrix [1/m]
    j = np.arange(N)
    D[j, (j + 1) % N] = 1.0 / (2 * h)
    D[j, (j - 1) % N] = -1.0 / (2 * h)
    return -1j * hbar * D


def wavenumbers(N, h, zero_nyquist):
    """Grid wavenumbers k [rad/m]; optionally zero the Nyquist mode (needed for odd derivatives)."""
    k = 2 * np.pi * np.fft.fftfreq(N, d=h)  # wavenumbers [rad/m]
    if zero_nyquist and N % 2 == 0:
        k[N // 2] = 0.0
    return k


def p_spectral(N, h):
    """Fourier momentum matrix: p = F^dagger diag(hbar k) F [kg m/s]."""
    k = wavenumbers(N, h, zero_nyquist=True)
    F = np.fft.fft(np.eye(N), axis=0) / np.sqrt(N)  # unitary DFT matrix [dimensionless]
    return F.conj().T @ np.diag(hbar * k) @ F


def kinetic_finite_difference(N, h):
    """Three-point kinetic energy -hbar^2/(2m) d^2/dx^2 [J]."""
    j = np.arange(N)
    D2 = np.zeros((N, N))  # second-derivative matrix [1/m^2]
    D2[j, j] = -2.0 / h**2
    D2[j, (j + 1) % N] = 1.0 / h**2
    D2[j, (j - 1) % N] = 1.0 / h**2
    return -(hbar**2) / (2 * m_e) * D2


def kinetic_spectral(N, h):
    """Fourier kinetic energy F^dagger diag(hbar^2 k^2 / 2m) F [J]."""
    k = wavenumbers(N, h, zero_nyquist=False)
    F = np.fft.fft(np.eye(N), axis=0) / np.sqrt(N)
    return (F.conj().T @ np.diag((hbar * k) ** 2 / (2 * m_e)) @ F).real


N = 128  # number of grid points [dimensionless]
L = 24 * ell  # box length [m]
x, h = grid(N, L)
X = np.diag(x)  # position operator [m]
P_fd = p_finite_difference(N, h)
P_sp = p_spectral(N, h)

for name, P in [("finite difference", P_fd), ("spectral", P_sp)]:
    herm = np.abs(P - P.conj().T).max() / p_ell  # departure from Hermiticity [dimensionless]
    print(f"{name:18s}: max |P - P^dagger| / (hbar/ell) = {herm:.2e}")
    assert herm < 1e-12

# %% [markdown]
# ## The commutator
#
# C = [x, p] / (i hbar) should be the identity.  It is Hermitian, so it has real
# eigenvalues, and its trace is exactly zero because Tr(XP) = Tr(PX) for finite
# matrices.

# %%
C_fd = (X @ P_fd - P_fd @ X) / (1j * hbar)  # dimensionless commutator, finite difference
C_sp = (X @ P_sp - P_sp @ X) / (1j * hbar)  # dimensionless commutator, spectral

for name, C in [("finite difference", C_fd), ("spectral", C_sp)]:
    tr = np.trace(C)
    print(f"{name:18s}: Tr([x,p]/(i hbar)) = {tr.real:+.2e} (identity would give {N}); "
          f"max |diagonal| = {np.abs(np.diag(C)).max():.2e}")
    assert abs(tr) < 1e-9
    assert np.abs(C - C.conj().T).max() < 1e-10

# Interior structure of the finite-difference commutator: it is the two-point
# average (f_{j+1} + f_{j-1})/2, not the identity.
interior = np.arange(1, N - 1)
assert np.allclose(C_fd[interior, interior + 1], 0.5)
assert np.allclose(C_fd[interior, interior - 1], 0.5)
assert np.allclose(np.diag(C_fd), 0.0)
print("finite-difference [x,p]/(i hbar): zero diagonal, 1/2 on the two neighbouring diagonals,")
print(f"  plus wrap-around corner elements of size {abs(C_fd[0, N - 1]):.1f} = (N-1)/2")

# Action on a smooth, localised vector (Gaussian of width ell) and on a localised
# vector that oscillates at the grid scale (the same Gaussian times (-1)^j).
gauss = np.exp(-(x**2) / (2 * ell**2))  # unnormalised Gaussian [dimensionless]
gauss /= np.linalg.norm(gauss)
saw = (-1.0) ** np.arange(N) * gauss  # Gaussian envelope at the Nyquist wavenumber [dimensionless]

err_fd = np.linalg.norm(C_fd @ gauss - gauss)
err_sp = np.linalg.norm(C_sp @ gauss - gauss)
# For central differences, C g = (g_{j+1}+g_{j-1})/2 = g + (h^2/2) g'' + O(h^4);
# for the unit-norm Gaussian ||g''|| = sqrt(3)/(2 ell^2).
err_fd_predicted = (h**2 / 2) * np.sqrt(3) / (2 * ell**2)
print(f"|| C g - g || on a Gaussian: finite difference {err_fd:.3e} "
      f"(leading-order prediction {err_fd_predicted:.3e}), spectral {err_sp:.3e}")
assert abs(err_fd / err_fd_predicted - 1) < 0.05
assert err_sp < 1e-10

exp_saw_fd = saw @ C_fd @ saw
print(f"<sawtooth| C_fd |sawtooth> = {exp_saw_fd.real:+.4f}: close to -1, not +1; "
      "grid-scale vectors pay for the smooth ones")
assert exp_saw_fd.real < -0.9

eig_fd = np.linalg.eigvalsh(C_fd)
eig_sp = np.linalg.eigvalsh(C_sp)
print(f"eigenvalues of C_fd: min {eig_fd.min():.2f}, max {eig_fd.max():.2f}, sum {eig_fd.sum():+.1e}")
print(f"eigenvalues of C_sp: min {eig_sp.min():.2f}, max {eig_sp.max():.2f}, sum {eig_sp.sum():+.1e}")

# Structure of the two spectra (this is what the centre panel of the figure shows).
# Central differences: C_fd is the periodic two-point average, whose eigenvalues
# are cos(k h), plus a rank-two wrap-around term -(N/2)(|0><N-1| + |N-1><0|).
# By interlacing, N-2 eigenvalues stay inside [-1, 1] and two are pushed out to
# about +-(N-1)/2.
assert abs(eig_fd.sum()) < 1e-9 and abs(eig_sp.sum()) < 1e-8  # zero trace, eq. (5.15)
assert np.all(np.abs(eig_fd[1:-1]) <= 1.0 + 1e-12)
assert abs(eig_fd[-1] - (N - 1) / 2) < 0.01 and abs(eig_fd[0] + (N - 1) / 2) < 0.01
cos_kh = np.sort(np.cos(2 * np.pi * np.arange(N) / N))  # eigenvalues of the periodic average
assert np.abs(eig_fd[1:-1] - cos_kh[1:-1]).max() < 0.05
# Spectral: the commutator is exactly the identity on most of the space; the
# vectors that feel the jump of x at the periodic boundary carry the deficit.
n_unit_sp = int(np.sum(np.abs(eig_sp - 1) < 1e-6))  # eigenvalues equal to +1
print(f"spectral commutator: {n_unit_sp} of {N} eigenvalues equal +1 to 1e-6; "
      f"the other {N - n_unit_sp} sum to {eig_sp[np.abs(eig_sp - 1) >= 1e-6].sum():+.1f} = -{n_unit_sp}")
assert n_unit_sp > 0.75 * N

# %% [markdown]
# ## Truncated oscillator basis
#
# With a = sum_n sqrt(n) |n-1><n| cut off at n = M-1, x = ell (a + a^dagger)/sqrt(2)
# and p = -i (hbar/ell) (a - a^dagger)/sqrt(2).  The exact result is
# [x, p] = i hbar diag(1, ..., 1, -(M-1)): the identity everywhere except in the
# last basis state, which carries the whole deficit.

# %%
M = 40  # number of oscillator basis states kept [dimensionless]
a = np.diag(np.sqrt(np.arange(1, M)), k=1)  # annihilation operator [dimensionless]
X_ho = ell * (a + a.T) / np.sqrt(2)  # position [m]
P_ho = -1j * p_ell * (a - a.T) / np.sqrt(2)  # momentum [kg m/s]
C_ho = (X_ho @ P_ho - P_ho @ X_ho) / (1j * hbar)
expected = np.diag(np.r_[np.ones(M - 1), -(M - 1)])
assert np.allclose(C_ho, expected, atol=1e-12)
print(f"truncated oscillator basis (M={M}): [x,p]/(i hbar) = diag(1,...,1,{-(M - 1)}), trace = "
      f"{np.trace(C_ho).real:+.1e}")

# %% [markdown]
# ## The Weyl form survives discretisation
#
# T = exp(-i p h / hbar) translates by one grid step; W = exp(i 2 pi x / L)
# multiplies by a phase ramp.  They satisfy T W = exp(-2 pi i / N) W T exactly,
# which is eq. (5.17) with a = h and q = 2 pi hbar / L.  The spectral translation
# is exact only if the Nyquist mode is kept, so it is built directly as a shift.

# %%
T_shift = np.roll(np.eye(N), 1, axis=0)  # (T f)_j = f_{j-1}: translation by +h
W = np.diag(np.exp(2j * np.pi * x / L))  # phase ramp: momentum boost by 2 pi hbar / L
weyl_residual = np.abs(T_shift @ W - np.exp(-2j * np.pi / N) * W @ T_shift).max()
print(f"Weyl relation T W = exp(-2 pi i/N) W T: max residual {weyl_residual:.2e}")
assert weyl_residual < 1e-12

# The matrix exponential of the spectral p reproduces the shift on band-limited
# vectors (here the Gaussian), confirming exp(-i p a / hbar) f(x) = f(x - a).
T_from_p = expm(-1j * P_sp * h / hbar)
shift_err = np.linalg.norm(T_from_p @ gauss - np.roll(gauss, 1))
print(f"|| exp(-i p h/hbar) g - g(x - h) || = {shift_err:.2e}")
assert shift_err < 1e-10

# %% [markdown]
# ## Oscillator spectrum: h^2 convergence versus spectral convergence

# %%
n_levels = 6  # number of low-lying levels compared [dimensionless]
exact = E_quantum * (np.arange(n_levels) + 0.5)  # hbar*omega*(n+1/2) [J]
Ns = np.array([32, 48, 64, 96, 128, 192, 256])  # grid sizes [dimensionless]
err_fd_list, err_sp_list, hs = [], [], []
for Ni in Ns:
    xi, hi = grid(Ni, L)
    V = np.diag(0.5 * m_e * omega**2 * xi**2)  # potential energy matrix [J]
    E_fd = eigh(kinetic_finite_difference(Ni, hi) + V, eigvals_only=True)[:n_levels]
    E_sp = eigh(kinetic_spectral(Ni, hi) + V, eigvals_only=True)[:n_levels]
    err_fd_list.append(np.abs(E_fd - exact).max() / E_quantum)
    err_sp_list.append(np.abs(E_sp - exact).max() / E_quantum)
    hs.append(hi)
hs = np.array(hs)
err_fd_arr = np.array(err_fd_list)  # max level error / hbar*omega, finite difference
err_sp_arr = np.array(err_sp_list)  # max level error / hbar*omega, spectral

slope = np.polyfit(np.log(hs[2:]), np.log(err_fd_arr[2:]), 1)[0]
print("\n   N    h/ell    FD error/(hbar w)   spectral error/(hbar w)")
for Ni, hi, e1, e2 in zip(Ns, hs, err_fd_arr, err_sp_arr):
    print(f"{Ni:4d}   {hi / ell:6.4f}      {e1:.3e}           {e2:.3e}")
print(f"finite-difference convergence order (fit): {slope:.3f}  (expected 2)")
assert abs(slope - 2.0) < 0.1
assert err_sp_arr[-1] < 1e-9

# Leading finite-difference error: the three-point stencil replaces k^2 by
# (2 - 2 cos kh)/h^2 = k^2 - h^2 k^4 / 12 + ..., so to first order
#   dE_n = -(h^2 / (24 m hbar^2)) <n| p^4 |n>,
# and with <n| p^4 |n> = (3/4)(hbar/ell)^4 (2n^2 + 2n + 1) for the oscillator,
#   dE_n = -(h^2 / (32 ell^2)) hbar*omega (2n^2 + 2n + 1).
n_top = n_levels - 1
predicted = hs**2 / (32 * ell**2) * (2 * n_top**2 + 2 * n_top + 1)
print(f"predicted leading FD error for n={n_top} at finest grid: {predicted[-1]:.3e}, "
      f"measured {err_fd_arr[-1]:.3e}")
assert abs(err_fd_arr[-1] / predicted[-1] - 1) < 0.05

# %% [markdown]
# ## The resolvent on the grid and the outgoing Green's function
#
# README eq. (5.4a): for a free particle the retarded Green's function is
#   <x| (z - p^2/2m)^-1 |x'> = (m / (i hbar^2 k)) exp(i k |x - x'|),
#   k = sqrt(2 m z) / hbar,  Im k > 0,
# for z = E + i*eps in the upper half-plane.  On the grid the resolvent is
# diagonal in the Fourier basis.  Applied to a smooth (band-limited) source the
# two must agree, provided the damping exp(-Im(k) L/2) makes the periodic images
# of the source negligible.  The check is sensitive to the prefactor, to the
# sign of the exponent (outgoing, not incoming) and to the branch of the root.

# %%
E_res = 0.1 * eV  # real part of the energy [J]
eps_res = 0.05 * eV  # imaginary part of the energy: finite, so that waves decay within the box [J]
z_res = E_res + 1j * eps_res  # complex energy z = E + i eps [J]
k_res = np.sqrt(2 * m_e * z_res) / hbar  # complex wavenumber, principal root: Im k > 0 [rad/m]
assert k_res.imag > 0

N_res = 4096  # grid points [dimensionless]
L_res = 400 * ell  # box length [m]; exp(-Im(k) L/2) ~ 1e-30
x_res, h_res = grid(N_res, L_res)
k_grid = wavenumbers(N_res, h_res, zero_nyquist=False)  # grid wavenumbers [rad/m]
source = np.exp(-(x_res**2) / (2 * ell**2))  # Gaussian source of width ell [dimensionless]

# (z - T)^-1 source, with T = hbar^2 k^2 / 2m diagonal in the Fourier basis [1/J]
u_grid = np.fft.ifft(np.fft.fft(source) / (z_res - (hbar * k_grid) ** 2 / (2 * m_e)))


def green_outgoing(xv, xs):
    """Free retarded Green's function (m / (i hbar^2 k)) exp(i k |x - x'|) [1/(J m)]."""
    return m_e / (1j * hbar**2 * k_res) * np.exp(1j * k_res * np.abs(xv - xs))


def convolve_green(xv):
    """int G(x, x') source(x') dx' by quadrature, split at the kink x' = x [1/J]."""
    f = lambda xs: green_outgoing(xv, xs) * np.exp(-(xs**2) / (2 * ell**2))
    lo, hi = -12 * ell, 12 * ell  # the source is negligible outside this range [m]
    pts = [xv] if lo < xv < hi else None
    re = integrate.quad(lambda xs: f(xs).real, lo, hi, points=pts, limit=400, epsabs=0, epsrel=1e-11)[0]
    im = integrate.quad(lambda xs: f(xs).imag, lo, hi, points=pts, limit=400, epsabs=0, epsrel=1e-11)[0]
    return re + 1j * im


test_idx = [N_res // 2, N_res // 2 + 7, N_res // 2 - 23, N_res // 2 + 60]  # grid points 0, 0.7, -2.2, 5.9 ell from the source
res_err = max(abs(u_grid[i] - convolve_green(x_res[i])) / abs(u_grid[i]) for i in test_idx)
# the incoming-wave Green's function (advanced, complex-conjugate exponent) must NOT fit
wrong = max(abs(u_grid[i] - np.conj(convolve_green(x_res[i]))) / abs(u_grid[i]) for i in test_idx)
print(f"\nresolvent at z = ({E_res / eV:.2f} + {eps_res / eV:.2f} i) eV: k = "
      f"({k_res.real * 1e-9:.4f} + {k_res.imag * 1e-9:.4f} i) rad/nm")
print(f"  grid resolvent vs outgoing Green's function, eq. (5.4a): max relative difference {res_err:.2e}")
print(f"  same comparison with the incoming-wave (advanced) function: {wrong:.2f}  (of order one: it does not fit)")
assert res_err < 1e-8
assert wrong > 0.5
# local density of states from the jump across the cut: -(1/pi) Im G(x, x; E) -> m / (pi hbar^2 k) as eps -> 0
k_real = np.sqrt(2 * m_e * E_res) / hbar  # wavenumber at real energy E [rad/m]
ldos_formula = m_e / (np.pi * hbar**2 * k_real)  # states per unit length per unit energy [1/(J m)]
ldos_count = 2 * (1 / (2 * np.pi * hbar)) * m_e / (hbar * k_real)  # 2 directions x (1/2 pi hbar) dp/dE, eq. (4.8)
assert np.isclose(ldos_formula, ldos_count, rtol=1e-12)
print(f"  free 1D density of states at 0.1 eV: {ldos_formula * eV * 1e-9:.4f} states per eV per nm")

# %% [markdown]
# ## Figure

# %%
fig, axes = plt.subplots(1, 3, figsize=(15, 4.3))

ax = axes[0]
Nsmall = 16  # small grid for a legible picture of the matrix [dimensionless]
xs, hs_small = grid(Nsmall, L)
C_small = (np.diag(xs) @ p_finite_difference(Nsmall, hs_small)
           - p_finite_difference(Nsmall, hs_small) @ np.diag(xs)) / (1j * hbar)
im = ax.imshow(C_small.real, cmap="RdBu_r", vmin=-1, vmax=1)  # corners (-7.5) saturate the scale
ax.set_title(r"$[\hat x,\hat p]/i\hbar$, central differences, $N=16$")
ax.set_xlabel("column index")
ax.set_ylabel("row index")
fig.colorbar(im, ax=ax, fraction=0.046)

ax = axes[1]
ax.plot(np.arange(N) / (N - 1), eig_fd, "o", ms=3, label="central differences (N=128)")
ax.plot(np.arange(N) / (N - 1), eig_sp, "s", ms=3, label="Fourier spectral (N=128)")
ax.plot(np.arange(M) / (M - 1), np.sort(np.diag(C_ho).real), "^", ms=4,
        label=f"truncated oscillator basis (M={M})")
ax.axhline(1.0, color="k", lw=0.8, ls="--")
ax.set_yscale("symlog", linthresh=2)
ax.set_xlabel("eigenvalue index / (dimension - 1)")
ax.set_ylabel(r"eigenvalue of $[\hat x,\hat p]/i\hbar$")
ax.set_title("Eigenvalues sum to zero in every case")
ax.legend(fontsize=8, loc="upper left")

ax = axes[2]
ax.loglog(hs / ell, err_fd_arr, "o-", label="three-point finite difference")
ax.loglog(hs / ell, np.maximum(err_sp_arr, 1e-16), "s-", label="Fourier spectral")
ax.loglog(hs / ell, predicted, "k--", lw=0.8, label=r"$h^2$ prediction")
ax.set_xlabel(r"grid spacing $h/\ell$")
ax.set_ylabel(r"max error in $E_0\ldots E_5$, units of $\hbar\omega$")
ax.set_title("Harmonic-oscillator levels")
ax.set_xticks([0.1, 0.2, 0.4, 0.8])
ax.set_xticklabels(["0.1", "0.2", "0.4", "0.8"])
ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
ax.legend(fontsize=8)

fig.tight_layout()
fig.savefig(FIG / "commutator_on_grid.png", dpi=150, bbox_inches="tight")
print(f"\nsaved {FIG / 'commutator_on_grid.png'}")
