"""Module 19, script 04: entanglement entropy of the vacuum of a lattice scalar field.

What the script does
--------------------
The vacuum of a free field is a Gaussian state, fixed by the two equal-time correlators
X = <phi phi> and P = <pi pi> (README eq. 3.1 and script 01).  The state of a region A
alone is the Gaussian state with X and P restricted to A; its entropy is

    S_A = sum_k [ (nu_k + 1/2) ln(nu_k + 1/2) - (nu_k - 1/2) ln(nu_k - 1/2) ],

where nu_k >= 1/2 are the symplectic eigenvalues, nu_k^2 = eigenvalues of X_A P_A
(README eq. 3.14).  The script checks

1. two coupled oscillators against the closed form nu = (w_+ + w_-)/(4 sqrt(w_+ w_-))
   (Module 04, eq. 10.8), and that the entropy of the whole (pure) state is zero;
2. one dimension, nearly massless ring of N sites: S(l) = (1/3) ln[(N/pi) sin(pi l/N)] + const,
   the conformal-field-theory law with central charge 1 (Calabrese and Cardy 2004);
3. two dimensions, torus: the entropy of a strip that wraps the torus equals the sum over
   transverse wavenumbers k_y of the entropies of one-dimensional chains with mass
   m_eff^2 = m^2 + 4 sin^2(k_y/2).  This is an exact identity, and it is the reason for
   the area law: almost every transverse mode is gapped and contributes a block-size-
   independent entropy, so S is proportional to the number of transverse modes, that is,
   to the length of the boundary;
4. two dimensions, square block of side L: S grows linearly with L (the perimeter), not
   with L^2 (the area of the block), as found by Bombelli et al. (1986) and Srednicki (1993);
   the entropy per unit boundary length agrees with that of the strip, and the remainder
   is a small logarithm from the corners.

Units: natural units hbar = c = 1 and lattice spacing a = 1, so lengths are in units of a,
masses in 1/a, and entropies in nats.

Expect: every assertion passes; figure figures/vacuum_entanglement.png with three panels.

Run from the repository root:
  .venv/bin/python modules/19-free-quantum-fields/code/04_vacuum_entanglement_area_law.py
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

# %% [markdown]
# ## Tools: correlators on a periodic lattice and the entropy of a Gaussian state


# %%
def gaussian_entropy(x_a, p_a):
    """Entropy (nats) of the Gaussian state with <phi phi> = x_a and <pi pi> = p_a (<phi pi> sym. = 0).

    nu^2 are the eigenvalues of x_a p_a, computed from the symmetric matrix L^T p_a L with
    x_a = L L^T.  nu = 1/2 is a pure mode and contributes nothing.
    """
    chol = np.linalg.cholesky(x_a)
    nu2 = np.linalg.eigvalsh(chol.T @ p_a @ chol)
    nu = np.sqrt(np.clip(nu2, 0.25, None))  # symplectic eigenvalues (dimensionless), >= 1/2
    nu = nu[nu > 0.5 + 1e-13]
    return float(np.sum((nu + 0.5) * np.log(nu + 0.5) - (nu - 0.5) * np.log(nu - 0.5)))


def correlators_1d(n_sites, m):
    """X(j) = <phi_0 phi_j>, P(j) = <pi_0 pi_j> on a ring of n_sites sites; mass m (1/a)."""
    k = 2.0 * np.pi * np.arange(n_sites) / n_sites  # wavenumber (1/a)
    omega = np.sqrt(m**2 + 4.0 * np.sin(k / 2.0) ** 2)  # frequency (1/a)
    return np.fft.ifft(0.5 / omega).real, np.fft.ifft(0.5 * omega).real


def block_entropy_1d(n_sites, m, length):
    """Entropy of `length` adjacent sites of the ring."""
    x, p = correlators_1d(n_sites, m)
    idx = np.arange(length)
    d = (idx[:, None] - idx[None, :]) % n_sites
    return gaussian_entropy(x[d], p[d])


def correlators_2d(n_x, n_y, m):
    """X(dx, dy) and P(dx, dy) on an n_x by n_y torus; mass m (1/a)."""
    kx = 2.0 * np.pi * np.arange(n_x) / n_x
    ky = 2.0 * np.pi * np.arange(n_y) / n_y
    omega = np.sqrt(m**2 + 4.0 * np.sin(kx[:, None] / 2.0) ** 2 + 4.0 * np.sin(ky[None, :] / 2.0) ** 2)
    return np.fft.ifft2(0.5 / omega).real, np.fft.ifft2(0.5 * omega).real


def region_entropy_2d(x, p, sites):
    """Entropy of a set of sites (array of (ix, iy) pairs) on the torus with correlators x, p."""
    n_x, n_y = x.shape
    dx = (sites[:, None, 0] - sites[None, :, 0]) % n_x
    dy = (sites[:, None, 1] - sites[None, :, 1]) % n_y
    return gaussian_entropy(x[dx, dy], p[dx, dy])


# %% [markdown]
# ## 1. Two oscillators: closed form

# %%
M2 = 0.3  # on-site frequency of the two-site ring (1/a)
w_plus, w_minus = M2, np.sqrt(M2**2 + 4.0)  # normal-mode frequencies of the 2-site ring (1/a)
nu_exact = (w_plus + w_minus) / (4.0 * np.sqrt(w_plus * w_minus))
s_exact = (nu_exact + 0.5) * np.log(nu_exact + 0.5) - (nu_exact - 0.5) * np.log(nu_exact - 0.5)
s_num = block_entropy_1d(2, M2, 1)
print(f"1. two oscillators: S numeric = {s_num:.10f}, closed form = {s_exact:.10f}")
assert abs(s_num - s_exact) < 1e-10
s_whole = block_entropy_1d(64, 0.1, 64)
print(f"   entropy of the whole ring (pure state): {s_whole:.2e}")
assert s_whole < 1e-8
# complementary blocks of a pure state have equal entropy
assert abs(block_entropy_1d(64, 0.1, 20) - block_entropy_1d(64, 0.1, 44)) < 1e-7

# %% [markdown]
# ## 2. One dimension: logarithmic law at criticality
#
# For m N << 1 the ring is effectively massless and
# S(l) = (c/3) ln[(N/pi) sin(pi l/N)] + const with c = 1.  The constant depends on the
# lattice spacing and, through the nearly free zero mode, on m N; the slope does not.

# %%
N_RING = 400  # sites on the ring
M_RING = 1e-6  # mass (1/a): m N = 4e-4
lengths = np.arange(10, N_RING // 2 + 1, 10)  # block lengths (a)
s_ring = np.array([block_entropy_1d(N_RING, M_RING, int(l)) for l in lengths])
chord = (N_RING / np.pi) * np.sin(np.pi * lengths / N_RING)  # chord length (a)
slope, intercept = np.polyfit(np.log(chord), s_ring, 1)
print(f"2. 1D ring, N = {N_RING}, m = {M_RING}: S = {slope:.4f} ln(chord) + {intercept:.4f}"
      f"   (CFT slope 1/3 = {1 / 3:.4f})")
assert abs(slope - 1.0 / 3.0) < 3e-3
assert np.max(np.abs(s_ring - (slope * np.log(chord) + intercept))) < 1e-3

# gapped chain for contrast: the entropy saturates once l >> 1/m
s_gap = np.array([block_entropy_1d(2000, 0.1, int(l)) for l in (50, 100, 200)])
print(f"   gapped chain, m = 0.1: S(50), S(100), S(200) = {s_gap.round(6)}  (saturated)")
assert np.ptp(s_gap) < 1e-4

# %% [markdown]
# ## 3. Two dimensions: a strip, and where the area law comes from
#
# Region A = {0 <= x < l} x (all y) on an N_x by N_y torus.  A Fourier transform in y maps the
# problem onto N_y decoupled chains with masses m_eff(k_y), so S_strip = sum_ky S_1D(l; m_eff).

# %%
NX, NY = 48, 24  # torus dimensions (sites)
M_2D = 1e-3  # mass (1/a), keeps the zero mode finite
x2, p2 = correlators_2d(NX, NY, M_2D)
ky = 2.0 * np.pi * np.arange(NY) / NY  # transverse wavenumbers (1/a)
m_eff = np.sqrt(M_2D**2 + 4.0 * np.sin(ky / 2.0) ** 2)  # effective 1D masses (1/a)
print("3. strip on a 48 x 24 torus: direct 2D calculation vs sum over transverse modes")
for width in (2, 4, 8):
    sites = np.array([(ix, iy) for ix in range(width) for iy in range(NY)])
    s_direct = region_entropy_2d(x2, p2, sites)
    per_mode = np.array([block_entropy_1d(NX, me, width) for me in m_eff])
    print(f"   width {width}: direct {s_direct:.8f}   sum over k_y {per_mode.sum():.8f}"
          f"   (k_y = 0 mode alone: {per_mode[0]:.4f})")
    assert abs(s_direct - per_mode.sum()) < 1e-6

# Entropy per unit boundary length for a wide strip as the transverse size grows.  The k_y = 0
# mode is nearly massless and carries an entropy of order ln(1/m) on its own, a finite-size
# effect whose share falls as 1/N_y.  To see the limit cleanly the transverse wavenumbers are
# put on the shifted grid k_y = 2 pi (n + 1/2)/N_y (antiperiodic boundary condition in y), which
# has no zero mode.  The summand has an integrable logarithmic singularity at k_y = 0, so the
# sum converges as 1/N_y and one Richardson step removes the leading error.
STRIP_WIDTH = 16  # strip width (a)
print("   strip of width 16 on a 64 x N_y torus (antiperiodic in y): S / (2 N_y)")
ny_list = (16, 32, 64, 128)
per_len = []
for n_y in ny_list:
    ky_n = 2.0 * np.pi * (np.arange(n_y) + 0.5) / n_y
    me_n = np.sqrt(M_2D**2 + 4.0 * np.sin(ky_n / 2.0) ** 2)
    s_strip = sum(block_entropy_1d(64, me, STRIP_WIDTH) for me in me_n)
    per_len.append(s_strip / (2.0 * n_y))
    print(f"      N_y = {n_y:3d}: {per_len[-1]:.5f}")
per_len = np.array(per_len)
richardson = 2.0 * per_len[1:] - per_len[:-1]  # extrapolations to N_y -> infinity
print(f"      Richardson extrapolations: {richardson.round(5)}")
# the entropy per unit boundary length tends to a constant: this is the area law
assert abs(richardson[-1] - richardson[-2]) / richardson[-1] < 0.01
STRIP_COEFF = richardson[-1]  # entropy per boundary site (nats)
print(f"   area-law coefficient for a straight boundary: {STRIP_COEFF:.4f} nats per lattice spacing")

# %% [markdown]
# ## 4. Two dimensions: square blocks
#
# Exactly massless field on an N x N torus with antiperiodic boundary conditions in both
# directions (wavenumbers 2 pi (n + 1/2)/N, so there is no zero mode).  The correlators are
# even in each separation and are needed only for |dx|, |dy| < N/2.


# %%
def correlators_2d_antiperiodic(n, m):
    """X(dx, dy), P(dx, dy) for 0 <= dx, dy < n on the antiperiodic torus; mass m (1/a)."""
    k = 2.0 * np.pi * (np.arange(n) + 0.5) / n  # shifted wavenumbers (1/a)
    omega = np.sqrt(m**2 + 4.0 * np.sin(k[:, None] / 2.0) ** 2 + 4.0 * np.sin(k[None, :] / 2.0) ** 2)
    d = np.arange(n)
    phase = np.exp(1j * np.pi * (d[:, None] + d[None, :]) / n)  # from the half-integer shift
    return (phase * np.fft.ifft2(0.5 / omega)).real, (phase * np.fft.ifft2(0.5 * omega)).real


def square_entropy(x, p, side):
    """Entropy of a side x side block, using the evenness of the correlators in dx and dy."""
    sites = np.array([(ix, iy) for ix in range(side) for iy in range(side)])
    dx = np.abs(sites[:, None, 0] - sites[None, :, 0])
    dy = np.abs(sites[:, None, 1] - sites[None, :, 1])
    return gaussian_entropy(x[dx, dy], p[dx, dy])


N_TORUS = 128  # torus is N_TORUS x N_TORUS
x_sq, p_sq = correlators_2d_antiperiodic(N_TORUS, 0.0)
sides = np.arange(2, 21, 2)  # block side L (a)
s_square = np.array([square_entropy(x_sq, p_sq, int(side)) for side in sides])
print("4. L x L block on a 128 x 128 antiperiodic torus, m = 0:")
for side, s in zip(sides, s_square):
    print(f"   L = {side:2d}   S = {s:.5f}   S/(4L) = {s / (4 * side):.5f}   S/L^2 = {s / side**2:.5f}")

fit_sel = sides >= 6
lin = np.polyfit(sides[fit_sel], s_square[fit_sel], 1)  # perimeter law
res_lin = np.max(np.abs(np.polyval(lin, sides[fit_sel]) - s_square[fit_sel]))
quad_only = np.sum(s_square[fit_sel] * sides[fit_sel] ** 2) / np.sum(sides[fit_sel] ** 4.0)  # best S = c L^2
res_quad = np.max(np.abs(quad_only * sides[fit_sel] ** 2 - s_square[fit_sel]))
print(f"   perimeter law  S = {lin[0]:.4f} L {lin[1]:+.4f}: max residual {res_lin:.4f}")
print(f"   volume law     S = {quad_only:.4f} L^2: max residual {res_quad:.4f}")
assert res_lin < 0.01 and res_quad > 100 * res_lin

# refined form: S = alpha L + beta ln L + gamma (the logarithm comes from the four corners)
design = np.vstack([sides[fit_sel], np.log(sides[fit_sel]), np.ones(fit_sel.sum())]).T
(alpha, beta, gamma), *_ = np.linalg.lstsq(design, s_square[fit_sel], rcond=None)
res_3 = np.max(np.abs(design @ np.array([alpha, beta, gamma]) - s_square[fit_sel]))
print(f"   S = {alpha:.4f} L {beta:+.4f} ln L {gamma:+.4f}: max residual {res_3:.1e}")
print(f"   entropy per unit boundary length alpha/4 = {alpha / 4:.4f}"
      f"  (straight boundary, part 3: {STRIP_COEFF:.4f})")
assert res_3 < 1e-3
assert abs(alpha / 4.0 - STRIP_COEFF) / STRIP_COEFF < 0.03
assert -0.08 < beta < -0.02  # small negative corner term

# %% [markdown]
# ## Figure

# %%
fig, axes = plt.subplots(1, 3, figsize=(15, 4.4))

ax = axes[0]
ax.semilogx(chord, s_ring, "o", ms=4, label=f"ring, $N={N_RING}$, $ma=10^{{-6}}$")
ax.semilogx(chord, slope * np.log(chord) + intercept, "k-", lw=1,
            label=f"fit: slope {slope:.3f}  (CFT: 1/3)")
ax.set_xlabel(r"chord length $(N/\pi)\sin(\pi\ell/N)$")
ax.set_ylabel(r"$S(\ell)$ (nats)")
ax.set_title("(a) 1D, massless: logarithm")
ax.legend()

ax = axes[1]
me_fine = np.sqrt(M_2D**2 + 4.0 * np.sin(np.linspace(0.02, np.pi, 60) / 2.0) ** 2)
for width, ls in ((2, ":"), (8, "--"), (24, "-")):
    ax.semilogy(np.linspace(0.02, np.pi, 60), [block_entropy_1d(96, me, width) for me in me_fine],
                ls, label=f"strip width {width}")
ax.set_xlabel(r"transverse wavenumber $k_y a$")
ax.set_ylabel(r"entropy of mode $k_y$ (nats)")
ax.set_title("(b) 2D strip: contribution of each transverse mode")
ax.legend()

ax = axes[2]
ax.plot(sides, s_square, "o", label=r"$L\times L$ block, $128\times128$ torus, $m=0$")
ax.plot(sides, np.polyval(lin, sides), "k-", lw=1, label=f"perimeter law, slope {lin[0]:.3f}")
ax.plot(sides, quad_only * sides**2, "r:", label=r"best fit $\propto L^2$")
ax.set_xlabel("block side $L/a$")
ax.set_ylabel(r"$S$ (nats)")
ax.set_title("(c) 2D: entropy follows the boundary")
ax.legend()

fig.tight_layout()
fig.savefig(FIG / "vacuum_entanglement.png", dpi=150, bbox_inches="tight")
print("figure written:", FIG / "vacuum_entanglement.png")
