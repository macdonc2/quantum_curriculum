"""Module 19, script 01: a chain of coupled oscillators as a lattice scalar field.

What the script does
--------------------
The real scalar field in 1+1 dimensions (README eq. 1.9 with one space dimension) is put
on a ring of N sites with spacing a,

    H = sum_j a [ pi_j^2/2 + (phi_{j+1}-phi_j)^2/(2 a^2) + m^2 phi_j^2/2 ],
    [phi_i, pi_j] = i delta_ij / a,

which is the chain of Module 04 (eq. 10.2) with an extra on-site spring.  It then checks

1. the normal-mode frequencies from direct diagonalisation against the lattice dispersion
   relation omega_k^2 = m^2 + (4/a^2) sin^2(k a/2) (README eq. 9.1), and its continuum limit
   omega^2 = k^2 + m^2 (README eq. 1.10);
2. the equal-time vacuum correlation <0|phi_i phi_j|0>, computed from a matrix square root
   and from the mode sum (README eq. 3.1 on the lattice), against the continuum result
   K_0(m r)/(2 pi) for a << r << L (README eq. 3.4);
3. the vacuum energy density, which diverges as 2/(pi a^2) for m = 0 (README section 2.3),
   and the variance of the field at a point, which diverges as (1/2 pi) ln(8/(m a)),
   against the variance of a field averaged over a fixed Gaussian window, which converges;
4. the commutator [phi(t,x), phi(0,0)] = -i G_R(t,x): the lattice mode sum against the
   continuum retarded Green's function (1/2) theta(t-|x|) J_0(m sqrt(t^2-x^2))
   (README eq. 3.7), including its vanishing outside the light cone (microcausality,
   README eq. 3.6), which on the lattice holds up to an exponentially small tail.  The
   equal-time correlation at the same spacelike separation is checked to be non-zero and
   equal to the continuum K_0 form: correlated, but not causally connected.

Units: natural units, hbar = c = 1.  Everything is measured in powers of the mass m, which is
set to 1: lengths and times in 1/m, frequencies and wavenumbers in m.  In 1+1 dimensions the
field phi is dimensionless and pi has mass dimension 1.

Expect: every assertion passes; figure figures/lattice_scalar_field.png with four panels.

Run from the repository root:
  .venv/bin/python modules/19-free-quantum-fields/code/01_lattice_scalar_field.py
"""
# %%
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.special import ellipk, j0, k0

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)

M = 1.0  # field mass m (sets the unit of energy; inverse length 1/m is the Compton wavelength / 2 pi)

# %% [markdown]
# ## 1. Normal modes: lattice dispersion relation
#
# In terms of p_j = a pi_j (so that [phi_i, p_j] = i delta_ij) the Hamiltonian is
# H = sum_j p_j^2/(2a) + (a/2) phi^T K phi, with K = m^2 + (lattice Laplacian)/a^2.
# The normal-mode frequencies are the square roots of the eigenvalues of K.


# %%
def stiffness_matrix(n_sites, a, m):
    """K_ij = m^2 delta_ij + (2 delta_ij - delta_{i,j+1} - delta_{i,j-1})/a^2 on a ring.

    n_sites: number of lattice sites (dimensionless); a: lattice spacing (1/m);
    m: mass (m).  Returns K in units of m^2.
    """
    k_mat = (m**2 + 2.0 / a**2) * np.eye(n_sites)
    idx = np.arange(n_sites)
    k_mat[idx, (idx + 1) % n_sites] -= 1.0 / a**2
    k_mat[idx, (idx - 1) % n_sites] -= 1.0 / a**2
    return k_mat


def lattice_modes(n_sites, a, m):
    """Wavenumbers k_n = 2 pi n/(N a) in the first Brillouin zone and their frequencies."""
    n = np.arange(-n_sites // 2, n_sites // 2)  # integer mode label
    k = 2.0 * np.pi * n / (n_sites * a)  # wavenumber (m)
    omega = np.sqrt(m**2 + (4.0 / a**2) * np.sin(k * a / 2.0) ** 2)  # frequency (m)
    return k, omega


N1 = 1024  # number of sites
L1 = 20.0  # ring circumference (1/m)
A1 = L1 / N1  # lattice spacing (1/m)

K1 = stiffness_matrix(N1, A1, M)
evals, evecs = np.linalg.eigh(K1)  # eigenvalues omega^2 (m^2), orthonormal mode shapes
k1, omega1 = lattice_modes(N1, A1, M)

err_disp = np.max(np.abs(np.sort(np.sqrt(evals)) - np.sort(omega1)))
print(f"1. dispersion: max |omega_numeric - omega_formula| = {err_disp:.2e} m")
assert err_disp < 1e-9

# continuum limit: for k a << 1 the lattice frequency approaches sqrt(k^2 + m^2)
small = np.abs(k1 * A1) < 0.1
rel = np.abs(omega1[small] / np.sqrt(k1[small] ** 2 + M**2) - 1.0)
print(f"   continuum limit for |k a| < 0.1: max relative deviation {rel.max():.2e}"
      f"  (expected below (k a)^2/24 = {0.1**2 / 24:.2e})")
assert rel.max() < 0.1**2 / 24

# %% [markdown]
# ## 2. Equal-time vacuum correlations
#
# The ground state is Gaussian with <phi_i phi_j> = (1/2a) (K^{-1/2})_ij and
# <pi_i pi_j> = (1/2a) (K^{1/2})_ij.  Fourier transforming, the first is the mode sum
# (1/(N a)) sum_k cos(k (x_i - x_j)) / (2 omega_k), which tends to
# int dk/(2 pi) e^{ikr}/(2 sqrt(k^2+m^2)) = K_0(m r)/(2 pi).


# %%
def vacuum_correlators(k_mat, a):
    """Return X_ij = <phi_i phi_j> (dimensionless) and P_ij = <pi_i pi_j> (m^2)."""
    w2, u = np.linalg.eigh(k_mat)
    w = np.sqrt(w2)
    x_mat = (u / w) @ u.T / (2.0 * a)
    p_mat = (u * w) @ u.T / (2.0 * a)
    return x_mat, p_mat


X1, P1 = vacuum_correlators(K1, A1)

# mode-sum form of the same correlator
sep = np.arange(N1) * A1  # separation along the ring (1/m)
corr_modes = np.array([np.sum(np.cos(k1 * r) / (2.0 * omega1)) for r in sep]) / (N1 * A1)
err_modes = np.max(np.abs(X1[0] - corr_modes))
print(f"2. <phi_0 phi_j>: matrix square root vs mode sum, max difference {err_modes:.2e}")
assert err_modes < 1e-10

# uncertainty check: X P restricted to the whole ring equals 1/(4 a^2) (pure state)
assert np.allclose(X1 @ P1, np.eye(N1) / (4.0 * A1**2), atol=1e-6 / A1**2)

# continuum comparison at separations a << r << L/2 (periodic images are negligible: K_0(19) ~ 1e-9)
r_test = np.array([0.5, 1.0, 2.0, 4.0])  # separations (1/m)
j_test = np.rint(r_test / A1).astype(int)
r_lat = j_test * A1
cont = k0(M * r_lat) / (2.0 * np.pi)
for r, c_lat, c_cont in zip(r_lat, X1[0, j_test], cont):
    print(f"   r = {r:5.3f}/m : lattice {c_lat:.6e}   K_0(mr)/2pi {c_cont:.6e}"
          f"   ratio {c_lat / c_cont:.6f}")
assert np.allclose(X1[0, j_test], cont, rtol=2e-3)

# %% [markdown]
# ## 3. What diverges as a -> 0 and what does not
#
# * Vacuum energy density  rho = (1/L) sum_k omega_k/2.  For m = 0 it is exactly
#   (1/(N a^2)) sum_n |sin(pi n/N)|  ->  2/(pi a^2).
# * Field variance at a point: <phi_j^2> = (1/2 pi) int_0^{pi/2} dq / sqrt(mu^2 + sin^2 q),
#   mu = m a/2, which is (1/2 pi) K(k)/sqrt(1+mu^2) with k^2 = 1/(1+mu^2) and tends to
#   (1/2 pi) ln(8/(m a)).
# * Variance of the field averaged with a Gaussian window (Fourier weight exp(-k^2 s^2/2)):
#   int dk/(2 pi) exp(-k^2 s^2) / (2 omega_k), finite as a -> 0, where it equals
#   exp(m^2 s^2/2) K_0(m^2 s^2/2) / (4 pi).

# %%
S_WIN = 0.25  # width s of the Gaussian averaging window (1/m)
spacings = L1 / np.array([64, 128, 256, 512, 1024, 2048, 4096])  # lattice spacings a (1/m)
var_point, var_smear, rho_massless = [], [], []
for a in spacings:
    n_sites = int(round(L1 / a))
    k, om = lattice_modes(n_sites, a, M)
    var_point.append(np.sum(1.0 / (2.0 * om)) / (n_sites * a))
    var_smear.append(np.sum(np.exp(-(k * S_WIN) ** 2) / (2.0 * om)) / (n_sites * a))
    k0_, om0 = lattice_modes(n_sites, a, 0.0)
    rho_massless.append(np.sum(om0 / 2.0) / (n_sites * a))
var_point, var_smear, rho_massless = map(np.array, (var_point, var_smear, rho_massless))

mu = M * spacings / 2.0
var_exact = ellipk(1.0 / (1.0 + mu**2)) / np.sqrt(1.0 + mu**2) / (2.0 * np.pi)  # N -> infinity
var_log = np.log(8.0 / (M * spacings)) / (2.0 * np.pi)  # leading small-a form
print("3. cutoff dependence (a in 1/m):")
print("      a        rho(m=0) a^2   <phi^2> point   elliptic      (1/2pi)ln(8/ma)   <phi^2> smeared")
for row in zip(spacings, rho_massless * spacings**2, var_point, var_exact, var_log, var_smear):
    print("   {:8.5f}   {:10.6f}    {:10.6f}    {:10.6f}    {:10.6f}       {:10.6f}".format(*row))
assert np.allclose(rho_massless * spacings**2, 2.0 / np.pi, rtol=1e-3)
assert np.allclose(var_point, var_exact, rtol=1e-6)  # finite-L corrections are ~exp(-m L)
assert abs(var_point[-1] - var_log[-1]) < 1e-5
# the smeared variance converges (error ~ a^2) to the continuum integral
# int dk/(2 pi) exp(-k^2 s^2)/(2 sqrt(k^2+m^2)) = exp(m^2 s^2/2) K_0(m^2 s^2/2)/(4 pi)
z_win = (M * S_WIN) ** 2 / 2.0
var_smear_cont = np.exp(z_win) * k0(z_win) / (4.0 * np.pi)
print(f"   point variance grows without bound; smeared variance -> {var_smear[-1]:.6f}"
      f"  (continuum integral {var_smear_cont:.6f})")
assert abs(var_smear[-1] - var_smear_cont) < 5e-6
assert abs(var_smear[-1] - var_smear_cont) < abs(var_smear[0] - var_smear_cont) / 1000

# %% [markdown]
# ## 4. The commutator and the light cone
#
# [phi(t,x), phi(0,0)] = -i G(t,x) with the lattice mode sum
# G(t,x) = (1/(N a)) sum_k sin(omega_k t) cos(k x)/omega_k.  In the continuum
# G = (1/2) theta(t - |x|) J_0(m sqrt(t^2 - x^2)), the retarded Green's function of the
# Klein-Gordon operator for t > 0.  It is a c-number: independent of the state and of hbar.
#
# Lattice modes near the zone boundary travel slower than light and produce ripples at the
# scale of the lattice spacing everywhere behind the front.  A field averaged over a
# window s >> a does not see them, so the comparison inside the cone uses a Gaussian
# window of width s = 4 a.  The front itself is not sharp on the lattice: with
# omega ~ k - k^3 a^2/24 it is an Airy function of width w = (a^2 t/8)^(1/3), beyond which
# the commutator falls off faster than exponentially (a Lieb-Robinson bound).


# %%
def commutator_function(t, x, k, omega, length, window=0.0):
    """G(t,x) from the mode sum; t (1/m), x array (1/m); window = smearing width s (1/m)."""
    weight = np.sin(omega * t) / omega * np.exp(-0.5 * (k * window) ** 2)
    return (np.cos(np.outer(x, k)) @ weight) / length


N4 = 4096  # sites
L4 = 40.0  # ring circumference (1/m); signals cannot wrap around before t = 20/m
A4 = L4 / N4  # lattice spacing (1/m)
k4, om4 = lattice_modes(N4, A4, M)
x4 = (np.arange(N4) - N4 // 2) * A4  # positions (1/m)

T_CHECK = 8.0  # time at which the comparison is made (1/m)
W_FRONT = (A4**2 * T_CHECK / 8.0) ** (1.0 / 3.0)  # Airy width of the lattice wavefront (1/m)
g_lat_smooth = commutator_function(T_CHECK, x4, k4, om4, L4, window=4 * A4)
g_lat_raw = commutator_function(T_CHECK, x4, k4, om4, L4)
inside = np.abs(x4) < T_CHECK - 1.0  # well inside the cone
g_cont = 0.5 * j0(M * np.sqrt(T_CHECK**2 - x4[inside] ** 2))
err_in = np.max(np.abs(g_lat_smooth[inside] - g_cont))
print(f"4. commutator at t = {T_CHECK}/m: max |lattice - (1/2) J_0| inside the cone = {err_in:.2e}")
assert err_in < 1e-3

print(f"   lattice front width (a^2 t/8)^(1/3) = {W_FRONT:.4f}/m = {W_FRONT / A4:.1f} sites")
outside = np.abs(x4) > T_CHECK + 50 * A4  # more than 50 sites (about 10 front widths) beyond the front
leak = np.max(np.abs(g_lat_raw[outside]))
print(f"   largest |G| more than 50 sites outside the cone: {leak:.2e}  (continuum: exactly 0)")
assert leak < 1e-10

# the equal-time correlator at the same spacelike separations is NOT zero
j_far = np.rint((T_CHECK + 1.0) / A1).astype(int)
r_far = j_far * A1  # spacelike separation used for the comparison (1/m)
# on the ring of part 1 the correlator is K_0(m r)/(2 pi) plus its nearest periodic image at L1 - r
corr_far = (k0(M * r_far) + k0(M * (L1 - r_far))) / (2.0 * np.pi)
print(f"   for comparison <phi(0)phi(r)> at r = {r_far:.2f}/m is {X1[0, j_far]:.3e}"
      f" (continuum with one periodic image: {corr_far:.3e}): correlated, but not causally connected")
assert abs(X1[0, j_far] / corr_far - 1.0) < 2e-3
assert X1[0, j_far] > 1e5 * leak  # the correlation exceeds the commutator there by many orders

# %% [markdown]
# ## Figure

# %%
fig, axes = plt.subplots(2, 2, figsize=(11, 8.5))

ax = axes[0, 0]
order = np.argsort(k1)
ax.plot(k1[order] * A1 / np.pi, omega1[order] * A1, label="lattice, $ma=%.3f$" % (M * A1))
kk = np.linspace(-np.pi / A1, np.pi / A1, 400)
ax.plot(kk * A1 / np.pi, np.sqrt(kk**2 + M**2) * A1, "--", label=r"continuum $\sqrt{k^2+m^2}$")
ax.set_xlabel(r"$ka/\pi$")
ax.set_ylabel(r"$\omega_k a$")
ax.set_title("(a) dispersion relation")
ax.legend()

ax = axes[0, 1]
rr = np.linspace(0.02, 6, 300)
ax.semilogy(rr, k0(M * rr) / (2 * np.pi), "k-", label=r"continuum $K_0(mr)/2\pi$")
for n_sites, mk in ((32, "o"), (128, "s"), (1024, ".")):
    a = L1 / n_sites
    x_mat, _ = vacuum_correlators(stiffness_matrix(n_sites, a, M), a)
    jj = np.arange(1, int(6 / a))
    ax.semilogy(jj * a, x_mat[0, jj], mk, ms=4, label=f"lattice, $ma={M * a:.3f}$")
ax.set_xlabel(r"separation $mr$")
ax.set_ylabel(r"$\langle 0|\phi(0)\phi(r)|0\rangle$ (dimensionless)")
ax.set_title("(b) equal-time vacuum correlation")
ax.legend()

ax = axes[1, 0]
times = np.linspace(0.0, 12.0, 181)  # times (1/m)
N_IMG = 1024  # a coarser lattice is enough for the picture
A_IMG = L4 / N_IMG  # its spacing (1/m)
k_img, om_img = lattice_modes(N_IMG, A_IMG, M)
xs = (np.arange(N_IMG) - N_IMG // 2) * A_IMG
xs = xs[np.abs(xs) <= 14.0]
cos_kx = np.cos(np.outer(xs, k_img))  # reused for every time slice
g_img = np.array([cos_kx @ (np.sin(om_img * t) / om_img * np.exp(-0.5 * (k_img * 2 * A_IMG) ** 2))
                  for t in times]) / L4
im = ax.pcolormesh(xs, times, g_img, cmap="RdBu_r", vmin=-0.5, vmax=0.5, shading="auto")
ax.plot(xs, np.abs(xs), "k--", lw=0.8)
ax.set_ylim(0, 12)
ax.set_xlabel(r"$mx$")
ax.set_ylabel(r"$mt$")
ax.set_title(r"(c) $i\,[\phi(t,x),\phi(0,0)]$: zero outside the light cone")
fig.colorbar(im, ax=ax, label=r"$i\,[\phi,\phi]=G(t,x)$ (dimensionless)")

ax = axes[1, 1]
ax.semilogx(M * spacings, var_point, "o-", label=r"$\langle\phi(x)^2\rangle$ at a point")
ax.semilogx(M * spacings, var_log, "k:", label=r"$(1/2\pi)\ln(8/ma)$")
ax.semilogx(M * spacings, var_smear, "s-", label=r"averaged over a window $s=%.2f/m$" % S_WIN)
ax.set_xlabel(r"lattice spacing $ma$")
ax.set_ylabel("vacuum variance (dimensionless)")
ax.set_title("(d) what depends on the cutoff")
ax.legend()

fig.tight_layout()
fig.savefig(FIG / "lattice_scalar_field.png", dpi=150, bbox_inches="tight")
print("figure written:", FIG / "lattice_scalar_field.png")
