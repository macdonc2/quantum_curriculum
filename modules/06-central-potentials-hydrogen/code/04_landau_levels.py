"""Landau levels, gauge invariance and Aharonov-Bohm flux, numerically.

Physical setting: a conduction electron in a GaAs two-dimensional electron
gas (effective mass 0.067 m_e, charge q = -e) in a perpendicular field B = 5 T.

What it computes
----------------
A. Landau gauge, continuum.  With A = (0, B x, 0) and psi = exp(i k_y y) phi(x),
   the Hamiltonian (eq. 9.1) reduces to a displaced oscillator (eq. 9.7).
   Finite differences in x give E_n = hbar omega_c (n + 1/2) (eq. 9.6),
   independent of k_y, with the orbit centred at x0 = hbar k_y/(q B).

B. Square lattice on a torus with Peierls phases.  The hopping amplitude on a
   link picks up exp(i q/hbar * integral A.dl) (eq. 9.3 applied to a link).
   With N_phi flux quanta through the torus each Landau level contains exactly
   N_phi states (eq. 9.8), at energies
       E_n = hbar omega_c (n+1/2) - (hbar omega_c)^2 (2n^2+2n+1)/(32 t),
   where the second term is the leading lattice correction (t = hbar^2/2ma^2).

C. Gauge invariance.  On a lattice with hard walls the Hamiltonians in the
   Landau gauge and in the symmetric gauge are related by
   H' = U H U^dagger, U = diag exp(i q chi / hbar), chi = -B x y / 2 (eq. 9.3),
   so their spectra coincide to rounding error although the matrices differ.
   States lying between the bulk Landau levels sit at the walls (edge states).

D. Aharonov-Bohm ring.  A ring threaded by flux Phi has levels
   E_m = (hbar^2 / 2 m R^2)(m - q Phi/h)^2 (eq. 9.10); the spectrum is periodic
   in Phi with period h/|q| although B = 0 on the ring.

Expected run time: about 10 seconds.
"""

# %%
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import constants as const
from scipy.linalg import eigh_tridiagonal

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)

# %%
HBAR = const.hbar  # reduced Planck constant (J s)
E_CH = const.e  # elementary charge (C)
M_EFF = 0.067 * const.m_e  # GaAs conduction-band effective mass (kg)
Q = -E_CH  # electron charge (C)
B = 5.0  # magnetic flux density along z (T)
MEV = 1e-3 * E_CH  # J per meV
NM = 1e-9  # m per nm

OMEGA_C = abs(Q) * B / M_EFF  # cyclotron angular frequency (rad/s)
ELL_B = np.sqrt(HBAR / (abs(Q) * B))  # magnetic length (m)
E_C = HBAR * OMEGA_C  # Landau level spacing (J)
N_PER_AREA = abs(Q) * B / const.h  # states per Landau level per unit area (1/m^2)
print(f"GaAs 2DEG at B = {B} T:")
print(f"  hbar omega_c   = {E_C / MEV:.3f} meV  ({E_C / const.k:.1f} K)")
print(f"  magnetic length = {ELL_B / NM:.2f} nm")
print(f"  degeneracy      = {N_PER_AREA:.3e} states per m^2 per level")
print(f"  free-electron comparison: hbar e B/m_e = {HBAR * E_CH * B / const.m_e / MEV:.4f} meV = 2 mu_B B")

# %% [markdown]
# ## A. Landau gauge: displaced oscillator

# %%
N_X = 4000  # grid points in x
X_HALF = 12.0 * ELL_B  # half-width of the x window (m)
x = np.linspace(-X_HALF, X_HALF, N_X)  # x grid (m)
dx = x[1] - x[0]  # grid spacing (m)
kin = HBAR**2 / (2 * M_EFF * dx**2)  # finite-difference kinetic scale (J)

print("\nA. Landau gauge, E_n / (hbar omega_c) for several k_y:")
for ky_ell in (-3.0, 0.0, 2.0, 4.0):
    k_y = ky_ell / ELL_B  # wavenumber along y (rad/m)
    x0 = HBAR * k_y / (Q * B)  # guiding-centre position (m)
    V = 0.5 * M_EFF * OMEGA_C**2 * (x - x0) ** 2  # effective potential (J)
    E, phi = eigh_tridiagonal(2 * kin + V, -kin * np.ones(N_X - 1), select="i", select_range=(0, 4))
    mean_x = np.sum(phi[:, 0] ** 2 * x)  # <x> in the lowest level (m); phi columns are unit-norm
    print(f"  k_y l_B = {ky_ell:+.1f}: {np.round(E / E_C, 5)},  <x>/l_B = {mean_x / ELL_B:+.4f} (x0/l_B = {x0 / ELL_B:+.4f})")
    assert np.allclose(E / E_C, np.arange(5) + 0.5, atol=2e-4), "Landau levels wrong in Landau gauge"
    assert abs(mean_x - x0) < 1e-6 * ELL_B

# %% [markdown]
# ## B. Lattice on a torus: counting the states in a Landau level
#
# Sites (i, j), spacing a, hopping t = hbar^2/(2 m a^2), on-site energy 4t so
# that E -> hbar^2 k^2 / 2m at long wavelength.  alpha = q B a^2 / h is the flux
# per plaquette in flux quanta (negative for the electron).

# %%
N_SIDE = 48  # sites per side of the torus
ALPHA_MAG = 1.0 / N_SIDE  # |flux per plaquette| in units of h/|q|
A_LAT = np.sqrt(ALPHA_MAG * const.h / (abs(Q) * B))  # lattice spacing that represents B = 5 T (m)
T_HOP = HBAR**2 / (2 * M_EFF * A_LAT**2)  # hopping energy (J)
N_PHI = round(ALPHA_MAG * N_SIDE * N_SIDE)  # flux quanta through the torus
assert abs(4 * np.pi * ALPHA_MAG * T_HOP - E_C) < 1e-12 * E_C  # hbar omega_c = 4 pi alpha t


def lattice_hamiltonian(n_side, alpha, gauge="landau", periodic=True):
    """Tight-binding Hamiltonian in units of t for charge-sign-carrying flux alpha per plaquette.

    Peierls phase on a link from r1 to r2: (q/hbar) * integral of A.dl, which in
    lattice units is 2 pi alpha * integral of (A/B a).d(l/a).
      Landau gauge    A = B (0, x):       x-links 0,           y-links 2 pi alpha i
      symmetric gauge A = B (-y, x)/2:    x-links -pi alpha j, y-links +pi alpha i
    """
    n = n_side * n_side
    Hm = np.zeros((n, n), dtype=complex)
    idx = lambda i, j: (i % n_side) * n_side + (j % n_side)  # noqa: E731
    for i in range(n_side):
        for j in range(n_side):
            Hm[idx(i, j), idx(i, j)] = 4.0
            if gauge == "landau":
                phase_x, phase_y = 0.0, 2 * np.pi * alpha * i
            else:
                phase_x, phase_y = -np.pi * alpha * j, np.pi * alpha * i
            if periodic or i + 1 < n_side:
                Hm[idx(i + 1, j), idx(i, j)] += -np.exp(1j * phase_x)
                Hm[idx(i, j), idx(i + 1, j)] += -np.exp(-1j * phase_x)
            if periodic or j + 1 < n_side:
                Hm[idx(i, j + 1), idx(i, j)] += -np.exp(1j * phase_y)
                Hm[idx(i, j), idx(i, j + 1)] += -np.exp(-1j * phase_y)
    return Hm


alpha_signed = np.sign(Q) * ALPHA_MAG  # flux per plaquette including the sign of the charge
H_torus = lattice_hamiltonian(N_SIDE, alpha_signed)
assert np.allclose(H_torus, H_torus.conj().T)
ev_torus = np.linalg.eigvalsh(H_torus) * T_HOP  # eigenvalues (J)

print(f"\nB. Torus {N_SIDE} x {N_SIDE}, a = {A_LAT / NM:.2f} nm, N_phi = {N_PHI} flux quanta")
print("  n   states   mean E (meV)   continuum   continuum + lattice term   band width (meV)")
for n in range(4):
    cont = E_C * (n + 0.5)
    corrected = cont - E_C**2 * (2 * n**2 + 2 * n + 1) / (32 * T_HOP)
    members = ev_torus[np.abs(ev_torus - cont) < 0.3 * E_C]
    print(
        f"  {n}   {len(members):5d}   {members.mean() / MEV:10.5f}   {cont / MEV:9.5f}   {corrected / MEV:12.5f}"
        f"   {np.ptp(members) / MEV:14.2e}"
    )
    assert len(members) == N_PHI, "Landau level does not hold N_phi states"
    # the next lattice term is of relative order alpha, so allow 5 % of the correction itself
    assert abs(members.mean() - corrected) < 0.05 * abs(cont - corrected)
    assert np.ptp(members) < 2e-3 * E_C

# %% [markdown]
# ## C. Gauge invariance on a lattice with hard walls

# %%
N_OPEN = 40  # sites per side of the open sample
alpha_open = np.sign(Q) * 1.0 / 30  # flux per plaquette
H_landau = lattice_hamiltonian(N_OPEN, alpha_open, "landau", periodic=False)
H_symm = lattice_hamiltonian(N_OPEN, alpha_open, "symmetric", periodic=False)
ii, jj = np.meshgrid(np.arange(N_OPEN), np.arange(N_OPEN), indexing="ij")
chi_phase = (-np.pi * alpha_open * ii * jj).ravel()  # q chi / hbar with chi = -B x y / 2
U = np.diag(np.exp(1j * chi_phase))
assert np.linalg.norm(H_landau - H_symm) > 1.0  # the two matrices really are different
assert np.allclose(U @ H_landau @ U.conj().T, H_symm, atol=1e-12), "gauge transformation failed"
ev_l, vec_l = np.linalg.eigh(H_landau)
ev_s = np.linalg.eigvalsh(H_symm)
print(f"\nC. Open {N_OPEN} x {N_OPEN} lattice: max |E_Landau - E_symmetric| = {np.max(np.abs(ev_l - ev_s)):.1e} t")
assert np.allclose(ev_l, ev_s, atol=1e-10)

# Distance of each eigenstate from the nearest wall, in lattice units
dist = np.minimum.reduce([ii, jj, N_OPEN - 1 - ii, N_OPEN - 1 - jj]).ravel()
mean_dist = (np.abs(vec_l) ** 2).T @ dist
hw_open = 4 * np.pi * abs(alpha_open)  # hbar omega_c in units of t
ell_open = 1 / np.sqrt(2 * np.pi * abs(alpha_open))  # magnetic length in lattice units
in_gap = (ev_l > 0.75 * hw_open) & (ev_l < 1.25 * hw_open)  # between n = 0 and n = 1 (near E = hw)
print(f"  states in the first gap: {in_gap.sum()}, mean distance from wall {mean_dist[in_gap].mean():.2f} a")
print(f"  (magnetic length {ell_open:.2f} a; sample half-width {N_OPEN / 2} a)")
assert mean_dist[in_gap].max() < 2.5 * ell_open, "gap states should be edge states"

# %% [markdown]
# ## D. Aharonov-Bohm ring

# %%
N_RING = 400  # sites on the ring
R_RING = 100 * NM  # ring radius (m)
a_ring = 2 * np.pi * R_RING / N_RING  # site spacing along the ring (m)
t_ring = HBAR**2 / (2 * M_EFF * a_ring**2)  # hopping energy (J)
E_RING = HBAR**2 / (2 * M_EFF * R_RING**2)  # ring energy scale (J)
PHI0 = const.h / E_CH  # flux quantum h/e (Wb)


def ring_levels(flux_ratio, n_levels=5):
    """Lowest levels (J) of the tight-binding ring threaded by flux = flux_ratio * h/e."""
    theta = 2 * np.pi * np.sign(Q) * flux_ratio / N_RING  # Peierls phase per link
    Hr = np.zeros((N_RING, N_RING), dtype=complex)
    for s in range(N_RING):
        Hr[s, s] = 2 * t_ring
        Hr[(s + 1) % N_RING, s] = -t_ring * np.exp(1j * theta)
        Hr[s, (s + 1) % N_RING] = -t_ring * np.exp(-1j * theta)
    return np.linalg.eigvalsh(Hr)[:n_levels]


fluxes = np.linspace(-1.5, 1.5, 121)  # flux in units of h/e
ring = np.array([ring_levels(f) for f in fluxes])
for f in (0.0, 0.3, 0.5):
    m = np.arange(-6, 7)
    exact = np.sort(E_RING * (m - np.sign(Q) * f) ** 2)[:5]
    got = ring_levels(f)
    assert np.allclose(got, exact, rtol=2e-3, atol=1e-4 * E_RING), "ring levels disagree with eq. (9.10)"
    assert np.allclose(got, ring_levels(f + 1.0), atol=1e-9 * E_RING), "spectrum not periodic in h/e"
print(f"\nD. Ring of radius {R_RING / NM:.0f} nm: hbar^2/(2 m R^2) = {E_RING / MEV * 1e3:.2f} micro-eV;")
print(f"   one flux quantum through the ring needs B = {PHI0 / (np.pi * R_RING**2) * 1e3:.1f} mT")
print("   levels follow (m - q Phi/h)^2 and are periodic in Phi with period h/e.")

# %%
fig, axes = plt.subplots(1, 3, figsize=(15, 4.4))
ax = axes[0]
ax.plot(np.arange(5 * N_PHI), ev_torus[: 5 * N_PHI] / E_C, ".", ms=3)
for n in range(5):
    ax.axhline(n + 0.5, color="k", lw=0.5, ls=":")
ax.set_xlabel("eigenvalue index")
ax.set_ylabel(r"$E/\hbar\omega_c$")
ax.set_title(rf"Torus: each level holds $N_\phi={N_PHI}$ states")

ax = axes[1]
keep = ev_l < 4.2 * hw_open
sc = ax.scatter(np.arange(keep.sum()), ev_l[keep] / hw_open, c=mean_dist[keep], s=5, cmap="viridis_r")
for n in range(4):
    ax.axhline(n + 0.5, color="k", lw=0.5, ls=":")
fig.colorbar(sc, ax=ax, label="mean distance from wall (sites)")
ax.set_xlabel("eigenvalue index")
ax.set_ylabel(r"$E/\hbar\omega_c$")
ax.set_title("Hard walls: edge states fill the gaps")

ax = axes[2]
ax.plot(fluxes, ring / E_RING, "C0")
ax.set_xlabel(r"$\Phi/(h/e)$")
ax.set_ylabel(r"$E\,/\,(\hbar^2/2mR^2)$")
ax.set_title("Aharonov-Bohm ring: period h/e")
fig.tight_layout()
fig.savefig(FIG / "landau_levels.png", dpi=150, bbox_inches="tight")
plt.close(fig)

print("\nAll checks passed.")
