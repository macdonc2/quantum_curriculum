"""Coupled oscillators: normal modes, phonons, and ground-state entanglement of a chain.

What this script computes
-------------------------
1. Normal modes of a periodic chain of N equal masses and springs by direct
   diagonalisation of the dynamical matrix, compared with the dispersion
   relation omega_k = 2 sqrt(K/m) |sin(k d / 2)| (README eq. 10.4). Parameters
   are chosen to mimic longitudinal waves along a row of iron atoms.
2. The quantum ground state of the chain: zero-point energy per atom and the
   zero-point fluctuation of a bond length, computed three ways (covariance
   matrix from a matrix square root, mode sum from eq. 10.6, and the N -> infinity
   closed forms).
3. The heat capacity of the chain as a sum of Einstein functions, with the
   one-dimensional Debye law C proportional to T at low temperature.
4. The diatomic chain (masses of Mg and O): acoustic and optical branches
   against the analytic formula.
5. Occupation numbers of macroscopic oscillators, including the Earth's
   gravest normal mode 0S2 (README eq. 10.7): why seismology is classical.
6. Entanglement in the ground state: the exact entropy of two coupled
   oscillators (README eq. 10.8) checked against a Fock-space calculation,
   and the entropy of a block of the chain, which saturates with block size
   and grows as (1/3) ln(correlation length) as the gap closes.

What to expect
--------------
All assertions pass; two figures are written to ../figures/:
  phonon_dispersion.png    dispersion relations and the chain heat capacity
  chain_entanglement.png   block entanglement entropy of the ground state

Run from the repository root:
  .venv/bin/python modules/04-harmonic-oscillator/code/04_phonon_chain.py
"""

# %%
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import qutip as qt
from scipy import constants as const
from scipy.linalg import eigh, eigvals, toeplitz

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)

hbar = const.hbar  # reduced Planck constant (J s)
kB = const.k  # Boltzmann constant (J/K)
amu = const.atomic_mass  # atomic mass constant (kg)

# %% [markdown]
# ## 1. Monatomic chain: normal modes
#
# H = sum_j p_j^2 / 2m + (K/2) sum_j (u_{j+1} - u_j)^2 with periodic boundaries.
# Spring constant fixed by the long-wavelength sound speed c = d sqrt(K/m).

# %%
N = 64  # number of atoms in the ring
m = 55.845 * amu  # mass of an iron atom (kg)
d = 2.48e-10  # nearest-neighbour spacing in bcc iron (m)
c_sound = 5.94e3  # longitudinal sound speed of iron (m/s)
K = m * c_sound**2 / d**2  # spring constant reproducing c_sound (N/m)
omega0 = np.sqrt(K / m)  # characteristic angular frequency sqrt(K/m) (rad/s)
print(f"chain: m = {m:.3e} kg, d = {d * 1e10:.2f} A, K = {K:.1f} N/m,"
      f" maximum frequency 2 omega0 / 2 pi = {2 * omega0 / (2 * np.pi) / 1e12:.2f} THz")

# Dynamical matrix D_ij = V_ij / m, V = K * (periodic second-difference matrix)
lap = 2 * np.eye(N) - np.roll(np.eye(N), 1, axis=0) - np.roll(np.eye(N), -1, axis=0)
Dmat = K * lap / m  # (rad/s)^2
w2, modes = eigh(Dmat)  # eigenvalues omega^2, orthonormal mode shapes
w_num = np.sqrt(np.clip(w2, 0, None))  # normal-mode angular frequencies (rad/s)

k_idx = np.arange(-N // 2, N // 2)  # integer mode label
k = 2 * np.pi * k_idx / (N * d)  # wavenumber in the first Brillouin zone (rad/m)
w_k = 2 * omega0 * np.abs(np.sin(k * d / 2))  # analytic dispersion, eq. (10.4)
assert np.allclose(np.sort(w_num), np.sort(w_k), atol=1e-6 * omega0)
print(f"   {N} eigenfrequencies of the dynamical matrix match 2 omega0 |sin(kd/2)|"
      f" (max diff {np.abs(np.sort(w_num) - np.sort(w_k)).max() / omega0:.1e} omega0)")

# Long-wavelength limit: omega = c |k|; group velocity at the zone boundary is zero
k1 = 2 * np.pi / (N * d)
assert abs(2 * omega0 * np.sin(k1 * d / 2) / (c_sound * k1) - 1) < 1e-3
v_group = c_sound * np.cos(k * d / 2) * np.sign(k)  # d omega / dk (m/s)
print(f"   phase velocity of the longest mode / c = {2 * omega0 * np.sin(k1 * d / 2) / (c_sound * k1):.5f};"
      f" group velocity at the zone edge = {abs(v_group[0]):.1e} m/s")

# %% [markdown]
# ## 2. Quantum ground state of the chain
#
# For H = p.p/2m + (m/2) u.D.u the ground state is Gaussian with
#   <u u^T> = (hbar/2m) D^{-1/2},   <p p^T> = (hbar m/2) D^{1/2}.
# The k = 0 mode (uniform translation, omega = 0) is a free particle, not an
# oscillator, and is projected out; bond lengths do not involve it.

# %%
nz = w_num > 1e-6 * omega0  # mask of the N-1 genuine oscillator modes
cov_u = (hbar / (2 * m)) * (modes[:, nz] / w_num[nz]) @ modes[:, nz].T  # <u_i u_j> (m^2)
cov_p = (hbar * m / 2) * (modes[:, nz] * w_num[nz]) @ modes[:, nz].T  # <p_i p_j> (kg m/s)^2

bond_var_cov = cov_u[0, 0] + cov_u[1, 1] - 2 * cov_u[0, 1]  # <(u_1 - u_0)^2> (m^2)
wk_nz = w_k[np.abs(k_idx) > 0]
bond_var_sum = hbar / (2 * N * K) * wk_nz.sum()  # mode sum: (hbar / 2NK) sum_k omega_k
bond_var_inf = 2 * hbar / (np.pi * np.sqrt(K * m))  # N -> infinity limit
assert abs(bond_var_cov / bond_var_sum - 1) < 1e-10
assert abs(bond_var_sum / bond_var_inf - 1) < 2e-3
zpe_per_atom = hbar * wk_nz.sum() / (2 * N)  # zero-point energy per atom (J)
zpe_inf = 2 * hbar * omega0 / np.pi
assert abs(zpe_per_atom / zpe_inf - 1) < 2e-3
print(f"   zero-point bond fluctuation: rms = {np.sqrt(bond_var_cov) * 1e12:.2f} pm"
      f" = {100 * np.sqrt(bond_var_cov) / d:.1f}% of the spacing"
      f" (N -> inf formula {np.sqrt(bond_var_inf) * 1e12:.2f} pm)")
print(f"   zero-point energy per atom = {zpe_per_atom / const.e * 1e3:.2f} meV"
      f" = (2/pi) hbar omega0 = {zpe_inf / const.e * 1e3:.2f} meV;"
      f" as a temperature {zpe_per_atom / kB:.0f} K")
# Kinetic and potential zero-point energies are equal (virial theorem)
kin = np.trace(cov_p) / (2 * m)
pot = 0.5 * m * np.trace(Dmat @ cov_u)
assert abs(kin / pot - 1) < 1e-10
# Position correlations decay slowly: neighbours move together in the ground state
corr = (cov_u[0, :] - cov_u[0, N // 2]) / (cov_u[0, 0] - cov_u[0, N // 2])
print(f"   ground-state correlation of displacements, normalised: r=1: {corr[1]:.3f}, r=2: {corr[2]:.3f},"
      f" r=8: {corr[8]:.3f}  (not a product state of the atoms)")

# %% [markdown]
# ## 3. Heat capacity of the chain

# %%


def einstein_cv(x):
    """C / k_B of one oscillator, x = hbar omega / k_B T."""
    x = np.asarray(x, dtype=float)
    return x**2 * np.exp(-x) / np.expm1(-x) ** 2


N_big = 4000  # a long chain, so the low-temperature law is not cut off by the lowest mode
kb_ = 2 * np.pi * np.arange(1, N_big) / N_big  # k d for the non-zero modes
w_big = 2 * omega0 * np.abs(np.sin(kb_ / 2))  # mode frequencies (rad/s)
T_grid = np.logspace(0, 3.3, 60)  # temperature (K)
C_chain = np.array([einstein_cv(hbar * w_big / (kB * T)).sum() for T in T_grid]) / N_big
C_lowT = (np.pi / 3) * kB * T_grid / (hbar * omega0)  # 1D Debye law, per atom, units of k_B
T_test = 10.0  # K; k_B T / hbar omega0 = 0.055
C_test = einstein_cv(hbar * w_big / (kB * T_test)).sum() / N_big
assert abs(C_test / ((np.pi / 3) * kB * T_test / (hbar * omega0)) - 1) < 0.02
assert abs(C_chain[-1] - 1) < 0.01
print(f"   heat capacity per atom at 10 K: {C_test:.4f} k_B; (pi/3) k_B T / hbar omega0 ="
      f" {(np.pi / 3) * kB * T_test / (hbar * omega0):.4f} k_B; at {T_grid[-1]:.0f} K: {C_chain[-1]:.3f} k_B")

# %% [markdown]
# ## 4. Diatomic chain: acoustic and optical branches

# %%
Nc = 48  # number of unit cells
m1, m2 = 24.305 * amu, 15.999 * amu  # masses of Mg and O (kg)
K2 = 100.0  # spring constant (N/m), illustrative
masses = np.tile([m1, m2], Nc)
lap2 = 2 * np.eye(2 * Nc) - np.roll(np.eye(2 * Nc), 1, axis=0) - np.roll(np.eye(2 * Nc), -1, axis=0)
Dyn2 = K2 * lap2 / np.sqrt(np.outer(masses, masses))  # mass-weighted dynamical matrix
w_di = np.sqrt(np.clip(eigh(Dyn2, eigvals_only=True), 0, None))
q = 2 * np.pi * np.arange(-Nc // 2, Nc // 2) / Nc  # k times the cell length (dimensionless)
s = K2 * (1 / m1 + 1 / m2)
root = np.sqrt(s**2 - 4 * K2**2 * np.sin(q / 2) ** 2 / (m1 * m2))
w_ac, w_op = np.sqrt(np.clip(s - root, 0, None)), np.sqrt(s + root)
assert np.allclose(np.sort(w_di), np.sort(np.concatenate([w_ac, w_op])), atol=1e-6 * np.sqrt(s))
assert abs(w_ac.max() - np.sqrt(2 * K2 / m1)) < 1e-6 * np.sqrt(s)  # zone-edge acoustic: heavy atoms move
assert abs(w_op.min() - np.sqrt(2 * K2 / m2)) < 1e-6 * np.sqrt(s)  # zone-edge optical: light atoms move
print(f"\ndiatomic chain: {2 * Nc} modes match the two-branch formula; gap between"
      f" sqrt(2K/m1) and sqrt(2K/m2): ratio {np.sqrt(m1 / m2):.3f}")

# %%
fig, axes = plt.subplots(1, 3, figsize=(15, 4.2))
ax = axes[0]
kk = np.linspace(-np.pi, np.pi, 400)
ax.plot(kk / np.pi, 2 * np.abs(np.sin(kk / 2)), "C0-", label=r"$2\omega_0\vert\sin(kd/2)\vert$")
ax.plot(k * d / np.pi, w_k / omega0, "k.", ms=5, label=f"dynamical matrix, N = {N}")
ax.plot(kk / np.pi, np.abs(kk), "--", color="0.5", lw=1, label=r"elastic continuum, $\omega = c\vert k\vert$")
ax.set_ylim(0, 2.6)
ax.set_xlabel(r"$kd/\pi$")
ax.set_ylabel(r"$\omega/\omega_0$")
ax.set_title("Monatomic chain")
ax.legend(fontsize=8, loc="upper center")

ax = axes[1]
qq = np.linspace(-np.pi, np.pi, 400)
rt = np.sqrt(s**2 - 4 * K2**2 * np.sin(qq / 2) ** 2 / (m1 * m2))
ax.plot(qq / np.pi, np.sqrt(s - rt) / 1e13, "C0-", label="acoustic")
ax.plot(qq / np.pi, np.sqrt(s + rt) / 1e13, "C3-", label="optical")
ax.plot(q / np.pi, w_ac / 1e13, "k.", ms=4)
ax.plot(q / np.pi, w_op / 1e13, "k.", ms=4)
ax.set_xlabel(r"$k \times$ cell length $/\pi$")
ax.set_ylabel(r"$\omega$ ($10^{13}$ rad/s)")
ax.set_title("Diatomic chain (Mg and O masses)")
ax.legend(fontsize=8, loc="center right")

ax = axes[2]
ax.loglog(T_grid, C_chain, "C0-", label="sum over modes")
ax.loglog(T_grid, C_lowT, "k--", lw=1, label=r"$(\pi/3)\,k_BT/\hbar\omega_0$")
ax.axhline(1.0, color="0.5", lw=0.8)
ax.set_ylim(3e-3, 2)
ax.set_xlabel("T (K)")
ax.set_ylabel(r"heat capacity per atom / $k_B$")
ax.set_title("Chain heat capacity: 1D Debye law")
ax.legend(fontsize=8)
fig.tight_layout()
fig.savefig(FIG / "phonon_dispersion.png", dpi=150, bbox_inches="tight")
plt.close(fig)

# %% [markdown]
# ## 5. Occupation numbers of macroscopic oscillators
#
# n = E / (hbar omega) with E = (1/2) M_eff omega^2 A^2 for a mode of amplitude A
# and modal mass M_eff, or n = k_B T / (hbar omega) for a mode in thermal
# equilibrium at k_B T >> hbar omega. The modal mass of 0S2 (10^24 kg, a sixth
# of the Earth's mass) and its amplitude (0.1 mm, the order observed for the
# gravest modes after a magnitude-9 earthquake) are order-of-magnitude inputs.

# %%
print("\noccupation numbers:")
T_0S2 = 3233.0  # period of the football mode 0S2 (s), about 53.9 minutes
w_0S2 = 2 * np.pi / T_0S2  # angular frequency (rad/s)
M_eff = 1e24  # modal mass (kg), order of magnitude
A = 1e-4  # surface displacement amplitude (m), order of magnitude
E_mode = 0.5 * M_eff * w_0S2**2 * A**2  # energy in the mode (J)
n_0S2 = E_mode / (hbar * w_0S2)  # number of quanta
x_zpf_0S2 = np.sqrt(hbar / (2 * M_eff * w_0S2))  # zero-point amplitude (m)
assert n_0S2 > 1e40
print(f"   0S2 after a great earthquake: hbar omega = {hbar * w_0S2:.2e} J, E = {E_mode:.1e} J,"
      f" n = {n_0S2:.1e}, 1/sqrt(n) = {1 / np.sqrt(n_0S2):.1e}, x_zpf = {x_zpf_0S2:.1e} m")
assert abs(A / x_zpf_0S2 / (2 * np.sqrt(n_0S2)) - 1) < 1e-12  # A = 2 x_zpf sqrt(n)
table = [  # label, frequency (Hz), temperature (K)
    ("0S2 in equilibrium at 300 K", 1 / T_0S2, 300.0),
    ("4.5 Hz geophone at 300 K", 4.5, 300.0),
    ("LIGO-stiffened mirror mode, 148 Hz, 300 K", 148.0, 300.0),
    ("same mode at 77 nK", 148.0, 77e-9),
    ("10.56 MHz drum at 15 mK", 10.56e6, 15e-3),
    ("6 GHz circuit at 20 mK", 6e9, 20e-3),
    ("CO stretch, 65 THz, at 300 K", 65.05e12, 300.0),
]
for label, f, T in table:
    nth = 1 / np.expm1(const.h * f / (kB * T))
    print(f"   {label:44s} n_th = {nth:.3g}")
# Whittle et al. (2021) quote 10.8 phonons at 77 nK, which is k_B T / hbar omega; the
# Bose-Einstein value at the same temperature is lower by almost exactly 1/2.
n_equip = kB * 77e-9 / (const.h * 148.0)
n_bose = 1 / np.expm1(const.h * 148.0 / (kB * 77e-9))
assert abs(n_equip - 10.8) < 0.1 and abs(n_equip - n_bose - 0.5) < 0.01
print(f"   148 Hz at 77 nK: k_B T / hbar omega = {n_equip:.2f}, Bose-Einstein n_th = {n_bose:.2f}")

# %% [markdown]
# ## 6. Entanglement in the ground state
#
# The reduced state of a subset A of oscillators in a Gaussian state is fixed by
# the covariance blocks X_A = <u u^T>_A and P_A = <p p^T>_A. Its symplectic
# eigenvalues nu_j = (2/hbar) sqrt(eig(X_A P_A)) >= 1 give the entropy
#   S = sum_j [ (nu+1)/2 ln((nu+1)/2) - (nu-1)/2 ln((nu-1)/2) ],
# i.e. each symplectic mode is a thermal state with nbar = (nu - 1)/2 (eqs. 7.3, 7.5).

# %%


def gaussian_entropy(XA, PA):
    """von Neumann entropy (nats) from covariance blocks given in units with hbar = 1."""
    nu = 2 * np.sqrt(np.clip(np.sort(eigvals(XA @ PA).real), 0.25, None))
    nu = nu[nu > 1 + 1e-12]
    return float(np.sum((nu + 1) / 2 * np.log((nu + 1) / 2) - (nu - 1) / 2 * np.log((nu - 1) / 2)))


# (a) Two coupled oscillators, units m = hbar = omega = 1, coupling K_c (x1 - x2)^2 / 2
K_c = 1.5  # coupling spring in units of m omega^2
w_plus, w_minus = 1.0, np.sqrt(1 + 2 * K_c)  # normal-mode frequencies (centre of mass, relative)
nu_exact = (w_plus + w_minus) / (2 * np.sqrt(w_plus * w_minus))  # eq. (10.8)
nb = (nu_exact - 1) / 2
S_exact = (nb + 1) * np.log(nb + 1) - nb * np.log(nb)
XA = np.array([[0.25 * (1 / w_plus + 1 / w_minus)]])  # <x1^2>
PA = np.array([[0.25 * (w_plus + w_minus)]])  # <p1^2>
assert abs(gaussian_entropy(XA, PA) - S_exact) < 1e-12
# independent check: diagonalise the two-mode Hamiltonian in a truncated Fock space
nf = 30  # Fock levels per oscillator
a1, a2 = qt.tensor(qt.destroy(nf), qt.qeye(nf)), qt.tensor(qt.qeye(nf), qt.destroy(nf))
x1, x2 = (a1 + a1.dag()) / np.sqrt(2), (a2 + a2.dag()) / np.sqrt(2)
H2 = a1.dag() * a1 + a2.dag() * a2 + 1 + 0.5 * K_c * (x1 - x2) ** 2
E0, gs = H2.groundstate()
S_fock = qt.entropy_vn(gs.ptrace(0))
assert abs(E0 - 0.5 * (w_plus + w_minus)) < 1e-8
assert abs(S_fock - S_exact) < 1e-6
print(f"\ntwo coupled oscillators (K_c = {K_c} m omega^2): E0 = {E0:.6f} hbar omega"
      f" = (omega+ + omega-)/2; symplectic eigenvalue nu = {nu_exact:.5f},"
      f" entanglement entropy = {S_exact:.5f} nats (Fock-space value {S_fock:.5f})")

# (b) Block of ell sites in a chain with an added on-site spring m omega_p^2 u_j^2 / 2,
#     so that omega_k^2 = omega_p^2 + 4 omega0^2 sin^2(kd/2); correlation length xi = d omega0/omega_p.
#     Units: hbar = m = omega0 = 1.


def block_entropy(n_sites, w_pin, ells):
    """Entropy of blocks of the given lengths in the ground state of the pinned chain."""
    kd = 2 * np.pi * np.arange(n_sites) / n_sites
    w = np.sqrt(w_pin**2 + 4 * np.sin(kd / 2) ** 2)
    x_r = np.fft.ifft(0.5 / w).real  # <u_0 u_r>
    p_r = np.fft.ifft(0.5 * w).real  # <p_0 p_r>
    return np.array([gaussian_entropy(toeplitz(x_r[:ell]), toeplitz(p_r[:ell])) for ell in ells])


ells = np.array([1, 2, 4, 8, 16, 32, 64, 128, 256])  # block lengths (sites)
pins = [0.4, 0.2, 0.1, 0.05, 0.025]  # omega_p / omega0; xi / d = 2.5, 5, 10, 20, 40
S_blocks = {wp: block_entropy(8000, wp, ells) for wp in pins}
S_sat = np.array([S_blocks[wp][-1] for wp in pins])  # block of 256 sites >> xi
for wp in pins:
    assert abs(S_blocks[wp][-1] - S_blocks[wp][-2]) < 1e-3  # saturated: independent of block size
slopes = -np.diff(S_sat) / np.diff(np.log(pins))  # d S_sat / d ln(xi)
assert abs(slopes[-1] - 1 / 3) < 0.005
print("block entropy in the pinned chain saturates once the block exceeds the correlation length:")
for wp, Sv in zip(pins, S_sat):
    print(f"   xi = {1 / wp:5.1f} d: S_sat = {Sv:.4f} nats")
print(f"   d S_sat / d ln(xi) = {np.array2string(slopes, precision=4)}  -> 1/3")

fig, axes = plt.subplots(1, 2, figsize=(10.5, 4))
ax = axes[0]
for wp in pins:
    ax.semilogx(ells, S_blocks[wp], "o-", ms=4, label=rf"$\xi = {1 / wp:.1f}\,d$")
ax.set_xlabel(r"block length $\ell$ (sites)")
ax.set_ylabel("entanglement entropy (nats)")
ax.set_title("Block entropy saturates: a 1D area law")
ax.legend(fontsize=8)
ax = axes[1]
xi = 1 / np.array(pins)
ax.semilogx(xi, S_sat, "ko", label="saturated entropy")
ax.semilogx(xi, S_sat[-1] + (np.log(xi) - np.log(xi[-1])) / 3, "C3--", label=r"slope $1/3$")
ax.set_xticks(xi)
ax.set_xticklabels([f"{v:g}" for v in xi])
ax.minorticks_off()
ax.set_xlabel(r"correlation length $\xi/d$")
ax.set_ylabel("saturated entropy (nats)")
ax.set_title(r"$S_{\rm sat}\simeq\frac{1}{3}\ln\xi$ + const as the gap closes")
ax.legend(fontsize=8)
fig.tight_layout()
fig.savefig(FIG / "chain_entanglement.png", dpi=150, bbox_inches="tight")
plt.close(fig)

print("\nAll checks passed.")
