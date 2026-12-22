"""Truncated Fock-space operators, Hermite functions, and the CO molecule.

What this script computes
-------------------------
1. Matrices of the ladder operators a, a^dagger in a number basis truncated at
   N levels (README eqs. 2.2, 2.6), and the single place where the truncation
   violates the algebra: [a, a^dagger] = 1 fails in the last diagonal entry.
2. Matrix elements checked against closed forms: <n|X^2|n> = 2n + 1 and
   <n|X^4|n> = 6n^2 + 6n + 3, with X = a + a^dagger = x / x_zpf (README eq. 2.7),
   the selection rule n -> n +- 1 for X (eq. 2.8), and the virial theorem.
3. Hermite functions psi_n(x) (README eq. 3.3) built by the recurrence (3.4),
   checked for orthonormality, parity and node count, against a finite-difference solution of the
   Schrodinger equation, against the ladder action in the position
   representation, and as eigenfunctions of the Fourier transform with
   eigenvalue (-i)^n (README eq. 3.5).
4. A real system: the vibrational levels of 12C16O from a Morse potential
   diagonalised in the truncated oscillator basis, compared with the exact
   Morse formula and with the observed fundamental band origin.

What to expect
--------------
All assertions pass; two figures are written to ../figures/:
  ho_eigenfunctions.png   psi_n for n = 0..4 and |psi_30|^2 against the
                          classical turning-point density
  co_morse_levels.png     harmonic and Morse levels of CO, and the convergence
                          of the truncated-basis calculation

Run from the repository root:
  .venv/bin/python modules/04-harmonic-oscillator/code/01_fock_space_operators.py
"""

# %%
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import constants as const
from scipy.linalg import eigh, eigh_tridiagonal, expm

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)

# %% [markdown]
# ## 1. Ladder operators in a truncated number basis
#
# In the basis |0>, |1>, ..., |N-1> the annihilation operator has the single
# non-zero superdiagonal <n-1|a|n> = sqrt(n). Truncation makes a a^dagger wrong
# in the last diagonal entry only: the state |N-1> has nowhere to be raised to.

# %%
N = 60  # number of Fock states kept (dimensionless)


def destroy(n_levels: int) -> np.ndarray:
    """Annihilation operator in the truncated number basis (dimensionless)."""
    return np.diag(np.sqrt(np.arange(1, n_levels)), k=1)


a = destroy(N)  # annihilation operator (dimensionless)
ad = a.T.copy()  # creation operator (real matrix, so transpose = adjoint)
num = ad @ a  # number operator a^dagger a (dimensionless)

comm = a @ ad - ad @ a  # should be the identity
expected = np.eye(N)
expected[-1, -1] = -(N - 1)  # the truncation artefact
assert np.allclose(comm, expected, atol=1e-12)
print(f"[a, a^dag] = 1 on levels 0..{N-2}; last diagonal entry = {comm[-1, -1]:.1f}"
      f" (truncation artefact, expected {-(N - 1)})")
print(f"Tr[a, a^dag] = {np.trace(comm):.2e}  (a commutator of finite matrices is traceless,"
      " so [a, a^dag] = 1 has no finite-dimensional representation)")
assert abs(np.trace(comm)) < 1e-9

# Dimensionless quadratures: X = x / x_zpf, P = p / p_zpf, with [X, P] = 2i.
X = a + ad  # position in units of x_zpf
P = -1j * (a - ad)  # momentum in units of p_zpf
H = (X @ X + P @ P).real / 4.0  # H / (hbar omega) = a^dag a + 1/2
levels = np.diag(H)
assert np.allclose(levels[:-1], np.arange(N - 1) + 0.5, atol=1e-12)
print("H/(hbar omega) built from X and P: diagonal = n + 1/2 for n <= N-2;"
      f" last entry {levels[-1]:.1f} instead of {N - 0.5:.1f}")

# %% [markdown]
# ## 2. Matrix elements against closed forms
#
# Powers of X computed by matrix multiplication are exact only for rows far
# enough from the truncation edge: X^k is exact in rows n <= N - 1 - k.

# %%
n_arr = np.arange(N)  # level index n
X2 = X @ X
X4 = X2 @ X2
n_safe = N - 5  # rows unaffected by truncation for X^4
assert np.allclose(np.diag(X2)[:n_safe], 2 * n_arr[:n_safe] + 1)
assert np.allclose(np.diag(X4)[:n_safe], 6 * n_arr[:n_safe] ** 2 + 6 * n_arr[:n_safe] + 3)
print("<n|X^2|n> = 2n+1 and <n|X^4|n> = 6n^2+6n+3 verified for n <", n_safe)

# Uncertainty product in number state n: Delta x Delta p = (n + 1/2) hbar,
# i.e. sqrt(<X^2><P^2>) = 2n + 1 in zpf units.
P2 = (P @ P).real
prod = np.sqrt(np.diag(X2) * np.diag(P2))[:n_safe]
assert np.allclose(prod, 2 * n_arr[:n_safe] + 1)
print("Delta x Delta p = (n + 1/2) hbar verified")

# Selection rule (2.8): X connects only adjacent levels, with <n+1|X|n> = sqrt(n+1);
# hence <n|X|n> = 0 and <n|X^3|n> = 0 (odd powers change n by an odd number).
assert np.allclose(np.diag(X, k=1), np.sqrt(n_arr[1:]))
assert np.count_nonzero(np.abs(X - np.diag(np.diag(X, 1), 1) - np.diag(np.diag(X, -1), -1)) > 0) == 0
assert np.allclose(np.diag(X2 @ X)[:n_safe], 0.0)
# Virial theorem: kinetic and potential energies each average to half of E_n
assert np.allclose(np.diag(P2)[:n_safe] / 4, (n_arr[:n_safe] + 0.5) / 2)
print("<n'|X|n> non-zero only for n' = n +- 1; <n|X^3|n> = 0; <T> = <V> = E_n / 2 verified")

# %% [markdown]
# ## 3. Hermite functions
#
# With q = x / ell and ell = sqrt(hbar / m omega) = sqrt(2) x_zpf, the
# normalised eigenfunctions obey the three-term recurrence
#   psi_{n+1}(q) = sqrt(2/(n+1)) q psi_n(q) - sqrt(n/(n+1)) psi_{n-1}(q),
# which is the statement X|n> = sqrt(n)|n-1> + sqrt(n+1)|n+1> in the position
# representation. It is numerically stable where H_n(q) itself would overflow.

# %%


def hermite_functions(n_max: int, q: np.ndarray) -> np.ndarray:
    """Return psi_n(q) for n = 0..n_max as an array of shape (n_max+1, len(q)).

    q is the dimensionless coordinate x / ell; the functions are normalised so
    that the integral of psi_n^2 over q is 1.
    """
    psi = np.zeros((n_max + 1, q.size))
    psi[0] = np.pi ** -0.25 * np.exp(-q**2 / 2)
    if n_max >= 1:
        psi[1] = np.sqrt(2.0) * q * psi[0]
    for n in range(1, n_max):
        psi[n + 1] = np.sqrt(2.0 / (n + 1)) * q * psi[n] - np.sqrt(n / (n + 1)) * psi[n - 1]
    return psi


M = 4096  # number of grid points
q = np.linspace(-16.0, 16.0, M, endpoint=False)  # x / ell (dimensionless)
dq = q[1] - q[0]  # grid spacing (dimensionless)
n_max = 40
psi = hermite_functions(n_max, q)

gram = psi @ psi.T * dq  # overlap matrix <m|n>
assert np.allclose(gram, np.eye(n_max + 1), atol=1e-10)
print(f"Hermite functions orthonormal to {np.abs(gram - np.eye(n_max + 1)).max():.1e}")

# psi_n has parity (-1)^n and exactly n nodes, all between the classical turning points.
# The grid is symmetric about q = 0 apart from its first point, so reverse psi[:, 1:].
for n in (0, 1, 2, 5, 12, 30):
    assert np.allclose(psi[n, 1:][::-1], (-1) ** n * psi[n, 1:], atol=1e-12)
    core = np.abs(q) < np.sqrt(2 * n + 1)  # classically allowed region
    vals = psi[n, core]
    vals = vals[np.abs(vals) > 1e-12]  # drop the grid point q = 0, where odd psi_n vanish exactly
    nodes = np.count_nonzero(np.diff(np.sign(vals)) != 0)
    assert nodes == n, (n, nodes)
print("psi_n has parity (-1)^n and n nodes inside the turning points (n = 0, 1, 2, 5, 12, 30)")

# (a) Finite-difference Schrodinger equation: -(1/2) psi'' + (1/2) q^2 psi = eps psi,
#     eps = E / (hbar omega). Second-order stencil, so the error is O(dq^2).
diag = 1.0 / dq**2 + 0.5 * q**2
off = -0.5 / dq**2 * np.ones(M - 1)
eps_fd = eigh_tridiagonal(diag, off, select="i", select_range=(0, 9))[0]
eps_exact = np.arange(10) + 0.5
err_fd = np.abs(eps_fd - eps_exact).max()
assert err_fd < 2e-3
print(f"finite-difference levels vs n + 1/2: max error {err_fd:.2e} (O(dq^2), dq = {dq:.4f})")

# (b) Ladder action in the position representation:
#     a = (q + d/dq)/sqrt(2), so a psi_n = sqrt(n) psi_{n-1}. Spectral derivative.
k_grid = 2 * np.pi * np.fft.fftfreq(M, d=dq)  # conjugate variable (dimensionless)
for n in (1, 7, 25):
    dpsi = np.fft.ifft(1j * k_grid * np.fft.fft(psi[n])).real
    lowered = (q * psi[n] + dpsi) / np.sqrt(2.0)
    assert np.allclose(lowered, np.sqrt(n) * psi[n - 1], atol=1e-9)
print("a psi_n = sqrt(n) psi_{n-1} verified on the grid for n = 1, 7, 25")

# (c) Fourier transform: psi_n is an eigenfunction with eigenvalue (-i)^n.
#     Continuous FT with the symmetric convention, evaluated by direct quadrature.
kk = np.linspace(-6, 6, 241)  # dimensionless momentum p ell / hbar
kernel = np.exp(-1j * np.outer(kk, q)) * dq / np.sqrt(2 * np.pi)
for n in range(8):
    ft = kernel @ psi[n]
    target = (-1j) ** n * hermite_functions(n, kk)[n]
    assert np.allclose(ft, target, atol=1e-10)
print("Fourier transform of psi_n equals (-i)^n psi_n for n = 0..7")

# %%
fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))
ax = axes[0]
qq = np.linspace(-5, 5, 800)
pp = hermite_functions(4, qq)
ax.plot(qq, 0.5 * qq**2, color="0.6", lw=1)
for n in range(5):
    ax.axhline(n + 0.5, color="0.85", lw=0.8)
    ax.plot(qq, n + 0.5 + 0.45 * pp[n], lw=1.6, label=f"n = {n}")
ax.set_ylim(0, 5.3)
ax.set_xlabel(r"$x/\ell$,  $\ell=\sqrt{\hbar/m\omega}$")
ax.set_ylabel(r"$E/\hbar\omega$  (wavefunctions offset to their levels)")
ax.set_title("Hermite functions in the parabolic well")
ax.legend(fontsize=8, loc="upper center", ncol=5)

ax = axes[1]
n_big = 30
qq = np.linspace(-9.5, 9.5, 4000)
dens = hermite_functions(n_big, qq)[n_big] ** 2  # quantum probability density per unit q
q_turn = np.sqrt(2 * n_big + 1)  # classical turning point in units of ell
inside = np.abs(qq) < q_turn
classical = np.zeros_like(qq)
classical[inside] = 1.0 / (np.pi * np.sqrt(q_turn**2 - qq[inside] ** 2))
ax.plot(qq, dens, lw=1.0, label=r"$\vert\psi_{30}\vert^2$")
ax.plot(qq[inside], classical[inside], "k--", lw=1.4, label="classical dwell-time density")
ax.axvline(q_turn, color="0.6", lw=0.8)
ax.axvline(-q_turn, color="0.6", lw=0.8)
ax.set_ylim(0, 0.35)
ax.set_xlabel(r"$x/\ell$")
ax.set_ylabel(r"probability density $\times\,\ell$")
ax.set_title("n = 30: local average tends to the classical density")
ax.legend(fontsize=8)
fig.tight_layout()
fig.savefig(FIG / "ho_eigenfunctions.png", dpi=150, bbox_inches="tight")
plt.close(fig)

# Coarse-grained quantum density equals the classical one away from turning points.
window = np.abs(qq) < 0.6 * q_turn
ratio = dens[window].mean() / classical[window].mean()
assert abs(ratio - 1) < 0.02
print(f"n = 30: mean quantum / mean classical density in the central 60% = {ratio:.4f}")

# %% [markdown]
# ## 4. A real oscillator: vibrational levels of 12C16O
#
# Spectroscopic constants (NIST Chemistry WebBook, Huber and Herzberg):
# omega_e = 2169.81358 cm^-1, omega_e x_e = 13.28831 cm^-1. A Morse potential
#   V(x) = D_e (1 - exp(-beta x))^2,  x = r - r_e,
# with D_e = omega_e^2 / (4 omega_e x_e) and beta = sqrt(k_f / 2 D_e) reproduces
# exactly the two-term level formula G(v) = omega_e (v+1/2) - omega_e x_e (v+1/2)^2.
# In the oscillator basis beta x = sqrt(x_e) X with x_e = omega_e x_e / omega_e,
# so the potential is a function of the matrix X and can be exponentiated.

# %%
m_C = 12.0 * const.atomic_mass  # mass of 12C (kg)
m_O = 15.9949146 * const.atomic_mass  # mass of 16O (kg)
mu = m_C * m_O / (m_C + m_O)  # reduced mass (kg)
we = 2169.81358  # harmonic wavenumber omega_e (cm^-1)
wexe = 13.28831  # anharmonicity omega_e x_e (cm^-1)
omega = 2 * np.pi * const.c * we * 100.0  # angular frequency (rad/s)
k_f = mu * omega**2  # force constant (N/m)
x_zpf = np.sqrt(const.hbar / (2 * mu * omega))  # zero-point amplitude (m)
De = we**2 / (4 * wexe)  # Morse well depth (cm^-1)
xe = wexe / we  # dimensionless anharmonicity constant
beta = np.sqrt(k_f / (2 * De * 100 * const.h * const.c))  # Morse range parameter (1/m)
assert np.isclose(beta * x_zpf, np.sqrt(xe), rtol=1e-12)

print(f"\nCO: reduced mass = {mu / const.atomic_mass:.4f} u, force constant = {k_f:.1f} N/m")
print(f"    hbar omega = {const.hbar * omega / const.e:.4f} eV, x_zpf = {x_zpf * 1e12:.3f} pm,"
      f" Morse D_e = {De:.0f} cm^-1 = {De * 100 * const.h * const.c / const.e:.2f} eV")


def morse_levels(n_basis: int, n_levels: int = 6) -> np.ndarray:
    """Lowest Morse eigenvalues (cm^-1) from an n_basis-dimensional Fock basis."""
    a_ = destroy(n_basis)
    X_ = a_ + a_.T  # x / x_zpf
    P_ = -1j * (a_ - a_.T)  # p / p_zpf
    kinetic = we * (P_ @ P_).real / 4.0  # p^2 / 2 mu in cm^-1
    e1 = expm(-np.sqrt(xe) * X_)  # exp(-beta x)
    potential = De * (np.eye(n_basis) - 2 * e1 + e1 @ e1)
    return eigh(kinetic + potential, eigvals_only=True)[:n_levels]


v = np.arange(6)  # vibrational quantum number
G_exact = we * (v + 0.5) - wexe * (v + 0.5) ** 2  # exact Morse term values (cm^-1)
basis_sizes = [10, 15, 20, 30, 40, 60, 90]
errors = []
for nb in basis_sizes:
    errors.append(np.abs(morse_levels(nb) - G_exact).max())
    print(f"    basis {nb:3d}: max error in G(0..5) = {errors[-1]:.3e} cm^-1")
G_num = morse_levels(90)
assert np.allclose(G_num, G_exact, atol=1e-6)

fundamental = G_num[1] - G_num[0]  # 0 -> 1 band origin (cm^-1)
overtone = G_num[2] - G_num[0]  # 0 -> 2 band origin (cm^-1)
obs_fund = 2143.27  # observed band origin of the CO fundamental (cm^-1)
assert abs(fundamental - (we - 2 * wexe)) < 1e-6
assert abs(fundamental - obs_fund) < 0.1
print(f"    fundamental: computed {fundamental:.2f} cm^-1, observed {obs_fund} cm^-1,"
      f" harmonic {we:.2f} cm^-1")
print(f"    first overtone: computed {overtone:.2f} cm^-1 (harmonic would give {2 * we:.2f})")
print(f"    zero-point energy: {G_num[0]:.2f} cm^-1 = "
      f"{G_num[0] * 100 * const.h * const.c / const.e:.4f} eV")

# %%
fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))
ax = axes[0]
r = np.linspace(-0.35e-10, 0.9e-10, 600)  # displacement from equilibrium (m)
ax.plot(r * 1e12, De * (1 - np.exp(-beta * r)) ** 2, "k", lw=1.4, label="Morse")
ax.plot(r * 1e12, 0.5 * k_f * r**2 / (100 * const.h * const.c), "--", color="0.5",
        label="harmonic")
vv = np.arange(12)
for vi in vv:
    ax.axhline(we * (vi + 0.5) - wexe * (vi + 0.5) ** 2, xmin=0.3, xmax=0.62, color="C0", lw=0.9)
    ax.axhline(we * (vi + 0.5), xmin=0.66, xmax=0.98, color="C3", lw=0.9)
ax.set_ylim(0, 26000)
ax.set_xlabel(r"$r-r_e$ (pm)")
ax.set_ylabel(r"energy / $hc$ (cm$^{-1}$)")
ax.set_title(r"$^{12}$C$^{16}$O: Morse (blue) and harmonic (red) levels")
ax.legend(fontsize=8, loc="upper left")

ax = axes[1]
ax.semilogy(basis_sizes, errors, "o-")
ax.set_xlabel("Fock-basis dimension N")
ax.set_ylabel(r"max error in $G(0)\ldots G(5)$ (cm$^{-1}$)")
ax.set_title("Convergence of the truncated-basis diagonalisation")
ax.grid(alpha=0.3, which="both")
fig.tight_layout()
fig.savefig(FIG / "co_morse_levels.png", dpi=150, bbox_inches="tight")
plt.close(fig)

print("\nAll checks passed.")
