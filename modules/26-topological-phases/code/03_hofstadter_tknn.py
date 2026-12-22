# %% [markdown]
# # Module 26, script 03: the Hofstadter butterfly and the TKNN integers
#
# A square lattice in a magnetic field: Landau levels at weak field, a fractal
# spectrum at strong field, and a quantised Hall conductance in every gap.

# %%
"""Hofstadter model: spectrum, Landau-level limit, Chern numbers and the TKNN Diophantine equation.

What it computes
----------------
1. The butterfly. Spectrum of the Harper Hamiltonian (README eq. 2.4) for every
   rational flux alpha = p/q per plaquette with q <= QMAX. Checks: the spectrum is
   symmetric under E -> -E, and at alpha = 1/2 the band edges are 0 and +/- 2 sqrt(2) t.
2. The Landau-level limit. At small flux the lowest bands sit at
       E_n = -4t + 4 pi t alpha (n + 1/2) - (pi^2 alpha^2 t / 2)(2n^2 + 2n + 1)   (README eq. 2.5)
   The first term is hbar omega_c for the band-bottom effective mass hbar^2/(2 t a^2);
   the second is first-order perturbation theory in the quartic term -(t a^4/12)(kx^4 + ky^4)
   of the cosine band, using <X^4> = (3/4)(2n^2 + 2n + 1) for an oscillator level n.
3. TKNN integers. For several alpha = p/q (q odd, so no band touchings), the Chern
   number of every magnetic band by the FHS method (README eq. 1.7). The Hall
   conductance with the lowest r bands filled, sigma_xy = -(e^2/h) sum C_n (eq. 1.6),
   must equal t_r e^2/h, where t_r solves the Diophantine equation
       r = q s_r + p t_r,  |t_r| <= q/2         (README eq. 2.6)
   which is also what the Streda formula (2.7) gives from the counting of states.
4. Streda formula (2.7) on a finite L x L torus: holding the Fermi energy in a gap
   and adding flux quanta one at a time, the number of states below the gap changes
   by exactly t_r per flux quantum.

Units: energy in units of the hopping t; flux alpha = Q B a^2 / h, signed by the charge Q.

What to expect
--------------
All assertions pass in about 15 s; figures/hofstadter.png has two panels.
"""
from math import gcd
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)

T = 1.0  # hopping amplitude (energy unit)


def harper(kx, ky, p, q):
    """Bloch Hamiltonian on the magnetic unit cell of q sites along x (Landau gauge A = (0, Bx, 0)).
    Hopping along y on column m carries the Peierls phase 2 pi alpha m; the q-site cell closes
    with the Bloch phase exp(i kx q), so H is periodic in kx with period 2 pi / q."""
    alpha = p / q
    H = np.diag(-2 * T * np.cos(ky - 2 * np.pi * alpha * np.arange(q))).astype(complex)
    if q == 1:
        return H - 2 * T * np.cos(kx)
    H += np.diag(-T * np.ones(q - 1), 1) + np.diag(-T * np.ones(q - 1), -1)
    H[q - 1, 0] += -T * np.exp(1j * kx * q)
    H[0, q - 1] += -T * np.exp(-1j * kx * q)
    return H


# %% [markdown]
# ## 1. The butterfly

# %%
QMAX = 41
alphas, energies = [], []
for q in range(1, QMAX + 1):
    for p in range(0, q + 1):
        if gcd(p, q) != 1:
            continue
        # sample a few (kx, ky) to fill in each band's width
        for kx, ky in ((0.0, 0.0), (np.pi / q, np.pi / q), (0.0, np.pi / q)):
            E = np.linalg.eigvalsh(harper(kx, ky, p, q))
            alphas.append(np.full(q, p / q))
            energies.append(E)
alphas = np.concatenate(alphas)
energies = np.concatenate(energies)
print(f"butterfly: {len(energies)} eigenvalues for q <= {QMAX}")

# symmetry E -> -E for each alpha (bipartite lattice)
for p, q in ((1, 3), (2, 7), (5, 11)):
    E = np.sort(np.linalg.eigvalsh(harper(0.3, 0.7, p, q)))
    E2 = np.sort(np.linalg.eigvalsh(harper(0.3 + np.pi / q, 0.7 + np.pi, p, q)))
    assert np.allclose(E, -E2[::-1], atol=1e-12)
# alpha = 1/2: E = +/- 2t sqrt(cos^2 kx + cos^2 ky) (Dirac cones); band edges 0 and 2 sqrt(2) t
grid = np.linspace(0, 2 * np.pi, 121)
E_half = np.array([np.linalg.eigvalsh(harper(a, b, 1, 2)) for a in grid for b in grid])
print(f"alpha = 1/2: max E = {E_half.max():.6f} (expect 2 sqrt 2 = {2 * np.sqrt(2):.6f}), min |E| = {np.abs(E_half).min():.2e}")
assert abs(E_half.max() - 2 * np.sqrt(2)) < 1e-9 and np.abs(E_half).min() < 1e-9

# %% [markdown]
# ## 2. Landau levels at small flux

# %%
p_s, q_s = 1, 60
alpha_s = p_s / q_s
E_low = np.sort(np.linalg.eigvalsh(harper(0.0, 0.0, p_s, q_s)))[:4]
n_LL = np.arange(4)
E_LL = -4 * T + 4 * np.pi * T * alpha_s * (n_LL + 0.5)  # harmonic (effective-mass) approximation
dE2 = -(np.pi ** 2 * alpha_s ** 2 * T / 2) * (2 * n_LL ** 2 + 2 * n_LL + 1)  # quartic correction
print(f"alpha = 1/{q_s}: lowest band energies          {np.round(E_low, 5)}")
print(f"  -4t + 4 pi t alpha (n + 1/2):                 {np.round(E_LL, 5)}")
print(f"  plus -(pi^2 alpha^2 t/2)(2n^2+2n+1):          {np.round(E_LL + dE2, 5)}")
err = np.abs(E_low - (E_LL + dE2))
print(f"  residual |E - eq. (2.5)| = {err} (third order in alpha)")
assert np.all(err < 0.2 * np.abs(dE2)) and err[0] < 1e-5

# %% [markdown]
# ## 3. Chern numbers of the magnetic bands and the Diophantine equation

# %%
def band_cherns(p, q, n=24):
    """FHS Chern number of each of the q bands on the magnetic Brillouin zone
    kx in [0, 2pi/q), ky in [0, 2pi)."""
    kxs = np.arange(n) * 2 * np.pi / q / n
    kys = np.arange(n) * 2 * np.pi / n
    V = np.empty((n, n, q, q), dtype=complex)
    for i, kx in enumerate(kxs):
        for j, ky in enumerate(kys):
            V[i, j] = np.linalg.eigh(harper(kx, ky, p, q))[1]
    C = np.empty(q)
    for b in range(q):
        u = V[:, :, :, b]
        l1 = np.einsum("ijk,ijk->ij", u.conj(), np.roll(u, -1, 0))
        l2 = np.einsum("ijk,ijk->ij", u.conj(), np.roll(u, -1, 1))
        F = -np.angle(l1 * np.roll(l2, -1, 0) * np.roll(l1, -1, 1).conj() * l2.conj())
        C[b] = F.sum() / (2 * np.pi)
    return C


def diophantine_t(p, q, r):
    """Solve r = q s + p t with |t| <= q/2 (unique for odd q)."""
    sols = [t for t in range(-(q // 2), q // 2 + 1) if (r - p * t) % q == 0]
    assert len(sols) == 1
    return sols[0]


table = []
for p, q in ((1, 3), (1, 5), (2, 5), (1, 7), (2, 7), (3, 7), (4, 9), (-1, 5)):
    C = band_cherns(p, q)
    assert np.allclose(C, np.round(C), atol=1e-8) and abs(C.sum()) < 1e-8
    sigma = -np.cumsum(np.round(C))[:-1]  # Hall conductance in units of e^2/h, gaps r = 1..q-1
    t_r = np.array([diophantine_t(p, q, r) for r in range(1, q)])
    table.append((p, q, np.round(C).astype(int), sigma.astype(int), t_r))
    print(f"alpha = {p}/{q}: band Chern numbers {np.round(C).astype(int)}; sigma_xy(gap r) = {sigma.astype(int)}; Diophantine t_r = {t_r}")
    assert np.array_equal(sigma.astype(int), t_r)

# %% [markdown]
# ## 4. Streda formula on a finite torus: count states while varying the field

# %%
def torus_hamiltonian(L, n_phi):
    """Real-space Hofstadter Hamiltonian on an L x L torus threaded by n_phi flux quanta
    (alpha = n_phi / L^2). Landau gauge; the x-hops across the seam carry the phase that
    makes every plaquette, including those on the seam, enclose the same flux.
    H[i, j] is the amplitude to hop from site j to site i."""
    alpha = n_phi / L ** 2
    idx = lambda x, y: (x % L) * L + (y % L)
    H = np.zeros((L * L, L * L), dtype=complex)
    for x in range(L):
        for y in range(L):
            H[idx(x, y + 1), idx(x, y)] = -T * np.exp(2j * np.pi * alpha * x)  # hop +y on column x
            seam = np.exp(-2j * np.pi * alpha * L * y) if x == L - 1 else 1.0
            H[idx(x + 1, y), idx(x, y)] = -T * seam  # hop +x
    H = H + H.conj().T
    # every plaquette must enclose the same flux 2 pi alpha
    fl = []
    for x in range(L):
        for y in range(L):
            a_, b_, c_, d_ = idx(x, y), idx(x + 1, y), idx(x + 1, y + 1), idx(x, y + 1)
            fl.append(np.angle(H[b_, a_] * H[c_, b_] * H[d_, c_] * H[a_, d_] / T ** 4))
    assert np.allclose(np.exp(1j * np.array(fl)), np.exp(2j * np.pi * alpha), atol=1e-10)
    return H


for L, (p0, q0), r in ((30, (1, 3), 1), (28, (2, 7), 1), (28, (2, 7), 3)):
    n0 = p0 * L * L // q0
    E0 = np.linalg.eigvalsh(torus_hamiltonian(L, n0))
    n_below_gap = r * L * L // q0
    E_gap = 0.5 * (E0[n_below_gap - 1] + E0[n_below_gap])  # middle of gap r
    n_phis = np.arange(n0 - 4, n0 + 5)
    counts = np.array([np.sum(np.linalg.eigvalsh(torus_hamiltonian(L, n)) < E_gap) for n in n_phis])
    slope = np.polyfit(n_phis, counts, 1)[0]
    t_r = diophantine_t(p0, q0, r)
    print(f"Streda, {L}x{L} torus near alpha = {p0}/{q0}, gap r = {r}: d N_states / d N_phi = {slope:+.4f}, "
          f"Diophantine t_r = {t_r:+d}")
    assert abs(slope - t_r) < 1e-9

# %% [markdown]
# ## Figure

# %%
fig, ax = plt.subplots(1, 2, figsize=(13, 6), gridspec_kw={"width_ratios": [1.3, 1]})
ax[0].plot(alphas, energies, ",", color="k", alpha=0.6)
ax[0].plot(alphas, energies, ".", ms=0.6, color="k")
aa = np.linspace(0.002, 0.08, 100)
for n in range(4):
    ax[0].plot(aa, -4 * T + 4 * np.pi * T * aa * (n + 0.5) - np.pi ** 2 * aa ** 2 * T / 2 * (2 * n * n + 2 * n + 1), "-", color="tab:red", lw=0.8)
ax[0].set(xlabel=r"flux per plaquette $\alpha = QBa^2/h$", ylabel="energy / t", xlim=(0, 1), ylim=(-4.2, 4.2),
          title=f"Hofstadter butterfly ($q \\leq {QMAX}$); red: Landau levels (2.5)")

# Hall conductance versus Fermi energy at alpha = 1/7 (TKNN staircase)
p, q = 1, 7
row = [r for r in table if r[:2] == (p, q)][0]
Eb = np.array([np.linalg.eigvalsh(harper(a_, b_, p, q)) for a_ in np.linspace(0, 2 * np.pi / q, 21)
               for b_ in np.linspace(0, 2 * np.pi, 21)])
lo, hi = Eb.min(axis=0), Eb.max(axis=0)
for b_ in range(q):
    ax[1].axvspan(lo[b_], hi[b_], color="0.8")
    ax[1].text(0.5 * (lo[b_] + hi[b_]), -4.6, f"{row[2][b_]:+d}", ha="center", fontsize=9)
edges = [-4.2] + [0.5 * (hi[r - 1] + lo[r]) for r in range(1, q)] + [4.2]
levels = [0] + list(row[3]) + [0]
for r in range(q + 1):
    x0 = -4.2 if r == 0 else hi[r - 1]
    x1 = 4.2 if r == q else lo[r]
    ax[1].hlines(levels[r], x0, x1, color="tab:blue", lw=2)
ax[1].text(-4.1, -4.15, "band $C$ (below):", fontsize=9)
ax[1].set(xlabel="Fermi energy / t", ylabel=r"$\sigma_{xy}$ in gap (units of $e^2/h$)", ylim=(-5, 4), xlim=(-4.2, 4.2),
          title=r"$\alpha = 1/7$: Hall conductance in each gap (grey: bands)")
fig.tight_layout()
fig.savefig(FIG / "hofstadter.png", dpi=150, bbox_inches="tight")
print("saved figures/hofstadter.png")
