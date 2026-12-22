"""Module 27, script 03: entanglement after a quench, the light cone, and volume-law eigenstates.

What the script computes
------------------------
Part A (free fermions, exact for large systems).  A chain prepared in the Neel product state
|1010...> is released under H = -(1/2) sum_j (c_j^dag c_{j+1} + h.c.), single-particle energies
eps_k = -cos k and velocities v_k = sin k (lattice spacing a = 1, hbar = 1, max velocity 1).
The correlation matrix evolves as C(t) = U^dag C(0) U with U = exp(-i h t), and the entropy of a
block of l sites follows from Peschel's formula (README eq. 2.5).  The quasiparticle picture
(README eq. 8.3) predicts

    S(t) = int dk/2pi  s(k) min(2 |v_k| t, l),    s(k) = ln 2 for the Neel state,

that is, linear growth at rate (4 ln 2/pi) per unit time until t ~ l/2, then saturation at the
thermal (infinite-temperature) value l ln 2.

Part B (the light cone).  For this model {c_x(t), c_0^dag} = [exp(-i h t)]_{x0} = i^x J_x(t)
exactly (J = Bessel function), and the Lieb-Robinson-type bound |J_x(t)| <= (t/2)^|x| / |x|!
holds: outside the cone |x| > t the response is super-exponentially small (README eq. 5.2).

Part C (eigenstate thermalisation).  Mixed-field Ising chain of L = 12 spins,
H = sum Z_i Z_{i+1} + h_x sum X_i + h_z sum Z_i with (h_x, h_z) = (0.9045, 0.8090), a standard
non-integrable choice.  Every eigenstate is computed; the half-chain entropy of mid-spectrum
eigenstates is a volume law, within a few tenths of a nat of the Page value for a random state
(README eq. 8.6; the small deficit is the O(1) effect of energy conservation), while the ground
state obeys an area law.

Checks, each asserted: Bessel identity and the bound; quasiparticle slope and saturation;
mid-spectrum eigenstate entropies just below the Page value; ground state far below it.

Expect: all assertions pass in about 20 s; figure figures/quench_and_eth.png.

Run from the repository root:
  .venv/bin/python modules/27-entanglement-in-field-theory/code/03_quench_dynamics_and_eth.py
"""
# %%
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.special import factorial, jv

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)


def peschel_entropy(c_block):
    """Entropy (nats) of a block from its Hermitian correlation matrix."""
    nu = np.linalg.eigvalsh(c_block)
    nu = nu[(nu > 1e-14) & (nu < 1 - 1e-14)]
    return float(-np.sum(nu * np.log(nu) + (1 - nu) * np.log(1 - nu)))


# %% [markdown]
# ## Part A: Neel quench in the hopping chain

# %%
N = 600  # chain length (sites); long enough that the edges never reach the block
h1 = -0.5 * (np.eye(N, k=1) + np.eye(N, k=-1))  # one-body Hamiltonian (energy unit: 2 x hopping)
e1, v1 = np.linalg.eigh(h1)
C0 = np.diag((np.arange(N) % 2 == 0).astype(float))  # Neel: even sites filled
times = np.linspace(0, 200, 201)  # time (units of 1/energy unit, hbar = 1)
blocks = [20, 40, 80]  # block lengths l (sites)
mid = N // 2
S_t = {l: [] for l in blocks}
for t in times:
    U = (v1 * np.exp(-1j * e1 * t)) @ v1.T  # exp(-i h t)
    Ct = U.conj().T @ C0 @ U  # <c_i^dag c_j>(t) up to complex conjugation, which leaves S unchanged
    for l in blocks:
        sl = slice(mid - l // 2, mid + l // 2)
        S_t[l].append(peschel_entropy(Ct[sl, sl]))
S_t = {l: np.array(v) for l, v in S_t.items()}

kq = np.linspace(-np.pi, np.pi, 20001)[:-1]  # quadrature in k
vk = np.sin(kq)  # group velocity of mode k (sites per unit time)


def quasiparticle(t, l):
    """Quasiparticle prediction for the Neel quench: int dk/2pi ln2 min(2|v|t, l)."""
    return np.log(2) * np.mean(np.minimum(2 * np.abs(vk) * t, l))


S_qp = {l: np.array([quasiparticle(t, l) for t in times]) for l in blocks}
slope_pred = 4 * np.log(2) / np.pi  # nats per unit time
l = 80
early = (times > 5) & (times < 30)
slope_num = np.polyfit(times[early], S_t[l][early], 1)[0]
print("A. Neel quench")
print(f"   growth rate dS/dt: numerics {slope_num:.4f}, quasiparticle 4 ln2/pi = {slope_pred:.4f}")
print(f"   S(t = 200) for l = 20: {S_t[20][-1]:.3f}; thermal saturation l ln 2 = {20 * np.log(2):.3f}")
assert abs(slope_num / slope_pred - 1) < 0.03
assert abs(S_t[20][-1] / (20 * np.log(2)) - 1) < 0.03
for l in blocks:
    rel = np.max(np.abs(S_t[l] - S_qp[l])[times > 5]) / (l * np.log(2))
    print(f"   l = {l}: max |S - S_qp| / (l ln 2) for t > 5 = {rel:.3f}")
    assert rel < 0.08

# %% [markdown]
# ## Part B: light cone and Lieb-Robinson bound

# %%
x = np.arange(-60, 61)  # distance from the source site (sites)
t_lc = np.linspace(0, 50, 101)  # times
center = N // 2
resp = np.zeros((len(t_lc), len(x)))
for i, t in enumerate(t_lc):
    U = (v1 * np.exp(-1j * e1 * t)) @ v1.T
    col = U[center + x, center]
    resp[i] = np.abs(col)
    if 0 < t <= 40:  # far from the chain ends, the infinite-chain formula applies
        assert np.allclose(col, (1j) ** np.abs(x) * jv(np.abs(x), t), atol=1e-10)
bound = (t_lc[:, None] / 2.0) ** np.abs(x)[None, :] / factorial(np.abs(x))[None, :]
assert np.all(resp <= bound + 1e-12)
print("\nB. {c_x(t), c_0^dag} = i^|x| J_|x|(t) verified, and |J_x(t)| <= (t/2)^|x|/|x|! everywhere on the grid")
outside = resp[:, :][np.abs(x)[None, :] > 1.5 * t_lc[:, None] + 10]
print(f"   largest response outside |x| = 1.5 t + 10: {outside.max():.2e}")

# %% [markdown]
# ## Part C: eigenstate thermalisation in a non-integrable chain

# %%
L = 12  # number of spins
HX, HZ = 0.9045, 0.8090  # transverse and longitudinal fields (units of the Ising coupling)
dim = 2**L
states = np.arange(dim)
spins = 1 - 2 * ((states[:, None] >> np.arange(L)[None, :]) & 1)  # Z eigenvalues, site j = bit j
diag = (spins[:, :-1] * spins[:, 1:]).sum(axis=1) + HZ * spins.sum(axis=1)
H = np.diag(diag.astype(float))
for j in range(L):
    H[states ^ (1 << j), states] += HX
E, V = np.linalg.eigh(H)


def half_chain_entropy(vec):
    """Entanglement entropy (nats) between sites 0..L/2-1 and L/2..L-1."""
    m = vec.reshape(2 ** (L // 2), 2 ** (L // 2))  # rows: high bits (sites L/2..L-1)
    p = np.linalg.svd(m, compute_uv=False) ** 2
    p = p[p > 1e-15]
    return float(-np.sum(p * np.log(p)))


S_eig = np.array([half_chain_entropy(V[:, n]) for n in range(dim)])
m_half = 2 ** (L // 2)
page = sum(1.0 / k for k in range(m_half + 1, m_half * m_half + 1)) - (m_half - 1) / (2 * m_half)
middle = np.abs(np.arange(dim) - dim / 2) < 0.05 * dim
print(f"\nC. Mixed-field Ising, L = {L}: ground-state half-chain entropy {S_eig[0]:.3f} nats")
print(f"   mean over the middle 10% of the spectrum: {S_eig[middle].mean():.3f} nats;"
      f" Page value for 6|6 qubits: {page:.3f} nats; maximum 6 ln2 = {6 * np.log(2):.3f}")
assert S_eig[0] < 0.5
# Energy conservation lowers mid-spectrum eigenstate entropies below the Page value of a fully
# random state by an O(1) amount at the half cut (Vidmar and Rigol 2017); the volume law itself is
# what is tested here.
print(f"   deficit relative to Page: {page - S_eig[middle].mean():.3f} nats")
assert 0.0 < page - S_eig[middle].mean() < 0.4
assert S_eig[middle].mean() > 8 * S_eig[0]

# %% [markdown]
# ## Figure

# %%
fig, ax = plt.subplots(1, 3, figsize=(15, 4.3))
a = ax[0]
for l, col in zip(blocks, ["C0", "C1", "C2"]):
    a.plot(times, S_t[l], color=col, lw=2, label=f"$l={l}$ exact")
    a.plot(times, S_qp[l], "k--", lw=1)
a.plot([], [], "k--", lw=1, label="quasiparticle picture")
a.set_xlabel("time $t$ (units of $\\hbar/2J$, $J$ = hopping; $v_{\\max}=1$)")
a.set_ylabel("$S_A(t)$ (nats)")
a.set_title("(a) Neel quench: linear growth, then saturation at $l\\ln 2$")
a.legend(fontsize=8)

a = ax[1]
im = a.pcolormesh(x, t_lc, np.log10(resp + 1e-30), vmin=-12, vmax=0, shading="auto", cmap="viridis")
a.plot(x, np.abs(x), "w--", lw=1)
a.set_ylim(0, 50)
a.set_xlabel("distance $x$ (sites)")
a.set_ylabel("time $t$")
a.set_title(r"(b) $\log_{10}|\{c_x(t),c_0^\dagger\}|$; dashed: $|x|=v_{\max}t$")
fig.colorbar(im, ax=a)

a = ax[2]
a.plot(E / L, S_eig, ".", ms=2, alpha=0.5, label="eigenstates")
a.axhline(page, color="r", ls="--", lw=1, label=f"Page value {page:.2f}")
a.axhline(6 * np.log(2), color="k", ls=":", lw=1, label="$6\\ln 2$")
a.set_xlabel("energy per spin $E/L$")
a.set_ylabel("half-chain $S$ (nats)")
a.set_title("(c) Non-integrable chain, $L=12$: volume-law eigenstates")
a.legend(fontsize=8, loc="lower center")
fig.tight_layout()
fig.savefig(FIG / "quench_and_eth.png", dpi=150, bbox_inches="tight")
print("\nAll checks passed; figure saved to", FIG / "quench_and_eth.png")
