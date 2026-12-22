"""Module 27, script 04: random states, random circuits, and the measurement-induced transition.

What the script computes
------------------------
1. The Page curve.  For Haar-random pure states of N = 12 qubits, the entropy of the first k
   qubits, averaged over samples, against Page's exact mean (README eq. 8.6)

       <S_k> = sum_{j = n+1}^{mn} 1/j - (m - 1)/(2n),   m = 2^min(k, N-k), n = 2^max(k, N-k).

2. Entanglement growth in a brickwork circuit of Haar-random two-qubit gates on L = 12 qubits
   (open chain) from a product state: the half-chain entropy grows linearly with depth (the
   "membrane" picture, README Section 8.4) and saturates at the Page value.
3. Monitored circuits.  After every layer, each qubit is measured in the Z basis with probability p.
   Late-time half-chain entropy against p for L = 8, 10, 12: for small p it grows with L
   (volume law), for large p it does not (area law).  The transition for this model is at
   p_c = 0.17(1) (Zabalo et al. 2020); sizes this small show the two phases, not a precise p_c.

Checks, each asserted: Page means; saturation of the unitary circuit at the Page value;
volume-law size dependence at p = 0.05 and area-law size independence at p = 0.5.

Conventions: qubit j is tensor axis j; entropies in nats; time counted in gate layers.
Seeded random numbers, so the output is reproducible.

Expect: all assertions pass in about 30 s; figure figures/random_circuits.png.

Run from the repository root:
  .venv/bin/python modules/27-entanglement-in-field-theory/code/04_random_circuits_page_mipt.py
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
rng = np.random.default_rng(20261221)


# %% [markdown]
# ## Tools


# %%
def haar_unitary(dim):
    """Haar-random unitary from the QR decomposition of a complex Gaussian matrix (phases fixed)."""
    z = (rng.normal(size=(dim, dim)) + 1j * rng.normal(size=(dim, dim))) / np.sqrt(2)
    q, r = np.linalg.qr(z)
    return q * (np.diag(r) / np.abs(np.diag(r)))


def entropy_cut(psi, n_qubits, k):
    """Entanglement entropy (nats) between qubits 0..k-1 and k..n-1 of a state vector."""
    p = np.linalg.svd(psi.reshape(2**k, 2 ** (n_qubits - k)), compute_uv=False) ** 2
    p = p[p > 1e-15]
    return float(-np.sum(p * np.log(p)))


def page_mean(k, n_qubits):
    """Page's exact mean entropy (nats) of k qubits of a Haar-random state of n_qubits."""
    m, n = 2 ** min(k, n_qubits - k), 2 ** max(k, n_qubits - k)
    return float(np.sum(1.0 / np.arange(n + 1, m * n + 1)) - (m - 1) / (2 * n))


def apply_gate(psi, gate, j, n_qubits):
    """Apply a 4x4 gate to qubits j, j+1 of psi (shape (2,)*n_qubits)."""
    psi = np.moveaxis(psi, (j, j + 1), (0, 1)).reshape(4, -1)
    psi = (gate @ psi).reshape((2, 2) + (2,) * (n_qubits - 2))
    return np.moveaxis(psi, (0, 1), (j, j + 1))


def measure_z(psi, j):
    """Projective Z measurement of qubit j with Born-rule outcome; returns the normalised state."""
    psi = np.moveaxis(psi, j, 0)
    p0 = float(np.sum(np.abs(psi[0]) ** 2))
    outcome = 0 if rng.random() < p0 else 1
    psi = psi.copy()
    psi[1 - outcome] = 0.0
    psi /= np.sqrt(p0 if outcome == 0 else 1.0 - p0)
    return np.moveaxis(psi, 0, j)


def run_circuit(n_qubits, depth, p_meas, record=False, n_avg=1):
    """Brickwork Haar circuit with Z measurements at rate p_meas.

    Returns the half-chain entropy after every layer if record, otherwise its mean over the
    last n_avg layers (averaging over layers removes the even/odd-layer staggering at the cut).
    """
    psi = np.zeros((2,) * n_qubits, dtype=complex)
    psi[(0,) * n_qubits] = 1.0  # product state |00...0>
    history = []
    for layer in range(depth):
        for j in range(layer % 2, n_qubits - 1, 2):
            psi = apply_gate(psi, haar_unitary(4), j, n_qubits)
        if p_meas > 0:
            for j in range(n_qubits):
                if rng.random() < p_meas:
                    psi = measure_z(psi, j)
        if record or layer >= depth - n_avg:
            history.append(entropy_cut(psi.reshape(-1), n_qubits, n_qubits // 2))
    if record:
        return np.array(history)
    return float(np.mean(history))


# %% [markdown]
# ## 1. The Page curve

# %%
N_Q = 12  # qubits
SAMPLES = 40  # Haar-random states
ks = np.arange(0, N_Q + 1)
S_samples = np.zeros((SAMPLES, len(ks)))
for s in range(SAMPLES):
    v = rng.normal(size=2**N_Q) + 1j * rng.normal(size=2**N_Q)
    v /= np.linalg.norm(v)
    S_samples[s] = [entropy_cut(v, N_Q, k) for k in ks]
S_mean = S_samples.mean(axis=0)
S_page = np.array([page_mean(k, N_Q) for k in ks])
print("1. Page curve, N = 12 qubits, 40 Haar-random states")
for k in [1, 3, 6, 9]:
    print(f"   k = {k}: sample mean {S_mean[k]:.4f}  Page {S_page[k]:.4f}  max k ln2 = {min(k, N_Q - k) * np.log(2):.4f}")
assert np.max(np.abs(S_mean - S_page)) < 0.01
print(f"   standard deviation over samples at k = 6: {S_samples[:, 6].std():.4f} nats (exponentially small in N)")

# %% [markdown]
# ## 2. Unitary circuit: growth and saturation

# %%
L_U = 12  # qubits
DEPTH = 40  # layers
RUNS = 10
growth = np.mean([run_circuit(L_U, DEPTH, 0.0, record=True) for _ in range(RUNS)], axis=0)
late = growth[-10:].mean()
print(f"\n2. Brickwork Haar circuit, L = {L_U}: late-time half-chain S = {late:.3f} nats; Page {page_mean(6, 12):.3f}")
assert abs(late - page_mean(6, 12)) < 0.1
v_e = np.polyfit(np.arange(1, 9), growth[:8], 1)[0]
print(f"   initial growth rate: {v_e:.3f} nats per layer = {v_e / np.log(2):.3f} bits per layer")

# %% [markdown]
# ## 3. Monitored circuits: volume law to area law

# %%
P_VALUES = np.array([0.0, 0.05, 0.1, 0.15, 0.2, 0.3, 0.5])  # measurement probability per qubit per layer
SIZES = [8, 10, 12]
TRIALS = {8: 200, 10: 150, 12: 100}  # circuit realisations per point
S_mon = {}
for L in SIZES:
    depth = 3 * L  # layers; long enough to reach the steady state for these sizes
    S_mon[L] = np.array([np.mean([run_circuit(L, depth, p, n_avg=L) for _ in range(TRIALS[L])]) for p in P_VALUES])
print("\n3. Monitored circuits: late-time half-chain entropy (nats)")
print("   p     " + "  ".join(f"L={L:2d}" for L in SIZES))
for i, p in enumerate(P_VALUES):
    print(f"   {p:4.2f}  " + "  ".join(f"{S_mon[L][i]:5.3f}" for L in SIZES))
i05 = int(np.where(P_VALUES == 0.05)[0][0])
i50 = int(np.where(P_VALUES == 0.5)[0][0])
assert S_mon[12][i05] - S_mon[8][i05] > 0.4, "volume law expected at p = 0.05"
assert abs(S_mon[12][i50] - S_mon[8][i50]) < 0.15, "area law expected at p = 0.5"

# %% [markdown]
# ## Figure

# %%
fig, ax = plt.subplots(1, 3, figsize=(15, 4.3))
a = ax[0]
a.plot(ks, S_mean, "o", label="40 Haar-random states")
a.plot(ks, S_page, "k-", lw=1, label="Page formula")
a.plot(ks, np.minimum(ks, N_Q - ks) * np.log(2), "k:", lw=1, label=r"$\min(k,N-k)\ln 2$")
a.set_xlabel("qubits in subsystem $k$")
a.set_ylabel("$S$ (nats)")
a.set_title("(a) Page curve, $N=12$")
a.legend(fontsize=8)

a = ax[1]
a.plot(np.arange(1, DEPTH + 1), growth, "o-", ms=3, label="brickwork Haar circuit, $L=12$")
a.axhline(page_mean(6, 12), color="r", ls="--", lw=1, label="Page value")
a.set_xlabel("circuit depth (layers)")
a.set_ylabel("half-chain $S$ (nats)")
a.set_title("(b) Linear growth, then saturation")
a.legend(fontsize=8)

a = ax[2]
for L in SIZES:
    a.plot(P_VALUES, S_mon[L], "o-", ms=4, label=f"$L={L}$")
a.axvline(0.17, color="gray", ls=":", lw=1, label="$p_c=0.17$ (large-$L$ estimate)")
a.set_xlabel("measurement probability $p$")
a.set_ylabel("late-time half-chain $S$ (nats)")
a.set_title("(c) Measurement-induced transition")
a.legend(fontsize=8)
fig.tight_layout()
fig.savefig(FIG / "random_circuits.png", dpi=150, bbox_inches="tight")
print("\nAll checks passed; figure saved to", FIG / "random_circuits.png")
