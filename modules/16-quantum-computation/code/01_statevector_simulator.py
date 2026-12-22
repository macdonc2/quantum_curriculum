"""Module 16, script 01: a statevector simulator from scratch; QFT, phase estimation, order finding.

What the script does
--------------------
1. Implements an n-qubit statevector simulator in about 40 lines: the state is a rank-n tensor
   of shape (2,)*n with qubit 1 (the leftmost, most significant bit; see modules/notation.md)
   on axis 0, and a k-qubit gate is applied by contracting a 2^k x 2^k matrix into k axes.
2. Checks the gate identities of README Section 1: H Z H = X, the conjugation rules of CNOT,
   CNOT with control and target exchanged by Hadamards, and the standard decomposition of the
   Toffoli gate into H, CNOT and seven T gates (a non-Clifford gate from the Clifford + T set).
3. Checks T-gate teleportation from a magic state (README Section 10.8) for both outcomes.
4. Runs Deutsch-Jozsa on n = 4 input qubits (README Section 3): one query separates constant
   from balanced functions with certainty.
5. Builds the quantum Fourier transform from Hadamards and controlled phases and checks it
   against the matrix exp(2 pi i j k / N) / sqrt(N) of eq. (4.1), which is sqrt(N) times
   numpy's *inverse* FFT; checks the product form of eq. (4.2) for every basis state (so the
   QFT of a basis state is unentangled) and the gate count n + n(n-1)/2 + floor(n/2).
6. Phase estimation (README Section 4.2): simulates the circuit for a phase that is not a t-bit
   fraction and compares the outcome distribution with the kernel of eq. (4.4); checks the
   bound P(best) >= 4/pi^2 and the "extra qubits" bound of eq. (4.5).
7. Order finding and factoring (README Section 5): simulates Shor's algorithm for N = 15 (a = 7)
   and N = 21 (a = 2) with the modular exponentiation done as controlled permutations, compares
   the measured distribution with the exact one, runs the continued-fraction post-processing on
   sampled outcomes, and recovers the factors.

Units: everything is dimensionless. Phases are in turns (phi in [0,1) means exp(2 pi i phi)).

Expect: every assertion passes; figure figures/qft_phase_estimation_shor.png with three panels.
"""
# %%
from fractions import Fraction
from math import gcd, pi
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)

rng = np.random.default_rng(1994)  # seeded generator (1994: Shor's algorithm)

# %% [markdown]
# ## 1. The simulator
#
# A state of n qubits is stored as a complex tensor `psi[b1, b2, ..., bn]`, the amplitude of
# |b1 b2 ... bn>.  Applying a k-qubit gate U to qubits (q1..qk) is one tensor contraction.

# %%
I2 = np.eye(2, dtype=complex)  # identity
X = np.array([[0, 1], [1, 0]], dtype=complex)  # Pauli X (bit flip)
Y = np.array([[0, -1j], [1j, 0]], dtype=complex)  # Pauli Y
Z = np.array([[1, 0], [0, -1]], dtype=complex)  # Pauli Z (phase flip)
H = np.array([[1, 1], [1, -1]], dtype=complex) / np.sqrt(2)  # Hadamard
S = np.diag([1, 1j]).astype(complex)  # phase gate, S = sqrt(Z)
T = np.diag([1, np.exp(1j * pi / 4)])  # T gate, T = sqrt(S), the non-Clifford gate


def zero_state(n):
    """|00...0> on n qubits as a tensor of shape (2,)*n."""
    psi = np.zeros((2,) * n, dtype=complex)
    psi[(0,) * n] = 1.0
    return psi


def apply(psi, U, qubits):
    """Apply the 2^k x 2^k matrix U to the listed qubits (0-based; qubit 0 is the leftmost)."""
    k = len(qubits)
    Ut = np.asarray(U, dtype=complex).reshape((2,) * (2 * k))  # (out_1..out_k, in_1..in_k)
    psi = np.tensordot(Ut, psi, axes=(list(range(k, 2 * k)), list(qubits)))
    return np.moveaxis(psi, list(range(k)), list(qubits))  # put the output axes back in place


def controlled(U):
    """Matrix of controlled-U with the control as the first (most significant) qubit."""
    d = U.shape[0]
    CU = np.eye(2 * d, dtype=complex)
    CU[d:, d:] = U
    return CU


def phase_gate(turns):
    """diag(1, exp(2 pi i turns)); turns is the phase in units of 2 pi (dimensionless)."""
    return np.diag([1.0, np.exp(2j * pi * turns)])


def probabilities(psi, qubits):
    """Marginal outcome distribution of a computational-basis measurement of `qubits`."""
    n = psi.ndim
    other = tuple(q for q in range(n) if q not in qubits)
    p = np.sum(np.abs(psi) ** 2, axis=other)  # axes left are `qubits` in increasing order
    order = np.argsort(np.argsort(qubits))  # reorder if `qubits` was not sorted
    return np.transpose(p, order).reshape(-1)


def unitary_of(circuit, n):
    """Full 2^n x 2^n matrix of a function circuit(psi) -> psi, built column by column."""
    N = 2**n
    Umat = np.zeros((N, N), dtype=complex)
    for j in range(N):
        e = np.zeros(N, dtype=complex)
        e[j] = 1.0
        Umat[:, j] = circuit(e.reshape((2,) * n)).reshape(-1)
    return Umat


CNOT = controlled(X)  # control = first listed qubit, target = second
CZ = controlled(Z)
SWAP = np.eye(4, dtype=complex)[[0, 2, 1, 3]]
TOFFOLI = controlled(CNOT)  # controls = first two listed qubits

# Bell and GHZ states as a first test
psi = apply(apply(zero_state(2), H, [0]), CNOT, [0, 1])
assert np.allclose(psi.reshape(-1), np.array([1, 0, 0, 1]) / np.sqrt(2))
psi = apply(zero_state(5), H, [0])
for q in range(1, 5):
    psi = apply(psi, CNOT, [0, q])
ghz = np.zeros(32)
ghz[[0, 31]] = 1 / np.sqrt(2)
assert np.allclose(psi.reshape(-1), ghz)
print("1. simulator: Bell and 5-qubit GHZ states prepared correctly")

# %% [markdown]
# ## 2. Gate identities and a non-Clifford gate from Clifford + T

# %%
assert np.allclose(H @ Z @ H, X) and np.allclose(H @ X @ H, Z)
assert np.allclose(S @ X @ S.conj().T, Y) and np.allclose(T @ T, S) and np.allclose(S @ S, Z)
kron = np.kron
# CNOT conjugation: X on the control spreads to the target, Z on the target spreads to the control
assert np.allclose(CNOT @ kron(X, I2) @ CNOT, kron(X, X))
assert np.allclose(CNOT @ kron(I2, Z) @ CNOT, kron(Z, Z))
assert np.allclose(CNOT @ kron(I2, X) @ CNOT, kron(I2, X))
assert np.allclose(CNOT @ kron(Z, I2) @ CNOT, kron(Z, I2))
# Hadamards exchange control and target
CNOT_rev = SWAP @ CNOT @ SWAP
assert np.allclose(kron(H, H) @ CNOT @ kron(H, H), CNOT_rev)
assert np.allclose(kron(I2, H) @ CNOT @ kron(I2, H), CZ)


def toffoli_from_clifford_t(psi):
    """Toffoli on qubits (a, b; t) = (0, 1; 2) from 2 H, 6 CNOT and 7 T or T-dagger gates."""
    a, b, t = 0, 1, 2
    Td = T.conj().T
    psi = apply(psi, H, [t])
    psi = apply(psi, CNOT, [b, t])
    psi = apply(psi, Td, [t])
    psi = apply(psi, CNOT, [a, t])
    psi = apply(psi, T, [t])
    psi = apply(psi, CNOT, [b, t])
    psi = apply(psi, Td, [t])
    psi = apply(psi, CNOT, [a, t])
    psi = apply(psi, T, [b])
    psi = apply(psi, T, [t])
    psi = apply(psi, H, [t])
    psi = apply(psi, CNOT, [a, b])
    psi = apply(psi, T, [a])
    psi = apply(psi, Td, [b])
    psi = apply(psi, CNOT, [a, b])
    return psi


assert np.allclose(unitary_of(toffoli_from_clifford_t, 3), TOFFOLI)
print("2. gate identities hold; Toffoli = circuit of H, CNOT and seven T gates (exact)")

# %% [markdown]
# ## 3. T gate by teleportation from a magic state
#
# Data qubit |psi>, ancilla |T> = T|+>.  CNOT (data controls ancilla), measure the ancilla in Z.
# Outcome 0 leaves T|psi>; outcome 1 leaves T^dagger|psi>, repaired by the Clifford gate S.

# %%
amp = rng.normal(size=2) + 1j * rng.normal(size=2)
amp /= np.linalg.norm(amp)  # random data state a|0> + b|1>
magic = T @ H @ np.array([1, 0], dtype=complex)  # |T> = (|0> + e^{i pi/4}|1>)/sqrt(2)
psi = np.kron(amp, magic).reshape(2, 2)
psi = apply(psi, CNOT, [0, 1])
target = T @ amp
for outcome in (0, 1):
    post = psi[:, outcome].copy()  # project the ancilla onto |outcome>
    prob = np.vdot(post, post).real  # probability of this outcome
    post /= np.sqrt(prob)
    if outcome == 1:
        post = S @ post  # Clifford correction
    overlap = abs(np.vdot(target, post))  # equality up to a global phase
    assert abs(prob - 0.5) < 1e-12 and abs(overlap - 1) < 1e-12
print("3. magic-state teleportation implements T for both outcomes (each with probability 1/2)")

# %% [markdown]
# ## 4. Deutsch-Jozsa

# %%


def deutsch_jozsa(f_table):
    """Return P(all-zero outcome) for the function with truth table f_table (length 2^n)."""
    n = int(np.log2(len(f_table)))
    psi = zero_state(n)
    for q in range(n):
        psi = apply(psi, H, [q])
    psi = psi * ((-1.0) ** np.asarray(f_table)).reshape((2,) * n)  # phase oracle (-1)^f(x)
    for q in range(n):
        psi = apply(psi, H, [q])
    return abs(psi[(0,) * n]) ** 2


n_dj = 4  # number of input qubits
const0 = np.zeros(2**n_dj, dtype=int)
const1 = np.ones(2**n_dj, dtype=int)
balanced = rng.permutation(np.repeat([0, 1], 2 ** (n_dj - 1)))  # a random balanced function
parity = np.array([bin(x & 0b1011).count("1") % 2 for x in range(2**n_dj)])  # f(x) = s.x
assert abs(deutsch_jozsa(const0) - 1) < 1e-12 and abs(deutsch_jozsa(const1) - 1) < 1e-12
assert deutsch_jozsa(balanced) < 1e-12 and deutsch_jozsa(parity) < 1e-12
print("4. Deutsch-Jozsa: P(00..0) = 1 for constant f, 0 for balanced f, with one query")

# %% [markdown]
# ## 5. The quantum Fourier transform as a circuit

# %%


def qft(psi, qubits, inverse=False):
    """QFT (eq. 4.1) on the listed qubits, most significant first, as H + controlled phases + swaps."""
    m = len(qubits)
    ops = []
    for i in range(m):
        ops.append((H, [qubits[i]]))
        for j in range(i + 1, m):
            # controlled phase 2 pi / 2^(j-i+1) between qubit j (control) and qubit i (target)
            ops.append((controlled(phase_gate(1 / 2 ** (j - i + 1))), [qubits[j], qubits[i]]))
    for i in range(m // 2):
        ops.append((SWAP, [qubits[i], qubits[m - 1 - i]]))
    qft.n_gates = len(ops)  # gates in the circuit just built (dimensionless count)
    if inverse:
        ops = [(U.conj().T, q) for U, q in reversed(ops)]
    for U, q in ops:
        psi = apply(psi, U, q)
    return psi


n_q = 5  # qubits in the QFT test
N_q = 2**n_q
F_circuit = unitary_of(lambda s: qft(s, list(range(n_q))), n_q)
jj, kk = np.meshgrid(np.arange(N_q), np.arange(N_q), indexing="ij")
F_exact = np.exp(2j * pi * jj * kk / N_q) / np.sqrt(N_q)  # eq. (4.1)
assert np.allclose(F_circuit, F_exact)
vec = rng.normal(size=N_q) + 1j * rng.normal(size=N_q)
assert np.allclose(F_exact @ vec, np.sqrt(N_q) * np.fft.ifft(vec))  # QFT = sqrt(N) * numpy ifft
# product form, eq. (4.2): F|j> = tensor product over l = 1..n of (|0> + e^{2 pi i j / 2^l}|1>)/sqrt(2)
for j in range(N_q):
    factors = [np.array([1.0, np.exp(2j * pi * j / 2**l)]) / np.sqrt(2) for l in range(1, n_q + 1)]
    product_state = factors[0]
    for f in factors[1:]:
        product_state = np.kron(product_state, f)  # qubit l = 1 leftmost (most significant)
    assert np.allclose(F_circuit[:, j], product_state, atol=1e-12)
n_gates = n_q + n_q * (n_q - 1) // 2 + n_q // 2  # H gates + controlled phases + swaps
assert qft.n_gates == n_gates  # the circuit really has that many gates
print(f"5. QFT on {n_q} qubits: circuit of {n_gates} gates equals exp(2 pi i jk/N)/sqrt(N)")

# %% [markdown]
# ## 6. Phase estimation

# %%


def kernel(phi, t):
    """Eq. (4.4): P(m) = sin^2(pi T d) / (T^2 sin^2(pi d)), d = phi - m/T, T = 2^t."""
    Tdim = 2**t
    d = phi - np.arange(Tdim) / Tdim
    num, den = np.sin(pi * Tdim * d) ** 2, (Tdim * np.sin(pi * d)) ** 2
    return np.where(den < 1e-30, 1.0, num / np.maximum(den, 1e-30))


def phase_estimation(phi, t):
    """Simulate phase estimation of U = diag(1, e^{2 pi i phi}) on its eigenstate |1>."""
    psi = zero_state(t + 1)
    psi = apply(psi, X, [t])  # eigenstate |1> of U on the last qubit
    for q in range(t):
        psi = apply(psi, H, [q])
    for q in range(t):
        power = 2 ** (t - 1 - q)  # qubit q is bit of weight 2^(t-1-q) of the counter k
        psi = apply(psi, controlled(phase_gate(phi * power)), [q, t])  # controlled-U^(2^j)
    psi = qft(psi, list(range(t)), inverse=True)
    return probabilities(psi, list(range(t)))


t_pe = 6  # counting qubits
phi_true = 0.3183  # eigenphase in turns; not a 6-bit fraction
p_sim = phase_estimation(phi_true, t_pe)
p_th = kernel(phi_true, t_pe)
assert np.allclose(p_sim, p_th, atol=1e-12)
m_best = int(np.argmax(p_sim))
assert m_best == round(phi_true * 2**t_pe) and p_sim[m_best] >= 4 / pi**2
print(f"6. phase estimation, t = {t_pe}: simulated distribution matches eq. (4.4); "
      f"P(best m = {m_best}) = {p_sim[m_best]:.4f} >= 4/pi^2 = {4 / pi**2:.4f}")

# exactly representable phase -> deterministic
assert abs(phase_estimation(13 / 64, t_pe)[13] - 1) < 1e-12

# worst case over phi of P(best) and the extra-qubit bound of eq. (4.5)
n_bits = 4  # bits of accuracy wanted
extra = np.arange(1, 7)  # extra counting qubits
phis = np.linspace(0, 1, 2001, endpoint=False) + 1e-4  # scan of eigenphases
worst = []
for pe in extra:
    t = n_bits + pe
    Tdim = 2**t
    fail = 0.0
    for ph in phis:
        p = kernel(ph, t)
        m = np.arange(Tdim)
        dist = np.abs(((m / Tdim - ph + 0.5) % 1.0) - 0.5)  # circular distance in turns
        fail = max(fail, p[dist > 2.0**-n_bits].sum())
    worst.append(fail)
worst = np.array(worst)
bound = 1 / (2 * (2.0**extra - 2).clip(min=1e-9))  # eq. (4.5); vacuous for one extra qubit
assert np.all(worst[1:] <= bound[1:] + 1e-12)
print("   failure probability for 4-bit accuracy with p extra qubits (worst phi) vs bound:")
for pe, w, b in zip(extra, worst, bound):
    print(f"     p = {pe}: {w:.4f}   bound 1/(2(2^p - 2)) = {b if pe > 1 else float('inf'):.4f}")

# %% [markdown]
# ## 7. Order finding and Shor's algorithm for N = 15 and N = 21

# %%


def order(a, N):
    """Multiplicative order of a modulo N by brute force (for checking)."""
    r, y = 1, a % N
    while y != 1:
        y = (y * a) % N
        r += 1
    return r


def shor_distribution(a, N, t):
    """Simulate order finding: t counting qubits, n work qubits; returns P(m), m = 0..2^t-1."""
    n = int(np.ceil(np.log2(N)))  # work-register qubits
    psi = zero_state(t + n)
    psi = apply(psi, X, [t + n - 1])  # work register |1>
    for q in range(t):
        psi = apply(psi, H, [q])
    for q in range(t):
        mult = pow(a, 2 ** (t - 1 - q), N)  # this control bit multiplies by a^(2^j) mod N
        perm = np.arange(2**n)
        perm[:N] = (np.arange(N) * mult) % N  # y -> mult*y mod N for y < N, identity otherwise
        U = np.zeros((2**n, 2**n))
        U[perm, np.arange(2**n)] = 1.0  # permutation matrix (unitary because gcd(mult, N) = 1)
        psi = apply(psi, controlled(U), [q] + list(range(t, t + n)))
    psi = qft(psi, list(range(t)), inverse=True)
    return probabilities(psi, list(range(t)))


def shor_exact(r, t):
    """Exact outcome distribution for order r: sum over the r residue classes of the counter."""
    Tdim = 2**t
    m = np.arange(Tdim)
    p = np.zeros(Tdim)
    for b in range(r):
        x = np.arange(b, Tdim, r)  # counter values with a^x = a^b
        amp = np.exp(-2j * pi * np.outer(m, x) / Tdim).sum(axis=1) / Tdim
        p += np.abs(amp) ** 2
    return p


def postprocess(m, t, a, N):
    """Continued fractions: best fraction s/r to m/2^t with r < N; return r if a^r = 1 mod N."""
    m = int(m)
    if m == 0:
        return None
    r = Fraction(m, 2**t).limit_denominator(N - 1).denominator
    return r if pow(a, r, N) == 1 else None


results = {}
for N_f, a_f in ((15, 7), (21, 2)):
    n_f = int(np.ceil(np.log2(N_f)))
    t_f = 2 * n_f + 1  # counting qubits, so that 2^t > 2 N^2
    r_true = order(a_f, N_f)
    p_sim = shor_distribution(a_f, N_f, t_f)
    p_ex = shor_exact(r_true, t_f)
    assert np.allclose(p_sim, p_ex, atol=1e-10)
    # exact success probability of one run of the post-processing
    good = np.array([postprocess(m, t_f, a_f, N_f) == r_true for m in range(2**t_f)])
    p_success = p_ex[good].sum()
    shots = 2000  # simulated runs
    samples = rng.choice(2**t_f, size=shots, p=p_sim / p_sim.sum())
    hits = np.mean([postprocess(m, t_f, a_f, N_f) == r_true for m in samples])
    sigma = np.sqrt(p_success * (1 - p_success) / shots)
    assert abs(hits - p_success) < 4 * sigma + 1e-9
    # Euler-phi estimate: s/r is in lowest terms for phi(r) of the r values of s
    phi_r = sum(1 for s in range(r_true) if gcd(s, r_true) == 1)
    f1, f2 = gcd(pow(a_f, r_true // 2, N_f) - 1, N_f), gcd(pow(a_f, r_true // 2, N_f) + 1, N_f)
    assert r_true % 2 == 0 and f1 * f2 == N_f and 1 < f1 < N_f
    results[N_f] = (a_f, t_f, r_true, p_sim, p_success, hits)
    print(f"7. N = {N_f}, a = {a_f}: {t_f}+{n_f} qubits, order r = {r_true}; "
          f"P(one run gives r) = {p_success:.4f} (phi(r)/r = {phi_r / r_true:.4f}), "
          f"sampled {hits:.4f}; factors {f1} x {f2}")

# N = 15: r = 4 divides 2^t, so the four peaks are exact
p15 = results[15][3]
T15 = len(p15)
assert np.allclose(p15[[0, T15 // 4, T15 // 2, 3 * T15 // 4]], 0.25)

# %% [markdown]
# ## Figure

# %%
fig, ax = plt.subplots(1, 3, figsize=(15, 4.2))

m = np.arange(2**t_pe)
ax[0].bar(m, phase_estimation(phi_true, t_pe), width=0.8, color="tab:blue", label="simulated circuit")
ax[0].plot(m, kernel(phi_true, t_pe), "k.", ms=5, label="eq. (4.4)")
ax[0].axvline(phi_true * 2**t_pe, color="tab:red", ls="--", lw=1, label=r"$2^t\varphi$")
ax[0].set_xlim(8, 33)
ax[0].set_xlabel("measured integer $m$")
ax[0].set_ylabel("probability")
ax[0].set_title(rf"Phase estimation, $t={t_pe}$, $\varphi={phi_true}$")
ax[0].legend(fontsize=8)

ax[1].semilogy(extra, worst, "o-", color="tab:blue", label="worst case over $\\varphi$ (computed)")
ax[1].semilogy(extra[1:], bound[1:], "k--", label=r"bound $1/[2(2^p-2)]$, eq. (4.5)")
ax[1].set_xlabel("extra counting qubits $p$")
ax[1].set_ylabel(r"P(error $> 2^{-4}$)")
ax[1].set_title("Cost of confidence in phase estimation")
ax[1].legend(fontsize=8)

a21, t21, r21, p21, ps21, _ = results[21]
ax[2].plot(np.arange(2**t21), p21, color="tab:blue", lw=0.8)
for s in range(r21):
    ax[2].axvline(s * 2**t21 / r21, color="tab:red", ls=":", lw=0.8)
ax[2].set_xlabel("measured integer $m$")
ax[2].set_ylabel("probability")
ax[2].set_title(rf"Order finding, $N=21$, $a=2$: peaks at $m=2^{{{t21}}}s/{r21}$")

fig.tight_layout()
fig.savefig(FIG / "qft_phase_estimation_shor.png", dpi=150, bbox_inches="tight")
plt.close(fig)
print("figure saved: figures/qft_phase_estimation_shor.png")
