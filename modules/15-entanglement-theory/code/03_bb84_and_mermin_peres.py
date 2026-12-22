"""Module 15, script 03: BB84 with an intercept-resend eavesdropper; the Mermin-Peres square.

What the script does
--------------------
Part A: quantum key distribution (README Section 9)
1. Simulates BB84 qubit by qubit: Alice prepares one of four states, an eavesdropper intercepts
   a fraction f of them, measures each in a random basis (Z or X) and resends her result, and Bob
   measures in a random basis.  Checks the sifting ratio 1/2 and the error rate Q = f/4
   (eq. 9.1) within statistical error, and Eve's information f/2 bit per sifted bit.
2. Repeats with Eve measuring in the intermediate (Breidbart) basis: same Q = f/4, different
   information.  Eve's mutual information with Alice's bit is estimated from the simulated
   joint distribution and compared with 1 - h(cos^2(pi/8)) = 0.399 bit.
3. Evaluates the asymptotic key rate r = 1 - 2 h(Q) (eq. 9.3), finds its zero Q = 11.0 %, and the
   device-independent rate of eq. (9.4) for Werner-state correlations, whose zero is Q = 7.1 %
   (CHSH value S = 2.42).
4. Runs a small end-to-end example: error estimation on a sample, error correction charged at
   the Shannon limit (modelled, not implemented), then privacy amplification by a random binary
   matrix (a two-universal hash).  Checks the key-length bookkeeping against 1 - 2 h(Q), and
   checks the hash itself: a guess of the reconciled key that is wrong in a single bit gives a
   final key that disagrees in about half of its bits.

Part B: contextuality (README Section 7)
5. Builds the nine observables of the Mermin-Peres square (eq. 7.1), checks that each row and
   column is a commuting triple, that the row products are +1, +1, +1 and the column products
   +1, +1, -1 as operator identities, and that therefore <chi> = 6 in every state (eq. 7.2).
6. Enumerates all 2^9 noncontextual value assignments: none satisfies more than five of the six
   constraints, so chi <= 4.
7. Magic-square game: the quantum strategy with two shared Bell pairs wins every round; the best
   deterministic classical strategy wins 8 rounds out of 9 (exhaustive search).

Units: dimensionless; rates in secret bits per sifted bit.

Expect: every assertion passes; figure figures/bb84_mermin_peres.png with three panels.
"""
# %%
from itertools import product
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import brentq

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)

rng = np.random.default_rng(1984)  # seeded generator


def h2(x):
    """Binary entropy in bits."""
    x = np.clip(np.asarray(x, dtype=float), 1e-300, 1 - 1e-16)
    return -(x * np.log2(x) + (1 - x) * np.log2(1 - x))


# %% [markdown]
# ## A1. BB84 with intercept-resend
#
# A qubit state is stored as a real 2-vector (all BB84 and Breidbart states are real).
# Basis angle t means the basis {(cos t, sin t), (-sin t, cos t)}: t = 0 is Z, t = pi/4 is X.

# %%
def prepare(angle, bit):
    """State number `bit` of the basis at angle `angle` (arrays of equal length)."""
    a = angle + bit * np.pi / 2
    return np.stack([np.cos(a), np.sin(a)], axis=1)


def measure(states, angle):
    """Projective measurement in the basis at `angle`; returns outcomes (0/1) sampled with the
    Born rule and the post-measurement states."""
    b0 = np.stack([np.cos(angle), np.sin(angle)], axis=1)  # outcome-0 basis vector
    p0 = np.einsum("ij,ij->i", states, b0) ** 2  # Born probability of outcome 0
    out = (rng.random(len(states)) >= p0).astype(int)
    return out, prepare(angle, out)


def bb84(n, f, eve="random"):
    """Run n rounds with interception probability f.  Returns a dict of sifted data.
    eve = "random": Eve measures in Z or X at random;  eve = "breidbart": at angle pi/8."""
    a_basis = rng.integers(0, 2, n)  # Alice's basis: 0 = Z, 1 = X
    a_bit = rng.integers(0, 2, n)  # Alice's raw bit
    states = prepare(a_basis * np.pi / 4, a_bit)

    hit = rng.random(n) < f  # rounds Eve intercepts
    if eve == "random":
        e_basis = rng.integers(0, 2, n)
        e_angle = e_basis * np.pi / 4
    else:
        e_basis = np.full(n, -1)
        e_angle = np.full(n, np.pi / 8)
    e_bit, resent = measure(states, e_angle)
    states = np.where(hit[:, None], resent, states)

    b_basis = rng.integers(0, 2, n)  # Bob's basis
    b_bit, _ = measure(states, b_basis * np.pi / 4)

    sift = a_basis == b_basis  # kept after public comparison of bases
    return dict(a=a_bit[sift], b=b_bit[sift], e=e_bit[sift], hit=hit[sift],
                e_right=(e_basis == a_basis)[sift], sift_frac=sift.mean())


n_rounds = 400_000  # qubits sent per value of f
fs = np.linspace(0, 1, 11)  # interception fractions
qber_sim, qber_err, info_eve_sim = [], [], []
for f in fs:
    d = bb84(n_rounds, f)
    n_s = len(d["a"])
    Q = (d["a"] != d["b"]).mean()
    sigma = np.sqrt(max(Q * (1 - Q), 1e-12) / n_s)  # binomial standard error
    assert abs(d["sift_frac"] - 0.5) < 5 / np.sqrt(n_rounds)
    assert abs(Q - f / 4) < 5 * sigma + 1e-9, (f, Q)
    # After the bases are announced Eve knows which of her results are certain: those in rounds
    # she intercepted with the right basis.  They must agree with Alice's bit.
    known = d["hit"] & d["e_right"]
    assert np.all(d["e"][known] == d["a"][known])
    assert abs(known.mean() - f / 2) < 5 / np.sqrt(n_s)
    qber_sim.append(Q)
    qber_err.append(sigma)
    info_eve_sim.append(known.mean())  # bits per sifted bit that Eve knows with certainty
qber_sim, qber_err, info_eve_sim = map(np.array, (qber_sim, qber_err, info_eve_sim))
print("BB84 intercept-resend: f, Q_sim, f/4")
for f, Q in zip(fs, qber_sim):
    print(f"   {f:.1f}  {Q:.4f}  {f / 4:.4f}")

# Breidbart basis: same disturbance, Eve guesses each bit correctly with probability cos^2(pi/8)
d = bb84(n_rounds, 1.0, eve="breidbart")
Q_br = (d["a"] != d["b"]).mean()
p_guess = (d["e"] == d["a"]).mean()
assert abs(Q_br - 0.25) < 5e-3
assert abs(p_guess - np.cos(np.pi / 8) ** 2) < 5e-3
I_breidbart = 1 - float(h2(np.cos(np.pi / 8) ** 2))  # Shannon information per sifted bit
# the same quantity from the simulated joint distribution of (Alice's bit, Eve's outcome)
joint = np.array([[np.mean((d["a"] == i) & (d["e"] == j)) for j in (0, 1)] for i in (0, 1)])
marg_a, marg_e = joint.sum(axis=1), joint.sum(axis=0)  # marginal distributions
I_breidbart_sim = float((joint * np.log2(joint / np.outer(marg_a, marg_e))).sum())  # bits
assert abs(I_breidbart_sim - I_breidbart) < 0.01, (I_breidbart_sim, I_breidbart)
print(f"Breidbart attack (f=1): Q = {Q_br:.4f}; Eve guesses right with prob {p_guess:.4f} "
      f"(cos^2(pi/8) = {np.cos(np.pi / 8) ** 2:.4f}); I(A:E) = {I_breidbart_sim:.4f} bit simulated, "
      f"{I_breidbart:.4f} bit analytic, against 0.5 bit for the Z/X attack")

# %% [markdown]
# ## A2. Key rates and thresholds

# %%
def rate_bb84(Q):
    """Asymptotic secret fraction of BB84 against general attacks (eq. 9.3)."""
    return 1 - 2 * h2(Q)


Q_c = brentq(rate_bb84, 1e-6, 0.4)  # zero of 1 - 2 h(Q)
assert abs(Q_c - 0.1100) < 5e-5
print(f"BB84 threshold: 1 - 2h(Q) = 0 at Q = {Q_c:.5f}")

# Against intercept-resend alone, the Csiszar-Korner rate I(A:B) - I(A:E) = 1 - h(f/4) - f/2
f_ck = brentq(lambda f: 1 - h2(f / 4) - f / 2, 0.01, 1.0)
print(f"against Z/X intercept-resend only, I(A:B) = I(A:E) at f = {f_ck:.4f} (Q = {f_ck / 4:.4f})")
assert rate_bb84(0.25) < 0  # full interception is always detected: no key


def rate_di(Q, S):
    """Device-independent secret fraction (eq. 9.4), collective attacks, one-way reconciliation."""
    S = np.asarray(S, dtype=float)
    chi = h2((1 + np.sqrt(np.maximum((S / 2) ** 2 - 1, 0))) / 2)  # bound on Eve's Holevo quantity
    return 1 - h2(Q) - chi


def werner_S(Q):
    """CHSH value of a Werner state whose key basis has error rate Q:  p = 1 - 2Q, S = 2 sqrt(2) p."""
    return 2 * np.sqrt(2) * (1 - 2 * Q)


Q_di = brentq(lambda Q: rate_di(Q, werner_S(Q)), 1e-6, 0.14)
S_di = werner_S(Q_di)
assert abs(Q_di - 0.071) < 1e-3 and abs(S_di - 2.42) < 0.01
assert abs(rate_di(0.0, 2 * np.sqrt(2)) - 1) < 1e-9  # maximal violation: one secret bit per pair
assert abs(rate_di(0.0, 2.0)) < 1e-9  # no violation: Eve may know everything
print(f"DI-QKD threshold for Werner correlations: Q = {Q_di:.4f}, S = {S_di:.4f}, "
      f"visibility p = {1 - 2 * Q_di:.4f}")

# Worked example 2: the Micius 2017 entanglement-distribution numbers
S_micius = 2.37  # measured CHSH value (Yin et al. 2017)
p_micius = S_micius / (2 * np.sqrt(2))  # Werner visibility with that CHSH value
Q_micius = (1 - p_micius) / 2
F_micius = (1 + 3 * p_micius) / 4
C_micius = (3 * p_micius - 1) / 2
EF_micius = float(h2((1 + np.sqrt(1 - C_micius**2)) / 2))
EN_micius = np.log2((3 * p_micius + 1) / 2)
print(f"Micius 2017 as a Werner state: p = {p_micius:.4f}, F = {F_micius:.4f}, Q = {Q_micius:.4f}, "
      f"C = {C_micius:.4f}, E_F = {EF_micius:.4f}, E_N = {EN_micius:.4f}, "
      f"r_BB84 = {rate_bb84(Q_micius):.4f}, r_DI = {float(rate_di(Q_micius, S_micius)):.4f}, "
      f"hashing = {1 - (float(h2(F_micius)) + (1 - F_micius) * np.log2(3)):.4f}")

# %% [markdown]
# ## A3. A small end-to-end run: estimate, reconcile, amplify

# %%
f_attack = 0.2  # Eve intercepts 20 % of the qubits
d = bb84(200_000, f_attack)
a_key, b_key = d["a"], d["b"]
n_s = len(a_key)
test = rng.random(n_s) < 0.2  # 20 % of the sifted key is revealed to estimate Q
Q_est = (a_key[test] != b_key[test]).mean()
a_key, b_key = a_key[~test], b_key[~test]
n_k = len(a_key)
# Error correction is modelled, not implemented: Bob is told the error positions, and the
# cost is charged at the Shannon limit n h(Q) bits (real codes leak 5-20 % more).
leak_ec = int(np.ceil(n_k * h2(Q_est)))
b_key = a_key.copy()
# Privacy amplification: the final key is a random binary matrix times the reconciled key.
ell = int(np.floor(n_k * (1 - h2(Q_est)) - leak_ec))  # asymptotic length n(1 - 2h(Q))
m_demo = 256  # only this many output bits are actually hashed, to keep the demo fast
H = rng.integers(0, 2, size=(m_demo, n_k), dtype=np.uint8)  # two-universal hash
key_A = (H @ a_key.astype(np.uint8)) % 2
key_B = (H @ b_key.astype(np.uint8)) % 2
assert np.array_equal(key_A, key_B)  # holds by construction: reconciliation is modelled as perfect
# What the hash is for: a candidate key that differs from the reconciled key in ONE position
# (a near-perfect guess by Eve) is mapped to a final key that differs in about half its bits.
guess = a_key.copy()
guess[rng.integers(n_k)] ^= 1  # flip one bit of the reconciled key
key_guess = (H @ guess.astype(np.uint8)) % 2
frac_diff = float((key_guess != key_A).mean())  # expected 1/2, binomial std 1/(2 sqrt(m_demo)) = 0.031
assert abs(frac_diff - 0.5) < 5 * 0.5 / np.sqrt(m_demo), frac_diff
assert abs(Q_est - f_attack / 4) < 0.005
assert abs(ell / n_k - rate_bb84(f_attack / 4)) < 0.03
assert abs(key_A.mean() - 0.5) < 0.15  # output bits look balanced
print(f"end-to-end: sent 200000, sifted {n_s}, estimated Q = {Q_est:.4f}, "
      f"reconciled {n_k} bits, secret length {ell} bits ({ell / n_k:.3f} per sifted bit; "
      f"1 - 2h(0.05) = {rate_bb84(0.05):.3f}); one wrong bit before hashing changes "
      f"{frac_diff:.2f} of the final key bits")

# %% [markdown]
# ## B1. The Mermin-Peres square

# %%
I2 = np.eye(2, dtype=complex)
X = np.array([[0, 1], [1, 0]], dtype=complex)
Y = np.array([[0, -1j], [1j, 0]], dtype=complex)
Z = np.array([[1, 0], [0, -1]], dtype=complex)
k = np.kron
square = [[k(X, I2), k(I2, X), k(X, X)],
          [k(I2, Z), k(Z, I2), k(Z, Z)],
          [k(X, Z), k(Z, X), k(Y, Y)]]  # eq. (7.1)
I4 = np.eye(4)

for A in (o for row in square for o in row):
    assert np.allclose(A, A.conj().T) and np.allclose(A @ A, I4)  # Hermitian, eigenvalues +-1


def commute(A, B):
    return np.allclose(A @ B, B @ A)


rows = [square[r] for r in range(3)]
cols = [[square[r][c] for r in range(3)] for c in range(3)]
for triple in rows + cols:
    assert all(commute(triple[i], triple[j]) for i in range(3) for j in range(3))
row_signs = [int(round((t[0] @ t[1] @ t[2])[0, 0].real)) for t in rows]
col_signs = [int(round((t[0] @ t[1] @ t[2])[0, 0].real)) for t in cols]
for t, s in zip(rows + cols, row_signs + col_signs):
    assert np.allclose(t[0] @ t[1] @ t[2], s * I4)  # product is +-identity: state independent
assert row_signs == [1, 1, 1] and col_signs == [1, 1, -1]
print(f"Mermin-Peres square: row products {row_signs}, column products {col_signs}")

# observables in different rows AND different columns need not commute (that is the point)
assert not commute(square[0][0], square[1][1])

# chi operator of eq. (7.2): equals 6 * identity, so <chi> = 6 in every state
chi_op = sum(t[0] @ t[1] @ t[2] for t in rows) + cols[0][0] @ cols[0][1] @ cols[0][2] \
    + cols[1][0] @ cols[1][1] @ cols[1][2] - cols[2][0] @ cols[2][1] @ cols[2][2]
assert np.allclose(chi_op, 6 * I4)
psi = rng.normal(size=4) + 1j * rng.normal(size=4)
psi /= np.linalg.norm(psi)
assert abs(np.vdot(psi, chi_op @ psi).real - 6) < 1e-12

# all 512 noncontextual assignments v: 3x3 array of +-1
chi_values = []
max_satisfied = 0
for vals in product([1, -1], repeat=9):
    v = np.array(vals).reshape(3, 3)
    r_prod, c_prod = v.prod(axis=1), v.prod(axis=0)
    chi_values.append(r_prod.sum() + c_prod[0] + c_prod[1] - c_prod[2])
    satisfied = (r_prod == 1).sum() + (c_prod[:2] == 1).sum() + (c_prod[2] == -1)
    max_satisfied = max(max_satisfied, satisfied)
chi_values = np.array(chi_values)
assert max_satisfied == 5 and chi_values.max() == 4
print(f"noncontextual assignments: at most {max_satisfied} of 6 constraints, chi <= {chi_values.max()}; "
      f"quantum value 6 in every state")

# %% [markdown]
# ## B2. The magic-square game

# %%
# Qubit order: (A1, A2, B1, B2); the shared state is |Phi+>_{A1 B1} |Phi+>_{A2 B2}.
phi = np.array([1, 0, 0, 1]) / np.sqrt(2)
state = np.einsum("ab,cd->acbd", phi.reshape(2, 2), phi.reshape(2, 2)).reshape(16)
# Alice measures the three observables of her row on (A1, A2); Bob measures the TRANSPOSES of the
# three observables of his column on (B1, B2).  For |Phi+>, (A x 1)|Phi+> = (1 x A^T)|Phi+>, so
# the shared cell is perfectly correlated; the products obey the row/column rules automatically.
for r in range(3):
    for c in range(3):
        shared = np.kron(square[r][c], square[r][c].T)
        corr = np.vdot(state, shared @ state).real
        assert abs(corr - 1) < 1e-12  # P(agree) = (1 + corr)/2 = 1
print("magic-square game, quantum strategy: P(win) = 1 for all nine questions")

triples_plus = [t for t in product([1, -1], repeat=3) if np.prod(t) == 1]  # product +1
triples_minus = [t for t in product([1, -1], repeat=3) if np.prod(t) == -1]  # product -1
best = 0
for alice in product(triples_plus, repeat=3):  # Alice: one valid triple per row
    for bob in product(triples_plus, triples_plus, triples_minus):  # Bob: one per column
        wins = sum(alice[r][c] == bob[c][r] for r in range(3) for c in range(3))
        best = max(best, wins)
assert best == 8
print(f"magic-square game, best classical deterministic strategy: {best}/9 = {best / 9:.4f}")

# %% [markdown]
# ## Figure

# %%
fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.5))

ax = axes[0]
ax.errorbar(fs, qber_sim, yerr=3 * qber_err, fmt="o", ms=4, label="simulated QBER ($3\\sigma$ bars)")
ax.plot(fs, fs / 4, "k-", lw=1, label="$Q=f/4$")
ax.plot(fs, info_eve_sim, "s", ms=4, color="tab:red", label="fraction of key Eve knows")
ax.plot(fs, fs / 2, "-", lw=1, color="tab:red", label="$f/2$")
ax.axhline(Q_c, color="0.5", ls="--", lw=0.8)
ax.text(0.02, Q_c + 0.008, "abort above 11.0 %", fontsize=8)
ax.set_xlabel("fraction of qubits intercepted, $f$")
ax.set_ylabel("per sifted bit")
ax.set_title("BB84 with intercept-resend")
ax.legend(fontsize=8)

ax = axes[1]
Qs = np.linspace(1e-4, 0.16, 300)
ax.plot(100 * Qs, np.maximum(rate_bb84(Qs), 0), label="BB84 / BBM92: $1-2h(Q)$")
ax.plot(100 * Qs, np.maximum(rate_di(Qs, werner_S(Qs)), 0), label="device-independent, eq. (9.4)")
ax.plot(100 * Qs, np.maximum(1 - h2(Qs) - 4 * Qs / 2, 0), ":",
        label="vs. Z/X intercept-resend only")
ax.axvline(100 * Q_micius, color="0.5", lw=0.8)
ax.text(100 * Q_micius + 0.2, 0.9, "Micius 2017\n(Werner model)", fontsize=8, va="top")
ax.set_xlabel("quantum bit error rate $Q$ (%)")
ax.set_ylabel("secret bits per sifted bit")
ax.set_title("Asymptotic key rates")
ax.legend(fontsize=8, loc="upper right", bbox_to_anchor=(1.0, 0.72))
ax.set_ylim(0, 1)

ax = axes[2]
vals, counts = np.unique(chi_values, return_counts=True)
ax.bar(vals, counts, width=1.2, color="tab:blue", label="512 noncontextual assignments")
ax.axvline(6, color="tab:red", lw=2, label="quantum: $\\langle\\chi\\rangle=6$ (any state)")
ax.axvline(4, color="k", ls="--", lw=1, label="noncontextual bound 4")
ax.set_xlabel("$\\chi$")
ax.set_ylabel("number of assignments")
ax.set_title("Mermin-Peres square")
ax.legend(fontsize=8, loc="upper left")
ax.set_xlim(-7, 7.5)
ax.set_ylim(0, 430)

fig.tight_layout()
fig.savefig(FIG / "bb84_mermin_peres.png", dpi=150, bbox_inches="tight")
print("saved", FIG / "bb84_mermin_peres.png")
