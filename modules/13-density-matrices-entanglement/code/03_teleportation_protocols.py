"""
Module 13, script 3: teleportation simulated end to end, superdense coding,
entanglement swapping, and why cloning fails.

What it computes
----------------
1. Teleportation, README eqs. (8.1)-(8.2), as a three-qubit circuit with
   SAMPLED measurement outcomes: for 2000 Haar-random input states the
   script applies CNOT and Hadamard, draws the two classical bits from the
   Born rule, collapses the state, applies Bob's correction Z^m0 X^m1 and
   checks that Bob holds the input state (fidelity 1). It also checks that
   the four outcomes are equally likely and that Bob's state BEFORE he
   receives the bits is the maximally mixed state (no-signalling, 7.2).
2. Teleportation through a noisy resource p|Phi+><Phi+| + (1-p) 1/4: average
   fidelity (1 + p)/2, README eq. (8.3), against the classical
   measure-and-prepare limit 2/3.
3. Superdense coding, README section 8.2: two classical bits recovered with
   certainty from one transmitted qubit; Bob's reduced state before
   transmission is independent of the message.
4. Entanglement swapping, README eq. (8.4): a Bell measurement on qubits 2
   and 3 of |Phi+>_12 |Phi+>_34 leaves 1 and 4 in the matching Bell state;
   for two noisy pairs the visibilities multiply, p_out = p1 p2 (8.5).
5. Cloning, README section 7.1: the CNOT "copier" clones |0> and |1> but
   not superpositions (fidelity 1 - sin^2(theta)/2); the Buzek-Hillery
   machine reaches the optimal universal fidelity 5/6.

What to expect
--------------
All fidelities agree with the analytic values to 1e-12; outcome frequencies
are uniform within 5 standard errors. Figure: figures/teleportation.png.

Qubit order: the first qubit is leftmost (notation.md). For teleportation
the order is C (input), A (Alice's half of the pair), B (Bob's half).
Units: everything is dimensionless.
"""

# %%
from itertools import product
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import trapezoid

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)

rng = np.random.default_rng(1993)  # seeded: deterministic output
TOL = 1e-12  # tolerance for algebraic identities (dimensionless)

I2 = np.eye(2, dtype=complex)
X = np.array([[0, 1], [1, 0]], dtype=complex)
Y = np.array([[0, -1j], [1j, 0]], dtype=complex)
Z = np.array([[1, 0], [0, -1]], dtype=complex)
H = np.array([[1, 1], [1, -1]], dtype=complex) / np.sqrt(2)  # Hadamard gate
CNOT = np.array([[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 0, 1], [0, 0, 1, 0]], dtype=complex)  # control first

# Bell basis, README eq. (2.4); basis order |00>, |01>, |10>, |11>
PHI_P = np.array([1, 0, 0, 1], dtype=complex) / np.sqrt(2)
PHI_M = np.array([1, 0, 0, -1], dtype=complex) / np.sqrt(2)
PSI_P = np.array([0, 1, 1, 0], dtype=complex) / np.sqrt(2)
PSI_M = np.array([0, 1, -1, 0], dtype=complex) / np.sqrt(2)
BELL = {"Phi+": PHI_P, "Phi-": PHI_M, "Psi+": PSI_P, "Psi-": PSI_M}


def kron(*ops):
    """Tensor product of any number of matrices, first factor leftmost."""
    out = np.array([[1.0 + 0j]])
    for op in ops:
        out = np.kron(out, op)
    return out


def haar_qubit():
    """Haar-random normalised qubit state (2-vector, dimensionless)."""
    z = rng.normal(size=2) + 1j * rng.normal(size=2)
    return z / np.linalg.norm(z)


def proj(v):
    """Projector |v><v| onto a normalised vector v."""
    return np.outer(v, v.conj())


# %% [markdown]
# ## 1. Teleportation with sampled outcomes

# %%
U_alice = kron(H, I2, I2) @ kron(CNOT, I2)  # CNOT(C -> A) then Hadamard on C

# The circuit is a Bell measurement: it maps Phi+, Phi-, Psi+, Psi- on (C, A) to the
# computational states m0 m1 = 00, 10, 01, 11 (README section 8.1, step 1).
U_bell = kron(H, I2) @ CNOT  # the two-qubit part of U_alice
for bits, bell in (((0, 0), PHI_P), ((1, 0), PHI_M), ((0, 1), PSI_P), ((1, 1), PSI_M)):
    target = np.zeros(4, dtype=complex)
    target[2 * bits[0] + bits[1]] = 1.0
    assert np.allclose(U_bell @ bell, target, atol=TOL)


def teleport_once(psi):
    """One run of the protocol on input state psi (2-vector).

    Returns (m0, m1, bob_before, bob_after): the two classical bits, and
    Bob's normalised state before and after his correction.
    """
    state = np.kron(psi, PHI_P)  # |psi>_C (x) |Phi+>_AB, an 8-vector
    state = U_alice @ state
    amp = state.reshape(2, 2, 2)  # amp[m0, m1, b]
    probs = np.sum(np.abs(amp) ** 2, axis=2).ravel()  # p(m0, m1), Born rule
    outcome = rng.choice(4, p=probs / probs.sum())
    m0, m1 = divmod(outcome, 2)
    bob = amp[m0, m1, :] / np.sqrt(probs[outcome])  # collapse
    correction = np.linalg.matrix_power(Z, m0) @ np.linalg.matrix_power(X, m1)
    return m0, m1, bob, correction @ bob


n_runs = 2000  # number of teleported random states
counts = np.zeros(4, dtype=int)  # histogram of the four outcomes
worst = 1.0  # smallest fidelity seen
fid_uncorrected = []  # fidelity if Bob does nothing
for _ in range(n_runs):
    psi = haar_qubit()
    m0, m1, before, after = teleport_once(psi)
    counts[2 * m0 + m1] += 1
    worst = min(worst, abs(np.vdot(psi, after)) ** 2)
    fid_uncorrected.append(abs(np.vdot(psi, before)) ** 2)
assert worst > 1 - 1e-12
se = np.sqrt(0.25 * 0.75 / n_runs)  # standard error of each outcome frequency
assert np.all(np.abs(counts / n_runs - 0.25) < 5 * se)
print(f"1. Teleported {n_runs} random states: minimum fidelity = {worst:.15f}")
print(f"   outcome counts (m0 m1 = 00, 01, 10, 11): {counts.tolist()}  (expected {n_runs // 4} each)")
print(f"   mean fidelity if Bob applies no correction: {np.mean(fid_uncorrected):.3f} (theory 1/2)")
assert abs(np.mean(fid_uncorrected) - 0.5) < 0.03

# The identity (8.1): |psi>|Phi+> = (1/2) sum_bell |bell>_CA (x) sigma|psi>_B
psi = haar_qubit()
lhs = np.kron(psi, PHI_P)
rhs = 0.5 * (np.kron(PHI_P, psi) + np.kron(PHI_M, Z @ psi)
             + np.kron(PSI_P, X @ psi) + np.kron(PSI_M, X @ Z @ psi))
assert np.allclose(lhs, rhs, atol=TOL)

# Bob's state averaged over the outcomes he has not yet been told: 1/2
rho_total = proj(np.kron(psi, PHI_P))
rho_bob = np.einsum("ijkijl->kl", rho_total.reshape(2, 2, 2, 2, 2, 2))  # trace over C, A
assert np.allclose(rho_bob, I2 / 2, atol=TOL)
print("   identity (8.1) verified; Bob's state before the message arrives is 1/2.")


# %% [markdown]
# ## 2. A noisy entangled resource

# %%
def teleport_channel(rho_in, rho_res):
    """Output density matrix of teleportation with a general two-qubit resource.

    Sums over the four outcomes after Bob's correction (he has the bits).
    """
    rho = U_alice @ np.kron(rho_in, rho_res) @ U_alice.conj().T
    t = rho.reshape(2, 2, 2, 2, 2, 2)  # t[m0, m1, b, m0', m1', b']
    out = np.zeros((2, 2), dtype=complex)
    for m0, m1 in product(range(2), repeat=2):
        block = t[m0, m1, :, m0, m1, :]  # unnormalised conditional state of Bob
        corr = np.linalg.matrix_power(Z, m0) @ np.linalg.matrix_power(X, m1)
        out += corr @ block @ corr.conj().T
    return out


def isotropic(p):
    """p |Phi+><Phi+| + (1 - p) 1/4: locally equivalent to the Werner state (10.2)."""
    return p * proj(PHI_P) + (1 - p) * np.eye(4) / 4


# six states of three mutually unbiased bases (eigenstates of Z, X, Y): a 2-design
mub = [np.array([1, 0]), np.array([0, 1]),
       np.array([1, 1]) / np.sqrt(2), np.array([1, -1]) / np.sqrt(2),
       np.array([1, 1j]) / np.sqrt(2), np.array([1, -1j]) / np.sqrt(2)]
mub = [v.astype(complex) for v in mub]

p_grid = np.linspace(0, 1, 21)  # visibility of the resource state
F_sim = []  # simulated average fidelity
for p in p_grid:
    F_sim.append(np.mean([np.vdot(v, teleport_channel(proj(v), isotropic(p)) @ v).real for v in mub]))
F_sim = np.array(F_sim)
assert np.allclose(F_sim, (1 + p_grid) / 2, atol=TOL)  # README eq. (8.3)

# the channel is depolarising: rho -> p rho + (1-p) 1/2, for a random input
p_test = 0.6
rho_out = teleport_channel(proj(psi), isotropic(p_test))
assert np.allclose(rho_out, p_test * proj(psi) + (1 - p_test) * I2 / 2, atol=TOL)

# classical limit: measure Z, send the bit, re-prepare
F_classical = np.mean([sum(abs(v[k]) ** 2 * abs(v[k]) ** 2 for k in range(2)) for v in mub])
assert abs(F_classical - 2 / 3) < TOL
F_ren = 0.80  # average fidelity of ground-to-satellite teleportation, Ren et al. 2017
print(f"\n2. Noisy resource: simulated average fidelity equals (1+p)/2 at all {len(p_grid)} values of p.")
print(f"   measure-and-prepare fidelity over the six MUB states = {F_classical:.4f} (2/3)")
print(f"   F > 2/3 needs p > 1/3; F = {F_ren} corresponds to p = {2 * F_ren - 1:.2f}")

# %% [markdown]
# ## 3. Superdense coding

# %%
U_bob = kron(H, I2) @ CNOT  # Bell measurement = CNOT, Hadamard, read both qubits
print("\n3. Superdense coding:")
for b1, b2 in product(range(2), repeat=2):
    encode = np.linalg.matrix_power(Z, b1) @ np.linalg.matrix_power(X, b2)  # Alice's operation
    state = kron(encode, I2) @ PHI_P  # Alice acts on her half only
    rhoB = np.einsum("ijik->jk", proj(state).reshape(2, 2, 2, 2))  # Bob's half, before transmission
    assert np.allclose(rhoB, I2 / 2, atol=TOL)  # carries no information on its own
    rhoA = np.einsum("ijkj->ik", proj(state).reshape(2, 2, 2, 2))  # the travelling qubit alone
    assert np.allclose(rhoA, I2 / 2, atol=TOL)  # an eavesdropper on the channel learns nothing
    probs = np.abs(U_bob @ state) ** 2  # after Alice's qubit has been sent to Bob
    decoded = int(np.argmax(probs))
    assert abs(probs[decoded] - 1) < TOL and decoded == 2 * b1 + b2
    print(f"   message {b1}{b2} -> Bob reads {decoded >> 1}{decoded & 1} with probability {probs[decoded]:.6f}")

# %% [markdown]
# ## 4. Entanglement swapping

# %%
state4 = np.kron(PHI_P, PHI_P).reshape(2, 2, 2, 2)  # qubits 1,2,3,4
print("\n4. Entanglement swapping on |Phi+>_12 |Phi+>_34:")
rho14_avg = np.zeros((4, 4), dtype=complex)
for name, bell in BELL.items():
    # project qubits 2,3 onto <bell|: contract with the conjugate
    phi14 = np.einsum("jk,ijkl->il", bell.conj().reshape(2, 2), state4).ravel()
    prob = np.vdot(phi14, phi14).real
    phi14 /= np.sqrt(prob)
    fid = abs(np.vdot(bell, phi14)) ** 2  # overlap with the SAME Bell state on 1,4
    rho14_avg += prob * proj(phi14)
    assert abs(prob - 0.25) < TOL and abs(fid - 1) < TOL  # README eq. (8.4)
    print(f"   outcome {name} on (2,3): probability {prob:.3f}, qubits (1,4) in {name} with fidelity {fid:.6f}")
assert np.allclose(rho14_avg, np.eye(4) / 4, atol=TOL)
print("   without the outcome, qubits 1 and 4 are uncorrelated (rho_14 = 1/4).")

# noisy pairs: the visibilities multiply
p1, p2 = 0.9, 0.8  # visibilities of the two input pairs
rho4 = np.kron(isotropic(p1), isotropic(p2)).reshape([2] * 8)  # indices 1,2,3,4,1',2',3',4'
b = PHI_P.reshape(2, 2)
rho14 = np.einsum("jk,ijklmnop,no->ilmp", b.conj(), rho4, b).reshape(4, 4)
rho14 /= np.trace(rho14)
assert np.allclose(rho14, isotropic(p1 * p2), atol=TOL)  # README eq. (8.5)
print(f"   noisy pairs p1 = {p1}, p2 = {p2}: swapped pair is isotropic with p = {p1 * p2:.2f} = p1*p2")

# %% [markdown]
# ## 5. Cloning

# %%
theta = np.linspace(0, np.pi, 181)  # polar angle of the input state (rad)
F_cnot = np.empty_like(theta)
for i, th in enumerate(theta):
    v = np.array([np.cos(th / 2), np.sin(th / 2)], dtype=complex)
    out = CNOT @ np.kron(v, [1, 0])  # try to copy onto a blank |0>
    rho_clone = np.einsum("ijkj->ik", proj(out).reshape(2, 2, 2, 2))  # reduced state of copy 1
    F_cnot[i] = np.vdot(v, rho_clone @ v).real
assert np.allclose(F_cnot, 1 - np.sin(theta) ** 2 / 2, atol=TOL)

# Buzek-Hillery universal cloner as an isometry V: C^2 -> C^2 (x) C^2 (x) C^2 (clone, clone, machine)
e = np.eye(2, dtype=complex)
sym = (np.kron(e[0], e[1]) + np.kron(e[1], e[0])) / np.sqrt(2)  # (|01> + |10>)/sqrt(2)
V0 = np.sqrt(2 / 3) * np.kron(np.kron(e[0], e[0]), e[0]) + np.sqrt(1 / 3) * np.kron(sym, e[1])
V1 = np.sqrt(2 / 3) * np.kron(np.kron(e[1], e[1]), e[1]) + np.sqrt(1 / 3) * np.kron(sym, e[0])
V = np.column_stack([V0, V1])  # 8 x 2
assert np.allclose(V.conj().T @ V, I2, atol=TOL)  # linear and norm-preserving: allowed by QM
for _ in range(200):
    v = haar_qubit()
    out = proj(V @ v).reshape([2] * 6)
    clone1 = np.einsum("ijkljk->il", out)
    clone2 = np.einsum("ijkilk->jl", out)
    assert np.allclose(clone1, clone2, atol=TOL)
    assert np.allclose(clone1, (2 / 3) * proj(v) + (1 / 3) * I2 / 2, atol=TOL)
    assert abs(np.vdot(v, clone1 @ v).real - 5 / 6) < TOL
F_cnot_mean = trapezoid(F_cnot * np.sin(theta), theta) / 2  # average over the Bloch sphere
assert abs(F_cnot_mean - 2 / 3) < 1e-4  # no better than measure-and-prepare
print("\n5. CNOT copier: clone fidelity = 1 - sin^2(theta)/2 (1 at the poles, 1/2 on the equator),")
print(f"   sphere average = {F_cnot_mean:.4f} (2/3).")
print("   Buzek-Hillery cloner: fidelity 5/6 for 200 random inputs, each clone = (2/3) psi + (1/3) 1/2.")

# %% [markdown]
# ## Figure

# %%
fig, axs = plt.subplots(1, 3, figsize=(15, 4.3))
ax = axs[0]
ax.plot(p_grid, (1 + p_grid) / 2, lw=2, label=r"analytic $(1+p)/2$")
ax.plot(p_grid, F_sim, "o", ms=4, label="simulated protocol")
ax.axhline(2 / 3, color="k", ls="--", lw=1, label="classical limit 2/3")
ax.axvline(1 / 3, color="k", ls=":", lw=1)
ax.plot(2 * F_ren - 1, F_ren, "*", ms=14, color="C3", label="Ren et al. 2017: 0.80")
ax.set_xlabel("visibility $p$ of the shared pair")
ax.set_ylabel("average teleportation fidelity")
ax.set_title("Teleportation through a Werner-type resource")
ax.legend(fontsize=9)
ax.grid(alpha=0.3)

ax = axs[1]
ax.bar(["00", "01", "10", "11"], counts / n_runs, color="C0")
ax.axhline(0.25, color="k", ls="--", lw=1)
ax.set_xlabel("Alice's two classical bits $m_0m_1$")
ax.set_ylabel("observed frequency")
ax.set_title(f"Bell-measurement outcomes, {n_runs} runs")

ax = axs[2]
ax.plot(np.degrees(theta), F_cnot, lw=2, label=r"CNOT copier: $1-\frac{1}{2}\sin^2\theta$")
ax.axhline(5 / 6, color="C3", lw=2, label="optimal universal cloner: 5/6")
ax.axhline(2 / 3, color="k", ls="--", lw=1, label="measure and re-prepare: 2/3")
ax.set_xlabel(r"polar angle $\theta$ of the input state (degrees)")
ax.set_ylabel("fidelity of each copy")
ax.set_title("No perfect cloning")
ax.set_ylim(0.3, 1.03)
ax.legend(fontsize=9, loc="lower center")
ax.grid(alpha=0.3)
fig.tight_layout()
fig.savefig(FIG / "teleportation.png", dpi=150, bbox_inches="tight")
plt.close(fig)

print("\nAll checks passed. Figure written to", FIG / "teleportation.png")
