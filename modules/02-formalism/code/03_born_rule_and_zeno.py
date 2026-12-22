# %% [markdown]
# # Module 02, script 03: measurement statistics, sequential analysers and the quantum Zeno effect
#
# The measurement postulates turned into a Monte Carlo: each simulated system
# yields one random outcome and is then projected.

# %%
"""Simulated projective measurements: Born-rule statistics, sequential Stern-Gerlach, quantum Zeno.

What it computes
----------------
1. Born rule (README eq. 3.1): N simulated measurements of an observable with
   three distinct eigenvalues on identically prepared systems. The observed
   frequencies converge to <psi|P_a|psi> with standard error
   sqrt(p(1-p)/N) (eq. 3.5); a chi-squared test quantifies the agreement.
2. State update (eq. 3.2): a chain of Stern-Gerlach analysers z -> x -> z acting
   on individual spin-1/2 atoms. Every atom is followed separately: random
   outcome, then projection. The -z outcome, removed by the first analyser,
   reappears after the x analyser with probability 1/2.
3. A stack of N ideal polarisers that rotates the transmission axis through
   90 degrees in N equal steps transmits cos^(2N)(pi/2N), which tends to 1.
4. Quantum Zeno effect with the parameters of Itano et al., Phys. Rev. A 41,
   2295 (1990): about 5000 ions, a resonant pi pulse interrupted by n equally
   spaced projective measurements. The transition probability is
   (1/2)[1 - cos^n(pi/n)] (eq. 10.2). The Monte Carlo follows 5000 ions per run.

What to expect
--------------
All assertions pass; two figures are written to ../figures:
born_convergence.png and zeno_itano.png.
"""
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import stats

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)
rng = np.random.default_rng(20260213)  # seeded: results are reproducible


def measure(psi, projectors, rng):
    """One projective measurement. Returns (outcome index, normalised post-measurement state)."""
    probs = np.array([np.real(psi.conj() @ P @ psi) for P in projectors])  # Born rule
    k = rng.choice(len(projectors), p=probs / probs.sum())
    post = projectors[k] @ psi  # Lueders projection
    return k, post / np.linalg.norm(post)


# %% [markdown]
# ## 1. Frequencies converge to Born-rule probabilities

# %%
# Spin-1 operator S_x/hbar in the S_z basis (m = +1, 0, -1): eigenvalues +1, 0, -1.
SX1 = np.array([[0, 1, 0], [1, 0, 1], [0, 1, 0]], dtype=complex) / np.sqrt(2)
evals, evecs = np.linalg.eigh(SX1)  # ascending: -1, 0, +1
projs = [np.outer(evecs[:, i], evecs[:, i].conj()) for i in range(3)]
assert np.allclose(sum(projs), np.eye(3))  # completeness
assert np.allclose(sum(a * P for a, P in zip(evals, projs)), SX1)  # spectral decomposition

psi = np.array([1.0, 0.5 + 0.5j, -0.3j])  # an arbitrary spin-1 state (unnormalised)
psi = psi / np.linalg.norm(psi)
p_born = np.array([np.real(psi.conj() @ P @ psi) for P in projs])
mean_exact = np.real(psi.conj() @ SX1 @ psi)  # <S_x>/hbar
var_exact = np.real(psi.conj() @ SX1 @ SX1 @ psi) - mean_exact**2  # (Delta S_x / hbar)^2
print("Born probabilities for S_x/hbar = -1, 0, +1:", np.round(p_born, 5))

N_MAX = 1_000_000  # number of identically prepared systems
outcomes = rng.choice(3, size=N_MAX, p=p_born)  # each draw is one measurement on a fresh copy
n_grid = np.unique(np.logspace(1, 6, 60).astype(int))
freq = np.array([[np.mean(outcomes[:n] == k) for k in range(3)] for n in n_grid])

counts = np.bincount(outcomes, minlength=3)
chi2, pval = stats.chisquare(counts, N_MAX * p_born)
z = (counts / N_MAX - p_born) / np.sqrt(p_born * (1 - p_born) / N_MAX)
print(f"N = {N_MAX}: frequencies {np.round(counts / N_MAX, 5)}, z-scores {np.round(z, 2)}")
print(f"chi-squared = {chi2:.2f} on 2 degrees of freedom, p-value = {pval:.3f}")
assert np.all(np.abs(z) < 4.0)
assert pval > 1e-3

sample_mean = evals[outcomes].mean()
sample_var = evals[outcomes].var()
print(f"<S_x>/hbar: sample {sample_mean:.5f}, exact {mean_exact:.5f}; "
      f"variance: sample {sample_var:.5f}, exact {var_exact:.5f}")
assert abs(sample_mean - mean_exact) < 4 * np.sqrt(var_exact / N_MAX)
assert abs(sample_var - var_exact) < 5e-3

# %% [markdown]
# ## 2. Sequential Stern-Gerlach analysers, atom by atom

# %%
UP_Z, DN_Z = np.array([1, 0], dtype=complex), np.array([0, 1], dtype=complex)
UP_X, DN_X = (UP_Z + DN_Z) / np.sqrt(2), (UP_Z - DN_Z) / np.sqrt(2)
PZ = [np.outer(UP_Z, UP_Z.conj()), np.outer(DN_Z, DN_Z.conj())]  # projectors for S_z = +, -
PX = [np.outer(UP_X, UP_X.conj()), np.outer(DN_X, DN_X.conj())]  # projectors for S_x = +, -

N_ATOMS = 40_000
tally = {"blocked at z1": 0, "blocked at x": 0, "+z at z2": 0, "-z at z2": 0}
for _ in range(N_ATOMS):
    # oven: unpolarised beam = each atom in a random pure state, uniform on the Bloch sphere
    v = rng.normal(size=2) + 1j * rng.normal(size=2)
    state = v / np.linalg.norm(v)
    k, state = measure(state, PZ, rng)  # analyser 1 (z); block the -z beam
    if k == 1:
        tally["blocked at z1"] += 1
        continue
    k, state = measure(state, PX, rng)  # analyser 2 (x); block the -x beam
    if k == 1:
        tally["blocked at x"] += 1
        continue
    k, state = measure(state, PZ, rng)  # analyser 3 (z)
    tally["+z at z2" if k == 0 else "-z at z2"] += 1

expected = {"blocked at z1": 0.5, "blocked at x": 0.25, "+z at z2": 0.125, "-z at z2": 0.125}
print("\nSequential Stern-Gerlach (z, x, z):")
for key, n in tally.items():
    p = expected[key]
    sigma = np.sqrt(p * (1 - p) / N_ATOMS)
    print(f"  {key:14s}: fraction {n / N_ATOMS:.4f}, expected {p:.4f} +/- {sigma:.4f}")
    assert abs(n / N_ATOMS - p) < 4 * sigma

# %% [markdown]
# ## 3. A stack of polarisers that rotates the polarisation

# %%
def stack_transmission(n_steps):
    """Fraction of x-polarised photons passing n_steps ideal polarisers at angles k*(pi/2)/n_steps, k = 1..n."""
    return np.cos(np.pi / (2 * n_steps)) ** (2 * n_steps)


# single-photon Monte Carlo for a 6-step stack, with explicit Jones vectors
n_steps, n_photons, passed = 6, 20_000, 0
for _ in range(n_photons):
    jones = np.array([1.0, 0.0], dtype=complex)  # x-polarised photon
    alive = True
    for kk in range(1, n_steps + 1):
        ang = kk * np.pi / (2 * n_steps)  # transmission axis of polariser kk, rad
        axis = np.array([np.cos(ang), np.sin(ang)], dtype=complex)
        P_pass = np.outer(axis, axis.conj())
        outcome, jones = measure(jones, [P_pass, np.eye(2) - P_pass], rng)
        if outcome == 1:  # absorbed
            alive = False
            break
    passed += alive
p_stack = stack_transmission(n_steps)
print(f"\nPolariser stack, {n_steps} steps: Monte Carlo {passed / n_photons:.4f}, cos^(2N)(pi/2N) = {p_stack:.4f}")
assert abs(passed / n_photons - p_stack) < 4 * np.sqrt(p_stack * (1 - p_stack) / n_photons)
assert stack_transmission(1) < 1e-30  # crossed polarisers transmit nothing
assert abs(stack_transmission(2) - 0.25) < 1e-12  # one intermediate polariser at 45 degrees

# %% [markdown]
# ## 4. Quantum Zeno effect with the parameters of Itano et al. (1990)

# %%
N_IONS = 5000  # ions per run (the experiment used about 5000 Be-9 ions)
T_PI = 0.256  # duration of the resonant rf pi pulse, s
OMEGA_R = np.pi / T_PI  # Rabi angular frequency, rad/s
n_values = np.array([1, 2, 4, 8, 16, 32, 64])  # number of measurement pulses during the pi pulse
P_LEVELS = [np.diag([1.0, 0.0]).astype(complex), np.diag([0.0, 1.0]).astype(complex)]  # "in level 1", "in level 2"


def zeno_formula(n):
    """Probability of being found in level 2 after the pi pulse with n measurements (eq. 10.2)."""
    return 0.5 * (1 - np.cos(np.pi / n) ** n)


def rabi_step(tau):
    """Resonant Rabi propagator exp(-i Omega_R tau sigma_x / 2) for a time tau."""
    a = OMEGA_R * tau / 2
    return np.array([[np.cos(a), -1j * np.sin(a)], [-1j * np.sin(a), np.cos(a)]])


zeno_mc = []
print("\nQuantum Zeno effect (pi pulse of 256 ms, n measurements):")
print("    n   formula   Monte Carlo (5000 ions)   interval between measurements")
for n in n_values:
    U = rabi_step(T_PI / n)
    in_level_2 = 0
    for _ in range(N_IONS):
        state = np.array([1, 0], dtype=complex)
        for _ in range(n):
            k, state = measure(U @ state, P_LEVELS, rng)
        in_level_2 += k
    p_mc, p_th = in_level_2 / N_IONS, zeno_formula(n)
    zeno_mc.append(p_mc)
    sigma = np.sqrt(max(p_th * (1 - p_th), 1e-12) / N_IONS)
    print(f"  {n:3d}   {p_th:.4f}    {p_mc:.4f}                    {T_PI / n * 1e3:6.1f} ms")
    assert abs(p_mc - p_th) < 4 * sigma + 1e-9
zeno_mc = np.array(zeno_mc)

# large-n behaviour: P2 -> pi^2/(4n)
assert abs(zeno_formula(64) / (np.pi**2 / (4 * 64)) - 1) < 0.05
# no measurements during the pulse (n = 1 means a single measurement at the end): complete transfer
assert abs(zeno_formula(1) - 1) < 1e-12

# %% [markdown]
# ## Figures

# %%
fig, axes = plt.subplots(1, 2, figsize=(11, 4))
ax = axes[0]
labels = [r"$S_x=-\hbar$", r"$S_x=0$", r"$S_x=+\hbar$"]
for k in range(3):
    ax.semilogx(n_grid, freq[:, k], f"C{k}", lw=1, label=labels[k])
    ax.axhline(p_born[k], color=f"C{k}", ls=":", lw=0.8)
ax.set_xlabel("number of measurements $N$"); ax.set_ylabel("relative frequency")
ax.set_title("(a) frequencies approach Born probabilities (dotted)"); ax.legend(fontsize=8)
ax = axes[1]
for k in range(3):
    ax.loglog(n_grid, np.abs(freq[:, k] - p_born[k]) + 1e-12, f"C{k}", lw=0.8, label=labels[k])
    ax.loglog(n_grid, np.sqrt(p_born[k] * (1 - p_born[k]) / n_grid), f"C{k}", ls="--", lw=1)
ax.set_xlabel("number of measurements $N$"); ax.set_ylabel(r"$\vert$frequency $-$ probability$\vert$")
ax.set_title(r"(b) error against $\sqrt{p(1-p)/N}$ (dashed)"); ax.legend(fontsize=8)
fig.tight_layout()
fig.savefig(FIG / "born_convergence.png", dpi=150, bbox_inches="tight")
plt.close(fig)

fig, axes = plt.subplots(1, 2, figsize=(11, 4))
ax = axes[0]
n_int = np.arange(1, 65)  # the formula is defined for integer n
ax.plot(n_int, zeno_formula(n_int), "k.-", lw=0.6, ms=3, label=r"$\frac{1}{2}[1-\cos^n(\pi/n)]$, integer $n$")
ax.plot(n_values, zeno_mc, "o", color="C3", mfc="none", ms=8, label="Monte Carlo, 5000 ions per point")
n_cont = np.linspace(2.5, 64, 300)
ax.plot(n_cont, np.pi**2 / (4 * n_cont), "C0--", lw=0.8, label=r"large-$n$ limit $\pi^2/4n$")
ax.set_xscale("log", base=2); ax.set_ylim(0, 1.05)
ax.set_xlabel("number of measurements $n$ during the $\\pi$ pulse"); ax.set_ylabel("probability of transition $P_2$")
ax.set_title("(a) quantum Zeno effect, Itano et al. parameters"); ax.legend(fontsize=8)
ax = axes[1]
t = np.linspace(0, T_PI, 800)
ax.plot(t * 1e3, np.sin(OMEGA_R * t / 2) ** 2, "k", lw=1, label="no measurement")
for n, col in [(4, "C0"), (16, "C3")]:
    # ensemble-average population: z-component of the Bloch vector shrinks by cos(pi/n) at each measurement
    tau = T_PI / n
    seg = np.floor(t / tau).clip(max=n - 1)
    z = np.cos(np.pi / n) ** seg * np.cos(OMEGA_R * (t - seg * tau))
    ax.plot(t * 1e3, 0.5 * (1 - z), col, lw=1, label=f"$n = {n}$")
ax.set_xlabel("time (ms)"); ax.set_ylabel("ensemble population of level 2")
ax.set_title("(b) each measurement resets the quadratic growth"); ax.legend(fontsize=8)
fig.tight_layout()
fig.savefig(FIG / "zeno_itano.png", dpi=150, bbox_inches="tight")
plt.close(fig)

print("\nAll checks passed; figures written to", FIG)
