"""Module 16, script 02: Grover search, its measured success probability, and why it parallelises badly.

What the script does
--------------------
1. Simulates Grover's algorithm gate by gate on n = 10 qubits (N = 1024): the oracle is a phase
   flip on the marked items, the diffusion operator is H^n (2|0><0| - 1) H^n.  After each
   iteration it *samples* 2000 measurements and compares the observed success frequency with
   the prediction sin^2((2k+1) theta) of eq. (6.3), for M = 1, 4 and 16 marked items.
2. Checks the exact case N = 4, M = 1 (one iteration succeeds with certainty), the optimal
   iteration count of eq. (6.4), and the scaling k_opt = (pi/4) sqrt(N) for n = 4..16.
3. Checks the two inequalities in the optimality proof of README Section 6.2 on Grover's own
   run: D_k = sum_x || psi_k^x - psi_k ||^2 <= 4 k^2, and D_k >= c N at the point where the
   search succeeds.
4. Parallel search: splitting the space among S machines gives a speed-up sqrt(S), eq. (6.6).
   This is checked by simulation (N = 2^12 split among S = 1, 4, 16, 64 machines: wall-clock
   iterations fall as 1/sqrt(S) and total iterations grow as sqrt(S)).  Then evaluates the
   numbers of Worked example 2 for AES-128 and AES-256 keys and the NIST MAXDEPTH accounting
   2^170 / MAXDEPTH.

Units: dimensionless, except the wall-clock estimates of part 4, in seconds and years, which
assume a stated time per Grover iteration.

Expect: every assertion passes; figure figures/grover.png with three panels.
"""
# %%
from math import asin, pi, sqrt
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)

rng = np.random.default_rng(1996)  # seeded generator (1996: Grover's algorithm)

H = np.array([[1, 1], [1, -1]]) / np.sqrt(2)  # Hadamard gate

# %% [markdown]
# ## 1. Gate-level Grover iteration and sampled success probability

# %%


def hadamard_all(psi):
    """Apply H to every qubit of a state tensor of shape (2,)*n."""
    n = psi.ndim
    for q in range(n):
        psi = np.moveaxis(np.tensordot(H, psi, axes=(1, q)), 0, q)
    return psi


def grover_run(n, marked, k_max):
    """Run k_max Grover iterations; return the exact success probability after each k = 0..k_max."""
    N = 2**n
    sign = np.ones(N)
    sign[marked] = -1.0  # oracle: |x> -> (-1)^f(x) |x>
    sign = sign.reshape((2,) * n)
    psi = hadamard_all(np.eye(1, N, 0).reshape((2,) * n))  # uniform superposition |s>
    p = [np.sum(np.abs(psi.reshape(-1)[marked]) ** 2)]
    for _ in range(k_max):
        psi = psi * sign  # oracle call
        psi = hadamard_all(psi)
        psi = -psi
        psi[(0,) * n] *= -1.0  # 2|0><0| - 1
        psi = hadamard_all(psi)  # together: 2|s><s| - 1
        p.append(np.sum(np.abs(psi.reshape(-1)[marked]) ** 2))
    return np.array(p)


n = 10  # qubits
N = 2**n  # size of the search space
shots = 2000  # measurements simulated per data point
k_max = 40  # iterations followed
curves = {}
for M in (1, 4, 16):
    marked = rng.choice(N, size=M, replace=False)  # which items are marked
    p_exact = grover_run(n, marked, k_max)
    theta = asin(sqrt(M / N))  # angle of |s> from the unmarked subspace (rad), eq. (6.1)
    k = np.arange(k_max + 1)
    p_theory = np.sin((2 * k + 1) * theta) ** 2  # eq. (6.3)
    assert np.allclose(p_exact, p_theory, atol=1e-10)
    p_meas = rng.binomial(shots, np.clip(p_exact, 0, 1)) / shots  # sampled frequencies
    sigma = np.sqrt(p_theory * (1 - p_theory) / shots)
    assert np.all(np.abs(p_meas - p_theory) < 4.5 * sigma + 2 / shots)
    k_opt = int(round(pi / (4 * theta) - 0.5))  # eq. (6.4)
    assert k_opt == int(np.argmax(p_theory[: int(pi / (2 * theta)) + 1]))
    assert p_theory[k_opt] >= 1 - M / N
    curves[M] = (k, p_theory, p_meas, k_opt)
    print(f"1. n = {n}, M = {M:2d}: theta = {theta:.5f} rad, k_opt = {k_opt:2d}, "
          f"P(k_opt) = {p_theory[k_opt]:.5f} (>= 1 - M/N = {1 - M / N:.5f}), "
          f"sampled {p_meas[k_opt]:.4f}")

# %% [markdown]
# ## 2. Exact case and the square-root scaling

# %%
assert abs(grover_run(2, [3], 1)[1] - 1.0) < 1e-12  # N = 4: one query, certainty
ns = np.arange(4, 17)  # numbers of qubits
kopts = []
for nn in ns:
    th = asin(2.0 ** (-nn / 2))
    kopts.append(int(round(pi / (4 * th) - 0.5)))
kopts = np.array(kopts)
# k_opt = round(pi/(4 theta) - 1/2), so fit ln(k_opt + 1/2) = slope ln N + c for N >= 2^8
slope, intercept = np.polyfit(ns[4:] * np.log(2), np.log(kopts[4:] + 0.5), 1)
assert abs(slope - 0.5) < 0.01 and abs(np.exp(intercept) - pi / 4) < 0.05
# classical: expected number of queries to find one marked item among N by random search
print(f"2. N = 4 succeeds with one query; fit k_opt = {np.exp(intercept):.3f} N^{slope:.3f} "
      f"(theory (pi/4) N^0.5 = {pi / 4:.3f} N^0.5); classical average is (N+1)/2 queries")

# %% [markdown]
# ## 3. The quantities in the optimality proof
#
# psi_k^x is the state after k queries when x is marked; psi_k is the state when nothing is
# marked (the oracle is the identity, so psi_k = |s> for Grover's circuit).

# %%
n3 = 8  # qubits for the lower-bound check
N3 = 2**n3
th3 = asin(1 / sqrt(N3))
k3 = np.arange(0, int(round(pi / (4 * th3) - 0.5)) + 1)
# In the plane spanned by |x> and |s_perp>, psi_k^x = sin((2k+1)th)|x> + cos((2k+1)th)|s_perp>,
# and |s> = sin(th)|x> + cos(th)|s_perp>, so ||psi_k^x - s||^2 = 2 - 2 cos(2 k th).
D = N3 * (2 - 2 * np.cos(2 * k3 * th3))  # the sum over all N3 choices of x (all equal by symmetry)
# direct numerical check of the closed form for one x
psi_dir = hadamard_all(np.eye(1, N3, 0).reshape((2,) * n3))
s_vec = psi_dir.reshape(-1).copy()
sign = np.ones(N3)
sign[77] = -1
for kk in range(1, 6):
    psi_dir = psi_dir * sign.reshape((2,) * n3)
    psi_dir = hadamard_all(psi_dir)
    psi_dir = -psi_dir
    psi_dir[(0,) * n3] *= -1.0
    psi_dir = hadamard_all(psi_dir)
    assert abs(N3 * np.sum(np.abs(psi_dir.reshape(-1) - s_vec) ** 2) - D[kk]) < 1e-9
assert np.all(D <= 4 * k3**2 + 1e-9)  # upper bound D_k <= 4 k^2, eq. (6.5)
c_const = (sqrt(2) - sqrt(2 - sqrt(2))) ** 2  # D >= c N is needed for success probability 1/2
assert D[-1] >= c_const * N3
print(f"3. optimality proof on N = {N3}: D_k <= 4k^2 for all k (at k_opt: D = {D[-1]:.1f}, "
      f"4k^2 = {4 * k3[-1] ** 2}); success needs D >= {c_const:.3f} N = {c_const * N3:.1f}; "
      f"so k >= sqrt(cN)/2 = {sqrt(c_const * N3) / 2:.1f} (Grover uses {k3[-1]})")

# %% [markdown]
# ## 4. Parallel search and key-search numbers (Worked example 2)

# %%
# Simulation check of eq. (6.6): split N_par items into S equal shares, one per machine.  Only
# the machine whose share holds the marked item can succeed; it runs Grover on N_par / S items.
n_par = 12  # qubits of the full search space
N_par = 2**n_par  # items in the full search space
k_single = None  # iterations of the unsplit search (set at S = 1)
for log2_S in (0, 2, 4, 6):
    S_par = 2**log2_S  # number of machines
    n_share = n_par - log2_S  # qubits each machine needs for its share
    th_share = asin(sqrt(S_par / N_par))  # rotation angle within one share (rad)
    k_share = int(round(pi / (4 * th_share) - 0.5))  # iterations per machine = wall-clock iterations
    p_share = grover_run(n_share, [5], k_share)[-1]  # simulated success of the machine holding the item
    assert p_share >= 1 - S_par / N_par - 1e-12
    if k_single is None:
        k_single = k_share
    wall_ratio = k_share / k_single  # wall-clock time relative to one machine
    work_ratio = S_par * k_share / k_single  # total iterations relative to one machine
    # rounding k to an integer moves these by at most about 1/k_share
    assert abs(wall_ratio * sqrt(S_par) - 1) < 0.1 and abs(work_ratio / sqrt(S_par) - 1) < 0.1
    print(f"4. N = 2^{n_par} on S = {S_par:2d} machines: {k_share:2d} iterations each (P = {p_share:.4f}); "
          f"wall time x{wall_ratio:.3f} (1/sqrt(S) = {1 / sqrt(S_par):.3f}), "
          f"total work x{work_ratio:.2f} (sqrt(S) = {sqrt(S_par):.2f})")

YEAR = 365.25 * 24 * 3600.0  # seconds in a Julian year
t_iter = 1e-6  # seconds per Grover iteration: a deliberately generous assumption (s)

print("   key search by Grover, one iteration assumed to take 1 microsecond:")
table = {}
for bits in (128, 256):
    k_seq = (pi / 4) * 2.0 ** (bits / 2)  # sequential iterations, eq. (6.4) with M = 1
    t_seq = k_seq * t_iter / YEAR  # years on one machine
    S_one_year = t_seq**2  # machines needed to finish in one year, eq. (6.6)
    table[bits] = (k_seq, t_seq, S_one_year)
    print(f"   AES-{bits}: {k_seq:.3e} iterations = {t_seq:.3e} yr on one machine; "
          f"{S_one_year:.2e} machines to finish in 1 yr")
assert abs(table[128][0] - 1.4488e19) / 1.4488e19 < 1e-3  # (pi/4) 2^64 iterations
assert abs(table[128][1] - 4.591e5) / 4.591e5 < 2e-3  # years on one machine (Worked example 2)
assert abs(table[128][2] - 2.107e11) / 2.107e11 < 5e-3  # machines to finish in one year
assert abs(table[256][1] - 8.468e24) / 8.468e24 < 2e-3  # AES-256: years on one machine

# speed-up from S machines: quantum sqrt(S), classical S
S = np.logspace(0, 12, 200)  # number of machines
quantum_time = table[128][1] / np.sqrt(S)  # years
# NIST accounting: total gates ~ 2^170 / MAXDEPTH for AES-128
for log2_depth in (40, 64, 96):
    print(f"   MAXDEPTH = 2^{log2_depth}: AES-128 key search costs about 2^{170 - log2_depth} "
          f"quantum gates (2^143 classical gates for comparison)")
# depth-limited parallel Grover: with at most k_dep iterations per machine, S = N (pi/4)^2 / k_dep^2
k_dep = 2.0**40  # iterations allowed per machine
S_needed = 2.0**128 * (pi / 4) ** 2 / k_dep**2  # machines, each searching 2^128 / S keys
total_iters = S_needed * k_dep  # iterations summed over machines
# each machine must just finish its share in k_dep iterations, and the depth limit costs a factor
# (sequential iterations) / k_dep in total work (Worked example 2: 2^47.3 machines, 2^87.3 iterations)
assert abs((pi / 4) * sqrt(2.0**128 / S_needed) / k_dep - 1) < 1e-12
assert abs(total_iters / table[128][0] - table[128][0] / k_dep) / (table[128][0] / k_dep) < 1e-12
assert abs(np.log2(S_needed) - 47.30) < 0.01 and abs(np.log2(total_iters) - 87.30) < 0.01
print(f"   with 2^40 iterations per machine: 2^{np.log2(S_needed):.1f} machines, "
      f"2^{np.log2(total_iters):.1f} iterations in total (sequential Grover: 2^{np.log2(table[128][0]):.1f})")

# %% [markdown]
# ## Figure

# %%
fig, ax = plt.subplots(1, 3, figsize=(15, 4.2))
colors = {1: "tab:blue", 4: "tab:orange", 16: "tab:green"}
for M, (k, p_theory, p_meas, k_opt) in curves.items():
    kf = np.linspace(0, k_max, 600)
    ax[0].plot(kf, np.sin((2 * kf + 1) * asin(sqrt(M / N))) ** 2, color=colors[M], lw=1)
    ax[0].plot(k, p_meas, "o", ms=3.5, color=colors[M], label=f"$M={M}$, sampled ({shots} shots)")
ax[0].set_xlabel("Grover iterations $k$")
ax[0].set_ylabel("success probability")
ax[0].set_title(rf"$N=2^{{{n}}}$: samples against $\sin^2[(2k+1)\theta]$")
ax[0].set_ylim(-0.03, 1.32)  # head-room so that the legend does not cover the data
ax[0].set_yticks(np.arange(0.0, 1.01, 0.2))  # probabilities only up to 1
ax[0].legend(fontsize=8, loc="upper center", ncol=1)

ax[1].loglog(2.0**ns, kopts, "o", color="tab:blue", label="optimal $k$ (simulated)")
ax[1].loglog(2.0**ns, (pi / 4) * np.sqrt(2.0**ns), "k-", lw=1, label=r"$(\pi/4)\sqrt{N}$")
ax[1].loglog(2.0**ns, (2.0**ns + 1) / 2, "r--", lw=1, label="classical average $(N+1)/2$")
ax[1].loglog(2.0**ns, np.sqrt(c_const * 2.0**ns) / 2, "g:", lw=1.2, label=r"lower bound $\sqrt{cN}/2$")
ax[1].set_xlabel("search space size $N$")
ax[1].set_ylabel("oracle queries")
ax[1].set_title("Quadratic speed-up, and its optimality")
ax[1].legend(fontsize=8)

ax[2].loglog(S, quantum_time, color="tab:blue", label=r"Grover on $S$ machines: $\propto S^{-1/2}$")
ax[2].loglog(S, table[128][1] / S, "r--", label=r"if it parallelised like classical search: $\propto S^{-1}$")
ax[2].axhline(1.0, color="gray", lw=0.8)
ax[2].axvline(table[128][2], color="gray", ls=":", lw=0.8)
ax[2].set_xlabel("number of quantum computers $S$")
ax[2].set_ylabel("time to find an AES-128 key (years)")
ax[2].set_title(r"Assuming 1 $\mu$s per Grover iteration")
ax[2].legend(fontsize=8)

fig.tight_layout()
fig.savefig(FIG / "grover.png", dpi=150, bbox_inches="tight")
plt.close(fig)
print("figure saved: figures/grover.png")
