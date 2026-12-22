"""
Module 13, script 2: a simulated CHSH experiment, a local hidden-variable
model, Tsirelson's bound and the GHZ argument.

What it computes
----------------
1. The singlet correlation E(a, b) = -a.b, README eq. (5.1), from the
   operator expectation value.
2. A CHSH experiment with SAMPLED outcomes: in each trial the two settings
   are chosen at random, the outcomes +-1 are drawn from the quantum joint
   distribution (5.2), and S is estimated from the four sample correlations,
   README eq. (5.5), with its standard error (5.8).
3. The same experiment run on a local hidden-variable (LHV) model: a shared
   random unit vector lambda, A = sign(a.lambda), B = -sign(b.lambda)
   (Bell's 1964 model, README eq. 5.4). It reproduces the perfect
   anticorrelation of the singlet at equal settings (checked), has the
   sample correlations -1 + 2 theta/pi (checked), and never exceeds
   |S| = 2. Both data sets are also tested for no-signalling.
4. All 16 deterministic local strategies: |S| = 2 for each, which proves the
   CHSH bound for every LHV model (README section 5.4).
5. Tsirelson's bound: the identity B^2 = 4 - [A0,A1] x [B0,B1], README eq.
   (5.7), checked for 100 random choices of settings, and a numerical
   maximisation of the largest eigenvalue of the Bell operator over all
   settings, which returns 2 sqrt(2).
6. A 245-trial experiment like the 2015 Delft test (README Worked example 3):
   spread of S against README eq. (5.8), and the binomial P-value of the
   CHSH game (0.039), computed two ways.
7. The GHZ argument, README section 6: quantum eigenvalues of XXX, XYY, YXY,
   YYX and an exhaustive search over the 64 local assignments.

What to expect
--------------
Sampled quantum S = -2.83 within 5 standard errors, sampled LHV S = -2
within 5 standard errors (and |S| <= 2 within errors at every setting of the
scan), largest Bell-operator eigenvalue 2.828427, P-value 0.039. Figure
written to figures/chsh_simulation.png.

Units: everything is dimensionless; angles are in radians.
"""

# %%
from itertools import product
from math import comb
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import minimize
from scipy.stats import binom, norm

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)

rng = np.random.default_rng(1964)  # seeded: deterministic output
TOL = 1e-12  # tolerance for algebraic identities (dimensionless)

I2 = np.eye(2, dtype=complex)
X = np.array([[0, 1], [1, 0]], dtype=complex)
Y = np.array([[0, -1j], [1j, 0]], dtype=complex)
Z = np.array([[1, 0], [0, -1]], dtype=complex)
PAULI = np.array([X, Y, Z])

# Singlet (|01> - |10>)/sqrt(2), basis order |00>, |01>, |10>, |11>
SINGLET = np.array([0, 1, -1, 0], dtype=complex) / np.sqrt(2)


def spin(n):
    """n.sigma for a unit 3-vector n (2x2 matrix, eigenvalues +-1)."""
    return np.einsum("i,ijk->jk", np.asarray(n, dtype=complex), PAULI)


def unit_xz(angle):
    """Unit vector in the x-z plane at `angle` (rad) from the z axis."""
    return np.array([np.sin(angle), 0.0, np.cos(angle)])


# %% [markdown]
# ## 1. The singlet correlation

# %%
for _ in range(200):
    a = rng.normal(size=3)
    a /= np.linalg.norm(a)
    b = rng.normal(size=3)
    b /= np.linalg.norm(b)
    E_op = np.vdot(SINGLET, np.kron(spin(a), spin(b)) @ SINGLET).real
    assert abs(E_op + a @ b) < TOL  # README eq. (5.1)
print("1. <singlet| a.sigma x b.sigma |singlet> = -a.b verified for 200 random pairs")


# %% [markdown]
# ## 2 and 3. Sampled experiments
#
# `run_quantum` draws outcomes from P(A,B|a,b) = (1 - p A B a.b)/4, the Born
# rule for a Werner state of visibility p (p = 1 is the singlet).
# `run_lhv` uses Bell's local model. `chsh_estimate` is the data analysis,
# identical for both, as it would be in a laboratory.

# %%
def run_quantum(a_set, b_set, n_trials, p_vis=1.0):
    """Simulate n_trials of a Bell experiment on a Werner state.

    a_set, b_set: arrays (2, 3) of unit vectors, the two settings per side.
    Returns settings x, y in {0, 1} and outcomes A, B in {+1, -1}.
    """
    x = rng.integers(0, 2, n_trials)  # Alice's setting choice per trial
    y = rng.integers(0, 2, n_trials)  # Bob's setting choice per trial
    dots = np.einsum("ij,ij->i", a_set[x], b_set[y])  # a.b for each trial
    A = rng.choice([-1, 1], size=n_trials)  # each marginal is uniform
    same = rng.random(n_trials) < 0.5 * (1 - p_vis * dots)  # P(B = A)
    B = np.where(same, A, -A)
    return x, y, A, B


def run_lhv(a_set, b_set, n_trials):
    """Bell's local hidden-variable model, README eq. (5.4)."""
    x = rng.integers(0, 2, n_trials)
    y = rng.integers(0, 2, n_trials)
    lam = rng.normal(size=(n_trials, 3))  # hidden variable: isotropic direction
    lam /= np.linalg.norm(lam, axis=1, keepdims=True)
    A = np.sign(np.einsum("ij,ij->i", a_set[x], lam)).astype(int)  # depends on a, lambda only
    B = -np.sign(np.einsum("ij,ij->i", b_set[y], lam)).astype(int)  # depends on b, lambda only
    return x, y, A, B


def chsh_estimate(x, y, A, B):
    """S = E00 + E01 + E10 - E11 and its standard error, README (5.5), (5.8)."""
    E = np.empty((2, 2))  # sample correlations
    var = 0.0  # variance of S
    for i, j in product(range(2), range(2)):
        sel = (x == i) & (y == j)
        n_ij = sel.sum()  # number of trials with this setting pair
        E[i, j] = np.mean(A[sel] * B[sel])
        var += (1 - E[i, j] ** 2) / n_ij
    S = E[0, 0] + E[0, 1] + E[1, 0] - E[1, 1]
    return S, np.sqrt(var), E


# Optimal settings: a0 = 0, a1 = 90 deg, b0 = +45 deg, b1 = -45 deg (Bloch angles)
a_opt = np.array([unit_xz(0.0), unit_xz(np.pi / 2)])
b_opt = np.array([unit_xz(np.pi / 4), unit_xz(-np.pi / 4)])

N = 400_000  # trials per simulated experiment
S_q, dS_q, E_q = chsh_estimate(*run_quantum(a_opt, b_opt, N))
S_l, dS_l, E_l = chsh_estimate(*run_lhv(a_opt, b_opt, N))
print(f"\n2. Quantum singlet, {N} trials: S = {S_q:.4f} +/- {dS_q:.4f}"
      f"   (theory -2 sqrt2 = {-2 * np.sqrt(2):.4f})")
print("   sample correlations E_xy =", np.round(E_q, 4).tolist())
print(f"3. Bell's LHV model, {N} trials: S = {S_l:.4f} +/- {dS_l:.4f}   (theory -2)")
print("   sample correlations E_xy =", np.round(E_l, 4).tolist())
assert abs(S_q + 2 * np.sqrt(2)) < 5 * dS_q
assert abs(S_l + 2.0) < 5 * dS_l
assert abs(S_q) - 2 > 100 * dS_q  # a violation by hundreds of standard errors
# each sample correlation against its analytic value, 5 standard errors of a +-1 mean
E_q_theory = -np.array([[a_opt[i] @ b_opt[j] for j in range(2)] for i in range(2)])  # eq. (5.1)
E_l_theory = np.array([[-0.5, -0.5], [-0.5, 0.5]])  # eq. (5.4): -1 + 2 theta/pi at 45 and 135 degrees
se_E = 1 / np.sqrt(N / 4)  # upper bound on the standard error of each E_xy
assert np.all(np.abs(E_q - E_q_theory) < 5 * se_E)
assert np.all(np.abs(E_l - E_l_theory) < 5 * se_E)

# Bell's model at EQUAL settings: perfect anticorrelation in every single trial
xe, ye, Ae, Be = run_lhv(a_opt, a_opt, 10_000)
assert np.all((Ae * Be)[xe == ye] == -1)

# No-signalling in the simulated data: Alice's marginal does not depend on y
for runner in (run_quantum, run_lhv):
    xs, ys, As, Bs = runner(a_opt, b_opt, N)
    for i in range(2):
        m0 = As[(xs == i) & (ys == 0)].mean()  # <A> when Bob chose y = 0
        m1 = As[(xs == i) & (ys == 1)].mean()  # <A> when Bob chose y = 1
        assert abs(m0 - m1) < 5 * np.sqrt(2 / (N / 4))
        assert abs(m0) < 5 / np.sqrt(N / 4)  # uniform marginal
print("   Alice's marginal <A> is zero and independent of Bob's setting in both data sets (no-signalling).")

# %% [markdown]
# ## 4. The 16 deterministic local strategies

# %%
S_det = []
for A0, A1, B0, B1 in product([-1, 1], repeat=4):
    S_det.append(A0 * B0 + A0 * B1 + A1 * B0 - A1 * B1)
assert set(S_det) == {-2, 2}
print("\n4. Deterministic strategies: S takes the values", sorted(set(S_det)),
      "only, so |S| <= 2 for every mixture of them.")

# %% [markdown]
# ## 5. Tsirelson's bound

# %%
def bell_operator(a0, a1, b0, b1):
    """B = A0 x (B0 + B1) + A1 x (B0 - B1), README eq. (5.6)."""
    A0, A1, B0, B1 = spin(a0), spin(a1), spin(b0), spin(b1)
    return np.kron(A0, B0 + B1) + np.kron(A1, B0 - B1)


def comm(P, Q):
    """Commutator [P, Q] of two matrices."""
    return P @ Q - Q @ P


Bop = bell_operator(a_opt[0], a_opt[1], b_opt[0], b_opt[1])
A0, A1, B0, B1 = (spin(v) for v in (a_opt[0], a_opt[1], b_opt[0], b_opt[1]))
assert np.allclose(Bop @ Bop, 4 * np.eye(4) - np.kron(comm(A0, A1), comm(B0, B1)), atol=TOL)
# the identity (5.7) holds for ANY +-1-valued observables, not only the optimal ones
for _ in range(100):
    n4 = rng.normal(size=(4, 3))
    n4 /= np.linalg.norm(n4, axis=1, keepdims=True)  # four random unit vectors
    P0, P1, Q0, Q1 = (spin(v) for v in n4)
    B_rand = bell_operator(*n4)
    assert np.allclose(B_rand @ B_rand, 4 * np.eye(4) - np.kron(comm(P0, P1), comm(Q0, Q1)), atol=TOL)
    assert np.linalg.eigvalsh(B_rand @ B_rand).max() <= 8 + 1e-9  # hence |S| <= 2 sqrt(2)
ev = np.linalg.eigvalsh(Bop)
assert abs(ev.max() - 2 * np.sqrt(2)) < TOL and abs(ev.min() + 2 * np.sqrt(2)) < TOL
assert abs(np.vdot(SINGLET, Bop @ SINGLET).real + 2 * np.sqrt(2)) < TOL


def neg_max_eig(params):
    """Minus the largest eigenvalue of the Bell operator; params = 8 angles."""
    vecs = []
    for k in range(4):
        th, ph = params[2 * k], params[2 * k + 1]
        vecs.append(np.array([np.sin(th) * np.cos(ph), np.sin(th) * np.sin(ph), np.cos(th)]))
    return -np.linalg.eigvalsh(bell_operator(*vecs)).max()


best = 0.0
for _ in range(12):  # several random starts
    res = minimize(neg_max_eig, rng.uniform(0, np.pi, 8), method="Nelder-Mead",
                   options={"xatol": 1e-9, "fatol": 1e-12, "maxiter": 20000})
    best = max(best, -res.fun)
rand_max = max(-neg_max_eig(rng.uniform(0, 2 * np.pi, 8)) for _ in range(20000))
print("\n5. Tsirelson: B^2 = 4 - [A0,A1]x[B0,B1] verified.")
print(f"   eigenvalues of B at optimal settings: {np.round(ev, 6).tolist()}")
print(f"   largest eigenvalue over 20000 random settings: {rand_max:.6f}")
print(f"   optimised over all settings: {best:.6f}   (2 sqrt2 = {2 * np.sqrt(2):.6f})")
assert rand_max <= 2 * np.sqrt(2) + 1e-9
assert abs(best - 2 * np.sqrt(2)) < 1e-6

# %% [markdown]
# ## 6. A small experiment: 245 trials
#
# Hensen et al. (2015) had 245 trials and found S = 2.42 +/- 0.20, with 196
# wins of the CHSH game. Model the state as a Werner state with visibility
# p = 2.42 / (2 sqrt 2) and repeat the 245-trial experiment many times.

# %%
n_delft = 245  # trials in the Delft experiment
S_delft = 2.42  # reported CHSH value
p_delft = S_delft / (2 * np.sqrt(2))  # equivalent Werner visibility
E_delft = S_delft / 4  # magnitude of each of the four correlations
sigma_pred = np.sqrt(4 * (1 - E_delft**2) / (n_delft / 4))  # README eq. (5.8)
reps = 4000  # number of repeated simulated experiments
S_rep = np.empty(reps)
for i in range(reps):
    S_rep[i] = -chsh_estimate(*run_quantum(a_opt, b_opt, n_delft, p_delft))[0]
print(f"\n6. 245-trial experiments on a Werner state with p = {p_delft:.4f}:")
print(f"   mean S = {S_rep.mean():.3f}, standard deviation = {S_rep.std(ddof=1):.3f}")
print(f"   predicted standard error from (5.8) = {sigma_pred:.3f}   (reported: 0.20)")
print(f"   fraction of repetitions with S <= 2: {np.mean(S_rep <= 2):.3f}")
assert abs(S_rep.mean() - S_delft) < 0.02
assert abs(S_rep.std(ddof=1) / sigma_pred - 1) < 0.1
assert abs(sigma_pred - 0.20) < 0.005  # the uncertainty reported by Hensen et al.
frac_no_violation = np.mean(S_rep <= 2)  # repetitions that would have shown no violation
assert abs(frac_no_violation - norm.cdf((2 - S_delft) / sigma_pred)) < 0.01  # Gaussian estimate, about 2%

k_wins = 196  # CHSH-game wins reported by Hensen et al.
p_win_lhv = 0.75  # maximum winning probability of any LHV model
p_win_qm = np.cos(np.pi / 8) ** 2  # Tsirelson: quantum maximum
p_value = binom.sf(k_wins - 1, n_delft, p_win_lhv)  # P(K >= 196 | LHV)
print(f"   CHSH game: LHV win probability <= {p_win_lhv}, quantum maximum {p_win_qm:.4f}")
print(f"   196 wins of 245 = {k_wins / n_delft:.3f};  S = 8(k/n) - 4 = {8 * k_wins / n_delft - 4:.3f}")
print(f"   binomial P(K >= 196 | n = 245, p = 3/4) = {p_value:.4f}")
assert abs(p_win_qm - (0.5 + np.sqrt(2) / 4)) < TOL
# the same tail summed term by term, and the value published by Hensen et al. (P = 0.039)
p_direct = sum(comb(n_delft, k) * p_win_lhv**k * (1 - p_win_lhv) ** (n_delft - k)
               for k in range(k_wins, n_delft + 1))
assert abs(p_value - p_direct) < 1e-12 and abs(p_value - 0.039) < 5e-4

# %% [markdown]
# ## 7. GHZ: a contradiction without inequalities

# %%
GHZ = np.zeros(8, dtype=complex)
GHZ[0] = GHZ[7] = 1 / np.sqrt(2)  # (|000> + |111>)/sqrt(2)


def kron3(P, Q, R):
    return np.kron(np.kron(P, Q), R)


ops = {"XXX": kron3(X, X, X), "XYY": kron3(X, Y, Y), "YXY": kron3(Y, X, Y), "YYX": kron3(Y, Y, X)}
expect = {"XXX": +1, "XYY": -1, "YXY": -1, "YYX": -1}
for name, op in ops.items():
    assert np.allclose(op @ GHZ, expect[name] * GHZ, atol=TOL)  # README eq. (6.2)
# the four operators commute, so the four values can be measured in one context each
for P, Q in product(ops.values(), repeat=2):
    assert np.allclose(comm(P, Q), 0, atol=TOL)
mermin = ops["XXX"] - ops["XYY"] - ops["YXY"] - ops["YYX"]
M_qm = np.vdot(GHZ, mermin @ GHZ).real
# local assignments: x_i, y_i = +-1 for each of the three particles
consistent = 0  # number of assignments reproducing all four quantum predictions
M_lhv_max = -np.inf
for x1, y1, x2, y2, x3, y3 in product([-1, 1], repeat=6):
    vals = {"XXX": x1 * x2 * x3, "XYY": x1 * y2 * y3, "YXY": y1 * x2 * y3, "YYX": y1 * y2 * x3}
    consistent += all(vals[k] == expect[k] for k in vals)
    M_lhv_max = max(M_lhv_max, vals["XXX"] - vals["XYY"] - vals["YXY"] - vals["YYX"])
print("\n7. GHZ state: XXX = +1, XYY = YXY = YYX = -1 (eigenvalue equations verified).")
print(f"   local assignments (of 64) reproducing all four: {consistent}")
print(f"   Mermin operator: quantum <M> = {M_qm:.1f}, LHV maximum = {M_lhv_max}")
assert consistent == 0 and abs(M_qm - 4) < TOL and M_lhv_max == 2

# %% [markdown]
# ## Figure

# %%
thetas = np.linspace(0, np.pi, 181)  # step angle of the settings chain (rad)


def chain_settings(th):
    """b1 = -th, a0 = 0, b0 = th, a1 = 2 th: three pairs at th, one at 3 th."""
    return (np.array([unit_xz(0.0), unit_xz(2 * th)]),
            np.array([unit_xz(th), unit_xz(-th)]))


def lhv_corr(a, b):
    """Analytic correlation of Bell's model: -(1 - 2 angle/pi)."""
    return -(1 - 2 * np.arccos(np.clip(a @ b, -1, 1)) / np.pi)


S_qm_curve = -3 * np.cos(thetas) + np.cos(3 * thetas)  # eq. (5.1): three pairs at theta, one at 3 theta
S_lhv_curve = np.empty_like(thetas)
for i, th in enumerate(thetas):
    a_s, b_s = chain_settings(th)
    S_lhv_curve[i] = (lhv_corr(a_s[0], b_s[0]) + lhv_corr(a_s[0], b_s[1])
                      + lhv_corr(a_s[1], b_s[0]) - lhv_corr(a_s[1], b_s[1]))
assert np.all(np.abs(S_lhv_curve) <= 2 + 1e-12)
assert abs(np.abs(S_qm_curve).max() - 2 * np.sqrt(2)) < 1e-12

th_pts = np.linspace(0, np.pi, 25)  # angles at which experiments are simulated
n_pts = 20_000  # trials per simulated point
Sq_pts, dSq_pts, Sl_pts, dSl_pts = [], [], [], []
for th in th_pts:
    a_s, b_s = chain_settings(th)
    s, ds, _ = chsh_estimate(*run_quantum(a_s, b_s, n_pts))
    Sq_pts.append(s)
    dSq_pts.append(ds)
    s, ds, _ = chsh_estimate(*run_lhv(a_s, b_s, n_pts))
    Sl_pts.append(s)
    dSl_pts.append(ds)
Sq_pts, dSq_pts, Sl_pts, dSl_pts = map(np.array, (Sq_pts, dSq_pts, Sl_pts, dSl_pts))
assert np.all(np.abs(Sq_pts - (-3 * np.cos(th_pts) + np.cos(3 * th_pts))) < 5 * dSq_pts + 1e-9)
assert np.all(np.abs(Sl_pts) <= 2 + 5 * dSl_pts + 1e-9)

fig, axs = plt.subplots(1, 3, figsize=(15, 4.4))
ax = axs[0]
ang = np.linspace(0, np.pi, 181)
ax.plot(np.degrees(ang), -np.cos(ang), label=r"quantum: $-\cos\theta_{ab}$", lw=2)
ax.plot(np.degrees(ang), -(1 - 2 * ang / np.pi), "--", label=r"Bell's LHV model: $-1+2\theta_{ab}/\pi$", lw=2)
ax.set_xlabel(r"angle between settings $\theta_{ab}$ (degrees)")
ax.set_ylabel(r"correlation $E(\mathbf{a},\mathbf{b})$")
ax.set_title("Singlet correlation")
ax.legend(fontsize=9)
ax.grid(alpha=0.3)

ax = axs[1]
ax.plot(np.degrees(thetas), S_qm_curve, lw=2, label="quantum (analytic)")
ax.plot(np.degrees(thetas), S_lhv_curve, "--", lw=2, label="Bell's LHV model (analytic)")
ax.errorbar(np.degrees(th_pts), Sq_pts, yerr=dSq_pts, fmt="o", ms=4, color="C0", label="quantum (sampled)")
ax.errorbar(np.degrees(th_pts), Sl_pts, yerr=dSl_pts, fmt="s", ms=4, color="C1", label="LHV (sampled)")
for yv in (2, -2):
    ax.axhline(yv, color="k", lw=1)
for yv in (2 * np.sqrt(2), -2 * np.sqrt(2)):
    ax.axhline(yv, color="C3", lw=1, ls=":")
ax.text(92, 2.08, "CHSH bound 2", fontsize=8)
ax.text(60, 2.9, r"Tsirelson $2\sqrt{2}$", fontsize=8, color="C3")
ax.set_ylim(-3.3, 3.3)
ax.set_xlabel(r"step angle $\theta$ of the settings chain (degrees)")
ax.set_ylabel("$S$")
ax.set_title("CHSH value, 20 000 trials per point")
ax.legend(fontsize=8, loc="lower right")
ax.grid(alpha=0.3)

ax = axs[2]
ax.hist(S_rep, bins=40, color="C0", alpha=0.8, density=True)
ax.axvline(2, color="k", lw=1.5, label="CHSH bound")
ax.axvline(S_delft, color="C3", lw=1.5, ls="--", label="Delft 2015: 2.42")
ax.set_xlabel("$S$ estimated from 245 trials")
ax.set_ylabel("probability density")
ax.set_title(f"245-trial experiments: std = {S_rep.std(ddof=1):.3f} (eq. 5.8: {sigma_pred:.3f})")
ax.legend(fontsize=9)
fig.tight_layout()
fig.savefig(FIG / "chsh_simulation.png", dpi=150, bbox_inches="tight")
plt.close(fig)

print("\nAll checks passed. Figure written to", FIG / "chsh_simulation.png")
