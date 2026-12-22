# %% [markdown]
# # Module 29, script 04: PBR, Wigner's friend, Local Friendliness and Frauchiger-Renner
#
# Four no-go arguments worked through numerically: the Pusey-Barrett-Rudolph (PBR)
# measurement and its noise-robust bound; a simulated extended Wigner's-friend
# circuit with friends modelled as memory qubits; a linear-programming test of
# the Local Friendliness (LF) and Bell-local polytopes; and the Frauchiger-Renner
# probabilities. A check of the QBist form of the Born rule closes the script.

# %%
"""PBR, extended Wigner's friend circuit, LF vs Bell polytopes, Frauchiger-Renner.

Equations used (README numbering)
---------------------------------
(2.2)  QBist form of the Born rule with a SIC: q(j) = sum_i [(d+1) p(i) - 1/d] r(j|i)
(7.4)  PBR measurement basis for preparations |0>, |+>
(7.5)  noise-robust PBR bound: overlap omega <= sqrt(sum_k P(k | prep k))
(7.12) Frauchiger-Renner state (|h,down> + |t,up> + |t,down>)/sqrt(3); P(ok-bar, ok) = 1/12
(7.13) Local Friendliness conditions on P(a,b,c,d|x,y)

Checks
------
1. PBR: the four entangled basis vectors are orthonormal and each is orthogonal to
   one product preparation. With depolarising noise p, sum_k P(k|k) = 2p - p^2
   (analytic) and the bound rules out maximally psi-epistemic models for p < 0.0572.
2. Wigner's friend circuit: with friends as memory qubits coupled by CNOT, the
   superobservers' statistics equal those of measurements on the bare systems; a
   friend whose measurement really collapses gives different statistics.
3. LF and Bell polytopes by linear programming: with two settings per side they
   coincide (critical visibility 1/sqrt(2) for CHSH settings). With three settings
   LF is strictly larger (a PR box on the non-friend settings is LF but not
   Bell-local); the best quantum violation for Phi+ still has visibility 1/sqrt(2),
   and for some settings the LF violation is present but weaker than the Bell one.
4. Frauchiger-Renner: the three "certain" inferences have probability zero and
   the contradictory joint outcome has probability exactly 1/12.
5. QBism: the SIC form of the Born rule agrees with Tr(rho D_j) for random inputs.

What to expect
--------------
All assertions pass. Figure figures/pbr_lf.png. Runtime ~20 s.
"""
from itertools import product
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import linprog, minimize

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)
rng = np.random.default_rng(2929)

k0 = np.array([1, 0], complex); k1 = np.array([0, 1], complex)
kp = (k0 + k1) / np.sqrt(2); km = (k0 - k1) / np.sqrt(2)
I2 = np.eye(2)
X = np.array([[0, 1], [1, 0]], complex)
Y = np.array([[0, -1j], [1j, 0]])
Z = np.diag([1.0, -1.0]).astype(complex)
kron = np.kron

# %% [markdown]
# ## 1. PBR

# %%
xi = [
    (kron(k0, k1) + kron(k1, k0)) / np.sqrt(2),
    (kron(k0, km) + kron(k1, kp)) / np.sqrt(2),
    (kron(kp, k1) + kron(km, k0)) / np.sqrt(2),
    (kron(kp, km) + kron(km, kp)) / np.sqrt(2),
]
preps = [kron(k0, k0), kron(k0, kp), kron(kp, k0), kron(kp, kp)]
G = np.array([[np.vdot(a, b) for b in xi] for a in xi])
assert np.allclose(G, np.eye(4)), "PBR basis not orthonormal"
probs = np.array([[abs(np.vdot(x, s)) ** 2 for s in preps] for x in xi])   # rows: outcome k, cols: prep
print("PBR outcome probabilities (rows: outcome xi_k, columns: |00>,|0+>,|+0>,|++>):")
print(np.round(probs, 4))
assert np.allclose(np.diag(probs), 0)
assert np.allclose(probs.sum(axis=0), 1)


def pbr_sum(p):
    """sum_k P(outcome k | prep k) with each qubit depolarised by p."""
    tot = 0.0
    for k, (a, b) in enumerate([(k0, k0), (k0, kp), (kp, k0), (kp, kp)]):
        ra = (1 - p) * np.outer(a, a.conj()) + p * I2 / 2
        rb = (1 - p) * np.outer(b, b.conj()) + p * I2 / 2
        tot += np.real(xi[k].conj() @ kron(ra, rb) @ xi[k])
    return tot


ps = np.linspace(0, 0.3, 301)
S = np.array([pbr_sum(p) for p in ps])
assert np.allclose(S, 2 * ps - ps**2)
omega_bound = np.sqrt(S)                       # eq. (7.5)
omega_maxepi = 1 - (1 - ps) / np.sqrt(2)       # 1 - trace distance: maximally psi-epistemic overlap
p_star = 1 - np.sqrt(2) / 1.5                  # analytic crossing
i_star = np.argmax(omega_bound > omega_maxepi)
print(f"PBR rules out maximally psi-epistemic models for depolarising p < {p_star:.4f} "
      f"(grid crossing {ps[i_star]:.3f})")
assert abs(ps[i_star] - p_star) < 2e-3
# example: 1 % depolarising noise
print(f"  p = 0.01: sum = {pbr_sum(0.01):.4f}, overlap bound {np.sqrt(pbr_sum(0.01)):.3f} "
      f"vs maximally psi-epistemic {1-(0.99)/np.sqrt(2):.3f}")

# %% [markdown]
# ## 2. Extended Wigner's friend circuit
#
# Qubit order: S_A (Charlie's system), M_C (Charlie's memory), S_B, M_D.
# Charlie and Debbie measure Z by CNOT system -> memory. Alice with x = 1 reads
# Charlie's memory; with x = 2, 3 she undoes the CNOT and measures S_A along an
# angle in the x-z plane. Bob likewise.

# %%
def op_on(ops, n=4):
    """Tensor product placing 2x2 operators from a dict {qubit index: op} (others identity)."""
    out = np.array([[1.0 + 0j]])
    for q in range(n):
        out = kron(out, ops.get(q, I2))
    return out


def cnot(ctrl, targ, n=4):
    P0 = np.outer(k0, k0); P1 = np.outer(k1, k1)
    return op_on({ctrl: P0}, n) + op_on({ctrl: P1, targ: X}, n)


def proj_angle(theta, outcome):
    """Projector onto outcome 0 (+1) or 1 (-1) of cos(theta) Z + sin(theta) X."""
    Mop = np.cos(theta) * Z + np.sin(theta) * X
    return (I2 + (1 - 2 * outcome) * Mop) / 2


def lf_circuit(psi_AB, a_angles, b_angles, collapse=False):
    """p(a,b|x,y) for x,y in {0,1,2} (x=0: ask the friend). Shape (3,3,2,2)."""
    # embed the two-qubit state on (S_A, S_B) with memories in |0>
    full = np.zeros(16, complex)
    for i, j in product(range(2), range(2)):
        idx = (i << 3) | (0 << 2) | (j << 1) | 0
        full[idx] = psi_AB[2 * i + j]
    Uf = cnot(2, 3) @ cnot(0, 1)                 # both friends measure
    after = Uf @ full
    rho = np.outer(after, after.conj())
    if collapse:  # friends' measurements are real collapses: dephase memories
        Pm = [op_on({1: np.outer(k, k), 3: np.outer(l, l)}) for k in (k0, k1) for l in (k0, k1)]
        rho = sum(P @ rho @ P for P in Pm)
    out = np.zeros((3, 3, 2, 2))
    for x, y in product(range(3), range(3)):
        r = rho.copy()
        if x > 0:
            Ua = cnot(0, 1); r = Ua @ r @ Ua.conj().T
        if y > 0:
            Ub = cnot(2, 3); r = Ub @ r @ Ub.conj().T
        for a, b in product(range(2), range(2)):
            PA = {1: np.outer([k0, k1][a], [k0, k1][a])} if x == 0 else {0: proj_angle(a_angles[x], a)}
            PB = {3: np.outer([k0, k1][b], [k0, k1][b])} if y == 0 else {2: proj_angle(b_angles[y], b)}
            out[x, y, a, b] = np.real(np.trace(op_on({**PA, **PB}) @ r))
    return out


def bare_correlations(psi_AB, a_angles, b_angles):
    """Same experiment with no friends: x=0 is a Z measurement on the system itself."""
    out = np.zeros((3, 3, 2, 2))
    rho = np.outer(psi_AB, psi_AB.conj())
    for x, y in product(range(3), range(3)):
        for a, b in product(range(2), range(2)):
            PA = proj_angle(0.0 if x == 0 else a_angles[x], a)
            PB = proj_angle(0.0 if y == 0 else b_angles[y], b)
            out[x, y, a, b] = np.real(np.trace(kron(PA, PB) @ rho))
    return out


phi_plus = (kron(k0, k0) + kron(k1, k1)) / np.sqrt(2)
a_ang = [0.0, 2 * np.pi / 3, 4 * np.pi / 3]
b_ang = [0.0, np.pi / 3, -np.pi / 3]
p_friend = lf_circuit(phi_plus, a_ang, b_ang)
p_bare = bare_correlations(phi_plus, a_ang, b_ang)
assert np.allclose(p_friend, p_bare)
p_coll = lf_circuit(phi_plus, a_ang, b_ang, collapse=True)
print(f"friend circuit = bare system: True; with collapsing friends max change "
      f"{np.max(abs(p_coll - p_friend)):.3f}")
assert np.max(abs(p_coll - p_friend)) > 0.1
# Wigner's original: interference observable on (system, memory) of one friend
SM = (kron(k0, k0) + kron(k1, k1)) / np.sqrt(2)       # friend's lab after measuring |+>
P_int = np.outer(SM, SM.conj())
rho_unitary = P_int
rho_collapsed = 0.5 * (np.outer(kron(k0, k0), kron(k0, k0)) + np.outer(kron(k1, k1), kron(k1, k1)))
print(f"Wigner's interference test: P = {np.trace(P_int @ rho_unitary).real:.2f} (unitary friend), "
      f"{np.trace(P_int @ rho_collapsed).real:.2f} (collapsing friend)")


# %% [markdown]
# ## 3. LF and Bell polytopes by linear programming

# %%
def critical_visibility(pQ, nx, ny, kind):
    """Largest v such that v pQ + (1-v)/4 is in the LF or Bell-local set (v capped at 2).

    pQ has shape (nx, ny, 2, 2); setting 0 on each side is 'ask the friend'.
    """
    noise = np.full_like(pQ, 0.25)
    if kind == "bell":
        # joint distribution over (a_0..a_{nx-1}, b_0..b_{ny-1})
        strategies = list(product(range(2), repeat=nx + ny))
        nv = len(strategies) + 1
        A_eq, b_eq = [], []
        for x, y, a, b in product(range(nx), range(ny), range(2), range(2)):
            row = np.zeros(nv)
            for s_i, s in enumerate(strategies):
                if s[x] == a and s[nx + y] == b:
                    row[s_i] = 1
            row[-1] = -(pQ[x, y, a, b] - noise[x, y, a, b])
            A_eq.append(row); b_eq.append(noise[x, y, a, b])
        row = np.zeros(nv); row[:-1] = 1; A_eq.append(row); b_eq.append(1.0)
    else:
        # variables P(a,b,c,d|x,y)
        def vid(x, y, a, b, c, d_):
            return ((((x * ny + y) * 2 + a) * 2 + b) * 2 + c) * 2 + d_
        nP = nx * ny * 16
        nv = nP + 1
        A_eq, b_eq = [], []
        for x, y, a, b in product(range(nx), range(ny), range(2), range(2)):
            row = np.zeros(nv)
            for c, d_ in product(range(2), range(2)):
                row[vid(x, y, a, b, c, d_)] = 1
            row[-1] = -(pQ[x, y, a, b] - noise[x, y, a, b])
            A_eq.append(row); b_eq.append(noise[x, y, a, b])
        # local agency: sum_b P(a,b,c,d|x,y) independent of y; sum_a ... independent of x
        for x, a, c, d_ in product(range(nx), range(2), range(2), range(2)):
            for y in range(1, ny):
                row = np.zeros(nv)
                for b in range(2):
                    row[vid(x, y, a, b, c, d_)] += 1
                    row[vid(x, 0, a, b, c, d_)] -= 1
                A_eq.append(row); b_eq.append(0.0)
        for y, b, c, d_ in product(range(ny), range(2), range(2), range(2)):
            for x in range(1, nx):
                row = np.zeros(nv)
                for a in range(2):
                    row[vid(x, y, a, b, c, d_)] += 1
                    row[vid(0, y, a, b, c, d_)] -= 1
                A_eq.append(row); b_eq.append(0.0)
        bounds_fix = []
        # absoluteness of observed events: a = c when x = 0, b = d when y = 0
        for x, y, a, b, c, d_ in product(range(nx), range(ny), range(2), range(2), range(2), range(2)):
            if (x == 0 and a != c) or (y == 0 and b != d_):
                bounds_fix.append(vid(x, y, a, b, c, d_))
    A_eq = np.array(A_eq); b_eq = np.array(b_eq)
    bounds = [(0, None)] * (nv - 1) + [(0, 2)]
    if kind == "lf":
        for i in bounds_fix:
            bounds[i] = (0, 0)
    cvec = np.zeros(nv); cvec[-1] = -1
    res = linprog(cvec, A_eq=A_eq, b_eq=b_eq, bounds=bounds, method="highs")
    assert res.status == 0, res.message
    return res.x[-1]


def corr_from_angles(psi, aA, bB):
    """p(a,b|x,y) for arbitrary measurement angles (setting 0 = angle given, used as the friend)."""
    rho = np.outer(psi, psi.conj())
    out = np.zeros((len(aA), len(bB), 2, 2))
    for x, y in product(range(len(aA)), range(len(bB))):
        for a, b in product(range(2), range(2)):
            out[x, y, a, b] = np.real(np.trace(kron(proj_angle(aA[x], a), proj_angle(bB[y], b)) @ rho))
    return out


# two settings, CHSH-optimal angles; setting 0 on each side is the friend's measurement
p2 = corr_from_angles(phi_plus, [0.0, np.pi / 2], [np.pi / 4, -np.pi / 4])
v_bell2 = critical_visibility(p2, 2, 2, "bell")
v_lf2 = critical_visibility(p2, 2, 2, "lf")
print(f"two settings: critical visibility Bell {v_bell2:.6f}, LF {v_lf2:.6f}, 1/sqrt2 = {1/np.sqrt(2):.6f}")
assert abs(v_bell2 - 1 / np.sqrt(2)) < 1e-6 and abs(v_lf2 - v_bell2) < 1e-6


# three settings: optimise the angles to minimise the LF critical visibility
def v_lf_of(params):
    aA = [0.0, params[0], params[1]]
    bB = [params[2], params[3], params[4]]
    return critical_visibility(corr_from_angles(phi_plus, aA, bB), 3, 3, "lf")


best = None
for trial in range(4):
    x0 = rng.uniform(-np.pi, np.pi, 5)
    r = minimize(v_lf_of, x0, method="Nelder-Mead", options={"xatol": 1e-5, "fatol": 1e-7, "maxiter": 800})
    if best is None or r.fun < best.fun:
        best = r
aA_opt = [0.0, best.x[0], best.x[1]]; bB_opt = [best.x[2], best.x[3], best.x[4]]
p3 = corr_from_angles(phi_plus, aA_opt, bB_opt)
v_lf3 = critical_visibility(p3, 3, 3, "lf")
v_bell3 = critical_visibility(p3, 3, 3, "bell")
print(f"three settings (optimised angles, deg): Alice {np.round(np.degrees(aA_opt),1)}, "
      f"Bob {np.round(np.degrees(bB_opt),1)}")
print(f"  critical visibility: Bell-local {v_bell3:.4f}, Local Friendliness {v_lf3:.4f}")
assert v_lf3 < 1 - 1e-3          # quantum correlations violate LF
assert abs(v_lf3 - 1 / np.sqrt(2)) < 1e-3   # optimum: a CHSH violation that involves the friends' settings
assert v_bell3 <= v_lf3 + 1e-9   # the Bell-local set is contained in the LF set

# The LF set is strictly larger than the Bell-local set with three settings: a PR box
# among the two non-friend settings, with uniform random outcomes whenever a friend's
# setting is used, satisfies LF but is maximally Bell-nonlocal.
pr = np.full((3, 3, 2, 2), 0.25)
for x_, y_, a_, b_ in product((1, 2), (1, 2), range(2), range(2)):
    pr[x_, y_, a_, b_] = 0.5 if (a_ ^ b_) == ((x_ - 1) & (y_ - 1)) else 0.0
v_pr_bell = critical_visibility(pr, 3, 3, "bell")
v_pr_lf = critical_visibility(pr, 3, 3, "lf")
print(f"PR box on the non-friend settings: critical visibility Bell {v_pr_bell:.3f}, LF {v_pr_lf:.3f}")
assert abs(v_pr_bell - 0.5) < 1e-6 and v_pr_lf >= 1 - 1e-9

# A quantum example whose LF violation is weaker than its Bell violation but still present
aA_g = np.radians([0.0, 135.0, 90.0]); bB_g = np.radians([-45.0, 105.0, 180.0])
p_g = corr_from_angles(phi_plus, aA_g, bB_g)
v_g_bell = critical_visibility(p_g, 3, 3, "bell")
v_g_lf = critical_visibility(p_g, 3, 3, "lf")
print(f"example settings Alice (0, 135, 90) deg, Bob (-45, 105, 180) deg: "
      f"Bell {v_g_bell:.4f}, LF {v_g_lf:.4f}")
assert v_g_bell < v_g_lf - 0.03 and v_g_lf < 1 - 0.1

# %% [markdown]
# ## 4. Frauchiger-Renner

# %%
h, t = k0, k1           # coin: heads, tails
up, dn = k0, k1         # spin z
Psi = (kron(h, dn) + kron(t, up) + kron(t, dn)) / np.sqrt(3)
okbar = (h - t) / np.sqrt(2); ok = (dn - up) / np.sqrt(2)
p_okok = abs(np.vdot(kron(okbar, ok), Psi)) ** 2
p_h_up = abs(np.vdot(kron(h, up), Psi)) ** 2
p_okbar_dn = abs(np.vdot(kron(okbar, dn), Psi)) ** 2
p_t_ok = abs(np.vdot(kron(t, ok), Psi)) ** 2
print(f"FR: P(heads, up) = {p_h_up:.3g}, P(okbar, down) = {p_okbar_dn:.3g}, "
      f"P(tails, ok) = {p_t_ok:.3g}, P(okbar, ok) = {p_okok:.6f} (1/12 = {1/12:.6f})")
assert p_h_up < 1e-15 and p_okbar_dn < 1e-15 and p_t_ok < 1e-15
assert abs(p_okok - 1 / 12) < 1e-14

# %% [markdown]
# ## 5. QBism: the Born rule as a coherence condition, eq. (2.2)

# %%
d = 2
tet = np.array([[0, 0, 1], [2 * np.sqrt(2) / 3, 0, -1 / 3],
                [-np.sqrt(2) / 3, np.sqrt(2 / 3), -1 / 3], [-np.sqrt(2) / 3, -np.sqrt(2 / 3), -1 / 3]])
Pi = [(I2 + n[0] * X + n[1] * Y + n[2] * Z) / 2 for n in tet]
for i in range(4):
    for j in range(4):
        expected = 1.0 if i == j else 1 / (d + 1)
        assert abs(np.trace(Pi[i] @ Pi[j]).real - expected) < 1e-12
for trial in range(20):
    A = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
    rho = A @ A.conj().T; rho /= np.trace(rho)
    # random 3-outcome POVM
    Bs = [rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2)) for _ in range(3)]
    Es = [B @ B.conj().T for B in Bs]
    Ssum = sum(Es); w, V = np.linalg.eigh(Ssum); Sm = V @ np.diag(w ** -0.5) @ V.conj().T
    D = [Sm @ E @ Sm for E in Es]
    p = np.array([np.trace(rho @ P).real / d for P in Pi])            # SIC outcome probabilities
    r = np.array([[np.trace(P @ Dj).real for Dj in D] for P in Pi])    # r(j|i)
    q_qbism = ((d + 1) * p - 1 / d) @ r
    q_born = np.array([np.trace(rho @ Dj).real for Dj in D])
    assert np.allclose(q_qbism, q_born, atol=1e-12)
    # the classical law of total probability would give p @ r instead, which differs
print("QBist SIC form of the Born rule reproduces Tr(rho D) for 20 random states and POVMs")

# %% [markdown]
# ## Figure

# %%
fig, axs = plt.subplots(1, 2, figsize=(11, 4.2))
ax = axs[0]
ax.plot(ps, omega_bound, label=r"PBR bound $\sqrt{\sum_k P(k\vert k)}$")
ax.plot(ps, omega_maxepi, "--", label=r"maximally $\psi$-epistemic, $1-D_{\rm tr}$")
ax.axvline(p_star, color="grey", ls=":")
ax.set_xlabel("depolarising noise p per qubit")
ax.set_ylabel(r"overlap $\omega$ of $\mu_0$ and $\mu_+$")
ax.set_title("PBR: how much noise the argument tolerates")
ax.legend(fontsize=8)
ax = axs[1]
labels = ["CHSH, 2\nBell", "CHSH, 2\nLF", "optimum, 3\nBell", "optimum, 3\nLF",
          "example, 3\nBell", "example, 3\nLF"]
vals = [v_bell2, v_lf2, v_bell3, v_lf3, v_g_bell, v_g_lf]
ax.bar(labels, vals, color=["tab:blue", "tab:orange"] * 3)
ax.tick_params(axis="x", labelsize=7)
ax.axhline(1, color="k", lw=0.8)
for i, v in enumerate(vals):
    ax.text(i, v + 0.01, f"{v:.3f}", ha="center", fontsize=8)
ax.set_ylim(0.5, 1.05)
ax.set_ylabel("critical visibility (quantum violates if < 1)")
ax.set_title(r"$\Phi^+$ correlations against Bell and LF sets")
fig.tight_layout()
fig.savefig(FIG / "pbr_lf.png", dpi=150, bbox_inches="tight")
plt.close(fig)
print("figure written; all checks passed")
