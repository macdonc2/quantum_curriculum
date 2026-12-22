"""Module 28, script 04: the Sachdev-Ye-Kitaev model at small N.

What the script computes
------------------------
The SYK Hamiltonian for N Majorana fermions (README eq. 10.1)

    H = sum_{i<j<k<l} J_ijkl chi_i chi_j chi_k chi_l,   {chi_i, chi_j} = delta_ij,
    J_ijkl independent Gaussians with mean 0 and variance 3! J^2 / N^3,

is built exactly in the 2^(N/2)-dimensional Fock space (Jordan-Wigner), one fermion-parity sector
at a time, and diagonalised for N = 16 ... 24.

Checks, each asserted:
1. The Majoranas obey {chi_i, chi_j} = delta_ij (N = 8, dense matrices).
2. Tr H^2 / dim = sum J_ijkl^2 / 16 exactly for each realisation, and its disorder average is
   C(N,4) 3! J^2 / (16 N^3).
3. The Bott-periodic symmetry classification (README Section 10): with the particle-hole operator P,
     N mod 8 = 0: GOE, no degeneracy;   N mod 8 = 2, 6: GUE, the two parity sectors are degenerate
     copies;   N mod 8 = 4: GSE, every level in a sector is doubly degenerate.
   Checked by comparing sector spectra and by the mean ratio of consecutive level spacings
   <r> = <min(s_n, s_{n+1}) / max(s_n, s_{n+1})> against the random-matrix values
   0.5307 (GOE), 0.5996 (GUE), 0.6744 (GSE); Poisson would give 2 ln 2 - 1 = 0.3863.
4. The spectral form factor g(t) = <|Z(it)|^2> / <Z(0)>^2 of one parity sector at N = 18 shows the
   dip, ramp and plateau; the plateau equals 1/dim for a non-degenerate spectrum.
5. The large-N zero-temperature entropy per Majorana, s0 = (1/2) ln 2 - int_0^{1/4} pi (1/2 - x) tan(pi x) dx
   = 0.2324 (Kitaev; Maldacena and Stanford 2016), evaluated by quadrature.

Units: energies in units of J (J = 1); time in units of 1/J.

Expect: all assertions pass in about 30 s; figure figures/syk_spectrum_and_chaos.png.

Run from the repository root:
  .venv/bin/python modules/28-curved-spacetime-holography/code/04_syk_spectrum_and_chaos.py
"""
# %%
import time
from itertools import combinations
from math import comb
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import quad

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)
rng = np.random.default_rng(1993)  # Sachdev and Ye, 1993
J = 1.0  # coupling scale (unit of energy)
t_start = time.time()

# %% [markdown]
# ## Majoranas as signed permutations of the Fock basis
#
# With n = N/2 qubits, chi_{2q} = (Z...Z X_q)/sqrt2 and chi_{2q+1} = (Z...Z Y_q)/sqrt2, the strings
# acting on qubits p < q.  Each chi maps a basis state |s> to phase * |s xor 2^q>; we store the
# target index and phase for every s, so products of Majoranas are compositions of arrays.


# %%
def majorana_tables(N):
    n = N // 2
    s = np.arange(2**n)
    tgt, ph = [], []
    for a in range(N):
        q = a // 2
        string = 1 - 2 * (np.bitwise_count(s & ((1 << q) - 1)).astype(np.int64) % 2)  # (-1)^(occupations below q)
        bit = ((s >> q) & 1).astype(np.int64)
        phase = string * (1.0 if a % 2 == 0 else 1j * (1 - 2 * bit)) / np.sqrt(2)
        tgt.append(s ^ (1 << q))
        ph.append(np.asarray(phase, dtype=complex))
    return np.array(tgt), np.array(ph)


def dense_majoranas(N):
    tgt, ph = majorana_tables(N)
    dim = 2 ** (N // 2)
    mats = []
    for a in range(N):
        M = np.zeros((dim, dim), dtype=complex)
        M[tgt[a], np.arange(dim)] = ph[a]
        mats.append(M)
    return mats


chis = dense_majoranas(8)
worst = max(np.max(np.abs(chis[i] @ chis[j] + chis[j] @ chis[i] - (i == j) * np.eye(16)))
            for i in range(8) for j in range(8))
print(f"Check 1: max |{{chi_i, chi_j}} - delta_ij| for N = 8: {worst:.1e}")
assert worst < 1e-14


def syk_sectors(N, couplings, sectors=(0, 1)):
    """Dense SYK Hamiltonian blocks in the requested fermion-parity sectors (0 even, 1 odd)."""
    n = N // 2
    dim = 2**n
    tgt, ph = majorana_tables(N)
    s_all = np.arange(dim)
    parity = np.bitwise_count(s_all).astype(np.int64) % 2
    pos = np.zeros(dim, dtype=np.int64)
    blocks = {}
    pairs = list(combinations(range(N), 2))
    # pair products chi_i chi_j as (target, phase) tables: apply chi_j first, then chi_i
    ptgt = {(i, j): tgt[i][tgt[j]] for i, j in pairs}
    pph = {(i, j): ph[j] * ph[i][tgt[j]] for i, j in pairs}
    for sec in sectors:
        states = s_all[parity == sec]
        ds = len(states)
        pos[states] = np.arange(ds)
        Hflat_re = np.zeros(ds * ds)
        Hflat_im = np.zeros(ds * ds)
        for (i, j) in pairs:
            kls = [(k, l) for (k, l) in pairs if k > j]
            if not kls:
                continue
            Jv = np.array([couplings[(i, j, k, l)] for (k, l) in kls])
            mid = np.array([ptgt[kl][states] for kl in kls])  # after chi_k chi_l
            phs = np.array([pph[kl][states] for kl in kls])
            out = ptgt[(i, j)][mid]
            val = Jv[:, None] * phs * pph[(i, j)][mid]
            idx = (pos[out] * ds + pos[states][None, :]).ravel()
            Hflat_re += np.bincount(idx, weights=val.real.ravel(), minlength=ds * ds)
            Hflat_im += np.bincount(idx, weights=val.imag.ravel(), minlength=ds * ds)
        blocks[sec] = (Hflat_re + 1j * Hflat_im).reshape(ds, ds)
    return blocks


def random_couplings(N):
    sd = np.sqrt(6.0 * J**2 / N**3)  # variance 3! J^2 / N^3
    return {q: rng.normal(0.0, sd) for q in combinations(range(N), 4)}


# %% [markdown]
# ## Checks 2 and 3: Tr H^2, degeneracies and level statistics


# %%
def r_values(levels):
    """Consecutive-spacing ratios from the central half of a sorted spectrum."""
    e = np.sort(levels)
    m = len(e)
    e = e[m // 4: 3 * m // 4]
    s = np.diff(e)
    return np.minimum(s[:-1], s[1:]) / np.maximum(s[:-1], s[1:])


def unique_levels(e, tol=1e-9):
    e = np.sort(e)
    keep = np.concatenate([[True], np.diff(e) > tol])
    return e[keep]


RMT = {"GOE": 0.5307, "GUE": 0.5996, "GSE": 0.6744}
expected = {0: "GOE", 2: "GUE", 4: "GSE", 6: "GUE"}
realisations = {16: 150, 18: 40, 20: 12, 22: 4, 24: 2}
r_mean = {}
r_all = {}
E0_per_N = {}
spectra24 = None
print("\nChecks 2-3: N, class, degeneracy pattern, <r>")
for N, nreal in realisations.items():
    rs, e0s = [], []
    for rep in range(nreal):
        Jc = random_couplings(N)
        both = (rep == 0)  # build both sectors once per N to check the degeneracy pattern
        blocks = syk_sectors(N, Jc, sectors=(0, 1) if both else (0,))
        H0 = blocks[0]
        assert np.allclose(H0, H0.conj().T, atol=1e-13)
        e_even = np.linalg.eigvalsh(H0)
        if both:
            e_odd = np.linalg.eigvalsh(blocks[1])
            dim = 2 ** (N // 2)
            trH2 = (np.sum(e_even**2) + np.sum(e_odd**2)) / dim
            sumJ2 = sum(v**2 for v in Jc.values())
            assert abs(trH2 - sumJ2 / 16) < 1e-12 * max(1, sumJ2)
            same = np.allclose(e_even, e_odd, atol=1e-9)
            deg_even = np.min(np.diff(e_even)) < 1e-9 and np.allclose(e_even[0::2], e_even[1::2], atol=1e-9)
            pattern = "GUE" if same else ("GSE" if deg_even else "GOE")
            assert pattern == expected[N % 8], (N, pattern)
            e0s.append(min(e_even[0], e_odd[0]) / N)
            if N == 24:
                spectra24 = np.concatenate([e_even, e_odd])
            print(f"  N = {N}: Tr H^2/dim = {trH2:.6f} = sum J^2/16 = {sumJ2/16:.6f};"
                  f" mean over disorder would be {comb(N,4)*6*J**2/(16*N**3):.6f}; pattern {pattern}")
        else:
            e0s.append(e_even[0] / N)
        lev = unique_levels(e_even) if expected[N % 8] == "GSE" else e_even
        rs.append(r_values(lev))
    r_all[N] = np.concatenate(rs)
    r_mean[N] = r_all[N].mean()
    E0_per_N[N] = np.mean(e0s)
    cls = expected[N % 8]
    print(f"           <r> = {r_mean[N]:.4f} from {len(r_all[N])} ratios; {cls} value {RMT[cls]:.4f};"
          f"  E0/N = {E0_per_N[N]:.4f} J")
    assert abs(r_mean[N] - RMT[cls]) < 0.02, (N, r_mean[N])

# %% [markdown]
# ## Check 4: spectral form factor at N = 18 (one parity sector)

# %%
N_sff, n_sff = 18, 40
ts = np.logspace(-1, 4, 400)  # time (units of 1/J)
num = np.zeros_like(ts)
den = 0.0
for rep in range(n_sff):
    e = np.linalg.eigvalsh(syk_sectors(N_sff, random_couplings(N_sff), sectors=(0,))[0])
    Z = np.exp(-1j * np.outer(ts, e)).sum(axis=1)
    num += np.abs(Z) ** 2
    den += len(e)
g = (num / n_sff) / (den / n_sff) ** 2
dim_s = 2 ** (N_sff // 2 - 1)
plateau = g[ts > 3000].mean()
print(f"\nCheck 4: SFF plateau {plateau:.5f} vs 1/dim = {1/dim_s:.5f}; minimum (dip) {g.min():.2e}")
assert abs(plateau * dim_s - 1) < 0.15

# %% [markdown]
# ## Check 5: large-N zero-temperature entropy

# %%
s0 = 0.5 * np.log(2) - quad(lambda x: np.pi * (0.5 - x) * np.tan(np.pi * x), 0, 0.25)[0]
print(f"\nCheck 5: s0 = (1/2) ln 2 - int ... = {s0:.4f} per Majorana (infinite-T value (1/2) ln 2 = {0.5*np.log(2):.4f})")
assert abs(s0 - 0.2324) < 5e-4

# Finite-N thermodynamics from the N = 24 spectrum: entropy per Majorana vs temperature
Ts = np.logspace(-2.3, 1, 120)  # temperature (units of J)
E = spectra24 - spectra24.min()
S_T = []
for T in Ts:
    w = np.exp(-E / T)
    Zt = w.sum()
    Em = (E * w).sum() / Zt
    S_T.append((np.log(Zt) + Em / T) / 24)
S_T = np.array(S_T)
print(f"  N = 24 entropy per Majorana: S/N = {S_T[-1]:.4f} at T = 10 J (max (1/2) ln 2 = 0.3466),"
      f" {np.interp(0.05, Ts, S_T):.4f} at T = 0.05 J")
assert abs(S_T[-1] - 0.5 * np.log(2)) < 0.01

# %% [markdown]
# ## Figure

# %%
fig, ax = plt.subplots(1, 3, figsize=(15, 4.3))
ax[0].hist(spectra24, bins=80, density=True, color="C0", alpha=0.8)
ax[0].set_xlabel(r"energy $E/J$")
ax[0].set_ylabel("density of states (normalised)")
ax[0].set_title(f"SYK, N = 24 (dim 4096): E0/N = {spectra24.min()/24:.4f} J")

rr = np.linspace(0, 1, 200)
Zs = {"GOE": (1, 8 / 27), "GUE": (2, 4 * np.pi / (81 * np.sqrt(3))), "GSE": (4, 4 * np.pi / (729 * np.sqrt(3)))}
for (cls, (b, Zb)), col in zip(Zs.items(), ["C0", "C1", "C2"]):
    # Atas et al. surmise P(r) for r in [0, inf); for r~ = min(r, 1/r) in [0, 1] the density doubles
    P = 2 * (rr + rr**2) ** b / (Zb * (1 + rr + rr**2) ** (1 + 1.5 * b))
    ax[1].plot(rr, P, color=col, lw=1.5, label=f"{cls} surmise")
for N, col in [(16, "C0"), (18, "C1"), (20, "C2")]:
    ax[1].hist(r_all[N], bins=25, range=(0, 1), density=True, histtype="step", color=col, lw=1.2,
               label=f"N = {N} ({expected[N % 8]}), <r> = {r_mean[N]:.3f}")
ax[1].plot(rr, 2 / (1 + rr) ** 2, "k:", lw=1, label="Poisson")
ax[1].set_xlabel(r"$\tilde r=\min(s_n,s_{n+1})/\max(s_n,s_{n+1})$")
ax[1].set_ylabel("probability density")
ax[1].set_title("level-spacing ratios: N mod 8 classification")
ax[1].legend(fontsize=7)

ax[2].loglog(ts, g, lw=1.2)
ax[2].axhline(1 / dim_s, color="k", ls="--", lw=1, label="plateau 1/dim")
ax[2].set_xlabel(r"time $Jt$")
ax[2].set_ylabel(r"$\langle |Z(it)|^2\rangle/\langle Z(0)\rangle^2$")
ax[2].set_title(f"spectral form factor, N = {N_sff}, {n_sff} samples")
ax[2].legend(fontsize=8)
fig.tight_layout()
fig.savefig(FIG / "syk_spectrum_and_chaos.png", dpi=150, bbox_inches="tight")
print("\nSaved", FIG / "syk_spectrum_and_chaos.png")
print(f"All checks passed in {time.time() - t_start:.1f} s.")
