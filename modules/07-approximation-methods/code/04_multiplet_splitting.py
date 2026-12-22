"""Module 07, script 04: splitting of a degenerate multiplet (degenerate perturbation theory).

Model: a particle on a sphere (rigid rotor).  In units of hbar^2/(2I) the unperturbed
Hamiltonian is H0 = L^2/hbar^2 with levels E_l = l(l+1), each (2l+1)-fold degenerate in m,
exactly the degeneracy of an Earth normal-mode multiplet nS_l or nT_l of a spherical,
non-rotating Earth.  The perturbation mimics the three things that split such a multiplet:

    V = -b L_z/hbar                     "rotation"     (frame rotating at rate b about z; shift -m b)
      + c20 Y_2^0(theta, phi)           "ellipticity"  (axisymmetric degree 2; shift a + c m^2)
      + eps * sum_{s,t} c_st Y_s^t      "lateral heterogeneity" (aspherical structure)

What is computed
----------------
1. The 5 x 5 splitting matrix of the l = 2 multiplet, H_mm' = <2 m|V|2 m'>   (README eq. 2.2),
   and its eigenvalues: first-order degenerate perturbation theory.
2. The second-order effective Hamiltonian
       H_eff = P V P + P V Q (E_l - H0)^(-1) Q V P                          (README eq. 2.3)
3. "Exact" eigenvalues from diagonalising H0 + V in the basis l <= 12.
Checks (assertions):
   * the error of first-order theory scales as eps^2, of second order as eps^3;
   * selection rules: structure of odd degree s, or of degree s > 2l, has no first-order
     effect on an isolated multiplet; odd-degree structure splits it at second order only;
   * the trace of the splitting matrix vanishes unless V has a degree-0 part (diagonal sum rule);
   * rotation alone gives the equally spaced (Zeeman) pattern, ellipticity adds a term
     proportional to m^2 - 2 (Wigner-Eckart; ratios 2 : -1 : -2 for |m| = 2, 1, 0 when l = 2);
   * for the real mode 0S2: singlet frequencies from f0 = 0.3093 mHz and Coriolis splitting
     parameter beta = 0.40.

Expect: all assertions pass; figure figures/multiplet_splitting.png (three panels).
"""
# %%
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.linalg import eigvalsh

try:  # SciPy >= 1.15
    from scipy.special import sph_harm_y

    def ylm(l, m, theta, phi):
        """Y_l^m(theta, phi), Condon-Shortley phase; theta colatitude, phi longitude."""
        return sph_harm_y(l, m, theta, phi)

except ImportError:  # older SciPy
    from scipy.special import sph_harm

    def ylm(l, m, theta, phi):
        return sph_harm(m, l, phi, theta)


# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)
rng = np.random.default_rng(7)  # seeded: the "Earth model" below is reproducible

# %% [markdown]
# ## Basis, quadrature and matrix elements

# %%
LMAX = 12  # largest angular degree kept in the "exact" diagonalisation
L0 = 2  # the multiplet studied (like 0S2: five singlets m = -2..2)
NTH, NPH = 48, 96  # Gauss-Legendre points in cos(theta), uniform points in phi
mu, wmu = np.polynomial.legendre.leggauss(NTH)  # nodes and weights in cos(theta)
phi = 2 * np.pi * np.arange(NPH) / NPH  # longitudes, rad
TH, PH = np.meshgrid(np.arccos(mu), phi, indexing="ij")
WQ = np.outer(wmu, np.full(NPH, 2 * np.pi / NPH))  # quadrature weights for the solid-angle integral, sr

LM = [(l, m) for l in range(LMAX + 1) for m in range(-l, l + 1)]  # basis labels
YB = np.array([ylm(l, m, TH, PH).ravel() for l, m in LM])  # basis functions on the grid
assert np.allclose(YB.conj() @ (WQ.ravel()[:, None] * YB.T), np.eye(len(LM)), atol=1e-12)  # orthonormality

E0 = np.array([l * (l + 1.0) for l, m in LM])  # unperturbed energies, units hbar^2/2I
MVAL = np.array([m for l, m in LM], dtype=float)  # L_z eigenvalues, units hbar
PIDX = np.array([i for i, (l, m) in enumerate(LM) if l == L0])  # the degenerate subspace P
QIDX = np.array([i for i, (l, m) in enumerate(LM) if l != L0])  # its complement Q


def real_structure(degrees, scale=1.0):
    """A random real function sum_{s,t} c_st Y_s^t on the grid, with the given degrees s."""
    v = np.zeros_like(TH)
    for s in degrees:
        v = v + scale * rng.normal() * ylm(s, 0, TH, PH).real
        for t in range(1, s + 1):
            c = scale * (rng.normal() + 1j * rng.normal()) / np.sqrt(2)
            v = v + 2 * (c * ylm(s, t, TH, PH)).real  # c_st Y_s^t + its complex conjugate partner
    rms = np.sqrt(np.sum(WQ * v**2) / (4 * np.pi))  # root-mean-square of v over the sphere
    return v / rms  # normalised to unit rms, so amplitudes are comparable between degrees


def matrix(v):
    """<l m|v|l' m'> for a function v(theta, phi) given on the grid."""
    mat = YB.conj() @ ((WQ * v).ravel()[:, None] * YB.T)
    return 0.5 * (mat + mat.conj().T)


def exact_multiplet(vmat):
    """The 2 L0 + 1 exact eigenvalues that grow out of the l = L0 multiplet (small V assumed)."""
    ev = eigvalsh(np.diag(E0) + vmat)
    lo = sum(2 * l + 1 for l in range(L0))  # number of levels below the multiplet
    return ev[lo : lo + 2 * L0 + 1]


def first_order(vmat):
    return L0 * (L0 + 1) + eigvalsh(vmat[np.ix_(PIDX, PIDX)])


def second_order(vmat):
    pvq = vmat[np.ix_(PIDX, QIDX)]
    resolvent = 1.0 / (L0 * (L0 + 1) - E0[QIDX])  # (E_l - H0)^(-1) on Q
    heff = vmat[np.ix_(PIDX, PIDX)] + (pvq * resolvent) @ pvq.conj().T
    return L0 * (L0 + 1) + eigvalsh(heff)


# %% [markdown]
# ## 1. Selection rules for an isolated multiplet

# %%
print("First-order splitting matrix of the l = 2 multiplet for structure of a single degree s:")
for s in range(0, 7):
    block = matrix(real_structure([s]))[np.ix_(PIDX, PIDX)]
    norm = np.linalg.norm(block)
    trace = np.trace(block).real
    print(f"  s = {s}: Frobenius norm = {norm:.3e},  trace = {trace:+.3e}")
    if s % 2 == 1 or s > 2 * L0:
        assert norm < 1e-12  # parity (odd s) and triangle rule (s > 2l): no first-order effect
    else:
        assert norm > 1e-3
    if s > 0:
        assert abs(trace) < 1e-12  # diagonal sum rule: only s = 0 moves the multiplet's centroid

# %% [markdown]
# ## 2. Rotation, ellipticity, heterogeneity: building up the splitting

# %%
B_ROT = 0.020  # "rotation" coefficient b: shift -m b, as in a frame rotating about z (units hbar^2/2I)
C20 = -0.060  # coefficient of Y_2^0, "ellipticity" (units hbar^2/2I)
EPS_HET = 0.030  # amplitude of the "lateral heterogeneity" (units hbar^2/2I)
v_rot = np.diag(-B_ROT * MVAL)
v_ell = matrix(C20 * ylm(2, 0, TH, PH).real)
v_het = matrix(real_structure([2, 4, 1, 3]))  # even and odd degrees, unit amplitude

m_p = np.arange(-L0, L0 + 1)
e_rot = first_order(v_rot) - 6.0
assert np.allclose(np.sort(e_rot), B_ROT * m_p)  # Zeeman pattern: equally spaced, spacing b
# axisymmetric degree-2 structure: <2m|Y_2^0|2m> = -(1/7) sqrt(5/(4 pi)) (m^2 - 2)  (Wigner-Eckart)
diag_ell = np.diag(v_ell[np.ix_(PIDX, PIDX)]).real
expected_ell = -C20 * np.sqrt(5 / (4 * np.pi)) * (m_p**2 - 2) / 7
assert np.allclose(diag_ell, expected_ell, atol=1e-12)
print("\nEllipticity-like term: first-order shifts <2m|c20 Y_2^0|2m> for m = -2..2:")
print("  ", np.round(diag_ell, 6), " (proportional to m^2 - 2; ratios 2 : -1 : -2 : -1 : 2 times a constant)")

stages = [
    ("degenerate", np.zeros_like(v_rot)),
    ("+ rotation", v_rot),
    ("+ ellipticity", v_rot + v_ell),
    ("+ heterogeneity", v_rot + v_ell + EPS_HET * v_het),
]
print("\nSinglet energies (units hbar^2/2I) as perturbations are added: first order / second order / exact")
for name, vm in stages[1:]:
    print(f"  {name:16s} 1st: {np.round(first_order(vm), 5)}")
    print(f"  {'':16s} 2nd: {np.round(second_order(vm), 5)}")
    print(f"  {'':16s} exact: {np.round(exact_multiplet(vm), 5)}")

# %% [markdown]
# ## 3. Error scaling of first- and second-order degenerate perturbation theory

# %%
eps_list = np.logspace(-3, -0.7, 14)  # perturbation strengths (units hbar^2/2I)
v_gen = v_rot / B_ROT + v_ell / abs(C20) + v_het  # a generic perturbation with O(1) coefficients
err1, err2 = [], []
for eps in eps_list:
    ex = exact_multiplet(eps * v_gen)
    err1.append(np.max(np.abs(first_order(eps * v_gen) - ex)))
    err2.append(np.max(np.abs(second_order(eps * v_gen) - ex)))
err1, err2 = np.array(err1), np.array(err2)
slope1 = np.polyfit(np.log(eps_list[:8]), np.log(err1[:8]), 1)[0]
slope2 = np.polyfit(np.log(eps_list[:8]), np.log(err2[:8]), 1)[0]
print(f"\nError scaling with perturbation strength: first order ~ eps^{slope1:.2f}, second order ~ eps^{slope2:.2f}")
assert abs(slope1 - 2) < 0.1 and abs(slope2 - 3) < 0.15

# odd-degree structure only: no first-order splitting, second-order splitting ~ eps^2
v_odd = matrix(real_structure([1, 3]))
split_exact, split_2nd = [], []
for eps in eps_list:
    ex = exact_multiplet(eps * v_odd)
    split_exact.append(ex.max() - ex.min())
    so = second_order(eps * v_odd)
    split_2nd.append(so.max() - so.min())
split_exact, split_2nd = np.array(split_exact), np.array(split_2nd)
slope_odd = np.polyfit(np.log(eps_list[:8]), np.log(split_exact[:8]), 1)[0]
print(f"Odd-degree structure only: width of the multiplet ~ eps^{slope_odd:.2f} (first order predicts zero)")
assert np.allclose(first_order(0.1 * v_odd), 6.0, atol=1e-12)
assert abs(slope_odd - 2) < 0.05
assert abs(split_2nd[0] / split_exact[0] - 1) < 1e-3

# %% [markdown]
# ## 4. The real thing: rotational splitting of the Earth's mode 0S2
#
# First-order Coriolis splitting (README eq. 2.6), in this curriculum's convention
# exp(i(m phi - omega t)), for which m > 0 is a pattern travelling eastward (prograde):
#     f_m = f_0 - m * beta * Omega/(2 pi).
# Much of the seismological literature uses exp(+i omega t), which swaps the sign of m.

# %%
F0_0S2 = 0.3093e-3  # degenerate frequency of 0S2 (PREM period about 3233 s), Hz
BETA_0S2 = 0.40  # Coriolis splitting parameter of 0S2 (dimensionless; PREM value is close to 0.40)
SIDEREAL_DAY = 86164.1  # s
f_rot = 1.0 / SIDEREAL_DAY  # Earth's rotation frequency Omega/2pi, Hz
df = BETA_0S2 * f_rot  # spacing between adjacent singlets, Hz
print(f"\n0S2: Omega/2pi = {f_rot*1e6:.3f} microHz, singlet spacing beta*Omega/2pi = {df*1e6:.2f} microHz")
for m in m_p:
    f_m = F0_0S2 - m * df
    print(f"  m = {m:+d}: f = {f_m*1e3:.5f} mHz,  period = {1/f_m:.0f} s")
print(f"  record length needed to resolve adjacent singlets ~ 1/df = {1/df/3600:.0f} h")
assert abs(df * 1e6 - 4.64) < 0.01
assert 55 < 1 / df / 3600 < 65

# %% [markdown]
# ## Figure

# %%
fig, axes = plt.subplots(1, 3, figsize=(16, 4.6))
ax = axes[0]
for i, (name, vm) in enumerate(stages):
    levels = exact_multiplet(vm)
    for e in levels:
        ax.plot([i - 0.3, i + 0.3], [e, e], "k-", lw=1.6)
    if i > 0:
        prev = exact_multiplet(stages[i - 1][1])
        if i == 1:
            prev = np.full_like(levels, 6.0)
        for e_a, e_b in zip(prev, levels):
            ax.plot([i - 0.7, i - 0.3], [e_a, e_b], color="gray", lw=0.5)
ax.set_xticks(range(len(stages)))
ax.set_xticklabels([s[0] for s in stages], fontsize=8)
ax.set_ylabel(r"energy  ($\hbar^2/2I$)")
ax.set_title(r"$\ell = 2$ multiplet: five singlets")

ax = axes[1]
ax.loglog(eps_list, err1, "o-", label="first order (splitting matrix)")
ax.loglog(eps_list, err2, "s-", label="second order (effective Hamiltonian)")
ax.loglog(eps_list, err1[0] * (eps_list / eps_list[0]) ** 2, "k:", lw=0.8, label=r"$\propto\epsilon^2$, $\epsilon^3$")
ax.loglog(eps_list, err2[0] * (eps_list / eps_list[0]) ** 3, "k:", lw=0.8)
ax.set_xlabel(r"perturbation strength $\epsilon$  ($\hbar^2/2I$)")
ax.set_ylabel(r"max error of singlet energies  ($\hbar^2/2I$)")
ax.set_title("Degenerate perturbation theory against exact")
ax.legend(fontsize=8)

ax = axes[2]
ax.loglog(eps_list, split_exact, "o-", label="exact width of multiplet")
ax.loglog(eps_list, split_2nd, "k--", lw=1, label="second-order effective Hamiltonian")
ax.set_xlabel(r"amplitude $\epsilon$ of odd-degree ($s = 1, 3$) structure  ($\hbar^2/2I$)")
ax.set_ylabel(r"splitting width  ($\hbar^2/2I$)")
ax.set_title("Odd-degree structure: invisible at first order")
ax.legend(fontsize=8)
fig.tight_layout()
fig.savefig(FIG / "multiplet_splitting.png", dpi=150, bbox_inches="tight")
print("\nAll checks passed.")
