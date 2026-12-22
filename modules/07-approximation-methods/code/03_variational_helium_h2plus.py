"""Module 07, script 03: the variational method for helium and for the H2+ molecular ion.

Atomic units throughout (hartree E_h = 27.2114 eV, bohr a_0 = 0.529177 Angstrom); the
conversion to eV uses scipy.constants.

Part A. Helium ground state (non-relativistic, infinitely heavy nucleus)
    H = -(1/2)(del_1^2 + del_2^2) - Z/r_1 - Z/r_2 + 1/r_12                  (README eq. W1.1)
  * first-order perturbation theory:  E = -Z^2 + (5/8) Z                    (README eq. W1.2)
  * one-parameter variational (screened charge zeta):
        E(zeta) = zeta^2 - 2 Z zeta + (5/8) zeta,  zeta* = Z - 5/16         (README eq. W1.3)
  * Hylleraas expansions in s = r_1 + r_2, t = r_1 - r_2, u = r_12:
        psi = exp(-zeta s) * sum c_{lmn} s^l t^(2m) u^n ,   l + 2m + n <= Omega
    Rayleigh-Ritz (README eq. 4.3) in this basis, with zeta optimised.  All integrals
    are elementary:  int_0^inf ds int_0^s du int_0^u dt  s^a u^b t^c exp(-2 zeta s)
                     = (a+b+c+2)! / ((c+1)(b+c+2)(2 zeta)^(a+b+c+3)).
  Checks: the single-term result reproduces (27/16)^2; Hylleraas' three-term function
  (1, u, t^2) gives -2.9024 E_h; every enlargement of the basis lowers the energy and
  none goes below the exact non-relativistic value -2.903724377 E_h.

Part B. H2+ at fixed nuclei (Born-Oppenheimer electronic problem, README section 6)
  * LCAO with 1s orbitals, exponent 1 and optimised exponent (Finkelstein-Horowitz);
  * Rayleigh-Ritz in prolate spheroidal coordinates, which converges to the exact
    electronic energy; used here as the reference.
  Checks: LCAO gives R_e = 2.49 a_0, D_e = 1.76 eV; optimised exponent zeta = 1.24 at
  R = 2.00 a_0 with D_e = 2.35 eV; the converged value at R = 2 a_0 is -0.6026342 E_h
  (D_e = 2.79 eV); and the virial theorem <T> = -E holds at the minimum of the
  scaled-exponent curve (it is enforced by optimising a scale parameter).

Expect: all assertions pass; figure figures/variational_helium_h2plus.png.
"""
# %%
from itertools import product
from math import factorial
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import constants as const
from scipy.linalg import eigh
from scipy.optimize import minimize_scalar

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)

HARTREE_EV = const.physical_constants["Hartree energy in eV"][0]  # eV per hartree
E_HE_EXACT = -2.903724377  # exact non-relativistic helium ground-state energy, hartree (Pekeris 1959 and later)
# experiment: sum of the first and second ionisation energies of 4He (NIST): 24.5874 + 54.4178 eV
E_HE_EXPT_EV = -(24.587389 + 54.417765)

# %% [markdown]
# ## A. Helium
#
# With psi real and even in t, the energy functional in Hylleraas coordinates is
# E = (M - L)/N (hartree) with
#   N = int u (s^2 - t^2) psi^2
#   L = int (4 Z s u - s^2 + t^2) psi^2                              (minus the potential energy)
#   M = int { u (s^2 - t^2) [psi_s^2 + psi_t^2 + psi_u^2]
#             + 2 psi_u [ s (u^2 - t^2) psi_s + t (s^2 - u^2) psi_t ] }   (kinetic energy)
# over 0 <= t <= u <= s < infinity.

# %%
Poly = dict  # polynomial in (s, u, t): {(a, b, c): coefficient} meaning coeff * s^a u^b t^c


def pmul(p, q):
    out = {}
    for (a1, b1, c1), v1 in p.items():
        for (a2, b2, c2), v2 in q.items():
            key = (a1 + a2, b1 + b2, c1 + c2)
            out[key] = out.get(key, 0.0) + v1 * v2
    return out


def padd(*ps):
    out = {}
    for p in ps:
        for key, v in p.items():
            out[key] = out.get(key, 0.0) + v
    return out


def pscale(p, f):
    return {key: f * v for key, v in p.items()}


def integrate(p, zeta):
    """int_0^inf ds int_0^s du int_0^u dt p(s,u,t) exp(-2 zeta s)."""
    tot = 0.0
    for (a, b, c), v in p.items():
        if v != 0.0:
            n = a + b + c + 2
            tot += v * factorial(n) / ((c + 1) * (b + c + 2) * (2 * zeta) ** (n + 1))
    return tot


def derivs(l, m, n, zeta):
    """Polynomial parts of f, f_s, f_u, f_t for f = s^l t^(2m) u^n exp(-zeta s).

    Negative powers never appear because each derivative term carries a factor l, n or 2m.
    """
    f = {(l, n, 2 * m): 1.0}
    fs = {(l, n, 2 * m): -zeta}
    if l > 0:
        fs[(l - 1, n, 2 * m)] = float(l)
    fu = {(l, n - 1, 2 * m): float(n)} if n > 0 else {}
    ft = {(l, n, 2 * m - 1): float(2 * m)} if m > 0 else {}
    return f, fs, fu, ft


S2, T2, U1, U2 = {(2, 0, 0): 1.0}, {(0, 0, 2): 1.0}, {(0, 1, 0): 1.0}, {(0, 2, 0): 1.0}
VOL = pmul(U1, padd(S2, pscale(T2, -1.0)))  # u (s^2 - t^2)
W_S = pmul({(1, 0, 0): 1.0}, padd(U2, pscale(T2, -1.0)))  # s (u^2 - t^2)
W_T = pmul({(0, 0, 1): 1.0}, padd(S2, pscale(U2, -1.0)))  # t (s^2 - u^2)


def helium_matrices(basis, zeta, Z):
    """Hamiltonian and overlap matrices (hartree, a_0^6 units cancel in the ratio)."""
    nb = len(basis)
    H = np.zeros((nb, nb))
    S = np.zeros((nb, nb))
    d = [derivs(l, m, n, zeta) for (l, m, n) in basis]
    pot = padd({(1, 1, 0): -4.0 * Z}, S2, pscale(T2, -1.0))  # -(4 Z s u - s^2 + t^2)
    for i in range(nb):
        fi, fis, fiu, fit = d[i]
        for j in range(i, nb):
            fj, fjs, fju, fjt = d[j]
            grad = padd(pmul(fis, fjs), pmul(fit, fjt), pmul(fiu, fju))
            cross = padd(
                pmul(W_S, padd(pmul(fiu, fjs), pmul(fju, fis))),
                pmul(W_T, padd(pmul(fiu, fjt), pmul(fju, fit))),
            )  # symmetrised 2 psi_u [ ... ] term
            kin = padd(pmul(VOL, grad), cross)
            H[i, j] = H[j, i] = integrate(padd(kin, pmul(pot, pmul(fi, fj))), zeta)
            S[i, j] = S[j, i] = integrate(pmul(VOL, pmul(fi, fj)), zeta)
    return H, S


def helium_energy(basis, zeta, Z=2.0):
    H, S = helium_matrices(basis, zeta, Z)
    return eigh(H, S, eigvals_only=True)[0]


def hylleraas_basis(omega):
    """All (l, m, n) with l + 2m + n <= omega: terms s^l t^(2m) u^n."""
    return [(l, m, n) for l, m, n in product(range(omega + 1), repeat=3) if l + 2 * m + n <= omega]


def optimise(basis, Z=2.0):
    res = minimize_scalar(lambda z: helium_energy(basis, z, Z), bounds=(0.6 * Z, 1.2 * Z), method="bounded",
                          options={"xatol": 1e-7})
    return res.x, res.fun


Z_HE = 2.0  # nuclear charge of helium
e_unperturbed = -(Z_HE**2)  # two non-interacting 1s electrons, hartree
e_first_order = -(Z_HE**2) + 5 * Z_HE / 8  # first-order perturbation theory, hartree
zeta1, e1 = optimise([(0, 0, 0)])
print("Helium ground state (hartree / eV)")
print(f"  zeroth order (no repulsion)         {e_unperturbed:10.6f}  {e_unperturbed*HARTREE_EV:9.3f}")
print(f"  first-order perturbation theory     {e_first_order:10.6f}  {e_first_order*HARTREE_EV:9.3f}")
print(f"  1-parameter variational, zeta={zeta1:.5f} {e1:10.6f}  {e1*HARTREE_EV:9.3f}")
assert abs(zeta1 - 27 / 16) < 1e-5 and abs(e1 + (27 / 16) ** 2) < 1e-9  # analytic result (W1.3)
# check the machinery against the closed form E(zeta) = zeta^2 - 2 Z zeta + 5 zeta/8 off the minimum
for z in (1.3, 2.0):
    assert abs(helium_energy([(0, 0, 0)], z) - (z**2 - 2 * Z_HE * z + 5 * z / 8)) < 1e-10

results = [(1, zeta1, e1)]
hyl3 = [(0, 0, 0), (0, 0, 1), (0, 1, 0)]  # Hylleraas 1929: 1, u, t^2
zeta3, e3 = optimise(hyl3)
results.append((3, zeta3, e3))
print(f"  Hylleraas 3 terms (1,u,t^2), zeta={zeta3:.4f} {e3:10.6f}  {e3*HARTREE_EV:9.3f}")
assert abs(e3 - (-2.90244)) < 2e-5  # Hylleraas' classic three-parameter value

for omega in (2, 3, 4, 5):
    basis = hylleraas_basis(omega)
    z_opt, e_opt = optimise(basis)
    results.append((len(basis), z_opt, e_opt))
    print(f"  Hylleraas Omega={omega} ({len(basis):2d} terms), zeta={z_opt:.4f} {e_opt:10.6f}  {e_opt*HARTREE_EV:9.3f}")
print(f"  exact non-relativistic              {E_HE_EXACT:10.6f}  {E_HE_EXACT*HARTREE_EV:9.3f}")
print(f"  experiment (-(I_1 + I_2), 4He)                  {E_HE_EXPT_EV:9.3f}")

energies = np.array([r[2] for r in results])
assert np.all(np.diff(energies) < 0)  # each larger basis lowers the bound (Hylleraas-Undheim-MacDonald)
assert np.all(energies > E_HE_EXACT)  # and all are upper bounds
assert energies[-1] - E_HE_EXACT < 2e-5  # 34 terms: within 20 microhartree of exact

# Z = 1: the hydride ion H-.  Bound only if E < -1/2 (H atom + free electron).
_, e_hminus_1 = optimise([(0, 0, 0)], Z=1.0)
_, e_hminus_3 = optimise(hyl3, Z=1.0)
print(f"\nH- (Z = 1): 1 parameter E = {e_hminus_1:.5f} (> -0.5: unbound!),  3 terms E = {e_hminus_3:.5f} (< -0.5: bound)")
assert abs(e_hminus_1 + (11 / 16) ** 2) < 1e-8 and e_hminus_1 > -0.5 and e_hminus_3 < -0.5

# %% [markdown]
# ## B. H2+ at fixed internuclear distance R
#
# LCAO: psi = phi_A + phi_B, phi = sqrt(zeta^3/pi) exp(-zeta r).  With w = zeta R:
#   S   = exp(-w) (1 + w + w^2/3)
#   <A|1/r_B|A> = zeta [1/w - exp(-2w) (1 + 1/w)]
#   <B|1/r_A|A> = zeta exp(-w) (1 + w)
#   H_AA = zeta^2/2 - zeta - <A|1/r_B|A> + 1/R
#   H_AB = -(zeta^2/2) S + (zeta - 2) <B|1/r_A|A> + S/R
#   E_+  = (H_AA + H_AB) / (1 + S)                                         (README eq. W4.1)

# %%


def lcao_energy(R, zeta=1.0):
    w = zeta * R
    S = np.exp(-w) * (1 + w + w**2 / 3)  # overlap integral
    J = zeta * (1 / w - np.exp(-2 * w) * (1 + 1 / w))  # <A|1/r_B|A>
    K = zeta * np.exp(-w) * (1 + w)  # <B|1/r_A|A>
    h_aa = zeta**2 / 2 - zeta - J + 1 / R
    h_ab = -(zeta**2) / 2 * S + (zeta - 2) * K + S / R
    return (h_aa + h_ab) / (1 + S), (h_aa - h_ab) / (1 - S)


def lcao_scaled(R):
    res = minimize_scalar(lambda z: lcao_energy(R, z)[0], bounds=(0.4, 2.5), method="bounded", options={"xatol": 1e-9})
    return res.x, res.fun


# Rayleigh-Ritz in prolate spheroidal coordinates xi = (r_A + r_B)/R, eta = (r_A - r_B)/R,
# basis xi^m eta^(2n) exp(-delta xi); sigma_g symmetry. Quadrature is exact for these integrands.
XL, WL = np.polynomial.laguerre.laggauss(60)  # Gauss-Laguerre nodes/weights for int_0^inf e^-x f
XG, WG = np.polynomial.legendre.leggauss(40)  # Gauss-Legendre nodes/weights on [-1, 1]


def spheroidal_energy(R, delta=None, mmax=5, nmax=4):
    """Lowest sigma_g energy of H2+ (electronic + 1/R), hartree.

    delta is the exponential decay constant in xi.  The exact solution decays as
    exp(-p xi) with p = (R/2) sqrt(-2 E_el); the default uses the scaled-LCAO estimate of E_el.
    """
    if delta is None:
        delta = 0.5 * R * np.sqrt(-2 * (lcao_scaled(R)[1] - 1 / R))
    xi = 1 + XL / (2 * delta)  # xi in [1, inf); weight exp(-2 delta (xi-1)) absorbed
    wxi = WL / (2 * delta)
    XI, ETA = np.meshgrid(xi, XG, indexing="ij")
    W2 = np.outer(wxi, WG)
    funcs, dxi, deta = [], [], []
    for m in range(mmax + 1):
        for n in range(nmax + 1):
            funcs.append(XI**m * ETA ** (2 * n))  # exp(-delta xi) factored out
            dxi.append((m * XI ** (m - 1) if m > 0 else 0.0) * ETA ** (2 * n) - delta * XI**m * ETA ** (2 * n))
            deta.append(XI**m * (2 * n) * ETA ** (2 * n - 1) if n > 0 else np.zeros_like(XI))
    nb = len(funcs)
    H = np.zeros((nb, nb))
    S = np.zeros((nb, nb))
    for i in range(nb):
        for j in range(i, nb):
            kin = 0.5 * (R / 2) * np.sum(W2 * ((XI**2 - 1) * dxi[i] * dxi[j] + (1 - ETA**2) * deta[i] * deta[j]))
            pot = -(R**2 / 2) * np.sum(W2 * XI * funcs[i] * funcs[j])
            ovl = (R / 2) ** 3 * np.sum(W2 * (XI**2 - ETA**2) * funcs[i] * funcs[j])
            H[i, j] = H[j, i] = kin + pot
            S[i, j] = S[j, i] = ovl
    return eigh(H, S, eigvals_only=True)[0] + 1 / R


R_GRID = np.linspace(0.8, 8.0, 145)  # internuclear distances, bohr
e_lcao = np.array([lcao_energy(R)[0] for R in R_GRID])
e_anti = np.array([lcao_energy(R)[1] for R in R_GRID])
scaled = [lcao_scaled(R) for R in R_GRID]
e_scaled = np.array([s[1] for s in scaled])
e_ref = np.array([spheroidal_energy(R) for R in R_GRID])

E_H = -0.5  # energy of H(1s) + bare proton at infinite separation, hartree


def minimum(fun):
    res = minimize_scalar(fun, bounds=(1.2, 4.0), method="bounded", options={"xatol": 1e-8})
    return res.x, res.fun


re_lcao, emin_lcao = minimum(lambda R: lcao_energy(R)[0])
re_sc, emin_sc = minimum(lambda R: lcao_scaled(R)[1])
re_ref, emin_ref = minimum(spheroidal_energy)
zeta_at_min = lcao_scaled(re_sc)[0]
A0_ANGSTROM = const.physical_constants["Bohr radius"][0] * 1e10
print("\nH2+ ground state (sigma_g):   R_e (a_0)   R_e (Angstrom)   E_min (hartree)   D_e (eV)")
for name, r, e in [("LCAO, zeta = 1", re_lcao, emin_lcao), (f"LCAO, zeta = {zeta_at_min:.4f}", re_sc, emin_sc),
                   ("spheroidal Rayleigh-Ritz", re_ref, emin_ref)]:
    print(f"  {name:26s} {r:7.4f}     {r*A0_ANGSTROM:7.4f}        {e:10.6f}      {(E_H-e)*HARTREE_EV:6.3f}")

e_ref_2 = spheroidal_energy(2.0)
print(f"  spheroidal Rayleigh-Ritz at R = 2: {e_ref_2:.7f} hartree (literature exact: -0.6026342)")
assert abs(e_ref_2 - (-0.6026342)) < 2e-7
assert abs(spheroidal_energy(2.0, mmax=7, nmax=5) - e_ref_2) < 1e-7  # converged in basis size
assert abs(re_lcao - 2.49) < 0.01 and abs((E_H - emin_lcao) * HARTREE_EV - 1.76) < 0.01
assert abs(re_sc - 2.00) < 0.01 and abs((E_H - emin_sc) * HARTREE_EV - 2.35) < 0.01
assert abs(zeta_at_min - 1.238) < 2e-3
assert abs(re_ref - 1.997) < 2e-3 and abs((E_H - emin_ref) * HARTREE_EV - 2.793) < 2e-3
assert np.all(e_lcao >= e_scaled - 1e-12) and np.all(e_scaled >= e_ref - 1e-9)  # variational ordering

# Virial theorem at the minimum of the scaled calculation: optimising a scale parameter enforces
# 2<T> + <V> = -R dE/dR, which vanishes at R_e.  Check via E = -<T> there.
w = zeta_at_min * re_sc
S_ = np.exp(-w) * (1 + w + w**2 / 3)
t_aa = zeta_at_min**2 / 2  # <A|T|A>
t_ab = zeta_at_min**2 * (-0.5 * S_ + np.exp(-w) * (1 + w))  # <B|T|A> = -(zeta^2/2) S + zeta <B|1/r_A|A>
t_mean = (t_aa + t_ab) / (1 + S_)
print(f"  virial check at R_e (scaled LCAO): <T> = {t_mean:.6f}, -E = {-emin_sc:.6f}")
assert abs(t_mean + emin_sc) < 2e-6

# Born-Oppenheimer step two: the electronic curve is the potential for nuclear motion.
# Harmonic vibrational quantum from the curvature at the minimum: hbar omega_e = sqrt(k / mu).
H_STEP = 0.02  # finite-difference step in R, bohr
k_force = (spheroidal_energy(re_ref + H_STEP) - 2 * emin_ref + spheroidal_energy(re_ref - H_STEP)) / H_STEP**2  # hartree/bohr^2
MU_NUC = 0.5 * const.m_p / const.m_e  # reduced mass of the two protons in electron masses
HARTREE_CM1 = const.physical_constants["hartree-inverse meter relationship"][0] / 100  # cm^-1 per hartree
w_e = np.sqrt(k_force / MU_NUC) * HARTREE_CM1  # harmonic wavenumber, cm^-1
b_e = 1 / (2 * MU_NUC * re_ref**2) * HARTREE_CM1  # rotational constant hbar^2/(2 mu R_e^2), cm^-1
print(f"\n  force constant k = {k_force:.4f} hartree/bohr^2 -> omega_e = {w_e:.0f} cm^-1 (spectroscopic: 2322 cm^-1)")
print(f"  rotational constant B_e = {b_e:.2f} cm^-1;  (m_e/mu)^(1/2) = {MU_NUC**-0.5:.4f}")
print(f"  ratios: hbar*omega_e / D_e = {w_e/HARTREE_CM1/(E_H-emin_ref):.3f},  B_e / hbar*omega_e = {b_e/w_e:.4f}")
assert abs(w_e - 2322) < 25

# %% [markdown]
# ## Figure

# %%
fig, axes = plt.subplots(1, 2, figsize=(12.5, 4.6))
ax = axes[0]
nterms = [r[0] for r in results]
ax.semilogy(nterms, energies - E_HE_EXACT, "o-")
for nt, _, en in results[:3]:
    ax.annotate(f"{en:.5f}", (nt, en - E_HE_EXACT), textcoords="offset points", xytext=(6, 4), fontsize=8)
ax.axhline((e_first_order - E_HE_EXACT), color="r", ls="--", lw=1, label="first-order perturbation theory")
ax.set_xscale("log")
ax.set_xlabel("number of Hylleraas terms")
ax.set_ylabel(r"$E_{\rm var} - E_{\rm exact}$  (hartree)")
ax.set_title("Helium: Rayleigh-Ritz upper bounds converge from above")
ax.legend()

ax = axes[1]
ax.plot(R_GRID, e_lcao, label=r"LCAO $\sigma_g$, $\zeta = 1$")
ax.plot(R_GRID, e_anti, ":", label=r"LCAO $\sigma_u$ (antibonding), $\zeta = 1$")
ax.plot(R_GRID, e_scaled, "--", label=r"LCAO $\sigma_g$, optimised $\zeta(R)$")
ax.plot(R_GRID, e_ref, "k-", lw=2, label="spheroidal Rayleigh-Ritz (converged)")
ax.axhline(E_H, color="gray", lw=0.7)
ax.set_ylim(-0.62, -0.30)
ax.set_xlabel(r"internuclear distance $R$ ($a_0$)")
ax.set_ylabel(r"$E_{\rm el}(R) + 1/R$  (hartree)")
ax.set_title(r"H$_2^+$: Born-Oppenheimer potential curves")
ax.legend(fontsize=8)
fig.tight_layout()
fig.savefig(FIG / "variational_helium_h2plus.png", dpi=150, bbox_inches="tight")
print("\nAll checks passed.")
