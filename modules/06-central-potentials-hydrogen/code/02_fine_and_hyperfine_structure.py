"""Fine and hyperfine structure of hydrogen by perturbation theory, with numbers.

What it computes
----------------
1. The three order-alpha^2 corrections to the Bohr levels for n = 1, 2, 3:
   relativistic kinetic energy (eq. 6.2), spin-orbit (eq. 6.4) and Darwin
   (eq. 6.5).  The radial expectation values <1/r>, <1/r^2>, <1/r^3> and
   |psi(0)|^2 are obtained by numerical quadrature of the analytic radial
   functions (eq. 4.6), not taken from the closed forms.
2. Their sum, compared with the closed formula (eq. 6.6) and with the exact
   Dirac energy (eq. 6.7).
3. A comparison with measured intervals of atomic hydrogen:
   - 2P3/2 - 2P1/2 fine-structure interval,
   - 2S1/2 - 2P1/2 Lamb shift (zero in Dirac theory; shown, not predicted),
   - 1S - 2S two-photon transition,
   - H-D isotope shift of 1S - 2S,
   - 1S and 2S hyperfine splittings (eq. 7.3), i.e. the 21 cm line.
4. The finite-proton-size shift (eq. W4.1) in electronic and muonic hydrogen
   (Worked example 4).

Measured values used for comparison (hard-coded, with sources)
---------------------------------------------------------------
- 1S hyperfine: 1420.405751768 MHz (hydrogen maser; Hellwig et al. 1970,
  Essen et al. 1971).
- Lamb shift 2S1/2 - 2P1/2: 1057.845(9) MHz (Lundeen and Pipkin 1981).
- 2P3/2 - 2S1/2: 9911.200(12) MHz (Hagley and Pipkin 1994).
- 1S - 2S: 2 466 061 413 187 035(10) Hz (Parthey et al. 2011).
- H-D isotope shift of 1S - 2S: 670.994 GHz (Parthey et al. 2010), quoted here
  to six figures.

Expected run time: a few seconds.
"""

# %%
from fractions import Fraction
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import constants as const
from scipy.integrate import quad
from scipy.special import eval_genlaguerre, factorial

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)

# %%
ALPHA = const.alpha  # fine-structure constant (dimensionless)
H = const.h  # Planck constant (J s)
C = const.c  # speed of light (m/s)
E_H = const.physical_constants["Hartree energy"][0]  # Hartree energy alpha^2 m_e c^2 (J)
A0 = const.physical_constants["Bohr radius"][0]  # Bohr radius (m)
A_E = const.physical_constants["electron mag. mom. anomaly"][0]  # a_e = (g_e - 2)/2 (dimensionless)
G_P = const.physical_constants["proton g factor"][0]  # proton g-factor (dimensionless)
ME_MP = const.physical_constants["electron-proton mass ratio"][0]  # m_e/m_p (dimensionless)
ME_MD = const.physical_constants["electron-deuteron mass ratio"][0]  # m_e/m_d (dimensionless)
MMU_ME = const.physical_constants["muon-electron mass ratio"][0]  # m_mu/m_e (dimensionless)
R_P = const.physical_constants["proton rms charge radius"][0]  # CODATA 2022 proton radius (m)
RED_H = 1.0 / (1.0 + ME_MP)  # reduced mass of hydrogen in units of m_e (dimensionless)
RED_D = 1.0 / (1.0 + ME_MD)  # reduced mass of deuterium in units of m_e (dimensionless)
EH_HZ = E_H / H  # Hartree energy as a frequency (Hz)
MHZ = 1e6  # Hz per MHz
GHZ = 1e9  # Hz per GHz

# %% [markdown]
# ## 1. Radial expectation values by quadrature
#
# Atomic units (a_0, E_h), Z = 1.


# %%
def R_nl(n, l, r):
    """Hydrogen radial function in atomic units (a_0^{-3/2}), eq. (4.6)."""
    rho = 2.0 * r / n
    norm = np.sqrt((2.0 / n) ** 3 * factorial(n - l - 1) / (2.0 * n * factorial(n + l)))
    return norm * np.exp(-rho / 2) * rho**l * eval_genlaguerre(n - l - 1, 2 * l + 1, rho)


def radial_mean(n, l, power):
    """<r^power> in atomic units, by adaptive quadrature."""
    val, _ = quad(lambda r: R_nl(n, l, r) ** 2 * r ** (2 + power), 0, np.inf, epsabs=1e-13, epsrel=1e-12)
    return val


def fine_structure_terms(n, l, j):
    """First-order shifts in units of alpha^2 E_h for a point nucleus of infinite mass.

    Returns (relativistic kinetic, spin-orbit, Darwin).
    In atomic units m = hbar = e^2/(4 pi eps0) = 1 and c = 1/alpha, so
      H_rel = -alpha^2 p^4/8,  with <p^4> = 4 <(E_n + 1/r)^2>,
      H_so  = (alpha^2/2) r^-3 L.S,
      H_D   = (alpha^2 pi/2) delta^3(r).
    """
    E_n = -0.5 / n**2  # Bohr energy (E_h)
    inv_r = radial_mean(n, l, -1)
    inv_r2 = radial_mean(n, l, -2)
    rel = -0.5 * (E_n**2 + 2 * E_n * inv_r + inv_r2)
    if l == 0:
        so = 0.0
        psi0_sq = R_nl(n, 0, 0.0) ** 2 / (4 * np.pi)  # |psi(0)|^2 (a_0^-3)
        darwin = 0.5 * np.pi * psi0_sq
    else:
        inv_r3 = radial_mean(n, l, -3)
        ls = 0.5 * (j * (j + 1) - l * (l + 1) - 0.75)  # <L.S>/hbar^2
        so = 0.5 * inv_r3 * ls
        darwin = 0.0
    return rel, so, darwin


def closed_form(n, j):
    """Eq. (6.6): total fine-structure shift in units of alpha^2 E_h."""
    return -(1.0 / (2 * n**3)) * (1.0 / (j + 0.5) - 3.0 / (4 * n))


def dirac_shift(n, j):
    """Exact Dirac binding energy minus the Bohr energy, in units of alpha^2 E_h (eq. 6.7).

    E/(m c^2) = [1 + alpha^2/(n - delta)^2]^(-1/2), delta = j+1/2 - sqrt((j+1/2)^2 - alpha^2).
    """
    k = j + 0.5
    delta = k - np.sqrt(k**2 - ALPHA**2)
    energy = 1.0 / np.sqrt(1.0 + ALPHA**2 / (n - delta) ** 2) - 1.0  # (E - m c^2)/(m c^2)
    bohr = -0.5 * ALPHA**2 / n**2  # Bohr energy / (m c^2)
    return (energy - bohr) / ALPHA**4  # in units of alpha^4 m c^2 = alpha^2 E_h


UNIT_GHZ = ALPHA**2 * EH_HZ / GHZ  # alpha^2 E_h / h in GHz (about 350 GHz)
print(f"alpha^2 E_h / h = {UNIT_GHZ:.3f} GHz = {ALPHA**2 * E_H / const.e * 1e3:.4f} meV\n")
print("First-order fine structure, infinite nuclear mass (GHz)")
print(" state      kinetic   spin-orbit    Darwin      total    eq.(6.6)     Dirac")
states = []
for n in (1, 2, 3):
    for l in range(n):
        for j in ([0.5] if l == 0 else [l - 0.5, l + 0.5]):
            rel, so, dar = fine_structure_terms(n, l, j)
            total = rel + so + dar
            cf = closed_form(n, j)
            dx = dirac_shift(n, j)
            name = f"{n}{'SPD'[l]}{Fraction(j).limit_denominator()}"
            print(
                f" {name:7s} {rel * UNIT_GHZ:10.4f} {so * UNIT_GHZ:11.4f} {dar * UNIT_GHZ:10.4f}"
                f" {total * UNIT_GHZ:10.4f} {cf * UNIT_GHZ:10.4f} {dx * UNIT_GHZ:10.4f}"
            )
            assert abs(total - cf) < 1e-8, f"sum of three terms != closed form for {name}"
            # Dirac differs only at relative order alpha^2 ~ 5e-5 (times a number of order 1)
            assert abs(dx - cf) < 3e-4 * abs(cf), f"Dirac and first order disagree for {name}"
            states.append((n, l, j, total))

# The n = 2 shifts in units of u = alpha^2 E_h / 128 (Worked example 2)
u = 1.0 / 128.0
for (n, l, j), expect in {(2, 0, 0.5): (-13, 0, 8), (2, 1, 0.5): (-7 / 3, -8 / 3, 0), (2, 1, 1.5): (-7 / 3, 4 / 3, 0)}.items():
    got = np.array(fine_structure_terms(n, l, j)) / u
    assert np.allclose(got, expect, atol=1e-7), (n, l, j, got)
print(f"\nu = alpha^2 E_h/128 = {u * UNIT_GHZ:.4f} GHz;  n=2 terms in units of u verified:")
print("  2S1/2: -13, 0, +8;   2P1/2: -7/3, -8/3, 0;   2P3/2: -7/3, +4/3, 0")

# %% [markdown]
# ## 2. Comparison with measured intervals

# %%
MEAS_LAMB = 1057.845  # 2S1/2 - 2P1/2, MHz (Lundeen and Pipkin 1981)
MEAS_P32_S12 = 9911.200  # 2P3/2 - 2S1/2, MHz (Hagley and Pipkin 1994)
MEAS_FS = MEAS_LAMB + MEAS_P32_S12  # 2P3/2 - 2P1/2 from the two measurements (MHz)
MEAS_1S2S = 2_466_061_413_187_035.0  # 1S - 2S hyperfine centroid, Hz (Parthey et al. 2011)
MEAS_ISO = 670.994  # H-D isotope shift of 1S-2S, GHz (Parthey et al. 2010)
MEAS_HFS_1S = 1420.405751768  # 1S hyperfine splitting, MHz
MEAS_HFS_2S = 177.5568  # 2S hyperfine splitting, MHz (Kolachevsky et al. 2009, rounded)

# 2P3/2 - 2P1/2
fs_first = (closed_form(2, 1.5) - closed_form(2, 0.5)) * ALPHA**2 * EH_HZ / MHZ  # = alpha^2 E_h/32
fs_dirac = (dirac_shift(2, 1.5) - dirac_shift(2, 0.5)) * ALPHA**2 * EH_HZ / MHZ
fs_red = fs_dirac * RED_H  # reduced-mass scaling
fs_ae = fs_red * (1 + 2 * A_E)  # spin-orbit coupling carries g_s - 1 = 1 + 2 a_e
print("\n2P3/2 - 2P1/2 interval (MHz)")
print(f"  first order, alpha^2 E_h/32         {fs_first:12.3f}")
print(f"  Dirac (all orders in alpha)         {fs_dirac:12.3f}")
print(f"  x reduced mass m_r/m_e              {fs_red:12.3f}")
print(f"  x (1 + 2 a_e) anomalous moment      {fs_ae:12.3f}")
print(f"  measured (Lamb + 2P3/2-2S1/2)       {MEAS_FS:12.3f}")
assert abs(fs_first - ALPHA**2 * EH_HZ / 32 / MHZ) < 1e-6
assert abs(fs_ae - MEAS_FS) < 1.0, "fine-structure interval off by more than 1 MHz"

print(f"\nLamb shift 2S1/2 - 2P1/2: Dirac theory 0, measured {MEAS_LAMB} MHz (QED, Module 21)")


# 1S - 2S
def dirac_energy_hz(n, j, red):
    """Dirac energy relative to the ionisation limit, scaled by reduced mass (Hz)."""
    k = j + 0.5
    delta = k - np.sqrt(k**2 - ALPHA**2)
    f = 1.0 / np.sqrt(1.0 + ALPHA**2 / (n - delta) ** 2)
    return red * (f - 1.0) * const.m_e * C**2 / H


bohr_inf = 0.75 * 0.5 * EH_HZ  # (3/4) R_inf c, infinite nuclear mass (Hz)
bohr_red = bohr_inf * RED_H
dirac_1s2s = dirac_energy_hz(2, 0.5, RED_H) - dirac_energy_hz(1, 0.5, RED_H)
print("\n1S - 2S transition frequency (Hz)")
print(f"  Bohr, infinite proton mass   {bohr_inf:.6e}   (rel. error {bohr_inf / MEAS_1S2S - 1:+.2e})")
print(f"  Bohr, reduced mass           {bohr_red:.6e}   (rel. error {bohr_red / MEAS_1S2S - 1:+.2e})")
print(f"  Dirac, reduced mass          {dirac_1s2s:.6e}   (rel. error {dirac_1s2s / MEAS_1S2S - 1:+.2e})")
print(f"  measured                     {MEAS_1S2S:.6e}")
resid = (dirac_1s2s - MEAS_1S2S) / GHZ
print(f"  Dirac - measured = {resid:.2f} GHz: the 1S Lamb shift (about 8.17 GHz) minus the 2S one (about 1.05 GHz)")
assert abs(bohr_inf / MEAS_1S2S - 1) < 6e-4
assert abs(bohr_red / MEAS_1S2S - 1) < 2e-5
assert abs(dirac_1s2s / MEAS_1S2S - 1) < 4e-6
assert 6.5 < resid < 7.7

# Isotope shift: reduced mass only
iso = (dirac_energy_hz(2, 0.5, RED_D) - dirac_energy_hz(1, 0.5, RED_D) - dirac_1s2s) / GHZ
print(f"\nH-D isotope shift of 1S-2S: reduced-mass prediction {iso:.3f} GHz, measured {MEAS_ISO} GHz")
assert abs(iso - MEAS_ISO) < 0.05

# %% [markdown]
# ## 3. Hyperfine splitting of the S states (eq. 7.3)
#
# Delta E = (4/3) g_p (m_e/m_p) alpha^2 E_h / n^3 for g_e = 2 and infinite proton
# mass.  Two corrections of comparable size follow: the electron moment is
# g_e/2 = 1 + a_e, and |psi(0)|^2 scales as (m_r/m_e)^3.

# %%
hfs0 = (4.0 / 3.0) * G_P * ME_MP * ALPHA**2 * EH_HZ / MHZ  # 1S, g_e = 2, infinite mass (MHz)
hfs1 = hfs0 * (1 + A_E)
hfs2 = hfs1 * RED_H**3
print("\n1S hyperfine splitting (MHz)")
print(f"  eq. (7.3), g_e = 2, infinite mass   {hfs0:12.4f}")
print(f"  x (1 + a_e)                         {hfs1:12.4f}")
print(f"  x (m_r/m_e)^3                       {hfs2:12.4f}")
print(f"  measured                            {MEAS_HFS_1S:12.4f}")
print(f"  remaining relative difference       {hfs2 / MEAS_HFS_1S - 1:+.1e}")
print(f"  wavelength c/nu                     {C / (MEAS_HFS_1S * MHZ) * 100:.3f} cm")
print(f"  h nu / k_B                          {H * MEAS_HFS_1S * MHZ / const.k * 1e3:.1f} mK")
print(f"  2S: predicted {hfs2 / 8:.3f} MHz, measured {MEAS_HFS_2S} MHz")
assert abs(hfs2 / MEAS_HFS_1S - 1) < 1e-4
assert abs(hfs2 / 8 / MEAS_HFS_2S - 1) < 1e-4

# %% [markdown]
# ## 4. Finite proton size in electronic and muonic hydrogen (Worked example 4)
#
# Delta E = (2/(3 n^3)) E_h' (r_p/a')^2 for S states, with a' = a_0 m_e/m_r and
# E_h' = E_h m_r/m_e the Bohr radius and Hartree energy of the system.

# %%
RED_MU = MMU_ME / (1.0 + MMU_ME * ME_MP)  # reduced mass of muonic hydrogen in units of m_e


def finite_size_shift(n, red, r_rms):
    """Finite-size energy shift of the nS level (J) for reduced mass red*m_e and rms radius r_rms (m)."""
    a_sys = A0 / red  # Bohr radius of the system (m)
    eh_sys = E_H * red  # Hartree energy of the system (J)
    return (2.0 / (3.0 * n**3)) * eh_sys * (r_rms / a_sys) ** 2


FM = 1e-15  # m per fm
print(f"\nFinite-size shifts for r_p = {R_P / FM:.5f} fm (CODATA 2022)")
e1s = finite_size_shift(1, RED_H, R_P)
e2s = finite_size_shift(2, RED_H, R_P)
print(f"  electronic H 1S: {e1s / H / MHZ:.4f} MHz;  2S: {e2s / H / MHZ:.4f} MHz")
print(f"     fraction of the 2S Lamb shift: {e2s / H / MHZ / MEAS_LAMB:.2e}")
mu_coeff = finite_size_shift(2, RED_MU, FM) / const.e * 1e3  # meV per fm^2
mu2s = mu_coeff * (R_P / FM) ** 2
print(f"  muonic H: m_r = {RED_MU:.3f} m_e, Bohr radius = {A0 / RED_MU / FM:.2f} fm")
print(f"  muonic H 2S: {mu_coeff:.4f} meV/fm^2 x r_p^2 = {mu2s:.3f} meV = {mu2s * 1e-3 * const.e / H / GHZ:.1f} GHz")
print(f"     fraction of the 202.4 meV muonic Lamb shift: {mu2s / 202.4:.3f}")
old, new = 0.8768, 0.84184  # CODATA 2006 and Pohl et al. 2010 radii (fm)
d_mev = mu_coeff * (old**2 - new**2)
print(f"  line displacement between r_p = {old} fm and {new} fm: {d_mev:.3f} meV = {d_mev * 1e-3 * const.e / H / GHZ:.1f} GHz")
ratio = (finite_size_shift(2, RED_MU, R_P) / finite_size_shift(2, RED_H, R_P))
print(f"  ratio of muonic to electronic shift = (m_r,mu/m_r,e)^3 = {ratio:.3e}")
assert abs(ratio - (RED_MU / RED_H) ** 3) < 1e-6 * ratio
assert abs(mu_coeff - 5.2) < 0.05  # leading-order coefficient; the full theory value is 5.2275 meV/fm^2
assert abs(e1s / H / MHZ - 1.105) < 2e-3 and abs(e2s / H / MHZ - 0.138) < 1e-3  # Worked example 4
assert abs(d_mev * 1e-3 * const.e / H / GHZ - 75.5) < 0.5  # the 2010 displacement, about 75 GHz

# %% [markdown]
# ## 5. Level diagram for n = 2 and n = 3

# %%
fig, axes = plt.subplots(1, 2, figsize=(11, 4.6))
for ax, n in zip(axes, (2, 3)):
    levels = [(l, j, tot * UNIT_GHZ * RED_H) for (nn, l, j, tot) in states if nn == n]
    ax.hlines(0, 0.0, 1.0, color="k")
    ax.text(0.5, 0.0, f"Bohr n={n}", ha="center", va="bottom", fontsize=9)
    for l, j, e in levels:
        x0 = 1.6 + 1.3 * l
        ax.hlines(e, x0, x0 + 1.0, color=f"C{int(j - 0.5)}")
        ax.text(x0 + 0.5, e, f"{n}{'SPD'[l]}$_{{{Fraction(j).limit_denominator()}}}$  {e:.3f}", ha="center", va="bottom", fontsize=8)
        ax.plot([1.0, x0], [0, e], color="0.8", lw=0.6)
    if n == 2:
        e_s = [e for l, j, e in levels if l == 0][0]
        ax.hlines(e_s + MEAS_LAMB / 1e3, 1.6, 2.6, color="C3", ls="--")
        ax.text(2.1, e_s + MEAS_LAMB / 1e3, "2S$_{1/2}$ with measured Lamb shift", ha="center", va="bottom", fontsize=8, color="C3")
    ax.set_xlim(-0.1, 1.6 + 1.3 * n)
    ax.set_xticks([])
    ax.set_ylabel("shift from Bohr level (GHz)")
    ax.set_title(f"Fine structure of hydrogen, n = {n}")
fig.tight_layout()
fig.savefig(FIG / "fine_structure_levels.png", dpi=150, bbox_inches="tight")
plt.close(fig)

print("\nAll checks passed.")
