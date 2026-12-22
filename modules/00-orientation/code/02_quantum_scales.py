"""
Module 00, script 2: when is a system quantum?

What it computes
----------------
1. Atomic units rebuilt from SI constants: Bohr radius, Hartree energy,
   fine-structure constant, atomic unit of time and velocity (README eqs. 8.8
   and 8.10), each asserted against the CODATA value shipped with scipy.  The
   estimate E(r) = hbar^2/(2 m r^2) - e^2/(4 pi eps0 r) of README section 8.4
   is minimised numerically and must return r = a0 and E = -E_h/2.
2. Energy-unit conversions for 1 eV (temperature, frequency, wavelength,
   wavenumber) used in README section 8.4.
3. A table of thermal de Broglie wavelengths, lambda_th = h / sqrt(2 pi m k_B T)
   (README eq. 8.3), for electrons, atoms, molecules, nanoparticles and a dust
   grain, compared with the size of each object.  The state-counting integral
   of eq. (8.3) is done by quadrature and must equal 1/lambda_th^3, and the
   values quoted in the README table are asserted.
4. The degeneracy parameter n * lambda_th^3 (README eq. 8.4) for air, liquid
   helium, a rubidium condensate, conduction electrons in copper and in the
   Earth's outer core; the Fermi energy of copper; the Bose-Einstein
   condensation temperature of a dilute Rb-87 gas.
5. Level spacing against k_B T for systems from an Earth normal mode
   (hbar*omega ~ 1e-18 eV) to a nuclear gamma transition (14.4 keV), with the
   Bose-Einstein occupation number of each (README eq. 8.6).

What to expect
--------------
Tables printed to the terminal, all assertions passing (including the numbers
quoted in README sections 8.2-8.4 and Worked examples 1 and 2), and two
figures: figures/thermal_de_broglie.png and figures/level_spacing_vs_kT.png.
"""

# %% [markdown]
# ## Constants

# %%
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import constants as const
from scipy import integrate, optimize
from scipy.special import zeta

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)

h = const.h  # Planck constant [J s]
hbar = const.hbar  # reduced Planck constant [J s]
kB = const.k  # Boltzmann constant [J/K]
c = const.c  # speed of light [m/s]
e = const.e  # elementary charge [C]
eps0 = const.epsilon_0  # vacuum permittivity [F/m]
m_e = const.m_e  # electron mass [kg]
m_n = const.m_n  # neutron mass [kg]
u = const.atomic_mass  # atomic mass constant [kg]
eV = const.e  # one electronvolt [J]

# %% [markdown]
# ## Atomic units from dimensional analysis
#
# From hbar, m_e and e^2/(4 pi eps0) there is exactly one length, one energy and
# one time.

# %%
coulomb = e**2 / (4 * np.pi * eps0)  # Coulomb coupling e^2/(4 pi eps0) [J m]
a0 = hbar**2 / (m_e * coulomb)  # Bohr radius [m]
E_h = m_e * coulomb**2 / hbar**2  # Hartree energy [J]
alpha = coulomb / (hbar * c)  # fine-structure constant [dimensionless]
t_au = hbar / E_h  # atomic unit of time [s]
v_au = a0 / t_au  # atomic unit of velocity [m/s]
lambda_C_bar = hbar / (m_e * c)  # reduced Compton wavelength of the electron [m]
r_e = coulomb / (m_e * c**2)  # classical electron radius [m]

print("Atomic units rebuilt from hbar, m_e, e, eps0")
print(f"  Bohr radius            a0      = {a0:.6e} m")
print(f"  Hartree energy         E_h     = {E_h:.6e} J = {E_h / eV:.5f} eV")
print(f"  Rydberg energy         E_h/2   = {E_h / (2 * eV):.5f} eV")
print(f"  fine-structure const.  alpha   = {alpha:.9e} = 1/{1 / alpha:.6f}")
print(f"  atomic unit of time    hbar/E_h= {t_au:.5e} s")
print(f"  atomic unit of speed   alpha*c = {v_au:.5e} m/s")
print(f"  reduced Compton length         = {lambda_C_bar:.5e} m")
print(f"  classical electron radius      = {r_e:.5e} m")

assert np.isclose(a0, const.physical_constants["Bohr radius"][0], rtol=1e-8)
assert np.isclose(E_h, const.physical_constants["Hartree energy"][0], rtol=1e-8)
assert np.isclose(alpha, const.fine_structure, rtol=1e-8)
assert np.isclose(v_au, alpha * c, rtol=1e-12)
# The ladder of lengths: r_e = alpha * lambda_C_bar = alpha^2 * a0
assert np.isclose(r_e, alpha * lambda_C_bar, rtol=1e-12)
assert np.isclose(lambda_C_bar, alpha * a0, rtol=1e-12)
# The ladder of energies: E_h = alpha^2 m_e c^2
assert np.isclose(E_h, alpha**2 * m_e * c**2, rtol=1e-12)
print(f"  m_e c^2 = {m_e * c**2 / eV / 1e3:.3f} keV; alpha^2 m_e c^2 = {alpha**2 * m_e * c**2 / eV:.4f} eV")

# The uncertainty-principle estimate of README section 8.4: confine the electron
# to a region of size r, so p ~ hbar/r, and minimise the total energy over r.
def energy_estimate(r):
    """E(r) = hbar^2/(2 m_e r^2) - e^2/(4 pi eps0 r) [J]; r in m."""
    return hbar**2 / (2 * m_e * r**2) - coulomb / r


res = optimize.minimize_scalar(energy_estimate, bounds=(0.05e-10, 20e-10), method="bounded",
                               options={"xatol": 1e-18})
r_min = res.x  # minimising radius [m]
E_min = res.fun  # minimum of the estimate [J]
print(f"  minimum of hbar^2/2mr^2 - e^2/4 pi eps0 r: r = {r_min * 1e10:.5f} angstrom "
      f"(a0 = {a0 * 1e10:.5f}), E = {E_min / eV:.4f} eV (-E_h/2 = {-E_h / (2 * eV):.4f})")
assert abs(r_min / a0 - 1) < 1e-5
assert abs(E_min / (-E_h / 2) - 1) < 1e-9
# Values quoted in README section 8.4
assert abs(a0 * 1e10 - 0.529177) < 5e-7 and abs(E_h / eV - 27.2114) < 5e-5
assert abs(t_au * 1e18 - 24.19) < 0.005 and abs(v_au / 1e6 - 2.188) < 5e-4
assert abs(1 / alpha - 137.036) < 5e-4
assert abs(r_e * 1e15 - 2.82) < 0.005 and abs(lambda_C_bar * 1e15 - 386) < 0.5

print("\n1 eV expressed in other units")
print(f"  temperature  E/k_B   = {eV / kB:.2f} K")
print(f"  frequency    E/h     = {eV / h / 1e12:.3f} THz")
print(f"  wavelength   hc/E    = {h * c / eV * 1e9:.2f} nm")
print(f"  wavenumber   E/(hc)  = {eV / (h * c) / 100:.2f} cm^-1")
print(f"  k_B T at 300 K       = {kB * 300 / eV * 1e3:.3f} meV")
print(f"  per mole     E N_A   = {eV * const.N_A / 1e3:.3f} kJ/mol")
print(f"  1 eV per cubic angstrom = {eV / 1e-30 / 1e9:.1f} GPa")
print(f"  hbar c               = {hbar * c / eV * 1e9:.3f} eV nm = {hbar * c / eV * 1e9:.3f} MeV fm")
# Values quoted in README section 8.4
assert abs(eV / kB - 11604.5) < 0.05 and abs(eV / h / 1e12 - 241.80) < 0.005
assert abs(h * c / eV * 1e9 - 1239.84) < 0.005 and abs(eV / (h * c) / 100 - 8065.5) < 0.05
assert abs(eV * const.N_A / 1e3 - 96.485) < 5e-4 and abs(eV / 1e-30 / 1e9 - 160.2) < 0.05
assert abs(kB * 300 / eV * 1e3 - 25.85) < 0.005

# %% [markdown]
# ## Thermal de Broglie wavelength


# %%
def lambda_thermal(m, T):
    """Thermal de Broglie wavelength h / sqrt(2 pi m k_B T) [m]; m in kg, T in K."""
    return h / np.sqrt(2 * np.pi * m * kB * T)


def sphere_mass(diameter, density):
    """Mass [kg] of a sphere of given diameter [m] and density [kg/m^3]."""
    return density * np.pi * diameter**3 / 6


# name, mass [kg], characteristic size [m] (None for point-like), comment
objects = [
    ("electron", m_e, None),
    ("neutron", m_n, None),
    ("H2 molecule", 2.016 * u, 0.74e-10),  # bond length 0.74 angstrom
    ("He-4 atom", 4.0026 * u, 0.6e-10),  # ~ twice the mean radius, order of magnitude
    ("N2 molecule", 28.014 * u, 1.10e-10),  # bond length 1.10 angstrom
    ("Rb-87 atom", 86.909 * u, 5e-10),  # ~ atomic diameter
    ("C60 fullerene", 720.0 * u, 7.1e-10),  # cage diameter
    ("25 kDa molecule (Fein 2019)", 25e3 * u, 5e-9),  # oligoporphyrin, few nm across
    ("170 kDa Na cluster (Pedalino 2026)", 170e3 * u, 8e-9),  # ~8 nm metal cluster
    ("silica sphere, 100 nm", sphere_mass(100e-9, 2200.0), 100e-9),
    ("silicate dust grain, 1 um", sphere_mass(1e-6, 2650.0), 1e-6),
]
temperatures = [300.0, 4.2, 1e-6]  # temperatures [K]

print("\nThermal de Broglie wavelength lambda_th = h / sqrt(2 pi m k_B T)")
header = f"{'object':36s} {'mass [kg]':>11s} " + " ".join(f"{'T=' + format(T, 'g') + ' K':>12s}" for T in temperatures)
print(header + "   size [m]")
for name, m, size in objects:
    lams = [lambda_thermal(m, T) for T in temperatures]
    size_str = f"{size:.1e}" if size else "   -"
    print(f"{name:36s} {m:11.3e} " + " ".join(f"{lam:12.3e}" for lam in lams) + f"   {size_str}")

# Spot checks against hand calculation.
lam_e_300 = lambda_thermal(m_e, 300.0)
assert np.isclose(lam_e_300, 4.3035e-9, rtol=1e-3)  # 4.30 nm for an electron at 300 K
# Equivalent form lambda_th = sqrt(2 pi hbar^2 / (m k_B T))
assert np.isclose(lam_e_300, np.sqrt(2 * np.pi * hbar**2 / (m_e * kB * 300.0)), rtol=1e-12)
# Scaling: lambda_th ~ (m T)^(-1/2)
assert np.isclose(lambda_thermal(4 * m_e, 300.0), lam_e_300 / 2, rtol=1e-12)

# Independent check of README eq. (8.3): count the states directly,
#   Z_1 / V = (2 pi hbar)^-3 * int 4 pi p^2 exp(-p^2 / 2 m k_B T) dp,
# by quadrature, and compare with 1 / lambda_th^3.
for m_test, T_test in [(m_e, 300.0), (86.909 * u, 1e-6)]:
    p_th = np.sqrt(m_test * kB * T_test)  # thermal momentum scale sqrt(m k_B T) [kg m/s]
    # integrate in the dimensionless variable s = p / p_th
    integral = integrate.quad(lambda sv: 4 * np.pi * sv**2 * np.exp(-(sv**2) / 2), 0, 40)[0]
    z_per_volume = integral * p_th**3 / (2 * np.pi * hbar) ** 3  # Z_1 / V [m^-3]
    assert np.isclose(z_per_volume, lambda_thermal(m_test, T_test) ** -3, rtol=1e-9)
print("state-counting integral of eq. (8.3) by quadrature equals 1/lambda_th^3: checked")

# Values quoted in the README table of section 8.2 (to the digits printed there).
readme_table = {
    # name: (lambda_th at 300 K [m], lambda_th at 1 uK [m])
    "electron": (4.30e-9, 74.5e-6),
    "neutron": (1.00e-10, 1.74e-6),
    "He-4 atom": (0.50e-10, 0.87e-6),
    "Rb-87 atom": (0.11e-10, 0.19e-6),
    "C60 fullerene": (3.8e-12, 65e-9),
    "silica sphere, 100 nm": (3.8e-15, 66e-12),
    "silicate dust grain, 1 um": (0.11e-15, 1.9e-12),
}
masses_by_name = {name: m for name, m, _ in objects}
for name, (lam_300, lam_uK) in readme_table.items():
    assert abs(lambda_thermal(masses_by_name[name], 300.0) / lam_300 - 1) < 0.03, name
    assert abs(lambda_thermal(masses_by_name[name], 1e-6) / lam_uK - 1) < 0.03, name

# %% [markdown]
# ## Degeneracy parameter n * lambda_th^3
#
# A gas is classical when n * lambda^3 << 1 and quantum-degenerate when it is of
# order one or larger.  An ideal Bose gas condenses at n * lambda^3 = zeta(3/2).

# %%
n_Fe_core = 1.1e4 / (55.845 * u)  # number density of Fe atoms at outer-core density 11,000 kg/m^3 [m^-3]
systems = [
    # name, particle mass [kg], number density [m^-3], temperature [K]
    ("N2 in air, 1 atm, 300 K", 28.014 * u, 101325.0 / (kB * 300.0), 300.0),
    ("liquid He-4 at 2.17 K (146 kg/m^3)", 4.0026 * u, 146.0 / (4.0026 * u), 2.17),
    ("Rb-87 gas, 1e20 m^-3, 400 nK", 86.909 * u, 1e20, 400e-9),
    ("conduction electrons in Cu, 300 K", m_e, 8.47e28, 300.0),
    ("electrons in outer core, 1 per Fe, 5000 K", m_e, n_Fe_core, 5000.0),
]
print("\nDegeneracy parameter")
print(f"{'system':44s} {'n [m^-3]':>10s} {'lambda_th [m]':>14s} {'spacing [m]':>12s} {'n lambda^3':>11s}")
degeneracy = {}
for name, m, n, T in systems:
    lam = lambda_thermal(m, T)
    degeneracy[name] = n * lam**3
    print(f"{name:44s} {n:10.2e} {lam:14.3e} {n ** (-1 / 3):12.3e} {n * lam**3:11.3e}")

assert degeneracy["N2 in air, 1 atm, 300 K"] < 1e-6  # air is classical
assert degeneracy["liquid He-4 at 2.17 K (146 kg/m^3)"] > 1  # helium at the lambda point is degenerate
assert degeneracy["conduction electrons in Cu, 300 K"] > 1e3  # metals are deeply degenerate
assert degeneracy["electrons in outer core, 1 per Fe, 5000 K"] > 10  # so is the core
# Values quoted in README Worked example 2 (two significant figures)
for key, quoted in [("N2 in air, 1 atm, 300 K", 1.7e-7), ("liquid He-4 at 2.17 K (146 kg/m^3)", 4.6),
                    ("Rb-87 gas, 1e20 m^-3, 400 nK", 2.6), ("conduction electrons in Cu, 300 K", 6.8e3),
                    ("electrons in outer core, 1 per Fe, 5000 K", 140.0)]:
    assert abs(degeneracy[key] / quoted - 1) < 0.02, key


def fermi_energy(n):
    """Free-electron Fermi energy hbar^2 (3 pi^2 n)^(2/3) / (2 m_e) [J]; n in m^-3."""
    return hbar**2 * (3 * np.pi**2 * n) ** (2 / 3) / (2 * m_e)


EF_Cu = fermi_energy(8.47e28)  # Fermi energy of copper [J]
print(f"\nCopper: E_F = {EF_Cu / eV:.3f} eV, T_F = {EF_Cu / kB:.3e} K, T/T_F at 300 K = {300 * kB / EF_Cu:.2e}")
assert abs(EF_Cu / eV - 7.0) < 0.1  # textbook value 7.0 eV
# Consistency of the two degeneracy criteria: for a free-electron gas
# n lambda_th^3 = (8 / (3 sqrt(pi))) (T_F / T)^(3/2), so n lambda^3 >> 1 <=> T << T_F.
assert np.isclose(8.47e28 * lambda_thermal(m_e, 300.0) ** 3,
                  8 / (3 * np.sqrt(np.pi)) * (EF_Cu / (kB * 300.0)) ** 1.5, rtol=1e-10)

for z in (1, 2, 8):  # assumed free electrons per iron atom [dimensionless]
    EF = fermi_energy(z * n_Fe_core)
    print(f"Outer core, {z} free electron(s) per Fe: n_e = {z * n_Fe_core:.2e} m^-3, "
          f"E_F = {EF / eV:5.1f} eV, T_F = {EF / kB:.2e} K, T/T_F at 5000 K = {5000 * kB / EF:.3f}")


def bec_temperature(n, m):
    """Ideal-gas BEC temperature from n lambda_th^3 = zeta(3/2) [K]."""
    return 2 * np.pi * hbar**2 / (m * kB) * (n / zeta(1.5)) ** (2 / 3)


Tc_Rb = bec_temperature(1e20, 86.909 * u)  # BEC temperature of Rb-87 at n = 1e20 m^-3 [K]
print(f"\nRb-87 at n = 1e20 m^-3: ideal-gas T_c = {Tc_Rb * 1e9:.1f} nK; zeta(3/2) = {zeta(1.5):.4f}")
assert np.isclose(1e20 * lambda_thermal(86.909 * u, Tc_Rb) ** 3, zeta(1.5), rtol=1e-10)
assert abs(Tc_Rb * 1e9 - 398) < 1  # value quoted in README Worked example 2
Tc_He = bec_temperature(146.0 / (4.0026 * u), 4.0026 * u)
print(f"Liquid He-4 treated as an ideal gas: T_c = {Tc_He:.2f} K (observed lambda point 2.17 K)")
assert 3.0 < Tc_He < 3.3

# %% [markdown]
# ## Level spacing against k_B T
#
# A mode of angular frequency omega in equilibrium at temperature T holds
# n_bar = 1/(exp(hbar omega / k_B T) - 1) quanta on average.  n_bar >> 1 is the
# classical (equipartition) regime; n_bar << 1 means the mode is frozen out.

# %%
gamma_p = const.physical_constants["proton gyromag. ratio"][0]  # proton gyromagnetic ratio [rad s^-1 T^-1]
levels = [
    # name, transition energy [J], ambient temperature of the system [K]
    ("Earth mode 0S2 (period 3233 s)", h / 3233.0, 3000.0),
    ("Earth mode 0S0 (period 1228 s)", h / 1228.0, 3000.0),
    ("proton spin in 50 uT (Earth's field)", hbar * gamma_p * 50e-6, 300.0),
    ("H hyperfine, 1420.4 MHz (21 cm)", h * 1420.405751768e6, 100.0),
    ("CO rotation J=1-0, 115.27 GHz", h * 115.271e9, 300.0),
    ("N2 vibration, 2330 cm^-1", h * c * 2330e2, 300.0),
    ("H Lyman-alpha, 121.57 nm", h * c / 121.567e-9, 300.0),
    ("Fe-57 Mossbauer line, 14.4 keV", 14.4e3 * eV, 300.0),
]


def occupation(dE, T):
    """Bose-Einstein mean occupation 1/(exp(dE / k_B T) - 1) [dimensionless]."""
    with np.errstate(over="ignore"):  # exp overflows for dE >> k_B T; the result is then 0
        return 1.0 / np.expm1(dE / (kB * T))


print("\nLevel spacing against thermal energy")
print(f"{'system':40s} {'dE [eV]':>10s} {'T [K]':>7s} {'dE/kT':>10s} {'n_bar':>10s}")
for name, dE, T in levels:
    print(f"{name:40s} {dE / eV:10.3e} {T:7.0f} {dE / (kB * T):10.3e} {occupation(dE, T):10.3e}")

f_proton = gamma_p * 50e-6 / (2 * np.pi)  # proton Larmor frequency in 50 uT [Hz]
print(f"\nproton Larmor frequency in 50 uT: {f_proton:.1f} Hz; "
      f"equilibrium polarisation tanh(dE/2kT) at 300 K = {np.tanh(hbar * gamma_p * 50e-6 / (2 * kB * 300)):.2e}")
assert abs(f_proton - 2128.9) < 0.5
# classical limit: n_bar -> kT/dE - 1/2 when dE << kT
dE0, T0 = levels[0][1], levels[0][2]
assert np.isclose(occupation(dE0, T0), kB * T0 / dE0 - 0.5, rtol=1e-10)
print(f"0S2 at 3000 K: n_bar = {occupation(dE0, T0):.3e} quanta, k_B T / hbar omega = {kB * T0 / dE0:.3e}")
# Values quoted in README Worked example 1 and section 8.3
assert abs(dE0 / 2.05e-37 - 1) < 0.005 and abs(dE0 / eV / 1.28e-18 - 1) < 0.005
assert abs(occupation(dE0, T0) / 2.0e17 - 1) < 0.02
assert abs(h * c * 2330e2 / eV - 0.289) < 5e-4  # N2 stretch quantum [eV]
# frozen-out limit: n_bar -> exp(-dE/kT) when dE >> kT (N2 stretch at 300 K)
dE_N2 = h * c * 2330e2
assert np.isclose(occupation(dE_N2, 300.0), np.exp(-dE_N2 / (kB * 300.0)), rtol=1e-4)

# %% [markdown]
# ## Figures

# %%
fig, ax = plt.subplots(figsize=(8.5, 5.5))
masses = np.logspace(-31, -14, 200)  # mass axis [kg]
for T, style in zip([300.0, 4.2, 1e-6], ["-", "--", ":"]):
    ax.loglog(masses, lambda_thermal(masses, T), "k" + style, lw=1.2, label=f"$\\lambda_{{th}}$, T = {T:g} K")
for name, m, size in objects:
    ax.plot(m, lambda_thermal(m, 300.0), "o", color="C0", ms=5)
    if size:
        ax.plot(m, size, "s", color="C3", ms=5)
    ax.annotate(name.split(" (")[0], (m, lambda_thermal(m, 300.0)), fontsize=7, rotation=35,
                xytext=(3, 3), textcoords="offset points")
ax.plot([], [], "o", color="C0", label=r"$\lambda_{th}$ at 300 K")
ax.plot([], [], "s", color="C3", label="size of the object")
ax.set_xlabel("mass [kg]")
ax.set_ylabel("length [m]")
ax.set_title("Thermal de Broglie wavelength against mass")
ax.legend(fontsize=8, loc="lower left")
ax.grid(alpha=0.3, which="both", lw=0.3)
fig.tight_layout()
fig.savefig(FIG / "thermal_de_broglie.png", dpi=150, bbox_inches="tight")
print(f"\nsaved {FIG / 'thermal_de_broglie.png'}")

fig, ax = plt.subplots(figsize=(8.5, 4.8))
names = [lv[0].replace("cm^-1", r"cm$^{-1}$").replace("50 uT", r"50 $\mu$T") for lv in levels]
energies = np.array([lv[1] for lv in levels]) / eV  # transition energies [eV]
ypos = np.arange(len(levels))
ax.barh(ypos, energies, left=1e-20, color="C0", height=0.6)
ax.set_xscale("log")
ax.set_yticks(ypos)
ax.set_yticklabels(names, fontsize=8)
for T, col in zip([2.725, 300.0, 5000.0], ["C2", "C1", "C3"]):
    ax.axvline(kB * T / eV, color=col, ls="--", lw=1.2, label=f"$k_BT$ at {T:g} K")
ax.set_xlim(1e-20, 1e6)
ax.set_xlabel(r"level spacing $\Delta E$ [eV]")
ax.set_title(r"Level spacing against thermal energy: a bar ending left of a $k_BT$ line is classical at that $T$",
             fontsize=10)
ax.legend(fontsize=8, loc="lower right")
fig.tight_layout()
fig.savefig(FIG / "level_spacing_vs_kT.png", dpi=150, bbox_inches="tight")
print(f"saved {FIG / 'level_spacing_vs_kT.png'}")
