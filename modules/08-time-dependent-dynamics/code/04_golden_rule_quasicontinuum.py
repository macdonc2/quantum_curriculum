# %% [markdown]
# # Module 08, script 04: Fermi's golden rule against exact diagonalisation
#
# A discrete level coupled to a dense ladder of levels (the Bixon-Jortner model) is
# solved exactly and compared with every statement made about the golden rule in
# Section 3 of the notes, including the ways it fails. A second part evaluates the
# phase-space integral of neutron beta decay.

# %%
"""Golden-rule decay of a level coupled to a quasi-continuum, and the phase space of neutron beta decay.

What it computes
----------------
Part A. H = E_0 |0><0| + sum_k E_k |k><k| + W sum_k (|0><k| + |k><0|), with E_k = k d
equally spaced (spacing d, density of states rho = 1/d). Energies are in meV and
times in ps, the scales of a radiationless transition in a large molecule. The matrix
is diagonalised exactly and the following are checked.

  A1. Exponential decay: the survival probability falls as exp(-Gamma t/hbar) with
      Gamma = 2 pi W^2 rho (README eqs. 3.2, 3.5 and 3.6), for hbar/bandwidth << t << t_H.
  A2. The exact weights |<0|n>|^2 of the level among the eigenstates form the
      Lorentzian W^2 / (E_n^2 + W^2 + (Gamma/2)^2) (eq. 3.9).
  A3. Short times: 1 - P = (t/hbar)^2 sum_k W^2, quadratic, not linear (eq. 3.4).
  A4. First-order perturbation theory (eq. 2.5): at Gamma t/hbar = 0.05 the final-state
      populations follow 4 W^2 sin^2(E_k t/2 hbar)/E_k^2. Their sum grows at the
      golden-rule rate Gamma/hbar; it lies below Gamma t/hbar by the constant
      2 Gamma/(pi B) carried by the tails beyond the band edges, and the rate is
      (Gamma/hbar)(2/pi) Si(B t/hbar) (README Section 3.2).
  A5. Late times: the final-state distribution is a Lorentzian of full width Gamma
      (eq. 3.8): energy is conserved only to within the width of the decaying level.
  A6. Recurrence at the Heisenberg time t_H = 2 pi hbar/d: the survival probability
      revives to (Gamma tau/hbar)^2 exp(-Gamma tau/hbar), tau = t - t_H, with maximum
      4/e^2 (eq. 3.11). The golden rule needs t << t_H.
  A7. Level shift: with the level placed off-centre in the band the real part of the
      self-energy, W^2 rho ln[(E_0 - E_min)/(E_max - E_0)], shifts its energy (eq. 3.7).
  A8. Failure for a sparse spectrum: if Gamma < d the population keeps returning
      and there is no irreversible decay.

Part B. The statistical rate function of neutron beta decay,
      f = int_1^{w0} F(w) p w (w0 - w)^2 dw     (eq. W3.1),
by quadrature against the closed form without the Coulomb factor, the Sargent limit
w0^5/30, and the lifetime that follows from G_F, V_ud and g_A.

What to expect
--------------
All assertions pass; the figure figures/golden_rule_quasicontinuum.png has four panels.
"""
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import constants as C
from scipy.integrate import quad
from scipy.special import sici

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)

HBAR = C.hbar / C.e * 1e3 * 1e12  # reduced Planck constant, meV ps (0.6582)

# %% [markdown]
# ## Part A. The Bixon-Jortner model


# %%
def build(d, gamma, e_min, e_max, e0=0.0):
    """Diagonalise a level at e0 coupled with constant strength to a ladder of levels.

    d      : level spacing of the ladder, meV
    gamma  : golden-rule width 2 pi W^2 / d, meV (this fixes W)
    e_min, e_max : ends of the ladder, meV
    Returns (W, ladder energies, eigenvalues, eigenvectors); row 0 of the eigenvector
    matrix holds the components <0|n>.
    """
    w = np.sqrt(gamma * d / (2 * np.pi))  # coupling matrix element, meV
    ek = np.arange(round(e_min / d), round(e_max / d) + 1) * d  # ladder energies, meV
    n = len(ek) + 1
    h = np.zeros((n, n))
    h[0, 0] = e0
    h[np.arange(1, n), np.arange(1, n)] = ek
    h[0, 1:] = h[1:, 0] = w
    en, vec = np.linalg.eigh(h)
    return w, ek, en, vec


def survival_amplitude(t, en, vec):
    """<0| exp(-i H t / hbar) |0> at the times t (ps)."""
    weights = vec[0] ** 2
    return np.exp(-1j * np.outer(np.atleast_1d(t), en) / HBAR) @ weights


def final_populations(t, en, vec):
    """Populations |<k| exp(-i H t / hbar) |0>|^2 of the ladder states at a single time t (ps)."""
    amp = vec[1:] @ (np.exp(-1j * en * t / HBAR) * vec[0])
    return np.abs(amp) ** 2


D = 0.02  # ladder spacing, meV
GAMMA = 0.5  # golden-rule width, meV (25 ladder states within the width)
BAND = 40.0  # half-width of the band, meV
W, EK, EN, VEC = build(D, GAMMA, -BAND, BAND)
RATE = GAMMA / HBAR  # golden-rule decay rate, 1/ps
T_H = 2 * np.pi * HBAR / D  # Heisenberg (recurrence) time, ps
print(f"W = {W * 1e3:.2f} micro-eV, Gamma = {GAMMA} meV, rate = {RATE:.4f} /ps, lifetime = {1 / RATE:.3f} ps")
print(f"Scales: hbar/bandwidth = {HBAR / (2 * BAND) * 1e3:.1f} fs << hbar/Gamma = {1 / RATE:.2f} ps << t_H = {T_H:.1f} ps")

# A1: exponential decay
t = np.linspace(0, 12 / RATE, 2401)  # ps
p_surv = np.abs(survival_amplitude(t, EN, VEC)) ** 2
window = (t * RATE > 0.5) & (t * RATE < 8)
slope = np.polyfit(t[window], np.log(p_surv[window]), 1)[0]
# The band is finite, so the self-energy has a slope dSigma/dE = +Gamma/(pi BAND) at the level, and the
# pole of the resolvent sits at -i (Gamma/2)(1 + Gamma/(pi BAND)): a correction of relative order
# Gamma/bandwidth, which is the size of the error the golden rule makes (README Section 3.3).
corr = 1 + GAMMA / (np.pi * BAND)
print(f"A1: fitted decay rate = {-slope:.5f} /ps, golden rule = {RATE:.5f} /ps, ratio {-slope / RATE:.5f}; "
      f"1 + Gamma/(pi B) = {corr:.5f}")
assert abs(-slope / RATE - 1) < 0.01  # golden rule good to O(Gamma/bandwidth)
assert abs(-slope / RATE - corr) < 1e-3  # and the correction is understood
assert np.max(np.abs(p_surv[window] - np.exp(-RATE * t[window]))) < 0.01
# with the pole position and its residue Z = 1/(1 - dSigma/dE) the agreement is several times better
z_res = 1 / (1 - GAMMA / (np.pi * BAND))  # residue of the pole, dimensionless
dev_pole = np.max(np.abs(p_surv[window] - z_res**2 * np.exp(-RATE * z_res * t[window])))
print(f"    max |P - exp(-Gamma t/hbar)| = {np.max(np.abs(p_surv[window] - np.exp(-RATE * t[window]))):.4f}; "
      f"max |P - Z^2 exp(-Z Gamma t/hbar)| = {dev_pole:.4f} with Z = {z_res:.4f}")
assert dev_pole < 2e-3

# A2: Lorentzian weights of |0> among the exact eigenstates
weights = VEC[0] ** 2
core = np.abs(EN) < 4 * GAMMA
bj = W**2 / (EN**2 + W**2 + (np.pi * W**2 / D) ** 2)  # eq. (3.9)
print(f"A2: max relative deviation of |<0|n>|^2 from eq. (3.9) within 4 Gamma: "
      f"{np.max(np.abs(weights[core] / bj[core] - 1)):.2e}")
assert np.max(np.abs(weights[core] / bj[core] - 1)) < 0.012  # again O(Gamma/bandwidth)

# A3: short times are quadratic
t_short = 0.5e-3  # ps, much less than hbar/bandwidth = 8 fs
loss = 1 - np.abs(survival_amplitude(t_short, EN, VEC)[0]) ** 2
quad_pred = len(EK) * W**2 * t_short**2 / HBAR**2
print(f"A3: 1 - P({t_short * 1e3:.1f} fs) = {loss:.4e}; (t/hbar)^2 sum W^2 = {quad_pred:.4e}; "
      f"golden rule would give {RATE * t_short:.4e}")
assert abs(loss / quad_pred - 1) < 0.01

# A4: first-order perturbation theory at small Gamma t
def first_order_populations(t_ps):
    """Eq. (2.5) for a constant perturbation switched on at t = 0: 4 W^2 sin^2(E_k t/2 hbar)/E_k^2."""
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(EK == 0, (W * t_ps / HBAR) ** 2, 4 * W**2 * np.sin(0.5 * EK * t_ps / HBAR) ** 2 / EK**2)


t_pt = 0.05 / RATE  # ps
pk = final_populations(t_pt, EN, VEC)
pk_pt = first_order_populations(t_pt)
print(f"A4: total transition probability at Gamma t/hbar = 0.05: exact {pk.sum():.5f}, "
      f"first order {pk_pt.sum():.5f}, Gamma t/hbar = {RATE * t_pt:.5f}")
assert np.max(np.abs(pk - pk_pt)) / pk.max() < 0.05  # state by state, first order is right to O(Gamma t)
# The first-order total is Gamma t/hbar MINUS the constant 2 Gamma/(pi BAND) carried by the tails of
# sin^2/E^2 beyond the band edge. A constant does not affect the RATE, which is the slope:
t_a, t_b = 0.04 / RATE, 0.08 / RATE  # ps
rate_pt = (first_order_populations(t_b).sum() - first_order_populations(t_a).sum()) / (t_b - t_a)  # 1/ps
rate_ex = (final_populations(t_b, EN, VEC).sum() - final_populations(t_a, EN, VEC).sum()) / (t_b - t_a)  # 1/ps
print(f"    offset: Gamma t/hbar - first-order total = {RATE * t_pt - pk_pt.sum():.5f}; "
      f"2 Gamma/(pi B) = {2 * GAMMA / (np.pi * BAND):.5f}")
print(f"    rate of growth between Gamma t/hbar = 0.04 and 0.08: first order {rate_pt:.4f} /ps, "
      f"exact {rate_ex:.4f} /ps, golden rule {RATE:.4f} /ps")
assert abs(rate_pt / RATE - 1) < 0.05
assert abs(rate_ex / RATE - np.exp(-0.06)) < 0.05  # exact rate is Gamma/hbar times the surviving population
# The residual few per cent is ringing from the sharp band edges. For a flat band of half-width B the
# first-order rate is exactly (Gamma/hbar)(2/pi) Si(B t/hbar): it is established after a time hbar/B.
dt = 1e-5  # ps, step for a centred difference
for gt in (0.01, 0.05, 0.2):
    tt = gt / RATE
    rate_fd = (first_order_populations(tt + dt).sum() - first_order_populations(tt - dt).sum()) / (2 * dt)
    rate_si = RATE * (2 / np.pi) * sici(BAND * tt / HBAR)[0]
    print(f"    first-order rate at Gamma t/hbar = {gt}: {rate_fd:.4f} /ps; (Gamma/hbar)(2/pi)Si(Bt/hbar) = {rate_si:.4f} /ps")
    assert abs(rate_fd / rate_si - 1) < 2e-3

# A5: Lorentzian final-state distribution at late time
t_late = 20 / RATE  # ps, still much less than t_H
pk_late = final_populations(t_late, EN, VEC)
lorentz = W**2 / (EK**2 + 0.25 * GAMMA**2)  # eq. (3.8)
inner = np.abs(EK) < 3 * GAMMA
print(f"A5: final-state distribution at Gamma t/hbar = 20: max relative deviation from the Lorentzian "
      f"within 3 Gamma = {np.max(np.abs(pk_late[inner] / lorentz[inner] - 1)):.2e}; sum = {pk_late.sum():.5f}")
assert np.max(np.abs(pk_late[inner] / lorentz[inner] - 1)) < 0.01
half = pk_late >= 0.5 * pk_late.max()
print(f"    full width at half maximum = {EK[half].max() - EK[half].min():.2f} meV (Gamma = {GAMMA} meV)")
assert abs((EK[half].max() - EK[half].min()) - GAMMA) <= 2 * D

# A6: recurrence at the Heisenberg time
tau = np.linspace(0.0, 10 / RATE, 1001)  # time after t_H, ps
p_rev = np.abs(survival_amplitude(T_H + tau, EN, VEC)) ** 2
p_rev_formula = (RATE * tau) ** 2 * np.exp(-RATE * tau)  # eq. (3.11)
print(f"A6: revival after t_H: max P = {p_rev.max():.4f} at tau = {tau[np.argmax(p_rev)] * RATE:.2f} hbar/Gamma; "
      f"formula 4/e^2 = {4 / np.e**2:.4f} at 2 hbar/Gamma")
assert np.max(np.abs(p_rev - p_rev_formula)) < 0.01
assert abs(p_rev.max() - 4 / np.e**2) < 0.01

# A7: level shift for an asymmetric band
E_LO, E_HI = -2.0, 18.0  # band edges relative to the level, meV
w7, ek7, en7, vec7 = build(D, GAMMA, E_LO, E_HI)
shift_pred = GAMMA / (2 * np.pi) * np.log((0 - E_LO) / (E_HI - 0))  # W^2 rho ln(...), meV
t7 = np.linspace(1 / RATE, 6 / RATE, 200)
phase = np.unwrap(np.angle(survival_amplitude(t7, en7, vec7)))
shift_num = -HBAR * np.polyfit(t7, phase, 1)[0]  # amplitude ~ exp(-i dE t/hbar): meV
# beyond lowest order: the pole z of the resolvent solves z = Sigma(z) on the second sheet, with
# Sigma(z) = (Gamma/2 pi) [ln((z - E_min)/(E_max - z)) - i pi] continued from just above the real axis
z_pole = 0j
for _ in range(60):
    z_pole = GAMMA / (2 * np.pi) * (np.log((z_pole - E_LO) / (E_HI - z_pole)) - 1j * np.pi)
decay7 = -2 * HBAR * np.polyfit(t7, np.log(np.abs(survival_amplitude(t7, en7, vec7))), 1)[0]  # width, meV
print(f"A7: level shift from the phase of the survival amplitude = {shift_num:.4f} meV; "
      f"lowest order W^2 rho ln(...) = {shift_pred:.4f} meV; pole of the resolvent: "
      f"{z_pole.real:.4f} - i {-z_pole.imag:.4f} meV (fitted width/2 = {decay7 / 2:.4f} meV)")
assert abs(shift_num / shift_pred - 1) < 0.06  # lowest order is right to O(dSigma/dE) = 4 %
assert abs(shift_num - z_pole.real) < 2e-3
assert abs(decay7 / 2 + z_pole.imag) < 5e-3  # the band edge only 4 Gamma away adds a small non-exponential term

# A8: no decay when the ladder is sparse on the scale of Gamma
sparse = {}
t_units = np.linspace(0, 12, 1201)  # time in units of hbar/Gamma
for g_over_d in (0.25, 1.0, 5.0, 50.0):
    d8 = GAMMA / g_over_d
    half_band = max(400 * d8, 10.0)  # meV; at least 400 levels on each side
    _, _, en8, vec8 = build(d8, GAMMA, -half_band, half_band)
    sparse[g_over_d] = np.abs(survival_amplitude(t_units / RATE, en8, vec8)) ** 2
late = t_units > 6
print(f"A8: Gamma/d = 0.25 (t_H = {2 * np.pi * 0.25:.2f} hbar/Gamma): mean survival probability over "
      f"12 hbar/Gamma = {sparse[0.25].mean():.3f}; maximum after 6 hbar/Gamma = {sparse[0.25][late].max():.3f} "
      f"(exp(-6) = {np.exp(-6):.4f})")
assert sparse[0.25].mean() > 0.3  # nothing like exp(-Gamma t), whose mean over this interval is 0.083
assert sparse[0.25][late].max() > 0.5  # the population keeps coming back
assert sparse[50.0][t_units > 6].max() < 5e-3

# %% [markdown]
# ## Part B. Phase space of neutron beta decay
#
# Energies in units of m_e c^2: w is the total electron energy, p = sqrt(w^2 - 1) its
# momentum, w0 the end point. The Fermi function is taken in its non-relativistic form,
# adequate for a daughter of charge Z = 1.

# %%
ME = C.physical_constants["electron mass energy equivalent in MeV"][0]  # MeV
MN = C.physical_constants["neutron mass energy equivalent in MeV"][0]  # MeV
MP = C.physical_constants["proton mass energy equivalent in MeV"][0]  # MeV
DELTA = MN - MP  # neutron-proton mass difference, MeV
W0 = DELTA / ME  # end-point total energy in units of m_e c^2 (recoil neglected)
print(f"m_n - m_p = {DELTA:.5f} MeV, end-point kinetic energy = {(DELTA - ME) * 1e3:.1f} keV, w0 = {W0:.5f}")


def fermi_function(w, z=1):
    """Non-relativistic Fermi function 2 pi eta / (1 - exp(-2 pi eta)), eta = z alpha w / p."""
    p = np.sqrt(w**2 - 1)
    x = 2 * np.pi * z * C.alpha * w / p
    return x / (1 - np.exp(-x))


def f_closed(w0):
    """Phase-space integral without the Coulomb factor, in closed form."""
    p0 = np.sqrt(w0**2 - 1)
    return p0 * (2 * w0**4 - 9 * w0**2 - 8) / 60 + 0.25 * w0 * np.log(w0 + p0)


f_plain = quad(lambda w: np.sqrt(w**2 - 1) * w * (W0 - w) ** 2, 1, W0)[0]
f_coul = quad(lambda w: fermi_function(w) * np.sqrt(w**2 - 1) * w * (W0 - w) ** 2, 1, W0)[0]
print(f"f without Coulomb factor: quadrature {f_plain:.5f}, closed form {f_closed(W0):.5f}")
print(f"f with Fermi function:    {f_coul:.5f}  (Coulomb enhancement {100 * (f_coul / f_plain - 1):.2f} %)")
assert abs(f_plain - f_closed(W0)) < 1e-8
assert abs(f_coul - 1.689) < 0.005  # literature value 1.6887 includes small recoil and finite-size terms
# Sargent's rule: f -> w0^5/30 for w0 >> 1
assert abs(f_closed(200.0) / (200.0**5 / 30) - 1) < 1e-3

GF = C.physical_constants["Fermi coupling constant"][0]  # G_F/(hbar c)^3, GeV^-2
VUD = 0.9737  # CKM matrix element (PDG)
LAMBDA = 1.2754  # |g_A/g_V| (PDG average)
RAD = 0.039  # radiative correction to the rate, dimensionless (about 3.9 %)
hbar_mev_s = C.hbar / C.e * 1e-6  # hbar in MeV s
rate_n = (GF * 1e-6) ** 2 * VUD**2 * ME**5 / (2 * np.pi**3 * hbar_mev_s) * (1 + 3 * LAMBDA**2) * f_coul * (1 + RAD)  # 1/s
print(f"Neutron lifetime from the golden rule: {1 / rate_n:.1f} s (measured: 878.4 +- 0.5 s, PDG 2025 average)")
print(f"    without the Coulomb factor and radiative correction: "
      f"{1 / (rate_n / f_coul * f_plain / (1 + RAD)):.1f} s; with g_A = 1: "
      f"{1 / (rate_n * 4 / (1 + 3 * LAMBDA**2)):.0f} s")
assert abs(1 / rate_n - 878.4) < 9.0  # within 1 %

# electron spectrum for the figure
w_grid = np.linspace(1 + 1e-6, W0, 400)
spec_plain = np.sqrt(w_grid**2 - 1) * w_grid * (W0 - w_grid) ** 2
spec_coul = fermi_function(w_grid) * spec_plain

# %% [markdown]
# ## Figure

# %%
fig, ax = plt.subplots(2, 2, figsize=(11, 8))

a = ax[0, 0]
a.semilogy(t * RATE, p_surv, color="C0", label="exact diagonalisation")
a.semilogy(t * RATE, np.exp(-RATE * t), "k--", lw=0.8, label=r"golden rule $e^{-\Gamma t/\hbar}$")
a.set_ylim(1e-6, 1.5)
a.set_xlabel(r"time $\Gamma t/\hbar$")
a.set_ylabel("survival probability")
a.set_title(r"(a) Decay into a quasi-continuum, $\Gamma/d=25$")
a.legend(loc="lower left", fontsize=8)
ins = a.inset_axes([0.55, 0.5, 0.42, 0.38])
ins.plot(tau * RATE, p_rev, color="C0")
ins.plot(tau * RATE, p_rev_formula, "k--", lw=0.8)
ins.set_xlabel(r"$\Gamma(t-t_H)/\hbar$", fontsize=8)
ins.set_title("survival probability after $t_H$ (revival)", fontsize=8)
ins.tick_params(labelsize=7)

a = ax[0, 1]
for gt, col in ((0.3, "C1"), (1.0, "C2"), (3.0, "C4"), (20.0, "C3")):
    pk_t = final_populations(gt / RATE, EN, VEC)
    a.plot(EK / GAMMA, pk_t / D, color=col, lw=0.9, label=rf"$\Gamma t/\hbar$ = {gt:g}")
a.plot(EK / GAMMA, lorentz / D, "k--", lw=0.8, label="Lorentzian (3.8)")
a.set_xlim(-6, 6)
a.set_xlabel(r"final-state energy $(E_k-E_0)/\Gamma$")
a.set_ylabel(r"population per unit energy (meV$^{-1}$)")
a.set_title("(b) Final states: sinc$^2$ narrows to a Lorentzian")
a.legend(fontsize=8)

a = ax[1, 0]
for g_over_d, p in sparse.items():
    a.plot(t_units, p, label=rf"$\Gamma/d$ = {g_over_d:g}")
a.plot(t_units, np.exp(-t_units), "k--", lw=0.8)
a.set_xlabel(r"time $\Gamma t/\hbar$")
a.set_ylabel("survival probability")
a.set_title("(c) The rule needs many final states within the width")
a.legend(fontsize=8)

a = ax[1, 1]
ke = (w_grid - 1) * ME * 1e3  # electron kinetic energy, keV
a.plot(ke, spec_coul / f_coul, color="C3", label="with Fermi function")
a.plot(ke, spec_plain / f_plain, color="0.4", ls="--", label="phase space only")
a.set_xlabel("electron kinetic energy (keV)")
a.set_ylabel(r"normalised spectrum (per $m_ec^2$)")
a.set_title("(d) Neutron beta decay: electron spectrum")
a.legend(fontsize=8)

fig.tight_layout()
fig.savefig(FIG / "golden_rule_quasicontinuum.png", dpi=150, bbox_inches="tight")
print("Saved", FIG / "golden_rule_quasicontinuum.png")
