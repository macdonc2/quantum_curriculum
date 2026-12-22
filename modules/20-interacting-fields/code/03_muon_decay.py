"""Module 20, script 03: muon decay in Fermi theory, from spinors to 2.197 microseconds.

What the script does
--------------------
mu-(p) -> e-(p') + nu_mu(k) + nubar_e(k') through the four-fermion interaction of README
worked example 3,

    M = (G_F/sqrt2) [ubar(k) gamma^mu (1 - gamma^5) u(p)] [ubar(p') gamma_mu (1 - gamma^5) v(k')].

1. Dirac algebra done numerically.  Explicit 4x4 gamma matrices and plane-wave spinors are
   built, the Clifford algebra and the spin sums  sum u ubar = pslash + m,
   sum v vbar = pslash - m  are checked, and |M|^2 summed over all spins and averaged over the
   muon spin is compared, event by event, with the trace result
       <|M|^2> = 64 G_F^2 (p.k') (p'.k)                               (README eq. E3.1)
   The electron mass is kept; the formula is exact for massless neutrinos.
2. The rate  Gamma = (1/(2 m_mu)) int dPi_3 <|M|^2>  by Monte Carlo over three-body phase
   space, by one-dimensional quadrature, and from the closed form
       Gamma = G_F^2 m_mu^5/(192 pi^3) F(m_e^2/m_mu^2),
       F(r) = 1 - 8 r + 8 r^3 - r^4 - 12 r^2 ln r.                    (README eq. E3.3)
3. Energy spectra: electron and nu_mu follow 2 x^2 (3 - 2x), the electron antineutrino
   12 x^2 (1 - x), with x = 2E/m_mu (README eq. E3.2).
4. The lifetime in seconds: lowest order, with the electron-mass factor, and with the
   one-loop QED correction 1 + (alpha/2 pi)(25/4 - pi^2), against the measured
   2.1969811(22) microseconds.
5. Lepton universality: the same formula with m_mu -> m_tau gives the tau partial width to
   e nu nu; dividing the measured branching ratio by it predicts the tau lifetime.

Units: natural units inside the calculation (GeV); the lifetime is converted with
hbar = 6.582e-25 GeV s.

Expect: every assertion passes; figure figures/muon_decay.png with three panels.

Run from the repository root:
  .venv/bin/python modules/20-interacting-fields/code/03_muon_decay.py
"""
# %%
from math import log, pi, sqrt
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import constants
from scipy.integrate import quad

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)

RNG = np.random.default_rng(1936)  # seeded: deterministic output

G_F = constants.physical_constants["Fermi coupling constant"][0]  # GeV^-2
M_MU = constants.physical_constants["muon mass energy equivalent in MeV"][0] * 1e-3  # GeV
M_E = constants.physical_constants["electron mass energy equivalent in MeV"][0] * 1e-3  # GeV
HBAR = constants.physical_constants["reduced Planck constant in eV s"][0] * 1e-9  # GeV s
ALPHA = constants.fine_structure  # dimensionless
TAU_MU_MEASURED = 2.1969811e-6  # s, Particle Data Group average
M_TAU = 1.7769  # GeV, Particle Data Group average (uncertainty about 0.1 MeV)
TAU_TAU_MEASURED = 290.3e-15  # s
BR_TAU_E = 0.1782  # measured branching ratio of tau -> e nu nu
BR_TAU_MU = 0.1739  # measured branching ratio of tau -> mu nu nu

# %% [markdown]
# ## 1. Gamma matrices and spinors (Dirac representation)

# %%
I2 = np.eye(2, dtype=complex)
Z2 = np.zeros((2, 2), dtype=complex)
SIGMA = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]], dtype=complex)
GAMMA = np.zeros((4, 4, 4), dtype=complex)  # GAMMA[mu] = gamma^mu
GAMMA[0] = np.block([[I2, Z2], [Z2, -I2]])
for i in range(3):
    GAMMA[i + 1] = np.block([[Z2, SIGMA[i]], [-SIGMA[i], Z2]])
GAMMA5 = 1j * GAMMA[0] @ GAMMA[1] @ GAMMA[2] @ GAMMA[3]
ETA = np.diag([1.0, -1.0, -1.0, -1.0])  # metric, mostly minus
P_LEFT2 = np.eye(4) - GAMMA5  # (1 - gamma^5)

for mu in range(4):
    for nu in range(4):
        anti = GAMMA[mu] @ GAMMA[nu] + GAMMA[nu] @ GAMMA[mu]
        assert np.allclose(anti, 2.0 * ETA[mu, nu] * np.eye(4))
    assert np.allclose(GAMMA5 @ GAMMA[mu] + GAMMA[mu] @ GAMMA5, 0.0)
assert np.allclose(GAMMA5 @ GAMMA5, np.eye(4))


def slash(p):
    """pslash = gamma^mu p_mu for a contravariant four-vector p = (E, px, py, pz)."""
    return GAMMA[0] * p[0] - GAMMA[1] * p[1] - GAMMA[2] * p[2] - GAMMA[3] * p[3]


def spinor_u(p, m, s):
    """Positive-energy spinor u(p, s), normalised to u^dagger u = 2E."""
    chi = np.array([1.0, 0.0], dtype=complex) if s == 0 else np.array([0.0, 1.0], dtype=complex)
    e = p[0]
    sp = sum(SIGMA[i] * p[i + 1] for i in range(3))
    return sqrt(e + m) * np.concatenate([chi, sp @ chi / (e + m)])


def spinor_v(p, m, s):
    """Negative-energy spinor v(p, s), normalised to v^dagger v = 2E."""
    chi = np.array([1.0, 0.0], dtype=complex) if s == 0 else np.array([0.0, 1.0], dtype=complex)
    e = p[0]
    sp = sum(SIGMA[i] * p[i + 1] for i in range(3))
    return sqrt(e + m) * np.concatenate([sp @ chi / (e + m), chi])


def bar(w):
    """Dirac adjoint w^dagger gamma^0."""
    return w.conj() @ GAMMA[0]


def mdot(a, b):
    """Minkowski product a.b."""
    return a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]


p_test = np.array([sqrt(0.3**2 + 0.1**2 + 0.7**2 + M_MU**2), 0.3, -0.1, 0.7])
sum_u = sum(np.outer(spinor_u(p_test, M_MU, s), bar(spinor_u(p_test, M_MU, s))) for s in (0, 1))
sum_v = sum(np.outer(spinor_v(p_test, M_MU, s), bar(spinor_v(p_test, M_MU, s))) for s in (0, 1))
assert np.allclose(sum_u, slash(p_test) + M_MU * np.eye(4))
assert np.allclose(sum_v, slash(p_test) - M_MU * np.eye(4))
print("1. Clifford algebra and spin sums verified.")

# %% [markdown]
# ## Three-body events for mu -> e nu nu


# %%
def isotropic(n):
    """n unit vectors uniformly distributed on the sphere."""
    cos_t = RNG.uniform(-1.0, 1.0, n)
    phi = RNG.uniform(0.0, 2.0 * pi, n)
    sin_t = np.sqrt(1.0 - cos_t**2)
    return np.stack([sin_t * np.cos(phi), sin_t * np.sin(phi), cos_t], axis=-1)


def events_mu_decay(m_parent, m_lepton, n):
    """Weighted events parent -> lepton(1) + nu(2) + nubar(3), neutrinos massless.

    The (1,2) pair mass m12 is drawn uniformly in [m_lepton, m_parent]; the weight is
    (range) * 2 m12/(2 pi) * Pi_2(parent; m12, 0) * Pi_2(m12; m_lepton, 0)  (GeV^2)."""
    m12 = RNG.uniform(m_lepton, m_parent, n)
    p3 = (m_parent**2 - m12**2) / (2.0 * m_parent)  # momentum of particle 3 (GeV)
    d3 = isotropic(n)
    k3 = np.concatenate([p3[:, None], p3[:, None] * d3], axis=1)
    e12 = np.sqrt(p3**2 + m12**2)
    q = (m12**2 - m_lepton**2) / (2.0 * m12)  # momentum of 1 and 2 in the (12) rest frame
    d1 = isotropic(n)
    q1 = np.concatenate([np.sqrt(q**2 + m_lepton**2)[:, None], q[:, None] * d1], axis=1)
    q2 = np.concatenate([q[:, None], -q[:, None] * d1], axis=1)
    p12vec = -p3[:, None] * d3

    def boost(v):
        dot = np.sum(v[:, 1:] * p12vec, axis=1)
        e_new = (e12 * v[:, 0] + dot) / m12
        vec_new = v[:, 1:] + p12vec * ((dot / (e12 + m12) + v[:, 0]) / m12)[:, None]
        return np.concatenate([e_new[:, None], vec_new], axis=1)

    weight = (m_parent - m_lepton) * (2.0 * m12 / (2.0 * pi)) * (p3 / (4.0 * pi * m_parent)) * (q / (4.0 * pi * m12))
    return boost(q1), boost(q2), k3, weight


def msq_trace(p, pe, k_numu, k_nuebar):
    """Spin-averaged |M|^2 = 64 G_F^2 (p.k')(p'.k); dimensionless for a 1 -> 3 process."""
    def dot(a, b):
        return a[..., 0] * b[..., 0] - np.sum(a[..., 1:] * b[..., 1:], axis=-1)

    return 64.0 * G_F**2 * dot(p, k_nuebar) * dot(pe, k_numu)


def msq_spinors(p, pe, k_numu, k_nuebar):
    """Spin-averaged |M|^2 from explicit spinors: sum over 16 spin states, divide by 2."""
    total = 0.0
    for s_mu in (0, 1):
        u_mu = spinor_u(p, M_MU, s_mu)
        for s_nu in (0, 1):
            ubar_nu = bar(spinor_u(k_numu, 0.0, s_nu))
            current1 = np.array([ubar_nu @ GAMMA[mu] @ P_LEFT2 @ u_mu for mu in range(4)])
            for s_e in (0, 1):
                ubar_e = bar(spinor_u(pe, M_E, s_e))
                for s_nb in (0, 1):
                    v_nb = spinor_v(k_nuebar, 0.0, s_nb)
                    current2 = np.array([ubar_e @ GAMMA[mu] @ P_LEFT2 @ v_nb for mu in range(4)])
                    amp = (G_F / sqrt(2.0)) * (current1[0] * current2[0] - current1[1:] @ current2[1:])
                    total += abs(amp) ** 2
    return total / 2.0


pe_s, knu_s, knb_s, _ = events_mu_decay(M_MU, M_E, 25)
p_mu_rest = np.array([M_MU, 0.0, 0.0, 0.0])
max_dev = 0.0
for i in range(25):
    lhs = msq_spinors(p_mu_rest, pe_s[i], knu_s[i], knb_s[i])
    rhs = msq_trace(p_mu_rest, pe_s[i], knu_s[i], knb_s[i])
    max_dev = max(max_dev, abs(lhs / rhs - 1.0))
print(f"   |M|^2 from spinors against 64 G_F^2 (p.k')(p'.k): largest relative deviation {max_dev:.1e}")
assert max_dev < 1e-9

# %% [markdown]
# ## 2. The decay rate three ways

# %%
N_EV = 2_000_000  # Monte Carlo events
pe, knu, knb, w = events_mu_decay(M_MU, M_E, N_EV)
p_mu = np.broadcast_to(p_mu_rest, pe.shape)
f = w * msq_trace(p_mu, pe, knu, knb) / (2.0 * M_MU)
gamma_mc, gamma_mc_err = f.mean(), f.std() / sqrt(N_EV)


def f_mass(r):
    """Phase-space factor F(r), r = m_e^2/m_mu^2."""
    return 1.0 - 8.0 * r + 8.0 * r**3 - r**4 - 12.0 * r**2 * log(r)


def gamma_quadrature(m_parent, m_lepton):
    """Gamma = G_F^2/(16 pi^3 M^3) int ds (M^2 - s)^2 (s - m^2)^2/s over the Dalitz variable s."""
    val, _ = quad(lambda s: (m_parent**2 - s) ** 2 * (s - m_lepton**2) ** 2 / s,
                  m_lepton**2, m_parent**2, epsabs=0.0, epsrel=1e-12)
    return G_F**2 * val / (16.0 * pi**3 * m_parent**3)


R = (M_E / M_MU) ** 2
gamma_0 = G_F**2 * M_MU**5 / (192.0 * pi**3)  # massless-electron tree-level rate (GeV)
gamma_tree = gamma_0 * f_mass(R)
gamma_q = gamma_quadrature(M_MU, M_E)
print("\n2. Decay rate (GeV)")
print(f"   G_F^2 m^5/(192 pi^3)            = {gamma_0:.6e}")
print(f"   times F(m_e^2/m_mu^2) = {f_mass(R):.8f} -> {gamma_tree:.6e}")
print(f"   one-dimensional quadrature       = {gamma_q:.6e}")
print(f"   Monte Carlo ({N_EV} events)   = {gamma_mc:.6e} +- {gamma_mc_err:.1e}")
assert abs(gamma_q / gamma_tree - 1.0) < 1e-9
assert abs(gamma_mc - gamma_tree) < 5.0 * gamma_mc_err
assert gamma_mc_err / gamma_tree < 2e-3

# %% [markdown]
# ## 3. Energy spectra

# %%
BINS = np.linspace(0.0, 1.0, 41)  # bins in x = 2E/m_mu
centres = 0.5 * (BINS[1:] + BINS[:-1])
norm = f.sum() * (BINS[1] - BINS[0])
spec_e, _ = np.histogram(2.0 * pe[:, 0] / M_MU, bins=BINS, weights=f)
spec_numu, _ = np.histogram(2.0 * knu[:, 0] / M_MU, bins=BINS, weights=f)
spec_nuebar, _ = np.histogram(2.0 * knb[:, 0] / M_MU, bins=BINS, weights=f)
spec_e, spec_numu, spec_nuebar = spec_e / norm, spec_numu / norm, spec_nuebar / norm


def michel(x):
    """Normalised spectrum 2 x^2 (3 - 2x) of the electron and of nu_mu."""
    return 2.0 * x**2 * (3.0 - 2.0 * x)


def nuebar_shape(x):
    """Normalised spectrum 12 x^2 (1 - x) of the electron antineutrino."""
    return 12.0 * x**2 * (1.0 - x)


def bin_average(fun):
    """Exact bin averages of a spectrum (the shapes are cubic polynomials)."""
    return np.array([quad(fun, a, b)[0] / (b - a) for a, b in zip(BINS[:-1], BINS[1:])])


dev_e = np.max(np.abs(spec_e - bin_average(michel)))
dev_numu = np.max(np.abs(spec_numu - bin_average(michel)))
dev_nb = np.max(np.abs(spec_nuebar - bin_average(nuebar_shape)))
mean_x_e = np.sum(f * 2.0 * pe[:, 0] / M_MU) / f.sum()
print("\n3. Spectra: largest deviation of a bin from the analytic shape")
print(f"   electron {dev_e:.4f}, nu_mu {dev_numu:.4f}, nubar_e {dev_nb:.4f} (peak heights 2, 2, 16/9)")
print(f"   mean electron energy fraction <x> = {mean_x_e:.4f} (7/10 for the Michel spectrum)")
assert max(dev_e, dev_numu, dev_nb) < 0.03
assert abs(mean_x_e - 0.7) < 2e-3

# %% [markdown]
# ## 4. The lifetime

# %%
rad = 1.0 + (ALPHA / (2.0 * pi)) * (25.0 / 4.0 - pi**2)  # one-loop QED correction factor
tau_0 = HBAR / gamma_0
tau_mass = HBAR / gamma_tree
tau_rad = HBAR / (gamma_tree * rad)
print("\n4. Muon lifetime")
print(f"   lowest order, m_e = 0          : {tau_0 * 1e6:.5f} microseconds")
print(f"   with F(m_e^2/m_mu^2)           : {tau_mass * 1e6:.5f}")
print(f"   with QED factor {rad:.6f}    : {tau_rad * 1e6:.5f}")
print(f"   measured                       : {TAU_MU_MEASURED * 1e6:.5f}")
assert abs(tau_0 / TAU_MU_MEASURED - 1.0) < 6e-3
assert abs(tau_rad / TAU_MU_MEASURED - 1.0) < 1e-4

# %% [markdown]
# ## 5. Lepton universality: the tau

# %%
gamma_tau_e = G_F**2 * M_TAU**5 / (192.0 * pi**3) * f_mass((M_E / M_TAU) ** 2) * rad
tau_tau_pred = BR_TAU_E * HBAR / gamma_tau_e
gamma_tau_mu = G_F**2 * M_TAU**5 / (192.0 * pi**3) * f_mass((M_MU / M_TAU) ** 2) * rad
print("\n5. Tau lepton")
print(f"   Gamma(tau -> e nu nu) = {gamma_tau_e * 1e12:.4f} meV;  predicted lifetime = BR/Gamma = "
      f"{tau_tau_pred * 1e15:.1f} fs (measured {TAU_TAU_MEASURED * 1e15:.1f} fs)")
print(f"   Gamma(tau -> mu nu nu)/Gamma(tau -> e nu nu) = {gamma_tau_mu / gamma_tau_e:.4f} (measured {BR_TAU_MU / BR_TAU_E:.4f})")
assert abs(tau_tau_pred / TAU_TAU_MEASURED - 1.0) < 0.01
assert abs(gamma_tau_mu / gamma_tau_e - BR_TAU_MU / BR_TAU_E) < 0.006  # two standard errors of the data

# %% [markdown]
# ## Figure

# %%
fig, axes = plt.subplots(1, 3, figsize=(15, 4.4))
xs = np.linspace(0.0, 1.0, 200)

ax = axes[0]
ax.step(centres, spec_e, where="mid", color="C0", label=r"$e^-$ (Monte Carlo)")
ax.step(centres, spec_numu, where="mid", color="C2", ls="--", label=r"$\nu_\mu$ (Monte Carlo)")
ax.step(centres, spec_nuebar, where="mid", color="C3", label=r"$\bar\nu_e$ (Monte Carlo)")
ax.plot(xs, michel(xs), "k-", lw=1, label=r"$2x^2(3-2x)$")
ax.plot(xs, nuebar_shape(xs), "k:", lw=1.2, label=r"$12x^2(1-x)$")
ax.set_xlabel(r"$x=2E/m_\mu$")
ax.set_ylabel(r"$(1/\Gamma)\,d\Gamma/dx$")
ax.set_title("(a) energy spectra in muon decay")
ax.legend(fontsize=8)

ax = axes[1]
s_e_numu = M_MU**2 - 2.0 * M_MU * knb[:, 0]  # m^2(e nu_mu) (GeV^2)
s_e_nub = M_MU**2 - 2.0 * M_MU * knu[:, 0]  # m^2(e nubar_e) (GeV^2)
hh = ax.hist2d(s_e_numu / M_MU**2, s_e_nub / M_MU**2, bins=60, weights=f, cmap="magma")
fig.colorbar(hh[3], ax=ax, label="rate per bin (arbitrary units)")
ax.set_xlabel(r"$m^2(e\,\nu_\mu)/m_\mu^2$")
ax.set_ylabel(r"$m^2(e\,\bar\nu_e)/m_\mu^2$")
ax.set_title(r"(b) Dalitz plot weighted by $\langle|\mathcal{M}|^2\rangle$")

ax = axes[2]
labels = ["lowest order\n$m_e=0$", "$+\\,F(m_e^2/m_\\mu^2)$", "$+$ one-loop QED"]
vals = np.array([tau_0, tau_mass, tau_rad]) * 1e6
ax.plot(range(3), vals, "o-", ms=7)
ax.axhline(TAU_MU_MEASURED * 1e6, color="r", lw=1, label="measured 2.19698 $\\mu$s")
ax.set_xticks(range(3))
ax.set_xticklabels(labels, fontsize=8)
ax.set_ylabel(r"muon lifetime ($\mu$s)")
ax.set_title("(c) lifetime from $G_F$ and $m_\\mu$")
ax.legend(fontsize=8)

fig.tight_layout()
fig.savefig(FIG / "muon_decay.png", dpi=150, bbox_inches="tight")
print("\nSaved", FIG / "muon_decay.png")
