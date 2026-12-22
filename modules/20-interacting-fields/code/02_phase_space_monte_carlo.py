"""Module 20, script 02: Lorentz-invariant phase space by Monte Carlo.

What the script does
--------------------
The n-body phase-space measure (README eq. 6.1)

    dPi_n = prod_i d^3p_i/((2 pi)^3 2 E_i) (2 pi)^4 delta^4(P - sum_i p_i)

multiplies every cross section and decay rate.  The script integrates it by Monte Carlo and
checks the results against closed forms.

1. Two-body: the volume is |p*|/(4 pi sqrt(s)) (README eq. 6.3).  Events are generated
   isotropically and four-momentum conservation and the mass shells are verified.
2. Three-body by sequential two-body decays, M -> (12) + 3 then (12) -> 1 + 2, with weights:
       dPi_3 = dPi_2(M; m12, m3) dPi_2(m12; m1, m2) dm12^2/(2 pi).
   Checks: massless volume s/(256 pi^3) (README eq. 6.6); a massive case, K+ -> pi+ pi+ pi-,
   against one-dimensional quadrature of the Dalitz-plot area (README eq. 6.5) and against
   the non-relativistic limit Q^2 sqrt(m1 m2 m3)/(64 pi^2 (m1+m2+m3)^{3/2}).
3. The Dalitz plot is uniformly populated: unweighted events of D+ -> K- pi+ pi+ are
   histogrammed in (m12^2, m23^2) and tested for flatness with chi-squared.
4. n massless particles with the RAMBO algorithm (Kleiss, Stirling and Ellis 1986), which
   produces events of equal weight.  Volumes for n = 2..6 against
       Pi_n = (2 pi)^{4-3n} (pi/2)^{n-1} s^{n-2}/((n-1)! (n-2)!)            (README eq. 6.6)
5. The Monte Carlo error falls as N^{-1/2} whatever the dimension of the integral.
6. A physical use: sigma(phi phi -> phi phi) = lambda^2/(32 pi s) in phi^4 theory (README
   eq. 7.1) from the generated events, for a Higgs-like coupling at sqrt(s) = 1 TeV.

Units: natural units; energies, momenta and masses in GeV.  The n-body volume has mass
dimension 2n - 4 (GeV^{2n-4}).  Cross sections are converted with (hbar c)^2 = 0.3894 mb GeV^2.

Expect: every assertion passes; figure figures/phase_space.png with four panels.

Run from the repository root:
  .venv/bin/python modules/20-interacting-fields/code/02_phase_space_monte_carlo.py
"""
# %%
from math import factorial, pi, sqrt
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import quad

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)

RNG = np.random.default_rng(20)  # seeded generator: the script is deterministic
GEV2_TO_MB = 0.3893794  # (hbar c)^2 in mb GeV^2

# particle masses in GeV (Particle Data Group values)
M_KPLUS = 0.493677  # charged kaon
M_PIPLUS = 0.139570  # charged pion
M_DPLUS = 1.86966  # D+ meson

# %% [markdown]
# ## Kinematic helpers


# %%
def kallen(a, b, c):
    """Kallen triangle function lambda(a, b, c) = a^2 + b^2 + c^2 - 2ab - 2bc - 2ca."""
    return a * a + b * b + c * c - 2.0 * (a * b + b * c + c * a)


def pstar(m, m1, m2):
    """Momentum of either daughter in the rest frame of a parent of mass m (GeV)."""
    return np.sqrt(np.maximum(kallen(m * m, m1 * m1, m2 * m2), 0.0)) / (2.0 * m)


def minkowski_sq(p):
    """Invariant square of four-vectors stored as (..., 4) arrays (E, px, py, pz)."""
    return p[..., 0] ** 2 - np.sum(p[..., 1:] ** 2, axis=-1)


def isotropic(n):
    """n unit vectors uniformly distributed on the sphere."""
    cos_t = RNG.uniform(-1.0, 1.0, n)
    phi = RNG.uniform(0.0, 2.0 * pi, n)
    sin_t = np.sqrt(1.0 - cos_t**2)
    return np.stack([sin_t * np.cos(phi), sin_t * np.sin(phi), cos_t], axis=-1)


def boost(p, parent):
    """Boost four-vectors p from the rest frame of `parent` to the frame in which the
    parent has four-momentum `parent` (arrays of shape (n, 4))."""
    m = np.sqrt(minkowski_sq(parent))
    e, vec = p[:, 0], p[:, 1:]
    pe, pvec = parent[:, 0], parent[:, 1:]
    dot = np.sum(vec * pvec, axis=1)
    e_new = (pe * e + dot) / m
    vec_new = vec + pvec * ((dot / (pe + m) + e) / m)[:, None]
    return np.concatenate([e_new[:, None], vec_new], axis=1)


def two_body(m, m1, m2, n):
    """n isotropic decays m -> m1 + m2 in the parent rest frame.

    Returns the two sets of four-momenta and the phase-space volume |p*|/(4 pi m)."""
    p = pstar(m, m1, m2) * np.ones(n)
    direction = isotropic(n)
    p1 = np.concatenate([np.sqrt(p**2 + m1**2)[:, None], p[:, None] * direction], axis=1)
    p2 = np.concatenate([np.sqrt(p**2 + m2**2)[:, None], -p[:, None] * direction], axis=1)
    return p1, p2, p / (4.0 * pi * m)


def three_body(m, m1, m2, m3, n):
    """n weighted events m -> 1 + 2 + 3 in the parent rest frame.

    m12 is drawn uniformly between m1 + m2 and m - m3.  The weight of an event is
    (m_max - m_min) * 2 m12/(2 pi) * Pi_2(m; m12, m3) * Pi_2(m12; m1, m2), so that the mean
    weight estimates the three-body volume (GeV^2)."""
    lo, hi = m1 + m2, m - m3
    m12 = RNG.uniform(lo, hi, n)
    # first step: parent -> (12) + 3
    p3mag = pstar(m, m12, m3)
    d3 = isotropic(n)
    p3 = np.concatenate([np.sqrt(p3mag**2 + m3**2)[:, None], p3mag[:, None] * d3], axis=1)
    p12 = np.concatenate([np.sqrt(p3mag**2 + m12**2)[:, None], -p3mag[:, None] * d3], axis=1)
    # second step: (12) -> 1 + 2 in its own rest frame, then boost
    p1mag = pstar(m12, m1, m2)
    d1 = isotropic(n)
    q1 = np.concatenate([np.sqrt(p1mag**2 + m1**2)[:, None], p1mag[:, None] * d1], axis=1)
    q2 = np.concatenate([np.sqrt(p1mag**2 + m2**2)[:, None], -p1mag[:, None] * d1], axis=1)
    p1, p2 = boost(q1, p12), boost(q2, p12)
    weight = (hi - lo) * (2.0 * m12 / (2.0 * pi)) * (p3mag / (4.0 * pi * m)) * (p1mag / (4.0 * pi * m12))
    return p1, p2, p3, weight


def dalitz_volume(m, m1, m2, m3):
    """Three-body volume by quadrature: (1/(128 pi^3 m^2)) * area of the Dalitz plot.

    At fixed m12^2 the range of m23^2 has length 4 p2* p3* in the (12) rest frame, which
    equals sqrt(lambda(m12^2, m1^2, m2^2) lambda(m^2, m12^2, m3^2))/m12^2."""
    def width(s12):
        return sqrt(max(kallen(s12, m1 * m1, m2 * m2), 0.0) * max(kallen(m * m, s12, m3 * m3), 0.0)) / s12

    area, _ = quad(width, (m1 + m2) ** 2, (m - m3) ** 2, epsabs=0.0, epsrel=1e-11)
    return area / (128.0 * pi**3 * m * m)


def massless_volume(n, s):
    """Closed-form n-body volume for massless particles (GeV^{2n-4})."""
    return (2.0 * pi) ** (4 - 3 * n) * (pi / 2.0) ** (n - 1) * s ** (n - 2) / (factorial(n - 1) * factorial(n - 2))


# %% [markdown]
# ## 1. Two-body phase space

# %%
N_EV = 400_000  # events per Monte Carlo sample
p1, p2, vol2 = two_body(M_KPLUS, M_PIPLUS, M_PIPLUS, 1000)
total = p1 + p2
print("1. Two-body K -> pi pi kinematics (masses of the neutral mode set equal for the test)")
print(f"   |p*| = {pstar(M_KPLUS, M_PIPLUS, M_PIPLUS) * 1e3:.2f} MeV, volume = {vol2[0]:.6f}"
      f"  (massless value 1/(8 pi) = {1 / (8 * pi):.6f})")
assert np.allclose(total[:, 0], M_KPLUS) and np.allclose(total[:, 1:], 0.0, atol=1e-12)
assert np.allclose(minkowski_sq(p1), M_PIPLUS**2)
assert abs(two_body(1.0, 0.0, 0.0, 1)[2][0] - 1.0 / (8.0 * pi)) < 1e-15

# %% [markdown]
# ## 2. Three-body phase space

# %%
print("\n2. Three-body volumes")
s_test = 1.0  # GeV^2
*_, w0 = three_body(sqrt(s_test), 0.0, 0.0, 0.0, N_EV)
mc0, err0 = w0.mean(), w0.std() / sqrt(N_EV)
exact0 = s_test / (256.0 * pi**3)
print(f"   massless, s = 1 GeV^2: MC {mc0:.6e} +- {err0:.1e}   exact s/(256 pi^3) = {exact0:.6e}")
assert abs(mc0 - exact0) < 5.0 * err0 and err0 / exact0 < 3e-3
assert abs(dalitz_volume(1.0, 0.0, 0.0, 0.0) - exact0) < 1e-10 * exact0
assert abs(massless_volume(3, s_test) - exact0) < 1e-15

k1, k2, k3, wk = three_body(M_KPLUS, M_PIPLUS, M_PIPLUS, M_PIPLUS, N_EV)
mck, errk = wk.mean(), wk.std() / sqrt(N_EV)
exactk = dalitz_volume(M_KPLUS, M_PIPLUS, M_PIPLUS, M_PIPLUS)
q_value = M_KPLUS - 3.0 * M_PIPLUS  # kinetic energy released (GeV)
nonrel = q_value**2 * sqrt(M_PIPLUS**3) / (64.0 * pi**2 * (3.0 * M_PIPLUS) ** 1.5)
print(f"   K+ -> 3 pi (Q = {q_value * 1e3:.2f} MeV): MC {mck:.5e} +- {errk:.1e} GeV^2, "
      f"Dalitz quadrature {exactk:.5e}, non-relativistic formula {nonrel:.5e}")
ktot = k1 + k2 + k3
assert np.allclose(ktot[:, 0], M_KPLUS) and np.allclose(ktot[:, 1:], 0.0, atol=1e-12)
assert np.allclose(minkowski_sq(k1), M_PIPLUS**2) and np.allclose(minkowski_sq(k2), M_PIPLUS**2)
assert abs(mck - exactk) < 5.0 * errk and errk / exactk < 3e-3
assert abs(nonrel / exactk - 1.0) < 0.10  # pions are slow here: T/m ~ 0.18
vol2_k = pstar(M_KPLUS, M_PIPLUS, M_PIPLUS) / (4.0 * pi * M_KPLUS)
print(f"   ratio of three- to two-body volume, in units of m_K^2: {exactk / vol2_k / M_KPLUS**2:.2e}")

# %% [markdown]
# ## 3. Uniformity of the Dalitz plot
#
# Unweight the events (accept with probability w/w_max) and histogram them in the two
# invariant masses squared.  Pure phase space fills the kinematically allowed region evenly.

# %%
M_K, M_PI = M_KPLUS, M_PIPLUS
d1, d2, d3, wd = three_body(M_DPLUS, M_K, M_PI, M_PI, 2 * N_EV)
keep = RNG.uniform(0.0, wd.max(), wd.size) < wd
s12 = minkowski_sq(d1 + d2)[keep]  # m^2(K pi_1) (GeV^2)
s23 = minkowski_sq(d2 + d3)[keep]  # m^2(pi_1 pi_2) (GeV^2)
print(f"\n3. D+ -> K- pi+ pi+: {keep.sum()} unweighted events from {wd.size} weighted")

NB = 14  # bins per axis
h, xe, ye = np.histogram2d(s12, s23, bins=NB,
                           range=[[(M_K + M_PI) ** 2, (M_DPLUS - M_PI) ** 2],
                                  [(2 * M_PI) ** 2, (M_DPLUS - M_K) ** 2]])


def s23_limits(s):
    """Kinematic limits of m23^2 at fixed m12^2 = s for D -> K(1) pi(2) pi(3)."""
    m12 = np.sqrt(s)
    e2 = (s - M_K**2 + M_PI**2) / (2.0 * m12)
    e3 = (M_DPLUS**2 - s - M_PI**2) / (2.0 * m12)
    q2, q3 = np.sqrt(np.maximum(e2**2 - M_PI**2, 0.0)), np.sqrt(np.maximum(e3**2 - M_PI**2, 0.0))
    return (e2 + e3) ** 2 - (q2 + q3) ** 2, (e2 + e3) ** 2 - (q2 - q3) ** 2


# keep only bins that lie wholly inside the boundary (test the four corners and the centre)
inside = np.zeros((NB, NB), dtype=bool)
for i in range(NB):
    for j in range(NB):
        ok = True
        for sx in (xe[i], 0.5 * (xe[i] + xe[i + 1]), xe[i + 1]):
            lo, hi = s23_limits(sx)
            ok &= bool(lo < ye[j] and ye[j + 1] < hi)
        inside[i, j] = ok
counts = h[inside]
chi2 = np.sum((counts - counts.mean()) ** 2 / counts.mean())
ndof = counts.size - 1
print(f"   {counts.size} interior bins, mean {counts.mean():.0f} events; chi^2/dof = {chi2 / ndof:.2f}")
assert counts.size > 40
assert abs(chi2 / ndof - 1.0) < 6.0 * sqrt(2.0 / ndof)

# %% [markdown]
# ## 4. RAMBO: n massless particles with equal weights


# %%
def rambo_massless(n, e_cm, n_events):
    """RAMBO: n_events sets of n massless four-momenta summing to (e_cm, 0, 0, 0).

    Step 1: draw q_i isotropically with energies distributed as E exp(-E).
    Step 2: boost and rescale the set so that it has total momentum zero and energy e_cm.
    Every event has the same weight, the n-body volume."""
    energy = -np.log(RNG.uniform(size=(n_events, n)) * RNG.uniform(size=(n_events, n)))
    direction = isotropic(n_events * n).reshape(n_events, n, 3)
    q = np.concatenate([energy[..., None], energy[..., None] * direction], axis=-1)
    q_tot = q.sum(axis=1)  # (n_events, 4)
    mass = np.sqrt(minkowski_sq(q_tot))
    b = -q_tot[:, 1:] / mass[:, None]
    x = e_cm / mass
    gamma = q_tot[:, 0] / mass
    a = 1.0 / (1.0 + gamma)
    bq = np.einsum("ej,enj->en", b, q[..., 1:])
    p0 = x[:, None] * (gamma[:, None] * q[..., 0] + bq)
    pvec = x[:, None, None] * (q[..., 1:] + b[:, None, :] * q[..., 0:1]
                               + (a[:, None] * bq)[..., None] * b[:, None, :])
    return np.concatenate([p0[..., None], pvec], axis=-1)


print("\n4. Massless n-body volumes at sqrt(s) = 1 GeV")
ev = rambo_massless(5, 1.0, 2000)
tot = ev.sum(axis=1)
assert np.allclose(tot[:, 0], 1.0) and np.allclose(tot[:, 1:], 0.0, atol=1e-12)
assert np.allclose(minkowski_sq(ev), 0.0, atol=1e-12)

# Independent Monte Carlo check of the closed form for n = 4: chain of sequential decays
# M -> (123) + 4, with the three-body volume of the (123) system known analytically.
m123 = RNG.uniform(0.0, 1.0, N_EV)  # invariant mass of the three-body subsystem (GeV)
w4 = 1.0 * (2.0 * m123 / (2.0 * pi)) * ((1.0 - m123**2) / 2.0 / (4.0 * pi)) * (m123**2 / (256.0 * pi**3))
mc4, err4 = w4.mean(), w4.std() / sqrt(N_EV)
print(f"   n = 4 by recursion: MC {mc4:.5e} +- {err4:.0e}, closed form {massless_volume(4, 1.0):.5e}")
assert abs(mc4 - massless_volume(4, 1.0)) < 5.0 * err4

# Use RAMBO events to integrate a non-trivial function with a known answer: the mean of
# m12^2/s over n-body massless phase space is 2/(n(n-1)), because the n(n-1)/2 pair
# masses squared add up to s.
for n in range(2, 7):
    ev = rambo_massless(n, 1.0, 100_000)
    s12_n = minkowski_sq(ev[:, 0] + ev[:, 1])
    mean, err = s12_n.mean(), s12_n.std() / sqrt(len(s12_n))
    print(f"   n = {n}: volume {massless_volume(n, 1.0):.4e} GeV^{2 * n - 4},  <m12^2/s> = {mean:.4f} "
          f"+- {err:.4f}  (exact {2.0 / (n * (n - 1)):.4f})")
    assert abs(mean - 2.0 / (n * (n - 1))) < 5.0 * err + 1e-12

# %% [markdown]
# ## 5. Convergence: the error falls as N^{-1/2}

# %%
sizes = np.array([10**3, 3 * 10**3, 10**4, 3 * 10**4, 10**5, 3 * 10**5, 10**6])  # sample sizes
rel_err, est_err = [], []
for size in sizes:
    *_, w = three_body(M_KPLUS, M_PIPLUS, M_PIPLUS, M_PIPLUS, int(size))
    rel_err.append(abs(w.mean() - exactk) / exactk)
    est_err.append(w.std() / sqrt(size) / exactk)
slope = np.polyfit(np.log(sizes), np.log(est_err), 1)[0]
print(f"\n5. Estimated error against sample size: slope {slope:.3f} (expected -0.5)")
assert abs(slope + 0.5) < 0.02

# %% [markdown]
# ## 6. A cross section from the events
#
# phi phi -> phi phi at lowest order has M = -lambda.  With two identical particles in the
# final state the phase space is halved.  lambda = 3 m_h^2/v^2 is the quartic self-coupling
# of the Higgs field in the normalisation lambda phi^4/4!.

# %%
M_H, VEV = 125.25, 246.22  # Higgs mass and vacuum expectation value (GeV)
LAM = 3.0 * M_H**2 / VEV**2  # dimensionless quartic coupling
SQRT_S = 1000.0  # centre-of-mass energy (GeV)
s_h = SQRT_S**2
_, _, vol = two_body(SQRT_S, M_H, M_H, 10)
p_in = pstar(SQRT_S, M_H, M_H)  # initial momentum in the centre-of-mass frame (GeV)
flux = 4.0 * p_in * SQRT_S  # 4 E_A E_B |v_A - v_B| (GeV^2)
sigma_mc = 0.5 * LAM**2 * vol[0] / flux  # GeV^-2
sigma_exact = LAM**2 / (32.0 * pi * s_h)
print(f"\n6. lambda = 3 m_h^2/v^2 = {LAM:.4f};  sigma(sqrt(s) = 1 TeV) = {sigma_mc:.3e} GeV^-2 "
      f"= {sigma_mc * GEV2_TO_MB * 1e9:.2f} pb   (lambda^2/(32 pi s) = {sigma_exact:.3e} GeV^-2)")
assert abs(sigma_mc - sigma_exact) < 1e-12 * sigma_exact

# %% [markdown]
# ## Figure

# %%
fig, axes = plt.subplots(2, 2, figsize=(11, 8.5))

ax = axes[0, 0]
hh = ax.hist2d(s12, s23, bins=70, cmap="viridis")
sx = np.linspace((M_K + M_PI) ** 2, (M_DPLUS - M_PI) ** 2, 400)
lo, hi = s23_limits(sx)
ax.plot(sx, lo, "w", lw=1.2)
ax.plot(sx, hi, "w", lw=1.2)
fig.colorbar(hh[3], ax=ax, label="events per bin")
ax.set_xlabel(r"$m^2(K^-\pi^+_1)$ (GeV$^2$)")
ax.set_ylabel(r"$m^2(\pi^+_1\pi^+_2)$ (GeV$^2$)")
ax.set_title(r"(a) $D^+\to K^-\pi^+\pi^+$, pure phase space")

ax = axes[0, 1]
# kinetic-energy spectrum of one pion in K -> 3 pi, weighted events against the exact curve
t1 = (k1[:, 0] - M_PIPLUS) * 1e3  # MeV
ax.hist(t1, bins=50, weights=wk / wk.sum() / (t1.max() / 50), histtype="step", color="C0", label="Monte Carlo")
# exact: dPi_3/dE_1 is proportional to the length of the allowed E_2 interval
e1 = np.linspace(M_PIPLUS, (M_KPLUS**2 - 3.0 * M_PIPLUS**2) / (2.0 * M_KPLUS), 300)
s23_k = M_KPLUS**2 + M_PIPLUS**2 - 2.0 * M_KPLUS * e1
length = np.sqrt(np.maximum(e1**2 - M_PIPLUS**2, 0.0)) * np.sqrt(np.maximum(1.0 - 4.0 * M_PIPLUS**2 / s23_k, 0.0))
t_axis = (e1 - M_PIPLUS) * 1e3
dt = t_axis[1] - t_axis[0]
ax.plot(t_axis, length / (length.sum() * dt), "r-", lw=1, label="exact")
ax.set_xlabel(r"pion kinetic energy $T_1$ (MeV)")
ax.set_ylabel("probability density (MeV$^{-1}$)")
ax.set_title(r"(b) $K^+\to\pi^+\pi^+\pi^-$: one-pion spectrum")
ax.legend(fontsize=8)

ax = axes[1, 0]
ns = np.arange(2, 9)
ax.semilogy(ns, [massless_volume(int(n), 1.0) for n in ns], "o-")
ax.set_xlabel("number of final-state particles $n$")
ax.set_ylabel(r"massless volume at $s=1$ GeV$^2$ (GeV$^{2n-4}$)")
ax.set_title(r"(c) each extra particle costs $s/16\pi^2 n(n-1)$")

ax = axes[1, 1]
ax.loglog(sizes, est_err, "s-", label="estimated standard error")
ax.loglog(sizes, rel_err, "o", label="actual error")
ax.loglog(sizes, est_err[0] * np.sqrt(sizes[0] / sizes), "k:", label=r"$N^{-1/2}$")
ax.set_xlabel("number of events $N$")
ax.set_ylabel("relative error of the $K\\to3\\pi$ volume")
ax.set_title("(d) Monte Carlo convergence")
ax.legend(fontsize=8)

fig.tight_layout()
fig.savefig(FIG / "phase_space.png", dpi=150, bbox_inches="tight")
print("\nSaved", FIG / "phase_space.png")
