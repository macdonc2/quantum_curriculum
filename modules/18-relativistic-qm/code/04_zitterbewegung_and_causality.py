"""Wave packets of the one-dimensional Dirac equation: zitterbewegung, the
positive-energy projection, and causality.

What it computes
----------------
The free Dirac equation in one space dimension,

    i d psi/dt = (sigma_x p + sigma_z m) psi,        psi = (psi_1, psi_2),

is solved exactly in momentum space: each Fourier component is rotated by
exp(-i H(k) t) = cos(E t) - i sin(E t) H(k)/E with E = sqrt(k^2 + m^2).

1. Zitterbewegung (README section 9.4).  A Gaussian packet with initial spinor
   chi is a superposition of positive- and negative-energy waves, and <x>(t)
   oscillates at angular frequency 2E with amplitude of order 1/2m.  The
   FFT result is compared with the closed form (9.11),
       <x>(t) - <x>(0) = int dk/2pi |f(k)|^2 { n_x (n.s) t
                + [s_x - n_x (n.s)] sin(2Et)/2E + (n x s)_x (1 - cos 2Et)/2E },
   where n = (k, 0, m)/E and s = chi^dagger sigma chi.
2. Projection onto positive energies removes the oscillation entirely: the
   projected packet moves at the mean group velocity <k/E>.
3. Causality.  An initial state supported on |x| < a evolves under the Dirac
   equation into a state supported on |x| < a + t: nothing leaves the light
   cone.  The same initial profile evolved with the positive-energy scalar
   Hamiltonian sqrt(p^2 + m^2) leaks outside it.  And the positive-energy part
   of a compactly supported Dirac spinor is not compactly supported to begin
   with.  A one-particle theory can have positive energies or strict
   localisation, not both (section 9.6).

Units: natural units with m = 1; lengths and times in units of the reduced
Compton wavelength 1/m (386 fm, or 1.29e-21 s, for the electron).

Expected run time: a few seconds.
"""

# %%
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import constants as const
from scipy.integrate import quad

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)

M = 1.0  # mass (unit of energy)
N = 2**15  # number of grid points
LBOX = 320.0  # length of the periodic box (units of 1/m)
X = (np.arange(N) - N // 2) * (LBOX / N)  # position grid (units of 1/m)
DX = LBOX / N  # grid spacing (units of 1/m)
K = 2 * np.pi * np.fft.fftfreq(N, d=DX)  # wavenumber grid (units of m)
EK = np.sqrt(K**2 + M**2)  # energy of each Fourier component (units of m)

SIGMA = [
    np.array([[0, 1], [1, 0]], dtype=complex),
    np.array([[0, -1j], [1j, 0]], dtype=complex),
    np.array([[1, 0], [0, -1]], dtype=complex),
]  # Pauli matrices


# %%
def evolve(psi0, t):
    """Exact free Dirac evolution of a two-component wavefunction psi0[2, N] over time t."""
    f1, f2 = np.fft.fft(psi0[0]), np.fft.fft(psi0[1])
    c, s = np.cos(EK * t), np.sin(EK * t) / EK
    # H(k) = [[m, k], [k, -m]]
    g1 = c * f1 - 1j * s * (M * f1 + K * f2)
    g2 = c * f2 - 1j * s * (K * f1 - M * f2)
    return np.array([np.fft.ifft(g1), np.fft.ifft(g2)])


def project_positive(psi0):
    """Projection onto positive-energy states, Lambda_+ = (1 + H/E)/2 in momentum space."""
    f1, f2 = np.fft.fft(psi0[0]), np.fft.fft(psi0[1])
    g1 = 0.5 * (f1 + (M * f1 + K * f2) / EK)
    g2 = 0.5 * (f2 + (K * f1 - M * f2) / EK)
    return np.array([np.fft.ifft(g1), np.fft.ifft(g2)])


def density(psi):
    return np.abs(psi[0]) ** 2 + np.abs(psi[1]) ** 2


def mean_x(psi):
    rho = density(psi)
    return np.sum(X * rho) / np.sum(rho)


def gaussian_packet(width, k0, chi):
    """Normalised Gaussian of rms position width `width`, mean wavenumber k0, constant spinor chi."""
    envelope = (2 * np.pi * width**2) ** -0.25 * np.exp(-(X**2) / (4 * width**2)) * np.exp(1j * k0 * X)
    chi = np.asarray(chi, dtype=complex)
    chi = chi / np.linalg.norm(chi)
    return np.array([chi[0] * envelope, chi[1] * envelope]), chi


def mean_x_closed_form(t, width, k0, chi):
    """Equation (9.11) by quadrature over the Gaussian momentum distribution."""
    s = np.array([np.real(chi.conj() @ sig @ chi) for sig in SIGMA])  # spin vector of chi
    sk = 1.0 / (2 * width)  # rms width of |f(k)|^2 (units of m)

    def integrand(k):
        e = np.sqrt(k**2 + M**2)
        n = np.array([k, 0.0, M]) / e
        ns = n @ s
        n_cross_s_x = n[1] * s[2] - n[2] * s[1]
        weight = np.exp(-((k - k0) ** 2) / (2 * sk**2)) / (np.sqrt(2 * np.pi) * sk)
        return weight * (n[0] * ns * t + (s[0] - n[0] * ns) * np.sin(2 * e * t) / (2 * e) + n_cross_s_x * (1 - np.cos(2 * e * t)) / (2 * e))

    val, _ = quad(integrand, k0 - 10 * sk, k0 + 10 * sk, limit=400, epsabs=1e-12, epsrel=1e-11)
    return val


# %% [markdown]
# ## 1. Zitterbewegung

# %%
print("1. Zitterbewegung of Gaussian packets")
omega_zb = 2 * const.m_e * const.c**2 / const.hbar  # zitterbewegung angular frequency of an electron at rest (rad/s)
amp_zb = const.hbar / (2 * const.m_e * const.c)  # its amplitude 1/2m (m)
print(f"  electron at rest: 2m = {omega_zb:.3e} rad/s, period {2 * np.pi / omega_zb:.2e} s, amplitude 1/2m = {amp_zb * 1e15:.1f} fm")

TS = np.linspace(0.0, 40.0, 401)  # times (units of 1/m)
CASES = [
    # (label, rms width in x, mean wavenumber, initial spinor)
    ("at rest, $\\chi=(1,i)/\\sqrt{2}$, $\\Delta x = 10/m$", 10.0, 0.0, [1, 1j]),
    ("at rest, $\\chi=(1,i)/\\sqrt{2}$, $\\Delta x = 1/m$", 1.0, 0.0, [1, 1j]),
    ("$k_0 = m$, $\\chi=(1,0)$, $\\Delta x = 10/m$", 10.0, 1.0, [1, 0]),
]
traces = []
for label, width, k0, chi_in in CASES:
    psi0, chi = gaussian_packet(width, k0, chi_in)
    assert abs(np.sum(density(psi0)) * DX - 1) < 1e-10
    x_num = np.array([mean_x(evolve(psi0, t)) for t in TS])
    x_ana = np.array([mean_x_closed_form(t, width, k0, chi) for t in TS[::20]])
    err = np.max(np.abs(x_num[::20] - x_ana))
    print(f"  {label:52s} max |FFT - closed form| = {err:.1e}")
    assert err < 1e-6, "FFT evolution disagrees with (9.11)"
    traces.append((label, x_num))

# The wide packet at rest: amplitude 1/2m (peak-to-peak 1/m) and angular frequency 2m.
x_wide = traces[0][1]
early = TS < 6
print(f"  wide packet at rest: min <x> = {x_wide[early].min():.4f} (expect about -1/m), max = {x_wide[early].max():.4f}")
assert abs(x_wide[early].min() + 1.0) < 0.02
first_min = np.argmax(np.diff(x_wide) > 0)  # index of the first local minimum of <x>(t)
period = 2 * TS[first_min]  # the first minimum is half a period after the start
print(f"  period from the first minimum: {period:.2f}/m (expect pi/m = {np.pi:.2f})")
assert abs(period - np.pi) < 0.11
# drift velocity of the moving (1,0) packet: k m / E^2, not the group velocity k/E
k0 = 1.0
drift = np.polyfit(TS, traces[2][1], 1)[0]
print(f"  packet with k0 = m and chi = (1,0): mean drift {drift:.4f} c;  k m/E^2 = {k0 * M / (k0**2 + M**2):.4f},  group velocity k/E = {k0 / np.sqrt(k0**2 + M**2):.4f}")
assert abs(drift - 0.5) < 0.01

# %% [markdown]
# ## 2. Positive-energy packets do not tremble

# %%
print("\n2. Positive-energy projection")
psi0, chi = gaussian_packet(10.0, 1.0, [1, 0])
psi_plus = project_positive(psi0)
w_plus = np.sum(density(psi_plus)) * DX  # weight of the positive-energy part
x_plus = np.array([mean_x(evolve(psi_plus, t)) for t in TS])
fit = np.polyfit(TS, x_plus, 1)
wiggle = np.max(np.abs(x_plus - np.polyval(fit, TS)))
sk = 1.0 / 20.0  # rms width of |f(k)|^2 for this packet (units of m)
# mean group velocity of the projected packet: weight |f|^2 (1 + n.s)/2 with n.s = m/E
num = quad(lambda k: np.exp(-((k - 1) ** 2) / (2 * sk**2)) * 0.5 * (1 + M / np.hypot(k, M)) * k / np.hypot(k, M), 0.5, 1.5)[0]
den = quad(lambda k: np.exp(-((k - 1) ** 2) / (2 * sk**2)) * 0.5 * (1 + M / np.hypot(k, M)), 0.5, 1.5)[0]
print(f"  weight of the positive-energy part of chi = (1,0) at k0 = m: {w_plus:.4f}  (expect (1 + m/E)/2 = {0.5 * (1 + 1 / np.sqrt(2)):.4f})")
print(f"  velocity of the projected packet: {fit[0]:.5f};  <k/E> = {num / den:.5f}")
print(f"  largest departure of <x>(t) from a straight line: {wiggle:.1e}/m  (unprojected packet: {np.max(np.abs(traces[2][1] - np.polyval(np.polyfit(TS, traces[2][1], 1), TS))):.2f}/m)")
assert abs(fit[0] - num / den) < 1e-4
assert wiggle < 1e-3
traces.append(("same, projected on $E>0$", x_plus))

# %% [markdown]
# ## 3. Causality

# %%
print("\n3. Propagation and the light cone")
A_SUPP = 2.0  # half-width of the support of the initial state (units of 1/m)
T_END = 6.0  # evolution time (units of 1/m)
bump = np.zeros(N)
inside = np.abs(X) < A_SUPP
bump[inside] = np.exp(-1.0 / (1.0 - (X[inside] / A_SUPP) ** 2))  # smooth bump, exactly zero outside |x| < a
bump /= np.sqrt(np.sum(bump**2) * DX)
psi_bump = np.array([bump.astype(complex), np.zeros(N, dtype=complex)])  # spinor (1, 0) times the bump

rho_dirac = density(evolve(psi_bump, T_END))
outside = np.abs(X) > A_SUPP + T_END + 0.2  # a margin of a few grid cells
leak_dirac = np.sum(rho_dirac[outside]) * DX
# The same scalar profile evolved with the positive-energy "square-root" Hamiltonian.
phi_t = np.fft.ifft(np.exp(-1j * EK * T_END) * np.fft.fft(bump))
rho_sqrt = np.abs(phi_t) ** 2
leak_sqrt = np.sum(rho_sqrt[outside]) * DX
# Positive-energy part of the Dirac bump, at t = 0 and at T_END.
psi_bump_plus = project_positive(psi_bump)
rho_plus0 = density(psi_bump_plus)
leak_plus0 = np.sum(rho_plus0[np.abs(X) > A_SUPP + 0.2]) * DX / (np.sum(rho_plus0) * DX)
decay = -np.polyfit(X[(X > A_SUPP + 4) & (X < A_SUPP + 9)], np.log(rho_plus0[(X > A_SUPP + 4) & (X < A_SUPP + 9)]), 1)[0]

print(f"  initial support |x| < {A_SUPP}/m, time t = {T_END}/m")
print(f"  Dirac:            probability outside |x| < a + t = {leak_dirac:.1e}")
print(f"  sqrt(p^2 + m^2):  probability outside |x| < a + t = {leak_sqrt:.2e}")
print(f"  positive-energy part of the Dirac bump at t = 0: fraction outside |x| < a = {leak_plus0:.2e},")
print(f"      tail decays as exp(-{decay:.2f} |x|)  (expect exp(-2 m |x|) up to a power law)")
assert leak_dirac < 1e-20, "Dirac evolution must stay inside the light cone"
assert leak_sqrt > 1e-6, "the square-root Hamiltonian must leak outside the light cone"
assert leak_plus0 > 1e-6
assert 1.8 < decay < 2.6

# %% [markdown]
# ## Figure

# %%
fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.2))

ax = axes[0]
for (label, x_num), style in zip(traces[:2], ("C3-", "C0-")):
    ax.plot(TS, x_num, style, lw=1.4, label=label)
ax.axhline(-0.5, color="0.6", lw=0.8, ls=":")
ax.set_xlabel("time $t$ (units of $1/m$)")
ax.set_ylabel(r"$\langle x\rangle$ (units of $1/m$)")
ax.set_title("Zitterbewegung of a packet at rest")
ax.legend(frameon=False, fontsize=7.5, loc="upper right")
ax.set_ylim(-1.15, 0.45)

ax = axes[1]
ax.plot(TS, traces[2][1], "C3-", lw=1.4, label=traces[2][0])
ax.plot(TS, traces[3][1], "k--", lw=1.4, label=traces[3][0])
ax.set_xlabel("time $t$ (units of $1/m$)")
ax.set_ylabel(r"$\langle x\rangle$ (units of $1/m$)")
ax.set_title("Moving packet: mixed-energy and positive-energy")
ax.legend(frameon=False, fontsize=7.5)

ax = axes[2]
sel = np.abs(X) < 16
ax.semilogy(X[sel], np.maximum(rho_dirac[sel], 1e-30), "C3-", lw=1.5, label="Dirac equation")
ax.semilogy(X[sel], np.maximum(rho_sqrt[sel], 1e-30), "C0-", lw=1.5, label=r"$\sqrt{p^2+m^2}$, scalar")
ax.semilogy(X[sel], np.maximum(bump[sel] ** 2, 1e-30), color="0.6", lw=1.0, label="initial density")
for edge in (-(A_SUPP + T_END), A_SUPP + T_END):
    ax.axvline(edge, color="k", ls=":", lw=1)
ax.set_ylim(1e-22, 3)
ax.set_xlabel("$x$ (units of $1/m$)")
ax.set_ylabel("probability density (units of $m$)")
ax.set_title(f"Density at $t = {T_END:.0f}/m$; dotted: light cone")
ax.legend(frameon=False, fontsize=7.5, loc="lower center")
fig.savefig(FIG / "zitterbewegung_causality.png", dpi=150, bbox_inches="tight")
plt.close(fig)

print("\nAll checks passed.")
