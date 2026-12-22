# %% [markdown]
# # Module 26, script 01: Berry curvature and Chern numbers on a discretised Brillouin zone
#
# The Fukui-Hatsugai-Suzuki (FHS) method turns the Chern number into a sum of
# plaquette phases that is an exact integer on any grid fine enough to resolve the gap.

# %%
"""Chern numbers of two-band models, computed by the FHS lattice method.

What it computes
----------------
1. The monopole. For H = d . sigma with d on a sphere around d = 0, the lower band
   carries Chern number +1 and the upper band -1 (README eq. 1.4, and Module 08
   eq. 7.5: flux -4 pi m through the sphere for spin projection m).
2. Qi-Wu-Zhang (QWZ) model, README eq. (4.1). The lower-band Chern number as a
   function of the mass m, compared with the analytic result (4.2):
       C = +1 for -2 < m < 0,  C = -1 for 0 < m < 2,  C = 0 for |m| > 2.
   The FHS sum (eq. 1.7) is an integer to machine precision even on a coarse grid,
   while a naive Riemann sum of the curvature (1.4) is not.
3. Haldane model, README eq. (4.3). The Chern number over the (phi, M/t2) plane,
   compared with the analytic boundaries M = +/- 3 sqrt(3) t2 sin(phi) and the sign
   C = -sgn(sin phi) inside them (eq. 4.4). The reciprocal basis must be right-handed,
   or the FHS sum returns -C.
4. Bulk-boundary correspondence. The QWZ model on a ribbon (periodic in x, open in
   y). At an energy in the bulk gap, the number of right-moving minus left-moving
   states on the bottom edge must equal minus the lower-band Chern number, and the
   top edge must carry the opposite (section 4.1).

Units: all energies in units of the nearest-neighbour hopping (dimensionless);
wavenumbers in units of 1/a with a the lattice constant.

What to expect
--------------
All assertions pass; figures/chern_numbers.png has four panels.
"""
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)

SX = np.array([[0, 1], [1, 0]], dtype=complex)
SY = np.array([[0, -1j], [1j, 0]])
SZ = np.array([[1, 0], [0, -1]], dtype=complex)
I2 = np.eye(2, dtype=complex)


def fhs_chern(hfun, n1, n2, band, period1=2 * np.pi, period2=2 * np.pi):
    """Chern number of one band by the FHS method (README eq. 1.7).

    hfun(k1, k2) returns the Bloch Hamiltonian, periodic in k1 and k2 with the
    given periods. Each plaquette contributes -arg of the product of the four link
    overlaps (the Berry phase of Module 08 eq. 7.3 around the plaquette, traversed
    counter-clockwise in the (k1, k2) plane). Returns (C, plaquette curvature array).
    """
    k1s = np.arange(n1) * period1 / n1
    k2s = np.arange(n2) * period2 / n2
    dim = hfun(0.0, 0.0).shape[0]
    u = np.empty((n1, n2, dim), dtype=complex)
    for i, k1 in enumerate(k1s):
        for j, k2 in enumerate(k2s):
            u[i, j] = np.linalg.eigh(hfun(k1, k2))[1][:, band]
    link1 = np.einsum("ijk,ijk->ij", u.conj(), np.roll(u, -1, axis=0))  # <u(k)|u(k+d1)>
    link2 = np.einsum("ijk,ijk->ij", u.conj(), np.roll(u, -1, axis=1))  # <u(k)|u(k+d2)>
    loop = link1 * np.roll(link2, -1, axis=0) * np.roll(link1, -1, axis=1).conj() * link2.conj()
    F = -np.angle(loop)  # Berry flux through each plaquette, in (-pi, pi]
    return F.sum() / (2 * np.pi), F


# %% [markdown]
# ## 1. The monopole: Chern number of a two-level system on a sphere around its degeneracy

# %%
def h_sphere(theta, phi):
    """H = d . sigma with d the unit vector (theta, phi); theta in [0, pi], phi in [0, 2pi)."""
    d = np.array([np.sin(theta) * np.cos(phi), np.sin(theta) * np.sin(phi), np.cos(theta)])
    return d[0] * SX + d[1] * SY + d[2] * SZ


def sphere_chern(band, nth=40, nph=40):
    """FHS on a (theta, phi) grid. theta runs pole to pole; the eigenvectors at the
    poles are fixed once so that the degenerate links at the poles contribute zero."""
    ths = np.linspace(0, np.pi, nth + 1)
    phs = np.arange(nph) * 2 * np.pi / nph
    u = np.empty((nth + 1, nph, 2), dtype=complex)
    for i, th in enumerate(ths):
        for j, ph in enumerate(phs):
            u[i, j] = np.linalg.eigh(h_sphere(th, ph))[1][:, band]
    u[0, :] = u[0, 0]
    u[-1, :] = u[-1, 0]
    total = 0.0
    for i in range(nth):
        for j in range(nph):
            a, b = u[i, j], u[i + 1, j]
            c, d = u[i + 1, (j + 1) % nph], u[i, (j + 1) % nph]
            # e_theta x e_phi = e_r, so a -> b -> c -> d (theta first, then phi)
            # circulates counter-clockwise seen from outside the sphere.
            total += -np.angle(np.vdot(a, b) * np.vdot(b, c) * np.vdot(c, d) * np.vdot(d, a))
    return total / (2 * np.pi)


C_lower_sphere = sphere_chern(0)
C_upper_sphere = sphere_chern(1)
print(f"Monopole: lower band C = {C_lower_sphere:+.10f} (expect +1), upper band C = {C_upper_sphere:+.10f} (expect -1)")
assert abs(C_lower_sphere - 1) < 1e-9 and abs(C_upper_sphere + 1) < 1e-9

# %% [markdown]
# ## 2. Qi-Wu-Zhang model

# %%
def h_qwz(kx, ky, m):
    """README eq. (4.1): d = (sin kx, sin ky, m + cos kx + cos ky)."""
    return np.sin(kx) * SX + np.sin(ky) * SY + (m + np.cos(kx) + np.cos(ky)) * SZ


def c_qwz_analytic(m):
    """README eq. (4.2)."""
    if -2 < m < 0:
        return 1
    if 0 < m < 2:
        return -1
    return 0


ms = np.linspace(-3, 3, 61)
ms = ms[np.min(np.abs(ms[:, None] - np.array([-2, 0, 2])[None, :]), axis=1) > 0.05]  # avoid gap closings
C_qwz = np.array([fhs_chern(lambda a, b: h_qwz(a, b, m), 24, 24, 0)[0] for m in ms])
C_qwz_exact = np.array([c_qwz_analytic(m) for m in ms])
print(f"QWZ: max |C_FHS - C_analytic| over {len(ms)} masses = {np.max(np.abs(C_qwz - C_qwz_exact)):.2e}")
assert np.max(np.abs(C_qwz - C_qwz_exact)) < 1e-9


def curvature_lower_analytic(kx, ky, m):
    """Lower-band Berry curvature, README eq. (1.4): +(1/2) dhat . (d_kx dhat x d_ky dhat)
    = (1/2) d . (d_kx d x d_ky d) / |d|^3."""
    d = np.array([np.sin(kx), np.sin(ky), m + np.cos(kx) + np.cos(ky)])
    dx = np.array([np.cos(kx), 0.0 * kx, -np.sin(kx)])
    dy = np.array([0.0 * ky, np.cos(ky), -np.sin(ky)])
    return 0.5 * np.einsum("i...,i...", d, np.cross(dx, dy, axis=0)) / np.linalg.norm(d, axis=0) ** 3


# FHS versus a naive Riemann sum of the analytic curvature on the same coarse grid
m_demo = 1.0
for n in (6, 12, 48):
    C_fhs = fhs_chern(lambda a, b: h_qwz(a, b, m_demo), n, n, 0)[0]
    k = np.arange(n) * 2 * np.pi / n
    KX, KY = np.meshgrid(k, k, indexing="ij")
    C_naive = curvature_lower_analytic(KX, KY, m_demo).sum() * (2 * np.pi / n) ** 2 / (2 * np.pi)
    print(f"  grid {n:3d}x{n:<3d}: FHS C = {C_fhs:+.12f}   naive Riemann sum = {C_naive:+.6f}")
    assert abs(C_fhs + 1) < 1e-9
assert abs(C_naive + 1) < 1e-2  # the naive sum converges only as the grid is refined

# %% [markdown]
# ## 3. Haldane model phase diagram

# %%
T1, T2 = 1.0, 0.15  # nearest- and next-nearest-neighbour hoppings (units of t1)
DELTA = np.array([[0.0, 1.0], [np.sqrt(3) / 2, -0.5], [-np.sqrt(3) / 2, -0.5]])  # A->B bond vectors (units of a)
BNN = np.array([DELTA[1] - DELTA[2], DELTA[2] - DELTA[0], DELTA[0] - DELTA[1]])  # second-neighbour vectors
A1, A2 = DELTA[0] - DELTA[2], DELTA[0] - DELTA[1]  # Bravais lattice vectors, right-handed (A1 x A2 > 0)
assert A1[0] * A2[1] - A1[1] * A2[0] > 0  # so (k1, k2) has the orientation of (kx, ky) and FHS gives the Cartesian C
GREC = 2 * np.pi * np.linalg.inv(np.array([A1, A2])).T  # rows: reciprocal vectors G1, G2


def h_haldane(k1, k2, M, phi):
    """README eq. (4.3). (k1, k2) are coordinates along G1, G2, each periodic in 2 pi."""
    k = (k1 * GREC[0] + k2 * GREC[1]) / (2 * np.pi)
    dx = T1 * np.sum(np.cos(DELTA @ k))
    dy = T1 * np.sum(np.sin(DELTA @ k))
    dz = M - 2 * T2 * np.sin(phi) * np.sum(np.sin(BNN @ k))
    h0 = 2 * T2 * np.cos(phi) * np.sum(np.cos(BNN @ k))
    return h0 * I2 + dx * SX + dy * SY + dz * SZ


phis = np.linspace(-np.pi, np.pi, 41)
Ms = np.linspace(-1.0, 1.0, 41)
Cmap = np.zeros((len(Ms), len(phis)))
mismatch = 0
checked = 0
for i, M in enumerate(Ms):
    for j, ph in enumerate(phis):
        Cmap[i, j] = fhs_chern(lambda a, b: h_haldane(a, b, M, ph), 18, 18, 0)[0]
        Mc = 3 * np.sqrt(3) * T2 * np.sin(ph)  # analytic phase boundary, eq. (4.4)
        if abs(abs(M) - abs(Mc)) > 0.08:  # skip points too close to a gap closing for an 18x18 grid
            C_exact = -np.sign(np.sin(ph)) if abs(M) < abs(Mc) else 0
            checked += 1
            mismatch += abs(round(Cmap[i, j]) - C_exact) > 0.5
print(f"Haldane: {checked} points checked against C = -sgn(sin phi) for |M| < 3 sqrt(3) t2 |sin phi|; mismatches = {mismatch}")
assert mismatch == 0

# independent check of the sign in plain Cartesian (kx, ky): the rectangle spanned by
# G1 + G2 = (0, 4 pi/3) and G1 - G2 = (4 pi/sqrt(3), 0) holds two Brillouin zones
G_y, G_x = GREC[0] + GREC[1], GREC[0] - GREC[1]
assert abs(G_y[0]) < 1e-12 and abs(G_x[1]) < 1e-12 and G_x[0] > 0 and G_y[1] > 0


def h_haldane_cart(kx, ky, M, phi):
    k = np.array([kx, ky])
    dz = M - 2 * T2 * np.sin(phi) * np.sum(np.sin(BNN @ k))
    return T1 * np.sum(np.cos(DELTA @ k)) * SX + T1 * np.sum(np.sin(DELTA @ k)) * SY + dz * SZ


C_cart = fhs_chern(lambda kx, ky: h_haldane_cart(kx, ky, 0.0, np.pi / 2), 48, 32, 0,
                   period1=G_x[0], period2=G_y[1])[0] / 2
print(f"Haldane at M = 0, phi = pi/2 on a Cartesian grid: C_- = {C_cart:+.6f} (expect -1)")
assert abs(C_cart + 1) < 1e-9
# the indirect gap closes for |t2 cos(phi)| > t1/3 (Haldane's condition); T2 = 0.15 respects it
assert T2 < T1 / 3

# %% [markdown]
# ## 4. Bulk-boundary correspondence on a QWZ ribbon

# %%
NY = 60  # ribbon width in lattice sites
TY = 0.5 * (SZ - 1j * SY)  # hopping matrix from site y+1 to site y: T e^{i ky} + h.c. = cos ky sz + sin ky sy


def h_ribbon(kx, m):
    H = np.zeros((2 * NY, 2 * NY), dtype=complex)
    onsite = np.sin(kx) * SX + (m + np.cos(kx)) * SZ
    for y in range(NY):
        H[2 * y:2 * y + 2, 2 * y:2 * y + 2] = onsite
    for y in range(NY - 1):
        H[2 * y:2 * y + 2, 2 * y + 2:2 * y + 4] = TY
        H[2 * y + 2:2 * y + 4, 2 * y:2 * y + 2] = TY.conj().T
    return H


m_rib = 1.0  # lower-band Chern number -1
kxs = np.linspace(-np.pi, np.pi, 401)
bands, ybar = [], []
for kx in kxs:
    w, v = np.linalg.eigh(h_ribbon(kx, m_rib))
    prob = np.abs(v) ** 2
    bands.append(w)
    ybar.append((prob[0::2] + prob[1::2]).T @ np.arange(NY))  # mean y of each state (sites)
bands, ybar = np.array(bands), np.array(ybar)


def edge_chirality(m, E_cut=0.05, nk=2000):
    """Net (right-movers minus left-movers) crossing energy E_cut on each edge."""
    ks = np.linspace(-np.pi, np.pi, nk, endpoint=False)
    dk = ks[1] - ks[0]
    E = []
    Y = []
    for kx in ks:
        w, v = np.linalg.eigh(h_ribbon(kx, m))
        E.append(w)
        prob = np.abs(v) ** 2
        Y.append((prob[0::2] + prob[1::2]).T @ np.arange(NY))  # mean y of each state
    E, Y = np.array(E), np.array(Y)
    bottom = top = 0
    for i in range(nk):
        ip = (i + 1) % nk
        for n in range(2 * NY):
            if (E[i, n] - E_cut) * (E[ip, n] - E_cut) < 0:  # band n crosses E_cut between ks[i] and ks[i+1]
                v_sign = np.sign(E[ip, n] - E[i, n])
                if Y[i, n] < NY / 4:
                    bottom += v_sign
                elif Y[i, n] > 3 * NY / 4:
                    top += v_sign
    return int(bottom), int(top)


for m in (1.0, -1.0, 3.0):
    b, t = edge_chirality(m)
    C = c_qwz_analytic(m)
    print(f"QWZ ribbon m = {m:+.1f}: C_lower = {C:+d}; net chirality bottom edge = {b:+d}, top edge = {t:+d}")
    assert b == -C and t == C

# %% [markdown]
# ## Figure

# %%
fig, ax = plt.subplots(2, 2, figsize=(11, 9))

ax[0, 0].plot(ms, C_qwz, "o", ms=4, label="FHS, 24x24 grid")
mm = np.linspace(-3, 3, 601)
ax[0, 0].plot(mm, [c_qwz_analytic(x) for x in mm], "k-", lw=1, label="eq. (4.2)")
ax[0, 0].set(xlabel="mass $m$", ylabel="lower-band Chern number $C$", title="QWZ model")
ax[0, 0].legend()

nplot = 60
_, F = fhs_chern(lambda a, b: h_qwz(a, b, m_demo), nplot, nplot, 0)
Om = F / (2 * np.pi / nplot) ** 2
vmax = np.abs(Om).max()
im = ax[0, 1].imshow(Om.T, origin="lower", extent=[0, 2 * np.pi, 0, 2 * np.pi], cmap="RdBu_r", vmin=-vmax, vmax=vmax)
fig.colorbar(im, ax=ax[0, 1], label=r"$\Omega(\mathbf{k})$ (units of $a^2$)")
ax[0, 1].set(xlabel=r"$k_x a$", ylabel=r"$k_y a$", title=f"QWZ lower-band Berry curvature, m = {m_demo}")

im = ax[1, 0].pcolormesh(phis, Ms / T2, Cmap, cmap="RdBu_r", vmin=-1.5, vmax=1.5, shading="nearest")
pp = np.linspace(-np.pi, np.pi, 400)
ax[1, 0].plot(pp, 3 * np.sqrt(3) * np.sin(pp), "k--", lw=1)
ax[1, 0].plot(pp, -3 * np.sqrt(3) * np.sin(pp), "k--", lw=1)
fig.colorbar(im, ax=ax[1, 0], label="$C$")
ax[1, 0].set(xlabel=r"flux phase $\phi$", ylabel=r"$M/t_2$", title=r"Haldane model ($t_2 = 0.15\,t_1$)")

ax[1, 1].plot(kxs, bands, "-", color="0.75", lw=0.4)
for edge, col, lab in ((ybar < 5, "tab:blue", "bottom edge"), (ybar > NY - 6, "tab:red", "top edge")):
    sel = edge & (np.abs(bands) < 1.0)
    ax[1, 1].plot(np.broadcast_to(kxs[:, None], bands.shape)[sel], bands[sel], ".", ms=2, color=col, label=lab)
ax[1, 1].legend(loc="upper right")
ax[1, 1].set(xlabel=r"$k_x a$", ylabel="energy (units of hopping)", ylim=(-3.5, 3.5),
             title=f"QWZ ribbon, {NY} sites wide, m = {m_rib}: chiral edge states")
fig.tight_layout()
fig.savefig(FIG / "chern_numbers.png", dpi=150, bbox_inches="tight")
print("saved figures/chern_numbers.png")
