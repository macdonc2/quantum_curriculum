# %% [markdown]
# # Module 08, script 03: Berry phase of a spin-1/2, Pancharatnam phase, Foucault holonomy
#
# One geometric fact, four computations: transport around a closed loop on a sphere
# leaves behind an angle fixed by the solid angle the loop encloses.

# %%
"""Geometric phases computed numerically against the solid-angle formulas.

What it computes
----------------
1. Berry phase of a spin-1/2 from the gauge-invariant discrete product
       gamma = -arg prod_k <n_k | n_{k+1}>                       (README eq. 7.3)
   for the state aligned with a field direction carried round (a) a cone of polar
   angle theta and (b) a tilted, non-circular loop. Both must equal minus half the
   solid angle enclosed (eq. 7.5), modulo 2 pi.
2. The same phase from dynamics. The Schrodinger equation for a neutron spin in a
   field of fixed magnitude whose direction rotates once about the z axis is
   integrated numerically. The total phase minus the dynamical phase must
       * agree with the exact rotating-frame solution at any rotation rate, and
       * tend to the Berry phase as the rotation becomes slow, with an error
         proportional to (rotation rate)/(Larmor frequency) (eq. 7.6).
   The probability of leaving the instantaneous eigenstate must scale as the
   square of that ratio (the adiabatic condition, eq. 4.6).
3. Pancharatnam phase. For three polarisation states A, B, C the phase of
   <A|B><B|C><C|A> must be half the solid angle of the geodesic triangle ABC on the
   Poincare sphere (eq. 7.7), checked for random triangles and for the octant.
4. Foucault pendulum. (a) Parallel transport of a tangent vector round a circle of
   latitude, as a product of small rotations: the vector must return rotated by the enclosed
   solid angle 2 pi (1 - sin(latitude)). (b) The linearised pendulum equations with
   the Coriolis term, propagated exactly for one sidereal day with the numbers of
   Foucault's 1851 Pantheon pendulum (67 m, latitude 48.85 deg): the swing plane must
   turn by -2 pi sin(latitude) relative to the ground, which is the same holonomy.

What to expect
--------------
All assertions pass; the figure figures/berry_phase_holonomy.png has four panels.
"""
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import constants as C
from scipy.integrate import solve_ivp
from scipy.linalg import expm

# Scripts know their own path; in Jupyter the working directory is code/.
FIG = (Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()).parent / "figures"
FIG.mkdir(exist_ok=True)
rng = np.random.default_rng(8)

SX = np.array([[0, 1], [1, 0]], dtype=complex)
SY = np.array([[0, -1j], [1j, 0]])
SZ = np.array([[1, 0], [0, -1]], dtype=complex)


def wrap(angle):
    """Map an angle (rad) into (-pi, pi]."""
    return (angle + np.pi) % (2 * np.pi) - np.pi


def spin_up_along(n):
    """Eigenvector of n.sigma with eigenvalue +1, computed by diagonalisation.

    The phase returned by the eigensolver is arbitrary; nothing below depends on it.
    n : unit vector (3,), dimensionless.
    """
    h = n[0] * SX + n[1] * SY + n[2] * SZ
    _, vec = np.linalg.eigh(h)
    return vec[:, 1]


def unit(theta, phi):
    """Unit vector with polar angle theta and azimuth phi (rad)."""
    return np.array([np.sin(theta) * np.cos(phi), np.sin(theta) * np.sin(phi), np.cos(theta)])


def discrete_berry_phase(directions):
    """Berry phase (rad, wrapped) of the +1 eigenstate carried round a closed list of directions.

    directions : (N, 3) array of unit vectors; the loop closes from the last back to the first.
    Implements eq. (7.3). Each state is given a RANDOM phase to show the gauge invariance.
    """
    states = [spin_up_along(n) * np.exp(2j * np.pi * rng.random()) for n in directions]
    prod = 1.0 + 0j
    for k in range(len(states)):
        prod *= np.vdot(states[k], states[(k + 1) % len(states)])
    return -np.angle(prod)


def solid_angle_loop(directions):
    """Signed solid angle (sr) of a closed loop of unit vectors, as a fan of triangles from the first point.

    Each triangle uses the Van Oosterom-Strackee formula
        tan(Omega/2) = a.(b x c) / (1 + a.b + b.c + c.a).
    Positive when the loop runs counter-clockwise seen from outside the sphere.
    """
    a = directions[0]
    total = 0.0
    for k in range(1, len(directions) - 1):
        b, c = directions[k], directions[k + 1]
        total += 2 * np.arctan2(np.dot(a, np.cross(b, c)), 1 + a @ b + b @ c + c @ a)
    return total


# %% [markdown]
# ## 1. Discrete Berry phase against half the solid angle

# %%
N_LOOP = 2000  # points on each loop
phis = np.linspace(0, 2 * np.pi, N_LOOP, endpoint=False)  # azimuth, rad
thetas = np.linspace(0.05, np.pi - 0.05, 40)  # cone polar angles, rad
gamma_cone = np.array([discrete_berry_phase(np.array([unit(th, p) for p in phis])) for th in thetas])
gamma_exact = -np.pi * (1 - np.cos(thetas))  # minus half the solid angle of the cap, eq. (7.5)
err_cone = np.max(np.abs(wrap(gamma_cone - gamma_exact)))
print(f"Cone loops: max |gamma_numeric - (-Omega/2)| = {err_cone:.2e} rad over {len(thetas)} polar angles")
assert err_cone < 1e-5

# a loop that is not a circle of latitude: tilted and wobbling
s = phis
loop = np.array([unit(0.9 + 0.35 * np.cos(3 * ss), ss + 0.4 * np.sin(2 * ss)) for ss in s])
tilt = expm(np.cross(np.eye(3), np.array([0.7, -0.4, 0.2])))  # a fixed rotation matrix
loop = loop @ tilt.T
g_loop = discrete_berry_phase(loop)
om_loop = solid_angle_loop(loop)
print(f"Wobbling tilted loop: gamma = {wrap(g_loop):+.6f} rad, -Omega/2 = {wrap(-om_loop / 2):+.6f} rad "
      f"(Omega = {om_loop:.6f} sr)")
assert abs(wrap(g_loop + om_loop / 2)) < 1e-5

# %% [markdown]
# ## 2. Berry phase from the Schrodinger equation: a neutron spin in a rotating field
#
# H(t) = (hbar w_L / 2) n(t).sigma with n(t) = (sin th cos(w_r t), sin th sin(w_r t), cos th).
# The neutron's gyromagnetic ratio is negative, so in a field B along n the state with
# energy +hbar w_L/2 is the one with spin along +n; that is the state followed here.

# %%
GAMMA_N = C.physical_constants["neutron gyromag. ratio"][0]  # rad s^-1 T^-1 (magnitude 1.832e8)
B_FIELD = 1.0e-4  # field magnitude, T (1 gauss)
W_L = GAMMA_N * B_FIELD  # Larmor angular frequency, rad/s
print(f"Neutron in {B_FIELD * 1e4:.1f} G: Larmor frequency = {W_L / 2 / np.pi:.1f} Hz")
THETA0 = np.deg2rad(60.0)  # polar angle of the field, rad
GAMMA_BERRY = -np.pi * (1 - np.cos(THETA0))  # eq. (7.5) for the + state, rad


def one_turn(ratio, theta=THETA0, w_l=W_L):
    """Carry the field once round the cone at w_r = ratio * w_l.

    Returns (geometric phase from numerical integration, the same from the exact
    rotating-frame solution, probability of leaving the initial eigenstate).
    Geometric phase = arg<psi(0)|psi(T)> + w_l T / 2 (dynamical phase removed).
    """
    w_r = ratio * w_l  # rotation rate of the field direction, rad/s
    period = 2 * np.pi / w_r  # s

    def rhs(t, psi):
        n = unit(theta, w_r * t)
        h = 0.5 * w_l * (n[0] * SX + n[1] * SY + n[2] * SZ)  # H/hbar, rad/s
        return -1j * (h @ psi)

    psi0 = spin_up_along(unit(theta, 0.0))
    sol = solve_ivp(rhs, (0, period), psi0, method="DOP853", rtol=1e-11, atol=1e-13)
    overlap = np.vdot(psi0, sol.y[:, -1])
    dyn = -0.5 * w_l * period  # dynamical phase, rad
    geo_num = wrap(np.angle(overlap) - dyn)
    # exact: psi(T) = -exp(-i Htilde T/hbar) psi(0), Htilde/hbar = (w_l n0.sigma - w_r sigma_z)/2
    w_eff = np.sqrt(w_l**2 + w_r**2 - 2 * w_l * w_r * np.cos(theta))  # effective precession rate, rad/s
    cos_a = (w_l - w_r * np.cos(theta)) / w_eff  # cosine of the angle between effective and true field
    exact = -(np.cos(0.5 * w_eff * period) - 1j * cos_a * np.sin(0.5 * w_eff * period))
    geo_exact = wrap(np.angle(exact) - dyn)
    return geo_num, geo_exact, 1 - abs(overlap) ** 2


ratios = np.array([0.2, 0.1, 0.05, 0.02, 0.01, 0.005])  # w_r / w_L
res = np.array([one_turn(r) for r in ratios])
print("  w_r/w_L   geometric (num)   geometric (exact)   Berry      error      P(leave)")
for r, (gn, ge, pl) in zip(ratios, res):
    print(f"  {r:6.3f}    {gn:+.6f}        {ge:+.6f}          {GAMMA_BERRY:+.6f}  {wrap(gn - GAMMA_BERRY):+.2e}  {pl:.2e}")
assert np.max(np.abs(wrap(res[:, 0] - res[:, 1]))) < 1e-6, "numerical integration disagrees with exact solution"
berry_err = wrap(res[:, 0] - GAMMA_BERRY)
# leading non-adiabatic correction of the phase: -(pi/2) sin^2(theta) w_r/w_L, eq. (7.6)
pred = -0.5 * np.pi * np.sin(THETA0) ** 2 * ratios
print(f"Error/prediction at the three slowest rates: {berry_err[-3:] / pred[-3:]}")
assert np.allclose(berry_err[-3:] / pred[-3:], 1.0, atol=0.03)
assert abs(berry_err[-1]) < 0.01  # slow rotation recovers the Berry phase
# the probability of leaving the eigenstate is (w_r sin(theta)/w_eff)^2 sin^2(w_eff T/2);
# since w_eff >= w_L - w_r it is bounded by (w_r sin(theta)/(w_L - w_r))^2, second order in w_r/w_L
assert np.all(res[:, 2] <= (ratios * np.sin(THETA0) / (1 - ratios)) ** 2 * (1 + 1e-6))
slope_leave = np.polyfit(np.log(ratios[2:]), np.log(res[2:, 2]), 1)[0]
print(f"P(leave) scales as (w_r/w_L)^{slope_leave:.3f} (expected 2)")
assert abs(slope_leave - 2) < 0.05

# %% [markdown]
# ## 3. Pancharatnam phase on the Poincare sphere
#
# A polarisation state is a two-component Jones vector, the same object as a spin-1/2
# state; its Stokes vector is the Bloch vector. For three states the phase of
# <A|B><B|C><C|A> is half the solid angle of the geodesic triangle (eq. 7.7).

# %%
N_TRI = 300  # number of random triangles
om_tri, ph_tri = [], []
for _ in range(N_TRI):
    a, b, c = (v / np.linalg.norm(v) for v in rng.normal(size=(3, 3)))
    ka, kb, kc = spin_up_along(a), spin_up_along(b), spin_up_along(c)
    ph_tri.append(np.angle(np.vdot(ka, kb) * np.vdot(kb, kc) * np.vdot(kc, ka)))
    om_tri.append(solid_angle_loop(np.array([a, b, c])))
om_tri, ph_tri = np.array(om_tri), np.array(ph_tri)
err_tri = np.max(np.abs(wrap(ph_tri - om_tri / 2)))
print(f"Pancharatnam: max |arg<A|B><B|C><C|A> - Omega/2| over {N_TRI} random triangles = {err_tri:.2e} rad")
assert err_tri < 1e-10

# the octant: horizontal linear -> 45 degree linear -> right circular -> back.
# Stokes vectors along x, y, z; solid angle 4 pi / 8, so the phase is pi/4.
k_h, k_d, k_r = spin_up_along(np.array([1.0, 0, 0])), spin_up_along(np.array([0, 1.0, 0])), spin_up_along(np.array([0, 0, 1.0]))
ph_oct = np.angle(np.vdot(k_h, k_d) * np.vdot(k_d, k_r) * np.vdot(k_r, k_h))
print(f"Octant H -> D -> R: phase = {ph_oct:.6f} rad, pi/4 = {np.pi / 4:.6f} rad")
assert abs(ph_oct - np.pi / 4) < 1e-12

# %% [markdown]
# ## 4. The Foucault pendulum as a holonomy

# %%
OMEGA_E = 2 * np.pi / 86164.0905  # Earth's rotation rate, rad/s (sidereal day in s)
L_PEND = 67.0  # length of Foucault's Pantheon pendulum, m
LAT_PARIS = np.deg2rad(48.85)  # latitude of the Pantheon, rad
W_PEND = np.sqrt(C.g / L_PEND)  # pendulum angular frequency, rad/s
print(f"Pantheon pendulum: period = {2 * np.pi / W_PEND:.2f} s; precession rate = "
      f"{np.rad2deg(OMEGA_E * np.sin(LAT_PARIS)) * 3600:.2f} deg/h; full turn in "
      f"{2 * np.pi / (OMEGA_E * np.sin(LAT_PARIS)) / 3600:.2f} h")


def parallel_transport_angle(lat, n_step=20000):
    """Rotation (rad) of a tangent vector carried eastward once round the circle of latitude `lat`.

    The circle is replaced by a polygon of short great-circle arcs, and the vector is carried
    along each arc by the minimal rotation that takes one position vector into the next
    (exact parallel transport on a geodesic; the classical analogue of the overlap product (7.3)).
    The angle is measured in the local (east, north) basis, positive counter-clockwise seen
    from above; the exact answer is -2 pi sin(lat).
    """
    lons = np.linspace(0, 2 * np.pi, n_step + 1)

    def frame(lon):
        r = np.array([np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)])
        east = np.array([-np.sin(lon), np.cos(lon), 0.0])
        north = np.cross(r, east)
        return r, east, north

    r_old, east, _ = frame(0.0)
    v = east.copy()
    winding = 0.0  # accumulated angle of v in the local basis, rad
    ang_prev = 0.0
    for lon in lons[1:]:
        r, e, n = frame(lon)
        # minimal rotation taking r_old to r, applied to a vector tangent at r_old
        v = v - np.dot(v, r) / (1 + np.dot(r_old, r)) * (r_old + r)
        r_old = r
        ang = np.arctan2(np.dot(v, n), np.dot(v, e))
        winding += wrap(ang - ang_prev)
        ang_prev = ang
    return winding


def pendulum_plane_rotation(lat, w0=W_PEND, duration=2 * np.pi / OMEGA_E):
    """Rotation (rad) of the swing plane after `duration`, from the linearised equations of motion

        x'' = -w0^2 x + 2 Wz y',   y'' = -w0^2 y - 2 Wz x',   Wz = Omega_E sin(lat),

    (x east, y north), propagated exactly with a matrix exponential. Started from rest at
    x = 1, y = 0. The orientation of the long axis of the orbit is found from the second
    moments of the trajectory over the final swing; the unknown multiple of pi is fixed by
    doubling the angle before unwrapping in `duration`.
    """
    wz = OMEGA_E * np.sin(lat)
    a = np.array([[0, 0, 1, 0], [0, 0, 0, 1], [-w0**2, 0, 0, 2 * wz], [0, -w0**2, -2 * wz, 0]])
    n_chunk = 400  # track the plane in chunks short enough that it turns by much less than pi/2
    u_chunk = expm(a * duration / n_chunk)
    ts = np.linspace(0, 2 * np.pi / w0, 64, endpoint=False)  # one swing, s
    u_swing = [expm(a * t) for t in ts]

    def long_axis(state):
        """Orientation (rad, modulo pi) of the long axis of the orbit over the swing that follows `state`."""
        traj = np.array([u @ state for u in u_swing])[:, :2]
        sxx, syy, sxy = np.mean(traj[:, 0] ** 2), np.mean(traj[:, 1] ** 2), np.mean(traj[:, 0] * traj[:, 1])
        return 0.5 * np.arctan2(2 * sxy, sxx - syy)

    y = np.array([1.0, 0.0, 0.0, 0.0])  # released at rest relative to the ground: x = 1, y = 0
    total, prev = 0.0, long_axis(y)
    for _ in range(n_chunk):
        y = u_chunk @ y
        ang = long_axis(y)
        total += 0.5 * wrap(2 * (ang - prev))
        prev = ang
    return total


lat_pt = parallel_transport_angle(LAT_PARIS)
lat_dyn = pendulum_plane_rotation(LAT_PARIS)
expected = -2 * np.pi * np.sin(LAT_PARIS)
solid = 2 * np.pi * (1 - np.sin(LAT_PARIS))  # solid angle of the polar cap north of Paris, sr
print(f"Paris, one sidereal day: parallel transport {np.rad2deg(lat_pt):.3f} deg, pendulum dynamics "
      f"{np.rad2deg(lat_dyn):.3f} deg, -360 sin(lat) = {np.rad2deg(expected):.3f} deg")
print(f"Holonomy = 2 pi + rotation = {np.rad2deg(2 * np.pi + lat_dyn):.3f} deg; enclosed solid angle = {np.rad2deg(solid):.3f} deg")
assert abs(lat_pt - expected) < 1e-4
assert abs(lat_dyn - expected) < 1e-5  # the swing plane turns at exactly -Omega_E sin(lat)
assert abs(wrap(lat_dyn - solid)) < 1e-5  # equal to the enclosed solid angle modulo 2 pi

lats = np.deg2rad(np.linspace(5, 85, 9))  # latitudes for the figure, rad
rot_pt = np.array([parallel_transport_angle(la, n_step=4000) for la in lats])
rot_dyn = np.array([pendulum_plane_rotation(la) for la in lats])
assert np.max(np.abs(rot_pt + 2 * np.pi * np.sin(lats))) < 1e-5
assert np.max(np.abs(rot_dyn + 2 * np.pi * np.sin(lats))) < 1e-5

# %% [markdown]
# ## Figure

# %%
fig, ax = plt.subplots(2, 2, figsize=(11, 8))

a = ax[0, 0]
tt = np.linspace(0, np.pi, 200)
a.plot(np.rad2deg(tt), -np.pi * (1 - np.cos(tt)), color="0.3", label=r"$-\Omega_C/2=-\pi(1-\cos\theta)$")
a.plot(np.rad2deg(thetas), np.unwrap(gamma_cone), "o", ms=3, color="C3", label="discrete product (7.3)")
a.set_xlabel(r"polar angle of the cone $\theta$ (deg)")
a.set_ylabel(r"Berry phase $\gamma_+$ (rad)")
a.set_title("(a) Spin-1/2 carried round a cone")
a.legend()

a = ax[0, 1]
a.loglog(ratios, np.abs(berry_err), "o-", color="C0", label="|geometric phase - Berry phase|")
a.loglog(ratios, np.abs(pred), "k--", lw=0.8, label=r"$(\pi/2)\sin^2\theta\;\omega_r/\omega_L$")
a.loglog(ratios, res[:, 2], "s-", color="C1", label="probability of leaving the eigenstate")
a.loglog(ratios, (ratios * np.sin(THETA0)) ** 2, "k:", lw=0.8, label=r"$(\omega_r\sin\theta/\omega_L)^2$")
a.set_xlabel(r"rotation rate / Larmor frequency, $\omega_r/\omega_L$")
a.set_ylabel("rad or probability")
a.set_title(r"(b) Approach to the adiabatic limit, $\theta=60^\circ$")
a.legend(fontsize=7)

a = ax[1, 0]
a.plot(om_tri / 2, ph_tri, ".", ms=3, color="C2")
a.plot([-np.pi, np.pi], [-np.pi, np.pi], color="0.5", lw=0.6)
a.set_xlabel(r"half the solid angle of triangle ABC, $\Omega_{ABC}/2$ (rad)")
a.set_ylabel(r"$\arg\langle A|B\rangle\langle B|C\rangle\langle C|A\rangle$ (rad)")
a.set_title("(c) Pancharatnam phase, 300 random triangles")

a = ax[1, 1]
ll = np.linspace(0, 90, 200)
a.plot(ll, -360 * np.sin(np.deg2rad(ll)), color="0.3", label=r"$-360^\circ\sin\lambda$")
a.plot(np.rad2deg(lats), np.rad2deg(rot_dyn), "o", color="C3", label="pendulum dynamics, one sidereal day")
a.plot(np.rad2deg(lats), np.rad2deg(rot_pt), "x", color="C0", label="parallel transport of a tangent vector")
a.axvline(48.85, color="0.7", lw=0.6)
a.set_xlabel(r"latitude $\lambda$ (deg)")
a.set_ylabel("rotation of swing plane (deg)")
a.set_title("(d) Foucault pendulum")
a.legend(fontsize=8)

fig.tight_layout()
fig.savefig(FIG / "berry_phase_holonomy.png", dpi=150, bbox_inches="tight")
print("Saved", FIG / "berry_phase_holonomy.png")
