# Module 28: Quantum fields in curved spacetime, black holes and holography

## Overview

In flat spacetime every inertial observer agrees on what "positive frequency" means, so quantum field theory has a preferred vacuum. On a curved or time-dependent background that agreement fails: different observers expand the field in different modes, related by a Bogoliubov transformation, and one observer's vacuum is another's thermal bath or squeezed state of pairs. From this come the Unruh effect, particle creation by an expanding universe, the quantum origin of the fluctuations seen in the cosmic microwave background, and Hawking's result that black holes radiate at $T_H=\hbar c^3/8\pi GMk_B$. These use only well-tested ingredients, quantum fields and classical general relativity, in a regime where both should hold.

Hawking radiation gives black holes an entropy $S=A/4G\hbar$ and creates the information problem: if a black hole formed from a pure state evaporates into thermal radiation, unitarity fails. The attempt to resolve it has produced much of what is known about quantum gravity: the holographic principle; the AdS/CFT correspondence; the Ryu–Takayanagi formula relating entanglement to area; and the 2019–2020 semiclassical calculation of the Page curve with quantum extremal surfaces, islands and replica wormholes. The module says what these establish and what they leave open, surveys the approaches to quantum gravity, and ends in the laboratory with analogue horizons and proposals to entangle masses through gravity. The scripts check the central formulas numerically.

**Prerequisites.** [Module 19](../19-free-quantum-fields/README.md) (mode expansions), [Module 22](../22-renormalization-eft/README.md) (effective field theory, renormalisation group), [Module 27](../27-entanglement-in-field-theory/README.md) (entanglement entropy in field theory, replica trick, Bisognano–Wichmann theorem, Page curve of random states, scrambling). Squeezed states ([Module 04](../04-harmonic-oscillator/README.md), [Module 15](../15-entanglement-theory/README.md)), stabiliser codes ([Module 16](../16-quantum-computation/README.md)) and level statistics ([Module 25](../25-many-body/README.md)) are used. No general relativity is assumed.

**Units and conventions.** $\hbar=c=k_B=1$ with $G$ explicit, so $G=\ell_P^2=1/M_P^2$; worked examples restore SI units. Signature $(+,-,-,-)$ as in [notation.md](../notation.md). Wald and Carroll use $(-,+,+,+)$: their metrics differ by an overall sign. Entropies in nats.

**Learning objectives.** After this module you will be able to

- find horizons, surface gravities and redshifts in Rindler, Schwarzschild, FRW, de Sitter and anti-de Sitter spacetimes;
- compute Bogoliubov coefficients, particle numbers and pair states for fields on time-dependent backgrounds;
- derive the Unruh and Hawking temperatures by mode analysis, with a detector, and by Euclidean periodicity;
- compute black-hole temperatures, entropies, lifetimes, Page times and the inflationary power spectra for real systems;
- state the information problem precisely and assess what islands and replica wormholes establish;
- state the AdS/CFT dictionary, verify the Ryu–Takayanagi formula in AdS$_3$, and explain bulk reconstruction as error correction;
- explain the SYK model, its Schwarzian limit and JT gravity, and diagnose chaos from level statistics;
- compare approaches to quantum gravity and judge what analogue and table-top experiments can test.

## Bridge from wave physics

| This module | Wave physics you know | Where the map fails |
|---|---|---|
| Bogoliubov transformation | Wave splitting at an interface; a sudden change of wave speed in time produces a forward and a time-reversed wave (temporal reflection; Bacot et al. 2016, water waves) | Classically, no incident wave means no output. Quantum vacuum fluctuations are amplified, so $\lvert\beta\rvert^2$ quanta appear from nothing |
| Exponentially weak creation for slow expansion | WKB above-barrier reflection ([Module 07](../07-approximation-methods/README.md)) | In the Hawking and Unruh cases the exponent becomes a Boltzmann factor |
| Acoustic metric (Section 12) | Sound in a moving medium; critical points where flow speed equals sound speed | Exact at long wavelengths, but the fluid obeys fluid dynamics, not Einstein's equations |
| Exponential redshift $e^{-\kappa u}$ at a horizon | Logarithmic divergence of travel time near a critical layer | The redshift is unbounded: late outgoing waves come from arbitrarily short incoming wavelengths |
| Gravitational redshift $\sqrt{g_{00}}$ | Geoid potential differences; clock levelling ([Module 17](../17-quantum-metrology-sensing/README.md)) | Exact for weak fields; near a horizon $g_{00}\to0$ |
| Holographic radial coordinate | Boundary data of an inverse problem fixing the interior | The boundary theory is complete; the interior geometry itself is reconstructed from boundary entanglement |
| Level statistics, spectral form factor | Normal modes of irregular bodies, level repulsion in chaotic cavities | Same random-matrix mathematics |

Most results of Sections 2–4 are kinematic: they depend only on the background geometry, as a travel time depends only on the velocity model. The hard questions (Sections 7–11) concern dynamics: how geometry itself is quantum.

## 1. A primer on general relativity

### 1.1 Metric, geodesics and the field equations

Spacetime is a four-dimensional manifold with a metric,

$$
ds^2=g_{\mu\nu}(x)\,dx^\mu dx^\nu ,\qquad d\tau=\sqrt{ds^2}\ \ \text{along timelike paths},
\tag{1.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $x^\mu$ | coordinates, $\mu=0,\dots,3$; meaningless until the metric is given | length or dimensionless |
| $g_{\mu\nu}$ | metric, signature $(+,-,-,-)$; $g^{\mu\nu}$ its inverse, $g=\det g_{\mu\nu}<0$ | dimensionless |
| $ds^2$ | interval: $>0$ timelike, $=0$ null, $<0$ spacelike | length$^2$ |
| $\tau$ | proper time read by a clock on the path | length |

Free particles follow paths of extremal proper time, the geodesics

$$
\frac{d^2x^\mu}{d\tau^2}+\Gamma^\mu_{\nu\rho}\frac{dx^\nu}{d\tau}\frac{dx^\rho}{d\tau}=0,\qquad
\Gamma^\mu_{\nu\rho}=\tfrac12 g^{\mu\sigma}\big(\partial_\nu g_{\sigma\rho}+\partial_\rho g_{\sigma\nu}-\partial_\sigma g_{\nu\rho}\big),
\tag{1.2}
$$

- $\Gamma^\mu_{\nu\rho}$: Christoffel symbols (inverse length). Light follows null geodesics: Fermat's principle in a moving inhomogeneous medium.

For weak static fields $g_{00}\simeq1+2\Phi$, with $\Phi$ the Newtonian potential, and (1.2) gives $\ddot{\mathbf x}=-\nabla\Phi$. A static clock ticks at $d\tau/dt=\sqrt{g_{00}}\simeq1+\Phi$, a redshift of $1.09\times10^{-16}$ per metre of height at the Earth's surface. Matter determines the metric through Einstein's equations, which with Landau–Lifshitz curvature conventions in our signature read

$$
G_{\mu\nu}\equiv R_{\mu\nu}-\tfrac12 g_{\mu\nu}R=8\pi G\,T_{\mu\nu}+\Lambda g_{\mu\nu},
\tag{1.3}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $R_{\mu\nu}$, $R$ | Ricci tensor and scalar (second derivatives of $g_{\mu\nu}$) | length$^{-2}$ |
| $T_{\mu\nu}$ | energy–momentum tensor; $T_{00}$ is energy density | mass dimension 4 |
| $\Lambda$ | cosmological constant; $\Lambda>0$ is vacuum energy density $\Lambda/8\pi G$ | length$^{-2}$ |

We need only solutions of (1.3). It must fail near the Planck scale:

$$
\ell_P=\sqrt{\hbar G/c^3}=1.616\times10^{-35}\ \text{m},\quad t_P=5.391\times10^{-44}\ \text{s},\quad M_P=\sqrt{\hbar c/G}=2.176\times10^{-8}\ \text{kg}=1.221\times10^{19}\ \text{GeV},
\tag{1.4}
$$

with reduced Planck mass $\bar M_P=M_P/\sqrt{8\pi}=2.435\times10^{18}$ GeV.

### 1.2 Rindler space: a horizon without gravity

A particle with constant proper acceleration $a$ in Minkowski space, $ds^2=dt^2-dx^2-d\mathbf x_\perp^2$, follows $x^2-t^2=a^{-2}$. Coordinates adapted to such observers cover the wedge $x>\lvert t\rvert$:

$$
t=\xi\sinh\eta,\quad x=\xi\cosh\eta,\qquad ds^2=\xi^2d\eta^2-d\xi^2-d\mathbf x_\perp^2 ,
\tag{1.5}
$$

- $\eta$: Rindler time (dimensionless; boosts shift it); $\xi$: proper distance from the vertex (length). The observer at $\xi=1/a$ has proper time $\eta/a$.

The metric is static, and the null lines $x=\pm t$ are horizons: signals sent across $x=t$ never reach the accelerated observers. Nothing is singular there; the horizon belongs to a family of observers, not to the spacetime.

### 1.3 Schwarzschild black holes

The spherically symmetric vacuum solution of (1.3) with $\Lambda=0$ is

$$
ds^2=f(r)\,dt^2-\frac{dr^2}{f(r)}-r^2d\Omega^2,\qquad f(r)=1-\frac{r_s}{r},\qquad r_s=2GM,
\tag{1.6}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $M$ | mass measured from far away | mass |
| $r_s$ | Schwarzschild radius; 2.954 km for one solar mass | length |
| $r$ | areal radius (sphere area $4\pi r^2$) | length |
| $d\Omega^2$ | unit-sphere metric $d\theta^2+\sin^2\theta\,d\phi^2$ | dimensionless |

At $r=r_s$ the coordinate $t$ fails but curvature is finite; only $r=0$ is singular. With proper radial distance $\rho\simeq2\sqrt{r_s(r-r_s)}$ from the horizon, $f\simeq\rho^2/4r_s^2$ and

$$
ds^2\simeq\kappa^2\rho^2dt^2-d\rho^2-r_s^2d\Omega^2,\qquad \kappa=\frac{f'(r_s)}{2}=\frac{1}{4GM},
\tag{1.7}
$$

- $\kappa$: surface gravity (inverse length), the acceleration of a static observer at the horizon multiplied by the redshift factor $\sqrt f$.

This is Rindler space (1.5) with $\eta=\kappa t$ and $\xi=\rho$: near its horizon every non-rotating black hole looks like Rindler space, which is why the Unruh and Hawking temperatures share the formula $T=\kappa/2\pi$.

Radial light rays have $t\pm r_*$ constant, with tortoise coordinate $r_*=r+r_s\ln\lvert r/r_s-1\rvert\to-\infty$ at the horizon. Define $u=t-r_*$ (constant on outgoing rays) and $v=t+r_*$ (ingoing). Kruskal coordinates

$$
U=-\frac{1}{\kappa}e^{-\kappa u},\qquad V=\frac{1}{\kappa}e^{\kappa v},\qquad ds^2=\frac{r_s}{r}\,e^{-r/r_s}\,dU\,dV-r^2d\Omega^2,
\tag{1.8}
$$

- $U$, $V$: null coordinates (length) regular at the horizon; future horizon $U=0$, exterior $U<0<V$.

remove the coordinate singularity. An infalling observer crosses $U=0$ at finite proper time, while $u\to\infty$ there: the exponential relation between the affine coordinate $U$ and the asymptotic time $u$ is the origin of Hawking radiation. A black hole formed by collapse contains only the exterior, the star and the region $U>0$. The full extension to all $U,V$ is the eternal two-sided black hole, whose two exteriors are joined by a non-traversable Einstein–Rosen bridge (Section 9.4).

### 1.4 FRW, de Sitter and anti-de Sitter

A homogeneous, isotropic, spatially flat universe has the FRW metric

$$
ds^2=dt^2-a(t)^2d\mathbf x^2=a(\eta)^2\big(d\eta^2-d\mathbf x^2\big),\qquad d\eta=dt/a,\qquad H=\dot a/a,
\tag{1.9}
$$

- $a$: scale factor; $\mathbf x$: comoving coordinates; $\eta$: conformal time; $H$: Hubble rate (today $67.4$ km s$^{-1}$ Mpc$^{-1}=2.18\times10^{-18}$ s$^{-1}$).

With only $\Lambda>0$, (1.3) gives de Sitter space, $a=e^{Ht}=-1/(H\eta)$ with $H=\sqrt{\Lambda/3}$ and $\eta<0$; each observer has a horizon at distance $1/H$. Inflation (Section 6) was approximately de Sitter. With $\Lambda<0$ the maximally symmetric solution is anti-de Sitter space; in $d+1$ dimensions, in Poincaré coordinates,

$$
ds^2=\frac{L^2}{z^2}\big(dt^2-d\mathbf x_{d-1}^2-dz^2\big),\qquad z>0,\qquad \Lambda=-\frac{d(d-1)}{2L^2},
\tag{1.10}
$$

- $L$: AdS radius; $z$: radial coordinate, conformal boundary at $z\to0$; $d$: boundary dimension.

AdS behaves like a box: light reaches $z=0$ in finite time and reflects, so boundary conditions are needed. Scaling all coordinates is an isometry that acts on the boundary as a dilatation, so small $z$ corresponds to short boundary distances: the geometric root of holography.

## 2. Quantum fields on a curved background

### 2.1 Field equation and the ambiguity of positive frequency

A real scalar on a background metric has action and field equation

$$
S=\int d^4x\,\sqrt{-g}\,\Big[\tfrac12 g^{\mu\nu}\partial_\mu\phi\,\partial_\nu\phi-\tfrac12\big(m^2+\xi_c R\big)\phi^2\Big],\qquad
\Big(\frac{1}{\sqrt{-g}}\partial_\mu\sqrt{-g}\,g^{\mu\nu}\partial_\nu+m^2+\xi_c R\Big)\phi=0,
\tag{2.1}
$$

- $\phi$, $m$: field and mass (mass dimension 1); $\xi_c$: curvature coupling, 0 minimal, $\tfrac16$ conformal (dimensionless). Curvature conventions follow Birrell and Davies, who also use $(+,-,-,-)$.

For a spacelike surface $\Sigma$ with unit normal $n^\mu$, the Klein–Gordon inner product

$$
(f_1,f_2)=i\int_\Sigma d\Sigma\,n^\mu\big(f_1^*\,\partial_\mu f_2-f_2\,\partial_\mu f_1^*\big)
\tag{2.2}
$$

is conserved and positive for positive-frequency waves ($e^{-i\omega t}/\sqrt{2\omega}$ has unit norm per unit volume). Choose orthonormal solutions $f_i$, with $(f_i^*,f_j^*)=-\delta_{ij}$ and $(f_i,f_j^*)=0$, and expand

$$
\phi=\sum_i\big(a_if_i+a_i^\dagger f_i^*\big),\qquad [a_i,a_j^\dagger]=\delta_{ij},\qquad a_i\lvert0_f\rangle=0 .
\tag{2.3}
$$

In Minkowski space the $f_i$ are plane waves of positive inertial frequency and all inertial observers agree on $\lvert0\rangle$ ([Module 19](../19-free-quantum-fields/README.md)). Without a time-translation symmetry there is no preferred split into $f_i$ and $f_i^*$, hence no preferred vacuum. The field operator, its correlators and its renormalised stress tensor are unambiguous; particles are an observer-dependent description, meaningful when the background varies slowly on the scale of a mode's period.

### 2.2 Bogoliubov transformations

A second orthonormal set $p_j$ (say, positive-frequency at late times) expands in the first:

$$
p_j=\sum_i\big(\alpha_{ji}f_i+\beta_{ji}f_i^*\big),\qquad b_j=(p_j,\phi)=\sum_i\big(\alpha_{ji}^*a_i-\beta_{ji}^*a_i^\dagger\big),
\tag{2.4}
$$

- $\alpha_{ji}=(f_i,p_j)$, $\beta_{ji}=-(f_i^*,p_j)$: Bogoliubov coefficients (dimensionless, or per unit frequency for continuum labels); $b_j$: annihilator for $p_j$.

Orthonormality of both sets requires

$$
\sum_k\big(\alpha_{ik}\alpha^*_{jk}-\beta_{ik}\beta^*_{jk}\big)=\delta_{ij},\qquad \sum_k\big(\alpha_{ik}\beta_{jk}-\beta_{ik}\alpha_{jk}\big)=0 .
\tag{2.5}
$$

Since $b_j\lvert0_f\rangle=-\sum_i\beta^*_{ji}a_i^\dagger\lvert0_f\rangle$, the number of $p$-quanta in the $f$-vacuum is

$$
\langle0_f\vert b_j^\dagger b_j\vert0_f\rangle=\sum_i\lvert\beta_{ji}\rvert^2 .
\tag{2.6}
$$

For a translation-invariant problem modes pair as $(\mathbf k,-\mathbf k)$, and the in-vacuum in the out-Fock basis is

$$
\lvert0_{\rm in}\rangle=\prod_{\text{pairs}}\frac{1}{\cosh r_k}\sum_{n=0}^\infty\big(e^{i\theta_k}\tanh r_k\big)^n\lvert n_{\mathbf k},n_{-\mathbf k}\rangle_{\rm out},\qquad \tanh r_k=\Big\lvert\frac{\beta_k}{\alpha_k}\Big\rvert,
\tag{2.7}
$$

- $r_k$: squeezing parameter, $\langle n_{\mathbf k}\rangle=\sinh^2r_k=\lvert\beta_k\rvert^2$; $\theta_k$: a phase.

a product of two-mode squeezed vacua ([Module 15](../15-entanglement-theory/README.md), Section 8.1). Each partner alone is thermal-looking; the pair is pure, with entanglement entropy $\cosh^2r\ln\cosh^2r-\sinh^2r\ln\sinh^2r$. Every effect in Sections 3–6 is an instance of (2.4)–(2.7).

### 2.3 Particle creation by an expanding universe

In the FRW metric (1.9) write $\phi=a^{-1}\sum_{\mathbf k}\chi_k(\eta)e^{i\mathbf k\cdot\mathbf x}$. Each mode obeys

$$
\chi_k''+\Big[k^2+m^2a^2+\big(6\xi_c-1\big)\frac{a''}{a}\Big]\chi_k=0,\qquad \chi_k\chi_k'^*-\chi_k^*\chi_k'=i,
\tag{2.8}
$$

- $k$: comoving wavenumber (inverse length); $\chi_k$: mode function, primes $d/d\eta$; the Wronskian condition is the normalisation (2.2).

an oscillator with a time-dependent frequency: parametric amplification. A massless conformally coupled field has constant frequency and is never excited (Parker 1968); this is why the microwave background stays a black body as it redshifts. If the expansion is asymptotically static, take the in-mode $e^{-i\omega_{\rm in}\eta}/\sqrt{2\omega_{\rm in}}$ at $\eta\to-\infty$; at late times it is $(\alpha_ke^{-i\omega_{\rm out}\eta}+\beta_ke^{i\omega_{\rm out}\eta})/\sqrt{2\omega_{\rm out}}$, and $\lvert\beta_k\rvert^2$ quanta per mode have been created. For a conformally coupled massive field and the solvable profile (Bernard and Duncan 1977; Birrell and Davies 1982, Section 3.4)

$$
a(\eta)^2=A+B\tanh\rho\eta:\qquad
\lvert\beta_k\rvert^2=\frac{\sinh^2(\pi\omega_-/\rho)}{\sinh(\pi\omega_{\rm in}/\rho)\,\sinh(\pi\omega_{\rm out}/\rho)},
\tag{2.9}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $A\mp B$ | squared scale factor in the far past and far future | dimensionless |
| $\rho$ | expansion rate in conformal time | inverse length |
| $\omega_{\rm in,out}=\sqrt{k^2+m^2(A\mp B)}$ | asymptotic mode frequencies | inverse length |
| $\omega_-=\tfrac12(\omega_{\rm out}-\omega_{\rm in})$ | half-difference | inverse length |

A sudden jump ($\rho\to\infty$) gives $(\omega_{\rm out}-\omega_{\rm in})^2/4\omega_{\rm in}\omega_{\rm out}$; slow expansion ($\rho\ll\omega$) gives $\lvert\beta_k\rvert^2\simeq e^{-2\pi\omega_{\rm in}/\rho}$, exponentially small like WKB above-barrier reflection. When $\rho\sim\omega$ the instantaneous particle number depends on the choice of modes and has no operational meaning. Script 01 integrates (2.8) and reproduces (2.9) to $10^{-9}$.

### 2.4 Stress tensor and backreaction

What gravitates is $\langle T_{\mu\nu}\rangle$. It is ultraviolet divergent; renormalisation (point splitting or adiabatic subtraction) leaves it unique up to local curvature terms that redefine $G$, $\Lambda$ and four-derivative couplings (Wald 1994, Chapter 4). The semiclassical approximation $G_{\mu\nu}=8\pi G\langle T_{\mu\nu}\rangle_{\rm ren}+\Lambda g_{\mu\nu}$ is consistent when fluctuations of $T_{\mu\nu}$ are small and curvatures far below Planckian. It is the framework of Hawking's calculation, and the one the information problem puts under strain.

## 3. The Unruh effect

[Module 27](../27-entanglement-in-field-theory/README.md), Section 4, derived the Unruh effect from the Bisognano–Wichmann theorem. Here it is derived as a Bogoliubov transformation, because the same steps give Hawking radiation, and with a detector, which is what "temperature" means operationally.

### 3.1 Modes

Take a massless field in $1+1$ dimensions (transverse momenta change no conclusion), with $u=t-x$, $v=t+x$. In the right wedge define

$$
u=-\frac1a e^{-a\bar u},\qquad v=\frac1a e^{a\bar v},\qquad ds^2=du\,dv=e^{a(\bar v-\bar u)}d\bar u\,d\bar v,
\tag{3.1}
$$

- $a$: proper acceleration of the reference observer at $\bar v=\bar u$, whose proper time is $\bar\tau=(\bar u+\bar v)/2$; $\bar u,\bar v$: Rindler null coordinates (length).

A right-moving Rindler mode of frequency $\omega$ with respect to $\bar\tau$ is

$$
g^R_\omega=\frac{e^{-i\omega\bar u}}{\sqrt{4\pi\omega}}=\frac{(-au)^{i\omega/a}}{\sqrt{4\pi\omega}}\ \ (u<0),\qquad g^R_\omega=0\ \ (u>0).
\tag{3.2}
$$

A function contains only positive Minkowski frequencies $e^{-i\Omega u}$, $\Omega>0$, if and only if it is analytic and bounded in the lower half $u$-plane. Equation (3.2) is not (it vanishes identically for $u>0$), but $(-a(u-i0))^{i\omega/a}$ is. For $u<0$ it equals $(-au)^{i\omega/a}$; for $u>0$ its argument lies just above the negative real axis, phase $\pi$, so it equals $e^{-\pi\omega/a}(au)^{i\omega/a}$, which is proportional to the conjugate of the positive-frequency mode $g^L_\omega$ of the left wedge (where Rindler time runs backwards). Hence

$$
G_\omega\propto g^R_\omega+e^{-\pi\omega/a}\,g^{L*}_\omega
\tag{3.3}
$$

is purely positive-frequency, and its operator annihilates the Minkowski vacuum. Inverting, the Rindler operators are Bogoliubov combinations with $\lvert\beta_\omega/\alpha_\omega\rvert=e^{-\pi\omega/a}$, and by (2.5)–(2.6)

$$
\langle0_M\vert b^{R\dagger}_\omega b^R_{\omega'}\vert0_M\rangle=\frac{\delta(\omega-\omega')}{e^{2\pi\omega/a}-1}:
\tag{3.4}
$$

a Planck spectrum at $T_U=a/2\pi$. The Minkowski vacuum is the two-mode squeezed state (2.7) of left and right Rindler modes with $\tanh r_\omega=e^{-\pi\omega/a}$ (Module 27, eq. (4.7)). The rotation by $\pi$ in the complex plane is the same as the Euclidean angle in Module 27.

### 3.2 The Unruh–DeWitt detector

A two-level system with gap $\Omega$, coupled as $\lambda\mu(\tau)\phi(x(\tau))$ along a trajectory, is excited at the golden-rule rate ([Module 08](../08-time-dependent-dynamics/README.md))

$$
\dot P(\Omega)=\lambda^2\lvert\langle e\vert\mu\vert g\rangle\rvert^2\int_{-\infty}^{\infty}ds\,e^{-i\Omega s}\,W(s),\qquad W(s)=\langle0\vert\phi(x(\tau+s))\phi(x(\tau))\vert0\rangle,
\tag{3.5}
$$

- $\Omega$: gap ($>0$ excitation, $<0$ de-excitation; energy); $\lambda\mu$: coupling (dimensionless in four dimensions); $W$: Wightman function on the trajectory (mass dimension 2).

The massless Wightman function in $3+1$ dimensions is $-1/\{4\pi^2[(\Delta t-i\epsilon)^2-\lvert\Delta\mathbf x\rvert^2]\}$, and on the hyperbola $\Delta t^2-\Delta x^2=(4/a^2)\sinh^2(as/2)$, so

$$
W(s)=-\frac{a^2}{16\pi^2\sinh^2\!\big(a(s-i\epsilon)/2\big)},
\tag{3.6}
$$

stationary and periodic in imaginary $s$ with period $2\pi/a$. For $\Omega>0$ close the contour below, where the double poles are at $s_n=-2\pi in/a$, $n\ge1$, with $\sinh^{-2}(a(s-s_n)/2)\simeq4/a^2(s-s_n)^2$; summing residues clockwise,

$$
\int ds\,e^{-i\Omega s}W(s)=-\frac{a^2}{16\pi^2}\Big(-2\pi i\Big)\sum_{n\ge1}\frac{4}{a^2}(-i\Omega)e^{-2\pi n\Omega/a}=\frac{\Omega}{2\pi}\,\frac{1}{e^{2\pi\Omega/a}-1},
\tag{3.7}
$$

valid for either sign of $\Omega$. Excitation and de-excitation are in the ratio $e^{-2\pi\Omega/a}$: detailed balance at $T_U=a/2\pi$. As $a\to0$ excitation stops and de-excitation becomes spontaneous emission at rate $\propto\lvert\Omega\rvert/2\pi$. In SI units $T_U=4.06\times10^{-21}$ K per m s$^{-2}$, and there is no direct observation (2026). Electron spin depolarisation in storage rings can be described as a circular-motion version (Bell and Leinaas 1983), but circular motion gives a non-Planckian spectrum, and standard QED describes it without Unruh language.

## 4. Hawking radiation

### 4.1 Set-up

Hawking (1974, 1975) took a star collapsing to a black hole, with no quanta arriving from past null infinity $\mathcal I^-$, where incoming rays start, and asked what a detector at future null infinity $\mathcal I^+$ sees at late times. Write a massless scalar as $\phi=\sum_{\ell m}r^{-1}\psi_\ell(t,r)Y_\ell^m$. Outside the star

$$
\Big(\frac{\partial^2}{\partial t^2}-\frac{\partial^2}{\partial r_*^2}+V_\ell(r)\Big)\psi_\ell=0,\qquad V_\ell(r)=\Big(1-\frac{r_s}{r}\Big)\Big[\frac{\ell(\ell+1)}{r^2}+\frac{r_s}{r^3}\Big],
\tag{4.1}
$$

- $\psi_\ell$: radial wave of partial wave $\ell$; $V_\ell$: potential barrier (inverse length$^2$), vanishing at the horizon and infinity and peaking near $r=1.5\,r_s$, the photon sphere.

a one-dimensional scattering problem ([Module 03](../03-one-dimensional-systems/README.md), [Module 09](../09-scattering-theory/README.md)) whose transmission probability $\Gamma_\ell(\omega)$, the greybody factor, filters what emerges.

### 4.2 Ray tracing: the exponential redshift

Trace an outgoing ray that reaches $\mathcal I^+$ at retarded time $u$ backwards: it passed through the centre of the collapsing star and began on $\mathcal I^-$ at advanced time $v(u)$. The last ray to escape, the generator of the horizon, began at $v_0$. The Kruskal coordinate $U=-\kappa^{-1}e^{-\kappa u}$ is smooth across the horizon and the star's interior is smooth, so the map $v\mapsto U$ is smooth and monotonic with $U(v_0)=0$; hence $U\simeq-C(v_0-v)$ and

$$
u(v)=-\frac1\kappa\ln\big[\kappa C\,(v_0-v)\big],\qquad v\to v_0^- ,
\tag{4.2}
$$

- $v_0$: advanced time of the last escaping ray; $C>0$: a constant set by the collapse, which drops out.

An outgoing wave of frequency $\omega$ at time $u$ was, on $\mathcal I^-$, a wave of frequency $\sim\omega e^{\kappa u}$ squeezed against $v_0$. Only $\kappa$ survives from the details of the star, and (4.2) has the form of the map $u=-a^{-1}\ln(-au)$ hidden in (3.1).

### 4.3 The Bogoliubov coefficients

Ignoring scattering by $V_\ell$, the late outgoing mode $p_\omega=e^{-i\omega u}/\sqrt{4\pi\omega}$ propagates back to

$$
p_\omega\big\vert_{\mathcal I^-}=\frac{1}{\sqrt{4\pi\omega}}\exp\Big[\frac{i\omega}{\kappa}\ln\big(\kappa C(v_0-v)\big)\Big]\ \ (v<v_0),\qquad 0\ \ (v>v_0).
\tag{4.3}
$$

With in-modes $f_{\omega'}=e^{-i\omega'v}/\sqrt{4\pi\omega'}$ and $x=v_0-v$, both $\alpha_{\omega\omega'}$ and $\beta_{\omega\omega'}$ are integrals $\int_0^\infty dx\,x^{i\omega/\kappa}e^{\mp i\omega'x}$ with identical prefactors. Rotating the contour, $\int_0^\infty x^{s-1}e^{-bx}dx=\Gamma(s)b^{-s}$ with $s=1+i\omega/\kappa$, $b=\omega'e^{\pm i\pi/2}$, and $\lvert b^{-s}\rvert=\omega'^{-1}e^{\pm\pi\omega/2\kappa}$, so

$$
\lvert\alpha_{\omega\omega'}\rvert=e^{\pi\omega/\kappa}\,\lvert\beta_{\omega\omega'}\rvert .
\tag{4.4}
$$

The normalisation (2.5) at $\omega_1=\omega_2$ then gives $(e^{2\pi\omega/\kappa}-1)\int d\omega'\lvert\beta_{\omega\omega'}\rvert^2=\delta(0)$, where $\delta(0)=\int du/2\pi$ counts the total time of a stationary flux (Hawking used wave packets). The flux at $\mathcal I^+$ is

$$
\frac{dN}{du\,d\omega}=\frac{1}{2\pi}\,\frac{1}{e^{\omega/T_H}-1},\qquad T_H=\frac{\kappa}{2\pi}=\frac{1}{8\pi GM}=\frac{\hbar c^3}{8\pi GMk_B},
\tag{4.5}
$$

- $dN/du\,d\omega$: quanta per unit time per unit frequency per partial wave; $T_H$: Hawking temperature, $6.17\times10^{-8}$ K $\times(M_\odot/M)$.

As in (3.3), each Hawking quantum forms a two-mode squeezed pair, $\tanh r_\omega=e^{-\pi\omega/\kappa}$, with a partner behind the horizon: the radiation is thermal because it is half of a pure entangled state. That is the information problem in embryo. Including the barrier,

$$
\frac{dN_{s}}{dt}=\sum_{\ell,m}\int_0^\infty\frac{d\omega}{2\pi}\,\frac{\Gamma_{s\ell}(\omega)}{e^{\omega/T_H}\mp1},
\tag{4.6}
$$

- $\Gamma_{s\ell}$: greybody factor for spin $s$; $-$ for bosons, $+$ for fermions. At high frequency $\sum_\ell(2\ell+1)\Gamma_\ell\to27G^2M^2\omega^2$, the photon-sphere capture cross-section $27\pi G^2M^2$ times $\omega^2/\pi$.

### 4.4 A moving mirror

A perfectly reflecting mirror in $1+1$ dimensions with trajectory $v=p(u)$ is the cleanest model (Fulling and Davies 1976; Carlitz and Willey 1987). Reflection gives $\phi_{\rm out}(u)=-\phi_{\rm in}(p(u))$, so in the in-vacuum

$$
\langle\partial_u\phi(u_1)\partial_u\phi(u_2)\rangle=-\frac{1}{4\pi}\frac{p'(u_1)p'(u_2)}{(p(u_1)-p(u_2)-i\epsilon)^2},\qquad
\langle T_{uu}\rangle=-\frac{1}{24\pi}\{p,u\},\quad \{p,u\}=\frac{p'''}{p'}-\frac32\Big(\frac{p''}{p'}\Big)^2 ,
\tag{4.7}
$$

- $p(u)$: trajectory as a map from retarded to advanced time; $\langle T_{uu}\rangle$: renormalised outgoing energy flux (mass dimension 2); $\{p,u\}$: Schwarzian derivative.

The flux follows from $p'(u_1)p'(u_2)/(p(u_1)-p(u_2))^2=(u_1-u_2)^{-2}+\tfrac16\{p,u\}+O((u_1-u_2)^2)$ after subtracting the vacuum term. A mirror with $p(u)\to v_0-\kappa^{-1}e^{-\kappa u}$ has the black-hole map (4.2); its correlator becomes $-(\kappa/2)^2/\{4\pi\sinh^2[\kappa(u_1-u_2)/2]\}$, periodic in imaginary time like (3.6), and its flux is $\kappa^2/48\pi=\pi T^2/12$, the Stefan–Boltzmann law for one boson in $1+1$ dimensions. Script 02 follows the mirror $p(u)=-\kappa^{-1}\ln(1+e^{-\kappa u})$, at rest in the past, and shows the spectrum becoming Planckian within a few $\kappa^{-1}$ of the onset of acceleration.

### 4.5 The Euclidean derivation

Set $t=-i\tau_E$ in (1.7): $ds_E^2=\kappa^2\rho^2d\tau_E^2+d\rho^2+\dots$ is the flat plane in polar coordinates with angle $\kappa\tau_E$, smooth at $\rho=0$ only if $\tau_E$ has period $2\pi/\kappa$. Field theory on a geometry periodic in imaginary time computes thermal correlators ([Module 12](../12-path-integrals/README.md)), so $\beta=2\pi/\kappa=8\pi GM$. The state regular on this geometry is the Hartle–Hawking state, a hole in equilibrium with a bath; collapse produces the Unruh state, which has the same late outgoing flux.

### 4.6 How robust is it?

*Universality.* Only $\kappa$ enters, through (4.2), which follows from smoothness at the horizon. *Trans-Planckian origin.* A quantum emitted at time $u$ traces back to frequency $\sim T_He^{\kappa u}$. For a solar mass, $1/\kappa=4GM/c^3=1.97\times10^{-5}$ s and $E_P/k_BT_H=2.3\times10^{39}$, so radiation emitted after $\kappa^{-1}\ln(E_P/k_BT_H)=1.8$ ms comes, on paper, from sub-Planckian wavelengths. Models with modified dispersion, inspired by fluids whose continuum description fails at the interatomic scale, keep the thermal spectrum as long as $\kappa$ is far below the cutoff (Unruh 1995; Brout, Massar, Parentani and Spindel 1995; Corley and Jacobson 1996); the analogue experiments of Section 12 test this. *Backreaction.* A negative-energy flux into the hole shrinks it slowly; the semiclassical treatment should hold while $M\gg M_P$.

## 5. Black-hole thermodynamics

### 5.1 The laws and the entropy

For stationary black holes of mass $M$, angular momentum $J$ and charge $Q$, classical general relativity gives (Bardeen, Carter and Hawking 1973): $\kappa$ is constant on the horizon (zeroth law); the first law

$$
dM=\frac{\kappa}{8\pi G}\,dA+\Omega_H\,dJ+\Phi_H\,dQ,
\tag{5.1}
$$

- $A$: horizon area ($16\pi G^2M^2$ for Schwarzschild); $\Omega_H$, $\Phi_H$: angular velocity and electric potential of the horizon;

the area theorem $dA\ge0$ for matter obeying the null energy condition (Hawking 1971); and the unattainability of $\kappa=0$. Bekenstein (1972, 1973) argued that the area is an entropy, since otherwise dropping hot gas into a hole would decrease total entropy. With $T_H=\kappa/2\pi$, $dM=T\,dS$ fixes

$$
S_{BH}=\frac{A}{4G}=\frac{k_B A}{4\ell_P^2},
\tag{5.2}
$$

- $S_{BH}$: Bekenstein–Hawking entropy; $4\pi GM^2=1.05\times10^{77}k_B(M/M_\odot)^2$ for Schwarzschild, about $10^{19}$ times the entropy of the Sun.

The generalised second law, $d(S_{BH}+S_{\rm outside})\ge0$, holds even while evaporation shrinks $A$.

### 5.2 The Euclidean action

Gibbons and Hawking (1977) evaluated the Euclidean Einstein–Hilbert action on the smooth geometry of Section 4.5. The bulk term vanishes and the boundary term gives $I_E=\beta M/2=\beta^2/16\pi G$ at $\beta=8\pi GM$. With $Z=e^{-I_E}$, $\langle E\rangle=\partial_\beta I_E=M$ and

$$
S=\beta\langle E\rangle-I_E=8\pi GM^2-4\pi GM^2=\frac{A}{4G},
\tag{5.3}
$$

reproducing (5.2) without counting states. The heat capacity $dM/dT=-8\pi GM^2$ is negative, so a black hole cannot equilibrate with an infinite bath; in AdS it can (Section 8). String theory counts the microstates of certain supersymmetric black holes: Strominger and Vafa (1996) counted D-brane bound states at weak coupling and, with the count protected by supersymmetry, recovered $A/4G$ exactly. No microscopic count exists for Schwarzschild. The entanglement entropy of fields across the horizon scales as $A/\epsilon^2$ (Module 27, Section 1) and is of order $A/4G$ for $\epsilon\sim\ell_P$; its divergence renormalises $1/G$ (Susskind and Uglum 1994). The area theorem has been tested with gravitational-wave ringdowns, first with GW150914 (Isi et al. 2021) and with high credibility using GW250114, signal-to-noise ratio 80 (LIGO–Virgo–KAGRA, Phys. Rev. Lett. 135, 111403, 2025).

### 5.3 Evaporation

If the hole radiated only photons, as a black body of area $4\pi r_s^2$ (Stefan–Boltzmann constant $\pi^2/60$ in natural units),

$$
\frac{dM}{dt}=-\frac{\pi^2}{60}T_H^4\,4\pi r_s^2=-\frac{1}{15360\,\pi G^2M^2},\qquad
\tau=5120\,\pi\,\frac{G^2M^3}{\hbar c^4}=8.41\times10^{-17}\ \text{s}\,\Big(\frac{M}{1\ \text{kg}}\Big)^3,
\tag{5.4}
$$

- $\tau$: evaporation time, $2.1\times10^{67}$ yr for one solar mass.

Greybody factors, gravitons and neutrinos change the coefficient by order one (Page 1976), and each particle species lighter than $T_H$ adds to the rate. A hole evaporating in the age of the universe has $M\approx5\times10^{11}$ kg (Carr et al. 2010; photons alone give $1.7\times10^{11}$ kg) and $T_H\sim10$ MeV; gamma-ray searches for such endpoints bound the abundance of primordial black holes. Astrophysical black holes are colder than the CMB ($T_H=2.7255$ K needs $M=4.5\times10^{22}$ kg, less than the Moon) and are growing.

## 6. Inflation and the quantum origin of structure

### 6.1 Fields in de Sitter space

During inflation $a\simeq-1/H\eta$. For a light minimally coupled scalar, (2.8) with $a''/a=2/\eta^2$ gives

$$
\chi_k''+\Big(k^2-\frac{2}{\eta^2}\Big)\chi_k=0,\qquad \chi_k=\frac{e^{-ik\eta}}{\sqrt{2k}}\Big(1-\frac{i}{k\eta}\Big).
\tag{6.1}
$$

This Bunch–Davies solution is the adiabatic vacuum: at early times, $\lvert k\eta\rvert\gg1$, the mode is deep inside the Hubble radius and is the Minkowski mode. After horizon exit ($k=aH$) $\phi_k=\chi_k/a$ freezes:

$$
\lvert\phi_k\rvert^2=\frac{H^2}{2k^3}\big(1+k^2\eta^2\big)\ \longrightarrow\ \Delta^2_\phi\equiv\frac{k^3\lvert\phi_k\rvert^2}{2\pi^2}=\Big(\frac{H}{2\pi}\Big)^2 ,
\tag{6.2}
$$

- $\Delta^2_\phi$: power spectrum, the variance of $\phi$ per logarithmic interval of $k$ (mass dimension 2).

Every mode exits with amplitude $H/2\pi$: a scale-invariant spectrum. A mass $m$ tilts it to $k^{3-2\nu}$, $\nu=\sqrt{9/4-m^2/H^2}$. Relative to instantaneous Minkowski modes, $\lvert\beta_k\rvert^2=1/4k^4\eta^4=(aH/k)^4/4$ grows without bound (script 01): superhorizon modes are extremely squeezed, field and momentum become effectively commuting, and $\phi$ behaves as a classical Gaussian random field. Whether any genuinely quantum signature survives in the sky is debated; most analyses find it unobservably small.

### 6.2 Curvature perturbations and gravitational waves

The inflaton fluctuation shifts the local end of inflation, giving the curvature perturbation $\mathcal R=-H\delta\phi/\dot\phi$; each graviton polarisation $h$ is a massless scalar with canonical field $\bar M_Ph/2$. With $\epsilon=-\dot H/H^2=\dot\phi^2/2\bar M_P^2H^2$,

$$
\Delta^2_{\mathcal R}=\frac{H^2}{8\pi^2\epsilon\bar M_P^2},\qquad \Delta^2_t=\frac{2H^2}{\pi^2\bar M_P^2},\qquad r\equiv\frac{\Delta^2_t}{\Delta^2_{\mathcal R}}=16\epsilon,
\tag{6.3}
$$

- $\Delta^2_{\mathcal R}$, $\Delta^2_t$: scalar and tensor spectra at horizon exit; $\epsilon\ll1$: slow-roll parameter; $r$: tensor-to-scalar ratio (all dimensionless)

(Mukhanov and Chibisov 1981; Hawking 1982; Starobinsky 1982; Guth and Pi 1982). Planck (2018) measured $A_s=\Delta^2_{\mathcal R}=2.10\times10^{-9}$ at $k=0.05$ Mpc$^{-1}$, $n_s=0.9649\pm0.0042$ (exact scale invariance excluded at about $8\sigma$, as expected if $H$ decreases slowly) and $f_{NL}^{\rm local}=-0.9\pm5.1$ (Gaussian). BICEP/Keck (2021) found $r<0.036$ at 95% confidence. On the standard interpretation the galaxies grew from the vacuum fluctuations (6.2), the one observed consequence of quantum fields in curved spacetime with a gravitational origin; alternative cosmologies can also give nearly scale-invariant spectra.

De Sitter space has a temperature $T_{dS}=H/2\pi$ and horizon entropy $S_{dS}=\pi/GH^2$ (Gibbons and Hawking 1977). For the observed $\Lambda=1.09\times10^{-52}$ m$^{-2}$ ($H_0=67.4$ km s$^{-1}$ Mpc$^{-1}$, $\Omega_\Lambda=0.685$), $S_{dS}=3\pi/\Lambda\ell_P^2=3.3\times10^{122}$.

## 7. The information problem and the Page curve

### 7.1 Statement

A black hole formed from a pure state evaporates. In Hawking's calculation the radiation is always entangled with interior partners, so its fine-grained entropy $S(R)$ grows monotonically; if the hole vanishes, a pure state has become mixed (Hawking 1976). The sharp form does not need the endpoint. If, seen from outside, a black hole is a quantum system with $e^{S_{BH}}$ states evolving unitarily (the "central dogma"), then $S(R)\le S_{BH}(t)$, which falls while Hawking's $S(R)$ rises. They cross at the Page time, when the hole is still huge and its horizon curvature tiny. The conflict is between unitarity and semiclassical gravity where the latter should be reliable, not about Planck-scale physics.

The options are: (a) information is lost, which in known models conflicts with energy conservation or locality (Banks, Peskin and Susskind 1984); (b) Planck-scale remnants, which need unboundedly many internal states; (c) the information emerges in subtle correlations in the radiation; (d) more exotic possibilities. AdS/CFT is unitary by construction, which converted most theorists to (c) without showing how semiclassical gravity fails. Almheiri, Marolf, Polchinski and Sully (2012) sharpened this into the firewall argument: after the Page time a late quantum $b$ must be entangled with the early radiation (for $S(R)$ to fall) and with its interior partner (for a smooth horizon, eq. (2.7)), which monogamy forbids ([Module 15](../15-entanglement-theory/README.md)). Proposed escapes include complementarity, state-dependent interior operators, the exponential complexity of decoding the radiation (Harlow and Hayden 2013), and a non-local encoding of the interior (Section 9).

### 7.2 The Page curve

Page (1993) modelled hole plus radiation as a random pure state of dimension $mn$. The mean entanglement entropy (Module 27, eq. (8.3)) is

$$
\langle S(R)\rangle=\sum_{j=n+1}^{mn}\frac1j-\frac{m-1}{2n}\simeq\ln m-\frac{m}{2n}\quad(m\le n),
\tag{7.1}
$$

- $m$, $n$: dimensions of the smaller and larger subsystem.

so $S(R)\simeq\min(\ln m,\ln n)$: it rises with the radiation's coarse-grained entropy, then falls with the hole's. For a 4D Schwarzschild hole $S_{BH}(t)=S_0(1-t/\tau)^{2/3}$ by (5.4), and the radiation's coarse-grained entropy grows $4/3$ times faster than $S_{BH}$ falls for black-body emission (radiation entropy is $4/3$ of energy over temperature; greybody factors raise the ratio somewhat). With ratio $4/3$ the curves cross at $S_{BH}=\tfrac47S_0$, $M=0.756\,M_0$, $t=0.568\,\tau$ (script 03). Hayden and Preskill (2007) showed that information thrown into a hole after its Page time is returned in the radiation after about the scrambling time $t_*\simeq(\beta/2\pi)\ln S_{BH}$, 3.5 ms for a solar mass; black holes are the fastest scramblers (Sekino and Susskind 2008), saturating the chaos bound $\lambda_L\le2\pi T$ (Module 27, eq. (8.5)). The Page curve states what unitarity implies; Sections 8 and 9 describe gravitational calculations that produce it.

## 8. Holography and the AdS/CFT correspondence

### 8.1 The holographic principle

A region bounded by area $A$ cannot hold more entropy than $A/4G$: otherwise adding mass until it collapsed would make a black hole of smaller entropy, violating the generalised second law. A local field theory with a cutoff has degrees of freedom growing with volume. 't Hooft (1993) and Susskind (1995) concluded that quantum gravity in a region has degrees of freedom scaling with its boundary area; Bousso (1999) gave a covariant form using light-sheets. The observable universe's bound is of order $10^{122}$ nats; its actual entropy, dominated by supermassive black holes, is of order $10^{104}$ (Egan and Lineweaver 2010).

### 8.2 The correspondence

Maldacena (1997) conjectured that $\mathcal N=4$ supersymmetric $SU(N)$ Yang–Mills theory in four dimensions, a conformal field theory (CFT), is exactly equivalent to type IIB string theory on AdS$_5\times S^5$ with $N$ units of flux, with

$$
g_{\rm YM}^2=4\pi g_s,\qquad \frac{L^4}{\ell_s^4}=\lambda\equiv g_{\rm YM}^2N,\qquad \frac{L^3}{G_5}=\frac{2N^2}{\pi},
\tag{8.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $g_{\rm YM}$, $\lambda$ | gauge coupling and 't Hooft coupling | dimensionless |
| $g_s$, $\ell_s$ | string coupling and string length | dimensionless, length |
| $L$ | radius of AdS$_5$ and of $S^5$ | length |
| $G_5$ | five-dimensional Newton constant | length$^3$ |

so large $N$ makes gravity weak ($G_5/L^3\sim N^{-2}$) and large $\lambda$ makes strings short compared with the curvature radius. Classical gravity in AdS is dual to a strongly coupled CFT at large $N$: a weak/strong duality, useful in both directions and hard to prove for the same reason. Any CFT with many degrees of freedom and a large gap in its operator dimensions is expected to have a semiclassical gravity dual (Heemskerk, Penedones, Polchinski and Sully 2009).

The dictionary (Gubser, Klebanov and Polyakov 1998; Witten 1998) identifies generating functions:

$$
\Big\langle\exp\int d^dx\,J(x)\,\mathcal O(x)\Big\rangle_{\rm CFT}=Z_{\rm grav}\Big[\phi\big\vert_{z\to0}\simeq z^{d-\Delta}J\Big],\qquad \Delta(\Delta-d)=m^2L^2 ,
\tag{8.2}
$$

- $\mathcal O$: CFT operator of dimension $\Delta$; $J$: its source (mass dimension $d-\Delta$); $\phi$, $m$: dual bulk field and its mass.

The mass–dimension relation is the indicial equation of the bulk wave equation: $\phi\propto z^\alpha$ in $(-\nabla^2+m^2)\phi=0$ on the Euclidean version of (1.10) gives $\alpha(\alpha-d)=m^2L^2$, with roots $\Delta$ (normalisable: the response $\langle\mathcal O\rangle$) and $d-\Delta$ (non-normalisable: the source), the regular and irregular solutions of a radial ODE. Further entries: gauge fields are dual to conserved currents, the metric to the stress tensor, a bulk black hole to a thermal state ($T_H$ and $A/4G$ are the CFT temperature and entropy), the Hawking–Page transition to deconfinement (Witten 1998), and the radial coordinate to renormalisation-group scale ([Module 22](../22-renormalization-eft/README.md)). Large AdS black holes have positive heat capacity, so AdS is the natural box for black-hole thermodynamics.

**Evidence.** There is no proof, but there are many exact checks: matching symmetry groups ($PSU(2,2\vert4)$); protected operator dimensions matching the supergravity spectrum on $S^5$; exactly matching three-point functions of protected operators (Lee, Minwalla, Rangamani and Seiberg 1998); the circular Wilson loop, computed by localisation, reproducing the string world-sheet area at large $\lambda$; integrability fixing unprotected dimensions at all $\lambda$, interpolating between perturbation theory and string theory; and Monte Carlo simulations of D0-brane matrix quantum mechanics reproducing the dual black hole's thermodynamics (Hanada et al. 2009; Berkowitz et al. 2016). The strong-coupling free energy of the $\mathcal N=4$ plasma is $3/4$ of its free value (Gubser, Klebanov and Peet 1996), and such plasmas have $\eta/s=1/4\pi$ (Kovtun, Son and Starinets 2005), close to values extracted for the quark–gluon plasma. Most practitioners regard the large-$N$, large-$\lambda$ correspondence as established and as a non-perturbative definition of quantum gravity in AdS; finite $N$ and non-AdS spacetimes, including ours, remain open.

## 9. Entanglement and geometry

### 9.1 The Ryu–Takayanagi formula

For a boundary region $A$ in a state with a classical bulk dual (Ryu and Takayanagi 2006; Hubeny, Rangamani and Takayanagi 2007),

$$
S(A)=\frac{\text{Area}(\gamma_A)}{4G_N}+O(G_N^0),
\tag{9.1}
$$

- $\gamma_A$: the bulk surface of extremal (on a static slice, minimal) area anchored on $\partial A$ and homologous to $A$; $G_N$: bulk Newton constant.

In AdS$_3$ the surface is a geodesic. On a constant-time slice of (1.10) the geodesic anchored at $x=\pm l/2$ is the semicircle $x^2+z^2=(l/2)^2$; with $z=(l/2)\sin\theta$ its line element is $L\,d\theta/\sin\theta$, and with cutoff $z=\epsilon$

$$
\text{Length}=2L\int_{\theta_\epsilon}^{\pi/2}\frac{d\theta}{\sin\theta}=2L\ln\cot\frac{\theta_\epsilon}{2}\simeq2L\ln\frac{l}{\epsilon},\qquad
S(A)=\frac{2L}{4G}\ln\frac{l}{\epsilon}=\frac c3\ln\frac l\epsilon,\quad c=\frac{3L}{2G},
\tag{9.2}
$$

- $l$, $\epsilon$: interval length and cutoff (length); $c$: central charge of the dual two-dimensional CFT.

This is the CFT result of [Module 27](../27-entanglement-in-field-theory/README.md), eq. (3.6), with the central charge Brown and Henneaux (1986) found from the asymptotic symmetries of AdS$_3$, a decade before AdS/CFT. In the BTZ black hole the same calculation gives $(c/3)\ln[(\beta/\pi\epsilon)\sinh(\pi l/\beta)]$, the finite-temperature CFT formula (Module 27 eq. (3.8)); script 03 confirms both with numerical geodesics to $10^{-7}$. On a circle, for a large enough interval the homology condition switches the minimal surface to the complement's geodesic plus the horizon, so $S(A)-S(A^c)=S_{BH}$: an "entanglement plateau" saturating the Araki–Lieb inequality.

Holographic entropies are special: strong subadditivity follows by cutting and pasting minimal surfaces (Headrick and Takayanagi 2007), and extra inequalities hold, such as monogamy of mutual information. Lewkowycz and Maldacena (2013) derived (9.1) from the replica trick (Module 27, Section 3) applied in the bulk: the smooth bulk filling of the $n$-fold boundary cover has a fixed surface that becomes $\gamma_A$ as $n\to1$. Adding the entanglement of bulk fields (Faulkner, Lewkowycz and Maldacena 2013) and extremising the sum gives the quantum extremal surface prescription (Engelhardt and Wall 2015):

$$
S(A)=\min_X\,\text{ext}_X\Big[\frac{\text{Area}(X)}{4G_N}+S_{\rm bulk}(\Sigma_X)\Big],
\tag{9.3}
$$

- $X$: candidate surface homologous to $A$; $\Sigma_X$: bulk region between $X$ and $A$; $S_{\rm bulk}$: von Neumann entropy of bulk fields there. The bracket is the generalised entropy.

### 9.2 Bulk reconstruction as quantum error correction

The region $\Sigma_{\gamma_A}$ is the entanglement wedge of $A$, and any bulk operator in it can be represented on $A$ alone (Dong, Harlow and Wall 2016). A bulk operator at the centre of AdS thus has representations on many different boundary regions but on no single point. Almheiri, Dong and Harlow (2015) recognised quantum error correction ([Module 16](../16-quantum-computation/README.md)): low-energy bulk states form a code subspace protected against erasure of boundary regions. The smallest example is the three-qutrit code

$$
\lvert\tilde j\rangle=\frac{1}{\sqrt3}\sum_{k=0}^{2}\lvert k\rangle\lvert k+j\rangle\lvert k+2j\rangle\quad(\text{mod }3),\qquad j=0,1,2,
\tag{9.4}
$$

- $\lvert\tilde j\rangle$: logical basis state; each factor is a qutrit.

in which any two qutrits determine the logical state and any one carries no information about it, as a central bulk operator is reconstructable from any two of three boundary arcs. Harlow (2017) showed that (9.3) at first order is equivalent to complementary recovery in an operator-algebra code; tensor-network models (Pastawski, Yoshida, Harlow and Preskill 2015) realise (9.1) exactly for suitable regions, a relative of the MERA of Module 27, Section 7.

### 9.3 Islands and replica wormholes

In 2019 (9.3) was applied to an evaporating black hole in two-dimensional JT gravity (Section 10) whose radiation is extracted into a non-gravitating bath (Penington 2019; Almheiri, Engelhardt, Marolf and Maxfield 2019). For the radiation region $R$ the prescription becomes the island formula (Almheiri, Mahajan, Maldacena and Zhao 2019)

$$
S(R)=\min_I\,\text{ext}_I\Big[\frac{\text{Area}(\partial I)}{4G_N}+S_{\rm bulk}(R\cup I)\Big],
\tag{9.5}
$$

- $I$: an "island", a possibly empty region of the gravitating spacetime whose fields are counted together with $R$.

Before the Page time the minimum is $I=\emptyset$, Hawking's growing answer. After it, an island just inside the horizon wins: its area term is close to $S_{BH}$, and $S_{\rm bulk}(R\cup I)$ is small because $I$ contains the interior partners of the quanta in $R$. The minimum of the two branches is the Page curve. The formula follows from the Euclidean gravitational path integral for $\operatorname{Tr}\rho_R^n$ (Penington, Shenker, Stanford and Yang 2019; Almheiri, Hartman, Maldacena, Shaghoulian and Tajdini 2019), which besides the disconnected replica geometries includes "replica wormholes" connecting the replicas through the interiors; these dominate after the Page time.

*What this establishes.* The semiclassical gravitational path integral, with its sum over topologies, gives a Page curve for the fine-grained radiation entropy, consistent with unitarity. After the Page time the interior lies in the entanglement wedge of the radiation, so its information is encoded there, consistent with Hayden–Preskill. Hawking computed a different quantity: the entropy of the radiation in one fixed geometry.

*What it does not establish.* (i) A Lorentzian mechanism: the calculation gives entropies, not the dynamics that puts information into the radiation or individual microstate amplitudes. (ii) Wormhole saddles make the path integral behave like an average over theories; in JT gravity it is a random-matrix integral (Saad, Shenker and Stanford 2019), whereas a single unitary theory should factorise (the factorisation puzzle). (iii) Explicit calculations use two-dimensional gravity or a non-gravitating bath; for gravitating radiation and asymptotically flat four-dimensional black holes the status is debated, and in some higher-dimensional constructions islands appear to need a massive graviton (Geng and Karch 2020). (iv) It does not decide whether infalling observers meet a firewall. A fair summary (2026): strong evidence that gravity itself knows how information is preserved, without a microscopic account of how.

### 9.4 ER = EPR and traversable wormholes

The two-sided eternal AdS black hole is dual to two CFTs in the thermofield double state (Maldacena 2001),

$$
\lvert{\rm TFD}\rangle=\frac{1}{\sqrt{Z(\beta)}}\sum_n e^{-\beta E_n/2}\lvert n\rangle_L\lvert n^*\rangle_R ,
\tag{9.6}
$$

- $\lvert n\rangle$: energy eigenstates of one CFT; $\lvert n^*\rangle$: their time-reversed partners. Tracing out $L$ leaves $R$ thermal.

whose entanglement is geometrically a wormhole between the two exteriors. Reducing the entanglement pinches it off (Van Raamsdonk 2010), and Maldacena and Susskind (2013) conjectured that entanglement and Einstein–Rosen bridges are generally two descriptions of one thing (ER = EPR). The wormhole is not traversable, as no-signalling requires; a coupling between the sides applied at the right time makes it briefly traversable (Gao, Jafferis and Wall 2017), the dual of quantum teleportation. In 2022 a 9-qubit superconducting-processor implementation of a learned, sparsified SYK-like Hamiltonian reported teleportation with features predicted by the gravitational picture (Jafferis et al. 2022). Kobrin, Schuster and Yao (2023) argued that the learned Hamiltonian does not thermalise like SYK and that the gravity-like signal reflects its training; the authors replied. In any case nine qubits are far from the large-$N$ regime where a bulk geometry exists: the experiment is a holography-inspired teleportation protocol, not an observation of a wormhole.

## 10. The SYK model and JT gravity

The Sachdev–Ye–Kitaev model (Sachdev and Ye 1993; Kitaev 2015) is $N$ Majorana fermions with random four-body couplings:

$$
H=\sum_{i<j<k<l}J_{ijkl}\,\chi_i\chi_j\chi_k\chi_l,\qquad \{\chi_i,\chi_j\}=\delta_{ij},\qquad \overline{J_{ijkl}^2}=\frac{3!\,J^2}{N^3},
\tag{10.1}
$$

- $\chi_i$: Majorana operators, $\chi_i^2=\tfrac12$, acting on a space of dimension $2^{N/2}$; $J$: coupling scale (energy); overline: disorder average.

At large $N$ only "melon" diagrams survive, and the propagator $G(\tau)=\langle T\chi_i(\tau)\chi_i(0)\rangle$ obeys $G(i\omega_n)^{-1}=-i\omega_n-\Sigma(i\omega_n)$, $\Sigma(\tau)=J^2G(\tau)^3$: a solvable Dyson equation ([Module 20](../20-interacting-fields/README.md)). For $\lvert J\tau\rvert\gg1$ drop $i\omega_n$; the equations become invariant under reparametrisations $\tau\to f(\tau)$, with solution

$$
G_c(\tau)=b\,\frac{\operatorname{sgn}\tau}{\lvert J\tau\rvert^{1/2}},\qquad b^4=\frac{1}{4\pi},
\tag{10.2}
$$

so each fermion has scaling dimension $1/4$. The solution breaks reparametrisations to $SL(2,\mathbb R)$, and $i\omega_n$ breaks them explicitly, leaving a soft mode with Schwarzian action $-(N\alpha_S/J)\int d\tau\,\{f,\tau\}$ ($\alpha_S$ a numerical constant). It gives $S(T)=Ns_0+O(NT/J)$ with

$$
s_0=\tfrac12\ln2-\int_0^{1/4}\pi\big(\tfrac12-x\big)\tan(\pi x)\,dx=0.2324,
\tag{10.3}
$$

- $s_0$: zero-temperature entropy per Majorana at $N\to\infty$, taken before $T\to0$ (Kitaev; Maldacena and Stanford 2016), against $\tfrac12\ln2=0.3466$ at infinite temperature.

and a Lyapunov exponent approaching the bound $2\pi T$. A large ground-state entropy, a Schwarzian soft mode and maximal chaos are the properties of near-extremal charged black holes, whose near-horizon region is AdS$_2\times S^2$ and whose dynamics reduce to Jackiw–Teitelboim (JT) gravity, with Euclidean action

$$
I_{\rm JT}=-\frac{S_0}{2\pi}\Big[\frac12\int\sqrt g\,R+\oint\sqrt h\,K\Big]-\Big[\frac12\int\sqrt g\,\Phi\,(R+2)+\oint\sqrt h\,\Phi\,(K-1)\Big],
\tag{10.4}
$$

- $S_0$: extremal entropy; $\Phi$: dilaton (the size of the $S^2$); $K$, $h$: boundary extrinsic curvature and induced metric; AdS$_2$ radius set to 1.

The dilaton enforces $R=-2$, leaving only the boundary curve's shape, governed by the same Schwarzian (Almheiri and Polchinski 2015; Maldacena, Stanford and Yang 2016). The topological term weights a surface of Euler characteristic $\chi$ by $e^{S_0\chi}$, and the sum over topologies equals a random-matrix integral (Saad, Shenker and Stanford 2019): a gravitational origin for random-matrix statistics of black-hole microstates.

Script 04 diagonalises SYK for $N=16$–$24$. The level statistics follow the $N\bmod8$ classification set by particle–hole symmetry: GOE for $N\equiv0$, GUE for $N\equiv2,6$ (the parity sectors are degenerate copies), GSE for $N\equiv4$ (every level doubly degenerate). The spectral form factor shows dip, ramp and plateau; in JT gravity the ramp comes from the "double-trumpet" wormhole. Finite-$N$ ground-state energies are $E_0/N\approx-0.048J$. Schwarzian quantum corrections remove the naive degeneracy of non-supersymmetric near-extremal black holes at very low temperature (Iliesiu and Turiaci 2021), while supersymmetric ones keep an exact degeneracy above a gap (Heydeman, Iliesiu, Turiaci and Zhao 2022).

## 11. Approaches to quantum gravity

General relativity quantised as an effective field theory works far below $M_P$ (Donoghue 1994). It predicts, for example, the quantum correction to Newton's potential, $V=-(Gm_1m_2/r)[1+3G(m_1+m_2)/rc^2+41G\hbar/10\pi r^2c^3]$ (Bjerrum-Bohr, Donoghue and Holstein 2003), whose quantum term is $\sim\ell_P^2/r^2\sim10^{-70}$ at 1 m. Since $G$ has mass dimension $-2$ the theory is non-renormalisable ([Module 22](../22-renormalization-eft/README.md)); pure gravity diverges at two loops (Goroff and Sagnotti 1986). What is missing is an ultraviolet completion and an account of singularities, black-hole interiors and observables without a fixed background.

| Approach | Core idea | Achievements | Open problems (2026) |
|---|---|---|---|
| String theory | Strings and branes; the graviton is a closed-string state | Finite perturbative gravitational scattering (to the orders computed); microstate counts for supersymmetric black holes; AdS/CFT | A vast landscape of vacua and no unique low-energy prediction; de Sitter vacua disputed; no experimental signature |
| Loop quantum gravity | Canonical quantisation in connection variables; spin networks | Discrete area spectrum $8\pi\gamma\ell_P^2\sum_i\sqrt{j_i(j_i+1)}$; $A/4G$ for a fitted Immirzi parameter $\gamma$ ($\approx0.24$ or $0.27$, depending on the counting); bouncing cosmologies | Recovering general relativity at large scales; the dynamics; $\gamma$ fitted, not derived |
| Asymptotic safety | A non-trivial ultraviolet fixed point (Weinberg 1979; Reuter 1998) | Fixed points in many functional-RG truncations; a 2010 argument for a Higgs mass near 126 GeV before its discovery at 125 GeV (Shaposhnikov and Wetterich) | Truncation dependence; Lorentzian signature; unitarity |
| Causal sets | Spacetime as a random discrete partial order | Lorentz-invariant discreteness; a heuristic fluctuating $\Lambda\sim V^{-1/2}$ of the observed size | No complete dynamics; emergence of manifolds |
| Causal dynamical triangulations | Numerical sum over causal simplicial geometries | An extended four-dimensional de Sitter-like phase (Ambjørn, Jurkiewicz and Loll 2004); spectral dimension near 2 at short scales | Continuum limit |
| Others | Hořava–Lifshitz gravity, group field theory, thermodynamic gravity (Jacobson 1995) | Various | Various |

All reproduce Bekenstein–Hawking entropy in some form, several find a short-distance spectral dimension near 2, and none has a confirmed experimental prediction.

**De Sitter space** is hard for all of them. It has no asymptotic boundary for an S-matrix or a holographic dual (dS/CFT proposals are not established). Its finite horizon entropy, $3.3\times10^{122}$ for our universe, suggests a finite-dimensional Hilbert space, in tension with its continuous symmetries. Metastable de Sitter vacua in string theory (KKLT 2003) are disputed, as is the "swampland" conjecture that they cannot exist (Obied, Ooguri, Spodyneiko and Vafa 2018). DESI's 2025 data, combined with the CMB and supernovae, prefer evolving dark energy over a constant $\Lambda$ at 2.8–4.2$\sigma$ depending on the supernova sample: interesting, not conclusive.

## 12. Laboratory windows

### 12.1 Analogue gravity

Unruh (1981) showed that sound in a moving fluid is a field in a curved spacetime. Linearise the continuity and Bernoulli equations of an inviscid, barotropic, irrotational flow ($\mathbf v=\nabla\psi$) about a background and eliminate the density perturbation, $\rho_1=-(\rho_0/c_s^2)(\partial_t+\mathbf v_0\cdot\nabla)\psi_1$. The potential obeys $\partial_\mu(\sqrt{-g}\,g^{\mu\nu}\partial_\nu\psi_1)=0$, the massless wave equation (2.1), in the acoustic metric

$$
ds^2=\frac{\rho_0}{c_s}\Big[c_s^2dt^2-\big(d\mathbf x-\mathbf v_0\,dt\big)^2\Big],
\tag{12.1}
$$

- $\rho_0$, $\mathbf v_0$, $c_s$: background density, flow velocity and sound speed (SI); $\psi_1$: velocity-potential perturbation (m$^2$ s$^{-1}$).

Where the flow passes through the sound speed, upstream-moving sound is swept downstream: a sonic horizon, with surface gravity $\kappa=\lvert d(\lvert v_0\rvert-c_s)/dx\rvert$ for constant $c_s$, and phonons should be emitted at $T=\hbar\kappa/2\pi k_B$. The correspondence is exact at long wavelengths. At short wavelengths the dispersion changes (Bogoliubov phonons, $\omega^2=c_s^2k^2+(\hbar k^2/2m)^2$), a model of the trans-Planckian problem, and the flow obeys fluid dynamics, not Einstein's equations.

Experiments, each a test of the kinematics of Sections 2–4:

- *Water waves.* Weinfurtner, Tedford, Penrice, Unruh and Lawrence (2011) sent long surface waves against a flow over an obstacle (a white-hole horizon) and found that the converted positive- and negative-norm amplitudes followed the thermal law: stimulated, classical mode conversion.
- *Optics.* A pulse in a fibre is a moving horizon for probe light (Philbin et al. 2008); stimulated Hawking emission into negative frequencies was observed by Drori et al. (2019).
- *Bose–Einstein condensates.* Steinhauer's group made a sonic black hole in flowing $^{87}$Rb (Lahav et al. 2010), observed spontaneous Hawking radiation through density correlations between phonons and their interior partners, with evidence of entanglement (Steinhauer 2016), found the correlation spectrum thermal at the temperature set by the surface gravity, about 0.35 nK (Muñoz de Nova et al. 2019), and showed the emission ramping up and then stationary over 97,000 repetitions (Kolobov et al. 2021).
- *Cosmology.* An expanding ring condensate showed phonon redshift and Hubble friction (Eckel et al. 2018); a two-dimensional $^{39}$K condensate simulated curved FRW universes and observed pair production in quantitative agreement with theory (Viermann et al. 2022); matter-wave emission from a condensate with oscillating interactions simulated Unruh radiation (Hu, Feng, Zhang and Chin 2019).

Analogues show that Hawking emission is a robust consequence of horizons plus quantum fluctuations, survives modified dispersion, and comes in entangled pairs. They say nothing about gravitational dynamics, black-hole entropy or information loss.

### 12.2 Can gravity entangle two masses?

Bose et al. (2017) and Marletto and Vedral (2017) proposed to put two masses $m$ each in a superposition of two positions, close enough that gravity gives the four branches different phases,

$$
\phi_{ij}=\frac{Gm^2\tau}{\hbar\,d_{ij}},
\tag{12.2}
$$

- $d_{ij}$: separation in branch $(i,j)$; $\tau$: interaction time.

If $(\phi_{LR}-\phi_{LL})+(\phi_{RL}-\phi_{RR})\ne0$ the masses become entangled. Local operations and classical communication cannot create entanglement ([Module 15](../15-entanglement-theory/README.md)), so if gravity is the only interaction, entanglement shows that gravity is not a classical channel. Whether it shows gravity has quantum degrees of freedom is debated: the effect comes from the Newtonian, non-radiative part of the field, which some argue a theory without gravitons could reproduce (Anastopoulos and Hu 2018; Martín-Martínez and Perche 2023), while others argue causality then requires quantised radiative modes (Danielson, Satishchandran and Wald 2022).

The experimental state (2026): the smallest source mass whose gravity has been measured is about 90 mg (Westphal et al. 2021); a 0.4 mg levitated magnet sensed the attonewton gravitational force of a 2.4 kg source (Fuchs et al. 2024); atom interferometers measured a gravitational Aharonov–Bohm phase from a kilogram source (Overstreet et al. 2022) and the pull of a small source mass on atoms held for up to 70 s (Panda et al. 2024). The heaviest objects in matter-wave interference were molecules above 25 kDa (Fein et al. 2019) until sodium clusters above 170 kDa were reported in 2025 (arXiv:2507.21211). The proposal needs $10^{-14}$ kg $\approx6\times10^{12}$ Da, more than $10^7$ times heavier, delocalised over hundreds of µm for seconds. Gravitationally mediated entanglement has not been demonstrated.

## Worked examples

### Worked example 1: a solar-mass black hole and Sagittarius A*

*For $M_\odot=1.989\times10^{30}$ kg and for Sgr A* ($4.3\times10^6M_\odot$), find $r_s$, $T_H$, $S_{BH}$, the photon-only lifetime, the Page time and the scrambling time.*

$r_s=2GM/c^2=2.954$ km. $T_H=\hbar c^3/8\pi GMk_B=6.17\times10^{-8}$ K, $k_BT_H=5.3\times10^{-12}$ eV; the photon spectrum peaks near $hc/2.82k_BT_H\approx28\,r_s$. $S_{BH}=4\pi GM^2/\hbar c=1.05\times10^{77}$. From (5.4), $\tau=8.41\times10^{-17}\,\text{s}\times(1.989\times10^{30})^3=6.6\times10^{74}$ s $=2.1\times10^{67}$ yr, and with entropy ratio $4/3$ the Page time is $0.568\tau=1.2\times10^{67}$ yr. The scrambling time is $(4GM/c^3)\ln S_{BH}=1.97\times10^{-5}\,\text{s}\times177=3.5$ ms. For Sgr A*: $r_s=1.27\times10^{10}$ m, $T_H=1.4\times10^{-14}$ K, $S_{BH}=1.9\times10^{90}$, $\tau\sim10^{87}$ yr. Both absorb the 2.7 K microwave background: since power scales as $T^4$, the solar-mass hole absorbs more than $10^{30}$ times what it emits.

### Worked example 2: the sonic horizon in a rubidium condensate

*The 2019 Technion experiment found a Hawking temperature of about 0.35 nK in flowing $^{87}$Rb. Find $\kappa$, the typical phonon frequency and wavelength, and compare $\kappa$ with the dispersion scale $c_s/\xi$ for an illustrative sound speed $c_s=0.5$ mm s$^{-1}$.*

$\kappa=2\pi k_BT/\hbar=2\pi(1.381\times10^{-23})(0.35\times10^{-9})/(1.055\times10^{-34})=288\ \text{s}^{-1}$: the flow speed changes by $c_s$ over $c_s/\kappa=1.7$ µm. Typical phonons have $f=k_BT/h=7.3$ Hz and wavelength $2\pi\hbar c_s/k_BT=69$ µm. The healing length $\xi=\hbar/\sqrt2mc_s=1.03$ µm gives $c_s/\xi=480\ \text{s}^{-1}$, so $\kappa\approx0.6\,c_s/\xi$: the horizon is barely wider than the scale where the condensate stops being a continuum. In black-hole language the surface gravity is nearly Planckian, so dispersion matters, and the thermal result tests its robustness. The signal is extracted from correlations between partner phonons on either side of the horizon, not from a thermometer: the condensate itself is at tens of nK.

### Worked example 3: the energy scale of inflation

*Use $A_s=2.10\times10^{-9}$ and $r<0.036$ to bound $H$, $V^{1/4}$ and $\epsilon$.*

From (6.3), $rA_s=2H^2/\pi^2\bar M_P^2$, so $H=\pi\bar M_P\sqrt{rA_s/2}<\pi(2.435\times10^{18}\ \text{GeV})\sqrt{0.036\times2.10\times10^{-9}/2}=4.7\times10^{13}$ GeV. The Friedmann equation $H^2=V/3\bar M_P^2$ gives $V^{1/4}<1.4\times10^{16}$ GeV, near the approximate unification scale of the gauge couplings, and $\epsilon=r/16<2.3\times10^{-3}$. Inflation, if it happened, ran at $10^{-3}$ of the Planck energy or less, where semiclassical gravity is reliable, but $10^{12}$ times above LHC energies. Detecting $r\gtrsim10^{-3}$ would measure $H$ and would be the first observation of the vacuum fluctuations of a quantised gravitational field.

### Worked example 4: phases in the gravitational-entanglement proposal

*With the parameters of Bose et al. (2017), $m=10^{-14}$ kg, centre separation $d=450$ µm, superposition size $\Delta x=250$ µm along the line of centres and $\tau=2.5$ s, find the phases and the entanglement.*

$Gm^2\tau/\hbar=(6.674\times10^{-11})(10^{-28})(2.5)/(1.0546\times10^{-34})=1.58\times10^{-4}$ m. Separations are 450 µm (two branches), 700 µm and 200 µm, so (12.2) gives 0.352, 0.226 and 0.791 rad; relative to the first, the others acquire $\theta_1=-0.126$ and $\theta_2=+0.440$ rad. The state $\tfrac12(\lvert LL\rangle+e^{i\theta_1}\lvert LR\rangle+e^{i\theta_2}\lvert RL\rangle+\lvert RR\rangle)$ has concurrence $2\lvert ad-bc\rvert=\lvert\sin[(\theta_1+\theta_2)/2]\rvert=0.156$ and entanglement entropy 0.037 nats: small but detectable with a witness over many runs. (Bose et al. quote $-0.2$ and $0.7$ rad for their trajectories; the conclusion is unchanged.) The difficulty is everything else: $6\times10^{12}$ Da delocalised over 250 µm for seconds, with every non-gravitational coupling, including the Casimir–Polder force at 200 µm, suppressed below gravity.

## Applications

- **Gravitational waves and black-hole imaging.** Ringdowns test the Kerr geometry and the area theorem (GW250114, 2025); Event Horizon Telescope images of M87* (2019) and Sgr A* (2022) probe the photon sphere that shapes the greybody factors (4.6).
- **Primordial black holes.** Evaporation bounds their abundance below about $10^{14}$ kg from gamma-ray and cosmic-ray data.
- **CMB polarisation.** B-mode searches (BICEP/Keck, the Simons Observatory, the planned LiteBIRD satellite) target the tensor spectrum (6.3).
- **Strongly coupled matter.** Holographic $\eta/s=1/4\pi$ benchmarks the quark–gluon plasma; holographic models describe transport without quasiparticles.
- **Quantum information.** Holographic codes, scrambling and Hayden–Preskill decoding inform error correction and the benchmarking of quantum simulators.
- **Analogue horizons.** Fluid and optical horizons are laboratories for mode conversion at critical points in moving media.

## Computational lab

Each script runs from the repository root in under 20 s and asserts its results.

**`01_cosmological_particle_creation.py`** (about 3 s). Integrates (2.8) for the tanh universe against (2.9) and its sudden and adiabatic limits; evolves Bunch–Davies modes through horizon exit and checks (6.2), the tilt $3-2\nu$ for $m/H=0.3$, and $\lvert\beta_k\rvert^2=1/4k^4\eta^4$.

![Particle creation in the tanh universe; freeze-out of de Sitter fluctuations; squeezing of superhorizon modes](figures/cosmological_particle_creation.png)

Slow expansion suppresses creation exponentially in $k$; sudden expansion only as a power. *Try:* minimal coupling in the tanh model (add $-a''/a$ to the frequency).

**`02_moving_mirror_hawking.py`** (about 1 s). The mirror $p(u)=-\kappa^{-1}\ln(1+e^{-\kappa u})$: flux by point splitting against (4.7), windowed spectra at successive times against the Planck law, and black-hole numbers.

![Moving mirror: flux switching on, time-resolved spectrum approaching the Planck law, Hawking temperature and lifetime against mass](figures/moving_mirror_hawking.png)

The middle panel is what a distant detector would see as a black hole forms: nothing, a transient, then a steady thermal spectrum. *Try:* a mirror that stops accelerating (Problem 6).

**`03_page_curve_and_ryu_takayanagi.py`** (about 1 s). A 14-qubit evaporating black hole scrambled by random circuits against (7.1); the Page time for ratio $4/3$; numerical geodesics in AdS$_3$ and BTZ against (9.2) and the thermal formula; the entanglement plateau.

![Page curve of a scrambling qubit black hole; Page time of a 4D Schwarzschild hole; RT entropy on a circle with the horizon plateau](figures/page_curve_and_rt.png)

The simulation follows Page's curve, not Hawking's line: scrambling plus unitarity suffice. *Try:* reduce the scrambling depth (Problem 9).

**`04_syk_spectrum_and_chaos.py`** (about 15 s). Exact SYK spectra for $N=16$–$24$; Majorana and $\operatorname{Tr}H^2$ checks; the $N\bmod8$ degeneracies; $\langle r\rangle=0.530$, 0.601, 0.671 at $N=16,18,20$ against 0.5307 (GOE), 0.5996 (GUE), 0.6744 (GSE); the spectral form factor; $s_0=0.2324$.

![SYK: density of states at N = 24; spacing-ratio distributions against the surmises; spectral form factor with dip, ramp and plateau](figures/syk_spectrum_and_chaos.png)

*Try:* two-body couplings ($q=2$, free fermions): the statistics become Poissonian and the ramp disappears (Problem 12).

## Common pitfalls

- **"Pairs are created at the horizon and one tunnels out."** A heuristic. Quanta are created by mode conversion over a region of size $\sim r_s$, at wavelengths $\gtrsim r_s$; particle number is not locally defined.
- **Equating the Unruh and Hawking effects.** Both follow from (1.7), but Hawking radiation reaches inertial observers far away and carries energy off; the Unruh bath exists only for accelerated observers.
- **"Black holes are hot."** Astrophysical ones are far colder than the CMB, have negative heat capacity and are growing.
- **Mixing coarse- and fine-grained entropy.** $S_{BH}$ and the radiation's thermal entropy are coarse-grained; the Page curve and islands concern $S(R)$.
- **Overstating islands.** They give a unitary Page curve from the gravitational path integral, not a microscopic mechanism.
- **Reading AdS/CFT as a theory of our universe.** It is precise for asymptotically AdS spacetimes; ours is closer to de Sitter.
- **Taking analogue experiments as tests of quantum gravity.** They test quantum fields on effective metrics.
- **Quoting instantaneous particle numbers during rapid expansion.** Only asymptotic or adiabatic numbers, and $\langle T_{\mu\nu}\rangle_{\rm ren}$, are physical.

## Summary

| Equation | Meaning |
|---|---|
| $ds^2=f\,dt^2-dr^2/f-r^2d\Omega^2$, $r_s=2GM$ (1.6) | Schwarzschild geometry |
| $\kappa=1/4GM$; $ds^2\simeq\kappa^2\rho^2dt^2-d\rho^2$ (1.7) | every horizon looks like Rindler space |
| $p_j=\sum_i(\alpha_{ji}f_i+\beta_{ji}f_i^*)$; $N_j=\sum_i\lvert\beta_{ji}\rvert^2$ (2.4, 2.6) | Bogoliubov transformation; particles from the vacuum |
| $\chi''+[k^2+m^2a^2+(6\xi_c-1)a''/a]\chi=0$ (2.8) | cosmological modes are parametric oscillators |
| $\dot P\propto(\Omega/2\pi)/(e^{2\pi\Omega/a}-1)$ (3.7) | Unruh: accelerated detectors are heated, $T_U=a/2\pi$ |
| $u=-\kappa^{-1}\ln[\kappa C(v_0-v)]$ (4.2) | exponential redshift at a horizon |
| $\lvert\alpha\rvert=e^{\pi\omega/\kappa}\lvert\beta\rvert$; $T_H=\kappa/2\pi=1/8\pi GM$ (4.4, 4.5) | Hawking radiation |
| $\langle T_{uu}\rangle=-\{p,u\}/24\pi$ (4.7) | moving-mirror flux |
| $S_{BH}=A/4G$ (5.2) | Bekenstein–Hawking entropy |
| $\tau=5120\pi G^2M^3$ (5.4) | evaporation time (photons only) |
| $\Delta^2_\phi=(H/2\pi)^2$ (6.2); $r=16\epsilon$ (6.3) | inflationary fluctuations |
| $\langle S\rangle\simeq\ln m-m/2n$ (7.1) | Page curve |
| $\Delta(\Delta-d)=m^2L^2$ (8.2) | AdS/CFT mass–dimension relation |
| $S=\text{Area}/4G$; $c=3L/2G$ (9.1, 9.2) | Ryu–Takayanagi; Brown–Henneaux |
| $S=\min\,\text{ext}[\text{Area}/4G+S_{\rm bulk}]$ (9.3, 9.5) | quantum extremal surfaces and islands |
| $\overline{J^2}=3!J^2/N^3$; $\Delta=1/4$; $s_0=0.2324$ (10.1–10.3) | SYK |
| $ds^2=(\rho_0/c_s)[c_s^2dt^2-(d\mathbf x-\mathbf v_0dt)^2]$ (12.1) | acoustic metric |
| $\phi_{ij}=Gm^2\tau/\hbar d_{ij}$ (12.2) | gravitationally induced phases |

## Further reading

*Textbooks and reviews*

- N. D. Birrell and P. C. W. Davies, *Quantum Fields in Curved Space* (Cambridge University Press, 1982): Chapter 3 (Bogoliubov transformations, cosmological creation) and Chapter 8 (black holes).
- R. M. Wald, *Quantum Field Theory in Curved Spacetime and Black Hole Thermodynamics* (University of Chicago Press, 1994).
- S. M. Carroll, *Spacetime and Geometry* (Addison-Wesley, 2004): Chapters 1–5 for Section 1.
- L. C. B. Crispino, A. Higuchi and G. E. A. Matsas, "The Unruh effect and its applications", Rev. Mod. Phys. 80, 787 (2008), arXiv:0710.5373.
- D. Harlow, "Jerusalem lectures on black holes and quantum information", Rev. Mod. Phys. 88, 015002 (2016), arXiv:1409.1231.
- A. Almheiri, T. Hartman, J. Maldacena, E. Shaghoulian and A. Tajdini, "The entropy of Hawking radiation", Rev. Mod. Phys. 93, 035002 (2021), arXiv:2006.06872.
- M. Rangamani and T. Takayanagi, *Holographic Entanglement Entropy*, Lecture Notes in Physics 931 (Springer, 2017), arXiv:1609.01287.
- D. Baumann, "TASI lectures on inflation", arXiv:0907.5424.
- C. Barceló, S. Liberati and M. Visser, "Analogue gravity", Living Rev. Relativ. 14, 3 (2011), arXiv:gr-qc/0505065.
- G. Sárosi, "AdS$_2$ holography and the SYK model", arXiv:1711.08482.

*Original papers*

- S. W. Hawking, "Particle creation by black holes", Commun. Math. Phys. 43, 199 (1975); J. D. Bekenstein, "Black holes and entropy", Phys. Rev. D 7, 2333 (1973); W. G. Unruh, "Notes on black-hole evaporation", Phys. Rev. D 14, 870 (1976).
- W. G. Unruh, "Experimental black-hole evaporation?", Phys. Rev. Lett. 46, 1351 (1981).
- D. N. Page, "Information in black hole radiation", Phys. Rev. Lett. 71, 3743 (1993), arXiv:hep-th/9306083.
- J. Maldacena, "The large N limit of superconformal field theories and supergravity", Adv. Theor. Math. Phys. 2, 231 (1998), arXiv:hep-th/9711200.
- S. Ryu and T. Takayanagi, "Holographic derivation of entanglement entropy from AdS/CFT", Phys. Rev. Lett. 96, 181602 (2006), arXiv:hep-th/0603001.
- A. Almheiri, X. Dong and D. Harlow, "Bulk locality and quantum error correction in AdS/CFT", JHEP 04 (2015) 163, arXiv:1411.7041.
- G. Penington, "Entanglement wedge reconstruction and the information paradox", JHEP 09 (2020) 002, arXiv:1905.08255; A. Almheiri, N. Engelhardt, D. Marolf and H. Maxfield, JHEP 12 (2019) 063, arXiv:1905.08762.
- J. Maldacena and D. Stanford, "Remarks on the Sachdev–Ye–Kitaev model", Phys. Rev. D 94, 106002 (2016), arXiv:1604.07818.
- P. Saad, S. H. Shenker and D. Stanford, "JT gravity as a matrix integral", arXiv:1903.11115.
- S. Bose et al., "Spin entanglement witness for quantum gravity", Phys. Rev. Lett. 119, 240401 (2017), arXiv:1707.06050.
- J. R. Muñoz de Nova, K. Golubkov, V. I. Kolobov and J. Steinhauer, "Observation of thermal Hawking radiation and its temperature in an analogue black hole", Nature 569, 688 (2019), arXiv:1809.00913.
