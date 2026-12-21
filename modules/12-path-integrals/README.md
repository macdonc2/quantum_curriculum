# Module 12: Path integrals

## Overview

The propagator $K(x_b,T;x_a,0)$, the amplitude to arrive at $x_b$ a time $T$ after starting at $x_a$, has so far been obtained by solving a differential equation or summing over eigenstates. This module computes it a third way: as a sum over every path joining the two points, each weighted by $e^{iS/\hbar}$ with $S$ the classical action of that path. Nothing beyond the Schrödinger equation goes in, and the result is equivalent to it, but the reformulation changes what is easy. The classical limit becomes a stationary-phase evaluation, with classical trajectories playing the part of rays. Potentials enter as phases along paths, which makes the Aharonov–Bohm effect and the phase of an atom interferometer one-line calculations. Continuing to imaginary time turns the oscillating sum into a positive one, identifies the quantum partition function with that of a classical system in one more dimension, makes tunnelling a classical problem in an inverted potential, and gives a Monte Carlo method that works for interacting particles.

For a geophysicist most of the structure is already in hand. Time slicing is Huygens' construction repeated plane by plane; the stationary-phase limit is Fermat's principle; the semiclassical prefactor is geometrical spreading and its phase jumps are the caustic phase shifts of ray theory. The module makes each of these statements exact and marks where it fails.

The last third of the module looks forward. Sections 8 and 9 collect the propagators and Green's functions of the earlier modules into one scheme, add the Feynman (time-ordered) and thermal functions, and introduce functional derivatives and generating functionals with the harmonic oscillator as the only example. A free quantum field is a collection of such oscillators, so these two sections are the single-mode version of the machinery of Modules 19 to 23.

**Prerequisites.** [Module 04](../04-harmonic-oscillator/README.md) (oscillator, coherent and thermal states, the forced oscillator), [Module 07](../07-approximation-methods/README.md) (WKB, tunnelling, asymptotic series), [Module 09](../09-scattering-theory/README.md) (Green's functions, Born series). The free propagator and the resolvent are taken from [Module 01](../01-origins-and-wave-mechanics/README.md) section 8 and [Module 02](../02-formalism/README.md) section 6.5; minimal coupling from [Module 06](../06-central-potentials-hydrogen/README.md) section 9.

**Learning objectives.** After this module you will be able to

- derive the path integral from the evolution operator by time slicing, and say what kind of paths it sums over;
- evaluate it exactly for quadratic Lagrangians (free particle, uniform field, harmonic oscillator), including the phase jumps at caustics;
- obtain the semiclassical (Van Vleck) propagator by stationary phase, compute its prefactor from a Jacobi field, and translate each element into ray theory;
- compute interferometer phases from the action: the Aharonov–Bohm phase, flux quantisation, and the $k g T^2$ phase of an atom gravimeter;
- continue to imaginary time, write the partition function as a sum over closed paths, and use the mapping between quantum mechanics in $d$ dimensions and classical statistical mechanics in $d+1$;
- find the instanton of a double well and derive the tunnel splitting, including its prefactor;
- write and validate a path-integral Monte Carlo code and choose estimators and moves sensibly;
- move between the retarded, advanced, Feynman and thermal Green's functions of the oscillator and relate each to a boundary condition;
- take functional derivatives and use a generating functional to produce correlation functions and the first terms of perturbation theory.

## Bridge from wave physics

| Path-integral statement | Wave-physics counterpart | Status of the correspondence |
|---|---|---|
| Composition law $K(b,a)=\int K(b,c)K(c,a)\,dc$ | Huygens–Fresnel integral from plane to plane | Exact for the paraxial equation (time $\leftrightarrow$ range, Module 01 section 5) |
| Time slicing into $N$ short steps | Split-step Fourier or phase-screen propagation | Same algorithm |
| Phase $S[x]/\hbar$ of a path | Phase $\omega\times$(travel time) along a trial ray | Exact at fixed energy, with $\int p\,dx/\hbar \leftrightarrow \omega\int ds/c$ |
| $\delta S=0$ selects classical trajectories | Fermat's principle selects rays | Exact; at fixed energy it is Maupertuis' principle $\delta\!\int p\,dx=0$ |
| Paths with $S-S_{\rm cl}\lesssim\pi\hbar$ contribute | First Fresnel zone | Exact; same radius $\sqrt{\lambda L_1L_2/(L_1+L_2)}$ |
| Van Vleck prefactor $\lvert\partial^2S/\partial x_b\partial x_a\rvert^{1/2}$ | Geometrical spreading | Exact |
| Morse index: phase $-\pi/2$ per conjugate point | KMAH index: $\pi/2$ per caustic | Exact |
| Sum over classical paths joining two points | Multipathing, triplications | Exact |
| Trace formula: density of states as a sum over periodic orbits | Mode–ray duality by Poisson summation | Exact (Module 07 section 5.6) |
| Euclidean path integral | Green's function of the diffusion equation; Brownian paths | Exact, with diffusivity $\hbar/2m$ |
| Expansion in powers of $V$ | Born series; multiple scattering | Exact (Module 09) |
| Functional derivative $\delta S/\delta x(t)$ | Fréchet derivative of a misfit functional; sensitivity kernel | Same mathematics |

Three places where the map stops.

1. **First order against second order in time.** The composition law needs only the wavefunction on a time slice, because the Schrödinger equation is first order in $t$. The Kirchhoff–Helmholtz integral for the wave equation needs the field and its normal derivative on a surface, and carries an obliquity factor. The plane-to-plane identity is therefore with the paraxial (one-way) equation, not with the full wave equation. At fixed frequency the correspondence is restored for the energy-domain Green's function, and it is there that travel times, Fermat's principle and ray amplitudes map across term by term (Section 3.3).
2. **Dispersion.** A seismic ray is a property of the medium. A quantum "ray" at fixed energy is a classical trajectory of that energy, and a different energy has different rays, because the effective index $\sqrt{E-V(\mathbf x)}$ depends on $E$. In the time domain the stationary paths are selected by the transit time $T$, not by a frequency.
3. **What is summed.** A path-integral amplitude is a probability amplitude for one particle. Interference between paths is observed only as a distribution of single detection events, and it disappears if anything records which path was taken ([Module 14](../14-open-systems-decoherence/README.md)). No such condition exists for a classical wavefield.

The imaginary-time half of the module has a different classical relative. With $t=-i\tau$ the Schrödinger equation becomes a diffusion equation, its Green's function is a sum over Brownian paths with positive weights, and the quantum partition function becomes the configurational partition function of an elastic string. Heat conduction, not wave propagation, is the right intuition there.

## 1. From the evolution operator to a sum over paths

### 1.1 The composition law

For a time-independent Hamiltonian the propagator is the position matrix element of the evolution operator of [Module 02](../02-formalism/README.md),

$$
K(x_b,T;x_a,0)=\langle x_b\vert e^{-i\hat HT/\hbar}\vert x_a\rangle,
\qquad
\psi(x_b,T)=\int K(x_b,T;x_a,0)\,\psi(x_a,0)\,dx_a .
\tag{1.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $K(x_b,T;x_a,0)$ | propagator: amplitude density to be at $x_b$ at time $T$ given a start at $x_a$ at time 0 | $\text{m}^{-1}$ in one dimension ($\text{m}^{-d}$ in $d$) |
| $x_a,\ x_b$ | initial and final positions | m |
| $T$ | elapsed time | s |

Because $e^{-i\hat H(t_1+t_2)/\hbar}=e^{-i\hat Ht_2/\hbar}e^{-i\hat Ht_1/\hbar}$, inserting $\int\lvert x_c\rangle\langle x_c\rvert\,dx_c=\mathbb 1$ between the factors gives

$$
K(x_b,t_1+t_2;x_a,0)=\int K(x_b,t_2;x_c,0)\,K(x_c,t_1;x_a,0)\,dx_c .
\tag{1.2}
$$

**Symbols**

- $x_c$: position at the intermediate time $t_1$ (m), integrated over the whole line.

This is Huygens' principle in the form appropriate to an equation that is first order in time: every point $x_c$ reached at the intermediate time acts as a secondary source, and the secondary amplitudes add. Iterating (1.2) $N-1$ times expresses $K$ over a finite time through $N$ propagators over a short time.

### 1.2 The short-time propagator

Take $\hat H=\hat T+\hat V$ with $\hat T=\hat p^2/2m$ and $\hat V=V(\hat x)$, and divide $T$ into $N$ steps of length $\varepsilon=T/N$. The two parts of $\hat H$ do not commute, but for a short step the error of treating them separately is of higher order. The symmetric (Strang) splitting is

$$
e^{-i(\hat T+\hat V)\varepsilon/\hbar}
  = e^{-i\hat V\varepsilon/2\hbar}\,e^{-i\hat T\varepsilon/\hbar}\,e^{-i\hat V\varepsilon/2\hbar}+O(\varepsilon^3),
\tag{1.3}
$$

**Symbols**

- $\hat T$: kinetic-energy operator (J). It is distinguished from the elapsed time $T$ by its hat.
- $\varepsilon=T/N$: time step (s); $N$: number of steps.

which is verified by expanding both sides to second order; the $O(\varepsilon^3)$ remainder is a combination of the double commutators $[\hat V,[\hat V,\hat T]]$ and $[\hat T,[\hat T,\hat V]]$. Over $N=T/\varepsilon$ steps the accumulated error is $O(\varepsilon^2)$ and vanishes as $N\to\infty$ (the Lie–Trotter product formula; for the class of potentials for which it holds rigorously see Schulman, chapter 1). This is the split-step method of [Module 01](../01-origins-and-wave-mechanics/README.md) section 5 read as an identity.

In (1.3) the potential factors are diagonal in position and the kinetic factor is the free propagator of Module 01, equation (8.2). So

$$
\langle x_{j+1}\vert e^{-i\hat H\varepsilon/\hbar}\vert x_j\rangle
\simeq\sqrt{\frac{m}{2\pi i\hbar\varepsilon}}\;
\exp\left\{\frac{i}{\hbar}\,\varepsilon\left[\frac m2\left(\frac{x_{j+1}-x_j}{\varepsilon}\right)^2-\frac{V(x_j)+V(x_{j+1})}{2}\right]\right\}.
\tag{1.4}
$$

**Symbols**

- $x_j$: position at time $t_j=j\varepsilon$ (m), with $x_0=x_a$ and $x_N=x_b$.
- $\sqrt{1/i}=e^{-i\pi/4}$, as in Module 01.

The square bracket is the Lagrangian $L=\tfrac12m\dot x^2-V$ evaluated on the straight segment from $x_j$ to $x_{j+1}$ (constant velocity $(x_{j+1}-x_j)/\varepsilon$, potential averaged over the two ends), so the exponent is $i/\hbar$ times the action $\varepsilon L$ of that segment.

### 1.3 The path integral

Substituting (1.4) into the $N$-fold form of (1.2):

$$
K(x_b,T;x_a,0)=\lim_{N\to\infty}\left(\frac{m}{2\pi i\hbar\varepsilon}\right)^{N/2}
\int\prod_{j=1}^{N-1}dx_j\;\exp\left\{\frac{i}{\hbar}\sum_{j=0}^{N-1}\varepsilon\,L_j\right\}
\;\equiv\;\int_{x(0)=x_a}^{x(T)=x_b}\mathcal D x(t)\;e^{iS[x]/\hbar},
\tag{1.5}
$$

$$
S[x]=\int_0^T L(x,\dot x)\,dt,\qquad L=\tfrac12m\dot x^2-V(x).
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $L_j$ | the bracket of (1.4): Lagrangian on the $j$th segment | J |
| $S[x]$ | action of the path $x(t)$; a functional, a number assigned to a whole function | J s |
| $\int\mathcal Dx(t)$ | shorthand for the limit of the $(N-1)$-fold integral with its prefactor | chosen so that $K$ has units $\text{m}^{-1}$ |

Each set of intermediate points $(x_1,\dots,x_{N-1})$ defines a broken-line path from $x_a$ to $x_b$, and (1.5) sums $e^{iS/\hbar}$ over all of them. Every path has the same modulus. Paths differ only in phase, and whatever distinguishes one region of path space from another does so through interference.

The symbol $\mathcal Dx$ has no meaning apart from the limit. The prefactor $(m/2\pi i\hbar\varepsilon)^{N/2}$ diverges as $N\to\infty$ and the integrals are conditionally convergent Fresnel integrals, yet the product has a finite limit. In practice the path integral is evaluated in one of three ways: exactly, when the integrals are Gaussian (Section 2); by stationary phase (Section 3); or numerically after continuation to imaginary time, where it becomes a well-defined integral over Brownian paths (Sections 5 and 7).

**What the paths look like.** The kinetic factor in (1.4) is a complex Gaussian in $\Delta x=x_{j+1}-x_j$ with variance $\langle(\Delta x)^2\rangle=i\hbar\varepsilon/m$. The steps that contribute have $\lvert\Delta x\rvert\sim\sqrt{\hbar\varepsilon/m}$, so the "velocity" $\Delta x/\varepsilon\sim\sqrt{\hbar/m\varepsilon}$ diverges as $\varepsilon\to0$. The important paths are continuous but nowhere differentiable, with the $\sqrt{\text{time}}$ scaling of Brownian motion. Two consequences follow.

First, operator ordering is encoded in the time ordering of the slices. Inside the path integral $m\,\Delta x/\varepsilon$ stands for momentum, and the product of momentum and position depends on which is evaluated later:

$$
\left\langle x_{j+1}\,\frac{m(x_{j+1}-x_j)}{\varepsilon}\right\rangle-\left\langle\frac{m(x_{j+1}-x_j)}{\varepsilon}\,x_j\right\rangle
  =\frac m\varepsilon\,\langle(\Delta x)^2\rangle=i\hbar .
$$

**Symbols**

- $\langle\ \cdot\ \rangle$: here, the average over the step $\Delta x=x_{j+1}-x_j$ with the complex Gaussian weight of (1.4), all other slices held fixed; the two terms have units of J s.

The left side is the matrix element of $\hat x\hat p-\hat p\hat x$ (later times stand to the left), so the roughness of the paths is the canonical commutator. Second, a term in $L$ linear in velocity, such as $q\,\dot{\mathbf x}\cdot\mathbf A$, is sensitive at order $\varepsilon$ to where on the segment $\mathbf A$ is evaluated; Section 4 returns to this.

**Many dimensions and phase space.** For $d$ coordinates the prefactor is raised to the power $d$ and $x\to\mathbf x$. If the momentum integral that produced the free kernel is left undone, one obtains the phase-space form $K=\int\mathcal Dx\,\mathcal Dp\,\exp\{(i/\hbar)\int(p\dot x-H)\,dt\}$, with no restriction on $p(t)$; (1.5) follows when $H$ is quadratic in $p$. Applied to a single step, (1.5) gives back the Schrödinger equation (Problem 2), so the two formulations are equivalent.

## 2. Path integrals that can be done exactly

### 2.1 The free particle

With $V=0$ each integral in (1.5) is the convolution of two Fresnel kernels. Completing the square,

$$
\int dx_1\sqrt{\frac{m}{2\pi i\hbar t_2}}\,e^{im(x_2-x_1)^2/2\hbar t_2}\sqrt{\frac{m}{2\pi i\hbar t_1}}\,e^{im(x_1-x_0)^2/2\hbar t_1}
  =\sqrt{\frac{m}{2\pi i\hbar(t_1+t_2)}}\,e^{im(x_2-x_0)^2/2\hbar(t_1+t_2)} .
$$

**Symbols**

- $x_0,x_1,x_2$: initial, intermediate and final positions (m); $t_1,t_2$: durations of the two steps (s).

So the kernels form a semigroup and the $N$-fold product is independent of $N$:

$$
K_0(x_b,T;x_a,0)=\sqrt{\frac{m}{2\pi i\hbar T}}\;\exp\left[\frac{i}{\hbar}\,\frac{m(x_b-x_a)^2}{2T}\right].
\tag{2.1}
$$

**Symbols**

- $K_0$: free-particle propagator ($\text{m}^{-1}$). The exponent is $i/\hbar$ times $S_{\rm cl}=m(x_b-x_a)^2/2T$, the action of the straight-line path.

This is Module 01, equation (8.2), and the semigroup property is the statement that Fresnel diffraction over $L_1$ followed by Fresnel diffraction over $L_2$ is Fresnel diffraction over $L_1+L_2$. The identification is literal. With the dictionary of Module 01 section 5 ($t\to z$, $m/\hbar\to k_0$), (2.1) becomes

$$
K_0\;\longrightarrow\;\sqrt{\frac{k_0}{2\pi i z}}\;\exp\left[\frac{ik_0\,(x_b-x_a)^2}{2z}\right],
$$

**Symbols**

- $z$: propagation distance between the two planes (m); $k_0$: wavenumber of the carrier (rad/m); $x_a,x_b$: transverse coordinates in the first and second plane (m).

which is the kernel of the Huygens–Fresnel integral for the envelope of a paraxial wave in one transverse dimension: the Kirchhoff integral with the outgoing Green's function taken in its far-field form, its phase expanded as $k_0r\simeq k_0[z+(x_b-x_a)^2/2z]$, the carrier $e^{ik_0z}$ removed, and the obliquity factor set to 1. The factor $\sqrt{1/i}$ is the $-\pi/4$ phase of a Huygens secondary source in one transverse dimension ($-\pi/2$ in two).

### 2.2 Quadratic Lagrangians: classical action times a fluctuation factor

Let $L=\tfrac12m\dot x^2-\tfrac12m\omega^2x^2$; the argument holds for any Lagrangian at most quadratic in $x$ and $\dot x$, with time-dependent coefficients. Write every path as the classical path plus a deviation,

$$
x(t)=x_{\rm cl}(t)+y(t),\qquad y(0)=y(T)=0 .
\tag{2.2}
$$

**Symbols**

- $x_{\rm cl}(t)$: the solution of the classical equation of motion with $x_{\rm cl}(0)=x_a$, $x_{\rm cl}(T)=x_b$ (m).
- $y(t)$: deviation of a path from the classical one (m).

Expand the action in $y$. The term linear in $y$ vanishes because $x_{\rm cl}$ makes $S$ stationary, and for a quadratic Lagrangian there are no terms beyond second order, so $S[x]=S[x_{\rm cl}]+S[y]$ exactly. The integral over $x_j$ becomes an integral over $y_j$ with unit Jacobian, and

$$
K(x_b,T;x_a,0)=F(T)\;e^{iS_{\rm cl}(x_b,x_a;T)/\hbar},
\qquad
F(T)=\int_{y(0)=0}^{y(T)=0}\mathcal Dy\;e^{iS[y]/\hbar}.
\tag{2.3}
$$

**Symbols**

- $S_{\rm cl}(x_b,x_a;T)$: action of the classical path, a function of the end points and the time (J s).
- $F(T)$: fluctuation factor, independent of $x_a$ and $x_b$ ($\text{m}^{-1}$).

All the dependence on the end points is in the classical action. For the oscillator $x_{\rm cl}(t)=[x_a\sin\omega(T-t)+x_b\sin\omega t]/\sin\omega T$, and integrating $L$ along it,

$$
S_{\rm cl}=\frac{m\omega}{2\sin\omega T}\left[(x_a^2+x_b^2)\cos\omega T-2x_ax_b\right].
\tag{2.4}
$$

### 2.3 The fluctuation factor of the oscillator

Expand the deviation in the modes that vanish at both ends, $y(t)=\sum_{n\ge1}a_n\sin(n\pi t/T)$. Then

$$
S[y]=\frac{mT}{4}\sum_{n=1}^{\infty}\left[\left(\frac{n\pi}{T}\right)^2-\omega^2\right]a_n^2 .
$$

**Symbols**

- $a_n$: amplitude of the $n$th Fourier sine mode of the deviation (m).

The change of variables from $\{y_j\}$ to $\{a_n\}$ is linear with a Jacobian that does not depend on $\omega$. Each mode contributes a Fresnel integral proportional to $[(n\pi/T)^2-\omega^2]^{-1/2}$, so the ratio to the free case is fixed without evaluating the Jacobian:

$$
\frac{F(T)}{F_0(T)}=\prod_{n=1}^\infty\left[1-\frac{\omega^2T^2}{n^2\pi^2}\right]^{-1/2}=\left(\frac{\sin\omega T}{\omega T}\right)^{-1/2},
$$

by Euler's product for the sine. With $F_0=\sqrt{m/2\pi i\hbar T}$ from (2.1),

$$
F(T)=\sqrt{\frac{m\omega}{2\pi i\hbar\sin\omega T}}\qquad(0<\omega T<\pi).
\tag{2.5}
$$

Equations (2.3) to (2.5) are Mehler's kernel. Three checks: as $\omega\to0$ it reduces to (2.1); it has units $\text{m}^{-1}$; and its trace reproduces the spectrum. Setting $x_a=x_b=x$ in (2.4) gives $S_{\rm cl}=-m\omega x^2\tan(\omega T/2)$, and the Fresnel integral over $x$ yields

$$
\int K(x,T;x,0)\,dx=\frac{1}{2i\sin(\omega T/2)}=\sum_{n=0}^\infty e^{-i(n+\frac12)\omega T},
\tag{2.6}
$$

which is $\operatorname{Tr}e^{-i\hat HT/\hbar}$ with $E_n=(n+\tfrac12)\hbar\omega$. The spectrum of Module 04 has come out of a Gaussian integral over paths.

**Caustics.** At $\omega T=\pi$ the factor (2.5) diverges. Every classical path from $x_a$ arrives at $-x_a$ at that time whatever its initial momentum: the family of trajectories has a focus. Beyond it the $n=1$ mode has a negative coefficient in $S[y]$, and its Fresnel integral changes from $\int e^{+i\lvert c\rvert a^2}da\propto e^{+i\pi/4}$ to $\int e^{-i\lvert c\rvert a^2}da\propto e^{-i\pi/4}$. Each passage through $\omega T=n\pi$ therefore multiplies the propagator by $e^{-i\pi/2}$:

$$
F(T)=\sqrt{\frac{m\omega}{2\pi\hbar\,\lvert\sin\omega T\rvert}}\;e^{-i\pi/4}\,e^{-i\mu\pi/2},
\qquad \mu=\left\lfloor\frac{\omega T}{\pi}\right\rfloor .
\tag{2.7}
$$

**Symbols**

- $\mu$: number of focal times passed (dimensionless integer); $\lfloor\ \rfloor$ is the integer part.

At the focus itself the limit of (2.3) is $K\to e^{-i\pi/2}\,\delta(x_b+x_a)$, an inverted image of the source, and after a full period $K\to e^{-i\pi}\,\delta(x_b-x_a)$: every state returns multiplied by $-1$, which is the zero-point phase $e^{-i\omega T/2}$ at $\omega T=2\pi$. This is the $\pi/2$ phase advance of a wave through a line focus (the Gouy phase; the KMAH index of ray theory), and script 01 exhibits it (Computational lab, panels a and b).

### 2.4 A uniform force

For $L=\tfrac12m\dot z^2-mgz$ the classical path is a parabola, the fluctuation factor is the free one because the term quadratic in $y$ is unchanged, and integrating $L$ along the parabola gives

$$
K=\sqrt{\frac{m}{2\pi i\hbar T}}\;e^{iS_{\rm cl}/\hbar},
\qquad
S_{\rm cl}=\frac{m(z_b-z_a)^2}{2T}-\frac{mg(z_a+z_b)T}{2}-\frac{mg^2T^3}{24}.
\tag{2.8}
$$

**Symbols**

- $z$: height (m), with $z_a$, $z_b$ the initial and final heights; $g$: acceleration of free fall ($\text{m s}^{-2}$).

Script 04 checks (2.8) symbolically. It is the propagator behind the neutron interferometer of Module 01 (Example 4) and the atom gravimeter of Worked example 1.

## 3. Stationary phase and the classical limit

### 3.1 Classical paths as stationary points

The method of stationary phase evaluates $\int g(u)\,e^{if(u)/\hbar}du$ for small $\hbar$ by expanding $f$ to second order about each point $u_0$ where $f'(u_0)=0$; everywhere else the integrand oscillates and cancels. Each stationary point contributes $g(u_0)\sqrt{2\pi i\hbar/f''(u_0)}\,e^{if(u_0)/\hbar}$. In (1.5) the role of $u$ is played by the whole path, and the stationarity condition is

$$
\delta S=0\quad\Longleftrightarrow\quad m\ddot x=-V'(x),\qquad x(0)=x_a,\ x(T)=x_b .
\tag{3.1}
$$

**Symbols**

- $\delta S$: first-order change of the action under a variation $\delta x(t)$ of the path that vanishes at both ends (J s); $V'=dV/dx$ (N).

Hamilton's principle is thus a derived statement: classical trajectories are the paths about which neighbouring paths interfere constructively. Quantum mechanics does not single out one path; it weights all of them equally, and when $S\gg\hbar$ only the neighbourhood of the stationary ones survives the sum. This is the relation of geometrical optics to wave optics, with Fermat's principle in the place of Hamilton's.

"Neighbourhood" has a definite size. Let a free particle go from $x_a$ to $x_b$ through an intermediate point displaced by $y$ from the straight path, after time $t_1$ and with time $t_2$ remaining. From (2.1) the action exceeds the classical value by $\Delta S=\tfrac12my^2(1/t_1+1/t_2)$, and setting $\Delta S=\pi\hbar$ (phase $\pi$, the edge of the first Fresnel zone) gives

$$
r_F=\sqrt{\frac{2\pi\hbar\,t_1t_2}{m\,(t_1+t_2)}}=\sqrt{\frac{\lambda L_1L_2}{L_1+L_2}} .
\tag{3.2}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $r_F$ | Fresnel radius: half-width of the bundle of paths that add in phase | m |
| $t_1,\ t_2$ | times before and after the intermediate point | s |
| $\lambda=h/mv$, $L_i=vt_i$ | de Broglie wavelength and path lengths for a particle of speed $v$ | m |

The second form is the first-Fresnel-zone radius of optics and seismology, without approximation. The integral over the intermediate point is a Fresnel integral whose partial sums trace the Cornu spiral (Computational lab, panel d): the first zone alone gives 1.26 times the full amplitude, and the remainder of the line spirals in to correct it. Numbers: for a caesium atom over the two 0.16 s legs of the gravimeter of Worked example 1, $r_F=\sqrt{\pi\hbar T/m}=15\ \mu\text{m}$; for an electron over two legs of 1 ns, $0.6\ \mu\text{m}$; for a 1 g mass over two legs of 1 s, $6\times10^{-16}$ m. A system behaves classically when everything it interacts with is smooth on the scale of $r_F$.

**Hamilton's principle as Fermat's principle.** Under the same dictionary the phase of a path is an optical path length. For the paraxial equation (5.3) of Module 01, $V/\hbar\to\tfrac12k_0(1-n^2)$, so

$$
\frac{S[x]}{\hbar}\;\longrightarrow\;k_0\int\left[\frac12\left(\frac{dx}{dz}\right)^2+\frac{n^2-1}{2}\right]dz\;\simeq\;k_0\left[\int n\,ds-z\right],
$$

**Symbols**

- $n(x,z)$: refractive index, $c_0/c$ (dimensionless); $ds=\sqrt{1+(dx/dz)^2}\,dz$: element of arc length along the trial ray (m).

where the last step uses $ds\simeq[1+\tfrac12(dx/dz)^2]\,dz$ and $\tfrac12(n^2-1)\simeq n-1$, valid for small ray angles and weak index contrast, the regime in which the paraxial equation itself holds. The phase $S/\hbar$ of a path is $k_0$ times its optical path length in excess of the axial distance $z$, $\delta S=0$ is Fermat's principle for paraxial rays, the sum over paths is the sum over Huygens wavelets of every intermediate plane, and (3.2) is the Fresnel-zone radius because it is the same integral. For the time-dependent Schrödinger equation this correspondence is an identity, not an analogy; what it is not is a correspondence with the full (two-way, second-order) wave equation, for the reason given in the Bridge section.

### 3.2 The semiclassical propagator

Carry the expansion (2.2) to second order for a general potential:

$$
S[x_{\rm cl}+y]=S_{\rm cl}+\frac12\int_0^T\left[m\dot y^2-V''\big(x_{\rm cl}(t)\big)\,y^2\right]dt+O(y^3).
\tag{3.3}
$$

Since the contributing deviations have $y\sim\sqrt{\hbar}$, the cubic term is smaller than the quadratic one by $\sqrt\hbar$ and its first non-vanishing effect is of relative order $\hbar$. Dropping it leaves a quadratic problem with a time-dependent spring constant $V''(x_{\rm cl}(t))$, whose fluctuation factor is found as follows.

In the sliced form the exponent is $(im/2\hbar\varepsilon)\,\mathbf y^{\mathsf T}A\,\mathbf y$ with $\mathbf y=(y_1,\dots,y_{N-1})$ and $A$ tridiagonal, with diagonal entries $2-\varepsilon^2\Omega_j^2$, where $\Omega_j^2=V''(x_{\rm cl}(t_j))/m$, and off-diagonal entries $-1$. The Gaussian integral gives $(2\pi i\hbar\varepsilon/m)^{(N-1)/2}(\det A)^{-1/2}$, and combining with the prefactor of (1.5),

$$
F=\sqrt{\frac{m}{2\pi i\hbar\,\varepsilon\det A}} .
$$

Let $D_k$ be the determinant of the leading $k\times k$ block of $A$. Expanding along the last row, $D_{k+1}=(2-\varepsilon^2\Omega_{k+1}^2)D_k-D_{k-1}$ with $D_0=1$, $D_{-1}=0$. Put $J(t_k)=\varepsilon D_{k-1}$. The recursion is the second-difference form of a differential equation, and in the limit $\varepsilon\to0$

$$
F=\sqrt{\frac{m}{2\pi i\hbar\,J(T)}},\qquad
m\ddot J(t)=-V''\big(x_{\rm cl}(t)\big)\,J(t),\quad J(0)=0,\ \dot J(0)=1 .
\tag{3.4}
$$

**Symbols**

- $J(t)$: Jacobi field (s): the solution of the equation of motion linearised about $x_{\rm cl}$, starting from zero displacement with unit velocity.
- $\Omega_j$: local frequency of small deviations at time $t_j$ (rad/s); imaginary where $V''<0$.

This is the Gel'fand–Yaglom formula: an infinite-dimensional determinant has been reduced to an initial-value problem. For $V=0$, $J=T$; for the oscillator $J=\sin(\omega T)/\omega$, reproducing (2.5).

$J$ has a direct classical meaning. Two trajectories leaving $x_a$ with momenta differing by $\delta p_a$ are separated at time $t$ by $J(t)\,\delta p_a/m$, so $J(T)=m\,\partial x_b/\partial p_a$. Since $p_a=-\partial S_{\rm cl}/\partial x_a$, one has $m/J(T)=-\partial^2S_{\rm cl}/\partial x_b\partial x_a$, and summing over all classical paths that satisfy the boundary conditions,

$$
K_{\rm sc}(x_b,T;x_a,0)=\sum_{\text{classical paths}}
\sqrt{\frac{1}{2\pi i\hbar}\left\lvert\frac{\partial^2S_{\rm cl}}{\partial x_b\,\partial x_a}\right\rvert}\;
\exp\left[\frac{i}{\hbar}S_{\rm cl}-\frac{i\pi}{2}\mu\right].
\tag{3.5}
$$

**Symbols**

- $K_{\rm sc}$: semiclassical (Van Vleck) propagator ($\text{m}^{-1}$).
- $\mu$: Morse index of the path, the number of zeros of $J(t)$ for $0<t<T$ (dimensionless).

In $d$ dimensions the prefactor is $(2\pi i\hbar)^{-d/2}\lvert\det(\partial^2S_{\rm cl}/\partial\mathbf x_b\partial\mathbf x_a)\rvert^{1/2}$, the Van Vleck determinant. The phase $-\mu\pi/2$ arises as in Section 2.3: each time $J$ passes through zero one eigenvalue of the fluctuation operator changes sign.

Every element of (3.5) is in the ray theory of [Module 07](../07-approximation-methods/README.md) section 5. The modulus squared is

$$
\lvert K_{\rm sc}\rvert^2\,dx_b=\frac{1}{2\pi\hbar}\left\lvert\frac{\partial p_a}{\partial x_b}\right\rvert dx_b=\frac{dp_a}{2\pi\hbar} ,
$$

which says that a point source emits all momenta with the uniform density $1/2\pi\hbar$ (the square of $\langle p\vert x\rangle$), and that the density at $x_b$ is whatever classical transport makes of it. That is conservation of flux along a ray tube; $J$ is the geometrical-spreading function, its zeros are caustics, and $\mu$ is the KMAH index. Several classical paths between the same end points are multipathing, and their cross terms are interference fringes.

For quadratic Lagrangians (3.5) is exact. Otherwise it is the leading term of an asymptotic expansion in $\hbar$ (Module 07 section 7), and it fails on a caustic, where $J(T)=0$ and the cubic term of (3.3) must be kept; the uniform approximation there is an Airy function, as at a turning point.

### 3.3 Fixed energy: travel times and Fermat's principle

The retarded Green's function is the one-sided transform of the propagator (Module 02, equation 6.11):

$$
G^R(x_b,x_a;E)=\frac{1}{i\hbar}\int_0^\infty K(x_b,t;x_a,0)\,e^{i(E+i\epsilon)t/\hbar}\,dt .
\tag{3.6}
$$

**Symbols**

- $G^R(x_b,x_a;E)$: retarded energy-domain Green's function ($\text{J}^{-1}\,\text{m}^{-1}$); $\epsilon\to0^+$ (J).

Insert (3.5) and do the time integral by stationary phase. The phase $S_{\rm cl}(x_b,x_a;t)+Et$ is stationary where $\partial S_{\rm cl}/\partial t=-E$; since $\partial S_{\rm cl}/\partial t$ is minus the energy of the classical path, the integral selects the trajectories of energy $E$, and the phase becomes the abbreviated action

$$
W(x_b,x_a;E)=S_{\rm cl}+Et=\int_{x_a}^{x_b}p\,dx,\qquad p(x)=\sqrt{2m\,(E-V(x))} .
$$

**Symbols**

- $W(x_b,x_a;E)$: abbreviated action (J s), written here for $x_b>x_a$ and a path without turning points; $p(x)$: local classical momentum at energy $E$ (kg m/s).

In one dimension the result (Problem 6) is

$$
G^R_{\rm sc}(x_b,x_a;E)=\frac{1}{i\hbar\sqrt{v(x_a)\,v(x_b)}}\;\exp\left[\frac{i}{\hbar}\int_{x_<}^{x_>}p\,dx\right],
\tag{3.7}
$$

**Symbols**

- $G^R_{\rm sc}$: semiclassical retarded Green's function ($\text{J}^{-1}\,\text{m}^{-1}$); $v(x)=p(x)/m$: local classical speed (m/s); $x_<,x_>$: the smaller and larger of $x_a,x_b$ (m).

which is exact for a free particle (Module 01, equation 8.8) and is the WKB Green's function in general. Equation (3.7) is the ray-theoretical Green's function of a Helmholtz equation with phase $\int k\,ds$, $k=p/\hbar$, and amplitude fixed by flux conservation. The stationarity condition that selects its paths, $\delta\!\int p\,ds=0$ at fixed $E$, is Maupertuis' principle, and it is Fermat's principle $\delta\!\int ds/c=0$ with $1/c\to p(\mathbf x)/E$. The time-domain principle (3.1) and the fixed-energy principle are related by the same stationary-phase step that relates a seismogram to its spectrum.

### 3.4 Sums over periodic orbits

Taking the trace of (3.6), the stationary points are closed orbits, and the density of states becomes a smooth part plus an oscillating sum over classical periodic orbits (Gutzwiller's trace formula). For the oscillator this is exact and elementary. Poisson summation of the spectrum gives

$$
\rho(E)=\sum_{n=0}^\infty\delta\big(E-(n+\tfrac12)\hbar\omega\big)
  =\frac{1}{\hbar\omega}\sum_{k=-\infty}^{\infty}(-1)^k\exp\left(\frac{i}{\hbar}\,k\,\frac{2\pi E}{\omega}\right)\qquad(E>0).
\tag{3.8}
$$

**Symbols**

- $\rho(E)$: density of states ($\text{J}^{-1}$); $k$: number of repetitions of the periodic orbit.

The $k=0$ term, $1/\hbar\omega$, is the phase-space (Weyl) estimate. The term $k$ carries the action $k\oint p\,dx=2\pi kE/\omega$ of $k$ circuits and a phase $(-1)^k=e^{-i\mu\pi/2}$ with $\mu=2k$, two turning points per circuit. Equation (3.8) is the quantum counterpart of rewriting a sum over normal modes as a sum over ray arrivals (Module 07 section 5.6). For chaotic systems, where no quantisation rule of the Bohr–Sommerfeld kind exists, the periodic-orbit sum is the only semiclassical route to the spectrum.

## 4. Potentials as phases: the Aharonov–Bohm effect

### 4.1 The path integral with electromagnetic potentials

The Lagrangian of a charge $q$ in potentials $(\phi,\mathbf A)$ is $L=\tfrac12m\dot{\mathbf x}^2+q\,\dot{\mathbf x}\cdot\mathbf A-q\phi$; its Hamiltonian is the minimal-coupling one of [Module 06](../06-central-potentials-hydrogen/README.md) section 9. Each path therefore acquires, in addition to its kinetic phase, the factor

$$
\exp\left[\frac{iq}{\hbar}\int_{\rm path}\left(\mathbf A\cdot d\mathbf x-\phi\,dt\right)\right].
\tag{4.1}
$$

**Symbols**

- $q$: charge (C); $\mathbf A$: vector potential (T m); $\phi$: scalar potential (V).

In the sliced form $\mathbf A$ must be evaluated at the midpoint of each segment, $\mathbf A(\tfrac12(\mathbf x_j+\mathbf x_{j+1}))$. Because $\lvert\Delta\mathbf x\rvert^2\sim\hbar\varepsilon/m$, moving the evaluation point along the segment changes the exponent at order $\varepsilon$, which is the order that is kept; the midpoint rule is the one that reproduces the Hermitian ordering $(\hat{\mathbf p}-q\mathbf A)^2/2m$ (Schulman, chapters 4 and 5).

Under a gauge transformation $\mathbf A\to\mathbf A+\nabla\chi$, $\phi\to\phi-\partial_t\chi$, the integrand of (4.1) changes by the total differential $d\chi$, so every path from $a$ to $b$ acquires the same factor:

$$
K(\mathbf x_b,t_b;\mathbf x_a,t_a)\;\to\;e^{iq\chi(\mathbf x_b,t_b)/\hbar}\,K(\mathbf x_b,t_b;\mathbf x_a,t_a)\,e^{-iq\chi(\mathbf x_a,t_a)/\hbar} .
\tag{4.2}
$$

**Symbols**

- $\chi(\mathbf x,t)$: gauge function (T $\text{m}^2$).

This is the transformation $\psi\to e^{iq\chi/\hbar}\psi$ of Module 06, equation (9.3). Relative phases between paths with common end points are gauge invariant.

### 4.2 Two classes of paths

Let a long solenoid carry flux $\Phi$, with the particle excluded from its interior. Outside, $\mathbf B=0$ but $\mathbf A\ne0$. Two paths from $a$ to $b$ that pass on opposite sides differ in phase by

$$
\Delta\varphi_{AB}=\frac{q}{\hbar}\left[\int_{\rm path\,1}-\int_{\rm path\,2}\right]\mathbf A\cdot d\mathbf x=\frac q\hbar\oint\mathbf A\cdot d\mathbf x=\frac{q\Phi}{\hbar} .
\tag{4.3}
$$

**Symbols**

- $\Delta\varphi_{AB}$: Aharonov–Bohm phase (rad); $\Phi$: enclosed magnetic flux (Wb).

Two paths on the same side differ by a loop enclosing no flux, and acquire no relative phase. In the field-free region the factor (4.1) therefore depends only on how many times a path winds round the solenoid, and the propagator decomposes as

$$
K=\sum_{n=-\infty}^{\infty}e^{inq\Phi/\hbar}\,K_n ,
\tag{4.4}
$$

**Symbols**

- $K_n$: the sum over paths of winding number $n$ about the solenoid, computed with $\Phi=0$ ($\text{m}^{-2}$ in the plane); an overall gauge-dependent phase common to all $n$ is omitted.

The flux enters only through $e^{iq\Phi/\hbar}$, so every observable is periodic in $\Phi$ with period $h/\lvert q\rvert$. The magnetic field acts on nothing the particle touches, the classical paths are unchanged because the Lorentz force vanishes on them, and yet the interference between classes of paths shifts. In a two-slit pattern the fringes move under a fixed envelope (Computational lab, script 04), which distinguishes the effect from a deflection. The statement that survives every choice of gauge is that the particle is sensitive to the holonomy $\exp[(iq/\hbar)\oint\mathbf A\cdot d\mathbf x]$ of the loop formed by the two paths, and to nothing else about $\mathbf A$.

The $\phi\,dt$ term of (4.1) gives the electric counterpart: two paths held at different potentials for a time acquire a relative phase $-(q/\hbar)\int\Delta\phi\,dt$. More generally any potential energy $U$ contributes $-(1/\hbar)\int U\,dt$ along a path whether or not it exerts a force. For gravity, $U=mgz$ gives the neutron-interferometer phase of Module 01 and the gravimeter phase of Worked example 1. In 2022 Overstreet and co-workers measured, in a rubidium atom interferometer, the phase caused by a kilogram-scale source mass placed near one arm, and separated the part due to the difference in gravitational potential between the arms from the part due to their deflection. The authors describe this as a gravitational analogue of the Aharonov–Bohm effect. The analogy is looser than the name suggests: the atoms are not in a field-free region, the source mass does exert a force on them, and the potential-difference phase is isolated by subtracting the calculated effect of the deflection, so the experiment is better read as a test of the rule "phase $=-(1/\hbar)\int U\,dt$ along each arm" than as a topological effect.

### 4.3 Flux quantisation and the SQUID

In a superconductor the electrons condense into pairs described by a single macroscopic wavefunction $\Psi=\lvert\Psi\rvert e^{i\theta}$ of charge $q=-2e$ ([Module 25](../25-many-body/README.md)). Deep inside a thick superconducting ring the current vanishes, which requires $\hbar\nabla\theta=q\mathbf A$ there. Integrating round the ring and requiring $\Psi$ to be single valued, $\oint\nabla\theta\cdot d\mathbf l=2\pi n$,

$$
\Phi=n\,\Phi_s,\qquad \Phi_s=\frac{h}{2e}=2.0678\times10^{-15}\ \text{Wb}.
\tag{4.5}
$$

**Symbols**

- $\Phi_s$: superconducting flux quantum (Wb). Module 06 wrote $\Phi_0=h/\lvert q\rvert$ for a single charge; this is the same quantity with $\lvert q\rvert=2e$, half of $h/e=4.1357\times10^{-15}$ Wb.
- $\theta$: phase of the pair wavefunction (rad); $n$: integer.

This is (4.3) with the requirement that the Aharonov–Bohm phase of a pair carried once round the ring be a multiple of $2\pi$. The factor 2 in the measured quantum (Deaver and Fairbank; Doll and Näbauer, 1961) was the first direct evidence of pairing.

Interrupt the ring with two weak links (Josephson junctions), each carrying a supercurrent $I_0\sin\delta_i$ that depends on the gauge-invariant phase difference $\delta_i$ across it. The two junctions are the two slits; the single-valuedness condition becomes $\delta_1-\delta_2=2\pi\Phi/\Phi_s$ (mod $2\pi$), and maximising $I_0(\sin\delta_1+\sin\delta_2)$ subject to it gives the largest supercurrent the device can carry,

$$
I_c(\Phi)=2I_0\left\lvert\cos\frac{\pi\Phi}{\Phi_s}\right\rvert .
\tag{4.6}
$$

**Symbols**

- $I_0$: critical current of each junction (A); $\delta_i$: phase difference across junction $i$ (rad); $I_c$: critical current of the two-junction loop (A), for negligible loop inductance.

A dc SQUID is this two-path interferometer for Cooper pairs, read out as a voltage periodic in the applied flux. Numbers are in the Applications section.

## 5. Imaginary time

### 5.1 The Euclidean path integral and the Feynman–Kac formula

Evaluate the evolution operator at an imaginary time, $t=-i\tau$ with $\tau>0$. The operator $e^{-\hat H\tau/\hbar}$ is real and damps each eigenstate by $e^{-E_n\tau/\hbar}$. Repeating Section 1 with $\varepsilon\to-i\varepsilon$, the short-time kernel becomes a real Gaussian and

$$
K_E(x_b,x_a;\tau)\equiv\langle x_b\vert e^{-\hat H\tau/\hbar}\vert x_a\rangle
  =\int_{x(0)=x_a}^{x(\tau)=x_b}\mathcal Dx\;e^{-S_E[x]/\hbar},
\qquad
S_E[x]=\int_0^\tau\left[\frac m2\left(\frac{dx}{d\tau'}\right)^2+V(x)\right]d\tau' .
\tag{5.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\tau$ | imaginary time, $t=-i\tau$ | s |
| $K_E$ | Euclidean propagator | $\text{m}^{-1}$ |
| $S_E[x]$ | Euclidean action; note the sign of $V$ | J s |

The sign follows from $iS=i\int(\tfrac12m\dot x^2-V)\,dt$ with $dt=-i\,d\tau$ and $\dot x^2=-(dx/d\tau)^2$. The name "Euclidean" comes from field theory, where the same substitution turns the Minkowski interval into a Euclidean one. $K_E$ obeys

$$
\frac{\partial K_E}{\partial\tau}=\frac{\hbar}{2m}\frac{\partial^2K_E}{\partial x_b^2}-\frac{V(x_b)}{\hbar}K_E ,
\tag{5.2}
$$

a diffusion equation with diffusivity $\hbar/2m$ ($5.8\times10^{-5}\ \text{m}^2/\text{s}$ for an electron, $3.2\times10^{-8}\ \text{m}^2/\text{s}$ for a proton) and a position-dependent absorption rate $V/\hbar$. The weights in (5.1) are positive. The kinetic part of $e^{-S_E/\hbar}$ is the Wiener measure of Brownian motion, a genuine probability measure on continuous paths, and (5.1) can be written as an expectation over Brownian paths pinned at both ends,

$$
K_E(x_b,x_a;\tau)=K_E^{(0)}(x_b,x_a;\tau)\;\left\langle\exp\left[-\frac1\hbar\int_0^\tau V\big(x(\tau')\big)\,d\tau'\right]\right\rangle_{\rm bridge},
\tag{5.3}
$$

**Symbols**

- $K_E^{(0)}=\sqrt{m/2\pi\hbar\tau}\,\exp[-m(x_b-x_a)^2/2\hbar\tau]$: free Euclidean kernel, the heat kernel ($\text{m}^{-1}$).
- $\langle\ \rangle_{\rm bridge}$: average over Brownian paths from $x_a$ to $x_b$ in time $\tau$ with $\langle(\Delta x)^2\rangle=\hbar\,\Delta\tau/m$.

which is the Feynman–Kac formula. Unlike the real-time integral it is mathematically unproblematic, and it can be sampled.

The spectral representation becomes a sum of decaying exponentials,

$$
K_E(x_b,x_a;\tau)=\sum_n\varphi_n(x_b)\,\varphi_n^*(x_a)\,e^{-E_n\tau/\hbar}
\;\xrightarrow[\tau\to\infty]{}\;\varphi_0(x_b)\,\varphi_0^*(x_a)\,e^{-E_0\tau/\hbar},
\tag{5.4}
$$

so long imaginary-time evolution projects onto the ground state: $E_0=-\lim(\hbar/\tau)\ln K_E$ and $\lvert\varphi_0(x)\rvert^2\propto K_E(x,x;\tau)$. Here $\varphi_n$ and $E_n$ are the eigenfunctions and energies of $\hat H$, as in Module 01, equation (8.9).

### 5.2 The partition function

At temperature $T_{\rm th}$ the canonical density operator is $e^{-\beta\hat H}/Z$ with $\beta=1/k_BT_{\rm th}$. This is the Euclidean evolution operator for the imaginary time $\tau=\beta\hbar$, so

$$
Z=\operatorname{Tr}e^{-\beta\hat H}=\int dx\,K_E(x,x;\beta\hbar)=\oint_{x(\beta\hbar)=x(0)}\mathcal Dx\;e^{-S_E[x]/\hbar} .
\tag{5.5}
$$

**Symbols**

- $T_{\rm th}$: temperature (K), written with a subscript in this module because $T$ is an elapsed time; $\beta=1/k_BT_{\rm th}$ ($\text{J}^{-1}$).
- $Z$: partition function (dimensionless); $\oint$: sum over paths that close after imaginary time $\beta\hbar$, including the integral over the starting point.

The thermal time $\beta\hbar$ is 25 fs at 300 K and 7.6 ps at 1 K. For the oscillator, continuing (2.3) to (2.5) gives $K_E=\sqrt{m\omega/2\pi\hbar\sinh\omega\tau}\,\exp\{-(m\omega/2\hbar\sinh\omega\tau)[(x_a^2+x_b^2)\cosh\omega\tau-2x_ax_b]\}$, and the Gaussian integral over $x_a=x_b$ yields $Z=1/[2\sinh(\beta\hbar\omega/2)]=e^{-\beta\hbar\omega/2}/(1-e^{-\beta\hbar\omega})$, the normalisation of the thermal state in Module 04, equation (7.1), with the zero-point factor included. The hyperbolic sine has no zeros: there are no caustics in imaginary time.

### 5.3 Quantum mechanics in $d$ dimensions is classical statistical mechanics in $d+1$

Write (5.5) in sliced form with $P$ slices, $\varepsilon=\beta\hbar/P$, and factor $\beta$ out of the exponent:

$$
Z_P=\left(\frac{mP}{2\pi\beta\hbar^2}\right)^{P/2}\int\prod_{j=1}^Pdx_j\;
\exp\left\{-\beta\sum_{j=1}^P\left[\frac{\kappa_P}{2}\,(x_{j+1}-x_j)^2+\frac{V(x_j)}{P}\right]\right\},
\qquad \kappa_P=\frac{mP}{\beta^2\hbar^2},\quad x_{P+1}\equiv x_1 .
\tag{5.6}
$$

**Symbols**

- $P$: number of imaginary-time slices ("beads"); $x_j$: position on slice $j$ (m).
- $\kappa_P$: spring constant between neighbouring beads (N/m).

This is exactly the classical configurational partition function, at the physical temperature, of a closed chain of $P$ beads joined by harmonic springs, each bead feeling $V/P$. One quantum particle is isomorphic to a classical ring polymer (Chandler and Wolynes, 1981). The polymer is a picture of the particle's thermal delocalisation: for $V=0$ its radius of gyration is $\sqrt{\beta\hbar^2/12m}=\Lambda/\sqrt{24\pi}$, with $\Lambda=h/\sqrt{2\pi mk_BT_{\rm th}}$ the thermal de Broglie wavelength. At high temperature the springs stiffen ($\kappa_P\propto T_{\rm th}^2$), the ring shrinks to a point, and (5.6) reduces to the classical $\int dx\,e^{-\beta V}/\Lambda$.

There is a second, more general reading. Regard $\tau$ as an extra spatial coordinate and $S_E[x]$ as the energy of a classical elastic string $x(\tau)$ of length $\beta\hbar$ lying in the potential $V$. Then (5.5) is the classical partition function of the string, with $\hbar$ in the place of the classical thermal energy:

| Quantum system, $d$ dimensions | Classical system, $d+1$ dimensions |
|---|---|
| imaginary time $\tau$ | extra spatial coordinate |
| $\hbar$ | thermal energy $k_BT_{\rm cl}$ of the classical system |
| Euclidean action $S_E$ | configurational energy |
| inverse temperature: $\beta\hbar$ | length in the extra direction (periodic) |
| $e^{-\varepsilon\hat H/\hbar}$ | transfer matrix |
| ground-state energy $E_0$ | free energy per unit length |
| gap $(E_1-E_0)/\hbar$ | inverse correlation length along $\tau$ |
| zero-point fluctuations | thermal fluctuations |
| tunnelling event (instanton) | domain wall (kink) |

For example, the two lowest states of a double well map onto a one-dimensional Ising chain, whose correlation length is finite at any temperature; correspondingly, tunnelling always restores the reflection symmetry of the quantum ground state. For a quantum field in $d$ space dimensions the same construction gives a classical statistical field theory in $d+1$, at zero temperature if the extra dimension is infinite and at temperature $T_{\rm th}$ if it is a circle of circumference $\beta\hbar$. Lattice gauge theory ([Module 23](../23-gauge-theories/README.md)), the theory of quantum phase transitions ([Module 25](../25-many-body/README.md)) and the common language of renormalisation in particle and statistical physics ([Module 22](../22-renormalization-eft/README.md)) all rest on this identity.

### 5.4 The sliced oscillator and Matsubara frequencies

For the oscillator (5.6) is Gaussian at every $P$ and is diagonalised by a discrete Fourier transform along the ring. The modes are independent Gaussian variables, and summing their variances gives

$$
\langle x^2\rangle_P=\frac{1}{\beta m}\sum_{k=0}^{P-1}\frac{1}{\omega^2+\omega_k^2},
\qquad \omega_k=\frac{2P}{\beta\hbar}\sin\frac{\pi k}{P}
\;\xrightarrow[P\to\infty]{}\;\nu_k=\frac{2\pi k}{\beta\hbar},\quad k=0,\pm1,\pm2,\dots
\tag{5.7}
$$

**Symbols**

- $\omega_k$: frequency of the $k$th normal mode of the free ring polymer (rad/s).
- $\nu_k$: bosonic Matsubara frequencies (rad/s), the Fourier frequencies of functions periodic in $\tau$ with period $\beta\hbar$.

The $k=0$ term is the classical equipartition value $k_BT_{\rm th}/m\omega^2$; it is the whole answer for $P=1$. The remaining terms are the quantum correction, and $\sum_{k\in\mathbb Z}(\omega^2+\nu_k^2)^{-1}=(\beta\hbar/2\omega)\coth(\beta\hbar\omega/2)$ recovers $\langle x^2\rangle=(\hbar/2m\omega)\coth(\beta\hbar\omega/2)$ of Module 04, equation (7.3). The number of slices needed for convergence is set by $\beta\hbar\omega$ (Computational lab, script 02).

The same mode decomposition gives the correlation function of positions at different imaginary times, which for any system has the spectral form

$$
\langle x(\tau)\,x(0)\rangle_\beta=\frac1Z\operatorname{Tr}\left[e^{-(\beta\hbar-\tau)\hat H/\hbar}\,\hat x\,e^{-\tau\hat H/\hbar}\,\hat x\right]
\;\xrightarrow[\beta\to\infty]{}\;\sum_n\lvert\langle n\vert\hat x\vert0\rangle\rvert^2\,e^{-(E_n-E_0)\tau/\hbar},
\tag{5.8}
$$

**Symbols**

- $\langle x(\tau)\,x(0)\rangle_\beta$: imaginary-time position correlation function at inverse temperature $\beta$ ($\text{m}^2$); in the path integral it is the average of $x(\tau)x(0)$ over closed paths with weight $e^{-S_E/\hbar}$.
- $\lvert n\rangle$, $E_n$: eigenstates and energies of $\hat H$ ($\lvert0\rangle$ the ground state).

The first form is valid for $0\le\tau\le\beta\hbar$. Its decay at large $\tau$ measures the gap to the lowest state connected to the ground state by $\hat x$. Hadron masses are extracted from lattice QCD in this way, and so is the tunnel splitting in script 02.

## 6. Instantons and the tunnel splitting of the double well

### 6.1 Tunnelling as classical motion in the inverted potential

Take the symmetric double well

$$
V(x)=\frac{m\omega^2}{8a^2}\,(x^2-a^2)^2 ,
\tag{6.1}
$$

**Symbols**

- $\pm a$: positions of the minima (m); $\omega$: angular frequency of small oscillations about either minimum (rad/s), since $V''(\pm a)=m\omega^2$. The barrier height is $V_0=V(0)=m\omega^2a^2/8$ (J).

[Module 03](../03-one-dimensional-systems/README.md) section 7 showed that the lowest levels form a doublet split by a small $\Delta E$, and Module 07 estimated it by WKB. The path integral gives the asymptotically exact result, prefactor included, by a method that carries over to field theory.

Consider the Euclidean propagator between the minima over a long imaginary time $\mathcal T$. By (5.4), keeping the doublet (even $\varphi_0$, odd $\varphi_1$, each $1/\sqrt2$ times an oscillator ground state in each well),

$$
K_E(\pm a,a;\mathcal T)\simeq\frac12\sqrt{\frac{m\omega}{\pi\hbar}}\left[e^{-E_0\mathcal T/\hbar}\pm e^{-E_1\mathcal T/\hbar}\right].
\tag{6.2}
$$

**Symbols**

- $\mathcal T$: total imaginary time (s), with $\omega\mathcal T\gg1$; $E_0,E_1$: energies of the even and odd members of the lowest doublet (J).

Now evaluate the left side from (5.1). The integrand $e^{-S_E/\hbar}$ is real and positive, so for $S_E\gg\hbar$ the integral is dominated by the neighbourhoods of the minima of $S_E$ (Laplace's method, the real counterpart of stationary phase). Stationarity of $S_E$ gives

$$
m\,\frac{d^2x}{d\tau^2}=+V'(x) ,
$$

Newton's equation in the potential $-V$. The two wells are now two hilltops of equal height. One solution is to sit on a hilltop, $x=a$, with $S_E=0$; Gaussian fluctuations about it give the oscillator result $\sqrt{m\omega/\pi\hbar}\,e^{-\omega\mathcal T/2}$. For the amplitude from $-a$ to $a$ a solution is needed that leaves one hilltop in the distant past and reaches the other in the distant future. Its conserved "energy" $\tfrac12m(dx/d\tau)^2-V$ is zero, so $dx/d\tau=\sqrt{2V/m}=(\omega/2a)(a^2-x^2)$, and

$$
\bar x(\tau)=a\tanh\frac{\omega(\tau-\tau_0)}{2},
\qquad
S_0\equiv S_E[\bar x]=\int_{-a}^{a}\sqrt{2mV(x)}\,dx=\frac23\,m\omega a^2=\frac{16V_0}{3\omega} .
\tag{6.3}
$$

**Symbols**

- $\bar x(\tau)$: the instanton (m); $\tau_0$: its centre (s), arbitrary.
- $S_0$: instanton action (J s).

The transition occupies an imaginary-time interval of order $2/\omega$ however long $\mathcal T$ is: it is localised in time, hence the name. It is not a trajectory the particle follows in real time; it is the dominant configuration of a Euclidean sum. Its action is the WKB barrier integral $\hbar\gamma$ of Module 07 evaluated at the bottom of the wells.

### 6.2 The dilute instanton gas

A path that crosses once is not the only near-stationary configuration. A chain of $n$ alternating instantons and anti-instantons centred at $\tau_1<\tau_2<\dots<\tau_n$, far apart compared with $1/\omega$, has action $nS_0$ up to exponentially small corrections. Its fluctuation factor is the oscillator one, corrected by a factor $K$ for each crossing (computed below), and the centres can be anywhere, which gives $\int d\tau_1\cdots d\tau_n=\mathcal T^n/n!$. A path from $a$ back to $a$ has $n$ even, and from $-a$ to $a$ odd:

$$
K_E(\pm a,a;\mathcal T)=\sqrt{\frac{m\omega}{\pi\hbar}}\,e^{-\omega\mathcal T/2}\sum_{n\ {\rm even/odd}}\frac{\left(K\mathcal T e^{-S_0/\hbar}\right)^n}{n!}
  =\sqrt{\frac{m\omega}{\pi\hbar}}\,e^{-\omega\mathcal T/2}\;\frac12\left[e^{K\mathcal Te^{-S_0/\hbar}}\pm e^{-K\mathcal Te^{-S_0/\hbar}}\right].
\tag{6.4}
$$

**Symbols**

- $K$: one-instanton fluctuation prefactor ($\text{s}^{-1}$), not to be confused with the propagator.

Comparing with (6.2) term by term,

$$
E_{0,1}=\frac{\hbar\omega}{2}\mp\hbar K\,e^{-S_0/\hbar},\qquad \Delta E=E_1-E_0=2\hbar K\,e^{-S_0/\hbar} .
\tag{6.5}
$$

The even state is the lower one. Although each instanton is rare, the sum over any number of them exponentiates, and that is how an exponentially small energy shift arises. In a closed path of length $\beta\hbar$ the instantons form an ideal gas of density $Ke^{-S_0/\hbar}=\Delta E/2\hbar$ per unit imaginary time; the mean number is $(\beta\Delta E/2)\tanh(\beta\Delta E/2)$, as sampled in script 02. The gas is dilute, and the calculation consistent, when the spacing $2\hbar/\Delta E$ is much greater than the width $2/\omega$, that is, when $S_0\gg\hbar$.

### 6.3 The prefactor

Expanding about one instanton, $S_E=S_0+\tfrac12m\int y\,[-\partial_\tau^2+W(\tau)]\,y\,d\tau$ with $W=V''(\bar x)/m=\omega^2[1-\tfrac32\operatorname{sech}^2\tfrac12\omega(\tau-\tau_0)]$, against $-\partial_\tau^2+\omega^2$ for the constant path. The ratio of the two Gaussian integrals would be the inverse square root of the ratio of determinants, except that the instanton operator has an eigenvalue zero. Differentiating the equation of motion with respect to $\tau_0$ shows that $d\bar x/d\tau$ is annihilated by $-\partial_\tau^2+W$: shifting the instanton costs no action. The integral over that one direction is not Gaussian, and is done exactly by trading the mode amplitude $c_0$ for $\tau_0$. With the normalised mode $y_0=\sqrt{m/S_0}\,d\bar x/d\tau$ (using $\int m(d\bar x/d\tau)^2d\tau=S_0$), $dc_0=\sqrt{S_0/m}\,d\tau_0$, and since each Gaussian mode integral carries the measure $\sqrt{m/2\pi\hbar}\,dc$, the zero mode supplies $\sqrt{S_0/2\pi\hbar}\,d\tau_0$. The $d\tau_0$ is the integral over the centre already counted in (6.4). Hence

$$
K=\sqrt{\frac{S_0}{2\pi\hbar}}\;\left[\frac{\det{}'\left(-\partial_\tau^2+W\right)}{\det\left(-\partial_\tau^2+\omega^2\right)}\right]^{-1/2},
\tag{6.6}
$$

**Symbols**

- $W(\tau)$: curvature of the potential along the instanton divided by $m$ ($\text{s}^{-2}$).
- $\det{}'$: determinant with the zero eigenvalue omitted; the ratio has units $\text{s}^{2}$.

The determinants follow from the Gel'fand–Yaglom formula (3.4) in its Euclidean form, $\ddot J=WJ$. Let $y_0\to Ae^{-\omega\lvert\tau-\tau_0\rvert}$ far from the centre. On the interval $[-\mathcal T/2,\mathcal T/2]$ the solution that starts from zero with unit slope reaches $1/\omega$ at the far end, against $\sinh(\omega\mathcal T)/\omega\simeq e^{\omega\mathcal T}/2\omega$ for the oscillator, so the full ratio of determinants is $2e^{-\omega\mathcal T}$. It vanishes as $\mathcal T\to\infty$ because, in a finite interval, the would-be zero mode has the small eigenvalue $\lambda_0=4\omega A^2e^{-\omega\mathcal T}$. Dividing it out, $\det{}'/\det=1/2\omega A^2$ (Problem 9 supplies the steps; script 03 confirms them numerically). For the tanh profile $d\bar x/d\tau\to2a\omega e^{-\omega\lvert\tau-\tau_0\rvert}$, so $A^2=4a^2\omega^2m/S_0=6\omega$, the ratio is $1/12\omega^2$, and $K=\omega\sqrt{6S_0/\pi\hbar}$:

$$
\Delta E=2\hbar\omega\,\sqrt{\frac{6S_0}{\pi\hbar}}\;e^{-S_0/\hbar}\left[1-\frac{71}{72}\frac{\hbar}{S_0}+O\!\left(\frac{\hbar^2}{S_0^2}\right)\right],\qquad S_0=\frac23m\omega a^2 .
\tag{6.7}
$$

The bracket is the two-loop correction from the cubic and quartic terms dropped above (Wöhler and Shuryak, 1994). Script 03 checks (6.7) against exact diagonalisation: at $S_0/\hbar=20$ the leading term is 5% high and the correction accounts for it. The WKB estimate $(\hbar\omega_{\rm cl}/\pi)e^{-\gamma}$ of Module 07 has the right exponent but tends to $\sqrt{e/\pi}=0.93$ times the exact splitting, because WKB misnormalises the ground state inside each well (Garg, 2000).

Three remarks.

- **Non-perturbative.** In terms of the quartic coupling $\lambda=m\omega^2/8a^2$, $S_0/\hbar=m^2\omega^3/12\lambda\hbar$. The function $e^{-{\rm const}/\lambda}$ has a vanishing Taylor series at $\lambda=0$, so no finite order of perturbation theory about one well sees the splitting: the series is the same in both wells and gives the mean energy of the doublet. The divergence of that series (Module 07 section 7.4) is a related but distinct signal. Its Borel sum is ambiguous at order $e^{-2S_0/\hbar}$, and the ambiguity is cancelled by the contribution of instanton–anti-instanton pairs, not by the single instanton that produces the splitting.
- **Amplitude against rate.** A splitting is proportional to the tunnelling amplitude $e^{-S_0/\hbar}$. The decay rate of a metastable state is governed by a "bounce" that goes out through the barrier and back, with action $2\int\sqrt{2mV}\,dx$, giving $e^{-2\gamma}$ as in Module 07, equation (5.9).
- **Mass dependence.** $S_0\propto\sqrt m$ at fixed potential, so splittings are exponentially sensitive to isotopic substitution (Worked example 3).

In field theory the same construction gives the decay rate of a false vacuum and the tunnelling between topologically distinct vacua of QCD ([Module 23](../23-gauge-theories/README.md)).

## 7. Path-integral Monte Carlo

Because the weight $e^{-S_E/\hbar}$ in (5.5) and (5.6) is positive, it can be treated as a probability density and sampled. Thermal expectation values of functions of position are then averages over sampled ring polymers, $\langle O\rangle=\langle P^{-1}\sum_jO(x_j)\rangle$. This is path-integral Monte Carlo (PIMC). For distinguishable particles and for bosons its cost grows only polynomially with the number of particles, whereas storing a wavefunction on a grid or in a basis costs exponentially many numbers.

**Sampling.** The Metropolis rule proposes a change of the path and accepts it with probability

$$
p_{\rm acc}=\min\left\{1,\ \exp\left[-\frac{S_E[x_{\rm new}]-S_E[x_{\rm old}]}{\hbar}\right]\right\}
\tag{7.1}
$$

**Symbols**

- $p_{\rm acc}$: acceptance probability (dimensionless); $x_{\rm old}$, $x_{\rm new}$: the current and the proposed path (all bead positions, m).

This form holds for a symmetric proposal, one that is as likely to propose the reverse change. Moving one bead at a time is correct but slow: the stiff springs force small steps, and the slowest collective mode of a ring of $P$ beads relaxes in a number of sweeps that grows as $P^2$. Practical codes move many beads at once. The script uses the Lévy construction: hold two beads fixed, redraw all the beads between them from the free-particle Brownian bridge, which samples the spring term exactly, and accept or reject on the change in $\sum_jV(x_j)$ alone. Staging, bisection and normal-mode moves are variants of the same idea.

**Estimators.** Positions are easy; the energy is not, because the kinetic energy is not a function of position. Differentiating $\ln Z_P$ of (5.6) with respect to $\beta$ gives the thermodynamic estimator, and an integration by parts (the virial theorem for the ring polymer) converts it into a second form:

$$
E_{\rm th}=\frac{P}{2\beta}-\left\langle\sum_{j=1}^P\frac{\kappa_P}{2}(x_{j+1}-x_j)^2\right\rangle+\left\langle\frac1P\sum_{j=1}^PV(x_j)\right\rangle,
\qquad
E_{\rm vir}=\left\langle\frac1P\sum_{j=1}^P\left[V(x_j)+\tfrac12x_jV'(x_j)\right]\right\rangle .
\tag{7.2}
$$

**Symbols**

- $E_{\rm th}$, $E_{\rm vir}$: thermodynamic and virial estimators of the internal energy (J), for one particle in one dimension. They have the same mean at every $P$.

The first is the difference of two terms that each grow as $P$, and its variance grows with $P$; the second does not have this defect (script 02 finds a variance ratio of 5 at $P=160$). At high temperature a variant that measures positions from the ring's centroid is better still.

**Errors of method.** With the splitting (1.3) the error of $Z_P$ falls as $P^{-2}$, and convergence needs $\beta\hbar\omega_{\max}/P\ll1$ for the highest frequency in the problem; an O–H stretch at room temperature needs some tens of beads. Sampling must also be ergodic: in the double well, moves that are too local never create or destroy instanton pairs.

**Limits.** Two restrictions are fundamental and should be stated plainly.

- *Identical particles.* For bosons the trace includes permutations: ring polymers of different particles join into longer rings, and these exchange cycles, when they span the system, are superfluidity. The weights stay positive, and the equilibrium properties of liquid $^4$He, including the superfluid transition, are reproduced by PIMC from the interatomic potential to within its statistical errors (Ceperley, 1995). For fermions odd permutations enter with a minus sign, the signal is a small difference of large numbers, and the statistical error grows exponentially with particle number and with $\beta$. This is the fermion sign problem; no general solution is known (as of 2026), and there are complexity-theoretic reasons to think none exists.
- *Real time.* The same sign problem defeats direct sampling of $e^{iS/\hbar}$. PIMC yields equilibrium properties and imaginary-time correlation functions such as (5.8). Recovering spectra from the latter is an inverse Laplace transform, an ill-conditioned continuation of the same kind as the downward continuation of potential-field data, and is regularised in the same ways.

For nuclei in molecules and solids the forces come from an electronic-structure calculation at each bead configuration (Born–Oppenheimer, Module 07 section 6), and the ring polymers are usually sampled by molecular dynamics rather than Monte Carlo; the statistical mechanics is identical.

## 8. Propagators, Green's functions and spectral representations

Modules 01, 02, 03 and 09 introduced the retarded and advanced Green's functions of the Schrödinger equation one at a time. The path integral adds two more, the time-ordered (Feynman) and thermal functions, and shows all of them to be boundary values of one analytic function.

### 8.1 The particle: one function of complex energy

The resolvent $\hat G(z)=(z-\hat H)^{-1}$ is analytic in the complex $z$ plane except on the spectrum of $\hat H$. Its position kernel has the spectral representation $\sum_n\varphi_n(x_b)\varphi_n^*(x_a)/(z-E_n)$: poles at bound states, a cut along the continuum, resonances as poles on the sheet reached through the cut (Modules 03 and 09). The functions used so far are transforms of the propagator along different rays in the complex time plane:

| Function | Obtained from $K$ by | Boundary condition | Value of the resolvent |
|---|---|---|---|
| retarded $G^R(E)$ | $\frac{1}{i\hbar}\int_0^\infty dt\,e^{i(E+i\epsilon)t/\hbar}K(t)$ | zero response before the source; outgoing waves | $z=E+i\epsilon$ |
| advanced $G^A(E)$ | $-\frac{1}{i\hbar}\int_{-\infty}^0dt\,e^{i(E-i\epsilon)t/\hbar}K(t)$ | zero response after the source; incoming waves | $z=E-i\epsilon$ |
| Euclidean | $-\frac1\hbar\int_0^\infty d\tau\,e^{E\tau/\hbar}K_E(\tau)$ | decay in imaginary time | real $z=E<E_0$ |

The Euclidean transform converges without any $\epsilon$ below the ground state and is continued analytically from there: imaginary time gives the resolvent on the part of the real axis where it is real and unambiguous, and the two causal functions are its limits from above and below the cut. Taking the trace,

$$
\rho(E)=\sum_n\delta(E-E_n)=-\frac1\pi\operatorname{Im}\operatorname{Tr}\hat G(E+i\epsilon),
\qquad
\operatorname{Tr}e^{-\beta\hat H}=\int\rho(E)\,e^{-\beta E}\,dE .
\tag{8.1}
$$

The density of states is the discontinuity of the traced resolvent across the real axis, and the partition function is its Laplace transform. Equation (2.6) is the first statement for the oscillator in the time domain; (3.8) is its semiclassical evaluation; (6.4) shows how a pair of poles separated by $\Delta E$ is generated by a gas of instantons.

For a single non-relativistic particle there is no separate Feynman function: the spectrum is bounded below and the equation is first order in time, so the time-ordered and retarded propagators coincide (Module 01 section 8). The distinction appears as soon as the dynamical variable obeys a second-order equation.

### 8.2 The oscillator coordinate: retarded, Feynman and thermal functions

The Heisenberg operator $\hat x(t)$ of an oscillator obeys $m(\partial_t^2+\omega^2)\hat x=0$, the equation of a classical mode, with frequencies $\pm\omega$. Its two-point functions are all Green's functions of $m(\partial_t^2+\omega^2)$ and differ only in boundary conditions. Define the single function of a complex frequency $z$

$$
\mathcal G(z)=\frac{1}{m\,(\omega^2-z^2)} ,
\tag{8.2}
$$

**Symbols**

- $\mathcal G(z)$: dynamical compliance of the oscillator (m/N), with poles at $z=\pm\omega$.

*Retarded.* The linear response to a classical force $F(t)$ is $\langle\hat x(t)\rangle=\int D_R(t-t')F(t')\,dt'$ with

$$
D_R(t)=\frac{i}{\hbar}\,\theta(t)\,\langle[\hat x(t),\hat x(0)]\rangle=\theta(t)\,\frac{\sin\omega t}{m\omega},
\qquad \tilde D_R(\Omega)=\mathcal G(\Omega+i\epsilon) .
\tag{8.3}
$$

**Symbols**

- $D_R(t)$: retarded Green's function of the coordinate ($\text{m}\,\text{N}^{-1}\,\text{s}^{-1}$, that is, s/kg); $\theta(t)$: unit step function; $F(t)$: classical force (N); $\Omega$: real frequency (rad/s); transforms are taken with $e^{+i\Omega t}$, so $\tilde D_R(\Omega)=\int D_R(t)\,e^{i\Omega t}dt$ has units m/N.

The commutator is a c-number, so $D_R$ is independent of the state and of $\hbar$. It is the classical impulse response, the $\sin(\omega_nt)/\omega_n$ of a normal-mode seismogram. Both poles are displaced into the lower half-plane; the advanced function $\mathcal G(\Omega-i\epsilon)$ has both in the upper.

*Thermal.* The imaginary-time correlation function (5.8) of the oscillator obeys $(-m\partial_\tau^2+m\omega^2)\,G_\beta(\tau)=\hbar\,\delta(\tau)$ with periodic boundary conditions, hence

$$
G_\beta(\tau)\equiv\langle x(\tau)x(0)\rangle_\beta=\frac{1}{\beta}\sum_{k=-\infty}^{\infty}\mathcal G(i\nu_k)\,e^{-i\nu_k\tau}
  =\frac{\hbar}{2m\omega}\,\frac{\cosh\omega(\beta\hbar/2-\lvert\tau\rvert)}{\sinh(\beta\hbar\omega/2)}
\;\xrightarrow[\beta\to\infty]{}\;\frac{\hbar}{2m\omega}\,e^{-\omega\lvert\tau\rvert} .
\tag{8.4}
$$

**Symbols**

- $G_\beta(\tau)$: thermal (Matsubara) Green's function of the coordinate ($\text{m}^2$), periodic in $\tau$ with period $\beta\hbar$; the closed form is written for $\lvert\tau\rvert\le\beta\hbar$.

The thermal function samples $\mathcal G$ at the Matsubara points $z=i\nu_k$ on the imaginary axis, where it is real and positive; (5.7) is the case $\tau=0$. Given $\mathcal G(i\nu_k)$, the retarded function follows by continuing $i\nu_k\to\Omega+i\epsilon$. For one oscillator this is trivial; with data on a finite set of points and with noise it is the ill-posed step of Section 7.

*Feynman.* The ground-state expectation of the time-ordered product, with the later operator to the left, is

$$
D_F(t)\equiv\langle0\vert\mathsf T\,\hat x(t)\hat x(0)\vert0\rangle=\frac{\hbar}{2m\omega}\,e^{-i\omega\lvert t\rvert}
  =\int_{-\infty}^{\infty}\frac{d\Omega}{2\pi}\,\frac{i\hbar\;e^{-i\Omega t}}{m\,(\Omega^2-\omega^2+i\epsilon)} .
\tag{8.5}
$$

**Symbols**

- $\mathsf T$: time-ordering symbol; $D_F(t)$: Feynman propagator of the coordinate ($\text{m}^2$).

The $i\epsilon$ moves the pole at $+\omega$ below the real axis and the pole at $-\omega$ above it, so closing the contour gives $e^{-i\omega t}$ for $t>0$ and $e^{+i\omega t}$ for $t<0$: positive frequencies propagate forward in time and negative frequencies backward. $D_F$ is the continuation $\tau\to it$ of the zero-temperature limit of (8.4), and this is where its boundary condition comes from. A path integral over a long real time, with $T$ given a small negative imaginary part, $T\to T(1-i\epsilon)$, damps every excited state relative to the ground state, as in (5.4); the $i\epsilon$ of (8.5) is that rotation. In a path integral the Feynman function is therefore the natural one, and it is the propagator of perturbation theory in [Module 20](../20-interacting-fields/README.md). A free field is a set of oscillators labelled by wavevector, and its Feynman propagator is (8.5) with $\omega\to\omega_{\mathbf k}$ ([Module 19](../19-free-quantum-fields/README.md)).

The three functions carry different information. $D_R$ gives the response and, through its imaginary part $\operatorname{Im}\mathcal G(\Omega+i\epsilon)=(\pi/2m\omega)[\delta(\Omega-\omega)-\delta(\Omega+\omega)]$, the absorption. $G_\beta$ and $D_F$ contain in addition the fluctuations, zero-point and thermal, which the commutator cannot see.

### 8.3 Dyson's equation from the path integral

Split $V=V_0+V_1$ and expand $\exp[-(i/\hbar)\int V_1\,dt]$ inside (1.5). The term of order $n$ has $V_1$ evaluated at $n$ intermediate times, between which the particle propagates with $K^{(0)}$, the propagator for $V_0$:

$$
K=K^{(0)}+\frac{1}{i\hbar}\int dt_1\!\int dx_1\,K^{(0)}(b;1)\,V_1(x_1)\,K^{(0)}(1;a)+\dots
\quad\Longleftrightarrow\quad
\hat G=\hat G_0+\hat G_0\hat V_1\hat G_0+\dots=\hat G_0+\hat G_0\hat V_1\hat G .
\tag{8.6}
$$

**Symbols**

- $K^{(0)}(b;1)$: propagator in $V_0$ from $(x_1,t_1)$ to $(x_b,T)$; $\hat G_0=(z-\hat H_0)^{-1}$.

This is the Born series and the Dyson equation of [Module 09](../09-scattering-theory/README.md) sections 2 and 3. The path-integral reading is that the sum over paths has been reorganised by the number of scattering events, exactly as a seismic wavefield is organised into primaries and multiples.

A self-energy appears when degrees of freedom are integrated out. If the particle is coupled to other variables and the path integral over those is done first, the result is an effective action for the particle alone that is non-local in time. In the energy domain the non-locality is an energy-dependent addition $\hat\Sigma(z)$ to the Hamiltonian, $\hat G=(z-\hat H_0-\hat\Sigma(z))^{-1}$, whose real part shifts levels and whose imaginary part gives them a width (Module 08 section 3.3). When the eliminated variables are a bath of oscillators, the integral over them is Gaussian and can be done exactly with the methods of Section 9; the outcome, the Feynman–Vernon influence functional, is the path-integral route to dissipation and decoherence in [Module 14](../14-open-systems-decoherence/README.md).

## 9. Functional derivatives and generating functionals

### 9.1 Functional derivatives

A functional $F[x]$ maps a function to a number. Its functional derivative is defined by the first-order change under a small variation,

$$
\delta F=\int\frac{\delta F}{\delta x(t)}\,\delta x(t)\,dt ,
\qquad\text{so that}\qquad \frac{\delta x(t)}{\delta x(t')}=\delta(t-t') .
\tag{9.1}
$$

**Symbols**

- $\delta F/\delta x(t)$: functional derivative, the continuum limit of $\varepsilon^{-1}\partial F/\partial x_j$ on a grid of spacing $\varepsilon$; units of $F$ divided by (units of $x$ times s).

This is the Fréchet derivative of inverse theory: if $F$ is a misfit and $x$ a model, $\delta F/\delta x$ is the sensitivity kernel. Rules of ordinary calculus carry over (product rule, chain rule). Two examples: $F=\int J(t)x(t)\,dt$ has $\delta F/\delta x(t)=J(t)$; and, integrating by parts with fixed end points,

$$
\frac{\delta S}{\delta x(t)}=-m\ddot x(t)-V'\big(x(t)\big),
\tag{9.2}
$$

so the Euler–Lagrange equation is $\delta S/\delta x(t)=0$, and the kernel of the quadratic form in (3.3) is the second derivative $\delta^2S/\delta x(t)\delta x(t')=[-m\partial_t^2-V''(x_{\rm cl})]\delta(t-t')$.

### 9.2 The generating functional

Add to the Euclidean action a source term $-\int J(\tau)x(\tau)\,d\tau$, with $J$ a force, and let the imaginary-time interval be infinite so that the path integral projects on the ground state:

$$
Z[J]=\int\mathcal Dx\;\exp\left\{-\frac1\hbar\left[S_E[x]-\int J(\tau)\,x(\tau)\,d\tau\right]\right\} .
\tag{9.3}
$$

**Symbols**

- $J(\tau)$: source, an external force (N); $Z[J]$: generating functional (normalisation arbitrary; only ratios are used).

Each functional derivative with respect to $J$ brings down a factor of $x$:

$$
\langle x(\tau_1)\cdots x(\tau_n)\rangle=\frac{1}{Z[0]}\,\hbar\frac{\delta}{\delta J(\tau_1)}\cdots\hbar\frac{\delta}{\delta J(\tau_n)}\,Z[J]\,\Big\vert_{J=0} .
\tag{9.4}
$$

$Z[J]$ thus contains every correlation function, in the way a moment-generating function contains every moment of a probability distribution. In Euclidean time this is not an analogy: $e^{-S_E/\hbar}/Z[0]$ is a probability distribution on paths, and $\hbar\ln Z[J]$ generates its cumulants (the connected correlation functions).

For the oscillator the integral is Gaussian. Let $D(\tau)=e^{-\omega\lvert\tau\rvert}/2m\omega$ be the decaying Green's function of $-m\partial_\tau^2+m\omega^2$. Shifting $x(\tau)\to x(\tau)+\int D(\tau-\tau')J(\tau')\,d\tau'$ completes the square and removes $J$ from the integrand:

$$
Z_0[J]=Z_0[0]\;\exp\left\{\frac{1}{2\hbar}\iint J(\tau)\,D(\tau-\tau')\,J(\tau')\,d\tau\,d\tau'\right\} .
\tag{9.5}
$$

**Symbols**

- $D(\tau)$: Euclidean Green's function of the oscillator (s/kg), $G_\beta(\tau)/\hbar$ of (8.4) at zero temperature.

Two derivatives give $\langle x(\tau_1)x(\tau_2)\rangle=\hbar D(\tau_1-\tau_2)$, in agreement with (8.4). Four give $\hbar^2[D_{12}D_{34}+D_{13}D_{24}+D_{14}D_{23}]$ with $D_{ij}=D(\tau_i-\tau_j)$: every higher correlation function of a Gaussian theory is a sum over pairings. This is Wick's theorem.

### 9.3 Interactions

Add $V_{\rm int}(x)$ to the oscillator potential. Since $x(\tau)$ acting on $e^{\int Jx/\hbar}$ is $\hbar\,\delta/\delta J(\tau)$,

$$
Z[J]=\exp\left\{-\frac1\hbar\int V_{\rm int}\!\left(\hbar\frac{\delta}{\delta J(\tau)}\right)d\tau\right\}Z_0[J] .
\tag{9.6}
$$

**Symbols**

- $V_{\rm int}(x)$: the part of the potential beyond the oscillator term (J); $Z_0[J]$: generating functional (9.5) of the oscillator alone.

Expanding the exponential generates perturbation theory, and each term is a set of pairings that can be drawn as a Feynman diagram: a vertex for each power of $V_{\rm int}$, a line for each $D$. As a check take $V_{\rm int}=\lambda x^4$. Over a long interval $\mathcal T$, $Z[0]\propto e^{-E_0\mathcal T/\hbar}$, and to first order (9.6) gives $Z[0]/Z_0[0]=1-(\lambda/\hbar)\,\mathcal T\,\langle x^4\rangle_0$ with $\langle x^4\rangle_0=3[\hbar D(0)]^2$ from the three pairings. Therefore

$$
\Delta E_0=3\lambda\left(\frac{\hbar}{2m\omega}\right)^2 ,
$$

**Symbols**

- $\lambda$: quartic coupling ($\text{J}\,\text{m}^{-4}$); $\Delta E_0$: shift of the ground-state energy (J); $\langle\ \rangle_0$: average in the unperturbed (Gaussian) theory.

the first-order result $\lambda\langle0\vert\hat x^4\vert0\rangle$ of Module 07 section 1. The diagram is a single vertex with two closed loops.

### 9.4 Real time, and what $Z[J]$ is

In real time the source term is $+\int J(t)x(t)\,dt$ in the action, which is the forced oscillator of Module 04 section 9 with $J$ the force. With the $i\epsilon$ rotation of Section 8.2 selecting the ground state at early and late times, completing the square gives

$$
\frac{Z[J]}{Z[0]}=\langle0\vert0\rangle_J=\exp\left\{-\frac{1}{2\hbar^2}\iint J(t)\,D_F(t-t')\,J(t')\,dt\,dt'\right\} ,
\tag{9.7}
$$

**Symbols**

- $\langle0\vert0\rangle_J$: amplitude that an oscillator in its ground state before the force acts is found in its ground state afterwards (dimensionless).
- $\tilde J(\omega)=\int J(t)\,e^{i\omega t}dt$: Fourier component of the force at the oscillator frequency (N s), used in the next sentence; $\bar n$: mean number of quanta excited (dimensionless).

with $D_F$ of (8.5). Its squared modulus involves $\operatorname{Re}D_F=(\hbar/2m\omega)\cos\omega(t-t')$ and equals $\exp[-\lvert\tilde J(\omega)\rvert^2/2m\hbar\omega]=e^{-\bar n}$, the probability of exciting no quanta found in Module 04, equations (9.4) and (9.5). The generating functional is the vacuum persistence amplitude in the presence of a classical source, and its functional derivatives are the time-ordered correlation functions.

Everything in this section transcribes to field theory by replacing the function $x(t)$ with a field $\phi(\mathbf x,t)$ and $t$-integrals with spacetime integrals: quantum mechanics is a field theory in zero space dimensions. [Module 23](../23-gauge-theories/README.md) takes it from there.

## Worked examples

### Example 1. The phase of an atom gravimeter from the action

*Given.* In the gravimeter of Peters, Chung and Chu (1999), caesium atoms at 1.5 $\mu$K are launched upwards and addressed by three pulses of a pair of counter-propagating laser beams, separated by $T=160$ ms. Each pulse drives a two-photon transition between the hyperfine ground states and transfers momentum $\hbar k$ with $k=4\pi/\lambda$, $\lambda=852.35$ nm, so $k=1.474\times10^7$ rad/m and the recoil velocity is $v_r=\hbar k/m=7.0$ mm/s. The first pulse puts each atom in an equal superposition of two momentum states (arms 1 and 2), the second exchanges them, the third recombines them. *Find* the phase difference between the arms.

*Why classical actions suffice.* The Lagrangian $\tfrac12m\dot z^2-mgz$ is quadratic, so (3.5) is exact: a wave packet follows its classical trajectory and accumulates the phase $S_{\rm cl}/\hbar$. The arms are separated by up to $v_rT=1.1$ mm, against a Fresnel radius of 15 $\mu$m from (3.2), so they are distinct stationary paths. The phase difference has two parts,

$$
\Delta\varphi=\frac{S_1-S_2}{\hbar}+\Delta\varphi_{\rm laser} .
\tag{W1.1}
$$

**Symbols**

- $S_1,S_2$: actions along the two arms (J s); $\Delta\varphi_{\rm laser}$: phase imprinted by the light (rad). Absorbing a photon at height $z$ multiplies the amplitude by $e^{i(kz-\varphi_L)}$, emitting one by its conjugate, with $\varphi_L$ the laser phase at that pulse.

*Propagation.* Write $z_{1,2}(t)=\bar z(t)\pm\tfrac12\delta(t)$. The separation $\delta$ grows as $v_rt$ to $v_rT$ and shrinks back to zero at $2T$; the mean path $\bar z$ is a single free-fall parabola, because the second pulse changes the two velocities by $\mp v_r$. Then $L_1-L_2=m\dot{\bar z}\dot\delta-mg\delta$, and integrating the first term by parts,

$$
S_1-S_2=\left[m\dot{\bar z}\,\delta\right]_0^{2T}-m\int_0^{2T}\left(\ddot{\bar z}+g\right)\delta\,dt=0 ,
$$

since $\delta$ vanishes at both ends and $\ddot{\bar z}=-g$. Each action is of order $mg\bar zT/\hbar\sim10^9$ rad, and they cancel exactly.

*Laser phase.* Arm 1 absorbs at $t=0$ and emits at $T$; arm 2 absorbs at $T$ and emits at $2T$. With the arms closed at $2T$,

$$
\Delta\varphi=k\left[z_1(0)-z_1(T)-z_2(T)+z_2(2T)\right]=k\left[\bar z(0)-2\bar z(T)+\bar z(2T)\right]=-k\,g\,T^2 ,
\tag{W1.2}
$$

up to the combination $\varphi_{L1}-2\varphi_{L2}+\varphi_{L3}$ of laser phases. The interferometer measures the second difference of the mean classical trajectory, with the optical wavefronts as the ruler.

*Numbers.* $kgT^2=1.474\times10^7\times9.80\times(0.160)^2=3.70\times10^6$ rad. The reported resolution of $3\times10^{-9}g$ after one minute corresponds to 11 mrad. In practice the laser frequency difference is swept at a rate $\alpha$ to follow the Doppler shift of the falling atoms, which adds $2\pi\alpha T^2$; the sweep rate that nulls the phase for every $T$ is $kg/2\pi=23.0$ MHz/s, and $g$ is read from it.

*Gravity gradient.* With $g(z)=g-\Gamma z$ the Lagrangian gains $\tfrac12m\Gamma z^2$ and is still quadratic. The arms no longer close exactly: at the last pulse they miss by $\Delta z=z_2-z_1$ ($-0.09$ nm for the numbers below), and the phase $\bar p\,\Delta z/\hbar$ of the residual separation has to be added, with $\bar p$ the mean momentum of the two arms in the output port (after the last pulse). The integration by parts above now leaves the boundary term $(S_1-S_2)/\hbar=-m\dot{\bar z}(2T)\,\Delta z/\hbar$, with $\dot{\bar z}(2T)$ the mean velocity just before the last pulse, and since $\bar p=m\dot{\bar z}(2T)-\tfrac12\hbar k$ (arm 2 gives up $\hbar k$ at the last pulse) the propagation and separation phases sum to $-\tfrac12k\,\Delta z$ exactly. That remainder is what converts the last term of the laser phase from $k\,z_2(2T)=k[\bar z(2T)+\tfrac12\Delta z]$ to $k\,\bar z(2T)$, so the second-difference rule $\Delta\varphi=k[\bar z(0)-2\bar z(T)+\bar z(2T)]$ holds exactly for the mean trajectory of any quadratic Lagrangian. To first order in $\Gamma$,

$$
\Delta\varphi=-kT^2\left[g-\Gamma\left(z_0+\bar v_0T\right)+\tfrac{7}{12}\,\Gamma gT^2\right] .
\tag{W1.3}
$$

**Symbols**

- $\Gamma$: vertical gravity gradient ($\text{s}^{-2}$), $3.086\times10^{-6}\ \text{s}^{-2}$ in free air; $g$ is now the value at $z=0$; $z_0$ (m), $\bar v_0$ (m/s): height and mean velocity of the two arms just after the first pulse.

For a fountain with apex at the middle pulse ($z_0=0$, $\bar v_0\simeq gT$) the correction is 0.12 rad, a fraction $3.3\times10^{-8}$ of the total and ten times the quoted resolution: the instrument measures $g$ at an effective height $\tfrac{5}{12}gT^2=10$ cm above the first pulse. Script 04 verifies (W1.2) symbolically and (W1.3) against a direct evaluation of the actions.

### Example 2. Tonomura's test of the Aharonov–Bohm effect

*Given.* Tonomura and co-workers (1986) fabricated toroidal ferromagnets about 6 $\mu$m across, enclosed them completely in superconducting niobium, cooled them to 5 K, and used electron holography to compare the phase of the electron wave passing through the hole with that passing outside. *Find* the expected phase difference.

*Solution.* The Meissner effect confines the flux to the magnet and keeps the electrons out of it, so the electrons move in a region with $\mathbf B=0$. The two classes of paths, through the hole and outside, enclose the flux $\Phi$ of the toroid, and by (4.3) with $q=-e$ their relative phase is $e\Phi/\hbar=2\pi\,\Phi/(h/e)$ in magnitude. The flux through a hole in a superconductor is quantised by (4.5), $\Phi=n\,h/2e$. Therefore

$$
\lvert\Delta\varphi_{AB}\rvert=n\pi ,
$$

which is 0 or $\pi$ modulo $2\pi$: the fringes inside the hole must either line up with those outside or sit exactly half a spacing off. Both cases were observed, and nothing in between. The experiment excludes leakage fields as the cause, because the shielding is complete, and displays the charge $2e$ of the superconducting carriers in the same picture.

*Scale.* One fringe of shift needs $h/e=4.14\times10^{-15}$ Wb. A ferromagnet with $B\approx1$ T carries that flux through a cross-section of $4.1\times10^{-15}\ \text{m}^2$, a square 64 nm on a side, which is why the magnets had to be thin films patterned at the micrometre scale. For 150 keV electrons (wavelength 2.96 pm) script 04 computes the two-slit version: a flux $h/2e$ turns the central maximum into a zero and leaves the envelope where it was.

### Example 3. The inversion of ammonia and its isotope effect

*Given.* In NH$_3$ the nitrogen sits 0.38 Å above the plane of the hydrogens and can pass through it over a barrier of about 2020 cm$^{-1}$. The motion is described by one coordinate with reduced mass $\mu=3m_Hm_N/(3m_H+m_N)$. The observed ground-state inversion splitting is 0.79 cm$^{-1}$ (24 GHz, the ammonia maser transition) in NH$_3$ and 0.053 cm$^{-1}$ in ND$_3$. *Estimate* both from (6.7) with the quartic model (6.1).

*Solution.* Fix the model by $a=0.38$ Å and $V_0=m\omega^2a^2/8=2020\ \text{cm}^{-1}$. For NH$_3$, $\mu=2.487$ u and

$$
\hbar\omega=\hbar\sqrt{\frac{8V_0}{\mu a^2}}=1232\ \text{cm}^{-1},\qquad \frac{S_0}{\hbar}=\frac{16V_0}{3\hbar\omega}=8.75 ,
$$

$$
\Delta E=2\hbar\omega\sqrt{\frac{6\times8.75}{\pi}}\;e^{-8.75}=1.6\ \text{cm}^{-1}.
$$

For ND$_3$, $\mu=4.221$ u; at fixed potential $\omega\propto\mu^{-1/2}$ and $S_0\propto\mu^{1/2}$, so $\hbar\omega=946\ \text{cm}^{-1}$, $S_0/\hbar=11.39$ and $\Delta E=0.099\ \text{cm}^{-1}$.

*Assessment.* Exact diagonalisation of the same model (script 03) gives 1.40 and 0.090 cm$^{-1}$: at $S_0/\hbar\approx9$ the one-loop formula is 14% high, as (6.7) predicts. The model itself is a factor 1.8 above experiment, which is what a two-parameter potential can be expected to deliver when the answer depends exponentially on the barrier shape. The isotope ratio is robust: the formula gives 16, the model 15.6, experiment 15. A mass ratio of 1.7 changes the splitting fifteenfold because the mass sits in the exponent as $\sqrt\mu$. Classical passage over the barrier could not do this: its Arrhenius factor $e^{-V_0/k_BT}$ is the same for both isotopes, and only an attempt frequency $\propto\mu^{-1/2}$ distinguishes them.

### Example 4. A proton in a compressed hydrogen bond

*Given.* In ice and in hydrogen-rich solids a proton sits between two heavy atoms in a double well, which narrows and flattens as pressure brings the heavy atoms together. Take as illustrative values (not fitted to a material) a barrier $V_0=100$ meV and minima $2a=0.40$ Å apart, at 300 K. *Find* where the proton and the deuteron are.

*Classical nuclei.* The equilibrium distribution of a classical particle is $e^{-\beta V(x)}$, independent of its mass. The density at the midpoint relative to the minima is $e^{-V_0/k_BT}=e^{-100/25.9}=0.021$: the particle is in one well or the other, and the bond is asymmetric, for H and D alike.

*Quantum nuclei.* For the proton $\hbar\omega=\hbar\sqrt{8V_0/ma^2}=288$ meV and $S_0/\hbar=16V_0/3\hbar\omega=1.85$. The instanton gas is not dilute and (6.7) does not apply, but the criterion is informative: the zero-point energy is comparable with the barrier. Diagonalising (script 03) gives $E_0=0.88\,V_0$ and a thermal density at the midpoint equal to 0.96 of its maximum. The proton is centred, and the bond is symmetric, although the potential is still a double well. For the deuteron $\hbar\omega=204$ meV, $S_0/\hbar=2.62$, $E_0=0.71\,V_0$ and the midpoint density is 0.60 of the maximum: still bimodal. A little more compression is needed to symmetrise the deuterated bond.

*In ring-polymer language* the proton's polymer, with $\beta\hbar\omega=11$, is long enough to drape over the barrier; a simulation needs a few tens of beads to represent it. The two signatures found here, symmetrisation at lower pressure than classical nuclei would give and at a higher pressure for D than for H, are what is seen in real materials (Applications).

## Applications

**Atom-interferometer gravimetry.** Kasevich and Chu demonstrated the light-pulse interferometer in 1991. The caesium fountain of Peters, Chung and Chu (1999; Metrologia 2001) reached a resolution of $2\times10^{-8}g$ in a single 1.3 s cycle and $3\times10^{-9}g$ in a minute, with an estimated accuracy of $3\times10^{-9}g$, and agreed with a falling-corner-cube gravimeter to 7 parts in $10^9$. Both instruments measure the second difference of a free-fall trajectory against an optical ruler; the atom has no mechanical wear and can be dropped again every second. Transportable absolute gravimeters based on (W1.2) have been commercial products since the late 2010s, and one ran for four months in 2020 about 2.5 km from the summit craters of Mount Etna, tracking mass changes during volcanic activity (Antoni-Micollier et al. 2022). Sensitivity limits and gradiometers are the subject of [Module 17](../17-quantum-metrology-sensing/README.md).

**Aharonov–Bohm interferometry.** Predicted by Ehrenberg and Siday (1949) and by Aharonov and Bohm (1959), observed by Chambers (1960) with an iron whisker, and placed beyond the leakage-field objection by Tonomura (Example 2). In normal-metal rings a micrometre across, the electrical resistance oscillates with period $h/e$ in the enclosed flux (Webb et al. 1985). The gravitational version of Section 4.2 dates from 2022.

**SQUIDs.** Flux quantisation was observed in 1961 and the two-junction interferometer in 1964 (Jaklevic, Lambe, Silver and Mercereau). By (4.6) a loop of area $(100\ \mu\text{m})^2$ has a period of $\Phi_s/\text{area}=207$ nT in applied field. Low-temperature SQUIDs resolve of order $10^{-6}\,\Phi_s$ in a 1 Hz bandwidth, which for the bare loop is $0.2\ \text{pT}/\sqrt{\text{Hz}}$; a superconducting pickup coil of larger area, which transfers flux to the SQUID, brings this to the femtotesla range. In the Earth sciences SQUIDs are the sensors of the superconducting rock magnetometers used throughout palaeomagnetism and of scanning SQUID microscopes for mapping remanence in thin sections, and they serve as receivers in transient electromagnetic surveying. The superconducting gravimeter relies on the same physics in another way: the flux trapped in a superconducting circuit cannot change, so the field levitating its test sphere is free of drift.

**Nuclear quantum effects at high pressure.** Infrared spectroscopy places the transition from ice VII to the symmetric-bond phase ice X near 60 GPa in H$_2$O and 70 GPa in D$_2$O (Goncharov et al. 1996); an isotope shift in a structural boundary cannot occur for classical nuclei. Path-integral simulations with first-principles forces (Benoit, Marx and Parrinello 1998) showed zero-point motion symmetrising the bond while the proton potential is still a double well, as in Example 4. In the superconductor H$_3$S (critical temperature 203 K near 155 GPa; Drozdov et al. 2015), calculations with classical nuclei predict symmetric bonds only above about 175 GPa; including quantum fluctuations lowers this to about 103 GPa for H$_3$S and 115 GPa for D$_3$S (Errea et al. 2016). In LaH$_{10}$ (critical temperature about 250 K near 170 GPa; Drozdov et al. 2019) the observed cubic structure is stable over the experimental pressure range only when nuclear quantum fluctuations are included (Errea et al. 2020). These two studies used a variational method for anharmonic quantum nuclei, not path integrals; the two approaches address the same physics, and both feed into models of ices and hydrogen in planetary interiors. Two later claims of room-temperature superconductivity, in a carbon–sulfur–hydrogen compound at 267 GPa (published 2020, retracted 2022) and in nitrogen-doped lutetium hydride near 1 GPa (published 2023, retracted the same year), are not established.

**Quantum fluids and lattice field theory.** Path-integral Monte Carlo with exchange gives the superfluid transition and the thermodynamics of liquid $^4$He from the interatomic potential alone (Ceperley 1995). Lattice QCD is the Monte Carlo evaluation of a Euclidean path integral for quark and gluon fields; hadron masses are read from the decay of correlation functions as in (5.8).

**Waves in random media.** The path integral for the parabolic wave equation is a standard tool for the statistics of sound and light propagating through turbulence and internal waves (Dashen 1979); it is the Feynman–Kac formula of Section 5 with range in the place of time.

## Computational lab

All four scripts run from the repository root, assert their results against analytic values, and write one figure each.

**`01_propagator_time_slicing.py`** builds the propagator by multiplying short-time kernels. In real time it uses a fact worth knowing: on a periodic grid of $N$ points and length $L$ the sampled Fresnel kernel is an exactly unitary matrix when $\varepsilon=mL\,\Delta x/2\pi\hbar$, a sampling condition for the chirp. With the potential split as in (1.3), 64 slices carry a coherent state round one period with an error of $8\times10^{-3}$ that falls as $\varepsilon^2$. The script shows that this error is nothing but dephasing: the sliced oscillator is an exact oscillator of frequency $(2/\varepsilon)\arcsin(\omega\varepsilon/2)$, and the phase each number state accumulates at the shifted frequency accounts for the error to 1%. Panel (a) shows a narrow source refocusing at each half period; panel (b) shows the state at $\omega t=\pi$ equal to $-i$ times its mirror image, the caustic phase of (2.7). In imaginary time, powers of the kernel give $Z(\beta)$ with an error falling as $P^{-2}$ (panel c), in agreement with the exact $P$-slice result $1/[2\sinh(Pu/2)]$, $2\sinh(u/2)=\beta\hbar\omega/P$ (Problem 14), and the two largest eigenvalues of the short-time kernel give the ground-state energy and tunnel splitting of a double well with an error of order $\varepsilon^2$. Panel (d) is the Cornu spiral of Section 3.1.

![Time-sliced propagators: refocusing, caustic phase, Trotter error and Cornu spiral](figures/propagator_time_slicing.png)

*Try:* replace the oscillator by a quartic well and watch the refocusing fail; change $\varepsilon$ away from the unitary value and measure the loss of norm.

**`02_pimc_oscillator_double_well.py`** is a path-integral Monte Carlo code using Lévy-bridge moves on several hundred independent ring polymers at once. For the oscillator it reproduces the exact $P$-bead result (5.7) from the classical value at $P=1$ to the quantum value (panel a) and the energy against temperature with both estimators of (7.2) (panel b); both are tested against the exact energy of the $P$-bead oscillator, $\tfrac12\hbar\omega\coth(Pu/2)/\cosh(u/2)$, so that the test is not blurred by Trotter bias. For a double well with $S_0/\hbar=4.2$ at $\beta\hbar\omega=40$ it reproduces the exact thermal density (panel c), extracts the tunnel splitting $0.0606\pm0.0006\,\hbar\omega$ from the decay of $\langle x(0)x(\tau)\rangle$ (exact: 0.0609; one-loop instanton: 0.0875, poor because $S_0$ is small), and counts instantons in the sampled paths (panel d).

![Path-integral Monte Carlo for the oscillator and the double well](figures/pimc_oscillator_double_well.png)

*Try:* restrict the moves to short blocks and watch the splitting come out wrong while the density still looks right; raise the barrier and find where sampling of instanton pairs fails.

**`03_instanton_double_well.py`** integrates the Euclidean equation of motion to recover the tanh instanton and its action, computes the fluctuation determinant by the Gel'fand–Yaglom method ($\det{}'/\det\to1/12\omega^2$), and compares (6.7) with exact diagonalisation for $S_0/\hbar$ from 3 to 20 (panels b and c), together with the WKB estimate. It then does Examples 3 and 4 in SI units (panel d shows the ammonia model).

![Instanton, tunnel splitting against exact diagonalisation, and the ammonia model](figures/instanton_double_well.png)

*Try:* an asymmetric double well, for which the instanton sum no longer exponentiates into a simple splitting.

**`04_interferometer_phases.py`** verifies (2.8) and (W1.2) symbolically, evaluates the gravimeter phase with a gravity gradient three ways (actions plus laser plus separation phases; the second-difference rule; equation W1.3), computes the Aharonov–Bohm shift of a two-slit pattern from the free propagator (panel c) and the SQUID pattern (4.6) (panel d), which it checks by maximising $I_0(\sin\delta_1+\sin\delta_2)$ numerically at fixed $\delta_1-\delta_2$.

![Atom-interferometer arms and fringes, Aharonov–Bohm fringe shift and SQUID pattern](figures/interferometer_phases.png)

*Try:* add a rotation of the frame and recover the Sagnac phase; put a point mass beside one arm and compute the phase from $-(1/\hbar)\int U\,dt$.

## Common pitfalls

- **"The particle takes every path."** The sum is over amplitudes. No path is assigned a probability, the paths are nowhere differentiable, and in real time all have equal weight in modulus. The classical path is distinguished by stationarity of the phase, not by being more probable.
- **Stationary phase is not steepest descent.** In real time the integrand oscillates and the classical path is a saddle of $S$; in imaginary time the integrand is positive and the dominant path minimises $S_E$. The prefactors differ by factors of $\sqrt i$, and losing them loses the Maslov phase.
- **Dropping the prefactor.** $e^{iS_{\rm cl}/\hbar}$ alone is not a propagator: it has the wrong units, does not compose, and misses the phase $-\mu\pi/2$. Fringe positions near caustics depend on it.
- **Reading the instanton as a real-time trajectory.** Its duration $2/\omega$ is not a tunnelling time, and $\tau$ is not a time at which anything happens. The measurable quantities are $\Delta E$ and the oscillation period $h/\Delta E$.
- **Amplitude or rate.** Splittings go as $e^{-S_0/\hbar}$, decay rates as $e^{-2\gamma}$, with $S_0$ and $\hbar\gamma$ the same barrier integral.
- **Signs under continuation.** $t=-i\tau$, and the potential enters $S_E$ with a plus sign. Classical motion in imaginary time is motion in $-V$.
- **Two readings of the classical mapping.** In the ring-polymer picture the polymer is at the physical temperature and $\hbar$ sets the spring constant; in the string picture $\hbar$ is the temperature and $\beta\hbar$ a length. Each is exact; mixing them is not.
- **Beads are not particles.** Imaginary-time correlations of a ring polymer are not real-time dynamics, and the sampling dynamics of a Monte Carlo or molecular-dynamics code has no physical meaning.
- **$h/e$ and $h/2e$.** The Aharonov–Bohm period for single electrons is $h/e$; the superconducting flux quantum is $h/2e$. The phase is gauge invariant only for a closed loop.
- **Mixing the two wave analogies.** The time-dependent path integral corresponds to the paraxial equation; travel times and Fermat's principle belong to the fixed-energy Green's function.

## Summary

| Equation | Meaning |
|---|---|
| $K(b,a)=\int K(b,c)K(c,a)\,dc$ (1.2) | composition law; Huygens' construction |
| $K=\int\mathcal Dx\,e^{iS[x]/\hbar}$ (1.5) | propagator as a sum over paths, defined by time slicing |
| $K=F(T)\,e^{iS_{\rm cl}/\hbar}$ (2.3) | exact for quadratic Lagrangians |
| $F=\sqrt{m\omega/2\pi i\hbar\sin\omega T}$, phase $e^{-i\mu\pi/2}$ (2.5), (2.7) | oscillator; $-\pi/2$ at each focus |
| $\delta S=0$ (3.1) | classical limit by stationary phase |
| $r_F=\sqrt{2\pi\hbar t_1t_2/m(t_1+t_2)}$ (3.2) | width of the bundle of contributing paths |
| $F=\sqrt{m/2\pi i\hbar J(T)}$, $m\ddot J=-V''J$ (3.4) | fluctuation determinant from a Jacobi field |
| $K_{\rm sc}=\sum\sqrt{\lvert\partial^2S/\partial x_b\partial x_a\rvert/2\pi i\hbar}\;e^{iS/\hbar-i\mu\pi/2}$ (3.5) | Van Vleck propagator; ray theory |
| $G^R_{\rm sc}\propto(v_av_b)^{-1/2}e^{i\int p\,dx/\hbar}$ (3.7) | fixed-energy Green's function; Fermat |
| $\Delta\varphi_{AB}=q\Phi/\hbar$ (4.3) | Aharonov–Bohm phase |
| $\Phi=n\,h/2e$; $I_c=2I_0\lvert\cos(\pi\Phi/\Phi_s)\rvert$ (4.5), (4.6) | flux quantisation; dc SQUID |
| $K_E=\int\mathcal Dx\,e^{-S_E/\hbar}$, $S_E=\int(\tfrac12m x'^2+V)\,d\tau$ (5.1) | Euclidean path integral; diffusion with absorption |
| $Z=\oint\mathcal Dx\,e^{-S_E/\hbar}$, period $\beta\hbar$ (5.5) | partition function; ring polymer (5.6) |
| $\langle x(\tau)x(0)\rangle\to\sum_n\lvert x_{n0}\rvert^2e^{-(E_n-E_0)\tau/\hbar}$ (5.8) | gaps from imaginary-time correlations |
| $\bar x=a\tanh\tfrac12\omega(\tau-\tau_0)$, $S_0=\tfrac23m\omega a^2$ (6.3) | instanton of the quartic double well |
| $\Delta E=2\hbar\omega\sqrt{6S_0/\pi\hbar}\,e^{-S_0/\hbar}$ (6.7) | tunnel splitting, one loop |
| $\mathcal G(z)=1/m(\omega^2-z^2)$ at $\Omega\pm i\epsilon$, $i\nu_k$ (8.2) to (8.5) | retarded, advanced, thermal and Feynman functions |
| $\hat G=\hat G_0+\hat G_0\hat V_1\hat G$ (8.6) | Dyson equation as a sum over scattering histories |
| $Z_0[J]=Z_0[0]\exp\{\tfrac{1}{2\hbar}\iint JDJ\}$ (9.5) | generating functional of the oscillator; Wick's theorem |
| $\Delta\varphi=-kgT^2$ (W1.2) | light-pulse atom gravimeter |

## Further reading

**Textbooks**

- R. P. Feynman and A. R. Hibbs, *Quantum Mechanics and Path Integrals*, emended edition by D. F. Styer (Dover, 2010), chapters 1 to 3 (construction, free particle, oscillator) and 10 (statistical mechanics).
- L. S. Schulman, *Techniques and Applications of Path Integration* (Wiley, 1981; Dover, 2005): the product formula, vector potentials and the midpoint rule, the semiclassical propagator, and the Aharonov–Bohm effect as a sum over winding numbers.
- J. J. Sakurai and J. Napolitano, *Modern Quantum Mechanics*, sections 2.6 (propagators and path integrals) and 2.7 (potentials and gauge transformations).
- R. Shankar, *Principles of Quantum Mechanics*, 2nd edition, chapters 8 and 21.
- A. Altland and B. Simons, *Condensed Matter Field Theory*, 2nd edition, chapter 3 (path integral, instantons, dissipative tunnelling).
- S. Coleman, *Aspects of Symmetry* (Cambridge, 1985), chapter 7, "The uses of instantons", section 2 and appendices (the double well and its determinant).
- J. Zinn-Justin, *Path Integrals in Quantum Mechanics* (Oxford, 2005).
- M. C. Gutzwiller, *Chaos in Classical and Quantum Mechanics* (Springer, 1990), for the Van Vleck propagator and the trace formula.
- M. E. Peskin and D. V. Schroeder, *An Introduction to Quantum Field Theory*, chapter 9, for the step from Section 9 to fields.

**Papers**

- R. P. Feynman, "Space-time approach to non-relativistic quantum mechanics", Rev. Mod. Phys. 20, 367 (1948).
- J. H. Van Vleck, Proc. Natl. Acad. Sci. USA 14, 178 (1928); I. M. Gel'fand and A. M. Yaglom, J. Math. Phys. 1, 48 (1960); M. C. Gutzwiller, J. Math. Phys. 12, 343 (1971).
- Y. Aharonov and D. Bohm, Phys. Rev. 115, 485 (1959); R. G. Chambers, Phys. Rev. Lett. 5, 3 (1960); A. Tonomura et al., Phys. Rev. Lett. 56, 792 (1986); R. A. Webb et al., Phys. Rev. Lett. 54, 2696 (1985).
- B. S. Deaver and W. M. Fairbank, Phys. Rev. Lett. 7, 43 (1961); R. Doll and M. Näbauer, Phys. Rev. Lett. 7, 51 (1961); R. C. Jaklevic, J. Lambe, A. H. Silver and J. E. Mercereau, Phys. Rev. Lett. 12, 159 (1964).
- M. Kasevich and S. Chu, Phys. Rev. Lett. 67, 181 (1991); P. Storey and C. Cohen-Tannoudji, "The Feynman path integral approach to atomic interferometry. A tutorial", J. Phys. II France 4, 1999 (1994); A. Peters, K. Y. Chung and S. Chu, Nature 400, 849 (1999) and Metrologia 38, 25 (2001).
- C. Overstreet, P. Asenbaum, J. Curti, M. Kim and M. A. Kasevich, "Observation of a gravitational Aharonov–Bohm effect", Science 375, 226 (2022).
- L. Antoni-Micollier et al., "Detecting volcano-related underground mass changes with a quantum gravimeter", Geophys. Res. Lett. 49, e2022GL097814 (2022).
- D. Chandler and P. G. Wolynes, J. Chem. Phys. 74, 4078 (1981); M. Creutz and B. Freedman, "A statistical approach to quantum mechanics", Ann. Phys. 132, 427 (1981); D. M. Ceperley, "Path integrals in the theory of condensed helium", Rev. Mod. Phys. 67, 279 (1995).
- C. F. Wöhler and E. Shuryak, Phys. Lett. B 333, 467 (1994), arXiv:hep-ph/9402287; A. Garg, "Tunnel splittings for one-dimensional potential wells revisited", Am. J. Phys. 68, 430 (2000).
- A. F. Goncharov et al., Science 273, 218 (1996); M. Benoit, D. Marx and M. Parrinello, "Tunnelling and zero-point motion in high-pressure ice", Nature 392, 258 (1998).
- A. P. Drozdov et al., Nature 525, 73 (2015) and Nature 569, 528 (2019), for the superconductivity of H$_3$S and LaH$_{10}$.
- I. Errea et al., Nature 532, 81 (2016), arXiv:1512.02933; I. Errea et al., Nature 578, 66 (2020), arXiv:1907.11916; T. E. Markland and M. Ceriotti, "Nuclear quantum effects enter the mainstream", Nat. Rev. Chem. 2, 0109 (2018), arXiv:1803.01037.
- R. Dashen, "Path integrals for waves in random media", J. Math. Phys. 20, 894 (1979).
