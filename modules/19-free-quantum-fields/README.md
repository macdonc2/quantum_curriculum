# Module 19: Free quantum fields

## Overview

[Module 18](../18-relativistic-qm/README.md) ended with a failure: a relativistic wave equation for one particle has negative-energy solutions, a "probability" density that is not positive, and amplitudes that leak outside the light cone. This module supplies the repair. The wave equation is kept, but its solution is reinterpreted as a field, a dynamical variable at every point of space, and the field is quantised exactly as the elastic chain was in [Module 04](../04-harmonic-oscillator/README.md): expand in normal modes, promote each mode amplitude to a ladder operator. Particles are then the quanta of the modes, in the sense in which phonons are the quanta of sound. Their number is not fixed, they are identical because they are excitations of one field, and the negative-frequency solutions become the creation of antiparticles.

The construction is carried out for the three fields from which the Standard Model is built: the scalar field (spin 0), the Dirac field (spin ½, which must be quantised with anticommutators) and the electromagnetic field (spin 1, with a gauge redundancy to remove). Only free fields are treated: Lagrangians quadratic in the fields, equations of motion linear. Interactions are [Module 20](../20-interacting-fields/README.md). Free fields already contain a good deal of measurable physics: the Casimir force, blackbody radiation, the heat capacity and heat transport of crystals, spontaneous emission, and the photon statistics that distinguish a laser from a lamp.

Green's functions get the fullest treatment, as everywhere in this curriculum. A free field has one retarded Green's function, which is the classical one and knows nothing of $\hbar$, and a family of two-point functions that contain the quantum fluctuations. The Feynman propagator is the member of the family that perturbation theory needs, and Section 3 shows exactly how it differs from the retarded function of seismology: in its boundary conditions, in the complex frequency plane, and in position space.

**Prerequisites.** [Module 04](../04-harmonic-oscillator/README.md) (ladder operators, coherent states, the phonon chain), [Module 11](../11-identical-particles/README.md) (Fock space, commutators and anticommutators), [Module 18](../18-relativistic-qm/README.md) (Lorentz covariance, Klein–Gordon and Dirac equations, plane-wave spinors). Section 3 builds on the propagators of [Module 12](../12-path-integrals/README.md), Section 8, and Section 10 on the golden rule of [Module 08](../08-time-dependent-dynamics/README.md).

**Units.** Natural units, $\hbar=c=1$, with Heaviside–Lorentz electromagnetism, as on the [notation page](../notation.md). Section 9 (phonons) and every number quoted for a laboratory system restore $\hbar$, $c$, $k_B$ and $\varepsilon_0$ explicitly, and say so.

**Learning objectives.** After this module you will be able to

- write the Lagrangian density of an elastic medium and of a relativistic field, derive the field equations, and obtain conserved currents and the stress-energy tensor from Noether's theorem;
- quantise the real scalar field canonically, construct its Fock space, and explain what normal ordering removes and when that is legitimate;
- compute the vacuum two-point function, prove microcausality, and derive the Feynman propagator with its $i\epsilon$ prescription, relating it to the retarded and Euclidean Green's functions;
- derive the Casimir energy with an explicit regulator, show that the result does not depend on it, and correct the ideal result for real metals and finite temperature;
- quantise the Dirac field and show why commutators fail for it; state the spin-statistics theorem and its assumptions;
- quantise the electromagnetic field in Coulomb gauge and say what the Gupta–Bleuler condition does;
- describe a classical wave as a coherent state, estimate the occupation number of a real wave, and predict photon-counting statistics;
- treat phonons as a field theory with a physical cutoff and separate cutoff-dependent from universal quantities;
- derive the spontaneous emission rate from the quantised field.

## Bridge from wave physics

More of this module is classical wave physics than of any other in Part IV.

| Field theory | Wave physics | Where the map fails |
|---|---|---|
| Lagrangian density, Euler–Lagrange equations | Hamilton's principle for an elastic continuum | Nothing fails; Section 1 is continuum mechanics |
| Klein–Gordon equation, mass $m$ | String on an elastic foundation; waveguide mode with cutoff frequency $m$; evanescent below cutoff | Exact for the classical field. The quantum of the field is a particle of rest energy $m$ |
| Stress-energy tensor $T^{\mu\nu}$ | Energy density, energy flux, radiation stress | In a medium the conserved "wave momentum" is pseudomomentum; in vacuum there is no medium and it is momentum (Section 1.3) |
| Mode expansion with $a_{\mathbf p}$, $a^\dagger_{\mathbf p}$ | Normal-mode sum; phonons | Exact for bosons. No classical field has Dirac quanta |
| Retarded function $G_R$ | The impulse response $\delta(t-r)/4\pi r$ | None: it is the same function |
| Feynman propagator $D_F$ | Helmholtz Green's function $e^{i\kappa r}/4\pi r$ | Outgoing for $\omega>0$ but incoming for $\omega<0$; not a causal response function (Section 3.3) |
| Vacuum correlation $\langle0\vert\phi\phi\vert0\rangle$, fluctuation–dissipation theorem | Cross-correlation of a diffuse noise field gives the Green's function (ambient-noise interferometry) | The classical noise spectrum $k_BT$ per mode is replaced by $\tfrac12\hbar\omega\coth(\hbar\omega/2k_BT)$, which does not vanish at $T=0$ |
| Coulomb-gauge photon: two transverse polarisations | A medium that carries S waves only | The longitudinal part is removed by gauge invariance, not by a material property |
| Momentum cutoff $\Lambda$; lattice spacing | Nyquist wavenumber of a grid; Brillouin-zone edge | A crystal has a real cutoff. Whether spacetime has one is unknown, and the theory is arranged so that predictions do not depend on it |

The single idea to carry through is that **a free quantum field is a set of independent harmonic oscillators labelled by wavevector**, and every result below is Module 04 applied mode by mode and then summed. What is new is in the sums: they run over infinitely many modes, some diverge, and learning which divergent quantities are unobservable and which hide a finite measurable remainder (the Casimir force) is the first lesson of field theory. The crystal of Section 9, where nothing diverges, is the reference case.

## 1. Classical field theory, starting from the elastic continuum

### 1.1 From the chain to a Lagrangian density

The chain of Module 04 has the Lagrangian $L=\sum_j\big[\tfrac12M\dot u_j^2-\tfrac12K(u_{j+1}-u_j)^2\big]$. For motions that vary slowly from site to site, write $u_j(t)\to u(x,t)$ with $x=jd$, replace the difference by $d\,\partial_xu$ and the sum by $\int dx/d$:

$$
L=\int dx\,\mathcal L,\qquad
\mathcal L=\tfrac12\rho\,(\partial_tu)^2-\tfrac12\tau\,(\partial_xu)^2 .
\tag{1.1}
$$

**Symbols**

| Symbol | Meaning | Units (SI) |
|---|---|---|
| $u(x,t)$ | displacement field | m |
| $M$, $K$, $d$ | atomic mass, spring constant, lattice spacing | kg, N/m, m |
| $\rho=M/d$ | mass per unit length | kg/m |
| $\tau=Kd$ | stiffness (tension of a string; modulus times area for a rod) | N |
| $\mathcal L$ | Lagrangian density: kinetic minus potential energy per unit length | J/m |

In three dimensions the same construction gives linear elasticity,

$$
\mathcal L=\tfrac12\rho\,\dot u_i\dot u_i-\tfrac12c_{ijkl}\,\partial_iu_j\,\partial_ku_l ,
\tag{1.2}
$$

- $u_i(\mathbf x,t)$: displacement vector (m); $\rho$: mass density ($\text{kg/m}^3$); $c_{ijkl}$: elastic stiffness tensor (Pa), with $\sigma_{ij}=c_{ijkl}\partial_ku_l$ the stress; $\mathcal L$ now in $\text{J/m}^3$.

The dynamical variable is no longer the position of anything. It is a function $u_i(\mathbf x,t)$ in which $\mathbf x$ is a label, the continuous version of the site index $j$. This is what "field" means, and it is the reason position is not an operator in quantum field theory: $\mathbf x$ labels degrees of freedom, as $j$ did.

### 1.2 Euler–Lagrange equations

Let $\phi_a(x)$ denote any set of fields on spacetime, with action $S=\int d^4x\,\mathcal L(\phi_a,\partial_\mu\phi_a)$. Requiring $\delta S=0$ for variations that vanish on the boundary, and integrating by parts once,

$$
\partial_\mu\!\left(\frac{\partial\mathcal L}{\partial(\partial_\mu\phi_a)}\right)-\frac{\partial\mathcal L}{\partial\phi_a}=0 .
\tag{1.3}
$$

**Symbols**

- $x^\mu=(t,\mathbf x)$: spacetime point; $\partial_\mu=\partial/\partial x^\mu=(\partial_t,\nabla)$.
- $\phi_a$: field components, labelled by $a$; $S$: action (units of $\hbar$; dimensionless in natural units).

Applied to (1.2) this gives $\rho\,\ddot u_j=\partial_i\sigma_{ij}$, the elastodynamic equation; applied to (1.1), the wave equation with speed $\sqrt{\tau/\rho}$. The canonical momentum density and the Hamiltonian density are

$$
\pi_a(x)=\frac{\partial\mathcal L}{\partial\dot\phi_a},\qquad
\mathcal H=\pi_a\dot\phi_a-\mathcal L .
\tag{1.4}
$$

- $\pi_a$: momentum density conjugate to $\phi_a$ (for the string $\pi=\rho\,\dot u$, the ordinary momentum per unit length); $\mathcal H$: energy density.

### 1.3 Noether's theorem and the stress-energy tensor

Suppose an infinitesimal change of the fields, $\phi_a\to\phi_a+\varepsilon\,\Delta\phi_a$, changes the Lagrangian density by at most a total divergence, $\mathcal L\to\mathcal L+\varepsilon\,\partial_\mu J^\mu$, without using the equations of motion. Computing the same change by the chain rule and using (1.3),

$$
\varepsilon\,\partial_\mu J^\mu=\frac{\partial\mathcal L}{\partial\phi_a}\varepsilon\Delta\phi_a+\frac{\partial\mathcal L}{\partial(\partial_\mu\phi_a)}\partial_\mu(\varepsilon\Delta\phi_a) =
\varepsilon\,\partial_\mu\!\left(\frac{\partial\mathcal L}{\partial(\partial_\mu\phi_a)}\Delta\phi_a\right),
$$

so that

$$
\partial_\mu j^\mu=0,\qquad j^\mu=\frac{\partial\mathcal L}{\partial(\partial_\mu\phi_a)}\,\Delta\phi_a-J^\mu ,
\qquad Q=\int d^3x\,j^0\ \text{ constant in time.}
\tag{1.5}
$$

**Symbols**

- $\varepsilon$: infinitesimal constant parameter; $\Delta\phi_a$: the change of the field per unit $\varepsilon$; $J^\mu$: the vector whose divergence is the change of $\mathcal L$.
- $j^\mu=(j^0,\mathbf j)$: Noether current (density, flux); $Q$: the conserved charge.

Every continuous symmetry gives a local conservation law. This is the field-theory form of the statement in [Module 10](../10-symmetries/README.md) that generators of symmetries are conserved.

Translations are the most important case. Under $x^\nu\to x^\nu-\varepsilon^\nu$ every field changes by $\varepsilon^\nu\partial_\nu\phi_a$ and $\mathcal L$, having no explicit dependence on $x$, by $\varepsilon^\nu\partial_\nu\mathcal L=\varepsilon^\nu\partial_\mu(\delta^\mu_\nu\mathcal L)$. There are four currents, one for each $\nu$:

$$
T^\mu{}_\nu=\frac{\partial\mathcal L}{\partial(\partial_\mu\phi_a)}\,\partial_\nu\phi_a-\delta^\mu_\nu\,\mathcal L,\qquad \partial_\mu T^\mu{}_\nu=0 .
\tag{1.6}
$$

- $T^\mu{}_\nu$: canonical stress-energy tensor. $T^0{}_0=\mathcal H$ is the energy density, $T^i{}_0$ the energy flux, $-T^0{}_i$ the density of the momentum conjugate to translations, and $-T^j{}_i$ its flux (the stress).

For the string (1.1), with $\mathcal E\equiv T^t{}_t$, $S\equiv T^x{}_t$ and $g\equiv-T^t{}_x$,

$$
\mathcal E=\tfrac12\rho\,u_t^2+\tfrac12\tau\,u_x^2,\qquad S=-\tau\,u_x\,u_t,\qquad g=-\rho\,u_t\,u_x,\qquad \partial_t\mathcal E+\partial_xS=0,\quad\partial_tg+\partial_x\mathcal E=0 .
\tag{1.7}
$$

- $u_t,u_x$: partial derivatives of $u$; $\mathcal E$: energy density (J/m); $S$: power transmitted in the $+x$ direction (W); $g$: wave momentum density (kg/s).

The first conservation law is the energy equation every seismologist knows: $S=-\tau u_xu_t$ is force times velocity. The second says that a wave carries a momentum-like quantity whose flux is the energy density (radiation stress). For a wave $u=f(x-ct)$ one finds $g=\mathcal E/c$.

Here the analogy with relativistic fields needs care. In a medium there are two distinct translation symmetries. Shifting the material, $u\to u+\text{const}$, gives conservation of the true momentum $\rho\,u_t$. Shifting the wave pattern relative to the material, $u(x)\to u(x-\varepsilon)$, is a symmetry only because the medium is homogeneous, and gives $g$, the **pseudomomentum**. The crystal momentum $\hbar k$ of a phonon is its quantum. A relativistic field in vacuum has no medium behind it, the second symmetry is translation of space itself, and $-T^0{}_i$ is the momentum, with no qualification.

### 1.4 The relativistic scalar field

From here on $\hbar=c=1$ and the metric is $\eta_{\mu\nu}=\operatorname{diag}(+,-,-,-)$. The simplest Lorentz-invariant Lagrangian for one real field is

$$
\mathcal L=\tfrac12\,\partial_\mu\phi\,\partial^\mu\phi-\tfrac12m^2\phi^2=\tfrac12\dot\phi^2-\tfrac12(\nabla\phi)^2-\tfrac12m^2\phi^2 ,
\tag{1.8}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\phi(x)$ | real scalar field | mass dimension 1 |
| $m$ | mass parameter | mass dimension 1 |
| $\mathcal L$ | Lagrangian density | mass dimension 4 |

(The action $\int d^4x\,\mathcal L$ is dimensionless and $d^4x$ has dimension $-4$, which fixes the dimension of $\phi$.) Equation (1.3) gives the Klein–Gordon equation, and (1.4) and (1.6) give

$$
(\partial_\mu\partial^\mu+m^2)\,\phi=0,\qquad \pi=\dot\phi,\qquad
\mathcal H=\tfrac12\pi^2+\tfrac12(\nabla\phi)^2+\tfrac12m^2\phi^2,\qquad P^i=\int d^3x\,T^{0i}=-\int d^3x\,\pi\,\partial_i\phi .
\tag{1.9}
$$

- $\partial_\mu\partial^\mu=\partial_t^2-\nabla^2$; $\pi$: conjugate momentum density (mass dimension 2); $\mathcal H$: energy density (mass dimension 4); $P^i$: total momentum.

For the scalar field the canonical tensor (1.6) with its index raised, $T^{\mu\nu}=\partial^\mu\phi\,\partial^\nu\phi-\eta^{\mu\nu}\mathcal L$, is symmetric. That is not automatic. Noether's theorem fixes a current only up to the addition of an identically conserved piece, $T^{\mu\nu}\to T^{\mu\nu}+\partial_\lambda B^{\lambda\mu\nu}$ with $B^{\lambda\mu\nu}=-B^{\mu\lambda\nu}$, which changes neither the conservation law nor the total charges $P^\nu$. For fields with spin (the electromagnetic field of Section 7 is the standard case) the canonical tensor is neither symmetric nor gauge invariant, and this freedom is used to replace it by the symmetric (Belinfante) tensor, whose components are the familiar energy density and Poynting vector. The symmetric tensor is the one for which the angular-momentum density is $x^\mu T^{0\nu}-x^\nu T^{0\mu}$, the Noether current of rotations and boosts, and it is the one that acts as the source of gravity.

- $B^{\lambda\mu\nu}$: any tensor field antisymmetric in its first two indices (mass dimension 3); $\partial_\mu\partial_\lambda B^{\lambda\mu\nu}=0$ identically.

Plane waves $e^{-i(\omega t-\mathbf k\cdot\mathbf x)}$ solve it when

$$
\omega^2=\lvert\mathbf k\rvert^2+m^2 .
\tag{1.10}
$$

- $\omega$, $\mathbf k$: angular frequency and wavevector (both mass dimension 1).

Classically this is the string (1.1) with an added restoring force $-m^2\phi$ at every point: a string on an elastic foundation, or a waveguide mode with cutoff frequency $m$. Phase velocity $\omega/k>1$, group velocity $k/\omega<1$, and no propagation below $\omega=m$, where a static source produces the evanescent field $e^{-mr}/4\pi r$. Nothing about (1.8) is quantum and nothing about it describes one particle. The energy density $\mathcal H$ is positive whatever the sign of $\omega$, so the negative-frequency solutions that wrecked the single-particle interpretation in Module 18 are harmless for a field: a real standing wave always contains both signs.

## 2. Canonical quantisation of the real scalar field

### 2.1 Commutation relations

The chain was quantised by $[\hat u_j,\hat p_l]=i\hbar\,\delta_{jl}$. In the continuum limit $p_j/d\to\pi(x)$ and $\delta_{jl}/d\to\delta(x-y)$, so the field and its conjugate momentum density at equal times obey

$$
[\phi(t,\mathbf x),\pi(t,\mathbf y)]=i\,\delta^3(\mathbf x-\mathbf y),\qquad
[\phi(t,\mathbf x),\phi(t,\mathbf y)]=[\pi(t,\mathbf x),\pi(t,\mathbf y)]=0 .
\tag{2.1}
$$

- $\phi(t,\mathbf x)$, $\pi(t,\mathbf x)$: now Heisenberg-picture operators (hats are dropped from here on); $\delta^3$: three-dimensional delta function (mass dimension 3).

The Hamiltonian is $H=\int d^3x\,\mathcal H$ with $\mathcal H$ from (1.9). That is the whole definition of the theory. Everything else is the solution of it.

### 2.2 Mode expansion

Fourier transforming in space, $\phi(t,\mathbf x)=\int\!\frac{d^3p}{(2\pi)^3}\,\tilde\phi(t,\mathbf p)\,e^{i\mathbf p\cdot\mathbf x}$, turns the Klein–Gordon equation into $\ddot{\tilde\phi}=-(\lvert\mathbf p\rvert^2+m^2)\tilde\phi$: an independent oscillator for every $\mathbf p$, of frequency $E_{\mathbf p}=\sqrt{\lvert\mathbf p\rvert^2+m^2}$. Introducing ladder operators for each, as in Module 04 (2.1) with "mass" 1 and frequency $E_{\mathbf p}$,

$$
\phi(x)=\int\!\frac{d^3p}{(2\pi)^3}\,\frac{1}{\sqrt{2E_{\mathbf p}}}\Big(a_{\mathbf p}\,e^{-ip\cdot x}+a_{\mathbf p}^\dagger\,e^{ip\cdot x}\Big)\Big\vert_{p^0=E_{\mathbf p}},
\qquad
[a_{\mathbf p},a_{\mathbf q}^\dagger]=(2\pi)^3\delta^3(\mathbf p-\mathbf q),\quad[a_{\mathbf p},a_{\mathbf q}]=0 .
\tag{2.2}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\mathbf p$ | wavevector of the mode, equal to the momentum of its quantum | mass dimension 1 |
| $E_{\mathbf p}=\sqrt{\lvert\mathbf p\rvert^2+m^2}$ | mode frequency, equal to the energy of its quantum | mass dimension 1 |
| $p\cdot x=E_{\mathbf p}t-\mathbf p\cdot\mathbf x$ | Lorentz-invariant phase | dimensionless |
| $a_{\mathbf p}$, $a_{\mathbf p}^\dagger$ | annihilation and creation operators of mode $\mathbf p$ | mass dimension $-3/2$ |

The momentum density is $\pi=\dot\phi$, that is, (2.2) with each term multiplied by $\mp iE_{\mathbf p}$. To check (2.1), insert both expansions at $t=0$:

$$
\begin{aligned}
[\phi(\mathbf x),\pi(\mathbf y)]&=\int\!\frac{d^3p\,d^3q}{(2\pi)^6}\frac{-i}{2}\sqrt{\frac{E_{\mathbf q}}{E_{\mathbf p}}}\Big(-[a_{\mathbf p},a^\dagger_{\mathbf q}]e^{i(\mathbf p\cdot\mathbf x-\mathbf q\cdot\mathbf y)}+[a^\dagger_{\mathbf p},a_{\mathbf q}]e^{-i(\mathbf p\cdot\mathbf x-\mathbf q\cdot\mathbf y)}\Big)\\
&=\frac{i}{2}\int\!\frac{d^3p}{(2\pi)^3}\Big(e^{i\mathbf p\cdot(\mathbf x-\mathbf y)}+e^{-i\mathbf p\cdot(\mathbf x-\mathbf y)}\Big)=i\,\delta^3(\mathbf x-\mathbf y).
\end{aligned}
$$

The positive-frequency part of the field, $e^{-ip\cdot x}$, multiplies an annihilation operator and the negative-frequency part a creation operator. This is the resolution of the negative-energy problem, and it is forced: $\phi$ is Hermitian, so both must appear.

**Discrete modes.** In a periodic box of volume $V$ the same expansion reads

$$
\phi(x)=\sum_{\mathbf k}\frac{1}{\sqrt{2\omega_{\mathbf k}V}}\Big(a_{\mathbf k}e^{-ik\cdot x}+a^\dagger_{\mathbf k}e^{ik\cdot x}\Big),\qquad[a_{\mathbf k},a^\dagger_{\mathbf k'}]=\delta_{\mathbf k\mathbf k'},
\qquad\sum_{\mathbf k}\leftrightarrow V\!\int\!\frac{d^3k}{(2\pi)^3}.
\tag{2.3}
$$

- $V$: quantisation volume (mass dimension $-3$); $\mathbf k=2\pi\mathbf n/V^{1/3}$ with integer $\mathbf n$; $a_{\mathbf k}$ here is dimensionless and equals the continuum $a_{\mathbf k}$ divided by $\sqrt V$; $\omega_{\mathbf k}\equiv E_{\mathbf k}$.

With $\hbar$ restored and $\phi=\sqrt\rho\,u$ this is the phonon expansion of Module 04 (10.6): the factor $1/\sqrt{2\omega V}$ is $\sqrt{\hbar/2\rho V\omega}$, the zero-point amplitude of a mode of mass $\rho V$. Results below are quoted in whichever normalisation is shorter.

### 2.3 The Hamiltonian, the vacuum energy and normal ordering

Substituting (2.2) in $H=\int d^3x\,\mathcal H$ and doing the $\mathbf x$ integral (the cross terms $a_{\mathbf p}a_{-\mathbf p}$ cancel between the three parts of $\mathcal H$ because $-E_{\mathbf p}^2+\lvert\mathbf p\rvert^2+m^2=0$),

$$
H=\int\!\frac{d^3p}{(2\pi)^3}\,\frac{E_{\mathbf p}}{2}\Big(a^\dagger_{\mathbf p}a_{\mathbf p}+a_{\mathbf p}a^\dagger_{\mathbf p}\Big) =
\int\!\frac{d^3p}{(2\pi)^3}\,E_{\mathbf p}\,a^\dagger_{\mathbf p}a_{\mathbf p}\;+\;V\!\int\!\frac{d^3p}{(2\pi)^3}\,\frac{E_{\mathbf p}}{2},
\tag{2.4}
$$

where $[a_{\mathbf p},a^\dagger_{\mathbf p}]=(2\pi)^3\delta^3(0)=V$ was used (set $\mathbf p=\mathbf q$ in $\int d^3x\,e^{i(\mathbf p-\mathbf q)\cdot\mathbf x}$). The second term is the sum of the zero-point energies $\tfrac12E_{\mathbf p}$ of all the oscillators. It is infinite twice over. The factor $V$ is harmless: the energy density is the sensible quantity. The integral is a real divergence. Cut off at $\lvert\mathbf p\rvert=\Lambda\gg m$,

$$
\rho_{\rm vac}=\int^{\Lambda}\!\frac{d^3p}{(2\pi)^3}\,\frac{E_{\mathbf p}}{2}\simeq\frac{\Lambda^4}{16\pi^2}.
\tag{2.5}
$$

- $\rho_{\rm vac}$: zero-point energy density of the vacuum (mass dimension 4); $\Lambda$: momentum cutoff (mass dimension 1).

It comes from modes of arbitrarily short wavelength, the field-theory version of the $(2/\pi)\hbar\sqrt{K/M}$ per atom of the chain, which is finite only because the chain has a shortest wavelength.

Without gravity only energy differences are observable, and the constant is discarded. The bookkeeping device is **normal ordering**: in any product, write all creation operators to the left of all annihilation operators, denoted by colons, so that ${:}a\,a^\dagger{:}=a^\dagger a$ and

$$
{:}H{:}=\int\!\frac{d^3p}{(2\pi)^3}\,E_{\mathbf p}\,a^\dagger_{\mathbf p}a_{\mathbf p},\qquad
\mathbf P={:}{-\!\int\! d^3x\,\pi\nabla\phi}{:}=\int\!\frac{d^3p}{(2\pi)^3}\,\mathbf p\,a^\dagger_{\mathbf p}a_{\mathbf p}.
\tag{2.6}
$$

- ${:}\ {:}$: normal ordering; $\mathbf P$: total momentum operator.

Three remarks bound what this step means. First, it is a choice of the zero of energy and nothing more; it cannot change any commutator or any energy difference. Second, the zero-point energy depends on the boundary conditions of the field, and its *change* when boundaries move is finite and measurable (Section 5). Third, gravity couples to energy itself, not to differences. Taken at face value (2.5) with $\Lambda$ at the Planck mass exceeds the observed dark-energy density, $\rho_{\rm DE}\approx(2.2\ \text{meV})^4$ (about $5\times10^{-10}\ \text{J/m}^3$), by a factor of about $10^{120}$, and a cutoff as low as 8 meV would already saturate it. Why the vacuum gravitates so little is unsolved as of 2026 ([Module 22](../22-renormalization-eft/README.md), [Module 30](../30-frontiers/README.md)).

### 2.4 Fock space and particles

The vacuum $\lvert0\rangle$ is the state annihilated by every $a_{\mathbf p}$. From (2.6), $[H,a^\dagger_{\mathbf p}]=E_{\mathbf p}a^\dagger_{\mathbf p}$ and $[\mathbf P,a^\dagger_{\mathbf p}]=\mathbf p\,a^\dagger_{\mathbf p}$, so

$$
\lvert\mathbf p\rangle=\sqrt{2E_{\mathbf p}}\;a^\dagger_{\mathbf p}\lvert0\rangle,\qquad
H\lvert\mathbf p\rangle=E_{\mathbf p}\lvert\mathbf p\rangle,\quad\mathbf P\lvert\mathbf p\rangle=\mathbf p\lvert\mathbf p\rangle,\qquad
\langle\mathbf p\vert\mathbf q\rangle=2E_{\mathbf p}(2\pi)^3\delta^3(\mathbf p-\mathbf q).
\tag{2.7}
$$

- $\lvert\mathbf p\rangle$: one-quantum state, with the relativistic normalisation of the notation page (the factor $2E_{\mathbf p}$ makes $\langle\mathbf p\vert\mathbf q\rangle$ Lorentz invariant, because $d^3p/2E_{\mathbf p}$ is).

This state has energy $\sqrt{\lvert\mathbf p\rvert^2+m^2}$ and momentum $\mathbf p$: the relation between energy and momentum of a relativistic particle of mass $m$. The state $a^\dagger_{\mathbf p}a^\dagger_{\mathbf q}\lvert0\rangle$ has energy $E_{\mathbf p}+E_{\mathbf q}$ and is symmetric under $\mathbf p\leftrightarrow\mathbf q$ because the creation operators commute. The space spanned by all such states is the bosonic Fock space of Module 11, and the quanta are identical bosons. Their indistinguishability is no longer a postulate: there is one field, and "two particles" means the second excited level of its modes. The operator $N=\int\!\frac{d^3p}{(2\pi)^3}a^\dagger_{\mathbf p}a_{\mathbf p}$ counts them and commutes with $H$ here, but nothing protects it once interactions are added, which is how particle creation enters.

Two properties separate these particles from those of Modules 01–12.

*The field is not a wavefunction.* $\phi(x)$ is an operator. The one-particle wavefunction, when one wants it, is the matrix element $\langle0\vert\phi(x)\vert\mathbf p\rangle=e^{-ip\cdot x}$.

*There is no position eigenstate.* $\phi(\mathbf x)\lvert0\rangle$ is a superposition of one-particle states of all momenta and is the nearest thing to "a particle at $\mathbf x$", but two such states at different points are not orthogonal: their overlap is the function $D$ of (3.1), which falls off only over a Compton wavelength $1/m$. A relativistic particle cannot be localised more sharply than that, and the attempt to do so (energies above $m$) makes pairs. The observable local quantities are fields, and averages of fields over finite regions.

## 3. Two-point functions, causality and the Feynman propagator

### 3.1 The vacuum correlation function

Insert (2.2) into $\langle0\vert\phi(x)\phi(y)\vert0\rangle$. Only the term $a_{\mathbf p}a^\dagger_{\mathbf q}$ survives, and

$$
D(x-y)\equiv\langle0\vert\phi(x)\phi(y)\vert0\rangle=\int\!\frac{d^3p}{(2\pi)^3}\,\frac{1}{2E_{\mathbf p}}\,e^{-ip\cdot(x-y)} .
\tag{3.1}
$$

- $D(x-y)$: vacuum two-point (Wightman) function, mass dimension 2. It is the amplitude to create a quantum at $y$ and absorb it at $x$, and equally the covariance of the field's vacuum fluctuations at the two points.

It depends only on $x-y$ (translation invariance) and is Lorentz invariant, because $d^3p/2E_{\mathbf p}$ and $p\cdot x$ are. At equal times, doing the angular integral,

$$
D(0,\mathbf r)=\frac{1}{4\pi^2r}\int_0^\infty\!\frac{p\,\sin pr}{\sqrt{p^2+m^2}}\,dp=\frac{m}{4\pi^2r}\,K_1(mr),
\tag{3.2}
$$

- $\mathbf r=\mathbf x-\mathbf y$, $r=\lvert\mathbf r\rvert$: spatial separation (mass dimension $-1$); $p=\lvert\mathbf p\rvert$; $K_0$, $K_1$: modified Bessel functions of the second kind (dimensionless).

The integral follows from $K_0(mr)=\int_0^\infty\cos(pr)\,(p^2+m^2)^{-1/2}dp$ and $K_0'=-K_1$. Lorentz invariance extends this to any spacelike separation:

$$
D(x-y)=\frac{m}{4\pi^2\sigma}K_1(m\sigma)\ \xrightarrow{\ m\sigma\ll1\ }\ \frac{1}{4\pi^2\sigma^2},\qquad
D\ \xrightarrow{\ m\sigma\gg1\ }\ \frac{m^2}{4\pi^2}\sqrt{\frac{\pi}{2}}\,\frac{e^{-m\sigma}}{(m\sigma)^{3/2}},
\qquad\sigma=\sqrt{-(x-y)^2}.
\tag{3.3}
$$

**Symbols**

- $\sigma$: proper distance between the points, real for spacelike separation, $(x-y)^2=(x^0-y^0)^2-\lvert\mathbf x-\mathbf y\rvert^2<0$.

For timelike separation the same formula holds with $\sigma\to i\tau$ and the time given a small negative imaginary part; the result is an oscillating Hankel function (script 03). In one space dimension the equal-time correlator is

$$
\langle0\vert\phi(0,x)\phi(0,0)\vert0\rangle_{1+1}=\int\!\frac{dk}{2\pi}\frac{e^{ikx}}{2\sqrt{k^2+m^2}}=\frac{1}{2\pi}K_0(m\lvert x\rvert),
\tag{3.4}
$$

- $x$: separation along the line (mass dimension $-1$); $k$: wavenumber (mass dimension 1). In $1+1$ dimensions the field is dimensionless, and so is this correlator.

Script 01 reproduces (3.4) from a chain of oscillators.

Two consequences. The vacuum is not empty of structure: field values at different points are correlated, as a power law for a massless field and over a Compton wavelength for a massive one. And $D(0)=\int d^3p/[(2\pi)^32E_{\mathbf p}]$ diverges: the field at a point has infinite variance. A quantum field is an operator-valued distribution, and only its averages against smooth functions are operators with finite fluctuations. For a massless field averaged with a Gaussian of width $s$, $\langle\phi_s^2\rangle=1/(8\pi^2s^2)$ (Problem 3): the smaller the probe, the larger the vacuum noise it sees.

### 3.2 Microcausality and the retarded Green's function

The commutator of two fields at arbitrary points follows from (2.2) and is a c-number:

$$
[\phi(x),\phi(y)]=D(x-y)-D(y-x).
\tag{3.5}
$$

If $x-y$ is spacelike there is a frame in which $x^0=y^0$, and in that frame a rotation by $\pi$ takes $\mathbf x-\mathbf y$ to its negative. So a continuous Lorentz transformation carries $x-y$ to $y-x$, and since $D$ is invariant the two terms cancel:

$$
[\phi(x),\phi(y)]=0\qquad\text{for }(x-y)^2<0 .
\tag{3.6}
$$

(No symbols beyond (3.1).) For timelike separation no continuous Lorentz transformation reverses the time order, and the commutator does not vanish. Equation (3.6) is **microcausality**: observables built from the field in spacelike-separated regions commute, so a measurement in one cannot change the statistics of the other. It is the precise sense in which the theory is causal, and it coexists with $D\neq0$ outside the light cone. The vacuum correlations (3.3) are correlations in a state, like those of an entangled pair in [Module 13](../13-density-matrices-entanglement/README.md); they cannot be used to signal, because signalling is governed by the commutator. The amplitude that leaked out of the light cone in Module 18 is still present, in $D$, but it has changed its meaning.

The commutator also gives the response of the field to a source. Add $j(x)\phi(x)$ to $\mathcal L$; the field equation becomes $(\partial^2+m^2)\phi=j$, still linear, with the exact operator solution

$$
\phi(x)=\phi_{\rm free}(x)+\int d^4y\,G_R(x-y)\,j(y),\qquad
G_R(x-y)=i\,\theta(x^0-y^0)\,[\phi(x),\phi(y)],\qquad(\partial^2+m^2)\,G_R=\delta^4(x-y).
\tag{3.7}
$$

**Symbols**

- $j(x)$: classical source density (mass dimension 3); $\phi_{\rm free}$: the field in the absence of the source.
- $G_R$: retarded Green's function of the Klein–Gordon operator (mass dimension 2); $\theta$: unit step. (Peskin and Schroeder's $D_R$ equals $-iG_R$.)

For $m=0$ it is $G_R=\delta(t-r)/4\pi r$, the Green's function of the wave equation. In one space dimension it is $\tfrac12\theta(t-\lvert x\rvert)J_0\big(m\sqrt{t^2-x^2}\big)$, the dispersive wake of a string on an elastic foundation (script 01). Because the commutator is a c-number, $G_R$ is the same in every state and contains no $\hbar$: **the linear response of a free quantum field is the classical Green's function, exactly.** Everything quantum is in the fluctuations, to which the commutator is blind.

### 3.3 The Feynman propagator

Perturbation theory ([Module 20](../20-interacting-fields/README.md)) needs the vacuum expectation value of the time-ordered product,

$$
D_F(x-y)\equiv\langle0\vert\mathsf T\,\phi(x)\phi(y)\vert0\rangle=\theta(x^0-y^0)\,D(x-y)+\theta(y^0-x^0)\,D(y-x),
\tag{3.8}
$$

- $\mathsf T$: time ordering, later operator to the left; $D_F$: Feynman propagator (mass dimension 2).

It has a compact four-dimensional form. Consider

$$
D_F(x-y)=\int\!\frac{d^4p}{(2\pi)^4}\,\frac{i}{p^2-m^2+i\epsilon}\,e^{-ip\cdot(x-y)},
\tag{3.9}
$$

- $p^\mu=(p^0,\mathbf p)$: integration variable, *not* restricted to $p^0=E_{\mathbf p}$; $p^2=(p^0)^2-\lvert\mathbf p\rvert^2$; $\epsilon\to0^+$.

The denominator vanishes at $p^0=\pm\sqrt{E_{\mathbf p}^2-i\epsilon}\simeq\pm(E_{\mathbf p}-i\epsilon/2E_{\mathbf p})$: the pole at $+E_{\mathbf p}$ lies just below the real axis and the pole at $-E_{\mathbf p}$ just above. For $x^0>y^0$ the factor $e^{-ip^0(x^0-y^0)}$ decays in the lower half-plane; closing the contour there (clockwise, a factor $-2\pi i$) picks up the pole at $+E_{\mathbf p}$,

$$
\int\!\frac{dp^0}{2\pi}\frac{i\,e^{-ip^0(x^0-y^0)}}{(p^0-E_{\mathbf p})(p^0+E_{\mathbf p})}\ \to\ \frac{e^{-iE_{\mathbf p}(x^0-y^0)}}{2E_{\mathbf p}},
$$

which is the integrand of $D(x-y)$. For $x^0<y^0$ the contour closes above, picks up $-E_{\mathbf p}$, and gives $D(y-x)$ after $\mathbf p\to-\mathbf p$. So (3.9) equals (3.8). Acting with the Klein–Gordon operator on (3.9) multiplies the integrand by $-(p^2-m^2)$:

$$
(\partial^2+m^2)\,D_F(x-y)=-i\,\delta^4(x-y).
\tag{3.10}
$$

So $iD_F$ is a Green's function of the same operator as $G_R$. The four ways of passing the two poles give four Green's functions:

| Prescription | Poles of the $p^0$ integrand | Result | Vanishes for |
|---|---|---|---|
| retarded, $p^0\to p^0+i\epsilon$ | both below the axis | $G_R=i\theta(x^0-y^0)[\phi(x),\phi(y)]$ | $x^0<y^0$, and outside the light cone |
| advanced, $p^0\to p^0-i\epsilon$ | both above | $G_A(x-y)=G_R(y-x)$ | $x^0>y^0$, and outside the light cone |
| Feynman, $m^2\to m^2-i\epsilon$ | $+E_{\mathbf p}$ below, $-E_{\mathbf p}$ above | $iD_F$, time-ordered | nowhere |
| anti-time-ordered, $m^2\to m^2+i\epsilon$ | $+E_{\mathbf p}$ above, $-E_{\mathbf p}$ below | $-iD_F^*$ | nowhere |

They differ by solutions of the homogeneous equation. In particular, from (3.5), (3.7) and (3.8),

$$
D_F(x-y)=-i\,G_R(x-y)+D(y-x).
\tag{3.11}
$$

(No new symbols.) The Feynman function is the classical causal response plus a homogeneous solution, and the homogeneous solution is the vacuum fluctuation. That is the content of the statement that $D_F$ "knows about the vacuum".

**The boundary condition in wave language.** Fourier transform (3.9) in time only. The remaining momentum integral is the Helmholtz problem, and

$$
\tilde D_F(\omega,r)=\int\!\frac{d^3p}{(2\pi)^3}\frac{i\,e^{i\mathbf p\cdot\mathbf r}}{\omega^2-\lvert\mathbf p\rvert^2-m^2+i\epsilon}=\frac{-i}{4\pi r}\,e^{i\kappa r},\qquad
\kappa=\sqrt{\omega^2-m^2+i\epsilon},\quad\operatorname{Im}\kappa>0 .
\tag{3.12}
$$

- $\tilde D_F(\omega,r)=\int dt\,e^{i\omega t}D_F(t,r)$ (mass dimension 1); $\kappa$: complex radial wavenumber.

For $\omega>m$ this is $e^{i\lvert k\rvert r}$ with time dependence $e^{-i\omega t}$: an outgoing wave, the Sommerfeld radiation condition, identical to the retarded function. For $\lvert\omega\rvert<m$ it is evanescent. For $\omega<-m$ the Feynman function is *again* $e^{+i\lvert k\rvert r}$, because it depends on $\omega^2$, whereas the retarded function, with $\kappa_R=\sqrt{(\omega+i\epsilon)^2-m^2}$, has $e^{-i\lvert k\rvert r}$ there. With $e^{-i\omega t}$ and $\omega<0$, $e^{+i\lvert k\rvert r}$ is a wave whose phase fronts move inward. So:

> **The Feynman propagator is retarded for positive frequencies and advanced for negative frequencies.**

A classical response function must be real in the time domain, which ties $\omega$ to $-\omega$ by complex conjugation and forces the retarded choice for both. The Feynman function is not a response function. It is complex in the time domain; in each mode it is $e^{-iE\lvert t\rvert}/2E$, positive frequencies towards the future and negative frequencies towards the past. Its boundary condition is the selection of the vacuum: giving time a small negative imaginary part, $t\to t(1-i\epsilon)$, damps every state relative to the ground state (Module 12, Section 8.2), and that rotation is the $i\epsilon$ of (3.9). Carrying the rotation all the way, $p^0\to ip^4$, crosses no pole and turns (3.9) into the Euclidean Green's function $\int\!\frac{d^4p_E}{(2\pi)^4}e^{ip_E\cdot x}/(p_E^2+m^2)=mK_1(m\lvert x\rvert)/4\pi^2\lvert x\rvert$, which is unique because the Euclidean operator $-\nabla_4^2+m^2$ is positive. At spacelike separation this is (3.3) again: the Feynman propagator is the analytic continuation of the unique Euclidean one.

**One analytic function.** At fixed $\mathbf p$ the field is one oscillator, and in the complex frequency plane all four functions of the table are boundary values of a single function, the resolvent of that oscillator (Module 12, (8.2), with unit mass and frequency $E_{\mathbf p}$):

$$
\mathcal G_{\mathbf p}(z)=\frac{1}{E_{\mathbf p}^2-z^2},\qquad
\tilde G_R=\mathcal G_{\mathbf p}(\omega+i\epsilon),\quad
\tilde G_A=\mathcal G_{\mathbf p}(\omega-i\epsilon),\quad
i\tilde D_F=\mathcal G_{\mathbf p}\big(\omega+i\epsilon\,\operatorname{sgn}\omega\big).
$$

**Symbols**

- $z$: complex frequency (mass dimension 1); $\mathcal G_{\mathbf p}(z)$: Green's function of the mode $\mathbf p$ (mass dimension $-2$), analytic except for poles at $z=\pm E_{\mathbf p}$.
- $\tilde G_R$, $\tilde G_A$, $\tilde D_F$: here the Fourier transforms in both time and space, functions of real $\omega$ and of $\mathbf p$.

The retarded function is the value just above the real axis, the advanced function the value just below, and the Feynman function approaches the axis from above for $\omega>0$ and from below for $\omega<0$ (the anti-time-ordered function does the opposite). The discontinuity across the axis,

$$
\mathcal G_{\mathbf p}(\omega+i\epsilon)-\mathcal G_{\mathbf p}(\omega-i\epsilon)=2i\operatorname{Im}\tilde G_R=2\pi i\,\operatorname{sgn}(\omega)\,\delta(\omega^2-E_{\mathbf p}^2),
$$

(no new symbols) is the spectral function. It is the Fourier transform of the commutator (3.5), it is the same in every state, and Section 3.4 shows that the fluctuations are obtained from it by multiplying by a thermal factor.

In momentum space the propagator has a single feature, the pole at $p^2=m^2$. With interactions the exact two-point function keeps the spectral (Källén–Lehmann) form $\int_0^\infty d\mu^2\,\rho(\mu^2)\,D_F(x-y;\mu^2)$, a superposition of free propagators of mass $\mu$ with a weight $\rho(\mu^2)\ge0$ that is positive because the states have positive norm; the free field has $\rho=\delta(\mu^2-m^2)$. The pole remains at the physical mass of each stable particle, and a branch cut opens at the lowest multi-particle threshold, $p^2\ge(2m)^2$ where two-particle states begin (or $(3m)^2$ if a symmetry such as $\phi\to-\phi$ forbids the field from creating two particles): the dictionary of Modules 09 and 12 (pole, discrete state; cut, continuum; pole on the second sheet, resonance) carries over unchanged, with $p^2$ in the role of the energy.

### 3.4 Fluctuations and response: the vacuum as a noise source

For one mode the symmetrised correlation in a thermal state is $C(t)=\tfrac12\langle\{\tilde\phi(t),\tilde\phi(0)\}\rangle=(\bar n+\tfrac12)\cos(Et)/E$ with $2\bar n+1=\coth(E/2T)$, while the response is $G_R(t)=\theta(t)\sin(Et)/E$. In the frequency domain, summed over modes,

$$
\tilde C_T(\omega;\mathbf x,\mathbf y)=\coth\!\Big(\frac{\omega}{2T}\Big)\operatorname{Im}\tilde G_R(\omega;\mathbf x,\mathbf y)
\ \xrightarrow{\ T\gg\lvert\omega\rvert\ }\ \frac{2T}{\omega}\operatorname{Im}\tilde G_R,
\qquad\text{i.e.}\quad\partial_tC_T(t)=-T\,\big[G_R(t)-G_R(-t)\big].
\tag{3.13}
$$

**Symbols**

- $C_T(t;\mathbf x,\mathbf y)=\tfrac12\langle\{\phi(t,\mathbf x),\phi(0,\mathbf y)\}\rangle_T$: symmetrised correlation function at temperature $T$ (energy units, $k_B=1$); tildes denote $\int dt\,e^{i\omega t}$; $\bar n=(e^{E/T}-1)^{-1}$.

This is the fluctuation–dissipation theorem. Its classical limit is the relation on which ambient-noise seismology rests: the time derivative of the cross-correlation of an equipartitioned noise field at two receivers is the Green's function between them. The quantum theorem differs only in the noise spectrum, $\tfrac12\omega\coth(\omega/2T)$ per mode instead of $T$. At $T=0$ the spectrum is $\tfrac12\lvert\omega\rvert$: the vacuum is a noise source with a spectrum that rises linearly with frequency, and $D(x-y)$ is its cross-correlation. With $\hbar$ restored the weight is $\tfrac12\hbar\lvert\omega\rvert$, which is why this noise is absent from every classical treatment.

### 3.5 The vacuum is entangled

The vacuum is a Gaussian state, fixed by the equal-time correlators $X(\mathbf x,\mathbf y)=\langle\phi\phi\rangle$ and $P(\mathbf x,\mathbf y)=\langle\pi\pi\rangle$. Because $D\neq0$ at spacelike separation, the vacuum is not a product state over regions of space. The state of a region $A$ alone is mixed, with entropy

$$
S_A=\sum_k\Big[(\nu_k+\tfrac12)\ln(\nu_k+\tfrac12)-(\nu_k-\tfrac12)\ln(\nu_k-\tfrac12)\Big],\qquad\nu_k^2\in\operatorname{spec}\big(X_AP_A\big),
\tag{3.14}
$$

- $X_A$, $P_A$: the correlators restricted to points in $A$ (on a lattice, finite matrices); $\nu_k\ge\tfrac12$: symplectic eigenvalues, each the $\bar n+\tfrac12$ of an effective thermal oscillator (Module 04, (10.8); [Module 15](../15-entanglement-theory/README.md), Section 8); $S_A$: entanglement entropy in nats.

Script 04 evaluates this on lattices: $S_A$ grows as the logarithm of the size of $A$ for a massless field in one dimension and in proportion to the boundary of $A$, not its volume, in two. This "area law" (Bombelli et al. 1986; Srednicki 1993) is the subject of [Module 27](../27-entanglement-in-field-theory/README.md).

## 4. The complex scalar field: charge and antiparticles

Two real fields of the same mass, combined as $\phi=(\phi_1+i\phi_2)/\sqrt2$, have the Lagrangian

$$
\mathcal L=\partial_\mu\phi^*\,\partial^\mu\phi-m^2\phi^*\phi ,
\tag{4.1}
$$

- $\phi(x)$: complex scalar field (mass dimension 1); $\phi^*$ (classically) or $\phi^\dagger$ (as an operator): its conjugate.

It is unchanged by a rotation in the $(\phi_1,\phi_2)$ plane, $\phi\to e^{-i\alpha}\phi$ with constant $\alpha$. This symmetry has nothing to do with spacetime; it is *internal*. Noether's theorem (1.5) with $\Delta\phi=-i\phi$, $\Delta\phi^*=i\phi^*$, $J^\mu=0$ gives the conserved current

$$
j^\mu=i\big(\phi^*\partial^\mu\phi-\phi\,\partial^\mu\phi^*\big),\qquad Q=\int d^3x\,j^0 .
\tag{4.2}
$$

- $\alpha$: constant phase (dimensionless); $j^\mu$: Noether current of the phase symmetry (mass dimension 3); $Q$: the conserved charge (dimensionless).

This $j^\mu$ is the Klein–Gordon "probability current" of Module 18, whose density is not positive. It was never a probability current. It is the current of a charge that takes both signs.

The field is no longer Hermitian, so the coefficients of its positive- and negative-frequency parts are independent operators:

$$
\phi(x)=\int\!\frac{d^3p}{(2\pi)^3}\frac{1}{\sqrt{2E_{\mathbf p}}}\Big(a_{\mathbf p}\,e^{-ip\cdot x}+b^\dagger_{\mathbf p}\,e^{ip\cdot x}\Big),
\qquad[a_{\mathbf p},a^\dagger_{\mathbf q}]=[b_{\mathbf p},b^\dagger_{\mathbf q}]=(2\pi)^3\delta^3(\mathbf p-\mathbf q),
\tag{4.3}
$$

- $a_{\mathbf p}$, $b_{\mathbf p}$: annihilation operators for the two kinds of quanta (mass dimension $-3/2$); all other commutators are zero.

Substituting in ${:}H{:}$ and ${:}Q{:}$,

$$
H=\int\!\frac{d^3p}{(2\pi)^3}E_{\mathbf p}\big(a^\dagger_{\mathbf p}a_{\mathbf p}+b^\dagger_{\mathbf p}b_{\mathbf p}\big),\qquad
Q=\int\!\frac{d^3p}{(2\pi)^3}\big(a^\dagger_{\mathbf p}a_{\mathbf p}-b^\dagger_{\mathbf p}b_{\mathbf p}\big).
\tag{4.4}
$$

- $H$, $Q$: normal-ordered energy and charge.

There are two species with the same mass, both of positive energy, with charges $+1$ and $-1$: particle and **antiparticle**. The negative-frequency solutions of the wave equation are the coefficients of $b^\dagger$: they create antiparticles of positive energy. The operator $\phi$ lowers the charge by one unit either way, by removing a particle or adding an antiparticle. Coupling the current to the electromagnetic field makes $Q$ electric charge ([Module 21](../21-qed/README.md)).

Antiparticles are what makes the theory causal. From (4.3), $\langle0\vert\phi(x)\phi^\dagger(y)\vert0\rangle=D(x-y)$ is the amplitude for a particle to go from $y$ to $x$, and $\langle0\vert\phi^\dagger(y)\phi(x)\vert0\rangle=D(y-x)$ the amplitude for an antiparticle to go from $x$ to $y$. Neither vanishes at spacelike separation, but the commutator $[\phi(x),\phi^\dagger(y)]$ is their difference and does, by the argument of (3.6). The two leakages cancel only because the masses are exactly equal. Relativity together with quantum mechanics requires every charged particle to have an antiparticle of the same mass; for the real field the particle is its own.

The Feynman propagator $\langle0\vert\mathsf T\phi(x)\phi^\dagger(y)\vert0\rangle=D_F(x-y)$ accordingly describes a particle travelling from $y$ to $x$ when $x^0>y^0$ and an antiparticle travelling from $x$ to $y$ when $y^0>x^0$; in both cases one unit of charge is carried from $y$ to $x$. The slogan "an antiparticle is a particle moving backwards in time" (Stückelberg, Feynman) is this statement about the two halves of (3.8). Nothing propagates into the past.

## 5. Vacuum energy made observable: the Casimir effect

The zero-point energy (2.5) was discarded as an unobservable constant. It is constant only if the mode frequencies are. Boundaries change the modes, and the change in zero-point energy when a boundary is moved is a force. Casimir (1948) computed it for two parallel conducting plates. The calculation subtracts two infinite quantities, and has to be done with a regulator.

### 5.1 One dimension, done carefully

A massless field in one space dimension is confined between two walls a distance $a$ apart on which it vanishes. The modes are $\sin(n\pi x/a)$ with $\omega_n=n\pi/a$, and the zero-point energy $\tfrac12\sum_n\omega_n$ diverges. No real wall confines arbitrarily high frequencies (a metal is transparent above its plasma frequency), so weight each mode by a smooth function $f(\omega/\Lambda)$ with $f(0)=1$ and $f\to0$ rapidly:

$$
E(a,\Lambda)=\frac12\sum_{n=1}^\infty\omega_n\,f\!\Big(\frac{\omega_n}{\Lambda}\Big)=\frac{\pi}{2a}\sum_{n=1}^\infty n\,f(n\varepsilon),\qquad\varepsilon=\frac{\pi}{a\Lambda}.
\tag{5.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $a$ | wall separation | mass dimension $-1$ |
| $\omega_n$ | frequency of the $n$-th standing wave | mass dimension 1 |
| $\Lambda$ | cutoff frequency of the walls | mass dimension 1 |
| $f$ | cutoff function, $f(0)=1$, smooth, decaying faster than $x^{-2}$ | dimensionless |
| $\varepsilon$ | ratio of mode spacing to cutoff; the limit of interest is $\varepsilon\to0$ | dimensionless |

The Euler–Maclaurin formula compares a sum with the corresponding integral: for a smooth $g$ vanishing with all its derivatives at infinity,

$$
\sum_{n=1}^\infty g(n)=\int_0^\infty g(n)\,dn-\tfrac12g(0)-\tfrac1{12}g'(0)+\tfrac1{720}g'''(0)-\dots
\tag{5.2}
$$

- $g(n)$: any smooth function of a real variable $n$ that vanishes with all its derivatives as $n\to\infty$; primes denote derivatives with respect to $n$. The coefficients are $B_{2k}/(2k)!$ with $B_2=\tfrac16$, $B_4=-\tfrac1{30}$ the Bernoulli numbers.

With $g(n)=nf(n\varepsilon)$: $\int_0^\infty g\,dn=I_1/\varepsilon^2$ where $I_1=\int_0^\infty xf(x)\,dx$, $g(0)=0$, $g'(0)=1$ and $g'''(0)=3\varepsilon^2f''(0)$. Therefore

$$
E(a,\Lambda)=\underbrace{\frac{I_1\Lambda^2}{2\pi}}_{\rho_\Lambda}\,a\;-\;\frac{\pi}{24\,a}\;+\;O\!\Big(\frac{1}{a^3\Lambda^2}\Big).
\tag{5.3}
$$

- $I_1$: first moment of the cutoff function (dimensionless); $\rho_\Lambda$: regulated zero-point energy per unit length.

The first term is enormous, depends entirely on how the cutoff is imposed, and is proportional to $a$. It is the zero-point energy density of *unbounded* space with the same regulator, $\int\!\frac{dk}{2\pi}\tfrac12\lvert k\rvert f(\lvert k\rvert/\Lambda)=I_1\Lambda^2/2\pi$, times the length of the cavity. The second term contains neither $\Lambda$ nor $f$. The only property of the regulator that entered it is $f(0)=1$: low-frequency modes are unaffected.

A force needs something that moves. Let the wall at $a$ be a partition in a larger cavity of length $L$. The total energy is $E(a)+E(L-a)=\rho_\Lambda L-\frac{\pi}{24}\big(\frac1a+\frac1{L-a}\big)$. The regulator-dependent part is independent of the partition's position and drops out of the force, and as $L\to\infty$

$$
E_{\rm Cas}(a)=-\frac{\pi}{24\,a},\qquad F=-\frac{\partial E_{\rm Cas}}{\partial a}=-\frac{\pi}{24\,a^2}\quad\Big(=-\frac{\pi\hbar c}{24\,a^2}\Big),
\tag{5.4}
$$

- $E_{\rm Cas}$: Casimir energy; $F$: force on the partition, negative meaning attraction towards the near wall.

Three comments. First, the physics of the cancellation: a wall changes the density of modes only for wavelengths comparable with $a$. Short-wavelength modes do not notice it beyond terms proportional to the volume, and those cancel against the other side. The Casimir energy is infrared physics extracted from an ultraviolet-divergent sum. Second, the formal manipulation "$\sum n=\zeta(-1)=-\tfrac1{12}$" is shorthand for (5.3): zeta-function regularisation returns the cutoff-independent term and silently drops the rest. Third, the cutoff must be smooth. A sharp cutoff, $f=\theta(1-x)$, gives a remainder that jumps by $O(1/\varepsilon)$ each time a mode crosses the cutoff and has no limit (script 02); it corresponds to no physical wall.

A crystal provides its own cutoff. For a chain of atoms with spacing $d$, unit wave speed and clamped ends a distance $L$ apart, the zero-point energy can be summed exactly:

$$
E_0=\frac12\sum_{n=1}^{L/d-1}\frac2d\sin\frac{n\pi d}{2L}=\frac{1}{2d}\Big[\cot\frac{\pi d}{4L}-1\Big]=\frac{2L}{\pi d^2}-\frac{1}{2d}-\frac{\pi}{24L}-O\!\Big(\frac{d^2}{L^3}\Big).
\tag{5.5}
$$

- $d$: lattice spacing; $L$: distance between the clamped ends; energies in units of $\hbar c_s/\text{length}$ with $c_s$ the sound speed.

A bulk term, a surface term independent of $L$, and then the same $-\pi/24L$, with no regulator put in by hand. Two clamped points in a one-dimensional crystal therefore attract with a force $\pi\hbar c_s/24L^2$ per acoustic branch.

### 5.2 Parallel conducting plates

Now the electromagnetic field (Section 7) between perfectly conducting plates of area $A$ at separation $a$. The wavevector normal to the plates is quantised, $k_z=n\pi/a$, and the component $\mathbf k_\parallel$ parallel to them is free. There are two polarisations for each $n\ge1$ and one for $n=0$. Each polarisation contributes $\tfrac12\omega$, so

$$
\frac{E(a,\Lambda)}{A}=\tfrac12F(0)+\sum_{n=1}^\infty F(n),\qquad
F(n)=\int\!\frac{d^2k_\parallel}{(2\pi)^2}\,\omega_n\,f\!\Big(\frac{\omega_n}{\Lambda}\Big)=\frac{1}{2\pi}\int_{n\pi/a}^\infty\omega^2f\!\Big(\frac{\omega}{\Lambda}\Big)\,d\omega,
\tag{5.6}
$$

- $\mathbf k_\parallel$: wavevector parallel to the plates; $\omega_n=\sqrt{\lvert\mathbf k_\parallel\rvert^2+n^2\pi^2/a^2}$; $F(n)$: regulated zero-point energy per unit area in the modes with $k_z=n\pi/a$ (mass dimension 3). The last form uses $k_\parallel dk_\parallel=\omega\,d\omega$.

Without the plates $k_z$ would be continuous and the same slab of space would hold $\int_0^\infty F(n)\,dn$. As in one dimension, this is what the region beyond a movable plate supplies, so the measurable energy is the difference. By (5.2),

$$
\frac{E_{\rm Cas}}{A}=\tfrac12F(0)+\sum_{n=1}^\infty F(n)-\int_0^\infty F(n)\,dn=-\tfrac1{12}F'(0)+\tfrac1{720}F'''(0)-\dots
$$

From (5.6), $F'(n)=-\dfrac{\pi^2n^2}{2a^3}f\!\big(\dfrac{n\pi}{a\Lambda}\big)$, so $F'(0)=0$, $F'''(0)=-\pi^2/a^3$, and all higher odd derivatives at $0$ carry powers of $1/a\Lambda$. Hence

$$
\frac{E_{\rm Cas}}{A}=-\frac{\pi^2}{720\,a^3},\qquad
P=-\frac{\partial}{\partial a}\frac{E_{\rm Cas}}{A}=-\frac{\pi^2}{240\,a^4}\quad\Big(=-\frac{\pi^2\hbar c}{240\,a^4}\Big).
\tag{5.7}
$$

- $P$: force per unit area on a plate, negative meaning attraction.

Again the cutoff function has disappeared. With $\hbar c=3.16\times10^{-26}$ J m the pressure is 1.30 mPa at $a=1\ \mu$m and 13.0 Pa at 100 nm, and would equal one atmosphere at 10.6 nm. The $a^{-4}$ law follows from dimensions: once the cutoff is gone, $\hbar$, $c$ and $a$ are the only quantities available.

### 5.3 Real plates, and what the effect does and does not show

No experiment has perfect conductors at zero temperature. Lifshitz (1956) computed the force between real materials from the fluctuating currents inside them; the result depends on the reflection coefficients of the surfaces at imaginary frequencies. For two identical half-spaces at $T=0$,

$$
\frac{P}{P_0}=\frac{15}{2\pi^4}\int_0^\infty\!dx\,x^3\!\int_0^1\!dt\sum_{\rm TE,TM}\Big[\frac{e^{x}}{r^2(x,t)}-1\Big]^{-1},
\qquad
\frac{P}{P_0}\simeq1-\frac{16}{3}\frac{\delta}{a},\quad\frac{E}{E_0}\simeq1-4\,\frac{\delta}{a}\quad(\delta\ll a),
\tag{5.8}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $P_0$, $E_0$ | the ideal pressure and energy per area of (5.7) | |
| $x=2\kappa a$, $t=\xi/\kappa$ | scaled variables: $\xi$ is the imaginary frequency, $\kappa=\sqrt{k_\parallel^2+\xi^2}$ | dimensionless |
| $r(x,t)$ | Fresnel reflection coefficient of the surface for each polarisation, evaluated at frequency $i\xi$ | dimensionless |
| $\delta=1/\omega_p$ | penetration depth of a metal with plasma frequency $\omega_p$ (SI: $c/\omega_p$) | length |

The expansions hold for the plasma model, $\varepsilon(i\xi)=1+\omega_p^2/\xi^2$; script 02 integrates (5.8) and confirms both coefficients. For gold, $\hbar\omega_p\approx9$ eV gives $\delta\approx22$ nm, so the ideal formula is about 10% too large at 1 μm and wrong by a factor of two near 100 nm. Three further corrections matter in practice:

- *Geometry.* Keeping two plates parallel at sub-micron separation is hard, and most experiments use a sphere of radius $R\gg a$ and a plate. In the proximity-force approximation the sphere is treated as a set of parallel rings, and $F=2\pi R\,E_{\rm Cas}(a)/A=-\pi^3\hbar cR/360a^3$.
- *Temperature.* Thermal photons add to the zero-point field once $a$ approaches $\lambda_T=\hbar c/k_BT=7.6\ \mu$m at 300 K. For $a\gg\lambda_T$ the force becomes classical, $P=-\zeta(3)k_BT/4\pi a^3$ for ideal metals, with no $\hbar$ in it; this exceeds the zero-temperature law beyond $a\approx3\ \mu$m.
- *Surfaces.* Roughness and patches of differing surface potential produce forces of comparable size, and limit the accuracy of every experiment.

How the zero-frequency term of the thermal sum should be treated for a real metal is still unsettled as of 2025. A dissipative (Drude) response and a dissipationless (plasma) response give predictions that differ by a factor of two at large separation. The most precise short-range experiments (Decca and collaborators, from 2003) favour the plasma prescription, although it ignores the measured DC conductivity, and the torsion-pendulum measurement of the thermal force at 0.7–7 μm (Sushkov et al. 2011) favours Drude. Each side disputes the other's systematics.

Does the Casimir force prove that zero-point energy is real? The derivation above suggests so, but the Lifshitz route never mentions vacuum energy: it computes the retarded van der Waals attraction between the charges in the two bodies, and it reduces to (5.7) in the limit of infinitely strong coupling between those charges and the field, where the coupling constant drops out of the answer (Jaffe 2005). The two descriptions are equivalent. The measured force therefore confirms quantum electrodynamics with boundaries, including the way zero-point energy *changes*; it does not show that the absolute energy (2.5) exists or gravitates.

## 6. The Dirac field

### 6.1 Lagrangian and mode expansion

The Dirac equation of Module 18 follows from

$$
\mathcal L=\bar\psi\,(i\gamma^\mu\partial_\mu-m)\,\psi,\qquad\bar\psi=\psi^\dagger\gamma^0 ,
\tag{6.1}
$$

- $\psi(x)$: four-component spinor field (mass dimension $3/2$); $\gamma^\mu$: Dirac matrices, $\{\gamma^\mu,\gamma^\nu\}=2\eta^{\mu\nu}$.

The Lagrangian is first order in time, so the momentum conjugate to $\psi$ is $\partial\mathcal L/\partial\dot\psi=i\psi^\dagger$: the field and its conjugate are one object, and

$$
H=\int d^3x\,\bar\psi\,(-i\boldsymbol\gamma\cdot\nabla+m)\,\psi .
\tag{6.2}
$$

- $H$: Hamiltonian of the Dirac field; $\boldsymbol\gamma=(\gamma^1,\gamma^2,\gamma^3)$: the spatial Dirac matrices.

Expand in the plane-wave solutions of Module 18, $u^s(p)e^{-ip\cdot x}$ and $v^s(p)e^{+ip\cdot x}$, normalised as $u^{r\dagger}u^s=v^{r\dagger}v^s=2E_{\mathbf p}\delta^{rs}$, with $\sum_su\bar u=\not{p}+m$ and $\sum_sv\bar v=\not{p}-m$:

$$
\psi(x)=\int\!\frac{d^3p}{(2\pi)^3}\frac{1}{\sqrt{2E_{\mathbf p}}}\sum_{s=1,2}\Big(a^s_{\mathbf p}\,u^s(p)\,e^{-ip\cdot x}+b^{s\dagger}_{\mathbf p}\,v^s(p)\,e^{ip\cdot x}\Big).
\tag{6.3}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $u^s(p)$, $v^s(p)$ | positive- and negative-frequency spinors, $(\not{p}-m)u=0$, $(\not{p}+m)v=0$ | mass dimension $1/2$ |
| $s$ | spin label, two values | |
| $a^s_{\mathbf p}$, $b^s_{\mathbf p}$ | operator coefficients, as in (4.3) | mass dimension $-3/2$ |

Since $(-i\boldsymbol\gamma\cdot\nabla+m)$ acting on the two kinds of plane wave gives $+E_{\mathbf p}\gamma^0u$ and $-E_{\mathbf p}\gamma^0v$, the orthogonality of the spinors yields, with no assumption yet about operator ordering or algebra,

$$
H=\int\!\frac{d^3p}{(2\pi)^3}\sum_sE_{\mathbf p}\Big(a^{s\dagger}_{\mathbf p}a^s_{\mathbf p}-b^s_{\mathbf p}b^{s\dagger}_{\mathbf p}\Big).
\tag{6.4}
$$

### 6.2 Why commutators fail

The minus sign in (6.4) is the negative-energy problem of the Dirac equation, restated. Try commutators, $[b,b^\dagger]=(2\pi)^3\delta^3$. Then $-bb^\dagger=-b^\dagger b-\text{const}$, and every $b$-quantum *lowers* the energy by $E_{\mathbf p}$. There is no state of lowest energy, and any coupling to another field would let the system radiate without limit. (Renaming $b\leftrightarrow b^\dagger$ makes the energy positive at the price of states of negative norm, that is, negative probabilities.) For the scalar field the corresponding term in (4.4) arose as $+bb^\dagger$ and the problem did not exist.

Now try anticommutators,

$$
\{a^r_{\mathbf p},a^{s\dagger}_{\mathbf q}\}=\{b^r_{\mathbf p},b^{s\dagger}_{\mathbf q}\}=(2\pi)^3\delta^3(\mathbf p-\mathbf q)\,\delta^{rs},\qquad\text{all other anticommutators zero.}
\tag{6.5}
$$

Then $-bb^\dagger=+b^\dagger b-\text{const}$, and

$$
H=\int\!\frac{d^3p}{(2\pi)^3}\sum_sE_{\mathbf p}\Big(a^{s\dagger}_{\mathbf p}a^s_{\mathbf p}+b^{s\dagger}_{\mathbf p}b^s_{\mathbf p}\Big)-4V\!\int\!\frac{d^3p}{(2\pi)^3}\frac{E_{\mathbf p}}{2},
\qquad
Q=\int\!\frac{d^3p}{(2\pi)^3}\sum_s\Big(a^{s\dagger}_{\mathbf p}a^s_{\mathbf p}-b^{s\dagger}_{\mathbf p}b^s_{\mathbf p}\Big).
\tag{6.6}
$$

- $Q$: charge of the phase symmetry $\psi\to e^{-i\alpha}\psi$, with current $j^\mu=\bar\psi\gamma^\mu\psi$; for the electron field the electric charge is $-eQ$.

The energy is positive. Both species have positive energy, opposite charge and two spin states: electrons and positrons. By (6.5), $(a^{s\dagger}_{\mathbf p})^2=0$: no mode can hold two quanta. The exclusion principle, postulated in Module 11, is here the price of a stable vacuum. The fields obey $\{\psi_\alpha(t,\mathbf x),\psi^\dagger_\beta(t,\mathbf y)\}=\delta^3(\mathbf x-\mathbf y)\,\delta_{\alpha\beta}$.

Two further remarks. The vacuum energy in (6.6) is *negative*, $-\tfrac12E_{\mathbf p}$ for each of the four states per momentum, against $+\tfrac12E_{\mathbf p}$ for each bosonic one: fermion and boson zero-point energies cancel if the spectra match, which is the idea behind supersymmetry and is not realised in the observed spectrum. And Dirac's "sea" of filled negative-energy states is the same mathematics in other words: $b^\dagger$ creates a hole in the sea. The field-theory statement is preferable, because it treats electrons and positrons symmetrically and makes no reference to an infinite inert charge.

### 6.3 The spin-statistics connection

Positivity of the energy is one way to see that the Dirac field needs anticommutators. Causality is another, and it also shows why the scalar field cannot have them. From (6.3), (6.5) and the spin sums,

$$
\{\psi_\alpha(x),\bar\psi_\beta(y)\}=\big(i\gamma^\mu\partial_\mu+m\big)_{\alpha\beta}\Big[D(x-y)-D(y-x)\Big],
\tag{6.7}
$$

- $\alpha,\beta$: spinor indices; the derivative acts on $x$; $D$ is the scalar function (3.1).

This vanishes at spacelike separation by (3.6). Observables are built from even powers of $\psi$ (currents, energy densities), and bilinears whose constituents anticommute at spacelike separation commute there. Had we used commutators, the relative sign between the $u$ and $v$ contributions would flip, because $\sum v\bar v=\not{p}-m$ whereas $\sum u\bar u=\not{p}+m$, and the bracket would become $D(x-y)+D(y-x)$, which does not vanish outside the light cone. For the scalar field the two contributions enter with the same sign, so there it is the commutator that gives the difference (3.5), and anticommutators would give the non-vanishing sum.

The pattern is general. The relative sign between the positive- and negative-frequency parts is fixed by the Lorentz transformation properties of the field: $+$ for integer spin, $-$ for half-integer spin.

> **Spin-statistics theorem** (Fierz 1939, Pauli 1940). In a Lorentz-invariant quantum field theory with energy bounded below, positive-norm states and observables that commute at spacelike separation, fields of integer spin are quantised with commutators (bosons) and fields of half-integer spin with anticommutators (fermions).

No violation has been observed (as of 2026; searches for Pauli-forbidden atomic and nuclear transitions set the limits). The theorem uses the full rotation group of three-dimensional space; in two space dimensions the argument changes and intermediate statistics (anyons) become possible ([Module 26](../26-topological-phases/README.md)).

For completeness, the Feynman propagator of the Dirac field, with a minus sign in the definition of $\mathsf T$ when two fermion fields are interchanged, is

$$
S_F(x-y)=\langle0\vert\mathsf T\,\psi(x)\bar\psi(y)\vert0\rangle=\int\!\frac{d^4p}{(2\pi)^4}\,\frac{i\,(\not{p}+m)}{p^2-m^2+i\epsilon}\,e^{-ip\cdot(x-y)}=(i\gamma^\mu\partial_\mu+m)\,D_F(x-y).
\tag{6.8}
$$

- $S_F$: a $4\times4$ matrix in spinor indices (mass dimension 3).

## 7. The electromagnetic field

### 7.1 Coulomb-gauge quantisation

With $F_{\mu\nu}=\partial_\mu A_\nu-\partial_\nu A_\mu$, $\mathbf E=-\nabla A^0-\dot{\mathbf A}$ and $\mathbf B=\nabla\times\mathbf A$, Maxwell's equations without sources follow from

$$
\mathcal L=-\tfrac14F_{\mu\nu}F^{\mu\nu}=\tfrac12\big(\lvert\mathbf E\rvert^2-\lvert\mathbf B\rvert^2\big).
\tag{7.1}
$$

- $A^\mu=(A^0,\mathbf A)$: four-potential (mass dimension 1); $F_{\mu\nu}$: field strength; $\mathbf E$, $\mathbf B$: electric and magnetic fields in Heaviside–Lorentz units (mass dimension 2). SI fields are $\mathbf E_{\rm SI}=\mathbf E/\sqrt{\varepsilon_0}$, $\mathbf B_{\rm SI}=\sqrt{\mu_0}\,\mathbf B$ once $\hbar$ and $c$ are restored.

Two features block the procedure of Section 2. The Lagrangian contains no $\dot A^0$, so $A^0$ has no conjugate momentum and is not a dynamical variable. And $\mathcal L$ is unchanged by $A_\mu\to A_\mu+\partial_\mu\chi$ for any function $\chi(x)$: the potentials contain a redundancy with no physical content. Of the four components at most two can be independent degrees of freedom. The simplest way to isolate them is to fix the gauge,

$$
\nabla\cdot\mathbf A=0\qquad\text{(Coulomb gauge)}.
\tag{7.2}
$$

Gauss's law $\nabla\cdot\mathbf E=\rho_{\rm ch}$ (with $\rho_{\rm ch}$ the charge density of whatever matter is present, mass dimension 3) then reads $-\nabla^2A^0=\rho_{\rm ch}$, so $A^0$ is the instantaneous Coulomb potential of whatever charges are present, determined by them and not independent; in empty space $A^0=0$. What remains is a transverse vector field obeying the wave equation, with $\boldsymbol\pi=\partial\mathcal L/\partial\dot{\mathbf A}=-\mathbf E$. Its mode expansion is (2.2) with $m=0$ and a polarisation vector:

$$
\mathbf A(x)=\int\!\frac{d^3k}{(2\pi)^3}\frac{1}{\sqrt{2\omega_{\mathbf k}}}\sum_{\lambda=1,2}\Big(\boldsymbol\epsilon_\lambda(\mathbf k)\,a_{\mathbf k\lambda}\,e^{-ik\cdot x}+\boldsymbol\epsilon^*_\lambda(\mathbf k)\,a^\dagger_{\mathbf k\lambda}\,e^{ik\cdot x}\Big),
\qquad[a_{\mathbf k\lambda},a^\dagger_{\mathbf k'\lambda'}]=(2\pi)^3\delta^3(\mathbf k-\mathbf k')\,\delta_{\lambda\lambda'} .
\tag{7.3}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\omega_{\mathbf k}=\lvert\mathbf k\rvert$ | mode frequency | mass dimension 1 |
| $\boldsymbol\epsilon_\lambda(\mathbf k)$ | unit polarisation vectors, $\mathbf k\cdot\boldsymbol\epsilon_\lambda=0$, $\boldsymbol\epsilon^*_\lambda\cdot\boldsymbol\epsilon_{\lambda'}=\delta_{\lambda\lambda'}$ | dimensionless |
| $a_{\mathbf k\lambda}$ | annihilation operator for a photon of wavevector $\mathbf k$, polarisation $\lambda$ | mass dimension $-3/2$ |

The fields are $\mathbf E=-\dot{\mathbf A}$ and $\mathbf B=\nabla\times\mathbf A$, and

$$
H=\tfrac12\!\int\!d^3x\,\big(\lvert\mathbf E\rvert^2+\lvert\mathbf B\rvert^2\big)=\int\!\frac{d^3k}{(2\pi)^3}\sum_\lambda\omega_{\mathbf k}\Big(a^\dagger_{\mathbf k\lambda}a_{\mathbf k\lambda}+\tfrac12V\Big),\qquad
[A^i(t,\mathbf x),E^j(t,\mathbf y)]=-i\,\delta^{ij}_\perp(\mathbf x-\mathbf y),
\tag{7.4}
$$

- $\delta^{ij}_\perp(\mathbf x)=\int\!\frac{d^3k}{(2\pi)^3}\big(\delta^{ij}-k^ik^j/\lvert\mathbf k\rvert^2\big)e^{i\mathbf k\cdot\mathbf x}$: the transverse delta function, the kernel of the projector onto divergence-free vector fields.

The momentum of the field is the integral of the Poynting vector, which is the $T^{0i}$ of the symmetric stress tensor $T^{\mu\nu}=F^{\mu\alpha}F_\alpha{}^{\nu}+\tfrac14\eta^{\mu\nu}F_{\alpha\beta}F^{\alpha\beta}$ (Section 1.4; its $T^{00}$ is the integrand of $H$): after normal ordering, $\mathbf P=\int d^3x\,\mathbf E\times\mathbf B=\int\!\frac{d^3k}{(2\pi)^3}\sum_\lambda\mathbf k\,a^\dagger_{\mathbf k\lambda}a_{\mathbf k\lambda}$.

The quanta are **photons**: massless, energy $\omega$, momentum $\mathbf k$, and two polarisation states. Choosing circular polarisations, the two states have helicity (spin component along $\mathbf k$) $\pm1$. There is no helicity-0 state, although the field is a vector: for a massless particle the states of different helicity are not connected by any rotation that leaves $\mathbf k$ fixed, and gauge invariance removes the third (the massless representations of the Poincaré group, Module 18).

An elastic solid supports three polarisations, one P and two S; the photon field is the two S waves alone. The projector in (7.4) is the one that separates the solenoidal part of an elastic displacement field in a Helmholtz decomposition, and like it is non-local. The non-locality is harmless here, because $\mathbf A$ is not observable, and commutators of $\mathbf E$ and $\mathbf B$ vanish at spacelike separation. The same remark disposes of the instantaneous Coulomb potential: the observable fields of a moving charge are retarded.

For atoms in a box it is convenient to have the discrete-mode form with SI constants restored,

$$
\mathbf E_{\rm SI}(\mathbf x,t)=i\sum_{\mathbf k\lambda}\mathcal E_{\mathbf k}\Big(\boldsymbol\epsilon_\lambda\,a_{\mathbf k\lambda}\,e^{i(\mathbf k\cdot\mathbf x-\omega t)}-\text{h.c.}\Big),\qquad
\mathcal E_{\mathbf k}=\sqrt{\frac{\hbar\omega_{\mathbf k}}{2\varepsilon_0V}} .
\tag{7.5}
$$

- $\mathcal E_{\mathbf k}$: "electric field per photon", the rms vacuum field of one mode (V/m); $V$: quantisation volume ($\text{m}^3$); h.c.: Hermitian conjugate.

In a number state $\langle n\vert\mathbf E\vert n\rangle=0$ while $\langle n\vert\lvert\mathbf E\rvert^2\vert n\rangle=(2n+1)\mathcal E_{\mathbf k}^2$ per mode. A state with a definite number of photons has no definite field, and the vacuum has a fluctuating one.

### 7.2 Covariant quantisation: Gupta–Bleuler in outline

Coulomb gauge is not manifestly Lorentz covariant, which is awkward for loop calculations. The covariant alternative keeps all four components. Adding a gauge-fixing term, $\mathcal L=-\tfrac14F^2-\tfrac12(\partial_\mu A^\mu)^2$, makes every component obey $\partial^2A^\mu=0$ with conjugate momentum $-\dot A^\mu$, and canonical quantisation gives four kinds of quanta with

$$
[a_\lambda(\mathbf k),a^\dagger_{\lambda'}(\mathbf k')]=-\eta_{\lambda\lambda'}\,(2\pi)^3\delta^3(\mathbf k-\mathbf k'),\qquad\lambda,\lambda'=0,1,2,3 .
\tag{7.6}
$$

- $\lambda=0$: timelike polarisation; $\lambda=1,2$: transverse; $\lambda=3$: longitudinal.

Because $\eta_{00}=+1$, the timelike quanta have *negative norm*, $\langle0\vert a_0a_0^\dagger\vert0\rangle<0$: the state space is too large and not a Hilbert space. Gupta (1950) and Bleuler (1950) restrict it by demanding that the positive-frequency part of the gauge condition annihilate physical states,

$$
\partial_\mu A^{\mu(+)}(x)\,\lvert\text{phys}\rangle=0\quad\Longleftrightarrow\quad\big(a_0(\mathbf k)-a_3(\mathbf k)\big)\lvert\text{phys}\rangle=0 .
\tag{7.7}
$$

- $A^{\mu(+)}$: the part of $A^\mu$ containing annihilation operators.

Physical states may contain timelike and longitudinal quanta only in combinations of zero norm, and for those $\langle a_3^\dagger a_3-a_0^\dagger a_0\rangle=0$: the unphysical polarisations cancel in the energy and in every gauge-invariant observable, leaving the two transverse photons of Section 7.1. The gain is a covariant propagator:

$$
\langle0\vert\mathsf T\,A_\mu(x)A_\nu(y)\vert0\rangle=\int\!\frac{d^4k}{(2\pi)^4}\,\frac{-i\,\eta_{\mu\nu}}{k^2+i\epsilon}\,e^{-ik\cdot(x-y)}\qquad\text{(Feynman gauge)},
\tag{7.8}
$$

- $k^\mu=(k^0,\mathbf k)$: integration variable, off shell as in (3.9); $k^2=(k^0)^2-\lvert\mathbf k\rvert^2$.

This is the massless (3.9) for each component, with the sign of the time component reversed. [Module 21](../21-qed/README.md) uses it; the systematic treatment of gauge redundancy (Faddeev–Popov, BRST) is in [Module 23](../23-gauge-theories/README.md).

## 8. Coherent states of a field and the classical limit

### 8.1 A classical source radiates a coherent state

Return to the field driven by a classical source $j(x)$ that acts for a finite time, (3.7). At times after the source has stopped, $\theta=1$ and $G_R=i[D(x-y)-D(y-x)]$. Inserting (3.1),

$$
\phi(x)=\int\!\frac{d^3p}{(2\pi)^3}\frac{1}{\sqrt{2E_{\mathbf p}}}\Big[\big(a_{\mathbf p}+\alpha_{\mathbf p}\big)e^{-ip\cdot x}+\text{h.c.}\Big],\qquad
\alpha_{\mathbf p}=\frac{i\,\tilde\jmath(p)}{\sqrt{2E_{\mathbf p}}},\quad\tilde\jmath(p)=\int d^4y\,e^{ip\cdot y}j(y)\Big\vert_{p^0=E_{\mathbf p}} .
\tag{8.1}
$$

- $\tilde\jmath(p)$: four-dimensional Fourier transform of the source, evaluated on the mass shell (mass dimension $-1$); $\alpha_{\mathbf p}$: displacement of mode $\mathbf p$ (mass dimension $-3/2$, like $a_{\mathbf p}$).

The source shifts each ladder operator by a c-number, which is how a coherent state is produced (Module 04, Section 9). If the field started in the vacuum, afterwards it is in

$$
\lvert\alpha\rangle=e^{-\bar N/2}\exp\!\Big(\int\!\frac{d^3p}{(2\pi)^3}\,\alpha_{\mathbf p}\,a^\dagger_{\mathbf p}\Big)\lvert0\rangle,\qquad
\bar N=\int\!\frac{d^3p}{(2\pi)^3}\,\frac{\lvert\tilde\jmath(p)\rvert^2}{2E_{\mathbf p}},\qquad
\mathcal P(n)=e^{-\bar N}\frac{\bar N^{\,n}}{n!},
\tag{8.2}
$$

- $\lvert\alpha\rangle$: multimode coherent state, $a_{\mathbf p}\lvert\alpha\rangle=\alpha_{\mathbf p}\lvert\alpha\rangle$; $\bar N$: mean number of quanta radiated; $\mathcal P(n)$: probability that exactly $n$ are radiated.

Three features carry over to every linear field with a classical source: an oscillating charge, an antenna, an earthquake.

1. Only the on-shell component of the source radiates, $\tilde\jmath$ at $\omega=E_{\mathbf p}$. This is the classical statement that the far field samples the source spectrum on the dispersion surface.
2. The mean field $\langle\alpha\vert\phi(x)\vert\alpha\rangle=\int G_Rj$ is the classical radiated wave, exactly.
3. The fluctuations about the mean are those of the vacuum, $\langle\phi^2\rangle-\langle\phi\rangle^2=\langle0\vert\phi^2\vert0\rangle$, whatever the amplitude. The number of quanta is Poisson distributed.

A classical wave is therefore a coherent state in which the occupation of the relevant modes is so large that the vacuum noise is negligible beside the mean: the relative fluctuation in the number of quanta is $\bar n^{-1/2}$. The classical limit of a field is not $\hbar\to0$ at fixed quantum numbers, and it is not a state of definite large particle number. A number state has $\langle\phi\rangle=0$ at all times, however large $n$ is; it has a definite energy and a completely undetermined phase.

### 8.2 Occupation numbers and counting statistics

Whether a real wave is classical is a question about one number, the mean occupation $\bar n$ of its modes. For thermal radiation and for a single-mode beam,

$$
\bar n_{\rm thermal}=\frac{1}{e^{\hbar\omega/k_BT}-1},\qquad\bar n_{\rm beam}=\frac{P}{\hbar\omega\,\Delta\nu}.
\tag{8.3}
$$

- $P$: power in one transverse mode and one polarisation (W); $\Delta\nu$: bandwidth (Hz). Independent modes pass a fixed point at the rate $\Delta\nu$, so each carries energy $P/\Delta\nu$.

Worked example 3 evaluates these: $10^{24}$ for a radio transmitter, $10^9$ for a small laser, $10^{-2}$ for sunlight. Radio engineering is classical field theory and optical detection of thermal light is photon counting for the same reason seismology is classical (Module 04, Section 10.3).

What a detector counts depends on the state, not only on $\bar n$. For one mode, with $n$ the number of quanta,

$$
(\Delta n)^2=\begin{cases}\bar n&\text{coherent state (Poisson)}\\ \bar n+\bar n^2&\text{thermal state, }\mathcal P(n)=\bar n^{\,n}/(1+\bar n)^{n+1}\\ 0&\text{number state}\end{cases}
\qquad
g^{(2)}(0)\equiv\frac{\langle a^\dagger a^\dagger aa\rangle}{\langle a^\dagger a\rangle^2}=1,\ 2,\ 1-\frac1n .
\tag{8.4}
$$

- $(\Delta n)^2$: variance of the count; $g^{(2)}(0)$: normalised probability of detecting two quanta together.

The thermal variance is Einstein's fluctuation formula of 1909: the term $\bar n$ is what independent particles would give (shot noise), and the term $\bar n^2$ is what a classical random wave would give (the variance of an exponentially distributed intensity). A quantum field has both. If the counting interval $t_{\rm int}$ contains $\mathcal M=t_{\rm int}\Delta\nu$ independent modes, the wave term is diluted to $\bar n_{\rm tot}^2/\mathcal M$. A classical field with any statistics, detected by a quantum detector, gives $(\Delta n)^2\ge\bar n$ and $g^{(2)}(0)\ge1$. Sub-Poissonian counts and antibunching, $g^{(2)}(0)<1$, cannot be produced that way, and their observation (Kimble, Dagenais and Mandel 1977) is the direct evidence that the field itself is quantised. The squeezed states of [Module 17](../17-quantum-metrology-sensing/README.md) are the other standard non-classical states.

## 9. Phonons: a field theory with a physical cutoff

This section restores $\hbar$ and $k_B$, because the wave speed is the speed of sound.

The lattice version of (1.8) in one dimension, sites at spacing $d$, has the dispersion relation

$$
\omega_k^2=\omega_0^2+\frac{4c_s^2}{d^2}\sin^2\frac{kd}{2},\qquad-\frac\pi d<k\le\frac\pi d,
\tag{9.1}
$$

- $c_s$: long-wavelength wave speed; $\omega_0$: frequency of the uniform mode ($\omega_0=0$ for acoustic phonons, where a uniform displacement costs nothing; in units $\hbar=c_s=1$, $\omega_0$ is the mass $m$ and $d$ the lattice spacing $a$ of script 01).

For $kd\ll1$ this is (1.10) with $c\to c_s$. The low-energy excitations of a crystal are described by a Lorentz-invariant field theory with the sound speed as the invariant speed, even though the crystal has a preferred frame and a lattice. The symmetry is emergent, and it fails at order $(kd)^2$. In three dimensions the quantised displacement is

$$
\mathbf u(\mathbf x,t)=\sum_{\mathbf k,s}\sqrt{\frac{\hbar}{2\rho V\omega_{\mathbf ks}}}\;\hat{\mathbf e}_{\mathbf ks}\Big(a_{\mathbf ks}\,e^{i(\mathbf k\cdot\mathbf x-\omega_{\mathbf ks}t)}+\text{h.c.}\Big),
\tag{9.2}
$$

- $\rho$: mass density; $V$: crystal volume; $s$: branch (one longitudinal and two transverse acoustic branches for a monatomic crystal); $\hat{\mathbf e}_{\mathbf ks}$: unit polarisation vector; $\mathbf k$ runs over the $N$ wavevectors of the first Brillouin zone.

which is (2.3) for $\phi=\sqrt\rho\,\mathbf u$. The difference from Sections 2 to 7 is that there are $3N$ modes and no more. Every sum that diverged there is finite here, and physical. In the Debye model (Module 04, Section 11), with density of states $9N\omega^2/\omega_D^3$ up to $\omega_D=k_B\Theta_D/\hbar$,

$$
E_0=\sum_{\mathbf ks}\tfrac12\hbar\omega_{\mathbf ks}=\tfrac98Nk_B\Theta_D,\qquad
\langle\lvert\mathbf u\rvert^2\rangle_{T=0}=\frac{9\hbar^2}{4Mk_B\Theta_D},
\qquad
\frac{U(T)}{V}\xrightarrow{T\ll\Theta_D}\frac{\pi^2}{10}\frac{(k_BT)^4}{(\hbar\bar c)^3}.
\tag{9.3}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\Theta_D$, $\omega_D$ | Debye temperature and frequency | K, rad/s |
| $E_0$ | zero-point energy of the lattice | J |
| $\langle\lvert\mathbf u\rvert^2\rangle$ | mean-square zero-point displacement of an atom of mass $M$ | $\text{m}^2$ |
| $U(T)/V$ | thermal energy density | $\text{J/m}^3$ |
| $\bar c$ | Debye-averaged sound speed, $3/\bar c^3=1/c_L^3+2/c_T^3$ | m/s |

The three results illustrate the two kinds of quantity in any field theory with a cutoff.

*Cutoff-dependent.* $E_0$ and $\langle u^2\rangle$ are dominated by the shortest wavelengths and depend on $\Theta_D$, that is, on the lattice. They are real: the zero-point energy is part of the cohesive energy, depends on isotopic mass, and shows up as isotope shifts of lattice constants and vapour pressures; the zero-point motion reduces Bragg intensities at $T=0$ (Debye–Waller factor). Here the "vacuum energy" (2.5) is measured, because the cutoff is physical and the energy can be compared between two crystals.

*Universal.* The thermal energy at $T\ll\Theta_D$ involves only long-wavelength modes and depends on $\bar c$ alone. It is the Stefan–Boltzmann law for sound: compare $U/V=(\pi^2/15)(k_BT)^4/(\hbar c)^3$ for photons (worked example 2); the ratio $3/2$ counts polarisations. The Casimir term of (5.5) is of the same kind. A low-energy observer measuring heat capacities could determine $\bar c$ and never learn the lattice spacing.

This division, between quantities sensitive to the cutoff and predictions independent of it, is the organising idea of renormalisation ([Module 22](../22-renormalization-eft/README.md)). In particle physics the cutoff, if there is one, is unknown, and the theory is formulated so that only the second kind is ever predicted.

**Transport.** In a free field theory phonons do not scatter, and a perfect harmonic crystal would conduct heat ballistically. Kinetic theory gives

$$
\kappa=\tfrac13\,C\,\bar c\,\ell,\qquad g_0=\frac{\pi^2k_B^2T}{3h},
\tag{9.4}
$$

- $\kappa$: thermal conductivity (W m$^{-1}$K$^{-1}$); $C$: heat capacity per unit volume; $\ell$: phonon mean free path (m); $g_0$: thermal conductance of one ballistic one-dimensional channel (W/K).

The mean free path is set by everything left out of this module: anharmonic terms in the lattice energy (phonon–phonon and Umklapp scattering, an interacting field theory), isotopes, defects and boundaries. When all of these are removed, as in a short suspended beam at low temperature, each mode carries the universal conductance $g_0$. It follows from $\dot Q=\int_0^\infty\!\frac{dk}{2\pi}\hbar\omega\,v_g\,[\bar n(T_1)-\bar n(T_2)]$, in which the group velocity $v_g=d\omega/dk$ cancels the density of states, and it is the same for photons and electrons. Schwab et al. (2000) measured it in suspended silicon nitride beams below about 0.6 K.

## 10. Spontaneous emission from field quantisation

An excited atom in empty space decays. Semiclassical theory, with a classical field, cannot produce this: the field is zero and an energy eigenstate has no oscillating dipole. Module 08 obtained the rate indirectly from Einstein's thermodynamic argument. With the quantised field it is a one-line golden-rule calculation.

Take the atom at the origin with dipole coupling $H_{\rm int}=-\mathbf d\cdot\mathbf E(0)$ (Module 08, Section 8), with $\mathbf E$ the operator (7.5). The initial state $\lvert e;0\rangle$ (atom excited, no photons) is coupled to the continuum $\lvert g;1_{\mathbf k\lambda}\rangle$ by the $a^\dagger$ term of $\mathbf E$, which exists whether or not photons are present:

$$
\langle g;1_{\mathbf k\lambda}\vert H_{\rm int}\vert e;0\rangle=i\,\mathcal E_{\mathbf k}\;\boldsymbol\epsilon^*_\lambda\cdot\mathbf d_{ge},\qquad
\Gamma=\frac{2\pi}{\hbar^2}\sum_{\mathbf k\lambda}\mathcal E_{\mathbf k}^2\,\lvert\boldsymbol\epsilon_\lambda^*\cdot\mathbf d_{ge}\rvert^2\,\delta(\omega_{\mathbf k}-\omega_0).
\tag{10.1}
$$

- $\mathbf d_{ge}=\langle g\vert\mathbf d\vert e\rangle$: transition dipole moment (C m); $\omega_0$: transition frequency; $\Gamma$: decay rate ($\text{s}^{-1}$).

Convert the sum with (2.3). The polarisation sum is $\sum_\lambda\lvert\boldsymbol\epsilon_\lambda^*\cdot\mathbf d\rvert^2=\lvert\mathbf d\rvert^2-\lvert\hat{\mathbf k}\cdot\mathbf d\rvert^2$, whose integral over directions is $(8\pi/3)\lvert\mathbf d\rvert^2$, and the volume cancels:

$$
\Gamma=\frac{2\pi}{\hbar^2}\cdot\frac{\hbar\omega_0}{2\varepsilon_0}\cdot\frac{\omega_0^2}{(2\pi)^3c^3}\cdot\frac{8\pi}{3}\lvert\mathbf d_{ge}\rvert^2 =
\frac{\omega_0^3\,\lvert\mathbf d_{ge}\rvert^2}{3\pi\varepsilon_0\hbar c^3}=\frac43\,\alpha\,\frac{\omega_0^3\,\lvert\mathbf r_{ge}\rvert^2}{c^2},
\tag{10.2}
$$

- $\mathbf r_{ge}=\mathbf d_{ge}/(-e)$: matrix element of the electron position (m); $\alpha=e^2/4\pi\varepsilon_0\hbar c$.

This is the Einstein $A$ coefficient of Module 08, (8.3), now derived. If the mode already contains $n$ photons, $\lvert\langle n+1\vert a^\dagger\vert n\rangle\rvert^2=n+1$ replaces 1: stimulated emission ($n$) and spontaneous emission ($1$) are one process, and the ratio of the Einstein coefficients needs no separate argument.

The rate is a property of the atom *and of the modes available to it*: the factor $\omega_0^2/c^3$ is the density of states of free space. Change the density of states and the rate changes. In a cavity resonant with the transition it is enhanced by the Purcell factor $F_P=(3/4\pi^2)\,\lambda^3Q/V_{\rm mode}$ ($Q$ the quality factor, $V_{\rm mode}$ the mode volume, $\lambda$ the wavelength in the cavity medium); between plates closer than $\lambda/2$, where no mode of the right polarisation exists, it is suppressed (Hulet, Hilfer and Kleppner 1985). Whether the decay is "caused by vacuum fluctuations" or by the atom's own radiation reaction depends on how the operators are ordered; the measurable rate does not (Module 08, Common pitfalls). The accompanying energy shift is the Lamb shift ([Module 21](../21-qed/README.md)).

## Worked examples

### Example 1. The Casimir force in the Mohideen–Roy experiment

Mohideen and Roy (1998) measured the force between a sphere of diameter 196 μm and a flat plate, both coated with aluminium, with an atomic force microscope at separations from about 120 nm to 900 nm. Take $R=98\ \mu$m and $a=120$ nm.

*Ideal conductors.* From (5.7) and the proximity-force rule, $E_{\rm Cas}/A=\pi^2\hbar c/720a^3=2.51\times10^{-7}\ \text{J/m}^2$ and

$$
F_0=2\pi R\,\frac{E_{\rm Cas}}{A}=\frac{\pi^3\hbar cR}{360\,a^3}=154\ \text{pN}.
$$

- $F_0$: magnitude of the force for ideal conductors at zero temperature; $R$: sphere radius; $a$: closest separation.

The approximation is good to about $a/2R=0.06\%$ here (script 02 integrates the plate pressure over the actual sphere and finds the ratio 0.99939).

*Finite conductivity.* The plasma wavelength of aluminium is about 100 nm, so $\delta=\lambda_p/2\pi=15.9$ nm and $\delta/a=0.133$. The second-order series used in the original analysis, $1-4\delta/a+\tfrac{72}{5}(\delta/a)^2=0.72$, gives 112 pN. The series is not accurate at this $\delta/a$: the full plasma-model integral (5.8) gives 0.65, or 100 pN.

*Roughness.* The reported roughness amplitude was $A_r=35$ nm, and the standard correction $1+6(A_r/a)^2=1.51$ raises the prediction to about 150–170 pN, depending on which conductivity factor is used.

*Temperature.* $a/\lambda_T=0.016$; the thermal correction is below 1%.

The paper quotes an rms deviation between theory and experiment of 1.6 pN, 1% of the force at the smallest separation, which puts that force near 160 pN, as estimated. The lesson is in the sizes: the "universal" result (5.7) is corrected by $-35\%$ and $+50\%$ before it meets the data, and the claimed accuracy of a Casimir experiment is the accuracy of those corrections.

### Example 2. Blackbody radiation from the mode expansion; the cosmic background

In thermal equilibrium each mode of (7.3) is a thermal oscillator with $\langle a^\dagger a\rangle=\bar n(\omega)$. Using (2.3) with two polarisations and dropping the temperature-independent zero-point term,

$$
\frac UV=2\!\int\!\frac{d^3k}{(2\pi)^3}\frac{\hbar\omega}{e^{\hbar\omega/k_BT}-1}=\frac{\hbar}{\pi^2c^3}\int_0^\infty\!\frac{\omega^3\,d\omega}{e^{\hbar\omega/k_BT}-1}=\frac{\pi^2}{15}\frac{(k_BT)^4}{(\hbar c)^3},
\qquad
\frac NV=\frac{2\zeta(3)}{\pi^2}\Big(\frac{k_BT}{\hbar c}\Big)^3 .
$$

- $U/V$, $N/V$: energy and number density of photons; $\zeta(3)=1.2021$. The integrand of the middle expression is Planck's law.

The flux from a surface is $(c/4)U/V=\sigma T^4$ with $\sigma=\pi^2k_B^4/60\hbar^3c^2=5.670\times10^{-8}\ \text{W m}^{-2}\text{K}^{-4}$. For the cosmic microwave background, $T=2.7255$ K (Fixsen 2009):

| Quantity | Value |
|---|---|
| photon number density | $411\ \text{cm}^{-3}$ |
| energy density | $0.261\ \text{eV cm}^{-3}=4.17\times10^{-14}\ \text{J m}^{-3}$ |
| mean photon energy $=2.701\,k_BT$ | 0.634 meV |
| occupation at the peak of $B_\nu$ (160 GHz) | 0.063 |
| occupation at 1.42 GHz | 39 |

Planck's 1900 derivation quantised the energies of material oscillators. The derivation here quantises the field, and the factor $(e^{\hbar\omega/k_BT}-1)^{-1}$ is the mean occupation of a field mode. The Rayleigh–Jeans catastrophe is the classical value $k_BT$ per mode summed over infinitely many modes; quantisation freezes out modes with $\hbar\omega\gg k_BT$. The zero-point term, which also sums to infinity, is the one that was dropped: it does not depend on $T$ and exerts no net force on a wall that has the same vacuum on both sides.

### Example 3. Is it a wave or a stream of photons?

Apply (8.3).

| Source | Parameters | $\bar n$ per mode |
|---|---|---|
| FM transmitter | 100 kW at 100 MHz, bandwidth 200 kHz | $7.5\times10^{24}$ |
| Helium–neon laser | 1 mW at 632.8 nm, linewidth 1 MHz | $3.2\times10^{9}$ |
| Cosmic background at 1.42 GHz | $T=2.7255$ K | 39 |
| Room-temperature radiation at 10 μm | $T=300$ K | 0.008 |
| Sunlight at 500 nm | $T=5772$ K | 0.007 |

The transmitter emits $1.5\times10^{30}$ photons per second; no experiment could tell its field from a classical one. The laser is also deep in the wave regime mode by mode, although its photon flux, $3.2\times10^{15}\ \text{s}^{-1}$, is small enough to be counted one at a time after attenuation, and the counts are then Poissonian. Sunlight has $\bar n\ll1$: optical thermal light is a dilute gas of photons, with the wave term of (8.4) negligible. Radio astronomy at 1.4 GHz is the opposite: $\bar n\gg1$, the noise is wave noise, $\Delta n/\bar n\approx1$ per mode, and averaging over $\mathcal M=t_{\rm int}\Delta\nu$ modes gives the radiometer equation $\Delta T/T=1/\sqrt{t_{\rm int}\Delta\nu}$.

For a lamp filtered to $\Delta\nu=1$ THz and a detector gate of 1 ns, $\mathcal M=10^3$, and the excess variance $\bar n_{\rm tot}^2/\mathcal M$ is invisible unless thousands of photons arrive per gate. That is why photon bunching went unnoticed until Hanbury Brown and Twiss looked for it in correlations (Module 11, Section 8.2).

For scale, the vacuum field of one mode of a cavity of volume $\lambda^3$ at 633 nm is, by (7.5), $\mathcal E=2.6\times10^5$ V/m, while the 1 mW beam focused to $1\ \text{mm}^2$ has amplitude 870 V/m. The vacuum field of a single mode is large; it is unobtrusive because it cannot do net work on a ground-state detector.

### Example 4. The lifetime of the hydrogen 2p state

For $2p\to1s$, $\hbar\omega_0=\tfrac34\times13.60\ \text{eV}=10.20$ eV, so $\omega_0=1.550\times10^{16}\ \text{rad/s}$ ($\lambda=121.6$ nm, Lyman α). With the wavefunctions of Module 06, $\langle1s\vert z\vert2p,m{=}0\rangle=(2^7\sqrt2/3^5)\,a_0=0.745\,a_0$, and the other components vanish for $m=0$, so $\lvert\mathbf r_{ge}\rvert^2=(2^{15}/3^{10})\,a_0^2=0.555\,a_0^2$, the same for each $m$. Then (10.2) gives

$$
\Gamma=\frac43\,\alpha\,\frac{\omega_0^3}{c^2}\,(0.555\,a_0^2)=6.26\times10^8\ \text{s}^{-1},\qquad\tau=\frac1\Gamma=1.60\ \text{ns},
$$

- $\Gamma$: decay rate of each $2p$ state; $\tau$: its mean lifetime; $a_0=0.5292$ Å: Bohr radius.

This agrees with the measured lifetime, 1.60 ns. The natural linewidth is $\Gamma/2\pi=99.6$ MHz, and $\Gamma/\omega_0=4.0\times10^{-8}\approx0.1\,\alpha^3$: the atom completes some $4\times10^6$ cycles per lifetime. Because $\Gamma\propto\omega_0^3\lvert\mathbf d\rvert^2$, the 21 cm hyperfine transition of the same atom, a magnetic dipole at a frequency $1.7\times10^6$ times lower, lives eleven million years (Problem 10).

### Example 5. Silicon as a quantum field

Silicon has $\Theta_D=645$ K, atomic mass 28.09 u, number density $n=4.99\times10^{28}\ \text{m}^{-3}$ and bond length 2.35 Å.

*Zero-point energy.* $E_0/N=\tfrac98k_B\Theta_D=62.5$ meV per atom, 1.4% of the cohesive energy (4.63 eV per atom). It scales as $M^{-1/2}$, so $^{30}$Si is bound more tightly than $^{28}$Si by about 2 meV per atom, enough to make the lattice constant depend measurably on isotope.

*Zero-point motion.* From (9.3), $\langle\lvert\mathbf u\rvert^2\rangle^{1/2}=0.078$ Å, 3% of the bond length, at $T=0$.

*Low-temperature heat capacity.* Differentiating $U/V$ in (9.3), $C=\tfrac{12\pi^4}{5}nk_B(T/\Theta_D)^3=6.0\times10^2\ \text{J m}^{-3}\text{K}^{-1}$ at 10 K, against $1.64\times10^6$ at 300 K. The Debye speed implied by $\Theta_D$ is $\bar c=k_B\Theta_D/\hbar(6\pi^2n)^{1/3}=5.9$ km/s.

*Mean free path.* At 300 K, $\kappa=148\ \text{W m}^{-1}\text{K}^{-1}$, so (9.4) gives $\ell=3\kappa/C\bar c=46$ nm, about 200 bond lengths. This is an average weighted towards the numerous short-wavelength phonons; a large share of the heat is carried by long-wavelength phonons with free paths of order a micron, which is why conductivity falls in silicon films and nanowires thinner than that.

*Ballistic limit.* One channel at 0.1 K has $g_0=9.5\times10^{-14}$ W/K. The suspended bridge of Schwab et al. had four legs each with four acoustic modes, and its conductance levelled off at $16g_0$ below about 0.6 K.

## Applications

**Casimir force measurements.** Sparnaay (1958) saw an attraction between metal plates with an uncertainty as large as the effect. Lamoreaux (1997) used a torsion pendulum, a gold-coated spherical lens and a plate at 0.6–6 μm and reported agreement with theory at the 5% level, although the finite-conductivity correction, which exceeds 10% at the short end of that range, was not in the original analysis. Mohideen and Roy (1998) reached 1% at 0.1–0.9 μm with an atomic force microscope (worked example 1). Bressi et al. (2002) made the only precise measurement in Casimir's original parallel-plate geometry, at 0.5–3 μm and 15% precision. Chan et al. (2001) used the force to drive a micromechanical torsional device, and at sub-micron gaps it is a practical cause of stiction in such devices. Munday, Capasso and Parsegian (2009) measured a *repulsive* Casimir–Lifshitz force, which the Lifshitz theory predicts between two materials immersed in a fluid of intermediate permittivity (gold and silica in bromobenzene). Fong et al. (2019) observed heat flowing between two membranes a few hundred nanometres apart in vacuum, carried by the Casimir coupling of their phonon modes. The open question of the thermal correction is described in Section 5.3.

**Blackbody radiation.** The FIRAS instrument on COBE found the cosmic background to be a Planck spectrum to within its measurement accuracy of about 50 parts per million of the peak intensity, at $T=2.7255\pm0.0006$ K (Fixsen 2009). It is the most accurate blackbody known, and its spectrum is the occupation number of free-field modes, measured.

**Photon counting.** Superconducting nanowire and transition-edge detectors register single optical and near-infrared photons with system efficiencies above 90% (transition-edge sensors since about 2008, nanowires since about 2013), and transition-edge sensors resolve photon number. With them the three cases of (8.4) are routine laboratory observations: Poissonian counts from a laser, bunching from thermal light, antibunching from single emitters. Shot noise, the $\bar n$ term, limits every optical interferometer; in the gravitational-wave detectors it is reduced by injecting squeezed vacuum into the unused port, the vacuum fluctuations of that one field mode being the noise source (Module 17).

**Vacuum fluctuations observed directly.** Riek et al. (2015) sampled the electric field of the vacuum in the multi-terahertz range with femtosecond probe pulses in an electro-optic crystal, and found the extra noise expected from $\langle0\vert\mathbf E^2\vert0\rangle$ averaged over the space-time volume of the probe (Problem 3 estimates the size).

**Phonons.** The $T^3$ heat capacity is the standard thermometric check of any insulating crystal below a few kelvin, and the lattice thermal conductivity $\kappa=\tfrac13C\bar c\ell$ with anharmonic $\ell$ controls conductive heat transport in the Earth's lower mantle, where it is obtained from diamond-anvil measurements and first-principles anharmonic calculations. The conductance quantum $g_0$ sets the floor on thermal isolation of nanoscale bolometers.

**Controlled spontaneous emission.** Purcell enhancement in micro- and nanocavities is the basis of efficient single-photon sources, and inhibited emission in photonic band-gap structures is its counterpart.

**Ambient-noise seismology.** Equation (3.13) is the theorem behind retrieving Green's functions from noise correlations. The classical derivations (Lobkis and Weaver 2001, and later work) assume equipartition of modes at an effective temperature; the quantum version shows what replaces equipartition when $\hbar\omega\gtrsim k_BT$, a regime reached by gigahertz mechanical resonators in dilution refrigerators and never by the Earth.

**Lattice field theory.** Script 01 is a one-dimensional free lattice field theory. The same discretisation in four Euclidean dimensions, with interactions, is how quantum chromodynamics is solved numerically ([Module 23](../23-gauge-theories/README.md)).

## Computational lab

Run each script from the repository root, for example `.venv/bin/python modules/19-free-quantum-fields/code/01_lattice_scalar_field.py`. All four use natural units; script 02 switches to SI for the laboratory numbers.

**`01_lattice_scalar_field.py`** puts the 1+1-dimensional field on a ring of oscillators. It checks the lattice dispersion relation (9.1) against direct diagonalisation, the equal-time vacuum correlation against $K_0(mr)/2\pi$ of (3.4), the divergence of the vacuum energy density as $2/\pi a^2$ and of the point variance as $(1/2\pi)\ln(8/ma)$ against the convergence of a smeared variance, and the commutator against the continuum retarded function $\tfrac12\theta(t-\lvert x\rvert)J_0(m\sqrt{t^2-x^2})$.

![Lattice scalar field: dispersion, vacuum correlations, the commutator light cone and cutoff dependence](figures/lattice_scalar_field.png)

Look at panel (c) beside panel (b): the correlation is non-zero at separations where the commutator vanishes. Panel (d) is Section 3.1 in one picture, the field at a point is cutoff-dependent and the smeared field is not. *Try:* set `M = 0.05` and watch the correlation become logarithmic; increase the lattice spacing until the commutator visibly leaks beyond the cone and compare the front width with $(a^2t/8)^{1/3}$; add the thermal factor $\coth(\omega/2T)$ and test (3.13) (Problem 12).

**`02_casimir_regularised.py`** computes the regulated sums of Section 5 for several cutoff functions, the exact zero-point energy of a clamped chain (5.5), the plate energy (5.7), and the Lifshitz integral (5.8) for the plasma model, then prints the numbers of worked example 1.

![Casimir effect: regulator independence, lattice cutoff, finite conductivity and pressure in SI units](figures/casimir_regularisation.png)

Panel (a) is the central result: the smooth regulators approach $-1/12$ quadratically in $\varepsilon$, and the sharp cutoff does not approach it at all. Panel (c) shows how far the first-order conductivity correction can be trusted. *Try:* a regulator with $f(0)\neq1$, to see what the universal term depends on; Dirichlet–Neumann walls, $\omega_n=(n+\tfrac12)\pi/a$, which repel (Problem 6); a mass term (Problem 13).

**`03_feynman_propagator.py`** integrates (3.9) by brute force. For one mode it does the frequency integral along the real axis with finite $\epsilon$, for all four pole prescriptions in the table of Section 3.3, and checks (3.11); in 3+1 dimensions it does the radial momentum integral and compares with the Bessel-function forms on both sides of the light cone; in the frequency domain it verifies (3.12).

![Feynman propagator: one mode, pole prescriptions, position space across the light cone and the frequency-domain boundary condition](figures/feynman_propagator.png)

In panel (c) the imaginary part vanishes outside the cone (up to the smoothing $\eta$) while the real part does not: that is (3.6) and (3.3) together. Panel (d) is the sentence in bold in Section 3.3. *Try:* reduce `ETA` and watch the light-cone singularity sharpen; repeat part 2 for $m\to0$ and compare with the closed form of Problem 4; build the thermal time-ordered function of one mode, $D_F+\bar n\cos(Et)/E$, and check that its real part is the $C(t)$ of Section 3.4.

**`04_vacuum_entanglement_area_law.py`** evaluates (3.14) for blocks of lattice sites. It checks two coupled oscillators against the closed form of Module 04, recovers the slope $\tfrac13$ of the conformal-field-theory law $S=\tfrac13\ln\ell$ on a massless ring, proves numerically that the entropy of a strip in two dimensions is the sum of the entropies of gapped one-dimensional chains, one per transverse wavenumber, and shows that a square block has $S\propto L$ and not $L^2$.

![Vacuum entanglement: logarithm in one dimension, transverse-mode decomposition, and the area law in two](figures/vacuum_entanglement.png)

Panel (b) is the explanation of the area law: every transverse mode with $k_y\neq0$ is gapped and contributes an entropy that no longer grows with the width of the strip, so the total counts transverse modes, which is to say boundary sites. The coefficient, about 0.077 nats per boundary site here, depends on the lattice and is not universal; the small logarithmic correction from the corners of the square is. *Try:* a mass, to see the coefficient fall (Problem 14); a three-dimensional lattice with a strip geometry, which needs only a second transverse sum.

## Common pitfalls

- **Reading $\phi(x)$ as a wavefunction.** It is an operator labelled by $x$. The one-particle wavefunction is $\langle0\vert\phi(x)\vert\psi\rangle$, and it exists only for one-particle states.
- **Taking $D(x-y)\neq0$ outside the light cone for faster-than-light propagation.** Signalling is controlled by the commutator, which vanishes there. $D$ is a correlation in the vacuum state.
- **Using the Feynman propagator as a response function.** The response of the field to a source is $G_R$. $D_F$ is not causal, is complex in the time domain, and appears in amplitudes, not in equations of motion for expectation values.
- **Thinking of a classical wave as a state with a large definite number of quanta.** It is a coherent state, with Poissonian number and a definite phase. A number state has zero mean field.
- **Treating normal ordering as a derivation that vacuum energy is zero.** It is a choice of origin. Differences of vacuum energy are physical; the absolute value matters only to gravity, where the problem is open.
- **Regularising with a sharp cutoff, or trusting "$1+2+3+\dots=-\tfrac1{12}$" as arithmetic.** The finite part is defined only after an extensive divergent term has been identified and attributed to something physical.
- **Quoting $\pi^2\hbar c/240a^4$ as the measured Casimir force.** At 100 nm real metals give about half of it, and roughness and patch potentials are comparable corrections.
- **Assuming the photon has a longitudinal state because it has spin 1,** or that the instantaneous Coulomb potential of Coulomb gauge violates causality. Neither $A^0$ nor the transverse projector is observable.
- **Carrying the pseudomomentum of a phonon over as momentum.** $\hbar\mathbf k$ of a phonon is conserved modulo a reciprocal lattice vector and is not the mechanical momentum of the crystal. For a photon in vacuum the distinction disappears.
- **Forgetting the sign in time ordering and in closed loops for fermions,** which is the operator form of the exclusion principle and returns in every Feynman diagram of Module 20.

## Summary

| Equation | Meaning |
|---|---|
| $\partial_\mu\big(\partial\mathcal L/\partial(\partial_\mu\phi)\big)=\partial\mathcal L/\partial\phi$ (1.3) | field equations from a Lagrangian density |
| $T^\mu{}_\nu=\dfrac{\partial\mathcal L}{\partial(\partial_\mu\phi)}\partial_\nu\phi-\delta^\mu_\nu\mathcal L$ (1.6) | energy, momentum and their fluxes from translation symmetry |
| $[\phi(t,\mathbf x),\pi(t,\mathbf y)]=i\delta^3(\mathbf x-\mathbf y)$ (2.1) | canonical quantisation |
| $\phi=\int\!\frac{d^3p}{(2\pi)^3}\frac{1}{\sqrt{2E_{\mathbf p}}}(a_{\mathbf p}e^{-ip\cdot x}+a^\dagger_{\mathbf p}e^{ip\cdot x})$ (2.2) | the field as a sum of oscillators; quanta are particles |
| $\rho_{\rm vac}=\int\!\frac{d^3p}{(2\pi)^3}\tfrac12E_{\mathbf p}\simeq\Lambda^4/16\pi^2$ (2.5) | zero-point energy density, removed by normal ordering |
| $D(x-y)=\int\!\frac{d^3p}{(2\pi)^3}\frac{e^{-ip\cdot(x-y)}}{2E_{\mathbf p}}=\dfrac{mK_1(m\sigma)}{4\pi^2\sigma}$ (3.1), (3.3) | vacuum correlation; non-zero at spacelike separation |
| $[\phi(x),\phi(y)]=0$ for $(x-y)^2<0$ (3.6) | microcausality |
| $D_F=\int\!\frac{d^4p}{(2\pi)^4}\dfrac{i\,e^{-ip\cdot(x-y)}}{p^2-m^2+i\epsilon}=-iG_R+D(y-x)$ (3.9), (3.11) | Feynman propagator: retarded response plus vacuum fluctuation |
| $\tilde C_T=\coth(\omega/2T)\operatorname{Im}\tilde G_R$ (3.13) | fluctuation–dissipation; noise correlations give the Green's function |
| $Q=\int\!\frac{d^3p}{(2\pi)^3}(a^\dagger a-b^\dagger b)$ (4.4) | charge; antiparticles |
| $E_{\rm Cas}/A=-\pi^2\hbar c/720a^3$, $P=-\pi^2\hbar c/240a^4$ (5.7) | Casimir effect, independent of the regulator |
| $\{a,a^\dagger\}=\{b,b^\dagger\}=(2\pi)^3\delta^3$ (6.5) | Dirac field: anticommutators, forced by positivity and causality |
| $[a_{\mathbf k\lambda},a^\dagger_{\mathbf k'\lambda'}]=(2\pi)^3\delta^3\delta_{\lambda\lambda'}$, $\lambda=1,2$ (7.3) | photons: two transverse polarisations |
| $\bar N=\int\!\frac{d^3p}{(2\pi)^3}\lvert\tilde\jmath(p)\rvert^2/2E_{\mathbf p}$ (8.2) | a classical source radiates a coherent state |
| $(\Delta n)^2=\bar n+\bar n^2$ (8.4) | thermal light: particle noise plus wave noise |
| $E_0=\tfrac98Nk_B\Theta_D$; $U/V=\tfrac{\pi^2}{10}(k_BT)^4/(\hbar\bar c)^3$ (9.3) | phonons: cutoff-dependent and universal quantities |
| $\Gamma=\omega_0^3\lvert\mathbf d_{ge}\rvert^2/3\pi\varepsilon_0\hbar c^3$ (10.2) | spontaneous emission |

## Further reading

**Textbooks**

- M. E. Peskin and D. V. Schroeder, *An Introduction to Quantum Field Theory* (1995), chapters 2 and 3. The conventions of this module are theirs.
- D. Tong, *Lectures on Quantum Field Theory* (University of Cambridge lecture notes, 2006), chapters 1, 2, 4, 5 and 6. Chapter 2 includes the Casimir effect in one dimension.
- S. Weinberg, *The Quantum Theory of Fields*, vol. 1 (1995), chapter 5: why fields, antiparticles and the spin-statistics connection follow from Lorentz invariance and causality.
- M. D. Schwartz, *Quantum Field Theory and the Standard Model* (2014), chapters 2, 3, 8, 12 and 15 (the last on the Casimir effect with several regulators).
- C. Cohen-Tannoudji, J. Dupont-Roc and G. Grynberg, *Photons and Atoms: Introduction to Quantum Electrodynamics* (1989): Coulomb-gauge and covariant quantisation in full.
- R. Loudon, *The Quantum Theory of Light*, 3rd ed. (2000), chapters 4 to 6: field quantisation, coherence and photon statistics.
- P. W. Milonni, *The Quantum Vacuum* (1994): Casimir forces, spontaneous emission and the vacuum-fluctuation and radiation-reaction pictures.
- N. W. Ashcroft and N. D. Mermin, *Solid State Physics* (1976), chapters 22 to 25: phonons, heat capacity, anharmonicity and thermal conductivity.
- M. Bordag, G. L. Klimchitskaya, U. Mohideen and V. M. Mostepanenko, *Advances in the Casimir Effect* (2009).
- R. F. Streater and A. S. Wightman, *PCT, Spin and Statistics, and All That* (1964), for the theorem in its rigorous form.

**Papers**

- H. B. G. Casimir, "On the attraction between two perfectly conducting plates", Proc. K. Ned. Akad. Wet. 51, 793 (1948).
- E. M. Lifshitz, "The theory of molecular attractive forces between solids", Sov. Phys. JETP 2, 73 (1956).
- S. K. Lamoreaux, "Demonstration of the Casimir force in the 0.6 to 6 μm range", Phys. Rev. Lett. 78, 5 (1997).
- U. Mohideen and A. Roy, "Precision measurement of the Casimir force from 0.1 to 0.9 μm", Phys. Rev. Lett. 81, 4549 (1998), arXiv:physics/9805038.
- G. Bressi, G. Carugno, R. Onofrio and G. Ruoso, "Measurement of the Casimir force between parallel metallic surfaces", Phys. Rev. Lett. 88, 041804 (2002).
- A. O. Sushkov, W. J. Kim, D. A. R. Dalvit and S. K. Lamoreaux, "Observation of the thermal Casimir force", Nature Physics 7, 230 (2011), arXiv:1011.5219.
- G. L. Klimchitskaya, U. Mohideen and V. M. Mostepanenko, "The Casimir force between real materials: experiment and theory", Rev. Mod. Phys. 81, 1827 (2009).
- R. L. Jaffe, "Casimir effect and the quantum vacuum", Phys. Rev. D 72, 021301 (2005), arXiv:hep-th/0503158.
- K. Y. Fong et al., "Phonon heat transfer across a vacuum through quantum fluctuations", Nature 576, 243 (2019).
- W. Pauli, "The connection between spin and statistics", Phys. Rev. 58, 716 (1940).
- R. J. Glauber, "The quantum theory of optical coherence", Phys. Rev. 130, 2529 (1963).
- H. J. Kimble, M. Dagenais and L. Mandel, "Photon antibunching in resonance fluorescence", Phys. Rev. Lett. 39, 691 (1977).
- R. G. Hulet, E. S. Hilfer and D. Kleppner, "Inhibited spontaneous emission by a Rydberg atom", Phys. Rev. Lett. 55, 2137 (1985).
- K. Schwab, E. A. Henriksen, J. M. Worlock and M. L. Roukes, "Measurement of the quantum of thermal conductance", Nature 404, 974 (2000).
- C. Riek et al., "Direct sampling of electric-field vacuum fluctuations", Science 350, 420 (2015).
- D. J. Fixsen, "The temperature of the cosmic microwave background", Astrophys. J. 707, 916 (2009), arXiv:0911.1955.
- H. B. Callen and T. A. Welton, "Irreversibility and generalized noise", Phys. Rev. 83, 34 (1951); O. I. Lobkis and R. L. Weaver, "On the emergence of the Green's function in the correlations of a diffuse field", J. Acoust. Soc. Am. 110, 3011 (2001).
- L. Bombelli, R. K. Koul, J. Lee and R. D. Sorkin, "Quantum source of entropy for black holes", Phys. Rev. D 34, 373 (1986); M. Srednicki, "Entropy and area", Phys. Rev. Lett. 71, 666 (1993), arXiv:hep-th/9303048; P. Calabrese and J. Cardy, "Entanglement entropy and quantum field theory", J. Stat. Mech. P06002 (2004), arXiv:hep-th/0405152.
