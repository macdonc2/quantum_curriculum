# Module 18: Relativistic quantum mechanics

## Overview

The Schrödinger equation is Galilean invariant ([Module 10](../10-symmetries/README.md), section 2.3) and treats time and space differently: first order in one, second order in the other. This module asks what replaces it when the symmetry group is the Poincaré group of special relativity. The answer comes in two layers. The first is kinematic and exact: Wigner's classification says that a particle *is* an irreducible unitary representation of the Poincaré group, labelled by a mass and a spin (or, if massless, a helicity). The second is dynamical and only partly successful: the Klein–Gordon and Dirac wave equations. The Dirac equation predicts spin-½, the magnetic moment $g=2$, the fine structure of hydrogen to all orders in $Z\alpha$, and the existence of antimatter. It also produces negative-energy solutions, transmission into arbitrarily high barriers, and a velocity operator with eigenvalues $\pm c$. These are not defects of the equation. They are signs that a relativistic wave equation cannot be the Schrödinger equation of one particle, and they are resolved when $\psi$ becomes a quantum field in [Module 19](../19-free-quantum-fields/README.md).

The module is the bridge between the two halves of the curriculum. It switches to natural units ($\hbar=c=1$), which every later module uses, and it builds the spinor and gamma-matrix machinery on which quantum electrodynamics and the Standard Model run. It also has direct applications of its own: relativistic effects decide the colour of gold and the melting point of mercury, set the K$\alpha$ doublet used in every X-ray diffractometer, and govern electrons in graphene, where the Dirac equation holds with $c$ replaced by a velocity 300 times smaller.

**Prerequisites.** [Module 06](../06-central-potentials-hydrogen/README.md) (hydrogen, fine structure, minimal coupling) and [Module 10](../10-symmetries/README.md) (generators, Lie algebras, parity and time reversal), and through them Module 05 (spin-½, addition of angular momentum). Section 9 uses the Landau–Zener formula of [Module 08](../08-time-dependent-dynamics/README.md), section 6.

**Learning objectives.** After this module you will be able to:

- convert any expression between natural and SI units and estimate scales in either;
- state the Lorentz and Poincaré algebras, decompose the Lorentz algebra into two copies of su(2), and classify particles by mass and spin or helicity;
- derive the Klein–Gordon and Dirac equations and their conserved currents, and say why neither supports a one-particle probability interpretation;
- manipulate gamma matrices in any basis, transform spinors under rotations and boosts, and construct and use the plane-wave spinors $u(p)$, $v(p)$ and their spin sums;
- distinguish helicity from chirality and Dirac from Weyl and Majorana fermions;
- derive the Pauli equation, $g=2$ and the fine-structure Hamiltonian by the Foldy–Wouthuysen method, and solve the Dirac equation for hydrogen exactly;
- analyse the Klein step, zitterbewegung and hole theory, and explain why they force a many-particle field theory;
- apply C, P and T to spinors and bilinears.

## Bridge from wave physics

**What carries over exactly.**

- *The Lorentz group is the symmetry group of the wave equation.* The operator $\partial_t^2-c^2\nabla^2$ is invariant under Lorentz transformations built with the wave speed $c$, whatever the wave. For sound this is a curiosity, because the medium singles out a rest frame; for light there is no medium and the symmetry is exact. Everything in section 2 is the representation theory of a group you have been using implicitly.
- *The Klein–Gordon equation is the wave equation with a cutoff.* Its dispersion relation $\omega^2=k^2+m^2$ is that of a single mode of a waveguide, of an SH mode in a plate, of electromagnetic waves in a plasma, and of acoustic waves in an isothermal stratified atmosphere above the acoustic cutoff. The mass is the cutoff frequency. Below it the wave is evanescent with decay length $1/m$ (the reduced Compton wavelength), the static Green's function is the screened potential $e^{-mr}/4\pi r$, and phase and group velocities satisfy $v_pv_g=1$ with $v_g<1<v_p$.
- *The Dirac equation in one dimension is coupled-mode theory.* In the chiral basis (equation 5.6) it reads $i(\partial_t+\partial_x)\psi_R=m\psi_L$, $i(\partial_t-\partial_x)\psi_L=m\psi_R$: a right-going and a left-going wave, each non-dispersive on its own, coupled at rate $m$. These are the coupled-mode equations of a Bragg grating or a periodically layered medium near a stop band ([Module 03](../03-one-dimensional-systems/README.md), section on periodic potentials). The gap $2m$ between positive and negative energies is the stop band, zitterbewegung is the beat between the two branches, and Klein tunnelling is transmission through a region where the band structure has been shifted so far that the incident frequency lies in the *lower* pass band. This is why the Dirac equation has been simulated in photonic and phononic lattices.

**Where the map fails.**

- A real classical field uses negative frequencies only as the complex conjugates of positive ones. A complex quantum wavefunction has independent negative-frequency solutions, and they are states of energy $-\sqrt{p^2+m^2}$. No amount of care removes them; their reinterpretation as antiparticles is the main result of the module.
- A spinor changes sign under a rotation by $2\pi$. No scalar, vector or tensor wave field does. Displacement, stress and electromagnetic fields are all built from the representations $(n_+,n_-)$ of section 2.2 with $n_++n_-$ an integer.
- In a waveguide, or in graphene, the "Lorentz" symmetry belongs to one mode at low energy and the medium supplies a preferred frame. In vacuum the symmetry is exact, and that exactness is what forbids a one-particle theory: it ties the existence of the lower band to causality (section 9.6).

## 1. Natural units

### 1.1 The rule

From here to the end of the curriculum $\hbar=c=1$. Then time and length have the same unit, and energy, mass, momentum, frequency and wavenumber have the inverse of it. One unit is left, conventionally of energy (eV, MeV, GeV). A quantity $X$ has **mass dimension** $d$, written $[X]=d$, if it is measured in $(\text{energy})^d$. To return to SI, multiply by the unique product $\hbar^a c^b$ that gives the required SI dimensions:

$$
\hbar c = 197.327\ \text{MeV fm},\qquad \hbar = 6.58212\times10^{-16}\ \text{eV s},\qquad c=2.99792458\times10^{8}\ \text{m/s}.
\tag{1.1}
$$

| Quantity | $[X]$ | SI value of one natural unit |
|---|---|---|
| energy $E$ | 1 | $1\ \text{GeV}=1.60218\times10^{-10}$ J |
| mass $m=E/c^2$ | 1 | $1\ \text{GeV}=1.78266\times10^{-27}$ kg |
| momentum $p=E/c$ | 1 | $1\ \text{GeV}=5.34429\times10^{-19}$ kg m/s |
| temperature $T=E/k_B$ | 1 | $1\ \text{eV}=1.16045\times10^{4}$ K |
| decay rate $\Gamma=\hbar/\tau$ | 1 | $1\ \text{GeV}=1.51927\times10^{24}\ \text{s}^{-1}$ |
| length $\ell=\hbar c/E$ | $-1$ | $1\ \text{GeV}^{-1}=0.197327$ fm; $1\ \text{eV}^{-1}=197.327$ nm |
| time $t=\hbar/E$ | $-1$ | $1\ \text{GeV}^{-1}=6.58212\times10^{-25}$ s |
| cross-section $(\hbar c)^2/E^2$ | $-2$ | $1\ \text{GeV}^{-2}=0.389379$ mb ($1\ \text{b}=10^{-28}\ \text{m}^2$) |
| velocity, action, angular momentum | 0 | in units of $c$ and $\hbar$ |
| electric charge | 0 | $e=\sqrt{4\pi\alpha}=0.302822$ |
| electric field $\mathcal E$ | 2 | $1\ \text{V/m}=6.5163\times10^{-7}\ \text{eV}^2$; $e\mathcal E$: $1.97327\times10^{-7}\ \text{eV}^2$ per V/m |
| magnetic field $B$ | 2 | $1\ \text{T}=195.353\ \text{eV}^2$; $eB$: $59.157\ \text{eV}^2$ per tesla |
| wavefunction in 3D, $\psi$ | 3/2 | $\lvert\psi\rvert^2$ is a number per volume |
| Newton's constant $G$ | $-2$ | $G=1/M_{\rm Pl}^2$, $M_{\rm Pl}=1.2209\times10^{19}$ GeV |

### 1.2 Electromagnetism

Electromagnetic quantities are in Heaviside–Lorentz units: $\varepsilon_0=\mu_0=1$, so that Maxwell's equations read $\nabla\cdot\boldsymbol{\mathcal E}=\rho$ and so on with no factors of $4\pi$, the Coulomb energy of charges $q_1,q_2$ is $q_1q_2/4\pi r$, and

$$
\alpha=\frac{e^2}{4\pi}=\frac{1}{137.036}\qquad\Bigl(\text{SI: }\alpha=\frac{e^2}{4\pi\varepsilon_0\hbar c}\Bigr).
\tag{1.2}
$$

**Symbols**

- $e>0$: the elementary charge (dimensionless in natural units). The electron has charge $q=-e$.
- $\alpha$: fine-structure constant (dimensionless in every system).
- $\boldsymbol{\mathcal E}$, $\mathbf B$: electric and magnetic fields (mass dimension 2). $\mathcal E$ is used for the field so that $E$ stays an energy.

The products $e\mathcal E$ and $eB$ are the same force in every unit system, which gives the conversions in the table: $(e\mathcal E)_{\rm nat}=e_{\rm SI}\mathcal E_{\rm SI}\,\hbar c$ and $(eB)_{\rm nat}=e_{\rm SI}B_{\rm SI}\,\hbar c^2$, each then expressed in $\text{eV}^2$.

### 1.3 Worked conversions

*The electron's three lengths.* With $m_e=0.510999$ MeV: the reduced Compton wavelength is $1/m_e=197.327/0.510999\ \text{fm}=386.16$ fm; the Bohr radius is $1/\alpha m_e=137.036\times386.16\ \text{fm}=0.52918$ Å; the classical electron radius is $\alpha/m_e=2.8179$ fm. Each is $\alpha$ times the one before. As a time, $1/m_e=1.288\times10^{-21}$ s. The Rydberg energy is $\alpha^2m_e/2=13.606$ eV.

*Restoring factors.* The Bohr energy $E_n=-\alpha^2m/2n^2$ must be an energy, and $m$ becomes $mc^2$: $E_n=-\alpha^2mc^2/2n^2$. The Bohr radius $1/\alpha m$ must be a length: $\hbar/\alpha mc$.

*A cross-section.* The Thomson cross-section is $\sigma_T=\tfrac{8\pi}{3}\alpha^2/m_e^2$. Numerically $\tfrac{8\pi}{3}(137.036)^{-2}(0.510999\times10^{-3}\ \text{GeV})^{-2}=1708.5\ \text{GeV}^{-2}$, and $1708.5\times0.389379\ \text{mb}=665.2$ mb $=0.6652$ b.

*Lifetime and width.* The muon lifetime $\tau_\mu=2.197\ \mu$s is a width $\Gamma=\hbar/\tau=6.582\times10^{-16}\ \text{eV s}/2.197\times10^{-6}\ \text{s}=3.00\times10^{-10}$ eV. The $Z$ boson, with $\Gamma=2.4955$ GeV, lives $6.582\times10^{-25}/2.4955=2.64\times10^{-25}$ s.

*A field.* The combination $m_e^2/e$ will appear in section 9 as the field at which the vacuum breaks down. $m_e^2=2.6112\times10^{11}\ \text{eV}^2$, and dividing by $1.97327\times10^{-7}\ \text{eV}^2$ per V/m gives $\mathcal E_c=1.3233\times10^{18}$ V/m. The magnetic equivalent is $2.6112\times10^{11}/59.157=4.414\times10^{9}$ T.

## 2. The Lorentz and Poincaré groups

### 2.1 Lorentz transformations and their generators

Events are labelled $x^\mu=(t,\mathbf x)$. A Lorentz transformation is a linear map $x'^\mu=\Lambda^\mu{}_\nu x^\nu$ that preserves $x\cdot x=\eta_{\mu\nu}x^\mu x^\nu=t^2-\lvert\mathbf x\rvert^2$:

$$
\Lambda^{\mathsf T}\eta\,\Lambda=\eta .
\tag{2.1}
$$

**Symbols**

- $\Lambda^\mu{}_\nu$: a real $4\times4$ matrix (dimensionless); $\eta=\operatorname{diag}(1,-1,-1,-1)$ is the metric of [notation](../notation.md). Indices are lowered and raised with $\eta$: $x_\mu=\eta_{\mu\nu}x^\nu=(t,-\mathbf x)$.

Equation (2.1) gives $\det\Lambda=\pm1$ and $\lvert\Lambda^0{}_0\rvert\ge1$, so the group has four disconnected pieces. The piece containing the identity, the proper orthochronous group $SO^+(1,3)$, consists of rotations and boosts. The other three are reached from it by parity P, time reversal T and their product (section 10). Near the identity $\Lambda^\mu{}_\nu=\delta^\mu_\nu+\omega^\mu{}_\nu$, and (2.1) requires $\omega_{\mu\nu}=-\omega_{\nu\mu}$: six parameters. On whatever the transformation acts (states, or the components of a field) it is represented by

$$
U(\Lambda)=\exp\Bigl(-\tfrac{i}{2}\,\omega_{\mu\nu}J^{\mu\nu}\Bigr)=\exp\bigl(-i\boldsymbol\theta\cdot\mathbf J-i\boldsymbol\zeta\cdot\mathbf K\bigr),
\qquad J^i=\tfrac12\epsilon^{ijk}J^{jk},\quad K^i=J^{0i},
$$

with $\theta^i=\tfrac12\epsilon^{ijk}\omega_{jk}$ and $\zeta^i=\omega_{0i}$, and the generators obey the **Lorentz algebra**

$$
[J^{\mu\nu},J^{\rho\sigma}]=i\bigl(\eta^{\nu\rho}J^{\mu\sigma}-\eta^{\mu\rho}J^{\nu\sigma}-\eta^{\nu\sigma}J^{\mu\rho}+\eta^{\mu\sigma}J^{\nu\rho}\bigr),
\tag{2.2}
$$

$$
[J^i,J^j]=i\epsilon^{ijk}J^k,\qquad[J^i,K^j]=i\epsilon^{ijk}K^k,\qquad[K^i,K^j]=-i\epsilon^{ijk}J^k .
\tag{2.3}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $J^{\mu\nu}=-J^{\nu\mu}$ | the six generators of the Lorentz group | dimensionless (units of $\hbar$) |
| $\mathbf J$ | rotation generators: the angular momentum | dimensionless |
| $\mathbf K$ | boost generators | dimensionless |
| $\boldsymbol\theta$ | rotation vector: axis times angle | rad |
| $\boldsymbol\zeta$ | rapidity vector: boost direction times rapidity $\zeta=\operatorname{artanh}v$ | dimensionless |
| $\epsilon^{ijk}$ | Levi-Civita symbol in three dimensions | |

For four-vectors the generators are the matrices $(\mathcal J^{\mu\nu})^\alpha{}_\beta=i(\eta^{\mu\alpha}\delta^\nu_\beta-\eta^{\nu\alpha}\delta^\mu_\beta)$, and exponentiating gives the familiar forms; a boost along $x$ is

$$
\Lambda=\begin{pmatrix}\cosh\zeta&\sinh\zeta&0&0\\ \sinh\zeta&\cosh\zeta&0&0\\0&0&1&0\\0&0&0&1\end{pmatrix},\qquad v=\tanh\zeta,\quad\gamma_v=\cosh\zeta .
\tag{2.4}
$$

**Symbols**

- $v$: velocity of the boost (dimensionless, in units of $c$); $\gamma_v=(1-v^2)^{-1/2}$: Lorentz factor. Rapidities of collinear boosts add.

Three things in (2.3) matter later. The second relation says $\mathbf K$ is a vector. The third says two boosts in different directions do not commute and that the commutator is a rotation: carried around a curved orbit, a spin precesses although no torque acts. This is Thomas precession, the origin of the factor $\tfrac12$ in the spin–orbit coupling of Module 06 (script 01 finds the rotation angle $\tfrac12\zeta_1\zeta_2$ for small perpendicular boosts). In the Galilean algebra (Module 10, equation 2.7) boosts commute. Finally the minus sign makes the group non-compact: the matrix (2.4) is not unitary, and no finite-dimensional representation is. Unitary representations exist but are infinite-dimensional. Finite-dimensional ones act on the *components of fields*; unitary ones act on the *states of particles*. Sections 2.2 and 2.4 take these in turn.

### 2.2 Two copies of su(2): the catalogue of fields

Define $\mathbf N_\pm=\tfrac12(\mathbf J\pm i\mathbf K)$. From (2.3),

$$
[N_\pm^i,N_\pm^j]=i\epsilon^{ijk}N_\pm^k,\qquad[N_+^i,N_-^j]=0 .
\tag{2.5}
$$

**Symbols**

- $\mathbf N_\pm$: two sets of three generators (dimensionless). They are not Hermitian combinations in a unitary representation, since $i\mathbf K$ is anti-Hermitian there; the split is one of the complexified algebra.

The complexified Lorentz algebra is two commuting copies of the angular-momentum algebra, so every finite-dimensional irreducible representation is labelled by two "spins" $(n_+,n_-)$, each $0,\tfrac12,1,\dots$, has dimension $(2n_++1)(2n_-+1)$, and under rotations, $\mathbf J=\mathbf N_++\mathbf N_-$, contains the spins $\lvert n_+-n_-\rvert,\dots,n_++n_-$ by the usual addition rule.

| $(n_+,n_-)$ | Field | Components | Spin content |
|---|---|---|---|
| $(0,0)$ | scalar $\phi$ | 1 | 0 |
| $(\tfrac12,0)$ | left-handed Weyl spinor $\psi_L$ | 2 | $\tfrac12$ |
| $(0,\tfrac12)$ | right-handed Weyl spinor $\psi_R$ | 2 | $\tfrac12$ |
| $(\tfrac12,0)\oplus(0,\tfrac12)$ | Dirac spinor $\psi$ | 4 | $\tfrac12$ |
| $(\tfrac12,\tfrac12)$ | four-vector $A^\mu$ | 4 | 0 and 1 |
| $(1,0)\oplus(0,1)$ | antisymmetric tensor $F^{\mu\nu}$ | 6 | 1 |

Parity reverses $\mathbf K$ and not $\mathbf J$, so it exchanges $\mathbf N_+$ and $\mathbf N_-$. A parity-invariant theory of a spin-½ particle therefore needs both Weyl spinors: this is why the Dirac spinor has four components, and why a theory that uses only one of them (the weak interaction) violates parity.

### 2.3 The Poincaré algebra and its invariants

Adding translations $x^\mu\to x^\mu+a^\mu$, generated by the four-momentum $P^\mu=(H,\mathbf P)$, gives the Poincaré group. Its algebra is (2.2) together with

$$
[P^\mu,P^\nu]=0,\qquad[J^{\mu\nu},P^\rho]=i\bigl(\eta^{\nu\rho}P^\mu-\eta^{\mu\rho}P^\nu\bigr),
\tag{2.6}
$$

which in three-vector form reads $[J^i,P^j]=i\epsilon^{ijk}P^k$, $[J^i,H]=0$, $[K^i,P^j]=-i\delta^{ij}H$, $[K^i,H]=-iP^i$.

**Symbols**

- $P^\mu$: generators of spacetime translations; $H=P^0$ is the Hamiltonian and $\mathbf P$ the momentum (mass dimension 1).

Compare the Galilean relation $[K_i,P_j]\propto M\delta_{ij}$ of Module 10 (equation 2.7; that module's boost generator has the opposite sign). There the mass was a central charge, a number commuting with everything, and superpositions of different masses were forbidden. Here $H$ stands in its place, mass is not superselected, and a boost changes the energy.

Two combinations commute with all ten generators. The first is $P^2=P^\mu P_\mu=H^2-\mathbf P^2$. The second is built from the **Pauli–Lubanski vector**:

$$
W_\mu=\tfrac12\,\epsilon_{\mu\nu\rho\sigma}J^{\nu\rho}P^\sigma,\qquad W^0=\mathbf J\cdot\mathbf P,\qquad W^\mu\big\vert_{\rm rest}=(0,\,m\mathbf J),
\tag{2.7}
$$

so that on states of a particle of mass $m>0$

$$
P^2=m^2,\qquad W^2=W^\mu W_\mu=-m^2\,s(s+1).
\tag{2.8}
$$

**Symbols**

- $W^\mu$: Pauli–Lubanski vector (mass dimension 1). It satisfies $W^\mu P_\mu=0$ and commutes with $P^\mu$.
- $\epsilon_{\mu\nu\rho\sigma}$: totally antisymmetric symbol with $\epsilon_{0123}=+1$ (hence $\epsilon^{0123}=-1$).
- $m$: mass, the invariant length of $P^\mu$ (mass dimension 1). $s$: spin, the angular momentum in the rest frame (dimensionless).

$W^\mu$ is the part of the angular momentum that is not orbital: $\mathbf L=\mathbf x\times\mathbf P$ drops out of $\epsilon_{\mu\nu\rho\sigma}J^{\nu\rho}P^\sigma$ by antisymmetry. Mass and spin are the two invariant labels the symmetry provides.

### 2.4 Wigner's classification

Wigner (1939) turned this into a definition. A state of a single free particle must still be a state of that particle after any change of inertial frame, and nothing smaller should be closed under such changes. So the Hilbert space of one particle is an irreducible unitary representation of the Poincaré group, and classifying those classifies the possible particles.

The construction uses the **little group**. Choose a standard momentum $k^\mu$ with the given $k^2$, and let $L(p)$ be a fixed boost taking $k$ to $p$. Define $\lvert p,\sigma\rangle=U(L(p))\lvert k,\sigma\rangle$. Then for any $\Lambda$

$$
U(\Lambda)\lvert p,\sigma\rangle=\sum_{\sigma'}D_{\sigma'\sigma}\bigl(W(\Lambda,p)\bigr)\,\lvert\Lambda p,\sigma'\rangle,\qquad W(\Lambda,p)=L^{-1}(\Lambda p)\,\Lambda\,L(p).
\tag{2.9}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\lvert p,\sigma\rangle$ | one-particle state of four-momentum $p$ and internal label $\sigma$ | normalised as in [notation](../notation.md) |
| $W(\Lambda,p)$ | the *Wigner rotation*: a Lorentz transformation that leaves $k$ fixed | dimensionless |
| $D_{\sigma'\sigma}$ | a unitary representation of the little group, the group of all such $W$ | dimensionless |

The momentum label is carried along by $\Lambda$, and the internal label is mixed by a representation of the little group alone. The classes are:

| Orbit | Standard $k^\mu$ | Little group | Label | States |
|---|---|---|---|---|
| $p^2=m^2>0$, $p^0>0$ | $(m,0,0,0)$ | $SO(3)$ | spin $s=0,\tfrac12,1,\dots$ | $2s+1$ |
| $p^2=0$, $p^0>0$ | $(\omega,0,0,\omega)$ | $ISO(2)$ | helicity $h=0,\pm\tfrac12,\pm1,\dots$ | 1 |
| $p^\mu=0$ | $0$ | whole Lorentz group | vacuum | 1 |
| $p^2<0$ | | $SO(1,2)$ | tachyons; not realised | |

For a massive particle the little group is the rotation group of the rest frame, and $D$ is the spin-$s$ matrix of Module 05. For a massless particle there is no rest frame. The transformations that fix $k=(\omega,0,0,\omega)$ are generated by $J^3$, $J^1+K^2$ and $J^2-K^1$; the last two commute with each other and behave as translations of a plane, so the little group is the Euclidean group $ISO(2)$. In a unitary representation with finitely many internal states the two "translations" must act as zero (otherwise their eigenvalues form a continuum, the *continuous-spin* representations, which no known particle carries). What remains is $J^3$, the angular momentum along the direction of motion, called **helicity**. It is Lorentz invariant for a massless particle, and each value of $h$ is a separate one-state representation. Parity (or CPT, which is always a symmetry) maps $h\to-h$, so the photon has $h=\pm1$ and the graviton $h=\pm2$: two polarisations each, not $2s+1$. An elastic solid carries three polarisations of displacement wave; the electromagnetic field has no longitudinal one because a massless spin-1 representation has no $h=0$ state.

Two consequences shape the rest of the module. Mass and spin are not properties that a wave equation confers. The equations of sections 3–6 are devices for packaging these representations into fields that transform simply, as in section 2.2, so that local interactions can be written. And the spin of a moving massive particle is defined by reference to its rest frame, so a boost that is not along $\mathbf p$ rotates it by the Wigner angle (script 01).

## 3. The Klein–Gordon equation

### 3.1 The equation

The substitution $E\to i\partial_t$, $\mathbf p\to-i\nabla$, that is $p^\mu\to i\partial^\mu$, turns $E^2=\mathbf p^2+m^2$ into

$$
\bigl(\partial_\mu\partial^\mu+m^2\bigr)\phi=0,\qquad\text{i.e.}\qquad\partial_t^2\phi-\nabla^2\phi+m^2\phi=0 .
\tag{3.1}
$$

**Symbols**

- $\phi(x)$: a complex scalar function of $x^\mu$, the representation $(0,0)$ (mass dimension 1 when normalised through the density of section 3.2, $\int\rho\,d^3x=1$).
- $\partial_\mu=\partial/\partial x^\mu=(\partial_t,\nabla)$, $\partial^\mu=(\partial_t,-\nabla)$ (mass dimension 1).

Its plane waves are $e^{-ip\cdot x}=e^{-i(Et-\mathbf p\cdot\mathbf x)}$ with $E=\pm E_{\mathbf p}$, $E_{\mathbf p}=+\sqrt{\mathbf p^2+m^2}$. One could keep only the positive root and write $i\partial_t\psi=\sqrt{m^2-\nabla^2}\,\psi$. That operator is non-local, with a kernel of range $1/m$, it cannot be coupled to an electromagnetic field covariantly, and its solutions leak outside the light cone (script 04). Schrödinger wrote down (3.1) before his non-relativistic equation and dropped it because it gives the wrong fine structure for hydrogen (Problem 4).

### 3.2 The conserved current

Multiplying (3.1) by $\phi^*$ and subtracting the complex conjugate gives $\partial_\mu j^\mu=0$ with

$$
j^\mu=i\bigl(\phi^*\partial^\mu\phi-\phi\,\partial^\mu\phi^*\bigr),\qquad\rho=j^0=i\bigl(\phi^*\dot\phi-\phi\,\dot\phi^*\bigr),\qquad\mathbf j=-i\bigl(\phi^*\nabla\phi-\phi\nabla\phi^*\bigr).
\tag{3.2}
$$

**Symbols**

- $j^\mu=(\rho,\mathbf j)$: the conserved four-current, with density $\rho$ and flux $\mathbf j$ (mass dimension 3). For a plane wave $\phi=e^{-ip\cdot x}$, $j^\mu=2p^\mu$.

The spatial part is $2m$ times the Schrödinger current of Module 01. The density is not $\lvert\phi\rvert^2$.

### 3.3 Why it is not a one-particle wave equation

1. *The density is not positive.* For a plane wave $\rho=2E\lvert\phi\rvert^2$, negative for the negative root. Worse, with a potential energy $V$ introduced by $i\partial_t\to i\partial_t-V$, a stationary state has $\rho=2(E-V)\lvert\phi\rvert^2$, which is negative wherever $V>E$ even for a positive-energy state. $\rho$ cannot be a probability density.
2. *Negative energies cannot be discarded.* Positive-energy waves alone are not complete: a wavefunction localised in a finite region needs both signs (section 9.6). And any potential that varies in space or time has matrix elements between the two sets.
3. *The equation is second order in time.* The state at time $t$ is the pair $(\phi,\dot\phi)$, twice the data of a Schrödinger wavefunction. The doubling is real: it will turn out to describe a particle and its antiparticle.

Pauli and Weisskopf (1934) gave the resolution. Multiplied by a charge, $j^\mu$ is the electric current of a field whose quanta come with both signs of charge, and $\rho$ is the net charge density, which has no reason to be positive. Read this way (3.1) is the correct equation for charged pions and for the Higgs field, but as a field equation, not as a Schrödinger equation.

In the non-relativistic limit write $\phi=e^{-imt}\varphi$ with $\lvert\dot\varphi\rvert\ll m\lvert\varphi\rvert$. Then (3.1) becomes $i\dot\varphi=-\nabla^2\varphi/2m$ and $\rho\to2m\lvert\varphi\rvert^2$: the Schrödinger equation is the envelope equation of the Klein–Gordon equation about the carrier $e^{-imt}$, the same step by which the paraxial equation follows from the Helmholtz equation (Module 01).

## 4. The Dirac equation

### 4.1 Derivation

Dirac (1928) wanted an equation of first order in time, so that the state is $\psi$ alone and $\psi^\dagger\psi$ can be a density. Lorentz symmetry then requires first order in space too:

$$
i\,\partial_t\psi=H\psi,\qquad H=\boldsymbol\alpha\cdot\mathbf p+\beta m,\qquad\mathbf p=-i\nabla .
\tag{4.1}
$$

For every component of $\psi$ to satisfy $E^2=\mathbf p^2+m^2$ we need $H^2=\mathbf p^2+m^2$. Expanding $H^2$ and comparing,

$$
\{\alpha^i,\alpha^j\}=2\delta^{ij},\qquad\{\alpha^i,\beta\}=0,\qquad\beta^2=1 .
\tag{4.2}
$$

**Symbols**

- $\boldsymbol\alpha=(\alpha^1,\alpha^2,\alpha^3)$ and $\beta$: constant Hermitian matrices (dimensionless), to be found. Hermitian because $H$ must be.
- $\psi(x)$: a column of $N$ complex functions, $N$ to be found (mass dimension $3/2$).

Numbers cannot satisfy (4.2). For matrices: each squares to one, so its eigenvalues are $\pm1$; and $\operatorname{Tr}\alpha^i=\operatorname{Tr}(\beta^2\alpha^i)=-\operatorname{Tr}(\beta\alpha^i\beta)=-\operatorname{Tr}\alpha^i$, so each is traceless. Equal numbers of $+1$ and $-1$ means $N$ is even. For $N=2$ there are only three mutually anticommuting matrices, the Pauli matrices, which is enough when $m=0$ (section 6.4) or in fewer space dimensions (section 9) but not for a massive particle in three. The smallest solution has $N=4$:

$$
\beta=\begin{pmatrix}\mathbb 1&0\\0&-\mathbb 1\end{pmatrix},\qquad\alpha^i=\begin{pmatrix}0&\sigma^i\\\sigma^i&0\end{pmatrix}\qquad\text{(Dirac basis)} .
\tag{4.3}
$$

The wavefunction has four components. They are not the components of a four-vector; $\psi$ is a new kind of object, a *spinor*, whose transformation law is found in section 5.

Two properties follow at once. Since $H^2=E_{\mathbf p}^2$ and $\operatorname{Tr}H=0$, a plane wave of momentum $\mathbf p$ has energies $+E_{\mathbf p}$ twice and $-E_{\mathbf p}$ twice: the negative energies are still there, and each sign is doubly degenerate. And orbital angular momentum is not conserved: $[H,\mathbf L]=-i\,\boldsymbol\alpha\times\mathbf p$. But with $\boldsymbol\Sigma=\operatorname{diag}(\boldsymbol\sigma,\boldsymbol\sigma)$, $[H,\boldsymbol\Sigma]=2i\,\boldsymbol\alpha\times\mathbf p$, so

$$
\mathbf J=\mathbf L+\mathbf S,\qquad\mathbf S=\tfrac12\boldsymbol\Sigma,\qquad[H,\mathbf J]=0 .
\tag{4.4}
$$

**Symbols**

- $\mathbf L=\mathbf x\times\mathbf p$: orbital angular momentum. $\boldsymbol\Sigma$: the $4\times4$ spin matrices. $\mathbf S$, $\mathbf J$: spin and total angular momentum (all dimensionless, in units of $\hbar$).

The equation describes a particle of spin ½, and the double degeneracy is the spin. Nothing about spin was put in.

### 4.2 Covariant form and the current

Multiply (4.1) by $\beta$ and define $\gamma^0=\beta$, $\gamma^i=\beta\alpha^i$:

$$
\bigl(i\gamma^\mu\partial_\mu-m\bigr)\psi=0,\qquad\{\gamma^\mu,\gamma^\nu\}=2\eta^{\mu\nu} .
\tag{4.5}
$$

**Symbols**

- $\gamma^\mu$: four $4\times4$ matrices (dimensionless) obeying the *Clifford algebra* on the right. $\gamma^0$ is Hermitian and the $\gamma^i$ anti-Hermitian, summarised by $(\gamma^\mu)^\dagger=\gamma^0\gamma^\mu\gamma^0$. The slash notation is $\not{a}=\gamma^\mu a_\mu$.

Acting on (4.5) with $(i\gamma^\nu\partial_\nu+m)$ gives $-(\partial^2+m^2)\psi=0$, the Klein–Gordon equation for each component. Define the **Dirac adjoint** $\bar\psi=\psi^\dagger\gamma^0$. The adjoint of (4.5) is $-i\partial_\mu\bar\psi\gamma^\mu=m\bar\psi$, and combining the two,

$$
j^\mu=\bar\psi\gamma^\mu\psi,\qquad\partial_\mu j^\mu=0,\qquad j^0=\psi^\dagger\psi\ge0,\qquad\mathbf j=\psi^\dagger\boldsymbol\alpha\,\psi .
\tag{4.6}
$$

**Symbols**

- $\bar\psi=\psi^\dagger\gamma^0$: Dirac adjoint, a row. $j^\mu=(j^0,\mathbf j)$: probability density and probability current (mass dimension 3).

The density is positive, which was Dirac's aim. The current identifies $\boldsymbol\alpha$ as the velocity operator, and indeed $\dot{\mathbf x}=i[H,\mathbf x]=\boldsymbol\alpha$. Its components have eigenvalues $\pm1$ and do not commute with each other or with $H$. Section 9.4 explains what this means.

### 4.3 Gamma-matrix algebra

Everything about the $\gamma^\mu$ that enters physics follows from the Clifford algebra. Define

$$
\gamma^5=i\gamma^0\gamma^1\gamma^2\gamma^3,\qquad(\gamma^5)^2=1,\qquad(\gamma^5)^\dagger=\gamma^5,\qquad\{\gamma^5,\gamma^\mu\}=0,\qquad\sigma^{\mu\nu}=\tfrac{i}{2}[\gamma^\mu,\gamma^\nu].
\tag{4.7}
$$

**Symbols**

- $\gamma^5$: the chirality matrix. $\sigma^{\mu\nu}$: six antisymmetric combinations, twice the Lorentz generators of section 5 (all dimensionless).

The sixteen matrices $\mathbb 1$, $\gamma^\mu$, $\sigma^{\mu\nu}$ ($\mu<\nu$), $\gamma^\mu\gamma^5$, $\gamma^5$ are linearly independent and span all $4\times4$ matrices. A theorem of Pauli states that any two sets of $4\times4$ matrices obeying (4.5) are related by a similarity transformation, so the choice of matrices is a choice of basis with no physical content. Three bases are in use:

| Basis | Diagonal | $\gamma^0$ | $\gamma^i$ | $\gamma^5$ | Use |
|---|---|---|---|---|---|
| Dirac | $\gamma^0$ | $\begin{pmatrix}1&0\\0&-1\end{pmatrix}$ | $\begin{pmatrix}0&\sigma^i\\-\sigma^i&0\end{pmatrix}$ | $\begin{pmatrix}0&1\\1&0\end{pmatrix}$ | slow particles, atoms |
| Weyl (chiral) | $\gamma^5$ | $\begin{pmatrix}0&1\\1&0\end{pmatrix}$ | $\begin{pmatrix}0&\sigma^i\\-\sigma^i&0\end{pmatrix}$ | $\begin{pmatrix}-1&0\\0&1\end{pmatrix}$ | Lorentz transformations, fast particles |
| Majorana | none | all four $\gamma^\mu$ purely imaginary | | | makes (4.5) a real equation |

In the Weyl basis $\gamma^\mu=\begin{pmatrix}0&\sigma^\mu\\\bar\sigma^\mu&0\end{pmatrix}$ with $\sigma^\mu=(\mathbb 1,\boldsymbol\sigma)$ and $\bar\sigma^\mu=(\mathbb 1,-\boldsymbol\sigma)$.

Traces and contractions, used constantly from Module 20 on:

$$
\begin{aligned}
&\operatorname{Tr}(\text{odd number of }\gamma\text{'s})=0,\qquad\operatorname{Tr}(\gamma^\mu\gamma^\nu)=4\eta^{\mu\nu},\\
&\operatorname{Tr}(\gamma^\mu\gamma^\nu\gamma^\rho\gamma^\sigma)=4\bigl(\eta^{\mu\nu}\eta^{\rho\sigma}-\eta^{\mu\rho}\eta^{\nu\sigma}+\eta^{\mu\sigma}\eta^{\nu\rho}\bigr),\\
&\operatorname{Tr}\gamma^5=\operatorname{Tr}(\gamma^5\gamma^\mu\gamma^\nu)=0,\qquad\operatorname{Tr}(\gamma^5\gamma^\mu\gamma^\nu\gamma^\rho\gamma^\sigma)=4i\,\epsilon^{\mu\nu\rho\sigma}\quad(\epsilon^{0123}=-1),
\end{aligned}
\tag{4.8}
$$

$$
\gamma^\mu\gamma_\mu=4,\qquad\gamma^\mu\gamma^\nu\gamma_\mu=-2\gamma^\nu,\qquad\gamma^\mu\gamma^\nu\gamma^\rho\gamma_\mu=4\eta^{\nu\rho}.
\tag{4.9}
$$

Each is a few lines from the Clifford algebra and cyclicity of the trace. For example $\operatorname{Tr}(\gamma^\mu\gamma^\nu)=\tfrac12\operatorname{Tr}\{\gamma^\mu,\gamma^\nu\}=4\eta^{\mu\nu}$, and an odd product has zero trace because inserting $(\gamma^5)^2=1$ and anticommuting one $\gamma^5$ around the trace returns minus the same trace. Script 01 checks all of them in all three bases.

## 5. Lorentz covariance and spinors

### 5.1 How a spinor transforms

The Dirac equation should hold in every frame with the same matrices $\gamma^\mu$. Suppose that under $x\to\Lambda x$ the wavefunction goes to

$$
\psi'(x)=\Lambda_{1/2}\,\psi(\Lambda^{-1}x)
\tag{5.1}
$$

for some $4\times4$ matrix $\Lambda_{1/2}$ acting on the spinor index. Substituting into (4.5) and using $\partial_\mu=(\Lambda^{-1})^\nu{}_\mu\,\partial/\partial y^\nu$ with $y=\Lambda^{-1}x$, the transformed function solves the same equation provided

$$
\Lambda_{1/2}^{-1}\,\gamma^\mu\,\Lambda_{1/2}=\Lambda^\mu{}_\nu\,\gamma^\nu .
\tag{5.2}
$$

The $\gamma^\mu$ are fixed numerical matrices, the same in all frames; (5.2) says that rotating the spinor index compensates for rotating the vector index. To solve it, write $\Lambda_{1/2}=\exp(-\tfrac i2\omega_{\mu\nu}S^{\mu\nu})$. To first order in $\omega$, (5.2) requires $[\gamma^\mu,S^{\rho\sigma}]=(\mathcal J^{\rho\sigma})^\mu{}_\nu\gamma^\nu=i(\eta^{\rho\mu}\gamma^\sigma-\eta^{\sigma\mu}\gamma^\rho)$, and the solution is

$$
S^{\mu\nu}=\tfrac{i}{4}[\gamma^\mu,\gamma^\nu]=\tfrac12\sigma^{\mu\nu} .
\tag{5.3}
$$

**Symbols**

- $\Lambda_{1/2}$: the $4\times4$ matrix representing $\Lambda$ on spinors (dimensionless). $S^{\mu\nu}$: its generators.

Check: for $\rho\ne\sigma$, $S^{\rho\sigma}=\tfrac i2\gamma^\rho\gamma^\sigma$, and $[\gamma^\mu,\gamma^\rho\gamma^\sigma]=\{\gamma^\mu,\gamma^\rho\}\gamma^\sigma-\gamma^\rho\{\gamma^\mu,\gamma^\sigma\}=2\eta^{\mu\rho}\gamma^\sigma-2\eta^{\mu\sigma}\gamma^\rho$. The $S^{\mu\nu}$ satisfy the Lorentz algebra (2.2), so they generate a representation of the group, and (5.2) then holds for finite transformations.

### 5.2 The spinor representation in the Weyl basis

In the Weyl basis the generators are block diagonal: $S^{ij}=\tfrac12\epsilon^{ijk}\Sigma^k$ and $S^{0i}=-\tfrac i2\operatorname{diag}(\sigma^i,-\sigma^i)$. Writing $\psi=(\psi_L,\psi_R)$ in two-component blocks,

$$
\psi_L\to\exp\bigl(-\tfrac i2\boldsymbol\theta\cdot\boldsymbol\sigma-\tfrac12\boldsymbol\zeta\cdot\boldsymbol\sigma\bigr)\psi_L,\qquad
\psi_R\to\exp\bigl(-\tfrac i2\boldsymbol\theta\cdot\boldsymbol\sigma+\tfrac12\boldsymbol\zeta\cdot\boldsymbol\sigma\bigr)\psi_R .
\tag{5.4}
$$

**Symbols**

- $\psi_L$, $\psi_R$: the left- and right-handed Weyl spinors, two components each. They are the representations $(\tfrac12,0)$ and $(0,\tfrac12)$ of section 2.2: on $\psi_L$, $\mathbf J=\boldsymbol\sigma/2$ and $\mathbf K=-i\boldsymbol\sigma/2$, so $\mathbf N_+=\boldsymbol\sigma/2$ and $\mathbf N_-=0$.

Three features of (5.4):

- *Both halves rotate as spin ½.* A rotation by $2\pi$ multiplies $\psi$ by $-1$. The spinor representation is a representation of the double cover $SL(2,\mathbb C)$ of the Lorentz group, as spin-½ states carry a representation of $SU(2)$ and not of $SO(3)$ (Module 05).
- *They boost oppositely.* A boost stretches $\psi_R$ along $\boldsymbol\zeta\cdot\boldsymbol\sigma$ and squeezes $\psi_L$, by real exponentials. So $\Lambda_{1/2}$ is not unitary and $\psi^\dagger\psi$ is not invariant; it is a density, the time component of $j^\mu$, and it Lorentz-contracts. What holds instead, from $(S^{\mu\nu})^\dagger=\gamma^0S^{\mu\nu}\gamma^0$, is

$$
\Lambda_{1/2}^\dagger\,\gamma^0=\gamma^0\,\Lambda_{1/2}^{-1}\quad\Longrightarrow\quad\bar\psi\to\bar\psi\,\Lambda_{1/2}^{-1},
\tag{5.5}
$$

  which is why $\bar\psi$ and not $\psi^\dagger$ appears in every covariant expression.
- *The mass couples them.* In this basis (4.5) becomes

$$
i\,\bar\sigma^\mu\partial_\mu\psi_L=m\,\psi_R,\qquad i\,\sigma^\mu\partial_\mu\psi_R=m\,\psi_L ,
\tag{5.6}
$$

  that is $i(\partial_t-\boldsymbol\sigma\cdot\nabla)\psi_L=m\psi_R$ and $i(\partial_t+\boldsymbol\sigma\cdot\nabla)\psi_R=m\psi_L$: the coupled-mode equations of the Bridge section.

### 5.3 Bilinear covariants

From (5.2) and (5.5), sandwiching the sixteen matrices of section 4.3 between $\bar\psi$ and $\psi$ gives quantities with definite transformation laws:

| Bilinear | Transforms as | Components | In Weyl components |
|---|---|---|---|
| $\bar\psi\psi$ | scalar | 1 | $\psi_L^\dagger\psi_R+\psi_R^\dagger\psi_L$ |
| $\bar\psi\gamma^\mu\psi$ | vector | 4 | $\psi_L^\dagger\bar\sigma^\mu\psi_L+\psi_R^\dagger\sigma^\mu\psi_R$ |
| $\bar\psi\sigma^{\mu\nu}\psi$ | antisymmetric tensor | 6 | mixes $L$ and $R$ |
| $\bar\psi\gamma^\mu\gamma^5\psi$ | axial vector | 4 | $-\psi_L^\dagger\bar\sigma^\mu\psi_L+\psi_R^\dagger\sigma^\mu\psi_R$ |
| $\bar\psi\,i\gamma^5\psi$ | pseudoscalar | 1 | $i(\psi_L^\dagger\psi_R-\psi_R^\dagger\psi_L)$ |

"Axial" and "pseudo" refer to an extra sign under parity (section 10). Every Lorentz-invariant interaction of a spin-½ particle is built from these: electromagnetism couples to the vector, the weak interaction to vector minus axial vector, a mass term is the scalar.

## 6. Plane-wave solutions

### 6.1 The spinors $u$ and $v$

Look for solutions $\psi=u(p)\,e^{-ip\cdot x}$ and $\psi=v(p)\,e^{+ip\cdot x}$, in both cases with $p^0=E_{\mathbf p}>0$:

$$
(\not{p}-m)\,u(p)=0,\qquad(\not{p}+m)\,v(p)=0 .
\tag{6.1}
$$

The $v$ solutions have energy $-E_{\mathbf p}$ and momentum $-\mathbf p$. Labelling them by $+p$ anticipates section 9.5, where they describe an antiparticle of momentum $p$. In the Weyl basis the first equation is $(p\cdot\sigma)u_R=m\,u_L$, $(p\cdot\bar\sigma)u_L=m\,u_R$, and since $(p\cdot\sigma)(p\cdot\bar\sigma)=p^2=m^2$ the solutions are

$$
u(p,s)=\begin{pmatrix}\sqrt{p\cdot\sigma}\;\xi_s\\[2pt]\sqrt{p\cdot\bar\sigma}\;\xi_s\end{pmatrix},\qquad
v(p,s)=\begin{pmatrix}\sqrt{p\cdot\sigma}\;\eta_s\\[2pt]-\sqrt{p\cdot\bar\sigma}\;\eta_s\end{pmatrix}.
\tag{6.2}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $p\cdot\sigma=E-\mathbf p\cdot\boldsymbol\sigma$, $p\cdot\bar\sigma=E+\mathbf p\cdot\boldsymbol\sigma$ | Hermitian $2\times2$ matrices with eigenvalues $E\mp\lvert\mathbf p\rvert$; the square root is the positive one | mass dimension 1 |
| $\xi_s$, $\eta_s$ ($s=1,2$) | orthonormal two-component spinors fixing the spin state in the rest frame | dimensionless |
| $u$, $v$ | positive- and negative-frequency plane-wave spinors | mass dimension $1/2$ |

At rest $u=\sqrt m\,(\xi,\xi)$, and (6.2) is this spinor boosted by (5.4). In the Dirac basis the same solution reads

$$
u(p,s)=\sqrt{E+m}\begin{pmatrix}\xi_s\\[2pt]\dfrac{\boldsymbol\sigma\cdot\mathbf p}{E+m}\,\xi_s\end{pmatrix},\qquad
v(p,s)=-\sqrt{E+m}\begin{pmatrix}\dfrac{\boldsymbol\sigma\cdot\mathbf p}{E+m}\,\eta_s\\[2pt]\eta_s\end{pmatrix}.
\tag{6.3}
$$

For a slow particle the lower two components of $u$ are smaller than the upper two by $\lvert\mathbf p\rvert/(E+m)\approx v/2$: the *large* and *small* components.

### 6.2 Normalisation and spin sums

Direct multiplication gives, with $\xi_r^\dagger\xi_s=\eta_r^\dagger\eta_s=\delta_{rs}$,

$$
\bar u_ru_s=2m\,\delta_{rs},\qquad\bar v_rv_s=-2m\,\delta_{rs},\qquad u_r^\dagger u_s=v_r^\dagger v_s=2E\,\delta_{rs},\qquad\bar u_rv_s=0,\qquad\bar u\gamma^\mu u=2p^\mu .
$$

The invariant is $\bar uu$; the density $u^\dagger u=2E$ is the relativistic normalisation of [notation](../notation.md). Summing over the two spin states with $\sum_s\xi_s\xi_s^\dagger=\mathbb 1$:

$$
\sum_{s}u(p,s)\,\bar u(p,s)=\not{p}+m,\qquad\sum_{s}v(p,s)\,\bar v(p,s)=\not{p}-m .
\tag{6.4}
$$

In the Weyl basis the first is $\begin{pmatrix}\sqrt{p\cdot\sigma}\\\sqrt{p\cdot\bar\sigma}\end{pmatrix}\begin{pmatrix}\sqrt{p\cdot\bar\sigma}&\sqrt{p\cdot\sigma}\end{pmatrix}=\begin{pmatrix}m&p\cdot\sigma\\p\cdot\bar\sigma&m\end{pmatrix}$, which is $\not{p}+m$. These *spin sums* are how unpolarised cross-sections are computed (Module 20), and $(\not{p}+m)/2m$ is the projector onto positive-energy solutions, which will reappear as the numerator of the electron propagator.

### 6.3 Helicity and chirality

Two different "handedness" labels exist, and confusing them is the commonest error in the subject.

**Helicity** is the spin component along the momentum, $h=\tfrac12\boldsymbol\Sigma\cdot\hat{\mathbf p}$, with eigenvalues $\pm\tfrac12$. It commutes with the free Hamiltonian, so it is conserved. It is not Lorentz invariant for a massive particle: an observer who overtakes the particle sees $\hat{\mathbf p}$ reversed and the spin unchanged.

**Chirality** is the eigenvalue of $\gamma^5$: $-1$ for $\psi_L$, $+1$ for $\psi_R$, with projectors $P_{L,R}=\tfrac12(1\mp\gamma^5)$. It is Lorentz invariant, because it labels the two irreducible pieces of (5.4). It is not conserved: $[H,\gamma^5]=2m\gamma^0\gamma^5$, and by (5.6) the mass converts $L$ into $R$ at a rate $m$. In covariant form the axial current of section 5.3 obeys $\partial_\mu(\bar\psi\gamma^\mu\gamma^5\psi)=2im\,\bar\psi\gamma^5\psi$, which vanishes only for $m=0$.

For $m=0$ the two coincide. Equations (5.6) decouple, $E\psi_R=\boldsymbol\sigma\cdot\mathbf p\,\psi_R$, and a positive-energy right-handed spinor has $h=+\tfrac12$, a left-handed one $h=-\tfrac12$. For $m\ne0$ take $\mathbf p$ along $z$ and $\xi_\pm$ the eigenvectors of $\sigma^3$. Then (6.2) gives

$$
u_{h=+\frac12}=\begin{pmatrix}\sqrt{E-p}\;\xi_+\\\sqrt{E+p}\;\xi_+\end{pmatrix},\qquad
u_{h=-\frac12}=\begin{pmatrix}\sqrt{E+p}\;\xi_-\\\sqrt{E-p}\;\xi_-\end{pmatrix},
\tag{6.5}
$$

so a positive-helicity electron is a superposition of both chiralities with weights

$$
w_L=\frac{E-p}{2E},\qquad w_R=\frac{E+p}{2E},\qquad w_L\approx\frac{m^2}{4E^2}\quad(E\gg m).
\tag{6.6}
$$

**Symbols**

- $p=\lvert\mathbf p\rvert$ in (6.5) and (6.6) (mass dimension 1). $w_{L,R}=u^\dagger P_{L,R}u/u^\dagger u$: the fraction of the density carried by each chirality (dimensionless).

At rest the weights are equal. At high energy a state of definite helicity is almost a state of definite chirality, with an admixture of the other of amplitude $m/2E$. The weak interaction couples only to $\psi_L$, so this small admixture controls real decay rates (Worked example 3). For the $v$ spinors the association is reversed: the antiparticle described by the left-handed field has positive helicity.

### 6.4 Weyl and Majorana fermions

A Dirac fermion uses both $\psi_L$ and $\psi_R$, four complex components, and describes a particle distinct from its antiparticle, each with two spin states. Two more economical possibilities exist.

**Weyl fermion.** If $m=0$, keep $\psi_L$ alone: $i\bar\sigma^\mu\partial_\mu\psi_L=0$. Two components, helicity $-\tfrac12$ for the particle and $+\tfrac12$ for the antiparticle, and no parity partner. Pauli dismissed the equation in 1933 for violating parity; after 1957 it became the description of the neutrino, until neutrino oscillations showed that neutrinos have mass. In the Standard Model all fermions enter as Weyl fields, with $\psi_L$ and $\psi_R$ carrying different charges ([Module 24](../24-standard-model/README.md)). No massless elementary Weyl fermion is known, but quasiparticles obeying the Weyl equation were found in the semimetal TaAs in 2015 ([Module 26](../26-topological-phases/README.md)).

**Majorana fermion.** A mass term needs a right-handed partner for $\psi_L$. Because $\sigma^2\boldsymbol\sigma^*\sigma^2=-\boldsymbol\sigma$, the combination $i\sigma^2\psi_L^*$ transforms under (5.4) as a right-handed spinor. Majorana (1937) used it in place of an independent $\psi_R$:

$$
i\,\bar\sigma^\mu\partial_\mu\psi_L=m\,i\sigma^2\psi_L^* .
\tag{6.7}
$$

This is a massive, Lorentz-covariant equation for two complex components (each satisfies the Klein–Gordon equation; Problem 6). The four-component spinor $\psi_M=(\psi_L,\,i\sigma^2\psi_L^*)$ equals its own charge conjugate (section 10): a Majorana fermion is its own antiparticle. Equation (6.7) is not invariant under $\psi_L\to e^{i\theta}\psi_L$, so a Majorana fermion cannot carry electric charge or any other conserved charge of that kind. Among known particles only neutrinos could be Majorana. If they are, lepton number is violated and some nuclei can decay by emitting two electrons and no neutrinos. No such decay has been seen: the most sensitive search to date, the complete KamLAND-Zen data set, gives a half-life $T_{1/2}^{0\nu}({}^{136}\text{Xe})>3.8\times10^{26}$ yr at 90% confidence (published 2025). Whether neutrinos are Dirac or Majorana particles is open as of 2026. (The "Majorana zero modes" of condensed matter are a related but different object, treated in Module 26.)

## 7. The non-relativistic limit

### 7.1 The Pauli equation and $g=2$

A particle of charge $q$ is coupled to the potentials $A^\mu=(\Phi,\mathbf A)$ by $\partial_\mu\to D_\mu=\partial_\mu+iqA_\mu$ ([notation](../notation.md); the same minimal coupling as Module 06, section 9). Then (4.5) becomes $(i\gamma^\mu D_\mu-m)\psi=0$, or

$$
i\,\partial_t\psi=\bigl[\boldsymbol\alpha\cdot\boldsymbol\pi+\beta m+q\Phi\bigr]\psi,\qquad\boldsymbol\pi=\mathbf p-q\mathbf A .
\tag{7.1}
$$

**Symbols**

- $q$: charge of the particle, $-e$ for the electron (dimensionless). $\Phi$, $\mathbf A$: scalar and vector potentials (mass dimension 1). $\boldsymbol\pi$: kinetic momentum (mass dimension 1).

In the Dirac basis write $\psi=e^{-imt}(\varphi,\chi)$ with two-component $\varphi$, $\chi$. Then $i\dot\varphi=\boldsymbol\sigma\cdot\boldsymbol\pi\,\chi+q\Phi\varphi$ and $i\dot\chi=\boldsymbol\sigma\cdot\boldsymbol\pi\,\varphi+q\Phi\chi-2m\chi$. When kinetic and potential energies are small compared with $m$, the second equation gives $\chi\approx(\boldsymbol\sigma\cdot\boldsymbol\pi/2m)\varphi$, and the first becomes $i\dot\varphi=[(\boldsymbol\sigma\cdot\boldsymbol\pi)^2/2m+q\Phi]\varphi$. Now $(\boldsymbol\sigma\cdot\boldsymbol\pi)^2=\boldsymbol\pi^2+i\boldsymbol\sigma\cdot(\boldsymbol\pi\times\boldsymbol\pi)$, and the components of $\boldsymbol\pi$ do not commute: $[\pi^j,\pi^k]=iq(\partial_jA^k-\partial_kA^j)$, so $\boldsymbol\pi\times\boldsymbol\pi=iq\mathbf B$. The result is the **Pauli equation**

$$
i\,\partial_t\varphi=\Bigl[\frac{(\mathbf p-q\mathbf A)^2}{2m}-\frac{q}{2m}\,\boldsymbol\sigma\cdot\mathbf B+q\Phi\Bigr]\varphi .
\tag{7.2}
$$

The middle term is $-\boldsymbol\mu\cdot\mathbf B$ with

$$
\boldsymbol\mu=g\,\frac{q}{2m}\,\mathbf S,\qquad g=2 .
\tag{7.3}
$$

**Symbols**

- $\boldsymbol\mu$: magnetic moment (mass dimension $-1$). For the electron $\boldsymbol\mu=-g\mu_B\mathbf S$ with $\mu_B=e/2m_e$ the Bohr magneton ($5.788\times10^{-5}$ eV/T). $g$: the g-factor (dimensionless).

An orbiting charge has $g=1$. The value 2 for spin had to be inserted by hand in Module 06; here it is a consequence of minimal coupling and the spinor structure. The measured value, $g/2=1.001\,159\,652\,180\,59(13)$ (Fan et al. 2023), differs from 1 by the radiative corrections of [Module 21](../21-qed/README.md). The proton ($g=5.586$) and neutron ($g=-3.826$) are far from 2 because they are composite. A term $\propto\bar\psi\sigma^{\mu\nu}F_{\mu\nu}\psi$ could be added to the Dirac equation to give any $g$; the statement is that the *minimally* coupled equation gives 2.

The same result in covariant form is the **Gordon identity**. Using $\gamma^\mu\gamma^\nu=\eta^{\mu\nu}-i\sigma^{\mu\nu}$ and (6.1),

$$
\bar u(p')\gamma^\mu u(p)=\bar u(p')\Bigl[\frac{(p+p')^\mu}{2m}+\frac{i\sigma^{\mu\nu}k_\nu}{2m}\Bigr]u(p),\qquad k=p'-p .
\tag{7.4}
$$

**Symbols**

- $p$, $p'$: four-momenta of the incoming and outgoing particle. $k$: momentum transfer (mass dimension 1).

The current of a Dirac particle is the convection current of a spinless one plus a magnetisation current with the coefficient that corresponds to $g=2$.

### 7.2 The Foldy–Wouthuysen transformation

At the next order, eliminating $\chi$ runs into trouble: $\varphi$ alone is not normalised, since $\int(\lvert\varphi\rvert^2+\lvert\chi\rvert^2)=1$, and the effective Hamiltonian for it comes out non-Hermitian. Foldy and Wouthuysen (1950) instead looked for a unitary change of representation after which the upper and lower components are decoupled to the desired order in $1/m$.

Call an operator *even* if it commutes with $\beta$ (block diagonal) and *odd* if it anticommutes (block off-diagonal). The Hamiltonian (7.1) is $H=\beta m+\mathcal G+\mathcal O$ with $\mathcal G=q\Phi$ even and $\mathcal O=\boldsymbol\alpha\cdot\boldsymbol\pi$ odd. (The literature writes $\mathcal E$ for the even part; here that letter is the electric field.) Under $\psi'=e^{iS}\psi$ with $S$ Hermitian and possibly time dependent, $i\partial_t\psi'=H'\psi'$ with

$$
H'=e^{iS}\bigl(H-i\partial_t\bigr)e^{-iS}=H+i[S,H]-\tfrac12[S,[S,H]]-\dots-\dot S-\tfrac i2[S,\dot S]-\dots
\tag{7.5}
$$

Choose $S=-i\beta\mathcal O/2m$. Then $i[S,\beta m]=-\mathcal O$, cancelling the odd term at leading order, while $i[S,\mathcal O]=\beta\mathcal O^2/m$ and $-\tfrac12[S,[S,\beta m]]=-\beta\mathcal O^2/2m$ add to $\beta\mathcal O^2/2m$, the kinetic energy. The double commutator with $\mathcal G$ gives $-\tfrac12[S,[S,\mathcal G]]=-[\mathcal O,[\mathcal O,\mathcal G]]/8m^2$ (use $\beta\mathcal O=-\mathcal O\beta$ and the fact that $[\mathcal O,\mathcal G]$ is odd), and $-\tfrac i2[S,\dot S]$ gives the same structure with $i\dot{\mathcal O}$. Odd terms survive at order $1/m$; two further transformations of the same form push them to order $1/m^3$ without changing the even terms at the order kept. The bookkeeping is in Bjorken and Drell, section 4.3. The result is

$$
H_{\rm FW}=\beta\Bigl(m+\frac{\mathcal O^2}{2m}-\frac{\mathcal O^4}{8m^3}\Bigr)+\mathcal G-\frac{1}{8m^2}\bigl[\mathcal O,\,[\mathcal O,\mathcal G]+i\dot{\mathcal O}\bigr]+O\bigl(m^{-3}\bigr)\ \text{in field-dependent terms}.
\tag{7.6}
$$

**Symbols**

- $\mathcal O$, $\mathcal G$: the odd and even parts of $H-\beta m$ (mass dimension 1). $S$: Hermitian generator of the transformation (dimensionless). $H_{\rm FW}$: the transformed Hamiltonian, even to the order shown.

Now evaluate. $\mathcal O^2=(\boldsymbol\alpha\cdot\boldsymbol\pi)^2=\boldsymbol\pi^2-q\boldsymbol\Sigma\cdot\mathbf B$ as in section 7.1. Next $[\mathcal O,\mathcal G]+i\dot{\mathcal O}=-iq\boldsymbol\alpha\cdot(\nabla\Phi+\partial_t\mathbf A)=iq\,\boldsymbol\alpha\cdot\boldsymbol{\mathcal E}$, and with $\alpha^i\alpha^j=\delta^{ij}+i\epsilon^{ijk}\Sigma^k$,

$$
\bigl[\boldsymbol\alpha\cdot\mathbf p,\;iq\,\boldsymbol\alpha\cdot\boldsymbol{\mathcal E}\bigr]=q\,\nabla\cdot\boldsymbol{\mathcal E}+iq\,\boldsymbol\Sigma\cdot(\nabla\times\boldsymbol{\mathcal E})+2q\,\boldsymbol\Sigma\cdot(\boldsymbol{\mathcal E}\times\mathbf p).
$$

So

$$
H_{\rm FW}=\beta\Bigl(m+\frac{\boldsymbol\pi^2}{2m}-\frac{\mathbf p^4}{8m^3}\Bigr)+q\Phi-\frac{q}{2m}\beta\,\boldsymbol\Sigma\cdot\mathbf B-\frac{q}{4m^2}\boldsymbol\Sigma\cdot(\boldsymbol{\mathcal E}\times\mathbf p)-\frac{iq}{8m^2}\boldsymbol\Sigma\cdot(\nabla\times\boldsymbol{\mathcal E})-\frac{q}{8m^2}\nabla\cdot\boldsymbol{\mathcal E} .
\tag{7.7}
$$

It is block diagonal: the upper block ($\beta=+1$) is a two-component Hamiltonian for the electron. For a static central potential energy $V(r)=q\Phi$ we have $q\boldsymbol{\mathcal E}=-(dV/dr)\hat{\mathbf r}$ and $\nabla\times\boldsymbol{\mathcal E}=0$, and with $\mathbf S=\boldsymbol\sigma/2$, $\mathbf L=\mathbf r\times\mathbf p$:

$$
H=m+\frac{\mathbf p^2}{2m}+V-\frac{\mathbf p^4}{8m^3}+\frac{1}{2m^2}\,\frac1r\frac{dV}{dr}\,\mathbf L\cdot\mathbf S+\frac{1}{8m^2}\nabla^2V .
\tag{7.8}
$$

These are the relativistic kinetic, spin–orbit and Darwin terms of Module 06, equations (6.1), (6.3) and (6.5), with $\hbar=c=1$, now derived.

*Spin–orbit.* A moment with $g=2$ in the motional magnetic field $-\mathbf v\times\boldsymbol{\mathcal E}$ would give twice the coefficient in (7.8). The Dirac equation supplies the Thomas factor without being asked, because its boosts obey (2.3).

*Darwin.* The Foldy–Wouthuysen position operator differs from the original $\mathbf x$ by a smearing over a distance of order $1/m$. A particle described by the two-component theory samples the potential over a Compton wavelength, and $\tfrac16\langle\delta r^2\rangle\nabla^2V$ with $\langle\delta r^2\rangle=3/4m^2$ is the Darwin term.

*Validity.* The expansion is in $p/m$ and in $q\mathcal E/m^2$. It fails for potentials that vary on the scale $1/m$ or fields approaching $m^2/e$, which is where section 9 shows that the one-particle picture itself fails. For a free particle the transformation can be done exactly and gives $H=\beta\sqrt{\mathbf p^2+m^2}$.

## 8. The hydrogen atom

### 8.1 Separation of variables

Take $V(r)=-Z\alpha/r$ in $H=\boldsymbol\alpha\cdot\mathbf p+\beta m+V$. $\mathbf J$ and parity are conserved; $\mathbf L^2$ is not. The angular functions are therefore the spinor spherical harmonics $\mathcal Y_{j\ell}^{m_j}(\hat{\mathbf r})$, the two-component eigenfunctions of $\mathbf J^2$, $J_z$ and $\mathbf L^2$ formed by coupling $Y_\ell^{m_\ell}$ to spin ½ with Clebsch–Gordan coefficients (Module 05), $j=\ell\pm\tfrac12$. Two properties are needed. From $\boldsymbol\sigma\cdot\mathbf L=\mathbf J^2-\mathbf L^2-\tfrac34$,

$$
(\boldsymbol\sigma\cdot\mathbf L+1)\,\mathcal Y_{j\ell}^{m_j}=-\kappa\,\mathcal Y_{j\ell}^{m_j},\qquad
\kappa=\begin{cases}-(j+\tfrac12)=-(\ell+1),&j=\ell+\tfrac12\\ +(j+\tfrac12)=\ell,&j=\ell-\tfrac12\end{cases}
\tag{8.1}
$$

and, since $\boldsymbol\sigma\cdot\hat{\mathbf r}$ is a pseudoscalar that squares to one, it preserves $j$, $m_j$ and changes the parity: $\boldsymbol\sigma\cdot\hat{\mathbf r}\,\mathcal Y_{j\ell}^{m_j}=-\mathcal Y_{j\ell'}^{m_j}$ with $\ell'=2j-\ell$ (the sign is that of the Condon–Shortley convention). The kinetic operator factorises as $\boldsymbol\sigma\cdot\mathbf p=(\boldsymbol\sigma\cdot\hat{\mathbf r})(\boldsymbol\sigma\cdot\hat{\mathbf r})(\boldsymbol\sigma\cdot\mathbf p)=(\boldsymbol\sigma\cdot\hat{\mathbf r})\bigl(-i\partial_r+\tfrac ir\boldsymbol\sigma\cdot\mathbf L\bigr)$. With the ansatz

$$
\psi=\frac1r\begin{pmatrix}G(r)\,\mathcal Y_{j\ell}^{m_j}\\[2pt]iF(r)\,\mathcal Y_{j\ell'}^{m_j}\end{pmatrix}
\tag{8.2}
$$

in the Dirac basis, $H\psi=E\psi$ reduces to two coupled first-order equations:

$$
\frac{dG}{dr}+\frac{\kappa}{r}G=(E+m-V)\,F,\qquad\frac{dF}{dr}-\frac{\kappa}{r}F=-(E-m-V)\,G .
\tag{8.3}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $Z$ | nuclear charge number | dimensionless |
| $\kappa$ | Dirac quantum number, a non-zero integer encoding both $j$ and $\ell$ | dimensionless |
| $G(r)$, $F(r)$ | radial functions of the large and small components, $\int_0^\infty(G^2+F^2)\,dr=1$ | mass dimension $1/2$ |
| $E$ | energy including the rest energy $m$ | mass dimension 1 |

Upper and lower components have orbital angular momenta $\ell$ and $\ell'=\ell\pm1$; states are named by the $\ell$ of the large component. Eliminating $F$ for $\lvert E-m\rvert,\lvert V\rvert\ll m$ gives back the radial Schrödinger equation, since $\kappa(\kappa+1)=\ell(\ell+1)$.

### 8.2 The spectrum

*Near the origin* $G\approx a_0r^\gamma$, $F\approx b_0r^\gamma$ and the $1/r$ terms of (8.3) give $(\gamma+\kappa)a_0=Z\alpha\,b_0$, $(\gamma-\kappa)b_0=-Z\alpha\,a_0$, so

$$
\gamma=\sqrt{\kappa^2-(Z\alpha)^2} .
\tag{8.4}
$$

*At large $r$* both functions decay as $e^{-\lambda r}$ with $\lambda=\sqrt{m^2-E^2}$. So set $G=e^{-\lambda r}r^\gamma\sum_ka_kr^k$, $F=e^{-\lambda r}r^\gamma\sum_kb_kr^k$. Equations (8.3) give the recursion

$$
(\gamma+k+\kappa)a_k-Z\alpha\,b_k=\lambda a_{k-1}+(m+E)b_{k-1},\qquad(\gamma+k-\kappa)b_k+Z\alpha\,a_k=\lambda b_{k-1}+(m-E)a_{k-1}.
$$

Because $\lambda^2=(m+E)(m-E)$, the right-hand sides are proportional: $(m-E)$ times the first equals $\lambda$ times the second. Hence for every $k$

$$
a_k\bigl[(m-E)(\gamma+k+\kappa)-\lambda Z\alpha\bigr]=b_k\bigl[\lambda(\gamma+k-\kappa)+(m-E)Z\alpha\bigr].
$$

For large $k$ this gives $b_k\approx(m-E)a_k/\lambda$, and then the recursion gives $a_k/a_{k-1}\approx2\lambda/k$: an unterminated series behaves as $e^{2\lambda r}$ and the solution diverges. So the series must stop, say at $k=n_r$. The recursion at $k=n_r+1$, where the left-hand sides vanish, requires $b_{n_r}=-\lambda a_{n_r}/(m+E)$. Substituting into the relation above at $k=n_r$ and dividing by $(m-E)$:

$$
2(\gamma+n_r)=\lambda Z\alpha\Bigl[\frac{1}{m-E}-\frac{1}{m+E}\Bigr]=\frac{2Z\alpha E}{\lambda}\quad\Longrightarrow\quad\frac{Z\alpha E}{\sqrt{m^2-E^2}}=n_r+\gamma .
\tag{8.5}
$$

Solving for $E$ and defining the principal quantum number $n=n_r+\lvert\kappa\rvert=n_r+j+\tfrac12$,

$$
E_{nj}=m\Bigl[1+\frac{(Z\alpha)^2}{(n-\delta_j)^2}\Bigr]^{-1/2},\qquad\delta_j=j+\tfrac12-\sqrt{(j+\tfrac12)^2-(Z\alpha)^2}\,.
\tag{8.6}
$$

**Symbols**

- $n_r=0,1,2,\dots$: radial quantum number, the degree of the polynomials (dimensionless). $n=1,2,\dots$: principal quantum number; $j=\tfrac12,\dots,n-\tfrac12$.
- $\gamma$, $\lambda$: exponent at the origin (dimensionless) and decay constant at infinity (mass dimension 1). $\delta_j$: relativistic defect of $n$ (dimensionless).
- $a_k$, $b_k$: coefficients of the power series for $G$ and $F$ (mass dimension $\gamma+k+\tfrac12$, fixed up to a common normalisation).

One case needs care. For $n_r=0$ the indicial relation gives $b_0/a_0=(\gamma+\kappa)/Z\alpha$ while termination requires $b_0/a_0=-\lambda/(m+E)<0$. Since $\gamma<\lvert\kappa\rvert$ these agree in sign only for $\kappa<0$. So for the largest $j=n-\tfrac12$ there is one state, with $\ell=n-1$, and for every other $j$ there are two, $\ell=j\pm\tfrac12$, with the same energy. The same energies were found by Sommerfeld in 1916 from the old quantum theory with relativistic kinematics, which had neither spin nor wave mechanics; the two omissions happen to compensate. Dirac's equation gives the formula with the correct counting of states. Script 02 confirms it by direct numerical integration of (8.3).

### 8.3 What the formula says

Expanding in $Z\alpha$ (script 02 does this symbolically):

$$
E_{nj}=m-\frac{(Z\alpha)^2m}{2n^2}-\frac{(Z\alpha)^4m}{2n^4}\Bigl[\frac{n}{j+\frac12}-\frac34\Bigr]-\frac{(Z\alpha)^6m}{n^3}\Bigl[\frac{1}{8k^3}+\frac{3}{8nk^2}-\frac{3}{4n^2k}+\frac{5}{16n^3}\Bigr]-\dots,\qquad k=j+\tfrac12 .
\tag{8.7}
$$

The terms are the rest energy, the Bohr energy, and the fine-structure shift of Module 06, equation (6.6): first-order perturbation theory with (7.8) is the $(Z\alpha)^4$ term of an exact result. For hydrogen the $(Z\alpha)^6$ term is $-1.17$ MHz for $1S$ and $-0.38$ MHz for $2S_{1/2}$, smaller than the Lamb shift, so beyond order $\alpha^4$ the Dirac equation is no longer the leading correction.

*Degeneracy.* The energy depends on $n$ and $j$ only. $2S_{1/2}$ ($\kappa=-1$) and $2P_{1/2}$ ($\kappa=+1$) are exactly degenerate, a remnant of the Runge–Lenz symmetry of Module 06 (there is a conserved operator, found by Johnson and Lippmann in 1950, that connects $\pm\kappa$). The measured $2S_{1/2}$–$2P_{1/2}$ splitting of 1057.8 MHz is entirely beyond the Dirac equation.

*Ground state.* For $n=1$: $E=m\sqrt{1-(Z\alpha)^2}$, $\lambda=Z\alpha m$, and

$$
G(r)\propto r^{\gamma}e^{-Z\alpha mr},\qquad\frac{F}{G}=-\sqrt{\frac{1-\gamma}{1+\gamma}}\approx-\frac{Z\alpha}{2},\qquad\langle r\rangle=\frac{1+2\gamma}{2Z\alpha m},\qquad\gamma=\sqrt{1-(Z\alpha)^2}.
\tag{8.8}
$$

The small component carries a fraction $(1-\gamma)/2$ of the probability, $1.3\times10^{-5}$ in hydrogen and 9% in mercury. The mean radius is smaller than the Schrödinger value $3/2Z\alpha m$ by $(1+2\gamma)/3$. The density $\propto r^{2\gamma-2}$ is weakly singular at a point nucleus.

*Magnetic moment of the bound electron.* In a weak uniform field the $1S$ level splits as $g\mu_BBm_j$ with (Breit 1928; Problem 9)

$$
g_{1S}=-\frac{8m}{3}\int_0^\infty r\,G\,F\,dr=\frac23\bigl(1+2\sqrt{1-(Z\alpha)^2}\bigr).
\tag{8.9}
$$

Binding reduces $g$ below 2 by $\tfrac23(Z\alpha)^2$ at lowest order.

*Strong fields.* As $Z\alpha\to1$ the ground-state energy (8.6) falls to zero and $\gamma\to0$; for a point charge with $Z>137$ the formula has no meaning. A real nucleus has finite size, which removes the singularity, and calculations then show the $1S$ level reaching $E=-m$ at $Z\approx170$. Beyond that the bound level lies in the negative-energy continuum and the vacuum is predicted to be unstable to the creation of positrons. No such nucleus exists, and searches in collisions of very heavy ions have not established the effect.

*The spectrum as the singularities of the resolvent.* The resolvent $G(E)=(E-H)^{-1}$, the frequency-domain Green's function of [Module 09](../09-scattering-theory/README.md), sections 2.3 and 8.2, shows the structure of this section at a glance. For the free Hamiltonian (4.1), $H^2=\mathbf p^2+m^2$ gives

$$
G_0(E)=\frac{1}{E-H}=\frac{E+\boldsymbol\alpha\cdot\mathbf p+\beta m}{E^2-\mathbf p^2-m^2}.
\tag{8.10}
$$

**Symbols**

- $G(E)$, $G_0(E)$: resolvents of the full and the free Dirac Hamiltonian, $4\times4$ matrix-valued operators depending on the complex energy $E$ (mass dimension $-1$).

At fixed $\mathbf p$ there are two poles, $E=\pm E_{\mathbf p}$; integrated over momenta they merge into two branch cuts, $E\ge m$ and $E\le-m$, where a Schrödinger resolvent has the single cut $E\ge0$. Adding the Coulomb potential leaves the cuts in place and puts the bound states (8.6) on the real axis between them as poles, accumulating at $E=m$, exactly as Schrödinger bound states are poles below the continuum. The lower cut is what has no non-relativistic counterpart. As $Z$ increases the $1S$ pole moves down through the gap. At the critical charge it reaches the branch point $E=-m$, and beyond it the pole leaves the real axis for the second sheet of the lower cut: the bound state has become a resonance embedded in the negative-energy continuum, in the sense of Module 09, section 8.2, and its width is the rate of spontaneous positron emission. Which side of each cut is the physical one is a boundary condition. The retarded choice $E\to E+i\epsilon$ treats both cuts alike and describes the causal response of a one-particle wave equation. The Feynman choice (section 9.5) approaches the upper cut from above and the lower cut from below, and it is the one that corresponds to a vacuum in which the lower continuum is filled; [Module 19](../19-free-quantum-fields/README.md), section 3.3, derives it.

## 9. Where the single-particle theory fails

### 9.1 The Klein paradox

Motion along one axis with fixed spin needs only two components, with $\alpha\to\sigma_x$ and $\beta\to\sigma_z$:

$$
\bigl[-i\sigma_x\partial_x+m\,\sigma_z+V(x)\bigr]\psi=E\,\psi .
\tag{9.1}
$$

**Symbols**

- $\psi(x)$: two-component wavefunction of a stationary state (mass dimension $1/2$ in one dimension). $V(x)$: potential energy; $E$: total energy including $m$ (mass dimension 1). $\sigma_x$, $\sigma_z$: Pauli matrices standing in for $\alpha$ and $\beta$.

Where $V$ is constant the solutions are $\psi\propto\bigl(1,\;p/(E-V+m)\bigr)^{\mathsf T}e^{ipx}$ with $p^2=(E-V)^2-m^2$. Take a step, $V=0$ for $x<0$ and $V=V_0>0$ for $x>0$, and an electron of energy $E>m$ incident from the left. The equation is first order, so only $\psi$ itself is continuous at the step. With momentum $p$ on the left and $p'$ on the right, matching gives

$$
R=\Bigl(\frac{1-\varrho}{1+\varrho}\Bigr)^2,\qquad T=\frac{4\varrho}{(1+\varrho)^2},\qquad\varrho=\frac{p'}{p}\,\frac{E+m}{E-V_0+m}.
\tag{9.2}
$$

**Symbols**

- $R$, $T$: reflected and transmitted fractions of the incident current (dimensionless). $\varrho$: ratio of the lower-to-upper component ratios on the two sides (dimensionless). $V_0$: step height (mass dimension 1).

There are three regimes. For $V_0<E-m$, $p'$ is real and the step reflects weakly, as in Module 03. For $E-m<V_0<E+m$, $p'$ is imaginary and reflection is total. For $V_0>E+m$, $p'$ is real again: the wave propagates inside a step higher than its total energy. In that region the current and group velocity are

$$
j=\psi^\dagger\sigma_x\psi,\qquad v_g=\frac{\partial E}{\partial p'}=\frac{p'}{E-V_0}<0\quad\text{for }p'>0 ,
\tag{9.3}
$$

**Symbols**

- $j$: probability current of the two-component equation (9.1) (mass dimension 1 in one space dimension: a probability per unit time). $v_g$: group velocity of the wave beyond the step (dimensionless, in units of $c$).

So the transmitted wave, which must carry current away from the step, has $p'<0$. Then $\varrho>0$, $0<T<1$, and as $V_0\to\infty$ the transmission tends to $2p/(E+p)$, not to zero. An arbitrarily high wall is largely transparent, and this is what Klein found paradoxical in 1929; his paper fixes the sign of $p'$ by the group velocity, as here. (With $p'>0$ one gets $R>1$ and $T<0$. Many later textbooks present the paradox in that form, but for the Dirac equation it is an error of boundary conditions and not a property of the solution; see Calogeracos and Dombey 1999.)

The reason is visible in the spectrum. Inside the step the available energies are $E=V_0\pm\sqrt{p'^2+m^2}$. For $V_0>E+m$ the incident energy lies in the lower branch: the electron continues as a negative-energy solution lifted by $V_0$. In wave terms, the frequency lies in the lower pass band of the shifted medium, where phase and group velocity are opposed. The barrier is transparent because there are states there. In the field theory those states are antiparticle states, the step is a region where electron–positron pairs can be created at no cost in energy, and $T$ becomes the probability per mode that the step emits a pair. A problem set up with one particle has no one-particle answer.

### 9.2 Smooth steps and the critical field

A discontinuous step is an infinite electric field. Sauter solved the smooth step $V=\tfrac12V_0[1+\tanh(x/L)]$ exactly in 1932; in the Klein regime

$$
T=\frac{\sinh(\pi pL)\,\sinh(\pi\lvert p'\rvert L)}{\sinh\bigl[\tfrac{\pi L}{2}(V_0+p-\lvert p'\rvert)\bigr]\,\sinh\bigl[\tfrac{\pi L}{2}(V_0-p+\lvert p'\rvert)\bigr]},
\tag{9.4}
$$

**Symbols**

- $L$: width of the step (mass dimension $-1$). $p$, $p'$: momenta far to the left and right, as in (9.2).

Script 03 confirms (9.4) to six figures. For $L\to0$ it reduces to (9.2). For $L\gg1/m$ it is $\exp[-\pi L(V_0-p-\lvert p'\rvert)]$: exponentially small. Klein tunnelling needs the potential to rise by $2m$ within about a Compton wavelength.

The cleanest case is a uniform field, $V=Fx$ with $F=\lvert q\rvert\mathcal E$. The positive branch $E=V+\sqrt{p^2+m^2}$ and the negative branch $E=V-\sqrt{p^2+m^2}$ are separated by a forbidden strip of width $2m/F$ in $x$, through which the wave is evanescent with local decay constant $\sqrt{m^2-(E-Fx)^2}$. The WKB exponent is $2\int_{-m/F}^{m/F}\sqrt{m^2-F^2x^2}\,dx=\pi m^2/F$, and the result is in fact exact:

$$
T=\exp\Bigl(-\frac{\pi m^2}{F}\Bigr)=\exp\Bigl(-\pi\,\frac{\mathcal E_c}{\mathcal E}\Bigr),\qquad\mathcal E_c=\frac{m_e^2}{e}=1.32\times10^{18}\ \text{V/m}.
\tag{9.5}
$$

**Symbols**

- $F$: force on the particle (mass dimension 2). $\mathcal E_c$: the Sauter–Schwinger critical field (section 1.3). With transverse momentum $\mathbf p_\perp$, $m^2\to m^2+\mathbf p_\perp^2$.

This is the Landau–Zener problem of Module 08 with position in the role of time. In the chiral basis the right-mover and the left-mover have local wavenumbers $\pm(E-Fx)$, which cross at $x=E/F$; the mass couples them, opening a gap $2m$; and moving through the field sweeps their difference at rate $2F$. Staying on the positive branch (reflection) is the adiabatic outcome, and jumping the gap (transmission, pair creation) the non-adiabatic one, with the probability of Module 08, equation (6.3), for coupling $W=m$ and sweep rate $2F$: $e^{-2\pi m^2/2F}$. The analogy is exact for the exponent but not for the bookkeeping: evolution in $x$ conserves the current $\lvert\psi_R\rvert^2-\lvert\psi_L\rvert^2$, not the norm $\lvert\psi_R\rvert^2+\lvert\psi_L\rvert^2$ that evolution in time conserves. The exponential has an essential singularity at $F=0$: no order of perturbation theory in the field produces it. $\mathcal E_c$ is the field that does work $m$ on an electron over a Compton wavelength. A laser focus of $1.1\times10^{23}\ \text{W/cm}^2$, the highest directly measured focused intensity as of 2026 (Yoon et al. 2021), has a peak field of $9\times10^{14}$ V/m, giving an exponent of $-4600$. (In 2026 Timmis et al. reported in *Nature* a beam of high harmonics reflected from a plasma mirror at the Gemini laser whose focused intensity they infer from simulation, not from direct measurement, to exceed $10^{23}\ \text{W/cm}^2$; that does not change the conclusion.) Pair creation from the vacuum by a static or optical field has not been observed as of 2026.

### 9.3 Klein tunnelling in graphene

There is a system where the effect is routine. Electrons in graphene near the corners of the Brillouin zone obey the following equation, derived in [Module 26](../26-topological-phases/README.md):

$$
\bigl[v_F\,\boldsymbol\sigma\cdot\mathbf p+V(x)\bigr]\psi=E\,\psi,\qquad v_F\approx10^6\ \text{m/s}\approx c/300 .
\tag{9.6}
$$

**Symbols**

- $\psi$: two-component amplitude on the two sublattices of the honeycomb lattice ("pseudospin", not real spin). $\boldsymbol\sigma=(\sigma_x,\sigma_y)$, $\mathbf p=(p_x,p_y)$. $v_F$: Fermi velocity; $\hbar v_F=658$ meV nm.

This is a massless Dirac equation in two dimensions with $c\to v_F$. For a potential depending on $x$ only, $k_y$ is conserved and (9.6) is (9.1) with $m\to\hbar v_Fk_y$: *the transverse momentum is the mass*. At normal incidence the problem is massless, $\sigma_x$ commutes with the Hamiltonian, and a right-mover cannot be reflected by any $V(x)$ whatever. For a rectangular barrier of height $V_0$ and width $D$ (Katsnelson, Novoselov and Geim 2006):

$$
T(\phi)=\frac{\cos^2\phi\,\cos^2\theta}{\cos^2(q_xD)\cos^2\phi\cos^2\theta+\sin^2(q_xD)\,(1-ss'\sin\phi\sin\theta)^2}.
\tag{9.7}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\phi$ | angle of incidence, $k_y=k_F\sin\phi$ | rad |
| $q_x$ | $x$-wavenumber inside the barrier, $q_x^2=(E-V_0)^2/(\hbar v_F)^2-k_y^2$ | $\text{nm}^{-1}$ |
| $\theta$ | refraction angle inside, $\tan\theta=k_y/q_x$ | rad |
| $s$, $s'$ | $\operatorname{sgn}E$, $\operatorname{sgn}(E-V_0)$: band index outside and inside | $\pm1$ |

For a smooth p–n junction in which the potential rises linearly by $2E_F$ over a width $2d$, equation (9.5) with $m\to\hbar v_Fk_F\sin\phi$ and $F=\hbar v_Fk_F/d$ gives (Cheianov and Fal'ko 2006)

$$
T(\phi)=\exp\bigl(-\pi\,k_Fd\,\sin^2\phi\bigr).
\tag{9.8}
$$

**Symbols**

- $k_F$, $E_F=\hbar v_Fk_F$: Fermi wavenumber and energy on either side of a symmetric junction. $d$: half-width of the junction.

$T(0)=1$ in both. A p–n junction in graphene collimates electrons rather than blocking them, which is why a graphene transistor cannot be switched off by a gate alone. The predicted phase signature of perfect transmission was observed in 2009 (Applications).

### 9.4 Zitterbewegung

Return to the velocity operator $\dot{\mathbf x}=\boldsymbol\alpha$ of section 4.2. For a free particle, in the Heisenberg picture, $\dot{\boldsymbol\alpha}=i[H,\boldsymbol\alpha]=2iH\bigl(\boldsymbol\alpha-\mathbf pH^{-1}\bigr)$, using $\{H,\boldsymbol\alpha\}=2\mathbf p$. Since $\mathbf p$ and $H$ are constant,

$$
\boldsymbol\alpha(t)=\mathbf pH^{-1}+e^{2iHt}\,\boldsymbol{\mathcal Z},\qquad\boldsymbol{\mathcal Z}=\boldsymbol\alpha(0)-\mathbf pH^{-1},
\tag{9.9}
$$

$$
\mathbf x(t)=\mathbf x(0)+\mathbf pH^{-1}\,t-\tfrac i2H^{-1}\bigl(e^{2iHt}-1\bigr)\boldsymbol{\mathcal Z} .
\tag{9.10}
$$

**Symbols**

- $\boldsymbol{\mathcal Z}$: the part of the initial velocity operator that anticommutes with $H$ (dimensionless). $H^{-1}=H/E_{\mathbf p}^2$. All operators are in the Heisenberg picture; $\mathbf p$ and $H$ are constant.

The first two terms of (9.10) are uniform motion at the group velocity $\mathbf p/E$. The third oscillates at angular frequency $2E\ge2m$ with amplitude of order $1/2m$: for an electron, $1.55\times10^{21}$ rad/s and 193 fm. Schrödinger found it in 1930 and called it *Zitterbewegung*, trembling motion. The operator $\boldsymbol{\mathcal Z}$ anticommutes with $H$, so its only matrix elements are between positive- and negative-energy states. Zitterbewegung is the beat between the two branches, at their frequency difference $2E$. A packet built from positive energies alone does not tremble and moves at $\langle\mathbf p/E\rangle$; the eigenvalues $\pm1$ of $\boldsymbol\alpha$ belong to states that mix both signs of the energy. For the one-dimensional equation (9.1) with initial state $\tilde f(k)\chi$ in momentum space, (9.10) gives

$$
\langle x\rangle_t-\langle x\rangle_0=\int\frac{dk}{2\pi}\,\lvert\tilde f(k)\rvert^2\Bigl\{n_x(\hat{\mathbf n}\cdot\mathbf s)\,t+\bigl[s_x-n_x(\hat{\mathbf n}\cdot\mathbf s)\bigr]\frac{\sin2E_kt}{2E_k}+(\hat{\mathbf n}\times\mathbf s)_x\frac{1-\cos2E_kt}{2E_k}\Bigr\}.
\tag{9.11}
$$

**Symbols**

- $\tilde f(k)$: momentum-space amplitude, $\int\lvert\tilde f\rvert^2dk/2\pi=1$. $\chi$: constant two-component spinor; $\mathbf s=\chi^\dagger\boldsymbol\sigma\chi$. $\hat{\mathbf n}=(k,0,m)/E_k$, $E_k=\sqrt{k^2+m^2}$.

Equation (9.11) follows because $H=E_k\hat{\mathbf n}\cdot\boldsymbol\sigma$ makes $\boldsymbol\sigma$ precess about $\hat{\mathbf n}$ at rate $2E_k$. Script 04 checks it against a direct solution. Zitterbewegung has never been seen for a free electron, and for a physical (positive-energy) electron there is nothing to see. What survives, in the usual heuristic reading, is its time average: the smearing of the position over $1/m$ that gives the Darwin term of section 7.2.

### 9.5 Hole theory and antiparticles

If negative-energy states were available, a hydrogen atom would radiate its way down to them in about $10^{-8}$ s. Dirac's remedy (1930) used the exclusion principle: suppose that in the vacuum every negative-energy state is occupied. Then transitions into them are blocked, the uniform sea is unobservable, and what can be observed are departures from it. A missing electron of energy $-E$, momentum $-\mathbf p$, spin $-\mathbf s$ and charge $-e$ behaves as a particle of energy $+E$, momentum $+\mathbf p$, spin $+\mathbf s$ and charge $+e$, with the same mass. A photon of energy above $2m$ can lift an electron out of the sea, creating an electron and a hole; an electron can fall into a hole with the emission of photons. Dirac at first hoped the hole was the proton, but Weyl and Oppenheimer showed that it must have the electron's mass, and in 1931 he predicted an "anti-electron". Anderson found it in cosmic rays in 1932 (Worked example 1).

The labelling of (6.1) now makes sense: $v(p,s)e^{+ip\cdot x}$, a solution of energy $-E_{\mathbf p}$, describes the absence that is a positron of four-momentum $p$. Stückelberg and Feynman later put it without a sea: a negative-energy solution propagating backward in time is a positive-energy antiparticle propagating forward. As a statement about Green's functions this is a choice of boundary condition, the Feynman $i\epsilon$ prescription, in which positive frequencies are propagated forward in time and negative frequencies backward; Module 19 derives it.

Hole theory gets the physics right and is still the working language of semiconductors, where the sea is real. As a fundamental theory it fails on three counts: the sea has infinite charge and energy that must be discarded by fiat; it treats electrons and positrons asymmetrically; and it cannot work for bosons, which obey no exclusion principle, although the Klein–Gordon equation needs the same reinterpretation. And it is no longer a one-particle theory.

### 9.6 Why a relativistic quantum theory must be a field theory

Three arguments, independent of any particular equation.

*Localisation.* Confining a particle to $\Delta x\lesssim1/m$ gives it $\Delta p\gtrsim m$ and energy enough to create pairs. Below the Compton wavelength "the position of the particle" has no operational meaning, and particle number is not conserved.

*Causality.* Take the most conservative one-particle theory, $H=+\sqrt{\mathbf p^2+m^2}$. The amplitude to go from the origin to $\mathbf x$ in time $t$ is non-zero for $\lvert\mathbf x\rvert>t$, falling as $e^{-m\sqrt{\mathbf x^2-t^2}}$. This is general: by a theorem of Hegerfeldt (1974), a state strictly localised in a bounded region and evolving under any Hamiltonian bounded below either stays in that region for ever or, immediately afterwards, has a non-zero probability of being found arbitrarily far away. Positive energy and strict localisation with a finite speed of spreading are incompatible. The Dirac equation is hyperbolic and strictly causal, but only because it includes the negative energies (script 04 shows both facts). In field theory the two requirements are reconciled: energies are positive, and causality holds because the contributions of particles and antiparticles to any commutator of observables cancel outside the light cone ([Module 19](../19-free-quantum-fields/README.md)). Antiparticles are the price of causality.

*Interactions.* With $E=mc^2$ any sufficiently strong or rapidly varying interaction changes the number of particles: the Klein step, pair production, $\beta$ decay. A Hilbert space with a fixed number of particles cannot hold the dynamics.

The resolution is that $\psi(x)$ is not a wavefunction but an operator field acting on a Fock space (Module 11). Its positive-frequency part annihilates electrons and its negative-frequency part creates positrons, and all energies are positive. What this module has built survives intact with a new reading: the Dirac equation as the field equation, $u$ and $v$ as the polarisation spinors of particles and antiparticles, the currents and bilinears as operators, and (8.6) as the leading approximation to the energies of a bound state. The one-particle theory is quantitatively reliable when all energies and potential differences are small compared with $2m$, which is why it works for atoms.

## 10. Discrete symmetries: C, P and T

**Parity.** Under $\mathbf x\to-\mathbf x$,

$$
\psi_P(t,\mathbf x)=\gamma^0\,\psi(t,-\mathbf x)
\tag{10.1}
$$

solves the Dirac equation if $\psi$ does, because $\gamma^0\gamma^\mu\gamma^0=(\gamma^0,-\gamma^i)$. In the Weyl basis $\gamma^0$ exchanges $\psi_L$ and $\psi_R$, as section 2.2 required. On the plane-wave spinors, with $\tilde p=(E,-\mathbf p)$, $\gamma^0u(\tilde p)=+u(p)$ and $\gamma^0v(\tilde p)=-v(p)$: **a fermion and its antifermion have opposite intrinsic parity.** A fermion–antifermion pair with orbital angular momentum $L$ has parity $-(-1)^L$.

**Charge conjugation.** Complex-conjugate the equation with a field, $(i\gamma^\mu\partial_\mu-q\gamma^\mu A_\mu-m)\psi=0$, and use $\gamma^2\gamma^{\mu*}\gamma^2=\gamma^\mu$, true in the Dirac and Weyl bases where only $\gamma^2$ is imaginary:

$$
\psi_C=-i\gamma^2\,\psi^*\quad\text{satisfies}\quad(i\gamma^\mu\partial_\mu+q\gamma^\mu A_\mu-m)\,\psi_C=0 .
\tag{10.2}
$$

Every solution for charge $q$ yields a solution for charge $-q$ in the same field, and $-i\gamma^2[u(p,s)e^{-ip\cdot x}]^*=v(p,s)e^{+ip\cdot x}$ with $\eta_s=-i\sigma^2\xi_s^*$, the spin-flipped spinor. The negative-energy solutions of the electron's equation are the conjugates of the positive-energy solutions of the positron's. A Majorana spinor satisfies $\psi_C=\psi$.

**Time reversal.** As in Module 10, T is antiunitary:

$$
\psi_T(t,\mathbf x)=\gamma^1\gamma^3\,\psi^*(-t,\mathbf x).
\tag{10.3}
$$

It reverses momentum and spin, and $(\gamma^1\gamma^3)(\gamma^1\gamma^3)^*=-1$: $T^2=-1$, the Kramers sign for half-integer spin.

**CPT.** Applying all three, the two complex conjugations cancel and

$$
\psi_{CPT}(x)=\eta\,\gamma^5\,\psi(-x),\qquad\lvert\eta\rvert=1 .
\tag{10.4}
$$

**Symbols**

- $\psi_P$, $\psi_C$, $\psi_T$, $\psi_{CPT}$: the transformed wavefunctions. $\eta$: a constant phase that depends on the order in which the three operations are applied (dimensionless).

CPT acts on a spinor as a total reflection of spacetime times $\gamma^5$, a transformation continuously connected to the identity once the Lorentz group is complexified. That is the root of the CPT theorem (Module 10, section 9.2): a Lorentz-invariant local theory cannot avoid this symmetry.

The bilinears of section 5.3 transform as follows, where $(-1)^\mu$ means $+1$ for $\mu=0$ and $-1$ for $\mu=1,2,3$:

| | $\bar\psi\psi$ | $\bar\psi i\gamma^5\psi$ | $\bar\psi\gamma^\mu\psi$ | $\bar\psi\gamma^\mu\gamma^5\psi$ | $\bar\psi\sigma^{\mu\nu}\psi$ |
|---|---|---|---|---|---|
| P | $+1$ | $-1$ | $(-1)^\mu$ | $-(-1)^\mu$ | $(-1)^\mu(-1)^\nu$ |
| T | $+1$ | $-1$ | $(-1)^\mu$ | $(-1)^\mu$ | $-(-1)^\mu(-1)^\nu$ |
| C | $+1$ | $+1$ | $-1$ | $+1$ | $-1$ |
| CPT | $+1$ | $+1$ | $-1$ | $-1$ | $+1$ |

The C row, and with it the CPT row, is for the quantised field. For a c-number wavefunction every sign in the C row is reversed, and so is every sign in the CPT row: $\psi_C^\dagger\psi_C=\psi^\dagger\psi$ is positive, and the current of the conjugate solution does not change sign. The physical result, that the current reverses, needs the anticommutation of fermion fields and is one more thing the one-particle theory cannot deliver. Script 01 checks all four rows on a random spinor, for one time-like and one space-like component of each bilinear, with the c-number sign made explicit.

Electromagnetism couples to the vector current and conserves C, P and T separately. The weak interaction couples to $\bar\psi\gamma^\mu(1-\gamma^5)\psi$, vector minus axial vector, which contains only $\psi_L$; it violates P and C maximally (Module 10, Applications).

## Worked examples

### Worked example 1: Anderson's positron

*Problem.* Anderson's cloud-chamber photograph of 2 August 1932 shows a track crossing a 6 mm lead plate in a magnetic field of 1.5 T. The momentum inferred from the curvature is 63 MeV on one side of the plate and 23 MeV on the other. Find the radii of curvature, and show that the particle is positive and cannot be a proton.

*Solution.* A charge $e$ of momentum $p$ moves on a circle of radius $r=p/eB$. With $eB=59.157\ \text{eV}^2$ per tesla (section 1.1), $eB=88.74\ \text{eV}^2$, so $r=63\times10^6/88.74\ \text{eV}^{-1}=7.10\times10^{5}\ \text{eV}^{-1}=7.10\times10^5\times197.33\ \text{nm}=14.0$ cm, and for 23 MeV, 5.1 cm. (Equivalently $r[\text{m}]=p[\text{GeV}]/0.2998B[\text{T}]$.)

The plate fixes the direction of travel: a particle can only lose energy in lead, so it went from the 14 cm side to the 5.1 cm side. Knowing the direction of $\mathbf v$ and of $\mathbf B$, the sense of curvature gives the sign of the charge: positive.

A proton with $p=23$ MeV has kinetic energy $p^2/2m_p=23^2/(2\times938.3)=0.28$ MeV and speed $0.025c$. Such a proton ionises heavily and stops in a few millimetres of air; the track on the low-energy side is more than 5 cm long and thin. For a particle of the electron's mass, $E\approx p$, and the loss of two thirds of the energy in the plate is what bremsstrahlung predicts on average: the radiation length of lead is 5.6 mm, and $63\ \text{MeV}\times e^{-6/5.6}=22$ MeV. A light particle of charge $+e$: the hole of section 9.5.

### Worked example 2: fine structure from hydrogen to uranium

*Problem.* Compute the $2P_{3/2}$–$2P_{1/2}$ splitting from (8.6) for hydrogen and for the inner shell of copper and uranium, and compare with the measured K$\alpha$ doublets.

*Solution.* For $n=2$, (8.6) gives closed forms: $\delta_{3/2}=2-\sqrt{4-(Z\alpha)^2}$ leads to $E(2P_{3/2})=m\sqrt{1-(Z\alpha)^2/4}$, and $j=\tfrac12$ gives $E(2P_{1/2})=m\sqrt{\tfrac12\bigl(1+\sqrt{1-(Z\alpha)^2}\bigr)}$. To lowest order the difference is $(Z\alpha)^4m/32$.

*Hydrogen.* $\alpha^4m/32=4.528\times10^{-5}$ eV $=10\,949.28$ MHz; the exact difference is 10 949.65 MHz, the extra 0.36 MHz being the $(Z\alpha)^6$ term of (8.7), $5\alpha^6m/256$. (The measured 10 969.0 MHz includes the reduced mass and the anomalous moment; Module 06, Worked example 2.)

*Heavy atoms.* K$\alpha_1$ and K$\alpha_2$ are the transitions $2p_{3/2}\to1s$ and $2p_{1/2}\to1s$, so their difference is the $2p$ fine-structure splitting. A $2p$ electron sees the nucleus screened by the inner electrons; Sommerfeld found that one screening constant, $Z_{\rm eff}=Z-3.5$, serves for all elements.

| Element | Measured K$\alpha_1-$K$\alpha_2$ (eV) | $(Z_{\rm eff}\alpha)^4m/32$ (eV) | Exact (8.6) (eV) |
|---|---|---|---|
| Cu ($Z=29$) | 19.95 | 19.1 | 19.6 |
| Mo ($Z=42$) | 105.0 | 99.5 | 104.7 |
| W ($Z=74$) | 1336.5 | 1118.6 | 1343.8 |
| U ($Z=92$) | 3774 | 2778 | 3790 |

The exact Dirac formula with a single screening constant is within 2% from copper to uranium (script 02 shows seventeen elements). The lowest-order formula is 26% low at uranium, where $Z_{\rm eff}\alpha=0.65$. The splitting grows by a factor of $8\times10^{7}$ from hydrogen to uranium, as $Z^4$ and faster. In a diffraction pattern taken with Cu K$\alpha$ radiation the 20 eV doublet is the 0.25% splitting of every high-angle peak.

### Worked example 3: helicity suppression in pion decay

*Problem.* The charged pion ($m_\pi=139.570$ MeV, spin 0) decays by the weak interaction to $\mu\bar\nu$ or $e\bar\nu$. Phase space favours the electron. Explain why $\pi\to e\nu$ is nevertheless rare and compute the ratio of rates. $m_\mu=105.658$ MeV, $m_e=0.511$ MeV.

*Solution.* In $\pi^-\to\ell^-\bar\nu$ the weak interaction acts only on left-chiral fields. It creates the $\ell^-$ through its left-chiral component, and it creates an antineutrino, which is the antiparticle belonging to a left-chiral field and is (effectively) massless, so its helicity is $+\tfrac12$ (section 6.3). The pion has no spin and the two leptons leave back to back, so their spin components along the decay axis cancel, which means their helicities are *equal*: the charged lepton must have helicity $+\tfrac12$. But the interaction supplies only its left-chiral component, and by (6.6) a positive-helicity lepton has left-chiral weight $(E_\ell-p)/2E_\ell$.

Two-body kinematics in the pion rest frame gives $E_\ell=(m_\pi^2+m_\ell^2)/2m_\pi$ and $p=E_\nu=(m_\pi^2-m_\ell^2)/2m_\pi$, so $E_\ell-p=m_\ell^2/m_\pi$. The squared amplitude is proportional to the spinor normalisations times the chirality weight, $(2E_\ell)(2E_\nu)\,(E_\ell-p)/2E_\ell=2p\,m_\ell^2/m_\pi$, and the two-body phase space is proportional to $p$. Hence

$$
\Gamma(\pi\to\ell\nu)\propto m_\ell^2\,(m_\pi^2-m_\ell^2)^2,\qquad
\frac{\Gamma(\pi\to e\nu)}{\Gamma(\pi\to\mu\nu)}=\frac{m_e^2}{m_\mu^2}\Bigl(\frac{m_\pi^2-m_e^2}{m_\pi^2-m_\mu^2}\Bigr)^2=2.339\times10^{-5}\times5.487=1.283\times10^{-4}.
$$

**Symbols**

- $\Gamma$: decay rate. $\ell$: the charged lepton, $e$ or $\mu$. $E_\ell$, $E_\nu$, $p$: lepton energy, neutrino energy and common momentum in the pion rest frame.

The electron is emitted with $v=0.99997$ and wrong-chirality weight $1.3\times10^{-5}$; the muon with $v=0.27$ and weight 0.36. The measured ratio is $1.2327(23)\times10^{-4}$, and the 4% difference from $1.283\times10^{-4}$ is accounted for by radiative corrections. The suppression is the signature of a vector or axial-vector coupling; a pseudoscalar coupling would not be suppressed and would give a ratio of about 5.5. A pseudoscalar meson decaying through a spin-1 current is the cleanest demonstration that chirality and helicity differ by $m/E$.

### Worked example 4: one formula, two materials

*Problem.* (a) An electron in graphene with density $n=0.5\times10^{12}\ \text{cm}^{-2}$ meets a barrier 100 nm wide and 200 meV high. Compare its transmission with that of a non-relativistic electron. (b) Estimate the transmission of a real electron through the gap $2m_e$ in the strongest static field a material can sustain.

*Solution.* (a) $k_F=\sqrt{\pi n}=0.1253\ \text{nm}^{-1}$, so $\lambda_F=50$ nm and $E_F=\hbar v_Fk_F=658.2\times0.1253=82.5$ meV. Inside the barrier $E-V_0=-117.5$ meV: the electron continues as a hole of wavenumber $0.1785\ \text{nm}^{-1}$ (hole density $1.0\times10^{12}\ \text{cm}^{-2}$). At normal incidence (9.7) gives $T=1$ exactly; the transmission stays above one half out to $48^\circ$, returning to 1 at $43^\circ$ where $q_xD=5\pi$ (figure in the Computational lab). A Schrödinger electron of the free mass under the same barrier has $\kappa=\sqrt{2m_e(V_0-E)}=1.76\ \text{nm}^{-1}$ and $T\sim e^{-2\kappa D}=e^{-351}\approx10^{-153}$. If the same rise of $2E_F$ is spread over $2d=80$ nm, (9.8) with $k_Fd=5.0$ gives $T=\exp(-15.7\sin^2\phi)$: unity at normal incidence, one half at $12^\circ$.

(b) Dielectric breakdown limits static fields in solids to roughly $10^9$–$10^{10}$ V/m. With $\mathcal E=10^{10}$ V/m, (9.5) gives $T=\exp(-\pi\times1.32\times10^{8})$. For electrons in vacuum the gap is $2m_e=1.02$ MeV and the length scale 386 fm; in graphene the gap is $2\hbar v_Fk_y$, of order 0.1 eV, and the length scale tens of nanometres. The formula is the same. The critical field, $\hbar v_Fk_y^2/e\approx7\times10^{6}$ V/m for $k_y=0.1\ \text{nm}^{-1}$, is smaller by eleven orders of magnitude.

## Applications

**Antimatter.** Anderson's track (1932) and the electron–positron showers photographed by Blackett and Occhialini (1933) confirmed the hole. Positrons are now routine: a positron-emission tomograph detects the two back-to-back 511 keV photons from the annihilation of positrons emitted by ${}^{18}\text{F}$ (half-life 110 minutes), and locates the decay along the line joining the two detections. The selection rules of section 10 are at work: an $e^+e^-$ pair in an $S$ state has $C=(-1)^{L+S}$, so the spin singlet (para-positronium, lifetime 0.125 ns) decays to two photons and the triplet (ortho-positronium, 142 ns) must decay to three. Positrons are also part of the Earth's radioactivity: ${}^{40}\text{K}$, a principal source of radiogenic heat and the parent of K–Ar dating, decays to ${}^{40}\text{Ar}$ in 10.7% of cases, almost always by electron capture but with a $\beta^+$ branch of about $10^{-3}$%.

**Heavy-element chemistry.** For an inner electron the expansion parameter is $Z\alpha$: 0.58 for gold and mercury. The $1s$ shell contracts (by 12% in the hydrogen-like estimate (8.8); the heuristic "mass increase" $\gamma_v=(1-(Z\alpha)^2)^{-1/2}=1.22$ gives more), and because all $s$ orbitals must stay orthogonal to it and all have density at the nucleus, the valence $6s$ contracts too, by 15–20% in Dirac–Fock calculations, and is stabilised. The better-screened $5d$ expands and is destabilised. Consequences:

- *Colour of gold.* The absorption edge of gold is the $5d\to6s$ interband threshold near 2.4 eV, in the blue, so gold reflects red and yellow. Silver's corresponding edge is near 4 eV, in the ultraviolet. A calculation by Romaniello and de Boeij (2005) puts the onset for gold at about 1.9 eV with relativity and 3.5 eV without: non-relativistic gold would be silver-coloured.
- *Liquid mercury.* The stabilised, filled $6s^2$ shell of mercury binds weakly to its neighbours. Monte Carlo simulations by Calvo and co-workers (2013) give a melting point of about 250 K with relativity and 355 K without; the measured value is 234 K.
- *The lead–acid battery.* Of the 2.1 V of a lead–acid cell, 1.7–1.8 V is attributed to relativistic effects, mostly in $\text{PbO}_2$ (Ahuja et al. 2011). The tin analogue does not work.

**Core-level spectroscopy.** Spin–orbit splitting of inner shells is the fine structure (8.6) at large $Z_{\rm eff}$ and is used as a fingerprint. X-ray photoelectron spectra show every $p$, $d$, $f$ core level as a doublet with intensity ratio $(2j_>+1)/(2j_<+1)$: the Au $4f_{7/2}$ and $4f_{5/2}$ lines at 84.0 and 87.7 eV, in ratio 4:3, are the usual calibration. The K$\alpha_1$/K$\alpha_2$ doublet of Worked example 2, intensity ratio 2:1, is what an X-ray diffractometer and an electron microprobe work with, and Moseley's law is the Bohr term of (8.7) with screening. For hydrogen-like uranium the Dirac binding energy of $1s$ is 132.3 keV for a point nucleus, and the measured Lamb shift, 460.2(4.6) eV (Gumberidze et al. 2005), tests QED at $Z\alpha=0.67$. The Lamb shift here means the whole departure from the point-nucleus Dirac energy; about 40% of it is the effect of the nuclear size (Problem 12).

**The bound-electron g-factor.** Equation (8.9) is tested in Penning traps holding a single hydrogen-like ion. For ${}^{118}\text{Sn}^{49+}$, $Z\alpha=0.365$ and (8.9) gives $g=1.908\,08$; the measured value is $1.910\,562\,059(1)$ (Morgner et al. 2023). The difference, $0.002\,48$, is the QED correction, close to the free-electron $\alpha/\pi=0.002\,32$. The binding correction $g-2=-0.092$ is forty times larger and is given by the Dirac equation alone.

**Dirac materials.** Klein tunnelling in graphene was demonstrated in 2009 by Young and Kim, through the half-period shift of Fabry–Pérot fringes in a gated p–n–p junction at small magnetic field, the signature of perfect transmission at normal incidence, and by Stander, Huard and Goldhaber-Gordon in junction resistances. The Schwinger mechanism (9.5) has an analogue there as well: pair creation of electrons and holes at high bias in graphene transistors was reported in 2023 (Schmitt et al.).

**Analogue simulation.** A single trapped ${}^{40}\text{Ca}^+$ ion, with two internal levels as the spinor and its motion as $x$, was made to obey (9.1) with tunable $m$ and $c$; zitterbewegung and its disappearance for positive-energy packets were observed (Gerritsma et al. 2010). Photonic and acoustic lattices do the same through the coupled-mode analogy of the Bridge section.

**Geophysical instruments.** Electron-spin magnetometers and electron-paramagnetic-resonance dating both rest on $g\approx2$. A free electron spin resonates at $g\mu_BB/h=28.02$ GHz/T, which is 1.4 MHz in an Earth's field of 50 $\mu$T. An Overhauser magnetometer saturates the electron resonance of a dissolved free radical to polarise the protons of the solvent, whose precession it then counts. In the nitroxide radicals actually used, the unpaired electron is coupled to the nitrogen nucleus by a hyperfine interaction equivalent to about 1.5 mT, far larger than the Earth's field, so the transition that is pumped lies at tens of MHz and depends only weakly on the field. In EPR dating of quartz and tooth enamel, radiation-induced centres are identified by the small departures of their $g$ from 2.0023, which are caused by the spin–orbit term of (7.8).

## Computational lab

Run from the repository root, for example `.venv/bin/python modules/18-relativistic-qm/code/01_gamma_matrices_and_lorentz.py`. Each script asserts its results against the analytic formulas of the text.

**`01_gamma_matrices_and_lorentz.py`** builds the gamma matrices in the Dirac, Weyl and Majorana bases and checks the Clifford algebra, every identity in (4.8) and (4.9), the Lorentz algebra (2.2)–(2.5) in the vector and spinor representations, the covariance condition (5.2) for a random finite transformation, the spinors (6.2)–(6.4), the Gordon identity (7.4), and the C, P, T properties of section 10, including the signs in its table of bilinears. It also extracts the Wigner rotation left by two perpendicular boosts and the chirality content of a helicity eigenstate.

![Wigner rotation from two perpendicular boosts](figures/wigner_rotation.png)

*A boost of rapidity $\zeta$ along $x$ followed by an equal one along $y$ is a single boost times a rotation about $z$ by $\theta_W=2\arctan[\tanh^2(\zeta/2)]$. For small speeds $\theta_W\approx v^2/2$: the Thomas factor.*

![Chirality content of a positive-helicity spinor](figures/helicity_chirality.png)

*Equation (6.6). At rest the two chiralities are equally present; at $p=10m$ the left-handed weight is $2.5\times10^{-3}$.*

Try: change the basis in which the Lorentz checks are run and confirm nothing changes; compose a boost and a rotation in both orders; verify $\tan(\theta_W/2)=\tanh(\zeta_1/2)\tanh(\zeta_2/2)$ for unequal rapidities.

**`02_dirac_hydrogen_and_heavy_atoms.py`** expands (8.6) symbolically to order $(Z\alpha)^6$, solves the radial equations (8.3) for $Z=80$ by two-sided shooting without using the formula and recovers it to $10^{-13}m$, evaluates the ground-state quantities of (8.8) and (8.9) by quadrature, and compares the K$\alpha$ doublet of seventeen elements with theory.

![Dirac fine structure, the K-alpha doublet and relativistic contraction](figures/dirac_hydrogen_heavy_atoms.png)

*Left: the $n=2$ and $n=3$ levels of hydrogen relative to the Bohr energies; levels of equal $j$ coincide. Centre: measured K$\alpha_1-$K$\alpha_2$ splittings against the lowest-order formula and the exact Dirac difference, both with $Z_{\rm eff}=Z-3.5$. Right: radial density of the $1s$ state of $\text{Hg}^{79+}$; dotted lines mark $\langle r\rangle$.*

Try: replace the point nucleus by a uniformly charged sphere of radius $1.2A^{1/3}$ fm and find the shift of $1s$ for $Z=80$ (Problem 12); push $Z$ towards 137 and watch the shooting solution for $\kappa=-1$.

**`03_klein_tunnelling.py`** integrates the stationary equation (9.1) across an arbitrary potential, identifying outgoing waves by the sign of the current (9.3), and checks the sharp step (9.2), the Sauter step (9.4), the uniform field (9.5), and the graphene formulas (9.7) and (9.8).

![Klein step, uniform field and graphene barrier](figures/klein_tunnelling.png)

*Left: reflection and transmission of an electron with $E=2m$ at a sharp step; beyond $V_0=E+m$ the transmission rises towards $2p/(E+p)=0.93$. Centre: transmission through a uniform field against $\exp(-\pi m^2/e\mathcal E)$. Right: angular transmission in graphene for the barriers of Katsnelson et al. and for a smooth p–n junction.*

Try: add a mass (gap) to the graphene problem and watch $T(0)$ fall (Problem 11); build a double barrier and find the resonances.

**`04_zitterbewegung_and_causality.py`** evolves wave packets of (9.1) exactly in momentum space. It compares $\langle x\rangle_t$ with (9.11), shows that projecting onto positive energies removes the oscillation, and tests causality.

![Zitterbewegung and causality](figures/zitterbewegung_causality.png)

*Left: a packet at rest with spinor $(1,i)/\sqrt2$ oscillates between 0 and $-1/m$ with period $\pi/m$; a narrow packet dephases. Centre: a packet with $k_0=m$ and spinor $(1,0)$ drifts at $km/E^2=0.5$ with a superposed tremble, while its positive-energy projection moves at the group velocity 0.706 with none. Right: an initial state supported in $\lvert x\rvert<2/m$ after $t=6/m$. The Dirac solution vanishes outside the light cone (to $10^{-26}$ in the computation); the solution of $i\partial_t\phi=\sqrt{p^2+m^2}\,\phi$ does not.*

Try: project the compactly supported initial spinor onto positive energies and plot its tails (they decay as $e^{-2m\lvert x\rvert}$ in density); add a potential step by split-step evolution and watch a packet partly Klein-tunnel (Problem 13).

## Common pitfalls

- **Treating $\psi^\dagger\psi$ as a scalar.** It is the time component of a four-vector. The scalar is $\bar\psi\psi$, and $\bar uu=2m$ while $u^\dagger u=2E$.
- **Confusing helicity and chirality.** Helicity is conserved and frame dependent; chirality is frame independent and not conserved. They agree only for $m=0$. "Left-handed electron" in a weak-interaction context means chirality.
- **Thinking the gamma matrices transform.** They are fixed numbers. The identity (5.2) says a transformation of the spinor index is equivalent to one of the vector index.
- **Expecting $\Lambda_{1/2}$ to be unitary.** Boosts are represented by non-unitary matrices on spinor components. Unitarity lives in the infinite-dimensional representation on states.
- **Reading the four components as a four-vector, or as "spin up, spin down, and two for the positron".** In a general frame and basis all four components are involved in every solution; the split into electron and positron is by the sign of the frequency, not by component.
- **Taking zitterbewegung literally.** It is interference between positive- and negative-energy components of a state that no physical electron is in.
- **Believing the Klein paradox is paradoxical in field theory, or that it is easily produced.** It requires a rise of $2m$ over a Compton wavelength. For atomic and laboratory fields the transmission is $e^{-\pi\mathcal E_c/\mathcal E}$.
- **Forgetting that natural-unit formulas hide $\hbar$ and $c$.** $1/m$ is a length *and* a time; restore factors by dimensions before inserting SI numbers, and use Heaviside–Lorentz $e=\sqrt{4\pi\alpha}$, not the Gaussian $e=\sqrt\alpha$.
- **Using $(Z\alpha)^4$ fine structure for heavy atoms.** At $Z=92$ it is wrong by a quarter; use (8.6).

## Summary

| Equation | Meaning |
|---|---|
| $\hbar c=197.327$ MeV fm | the one conversion factor of natural units (1.1) |
| $[J^i,J^j]=i\epsilon^{ijk}J^k$, $[J^i,K^j]=i\epsilon^{ijk}K^k$, $[K^i,K^j]=-i\epsilon^{ijk}J^k$ | Lorentz algebra; boosts do not commute (2.3) |
| $\mathbf N_\pm=\tfrac12(\mathbf J\pm i\mathbf K)$ | two commuting su(2): fields are labelled $(n_+,n_-)$ (2.5) |
| $P^2=m^2$, $W^2=-m^2s(s+1)$ | a particle is a mass and a spin (2.8); massless: helicity |
| $(\partial^2+m^2)\phi=0$, $j^\mu=i(\phi^*\partial^\mu\phi-\phi\partial^\mu\phi^*)$ | Klein–Gordon equation; its density is not positive (3.1), (3.2) |
| $(i\gamma^\mu\partial_\mu-m)\psi=0$, $\{\gamma^\mu,\gamma^\nu\}=2\eta^{\mu\nu}$ | Dirac equation and Clifford algebra (4.5) |
| $j^\mu=\bar\psi\gamma^\mu\psi$ | conserved current with positive density (4.6) |
| $\Lambda_{1/2}^{-1}\gamma^\mu\Lambda_{1/2}=\Lambda^\mu{}_\nu\gamma^\nu$, $S^{\mu\nu}=\tfrac i4[\gamma^\mu,\gamma^\nu]$ | how spinors transform (5.2), (5.3) |
| $\sum_su\bar u=\not{p}+m$, $\sum_sv\bar v=\not{p}-m$ | spin sums (6.4) |
| $w_L=(E-p)/2E$ | wrong-chirality weight of a helicity state (6.6) |
| $\boldsymbol\mu=g(q/2m)\mathbf S$, $g=2$ | magnetic moment from minimal coupling (7.3) |
| $H=m+\frac{p^2}{2m}+V-\frac{p^4}{8m^3}+\frac{V'}{2m^2r}\mathbf L\cdot\mathbf S+\frac{\nabla^2V}{8m^2}$ | Foldy–Wouthuysen Hamiltonian: fine structure (7.8) |
| $E_{nj}=m[1+(Z\alpha)^2/(n-\delta_j)^2]^{-1/2}$ | exact Dirac levels of a Coulomb field (8.6) |
| $T=4\varrho/(1+\varrho)^2\to2p/(E+p)$ | Klein step: no confinement by a high wall (9.2) |
| $T=\exp(-\pi m^2/e\mathcal E)$ | tunnelling across the gap $2m$; critical field $m^2/e$ (9.5) |
| $\mathbf x(t)=\mathbf x(0)+\mathbf pH^{-1}t+\text{oscillation at }2E$ | zitterbewegung: interference of $\pm E$ (9.10) |
| $\psi_P=\gamma^0\psi(t,-\mathbf x)$, $\psi_C=-i\gamma^2\psi^*$, $\psi_T=\gamma^1\gamma^3\psi^*(-t,\mathbf x)$ | discrete symmetries (10.1)–(10.3) |

## Further reading

Textbooks:

- M. E. Peskin and D. V. Schroeder, *An Introduction to Quantum Field Theory* (1995), chapter 3. The conventions of this module; sections 3.1–3.4 and 3.6.
- S. Weinberg, *The Quantum Theory of Fields*, vol. 1 (1995), chapter 1 (history), chapter 2 (Poincaré group, Wigner's classification, little groups) and chapter 5 (how fields, the Dirac field included, are built from these representations).
- J. D. Bjorken and S. D. Drell, *Relativistic Quantum Mechanics* (1964), chapters 1–5. The Foldy–Wouthuysen transformation (chapter 4), hydrogen, hole theory. Metric as here; their $e$ is the charge.
- J. J. Sakurai, *Advanced Quantum Mechanics* (1967), chapter 3. The hydrogen atom, zitterbewegung and the Klein paradox in detail.
- B. Thaller, *The Dirac Equation* (Springer, 1992). The mathematically careful treatment of localisation, the Foldy–Wouthuysen transformation and Klein's paradox.
- M. D. Schwartz, *Quantum Field Theory and the Standard Model* (2014), chapters 8, 10 and 11.

Papers:

- P. A. M. Dirac, "The quantum theory of the electron", *Proc. R. Soc. A* **117**, 610 (1928); "A theory of electrons and protons", *Proc. R. Soc. A* **126**, 360 (1930).
- E. P. Wigner, "On unitary representations of the inhomogeneous Lorentz group", *Ann. Math.* **40**, 149 (1939).
- C. D. Anderson, "The positive electron", *Phys. Rev.* **43**, 491 (1933).
- O. Klein, *Z. Phys.* **53**, 157 (1929); F. Sauter, *Z. Phys.* **69**, 742 (1931) and **73**, 547 (1932); J. Schwinger, *Phys. Rev.* **82**, 664 (1951).
- L. L. Foldy and S. A. Wouthuysen, *Phys. Rev.* **78**, 29 (1950); T. D. Newton and E. P. Wigner, *Rev. Mod. Phys.* **21**, 400 (1949).
- G. Breit, "The magnetic moment of the electron", *Nature* **122**, 649 (1928); J. Morgner et al., "Stringent test of QED with hydrogen-like tin", *Nature* **622**, 53 (2023).
- G. C. Hegerfeldt, *Phys. Rev. D* **10**, 3320 (1974).
- A. Calogeracos and N. Dombey, "History and physics of the Klein paradox", *Contemp. Phys.* **40**, 313 (1999).
- M. I. Katsnelson, K. S. Novoselov and A. K. Geim, "Chiral tunnelling and the Klein paradox in graphene", *Nature Phys.* **2**, 620 (2006), arXiv:cond-mat/0604323; V. V. Cheianov and V. I. Fal'ko, *Phys. Rev. B* **74**, 041403 (2006); A. F. Young and P. Kim, *Nature Phys.* **5**, 222 (2009); N. Stander, B. Huard and D. Goldhaber-Gordon, *Phys. Rev. Lett.* **102**, 026807 (2009); A. Schmitt et al., "Mesoscopic Klein–Schwinger effect in graphene", *Nature Phys.* **19**, 830 (2023), arXiv:2207.13400.
- R. Gerritsma et al., "Quantum simulation of the Dirac equation", *Nature* **463**, 68 (2010), arXiv:0909.0674.
- P. Pyykkö and J.-P. Desclaux, "Relativity and the periodic system of elements", *Acc. Chem. Res.* **12**, 276 (1979); P. Pyykkö, "Relativistic effects in structural chemistry", *Chem. Rev.* **88**, 563 (1988).
- P. Romaniello and P. L. de Boeij, *J. Chem. Phys.* **122**, 164303 (2005); F. Calvo, E. Pahl, M. Wormit and P. Schwerdtfeger, *Angew. Chem. Int. Ed.* **52**, 7583 (2013); R. Ahuja et al., "Relativity and the lead-acid battery", *Phys. Rev. Lett.* **106**, 018301 (2011), arXiv:1008.4872.
- A. Gumberidze et al., *Phys. Rev. Lett.* **94**, 223001 (2005).
- E. Majorana, *Nuovo Cimento* **14**, 171 (1937); KamLAND-Zen Collaboration, "Search for Majorana neutrinos with the complete KamLAND-Zen dataset", *Phys. Rev. Lett.* **135**, 262501 (2025), arXiv:2406.11438.
- X. Fan, T. G. Myers, B. A. D. Sukra and G. Gabrielse, "Measurement of the electron magnetic moment", *Phys. Rev. Lett.* **130**, 071801 (2023), arXiv:2209.13084.
- J. W. Yoon et al., "Realization of laser intensity over $10^{23}\ \text{W/cm}^2$", *Optica* **8**, 630 (2021). The intensity inferred, not directly measured, for harmonics focused by a plasma mirror: R. Timmis et al., *Nature* (2026), doi:10.1038/s41586-026-10400-2.
