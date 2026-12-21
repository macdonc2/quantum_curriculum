# Module 00: Orientation and mathematical toolkit

## Overview

Quantum mechanics is a linear wave theory, and almost all of its mathematics is already in a geophysicist's hands: function spaces with inner products, self-adjoint operators and their eigenfunction expansions, Fourier analysis, Green's functions, asymptotic evaluation of oscillatory integrals. This module restates that mathematics in the language the rest of the curriculum uses (Hilbert space, Dirac notation, operators and commutators, tensor products) and fixes the conventions for Fourier transforms and Gaussian integrals. Nothing here is a postulate of quantum mechanics; the physics starts in [Module 01](../01-origins-and-wave-mechanics/README.md) and the postulates are stated in [Module 02](../02-formalism/README.md). When those modules arrive, the only new things should be the physical ones.

The module also settles a prior question: for which systems is all this needed? Three order-of-magnitude tests (action against $\hbar$, thermal de Broglie wavelength against particle spacing, level spacing against $k_BT$) decide whether a system behaves quantum mechanically. They explain why the conduction electrons of the Earth's core are a quantum gas, while the Earth's normal modes, which are quantum harmonic oscillators in the strict sense, hold about $10^{17}$ quanta each and are classical to absurd precision.

Finally, the module contains the dictionary between geophysical wave physics and quantum mechanics that later modules refer back to, with a column saying where each correspondence fails. The failures are few and specific, and they are where the new physics lives.

**Prerequisites.** None within the curriculum. Assumed background: linear algebra, PDEs and eigenfunction expansions, Fourier analysis, complex analysis and contour integration, elementary statistical mechanics (Boltzmann factor, equipartition).

**Learning objectives.** After this module you will be able to:

- translate any expression between Dirac, function-space and matrix notation, including for continuous bases;
- decide whether a differential operator with given boundary conditions is self-adjoint, and say why that is stronger than symmetric;
- use delta-normalised states correctly and convert sums over box-quantised states into integrals;
- compute with projectors, functions of operators and operator exponentials, and apply the Hadamard lemma and the Baker–Campbell–Hausdorff formula;
- explain why $[\hat x,\hat p]=i\hbar$ cannot hold for finite matrices, and how grid discretisations behave in spite of that;
- construct tensor-product spaces and operators, and distinguish product vectors from non-product ones;
- evaluate Gaussian integrals with real, complex and purely imaginary (Fresnel) exponents, in one and many dimensions;
- estimate, for a real system, whether quantum mechanics is needed, and move fluently between J, eV, K, Hz and atomic units.

## Bridge from wave physics

"Exact" in the third column means the mathematics is the same equation or theorem; it does not mean the physical interpretation carries over.

| Geophysics / classical waves | Quantum mechanics | Status, and where the correspondence fails |
|---|---|---|
| Displacement field $\mathbf{u}(\mathbf{x},t)$, acoustic pressure $P(\mathbf{x},t)$ | Wavefunction $\psi(\mathbf{x},t)$ | Analogy. $\psi$ is intrinsically complex, is not itself measurable, and $\lvert\psi\rvert^2$ is a probability density. For $N$ particles $\psi$ is a function on $3N$-dimensional configuration space, not a field in physical space. |
| Wave equation: second order in time, real | Schrödinger equation: first order in time, complex | Analogy. Free-space dispersion is $\omega\propto k^2$ and one initial condition suffices. The exact counterpart is the paraxial (parabolic) wave equation; see [Module 01](../01-origins-and-wave-mechanics/README.md). |
| Density-weighted inner product of displacement fields; mode orthogonality | Inner product $\langle\phi\vert\psi\rangle$ on Hilbert space | Exact mathematics. In quantum mechanics the norm is fixed to 1, the overall phase is unobservable, and $\lvert\langle\phi\vert\psi\rangle\rvert^2$ is a probability. |
| Normal modes and eigenfrequencies, $\mathcal{L}\mathbf{s}_k=\rho\,\omega_k^2\mathbf{s}_k$ | Stationary states and energies, $\hat H\lvert n\rangle=E_n\lvert n\rangle$ | Exact mathematics. The eigenvalue is $\omega^2$ classically and $E=\hbar\omega$ quantum mechanically, so each quantum mode has one time dependence $e^{-iEt/\hbar}$, not a $\pm\omega$ pair. A measurement of energy returns one eigenvalue, at random. |
| Normal-mode sum for the Green's function, $\sum_k \mathbf{s}_k\mathbf{s}_k^*/(\omega_k^2-\omega^2)$ | Resolvent $(E-\hat H)^{-1}=\sum_n\lvert n\rangle\langle n\rvert/(E-E_n)$ | Exact. Poles at eigenvalues, branch cuts on continuous spectra, causality fixed by the side on which poles are passed (Section 5.3). |
| Boundary conditions (free surface, welded contacts, radiation condition) as part of the operator | Domain of a self-adjoint operator | Exact. Different boundary conditions give different operators with different spectra (Section 2.2). |
| Fourier pairs $(x,k)$ and $(t,\omega)$; bandwidth theorem $\Delta x\,\Delta k\ge\tfrac12$ | Position and momentum representations; $\Delta x\,\Delta p\ge\hbar/2$ | Exact mathematics, with $p=\hbar k$. The quantum spreads are statistics of measurement outcomes on identically prepared systems. Time is not an operator, so the energy–time relation has a different status ([Module 02](../02-formalism/README.md)). |
| Dispersion relation $\omega(\mathbf{k})$, group velocity $\partial\omega/\partial\mathbf{k}$ | $E(\mathbf{p})$, velocity $\partial E/\partial\mathbf{p}$ | Exact. |
| Ray theory, eikonal equation, travel time $T(\mathbf{x})$, Fermat's principle | WKB, Hamilton–Jacobi equation, action $S(\mathbf{x})$, least action | Exact mathematics, with $\hbar$ in the role of $1/\omega$ ([Module 07](../07-approximation-methods/README.md), [Module 12](../12-path-integrals/README.md)). But $\hbar$ is a constant of nature: the short-wave limit is reached by increasing mass, energy or size, not by turning up a frequency. |
| Evanescent waves; tunnelling through a thin high-velocity layer | Quantum tunnelling | Exact for one particle. Detection is all-or-nothing: the transmitted fraction is a probability, not a partial particle. |
| Born approximation, Lippmann–Schwinger equation, scattering series in imaging | The same, for potential scattering ([Module 09](../09-scattering-theory/README.md)) | Exact for one particle. Cross-sections count discrete events; identical particles add exchange terms with no classical counterpart ([Module 11](../11-identical-particles/README.md)). |
| Reflection and transmission coefficients, propagator (Thomson–Haskell) matrices, energy-flux conservation | Transfer and scattering matrices, probability current, unitarity ([Module 03](../03-one-dimensional-systems/README.md)) | Exact. |
| Spherical harmonics; mode labels $n,\ell,m$; splitting of the $2\ell+1$ multiplet by rotation and ellipticity | Angular-momentum eigenstates; Zeeman effect and fine structure ([Module 05](../05-angular-momentum-and-spin/README.md), [Module 06](../06-central-potentials-hydrogen/README.md)) | Exact group theory (degenerate perturbation theory under SO(3)). Spin-½ has no counterpart among scalar, vector or tensor fields: it changes sign under a $2\pi$ rotation. |
| Polarisation (P, SV, SH); shear-wave splitting in anisotropic media | Two-level systems; spin precession | Exact for the polarisation of a single photon or a classical beam. Fails for measurement: a single quantum gives one of two outcomes, never a partial projection. |
| Periodic layering, Floquet–Bloch waves, stop bands | Bloch bands in crystals ([Module 03](../03-one-dimensional-systems/README.md)) | Exact. |
| Split-step Fourier and phase-screen migration | Split-operator (Trotter) propagation (Section 5.7) | Exact. The same algorithm in both fields; the split-step Fourier idea dates from work on the parabolic wave equation in the 1970s (Applications). |
| Attenuation, $Q$, complex frequencies of leaky modes | Resonances, decay widths $\Gamma$, open systems ([Module 09](../09-scattering-theory/README.md), [Module 14](../14-open-systems-decoherence/README.md)) | Analogy, with $Q=\omega_0/\Delta\omega=E_0/\Gamma$ for a resonance of transition energy $E_0=\hbar\omega_0$ and width $\Gamma$. Quantum damping is always accompanied by noise, and admissible damping laws are restricted (complete positivity). |
| Linear superposition of fields | Superposition principle | Exact for one particle. For composite systems the superposition is of joint configurations, which produces entanglement ([Module 13](../13-density-matrices-entanglement/README.md)). |
| Two coupled subsystems: state spaces add (direct sum) | Two subsystems: state spaces multiply (tensor product, Section 6) | Fails. This is the largest structural difference between classical wave physics and quantum mechanics. |
| Gaussian statistics, covariance matrices and ensemble averages in inverse theory | Gaussian integrals, Wick's theorem (Section 7.3); density matrices ([Module 13](../13-density-matrices-entanglement/README.md)) | Exact mathematics for Gaussian integrals. Quantum probabilities come from squared amplitudes, so alternatives interfere; no ensemble of locally defined classical variables reproduces the correlations of entangled states (Bell's theorem, [Module 13](../13-density-matrices-entanglement/README.md)). |
| A seismometer records the field without altering it | Measurement returns an eigenvalue and changes the state; incompatible observables | Fails. No classical counterpart ([Module 02](../02-formalism/README.md), [Module 29](../29-foundations-interpretations/README.md)). |
| Elastic normal modes of a solid | Phonons: the same modes, with energy in units of $\hbar\omega$ ([Module 04](../04-harmonic-oscillator/README.md), [Module 19](../19-free-quantum-fields/README.md)) | Identity, not analogy. Seismic normal modes are quantum oscillators in states with $\sim10^{17}$ quanta (Worked example 1). |

The outright failures are few: the interpretation of the wave amplitude, measurement, and composite systems (including identical particles). Everything else is mathematics you can reuse.

## 1. How to use this curriculum

**Structure.** Each module has lecture notes (this file), a problem set, full solutions, and two to four scripts that check their own output against analytic results. Read the notes with pen and paper, reproduce the worked examples, run and modify the scripts, then do the problems before reading the solutions. The syllabus and suggested routes are in the [index](../index.md); units, signs and symbols are on the [notation page](../notation.md).

**Symbols.** Every displayed equation that introduces a symbol is followed by a **Symbols** block giving meaning and units. Units are SI through Module 17; from Module 18 on, natural units are used and the Units column gives mass dimension.

**What is new.** Four things in quantum mechanics have no counterpart in classical wave physics:

1. *The state is a ray in a complex Hilbert space.* The wavefunction is not a physical field; its squared modulus gives probabilities (Module 01).
2. *Observables are operators, and they need not commute.* The outcome of a measurement is an eigenvalue; which one is random (Module 02).
3. *Composite systems are described by tensor products.* This is the origin of entanglement (Section 6 here; Modules 13 and 15).
4. *Identical particles are indistinguishable in a way that constrains the state space* (Module 11).

Everything else (eigenfunction expansions, scattering theory, asymptotics, perturbation theory, Green's functions) is technique you already own.

**Level.** Derivations are given in full when the result is used later. Functional-analytic rigour is not attempted, but the notes say where the informal treatment hides a real subtlety, because those are the places where intuition from finite matrices misleads.

## 2. Hilbert space as the function space you already use

### 2.1 Definition and the familiar examples

A Hilbert space $\mathcal{H}$ is a complex vector space with an inner product that is complete in the norm the inner product defines. For square-integrable functions on an interval, with a positive weight $w$,

$$
\langle f, g\rangle = \int_a^b f^*(x)\,g(x)\,w(x)\,dx, \qquad \lVert f\rVert = \sqrt{\langle f,f\rangle}. \tag{2.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $f, g$ | elements of the function space $L^2([a,b];w)$ | depends on context; for wavefunctions $\text{m}^{-1/2}$ in one dimension |
| $w(x)$ | weight function, $w>0$; $w=1$ for quantum wavefunctions in Cartesian coordinates | such that $\langle f,f\rangle$ has the intended units |
| $f^*$ | complex conjugate of $f$ | |
| $\lVert f\rVert$ | norm of $f$ | |

The inner product is **antilinear in its first argument and linear in its second**: $\langle cf,g\rangle=c^*\langle f,g\rangle$ and $\langle f,cg\rangle=c\langle f,g\rangle$. This is the physics convention; most mathematics texts use the opposite. Conjugate symmetry $\langle f,g\rangle=\langle g,f\rangle^*$ and positivity $\langle f,f\rangle\ge0$ (zero only for $f=0$) complete the definition. The Cauchy–Schwarz inequality $\lvert\langle f,g\rangle\rvert\le\lVert f\rVert\,\lVert g\rVert$ follows and will be the basis of the uncertainty relations in Module 02.

You have used three Hilbert spaces for years:

- $\mathbb{C}^N$ with $\langle u,v\rangle=\sum_j u_j^*v_j$: data vectors, model vectors, discretised fields.
- $\ell^2$, the square-summable sequences: the coefficients of a modal or Fourier-series expansion.
- $L^2$ with a weight: the setting of Sturm–Liouville theory. For the normal modes of the Earth the natural inner product of two displacement fields is weighted by density:

$$
\langle \mathbf{s},\mathbf{s}'\rangle_\rho=\int_V \rho(\mathbf{x})\,\mathbf{s}^*(\mathbf{x})\cdot\mathbf{s}'(\mathbf{x})\,d^3x , \tag{2.2}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\mathbf{s},\mathbf{s}'$ | displacement fields or eigenfunctions | m ($\text{kg}^{-1/2}$ for eigenfunctions normalised to unit inner product) |
| $\rho(\mathbf{x})$ | mass density | $\text{kg m}^{-3}$ |
| $V$ | volume of the Earth model | $\text{m}^3$ |

The statement that modes with different eigenfrequencies are orthogonal in this inner product is the statement that the operator $\rho^{-1}\mathcal{L}$ (elastic restoring force per unit mass, with the free-surface and continuity conditions) is self-adjoint with respect to it.

Completeness of the space (every Cauchy sequence converges to an element of the space) is what makes infinite expansions legitimate. The Riesz–Fischer theorem says that every separable infinite-dimensional Hilbert space is isomorphic to $\ell^2$; choosing an orthonormal basis *is* that isomorphism. So $L^2(\mathbb{R})$ and the space of coefficient sequences are the same space in different coordinates: a function is equivalent to its modal coefficients.

Quantum mechanics uses the weight $w=1$ and, for one particle in $d$ dimensions, the space $L^2(\mathbb{R}^d)$.

### 2.2 Symmetric is not the same as self-adjoint

The adjoint $\hat A^\dagger$ of an operator $\hat A$ is defined by

$$
\langle f,\hat A g\rangle=\langle\hat A^\dagger f,g\rangle \quad\text{for all } g \text{ in the domain of } \hat A .
$$

**Symbols**

- $\hat A$: a linear operator, defined on a domain $D(\hat A)\subseteq\mathcal{H}$ (units of the quantity it represents).
- $\hat A^\dagger$: its adjoint, defined on the set $D(\hat A^\dagger)$ of all $f$ for which such a vector $\hat A^\dagger f$ exists.

For matrices the adjoint is the conjugate transpose. For differential operators the domain matters, as normal-mode theory has already taught you: the operator is the differential expression *together with boundary conditions*. An operator is **symmetric** (physicists say Hermitian) if $\langle f,\hat Ag\rangle=\langle\hat Af,g\rangle$ for all $f,g$ in $D(\hat A)$. It is **self-adjoint** if in addition $D(\hat A^\dagger)=D(\hat A)$. Only self-adjoint operators are guaranteed a real spectrum with a complete set of (possibly generalised) eigenfunctions, and only they generate unitary evolution.

The cleanest example is the differential expression $-i\hbar\,d/dx$ on an interval $[0,L]$. Integrating by parts,

$$
\langle f,-i\hbar g'\rangle-\langle -i\hbar f',g\rangle=-i\hbar\Big[f^*(x)\,g(x)\Big]_0^L . \tag{2.3}
$$

**Symbols**

- $f,g$: differentiable square-integrable functions on $[0,L]$ ($\text{m}^{-1/2}$).
- $L$: length of the interval (m).

Three choices of domain give three different outcomes.

1. *Dirichlet at both ends*, $g(0)=g(L)=0$. The boundary term vanishes for any $f$ whatsoever, so the adjoint acts on functions with no boundary condition at all: $D(\hat A^\dagger)\supsetneq D(\hat A)$. The operator is symmetric but not self-adjoint. The symptom is immediate: its would-be eigenfunctions $e^{ikx}$ never satisfy the boundary conditions. There is no momentum observable of this kind for a particle in a hard-walled box, even though the kinetic energy $-(\hbar^2/2m)\,d^2/dx^2$ with the same Dirichlet conditions is self-adjoint.
2. *Twisted periodic*, $g(L)=e^{i\theta}g(0)$ with fixed real $\theta$. The boundary term vanishes exactly when $f$ obeys the same condition, so the domains agree and the operator is self-adjoint. Its eigenfunctions are $e^{ip_nx/\hbar}/\sqrt L$ with $p_n=\hbar(2\pi n+\theta)/L$. There is a one-parameter family of self-adjoint momentum operators on an interval, with different spectra. The parameter is physical: on a ring it is the Aharonov–Bohm phase of an enclosed magnetic flux (Module 12), and in a crystal it is the Bloch phase (Module 03).
3. *Half-line* $[0,\infty)$. No boundary condition at $x=0$ makes the domains agree; $-i\hbar\,d/dx$ has no self-adjoint version there. A particle confined to a half-line has no momentum observable.

Problem 3 uses the same idea to dissolve an apparent paradox for the particle in a box. The general theory (deficiency indices, self-adjoint extensions) is in Bonneau, Faraut and Valent (2001) and Gieres (2000).

### 2.3 What is physically new

The mathematics above is unchanged from classical eigenfunction theory. Three things are different in the use made of it.

First, the scalars are essentially complex. In seismology a complex field is bookkeeping for a real one; in quantum mechanics there is no real field behind $\psi$. Second, a physical state is a *ray*: $\psi$ and $e^{i\alpha}\psi$ describe the same state, and $\lVert\psi\rVert=1$ is imposed because $\lvert\psi\rvert^2$ is a probability density. The amplitude of a seismic mode is measurable; the "amplitude" of a state vector is not. Third, the overlap $\lvert\langle\phi,\psi\rangle\rvert^2$ of two normalised vectors is the probability that a system prepared in $\psi$ passes a test for being in $\phi$ (Module 02). Orthogonal states are perfectly distinguishable; non-orthogonal ones are not, a fact that underlies quantum cryptography (Module 15).

## 3. Dirac notation

Dirac notation is a coordinate-free way of writing the linear algebra of Section 2, designed so that the most common manipulation, inserting a complete set of states, is automatic.

A vector in $\mathcal{H}$ is written as a **ket** $\lvert\psi\rangle$. The label inside is only a name: $\lvert\psi\rangle$, $\lvert n\rangle$, $\lvert x\rangle$, $\lvert{\uparrow}\rangle$, $\lvert\text{0S2}\rangle$. To each ket corresponds a **bra** $\langle\psi\rvert$, the linear functional that maps a ket $\lvert\phi\rangle$ to the number $\langle\psi\vert\phi\rangle$, the inner product (2.1) of $\psi$ with $\phi$. (That every continuous linear functional on $\mathcal{H}$ arises this way is the Riesz representation theorem.) The correspondence is antilinear: the bra of $c\lvert\psi\rangle$ is $c^*\langle\psi\rvert$. The symbol $\lvert\phi\rangle\langle\psi\rvert$ is an operator, the **outer product**: acting on $\lvert\chi\rangle$ it gives the ket $\lvert\phi\rangle$ times the number $\langle\psi\vert\chi\rangle$.

The rule for adjoints is: reverse the order of all factors, exchange bras and kets, conjugate numbers, and replace operators by their adjoints. In particular

$$
\langle\phi\rvert\hat A\lvert\psi\rangle^*=\langle\psi\rvert\hat A^\dagger\lvert\phi\rangle . \tag{3.1}
$$

**Symbols**

- $\langle\phi\rvert\hat A\lvert\psi\rangle$: matrix element of $\hat A$ between $\phi$ and $\psi$; the inner product of $\lvert\phi\rangle$ with $\hat A\lvert\psi\rangle$ (units of $\hat A$ for normalised states).

The dictionary between the three notations follows. In the function-space column the system is one particle on a line; in the matrix column an orthonormal basis $\{\lvert n\rangle\}$ has been chosen.

| Object | Dirac | Function space | Matrix |
|---|---|---|---|
| State | $\lvert\psi\rangle$ | $\psi(x)$ | column vector $c_n=\langle n\vert\psi\rangle$ |
| Dual vector | $\langle\psi\rvert$ | $\int dx\,\psi^*(x)\,(\cdot)$ | row vector $c_n^*$ |
| Inner product | $\langle\phi\vert\psi\rangle$ | $\int\phi^*(x)\psi(x)\,dx$ | $\sum_n d_n^*c_n$ with $d_n=\langle n\vert\phi\rangle$ |
| Norm squared | $\langle\psi\vert\psi\rangle$ | $\int\lvert\psi\rvert^2dx$ | $\sum_n\lvert c_n\rvert^2$ |
| Operator acting | $\hat A\lvert\psi\rangle$ | $(\hat A\psi)(x)=\int A(x,x')\psi(x')\,dx'$ | $\sum_m A_{nm}c_m$ |
| Matrix element | $\langle\phi\rvert\hat A\lvert\psi\rangle$ | $\int\phi^*(x)\,(\hat A\psi)(x)\,dx$ | $\sum_{nm}d_n^*A_{nm}c_m$ |
| Operator components | $\langle n\rvert\hat A\lvert m\rangle$ | kernel $A(x,x')=\langle x\rvert\hat A\lvert x'\rangle$ | $A_{nm}$ |
| Adjoint | $\hat A^\dagger$ | kernel $A^*(x',x)$ | conjugate transpose $A^*_{mn}$ |
| Outer product | $\lvert\phi\rangle\langle\psi\rvert$ | kernel $\phi(x)\psi^*(x')$ | $d_nc_m^*$ |
| Projector on a unit vector | $\lvert n\rangle\langle n\rvert$ | kernel $u_n(x)u_n^*(x')$ | 1 at position $(n,n)$, 0 elsewhere |
| Completeness | $\sum_n\lvert n\rangle\langle n\rvert=\mathbb{1}$ | $\sum_nu_n(x)u_n^*(x')=\delta(x-x')$ | identity matrix |
| Expectation value | $\langle\psi\rvert\hat A\lvert\psi\rangle$ | $\int\psi^*\hat A\psi\,dx$ | $c^\dagger Ac$ |
| Eigenvalue equation | $\hat A\lvert a\rangle=a\lvert a\rangle$ | $\hat Au_a(x)=a\,u_a(x)$ | $\sum_mA_{nm}v_m=a\,v_n$ |
| Position-space component | $\langle x\vert\psi\rangle$ | $\psi(x)$ | (continuous index $x$) |
| Momentum-space component | $\langle p\vert\psi\rangle$ | $\tilde\psi(p)$, eq. (7.1) | (continuous index $p$) |

Two rows deserve comment. The wavefunction is the set of *components* of the abstract vector in the position basis, $\psi(x)=\langle x\vert\psi\rangle$, exactly as $c_n=\langle n\vert\psi\rangle$ are its components in a discrete basis. And an operator in the position basis is an integral kernel; for a differential operator it is a derivative of a delta function, for example $\langle x\rvert\hat p\lvert x'\rangle=-i\hbar\,\partial_x\delta(x-x')$.

Dirac notation hides three things, and each will matter at some point:

- The label is not the vector. $\lvert 0\rangle$ is usually a ground state, not the zero vector, and $\lvert{-x}\rangle\neq-\lvert x\rangle$.
- $\langle\phi\rvert\hat A\lvert\psi\rangle$ suggests that $\hat A$ may act to the right or to the left with the same result. That is true for self-adjoint operators on vectors in their domain and can fail otherwise (Section 2.2 and Problem 3).
- Kets such as $\lvert x\rangle$ and $\lvert p\rangle$ look like states but are not elements of $\mathcal{H}$ (Section 4).

## 4. Bases, completeness and continuous spectra

### 4.1 Discrete bases

An orthonormal basis $\{\lvert n\rangle\}$ satisfies

$$
\langle n\vert m\rangle=\delta_{nm},\qquad \sum_n\lvert n\rangle\langle n\rvert=\mathbb{1}. \tag{4.1}
$$

**Symbols**

- $\lvert n\rangle$: basis vectors labelled by an integer or a set of integers (dimensionless, unit norm).
- $\delta_{nm}$: Kronecker delta.

The second relation, the **resolution of the identity** or completeness relation, is the most used identity in quantum mechanics. Applied to a ket it gives the expansion $\lvert\psi\rangle=\sum_n\lvert n\rangle\langle n\vert\psi\rangle$, so the coefficients are $c_n=\langle n\vert\psi\rangle$. Inserted into $\langle\psi\vert\psi\rangle$ it gives Parseval's theorem, $\sum_n\lvert c_n\rvert^2=1$. Inserted between two operators it gives matrix multiplication, $\langle n\rvert\hat A\hat B\lvert m\rangle=\sum_k\langle n\rvert\hat A\lvert k\rangle\langle k\rvert\hat B\lvert m\rangle$. Inserted twice it changes basis: if $\{\lvert a\rangle\}$ is a second orthonormal basis, $\langle a\vert\psi\rangle=\sum_n\langle a\vert n\rangle\langle n\vert\psi\rangle$, and the matrix $U_{an}=\langle a\vert n\rangle$ is unitary.

### 4.2 Position and momentum: continuous bases

The position operator $\hat x$ multiplies a wavefunction by $x$. Its eigenvalue equation $x\,u(x)=x_0\,u(x)$ has no square-integrable solution; the solution is the distribution $\delta(x-x_0)$. One nevertheless introduces kets $\lvert x\rangle$ with

$$
\hat x\lvert x\rangle=x\lvert x\rangle,\qquad\langle x\vert x'\rangle=\delta(x-x'),\qquad\int_{-\infty}^{\infty}dx\,\lvert x\rangle\langle x\rvert=\mathbb{1}. \tag{4.4}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\hat x$ | position operator | m |
| $\lvert x\rangle$ | generalised eigenket of position with eigenvalue $x$ | $\text{m}^{-1/2}$ |
| $\delta(x-x')$ | Dirac delta | $\text{m}^{-1}$ |

Note the units. A delta-normalised ket is not dimensionless: $\lvert x\rangle$ carries $\text{m}^{-1/2}$ so that $dx\,\lvert x\rangle\langle x\rvert$ is dimensionless and $\psi(x)=\langle x\vert\psi\rangle$ has the units $\text{m}^{-1/2}$ required for $\int\lvert\psi\rvert^2dx=1$.

The momentum operator acts as $-i\hbar\,\partial_x$ in the position representation (motivated physically in Module 01; its relation to the canonical commutator is in Section 5.8). Its eigenfunctions are plane waves. Writing $\langle x\vert p\rangle=N e^{ipx/\hbar}$ and demanding $\langle p\vert p'\rangle=\delta(p-p')$ fixes $N$:

$$
\langle p\vert p'\rangle=\int dx\,\langle p\vert x\rangle\langle x\vert p'\rangle=\lvert N\rvert^2\int_{-\infty}^{\infty}e^{i(p'-p)x/\hbar}\,dx=\lvert N\rvert^2\,2\pi\hbar\,\delta(p-p') ,
$$

using $\int e^{iqx/\hbar}dx=2\pi\hbar\,\delta(q)$. Hence

$$
\langle x\vert p\rangle=\frac{1}{\sqrt{2\pi\hbar}}\,e^{ipx/\hbar},\qquad\langle p\vert p'\rangle=\delta(p-p'),\qquad\int_{-\infty}^{\infty}dp\,\lvert p\rangle\langle p\rvert=\mathbb{1}. \tag{4.6}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\lvert p\rangle$ | generalised eigenket of momentum with eigenvalue $p$ | $(\text{kg m s}^{-1})^{-1/2}$ |
| $\langle x\vert p\rangle$ | plane wave: position-space components of $\lvert p\rangle$ | $(\text{J s})^{-1/2}$ |
| $N$ | normalisation constant, chosen real and positive | $(\text{J s})^{-1/2}$ |

The Fourier transform is now seen to be a change of basis. Inserting the position-space identity into $\langle p\vert\psi\rangle$ gives the convention of the [notation page](../notation.md):

$$
\tilde\psi(p)\equiv\langle p\vert\psi\rangle=\int dx\,\langle p\vert x\rangle\langle x\vert\psi\rangle=\frac{1}{\sqrt{2\pi\hbar}}\int_{-\infty}^{\infty}e^{-ipx/\hbar}\,\psi(x)\,dx . \tag{4.7}
$$

**Symbols**

- $\tilde\psi(p)$: momentum-space wavefunction; $\lvert\tilde\psi(p)\rvert^2$ is the probability density for momentum ($(\text{kg m s}^{-1})^{-1/2}$).

The symmetric factor $1/\sqrt{2\pi\hbar}$ is forced by requiring both bases to be delta-normalised in their own variable; it makes the transform unitary, so that $\int\lvert\tilde\psi\rvert^2dp=\int\lvert\psi\rvert^2dx$. In the momentum representation the roles reverse: $\hat p$ multiplies by $p$ and $\hat x$ acts as $+i\hbar\,\partial_p$.

### 4.3 Box normalisation and the continuum limit

Delta-normalised states are the limit of ordinary ones, as the continuous spectrum of body waves in an unbounded medium is the limit of the discrete spectrum of a large finite body. Put the particle on a ring of circumference $L$ (periodic boundary conditions). The momentum eigenfunctions are then normalisable, with a discrete spectrum:

$$
\langle x\vert p_n\rangle_L=\frac{1}{\sqrt L}\,e^{ip_nx/\hbar},\qquad p_n=\frac{2\pi\hbar}{L}\,n,\qquad n\in\mathbb{Z},\qquad{}_L\langle p_n\vert p_m\rangle_L=\delta_{nm}.
$$

**Symbols**

- $\lvert p_n\rangle_L$: box-normalised momentum eigenstate (dimensionless, unit norm).
- $L$: circumference of the ring, or length of the periodic box (m).
- $n$: integer mode number.

The spacing of allowed momenta is $\Delta p=2\pi\hbar/L$, so for any smooth function $F$

$$
\sum_nF(p_n)\ \longrightarrow\ \frac{L}{2\pi\hbar}\int dp\,F(p)\qquad(L\to\infty),\qquad\text{and in three dimensions}\quad\sum_{\mathbf{n}}\ \longrightarrow\ \frac{V}{(2\pi\hbar)^3}\int d^3p . \tag{4.8}
$$

**Symbols**

- $F$: any function that varies slowly on the scale $\Delta p$.
- $V=L^3$: volume of the box ($\text{m}^3$).

There is one quantum state per phase-space volume $h=2\pi\hbar$ per degree of freedom. This is the same mode counting that gives the density of normal modes of a large elastic body (Weyl's law), with $p=\hbar k$. The two normalisations are related by $\lvert p\rangle=\sqrt{L/2\pi\hbar}\,\lvert p_n\rangle_L$, and the Kronecker delta becomes $\delta_{nm}\to(2\pi\hbar/L)\,\delta(p-p')$. One can watch the delta function form: restricting two plane waves to a box of length $L$ centred on the origin,

$$
\frac{1}{2\pi\hbar}\int_{-L/2}^{L/2}e^{i(p-p')x/\hbar}\,dx=\frac{\sin\big[(p-p')L/2\hbar\big]}{\pi\,(p-p')} , \tag{4.9}
$$

which has height $L/2\pi\hbar$ at $p=p'$, width $\sim2\pi\hbar/L$, unit integral, and acts on smooth functions as $\delta(p-p')$ when $L\to\infty$ (script 4). The formal $\delta(0)$ that appears when a delta-normalised state is squared is therefore $L/2\pi\hbar$: a volume factor, which cancels in physical rates and cross-sections (Modules 08, 09 and 20).

### 4.4 A light account of rigged Hilbert space

The kets $\lvert x\rangle$ and $\lvert p\rangle$ are not in $L^2$: a delta function and a plane wave are not square-integrable. The structure that gives them a rigorous home is the **rigged Hilbert space** or Gel'fand triple,

$$
\Phi\subset\mathcal{H}\subset\Phi^\times .
$$

**Symbols**

- $\Phi$: a dense subspace of well-behaved test functions; for one particle on a line the Schwartz space of smooth functions that fall off, with all derivatives, faster than any power.
- $\mathcal{H}$: the Hilbert space, here $L^2(\mathbb{R})$.
- $\Phi^\times$: the space of continuous antilinear functionals on $\Phi$; here the tempered distributions, which include $\delta(x-x_0)$ and $e^{ipx/\hbar}$.

The space $\Phi$ is chosen so that $\hat x$, $\hat p$ and polynomials in them map $\Phi$ into itself; in $\Phi$ there are no domain problems. The generalised eigenkets live in $\Phi^\times$. The nuclear spectral theorem of Gel'fand and Maurin states that a self-adjoint operator that maps $\Phi$ continuously into itself has a complete set of generalised eigenvectors in $\Phi^\times$, in the sense that every $\phi\in\Phi$ can be expanded in them. That is the theorem behind (4.4) and (4.6).

The working rules that follow are the ones you already apply to plane waves and delta functions:

1. Generalised eigenkets are not physical states. Physical states are normalisable superpositions (wave packets), as a physical signal is never a monochromatic plane wave of infinite extent.
2. Expressions containing them are meaningful after integration against a test function. $\langle x\vert x'\rangle=\delta(x-x')$ is a statement about what happens under an integral.
3. Products such as $\langle x\vert x\rangle$ are undefined; when they appear they must be regularised, for instance by a box as in Section 4.3.

In general an observable has both kinds of spectrum, and the resolution of the identity has a sum and an integral:

$$
\mathbb{1}=\sum_n\lvert n\rangle\langle n\rvert+\int dE\,\lvert E\rangle\langle E\rvert . \tag{4.10}
$$

**Symbols**

- $\lvert n\rangle$: normalisable eigenvectors (bound states), $\langle n\vert m\rangle=\delta_{nm}$.
- $\lvert E\rangle$: generalised eigenvectors for the continuous spectrum, $\langle E\vert E'\rangle=\delta(E-E')$ (units $\text{J}^{-1/2}$), orthogonal to all $\lvert n\rangle$; an additional discrete label is needed when the continuum is degenerate.

The hydrogen atom is the standard example: bound states with $E<0$ and scattering states with $E>0$ (Modules 06 and 09). The exact geophysical counterpart is a low-velocity layer over a half-space: a finite number of trapped Love modes plus a continuum of radiating waves, both needed for completeness.

## 5. Operators

### 5.1 Classes of operators

A linear operator maps kets to kets and satisfies $\hat A(\alpha\lvert\psi\rangle+\beta\lvert\phi\rangle)=\alpha\hat A\lvert\psi\rangle+\beta\hat A\lvert\phi\rangle$. The classes that matter are these.

| Class | Definition | Eigenvalues | Role |
|---|---|---|---|
| Hermitian (self-adjoint) | $\hat A^\dagger=\hat A$ | real | observables; generators of unitary transformations |
| Anti-Hermitian | $\hat A^\dagger=-\hat A$ | imaginary | $i\times$ Hermitian; commutators of Hermitian operators |
| Unitary | $\hat U^\dagger\hat U=\hat U\hat U^\dagger=\mathbb{1}$ | modulus 1 | changes of basis, symmetries, time evolution |
| Projector | $\hat P^2=\hat P=\hat P^\dagger$ | 0 or 1 | yes/no questions; subspaces |
| Positive | $\langle\psi\rvert\hat A\lvert\psi\rangle\ge0$ for all $\psi$ | $\ge0$ | density operators (Module 13), $\hat A^\dagger\hat A$ |
| Normal | $[\hat A,\hat A^\dagger]=0$ | complex | the largest class diagonalisable by a unitary |

Two facts about Hermitian operators are used constantly. Let $\hat A\lvert a\rangle=a\lvert a\rangle$ and $\hat A\lvert a'\rangle=a'\lvert a'\rangle$. From (3.1), $\langle a\rvert\hat A\lvert a\rangle^*=\langle a\rvert\hat A^\dagger\lvert a\rangle=\langle a\rvert\hat A\lvert a\rangle$, so $a^*\langle a\vert a\rangle=a\langle a\vert a\rangle$ and $a$ is real. And $\langle a'\rvert\hat A\lvert a\rangle$ evaluated to the right gives $a\langle a'\vert a\rangle$, to the left $a'\langle a'\vert a\rangle$; hence $(a-a')\langle a'\vert a\rangle=0$ and eigenvectors with different eigenvalues are orthogonal: the familiar proof of mode orthogonality.

A unitary operator preserves inner products, $\langle\hat U\phi\vert\hat U\psi\rangle=\langle\phi\vert\psi\rangle$, hence norms and probabilities. Both conditions in the table are needed: in infinite dimension $\hat U^\dagger\hat U=\mathbb{1}$ does not imply $\hat U\hat U^\dagger=\mathbb{1}$ (the one-sided shift on $\ell^2$).

### 5.2 Projectors and the spectral decomposition

If $\lvert n\rangle$ is a unit vector, $\hat P_n=\lvert n\rangle\langle n\rvert$ projects onto it: $\hat P_n^2=\lvert n\rangle\langle n\vert n\rangle\langle n\rvert=\hat P_n$. For a degenerate eigenvalue $a$ with orthonormal eigenvectors $\lvert a,k\rangle$, $k=1,\dots,g_a$, the projector onto the eigenspace is $\hat P_a=\sum_k\lvert a,k\rangle\langle a,k\rvert$. Projectors onto different eigenspaces are orthogonal and sum to the identity, and the operator itself is

$$
\hat A=\sum_a a\,\hat P_a,\qquad\hat P_a\hat P_{a'}=\delta_{aa'}\hat P_a,\qquad\sum_a\hat P_a=\mathbb{1}. \tag{5.1}
$$

**Symbols**

- $a$: the distinct eigenvalues of $\hat A$ (units of $\hat A$).
- $g_a$: degeneracy of eigenvalue $a$.
- $\hat P_a$: projector onto the eigenspace of $a$ (dimensionless).

For a continuous spectrum the sum becomes an integral, $\hat x=\int dx\,x\,\lvert x\rangle\langle x\rvert$. Equation (5.1) is the spectral theorem in the form physicists use. The projectors are the basis-independent content: within a degenerate eigenspace the choice of eigenvectors is arbitrary (as for the $2\ell+1$ singlets of a degenerate multiplet), but $\hat P_a$ is unique.

### 5.3 Functions of operators

For a Hermitian (or normal) operator, a function is defined by applying it to the eigenvalues:

$$
f(\hat A)=\sum_a f(a)\,\hat P_a . \tag{5.2}
$$

**Symbols**

- $f$: any complex function defined on the spectrum of $\hat A$.

This agrees with a power series when one converges, because $\hat A^k=\sum_aa^k\hat P_a$, but it also defines $\sqrt{\hat A}$, $\ln\hat A$ and step functions of $\hat A$. Two instances recur. The first is the **resolvent**:

$$
(z-\hat H)^{-1}=\sum_n\frac{\lvert n\rangle\langle n\rvert}{z-E_n} . \tag{5.3}
$$

**Symbols**

- $\hat H$: a Hermitian operator, later the Hamiltonian (J), written here with a discrete spectrum $E_n$.
- $z$: a complex number not in the spectrum (J).

It is the Green's function of $\hat H$ in operator form; in the position basis $\langle x\rvert(z-\hat H)^{-1}\lvert x'\rangle=\sum_nu_n(x)u_n^*(x')/(z-E_n)$ is the normal-mode sum of the bridge table.

**Analytic structure and the $i\epsilon$ prescription: a first look.** As a function of complex $z$ the resolvent is analytic everywhere except on the spectrum of $\hat H$. Each discrete eigenvalue is a simple pole whose residue is the projector $\hat P_n$ (Problem 2). When $\hat H$ also has a continuous spectrum, (5.3) acquires the integral $\int dE'\,\lvert E'\rangle\langle E'\rvert/(z-E')$ over the continuum states of (4.10), and that integral is a branch cut along the continuum, not a set of poles. On the cut $(E-\hat H)^{-1}$ does not exist, and one must say from which side the real axis is approached:

$$
\hat G^{\pm}(E)=\lim_{\epsilon\to0^+}\big(E\pm i\epsilon-\hat H\big)^{-1},\qquad\hat G^{+}(E)=\frac{1}{i\hbar}\int_0^\infty dt\;e^{i(E+i\epsilon)t/\hbar}\,e^{-i\hat Ht/\hbar} . \tag{5.4}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $E$ | real energy at which the resolvent is evaluated | J |
| $\epsilon$ | positive infinitesimal; the limit is taken after any integral over $E$ or $t$ | J |
| $\hat G^{+}(E)$, $\hat G^{-}(E)$ | retarded and advanced Green's operators; $\hat G^-=(\hat G^+)^\dagger$ | $\text{J}^{-1}$ |
| $t$ | time | s |

The second form follows by applying it to an eigenvector: $\frac{1}{i\hbar}\int_0^\infty e^{i(E-E_n+i\epsilon)t/\hbar}dt=1/(E-E_n+i\epsilon)$, the factor $e^{-\epsilon t/\hbar}$ being what makes the integral converge. It shows what the sign of $i\epsilon$ means. $\hat G^+$ is the one-sided Fourier transform of the evolution operator $e^{-i\hat Ht/\hbar}$ of Section 5.4 over $t>0$ only, so it is the causal (retarded) response; $\hat G^-$ is built from $t<0$. Displacing the poles to $E_n-i\epsilon$ is the quantum form of the radiation condition, and the same device as adding a small attenuation to a wave equation to select outgoing waves. For a free particle in one dimension, $\hat H=\hat p^2/2m$, solving $\big(E+\tfrac{\hbar^2}{2m}\partial_x^2\big)G=\delta(x-x')$ with this rule gives

$$
\langle x\rvert\hat G^{\pm}(E)\lvert x'\rangle=\frac{m}{\pm i\hbar^2k}\,e^{\pm ik\lvert x-x'\rvert},\qquad k=\frac{\sqrt{2mE}}{\hbar}>0 . \tag{5.4a}
$$

**Symbols**

- $k$: wavenumber at energy $E>0$ (rad/m); $\langle x\rvert\hat G^{\pm}(E)\lvert x'\rangle$ has units $\text{J}^{-1}\,\text{m}^{-1}$.

Replacing $E$ by $E+i\epsilon$ gives $k$ a small positive imaginary part, and the solution that stays bounded is $e^{+ik\lvert x-x'\rvert}$: outgoing waves, given the $e^{-iEt/\hbar}$ time dependence. Equation (5.4a) is $2m/\hbar^2$ times the outgoing Green's function $e^{ik\lvert x\rvert}/2ik$ of the one-dimensional Helmholtz equation $(\partial_x^2+k^2)g=\delta(x)$; in the $e^{+i\omega t}$ convention common in seismology the outgoing solution is the complex conjugate. Script 1 checks (5.4a) numerically. The jump across the cut is the spectral density: from $1/(u\pm i\epsilon)=\mathcal{P}(1/u)\mp i\pi\delta(u)$ for real $u$ ($\mathcal{P}$ denotes the principal value), $\hat G^+-\hat G^-=-2\pi i\,\delta(E-\hat H)$, so $-\tfrac1\pi\operatorname{Im}\langle x\rvert\hat G^+(E)\lvert x\rangle=\sum_n\lvert u_n(x)\rvert^2\delta(E-E_n)$ is the local density of states; for (5.4a) it is $m/\pi\hbar^2k$, which is the count of Section 4.3, $2\times(1/2\pi\hbar)\,dp/dE$ per unit length.

This is only the outline. The time-domain counterpart for a free particle, the propagator, is in Section 7.4 and [Module 01](../01-origins-and-wave-mechanics/README.md). The Lippmann–Schwinger and Dyson equations, self-energies, and the continuation through the cut onto the second sheet, where resonances appear as poles, are developed in [Module 09](../09-scattering-theory/README.md); the propagator as a sum over paths in [Module 12](../12-path-integrals/README.md); and the Feynman prescription of relativistic field theory in [Module 19](../19-free-quantum-fields/README.md).

The second recurring function of an operator is the exponential.

### 5.4 Unitary operators as exponentials

If $\hat G$ is Hermitian and $s$ real, then $\hat U(s)=e^{-is\hat G/\hbar}$ is unitary, because $\hat U^\dagger=e^{+is\hat G/\hbar}=\hat U^{-1}$; by (5.2) its eigenvalues are the phases $e^{-isg/\hbar}$, where $g$ runs over the eigenvalues of $\hat G$ (the product $s\,g$ has units of action). Conversely, Stone's theorem states that every continuous one-parameter family of unitaries with $\hat U(s)\hat U(s')=\hat U(s+s')$ has this form for a unique self-adjoint $\hat G$, the **generator**. Self-adjointness, not mere symmetry, is what the theorem requires; this is the practical reason Section 2.2 matters.

The first example is translation. Applying $e^{-ia\hat p/\hbar}$ to a wavefunction with $\hat p=-i\hbar\,\partial_x$ gives Taylor's theorem:

$$
\Big(e^{-ia\hat p/\hbar}\psi\Big)(x)=e^{-a\,\partial_x}\psi(x)=\sum_{k=0}^\infty\frac{(-a)^k}{k!}\frac{d^k\psi}{dx^k}=\psi(x-a) . \tag{5.5}
$$

**Symbols**

- $a$: displacement (m). The operator $\hat T(a)=e^{-ia\hat p/\hbar}$ shifts the wavefunction by $+a$, so $\hat T(a)\lvert x\rangle=\lvert x+a\rangle$.

Momentum is the generator of translations; the phase-shift operator $e^{ik_zz}$ of wavefield extrapolation is the same statement in the wavenumber domain. In the same way the Hamiltonian generates time translation, $\hat U(t)=e^{-i\hat Ht/\hbar}$ (Module 02), and angular momentum generates rotations (Module 05). Symmetries and conservation laws are organised around this fact in Module 10.

### 5.5 Commutators

The commutator $[\hat A,\hat B]=\hat A\hat B-\hat B\hat A$ measures the failure of two operators to commute. The identities needed are

$$
[\hat A,\hat B\hat C]=[\hat A,\hat B]\hat C+\hat B[\hat A,\hat C],\qquad[\hat A,\hat B]^\dagger=[\hat B^\dagger,\hat A^\dagger],\qquad[\hat A,[\hat B,\hat C]]+[\hat B,[\hat C,\hat A]]+[\hat C,[\hat A,\hat B]]=0 .
$$

**Symbols**

- $\hat A,\hat B,\hat C$: any three operators on $\mathcal{H}$ (units of the quantities they represent).

The first says that $[\hat A,\,\cdot\,]$ acts as a derivative (a derivation) on products; the third is the Jacobi identity. From the second, the commutator of two Hermitian operators is anti-Hermitian, so one writes $[\hat A,\hat B]=i\hat C$ with $\hat C$ Hermitian.

**Commuting Hermitian operators have a common eigenbasis.** Suppose $[\hat A,\hat B]=0$ and $\hat A\lvert a\rangle=a\lvert a\rangle$. Then $\hat A(\hat B\lvert a\rangle)=\hat B\hat A\lvert a\rangle=a(\hat B\lvert a\rangle)$: $\hat B$ maps each eigenspace of $\hat A$ into itself. Restricted to that eigenspace, $\hat B$ is a Hermitian matrix of size $g_a$ and can be diagonalised there; its eigenvectors are simultaneous eigenvectors of both. A set of commuting observables whose joint eigenvalues label a basis without residual degeneracy is a **complete set of commuting observables**. The labels $(n,\ell,m)$ of a mode of a spherical Earth, together with its type (spheroidal or toroidal), are the labels of such a set (the elastic operator, the squared angular momentum and its $z$ component), and $(n,\ell,m)$ reappear for hydrogen in Module 06. Operators that do not commute have, in general, no common eigenvectors; the consequence is the uncertainty relation of Module 02.

### 5.6 The Hadamard lemma

How does an operator $\hat B$ transform under the similarity transformation generated by $\hat A$? Define $\hat F(s)=e^{s\hat A}\hat Be^{-s\hat A}$. Differentiating, and noting that $\hat A$ commutes with $e^{\pm s\hat A}$,

$$
\frac{d\hat F}{ds}=e^{s\hat A}(\hat A\hat B-\hat B\hat A)e^{-s\hat A}=[\hat A,\hat F(s)],\qquad\frac{d^2\hat F}{ds^2}=[\hat A,[\hat A,\hat F(s)]],\ \dots
$$

**Symbols**

- $\hat F(s)$: the transformed operator (units of $\hat B$); $s$: a real or complex parameter (dimensionless; $\hat A$ is dimensionless because it is exponentiated).

The Taylor series about $s=0$, where $\hat F(0)=\hat B$, evaluated at $s=1$, is the **Hadamard lemma**:

$$
e^{\hat A}\hat Be^{-\hat A}=\hat B+[\hat A,\hat B]+\frac{1}{2!}[\hat A,[\hat A,\hat B]]+\frac{1}{3!}[\hat A,[\hat A,[\hat A,\hat B]]]+\cdots \tag{5.9}
$$

**Symbols**

- $\hat A,\hat B$: any operators for which the series converges (always, for finite matrices); $s$ is a real or complex parameter.

Two uses. With $\hat A=ia\hat p/\hbar$ and $\hat B=\hat x$, the first commutator is $(ia/\hbar)[\hat p,\hat x]=a$, a number, so the series stops: $e^{ia\hat p/\hbar}\hat xe^{-ia\hat p/\hbar}=\hat x+a$, the operator statement of (5.5). With $\hat A=i\hat Ht/\hbar$ the lemma gives the Heisenberg-picture operators of Module 02 as series in nested commutators with $\hat H$.

### 5.7 The Baker–Campbell–Hausdorff formula and operator splitting

For numbers, $e^Xe^Y=e^{X+Y}$. For operators this fails when $[\hat X,\hat Y]\ne0$, and the Baker–Campbell–Hausdorff (BCH) formula gives the correction.

**The terminating case.** Suppose $[\hat A,\hat B]$ commutes with both $\hat A$ and $\hat B$. Let $\hat G(s)=e^{s\hat A}e^{s\hat B}$. Then

$$
\frac{d\hat G}{ds}=\hat Ae^{s\hat A}e^{s\hat B}+e^{s\hat A}\hat Be^{s\hat B}=\Big(\hat A+e^{s\hat A}\hat Be^{-s\hat A}\Big)\hat G(s)=\Big(\hat A+\hat B+s[\hat A,\hat B]\Big)\hat G(s) , \tag{5.10}
$$

where the last step is the Hadamard lemma (5.9), which stops after the first commutator by assumption. Since $[\hat A,\hat B]$ commutes with $\hat A+\hat B$, the operators multiplying $\hat G$ at different $s$ commute with one another, and the equation integrates like a scalar one with $\hat G(0)=\mathbb{1}$:

$$
e^{\hat A}e^{\hat B}=e^{\hat A+\hat B+\frac12[\hat A,\hat B]}\qquad\text{if }[\hat A,[\hat A,\hat B]]=[\hat B,[\hat A,\hat B]]=0 . \tag{5.11}
$$

Exchanging $\hat A$ and $\hat B$ and comparing gives the braiding relation $e^{\hat A}e^{\hat B}=e^{[\hat A,\hat B]}e^{\hat B}e^{\hat A}$ under the same condition.

**The general case.** Without that condition, $\hat Z=\ln(e^{\hat X}e^{\hat Y})$ is an infinite series of nested commutators:

$$
\hat Z=\hat X+\hat Y+\frac12[\hat X,\hat Y]+\frac1{12}\Big([\hat X,[\hat X,\hat Y]]+[\hat Y,[\hat Y,\hat X]]\Big)-\frac1{24}[\hat Y,[\hat X,[\hat X,\hat Y]]]+\cdots \tag{5.12}
$$

**Symbols**

- $\hat X,\hat Y$: operators (dimensionless, since they are exponentiated); $\hat Z$ is defined by $e^{\hat Z}=e^{\hat X}e^{\hat Y}$.

The second-order term can be checked by hand: expand $e^{\hat X}e^{\hat Y}=\mathbb{1}+\hat X+\hat Y+\tfrac12\hat X^2+\hat X\hat Y+\tfrac12\hat Y^2+\cdots$ and $e^{\hat Z}=\mathbb{1}+\hat Z+\tfrac12\hat Z^2+\cdots$ with $\hat Z=\hat X+\hat Y+\hat Z_2$; matching second-order terms gives $\hat Z_2=\hat X\hat Y-\tfrac12(\hat X\hat Y+\hat Y\hat X)=\tfrac12[\hat X,\hat Y]$. The content of the theorem is that *every* term is a nested commutator; a proof is in Hall, *Lie Groups, Lie Algebras, and Representations* (2nd edition), Chapter 5. Script 3 verifies (5.12) order by order. The series converges only for sufficiently small operators (for matrices, $\lVert\hat X\rVert+\lVert\hat Y\rVert<\tfrac12\ln2$ in the operator norm is a sufficient condition); for unbounded operators such as $\hat x$ and $\hat p$ it is to be used either when it terminates, as in (5.11), or as an asymptotic expansion in a small parameter such as a time step.

**Operator splitting.** Apply (5.12) to $\hat X=\hat A/n$, $\hat Y=\hat B/n$ and raise to the $n$-th power:

$$
\Big(e^{\hat A/n}e^{\hat B/n}\Big)^n=\exp\Big(\hat A+\hat B+\frac{1}{2n}[\hat A,\hat B]+O(n^{-2})\Big), \tag{5.13a}
$$

$$
\Big(e^{\hat A/2n}e^{\hat B/n}e^{\hat A/2n}\Big)^n=\exp\Big(\hat A+\hat B-\frac{1}{24n^2}\big([\hat A,[\hat A,\hat B]]+2[\hat B,[\hat A,\hat B]]\big)+O(n^{-4})\Big). \tag{5.13b}
$$

**Symbols**

- $n$: number of steps (a positive integer).
- $\hat A,\hat B$: the two parts of the exponent; for time evolution $\hat A=-i\hat Tt/\hbar$ and $\hat B=-i\hat Vt/\hbar$, with $\hat T$ the kinetic and $\hat V$ the potential energy.

Equation (5.13a) is the Lie–Trotter product formula, with error $O(1/n)$; (5.13b) is the symmetric (Strang) splitting, with error $O(1/n^2)$ because a symmetric product has no even-order terms in its BCH exponent. As $n\to\infty$ both converge to $e^{\hat A+\hat B}$. This is how one propagates the Schrödinger equation when $e^{\hat A}$ and $e^{\hat B}$ are separately easy: $e^{-i\hat Vt/\hbar}$ is a multiplication in position space, $e^{-i\hat Tt/\hbar}$ a multiplication in momentum space, and an FFT moves between them. It is the split-step Fourier method of seismic migration (thin-lens term in space, diffraction term in wavenumber), and the first step towards the path integral (Module 12) and quantum simulation algorithms (Module 16). Each factor is unitary, so the norm is conserved at any step size.

### 5.8 The canonical commutator

In the position representation, for any differentiable $\psi$,

$$
\big(\hat x\hat p-\hat p\hat x\big)\psi=x\,(-i\hbar\,\psi')+i\hbar\,(x\psi)'=i\hbar\,\psi,\qquad\text{so}\qquad[\hat x,\hat p]=i\hbar\,\mathbb{1}. \tag{5.14}
$$

This is the **canonical commutation relation**. Module 02 takes it as the starting point and derives $\hat p=-i\hbar\,\partial_x$ from it; the two statements are equivalent up to a unitary change of representation (the Stone–von Neumann theorem, below). By the derivation property and induction, $[\hat x,\hat p^{\,n}]=i\hbar\,n\,\hat p^{\,n-1}$, hence for any function with a power series

$$
[\hat x,f(\hat p)]=i\hbar\,f'(\hat p),\qquad[\hat p,g(\hat x)]=-i\hbar\,g'(\hat x).
$$

**Symbols**

- $f,g$: differentiable functions; $f'$ and $g'$ are their derivatives with respect to the argument.

**No finite matrices satisfy (5.14).** The trace of a matrix is the sum of its diagonal elements, $\operatorname{Tr}X=\sum_n\langle n\rvert X\lvert n\rangle$, and is the same in every orthonormal basis. For $N\times N$ matrices it is cyclic, $\operatorname{Tr}(XP)=\sum_{nm}X_{nm}P_{mn}=\operatorname{Tr}(PX)$, so

$$
\operatorname{Tr}[X,P]=0\qquad\text{but}\qquad\operatorname{Tr}(i\hbar\,\mathbb{1}_N)=i\hbar N\neq0 . \tag{5.15}
$$

**Symbols**

- $X,P$: any $N\times N$ matrices (m and $\text{kg m s}^{-1}$); $\mathbb{1}_N$ is the $N\times N$ identity.

The canonical commutator therefore requires an infinite-dimensional space, where $\hat x\hat p$ has no finite trace and the argument does not apply. More is true: $\hat x$ and $\hat p$ cannot both be bounded operators (Wintner 1947, Wielandt 1949). The proof is short. From $[\hat x,\hat p^{\,n}]=i\hbar n\hat p^{\,n-1}$ and the triangle inequality, $\hbar n\lVert\hat p^{\,n-1}\rVert\le2\lVert\hat x\rVert\,\lVert\hat p\rVert\,\lVert\hat p^{\,n-1}\rVert$. The norm $\lVert\hat p^{\,n-1}\rVert$ cannot vanish (if $\hat p^{\,n-1}=0$ the same identity one step down gives $\hat p^{\,n-2}=0$, and so on down to $\mathbb{1}=0$), so

$$
\lVert\hat x\rVert\,\lVert\hat p\rVert\ \ge\ \frac{n\hbar}{2}\quad\text{for every }n .
$$

**Symbols**

- $\lVert\hat A\rVert$: operator norm, the supremum of $\lVert\hat A\psi\rVert/\lVert\psi\rVert$ over non-zero $\psi$ (units of $\hat A$); it satisfies $\lVert\hat A\hat B\rVert\le\lVert\hat A\rVert\,\lVert\hat B\rVert$. An operator is *bounded* if this is finite.

This is impossible for finite norms. Unbounded operators are unavoidable in quantum mechanics; that is the mathematical reason for the care about domains in Section 2.2.

Every numerical method uses finite matrices and so violates (5.14). Script 1 shows how. With central differences on a grid, $[X,P]/i\hbar$ is the two-point average $(f_{j+1}+f_{j-1})/2$: nearly the identity on smooth vectors, $-1$ on the grid-scale sawtooth. In a truncated oscillator basis $[X,P]/i\hbar=\operatorname{diag}(1,\dots,1,-(N-1))$: exact on all but the last basis state, which carries the entire deficit. A discretisation can satisfy the commutator on the states it resolves, and must fail somewhere else.

**The Weyl form.** The exponentiated version of (5.14) involves only bounded (unitary) operators. With $\hat A=-ia\hat p/\hbar$ and $\hat B=iq\hat x/\hbar$, the commutator $[\hat A,\hat B]=(aq/\hbar^2)[\hat p,\hat x]=-iaq/\hbar$ is a number, so the braiding relation below (5.11) gives

$$
e^{-ia\hat p/\hbar}\,e^{iq\hat x/\hbar}=e^{-iaq/\hbar}\,e^{iq\hat x/\hbar}\,e^{-ia\hat p/\hbar} . \tag{5.17}
$$

**Symbols**

- $a$: spatial displacement (m); $e^{-ia\hat p/\hbar}$ translates by $a$.
- $q$: momentum displacement ($\text{kg m s}^{-1}$); $e^{iq\hat x/\hbar}$ boosts the momentum by $q$.

Translating and then boosting differs from boosting and then translating by the phase $aq/\hbar$: the phase-space area of the rectangle traced out, in units of $\hbar$. Unlike (5.14), the Weyl relation has finite-dimensional realisations: on a periodic grid of $N$ points the one-step shift and the phase ramp $e^{2\pi ix/L}$ satisfy it exactly with $aq/\hbar=2\pi/N$ (script 1); these "clock and shift" matrices are the generalised Pauli operators of quantum information (Module 16). The Stone–von Neumann theorem states that for a finite number of degrees of freedom all irreducible representations of the Weyl relations are unitarily equivalent to the Schrödinger one. That is why wave mechanics and matrix mechanics are the same theory. The theorem fails for infinitely many degrees of freedom, with real consequences in quantum field theory (Module 19).

## 6. Tensor products

Two classical oscillators have a state space that is the direct sum of the two individual ones: dimensions add. Two quantum systems $A$ and $B$ have the **tensor product** $\mathcal{H}_A\otimes\mathcal{H}_B$: dimensions multiply. The construction is one you have used: if $\{u_m(x_1)\}$ is a basis for functions of $x_1$ and $\{v_n(x_2)\}$ for functions of $x_2$, the products $u_m(x_1)v_n(x_2)$ are a basis for functions of both variables, $L^2(\mathbb{R})\otimes L^2(\mathbb{R})=L^2(\mathbb{R}^2)$. Separation of variables is the search for an eigenbasis of product form.

Abstractly, $\mathcal{H}_A\otimes\mathcal{H}_B$ is spanned by product kets $\lvert\psi\rangle_A\otimes\lvert\phi\rangle_B$ (also written $\lvert\psi\rangle\lvert\phi\rangle$ or $\lvert\psi\phi\rangle$), with $\otimes$ linear in each factor and

$$
\big(\langle\psi\rvert\otimes\langle\phi\rvert\big)\big(\lvert\psi'\rangle\otimes\lvert\phi'\rangle\big)=\langle\psi\vert\psi'\rangle\,\langle\phi\vert\phi'\rangle,\qquad\lvert\Psi\rangle=\sum_{m,n}c_{mn}\,\lvert m\rangle_A\otimes\lvert n\rangle_B . \tag{6.1}
$$

**Symbols**

- $\lvert m\rangle_A$, $\lvert n\rangle_B$: orthonormal bases of $\mathcal{H}_A$ (dimension $d_A$) and $\mathcal{H}_B$ (dimension $d_B$).
- $c_{mn}$: the $d_A\times d_B$ complex coefficients of a general vector $\lvert\Psi\rangle$; $\sum_{mn}\lvert c_{mn}\rvert^2=1$.

A product vector has $c_{mn}=a_mb_n$, a rank-one matrix. A general vector does not. Vectors that are not products are called **entangled**; the rank of $c_{mn}$ and its singular values (the Schmidt decomposition, an SVD) quantify this in Module 13. A separable function $f(x_1)g(x_2)$ versus a general $F(x_1,x_2)$ is the same distinction.

Operators combine as $(\hat A\otimes\hat B)(\lvert\psi\rangle\otimes\lvert\phi\rangle)=\hat A\lvert\psi\rangle\otimes\hat B\lvert\phi\rangle$. An operator on $A$ alone is $\hat A\otimes\mathbb{1}$, and operators on different subsystems always commute: $[\hat A\otimes\mathbb{1},\mathbb{1}\otimes\hat B]=0$. In matrix form, with the product basis ordered $\lvert11\rangle,\lvert12\rangle,\dots,\lvert21\rangle,\dots$, the tensor product is the Kronecker product,

$$
A\otimes B=\begin{pmatrix}A_{11}B&A_{12}B&\cdots\\A_{21}B&A_{22}B&\cdots\\\vdots&&\ddots\end{pmatrix},\qquad(A\otimes B)(C\otimes D)=AC\otimes BD . \tag{6.3}
$$

**Symbols**

- $A, C$: $d_A\times d_A$ matrices; $B, D$: $d_B\times d_B$ matrices; $A\otimes B$ is $d_Ad_B\times d_Ad_B$ (`numpy.kron`).

Three remarks place this in context.

*Scaling.* $N$ two-state systems have a $2^N$-dimensional space. Fifty spins need $2^{50}\approx1.1\times10^{15}$ complex amplitudes; fifty classical oscillators need 100 real numbers. This is why quantum many-body problems are hard (Module 25) and why quantum computers may be useful (Module 16).

*Tensor products you already use.* A vector wavefield is an element of $L^2(\mathbb{R}^3)\otimes\mathbb{C}^3$: spatial dependence times polarisation. A particle with spin ½ lives in $L^2(\mathbb{R}^3)\otimes\mathbb{C}^2$ (Module 05). A classical field can be non-separable between polarisation and spatial mode. What it cannot provide is two *separately measurable systems* in a non-product state, which is what Bell's theorem (Module 13) requires.

*Configuration space.* For two particles on a line, $\Psi(x_1,x_2)=\big(\langle x_1\rvert\otimes\langle x_2\rvert\big)\lvert\Psi\rangle$ is a function on the plane of configurations, not a pair of waves on the line. For $N$ particles in three dimensions it is a function of $3N$ variables. There is no classical-wave analogue of this.

## 7. Fourier conventions and Gaussian integrals

### 7.1 The convention

Modules 00–17 use the unitary transform that Section 4.2 derived as a change of basis:

$$
\tilde\psi(p)=\frac{1}{\sqrt{2\pi\hbar}}\int_{-\infty}^{\infty}\psi(x)\,e^{-ipx/\hbar}\,dx,\qquad\psi(x)=\frac{1}{\sqrt{2\pi\hbar}}\int_{-\infty}^{\infty}\tilde\psi(p)\,e^{+ipx/\hbar}\,dp . \tag{7.1}
$$

In $d$ dimensions the prefactor is $(2\pi\hbar)^{-d/2}$ and $px\to\mathbf{p}\cdot\mathbf{x}$. With this convention: Parseval's theorem holds with no prefactor; $-i\hbar\,\partial_x\leftrightarrow p$ and $x\leftrightarrow+i\hbar\,\partial_p$; $\int e^{ipx/\hbar}dp=2\pi\hbar\,\delta(x)$; and a convolution in $x$ becomes $\sqrt{2\pi\hbar}$ times a product in $p$. Time dependence is $e^{-i\omega t}$, so a wave travelling toward $+x$ is $e^{i(kx-\omega t)}$. Where the seismological literature uses $e^{+i\omega t}$, carrying a formula across requires complex conjugation, which exchanges outgoing and incoming Green's functions. From Module 18 on, all $2\pi$ factors go with the momentum measure.

### 7.2 Gaussian integrals in one variable

The basic result, obtained by squaring the integral and using polar coordinates, is $\int_{-\infty}^\infty e^{-ax^2}dx=\sqrt{\pi/a}$ for $a>0$. Completing the square extends it to a linear term, and analytic continuation extends it to complex coefficients:

$$
\int_{-\infty}^{\infty}e^{-ax^2+bx}\,dx=\sqrt{\frac{\pi}{a}}\;e^{b^2/4a},\qquad\operatorname{Re}a>0,\quad b\in\mathbb{C}. \tag{7.3}
$$

**Symbols**

- $a$: complex coefficient with positive real part (units of $x^{-2}$); the square root is the principal branch, $\operatorname{Re}\sqrt a>0$.
- $b$: complex coefficient (units of $x^{-1}$).

The continuation is justified because both sides are analytic in $a$ on the half-plane $\operatorname{Re}a>0$ and in $b$ everywhere, and they agree for real arguments. Moments follow by differentiating with respect to $a$ or $b$: $\langle x^2\rangle=1/2a$ for the weight $e^{-ax^2}$.

The boundary of the region of validity, $\operatorname{Re}a\to0^+$ with $a=-i\alpha$, gives the **Fresnel integral**:

$$
\int_{-\infty}^{\infty}e^{i\alpha x^2}\,dx=\sqrt{\frac{i\pi}{\alpha}}=\sqrt{\frac{\pi}{\lvert\alpha\rvert}}\;e^{\,i\,\operatorname{sgn}(\alpha)\,\pi/4},\qquad\alpha\ \text{real},\ \alpha\neq0 . \tag{7.4}
$$

**Symbols**

- $\alpha$: real coefficient of the quadratic phase (units of $x^{-2}$).

The integrand has unit modulus, so the integral converges only conditionally, through cancellation of ever faster oscillations: truncated at $\pm X$ it winds around its limit along the Cornu spiral at distance $\simeq1/(\lvert\alpha\rvert X)$ (script 4). It can be defined by the limit $\operatorname{Re}a\to0^+$ or, equivalently, by rotating the contour to $x=e^{i\pi/4}u$, where it becomes an ordinary Gaussian. The phase $e^{i\pi/4}$ is the same one that appears in the $\pi/2$ phase shift at a caustic and in the stationary-phase approximation:

$$
\int g(x)\,e^{i\phi(x)/\hbar}\,dx\simeq g(x_0)\,\sqrt{\frac{2\pi i\hbar}{\phi''(x_0)}}\;e^{i\phi(x_0)/\hbar}\qquad(\hbar\to0,\ \phi'(x_0)=0).
$$

**Symbols**

- $\phi(x)$: a real phase function with a single non-degenerate stationary point $x_0$ (J s); $g(x)$: a slowly varying amplitude.

In quantum mechanics the stationary-phase point is the classical path and $\phi$ is the action (Modules 07 and 12); Fresnel integrals are to quantum mechanics what they are to diffraction theory.

### 7.3 Gaussian integrals in many variables

For a real symmetric positive-definite $n\times n$ matrix $A$ and a vector $\mathbf{b}$, diagonalising $A$ reduces the integral to a product of one-dimensional ones:

$$
\int d^nx\;\exp\Big(-\tfrac12\mathbf{x}^{\mathsf T}A\,\mathbf{x}+\mathbf{b}^{\mathsf T}\mathbf{x}\Big)=\frac{(2\pi)^{n/2}}{\sqrt{\det A}}\;\exp\Big(\tfrac12\mathbf{b}^{\mathsf T}A^{-1}\mathbf{b}\Big),\qquad\langle x_ix_j\rangle=(A^{-1})_{ij}. \tag{7.5}
$$

**Symbols**

- $A$: real symmetric positive-definite matrix (the formula continues analytically to complex symmetric $A$ with positive-definite real part); $\mathbf{b}$: real or complex $n$-vector.
- $\langle x_ix_j\rangle$: second moment with respect to the normalised weight $e^{-\mathbf{x}^{\mathsf T}A\mathbf{x}/2}$.

Higher moments are sums over pairings, $\langle x_ix_jx_kx_l\rangle=\langle x_ix_j\rangle\langle x_kx_l\rangle+\langle x_ix_k\rangle\langle x_jx_l\rangle+\langle x_ix_l\rangle\langle x_jx_k\rangle$ (Wick's theorem, checked numerically in script 4). You know (7.5) from linear inverse theory with $A$ the inverse covariance. The same formula, with $A$ a differential operator, $A^{-1}$ its Green's function and $n\to\infty$, is free quantum field theory, and Wick's theorem generates Feynman diagrams (Modules 19, 20 and 23).

### 7.4 The Gaussian wave packet and free propagation

The normalised Gaussian packet with mean position 0, mean momentum $p_0$ and position uncertainty $\sigma$ has, by (7.1) and (7.3) with $a=1/4\sigma^2$ and $b=-i(p-p_0)/\hbar$,

$$
\psi(x)=\frac{1}{(2\pi\sigma^2)^{1/4}}\,e^{-x^2/4\sigma^2+ip_0x/\hbar},\qquad\tilde\psi(p)=\Big(\frac{2\sigma^2}{\pi\hbar^2}\Big)^{1/4}e^{-\sigma^2(p-p_0)^2/\hbar^2} . \tag{7.6}
$$

**Symbols**

- $\sigma$: standard deviation of $\lvert\psi(x)\rvert^2$ (m).
- $p_0$: mean momentum ($\text{kg m s}^{-1}$).

The momentum density $\lvert\tilde\psi\rvert^2$ is Gaussian with standard deviation $\sigma_p=\hbar/2\sigma$, so $\sigma\,\sigma_p=\hbar/2$: the Gaussian saturates the bandwidth theorem.

A free particle of mass $m$ has $\hat H=\hat p^2/2m$, and each momentum component evolves by the phase $e^{-ip^2t/2m\hbar}$ (Module 01). Inserting the momentum-space identity (4.6),

$$
\psi(x,t)=\int dx'\,K(x-x',t)\,\psi(x',0),\qquad K(x,t)=\frac{1}{2\pi\hbar}\int dp\;e^{ipx/\hbar-ip^2t/2m\hbar}=\sqrt{\frac{m}{2\pi i\hbar t}}\;e^{imx^2/2\hbar t} . \tag{7.7}
$$

**Symbols**

- $K(x,t)$: free-particle propagator ($\text{m}^{-1}$); $t>0$: elapsed time (s).

The $p$ integral is a Fresnel integral, (7.3) with $a=it/2m\hbar$ and $b=ix/\hbar$ taken at the boundary $\operatorname{Re}a\to0^+$. $K$ is the Fresnel diffraction kernel of paraxial optics and of the parabolic wave equation, with $t$ in place of propagation distance and $m/\hbar$ in place of wavenumber. Applied to (7.6) it gives a Gaussian whose centre moves at $p_0/m$ and whose width grows as

$$
\sigma(t)=\sigma\sqrt{1+\Big(\frac{\hbar t}{2m\sigma^2}\Big)^2} . \tag{7.8}
$$

**Symbols**

- $\sigma(t)$: standard deviation of $\lvert\psi(x,t)\rvert^2$ after free evolution for a time $t$ (m); $\sigma=\sigma(0)$. The combination $\tau=2m\sigma^2/\hbar$ (s) is the spreading time.

This is the Rayleigh-range law of a Gaussian beam. Module 01 derives and interprets it; here it is an exercise in complex Gaussian integration (Worked example 3, Problem 9).

## 8. Scales: when is a system quantum?

### 8.1 Action compared with $\hbar$

Planck's constant has the dimensions of action. Phases in quantum mechanics are actions divided by $\hbar$, so the criterion for classical behaviour is the criterion for ray theory:

$$
\frac{S}{\hbar}\sim\frac{p\,\ell}{\hbar}=\frac{\ell}{\lambda/2\pi}\gg1,\qquad\lambda=\frac{h}{p} . \tag{8.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $S$ | characteristic action of the motion | J s |
| $p$ | characteristic momentum | $\text{kg m s}^{-1}$ |
| $\ell$ | length over which the potential or the confinement varies | m |
| $\lambda$ | de Broglie wavelength | m |

A 1 g mass moving at 1 cm/s over 1 cm has $S/\hbar\approx10^{27}$. The electron in the ground state of hydrogen has root-mean-square momentum $\hbar/a_0$, one reduced wavelength per Bohr radius, and is as far from the ray limit as a wave can be.

### 8.2 The thermal de Broglie wavelength

For a gas at temperature $T$ the momentum scale is thermal, $p\sim\sqrt{mk_BT}$. The precise definition comes from counting states. Using (4.8) and the Gaussian integral, the partition function of one free particle in a volume $V$ is

$$
Z_1=\frac{V}{(2\pi\hbar)^3}\int d^3p\;e^{-p^2/2mk_BT}=\frac{V}{\lambda_{th}^3},\qquad\lambda_{th}=\frac{h}{\sqrt{2\pi mk_BT}} . \tag{8.3}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $Z_1$ | single-particle partition function: the effective number of thermally accessible states | dimensionless |
| $\lambda_{th}$ | thermal de Broglie wavelength | m |
| $T$ | temperature | K |
| $k_B$ | Boltzmann constant, $1.380649\times10^{-23}$ J/K (exact) | J/K |

With $N$ particles sharing $V/\lambda_{th}^3$ accessible states, quantum statistics matters when the states are not sparsely occupied:

$$
n\,\lambda_{th}^3\gtrsim1,\qquad n=N/V . \tag{8.4}
$$

**Symbols**

- $n$: number density ($\text{m}^{-3}$). $n\lambda_{th}^3$ is the **degeneracy parameter**; equivalently, $\lambda_{th}$ is compared with the interparticle spacing $n^{-1/3}$.

An ideal Bose gas condenses at $n\lambda_{th}^3=\zeta(3/2)\approx2.612$; an electron gas is degenerate when $T$ is below the Fermi temperature $T_F=\hbar^2(3\pi^2n)^{2/3}/2m_ek_B$ (Module 11). Script 2 tabulates $\lambda_{th}$ from electrons to dust grains:

| Object | Mass (kg) | $\lambda_{th}$ at 300 K | $\lambda_{th}$ at 1 μK | Size |
|---|---|---|---|---|
| electron | $9.11\times10^{-31}$ | 4.30 nm | 74.5 μm | point-like |
| neutron | $1.67\times10^{-27}$ | 1.00 Å | 1.74 μm | ~1 fm |
| $^4$He atom | $6.65\times10^{-27}$ | 0.50 Å | 0.87 μm | ~1 Å |
| $^{87}$Rb atom | $1.44\times10^{-25}$ | 0.11 Å | 0.19 μm | ~5 Å |
| C$_{60}$ | $1.20\times10^{-24}$ | 3.8 pm | 65 nm | 0.7 nm |
| 100 nm silica sphere | $1.15\times10^{-18}$ | 3.8 fm | 66 pm | 100 nm |
| 1 μm silicate grain | $1.39\times10^{-15}$ | 0.11 fm | 1.9 pm | 1 μm |

A small $\lambda_{th}$ means that a *thermal* state is indistinguishable from a classical ensemble. It does not forbid preparing a non-thermal quantum state of a heavy object; the practical obstacle is decoherence (Module 14), and interference has been observed for particles of more than $10^5$ atomic mass units (Applications).

### 8.3 Level spacing compared with $k_BT$

For a bound degree of freedom the test is the level spacing. A mode of angular frequency $\omega$ in equilibrium at temperature $T$ holds a mean number of quanta

$$
\bar n=\frac{1}{e^{\hbar\omega/k_BT}-1} . \tag{8.6}
$$

**Symbols**

- $\bar n$: mean number of quanta (Bose–Einstein or Planck occupation; derived in Module 04).
- $\hbar\omega$: level spacing of the mode (J).

For $\hbar\omega\ll k_BT$, $\bar n\approx k_BT/\hbar\omega\gg1$, the energy is $k_BT$ (equipartition) and the mode is classical. For $\hbar\omega\gg k_BT$ the mode is frozen in its ground state and drops out of the heat capacity. At 300 K, $k_BT=25.85$ meV: molecular rotations ($\sim10^{-3}$ eV) are classical, the N$_2$ stretch (0.289 eV) is frozen, and electronic excitations (eV) are absent, which is why air has $C_V=\tfrac52R$ per mole. By the same test, lattice vibrations of mantle silicates (Debye temperatures of order $10^3$ K) are nearly classical at lower-mantle temperatures but not at room temperature.

### 8.4 Units of energy, and atomic units

The electronvolt, $1\ \text{eV}=1.602176634\times10^{-19}$ J (exact), is the natural unit for atoms and solids. Equivalents of 1 eV: temperature $E/k_B=11\,604.5$ K; frequency $E/h=241.80$ THz; vacuum wavelength $hc/E=1239.84$ nm; wavenumber $8065.5\ \text{cm}^{-1}$; per mole, 96.485 kJ/mol. Also $1\ \text{eV/Å}^3=160.2$ GPa, which is why pressures of order 100 GPa in planetary interiors are enough to rearrange electronic structure.

Atomic scales follow from dimensional analysis. An electron bound by the Coulomb attraction $e^2/4\pi\varepsilon_0r$ and confined to a region of size $r$ has momentum $\sim\hbar/r$ by (8.1), so its energy is roughly $E(r)=\hbar^2/2m_er^2-e^2/4\pi\varepsilon_0r$. Minimising over $r$ gives the unique length and energy that can be built from $\hbar$, $m_e$ and $e^2/4\pi\varepsilon_0$:

$$
a_0=\frac{4\pi\varepsilon_0\hbar^2}{m_ee^2}=0.529177\ \text{Å},\qquad E_h=\frac{\hbar^2}{m_ea_0^2}=\frac{e^2}{4\pi\varepsilon_0a_0}=27.2114\ \text{eV},\qquad E(a_0)=-\tfrac12E_h=-13.606\ \text{eV}. \tag{8.8}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $a_0$ | Bohr radius | m |
| $E_h$ | Hartree energy; $E_h/2$ is the Rydberg energy, the binding energy of hydrogen | J |
| $e$ | elementary charge | C |
| $\varepsilon_0$ | vacuum permittivity | F/m |
| $m_e$ | electron mass | kg |

That the crude estimate reproduces the exact ground-state energy is a coincidence; that it gives the right scale is not. Without $\hbar$, nothing sets the size of an atom. **Atomic units** set $\hbar=m_e=e=4\pi\varepsilon_0=1$, so lengths are in $a_0$, energies in $E_h$, times in $\hbar/E_h=24.19$ as, and velocities in $a_0E_h/\hbar=2.188\times10^6$ m/s.

That velocity, relative to $c$, is the **fine-structure constant**, the one dimensionless number in the problem:

$$
\alpha=\frac{e^2}{4\pi\varepsilon_0\hbar c}\approx\frac{1}{137.036} . \tag{8.10}
$$

**Symbols**

- $\alpha$: dimensionless strength of the electromagnetic interaction; $c$: speed of light (m/s).

It orders the scales of atomic physics: lengths $r_e:\lambda_C/2\pi:a_0=\alpha^2:\alpha:1$ (classical electron radius 2.82 fm, reduced Compton wavelength 386 fm, Bohr radius), and energies $m_ec^2:E_h=1:\alpha^2$ (511 keV against 27.2 eV), with fine structure smaller by a further $\alpha^2$ (Module 06). Because $\alpha\ll1$ the electron in hydrogen is non-relativistic, and relativistic effects can be added later as perturbations.

## Worked examples

### Example 1. The Earth's normal modes in Dirac notation, and why they are classical

*Given.* A non-rotating elastic Earth model with density $\rho(\mathbf{x})$ and elastic operator $\mathcal{L}$ (including boundary conditions), driven at angular frequency $\omega$ by a body-force density $\mathbf{f}(\mathbf{x})$: $(\mathcal{L}-\rho\omega^2)\mathbf{s}=\mathbf{f}$. The mode $_0S_2$ has period 3233 s.

*Mode sum as a resolvent.* Use the inner product (2.2) and write fields as kets. The operator $\hat H_\rho=\rho^{-1}\mathcal{L}$ is self-adjoint in this inner product, with $\hat H_\rho\lvert k\rangle=\omega_k^2\lvert k\rangle$ and $\langle k\vert k'\rangle_\rho=\delta_{kk'}$ (so the eigenfunctions $\mathbf{s}_k$ carry units $\text{kg}^{-1/2}$). The equation of motion is $(\hat H_\rho-\omega^2)\lvert s\rangle=\lvert\rho^{-1}f\rangle$. Inserting the identity (4.1) and using (5.3) with $z=\omega^2$,

$$
\lvert s\rangle=\sum_k\frac{\lvert k\rangle\,\langle k\vert\rho^{-1}f\rangle_\rho}{\omega_k^2-\omega^2},\qquad\langle k\vert\rho^{-1}f\rangle_\rho=\int_V\mathbf{s}_k^*(\mathbf{x})\cdot\mathbf{f}(\mathbf{x})\,d^3x .
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\lvert s\rangle$ | displacement response $\mathbf{s}(\mathbf{x})$ at angular frequency $\omega$ | m |
| $\lvert k\rangle$ | normal mode $\mathbf{s}_k(\mathbf{x})$ with eigenfrequency $\omega_k$; $k$ stands for all mode labels | $\text{kg}^{-1/2}$ |
| $\mathbf{f}(\mathbf{x})$ | body-force density | $\text{N m}^{-3}$ |
| $\langle\cdot\vert\cdot\rangle_\rho$ | the density-weighted inner product (2.2) | |

This is the normal-mode summation formula: each mode is excited by the projection of the force onto it, and the response has poles at the eigenfrequencies. The quantum resolvent (5.3) is the same object with $\hat H_\rho\to\hat H$ and $\omega^2\to E$.

*Are the modes quantum oscillators?* Each mode is a harmonic oscillator, so its energy is quantised in units of $\hbar\omega_k$ (Module 04). For $_0S_2$:

$$
\hbar\omega=\frac{h}{3233\ \text{s}}=2.05\times10^{-37}\ \text{J}=1.28\times10^{-18}\ \text{eV}.
$$

Even if the only excitation were thermal, at a representative mantle temperature of 3000 K ($k_BT=0.259$ eV), (8.6) gives $\bar n\approx k_BT/\hbar\omega=2.0\times10^{17}$ quanta. The discreteness of the energy is a correction of relative size $1/\bar n\sim10^{-17}$. Seismology is the $\bar n\to\infty$ limit of a quantum theory of $\sim10^{50}$ atoms and loses nothing by ignoring the fact.

### Example 2. Five gases: which are quantum?

*Given.* Number density and temperature for each system; compute $\lambda_{th}$ from (8.3), the spacing $n^{-1/3}$ and the degeneracy parameter (8.4). Values from script 2.

| System | $n$ ($\text{m}^{-3}$) | $T$ (K) | $\lambda_{th}$ | $n^{-1/3}$ | $n\lambda_{th}^3$ |
|---|---|---|---|---|---|
| N$_2$ in air at 1 atm | $2.45\times10^{25}$ | 300 | 0.19 Å | 34 Å | $1.7\times10^{-7}$ |
| Liquid $^4$He (146 kg/m³) | $2.20\times10^{28}$ | 2.17 | 5.9 Å | 3.6 Å | 4.6 |
| $^{87}$Rb vapour in a trap | $1.0\times10^{20}$ | $4.0\times10^{-7}$ | 0.30 μm | 0.22 μm | 2.6 |
| Conduction electrons in Cu | $8.47\times10^{28}$ | 300 | 4.3 nm | 2.3 Å | $6.8\times10^{3}$ |
| Electrons in the outer core (1 per Fe atom, 11 000 kg/m³) | $1.19\times10^{29}$ | 5000 | 1.05 nm | 2.0 Å | 140 |

*Reading the table.* Air is classical by seven orders of magnitude. Liquid helium at its superfluid transition and trapped rubidium at 400 nK both sit near $n\lambda_{th}^3=\zeta(3/2)$: the ideal-gas condensation temperature is 398 nK for the rubidium density, and 3.15 K for helium against the observed 2.17 K (the difference is due to interactions). Copper's electrons are deeply degenerate: the Fermi energy is $E_F=7.03$ eV, $T_F=8.2\times10^4$ K, $T/T_F=0.004$.

The outer core is the geophysically interesting case. Taking one to eight itinerant electrons per iron atom gives $E_F$ between 9 and 35 eV and $T_F$ between $1\times10^5$ and $4\times10^5$ K, so $T/T_F\le0.05$ at 5000 K. The free-electron model is crude for a transition metal, but the conclusion is robust: the electrons that carry heat and current in the core are a degenerate quantum fluid, and the conductivities that control the geodynamo cannot be estimated classically, even at 5000 K.

### Example 3. A rubidium wave packet: Fourier transform and Fresnel propagation

*Given.* A $^{87}$Rb atom ($m=1.443\times10^{-25}$ kg) in the Gaussian state (7.6) with $\sigma=1.0$ μm, having absorbed one photon of wavelength 780.24 nm so that $p_0=\hbar k_L$ with $k_L=8.053\times10^6$ rad/m. Find the momentum spread, and the position and width after $t=10$ ms of free flight.

*Momentum space.* From (7.6), $\sigma_p=\hbar/2\sigma=5.27\times10^{-29}\ \text{kg m s}^{-1}$, a velocity spread $\sigma_v=\sigma_p/m=0.365$ mm/s. The recoil velocity is $v_r=\hbar k_L/m=5.885$ mm/s, so $\sigma_p/p_0=0.062$: the packet is narrow compared with one photon momentum, the condition for resolved momentum states in an atom interferometer (Module 17).

*Propagation.* Apply (7.7) to (7.6). The $x'$ integral is of the form (7.3) with

$$
a=\frac{1}{4\sigma^2}-\frac{im}{2\hbar t},\qquad b=\frac{ip_0}{\hbar}-\frac{imx}{\hbar t},
$$

**Symbols**

- $a$ ($\text{m}^{-2}$) and $b$ ($\text{m}^{-1}$): the coefficients of (7.3) for this integral, with $x'$ the integration variable; $x$: observation point (m); $t$: time of flight (s).

Here $\operatorname{Re}a>0$, so the integral converges absolutely. Then $\lvert\psi(x,t)\rvert^2\propto\exp\big(\operatorname{Re}(b^2/2a)\big)$. Writing $\tau=2m\sigma^2/\hbar$, one has $1/a=4\sigma^2(1+i\tau/t)/(1+\tau^2/t^2)$ and $b^2=-(m/\hbar t)^2(x-p_0t/m)^2$, so

$$
\operatorname{Re}\frac{b^2}{2a}=-\frac{(x-p_0t/m)^2}{2\sigma^2(1+t^2/\tau^2)} ,
$$

a Gaussian centred on the classical position with the width (7.8). Numbers: $\tau=2m\sigma^2/\hbar=2.74$ ms; at $t=10$ ms the centre has moved $v_rt=58.8$ μm and $\sigma(t)=1.0\ \mu\text{m}\times\sqrt{1+(10/2.737)^2}=3.79$ μm. Script 4 reproduces both by direct quadrature of the Fresnel kernel. In beam language $\tau$ is the Rayleigh range: for $t\gg\tau$ the width grows as $\sigma_vt$ and the density profile is the momentum distribution. Time-of-flight imaging of cold atoms is far-field diffraction.

### Example 4. Two spins: the hydrogen hyperfine levels by Kronecker products

*Given.* The ground state of hydrogen has an electron spin and a proton spin, each a two-state system. Their magnetic interaction is $\hat H=(A/4)\,(\sigma_x\otimes\sigma_x+\sigma_y\otimes\sigma_y+\sigma_z\otimes\sigma_z)$ with $A/h=1420.405\,751\,768$ MHz (the origin of this Hamiltonian is in Module 06; here it is an exercise in tensor products). Find the levels.

*Matrices.* In the basis $\lvert{\uparrow\uparrow}\rangle,\lvert{\uparrow\downarrow}\rangle,\lvert{\downarrow\uparrow}\rangle,\lvert{\downarrow\downarrow}\rangle$ (electron first), with the Pauli matrices $\sigma_x=\begin{pmatrix}0&1\\1&0\end{pmatrix}$, $\sigma_y=\begin{pmatrix}0&-i\\i&0\end{pmatrix}$, $\sigma_z=\begin{pmatrix}1&0\\0&-1\end{pmatrix}$, the Kronecker products (6.3) give

$$
\sigma_x\otimes\sigma_x+\sigma_y\otimes\sigma_y+\sigma_z\otimes\sigma_z=\begin{pmatrix}1&0&0&0\\0&-1&2&0\\0&2&-1&0\\0&0&0&1\end{pmatrix}.
$$

**Symbols**

- $A$: hyperfine coupling energy (J); $\lvert{\uparrow}\rangle,\lvert{\downarrow}\rangle$: eigenvectors of $\sigma_z$ with eigenvalues $\pm1$.

The $zz$ term supplies the diagonal; $\sigma_x\otimes\sigma_x+\sigma_y\otimes\sigma_y$ exchanges $\lvert{\uparrow\downarrow}\rangle\leftrightarrow\lvert{\downarrow\uparrow}\rangle$ with amplitude 2 and annihilates the other two. The matrix is $2\,\mathrm{SWAP}-\mathbb{1}$, where SWAP exchanges the two spins, so its eigenvalues are $+1$ on symmetric vectors and $-3$ on the antisymmetric one:

- $E=+A/4$, threefold: $\lvert{\uparrow\uparrow}\rangle$, $\lvert{\downarrow\downarrow}\rangle$, $(\lvert{\uparrow\downarrow}\rangle+\lvert{\downarrow\uparrow}\rangle)/\sqrt2$;
- $E=-3A/4$: $(\lvert{\uparrow\downarrow}\rangle-\lvert{\downarrow\uparrow}\rangle)/\sqrt2$.

*Numbers.* The splitting is $A=h\times1420.4$ MHz $=5.874\ \mu$eV, a wavelength $c/\nu=21.106$ cm: the 21 cm line of radio astronomy and the transition of the hydrogen maser. Since $A/k_B=0.068$ K, by the criterion of Section 8.3 the four states are almost equally populated in any astrophysical gas; even at 2.725 K the upper-to-lower ratio is $3e^{-0.025}=2.93$.

*What to notice.* The ground state is not a product: its coefficient matrix $c_{mn}=\frac{1}{\sqrt2}\begin{pmatrix}0&1\\-1&0\end{pmatrix}$ has rank 2. The lowest-energy state of the most common atom in the universe is an entangled state of its two constituents' spins.

## Applications

**How large can a quantum object be?** Interferometers use a beam of well-defined velocity, with de Broglie wavelength $h/mv$. Arndt and co-workers observed diffraction of C$_{60}$ in 1999 ($\lambda\approx2.5$ pm at 220 m/s). Fein et al. (2019) reported interference of molecules of more than 25 000 atomic mass units, about 2000 atoms. Pedalino et al. (published January 2026) reported interference of sodium clusters of more than 7000 atoms and 170 000 atomic mass units, for which $h/mv$ is 10 to 22 fm, more than five orders of magnitude smaller than the particle itself (about 8 nm). As of 2026 this is the largest mass for which matter-wave interference has been reported, and no departure from quantum mechanics has been seen (Module 29).

**Constants as definitions.** Since 20 May 2019 the SI fixes $h$, $e$, $k_B$ and $N_A$ exactly, so $\hbar=1.054\,571\,817\ldots\times10^{-34}$ J s is a defined number. The fine-structure constant must still be measured. The two most precise atom-recoil determinations, $\alpha^{-1}=137.035\,999\,046(27)$ (caesium; Parker et al. 2018) and $137.035\,999\,206(11)$ (rubidium; Morel et al. 2020), differ by about five standard deviations, an unresolved discrepancy as of 2026. The electron magnetic-moment measurement of Fan et al. (2023), combined with QED theory, gives $137.035\,999\,166(15)$, between the two; the CODATA 2022 recommended value is $137.035\,999\,177(21)$. Module 21 explains how a magnetic moment determines $\alpha$.

**Geophysical instruments.** A proton-precession magnetometer measures the level spacing of the proton spin in the ambient field: $\gamma_p/2\pi=42.577$ MHz/T, so 50 μT gives 2129 Hz. Here $\hbar\omega/k_BT=3.4\times10^{-10}$ at 300 K and the equilibrium polarisation is only $1.7\times10^{-10}$, which is why the sample must be pre-polarised (Module 05). Optically pumped magnetometers, SQUIDs, superconducting gravimeters and atom-interferometer gravimeters are treated in Module 17.

**Shared numerical methods.** The split-operator method for the Schrödinger equation (Feit, Fleck and Steiger 1982) and split-step Fourier migration (Stoffa et al. 1990) are both the splitting (5.13). The split-step Fourier idea itself dates from the 1970s, when it was introduced for the parabolic wave equation in underwater acoustics and for laser-beam propagation. The Fourier pseudo-spectral method entered seismic modelling (Kosloff and Baysal 1982) and quantum dynamics (Kosloff and Kosloff 1983) within a year, with Dan Kosloff an author of both papers.

## Computational lab

Run each script from the repository root, for example `.venv/bin/python modules/00-orientation/code/01_operators_on_a_grid.py`.

**`01_operators_on_a_grid.py`** builds $\hat x$ and $\hat p$ for an electron in a harmonic well ($\hbar\omega=0.1$ eV) on a periodic grid, with $\hat p$ from central differences and from the Fourier derivative, and in a truncated oscillator basis. It verifies that $\operatorname{Tr}[X,P]=0$ in every case, that $[X,P]/i\hbar$ nevertheless acts as the identity on a smooth Gaussian (to $O(h^2)$ for finite differences, to rounding error for the spectral operator), that the Weyl relation (5.17) holds exactly on the grid, and that oscillator eigenvalues converge as $h^2$ and spectrally. It also applies the grid resolvent $(z-\hat p^2/2m)^{-1}$ to a Gaussian source at complex energy $z=(0.10+0.05i)$ eV and confirms that the result is the outgoing Green's function (5.4a), not the incoming one.

![Commutator of grid operators](figures/commutator_on_grid.png)

*Left:* the finite-difference commutator is a two-point average with large wrap-around corner elements (colour scale saturated). *Centre:* eigenvalues of $[X,P]/i\hbar$. For central differences they fill $[-1,1]$ as $\cos kh$, plus two wrap-around outliers; the spectral and truncated-oscillator commutators have most eigenvalues at $+1$ and a few large outliers. Every set sums to zero. *Right:* error of the lowest six oscillator levels. Try: replace the three-point Laplacian by $P_{\rm fd}^2/2m$ and explain the spurious degeneracy (the centred first difference cannot see the sawtooth).

**`02_quantum_scales.py`** rebuilds atomic units from SI constants (and recovers $a_0$ and $-E_h/2$ by minimising the estimate $E(r)$ of Section 8.4 numerically), prints the unit conversions of Section 8.4, checks the state-counting integral (8.3) by quadrature, and produces the tables of Section 8.2 and Example 2 and a comparison of level spacings with $k_BT$ over 22 orders of magnitude. The numbers quoted in Section 8 and in Worked examples 1 and 2 are asserted in the script.

![Thermal de Broglie wavelength](figures/thermal_de_broglie.png)

*Thermal de Broglie wavelength against mass at 300 K, 4.2 K and 1 μK (lines), with $\lambda_{th}$ at 300 K (circles) and the physical size (squares) of each object. For everything heavier than a helium atom the room-temperature thermal wavelength is smaller than the object itself.*

![Level spacing against thermal energy](figures/level_spacing_vs_kT.png)

*Level spacing $\Delta E$ of eight systems (bars, eV) against $k_BT$ at 2.725 K, 300 K and 5000 K (dashed lines). A bar that ends to the left of a line is a classical degree of freedom at that temperature; one that ends to the right is frozen out.*

Try: add the electrons of a white dwarf ($n_e\sim10^{36}\ \text{m}^{-3}$, $T\sim10^7$ K).

**`03_bch_and_operator_exponentials.py`** checks the Hadamard lemma (5.9) term by term, measures the error of the BCH series (5.12) truncated at each order (it must scale as $\epsilon^{n+1}$), checks the third-order term of the symmetric product (5.13b) and the absence of even-order terms, verifies the terminating case (5.11) on the Heisenberg algebra, and compares Lie–Trotter and Strang splitting (5.13) with the exact propagator. (The Strang step in the script puts the potential outside, $e^{\hat B/2n}e^{\hat A/n}e^{\hat B/2n}$ in the notation of (5.13b), which needs one FFT pair per step; the order of accuracy is the same.)

![BCH and splitting errors](figures/bch_and_splitting.png)

*Left:* error of the Hadamard series against the number of nested commutators kept. *Centre:* BCH truncation error against $\epsilon$; the slopes are 2, 3, 4, 5. *Right:* state error of Lie–Trotter (slope $-1$) and Strang (slope $-2$) splitting against the number of steps.

The script also demonstrates a trap. Over exactly one oscillator period Lie–Trotter appears second-order accurate. The reason is the identity $(e^{\hat A}e^{\hat B})^n=e^{-\hat B/2}(e^{\hat B/2}e^{\hat A}e^{\hat B/2})^ne^{\hat B/2}$: the Lie–Trotter product is the Strang product conjugated by half a step, and after one period the propagator is $-\mathbb{1}$ on the low-lying states, so the conjugation does nothing. Do not run convergence tests at special times. Try: a fourth-order composition (Problem 13).

**`04_fourier_gaussian_fresnel.py`** implements the convention (7.1) with an FFT (note the phase factor for a grid that does not start at $x=0$), checks (7.3) for complex coefficients and its Fresnel limit (7.4), propagates the rubidium packet of Example 3 with the kernel (7.7) and, independently, by multiplying $\tilde\psi(p)$ by $e^{-ip^2t/2m\hbar}$, shows the nascent delta function (4.9), and checks (7.5) and Wick's theorem in two dimensions.

![Fourier, Gaussian and Fresnel checks](figures/fourier_gaussian_fresnel.png)

*Top left:* momentum density of the packet from the FFT against (7.6). *Top right:* the truncated Fresnel integral spiralling into $\sqrt{i\pi}$. *Bottom left:* the packet at $t=0$ and after 10 ms. *Bottom right:* the kernel (4.9) for three box lengths. Try: coarsen the source grid until the Fresnel quadrature fails (the kernel's local wavenumber $m(x-x')/\hbar t$ must be sampled); enlarge the FFT box until the propagated packet no longer wraps around its periodic boundary.

## Common pitfalls

- **Treating $\lvert x\rangle$ or $\lvert p\rangle$ as states.** They are not normalisable. Probabilities come from wave packets; $\langle x\vert x\rangle$ is not a number.
- **Forgetting that delta-normalised kets have units.** A missing $\sqrt{2\pi\hbar}$ is usually a mismatch between box and continuum normalisation.
- **Calling an operator self-adjoint because integration by parts works.** The boundary terms and the domain decide (Section 2.2).
- **Using $e^{\hat A}e^{\hat B}=e^{\hat A+\hat B}$.** It requires $[\hat A,\hat B]=0$. Equation (5.11) applies only when the commutator commutes with both operators.
- **Trusting finite-matrix intuition for $\hat x$ and $\hat p$.** Traces and norms behave differently in infinite dimension (Section 5.8).
- **Mixing Fourier conventions.** Check the sign of $i\omega t$ and the placement of $2\pi$ before importing a formula from the seismological or optical literature.
- **Applying (7.3) on the wrong branch.** For complex $a$ use the principal square root; the Fresnel phase is $e^{+i\pi/4}$ for $\alpha>0$ and $e^{-i\pi/4}$ for $\alpha<0$.
- **Confusing the direct sum with the tensor product.** Adding a second particle multiplies the dimension of the state space.
- **Reading a small thermal wavelength as "cannot be quantum".** It says the thermal state is classical, not that coherent superpositions cannot be prepared.

## Summary

| Equation | Meaning |
|---|---|
| $\langle f,g\rangle=\int f^*g\,w\,dx$ (2.1) | Inner product; antilinear in the first slot |
| $\langle\phi\rvert\hat A\lvert\psi\rangle^*=\langle\psi\rvert\hat A^\dagger\lvert\phi\rangle$ (3.1) | Rule for adjoints in Dirac notation |
| $\sum_n\lvert n\rangle\langle n\rvert=\mathbb{1}$, $\int dx\,\lvert x\rangle\langle x\rvert=\mathbb{1}$ (4.1, 4.4) | Completeness, discrete and continuous |
| $\langle x\vert p\rangle=e^{ipx/\hbar}/\sqrt{2\pi\hbar}$ (4.6) | Plane wave; Fourier transform as a change of basis |
| $\sum_n\to(L/2\pi\hbar)\int dp$ (4.8) | One state per phase-space cell $h$ |
| $\hat A=\sum_aa\hat P_a$, $f(\hat A)=\sum_af(a)\hat P_a$ (5.1, 5.2) | Spectral decomposition and functions of operators |
| $\hat G^{\pm}(E)=(E\pm i\epsilon-\hat H)^{-1}$ (5.3, 5.4) | Resolvent: poles at bound states, cut on the continuum; $+i\epsilon$ selects the retarded (outgoing) Green's function |
| $e^{-ia\hat p/\hbar}\psi(x)=\psi(x-a)$ (5.5) | Momentum generates translations |
| $e^{\hat A}\hat Be^{-\hat A}=\hat B+[\hat A,\hat B]+\tfrac1{2!}[\hat A,[\hat A,\hat B]]+\cdots$ (5.9) | Hadamard lemma |
| $e^{\hat A}e^{\hat B}=e^{\hat A+\hat B+\frac12[\hat A,\hat B]}$ if $[\hat A,\hat B]$ is central (5.11) | Terminating BCH formula |
| $(e^{\hat A/n}e^{\hat B/n})^n\to e^{\hat A+\hat B}$ (5.13) | Trotter splitting; error $O(1/n)$, or $O(1/n^2)$ when symmetrised |
| $[\hat x,\hat p]=i\hbar$ (5.14); $\operatorname{Tr}[X,P]=0$ (5.15) | Canonical commutator; impossible for finite matrices |
| $e^{-ia\hat p/\hbar}e^{iq\hat x/\hbar}=e^{-iaq/\hbar}e^{iq\hat x/\hbar}e^{-ia\hat p/\hbar}$ (5.17) | Weyl form; phase = phase-space area$/\hbar$ |
| $\dim(\mathcal{H}_A\otimes\mathcal{H}_B)=d_Ad_B$ (6.1) | Composite systems: dimensions multiply |
| $\int e^{-ax^2+bx}dx=\sqrt{\pi/a}\,e^{b^2/4a}$ (7.3); $\int e^{i\alpha x^2}dx=\sqrt{i\pi/\alpha}$ (7.4) | Gaussian and Fresnel integrals |
| $\int d^nx\,e^{-\mathbf{x}^{\mathsf T}A\mathbf{x}/2}=(2\pi)^{n/2}/\sqrt{\det A}$ (7.5) | Multivariate Gaussian; $\langle x_ix_j\rangle=(A^{-1})_{ij}$ |
| $S/\hbar\gg1$ (8.1) | Classical (ray) limit |
| $\lambda_{th}=h/\sqrt{2\pi mk_BT}$, $n\lambda_{th}^3\gtrsim1$ (8.3, 8.4) | Quantum degeneracy of a gas |
| $\bar n=1/(e^{\hbar\omega/k_BT}-1)$ (8.6) | Level spacing against $k_BT$ |
| $a_0=4\pi\varepsilon_0\hbar^2/m_ee^2$, $E_h=\hbar^2/m_ea_0^2$, $\alpha=e^2/4\pi\varepsilon_0\hbar c$ (8.8, 8.10) | Atomic scales |

## Further reading

**Textbooks**

- J. J. Sakurai and J. Napolitano, *Modern Quantum Mechanics*, Chapter 1. Dirac notation, bases, position and momentum.
- C. Cohen-Tannoudji, B. Diu and F. Laloë, *Quantum Mechanics*, Volume 1, Chapter II and its complements. The most complete treatment, including tensor products.
- L. E. Ballentine, *Quantum Mechanics: A Modern Development*, Chapter 1. Includes rigged Hilbert space.
- B. C. Hall, *Quantum Theory for Mathematicians* (Springer, 2013). Unbounded operators, the spectral theorem and the Stone–von Neumann theorem, with proofs.
- B. C. Hall, *Lie Groups, Lie Algebras, and Representations* (2nd edition, Springer, 2015), Chapter 5. Proof of the Baker–Campbell–Hausdorff formula.
- F. A. Dahlen and J. Tromp, *Theoretical Global Seismology* (Princeton, 1998). The operator theory of the Earth's normal modes, for comparison.

**Papers**

- G. Bonneau, J. Faraut and G. Valent, "Self-adjoint extensions of operators and the teaching of quantum mechanics", *Am. J. Phys.* **69**, 322 (2001), arXiv:quant-ph/0103153.
- F. Gieres, "Mathematical surprises and Dirac's formalism in quantum mechanics", *Rep. Prog. Phys.* **63**, 1893 (2000), arXiv:quant-ph/9907069.
- R. de la Madrid, "The role of the rigged Hilbert space in quantum mechanics", *Eur. J. Phys.* **26**, 287 (2005), arXiv:quant-ph/0502053.
- A. Wintner, "The unboundedness of quantum-mechanical matrices", *Phys. Rev.* **71**, 738 (1947).
- M. D. Feit, J. A. Fleck and A. Steiger, "Solution of the Schrödinger equation by a spectral method", *J. Comput. Phys.* **47**, 412 (1982).
- D. Kosloff and R. Kosloff, "A Fourier method solution for the time dependent Schrödinger equation as a tool in molecular dynamics", *J. Comput. Phys.* **52**, 35 (1983); D. D. Kosloff and E. Baysal, "Forward modeling by a Fourier method", *Geophysics* **47**, 1402 (1982).
- P. L. Stoffa, J. T. Fokkema, R. M. de Luna Freire and W. P. Kessinger, "Split-step Fourier migration", *Geophysics* **55**, 410 (1990).
- M. Arndt et al., "Wave–particle duality of C$_{60}$ molecules", *Nature* **401**, 680 (1999).
- Y. Y. Fein et al., "Quantum superposition of molecules beyond 25 kDa", *Nature Physics* **15**, 1242 (2019).
- S. Pedalino et al., "Probing quantum mechanics with nanoparticle matter-wave interferometry", *Nature* **649**, 866 (2026); preprint arXiv:2507.21211.
- R. H. Parker et al., "Measurement of the fine-structure constant as a test of the Standard Model", *Science* **360**, 191 (2018); L. Morel et al., "Determination of the fine-structure constant with an accuracy of 81 parts per trillion", *Nature* **588**, 61 (2020); X. Fan et al., "Measurement of the electron magnetic moment", *Phys. Rev. Lett.* **130**, 071801 (2023), arXiv:2209.13084.
- P. J. Mohr, D. B. Newell, B. N. Taylor and E. Tiesinga, "CODATA recommended values of the fundamental physical constants: 2022", *Rev. Mod. Phys.* **97**, 025002 (2025).
