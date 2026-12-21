# Module 05: Angular momentum and spin

## Overview

Angular momentum in quantum mechanics is the theory of how states respond to rotations. Everything in this module follows from one geometric fact, that rotations about different axes do not commute, plus the quantum rule that a symmetry acts on states by a unitary operator. From those two inputs come the commutation relations $[\hat J_x,\hat J_y]=i\hbar\hat J_z$, the quantisation of angular momentum in half-integer multiples of $\hbar$, the spherical harmonics, the existence of spin-½ (an angular momentum with no counterpart in classical wave physics), the rules for combining angular momenta, and the selection rules that decide which matrix elements vanish.

You already own much of the mathematics. The spherical harmonics of the geoid, the geomagnetic field and the Earth's normal modes are the quantum $\lvert\ell,m\rangle$ states in a different normalisation. The $2\ell+1$ degeneracy of a multiplet in a spherically symmetric Earth, its splitting by rotation, and the selection rules for mode coupling are the theorems that give the degeneracy of atomic levels, the Zeeman effect and atomic selection rules; Dahlen and Tromp's *Theoretical Global Seismology* takes its machinery, 3j symbols and all, from Edmonds' *Angular Momentum in Quantum Mechanics*. This module makes the dictionary explicit, including the conversion between the complex harmonics of quantum mechanics and the real $4\pi$-normalised harmonics of geodesy.

What is new is spin. A spin-½ particle in a magnetic field is the simplest non-trivial quantum system and also a working instrument: the proton precession magnetometer, the Overhauser and optically pumped magnetometers on geomagnetic observatories and satellites, NMR logging tools, MRI scanners and the 21 cm line of hydrogen are all applications of the two or three equations in Section 5. The module is the curriculum's reference for rotations: hydrogen ([Module 06](../06-central-potentials-hydrogen/README.md)), symmetry ([Module 10](../10-symmetries/README.md)), entangled spins ([Module 13](../13-density-matrices-entanglement/README.md)) and the Lorentz group ([Module 18](../18-relativistic-qm/README.md)) build on it.

**Prerequisites.** [Module 02](../02-formalism/README.md) (operators, commutators, measurement, the two-level system) and [Module 04](../04-harmonic-oscillator/README.md) (ladder operators). Familiarity with spherical harmonics as used in geophysics is assumed.

**Learning objectives.** After this module you will be able to

- derive the commutation relations from the composition of rotations, and the spectrum and ladder matrix elements from the algebra alone;
- convert spherical-harmonic coefficients between the complex orthonormal convention and the real geodesy, Schmidt and orthonormal conventions;
- explain what a spinor is, why a $2\pi$ rotation changes its sign, and how that has been observed;
- compute precession frequencies, pulse durations, polarisations and signal sizes for spins in real instruments;
- couple two angular momenta and compute Clebsch–Gordan coefficients and 3j symbols;
- rotate a spherical-harmonic expansion with Wigner D-matrices, in active and passive conventions;
- state the Wigner–Eckart theorem, read off selection rules, and recognise it in the splitting and coupling of seismic normal modes.

## Bridge from wave physics

The correspondence with what you know is unusually close.

| Geophysics | Quantum mechanics | Status of the analogy |
|---|---|---|
| Degree $\ell$ and order $m$ of a surface harmonic | Eigenvalues $\hbar^2\ell(\ell+1)$ of $\hat{\mathbf L}^2$ and $\hbar m$ of $\hat L_z$ | Exact; same functions |
| Real harmonics $\bar P_{\ell m}(\cos\theta)\cos m\phi$, $\sin m\phi$, normalised to $4\pi$ | Complex $Y_\ell^m\propto e^{im\phi}$, normalised to 1, Condon–Shortley phase | Exact after the linear map of Section 3.4 |
| Complex $e^{i(m\phi-\omega t)}$ pattern travelling in longitude; $\cos m\phi$ standing pattern | Eigenstate of $\hat L_z$; superposition of $+m$ and $-m$ with $\langle\hat L_z\rangle=0$ | Exact |
| $2\ell+1$ degenerate singlets of a multiplet ${}_nS_\ell$ or ${}_nT_\ell$ in a spherical non-rotating Earth | $2\ell+1$ degenerate $m$ states of a level in a central potential | Exact; both follow from rotational invariance |
| Splitting of a multiplet by the Earth's rotation, linear in $m$ | Zeeman effect | Exact in structure (Worked example 4) |
| Splitting by ellipticity, $\propto 3m^2-\ell(\ell+1)$ | Quadrupole (rank-2 tensor) shifts | Exact in structure |
| Selection rules for coupling by structure of degree $s$ | Wigner–Eckart theorem | Exact; same 3j symbols |
| Toroidal and spheroidal vector harmonics for the displacement field | Total angular momentum $\hat{\mathbf J}=\hat{\mathbf L}+\hat{\mathbf S}$ with spin 1 | Exact (Section 1.3) |
| Rotating a harmonic expansion to a new pole | Wigner D-matrix | Exact |
| Gyroscope precessing under a torque | Larmor precession of $\langle\hat{\mathbf S}\rangle$ | Exact for expectation values |

Three places where the map fails.

1. **The magnitude is quantised, not only the pattern.** For a classical field, $\ell$ and $m$ label the shape of a mode; its amplitude, and so the angular momentum it carries, is continuous. A single particle in the state $\lvert\ell,m\rangle$ carries exactly $\hbar m$ about $z$, and a measurement of $\hat L_z$ on any state returns one of the values $\hbar m$.
2. **The three components cannot be specified together.** $\hat J_x,\hat J_y,\hat J_z$ do not commute, so at most one component (plus the magnitude) can be sharp. No state has the vector "pointing along $z$".
3. **Spin-½ has no classical wave counterpart.** A scalar field has spin 0, a vector field (elastic displacement, the electromagnetic field) spin 1, a symmetric traceless tensor field (deviatoric strain) spin 2. All return to themselves under a $2\pi$ rotation. A spin-½ wavefunction changes sign. No tensor field does this; the objects that do are spinors, and they are possible because quantum states are defined only up to a phase (Section 4).

## 1. Rotations and their generators

### 1.1 How a rotation acts on a wavefunction

Let $R(\hat{\mathbf n},\theta)$ be the right-handed rotation by angle $\theta$ about the unit vector $\hat{\mathbf n}$, a real orthogonal $3\times3$ matrix with unit determinant. Rotating a system *actively* by $R$ carries the value of a scalar wavefunction at $\mathbf x$ to the point $R\mathbf x$, so

$$
\bigl(\hat U(R)\psi\bigr)(\mathbf x)=\psi(R^{-1}\mathbf x). \tag{1.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $R$ | rotation matrix, element of the group SO(3) | dimensionless |
| $\hat U(R)$ | unitary operator on Hilbert space that implements the rotation $R$ | dimensionless |
| $\hat{\mathbf n}$, $\theta$ | rotation axis (unit vector) and angle | dimensionless, rad |

This is the operation of rotating a map of geoid heights. $\hat U(R)$ is unitary, and $\hat U(R_1)\hat U(R_2)=\hat U(R_1R_2)$. Rotations in this curriculum are active unless stated; rotating the coordinate axes by $R$ (the passive view, common in geodesy) is the same as rotating the field by $R^{-1}$.

For an infinitesimal rotation $R^{-1}\mathbf x=\mathbf x-\delta\theta\,\hat{\mathbf n}\times\mathbf x$, so to first order

$$
\psi(\mathbf x-\delta\theta\,\hat{\mathbf n}\times\mathbf x)
=\psi-\delta\theta\,(\hat{\mathbf n}\times\mathbf x)\cdot\nabla\psi
=\Bigl[1-\frac{i}{\hbar}\,\delta\theta\,\hat{\mathbf n}\cdot\hat{\mathbf L}\Bigr]\psi,
\qquad
\hat{\mathbf L}=\hat{\mathbf x}\times\hat{\mathbf p}=-i\hbar\,\mathbf x\times\nabla . \tag{1.2}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\delta\theta$ | infinitesimal rotation angle | rad |
| $\hat{\mathbf L}$ | orbital angular momentum operator | J s |
| $\hat{\mathbf p}=-i\hbar\nabla$ | momentum operator (Module 02) | kg m/s |

The step uses $(\hat{\mathbf n}\times\mathbf x)\cdot\nabla=\hat{\mathbf n}\cdot(\mathbf x\times\nabla)$. The generator of rotations of a scalar wavefunction is the quantised $\mathbf x\times\mathbf p$, as $\hat{\mathbf p}$ generates translations and $\hat H$ time evolution. Composing infinitesimal rotations about a fixed axis gives an exponential.

For a general system, one whose states are not scalar wavefunctions, we *define* the angular momentum $\hat{\mathbf J}$ as the generator of rotations:

$$
\hat U(\hat{\mathbf n},\theta)=\exp\!\Bigl(-\frac{i}{\hbar}\,\theta\,\hat{\mathbf n}\cdot\hat{\mathbf J}\Bigr). \tag{1.3}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\hat{\mathbf J}=(\hat J_x,\hat J_y,\hat J_z)$ | total angular momentum: three Hermitian operators, the generators of rotations | J s |

Unitarity of $\hat U$ makes $\hat{\mathbf J}$ Hermitian; $\hbar$ gives it the units of angular momentum.

### 1.2 The commutation relations are the geometry of rotations

Rotations about different axes do not commute, and the amount by which they fail to commute is itself a rotation. Write a rotation of Cartesian vectors as $R_i(\theta)=\exp(\theta G_i)$ with the antisymmetric generator matrices $(G_i)_{jk}=-\epsilon_{ijk}$. Direct multiplication gives $[G_x,G_y]=G_z$ and cyclic permutations. Expanding to second order in a small angle $\varepsilon$,

$$
R_x(\varepsilon)\,R_y(\varepsilon)\,R_x(-\varepsilon)\,R_y(-\varepsilon)=\mathbb 1+\varepsilon^2[G_x,G_y]+O(\varepsilon^3)=R_z(\varepsilon^2)+O(\varepsilon^3).
$$

**Symbols**

- $G_i$: $3\times3$ real antisymmetric matrices generating rotations of Cartesian vectors about axis $i$ (dimensionless); $\epsilon_{ijk}$ is the Levi-Civita symbol.
- $\varepsilon$: small rotation angle (rad).

The unitary operators must compose in the same way (up to a phase, which can be removed for this group; Section 4.3 returns to the phase). Inserting (1.3), the left side is $\mathbb 1-\varepsilon^2[\hat J_x,\hat J_y]/\hbar^2$ and the right side is $\mathbb 1-i\varepsilon^2\hat J_z/\hbar$. Hence

$$
[\hat J_i,\hat J_j]=i\hbar\,\epsilon_{ijk}\,\hat J_k . \tag{1.4}
$$

Repeated indices are summed. Equation (1.4) holds for every quantum system, whatever its internal structure, because it encodes only the structure of the rotation group. $\hat{\mathbf L}=\hat{\mathbf x}\times\hat{\mathbf p}$ satisfies it by virtue of $[\hat x_i,\hat p_j]=i\hbar\delta_{ij}$.

### 1.3 Fields with components: where spin 1 was hiding in seismology

Equation (1.1) is right for a scalar. A vector field, such as the elastic displacement $\mathbf s(\mathbf x)$, transforms differently: rotating the field moves each vector to a new point *and* turns it,

$$
\bigl(\hat U(R)\mathbf s\bigr)(\mathbf x)=R\,\mathbf s(R^{-1}\mathbf x),
\qquad
\hat{\mathbf J}=\hat{\mathbf L}+\hat{\mathbf S},
\qquad
(\hat S_i)_{jk}=-i\hbar\,\epsilon_{ijk}. \tag{1.5}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\mathbf s(\mathbf x)$ | a vector field (three Cartesian components at each point) | units of the field |
| $\hat{\mathbf S}$ | spin operator: generates the rotation of the components at a fixed point. $(\hat S_i)_{jk}$ is the $jk$ matrix element, acting on the component index | J s |
| $\hat{\mathbf L}$ | orbital part: generates the transport of the pattern, acting on the argument $\mathbf x$ | J s |

The matrices $\hat S_i=i\hbar G_i$ satisfy (1.4) and $\hat{\mathbf S}^2=2\hbar^2\,\mathbb 1$, which Section 2 identifies as spin $s=1$ (since $s(s+1)=2$). $\hat{\mathbf L}$ and $\hat{\mathbf S}$ commute because they act on different indices.

This is the precise sense in which a vector field "has spin 1". The toroidal and spheroidal vector spherical harmonics of degree $\ell$ are the eigenfunctions of $\hat{\mathbf J}^2$ with $j=\ell$ built by adding orbital angular momentum to spin 1 (Section 6): a toroidal harmonic has orbital quantum number $\ell$, a spheroidal harmonic is a combination of orbital $\ell-1$ and $\ell+1$. The photon is a spin-1 particle in this sense, with one qualification: because the electromagnetic field is transverse and the photon massless, only two of the three spin states occur (helicity $\pm1$, the two circular polarisations; [Module 19](../19-free-quantum-fields/README.md)). A spin-½ particle has a two-component wavefunction on which $\hat{\mathbf S}$ acts as $2\times2$ matrices (Section 4).

### 1.4 Scalar and vector operators, conservation and degeneracy

An observable $\hat{\mathbf V}$ is a *vector operator* if its components rotate like those of a vector, $\hat U^\dagger(R)\hat V_i\hat U(R)=R_{ij}\hat V_j$. For an infinitesimal rotation this is equivalent to

$$
[\hat J_i,\hat V_j]=i\hbar\,\epsilon_{ijk}\,\hat V_k . \tag{1.6}
$$

**Symbols**

- $\hat{\mathbf V}$: any vector operator, for example $\hat{\mathbf x}$, $\hat{\mathbf p}$, $\hat{\mathbf J}$ itself, or a magnetic moment (units of the observable).
- $R_{ij}$: matrix elements of the rotation $R$ (dimensionless).

A *scalar operator* commutes with all three $\hat J_i$. If the Hamiltonian is a scalar, two things follow. Angular momentum is conserved (Heisenberg equation, Module 02). And energy levels are degenerate: if $\lvert\psi\rangle$ is an eigenstate of $\hat H$ then so is $\hat U(R)\lvert\psi\rangle$, with the same energy, for every $R$; Section 2 shows these states span a space of dimension $2j+1$. The $2\ell+1$ singlets of a normal-mode multiplet of a spherically symmetric, non-rotating Earth are degenerate for exactly this reason.

## 2. The angular momentum algebra and its representations

Everything in this section follows from (1.4) alone. The method is the ladder-operator method of [Module 04](../04-harmonic-oscillator/README.md), with one difference: the ladder is bounded at both ends.

### 2.1 Operators

Define

$$
\hat{\mathbf J}^2=\hat J_x^2+\hat J_y^2+\hat J_z^2,
\qquad
\hat J_\pm=\hat J_x\pm i\hat J_y . \tag{2.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\hat{\mathbf J}^2$ | squared magnitude of the angular momentum | $\text{J}^2\,\text{s}^2$ |
| $\hat J_+$, $\hat J_-$ | raising and lowering operators; $\hat J_-=\hat J_+^\dagger$, not Hermitian | J s |

From (1.4),

$$
[\hat{\mathbf J}^2,\hat J_i]=0,\qquad
[\hat J_z,\hat J_\pm]=\pm\hbar\,\hat J_\pm,\qquad
[\hat J_+,\hat J_-]=2\hbar\,\hat J_z, \tag{2.2}
$$

$$
\hat{\mathbf J}^2=\hat J_\mp\hat J_\pm+\hat J_z^2\pm\hbar\,\hat J_z . \tag{2.3}
$$

The first relation in (2.2) says $\hat{\mathbf J}^2$ is a scalar. Since $\hat{\mathbf J}^2$ and $\hat J_z$ commute they have common eigenstates; the choice of $z$ is a convention.

### 2.2 The spectrum

Let $\lvert\lambda,m\rangle$ be a normalised common eigenstate, $\hat{\mathbf J}^2\lvert\lambda,m\rangle=\hbar^2\lambda\lvert\lambda,m\rangle$ and $\hat J_z\lvert\lambda,m\rangle=\hbar m\lvert\lambda,m\rangle$, with $\lambda$ and $m$ dimensionless real numbers.

*Step 1: $m$ is bounded.* $\langle\hat{\mathbf J}^2-\hat J_z^2\rangle=\langle\hat J_x^2+\hat J_y^2\rangle\ge0$, so $\lambda\ge m^2$.

*Step 2: $\hat J_\pm$ move along a ladder.* From (2.2), $\hat J_z\hat J_\pm\lvert\lambda,m\rangle=\hbar(m\pm1)\hat J_\pm\lvert\lambda,m\rangle$, and $\hat J_\pm$ commute with $\hat{\mathbf J}^2$. So $\hat J_\pm\lvert\lambda,m\rangle$ is either zero or an eigenstate with the same $\lambda$ and $m\pm1$.

*Step 3: norms.* Using (2.3),

$$
\bigl\lVert\hat J_\pm\lvert\lambda,m\rangle\bigr\rVert^2=\langle\lambda,m\vert\hat J_\mp\hat J_\pm\vert\lambda,m\rangle=\hbar^2\bigl[\lambda-m(m\pm1)\bigr].
$$

*Step 4: the ladder terminates.* Because of Step 1, repeated raising must stop: there is a largest value $m=j$ with $\hat J_+\lvert\lambda,j\rangle=0$, and by Step 3 this requires $\lambda=j(j+1)$. Repeated lowering must also stop at some smallest value $m=j'$ with $\lambda=j'(j'-1)$. Equating, $j(j+1)=j'(j'-1)$, whose only solution with $j'\le j$ is $j'=-j$. The ladder runs from $-j$ to $j$ in integer steps, so $2j$ is a non-negative integer.

The result:

$$
\hat{\mathbf J}^2\lvert j,m\rangle=\hbar^2 j(j+1)\lvert j,m\rangle,\qquad
\hat J_z\lvert j,m\rangle=\hbar m\lvert j,m\rangle, \tag{2.4}
$$

$$
j\in\Bigl\{0,\tfrac12,1,\tfrac32,2,\dots\Bigr\},\qquad m\in\{-j,-j+1,\dots,j\}. \tag{2.5}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $j$ | angular momentum quantum number; labels a $(2j+1)$-dimensional irreducible representation | dimensionless |
| $m$ | magnetic (azimuthal) quantum number, the eigenvalue of $\hat J_z/\hbar$ | dimensionless |
| $\lvert j,m\rangle$ | normalised common eigenstate of $\hat{\mathbf J}^2$ and $\hat J_z$ | dimensionless |

With the standard (Condon–Shortley) choice that the matrix elements of $\hat J_\pm$ are real and non-negative, Step 3 gives

$$
\hat J_\pm\lvert j,m\rangle=\hbar\sqrt{j(j+1)-m(m\pm1)}\;\lvert j,m\pm1\rangle . \tag{2.6}
$$

Equations (2.4)–(2.6) determine the matrices of $\hat J_x=(\hat J_++\hat J_-)/2$, $\hat J_y=(\hat J_+-\hat J_-)/2i$ and $\hat J_z$ in the $(2j+1)$-dimensional space completely. For $j=1$, in the order $m=1,0,-1$:

$$
\hat J_x=\frac{\hbar}{\sqrt2}\begin{pmatrix}0&1&0\\1&0&1\\0&1&0\end{pmatrix},\quad
\hat J_y=\frac{\hbar}{\sqrt2}\begin{pmatrix}0&-i&0\\i&0&-i\\0&i&0\end{pmatrix},\quad
\hat J_z=\hbar\begin{pmatrix}1&0&0\\0&0&0\\0&0&-1\end{pmatrix}.
$$

These are the matrices $\hat S_i$ of (1.5) written in a different basis (the spherical basis of Section 8.1 instead of the Cartesian one).

### 2.3 What the result means

- **Half-integers are allowed by the algebra.** Section 3 shows that orbital angular momentum uses only integer $j$. Half-integer values occur in nature as spin.
- **The vector never lies along an axis.** In $\lvert j,m\rangle$, $\langle\hat J_x\rangle=\langle\hat J_y\rangle=0$ but $\langle\hat J_x^2+\hat J_y^2\rangle=\hbar^2[j(j+1)-m^2]\ge\hbar^2 j$. The magnitude $\hbar\sqrt{j(j+1)}$ always exceeds the largest projection $\hbar j$; the relative difference is $1/2j$ for large $j$, where the classical vector picture is recovered.
- **Degeneracy.** A scalar Hamiltonian commutes with $\hat J_\pm$, which connect all $m$ in a multiplet, so each level with angular momentum $j$ is at least $(2j+1)$-fold degenerate.

## 3. Orbital angular momentum and spherical harmonics

### 3.1 The operators in spherical coordinates

With colatitude $\theta$ and longitude $\phi$, inserting $\nabla$ in spherical coordinates into $\hat{\mathbf L}=-i\hbar\,\mathbf x\times\nabla$ gives operators that act only on the angles:

$$
\hat L_z=-i\hbar\frac{\partial}{\partial\phi},\qquad
\hat L_\pm=\hbar\,e^{\pm i\phi}\Bigl(\pm\frac{\partial}{\partial\theta}+i\cot\theta\,\frac{\partial}{\partial\phi}\Bigr), \tag{3.1}
$$

$$
\hat{\mathbf L}^2=-\hbar^2\Bigl[\frac{1}{\sin\theta}\frac{\partial}{\partial\theta}\Bigl(\sin\theta\frac{\partial}{\partial\theta}\Bigr)+\frac{1}{\sin^2\theta}\frac{\partial^2}{\partial\phi^2}\Bigr]=-\hbar^2\nabla_1^2 . \tag{3.2}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\theta$ | colatitude (polar angle from $+z$), $0\le\theta\le\pi$ | rad |
| $\phi$ | longitude (azimuth from $+x$ towards $+y$), $0\le\phi<2\pi$ | rad |
| $\nabla_1^2$ | Laplacian on the unit sphere (the surface Laplacian or Beltrami operator of geophysics) | dimensionless |

So $\hat{\mathbf L}^2$ is $-\hbar^2$ times the surface Laplacian, and the full Laplacian splits as

$$
\nabla^2=\frac{1}{r^2}\frac{\partial}{\partial r}\Bigl(r^2\frac{\partial}{\partial r}\Bigr)-\frac{\hat{\mathbf L}^2}{\hbar^2r^2} . \tag{3.3}
$$

**Symbols**

- $r$: radial coordinate (m).

The kinetic energy $-\hbar^2\nabla^2/2m$ therefore contains the centrifugal term $\hat{\mathbf L}^2/2mr^2$, where [Module 06](../06-central-potentials-hydrogen/README.md) starts. The eigenvalue problem $\nabla_1^2Y=-\ell(\ell+1)Y$ is the familiar one for surface harmonics; quantum mechanics identifies $\hbar^2\ell(\ell+1)$ as the squared angular momentum.

### 3.2 Constructing the harmonics with the ladder

Write $\ell$ for $j$ when the angular momentum is orbital, and $Y_\ell^m(\theta,\phi)=\langle\theta,\phi\vert\ell,m\rangle$. The eigenvalue equation for $\hat L_z$ gives the longitude dependence $e^{im\phi}$. The top state satisfies $\hat L_+Y_\ell^\ell=0$, which with (3.1) is the first-order equation $(\partial_\theta-\ell\cot\theta)\Theta=0$ with solution $\Theta\propto\sin^\ell\theta$. Normalising,

$$
Y_\ell^\ell(\theta,\phi)=\frac{(-1)^\ell}{2^\ell\,\ell!}\sqrt{\frac{(2\ell+1)!}{4\pi}}\;\sin^\ell\theta\;e^{i\ell\phi} . \tag{3.4}
$$

A sectoral harmonic is concentrated at the equator with width $\Delta\theta\sim1/\sqrt\ell$: the closest quantum analogue of an equatorial orbit. Applying $\hat L_-$ repeatedly with (2.6) generates the rest. The result is

$$
Y_\ell^m(\theta,\phi)=(-1)^m\sqrt{\frac{2\ell+1}{4\pi}\,\frac{(\ell-m)!}{(\ell+m)!}}\;P_{\ell m}(\cos\theta)\,e^{im\phi}\quad(m\ge0),
\qquad
Y_\ell^{-m}=(-1)^m\bigl(Y_\ell^m\bigr)^* . \tag{3.5}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $Y_\ell^m(\theta,\phi)$ | complex spherical harmonic of degree $\ell$ and order $m$, orthonormal on the unit sphere | dimensionless ($\text{sr}^{-1/2}$) |
| $P_{\ell m}(x)=(1-x^2)^{m/2}\,\dfrac{d^m}{dx^m}P_\ell(x)$ | associated Legendre function **without** the factor $(-1)^m$, as in geodesy; $P_\ell$ is the Legendre polynomial | dimensionless |
| $(-1)^m$ | the Condon–Shortley phase, here attached to $Y_\ell^m$ | dimensionless |

Be careful with software: many libraries (including `scipy.special.lpmv`) put the factor $(-1)^m$ inside the Legendre function instead. The product is the same.

The harmonics are orthonormal and complete on the sphere and have definite parity:

$$
\int Y_{\ell'}^{m'*}\,Y_\ell^m\,d\Omega=\delta_{\ell\ell'}\delta_{mm'}, \tag{3.6}
$$

$$
Y_\ell^m(\pi-\theta,\phi+\pi)=(-1)^\ell\,Y_\ell^m(\theta,\phi) . \tag{3.7}
$$

**Symbols**

- $d\Omega=\sin\theta\,d\theta\,d\phi$: element of solid angle (sr); the integral in (3.6) is over the whole sphere.
- $(\theta,\phi)\to(\pi-\theta,\phi+\pi)$ is the inversion $\mathbf x\to-\mathbf x$, so (3.7) says $Y_\ell^m$ has parity $(-1)^\ell$.

The lowest ones, for reference:

| $\ell$ | $m=0$ | $m=\pm1$ | $m=\pm2$ |
|---|---|---|---|
| 0 | $\sqrt{\dfrac{1}{4\pi}}$ | | |
| 1 | $\sqrt{\dfrac{3}{4\pi}}\cos\theta$ | $\mp\sqrt{\dfrac{3}{8\pi}}\sin\theta\,e^{\pm i\phi}$ | |
| 2 | $\sqrt{\dfrac{5}{16\pi}}\,(3\cos^2\theta-1)$ | $\mp\sqrt{\dfrac{15}{8\pi}}\sin\theta\cos\theta\,e^{\pm i\phi}$ | $\sqrt{\dfrac{15}{32\pi}}\sin^2\theta\,e^{\pm2i\phi}$ |

### 3.3 Why orbital angular momentum is integer

The usual argument is that $e^{im\phi}$ must be single valued, but Section 4 shows that single-valuedness under rotation is not required of quantum states in general. A cleaner argument uses only $[\hat x_i,\hat p_j]=i\hbar\delta_{ij}$. With oscillator operators $\hat a_x=(\hat x/b+ib\hat p_x/\hbar)/\sqrt2$, similarly $\hat a_y$, and $\hat a_\pm=(\hat a_x\mp i\hat a_y)/\sqrt2$, a few lines of algebra give

$$
\hat L_z=\hat x\hat p_y-\hat y\hat p_x=\hbar\bigl(\hat a_+^\dagger\hat a_+-\hat a_-^\dagger\hat a_-\bigr). \tag{3.8}
$$

**Symbols**

- $b$: arbitrary length (m); it drops out of the result.
- $\hat a_\pm$: annihilation operators for right- and left-circular quanta (dimensionless), each obeying $[\hat a,\hat a^\dagger]=1$ as in Module 04.

$\hat L_z$ is $\hbar$ times a difference of number operators, so its eigenvalues are integer multiples of $\hbar$: angular momentum built from positions and momenta cannot be half-integer.

### 3.4 Conversion to real, geodesy-normalised harmonics

Geodesy expands the gravitational potential outside the Earth in real harmonics,

$$
V(r,\theta,\phi)=\frac{GM}{r}\sum_{\ell=0}^{\infty}\Bigl(\frac{a}{r}\Bigr)^{\ell}\sum_{m=0}^{\ell}\bar P_{\ell m}(\cos\theta)\bigl[\bar C_{\ell m}\cos m\phi+\bar S_{\ell m}\sin m\phi\bigr], \tag{3.9}
$$

with the fully normalised associated Legendre functions

$$
\bar P_{\ell m}(x)=\sqrt{(2-\delta_{m0})(2\ell+1)\frac{(\ell-m)!}{(\ell+m)!}}\;P_{\ell m}(x) . \tag{3.10}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $V$ | gravitational potential (positive convention of geodesy) | $\text{m}^2\,\text{s}^{-2}$ |
| $GM$ | geocentric gravitational constant, $3.986004\times10^{14}$ | $\text{m}^3\,\text{s}^{-2}$ |
| $a$ | reference radius of the model, 6378.1363 km for EGM96 and EGM2008 (the WGS84 ellipsoid has 6378.137 km) | m |
| $\theta$, $\phi$ | geocentric colatitude and east longitude | rad |
| $\bar C_{\ell m}$, $\bar S_{\ell m}$ | fully normalised Stokes coefficients | dimensionless |
| $\bar P_{\ell m}$ | fully ($4\pi$) normalised associated Legendre function, no Condon–Shortley phase | dimensionless |

The normalisation makes the mean square of each real basis function over the sphere equal to one, $\frac{1}{4\pi}\int[\bar P_{\ell m}\cos m\phi]^2d\Omega=1$, so coefficients are directly comparable in size. Comparing (3.10) with (3.5) for $m>0$ gives the key relation

$$
Y_\ell^m(\theta,\phi)=\frac{(-1)^m}{\sqrt{8\pi}}\;\bar P_{\ell m}(\cos\theta)\,e^{im\phi}\quad(m>0),
\qquad
Y_\ell^0=\frac{1}{\sqrt{4\pi}}\,\bar P_{\ell0}(\cos\theta) . \tag{3.11}
$$

Now let the same real function on the sphere be written both ways, $f=\sum_{\ell}\sum_{m=0}^{\ell}\bar P_{\ell m}[\bar C_{\ell m}\cos m\phi+\bar S_{\ell m}\sin m\phi]=\sum_{\ell}\sum_{m=-\ell}^{\ell}c_{\ell m}Y_\ell^m$. Writing $\cos m\phi$ and $\sin m\phi$ as combinations of $e^{\pm im\phi}$ and using (3.11) and (3.5),

$$
\bar P_{\ell m}\cos m\phi=\sqrt{2\pi}\,\bigl[(-1)^mY_\ell^m+Y_\ell^{-m}\bigr],
\qquad
\bar P_{\ell m}\sin m\phi=-i\sqrt{2\pi}\,\bigl[(-1)^mY_\ell^m-Y_\ell^{-m}\bigr]\qquad(m>0).
$$

Collecting the coefficients of $Y_\ell^{\pm m}$ gives the conversion from geodesy to quantum conventions,

$$
c_{\ell0}=\sqrt{4\pi}\,\bar C_{\ell0},\qquad
c_{\ell m}=(-1)^m\sqrt{2\pi}\,\bigl(\bar C_{\ell m}-i\bar S_{\ell m}\bigr),\qquad
c_{\ell,-m}=\sqrt{2\pi}\,\bigl(\bar C_{\ell m}+i\bar S_{\ell m}\bigr)\qquad(m>0), \tag{3.12}
$$

and its inverse,

$$
\bar C_{\ell0}=\frac{c_{\ell0}}{\sqrt{4\pi}},\qquad
\bar C_{\ell m}=\frac{(-1)^m\operatorname{Re}c_{\ell m}}{\sqrt{2\pi}},\qquad
\bar S_{\ell m}=-\frac{(-1)^m\operatorname{Im}c_{\ell m}}{\sqrt{2\pi}}\qquad(m>0). \tag{3.13}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $c_{\ell m}$ | coefficient of $Y_\ell^m$ in the complex orthonormal expansion, $c_{\ell m}=\int Y_\ell^{m*}f\,d\Omega$ | units of $f$ |
| $f(\theta,\phi)$ | any real function on the sphere | arbitrary |

Script `03_wigner_d_rotation.py` verifies (3.10)–(3.13) by quadrature. A real field satisfies $c_{\ell,-m}=(-1)^mc_{\ell m}^*$, which (3.12) respects. Parseval's relation becomes $\sum_m\lvert c_{\ell m}\rvert^2=4\pi\sum_{m\ge0}(\bar C_{\ell m}^2+\bar S_{\ell m}^2)$: degree power differs by the factor $4\pi$.

The conventions you are likely to meet:

| Convention | Basis functions | Mean square over the sphere | Condon–Shortley phase | Used in |
|---|---|---|---|---|
| Complex orthonormal | $Y_\ell^m$ of (3.5) | $1/4\pi$ | yes | quantum mechanics; Dahlen and Tromp's complex harmonics |
| Real fully normalised ("$4\pi$") | $\bar P_{\ell m}\cos m\phi$, $\bar P_{\ell m}\sin m\phi$ | 1 | no | geodesy (EGM, GRACE products) |
| Schmidt semi-normalised | $\bar P_{\ell m}/\sqrt{2\ell+1}$ times $\cos m\phi$, $\sin m\phi$ | $1/(2\ell+1)$ | no | geomagnetism (IGRF Gauss coefficients $g_\ell^m$, $h_\ell^m$) |
| Real orthonormal | $\bar P_{\ell m}/\sqrt{4\pi}$ times $\cos m\phi$, $\sin m\phi$ | $1/4\pi$ | varies by author | seismic tomography, some physics texts |
| Unnormalised zonal | $P_\ell(\cos\theta)$ with $J_\ell=-\sqrt{2\ell+1}\,\bar C_{\ell0}$ | $1/(2\ell+1)$ | n/a | classical $J_2$, satellite dynamics |

In quantum language: $Y_\ell^m$ is an eigenfunction of $\hat L_z$, and with a time factor $e^{-i\omega t}$ it is a pattern travelling eastward (for $m>0$). The real harmonics are equal-weight superpositions of $+m$ and $-m$, standing patterns with $\langle\hat L_z\rangle=0$, eigenfunctions of the reflection $\phi\to-\phi$ instead. A problem with a preferred sense of rotation (a rotating Earth, an applied magnetic field) picks the complex basis.

## 4. Spin-½, Pauli matrices and spinors

### 4.1 The two-dimensional representation

For $j=\tfrac12$ equations (2.4)–(2.6) give $2\times2$ matrices. Writing the spin operator as $\hat{\mathbf S}$ and the basis as $\lvert\uparrow\rangle=\lvert\tfrac12,+\tfrac12\rangle$, $\lvert\downarrow\rangle=\lvert\tfrac12,-\tfrac12\rangle$,

$$
\hat{\mathbf S}=\frac{\hbar}{2}\,\boldsymbol\sigma,\qquad
\sigma_x=\begin{pmatrix}0&1\\1&0\end{pmatrix},\quad
\sigma_y=\begin{pmatrix}0&-i\\i&0\end{pmatrix},\quad
\sigma_z=\begin{pmatrix}1&0\\0&-1\end{pmatrix}. \tag{4.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\hat{\mathbf S}$ | spin angular momentum operator of a spin-½ particle | J s |
| $\boldsymbol\sigma=(\sigma_x,\sigma_y,\sigma_z)$ | Pauli matrices | dimensionless |
| $\lvert\uparrow\rangle$, $\lvert\downarrow\rangle$ | eigenstates of $\hat S_z$ with eigenvalues $\pm\hbar/2$, represented by the columns $(1,0)^T$ and $(0,1)^T$ | dimensionless |

The Pauli matrices are Hermitian, traceless, square to the identity, and satisfy

$$
\sigma_i\sigma_j=\delta_{ij}\,\mathbb 1+i\,\epsilon_{ijk}\,\sigma_k,
\qquad\text{hence}\qquad
(\boldsymbol\sigma\cdot\mathbf a)(\boldsymbol\sigma\cdot\mathbf b)=\mathbf a\cdot\mathbf b\,\mathbb 1+i\,\boldsymbol\sigma\cdot(\mathbf a\times\mathbf b). \tag{4.2}
$$

**Symbols**

- $\mathbf a$, $\mathbf b$: any ordinary (commuting) three-vectors.

Together with $\mathbb 1$ they form a basis for all $2\times2$ matrices, which is why every two-level system of Module 02 can be described as a fictitious spin-½. A particle with spin has a wavefunction with two components, $\psi(\mathbf x)=\bigl(\psi_\uparrow(\mathbf x),\psi_\downarrow(\mathbf x)\bigr)^T$, called a Pauli spinor; $\lvert\psi_\uparrow(\mathbf x)\rvert^2$ is the probability density for finding the particle at $\mathbf x$ with spin up. Its total angular momentum is $\hat{\mathbf J}=\hat{\mathbf L}+\hat{\mathbf S}$, as for the vector field of Section 1.3 but with two components instead of three.

### 4.2 Rotating a spinor

Because $(\boldsymbol\sigma\cdot\hat{\mathbf n})^2=\mathbb 1$, the exponential (1.3) sums in closed form:

$$
\hat U(\hat{\mathbf n},\theta)=\exp\!\Bigl(-\frac{i\theta}{2}\,\boldsymbol\sigma\cdot\hat{\mathbf n}\Bigr)=\cos\frac\theta2\;\mathbb 1-i\sin\frac\theta2\;\boldsymbol\sigma\cdot\hat{\mathbf n} . \tag{4.3}
$$

This is a $2\times2$ unitary matrix with unit determinant, an element of the group SU(2). Half the rotation angle appears. Rotating $\lvert\uparrow\rangle$ first by $\theta$ about $y$ and then by $\phi$ about $z$ gives, up to an overall phase, the state with spin up along the direction $\hat{\mathbf n}(\theta,\phi)$:

$$
\lvert\hat{\mathbf n},+\rangle=\cos\frac\theta2\,\lvert\uparrow\rangle+e^{i\phi}\sin\frac\theta2\,\lvert\downarrow\rangle,
\qquad
\langle\hat{\mathbf n},+\vert\boldsymbol\sigma\vert\hat{\mathbf n},+\rangle=\hat{\mathbf n}. \tag{4.4}
$$

**Symbols**

- $\theta,\phi$: colatitude and longitude of the direction $\hat{\mathbf n}$ along which the spin points (rad).

Every pure state of a spin-½ is of this form for some direction (the Bloch sphere of Module 02). The probability of finding spin up along $z$ is $\cos^2(\theta/2)$: orthogonal *states* correspond to antipodal *directions*, the first sign that spinor geometry runs at half angle.

How do expectation values rotate? A direct calculation with (4.2) and (4.3) gives

$$
\hat U^\dagger\,\sigma_i\,\hat U=R_{ij}\,\sigma_j, \tag{4.5}
$$

$$
R_{ij}=\tfrac12\operatorname{Tr}\bigl(\sigma_i\,\hat U\,\sigma_j\,\hat U^\dagger\bigr), \tag{4.6}
$$

**Symbols**

- $R_{ij}$: elements of the ordinary $3\times3$ rotation matrix $R(\hat{\mathbf n},\theta)$ (dimensionless).

so $\boldsymbol\sigma$ is a vector operator in the sense of (1.6), and the spin direction $\langle\boldsymbol\sigma\rangle$ of the rotated state is the rotated vector $R\langle\boldsymbol\sigma\rangle$. Equation (4.6) is (4.5) solved for $R$ using $\operatorname{Tr}(\sigma_i\sigma_j)=2\delta_{ij}$.

### 4.3 SU(2) versus SO(3): what a spinor is

Equation (4.6) assigns to each SU(2) matrix $\hat U$ a rotation $R$, and products go to products. But the map is two-to-one: $\hat U$ and $-\hat U$ give the same $R$, since $\hat U$ appears twice. In particular, setting $\theta=2\pi$ in (4.3),

$$
\hat U(\hat{\mathbf n},2\pi)=-\mathbb 1,\qquad \hat U(\hat{\mathbf n},4\pi)=+\mathbb 1 .
$$

A rotation by $2\pi$, which returns every vector and tensor field to itself, multiplies a spin-½ state by $-1$; only $4\pi$ is the identity. By (2.4) the same holds for every half-integer $j$: $e^{-2\pi i\hat J_z/\hbar}\lvert j,m\rangle=(-1)^{2j}\lvert j,m\rangle$. A **spinor** is an object that transforms under rotations by the SU(2) matrix (4.3), a representation of SU(2) that is not a single-valued representation of SO(3).

Three questions arise.

*Why is this allowed?* Physical states are rays: $\lvert\psi\rangle$ and $e^{i\alpha}\lvert\psi\rangle$ describe the same state (Module 02). A symmetry need only satisfy $\hat U(R_1)\hat U(R_2)=e^{i\alpha(R_1,R_2)}\hat U(R_1R_2)$. For the rotation group the phases can be reduced to signs $\pm1$ but not removed, and the representations of SO(3) up to sign are exactly the ordinary representations of SU(2). The derivation of (1.4) is unaffected because it is local, near the identity. [Module 10](../10-symmetries/README.md) treats this properly.

*Where does the sign come from geometrically?* SO(3) is not simply connected. Represent a rotation by the vector $\theta\hat{\mathbf n}$ in a solid ball of radius $\pi$, with antipodal surface points identified (rotations by $\pi$ about $\pm\hat{\mathbf n}$ coincide). The continuous rotation from 0 to $2\pi$ is a closed loop through the ball that cannot be shrunk to a point; the loop traversed twice can. SU(2), topologically a three-sphere, is the simply connected double cover and records which class of path was followed. The Dirac belt trick demonstrates the same distinction between $2\pi$ and $4\pi$ for an object attached to its surroundings.

*Is the sign observable?* Not as an overall phase. But if one part of a wavefunction is rotated relative to another, the sign is a relative phase and shifts an interference pattern. This was observed in 1975 with neutron interferometers by Rauch and co-workers and by Werner and co-workers: a magnetic field in one arm precesses the neutron spin, and the interference intensity varies with period $4\pi$ in the precession angle (Problem 8). One consequence usually drawn is a superselection rule (Wick, Wightman and Wigner, 1952): integer and half-integer angular momentum states are not found in coherent superposition, since a $2\pi$ rotation of the whole system, which does nothing physical, would change their relative sign.

The link between half-integer spin and Fermi statistics is taken up in Modules [11](../11-identical-particles/README.md) and [19](../19-free-quantum-fields/README.md); the relativistic origin of spin-½ in [Module 18](../18-relativistic-qm/README.md).

## 5. Magnetic moments, precession and resonance

### 5.1 Magnetic moment and gyromagnetic ratio

A particle with angular momentum carries a magnetic dipole moment parallel (or antiparallel) to it, and in a magnetic field the Hamiltonian acquires the dipole energy:

$$
\hat{\boldsymbol\mu}=\gamma\,\hat{\mathbf S},\qquad \hat H=-\hat{\boldsymbol\mu}\cdot\mathbf B=-\gamma\,\mathbf B\cdot\hat{\mathbf S} . \tag{5.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\hat{\boldsymbol\mu}$ | magnetic dipole moment operator | $\text{J T}^{-1}$ ($=\text{A m}^2$) |
| $\gamma$ | gyromagnetic ratio, signed | $\text{rad s}^{-1}\,\text{T}^{-1}$ |
| $\mathbf B$ | magnetic flux density (a classical applied field) | T |

That $\hat{\boldsymbol\mu}\propto\hat{\mathbf S}$ within a spin multiplet is not an assumption but the projection theorem of Section 8.3. A classical orbiting charge $q$ of mass $m$ has $\gamma=q/2m$. Quantum particles differ by a dimensionless $g$-factor:

$$
\gamma=g\,\frac{q}{2m}:\qquad
\gamma_e=-g_e\frac{\mu_B}{\hbar},\quad \mu_B=\frac{e\hbar}{2m_e};\qquad
\gamma_N=g_N\frac{\mu_N}{\hbar},\quad \mu_N=\frac{e\hbar}{2m_p}. \tag{5.2}
$$

**Symbols**

| Symbol | Meaning | Value or units |
|---|---|---|
| $g$ | $g$-factor | dimensionless |
| $e$ | elementary charge (positive) | $1.602\times10^{-19}$ C |
| $\mu_B$ | Bohr magneton | $9.2740\times10^{-24}\ \text{J T}^{-1}$; $\mu_B/h=13.996\ \text{GHz T}^{-1}$ |
| $\mu_N$ | nuclear magneton | $5.0508\times10^{-27}\ \text{J T}^{-1}$; $\mu_N/h=7.6226\ \text{MHz T}^{-1}$ |
| $g_e$ | electron spin $g$-factor, taken positive here (CODATA lists $-2.00232$) | 2.00232 |
| $g_N$ | nuclear $g$-factor of a given nucleus | dimensionless |

| Particle | Spin | $g$ | $\gamma/2\pi$ |
|---|---|---|---|
| electron | ½ | 2.00232 | $-28.025\ \text{GHz T}^{-1}$ |
| proton | ½ | 5.5857 | $+42.577\ \text{MHz T}^{-1}$ |
| neutron | ½ | $-3.8261$ | $-29.165\ \text{MHz T}^{-1}$ |
| deuteron | 1 | 0.8574 | $+6.536\ \text{MHz T}^{-1}$ |
| ${}^3$He nucleus | ½ | $-4.2553$ | $-32.434\ \text{MHz T}^{-1}$ (in the atom) |

(CODATA 2022 values.) The Dirac equation gives $g=2$ for a point spin-½ particle (Module 18); the 0.1% excess for the electron is a radiative correction ([Module 21](../21-qed/README.md)). The nucleon values are far from 2 and 0 because nucleons are composite. The electron moment is 658 times the proton's, the ratio exploited by Overhauser magnetometers and electron spin resonance.

### 5.2 Stern–Gerlach: measuring a spin component

In a non-uniform field the dipole energy depends on position, and the force is $\mathbf F=\nabla(\boldsymbol\mu\cdot\mathbf B)$. For a field mainly along $z$ with a gradient along $z$,

$$
F_z=\gamma\,\hbar\,m_s\,\frac{\partial B_z}{\partial z},\qquad m_s=\pm\tfrac12 . \tag{5.3}
$$

**Symbols**

- $F_z$: force on the atom along the field gradient (N).
- $m_s$: eigenvalue of $\hat S_z/\hbar$.
- $\partial B_z/\partial z$: field gradient ($\text{T m}^{-1}$).

A beam of atoms with one unpaired $s$-electron therefore splits into exactly two beams, whatever the initial orientation of the atoms, as Gerlach and Stern saw with silver in 1922 (Problem 3). A classical moment with random orientation would give a continuous smear; orbital angular momentum an odd number $2\ell+1$ of beams. Two beams is the signature of $j=\tfrac12$. The apparatus is the prototype of a quantum measurement: it correlates a spin component with position, which is then recorded. Sequential magnets show non-commutation directly: select $S_z=+\hbar/2$, then $S_x=+\hbar/2$, and a second measurement of $S_z$ gives $\pm\hbar/2$ with equal probability, by (4.4).

### 5.3 Larmor precession

In a uniform field there is no force, only a torque. The Heisenberg equation of motion (Module 02) with (5.1) and (1.4) gives

$$
\frac{d\hat S_i}{dt}=\frac{i}{\hbar}[\hat H,\hat S_i]=-\frac{i\gamma}{\hbar}B_j[\hat S_j,\hat S_i]=\gamma\,\epsilon_{ikj}\hat S_kB_j,
\qquad\text{i.e.}\qquad
\frac{d\langle\hat{\mathbf S}\rangle}{dt}=\gamma\,\langle\hat{\mathbf S}\rangle\times\mathbf B . \tag{5.4}
$$

This is the classical torque equation $d\mathbf S/dt=\boldsymbol\mu\times\mathbf B$, exact for the expectation value, for any spin and any $\mathbf B(t)$: $\hat H$ is linear in the generators of rotations, so the evolution operator is a rotation. For a static field $\mathbf B=B_0\hat{\mathbf z}$ the solution is uniform precession of $\langle\hat{\mathbf S}\rangle$ about $\hat{\mathbf z}$ with angular velocity

$$
\omega_0=-\gamma B_0,\qquad f_L=\frac{\lvert\gamma\rvert B_0}{2\pi} . \tag{5.5}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $B_0$ | magnitude of the static field | T |
| $\omega_0$ | signed Larmor angular velocity about $+\hat{\mathbf z}$: negative (clockwise seen from $+z$) for $\gamma>0$ | $\text{rad s}^{-1}$ |
| $f_L$ | Larmor frequency, the number an instrument reports | Hz |

In energy language, $\hat H=\omega_0\hat S_z$ has levels $\hbar\omega_0m_s$; a superposition of the two has a relative phase advancing at $\omega_0$, and by (4.4) that phase *is* the azimuth of the spin. Precession and energy splitting are the same fact. The frequency depends only on the field magnitude and a constant of nature, which is why a precession measurement is an absolute, scalar magnetometer: for protons in water, 23.487 nT per hertz.

### 5.4 Magnetic resonance: the rotating frame and the Rabi formula

Add to $B_0\hat{\mathbf z}$ a weak transverse field of magnitude $B_1$ rotating about $z$ at angular velocity $\omega$: $\mathbf B_1(t)=B_1(\cos\omega t,\sin\omega t,0)$. Then

$$
\hat H(t)=\omega_0\hat S_z+\Omega_1\bigl(\hat S_x\cos\omega t+\hat S_y\sin\omega t\bigr),\qquad \Omega_1=-\gamma B_1 . \tag{5.6}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $B_1$ | amplitude of the rotating transverse (radio-frequency) field | T |
| $\omega$ | signed angular velocity of the rotating field about $+z$ | $\text{rad s}^{-1}$ |
| $\Omega_1$ | Rabi angular frequency (signed) | $\text{rad s}^{-1}$ |

View the system from a frame rotating with the field: $\lvert\psi(t)\rangle=e^{-i\omega t\hat S_z/\hbar}\lvert\tilde\psi(t)\rangle$. Substituting into the Schrödinger equation, the time derivative of the exponential contributes $-\omega\hat S_z$, and $e^{i\omega t\hat S_z/\hbar}(\hat S_x\cos\omega t+\hat S_y\sin\omega t)e^{-i\omega t\hat S_z/\hbar}=\hat S_x$ because $\hat{\mathbf S}$ is a vector operator. The rotating-frame Hamiltonian is time independent:

$$
\hat{\tilde H}=(\omega_0-\omega)\hat S_z+\Omega_1\hat S_x . \tag{5.7}
$$

**Symbols**

- $\lvert\tilde\psi(t)\rangle$: state vector in the frame rotating about $z$ at angular velocity $\omega$ (dimensionless, normalised).
- $\hat{\tilde H}$: rotating-frame Hamiltonian, the generator of the evolution of $\lvert\tilde\psi\rangle$ (J).

In the rotating frame the spin precesses about a static effective field with components $(\Omega_1,0,\omega_0-\omega)$. When $\omega=\omega_0$ the large static field is transformed away and the tiny field $B_1$ turns the spin all the way over. Starting from $\lvert\uparrow\rangle$, the probability of finding $\lvert\downarrow\rangle$ follows from (4.3) with axis $(\Omega_1,0,\omega_0-\omega)/\Omega$ and angle $\Omega t$:

$$
P_{\uparrow\to\downarrow}(t)=\frac{\Omega_1^2}{\Omega^2}\,\sin^2\!\frac{\Omega t}{2},\qquad \Omega=\sqrt{\Delta^2+\Omega_1^2},\quad \Delta=\omega-\omega_0 . \tag{5.8}
$$

**Symbols**

- $P_{\uparrow\to\downarrow}(t)$: probability that a spin prepared in $\lvert\uparrow\rangle$ at $t=0$ is found in $\lvert\downarrow\rangle$ at time $t$ (dimensionless); $t$ is the duration of the drive (s).
- $\Delta$: detuning of the drive from the Larmor frequency ($\text{rad s}^{-1}$).
- $\Omega$: generalised Rabi frequency ($\text{rad s}^{-1}$).

This is the Rabi formula (1937). The resonance is a Lorentzian in $\Delta$ of half-width $\lvert\Omega_1\rvert$. On resonance a pulse of duration $t$ rotates the spin by the angle $\lvert\gamma\rvert B_1t$; the "$\pi/2$" and "$\pi$" pulses of NMR are named for this angle. The same holds for any spin $j$ with the rotation matrix of Section 7.

In practice the applied field oscillates along a fixed direction, $2B_1\cos\omega t\,\hat{\mathbf x}$, the sum of two counter-rotating fields. One is resonant; the other is detuned by $2\omega_0$ and by (5.8) flips the spin with probability of order $(\Omega_1/2\omega_0)^2$. Dropping it is the *rotating-wave approximation*. Its leading correction, the Bloch–Siegert shift $\Omega_1^2/4\omega_0$ of the resonance, is negligible in high-field NMR but not in Earth's-field NMR (Problem 13). [Module 08](../08-time-dependent-dynamics/README.md) develops Rabi and Ramsey methods in general.

### 5.5 Ensembles: polarisation, relaxation and the Bloch equations

A sample contains $n$ spins per unit volume in thermal contact with their surroundings. For spin-½ the two levels are populated in the Boltzmann ratio, so the polarisation and the equilibrium magnetisation along $\mathbf B$ are

$$
P=\tanh\!\Bigl(\frac{\hbar\lvert\gamma\rvert B_0}{2k_BT}\Bigr)\approx\frac{\hbar\lvert\gamma\rvert B_0}{2k_BT},\qquad
M_0=n\,\frac{\hbar\lvert\gamma\rvert}{2}\,P\approx\frac{n\,\gamma^2\hbar^2B_0}{4k_BT} . \tag{5.9}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $P$ | polarisation: fractional excess population of the lower level | dimensionless |
| $n$ | number density of spins | $\text{m}^{-3}$ |
| $T$ | temperature | K |
| $k_B$ | Boltzmann constant, $1.380649\times10^{-23}$ | $\text{J K}^{-1}$ |
| $M_0$ | equilibrium magnetisation (Curie law) | $\text{A m}^{-1}$ |

At room temperature the polarisation of protons is tiny: $1.7\times10^{-10}$ in a 50 µT field, $1.0\times10^{-5}$ at 3 T. Sensitivity gains come from raising $P$ (higher field, prepolarisation, the Overhauser effect, optical pumping) or from better detection.

The magnetisation $\mathbf M=n\langle\hat{\boldsymbol\mu}\rangle$ obeys (5.4), plus relaxation towards equilibrium. Bloch's phenomenological equations (1946) are

$$
\frac{d\mathbf M}{dt}=\gamma\,\mathbf M\times\mathbf B-\frac{M_x\hat{\mathbf x}+M_y\hat{\mathbf y}}{T_2}-\frac{(M_z-M_0)\,\hat{\mathbf z}}{T_1} . \tag{5.10}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\mathbf M$ | magnetisation (magnetic moment per unit volume) | $\text{A m}^{-1}$ |
| $T_1$ | longitudinal (spin–lattice) relaxation time: return of $M_z$ to $M_0$, requires energy exchange with the surroundings | s |
| $T_2$ | transverse relaxation time: decay of the precessing component, by loss of phase coherence among spins; $T_2\le2T_1$ | s |

In the frame rotating at $\omega$, with $(u,v,w)$ the components of $\mathbf M$ along the rotating $x$, $y$ and the $z$ axis,

$$
\dot u=-\delta\,v-\frac{u}{T_2},\qquad
\dot v=\delta\,u-\Omega_1w-\frac{v}{T_2},\qquad
\dot w=\Omega_1v-\frac{w-M_0}{T_1},\qquad \delta=\omega_0-\omega . \tag{5.11}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $u$, $v$ | components of $\mathbf M$ along the rotating $x$ axis (the direction of $\mathbf B_1$) and the rotating $y$ axis | $\text{A m}^{-1}$ |
| $w$ | component of $\mathbf M$ along $z$, $w=M_z$ | $\text{A m}^{-1}$ |
| $\delta$ | offset of the Larmor angular velocity from that of the drive, $\delta=-\Delta$ of (5.8) | $\text{rad s}^{-1}$ |

The precession terms are $d\mathbf M/dt=(\Omega_1,0,\delta)\times\mathbf M$, the classical form of (5.7); a dot denotes a time derivative. Two solutions matter. With the drive off after a $\pi/2$ pulse, the transverse magnetisation precesses at $\delta$ and decays as $e^{-t/T_2}$ while $w$ recovers as $M_0(1-e^{-t/T_1})$: the *free-induction decay* that a proton magnetometer or an NMR receiver records. Under continuous drive the steady state is

$$
u=\frac{M_0\,\Omega_1\,\delta\,T_2^2}{1+\delta^2T_2^2+\Omega_1^2T_1T_2},\qquad
v=\frac{-M_0\,\Omega_1T_2}{1+\delta^2T_2^2+\Omega_1^2T_1T_2},\qquad
w=\frac{M_0\,(1+\delta^2T_2^2)}{1+\delta^2T_2^2+\Omega_1^2T_1T_2} . \tag{5.12}
$$

**Symbols**

- $u,v$: in-phase (dispersion) and quadrature (absorption) components of the transverse magnetisation in the rotating frame ($\text{A m}^{-1}$); $w=M_z$.
- $\delta$: offset of the Larmor frequency from the drive ($\text{rad s}^{-1}$).

The absorption $v$ is a Lorentzian of full width $1/\pi T_2$ in Hz for weak drive, broadened and saturated when $\Omega_1^2T_1T_2\gtrsim1$. In real samples the field is not uniform, and the observed decay time $T_2^*<T_2$ includes dephasing from the spread of Larmor frequencies. That part is reversible: a $\pi$ pulse at time $\tau$ reverses the accumulated phases and the signal refocuses at $2\tau$ (Hahn's spin echo, 1950). Echo trains (the CPMG sequence) measure the true $T_2$ and are the standard measurement in NMR well logging. $T_1$ and $T_2$ reappear in [Module 14](../14-open-systems-decoherence/README.md) as the relaxation and dephasing times of a qubit.

The detected signal is the voltage induced in a coil by the precessing magnetisation, proportional to $\omega_0M_0\propto B_0^2/T$. Hence NMR and MRI use the highest fields available, and Earth's-field instruments prepolarise.

## 6. Addition of angular momentum

### 6.1 The problem

Take two angular momenta acting on different degrees of freedom: orbital and spin of one particle, the spins of an electron and a proton, the orbital angular momenta of two particles. The state space is the tensor product (Module 00) and the total angular momentum is

$$
\hat{\mathbf J}=\hat{\mathbf J}_1\otimes\mathbb 1+\mathbb 1\otimes\hat{\mathbf J}_2\equiv\hat{\mathbf J}_1+\hat{\mathbf J}_2 . \tag{6.1}
$$

**Symbols**

- $\hat{\mathbf J}_1$, $\hat{\mathbf J}_2$: angular momenta of the two subsystems, with quantum numbers $j_1$ and $j_2$ (J s); they commute with each other.

$\hat{\mathbf J}$ satisfies (1.4) and generates rotations of the whole system. Rotationally invariant interactions between the parts (spin–orbit, hyperfine) commute with $\hat{\mathbf J}$ but not with $\hat{\mathbf J}_1$ and $\hat{\mathbf J}_2$ separately. The useful basis is then not the product basis $\lvert j_1m_1\rangle\lvert j_2m_2\rangle$ but the coupled basis $\lvert J,M\rangle$ of eigenstates of $\hat{\mathbf J}^2$ and $\hat J_z$. Finding the unitary matrix between the two is "addition of angular momentum".

### 6.2 Which $J$ occur: the triangle rule

Product states are eigenstates of $\hat J_z=\hat J_{1z}+\hat J_{2z}$ with $M=m_1+m_2$. Count how many product states have a given $M$, taking $j_1\ge j_2$: one for $M=j_1+j_2$, two for $M=j_1+j_2-1$, increasing by one per step until $M=j_1-j_2$, where the count saturates at $2j_2+1$. A multiplet of total angular momentum $J$ contributes exactly one state to each $M$ with $\lvert M\rvert\le J$. So the number of multiplets with a given $J$ equals the number of states with $M=J$ minus the number with $M=J+1$, which is one for $j_1-j_2\le J\le j_1+j_2$ and zero otherwise:

$$
j_1\otimes j_2=\bigoplus_{J=\lvert j_1-j_2\rvert}^{j_1+j_2}J,\qquad \sum_{J=\lvert j_1-j_2\rvert}^{j_1+j_2}(2J+1)=(2j_1+1)(2j_2+1). \tag{6.2}
$$

**Symbols**

- $J$, $M$: quantum numbers of the total angular momentum; $J$ runs in integer steps.

Each allowed $J$ appears once. This is the triangle rule: $j_1$, $j_2$, $J$ must be able to form the sides of a triangle.

### 6.3 Clebsch–Gordan coefficients

The expansion coefficients of the coupled states in the product basis are the Clebsch–Gordan coefficients:

$$
\lvert J,M\rangle=\sum_{m_1,m_2}\langle j_1m_1;j_2m_2\vert J\,M\rangle\;\lvert j_1m_1\rangle\lvert j_2m_2\rangle . \tag{6.3}
$$

**Symbols**

- $\langle j_1m_1;j_2m_2\vert J\,M\rangle$: Clebsch–Gordan coefficient (dimensionless, real in the standard convention); zero unless $M=m_1+m_2$ and the triangle rule holds.

They are computed by the ladder method: (i) the top state is unique, $\lvert j_1+j_2,j_1+j_2\rangle=\lvert j_1j_1\rangle\lvert j_2j_2\rangle$; (ii) apply $\hat J_-=\hat J_{1-}+\hat J_{2-}$ with (2.6) to generate the rest of that multiplet; (iii) the top state of the next multiplet, $J=j_1+j_2-1$, is the combination of the two $M=j_1+j_2-1$ product states orthogonal to the one already found; (iv) repeat. Step (iii) leaves a sign undetermined; the Condon–Shortley convention fixes it by requiring $\langle j_1j_1;j_2(J-j_1)\vert JJ\rangle>0$. Equivalently, one can diagonalise the matrix of $\hat{\mathbf J}^2=\hat{\mathbf J}_1^2+\hat{\mathbf J}_2^2+2\hat J_{1z}\hat J_{2z}+\hat J_{1+}\hat J_{2-}+\hat J_{1-}\hat J_{2+}$ in the product basis, which is what `01_clebsch_gordan.py` does.

**Two spin-½.** With $\lvert\uparrow\downarrow\rangle=\lvert\uparrow\rangle_1\lvert\downarrow\rangle_2$ and so on, the ladder gives a triplet ($J=1$) and a singlet ($J=0$):

$$
\begin{aligned}
\lvert1,1\rangle&=\lvert\uparrow\uparrow\rangle, &
\lvert1,0\rangle&=\tfrac{1}{\sqrt2}\bigl(\lvert\uparrow\downarrow\rangle+\lvert\downarrow\uparrow\rangle\bigr), &
\lvert1,-1\rangle&=\lvert\downarrow\downarrow\rangle,\\
& & \lvert0,0\rangle&=\tfrac{1}{\sqrt2}\bigl(\lvert\uparrow\downarrow\rangle-\lvert\downarrow\uparrow\rangle\bigr). & &
\end{aligned} \tag{6.4}
$$

The triplet is symmetric under exchange of the two spins and the singlet antisymmetric. The singlet is invariant under all rotations and cannot be written as a product of single-spin states: it is the basic entangled state of [Module 13](../13-density-matrices-entanglement/README.md). A rotationally invariant coupling between the spins must be a function of $\hat{\mathbf S}_1\cdot\hat{\mathbf S}_2$, which is diagonal in the coupled basis because

$$
\hat{\mathbf J}_1\cdot\hat{\mathbf J}_2=\tfrac12\bigl(\hat{\mathbf J}^2-\hat{\mathbf J}_1^2-\hat{\mathbf J}_2^2\bigr)\;\longrightarrow\;\frac{\hbar^2}{2}\bigl[J(J+1)-j_1(j_1+1)-j_2(j_2+1)\bigr]. \tag{6.5}
$$

For two spin-½ this is $+\hbar^2/4$ in the triplet and $-3\hbar^2/4$ in the singlet. Equation (6.5) is the workhorse for spin–orbit and hyperfine structure (Worked example 3; Module 06).

**Orbital angular momentum and spin-½.** For $j_1=\ell$, $j_2=\tfrac12$ the allowed values are $J=\ell\pm\tfrac12$, and the ladder construction gives the closed form

$$
\bigl\lvert\ell\pm\tfrac12,M\bigr\rangle=\pm\sqrt{\frac{\ell\pm M+\tfrac12}{2\ell+1}}\;\bigl\lvert\ell,M-\tfrac12\bigr\rangle\lvert\uparrow\rangle+\sqrt{\frac{\ell\mp M+\tfrac12}{2\ell+1}}\;\bigl\lvert\ell,M+\tfrac12\bigr\rangle\lvert\downarrow\rangle . \tag{6.6}
$$

In position space these are the two-component *spinor spherical harmonics* of hydrogen's fine-structure states. The transformation is unitary with real coefficients, so

$$
\sum_{m_1,m_2}\langle j_1m_1;j_2m_2\vert JM\rangle\langle j_1m_1;j_2m_2\vert J'M'\rangle=\delta_{JJ'}\delta_{MM'},
\qquad
\sum_{J,M}\langle j_1m_1;j_2m_2\vert JM\rangle\langle j_1m_1';j_2m_2'\vert JM\rangle=\delta_{m_1m_1'}\delta_{m_2m_2'} . \tag{6.7}
$$

### 6.4 3j symbols

Clebsch–Gordan coefficients treat the three angular momenta unequally. The Wigner 3j symbol is the symmetric version, defined by

$$
\begin{pmatrix}j_1&j_2&j_3\\m_1&m_2&m_3\end{pmatrix}=\frac{(-1)^{j_1-j_2-m_3}}{\sqrt{2j_3+1}}\;\langle j_1m_1;j_2m_2\vert j_3,-m_3\rangle . \tag{6.8}
$$

**Symbols**

- The array on the left is the 3j symbol (dimensionless, real). It is the amplitude for three angular momenta to couple to total angular momentum zero.

Its properties:

- it vanishes unless $m_1+m_2+m_3=0$ and $(j_1,j_2,j_3)$ satisfy the triangle rule;
- it is unchanged by an even permutation of columns, and multiplied by $(-1)^{j_1+j_2+j_3}$ by an odd permutation or by reversing the signs of all three $m$;
- consequently $\begin{pmatrix}\ell_1&\ell_2&\ell_3\\0&0&0\end{pmatrix}=0$ unless $\ell_1+\ell_2+\ell_3$ is even, which is the parity selection rule of Section 8.

Dahlen and Tromp, and the mode-coupling literature generally, use 3j symbols with this definition (Edmonds' convention). Coupling three or more angular momenta leads to 6j and 9j symbols, which relate different orders of coupling; they are not needed here.

## 7. Wigner D-matrices and the rotation of spherical-harmonic expansions

### 7.1 Definition

A general rotation is specified by three Euler angles. In the $z$–$y$–$z$ convention used here,

$$
R(\alpha,\beta,\gamma)=R_z(\alpha)\,R_y(\beta)\,R_z(\gamma), \tag{7.1}
$$

**Symbols**

- $\alpha,\beta,\gamma$: Euler angles (rad), $0\le\alpha,\gamma<2\pi$, $0\le\beta\le\pi$. Read right to left: rotate by $\gamma$ about $z$, then by $\beta$ about $y$, then by $\alpha$ about $z$, all about axes fixed in space. The rotation carries $\hat{\mathbf z}$ to the direction with colatitude $\beta$ and longitude $\alpha$.

The matrix of the corresponding operator (1.3) within the spin-$j$ multiplet is the Wigner D-matrix:

$$
D^{j}_{m'm}(\alpha,\beta,\gamma)=\langle j,m'\vert\,e^{-i\alpha\hat J_z/\hbar}\,e^{-i\beta\hat J_y/\hbar}\,e^{-i\gamma\hat J_z/\hbar}\,\vert j,m\rangle \tag{7.2}
$$

$$
\phantom{D^{j}_{m'm}(\alpha,\beta,\gamma)}=e^{-im'\alpha}\;d^{\,j}_{m'm}(\beta)\;e^{-im\gamma},\qquad d^{\,j}_{m'm}(\beta)=\langle j,m'\vert e^{-i\beta\hat J_y/\hbar}\vert j,m\rangle . \tag{7.3}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $D^j_{m'm}$ | Wigner D-matrix element: amplitude to find $m'$ after rotating the state $\lvert j,m\rangle$ | dimensionless |
| $d^{\,j}_{m'm}(\beta)$ | reduced rotation matrix (Wigner small-d); real, because $\hat J_y$ is imaginary in the standard basis | dimensionless |

The $z$ rotations are diagonal phases. All the work is in $d^{\,j}(\beta)$, for which Wigner's closed form is

$$
d^{\,j}_{m'm}(\beta)=\sum_k\frac{(-1)^{k-m+m'}\sqrt{(j+m)!\,(j-m)!\,(j+m')!\,(j-m')!}}{(j+m-k)!\;k!\;(j-k-m')!\;(k-m+m')!}\Bigl(\cos\frac\beta2\Bigr)^{2j-2k+m-m'}\Bigl(\sin\frac\beta2\Bigr)^{2k-m+m'} , \tag{7.4}
$$

**Symbols**

- $k$: summation index running over all integers for which no factorial argument is negative.

with the two cases used most often (rows $m'$ and columns $m$ in descending order):

$$
d^{1/2}(\beta)=\begin{pmatrix}\cos\frac\beta2&-\sin\frac\beta2\\[2pt]\sin\frac\beta2&\cos\frac\beta2\end{pmatrix},
\qquad
d^{1}(\beta)=\begin{pmatrix}\frac{1+\cos\beta}{2}&-\frac{\sin\beta}{\sqrt2}&\frac{1-\cos\beta}{2}\\[2pt]\frac{\sin\beta}{\sqrt2}&\cos\beta&-\frac{\sin\beta}{\sqrt2}\\[2pt]\frac{1-\cos\beta}{2}&\frac{\sin\beta}{\sqrt2}&\frac{1+\cos\beta}{2}\end{pmatrix}. \tag{7.5}
$$

$D^{1/2}$ is the SU(2) matrix (4.3), and $D^1$ is the rotation matrix $R$ itself written in the spherical basis of Section 8.1. The symmetries $d^{\,j}_{m'm}(\beta)=(-1)^{m'-m}d^{\,j}_{mm'}(\beta)=d^{\,j}_{-m,-m'}(\beta)$ halve the work. Both scripts `02` and `03` check (7.4) against the matrix exponential in (7.3).

### 7.2 Rotating states and expansions

Inserting a complete set of states, the rotated basis ket is

$$
\hat U(R)\,\lvert j,m\rangle=\sum_{m'}\lvert j,m'\rangle\,D^{j}_{m'm}(R) . \tag{7.6}
$$

A rotation never changes $j$: the $2j+1$ states of a multiplet mix only among themselves. For orbital angular momentum, (7.6) with (1.1) reads $Y_\ell^m(R^{-1}\hat{\mathbf r})=\sum_{m'}Y_\ell^{m'}(\hat{\mathbf r})\,D^\ell_{m'm}(R)$. So if a function on the sphere is $f=\sum_{\ell m}c_{\ell m}Y_\ell^m$, the rotated function $f'(\hat{\mathbf r})=f(R^{-1}\hat{\mathbf r})$ has coefficients

$$
c'_{\ell m'}=\sum_{m=-\ell}^{\ell}D^{\ell}_{m'm}(R)\;c_{\ell m} . \tag{7.7}
$$

**Symbols**

- $c_{\ell m}$, $c'_{\ell m'}$: complex orthonormal coefficients of the original and of the actively rotated field (units of $f$); $\hat{\mathbf r}$ is a unit vector.

Points to note for practical use:

- The rotation acts degree by degree with a unitary matrix, so the degree power $\sum_m\lvert c_{\ell m}\rvert^2$ is invariant.
- Expressing the same field in axes rotated by $R$ (passive rotation) uses $D^\ell(R^{-1})=D^{\ell\,\dagger}(R)$.
- A rotation about the polar axis is $c'_{\ell m}=e^{-im\alpha}c_{\ell m}$, a shift of the longitude origin. Moving the pole needs $d^{\,\ell}(\beta)$.
- For real geodesy-normalised coefficients, convert with (3.12), apply (7.7), and convert back with (3.13).
- The alternating sum (7.4) loses all accuracy in double precision at degrees of a few tens (Problem 14). Production codes compute $d^{\,\ell}$ by stable recursions.

### 7.3 D-matrices and spherical harmonics

Apply the harmonic form of (7.6) to the inverse rotation and evaluate at the pole, where $Y_\ell^{m'}(\hat{\mathbf z})=\delta_{m'0}\sqrt{(2\ell+1)/4\pi}$. Since $R\hat{\mathbf z}$ has colatitude $\beta$ and longitude $\alpha$, this gives

$$
D^{\ell}_{m0}(\alpha,\beta,\gamma)=\sqrt{\frac{4\pi}{2\ell+1}}\;Y_\ell^{m*}(\beta,\alpha) . \tag{7.8}
$$

Spherical harmonics are a column of the D-matrix. Using (7.8) in (7.6) for the zonal harmonic $Y_\ell^0$ gives the addition theorem,

$$
P_\ell(\cos\psi)=\frac{4\pi}{2\ell+1}\sum_{m=-\ell}^{\ell}Y_\ell^{m}(\hat{\mathbf r})\,Y_\ell^{m*}(\hat{\mathbf n}) , \tag{7.9}
$$

**Symbols**

- $\psi$: angle between the unit vectors $\hat{\mathbf r}$ and $\hat{\mathbf n}$ (rad).

the expansion of a zonal pattern about a tilted axis $\hat{\mathbf n}$ in harmonics about the geographic axis. The tide-generating potential is the standard geophysical use: $P_2(\cos\psi)$ about the Earth–Moon line splits into long-period ($m=0$), diurnal ($m=\pm1$) and semidiurnal ($m=\pm2$) species (Problem 9).

The D-matrix elements, regarded as functions on the rotation group, are orthogonal:

$$
\int_0^{2\pi}\!d\alpha\int_0^{\pi}\!\sin\beta\,d\beta\int_0^{2\pi}\!d\gamma\;D^{j*}_{m'm}\,D^{j'}_{n'n}=\frac{8\pi^2}{2j+1}\,\delta_{jj'}\,\delta_{m'n'}\,\delta_{mn}\qquad(\text{integer }j,j'). \tag{7.10}
$$

**Symbols**

- $n'$, $n$: magnetic quantum numbers of the second matrix element, in the range $-j'$ to $j'$ (dimensionless).
- $8\pi^2$: the volume of the rotation group in the measure $d\alpha\,\sin\beta\,d\beta\,d\gamma$. For half-integer $j$ the range of $\alpha$ or $\gamma$ must be doubled to $4\pi$, covering SU(2) once.

They are the harmonics of orientation space, as the $Y_\ell^m$ are of direction space. The generalised spherical harmonics $Y_\ell^{Nm}(\theta,\phi)$ of Phinney and Burridge, used by Dahlen and Tromp for vector and tensor fields on the sphere, are these functions: up to normalisation, $d^{\,\ell}_{Nm}(\theta)\,e^{im\phi}$.

## 8. Tensor operators and the Wigner–Eckart theorem

### 8.1 Spherical tensor operators

States in a multiplet transform among themselves under rotation by (7.6). Operators can be organised in the same way. A set of $2k+1$ operators $\hat T^{(k)}_q$, $q=-k,\dots,k$, is a *spherical tensor operator of rank $k$* if

$$
\hat U(R)\,\hat T^{(k)}_q\,\hat U^\dagger(R)=\sum_{q'}\hat T^{(k)}_{q'}\,D^{k}_{q'q}(R), \tag{8.1}
$$

or, equivalently for infinitesimal rotations,

$$
[\hat J_z,\hat T^{(k)}_q]=\hbar q\,\hat T^{(k)}_q,\qquad
[\hat J_\pm,\hat T^{(k)}_q]=\hbar\sqrt{k(k+1)-q(q\pm1)}\;\hat T^{(k)}_{q\pm1} . \tag{8.2}
$$

**Symbols**

- $\hat T^{(k)}_q$: component $q$ of a spherical tensor operator of rank $k$ (units of the observable). Compare (8.2) with (2.4) and (2.6): the operator carries angular momentum $(k,q)$.

Rank 0 is a scalar. Rank 1 is a vector operator (1.6) in spherical components,

$$
\hat V_{\pm1}=\mp\frac{\hat V_x\pm i\hat V_y}{\sqrt2},\qquad \hat V_0=\hat V_z . \tag{8.3}
$$

**Symbols**

- $\hat V_q$, $q=+1,0,-1$: spherical components of the vector operator $\hat{\mathbf V}$, that is $\hat T^{(1)}_q$ (units of the observable). The same combinations of the Cartesian unit vectors define the *spherical basis* $\hat{\mathbf e}_{\pm1}=\mp(\hat{\mathbf x}\pm i\hat{\mathbf y})/\sqrt2$, $\hat{\mathbf e}_0=\hat{\mathbf z}$. Note $\hat J_{\pm1}=\mp\hat J_\pm/\sqrt2$: the spherical components of $\hat{\mathbf J}$ are not the ladder operators.

Multiplication by $Y_k^q(\theta,\phi)$ is a tensor operator of rank $k$; so are the electric multipole moments $r^kY_k^q$. Any lateral heterogeneity expanded as $\sum_{s,t}\delta m_{st}(r)Y_s^t$ is a sum of tensor operators of rank $s$ acting on the modes of the spherical reference model.

### 8.2 The theorem

The state $\hat T^{(k)}_q\lvert j,m\rangle$ transforms under rotations exactly like the product state $\lvert k,q\rangle\lvert j,m\rangle$, by (8.1) and (7.6). Its decomposition into total angular momentum $j'$ is therefore governed by the Clebsch–Gordan coefficients of $k\otimes j$, whatever the operator is. That is the content of the **Wigner–Eckart theorem**:

$$
\langle\alpha',j',m'\vert\,\hat T^{(k)}_q\,\vert\alpha,j,m\rangle=(-1)^{j'-m'}\begin{pmatrix}j'&k&j\\-m'&q&m\end{pmatrix}\langle\alpha',j'\Vert\hat T^{(k)}\Vert\alpha,j\rangle . \tag{8.4}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\alpha$, $\alpha'$ | all other quantum numbers (radial order, overtone number, and so on) | — |
| $\langle\alpha',j'\Vert\hat T^{(k)}\Vert\alpha,j\rangle$ | reduced matrix element: one number for each pair of multiplets, independent of $m$, $m'$, $q$ | units of $\hat T$ |

All dependence on orientation ($m$, $m'$, $q$) is in the 3j symbol, fixed by geometry; all the physics is in one number per pair of multiplets. The form (8.4) is Edmonds' convention; other books move a factor $\sqrt{2j'+1}$ or $\sqrt{2j+1}$ between the two factors. For $\hat{\mathbf J}$ itself, $\langle j'\Vert\hat J\Vert j\rangle=\delta_{jj'}\hbar\sqrt{j(j+1)(2j+1)}$. [Module 10](../10-symmetries/README.md) gives the proof and the group-theoretic setting.

The **selection rules** follow from the properties of the 3j symbol:

$$
m'=m+q,\qquad \lvert j-k\rvert\le j'\le j+k . \tag{8.5}
$$

A scalar ($k=0$) connects only $j'=j$, $m'=m$, the degeneracy statement of Section 1.4. A vector ($k=1$) changes $j$ by at most one and cannot connect $j=0$ to $j'=0$. If the operator and states have definite parity there is a further rule. The cleanest example is the integral of three spherical harmonics (the Gaunt integral), which the theorem evaluates as

$$
\int Y_{\ell_1}^{m_1}Y_{\ell_2}^{m_2}Y_{\ell_3}^{m_3}\,d\Omega=\sqrt{\frac{(2\ell_1+1)(2\ell_2+1)(2\ell_3+1)}{4\pi}}\begin{pmatrix}\ell_1&\ell_2&\ell_3\\0&0&0\end{pmatrix}\begin{pmatrix}\ell_1&\ell_2&\ell_3\\m_1&m_2&m_3\end{pmatrix}. \tag{8.6}
$$

The first 3j symbol vanishes unless $\ell_1+\ell_2+\ell_3$ is even (Section 6.4). For electric dipole radiation, $k=1$ with odd parity, this gives the atomic rule $\Delta\ell=\pm1$, $\Delta m=0,\pm1$ ([Module 08](../08-time-dependent-dynamics/README.md)).

### 8.3 The projection theorem and $g$-factors

For a vector operator within a single multiplet ($j'=j$), comparing (8.4) for $\hat{\mathbf V}$ and for $\hat{\mathbf J}$ shows that the two sets of matrix elements are proportional:

$$
\langle\alpha,j,m'\vert\hat V_q\vert\alpha,j,m\rangle=\frac{\langle\hat{\mathbf J}\cdot\hat{\mathbf V}\rangle}{\hbar^2j(j+1)}\;\langle j,m'\vert\hat J_q\vert j,m\rangle . \tag{8.7}
$$

**Symbols**

- $\langle\hat{\mathbf J}\cdot\hat{\mathbf V}\rangle$: expectation value of the scalar $\hat{\mathbf J}\cdot\hat{\mathbf V}$ in any state of the multiplet (it is independent of $m$).

Within a multiplet every vector is effectively parallel to $\hat{\mathbf J}$. This justifies $\hat{\boldsymbol\mu}=\gamma\hat{\mathbf S}$ in (5.1) and produces the $g$-factors of atomic physics. Example: an alkali atom in its ground state has electronic angular momentum $J=\tfrac12$ (one $s$ electron) coupled to nuclear spin $I$ to give $F=I\pm\tfrac12$. The magnetic moment is almost entirely electronic, $\hat{\boldsymbol\mu}\approx-g_e\mu_B\hat{\mathbf J}/\hbar$. Applying (8.7) to the $F$ multiplets, with $\hat{\mathbf F}\cdot\hat{\mathbf J}=\tfrac12(\hat{\mathbf F}^2+\hat{\mathbf J}^2-\hat{\mathbf I}^2)$ from (6.5), gives $\hat{\boldsymbol\mu}=-g_F\mu_B\hat{\mathbf F}/\hbar$ with

$$
g_F=\pm\frac{g_e}{2I+1}\qquad\text{for }F=I\pm\tfrac12 .
$$

**Symbols**

- $I$, $F$: nuclear spin and total atomic angular momentum quantum numbers; $g_F$ is the $g$-factor of the hyperfine level.

For ${}^{133}$Cs ($I=\tfrac72$) the Larmor frequency is $28.025/8=3.50$ Hz/nT; for ${}^{87}$Rb and ${}^{39}$K ($I=\tfrac32$), 7.01 Hz/nT. These are the scale factors of optically pumped magnetometers.

### 8.4 The same machinery in normal-mode seismology

In a spherically symmetric, non-rotating, elastic, isotropic (SNREI) Earth each multiplet ${}_nS_\ell$ or ${}_nT_\ell$ is $(2\ell+1)$-fold degenerate. Lateral heterogeneity, ellipticity and rotation are perturbations, and to first order (degenerate perturbation theory, [Module 07](../07-approximation-methods/README.md)) the singlet frequencies of an isolated multiplet are the eigenvalues of a $(2\ell+1)\times(2\ell+1)$ splitting matrix. For structure $\sum_{s,t}\delta m_{st}(r)Y_s^t$ its elements are

$$
H_{mm'}=\sum_{s,t}c_{st}\int Y_\ell^{m*}\,Y_s^{t}\,Y_\ell^{m'}\,d\Omega
=\sum_{s,t}c_{st}\,(-1)^m(2\ell+1)\sqrt{\frac{2s+1}{4\pi}}\begin{pmatrix}\ell&s&\ell\\0&0&0\end{pmatrix}\begin{pmatrix}\ell&s&\ell\\-m&t&m'\end{pmatrix}.
$$

**Symbols**

- $H_{mm'}$: splitting matrix of the multiplet ($\text{rad s}^{-1}$).
- $c_{st}$: structure coefficients, radial integrals of $\delta m_{st}(r)$ against kernels built from the multiplet's radial eigenfunctions ($\text{rad s}^{-1}$). They are the reduced matrix elements.
- $s$, $t$: degree and order of the heterogeneity.

This is (8.4) with (8.6), and the selection rules can be read off: $t=m-m'$; $0\le s\le2\ell$; and $s$ even. An isolated multiplet is blind to odd-degree structure and to degrees above $2\ell$, the origin of the even-degree "splitting functions" of mode seismology. Coupling between multiplets of degrees $\ell$ and $\ell'$ requires $\lvert\ell-\ell'\rvert\le s\le\ell+\ell'$. Axisymmetric degree-2 structure such as ellipticity ($s=2$, $t=0$) gives diagonal shifts proportional to $\begin{pmatrix}\ell&2&\ell\\-m&0&m\end{pmatrix}\propto3m^2-\ell(\ell+1)$, and rotation, a vector perturbation, gives shifts proportional to $m$ (Worked example 4): together, the classic form $\omega_m=\omega_0(1+a+bm+cm^2)$. The atomic analogues are the quadrupole shift and the Zeeman effect. Because displacement is a vector field, the full theory uses the harmonics of Section 7.3, with radial integrals over the Earth model as reduced matrix elements (Dahlen and Tromp, chapters 13 and 14 and Appendices B and C).

## Worked examples

### Example 1: a proton precession magnetometer in a 50 µT field

*System.* 0.5 litre of water at 293 K, surrounded by a coil of $N=1000$ turns and area $A=20\ \text{cm}^2$, in a geomagnetic field $B_0=50\ \mu\text{T}$. A current in the coil first applies a polarising field $B_p=10$ mT roughly perpendicular to the Earth's field, and is then switched off quickly.

*Frequency.* Protons in water precess with the shielded gyromagnetic ratio $\gamma_p'/2\pi=42.5764\ \text{MHz T}^{-1}$ (25.7 ppm below the bare proton value, because the molecule's electrons screen the field). By (5.5), $f_L=2128.8$ Hz, or 0.042576 Hz per nT.

*Why prepolarise.* The level splitting is $hf_L=8.8\times10^{-12}$ eV against $k_BT=0.025$ eV, so by (5.9) $P=1.74\times10^{-10}$ in the Earth's field. With proton density $n=6.67\times10^{28}\ \text{m}^{-3}$ the magnetisation is $M_0=n(\hbar\gamma_p/2)P=1.6\times10^{-7}\ \text{A m}^{-1}$, a field $\mu_0M_0=0.2$ pT. In the 10 mT polarising field, applied for a few $T_1$ (seconds), $P$ and $M$ are 200 times larger: $M=3.3\times10^{-5}\ \text{A m}^{-1}$, $\mu_0M=41$ pT.

*Why switch off fast.* If $B_p$ is removed in a time short compared with the Larmor period (0.47 ms), the spins cannot follow the changing field direction; the magnetisation is left perpendicular to $\mathbf B_0$ and precesses about it by (5.4). Removed slowly, it would follow the total field adiabatically and end along $\mathbf B_0$ with no signal.

*Signal.* The precessing magnetisation threads the coil with an alternating flux of amplitude of order $\mu_0MA$ per turn, so the induced voltage is of order $NA\,\omega_0\,\mu_0M=1000\times2\times10^{-3}\times1.34\times10^{4}\times4.1\times10^{-11}\approx1\ \mu$V, decaying over $T_2^*\sim1$ s as the 200-fold polarisation relaxes and dephases.

*Resolution.* A 0.1 nT change shifts the frequency by 4.3 mHz, 2 parts in $10^6$. Measuring a 2 kHz tone to a few millihertz in a second or two is routine (script `04` gets 5 mHz from a 2 s record with a signal-to-noise ratio of one per sample), and the scale factor is a constant of nature: no calibration, no drift, and no dependence on sensor orientation except through signal amplitude.

### Example 2: the Earth's degree-2 gravity field in quantum conventions

*Data.* Fully normalised coefficients of the geopotential (EGM96 and EGM2008 agree to the digits kept; tide-free): $\bar C_{20}=-4.8417\times10^{-4}$, $\bar C_{22}=2.439\times10^{-6}$, $\bar S_{22}=-1.400\times10^{-6}$; $\bar C_{21}$ and $\bar S_{21}$ are of order $10^{-10}$ and $10^{-9}$ and are neglected.

*Conversion.* By (3.12), $c_{20}=\sqrt{4\pi}\,\bar C_{20}=-1.7163\times10^{-3}$ and

$$
c_{2,\pm2}=\sqrt{2\pi}\,(\bar C_{22}\mp i\bar S_{22})=(6.114\pm3.509\,i)\times10^{-6}.
$$

The classical oblateness coefficient is $J_2=-\sqrt5\,\bar C_{20}=1.0826\times10^{-3}$.

*Reading the phase.* The $m=\pm2$ terms sum to $2\operatorname{Re}[c_{22}Y_2^2]\propto\cos(2\phi+\arg c_{22})$ with $\arg c_{22}=29.86^\circ$, which is largest at $\phi_0=-14.93^\circ$. The long axis of the equatorial ellipse is at 14.9° W (and 165.1° E), the known orientation of the Earth's axis of least moment of inertia. The amplitude $\sqrt{\bar C_{22}^2+\bar S_{22}^2}=2.812\times10^{-6}$ corresponds to a geoid undulation of $a\times2.812\times10^{-6}\times\bar P_{22}(0)=6378\ \text{km}\times2.812\times10^{-6}\times1.936=34.7$ m, that is, equatorial semi-axes differing by about 70 m.

*Rotation.* Rotate the field actively by $\alpha=+14.93^\circ$ about $z$ to bring the long axis to the Greenwich meridian. By (7.7) and (7.3), $c'_{2m}=e^{-im\alpha}c_{2m}$: the phase of $c'_{22}$ is $29.86^\circ-2\times14.93^\circ=0$, so $\bar S'_{22}=0$ and $\bar C'_{22}=2.812\times10^{-6}$, with $\bar C_{20}$ unchanged. The equatorial ellipticity is a superposition of $\lvert2,2\rangle$ and $\lvert2,-2\rangle$ whose orientation is their relative phase, as the azimuth of a spin-½ is the relative phase in (4.4).

### Example 3: the 21 cm line of atomic hydrogen

*System.* The ground state of hydrogen has $\ell=0$, an electron spin $\hat{\mathbf S}$ and a proton spin $\hat{\mathbf I}$, both ½. The magnetic interaction between the two moments is rotationally invariant, so within the ground state it must take the form

$$
\hat H_{\text{hf}}=\frac{A}{\hbar^2}\,\hat{\mathbf S}\cdot\hat{\mathbf I},\qquad A=h\times1420.405752\ \text{MHz}=5.874\ \mu\text{eV}.
$$

**Symbols**

- $A$: hyperfine coupling constant (J); its calculation from the wavefunction at the nucleus is in Module 06. The value is the measured one.
- $\hat{\mathbf F}=\hat{\mathbf S}+\hat{\mathbf I}$: total angular momentum of the atom.

*Levels.* By (6.5) the eigenstates are the triplet $F=1$ at $+A/4$ and the singlet $F=0$ at $-3A/4$, both from (6.4). The splitting is $A$: frequency 1420.4 MHz, wavelength $c/\nu=21.106$ cm, equivalent temperature $A/k_B=0.068$ K.

*Populations.* In any gas warmer than a fraction of a kelvin, $n_1/n_0=3e^{-0.068\,\text{K}/T}\approx3$: three quarters of interstellar hydrogen atoms are in the upper level.

*Rate.* The transition $F=1\to0$ has no change of parity or of $\ell$; it is a magnetic dipole transition driven by $\hat{\boldsymbol\mu}\approx-g_e\mu_B\hat{\mathbf S}/\hbar$, a rank-1 operator, allowed by (8.5). The matrix element is $\lvert\langle0,0\vert\hat\mu_z\vert1,0\rangle\rvert\approx\mu_B$ (from (6.4)), and the spontaneous rate for magnetic dipole radiation is $\mu_0\omega^3\mu_B^2/(3\pi\hbar c^3)=2.9\times10^{-15}\ \text{s}^{-1}$: a lifetime of 11 million years. The line is observable only because of the column densities of hydrogen in the Galaxy, $10^{24}$–$10^{26}$ atoms per square metre.

*In a magnetic field.* By Section 8.3 the $F=1$ level has $g_F=g_e/2\approx1$ and splits by 14.0 Hz per nT. The 2.8 Hz per microgauss separation of its outer components is how interstellar magnetic fields are measured from the Zeeman effect of this line.

### Example 4: rotational splitting of the Earth's normal modes as a Zeeman effect

*System.* The football mode ${}_0S_2$ (period about 53.9 min, 0.309 mHz) and the toroidal mode ${}_0T_2$ on an Earth rotating at $\Omega=7.2921\times10^{-5}\ \text{rad s}^{-1}$, $\Omega/2\pi=11.606\ \mu$Hz.

*Equation of motion.* In the frame rotating with the Earth, displacement $\mathbf s$ obeys $\rho(\partial_t^2\mathbf s+2\boldsymbol\Omega\times\partial_t\mathbf s)=\mathcal L\mathbf s$ plus centrifugal terms of order $\Omega^2$, where $\mathcal L$ is the elastic-gravitational operator of the spherical Earth. The Coriolis term does not transport the pattern; it only turns the displacement vector at each point. From (1.5), $\boldsymbol\Omega\times\mathbf s=-(i/\hbar)\,\boldsymbol\Omega\cdot\hat{\mathbf S}\,\mathbf s$ with the spin-1 matrices: the perturbation is $\boldsymbol\Omega\cdot\hat{\mathbf S}$, the coupling of a spin to an axial field, as in (5.1).

*First-order shift.* For a singlet $\propto e^{i(m\phi-\omega t)}$ (the sign convention of this curriculum), first-order perturbation theory gives $\delta\omega_m=-\Omega\,\langle\hat S_z\rangle/\hbar$. $\hat{\mathbf S}$ is a vector operator and the multiplet has total angular momentum $j=\ell$, so the projection theorem (8.7) gives

$$
\frac{\langle\hat S_z\rangle}{\hbar}=m\,\beta,\qquad\beta=\frac{\langle\hat{\mathbf J}\cdot\hat{\mathbf S}\rangle}{\hbar^2\ell(\ell+1)},\qquad\delta\omega_m=-m\,\beta\,\Omega .
$$

**Symbols**

- $\beta$: rotational (Coriolis) splitting parameter of the multiplet (dimensionless), the exact analogue of a Landé $g$-factor. Dahlen and Tromp call it $\chi$.

The $2\ell+1$ singlets are equally spaced, like Zeeman sublevels.

*Toroidal modes.* A toroidal harmonic has orbital quantum number $\ell$, so by (6.5) $\hat{\mathbf J}\cdot\hat{\mathbf S}=\tfrac12(\hat{\mathbf J}^2+\hat{\mathbf S}^2-\hat{\mathbf L}^2)\to\tfrac{\hbar^2}{2}[\ell(\ell+1)+2-\ell(\ell+1)]=\hbar^2$ and

$$
\beta_{\text{toroidal}}=\frac{1}{\ell(\ell+1)} ,
$$

independent of Earth structure. This is the classical result for toroidal modes, obtained here in one line. For ${}_0T_2$, $\beta=1/6$ and adjacent singlets are 1.93 µHz apart.

*Spheroidal modes* mix orbital $\ell-1$ and $\ell+1$, and $\beta$ depends on the radial eigenfunctions: for displacement $U(r)\hat{\mathbf r}Y_\ell^m+V(r)\nabla_1Y_\ell^m$ and density $\rho(r)$, $\beta=\int\rho(2UV+V^2)r^2dr\big/\int\rho[U^2+\ell(\ell+1)V^2]r^2dr$. For ${}_0S_2$ in standard Earth models $\beta\approx0.40$: a spacing of 4.6 µHz and a spread of 19 µHz across the five singlets, 6% of the frequency. With $Q\approx500$ each singlet is about 0.6 µHz wide, so the quintet is resolved; it was first seen after the 1960 Chile earthquake.

*Signs.* With $e^{i(m\phi-\omega t)}$, positive $m$ is a pattern travelling eastward, and its frequency in the rotating frame is lowered, as for the prograde circular component of a Foucault pendulum. Dahlen and Tromp use $e^{+i\omega t}$, for which the same physics reads $\omega_m=\omega_0+m\chi\Omega$. In both the seismic and the atomic case an axial vector (rotation, magnetic field) reduces spherical to axial symmetry and the Wigner–Eckart theorem fixes the pattern.

## Applications

**Scalar magnetometers for geomagnetism.** The *proton precession magnetometer* (Packard and Varian, 1954) is Example 1: frequencies from 0.94 kHz at 22 µT in the South Atlantic Anomaly to 2.85 kHz at 67 µT near Antarctica, resolution 0.1–1 nT per reading of a few seconds, and degradation and then loss of signal where the gradient across the sensor reaches several hundred to a few thousand nT/m, depending on the sensor size and the counting time (Problem 4). The *Overhauser magnetometer* adds a free-radical solute and saturates its electron spin resonance with radio-frequency power; cross-relaxation transfers the electron polarisation, 658 times larger, to the protons (Overhauser 1953). The enhancement, of order $10^2$–$10^3$, is continuous and costs milliwatts. Typical performance is 0.01–0.1 nT at 1 Hz, with absolute accuracy of a few tenths of a nanotesla. Overhauser instruments are the scalar reference at most geomagnetic observatories and flew on Ørsted and CHAMP.

**Optically pumped magnetometers.** Resonant circularly polarised light transfers its angular momentum to alkali (Cs, Rb, K) or metastable ${}^4$He atoms and drives nearly all of them into one Zeeman sublevel: polarisation of order one instead of $10^{-10}$. The precession frequency follows from Section 8.3: 3.50 Hz/nT for Cs (175 kHz at 50 µT), 7.0 Hz/nT for ${}^{87}$Rb and K, 28.0 Hz/nT for ${}^4$He. Survey instruments reach picotesla per root hertz and below at 10–1000 samples per second, which is why they dominate airborne magnetics and are widely used in marine and ground surveys; the Swarm satellites (launched 2013) carry ${}^4$He absolute scalar magnetometers. Alkali vapours near zero field, in the spin-exchange relaxation-free regime, reach 0.54 fT/√Hz (Kominis et al. 2003) and 0.16 fT/√Hz in a gradiometer (Dang, Maloof and Romalis 2010); these need magnetic shields and serve magnetoencephalography, not field surveys ([Module 17](../17-quantum-metrology-sensing/README.md)).

**NMR and MRI.** Proton frequencies are 63.9 MHz at 1.5 T, 127.7 MHz at 3 T and 298 MHz at 7 T; thermal polarisation at body temperature is $9.9\times10^{-6}$ at 3 T. A $\pi/2$ pulse of 1 ms needs $B_1=5.9\ \mu$T by (5.8). Imaging encodes position in frequency with field gradients (40 mT/m gives 1.7 kHz per millimetre); contrast comes from tissue differences in $T_1$ and $T_2$. Chemistry uses the parts-per-million shifts of the resonance by electronic shielding; commercial spectrometers have reached 1.2 GHz (28.2 T) since 2020. The highest-field whole-body human scanner as of 2024, Iseult at 11.7 T (498 MHz), produced its first in-vivo brain images in a study published that year.

**NMR well logging and surface NMR.** A logging tool's permanent magnets produce 10–50 mT in a thin shell a few centimetres into the formation, with Larmor frequencies of 0.5–2 MHz. At 2 MHz (47 mT) and 100 °C the polarisation is $1.3\times10^{-7}$, about 80 times smaller than in a 3 T scanner, and the sample is outside the instrument. The tool records CPMG echo trains. The initial amplitude gives the hydrogen content of the pore fluids, hence porosity. The decay gives the distribution of $T_2$: relaxation is dominated by the grain surfaces, $1/T_2\approx\rho_2\,S/V$ with surface relaxivity $\rho_2$ of order 1–30 µm/s and $S/V$ the surface-to-volume ratio of the pore, so the $T_2$ distribution is a pore-size distribution. A cutoff near 33 ms conventionally separates capillary-bound from movable water in sandstones. Surface NMR (magnetic resonance sounding) works in the Earth's field: a loop of order 100 m on the ground is pulsed at the local proton Larmor frequency, 0.9–2.9 kHz, and detects the free-induction decay of groundwater to depths of order 100 m.

**The 21 cm line.** Predicted by van de Hulst in 1944 and detected by Ewen and Purcell in 1951 (Example 3), it maps neutral hydrogen through the dust of the Galaxy, and its Doppler shifts give the rotation curves of galaxies, a main line of evidence for dark matter. The same transition, stimulated in a storage bulb, is the hydrogen maser, the frequency standard at geodetic VLBI stations. The redshifted line from the first few hundred million years of cosmic history is an active target: the EDGES experiment reported an absorption feature near 78 MHz in 2018, which SARAS 3 did not confirm in 2022. As of 2026 the detection is contested.

**Electron spin resonance dating.** Natural radiation creates trapped unpaired electrons and holes in quartz, tooth enamel, corals and carbonates. Their concentration is measured by electron spin resonance, typically near 9.5 GHz, where $g\approx2.0$ resonates at 0.34 T by (5.5). The accumulated dose is found by adding laboratory doses and extrapolating; the age is that dose divided by the environmental dose rate, typically 1–3 Gy per thousand years. The method covers roughly $10^3$ to $2\times10^6$ years and is used for fossil teeth, fault gouge and Quaternary sediments.

## Computational lab

Run from the repository root: `.venv/bin/python modules/05-angular-momentum-and-spin/code/<name>.py`. Each script asserts its results against analytic values.

**`01_clebsch_gordan.py`** builds the matrices of Section 2 from (2.6) and checks (1.4); constructs the coupled basis for seven pairs $(j_1,j_2)$ by diagonalising $\hat{\mathbf J}^2$ on the product space, fixes phases by the Condon–Shortley rule and compares every coefficient with sympy's exact values; and checks (6.4)–(6.8), the Gaunt integral (8.6) and the splitting-matrix element of Section 8.4 by quadrature (with its selection rules, the $3m^2-\ell(\ell+1)$ pattern and the vanishing trace for $s>0$), and the Wigner–Eckart theorem (8.4) for $\hat{\mathbf J}$. Look for the block structure in $M$ and the multiplicities $2J+1$. *Try:* add a spin–orbit coupling $\zeta\,\hat{\mathbf J}_1\cdot\hat{\mathbf J}_2$ plus a Zeeman term and follow the levels from weak to strong field (compare Problem 7); couple three spins (Problem 12).

![Clebsch-Gordan matrix for 2 x 1 and the spectrum of J squared](figures/clebsch_gordan_2x1.png)

**`02_spin_precession_resonance.py`** compares $\langle\hat{\mathbf S}\rangle(t)$ for a free proton in 50 µT (2128.87 Hz; protons in water, as in Example 1 and script `04`, precess 25.7 ppm slower) with the classical solution of (5.4); integrates the lab-frame Schrödinger equation with a rotating field and compares with the Rabi formula (5.8); shows that a resonant pulse on a spin-3/2 gives populations $\lvert d^{3/2}_{m'm}(\theta)\rvert^2$; and solves the Bloch equations (5.11) for a free-induction decay and the line shapes (5.12). Note the sense of precession (from $+x$ towards $-y$ for $\gamma>0$) and that a field rotating the wrong way does almost nothing. *Try:* a linearly oscillating drive (Problem 13); a $\pi$ pulse with a spread of $\delta$, to produce a spin echo.

![Larmor precession, Rabi oscillations, free-induction decay and line shapes](figures/spin_precession_resonance.png)

**`03_wigner_d_rotation.py`** computes D-matrices from (7.2) and checks (7.3)–(7.5), the two-to-one map (4.6) and the sign $(-1)^{2j}$ at $2\pi$; rotates a random band-limited field by (7.7) and compares with direct evaluation of $f(R^{-1}\hat{\mathbf r})$; verifies (7.8), (7.9), (7.10) and the geodesy conversions (3.10)–(3.13) by quadrature; and reproduces Example 2. The lower-left panel is the pointwise error of the rotated expansion, at rounding level ($10^{-15}$). *Try:* rotate the degree-2 field to put the pole at the geomagnetic pole (Problem 5 gives its position); extend the check of (7.10) to half-integer $j$, where the range of $\gamma$ must be $4\pi$.

![Rotation of a spherical-harmonic expansion with Wigner D-matrices](figures/wigner_d_rotation.png)

**`04_proton_precession_earth_field.py`** computes $\gamma_p$ from $g_p\mu_N/\hbar$, the precession frequency over the range of the geomagnetic field (IGRF-14 dipole for the latitude dependence) and the polarisations of Example 1; then simulates a noisy free-precession signal and estimates its frequency, comparing the scatter over 200 trials with the Cramér–Rao bound. The line is 0.3 Hz wide, but its centre is determined to a few millihertz, about 0.1 nT. *Try:* shorten $T_2^*$ to mimic a field gradient and find where 0.1 nT resolution is lost.

![Proton precession frequency across the Earth's field and the precision of one reading](figures/proton_precession_earth_field.png)

## Common pitfalls

- **Spin as literal rotation of a small body.** A charged sphere with the electron's angular momentum and any plausible radius would have a surface speed far above $c$ (Problem 11), and no classical rotation gives $g=2$ or a sign change at $2\pi$. Spin is angular momentum because it generates rotations of the internal state.
- **"$\lvert j,j\rangle$ points along $z$."** The transverse components have mean square $\hbar^2j$. The cone of the vector model is a mnemonic, not a trajectory.
- **Treating $m$ of a real harmonic as an eigenvalue.** $\bar P_{\ell m}\cos m\phi$ has $\langle\hat L_z\rangle=0$. Selection rules such as $t=m-m'$ are statements in the complex basis.
- **Mixing normalisations and phases.** A stray $\sqrt{4\pi}$, $\sqrt{2-\delta_{m0}}$, $\sqrt{2\ell+1}$ or $(-1)^m$ is the usual cause of a wrong amplitude or sign when moving coefficients between geodesy, geomagnetism, seismology and quantum codes. Test a conversion on a single known harmonic.
- **Active versus passive rotations.** $D(R)$ rotates the field; $D^\dagger(R)$ re-expresses it in rotated axes. Test with a rotation about $z$.
- **Signs of $\gamma$.** Protons ($\gamma>0$) precess clockwise seen from the tip of $\mathbf B$, electrons the other way. A resonant field must rotate in the same sense.
- **Reading $T_2^*$ as a limit on precision.** Line width limits the resolution of two lines, not the location of one line's centre, which improves with signal-to-noise ratio.
- **Comparing reduced matrix elements across books** without checking the convention in (8.4).

## Summary

| Equation | Meaning |
|---|---|
| $\hat U(\hat{\mathbf n},\theta)=e^{-i\theta\hat{\mathbf n}\cdot\hat{\mathbf J}/\hbar}$ (1.3) | Angular momentum is the generator of rotations |
| $[\hat J_i,\hat J_j]=i\hbar\epsilon_{ijk}\hat J_k$ (1.4) | Rotations about different axes do not commute |
| $\hat{\mathbf J}^2\to\hbar^2j(j+1)$, $\hat J_z\to\hbar m$, $2j\in\mathbb N$ (2.4), (2.5) | Spectrum of any angular momentum |
| $\hat J_\pm\lvert j,m\rangle=\hbar\sqrt{j(j+1)-m(m\pm1)}\,\lvert j,m\pm1\rangle$ (2.6) | Ladder matrix elements; all matrices follow |
| $\hat{\mathbf L}^2=-\hbar^2\nabla_1^2$, eigenfunctions $Y_\ell^m$ (3.2), (3.5) | Orbital angular momentum; integer $\ell$ only |
| $c_{\ell m}=(-1)^m\sqrt{2\pi}(\bar C_{\ell m}-i\bar S_{\ell m})$ (3.12) | Geodesy to quantum conversion of coefficients |
| $\hat U=\cos\frac\theta2-i\sin\frac\theta2\,\boldsymbol\sigma\cdot\hat{\mathbf n}$ (4.3) | Spinor rotation; $2\pi$ gives $-1$; SU(2) covers SO(3) twice |
| $d\langle\hat{\mathbf S}\rangle/dt=\gamma\langle\hat{\mathbf S}\rangle\times\mathbf B$, $f_L=\lvert\gamma\rvert B/2\pi$ (5.4), (5.5) | Larmor precession; basis of scalar magnetometry |
| $P=\frac{\Omega_1^2}{\Omega^2}\sin^2\frac{\Omega t}{2}$ (5.8) | Rabi formula for magnetic resonance |
| Bloch equations (5.10)–(5.12) | Precession with relaxation times $T_1$, $T_2$ |
| $j_1\otimes j_2=\bigoplus_{J=\lvert j_1-j_2\rvert}^{j_1+j_2}J$ (6.2) | Triangle rule |
| $\hat{\mathbf J}_1\cdot\hat{\mathbf J}_2=\frac12(\hat{\mathbf J}^2-\hat{\mathbf J}_1^2-\hat{\mathbf J}_2^2)$ (6.5) | Coupled basis diagonalises scalar couplings |
| $c'_{\ell m'}=\sum_mD^\ell_{m'm}c_{\ell m}$, $D^j_{m'm}=e^{-im'\alpha}d^{\,j}_{m'm}(\beta)e^{-im\gamma}$ (7.7), (7.3) | Rotation of a harmonic expansion |
| $\langle j'm'\vert\hat T^{(k)}_q\vert jm\rangle=(-1)^{j'-m'}\bigl(\begin{smallmatrix}j'&k&j\\-m'&q&m\end{smallmatrix}\bigr)\langle j'\Vert\hat T^{(k)}\Vert j\rangle$ (8.4) | Wigner–Eckart: geometry times one reduced matrix element |
| $m'=m+q$, $\lvert j-k\rvert\le j'\le j+k$ (8.5) | Selection rules |

## Further reading

**Textbooks**

- J. J. Sakurai and J. Napolitano, *Modern Quantum Mechanics*, 3rd ed. (Cambridge University Press, 2020), chapter 3. Closest to this module; same conventions for rotations and D-matrices.
- C. Cohen-Tannoudji, B. Diu and F. Laloë, *Quantum Mechanics* (Wiley), chapters VI, IX and X.
- A. R. Edmonds, *Angular Momentum in Quantum Mechanics* (Princeton University Press, 1957). The reference whose conventions Dahlen and Tromp adopt.
- D. A. Varshalovich, A. N. Moskalev and V. K. Khersonskii, *Quantum Theory of Angular Momentum* (World Scientific, 1988). The formula collection.
- F. A. Dahlen and J. Tromp, *Theoretical Global Seismology* (Princeton University Press, 1998), chapters 13 and 14 and Appendices B and C.
- C. P. Slichter, *Principles of Magnetic Resonance*, 3rd ed. (Springer, 1990); M. H. Levitt, *Spin Dynamics*, 2nd ed. (Wiley, 2008), careful about the signs of Section 5.
- G. R. Coates, L. Xiao and M. G. Prammer, *NMR Logging: Principles and Applications* (Halliburton Energy Services, 1999).
- M. Ikeya, *New Applications of Electron Spin Resonance: Dating, Dosimetry and Microscopy* (World Scientific, 1993).

**Papers**

- W. Gerlach and O. Stern, Z. Phys. **9**, 349 (1922). The Stern–Gerlach experiment.
- F. Bloch, "Nuclear induction", Phys. Rev. **70**, 460 (1946); E. L. Hahn, "Spin echoes", Phys. Rev. **80**, 580 (1950).
- A. W. Overhauser, "Polarization of nuclei in metals", Phys. Rev. **92**, 411 (1953); M. Packard and R. Varian, "Free nuclear induction in the Earth's magnetic field", Phys. Rev. **93**, 941 (1954).
- H. I. Ewen and E. M. Purcell, "Observation of a line in the galactic radio spectrum", Nature **168**, 356 (1951).
- H. Rauch et al., "Verification of coherent spinor rotation of fermions", Phys. Lett. A **54**, 425 (1975); S. A. Werner, R. Colella, A. W. Overhauser and C. F. Eagen, Phys. Rev. Lett. **35**, 1053 (1975).
- G. Backus and F. Gilbert, "The rotational splitting of the free oscillations of the Earth", Proc. Natl. Acad. Sci. **47**, 362 (1961).
- R. A. Phinney and R. Burridge, Geophys. J. R. Astron. Soc. **34**, 451 (1973); J. H. Woodhouse and F. A. Dahlen, Geophys. J. R. Astron. Soc. **53**, 335 (1978). Generalised spherical harmonics; splitting by aspherical structure.
- I. K. Kominis, T. W. Kornack, J. C. Allred and M. V. Romalis, Nature **422**, 596 (2003); D. Budker and M. Romalis, "Optical magnetometry", Nature Phys. **3**, 227 (2007), arXiv:physics/0611246.
- J. D. Bowman et al., Nature **555**, 67 (2018); S. Singh et al., Nature Astron. **6**, 607 (2022), arXiv:2112.06778. The contested cosmic-dawn 21 cm signal.
- M. A. Wieczorek and M. Meschede, "SHTools: tools for working with spherical harmonics", Geochem. Geophys. Geosyst. **19**, 2574 (2018). The conventions of Section 3.4 in software.
