# Module 10: Symmetries

## Overview

A symmetry is a transformation that leaves something unchanged. In quantum mechanics the statement has unusual force. The states of a system form a linear space, a symmetry acts on that space by linear (or antilinear) operators, and linear algebra then delivers results that need no knowledge of the forces involved: which energy levels must be degenerate and by how much, which transitions cannot happen, which quantities are conserved, and how a level splits when the symmetry is lowered.

This module assembles the general theory: Wigner's theorem, which says that every symmetry is represented by a unitary or an antiunitary operator; the link between continuous symmetries and conservation laws; parity and time reversal, and the degeneracy that time reversal forces on every system with an odd number of electrons; the representation theory a working physicist needs (characters, the great orthogonality theorem, irreducible representations as the origin of degeneracy, Lie groups and algebras); and the Wigner–Eckart theorem, which separates every matrix element into a geometric factor fixed by symmetry and a number that contains the physics. The last sections apply the machinery to hidden symmetry (hydrogen), gauge symmetry and crystals, and take a first look at spontaneous symmetry breaking and CPT.

You already use much of this. The count of 21, 9, 5, 3 or 2 independent elastic constants is a representation-theory calculation, and Section 8 does it with the formula that classifies the vibrations of a water molecule and splits the $d$ levels of iron in a mantle mineral.

**Prerequisites.** [Module 05](../05-angular-momentum-and-spin/README.md) (rotations, SU(2), Clebsch–Gordan coefficients, the statement of the Wigner–Eckart theorem) and [Module 06](../06-central-potentials-hydrogen/README.md) (hydrogen, the Runge–Lenz vector, minimal coupling). Degenerate perturbation theory from [Module 07](../07-approximation-methods/README.md) is used in the examples, and bands from [Module 03](../03-one-dimensional-systems/README.md) in Section 8.

**Learning objectives.** After this module you will be able to

- state Wigner's theorem, distinguish unitary from antiunitary operators, and explain why time reversal must be antiunitary;
- derive a conservation law from a continuous symmetry, and construct the operators for translations, rotations and Galilean boosts;
- use parity and time reversal to derive selection rules, prove Kramers' theorem, and explain why a permanent electric dipole moment of a particle violates both P and T;
- use a character table to reduce a representation, predict degeneracies and splittings, and classify the vibrations of a molecule with their infrared and Raman activity;
- state and prove the Wigner–Eckart theorem for a finite or compact group and count the independent reduced matrix elements;
- recognise SU(2), SU(3) and SO(4) multiplets, and explain what distinguishes a gauge redundancy from a symmetry;
- derive Bloch's theorem from the representation theory of translations, count the independent components of a material tensor in any crystal class, and compute a crystal-field splitting;
- quote, with numbers, the experimental status of P, CP, T and CPT.

## Bridge from wave physics

| Geophysics or classical waves | Quantum mechanics | Status of the analogy |
|---|---|---|
| Neumann's principle: a material tensor is invariant under the point group of the crystal; 21, 13, 9, 7, 6, 5, 3, 2 elastic constants | The Hamiltonian commutes with the symmetry group; the number of invariants is the multiplicity of the trivial representation, eq. (4.4) | Exact; the same character formula (Section 8.3) |
| Degenerate singlets of a multiplet ${}_nS_\ell$ in a spherical Earth; splitting by rotation, ellipticity and heterogeneity | Degenerate levels as irreducible representations; splitting on lowering the symmetry | Exact |
| Selection rules for mode coupling by structure of degree $s$ | Wigner–Eckart theorem | Exact ([Module 05](../05-angular-momentum-and-spin/README.md), Section 8.4) |
| Floquet–Bloch waves in a periodically layered medium; pass bands and stop bands | Bloch's theorem; energy bands | Exact (Section 8.1) |
| Source–receiver reciprocity, $G(\mathbf x,\mathbf x')=G(\mathbf x',\mathbf x)$, in a non-rotating Earth; its failure with rotation | Symmetry of the resolvent and of the S-matrix under exchange of source and detector, eq. (3.7); its failure in a magnetic field | Exact, including the caveat that absorption (attenuation, a complex potential) breaks time-reversal invariance but not reciprocity (Section 3.3) |
| The three acoustic branches of a crystal, and its shear rigidity, exist because the lattice breaks translation symmetry | Goldstone modes of a spontaneously broken continuous symmetry | Exact for the crystal (Section 9.1). Sound in a fluid is not a Goldstone mode: it follows from conservation of mass and momentum |
| Gauge freedom of the Helmholtz potentials of elastodynamics | Gauge freedom of $\mathbf A$, $\varphi$ and the phase of $\psi$ | Partial: both are redundancies of description, but the quantum one has observable holonomies (Section 7) |

Where the map fails:

1. **States are rays, so symmetries can act up to a phase.** A symmetry group acts on a classical field by a true representation. A quantum state is a vector up to a phase, and a group may be represented only up to phases. Spin-½, the mass in Galilean quantum mechanics and the magnetic translations of Section 7 live in that gap and have no classical-wave counterpart.
2. **Time reversal is antiunitary and can square to $-1$.** For a real wave equation of second order in time, time reversal is $t\to-t$. For the Schrödinger equation, of first order in time with an explicit $i$, it involves complex conjugation, and for half-integer spin it squares to $-1$. The resulting Kramers degeneracy has no analogue for elastic modes: a non-rotating, lossless Earth model of arbitrary shape has, generically, no degenerate modes at all.
3. **Selection rules are absolute for single quanta.** A classical forbidden coupling is a zero coefficient in a continuous response. In quantum mechanics it is a transition that never occurs, however long one waits, so a single observed event is a discovery. Null tests of this kind are among the most sensitive measurements in physics (Section 9.2 and Applications).
4. **Conserved quantities are operators.** A conserved generator has a spectrum, and its eigenvalues label states and add over subsystems.

## 1. What a symmetry is: Wigner's theorem

### 1.1 Symmetries act on rays

A physical state is a ray: the set of vectors $e^{i\alpha}\lvert\psi\rangle$ for all real $\alpha$. What can be measured are transition probabilities $\lvert\langle\phi\vert\psi\rangle\rvert^2$, which depend only on the rays. A **symmetry transformation** is a one-to-one map of rays onto rays, $\psi\mapsto\psi'$, that preserves every transition probability:

$$
\lvert\langle\phi'\vert\psi'\rangle\rvert^2=\lvert\langle\phi\vert\psi\rangle\rvert^2\qquad\text{for all }\phi,\psi . \tag{1.1}
$$

**Symbols**

- $\lvert\psi'\rangle$, $\lvert\phi'\rangle$: any vectors in the image rays of $\lvert\psi\rangle$, $\lvert\phi\rangle$ (dimensionless, normalised).

Nothing here mentions the Hamiltonian; whether the dynamics respects a symmetry is a separate question (Section 1.3).

**Wigner's theorem.** For any symmetry transformation the phases of the image vectors can be chosen so that $\lvert\psi'\rangle=\hat U\lvert\psi\rangle$ for all $\psi$, where $\hat U$ is either linear and unitary or antilinear and antiunitary. $\hat U$ is unique up to an overall phase.

*Proof sketch.* Take an orthonormal basis $\lvert e_k\rangle$, $k=1,2,\dots$. By (1.1) the images $\lvert e_k'\rangle$ are orthonormal, and they are complete because the map is onto. Consider $\lvert f_k\rangle=(\lvert e_1\rangle+\lvert e_k\rangle)/\sqrt2$. Its image has overlap of modulus $1/\sqrt2$ with $\lvert e_1'\rangle$ and $\lvert e_k'\rangle$ and zero with the others, so it is $(\lvert e_1'\rangle+e^{i\beta_k}\lvert e_k'\rangle)/\sqrt2$ up to a phase; absorb $e^{i\beta_k}$ into the definition of $\lvert e_k'\rangle$. Now take a general $\lvert\psi\rangle=\sum_kc_k\lvert e_k\rangle$ with image $\sum_kc_k'\lvert e_k'\rangle$. Overlaps with $\lvert e_k\rangle$ give $\lvert c_k'\rvert=\lvert c_k\rvert$; overlaps with $\lvert f_k\rangle$ give $\lvert c_1'+c_k'\rvert=\lvert c_1+c_k\rvert$. Expanding the squares (and taking $c_1\ne0$), the ratio $c_k'/c_1'$ has the same modulus and the same real part as $c_k/c_1$, so

$$
\frac{c_k'}{c_1'}=\frac{c_k}{c_1}\qquad\text{or}\qquad\frac{c_k'}{c_1'}=\Bigl(\frac{c_k}{c_1}\Bigr)^{*} .
$$

**Symbols**

- $c_k$, $c_k'$: expansion coefficients of a state and of its image (dimensionless complex numbers).

The remaining step is to show that the same alternative holds for every $k$ and every state; a mixed choice is excluded by applying (1.1) to suitable pairs of states (Weinberg, *The Quantum Theory of Fields* vol. 1, chapter 2, appendix A; Bargmann 1964). Choosing the free phase so that $c_1'=c_1$ in the first case and $c_1'=c_1^*$ in the second gives $\lvert\psi'\rangle=\sum_kc_k\lvert e_k'\rangle$, a linear unitary map, or $\lvert\psi'\rangle=\sum_kc_k^*\lvert e_k'\rangle$, an antilinear one. $\blacksquare$

### 1.2 Unitary and antiunitary operators

An operator $\hat\Theta$ is **antilinear** if $\hat\Theta(a\lvert\psi\rangle+b\lvert\phi\rangle)=a^*\hat\Theta\lvert\psi\rangle+b^*\hat\Theta\lvert\phi\rangle$, and **antiunitary** if in addition

$$
\langle\hat\Theta\phi\vert\hat\Theta\psi\rangle=\langle\phi\vert\psi\rangle^{*}=\langle\psi\vert\phi\rangle . \tag{1.2}
$$

**Symbols**

- $\hat\Theta$: an antiunitary operator (dimensionless). $\lvert\hat\Theta\psi\rangle$ means $\hat\Theta\lvert\psi\rangle$; Dirac's convention of letting an operator act to the left is unsafe for antilinear operators and is not used here.

Every antiunitary operator can be written $\hat\Theta=\hat U\hat K$, where $\hat U$ is unitary and $\hat K$ is complex conjugation of the coefficients *in a chosen basis*. $\hat K$ depends on the basis; the product does not. Three facts are used repeatedly. The product of two antiunitary operators is unitary; in particular $\hat\Theta^2$ is unitary and can be a non-trivial phase. An antiunitary operator has no eigenvalues in the useful sense: if $\hat\Theta\lvert\psi\rangle=\lambda\lvert\psi\rangle$, then $\hat\Theta(e^{i\alpha}\lvert\psi\rangle)=\lambda e^{-2i\alpha}(e^{i\alpha}\lvert\psi\rangle)$, so the phase of $\lambda$ is arbitrary and no conserved quantum number is attached to it. And a symmetry that belongs to a continuous family connected to the identity is unitary, because it is the square of another member of the family, $\hat U(g)=\hat U(\sqrt g)^2$ up to a phase, and the square of either kind of operator is unitary. Antiunitary operators arise only for discrete symmetries, and in practice only for those that reverse time.

### 1.3 Symmetries of the dynamics

A symmetry $\hat U$ is a symmetry *of a system with Hamiltonian $\hat H$* if it maps solutions of the Schrödinger equation to solutions. For a time-independent unitary $\hat U$ this is

$$
\hat U\hat H\hat U^\dagger=\hat H\quad\Longleftrightarrow\quad[\hat H,\hat U]=0 . \tag{1.3}
$$

Two consequences follow at once, and the rest of the module elaborates them.

*Degeneracy.* If $\hat H\lvert\psi\rangle=E\lvert\psi\rangle$ then $\hat H\hat U\lvert\psi\rangle=E\,\hat U\lvert\psi\rangle$. Each eigenspace of $\hat H$ is mapped into itself by every symmetry operator. If two symmetry operators do not commute with each other, they cannot both be diagonal in that eigenspace, and some eigenspaces must have dimension greater than one. Degeneracy is the signature of a non-abelian symmetry group (or of an antiunitary symmetry, Section 3).

*Conservation and selection rules.* In the Heisenberg picture $d\hat U/dt=(i/\hbar)[\hat H,\hat U]=0$. An initial eigenstate of $\hat U$ remains one, and transition amplitudes to states with a different eigenvalue vanish.

Observables transform by conjugation, $\hat A\mapsto\hat U\hat A\hat U^\dagger$.

### 1.4 Projective representations and superselection

Let a group $G$ of transformations act on a system, each $g\in G$ represented by $\hat U(g)$. Since $\hat U(g)$ is fixed only up to a phase, the group multiplication law is reproduced only up to a phase:

$$
\hat U(g_1)\hat U(g_2)=e^{i\varphi(g_1,g_2)}\,\hat U(g_1g_2) . \tag{1.4}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $g_1,g_2$ | elements of the symmetry group $G$ | — |
| $\hat U(g)$ | operator representing $g$ on Hilbert space | dimensionless |
| $\varphi(g_1,g_2)$ | real phase, constrained by associativity (a "2-cocycle") | rad |

If the phases can be removed by redefining $\hat U(g)\to e^{i\alpha(g)}\hat U(g)$, the representation is an ordinary one. If they cannot, it is **projective**. There are two sources of irremovable phases, and both occur in elementary quantum mechanics.

*Topology of the group.* The rotation group SO(3) is not simply connected: a rotation by $2\pi$ is a closed path that cannot be shrunk to a point, while a rotation by $4\pi$ can. Accordingly $\hat U(2\pi)$ may be $-\mathbb 1$: the half-integer spins, which are ordinary representations of the covering group SU(2) ([Module 05](../05-angular-momentum-and-spin/README.md), Section 4.3).

*A central term in the Lie algebra.* The commutators of the generators may close only up to a multiple of the identity. Translations and Galilean boosts commute as transformations of space and time, but their generators obey $[\hat K_i,\hat P_j]=i\hbar M\delta_{ij}$ (Section 2.3), and the mass $M$ cannot be removed by redefinition. The same structure appears for translations in a magnetic field, with the flux in place of the mass (Section 7).

**Superselection rules.** A rotation by $2\pi$ is no transformation at all, yet it multiplies states of half-integer total angular momentum by $-1$ and leaves those of integer angular momentum alone. Applied to $\lvert\psi\rangle=a\lvert\text{integer}\rangle+b\lvert\text{half-integer}\rangle$ it changes the relative sign. If the operation has no physical effect, the relative phase cannot be observable: no observable has matrix elements between the two sectors, and the superposition is indistinguishable from a mixture with weights $\lvert a\rvert^2$, $\lvert b\rvert^2$. This is the *univalence* superselection rule (Wick, Wightman and Wigner 1952). Electric charge defines sectors in the same way, and in Galilean quantum mechanics so does the total mass (Bargmann 1954; Section 2.3). A superselection rule is stronger than a conservation law: it restricts which operators are observables.

How fundamental such rules are is debated. The univalence argument above is generally accepted. For charge, Aharonov and Susskind (1967) argued that coherence between sectors becomes observable relative to a second system that serves as a phase reference, in the way that the phase between states of different $J_z$ is defined only relative to a set of axes; on that view a superselection rule expresses the absence of a suitable reference system, not a restriction on the superposition principle. Both readings give the same predictions for every experiment performed so far.

## 2. Continuous symmetries, generators and conservation laws

### 2.1 Generators and Noether's theorem

A one-parameter group of unitary symmetries $\hat U(s)$, with $\hat U(s_1)\hat U(s_2)=\hat U(s_1+s_2)$ and $\hat U(0)=\mathbb 1$, has the form (Stone's theorem)

$$
\hat U(s)=e^{-is\hat G/\hbar},\qquad \hat G=i\hbar\,\frac{d\hat U}{ds}\Big\vert_{s=0} . \tag{2.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $s$ | real parameter of the transformation (a length, an angle, a time, a velocity) | units of the parameter |
| $\hat G$ | generator: a Hermitian operator, hence an observable | J s divided by the units of $s$ |

Unitarity of $\hat U$ is equivalent to Hermiticity of $\hat G$. If $\hat U(s)$ commutes with $\hat H$ for all $s$, differentiating (1.3) at $s=0$ gives $[\hat H,\hat G]=0$, and the Heisenberg equation of motion gives

$$
\frac{d\hat G}{dt}=\frac{i}{\hbar}[\hat H,\hat G]+\frac{\partial\hat G}{\partial t}=0 . \tag{2.2}
$$

Every continuous symmetry of the Hamiltonian comes with a conserved observable, its generator. This is Noether's theorem in quantum form, shorter than the classical proof because the generator and the conserved quantity are the same object. The last term in (2.2) is needed only when the generator depends explicitly on time, as for boosts. Time translation is the case $\hat G=\hat H$, $\hat U(\tau)=e^{-i\hat H\tau/\hbar}$: energy is conserved when $\hat H$ has no explicit time dependence.

| Symmetry | Parameter | Generator | Conserved when |
|---|---|---|---|
| Translation in space | displacement $\mathbf a$ (m) | total momentum $\hat{\mathbf P}$ | the system is isolated, or the medium is homogeneous |
| Rotation | axis and angle $\hat{\mathbf n}\phi$ (rad) | total angular momentum $\hat{\mathbf J}$ | the system is isolated, or the potential is central |
| Translation in time | $\tau$ (s) | $\hat H$ | $\hat H$ has no explicit time dependence |
| Galilean boost | velocity $\mathbf v$ (m/s) | $-\hat{\mathbf K}$, with $\hat{\mathbf K}=M\hat{\mathbf X}-\hat{\mathbf P}t$ | the system is isolated |
| Phase rotation | angle $\alpha$ (rad) | charge $\hat Q$ (times $\hbar/e$), or particle number (times $\hbar$) | charge: always, as far as is known; particle number: in non-relativistic quantum mechanics, where particles are neither created nor destroyed |

### 2.2 Translations and rotations

The translation operator moves a state by $\mathbf a$: $\hat T(\mathbf a)\lvert\mathbf x\rangle=\lvert\mathbf x+\mathbf a\rangle$, so on wavefunctions $(\hat T(\mathbf a)\psi)(\mathbf x)=\psi(\mathbf x-\mathbf a)$. Taylor's theorem, $\psi(\mathbf x-\mathbf a)=e^{-\mathbf a\cdot\nabla}\psi(\mathbf x)$, identifies the generator:

$$
\hat T(\mathbf a)=e^{-i\mathbf a\cdot\hat{\mathbf P}/\hbar},\qquad \hat T^\dagger(\mathbf a)\,\hat{\mathbf x}\,\hat T(\mathbf a)=\hat{\mathbf x}+\mathbf a,\qquad \hat T^\dagger(\mathbf a)\,\hat{\mathbf p}\,\hat T(\mathbf a)=\hat{\mathbf p} . \tag{2.3}
$$

**Symbols**

- $\hat T(\mathbf a)$: translation by the vector $\mathbf a$ (m); dimensionless unitary operator.
- $\hat{\mathbf P}$: total momentum, $\sum_a\hat{\mathbf p}_a$ over the particles (kg m/s).

Translations commute with one another, so their irreducible representations are one-dimensional: the plane waves $e^{i\mathbf k\cdot\mathbf x}$, with $\hat T(\mathbf a)\to e^{-i\mathbf k\cdot\mathbf a}$. Fourier analysis is the representation theory of the translation group, and momentum conservation is the statement that a translation-invariant operator is diagonal in $\mathbf k$. When the invariance is only under a lattice of translations, the same argument gives Bloch's theorem (Section 8.1).

Rotations were treated in [Module 05](../05-angular-momentum-and-spin/README.md): $\hat U(\hat{\mathbf n},\phi)=e^{-i\phi\,\hat{\mathbf n}\cdot\hat{\mathbf J}/\hbar}$. Because rotations about different axes do not commute, the generators obey $[\hat J_i,\hat J_j]=i\hbar\epsilon_{ijk}\hat J_k$, the irreducible representations have dimension $2j+1$, and a rotation-invariant Hamiltonian has $(2j+1)$-fold degenerate levels: the pattern of Section 1.3 in its best-known instance.

### 2.3 Galilean boosts

A boost changes to a frame moving with velocity $-\mathbf v$, so that every particle gains velocity $\mathbf v$. On the operators of a single particle it must act as

$$
\hat G^\dagger(\mathbf v)\,\hat{\mathbf x}\,\hat G(\mathbf v)=\hat{\mathbf x}+\mathbf vt,\qquad \hat G^\dagger(\mathbf v)\,\hat{\mathbf p}\,\hat G(\mathbf v)=\hat{\mathbf p}+m\mathbf v . \tag{2.4}
$$

**Symbols**

- $\hat G(\mathbf v)$: the boost operator, constructed next (dimensionless); $\mathbf v$: boost velocity (m/s); $m$: mass of the particle (kg); $t$: the time at which the boost is applied (s).

The operator that does this is

$$
\hat G(\mathbf v)=e^{i\mathbf v\cdot\hat{\mathbf K}/\hbar},\qquad \hat{\mathbf K}=m\hat{\mathbf x}-\hat{\mathbf p}\,t . \tag{2.5}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\hat G(\mathbf v)$ | boost by velocity $\mathbf v$, at time $t$ | dimensionless |
| $\hat{\mathbf K}$ | boost generator. For $N$ particles, $\hat{\mathbf K}=M\hat{\mathbf X}-\hat{\mathbf P}t$ with $M$ the total mass and $\hat{\mathbf X}$ the centre of mass | kg m |

Check: $[\hat K_j,\hat x_i]=-t[\hat p_j,\hat x_i]=i\hbar t\,\delta_{ij}$ and $[\hat K_j,\hat p_i]=m[\hat x_j,\hat p_i]=i\hbar m\,\delta_{ij}$, so $\hat G^\dagger\hat x_i\hat G=\hat x_i-(i/\hbar)v_j[\hat K_j,\hat x_i]=\hat x_i+v_it$ and $\hat G^\dagger\hat p_i\hat G=\hat p_i+mv_i$ exactly, the series terminating because the commutators are numbers. To find the action on a wavefunction, split the exponential with the Baker–Campbell–Hausdorff identity $e^{\hat A+\hat B}=e^{\hat A}e^{\hat B}e^{-[\hat A,\hat B]/2}$, valid when $[\hat A,\hat B]$ is a number. With $\hat A=im\mathbf v\cdot\hat{\mathbf x}/\hbar$ and $\hat B=-it\,\mathbf v\cdot\hat{\mathbf p}/\hbar$, $[\hat A,\hat B]=imv^2t/\hbar$, and since $e^{\hat B}$ is a translation by $\mathbf vt$,

$$
\psi'(\mathbf x,t)=\exp\!\Bigl[\frac{i}{\hbar}\Bigl(m\mathbf v\cdot\mathbf x-\tfrac12mv^2t\Bigr)\Bigr]\,\psi(\mathbf x-\mathbf vt,\,t) . \tag{2.6}
$$

**Symbols**

- $\psi'(\mathbf x,t)$: wavefunction of the boosted state ($\text{m}^{-3/2}$).

The wavefunction is not a scalar under boosts. Besides being carried along, it acquires the phase of a plane wave of momentum $m\mathbf v$ and energy $\tfrac12mv^2$, so that $e^{i(\mathbf k\cdot\mathbf x-\omega t)}$ with $\omega=\hbar k^2/2m$ goes to a plane wave with $\mathbf k'=\mathbf k+m\mathbf v/\hbar$ and $\omega'=\hbar k'^2/2m$. A classical wave in a medium keeps its wavelength under a change of frame; the de Broglie wavelength changes (Problem 2).

The boost is a symmetry of the dynamics when $\hat{\mathbf K}$ is conserved in the sense of (2.2). For $\hat H=\hat{\mathbf p}^2/2m+V(\hat{\mathbf x})$,

$$
\frac{d\hat{\mathbf K}}{dt}=\frac{i}{\hbar}[\hat H,m\hat{\mathbf x}-\hat{\mathbf p}t]-\hat{\mathbf p}=\hat{\mathbf p}+t\,\nabla V-\hat{\mathbf p}=t\,\nabla V,
$$

which vanishes only for a free particle. For an isolated system of particles interacting through potentials that depend on relative coordinates, $\hat{\mathbf K}=M\hat{\mathbf X}-\hat{\mathbf P}t$ is conserved, and its conservation is the centre-of-mass theorem $\hat{\mathbf X}(t)=\hat{\mathbf X}(0)+\hat{\mathbf P}t/M$. The algebra of the generators is

$$
[\hat K_i,\hat P_j]=i\hbar M\delta_{ij},\qquad[\hat K_i,\hat H]=i\hbar\hat P_i,\qquad[\hat K_i,\hat K_j]=0,\qquad[\hat J_i,\hat K_j]=i\hbar\epsilon_{ijk}\hat K_k . \tag{2.7}
$$

**Symbols**

- $M$: total mass of the system (kg), appearing as a *central charge*: a multiple of the identity in a commutator of generators.

The first relation is the central term promised in Section 1.4. A boost followed by a translation, and then their inverses in the same order (the rightmost operator acts first), is, as a transformation of space and time, the identity; on Hilbert space, using $e^{\hat A}e^{\hat B}e^{-\hat A}e^{-\hat B}=e^{[\hat A,\hat B]}$,

$$
\hat T^\dagger(\mathbf a)\,\hat G^\dagger(\mathbf v)\,\hat T(\mathbf a)\,\hat G(\mathbf v)=e^{-iM\mathbf a\cdot\mathbf v/\hbar} . \tag{2.8}
$$

For a sector of fixed $M$ this is an unobservable overall phase. For a superposition of states of different total mass it would be a relative phase produced by doing nothing, so such superpositions carry no observable coherence: mass is superselected in Galilean quantum mechanics. (In relativistic theory mass is not a central charge and the rule disappears, as it must, since an excited atom is heavier than a ground-state one by $\Delta E/c^2$.)

The algebra also restricts the Hamiltonian: $[\hat K_i,\hat H]=i\hbar\hat P_i$ requires $\hat H=\hat{\mathbf P}^2/2M+\hat H_{\rm int}$. The quadratic kinetic energy is a consequence of Galilean symmetry, as $E=\sqrt{p^2c^2+m^2c^4}$ is of Lorentz symmetry ([Module 18](../18-relativistic-qm/README.md)).

## 3. Parity and time reversal

### 3.1 Parity

Spatial inversion $\mathbf x\to-\mathbf x$ is represented by a unitary operator $\hat\Pi$ with

$$
\hat\Pi\,\hat{\mathbf x}\,\hat\Pi^\dagger=-\hat{\mathbf x},\qquad\hat\Pi\,\hat{\mathbf p}\,\hat\Pi^\dagger=-\hat{\mathbf p},\qquad\hat\Pi\,\hat{\mathbf J}\,\hat\Pi^\dagger=+\hat{\mathbf J},\qquad\hat\Pi^2=\mathbb 1 . \tag{3.1}
$$

**Symbols**

- $\hat\Pi$: parity operator (dimensionless), $(\hat\Pi\psi)(\mathbf x)=\psi(-\mathbf x)$ for a spinless particle. It is unitary and Hermitian, with eigenvalues $\pm1$ ("even" and "odd").

It is unitary, not antiunitary, because it preserves $[\hat x,\hat p]=i\hbar$. Vectors that change sign ($\mathbf x$, $\mathbf p$, the electric field $\boldsymbol{\mathcal E}$, the electric dipole moment) are *polar*; those that do not ($\mathbf L=\mathbf x\times\mathbf p$, spin, the magnetic field $\mathbf B$, magnetic moments) are *axial*. The product of an axial and a polar vector, such as $\mathbf S\cdot\mathbf p$, is a pseudoscalar: rotation invariant but odd under parity. A non-zero expectation value of a pseudoscalar in a process whose initial state has definite parity is how parity violation is detected (Applications).

Inversion commutes with rotations, so $\hat\Pi$ is a multiple of the identity in each irreducible representation of the rotation group. For orbital states that multiple is $(-1)^\ell$ ([Module 05](../05-angular-momentum-and-spin/README.md), eq. (3.7)). Particles also carry an *intrinsic* parity, fixed by convention for some (proton, neutron, electron: $+1$) and then determined by experiment for others (the pion: $-1$).

If $[\hat H,\hat\Pi]=0$, non-degenerate eigenstates have definite parity, and operators obey a selection rule. Let $\hat O$ have parity $\eta_O=\pm1$, meaning $\hat\Pi\hat O\hat\Pi^\dagger=\eta_O\hat O$, and let $\lvert a\rangle$, $\lvert b\rangle$ have parities $\eta_a,\eta_b$. Inserting $\hat\Pi^\dagger\hat\Pi=\mathbb 1$ twice,

$$
\langle b\vert\hat O\vert a\rangle=\langle b\vert\hat\Pi^\dagger\,(\hat\Pi\hat O\hat\Pi^\dagger)\,\hat\Pi\vert a\rangle=\eta_b\,\eta_O\,\eta_a\,\langle b\vert\hat O\vert a\rangle,
\qquad\text{so}\quad\langle b\vert\hat O\vert a\rangle=0\ \text{ unless }\ \eta_b\eta_O\eta_a=+1 . \tag{3.2}
$$

**Symbols**

- $\eta_a,\eta_b,\eta_O$: parities ($\pm1$) of the initial state, the final state and the operator (dimensionless).

Two standard consequences. *Laporte's rule*: electric dipole transitions, driven by the odd operator $\hat{\mathbf d}=q\hat{\mathbf x}$, connect only states of opposite parity. *No permanent electric dipole moment*: $\langle a\vert\hat{\mathbf d}\vert a\rangle=0$ in any state of definite parity. A polar molecule such as HCl or H$_2$O does not contradict this: its rotational eigenstates have definite parity and zero $\langle\hat{\mathbf d}\rangle$, but levels of opposite parity lie so close (a rotational spacing, or for NH$_3$ the inversion splitting, 23.87 GHz in the $J=K=3$ level) that a modest field mixes them completely. The "permanent dipole" of chemistry is a transition moment between nearly degenerate parity eigenstates.

### 3.2 Time reversal

Time reversal, better called motion reversal, should leave positions alone and reverse momenta and angular momenta:

$$
\hat\Theta\,\hat{\mathbf x}\,\hat\Theta^{-1}=\hat{\mathbf x},\qquad\hat\Theta\,\hat{\mathbf p}\,\hat\Theta^{-1}=-\hat{\mathbf p},\qquad\hat\Theta\,\hat{\mathbf J}\,\hat\Theta^{-1}=-\hat{\mathbf J} . \tag{3.3}
$$

**Symbols**

- $\hat\Theta$: time-reversal operator (dimensionless).

*It must be antiunitary.* Apply (3.3) to the canonical commutator: $\hat\Theta[\hat x,\hat p]\hat\Theta^{-1}=-[\hat x,\hat p]$, that is $\hat\Theta\,(i\hbar)\,\hat\Theta^{-1}=-i\hbar$. A linear operator commutes with the number $i\hbar$; an antilinear one conjugates it. A second argument uses the dynamics. For $\hat\Theta$ to map a solution $\lvert\psi(t)\rangle$ to a solution $\hat\Theta\lvert\psi(-t)\rangle$ we need $\hat\Theta e^{+i\hat Ht/\hbar}=e^{-i\hat Ht/\hbar}\hat\Theta$. If $\hat\Theta$ were linear this would give $\hat\Theta\hat H=-\hat H\hat\Theta$, and every state of energy $E$ would have a partner of energy $-E$, which is impossible for a spectrum bounded below and not above, such as a free particle's. With $\hat\Theta$ antilinear, the same condition reads $[\hat\Theta,\hat H]=0$.

*Spinless particles.* In the position representation $\hat{\mathbf x}$ is real and $\hat{\mathbf p}=-i\hbar\nabla$ is imaginary, so $\hat\Theta=\hat K$, complex conjugation of the wavefunction: $\psi(\mathbf x,t)\to\psi^*(\mathbf x,-t)$. A Hamiltonian $\hat{\mathbf p}^2/2m+V(\mathbf x)$ with real $V$ is invariant. Three consequences: non-degenerate eigenfunctions can be chosen real; $\hat\Theta Y_\ell^m=Y_\ell^{m*}=(-1)^mY_\ell^{-m}$, which reverses $m$ as (3.3) requires; and a plane wave $e^{i\mathbf k\cdot\mathbf x}$ goes to $e^{-i\mathbf k\cdot\mathbf x}$. An external magnetic field breaks the invariance, since $(\hat{\mathbf p}-q\mathbf A)^2$ is not real; it is restored only if the currents that produce the field are reversed too.

*Spin.* In the standard basis $\hat S_x$ and $\hat S_z$ are real matrices and $\hat S_y$ is imaginary, so $\hat K$ alone reverses only $\hat S_y$. A rotation by $\pi$ about $y$ reverses the other two and leaves $\hat S_y$ alone. Hence, for any angular momentum in the standard basis $\lvert j,m\rangle$,

$$
\hat\Theta=e^{-i\pi\hat J_y/\hbar}\,\hat K,\qquad\hat\Theta\lvert j,m\rangle=(-1)^{j-m}\lvert j,-m\rangle,\qquad\text{spin-}\tfrac12:\ \hat\Theta=-i\sigma_y\hat K . \tag{3.4}
$$

**Symbols**

- $\hat K$: complex conjugation of the components in the $\lvert j,m\rangle$ basis, so that $\hat K\lvert j,m\rangle=\lvert j,m\rangle$.
- $e^{-i\pi\hat J_y/\hbar}$: rotation by $\pi$ about the $y$ axis; for spin-½ it is the real matrix $-i\sigma_y$.

The overall phase of $\hat\Theta$ is conventional. (Conjugating the position wavefunction and conjugating $\lvert\ell,m\rangle$ components are different operations, and on orbital states the two resulting definitions differ by the phase $(-1)^\ell$; for an electron one uses $\hat\Theta=-i\sigma_y\hat K$ with $\hat K$ conjugating the spinor wavefunction.) The square of $\hat\Theta$ does not depend on the convention, because $(e^{i\alpha}\hat\Theta)^2=e^{i\alpha}e^{-i\alpha}\hat\Theta^2$. The matrix $e^{-i\pi\hat J_y/\hbar}$ is real, so it commutes with $\hat K$, and $\hat K^2=\mathbb 1$:

$$
\hat\Theta^2=e^{-2\pi i\hat J_y/\hbar}=(-1)^{2j}=(-1)^{N} . \tag{3.5}
$$

**Symbols**

- $N$: the number of spin-½ particles in the system (electrons and nucleons). $2j$ is odd exactly when $N$ is odd.

Reversing the motion twice returns every observable to its original value but multiplies the state of a system with an odd number of fermions by $-1$. Since $\hat\Theta^2$ is a rotation by $2\pi$, this is the same sign as in Section 1.4.

**Kramers' theorem.** Let $[\hat H,\hat\Theta]=0$ and $\hat\Theta^2=-\mathbb 1$. Then every energy level is at least doubly degenerate. *Proof.* If $\hat H\lvert\psi\rangle=E\lvert\psi\rangle$, then $\hat\Theta\lvert\psi\rangle$ has the same energy. It is a different state, because (1.2), applied to the pair of vectors $\lvert\psi\rangle$ and $\hat\Theta\lvert\psi\rangle$, gives

$$
\langle\hat\Theta\psi\vert\hat\Theta(\hat\Theta\psi)\rangle=\langle\hat\Theta\psi\vert\psi\rangle
\quad\text{and}\quad\hat\Theta^2=-\mathbb 1
\quad\Longrightarrow\quad\langle\hat\Theta\psi\vert\psi\rangle=-\langle\hat\Theta\psi\vert\psi\rangle=0 . \tag{3.6}
$$

The state and its time reverse are orthogonal. $\blacksquare$

The theorem needs no spatial symmetry. An ion with an odd number of electrons on a crystal site of no symmetry, with spin–orbit coupling of any strength and in any electric field, has only *Kramers doublets*. A T-even perturbation cannot split them; a T-odd one, such as a magnetic field or exchange with a magnetically ordered neighbour, can. With an even number of electrons there is no such protection, and a low-symmetry environment generally removes all degeneracy. Electron paramagnetic resonance, which needs a pair of levels split by a field of a few tenths of a tesla, therefore works for essentially every odd-electron ion (Cr$^{3+}$, Fe$^{3+}$, Mn$^{2+}$, Cu$^{2+}$, Ti$^{3+}$) and only for favourable even-electron ones (Worked example 2; script 02).

### 3.3 What time-reversal invariance implies

*No electric dipole moment for a particle with spin.* Let $\lvert j,m\rangle$ be the states of a particle at rest (an electron, a neutron, a nucleus, an atom in a level with no degeneracy beyond the $2j+1$ orientations). By the projection theorem ([Module 05](../05-angular-momentum-and-spin/README.md), eq. (8.7)) any vector operator is proportional to $\hat{\mathbf J}$ within the multiplet, in particular $\hat{\mathbf d}=d\,\hat{\mathbf J}/(\hbar j)$. But $\hat{\mathbf d}$ is odd under parity and even under time reversal, while $\hat{\mathbf J}$ is even under parity and odd under time reversal. If either P or T is a symmetry, $d=0$: a permanent electric dipole moment of such a system violates **both** P and T. The magnetic moment $\hat{\boldsymbol\mu}=\gamma\hat{\mathbf J}$ passes both tests, since $\hat{\boldsymbol\mu}$ is axial and T-odd. Searches for electric dipole moments are among the most sensitive tests of fundamental symmetries (Worked example 4).

*Reciprocity.* For a time-reversal-invariant scattering system the S-matrix of [Module 09](../09-scattering-theory/README.md) obeys $\langle\beta\vert\hat S\vert\alpha\rangle=\langle\hat\Theta\alpha\vert\hat S\vert\hat\Theta\beta\rangle$: the amplitude for $\alpha\to\beta$ equals that for the reversed final state to go to the reversed initial state. For spinless scattering this is $f(\mathbf k',\mathbf k)=f(-\mathbf k,-\mathbf k')$, the quantum form of source–receiver reciprocity. It fails in a magnetic field, as seismic reciprocity fails for a rotating Earth unless the rotation is reversed as well (the Coriolis term is the analogue of the Lorentz force).

The statement is sharpest for the Green's function. For a spinless particle, $\hat\Theta=\hat K$ in the position representation, so $[\hat H,\hat\Theta]=0$ says that the kernel $\langle\mathbf x\vert\hat H\vert\mathbf x'\rangle$ is real. A real Hermitian kernel is symmetric, and so is every function of it, in particular the resolvent of [Module 09](../09-scattering-theory/README.md), Section 2.3:

$$
G^{(\pm)}(\mathbf x,\mathbf x';E)\equiv\langle\mathbf x\vert\,\frac{1}{E-\hat H\pm i\epsilon}\,\vert\mathbf x'\rangle=G^{(\pm)}(\mathbf x',\mathbf x;E),\qquad G^{(-)}(\mathbf x,\mathbf x';E)=G^{(+)}(\mathbf x,\mathbf x';E)^{*} . \tag{3.7}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $G^{(\pm)}(\mathbf x,\mathbf x';E)$ | retarded ($+$) and advanced ($-$) Green's function at energy $E$: the response at $\mathbf x$ to a point source at $\mathbf x'$ | $\text{J}^{-1}\,\text{m}^{-3}$ |
| $\epsilon$ | positive infinitesimal energy that selects outgoing ($+$) or incoming ($-$) waves | J |

The first equality is source–receiver reciprocity, and (10.2) of Module 09 is its far-field form. The second combines it with the relation $G^{(-)}(\mathbf x,\mathbf x')=G^{(+)}(\mathbf x',\mathbf x)^{*}$, which holds for any Hermitian $\hat H$: for a time-reversal-invariant system the advanced function is the complex conjugate of the retarded one, the time-reversed wave. Two refinements carry over unchanged to seismology. First, reciprocity needs only the symmetry of the kernel, not its Hermiticity. A complex absorbing potential, like anelastic attenuation, destroys time-reversal invariance in the literal sense (the reversed motion grows instead of decaying) and leaves reciprocity intact. Second, a term that is odd under motion reversal makes the kernel Hermitian but not symmetric. In a magnetic field $\hat H(\mathbf B)^{*}=\hat H(-\mathbf B)$, so that

$$
G^{(\pm)}(\mathbf x,\mathbf x';E;\mathbf B)=G^{(\pm)}(\mathbf x',\mathbf x;E;-\mathbf B) .
$$

**Symbols**

- $G^{(\pm)}(\mathbf x,\mathbf x';E;\mathbf B)$: the Green's function of (3.7) for the Hamiltonian with magnetic field $\mathbf B$ (T).

The same holds for the elastic Green's function of the rotating Earth, with the rotation vector $\boldsymbol\Omega$ (rad/s) in place of $\mathbf B$. This is the wave-mechanical root of the Onsager relations for transport coefficients in a field. With spin and spin–orbit coupling, $\hat\Theta$ is no longer $\hat K$ alone, and the exchanged source and receiver must have their spins reversed as well, as in the S-matrix relation above.

## 4. Representation theory for the working physicist

### 4.1 Representations and why they explain degeneracy

A **group** $G$ is a set with an associative product, an identity $e$ and inverses. Its **order** $\lvert G\rvert$ is the number of elements. Two elements $a,b$ are **conjugate** if $b=gag^{-1}$ for some $g$; conjugacy divides the group into **classes** (for a point group: operations of the same kind, such as all rotations by $120^\circ$ about equivalent axes).

A **representation** $\Gamma$ of dimension $d$ assigns to each $g$ an invertible $d\times d$ matrix $D(g)$ with $D(g_1)D(g_2)=D(g_1g_2)$. For finite and compact groups every representation is equivalent to a unitary one, and we assume unitarity. The symmetry operators $\hat U(g)$ of Section 1 form a representation on the whole Hilbert space, and on any invariant subspace with basis $\lvert i\rangle$,

$$
\hat U(g)\lvert i\rangle=\sum_{j=1}^{d}\lvert j\rangle\,D_{ji}(g) .
$$

**Symbols**

- $D_{ji}(g)$: matrix elements of the representation, $\langle j\vert\hat U(g)\vert i\rangle$ (dimensionless).
- $d$: dimension of the representation.

A representation is **reducible** if some proper subspace is invariant under all $D(g)$, in which case a change of basis brings every $D(g)$ to the same block-diagonal form; otherwise it is **irreducible** (an *irrep*). Every unitary representation is a direct sum of irreps, $\Gamma=\bigoplus_\mu a_\mu\Gamma^\mu$, with multiplicities $a_\mu$.

The connection with physics is immediate from Section 1.3. Each eigenspace of $\hat H$ is an invariant subspace, so it carries a representation of the symmetry group. If that representation is irreducible, of dimension $d_\mu$, the level is $d_\mu$-fold degenerate *because of the symmetry* and no symmetric perturbation can split it. If it is reducible, the coincidence of the irreducible pieces is "accidental": a generic symmetric perturbation separates them, and a persistent accidental degeneracy is evidence of a larger symmetry group (Section 6.3). So:

> The energy levels of a system are labelled by the irreducible representations of its symmetry group, and their degeneracies are the dimensions of those representations.

**Schur's lemma.** (i) A matrix $M$ that commutes with all matrices of an irrep, $MD(g)=D(g)M$, is a multiple of the identity. (ii) If $MD^\mu(g)=D^\nu(g)M$ for all $g$, with $\Gamma^\mu$ and $\Gamma^\nu$ inequivalent irreps, then $M=0$. *Proof.* (i) $M$ has an eigenvalue $\lambda$; the eigenspace of $M$ for $\lambda$ is invariant under all $D(g)$, since $MD(g)v=D(g)Mv=\lambda D(g)v$; by irreducibility it is the whole space. (ii) The kernel of $M$ is invariant under $D^\mu$ and the image of $M$ is invariant under $D^\nu$; irreducibility makes each either zero or everything, so $M$ is zero or invertible, and invertible would make the irreps equivalent. $\blacksquare$

Part (i) is the degeneracy statement again. Part (ii) says that a symmetric operator has no matrix elements between inequivalent irreps: $\hat H$ is block diagonal in a symmetry-adapted basis, which is why symmetry reduces the size of every eigenvalue problem.

### 4.2 The great orthogonality theorem and characters

For unitary irreps $\Gamma^\mu$, $\Gamma^\nu$ of a finite group,

$$
\sum_{g\in G}D^\mu_{ij}(g)^{*}\,D^\nu_{kl}(g)=\frac{\lvert G\rvert}{d_\mu}\,\delta_{\mu\nu}\,\delta_{ik}\,\delta_{jl} . \tag{4.1}
$$

**Symbols**

| Symbol | Meaning |
|---|---|
| $\mu,\nu$ | labels of inequivalent irreducible representations |
| $d_\mu$ | dimension of $\Gamma^\mu$ |
| $D^\mu_{ij}(g)$ | matrix elements of $\Gamma^\mu$ (dimensionless) |
| $\delta_{\mu\nu}$ | 1 if the irreps are the same, 0 if inequivalent |

*Proof sketch.* For any $d_\mu\times d_\nu$ matrix $X$, the group average $M=\sum_gD^\mu(g)^\dagger XD^\nu(g)$ satisfies $D^\mu(h)^\dagger MD^\nu(h)=M$ (relabel $g\to gh$), that is $MD^\nu(h)=D^\mu(h)M$. By Schur, $M=0$ if $\mu\ne\nu$ and $M=\lambda\mathbb 1$ if $\mu=\nu$, with $\lambda=\lvert G\rvert\operatorname{Tr}X/d_\mu$ from the trace. Choosing $X$ with a single non-zero entry, $X_{ik}=1$, gives (4.1). $\blacksquare$

The matrix elements $D^\mu_{ij}(g)$ are to a finite group what $e^{ikx}$ is to translations. For a compact Lie group the sum becomes an invariant integral over the group and the theorem is otherwise unchanged.

The matrices depend on the basis; their traces do not. The **character** of $g$ in a representation is $\chi(g)=\operatorname{Tr}D(g)$. Conjugate elements have equal characters, so $\chi$ is a function on classes, and $\chi(e)=d$. Setting $i=j$, $k=l$ in (4.1) and summing,

$$
\frac{1}{\lvert G\rvert}\sum_{c}n_c\,\chi^\mu(c)^{*}\,\chi^\nu(c)=\delta_{\mu\nu} . \tag{4.2}
$$

**Symbols**

- $c$: label of a conjugacy class; $n_c$: number of elements in it; $\chi^\mu(c)$: character of the class in irrep $\mu$ (dimensionless).

The characters of the irreps are orthonormal vectors in the space of class functions, and in fact a complete set. Hence, with the first statement obtained by reducing the regular representation (the group acting on itself by multiplication, whose character is $\lvert G\rvert$ at the identity and zero elsewhere, and which therefore contains each irrep $d_\mu$ times),

$$
\sum_\mu d_\mu^2=\lvert G\rvert,\qquad\text{number of irreps}=\text{number of classes} . \tag{4.3}
$$

For a reducible representation $\chi=\sum_\mu a_\mu\chi^\mu$, and (4.2) extracts the multiplicities:

$$
a_\mu=\frac{1}{\lvert G\rvert}\sum_cn_c\,\chi^\mu(c)^{*}\,\chi(c) . \tag{4.4}
$$

**Symbols**

- $a_\mu$: number of times the irrep $\Gamma^\mu$ occurs in the representation with character $\chi$ (a non-negative integer).

This **reduction formula** is the workhorse. It needs only the character table and the traces of the representation in hand, never the matrices of the irreps. The operator that projects any state onto its component transforming as $\Gamma^\mu$ is

$$
\hat P^\mu=\frac{d_\mu}{\lvert G\rvert}\sum_g\chi^\mu(g)^{*}\,\hat U(g) , \tag{4.5}
$$

**Symbols**

- $\hat P^\mu$: projector onto the states that transform as $\Gamma^\mu$ (dimensionless); $\hat U(g)$: the symmetry operators of Section 1.4.

It follows from (4.1) in the same way; for a cyclic group it is the discrete Fourier transform.

**Table 4.1.** Character table of $C_{3v}$, the symmetry group of NH$_3$ and of an equilateral triangle with distinguishable faces: order 6, three classes, and by (4.3) three irreps with $1^2+1^2+2^2=6$.

| $C_{3v}$ | $E$ | $2C_3$ | $3\sigma_v$ | transforms like |
|---|---|---|---|---|
| $A_1$ | 1 | 1 | 1 | $z$; $x^2+y^2$, $z^2$ |
| $A_2$ | 1 | 1 | $-1$ | $R_z$ |
| $E$ | 2 | $-1$ | 0 | $(x,y)$; $(R_x,R_y)$; $(x^2-y^2,xy)$, $(xz,yz)$ |

Notation: classes are labelled $E$ (identity), $C_n$ (rotation by $2\pi/n$), $\sigma$ (reflection), $i$ (inversion), $S_n$ (rotation–reflection). Irreps carry Mulliken labels: $A,B$ one-dimensional (even or odd under the principal rotation), $E$ two-dimensional, $T$ three-dimensional, with subscripts $g,u$ for even or odd under inversion. $R_z$ denotes a rotation about $z$, a component of an axial vector. The table follows from (4.2) and (4.3): the trivial irrep, the only other consistent assignment of $\pm1$, and a third row fixed by orthogonality. Script 01 computes the tables of $C_{2v}$, $C_{3v}$ and $D_{4h}$ numerically from the group multiplication alone.

### 4.3 Rotations, and lowering the symmetry

For the rotation group all rotations by the same angle are conjugate, and the character of a rotation by $\phi$ in the spin-$j$ representation is the trace of $e^{-i\phi\hat J_z/\hbar}$:

$$
\chi^{j}(\phi)=\sum_{m=-j}^{j}e^{-im\phi}=\frac{\sin\bigl[(j+\tfrac12)\phi\bigr]}{\sin(\phi/2)} . \tag{4.6}
$$

**Symbols**

- $\phi$: angle of rotation (rad). At $\phi=0$ the character is $2j+1$.

When a perturbation lowers the symmetry from $G$ to a subgroup $H$, each irrep of $G$ remains a representation of $H$ but is in general reducible, and (4.4) applied with the character table of $H$ gives the splitting pattern with no dynamics at all. The standard example is an atomic $d$ level ($\ell=2$) placed in a crystal site of octahedral symmetry. The rotation group $O$ of the cube has 24 elements in five classes: $E$, $8C_3$ ($\phi=2\pi/3$), $3C_2$ ($\phi=\pi$), $6C_4$ ($\phi=\pi/2$) and $6C_2'$ ($\phi=\pi$).

| $O$ | $E$ | $8C_3$ | $3C_2$ | $6C_4$ | $6C_2'$ |
|---|---|---|---|---|---|
| $A_1$ | 1 | 1 | 1 | 1 | 1 |
| $A_2$ | 1 | 1 | 1 | $-1$ | $-1$ |
| $E$ | 2 | $-1$ | 2 | 0 | 0 |
| $T_1$ | 3 | 0 | $-1$ | 1 | $-1$ |
| $T_2$ | 3 | 0 | $-1$ | $-1$ | 1 |
| $\chi^{\ell=2}$ | 5 | $-1$ | 1 | $-1$ | 1 |

The last row is (4.6) with $j=2$. The reduction formula gives $a_E=\tfrac1{24}(2\cdot5+8\cdot(-1)(-1)+3\cdot2\cdot1)=1$, $a_{T_2}=\tfrac1{24}(15+0-3+6+6)=1$ and zero for the others:

$$
\Gamma^{\ell=2}\;\longrightarrow\;E\oplus T_2 .
$$

A fivefold $d$ level splits into a doublet and a triplet in any environment of cubic symmetry, whatever the source of the field. Which lies lower, and by how much, is dynamics (Worked example 3). In the same way $\ell=1\to T_1$ (no splitting), $\ell=3\to A_2\oplus T_1\oplus T_2$, $\ell=4\to A_1\oplus E\oplus T_1\oplus T_2$. Seismologists do the same calculation in the opposite regime: a multiplet of degree $\ell$ is an irrep of SO(3), and rotation or ellipticity lower the symmetry to axial, SO(2), under which it splits into $2\ell+1$ (rotation) or $\ell+1$ (ellipticity alone, which keeps $m\leftrightarrow-m$) levels.

### 4.4 Molecular vibrations

A molecule of $N$ atoms has $3N$ Cartesian displacement coordinates. A symmetry operation $g$ of the equilibrium configuration permutes equivalent atoms and rotates each displacement vector, so the displacements carry a $3N$-dimensional representation $\Gamma_{3N}$. Only atoms that are not moved contribute to the trace, and each contributes the trace of the $3\times3$ matrix of $g$:

$$
\chi_{3N}(g)=N_g\,\chi_V(g),\qquad\chi_V(g)=\pm1+2\cos\phi . \tag{4.7}
$$

**Symbols**

| Symbol | Meaning |
|---|---|
| $N_g$ | number of atoms left in place by $g$ |
| $\chi_V(g)$ | character of the vector (polar) representation: $+1+2\cos\phi$ for a proper rotation by $\phi$; $-1+2\cos\phi$ for an improper one (rotation by $\phi$ times reflection in the plane normal to the axis), so $+1$ for a mirror and $-3$ for inversion |

The potential energy is invariant under the group, so the normal modes of the mass-weighted Hessian are symmetry-adapted and each frequency belongs to an irrep. Three of the $3N$ modes are translations, transforming as the vector $\Gamma_V$; three (two for a linear molecule) are rotations, transforming as an axial vector, with character $\chi_R(g)=\det(g)\,\chi_V(g)$. The vibrations are what remains:

$$
\Gamma_{\rm vib}=\Gamma_{3N}-\Gamma_V-\Gamma_R . \tag{4.8}
$$

**Symbols**

- $\Gamma_{\rm vib}$: the representation carried by the $3N-6$ vibrational coordinates ($3N-5$ for a linear molecule). The minus signs mean removal of the irreps of $\Gamma_V$ and $\Gamma_R$ from the reduction of $\Gamma_{3N}$.

Reducing with (4.4) gives the number of distinct vibrational frequencies and their degeneracies without a single force constant. The same method classifies the normal modes of any symmetric elastic structure and the phonons of a crystal at $\mathbf k=0$ (Section 8.2). Worked example 1 does H$_2$O, CO$_2$ and NH$_3$.

### 4.5 Products of representations

If $\lvert i\rangle$ transforms as $\Gamma^\mu$ and $\lvert k\rangle$ as $\Gamma^\nu$, the products $\lvert i\rangle\lvert k\rangle$ transform as the **product representation** $\Gamma^\mu\otimes\Gamma^\nu$, with character $\chi^\mu(g)\chi^\nu(g)$. It is generally reducible; its decomposition is the Clebsch–Gordan series, for SO(3) the triangle rule $j_1\otimes j_2=\lvert j_1-j_2\rvert\oplus\dots\oplus(j_1+j_2)$. Two facts are needed below. First, by (4.2), $\Gamma^{\mu*}\otimes\Gamma^\nu$ contains the trivial representation $A_1$ exactly once if $\mu=\nu$ and not at all otherwise. Second, the symmetric square of a representation (the symmetric tensors $t_{ij}=t_{ji}$ built on it) has character

$$
\chi_{\rm Sym^2}(g)=\tfrac12\bigl[\chi(g)^2+\chi(g^2)\bigr] . \tag{4.9}
$$

**Symbols**

- $\chi(g^2)$: the character of the group element $g^2=g\cdot g$ in the original representation.

It follows from the eigenvalues: if $D(g)$ has eigenvalues $\lambda_a$, the symmetric tensors have eigenvalues $\lambda_a\lambda_b$ with $a\le b$, whose sum is $\tfrac12[(\sum\lambda_a)^2+\sum\lambda_a^2]$.

## 5. The Wigner–Eckart theorem and selection rules

### 5.1 The selection rule

States are sorted by irreps; so are operators. A set of operators $\hat T^\Gamma_q$, $q=1,\dots,d_\Gamma$, is an **irreducible tensor operator** transforming as the irrep $\Gamma$ if

$$
\hat U(g)\,\hat T^\Gamma_q\,\hat U^\dagger(g)=\sum_{q'}\hat T^\Gamma_{q'}\,D^\Gamma_{q'q}(g) . \tag{5.1}
$$

**Symbols**

- $\hat T^\Gamma_q$: the $d_\Gamma$ components of the tensor operator (units of the physical quantity); $D^\Gamma_{q'q}(g)$: matrices of the irrep $\Gamma$ (dimensionless).

This is how the basis states of $\Gamma$ transform. For SO(3) this is the definition of a spherical tensor of rank $k$ ([Module 05](../05-angular-momentum-and-spin/README.md), eq. (8.1)); for a point group, the components of $\hat{\mathbf x}$ transform as the vector representation, and so on. The state $\hat T^\Gamma_q\lvert b,\Gamma'',i\rangle$ then transforms as the product $\Gamma\otimes\Gamma''$, and by Schur's lemma (ii) it can have a component along $\lvert a,\Gamma',i'\rangle$ only if $\Gamma'$ occurs in that product. By (4.4) the number of times it occurs is

$$
n(\Gamma';\Gamma,\Gamma'')=\frac{1}{\lvert G\rvert}\sum_g\chi^{\Gamma'}(g)^{*}\,\chi^{\Gamma}(g)\,\chi^{\Gamma''}(g),\qquad
\langle a,\Gamma',i'\vert\,\hat T^\Gamma_q\,\vert b,\Gamma'',i\rangle=0\ \text{ if }\ n=0 . \tag{5.2}
$$

**Symbols**

| Symbol | Meaning |
|---|---|
| $\Gamma''$, $\Gamma'$, $\Gamma$ | irreps of the initial level, the final level and the operator |
| $i$, $i'$, $q$ | labels of the partner states (and operator components) within each irrep |
| $a$, $b$ | all other quantum numbers of the levels (energy, radial order) |
| $n$ | multiplicity of $\Gamma'$ in $\Gamma\otimes\Gamma''$; equivalently of the trivial irrep in $\Gamma'^{*}\otimes\Gamma\otimes\Gamma''$ |

This is the general **selection rule**: a matrix element vanishes unless the product of the three representations contains the trivial one. The parity rule (3.2) is the special case of the two-element group $\{e,\Pi\}$.

### 5.2 The theorem

Selection rules say which matrix elements vanish. The Wigner–Eckart theorem says how the non-vanishing ones are related. For the rotation group it reads ([Module 05](../05-angular-momentum-and-spin/README.md), eq. (8.4))

$$
\langle\alpha',j',m'\vert\,\hat T^{(k)}_q\,\vert\alpha,j,m\rangle=(-1)^{j'-m'}\begin{pmatrix}j'&k&j\\-m'&q&m\end{pmatrix}\langle\alpha',j'\Vert\hat T^{(k)}\Vert\alpha,j\rangle , \tag{5.3}
$$

and for a general finite or compact group

$$
\langle a,\Gamma',i'\vert\,\hat T^\Gamma_q\,\vert b,\Gamma'',i\rangle=\sum_{\tau=1}^{n}C^{(\tau)}_{q\,i'\,i}\;\langle a,\Gamma'\Vert\hat T^\Gamma\Vert b,\Gamma''\rangle_\tau . \tag{5.4}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $j,m$; $j',m'$; $\alpha,\alpha'$ | angular-momentum labels of the initial and final states, and their other quantum numbers | — |
| $\hat T^{(k)}_q$ | spherical tensor operator of rank $k$, component $q$ | units of $\hat T$ |
| $\begin{pmatrix}j'&k&j\\-m'&q&m\end{pmatrix}$ | Wigner 3j symbol | dimensionless |
| $\langle\alpha',j'\Vert\hat T^{(k)}\Vert\alpha,j\rangle$ | reduced matrix element for SO(3): one number for each pair of levels | units of $\hat T$ |
| $C^{(\tau)}_{q\,i'\,i}$ | Clebsch–Gordan coefficients of the group: a basis, labelled by $\tau$, of the tensors invariant under $\Gamma\otimes\Gamma'^{*}\otimes\Gamma''$. They depend on the group and the irreps only | dimensionless |
| $\langle a,\Gamma'\Vert\hat T^\Gamma\Vert b,\Gamma''\rangle_\tau$ | reduced matrix elements: $n$ numbers for each pair of levels, independent of $i$, $i'$, $q$ | units of $\hat T$ |
| $n$ | the multiplicity (5.2) | — |

The $d_\Gamma d_{\Gamma'}d_{\Gamma''}$ matrix elements between two levels are determined by $n$ numbers. For SO(3) and SU(2), $n\le1$ always (each $j'$ occurs at most once in $k\otimes j$), which is why (5.3) has a single reduced matrix element; for SU(3), and for some finite groups such as the icosahedral group, $n$ can exceed one.

*Proof.* Write $M_{q\,i'\,i}$ for the left side of (5.4). Insert $\hat U^\dagger(g)\hat U(g)=\mathbb 1$ on both sides of the operator and use (5.1) together with $\hat U(g)\lvert b,\Gamma'',i\rangle=\sum_j\lvert b,\Gamma'',j\rangle D^{\Gamma''}_{ji}(g)$:

$$
M_{q\,i'\,i}=\sum_{q',j',j}D^{\Gamma}_{q'q}(g)\,D^{\Gamma'}_{j'i'}(g)^{*}\,D^{\Gamma''}_{ji}(g)\;M_{q'\,j'\,j}\qquad\text{for every }g\in G . \tag{5.5}
$$

The array $M$ is an *invariant tensor*: it is unchanged by the representation $\Gamma\otimes\Gamma'^{*}\otimes\Gamma''$. Averaging (5.5) over the group, $M=\hat PM$, where $\hat P$ is the projector (4.5) onto the trivial irrep within that product. The rank of $\hat P$ is its trace, $\frac1{\lvert G\rvert}\sum_g\chi^{\Gamma}\chi^{\Gamma'*}\chi^{\Gamma''}=n$. So $M$ lies in an $n$-dimensional space that is fixed by the group alone. Choosing a basis $C^{(\tau)}$ of that space once and for all, the expansion coefficients of $M$ are the reduced matrix elements. $\blacksquare$

For compact Lie groups the average is an integral over the group and nothing else changes. For SO(3) the invariant tensor of $k\otimes j'^{*}\otimes j$ is unique and is the 3j symbol; the factor $(-1)^{j'-m'}$ and the sign of $m'$ arise because the bra $\langle j',m'\vert$ transforms like the ket $(-1)^{j'-m'}\lvert j',-m'\rangle$. That map is the time-reversal operation (3.4): for SU(2) every representation is equivalent to its complex conjugate, and $\hat\Theta$ is the equivalence. Script 04 checks (5.3) for hydrogen and carries out the proof numerically for the octahedral group.

The theorem separates geometry from dynamics: ratios of matrix elements within a pair of multiplets (relative intensities of Zeeman components, the $3m^2-\ell(\ell+1)$ pattern of quadrupole and ellipticity splitting) are fixed by symmetry and need no wavefunctions.

### 5.3 Selection rules in practice

*Atoms.* The electric dipole operator is a vector ($k=1$), odd under parity, and independent of spin. With (5.3) and (3.2): $\Delta J=0,\pm1$ but not $J=0\to0$; $\Delta M=q=0,\pm1$; the parity changes; and, as long as spin–orbit coupling is weak, $\Delta S=0$ and $\Delta L=0,\pm1$. Magnetic dipole (axial vector, even) and electric quadrupole ($k=2$, even) transitions connect states of the same parity and are slower by five to eight orders of magnitude at optical frequencies. The green auroral line of atomic oxygen at 557.7 nm is electric quadrupole, from a level that lives about 0.7 s, and is seen only where collisions are rare.

*Vibrations.* The vibrational ground state is totally symmetric, and the first excited state of a mode transforms as the mode's normal coordinate $Q$, that is as $\Gamma_{\rm mode}$. Absorption of infrared light is driven by the dipole moment, a vector; Raman scattering by the polarisability $\alpha_{ij}$, a symmetric second-rank tensor that gives the dipole induced by the light field. With $\Gamma''=A_1$ in (5.2):

- a fundamental is **infrared active** if and only if $\Gamma_{\rm mode}$ occurs in the vector representation $\Gamma_V$;
- it is **Raman active** if and only if $\Gamma_{\rm mode}$ occurs in the symmetric square of $\Gamma_V$, eq. (4.9).

In a molecule or crystal site with a centre of inversion, the vector is odd ($u$) and the symmetric square is even ($g$), so no mode can be both: the **rule of mutual exclusion**. Equivalently, the mode must change the dipole moment (infrared) or the polarisability (Raman) to first order in $Q$.

*Solids.* Crystal-field ($d$–$d$) transitions of a transition-metal ion on a centrosymmetric site are parity-forbidden, since all $d$ states are even. They appear only weakly, through odd vibrations or a slightly non-centrosymmetric site, which is why ruby, olivine and garnet are coloured but transparent.

## 6. Lie groups and Lie algebras

### 6.1 The general structure

A **Lie group** is a group whose elements depend smoothly on a finite number of real parameters $\theta_a$, $a=1,\dots,r$. Near the identity a unitary representation has the form $\hat U=\exp(-i\sum_a\theta_a\hat T_a)$ with Hermitian generators $\hat T_a$, and the group commutator $\hat U_1\hat U_2\hat U_1^{-1}\hat U_2^{-1}$, which must again be a group element, forces the generators to close under commutation:

$$
[\hat T_a,\hat T_b]=i\sum_cf_{abc}\,\hat T_c . \tag{6.1}
$$

**Symbols**

| Symbol | Meaning |
|---|---|
| $\hat T_a$ | generators (dimensionless here; multiply by $\hbar$ for angular momentum) |
| $f_{abc}$ | structure constants: real numbers fixed by the group, the same in every representation. For SU(2), $f_{abc}=\epsilon_{abc}$ |
| $r$ | dimension of the group: 3 for SO(3) and SU(2), 8 for SU(3), 6 for SO(4) |

The generators with (6.1) form the **Lie algebra**. Representations of the algebra exponentiate to representations of the simply connected covering group, which is why the algebra of angular momentum gave SU(2) and not only SO(3). The **rank** is the largest number of mutually commuting generators; their simultaneous eigenvalues, the *weights*, label the states within an irrep (for SU(2), rank 1 and the single label $m$), and the remaining generators act as ladder operators between weights. A **Casimir operator** is a polynomial in the generators that commutes with all of them; by Schur's lemma it is a number in each irrep, and the Casimir values label the irreps (for SU(2), $\hat{\mathbf J}^2\to j(j+1)$).

### 6.2 SU(3)

SU(3) is the group of $3\times3$ unitary matrices of unit determinant. It has $3^2-1=8$ generators, $\hat T_a=\lambda_a/2$, where the Gell-Mann matrices $\lambda_a$ are the traceless Hermitian $3\times3$ matrices: Pauli matrices embedded in the (1,2), (1,3) and (2,3) blocks, of which two combinations are diagonal,

$$
\lambda_3=\begin{pmatrix}1&0&0\\0&-1&0\\0&0&0\end{pmatrix},\qquad
\lambda_8=\frac{1}{\sqrt3}\begin{pmatrix}1&0&0\\0&1&0\\0&0&-2\end{pmatrix},\qquad
\operatorname{Tr}(\lambda_a\lambda_b)=2\delta_{ab} .
$$

**Symbols**

- $\lambda_a$, $a=1,\dots,8$: Gell-Mann matrices (dimensionless).

The rank is 2, so states are labelled by two weights (the eigenvalues of $\hat T_3$ and $\hat T_8$) and plotted in a plane; there are two Casimir operators, and irreps are labelled by two non-negative integers $(p,q)$ with dimension

$$
d(p,q)=\tfrac12(p+1)(q+1)(p+q+2) . \tag{6.2}
$$

**Symbols**

- $(p,q)$: highest-weight labels of an SU(3) irrep; $(1,0)=\mathbf 3$ is the defining representation, $(0,1)=\bar{\mathbf 3}$ its complex conjugate, $(1,1)=\mathbf 8$ the adjoint, $(3,0)=\mathbf{10}$, $(N,0)$ the symmetric tensors of rank $N$.

Unlike SU(2), a representation need not be equivalent to its conjugate ($\mathbf 3\ne\bar{\mathbf 3}$), and the product of two irreps can contain an irrep more than once. The series needed below are $\mathbf 3\otimes\bar{\mathbf 3}=\mathbf 1\oplus\mathbf 8$, $\mathbf 3\otimes\mathbf 3\otimes\mathbf 3=\mathbf 1\oplus\mathbf 8\oplus\mathbf 8\oplus\mathbf{10}$ and $\mathbf 8\otimes\mathbf 8=\mathbf 1\oplus\mathbf 8\oplus\mathbf 8\oplus\mathbf{10}\oplus\overline{\mathbf{10}}\oplus\mathbf{27}$; the last, in which the $\mathbf 8$ occurs twice in a product of two irreps, is the case with no SU(2) counterpart (dimensions: $3\cdot3=1+8$, $27=1+8+8+10$, $64=1+8+8+10+10+27$). SU(3) appears in three unrelated places.

*The isotropic oscillator.* $\hat H=\hbar\omega(\sum_i\hat a_i^\dagger\hat a_i+\tfrac32)$ is invariant under $\hat a_i\to\sum_jU_{ij}\hat a_j$ for any unitary $3\times3$ matrix $U$, a larger group than the rotations (the real $U$). The traceless combinations of the conserved operators $\hat a_i^\dagger\hat a_j$ generate SU(3). The level with $N$ quanta carries the irrep $(N,0)$, of dimension $\tfrac12(N+1)(N+2)$ by (6.2). This is the degeneracy of [Module 06](../06-central-potentials-hydrogen/README.md), Section 3, where the coincidence of $\ell=N,N-2,\dots$ looked accidental.

*Flavour.* The three lightest quarks $u,d,s$ form a $\mathbf 3$. The strong interaction distinguishes them only through their masses, and since $m_s-m_{u,d}\approx90$ MeV is small compared with hadron masses, hadrons fall into approximate SU(3) multiplets: mesons in $\mathbf 1\oplus\mathbf 8$, baryons in the $\mathbf 8$ and $\mathbf{10}$. Treating the mass difference as a perturbation transforming as the $\lambda_8$ component of an octet, the Wigner–Eckart theorem (5.4), with $n=2$ reduced matrix elements for $\mathbf 8\to\mathbf 8$, gives the Gell-Mann–Okubo relation $2(m_N+m_\Xi)=3m_\Lambda+m_\Sigma$, satisfied to 0.6 % (Problem 9), and equal spacing in the decuplet, from which the $\Omega^-$ was predicted in 1962 and found in 1964.

*Colour.* Each quark flavour comes in three colours, another $\mathbf 3$; this SU(3) is exact and is the gauge group of quantum chromodynamics ([Module 23](../23-gauge-theories/README.md)). Observed hadrons are colour singlets, the $\mathbf 1$ in the products above.

### 6.3 Dynamical symmetry: the SO(4) of hydrogen

The symmetries met so far are geometric: they move points of space. A **dynamical symmetry** is generated by conserved operators that mix coordinates and momenta and depend on the form of the Hamiltonian. In [Module 06](../06-central-potentials-hydrogen/README.md), Section 5, the Runge–Lenz vector $\hat{\mathbf A}$ was shown to commute with $\hat H=\hat{\mathbf p}^2/2m-\gamma/r$, and on a bound level its rescaled form $\hat{\mathbf K}$ combines with $\hat{\mathbf L}$ into the six generators of SO(4). (This $\hat{\mathbf K}$ follows the notation of Module 06; in this subsection it is not the boost generator of Section 2.3.) In the language of this module:

- The Lie algebra is $\mathfrak{so}(4)=\mathfrak{su}(2)\oplus\mathfrak{su}(2)$, generated by $\hat{\mathbf M}=\tfrac12(\hat{\mathbf L}+\hat{\mathbf K})$ and $\hat{\mathbf N}=\tfrac12(\hat{\mathbf L}-\hat{\mathbf K})$. Its irreps are labelled by two spins $(\mu,\nu)$ and have dimension $(2\mu+1)(2\nu+1)$; the two Casimir operators are $\hat{\mathbf M}^2$ and $\hat{\mathbf N}^2$.
- The constraint $\hat{\mathbf L}\cdot\hat{\mathbf K}=0$ selects $\mu=\nu$. The level $n=2\mu+1$ is the irrep $(\mu,\mu)$, of dimension $n^2$: the "accidental" degeneracy of $\ell=0,\dots,n-1$ is the dimension of an irrep of the larger group, as Section 4.1 anticipated.
- Restricting to the geometric subgroup SO(3), generated by $\hat{\mathbf L}=\hat{\mathbf M}+\hat{\mathbf N}$, is addition of two spins $\mu$: $(\mu,\mu)\to\ell=0\oplus1\oplus\dots\oplus(n-1)$. A perturbation that is rotationally symmetric but not $1/r$ splits the level in this way: in sodium the core separates $3s$ from $3p$ by 2.1 eV, the yellow D lines.
- Within a level, $\hat{\mathbf K}$ is a vector operator that is *not* proportional to $\hat{\mathbf L}$ (the level is reducible under SO(3), so the projection theorem does not apply). It is odd under parity and connects $\ell$ to $\ell\pm1$, which is why the excited levels of hydrogen-like atoms have a linear Stark effect. In other atoms the levels of opposite parity are separated (2.1 eV in the sodium example), a state of definite parity has no dipole moment by (3.2), and the Stark shift is quadratic until the field is strong enough to mix them. (Hydrogen itself is quadratic at fields too weak to overcome the Lamb shift and fine structure, and high Rydberg states of any atom are nearly hydrogenic.)

## 7. Gauge symmetry

Multiplying every state by a common phase $e^{i\alpha}$ does nothing. For a system of particles with charges $q_a$, the transformation $\hat U(\alpha)=e^{i\alpha\hat Q/e}$, with $\hat Q$ the total charge operator, is a symmetry of every known Hamiltonian; its conserved generator is the charge, and charge is superselected (Section 1.4). This is the *global* U(1) symmetry.

The electromagnetic coupling permits more. For any function $\chi(\mathbf x,t)$ ([Module 06](../06-central-potentials-hydrogen/README.md), eq. (9.3)),

$$
\psi'=e^{iq\chi/\hbar}\psi,\qquad\mathbf A'=\mathbf A+\nabla\chi,\qquad\varphi'=\varphi-\partial_t\chi \tag{7.1}
$$

leaves the Schrödinger equation with $\hat H=(\hat{\mathbf p}-q\mathbf A)^2/2m+q\varphi$ form-invariant.

**Symbols**

- $\chi(\mathbf x,t)$: gauge function (Wb = T m$^2$), not to be confused with the characters $\chi(g)$ of Section 4; $q$: charge of the particle (C); $\mathbf A$, $\varphi$: vector and scalar potentials (T m, V).

It is called a local symmetry, but it differs in kind from everything else in this module. A rotation maps a physical state to a *different* state with the same properties. A gauge transformation maps a description of a state to another description of the *same* state: (7.1) changes no measurable quantity. Gauge "symmetry" is a redundancy of the variables. Accordingly it produces no degeneracies and no selection rules of its own (the conservation of charge comes from the global part), and observables are restricted to gauge-invariant operators: $\lvert\psi\rvert^2$, the kinetic momentum $\hat{\mathbf p}-q\mathbf A$, the fields, and the phase accumulated around a closed loop,

$$
\exp\Bigl(\frac{iq}{\hbar}\oint\mathbf A\cdot d\boldsymbol\ell\Bigr)=e^{iq\Phi/\hbar}=e^{\pm2\pi i\,\Phi/\Phi_0},\qquad\Phi_0=\frac{h}{\lvert q\rvert} . \tag{7.2}
$$

**Symbols**

- $\Phi$: magnetic flux through the loop (Wb), by Stokes' theorem equal to $\oint\mathbf A\cdot d\boldsymbol\ell$. The sign in the exponent is that of $q$. $\Phi_0$: flux quantum for charge $q$; $h/e=4.136\times10^{-15}$ Wb for an electron, $h/2e=2.068\times10^{-15}$ Wb for a Cooper pair.

The loop phase is gauge invariant because $\oint\nabla\chi\cdot d\boldsymbol\ell=0$ for single-valued $\chi$. It is observable even where $\mathbf B=0$ on the path (the Aharonov–Bohm effect; [Module 06](../06-central-potentials-hydrogen/README.md), Section 9.4, and [Module 12](../12-path-integrals/README.md)), and it depends on the flux only modulo $\Phi_0$. On a ring the spectrum is therefore exactly periodic in the enclosed flux with period $h/\lvert q\rvert$, which script 04 verifies. Single-valuedness of a condensate of charge $2e$ quantises the flux through a superconducting ring in units of $h/2e$, the operating principle of the SQUID magnetometers of rock magnetism ([Module 25](../25-many-body/README.md)).

The redundancy is worth having because demanding that it be harmless fixes the form of the interaction ([Module 21](../21-qed/README.md), [Module 23](../23-gauge-theories/README.md)).

*Magnetic translations.* A uniform field is translation invariant, but $\mathbf A$ is not: $\mathbf A(\mathbf x+\mathbf a)$ differs from $\mathbf A(\mathbf x)$ by a gauge transformation. The operators that commute with $\hat H$ are translations combined with that gauge transformation, generated in the symmetric gauge by $\hat{\mathbf p}+q\mathbf A$ instead of $\hat{\mathbf p}$. They do not commute with one another:

$$
\hat T_B(\mathbf a)\,\hat T_B(\mathbf b)=\exp\Bigl[\frac{iq}{\hbar}\,\mathbf B\cdot(\mathbf a\times\mathbf b)\Bigr]\hat T_B(\mathbf b)\,\hat T_B(\mathbf a) . \tag{7.3}
$$

**Symbols**

- $\hat T_B(\mathbf a)=\exp[-i\mathbf a\cdot(\hat{\mathbf p}+q\mathbf A)/\hbar]$: magnetic translation by $\mathbf a$ in a uniform field $\mathbf B$ (T), symmetric gauge.

The phase is $2\pi$ times the flux through the parallelogram spanned by $\mathbf a$ and $\mathbf b$, in units of $\Phi_0$. The translation group is represented projectively, with the flux as central charge, exactly as boosts and translations were in (2.8) with the mass. A non-commuting symmetry group forces degeneracy (Section 1.3): this is the origin of the Landau-level degeneracy of one state per flux quantum.

## 8. Crystal symmetry

### 8.1 Bloch's theorem as representation theory

A crystal is invariant under the lattice translations $\mathbf R=n_1\mathbf a_1+n_2\mathbf a_2+n_3\mathbf a_3$. With periodic boundary conditions over $N$ primitive cells they form a finite abelian group of order $N$. In an abelian group every element is a class by itself, so by (4.3) there are $N$ irreps, all one-dimensional. A one-dimensional unitary representation of translations satisfying $D(\mathbf R_1)D(\mathbf R_2)=D(\mathbf R_1+\mathbf R_2)$ is $D^{\mathbf k}(\mathbf R)=e^{-i\mathbf k\cdot\mathbf R}$. Eigenstates of a Hamiltonian that commutes with the $\hat T(\mathbf R)$ can be chosen to belong to these irreps, and since $(\hat T(\mathbf R)\psi)(\mathbf x)=\psi(\mathbf x-\mathbf R)$,

$$
\psi_{n\mathbf k}(\mathbf x+\mathbf R)=e^{i\mathbf k\cdot\mathbf R}\,\psi_{n\mathbf k}(\mathbf x)
\quad\Longleftrightarrow\quad
\psi_{n\mathbf k}(\mathbf x)=e^{i\mathbf k\cdot\mathbf x}u_{n\mathbf k}(\mathbf x),\quad u_{n\mathbf k}(\mathbf x+\mathbf R)=u_{n\mathbf k}(\mathbf x) . \tag{8.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\mathbf a_1,\mathbf a_2,\mathbf a_3$ | primitive lattice vectors; $n_i$ integers | m |
| $\mathbf k$ | crystal wavevector: the label of the irrep of the translation group | rad/m |
| $n$ | band index: counts the occurrences of irrep $\mathbf k$ in the Hilbert space | — |
| $u_{n\mathbf k}$ | lattice-periodic part of the Bloch function | $\text{m}^{-3/2}$ |

That is **Bloch's theorem**. Two wavevectors that differ by a reciprocal-lattice vector $\mathbf G$ (defined by $e^{i\mathbf G\cdot\mathbf R}=1$ for all $\mathbf R$) give the same irrep, so the distinct labels fill one primitive cell of reciprocal space, the Brillouin zone, which contains exactly $N$ allowed $\mathbf k$: one per irrep, as (4.3) requires. The quantity $\hbar\mathbf k$ is not a momentum. Momentum generates *all* translations and is not conserved in a crystal; $\mathbf k$ labels the representation of the discrete subgroup that survives. This is the Floquet theory of [Module 03](../03-one-dimensional-systems/README.md) with the reason made explicit.

The selection rule (5.2) for this group is a one-line calculation. A perturbation that transforms as the irrep $\mathbf q$ (a phonon, a photon, a static modulation $\cos\mathbf q\cdot\mathbf x$) connects $\mathbf k$ to $\mathbf k'$ only if $D^{\mathbf k'*}D^{\mathbf q}D^{\mathbf k}$ is the trivial representation:

$$
\mathbf k'=\mathbf k+\mathbf q+\mathbf G . \tag{8.2}
$$

**Symbols**

- $\mathbf q$: wavevector of the perturbation (rad/m); $\mathbf G$: any reciprocal-lattice vector (rad/m).

Crystal momentum is conserved modulo reciprocal-lattice vectors. With $\mathbf q=0$ and the lattice itself as the scatterer, (8.2) is the Laue condition for X-ray and neutron diffraction. Processes with $\mathbf G\ne0$ are umklapp processes, which limit the thermal conductivity of insulators. Because the wavevector of visible or infrared light is $10^{-3}$ of the zone width, optical spectroscopy probes phonons with $\mathbf q\approx0$ only.

Time reversal adds a statement that holds for every crystal structure. $\hat\Theta$ maps a Bloch state of wavevector $\mathbf k$ to one of $-\mathbf k$ (complex conjugation of (8.1)), so $E_n(\mathbf k)=E_n(-\mathbf k)$ even when the crystal has no inversion centre; with spin, $E_{n\uparrow}(\mathbf k)=E_{n\downarrow}(-\mathbf k)$. If the crystal also has inversion symmetry, the product $\hat\Pi\hat\Theta$ is antiunitary, squares to $-1$ for an electron and leaves $\mathbf k$ fixed, and Kramers' argument makes every band doubly degenerate at every $\mathbf k$.

### 8.2 Point groups and zone-centre modes

Besides translations, a crystal is invariant under rotations, reflections and inversion about suitable points, and combinations of these with fractional translations. The operations with the translations removed form the **point group**. Only certain rotations are compatible with a lattice: in a basis of lattice vectors a rotation is an integer matrix, so its trace $1+2\cos\phi$ is an integer, which allows $\phi=2\pi/n$ with $n=1,2,3,4,6$ only. There are 32 crystallographic point groups, 14 Bravais lattices and 230 space groups.

The point-group operations that leave a given $\mathbf k$ fixed modulo $\mathbf G$ form the *little group* of $\mathbf k$, whose irreps give the band degeneracies there. At $\mathbf k=0$ it is the full point group, and the vibrations of the crystal are classified exactly as in Section 4.4, with the atoms of one primitive cell in place of the molecule: $3N_{\rm cell}$ modes, of which three are acoustic (transforming as the vector $\Gamma_V$) and the rest optical.

Two structures with two atoms per primitive cell and the same point group $O_h$, diamond and rock salt, show how much this decides. In diamond the two carbon atoms are exchanged by inversion; operations that exchange them contribute nothing to the character (4.7), and the reduction gives $\Gamma_{3N}=T_{1u}\oplus T_{2g}$. The acoustic modes are $T_{1u}$, so the single optical phonon is $T_{2g}$: Raman active and infrared inactive. The first-order Raman spectrum of diamond is one line, at 1332 cm$^{-1}$. In periclase (MgO) and halite (NaCl) each atom sits on an inversion centre, $\Gamma_{3N}=2T_{1u}$, and the optical phonon is $T_{1u}$: infrared active and Raman inactive. These minerals have no first-order Raman spectrum at all.

### 8.3 Neumann's principle and the elastic tensor

**Neumann's principle** states that every tensor describing a physical property of a crystal is invariant under the crystal's point group. In the language of Section 4, the property tensor lies in the trivial-representation part of the tensor space, and the number of independent components is the multiplicity of $A_1$, eq. (4.4) with $\chi^{A_1}=1$: the group average of the character.

The elastic tensor $c_{ijkl}$ has the symmetries $c_{ijkl}=c_{jikl}=c_{ijlk}=c_{klij}$: it is a symmetric bilinear form on symmetric strains, an element of the symmetric square of the symmetric square of the vector representation. Applying (4.9) twice,

$$
n_{\rm el}=\frac{1}{\lvert G\rvert}\sum_{g\in G}\chi_{\rm el}(g),\qquad
\chi_{\rm el}(g)=\tfrac12\bigl[\chi_S(g)^2+\chi_S(g^2)\bigr],\qquad
\chi_S(g)=\tfrac12\bigl[\chi_V(g)^2+\chi_V(g^2)\bigr] . \tag{8.3}
$$

**Symbols**

| Symbol | Meaning |
|---|---|
| $n_{\rm el}$ | number of independent elastic constants |
| $\chi_V(g)$ | character of the vector representation, the trace of the $3\times3$ matrix of $g$ |
| $\chi_S(g)$ | character on symmetric second-rank tensors (strain, stress); 6 at the identity |
| $\chi_{\rm el}(g)$ | character on elastic tensors; 21 at the identity |

For the cubic group $O$, class by class: $E$ gives $\chi_V=3$, $\chi_S=6$, $\chi_{\rm el}=21$; $C_3$ gives $0,0,0$; $C_2$ and $C_2'$ give $-1,2,5$; $C_4$ gives $1,0,1$. Then $n_{\rm el}=\tfrac1{24}(21+8\cdot0+3\cdot5+6\cdot1+6\cdot5)=3$: the constants $c_{11},c_{12},c_{44}$. Since the elastic tensor has even rank, inversion acts trivially on it, so an improper operation acts exactly as the proper rotation obtained by multiplying it by the inversion (a mirror acts as the two-fold rotation about its normal). Only the resulting group of proper rotations matters, and the 32 point groups collapse to 11 Laue classes. Script 03 evaluates (8.3) for all of them and checks each against the rank of an explicit projector:

| Symmetry | Proper rotations of the Laue class | $n_{\rm el}$ | Example |
|---|---|---|---|
| triclinic | $C_1$ | 21 | plagioclase feldspar |
| monoclinic | $C_2$ | 13 | clinopyroxene, hornblende |
| orthorhombic | $D_2$ | 9 | olivine, bridgmanite |
| tetragonal | $C_4$ / $D_4$ | 7 / 6 | stishovite (6) |
| trigonal | $C_3$ / $D_3$ | 7 / 6 | dolomite (7); quartz, calcite (6) |
| hexagonal | $C_6$, $D_6$ | 5 | ice Ih, hcp iron |
| transversely isotropic | SO(2) | 5 | PREM above 220 km; shales |
| cubic | $T$, $O$ | 3 | periclase, garnet, diamond |
| isotropic | SO(3) | 2 | $\lambda$, $\mu$ |

The link to the quantum problems of this module is closer than a shared formula. Under the full rotation group the 21-dimensional space of elastic tensors decomposes into irreps as $2\,(\ell=0)\oplus2\,(\ell=2)\oplus(\ell=4)$, since $2\cdot1+2\cdot5+9=21$ (Backus 1970). Hence $n_{\rm el}=2+2n_2+n_4$, where $n_\ell$ is the number of invariant combinations of degree-$\ell$ harmonics under the point group. The crystal-field potential acting within a $d$ shell contains, by the triangle rule for $2\otimes2$, exactly the same harmonics, $\ell=0,2,4$, and has $1+n_2+n_4$ independent parameters. For a cubic site $n_2=0$ and $n_4=1$: one splitting parameter $\Delta$ for the $d$ levels, three elastic constants, and isotropic second-rank tensors (permittivity, conductivity, thermal expansion). Cubic crystals are optically isotropic and elastically anisotropic for one and the same reason.

## 9. Spontaneous symmetry breaking and CPT: a first look

### 9.1 Spontaneous symmetry breaking

A non-degenerate ground state is invariant under the symmetries of its Hamiltonian (Section 1.3). Yet a crystal is not translation invariant although the Hamiltonian of its nuclei and electrons is, a ferromagnet picks a direction, and a sugar molecule is left- or right-handed although the electromagnetic Hamiltonian is parity invariant. A symmetry of the Hamiltonian that is not a symmetry of the state the system is found in is called **spontaneously broken**.

The double well shows the mechanism ([Module 03](../03-one-dimensional-systems/README.md), [Module 07](../07-approximation-methods/README.md)). The true eigenstates are the even and odd combinations of "left" and "right", separated by a tunnelling splitting $\Delta\sim\hbar\omega\,e^{-S/\hbar}$, with $S$ the action under the barrier. For ammonia $\Delta/h\approx24$ GHz (Section 3.1), and the stationary states are parity eigenstates. For a chiral molecule the tunnelling time exceeds the age of the universe, any perturbation larger than $\Delta$ localises the state, and the handed states are the ones observed. For a system of $N$ constituents $S$ grows in proportion to $N$, the symmetric and broken descriptions become degenerate as $N\to\infty$, and an arbitrarily weak external influence selects one broken state. Strictly, spontaneous symmetry breaking occurs only in that limit.

When the broken symmetry is continuous there is a further consequence. Displacing the order uniformly costs no energy, so varying the displacement slowly in space costs little: there are excitations whose frequency vanishes as $k\to0$ (**Goldstone modes**). A crystal breaks the three continuous translations down to a lattice, and the Goldstone modes are the three acoustic phonon branches. That a solid transmits shear waves and a liquid does not is this statement: the shear modulus is the stiffness of the broken-symmetry order and vanishes with it on melting. [Module 24](../24-standard-model/README.md) and [Module 25](../25-many-body/README.md) take this up.

### 9.2 C, P, T and the CPT theorem

Relativistic quantum theory adds a third discrete operation, **charge conjugation** C, which exchanges every particle with its antiparticle ([Module 18](../18-relativistic-qm/README.md)). Gravity, electromagnetism and the strong interaction respect C, P and T separately, as far as is known. (For the strong interaction this is an experimental statement, not a consequence of the theory: quantum chromodynamics allows a P- and T-violating term whose coefficient the neutron EDM bound limits to below about $10^{-10}$. Why it is so small is the unsolved *strong CP problem*, [Module 23](../23-gauge-theories/README.md).) The weak interaction violates P and C maximally (1957) and the product CP at the level of $10^{-3}$ in neutral kaons (1964); see Applications.

The **CPT theorem** (Lüders and Pauli 1954–55; Jost 1957) states that any quantum field theory that is local, Lorentz invariant and has a Hermitian Hamiltonian bounded below is invariant under the combined antiunitary operation CPT, whatever it does with the three factors separately. It follows that a particle and its antiparticle have equal masses and lifetimes and opposite charges and magnetic moments. Tests: $\lvert m_{K^0}-m_{\bar K^0}\rvert/m_K<6\times10^{-19}$ from the neutral-kaon system; proton and antiproton charge-to-mass ratios equal in magnitude to 16 parts in $10^{12}$ (BASE, 2022); the 1S–2S interval of antihydrogen equal to that of hydrogen to 2 parts in $10^{12}$ (ALPHA, 2018). Given CPT, a violation of CP is a violation of T, which is why electric-dipole-moment searches, which test T, constrain CP-violating physics.

## Worked examples

### Worked example 1: the vibrations of H$_2$O, CO$_2$ and NH$_3$

*Water.* The molecule is bent, with point group $C_{2v}$: the identity, a two-fold axis $C_2$ (take it as $z$), and two mirror planes, $\sigma_v(xz)$ perpendicular to the molecule and $\sigma_v'(yz)$ containing it.

| $C_{2v}$ | $E$ | $C_2$ | $\sigma_v(xz)$ | $\sigma_v'(yz)$ | transforms like |
|---|---|---|---|---|---|
| $A_1$ | 1 | 1 | 1 | 1 | $z$; $x^2,y^2,z^2$ |
| $A_2$ | 1 | 1 | $-1$ | $-1$ | $R_z$; $xy$ |
| $B_1$ | 1 | $-1$ | 1 | $-1$ | $x$, $R_y$; $xz$ |
| $B_2$ | 1 | $-1$ | $-1$ | 1 | $y$, $R_x$; $yz$ |
| $N_g$ | 3 | 1 | 1 | 3 | atoms left in place |
| $\chi_V$ | 3 | $-1$ | 1 | 1 | eq. (4.7) |
| $\chi_{3N}=N_g\chi_V$ | 9 | $-1$ | 1 | 3 | |

The reduction formula (4.4) gives $a_{A_1}=\tfrac14(9-1+1+3)=3$, $a_{A_2}=\tfrac14(9-1-1-3)=1$, $a_{B_1}=\tfrac14(9+1+1-3)=2$, $a_{B_2}=\tfrac14(9+1-1+3)=3$. From the last column of the table, translations span $\Gamma_V=A_1\oplus B_1\oplus B_2$ and rotations $\Gamma_R=A_2\oplus B_1\oplus B_2$. By (4.8),

$$
\Gamma_{\rm vib}=(3A_1\oplus A_2\oplus2B_1\oplus3B_2)-(A_1\oplus B_1\oplus B_2)-(A_2\oplus B_1\oplus B_2)=2A_1\oplus B_2 .
$$

Three non-degenerate vibrations: the symmetric stretch (3657 cm$^{-1}$) and the bend (1595 cm$^{-1}$), both $A_1$, and the antisymmetric stretch (3756 cm$^{-1}$), $B_2$. Both species occur in $\Gamma_V$, so all three modes are infrared active; the symmetric square of $\Gamma_V$ is $3A_1\oplus A_2\oplus B_1\oplus B_2$ (the quadratic functions in the table), so all are Raman active too. No force constant was used.

*Ammonia.* With Table 4.1: $N_g=(4,1,2)$ for $(E,2C_3,3\sigma_v)$, $\chi_V=(3,0,1)$, $\chi_{3N}=(12,0,2)$, hence $\Gamma_{3N}=3A_1\oplus A_2\oplus4E$; removing $\Gamma_V=A_1\oplus E$ and $\Gamma_R=A_2\oplus E$ leaves $\Gamma_{\rm vib}=2A_1\oplus2E$. Six vibrational coordinates give only four frequencies (950, 1627, 3337, 3444 cm$^{-1}$), two of them doubly degenerate, all infrared and Raman active.

*Carbon dioxide.* The molecule is linear and has a centre of inversion. Its four vibrations (3N − 5) are the symmetric stretch $\Sigma_g^+$ at 1388 cm$^{-1}$, the antisymmetric stretch $\Sigma_u^+$ at 2349 cm$^{-1}$ and the doubly degenerate bend $\Pi_u$ at 667 cm$^{-1}$. Mutual exclusion applies: the two odd modes are infrared active and Raman inactive, and the symmetric stretch, which leaves the dipole moment zero at every amplitude, is Raman active only. (Script 01 works in the finite subgroup $D_{4h}$, where these species are $A_{1g}$, $A_{2u}$, $E_u$.)

The consequence for the planet is direct. The bend at 667 cm$^{-1}$ (15 µm) lies close to the peak of the thermal emission of a 288 K surface, which per unit wavenumber is at $2.82\,k_BT/hc=565$ cm$^{-1}$. N$_2$ and O$_2$ have a single vibration each, of species $\Sigma_g^+$: Raman active, infrared inactive. Ninety-nine per cent of the atmosphere is transparent in the thermal infrared by symmetry, and the greenhouse effect is left to trace molecules with infrared-active modes.

![Normal modes of water and carbon dioxide with their symmetry species, and the infrared and Raman activity of the fundamentals of H2O, CO2 and NH3](figures/vibrational_modes_ir_raman.png)

### Worked example 2: Kramers doublets in ruby, singlets in the NV centre

*Ruby.* Cr$^{3+}$ ($3d^3$, three electrons) substitutes for Al in corundum on a site of trigonal symmetry. Its ground term has no orbital degeneracy and spin $S=\tfrac32$, and the four spin states are described by the effective Hamiltonian

$$
\hat H_{\rm ZFS}=D\bigl[\hat S_z^2-\tfrac13S(S+1)\bigr]+E\,(\hat S_x^2-\hat S_y^2) \tag{W2.1}
$$

**Symbols**

- $D$, $E$: axial and rhombic zero-field-splitting parameters (J; quoted as frequencies $D/h$). Spin operators here are in units of $\hbar$. For ruby $D/h=-5.745$ GHz and $E=0$ by the trigonal symmetry.

Both terms are quadratic in the spin and so are T-even. Since $\hat S_x^2-\hat S_y^2=\tfrac12(\hat S_+^2+\hat S_-^2)$ changes $m$ by $\pm2$, the Hamiltonian separates into two blocks, $\{\tfrac32,-\tfrac12\}$ and $\{-\tfrac32,\tfrac12\}$. In the first, the diagonal elements are $D(\tfrac94-\tfrac54)=D$ and $D(\tfrac14-\tfrac54)=-D$, and the off-diagonal element is $\tfrac E2\langle\tfrac32\vert\hat S_+^2\vert{-\tfrac12}\rangle=\tfrac E2\cdot2\cdot\sqrt3=\sqrt3E$. The second block is the same. The levels are

$$
\text{levels at}\quad\pm\sqrt{D^2+3E^2},\qquad\text{each doubly degenerate, for any }D\text{ and }E .
$$

At $E=0$ the splitting is $2\lvert D\rvert/h=11.49$ GHz ($0.383$ cm$^{-1}$). Lowering the site symmetry in any way (strain, a neighbouring defect) changes the splitting but can never separate the members of a doublet: with three electrons $\hat\Theta^2=-1$. Only a magnetic field does, and an X-band spectrometer at 9.5 GHz finds the resonance of a $g=2$ doublet at $B=h\nu/g\mu_B=0.339$ T.

*NV centre.* The negatively charged nitrogen–vacancy centre in diamond has an even number of electrons and $S=1$, with $D/h=2.870$ GHz. The same Hamiltonian gives $m=0$ at $-\tfrac23D$ and, in the $\{+1,-1\}$ block coupled by $\tfrac E2\langle1\vert\hat S_+^2\vert{-1}\rangle=E$, the levels $\tfrac13D\pm E$. At $E=0$ the $m=\pm1$ pair is degenerate, but by the site symmetry $C_{3v}$ (a two-dimensional irrep) and not by time reversal: a strain of a few MHz in $E/h$ splits it into two singlets (Problem 4; [Module 17](../17-quantum-metrology-sensing/README.md)).

![Kramers degeneracy: random spin Hamiltonians, zero-field levels for S = 3/2 and S = 1, and the Zeeman splitting of the Kramers doublets of a 3d1 ion](figures/kramers_degeneracy.png)

### Worked example 3: crystal-field splitting and the spin transition of iron in the lower mantle

*The splitting.* Put a $d$ electron (charge $-e$) at the centre of an octahedron of six ligands, each modelled as a point charge $-Ze$ at distance $a$. Its potential energy is $\sum_iZe^2/(4\pi\varepsilon_0\lvert\mathbf r-\mathbf R_i\rvert)$, and for $r<a$

$$
\frac{1}{\lvert\mathbf r-\mathbf R\rvert}=\sum_{k=0}^{\infty}\frac{r^k}{R^{k+1}}\,\frac{4\pi}{2k+1}\sum_{q=-k}^{k}Y_k^{q}(\hat{\mathbf R})^{*}\,Y_k^{q}(\hat{\mathbf r}) . \tag{W3.1}
$$

**Symbols**

- $\mathbf R_i$: ligand positions, $\lvert\mathbf R_i\rvert=a$ (m); $Z$: ligand charge in units of $-e$; $\hat{\mathbf r}$, $\hat{\mathbf R}$: unit vectors (the hats here mean "unit").

Between $d$ states only $k=0,2,4$ contribute (triangle rule and parity). The $k=0$ term, $6Ze^2/4\pi\varepsilon_0a$, shifts all five states equally. The $k=2$ term vanishes on summing over the ligands, because a cubic group has no invariant of degree 2 ($n_2=0$, Section 8.3). The $k=4$ term must be proportional to the single cubic invariant of degree 4, $x^4+y^4+z^4-\tfrac35r^4$; its coefficient follows from evaluating the exact potential on the $z$ axis, $\frac1{a-r}+\frac1{a+r}+\frac4{\sqrt{a^2+r^2}}=\frac6a+\frac{7r^4}{2a^5}+\dots$, which requires

$$
V_4=\frac{35}{4}\,\frac{Ze^2}{4\pi\varepsilon_0a^5}\Bigl(x^4+y^4+z^4-\tfrac35r^4\Bigr) .
$$

**Symbols**

- $V_4$: the part of the electron's potential energy of degree 4 in its coordinates (J); $x,y,z$: components of $\mathbf r$ along the cube axes, on which the ligands lie (m).

By Section 4.3 the five $d$ states split into a doublet $e_g$ ($d_{z^2}$, $d_{x^2-y^2}$) and a triplet $t_{2g}$ ($d_{xy}$, $d_{xz}$, $d_{yz}$), within each of which $V_4$ is a constant. The angular averages of $(x^4+y^4+z^4)/r^4$ are $\tfrac57$ for $d_{z^2}\propto3z^2-r^2$ and $\tfrac{11}{21}$ for $d_{xy}\propto xy$ (elementary integrals; the average over the sphere is $\tfrac35$). Therefore $E(e_g)=\tfrac{35}4(\tfrac57-\tfrac35)=+1$ and $E(t_{2g})=\tfrac{35}4(\tfrac{11}{21}-\tfrac35)=-\tfrac23$ in units of $Ze^2\langle r^4\rangle/4\pi\varepsilon_0a^5$, and

$$
\Delta_o\equiv E(e_g)-E(t_{2g})=\frac53\,\frac{Ze^2\langle r^4\rangle}{4\pi\varepsilon_0\,a^5},\qquad E(e_g)=+\tfrac35\Delta_o,\quad E(t_{2g})=-\tfrac25\Delta_o . \tag{W3.2}
$$

**Symbols**

- $\Delta_o$: octahedral crystal-field splitting (J), often written $10Dq$; $\langle r^4\rangle$: mean fourth power of the radius in the $d$ orbital ($\text{m}^4$).

The $e_g$ orbitals point at the ligands and are raised; the mean energy is unchanged, $2\cdot\tfrac35-3\cdot\tfrac25=0$. For four ligands at the corners of a tetrahedron at the same distance the same calculation gives $\Delta_t=-\tfrac49\Delta_o$ (the order is inverted), and for eight at the corners of a cube $-\tfrac89\Delta_o$; script 03 confirms both ratios to $10^{-9}$.

*Numbers.* Fe$^{2+}$ ($3d^6$) in ferropericlase (Mg,Fe)O: $Z=2$, $a=2.11$ Å and the free-ion value $\langle r^4\rangle\approx4.5\,a_0^4$ give $\Delta_o=0.405$ eV (3270 cm$^{-1}$). The measured value is about 1.3 eV (some $10^4$ cm$^{-1}$). The point-charge model gets the symmetry, the sign and the ratios right and the magnitude wrong by a factor of three, because the ligands are extended charge distributions that overlap the $d$ orbitals. Symmetry gave everything except one number, and that number needs electronic-structure theory.

*High spin and low spin.* Six electrons must be placed in the split levels. Hund's rule favours parallel spins: $t_{2g}^4e_g^2$ with $S=2$ (high spin), crystal-field energy $4(-\tfrac25)+2(\tfrac35)=-\tfrac25\Delta$. The alternative is to pair everything in the lower level: $t_{2g}^6$ with $S=0$ (low spin), energy $-\tfrac{12}5\Delta$, at the cost of two additional pairs with mean pairing energy $\Pi$ each:

$$
E_{\rm LS}-E_{\rm HS}=2\Pi-2\Delta,\qquad n_{\rm LS}=\frac{1}{1+15\,\exp\bigl[(2\Pi-2\Delta)/k_BT\bigr]} . \tag{W3.3}
$$

**Symbols**

- $\Pi$: mean spin-pairing energy (J), about 2.2 eV for the free Fe$^{2+}$ ion and reduced by roughly 20 % in an oxide. $n_{\rm LS}$: equilibrium fraction of low-spin ions for non-interacting sites. The factor 15 is the multiplicity of the high-spin term ${}^5T_{2g}$ (3 orbital $\times$ 5 spin states) relative to the low-spin singlet ${}^1A_{1g}$.

At ambient pressure $\Delta=\Delta_0\approx1.3$ eV $<\Pi$ and iron is high spin. Compression shortens $a$ and raises $\Delta\propto a^{-5}\propto V^{-5/3}$; the crossing $\Delta=\Pi$ occurs at $V/V_0=(\Pi/\Delta_0)^{-3/5}=0.84$ to $0.73$ for $\Pi=1.75$ to $2.2$ eV. With a Birch–Murnaghan equation of state for ferropericlase ($K_0=160$ GPa, $K_0'=4$) that is 41 to 95 GPa. Experiments at 300 K find the transition between about 40 and 70 GPa depending on iron content (Badro et al. 2003; Lin et al. 2013), pressures reached at depths of roughly 1000 to 1700 km. The estimate is schematic (constant $\Pi$, non-interacting sites), but it has the right scale, and (W3.3) explains a feature that matters for seismology: at 2000 K the entropy of the high-spin state moves the midpoint to $\Delta=\Pi+\tfrac12k_BT\ln15=\Pi+0.23$ eV and spreads the crossover over tens of GPa. Along a mantle geotherm the spin change is a broad crossover, not a discontinuity.

Low-spin Fe$^{2+}$ is smaller (the antibonding $e_g$ orbitals are empty), so the transition densifies the mineral, softens its bulk modulus across the mixed-spin range, and lowers $V_P$ there while leaving $V_S$ nearly unaffected. A seismological signature of this kind has been reported in tomographic models (Shephard et al. 2021); it is not visible in one-dimensional reference profiles, and its interpretation is still debated.

![Crystal-field levels in octahedral, tetrahedral and cubic coordination; tetragonal distortion; schematic spin crossover of ferrous iron; number of elastic constants by symmetry class](figures/crystal_field_and_elastic_classes.png)

### Worked example 4: what an electron EDM bound means

By Section 3.3 an electron EDM $\hat{\mathbf d}_e=d_e\hat{\boldsymbol\sigma}$ violates P and T. In an electric field it adds $-d_e\,\hat{\boldsymbol\sigma}\cdot\boldsymbol{\mathcal E}$ to the Hamiltonian, so reversing the spin relative to the field changes the energy by $2d_e\mathcal E$. The best bound as of 2026 is $\lvert d_e\rvert<4.1\times10^{-30}\ e\,$cm at 90 % confidence, from trapped HfF$^+$ molecular ions at JILA (Roussy et al. 2023).

*How small.* The atomic unit of dipole moment is $ea_0=5.3\times10^{-9}\ e\,$cm, so the bound is $8\times10^{-22}$ of it. In a laboratory field of 10 kV/cm the energy difference would be $2d_e\mathcal E/h=2\times10^{-11}$ Hz, which is hopeless. Inside a polar molecule containing a heavy nucleus, relativistic motion near the nucleus exposes the electron spin to an effective field $\mathcal E_{\rm eff}\approx23$ GV/cm, larger by $2\times10^6$. Then $2d_e\mathcal E_{\rm eff}=1.9\times10^{-19}$ eV, a frequency of 46 µHz at the bound. The experiment compares spin-precession frequencies in states of opposite molecular orientation, with coherence times of seconds; its quoted statistical uncertainty of $2.0\times10^{-30}\ e\,$cm corresponds to 22 µHz.

*What it constrains.* A new particle of mass $\Lambda/c^2$ with an unsuppressed CP-violating phase, coupling to the electron at one loop, gives by dimensional analysis $d_e\sim e\,(\alpha/4\pi)\,m_ec^2\,\hbar c/\Lambda^2$, which is $6\times10^{-27}\ e\,$cm for $\Lambda=1$ TeV. The bound then requires $\Lambda\gtrsim40$ TeV, beyond the direct reach of the Large Hadron Collider. The estimate is model dependent (phases can be small, and some models contribute only at two loops), but it shows why a table-top measurement of a symmetry-forbidden quantity competes with colliders. The Standard Model's own CP violation gives an electron EDM many orders of magnitude below the bound, so a signal would be new physics.

### Worked example 5: all the dipole matrix elements of Lyman-α from one number

The $2p\to1s$ transition of hydrogen involves $3\times3\times1=9$ matrix elements $\langle1s\vert\hat r_q\vert2p,m\rangle$, with $\hat r_q$ the spherical components of $\hat{\mathbf r}$. By (5.3) with $j'=0$, $k=1$, $j=1$, and the 3j symbol $\begin{pmatrix}0&1&1\\0&q&m\end{pmatrix}=\delta_{m,-q}(-1)^{1-q}/\sqrt3$,

$$
\langle1s\vert\hat r_q\vert2p,m\rangle=\delta_{m,-q}\,\frac{(-1)^{1-q}}{\sqrt3}\,\langle1s\Vert\hat r\Vert2p\rangle,\qquad\langle1s\Vert\hat r\Vert2p\rangle=-\int_0^\infty R_{10}\,r\,R_{21}\,r^2dr=-\frac{2^7\sqrt6}{3^5}\,a_0 .
$$

**Symbols**

- $R_{n\ell}(r)$: hydrogen radial functions ($\text{m}^{-3/2}$); $a_0$: Bohr radius. The value of the reduced element uses $\langle\ell'\Vert\hat r\Vert\ell\rangle=(-1)^{\ell'}\sqrt{(2\ell'+1)(2\ell+1)}\begin{pmatrix}\ell'&1&\ell\\0&0&0\end{pmatrix}\times$(radial integral).

One radial integral, $1.2903\,a_0$, fixes everything: three elements are non-zero, each of magnitude $1.2903\,a_0/\sqrt3=0.7449\,a_0$ (for example $\langle1s\vert\hat z\vert2p,0\rangle=2^7\sqrt2\,a_0/3^5$), and the other six vanish. The sum over polarisations, $\lvert\langle1s\Vert\hat r\Vert2p\rangle\rvert^2/3$, is the same for every $m$: the decay rate of an isolated atom cannot depend on its orientation. With the spontaneous emission rate of [Module 08](../08-time-dependent-dynamics/README.md),

$$
A=\frac{4\alpha\,\omega^3}{3c^2}\sum_q\lvert\langle1s\vert\hat r_q\vert2p,m\rangle\rvert^2=6.265\times10^{8}\ \text{s}^{-1},\qquad\tau=1/A=1.596\ \text{ns} .
$$

**Symbols**

- $A$: Einstein coefficient of spontaneous emission ($\text{s}^{-1}$); $\omega$: transition angular frequency, $\tfrac38E_h/\hbar$ with the reduced-mass correction (rad/s); $\alpha$: fine-structure constant.

Script 04 does the same by quadrature for seven further pairs of levels, four of which are forbidden by parity or by the triangle rule although their radial integrals do not vanish.

## Applications

**Infrared and Raman spectroscopy.** The selection rules of Section 5.3 are the working basis of vibrational spectroscopy; Worked example 1 derived from them the greenhouse role of CO$_2$ and H$_2$O and the infrared transparency of N$_2$ and O$_2$.

**Why Raman spectroscopy identifies minerals.** A Raman spectrum of a crystal consists of the $\mathbf k\approx0$ optical phonons that belong to species contained in the symmetric square of the vector representation (Sections 8.1 and 8.2). How many lines there are, and how their intensities depend on the polarisations of the incident and scattered light, is fixed by the space group; where they lie is fixed by the masses and bonds. The combination is a fingerprint. Diamond has one line (1332 cm$^{-1}$), halite and periclase none. $\alpha$-quartz, with nine atoms in the cell and point group $D_3$, has $4A_1\oplus8E$ Raman-active optical modes, dominated by the $A_1$ line at 464 cm$^{-1}$. Calcite and aragonite are both CaCO$_3$ and both show the symmetric stretch of the carbonate ion near 1085 cm$^{-1}$, but their lattice modes differ (calcite at 156 and 282 cm$^{-1}$; aragonite at 153 and 206 cm$^{-1}$), so a spectrum taken in seconds on a grain a micrometre across distinguishes the polymorphs. The measurement needs only optical access, which is why it is standard in diamond-anvil cells, for inclusions in diamond, and on Mars rovers. With a 532 nm laser the diamond line appears at 572.6 nm; the anti-Stokes line at 496.8 nm is weaker by the Boltzmann factor $e^{-hc\tilde\nu/k_BT}=1.7\times10^{-3}$ at 300 K (with $\tilde\nu=1332$ cm$^{-1}$ the phonon wavenumber), multiplied by a factor of order one from the frequency dependence of scattering, $[(\tilde\nu_0+\tilde\nu)/(\tilde\nu_0-\tilde\nu)]^4=1.8$ in scattered power for a laser wavenumber $\tilde\nu_0=18\,797$ cm$^{-1}$. The ratio serves as a thermometer.

**Parity violation: the Wu experiment (1957).** Lee and Yang pointed out in 1956 that parity conservation had never been tested in weak decays. Wu and collaborators polarised $^{60}$Co nuclei (spin 5) in a paramagnetic salt cooled by adiabatic demagnetisation to a few millikelvin and counted the $\beta$ electrons along and against the polarising field. Electrons leave preferentially opposite to the nuclear spin, with angular distribution $1+A\,P\,(v/c)\cos\theta$, where $P$ is the nuclear polarisation, $v$ the electron speed, $\theta$ the angle from the spin and $A=-1$ for this decay. A non-zero $A$ is a non-zero expectation value of the pseudoscalar $\hat{\mathbf J}\cdot\hat{\mathbf p}_e$ (Section 3.1); a mirror reverses $\mathbf p_e$ and not $\mathbf J$, so the mirror-image experiment does not occur in nature. The violation is maximal: only left-handed neutrinos take part in the weak interaction ([Module 24](../24-standard-model/README.md)).

**CP violation in neutral kaons (1964).** The neutral kaons that decay are, to a good approximation, the CP eigenstates: $K_S$ (CP $=+1$, lifetime 0.0895 ns), which decays to two pions, and $K_L$ (CP $=-1$, lifetime 51.2 ns), which cannot if CP is conserved, since two pions in an $s$-wave have CP $=+1$. Christenson, Cronin, Fitch and Turlay found $K_L\to\pi^+\pi^-$ with a branching ratio of $2\times10^{-3}$. The amplitude ratio is $\lvert\eta_{+-}\rvert=\lvert A(K_L\to\pi^+\pi^-)/A(K_S\to\pi^+\pi^-)\rvert=2.23\times10^{-3}$ (Problem 10 obtains it from the rates). The $K_L$ also decays slightly more often to $\pi^-e^+\nu$ than to $\pi^+e^-\bar\nu$, by 0.33 %, which gives a convention-free definition of positive charge, and hence of matter as opposed to antimatter. CP violation has since been measured in $B$ mesons (2001), in $D$ mesons (2019) and in a baryon decay, $\Lambda_b^0\to pK^-\pi^+\pi^-$ (LHCb, 2025), all consistent so far with the single phase of the quark-mixing matrix. That source is too weak, by many orders of magnitude, to account for the excess of matter over antimatter in the universe, which is the main motivation for the next item.

**Electric-dipole-moment searches.** Worked example 4 treated the electron: $\lvert d_e\rvert<4.1\times10^{-30}\ e\,$cm (JILA, HfF$^+$, 2023), preceded by $1.1\times10^{-29}\ e\,$cm (ACME, ThO, 2018). For the neutron, $\lvert d_n\rvert<1.8\times10^{-26}\ e\,$cm at 90 % confidence (PSI, 2020), from the precession of stored ultracold neutrons in parallel and antiparallel electric and magnetic fields; scaled to a neutron the size of the Earth, that is a displacement of positive against negative charge of about a micrometre. For the diamagnetic atom $^{199}$Hg, $\lvert d\rvert<7.4\times10^{-30}\ e\,$cm (2016, 95 % confidence). All are null results, and the electron and neutron bounds were still the best published as of late 2026; the successor experiments (ACME III with ThO, n2EDM at PSI) aim at a further order of magnitude.

**Crystal fields in mineral physics.** Besides the spin transition of Worked example 3, crystal-field theory explains the colours of transition-metal minerals (Cr$^{3+}$ gives red in ruby and green in emerald because $\Delta_o$ differs between the hosts) and the partitioning of transition metals between sites and phases through the crystal-field stabilisation energy.

**Elastic anisotropy.** The table of Section 8.3 is the reason PREM needs five elastic parameters ($A,C,F,L,N$) in the anisotropic upper mantle, olivine nine, and the inner core (if textured hexagonal iron) five with a cylindrical average. The same counting applies to the piezoelectric, thermal-expansion, permittivity and conductivity tensors (Problems 8 and 12).

## Computational lab

Run each script from the repository root, for example `.venv/bin/python modules/10-symmetries/code/01_point_groups_and_vibrations.py`. Each asserts its results against analytic values and takes a few seconds.

**`01_point_groups_and_vibrations.py`** builds $C_{2v}$, $C_{3v}$ and $D_{4h}$ as sets of $3\times3$ matrices and computes their character tables with nothing typed in (a random Hermitian matrix averaged over the regular representation has one eigenspace per irreducible subspace), verifying (4.2), (4.3) and Table 4.1. It then computes the normal modes of H$_2$O, CO$_2$ and NH$_3$ from valence force fields fitted to the observed fundamentals, classifies each mode by its character, and checks the result against (4.4)–(4.8), the intermediate characters and reductions of Worked example 1 against the matrices, the CO$_2$ frequencies against the closed form for a linear symmetric triatomic, and the infrared rule against a numerical dipole derivative. The figure is in Worked example 1. *Try:* add CH$_4$ ($T_d$) and confirm $\Gamma_{\rm vib}=A_1\oplus E\oplus2T_2$, with only the $T_2$ modes infrared active (Problem 11).

**`02_kramers_degeneracy.py`** constructs $\hat\Theta=e^{-i\pi\hat S_y/\hbar}\hat K$, verifies (3.3)–(3.5) for spins up to $\tfrac52$, and diagonalises random time-reversal-invariant Hamiltonians of two to five coupled spins-½: for odd $N$ every level is doubled to machine precision and the time reverse of each eigenvector is an orthogonal eigenvector of the same energy, for even $N$ no level is degenerate. It then reproduces Worked example 2 and treats a $3d^1$ ion (Ti$^{3+}$) with spin–orbit coupling in a crystal field of no symmetry: ten states, five doublets, each split by a magnetic field with its own $g$-factor. In the octahedral limit it checks the spin–orbit levels $-\zeta/2$ (quartet) and $+\zeta$ (doublet) of the $t_{2g}$ shell, where $\zeta$ is the spin–orbit constant (154 cm$^{-1}$ for Ti$^{3+}$), and their $g$-factors, 0 and 2. The figure is in Worked example 2. *Try:* replace the random distortion by a pure tetragonal one and watch the $g$-factors become axial ($g_\parallel\ne g_\perp$).

**`03_crystal_field_and_elastic_classes.py`** evaluates the point-charge crystal field in the $d$ shell from (W3.1) and checks (W3.2), the tetrahedral and cubic ratios and the barycentre rule; verifies that the Hamiltonian commutes with all 24 rotations of $O$ and that a tetragonal distortion gives the $1+1+1+2$ pattern required by $D_{4h}$; runs the spin-crossover model (W3.3); and counts elastic constants for every Laue class from (8.3) and from an explicit projector. The figure is in Worked example 3. *Try:* replace the elastic tensor by the piezoelectric tensor (rank 3, symmetric in two indices) and find which of the 32 point groups allow piezoelectricity (Problem 12).

**`04_selection_rules_and_bloch.py`** computes hydrogen dipole matrix elements by quadrature and checks the Wigner–Eckart theorem (5.3) element by element; splits the shells $\ell=0,\dots,4$ in a cubic field and compares the dipole blocks between all pairs of levels with the count (5.2), verifying the invariance (5.5); and treats an electron on a ring of twelve cells of a potential with no inversion centre, block-diagonalising the Hamiltonian with the projectors (4.5) and checking (8.1), (8.2), $E_n(k)=E_n(-k)$, the exact periodicity of the spectrum in the enclosed flux, and the reciprocity relations (3.7) for the Green's function, including their survival with an absorbing potential and the replacement $\Phi\to-\Phi$ with flux.

![Dipole selection rules between cubic-field levels; bands of a ring with and without magnetic flux; crystal-momentum selection rule with umklapp](figures/selection_rules_and_bloch.png)

In the left panel the blocks within a shell are empty (Laporte), and the crosses mark pairs that the free-atom rule $\Delta\ell=\pm1$ would allow but the cubic group forbids, such as $d(e_g)\leftrightarrow f(a_{2u})$. In the middle panel the bands without flux are symmetric in $k$ although the potential is not symmetric in $x$ (time reversal, not inversion, is responsible); a quarter of a flux quantum removes the symmetry. In the right panel the allowed transitions lie on the lines $k'=k\pm q_0$, continued across the zone boundary by a reciprocal-lattice vector. *Try:* change the wavevector index `P_Q` of the perturbation and predict which pairs become umklapp before running.

## Common pitfalls

- **Treating $\hat\Theta$ like a unitary operator.** It has no eigenvalue that labels states and there is no conserved "time parity". What time reversal provides is Kramers degeneracy, reality conditions and relations between amplitudes.
- **Confusing Kramers degeneracy with spin degeneracy.** The doublet survives spin–orbit coupling of any strength and any electric field; its members are not "spin up" and "spin down", and its $g$-factor can be far from 2 and anisotropic.
- **"Polar molecules have permanent dipole moments, so parity is violated."** The stationary states have none. See Section 3.1.
- **Concluding that an allowed transition is strong.** Symmetry says when a matrix element must vanish, never that it is large. The reduced matrix element is dynamics.
- **Calling $\hbar\mathbf k$ a momentum.** It is a label of a representation of a discrete group, conserved modulo $\hbar\mathbf G$.
- **Treating gauge invariance as a symmetry with a multiplet structure.** It relates descriptions, not states. Look for the global symmetry (charge) or the holonomy (flux) when you want physics.
- **Applying the Mulliken label of one group in another.** The $E_g$ of $O_h$ and the $E_g$ of $D_{4h}$ are different objects; $d_{xz},d_{yz}$ belong to $T_{2g}$ in the first and $E_g$ in the second.
- **Assuming the number of elastic constants depends on the full point group.** It depends on the Laue class; and "hexagonal" and "transversely isotropic" coincide for elasticity (rank 4) but not for tensors of rank 6 and above.

## Summary

| Equation | Meaning |
|---|---|
| $\lvert\langle\phi'\vert\psi'\rangle\rvert=\lvert\langle\phi\vert\psi\rangle\rvert\Rightarrow\hat U$ unitary or antiunitary (1.1) | Wigner's theorem |
| $\hat U(g_1)\hat U(g_2)=e^{i\varphi}\hat U(g_1g_2)$ (1.4) | symmetries act projectively; source of spin-½, mass and flux central charges, superselection |
| $\hat U(s)=e^{-is\hat G/\hbar}$, $[\hat H,\hat G]=0\Rightarrow d\hat G/dt=0$ (2.1), (2.2) | continuous symmetry $\Leftrightarrow$ conserved generator |
| $\psi'=e^{i(m\mathbf v\cdot\mathbf x-mv^2t/2)/\hbar}\psi(\mathbf x-\mathbf vt,t)$, $[\hat K_i,\hat P_j]=i\hbar M\delta_{ij}$ (2.6), (2.7) | Galilean boost; mass as central charge |
| $\langle b\vert\hat O\vert a\rangle=0$ unless $\eta_b\eta_O\eta_a=1$ (3.2) | parity selection rule |
| $\hat\Theta=e^{-i\pi\hat J_y/\hbar}\hat K$, $\hat\Theta^2=(-1)^{2j}$ (3.4), (3.5) | time reversal is antiunitary |
| $\hat\Theta^2=-1\Rightarrow\langle\hat\Theta\psi\vert\psi\rangle=0$ (3.6) | Kramers degeneracy for an odd number of fermions |
| $G^{(\pm)}(\mathbf x,\mathbf x';E)=G^{(\pm)}(\mathbf x',\mathbf x;E)$ (3.7) | reciprocity of the Green's function for a spinless time-reversal-invariant system; $\mathbf B\to-\mathbf B$ in a magnetic field |
| $\sum_gD^{\mu*}_{ij}D^\nu_{kl}=(\lvert G\rvert/d_\mu)\delta_{\mu\nu}\delta_{ik}\delta_{jl}$ (4.1) | great orthogonality theorem |
| $\sum_\mu d_\mu^2=\lvert G\rvert$; irreps = classes (4.3) | how many irreps and how big |
| $a_\mu=\lvert G\rvert^{-1}\sum_cn_c\chi^{\mu*}\chi$ (4.4) | reduction formula: degeneracies, splittings, counts of invariants |
| $\Gamma_{\rm vib}=\Gamma_{3N}-\Gamma_V-\Gamma_R$, $\chi_{3N}=N_g\chi_V$ (4.7), (4.8) | symmetry species of vibrations |
| $n=\lvert G\rvert^{-1}\sum_g\chi^{\Gamma'*}\chi^\Gamma\chi^{\Gamma''}$ (5.2) | selection rule and number of reduced matrix elements |
| $\langle j'm'\vert\hat T^{(k)}_q\vert jm\rangle=(-1)^{j'-m'}\bigl(\begin{smallmatrix}j'&k&j\\-m'&q&m\end{smallmatrix}\bigr)\langle j'\Vert\hat T^{(k)}\Vert j\rangle$ (5.3) | Wigner–Eckart: geometry times dynamics |
| $[\hat T_a,\hat T_b]=if_{abc}\hat T_c$ (6.1) | Lie algebra of the generators |
| $e^{iq\oint\mathbf A\cdot d\boldsymbol\ell/\hbar}=e^{2\pi i\Phi/\Phi_0}$ (7.2) | the gauge-invariant content of $\mathbf A$ |
| $\psi_{n\mathbf k}(\mathbf x+\mathbf R)=e^{i\mathbf k\cdot\mathbf R}\psi_{n\mathbf k}(\mathbf x)$; $\mathbf k'=\mathbf k+\mathbf q+\mathbf G$ (8.1), (8.2) | Bloch's theorem; crystal-momentum selection rule |
| $n_{\rm el}=\lvert G\rvert^{-1}\sum_g\chi_{\rm el}(g)=2+2n_2+n_4$ (8.3) | independent elastic constants |
| $\Delta_o=\tfrac53Ze^2\langle r^4\rangle/4\pi\varepsilon_0a^5$; $E_{\rm LS}-E_{\rm HS}=2\Pi-2\Delta$ (W3.2), (W3.3) | crystal-field splitting; spin crossover of $d^6$ |

## Further reading

**Textbooks**

- J. J. Sakurai and J. Napolitano, *Modern Quantum Mechanics*, 3rd ed. (Cambridge, 2020), chapter 4: symmetries, parity, lattice translations, time reversal. Section 3.11 for tensor operators and the Wigner–Eckart theorem.
- S. Weinberg, *The Quantum Theory of Fields*, vol. 1 (Cambridge, 1995), chapter 2 and its appendix A: Wigner's theorem with a complete proof, projective representations, superselection.
- L. E. Ballentine, *Quantum Mechanics: A Modern Development* (World Scientific, 1998), chapter 3: the Galilei group and the derivation of the dynamics from it; chapter 13: discrete symmetries.
- E. P. Wigner, *Group Theory and its Application to the Quantum Mechanics of Atomic Spectra* (Academic Press, 1959; German original 1931): the source of Wigner's theorem, time reversal and the Wigner–Eckart theorem.
- M. Tinkham, *Group Theory and Quantum Mechanics* (McGraw-Hill, 1964; Dover reprint): the standard physicist's account of finite groups, characters, crystal fields and molecular vibrations.
- M. S. Dresselhaus, G. Dresselhaus and A. Jorio, *Group Theory: Application to the Physics of Condensed Matter* (Springer, 2008): space groups, phonons, selection rules, with tables.
- H. Georgi, *Lie Algebras in Particle Physics*, 2nd ed. (Westview, 1999): SU(2), SU(3), roots and weights, tensor methods.
- E. B. Wilson, J. C. Decius and P. C. Cross, *Molecular Vibrations* (McGraw-Hill, 1955; Dover reprint): the GF method used in script 01.
- J. F. Nye, *Physical Properties of Crystals* (Oxford, 1957; revised 1985): Neumann's principle and the form of every common property tensor in every crystal class.
- R. G. Burns, *Mineralogical Applications of Crystal Field Theory*, 2nd ed. (Cambridge, 1993).

**Papers**

- V. Bargmann, "Note on Wigner's theorem on symmetry operations", J. Math. Phys. **5**, 862 (1964); "On unitary ray representations of continuous groups", Ann. Math. **59**, 1 (1954).
- G. C. Wick, A. S. Wightman and E. P. Wigner, "The intrinsic parity of elementary particles", Phys. Rev. **88**, 101 (1952): superselection rules.
- Y. Aharonov and L. Susskind, "Charge superselection rule", Phys. Rev. **155**, 1428 (1967): the argument that superselection rules reflect a missing reference system.
- C. S. Wu, E. Ambler, R. W. Hayward, D. D. Hoppes and R. P. Hudson, "Experimental test of parity conservation in beta decay", Phys. Rev. **105**, 1413 (1957).
- J. H. Christenson, J. W. Cronin, V. L. Fitch and R. Turlay, "Evidence for the $2\pi$ decay of the $K_2^0$ meson", Phys. Rev. Lett. **13**, 138 (1964).
- T. S. Roussy et al., "An improved bound on the electron's electric dipole moment", Science **381**, 46 (2023), arXiv:2212.11841.
- C. Abel et al., "Measurement of the permanent electric dipole moment of the neutron", Phys. Rev. Lett. **124**, 081803 (2020), arXiv:2001.11966.
- G. Backus, "A geometrical picture of anisotropic elastic tensors", Rev. Geophys. Space Phys. **8**, 633 (1970).
- J. Badro et al., "Iron partitioning in Earth's mantle: toward a deep lower mantle discontinuity", Science **300**, 789 (2003).
- J.-F. Lin, S. Speziale, Z. Mao and H. Marquardt, "Effects of the electronic spin transitions of iron in lower mantle minerals: implications for deep mantle geophysics and geochemistry", Rev. Geophys. **51**, 244 (2013).
- G. E. Shephard et al., "Seismological expression of the iron spin crossover in ferropericlase in the Earth's lower mantle", Nat. Commun. **12**, 5905 (2021).
