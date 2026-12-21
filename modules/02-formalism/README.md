# Module 02: The formalism

## Overview

Module 01 treated quantum mechanics as the wave mechanics of one particle: a complex field $\psi(\mathbf{x},t)$ obeying a dispersive wave equation, with $\lvert\psi\rvert^2$ a probability density. That picture is a special case. A silver atom's spin, a photon's polarisation, a neutrino's flavour and a superconducting qubit have no wavefunction in space, yet they obey the same theory. This module states that theory in general form: states are rays in a Hilbert space, observables are self-adjoint operators, measurement outcomes are eigenvalues with probabilities given by the Born rule, and time evolution is unitary. Wave mechanics is recovered as the representation in which position is diagonal.

The second half solves the simplest nontrivial quantum system completely. A two-level system has a sphere for its state space and rigid precession for its dynamics, and it is the working model for magnetic resonance, atomic clocks, masers, qubits, neutrino oscillations and neutral-meson mixing. Every formal idea of the first half can be seen on that sphere. Sections 1 to 7 are the formal core; sections 8 to 10 treat the two-level system and its measurement physics.

**Prerequisites.** [Module 00](../00-orientation/README.md) (Hilbert space, Dirac notation, operators, commutators, tensor products) and [Module 01](../01-origins-and-wave-mechanics/README.md) (Schrödinger equation, Born rule for position, wave packets).

**Learning objectives.** After this module you will be able to:

- state the postulates precisely and say which parts are contested;
- decompose an observable spectrally and compute outcome probabilities, post-measurement states, expectation values and variances, for degenerate and continuous spectra too;
- decide whether observables are compatible and whether a set of them is complete;
- prove the Robertson and Schrödinger uncertainty relations, identify the states that saturate them, and say correctly what the energy–time relation means;
- move between the Schrödinger, Heisenberg and interaction pictures;
- write the evolution operator as a retarded Green's function, pass to the resolvent $(E-\hat H+i\epsilon)^{-1}$, and read bound states, continua and level shifts off its analytic structure;
- derive the momentum operator and the canonical commutator from the translation group;
- solve any two-level problem on the Bloch sphere: general Hamiltonian, Rabi oscillation, avoided crossing, resonant drive;
- analyse sequences of measurements: Stern–Gerlach chains, polariser stacks, the quantum Zeno effect;
- compute neutrino oscillation probabilities for real experiments, and explain the ammonia maser and neutral-meson mixing as two-state problems.

## Bridge from wave physics

Most of the mathematics here is familiar. The physics attached to it is not, and the table separates the two.

| What you already use | Its role here | How far the correspondence goes |
|---|---|---|
| Operators made self-adjoint by boundary conditions (Sturm–Liouville, the elastic operator with a free surface); real eigenfrequencies, orthogonal modes | Observables and the spectral theorem (section 2) | Mathematically exact. New physics: eigenvalues are the only possible results of a single measurement |
| Normal-mode sum $u = \sum_n a_n u_n$, with $\lvert a_n\rvert^2$ the energy in mode $n$ | $\lvert\psi\rangle = \sum_n c_n\lvert n\rangle$, with $\lvert c_n\rvert^2$ a probability (section 3) | Same algebra, different meaning: modal energies coexist in one record; the $\lvert c_n\rvert^2$ refer to mutually exclusive outcomes of one trial |
| Time–bandwidth product; a chirped sweep's excess over the Fourier limit | Uncertainty relations (section 5) | Exact for position and momentum. The quantum statement also covers pairs, such as spin components, that are not a Fourier pair |
| Shear-wave splitting in an anisotropic medium; Poincaré sphere | Two-level system and Bloch sphere (section 8) | Exact for amplitudes; see below |
| Coupled modes; avoided crossings (osculations) of dispersion branches | Level repulsion (section 8.3) | Exact: a Hermitian eigenproblem depending on a parameter |
| Propagator or Green's function; outgoing-wave (radiation) condition | Evolution operator $\hat U(t)$ (section 6.1); retarded Green's operator and resolvent (sections 6.5, 8.6) | Exact; $\hat U$ is unitary because the equation is first order in time with a self-adjoint generator. One pole per mode at $E_n$, instead of the pair $\pm\omega_n$ of the wave equation |
| Working relative to a reference medium; demodulating a carrier | Interaction picture, rotating frame (sections 6.3, 8.5) | Exact |

The shear-wave correspondence is the closest classical relative of this module's main example. An S wave of angular frequency $\omega$, polarised at angle $\varphi$ to the fast axis of an anisotropic layer, is a superposition of the two eigenpolarisations. They accumulate a relative phase $\omega\,\delta t$, where $\delta t$ is the splitting delay, and the energy fraction that appears on the component orthogonal to the incident polarisation is $\sin^2 2\varphi\,\sin^2(\omega\,\delta t/2)$. Replace the fast and slow polarisations by neutrino mass eigenstates, $\varphi$ by the mixing angle and $\omega\,\delta t$ by the phase accumulated in flight, and this is the oscillation formula of Worked example 1, symbol for symbol.

Where the map fails:

1. **Measurement.** A seismometer records the whole wavefield without disturbing it. A single quantum system cannot be read out that way: one measurement gives one eigenvalue, at random, and changes the state (section 3). The amplitudes $c_n$ can be estimated only from statistics over many identically prepared systems. A classical S wave puts part of its energy on each receiver component; a single neutrino is detected as one flavour or the other.
2. **Phase.** The overall phase of a state vector has no physical meaning, not because a reference is missing but because no observable depends on it (section 1.2). Relative phases between components are physical.
3. **Composite systems.** Two classical fields are two functions on the same space. Two quantum systems are one vector in the tensor product of their spaces, which contains entangled states with no classical-wave counterpart ([Module 13](../13-density-matrices-entanglement/README.md)).

## 1. States and the postulates

### 1.1 The postulates

The theory rests on the following statements. Each is developed in the section named.

1. **States.** To every isolated physical system corresponds a separable complex Hilbert space $\mathcal{H}$. A pure state of the system is a ray in $\mathcal{H}$: a unit vector $\lvert\psi\rangle$ with $\lvert\psi\rangle$ and $e^{i\alpha}\lvert\psi\rangle$ identified (section 1.2).
2. **Observables.** Every measurable quantity corresponds to a self-adjoint operator $\hat A$ on $\mathcal{H}$. The possible results of measuring it are the points of its spectrum (section 2).
3. **Born rule.** If $\hat A$ is measured on a system in state $\lvert\psi\rangle$, the probability of obtaining a result in a set $\Delta$ of the real line is $\langle\psi\vert\hat P_\Delta\vert\psi\rangle$, where $\hat P_\Delta$ is the spectral projector of $\hat A$ onto $\Delta$ (section 3.1).
4. **State update.** Immediately after an ideal measurement with result in $\Delta$, the state is $\hat P_\Delta\lvert\psi\rangle$, normalised (section 3.2).
5. **Dynamics.** Between measurements the state of an isolated system evolves unitarily, $\lvert\psi(t)\rangle = \hat U(t,t_0)\lvert\psi(t_0)\rangle$, with $\hat U$ generated by the Hamiltonian $\hat H$ (section 6).
6. **Composition.** The Hilbert space of a composite system is the tensor product of the spaces of its parts (Module 00; consequences in Module 13). For identical particles only the symmetric or antisymmetric subspace is used ([Module 11](../11-identical-particles/README.md)).

Postulates 1, 2 and 6 are uncontested in practice, and 5 is modified only in collapse models, which experiment constrains (Module 29). Postulates 3 and 4 work without known exception, but what counts as a "measurement", and whether 4 describes a physical process or an update of the observer's description, is the measurement problem. This module uses the postulates operationally; [Module 14](../14-open-systems-decoherence/README.md) shows how far unitary dynamics of system, apparatus and environment goes toward deriving 3 and 4, and [Module 29](../29-foundations-interpretations/README.md) sets out what remains open.

### 1.2 Rays, superposition and phase

Expand a state in an orthonormal basis:

$$
\lvert\psi\rangle = \sum_n c_n \lvert n\rangle, \qquad c_n = \langle n\vert\psi\rangle, \qquad \sum_n \lvert c_n\rvert^2 = 1 .
\tag{1.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\lvert n\rangle$ | orthonormal basis vectors of $\mathcal{H}$, $\langle m\vert n\rangle = \delta_{mn}$ | dimensionless |
| $c_n$ | probability amplitude of $\lvert n\rangle$ in $\lvert\psi\rangle$ | dimensionless, complex |

Every physical prediction is built from quantities of the form $\lvert\langle\phi\vert\psi\rangle\rvert^2$ or $\langle\psi\vert\hat A\vert\psi\rangle$, and these are unchanged by $\lvert\psi\rangle\to e^{i\alpha}\lvert\psi\rangle$. So the global phase is unobservable, and a pure state in a space of dimension $d$ has $2d-2$ real parameters: $2d$ for the complex components, less one for normalisation and one for the phase. For $d=2$ that leaves two, and the state space is a sphere (section 8.1).

Relative phases are another matter. The states $(\lvert 0\rangle+\lvert 1\rangle)/\sqrt2$ and $(\lvert 0\rangle-\lvert 1\rangle)/\sqrt2$ assign the same probabilities to the outcomes 0 and 1, but they are orthogonal, hence perfectly distinguishable by a different measurement. The superposition principle says that any normalised linear combination of states is a state. What makes it more than the linearity of a wave equation is that it applies to whole configurations of a system, including configurations of many particles and, in field theory, of fields.

Pure states describe maximal knowledge. A system entangled with another, or prepared by a noisy source such as the unpolarised beam of section 9, is described by a density operator $\hat\rho$ (Module 13).

## 2. Observables and the spectral theorem

### 2.1 Discrete spectrum

A self-adjoint operator on a finite-dimensional space has real eigenvalues, and eigenvectors with different eigenvalues are orthogonal (Module 00). Collecting the eigenvectors of each eigenvalue gives the spectral decomposition

$$
\hat A = \sum_a a\,\hat P_a, \qquad \hat P_a = \sum_{i=1}^{g_a} \lvert a,i\rangle\langle a,i\rvert, \qquad \hat P_a\hat P_{a'} = \delta_{aa'}\hat P_a, \qquad \sum_a \hat P_a = \mathbb{1} .
\tag{2.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $a$ | a distinct eigenvalue of $\hat A$; the sum runs over distinct eigenvalues | units of the observable |
| $g_a$ | degeneracy of $a$: the dimension of its eigenspace | dimensionless integer |
| $\lvert a,i\rangle$ | orthonormal basis of the eigenspace of $a$, $i = 1,\dots,g_a$ | dimensionless |
| $\hat P_a$ | orthogonal projector onto the eigenspace of $a$ | dimensionless |

The projectors, unlike the eigenvectors, are unique: within a degenerate eigenspace any orthonormal basis will do. Postulates 3 and 4 are therefore phrased with projectors. A function of an observable is defined by acting on the eigenvalues,

$$
f(\hat A) = \sum_a f(a)\,\hat P_a ,
\tag{2.2}
$$

where $f$ is any complex function defined on the spectrum (no new symbols). This is how $e^{-i\hat Ht/\hbar}$ is to be read. A projector is itself an observable with eigenvalues 0 and 1: it is the yes/no question "is the value of $\hat A$ equal to $a$?".

### 2.2 Continuous spectrum

Position and momentum have no normalisable eigenvectors. A plane wave is not square-integrable, and neither is a delta function. This is the same situation as the body-wave continuum of a half-space, as opposed to the discrete modes of a finite body, and it is handled the same way: by generalised eigenfunctions normalised to a delta function,

$$
\hat x\lvert x\rangle = x\lvert x\rangle, \qquad \langle x\vert x'\rangle = \delta(x-x'), \qquad \int_{-\infty}^{\infty}\lvert x\rangle\langle x\rvert\,dx = \mathbb{1}, \qquad \psi(x) = \langle x\vert\psi\rangle .
\tag{2.3}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\hat x$ | position operator (one dimension) | m |
| $\lvert x\rangle$ | generalised eigenvector of $\hat x$ with eigenvalue $x$; not an element of $\mathcal{H}$ | $\text{m}^{-1/2}$ |
| $\psi(x)$ | position-space wavefunction, the component of $\lvert\psi\rangle$ along $\lvert x\rangle$ | $\text{m}^{-1/2}$ |

The kets $\lvert x\rangle$ are not states. What is a legitimate operator is the projector onto a finite interval, $\hat P_\Delta = \int_\Delta \lvert x\rangle\langle x\rvert\,dx$, which answers "is the particle in $\Delta$?". The general spectral theorem states that every self-adjoint operator has a unique family of such projectors, one for each (Borel) set $\Delta$ of real numbers, reducing to (2.1) when the spectrum is discrete. An operator may have both kinds of spectrum, as the hydrogen Hamiltonian does ([Module 06](../06-central-potentials-hydrogen/README.md)). For proofs see Hall, chapters 6 to 10, in Further reading.

### 2.3 Hermitian is not quite self-adjoint

In infinite dimensions an unbounded operator is defined only on a domain, just as a differential operator is not specified until its boundary conditions are. The momentum operator $-i\hbar\,d/dx$ on an interval $[0,L]$ shows what can go wrong. Integrating by parts,

$$
\langle\phi\vert\hat p\,\psi\rangle - \langle\hat p\,\phi\vert\psi\rangle = -i\hbar\left[\phi^*(L)\psi(L) - \phi^*(0)\psi(0)\right] .
\tag{2.4}
$$

**Symbols**

- $\phi(x)$, $\psi(x)$: square-integrable functions on $[0,L]$ in the domain of $\hat p$ (units $\text{m}^{-1/2}$)
- $L$: length of the interval (m)

The boundary term vanishes if every function in the domain obeys $\psi(L) = e^{i\alpha}\psi(0)$ for one fixed real $\alpha$. Each $\alpha\in[0,2\pi)$ defines a different self-adjoint operator, with eigenfunctions $e^{ipx/\hbar}/\sqrt L$ and spectrum $p_n = (2\pi n+\alpha)\hbar/L$, $n$ integer. The choice of $\alpha$ is physics: it is the Bloch phase of a lattice ([Module 03](../03-one-dimensional-systems/README.md)) or the Aharonov–Bohm flux through a ring ([Module 12](../12-path-integrals/README.md)). If instead one imposes $\psi(0)=\psi(L)=0$, the boundary term still vanishes but the operator has no eigenfunctions at all, since no $e^{ipx/\hbar}$ vanishes at both ends; it is symmetric, not self-adjoint, and not an observable. On the half-line no boundary condition rescues $-i\hbar\,d/dx$: a particle behind a hard wall has no momentum observable, although $\hat p^2$, and hence the kinetic energy, is well defined. Problem 4 works through these cases.

The practical rule: an observable must have a complete set of (generalised) eigenfunctions inside its domain. Symmetry under integration by parts is necessary, not sufficient.

## 3. Measurement

### 3.1 The Born rule

For a discrete spectrum Postulate 3 reads

$$
p(a) = \langle\psi\vert\hat P_a\vert\psi\rangle = \bigl\lVert \hat P_a\lvert\psi\rangle\bigr\rVert^2 = \sum_{i=1}^{g_a}\lvert\langle a,i\vert\psi\rangle\rvert^2 .
\tag{3.1}
$$

**Symbols**

- $p(a)$: probability that a measurement of $\hat A$ on the state $\lvert\psi\rangle$ gives the result $a$ (dimensionless)

The probabilities are non-negative and sum to one because the $\hat P_a$ are orthogonal projectors that sum to the identity. For position, the probability of finding the particle in $\Delta$ is $\int_\Delta\lvert\psi(x)\rvert^2dx$, the rule of Module 01.

The Born rule is the only place probability enters the theory, and the theory gives no account of which outcome occurs in a given run. Whether any deeper account exists is a question for Module 29; what is established is that one in terms of pre-existing local values conflicts with experiment (Bell's theorem, Module 13).

### 3.2 State update

Postulate 4, in the form due to Lüders, says that an ideal measurement with result $a$ leaves the system in

$$
\lvert\psi\rangle \;\longrightarrow\; \lvert\psi_a\rangle = \frac{\hat P_a\lvert\psi\rangle}{\sqrt{p(a)}} .
\tag{3.2}
$$

**Symbols**

- $\lvert\psi_a\rangle$: normalised state immediately after a measurement that gave the result $a$ (dimensionless)

A repeated measurement then gives the same result with certainty, since $\hat P_a\lvert\psi_a\rangle = \lvert\psi_a\rangle$; the rule is designed to encode this repeatability. For a non-degenerate eigenvalue the post-measurement state is the eigenvector, whatever the state was before. For a degenerate eigenvalue the component of $\lvert\psi\rangle$ in the eigenspace survives intact, with its internal relative phases: the measurement learns only what it asks.

Preparation is the same operation used differently: a polariser, or a Stern–Gerlach magnet with one beam blocked, measures and keeps only the systems with the desired outcome.

"Ideal" matters. Many real detectors destroy what they detect (a photodiode absorbs the photon) or measure imperfectly; they need the generalised measurements of Module 14, of which projective measurements are the building block.

If a measurement of $\hat A$ is made and its result is not used to sort the systems, a later measurement of $\hat B$ gives $b$ with probability

$$
p(b) = \sum_a p(a)\,p(b\vert a) = \sum_a \bigl\lVert\hat P_b\hat P_a\lvert\psi\rangle\bigr\rVert^2 .
\tag{3.3}
$$

**Symbols**

- $p(b\vert a)$: probability of result $b$ for $\hat B$ given that $\hat A$ was measured first with result $a$ (dimensionless)
- $\hat P_b$: spectral projector of $\hat B$ for eigenvalue $b$ (dimensionless)

This differs from the probability without the intermediate measurement, $\lVert\hat P_b\lvert\psi\rangle\rVert^2 = \lVert\sum_a\hat P_b\hat P_a\lvert\psi\rangle\rVert^2$, by the cross terms between different $a$. Those cross terms are interference. A measurement removes them whether or not anyone looks at the result. This is the formal content of "which-path information destroys the fringes" in the two-slit experiment of Module 01.

### 3.3 Expectation values and variances

The mean of the outcome distribution is

$$
\langle\hat A\rangle = \sum_a a\,p(a) = \langle\psi\vert\hat A\vert\psi\rangle ,
\qquad
(\Delta A)^2 = \langle\hat A^2\rangle - \langle\hat A\rangle^2 = \bigl\lVert(\hat A - \langle\hat A\rangle)\lvert\psi\rangle\bigr\rVert^2 .
\tag{3.4}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\langle\hat A\rangle$ | expectation value of $\hat A$ in the state $\lvert\psi\rangle$ | units of $A$ |
| $\Delta A$ | standard deviation ("uncertainty") of the outcomes of $\hat A$ in the state $\lvert\psi\rangle$ | units of $A$ |

The last form shows that $\Delta A = 0$ if and only if $\lvert\psi\rangle$ is an eigenvector of $\hat A$. Both quantities are properties of the state and the observable. They describe the scatter of results over an ensemble of identically prepared systems, each measured once, and have nothing to do with instrument noise. With $N$ such systems the sample mean estimates $\langle\hat A\rangle$ with standard error $\Delta A/\sqrt N$, and the observed frequency of an outcome of probability $p$ has standard error

$$
\sigma_p = \sqrt{\frac{p(1-p)}{N}} .
\tag{3.5}
$$

**Symbols**

- $N$: number of identically prepared systems measured (dimensionless)
- $\sigma_p$: standard error of the observed relative frequency (dimensionless)

In an atomic clock this binomial scatter is called quantum projection noise, and it sets the stability limit for $N$ uncorrelated atoms ([Module 17](../17-quantum-metrology-sensing/README.md)). Script 03 simulates it.

## 4. Compatible observables

Two observables are **compatible** if $[\hat A,\hat B] = 0$.

**Theorem.** $[\hat A,\hat B]=0$ if and only if there is an orthonormal basis of common eigenvectors.

*Proof.* If such a basis exists, $\hat A\hat B$ and $\hat B\hat A$ agree on every basis vector, so they are equal. Conversely, suppose the operators commute and let $\hat A\lvert a,i\rangle = a\lvert a,i\rangle$. Then $\hat A(\hat B\lvert a,i\rangle) = \hat B\hat A\lvert a,i\rangle = a(\hat B\lvert a,i\rangle)$, so $\hat B$ maps each eigenspace of $\hat A$ into itself. Restricted to that eigenspace $\hat B$ is a self-adjoint operator on a $g_a$-dimensional space and can be diagonalised there. The resulting vectors are eigenvectors of both. $\blacksquare$

Equivalently, the spectral projectors commute, $[\hat P_a,\hat P_b]=0$, and then $\hat P_a\hat P_b$ is itself a projector, onto the joint eigenspace. Compatible observables have a joint probability distribution $p(a,b) = \lVert\hat P_a\hat P_b\lvert\psi\rangle\rVert^2$ that does not depend on the order of measurement, and measuring one does not disturb the statistics of the other. For incompatible observables the product $\hat P_a\hat P_b$ is not a projector, the order matters, and no joint distribution reproduces all the statistics.

A set $\{\hat A,\hat B,\hat C,\dots\}$ of mutually commuting observables is a **complete set of commuting observables** (CSCO) if each common eigenvector is fixed, up to phase, by its list of eigenvalues $(a,b,c,\dots)$. The eigenvalues are then the quantum numbers that label a basis. A non-degenerate observable is a CSCO by itself; degeneracy means more labels are needed. Examples: $\{\hat p_x,\hat p_y,\hat p_z\}$ for a spinless free particle; $\{\hat H,\hat{\mathbf L}^2,\hat L_z,\hat S_z\}$ for the electron in hydrogen without fine structure, giving the labels $(n,\ell,m,m_s)$ of Module 06. The labelling of the Earth's normal modes by radial order, angular degree and azimuthal order $(n,\ell,m)$ in a spherically symmetric model is the same construction: the elastic operator commutes with the generators of rotations. Systematic degeneracy almost always signals a symmetry, the subject of [Module 10](../10-symmetries/README.md).

Measuring a CSCO and selecting on the outcome prepares a unique pure state; that is the operational meaning of "complete".

## 5. Uncertainty relations

### 5.1 The Schrödinger and Robertson relations

Let $\hat A$ and $\hat B$ be observables and $\lvert\psi\rangle$ a state in the domain of both and of their products. Define the deviation operators $\delta\hat A = \hat A - \langle\hat A\rangle$ and $\delta\hat B = \hat B-\langle\hat B\rangle$, and the vectors $\lvert f\rangle = \delta\hat A\lvert\psi\rangle$, $\lvert g\rangle = \delta\hat B\lvert\psi\rangle$. By (3.4), $\langle f\vert f\rangle = (\Delta A)^2$ and $\langle g\vert g\rangle = (\Delta B)^2$. The Cauchy–Schwarz inequality gives

$$
(\Delta A)^2(\Delta B)^2 \;\ge\; \lvert\langle f\vert g\rangle\rvert^2 = \lvert\langle\delta\hat A\,\delta\hat B\rangle\rvert^2 .
$$

Split the product into its Hermitian and anti-Hermitian parts, $\delta\hat A\,\delta\hat B = \tfrac12\{\delta\hat A,\delta\hat B\} + \tfrac12[\hat A,\hat B]$ (constants drop out of the commutator). The expectation value of the first part is real and that of the second is imaginary, so their squares add:

$$
(\Delta A)^2(\Delta B)^2 \;\ge\; \operatorname{Cov}(A,B)^2 + \left(\frac{1}{2i}\langle[\hat A,\hat B]\rangle\right)^2,
\qquad
\operatorname{Cov}(A,B) = \tfrac12\langle\{\hat A,\hat B\}\rangle - \langle\hat A\rangle\langle\hat B\rangle .
\tag{5.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\delta\hat A$ | deviation of $\hat A$ from its mean in the state $\lvert\psi\rangle$ | units of $A$ |
| $\operatorname{Cov}(A,B)$ | symmetrised covariance of $\hat A$ and $\hat B$ in the state $\lvert\psi\rangle$; real | units of $A$ times units of $B$ |
| $\tfrac{1}{2i}\langle[\hat A,\hat B]\rangle$ | half the expectation of the commutator divided by $i$; real | units of $A$ times units of $B$ |

This is the **Schrödinger relation** (1930). Dropping the covariance term weakens it to the **Robertson relation** (1929):

$$
\Delta A\,\Delta B \;\ge\; \tfrac12\bigl\lvert\langle[\hat A,\hat B]\rangle\bigr\rvert .
\tag{5.2}
$$

(No new symbols.) For position and momentum, $[\hat x,\hat p]=i\hbar$ gives

$$
\Delta x\,\Delta p \;\ge\; \frac{\hbar}{2} ,
\tag{5.3}
$$

independent of the state. With $p=\hbar k$ this is the bandwidth theorem $\Delta x\,\Delta k\ge\tfrac12$ for rms widths.

### 5.2 When the bounds are attained

Cauchy–Schwarz is an equality if and only if the two vectors are parallel: $\lvert g\rangle = \lambda\lvert f\rangle$ for some complex $\lambda$ (or $\lvert f\rangle = 0$). Then $\langle f\vert g\rangle = \lambda(\Delta A)^2$, so $\operatorname{Re}\lambda$ carries the covariance and $\operatorname{Im}\lambda$ the commutator. The Schrödinger relation is saturated for any $\lambda$; the Robertson relation needs in addition a purely imaginary $\lambda$, that is, zero covariance.

*Two-dimensional spaces.* Both $\lvert f\rangle$ and $\lvert g\rangle$ are orthogonal to $\lvert\psi\rangle$, because $\langle\psi\vert\delta\hat A\vert\psi\rangle=0$. If $\dim\mathcal{H}=2$ the orthogonal complement of $\lvert\psi\rangle$ is one-dimensional, so the two vectors are always parallel: **every pure state of a two-level system saturates the Schrödinger relation for every pair of observables.** Robertson's bound, by contrast, can be zero when neither uncertainty is: for a spin-½ in the state $\lvert{+x}\rangle$ with $\hat A=\sigma_y$ and $\hat B = (\sigma_x+\sigma_y)/\sqrt2$, the commutator expectation vanishes while $\Delta A\,\Delta B = 1/\sqrt2$, all of it covariance. Script 04 confirms both statements numerically.

*Position and momentum.* The condition $(\hat p - p_0)\lvert\psi\rangle = \lambda(\hat x-x_0)\lvert\psi\rangle$ is a first-order differential equation, $-i\hbar\psi' = [p_0+\lambda(x-x_0)]\psi$, with solution $\psi\propto\exp[ip_0x/\hbar + i\lambda(x-x_0)^2/2\hbar]$. It is normalisable when $\operatorname{Im}\lambda>0$. Writing $\lambda = (\hbar/2\sigma^2)(\beta+i)$:

$$
\psi(x) = \frac{1}{(2\pi\sigma^2)^{1/4}}\exp\!\left[\frac{ip_0x}{\hbar} - (1-i\beta)\frac{(x-x_0)^2}{4\sigma^2}\right] .
\tag{5.4}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $x_0$, $p_0$ | mean position $\langle\hat x\rangle$ and mean momentum $\langle\hat p\rangle$ | m, kg m/s |
| $\sigma$ | rms width of $\lvert\psi\rvert^2$, equal to $\Delta x$ | m |
| $\beta$ | chirp parameter: the local wavenumber varies linearly across the packet as $[p_0 + \hbar\beta(x-x_0)/2\sigma^2]/\hbar$ | dimensionless |

From $\langle f\vert g\rangle = \lambda\sigma^2$ and $(\Delta p)^2 = \lvert\lambda\rvert^2\sigma^2$,

$$
\Delta x = \sigma, \qquad \Delta p = \frac{\hbar}{2\sigma}\sqrt{1+\beta^2}, \qquad \operatorname{Cov}(x,p) = \frac{\hbar\beta}{2},
\qquad (\Delta x)^2(\Delta p)^2 - \operatorname{Cov}(x,p)^2 = \frac{\hbar^2}{4} .
\tag{5.5}
$$

(No new symbols.) The unchirped Gaussian ($\beta=0$) is the unique minimum of $\Delta x\,\Delta p$. The chirped Gaussians exceed $\hbar/2$ by the factor $\sqrt{1+\beta^2}$, and the excess is entirely position–momentum correlation. This is the quantum form of something you know from vibroseis: a linear sweep has a time–bandwidth product far above the Fourier limit because its instantaneous frequency is correlated with time, and correlation with the pilot removes the quadratic phase and compresses it to the limit. A free Gaussian packet evolves through exactly this family. With $\tau = 2m\sigma_0^2/\hbar$ the spreading time of Module 01 (written $t_s$ there) and $\sigma_0$ the initial width, its width is $\sigma_0\sqrt{1+t^2/\tau^2}$, its momentum spread is constant, and $\beta = t/\tau$. Dispersion chirps the packet, the Robertson product grows without limit, and the Schrödinger relation stays saturated throughout.

### 5.3 What the relations do and do not say

- **They concern preparation.** $\Delta A$ and $\Delta B$ are the spreads found when $\hat A$ is measured on one sub-ensemble and $\hat B$ on another, all prepared in the same state. No state has both spreads small. Nothing in (5.1) or (5.2) refers to measuring both quantities on one system, or to disturbance.
- **Error–disturbance statements are separate theorems.** Heisenberg's microscope argument, that measuring $x$ to accuracy $\epsilon$ disturbs $p$ by about $\hbar/\epsilon$, concerns different quantities, and its rigorous form depends on how error and disturbance are defined. Write $\epsilon$ for the error of the measurement of the first observable and $\eta$ for the disturbance it causes to the second. In Ozawa's (2003) formulation the naive product bound, $\epsilon\,\eta\ge\hbar/2$ for position and momentum or $\epsilon(A)\,\eta(B)\ge\tfrac12\lvert\langle[\hat A,\hat B]\rangle\rvert$ in general, can be violated, as experiments on neutron spin components and photon polarisations confirmed in 2012; for the state-independent definitions of Busch, Lahti and Werner (2013) a bound of Heisenberg's form holds. Both are correct mathematics about differently defined quantities.
- **Robertson's bound depends on the state** and can vanish, as shown above. State-independent statements for such cases use entropies instead of variances ([Module 15](../15-entanglement-theory/README.md)).
- **Domains matter.** Applying (5.2) to the azimuthal angle and $\hat L_z$ with "$[\hat\phi,\hat L_z]=i\hbar$" would give $\Delta\phi\,\Delta L_z\ge\hbar/2$, which is false for an eigenstate of $\hat L_z$ ($\Delta L_z=0$, $\Delta\phi$ finite). Multiplication by $\phi$ takes a periodic function out of the domain of $\hat L_z$ (section 2.3), so the derivation does not apply.

The energy–time relation is of a different kind and is treated in section 6.4, once dynamics is in place.

## 6. Time evolution

### 6.1 The evolution operator

Postulate 5 asks for a family of unitary operators with $\hat U(t_0,t_0)=\mathbb{1}$ and the composition law $\hat U(t_2,t_0) = \hat U(t_2,t_1)\hat U(t_1,t_0)$. Unitarity preserves norms and inner products, hence total probability and the distinguishability of states. For a time-independent system $\hat U$ depends only on the elapsed time and forms a one-parameter group, continuous in $t$. Stone's theorem then guarantees a unique self-adjoint generator $\hat H$:

$$
\hat U(t) = e^{-i\hat Ht/\hbar} = \sum_n e^{-iE_nt/\hbar}\,\hat P_n ,
\qquad
i\hbar\frac{d}{dt}\lvert\psi(t)\rangle = \hat H\lvert\psi(t)\rangle .
\tag{6.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\hat U(t)$ | evolution operator over an elapsed time $t$ | dimensionless |
| $E_n$, $\hat P_n$ | eigenvalues of $\hat H$ and the projectors onto their eigenspaces (written for a discrete spectrum) | J, dimensionless |

The physical input is the identification of this generator with the energy observable, with $\hbar$ converting energy to angular frequency. In an energy eigenstate only the global phase changes, so every expectation value is constant: these are the stationary states. All time dependence of observable quantities comes from relative phases between different energies, at the Bohr frequencies $(E_m-E_n)/\hbar$. The parallel with a normal-mode sum is exact, with one difference: the quantum equation is first order in time, so each mode has one frequency $E_n/\hbar$ instead of the pair $\pm\omega_n$, and the state at one instant, with no time derivative, is complete initial data.

If the Hamiltonian depends on time (a driven system), $i\hbar\,\partial_t\hat U = \hat H(t)\hat U$ still holds, but the solution is a time-ordered exponential, because $\hat H$ at different times need not commute ([Module 08](../08-time-dependent-dynamics/README.md)).

### 6.2 The Heisenberg picture

Predictions are expectation values, $\langle\psi(t)\vert\hat A\vert\psi(t)\rangle = \langle\psi(0)\vert\hat U^\dagger\hat A\hat U\vert\psi(0)\rangle$, and the time dependence can be assigned to either factor. In the Schrödinger picture states move and operators are fixed. In the Heisenberg picture the state is fixed at its initial value and operators move:

$$
\hat A_H(t) = \hat U^\dagger(t)\,\hat A\,\hat U(t),
\qquad
\frac{d\hat A_H}{dt} = \frac{i}{\hbar}[\hat H,\hat A_H] + \left(\frac{\partial\hat A}{\partial t}\right)_{\!H} .
\tag{6.2}
$$

**Symbols**

- $\hat A_H(t)$: Heisenberg-picture operator (units of $A$)
- $(\partial\hat A/\partial t)_H$: explicit time dependence of the Schrödinger-picture operator, if any, transformed to the Heisenberg picture (units of $A$ per second)

The equation of motion follows from differentiating the definition with $d\hat U/dt = -i\hat H\hat U/\hbar$. Taking its expectation value gives, in any picture,

$$
\frac{d}{dt}\langle\hat A\rangle = \frac{i}{\hbar}\langle[\hat H,\hat A]\rangle + \left\langle\frac{\partial\hat A}{\partial t}\right\rangle .
\tag{6.3}
$$

(No new symbols.) An observable with no explicit time dependence is conserved, in the sense that its whole outcome distribution is constant, if and only if it commutes with $\hat H$.

For $\hat H = \hat p^2/2m + V(\hat x)$, using $[\hat x,\hat p]=i\hbar$ and its consequence $[\hat p,V(\hat x)] = -i\hbar V'(\hat x)$:

$$
\frac{d\hat x_H}{dt} = \frac{\hat p_H}{m}, \qquad \frac{d\hat p_H}{dt} = -V'(\hat x_H)
\quad\Longrightarrow\quad
m\frac{d^2}{dt^2}\langle\hat x\rangle = -\langle V'(\hat x)\rangle .
\tag{6.4}
$$

**Symbols**

- $V(x)$: potential energy (J); $V'$ is its derivative (N)

This is Ehrenfest's theorem. The operators obey the classical equations of motion. The mean values do not quite, because $\langle V'(\hat x)\rangle\ne V'(\langle\hat x\rangle)$ unless $V$ is at most quadratic. Expanding about the mean, the difference is $\tfrac12V'''(\langle\hat x\rangle)(\Delta x)^2+\dots$, small when the packet is narrow on the scale over which the force varies. That is the condition for ray theory, and [Module 07](../07-approximation-methods/README.md) derives it systematically as the WKB approximation.

For a free particle the Heisenberg equations integrate to $\hat x_H(t) = \hat x + \hat pt/m$, so positions at different times do not commute, and (5.2) gives

$$
[\hat x_H(0),\hat x_H(t)] = \frac{i\hbar t}{m}
\quad\Longrightarrow\quad
\Delta x(0)\,\Delta x(t) \ge \frac{\hbar t}{2m} .
\tag{6.5}
$$

(No new symbols.) A free mass cannot have a sharply defined position at two times. For a 40 kg interferometer mirror and $t = 10$ ms, $\sqrt{\hbar t/m} = 1.6\times10^{-19}$ m, the scale of the standard quantum limit of gravitational-wave detectors (Problem 8). That limit assumes an uncorrelated initial state: states with the position–momentum correlations of (5.5) beat it, without violating (6.5) (Problem 8(d) and Module 17).

### 6.3 The interaction picture

When $\hat H = \hat H_0 + \hat V(t)$ with $\hat H_0$ solved, remove the known evolution from the state:

$$
\lvert\psi_I(t)\rangle = e^{i\hat H_0t/\hbar}\lvert\psi(t)\rangle,
\qquad
\hat V_I(t) = e^{i\hat H_0t/\hbar}\,\hat V(t)\,e^{-i\hat H_0t/\hbar},
\qquad
i\hbar\frac{d}{dt}\lvert\psi_I(t)\rangle = \hat V_I(t)\lvert\psi_I(t)\rangle .
\tag{6.6}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\hat H_0$ | reference Hamiltonian whose evolution is known exactly; time-independent | J |
| $\hat V(t)$ | the remainder of the Hamiltonian, possibly time-dependent | J |
| $\lvert\psi_I(t)\rangle$, $\hat V_I(t)$ | interaction-picture state and interaction | dimensionless, J |

The last equation follows by differentiating the first. Operators evolve with $\hat H_0$ as in the Heisenberg picture, and states evolve only because of $\hat V$. If $\hat V=0$ the interaction-picture state is constant. This is the quantum version of propagating in a reference model and treating the perturbation as a source of scattering: iterating (6.6) gives the Dyson series, the time-domain form of the Born series (Modules 08 and [09](../09-scattering-theory/README.md)). Section 8.5 uses the same idea, with a reference Hamiltonian chosen to rotate at a drive frequency.

| Picture | States | Operators | Natural use |
|---|---|---|---|
| Schrödinger | evolve with $\hat H$ | fixed | wave mechanics, numerical propagation |
| Heisenberg | fixed | evolve with $\hat H$ | conservation laws, classical limit, field theory |
| Interaction | evolve with $\hat V_I$ | evolve with $\hat H_0$ | perturbation theory, driven systems, scattering |

### 6.4 The energy–time relation

There is no relation $\Delta E\,\Delta t\ge\hbar/2$ of the Robertson type, because time is a parameter in this theory and not an observable. No self-adjoint "time operator" $\hat t$ with $[\hat t,\hat H]=-i\hbar$ can exist when $\hat H$ is bounded below: $e^{i\epsilon\hat t/\hbar}$ would shift energies by an arbitrary amount $\epsilon$, taking states below the ground state (Pauli's argument). Quantities such as a time of arrival can still be given probability distributions, but through the generalised measurements of Module 14, not through a self-adjoint operator conjugate to $\hat H$. What does exist is a theorem of Mandelstam and Tamm (1945). Apply (5.2) to an observable $\hat A$ without explicit time dependence and $\hat H$, and use (6.3):

$$
\Delta A\,\Delta E \;\ge\; \frac{\hbar}{2}\left\lvert\frac{d\langle\hat A\rangle}{dt}\right\rvert
\qquad\Longleftrightarrow\qquad
\tau_A\,\Delta E \ge \frac{\hbar}{2},
\quad
\tau_A = \frac{\Delta A}{\lvert d\langle\hat A\rangle/dt\rvert} .
\tag{6.7}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\Delta E$ | standard deviation of $\hat H$ in the state; constant in time for a time-independent Hamiltonian | J |
| $\tau_A$ | time for the mean of $\hat A$ to change by one standard deviation of $\hat A$, at the present rate | s |

The time here is a property of the state and the chosen observable: how long before something noticeably changes. A state of sharp energy never changes. A state that changes quickly must be spread in energy.

A sharper statement follows by choosing $\hat A = \lvert\psi(0)\rangle\langle\psi(0)\rvert$. Its mean is the survival probability $S(t) = \lvert\langle\psi(0)\vert\psi(t)\rangle\rvert^2$, and since a projector squares to itself, $(\Delta A)^2 = S(1-S)$. Then (6.7) reads $\lvert\dot S\rvert\le(2\Delta E/\hbar)\sqrt{S(1-S)}$. Substituting $S=\cos^2\vartheta$ turns this into $\lvert\dot\vartheta\rvert\le\Delta E/\hbar$, and integrating from $\vartheta(0)=0$:

$$
S(t) \;\ge\; \cos^2\!\left(\frac{\Delta E\,t}{\hbar}\right)
\quad\text{for } 0\le t\le\frac{\pi\hbar}{2\Delta E},
\qquad\text{so}\qquad
t_\perp \ge \frac{\pi\hbar}{2\Delta E} = \frac{h}{4\Delta E} .
\tag{6.8}
$$

**Symbols**

- $S(t)$: survival probability, the probability of finding the system still in its initial state at time $t$ (dimensionless)
- $t_\perp$: earliest time at which the state can be orthogonal to its initial value (s)

This is the prototype of the quantum speed limits used in quantum control. An equal superposition of two energy eigenstates saturates it (Worked example 2). At short times (6.8) and direct expansion of $e^{-i\hat Ht/\hbar}$ agree:

$$
S(t) = 1 - \frac{(\Delta E)^2t^2}{\hbar^2} + O(t^4) .
\tag{6.9}
$$

(No new symbols.) The survival probability of any state with finite $\Delta E$ starts with zero slope. Section 10 builds the quantum Zeno effect on this fact.

Two other statements often called "the energy–time uncertainty relation" are different results. The relation $\Gamma\tau=\hbar$ between the lifetime $\tau$ of a decaying state and the width $\Gamma$ of its energy distribution is a Fourier property of exponential decay (Modules 08 and 09). The folklore that a system may "borrow" energy $\Delta E$ for a time $\hbar/\Delta E$ is not a statement of the theory: energy is conserved exactly by (6.3), and the intermediate states of perturbation theory are terms in a series, not processes in time ([Module 20](../20-interacting-fields/README.md)).

### 6.5 The propagator as a Green's function, and the resolvent

The evolution operator is the Green's function of the Schrödinger equation, and the energy-domain objects built from it recur throughout the later modules. This section fixes the definitions and signs; section 8.6 works the two-level case in full, and Modules 03, 08 and 09 treat continua, decay and scattering.

Define the **retarded Green's operator**

$$
\hat G^{R}(t) = -\frac{i}{\hbar}\,\theta(t)\,\hat U(t),
\qquad
\left(i\hbar\frac{\partial}{\partial t}-\hat H\right)\hat G^{R}(t) = \delta(t)\,\mathbb{1} .
\tag{6.10}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\theta(t)$ | Heaviside step function: 0 for $t<0$, 1 for $t>0$ | dimensionless |
| $\hat G^{R}(t)$ | retarded Green's operator. Its position matrix element is $\langle x\vert\hat G^{R}(t)\vert x'\rangle = -(i/\hbar)\,\theta(t)\,K(x,t;x',0)$, where $K = \langle x\vert\hat U(t)\vert x'\rangle$ is the propagator, computed for a free particle in Module 01 | $\text{J}^{-1}\,\text{s}^{-1}$ (times $\text{m}^{-d}$ for the position matrix element in $d$ dimensions) |

The second relation follows from (6.1): the derivative of the step gives $\delta(t)\hat U(0)=\delta(t)\mathbb{1}$, and the remaining terms cancel because $\hat U$ solves the homogeneous equation. This is how the causal Green's function of the wave equation is built, with one simplification. The Schrödinger equation is first order in time, so a single condition, $\hat G^{R}=0$ for $t<0$, selects the solution; there is no separate condition on a time derivative. The **advanced** operator $\hat G^{A}(t) = +(i/\hbar)\,\theta(-t)\,\hat U(t)$ obeys the same inhomogeneous equation and vanishes for $t>0$. The two differ by a solution of the homogeneous equation, $\hat G^{R}-\hat G^{A} = -(i/\hbar)\hat U(t)$.

Now go to the energy domain. With the time dependence $e^{-iEt/\hbar}$ of the notation page the transform kernel is $e^{+iEt/\hbar}$. The integral over $t>0$ of a pure oscillation does not converge, so give $E$ a small positive imaginary part:

$$
\hat G^{R}(E) = \int_{-\infty}^{\infty}\hat G^{R}(t)\,e^{i(E+i\epsilon)t/\hbar}\,dt = \frac{1}{E-\hat H+i\epsilon} = \sum_n\frac{\hat P_n}{E-E_n+i\epsilon},
\qquad \epsilon\to0^+ .
\tag{6.11}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\hat G^{R}(E)$ | retarded Green's operator in the energy domain | $\text{J}^{-1}$ |
| $\epsilon$ | positive infinitesimal that enforces convergence, and with it causality | J |

Each term is the elementary integral $-(i/\hbar)\int_0^\infty e^{i(E-E_n+i\epsilon)t/\hbar}dt = (E-E_n+i\epsilon)^{-1}$. The result is the resolvent $\hat G(z) = (z-\hat H)^{-1}$ of Module 00 evaluated just above the real axis, at $z=E+i\epsilon$; the advanced operator is the same function at $z=E-i\epsilon$. The $i\epsilon$ is the quantum form of a device you already use. Adding a little attenuation to a medium, so that $k\to k+i0$, selects the outgoing Helmholtz Green's function, and here it does literally that. For a free particle in three dimensions, with $E = \hbar^2k^2/2m$ and $r = \lvert\mathbf x-\mathbf x'\rvert$,

$$
\langle\mathbf x\vert\hat G^{R}(E)\vert\mathbf x'\rangle = -\frac{m}{2\pi\hbar^2}\,\frac{e^{ikr}}{r} .
\tag{6.12}
$$

**Symbols**

- $k = \sqrt{2mE}/\hbar$: wavenumber at energy $E>0$ (rad/m)
- $r$: distance between source point $\mathbf x'$ and field point $\mathbf x$ (m). The matrix element has units $\text{J}^{-1}\,\text{m}^{-3}$

This is $2m/\hbar^2$ times the outgoing solution $-e^{ikr}/4\pi r$ of $(\nabla^2+k^2)g = \delta^3(\mathbf x-\mathbf x')$, as it must be, since $E-\hat H = (\hbar^2/2m)(\nabla^2+k^2)$ for a free particle. The advanced operator gives the incoming wave $e^{-ikr}/r$. A third choice, the Feynman prescription, which treats positive and negative frequencies oppositely, has no role until there are negative-frequency solutions, in relativistic field theory ([Module 19](../19-free-quantum-fields/README.md)).

**Analytic structure.** Causality in time is analyticity in energy. As a function of complex $z$ the resolvent is analytic everywhere off the spectrum of $\hat H$, which lies on the real axis. $\hat G^{R}(t)$ vanishes for $t<0$ because the inversion contour, which runs just above the real axis, can then be closed in the upper half-plane, where there are no singularities. The singularities themselves are the physics, and there are three kinds.

An isolated eigenvalue $E_n$ (a bound state) is a simple pole, with the projector $\hat P_n$ as residue.

A continuous spectrum is a branch cut along the real axis. From the identity $1/(x\pm i\epsilon) = \mathcal{P}(1/x)\mp i\pi\delta(x)$, the values just above and below the cut differ by

$$
\hat G(E+i\epsilon)-\hat G(E-i\epsilon) = -2\pi i\,\delta(E-\hat H),
\qquad
\delta(E-\hat H) = \sum_n\delta(E-E_n)\,\hat P_n .
\tag{6.13}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\mathcal{P}$ | Cauchy principal value | |
| $\delta(E-\hat H)$ | spectral density operator, written here as a sum over a discrete spectrum (an integral for a continuum); its trace is the density of states, and $\langle\mathbf x\vert\delta(E-\hat H)\vert\mathbf x\rangle$ is the local density of states | $\text{J}^{-1}$ |

A state that decays is neither a pole on the real axis nor part of the cut. It appears as a pole at $E_r-i\Gamma/2$ of the resolvent continued through the cut onto its second sheet, where $E_r$ is the energy of the resonance and $\Gamma$ its width (both in J). Closing the inversion contour around it gives the amplitude $e^{-iE_rt/\hbar}e^{-\Gamma t/2\hbar}$, hence the lifetime relation $\Gamma\tau=\hbar$ of section 6.4. This is the leaky mode, or complex eigenfrequency, of wave physics. Modules 03 and 09 locate such poles for real potentials.

Compare the elastic case of Module 00, where the mode sum $\sum_k\mathbf s_k\mathbf s_k^*/(\omega_k^2-\omega^2)$ has poles at $\pm\omega_k$ because the equation is second order in time. Here each mode contributes one pole, at $E_n$.

**Dyson's equation.** Let $\hat H = \hat H_0+\hat V$ and $\hat G_0(z) = (z-\hat H_0)^{-1}$. Multiplying the identity $(z-\hat H_0) = (z-\hat H)+\hat V$ by $\hat G_0$ on the left and $\hat G$ on the right gives

$$
\hat G(z) = \hat G_0(z)+\hat G_0(z)\,\hat V\,\hat G(z) = \hat G_0+\hat G_0\hat V\hat G_0+\hat G_0\hat V\hat G_0\hat V\hat G_0+\dots
\tag{6.14}
$$

**Symbols**

- $\hat G_0(z)$: resolvent of the reference Hamiltonian $\hat H_0$ ($\text{J}^{-1}$)
- $z$: complex energy, off the spectra of $\hat H_0$ and $\hat H$ (J)

The first form is exact. The series is its iteration, the energy-domain counterpart of iterating (6.6), and it is the Born series of scattering theory (Module 09) with $\hat G_0$ in the role of the reference-medium Green's function. It need not converge, and it cannot converge at a pole of $\hat G$ that $\hat G_0$ lacks, because every term is finite there and the sum is not: a bound state or a shifted level is not reached at any finite order. The remedy is to sum the series exactly in a subspace, which is what a self-energy does. Section 8.6 shows this in the smallest possible example.

## 7. Translations, momentum and representations

### 7.1 Momentum as the generator of translations

In Module 01 the momentum operator $-i\hbar\,\partial_x$ was read off from the de Broglie relation. Its structural origin is the symmetry of space under translation. Define the translation operator by its action on position eigenkets, $\hat T(a)\lvert x\rangle = \lvert x+a\rangle$. It preserves inner products, so it is unitary, and $\hat T(a)\hat T(b)=\hat T(a+b)$. As in section 6.1, a one-parameter unitary group has a self-adjoint generator, and **momentum is defined as that generator**:

$$
\hat T(a) = e^{-i\hat pa/\hbar},
\qquad
\hat T^\dagger(a)\,\hat x\,\hat T(a) = \hat x + a .
\tag{7.1}
$$

**Symbols**

- $\hat T(a)$: operator translating the system by a distance $a$ (dimensionless; $a$ in m)
- $\hat p$: momentum operator, the generator of translations (kg m/s)

The second relation is checked on a basis ket: $\hat x\hat T(a)\lvert x\rangle = (x+a)\lvert x+a\rangle$, and $\hat T^\dagger(a)$ moves the ket back. Expanding it to first order in $a$, $(1+i\hat pa/\hbar)\hat x(1-i\hat pa/\hbar) = \hat x + (ia/\hbar)[\hat p,\hat x]$, gives the canonical commutation relation

$$
[\hat x,\hat p] = i\hbar .
\tag{7.2}
$$

(No new symbols.) The commutator is a statement of geometry: position is what translations shift. The constant $\hbar$ converts the generator's natural unit (inverse length) to mechanical momentum and is fixed by experiment. The pattern is general. The Hamiltonian generates time translations (6.1), angular momentum generates rotations ([Module 05](../05-angular-momentum-and-spin/README.md)), and Module 10 shows that a generator is conserved exactly when the corresponding transformation is a symmetry of $\hat H$. In three dimensions $[\hat x_i,\hat p_j]=i\hbar\delta_{ij}$, and the three components of $\hat{\mathbf p}$ commute because translations do.

### 7.2 Position and momentum representations

Since $\hat T^\dagger(a)\lvert x\rangle = \lvert x-a\rangle$, the translated wavefunction is $\langle x\vert\hat T(a)\vert\psi\rangle = \psi(x-a) = e^{-a\,d/dx}\psi(x)$ by Taylor's theorem. Comparing with (7.1),

$$
\langle x\vert\hat p\vert\psi\rangle = -i\hbar\frac{d}{dx}\psi(x),
\qquad
\langle x\vert p\rangle = \frac{e^{ipx/\hbar}}{\sqrt{2\pi\hbar}},
\qquad
\langle p\vert p'\rangle = \delta(p-p') .
\tag{7.3}
$$

**Symbols**

- $\lvert p\rangle$: generalised eigenvector of $\hat p$ with eigenvalue $p$, normalised to a delta function in momentum (units $(\text{kg m/s})^{-1/2}$)

The eigenfunctions are plane waves, with the normalisation that makes the transformation between the two bases the symmetric Fourier transform of the notation page:

$$
\tilde\psi(p) = \langle p\vert\psi\rangle = \int\langle p\vert x\rangle\langle x\vert\psi\rangle\,dx = \frac{1}{\sqrt{2\pi\hbar}}\int e^{-ipx/\hbar}\psi(x)\,dx,
\qquad
\langle p\vert\hat x\vert\psi\rangle = +i\hbar\frac{d}{dp}\tilde\psi(p) .
\tag{7.4}
$$

**Symbols**

- $\tilde\psi(p)$: momentum-space wavefunction; $\lvert\tilde\psi(p)\rvert^2$ is the probability density for momentum (units $(\text{kg m/s})^{-1/2}$)

"The wavefunction" is thus one of many equivalent lists of components of the same vector, and changing representation is a change of basis. The position representation diagonalises $\hat x$, the momentum representation $\hat p$, and the energy representation $\hat H$, which makes time evolution trivial. The momentum representation is the convenient one for a free particle or a potential that is a low-order polynomial in $x$: in a uniform gravitational field $V=mg\hat x$ becomes a first-order differential operator.

The Stone–von Neumann theorem says this structure is unique: every irreducible representation of (7.2), in the exponentiated form $\hat T(a)e^{ib\hat x} = e^{-iab}e^{ib\hat x}\hat T(a)$ that avoids domain questions, is unitarily equivalent to the one above. The theorem fails for infinitely many degrees of freedom, with real consequences in field theory ([Module 19](../19-free-quantum-fields/README.md)).

## 8. The two-level system

Any system with two relevant states is governed by the same mathematics, whether the states are spin up and down, two hyperfine levels of caesium, two polarisations, two neutrino flavours or two positions of a nitrogen atom. The basis is written $\lvert 0\rangle,\lvert 1\rangle$ with $\sigma_z\lvert 0\rangle = +\lvert 0\rangle$, as on the notation page.

### 8.1 The Bloch sphere

A normalised vector in two dimensions, with the global phase used to make the first component real, is

$$
\lvert\psi\rangle = \cos\frac{\theta}{2}\lvert 0\rangle + e^{i\phi}\sin\frac{\theta}{2}\lvert 1\rangle,
\qquad
\mathbf r = \langle\psi\vert\boldsymbol\sigma\vert\psi\rangle = (\sin\theta\cos\phi,\ \sin\theta\sin\phi,\ \cos\theta),
\qquad
\lvert\psi\rangle\langle\psi\rvert = \tfrac12(\mathbb{1}+\mathbf r\cdot\boldsymbol\sigma) .
\tag{8.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\theta\in[0,\pi]$, $\phi\in[0,2\pi)$ | polar and azimuthal angles that parametrise the state | rad |
| $\boldsymbol\sigma = (\sigma_x,\sigma_y,\sigma_z)$ | vector of Pauli matrices | dimensionless |
| $\mathbf r$ | Bloch vector: the expectation value of $\boldsymbol\sigma$; a unit vector for a pure state | dimensionless |

Pure states correspond one-to-one with points of the unit sphere. The poles are $\lvert 0\rangle$ and $\lvert 1\rangle$; the points $\pm\hat{\mathbf x}$ are $(\lvert 0\rangle\pm\lvert 1\rangle)/\sqrt2$ and $\pm\hat{\mathbf y}$ are $(\lvert 0\rangle\pm i\lvert 1\rangle)/\sqrt2$. Every observable is a real combination of $\mathbb{1}$ and a spin component $\hat{\mathbf n}\cdot\boldsymbol\sigma$, whose eigenstates are the points $\pm\hat{\mathbf n}$. Using $\operatorname{Tr}\sigma_i=0$ and $\operatorname{Tr}\sigma_i\sigma_j = 2\delta_{ij}$, the overlap of two states is

$$
\lvert\langle\psi_1\vert\psi_2\rangle\rvert^2 = \operatorname{Tr}\bigl[\tfrac12(\mathbb{1}+\mathbf r_1\cdot\boldsymbol\sigma)\,\tfrac12(\mathbb{1}+\mathbf r_2\cdot\boldsymbol\sigma)\bigr] = \frac{1+\mathbf r_1\cdot\mathbf r_2}{2} = \cos^2\frac{\Theta}{2} .
\tag{8.2}
$$

**Symbols**

- $\Theta$: angle between the two Bloch vectors $\mathbf r_1$ and $\mathbf r_2$ (rad)

Orthogonal states are antipodal, not perpendicular. The half-angle is the signature of spin-½: a spin prepared along one axis and measured along an axis at angle $\Theta$ gives "up" with probability $\cos^2(\Theta/2)$. The Born rule for measuring $\hat{\mathbf n}\cdot\boldsymbol\sigma$ in a state with Bloch vector $\mathbf r$ is therefore $p(\pm1) = \tfrac12(1\pm\hat{\mathbf n}\cdot\mathbf r)$. Points inside the sphere are mixed states (Module 13).

### 8.2 The general Hamiltonian is a precession

The most general $2\times2$ Hermitian matrix has four real parameters and can be written

$$
\hat H = \begin{pmatrix} E_0 & W\\ W^* & E_1\end{pmatrix} = \bar\varepsilon\,\mathbb{1} + \frac{\hbar}{2}\,\boldsymbol\Omega\cdot\boldsymbol\sigma,
\qquad
\bar\varepsilon = \frac{E_0+E_1}{2},
\qquad
\hbar\boldsymbol\Omega = \bigl(2\operatorname{Re}W,\ -2\operatorname{Im}W,\ E_0-E_1\bigr) .
\tag{8.3}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $E_0$, $E_1$ | energies of the basis states in the absence of coupling ("diabatic" energies) | J |
| $W$ | coupling matrix element $\langle 0\vert\hat H\vert 1\rangle$; complex in general | J |
| $\bar\varepsilon$ | mean energy; contributes only a global phase | J |
| $\boldsymbol\Omega$ | precession vector; $\Omega = \lvert\boldsymbol\Omega\rvert$, $\hat{\mathbf n} = \boldsymbol\Omega/\Omega$ | rad/s |

Because $(\hat{\mathbf n}\cdot\boldsymbol\sigma)^2=\mathbb{1}$, the exponential series for the propagator sums in closed form:

$$
\hat U(t) = e^{-i\bar\varepsilon t/\hbar}\left[\cos\frac{\Omega t}{2}\,\mathbb{1} - i\sin\frac{\Omega t}{2}\,\hat{\mathbf n}\cdot\boldsymbol\sigma\right] .
\tag{8.4}
$$

(No new symbols.) The motion of the Bloch vector follows from the Heisenberg equation (6.2) and $[\sigma_j,\sigma_i] = 2i\epsilon_{jik}\sigma_k$: $d\sigma_i/dt = (i/2)\Omega_j[\sigma_j,\sigma_i] = \epsilon_{ijk}\Omega_j\sigma_k$. Taking the expectation value,

$$
\frac{d\mathbf r}{dt} = \boldsymbol\Omega\times\mathbf r .
\tag{8.5}
$$

(No new symbols.) Every two-level Hamiltonian rotates the Bloch sphere rigidly about $\hat{\mathbf n}$ at angular rate $\Omega$. For a magnetic moment $\hat{\boldsymbol\mu} = \gamma\hat{\mathbf S}$ (with $\gamma$ the gyromagnetic ratio and $\hat{\mathbf S}=\tfrac{\hbar}{2}\boldsymbol\sigma$) in a field $\mathbf B$, $\hat H = -\gamma\mathbf B\cdot\hat{\mathbf S}$ gives $\boldsymbol\Omega = -\gamma\mathbf B$, which is Larmor precession, and the correspondence between a two-level system and a classical gyroscope is exact for expectation values. What is not classical is the measurement: a spin component, when measured, yields $\pm\hbar/2$ and never a value in between.

### 8.3 Stationary states and the avoided crossing

The eigenstates of (8.3) are the two points on the rotation axis, $\pm\hat{\mathbf n}$, with energies

$$
E_\pm = \bar\varepsilon \pm \frac{\hbar\Omega}{2} = \frac{E_0+E_1}{2} \pm \frac12\sqrt{\Delta^2+4\lvert W\rvert^2},
\qquad
\Delta = E_0 - E_1,
\qquad
\tan\vartheta = \frac{2\lvert W\rvert}{\Delta} .
\tag{8.6}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $E_\pm$ | exact ("adiabatic") energy levels | J |
| $\Delta$ | difference of the uncoupled energies; often called the detuning | J |
| $\vartheta\in[0,\pi]$ | polar angle of the axis $\hat{\mathbf n}$; half of it, $\vartheta/2$, is the mixing angle | rad |

By (8.1) the upper eigenstate is $\cos(\vartheta/2)\lvert 0\rangle + e^{i\phi}\sin(\vartheta/2)\lvert 1\rangle$ with $\phi = -\arg W$. Now let a control parameter (a field, a density, a geometry) sweep $\Delta$ through zero with $W$ fixed. Without coupling the levels $E_0$ and $E_1$ would cross. With coupling they do not: the gap $E_+-E_-$ has a minimum $2\lvert W\rvert$ at $\Delta=0$, and the levels are hyperbolae with the uncoupled energies as asymptotes (figure in the Computational lab). Far from the crossing, $E_+\approx E_0+\lvert W\rvert^2/\Delta$ for $\Delta\gg\lvert W\rvert$: each level is pushed away from the other by $\lvert W\rvert^2/\Delta$, the first appearance of second-order perturbation theory (Module 07). Across the crossing the eigenstates exchange character: the upper state is mostly $\lvert 0\rangle$ for $\Delta>0$ and mostly $\lvert 1\rangle$ for $\Delta<0$, and at $\Delta=0$ both are equal-weight superpositions.

A true degeneracy requires $\boldsymbol\Omega=0$, three real conditions (two if the matrix is real symmetric). Varying one parameter will not generically satisfy them, which is the von Neumann–Wigner non-crossing rule: levels cross only if a symmetry forces $W=0$. Seismology has the same rule for the same reason. Rayleigh-wave dispersion branches of a layered model approach and veer away from each other without crossing; Love and Rayleigh branches, uncoupled in an isotropic layered model, cross freely; and rotation, by coupling spheroidal and toroidal multiplets of nearly equal frequency, turns would-be crossings into hybridised pairs.

Swept slowly through the crossing, a system stays on its branch and changes character completely; swept quickly, it jumps the gap. The Landau–Zener formula of Module 08 interpolates.

### 8.4 Rabi oscillation

Start in $\lvert 0\rangle$ and ask for the probability of finding $\lvert 1\rangle$ later. From (8.4), $\langle 1\vert\hat U(t)\vert 0\rangle = -i\sin(\Omega t/2)(n_x+in_y)$ up to a phase, and $n_x^2+n_y^2 = 4\lvert W\rvert^2/\hbar^2\Omega^2$, so

$$
P_{0\to1}(t) = \frac{4\lvert W\rvert^2}{\Delta^2+4\lvert W\rvert^2}\,\sin^2\!\left(\frac{\Omega t}{2}\right),
\qquad
\hbar\Omega = \sqrt{\Delta^2+4\lvert W\rvert^2} .
\tag{8.7}
$$

**Symbols**

- $P_{0\to1}(t)$: probability that a system prepared in $\lvert 0\rangle$ at $t=0$ is found in $\lvert 1\rangle$ at time $t$ (dimensionless)

This is the Rabi formula. On the Bloch sphere it is the height of a point circling the axis $\hat{\mathbf n}$ from the north pole. The amplitude $\sin^2\vartheta$ is 1 only when the uncoupled levels are degenerate ($\Delta=0$); the population then transfers completely in a time $\pi\hbar/2\lvert W\rvert$. Off resonance the oscillation is faster and shallower. Its frequency is the level splitting over $\hbar$: Rabi oscillation is the beat between the two stationary states, like energy sloshing between two coupled pendulums. The time-averaged transition probability, $\tfrac12\sin^2\vartheta$, is a Lorentzian in $\Delta$ of full width $4\lvert W\rvert$.

### 8.5 A resonant drive and the rotating frame

Usually the coupling is not static but an oscillating field tuned near the transition. Let $\lvert 0\rangle$ be the lower level, $E_1-E_0=\hbar\omega_0$, driven at angular frequency $\omega$:

$$
\hat H(t) = -\frac{\hbar\omega_0}{2}\sigma_z + \hbar\Omega_R\cos(\omega t)\,\sigma_x .
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\omega_0$ | transition angular frequency | rad/s |
| $\omega$ | angular frequency of the drive | rad/s |
| $\Omega_R$ | Rabi angular frequency, the drive amplitude in frequency units (for an electric-dipole transition, dipole matrix element times field amplitude over $\hbar$) | rad/s |

Go to the interaction picture (6.6) with the reference Hamiltonian $-(\hbar\omega/2)\sigma_z$, which rotates at the drive frequency rather than the transition frequency: $\lvert\tilde\psi\rangle = e^{-i\omega t\sigma_z/2}\lvert\psi\rangle$. Using $e^{-i\omega t\sigma_z/2}\,\sigma_x\,e^{i\omega t\sigma_z/2} = \sigma_x\cos\omega t+\sigma_y\sin\omega t$, the transformed Hamiltonian is

$$
\hat{\tilde H} = \frac{\hbar}{2}\bigl(\delta\,\sigma_z + \Omega_R\,\sigma_x\bigr) + \frac{\hbar\Omega_R}{2}\bigl(\sigma_x\cos2\omega t + \sigma_y\sin2\omega t\bigr),
\qquad
\delta = \omega-\omega_0 .
\tag{8.8}
$$

**Symbols**

- $\delta$: detuning of the drive from the transition (rad/s)
- $\hat{\tilde H}$: Hamiltonian in the frame rotating at the drive frequency (J)

A linearly oscillating drive is the sum of two counter-rotating ones. In the rotating frame one of them stands still and the other rotates at $2\omega$. When $\Omega_R,\lvert\delta\rvert\ll\omega$ the fast term averages out, shifting the resonance by a relative amount of order $(\Omega_R/\omega_0)^2$ (the Bloch–Siegert shift; Problem 12). Dropping it is the **rotating-wave approximation**. What remains is a static two-level problem with $\boldsymbol\Omega = (\Omega_R,0,\delta)$, already solved. Since the transformation is diagonal in the $\lvert 0\rangle,\lvert 1\rangle$ basis it does not change populations, and (8.7) becomes

$$
P_{0\to1}(t) = \frac{\Omega_R^2}{\Omega_R^2+\delta^2}\,\sin^2\!\left(\frac{\sqrt{\Omega_R^2+\delta^2}\;t}{2}\right) .
\tag{8.9}
$$

(No new symbols.) On resonance a pulse with $\Omega_Rt=\pi$ (a "$\pi$ pulse") inverts the population, and one with $\Omega_Rt=\pi/2$ takes a pole to the equator, creating an equal superposition. These are the elementary operations of magnetic resonance (Module 05), atomic clocks (Module 08) and single-qubit gates ([Module 16](../16-quantum-computation/README.md)). Script 01 integrates the full $\hat H(t)$ and shows how small the neglected term is.

### 8.6 The two-level resolvent: Dyson's equation in miniature

The two-level problem can be solved a third way, through the resolvent of section 6.5, and doing so introduces the self-energy in a setting where nothing is hidden. Split (8.3) as $\hat H_0 = \operatorname{diag}(E_0,E_1)$ plus the off-diagonal coupling $\hat V$ with $\langle 0\vert\hat V\vert 1\rangle = W$. Then $\hat G_0$ is diagonal with elements $(z-E_0)^{-1}$ and $(z-E_1)^{-1}$, and the $00$ and $10$ matrix elements of Dyson's equation (6.14) read $G_{00} = (z-E_0)^{-1}\bigl[1+W\,G_{10}\bigr]$ and $G_{10} = (z-E_1)^{-1}W^*G_{00}$. Eliminating $G_{10}$,

$$
G_{00}(z) = \frac{1}{z-E_0-\Sigma(z)},
\qquad
\Sigma(z) = \frac{\lvert W\rvert^2}{z-E_1} .
\tag{8.10}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $G_{00}(z)$, $G_{10}(z)$ | matrix elements $\langle 0\vert(z-\hat H)^{-1}\vert 0\rangle$ and $\langle 1\vert(z-\hat H)^{-1}\vert 0\rangle$ of the resolvent | $\text{J}^{-1}$ |
| $\Sigma(z)$ | self-energy of level 0: the sum of all excursions $0\to1\to0$, which is the whole geometric series of (6.14) | J |

Three things can be read off.

*Poles.* $G_{00}$ is singular where $(z-E_0)(z-E_1) = \lvert W\rvert^2$, whose roots are the exact levels $E_\pm$ of (8.6). The unperturbed pole at $E_0$ is gone. No finite number of terms of the series (6.14) could have moved it, since every term has poles only at $E_0$ and $E_1$; summing the series did. For $G_{00}$ the series is geometric, with ratio $\lvert W\rvert^2/(z-E_0)(z-E_1)$, so it converges only where $\lvert z-E_0\rvert\,\lvert z-E_1\rvert>\lvert W\rvert^2$, that is, at energies far from both levels. At the exact levels $E_\pm$ the ratio is exactly 1.

*Residues.* Partial fractions give

$$
G_{00}(z) = \frac{\cos^2(\vartheta/2)}{z-E_+}+\frac{\sin^2(\vartheta/2)}{z-E_-} .
\tag{8.11}
$$

(No new symbols; $\vartheta$ is the angle of (8.6).) The residue at $E_+$ is $(E_+-E_1)/(E_+-E_-) = \tfrac12(1+\Delta/\hbar\Omega) = \cos^2(\vartheta/2)$, and the two residues sum to one. This is the spectral representation (6.11), with the weights $\lvert\langle 0\vert\pm\rangle\rvert^2$ of the two eigenstates. Inverting the transform, the survival amplitude is $\langle 0\vert\hat U(t)\vert 0\rangle = \cos^2(\vartheta/2)\,e^{-iE_+t/\hbar}+\sin^2(\vartheta/2)\,e^{-iE_-t/\hbar}$, whose squared modulus is $1-\sin^2\vartheta\,\sin^2(\Omega t/2)$: the Rabi formula (8.7) again.

*Level shift.* Far from the crossing the pole near $E_0$ sits at $z\approx E_0+\Sigma(E_0) = E_0+\lvert W\rvert^2/\Delta$, the level repulsion of section 8.3. A real self-energy shifts a level.

The construction generalises at once. If level 0 is coupled to many levels $E_k$ with matrix elements $W_k$ (dimensions J), the same elimination gives $\Sigma(z) = \sum_k\lvert W_k\rvert^2/(z-E_k)$. When the $E_k$ form a continuum this function has a branch cut, and by the identity used for (6.13) its value just above the cut is complex, $\Sigma(E+i\epsilon) = \delta E(E)-\tfrac{i}{2}\Gamma(E)$ with $\Gamma(E) = 2\pi\sum_k\lvert W_k\rvert^2\delta(E-E_k)$ and $\delta E$ the principal-value sum (both in J). The pole of $G_{00}$ then moves off the real axis to approximately $E_0+\delta E-i\Gamma/2$, on the second sheet, and the survival probability decays as $e^{-\Gamma t/\hbar}$. That expression for $\Gamma$ is Fermi's golden rule ([Module 08](../08-time-dependent-dynamics/README.md)). Level repulsion and exponential decay are the real and imaginary parts of one function. The first is what a single discrete partner does, the second what a continuum of partners does, and the exactly exponential law is itself an approximation that fails at the very short times on which the Zeno effect of section 10 relies. Script 01 checks (8.10) and (8.11) against a direct matrix inverse, and sums the Born series at one point where it converges and one where it does not.

## 9. Sequential measurements

### 9.1 Stern–Gerlach chains

A Stern–Gerlach magnet has a field gradient that exerts a force proportional to one component of an atom's magnetic moment. For a spin-½ atom such as silver, a beam entering a magnet with gradient along $\hat{\mathbf n}$ splits into exactly two beams, never a continuum: the device measures $\hat{\mathbf n}\cdot\boldsymbol\sigma$, and blocking one output prepares an eigenstate. Three experiments in sequence contain most of this module.

1. *z, then z.* Select the $+z$ beam and pass it through a second $z$ magnet. All atoms emerge in the $+z$ port. Measurement is repeatable (3.2).
2. *z, then x.* Pass the $+z$ beam through an $x$ magnet. Half emerge in each port, by (8.2) with $\Theta=\pi/2$. A state of definite $S_z$ has maximally uncertain $S_x$: $\sigma_z$ and $\sigma_x$ do not commute.
3. *z, then x, then z.* Select $+x$ from the second magnet and measure $z$ again. Half the atoms emerge in the $-z$ port, although every atom entering the second magnet had been selected for $+z$. The $x$ measurement did not sort the atoms by a further property while leaving $S_z$ alone. It left each of them in $\lvert{+x}\rangle = (\lvert{+z}\rangle+\lvert{-z}\rangle)/\sqrt2$, a state with no memory of the earlier result.

In operator terms the fraction reaching $-z$ in experiment 3 is $\lVert\hat P_{-z}\hat P_{+x}\hat P_{+z}\lvert\psi\rangle\rVert^2$, nonzero because $\hat P_{+x}$ does not commute with the $z$ projectors, even though $\hat P_{-z}\hat P_{+z}=0$. Inserting a filter opened a channel that was closed without it.

One qualification. The middle magnet performs a measurement only if its two beams are distinguishable afterwards: one blocked, or each leaving a record. If both beams are recombined coherently with no record, the magnet has applied a unitary change of basis and its inverse, the state $\lvert{+z}\rangle$ is restored, and no atom reaches $-z$. Equation (3.3) is exactly the difference between these cases. Script 03 follows individual atoms through the chain.

### 9.2 Polarisation analogues

The polarisation of a photon is a two-level system with basis $\lvert H\rangle,\lvert V\rangle$ (horizontal and vertical linear polarisation), and its Bloch sphere is the Poincaré sphere of classical optics, the Bloch vector being the normalised Stokes vector. Linear polarisation at angle $\alpha$ to the horizontal is $\cos\alpha\lvert H\rangle+\sin\alpha\lvert V\rangle$, which by (8.1) has $\theta=2\alpha$ and $\phi=0$: the linear polarisations fill the great circle $r_y=0$, and orthogonal ones are $90°$ apart in space but $180°$ apart on the sphere. The circular polarisations are the points $\pm\hat{\mathbf y}$. (The conventional Poincaré sphere puts them at the poles; it is the same sphere with the axes relabelled.) An ideal polariser is a projector, and (8.2) with $\Theta=2\alpha$ is Malus's law, $\cos^2\alpha$. A calcite beam displacer, which separates the two polarisations without absorbing either, is the optical Stern–Gerlach magnet; a wave plate is a rotation of the sphere.

The three experiments translate directly. Crossed polarisers transmit nothing. A third polariser at $45°$ between them transmits $\cos^2 45°\times\cos^2 45° = 1/4$ of the light that passed the first. With $N$ polarisers stepping the axis from $0$ to $90°$ in equal increments the transmission is $\cos^{2N}(\pi/2N)$, which tends to 1 as $N$ grows: a dense sequence of measurements drags the state along with it, which is the next section in different clothes.

Classical wave optics predicts all these intensities, with the mathematics of a shear wave crossing a stack of anisotropic layers. What is quantum is that light arrives in single detection events: each photon is transmitted whole or absorbed, with the classical intensity ratio as the probability, and a transmitted photon has the polarisation of the polariser's axis whatever it had before. For spin-½ there is no classical wave theory to fall back on.

## 10. The quantum Zeno effect

Prepare a system in $\lvert\psi_0\rangle$, let it evolve for a time $t$, and interrupt the evolution with $N$ equally spaced ideal measurements of the projector $\lvert\psi_0\rangle\langle\psi_0\rvert$ ("is the system still in its initial state?"). Each "yes" resets the state to $\lvert\psi_0\rangle$ by (3.2). The probability of $N$ consecutive "yes" results is the product of $N$ survival probabilities for the interval $t/N$, and by (6.9)

$$
S_N(t) = \bigl[S(t/N)\bigr]^N \approx \left[1-\frac{(\Delta E)^2t^2}{\hbar^2N^2}\right]^N \approx \exp\!\left[-\frac{(\Delta E)^2t^2}{\hbar^2N}\right] \xrightarrow[N\to\infty]{} 1 .
\tag{10.1}
$$

**Symbols**

- $S_N(t)$: probability that all $N$ measurements during the time $t$ find the system in its initial state (dimensionless)
- $\Delta E$: energy uncertainty of the initial state $\lvert\psi_0\rangle$ (J)

Frequent observation freezes the evolution (Misra and Sudarshan 1977). The mechanism is the quadratic onset (6.9): amplitude leaks out of $\lvert\psi_0\rangle$ linearly in time, probability quadratically, and each measurement discards the leaked amplitude before it has grown.

For a resonantly driven two-level system the result is exact and elementary on the Bloch sphere. Start at the north pole with $\boldsymbol\Omega = \Omega_R\hat{\mathbf x}$ and apply a $\pi$ pulse of duration $T=\pi/\Omega_R$, interrupted by $n$ equally spaced measurements of $\sigma_z$, the last at the end. Between measurements the vector rotates through the angle $\pi/n$, so $r_z\to r_z\cos(\pi/n)$. A measurement leaves each system at one pole or the other with probabilities $\tfrac12(1\pm r_z)$, so the ensemble-averaged Bloch vector keeps its $z$ component and loses its transverse components. Because (8.5) is linear the average can be propagated in place of the individual systems. After $n$ steps $r_z = \cos^n(\pi/n)$, and

$$
P_1(n) = \frac12\left[1-\cos^n\!\left(\frac{\pi}{n}\right)\right] \;\approx\; \frac{\pi^2}{4n} \quad (n\gg1) .
\tag{10.2}
$$

**Symbols**

- $P_1(n)$: probability of finding the system in the other level, $\lvert 1\rangle$, at the end of a $\pi$ pulse interrupted by $n$ measurements (dimensionless)

Worked example 3 compares this with experiment.

Three caveats. First, the effect needs the quadratic regime. For a strictly exponential law, $S=e^{-\Gamma t}$ gives $S_N=e^{-\Gamma t}$ for every $N$. Decay into a continuum is not exactly exponential at very short times, but for an atom or nucleus the quadratic window is far shorter than any practical measurement interval, which is why radioactive samples are indifferent to being watched. Second, measurements repeated on a timescale where the decay is faster than its long-time rate accelerate it (the anti-Zeno effect); both regimes were observed for cold atoms tunnelling out of an accelerated optical lattice by Fischer, Gutiérrez-Medina and Raizen (2001). Third, no observer is needed. Any interaction that correlates the two levels with distinguishable states of something else (scattered photons, in the experiment below) removes the transverse components of the Bloch vector. Whether one calls that collapse or dephasing by entanglement is the interpretive question of Modules 14 and 29; the prediction (10.2) is the same either way.

## Worked examples

### Worked example 1: neutrino oscillations at T2K, KamLAND and JUNO

**Setup.** Neutrinos are produced and detected by the weak interaction in flavour states (electron, muon, tau), which are not the states of definite mass. Restricting to two flavours $\alpha,\beta$ and two mass states,

$$
\lvert\nu_\alpha\rangle = \cos\theta\lvert\nu_1\rangle+\sin\theta\lvert\nu_2\rangle,
\qquad
\lvert\nu_\beta\rangle = -\sin\theta\lvert\nu_1\rangle+\cos\theta\lvert\nu_2\rangle .
\tag{W1.1}
$$

**Symbols**

- $\lvert\nu_1\rangle,\lvert\nu_2\rangle$: states of definite mass $m_1,m_2$ (kg); energy eigenstates in vacuum
- $\theta$: mixing angle (rad)

A neutrino of momentum $p\gg m_ic$ has $E_i = \sqrt{p^2c^2+m_i^2c^4}\approx pc+m_i^2c^4/2E$, with $E\approx pc$. The Hamiltonian is diagonal in the mass basis. Rotating it into the flavour basis with (W1.1):

$$
\hat H = \left(pc+\frac{(m_1^2+m_2^2)c^4}{4E}\right)\mathbb{1} + \frac{\Delta m^2c^4}{4E}\begin{pmatrix}-\cos2\theta & \sin2\theta\\ \sin2\theta & \cos2\theta\end{pmatrix},
\qquad
\Delta m^2 = m_2^2-m_1^2 .
\tag{W1.2}
$$

**Symbols**

- $E$: neutrino energy (J; quoted in MeV or GeV)
- $\Delta m^2$: difference of squared masses (kg²). Experiments quote $\Delta m^2c^4$ in eV² and call it $\Delta m^2$

This has the form (8.3) with $\hbar\Omega = \Delta m^2c^4/2E$ and a precession axis tilted by $2\theta$ from the flavour axis. The Rabi formula (8.7), with $t=L/c$ for a baseline $L$, gives

$$
P(\nu_\alpha\to\nu_\beta) = \sin^22\theta\,\sin^2\!\left(\frac{\Delta m^2c^4L}{4\hbar cE}\right) = \sin^22\theta\,\sin^2\!\left(1.267\,\frac{\Delta m^2[\text{eV}^2]\,L[\text{km}]}{E[\text{GeV}]}\right) .
\tag{W1.3}
$$

**Symbols**

- $L$: distance from source to detector (m; km in the numerical form)
- $1.267$: the numerical value of $1/4\hbar c$ in GeV/(eV² km); computed in script 02

Flavour oscillation is Rabi oscillation with a static "coupling" that is nothing but the misalignment of two bases. The oscillation length is $L_{\rm osc} = 4\pi\hbar cE/\Delta m^2c^4 = 2.48\ \text{km}\times E[\text{GeV}]/\Delta m^2[\text{eV}^2]$.

**Numbers.** Three flavours have two independent splittings. The NuFIT 6.0 global fit (2024; best fit for normal ordering, in the variant that includes the Super-Kamiokande atmospheric data) gives $\Delta m^2_{21} = 7.49\times10^{-5}$ eV², $\Delta m^2_{31} = 2.513\times10^{-3}$ eV², $\sin^2\theta_{12}=0.308$, $\sin^2\theta_{13}=0.02215$ and $\sin^2\theta_{23}=0.470$. The octant of $\theta_{23}$ is not settled: the variant of the same fit without those data prefers $\sin^2\theta_{23}=0.561$, with $\Delta m^2_{31} = 2.534\times10^{-3}$ eV². The mass ordering is likewise not established as of 2026; global fits show at most a mild preference for normal ordering. Because the splittings differ by a factor of 34 and $\theta_{13}$ is small, each experiment below is dominated by one frequency, and the two-state formula applies with effective parameters.

*(a) T2K.* Muon neutrinos from J-PARC are detected at Super-Kamiokande, $L=295$ km, with a spectrum peaked near $E=0.6$ GeV. The relevant parameters are $\Delta m^2_{32} = 2.438\times10^{-3}$ eV² and an effective $\sin^22\theta = 0.993$. The phase is $1.267\times2.438\times10^{-3}\times295/0.6 = 1.52$ rad, close to $\pi/2$, and the survival probability is $1-0.993\sin^2(1.52)\approx0.01$: at the peak energy the muon neutrinos have almost all become tau neutrinos. The baseline and energy were chosen for this ($L_{\rm osc}/2 = 305$ km at 0.6 GeV). The energy splitting being resolved is $\hbar\Omega = \Delta m^2c^4/2E = 2.0\times10^{-12}$ eV, measured interferometrically over a flight time of 0.98 ms.

*(b) KamLAND.* Electron antineutrinos from Japanese power reactors at a flux-weighted mean distance of about 180 km, $E\approx4$ MeV. Now $\Delta m^2_{21}$ governs, with $\sin^22\theta_{12} = 0.853$: the phase is $1.267\times7.49\times10^{-5}\times1.8\times10^{5}/4 = 4.27$ rad, beyond the first recurrence at $\pi$, and including the small $\theta_{13}$ factor $\cos^4\theta_{13}=0.956$ the survival probability is $0.956\,[1-0.853\sin^2(4.27)] = 0.29$. Across the reactor spectrum the phase varies enough that KamLAND (2008) saw the survival probability fall, rise and fall again as a function of $L/E$.

*(c) JUNO.* $L=52.5$ km from two reactor complexes. At 3 MeV the $\Delta m^2_{21}$ phase is 1.66 rad, so the detector sits at the first oscillation maximum, where the survival probability drops to 0.15. Its first result (arXiv 2511.14593, 59.1 days of data) gave $\sin^2\theta_{12}=0.3092\pm0.0087$ and $\Delta m^2_{21}=(7.50\pm0.12)\times10^{-5}$ eV².

**Check and caveats.** The phase $\Delta m^2c^4L/\hbar cE$ is dimensionless, (J²)(m)/(J m)(J). There is no oscillation if $\theta=0$ or $\Delta m^2=0$, and for $L\gg L_{\rm osc}$ with finite energy resolution the second factor averages to $\tfrac12$ (script 02). Assigning both mass components the same momentum is a shortcut; a wave-packet treatment gives the same phase and adds the coherence condition that source and detector be localised to much better than $L_{\rm osc}$, so that neither can tell which mass state was emitted. Matter effects are in Applications and the three-flavour theory in [Module 24](../24-standard-model/README.md).

### Worked example 2: the ammonia maser

**Setup.** In NH₃ the nitrogen atom can sit on either side of the plane of the three hydrogens. Call these states $\lvert L\rangle$ and $\lvert R\rangle$. They have equal energy $E_0$ by symmetry and are connected by tunnelling through the barrier at the planar configuration, with matrix element $-A$:

$$
\hat H = \begin{pmatrix}E_0+\mu\mathcal{E} & -A\\ -A & E_0-\mu\mathcal{E}\end{pmatrix}
\quad\text{in the basis } (\lvert L\rangle,\lvert R\rangle),
\qquad
E_\pm = E_0\pm\sqrt{A^2+\mu^2\mathcal{E}^2} .
\tag{W2.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $A>0$ | tunnelling matrix element; the zero-field splitting is $2A$ | J |
| $\mu$ | electric dipole moment of the molecule, which reverses between $\lvert L\rangle$ and $\lvert R\rangle$; $\mu = 1.47$ D $=4.90\times10^{-30}$ C m | C m |
| $\mathcal{E}$ | static electric field component along the molecular axis | V/m |

**(a) Zero field.** The eigenstates are $\lvert S\rangle = (\lvert L\rangle+\lvert R\rangle)/\sqrt2$ at $E_0-A$ and $\lvert A\rangle = (\lvert L\rangle-\lvert R\rangle)/\sqrt2$ at $E_0+A$. The transition between them for the rotational state $J=K=3$ is at $\nu = 23.870$ GHz (wavelength 1.26 cm), so $2A = h\nu = 1.582\times10^{-23}$ J $= 98.7$ µeV. Neither eigenstate has a dipole moment. A molecule prepared in $\lvert L\rangle$ is not stationary: by (8.7) with $\Delta=0$ it is found in $\lvert R\rangle$ with probability $\sin^2(At/\hbar)$, inverting completely after $t = \pi\hbar/2A = 1/2\nu = 20.9$ ps. This saturates the Mandelstam–Tamm bound (6.8), since $\Delta E = A$ for $\lvert L\rangle$.

**(b) State selection.** At 300 K, $k_BT = 25.9$ meV is 262 times the splitting, so the thermal populations $N_\pm$ of the two levels are nearly equal: $(N_--N_+)/(N_-+N_+) = \tanh(h\nu/2k_BT) = 0.19$ per cent. A thermal gas therefore absorbs at 23.87 GHz, weakly, and cannot amplify. The maser sorts the molecules. In a field the levels (W2.1) form an avoided crossing in the variable $\mu\mathcal{E}$ (figure in the Computational lab). The upper level rises with $\lvert\mathcal{E}\rvert$ and the lower falls, so in an inhomogeneous field the force $-\nabla E_\pm = \mp\mu^2\mathcal{E}\,\nabla\mathcal{E}/\sqrt{A^2+\mu^2\mathcal{E}^2}$ pushes upper-state molecules toward weak field and lower-state molecules toward strong field. A quadrupole electrode structure has zero field on its axis, so it focuses the upper state and expels the lower. At $\mathcal{E} = 10^6$ V/m, $\mu\mathcal{E} = 30.6$ µeV $=0.62A$, and the upper level is raised by $\sqrt{A^2+\mu^2\mathcal{E}^2}-A = 8.7$ µeV.

**(c) Stimulated emission.** The upper-state beam enters a cavity resonant at $\nu$. An oscillating field $\mathcal{E}_0\cos\omega t$ couples $\lvert S\rangle$ and $\lvert A\rangle$, because the dipole operator $\mu\sigma_z$ of the $L,R$ basis is off-diagonal in the energy basis, with Rabi frequency $\Omega_R = \mu\mathcal{E}_0/\hbar$. By (8.9) on resonance a molecule emits its quantum with probability $\sin^2(\Omega_RT/2)$ during its transit time $T$. For a 10 cm cavity and the mean thermal speed at 300 K, 611 m/s, $T = 0.164$ ms, and complete transfer ($\Omega_RT=\pi$) needs only $\mathcal{E}_0 = \pi\hbar/\mu T = 0.41$ V/m. The transit time also sets the linewidth, of order $1/T\approx6$ kHz, a fractional width of $3\times10^{-7}$.

**Caveats.** For a rotating molecule the effective dipole is the projection of $\mu$ on the field averaged over the rotation, $\mu MK/J(J+1)$ with $M$ the component of $J$ along the field, so the couplings in (b) and (c) are reduced by a factor of at most $3/4$ for $J=K=3$. The device was built by Gordon, Zeiger and Townes (1954).

### Worked example 3: the quantum Zeno experiment of Itano et al. (1990)

**Setup.** About 5000 ⁹Be⁺ ions in a Penning trap at $B\approx0.8194$ T. Levels 1 and 2 are two ground-state hyperfine sublevels separated by 320.7 MHz. A resonant radio-frequency field drives a $\pi$ pulse lasting $T=256$ ms, so $\Omega_R = \pi/T = 12.3$ rad/s. Measurement is by 2.4 ms pulses of 313 nm laser light resonant between level 1 and a short-lived optical level that decays only back to level 1: an ion in level 1 scatters photons (about 72 per pulse), an ion in level 2 scatters none. Either way the levels become correlated with the radiation field, which is a measurement of $\sigma_z$ whether or not the photons are collected.

**Calculation.** With $n$ pulses equally spaced through the $\pi$ pulse, (10.2) gives the transition probability. The energy uncertainty of level 1 under the rotating-frame Hamiltonian $\tfrac12\hbar\Omega_R\sigma_x$ is $\Delta E = \hbar\Omega_R/2 = 4.0\times10^{-15}$ eV, and the survival probability over one interval $T/n$ is $\cos^2(\pi/2n)\approx1-(\Delta E\,T/n\hbar)^2$, in agreement with (6.9).

| $n$ | interval $T/n$ (ms) | $\tfrac12[1-\cos^n(\pi/n)]$ | prediction with finite pulses (Itano et al.) | observed $1\to2$ |
|---|---|---|---|---|
| 1 | 256 | 1.0000 | 0.995 | 0.995 |
| 2 | 128 | 0.5000 | 0.497 | 0.500 |
| 4 | 64 | 0.3750 | 0.351 | 0.335 |
| 8 | 32 | 0.2346 | 0.201 | 0.194 |
| 16 | 16 | 0.1334 | 0.095 | 0.103 |
| 32 | 8 | 0.0716 | 0.034 | 0.013 |
| 64 | 4 | 0.0371 | 0.006 | −0.006 |

The last two columns are from Table I of the paper; the stated uncertainty of the observations is about 0.02 (probabilities are inferred from photon counts, so a fluctuation can give a slightly negative value). The measured probabilities fall with $n$ as predicted.

**The correction is itself a Zeno effect.** For large $n$ the paper's prediction lies well below (10.2), mostly because the measurement pulses are not instantaneous: at $n=64$ they occupy $64\times2.4 = 154$ ms of the 256 ms. While a pulse is on, the ion scatters photons at a rate some two thousand times $\Omega_R$, and the rotation is frozen by continuous measurement. If the Bloch vector rotates only between pulses, the angle per interval is $(\pi/n)(1-n\tau_p/T)$ with $\tau_p=2.4$ ms, and (10.2) becomes $\tfrac12[1-\cos^{64}(0.4\pi/64)] = 0.006$ for $n=64$, as in the table. The paper's calculation makes the same assumption, that the coherence is destroyed too quickly during a pulse for the radio-frequency field to act, and in addition includes slow optical pumping by the 313 nm light and the measured Rabi frequency, which differed from $\pi/T$ by less than 3 per cent. The authors also note that the shortened driving time alone cannot explain the data: at $n=16$ the pulses fill only 15 per cent of $T$, yet the transition probability is down by about 90 per cent. Problem 13 models continuous measurement.

## Applications

**Neutrino oscillation experiments.** Configurations computed in script 02, with the NuFIT 6.0 parameters:

| Experiment | Source and channel | $L$ | Typical $E$ | Governing $\Delta m^2$ | Phase (rad) |
|---|---|---|---|---|---|
| T2K (Japan) | accelerator $\nu_\mu$ | 295 km | 0.6 GeV | $\Delta m^2_{32}$ | 1.52 |
| NOvA (USA) | accelerator $\nu_\mu$ | 810 km | 2 GeV | $\Delta m^2_{32}$ | 1.25 |
| DUNE (USA; under construction as of 2026) | accelerator $\nu_\mu$ | 1300 km | 2.5 GeV | $\Delta m^2_{32}$ | 1.61 |
| Daya Bay (China), far hall | reactor $\bar\nu_e$ | 1.65 km | 4 MeV | $\Delta m^2_{31}$ | 1.31 |
| KamLAND (Japan) | reactor $\bar\nu_e$ | 180 km | 4 MeV | $\Delta m^2_{21}$ | 4.27 |
| JUNO (China) | reactor $\bar\nu_e$ | 52.5 km | 3 MeV | $\Delta m^2_{21}$ | 1.66 |

All but KamLAND were sited near the first oscillation maximum, phase $\pi/2$. Daya Bay's result from its complete data set (2023; 3158 days, neutron capture on gadolinium) is $\sin^22\theta_{13} = 0.0851\pm0.0024$.

**Matter effects and the Earth.** Electron neutrinos in matter acquire an extra energy $V=\sqrt2\,G_Fn_e$ from forward scattering on electrons (Wolfenstein 1978), numerically $7.63\times10^{-14}\ \text{eV}\times\rho[\text{g/cm}^3]\times Y_e$, where $n_e$ is the electron number density, $G_F$ the Fermi constant, $\rho$ the mass density and $Y_e$ the number of electrons per nucleon. Adding $V$ to the $\nu_e$ diagonal element of (W1.2) makes the uncoupled levels cross when $2EV = \Delta m^2c^4\cos2\theta$, and the coupling turns this into an avoided crossing with maximal mixing at the resonance (Mikheyev and Smirnov 1985). For the $\theta_{13}$ sector the resonance energies are 11 GeV in the crust ($\rho=2.8$), 7 GeV in the mantle (4.5) and 3 GeV in the outer core (11), which is why atmospheric neutrinos crossing the Earth at a few GeV are sensitive to the mass ordering: the resonance occurs for neutrinos if $\Delta m^2_{31}>0$ and for antineutrinos if it is negative. The same physics, with the solar density sweeping the levels slowly through the crossing, explains the energy dependence of the solar neutrino deficit. Using the effect in reverse, as "oscillation tomography" of the electron density (and hence of the ratio of protons to nucleons, which seismology does not see), has been proposed, and sensitivity studies exist for KM3NeT/ORCA, IceCube and Hyper-Kamiokande. As of 2026 these are forecasts and simulation studies; no measurement of core or mantle properties competitive with seismology has been published.

**Neutral mesons.** The strong interaction produces neutral kaons as $K^0$ or $\bar K^0$; the weak interaction mixes them, and the states of definite mass and lifetime, $K_S$ and $K_L$, are (neglecting CP violation) their equal superpositions. A kaon born as $K^0$ oscillates into $\bar K^0$ at the angular frequency $\Delta m\,c^2/\hbar = 0.5293\times10^{10}\ \text{s}^{-1}$: a mass difference of $3.5\times10^{-6}$ eV on a rest energy of 498 MeV, seven parts in $10^{15}$, measured by interference. Both states decay, so the two-state evolution is not unitary. Problem 11 works this out, including the regeneration of $K_S$ from a $K_L$ beam, which is the Stern–Gerlach chain of section 9.1 performed with mesons.

**Magnetometers.** The proton-precession magnetometer measures the Larmor frequency of (8.5) directly: $\gamma_p/2\pi = 42.577$ MHz/T, so the Earth's field of 25 to 65 µT gives 1.06 to 2.77 kHz and 1 nT corresponds to 0.043 Hz. Overhauser and optically pumped magnetometers rest on the same precession (Modules 05 and 17), as do NMR logging tools and surface NMR soundings for groundwater.

**Frequency standards.** The SI second is defined by the two-level hyperfine transition of ¹³³Cs at exactly 9 192 631 770 Hz, interrogated with the $\pi/2$ pulses of section 8.5. The hydrogen maser (1.420 405 752 GHz) is a descendant of Worked example 2 with magnetic instead of electric state selection, and is the station clock of very-long-baseline interferometry, which underpins the celestial and terrestrial reference frames.


## Computational lab

Run each script from the repository root, for example `.venv/bin/python modules/02-formalism/code/01_two_level_bloch.py`. Each asserts its results against analytic values and writes its figures to `figures/`.

**`01_two_level_bloch.py`** computes the precessing Bloch vector three ways (matrix exponential, QuTiP, Rodrigues' rotation formula) to check (8.5); verifies the Rabi formula (8.7); diagonalises the ammonia Hamiltonian (W2.1) against the field, checking eigenvalues and eigenvector weights against (8.6); checks the two-level resolvent (8.10) and (8.11) against a direct matrix inverse, and sums sixty terms of the Born series (6.14) inside and outside its region of convergence; and integrates the driven Hamiltonian of section 8.5 without the rotating-wave approximation.

![Bloch-sphere precession, Rabi oscillation and the rotating-wave approximation](figures/bloch_rabi.png)

In panel (a) each trajectory is a circle about its own axis $\boldsymbol\Omega$; only the resonant one reaches the south pole. In panel (c) the exact curves are indistinguishable from the rotating-wave result at the scale of the plot. The inset shows their difference on resonance: a ripple at twice the drive frequency (100 ripples per Rabi period here) with amplitude $\Omega_R/4\omega_0 = 0.005$ in the population, for $\Omega_R/\omega_0 = 0.02$. That is the counter-rotating term of (8.8). The script asserts both the amplitude and its first-order scaling with $\Omega_R/\omega_0$.

![Avoided crossing of the ammonia inversion doublet in a static electric field](figures/avoided_crossing.png)

Things to try: make $W$ complex and confirm that only the azimuth of the rotation axis changes, and that the levels and the Rabi formula do not; raise $\Omega_R/\omega_0$ to 0.3 and watch the rotating-wave approximation fail.

**`02_neutrino_oscillations.py`** computes the coefficient 1.267 from CODATA constants, checks (W1.3) against the propagator of (W1.2) in SI units, verifies the three-flavour $\bar\nu_e$ survival probability against a $3\times3$ matrix exponential, compares the effective two-flavour $\nu_\mu$ survival formula with the exact three-flavour result at T2K, NOvA and DUNE (they agree to about 0.01 in probability), and evaluates the matter resonance for crust, mantle and core.

![Neutrino oscillation probabilities against L/E with real experiments, and matter effects in the Earth](figures/neutrino_oscillations.png)

Panel (a) shows why accelerator experiments sit near $L/E\approx500$ km/GeV, and how a 15 per cent resolution in $L/E$ damps the pattern: the first minimum survives almost intact, the second and third are much reduced, and beyond that the survival probability settles at the incoherent average $1-\tfrac12\sin^22\theta$. Panel (b) shows the two frequencies of reactor antineutrino disappearance: the shallow fast $\theta_{13}$ oscillation measured by Daya Bay, riding on the deep slow $\theta_{12}$ oscillation of KamLAND and JUNO. Panels (c) and (d) are the matter resonance and the avoided crossing behind it. Things to try: reverse the sign of $\Delta m^2_{32}$ at fixed $\Delta m^2_{21}$ and find the small shift of the fast ripple in panel (b), which is how JUNO aims to determine the mass ordering; switch to antineutrinos ($V\to-V$).

**`03_born_rule_and_zeno.py`** is a Monte Carlo of the measurement postulates: a million measurements of $\hat S_x$ on a spin-1 state, a Stern–Gerlach chain followed atom by atom, a polariser stack, and the Zeno experiment with 5000 simulated ions per point.

![Convergence of measured frequencies to Born-rule probabilities](figures/born_convergence.png)

![Quantum Zeno effect with the parameters of Itano et al.](figures/zeno_itano.png)

The error in panel (b) of the first figure follows the $N^{-1/2}$ of (3.5): no single run contains the probabilities, only the ensemble does. Things to try: keep both outputs of the middle Stern–Gerlach magnet and verify (3.3); add a finite pulse duration to the Zeno simulation as in Worked example 3.

**`04_uncertainty_relations.py`** tests (5.1) and (5.2) on random spin-½ and spin-1 states, follows a free electron packet through the chirped family (5.5), and checks the Mandelstam–Tamm bound (6.8).

![Robertson, Schrödinger and Mandelstam–Tamm bounds checked numerically](figures/uncertainty_relations.png)

In panel (a) all spin-½ points lie exactly on the diagonal against the Schrödinger bound, as section 5.2 proved, while spin-1 states scatter above it. Panel (b) is the vibroseis statement: the product $\Delta x\,\Delta p$ grows, and the covariance accounts for all of the growth. Things to try: find the spin-1 states that saturate Robertson's bound for $\hat S_x,\hat S_y$.

## Common pitfalls

- **Treating $\lvert c_n\rvert^2$ as modal energy.** A seismogram contains all its modes at once. A quantum measurement returns one eigenvalue; the amplitudes show up only in ensemble statistics.
- **Reading a superposition as ignorance.** $(\lvert 0\rangle+\lvert 1\rangle)/\sqrt2$ is not "either 0 or 1, we do not know which". That description is a mixed state and predicts different statistics for $\sigma_x$: 50/50 instead of certainty.
- **Attributing the uncertainty relation to measurement disturbance.** Relations (5.1) to (5.3) are about the spread of outcomes in a prepared state. Disturbance is a separate matter with its own theorems (section 5.3).
- **Using $\Delta E\,\Delta t\ge\hbar/2$ as if time were an observable**, or to excuse temporary violations of energy conservation. Use (6.7) or (6.8) and say which time is meant.
- **Assuming Hermitian means self-adjoint.** Check that the eigenfunctions lie in the domain. The radial momentum $-i\hbar(\partial_r+1/r)$ on the half-line is the standard trap (Module 06).
- **Taking orthogonal to mean perpendicular on the Bloch sphere.** Orthogonal states are antipodal. Forgetting the half-angle gives $\cos^2\Theta$ where $\cos^2(\Theta/2)$ is right.
- **Carrying signs across from seismology.** Here $e^{-iEt/\hbar}$ and $e^{i(kx-\omega t)}$. A formula derived with $e^{+i\omega t}$ has the opposite sign of $i$ throughout, including in $\hat p=-i\hbar\,\partial_x$.
- **Supposing unitary evolution and state update are two descriptions of one process.** Applied to the system alone they are different maps: one is linear, deterministic and reversible, the other is none of these. Reconciling them means including the apparatus (Module 14), and how completely that succeeds is debated (Module 29).

## Summary

| Equation | Meaning |
|---|---|
| $\hat A = \sum_a a\hat P_a$, $\ \sum_a\hat P_a=\mathbb{1}$ (2.1) | An observable is its possible values and the projectors onto where they hold |
| $p(a) = \langle\psi\vert\hat P_a\vert\psi\rangle$ (3.1) | Born rule |
| $\lvert\psi\rangle\to\hat P_a\lvert\psi\rangle/\sqrt{p(a)}$ (3.2) | State update for an ideal measurement |
| $[\hat A,\hat B]=0\iff$ common eigenbasis | Compatibility; basis of quantum numbers |
| $(\Delta A)^2(\Delta B)^2\ge\operatorname{Cov}(A,B)^2+\lvert\tfrac12\langle[\hat A,\hat B]\rangle\rvert^2$ (5.1) | Schrödinger relation; Robertson (5.2) drops the covariance |
| $\Delta x\,\Delta p\ge\hbar/2$ (5.3) | Saturated only by unchirped Gaussians |
| $\hat U(t) = e^{-i\hat Ht/\hbar}$ (6.1) | Unitary evolution; energy generates time translation |
| $d\hat A_H/dt = (i/\hbar)[\hat H,\hat A_H]$ (6.2) | Heisenberg equation; conserved quantities commute with $\hat H$ |
| $i\hbar\,d\lvert\psi_I\rangle/dt = \hat V_I\lvert\psi_I\rangle$ (6.6) | Interaction picture: only the perturbation moves the state |
| $\Delta A\,\Delta E\ge\tfrac{\hbar}{2}\lvert d\langle\hat A\rangle/dt\rvert$, $\ S(t)\ge\cos^2(\Delta E\,t/\hbar)$ (6.7, 6.8) | Mandelstam–Tamm: the content of the energy–time relation |
| $\hat G^R(E) = (E-\hat H+i\epsilon)^{-1} = \sum_n\hat P_n/(E-E_n+i\epsilon)$ (6.11) | Retarded Green's operator: poles are bound states, cuts are continua, $+i\epsilon$ is causality |
| $\hat G = \hat G_0+\hat G_0\hat V\hat G$ (6.14) | Dyson's equation; its iteration is the Born series |
| $\hat T(a)=e^{-i\hat pa/\hbar}$, $\ [\hat x,\hat p]=i\hbar$ (7.1, 7.2) | Momentum generates translations |
| $\lvert\langle\psi_1\vert\psi_2\rangle\rvert^2 = \tfrac12(1+\mathbf r_1\cdot\mathbf r_2)$ (8.2) | Overlaps on the Bloch sphere; half-angle rule |
| $\hat H = \bar\varepsilon+\tfrac{\hbar}{2}\boldsymbol\Omega\cdot\boldsymbol\sigma$, $\ \dot{\mathbf r}=\boldsymbol\Omega\times\mathbf r$ (8.3, 8.5) | Every two-level Hamiltonian is a precession |
| $E_\pm = \bar\varepsilon\pm\tfrac12\sqrt{\Delta^2+4\lvert W\rvert^2}$ (8.6) | Avoided crossing with minimum gap $2\lvert W\rvert$ |
| $P_{0\to1} = \dfrac{4\lvert W\rvert^2}{\Delta^2+4\lvert W\rvert^2}\sin^2(\Omega t/2)$ (8.7) | Rabi formula |
| $G_{00}(z) = [z-E_0-\Sigma(z)]^{-1}$, $\ \Sigma = \lvert W\rvert^2/(z-E_1)$ (8.10) | Self-energy: real part shifts a level, imaginary part (from a continuum) makes it decay |
| $P_1(n) = \tfrac12[1-\cos^n(\pi/n)]$ (10.2) | Quantum Zeno suppression of a $\pi$ pulse |
| $P = \sin^22\theta\,\sin^2(1.267\,\Delta m^2L/E)$ (W1.3) | Two-flavour neutrino oscillation (eV², km, GeV) |

## Further reading

**Textbooks**

- J. J. Sakurai and J. Napolitano, *Modern Quantum Mechanics*, 3rd ed. (Cambridge, 2020), chapters 1 and 2.
- C. Cohen-Tannoudji, B. Diu and F. Laloë, *Quantum Mechanics*, vol. 1, chapter III (postulates) and chapter IV (spin-½ and two-level systems) with their complements.
- R. P. Feynman, R. B. Leighton and M. Sands, *The Feynman Lectures on Physics*, vol. III, chapters 8 to 11: the Hamiltonian matrix, the ammonia maser, other two-state systems, the neutral K meson.
- L. E. Ballentine, *Quantum Mechanics: A Modern Development* (World Scientific), chapters 1 to 3, 8 and 9.
- B. C. Hall, *Quantum Theory for Mathematicians* (Springer, 2013), chapters 6 to 10 for the spectral theorem and unbounded operators, chapter 14 for Stone–von Neumann.
- C. Giunti and C. W. Kim, *Fundamentals of Neutrino Physics and Astrophysics* (Oxford, 2007), chapters 7 to 9 (vacuum, wave packets, matter).
- E. N. Economou, *Green's Functions in Quantum Physics*, 3rd ed. (Springer, 2006), the opening chapters on time-independent and time-dependent Green's functions, for section 6.5.

**Papers**

- H. P. Robertson, "The uncertainty principle", Phys. Rev. 34, 163 (1929).
- L. Mandelstam and I. Tamm, "The uncertainty relation between energy and time in non-relativistic quantum mechanics", J. Phys. (USSR) 9, 249 (1945).
- P. Busch, T. Heinonen and P. Lahti, "Heisenberg's uncertainty principle", Phys. Rep. 452, 155 (2007), arXiv:quant-ph/0609185.
- M. Ozawa, Phys. Rev. A 67, 042105 (2003); J. Erhart et al., Nature Phys. 8, 185 (2012); L. A. Rozema et al., Phys. Rev. Lett. 109, 100404 (2012); P. Busch, P. Lahti and R. F. Werner, Phys. Rev. Lett. 111, 160405 (2013). The error–disturbance debate of section 5.3.
- B. Misra and E. C. G. Sudarshan, "The Zeno's paradox in quantum theory", J. Math. Phys. 18, 756 (1977).
- W. M. Itano, D. J. Heinzen, J. J. Bollinger and D. J. Wineland, "Quantum Zeno effect", Phys. Rev. A 41, 2295 (1990).
- M. C. Fischer, B. Gutiérrez-Medina and M. G. Raizen, "Observation of the quantum Zeno and anti-Zeno effects in an unstable system", Phys. Rev. Lett. 87, 040402 (2001).
- J. P. Gordon, H. J. Zeiger and C. H. Townes, Phys. Rev. 95, 282 (1954) and Phys. Rev. 99, 1264 (1955). The ammonia maser.
- L. Wolfenstein, "Neutrino oscillations in matter", Phys. Rev. D 17, 2369 (1978).
- KamLAND Collaboration, "Precision measurement of neutrino oscillation parameters with KamLAND", Phys. Rev. Lett. 100, 221803 (2008), arXiv:0801.4589.
- Daya Bay Collaboration, "Precision measurement of reactor antineutrino oscillation at kilometer-scale baselines by Daya Bay", Phys. Rev. Lett. 130, 161802 (2023).
- I. Esteban et al., "NuFit-6.0: updated global analysis of three-flavor neutrino oscillations", JHEP 12 (2024) 216, arXiv:2410.05380.
- JUNO Collaboration, "First measurement of reactor neutrino oscillations at JUNO", arXiv:2511.14593 (2025).
