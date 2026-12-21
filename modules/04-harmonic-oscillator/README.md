# Module 04: The harmonic oscillator

## Overview

Every linear wave system you have worked with is a collection of independent harmonic oscillators, one per normal mode. That statement survives quantisation: the mode shapes, eigenfrequencies and dispersion relations are exactly the classical ones. What changes is the description of each mode's amplitude. Classically it is a complex number that can take any value. Quantum mechanically it is an operator: the mode's energy comes in units of $\hbar\omega$, the lowest state still has energy $\tfrac12\hbar\omega$ and a finite spread in position, and there are states (number states, squeezed states, superpositions of distinct amplitudes) that correspond to no classical oscillation.

This module solves the single oscillator by algebra, then builds the families of states used throughout the curriculum: number, coherent, squeezed and thermal states. It introduces the Wigner function, which represents a quantum state as a real function on phase space and makes the difference between classical noise and quantum interference visible. It solves the driven oscillator exactly, which shows why a classical source produces a coherent state and gives the Mössbauer, Debye–Waller and Lamb–Dicke factors in one line. Finally it couples oscillators into a chain, quantises the normal modes into phonons, and uses the result twice: to explain the heat capacity of real minerals, and to show why a seismic normal mode, with about $10^{47}$ quanta, is as classical as anything in physics.

The ladder-operator algebra is the most reused mathematics in the curriculum: angular momentum ([Module 05](../05-angular-momentum-and-spin/README.md)), Fock space ([Module 11](../11-identical-particles/README.md)) and the quantised free field ([Module 19](../19-free-quantum-fields/README.md)) are built on it. A free quantum field *is* the chain of Section 10 in its continuum limit.

**Prerequisites.** [Module 02](../02-formalism/README.md) (commutators, uncertainty relations, Heisenberg picture) and [Module 03](../03-one-dimensional-systems/README.md) (bound states). Sections 7–8 use density operators, defined where they first appear and treated fully in [Module 13](../13-density-matrices-entanglement/README.md).

**Learning objectives.** After this module you will be able to:

- derive the spectrum, matrix elements and wavefunctions of the oscillator from $[\hat a,\hat a^\dagger]=1$;
- construct coherent, squeezed and thermal states, compute their moments and number statistics, and evolve them in time;
- compute and interpret Wigner functions, and say what negativity does and does not mean;
- solve the forced oscillator exactly and apply the result to recoil-free emission and trapped-ion sidebands;
- quantise coupled oscillators into phonons and quantify the entanglement in their ground state;
- compute Einstein and Debye heat capacities, obtain a Debye temperature from seismic velocities, and judge where the model fails;
- estimate occupation numbers and zero-point amplitudes for any oscillator, from a molecule to the Earth, and decide whether quantum effects matter.

## Bridge from wave physics

**What carries over exactly.** A normal mode of an elastic body, a cavity or a lattice obeys $\ddot q + \omega^2 q = 0$ for its modal amplitude $q$. Quantisation replaces $q$ and its conjugate momentum by operators and leaves everything spatial alone. The Earth's mode $_0S_2$ has the same eigenfunction and 54-minute period in quantum mechanics as in Dahlen and Tromp; a crystal's phonon dispersion is the classical dispersion of the lattice. The equations of motion for $\hat x(t)$ and $\hat p(t)$ are the classical ones, so mean values follow classical trajectories exactly.

**The parabolic waveguide.** In [Module 01](../01-origins-and-wave-mechanics/README.md) the Schrödinger equation was identified with the paraxial wave equation, time playing the role of range. Under that map the oscillator potential is a medium whose squared slowness falls off quadratically away from the axis: a graded-index fibre, or an idealised parabolic sound channel. Its Hermite–Gauss modes are the oscillator eigenfunctions of Section 3, the equal spacing of their propagation constants is the equal spacing of the energy levels, and the periodic refocusing of any launched beam is the periodicity of any oscillator state. A quarter of the refocusing period Fourier-transforms the transverse profile; so does a quarter period of the oscillator. This analogy is exact.

**Time–frequency analysis.** The Wigner function of Section 8 is the Wigner–Ville distribution of signal processing with $(t,\omega)$ replaced by $(x,p/\hbar)$. Its marginals, its bilinearity and its oscillating cross-terms between separated components are the same mathematics. The difference is one of status: in signal analysis the negative cross-terms are a nuisance to be smoothed away, while in quantum mechanics they are measurable and are the difference between a superposition and a mixture.

**Where the map fails.** Three things have no counterpart in classical wave physics.

1. *Discreteness and the ground state.* A classical mode can hold any energy, including zero. A quantum mode holds $\hbar\omega(n+\tfrac12)$, and in its lowest state its amplitude still fluctuates by $x_{\rm zpf}$: about $10^{-28}$ m for $_0S_2$, and 7 nm for a trapped ion, where it dominates the physics.
2. *States that are not noisy classical oscillations.* A coherent state is a classical oscillation plus irreducible noise, and a thermal state is a classical ensemble of them. A number state, a squeezed state or a superposition of two amplitudes is not a probability distribution over classical amplitudes.
3. *Measurement.* Measuring $\hat x$ disturbs $\hat p$, which feeds back into $\hat x$ a quarter period later. This is the origin of the standard quantum limit ([Module 17](../17-quantum-metrology-sensing/README.md)).

## 1. The Hamiltonian and its natural scales

A particle of mass $m$ near a minimum $x_{\min}$ of a smooth potential feels $V(x)\approx V(x_{\min})+\tfrac12 V''(x_{\min})(x-x_{\min})^2$. Measuring $x$ from $x_{\min}$ and dropping the constant gives

$$
\hat H = \frac{\hat p^2}{2m} + \frac12 m\omega^2\hat x^2, \qquad \omega = \sqrt{V''(x_{\min})/m} .
\tag{1.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\hat x$, $\hat p$ | displacement from equilibrium and its conjugate momentum, $[\hat x,\hat p]=i\hbar$ | m, kg m/s |
| $m$ | mass (for a field or elastic mode, the modal mass) | kg |
| $\omega$ | classical angular frequency of small oscillations | rad/s |
| $V''(x_{\min})$ | curvature of the potential at its minimum (the spring constant) | N/m |

The same Hamiltonian describes one mode of the electromagnetic field in a cavity ($\hat x$ and $\hat p$ become electric and magnetic field amplitudes), an LC circuit (flux and charge), and one normal mode of any elastic structure.

Three constants, $\hbar$, $m$ and $\omega$, fix one length, one momentum and one energy:

$$
x_{\rm zpf} = \sqrt{\frac{\hbar}{2m\omega}}, \qquad
p_{\rm zpf} = \sqrt{\frac{\hbar m\omega}{2}}, \qquad
x_{\rm zpf}\,p_{\rm zpf} = \frac{\hbar}{2}, \qquad
\ell = \sqrt{\frac{\hbar}{m\omega}} = \sqrt2\,x_{\rm zpf} .
\tag{1.2}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $x_{\rm zpf}$ | zero-point amplitude: the r.m.s. position spread in the ground state (shown in Section 2) | m |
| $p_{\rm zpf}$ | zero-point momentum: the r.m.s. momentum spread in the ground state | kg m/s |
| $\ell$ | oscillator length, the natural unit for wavefunctions | m |

A scaling argument already gives the physics. A state of r.m.s. width $\Delta x$ has r.m.s. momentum spread at least $\hbar/2\Delta x$, so its energy is at least $\hbar^2/(8m\Delta x^2)+\tfrac12 m\omega^2\Delta x^2$. Minimising gives $\Delta x = x_{\rm zpf}$ and energy $\tfrac12\hbar\omega$. The ground state cannot sit at the bottom of the well; Section 2 shows the bound is attained.

## 2. Algebraic solution

### 2.1 Ladder operators

Define the dimensionless, non-Hermitian operator

$$
\hat a = \frac{\hat x}{2x_{\rm zpf}} + i\,\frac{\hat p}{2p_{\rm zpf}},
\qquad
\hat x = x_{\rm zpf}\,(\hat a + \hat a^\dagger), \qquad
\hat p = -i\,p_{\rm zpf}\,(\hat a - \hat a^\dagger).
\tag{2.1}
$$

- $\hat a$: annihilation (lowering) operator (dimensionless).
- $\hat a^\dagger$: creation (raising) operator, the adjoint of $\hat a$ (dimensionless).

This is the quantum version of the complex amplitude $x+ip/m\omega$ that rotates uniformly in the classical phase plane. From $[\hat x,\hat p]=i\hbar$ and $x_{\rm zpf}p_{\rm zpf}=\hbar/2$,

$$
[\hat a,\hat a^\dagger] = \frac{-i}{4x_{\rm zpf}p_{\rm zpf}}\big([\hat x,\hat p]-[\hat p,\hat x]\big) = 1 .
\tag{2.2}
$$

Substituting (2.1) into (1.1), the potential term is $\tfrac14\hbar\omega(\hat a+\hat a^\dagger)^2$ and the kinetic term is $-\tfrac14\hbar\omega(\hat a-\hat a^\dagger)^2$. The squares $\hat a^2$ and $\hat a^{\dagger2}$ cancel, leaving $\tfrac12\hbar\omega(\hat a\hat a^\dagger+\hat a^\dagger\hat a)$, and (2.2) gives

$$
\hat H = \hbar\omega\left(\hat n + \tfrac12\right), \qquad \hat n = \hat a^\dagger\hat a .
\tag{2.3}
$$

- $\hat n$: number operator, Hermitian and dimensionless; its eigenvalue $n$ counts quanta of energy $\hbar\omega$.

### 2.2 The spectrum from the commutator

Using (2.2), $[\hat n,\hat a] = -\hat a$ and $[\hat n,\hat a^\dagger]=\hat a^\dagger$. Let $\hat n\lvert n\rangle = n\lvert n\rangle$ with $\langle n\vert n\rangle = 1$, where at this stage $n$ is some real number. Three facts follow.

1. $n\ge0$, because $n = \langle n\vert\hat a^\dagger\hat a\vert n\rangle = \lVert\hat a\lvert n\rangle\rVert^2$.
2. $\hat a\lvert n\rangle$ is an eigenvector of $\hat n$ with eigenvalue $n-1$, because $\hat n\hat a\lvert n\rangle = (\hat a\hat n-\hat a)\lvert n\rangle$; similarly $\hat a^\dagger\lvert n\rangle$ has eigenvalue $n+1$.
3. Applying $\hat a$ repeatedly lowers the eigenvalue in unit steps. It would eventually become negative, contradicting fact 1, unless some step gives the zero vector, and by fact 1 the norm of $\hat a\lvert n\rangle$ vanishes only for $n=0$.

So the eigenvalues of $\hat n$ are exactly the non-negative integers, there is a state with $\hat a\lvert 0\rangle = 0$, and

$$
E_n = \hbar\omega\left(n+\tfrac12\right), \qquad n = 0,1,2,\ldots
\tag{2.4}
$$

- $E_n$: energy of the $n$-th level (J); $n$: the number of quanta, a non-negative integer (dimensionless).

The norms in facts 1–2 fix the action of the ladder operators up to a phase, chosen real and positive:

$$
\hat a\lvert n\rangle = \sqrt{n}\,\lvert n-1\rangle, \qquad
\hat a^\dagger\lvert n\rangle = \sqrt{n+1}\,\lvert n+1\rangle, \qquad
\lvert n\rangle = \frac{(\hat a^\dagger)^n}{\sqrt{n!}}\lvert 0\rangle .
\tag{2.5}
$$

- $\lvert n\rangle$: number (Fock) state with $n$ quanta; $\lvert 0\rangle$ is the ground state, also called the vacuum of the mode.

Each level is non-degenerate: $\hat a\lvert 0\rangle=0$ is a first-order differential equation in the position representation (Section 3) with a single normalisable solution, and (2.5) then generates one state per level. The equal spacing is special to the quadratic potential; it is the quantum counterpart of a frequency that does not depend on amplitude.

### 2.3 Matrix elements

In the number basis $\hat a$ has entries only on the first superdiagonal:

$$
\langle n'\vert\hat a\vert n\rangle = \sqrt{n}\,\delta_{n',n-1},
\qquad
\hat a = \begin{pmatrix} 0&\sqrt1&0&0&\cdots\\ 0&0&\sqrt2&0&\cdots\\ 0&0&0&\sqrt3&\cdots\\ \vdots&&&&\ddots\end{pmatrix}.
\tag{2.6}
$$

- $n'$, $n$: row and column labels of the matrix, both running over $0,1,2,\ldots$; $\delta_{n',n-1}$ is the Kronecker delta.

Any polynomial in $\hat x$ and $\hat p$ is evaluated by writing it in $\hat a,\hat a^\dagger$ and using (2.5). In particular

$$
\langle n\vert\hat x\vert n\rangle = \langle n\vert\hat p\vert n\rangle = 0, \qquad
\langle n\vert\hat x^2\vert n\rangle = x_{\rm zpf}^2\,(2n+1), \qquad
\langle n\vert\hat p^2\vert n\rangle = p_{\rm zpf}^2\,(2n+1).
\tag{2.7}
$$

- $\Delta x=\sqrt{\langle\hat x^2\rangle-\langle\hat x\rangle^2}$, $\Delta p=\sqrt{\langle\hat p^2\rangle-\langle\hat p\rangle^2}$: standard deviations (r.m.s. spreads) of position and momentum in the state considered (m, kg m/s). This is the meaning of $\Delta$ throughout the module.

From (2.7), $\Delta x\,\Delta p = (n+\tfrac12)\hbar$: only the ground state saturates the uncertainty relation. Kinetic and potential energies each average to $\tfrac12 E_n$ (the virial theorem). And since $\hat x$ changes $n$ by exactly $\pm1$,

$$
\langle n'\vert\hat x\vert n\rangle = x_{\rm zpf}\left(\sqrt{n}\,\delta_{n',n-1}+\sqrt{n+1}\,\delta_{n',n+1}\right),
\tag{2.8}
$$

a perturbation linear in $\hat x$, such as a uniform electric field acting on a charged oscillator, connects only adjacent levels. A perfectly harmonic molecule would therefore absorb at $\omega$ only; overtones at $2\omega, 3\omega$ exist because real potentials are anharmonic (Worked example 1) and, to a lesser extent, because a real dipole moment is not exactly linear in the displacement.

### 2.4 Zero-point energy

The ground-state energy $\tfrac12\hbar\omega$ is forced by $[\hat x,\hat p]\neq0$. For a single oscillator its absolute value is unobservable, since only energy differences are measured. It becomes observable when $\omega$ can be varied. Isotopic substitution changes the reduced mass, hence $\omega$, without changing the electronic potential: the dissociation energy of $\mathrm{D_2}$ exceeds that of $\mathrm{H_2}$ by about 0.08 eV, the difference of their zero-point energies. The same effect drives equilibrium isotope fractionation in geochemistry. Changing boundary conditions changes the mode frequencies of a field and gives the Casimir force ([Module 19](../19-free-quantum-fields/README.md)).

## 3. Wavefunctions: Hermite functions

In the position representation $\hat p=-i\hbar\,d/dx$. With the dimensionless coordinate $q=x/\ell$, (2.1) becomes

$$
\hat a = \frac{1}{\sqrt2}\left(q+\frac{d}{dq}\right), \qquad
\hat a^\dagger = \frac{1}{\sqrt2}\left(q-\frac{d}{dq}\right).
\tag{3.1}
$$

- $q = x/\ell$: position in units of the oscillator length (dimensionless).

The condition $\hat a\psi_0=0$ reads $\psi_0'(q) = -q\,\psi_0(q)$, whose normalised solution is a Gaussian:

$$
\psi_0(x) = \frac{1}{(\pi\ell^2)^{1/4}}\,e^{-x^2/2\ell^2},
\qquad \lvert\psi_0\rvert^2 \text{ has variance } \ell^2/2 = x_{\rm zpf}^2 .
\tag{3.2}
$$

Applying $\hat a^\dagger$ repeatedly, as in (2.5), multiplies the Gaussian by a polynomial of degree $n$:

$$
\psi_n(x) = \frac{1}{\sqrt{2^n n!\,\sqrt\pi\,\ell}}\;H_n\!\left(\frac{x}{\ell}\right)e^{-x^2/2\ell^2},
\qquad
H_n(q) = e^{q^2/2}\left(q-\frac{d}{dq}\right)^{\!n} e^{-q^2/2}.
\tag{3.3}
$$

- $\psi_n(x)$: $n$-th energy eigenfunction (a Hermite function), real and orthonormal, units $\text{m}^{-1/2}$.
- $H_n(q)$: physicists' Hermite polynomial (dimensionless): $H_0=1$, $H_1=2q$, $H_2=4q^2-2$, $H_3=8q^3-12q$.

The relation $\hat x\lvert n\rangle = x_{\rm zpf}(\sqrt n\,\lvert n-1\rangle+\sqrt{n+1}\,\lvert n+1\rangle)$ becomes the three-term recurrence

$$
\psi_{n+1}(q) = \sqrt{\frac{2}{n+1}}\;q\,\psi_n(q) - \sqrt{\frac{n}{n+1}}\;\psi_{n-1}(q),
\tag{3.4}
$$

which is the numerically stable way to evaluate $\psi_n$ (the polynomial $H_n$ alone overflows for large $n$).

$\psi_n$ has parity $(-1)^n$ and exactly $n$ nodes; it oscillates between the classical turning points $\pm x_n=\pm\ell\sqrt{2n+1}$ and decays as a Gaussian beyond them; and for large $n$ the locally averaged $\lvert\psi_n\rvert^2$ approaches the classical dwell-time density $1/(\pi\sqrt{x_n^2-x^2})$ (Figure 1; the WKB result of [Module 07](../07-approximation-methods/README.md)).

**Fourier transform and the quarter period.** Under the Fourier transform of the notation page, with $\kappa = p\ell/\hbar$ the dimensionless momentum, multiplication by $q$ becomes $i\,d/d\kappa$ and $d/dq$ becomes multiplication by $i\kappa$. So $\hat a^\dagger$ in (3.1) maps to $-i$ times the same operator in $\kappa$, and the Gaussian $\psi_0$ maps to itself. Therefore

$$
\tilde\psi_n(\kappa) = (-i)^n\,\psi_n(\kappa) .
\tag{3.5}
$$

- $\kappa = p\ell/\hbar$: momentum in units of $\hbar/\ell$ (dimensionless); $\tilde\psi_n$ is the momentum-space wavefunction in this variable.

The Hermite functions are the eigenfunctions of the Fourier transform, with eigenvalues $1,-i,-1,i$. Now compare with time evolution, which multiplies $\psi_n$ by $e^{-i(n+1/2)\omega t}$. At $\omega t=\pi/2$ this is $e^{-i\pi/4}(-i)^n$: a quarter period of oscillator evolution is a Fourier transform, and the position distribution at $t=\pi/2\omega$ is the initial momentum distribution with $p=m\omega x$. At a half period the wavefunction is inverted, $\psi(x)\to -i\,\psi(-x)$, and at a full period every state returns to itself up to the factor $-1$. Evolution for a general time is the fractional Fourier transform.

## 4. Dynamics in the Heisenberg picture

The Heisenberg equation ([Module 02](../02-formalism/README.md)) for $\hat a$ with $\hat H=\hbar\omega(\hat n+\tfrac12)$ is $d\hat a/dt = (i/\hbar)[\hat H,\hat a] = -i\omega\hat a$, so

$$
\hat a(t) = \hat a\,e^{-i\omega t},
\qquad
\begin{aligned}
\hat x(t) &= \hat x\cos\omega t + \frac{\hat p}{m\omega}\sin\omega t,\\
\hat p(t) &= \hat p\cos\omega t - m\omega\,\hat x\sin\omega t .
\end{aligned}
\tag{4.1}
$$

- $\hat a(t)$, $\hat x(t)$, $\hat p(t)$: Heisenberg-picture operators; $\hat a,\hat x,\hat p$ without argument are their values at $t=0$.

The operators obey the classical equations of motion, and because those are linear the solution is the classical phase-space rotation applied to the operators. Three consequences:

- $\langle\hat x\rangle(t)$ and $\langle\hat p\rangle(t)$ follow a classical trajectory for *every* initial state. Ehrenfest's theorem, only approximate for general potentials, is exact here.
- Second moments rotate too. In the scaled variables $x/x_{\rm zpf}$, $p/p_{\rm zpf}$ the noise of a state is an ellipse that turns rigidly at $\omega$. If it is a circle (equal scaled variances and no $x$–$p$ correlation, as for number, coherent and thermal states) the width $\Delta x$ is constant; otherwise $\Delta x$ oscillates at $2\omega$ (Section 6).
- A number state has $\langle\hat x\rangle(t)=0$ for all time: it does not oscillate. The state that does is the subject of the next section.

## 5. Coherent states

### 5.1 Definition and number statistics

A coherent state is an eigenstate of the annihilation operator:

$$
\hat a\lvert\alpha\rangle = \alpha\lvert\alpha\rangle, \qquad \alpha\in\mathbb{C}.
\tag{5.1}
$$

- $\alpha$: complex amplitude of the coherent state (dimensionless). $\hat a$ is not Hermitian, so its eigenvalues are complex and its eigenvectors are not orthogonal.

Expanding $\lvert\alpha\rangle=\sum_n c_n\lvert n\rangle$ and using (2.5) gives $c_{n+1}\sqrt{n+1}=\alpha c_n$, hence

$$
\lvert\alpha\rangle = e^{-\lvert\alpha\rvert^2/2}\sum_{n=0}^{\infty}\frac{\alpha^n}{\sqrt{n!}}\lvert n\rangle,
\qquad
P(n) = \lvert\langle n\vert\alpha\rangle\rvert^2 = e^{-\bar n}\,\frac{\bar n^{\,n}}{n!}, \quad \bar n = \lvert\alpha\rvert^2 .
\tag{5.2}
$$

- $P(n)$: probability of finding $n$ quanta; $\bar n=\langle\hat n\rangle$ is the mean number (dimensionless).

The number distribution is Poissonian, with variance equal to the mean. The energy is $\hbar\omega(\lvert\alpha\rvert^2+\tfrac12)$.

From (5.1) and its adjoint $\langle\alpha\vert\hat a^\dagger=\alpha^*\langle\alpha\vert$, any normally ordered moment (all $\hat a^\dagger$ to the left) is obtained by replacing operators with numbers. In particular

$$
\langle\hat x\rangle = 2x_{\rm zpf}\operatorname{Re}\alpha, \qquad
\langle\hat p\rangle = 2p_{\rm zpf}\operatorname{Im}\alpha, \qquad
\Delta x = x_{\rm zpf},\quad \Delta p = p_{\rm zpf} .
\tag{5.3}
$$

A coherent state has the mean position and momentum of a classical oscillator with complex amplitude $\alpha$, plus exactly the zero-point fluctuations of the ground state, whatever $\alpha$ is.

### 5.2 The displacement operator

Define the unitary operator

$$
\hat D(\alpha) = \exp\!\big(\alpha\hat a^\dagger - \alpha^*\hat a\big)
  = \exp\!\Big[\tfrac{i}{\hbar}\big(p_0\hat x - x_0\hat p\big)\Big],
\qquad x_0 = 2x_{\rm zpf}\operatorname{Re}\alpha,\;\; p_0 = 2p_{\rm zpf}\operatorname{Im}\alpha .
\tag{5.4}
$$

- $\hat D(\alpha)$: displacement operator (unitary, dimensionless); it translates the state by $x_0$ in position and boosts it by $p_0$ in momentum.
- $x_0$, $p_0$: the displacement in position (m) and in momentum (kg m/s) that corresponds to the complex amplitude $\alpha$.

For operators $\hat A,\hat B$ whose commutator is a number, the Baker–Campbell–Hausdorff identity $e^{\hat A+\hat B}=e^{\hat A}e^{\hat B}e^{-[\hat A,\hat B]/2}$ holds. With $\hat A=\alpha\hat a^\dagger$, $\hat B=-\alpha^*\hat a$ and $[\hat A,\hat B]=\lvert\alpha\rvert^2$,

$$
\hat D(\alpha) = e^{-\lvert\alpha\rvert^2/2}\,e^{\alpha\hat a^\dagger}\,e^{-\alpha^*\hat a}
\quad\Longrightarrow\quad
\hat D(\alpha)\lvert0\rangle = e^{-\lvert\alpha\rvert^2/2}\,e^{\alpha\hat a^\dagger}\lvert0\rangle = \lvert\alpha\rangle ,
\tag{5.5}
$$

since $e^{-\alpha^*\hat a}\lvert0\rangle=\lvert0\rangle$ and the remaining exponential reproduces the series (5.2). A coherent state is the ground state moved to another point of phase space. In the position representation it is the Gaussian (3.2) centred at $x_0$ and multiplied by the phase $e^{ip_0x/\hbar}$. Also

$$
\hat D^\dagger(\alpha)\,\hat a\,\hat D(\alpha) = \hat a+\alpha,
\qquad
\hat D(\alpha)\hat D(\beta) = e^{(\alpha\beta^*-\alpha^*\beta)/2}\,\hat D(\alpha+\beta).
\tag{5.6}
$$

- $\beta$: a second complex amplitude (dimensionless).

Displacements compose like translations, up to a phase $\operatorname{Im}(\alpha\beta^*)$ whose magnitude is the area, in units of $\hbar$, of the triangle the two displacements span in the $(x,p)$ plane. A closed loop of displacements therefore returns the oscillator to its starting state with a phase proportional to the enclosed area, the mechanism of the entangling gates of trapped-ion quantum computers ([Module 16](../16-quantum-computation/README.md)).

### 5.3 Time evolution and non-orthogonality

Applying $e^{-i\hat Ht/\hbar}$ to (5.2) multiplies the $n$-th term by $e^{-i(n+1/2)\omega t}$, which is the same as replacing $\alpha$ by $\alpha e^{-i\omega t}$:

$$
e^{-i\hat Ht/\hbar}\lvert\alpha\rangle = e^{-i\omega t/2}\,\lvert\alpha e^{-i\omega t}\rangle .
\tag{5.7}
$$

A coherent state stays coherent: its centre moves round the classical circle and its shape does not change, in contrast to the spreading free packet of [Module 01](../01-origins-and-wave-mechanics/README.md).

Coherent states are not orthogonal, and they are overcomplete:

$$
\lvert\langle\beta\vert\alpha\rangle\rvert^2 = e^{-\lvert\alpha-\beta\rvert^2},
\qquad
\frac{1}{\pi}\int d^2\alpha\;\lvert\alpha\rangle\langle\alpha\rvert = \mathbb{1} .
\tag{5.8}
$$

- $d^2\alpha = d(\operatorname{Re}\alpha)\,d(\operatorname{Im}\alpha)$: area element in the complex plane.

The first follows from the series (5.2); the second from integrating in polar coordinates, where the angular integral kills terms with $n\ne n'$ and the radial integral gives $\pi\,n!$. Two coherent states are reliably distinguishable only when their amplitudes differ by several units, that is when their positions differ by several $x_{\rm zpf}$.

### 5.4 The classical limit

The relative size of the quantum noise is

$$
\frac{\Delta n}{\bar n} = \frac{1}{\sqrt{\bar n}}, \qquad
\frac{\Delta x}{x_{\rm amp}} = \frac{1}{2\lvert\alpha\rvert} = \frac{1}{2\sqrt{\bar n}},
\qquad x_{\rm amp} = 2x_{\rm zpf}\lvert\alpha\rvert .
\tag{5.9}
$$

- $x_{\rm amp}$: amplitude of the oscillation of $\langle\hat x\rangle$ (m); $\Delta n$ is the standard deviation of the number of quanta.

Classical behaviour is not the limit of large $n$ in a number state, which never oscillates. It is the limit of large $\lvert\alpha\rvert$ in a coherent state, where the zero-point blur is negligible beside the amplitude. Section 9 shows that a classical force produces precisely such a state.

## 6. Squeezed states

A coherent state shares the minimum uncertainty equally between $x$ and $p$. Nothing in $\Delta x\,\Delta p\ge\hbar/2$ requires that. The squeeze operator redistributes it:

$$
\hat S(\xi) = \exp\!\Big[\tfrac12\big(\xi^*\hat a^2 - \xi\,\hat a^{\dagger2}\big)\Big], \qquad \xi = r\,e^{i\theta}.
\tag{6.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\hat S(\xi)$ | squeeze operator (unitary) | dimensionless |
| $r\ge0$ | squeeze parameter | dimensionless |
| $\theta$ | squeeze angle; the squeezed axis in the $(x,p)$ plane is at angle $\theta/2$ | rad |

Write $\hat S=e^{\hat G}$. From (2.2), $[\hat a,\hat G] = -\xi\hat a^\dagger$ and $[\hat a^\dagger,\hat G]=-\xi^*\hat a$, so the nested-commutator expansion $e^{-\hat G}\hat a\,e^{\hat G}=\hat a+[\hat a,\hat G]+\tfrac1{2!}[[\hat a,\hat G],\hat G]+\cdots$ alternates between $\hat a$ and $\hat a^\dagger$ and sums to

$$
\hat S^\dagger(\xi)\,\hat a\,\hat S(\xi) = \hat a\cosh r - \hat a^\dagger e^{i\theta}\sinh r .
\tag{6.2}
$$

A linear map of $(\hat a,\hat a^\dagger)$ that preserves the commutator is a Bogoliubov transformation; it reappears in superfluids ([Module 25](../25-many-body/README.md)) and in particle creation by horizons ([Module 28](../28-curved-spacetime-holography/README.md)). For $\theta=0$, (6.2) gives $\hat S^\dagger\hat x\hat S=\hat x\,e^{-r}$ and $\hat S^\dagger\hat p\hat S=\hat p\,e^{r}$, so the squeezed vacuum $\hat S(r)\lvert0\rangle$ has

$$
\Delta x = x_{\rm zpf}\,e^{-r}, \qquad \Delta p = p_{\rm zpf}\,e^{+r}, \qquad \Delta x\,\Delta p = \frac{\hbar}{2},
\qquad \langle\hat n\rangle = \sinh^2 r .
\tag{6.3}
$$

The position noise is below the zero-point level, at the price of extra momentum noise. Squeezing is quoted in decibels of variance reduction, $-10\log_{10}e^{-2r}\approx 8.69\,r$ dB; 3 dB is $r=0.35$, and the 15 dB measured by Vahlbruch et al. (2016), among the largest values reported for light, is $r=1.73$. In the number basis,

$$
\hat S(\xi)\lvert0\rangle = \frac{1}{\sqrt{\cosh r}}\sum_{k=0}^\infty\big(-e^{i\theta}\tanh r\big)^k\,\frac{\sqrt{(2k)!}}{2^k\,k!}\;\lvert 2k\rangle ,
\tag{6.4}
$$

- $k$: summation index counting pairs of quanta (dimensionless).

Only even numbers appear, because the generator creates and destroys quanta in pairs. (To verify (6.4), check that it is annihilated by $\hat S\hat a\hat S^\dagger=\hat a\cosh r+\hat a^\dagger e^{i\theta}\sinh r$.) A displaced squeezed state $\hat D(\alpha)\hat S(\xi)\lvert0\rangle$ has the mean values (5.3) and the variances (6.3).

**Time evolution.** Since $\hat a\to\hat a e^{-i\omega t}$, free evolution takes $\xi\to\xi e^{-2i\omega t}$: the noise ellipse rotates rigidly at $\omega$ in phase space, and by (4.1) the position variance of a state squeezed along $x$ at $t=0$ is

$$
\big(\Delta x(t)\big)^2 = x_{\rm zpf}^2\left(e^{-2r}\cos^2\omega t + e^{2r}\sin^2\omega t\right).
\tag{6.5}
$$

The width of the wave packet breathes at $2\omega$ while its centre oscillates at $\omega$ (Figure 4).

**How squeezing is made.** Any Hamiltonian quadratic in $\hat a,\hat a^\dagger$ generates it. Two standard routes:

- *Parametric driving.* Modulating the spring constant at $2\omega$ adds, in the frame rotating at $\omega$, the term $\tfrac{i\hbar g}{2}(\hat a^{\dagger2}-\hat a^2)$, with $g$ a rate proportional to the modulation depth, giving $r=gt$. This is a parametric amplifier: one quadrature is amplified, the other attenuated below the zero-point level. In optics the modulated "spring" is a nonlinear crystal pumped at $2\omega$.
- *Sudden frequency change.* If the frequency jumps from $\omega$ to $\omega'$, the old ground state is a squeezed state of the new oscillator with $r=\tfrac12\lvert\ln(\omega'/\omega)\rvert$ (Problem 5).

## 7. Thermal states

An oscillator in equilibrium with a reservoir has no definite state vector. It is described by a density operator $\hat\rho=\sum_ip_i\lvert\psi_i\rangle\langle\psi_i\rvert$, a statistical mixture of states $\lvert\psi_i\rangle$ with probabilities $p_i$, in which expectation values are $\langle\hat A\rangle=\operatorname{Tr}(\hat\rho\hat A)$ ([Module 13](../13-density-matrices-entanglement/README.md)). At temperature $T$,

$$
\hat\rho_{\rm th} = \frac{e^{-\hat H/k_BT}}{Z} = \big(1-e^{-u}\big)\sum_{n=0}^\infty e^{-nu}\,\lvert n\rangle\langle n\rvert,
\qquad u = \frac{\hbar\omega}{k_BT}.
\tag{7.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\hat\rho_{\rm th}$ | thermal (Gibbs) density operator | dimensionless |
| $T$ | temperature | K |
| $k_B$ | Boltzmann constant, $1.381\times10^{-23}$ | J/K |
| $Z$ | partition function, $\sum_n e^{-E_n/k_BT} = e^{-u/2}/(1-e^{-u})$ | dimensionless |
| $u$ | level spacing in units of the thermal energy | dimensionless |

This is a mixture of number states with geometric weights. The mean number of quanta is the Bose–Einstein (Planck) function, and the weights can be written in terms of it:

$$
\bar n = \frac{1}{e^{\hbar\omega/k_BT}-1},
\qquad
P(n) = \frac{\bar n^{\,n}}{(\bar n+1)^{n+1}},
\qquad
(\Delta n)^2 = \bar n^2+\bar n .
\tag{7.2}
$$

The variance exceeds the Poisson value $\bar n$. Using (2.7) term by term,

$$
\langle\hat x^2\rangle = x_{\rm zpf}^2\,(2\bar n+1) = x_{\rm zpf}^2\coth\!\frac{\hbar\omega}{2k_BT}
\;\longrightarrow\;
\begin{cases} x_{\rm zpf}^2, & k_BT\ll\hbar\omega\\[2pt] k_BT/m\omega^2, & k_BT\gg\hbar\omega\end{cases}
\tag{7.3}
$$

which interpolates between zero-point motion and classical equipartition. The mean energy is $U=\hbar\omega(\bar n+\tfrac12)$ and the heat capacity of one oscillator is

$$
C = \frac{dU}{dT} = k_B\,f_E(u), \qquad f_E(u) = \frac{u^2e^{u}}{(e^{u}-1)^2}.
\tag{7.4}
$$

- $U$: mean energy (J); $C$: heat capacity of one oscillator (J/K); $f_E$: the Einstein function, which tends to 1 for $u\to0$ and to $u^2e^{-u}$ for $u\to\infty$.

A mode with $\hbar\omega\gg k_BT$ is frozen in its ground state and contributes nothing to the heat capacity, which is why the vibrations of N₂ and O₂ are absent from the heat capacity of air at room temperature (Problem 2). The entropy of the thermal state, needed in Section 10, is

$$
S = k_B\big[(\bar n+1)\ln(\bar n+1) - \bar n\ln\bar n\big].
\tag{7.5}
$$

The characteristic temperature $\hbar\omega/k_B$ decides whether an oscillator is quantum or classical at a given temperature:

| System | $\omega/2\pi$ | $\hbar\omega/k_B$ | $\bar n$ at the stated $T$ |
|---|---|---|---|
| Earth's mode $_0S_2$ | 0.309 mHz | $1.5\times10^{-14}$ K | $2\times10^{16}$ at 300 K |
| LIGO mirror mode (Applications) | 148 Hz | 7.1 nK | $4\times10^{10}$ at 300 K |
| Aluminium drum (Applications) | 10.56 MHz | 0.51 mK | 29 at 15 mK |
| Superconducting microwave resonator | 6 GHz | 0.29 K | $6\times10^{-7}$ at 20 mK |
| CO stretch | 65.0 THz | 3120 K | $3\times10^{-5}$ at 300 K |

## 8. Phase space: the Wigner function

### 8.1 Definition and properties

A classical statistical state is a probability density on phase space. The closest quantum object is the Wigner function:

$$
W(x,p) = \frac{1}{2\pi\hbar}\int_{-\infty}^{\infty}dy\;\Big\langle x-\frac y2\Big\vert\,\hat\rho\,\Big\vert x+\frac y2\Big\rangle\,e^{ipy/\hbar}.
\tag{8.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $W(x,p)$ | Wigner function | $(\text{J s})^{-1}$ |
| $x$, $p$ | phase-space coordinates (numbers, not operators) | m, kg m/s |
| $y$ | separation between the two position arguments of $\hat\rho$ | m |
| $\langle x'\vert\hat\rho\vert x''\rangle$ | position-space density matrix; equals $\psi(x')\psi^*(x'')$ for a pure state | $\text{m}^{-1}$ |

It is the Fourier transform of the density matrix in the off-diagonal separation $y$. It is real, because $\hat\rho$ is Hermitian, and its marginals are the true probability densities (integrating over $p$ produces $\delta(y)$):

$$
\int W\,dp = \langle x\vert\hat\rho\vert x\rangle, \qquad \int W\,dx = \langle p\vert\hat\rho\vert p\rangle, \qquad \iint W\,dx\,dp = 1 .
\tag{8.2}
$$

The overlap of two states is the overlap of their Wigner functions:

$$
\operatorname{Tr}(\hat\rho_1\hat\rho_2) = 2\pi\hbar\iint W_1(x,p)\,W_2(x,p)\,dx\,dp .
\tag{8.3}
$$

- $\hat\rho_{1,2}$, $W_{1,2}$: two density operators and their Wigner functions; for pure states the left side is $\lvert\langle\psi_1\vert\psi_2\rangle\rvert^2$.

Two orthogonal pure states have zero overlap, so $W_1W_2$ integrates to zero, and since neither vanishes identically at least one of them takes negative values. **$W$ is not a probability density**; it is called a quasi-probability distribution. It is also bounded, $\lvert W\rvert\le1/\pi\hbar$ (shown below), so it cannot be concentrated in a phase-space area much smaller than $\hbar$.

**Dynamics.** For a Hamiltonian at most quadratic in $\hat x,\hat p$, $W$ obeys the classical Liouville equation exactly. For the oscillator, by (4.1), it rotates rigidly: $W(x,p,t)=W\big(x\cos\omega t-\tfrac{p}{m\omega}\sin\omega t,\;p\cos\omega t+m\omega x\sin\omega t,\;0\big)$. A general potential adds corrections proportional to $\hbar^2V'''\,\partial_p^3W$ and higher. In a harmonic system all of the quantum mechanics is in the initial condition.

### 8.2 Gaussian states

It is convenient to label phase-space points by the complex number

$$
\beta = \frac{x}{2x_{\rm zpf}} + i\,\frac{p}{2p_{\rm zpf}}, \qquad dx\,dp = 2\hbar\,d^2\beta,
\tag{8.4}
$$

- $\beta$: dimensionless phase-space coordinate, defined so that the coherent state $\lvert\alpha\rangle$ is centred at $\beta=\alpha$.

Inserting the Gaussian wavefunctions into (8.1) gives, for a coherent state and for a thermal state,

$$
W_{\alpha}(\beta) = \frac{1}{\pi\hbar}\,e^{-2\lvert\beta-\alpha\rvert^2},
\qquad
W_{\rm th}(\beta) = \frac{1}{\pi\hbar\,(2\bar n+1)}\,\exp\!\left(-\frac{2\lvert\beta\rvert^2}{2\bar n+1}\right).
\tag{8.5}
$$

The vacuum is a round Gaussian of r.m.s. width $x_{\rm zpf}$ in $x$ and $p_{\rm zpf}$ in $p$; a coherent state is the same blob displaced; a thermal state is a broader blob; a squeezed vacuum is an ellipse of the same area, $W\propto\exp[-2(e^{2r}(\operatorname{Re}\beta)^2+e^{-2r}(\operatorname{Im}\beta)^2)]$. All are positive. Hudson's theorem (1974) states that these are the only such pure states: the Wigner function of a pure state is non-negative if and only if the wavefunction is a Gaussian.

### 8.3 Parity, number states and negativity

At the origin, (8.1) gives $W(0,0)=\frac{1}{\pi\hbar}\int ds\,\langle -s\vert\hat\rho\vert s\rangle$ after substituting $y=2s$. The parity operator $\hat\Pi=(-1)^{\hat n}$ acts as $\hat\Pi\lvert s\rangle=\lvert -s\rangle$, so this is $\operatorname{Tr}(\hat\rho\,\hat\Pi)/\pi\hbar$. Displacing the state by $-\beta$ moves the point $\beta$ to the origin, hence

$$
W(\beta) = \frac{1}{\pi\hbar}\operatorname{Tr}\!\big[\hat\rho\;\hat D(\beta)\,\hat\Pi\,\hat D^\dagger(\beta)\big].
\tag{8.6}
$$

- $\hat\Pi=(-1)^{\hat n}$: parity operator, eigenvalues $\pm1$ (dimensionless).

The Wigner function at $\beta$ is the mean number parity after the state has been displaced by $-\beta$. This proves the bound $\lvert W\rvert\le1/\pi\hbar$ and is how $W$ is measured for trapped ions and cavity fields (Applications).

For a number state, (8.6) with $\hat\Pi\hat D^\dagger(\beta)\hat\Pi=\hat D(\beta)$ gives $W_n=\frac{(-1)^n}{\pi\hbar}\langle n\vert\hat D(2\beta)\vert n\rangle$. Using the normally ordered form (5.5) and expanding both exponentials, $\langle n\vert e^{\gamma\hat a^\dagger}e^{-\gamma^*\hat a}\vert n\rangle=\sum_{k}\binom{n}{k}\frac{(-\lvert\gamma\rvert^2)^k}{k!}=L_n(\lvert\gamma\rvert^2)$, so

$$
W_n(\beta) = \frac{(-1)^n}{\pi\hbar}\;e^{-2\lvert\beta\rvert^2}\,L_n\!\big(4\lvert\beta\rvert^2\big).
\tag{8.7}
$$

- $L_n$: Laguerre polynomial, $L_0=1$, $L_1(z)=1-z$, $L_2(z)=1-2z+\tfrac12z^2$; $\gamma$ is a dummy complex amplitude.

$W_n$ is rotationally symmetric, has $n$ circular nodal lines, and at the origin equals $(-1)^n/\pi\hbar$, for odd $n$ the most negative value any state can have (Figure 3). For $\lvert1\rangle$, $W_1\propto(4\lvert\beta\rvert^2-1)e^{-2\lvert\beta\rvert^2}$ is negative inside the circle $\lvert\beta\rvert=\tfrac12$.

**Superpositions.** For the "cat" state $\lvert{\rm cat}\rangle=(\lvert\gamma\rangle+\lvert-\gamma\rangle)/\mathcal N$ with real $\gamma$ and $\mathcal N^2=2(1+e^{-2\gamma^2})$,

$$
W_{\rm cat}(\beta) = \frac{1}{\pi\hbar\,\mathcal N^2}\Big[e^{-2\lvert\beta-\gamma\rvert^2}+e^{-2\lvert\beta+\gamma\rvert^2}+2\,e^{-2\lvert\beta\rvert^2}\cos\!\big(4\gamma\operatorname{Im}\beta\big)\Big].
\tag{8.8}
$$

- $\gamma$: amplitude of each component of the superposition (dimensionless, real); $\mathcal N$: normalisation constant.

There are two blobs at $\pm\gamma$, as for a classical mixture, plus an interference term midway between them that oscillates in the momentum direction with period $h/\Delta x$, where $\Delta x=4x_{\rm zpf}\gamma$ is the separation of the components. The 50/50 mixture of $\lvert\gamma\rangle$ and $\lvert-\gamma\rangle$ has the same blobs and no fringes: the fringes are the whole difference between "both" and "one or the other". They become finer as the separation grows, which is why any coupling to an environment destroys them quickly ([Module 14](../14-open-systems-decoherence/README.md)).

**What negativity means.** A state with $W\ge0$, evolving under quadratic Hamiltonians and measured in $x$ or $p$, can be simulated by classical random variables, so negativity is necessary for any quantum advantage in such systems. It has nothing to do with large quantum numbers: $\lvert1\rangle$ already reaches the most negative value any state can have. Nor is positivity the same as classicality: a squeezed state has $W>0$ and noise below the zero-point level, which no mixture of coherent states can have.

## 9. The forced oscillator, solved exactly

Let a classical time-dependent force act on the oscillator:

$$
\hat H(t) = \hbar\omega\big(\hat a^\dagger\hat a+\tfrac12\big) - F(t)\,\hat x .
\tag{9.1}
$$

- $F(t)$: external force, a prescribed real function of time (N), acting for $0<t<t_f$.

The Heisenberg equation is $d\hat a/dt=(i/\hbar)[\hat H,\hat a]$. Using $[\hat x,\hat a]=x_{\rm zpf}[\hat a^\dagger,\hat a]=-x_{\rm zpf}$,

$$
\frac{d\hat a}{dt} = -i\omega\,\hat a + \frac{i\,x_{\rm zpf}}{\hbar}\,F(t),
\tag{9.2}
$$

a linear first-order equation with an operator-valued initial condition and a c-number source. Its solution is

$$
\hat a(t) = \hat a(0)\,e^{-i\omega t} + \alpha(t), \qquad
\alpha(t) = \frac{i\,x_{\rm zpf}}{\hbar}\int_0^t F(t')\,e^{-i\omega(t-t')}\,dt' .
\tag{9.3}
$$

- $\alpha(t)$: the complex amplitude that a *classical* oscillator, starting at rest, would have under the same force (dimensionless number).

The force adds a number to the operator and does nothing else. Suppose the oscillator starts in its ground state, $\hat a(0)\lvert0\rangle=0$. Then $\hat a(t)\lvert0\rangle=\alpha(t)\lvert0\rangle$ in the Heisenberg picture, which in the Schrödinger picture says $\hat a\,\lvert\psi(t)\rangle=\alpha(t)\lvert\psi(t)\rangle$: **the state is the coherent state $\lvert\alpha(t)\rangle$ at every instant**, up to a phase. After the force has ended,

$$
\bar n = \lvert\alpha\rvert^2 = \frac{\lvert\tilde F(\omega)\rvert^2}{2m\hbar\omega} = \frac{E_{\rm cl}}{\hbar\omega},
\qquad \tilde F(\omega) = \int_{-\infty}^{\infty}F(t)\,e^{i\omega t}\,dt ,
\tag{9.4}
$$

$$
P(0\to n) = e^{-\bar n}\,\frac{\bar n^{\,n}}{n!}.
\tag{9.5}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\tilde F(\omega)$ | spectrum of the force at the oscillator frequency (unnormalised transform, used only here) | N s |
| $E_{\rm cl}=\lvert\tilde F(\omega)\rvert^2/2m$ | work the same force does on a classical oscillator initially at rest | J |
| $P(0\to n)$ | probability that the oscillator ends with $n$ quanta | dimensionless |

Four remarks.

- The result is exact for a force of any strength and time dependence. First-order perturbation theory ([Module 08](../08-time-dependent-dynamics/README.md)) would give $P(0\to1)\approx\bar n$, the small-$\bar n$ limit of (9.5).
- Only the Fourier component of the force at $\omega$ matters, and the mean energy gained is exactly the classical work; the quantum content is the Poisson scatter. A force varying slowly compared with $1/\omega$ leaves the oscillator in its ground state: the adiabatic theorem in its simplest instance.
- For an arbitrary initial state the evolution operator is, up to a phase, $\hat D(\alpha(t))\,e^{-i\hat H_0t/\hbar}$, with $\hat H_0$ the unforced Hamiltonian.
- This is why classical sources produce coherent states: an antenna driven by a classical current and an earthquake exciting a normal mode both realise (9.1) mode by mode.

**Impulsive momentum transfer.** When the oscillator absorbs or emits a particle of momentum $\hbar k$ in a time short compared with $1/\omega$, its state is multiplied by

$$
e^{ik\hat x} = \hat D(i\eta), \qquad \eta = k\,x_{\rm zpf} = \sqrt{\frac{E_R}{\hbar\omega}}, \qquad E_R = \frac{\hbar^2k^2}{2m}.
\tag{9.6}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $k$ | wavenumber of the absorbed or emitted photon (or of the momentum transfer in scattering) | rad/m |
| $\eta$ | Lamb–Dicke parameter | dimensionless |
| $E_R$ | recoil energy a free particle of mass $m$ would take up | J |

Starting from the ground state, the probability that no vibrational quantum is excited is $e^{-\eta^2}=e^{-k^2x_{\rm zpf}^2}$, and the distribution over $n$ is Poissonian with mean $\eta^2$. For a thermal state the mean of the kick operator is $\langle e^{ik\hat x}\rangle=e^{-k^2\langle\hat x^2\rangle/2}$, with $\langle\hat x^2\rangle$ from (7.3), because $\hat x$ has a Gaussian distribution; its square, $e^{-k^2\langle\hat x^2\rangle}$, is the fraction of the scattered or emitted intensity that stays coherent with the unrecoiled wave. For an atom in a crystal, whose displacement is shared among very many modes each receiving a small kick, the same expression is the probability that no phonon at all is created or absorbed (Problem 8). (For a single hot oscillator the probability that $n$ is unchanged is somewhat larger, $e^{-\eta^2(2\bar n+1)}I_0\big(2\eta^2\sqrt{\bar n(\bar n+1)}\big)$ with $I_0$ the modified Bessel function; the two agree to first order in $\eta^2$.) Three famous results are this one formula:

- the **Mössbauer effect**: a nucleus bound in a solid emits a $\gamma$-ray without recoil energy loss with this probability (the recoil-free fraction);
- the **Debye–Waller factor**: the same expression reduces Bragg-peak intensities in X-ray and neutron diffraction through thermal and zero-point motion;
- the **Lamb–Dicke regime** of trapped ions, $\eta\ll1$: a photon is absorbed mostly without changing the motional state, and the weak sidebands at $\pm\omega$, of relative strength $\eta^2 n$ and $\eta^2(n+1)$, make sideband cooling possible (Worked example 2).

## 10. Coupled oscillators, normal modes and phonons

### 10.1 Many oscillators are many independent oscillators

Consider $N$ degrees of freedom with a quadratic potential energy, $\hat H=\sum_j\hat p_j^2/2m_j+\tfrac12\sum_{jl}V_{jl}\hat u_j\hat u_l$. The classical normal-mode transformation is a linear canonical change of variables to coordinates $\hat Q_s$ and momenta $\hat P_s$ that diagonalises $V_{jl}/\sqrt{m_jm_l}$. It preserves the commutators, $[\hat Q_s,\hat P_{s'}]=i\hbar\delta_{ss'}$, so each mode is an independent oscillator with its own ladder operators:

$$
\hat H = \sum_{s}\hbar\omega_s\left(\hat a_s^\dagger\hat a_s+\tfrac12\right),
\qquad [\hat a_s,\hat a_{s'}^\dagger]=\delta_{ss'},\quad [\hat a_s,\hat a_{s'}]=0 .
\tag{10.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\hat u_j$, $\hat p_j$, $m_j$ | displacement, momentum and mass of degree of freedom $j$ | m, kg m/s, kg |
| $V_{jl}$ | force-constant (stiffness) matrix, real symmetric, non-negative | N/m |
| $\omega_s$ | frequency of normal mode $s$: $\omega_s^2$ are the eigenvalues of $V_{jl}/\sqrt{m_jm_l}$ | rad/s |
| $\hat a_s$ | annihilation operator of mode $s$ | dimensionless |

The eigenstates are labelled by occupation numbers $\{n_s\}$ with energy $\sum_s\hbar\omega_s(n_s+\tfrac12)$. A quantum of a normal mode of an elastic medium is a **phonon**. Mode shapes and frequencies are inherited from the classical problem; everything quantum is Sections 2–9 applied mode by mode.

### 10.2 The one-dimensional chain

Take $N$ equal masses on a ring, joined to their neighbours by identical springs:

$$
\hat H = \sum_{j=1}^{N}\frac{\hat p_j^2}{2m} + \frac{K}{2}\sum_{j=1}^{N}\big(\hat u_{j+1}-\hat u_j\big)^2, \qquad \hat u_{N+1}\equiv\hat u_1 .
\tag{10.2}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\hat u_j$ | displacement of atom $j$ from its equilibrium position $jd$ | m |
| $d$ | lattice spacing | m |
| $K$ | spring constant between neighbours | N/m |

Translation invariance makes the normal modes plane waves. Define

$$
\hat u_j = \frac{1}{\sqrt N}\sum_k\hat Q_k\,e^{ikjd}, \qquad \hat p_j = \frac{1}{\sqrt N}\sum_k\hat P_k\,e^{-ikjd},
\qquad k = \frac{2\pi\nu}{Nd},\;\; \nu = -\tfrac N2+1,\ldots,\tfrac N2 ,
\tag{10.3}
$$

- $\hat Q_k$, $\hat P_k$: normal coordinates and momenta, with $\hat Q_k^\dagger=\hat Q_{-k}$ and $[\hat Q_k,\hat P_{k'}]=i\hbar\delta_{kk'}$; $k$ is the wavenumber, restricted to the first Brillouin zone $-\pi/d<k\le\pi/d$; $\nu$ is an integer.

Substituting, the spring term becomes $\tfrac K2\sum_k\lvert e^{ikd}-1\rvert^2\hat Q_k\hat Q_{-k}$, so $\hat H=\sum_k\big[\hat P_k\hat P_{-k}/2m+\tfrac12m\omega_k^2\hat Q_k\hat Q_{-k}\big]$ with the dispersion relation

$$
\omega_k = 2\sqrt{\frac{K}{m}}\;\Big\lvert\sin\frac{kd}{2}\Big\rvert
\;\xrightarrow{\;kd\ll1\;}\; c\,\lvert k\rvert, \qquad c = d\sqrt{K/m} .
\tag{10.4}
$$

- $c$: long-wavelength sound speed (m/s). In continuum language the linear density is $m/d$ and the stiffness is $Kd$, so $c=\sqrt{\text{stiffness}/\text{density}}$ as for any elastic wave.

This is the classical result: non-dispersive elastic waves at long wavelength, and a maximum frequency $2\sqrt{K/m}$ at the zone boundary, where the group velocity vanishes. Now introduce, for each $k\neq0$,

$$
\hat a_k = \sqrt{\frac{m\omega_k}{2\hbar}}\left(\hat Q_k+\frac{i}{m\omega_k}\hat P_{-k}\right),
\qquad
\hat H = \sum_{k\ne0}\hbar\omega_k\left(\hat a_k^\dagger\hat a_k+\tfrac12\right)+\frac{\hat P_0^2}{2m},
\tag{10.5}
$$

and invert to obtain the displacement of atom $j$ as a sum over phonon modes:

$$
\hat u_j = \sum_{k\neq0}\sqrt{\frac{\hbar}{2Nm\,\omega_k}}\;\Big(\hat a_k\,e^{ikjd}+\hat a_k^\dagger\,e^{-ikjd}\Big) + \frac{\hat Q_0}{\sqrt N}.
\tag{10.6}
$$

- $\hat a_k$: annihilation operator for a phonon of wavenumber $k$; the prefactor $\sqrt{\hbar/2Nm\omega_k}$ is the zero-point amplitude of a mode of modal mass $Nm$. $\hat Q_0/\sqrt N$ is the centre-of-mass displacement: the $k=0$ "mode" has no restoring force and is a free particle, not an oscillator.

Read (10.6) against Section 9: a force applied to the lattice displaces each $\hat a_k$ by a number, so a classical source creates a coherent state in every mode it excites, and $\langle\hat u_j\rangle$ is then the classical elastic wave. With $jd\to x$, (10.6) is the mode expansion of a quantised elastic displacement field. The scalar field of [Module 19](../19-free-quantum-fields/README.md) is the same expression with the lattice spacing taken to zero, and the particles of quantum field theory are its phonons.

A phonon carries energy $\hbar\omega_k$ and crystal momentum $\hbar k$, defined only modulo $2\pi\hbar/d$. It is a quantum of a delocalised mode, not an object attached to an atom. And the ground state of the chain is not a product of single-atom ground states: for large $N$ the zero-point energy per atom is $(2/\pi)\hbar\sqrt{K/m}$, the zero-point variance of a bond length is $\langle(\hat u_{j+1}-\hat u_j)^2\rangle=2\hbar/(\pi\sqrt{Km})$, and displacements of distant atoms are correlated (Problem 10, script 04).

### 10.3 Why seismology is classical

For a standing mode of amplitude $A$, define the modal mass $M$ by writing the mode's energy as $E=\tfrac12M\omega^2A^2$. The number of quanta is then

$$
n = \frac{E}{\hbar\omega} = \frac{M\omega A^2}{2\hbar} = \left(\frac{A}{2x_{\rm zpf}}\right)^{\!2},
\qquad x_{\rm zpf} = \sqrt{\frac{\hbar}{2M\omega}} .
\tag{10.7}
$$

- $A$: displacement amplitude of the mode at the reference point used to define $M$ (m); $M$: modal (effective) mass (kg).

Worked example 4 evaluates this for the Earth's gravest mode after a great earthquake: $n\sim10^{47}$, relative quantum noise $n^{-1/2}\sim10^{-24}$, zero-point amplitude $10^{-28}$ m. Even unexcited, this mode in equilibrium at any terrestrial temperature holds $k_BT/\hbar\omega\gtrsim10^{16}$ quanta, and a 1 Hz mode still holds $6\times10^{12}$ at 300 K. Seismology is classical because $\hbar\omega$ of a mHz or Hz mode is 13 to 17 orders of magnitude below $k_BT$, and because sources and seismometers couple linearly to displacement and so create and measure coherent states.

### 10.4 Entanglement in the ground state

Take two identical oscillators coupled by a spring, $\hat H=\sum_{j=1,2}\big(\hat p_j^2/2m+\tfrac12m\omega^2\hat x_j^2\big)+\tfrac12K(\hat x_1-\hat x_2)^2$. The normal coordinates are $\hat x_\pm=(\hat x_1\pm\hat x_2)/\sqrt2$ with frequencies $\omega_+=\omega$ (centre of mass) and $\omega_-=\sqrt{\omega^2+2K/m}$ (relative motion). The ground state is a product of Gaussians in $x_+$ and $x_-$, and because $\omega_+\ne\omega_-$ it is *not* a product of functions of $x_1$ and $x_2$. Oscillator 1 alone is in a mixed state. Using $\hat x_1=(\hat x_++\hat x_-)/\sqrt2$ and (2.7),

$$
\langle\hat x_1^2\rangle = \frac{\hbar}{4m}\Big(\frac{1}{\omega_+}+\frac{1}{\omega_-}\Big),\quad
\langle\hat p_1^2\rangle = \frac{\hbar m}{4}\big(\omega_++\omega_-\big),\quad
\frac{2}{\hbar}\sqrt{\langle\hat x_1^2\rangle\langle\hat p_1^2\rangle} = \frac{\omega_++\omega_-}{2\sqrt{\omega_+\omega_-}} \equiv 2\bar n_1+1 .
\tag{10.8}
$$

- $\hat x_{1,2}$, $\hat p_{1,2}$: positions and momenta of the two oscillators (m, kg m/s); $K$: constant of the coupling spring (N/m).
- $\omega_\pm$: normal-mode angular frequencies of the centre-of-mass ($+$) and relative ($-$) coordinates (rad/s).
- $\bar n_1$: effective thermal occupation of oscillator 1 when oscillator 2 is ignored (dimensionless).

A Gaussian state with zero means and these variances is a thermal state (compare (7.3)) with occupation $\bar n_1$, and its entropy (7.5) is the entanglement entropy between the two oscillators ([Module 13](../13-density-matrices-entanglement/README.md)). It vanishes only for $K=0$. A subsystem of a pure ground state looks thermal: this is the seed of the area law for entanglement entropy and of the Unruh effect ([Module 27](../27-entanglement-in-field-theory/README.md)). Script 04 extends the calculation to a block of atoms in a chain.

## 11. Heat capacity of solids

A crystal of $N$ atoms has $3N$ normal modes. By (7.4) and (10.1),

$$
C_V = k_B\sum_{s=1}^{3N}f_E\!\Big(\frac{\hbar\omega_s}{k_BT}\Big) = k_B\int_0^\infty g(\omega)\,f_E\!\Big(\frac{\hbar\omega}{k_BT}\Big)\,d\omega .
\tag{11.1}
$$

- $C_V$: heat capacity at constant volume (J/K); $g(\omega)$: density of vibrational states, with $\int g\,d\omega=3N$ (s/rad).

At $k_BT\gg\hbar\omega_{\max}$ every $f_E\to1$ and $C_V=3Nk_B$, the classical Dulong–Petit value ($3R=24.94$ J mol⁻¹ K⁻¹ per mole of atoms, $R$ the gas constant). The whole temperature dependence is a quantum effect.

**Einstein model (1907).** All modes have one frequency $\omega_E$: $C_V=3Nk_Bf_E(\theta_E/T)$ with $\theta_E=\hbar\omega_E/k_B$. It captures the freezing-out but falls exponentially at low $T$, faster than observed, for want of low-frequency modes.

**Debye model (1912).** Replace the true spectrum by that of an isotropic elastic continuum, correct at long wavelength, and cut it off so that the number of modes is right. Counting standing waves in a volume $V$ for one longitudinal and two transverse branches,

$$
g(\omega) = \frac{V\omega^2}{2\pi^2}\Big(\frac{1}{v_P^3}+\frac{2}{v_S^3}\Big) = \frac{3V\omega^2}{2\pi^2v_D^3}\quad(\omega<\omega_D), \qquad
\int_0^{\omega_D}g\,d\omega = 3N \;\Rightarrow\; \omega_D = v_D\big(6\pi^2n_{\rm at}\big)^{1/3},
\tag{11.2}
$$

$$
\theta_D = \frac{\hbar\omega_D}{k_B} = \frac{\hbar v_D}{k_B}\big(6\pi^2n_{\rm at}\big)^{1/3}, \qquad \frac{3}{v_D^3} = \frac{1}{v_P^3}+\frac{2}{v_S^3}.
\tag{11.3}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $v_P$, $v_S$ | compressional and shear wave speeds (isotropic aggregate) | m/s |
| $v_D$ | Debye mean velocity; dominated by $v_S$ | m/s |
| $n_{\rm at}=N/V$ | number density of atoms (not formula units) | $\text{m}^{-3}$ |
| $\omega_D$, $\theta_D$ | Debye cutoff frequency and Debye temperature | rad/s, K |

The Debye temperature is fixed by two velocities and a density. Inserting (11.2) into (11.1),

$$
C_V = 3Nk_B\,f_D\!\Big(\frac{\theta_D}{T}\Big), \qquad f_D(z) = \frac{3}{z^3}\int_0^{z}\frac{t^4e^t}{(e^t-1)^2}\,dt ,
\tag{11.4}
$$

$$
C_V \simeq \frac{12\pi^4}{5}\,Nk_B\Big(\frac{T}{\theta_D}\Big)^{3}\quad (T\ll\theta_D), \qquad
C_V\simeq 3Nk_B\Big[1-\frac{1}{20}\Big(\frac{\theta_D}{T}\Big)^{2}\Big]\quad(T\gtrsim\theta_D).
\tag{11.5}
$$

- $f_D$: Debye function (dimensionless), with $f_D(1)=0.952$; $z$ and $t$ are dimensionless dummy variables.

The $T^3$ law has a simple reading: only modes with $\hbar\omega\lesssim k_BT$ are excited, their number is proportional to the volume of a sphere of radius $k_BT/\hbar v_D$ in wavevector space, and each contributes about $k_B$.

**Real minerals.** Script 03 evaluates (11.3) from ambient-pressure aggregate velocities:

| Mineral | $v_P$ (km/s) | $v_S$ (km/s) | $\rho$ (kg/m³) | $v_D$ (km/s) | $\theta_D$ (K) | $\omega_D/2\pi$ (THz) |
|---|---|---|---|---|---|---|
| MgO (periclase) | 9.71 | 6.05 | 3584 | 6.67 | 943 | 19.6 |
| Mg₂SiO₄ (forsterite) | 8.59 | 5.02 | 3222 | 5.57 | 760 | 15.8 |
| Fe (bcc, α) | 5.94 | 3.23 | 7874 | 3.60 | 472 | 9.8 |

These agree within a percent with the elastic Debye temperatures quoted in the mineral-physics literature (about 945, 760 and 470 K). Against calorimetry (Figure 6) the model does well in outline and less well in detail:

- The elastic $\theta_D$ is exact only as $T\to0$, where only long-wavelength acoustic modes are excited. For MgO at 100–300 K the measured heat capacity corresponds to $\theta_D\approx765$ K, not 943 K; with the elastic value the model is 43% too low at 100 K and 13% too low at 298 K. Real acoustic branches flatten towards the zone boundary, as in (10.4), and together with the optical branches put more modes at low frequency than the Debye $\omega^2$ law does.
- Measurements give $C_p$. The difference $C_p-C_V=\alpha^2K_TVT$ (thermal expansivity $\alpha$, isothermal bulk modulus $K_T$, molar volume $V$) is 1.4% for MgO at 298 K and grows with $T$, which is why measured values exceed $3Nk_B$ at high temperature.
- Metals add an electronic term linear in $T$ ([Module 11](../11-identical-particles/README.md)); iron also a magnetic one, growing towards its Curie point at 1043 K.

A geophysical corollary: the mantle and core are well above their Debye temperatures, so the lattice heat capacity of the deep Earth is within a few percent of the classical value, with (11.5) giving the correction. Room-temperature mineral physics is in the quantum regime: MgO at 298 K has only 73% of its classical heat capacity.

## Worked examples

### Example 1. Vibrations of CO and HCl

*Given.* Spectroscopic constants from the NIST Chemistry WebBook (Huber and Herzberg): for $^{12}\mathrm{C}^{16}\mathrm{O}$, harmonic wavenumber $\omega_e=2169.81$ cm⁻¹ and anharmonicity $\omega_ex_e=13.29$ cm⁻¹; for $\mathrm{H}^{35}\mathrm{Cl}$, $\omega_e=2990.95$ cm⁻¹ and $\omega_ex_e=52.82$ cm⁻¹. (Spectroscopists' $\omega_e$ is a wavenumber; the angular frequency is $\omega=2\pi c\,\omega_e$.) Vibrational term values are $G(v)=\omega_e(v+\tfrac12)-\omega_ex_e(v+\tfrac12)^2$, with $v$ the vibrational quantum number.

*Force constant and zero-point motion.* The relative coordinate of a diatomic is an oscillator with the reduced mass $\mu=m_1m_2/(m_1+m_2)$. For CO, $\mu=6.856$ u and $\omega=4.087\times10^{14}$ rad/s, so the force constant is $\mu\omega^2=1902$ N/m, $\hbar\omega=0.269$ eV and $x_{\rm zpf}=\sqrt{\hbar/2\mu\omega}=3.37$ pm, 3.0% of the 112.8 pm bond length. For HCl, $\mu=0.9796$ u, the force constant is $516$ N/m, $\hbar\omega=0.371$ eV and $x_{\rm zpf}=7.59$ pm (6.0% of 127.5 pm). The triple bond is nearly four times stiffer; HCl's higher frequency comes from the light proton.

*Spectrum.* The harmonic model predicts one infrared line at $\omega_e$. The fundamental is actually at $G(1)-G(0)=\omega_e-2\omega_ex_e$: 2143.2 cm⁻¹ for CO (observed 2143.27 cm⁻¹, wavelength 4.67 µm) and 2885.3 cm⁻¹ for HCl (observed 2885.98; the next anharmonic constant supplies the difference). The first overtone of CO, at $2\omega_e-6\omega_ex_e=4259.9$ cm⁻¹, is forbidden for a harmonic oscillator by (2.8) and correspondingly weak. Script 01 reproduces these levels from a Morse potential.

*Isotope effect.* Replacing H by D changes only $\mu$ (to 1.904 u), so $\omega_e$ scales by $\sqrt{\mu_{\rm HCl}/\mu_{\rm DCl}}=0.7172$ and $\omega_ex_e$ by its square, giving $\omega_e=2145.1$ cm⁻¹ and a fundamental at 2090.8 cm⁻¹ (observed 2091.1). The zero-point energies differ by 417 cm⁻¹ = 52 meV, about $2k_BT$ at room temperature, which is why hydrogen isotopes fractionate so strongly.

### Example 2. A trapped $^9\mathrm{Be}^+$ ion

*Given.* In the NIST experiments of Monroe et al. (1995) and Meekhof et al. (1996), a single $^9\mathrm{Be}^+$ ion ($m=9.012$ u) was confined with $\omega/2\pi=11.2$ MHz along one axis and addressed by two Raman laser beams at 313 nm crossing at right angles, so the momentum transfer is $\hbar k$ with $k=\sqrt2\,(2\pi/313\ \text{nm})$.

*Scales.* $x_{\rm zpf}=\sqrt{\hbar/2m\omega}=7.08$ nm and $\hbar\omega/k_B=0.54$ mK. At room temperature the mode would hold $5.6\times10^5$ quanta; Doppler laser cooling reaches about 0.5 mK, $\bar n$ of order one.

*Lamb–Dicke parameter.* $\eta=kx_{\rm zpf}=0.201$ (the papers quote 0.202), so by (9.6) a Raman transition leaves the motional ground state unchanged with probability $e^{-\eta^2}=0.96$. Tuning the lasers one trap frequency below the carrier selects the weak "red sideband" process that removes one quantum per cycle; repeated, this pumped the ion to $\bar n\approx0.02$ along that axis, i.e. $P(0)=1/(1+\bar n)=0.98$ and $T=\hbar\omega/[k_B\ln(1+1/\bar n)]=0.14$ mK.

*Making a coherent state.* Apply a uniform electric field $E_0\cos\omega t$ along the trap axis for a time $\tau\gg1/\omega$. The force is $F=eE_0\cos\omega t$, with $e$ the elementary charge, and in (9.3) only the co-rotating half of the cosine accumulates: $\lvert\alpha\rvert=x_{\rm zpf}\,eE_0\tau/2\hbar$. With $E_0=0.1$ V/m and $\tau=10$ µs, $\lvert\alpha\rvert=5.4$ and $\bar n=29$, an oscillation of amplitude $2x_{\rm zpf}\lvert\alpha\rvert=76$ nm. Meekhof et al. prepared coherent states this way, along with number and squeezed states, and read out $P(n)$ from the $n$-dependence of the sideband Rabi frequency.

### Example 3. Heat capacity of MgO from its seismic velocities

*Given.* Periclase at ambient conditions: $v_P=9.71$ km/s, $v_S=6.05$ km/s, $\rho=3584$ kg/m³, molar mass $M_{\rm mol}=40.304$ g/mol, two atoms per formula unit. NIST-JANAF calorimetry: $C_p=7.80$, $26.68$ and $37.11$ J mol⁻¹ K⁻¹ at 100, 200 and 298.15 K.

*Debye temperature.* With $N_A$ the Avogadro constant, $n_{\rm at}=2N_A\rho/M_{\rm mol}=1.071\times10^{29}$ m⁻³ and $(6\pi^2n_{\rm at})^{1/3}=1.851\times10^{10}$ rad/m, a shortest wavelength of 3.4 Å. From (11.3), $v_D=6.67$ km/s and $\theta_D=943$ K.

*Room temperature.* The classical value is $6R=49.9$ J mol⁻¹ K⁻¹. With $\theta_D/T=3.16$, $f_D=0.636$ and $C_V=31.7$ J mol⁻¹ K⁻¹. The measured $C_p$ less the dilation term of 0.5 gives $C_V=36.6$: the elastic Debye model is 13% low. Solving $6Rf_D(\theta/T)=36.6$ gives $\theta=768$ K, and the same exercise at 100 K and 200 K gives 762 K and 763 K. A single Debye temperature near 765 K fits the data from 100 to 1000 K within about 2% (Figure 6). The Debye *form* works well; the temperature that works is not the one long-wavelength elasticity predicts. When a Debye temperature is quoted for a mantle mineral, ask how it was obtained.

*Low temperature.* At 10 K, (11.5) with the elastic value (correct in this limit) gives $C_V=4.6$ mJ mol⁻¹ K⁻¹, $10^{-4}$ of the classical value. The excited phonons have wavelengths longer than about $hv_D/k_BT=32$ nm, a hundred lattice spacings: the thermal energy is carried by what a seismologist would recognise as elastic waves.

### Example 4. How many phonons in a seismic normal mode?

*Given.* The mode $_0S_2$ has period 3233 s, so $\omega=1.943\times10^{-3}$ rad/s. Take, as order-of-magnitude inputs, a modal mass $M=10^{24}$ kg (a sixth of the Earth's mass) and a surface amplitude $A=0.1$ mm, representative of the gravest modes after a magnitude-9 earthquake.

*Quanta.* $\hbar\omega=2.05\times10^{-37}$ J $=1.3\times10^{-18}$ eV. The mode energy is $E=\tfrac12M\omega^2A^2=1.9\times10^{10}$ J, and by (10.7) $n=E/\hbar\omega\approx9\times10^{46}$.

*Quantum noise.* The zero-point amplitude is $x_{\rm zpf}=\sqrt{\hbar/2M\omega}=1.6\times10^{-28}$ m, thirteen orders of magnitude smaller than a proton. For a coherent state the relative fluctuations are $n^{-1/2}=3\times10^{-24}$ in energy and $x_{\rm zpf}/A=1.6\times10^{-24}$ in amplitude. A factor of ten in $A$ or $M$ moves $n$ by only one or two of its forty-seven decades.

*Comparison.* Its ground state would require $T\ll\hbar\omega/k_B=1.5\times10^{-14}$ K. In Example 2, $x_{\rm zpf}$ is nanometres and single quanta are routinely resolved. The equations are identical; $\hbar/2M\omega$ differs by 39 orders of magnitude.

## Applications

**Molecular and mineral spectroscopy.** Vibrational frequencies identify bonds, and infrared sounding of atmospheric CO, CO₂ and CH₄ rests on these transitions. Infrared, Raman and inelastic neutron or X-ray spectra of minerals measure the true $g(\omega)$ that replaces the Debye spectrum in accurate thermodynamic models.

**Mössbauer spectroscopy.** The 14.4 keV $\gamma$-ray of $^{57}$Fe has recoil energy $E_R=1.96$ meV, well below $k_B\theta_D$ of iron-bearing solids, so by (9.6) most emissions are recoil-free. The resulting neV linewidth resolves hyperfine structure and is a standard probe of iron valence and spin state in minerals, including in diamond-anvil cells at lower-mantle pressures.

**Trapped ions.** Ground-state cooling of a trapped ion was first achieved by Diedrich et al. (1989) and extended to three dimensions by Monroe et al. (1995). Meekhof et al. (1996) prepared number, coherent, squeezed and thermal states of motion, and Leibfried et al. (1996) reconstructed the Wigner function of $\lvert1\rangle$ and found it negative at the origin, as (8.7) requires.

**Cavity and circuit QED.** A mode of a superconducting microwave cavity has $\hbar\omega/k_B$ between 0.3 K (6 GHz circuits) and 2.5 K (the 51 GHz cavities of the Paris group, with 0.05 thermal photons at 0.8 K). Coupled to an atom or a superconducting qubit, it can be prepared in number and cat states and its Wigner function measured by the displaced-parity method of (8.6). Deléglise et al. (2008) recorded the fringes of (8.8) decaying as a cat state decohered; Hofheinz et al. (2009) synthesised arbitrary superpositions of number states in a circuit; Vlastakis et al. (2013) made cat states of about 100 photons.

**Optomechanics and ground-state cooling.** A 6 GHz acoustic resonator reaches its ground state in a dilution refrigerator ($\bar n<0.07$; O'Connell et al. 2010). Lower-frequency devices need sideband cooling, the mechanical analogue of Example 2: Teufel et al. (2011) cooled a 10.56 MHz aluminium drum of 48 pg to $\bar n=0.34$, and Chan et al. (2011) a 3.68 GHz silicon nanobeam from 20 K to $\bar n=0.85$. Delić et al. (2020) cooled the centre-of-mass motion of an optically levitated silica sphere 143 nm in diameter to $\bar n=0.43$ in a room-temperature apparatus, and in 2023 Bild et al. prepared cat states of a 16 µg bulk acoustic resonator.

**LIGO.** The differential motion of LIGO's four 40 kg mirrors behaves as a 10 kg oscillator. Whittle et al. (2021) used feedback to make it a 148 Hz oscillator and cool it to an effective temperature of 77 nK, a mean occupation of 10.8, for which $x_{\rm zpf}=7.5\times10^{-20}$ m. The detector itself is limited by oscillator quantum noise: photon shot noise and radiation-pressure noise on the mirrors trade off to give the free-mass standard quantum limit on strain noise, $\sqrt{8\hbar/(M\Omega^2L^2)}$ for mirror mass $M$, arm length $L$ and signal angular frequency $\Omega$, or $1.8\times10^{-24}\ \text{Hz}^{-1/2}$ at 100 Hz for $M=40$ kg and $L=4$ km. Since 2019 both detectors have injected squeezed vacuum (Section 6) to reduce shot noise, and with frequency-dependent squeezing Jia et al. (2024) reported quantum noise at LIGO Livingston up to 3 dB below this limit between 35 and 75 Hz. [Module 17](../17-quantum-metrology-sensing/README.md) derives the limit and how squeezing evades it.

## Computational lab

Run from the repository root, e.g. `.venv/bin/python modules/04-harmonic-oscillator/code/01_fock_space_operators.py`. Each script asserts its results against analytic values.

**`01_fock_space_operators.py`** builds $\hat a$ as a truncated matrix, shows where truncation breaks $[\hat a,\hat a^\dagger]=1$, verifies (2.7), and tests Hermite functions generated by (3.4) against a finite-difference Schrödinger solver, the ladder action (3.1) and the Fourier property (3.5). It then computes the vibrational levels of CO from a Morse potential in the oscillator basis. *Look for:* errors confined to the top of the truncated space; Morse levels converged by $N=30$. *Try:* a double-well potential, and watch the low levels pair into tunnelling doublets ([Module 03](../03-one-dimensional-systems/README.md)).

![Hermite functions and the classical limit](figures/ho_eigenfunctions.png)

*Figure 1. The first five eigenfunctions, and $\lvert\psi_{30}\rvert^2$ against the classical density.*

![CO Morse levels](figures/co_morse_levels.png)

*Figure 2. Harmonic and Morse levels of CO; convergence with basis size.*

**`02_coherent_squeezed_wigner.py`** uses QuTiP to verify the coherent-state relations (5.1)–(5.8), the squeezed-state results (6.2)–(6.5), the thermal-state statistics (7.2) and entropy (7.5), and the Wigner functions (8.5), (8.7) and (8.8) together with the overlap formula (8.3) and the displaced-parity formula (8.6). It then integrates the Schrödinger equation for a pulsed force and confirms (9.3)–(9.5), during the pulse as well as after it. *Look for:* the cat-state fringes that the mixture lacks; the squeezed width oscillating at $2\omega$; unit fidelity of the forced state with the predicted coherent state. *Try:* force the oscillator from $\lvert1\rangle$ and plot the Wigner function (Problem 12 adds damping to the cat).

![Wigner functions](figures/wigner_gallery.png)

*Figure 3. Wigner functions in the coordinates of (8.4); the vacuum peak is $2/\pi$ and blue is negative.*

![Quadrature dynamics](figures/quadrature_dynamics.png)

*Figure 4. Mean position and $\pm\Delta x$ band for coherent and squeezed states.*

![Forced oscillator](figures/forced_oscillator.png)

*Figure 5. A force pulse acting on the ground state: quanta deposited and the final Poisson distribution.*

**`03_debye_heat_capacity.py`** evaluates Debye temperatures from velocities and density, checks the limits (11.5), and compares the model with NIST-JANAF heat capacities of MgO and α-iron, inverting each datum for the Debye temperature it requires. *Look for:* the gap between elastic and calorimetric $\theta_D$ for MgO; iron's $C_p$ exceeding lattice plus electronic terms. *Try:* a Debye acoustic part plus one Einstein optical branch.

![Debye heat capacity](figures/debye_heat_capacity.png)

*Figure 6. Heat capacities of MgO and α-Fe against the models, and the Debye temperature each datum requires.*

**`04_phonon_chain.py`** diagonalises the dynamical matrix of mono- and diatomic chains and checks (10.4), computes zero-point energies and correlations, verifies the one-dimensional Debye law $C\propto T$, tabulates occupation numbers from $_0S_2$ to a 6 GHz circuit, and computes ground-state entanglement: (10.8) for two oscillators, and the entropy of a block of a chain with an added on-site spring. *Look for:* the block entropy saturating once the block exceeds the correlation length $\xi$, with the saturated value growing as $\tfrac13\ln\xi$, the free-boson result of Calabrese and Cardy (2004) derived in [Module 27](../27-entanglement-in-field-theory/README.md). *Try:* remove the on-site spring and study the dependence on block length.

![Phonon dispersion](figures/phonon_dispersion.png)

*Figure 7. Chain dispersion relations and heat capacity.*

![Chain entanglement](figures/chain_entanglement.png)

*Figure 8. Block entanglement entropy in the chain's ground state.*

## Common pitfalls

- **"Large $n$ is the classical limit."** A number state has $\langle\hat x\rangle(t)=0$ and maximal Wigner negativity for any $n$. The classical limit is a coherent state of large amplitude.
- **Confusing $x_{\rm zpf}$ with $\ell$.** They differ by $\sqrt2$ and papers use both. Check with $\langle0\vert\hat x^2\vert0\rangle$.
- **Treating $W$ as a probability density, positivity of $W$ as classicality, or squeezing as a violation of the uncertainty relation.** The marginals of $W$ are probabilities; its values are not. Squeezed states are non-classical with $W>0$, and they satisfy $\Delta x\,\Delta p=\hbar/2$.
- **Mishandling the zero-point term.** It matters for isotope effects, lattice energies and Casimir forces; it drops out of heat capacities and transition frequencies.
- **Treating the $k=0$ mode of a free chain as an oscillator.** It is a free particle; $x_{\rm zpf}\to\infty$ as $\omega\to0$ signals this.
- **Quoting "the" Debye temperature.** Elastic and calorimetric values differ by 20% for MgO; say which.
- **Trusting a truncated Fock space near its edge.** $[\hat a,\hat a^\dagger]=1$ has no finite-dimensional representation (the trace of a commutator of matrices vanishes). Keep populated levels well below the cutoff and test convergence.

## Summary

| Equation | Meaning |
|---|---|
| $\hat H=\hbar\omega(\hat a^\dagger\hat a+\tfrac12)$, $[\hat a,\hat a^\dagger]=1$, $\hat a\lvert n\rangle=\sqrt n\lvert n-1\rangle$ | a ladder of equally spaced levels; all matrix elements follow |
| $x_{\rm zpf}=\sqrt{\hbar/2m\omega}$, $x_{\rm zpf}p_{\rm zpf}=\hbar/2$ | ground-state spreads; the scale at which a mode is quantum |
| $\tilde\psi_n=(-i)^n\psi_n$ | Hermite functions are Fourier eigenfunctions; a quarter period is a Fourier transform |
| $\hat a\lvert\alpha\rangle=\alpha\lvert\alpha\rangle$, $\lvert\alpha\rangle=\hat D(\alpha)\lvert0\rangle\to\lvert\alpha e^{-i\omega t}\rangle$ | coherent state: displaced ground state on a classical orbit, Poisson statistics |
| $\Delta x=x_{\rm zpf}e^{-r}$, $\Delta p=p_{\rm zpf}e^{r}$ | squeezing trades noise between quadratures |
| $\bar n=1/(e^{\hbar\omega/k_BT}-1)$ | thermal occupation; quantum when $k_BT\lesssim\hbar\omega$ |
| $W(\beta)=\operatorname{Tr}[\hat\rho\hat D(\beta)\hat\Pi\hat D^\dagger(\beta)]/\pi\hbar$ | Wigner function as displaced parity; negative for non-Gaussian pure states |
| $\bar n=\lvert\tilde F(\omega)\rvert^2/2m\hbar\omega$ | a classical force makes a coherent state carrying the classical work |
| $f=e^{-k^2\langle\hat x^2\rangle}$ | fraction of events in which a momentum kick $\hbar k$ creates no phonon: Mössbauer, Debye–Waller and Lamb–Dicke factor |
| $\omega_k=2\sqrt{K/m}\,\lvert\sin(kd/2)\rvert$ | phonon dispersion: classical modes, quantised amplitudes |
| $n=(A/2x_{\rm zpf})^2$ | quanta in a mode of amplitude $A$; $10^{47}$ for $_0S_2$ |
| $\theta_D=(\hbar v_D/k_B)(6\pi^2n_{\rm at})^{1/3}$ | Debye temperature from seismic velocities |
| $C_V=3Nk_Bf_D(\theta_D/T)\to\tfrac{12\pi^4}{5}Nk_B(T/\theta_D)^3$ | lattice heat capacity and its $T^3$ limit |

## Further reading

**Textbooks**

- J. J. Sakurai and J. Napolitano, *Modern Quantum Mechanics*, Section 2.3.
- C. Cohen-Tannoudji, B. Diu and F. Laloë, *Quantum Mechanics*, Vol. 1, Chapter V and its complements.
- C. C. Gerry and P. L. Knight, *Introductory Quantum Optics* (Cambridge, 2005): coherent, squeezed and cat states in phase space.
- S. Haroche and J.-M. Raimond, *Exploring the Quantum* (Oxford, 2006): cavity QED and ion traps.
- N. W. Ashcroft and N. D. Mermin, *Solid State Physics*, Chapters 22–23: the harmonic crystal.
- O. L. Anderson, *Equations of State of Solids for Geophysics and Ceramic Science* (Oxford, 1995): Debye temperatures of mantle minerals.
- F. A. Dahlen and J. Tromp, *Theoretical Global Seismology* (Princeton, 1998): the classical normal modes quantised in Section 10.

**Papers**

- R. J. Glauber, "Coherent and incoherent states of the radiation field", Phys. Rev. **131**, 2766 (1963).
- T. H. K. Barron, W. T. Berg and J. A. Morrison, "On the heat capacity of crystalline magnesium oxide", Proc. R. Soc. Lond. A **250**, 70 (1959).
- M. W. Chase, Jr., *NIST-JANAF Thermochemical Tables*, 4th ed., J. Phys. Chem. Ref. Data Monograph 9 (1998).
- D. Leibfried, R. Blatt, C. Monroe and D. Wineland, "Quantum dynamics of single trapped ions", Rev. Mod. Phys. **75**, 281 (2003).
- D. M. Meekhof et al., "Generation of nonclassical motional states of a trapped atom", Phys. Rev. Lett. **76**, 1796 (1996); D. Leibfried et al., "Experimental determination of the motional quantum state of a trapped atom", Phys. Rev. Lett. **77**, 4281 (1996).
- S. Deléglise et al., "Reconstruction of non-classical cavity field states with snapshots of their decoherence", Nature **455**, 510 (2008).
- Other experiments cited: Diedrich et al., Phys. Rev. Lett. **62**, 403 (1989); Monroe et al., Phys. Rev. Lett. **75**, 4011 (1995); Hofheinz et al., Nature **459**, 546 (2009); O'Connell et al., Nature **464**, 697 (2010); Teufel et al., Nature **475**, 359 (2011); Chan et al., Nature **478**, 89 (2011); Vlastakis et al., Science **342**, 607 (2013); Vahlbruch et al., Phys. Rev. Lett. **117**, 110801 (2016); Delić et al., Science **367**, 892 (2020).
- M. Aspelmeyer, T. J. Kippenberg and F. Marquardt, "Cavity optomechanics", Rev. Mod. Phys. **86**, 1391 (2014), arXiv:1303.0733.
- M. Bild et al., "Schrödinger cat states of a 16-microgram mechanical oscillator", Science **380**, 274 (2023), arXiv:2211.00449.
- C. Whittle et al., "Approaching the motional ground state of a 10-kg object", Science **372**, 1333 (2021), arXiv:2102.12665.
- W. Jia et al., "Squeezing the quantum noise of a gravitational-wave detector below the standard quantum limit", Science **385**, 1318 (2024), arXiv:2404.14569.
- M. Srednicki, "Entropy and area", Phys. Rev. Lett. **71**, 666 (1993), arXiv:hep-th/9303048; P. Calabrese and J. Cardy, "Entanglement entropy and quantum field theory", J. Stat. Mech. P06002 (2004), arXiv:hep-th/0405152.
