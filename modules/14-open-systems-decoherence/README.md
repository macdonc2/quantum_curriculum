# Module 14: Open systems and decoherence

## Overview

No quantum system is alone. An atom radiates into the electromagnetic field, a superconducting qubit sits on a chip full of defects, a dust grain is hit by air molecules and thermal photons. [Module 13](../13-density-matrices-entanglement/README.md) showed that a system entangled with something else has no state vector of its own, only a reduced density matrix. This module is the dynamics of that reduced density matrix. It answers three questions. What is the most general change a quantum state can undergo (a *quantum channel*)? What equation of motion does the state obey when the environment is large and forgets quickly (the *Lindblad equation*)? And what is the most general thing that can be called a measurement (a *POVM*), including measurements that are weak or continuous in time?

The same formalism describes two things that look different. One is engineering: the relaxation time $T_1$ and coherence time $T_2$ of a qubit, the linewidth of a cavity, the decay of a spin echo in a water-filled rock. The other is conceptual: *decoherence*, the process by which entanglement with the environment suppresses interference between macroscopically different states on timescales that are absurdly short for anything bigger than a large molecule. Decoherence explains why interference is not seen in everyday objects and why certain states (positions, not superpositions of positions) are the stable ones. It does not by itself explain why a measurement has a single outcome, and Section 6.4 says precisely where the explanation stops.

Hats on operators are dropped from here on, as stated in the [notation page](../notation.md), except where an operator must be distinguished from a number. SI units throughout. Qubit states are $\lvert 0\rangle$ (ground) and $\lvert 1\rangle$ (excited), with $\sigma_z\lvert 0\rangle = +\lvert 0\rangle$ and $\sigma_- = \lvert 0\rangle\langle 1\rvert$.

**Prerequisites.** [Module 13](../13-density-matrices-entanglement/README.md) (density operators, partial trace, Schmidt decomposition) and [Module 08](../08-time-dependent-dynamics/README.md) (interaction picture, golden rule, self-energy, optical Bloch equations). [Module 04](../04-harmonic-oscillator/README.md) (coherent states, Wigner function) and [Module 05](../05-angular-momentum-and-spin/README.md) (magnetic resonance, $T_1$ and $T_2$) are used in the examples.

**Learning objectives.** After this module you will be able to

- write any physical state change as a Kraus map, test a proposed map for complete positivity with its Choi matrix, and construct its Stinespring dilation;
- derive the Born–Markov master equation from a system–bath Hamiltonian, state the three approximations and the separation of timescales each requires, and put the result in Lindblad form;
- obtain $T_1$, $T_2$ and the bound $T_2\le 2T_1$ from the Lindblad equation, and relate both times to the noise spectrum of the bath;
- unravel a master equation into quantum trajectories and simulate them;
- describe a generalised measurement by measurement operators, and write the stochastic master equation for a continuously monitored system;
- estimate decoherence rates from scattering cross-sections for dust grains, molecules and cavity fields, and say what selects the pointer states;
- state the fluctuation–dissipation theorem, derive it, and use it for an oscillator bath;
- turn all of this into numbers for transmons, trapped ions, NV centres, matter-wave interferometers and NMR well logging.

## Bridge from wave physics

Much of this module has a wave-physics counterpart, because a geophysicist already works with partially coherent wavefields, attenuation and thermal noise. The table gives the map and where it stops.

| Open quantum systems | Wave physics you know | Where the map fails |
|---|---|---|
| Reduced density matrix $\rho(x,x')$ | Mutual coherence function $\langle u(x)u^*(x')\rangle$ of a wavefield; cross-spectral density across an array | The classical average is over realisations of a source or medium that could in principle be known. The quantum trace is over an environment entangled with the system; no better knowledge of the environment's *initial* state restores a pure state |
| Scattering decoherence, $\partial_t\rho = -\Lambda(x-x')^2\rho$ (Section 6.2) | Decay of spatial coherence of a wave crossing a random medium; the second-moment equation in the Markov (phase-screen) approximation, with a quadratic structure function | None as mathematics, for pure dephasing. A dephasing channel is exactly an average over random phase kicks |
| Dephasing ($T_\phi$) versus relaxation ($T_1$) | Scattering attenuation (energy stays in the field, goes into coda) versus intrinsic attenuation (energy leaves) | Quantum relaxation always dephases as well: $T_2\le 2T_1$. No average over random unitaries reproduces spontaneous emission |
| Markov approximation; bath correlation time $\tau_E$ | Radiation damping of an oscillator attached to an infinite string: no memory. A finite string returns echoes | None. Module 08, equation (3.10), is this statement |
| Bath spectral density $J(\omega) = \operatorname{Im}\chi(\omega)$ | Radiation resistance; imaginary part of a driving-point Green's function | None |
| Fluctuation–dissipation theorem | Brownian noise of a seismometer or gravimeter suspension, fixed by its $Q$; Johnson–Nyquist noise of a geophone coil | The classical theorem is the $\hbar\omega\ll k_BT$ limit. The quantum one adds zero-point fluctuations and distinguishes emission from absorption |
| Spin echo, dynamical decoupling | Phase conjugation and time-reversal refocusing; stacking with alternating sign as a band-pass filter on noise | Refocusing works only for the part of the environment that is static over the sequence |
| $T_2$-distribution inversion in NMR logging | Inverse Laplace transform; as ill-posed as downward continuation | None; it is a geophysical inverse problem |
| Quantum jumps and trajectories; measurement back-action | Nothing | A classical wave can be monitored without disturbing it |

The first two rows are worth dwelling on. If a plane wave crosses a slab of random velocity perturbations, the field at two receivers a distance $\Delta x$ apart keeps a mutual coherence $\exp[-\tfrac12 D(\Delta x)]$, where $D$ is the phase structure function, quadratic in $\Delta x$ at small separation. Equation (6.7) below is the same law with propagation distance replaced by time. The difference is in what has been averaged. For the seismic wave it is an ensemble of media, and one realisation of the medium gives one perfectly coherent (if complicated) field. For the dust grain each air molecule leaves in a state that depends on where the grain was, so the coherence has not been scrambled, it has been exported into correlations with $10^{20}$ molecules. The local description is identical; the possibility of undoing it is not.

## 1. Reduced dynamics and quantum channels

### 1.1 Why a subsystem does not evolve unitarily

Take a qubit $S$ and an environment $E$ that starts in a state $\lvert E\rangle$. Let the interaction leave the qubit basis states alone but record them: $\lvert 0\rangle\lvert E\rangle\to\lvert 0\rangle\lvert E_0\rangle$ and $\lvert 1\rangle\lvert E\rangle\to\lvert 1\rangle\lvert E_1\rangle$. Linearity then gives $(a\lvert 0\rangle+b\lvert 1\rangle)\lvert E\rangle\to a\lvert 0\rangle\lvert E_0\rangle+b\lvert 1\rangle\lvert E_1\rangle$, and tracing out $E$ (Module 13) leaves

$$
\rho_S = \begin{pmatrix}\lvert a\rvert^2 & a b^*\,r^* \\ a^* b\,r & \lvert b\rvert^2\end{pmatrix},
\qquad r = \langle E_0\vert E_1\rangle .
\tag{1.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $a$, $b$ | amplitudes of the initial qubit state, $\lvert a\rvert^2+\lvert b\rvert^2 = 1$ | dimensionless |
| $\lvert E_0\rangle$, $\lvert E_1\rangle$ | normalised states of the environment correlated with $\lvert 0\rangle$ and $\lvert 1\rangle$ | dimensionless |
| $r$ | decoherence factor, $\lvert r\rvert\le1$ | dimensionless |

The populations are untouched. The off-diagonal elements (the *coherences*) are multiplied by the overlap of the two environment states. If the environment can tell $\lvert 0\rangle$ from $\lvert 1\rangle$ perfectly, $r=0$ and the qubit is left in a mixture. A pure state has become mixed and the eigenvalues of $\rho_S$ have changed, which no unitary on $S$ alone can do. Equation (1.1) is the whole mechanism of decoherence; the rest of the module is about how fast $r$ decays, in what basis, and what else can happen.

### 1.2 The operator-sum representation

Let system and environment start uncorrelated, $\rho\otimes\lvert e_0\rangle\langle e_0\rvert$, and evolve under a joint unitary $U$. Taking the partial trace in an orthonormal basis $\{\lvert e_k\rangle\}$ of the environment,

$$
\mathcal E(\rho) = \operatorname{Tr}_E\!\big[U(\rho\otimes\lvert e_0\rangle\langle e_0\rvert)U^\dagger\big] = \sum_k K_k\,\rho\,K_k^\dagger,
\qquad K_k = \langle e_k\rvert U\lvert e_0\rangle .
\tag{1.2}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\mathcal E$ | quantum channel: a linear map taking density operators of $S$ to density operators | dimensionless |
| $U$ | unitary on $\mathcal H_S\otimes\mathcal H_E$ | dimensionless |
| $\lvert e_k\rangle$ | orthonormal basis of $\mathcal H_E$; $\lvert e_0\rangle$ is the initial state of the environment | dimensionless |
| $K_k$ | Kraus operators: operators on $\mathcal H_S$ obtained by taking the partial matrix element of $U$ | dimensionless |

Unitarity of $U$ gives the completeness relation

$$
\sum_k K_k^\dagger K_k = \langle e_0\rvert U^\dagger U\lvert e_0\rangle = \mathbb 1 ,
\tag{1.3}
$$

(no new symbols) which is equivalent to $\operatorname{Tr}\mathcal E(\rho) = \operatorname{Tr}\rho$. A mixed initial environment $\sum_j p_j\lvert e_j\rangle\langle e_j\rvert$ gives the same form with operators $\sqrt{p_j}\,\langle e_k\rvert U\lvert e_j\rangle$. One reading of (1.2): if someone measured the environment in the basis $\{\lvert e_k\rangle\}$ and found $k$, the system would be left in $K_k\rho K_k^\dagger/p_k$ with probability $p_k = \operatorname{Tr}(K_k\rho K_k^\dagger)$; the channel is what is left when the result is thrown away. The Kraus operators are not unique. Measuring the environment in another basis $\lvert f_j\rangle = \sum_k u_{jk}^*\lvert e_k\rangle$ gives $K_j' = \sum_k u_{jk}K_k$ with $u$ unitary, and the same $\mathcal E$. This freedom is the origin of the different "unravellings" of Section 4.

The derivation assumed no initial correlation between $S$ and $E$. With initial correlations the reduced dynamics need not be a map of this form at all, a caveat that matters for non-Markovian problems (Section 7.5).

### 1.3 Complete positivity and the Choi matrix

Which linear maps $\mathcal E$ are physically possible? Three conditions are necessary: linearity (so that mixtures evolve consistently), trace preservation, and positivity ($\rho\ge0\Rightarrow\mathcal E(\rho)\ge0$). Positivity is not enough. The system may be entangled with an ancilla $A$ that the map does not touch, and the joint state must stay positive:

$$
(\mathrm{id}_A\otimes\mathcal E)(\rho_{AS})\ \ge\ 0\quad\text{for every state }\rho_{AS}\text{ and every dimension of }A .
\tag{1.4}
$$

**Symbols**

- $\mathrm{id}_A$: the identity map on operators of the ancilla $A$.
- $\rho_{AS}$: any joint state of ancilla and system.

A map obeying (1.4) is **completely positive**; with trace preservation it is CPTP, and "quantum channel" means a CPTP map. The standard counterexample is the transpose, $\rho\to\rho^{T}$. It preserves eigenvalues, so it is positive. But applied to one half of the Bell state $(\lvert 00\rangle+\lvert 11\rangle)/\sqrt2$ it gives the operator $\tfrac12\,\mathrm{SWAP}$, which has eigenvalue $-\tfrac12$ on the singlet. The transpose is, up to a unitary, time reversal ([Module 10](../10-symmetries/README.md)); one cannot time-reverse half of an entangled pair. (That a partial transpose can go negative only for entangled states is the Peres–Horodecki entanglement test of [Module 15](../15-entanglement-theory/README.md).)

Condition (1.4) looks impossible to check, since it quantifies over all ancillas. Choi's theorem (1975) reduces it to one matrix. For a system of dimension $d$ define

$$
J(\mathcal E) = \sum_{i,j=0}^{d-1}\lvert i\rangle\langle j\rvert\otimes\mathcal E\big(\lvert i\rangle\langle j\rvert\big) = d\,(\mathrm{id}\otimes\mathcal E)\big(\lvert\Phi^+\rangle\langle\Phi^+\rvert\big),
\qquad \lvert\Phi^+\rangle = \frac{1}{\sqrt d}\sum_i\lvert i\rangle\lvert i\rangle .
\tag{1.5}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $d$ | dimension of the system Hilbert space | dimensionless |
| $J(\mathcal E)$ | Choi matrix, a $d^2\times d^2$ matrix on (copy of input) $\otimes$ (output); trace $d$ in this normalisation | dimensionless |
| $\lvert\Phi^+\rangle$ | maximally entangled state of the system and a copy of itself | dimensionless |

**Theorem.** $\mathcal E$ is completely positive if and only if $J(\mathcal E)\ge0$, and trace preserving if and only if $\operatorname{Tr}_{\rm out}J = \mathbb 1$.

*Proof.* If $\mathcal E$ is completely positive, $J$ is $d$ times the image of a state under $\mathrm{id}\otimes\mathcal E$, hence positive. Conversely, if $J\ge0$ write its spectral decomposition with the eigenvalues absorbed into unnormalised eigenvectors, $J = \sum_k\lvert v_k\rangle\langle v_k\rvert$. Every vector in $\mathcal H\otimes\mathcal H$ can be written as an operator acting on half of $\sum_i\lvert i\rangle\lvert i\rangle$, so define $K_k$ by

$$
\lvert v_k\rangle = \sum_i\lvert i\rangle\otimes K_k\lvert i\rangle,
\qquad\text{that is}\qquad \langle a\rvert K_k\lvert i\rangle = (\langle i\rvert\otimes\langle a\rvert)\lvert v_k\rangle .
\tag{1.6}
$$

- $\lvert v_k\rangle$: eigenvectors of $J$ scaled so that $\langle v_k\vert v_k\rangle$ is the eigenvalue; $\lvert a\rangle$, $\lvert i\rangle$: basis states of output and input.

Then $\mathcal E(\lvert i\rangle\langle j\rvert) = (\langle i\rvert\otimes\mathbb 1)\,J\,(\lvert j\rangle\otimes\mathbb 1) = \sum_kK_k\lvert i\rangle\langle j\rvert K_k^\dagger$, and by linearity $\mathcal E(\rho) = \sum_kK_k\rho K_k^\dagger$. A map of Kraus form is completely positive, because $(\mathrm{id}\otimes\mathcal E)(\sigma) = \sum_k(\mathbb 1\otimes K_k)\sigma(\mathbb 1\otimes K_k)^\dagger$ is a sum of positive operators. The trace condition follows from $\operatorname{Tr}_{\rm out}J = \sum_{ij}\lvert i\rangle\langle j\rvert\operatorname{Tr}\mathcal E(\lvert i\rangle\langle j\rvert)$. $\blacksquare$

Three consequences. Completely positive maps are exactly those with a Kraus representation. The number of Kraus operators needed is the rank of $J$, at most $d^2$. And $J$ is a complete, basis-independent description of the channel that can be measured: prepare $\lvert\Phi^+\rangle$, send half through the device, do state tomography. This is the principle of quantum process tomography.

### 1.4 Stinespring dilation

Section 1.2 went from a unitary to Kraus operators. The converse also holds. Given any Kraus set with $\sum_kK_k^\dagger K_k=\mathbb 1$, attach an environment with one basis state per Kraus operator and define

$$
V = \sum_kK_k\otimes\lvert e_k\rangle ,\qquad V^\dagger V = \sum_kK_k^\dagger K_k = \mathbb 1,\qquad \mathcal E(\rho) = \operatorname{Tr}_E\big(V\rho V^\dagger\big).
\tag{1.7}
$$

**Symbols**

- $V$: an isometry from $\mathcal H_S$ into $\mathcal H_S\otimes\mathcal H_E$; it is the first block column, $V = U(\mathbb 1\otimes\lvert e_0\rangle)$, of a unitary $U$ on the larger space.

An isometry can always be completed to a unitary, so **every quantum channel is a unitary interaction with an environment of dimension at most $d^2$, initially in a pure state, followed by discarding the environment** (Stinespring 1955). This is the open-system counterpart of purification in Module 13: mixed states are pure states of something larger, and noisy evolutions are unitary evolutions of something larger. Tracing out the *system* instead, $\mathcal E^{c}(\rho) = \operatorname{Tr}_S(V\rho V^\dagger)$, gives the complementary channel: what the environment learns. For complete dephasing, $K_k = \lvert k\rangle\langle k\rvert$, the dilation is a CNOT onto an environment qubit and $\mathcal E^c(\rho) = \operatorname{diag}(\rho_{00},\rho_{11})$: the environment holds a copy of the populations, which is why the system has lost its coherences.

## 2. The standard qubit channels

A qubit state is $\rho = \tfrac12(\mathbb 1+\mathbf r\cdot\boldsymbol\sigma)$ with Bloch vector $\mathbf r$ (Module 13), and a channel acts on $\mathbf r$ as an affine map $\mathbf r\to M\mathbf r+\mathbf c$ that takes the Bloch ball into itself. Three channels cover most uses.

**Dephasing (phase damping, phase flip).** With probability $p$ a $\sigma_z$ is applied:

$$
\mathcal E_{\rm deph}(\rho) = (1-p)\,\rho+p\,\sigma_z\rho\,\sigma_z,
\qquad K_0 = \sqrt{1-p}\,\mathbb 1,\quad K_1 = \sqrt p\,\sigma_z .
\tag{2.1}
$$

- $p$: phase-flip probability, $0\le p\le\tfrac12$ (dimensionless).

Populations are unchanged and coherences are multiplied by $1-2p$; this is (1.1) with $r = 1-2p$. The Bloch ball is squeezed towards the $z$ axis: $(r_x,r_y,r_z)\to((1-2p)r_x,(1-2p)r_y,r_z)$. The same channel arises from a random rotation about $z$ by an angle $\phi$ with zero-mean Gaussian distribution, with $1-2p = e^{-\langle\phi^2\rangle/2}$ (Problem 4). Whether the phase kicks come from a classical noisy field or from entanglement with a quantum environment cannot be decided by any measurement on the qubit alone.

**Amplitude damping.** The excited state decays to the ground state with probability $\gamma$, as in spontaneous emission:

$$
K_0 = \begin{pmatrix}1&0\\0&\sqrt{1-\gamma}\end{pmatrix},\qquad
K_1 = \sqrt\gamma\,\sigma_- = \begin{pmatrix}0&\sqrt\gamma\\0&0\end{pmatrix}.
\tag{2.2}
$$

- $\gamma$: decay probability of $\lvert 1\rangle$ (dimensionless; elsewhere in the module $\gamma$ with a subscript is a rate).

The dilation is the map $\lvert 1\rangle\lvert{\rm vac}\rangle\to\sqrt{1-\gamma}\,\lvert 1\rangle\lvert{\rm vac}\rangle+\sqrt\gamma\,\lvert 0\rangle\lvert 1\ {\rm photon}\rangle$ with $\lvert 0\rangle\lvert{\rm vac}\rangle$ left alone. $K_1$ is "a photon was emitted", and $K_0$ is "no photon was emitted", which is not the identity: failing to see a photon makes the ground state more likely (Section 4). On the Bloch vector, $(r_x,r_y,r_z)\to(\sqrt{1-\gamma}\,r_x,\sqrt{1-\gamma}\,r_y,\gamma+(1-\gamma)r_z)$: the ball shrinks and moves towards the north pole $\lvert 0\rangle$. Because the centre moves, the channel is not *unital* ($\mathcal E(\mathbb 1)\ne\mathbb 1$), and it cannot be written as a mixture of unitaries. Coherence decays as $\sqrt{1-\gamma}$ while population decays as $1-\gamma$, the origin of $T_2 = 2T_1$. At finite temperature one adds the reverse process (generalised amplitude damping); the fixed point is then the thermal state.

**Depolarising.** With probability $p$ the state is replaced by the maximally mixed state:

$$
\mathcal E_{\rm dep}(\rho) = (1-p)\,\rho+p\,\frac{\mathbb 1}{2} = \Big(1-\frac{3p}{4}\Big)\rho+\frac p4\big(\sigma_x\rho\,\sigma_x+\sigma_y\rho\,\sigma_y+\sigma_z\rho\,\sigma_z\big).
\tag{2.3}
$$

- $p$: depolarising probability (dimensionless).

The second form follows from the identity $\rho+\sum_i\sigma_i\rho\,\sigma_i = 2\,\mathbb 1$ for unit-trace $\rho$. The Bloch ball shrinks uniformly, $\mathbf r\to(1-p)\mathbf r$. This is the default error model of quantum error correction ([Module 16](../16-quantum-computation/README.md)), because averaging any noise over random changes of basis ("twirling") turns it into this form. The Choi matrix has eigenvalues $p/2$ (three times) and $2-3p/2$, so the map is completely positive for $0\le p\le\tfrac43$. The value $p=2$ would invert the Bloch sphere, $\mathbf r\to-\mathbf r$, sending every state to the orthogonal one. That "universal NOT" is positive but not completely positive, and no device implements it. Script 01 checks all of these statements.

## 3. The Markovian master equation

A channel relates the state at two times. When the environment has a short memory the evolution can be cut into many short independent steps, and the state obeys a differential equation. This section derives that equation from a Hamiltonian, to make the assumptions visible, and then gives its general form.

### 3.1 The model and its three timescales

$$
H = H_S+H_E+H_I,\qquad H_I = \hbar\,A\otimes B .
\tag{3.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $H_S$, $H_E$ | Hamiltonians of system and environment (bath) | J |
| $H_I$ | interaction; a general one is a sum $\hbar\sum_\alpha A_\alpha\otimes B_\alpha$ | J |
| $A$ | Hermitian system operator, taken dimensionless | dimensionless |
| $B$ | Hermitian bath operator, with $\operatorname{Tr}(B\rho_E)=0$ | rad/s |

The bath is in a stationary state $\rho_E$ with $[H_E,\rho_E]=0$, usually thermal. A non-zero mean of $B$ would be a static field on the system and is absorbed into $H_S$. Three times matter:

- $\tau_E$, the bath correlation time: the time over which $\langle B(\tau)B(0)\rangle$ decays, the inverse of the bandwidth of the bath as seen through $B$;
- $\tau_R$, the relaxation time: the time over which the bath changes the system state appreciably, the quantity to be calculated;
- $\tau_S$, the system time: the inverse of the smallest non-zero difference between the system's transition frequencies.

The derivation needs $\tau_E\ll\tau_R$ and, for its last step, $\tau_S\ll\tau_R$. For an optical transition of an atom in free space $\tau_E\sim1/\omega_0\sim10^{-15}$ s and $\tau_R\sim10^{-8}$ s, and the approximations hold to a part in $10^7$. For a qubit facing $1/f$ noise, whose correlation time is effectively infinite, they fail (Section 7.4).

### 3.2 Born, Markov and secular approximations

Work in the interaction picture with respect to $H_S+H_E$ (Module 08, Section 1), marked by a tilde. The total state obeys $\partial_t\tilde\rho_{\rm tot} = -(i/\hbar)[\tilde H_I(t),\tilde\rho_{\rm tot}(t)]$. Integrate once, substitute the result back into the right-hand side, and trace over the bath. With an uncorrelated initial state $\rho_S(0)\otimes\rho_E$ the first-order term vanishes because $\langle B\rangle = 0$, leaving the exact equation

$$
\frac{d\tilde\rho_S}{dt} = -\frac{1}{\hbar^2}\int_0^t ds\;\operatorname{Tr}_E\Big[\tilde H_I(t),\big[\tilde H_I(s),\tilde\rho_{\rm tot}(s)\big]\Big].
\tag{3.2}
$$

**Symbols**

- $\tilde\rho_S = \operatorname{Tr}_E\tilde\rho_{\rm tot}$: reduced state of the system in the interaction picture (dimensionless).
- $s$: earlier time, integration variable (s).

*Born approximation.* Replace $\tilde\rho_{\rm tot}(s)$ on the right by $\tilde\rho_S(s)\otimes\rho_E$. The bath is large and weakly coupled; correlations created by the interaction are kept to second order in $H_I$ (they are what the double commutator computes) but their feedback on the bath is dropped.

*Markov approximation.* Expanding the double commutator, the bath enters only through the correlation function

$$
C(\tau) = \operatorname{Tr}_E\big[\tilde B(\tau)\,B\,\rho_E\big] = \langle\tilde B(\tau)B(0)\rangle,\qquad C(-\tau) = C(\tau)^* ,
\tag{3.3}
$$

- $C(\tau)$: bath correlation function at lag $\tau = t-s$ ($\text{s}^{-2}$); it is complex because $\tilde B(\tau)$ and $B$ do not commute.

and the four terms combine into $-\int_0^t d\tau\,C(\tau)\,[\tilde A(t),\tilde A(t-\tau)\tilde\rho_S(t-\tau)]$ plus its Hermitian conjugate. Since $C(\tau)$ is negligible for $\tau\gg\tau_E$ and $\tilde\rho_S$ changes only over $\tau_R\gg\tau_E$, replace $\tilde\rho_S(t-\tau)$ by $\tilde\rho_S(t)$ and extend the upper limit to infinity:

$$
\frac{d\tilde\rho_S}{dt} = -\int_0^\infty d\tau\;C(\tau)\,\big[\tilde A(t),\,\tilde A(t-\tau)\,\tilde\rho_S(t)\big]+\text{h.c.}
\tag{3.4}
$$

(No new symbols; h.c. is the Hermitian conjugate.) This is the **Redfield equation**. It is local in time, and it describes the system only on a time grid coarser than $\tau_E$: the quadratic onset of decay at $t\lesssim\tau_E$ (Module 08, equation 3.4), and with it the Zeno effect, is no longer resolved.

*Secular approximation.* Decompose $A$ into parts that change the system energy by a definite amount. With $\Pi(\varepsilon)$ the projector onto the eigenspace of $H_S$ with energy $\varepsilon$,

$$
A(\omega) = \sum_{\varepsilon'-\varepsilon = \hbar\omega}\Pi(\varepsilon)\,A\,\Pi(\varepsilon'),\qquad
\tilde A(t) = \sum_\omega e^{-i\omega t}A(\omega),\qquad A(-\omega) = A(\omega)^\dagger .
\tag{3.5}
$$

**Symbols**

- $A(\omega)$: the part of $A$ that *lowers* the system energy by $\hbar\omega$ (dimensionless); the sum over $\omega$ runs over all transition frequencies of $H_S$, positive, negative and zero.

Substituting into (3.4), using $\tilde A(t) = \sum_{\omega'}e^{i\omega't}A(\omega')^\dagger$ for the left factor, gives terms with time dependence $e^{i(\omega'-\omega)t}$ multiplied by the half-range Fourier transform of the correlation function,

$$
\int_0^\infty d\tau\,e^{i\omega\tau}C(\tau) = \tfrac12\gamma(\omega)+i\,S(\omega),\qquad
\gamma(\omega) = \int_{-\infty}^{\infty}d\tau\,e^{i\omega\tau}C(\tau)\ \ge 0 .
\tag{3.6}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\gamma(\omega)$ | noise spectrum of the bath operator $B$ at frequency $\omega$ (unsymmetrised, two-sided); real and non-negative | $\text{s}^{-1}$ |
| $S(\omega)$ | its Hilbert transform, $S(\omega) = \mathcal P\!\int\frac{d\omega'}{2\pi}\frac{\gamma(\omega')}{\omega-\omega'}$ | $\text{s}^{-1}$ |
| $\mathcal P$ | Cauchy principal value of the integral | |

The split in (3.6) is the identity $\int_0^\infty e^{i(\omega-\omega')\tau}d\tau = \pi\delta(\omega-\omega')+i\,\mathcal P\frac{1}{\omega-\omega'}$ used in Module 08 (Section 3.3) for the self-energy, and the object is the same: $\hbar[S(\omega)-\tfrac{i}{2}\gamma(\omega)]$ is the self-energy $\Sigma = \Delta-i\Gamma/2$ of a system level dressed by the bath, a retarded function analytic in the upper half of the $\omega$ plane, whose real and imaginary parts are a Kramers–Kronig pair. Terms with $\omega'\ne\omega$ oscillate at frequencies of order $1/\tau_S$; if $\tau_S\ll\tau_R$ they average to zero over the time in which $\tilde\rho_S$ changes, and are dropped. Collecting what remains and returning to the Schrödinger picture,

$$
\frac{d\rho_S}{dt} = -\frac{i}{\hbar}\big[H_S+H_{\rm LS},\rho_S\big]+\sum_\omega\gamma(\omega)\Big(A(\omega)\,\rho_S\,A(\omega)^\dagger-\tfrac12\big\{A(\omega)^\dagger A(\omega),\rho_S\big\}\Big),
\tag{3.7}
$$

**Symbols**

- $H_{\rm LS} = \hbar\sum_\omega S(\omega)A(\omega)^\dagger A(\omega)$: the Lamb-shift Hamiltonian, a renormalisation of the system's levels by the bath (J). It commutes with $H_S$.

Each term has a direct reading. $A(\omega)$ takes the system down by $\hbar\omega$, and the rate is $\gamma(\omega)$, the power the bath can absorb at that frequency. For a non-degenerate transition $\lvert i\rangle\to\lvert f\rangle$ the rate $\gamma(\omega_{if})\lvert\langle f\rvert A\lvert i\rangle\rvert^2$ is exactly Fermi's golden rule (Module 08, Section 3), and $H_{\rm LS}$ is the level shift $\Delta$ found there from the real part of the self-energy. The master equation is the golden rule made into a consistent evolution equation for populations and coherences together. With several coupling operators $\gamma$ becomes a positive matrix $\gamma_{\alpha\beta}(\omega)$, which is diagonalised to reach the same form.

**When the steps fail.** Born: strong coupling, or a small bath. Markov: a structured bath whose spectrum varies on the scale of the linewidth (a cavity, a band edge), or low-frequency noise. Secular: nearly degenerate transitions, $\lvert\omega-\omega'\rvert\lesssim\gamma$; then the Redfield equation (3.4) must be kept, at the price that it does not guarantee positivity.

### 3.3 The Lindblad (GKSL) form

Equation (3.7) is an instance of a general structure. Gorini, Kossakowski and Sudarshan, and independently Lindblad, proved in 1976 that the equation $\dot\rho = \mathcal L\rho$ generates a family of completely positive trace-preserving maps $\mathcal E_t = e^{\mathcal Lt}$ with the semigroup property $\mathcal E_{t+s} = \mathcal E_t\mathcal E_s$ if and only if

$$
\frac{d\rho}{dt} = \mathcal L\rho = -\frac{i}{\hbar}[H,\rho]+\sum_k\gamma_k\,\mathcal D[L_k]\rho,
\qquad
\mathcal D[L]\rho = L\rho L^\dagger-\tfrac12\{L^\dagger L,\rho\},\qquad\gamma_k\ge0 .
\tag{3.8}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\mathcal L$ | Lindbladian (Liouvillian): generator of the evolution, a linear map on operators | $\text{s}^{-1}$ |
| $H$ | Hermitian operator: system Hamiltonian including bath-induced shifts | J |
| $L_k$ | jump (Lindblad, collapse) operators; any operators on $\mathcal H_S$, at most $d^2-1$ needed | dimensionless here |
| $\gamma_k$ | rates; often absorbed as $\sqrt{\gamma_k}L_k$ | $\text{s}^{-1}$ |
| $\mathcal D[L]$ | dissipator | dimensionless |

The "if" direction is a one-line check that also shows what the equation means. Over a short interval $dt$,

$$
\rho(t+dt) = K_0\rho K_0^\dagger+\sum_kK_k\rho K_k^\dagger,\qquad
K_0 = \mathbb 1-\frac{i}{\hbar}H_{\rm eff}\,dt,\quad K_k = \sqrt{\gamma_k\,dt}\,L_k,\quad
H_{\rm eff} = H-\frac{i\hbar}{2}\sum_k\gamma_kL_k^\dagger L_k ,
$$

- $H_{\rm eff}$: non-Hermitian effective Hamiltonian (J); its anti-Hermitian part removes the probability that the jumps carry away.

which reproduces (3.8) to first order in $dt$ and satisfies $K_0^\dagger K_0+\sum_kK_k^\dagger K_k = \mathbb 1+O(dt^2)$. Lindblad evolution is a continuous sequence of weak Kraus maps: in each $dt$ either a jump $L_k$ happens, with probability $\gamma_k\langle L_k^\dagger L_k\rangle dt$, or it does not, and the state evolves under $H_{\rm eff}$. Section 4 takes this literally.

The decomposition is not unique: a unitary mixing of the $\sqrt{\gamma_k}L_k$ leaves $\mathcal L$ unchanged, as does $L_k\to L_k+c_k$ with a compensating change of $H$. A time-local equation of the form (3.8) with rates $\gamma_k(t)$ that become negative for a while can still be a legitimate evolution; it is then not divisible into channels, which is one definition of non-Markovian (Section 7.5).

**Thermal baths and detailed balance.** Write the spectrum (3.6) in the bath's energy eigenbasis, with $p_i$ the Boltzmann weights:

$$
\gamma(\omega) = 2\pi\sum_{i,f}p_i\,\lvert\langle f\rvert B\lvert i\rangle\rvert^2\,\delta\big(\omega-\omega_{fi}\big)
\quad\Longrightarrow\quad
\gamma(-\omega) = e^{-\hbar\omega/k_BT}\,\gamma(\omega).
\tag{3.9}
$$

**Symbols**

- $\lvert i\rangle,\lvert f\rangle$: energy eigenstates of the bath, with energies $E_i$, $E_f$ (J); $\hbar\omega_{fi} = E_f-E_i$ is the energy the bath gains.
- $p_i = e^{-E_i/k_BT}/Z$: Boltzmann weight of the bath state $\lvert i\rangle$ (dimensionless); $T$: bath temperature (K); $k_B$: Boltzmann constant ($1.380649\times10^{-23}$ J/K); $Z = \sum_ie^{-E_i/k_BT}$: partition function of the bath (dimensionless).

The implication follows by exchanging the labels $i\leftrightarrow f$ and using $p_f/p_i = e^{-\hbar\omega_{fi}/k_BT}$. It is the Kubo–Martin–Schwinger (KMS) condition: a thermal bath absorbs more readily than it emits, by exactly the Boltzmann factor. Inserted into (3.7) it makes the rates up and down between any two system levels obey detailed balance, so the stationary state is the Gibbs state $e^{-H_S/k_BT}/Z$. **The master equation derives thermalisation**; nothing about the system's equilibrium was put in by hand.

### 3.4 The qubit: $T_1$, $T_2$ and the Bloch equations

Let $H_S = -\tfrac12\hbar\omega_q\sigma_z$, coupled to one bath through $\sigma_x$ and to another through $\sigma_z$. By (3.5) the eigenoperators are $\sigma_-$ (at $\omega_q$), $\sigma_+$ (at $-\omega_q$) and $\sigma_z$ (at $0$), so (3.7) reads

$$
\frac{d\rho}{dt} = \frac{i\omega_q}{2}[\sigma_z,\rho]+\gamma_\downarrow\,\mathcal D[\sigma_-]\rho+\gamma_\uparrow\,\mathcal D[\sigma_+]\rho+\frac{\gamma_\phi}{2}\,\mathcal D[\sigma_z]\rho,
\qquad
\gamma_\downarrow = \gamma_0(\bar n+1),\quad\gamma_\uparrow = \gamma_0\,\bar n .
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\omega_q$ | qubit transition frequency (Lamb shift included) | rad/s |
| $\gamma_\downarrow$, $\gamma_\uparrow$ | emission and absorption rates, $\gamma_\perp(\pm\omega_q)$ of the transverse bath | $\text{s}^{-1}$ |
| $\gamma_0$ | zero-temperature decay rate | $\text{s}^{-1}$ |
| $\bar n$ | thermal occupation $1/(e^{\hbar\omega_q/k_BT}-1)$, the form $\gamma_\uparrow/\gamma_\downarrow = e^{-\hbar\omega_q/k_BT}$ takes for a bath of oscillators | dimensionless |
| $\gamma_\phi$ | pure dephasing rate, proportional to the longitudinal bath spectrum at zero frequency | $\text{s}^{-1}$ |

Taking matrix elements, with $\sigma_+\sigma_- = \lvert 1\rangle\langle 1\rvert$: the excited population obeys $\dot\rho_{11} = -\gamma_\downarrow\rho_{11}+\gamma_\uparrow\rho_{00}$ and the coherence $\dot\rho_{01} = [i\omega_q-\tfrac12(\gamma_\downarrow+\gamma_\uparrow)-\gamma_\phi]\rho_{01}$. Hence

$$
\rho_{11}(t) = P_{\rm eq}+\big[\rho_{11}(0)-P_{\rm eq}\big]e^{-t/T_1},\qquad
\frac{1}{T_1} = \gamma_\downarrow+\gamma_\uparrow = \gamma_0(2\bar n+1),\qquad P_{\rm eq} = \frac{\bar n}{2\bar n+1},
\tag{3.10}
$$

$$
\rho_{01}(t) = \rho_{01}(0)\,e^{i\omega_qt}\,e^{-t/T_2},\qquad
\frac{1}{T_2} = \frac{1}{2T_1}+\frac{1}{T_\phi},\qquad T_\phi = \frac{1}{\gamma_\phi} .
\tag{3.11}
$$

**Symbols**

- $T_1$: energy relaxation time (s); $T_2$: coherence time (s); $T_\phi$: pure dephasing time (s); $P_{\rm eq}$: equilibrium excited-state population (dimensionless).

These are the Bloch equations of Module 05 (equation 5.10) and the optical Bloch equations of Module 08 (equation 5.4, with $\Gamma = \gamma_0$ and $\gamma_\perp = 1/T_2$), now derived. At zero temperature the evolution over a time $t$ is the composition of the channels of Section 2:

$$
e^{\mathcal Lt} = \mathcal E_{\rm deph}(p)\circ\mathcal E_{\rm AD}(\gamma),\qquad \gamma = 1-e^{-t/T_1},\qquad p = \tfrac12\big(1-e^{-t/T_\phi}\big).
\tag{3.12}
$$

(No new symbols; $\mathcal E_{\rm AD}$ is amplitude damping, equation 2.2.)

**Why $T_2\le2T_1$.** In (3.11) it follows from $\gamma_\phi\ge0$. It is in fact forced by complete positivity alone. Take the phenomenological map "population of $\lvert 1\rangle$ decays by $e^{-t/T_1}$, coherence by $e^{-t/T_2}$" with $T_1$ and $T_2$ unrelated. Its Choi matrix has the eigenvalues $0$, $1-e^{-t/T_1}$ and $1-\tfrac p2\pm\sqrt{p^2/4+c^2}$ with $p = 1-e^{-t/T_1}$, $c = e^{-t/T_2}$, and the last is non-negative only if $c^2\le1-p$, that is $T_2\le2T_1$ (script 01, Problem 3). A qubit with $T_2>2T_1$ would turn some entangled states into operators with negative probabilities. The reason behind the algebra: relaxation is a measurement of the qubit's energy by the bath, and it cannot occur without the amplitude of $\lvert 1\rangle$, and hence the coherence, decaying at half the rate.

### 3.5 The damped oscillator and the fate of a cat state

A cavity mode or mechanical oscillator of frequency $\omega_c$, coupled through $A\propto a+a^\dagger$ to a bath, has eigenoperators $a$ (lowers the energy by $\hbar\omega_c$) and $a^\dagger$. Equation (3.7) becomes

$$
\frac{d\rho}{dt} = -i\omega_c[a^\dagger a,\rho]+\kappa(\bar n+1)\,\mathcal D[a]\rho+\kappa\,\bar n\,\mathcal D[a^\dagger]\rho .
\tag{3.13}
$$

**Symbols**

- $a$: annihilation operator of the mode (Module 04); $\kappa$: energy damping rate, $1/\kappa$ is the photon lifetime and $Q = \omega_c/\kappa$ ($\text{s}^{-1}$); $\bar n$: thermal occupation at $\omega_c$.

From it, $d\langle a\rangle/dt = -(i\omega_c+\kappa/2)\langle a\rangle$ and $d\langle a^\dagger a\rangle/dt = -\kappa(\langle a^\dagger a\rangle-\bar n)$: the amplitude decays at $\kappa/2$ and the energy at $\kappa$ towards the thermal value (Problem 5). Now take $\bar n = 0$ and drop the rotation by going to the rotating frame. Try $\rho = f(t)\,\lvert\alpha_t\rangle\langle\beta_t\rvert$ with two coherent states. Using $a\lvert\alpha\rangle = \alpha\lvert\alpha\rangle$ and $\lvert\alpha\rangle = e^{-\lvert\alpha\rvert^2/2}e^{\alpha a^\dagger}\lvert0\rangle$, so that $\tfrac{d}{dt}\lvert\alpha_t\rangle = (\dot\alpha_ta^\dagger-\tfrac12\tfrac{d}{dt}\lvert\alpha_t\rvert^2)\lvert\alpha_t\rangle$, and $\mathcal D[a]\big(\lvert\alpha_t\rangle\langle\beta_t\rvert\big) = \alpha_t\beta_t^*\lvert\alpha_t\rangle\langle\beta_t\rvert-\tfrac12\alpha_t\,a^\dagger\lvert\alpha_t\rangle\langle\beta_t\rvert-\tfrac12\beta_t^*\lvert\alpha_t\rangle\langle\beta_t\rvert a$, matching the terms in $a^\dagger\lvert\alpha_t\rangle\langle\beta_t\rvert$, in $\lvert\alpha_t\rangle\langle\beta_t\rvert a$ and in $\lvert\alpha_t\rangle\langle\beta_t\rvert$ gives

$$
\alpha_t = \alpha\,e^{-\kappa t/2},\qquad \beta_t = \beta\,e^{-\kappa t/2},\qquad
f(t) = \langle\beta\vert\alpha\rangle^{\,1-e^{-\kappa t}},\qquad \lvert f(t)\rvert = \exp\!\Big[-\tfrac12\lvert\alpha-\beta\rvert^2\big(1-e^{-\kappa t}\big)\Big].
\tag{3.14}
$$

**Symbols**

- $\alpha,\beta$: initial complex amplitudes of two coherent states (dimensionless); $f(t)$: factor multiplying the coherence between them, with $f(0)=1$.

Two results are contained here. For $\beta = \alpha$, $f = 1$: **a coherent state stays a pure coherent state** as it decays. It does not entangle with the bath. That is what singles out coherent states as the classical states of an oscillator (Section 6.3). And for a superposition (a Schrödinger cat state, Module 04 equation 8.8) $\lvert{\rm cat}_\pm\rangle\propto\lvert\alpha\rangle\pm\lvert-\alpha\rangle$,

$$
\rho(t) = \frac{1}{\mathcal N_\pm^2}\Big[\lvert\alpha_t\rangle\langle\alpha_t\rvert+\lvert-\alpha_t\rangle\langle-\alpha_t\rvert\pm e^{-2\lvert\alpha\rvert^2(1-e^{-\kappa t})}\big(\lvert\alpha_t\rangle\langle-\alpha_t\rvert+\lvert-\alpha_t\rangle\langle\alpha_t\rvert\big)\Big],
\tag{3.15}
$$

- $\mathcal N_\pm^2 = 2(1\pm e^{-2\lvert\alpha\rvert^2})$: normalisation of the even and odd cat states.

the interference term dies at the initial rate $2\kappa\lvert\alpha\rvert^2 = \tfrac12\kappa D^2$, where $D = 2\lvert\alpha\rvert$ is the distance between the components in phase space. The **decoherence time is $T_D = 2/(\kappa D^2)$**, shorter than the energy damping time by the factor $D^2/2$; in the notation of Module 04, $D$ is the spatial separation of the two components divided by $2x_{\rm zpf}$. The physical content is (1.1) again. Loss is a beam splitter that sends a fraction $1-e^{-\kappa t}$ of the energy to the bath, which receives the coherent state $\lvert\pm\alpha\sqrt{1-e^{-\kappa t}}\rangle$; $f(t)$ is the overlap of these two bath states. The leak of the first photon, which takes a time $1/(\kappa\lvert\alpha\rvert^2)$, already lets the bath begin to tell the two components apart. In jump language, $a\lvert{\rm cat}_\pm\rangle\propto\lvert{\rm cat}_\mp\rangle$: each lost photon flips the parity of the cat, and not knowing whether an even or odd number has been lost turns the superposition into a mixture.

With a thermal bath the amplitude of the interference fringes at the centre of the Wigner function becomes

$$
\frac{F(t)}{F(0)} = \frac{1}{1+2\bar nu}\exp\!\left[-\frac{(2\bar n+1)\,D^2u}{2\,(1+2\bar nu)}\right],\quad u = 1-e^{-\kappa t},
\qquad
T_D = \frac{2}{\kappa\,\big[D^2(1+2\bar n)+4\bar n\big]} ,
\tag{3.16}
$$

- $F(t)$: coefficient of the interference term in the mean photon-number parity $\langle(-1)^{a^\dagger a}\rangle$ (dimensionless), which by Module 04 equation (8.6) is proportional to the interference term's contribution to the Wigner function at the origin, $W(0)$; $T_D$ here is the inverse of the initial logarithmic decay rate of $F$ (s).

derived in Problem 11 from the characteristic function and checked in script 03. Thermal photons are stimulated into and absorbed from the mode at rates enhanced by $\bar n$, and each such event also flips the parity.

## 4. Quantum trajectories

The density matrix obeying (3.8) describes an ensemble. A single system whose environment is being watched follows a pure state $\lvert\psi(t)\rangle$ that evolves stochastically. The **Monte Carlo wavefunction** method (Dalibard, Castin and Mølmer 1992; Carmichael 1993) is the following rule. In each step $dt$:

$$
\text{with probability } dp_k = \gamma_k\langle\psi\rvert L_k^\dagger L_k\lvert\psi\rangle\,dt:\quad\lvert\psi\rangle\to\frac{L_k\lvert\psi\rangle}{\lVert L_k\lvert\psi\rangle\rVert}
\quad\text{(jump)},
\tag{4.1}
$$

$$
\text{otherwise:}\quad\lvert\psi\rangle\to\frac{\big(\mathbb 1-\tfrac{i}{\hbar}H_{\rm eff}\,dt\big)\lvert\psi\rangle}{\sqrt{1-\sum_kdp_k}},\qquad H_{\rm eff} = H-\frac{i\hbar}{2}\sum_k\gamma_kL_k^\dagger L_k .
\tag{4.2}
$$

**Symbols**

- $dp_k$: probability of a jump of type $k$ in the step (dimensionless); $\lVert\cdot\rVert$: vector norm.

*The average over trajectories obeys the master equation.* Let $\rho = \lvert\psi\rangle\langle\psi\rvert$ before the step. Afterwards the ensemble is $\sum_kdp_k\,L_k\rho L_k^\dagger/\langle L_k^\dagger L_k\rangle$ from the jumps plus $(1-\sum dp_k)$ times the no-jump state, whose normalisation cancels the weight. The total is $\rho+dt\,[-\tfrac{i}{\hbar}(H_{\rm eff}\rho-\rho H_{\rm eff}^\dagger)+\sum_k\gamma_kL_k\rho L_k^\dagger] = \rho+\mathcal L\rho\,dt$. By linearity the same holds for any initial mixture. $\blacksquare$

Three points.

*The no-jump evolution is not trivial.* An atom prepared in $a\lvert g\rangle+b\lvert e\rangle$ and watched by a perfect photon detector that has not clicked by time $t$ is in the state

$$
\lvert\psi_{\rm no\ click}(t)\rangle = \frac{a\,\lvert g\rangle+b\,e^{-\Gamma t/2}\lvert e\rangle}{\sqrt{\lvert a\rvert^2+\lvert b\rvert^2e^{-\Gamma t}}} .
\tag{4.3}
$$

- $\lvert g\rangle,\lvert e\rangle$: ground and excited states; $\Gamma$: spontaneous decay rate ($\text{s}^{-1}$); $a,b$: initial amplitudes.

The excited-state amplitude shrinks although nothing has been emitted. This is Bayesian updating: an atom that has not emitted for many lifetimes was probably in the ground state. Weighted by the no-click probability $\lvert a\rvert^2+\lvert b\rvert^2e^{-\Gamma t}$ and added to the ground state from the click branch, (4.3) returns $\rho_{ee} = \lvert b\rvert^2e^{-\Gamma t}$ and $\rho_{ge}\propto e^{-\Gamma t/2}$.

*The unravelling is not unique.* The same master equation written with the pair of jump operators $L_\pm = (L\pm\beta)/\sqrt2$, for any complex number $\beta$, gives different trajectories with the same average. Physically these are different ways of monitoring the environment: counting photons gives jumps; mixing the emitted light with a strong local oscillator ($\beta\to\infty$, homodyne detection) gives a state that diffuses continuously (Section 5.3). Trajectories are properties of system plus measurement scheme. Only their average is a property of the system alone.

*They are real.* The telegraph-like fluorescence of a single trapped ion with a metastable "shelf" state, jumping on and off, was seen in 1986 (Nagourney, Sandberg and Dehmelt; Sauter et al.; Bergquist et al.). The diffusive trajectories of a superconducting qubit under weak continuous measurement were reconstructed by Murch et al. (2013), and Minev et al. (2019) showed that a jump of a superconducting artificial atom, monitored efficiently, is a continuous and deterministic evolution of the conditional state that can be detected in advance and reversed.

The method is also a numerical tool: a state vector has $d$ components where $\rho$ has $d^2$. Script 02 implements (4.1) and (4.2) for a driven atom and compares the average with the master equation.

## 5. Generalised measurement

### 5.1 Measurement operators and POVMs

The projective measurement of Module 02 is a special case. Couple the system to a probe by a unitary $U$, then measure the probe projectively in a basis $\{\lvert m\rangle\}$. Exactly as in (1.2), outcome $m$ occurs with probability $p_m$ and leaves the system in $\rho_m$:

$$
p_m = \operatorname{Tr}\big(M_m\rho M_m^\dagger\big) = \operatorname{Tr}(E_m\rho),\qquad
\rho_m = \frac{M_m\rho M_m^\dagger}{p_m},\qquad
E_m = M_m^\dagger M_m,\qquad\sum_mE_m = \mathbb 1 .
\tag{5.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $M_m$ | measurement operator for outcome $m$; $M_m = \langle m\rvert U\lvert{\rm probe}_0\rangle$ | dimensionless |
| $E_m$ | POVM element (effect): a positive operator giving the probability of outcome $m$ | dimensionless |

The set $\{E_m\}$ is a **positive operator-valued measure** (POVM). The $E_m$ need not be projectors, need not commute, and there can be more of them than the dimension of the system. A measurement is a channel whose environment is read: $\sum_mM_m\rho M_m^\dagger$ is the state if the result is ignored. Conversely any set of positive operators summing to the identity can be realised by a projective measurement on a larger space (Naimark's theorem, the measurement version of Stinespring). The statistics fix only $E_m$; the back-action depends on $M_m = U_m\sqrt{E_m}$, with $U_m$ any unitary.

*Example: unambiguous discrimination.* Two non-orthogonal states $\lvert\psi_1\rangle,\lvert\psi_2\rangle$ with overlap $s = \lvert\langle\psi_1\vert\psi_2\rangle\rvert$ cannot be told apart with certainty. A projective measurement always errs sometimes. The three-outcome POVM $E_1 = c\,\lvert\psi_2^\perp\rangle\langle\psi_2^\perp\rvert$, $E_2 = c\,\lvert\psi_1^\perp\rangle\langle\psi_1^\perp\rvert$, $E_? = \mathbb 1-E_1-E_2$, where $\lvert\psi_i^\perp\rangle$ is orthogonal to $\lvert\psi_i\rangle$, never errs: outcome 1 is impossible if the state was $\lvert\psi_2\rangle$. The price is the inconclusive outcome. Positivity of $E_?$ requires $c\le1/(1+s)$, and each state is then identified with probability $c(1-s^2) = 1-s$ (Ivanovic, Dieks and Peres, 1987–88). This is the basis of several quantum key distribution protocols (Module 15).

### 5.2 Weak measurement

Let a probe with a Gaussian pointer of width $\sigma$ be displaced by $\pm1$ according to $\sigma_z$, and read out. The outcome $y$ is continuous:

$$
M_y = \frac{1}{(2\pi\sigma^2)^{1/4}}\Big[e^{-(y-1)^2/4\sigma^2}\lvert 0\rangle\langle 0\rvert+e^{-(y+1)^2/4\sigma^2}\lvert 1\rangle\langle 1\rvert\Big],\qquad\int M_y^\dagger M_y\,dy = \mathbb 1 .
\tag{5.2}
$$

- $y$: pointer reading (dimensionless, in units of the displacement produced by $\sigma_z=1$); $\sigma$: r.m.s. width of the pointer in the same units.

The probability density of $y$ is $\rho_{00}G(y-1)+\rho_{11}G(y+1)$ with $G$ a normal density of variance $\sigma^2$. The populations update by Bayes' rule, $\rho_{00}\to\rho_{00}G(y-1)/p(y)$. If the reading is discarded the coherence is multiplied by $\int G^{1/2}(y-1)\,G^{1/2}(y+1)\,dy = e^{-1/2\sigma^2}$. For $\sigma\ll1$ this is a projective measurement. For $\sigma\gg1$ one reading says almost nothing and disturbs almost nothing, and the disturbance $1-e^{-1/2\sigma^2}\approx1/2\sigma^2$ is in fixed proportion to the information gained, since the two Gaussians are separated by $2/\sigma$ standard deviations. Information about $\sigma_z$ cannot be obtained without dephasing in the $\sigma_z$ basis. Note that an initially pure state stays pure if $y$ is kept: an efficient weak measurement changes the state in a known way, it does not decohere it.

### 5.3 Continuous measurement

Repeat the weak measurement of an observable $X$ in every interval $\Delta t$, with $\sigma^2 = 1/(8k\,\Delta t)$ so that the information per unit time is finite. The reading in one interval has mean $\langle X\rangle$ and variance $\sigma^2$, so the increment of the integrated record is $\Delta y = \langle X\rangle\Delta t+\Delta W/\sqrt{8k}$, with $\Delta W$ a Gaussian random number of variance $\Delta t$. Up to factors that cancel on normalisation, $M\propto\exp(4kX\Delta y-2kX^2\Delta t)$. Expanding to first order in $\Delta t$, keeping $\Delta W^2 = \Delta t$ (Itô's rule), $M\propto\mathbb 1+\sqrt{2k}\,X\Delta W+(4k\langle X\rangle X-kX^2)\Delta t$. Forming $M\rho M^\dagger$ and dividing by its trace, the terms in $\langle X\rangle\{X,\rho\}\Delta t$ cancel and the result is the **stochastic master equation**

$$
d\rho = -\frac{i}{\hbar}[H,\rho]\,dt-k\,[X,[X,\rho]]\,dt+\sqrt{2k\eta}\,\big(X\rho+\rho X-2\langle X\rangle\rho\big)\,dW,
\qquad dy = \langle X\rangle\,dt+\frac{dW}{\sqrt{8k\eta}} .
\tag{5.3}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $X$ | measured observable (Hermitian) | $[X]$ |
| $k$ | measurement strength | $\text{s}^{-1}[X]^{-2}$ |
| $dW$ | Wiener increment: Gaussian, mean zero, variance $dt$, independent between intervals | $\text{s}^{1/2}$ |
| $dy$ | increment of the measurement record | $[X]\,$s |
| $\eta$ | detection efficiency, $0\le\eta\le1$; the derivation above is for $\eta = 1$ | dimensionless |

The Hamiltonian term has been added for evolution between measurements. Three readings of (5.3):

- *Averaged over the record* ($dW\to0$), it is a Lindblad equation with $L = X$ and rate $2k$, since $-k[X,[X,\rho]] = 2k\,\mathcal D[X]\rho$. **Measurement by an environment whose record is lost is dephasing in the eigenbasis of the measured observable.** With $X = x$ this is the scattering master equation (6.7) of the next section: the gas is measuring the particle's position with strength $k = \Lambda$.
- *With the record kept and $\eta = 1$*, a pure state remains pure and drifts towards an eigenstate of $X$; the long-time statistics reproduce the Born rule (Problem 12).
- *Competing with a Hamiltonian*: a qubit driven at Rabi frequency $\Omega$ between the eigenstates of $\sigma_z$ while $\sigma_z$ is measured has its coherence damped at $4k$. For $4k\gg\Omega$, eliminating the damped coherence gives $\dot r_z = -(\Omega^2/4k)\,r_z$: transitions happen at the rate $\Omega^2/8k$, which *falls* as the measurement gets stronger. This is the quantum Zeno effect of Module 02 in continuous form, and the individual trajectories show the telegraph jumps of Section 4.

Continuous weak measurement with feedback is the basis of real-time quantum error correction and of the stabilisation of quantum states, and (5.3) with $X$ a mirror position is the theory of the standard quantum limit in interferometers ([Module 17](../17-quantum-metrology-sensing/README.md)).

## 6. Decoherence

### 6.1 Measurement by the environment

Equation (1.1) needs no energy exchange and no Markov approximation. A model that shows this (Zurek 1982) is a central spin coupled to $N$ environment spins by $H_I = \tfrac12\hbar\,\sigma_z\otimes\sum_kg_k\sigma_z^{(k)}$, with nothing else in the Hamiltonian. If each environment spin starts in $(\lvert\uparrow\rangle+\lvert\downarrow\rangle)/\sqrt2$, the states $\lvert E_0\rangle$ and $\lvert E_1\rangle$ correlated with the two central-spin states are products of spins rotated in opposite senses, and

$$
r(t) = \langle E_0(t)\vert E_1(t)\rangle = \prod_{k=1}^{N}\cos(g_kt)\ \approx\ \exp\!\Big(-\tfrac12t^2\sum_kg_k^2\Big)\quad(\text{short times}).
\tag{6.1}
$$

**Symbols**

- $g_k$: coupling of the central spin to environment spin $k$ (rad/s); $\sigma_z^{(k)}$: Pauli operator of spin $k$; $N$: number of environment spins.

Each factor is the overlap of two states of one environment spin. No single spin distinguishes the two central states well, but the product of $N$ numbers of modulus below one is small: for generic couplings its long-time mean square is $2^{-N}$. The function is quasi-periodic and in principle returns arbitrarily close to 1, after a time that grows exponentially with $N$ and is astronomically long for even a few dozen spins. Decoherence is in this sense reversible in principle and irreversible in practice, like the approach to equilibrium in classical statistical mechanics. The decay here is Gaussian, not exponential: a static environment gives inhomogeneous dephasing, and a spin echo on the central spin undoes it completely.

### 6.2 Decoherence by scattering

For a massive object the dominant environment is whatever scatters from it: gas molecules, thermal photons, sunlight. Joos and Zeh (1985) estimated the resulting rates, and the result is the best-known set of numbers in the subject.

Consider a body heavy enough that its recoil can be neglected, at position $\mathbf x$, and a scatterer with incident momentum $\mathbf q$. Scattering from a body at $\mathbf x$ is scattering from a body at the origin, translated: an outgoing wave with momentum $\mathbf q'$ acquires the phase $e^{i(\mathbf q-\mathbf q')\cdot\mathbf x/\hbar}$ relative to the incident wave. If the body is in a superposition of $\mathbf x$ and $\mathbf x'$, the scatterer's final states for the two positions have overlap $1-P+P\,\langle e^{i(\mathbf q-\mathbf q')\cdot(\mathbf x-\mathbf x')/\hbar}\rangle$, where $P$ is the probability that it scattered at all and the average is over the angular distribution $\lvert f\rvert^2$. By (1.1) the body's $\rho(\mathbf x,\mathbf x')$ is multiplied by this overlap. Scatterers arrive at the rate (number density) $\times$ (speed) $\times$ (cross-section), each event is independent, and so

$$
\frac{\partial\rho(\mathbf x,\mathbf x')}{\partial t}\bigg\vert_{\rm scatt} = -F(\mathbf x-\mathbf x')\,\rho(\mathbf x,\mathbf x'),
\tag{6.2}
$$

$$
F(\Delta\mathbf x) = n\,\Big\langle v(q)\int\!\frac{d\Omega\,d\Omega'}{4\pi}\,\lvert f(\mathbf q',\mathbf q)\rvert^2\Big[1-e^{i(\mathbf q-\mathbf q')\cdot\Delta\mathbf x/\hbar}\Big]\Big\rangle_q .
\tag{6.3}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\rho(\mathbf x,\mathbf x')$ | position-space density matrix of the body's centre of mass | $\text{m}^{-3}$ |
| $F(\Delta\mathbf x)$ | decoherence rate for separation $\Delta\mathbf x = \mathbf x-\mathbf x'$ | $\text{s}^{-1}$ |
| $n$ | number density of scatterers | $\text{m}^{-3}$ |
| $\mathbf q$, $\mathbf q'$ | momenta of a scatterer before and after, $\lvert\mathbf q'\rvert = \lvert\mathbf q\rvert = q$; $d\Omega$, $d\Omega'$ their solid angles | kg m/s |
| $v(q)$ | speed of a scatterer of momentum $q$ ($c$ for photons, $q/m$ for molecules) | m/s |
| $f(\mathbf q',\mathbf q)$ | scattering amplitude (Module 09); $\lvert f\rvert^2$ is the differential cross-section | m |
| $\langle\cdot\rangle_q$ | average over the thermal distribution of $q$ | |

This heuristic argument gives the correct result. Fixing the normalisation rigorously, with wave packets and the optical theorem, is delicate; earlier derivations had prefactors too large by $2\pi$, corrected by Hornberger and Sipe (2003). Two limits of (6.3) matter.

*Short wavelength, $\Delta x\gg\hbar/q$.* The phase factor averages to zero and $F\to n\langle v\sigma_{\rm tot}\rangle$, the total scattering rate. One scattering event resolves the two positions completely. The rate does not grow with separation beyond this.

*Long wavelength, $\Delta x\ll\hbar/q$.* One event resolves little, like one spin in (6.1). Expand the bracket to second order. The linear term averages to zero over directions, and for an isotropic environment $\langle[(\mathbf q-\mathbf q')\cdot\Delta\mathbf x]^2\rangle = \tfrac13\lvert\mathbf q-\mathbf q'\rvert^2\Delta x^2 = \tfrac23q^2(1-\cos\theta)\Delta x^2$, so

$$
F(\Delta\mathbf x) = \Lambda\,\Delta x^2,\qquad
\Lambda = \frac{n}{3\hbar^2}\,\big\langle v(q)\,q^2\,\sigma_{\rm tr}(q)\big\rangle_q,\qquad
\sigma_{\rm tr} = \int d\Omega\,(1-\cos\theta)\,\lvert f(\theta)\rvert^2 .
\tag{6.4}
$$

**Symbols**

- $\Lambda$: localisation constant ($\text{m}^{-2}\,\text{s}^{-1}$); $\theta$: scattering angle; $\sigma_{\rm tr}$: transport (momentum-transfer) cross-section ($\text{m}^2$), the same weighting that appears in the theory of diffusion and of radiation pressure.

The appearance of $\sigma_{\rm tr}$ is not an accident: $2\hbar^2\Lambda$ is the rate at which the scatterers' random kicks increase $\langle p_x^2\rangle$ of the body. Decoherence in position and diffusion in momentum are the same process seen in two representations. Two cases can be done in closed form.

*Thermal photons on a small dielectric sphere.* Rayleigh scattering has $\lvert f\rvert^2 = k^4a^6K^2\,\tfrac12(1+\cos^2\theta)$, so $\sigma_{\rm tr} = \sigma_{\rm tot} = \tfrac{8\pi}{3}k^4a^6K^2$; the Planck distribution has $k^2dk/[\pi^2(e^{\hbar ck/k_BT}-1)]$ photons per unit volume; and $\int_0^\infty x^8dx/(e^x-1) = 8!\,\zeta(9)$. Then

$$
\Lambda_{\rm photon} = \frac{8!\;8\,\zeta(9)}{9\pi}\;c\,a^6K^2\left(\frac{k_BT}{\hbar c}\right)^{9},\qquad K = \frac{\varepsilon-1}{\varepsilon+2} .
\tag{6.5}
$$

- $a$: radius of the sphere (m); $k = q/\hbar$: photon wavenumber; $\varepsilon$: relative permittivity of the sphere; $\zeta(9) = 1.002$; $T$: temperature of the radiation (K).

The ninth power of temperature comes from $k^4$ in the Rayleigh cross-section, $k^2$ from the momentum transfer and $k^3$ from the photon density. The formula needs $ka\ll1$ for the photons that dominate the integral, $k\approx8k_BT/\hbar c$.

*Gas molecules on a sphere much larger than their de Broglie wavelength.* Then $\sigma_{\rm tr} = \pi a^2$, and with $\langle v^3\rangle = 8\sqrt{2/\pi}\,(k_BT/m)^{3/2}$ for a Maxwell distribution,

$$
\Lambda_{\rm gas} = \frac{8}{3\hbar^2}\,n\,a^2\sqrt{2\pi m}\,(k_BT)^{3/2} .
\tag{6.6}
$$

- $m$: mass of a gas molecule (kg); $n$: number density of the gas.

Script 04 evaluates these, taking $K = 1$ (the limit $\varepsilon\to\infty$; a real dielectric has $K^2<1$ and a proportionally smaller $\Lambda_{\rm photon}$) and capping the photon cross-section at $\pi a^2$ where $ka$ is not small:

| $\Lambda$ ($\text{m}^{-2}\,\text{s}^{-1}$) | Cosmic microwave background, 2.725 K | Thermal photons, 300 K | Ultra-high vacuum, $10^{12}\ \text{m}^{-3}$ at 300 K | Air, 1 atm, 300 K |
|---|---|---|---|---|
| Dust grain, $a = 10\ \mu$m | $2\times10^{10}$ | $3\times10^{24}$ | $4\times10^{27}$ | $9\times10^{40}$ |
| Dust particle, $a = 100$ nm | $2\times10^{-2}$ | $4\times10^{16}$ | $4\times10^{23}$ | $9\times10^{36}$ |
| Large molecule, $a = 10$ nm | $2\times10^{-8}$ | $4\times10^{10}$ | $4\times10^{21}$ | $9\times10^{34}$ |

The background-radiation and gas columns agree with Joos and Zeh's table to within an order of magnitude (their entries are powers of ten, in $\text{cm}^{-2}\,\text{s}^{-1}$, so smaller by $10^4$; for the 10 $\mu$m grain they give $10^{6}$, $10^{23}$ and $10^{36}$ for the microwave background, the laboratory vacuum and air). The quadratic law holds only for $\Delta x$ below the thermal wavelength of the scatterers: 5 mm for the microwave background, 50 $\mu$m for room-temperature photons, but 20 pm for air molecules, beyond which the rate saturates at the collision rate. In operator form, adding the body's own Hamiltonian,

$$
\frac{d\rho}{dt} = -\frac{i}{\hbar}[H,\rho]-\Lambda\,[x,[x,\rho]] ,
\tag{6.7}
$$

(no new symbols; one dimension, and $x$ is the position operator) since $\langle x\rvert[x,[x,\rho]]\lvert x'\rangle = (x-x')^2\rho(x,x')$. This is a Lindblad equation with $L = x$ and rate $2\Lambda$, and it is (5.3) with the record discarded. Its solution for a heavy body is $\rho(x,x',t) = \rho(x,x',0)\,e^{-\Lambda(x-x')^2t}$: coherence over a distance $\Delta x$ survives for $\tau_D = 1/(\Lambda\Delta x^2)$, and after a time $t$ the state is coherent only over $\ell\approx(\Lambda t)^{-1/2}$. A 100 nm dust particle in the best laboratory vacuum is localised to $\ell\approx2$ pm within a second. Worked example 1 gives more numbers.

### 6.3 Pointer states and einselection

Decoherence is not basis-independent: (1.1) destroys coherence between $\lvert 0\rangle$ and $\lvert 1\rangle$ and leaves those two states alone. The states that survive are the **pointer states**, and their selection by the form of the coupling is **environment-induced superselection**, or einselection (Zurek 1981, 1982). The criterion is stability: pointer states are those that become least entangled with the environment. Three regimes:

- *Interaction dominates* (the body's own dynamics is slow). Pointer states are eigenstates of the system operator $A$ in $H_I = \hbar A\otimes B$, since $[H_I,A]=0$ makes them stationary under the interaction. Forces between bodies depend on position, so $A$ is a function of position and macroscopic bodies are found localised. This is why position, and not momentum or energy, is the classical variable for a dust grain or a planet.
- *The system's own dynamics dominates* (the environment is slow or weak, $\tau_S\ll\tau_E$). Only $A(\omega=0)$ of (3.5) is effective, and the pointer states are energy eigenstates. This is why atoms are found in energy levels.
- *Comparable.* For a harmonic oscillator coupled through position, the states that generate entropy most slowly are coherent states, a compromise between position and momentum (the "predictability sieve" of Zurek, Habib and Paz 1993). Section 3.5 showed it directly: a coherent state stays pure under damping.

A chemical example shows all three. Ammonia tunnels between its two pyramidal configurations at 23.9 GHz, fast compared with collisions at low pressure, and is found in energy eigenstates, symmetric and antisymmetric combinations of the two shapes (the ammonia maser depends on this). A sugar molecule has a tunnelling time between its mirror-image forms longer than the age of the universe; collisions monitor its shape continuously, and it is found left- or right-handed, never in the parity eigenstate that is its true ground state. Hund's 1927 "paradox" of optical isomers is resolved by einselection.

### 6.4 What decoherence does and does not explain

*Established.* Decoherence is a consequence of the Schrödinger equation for system plus environment, with no new postulate, and it is confirmed quantitatively: cat states in cavities and ion traps, fullerene interferometry with controlled gas pressure and controlled heating, superconducting circuits (Applications). It explains why interference between macroscopically distinct states is unobservable in practice; why there is a preferred basis and which one it is; and why the reduced state of a measuring apparatus is, to fantastic accuracy, diagonal in the pointer basis with the Born probabilities on the diagonal, so that all local predictions agree with those of a classical probability distribution over pointer readings.

*Not explained.* A measurement has one outcome. After decoherence the global state is still the superposition $a\lvert 0\rangle\lvert E_0\rangle+b\lvert 1\rangle\lvert E_1\rangle$. The reduced density matrix $\operatorname{diag}(\lvert a\rvert^2,\lvert b\rvert^2)$ is an *improper* mixture (Module 13; the term is d'Espagnat's): it gives the same predictions as an ensemble in which each system is definitely in $\lvert 0\rangle$ or in $\lvert 1\rangle$, but it was obtained by a partial trace, and the partial trace is justified by the Born rule, the very rule whose origin is in question. Decoherence turns "and" into something that behaves, for every feasible experiment, like "or". It does not say which alternative occurs, or whether only one does. Nor does it derive the Born rule; proposed derivations within unitary quantum mechanics (Zurek's envariance, the decision-theoretic argument of Deutsch and Wallace) are debated.

*How the interpretations use it.* What one adds to decoherence defines the main positions ([Module 29](../29-foundations-interpretations/README.md)). In Everett's interpretation nothing is added: decoherence defines the branches, and all occur. In Copenhagen-style and information-based views the state is a tool for an agent's predictions and decoherence explains where the classical description may be placed. In collapse models the Schrödinger equation is modified so that superpositions of sufficiently different mass distributions really do end; these models make predictions that differ from quantum mechanics and are being tested by exactly the matter-wave experiments described below. In de Broglie–Bohm theory particle positions are added, and decoherence explains why empty branches stop mattering. Most working physicists use decoherence as sufficient "for all practical purposes" (Bell's phrase, not meant kindly) and differ on whether anything more is needed. What is not contested is the calculation.

One further development, **quantum Darwinism** (Zurek 2009), asks how many independent fragments of the environment carry a copy of the pointer information. In scattering models the answer is very many: a tiny fraction of the photons scattered from an object suffices to determine its position, so many observers can find it out without disturbing it or each other. This redundancy is proposed as the operational meaning of objectivity. It is an active research programme, with some experimental tests in small photonic and spin systems, not yet a settled part of the theory.

## 7. Oscillator baths, noise and dissipation

### 7.1 Linear response and the fluctuation–dissipation theorem

The spectrum $\gamma(\omega)$ of (3.6) describes the bath's fluctuations. Its response to being pushed is described by a retarded Green's function. Perturb any system in equilibrium by $H\to H-f(t)A$. First-order perturbation theory in the interaction picture (Module 08, equation 1.1) gives $\delta\langle A(t)\rangle = \int\chi(t-t')f(t')\,dt'$ with the **Kubo formula**

$$
\chi(t) = \frac{i}{\hbar}\,\theta(t)\,\big\langle[A(t),A(0)]\big\rangle,\qquad
\chi(\omega) = \int_0^\infty\chi(t)\,e^{i\omega t}\,dt = \chi'(\omega)+i\chi''(\omega).
\tag{7.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $f(t)$ | classical generalised force coupled to $A$ | J$/[A]$ |
| $\chi(t)$ | response function (susceptibility): a retarded Green's function, zero for $t<0$ | $[A]^2\,\text{J}^{-1}\,\text{s}^{-1}$ |
| $\theta(t)$ | unit step function: 1 for $t>0$, 0 for $t<0$ | dimensionless |
| $A(t)$ | the operator $A$ in the Heisenberg picture of the unperturbed system; $\langle\cdot\rangle$ is the equilibrium average | $[A]$ |
| $\chi'$, $\chi''$ | real (reactive) and imaginary (dissipative) parts of $\chi(\omega)$ | $[A]^2\,\text{J}^{-1}$ |

Everything a geophysicist knows about causal response functions applies. $\chi(\omega)$ is analytic in the upper half-plane, its real and imaginary parts are Kramers–Kronig transforms of each other, and the mean power absorbed from a drive $f_0\cos\omega t$ is $\tfrac12\omega\chi''(\omega)f_0^2$, so $\omega\chi''\ge0$. For a seismometer $\chi$ is the instrument response; for a medium it is the compliance, and $\chi''/\chi'$ is $1/Q$.

Define the fluctuation spectrum $\tilde S(\omega) = \int dt\,e^{i\omega t}\langle A(t)A(0)\rangle$, which is (3.6) for the operator $A$ and has the spectral form (3.9). The Fourier transform of $\langle A(0)A(t)\rangle$ is $\tilde S(-\omega)$, so the commutator in (7.1) has transform $\tilde S(\omega)-\tilde S(-\omega)$, and the step function contributes $\pi\delta+i\mathcal P$ as in (3.6). Therefore $\chi''(\omega) = [\tilde S(\omega)-\tilde S(-\omega)]/2\hbar$. Combining this with the detailed-balance relation $\tilde S(-\omega) = e^{-\hbar\omega/k_BT}\tilde S(\omega)$ of (3.9):

$$
\bar S(\omega)\equiv\tfrac12\big[\tilde S(\omega)+\tilde S(-\omega)\big] = \hbar\,\chi''(\omega)\coth\!\frac{\hbar\omega}{2k_BT}
\ \xrightarrow{\ \hbar\omega\ll k_BT\ }\ \frac{2k_BT}{\omega}\,\chi''(\omega).
\tag{7.2}
$$

**Symbols**

- $\tilde S(\omega)$: unsymmetrised, two-sided noise spectrum of $A$; positive $\omega$ is the rate at which the system can absorb energy from a probe, negative $\omega$ the rate at which it emits ($[A]^2$ s).
- $\bar S(\omega)$: symmetrised spectrum, the quantity a classical spectrum analyser reports ($[A]^2$ s). The one-sided spectral density used in engineering is $2\bar S$.

This is the **fluctuation–dissipation theorem** (Callen and Welton 1951). The thermal noise of any system in equilibrium is fixed by the dissipative part of its linear response. Its classical limit contains Nyquist's formula for the voltage noise of a resistor and the Brownian noise of a pendulum. The quantum form adds two things. At $k_BT\ll\hbar\omega$, $\bar S\to\hbar\lvert\chi''\rvert$: zero-point fluctuations, which cannot be removed by cooling. And the unsymmetrised spectrum is asymmetric, $\tilde S(\pm\omega) = 2\hbar\chi''(\omega)\,[\bar n(\omega)+1,\ \bar n(\omega)]$ for $\omega>0$: a quantum probe such as a qubit, which measures emission and absorption separately through $\gamma_\downarrow$ and $\gamma_\uparrow$, sees the difference. At zero temperature a bath can absorb but cannot emit.

### 7.2 The Caldeira–Leggett model

The standard microscopic model of dissipation couples a particle linearly to a bath of harmonic oscillators (Caldeira and Leggett 1983):

$$
H = \frac{p^2}{2m}+V(x)+\sum_j\left[\frac{p_j^2}{2m_j}+\frac12m_j\omega_j^2\Big(x_j-\frac{c_j}{m_j\omega_j^2}\,x\Big)^{2}\right],
\qquad
J(\omega) = \frac{\pi}{2}\sum_j\frac{c_j^2}{m_j\omega_j}\,\delta(\omega-\omega_j).
\tag{7.3}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $x,p,m$ | position, momentum and mass of the particle; $V$ its potential | m, kg m/s, kg, J |
| $x_j,p_j,m_j,\omega_j$ | coordinates, momenta, masses and frequencies of the bath oscillators | m, kg m/s, kg, rad/s |
| $c_j$ | coupling constants | $\text{kg}\,\text{s}^{-2}$ |
| $J(\omega)$ | bath spectral density; by (7.1) it is $\chi''(\omega)$ of the bath force $\sum_jc_jx_j$ | $\text{kg}\,\text{s}^{-2}$ |

The model is less special than it looks: any environment that is only weakly perturbed, mode by mode, is equivalent to it, and all that matters is $J(\omega)$. Because the bath is harmonic its Heisenberg equations are solved exactly as driven oscillators (Module 04, Section 9). Substituting the solution for $x_j(t)$ into the particle's equation and integrating by parts once gives the **quantum Langevin equation**

$$
m\ddot x+m\int_0^t\gamma(t-s)\,\dot x(s)\,ds+V'(x) = \xi(t),\qquad
m\gamma(t) = \frac{2}{\pi}\int_0^\infty\frac{J(\omega)}{\omega}\cos\omega t\,d\omega,\qquad
\bar S_\xi(\omega) = \hbar J(\lvert\omega\rvert)\coth\frac{\hbar\lvert\omega\rvert}{2k_BT} .
\tag{7.4}
$$

**Symbols**

- $\gamma(t)$: friction memory kernel ($\text{s}^{-2}$); $\xi(t)$: fluctuating force, a linear combination of the bath's initial coordinates and momenta (N); $\bar S_\xi$: its symmetrised spectrum ($\text{N}^2$ s), an instance of (7.2).

Friction and noise come from the same bath and are tied by (7.2). The **Ohmic** choice $J(\omega) = m\gamma_0\,\omega$ (up to a cutoff $\omega_c$) gives $\gamma(t) = 2\gamma_0\delta(t)$ and ordinary friction $m\gamma_0\dot x$, with white force noise $\bar S_\xi = 2m\gamma_0k_BT$ in the classical limit: the Langevin equation of Brownian motion. Spectral densities $\propto\omega^s$ with $s<1$ and $s>1$ are called sub- and super-Ohmic; phonons in three dimensions are super-Ohmic.

For the density matrix, apply the Redfield equation (3.4) with $A\to x$ and $B\to-\xi/\hbar$ and no secular approximation, split $C(\tau)$ into its symmetric part (the noise, $\bar S_\xi$) and antisymmetric part (the response, $J$), and use $\tilde x(-\tau)\approx x-p\tau/m$ over the short memory of the bath. For an Ohmic bath at high temperature, $k_BT\gg\hbar\omega_c$, the result is the **Caldeira–Leggett master equation**

$$
\frac{d\rho}{dt} = -\frac{i}{\hbar}[H_S,\rho]-\frac{i\gamma_0}{2\hbar}\,[x,\{p,\rho\}]-\frac{m\gamma_0k_BT}{\hbar^2}\,[x,[x,\rho]] .
\tag{7.5}
$$

- $H_S = p^2/2m+V(x)$; $\gamma_0$: damping rate, defined by $d\langle p\rangle/dt = -\gamma_0\langle p\rangle+\dots$ ($\text{s}^{-1}$).

The second term is friction, the third is momentum diffusion at the rate $d\langle p^2\rangle/dt = 2m\gamma_0k_BT$, and together they take $\langle p^2\rangle$ to $mk_BT$. The third term is also (6.7) with $\Lambda = m\gamma_0k_BT/\hbar^2$. A superposition of two positions $\Delta x$ apart therefore decoheres in

$$
\tau_D = \frac{\hbar^2}{m\gamma_0k_BT\,\Delta x^2} = \tau_R\left(\frac{\lambda_{\rm th}}{\Delta x}\right)^{2},\qquad\tau_R = \frac{1}{\gamma_0},\quad\lambda_{\rm th} = \frac{\hbar}{\sqrt{mk_BT}} .
\tag{7.6}
$$

- $\tau_R$: relaxation (momentum damping) time (s); $\lambda_{\rm th}$: thermal de Broglie wavelength of the *body* (m).

This ratio (Zurek 1991) is the cleanest statement of why the macroscopic world is classical. For $m = 1$ g, $T = 300$ K and $\Delta x = 1$ cm it is $3\times10^{-41}$. Even a pendulum so well isolated that its damping time is the age of the universe, $4\times10^{17}$ s, would lose coherence between positions a centimetre apart in $10^{-23}$ s. The formula should not be pushed that far, since the Markov and high-temperature assumptions fail long before, but the conclusion survives: **decoherence is not dissipation**. It is faster by the square of the ratio of the separation to a quantum length, and a system can be decohered completely by an environment that takes essentially no energy from it. Equation (7.5) is not exactly of Lindblad form and can violate positivity for states narrower than $\lambda_{\rm th}$; a term $-(\gamma_0/16mk_BT)[p,[p,\rho]]$, negligible at high temperature, repairs it.

### 7.3 The spin–boson model

A two-state system coupled to the same bath is the spin–boson model, the standard description of a qubit, a tunnelling defect, or an electron transfer reaction:

$$
H = -\frac{\hbar\Delta}{2}\sigma_x+\frac{\hbar\epsilon}{2}\sigma_z+\sum_j\hbar\omega_jb_j^\dagger b_j+\frac{\sigma_z}{2}\sum_j\hbar\lambda_j\big(b_j+b_j^\dagger\big),
\qquad J(\omega) = \pi\sum_j\lambda_j^2\,\delta(\omega-\omega_j) = 2\pi\alpha\,\omega\,e^{-\omega/\omega_c}.
\tag{7.7}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\Delta$ | tunnelling frequency between the two $\sigma_z$ states | rad/s |
| $\epsilon$ | bias (asymmetry) | rad/s |
| $b_j$, $\lambda_j$ | bath-mode annihilation operators; couplings | dimensionless, rad/s |
| $J(\omega)$ | spectral density in frequency units; the last form is the Ohmic case | rad/s |
| $\alpha$ | dimensionless coupling (Kondo parameter) | dimensionless |
| $\omega_c$ | cutoff frequency of the bath | rad/s |

Two limits connect to what has been done. With $\Delta = 0$ the model is **pure dephasing** and exactly solvable: populations are constant and $\lvert\rho_{01}(t)\rvert = \lvert\rho_{01}(0)\rvert e^{-\chi_\phi(t)}$ with $\chi_\phi$ given by (7.9) below and noise spectrum $\bar S(\omega) = J(\lvert\omega\rvert)\coth(\hbar\lvert\omega\rvert/2k_BT)$. With $\epsilon = 0$ and $\alpha\ll1$ the eigenstates are those of $\sigma_x$, the coupling is transverse, and (3.7) gives $1/T_1 = \tfrac12J(\Delta)\coth(\hbar\Delta/2k_BT)$ and $T_2 = 2T_1$.

Beyond weak coupling the Ohmic model at zero temperature has three regimes (Leggett et al. 1987). For $\alpha<\tfrac12$ the system oscillates coherently between the wells at a renormalised frequency $\Delta_r\sim\Delta(\Delta/\omega_c)^{\alpha/(1-\alpha)}$, with damping. For $\tfrac12<\alpha<1$ it relaxes without oscillating. For $\alpha>1$ the renormalised tunnelling vanishes: the system stays in the well where it was put, **localised by its environment**, a quantum phase transition driven by dissipation. None of this is visible in a Born–Markov treatment. It is why macroscopic quantum coherence of the flux in a SQUID, the system for which Caldeira and Leggett built the model, requires $\alpha\ll1$.

### 7.4 Noise spectra, $T_1$, $T_\phi$ and echoes

In the laboratory the bath is characterised by measured noise spectra. Write the qubit Hamiltonian as $H = -\tfrac12\hbar[\omega_q+\delta\omega_\parallel(t)]\sigma_z+\tfrac12\hbar\,\delta\omega_\perp(t)\sigma_x$, where $\delta\omega_{\parallel,\perp}$ are bath operators or classical noise. Then (3.7) and (3.10) give

$$
\frac{1}{T_1} = \tfrac14\big[\tilde S_\perp(\omega_q)+\tilde S_\perp(-\omega_q)\big] = \tfrac12\bar S_\perp(\omega_q),
\qquad
\frac{1}{T_\phi} = \tfrac12\bar S_\parallel(0)\quad\text{(white noise)} .
\tag{7.8}
$$

- $\tilde S_{\perp,\parallel}$, $\bar S_{\perp,\parallel}$: unsymmetrised and symmetrised spectra of the transverse and longitudinal frequency noise ($\text{rad}^2\,\text{s}^{-1}$).

**Relaxation probes the noise at the qubit frequency; dephasing probes it at zero frequency.** A qubit is a spectrometer of its environment, and the ratio $\gamma_\uparrow/\gamma_\downarrow$ is a thermometer. The dephasing result is the white-noise case of a general one. The coherence accumulates a random phase $\varphi = \int_0^ty(t')\,\delta\omega_\parallel(t')\,dt'$, where $y(t') = \pm1$ changes sign at each refocusing $\pi$ pulse. For Gaussian noise $\langle e^{i\varphi}\rangle = e^{-\langle\varphi^2\rangle/2}$, so

$$
\lvert\rho_{01}(t)\rvert\propto e^{-\chi_\phi(t)},\qquad
\chi_\phi(t) = \frac12\int_{-\infty}^{\infty}\frac{d\omega}{2\pi}\,\bar S_\parallel(\omega)\,\lvert Y_t(\omega)\rvert^2,\qquad Y_t(\omega) = \int_0^ty(t')\,e^{i\omega t'}\,dt' .
\tag{7.9}
$$

- $Y_t(\omega)$: Fourier transform of the sign function of the pulse sequence (s); $\lvert Y_t\rvert^2$ is the **filter function**.

For free evolution $\lvert Y_t\rvert^2 = 4\sin^2(\omega t/2)/\omega^2$, a low-pass filter of width $1/t$ whose integral is $2\pi t$, which gives $\chi_\phi = \tfrac12\bar S_\parallel(0)\,t$ for white noise. A Hahn echo ($\pi$ pulse at $t/2$) has $\lvert Y_t\rvert^2 = 16\sin^4(\omega t/4)/\omega^2$, which vanishes as $\omega^2$ at low frequency: static and slow noise is removed. A train of $N$ pulses (CPMG, and its relatives: **dynamical decoupling**) is a band-pass filter at $\omega\approx\pi N/t$. This is lock-in detection with the qubit as the mixer, and stepping $N$ maps out $\bar S_\parallel(\omega)$.

Real solid-state qubits face noise with $\bar S_\parallel\propto1/\lvert\omega\rvert$ from fluctuating charges, spins and defects. Then $\bar S(0)$ diverges, (7.8) is meaningless and the Markov approximation fails: (7.9) gives $\chi_\phi\propto t^2$ up to logarithms, a Gaussian decay whose time constant is called $T_2^*$, as in (6.1), and an echo recovers a longer $T_{2E}$. One therefore meets three coherence times: $T_2^*$ (free decay, including quasi-static noise), $T_{2E}$ or $T_2^{\rm DD}$ (with refocusing), and the limit $2T_1$.

### 7.5 Non-Markovian dynamics in brief

The Lindblad equation fails when the bath remembers. The characteristic signatures:

- *Non-exponential decay*: Gaussian for quasi-static noise (above); quadratic at short times for any bath, the origin of the Zeno effect (Module 08, equation 3.4); power-law tails at very long times, from the lower edge of the bath spectrum.
- *Revivals.* An atom resonant with one damped cavity mode sees a Lorentzian bath of width $\kappa$. For coupling $g\ll\kappa$ the atom decays at the Purcell rate $4g^2/\kappa$. For $g\gg\kappa$ the energy returns: vacuum Rabi oscillations at $2g$, the strong-coupling regime of cavity and circuit QED. The discrete ladder of Module 08, equation (3.10), with its echoes at the Heisenberg time, is another case.
- *Information backflow.* Under any channel the distinguishability of two states (their trace distance) cannot increase, so under a Markovian evolution it decreases monotonically. A temporary increase is a witness of memory (Breuer, Laine and Piilo 2009).

The theoretical tools are the Nakajima–Zwanzig projection-operator equation, which keeps the memory integral of (3.2) exactly; time-convolutionless expansions, which give (3.8) with time-dependent and sometimes negative rates; enlarging the system to include the part of the bath that remembers (the cavity mode above, after which the rest is Markovian); and numerically exact methods such as hierarchical equations of motion and tensor-network influence functionals.

## Worked examples

### Example 1. A dust grain, a fullerene, and the vacuum they need

*A silica grain.* Radius $a = 10\ \mu$m, density 2200 kg/m³, mass $9.2\times10^{-12}$ kg. Suppose it were prepared in a superposition of two positions $\Delta x = 1\ \mu$m apart. From the table in Section 6.2 and $\tau_D = 1/(\Lambda\Delta x^2)$:

| Environment | Regime | $\tau_D$ |
|---|---|---|
| Microwave background alone | long wavelength, $\Lambda = 1.6\times10^{10}\ \text{m}^{-2}\text{s}^{-1}$ (for $K = 1$) | 60 s |
| 300 K thermal photons | long wavelength (marginal), $\Lambda\approx3\times10^{24}$ | $3\times10^{-13}$ s |
| Ultra-high vacuum, $10^{12}\ \text{m}^{-3}$ | saturated: $\Delta x\gg20$ pm, rate $= n\pi a^2\bar v$ | $7\times10^{-6}$ s |
| Air at 1 atm | saturated | $3\times10^{-19}$ s |

Here $\bar v = 470$ m/s is the mean speed of an air molecule. For the gas rows the quadratic formula would overestimate the rate by many orders of magnitude; once $\Delta x$ exceeds the molecules' wavelength each collision is a complete position measurement and the rate is the collision rate, $3.6\times10^{18}\ \text{s}^{-1}$ in air. Even in intergalactic space, with nothing but the 2.7 K background, the superposition lasts only minutes: one minute with the table's $K = 1$, about four minutes with $K^2\approx0.23$ for silica, whose permittivity is about 3.8 at microwave frequencies (the other rows are in the geometric regime and do not depend on $K$). In any laboratory it lasts microseconds at best. The grain's own Schrödinger dynamics over such times is negligible, so position is the pointer basis.

*A fullerene.* Hornberger et al. (2003) sent C$_{70}$ (mass 841 u) at $v = 117$ m/s, de Broglie wavelength $h/mv = 4.1$ pm, through a Talbot–Lau interferometer of three gratings with period 991 nm separated by $L = 0.22$ m, and added gas. The interfering paths are separated by up to about the grating period, $10^{4}$ to $10^{5}$ gas wavelengths, so the regime is saturated: one collision anywhere in the flight removes that molecule from the interference pattern. The fringe visibility is then the probability of no collision,

$$
\mathcal V(p) = \mathcal V_0\,e^{-p/p_0},\qquad p_0 = \frac{k_BT}{2L\,\sigma_{\rm eff}} .
$$

- $\mathcal V$: fringe visibility; $p$: gas pressure (Pa); $p_0$: decoherence pressure (Pa); $\sigma_{\rm eff}$: collision cross-section averaged over the velocity distribution of the gas and including the factor $\bar v_{\rm gas}/v$ for a slow molecule in a fast gas ($\text{m}^2$).

The cross-section is set by the van der Waals attraction $-C_6/r^6$, not by the size of the molecule, because a deflection too small to remove the molecule from the beam still carries away which-path information. For a potential of this form the paper gives $\sigma_{\rm eff} = (C_6/\hbar)^{2/5}\,v_g^{3/5}\,v^{-1}\,[8.4946+1.6989\,v^2/v_g^2]$, with $v_g = \sqrt{2k_BT/m_g}$ the most probable speed of a gas molecule of mass $m_g$ and $C_6$ the van der Waals coefficient (J m⁶). With the paper's value for C$_{70}$–methane, $C_6 = 3.3\ \text{meV nm}^6 = 5.3\times10^{-76}\ \text{J m}^6$, and $v_g = 558$ m/s at 300 K, this is $\sigma_{\rm eff} = 9.8\times10^{-17}\ \text{m}^2$ (98 nm²), about 65 times the geometric cross-section of the collision pair (the paper says two orders of magnitude), and $p_0 = 1.0\times10^{-6}$ mbar (script 04). The paper's full calculation, which also accounts for the velocity selection and the finite detector, and the measurement both give about $0.8\times10^{-6}$ mbar for methane. The measured visibility fell exponentially over the range scanned, up to $2.5\times10^{-6}$ mbar, with decoherence pressures in agreement with theory for a range of monatomic and molecular gases (the paper quotes an uncertainty of about 15% in the pressure measurement). Thermal photons are irrelevant for a cold molecule this small: (6.5) with $a^3K$ replaced by the polarisability volume $1.0\times10^{-28}\ \text{m}^3$ gives $\Lambda = 4\times10^{2}\ \text{m}^{-2}\text{s}^{-1}$ at 300 K and a rate of $4\times10^{-10}\ \text{s}^{-1}$ at $\Delta x = 1\ \mu$m. A *hot* molecule is another matter: it emits its own thermal radiation, and each photon of wavelength shorter than the path separation localises it (Hackermüller et al. 2004; Applications).

### Example 2. Watching a cat state decohere: the Paris cavity experiment

Deléglise et al. (2008) stored a microwave field in a superconducting cavity at 51.1 GHz with energy damping time $T_c = 1/\kappa = 0.13$ s, so $Q = \omega_cT_c = 4.2\times10^{10}$, at 0.8 K, where $\bar n = 1/(e^{h\nu/k_BT}-1) = 0.049$. A single Rydberg atom crossing the cavity, off resonance, shifts the phase of the field by $\pm\chi$ depending on its state. Preparing the atom in a superposition and then detecting it leaves a coherent field of mean photon number $n_m = 3.5$ in a superposition of two phases with $\chi = 0.37\pi$, of size

$$
D^2 = 4n_m\sin^2\chi = 11.8\ \text{photons}.
$$

- $n_m$: mean photon number of the initial coherent field; $\chi$: phase shift per atomic state (rad); $D$: distance between the two components in phase space.

By (3.15) and (3.16):

| | $T_D$ |
|---|---|
| Zero temperature, $2T_c/D^2$ | 22.0 ms |
| With $\bar n = 0.049$, $2T_c/[D^2(1+2\bar n)+4\bar n]$ | 19.8 ms |
| Measured | $17\pm3$ ms |

(The paper quotes 22 ms and 19.5 ms for the two theoretical values.) A smaller cat with $D^2 = 8$ gave 28 ms, against 29 ms from the formula. The field loses a photon on average every $T_c/n_m = 37$ ms; the coherence is half gone after $T_D\ln2 = 15$ ms, the time it takes to lose 0.4 of a photon. Successive atoms were used to reconstruct the full Wigner function at intervals of a few milliseconds, giving a film of the fringes fading while the two Gaussian components hardly move. Script 03 reproduces it, and also shows that the Wigner function becomes non-negative everywhere at $t = T_c\ln[(2+2\bar n)/(1+2\bar n)] = 84$ ms. The earlier experiment of Brune et al. (1996) showed the same $D^2$ scaling without full tomography, in a cavity with a damping time of a fraction of a millisecond.

Scale this up. A 1 g pendulum at 1 Hz has $x_{\rm zpf} = \sqrt{\hbar/2m\omega} = 9\times10^{-17}$ m. A superposition of positions 1 mm apart has $D^2 = (\Delta x/2x_{\rm zpf})^2\approx3\times10^{25}$, and $T_D$ is $7\times10^{-26}$ of the damping time before thermal factors of $2\bar n+1\sim10^{13}$ are included.

### Example 3. Reading a transmon's specification sheet

A transmon is a weakly anharmonic superconducting LC circuit used as a qubit (Module 16). Take values typical of large processors in 2023–25: $\omega_q/2\pi = 5.0$ GHz, $T_1 = 100\ \mu$s, echo coherence time $T_{2E} = 120\ \mu$s, at a refrigerator temperature of 20 mK.

*Quality factor.* $Q = \omega_qT_1 = 3.1\times10^{6}$: the circuit rings three million radians before losing its energy. The best published devices (2025) are several times better on average and nearly ten times better at their best: Bland et al. (2025) report tantalum-on-silicon transmons with a mean time-averaged $Q$ of $1\times10^{7}$ across 45 qubits, and a best qubit with $Q$ up to $2.5\times10^{7}$ and $T_1$ up to 1.68 ms.

*Pure dephasing.* By (3.11), $1/T_\phi = 1/T_{2E}-1/2T_1 = (8333-5000)\ \text{s}^{-1}$, so $T_\phi = 300\ \mu$s. The qubit is closer to the limit $2T_1 = 200\ \mu$s than to being dephasing-dominated.

*Noise at the qubit frequency.* By (7.8), $\bar S_\perp(\omega_q) = 2/T_1 = 2\times10^{4}\ \text{rad}^2\,\text{s}^{-1}$.

*Temperature.* $\hbar\omega_q/k_B = 0.24$ K. At 20 mK the Boltzmann factor is $e^{-12}$ and $P_{\rm eq} = 6\times10^{-6}$. Measured residual excited-state populations are commonly $10^{-3}$ to $10^{-2}$; a value of 1% corresponds by (3.9) to an effective bath temperature of $\hbar\omega_q/[k_B\ln99] = 52$ mK. The qubit is a thermometer, and it reports that its environment is hotter than the refrigerator (stray infrared photons and non-equilibrium quasiparticles are the usual suspects).

*Error per gate.* For an idle or gate time $t_g\ll T_1,T_2$ the channel (3.12) shrinks the Bloch vector by $e^{-t_g/T_2}$ transversely and $e^{-t_g/T_1}$ longitudinally. The fidelity averaged over input states is $\tfrac12+\tfrac16(2e^{-t_g/T_2}+e^{-t_g/T_1})$, so

$$
1-\bar F\approx\frac{t_g}{3}\Big(\frac{1}{T_2}+\frac{1}{2T_1}\Big) .
$$

- $\bar F$: average fidelity with the ideal gate; $t_g$: gate duration (s).

For $t_g = 25$ ns this is $1.1\times10^{-4}$. Decoherence alone caps single-qubit fidelity near 99.99%, and a two-qubit gate of 40 ns acting on two such qubits near 99.96%. Error correction needs errors well below about 1% (Module 16), which is why $T_1$ of $100\ \mu$s, about 4000 gate times, is useful and $T_1$ of $1\ \mu$s, as in the first transmons of 2007, was not.

### Example 4. NMR relaxation in a water-filled rock

A proton spin in bulk water at room temperature has $T_1\approx T_2\approx2$ to 3 s, limited by the fluctuating dipolar field of neighbouring protons as the molecules tumble. In a rock pore the same water relaxes in milliseconds, because pore walls carry paramagnetic ions (Fe³⁺, Mn²⁺) whose electronic moments are 658 times a proton's. A molecule that diffuses to the wall sees a strong field fluctuating at all frequencies up to the inverse of its residence time, and by (7.8) the components at the Larmor frequency relax $T_1$ and those near zero frequency add to $1/T_2$. The wall is characterised by a *surface relaxivity* $\rho_2$ with units of velocity: magnetisation is destroyed at the wall at a rate $\rho_2$ times the local magnetisation density, per unit area.

If diffusion across the pore is fast compared with relaxation, $\rho_2a/D\ll1$, the magnetisation stays uniform, and its total, $M\propto V$, is lost through the surface $S$ at the rate $\rho_2SM/V$. Adding bulk relaxation and the dephasing of spins diffusing in a field gradient between echoes (Carr and Purcell 1954; it is (7.9) for the phase noise of a random walk):

$$
\frac{1}{T_2} = \frac{1}{T_{2B}}+\rho_2\frac{S}{V}+\frac{D\,(\gamma_pG\,T_E)^2}{12} .
\tag{W4.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $T_{2B}$ | bulk transverse relaxation time of the fluid | s |
| $\rho_2$ | transverse surface relaxivity; a few to a few tens of $\mu$m/s for sandstones | m/s |
| $S/V$ | surface-to-volume ratio of the pore; $3/a$ for a sphere of radius $a$ | $\text{m}^{-1}$ |
| $D$ | self-diffusion coefficient of the fluid; $2.3\times10^{-9}\ \text{m}^2/\text{s}$ for water at 25 °C | $\text{m}^2/\text{s}$ |
| $\gamma_p$ | proton gyromagnetic ratio, $2.675\times10^{8}$ | $\text{rad s}^{-1}\text{T}^{-1}$ |
| $G$ | magnetic field gradient | T/m |
| $T_E$ | echo spacing of the CPMG sequence | s |

Numbers, with $\rho_2 = 10\ \mu$m/s, $T_{2B} = 2.5$ s, and a logging tool with $G = 0.17$ T/m and $T_E = 1.2$ ms: the gradient term is $0.57\ \text{s}^{-1}$. A pore of radius $10\ \mu$m has $\rho_2S/V = 3\ \text{s}^{-1}$ and $T_2 = 250$ ms; a pore of radius $1\ \mu$m has $30\ \text{s}^{-1}$ and $T_2 = 32$ ms. The fast-diffusion condition holds comfortably: $\rho_2a/D = 0.04$ at 10 $\mu$m, and the exact lowest diffusion eigenvalue of a sphere with a relaxing wall (Brownstein and Tarr 1979) differs from $3\rho_2/a$ by 0.9% (script 04).

So **$T_2$ is a ruler for pore size**, $a\approx3\rho_2T_2$. A rock has a distribution of pores, each relaxing at its own rate if they are weakly connected by diffusion on the timescale of $T_2$, and the echo train is a sum of exponentials,

$$
M(t) = \int P(T_2)\,e^{-t/T_2}\,dT_2 ,
$$

- $M(t)$: echo amplitude, calibrated in porosity units; $P(T_2)$: porosity per unit $T_2$.

whose inversion for $P(T_2)$ is a Laplace inversion. The amplitude at $t=0$ is the total porosity, independent of lithology. The industry's empirical cutoff of 33 ms for sandstones separates water held by capillarity in small pores from producible fluid; with the numbers above it corresponds to a pore radius of $1\ \mu$m. The polarisation that all of this rests on is tiny. A tool operating at 2 MHz has $B_0 = 47$ mT, and at a formation temperature of 350 K, $P = \hbar\gamma_pB_0/2k_BT = 1.4\times10^{-7}$.

## Applications

**Coherence times of qubits.** The entries are representative and dated; "DD" means under dynamical decoupling.

| Platform | $T_1$ | $T_2$ | Gate time | What limits it |
|---|---|---|---|---|
| Transmon (superconducting circuit, about 5 GHz, 10–20 mK) | about 0.1 ms on large processors (2024); up to 1.68 ms in the best tantalum-on-silicon devices (Bland et al. 2025) | of order $T_1$ with echo; median echo $T_2$ of 0.54 ms over repeated measurements of one 2.9 GHz qubit in Tuokkola et al. (2025) | 20–50 ns | Dielectric loss in surface oxides and interfaces (two-level defects); quasiparticles; $1/f$ flux and charge noise; photon-number noise in the readout resonator |
| Trapped ion, hyperfine clock qubit (¹⁷¹Yb⁺, ⁴³Ca⁺, ⁹Be⁺) | effectively infinite | about 50 s without echo in ⁴³Ca⁺ (Harty et al. 2014); over 10 minutes with DD in ¹⁷¹Yb⁺ (Wang et al. 2017); 5500 s estimated by extrapolating data out to 960 s (Wang et al. 2021) | 1–100 $\mu$s | Magnetic-field noise, suppressed at field-insensitive "clock" points; local-oscillator phase noise; for optical qubits the upper-state lifetime (1.17 s for ⁴⁰Ca⁺ $D_{5/2}$) |
| NV centre in diamond, electron spin | about 6 ms at 300 K, set by phonons; over an hour at 3.7 K | Hahn echo 1.8 ms at 300 K in ¹²C-enriched diamond (Balasubramanian et al. 2009); 0.6 s with DD at 77 K in an ensemble (Bar-Gill et al. 2013); 1.58 s with DD at 3.7 K (Abobeih et al. 2018); 11 s reported in a 2026 preprint (Yamamoto et al., arXiv:2604.07439) | 10–100 ns | The ¹³C nuclear-spin bath and nitrogen electron spins: slow, nearly static noise that echoes remove. See Module 17 for the use of this sensitivity |

Two patterns. Coherence is longest where the qubit is least coupled to anything: nuclear and hyperfine spins, whose magnetic moments are small. That is also why they are slow to control, and the figure of merit is the ratio of coherence time to gate time: about $10^{3}$–$10^{4}$ for transmons, $10^{5}$–$10^{6}$ and more for ions. And every large improvement came from identifying a specific bath through its spectrum, by the methods of Section 7.4, and removing it: isotopic purification for NV centres, new materials for transmons, clock transitions and shielding for ions.

**Cavity QED and circuit QED.** Besides the cat-state experiments of Example 2, the Paris group counted photons without destroying them and watched single-photon quantum jumps of the cavity field (Gleyzes et al. 2007), a realisation of Section 4 with the atoms as the monitoring environment. S. Haroche and D. Wineland shared the 2012 Nobel Prize for these methods. The same physics in superconducting circuits has produced cat states of more than 100 photons (Vlastakis et al. 2013) and "cat qubits" in which the exponential suppression of one error type with $\lvert\alpha\rvert^2$, the other side of (3.15), is used for error correction.

**Matter-wave interferometry.** The Vienna experiments are the controlled tests of Section 6.2. After C$_{60}$ diffraction (Arndt et al. 1999) came collisional decoherence against gas pressure (Hornberger et al. 2003; Example 1) and decoherence by thermal emission, in which C$_{70}$ molecules were laser-heated before the interferometer and the fringes vanished as the internal temperature approached 3000 K, in agreement with (6.3) applied to the emitted photons (Hackermüller et al. 2004). Interference has since been shown for molecules of about 2000 atoms and masses above 25 000 u (Fein et al. 2019) and, most recently, for sodium clusters of more than 7000 atoms and masses above 170 000 u (Pedalino et al., Nature 2026). Each step required lower pressure, colder particles and better vibration isolation, as (6.5) and (6.6) dictate, and each bounds the parameters of collapse models (Module 29). Atom interferometers used as gravimeters ([Module 17](../17-quantum-metrology-sensing/README.md)) meet the same limits: background-gas collisions, scattered light and vibration set the usable interrogation time.

**NMR well logging and surface NMR.** Borehole NMR tools, in routine use since the 1990s, place a permanent magnet and a radio-frequency antenna against the borehole wall, operate at Larmor frequencies of roughly 0.5–2 MHz, and record CPMG echo trains with echo spacings of a fraction of a millisecond to about a millisecond. Inversion to a $T_2$ distribution gives lithology-independent porosity, the split into bound and free fluid (cutoffs near 33 ms in sandstones and about 92 ms in carbonates), and permeability estimates from empirical relations of the form $k\propto\phi^4T_{2,\rm LM}^2$, where $\phi$ is porosity and $T_{2,\rm LM}$ the logarithmic mean. Diffusion contrast from the tool's gradient, the last term of (W4.1), separates gas, oil and water. Surface NMR uses the Earth's field (Larmor frequency about 2 kHz at 50 $\mu$T) and a loop tens of metres across to detect groundwater directly; its $T_2^*$ carries the same pore-size information. In all of these the measured quantity is a decoherence rate.

**Thermal noise in geophysical instruments.** The classical limit of (7.2) sets the floor of every mechanical sensor. A mass $m$ on a suspension of resonance frequency $\omega_0$ and quality factor $Q$ feels a random force of one-sided spectral density $4k_BTm\omega_0/Q$, equivalent to an acceleration noise $4k_BT\omega_0/(mQ)$. A 4.5 Hz geophone element (11 g moving mass, damping 0.6 of critical) has a Brownian floor of about $7\times10^{-9}\ \text{m}\,\text{s}^{-2}/\sqrt{\text{Hz}}$; broadband seismometers and superconducting gravimeters reach far lower with large masses and high $Q$. Suspension and coating thermal noise, computed from measured mechanical loss by the same theorem, limit gravitational-wave interferometers in their most sensitive band. For all of these $k_BT/\hbar\omega\sim10^{10}$ or more (it is $6\times10^{10}$ at 100 Hz and 300 K) and the quantum corrections are invisible, but in optomechanical devices cooled to $\bar n<1$ the asymmetry between $\tilde S(\omega)$ and $\tilde S(-\omega)$ is measured directly as an imbalance of the motional sidebands.

## Computational lab

Run each script from the repository root, for example `.venv/bin/python modules/14-open-systems-decoherence/code/01_channels_choi_stinespring.py`. Each asserts its results against analytic values.

**`01_channels_choi_stinespring.py`** builds the three channels of Section 2 from their Kraus operators, forms the Choi matrix (1.5), recovers a Kraus set from its eigenvectors (1.6) and constructs the Stinespring isometry (1.7). It shows that the transpose has a Choi matrix with eigenvalue $-1$, that the depolarising family is completely positive only for $0\le p\le\tfrac43$, and that the Bloch-equation map is completely positive only if $T_2\le2T_1$. It exponentiates the Lindbladian of a qubit and checks (3.12).

![Images of the Bloch sphere under the standard channels; Choi spectrum of the depolarising family; lowest Choi eigenvalue of the T1-T2 map](figures/channels_choi.png)

*Left: the great circle of pure states and its image under each channel. Dephasing squeezes towards the axis, depolarising shrinks uniformly, amplitude damping shrinks and shifts towards $\lvert 0\rangle$. Centre: the shaded range of $p$ is where all Choi eigenvalues are non-negative. Right: the lowest Choi eigenvalue of the map with independent $T_1$ and $T_2$; it goes negative exactly at $T_2 = 2T_1$.* Try: build the Choi matrix of amplitude damping followed by a $\sigma_x$ flip and find a minimal Kraus set; verify numerically that the trace distance between two states never increases under any of the channels.

**`02_lindblad_and_trajectories.py`** solves the thermal-bath qubit master equation with QuTiP and checks (3.10), (3.11) and detailed balance; checks the steady state of a driven atom against the saturation formula of Module 08; then implements the quantum-jump algorithm (4.1)–(4.2) directly and compares the mean of 2000 trajectories with the master equation, the mean number of jumps with $\Gamma\int\rho_{ee}\,dt$, and the distribution of waiting times with its analytic form (by a Kolmogorov–Smirnov test).

![Qubit relaxation against analytic forms; single quantum trajectories; their average against the master equation; waiting-time distribution](figures/lindblad_trajectories.png)

*Top left: relaxation of the qubit in a thermal bath against (3.10) and (3.11). Top right: three individual trajectories of a driven atom with $\Omega = 3\Gamma$. Each is a Rabi oscillation, slightly distorted by the no-jump evolution, reset to the ground state at random times. Bottom left: their average is the damped oscillation of the density matrix. The damping of the ensemble is the dephasing of the individual oscillations by the random resets. Bottom right: the waiting-time density vanishes at zero delay, since an atom that has just emitted is in the ground state and cannot emit again at once (photon antibunching); the solid curve is the analytic density derived in Problem 7, and the dashed curve (right axis) is the conditional excited-state population (4.3) of an undriven atom that has not yet clicked.* Try: replace photon counting by the pair $L_\pm = (L\pm\beta)/\sqrt2$ with $\beta = 5$ and watch the trajectories become diffusive while the average is unchanged (Problem 12 does this for a measured qubit).

**`03_cat_state_decoherence_wigner.py`** evolves even and odd cat states under (3.13) with the parameters of Example 2. It checks the closed form (3.15) element by element, the parity, the thermal fringe formula (3.16), and the two decoherence times, and computes the negative volume of the Wigner function.

![Wigner function of an odd cat state at four times; decay of fringe amplitude and energy; decay of negative volume](figures/cat_decoherence.png)

*Top: the fringes between the two components fade within 20–50 ms while the components barely move towards the origin. Bottom left: fringe amplitude against (3.16), and the energy, which decays about six times more slowly. Bottom right: the negative volume, which reaches zero at a finite time.* Try: increase $\alpha$ to 3 (raise the truncation `N` to 60) and confirm $T_D\propto1/D^2$; replace the loss by pure dephasing, $L = a^\dagger a$, and observe that a cat along the real axis is then *not* a superposition of pointer states: the components smear into rings while number states are untouched.

**`04_scattering_decoherence_and_nmr_pores.py`** evaluates the localisation constant (6.4) by quadrature against (6.5) and (6.6), prints the table of Section 6.2, computes the full rate (6.3) for isotropic scattering through the crossover to saturation, and evaluates the effective cross-sections and the decoherence pressure of Example 1 from the van der Waals coefficients tabulated by Hornberger et al. The second half solves the diffusion eigenproblem of a spherical pore, then generates a noisy CPMG echo train from a bimodal pore-size distribution and inverts it by Tikhonov-regularised non-negative least squares with the regularisation set by the discrepancy principle.

![Localisation constant against radius; crossover from quadratic growth to saturation; synthetic echo train; true and recovered T2 distributions](figures/scattering_nmr.png)

*Top left: $\Lambda$ against radius for four environments; the dotted line shows what the Rayleigh $a^6$ law would give if wrongly extrapolated to $ka>1$. Top right: the decoherence rate grows as $\Delta x^2$ and saturates at the collision rate near $\Delta x\approx\hbar/\sqrt{mk_BT}$. Bottom: one thousand echoes and the recovered distribution. Total porosity and the bound-fluid fraction are recovered to better than half a porosity unit, but the peaks are broadened: only about eight singular values of the kernel lie above the noise.* Try: halve the noise and see how little the resolution improves (the singular values decay exponentially); shorten the train to 200 echoes and watch the long-$T_2$ peak lose its position; replace the sphere by a slab and check $S/V = 1/\text{half-width}$.

## Common pitfalls

- **Equating decoherence with dissipation.** Decoherence needs no energy exchange and is typically faster by $(\Delta x/\lambda_{\rm th})^2$ or $D^2/2$. A state can be fully decohered with its energy untouched.
- **Equating decoherence with collapse.** The reduced state becomes diagonal; the global state remains a superposition. A diagonal reduced density matrix obtained by a partial trace is not an ensemble of definite outcomes (Section 6.4).
- **Confusing dephasing of an ensemble with decoherence of each member.** Static inhomogeneity (different Larmor frequencies in different pores, shot-to-shot drifts) gives $T_2^*$ and is undone by an echo. Entanglement with a fluctuating environment gives $T_2$ and is not. Quote which time you mean.
- **Treating positivity as sufficient.** Maps that look harmless on single-system states (the transpose, a Bloch equation with $T_2>2T_1$, a Redfield equation used outside its range) give negative probabilities on entangled states. Check the Choi matrix.
- **Reading the no-jump branch as "nothing happened".** The absence of a click updates the state, through the anti-Hermitian part of $H_{\rm eff}$.
- **Taking trajectories or Kraus operators as unique.** They depend on how the environment is monitored. Only the channel, or the master equation, belongs to the system.
- **Using $\Lambda\Delta x^2$ beyond its range.** Once $\Delta x$ exceeds the wavelength of the scatterers the rate saturates at the scattering rate. For gas molecules that happens at tens of picometres.
- **Applying a Lindblad equation to $1/f$ noise.** The Markov assumption fails; decay is Gaussian, depends on the pulse sequence, and has no rate.
- **Factors of two.** Energy decay rate $\kappa$ against amplitude decay rate $\kappa/2$; one-sided against two-sided spectra; $\gamma_\phi$ defined as the coherence decay rate here but as half or twice that elsewhere; $J(\omega)$ with or without $\pi/2$. Always check a formula against a case you know, such as $T_2 = 2T_1$.
- **Assuming a classical noise model is always enough.** A random-unitary (classical noise) model reproduces dephasing exactly but can never reproduce relaxation to a pure ground state or the asymmetry $\gamma_\uparrow\ne\gamma_\downarrow$; those need a quantum bath.

## Summary

| Equation | Meaning |
|---|---|
| $\rho_{01}\to\rho_{01}\langle E_0\vert E_1\rangle$ (1.1) | Coherence is multiplied by the overlap of the environment states that record the two alternatives |
| $\mathcal E(\rho) = \sum_kK_k\rho K_k^\dagger$, $\sum_kK_k^\dagger K_k = \mathbb 1$ (1.2, 1.3) | Most general physical state change: a quantum channel |
| $J(\mathcal E) = \sum_{ij}\lvert i\rangle\langle j\rvert\otimes\mathcal E(\lvert i\rangle\langle j\rvert)\ge0$ (1.5) | Choi's test for complete positivity |
| $\mathcal E(\rho) = \operatorname{Tr}_E(V\rho V^\dagger)$ (1.7) | Stinespring: every channel is a unitary on a larger space |
| $\dot\rho = -\tfrac{i}{\hbar}[H,\rho]+\sum_k\gamma_k(L_k\rho L_k^\dagger-\tfrac12\{L_k^\dagger L_k,\rho\})$ (3.8) | Lindblad (GKSL) equation: most general Markovian evolution |
| $\gamma(\omega) = \int d\tau\,e^{i\omega\tau}\langle B(\tau)B(0)\rangle$, $\gamma(-\omega) = e^{-\hbar\omega/k_BT}\gamma(\omega)$ (3.6, 3.9) | Rates are bath noise spectra at the transition frequencies; detailed balance |
| $1/T_2 = 1/2T_1+1/T_\phi$ (3.11) | Coherence decays by relaxation and by pure dephasing; $T_2\le2T_1$ |
| $T_D = 2/(\kappa D^2)$ (3.15) | A superposition of coherent states a distance $D$ apart decoheres $D^2/2$ times faster than the energy decays |
| $H_{\rm eff} = H-\tfrac{i\hbar}{2}\sum_k\gamma_kL_k^\dagger L_k$; jump with probability $\gamma_k\langle L_k^\dagger L_k\rangle dt$ (4.1, 4.2) | Quantum trajectories: pure-state unravelling of the master equation |
| $p_m = \operatorname{Tr}(E_m\rho)$, $\rho\to M_m\rho M_m^\dagger/p_m$ (5.1) | Generalised measurement (POVM) |
| $d\rho = -k[X,[X,\rho]]dt+\sqrt{2k\eta}\,(X\rho+\rho X-2\langle X\rangle\rho)\,dW$ (5.3) | Continuous measurement of $X$; unread, it is dephasing in the eigenbasis of $X$ |
| $\Lambda = n\langle vq^2\sigma_{\rm tr}\rangle/3\hbar^2$, $\tau_D = 1/(\Lambda\Delta x^2)$ (6.4) | Scattering decoherence of a spatial superposition, long-wavelength limit |
| $\dot\rho = -\tfrac{i}{\hbar}[H,\rho]-\Lambda[x,[x,\rho]]$ (6.7) | Position is the pointer observable of a body monitored by scattering |
| $\bar S(\omega) = \hbar\chi''(\omega)\coth(\hbar\omega/2k_BT)$ (7.2) | Fluctuation–dissipation theorem |
| $\tau_D/\tau_R = (\lambda_{\rm th}/\Delta x)^2$ (7.6) | Decoherence against relaxation for quantum Brownian motion |
| $1/T_1 = \tfrac12\bar S_\perp(\omega_q)$, $1/T_\phi = \tfrac12\bar S_\parallel(0)$ (7.8) | A qubit as a spectrometer of its bath |
| $\chi_\phi = \tfrac12\int\frac{d\omega}{2\pi}\bar S_\parallel(\omega)\lvert Y_t(\omega)\rvert^2$ (7.9) | Dephasing under a pulse sequence: noise seen through a filter |
| $1/T_2 = 1/T_{2B}+\rho_2S/V+D(\gamma_pGT_E)^2/12$ (W4.1) | NMR relaxation in a pore: $T_2$ measures pore size |

## Further reading

**Textbooks**

- M. A. Nielsen and I. L. Chuang, *Quantum Computation and Quantum Information* (Cambridge University Press, 2000), chapter 8: quantum operations, Kraus representation, the standard channels, with proofs.
- H.-P. Breuer and F. Petruccione, *The Theory of Open Quantum Systems* (Oxford University Press, 2002), chapter 3 (master equations, including the microscopic derivation followed in Section 3 and the Caldeira–Leggett equation) and chapter 4 (decoherence).
- M. Schlosshauer, *Decoherence and the Quantum-to-Classical Transition* (Springer, 2007), chapters 2–5: the most complete single treatment of Sections 6 and 7, with the scattering calculation done carefully.
- S. Haroche and J.-M. Raimond, *Exploring the Quantum: Atoms, Cavities, and Photons* (Oxford University Press, 2006), chapters 4 and 7: open systems, trajectories and cat states from the experimenters.
- H. M. Wiseman and G. J. Milburn, *Quantum Measurement and Control* (Cambridge University Press, 2010), chapters 1, 3 and 4: generalised and continuous measurement.
- J. Preskill, *Lecture Notes for Physics 229: Quantum Information and Computation*, chapter 3 (available from the author's Caltech web page).
- G. R. Coates, L. Xiao and M. G. Prammer, *NMR Logging: Principles and Applications* (Halliburton Energy Services, 1999); K.-J. Dunn, D. J. Bergman and G. A. LaTorraca, *Nuclear Magnetic Resonance: Petrophysical and Logging Applications* (Pergamon, 2002).

**Reviews**

- W. H. Zurek, "Decoherence, einselection, and the quantum origins of the classical", Rev. Mod. Phys. 75, 715 (2003), arXiv:quant-ph/0105127; and "Decoherence and the transition from quantum to classical", Physics Today 44(10), 36 (1991).
- M. Schlosshauer, "Decoherence, the measurement problem, and interpretations of quantum mechanics", Rev. Mod. Phys. 76, 1267 (2004), arXiv:quant-ph/0312059; "Quantum decoherence", Phys. Rep. 831, 1 (2019), arXiv:1911.06282.
- A. J. Leggett et al., "Dynamics of the dissipative two-state system", Rev. Mod. Phys. 59, 1 (1987).
- A. A. Clerk et al., "Introduction to quantum noise, measurement, and amplification", Rev. Mod. Phys. 82, 1155 (2010), arXiv:0810.4729: noise spectra, the fluctuation–dissipation theorem and quantum limits, with the conventions of Section 7.
- M. B. Plenio and P. L. Knight, "The quantum-jump approach to dissipative dynamics in quantum optics", Rev. Mod. Phys. 70, 101 (1998).
- K. Jacobs and D. A. Steck, "A straightforward introduction to continuous quantum measurement", Contemp. Phys. 47, 279 (2006), arXiv:quant-ph/0611067: the derivation of (5.3) at length.
- P. Krantz et al., "A quantum engineer's guide to superconducting qubits", Appl. Phys. Rev. 6, 021318 (2019), arXiv:1904.06560: Section 7.4 in practice.

**Original papers**

- M.-D. Choi, Linear Algebra Appl. 10, 285 (1975). V. Gorini, A. Kossakowski and E. C. G. Sudarshan, J. Math. Phys. 17, 821 (1976). G. Lindblad, Commun. Math. Phys. 48, 119 (1976).
- E. Joos and H. D. Zeh, "The emergence of classical properties through interaction with the environment", Z. Phys. B 59, 223 (1985). K. Hornberger and J. E. Sipe, "Collisional decoherence reexamined", Phys. Rev. A 68, 012105 (2003).
- A. O. Caldeira and A. J. Leggett, Physica A 121, 587 (1983). H. B. Callen and T. A. Welton, Phys. Rev. 83, 34 (1951).
- J. Dalibard, Y. Castin and K. Mølmer, Phys. Rev. Lett. 68, 580 (1992).
- M. Brune et al., Phys. Rev. Lett. 77, 4887 (1996). S. Deléglise et al., Nature 455, 510 (2008), arXiv:0809.1064.
- K. Hornberger et al., Phys. Rev. Lett. 90, 160401 (2003), arXiv:quant-ph/0303093. L. Hackermüller et al., Nature 427, 711 (2004), arXiv:quant-ph/0402146. Y. Y. Fein et al., Nature Physics 15, 1242 (2019). S. Pedalino et al., Nature 649, 866 (2026), arXiv:2507.21211.
- K. W. Murch et al., Nature 502, 211 (2013). Z. K. Minev et al., Nature 570, 200 (2019), arXiv:1803.00545.
- M. P. Bland et al., "Millisecond lifetimes and coherence times in 2D transmon qubits", Nature 647, 343 (2025), arXiv:2503.14798. M. Tuokkola et al., "Methods to achieve near-millisecond energy relaxation and dephasing times for a superconducting transmon qubit", Nature Communications 16 (2025), arXiv:2407.18778. P. Wang et al., "Single ion qubit with estimated coherence time exceeding one hour", Nature Communications 12, 233 (2021), arXiv:2008.00251. M. H. Abobeih et al., Nature Communications 9, 2552 (2018), arXiv:1801.01196.
- K. R. Brownstein and C. E. Tarr, "Importance of classical diffusion in NMR studies of water in biological cells", Phys. Rev. A 19, 2446 (1979). R. L. Kleinberg, W. E. Kenyon and P. P. Mitra, "Mechanism of NMR relaxation of fluids in rock", J. Magn. Reson. A 108, 206 (1994).
