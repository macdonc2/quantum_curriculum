# Module 17: Quantum metrology and sensing

## Overview

Every geophysical instrument turns a field quantity into a phase, a frequency or a displacement, and then estimates that number from noisy data. This module asks how well any instrument allowed by quantum mechanics can do that, and then goes through the instruments that operate at or near the answer: atom-interferometer gravimeters and gradiometers, SQUIDs, optically pumped and nitrogen-vacancy magnetometers, optical clocks used as height meters, and laser interferometers whose mirrors are limited by the quantum noise of light. Gravimetry and magnetometry are the reader's own field, so those sections are quantitative, in microGal, Eötvös and picotesla, with the classical instruments beside the quantum ones.

The theory has three layers. The first is estimation theory: the Fisher information and the Cramér–Rao bound, which a geophysicist already uses under the name of the a posteriori covariance of a linearised inverse problem, and its quantum extension, in which one also optimises over all possible measurements. The second is the pair of scaling laws that follow. With $N$ independent atoms or photons the phase uncertainty is $1/\sqrt N$, the *standard quantum limit* (SQL); with entangled ones it can reach $1/N$, the *Heisenberg limit*. The third layer is noise. Section 3 shows by explicit calculation that with dephasing or loss at any fixed rate, entanglement buys a constant factor and the $1/\sqrt N$ scaling returns. That result explains the shape of the field: squeezing is used where it pays (the Laser Interferometer Gravitational-Wave Observatory, LIGO; some clocks), while field gravimeters and magnetometers are built with uncorrelated atoms and limited by vibration, systematics and deployment, not by quantum projection noise.

SI units throughout. Hats on operators are dropped. Qubit states are $\lvert 0\rangle$ and $\lvert 1\rangle$ with $Z\lvert 0\rangle=+\lvert 0\rangle$. One departure from the [notation page](../notation.md): the collective spin operators $J_x,J_y,J_z$ of Section 2 are dimensionless (angular momentum divided by $\hbar$), so that $[J_x,J_y]=iJ_z$. Noise spectral densities are one-sided (defined for positive frequency only, so that the variance is $\int_0^\infty S(f)\,df$) unless stated. Gravity is quoted in $\mu\text{Gal}$ ($1\ \mu\text{Gal}=10^{-8}\ \text{m s}^{-2}\approx10^{-9}g$) and gravity gradients in Eötvös ($1\ \text{E}=10^{-9}\ \text{s}^{-2}$).

**Prerequisites.** [Module 08](../08-time-dependent-dynamics/README.md) (Rabi and Ramsey, Section 5), [Module 13](../13-density-matrices-entanglement/README.md) (density operators, GHZ states) and [Module 14](../14-open-systems-decoherence/README.md) (dephasing, POVMs, noise spectra and filter functions). [Module 04](../04-harmonic-oscillator/README.md), Section 6 (squeezed states), [Module 05](../05-angular-momentum-and-spin/README.md), Section 5 (magnetic resonance) and [Module 12](../12-path-integrals/README.md), Sections 3 and 4.3 and Example 1 (phases from the action, flux quantisation, the gravimeter phase) are used and cited where needed.

**Learning objectives.** After this module you will be able to

- compute the classical and quantum Fisher information of an interferometric measurement and state the Cramér–Rao bound it implies;
- describe Ramsey spectroscopy, the Mach–Zehnder interferometer and the light-pulse atom interferometer as the same rotation of a collective spin, and derive the standard quantum limit and the Heisenberg limit for it;
- show quantitatively why dephasing and loss restore $1/\sqrt N$ scaling, and say in which regimes entanglement still helps;
- define spin squeezing and optical squeezing, derive one-axis-twisting squeezing, and explain how frequency-dependent squeezing lets LIGO beat the standard quantum limit for a free mass;
- derive the gravimeter phase $k_{\rm eff}gT^2$, the sensitivity function for vibration, and the projection-noise-limited sensitivity in $\mu\text{Gal}/\sqrt{\text{Hz}}$, and list the leading systematic effects with their sizes;
- compare spring, superconducting, falling-corner-cube and atom gravimeters on noise, drift and accuracy, and judge which is suited to a given survey;
- explain the operating principle and the noise floor of SQUID, proton, Overhauser, optically pumped and NV-centre magnetometers;
- compute an Allan deviation, the projection-noise-limited stability of a clock, and the height resolution of a clock comparison;
- state the standard quantum limit of a displacement measurement and say when it matters.

## Bridge from wave physics

Most of this module is signal estimation, and a geophysicist has more of the background than the vocabulary suggests.

| Quantum metrology | What you already know | Where the map fails |
|---|---|---|
| Fisher information $F$; Cramér–Rao bound $1/F$ | For data $\mathbf d=\mathbf G\mathbf m+\mathbf n$ with Gaussian noise of covariance $\mathbf C_d$, the Fisher matrix is $\mathbf G^{T}\mathbf C_d^{-1}\mathbf G$ and the bound is the covariance of the least-squares estimate. The Cramér–Rao bound on a travel-time pick, $\sigma_t\ge1/(\beta\cdot\text{SNR})$ with $\beta$ the rms bandwidth, is the same theorem | None for the classical part. The noise in the quantum case is not added by a sensor: it is the randomness of the measurement outcomes themselves, and it remains at zero temperature |
| Quantum Fisher information $F_Q$ | Experimental design: choosing the data kernel $\mathbf G$ that minimises the posterior variance | The optimisation is over every measurement quantum mechanics allows, and the answer depends only on the state |
| Standard quantum limit $1/\sqrt N$ | Stacking $N$ records with independent noise | Exact as statistics. The noise being stacked is projection noise or photon shot noise |
| Heisenberg limit $1/N$ | Nothing. A stack of $N$ records does not improve as $N$ | Requires entanglement between the particles; the $N$ "records" are not separate systems |
| Ramsey, Mach–Zehnder and atom interferometers | Two-path interferometry; the phase difference between two wave paths | The "wave" is a probability amplitude for one atom; each atom gives one bit |
| Atom gravimeter: phase $k_{\rm eff}gT^2$ | A falling-corner-cube gravimeter tracks a dropped mirror with an optical ruler. The atom gravimeter samples the same quadratic fringe phase $k_{\rm eff}\cdot\tfrac12gt^2$ at three instants and forms its second difference | The test mass is an atom, with no wear, no manufacturing tolerances and identical from one instrument to the next |
| Sensitivity function $w(t)$ and transfer function $H(\omega)$ of an interferometer | Instrument response of a seismometer; aliasing in a sampled system. A pulsed gravimeter with dead time aliases vibration at multiples of its cycle rate | None |
| Allan deviation | The variogram (structure function) of a time series averaged over windows of length $\tau$; used for superconducting-gravimeter drift and GNSS time series | None |
| Squeezed light, spin squeezing | A phase-sensitive (parametric) amplifier deamplifies one quadrature of any input, noise included | The classical device squeezes technical or thermal noise. Here the noise is the vacuum's, and the product of the two quadrature variances cannot go below the uncertainty bound |
| Measurement back-action; SQL of a free mass | Nothing | A classical wave can be measured without disturbing the source. Light bouncing off a mirror kicks it by an amount that is random at the shot-noise level |
| Chronometric levelling | Spirit levelling and the geoid: a clock comparison measures a geopotential difference $\Delta W$ directly, point to point | The clock does not integrate along a path, so it has no accumulated levelling error. It needs a frequency link instead |
| dc SQUID | Two-slit interference of the Cooper-pair condensate ([Module 12](../12-path-integrals/README.md), Section 4.3) | The interfering wave is a macroscopic quantum state |

Two points deserve emphasis before the theory. First, the Cramér–Rao bound of Section 1 is the statement you know from inverse theory that the model covariance cannot be smaller than $(\mathbf G^T\mathbf C_d^{-1}\mathbf G)^{-1}$ without prior information. The quantum addition is that the data covariance $\mathbf C_d$ is no longer a property of the instrument's electronics but follows from the quantum state, and that entanglement lets one design states whose data covariance is smaller in the direction that matters. Second, an atom gravimeter is closer to an instrument you know than its description suggests. It measures the position of a freely falling body at three times against a laser wavelength and forms $z(0)-2z(T)+z(2T)=-gT^2$. The quantum mechanics is in how the position is read: by letting each atom follow two paths at once and recording where on the optical ruler they recombine.

## 1. Parameter estimation

### 1.1 Fisher information and the Cramér–Rao bound

An experiment returns an outcome $x$ with probability $p(x\vert\theta)$ that depends on the parameter $\theta$ to be estimated: a phase, a frequency, a value of $g$. The **Fisher information** is

$$
F(\theta)=\sum_x p(x\vert\theta)\left[\frac{\partial\ln p(x\vert\theta)}{\partial\theta}\right]^2=\sum_x\frac{1}{p(x\vert\theta)}\left[\frac{\partial p(x\vert\theta)}{\partial\theta}\right]^2 .
\tag{1.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\theta$ | parameter to be estimated | units of the parameter, written $[\theta]$ |
| $x$ | measurement outcome (a sum over discrete outcomes; an integral for continuous ones) | — |
| $p(x\vert\theta)$ | probability of outcome $x$ given $\theta$ | dimensionless |
| $F(\theta)$ | Fisher information about $\theta$ in one repetition | $[\theta]^{-2}$ |

It measures how sharply the outcome distribution changes with $\theta$. An *estimator* $\hat\theta(x)$ is any rule turning data into a value; it is unbiased if $\sum_xp(x\vert\theta)\,\hat\theta(x)=\theta$. Differentiating this identity with respect to $\theta$ and using $\sum_x\partial_\theta p=0$,

$$
\sum_x p\,\frac{\partial\ln p}{\partial\theta}\,(\hat\theta-\theta)=1 .
$$

(no new symbols.) The Cauchy–Schwarz inequality applied to the two factors $\sqrt p\,\partial_\theta\ln p$ and $\sqrt p\,(\hat\theta-\theta)$ gives $1\le F(\theta)\operatorname{Var}(\hat\theta)$. For independent repetitions $p$ factorises, $\ln p$ adds, and the cross terms vanish, so Fisher information is additive. Hence the **Cramér–Rao bound**

$$
\operatorname{Var}(\hat\theta)\ \ge\ \frac{1}{\nu\,F(\theta)} .
\tag{1.2}
$$

**Symbols**

- $\hat\theta$: an unbiased estimator of $\theta$ (units of $\theta$); $\operatorname{Var}$ is its variance over repetitions of the whole experiment.
- $\nu$: number of independent repetitions (dimensionless).

The maximum-likelihood estimator attains (1.2) as $\nu\to\infty$. For data with Gaussian noise, $\mathbf d=\mathbf g(\theta)+\mathbf n$ with covariance $\mathbf C_d$, equation (1.1) gives $F=(\partial_\theta\mathbf g)^T\mathbf C_d^{-1}(\partial_\theta\mathbf g)$; for several parameters it becomes the matrix $\mathbf G^T\mathbf C_d^{-1}\mathbf G$ and (1.2) the familiar covariance of linear inverse theory.

Two limits of validity matter in practice. The bound is local: it says how well $\theta$ can be refined near its true value, not how to find the right fringe. An atom gravimeter has a phase of $10^{5}$ to $10^{6}$ rad (Section 5), and the fringe ambiguity is resolved separately, by changing $T$. And the bound applies to unbiased estimators; a biased one (any regularised inversion) can have smaller variance.

**The Ramsey fringe.** The basic example for this module: $N$ independent atoms, each found in state $\lvert 1\rangle$ with probability $p_1=\tfrac12(1+V\cos\phi)$. Each atom is one binary trial, so from (1.1) with the two outcomes $p_1$ and $1-p_1$,

$$
F(\phi)=N\,\frac{(\partial_\phi p_1)^2}{p_1(1-p_1)}=\frac{N\,V^2\sin^2\phi}{1-V^2\cos^2\phi} .
\tag{1.3}
$$

**Symbols**

- $\phi$: interferometer phase (rad); $N$: number of atoms detected per repetition (dimensionless).
- $V$: fringe visibility or contrast, $0\le V\le1$ (dimensionless). Section 5 writes $C$ for the same quantity, following the atom-interferometry literature.
- $p_1$: probability that one atom is detected in $\lvert 1\rangle$ (dimensionless).

For perfect visibility $F=N$ at every phase, and $\delta\phi\ge1/\sqrt{\nu N}$. For $V<1$ the information is $NV^2$ at mid-fringe ($\phi=\pi/2$) and falls to zero at the top and bottom of the fringe, where the slope vanishes but the binomial noise does not. This is why interferometers are operated at mid-fringe. Script 01 verifies (1.3) and shows a maximum-likelihood estimate reaching (1.2).

### 1.2 The quantum Fisher information

In quantum mechanics the probabilities are $p(x\vert\theta)=\operatorname{Tr}(\rho_\theta\Pi_x)$, where $\rho_\theta$ is the state carrying the parameter and $\{\Pi_x\}$ is the measurement, a POVM in the sense of [Module 14](../14-open-systems-decoherence/README.md), Section 5.1. The Fisher information (1.1) depends on both. Maximising over the measurement gives a quantity that depends on the state alone. Define the **symmetric logarithmic derivative** $L_\theta$ implicitly, and from it the **quantum Fisher information**:

$$
\frac{\partial\rho_\theta}{\partial\theta}=\tfrac12\left(L_\theta\rho_\theta+\rho_\theta L_\theta\right),
\qquad
F_Q(\theta)=\operatorname{Tr}\left(\rho_\theta L_\theta^2\right).
\tag{1.4}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\rho_\theta$ | density operator of the probe after the parameter has been imprinted | dimensionless |
| $\Pi_x$ | POVM element for outcome $x$: $\Pi_x\ge0$, $\sum_x\Pi_x=\mathbb 1$ | dimensionless |
| $L_\theta$ | symmetric logarithmic derivative, a Hermitian operator | $[\theta]^{-1}$ |
| $F_Q(\theta)$ | quantum Fisher information | $[\theta]^{-2}$ |

*Claim:* $F\le F_Q$ for every measurement (Braunstein and Caves 1994). *Proof.* Using (1.4) and the cyclic property of the trace, $\partial_\theta p(x)=\operatorname{Tr}(\Pi_x\partial_\theta\rho)=\operatorname{Re}\operatorname{Tr}(\rho\,\Pi_xL)$. Write $\operatorname{Tr}(\rho\,\Pi_xL)=\operatorname{Tr}(A^\dagger B)$ with $A=\Pi_x^{1/2}\rho^{1/2}$ and $B=\Pi_x^{1/2}L\rho^{1/2}$. The Cauchy–Schwarz inequality for the trace inner product gives

$$
\left[\partial_\theta p(x)\right]^2\le\left\lvert\operatorname{Tr}(\rho\,\Pi_xL)\right\rvert^2\le\operatorname{Tr}(\rho\,\Pi_x)\,\operatorname{Tr}(\Pi_xL\rho L)=p(x)\,\operatorname{Tr}(\Pi_xL\rho L) .
$$

(no new symbols.) Dividing by $p(x)$ and summing over $x$ with $\sum_x\Pi_x=\mathbb 1$ gives $F\le\operatorname{Tr}(L\rho L)=F_Q$. Equality holds for a projective measurement in the eigenbasis of $L$. Combined with (1.2), this is the quantum Cramér–Rao bound $\operatorname{Var}(\hat\theta)\ge1/(\nu F)\ge1/(\nu F_Q)$.

**Unitary encoding.** In every sensor of this module the parameter enters through a unitary, $\rho_\theta=e^{-i\theta G}\rho\,e^{i\theta G}$, with a Hermitian *generator* $G$: the phase of an interferometer is generated by the population difference, a frequency by $G=HT/\hbar$ acting for a time $T$. For a pure state $\rho=\lvert\psi\rangle\langle\psi\rvert$ one has $\rho^2=\rho$, so $\partial\rho=\partial\rho\,\rho+\rho\,\partial\rho$ and $L=2\,\partial_\theta\rho=-2i[G,\rho]$ solves (1.4). Then $F_Q=\operatorname{Tr}(\rho L^2)=4\langle\psi\vert G(\mathbb 1-\rho)G\vert\psi\rangle$, that is,

$$
F_Q=4\left(\langle G^2\rangle-\langle G\rangle^2\right)\equiv4\,(\Delta G)^2
\qquad\text{(pure state, unitary encoding)} .
\tag{1.5}
$$

**Symbols**

- $G$: generator of the parameter shift (units $[\theta]^{-1}$; dimensionless for a phase).
- $\Delta G$: standard deviation of $G$ in the probe state.

The best probe is the one in which the generator fluctuates most. The bound $\delta\theta\ge1/(2\sqrt\nu\,\Delta G)$ is an uncertainty relation between a parameter and its generator. For a Hamiltonian $H=\hbar\omega A$ acting for a time $T$ the generator of shifts in $\omega$ is $G=TA$, and the bound reads $\delta\omega\ge1/(2\sqrt\nu\,T\,\Delta A)$: a precise form of the time–energy uncertainty relation, in which $T$ is a duration chosen by the experimenter and not an operator.

For a mixed state with spectral decomposition $\rho=\sum_ip_i\lvert i\rangle\langle i\rvert$, taking matrix elements of (1.4) gives $L_{ij}=2(\partial_\theta\rho)_{ij}/(p_i+p_j)$, and

$$
F_Q=2\sum_{i,j:\ p_i+p_j>0}\frac{\left\lvert\langle i\vert\partial_\theta\rho\vert j\rangle\right\rvert^2}{p_i+p_j}
  =2\sum_{i,j}\frac{(p_i-p_j)^2}{p_i+p_j}\left\lvert\langle i\vert G\vert j\rangle\right\rvert^2 ,
\tag{1.6}
$$

**Symbols**

- $p_i$, $\lvert i\rangle$: eigenvalues and eigenvectors of $\rho$ (dimensionless).

the second form holding for unitary encoding. Two properties follow from (1.4)–(1.6) and are used below. $F_Q$ is *additive* for product states with a generator that is a sum over the parts. And it is *convex*: mixing states cannot increase it, $F_Q(\sum_kq_k\rho_k)\le\sum_kq_kF_Q(\rho_k)$, because a mixture can be simulated by preparing one of the $\rho_k$ at random and then forgetting which. For mixed states $F_Q\le4(\Delta G)^2$, with equality for pure states and otherwise only in special cases (for example a mixture of states that $G$ does not connect and that have the same $\langle G\rangle$): variance from classical ignorance does not help.

## 2. Interferometers, the standard quantum limit and the Heisenberg limit

### 2.1 Ramsey and Mach–Zehnder in a common language

Take $N$ two-level atoms. Define the dimensionless collective spin

$$
J_\alpha=\frac12\sum_{i=1}^{N}\sigma_\alpha^{(i)},\qquad \alpha=x,y,z,\qquad [J_x,J_y]=iJ_z\ \text{(and cyclic)} .
\tag{2.1}
$$

**Symbols**

- $\sigma_\alpha^{(i)}$: Pauli matrix $\alpha$ acting on atom $i$ (dimensionless).
- $J_\alpha$: collective spin component (dimensionless; $\hbar J_\alpha$ is an angular momentum). $J_z=\tfrac12(N_0-N_1)$ is half the population difference, with $N_0,N_1$ the numbers of atoms in $\lvert0\rangle,\lvert1\rangle$.

States symmetric under exchange of atoms live in the spin-$N/2$ multiplet of [Module 05](../05-angular-momentum-and-spin/README.md), of dimension $N+1$. A Ramsey sequence ([Module 08](../08-time-dependent-dynamics/README.md), Section 5.3) is three rotations of this spin. With all atoms initially in $\lvert0\rangle$ (spin along $+z$): a $\pi/2$ pulse about $y$ turns the spin to $+x$; free evolution for a time $T$ with the oscillator detuned by $\delta$ from the atoms rotates it about $z$ by $\phi=\delta T$, that is $U_\phi=e^{-i\phi J_z}$; a second $\pi/2$ pulse, about $x$, turns $J_y$ into $J_z$, which is measured by counting atoms in each state.

A Mach–Zehnder interferometer for light is the same thing. Let $a$ and $b$ annihilate photons in the two arms ([Module 04](../04-harmonic-oscillator/README.md), [Module 11](../11-identical-particles/README.md)). The Schwinger representation

$$
J_x=\tfrac12\left(a^\dagger b+b^\dagger a\right),\qquad
J_y=\tfrac{1}{2i}\left(a^\dagger b-b^\dagger a\right),\qquad
J_z=\tfrac12\left(a^\dagger a-b^\dagger b\right)
\tag{2.2}
$$

**Symbols**

- $a,b$: annihilation operators of the two interferometer modes (dimensionless), $[a,a^\dagger]=[b,b^\dagger]=1$.

obeys (2.1) and has $J^2=\tfrac N2(\tfrac N2+1)$ with $N=a^\dagger a+b^\dagger b$ the total photon number. A 50:50 beam splitter is $e^{-i(\pi/2)J_x}$, a $\pi/2$ pulse; a phase difference $\phi$ between the arms is $e^{-i\phi J_z}$; the detectors at the outputs measure $J_z$. The dictionary is then:

| | Ramsey / atomic clock | Optical Mach–Zehnder | Light-pulse atom interferometer (Section 5) |
|---|---|---|---|
| Two modes | internal states $\lvert0\rangle,\lvert1\rangle$ | two arms | two momentum states $\lvert\mathbf p\rangle,\lvert\mathbf p+\hbar\mathbf k_{\rm eff}\rangle$ |
| Beam splitter | $\pi/2$ pulse | half-silvered mirror | $\pi/2$ Raman pulse |
| Phase $\phi$ | $\delta\,T$ | $k\,\Delta\ell$ (path difference) | $k_{\rm eff}gT^2$ |
| Readout $J_z$ | state-selective fluorescence | photon-number difference | fluorescence of the two output ports |

Everything in Sections 2–4 applies to all three columns.

### 2.2 Projection noise: the standard quantum limit

The state with every atom in $(\lvert0\rangle+\lvert1\rangle)/\sqrt2$ is the **coherent spin state** (CSS) along $x$. It has $\langle J_x\rangle=N/2$ and, since the atoms are independent and each has $\operatorname{Var}(\sigma_y/2)=\tfrac14$, $(\Delta J_y)^2=(\Delta J_z)^2=N/4$. After the rotation by $\phi$ the readout gives $\langle J_y\rangle=\tfrac N2\sin\phi$. Near $\phi=0$ the phase is estimated as $\hat\phi=J_y/\langle J_x\rangle$, so by error propagation

$$
\delta\phi=\frac{\Delta J_y}{\lvert\partial\langle J_y\rangle/\partial\phi\rvert}=\frac{\sqrt N/2}{N/2}=\frac{1}{\sqrt N} .
\tag{2.3}
$$

**Symbols**

- $\delta\phi$: standard deviation of the phase estimate from one repetition (rad).
- $\Delta J_y$: standard deviation of $J_y$ in the probe state (dimensionless).

This is the **standard quantum limit**. The noise $\Delta J_y=\sqrt N/2$ is *quantum projection noise*: each atom is in a superposition and the measurement projects it at random (Itano et al. 1993). It is the binomial noise of (1.3), and indeed (1.5) gives $F_Q=4(\Delta J_z)^2=N$ for the CSS, so counting atoms is an optimal measurement. For photons in a coherent state the same result, $\delta\phi=1/\sqrt{\bar n}$ with $\bar n$ the mean photon number, is called shot noise.

If the phase is $\phi=\omega T$ and the sequence is repeated $\nu=\tau/T_c$ times,

$$
\delta\omega=\frac{1}{T\sqrt{N\nu}}=\frac{1}{T}\sqrt{\frac{T_c}{N\tau}} .
\tag{2.4}
$$

**Symbols**

- $\omega$: the frequency being estimated (rad/s); $T$: interrogation time of one sequence (s).
- $T_c\ge T$: cycle time, including preparation and detection (s); $\tau$: total measurement time (s).

The lever arms are visible: precision improves linearly with interrogation time, as the square root of atom number and of total time. Every sensitivity formula in Sections 5, 7 and 8 is (2.4) with a scale factor in front.

### 2.3 Entanglement and the Heisenberg limit

*Separable states cannot beat (2.3).* For a product state $\rho_1\otimes\cdots\otimes\rho_N$ and the generator $J_z=\sum_i\sigma_z^{(i)}/2$, additivity gives $F_Q=\sum_iF_Q(\rho_i)\le\sum_i4\operatorname{Var}(\sigma_z^{(i)}/2)\le N$, because a spin-½ component has variance at most $\tfrac14$. A separable state is a mixture of product states, and $F_Q$ is convex, so

$$
F_Q\le N\qquad\text{for every separable state of }N\text{ two-level atoms.}
\tag{2.5}
$$

(no new symbols.) A measured $F_Q>N$ therefore certifies entanglement, and entanglement is necessary for sub-SQL sensitivity. It is not sufficient: most entangled states are useless for metrology.

*The upper limit.* For any state $(\Delta J_z)^2\le(\lambda_{\max}-\lambda_{\min})^2/4=N^2/4$, where $\lambda_{\max,\min}=\pm N/2$ are the extreme eigenvalues of $J_z$. The maximum is reached by an equal superposition of the two extreme eigenstates, the GHZ state of [Module 13](../13-density-matrices-entanglement/README.md):

$$
\lvert\mathrm{GHZ}\rangle=\frac{\lvert00\cdots0\rangle+\lvert11\cdots1\rangle}{\sqrt2},\qquad
F_Q=N^2,\qquad \delta\phi\ge\frac{1}{N} .
\tag{2.6}
$$

(no new symbols.) This is the **Heisenberg limit**. The mechanism is transparent: under $e^{-i\phi J_z}$ the two components acquire a relative phase $N\phi$, so the fringe $\langle\Pi\rangle=\cos N\phi$ of the parity $\Pi=\prod_i\sigma_x^{(i)}$ is $N$ times finer than a single-atom fringe, while the measurement still yields only one bit per shot. The optical analogue is the NOON state $(\lvert N,0\rangle+\lvert0,N\rangle)/\sqrt2$. GHZ states of a few to a few tens of trapped ions and neutral atoms have been prepared, and small ones have been used for Ramsey spectroscopy in this way (Leibfried et al. 2004); Section 3 shows what limits them.

Resource counting needs care. "Heisenberg scaling" refers to scaling with $N$ at fixed $T$ and fixed number of repetitions. Claims of better than $1/N$ always involve counting resources differently (nonlinear generators, multiple passes).

### 2.4 The practical route: squeezed input

Caves (1981) noticed that in an optical interferometer driven by a laser through one input port, the shot noise at the output is caused by vacuum fluctuations entering the *other*, unused port. Replacing that vacuum by a squeezed vacuum ([Module 04](../04-harmonic-oscillator/README.md), equation 6.3) with squeeze parameter $r$ in the appropriate quadrature gives

$$
\delta\phi=\frac{e^{-r}}{\sqrt{\bar n}}\qquad(\bar n\gg\sinh^2r) .
\tag{2.7}
$$

**Symbols**

- $\bar n$: mean number of photons from the laser in one measurement (dimensionless).
- $r$: squeeze parameter of the vacuum injected into the dark port (dimensionless); the variance of the squeezed quadrature is $e^{-2r}$ times that of vacuum, quoted as $8.69\,r$ dB.

The atomic counterpart is a spin-squeezed state (Section 4.1), with $\Delta J_y$ reduced below $\sqrt N/2$. In the regime of (2.7), where the squeezed vacuum carries a small fraction of the photons, squeezing improves the prefactor of $1/\sqrt{\bar n}$ and leaves the scaling alone; the same is true of the spin squeezing reached so far. (In principle the scaling can approach $1/\bar n$ when the squeezed vacuum carries about half of the photons and the data are analysed beyond the mean signal, Pezzé and Smerzi 2008, and two-axis twisting of spins approaches $1/N$; neither is a practical regime, as of 2025.) Squeezed states tolerate loss far better than GHZ or NOON states, and they are the only entangled probes in routine use in operating instruments.

## 3. Noise: why the Heisenberg limit is usually out of reach

### 3.1 Ramsey spectroscopy with dephasing

Let each atom's coherence decay independently at rate $\gamma=1/T_2$ (pure dephasing, [Module 14](../14-open-systems-decoherence/README.md), Section 3.4): the off-diagonal element of each single-atom density matrix is multiplied by $e^{-\gamma T}$ during the interrogation. The single-atom fringe becomes

$$
p_1=\tfrac12\left[1+e^{-\gamma T}\cos(\omega T)\right] .
\tag{3.1}
$$

**Symbols**

- $\gamma$: single-atom dephasing rate, $1/T_2$ ($\text{s}^{-1}$).
- $\omega$: detuning to be estimated (rad/s); $T$: Ramsey time (s).

*Product state.* By (1.3) with $V=e^{-\gamma T}$ at mid-fringe, or directly from (1.6), $F_Q(\phi)=Ne^{-2\gamma T}$. The total time $\tau$ allows $\nu=\tau/T$ repetitions (take $T_c=T$), and $F_Q(\omega)=T^2F_Q(\phi)$, so

$$
(\delta\omega)^2=\frac{1}{\nu\,T^2F_Q(\phi)}=\frac{e^{2\gamma T}}{N\,T\,\tau}
\ \ \xrightarrow{\ T=1/2\gamma\ }\ \ \frac{2e\,\gamma}{N\tau} .
\tag{3.2}
$$

(no new symbols.) Longer interrogation helps until the fringe has faded; the optimum is $T=T_2/2$.

*GHZ state.* The state remains in the span of $\lvert0\cdots0\rangle$ and $\lvert1\cdots1\rangle$, but its single off-diagonal element differs in all $N$ atoms and decays as $e^{-N\gamma T}$. The fringe is $\langle\Pi\rangle=e^{-N\gamma T}\cos(N\omega T)$: $N$ times finer, and $N$ times more fragile. Then

$$
F_Q(\phi)=N^2e^{-2N\gamma T},\qquad
(\delta\omega)^2=\frac{e^{2N\gamma T}}{N^2\,T\,\tau}
\ \ \xrightarrow{\ T=1/2N\gamma\ }\ \ \frac{2e\,\gamma}{N\tau} .
\tag{3.3}
$$

(no new symbols.) The optimal GHZ measurement uses a Ramsey time $N$ times shorter and ends with *exactly the same* precision as uncorrelated atoms. This is the result of Huelga et al. (1997). The entangled state gains a factor $N$ in Fisher information per shot and loses it again because it decoheres $N$ times faster. (When the noise is common to all atoms instead of independent, the GHZ coherence decays at $N^2$ times the single-atom rate, which Monz et al. (2011) observed with up to 14 trapped ions.)

*Squeezed states.* Take a state polarised along $x$ with $\langle J_x\rangle\approx N/2$ and a reduced variance $(\Delta J_y)^2=\xi^2N/4$; $\xi^2<1$ is the squeezing parameter defined in (4.1). Independent dephasing multiplies $\langle\sigma_y^{(i)}\rangle$ by $e^{-\gamma T}$ and the correlators $\langle\sigma_y^{(i)}\sigma_y^{(j)}\rangle$, $i\ne j$, by $e^{-2\gamma T}$, while $(\sigma_y^{(i)})^2=\mathbb 1$ is untouched. Since $J_y^2=\tfrac N4+\tfrac14\sum_{i\ne j}\sigma_y^{(i)}\sigma_y^{(j)}$, the variance becomes $e^{-2\gamma T}(\Delta J_y)^2+\tfrac N4(1-e^{-2\gamma T})$, and $\langle J_x\rangle\to e^{-\gamma T}\langle J_x\rangle$. Error propagation as in (2.3) then gives

$$
(\delta\phi)^2=\frac{\xi^2+e^{2\gamma T}-1}{N},\qquad
(\delta\omega)^2=\frac{\xi^2+e^{2\gamma T}-1}{N\,T\,\tau} .
\tag{3.4}
$$

**Symbols**

- $\xi^2$: spin-squeezing parameter of the input state (dimensionless), equation (4.1); $\xi^2=1$ for a coherent spin state.

The squeezed noise $\xi^2$ is in competition with noise $e^{2\gamma T}-1\approx2\gamma T$ that dephasing *adds back*, at the level of uncorrelated atoms. Even for perfect squeezing, $\xi^2\to0$, minimising over $T$ gives $(\delta\omega)^2\to2\gamma/(N\tau)$ as $T\to0$. So the best possible gain over (3.2) is a factor $e$ in variance, $\sqrt e=1.65$ in standard deviation, however many atoms are entangled (Ulam-Orgikh and Kitagawa 2001). Script 01 evaluates (3.4): 10 dB of squeezing gains a factor 1.84 in variance, 20 dB a factor 2.38.

*The general bound.* The same limit holds for every state and every measurement. For $N$ probes each passing through a dephasing channel that multiplies its coherence by $V$, the quantum Fisher information of the output obeys

$$
F_Q(\phi)\le\frac{N\,V^2}{1-V^2},\qquad\text{hence}\qquad(\delta\omega)^2\ge\frac{e^{2\gamma T}-1}{N\,T\,\tau}\ \ge\ \frac{2\gamma}{N\tau} .
\tag{3.5}
$$

(no new symbols; $V=e^{-\gamma T}$.) This is proved by Escher, de Matos Filho and Davidovich (2011) and Demkowicz-Dobrzański, Kołodyński and Guţă (2012), using the freedom in the Kraus representation of the channel ([Module 14](../14-open-systems-decoherence/README.md), Section 1.2); the proof is beyond this module, and equation (3.4) shows where the result comes from. Script 01 checks numerically that product, GHZ and optimised squeezed states of up to eight atoms all satisfy it. **With independent dephasing at a fixed rate, the scaling is $1/\sqrt N$ for any state; entanglement changes the prefactor by at most $\sqrt e$.**

### 3.2 Photon loss

For light the dominant imperfection is loss. A loss $1-\eta$ acts as a beam splitter that transmits a fraction $\eta$ of the light and mixes in a fraction $1-\eta$ of vacuum. A quadrature variance $V_{\rm in}$ (in units of the vacuum variance) becomes

$$
V_{\rm out}=\eta\,V_{\rm in}+(1-\eta) .
\tag{3.6}
$$

**Symbols**

- $\eta$: power transmission, or detection efficiency, $0\le\eta\le1$ (dimensionless).
- $V_{\rm in},V_{\rm out}$: variance of a field quadrature before and after the loss, in units of the vacuum variance (dimensionless).

Apply this to the squeezed-light interferometer (2.7): the detected photon number is $\eta\bar n$ and the squeezed variance $e^{-2r}$ becomes $\eta e^{-2r}+1-\eta$, so

$$
(\delta\phi)^2=\frac{\eta\,e^{-2r}+1-\eta}{\eta\,\bar n}\ \ \xrightarrow{\ r\to\infty\ }\ \ \frac{1-\eta}{\eta\,\bar n} .
\tag{3.7}
$$

(no new symbols.) Infinite squeezing yields a finite gain, $\sqrt{1-\eta}$ in amplitude: 10% loss caps the benefit at 10 dB, 25% loss at 6 dB. The right-hand side of (3.7) coincides with the bound derived in the papers just cited for any state of $\bar n$ photons sent through an interferometer with transmission $\eta$ in both arms, so squeezed light is essentially optimal and the scaling with photon number is $1/\sqrt{\bar n}$. A NOON state does far worse: losing one photon of $N$ destroys the superposition, so its fringe visibility falls as $\eta^N$.

### 3.3 When entanglement does help

The no-go results assume noise that is independent between probes, Markovian, and commuting with the signal. Entanglement gives a real advantage when:

- **The interrogation time is limited by something other than atomic decoherence.** An optical clock's Ramsey time is set by the laser's coherence, a gravimeter's by the height of the vacuum chamber, a gravitational-wave detector's bandwidth by astrophysics. At fixed $T\ll T_2$, (3.4) gives the full gain $\xi^2$. This is the regime of squeezed clocks and of LIGO.
- **The noise is correlated in time.** For non-Markovian dephasing the coherence initially decays as $e^{-(T/T_2^*)^2}$ ([Module 14](../14-open-systems-decoherence/README.md), Section 7.4), and repeating the argument of (3.3) gives a precision scaling as $N^{-3/4}$ (Matsuzaki, Benjamin and Fitzsimons 2011; Chin, Huelga and Plenio 2012).
- **The noise is spatially correlated or differs in direction from the signal**, so that it can be cancelled by a decoherence-free subspace or by quantum error correction.
- **Resources are limited by back-action or damage**, not by technology: mirror mass in LIGO, photon dose on a biological sample.

For a field gravimeter or magnetometer none of these applies strongly. Atom number is cheap, and the instruments are limited by vibration, by systematic errors and by cycle time; this is why Sections 5 and 7 contain almost no entanglement.

## 4. Squeezing

### 4.1 Spin squeezing

A coherent spin state has an isotropic noise disc of variance $N/4$ in the plane perpendicular to its mean spin. Only the component of that noise along the direction the signal moves the spin matters. Redistributing the noise, so that it is smaller in that direction and larger in the other, is *spin squeezing* (Kitagawa and Ueda 1993). The figure of merit for metrology is the parameter of Wineland et al. (1992, 1994),

$$
\xi^2=\frac{N\,(\Delta J_\perp)^2_{\min}}{\lvert\langle\mathbf J\rangle\rvert^2},
\qquad (\delta\phi)^2=\frac{\xi^2}{N} .
\tag{4.1}
$$

**Symbols**

- $\langle\mathbf J\rangle$: mean collective spin vector (dimensionless); its length is at most $N/2$.
- $(\Delta J_\perp)^2_{\min}$: smallest variance of a spin component perpendicular to $\langle\mathbf J\rangle$ (dimensionless).
- $\xi^2$: metrological squeezing parameter (dimensionless), often quoted as $-10\log_{10}\xi^2$ in dB.

The second expression is (2.3) with the actual noise and signal slope, so $\xi^2$ is by construction the variance relative to the SQL. A state with $\xi^2<1$ is entangled (Sørensen, Duan, Cirac and Zoller 2001), consistent with (2.5), and has $F_Q\ge N/\xi^2$.

**One-axis twisting.** The simplest Hamiltonian that squeezes is

$$
H=\hbar\chi J_z^2,\qquad \lvert\psi(t)\rangle=e^{-i\chi tJ_z^2}\,\lvert\mathrm{CSS}_x\rangle,\qquad \mu\equiv2\chi t .
\tag{4.2}
$$

**Symbols**

- $\chi$: twisting rate ($\text{rad s}^{-1}$); $\mu$: twist angle (rad).
- $\lvert\mathrm{CSS}_x\rangle$: coherent spin state along $+x$.

It arises whenever the energy depends on the square of the population difference: collisions in a two-component Bose–Einstein condensate, atoms in an optical cavity whose resonance they shift in proportion to $J_z$, Rydberg-dressed atoms. To see what it does, use the Heisenberg equation with (2.1): $\dot J_z=0$ and $\dot J_y=(i/\hbar)[H,J_y]=\chi(J_zJ_x+J_xJ_z)$. The spin precesses about $z$ at a rate $2\chi J_z$ proportional to its own $z$ component: parts of the noise disc with $J_z>0$ move one way, parts with $J_z<0$ the other. For short times replace $J_x$ by its mean $N/2$:

$$
J_y(t)\simeq J_y(0)+\kappa\,J_z(0),\qquad \kappa=N\chi t=\tfrac12N\mu .
$$

**Symbols**

- $\kappa$: shear parameter (dimensionless): the displacement in $J_y$ per unit of $J_z$.

The noise disc is sheared into an ellipse. The covariance matrix of $(J_y,J_z)$ is $\tfrac N4\begin{pmatrix}1+\kappa^2&\kappa\\\kappa&1\end{pmatrix}$, with determinant unchanged, and its smaller eigenvalue gives

$$
\xi^2\simeq1+\frac{\kappa^2}{2}-\kappa\sqrt{1+\frac{\kappa^2}{4}}\ \ \xrightarrow{\ \kappa\gg1\ }\ \ \frac{1}{\kappa^2}=\frac{1}{(N\chi t)^2} .
\tag{4.3}
$$

(no new symbols.) The linearisation fails when the ellipse is long enough to feel the curvature of the sphere. The exact result, obtained by Kitagawa and Ueda from the fact that $e^{-i\chi tJ_z^2}$ multiplies each $J_z$ eigenstate by a known phase, is

$$
\langle J_x\rangle=\frac N2\cos^{N-1}\frac\mu2,\qquad
V_\pm=\frac N4\left\{1+\frac{N-1}{4}\left[A\pm\sqrt{A^2+B^2}\right]\right\},
\tag{4.4}
$$

with $A=1-\cos^{N-2}\mu$ and $B=4\sin\tfrac\mu2\cos^{N-2}\tfrac\mu2$.

**Symbols**

- $V_-$, $V_+$: smallest and largest variance perpendicular to the mean spin (dimensionless); $\xi^2=NV_-/\langle J_x\rangle^2$.
- $A$, $B$: auxiliary functions of $N$ and $\mu$ (dimensionless).

Expanding (4.4) for large $N$ reproduces (4.3) and adds a term growing as $\mu^4N^2$ from the curvature. The minimum is

$$
\xi^2_{\min}\simeq\frac{3^{2/3}}{2}\,N^{-2/3}\quad\text{at}\quad\chi t\simeq3^{1/6}N^{-2/3},
$$

(no new symbols), between the SQL ($\xi^2=1$) and the Heisenberg limit ($\xi^2\sim1/N$). Script 03 verifies (4.3) and (4.4) against QuTiP and finds $\xi^2_{\min}N^{2/3}=1.36,\ 1.20,\ 1.06$ for $N=10^2,10^3,10^6$: the asymptote is approached slowly. Beyond the optimum the state wraps around the sphere and $\xi^2$ grows again, but the state keeps gaining metrological value in the sense of (1.5): $F_Q$ rises to a plateau of $N(N+1)/2$, and at $\chi t=\pi/2$ (even $N$) the state is a GHZ state with $F_Q=N^2$. Using that information requires measurements other than the mean spin.

**In the laboratory.** Collisional twisting in condensates gave up to about 8 dB (Gross et al. 2010; Riedel et al. 2010). The largest values come from a different route: a quantum non-demolition measurement of $J_z$ by light in a cavity, precise to better than $\sqrt N/2$, leaves the ensemble in a state of known, narrow $J_z$. Hosten et al. (2016) reached 20 dB with $5\times10^5$ rubidium atoms, and Cox et al. (2016) 17.7 dB. Squeezing has been transferred to the optical transition of an ytterbium clock (Pedrozo-Peñafiel et al. 2020, 4.4 dB), two squeezed strontium ensembles have been compared at the $10^{-17}$ level (Robinson et al. 2024), and a light-pulse atom interferometer has run 1.7 dB below its SQL (Greve et al. 2022). As far as the author is aware, as of 2025 these are demonstrations relative to each apparatus's own projection noise; the best clocks and gravimeters in absolute terms use unentangled atoms, for the reasons of Section 3.3.

### 4.2 Squeezed light

For a field mode with annihilation operator $a$, define quadratures normalised so that the vacuum has unit variance:

$$
X_1=a+a^\dagger,\qquad X_2=-i\,(a-a^\dagger),\qquad[X_1,X_2]=2i,\qquad \Delta X_1\,\Delta X_2\ge1 .
\tag{4.5}
$$

**Symbols**

- $X_1$: amplitude quadrature (dimensionless): for a bright beam with real mean amplitude, its fluctuations are fluctuations of the photon flux.
- $X_2$: phase quadrature (dimensionless): its fluctuations, divided by the mean amplitude, are fluctuations of the optical phase.

These are $x/x_{\rm zpf}$ and $p/p_{\rm zpf}$ of [Module 04](../04-harmonic-oscillator/README.md), equation (2.1): position and momentum in units of their zero-point amplitudes. A squeezed vacuum has $\operatorname{Var}X_1=e^{\mp2r}$ and $\operatorname{Var}X_2=e^{\pm2r}$, or the same along rotated axes. For a travelling beam the same description applies to each pair of sidebands at $\pm\Omega$ around the carrier, so one speaks of the noise spectrum of a quadrature at signal frequency $\Omega$. Squeezed vacuum is made in an optical parametric oscillator below threshold: a nonlinear crystal in a cavity, pumped at twice the carrier frequency, deamplifies one quadrature of the vacuum entering it ([Module 04](../04-harmonic-oscillator/README.md), Section 6). Because loss acts as in (3.6), the squeezing that matters is what survives to the photodiode: 15 dB at the source becomes 5.6 dB after 25% loss.

### 4.3 Quantum noise of a displacement measurement

Consider the simplest position meter: a beam of power $P$ reflected from a mirror of mass $m$. A displacement $x$ shifts the phase of the reflected light by $2kx$. Two noises accompany the measurement.

*Imprecision.* A coherent beam delivers $R=P/\hbar\omega_0$ photons per second, and $n=R\tau$ photons determine an optical phase to $1/(2\sqrt n)$ (half of (2.3), which refers to a phase *difference* between two beams each carrying half the light). The equivalent displacement noise is white.

*Back-action.* Each photon transfers momentum $2\hbar k$. The photon number arriving in $\tau$ has Poissonian variance $R\tau$, so the force $2\hbar k\times$(flux) fluctuates.

Converting both to one-sided spectral densities (a white noise of density $S$ averaged over $\tau$ has variance $S/2\tau$),

$$
S_x^{\rm imp}=\frac{1}{8k^2R}=\frac{\hbar c\lambda}{16\pi P},\qquad
S_F^{\rm ba}=8\hbar^2k^2R=\frac{16\pi\hbar P}{c\lambda},\qquad
S_x^{\rm imp}\,S_F^{\rm ba}=\hbar^2 .
\tag{4.6}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $P$ | optical power on the mirror | W |
| $\omega_0$, $k=\omega_0/c$, $\lambda$ | angular frequency, wavenumber, wavelength of the light | rad/s, rad/m, m |
| $R$ | photon flux | $\text{s}^{-1}$ |
| $S_x^{\rm imp}$ | imprecision (shot) noise expressed as displacement | $\text{m}^2/\text{Hz}$ |
| $S_F^{\rm ba}$ | back-action (radiation-pressure) force noise | $\text{N}^2/\text{Hz}$ |

More light reduces the imprecision and raises the back-action in exact proportion. The product is fixed at $\hbar^2$: this is the Heisenberg uncertainty relation for a continuous measurement, and it holds in this form whenever the two noises are uncorrelated and the detector is ideal. A free mass responds to a force as $x(\Omega)=-F(\Omega)/m\Omega^2$, so the total noise referred to displacement is

$$
S_x(\Omega)=S_x^{\rm imp}+\frac{S_F^{\rm ba}}{m^2\Omega^4}\ \ge\ \frac{2\hbar}{m\Omega^2}\equiv S_x^{\rm SQL}(\Omega),
\qquad
h_{\rm SQL}(\Omega)=\sqrt{\frac{8\hbar}{m\Omega^2L^2}} .
\tag{4.7}
$$

**Symbols**

- $\Omega$: signal angular frequency (rad/s); $m$: mirror mass (kg).
- $S_x^{\rm SQL}$: standard quantum limit for the displacement of a free mass ($\text{m}^2/\text{Hz}$).
- $h_{\rm SQL}$: the same for the strain of an interferometer with four mirrors of mass $m$ and arm length $L$ ($\text{Hz}^{-1/2}$); the differential arm length has reduced mass $m/4$, and $h=\Delta L/L$.

The inequality is that of the arithmetic and geometric means with the constraint (4.6). For LIGO ($m=40$ kg, $L=4$ km), $h_{\rm SQL}=1.8\times10^{-24}\ \text{Hz}^{-1/2}$ at 100 Hz. At each frequency only one power reaches the SQL, so it is convenient to write

$$
\frac{S_x(\Omega)}{S_x^{\rm SQL}(\Omega)}=\frac12\left[\frac{V_2}{\mathcal K(\Omega)}+V_1\,\mathcal K(\Omega)\right],\qquad
\mathcal K(\Omega)=\left(\frac{\Omega_{\rm SQL}}{\Omega}\right)^2,\qquad \Omega_{\rm SQL}^2=\frac{8kP}{mc} .
\tag{4.8}
$$

**Symbols**

- $\mathcal K(\Omega)$: ratio of the back-action to the imprecision noise amplitude for coherent light (dimensionless); the ratio of their spectral densities is $\mathcal K^2$.
- $\Omega_{\rm SQL}$: frequency at which the two are equal (rad/s), for the single-reflection geometry. In LIGO the arm cavities and power recycling raise the effective power to several hundred kilowatts and $\Omega_{\rm SQL}/2\pi$ to tens of hertz.
- $V_1,V_2$: variances of the amplitude and phase quadratures of the light responsible for the noise, in vacuum units (dimensionless); $V_1=V_2=1$ for a coherent state.

The imprecision is phase-quadrature noise and the back-action is amplitude-quadrature noise of the same light. (In a Michelson interferometer both come from the vacuum entering the dark port, as noted in Section 2.4, so that is where squeezed vacuum is injected.) Three cases:

1. *Coherent light*, $V_1=V_2=1$: the noise touches the SQL only at $\Omega_{\rm SQL}$.
2. *Phase squeezing at a fixed angle*, $V_2=e^{-2r}$, $V_1=e^{2r}$: shot noise falls and radiation-pressure noise rises. This is identical to multiplying the power by $e^{2r}$. The curve slides along the SQL and never goes below it. It is still worth doing where shot noise dominates and more laser power would overheat the optics.
3. *Squeezing at a frequency-dependent angle.* The measured signal is contaminated by the combination $X_2-\mathcal KX_1$, which is $\sqrt{1+\mathcal K^2}$ times the quadrature at angle $\theta=\arctan\mathcal K$. The back-action is *correlated* with a quadrature one can choose to squeeze. Squeezing that quadrature at every frequency gives $S_x/S_x^{\rm SQL}=\tfrac12(1/\mathcal K+\mathcal K)\,e^{-2r}$: below the SQL by the full squeezing factor (Kimble et al. 2001).

The SQL is thus not a limit set by quantum mechanics. It is the limit of a strategy in which imprecision and back-action are uncorrelated. The required rotation of the squeeze angle, from the amplitude quadrature at low frequency ($\mathcal K\gg1$) to the phase quadrature at high frequency, is produced by reflecting the squeezed vacuum from a detuned optical cavity. A lossless cavity of half-linewidth $\gamma_f$ reflects a field detuned by $\delta$ from resonance with a phase $\alpha(\delta)=2\arctan(\delta/\gamma_f)$. If the carrier is detuned by $\Delta_f$, the sidebands at $\pm\Omega$ acquire phases $\alpha(\Delta_f\pm\Omega)$; their half-sum rotates the quadrature and their half-difference is a delay. So

$$
\theta_f(\Omega)=\arctan\frac{\Delta_f+\Omega}{\gamma_f}+\arctan\frac{\Delta_f-\Omega}{\gamma_f}
  =\arctan\frac{2\gamma_f\Delta_f}{\gamma_f^2-\Delta_f^2+\Omega^2}
\ \ \xrightarrow{\ \Delta_f=\gamma_f=\Omega_{\rm SQL}/\sqrt2\ }\ \ \arctan\frac{\Omega_{\rm SQL}^2}{\Omega^2} .
\tag{4.9}
$$

**Symbols**

- $\gamma_f$: half-width at half-maximum of the filter cavity (rad/s); $\Delta_f$: detuning of the carrier from the filter-cavity resonance (rad/s).
- $\theta_f(\Omega)$: rotation of the squeezed quadrature at signal frequency $\Omega$ (rad).

A single cavity with detuning equal to its half-linewidth gives exactly the rotation $\arctan\mathcal K$ required by (4.8). The cavity must store light for a time $1/\Omega_{\rm SQL}$, milliseconds: for $\Omega_{\rm SQL}/2\pi=40$ Hz a 300 m cavity needs a finesse near 9000 (script 03), and loss in the cavity during that time degrades the squeezing just where the rotation happens.

**LIGO.** GEO600 has run with squeezed light since 2010–2011. Both LIGO detectors injected frequency-independent squeezed vacuum for the third observing run (2019), reducing shot noise by up to about 3 dB (Tse et al. 2019), at the cost of some added radiation-pressure noise at low frequency. For the fourth run (2023) a 300 m filter cavity was added to each detector. Ganapathy et al. (2023) report 5.8 dB (Livingston) and 4.0 dB (Hanford) of noise reduction near 1 kHz with no penalty at low frequency, and a 15 to 18% increase in detection range. Jia et al. (2024) show that the Livingston detector's quantum noise is below the free-mass SQL (4.7) by up to 3 dB between 35 and 75 Hz. Worked example 3 analyses these numbers.

## 5. Light-pulse atom interferometry

### 5.1 What a Raman pulse does

A gravimeter needs two things from its atoms: two states that keep their coherence for a second, and a momentum difference of optical size between them. Stimulated Raman transitions provide both (Kasevich and Chu 1991). In $^{87}\text{Rb}$ the two states are the hyperfine ground levels $\lvert a\rangle=\lvert F=1,m_F=0\rangle$ and $\lvert b\rangle=\lvert F=2,m_F=0\rangle$, 6.835 GHz apart. Two laser beams with frequencies $\omega_1,\omega_2$ and wavevectors $\mathbf k_1,\mathbf k_2$, both detuned by $\Delta$ (of order 1 GHz) from the optical transition at 780 nm, with $\omega_1-\omega_2$ near the hyperfine frequency, drive $\lvert a\rangle\to\lvert b\rangle$ by absorption from beam 1 and stimulated emission into beam 2. This is the second-order process of [Module 08](../08-time-dependent-dynamics/README.md), Section 2.2: the excited state is never populated appreciably and can be eliminated, leaving a two-level system with

$$
\mathbf k_{\rm eff}=\mathbf k_1-\mathbf k_2,\qquad
\Omega_{\rm eff}=\frac{\Omega_1\Omega_2^*}{2\Delta},\qquad
\lvert a,\mathbf p\rangle\ \longleftrightarrow\ \lvert b,\mathbf p+\hbar\mathbf k_{\rm eff}\rangle .
\tag{5.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\mathbf k_{\rm eff}$ | effective wavevector; for counter-propagating beams $\lvert\mathbf k_{\rm eff}\rvert=k_1+k_2\approx4\pi/\lambda$ | rad/m |
| $\Omega_1,\Omega_2$ | single-photon Rabi frequencies of the two beams | rad/s |
| $\Delta$ | detuning of both beams from the excited state | rad/s |
| $\Omega_{\rm eff}$ | two-photon (effective) Rabi frequency | rad/s |
| $\mathbf p$ | atomic momentum | kg m/s |

For rubidium $k_{\rm eff}=1.611\times10^{7}$ rad/m and the recoil velocity is $\hbar k_{\rm eff}/m=11.8$ mm/s. Internal state and momentum are locked together, so the two interferometer arms are labelled by internal state and can be read out by fluorescence without resolving them in space. Resonance requires $\omega_1-\omega_2=\omega_{ab}+\mathbf k_{\rm eff}\cdot\mathbf v+\hbar k_{\rm eff}^2/2m$: the transition is Doppler-sensitive, which is the source of the signal.

A resonant pulse of area $\vartheta=\Omega_{\rm eff}\tau_p$ acts as the Rabi rotation of [Module 08](../08-time-dependent-dynamics/README.md), equation (5.2), with one addition: the atom acquires the phase of the light field at the place and time of the transition,

$$
\begin{aligned}
\lvert a,\mathbf p\rangle&\to\cos\tfrac\vartheta2\,\lvert a,\mathbf p\rangle-i\,e^{+i\varphi}\sin\tfrac\vartheta2\,\lvert b,\mathbf p+\hbar\mathbf k_{\rm eff}\rangle,\\
\lvert b,\mathbf p+\hbar\mathbf k_{\rm eff}\rangle&\to\cos\tfrac\vartheta2\,\lvert b,\mathbf p+\hbar\mathbf k_{\rm eff}\rangle-i\,e^{-i\varphi}\sin\tfrac\vartheta2\,\lvert a,\mathbf p\rangle,
\end{aligned}
\qquad
\varphi(t)=\mathbf k_{\rm eff}\cdot\mathbf r(t)-\int_0^t\left(\omega_1-\omega_2-\omega_{ab}\right)dt'+\varphi^0 .
\tag{5.2}
$$

**Symbols**

- $\vartheta$: pulse area (rad); $\tau_p$: pulse duration (s), typically 10 to 50 $\mu$s; $\vartheta=\pi/2$ is a beam splitter, $\vartheta=\pi$ a mirror.
- $\varphi(t)$: phase difference of the two Raman beams at the atom's position $\mathbf r(t)$ (rad), in the frame rotating at the atomic frequency $\omega_{ab}$; $\varphi^0$ is a constant.

The pair of counter-propagating beams is a ruler whose marks, the surfaces of constant $\varphi$, are $\lambda/2=390$ nm apart. In practice both frequencies travel down together and are retro-reflected by one mirror, so the ruler is rigidly attached to that mirror. Each pulse records the atom's position on the ruler in the phase of its amplitude.

### 5.2 The gravimeter phase

The sequence is $\pi/2$, $\pi$, $\pi/2$ at times $0$, $T$, $2T$ with the beams vertical: split, redirect, recombine. Start in $\lvert a\rangle$ and follow the two paths with (5.2). Path A is transferred to $\lvert b\rangle$ at the first pulse, back to $\lvert a\rangle$ at the second, and to $\lvert b\rangle$ at the third. Path B stays in $\lvert a\rangle$, then goes to $\lvert b\rangle$ at the second pulse and stays there. The amplitude to leave in $\lvert b\rangle$ is

$$
c_b=\underbrace{\left(\tfrac{-i}{\sqrt2}e^{i\varphi_1}\right)\left(-i\,e^{-i\varphi_2^{A}}\right)\left(\tfrac{-i}{\sqrt2}e^{i\varphi_3}\right)}_{\text{path A}}
  +\underbrace{\tfrac{1}{\sqrt2}\left(-i\,e^{i\varphi_2^{B}}\right)\tfrac{1}{\sqrt2}}_{\text{path B}}
  =\frac{i}{2}\,e^{i\varphi_2^{B}}\left(e^{i\Delta\Phi}-1\right),
$$

so that

$$
P_b=\lvert c_b\rvert^2=\tfrac12\left(1-C\cos\Delta\Phi\right),\qquad
\Delta\Phi=\varphi_1-\varphi_2^{A}-\varphi_2^{B}+\varphi_3=\varphi(0)-2\varphi(T)+\varphi(2T) ,
\tag{5.3}
$$

**Symbols**

- $\varphi_i$: Raman phase (5.2) at pulse $i$, evaluated at the position of the path concerned; $\varphi_2^{A,B}$ at the positions of paths A and B at time $T$ (rad).
- $\Delta\Phi$: interferometer phase (rad). In the last expression $\varphi(t)$ is evaluated on the *mean* trajectory of the two paths, which is legitimate because $\varphi$ is linear in position.
- $P_b$: probability of detecting the atom in $\lvert b\rangle$; $C\le1$: fringe contrast (dimensionless), $C=1$ in the ideal calculation above.

The phase accumulated by free propagation along each path, $S_{\rm cl}/\hbar$, has been left out. For a uniform gravitational field it is the same for both paths: [Module 12](../12-path-integrals/README.md), worked example 1, shows that the two actions, each of order $10^9$ rad, cancel exactly, and that with a gravity gradient the result (5.3) still holds on the mean trajectory. The whole signal is the laser phase.

Now insert the trajectory. Let $\zeta$ be the distance fallen, measured along $\mathbf k_{\rm eff}$ (downwards): $\zeta(t)=\zeta_0+v_0t+\tfrac12gt^2$. If the frequency difference is swept linearly, $\omega_1-\omega_2=\omega_{ab}+2\pi\alpha t$, then $\varphi(t)=k_{\rm eff}\zeta(t)-\pi\alpha t^2+\varphi^0$ and the second difference in (5.3) removes everything constant or linear in $t$:

$$
\Delta\Phi=\left(k_{\rm eff}\,g-2\pi\alpha\right)T^2 .
\tag{5.4}
$$

**Symbols**

- $g$: local gravitational acceleration, projected on $\mathbf k_{\rm eff}$ ($\text{m s}^{-2}$).
- $T$: time between pulses (s); $\alpha$: chirp rate of the Raman frequency difference (Hz/s).
- $\zeta_0,v_0$: initial position and velocity along $\mathbf k_{\rm eff}$ (m, m/s); they drop out.

(Module 12 writes this as $-kgT^2$ with $z$ upwards; the sign depends only on the direction of $\mathbf k_{\rm eff}$.) Dimensions: $\text{rad m}^{-1}\times\text{m s}^{-2}\times\text{s}^2$. Four features make (5.4) the basis of an absolute instrument.

- **No atomic property appears.** Not the mass, not the transition frequency, not the launch position or velocity. The scale factor $k_{\rm eff}T^2$ is a laser wavelength, fixed to $10^{-10}$ by locking to an atomic line, and a time interval from a quartz or rubidium oscillator.
- **The chirp is needed anyway.** A falling atom Doppler-shifts out of resonance at $k_{\rm eff}g/2\pi=25.1$ MHz/s, far more than the 20 to 100 kHz width of the Raman transition, so the frequency difference must track the fall.
- **The measurement is a null.** At $\alpha_0=k_{\rm eff}g/2\pi$ the phase vanishes for every $T$. Scanning $\alpha$ for several $T$ gives fringes of different period with one common dark fringe (panel (a) of the script 02 figure in the Computational lab), which removes the fringe ambiguity, and $g=2\pi\alpha_0/k_{\rm eff}$ is a radio-frequency sweep rate divided by an optical wavenumber.
- **The phase is large.** For $T=60$ ms, $k_{\rm eff}gT^2=5.7\times10^5$ rad, and $1\ \mu$Gal is 0.58 mrad. The scale factor grows as $T^2$, and so does the drop height $\tfrac12g(2T)^2$: 7 cm for $T=60$ ms, 20 m for $T=1$ s. A fountain, in which the atoms are launched upwards and reach their apex at the middle pulse, needs a quarter of that height; microgravity removes the constraint (Section 6.3).

### 5.3 Projection-noise-limited sensitivity

Each shot detects $N$ atoms in one of two ports, so by (1.3) the phase is measured to $1/(C\sqrt N)$ at mid-fringe, and from (5.4)

$$
\sigma_g^{\rm shot}=\frac{1}{C\sqrt N\,k_{\rm eff}T^2},\qquad
\sigma_g(\tau)=\sigma_g^{\rm shot}\sqrt{\frac{T_c}{\tau}} .
\tag{5.5}
$$

**Symbols**

- $\sigma_g^{\rm shot}$: standard deviation of $g$ from one shot ($\text{m s}^{-2}$); $\sigma_g(\tau)$: after averaging for a time $\tau$.
- $N$: atoms detected per shot; $C$: contrast; $T_c$: cycle time (s). The product $\sigma_g^{\rm shot}\sqrt{T_c}$, the noise extrapolated to one second of averaging, is what the atom-gravimetry literature quotes as the sensitivity in $\text{m s}^{-2}/\sqrt{\text{Hz}}$ (see Section 8.1 for the factor $\sqrt2$ between this and a spectral density).

This is the standard quantum limit (2.3) divided by the scale factor $k_{\rm eff}T^2$. With $N=10^6$ and $C=1$: $1.7\ \mu$Gal per shot at $T=60$ ms, $0.24\ \mu$Gal at $T=160$ ms, $6\times10^{-3}\ \mu$Gal at $T=1$ s. No operating gravimeter is at this limit. The reason is the next section.

The scale factor can also be raised through $k_{\rm eff}$. *Large-momentum-transfer* beam splitters (sequences of Raman or Bragg pulses, or Bloch oscillations in an accelerated optical lattice) transfer $2n$ photon momenta instead of two, which multiplies $k_{\rm eff}$, the phase (5.4) and the arm separation by $n$. Values of $n$ from a few to about a hundred have been used in laboratory interferometers; the cost is contrast and sensitivity to wavefront and intensity errors, and field gravimeters, limited by vibration and not by scale factor, use $n=1$.

### 5.4 Vibration: the sensitivity function

The interferometer cannot distinguish the atoms accelerating relative to the ruler from the ruler accelerating relative to the atoms. If the retro-reflecting mirror is displaced by $x(t)$, the Raman phase changes by $k_{\rm eff}x(t)$, and (5.3) gives $\delta\Phi=k_{\rm eff}[x(0)-2x(T)+x(2T)]$. Writing $x$ as the double integral of the mirror's acceleration $a(t)$ and exchanging the order of integration,

$$
\delta\Phi=k_{\rm eff}\int_0^{2T}w(t)\,a(t)\,dt,\qquad
w(t)=\begin{cases}t,&0\le t\le T\\ 2T-t,&T\le t\le2T .\end{cases}
\tag{5.6}
$$

**Symbols**

- $x(t)$, $a(t)$: displacement and acceleration of the reference mirror along $\mathbf k_{\rm eff}$ (m, $\text{m s}^{-2}$).
- $w(t)$: acceleration weight function (s), a triangle of height $T$ and area $T^2$. It is the response of the phase to an impulse of acceleration at time $t$; the atom-interferometry literature calls its counterpart for phase steps the *sensitivity function* (Cheinet et al. 2008).

A constant acceleration gives $k_{\rm eff}aT^2$, as it must. For a sinusoidal acceleration of amplitude $a_0$ at angular frequency $\omega$ the phase amplitude is $k_{\rm eff}a_0\lvert H(\omega)\rvert$, with $H$ the Fourier transform of the triangle,

$$
\lvert H(\omega)\rvert=\frac{4\sin^2(\omega T/2)}{\omega^2} .
\tag{5.7}
$$

**Symbols**

- $H(\omega)$: acceleration transfer function ($\text{s}^2$), for pulses short compared with $T$.

The gravimeter is a low-pass filter for acceleration: flat ($=T^2$) below $1/2T$, falling as $\omega^{-2}$ above, with zeros at multiples of $1/T$. For $T=60$ ms the corner is at 8 Hz, so microseisms (0.1 to 0.3 Hz), traffic and building motion pass unattenuated. For acceleration noise of spectral density $S_a(f)$ the phase variance per shot is $k_{\rm eff}^2\int_0^\infty S_a(f)\lvert H(2\pi f)\rvert^2df$; for white noise, Parseval's theorem with $\int w^2dt=2T^3/3$ gives

$$
\sigma_\Phi^2=\frac{k_{\rm eff}^2\,S_a\,T^3}{3},\qquad\text{equivalent to}\qquad\sigma_g^{\rm shot}=\sqrt{\frac{S_a}{3T}} .
\tag{5.8}
$$

**Symbols**

- $S_a$: one-sided spectral density of mirror acceleration ($\text{m}^2\text{s}^{-4}/\text{Hz}$).

A quiet pier has $\sqrt{S_a}\sim10^{-7}$ to $10^{-6}\ \text{m s}^{-2}/\sqrt{\text{Hz}}$ in the band that matters. With $2.5\times10^{-7}$ and $T=60$ ms, (5.8) gives 59 $\mu$Gal per shot, 35 times the projection noise. Because the instrument samples the vibration for $2T$ out of every $T_c$, noise at multiples of the cycle frequency is aliased to zero frequency and does not average away faster than $1/\sqrt\tau$; this is the same effect that limits clocks interrogated by a noisy oscillator (the Dick effect, Section 8.1).

Three responses to vibration are in use. (i) Isolate the mirror, passively or with an active "superspring", as the best laboratory instruments do. (ii) Measure the mirror's motion with a classical seismometer or accelerometer during each shot, compute (5.6), and correct the phase. This *hybrid* scheme (Le Gouët et al. 2008) is what makes field and mobile instruments possible; on a ship or aircraft, where accelerations of $0.1$ to $1\ \text{m s}^{-2}$ move the phase by thousands of fringes, the classical sensor determines the fringe and the atoms supply a drift-free absolute reference for it. (iii) Measure a difference. Two atom clouds a distance $L$ apart along the beam, interrogated by the same pulses, see the same mirror, and

$$
\Delta\Phi_{\rm upper}-\Delta\Phi_{\rm lower}=k_{\rm eff}\left(g_{\rm upper}-g_{\rm lower}\right)T^2=-k_{\rm eff}\,\Gamma_{zz}\,L\,T^2 .
\tag{5.9}
$$

**Symbols**

- $L$: vertical separation (baseline) of the two clouds (m).
- $\Gamma_{zz}=-\partial g/\partial z$ with $z$ upwards: vertical gravity gradient ($\text{s}^{-2}$; $1\ \text{E}=10^{-9}\ \text{s}^{-2}$); $3086$ E in free air.

Mirror vibration and laser phase noise cancel in the difference. A gradiometer gives up the long-wavelength signal and gains immunity to the noise that limits gravimeters, which is why the first quantum sensor to find an engineered underground structure in the field was a gradiometer (worked example 2).

### 5.5 Systematic effects

An absolute instrument is judged by its accuracy budget. The entries below are typical of rubidium gravimeters with $T\sim50$ to 150 ms (Peters et al. 2001; Louchet-Chauvet et al. 2011; Karcher et al. 2018).

| Effect | Origin | Size | Mitigation |
|---|---|---|---|
| Gravity gradient | $g$ varies along the trajectory; the instrument reports $g$ at an effective height (Module 12, eq. W1.3) | $3.1\ \mu$Gal per cm of height | state the reference height to millimetres, as for any absolute gravimeter |
| Coriolis | a transverse velocity $v_{\rm EW}$ makes the paths enclose an area: $\delta g=2\Omega_Ev_{\rm EW}\cos(\text{latitude})$ | $10\ \mu$Gal per mm/s at $45^\circ$ | symmetric detection; rotate the instrument by $180^\circ$; counter-rotate the mirror |
| Wavefront aberration | the expanding cloud samples a Raman wavefront that is not flat; for curvature radius $R_w$ and atomic temperature $T_{\rm at}$, $\delta g=k_BT_{\rm at}/mR_w$ | $4\ \mu$Gal for $2\ \mu$K and $R_w=5$ km; usually the largest uncertainty | better optics; colder atoms; extrapolation in temperature |
| Light shifts | the Raman beams shift the levels (one-photon), and off-resonant Raman pairs shift the transition (two-photon) | up to tens of $\mu$Gal before correction | intensity ratio; reversal of $\mathbf k_{\rm eff}$; extrapolation in pulse power |
| Magnetic field | quadratic Zeeman shift of the $m_F=0$ states, 575 Hz/G$^2$; a gradient gives a force | $\mu$Gal level in a shield | magnetic shield; reversal of $\mathbf k_{\rm eff}$ |
| Verticality | the instrument measures $g\cos\theta$ | $1\ \mu$Gal at $45\ \mu$rad | tiltmeters; maximise $g$ |
| Laser frequency | $\delta k_{\rm eff}/k_{\rm eff}$ | $1\ \mu$Gal per 0.4 MHz | spectroscopic lock |
| Self-gravity | attraction of the instrument's own mass | about $1\ \mu$Gal | computed from the mechanical model |

**Symbols** (table): $\Omega_E=7.292\times10^{-5}\ \text{rad s}^{-1}$, the Earth's rotation rate; $v_{\rm EW}$, east–west velocity of the atoms (m/s); $R_w$, radius of curvature of the Raman wavefront (m); $T_{\rm at}$, temperature of the atom cloud (K); $\theta$, tilt of $\mathbf k_{\rm eff}$ from the vertical (rad).

The most useful single trick is reversing $\mathbf k_{\rm eff}$ on alternate shots: the gravity phase changes sign, while the one-photon light shift, the Zeeman shift and radio-frequency phase shifts do not, so they cancel in the half-difference. Environmental corrections (solid-Earth and ocean tides of up to $\pm150\ \mu$Gal, atmospheric pressure at about $-0.3\ \mu$Gal/hPa, polar motion) are the same as for any absolute gravimeter. The best laboratory atom gravimeters claim accuracies of 2 to 4 $\mu$Gal, limited by wavefront aberrations, and agree with falling-corner-cube instruments at that level in international comparisons.

## 6. Gravity in real units

### 6.1 Signals

The size of the signals sets the instrument requirements, so it is worth having the conversions in one place.

| Quantity | Value | Note |
|---|---|---|
| $1\ \mu$Gal | $10^{-8}\ \text{m s}^{-2}=10\ \text{nm s}^{-2}\approx10^{-9}g$ | |
| $1$ E (Eötvös) | $10^{-9}\ \text{s}^{-2}=0.1\ \mu$Gal/m | |
| Free-air gradient | $3086\ \text{E}=0.3086$ mGal/m | $1\ \mu$Gal per 3.2 mm of height |
| Infinite slab (Bouguer), $2\pi G\rho$ | $41.9\ \mu$Gal per metre of water; $112\ \mu$Gal per metre of rock at $2670\ \text{kg m}^{-3}$ | $1\ \mu$Gal per 2.4 cm of water |
| Solid-Earth tide | up to about $\pm150\ \mu$Gal | semi-diurnal and diurnal |
| Atmospheric admittance | about $-0.3\ \mu$Gal/hPa | |
| Point mass $M$ at distance $d$, $GM/d^2$ | $10\ \mu$Gal for $3\times10^{10}$ kg at 4 km (vertical component, $37^\circ$ off vertical) | volcano monitoring |
| Air-filled tunnel, 4 m$^2$, 2 m deep | about $-40\ \mu$Gal and 100 to 150 E directly above | worked example 2 |

**Symbols** (table): $G=6.674\times10^{-11}\ \text{m}^3\text{kg}^{-1}\text{s}^{-2}$, the gravitational constant; $\rho$, density ($\text{kg m}^{-3}$); $M$, mass (kg); $d$, distance (m).

Time-lapse signals of interest (groundwater, magma, reservoir depletion, post-glacial uplift at about $-2\ \mu$Gal/cm) are 1 to 100 $\mu$Gal over days to years. This is why drift, not white noise, decides the choice of instrument.

### 6.2 Instruments

| Instrument | Principle | Kind | Short-term noise | Drift or accuracy |
|---|---|---|---|---|
| Spring (Scintrex CG-5, CG-6) | mass on a fused-quartz spring, capacitive readout | relative | about $5\ \mu$Gal after a minute | raw drift of order $100\ \mu$Gal/day and more; a few to $20\ \mu$Gal/day after linear correction; tares on transport |
| Superconducting (GWR OSG, iGrav) | niobium sphere levitated in the field of persistent currents at 4 K | relative | $0.1$ to $0.3\ \mu$Gal/$\sqrt{\text{Hz}}$; nGal resolution in the tidal bands | drift of a few $\mu$Gal/yr; scale factor calibrated against an absolute gravimeter |
| Falling corner cube (Micro-g FG5, FG5-X) | laser interferometer tracks a retroreflector dropped 20 to 30 cm in vacuum; rubidium clock and stabilised laser | absolute | about $15\ \mu$Gal/$\sqrt{\text{Hz}}$ at a quiet site | accuracy $2\ \mu$Gal; typically one drop every 10 s; mechanical wear limits continuous use |
| Field corner cube (Micro-g A10) | the same, ruggedised | absolute | about $100\ \mu$Gal/$\sqrt{\text{Hz}}$ | accuracy $10\ \mu$Gal |
| Laboratory atom gravimeters (SYRTE, HUST, Humboldt GAIN) | Section 5, with vibration isolation | absolute | 4 to $10\ \mu$Gal/$\sqrt{\text{Hz}}$ (Hu et al. 2013; Freier et al. 2016) | accuracy 2 to $4\ \mu$Gal |
| Field atom gravimeter (Exail, formerly Muquans and iXblue, AQG) | Section 5, hybridised with a classical accelerometer; $T=60$ ms, about 2 shots/s | absolute | $50\ \mu$Gal/$\sqrt{\text{Hz}}$ at a quiet site (Ménoret et al. 2018) | stability below $1\ \mu$Gal over a month; no moving parts, continuous operation |

The numbers for the commercial instruments are manufacturers' specifications or published tests, rounded; they depend strongly on site noise.

Three conclusions follow from the table. A superconducting gravimeter is one to two orders of magnitude quieter than the laboratory atom gravimeters, and more than two orders quieter than the field instruments, and will remain the instrument of choice for tides, normal modes and small continuous signals at an observatory. It is not absolute, and its drift and occasional steps must be tied to an absolute measurement. A falling corner cube is absolute and somewhat quieter per root hertz than a field atom instrument, but it is a mechanical device that cannot drop continuously for months. The atom gravimeter is the only instrument that is both absolute and continuous: no drift, no calibration, no wear. Its natural roles are the long time series at a site where an absolute reference is needed and a superconducting instrument is impractical (a volcano), and repeated surveys without closing loops to a base station.

### 6.3 Gradiometers and satellites

Gradiometers are compared in Eötvös. The airborne and marine full-tensor gradiometers built on rotating accelerometer pairs reach a few E after filtering over a few hundred metres of track. The electrostatic gradiometer of the GOCE satellite (2009 to 2013) had a noise of 10 to 20 mE/$\sqrt{\text{Hz}}$ between 5 and 100 mHz. The Birmingham field atom gradiometer (Stray et al. 2022) has $L=1$ m, $T=85$ ms and a noise of 466 E/$\sqrt{\text{Hz}}$, against a projection-noise limit of about 44 E/$\sqrt{\text{Hz}}$. By (5.9), $1$ E is then a differential phase of 0.12 mrad.

In orbit the atoms and the apparatus fall together, and $T$ is limited by the expansion of the cloud, not by a drop height. With $T=5$ s, $k_{\rm eff}T^2=4\times10^{8}\ \text{rad}/(\text{m s}^{-2})$, and (5.5) gives $2.5\times10^{-12}\ \text{m s}^{-2}$ per shot for $10^6$ atoms. That is comparable to the white-noise level of the best electrostatic accelerometers flown (about $2\times10^{-12}\ \text{m s}^{-2}/\sqrt{\text{Hz}}$ on GOCE), but those have noise rising as $1/f$ below a few millihertz, which is one of the limits on GRACE-type missions at long wavelengths. A cold-atom accelerometer or gradiometer has in principle a flat noise spectrum down to zero frequency, and its scale factor is known absolutely. The status, as of 2025: Bose–Einstein condensates and atom interferometers have been operated in space (the MAIUS-1 sounding rocket in 2017; NASA's Cold Atom Laboratory on the International Space Station; a rubidium interferometer on the China Space Station, launched in 2022). No cold-atom instrument has yet measured the Earth's gravity field from orbit. Two pathfinder missions are in preparation, the European CARIOQA quantum accelerometer and NASA's Quantum Gravity Gradiometer Pathfinder, both announced as targeting launch around the end of the decade. The scientific case and the technical obstacles (the 1.1 mrad/s rotation of a nadir-pointing satellite, which by the Coriolis entry of Section 5.5 must be compensated; atom temperatures in the picokelvin range, needed for the cloud to stay small over seconds) are reviewed by Carraz et al. (2014), Lévèque et al. (2021) and Abend et al. (2023), listed in Further reading.

## 7. Magnetometry

### 7.1 Precessing spins

A magnetic moment in a field $B$ precesses at the Larmor frequency $\omega_L=\gamma B$ ([Module 05](../05-angular-momentum-and-spin/README.md), Section 5.3). Measuring a field is then measuring a frequency, and (3.2) applies directly: for $N$ polarised spins with coherence time $T_2$ observed for a total time $\tau$,

$$
\delta B\simeq\frac{1}{\gamma}\sqrt{\frac{2e}{N\,T_2\,\tau}} .
\tag{7.1}
$$

**Symbols**

- $\gamma$: gyromagnetic ratio ($\text{rad s}^{-1}\text{T}^{-1}$); $\gamma/2\pi$ is 42.576 Hz/$\mu$T for protons in water, 28.025 Hz/nT for a free electron spin (metastable $^4$He, NV centres), 7.0 Hz/nT for $^{87}$Rb and $^{39}$K ($F=2$), 3.50 Hz/nT for $^{133}$Cs ($F=4$).
- $N$: number of polarised spins; $T_2$: transverse coherence time (s); $\tau$: total measurement time (s). $\delta B\sqrt\tau$ is the sensitivity in $\text{T}/\sqrt{\text{Hz}}$; the numerical factor depends on the interrogation scheme.

Because the output is a frequency and $\gamma$ is a constant of nature, such instruments are *scalar* and *absolute*: they measure $\lvert\mathbf B\rvert$ without calibration and, ideally, without regard to orientation. That is what a moving platform needs. A vector sensor on an aircraft would have to know its attitude to $2\times10^{-5}$ rad to measure a 50 000 nT field to 1 nT.

**Proton precession and Overhauser magnetometers.** The proton instrument of [Module 05](../05-angular-momentum-and-spin/README.md), worked example 1, has a large sample and a tiny polarisation, $1.7\times10^{-10}$ in the Earth's field, raised a few hundred times by a polarising coil that is then switched off. It reads about 0.1 nT every few seconds and consumes watts. The Overhauser magnetometer adds a free radical to the liquid and saturates the radical's electron resonance with a radio-frequency field; cross-relaxation transfers electron polarisation to the protons continuously (dynamic nuclear polarisation), so the proton signal is larger by a factor of hundreds to thousands, with no polarising pulse. Noise is tens of pT/$\sqrt{\text{Hz}}$, absolute accuracy 0.1 to 0.2 nT, power a watt or two. Overhauser instruments are the scalar standard of magnetic observatories and flew on the Ørsted (1999) and CHAMP (2000) satellites.

**Optically pumped magnetometers.** Optical pumping replaces thermal polarisation, $10^{-10}$, by polarisation of order one: circularly polarised resonant light deposits angular momentum in an atomic vapour until the atoms are in a dark, oriented state ([Module 08](../08-time-dependent-dynamics/README.md), Section 8.4, selection rules). The spins then precess and modulate the transmitted light at $\omega_L$, or a radio-frequency coil is tuned until it depolarises them. With electron-spin gyromagnetic ratios the frequency in the Earth's field is 175 kHz for caesium and 1.4 MHz for helium, against 2.1 kHz for protons. Equation (7.1) for a 1 cm$^3$ caesium cell at room temperature ($N=3\times10^{10}$, $T_2=10$ ms) gives 6 fT/$\sqrt{\text{Hz}}$. Field instruments are between one and nearly three orders of magnitude above this, limited by photon shot noise in the readout and by technical noise, at 0.1 to a few pT/$\sqrt{\text{Hz}}$. Two imperfections matter in surveying. *Heading error*: in alkali atoms the nuclear spin makes the Zeeman splitting slightly nonlinear, so the unresolved line shifts, by of order a nanotesla, with the angle between sensor and field. *Dead zones*: the signal vanishes for some orientations of the light beam relative to the field. Metastable $^4$He has no nuclear spin, hence no nonlinear Zeeman effect and a very small heading error.

On satellites, optically pumped scalar magnetometers have calibrated the vector fluxgates since the 1960s: rubidium on the POGO series, caesium on Magsat (1979), and the $^4$He Absolute Scalar Magnetometer on the three Swarm satellites (2013 onwards), with a noise near 1 pT/$\sqrt{\text{Hz}}$ from DC to 100 Hz and an error of about 65 pT. The CSES (2018) and Macau Science Satellite 1 (2023) missions carry a rubidium magnetometer based on coherent population trapping. Caesium and potassium sensors are the standard instruments of aeromagnetic, marine and drone surveys.

**SERF magnetometers.** At high vapour density the coherence time is limited by spin-exchange collisions. If the field is so small that atoms collide many times per Larmor period, this relaxation disappears, and (7.1) with $N\sim10^{13}$ becomes accessible. Kominis et al. (2003) reached 0.54 fT/$\sqrt{\text{Hz}}$ and Dang, Maloof and Romalis (2010) 0.16 fT/$\sqrt{\text{Hz}}$, the latter in an instrument built to measure weakly magnetised rock samples at room temperature. The price is that the sensor works only near zero field, inside magnetic shields, and measures a vector component. It is a laboratory competitor to the SQUID, not a survey instrument.

### 7.2 SQUIDs

**The Josephson effect.** Two superconductors separated by a thin barrier are described by their condensate wavefunctions $\psi_j=\sqrt{n_j}\,e^{i\theta_j}$ ([Module 12](../12-path-integrals/README.md), Section 4.3; [Module 25](../25-many-body/README.md)), weakly coupled by tunnelling of pairs. Feynman's two-state model, $i\hbar\dot\psi_1=\mu_1\psi_1+K\psi_2$ and $i\hbar\dot\psi_2=\mu_2\psi_2+K\psi_1$, is the two-level problem of [Module 02](../02-formalism/README.md) for a pair. Inserting the polar form and separating real and imaginary parts gives $\dot n_1=(2K/\hbar)\sqrt{n_1n_2}\sin(\theta_2-\theta_1)=-\dot n_2$ and, for $n_1\approx n_2$, $\dot\theta_2-\dot\theta_1=(\mu_1-\mu_2)/\hbar$. With a voltage $V$ across the barrier the energy of a pair differs by $2eV$ between the two sides, so

$$
I=I_0\sin\delta,\qquad \frac{d\delta}{dt}=\frac{2eV}{\hbar},\qquad \delta=\theta_2-\theta_1 .
\tag{7.2}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\psi_j$, $n_j$, $\theta_j$ | condensate wavefunction, pair density and phase on side $j$ | $\text{m}^{-3/2}$, $\text{m}^{-3}$, rad |
| $\mu_j$ | energy of a pair on side $j$ | J |
| $K$ | tunnel coupling | J |
| $I_0$ | critical current of the junction, proportional to $K$ | A |
| $\delta$ | phase difference across the junction (gauge-invariant form in a magnetic field) | rad |
| $V$ | voltage across the junction | V |

A current up to $I_0$ flows with no voltage, set by a phase difference. A constant voltage makes the phase wind and the current oscillate at $2eV/h=483.6$ MHz per microvolt, the relation on which the practical volt is based.

**The dc SQUID.** Two junctions in a superconducting loop form the two-path interferometer of Module 12, equation (4.6): the critical current of the pair is $2I_0\lvert\cos(\pi\Phi/\Phi_s)\rvert$, periodic in the enclosed flux with period $\Phi_s=h/2e=2.068\times10^{-15}$ Wb (often written $\Phi_0$). Biased just above its critical current the device converts flux to voltage. A feedback coil holds the flux constant (the flux-locked loop), and the feedback current is the output: linear over many flux quanta. The white flux noise of a niobium SQUID at 4 K is about $10^{-6}\,\Phi_s/\sqrt{\text{Hz}}$, set by Johnson noise in the resistors that shunt the junctions. The equivalent field noise is

$$
\sqrt{S_B}=\frac{\sqrt{S_\Phi}}{A_{\rm eff}}\approx\frac{10^{-6}\times2.07\times10^{-15}\ \text{Wb}/\sqrt{\text{Hz}}}{1\ \text{mm}^2}=2\ \text{fT}/\sqrt{\text{Hz}} .
\tag{7.3}
$$

**Symbols**

- $S_\Phi$, $S_B$: spectral densities of flux noise ($\text{Wb}^2/\text{Hz}$) and of the equivalent field noise ($\text{T}^2/\text{Hz}$).
- $A_{\rm eff}$: effective area of the SQUID with its superconducting pickup coil ($\text{m}^2$).

Niobium devices at 4 K reach about 1 fT/$\sqrt{\text{Hz}}$; devices of high-temperature superconductor at 77 K, tens of fT/$\sqrt{\text{Hz}}$. A SQUID is thus a quantum interference device that is not quantum-noise-limited in the sense of Section 2: its noise is thermal. Its properties as a magnetometer follow from flux quantisation. It responds to the flux component through its pickup loop, so it is a vector sensor. It measures *changes* of flux from an unknown integer offset, so it is relative, not absolute. And it responds to $B$ itself, with flat sensitivity from DC to megahertz.

**In the Earth sciences.** The superconducting rock magnetometer (Goree and Fuller 1976), found in most palaeomagnetic laboratories, has three orthogonal pickup coils around a room-temperature bore inside a superconducting shield. Its noise of about $10^{-12}\ \text{A m}^2$ made weakly magnetised sediments and carbonates measurable and, with pass-through sample handling, continuous long-core measurements routine. Scanning SQUID microscopes map the field above a thin section with a sensor about $100\ \mu$m from the sample. In electromagnetic exploration SQUIDs serve as receivers for transient electromagnetics. An induction coil measures $dB/dt$; after the transmitter switches off, the secondary field of a confined good conductor decays as $e^{-t/\tau_c}$, so its $dB/dt$ signal carries a factor $1/\tau_c$ and the best conductors, with the longest decay times $\tau_c$, are the hardest to see. A SQUID measures $B(t)$ with no such penalty and with low noise at late times, an advantage for targets such as massive sulphides under conductive cover. Airborne full-tensor magnetic gradiometers based on planar niobium SQUID gradiometers are flown commercially (Stolz et al. 2021).

### 7.3 Nitrogen-vacancy centres and the quantum diamond microscope

A nitrogen atom next to a vacant site in the diamond lattice, in its negative charge state, has an electronic ground state with spin $S=1$. Its spin Hamiltonian is

$$
\frac{H}{h}=D\,S_z^2+\frac{\gamma_e}{2\pi}\,\mathbf B\cdot\mathbf S,\qquad D=2.870\ \text{GHz},\qquad\frac{\gamma_e}{2\pi}=28.025\ \text{GHz/T} .
\tag{7.4}
$$

**Symbols**

- $\mathbf S$: spin-1 operators (dimensionless), with $z$ along the nitrogen–vacancy axis, one of the four $\langle111\rangle$ directions of the crystal.
- $D$: zero-field splitting between $m_s=0$ and $m_s=\pm1$ (Hz); it falls by about 74 kHz/K near room temperature.
- $\gamma_e$: electron gyromagnetic ratio ($\text{rad s}^{-1}\text{T}^{-1}$).

A field component $B_\parallel$ along the axis splits the $m_s=\pm1$ levels by $2\gamma_eB_\parallel/2\pi=56$ kHz per $\mu$T. What makes the defect a sensor is its optics: green light drives the centre through a cycle that both pumps it into $m_s=0$ and makes the red fluorescence brighter for $m_s=0$ than for $m_s=\pm1$. Sweeping a microwave field through resonance therefore shows up as a dip in fluorescence (optically detected magnetic resonance, ODMR), at room temperature, with coherence times $T_2^*$ of a microsecond or less in the nitrogen-rich diamond used for ensembles. The sensitivity is (7.1) degraded by an imperfect readout,

$$
\delta B\sqrt\tau\approx\frac{1}{\gamma_e\,C_r\sqrt{N_{\rm NV}\,T_2^*}} .
\tag{7.5}
$$

**Symbols**

- $N_{\rm NV}$: number of NV centres contributing (dimensionless); $T_2^*$: their inhomogeneous dephasing time (s).
- $C_r\le1$: readout efficiency (dimensionless), which combines the ODMR contrast and the number of photons collected per spin per readout; conventional optical readout gives $C_r\sim10^{-2}$.

Photon shot noise, not spin projection noise, is the limit: ensemble magnetometers reach about 1 pT/$\sqrt{\text{Hz}}$ (Wolf et al. 2015), well above the spin-projection limit of the same diamond (Barry et al. 2020). In field sensitivity the NV centre is far behind a SQUID or a vapour cell. Its advantages are different: the sensing spins can be within micrometres of a room-temperature sample; the four axis orientations give the full field vector; and a camera images a whole layer of them at once.

The **quantum diamond microscope** (QDM) uses those advantages. A diamond chip with a micrometre-thick NV layer is placed on a polished rock section, and an ODMR spectrum is recorded in every camera pixel. Glenn et al. (2017) report a spatial resolution of 5 $\mu$m over a 4 mm field of view with a sensitivity of 20 $\mu\text{T}\,\mu\text{m}/\sqrt{\text{Hz}}$ (field noise times the square root of pixel area). Reversing a small bias field separates remanent from induced magnetisation. Worked example 5 turns these numbers into magnetic moments. In palaeomagnetism the QDM answers a question bulk instruments cannot: *which grains* carry the remanence. It has been used to isolate the signal of dusty-olivine chondrules in the Semarkona meteorite, from which Fu et al. (2014) inferred a solar-nebula field of $54\pm21\ \mu$T, and to show where the ferromagnetic inclusions sit in zircons proposed as recorders of the early geodynamo.

### 7.4 Magnetometers compared

| Sensor | Measures | Typical noise | Absolute | Where used |
|---|---|---|---|---|
| Fluxgate (classical) | vector | 5 to 20 pT/$\sqrt{\text{Hz}}$ at 1 Hz | no; offsets drift | observatories, satellites (with a scalar reference), boreholes |
| Induction coil (classical) | $dB/dt$, one component | fT/$\sqrt{\text{Hz}}$ above a few Hz | no | magnetotellurics, transient EM |
| Proton precession | scalar | 0.1 nT per reading | yes | base stations, simple surveys |
| Overhauser | scalar | 10 to 30 pT/$\sqrt{\text{Hz}}$ | yes, 0.1 to 0.2 nT | observatories, Ørsted, CHAMP, marine |
| Alkali vapour (Cs, K) | scalar | 0.1 to a few pT/$\sqrt{\text{Hz}}$ | yes, apart from heading error | aeromagnetics, drones, marine, ordnance detection |
| Metastable $^4$He | scalar (and vector mode) | 1 pT/$\sqrt{\text{Hz}}$ | yes; about 65 pT on Swarm | Swarm satellites |
| SERF vapour cell | vector, near zero field | below 1 fT/$\sqrt{\text{Hz}}$ | no | shielded laboratories: rock samples, biomagnetism |
| Niobium SQUID (4 K) | vector flux change | 1 to 5 fT/$\sqrt{\text{Hz}}$ | no | rock magnetometers, SQUID microscopes, transient EM, tensor gradiometry |
| NV ensemble | vector | pT to nT/$\sqrt{\text{Hz}}$; imaging: $\mu\text{T}\,\mu\text{m}/\sqrt{\text{Hz}}$ | in principle, through $D$ and $\gamma_e$ | microscopy of rock sections; compact vector sensors |

Values are typical published or manufacturers' figures, rounded.

## 8. Clocks and chronometric geodesy

### 8.1 Stability, and the Allan deviation

A clock is an oscillator steered to an atomic transition of frequency $\nu_0$ by repeated Ramsey interrogation. Its performance is described by the fractional frequency deviation $y(t)=[\nu(t)-\nu_0]/\nu_0$. The ordinary variance of $y$ is useless for real oscillators because their noise is not stationary: flicker and random-walk components make it grow with the length of the record. The **Allan variance** is the standard replacement:

$$
\sigma_y^2(\tau)=\tfrac12\left\langle\left(\bar y_{k+1}-\bar y_k\right)^2\right\rangle,\qquad
\bar y_k=\frac1\tau\int_{k\tau}^{(k+1)\tau}y(t)\,dt .
\tag{8.1}
$$

**Symbols**

- $y(t)$: fractional frequency deviation (dimensionless). The definition is used unchanged for any time series; for a gravimeter $y$ is $g$ and $\sigma_y$ has units of $\text{m s}^{-2}$.
- $\bar y_k$: average of $y$ over the $k$-th interval of length $\tau$; $\langle\cdot\rangle$: average over $k$.
- $\sigma_y(\tau)$: Allan deviation at averaging time $\tau$.

It is half the variogram, at lag $\tau$, of the series averaged over windows of length $\tau$. As a filter on the spectrum of $y$ it is a band-pass centred near $f=1/2\tau$, which is why it converges where the ordinary variance does not. On a log-log plot each noise type has its own slope:

| Noise in $y$ | Spectrum $S_y(f)$ | $\sigma_y(\tau)$ | Typical origin |
|---|---|---|---|
| white | constant | $\propto\tau^{-1/2}$ | projection noise, shot noise, vibration |
| flicker | $\propto1/f$ | constant (the "flicker floor") | electronics, slowly varying systematics |
| random walk | $\propto1/f^2$ | $\propto\tau^{+1/2}$ | temperature, ageing |
| linear drift at rate $d$ | — | $d\,\tau/\sqrt2$ | spring creep in a relative gravimeter |

The minimum of the curve tells how long averaging is worthwhile, and the level of the $\tau^{-1/2}$ segment gives the white-noise sensitivity. (The gravimetry literature quotes $\sigma_y(\tau)\sqrt\tau$ on that segment as the sensitivity "per root hertz", a convention followed in this module; the one-sided spectral density of the equivalent white noise is $2\sigma_y^2\tau$.) Script 04 checks all three power laws against closed forms.

For a clock limited by projection noise, (2.4) divided by $2\pi\nu_0$ gives

$$
\sigma_y(\tau)=\frac{1}{2\pi\nu_0\,T\,C}\sqrt{\frac{T_c}{N\,\tau}} .
\tag{8.2}
$$

**Symbols**

- $\nu_0$: clock transition frequency (Hz); $T$: Ramsey time (s); $C$: fringe contrast; $N$: atoms per cycle; $T_c$: cycle time (s).

The merit of a clock transition is its frequency. A caesium fountain ($\nu_0=9.19$ GHz, $T=0.5$ s, $N=10^6$, $T_c=1.5$ s) gives $4\times10^{-14}/\sqrt{\tau/\text{s}}$. A strontium optical lattice clock ($\nu_0=429$ THz, the same $T$, $T_c=1$ s, only $10^4$ atoms) gives $7\times10^{-18}/\sqrt{\tau/\text{s}}$, because $\nu_0$ is $4.7\times10^4$ times larger. In practice the interrogating laser is the limit: its frequency noise at multiples of $1/T_c$ is aliased by the dead time in each cycle (the Dick effect, the clock's version of Section 5.4), giving single-clock instabilities of $5\times10^{-17}$ to $10^{-16}$ at one second. Comparisons within one apparatus, where laser noise is common, do far better. Systematic uncertainties, as of 2025: $5.5\times10^{-19}$ for an aluminium-ion clock (Marshall et al. 2025) and $8\times10^{-19}$ for a strontium lattice clock (Aeppli et al. 2024). Caesium fountains, which define the SI second, are at about $10^{-16}$.

### 8.2 The gravitational redshift as a geodetic observable

Consider an emitter a height $\Delta h$ above a receiver in a uniform field $g$. By the equivalence principle this is the same as both accelerating upwards at $g$ in empty space. During the light's travel time $\Delta h/c$ the receiver gains a velocity $g\Delta h/c$ towards the emission point, so it sees a Doppler blueshift $g\Delta h/c^2$. The upper clock is seen to run fast. In a general weak field the same argument, applied along the path, gives

$$
\frac{\Delta\nu}{\nu}=\frac{\Delta W}{c^2}\simeq\frac{g\,\Delta h}{c^2}=1.09\times10^{-16}\ \text{per metre} .
\tag{8.3}
$$

**Symbols**

- $\Delta\nu/\nu$: fractional frequency difference, upper clock minus lower (dimensionless).
- $W$: geopotential, gravitational plus centrifugal, in the geodetic sign convention in which $W$ decreases upwards ($\text{m}^2\text{s}^{-2}$); $\Delta W=W_{\rm lower}-W_{\rm upper}$.
- $\Delta h$: height difference (m).

A fractional frequency of $10^{-18}$ corresponds to $\Delta W=0.090\ \text{m}^2\text{s}^{-2}$, or **0.92 cm of height**. The geoid, the equipotential $W=W_0$, is therefore the surface on which all clocks tick at the same rate, and international atomic time already depends on it: every contributing clock is corrected to the geoid, which at $10^{-18}$ requires its height to a centimetre.

*Chronometric levelling* turns this around (Bjerhammar 1985): compare two clocks through a frequency link and read off $\Delta W$. Its place among geodetic techniques is fixed by what each one measures.

| Technique | Observable | Error behaviour |
|---|---|---|
| Spirit levelling with gravity | $\Delta W$ as a path integral of $g\,dh$ | sub-millimetre per kilometre, but systematic errors accumulate to centimetres or decimetres across a continent; cannot cross oceans |
| GNSS plus a geoid model | geometric height minus geoid height | GNSS to about a centimetre; geoid model 1 to 3 cm at best, decimetres in mountains |
| Gravimetry | $\lvert\nabla W\rvert$ at a point | $\mu$Gal; sensitive to nearby mass |
| Clock comparison | $\Delta W$ between two points | independent of distance and of the path; set by clock uncertainty and the link |

A clock measures the potential and a gravimeter its gradient, and the two respond differently to mass and to height. For a point mass $M$ at distance $d$, $\delta g=GM/d^2$ and $\delta W=GM/d$. A mass of $2.4\times10^{9}$ kg at 4 km changes $g$ by $1\ \mu$Gal; a clock at $10^{-18}$ would need $5\times10^{12}$ kg at the same distance. But raising the instrument by 1 cm changes $g$ by $3\ \mu$Gal and the clock rate by $1.1\times10^{-18}$. Clocks are height meters, not mass meters: their geophysical use is in unifying height systems, in monitoring vertical motion, and at long wavelengths.

Experiments have followed the improvement of the clocks. Chou et al. (2010) saw the shift from raising an aluminium-ion clock by 33 cm (an expected $3.6\times10^{-17}$). Takano et al. (2016) measured the height difference between strontium clocks 15 km apart to 5 cm. Grotti et al. (2018) took a transportable strontium clock into the Modane tunnel, 1000 m higher than the reference in Turin. Takamoto et al. (2020) ran two transportable strontium clocks at the foot and at the 450 m level of the Tokyo Skytree and confirmed (8.3) to parts in $10^5$. McGrew et al. (2018) reached a level of agreement between two ytterbium clocks that corresponds to less than a centimetre. Bothwell et al. (2022) resolved the redshift across a single millimetre-sized cloud of strontium atoms.

Three limits on geodetic use, as of 2025. The link: stabilised optical fibre transfers frequency at $10^{-19}$ and better over 1000 km, but satellite microwave links are orders of magnitude worse, so clocks on different continents cannot yet be compared at $10^{-18}$. The clocks: transportable optical clocks operate at $10^{-17}$ to a few $10^{-18}$, laboratory clocks below $10^{-18}$. And the Earth itself: solid-Earth tides change the potential at a clock by a few parts in $10^{17}$ (script 04), which must be modelled like any other tidal correction.

## 9. Quantum-limited optomechanics

Section 4.3 treated a mirror read out by a single reflection. Placing the mirror in an optical cavity gives the standard model of cavity optomechanics. The cavity frequency depends on the mirror position, $\omega_c(x)\simeq\omega_c-G_cx$, so

$$
H=\hbar\omega_c\,a^\dagger a+\hbar\Omega_m\,b^\dagger b-\hbar g_0\,a^\dagger a\left(b+b^\dagger\right),\qquad
g_0=G_c\,x_{\rm zpf},\qquad x_{\rm zpf}=\sqrt{\frac{\hbar}{2m\Omega_m}} .
\tag{9.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $a$, $b$ | annihilation operators of the cavity field and of the mechanical mode | dimensionless |
| $\omega_c$, $\Omega_m$ | cavity and mechanical angular frequencies | rad/s |
| $G_c$ | frequency pull per displacement; $\omega_c/L_c$ for a Fabry–Pérot cavity of length $L_c$ | $\text{rad s}^{-1}\text{m}^{-1}$ |
| $g_0$ | single-photon optomechanical coupling rate | rad/s |
| $x_{\rm zpf}$, $m$ | zero-point amplitude and effective mass of the mechanical mode | m, kg |

The interaction is radiation pressure: the force $-\partial H/\partial x=\hbar G_ca^\dagger a$ is $\hbar\omega_c/L_c$ per photon, the momentum $2\hbar k$ delivered once per round trip $2L_c/c$. The same term makes the cavity field carry information about $x$. The cavity multiplies both the phase response and the back-action by the number of round trips, leaving the product in (4.6) and the SQL (4.7) unchanged. On top of the quantum noises the oscillator feels the thermal force of its own damping ([Module 14](../14-open-systems-decoherence/README.md), Section 7.1):

$$
S_F^{\rm th}=4k_BT\,m\,\Gamma_m,\qquad
\mathcal C_q=\frac{4g_0^2\,\bar n_c}{\kappa\,\Gamma_m\,\bar n_{\rm th}},\qquad \bar n_{\rm th}\simeq\frac{k_BT}{\hbar\Omega_m} .
\tag{9.2}
$$

**Symbols**

- $\Gamma_m=\Omega_m/Q$: mechanical damping rate (rad/s), $Q$ the quality factor; $T$: temperature (K).
- $\kappa$: cavity energy decay rate (rad/s); $\bar n_c$: mean number of photons in the cavity.
- $\bar n_{\rm th}$: thermal occupation of the mechanical mode; $\mathcal C_q$: quantum cooperativity (dimensionless), the ratio of back-action force noise to thermal force noise.

Quantum effects in the motion are observable when $\mathcal C_q\gtrsim1$. That condition was first met with micromechanical and nanomechanical resonators at millikelvin temperatures or with very high $Q$: cooling to the ground state (Teufel et al. 2011; Chan et al. 2011), radiation-pressure shot noise (Purdy et al. 2013), measurement below the SQL using correlations (Mason et al. 2019). LIGO is the same system at the other extreme of mass. Yu et al. (2020) measured quantum back-action on its 40 kg mirrors at room temperature, and Whittle et al. (2021) used feedback to bring the 10 kg effective oscillator formed by the four mirrors to an occupation of about 11 quanta.

For geophysical sensing the lesson is mostly negative, and it is worth stating with numbers. The SQL (4.7) for the acceleration of a 1 kg free mass at 1 Hz is $\sqrt{2\hbar\Omega^2/m}=9\times10^{-17}\ \text{m s}^{-2}/\sqrt{\text{Hz}}$, or $10^{-8}\ \mu$Gal/$\sqrt{\text{Hz}}$, seven orders of magnitude below the noise of a superconducting gravimeter. The thermal noise (9.2) of a 1 g test mass on a 10 Hz suspension with $Q=10^4$ at room temperature is $\sqrt{S_F^{\rm th}}/m=3\times10^{-10}\ \text{m s}^{-2}/\sqrt{\text{Hz}}$. Mechanical gravimeters and seismometers are limited by thermal noise, by drift of the spring and by the environment, never by the quantum noise of their readout. Quantum-limited optomechanics matters to geophysics indirectly: it supplies displacement readouts whose imprecision is negligible, and it is the reason a gravitational-wave detector is also the most sensitive seismometer-plus-gravimeter ever built in its band, sensitive enough that fluctuating Newtonian attraction from seismic density waves is one of its design noise sources.

## Worked examples

### Example 1. The noise budget of a field atom gravimeter

*Given.* A commercial absolute quantum gravimeter of the type described by Ménoret et al. (2018) uses $^{87}$Rb with $T=60$ ms and 1.85 shots per second ($T_c=0.54$ s). Its published sensitivity is $500\ \text{nm s}^{-2}/\sqrt{\text{Hz}}=50\ \mu\text{Gal}/\sqrt{\text{Hz}}$ at a quiet site. A field version of the instrument ran in the summit area of Mount Etna, in strong volcanic tremor (Antoni-Micollier et al. 2022); for that site assume a noise two to three times larger, 100 to 150 $\mu\text{Gal}/\sqrt{\text{Hz}}$, as an illustration (the measured figures are in the paper). Atom number and contrast are not needed for the conclusion; take $N=2\times10^5$ detected atoms and $C=0.4$ as plausible values. *Find* what limits the instrument and how long it must average.

*Scale factor.* $k_{\rm eff}T^2=1.611\times10^7\times(0.060)^2=5.80\times10^4$ rad per $\text{m s}^{-2}$, so $1\ \mu$Gal is 0.580 mrad and the total phase (5.4) is $5.7\times10^5$ rad.

*Projection noise.* By (5.5), $\sigma_\Phi=1/(C\sqrt N)=5.6$ mrad per shot, which is $9.6\ \mu$Gal per shot and $9.6\sqrt{0.54}=7.1\ \mu\text{Gal}/\sqrt{\text{Hz}}$.

*What the published figure implies.* $50\ \mu\text{Gal}/\sqrt{\text{Hz}}$ is $50/\sqrt{0.54}=68\ \mu$Gal per shot, or 39 mrad of phase noise: seven times the projection noise assumed above. If it were all white vibration, (5.8) would give $\sqrt{S_a}=\sigma_g^{\rm shot}\sqrt{3T}=6.8\times10^{-7}\times0.42=2.9\times10^{-7}\ \text{m s}^{-2}/\sqrt{\text{Hz}}$ for the residual motion of the mirror after correction by the classical accelerometer. The instrument is vibration-limited. Ten times more atoms, or 10 dB of spin squeezing, would change the total by about 1%.

*Averaging.* White noise averages as (5.5): $1\ \mu$Gal needs $(50)^2=2500$ s, 42 minutes, at the quiet site, and $(100)^2$ to $(150)^2$ s, 3 to 6 hours, at the assumed Etna noise level. The gravity changes recorded there were a few tens to a few hundreds of $\text{nm s}^{-2}$ (a few to tens of $\mu$Gal) developing over days to weeks, so they are well resolved, and because the instrument is absolute no drift model is needed to interpret them. Script 02 simulates this budget.

*What moved.* By Section 6.1, $10\ \mu$Gal at a station 4 km from a source $37^\circ$ off the vertical is $3\times10^{10}$ kg: the mass of a sphere of magma 280 m across, or of a change of gas fraction in a larger volume.

### Example 2. Finding a tunnel: gradiometer against gravimeter

*Given.* Stray et al. (2022) surveyed across a tunnel of $2\ \text{m}\times2\ \text{m}$ internal cross-section under a road with an atom gradiometer ($L=1$ m, $T=85$ ms, $^{87}$Rb), measuring every 0.5 m along an 8.5 m line. They report a noise of 466 E/$\sqrt{\text{Hz}}$, a statistical uncertainty of 20 E per point, a modelled peak signal of 150 E (17.5 mrad), and an inferred depth to the tunnel centre of $1.89^{+2.3}_{-0.59}$ m. *Estimate* the signal from first principles and compare with a spring gravimeter. Assumed here and not taken from the paper: soil density $1900\ \text{kg m}^{-3}$, lower atom cloud 0.5 m above the ground, and the concrete lining ignored.

*Model.* Outside a long horizontal body the field is that of a line mass $\lambda=\Delta\rho\,A$ on its axis. With $z$ the depth of the axis below the sensor and $x$ the horizontal offset,

$$
\delta g(x,z)=\frac{2G\lambda\,z}{x^2+z^2},\qquad
\frac{\partial\,\delta g}{\partial z}=\frac{2G\lambda\,(x^2-z^2)}{(x^2+z^2)^2} .
$$

**Symbols**

- $\lambda$: mass per unit length of the anomaly (kg/m), here $-1900\times4=-7600$ kg/m; $A$: cross-section ($\text{m}^2$); $\Delta\rho$: density contrast ($\text{kg m}^{-3}$).
- $\delta g$: vertical gravity anomaly ($\text{m s}^{-2}$); $x$, $z$: horizontal offset and depth of the axis relative to the sensor (m).

*Numbers.* Directly above, the lower cloud is at $z=1.9+0.5=2.4$ m and the upper at 3.4 m: $\delta g=2G\lambda/z=-42\ \mu$Gal and $-30\ \mu$Gal. The gradiometer measures the difference over its baseline, $12\ \mu$Gal per metre, or about 125 E, consistent with the 150 E modelled in the paper given the assumptions. By (5.9) the differential phase is $k_{\rm eff}\,\Delta g\,T^2=1.61\times10^7\times1.24\times10^{-7}\times(0.085)^2=14.5$ mrad (the paper's 150 E corresponds to 17.5 mrad). The gradient anomaly changes sign at $x=\pm z$, so it is about 5 m wide and the 0.5 m station spacing resolves it.

*Time per station.* Reaching 20 E at 466 E/$\sqrt{\text{Hz}}$ takes $(466/20)^2=540$ s, nine minutes, in line with the paper's statement that 20 E is reached within ten minutes. At the projection-noise limit of about 44 E/$\sqrt{\text{Hz}}$ estimated in the paper it would take 5 s.

*Comparison.* A $-42\ \mu$Gal anomaly is eight times the $5\ \mu$Gal reading precision of a spring gravimeter, so in terms of signal-to-noise per station the classical instrument does as well, and microgravity surveys do find such voids. The difference is in what limits each. The gravimeter reading is vibration-limited in a city, needs repeated returns to a base station to remove drift, and contains the regional field and the attraction of buildings. The gradiometer's vibration noise cancels between the two clouds; it has no drift; and a gradient falls off faster with distance, which suppresses distant masses. The demonstrated instrument is ten times above its projection-noise limit. The case for it rests on noise immunity and on the potential speed, not on a sensitivity that classical instruments lack.

### Example 3. A squeezing budget for LIGO

*Given.* Mirrors of 40 kg, arms of 3995 m. In the fourth observing run the detectors recorded 5.8 dB (Livingston) and 4.0 dB (Hanford) of squeezing near 1 kHz, a 15 to 18% gain in range (Ganapathy et al. 2023), and quantum noise up to 3 dB below the SQL between 35 and 75 Hz (Jia et al. 2024).

*The SQL.* From (4.7), $h_{\rm SQL}=1.83\times10^{-24}\ \text{Hz}^{-1/2}$ at 100 Hz and $3.7\times10^{-24}$ at 50 Hz. For one 40 kg mirror this is a displacement of $3.7\times10^{-21}\ \text{m}/\sqrt{\text{Hz}}$ at 100 Hz, a few millionths of a proton radius.

*What loss does.* By (3.6) the observed variance is $\eta e^{-2r}+1-\eta$. Observing 5.8 dB (variance 0.263) requires a total loss below 26% however strong the source. With 25% loss, injecting 10, 15 or 20 dB gives 4.9, 5.6 or 5.9 dB: beyond about 15 dB the squeezer no longer matters, and each percent of loss removed from the path between crystal and photodiode is worth more than a decibel at the source. The 4.0 dB at Hanford corresponds to a loss floor of at most 40%.

*What it buys.* 5.8 dB is a factor $10^{5.8/20}=1.95$ in amplitude where shot noise dominates. Range grew by less, 15 to 18%, because other noise sources contribute in the band where binary inspirals accumulate their signal. Volume, and so the detection rate, grows as the cube: 52 to 64%.

*Below the SQL.* With frequency-dependent squeezing (4.8) gives $S_x/S_x^{\rm SQL}=\tfrac12(1/\mathcal K+\mathcal K)V_{\rm eff}$, whose minimum, at $\Omega_{\rm SQL}$, is $V_{\rm eff}$. A quantum noise 3 dB below the SQL therefore means an effective squeezing of 3 dB surviving at 35 to 75 Hz, after the extra loss of the 300 m filter cavity. Two cautions. The statement concerns the quantum noise, inferred by subtracting classical noise from the total. And the filter cavity must match (4.9): for $\Omega_{\rm SQL}/2\pi=40$ Hz its half-linewidth is 28 Hz, its storage time 2.8 ms and its finesse about 8800 (script 03).

### Example 4. Clocks as levels

*Given.* Two strontium lattice clocks ($\nu_0=429.228$ THz), each with a white-noise instability of $1\times10^{-16}/\sqrt{\tau/\text{s}}$, connected by a fibre link whose noise is negligible.

*A tall tower.* For $\Delta h=450$ m, (8.3) gives $\Delta\nu/\nu=4.91\times10^{-14}$, a beat-note shift of 21.1 Hz. Takamoto et al. (2020) confirmed the prediction with a fractional uncertainty of $9.1\times10^{-5}$. That needs the two clocks to agree to $4.91\times10^{-14}\times9.1\times10^{-5}=4.5\times10^{-18}$, and the height difference to be known independently, by laser ranging and levelling with measured gravity, to 4 cm.

*One centimetre.* One centimetre is $1.09\times10^{-18}$. The difference of two clocks has $\sqrt2$ times the noise of one, so the averaging time is $\tau=2\,(10^{-16}/1.09\times10^{-18})^2=1.7\times10^4$ s, 4.7 hours. Clocks at $5\times10^{-17}/\sqrt\tau$ need 1.2 hours. This assumes the systematic uncertainty of each clock is below $10^{-18}$, which as of 2025 holds for a handful of laboratory clocks and for no transportable one.

*Tides.* The degree-2 tidal potential of the Moon is $GM_{\rm Moon}R_E^2/d^3=3.5\ \text{m}^2\text{s}^{-2}$ at the sub-lunar point and that of the Sun $1.6\ \text{m}^2\text{s}^{-2}$. On a deformable Earth the potential at a point fixed to the surface changes by the factor $1+k_2-h_2\approx0.69$ of this (the direct potential, plus that of the tidal bulge, minus the effect of being lifted through the Earth's own field). The peak-to-peak effect on one clock is up to $6\times10^{-17}$; between clocks a few hundred kilometres apart a fraction of that. A comparison at $10^{-18}$ must model the tides to a few percent, which geodesy does routinely.

*Use.* National height systems, each tied to its own tide gauge, differ by decimetres. Clocks at $10^{-18}$ connected by fibre would tie them together at the centimetre level, with an error that does not grow with distance. Script 04 simulates a day of such a comparison, including a 3 cm step.

### Example 5. From the rock magnetometer to the diamond microscope

*Given.* Three instruments: a superconducting rock magnetometer with a moment noise of $10^{-12}\ \text{A m}^2$; a scanning SQUID microscope with its sensor 150 $\mu$m from the sample; a QDM with 5 $\mu$m pixels, a sensitivity of 20 $\mu\text{T}\,\mu\text{m}/\sqrt{\text{Hz}}$ (Glenn et al. 2017) and its NV layer 10 $\mu$m from the sample. *Which* can measure a single ferromagnetic inclusion with a moment of $10^{-14}\ \text{A m}^2$?

*Bulk samples.* A standard $8\ \text{cm}^3$ specimen at the noise level of the rock magnetometer has a magnetisation of $10^{-12}/8\times10^{-6}=1.3\times10^{-7}\ \text{A m}^{-1}$. A limestone with a remanence of $10^{-5}\ \text{A m}^{-1}$ is measured with a signal-to-noise ratio near 80. The single inclusion is a hundred times below the noise.

*Field of a dipole.* On its axis a dipole $\mathbf m$ produces

$$
B=\frac{\mu_0\,m}{2\pi r^3} .
$$

**Symbols**

- $m$: magnetic moment ($\text{A m}^2$); $r$: distance from the dipole (m); $\mu_0=4\pi\times10^{-7}\ \text{T m A}^{-1}$.

At $r=150\ \mu$m the inclusion gives 0.6 nT; at $r=10\ \mu$m, $2\ \mu$T. The cube of the stand-off ratio is 3400.

*SQUID microscope.* 0.6 nT is far above the noise of a SQUID, so the inclusion is detected. But the map has a resolution of about the stand-off: two inclusions 50 $\mu$m apart, or an inclusion and a magnetised rim, are not separated.

*QDM.* The per-pixel noise is $20/5=4\ \mu\text{T}/\sqrt{\text{Hz}}$, many orders of magnitude worse than any SQUID. The $2\ \mu$T signal reaches a signal-to-noise ratio of one in 4 s and of 30 in an hour, in one pixel; in an hour the pixel noise is 67 nT, which at $10\ \mu$m is a moment of $3\times10^{-16}\ \text{A m}^2$. Fitting the dipole pattern over the dozen or so pixels it covers improves on this. In ODMR terms, $2\ \mu$T along an NV axis moves each resonance by 56 kHz, about a twentieth of a typical linewidth of 1 MHz, so the measurement consists of locating a line centre to a small fraction of its width with many photons, the same task as in every other sensor of this module.

*Conclusion.* Sensitivity to field and sensitivity to moment are different things. The QDM is a poor magnetometer placed extremely close, and for sources smaller than the stand-off of a SQUID microscope it wins on moment sensitivity and on resolution together.

## Applications

**Absolute quantum gravimeters in the field.** Atom gravimeters left the laboratory in the 2010s. The commercial instrument described by Ménoret et al. (2018) ran for a month on the Larzac plateau with a stability below $1\ \mu$Gal. A field version was installed in summer 2020 at the Pizzi Deneri observatory on Mount Etna, at 2800 m and 2.5 km from the active craters; the published record covers four months from August 2020, through episodes of strong volcanic tremor (Antoni-Micollier et al. 2022). Its gravity changes correlated with those of superconducting gravimeters 5 to 9 km away and were attributed to bulk mass redistribution of volcanic origin, not to local or instrumental effects. It was the first continuous record from an atom gravimeter on an active volcano. Wu et al. (2019) drove an atom gravimeter through the Berkeley Hills and surveyed a 7.6 km route with 400 m of relief to about 0.04 mGal, using the measured vertical gradient to estimate rock density.

**Ships and aircraft.** The ONERA cold-atom gravimeter, hybridised with classical accelerometers on a gyro-stabilised platform, measured absolute gravity at sea with errors below 1 mGal, better than the spring marine gravimeter on the same ship (Bidel et al. 2018). Flown across Iceland in 2017 it gave errors of 1.7 to 3.9 mGal (Bidel et al. 2020), and in a later campaign 0.6 to 1.3 mGal, comparable with the best classical airborne gravimeters (Bidel et al. 2023). Its advantage is the absence of drift, so that surveys need no ties to harbour or airport reference stations.

**Gradiometry and civil engineering.** The Birmingham gradiometer detected a tunnel under a road between two buildings (Stray et al. 2022; worked example 2).

**Fundamental measurements with the same instruments.** Atom interferometers have measured the Newtonian constant $G$ (Rosi et al. 2014), the fine-structure constant through the recoil velocity $\hbar k/m$ (Parker et al. 2018; Morel et al. 2020; [Module 21](../21-qed/README.md)), and tested the universality of free fall between rubidium isotopes at the $10^{-12}$ level (Asenbaum et al. 2020).

**Gravitational-wave detectors.** Squeezed light is in permanent use at LIGO, Virgo and GEO600 (Section 4.3; worked example 3). It is the clearest case of a non-classical state of light (squeezed vacuum, whose sideband photons are entangled in pairs) improving a working instrument.

**Magnetic field mapping.** The Swarm constellation's $^4$He scalar magnetometers provide the absolute reference for global field models. Caesium and potassium magnetometers are the standard sensors of airborne and drone surveys for mineral exploration, archaeology and unexploded ordnance. SQUID rock magnetometers underlie most of the palaeomagnetic record, including the magnetostratigraphy that calibrates the geological time scale. The quantum diamond microscope is in use for meteorites, zircons, speleothems and single-crystal palaeointensity.

**Time and height.** Optical clocks are expected to redefine the SI second; the roadmap endorsed by the General Conference on Weights and Measures in 2022 envisages a decision no earlier than 2030. At $10^{-18}$ the redefinition forces a geodetic question, since the frequency of a clock is defined only with its geopotential, and it offers geodesy a new observable (Section 8.2).

**Where the frontier is.** [Module 30](../30-frontiers/README.md) takes up the open problems: entanglement-enhanced sensors that beat the best classical ones in absolute terms, cold atoms in orbit, and long-baseline atom interferometers for gravitational waves and dark matter.

## Computational lab

All scripts are in `code/` and are run from the repository root, for example `.venv/bin/python modules/17-quantum-metrology-sensing/code/01_fisher_information_ramsey.py`. Each asserts its numerical results against the formulas of this module.

**`01_fisher_information_ramsey.py`** computes the classical Fisher information (1.3) of a Ramsey fringe, checks it against the definition (1.1) summed over the full binomial distribution of atom counts, confirms by Monte Carlo that a maximum-likelihood estimate reaches the Cramér–Rao bound (1.2), and evaluates the quantum Fisher information (1.6) of product, GHZ and one-axis-twisted states of 2 to 8 atoms with and without independent dephasing. It verifies $F_Q=N$ and $N^2$, the decay laws in (3.2) and (3.3), the bound (3.5) for every state built, and the formula (3.4).

![Fisher information for Ramsey interferometry with and without dephasing](figures/fisher_ramsey.png)

*(a)* With reduced visibility all the information is near mid-fringe. *(b)* Without noise the GHZ state has $F_Q=N^2$; with $\gamma T=0.2$ its information peaks near $N=5$ and then falls. *(c)* Frequency variance against Ramsey time: the two minima have the same height, $e$ in units of $2\gamma/N\tau$. *(d)* The optimised twisted state does better than both, and lies between $e$ and the bound 1; the horizontal lines are (3.4) for 10 and 20 dB of squeezing at large $N$. Try: replace independent dephasing by a phase common to all atoms (multiply element $x,y$ by $e^{-\gamma T(n_x-n_y)^2}$, with $n_x$ the number of ones) and watch the GHZ state do worse than the product state.

**`02_atom_gravimeter_noise.py`** verifies the phase (5.4), the weight function (5.6), the transfer function (5.7) and the white-noise variance (5.8), then simulates a day of a rubidium gravimeter with $T=60$ ms at 1.85 Hz: binomial detection noise, white vibration, a microseism and a tide. It reports 7.1 $\mu$Gal/$\sqrt{\text{Hz}}$ from projection noise alone and 44 $\mu$Gal/$\sqrt{\text{Hz}}$ in total.

![Fringes, vibration response, a day of data and the Allan deviation of an atom gravimeter](figures/atom_gravimeter.png)

*(a)* Fringes against chirp rate: the dark fringe common to all $T$ marks $\alpha_0=k_{\rm eff}g/2\pi$. *(b)* The transfer function: flat to $1/2T$, zeros at $n/T$. *(c)* Single shots scatter by 67 $\mu$Gal, ten-minute means follow the tide to 1.7 $\mu$Gal. *(d)* The Allan deviation falls as $\tau^{-1/2}$ to 1 $\mu$Gal in about half an hour; the excess at a few seconds is the microseism; with the tide left in, the curve turns up after a few minutes, which is how an unmodelled signal or a drift appears on such a plot. Try: record the "mirror acceleration" with a simulated seismometer of finite noise and subtract its prediction (5.6) shot by shot; raise the vibration until the phase noise exceeds 1 rad and see the mid-fringe estimator fail.

**`03_squeezing_spins_and_light.py`** evolves a coherent spin state under one-axis twisting with QuTiP and checks the mean spin and variances against (4.4), the shearing formula (4.3), the $N^{-2/3}$ scaling and the quantum Fisher information up to the GHZ point. It then checks (4.6) and (4.7) in SI units for a 1 g mirror, evaluates the quantum noise (4.8) of a free-mass position measurement for coherent, phase-squeezed and frequency-dependently squeezed light with loss, finds the best squeeze angle numerically from the covariance matrix of the squeezed vacuum (it is $\arctan\mathcal K$), and checks the filter-cavity rotation (4.9).

![One-axis twisting and squeezed-light readout of a free mass](figures/squeezing.png)

*(a)* $\xi^2$ against twist for $N=100$: a minimum of 12 dB. *(b)* Best squeezing against $N$. *(c)* $F_Q$ keeps rising after the squeezing is lost and reaches $N^2$ at $\mu=\pi$. *(d)* The Husimi function: a disc sheared into an ellipse, then wrapped around the sphere. *(e)* Fixed-angle squeezing slides the noise curve along the SQL; frequency-dependent squeezing goes below it; loss limits how far. *(f)* The rotation supplied by a detuned cavity matches $\arctan\mathcal K$. Try: add a round-trip loss to the filter cavity; rotate the twisted state and feed it to script 01.

**`04_clocks_allan_chronometric_levelling.py`** checks the Allan deviation (8.1) of white, flicker and random-walk frequency noise against closed forms, simulates projection-noise-limited Ramsey clocks to verify (8.2), evaluates the redshift (8.3) and the tidal potential (checked against the exact tide-generating potential), and reads a simulated comparison of two optical clocks as a height measurement.

![Allan deviations, projection-noise-limited clocks, and a clock comparison read as height](figures/clocks_allan.png)

*(a)* The three slopes. *(b)* Caesium fountain against strontium lattice clock at equal Ramsey time: four orders of magnitude from the frequency alone. *(c)* A 3 cm step: two-hour averages scatter by 1.5 cm, and the two half-day means recover the step as $3.2\pm0.9$ cm. *(d)* Height resolution against averaging time; the simulated pair follows the $\tau^{-1/2}$ line over the day, and the dashed curve shows where its flicker floor (0.4 cm for the pair) would take over, beyond about a day of averaging. Try: add the tidal potential difference between two sites; replace one clock by a transportable one with a $10^{-17}$ flicker floor.

## Common pitfalls

- **"Quantum sensor" does not mean "sensor that uses entanglement".** Atom gravimeters, optically pumped magnetometers, NV sensors and the best clocks use independent atoms. Their quantum features are discrete levels, coherent superposition and, for the gravimeter, single-particle interference. Entanglement-enhanced sensing in a deployed instrument means, as of 2025, squeezed light in gravitational-wave detectors.
- **The Heisenberg limit is not available for the asking.** With dephasing or loss at a fixed rate the scaling is $1/\sqrt N$ and the gain a constant (Section 3). A proposal quoting $1/N$ must say what the decoherence is and why it does not apply.
- **The standard quantum limit is two different things.** For phase estimation with $N$ particles it is $1/\sqrt N$ (Section 2). For continuous position measurement it is $2\hbar/m\Omega^2$ (Section 4.3). Neither is a fundamental bound; both can be beaten with correlations.
- **Sensitivity is not accuracy.** $\mu\text{Gal}/\sqrt{\text{Hz}}$ says how fast white noise averages down. Whether the average is right is the accuracy budget (Section 5.5), and whether it stays right is the drift. A superconducting gravimeter is the most sensitive and is not absolute; an atom gravimeter is less sensitive and is.
- **Per root hertz.** A figure quoted as "X per $\sqrt{\text{Hz}}$" may be an Allan deviation at one second or the square root of a one-sided spectral density; they differ by $\sqrt2$. Dead time also matters: a pulsed instrument's noise per root hertz is its single-shot noise times $\sqrt{T_c}$.
- **An atom gravimeter does not weigh atoms.** No atomic mass appears in (5.4), and the propagation phases cancel. The atoms are test masses that mark positions on an optical ruler.
- **Projection noise is rarely the limit of a gravimeter.** Vibration exceeds it by an order of magnitude or more unless the instrument is isolated, corrected or differential.
- **A scalar magnetometer measures a frequency; a SQUID measures a flux change.** The first is absolute and orientation-independent, the second is neither. A SQUID is a quantum interference device with thermal noise, not a quantum-noise-limited detector.
- **Field sensitivity and moment sensitivity are different figures of merit.** Stand-off enters as the cube (worked example 5).
- **A clock measures potential, not height and not gravity.** Converting to height needs $g$; comparing with a gravimeter needs a model of the mass distribution (Section 8.2).
- **The Cramér–Rao bound is local.** It does not solve the fringe-ambiguity problem, and it bounds only unbiased estimators.

## Summary

| Equation | Meaning |
|---|---|
| $F=\sum_x(\partial_\theta p)^2/p$; $\operatorname{Var}\hat\theta\ge1/\nu F$ (1.1), (1.2) | Fisher information and the Cramér–Rao bound |
| $F=NV^2\sin^2\phi/(1-V^2\cos^2\phi)$ (1.3) | information in a Ramsey fringe; work at mid-fringe |
| $F\le F_Q=\operatorname{Tr}\rho L^2$; $F_Q=4(\Delta G)^2$ for pure states (1.4), (1.5) | quantum Fisher information: the best over all measurements |
| $\delta\phi=1/\sqrt N$ (2.3); $\delta\omega=T^{-1}\sqrt{T_c/N\tau}$ (2.4) | standard quantum limit: projection noise of independent atoms |
| $F_Q\le N$ if separable; $F_Q\le N^2$ always (2.5), (2.6) | entanglement is necessary to beat the SQL; Heisenberg limit |
| $(\delta\omega)^2_{\min}=2e\gamma/N\tau$ for product and GHZ states (3.2), (3.3) | with dephasing, GHZ states gain nothing |
| $(\delta\omega)^2=(\xi^2+e^{2\gamma T}-1)/NT\tau\ge2\gamma/N\tau$ (3.4), (3.5) | squeezing gains at most a factor $e$ in variance |
| $V_{\rm out}=\eta V_{\rm in}+1-\eta$ (3.6) | loss mixes in vacuum; caps useful squeezing at $1-\eta$ |
| $\xi^2=N(\Delta J_\perp)^2/\lvert\langle\mathbf J\rangle\rvert^2$ (4.1); $\xi^2_{\min}\approx1.04\,N^{-2/3}$ | spin squeezing; best one-axis-twisting value |
| $S_x^{\rm imp}S_F^{\rm ba}=\hbar^2$; $S_x^{\rm SQL}=2\hbar/m\Omega^2$ (4.6), (4.7) | imprecision and back-action; SQL of a free mass |
| $S_x/S_x^{\rm SQL}=\tfrac12(V_2/\mathcal K+V_1\mathcal K)$ (4.8) | quantum noise with squeezed light; below the SQL with frequency-dependent angle |
| $\Delta\Phi=(k_{\rm eff}g-2\pi\alpha)T^2$ (5.4) | atom-gravimeter phase; null at $\alpha_0=k_{\rm eff}g/2\pi$ |
| $\sigma_g^{\rm shot}=1/C\sqrt Nk_{\rm eff}T^2$ (5.5) | projection-noise-limited gravity sensitivity |
| $\lvert H(\omega)\rvert=4\sin^2(\omega T/2)/\omega^2$; $\sigma_g^{\rm shot}=\sqrt{S_a/3T}$ (5.7), (5.8) | response to vibration |
| $\lvert\Delta\Phi_{\rm upper}-\Delta\Phi_{\rm lower}\rvert=k_{\rm eff}\Gamma_{zz}LT^2$ (5.9) | gradiometer; vibration is common-mode |
| $\delta B\simeq\gamma^{-1}\sqrt{2e/NT_2\tau}$ (7.1) | spin-projection limit of a precession magnetometer |
| $I=I_0\sin\delta$, $\dot\delta=2eV/\hbar$ (7.2); $\Phi_s=h/2e$ | Josephson relations; flux quantum |
| $H/h=DS_z^2+(\gamma_e/2\pi)\mathbf B\cdot\mathbf S$ (7.4) | NV-centre ground state |
| $\sigma_y^2(\tau)=\tfrac12\langle(\bar y_{k+1}-\bar y_k)^2\rangle$ (8.1) | Allan variance |
| $\sigma_y=(2\pi\nu_0TC)^{-1}\sqrt{T_c/N\tau}$ (8.2) | projection-noise-limited clock stability |
| $\Delta\nu/\nu=\Delta W/c^2=1.09\times10^{-16}$ per metre (8.3) | gravitational redshift: $10^{-18}$ is 0.92 cm |

## Further reading

**Estimation theory and quantum metrology**

- H. M. Wiseman and G. J. Milburn, *Quantum Measurement and Control* (Cambridge University Press, 2010), Chapter 2.
- S. L. Braunstein and C. M. Caves, "Statistical distance and the geometry of quantum states", Phys. Rev. Lett. **72**, 3439 (1994).
- V. Giovannetti, S. Lloyd and L. Maccone, "Advances in quantum metrology", Nature Photonics **5**, 222 (2011), arXiv:1102.2318.
- L. Pezzè, A. Smerzi, M. K. Oberthaler, R. Schmied and P. Treutlein, "Quantum metrology with nonclassical states of atomic ensembles", Rev. Mod. Phys. **90**, 035005 (2018), arXiv:1609.01609. The standard reference for Sections 2 to 4.1.
- C. L. Degen, F. Reinhard and P. Cappellaro, "Quantum sensing", Rev. Mod. Phys. **89**, 035002 (2017), arXiv:1611.02427.
- W. M. Itano et al., "Quantum projection noise: population fluctuations in two-level systems", Phys. Rev. A **47**, 3554 (1993).

**Noise and the loss of Heisenberg scaling**

- S. F. Huelga et al., "Improvement of frequency standards with quantum entanglement", Phys. Rev. Lett. **79**, 3865 (1997), arXiv:quant-ph/9707014.
- D. Ulam-Orgikh and M. Kitagawa, "Spin squeezing and decoherence limit in Ramsey spectroscopy", Phys. Rev. A **64**, 052106 (2001).
- B. M. Escher, R. L. de Matos Filho and L. Davidovich, "General framework for estimating the ultimate precision limit in noisy quantum-enhanced metrology", Nature Physics **7**, 406 (2011).
- R. Demkowicz-Dobrzański, J. Kołodyński and M. Guţă, "The elusive Heisenberg limit in quantum-enhanced metrology", Nature Communications **3**, 1063 (2012), arXiv:1201.3940.
- Y. Matsuzaki, S. C. Benjamin and J. Fitzsimons, Phys. Rev. A **84**, 012103 (2011); A. W. Chin, S. F. Huelga and M. B. Plenio, Phys. Rev. Lett. **109**, 233601 (2012).
- D. Leibfried et al., Science **304**, 1476 (2004); T. Monz et al., Phys. Rev. Lett. **106**, 130506 (2011).

**Squeezing**

- M. Kitagawa and M. Ueda, "Squeezed spin states", Phys. Rev. A **47**, 5138 (1993).
- D. J. Wineland et al., Phys. Rev. A **46**, R6797 (1992) and Phys. Rev. A **50**, 67 (1994).
- A. Sørensen, L.-M. Duan, J. I. Cirac and P. Zoller, Nature **409**, 63 (2001).
- C. Gross et al., Nature **464**, 1165 (2010); M. F. Riedel et al., Nature **464**, 1170 (2010); O. Hosten et al., Nature **529**, 505 (2016); K. C. Cox et al., Phys. Rev. Lett. **116**, 093602 (2016).
- E. Pedrozo-Peñafiel et al., Nature **588**, 414 (2020); J. M. Robinson et al., Nature Physics **20**, 208 (2024); G. P. Greve et al., Nature **610**, 472 (2022).
- C. M. Caves, "Quantum-mechanical noise in an interferometer", Phys. Rev. D **23**, 1693 (1981); L. Pezzé and A. Smerzi, "Mach–Zehnder interferometry at the Heisenberg limit with coherent and squeezed-vacuum light", Phys. Rev. Lett. **100**, 073601 (2008).
- H. J. Kimble, Y. Levin, A. B. Matsko, K. S. Thorne and S. P. Vyatchanin, "Conversion of conventional gravitational-wave interferometers into quantum nondemolition interferometers by modifying their input and/or output optics", Phys. Rev. D **65**, 022002 (2001), arXiv:gr-qc/0008026.
- M. Tse et al., Phys. Rev. Lett. **123**, 231107 (2019); D. Ganapathy et al., Phys. Rev. X **13**, 041021 (2023); W. Jia et al., Science **385**, 1318 (2024), arXiv:2404.14569.

**Atom interferometry and gravimetry**

- M. Kasevich and S. Chu, "Atomic interferometry using stimulated Raman transitions", Phys. Rev. Lett. **67**, 181 (1991).
- A. Peters, K. Y. Chung and S. Chu, Nature **400**, 849 (1999), and "High-precision gravity measurements using atom interferometry", Metrologia **38**, 25 (2001). The second is the best single account of a gravimeter and its systematics.
- G. M. Tino and M. A. Kasevich (eds.), *Atom Interferometry*, Proceedings of the International School of Physics "Enrico Fermi", Course 188 (IOS Press, 2014).
- P. Cheinet et al., "Measurement of the sensitivity function in a time-domain atomic interferometer", IEEE Trans. Instrum. Meas. **57**, 1141 (2008); J. Le Gouët et al., "Limits to the sensitivity of a low noise compact atomic gravimeter", Appl. Phys. B **92**, 133 (2008).
- A. Louchet-Chauvet et al., New J. Phys. **13**, 065025 (2011); R. Karcher et al., New J. Phys. **20**, 113041 (2018); Z.-K. Hu et al., Phys. Rev. A **88**, 043610 (2013); C. Freier et al., J. Phys.: Conf. Ser. **723**, 012050 (2016).
- R. Geiger, A. Landragin, S. Merlet and F. Pereira Dos Santos, "High-accuracy inertial measurements with cold-atom sensors", AVS Quantum Science **2**, 024702 (2020).
- K. Bongs et al., "Taking atom interferometric quantum sensors from the laboratory to real-world applications", Nature Reviews Physics **1**, 731 (2019).
- V. Ménoret et al., "Gravity measurements below $10^{-9}g$ with a transportable absolute quantum gravimeter", Scientific Reports **8**, 12300 (2018), arXiv:1809.04908.
- L. Antoni-Micollier et al., "Detecting volcano-related underground mass changes with a quantum gravimeter", Geophys. Res. Lett. **49**, e2022GL097814 (2022).
- B. Stray et al., "Quantum sensing for gravity cartography", Nature **602**, 590 (2022).
- X. Wu et al., "Gravity surveys using a mobile atom interferometer", Science Advances **5**, eaax0800 (2019).
- Y. Bidel et al., Nature Communications **9**, 627 (2018); J. Geodesy **94**, 20 (2020), arXiv:1910.06666; J. Geophys. Res. Solid Earth **128** (2023), arXiv:2210.07865.
- O. Carraz et al., "A spaceborne gravity gradiometer concept based on cold atom interferometers for measuring Earth's gravity field", Microgravity Sci. Technol. **26**, 139 (2014); T. Lévèque et al., "Gravity field mapping using laser-coupled quantum accelerometers in space", J. Geodesy **95**, 15 (2021); S. Abend et al., "Technology roadmap for cold-atoms based quantum inertial sensor in space", AVS Quantum Science **5**, 019201 (2023).
- G. Rosi et al., Nature **510**, 518 (2014); R. H. Parker et al., Science **360**, 191 (2018); L. Morel et al., Nature **588**, 61 (2020); P. Asenbaum et al., Phys. Rev. Lett. **125**, 191101 (2020).

**Classical gravimetry**

- T. M. Niebauer et al., "A new generation of absolute gravimeters", Metrologia **32**, 159 (1995).
- J. Hinderer, D. Crossley and R. J. Warburton, "Superconducting gravimetry", in *Treatise on Geophysics*, Vol. 3 (Elsevier).
- M. Van Camp et al., "Geophysics from terrestrial time-variable gravity measurements", Rev. Geophys. **55**, 938 (2017).

**Magnetometry**

- D. Budker and M. Romalis, "Optical magnetometry", Nature Physics **3**, 227 (2007).
- I. K. Kominis et al., Nature **422**, 596 (2003); H. B. Dang, A. C. Maloof and M. V. Romalis, Appl. Phys. Lett. **97**, 151110 (2010).
- J. Clarke and A. I. Braginski (eds.), *The SQUID Handbook* (Wiley-VCH, 2004 and 2006).
- W. S. Goree and M. Fuller, "Magnetometers using RF-driven SQUIDs and their applications in rock magnetism and paleomagnetism", Rev. Geophys. Space Phys. **14**, 591 (1976).
- R. Stolz et al., "Superconducting sensors and methods in geophysical applications", Supercond. Sci. Technol. **34**, 033001 (2021).
- J. F. Barry et al., "Sensitivity optimization for NV-diamond magnetometry", Rev. Mod. Phys. **92**, 015004 (2020); T. Wolf et al., Phys. Rev. X **5**, 041001 (2015).
- D. R. Glenn et al., "Micrometer-scale magnetic imaging of geological samples using a quantum diamond microscope", Geochem. Geophys. Geosyst. **18**, 3254 (2017), arXiv:1707.06714.
- R. R. Fu et al., "Solar nebula magnetic fields recorded in the Semarkona meteorite", Science **346**, 1089 (2014).

**Clocks and chronometric geodesy**

- A. D. Ludlow, M. M. Boyd, J. Ye, E. Peik and P. O. Schmidt, "Optical atomic clocks", Rev. Mod. Phys. **87**, 637 (2015).
- T. E. Mehlstäubler et al., "Atomic clocks for geodesy", Rep. Prog. Phys. **81**, 064401 (2018).
- D. W. Allan, "Statistics of atomic frequency standards", Proc. IEEE **54**, 221 (1966).
- A. Bjerhammar, "On a relativistic geodesy", Bull. Géod. **59**, 207 (1985).
- C. W. Chou et al., Science **329**, 1630 (2010); T. Takano et al., Nature Photonics **10**, 662 (2016); J. Grotti et al., Nature Physics **14**, 437 (2018); W. F. McGrew et al., Nature **564**, 87 (2018); M. Takamoto et al., Nature Photonics **14**, 411 (2020); T. Bothwell et al., Nature **602**, 420 (2022).
- A. Aeppli et al., "Clock with $8\times10^{-19}$ systematic uncertainty", Phys. Rev. Lett. **133**, 023401 (2024), arXiv:2403.10664; M. C. Marshall et al., "High-stability single-ion clock with $5.5\times10^{-19}$ systematic uncertainty", Phys. Rev. Lett. **135**, 033201 (2025), arXiv:2504.13071.

**Optomechanics**

- M. Aspelmeyer, T. J. Kippenberg and F. Marquardt, "Cavity optomechanics", Rev. Mod. Phys. **86**, 1391 (2014).
- J. D. Teufel et al., Nature **475**, 359 (2011); J. Chan et al., Nature **478**, 89 (2011); T. P. Purdy, R. W. Peterson and C. A. Regal, Science **339**, 801 (2013); D. Mason et al., Nature Physics **15**, 745 (2019).
- H. Yu et al., Nature **583**, 43 (2020); C. Whittle et al., Science **372**, 1333 (2021).
