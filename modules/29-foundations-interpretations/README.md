# Module 29: Foundations and interpretations

## Overview

Every module so far has used quantum mechanics as a recipe: evolve the state with the Schrödinger equation, and at a measurement compute probabilities with the Born rule and replace the state by the eigenstate of the outcome. The recipe has never failed a test. It is nevertheless not one consistent dynamical theory: it has two rules for how states change and does not say when the second applies. That gap is the **measurement problem**. This module states it precisely, says what decoherence ([Module 14](../14-open-systems-decoherence/README.md)) does and does not contribute, and presents the main ways of closing it, each in its strongest form and with its principal difficulty.

The subject is not only philosophy. Objective-collapse models are different physical theories, tested by some of the most sensitive measurements made: interference of 170 000-dalton metal clusters, force noise on the LISA Pathfinder test masses, X-ray counts in germanium under the Gran Sasso massif. The other approaches make the predictions of standard quantum mechanics but are constrained by theorems (Bell, Kochen–Specker, Pusey–Barrett–Rudolph, Leggett–Garg, Frauchiger–Renner, Local Friendliness), each of which constrains every interpretation at once. Newer frameworks and a look at what physicists actually believe close the module. Throughout, the text labels what is **theorem**, what is **experiment** (with a year), what is the majority **working attitude**, and what is **open**.

**Units.** Modules 18–30 normally use natural units. This module is non-relativistic laboratory physics and departs from that convention: SI units with $\hbar$ explicit, as in modules 00–17. Operator hats are omitted.

**Prerequisites.** [Module 02](../02-formalism/README.md) (postulates), [Module 13](../13-density-matrices-entanglement/README.md) (density matrices, Bell's theorem), [Module 14](../14-open-systems-decoherence/README.md) (decoherence, Lindblad equation), [Module 15](../15-entanglement-theory/README.md) (Kochen–Specker theorem). [Module 17](../17-quantum-metrology-sensing/README.md) helps with Section 8.

**Learning objectives.** After this module you should be able to:

- state the measurement problem as three inconsistent claims and say which one each interpretation gives up;
- derive the de Broglie–Bohm guidance equation, prove equivariance and compute trajectories;
- derive CSL decoherence and heating rates for a real body, and turn an experimental noise floor into a bound on collapse parameters;
- prove the PBR theorem with its noise-robust form, and evaluate the Leggett–Garg inequality for a driven, dephased qubit;
- reproduce the Frauchiger–Renner contradiction, state the Local Friendliness assumptions, and test correlations against the Local Friendliness and Bell-local sets by linear programming;
- read a new macroscopic-superposition or collapse-bound paper and say what it does and does not rule out.

## Bridge from wave physics

**Bohmian trajectories are streamlines of a flux, not rays.** In a seismic wavefield the streamlines of the time-averaged energy flux coincide with rays at high frequency but curve and bunch near caustics and in interference patterns. The de Broglie–Bohm velocity is exactly the streamline velocity of the quantum probability current, and its Hamilton–Jacobi form is the eikonal equation plus the finite-frequency correction (the "quantum potential") that ray theory drops (Section 4). The mathematics is the same; the difference is that Bohm's particle actually moves along one streamline, a physical claim rather than a visualisation.

**Decoherence resembles loss of coherence in a random medium, but only partly.** A coda wave loses coherence with the direct wave when you average over realisations of the heterogeneity, an average over something you do not know; each realisation still has a definite wavefield. Decoherence produces a density matrix of the same diagonal form with no ignorance about the global state: the coherence has moved into correlations with the environment. That difference, an *improper* against a *proper* mixture (Section 1.3), is why decoherence alone does not solve the measurement problem.

**Collapse tests are noise-floor measurements.** CSL predicts a white force noise on every massive body. Bounding it is the exercise you perform on a seismometer or gravimeter: measure a spectral density in $\text{m}\,\text{s}^{-2}\,\text{Hz}^{-1/2}$, account for what you understand, and bound the rest (Worked example 2).

**Where the map fails.** A seismometer gives a continuous signal proportional to the field. A quantum detector gives one click in one place, with probability set by the intensity, after which the rest of the wave no longer matters. No classical field theory needs a rule for that, and that rule is the subject of this module.

## 1. The measurement problem

### 1.1 Two rules of change

Isolated systems evolve unitarily, $\lvert\psi(t)\rangle = U(t)\lvert\psi(0)\rangle$: linear, deterministic, reversible. On measurement of $A = \sum_ka_kP_k$, outcome $a_k$ occurs with probability $\langle\psi\vert P_k\vert\psi\rangle$ and the state becomes $P_k\lvert\psi\rangle/\lVert P_k\lvert\psi\rangle\rVert$: stochastic, nonlinear, irreversible. Nothing in the formalism says which processes are "measurements". Treat the apparatus $M$ as a quantum system with ready state $\lvert m_0\rangle$. A good measurement of system $S$ leaves eigenstates undisturbed and moves the pointer:

$$
U\big(\lvert s_k\rangle\otimes\lvert m_0\rangle\big) = \lvert s_k\rangle\otimes\lvert m_k\rangle, \qquad \langle m_j\vert m_k\rangle = \delta_{jk} .
\tag{1.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\lvert s_k\rangle$ | eigenstates of the measured observable of $S$ | dimensionless |
| $\lvert m_0\rangle$, $\lvert m_k\rangle$ | apparatus ready state and pointer state reading "$k$" | dimensionless |
| $U$ | unitary system–apparatus interaction | dimensionless |

(von Neumann 1932, ch. VI). Linearity then fixes the fate of a superposition:

$$
U\Big(\sum_k c_k\lvert s_k\rangle\otimes\lvert m_0\rangle\Big) = \sum_k c_k\,\lvert s_k\rangle\otimes\lvert m_k\rangle .
\tag{1.2}
$$

- $c_k$: complex amplitudes, $\sum_k\lvert c_k\rvert^2 = 1$ (dimensionless).

The right side is not a state with any particular reading, and adding the room and the experimenter to $M$ only lengthens the chain. Yet experiments have outcomes.

### 1.2 Maudlin's trilemma

Maudlin (1995) showed that three claims are jointly inconsistent:

- **(A)** The wave function is *complete*: it specifies all physical properties of the system.
- **(B)** The wave function *always evolves linearly*.
- **(C)** Measurements *have determinate outcomes*.

(A) and (B) give (1.2), in which the pointer has no definite position, contradicting (C). The approaches sort by which claim they deny:

| Denies | Approach | What changes |
|---|---|---|
| (A) | de Broglie–Bohm (Section 4) | extra variables, particle positions, carry the outcome |
| (B) | GRW, CSL, Diósi–Penrose (Section 5) | modified stochastic dynamics |
| (C) | Everett (Section 3) | nothing; all outcomes occur, each in its branch |
| the framing | Copenhagen-type, QBism, relational QM (Section 2); consistent histories (Section 6) | the state is not a complete description of physical properties in the sense (A) assumes |

Whether the last row solves the problem or declines it is itself disputed. Maudlin also separates the problem of *outcomes* from the problem of *statistics* (why Born weights?) and of *effect* (why does the post-measurement state behave as if collapsed?).

### 1.3 What decoherence settles and what it leaves

The apparatus couples to an environment $E$, so the final state is $\sum_kc_k\lvert s_k\rangle\lvert m_k\rangle\lvert e_k\rangle$ with $\langle e_j\vert e_k\rangle\to0$ extremely fast. For a 10 μm dust grain in air, coherence between positions 1 μm apart dies at the rate at which air molecules strike it, about $4\times10^{18}\ \text{s}^{-1}$ (Module 14, Section 6.2). The reduced state is

$$
\rho_{SM} = \operatorname{Tr}_E\lvert\Psi\rangle\langle\Psi\rvert = \sum_k\lvert c_k\rvert^2\,\lvert s_km_k\rangle\langle s_km_k\rvert + \sum_{j\neq k}c_jc_k^*\,\langle e_k\vert e_j\rangle\,\lvert s_jm_j\rangle\langle s_km_k\rvert .
\tag{1.3}
$$

- $\lvert e_k\rangle$: environment state correlated with reading $k$; $\rho_{SM}$: reduced density operator of system plus apparatus (both dimensionless).

*Settled* (established and measured; Module 14, Applications): interference between pointer readings is unobservable in practice; the pointer basis is selected by stability under the environmental coupling (einselection); and every measurement on $S+M$ gives the statistics of a classical mixture with weights $\lvert c_k\rvert^2$.

*Left open:* (i) **outcomes**: $\rho_{SM}$ is an **improper mixture**, obtained by tracing an entangled global state, not a **proper mixture** describing ignorance of which term is actual; no measurement on $S+M$ tells them apart, but one on $S+M+E$ could in principle. Decoherence turns "and" into something that behaves locally like "or"; it does not make one alternative actual. (ii) **The Born rule**: the partial trace and the reading of $\lvert c_k\rvert^2$ as probabilities presuppose it. Decoherence is therefore an ingredient of every modern interpretation and a complete solution in none. The working physicist's "decoherence solves it" is accurate about (1.3) and silent about (i).

### 1.4 Wigner's friend

Wigner (1961) asked what a quantum description of an observer implies. His friend measures a spin $(\lvert\uparrow\rangle+\lvert\downarrow\rangle)/\sqrt2$ in a sealed lab and sees a result. Wigner, outside, assigns the lab $(\lvert\uparrow\rangle\lvert F_\uparrow\rangle+\lvert\downarrow\rangle\lvert F_\downarrow\rangle)/\sqrt2$. Measuring the projector onto this state gives "yes" with probability 1; if the friend's measurement had collapsed the state, with probability $1/2$ (script 04). A powerful enough superobserver can tell the descriptions apart. This scenario is the seed of Sections 7.5 and 7.6.

## 2. Copenhagen-type and agent-centred views

### 2.1 Copenhagen and the movable cut

"Copenhagen" labels, after the fact, differing views of Bohr, Heisenberg, Born, Pauli and von Neumann. The core, in its strongest form: physics communicates unambiguously about experiments, whose arrangement and records must be described classically; the quantum state is a tool for predicting the statistics of records, not a picture of an object. Bohr's **complementarity** adds that arrangements defining one set of quantities (path) exclude those defining another (interference). Von Neumann showed that the predictions do not depend on where the quantum–classical "cut" is placed. Applying (1.1) and then measuring the pointer projector on (1.2) gives

$$
\Big\lVert\big(\mathbb 1\otimes\lvert m_k\rangle\langle m_k\rvert\big)\sum_jc_j\lvert s_j\rangle\lvert m_j\rangle\Big\rVert^2 = \lvert c_k\rvert^2 ,
\tag{2.1}
$$

the same probability as measuring $S$ directly, with the same conditional state $\lvert s_k\rangle$; moving the cut to the eye or the notebook repeats the calculation. Neo-Copenhagen variants keep this core: Zeilinger and Brukner derive quantum features from an elementary system carrying one bit; Healey's pragmatism reads states as prescriptions for credences about non-quantum magnitudes.

**Principal difficulty.** The cut is movable but must be somewhere, and the theory says nothing about where. If apparatuses are made of atoms, their classical description is an approximation whose status needs explaining. This was Bell's central complaint in the essays collected in *Speakable and Unspeakable in Quantum Mechanics*: "measurement" appears in the axioms of a theory meant to describe the apparatus too. Decoherence removes the practical vagueness, not the conceptual question.

### 2.2 QBism

QBism (Fuchs, Mermin and Schack 2014) makes the state an agent's personal degrees of belief about the consequences of the agent's own actions, and the Born rule a normative constraint on how such beliefs hang together, like the coherence rules that keep a gambler from accepting a sure loss. Outcomes are experiences of the acting agent; collapse is Bayesian updating; there is no measurement problem, and no nonlocality, because Alice's update concerns her expectations, not Bob's particle.

The "normative" claim has a concrete form. Let $\{\Pi_i\}_{i=1}^{d^2}$ be rank-one projectors forming a symmetric informationally complete set (SIC), $\operatorname{Tr}(\Pi_i\Pi_j) = (d\delta_{ij}+1)/(d+1)$. The POVM $\{\Pi_i/d\}$ has outcome probabilities $p(i) = \operatorname{Tr}(\rho\Pi_i)/d$ that fix the state, $\rho = \sum_i[(d+1)p(i)-1/d]\Pi_i$. For another measurement $\{D_j\}$ write $r(j\vert i) = \operatorname{Tr}(\Pi_iD_j)$, the probability of $D_j$ had the SIC been measured first with outcome $i$. Substituting into $q(j) = \operatorname{Tr}(\rho D_j)$:

$$
q(j) = \sum_{i=1}^{d^2}\Big[(d+1)\,p(i)-\frac1d\Big]\,r(j\vert i) .
\tag{2.2}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $d$ | Hilbert-space dimension | dimensionless |
| $\Pi_i$ | SIC projectors | dimensionless |
| $p(i)$ | probability of SIC outcome $i$ | dimensionless |
| $D_j$, $r(j\vert i)$ | POVM elements of the actual measurement; probability of $D_j$ given SIC outcome $i$ | dimensionless |
| $q(j)$ | probability of $D_j$ when no SIC measurement is made | dimensionless |

Had the SIC actually been measured, the law of total probability would give $\sum_ip(i)r(j\vert i)$. Quantum theory replaces it by the fixed affine deformation (2.2), checked in script 04. For a QBist, (2.2) is the empirical content of quantum theory beyond probability theory.

**Principal difficulty.** It explains why agents should bet as they do but, critics say, not why the world rewards those bets; and treating other people's outcomes as, for me, only my experiences of their reports is hard for many to accept.

### 2.3 Relational quantum mechanics

Rovelli (1996) keeps the formalism and denies that states or outcomes are absolute. A variable of $S$ takes a value relative to a system $O$ that interacts with it; relative to a third system $W$, $S$ and $O$ are in the entangled state (1.2). Wigner and his friend do not disagree; they describe different relations, as observers in different frames assign different velocities. A 2022 addition (Adlam and Rovelli) postulates "cross-perspective links": when $W$ measures $O$'s record, the result matches the value $S$ had relative to $O$.

**Principal difficulty.** Without that postulate it is unclear how relative facts form a shared world; with it, critics argue, facts checkable by everybody are no longer merely relative. Which interactions count as measurements remains open.

## 3. Everett

Everett (1957) denied (C). The universal wave function is complete and always evolves unitarily; (1.2) is the final state, and each term is a world in which the pointer reads $k$ and the observer, part of $M$, saw $k$. The modern version (Deutsch, Saunders, Wallace; Wallace's *The Emergent Multiverse*, 2012) uses decoherence to define branches: components of the universal state that are dynamically autonomous because their environment records are orthogonal, as in (1.3). Branches are emergent and approximate, like quasiparticles, with no exact count. The theory adds nothing to the formalism, keeps the locality of unitary field theory, and evades Bell's theorem because Bell assumes one outcome per measurement (Module 13, Section 5.3).

**The probability problem.** If every outcome occurs, what is uncertain (the *incoherence* problem), and why are weights $\lvert c_k\rvert^2$ rather than, say, equal per branch (the *quantitative* problem)? Zurek's **envariance** (2005) argues as follows. In $(\lvert 0\rangle\lvert e_0\rangle+\lvert 1\rangle\lvert e_1\rangle)/\sqrt2$, swapping $\lvert 0\rangle\leftrightarrow\lvert 1\rangle$ on $S$ is undone by swapping the environment states, which does not touch $S$; so nothing about $S$ changed and $p_0 = p_1$. For unequal amplitudes, fine-grain the environment into equal-amplitude branches:

$$
\sqrt{\tfrac{m}{N}}\,\lvert 0\rangle\lvert e_0\rangle+\sqrt{\tfrac{N-m}{N}}\,\lvert 1\rangle\lvert e_1\rangle
= \frac{1}{\sqrt N}\Big(\sum_{j=1}^{m}\lvert 0\rangle\lvert \epsilon_j\rangle+\sum_{j=m+1}^{N}\lvert 1\rangle\lvert\epsilon_j\rangle\Big)
\ \Rightarrow\ p_0 = \frac mN = \lvert c_0\rvert^2 .
\tag{3.1}
$$

- $m\le N$: integers; $\lvert\epsilon_j\rangle$: orthonormal fine-grained environment states, $\lvert e_0\rangle = m^{-1/2}\sum_{j\le m}\lvert\epsilon_j\rangle$ and similarly for $\lvert e_1\rangle$ (dimensionless).

The $N$ sub-branches are equiprobable by symmetry; continuity covers irrational weights. Deutsch (1999) and Wallace (2012) derive the same weights as the only ones a rational agent who knows the world branches can use in decisions, and Sebens and Carroll (2018) from self-locating uncertainty after branching.

**Principal difficulty.** Critics (Kent, Maudlin, Albert) argue that each derivation assumes something equivalent to its conclusion, for instance that equal amplitudes mean equal probability. There is also the question of how three-dimensional objects and experiences are to be read off a vector in Hilbert space; Everettians reply that every interpretation owes such an account, and theirs uses only physics already in hand.

## 4. de Broglie–Bohm theory

### 4.1 Guidance and equivariance

de Broglie (1927) and Bohm (1952) denied (A). $N$ particles have actual positions $\mathbf X_k$ at all times; the wave function always obeys the Schrödinger equation, and the positions move according to

$$
\frac{d\mathbf X_k}{dt} = \frac{\hbar}{m_k}\,\operatorname{Im}\frac{\nabla_k\psi}{\psi}\bigg\vert_{(\mathbf X_1,\dots,\mathbf X_N,\,t)} .
\tag{4.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\mathbf X_k(t)$ | actual position of particle $k$ | m |
| $m_k$ | mass of particle $k$ | kg |
| $\psi(\mathbf x_1,\dots,\mathbf x_N,t)$ | wave function on configuration space | $\text{m}^{-3N/2}$ |
| $\nabla_k$ | gradient with respect to $\mathbf x_k$ | $\text{m}^{-1}$ |

Write $\psi = Re^{iS/\hbar}$ with $R\ge0$, $S$ real. The imaginary and real parts of the Schrödinger equation are

$$
\frac{\partial R^2}{\partial t}+\sum_k\nabla_k\cdot\Big(R^2\,\frac{\nabla_kS}{m_k}\Big) = 0 ,
\tag{4.2}
$$

$$
\frac{\partial S}{\partial t}+\sum_k\frac{\lvert\nabla_kS\rvert^2}{2m_k}+V+Q = 0,\qquad Q = -\sum_k\frac{\hbar^2}{2m_k}\frac{\nabla_k^2R}{R} .
\tag{4.3}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $R$, $S$ | amplitude, and phase times $\hbar$, of $\psi$ | $\text{m}^{-3N/2}$; J s |
| $V$ | potential energy | J |
| $Q$ | "quantum potential" | J |

Equation (4.2) is a continuity equation for $\lvert\psi\rvert^2$ with velocity $\nabla_kS/m_k = (\hbar/m_k)\operatorname{Im}(\nabla_k\psi/\psi)$, which is (4.1). Equation (4.3) is the classical Hamilton–Jacobi equation plus $Q$; for a stationary state it reads $\lvert\nabla S_0\rvert^2 = 2m(E-V)+\hbar^2\nabla^2R/R$, the eikonal equation with the finite-frequency term that ray theory drops ([Module 07](../07-approximation-methods/README.md)). Where $Q$ is negligible trajectories are rays; in interference and tunnelling they are not.

**Equivariance.** If positions are distributed as $\rho = \lvert\psi\rvert^2$ at one time, they stay so. Positions moving with velocity $\mathbf v$ obey $\partial_t\rho+\nabla\cdot(\rho\mathbf v) = 0$; by (4.2) $\lvert\psi\rvert^2$ obeys the same linear transport equation with the same $\mathbf v$; equal initial data and uniqueness give $\rho = \lvert\psi\rvert^2$ for all time. With the **quantum equilibrium hypothesis** (positions start $\lvert\psi\rvert^2$-distributed), the theory reproduces every quantum prediction, since every measurement ends in a position: of a pointer, a spot, a charge in a pixel. Dürr, Goldstein and Zanghì (1992) argue that equilibrium is typical, as thermal equilibrium is; Valentini argues that non-equilibrium might survive in relic fields, which would be a testable departure. Script 01 confirms equivariance for a C$_{60}$ double slit: trajectories started at the quantiles of $\lvert\psi(x,0)\rvert^2$ remain at the same quantiles of $\lvert\psi(x,t)\rvert^2$ to $4\times10^{-5}$.

### 4.2 Measurement, spin and nonlocality

After a measurement (1.1) the wave function (1.2) consists of packets separated in the pointer's configuration space. The actual configuration is in one of them, packet $k$ with probability $\lvert c_k\rvert^2$, and only that packet affects the motion; the others are "empty", and once decoherence has spread the separation into the environment they will never overlap it again. Textbook collapse is thus a theorem about the *conditional* wave function, not a law.

Spin is not a possessed property. A Stern–Gerlach outcome is where the particle ends up, which depends on its initial position and on the apparatus, so measuring "the same" observable with different arrangements can give different results: the theory is **contextual**, as Kochen–Specker requires (Section 7.2). For a spinor wave function $\Psi$, or a wave function carrying any internal or environmental degrees of freedom,

$$
\frac{d\mathbf X}{dt} = \frac{\hbar}{m}\,\frac{\operatorname{Im}\big(\Psi^\dagger\nabla\Psi\big)}{\Psi^\dagger\Psi}\bigg\vert_{\mathbf X} ,
\tag{4.4}
$$

- $\Psi(\mathbf x,t)$: multi-component wave function, $\Psi^\dagger\Psi$ summing over the internal components ($\text{m}^{-3/2}$).

Script 01 uses (4.4) with a which-way marker: with orthogonal markers on the two slit amplitudes the cross terms drop out of numerator and denominator, the density loses its fringes, and the trajectories spread smoothly.

For entangled particles $\nabla_1\psi/\psi$ at $(\mathbf X_1,\mathbf X_2)$ depends on $\mathbf X_2$: particle 1's velocity depends on where particle 2 is *now* and on what acts on it now. The theory is explicitly nonlocal, as Bell's theorem demands of any single-outcome theory with free settings; Bell found his theorem by asking whether Bohm's nonlocality was avoidable. Quantum equilibrium hides the positions exactly enough to prevent signalling.

**Principal difficulty.** "Now" in (4.1) needs a preferred foliation of spacetime: predictions are Lorentz invariant in equilibrium, the dynamics is not. Extensions to quantum field theory exist but none is as natural as the non-relativistic theory. Everettians object that the wave function does all the work (Deutsch described pilot-wave theories as many-worlds theories in denial, since the empty packets evolve exactly as the occupied one). In which-way experiments the Bohmian particle can trigger the detector on the *other* path ("surreal trajectories", Englert, Scully, Süssmann and Walther 1992); defenders reply that the theory explains the detector's response fully. Average photon trajectories reconstructed by weak measurement (Kocsis et al. 2011, *Science* 332, 1170) reproduce the Bohmian velocity field of the photon's transverse current; that shows the field is measurable as a weak value, not that particles follow it.

## 5. Objective collapse

Collapse models deny (B): a stochastic, nonlinear modification of the Schrödinger equation, negligible for microscopic systems and rapid for macroscopic ones. They are different theories with two free parameters, tested in Section 8.

### 5.1 GRW

Ghirardi, Rimini and Weber (1986): each particle $i$, at random times with Poisson rate $\lambda$, suffers a "hit",

$$
\psi\ \to\ \frac{L^{(i)}_{\mathbf x}\psi}{\lVert L^{(i)}_{\mathbf x}\psi\rVert},\qquad
L^{(i)}_{\mathbf x} = (\pi r_C^2)^{-3/4}\exp\!\Big[-\frac{(\mathbf q_i-\mathbf x)^2}{2r_C^2}\Big],\qquad
\text{prob. density of }\mathbf x = \lVert L^{(i)}_{\mathbf x}\psi\rVert^2 .
\tag{5.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\lambda$ | hit rate per particle (per nucleon in the mass-proportional version) | $\text{s}^{-1}$ |
| $r_C$ | localisation length | m |
| $\mathbf q_i$ | position operator of particle $i$ | m |
| $\mathbf x$ | random centre of the hit | m |
| $L^{(i)}_{\mathbf x}$ | localisation operator, $\int d^3x\,L_{\mathbf x}^{(i)2} = \mathbb 1$ | $\text{m}^{-3/2}$ |

The distribution of $\mathbf x$ is the Born rule smeared over $r_C$, which is how hits produce Born statistics. GRW chose $\lambda = 10^{-16}\ \text{s}^{-1}$, $r_C = 10^{-7}$ m. Averaging over hits, the product of the two Gaussians integrated over $\mathbf x$ gives $e^{-(\mathbf q-\mathbf q')^2/4r_C^2}$, so for one particle

$$
\frac{\partial\rho(\mathbf q,\mathbf q')}{\partial t} = -\frac{i}{\hbar}\langle\mathbf q\vert[H,\rho]\vert\mathbf q'\rangle-\lambda\Big[1-e^{-(\mathbf q-\mathbf q')^2/4r_C^2}\Big]\rho(\mathbf q,\mathbf q') .
\tag{5.2}
$$

**Amplification.** A nucleon is hit once in $10^{16}$ s ($3\times10^8$ years). A rigid body of $N$ nucleons in two places more than $r_C$ apart decoheres whenever any nucleon is hit, at rate $N\lambda$: a 1 g pointer ($N = 6.0\times10^{23}$) collapses in 17 ns. One rule, with no mention of measurement, protects microscopic superpositions and destroys macroscopic ones.

### 5.2 CSL

**Continuous spontaneous localisation** (Pearle 1989; Ghirardi, Pearle and Rimini 1990) replaces hits, which do not respect particle identity, by a continuous coupling of the smeared mass density to a universal white noise. For a single collapse operator $A$ the structure is the stochastic equation $d\lvert\psi\rangle = [-\tfrac{i}{\hbar}H\,dt+\sqrt{\kappa}(A-\langle A\rangle)dW_t-\tfrac{\kappa}{2}(A-\langle A\rangle)^2dt]\lvert\psi\rangle$ ($\kappa$ a rate, $dW_t$ a Wiener increment with $\langle dW_t^2\rangle = dt$), which preserves the norm, drives the state to an eigenstate of $A$ with Born probabilities, and averages to $\dot\rho = -\tfrac{i}{\hbar}[H,\rho]-\tfrac{\kappa}{2}[A,[A,\rho]]$. CSL uses the mass density at every point:

$$
\frac{d\rho}{dt} = -\frac{i}{\hbar}[H,\rho]-\frac{\lambda\,(4\pi r_C^2)^{3/2}}{2m_0^2}\int d^3x\,\big[\mu(\mathbf x),[\mu(\mathbf x),\rho]\big],\qquad
\mu(\mathbf x) = \sum_jm_j\,\frac{e^{-(\mathbf x-\mathbf q_j)^2/2r_C^2}}{(2\pi r_C^2)^{3/2}} .
\tag{5.3}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\mu(\mathbf x)$ | mass-density operator smeared over $r_C$ | $\text{kg}\,\text{m}^{-3}$ |
| $m_j$ | mass of particle $j$ | kg |
| $m_0$ | reference mass, $1\ \text{u} = 1.6605\times10^{-27}$ kg | kg |
| $\lambda$ | collapse rate for one particle of mass $m_0$ | $\text{s}^{-1}$ |

The normalisation makes one nucleon lose coherence over large distances at rate $\lambda$, as in GRW. The master equation is *linear* in $\rho$, which is essential: any dynamics whose ensemble average is nonlinear in $\rho$ permits superluminal signalling with entangled pairs (Gisin 1990).

**Rigid-body decoherence.** For a body of mass density $\varrho_m$ in two positions differing by $\Delta\mathbf x$, (5.3) and Parseval's theorem give $\partial_t\rho_{12} = -\Gamma\rho_{12}$ with

$$
\Gamma(\Delta\mathbf x) = \frac{\lambda\,(4\pi)^{3/2}r_C^3}{m_0^2}\int\frac{d^3k}{(2\pi)^3}\,e^{-k^2r_C^2}\,\lvert\tilde\varrho_m(\mathbf k)\rvert^2\Big(1-e^{i\mathbf k\cdot\Delta\mathbf x}\Big) .
\tag{5.4}
$$

- $\Gamma$: CSL decoherence rate ($\text{s}^{-1}$); $\tilde\varrho_m(\mathbf k) = \int d^3x\,e^{-i\mathbf k\cdot\mathbf x}\varrho_m(\mathbf x)$: Fourier transform of the body's mass density (kg).

The Gaussian smearing contributes $e^{-k^2r_C^2}$ and the displacement $2(1-\cos\mathbf k\cdot\Delta\mathbf x)$. Three limits, all checked in script 03:

- *Point-like body* (size $\ll r_C$), mass $M$: $\Gamma = \lambda(M/m_0)^2[1-e^{-\Delta x^2/4r_C^2}]$. Amplification is **quadratic** in mass, not linear as in GRW, because nucleons within $r_C$ feel the same noise.
- *Large body* (size $\gg r_C$), $\Delta x$ larger than the body: $\Gamma = \lambda(4\pi)^{3/2}r_C^3\varrho_mM/m_0^2$, i.e. $\lambda\times$(nucleons per volume $(4\pi)^{3/2}r_C^3$)$^2\times$(number of such volumes). For a sphere of radius $R$ the surface reduces this by $1-3r_C/(\sqrt\pi R)$.
- *Small separation* ($\Delta x\ll r_C$ and $\ll$ the body's size):

$$
\Gamma = \Lambda\,\Delta x^2,\qquad \Lambda = \frac{\lambda(4\pi)^{3/2}r_C^3}{2m_0^2}\int\frac{d^3k}{(2\pi)^3}\,e^{-k^2r_C^2}\,k_x^2\,\lvert\tilde\varrho_m(\mathbf k)\rvert^2 ,
\tag{5.5}
$$

- $\Lambda$: localisation constant along $\Delta\mathbf x$ ($\text{m}^{-2}\,\text{s}^{-1}$); point-like body: $\Lambda = \lambda(M/m_0)^2/4r_C^2$.

the structure of scattering decoherence, Module 14 eq. (6.7): CSL is a universal environment, and the same process is momentum diffusion, $d\langle p_x^2\rangle/dt = 2\hbar^2\Lambda$.

**Heating.** Applying (5.3) to $\sum_j\mathbf p_j^2/2m_j$, the double commutator involves each particle separately, and $\int d^3x\,\lvert\nabla g\rvert^2 = (3/2r_C^2)\int d^3x\,g^2$ for the Gaussian $g$, so

$$
\frac{dE}{dt} = \frac{3\lambda\hbar^2}{4m_0^2r_C^2}\,M ,
\tag{5.6}
$$

- $E$: energy of a body of total mass $M$ (J), independent of shape and composition.

With GRW values: $5.0\times10^{-44}$ W per nucleon, $3.0\times10^{-17}$ W/kg, of order $10^{-12}$ K per year for a solid (script 03). Tiny, but the basis of the non-interferometric tests of Section 8.3.

### 5.3 Diósi–Penrose

Diósi (1987, 1989) and Penrose (1996) attribute collapse to gravity. Penrose's argument: a superposition of two mass distributions is a superposition of two spacetimes whose time translations cannot be identified exactly; the resulting energy uncertainty is the gravitational self-energy of the difference, and the superposition decays in

$$
\tau_{\rm DP} = \frac{\hbar}{E_\Delta},\qquad E_\Delta = \frac{G}{2}\int d^3x\,d^3y\,\frac{[\varrho_1(\mathbf x)-\varrho_2(\mathbf x)][\varrho_1(\mathbf y)-\varrho_2(\mathbf y)]}{\lvert\mathbf x-\mathbf y\rvert} .
\tag{5.7}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\tau_{\rm DP}$ | collapse time | s |
| $E_\Delta$ | self-energy of the difference of the branches' mass densities | J |
| $\varrho_{1,2}$ | mass densities in the two branches | $\text{kg}\,\text{m}^{-3}$ |
| $G$ | Newton's constant, $6.674\times10^{-11}$ | $\text{m}^3\,\text{kg}^{-1}\,\text{s}^{-2}$ |

Conventions for $E_\Delta$ differ between authors by factors of order 2; this module uses (5.7). For a homogeneous sphere ($M$, $R$) displaced by $d$, the overlap energy of uniform spheres gives

$$
E_\Delta = \frac{GM^2}{R}\Big[\frac{s^2}{2}-\frac{3s^3}{16}+\frac{s^5}{160}\Big]\ \ (s = d/R\le2),\qquad
E_\Delta = GM^2\Big(\frac{6}{5R}-\frac1d\Big)\ \ (d\ge2R) ,
\tag{5.8}
$$

- $s = d/R$ (dimensionless).

continuous at $d = 2R$ ($0.7\,GM^2/R$), and $\approx GM^2d^2/2R^3$ for $d\ll R$. Point masses make $E_\Delta$ diverge, so each nucleus's mass must be smeared over a length $R_0$, the model's free parameter. Penrose's parameter-free choice, the spread of the nuclear wave function in its crystal, is about $5\times10^{-12}$ m for germanium. Diósi's master equation has the form (5.3) with a Newtonian kernel, and so also predicts heating and radiation; Section 8.3 describes how the parameter-free version was excluded.

**Status and difficulties of collapse models.** They are the only proposals here falsifiable by the effect itself. Their difficulties: parameters chosen to work rather than derived (except arguably $R_0$); energy non-conservation (5.6); "tails" (a Gaussian hit never makes amplitudes vanish, so what it means for a pointer to be "there" needs an ontology beyond $\psi$: a mass density in space, or point-like "flashes" at hit centres); and relativity, where versions exist (Tumulka 2006 with flashes; Bedingham 2011) but not yet for interacting fields. White noise excites arbitrarily high frequencies, so realistic versions use coloured noise with a cutoff, which weakens some bounds (Section 8.3).

## 6. Consistent histories

Griffiths (1984), Omnès, and Gell-Mann and Hartle (1990) assign probabilities to *histories*, sequences of properties at successive times, with no reference to measurement. History $\alpha = (\alpha_1,\dots,\alpha_n)$ has the **class operator**

$$
C_\alpha = P^{(n)}_{\alpha_n}(t_n)\cdots P^{(1)}_{\alpha_1}(t_1),\qquad P^{(k)}_{\alpha_k}(t) = U^\dagger(t)\,P^{(k)}_{\alpha_k}\,U(t),
\tag{6.1}
$$

- $P^{(k)}_{\alpha_k}$: projector onto property $\alpha_k$ from a complete set at time $t_k$, and $P^{(k)}_{\alpha_k}(t)$ its Heisenberg-picture form; $C_\alpha$: class operator (all dimensionless).

and pairs of histories have the **decoherence functional**

$$
D(\alpha,\beta) = \operatorname{Tr}\big(C_\alpha\,\rho\,C_\beta^\dagger\big),\qquad
\text{consistency: }\operatorname{Re}D(\alpha,\beta) = 0\ \text{ for }\alpha\neq\beta,\qquad p(\alpha) = D(\alpha,\alpha) .
\tag{6.2}
$$

- $\rho$: initial state; $p(\alpha)$: probability of history $\alpha$ (dimensionless).

Consistency is exactly additivity under coarse-graining: the union $\bar\alpha$ of $\alpha$ and $\alpha'$ has $p(\bar\alpha) = p(\alpha)+p(\alpha')+2\operatorname{Re}D(\alpha,\alpha')$. A consistent set is a **framework**; within one, quantum mechanics is a stochastic theory of properties. The **single-framework rule** forbids combining inferences from incompatible frameworks. For the double slit, histories "slit $s$, then screen bin $j$" have $\operatorname{Re}D(+,-;j)$ equal to the interference term in bin $j$: for bins narrower than a fringe the normalised violation $\lvert\operatorname{Re}D_{+-}\rvert/\sqrt{D_{++}D_{--}}$ is near 1 (script 01), so "which slit" is not a property in a framework that resolves fringes. A which-way marker (multiplying $\operatorname{Re}D$ by the marker overlap $\gamma$) restores consistency, while bins several fringes wide only reduce the violation, to about 0.1 here (Problem 11); decoherence is the general mechanism, hence Gell-Mann and Hartle's name "decoherent histories".

**Principal difficulty.** Many mutually incompatible frameworks are consistent and nothing selects the one that describes what happens; Dowker and Kent (1996) showed that frameworks consistent up to now can continue into non-classical futures. Griffiths treats the plurality as a feature, like choosing among coarse-grained classical descriptions; critics reply that classical descriptions are coarse-grainings of one fine-grained truth, and these are not.

## 7. Theorems that constrain every interpretation

### 7.1 Ontological models

Harrigan and Spekkens (2010) formalised "realist accounts". A preparation $P$ produces a physical state $\lambda$ with density $\mu_P(\lambda)$; a measurement $M$ yields outcome $k$ with probability $\xi(k\vert M,\lambda)$; quantum mechanics is reproduced if

$$
\int_\Lambda d\lambda\;\mu_P(\lambda)\,\xi(k\vert M,\lambda) = \operatorname{Tr}\big(\rho_P\,E^M_k\big)\quad\text{for all }P,M,k .
\tag{7.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\lambda\in\Lambda$ | ontic (physical) state, in the space $\Lambda$ (not the collapse rate of Section 5) | arbitrary |
| $\mu_P(\lambda)$ | distribution of $\lambda$ produced by preparation $P$ | inverse units of $\lambda$ |
| $\xi(k\vert M,\lambda)$ | response function | dimensionless |
| $\rho_P$, $E^M_k$ | quantum state of $P$; POVM element for outcome $k$ of $M$ | dimensionless |

A model is **$\psi$-ontic** if distinct pure states always have disjoint $\mu$'s (so $\lambda$ fixes $\psi$, as in Bohm, where $\lambda = (\psi,\mathbf X)$), and **$\psi$-epistemic** if some distinct pure states overlap, so that $\psi$ is partly knowledge about $\lambda$. The overlap obeys

$$
\omega(\mu_\psi,\mu_\phi) = \int_\Lambda d\lambda\,\min\big(\mu_\psi,\mu_\phi\big)\ \le\ 1-\sqrt{1-\lvert\langle\psi\vert\phi\rangle\rvert^2} ,
\tag{7.2}
$$

- $\omega$: overlap of the two distributions (dimensionless, in $[0,1]$).

because guessing the preparation from $\lambda$ succeeds with probability $1-\omega/2$, which cannot beat the Helstrom bound $\tfrac12(1+D_{\rm tr})$, $D_{\rm tr} = \sqrt{1-\lvert\langle\psi\vert\phi\rangle\rvert^2}$. A model saturating (7.2) would be **maximally $\psi$-epistemic**, explaining the indistinguishability of non-orthogonal states entirely as ignorance.

### 7.2 Bell and Kochen–Specker, from the interpreter's side

Bell's theorem ([Module 13](../13-density-matrices-entanglement/README.md), Section 5; loophole-free tests 2015) excludes models with local factorisation, measurement independence and single outcomes. Each interpretation gives up one premise: de Broglie–Bohm and collapse models give up locality (without signalling); Everett gives up single outcomes; QBism and relational QM deny that the correlations relate absolute events in one spacetime; superdeterministic and retrocausal models give up measurement independence. The Kochen–Specker theorem (Module 15, Section 7) excludes, in dimension $d\ge3$, values assigned independently of the compatible observables measured alongside; Bohmian mechanics complies by being contextual. Spekkens (2005) showed that no ontological model is *preparation noncontextual*: different preparations of the same density matrix need different $\mu_P$.

### 7.3 The PBR theorem

Pusey, Barrett and Rudolph (2012) proved that models obeying **preparation independence**,

$$
\mu_{P_1\otimes P_2}(\lambda_1,\lambda_2) = \mu_{P_1}(\lambda_1)\,\mu_{P_2}(\lambda_2) ,
\tag{7.3}
$$

- $\lambda_1$, $\lambda_2$: ontic states of two independently prepared systems,

must be $\psi$-ontic. *Proof for $\lvert 0\rangle$, $\lvert +\rangle$.* Suppose $\omega>0$. Prepare two qubits independently in $\lvert 00\rangle$, $\lvert 0+\rangle$, $\lvert +0\rangle$ or $\lvert ++\rangle$, and measure in the entangled basis

$$
\begin{aligned}
\lvert\xi_1\rangle &= \tfrac{1}{\sqrt2}\big(\lvert 0\rangle\lvert 1\rangle+\lvert 1\rangle\lvert 0\rangle\big), &
\lvert\xi_2\rangle &= \tfrac{1}{\sqrt2}\big(\lvert 0\rangle\lvert -\rangle+\lvert 1\rangle\lvert +\rangle\big),\\
\lvert\xi_3\rangle &= \tfrac{1}{\sqrt2}\big(\lvert +\rangle\lvert 1\rangle+\lvert -\rangle\lvert 0\rangle\big), &
\lvert\xi_4\rangle &= \tfrac{1}{\sqrt2}\big(\lvert +\rangle\lvert -\rangle+\lvert -\rangle\lvert +\rangle\big),
\end{aligned}
\tag{7.4}
$$

which is orthonormal with $\lvert\xi_k\rangle$ orthogonal to the $k$-th product state (e.g. $\langle\xi_2\vert 0+\rangle = \langle -\vert +\rangle/\sqrt2 = 0$; script 04 prints the table). By (7.3), with probability at least $\omega^2$ both $\lambda_1,\lambda_2$ lie in the overlap region, whichever state was prepared. There the response function must give zero to outcome 1 (the state might be $\lvert 00\rangle$), to outcome 2 (it might be $\lvert 0+\rangle$), and so on; but the four probabilities sum to 1. So $\omega = 0$. Other pairs of states need $n$ copies, $n$ growing as the states approach each other.

*Robustness.* Write $m(\lambda) = \min(\mu_0,\mu_+)$. Every product distribution is at least $m(\lambda_1)m(\lambda_2)$, so

$$
\sum_{k=1}^4P(k\,\vert\,\text{prep }k) \ \ge\ \sum_k\int d\lambda_1d\lambda_2\,m(\lambda_1)m(\lambda_2)\,\xi(k\vert\lambda_1,\lambda_2) = \omega^2
\quad\Longrightarrow\quad \omega\le\sqrt{\textstyle\sum_kP(k\vert k)} ,
\tag{7.5}
$$

- $P(k\vert k)$: observed probability of outcome $\xi_k$ for the $k$-th preparation.

Worked example 5 applies this to noisy data.

PBR excludes $\psi$-epistemic models *with* preparation independence. It does not touch views with no ontic state (QBism, Copenhagen), and models violating (7.3) or using retrocausality evade it. Without composite systems, maximally $\psi$-epistemic models are impossible for $d\ge3$ (Leifer and Maroney 2013), and overlaps must be far from maximal (Barrett, Cavalcanti, Lal and Maroney 2014). PBR-type experiments with ions and photons bound $\omega$; they cannot show $\omega = 0$.

### 7.4 The Leggett–Garg inequality

Leggett and Garg (1985) proposed a test in time of whether a macroscopic system has definite properties when unobserved. For $Q = \pm1$ (say the sense of a current in a superconducting ring):

- **Macrorealism per se:** in every run $Q$ has a value at every time, so values $Q_1,Q_2,Q_3$ at $t_1<t_2<t_3$ have a joint distribution $P(Q_1,Q_2,Q_3)$:

$$
Q(t)\in\{+1,-1\}\ \text{exists at every }t\ \text{in every run};
\tag{7.6}
$$

- **Non-invasive measurability:** $Q$ can be measured without disturbing its later dynamics, so pairs measured alone have the marginal distribution

$$
P_{ij}(Q_i,Q_j) = \sum_{Q_k}P(Q_1,Q_2,Q_3),\qquad k\neq i,j ,
\tag{7.7}
$$

- $P_{ij}$: distribution of outcomes when only $t_i$ and $t_j$ are probed.

With $C_{ij} = \langle Q_iQ_j\rangle$ estimated from separate runs, the identity $Q_1Q_2+Q_2Q_3-Q_1Q_3 = 1+(Q_1-Q_2)(Q_2-Q_3)$, whose last product is 0 or $-4$, gives

$$
K \equiv C_{12}+C_{23}-C_{13}\ \le\ 1 .
\tag{7.8}
$$

- $C_{ij}$: two-time correlation of $Q$; $K$: Leggett–Garg combination, macrorealist range $[-3,1]$ (dimensionless).

**Quantum violation.** For $H = \tfrac12\hbar\Omega\sigma_x$, $Q = \sigma_z$, projective measurements: $\sigma_z(\tau) = \cos(\Omega\tau)\sigma_z+\sin(\Omega\tau)\sigma_y$, and the two-time correlator is $C(\tau) = \tfrac12\langle\{\sigma_z(0),\sigma_z(\tau)\}\rangle = \cos\Omega\tau$ for every state, so with equal spacings

$$
K = 2\cos\Omega\tau-\cos2\Omega\tau\ \le\ \tfrac32 ,
\tag{7.9}
$$

- $\Omega$: Rabi angular frequency (rad/s); $\tau$: spacing of measurement times (s).

maximal at $\Omega\tau = \pi/3$. Script 02 samples runs with the Lüders rule: $K = 1.508\pm0.008$ from 40 000 runs per correlator.

**Dephasing.** With pure dephasing (Lindblad operator $\sqrt{\gamma/2}\,\sigma_z$) the Bloch equations give $\ddot z+\gamma\dot z+\Omega^2z = 0$, a damped oscillator, and $C(\tau) = z(\tau)$ from $z(0) = 1$, $\dot z(0) = 0$:

$$
C(\tau) = e^{-\gamma\tau/2}\Big[\cos w\tau+\frac{\gamma}{2w}\sin w\tau\Big],\qquad w = \sqrt{\Omega^2-\gamma^2/4} ,
\tag{7.10}
$$

- $\gamma$: dephasing rate, $1/T_2$ ($\text{s}^{-1}$); $w$: damped frequency (rad/s), imaginary when $\gamma>2\Omega$.

Then $K = 1+(\Omega\tau)^2(1-\gamma\tau)+\dots$: Markovian dephasing never removes the short-time violation, and for $\gamma\gg\Omega$, $K_{\max}\to1+(\Omega/\gamma)^2$. A macrorealist telegraph process flipping at rate $r$ has $C = e^{-2r\tau}$ and $K = 1-(1-e^{-2r\tau})^2\le1$.

**Invasiveness.** Nothing like relativity enforces non-invasiveness, and a macrorealist can blame the measurement ("clumsiness loophole"). Quantum measurement is invasive, as **no-signalling in time** shows: for a qubit starting in $\lvert 0\rangle$,

$$
P(Q_3=+1\,\vert\,\text{measured at }t_2)-P(Q_3=+1\,\vert\,\text{not measured}) = \tfrac12\sin^2\Omega\tau .
\tag{7.11}
$$

Experiments use "ideal negative measurements" or control experiments that quantify classical disturbance. Palacios-Laloy et al. (2010) violated the inequality with weak continuous measurement of a superconducting qubit; Knee et al. (2016) excluded, by 84 standard deviations, macrorealist theories denying coherent superpositions of 170 nA currents over 10 ns in a flux qubit. Whether that is "macroscopic" depends on the chosen measure of macroscopicity.

### 7.5 Frauchiger–Renner

Frauchiger and Renner (2018) derived a contradiction from three assumptions about agents using quantum theory: **(Q)** an agent may apply quantum theory to anything, including other agents' labs, and is certain of probability-1 outcomes; **(C)** if $A$ is certain that $B$ is certain of $x$, then $A$ is certain of $x$; **(S)** a measurement has one outcome for the agent who made it.

Friend $\bar F$ observes a quantum coin $\sqrt{1/3}\lvert h\rangle+\sqrt{2/3}\lvert t\rangle$ and sends friend $F$ a spin, $\lvert\downarrow\rangle$ on heads, $(\lvert\uparrow\rangle+\lvert\downarrow\rangle)/\sqrt2$ on tails; $F$ measures it along $z$. Treating both labs unitarily, with each lab labelled by what its occupant saw,

$$
\lvert\Psi\rangle = \frac{1}{\sqrt3}\big(\lvert h\rangle\lvert\downarrow\rangle+\lvert t\rangle\lvert\uparrow\rangle+\lvert t\rangle\lvert\downarrow\rangle\big) .
\tag{7.12}
$$

- $\lvert h\rangle,\lvert t\rangle$: $\bar F$'s lab after seeing heads or tails; $\lvert\uparrow\rangle,\lvert\downarrow\rangle$: $F$'s lab after seeing up or down.

Superobserver $\bar W$ measures $\bar F$'s lab in $\lvert\overline{\rm ok}\rangle = (\lvert h\rangle-\lvert t\rangle)/\sqrt2$, $\lvert\overline{\rm fail}\rangle = (\lvert h\rangle+\lvert t\rangle)/\sqrt2$; $W$ measures $F$'s lab in $\lvert{\rm ok}\rangle = (\lvert\downarrow\rangle-\lvert\uparrow\rangle)/\sqrt2$, $\lvert{\rm fail}\rangle = (\lvert\downarrow\rangle+\lvert\uparrow\rangle)/\sqrt2$. Three amplitudes vanish (script 04): $\langle h,\uparrow\vert\Psi\rangle = 0$ ($F$ seeing $\uparrow$ is certain of tails); $\langle t,{\rm ok}\vert\Psi\rangle = 0$ ($\bar F$ seeing tails is certain $W$ gets fail); $\langle\overline{\rm ok},\downarrow\vert\Psi\rangle = 0$ ($\bar W$ getting $\overline{\rm ok}$ is certain $F$ saw $\uparrow$). By (C): $\overline{\rm ok}\Rightarrow\uparrow\Rightarrow$ tails $\Rightarrow$ fail. Yet $\lvert\langle\overline{\rm ok},{\rm ok}\vert\Psi\rangle\rvert^2 = \lvert(1-1+1)/2\sqrt3\rvert^2 = 1/12$.

Everett denies (S) for the friends, whose branches $\bar W$ recombines. Bohmian analysis (Lazarovici and Hubert 2019) shows that $\bar W$'s measurement on the entangled labs moves the Bohmian positions in $F$'s lab, so $\bar F$'s inference "tails, hence $W$ gets fail" no longer holds once $\bar W$ has acted: (Q) is restricted. QBism and relational QM deny (C) across agents. Collapse models deny that labs with observers can be treated unitarily. The lesson: "use quantum theory and trust other users' conclusions" cannot be applied without restriction to agents who are themselves quantum systems.

### 7.6 Local Friendliness

Brukner (2018) and Bong et al. (2020) turned such scenarios into an inequality test. Friends Charlie and Debbie each measure half of an entangled pair in closed labs, getting $c$ and $d$. Alice either asks Charlie ($x = 1$, then $a = c$) or reverses his measurement unitarily and measures the bare system in another basis ($x = 2,3$); Bob likewise with Debbie. **Local Friendliness** (LF) combines **absoluteness of observed events** (every observed outcome is a single absolute event, so a joint $P(a,b,c,d\vert x,y)$ exists) with **local agency** (a free choice is uncorrelated with relevant events outside its future light cone). Observed $p(a,b\vert x,y)$ must then be the marginal of some $P(a,b,c,d\vert x,y)\ge0$ with

$$
\begin{aligned}
&P(a,b,c,d\vert 1,y) = 0\ \text{ if }a\neq c,\qquad P(a,b,c,d\vert x,1) = 0\ \text{ if }b\neq d,\\
&\textstyle\sum_bP(a,b,c,d\vert x,y)\ \text{independent of }y,\qquad \sum_aP(a,b,c,d\vert x,y)\ \text{independent of }x .
\end{aligned}
\tag{7.13}
$$

- $a,b,c,d\in\{0,1\}$: outcomes of Alice, Bob, Charlie, Debbie; $x,y\in\{1,2,3\}$: superobservers' settings.

These define the **LF polytope**. It contains the Bell-local polytope, because only the *friends'* outcomes, not those of Alice's settings 2 and 3, must coexist. With two settings per side the two coincide (friends' outcomes plus one other outcome per side form a joint distribution, so CHSH holds); with three, LF is strictly larger. Script 04 shows this by linear programming: both have critical visibility $1/\sqrt2$ for CHSH settings; a PR box on the non-friend settings is LF but maximally Bell-nonlocal; for some settings of $\Phi^+$ the LF violation (critical visibility 0.828) is weaker than the Bell violation (0.788) but present.

**The theorem.** If a superobserver can perform arbitrary quantum operations on a friend and the friend's system, quantum theory violates LF inequalities, so no theory agreeing with quantum mechanics at that level satisfies both assumptions. It assumes nothing about hidden variables or predetermination, which makes it stronger than Bell's theorem.

**Experiments.** Proietti et al. (2019) used six photons to violate Brukner's inequality, and Bong et al. (2020) violated LF inequalities with the "friend" a photon's path. Nobody claims a photon path is an observer: these confirm the quantum correlations the theorem uses, not its application to observers. Wiseman, Cavalcanti and Rieffel (2023) argued that a convincing test needs a friend that is a human-level artificial intelligence on a large quantum computer; versions with a few-qubit "friend" have run on small quantum computers since 2024. *Status (2026):* theorem established; its quantum premise for genuine observers open, and denied by collapse models.

## 8. The experimental frontier

Collapse effects grow with mass, separation and time. *Interferometric* tests look for lost fringe visibility; *non-interferometric* tests look for side effects of the noise (heating, force noise, radiation). CSL bounds are quoted at $r_C = 10^{-7}$ m.

### 8.1 Matter-wave interferometry

The record has grown from C$_{60}$ (720 u; Arndt et al. 1999, *Nature* 401, 680) to molecules above $2.5\times10^4$ u (Fein et al. 2019, *Nature Physics* 15, 1242) to sodium clusters of more than 7000 atoms and mass above $1.7\times10^5$ u (Pedalino et al., *Nature* 649, 866, published January 2026; arXiv:2507.21211). The last used a Talbot–Lau interferometer with three ultraviolet-light gratings of period 133 nm, 0.98 m apart, and clusters at about 160 m/s, and reports a **macroscopicity** $\mu = 15.5$, an order of magnitude beyond earlier experiments. An experiment of macroscopicity $\mu$ excludes, within a broad class of minimal macrorealist modifications of quantum mechanics, those whose classicalisation time for an electron is shorter than $10^\mu$ s (Nimmrichter and Hornberger 2013). It does not refute GRW: with $\lambda = 10^{-16}\ \text{s}^{-1}$ the predicted visibility loss is about $10^{-8}$ (Worked example 3).

### 8.2 Mechanical, levitated and superconducting systems

Bild et al. (2023, *Science* 380, 274) put a 16 μg bulk acoustic resonator, about $10^{17}$ atoms, into a cat state of two opposite-phase oscillations, the most massive cat state reported. Its separation is far below a nuclear diameter, so it tests collapse models weakly. Levitated silica nanospheres reached the motional ground state in 2020 (Delić et al., *Science* 367, 892) and, by feedback at room temperature, in 2021 (Magrini et al., *Nature* 595, 373); in 2025 Rossi et al. (*PRL*; arXiv:2408.01264) expanded the ground-state wave packet's coherence length more than threefold, to roughly 70 pm with large uncertainty. Coherence over the particle's own size for $10^8$–$10^{10}$ u, decisive for GRW-scale parameters, remains a goal. Superconducting circuits are macroscopic in particle number (the 2025 Nobel Prize recognised Clarke, Devoret and Martinis for macroscopic quantum tunnelling in a Josephson circuit, 1984–85) but displace almost no mass, so mass-proportional models predict nothing there.

### 8.3 Non-interferometric tests

**Force noise.** CSL's random force has one-sided spectral density $S_F = 4\hbar^2\Lambda$. For a homogeneous cube the integrals in (5.5) factorise into one-dimensional ones with closed forms:

$$
\Lambda_{\rm cube} = \frac{\lambda(4\pi)^{3/2}r_C^3\varrho_m^2}{2m_0^2}\;\frac{1-e^{-L^2/4r_C^2}}{\sqrt\pi\,r_C}\;\Big[L\operatorname{erf}\frac{L}{2r_C}+\frac{2r_C}{\sqrt\pi}\big(e^{-L^2/4r_C^2}-1\big)\Big]^2\ \xrightarrow{L\gg r_C}\ \frac{4\pi\lambda\,\varrho_m^2r_C^2L^2}{m_0^2} .
\tag{8.1}
$$

- $L$: cube side (m); $\varrho_m$: density ($\text{kg}\,\text{m}^{-3}$); $\operatorname{erf}$: error function.

LISA Pathfinder's 2016 data give $\lambda<3\times10^{-8}\ \text{s}^{-1}$ (Worked example 2). A millikelvin cantilever with a layered test mass (Vinante et al. 2020, *PRL* 125, 100404) improved mechanical bounds at this $r_C$ by more than an order of magnitude and challenges part of the region proposed by Adler ($\lambda\approx10^{-8\pm2}\ \text{s}^{-1}$).

**Spontaneous radiation.** Collapse noise shakes charges, which radiate a $1/E$ X-ray spectrum for white noise. The Majorana Demonstrator's germanium array (Arnquist et al. 2022, *PRL* 129, 080401, erratum *PRL* 130, 239902), with 37.5 kg-years in 19–100 keV and no signal, set $\lambda/r_C^2<0.494\ \text{s}^{-1}\,\text{m}^{-2}$ (95% confidence, coherent emission from nuclei), i.e. $\lambda<5\times10^{-15}\ \text{s}^{-1}$: Adler's values are excluded and GRW's approached, *for white noise*. A 20 keV photon probes noise near $5\times10^{18}$ Hz; coloured noise cut off far below that predicts no X-rays, while force-noise bounds (mHz–kHz) are immune. For Diósi–Penrose, Donadi et al. (2021, *Nature Physics* 17, 74), with a shielded germanium detector 1.4 km under Gran Sasso, found $R_0>0.54\times10^{-10}$ m, excluding the parameter-free version; Majorana data give $R_0>2.5\times10^{-10}$ m, and a 2024 analysis quotes $R_0\gtrsim4\times10^{-10}$ m (Figurato et al., *New J. Phys.* 26, 113004). Larger $R_0$, and dissipative or coloured variants, survive.

### 8.4 Gravity-mediated entanglement

Bose et al. and Marletto and Vedral (both *PRL* 119, 2017) proposed entangling two $\sim10^{-14}$ kg masses through gravity alone, which a classical field could not do. The required micrometre superpositions lasting about a second are far beyond the 2026 state of the art, and what exactly a positive result would exclude is debated.

## 9. Newer frameworks

**Quantum reference frames** (Giacomini, Castro-Ruiz and Brukner 2019). Positions are relations between systems. In one dimension, changing from system $C$'s frame to $A$'s maps

$$
\lvert x\rangle_A\otimes\lvert y\rangle_B\ \longmapsto\ \lvert -x\rangle_C\otimes\lvert y-x\rangle_B ,
\tag{9.1}
$$

- $x$, $y$: positions of $A$ and $B$ relative to $C$ (m); $-x$, $y-x$: positions of $C$ and $B$ relative to $A$,

extended linearly. If $A$ is in $(\lvert x_1\rangle+\lvert x_2\rangle)/\sqrt2$ relative to $C$ and $B$ is at $y$, then relative to $A$, $B$ and $C$ are entangled: $(\lvert -x_1\rangle\lvert y-x_1\rangle+\lvert -x_2\rangle\lvert y-x_2\rangle)/\sqrt2$. Superposition and entanglement are frame-dependent, which matters for Wigner's-friend arguments, where the friend's frame is itself quantum.

**Indefinite causal order.** The process-matrix formalism (Oreshkov, Costa and Brukner 2012) assigns probabilities to operations in several labs without assuming their order; some processes violate **causal inequalities**, and whether any is physically realisable is open. A realisable example is the **quantum switch** (Chiribella, D'Ariano, Perinotti and Valiron 2013), in which a control qubit sets the order of two operations:

$$
\lvert 0\rangle_c\lvert\psi\rangle\mapsto\lvert 0\rangle_cU_BU_A\lvert\psi\rangle,\qquad
\lvert 1\rangle_c\lvert\psi\rangle\mapsto\lvert 1\rangle_cU_AU_B\lvert\psi\rangle .
\tag{9.2}
$$

- $\lvert 0\rangle_c,\lvert 1\rangle_c$: control states; $U_A$, $U_B$: unitaries, each applied once.

With the control in $\lvert +\rangle$ the output is $\lvert +\rangle\tfrac12\{U_A,U_B\}\lvert\psi\rangle+\lvert -\rangle\tfrac12[U_B,U_A]\lvert\psi\rangle$, so one control measurement tells with certainty whether the unitaries commute or anticommute, which no fixed-order circuit using each once can do (Problem 4). Photonic switches (Procopio et al. 2015; Rubino et al. 2017) violate no causal inequality, and whether they realise indefinite order or a fixed order on time-delocalised subsystems is debated (Oreshkov 2019).

**Reconstructions.** Which postulates single out Hilbert-space quantum theory among general probabilistic theories? Let $N$ be the number of states distinguishable in one shot and $K$ the number of real parameters of an unnormalised state. If $N_{AB} = N_AN_B$, **tomographic locality** $K_{AB} = K_AK_B$ holds, and $K$ depends only on $N$, then (Hardy 2001)

$$
K = N^r,\qquad r = 1,2,3,\dots
\tag{9.3}
$$

- $N$, $K$, $r$: positive integers.

Classical probability has $r = 1$, quantum theory $r = 2$ (an $N\times N$ Hermitian matrix). Hardy's requirement of continuous reversible transformations between pure states excludes $r = 1$; simplicity picks $r = 2$. Chiribella, D'Ariano and Perinotti (2011) and Masanes and Müller (2011) gave derivations from other postulates such as purification. Real quantum mechanics ($K = N(N+1)/2$) violates tomographic locality and was shown experimentally distinguishable from complex quantum theory in networks with independent sources (Renou et al. 2021, *Nature* 600, 625; experiments 2022). Reconstructions show which features follow from which principles; they do not select an interpretation.

## 10. What physicists think

Surveys are small, self-selected and differently worded. Schlosshauer, Kofler and Zeilinger (2013) polled 33 participants at a 2011 foundations conference: Copenhagen 42%, information-based 24%, Everett 18%, objective collapse 9%, QBism 6%, relational 6%, de Broglie–Bohm 0%. The same poll at another foundations meeting gave de Broglie–Bohm 63% (Norsen and Nelson 2013): these polls measure the conference. Nature's 2025 survey (Gibney, *Nature* 643, 1175) of about 15 600 authors of quantum papers drew 1101 responses: Copenhagen 36%, epistemic or information-based (including QBism) 17%, many worlds or consistent histories 15%, de Broglie–Bohm 7%, spontaneous collapse 4%, relational 4%, superdeterminism 1%, other or none about 16%. Only 24% considered their choice correct; 47% called the wave function a mathematical tool and 36% a partial or complete representation of reality; 45% said there is a quantum–classical boundary and 45% said there is not. Copenhagen drew almost half of experimentalists, a third of theorists and a fifth of foundations researchers. No view has a majority. The **majority working attitude** is that the formalism plus decoherence suffices in practice and the interpretation is a matter of taste or future physics; three-quarters of Nature's respondents expected quantum theory to be superseded.

## Worked examples

### Worked example 1: from a proton to a pointer

*With GRW's $\lambda = 10^{-16}\ \text{s}^{-1}$, $r_C = 10^{-7}$ m, how fast do superpositions over more than $r_C$ collapse?* In GRW the rate is $N\lambda$ for $N$ nucleons:

| System | $N$ | $N\lambda$ ($\text{s}^{-1}$) | Collapse time |
|---|---|---|---|
| one nucleon | 1 | $10^{-16}$ | $3.2\times10^8$ years |
| C$_{60}$ | 720 | $7.2\times10^{-14}$ | $4.4\times10^5$ years |
| 172 kDa Na cluster | $1.72\times10^5$ | $1.7\times10^{-11}$ | 1800 years |
| 1 g pointer | $6.0\times10^{23}$ | $6.0\times10^7$ | 17 ns |

In CSL, nucleons within $r_C$ add coherently. The cluster (radius 4.1 nm) over $\Delta x = 133$ nm has, from the point-like limit of (5.4), $\Gamma = 10^{-16}\times(1.72\times10^5)^2\times(1-e^{-0.442})\ \text{s}^{-1} = 1.06\times10^{-6}\ \text{s}^{-1}$, $6\times10^4$ times the GRW rate. A 1 g aluminium pointer ($\varrho_m = 2700\ \text{kg}\,\text{m}^{-3}$) displaced by more than its size has, from the large-body limit, $\Gamma = \lambda(4\pi)^{3/2}r_C^3\varrho_mM/m_0^2 = 4.4\times10^{18}\ \text{s}^{-1}$. Both versions place the transition between molecules and pointers, but bounds on $\lambda$ do not transfer between them.

### Worked example 2: a CSL bound from LISA Pathfinder

*LISA Pathfinder's two free-falling Au–Pt cubes ($L = 46$ mm, $M = 1.928$ kg) showed a relative acceleration noise of $5.2\ \text{fm}\,\text{s}^{-2}\,\text{Hz}^{-1/2}$ at 0.7–20 mHz in 2016 (Armano et al., PRL 116, 231101). Bound $\lambda$ at $r_C = 10^{-7}$ m.*

$\varrho_m = M/L^3 = 1.98\times10^4\ \text{kg}\,\text{m}^{-3}$, and $L/r_C = 4.6\times10^5$, so (8.1) gives $\Lambda = 4\pi\lambda\varrho_m^2r_C^2L^2/m_0^2$. One cube's acceleration spectral density is $S_a = 4\hbar^2\Lambda/M^2 = 16\pi\hbar^2\lambda r_C^2/(m_0^2L^4)$. Attributing all measured noise to CSL, split equally and independently between the cubes, $S_a = (5.2\times10^{-15})^2/2 = 1.35\times10^{-29}\ \text{m}^2\,\text{s}^{-4}\,\text{Hz}^{-1}$, so

$$
\lambda<\frac{S_a\,m_0^2L^4}{16\pi\hbar^2r_C^2} = \frac{1.35\times10^{-29}\times(1.661\times10^{-27})^2\times(0.046)^4}{16\pi\times(1.055\times10^{-34})^2\times10^{-14}}\ \text{s}^{-1} = 3.0\times10^{-8}\ \text{s}^{-1} .
$$

Script 03 gets $2.99\times10^{-8}$; Helou et al. (2017) published $(2.96\pm0.12)\times10^{-8}\ \text{s}^{-1}$. The bound scales as $r_C^{-2}$ while $r_C\ll L$ (Problem 8). By (5.6) it also caps CSL heating at $9\times10^{-9}$ W/kg.

### Worked example 3: the 172 kDa cluster interferometer

*Clusters of $M = 1.72\times10^5$ u at $v = 160$ m/s, grating period $d = 133$ nm, grating separation $L = 0.983$ m (Pedalino et al. 2026).* $M = 2.856\times10^{-22}$ kg, so $\lambda_{\rm dB} = h/Mv = 14.5$ fm, about twice a sodium nucleus's diameter. The Talbot length $d^2/\lambda_{\rm dB} = 1.22$ m matches $L$, as near-field (Talbot–Lau) interferometry requires, and the flight time from first to third grating is $2L/v = 12.3$ ms. The cluster radius (bulk sodium, $968\ \text{kg}\,\text{m}^{-3}$) is 4.1 nm $\ll r_C$; taking the branch separation $\sim d$, $\Gamma = 1.06\times10^{10}\lambda$ (Worked example 1). GRW: $\Gamma t = 1.3\times10^{-8}$, invisible. Adler's $\lambda = 10^{-8}\ \text{s}^{-1}$: $\Gamma t = 1.3$, visibility reduced by $e^{-1.3} = 0.27$. Requiring $\Gamma t\lesssim1$ gives $\lambda\lesssim8\times10^{-9}\ \text{s}^{-1}$, an order-of-magnitude estimate made here, not the authors' analysis. For Diósi–Penrose, (5.8) with $d>2R$ gives $E_\Delta = 1.5\times10^{-45}$ J and $\tau_{\rm DP} = 6.8\times10^{10}$ s (2200 years): interferometry is far from testing gravitational collapse.

### Worked example 4: a Leggett–Garg test on a superconducting qubit

*A transmon driven at $\Omega/2\pi = 10$ MHz with $T_2 = 20\ \mu$s; projective readout.* $\Omega\tau = \pi/3$ gives $\tau = 16.7$ ns. $\gamma/\Omega = 1/(T_2\Omega) = 8.0\times10^{-4}$, and (7.10) gives $K_{\max} = 1.4995$ (script 02): the sequence lasts 33 ns $\ll T_2$. Each correlator's variance is $(1-C^2)/N = 0.75/N$, so $\sigma_K = \sqrt{2.25/N}$, and a 5-standard-error violation ($K-1 = 0.5$) needs $N = 225$ runs per correlator. By (7.11) the middle measurement shifts the final probability by $\tfrac12\sin^2(\pi/3) = 0.375$, which a macrorealist will blame for the violation; and the two states differ by one microwave quantum, so this tests quantum coherence, not macrorealism in Leggett's sense.

### Worked example 5: PBR with noisy preparations

*Each qubit is depolarised: $\rho = (1-p)\lvert\psi\rangle\langle\psi\rvert+p\mathbb 1/2$.* Each $\lvert\xi_k\rangle$ is maximally entangled, so $\langle\xi_k\vert(\lvert\psi\rangle\langle\psi\rvert\otimes\mathbb 1)\vert\xi_k\rangle = \tfrac12$. In $\langle\xi_k\vert\rho_a\otimes\rho_b\vert\xi_k\rangle$ the $(1-p)^2$ term vanishes, the cross terms give $(1-p)p/4$ each and the $p^2$ term $p^2/4$, so $P(k\vert k) = p/2-p^2/4$ and $\sum_kP(k\vert k) = 2p-p^2$. By (7.5), $\omega\le\sqrt{1-(1-p)^2}$: for $p = 0.01$, $\omega\le0.141$, while the maximally $\psi$-epistemic value $1-D_{\rm tr} = 1-(1-p)/\sqrt2$ is 0.300, so it is excluded. The two curves cross where $\sqrt{1-q^2} = 1-q/\sqrt2$, $q = 1-p = 2\sqrt2/3$: above $p^* = 0.057$ this experiment excludes nothing.

## Applications

Bell violations certify randomness and keys without trusting devices ([Module 15](../15-entanglement-theory/README.md)), and contextuality powers magic-state quantum computation ([Module 16](../16-quantum-computation/README.md)). Collapse searches share instruments and noise budgets with gravitational-wave detection: LISA Pathfinder demonstrated the free-fall technology for LISA, adopted by ESA in 2024. Molecular interferometry shares its methods with the atom gravimeters and gradiometers used in geodesy ([Module 17](../17-quantum-metrology-sensing/README.md)). The Gran Sasso laboratory that hosts collapse searches also hosts Borexino, whose geoneutrino measurements constrain the Earth's radiogenic heat. Quantum chemists propagate Bohmian trajectories (Wyatt, *Quantum Dynamics with Trajectories*, 2005); cosmologists use decoherent histories for a universe with no outside observer.

## Computational lab

Run from the repository root, e.g. `.venv/bin/python modules/29-foundations-interpretations/code/01_bohmian_double_slit.py`; each takes a few seconds and asserts against analytic results.

**`01_bohmian_double_slit.py`.** C$_{60}$ (720 u, 200 m/s) through slits 200 nm apart, each a 5 nm Gaussian. Integrates (4.1) for 801 trajectories from the quantiles of $\lvert\psi(x,0)\rvert^2$ and checks single-packet trajectories $x_0\sigma(t)/\sigma_0$, equivariance, no crossing, fringe spacing $ht/md$, visibility equal to marker overlap with (4.4), and $\operatorname{Re}D$ of (6.2).

![Bohmian trajectories for a C60 double slit with and without a which-way marker, and the consistency of slit-and-bin histories](figures/bohm_double_slit.png)

Trajectories bunch into bright fringes and never cross the axis; with an orthogonal marker they fan out smoothly; the consistency violation of "slit then bin" histories falls from 1 for fine bins to about 0.1 for bins a few fringes wide. *Try:* make the marker a second particle's coordinate and let trajectories cross the axis.

**`02_leggett_garg_qubit.py`.** Samples the three correlators from separate runs (Lüders rule) and checks $K_{\max} = 3/2$, (7.10) against qutip, state independence, the telegraph bound, $K_{\max}-1\to(\Omega/\gamma)^2$, and (7.11).

![Leggett-Garg combination versus measurement spacing for several dephasing rates, and the maximum violation versus dephasing](figures/leggett_garg.png)

The violation lives at $\Omega\tau<\pi/2$ and shrinks, but survives, under dephasing. *Try:* add $T_1$ relaxation, which makes the correlator state-dependent (Problem 6).

**`03_collapse_models_vs_experiment.py`.** Evaluates (5.4) for spheres and checks its three limits (including the surface correction); (5.6); the LISA Pathfinder bound from (8.1) against the published value; the X-ray line; the rough bound of Worked example 3; and (5.8).

![The CSL parameter space with the LISA Pathfinder, Majorana X-ray and rough interferometric bounds, and the GRW and Adler values](figures/collapse_parameter_space.png)

![CSL and Diosi-Penrose decoherence rates versus mass for a 100 nm separation, with the masses of landmark interference experiments](figures/collapse_rates_vs_mass.png)

The force-noise bound falls as $r_C^{-2}$, the X-ray bound rises as $r_C^2$, and GRW lies below both; CSL rates grow as $M^2$ below $r_C$ and as $M$ above. *Try:* coloured noise with cutoff $\Omega_c$, which removes the X-ray bound for $\Omega_c\ll10^{18}\ \text{s}^{-1}$.

**`04_pbr_wigner_friend.py`.** Checks the PBR basis and $2p-p^2$; simulates the LF circuit with friends as CNOT-coupled memory qubits (equal to bare-system statistics; collapsing friends differ); computes Bell and LF critical visibilities by linear programming on (7.13); verifies the Frauchiger–Renner probabilities and (2.2).

![PBR overlap bound versus preparation noise, and critical visibilities against the Bell-local and Local Friendliness sets](figures/pbr_lf.png)

*Try:* a partially entangling "weak friend" (Problem 10).

## Common pitfalls

- **"Decoherence solves the measurement problem."** It explains the absence of macroscopic interference and the preferred basis; it leaves an improper mixture and presupposes the Born rule.
- **"Bell's theorem proves nonlocality."** It excludes locality *together with* measurement independence and single outcomes.
- **Treating interpretations as rival theories.** Copenhagen, Everett, Bohm in equilibrium, QBism, RQM and histories predict the same results; collapse models do not.
- **Mass without separation.** The 16 μg cat tests collapse models weakly because its branches differ by less than a nucleus.
- **X-ray bounds as universal.** They constrain white-noise CSL only.
- **PBR as "the wave function is real".** Only for models with an ontic state and preparation independence.
- **Leggett–Garg violations as refuting macrorealism.** Non-invasiveness cannot be enforced, and "macroscopic" is a definition.
- **Over-reading Wigner's-friend experiments.** A photon path is not an observer.
- **Bohmian trajectories as rays.** They are current streamlines; rays only where $Q$ is negligible.
- **GRW and CSL amplification.** Linear against quadratic; bounds must be recomputed between them.

## Summary

| Equation | Meaning |
|---|---|
| $U(\sum_kc_k\lvert s_k\rangle\lvert m_0\rangle) = \sum_kc_k\lvert s_k\rangle\lvert m_k\rangle$ (1.2) | unitary measurement yields a superposition of readings |
| (A) complete, (B) linear, (C) single outcomes | Maudlin's inconsistent triad |
| $q(j) = \sum_i[(d+1)p(i)-1/d]\,r(j\vert i)$ (2.2) | QBist Born rule |
| $p_0 = m/N = \lvert c_0\rvert^2$ (3.1) | envariance argument for Born weights |
| $d\mathbf X_k/dt = (\hbar/m_k)\operatorname{Im}(\nabla_k\psi/\psi)$ (4.1) | Bohm guidance; $\lvert\psi\rvert^2$ equivariant by (4.2) |
| $\partial_tS+\lvert\nabla S\rvert^2/2m+V+Q = 0$ (4.3) | eikonal plus quantum potential |
| $-\lambda[1-e^{-(\mathbf q-\mathbf q')^2/4r_C^2}]\rho$ (5.2) | GRW localisation |
| $\Gamma = \lambda(M/m_0)^2[1-e^{-\Delta x^2/4r_C^2}]$ (5.4) | CSL, point-like body |
| $dE/dt = 3\lambda\hbar^2M/4m_0^2r_C^2$ (5.6) | CSL heating |
| $\tau_{\rm DP} = \hbar/E_\Delta$ (5.7) | Diósi–Penrose time |
| $\operatorname{Re}\operatorname{Tr}(C_\alpha\rho C_\beta^\dagger) = 0$ (6.2) | consistent histories |
| $\omega\le\sqrt{\sum_kP(k\vert k)}$ (7.5) | robust PBR bound |
| $C_{12}+C_{23}-C_{13}\le1$ (7.8) | Leggett–Garg; quantum maximum $3/2$ |
| $P(\overline{\rm ok},{\rm ok}) = 1/12$ (7.12) | Frauchiger–Renner |
| (7.13) | Local Friendliness polytope |
| $\Lambda_{\rm cube}\to4\pi\lambda\varrho_m^2r_C^2L^2/m_0^2$ (8.1) | CSL force noise; LISA Pathfinder $\lambda<3\times10^{-8}\ \text{s}^{-1}$ |
| $K = N^r$ (9.3) | classical $r = 1$, quantum $r = 2$ |

## Further reading

- J. S. Bell, *Speakable and Unspeakable in Quantum Mechanics*, 2nd ed. (Cambridge, 2004): "Against 'measurement'".
- T. Maudlin, *Philosophy of Physics: Quantum Theory* (Princeton, 2019); "Three measurement problems", *Topoi* 14, 7 (1995).
- D. Wallace, *The Emergent Multiverse* (Oxford, 2012). D. Dürr and S. Teufel, *Bohmian Mechanics* (Springer, 2009). R. B. Griffiths, *Consistent Quantum Theory* (Cambridge, 2002).
- A. Bassi et al., "Models of wave-function collapse, underlying theories, and experimental tests", *Rev. Mod. Phys.* 85, 471 (2013), arXiv:1204.4325.
- M. Carlesso et al., "Present status and future challenges of non-interferometric tests of collapse models", *Nature Physics* 18, 243 (2022).
- M. S. Leifer, "Is the quantum state real?", *Quanta* 3, 67 (2014), arXiv:1409.1570.
- C. Emary, N. Lambert and F. Nori, "Leggett–Garg inequalities", *Rep. Prog. Phys.* 77, 016001 (2014).
- H. Everett, *Rev. Mod. Phys.* 29, 454 (1957); D. Bohm, *Phys. Rev.* 85, 166 and 180 (1952); G. C. Ghirardi, A. Rimini and T. Weber, *Phys. Rev. D* 34, 470 (1986); L. Diósi, *Phys. Rev. A* 40, 1165 (1989); R. Penrose, *Gen. Rel. Grav.* 28, 581 (1996).
- C. A. Fuchs, N. D. Mermin and R. Schack, *Am. J. Phys.* 82, 749 (2014); C. Rovelli, *Int. J. Theor. Phys.* 35, 1637 (1996).
- M. F. Pusey, J. Barrett and T. Rudolph, *Nature Physics* 8, 475 (2012), arXiv:1111.3328; A. J. Leggett and A. Garg, *Phys. Rev. Lett.* 54, 857 (1985).
- D. Frauchiger and R. Renner, *Nature Communications* 9, 3711 (2018), arXiv:1604.07422; K.-W. Bong et al., *Nature Physics* 16, 1199 (2020), arXiv:1907.05607.
- S. Pedalino et al., *Nature* 649, 866 (2026), arXiv:2507.21211; S. Donadi et al., *Nature Physics* 17, 74 (2021), arXiv:2111.13490; I. J. Arnquist et al., *Phys. Rev. Lett.* 129, 080401 (2022), arXiv:2202.01343; B. Helou et al., *Phys. Rev. D* 95, 084054 (2017), arXiv:1606.03637.
- M. Schlosshauer, J. Kofler and A. Zeilinger, *Stud. Hist. Phil. Mod. Phys.* 44, 222 (2013), arXiv:1301.1069; E. Gibney, *Nature* 643, 1175 (2025).
