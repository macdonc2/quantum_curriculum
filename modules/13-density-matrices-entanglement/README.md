# Module 13: Density matrices and entanglement

## Overview

Modules 00–12 described a system by a state vector. That description fails in two common situations. A source may prepare different states from shot to shot (a thermal sample, an unpolarised beam), and a system may be correlated with another system that is not being observed. In both cases no state vector reproduces the statistics, and the correct object is the **density operator** $\rho$. The first half of this module develops it: ensembles and why they are not unique, the Bloch ball, composite systems, the partial trace, the Schmidt decomposition (which is the singular value decomposition) and the von Neumann entropy.

The second half is about what the tensor-product structure allows. A pure state of two systems is generally not a product of a state for each, and such **entangled** states produce correlations that no theory of local pre-existing properties can reproduce. That statement is Bell's theorem. It is derived here in full in its CHSH form, together with the quantum bound $2\sqrt2$, the GHZ argument and the experiments from 1972 to the loophole-free tests of 2015 and after. The same correlations are a resource: with them one can teleport a state, send two bits in one qubit and entangle systems that have never interacted. The module ends with the question an experimentalist faces, which is how to decide whether a noisy, mixed state is entangled.

Everything in Part III builds on this module: open systems and decoherence ([Module 14](../14-open-systems-decoherence/README.md)) are the dynamics of reduced density matrices; entanglement theory ([Module 15](../15-entanglement-theory/README.md)) quantifies the resource; quantum computing and sensing ([Module 16](../16-quantum-computation/README.md), [Module 17](../17-quantum-metrology-sensing/README.md)) use it; and entanglement entropy reappears in field theory and black-hole physics ([Module 27](../27-entanglement-in-field-theory/README.md), [Module 28](../28-curved-spacetime-holography/README.md)).

**Prerequisites.** [Module 02](../02-formalism/README.md) (postulates, measurement, the two-level system and the Bloch sphere) and [Module 05](../05-angular-momentum-and-spin/README.md) (spin-½, the singlet and triplet). Tensor products are introduced in [Module 00](../00-orientation/README.md), Section 6.

**Conventions.** Hats on operators are dropped from here on, and the Pauli matrices are written $X, Y, Z$ when they act as qubit gates. Entropies are in nats (natural logarithm) unless bits are stated; 1 bit $=\ln 2$ nat.

**Learning objectives.** After this module you will be able to

- write the density matrix of an ensemble or a thermal state, and compute expectation values, purity and entropy from it;
- explain why different ensembles with the same $\rho$ cannot be distinguished, and construct one from another;
- compute reduced states by partial trace and Schmidt decompositions by SVD, and read off the entanglement entropy;
- derive the CHSH inequality from locality and measurement independence, compute its quantum value for given settings, and prove Tsirelson's bound;
- state which loopholes each historical Bell experiment closed, and estimate the statistical significance of a Bell test;
- prove the no-cloning and no-signalling theorems and follow teleportation, superdense coding and entanglement swapping line by line;
- decide whether a two-qubit mixed state is entangled using the partial transpose, the concurrence or a witness, and say why "entangled" and "violates a Bell inequality" are different properties.

## Bridge from wave physics

Two pieces of this module are already in your toolbox under other names.

| Wave physics and geophysics | Quantum mechanics | Status of the analogy |
|---|---|---|
| Coherency (cross-spectral) matrix of a partially polarised wave, $J_{ij}=\langle E_iE_j^*\rangle$, normalised by its trace | Density matrix of a two-state system | Exact as mathematics. For one photon, $J/\operatorname{Tr}J$ *is* the polarisation density matrix |
| Stokes parameters $(S_1,S_2,S_3)/S_0$; Poincaré sphere; degree of polarisation | Bloch vector $\mathbf r$; Bloch ball; $\lvert\mathbf r\rvert$ | Exact |
| Three-component covariance-matrix polarisation analysis of seismograms (Flinn 1965; Vidale 1986): eigenvalues measure rectilinearity | Spectrum of a $3\times3$ density matrix; purity | Exact as mathematics |
| Data covariance averaged over noise realisations | Ensemble average $\rho=\sum_ip_i\lvert\psi_i\rangle\langle\psi_i\rvert$ | Exact for "proper" mixtures; fails for reduced states (item 1 below) |
| SVD of a data matrix or of a kernel $G(\mathbf x,\mathbf x')$; empirical orthogonal functions; Karhunen–Loève modes | Schmidt decomposition of $\Psi(x_A,x_B)$ | Exact; the same theorem |
| Rank-one (separable) field $f(x)g(t)$ | Product state | Exact |
| Spread of the normalised singular-value spectrum; effective rank | Entanglement entropy; Schmidt number | Exact as mathematics |
| Correlated noise at two stations from a common source | Classically correlated (separable) state | Exact, and this is the point where entanglement departs (item 3) |

Three places where the map fails.

1. **A reduced state is not an average over realisations.** A coherency matrix describes a field that has a definite waveform in each realisation; the matrix summarises your ignorance of which. A subsystem of an entangled pure state has a mixed density matrix although nothing about the whole is unknown, and no assignment of a definite state vector to each subsystem in each run reproduces the joint statistics: such an assignment is a separable state (Section 10.1), and it cannot be chosen before the distant party has decided what to measure (Section 3.3). The entropy of a part can exceed the entropy of the whole, which is impossible for classical probability distributions (Section 4.2).

2. **Non-separability of a classical field is not entanglement between systems.** A vector beam whose polarisation varies across its profile, or a wavefield $u(x,t)$ of rank greater than one, has the same SVD structure as an entangled state. But both indices belong to one field in one place. Nothing can be measured "on the $x$ index" at one site and "on the $t$ index" at a distant site, and the measured quantities are intensities rather than individual detection events. Bell's theorem needs two separated systems, a free choice between non-commuting measurements on each, and an individual outcome, bounded in magnitude, recorded locally in every run.

3. **Classical correlations always have a common-cause explanation.** Cross-correlating ambient noise at two seismometers yields a correlation because both records were written by the same incident field. That field is a local hidden variable in exactly Bell's sense, so every correlation in classical wave physics obeys the CHSH bound $\lvert S\rvert\le2$ of Section 5. Entangled states reach $2\sqrt2$. No amount of cleverness with classical random fields reproduces this; the proof takes half a page.

## 1. The density operator

### 1.1 Ensembles

Suppose a source emits the state $\lvert\psi_i\rangle$ with probability $p_i$. The $\lvert\psi_i\rangle$ are normalised but need not be orthogonal. For an observable $A$, the mean over many runs is $\sum_ip_i\langle\psi_i\vert A\vert\psi_i\rangle$. Inserting a basis and reordering gives $\langle A\rangle=\operatorname{Tr}(\rho A)$ with

$$
\rho=\sum_i p_i\,\lvert\psi_i\rangle\langle\psi_i\rvert,\qquad p_i\ge0,\quad \sum_ip_i=1. \tag{1.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\rho$ | density operator (density matrix once a basis is chosen) | dimensionless |
| $\lvert\psi_i\rangle$ | normalised state emitted in a given run | dimensionless |
| $p_i$ | classical probability that the source emits $\lvert\psi_i\rangle$ | dimensionless |

Two kinds of probability are combined in $\rho$: the classical $p_i$, which describe ignorance of the preparation, and the Born-rule probabilities inside each $\langle\psi_i\vert A\vert\psi_i\rangle$, which do not describe ignorance of anything. From (1.1), $\rho$ has three properties: it is Hermitian; it is positive semidefinite, since $\langle\phi\vert\rho\vert\phi\rangle=\sum_ip_i\lvert\langle\phi\vert\psi_i\rangle\rvert^2\ge0$; and $\operatorname{Tr}\rho=1$. Conversely, any operator with these properties has a spectral decomposition $\rho=\sum_k\lambda_k\lvert k\rangle\langle k\rvert$ with $\lambda_k\ge0$, $\sum_k\lambda_k=1$, which is an ensemble of the form (1.1). So the set of density operators is exactly the set of positive, unit-trace operators. It is convex: a mixture of density operators is a density operator.

The measurement postulates of Module 02 become

$$
\langle A\rangle=\operatorname{Tr}(\rho A),\qquad
p(m)=\operatorname{Tr}(P_m\rho),\qquad
\rho\;\to\;\frac{P_m\rho P_m}{p(m)}. \tag{1.2}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $A$ | observable | units of the observable |
| $P_m$ | projector onto the eigenspace of outcome $m$; $\sum_mP_m=\mathbb 1$ | dimensionless |
| $p(m)$ | probability of outcome $m$ | dimensionless |

If the measurement is made but the outcome is not recorded, the state is the average over outcomes, $\rho\to\sum_mP_m\rho P_m$: the off-diagonal blocks of $\rho$ between different eigenspaces of $A$ are erased.

A state is **pure** if $\rho=\lvert\psi\rangle\langle\psi\rvert$, equivalently $\rho^2=\rho$, and **mixed** otherwise. The **purity** $\operatorname{Tr}\rho^2=\sum_k\lambda_k^2$ lies between $1/d$ (for $\rho=\mathbb 1/d$, the maximally mixed state in dimension $d$) and 1 (pure). The difference between a superposition and a mixture is in the off-diagonal elements. For a qubit,

$$
\lvert+\rangle\langle+\rvert=\frac12\begin{pmatrix}1&1\\1&1\end{pmatrix},\qquad
\tfrac12\lvert0\rangle\langle0\rvert+\tfrac12\lvert1\rangle\langle1\rvert=\frac12\begin{pmatrix}1&0\\0&1\end{pmatrix},
$$

with $\lvert+\rangle=(\lvert0\rangle+\lvert1\rangle)/\sqrt2$. Both give 50/50 for a measurement of $Z$. The first gives $X=+1$ with certainty; the second gives 50/50 for every measurement. The off-diagonal elements are called **coherences**. They depend on the basis, so "has no coherences" is a statement about a state and a basis together.

### 1.2 Dynamics and thermal states

Each member of the ensemble evolves as $\lvert\psi_i(t)\rangle=U(t)\lvert\psi_i(0)\rangle$, so $\rho(t)=U\rho(0)U^\dagger$, and differentiating with $i\hbar\,\dot U=HU$ gives the **von Neumann equation**

$$
i\hbar\,\frac{d\rho}{dt}=[H,\rho]. \tag{1.3}
$$

**Symbols**

- $H$: Hamiltonian (J)
- $U(t)$: evolution operator of Module 02 (dimensionless)

The sign is opposite to the Heisenberg equation for an observable, $i\hbar\,dA_H/dt=[A_H,H]$, because $\rho$ is a state evolving in the Schrödinger picture. Unitary evolution leaves the eigenvalues of $\rho$ unchanged. Purity and entropy are therefore constants of the motion for a closed system: a mixed state never becomes pure, nor a pure state mixed, under (1.3). Changing them requires interaction with something else, which is the subject of Module 14.

A system in equilibrium with a reservoir at temperature $T$ is described by the canonical state

$$
\rho_{\text{th}}=\frac{e^{-H/k_BT}}{\mathcal Z},\qquad \mathcal Z=\operatorname{Tr}e^{-H/k_BT}. \tag{1.4}
$$

**Symbols**

- $T$: temperature (K); $k_B$: Boltzmann constant (J/K)
- $\mathcal Z$: partition function (dimensionless); written $\mathcal Z$ because $Z$ is the Pauli matrix

It is diagonal in the energy basis with Boltzmann weights, and stationary under (1.3).

### 1.3 The Bloch ball

The matrices $\mathbb 1,X,Y,Z$ are a basis for $2\times2$ Hermitian matrices, so every qubit state is

$$
\rho=\tfrac12\bigl(\mathbb 1+\mathbf r\cdot\boldsymbol\sigma\bigr),\qquad \mathbf r=\operatorname{Tr}(\rho\,\boldsymbol\sigma). \tag{1.5}
$$

**Symbols**

- $\mathbf r=(r_x,r_y,r_z)$: Bloch vector, the expectation values of the three Pauli matrices (dimensionless, real)
- $\boldsymbol\sigma=(X,Y,Z)$: Pauli matrices (dimensionless)

Since $(\mathbf r\cdot\boldsymbol\sigma)^2=\lvert\mathbf r\rvert^2\mathbb 1$, the eigenvalues of $\rho$ are

$$
\lambda_\pm=\tfrac12(1\pm r),\qquad \operatorname{Tr}\rho^2=\tfrac12(1+r^2),\qquad p(\pm1\mid\hat{\mathbf n})=\tfrac12(1\pm\hat{\mathbf n}\cdot\mathbf r). \tag{1.6}
$$

**Symbols**

- $r=\lvert\mathbf r\rvert$: length of the Bloch vector (dimensionless)
- $p(\pm1\mid\hat{\mathbf n})$: probability of the outcome $\pm1$ when $\hat{\mathbf n}\cdot\boldsymbol\sigma$ is measured, for a unit vector $\hat{\mathbf n}$

Positivity requires $r\le1$. The states of a qubit are the points of the unit ball: pure states on the surface (the Bloch sphere of Module 02), mixed states inside, the maximally mixed state at the centre. For polarisation, $\mathbf r$ is the normalised Stokes vector and $r$ the degree of polarisation. Under $H=\tfrac12\hbar\,\boldsymbol\Omega\cdot\boldsymbol\sigma$, equation (1.3) becomes $\dot{\mathbf r}=\boldsymbol\Omega\times\mathbf r$: precession, which preserves $r$, as it must. In dimension $d>2$ the analogous parametrisation has $d^2-1$ real components, but the set of valid states is no longer a ball; the qubit is special.

### 1.4 Ensembles are not unique

The state with $\mathbf r=(0,0,0.6)$ is $\rho=\operatorname{diag}(0.8,0.2)$. One ensemble that produces it is $\lvert0\rangle$ with probability 0.8 and $\lvert1\rangle$ with probability 0.2. Another is an equal mixture of the two pure states with Bloch vectors $(\pm0.8,0,0.6)$, which are not orthogonal. In the Bloch ball, mixing is the weighted average of Bloch vectors, so any set of surface points whose weighted centroid is $\mathbf r$ will do; every chord through $\mathbf r$ gives a two-member ensemble. Because all predictions follow from $\rho$ through (1.2), **no measurement on the system can tell these preparations apart**. The first script samples measurement records from both ensembles to show this.

The general statement (Schrödinger 1936; Hughston, Jozsa and Wootters 1993) is that two ensembles $\{p_i,\lvert\psi_i\rangle\}$ and $\{q_j,\lvert\phi_j\rangle\}$ give the same $\rho$ if and only if

$$
\sqrt{q_j}\,\lvert\phi_j\rangle=\sum_i W_{ji}\,\sqrt{p_i}\,\lvert\psi_i\rangle \tag{1.7}
$$

for some unitary matrix $W$, where the shorter list is padded with zero-probability entries.

**Symbols**

- $q_j$, $\lvert\phi_j\rangle$: probabilities and normalised states of the second ensemble (dimensionless)
- $W_{ji}$: elements of a unitary matrix (dimensionless)

The "if" direction is one line: $\sum_jq_j\lvert\phi_j\rangle\langle\phi_j\rvert=\sum_{ii'}\bigl(\sum_jW_{ji}W^*_{ji'}\bigr)\sqrt{p_ip_{i'}}\lvert\psi_i\rangle\langle\psi_{i'}\rvert=\rho$. The converse is proved in Section 3.3. The consequence is that "the system is really in one of the states $\lvert\psi_i\rangle$, I just do not know which" is not a statement that $\rho$ supports, unless you have independent knowledge of how the state was prepared.

## 2. Composite systems and reduced states

### 2.1 Partial trace

Systems $A$ and $B$ with orthonormal bases $\{\lvert m\rangle\}$ and $\{\lvert n\rangle\}$ have joint states in $\mathcal H_A\otimes\mathcal H_B$, with basis $\lvert m\rangle\otimes\lvert n\rangle\equiv\lvert mn\rangle$ and dimension $d_Ad_B$ (Module 00). An observable of $A$ alone is $M\otimes\mathbb 1$. We want an operator $\rho_A$ on $\mathcal H_A$ that predicts every measurement on $A$ alone:

$$
\operatorname{Tr}(\rho_AM)=\operatorname{Tr}\bigl[\rho_{AB}(M\otimes\mathbb 1)\bigr]\quad\text{for all }M. \tag{2.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\rho_{AB}$ | density operator of the composite system | dimensionless |
| $\rho_A$ | reduced density operator of $A$ | dimensionless |
| $M$ | any operator on $\mathcal H_A$; $M_{m'm}=\langle m'\vert M\vert m\rangle$ in the basis $\{\lvert m\rangle\}$ | units of the observable |
| $d_A$, $d_B$ | dimensions of $\mathcal H_A$, $\mathcal H_B$ | dimensionless |

Writing the right-hand side in components, $\sum_{mm'n}\langle mn\vert\rho_{AB}\vert m'n\rangle\,M_{m'm}$, and comparing with $\sum_{mm'}(\rho_A)_{mm'}M_{m'm}$ fixes the answer uniquely, because $M$ is arbitrary:

$$
\rho_A=\operatorname{Tr}_B\rho_{AB},\qquad (\rho_A)_{mm'}=\sum_n\langle mn\vert\rho_{AB}\vert m'n\rangle. \tag{2.2}
$$

**Symbols**

- $\operatorname{Tr}_B$: partial trace over $B$, a map from operators on $\mathcal H_A\otimes\mathcal H_B$ to operators on $\mathcal H_A$
- $(\rho_A)_{mm'}=\langle m\vert\rho_A\vert m'\rangle$: matrix elements in the basis $\{\lvert m\rangle\}$ of $A$; $n$ runs over the basis of $B$ (dimensionless)

The **partial trace** is the quantum counterpart of marginalising a joint probability distribution, and it is forced by (2.1); there is no freedom in it. It is linear, satisfies $\operatorname{Tr}_B(X\otimes Y)=X\operatorname{Tr}Y$, and does not depend on the basis chosen for $B$.

For a pure state $\lvert\Psi\rangle=\sum_{mn}c_{mn}\lvert mn\rangle$, (2.2) gives

$$
\rho_A=cc^\dagger,\qquad \rho_B=(c^\dagger c)^{T}. \tag{2.3}
$$

**Symbols**

- $c$: the $d_A\times d_B$ matrix of coefficients $c_{mn}$, with $\operatorname{Tr}cc^\dagger=1$ (dimensionless)
- $c^\dagger$, $c^T$: conjugate transpose and transpose of $c$

(Component form: $(\rho_A)_{mm'}=\sum_nc_{mn}c^*_{m'n}$ and $(\rho_B)_{nn'}=\sum_mc_{mn}c^*_{mn'}$; the transpose in $\rho_B$ is the price of writing it as a matrix product.)

A product state $\lvert a\rangle\otimes\lvert b\rangle$ has $c_{mn}=a_mb_n$, of rank one, and $\rho_A=\lvert a\rangle\langle a\rvert$ is pure. A pure state that is not a product is **entangled**, and its reduced states are mixed.

### 2.2 The Bell states

For two qubits the standard entangled basis is

$$
\lvert\Phi^\pm\rangle=\frac{\lvert00\rangle\pm\lvert11\rangle}{\sqrt2},\qquad
\lvert\Psi^\pm\rangle=\frac{\lvert01\rangle\pm\lvert10\rangle}{\sqrt2}. \tag{2.4}
$$

**Symbols**

- $\lvert\Phi^\pm\rangle,\lvert\Psi^\pm\rangle$: the four Bell states, an orthonormal basis of the two-qubit space (dimensionless)

For $\lvert\Phi^+\rangle$, $c=\mathbb 1/\sqrt2$ and so $\rho_A=\rho_B=\mathbb 1/2$; the same holds for the other three. The pair is in a definite pure state, and each member alone is maximally mixed: complete knowledge of the whole with no knowledge of the parts. The four are related by a Pauli matrix on one qubit: $\lvert\Phi^-\rangle=(Z\otimes\mathbb 1)\lvert\Phi^+\rangle$, $\lvert\Psi^+\rangle=(X\otimes\mathbb 1)\lvert\Phi^+\rangle$, $\lvert\Psi^-\rangle=(ZX\otimes\mathbb 1)\lvert\Phi^+\rangle$.

$\lvert\Psi^-\rangle$ is the spin singlet of Module 05. Its coefficient matrix is the antisymmetric tensor $\epsilon/\sqrt2$, and $U\epsilon U^T=(\det U)\,\epsilon$ for any $2\times2$ matrix, so $(U\otimes U)\lvert\Psi^-\rangle=\lvert\Psi^-\rangle$ for every $U\in SU(2)$. The singlet has the same form in every basis: $(\lvert\uparrow_{\mathbf n}\downarrow_{\mathbf n}\rangle-\lvert\downarrow_{\mathbf n}\uparrow_{\mathbf n}\rangle)/\sqrt2$ for any axis $\hat{\mathbf n}$. The two spins are perfectly anticorrelated along every direction.

### 2.3 What the other party does cannot change a reduced state

Let $B$ be acted on by a unitary $U_B$. Then

$$
\operatorname{Tr}_B\bigl[(\mathbb 1\otimes U_B)\,\rho_{AB}\,(\mathbb 1\otimes U_B^\dagger)\bigr]=\rho_A, \tag{2.5}
$$

**Symbols**

- $U_B$: any unitary operator on $\mathcal H_B$ (dimensionless)

because the trace over $B$ is cyclic in operators that act only on $B$. The same holds if $B$ is measured and the result is not communicated: $\sum_m\operatorname{Tr}_B[(\mathbb 1\otimes P_m)\rho_{AB}(\mathbb 1\otimes P_m)]=\operatorname{Tr}_B[(\mathbb 1\otimes\sum_mP_m)\rho_{AB}]=\rho_A$. Section 7.2 uses this to show that entanglement cannot carry a signal.

## 3. Schmidt decomposition and purification

### 3.1 The Schmidt decomposition is the SVD

Take the singular value decomposition of the coefficient matrix,

$$
c=\mathsf U\,\mathsf S\,\mathsf V^\dagger,\qquad \mathsf S=\operatorname{diag}(s_1,\dots,s_r),\quad s_1\ge s_2\ge\dots\ge s_r>0. \tag{3.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\mathsf U$, $\mathsf V$ | $d_A\times r$ and $d_B\times r$ matrices with orthonormal columns (the "thin" SVD of $c$) | dimensionless |
| $s_k$ | singular values of $c$ | dimensionless |
| $r$ | rank of $c$, at most $\min(d_A,d_B)$ | dimensionless |

Define $\lvert u_k\rangle=\sum_m\mathsf U_{mk}\lvert m\rangle$ and $\lvert v_k\rangle=\sum_n\mathsf V^*_{nk}\lvert n\rangle$. Then $c_{mn}=\sum_k\mathsf U_{mk}s_k\mathsf V^*_{nk}$ gives

$$
\lvert\Psi\rangle=\sum_{k=1}^{r}s_k\,\lvert u_k\rangle\otimes\lvert v_k\rangle,\qquad \sum_ks_k^2=1. \tag{3.2}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $s_k$ | Schmidt coefficients: the singular values of $c$, now read as amplitudes | dimensionless |
| $r$ | Schmidt rank: the number of terms, equal to the rank of $c$ | dimensionless |
| $\lvert u_k\rangle$, $\lvert v_k\rangle$ | Schmidt vectors: orthonormal sets in $\mathcal H_A$ and $\mathcal H_B$ | dimensionless |

A general bipartite state is a double sum over $d_Ad_B$ terms; (3.2) is a single sum with matched orthonormal vectors on each side. From (2.3),

$$
\rho_A=\sum_ks_k^2\,\lvert u_k\rangle\langle u_k\rvert,\qquad \rho_B=\sum_ks_k^2\,\lvert v_k\rangle\langle v_k\rvert. \tag{3.3}
$$

Consequences:

- **The two reduced states have the same non-zero eigenvalues**, $s_k^2$, whatever the dimensions of $A$ and $B$. A qubit entangled with a system of $10^{23}$ degrees of freedom shares at most two Schmidt terms with it.
- **Product if and only if $r=1$.** This is the rank-one criterion of Module 00.
- **The $s_k$ are the only local-unitary invariants** of a bipartite pure state: $U_A\otimes U_B$ rotates the Schmidt vectors and leaves the $s_k$ fixed, and two states with the same $s_k$ are related by such a rotation. All entanglement properties of a pure bipartite state are functions of the Schmidt coefficients.
- A state with $s_k=1/\sqrt d$ for $k=1,\dots,d$ is **maximally entangled**; its reduced states are $\mathbb 1/d$.
- For continuous variables the sum (3.2) is the expansion of a kernel $\Psi(x_A,x_B)$ in its singular functions. The effective number of terms, $K=1/\sum_ks_k^4=1/\operatorname{Tr}\rho_A^2$, is called the Schmidt number in quantum optics and is used, for example, to count the frequency modes of a photon pair.

There is no equivalent for three or more parties: a general state of $A$, $B$, $C$ cannot be written as $\sum_ks_k\lvert u_k\rangle\lvert v_k\rangle\lvert w_k\rangle$, for the same reason that tensors of order three have no SVD. Multipartite entanglement is correspondingly richer (Module 15).

### 3.2 Purification

Read (3.2)–(3.3) backwards. Given any mixed state $\rho_A=\sum_kp_k\lvert k\rangle\langle k\rvert$, introduce a reference system $R$ with at least as many dimensions as $\rho_A$ has non-zero eigenvalues, and define

$$
\lvert\Psi\rangle_{AR}=\sum_k\sqrt{p_k}\,\lvert k\rangle_A\otimes\lvert k\rangle_R,\qquad \operatorname{Tr}_R\lvert\Psi\rangle\langle\Psi\rvert=\rho_A. \tag{3.4}
$$

**Symbols**

- $p_k$, $\lvert k\rangle_A$: eigenvalues and eigenvectors of $\rho_A$ (dimensionless)
- $\lvert k\rangle_R$: an orthonormal set in the reference system $R$ (dimensionless)

Every mixed state is the reduced state of a pure state of a larger system, called a **purification**. Purifications are not unique: $(\mathbb 1\otimes W)\lvert\Psi\rangle$ is one for every unitary $W$ on $R$, by (2.5). These are all of them, for a fixed $R$: any purification has a Schmidt decomposition whose $A$-side data are fixed by $\rho_A$ through (3.3), so two purifications can differ only in the orthonormal set on the $R$ side, and two orthonormal sets are related by a unitary. (When $\rho_A$ has degenerate eigenvalues the $A$-side vectors are fixed only up to a rotation within each eigenspace, but $\sum_k\lvert Ok\rangle\lvert k\rangle=\sum_k\lvert k\rangle\lvert O^Tk\rangle$ moves such a rotation $O$ to the $R$ side.)

### 3.3 Steering: the proof of (1.7) and what it means

Given an ensemble $\{p_i,\lvert\psi_i\rangle\}$ of $\rho_A$, the state $\lvert\Psi\rangle=\sum_i\sqrt{p_i}\lvert\psi_i\rangle_A\lvert i\rangle_R$ is a purification: tracing over $R$ returns (1.1). If $R$ is measured in the basis $\{\lvert i\rangle\}$, outcome $i$ occurs with probability $p_i$ and leaves $A$ in $\lvert\psi_i\rangle$. A second ensemble $\{q_j,\lvert\phi_j\rangle\}$ of the same $\rho_A$ gives a second purification $\lvert\Psi'\rangle=\sum_j\sqrt{q_j}\lvert\phi_j\rangle\lvert j\rangle$, and by Section 3.2 $\lvert\Psi'\rangle=(\mathbb 1\otimes W)\lvert\Psi\rangle$. Taking the component along $\lvert j\rangle_R$,

$$
\sqrt{q_j}\,\lvert\phi_j\rangle={}_R\langle j\vert\Psi'\rangle=\sum_iW_{ji}\sqrt{p_i}\,\lvert\psi_i\rangle. \tag{3.5}
$$

**Symbols**

- ${}_R\langle j\vert$: bra of the reference system alone; ${}_R\langle j\vert\Psi'\rangle$ is a vector of $\mathcal H_A$ (dimensionless)

This is (1.7). Physically: whoever holds $R$ can, by choosing the basis in which to measure it, prepare *any* ensemble of $\rho_A$ at a distance. In the example of Section 1.4, the purification is $\sqrt{0.8}\lvert00\rangle+\sqrt{0.2}\lvert11\rangle$; measuring $R$ in the $Z$ basis leaves $A$ in the first ensemble, and in the $X$ basis in the second (verified in the first script). Schrödinger called this **steering**. By (2.5) the holder of $A$ cannot tell which was done.

This is also why item 1 of the Bridge holds. A reduced state of an entangled pair is sometimes called an *improper* mixture: it has the same $\rho$ as a classical ensemble, but quantum mechanics supplies no fact about which pure state $A$ "really" has, since any such assignment would depend on a choice not yet made at $R$. (Whether something beyond the quantum state fixes more is the hidden-variable question of Section 5.)

## 4. Entropy

### 4.1 Von Neumann entropy

$$
S(\rho)=-\operatorname{Tr}\rho\ln\rho=-\sum_k\lambda_k\ln\lambda_k, \tag{4.1}
$$

**Symbols**

- $S(\rho)$: von Neumann entropy (nats; divide by $\ln2$ for bits)
- $\lambda_k$: eigenvalues of $\rho$, with $0\ln0\equiv0$ (dimensionless)

It is the Shannon entropy of the eigenvalue distribution. $S=0$ if and only if the state is pure; $S\le\ln d$ with equality only for $\mathbb 1/d$; $S$ is unchanged by unitaries, and additive for product states, $S(\rho_A\otimes\rho_B)=S(\rho_A)+S(\rho_B)$. For the thermal state (1.4), $k_BS$ is the thermodynamic entropy. For a qubit, from (1.6),

$$
S=h\!\left(\frac{1+r}{2}\right),\qquad h(x)=-x\ln x-(1-x)\ln(1-x). \tag{4.2}
$$

**Symbols**

- $h(x)$: binary entropy function (nats)

### 4.2 Entanglement entropy

For a pure state of $AB$, (3.3) gives $S(\rho_A)=S(\rho_B)$, and this common value is the **entanglement entropy**

$$
S_E=-\sum_ks_k^2\ln s_k^2. \tag{4.3}
$$

**Symbols**

- $S_E$: entanglement entropy of a bipartite pure state (nats, or "ebits" when expressed in bits)

It vanishes for product states and equals $\ln d$ for maximally entangled states; a Bell pair has $\ln2$, one ebit. Its operational meaning is a theorem of Bennett, Bernstein, Popescu and Schumacher (1996): by local operations and classical communication, $n$ copies of $\lvert\Psi\rangle$ can be converted into $nS_E/\ln2$ Bell pairs, and back, with vanishing loss as $n\to\infty$. For pure bipartite states it is therefore *the* measure of entanglement (Module 15 gives the proof and the mixed-state complications). A typical pure state is highly entangled: for a state drawn at random from a $d_A\times d_B$ space with $d_A\le d_B$, the mean entropy is $\sum_{k=d_B+1}^{d_Ad_B}1/k-(d_A-1)/2d_B\approx\ln d_A-d_A/2d_B$ (conjectured by Page in 1993 and proved within the following two years by Foong and Kanno and by Sánchez-Ruiz), within half a nat of the maximum. The first script checks this formula by sampling; it returns in Module 28 as the Page curve.

Two inequalities organise the entropies of a general state $\rho_{AB}$:

$$
\lvert S(\rho_A)-S(\rho_B)\rvert\;\le\;S(\rho_{AB})\;\le\;S(\rho_A)+S(\rho_B). \tag{4.4}
$$

The right-hand inequality (subadditivity) holds classically too and is saturated by product states. The left-hand one (Araki–Lieb) replaces the classical statement $H(AB)\ge\max(H(A),H(B))$, which says that a whole is at least as uncertain as any part. Quantum states violate the classical version: a Bell pair has $S(\rho_{AB})=0$ and $S(\rho_A)=\ln2$. The conditional entropy $S(\rho_{AB})-S(\rho_B)$ can be negative, and when it is, the state is entangled. (Proofs of (4.4): Nielsen and Chuang, Section 11.3.) The converse fails: Section 10 exhibits entangled states with positive conditional entropy. The mutual information $I=S(\rho_A)+S(\rho_B)-S(\rho_{AB})$ of a Bell pair is $2\ln2$, twice the maximum for two classical bits; the factor of two is what superdense coding exploits (Section 8.2).

## 5. EPR and Bell's theorem

### 5.1 The EPR argument

Einstein, Podolsky and Rosen (1935) used an entangled state to argue that quantum mechanics is incomplete. In Bohm's spin version, a source emits two spin-½ particles in the singlet state and they fly apart to Alice and Bob. If Alice measures spin along $z$ and finds $+1$, she can predict with certainty that Bob will find $-1$ along $z$. If instead she measures along $x$, she can predict Bob's $x$ result. EPR assumed two things. *Locality*: nothing Alice does can disturb Bob's distant particle. *A criterion of reality*: a quantity whose value can be predicted with certainty without disturbing the system has a definite value before it is measured. Then Bob's particle must carry definite values of both its $z$ and its $x$ spin component, since either could have been predicted. No quantum state assigns both. EPR concluded that the state vector is an incomplete description, to be supplemented by further ("hidden") variables.

For thirty years this was regarded as a question of philosophy. Bell (1964) showed that it is a question of physics: the EPR premises constrain measurable correlations, and quantum mechanics violates the constraint.

### 5.2 Singlet correlations

Alice measures $\hat{\mathbf a}\cdot\boldsymbol\sigma$ and Bob $\hat{\mathbf b}\cdot\boldsymbol\sigma$ on the singlet, each obtaining $\pm1$. The singlet has zero total spin, $(\boldsymbol\sigma_A+\boldsymbol\sigma_B)\lvert\Psi^-\rangle=0$, so an operator $\hat{\mathbf b}\cdot\boldsymbol\sigma$ acting on $B$ can be replaced by $-\hat{\mathbf b}\cdot\boldsymbol\sigma$ acting on $A$. Using $\rho_A=\mathbb 1/2$ and $(\hat{\mathbf a}\cdot\boldsymbol\sigma)(\hat{\mathbf b}\cdot\boldsymbol\sigma)=\hat{\mathbf a}\cdot\hat{\mathbf b}\,\mathbb 1+i(\hat{\mathbf a}\times\hat{\mathbf b})\cdot\boldsymbol\sigma$,

$$
E(\hat{\mathbf a},\hat{\mathbf b})\equiv\langle\Psi^-\vert(\hat{\mathbf a}\cdot\boldsymbol\sigma)\otimes(\hat{\mathbf b}\cdot\boldsymbol\sigma)\vert\Psi^-\rangle
=-\operatorname{Tr}\bigl[\tfrac12(\hat{\mathbf a}\cdot\boldsymbol\sigma)(\hat{\mathbf b}\cdot\boldsymbol\sigma)\bigr]=-\hat{\mathbf a}\cdot\hat{\mathbf b}=-\cos\theta_{ab}. \tag{5.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\hat{\mathbf a}$, $\hat{\mathbf b}$ | unit vectors: Alice's and Bob's measurement directions ("settings") | dimensionless |
| $E(\hat{\mathbf a},\hat{\mathbf b})$ | correlation: the mean of the product of the two $\pm1$ outcomes | dimensionless, in $[-1,1]$ |
| $\theta_{ab}$ | angle between $\hat{\mathbf a}$ and $\hat{\mathbf b}$ | rad |

Each outcome alone is random, $\langle\hat{\mathbf a}\cdot\boldsymbol\sigma\otimes\mathbb 1\rangle=0$, because $\rho_A=\mathbb 1/2$. The joint distribution of the outcomes $A,B=\pm1$ follows from the projectors $\tfrac12(\mathbb 1+A\,\hat{\mathbf a}\cdot\boldsymbol\sigma)$:

$$
P(A,B\mid\hat{\mathbf a},\hat{\mathbf b})=\tfrac14\bigl(1-AB\,\hat{\mathbf a}\cdot\hat{\mathbf b}\bigr). \tag{5.2}
$$

**Symbols**

- $A$, $B$: Alice's and Bob's outcomes, each $+1$ or $-1$ (dimensionless)

For photon polarisation an analyser at angle $\alpha$ in real space corresponds to the Bloch direction at angle $2\alpha$ (Module 02), so for the state $(\lvert HH\rangle+\lvert VV\rangle)/\sqrt2$ the correlation is $E=\cos2(\alpha-\beta)$, with $\alpha$, $\beta$ the two analyser angles.

### 5.3 Local hidden-variable models

Bell's formalisation of the EPR world view: each pair carries some variables $\lambda$, and the outcomes are generated locally from them. A **local hidden-variable (LHV) model** is any model of the form

$$
P(A,B\mid\hat{\mathbf a},\hat{\mathbf b})=\int d\lambda\;\varrho(\lambda)\;P_A(A\mid\hat{\mathbf a},\lambda)\;P_B(B\mid\hat{\mathbf b},\lambda). \tag{5.3}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\lambda$ | hidden variables: anything at all in the common past of the two measurements | arbitrary |
| $\varrho(\lambda)$ | probability density of $\lambda$ (written $\varrho$ to distinguish it from the density operator) | inverse units of $\lambda$ |
| $P_A(A\mid\hat{\mathbf a},\lambda)$ | probability of Alice's outcome given her setting and $\lambda$; $P_B$ likewise | dimensionless |

Three assumptions are built in.

1. **Locality (factorisation).** Given $\lambda$, Alice's outcome probabilities depend on her setting only, not on Bob's setting or outcome, and vice versa. All correlation is carried by $\lambda$.
2. **Measurement independence.** $\varrho(\lambda)$ does not depend on $\hat{\mathbf a},\hat{\mathbf b}$: the settings can be chosen independently of whatever determines the outcomes.
3. **Nothing else.** $\lambda$ may be of any nature and dimension, may include the quantum state, and the response functions may be stochastic. Determinism is not assumed; it is the special case in which $P_A$ and $P_B$ take only the values 0 and 1.

One further premise is so natural that it is seldom listed: each measurement has a single definite outcome, so that $P(A,B\mid\hat{\mathbf a},\hat{\mathbf b})$ is the distribution of something that happened. The many-worlds interpretation denies this premise, which is how it keeps local dynamics without contradicting the theorem (Module 29).

An example is Bell's own model for the singlet. Let $\lambda$ be a unit vector distributed uniformly over the sphere, and

$$
A=\operatorname{sgn}(\hat{\mathbf a}\cdot\boldsymbol\lambda),\qquad B=-\operatorname{sgn}(\hat{\mathbf b}\cdot\boldsymbol\lambda)\quad\Longrightarrow\quad E_{\text{LHV}}=-1+\frac{2\theta_{ab}}{\pi}. \tag{5.4}
$$

**Symbols**

- $\boldsymbol\lambda$: hidden unit vector carried by both particles (dimensionless)

(The two signs differ when $\boldsymbol\lambda$ lies in the lune between the planes normal to $\hat{\mathbf a}$ and $\hat{\mathbf b}$, a fraction $\theta_{ab}/\pi$ of the sphere.) This model reproduces the perfect anticorrelation at $\theta_{ab}=0$ that EPR relied on, the absence of correlation at $90^\circ$, and the uniform marginals. It differs from (5.1) at intermediate angles: a straight line instead of a cosine. The question is whether some cleverer model could match the cosine.

### 5.4 The CHSH inequality

Alice chooses between two settings $\hat{\mathbf a}_0,\hat{\mathbf a}_1$ and Bob between $\hat{\mathbf b}_0,\hat{\mathbf b}_1$. Write $E_{xy}=E(\hat{\mathbf a}_x,\hat{\mathbf b}_y)$ and define (Clauser, Horne, Shimony and Holt 1969)

$$
S=E_{00}+E_{01}+E_{10}-E_{11}. \tag{5.5}
$$

**Symbols**

- $x,y\in\{0,1\}$: labels of Alice's and Bob's choice of setting in a given trial
- $E_{xy}$: correlation of the two outcomes, defined as in (5.1), for the setting pair $(x,y)$ (dimensionless, in $[-1,1]$)
- $S$: CHSH parameter (dimensionless)

**Theorem.** Every LHV model (5.3) satisfies $\lvert S\rvert\le2$.

*Proof.* Define the local mean responses $\bar A_x(\lambda)=\sum_{A=\pm1}A\,P_A(A\mid\hat{\mathbf a}_x,\lambda)$ and $\bar B_y(\lambda)$ similarly; each lies in $[-1,1]$. By factorisation, $E_{xy}=\int d\lambda\,\varrho(\lambda)\,\bar A_x(\lambda)\bar B_y(\lambda)$, and by measurement independence the same $\varrho$ appears in all four, so

$$
S=\int d\lambda\;\varrho(\lambda)\,\Bigl[\bar A_0(\bar B_0+\bar B_1)+\bar A_1(\bar B_0-\bar B_1)\Bigr].
$$

For each $\lambda$ the bracket is bounded in magnitude by $\lvert\bar B_0+\bar B_1\rvert+\lvert\bar B_0-\bar B_1\rvert=2\max(\lvert\bar B_0\rvert,\lvert\bar B_1\rvert)\le2$. Averaging a quantity bounded by 2 with a probability density gives $\lvert S\rvert\le2$. $\blacksquare$

**Symbols**

- $\bar A_x(\lambda)$, $\bar B_y(\lambda)$: mean outcome on each side for setting $x$ or $y$ and hidden variable $\lambda$ (dimensionless, in $[-1,1]$)

In the deterministic case the argument is even shorter: $A_0,A_1,B_0,B_1$ are each $\pm1$, so one of $B_0+B_1$ and $B_0-B_1$ is zero and the other is $\pm2$, and the bracket equals $\pm2$ for every $\lambda$. What quantum mechanics does not supply is the starting point: values, or local response functions, for all four of $A_0,A_1,B_0,B_1$ defined for the same pair, although only one setting per side is ever measured on it.

**Quantum mechanics violates the bound.** Take coplanar settings at angles $0$ and $\pi/2$ for Alice and $\pi/4$ and $-\pi/4$ for Bob. Three of the pairs are $\pi/4$ apart and the fourth, $(\hat{\mathbf a}_1,\hat{\mathbf b}_1)$, is $3\pi/4$ apart, so by (5.1)

$$
S=-3\cos\frac{\pi}{4}+\cos\frac{3\pi}{4}=-2\sqrt2\approx-2.828 .
$$

No LHV model reproduces the predictions of quantum mechanics for the singlet. This is Bell's theorem. Bell's model (5.4) gives $S=-2$ at these settings, on the boundary.

An equivalent formulation is the **CHSH game**. Alice and Bob receive random bits $x,y$ and return bits $a,b$ (with $A=(-1)^a$, $B=(-1)^b$); they win if $a\oplus b=x\wedge y$. The winning probability is $\tfrac12+S/8$, so LHV strategies win at most 75% of the time and the quantum strategy $\cos^2(\pi/8)=85.4\%$. Several loophole-free experiments (Hensen et al. 2015 among them) are analysed as a count of wins; the photonic ones of 2015 used the closely related Clauser–Horne and Eberhard inequalities, which are written in terms of detection probabilities.

### 5.5 Tsirelson's bound

Is $2\sqrt2$ the largest quantum value? Let $A_0,A_1$ be any observables of Alice with eigenvalues $\pm1$, and $B_0,B_1$ any of Bob, in any dimension. The **Bell operator** is

$$
\mathcal B=A_0\otimes(B_0+B_1)+A_1\otimes(B_0-B_1),\qquad S=\operatorname{Tr}(\rho\,\mathcal B). \tag{5.6}
$$

**Symbols**

- $A_x$, $B_y$: Hermitian operators with $A_x^2=\mathbb 1$, $B_y^2=\mathbb 1$, acting on Alice's and Bob's systems (dimensionless). From here to the end of this subsection $A_x$, $B_y$ denote operators, not the outcomes of Section 5.2
- $\mathcal B$: Bell operator (dimensionless)
- $\rho$: any state of the two systems

Squaring, and using $A_x^2=B_y^2=\mathbb 1$,

$$
\mathcal B^2=4\,\mathbb 1\otimes\mathbb 1-[A_0,A_1]\otimes[B_0,B_1]. \tag{5.7}
$$

(No new symbols. The terms $(B_0\pm B_1)^2=2\pm\{B_0,B_1\}$ sum to 4; the cross terms give $A_0A_1(B_0+B_1)(B_0-B_1)+A_1A_0(B_0-B_1)(B_0+B_1)=-[A_0,A_1][B_0,B_1]$.) Each commutator has operator norm at most 2 (it is a difference of two products of operators of norm 1), so $\lVert\mathcal B^2\rVert\le4+2\times2=8$, and since $S^2=\langle\mathcal B\rangle^2\le\langle\mathcal B^2\rangle$,

$$
\lvert S\rvert\le2\sqrt2
$$

for every quantum state and every choice of measurements (Tsirelson 1980). Equation (5.7) also shows where the violation comes from. If either party's observables commute, $\mathcal B^2=4$ and $\lvert S\rvert\le2$: **a Bell violation needs non-commuting measurements on both sides**, as well as an entangled state.

The bound is not forced by relativity. Hypothetical correlations with $E_{00}=E_{01}=E_{10}=1$, $E_{11}=-1$ and uniform marginals give $S=4$ and still do not allow signalling (Popescu and Rohrlich 1994). Why nature stops at $2\sqrt2$ is discussed in Module 15.

### 5.6 Loopholes and statistics

A real experiment estimates each $E_{xy}$ from $N_{xy}$ trials as the sample mean of $AB$. Each product is $\pm1$ with mean $E_{xy}$ and variance $1-E_{xy}^2$, so

$$
\sigma_S^2=\sum_{x,y}\frac{1-E_{xy}^2}{N_{xy}}. \tag{5.8}
$$

**Symbols**

- $N_{xy}$: number of trials with settings $(x,y)$ (dimensionless)
- $\sigma_S$: standard error of the estimate of $S$ (dimensionless)

An experimental violation refutes LHV models only as far as the experiment enforces the assumptions of (5.3). The gaps are called loopholes.

- **Locality loophole.** If a signal at light speed could carry Alice's setting to Bob's apparatus before his outcome is fixed, factorisation is not enforced. Closing it requires the choice of setting on one side and the completion of the measurement on the other to be space-like separated: fast, unpredictable switching and a large baseline.
- **Detection (fair-sampling) loophole.** If many pairs go undetected and $S$ is computed from coincidences only, a local model can let $\lambda$ decide which pairs are detected, depending on the setting, and fake a violation (Problem 12). To see what efficiency is needed, assign the outcome $+1$ to every non-detection, which is a local rule, so the bound still applies to all trials. With detection efficiency $\eta$ per side and uniform marginals, $E'_{xy}=\eta^2E_{xy}+(1-\eta)^2$, and so $S'=\eta^2S+2(1-\eta)^2$. With $S=2\sqrt2$ this exceeds 2 only if $\eta>2/(1+\sqrt2)=82.8\%$ (Garg and Mermin 1987). Eberhard (1993) showed that weakly entangled states $\cos\theta\lvert00\rangle+\sin\theta\lvert11\rangle$ tolerate efficiencies down to $2/3$.
- **Freedom-of-choice loophole.** Measurement independence fails if the setting generators share a cause with $\lambda$. It can be made implausible (settings from independent quantum random number generators, from human choices, or from the light of distant quasars) but not excluded by logic: a "superdeterministic" universe in which settings and hidden variables are correlated from the start is untestable in this way.
- **Memory and statistics.** If the devices can remember earlier trials, the trials are not independent and (5.8) is not a valid error model. Modern analyses bound the probability that any LHV model, with memory, would produce the observed number of CHSH-game wins.

What a loophole-free violation establishes: no theory satisfying factorisation and measurement independence describes nature. Which of the two to give up, and what "locality" then means, depends on the interpretation and is taken up in [Module 29](../29-foundations-interpretations/README.md). What it does not establish is any means of sending signals faster than light (Section 7.2).

## 6. GHZ: Bell's theorem without inequalities

With three particles the conflict appears in perfect correlations, with no statistics (Greenberger, Horne and Zeilinger 1989; Mermin 1990). Take

$$
\lvert\text{GHZ}\rangle=\frac{\lvert000\rangle+\lvert111\rangle}{\sqrt2}. \tag{6.1}
$$

**Symbols**

- $\lvert\text{GHZ}\rangle$: Greenberger–Horne–Zeilinger state of three qubits, one held by each of three separated parties (dimensionless)

$X$ flips a qubit, and $Y\lvert0\rangle=i\lvert1\rangle$, $Y\lvert1\rangle=-i\lvert0\rangle$. So $X\otimes Y\otimes Y$ maps $\lvert000\rangle\to i^2\lvert111\rangle$ and $\lvert111\rangle\to(-i)^2\lvert000\rangle$, and

$$
XXX\,\lvert\text{GHZ}\rangle=+\lvert\text{GHZ}\rangle,\qquad
XYY\,\lvert\text{GHZ}\rangle=YXY\,\lvert\text{GHZ}\rangle=YYX\,\lvert\text{GHZ}\rangle=-\lvert\text{GHZ}\rangle. \tag{6.2}
$$

**Symbols**

- $XYY$: shorthand for $X\otimes Y\otimes Y$, and similarly for the others (dimensionless)

These are certainties. If two parties measure $Y$ and one $X$, the product of the three results is always $-1$, so any two results determine the third. By the EPR criterion each particle then carries predetermined values $x_i,y_i=\pm1$ for both measurements, with $x_1y_2y_3=y_1x_2y_3=y_1y_2x_3=-1$. Multiply the three: every $y_i$ appears squared, so $x_1x_2x_3=(-1)^3=-1$. Quantum mechanics says $XXX=+1$ with certainty. The local assignment is contradicted in every single run in which three $X$ measurements are made.

In inequality form, the Mermin operator $M=XXX-XYY-YXY-YYX$ has $\lvert\langle M\rangle\rvert\le2$ for LHV models and $\langle M\rangle=4$ for the GHZ state; the ratio grows exponentially with the number of particles. The three-photon test was done by Pan et al. (2000). The GHZ state is also the simplest example of entanglement that is not built from pairs: tracing out any one qubit leaves $\tfrac12(\lvert00\rangle\langle00\rvert+\lvert11\rangle\langle11\rvert)$, a classically correlated mixture with no entanglement at all.

## 7. No-cloning and no-signalling

### 7.1 No-cloning

**Theorem** (Wootters and Zurek 1982; Dieks 1982). No physical operation copies an unknown quantum state: there is no unitary $U$ and blank state $\lvert e\rangle$ with

$$
U\bigl(\lvert\psi\rangle\otimes\lvert e\rangle\bigr)=\lvert\psi\rangle\otimes\lvert\psi\rangle\quad\text{for all }\lvert\psi\rangle. \tag{7.1}
$$

*Proof.* Apply (7.1) to two states $\lvert\psi\rangle,\lvert\phi\rangle$ and take the inner product of the two equations. Unitarity preserves inner products, so $\langle\psi\vert\phi\rangle=\langle\psi\vert\phi\rangle^2$, which forces $\langle\psi\vert\phi\rangle$ to be 0 or 1. Only mutually orthogonal states can be copied by one machine. Including an ancilla ("the machine") in $\lvert e\rangle$ changes nothing in the argument. $\blacksquare$

**Symbols**

- $\lvert e\rangle$: fixed initial state of the blank copy, and of any auxiliary machine (dimensionless)

The CNOT gate is the explicit example: it copies $\lvert0\rangle\to\lvert00\rangle$ and $\lvert1\rangle\to\lvert11\rangle$, and by linearity sends $\alpha\lvert0\rangle+\beta\lvert1\rangle$ to $\alpha\lvert00\rangle+\beta\lvert11\rangle$, which is entangled and is not two copies. Classical information is orthogonal states, so it can be copied; quantum information cannot. Approximate copying is allowed: the best machine that treats all qubit states alike produces two copies each with fidelity $5/6$ to the input (Bužek and Hillery 1996; implemented in the third script). No-cloning is why an unknown state cannot be determined from a single specimen, why quantum error correction cannot use simple redundancy (Module 16), and why quantum key distribution is secure (Module 15).

### 7.2 No-signalling

Entangled outcomes are correlated however far apart the particles are. Can Alice use this to send Bob a message? Whatever Bob measures, his statistics are $\operatorname{Tr}(\rho_BM)$. Whatever Alice does to her particle, whether a unitary, a measurement in a basis of her choice or throwing it away, equation (2.5) and the line after it show that

$$
\rho_B\ \text{is unchanged by any operation on }A\text{ whose result is not communicated to Bob.} \tag{7.2}
$$

Alice's choice of measurement steers Bob's particle into one ensemble or another (Section 3.3), but all those ensembles have the same $\rho_B$ and are indistinguishable. Correlations appear only when the two records are brought together, which requires an ordinary signal. Quantum mechanics is non-local in Bell's sense and yet **no-signalling**: the tension with relativity is conceptual, never operational.

The two theorems of this section are linked. If Bob could clone his particle he could make many copies, measure them, and determine which ensemble he had been steered into, reading Alice's choice instantly. A proposal of this kind (Herbert 1982) is what prompted the no-cloning theorem.

## 8. Entanglement as a resource: three protocols

### 8.1 Teleportation

Alice holds a qubit $C$ in a state $\lvert\psi\rangle=\alpha\lvert0\rangle+\beta\lvert1\rangle$ that she does not know. She and Bob share a pair $AB$ in $\lvert\Phi^+\rangle$. Expanding the product and rewriting qubits $C,A$ in the Bell basis (2.4), using $\lvert00\rangle=(\lvert\Phi^+\rangle+\lvert\Phi^-\rangle)/\sqrt2$, $\lvert11\rangle=(\lvert\Phi^+\rangle-\lvert\Phi^-\rangle)/\sqrt2$, $\lvert01\rangle=(\lvert\Psi^+\rangle+\lvert\Psi^-\rangle)/\sqrt2$, $\lvert10\rangle=(\lvert\Psi^+\rangle-\lvert\Psi^-\rangle)/\sqrt2$:

$$
\begin{aligned}
\lvert\psi\rangle_C\lvert\Phi^+\rangle_{AB}
&=\tfrac{1}{\sqrt2}\bigl(\alpha\lvert000\rangle+\alpha\lvert011\rangle+\beta\lvert100\rangle+\beta\lvert111\rangle\bigr)\\
&=\tfrac12\Bigl[\lvert\Phi^+\rangle_{CA}\,\lvert\psi\rangle_B+\lvert\Phi^-\rangle_{CA}\,Z\lvert\psi\rangle_B+\lvert\Psi^+\rangle_{CA}\,X\lvert\psi\rangle_B+\lvert\Psi^-\rangle_{CA}\,XZ\lvert\psi\rangle_B\Bigr].
\end{aligned} \tag{8.1}
$$

**Symbols**

- $C$: the qubit to be teleported; $A$, $B$: Alice's and Bob's halves of the shared pair
- $\alpha,\beta$: unknown amplitudes with $\lvert\alpha\rvert^2+\lvert\beta\rvert^2=1$ (dimensionless)

No operation has been performed yet; (8.1) is an identity. The protocol (Bennett, Brassard, Crépeau, Jozsa, Peres and Wootters 1993) reads it off.

1. Alice measures $C$ and $A$ jointly in the Bell basis. In circuit form: a CNOT with $C$ as control and $A$ as target, a Hadamard gate on $C$, then a $Z$ measurement of both, giving bits $m_0m_1$ with $00,10,01,11$ corresponding to $\Phi^+,\Phi^-,\Psi^+,\Psi^-$. Each outcome has probability $\tfrac14$ whatever $\alpha,\beta$ are, so Alice learns nothing about the state.
2. Bob's qubit is now $X^{m_1}Z^{m_0}\lvert\psi\rangle$.
3. Alice sends the two bits to Bob by any classical channel.
4. Bob applies the correction

$$
Z^{m_0}X^{m_1}\,\bigl(X^{m_1}Z^{m_0}\lvert\psi\rangle\bigr)=\lvert\psi\rangle. \tag{8.2}
$$

**Symbols**

- $m_0,m_1\in\{0,1\}$: Alice's measurement results, sent to Bob (bits)

The accounting is instructive. No particle travels from Alice to Bob, only two bits. Those bits are uniformly random and carry no information about $\lvert\psi\rangle$, yet $\lvert\psi\rangle$ depends on two real numbers that would need infinitely many bits to specify. The original is destroyed, since $C$ ends up as half of a Bell state, so nothing has been cloned. Until the bits arrive, Bob's qubit is in the state $\mathbb 1/2$ by (7.2), so nothing travels faster than light. One Bell pair is consumed: **1 ebit + 2 classical bits → 1 qubit**.

With an imperfect pair $p\lvert\Phi^+\rangle\langle\Phi^+\rvert+(1-p)\mathbb 1/4$ the first term teleports perfectly and the second delivers $\mathbb 1/2$, so Bob receives $p\lvert\psi\rangle\langle\psi\rvert+(1-p)\mathbb 1/2$ and the fidelity is

$$
F=\langle\psi\vert\rho_{\text{out}}\vert\psi\rangle=\frac{1+p}{2}. \tag{8.3}
$$

**Symbols**

- $p$: weight of the Bell state in the shared resource, $0\le p\le1$ (dimensionless)
- $F$: fidelity of the output with the input (dimensionless)

Without entanglement the best Alice can do is measure her qubit and tell Bob what to prepare, with average fidelity $2/3$ (Massar and Popescu 1995). Teleportation beats that when $p>1/3$.

### 8.2 Superdense coding

The inverse trade (Bennett and Wiesner 1992). Alice and Bob share $\lvert\Phi^+\rangle$. To send two bits $b_1b_2$, Alice applies $Z^{b_1}X^{b_2}$ to her qubit, producing one of the four Bell states (Section 2.2), and sends her qubit to Bob. The four states are orthogonal, so Bob's Bell measurement recovers both bits with certainty: **1 ebit + 1 qubit → 2 classical bits**. A single qubit on its own can carry at most one bit (Holevo's bound, Module 15). Before Alice's qubit arrives, Bob's half is in $\mathbb 1/2$ whatever she encoded, and an eavesdropper who intercepts only the travelling qubit sees $\mathbb 1/2$ as well.

### 8.3 Entanglement swapping

Take two independent pairs, $\lvert\Phi^+\rangle_{12}$ and $\lvert\Phi^+\rangle_{34}$, and regroup the middle qubits:

$$
\lvert\Phi^+\rangle_{12}\lvert\Phi^+\rangle_{34}=\tfrac12\Bigl[\lvert\Phi^+\rangle_{14}\lvert\Phi^+\rangle_{23}+\lvert\Phi^-\rangle_{14}\lvert\Phi^-\rangle_{23}+\lvert\Psi^+\rangle_{14}\lvert\Psi^+\rangle_{23}+\lvert\Psi^-\rangle_{14}\lvert\Psi^-\rangle_{23}\Bigr]. \tag{8.4}
$$

**Symbols**

- subscripts 1 to 4: labels of the four qubits; $\lvert\Phi^+\rangle_{14}$ is a Bell state of qubits 1 and 4

(Write the left side as $\tfrac12\sum_{ij}\lvert i\rangle_1\lvert ij\rangle_{23}\lvert j\rangle_4$ and expand $\lvert ij\rangle_{23}$ in the Bell basis, whose coefficients are real.) A Bell measurement on qubits 2 and 3 therefore leaves qubits 1 and 4 in a known Bell state, although they have never interacted and may never have been near each other (Żukowski, Zeilinger, Horne and Ekert 1993). It is teleportation of one half of an entangled pair. Without the measurement result, $\rho_{14}=\mathbb 1/4$ and there is no correlation to see. Two uses recur below: the measurement result *heralds* that entanglement is present, which removes the detection loophole from Bell tests on distant matter qubits, and chains of swaps extend entanglement over distances where direct transmission loses too many photons (quantum repeaters). For noisy pairs of the form used in (8.3), the Bell-state weights multiply:

$$
p_{14}=p_{12}\,p_{34}. \tag{8.5}
$$

**Symbols**

- $p_{12},p_{34}$: Bell-state weights of the input pairs; $p_{14}$: that of the swapped pair (dimensionless)

Quality therefore degrades geometrically with the number of links unless the pairs are purified first (Module 15).

## 9. How entangled states are made

Entanglement is not exotic: two systems that interact generally become entangled, and the ground states of helium and of the hydrogen molecule are singlets (Module 11). The experimental difficulty is to produce entanglement between subsystems that can then be separated, addressed one at a time and protected from the environment.

**Photons: spontaneous parametric down-conversion (SPDC).** In a crystal with a second-order optical nonlinearity a pump photon occasionally splits into two photons of lower frequency, subject to

$$
\omega_p=\omega_s+\omega_i,\qquad \mathbf k_p=\mathbf k_s+\mathbf k_i . \tag{9.1}
$$

**Symbols**

- $\omega_p,\omega_s,\omega_i$: angular frequencies of the pump, "signal" and "idler" photons (rad/s)
- $\mathbf k_p,\mathbf k_s,\mathbf k_i$: their wavevectors inside the crystal (rad/m)

These are the resonance conditions of a three-wave interaction, the same as for resonant triads in nonlinear wave physics; the second (phase matching) is met by using birefringence or periodic poling to compensate dispersion. In type-II phase matching the two photons have orthogonal polarisations and emerge on two cones; along the two lines where the cones intersect one cannot tell which photon is which, and the state is $(\lvert HV\rangle+e^{i\varphi}\lvert VH\rangle)/\sqrt2$ (Kwiat et al. 1995, with a 351 nm pump and 702 nm pairs, violating CHSH by about 100 standard deviations in minutes). Modern sources pump periodically poled crystals at 405 nm inside a Sagnac loop to produce 810 nm pairs. The process is weak, of order $10^{-10}$ collected pairs per pump photon or less in a bulk crystal, and random: the output is mostly vacuum, with a small amplitude for one pair and a smaller one for two. Pairs are identified after the fact by coincident detection, and losses mean that most photons arrive without their partner. That is why photonic Bell tests struggled for decades with the detection loophole while closing the locality loophole easily.

**Trapped ions.** Two long-lived internal states of an ion form the qubit, and the ions in a trap share collective vibrational modes at MHz frequencies, the normal modes of a short Coulomb chain. A laser field with two frequencies tuned near the sidebands of one mode drives $\lvert00\rangle\leftrightarrow\lvert11\rangle$ through intermediate states with one phonon, and at the moment the motion returns to its starting point the internal states have undergone (Sørensen and Mølmer 1999)

$$
U_{\text{MS}}=e^{-i\frac{\pi}{4}X\otimes X}=\frac{\mathbb 1-iX\otimes X}{\sqrt2},\qquad U_{\text{MS}}\lvert00\rangle=\frac{\lvert00\rangle-i\lvert11\rangle}{\sqrt2}. \tag{9.2}
$$

**Symbols**

- $U_{\text{MS}}$: Mølmer–Sørensen entangling gate (dimensionless)

The entanglement is deterministic, and state detection by fluorescence is nearly perfect, so ions closed the detection loophole first (Rowe et al. 2001), though with the ions micrometres apart. Two-qubit gate fidelities of 99.9% were reported in 2016 (Ballance et al.; Gaebler et al.); a 2025 preprint (Hughes et al., arXiv:2510.17286) estimates an error below $10^{-4}$, that is 99.99%; as far as this author could establish it had not appeared in a journal at the time of writing (December 2026).

**Superconducting circuits.** A transmon is an LC oscillator made anharmonic by a Josephson junction, with a transition near 5 GHz ($h\nu/k_B=0.24$ K) operated at about 15 mK. Two transmons coupled through a capacitor or a tunable coupler exchange an excitation, $\lvert01\rangle\leftrightarrow\lvert10\rangle$, exactly as the coupled two-level system of Module 02 does; stopping halfway gives $(\lvert01\rangle-i\lvert10\rangle)/\sqrt2$ in tens of nanoseconds. A Bell violation with superconducting qubits (of an earlier design, the phase qubit) was reported in 2009 by Ansmann et al., with the qubits millimetres apart.

**Remote matter qubits.** To entangle stationary qubits in different laboratories, each is first entangled with a photon it emits; the photons meet at a beam splitter, and a suitable detection pattern is a Bell measurement that swaps the entanglement onto the matter qubits, as in (8.4). The success probability per attempt is small, but success is announced. This "event-ready" scheme was used with ions (Moehring et al. 2007), nitrogen-vacancy centres in diamond (Hensen et al. 2015) and single atoms (Rosenfeld et al. 2017). Storz et al. (2023) instead sent a microwave photon between two superconducting qubits through 30 m of waveguide cooled to millikelvin temperatures.

The current state of the hardware belongs to Module 16. As one indication of scale: a 2025 preprint from IBM (Javadi-Abhari et al., arXiv:2510.09520) reports a GHZ state of 120 superconducting qubits with fidelity $0.56\pm0.03$, obtained with error detection and post-selection of 28% of the runs. A fidelity above $\tfrac12$ certifies entanglement of all the qubits (Section 10.4).

## 10. Detecting entanglement in mixed states

### 10.1 Separable and entangled mixed states

For pure states, entangled means not a product. For mixed states the definition must allow for classical correlation. A state is **separable** if it is a mixture of product states (Werner 1989),

$$
\rho_{AB}=\sum_kp_k\,\rho_A^{(k)}\otimes\rho_B^{(k)},\qquad p_k\ge0,\ \sum_kp_k=1, \tag{10.1}
$$

**Symbols**

- $\rho_A^{(k)}$, $\rho_B^{(k)}$: density operators of $A$ and $B$ (dimensionless)
- $p_k$: probabilities (dimensionless)

and **entangled** otherwise. A separable state can be prepared by two parties who share only classical randomness: draw $k$, prepare $\rho_A^{(k)}$ and $\rho_B^{(k)}$ locally. It can be strongly correlated. The state $\tfrac12(\lvert00\rangle\langle00\rvert+\lvert11\rangle\langle11\rvert)$ has perfectly correlated $Z$ outcomes and is separable; its $X$ outcomes are uncorrelated, whereas those of $\lvert\Phi^+\rangle$ are perfectly correlated too. Since (10.1) is a hidden-variable model with $\lambda=k$, separable states never violate a Bell inequality.

Deciding whether a given $\rho_{AB}$ can be written as (10.1) is hard in general (NP-hard as the dimension grows; Gurvits 2003), because the decomposition, if it exists, is one of infinitely many ensembles. For two qubits there is a complete answer.

### 10.2 Werner states

The standard test case mixes the singlet with white noise:

$$
\rho_W(p)=p\,\lvert\Psi^-\rangle\langle\Psi^-\rvert+(1-p)\,\frac{\mathbb 1}{4}
=\frac14\Bigl(\mathbb 1\otimes\mathbb 1-p\,(X\otimes X+Y\otimes Y+Z\otimes Z)\Bigr),\qquad 0\le p\le1. \tag{10.2}
$$

**Symbols**

- $p$: singlet weight, or *visibility* (dimensionless)

The second form follows from $\lvert\Psi^-\rangle\langle\Psi^-\rvert=\tfrac14(\mathbb 1-XX-YY-ZZ)$, which holds because the singlet is the simultaneous eigenstate of $XX$, $YY$, $ZZ$ with eigenvalue $-1$. The correlations are those of the singlet scaled by $p$: $E(\hat{\mathbf a},\hat{\mathbf b})=-p\,\hat{\mathbf a}\cdot\hat{\mathbf b}$, so $p$ is the fringe visibility an experimentalist measures. The overlap with the singlet is $\langle\Psi^-\vert\rho_W\vert\Psi^-\rangle=(1+3p)/4$. For which $p$ is $\rho_W$ entangled?

### 10.3 The partial-transpose criterion

The **partial transpose** transposes the indices of one subsystem only:

$$
\langle mn\vert\rho^{T_B}\vert m'n'\rangle=\langle mn'\vert\rho\vert m'n\rangle. \tag{10.3}
$$

**Symbols**

- $\rho^{T_B}$: partial transpose of $\rho$ with respect to $B$ (dimensionless)

For a separable state, $\rho^{T_B}=\sum_kp_k\rho_A^{(k)}\otimes(\rho_B^{(k)})^T$, and the transpose of a density matrix is a density matrix, so $\rho^{T_B}\ge0$. Hence **a negative eigenvalue of $\rho^{T_B}$ proves entanglement** (Peres 1996). The eigenvalues of $\rho^{T_B}$ do not depend on the basis or on which party is transposed. For two qubits, and for a qubit with a qutrit, the criterion is also sufficient: a state is separable if and only if its partial transpose is positive (M., P. and R. Horodecki 1996). In higher dimensions there are entangled states with positive partial transpose, called bound entangled (Module 15). Physically, transposition is complex conjugation of $\rho$, which up to a unitary is time reversal (Module 10). Time reversal of one subsystem alone maps separable states to states, but applied to half of an entangled pair it can produce something that is not a state.

For the Werner state, transposing $B$ changes the sign of $Y\otimes Y$ only. Since $\tfrac14(\mathbb 1+XX-YY+ZZ)=\lvert\Phi^+\rangle\langle\Phi^+\rvert$, (10.2) gives $\rho_W^{T_B}=\tfrac14(1+p)\mathbb 1-p\lvert\Phi^+\rangle\langle\Phi^+\rvert$, with eigenvalues

$$
\frac{1+p}{4}\ \ (\text{three times}),\qquad \frac{1-3p}{4}. \tag{10.4}
$$

**The Werner state is entangled if and only if $p>1/3$.** The "only if" can be seen directly: averaging over the six directions $\hat{\mathbf n}=\pm\hat{\mathbf x},\pm\hat{\mathbf y},\pm\hat{\mathbf z}$,

$$
\frac16\sum_{\hat{\mathbf n}}\lvert\uparrow_{\mathbf n}\rangle\langle\uparrow_{\mathbf n}\rvert\otimes\lvert\downarrow_{\mathbf n}\rangle\langle\downarrow_{\mathbf n}\rvert
=\frac16\sum_{\hat{\mathbf n}}\frac{\mathbb 1+\hat{\mathbf n}\cdot\boldsymbol\sigma}{2}\otimes\frac{\mathbb 1-\hat{\mathbf n}\cdot\boldsymbol\sigma}{2}=\rho_W(\tfrac13). \tag{10.5}
$$

**Symbols**

- $\lvert\uparrow_{\mathbf n}\rangle$, $\lvert\downarrow_{\mathbf n}\rangle$: eigenstates of $\hat{\mathbf n}\cdot\boldsymbol\sigma$ with eigenvalues $+1$ and $-1$ (dimensionless)

This is an explicit mixture of anti-aligned product states. Mixing in more white noise, which is itself separable, covers $p<1/3$. The sum of the magnitudes of the negative eigenvalues of $\rho^{T_B}$ is called the **negativity** $N$; here $N=\max\bigl(0,(3p-1)/4\bigr)$.

### 10.4 Concurrence and witnesses

**Concurrence.** For two qubits, Wootters (1998) gave a closed formula for the amount of entanglement. Define the spin-flipped state $\tilde\rho=(Y\otimes Y)\rho^*(Y\otimes Y)$, with the complex conjugate taken in the computational basis, and let $\mu_1\ge\mu_2\ge\mu_3\ge\mu_4$ be the square roots of the eigenvalues of $\rho\tilde\rho$. Then

$$
C(\rho)=\max(0,\ \mu_1-\mu_2-\mu_3-\mu_4). \tag{10.6}
$$

**Symbols**

- $\tilde\rho$: spin-flipped density matrix; $\rho^*$: complex conjugate of $\rho$ (dimensionless)
- $\mu_k$: square roots of the eigenvalues of $\rho\tilde\rho$, which are real and non-negative (dimensionless)
- $C$: concurrence, between 0 (separable) and 1 (Bell state) (dimensionless)

For a pure state $a\lvert00\rangle+b\lvert01\rangle+c\lvert10\rangle+d\lvert11\rangle$ it reduces to $C=2\lvert ad-bc\rvert=2s_1s_2$, twice the product of the Schmidt coefficients. The concurrence is zero exactly for separable states, and it determines the **entanglement of formation**, the minimum average entanglement entropy over all ensembles realising $\rho$:

$$
E_F(\rho)=h_2\!\left(\frac{1+\sqrt{1-C^2}}{2}\right),\qquad h_2(x)=-x\log_2x-(1-x)\log_2(1-x). \tag{10.7}
$$

**Symbols**

- $E_F$: entanglement of formation (ebits)
- $h_2$: binary entropy in bits

(The proof that (10.6)–(10.7) solve the minimisation is in Wootters' paper.) The Werner state is unchanged by the spin flip, so the $\mu_k$ are its eigenvalues $(1+3p)/4$ and $(1-p)/4$ three times, and $C=\max\bigl(0,(3p-1)/2\bigr)$.

**Witnesses.** Computing $\rho^{T_B}$ or $C$ requires the full density matrix: 15 real parameters for two qubits, obtained by state tomography. A cheaper test is an **entanglement witness**, an observable $W$ with $\operatorname{Tr}(W\sigma)\ge0$ for every separable $\sigma$ and $\operatorname{Tr}(W\rho)<0$ for some entangled $\rho$. Geometrically the separable states form a convex set, and $W$ defines a hyperplane with that set on one side; the separating-hyperplane theorem guarantees that every entangled state is detected by some witness. The standard example is

$$
W=\tfrac12\mathbb 1-\lvert\Psi^-\rangle\langle\Psi^-\rvert=\tfrac14\bigl(\mathbb 1+XX+YY+ZZ\bigr),\qquad \operatorname{Tr}(W\rho_W)=\frac{1-3p}{4}. \tag{10.8}
$$

**Symbols**

- $W$: entanglement witness (dimensionless Hermitian operator)

It is non-negative on product states because the overlap of a product state with any $\lvert\Psi\rangle$ is at most the largest Schmidt coefficient: $\lvert\langle a,b\vert\Psi\rangle\rvert=\lvert\sum_ks_k\langle a\vert u_k\rangle\langle b\vert v_k\rangle\rvert\le s_1$ by the Cauchy–Schwarz inequality, and $s_1^2=\tfrac12$ for the singlet. By convexity it is non-negative on all separable states. In words: **a fidelity with a Bell state above $\tfrac12$ proves entanglement.** The second form of (10.8) shows that only three correlations need be measured, in three local bases. The same argument for the GHZ state gives the fidelity threshold $\tfrac12$ quoted in Section 9.

### 10.5 Entangled is not the same as Bell-violating

Because the correlations of $\rho_W$ are $p$ times those of the singlet, its largest CHSH value is $S_{\max}=2\sqrt2\,p$, and it violates CHSH only for $p>1/\sqrt2\approx0.707$. For a general two-qubit state the result is (R., P. and M. Horodecki 1995)

$$
S_{\max}=2\sqrt{m_1+m_2}, \tag{10.9}
$$

**Symbols**

- $m_1,m_2$: the two largest eigenvalues of $T^{T}T$, where $T_{ij}=\operatorname{Tr}[\rho\,(\sigma_i\otimes\sigma_j)]$ is the $3\times3$ correlation matrix (dimensionless)

Werner states with $1/3<p\le1/\sqrt2$ are entangled and satisfy CHSH. More is true. Werner (1989) constructed an explicit LHV model reproducing *all* projective measurements on $\rho_W$ for $p\le1/2$, and later work, which ties the problem to the Grothendieck constant $K_G(3)$ through the critical visibility $p_c=1/K_G(3)$, extended this to $p\le0.6595$ (Acín, Gisin and Toner 2006), $p\le0.6829$ (Hirsch et al. 2017) and $p\le0.6875$ (Designolle et al. 2023). From the other side, Bell inequalities with many settings are violated for $p>0.6961$ (Designolle et al. 2023), a little below the CHSH threshold. These states are entangled, are useful for teleportation by (8.3), and yet every correlation experiment of the standard kind on them (projective measurements on one pair at a time) has a classical explanation. Entanglement is necessary for Bell nonlocality and not sufficient. The thresholds for the Werner state, in order:

| Property | Condition on $p$ |
|---|---|
| Entangled; negative partial transpose; $C>0$; teleportation fidelity above $2/3$ | $p>1/3$ |
| No LHV model for projective measurements exists | above a critical value $p_c=1/K_G(3)$, known (2023) to lie between 0.6875 and 0.6961 |
| Violates CHSH | $p>1/\sqrt2=0.7071$ |
| Negative conditional entropy $S(\rho_{AB})-S(\rho_A)<0$ | $p>0.7476$ |

The fourth script reproduces the first, third and fourth rows.

## Worked examples

### Worked example 1: the density matrix of the protons in a magnetometer

*Problem.* A proton precession magnetometer senses the Earth's field, $B=50\ \mu\text{T}$, with the protons of a water or kerosene sample at $T=293$ K. Write the equilibrium density matrix of one proton spin, and give its Bloch vector, purity and entropy.

*Solution.* With the field along $z$, $H=-\tfrac12\hbar\omega_LZ$, where $\omega_L=\gamma_p'B$ is the Larmor frequency of Module 05 and $\gamma_p'/2\pi=42.576$ MHz/T is the shielded proton gyromagnetic ratio. Equation (1.4) gives

$$
\rho_{\text{th}}=\frac{e^{xZ}}{2\cosh x}=\frac12\bigl(\mathbb 1+\tanh x\;Z\bigr),\qquad x=\frac{\hbar\omega_L}{2k_BT}. \tag{W1.1}
$$

**Symbols**

- $\omega_L$: Larmor angular frequency (rad/s); $\gamma_p'$: shielded proton gyromagnetic ratio ($\text{rad s}^{-1}\text{T}^{-1}$)
- $x$: ratio of half the Zeeman splitting to the thermal energy (dimensionless)

The Bloch vector is $\mathbf r=(0,0,\tanh x)$. Numerically $\omega_L/2\pi=2129$ Hz and $x=1.74\times10^{-10}$, so $r=1.74\times10^{-10}$. From (1.6) the purity is $\tfrac12(1+r^2)=\tfrac12+1.5\times10^{-20}$, and from (4.2), expanding $h(\tfrac12+\tfrac r2)\approx\ln2-r^2/2$, the entropy is short of its maximum $\ln 2$ by $1.5\times10^{-20}$ nat. The spin state is the maximally mixed state plus a correction of order $10^{-10}$.

*What to notice.* The whole signal comes from the tiny $\mathbf r$. One cubic centimetre of water contains $6.7\times10^{22}$ protons, and the net polarisation is equivalent to $6.7\times10^{22}\times1.74\times10^{-10}\approx1.2\times10^{13}$ fully aligned spins. This is why instruments prepolarise in a field of order 10 mT (which multiplies $r$ by 200) or use the Overhauser effect. A $\pi/2$ pulse rotates $\mathbf r$ into the transverse plane, where by (1.3) it precesses at $\omega_L$; the pickup coil senses the precessing magnetisation, which is proportional to $Nr$ for $N$ protons. Note also what the density matrix does *not* say. "A fraction $(1+r)/2$ of the spins are up and the rest are down" is one ensemble for (W1.1). "Every spin points in a random direction, with a slight bias towards $+z$" is another. They are the same state, and no measurement on the sample distinguishes them.

### Worked example 2: Schmidt coefficients of the state used in the NIST loophole-free test

*Problem.* Shalm et al. (2015) used photon pairs in the polarisation state $0.961\lvert HH\rangle+0.276\lvert VV\rangle$, deliberately far from maximally entangled. Find the Schmidt coefficients, the entanglement entropy, the concurrence and the largest attainable CHSH value. Why was this state chosen?

*Solution.* The state is already in Schmidt form (3.2), with $\lvert u_k\rangle,\lvert v_k\rangle\in\{\lvert H\rangle,\lvert V\rangle\}$. The quoted three-figure amplitudes have squares summing to 0.9997; normalising, $s_1^2=0.9238$ and $s_2^2=0.0762$. Then

$$
S_E=h(0.0762)=0.269\ \text{nat}=0.389\ \text{ebit},\qquad C=2s_1s_2=0.531 .
$$

For $\cos\theta\lvert00\rangle+\sin\theta\lvert11\rangle$ the correlation matrix of (10.9) is $T=\operatorname{diag}(\sin2\theta,-\sin2\theta,1)$, so $S_{\max}=2\sqrt{1+\sin^22\theta}=2\sqrt{1+C^2}=2.264$. Every entangled pure state of two qubits violates CHSH, since $C>0$ suffices.

*Why this state.* The overall detection efficiencies in that experiment were about 75%, below the 82.8% that a Bell state requires (Section 5.6). Eberhard's result is that as $\theta\to0$ the required efficiency falls towards $2/3$: with an unbalanced state the analyser angles can be chosen so that the terms of the inequality that are sensitive to lost photons are small, at the price of a smaller violation. The state with 0.39 ebit could close the detection loophole at 75% efficiency; the state with 1 ebit could not. Less entanglement gave a more robust demonstration of nonlocality, another sign that the two are different resources (Section 10.5).

### Worked example 3: significance of two Bell tests

*Problem.* (a) Aspect, Grangier and Roger (1982) measured $S=2.697\pm0.015$ with polarisation-entangled photon pairs from a calcium cascade (551.3 nm and 422.7 nm), using analyser angles $0^\circ,45^\circ$ on one side and $22.5^\circ,67.5^\circ$ on the other. Compare with the ideal value and state the significance. (b) Hensen et al. (2015) had only 245 trials and reported $S=2.42\pm0.20$. Reproduce the uncertainty and the significance.

*Solution.* (a) For the cascade photons the correlation is $E=\cos2(\alpha-\beta)$. Three of the analyser pairs differ by $22.5^\circ$ and one by $67.5^\circ$:

$$
S=3\cos45^\circ-\cos135^\circ=2\sqrt2=2.828 .
$$

The measured value is the ideal one scaled by a visibility $p=2.697/2.828=0.954$; the authors' own prediction, allowing for imperfect polarisers and finite collection angles, was $2.70\pm0.05$. The excess over the LHV bound is $(2.697-2)/0.015=46$ standard errors. Both loopholes were open: the analysers were static, and only a small fraction of the photons was detected. The third Orsay experiment (Aspect, Dalibard and Roger 1982) switched each photon between two analysers about every 10 ns, with the two sides 12 m apart (40 ns at light speed), and still found a violation, by 5 standard deviations.

(b) Model the four correlations as equal in magnitude, $\lvert E_{xy}\rvert=S/4=0.605$, with $N_{xy}\approx245/4$. Equation (5.8) gives

$$
\sigma_S=\sqrt{\frac{4\,(1-0.605^2)}{61.25}}=0.20,
$$

as reported. The violation is $(2.42-2)/0.20=2.1$ standard errors, which would be unremarkable were it not that this experiment closed all the loopholes at once: the two nitrogen-vacancy spins were 1.28 km apart (4.27 µs at light speed, within which each side generated its random setting and completed a 3.7 µs readout), and every heralded trial produced an outcome. With so few trials a Gaussian error bar is a poor summary. The better statement uses the CHSH game: 196 wins in 245 trials, where any LHV model wins each trial with probability at most $\tfrac34$. The binomial probability of at least 196 wins is $P=0.039$, in agreement with the published value. The second script reproduces 0.20 by repeating the 245-trial experiment 4000 times, and computes the binomial tail.

### Worked example 4: how entangled were the photons from the Micius satellite?

*Problem.* Yin et al. (2017) distributed photon pairs from a satellite to two ground stations 1203 km apart and measured $S=2.37\pm0.09$. Treating the received state as a Werner state, estimate its visibility, Bell-state fidelity, concurrence, entanglement of formation, and the fidelity with which it could teleport a qubit. Why a satellite?

*Solution.* From Section 10.5, $p=S/2\sqrt2=0.838$. Then

| Quantity | Formula | Value |
|---|---|---|
| Bell-state fidelity | $(1+3p)/4$ | 0.878 |
| Witness (10.8) | $(1-3p)/4$ | $-0.378$ |
| Concurrence | $(3p-1)/2$ | 0.757 |
| Entanglement of formation (10.7) | $h_2\bigl(\tfrac12(1+\sqrt{1-C^2})\bigr)$ | 0.665 ebit |
| Teleportation fidelity (8.3) | $(1+p)/2$ | 0.919 |

The CHSH violation is $(2.37-2)/0.09=4.1$ standard errors. The Werner model is an assumption: a CHSH value alone gives only a lower bound on the visibility for the particular settings used, and real noise is not isotropic. State tomography would be needed to do better.

*Why a satellite.* In optical fibre the loss is exponential in distance, about 0.2 dB/km at the best wavelength (1550 nm), so 1203 km costs 240 dB: one photon in $10^{24}$. In free space the loss is set by diffraction and grows only as the square of the distance, and above the first ten kilometres or so there is little air. The two downlinks together lost roughly 70 dB (the authors quote 64 to 82 dB over a pass), a gain of many orders of magnitude over fibre. Each photon still arrived with probability of order $10^{-3}$ to $10^{-4}$, so only about one pair per second was detected, and the detection loophole was wide open; the measurement settings were chosen quickly enough to close the locality loophole.

## Applications

**Bell tests, 1972–2023.** The table gives the experiments that mark the main steps. "Locality" and "detection" refer to the loopholes of Section 5.6.

| Year | Experiment | System and separation | Result | Loopholes closed |
|---|---|---|---|---|
| 1972 | Freedman and Clauser | Ca cascade photons | first violation, about 6 standard deviations | none |
| 1982 | Aspect, Grangier and Roger | Ca cascade photons, two-channel analysers | $S=2.697\pm0.015$ | none |
| 1982 | Aspect, Dalibard and Roger | as above, analysers switched, 12 m | violation by 5 standard deviations | locality, with periodic switching |
| 1998 | Weihs et al. (Innsbruck) | SPDC photons, 400 m, random settings | $S=2.73\pm0.02$ | locality |
| 2001 | Rowe et al. (NIST) | two trapped $^9\text{Be}^+$ ions, micrometres | $S=2.25\pm0.03$ | detection |
| 2013 | Giustina et al. (Vienna); Christensen et al. (Illinois) | SPDC photons, superconducting detectors | violation without the fair-sampling assumption | detection, for the first time with photons |
| 2015 | Hensen et al. (Delft) | electron spins in diamond, 1.3 km | $S=2.42\pm0.20$, $P=0.039$ | both |
| 2015 | Giustina et al. (Vienna) | SPDC photons, 58 m | $P=3.7\times10^{-31}$ | both |
| 2015 | Shalm et al. (NIST) | SPDC photons, about 185 m | $P=2.3\times10^{-7}$ | both |
| 2017 | Rosenfeld et al. (Munich) | two Rb atoms, 398 m | $S=2.221\pm0.033$ | both |
| 2023 | Storz et al. (ETH Zurich) | superconducting qubits, 30 m waveguide (33 m apart) | $S=2.0747\pm0.0033$, $P<10^{-108}$ | both |

The freedom-of-choice assumption has been pushed back by choosing settings from the colours of photons emitted by Milky Way stars (Handsteiner et al. 2017) and by quasars billions of years ago (Rauch et al. 2018), and from the choices of about 100,000 volunteers (BIG Bell Test 2018). The 2022 Nobel Prize in Physics went to Alain Aspect, John Clauser and Anton Zeilinger for experiments with entangled photons that established the violation of Bell inequalities and opened quantum information science. As of 2026 no experiment has contradicted the quantum predictions.

**Teleportation and swapping.** First demonstrated with photons in 1997 (Bouwmeester et al.), teleportation was done deterministically with trapped ions in 2004, over 143 km between two Canary Islands in 2012 (Ma et al.), and from a ground station to the Micius satellite at up to 1400 km in 2017 (Ren et al.), with average fidelity $0.80\pm0.01$ against the classical limit $2/3$. Within quantum processors it is a routine primitive (Module 16). Entanglement swapping between pairs that never coexisted, and between nodes of small quantum networks, has been demonstrated with photons, ions, atoms and diamond spins.

**Satellite links.** The Micius experiments (satellite launched 2016) are the reference results for space-based entanglement distribution: the 1203 km Bell test of Worked example 4, and in 2020 entanglement-based key distribution between stations 1120 km apart (Yin et al., *Nature* 582, 501). A 2025 report of key distribution over 12,900 km between China and South Africa with the microsatellite Jinan-1 used weak laser pulses and the satellite as a trusted relay, not entangled pairs.

**Device-independent protocols.** A loophole-free Bell violation certifies that the outcomes were not predetermined, whatever is inside the apparatus. This gives random numbers certified by physics (Bierhorst et al. 2018) and, in principle, cryptographic keys whose security does not depend on trusting the devices; proof-of-principle device-independent key distribution was reported in 2022 by groups using ions and atoms. Module 15 develops the theory.

**Sensing and geophysics.** No routine geophysical instrument today uses entanglement between separate sensors. Two things from this module do matter for instruments. First, the density matrix is the working description of every real sensor: thermal spin ensembles (Worked example 1), partially polarised light, and any quantum sensor losing coherence to its environment (Module 14). Second, entangled states of many particles can beat the shot-noise limit of independent particles, and squeezed light, a closely related non-classical resource, has been used in the LIGO gravitational-wave detectors since 2019; whether this reaches field gravimeters and clocks is the subject of [Module 17](../17-quantum-metrology-sensing/README.md). Satellite quantum links also share their hardware problems (microradian pointing, turbulence, precise orbit and timing knowledge) with satellite laser ranging and optical time transfer.

## Computational lab

Run the scripts from the repository root, for example `.venv/bin/python modules/13-density-matrices-entanglement/code/01_density_matrices_schmidt.py`. Each asserts its results against the formulas above.

**`01_density_matrices_schmidt.py`.** Builds the two ensembles of Section 1.4, checks that they give the same $\rho$ and that the matrix $W$ of (1.7) relating them is unitary (it is the Hadamard matrix), then *samples* 200,000 measurements along four axes from each and compares the frequencies with (1.6). Computes the thermal state of Worked example 1; implements the partial trace (2.2) and checks it against QuTiP; computes Schmidt decompositions by SVD and verifies (3.2)–(3.3); shows that measuring the purifying qubit in the $Z$ or $X$ basis steers the system into one ensemble or the other (3.5); and compares the mean entropy of 4000 random $4\times8$ states with Page's formula.

![Two ensembles with the same density matrix shown in a section of the Bloch ball, and the purity and entropy of a qubit as functions of the Bloch-vector length](figures/bloch_ensembles.png)

![Entanglement entropy against mixing angle, the Schmidt spectrum of a random state compared with the eigenvalues of its reduced state, and the distribution of entanglement entropy for random states with Page's average](figures/schmidt_entropy.png)

*Look for:* the two ensembles are different points on the sphere with the same centroid; the sampled frequencies agree to within their statistical error on every axis. *Try:* construct a three-member ensemble for the same $\rho$ and verify (1.7) by finding $W$; change the subsystem dimensions and watch the Page deficit $d_A/2d_B$.

**`02_chsh_bell_test.py`.** A simulated Bell experiment. Settings are drawn at random in each trial, outcomes are sampled from the quantum distribution (5.2) or generated by Bell's local model (5.4), and the same analysis code estimates $S$ and its error (5.8) for both. Enumerates the 16 deterministic local strategies, verifies (5.7), maximises the Bell operator numerically over all settings to recover $2\sqrt2$, repeats the 245-trial Delft experiment 4000 times, and checks the GHZ contradiction by exhausting all 64 local assignments.

![Singlet correlation compared with Bell's local model; the CHSH value against the step angle of the settings for both, with sampled points; and the distribution of S over repeated 245-trial experiments](figures/chsh_simulation.png)

*Look for:* in the middle panel the local model sits exactly on the bound $\lvert S\rvert=2$ over a range of angles and never crosses it, while the quantum curve $-3\cos\theta+\cos3\theta$ reaches $\pm2\sqrt2$. In the right panel, about 2% of 245-trial experiments on a state with true $S=2.42$ would have shown no violation. *Try:* replace Bell's model by any local rule you can invent and attempt to exceed 2; add detector inefficiency with post-selection (Problem 12).

**`03_teleportation_protocols.py`.** Teleports 2000 random states through the three-qubit circuit with sampled measurement outcomes and checks unit fidelity, uniform outcome statistics, and that Bob's state before the classical message is $\mathbb 1/2$. Verifies (8.3) for noisy resources, superdense coding for all four messages, entanglement swapping (8.4)–(8.5), and the cloning fidelities of Section 7.1.

![Teleportation fidelity against the visibility of the shared pair with the classical limit; frequencies of Alice's four outcomes; fidelity of the copies produced by a CNOT gate compared with the optimal universal cloner](figures/teleportation.png)

*Try:* remove Bob's correction for one of the four outcomes and predict the average fidelity before running; replace the resource by a non-maximally entangled pure state.

**`04_werner_ppt_concurrence.py`.** Computes for Werner states the partial-transpose spectrum (10.4), negativity, concurrence (10.6), entanglement of formation (10.7), witness value (10.8) and maximal CHSH value (10.9), each against its analytic form; checks (10.9) against a brute-force optimisation over settings for Werner states, random mixed states and a dephased Bell state; verifies the separable decomposition (10.5); and tests 20,000 random two-qubit mixed states to confirm that the partial-transpose criterion and the concurrence always agree.

![Werner-state entanglement measures against visibility with the thresholds 1/3, 1/sqrt(2) and 0.748 marked, and negativity against concurrence for random two-qubit states](figures/werner_entanglement.png)

*Look for:* the gap between $p=1/3$ and $p=1/\sqrt2$, where the state is entangled but satisfies CHSH. About three quarters of random two-qubit states (in the Hilbert–Schmidt measure) are entangled; the separable fraction is $8/33=0.2424$, a value conjectured by Slater from numerical work and for which a proof was published in 2024 (Huong and Khoi). *Try:* mix a Bell state with coloured noise, for example dephasing $\lvert\Phi^+\rangle\langle\Phi^+\rvert\to(1-q)\lvert\Phi^+\rangle\langle\Phi^+\rvert+q\lvert\Phi^-\rangle\langle\Phi^-\rvert$, and compare the thresholds (Problem 13).

## Common pitfalls

- **Reading a mixed state as "really in one of the states of the ensemble".** The ensemble is not unique (Section 1.4), and for a subsystem of an entangled pair there is no ensemble at all in the classical sense (Section 3.3).
- **Confusing superposition with mixture.** They differ in the coherences, which show up in any measurement not diagonal in the same basis.
- **Thinking that measuring one particle of a pair changes the other in a detectable way.** The reduced state of the other is unchanged (7.2). What changes is the state conditional on the result, and using the condition needs a classical message.
- **Equating correlation with entanglement.** Perfect correlation in one basis is classical. Entanglement shows in correlations in two or more incompatible bases at once.
- **Equating entanglement with Bell violation.** Werner states with $1/3<p\le0.6875$ are entangled and have a local model for all projective measurements.
- **"Bell's theorem assumes determinism" or "rules out hidden variables".** The derivation in Section 5.4 allows stochastic responses. What is excluded is the combination of factorisation and measurement independence; non-local hidden-variable theories such as Bohmian mechanics reproduce the predictions of non-relativistic quantum mechanics (Module 29).
- **Quoting a Bell violation without its loopholes.** Before 2015 every experiment relied on fair sampling or lacked space-like separation.
- **Forgetting the transpose in $\rho_B$,** or tracing over the wrong index. Test any partial-trace code on $\lvert0\rangle\langle0\rvert\otimes\lvert1\rangle\langle1\rvert$.
- **Taking a partial transpose for a physical operation.** It is a mathematical test; its output need not be a state.
- **Calling a non-separable classical field entangled** without qualification. The algebra is shared; nonlocality is not (Bridge, item 2).
- **Assuming teleportation moves matter, copies a state or is instantaneous.** It does none of these.

## Summary

| Equation | Meaning |
|---|---|
| $\rho=\sum_ip_i\lvert\psi_i\rangle\langle\psi_i\rvert$, $\ \langle A\rangle=\operatorname{Tr}(\rho A)$ | Density operator: all predictions for an ensemble or a subsystem (1.1), (1.2) |
| $i\hbar\,\dot\rho=[H,\rho]$ | Von Neumann equation; preserves the spectrum of $\rho$ (1.3) |
| $\rho=\tfrac12(\mathbb 1+\mathbf r\cdot\boldsymbol\sigma)$, $\ \lvert\mathbf r\rvert\le1$ | Bloch ball; purity $(1+r^2)/2$ (1.5), (1.6) |
| $\sqrt{q_j}\lvert\phi_j\rangle=\sum_iW_{ji}\sqrt{p_i}\lvert\psi_i\rangle$ | All ensembles of one $\rho$ are related by a unitary $W$ (1.7) |
| $(\rho_A)_{mm'}=\sum_n\langle mn\vert\rho_{AB}\vert m'n\rangle$ | Partial trace: the state of a subsystem (2.2) |
| $\lvert\Psi\rangle=\sum_ks_k\lvert u_k\rangle\lvert v_k\rangle$ | Schmidt decomposition, the SVD of the coefficient matrix (3.2) |
| $S(\rho)=-\operatorname{Tr}\rho\ln\rho$, $\ S_E=-\sum_ks_k^2\ln s_k^2$ | Von Neumann and entanglement entropy (4.1), (4.3) |
| $E(\hat{\mathbf a},\hat{\mathbf b})=-\hat{\mathbf a}\cdot\hat{\mathbf b}$ | Singlet correlation (5.1) |
| $\lvert E_{00}+E_{01}+E_{10}-E_{11}\rvert\le2$ | CHSH inequality for local hidden-variable models (5.5) |
| $\mathcal B^2=4-[A_0,A_1]\otimes[B_0,B_1]\ \Rightarrow\ \lvert S\rvert\le2\sqrt2$ | Tsirelson's bound (5.7) |
| $XXX=+1$, $\ XYY=YXY=YYX=-1$ on $\lvert\text{GHZ}\rangle$ | GHZ contradiction with local assignments (6.2) |
| $\langle\psi\vert\phi\rangle=\langle\psi\vert\phi\rangle^2$ | No-cloning: only orthogonal states can be copied (7.1) |
| $\operatorname{Tr}_A[(U_A\otimes\mathbb 1)\rho(U_A^\dagger\otimes\mathbb 1)]=\rho_B$ | No-signalling (2.5), (7.2) |
| $\lvert\psi\rangle_C\lvert\Phi^+\rangle_{AB}=\tfrac12\sum_{\text{Bell}}\lvert\beta\rangle_{CA}\,\sigma_\beta\lvert\psi\rangle_B$ | Teleportation identity; 1 ebit + 2 bits → 1 qubit (8.1) |
| $\rho_W=p\lvert\Psi^-\rangle\langle\Psi^-\rvert+(1-p)\mathbb 1/4$ | Werner state: entangled for $p>1/3$, violates CHSH for $p>1/\sqrt2$ (10.2) |
| $\rho^{T_B}\not\ge0\ \Rightarrow$ entangled | Partial-transpose criterion; also sufficient for two qubits (10.3) |
| $C=\max(0,\mu_1-\mu_2-\mu_3-\mu_4)$ | Concurrence of two qubits (10.6) |
| $\operatorname{Tr}(W\rho)<0$, $\ W=\tfrac12\mathbb 1-\lvert\Psi^-\rangle\langle\Psi^-\rvert$ | Entanglement witness: Bell-state fidelity above $\tfrac12$ (10.8) |

## Further reading

**Textbooks and lecture notes**

- M. A. Nielsen and I. L. Chuang, *Quantum Computation and Quantum Information* (Cambridge University Press, 2000). Sections 2.4–2.6 (density operator, Schmidt decomposition, purification, EPR and Bell), Section 1.3.7 (teleportation), Section 2.3 (superdense coding), Chapter 11 (entropy).
- J. Preskill, *Lecture Notes for Physics 229: Quantum Information and Computation* (Caltech, available online). Chapter 2 (density operators, ensembles, the Hughston–Jozsa–Wootters theorem) and Chapter 4 (entanglement, Bell inequalities, teleportation, dense coding).
- A. Peres, *Quantum Theory: Concepts and Methods* (Kluwer, 1993). Chapters 5 and 6: composite systems and Bell's theorem, by one of the authors of the teleportation paper.
- J. S. Bell, *Speakable and Unspeakable in Quantum Mechanics* (Cambridge University Press, 2nd edition 2004). The original papers, including the 1964 theorem, and still the clearest statement of what is assumed.

**Reviews**

- R. Horodecki, P. Horodecki, M. Horodecki and K. Horodecki, "Quantum entanglement", Rev. Mod. Phys. 81, 865 (2009), arXiv:quant-ph/0702225.
- N. Brunner, D. Cavalcanti, S. Pironio, V. Scarani and S. Wehner, "Bell nonlocality", Rev. Mod. Phys. 86, 419 (2014), arXiv:1303.2849.
- O. Gühne and G. Tóth, "Entanglement detection", Phys. Rep. 474, 1 (2009), arXiv:0811.2803.

**Foundational papers**

- A. Einstein, B. Podolsky and N. Rosen, Phys. Rev. 47, 777 (1935).
- J. S. Bell, "On the Einstein Podolsky Rosen paradox", Physics 1, 195 (1964).
- J. F. Clauser, M. A. Horne, A. Shimony and R. A. Holt, Phys. Rev. Lett. 23, 880 (1969).
- B. S. Cirel'son (Tsirelson), Lett. Math. Phys. 4, 93 (1980).
- D. M. Greenberger, M. A. Horne, A. Shimony and A. Zeilinger, Am. J. Phys. 58, 1131 (1990); N. D. Mermin, Phys. Rev. Lett. 65, 1838 (1990).
- W. K. Wootters and W. H. Zurek, Nature 299, 802 (1982); D. Dieks, Phys. Lett. A 92, 271 (1982).
- C. H. Bennett and S. J. Wiesner, Phys. Rev. Lett. 69, 2881 (1992); C. H. Bennett et al., Phys. Rev. Lett. 70, 1895 (1993); M. Żukowski, A. Zeilinger, M. A. Horne and A. K. Ekert, Phys. Rev. Lett. 71, 4287 (1993).
- L. P. Hughston, R. Jozsa and W. K. Wootters, Phys. Lett. A 183, 14 (1993); D. N. Page, Phys. Rev. Lett. 71, 1291 (1993).
- R. F. Werner, Phys. Rev. A 40, 4277 (1989); A. Peres, Phys. Rev. Lett. 77, 1413 (1996); M. Horodecki, P. Horodecki and R. Horodecki, Phys. Lett. A 223, 1 (1996); W. K. Wootters, Phys. Rev. Lett. 80, 2245 (1998).
- R. Horodecki, P. Horodecki and M. Horodecki, Phys. Lett. A 200, 340 (1995) (CHSH for mixed two-qubit states); A. Acín, N. Gisin and B. Toner, Phys. Rev. A 73, 062105 (2006), arXiv:quant-ph/0606138; F. Hirsch et al., Quantum 1, 3 (2017), arXiv:1609.06114; S. Designolle et al., Phys. Rev. Research 5, 043059 (2023), arXiv:2302.04721.
- A. Garg and N. D. Mermin, Phys. Rev. D 35, 3831 (1987); P. H. Eberhard, Phys. Rev. A 47, R747 (1993) (detection efficiency).

**Experiments**

- S. J. Freedman and J. F. Clauser, Phys. Rev. Lett. 28, 938 (1972).
- A. Aspect, P. Grangier and G. Roger, Phys. Rev. Lett. 49, 91 (1982); A. Aspect, J. Dalibard and G. Roger, Phys. Rev. Lett. 49, 1804 (1982).
- P. G. Kwiat et al., Phys. Rev. Lett. 75, 4337 (1995) (the type-II down-conversion source).
- G. Weihs et al., Phys. Rev. Lett. 81, 5039 (1998), arXiv:quant-ph/9810080; M. A. Rowe et al., Nature 409, 791 (2001); M. Giustina et al., Nature 497, 227 (2013); B. G. Christensen et al., Phys. Rev. Lett. 111, 130406 (2013).
- D. Bouwmeester et al., Nature 390, 575 (1997); J.-W. Pan et al., Nature 403, 515 (2000).
- B. Hensen et al., Nature 526, 682 (2015), arXiv:1508.05949; M. Giustina et al., Phys. Rev. Lett. 115, 250401 (2015), arXiv:1511.03190; L. K. Shalm et al., Phys. Rev. Lett. 115, 250402 (2015), arXiv:1511.03189.
- W. Rosenfeld et al., Phys. Rev. Lett. 119, 010402 (2017); S. Storz et al., Nature 617, 265 (2023).
- J. Yin et al., Science 356, 1140 (2017), arXiv:1707.01339; J.-G. Ren et al., Nature 549, 70 (2017), arXiv:1707.00934.
- A. Sørensen and K. Mølmer, Phys. Rev. Lett. 82, 1971 (1999); C. J. Ballance et al., Phys. Rev. Lett. 117, 060504 (2016); J. P. Gaebler et al., Phys. Rev. Lett. 117, 060505 (2016).
- D. L. Moehring et al., Nature 449, 68 (2007); M. Ansmann et al., Nature 461, 504 (2009); X.-S. Ma et al., Nature 489, 269 (2012); J. Yin et al., Nature 582, 501 (2020).
- J. Handsteiner et al., Phys. Rev. Lett. 118, 060401 (2017); D. Rauch et al., Phys. Rev. Lett. 121, 080403 (2018); The BIG Bell Test Collaboration, Nature 557, 212 (2018); P. Bierhorst et al., Nature 556, 223 (2018).
- The Nobel Committee for Physics, "Scientific background on the Nobel Prize in Physics 2022" (nobelprize.org): a careful short history of the Bell experiments.

**Other works cited in the text and problems**

- E. Schrödinger, Proc. Camb. Phil. Soc. 32, 446 (1936) (steering and the freedom in ensembles).
- C. H. Bennett, H. J. Bernstein, S. Popescu and B. Schumacher, Phys. Rev. A 53, 2046 (1996) (entanglement entropy as the conversion rate to Bell pairs).
- N. Gisin, Phys. Lett. A 154, 201 (1991) (every entangled pure state violates CHSH); S. Popescu and D. Rohrlich, Found. Phys. 24, 379 (1994); F. Verstraete and M. M. Wolf, Phys. Rev. Lett. 89, 170401 (2002).
- N. Herbert, Found. Phys. 12, 1171 (1982); V. Bužek and M. Hillery, Phys. Rev. A 54, 1844 (1996); S. Massar and S. Popescu, Phys. Rev. Lett. 74, 1259 (1995).
- H.-J. Briegel, W. Dür, J. I. Cirac and P. Zoller, Phys. Rev. Lett. 81, 5932 (1998) (quantum repeaters).
- L. Gurvits, arXiv:quant-ph/0303055 (2003) (deciding separability is NP-hard); S. K. Foong and S. Kanno, Phys. Rev. Lett. 72, 1148 (1994) and J. Sánchez-Ruiz, Phys. Rev. E 52, 5653 (1995) (proofs of Page's formula).
- A. Javadi-Abhari et al., arXiv:2510.09520 (2025) (120-qubit GHZ state); Hughes et al., arXiv:2510.17286 (2025) (trapped-ion two-qubit gate). Both were preprints when consulted (December 2026).
- E. A. Flinn, Proc. IEEE 53, 1874 (1965); J. E. Vidale, Bull. Seismol. Soc. Am. 76, 1393 (1986) (covariance-matrix polarisation analysis of seismograms).
