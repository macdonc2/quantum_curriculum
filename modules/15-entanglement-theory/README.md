# Module 15: Entanglement theory and quantum information

## Overview

[Module 13](../13-density-matrices-entanglement/README.md) established what entanglement is: a pure state of two systems is entangled when its Schmidt decomposition has more than one term, the entropy of either reduced state measures how much, and Bell's theorem shows that the resulting correlations cannot come from local hidden variables. This module asks the quantitative questions that follow. Which entangled states can be turned into which others by parties who can only act locally and talk on the telephone? How much entanglement does a noisy, mixed state contain, and is all of it usable? How is entanglement shared among three or more systems? Which entangled states are strong enough to violate a Bell inequality, and which are not? And what can the answers be used for?

The organising idea is that entanglement is a *resource*: something that cannot be created by a restricted class of operations (local operations and classical communication, LOCC) and that is consumed when it is used for teleportation, dense coding or key distribution. Once the restriction is fixed, the theory has the structure of thermodynamics: an ordering of states (majorisation), monotones that cannot increase (entanglement measures), reversible interconversion in the limit of many copies for pure states, and irreversibility for mixed states, of which bound entanglement is the extreme case. The mathematical tools are entropic inequalities: relative entropy and its monotonicity under channels, from which strong subadditivity, the Holevo bound and every capacity theorem descend.

The second half of the module applies these tools. Monogamy and multipartite entanglement (GHZ, W, graph states) lead into the error-correcting codes of [Module 16](../16-quantum-computation/README.md). The hierarchy entanglement ⊋ steering ⊋ Bell nonlocality, and contextuality, sharpen the no-go theorems that [Module 29](../29-foundations-interpretations/README.md) builds on. Continuous-variable entanglement connects to the squeezed states of [Module 04](../04-harmonic-oscillator/README.md) and to the sensing applications of [Module 17](../17-quantum-metrology-sensing/README.md). Quantum key distribution is the one technology in which entanglement theory has reached deployed systems, and it is treated with its security argument and its 2026 state of the art. The module closes with how entanglement is detected in the laboratory and with Page's theorem on random states, which is the starting point for [Module 27](../27-entanglement-in-field-theory/README.md) and [Module 28](../28-curved-spacetime-holography/README.md).

**Prerequisites.** [Module 13](../13-density-matrices-entanglement/README.md) (density operators, partial trace, Schmidt decomposition, von Neumann entropy, Bell and CHSH inequalities, teleportation) and [Module 14](../14-open-systems-decoherence/README.md) (quantum channels and Kraus operators, generalised measurements). Section 8 uses the ladder operators and squeezed states of [Module 04](../04-harmonic-oscillator/README.md).

**Learning objectives.** After this module you will be able to

- decide by majorisation whether one bipartite pure state can be converted into another by LOCC, compute the optimal success probability when it cannot, and construct the protocol;
- state and use the entropic inequalities (Klein, subadditivity, strong subadditivity, data processing, Holevo) and say what each channel capacity measures;
- compute negativity, concurrence and entanglement of formation, apply the partial-transpose and realignment criteria, and explain why a state can be entangled yet undistillable;
- use the Coffman–Kundu–Wootters inequality, distinguish the GHZ and W classes, and work with graph states through their stabilisers;
- place a given state in the hierarchy entangled, steerable, Bell-nonlocal, using Werner states as the reference family;
- prove the Kochen–Specker theorem with the Mermin–Peres square;
- describe two-mode squeezed states by their covariance matrix and test them with the Duan and Simon criteria;
- derive the BB84 error rate under an intercept-resend attack and the asymptotic key rate $1-2h(Q)$, explain device independence, and assess published distance and rate records;
- choose a practical method (tomography, witness, randomised measurement) for certifying entanglement in an experiment;
- derive the average purity of a random state and use Page's formula.

**Units and logarithms.** Everything in this module is dimensionless unless stated. Entropies are in **bits**: $\log$ means $\log_2$, and $S(\rho) = -\operatorname{Tr}\rho\log_2\rho$. The unit of bipartite entanglement is the **ebit**, the entanglement of one Bell pair. Page's formula in Section 10 is written in nats ($\ln$), as in the original, and converted. The binary entropy is $h(x) = -x\log_2x-(1-x)\log_2(1-x)$. Hats on operators are dropped, as in all of modules 13–17.

## Bridge from wave physics

Much of this module has no counterpart in classical wave physics, and it is better to say so than to force one. What does carry over is the mathematics: singular values, covariance matrices, information measures, and inverse problems.

| Quantum information | What you already know | Where the map fails |
|---|---|---|
| Schmidt coefficients of a bipartite pure state ([Module 13](../13-density-matrices-entanglement/README.md)) | Singular values of a matrix; the state's coefficient matrix $c_{ab}$ plays the role of a data matrix | None, as mathematics. Physically the two indices label systems in different places |
| Majorisation $\lambda_\psi\prec\lambda_\phi$ (Section 1) | Comparing two singular-value spectra by every Ky Fan norm (sum of the $k$ largest) at once; Lorenz curves | It is only a partial order: two spectra whose cumulative curves cross cannot be compared |
| Relative entropy $S(\rho\Vert\sigma)$, mutual information | Kullback–Leibler divergence between posterior and prior in Bayesian inversion; information gained from data | Exact when $\rho$ and $\sigma$ commute. Otherwise there is no joint distribution, and conditional entropy can be negative |
| Data-processing inequality (Section 2) | Processing a seismogram cannot add information about the Earth | None; the quantum statement is the same inequality for non-commuting objects |
| Covariance matrix and symplectic eigenvalues of a Gaussian state (Section 8) | Covariance of a Gaussian noise field at two receivers; normal-mode decomposition of a quadratic form | Classical covariances can be arbitrarily small. Quantum ones obey $\sigma+\tfrac{i}{2}\Omega\ge0$, and entanglement lives in the gap between that bound and a stricter one |
| Two-mode squeezed state | Two receivers illuminated by a common source: strongly correlated records, each of which alone looks like thermal noise | Classical common-source noise can make $x_A-x_B$ quiet, or $p_A+p_B$ quiet, but not both below the vacuum level (the Duan bound, eq. 8.3) |
| State tomography (Section 10) | A linear inverse problem with noisy data, a positivity constraint and far too many unknowns; compressed sensing for low-rank models | The number of unknowns is $4^n$ for $n$ qubits; no regularisation removes that |
| Random pure states and Page's theorem | Equipartition in a diffuse coda: a random vector in a high-dimensional mode space has its energy spread evenly | The quantum statement is about subsystems of a tensor product, not about modes |
| Quantum key distribution | None | A classical wave can be tapped and re-amplified with no trace beyond a small loss. A single quantum cannot be copied, and the attempt leaves errors |
| Bell nonlocality, steering, contextuality | None | These are statements that no classical model of a given type exists |

The most useful single piece of intuition to bring is the singular-value decomposition. A bipartite pure state *is* a matrix, its entanglement is a function of the singular values, and local unitaries are the left and right orthogonal transformations that leave the singular values alone. Section 1 asks what happens to the singular values under the larger class of local operations that includes measurement, and the answer (they can only become *more* unequal) is the content of Nielsen's theorem.

## 1. Entanglement as a resource: LOCC and majorisation

### 1.1 Separable states and LOCC

Two parties, Alice and Bob, hold systems $A$ and $B$. A state is **separable** if it can be written as a mixture of product states,

$$
\rho_{AB} = \sum_k q_k\,\rho_A^{(k)}\otimes\rho_B^{(k)}, \qquad q_k\ge0,\quad \sum_kq_k=1 ,
\tag{1.1}
$$

and **entangled** otherwise.

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\rho_{AB}$ | density operator of the joint system on $\mathcal H_A\otimes\mathcal H_B$ | dimensionless |
| $\rho_A^{(k)},\rho_B^{(k)}$ | density operators of $A$ and $B$ alone in the $k$-th term | dimensionless |
| $q_k$ | probability of the $k$-th term | dimensionless |
| $d_A,d_B$ | dimensions of $\mathcal H_A$, $\mathcal H_B$ (used below); $d$ when they are equal | dimensionless |

A separable state can be prepared by a shared random number generator and local preparation, so its correlations are classical. For a pure state, (1.1) reduces to the Module 13 definition (Schmidt rank one).

**LOCC** (local operations and classical communication) is the class of operations available to distant parties without a quantum channel: each may apply any channel or generalised measurement ([Module 14](../14-open-systems-decoherence/README.md)) to their own system, announce the outcome, and choose later operations depending on everything announced so far. LOCC maps separable states to separable states, so it cannot create entanglement. This defines a **resource theory**: the *free operations* are LOCC, the *free states* are the separable states, and everything else is a resource to be quantified. An **entanglement monotone** is a function $E(\rho)$ that does not increase, on average, under LOCC. The standard currency is the Bell pair $\lvert\Phi^+\rangle = (\lvert00\rangle+\lvert11\rangle)/\sqrt2$, one ebit: teleportation spends one ebit and two classical bits to send one qubit, and dense coding spends one ebit and one qubit to send two classical bits (Module 13).

### 1.2 Majorisation and Nielsen's theorem

Let $\lvert\psi\rangle$ be a bipartite pure state with Schmidt decomposition $\lvert\psi\rangle = \sum_i\sqrt{\lambda_i}\,\lvert i\rangle_A\lvert i\rangle_B$. The vector $\lambda_\psi = (\lambda_1,\dots,\lambda_d)$ of squared Schmidt coefficients is the spectrum of $\rho_\psi\equiv\operatorname{Tr}_B\lvert\psi\rangle\langle\psi\rvert$. Local unitaries cannot change it. What can LOCC do to it?

For real vectors $x,y$ with components sorted in decreasing order ($x_1^\downarrow\ge x_2^\downarrow\ge\dots$), $x$ **is majorised by** $y$, written $x\prec y$, when

$$
\sum_{i=1}^{k}x_i^\downarrow\le\sum_{i=1}^{k}y_i^\downarrow\quad(k=1,\dots,d-1),\qquad \sum_{i=1}^{d}x_i=\sum_{i=1}^{d}y_i .
\tag{1.2}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $x,y$ | real $d$-component vectors; here probability vectors | dimensionless |
| $x_i^\downarrow$ | $i$-th largest component of $x$ | dimensionless |
| $\lambda_\psi$ | squared Schmidt coefficients of $\lvert\psi\rangle$, the eigenvalues of $\rho_\psi$ | dimensionless |

Read $x\prec y$ as "$x$ is more evenly spread than $y$". The uniform vector $(1/d,\dots,1/d)$ is majorised by every probability vector, and every probability vector is majorised by $(1,0,\dots,0)$. Two classical facts make the definition usable. First (Hardy, Littlewood and Pólya, with Birkhoff's theorem), $x\prec y$ if and only if $x$ is a random permutation of $y$: $x=\sum_jp_jP_jy$ with permutation matrices $P_j$ and probabilities $p_j$. Second (Uhlmann), the matrix version: for density operators, $\lambda(\rho)\prec\lambda(\sigma)$ if and only if $\rho=\sum_jp_jU_j\sigma U_j^\dagger$ for some unitaries $U_j$. Both are proved in Nielsen and Chuang, Section 12.5.1.

**Nielsen's theorem (1999).** $\lvert\psi\rangle$ can be converted into $\lvert\phi\rangle$ by LOCC with certainty if and only if

$$
\lambda_\psi\prec\lambda_\phi .
\tag{1.3}
$$

**Symbols**

- $\lambda_\psi$, $\lambda_\phi$: squared Schmidt coefficients of the initial state $\lvert\psi\rangle$ and of the target $\lvert\phi\rangle$ (dimensionless).

The target must be the *less* evenly spread, that is, the less entangled, state.

*Proof.* Step 1 reduces every protocol to one round. Because $\lvert\psi\rangle$ is symmetric between $A$ and $B$ in its Schmidt bases, a measurement operator $N$ applied by Bob produces a state, $(\mathbb 1\otimes N)\lvert\psi\rangle$, with the same Schmidt coefficients as $(N\otimes\mathbb 1)\lvert\psi\rangle$, where on Alice's side $N$ denotes the operator with the same matrix elements in her Schmidt basis (the two coefficient matrices are transposes of each other, and a matrix and its transpose have the same singular values). The two states therefore differ only by local unitaries. So anything Bob measures, Alice can measure instead, and by induction any LOCC protocol on a pure state is equivalent to: Alice performs one generalised measurement $\{M_j\}$, $\sum_jM_j^\dagger M_j=\mathbb 1$, tells Bob the outcome $j$, and Bob applies a unitary (Lo and Popescu 2001).

Step 2, necessity. Suppose every outcome $j$, occurring with probability $p_j$, yields $\lvert\phi\rangle$. Alice's reduced state after outcome $j$ is then $\rho_\phi$, so $M_j\rho_\psi M_j^\dagger=p_j\rho_\phi$. The polar decomposition of $M_j\sqrt{\rho_\psi}$ therefore reads $M_j\sqrt{\rho_\psi}=\sqrt{p_j\rho_\phi}\,V_j$ with $V_j$ unitary. Multiply each side on the left by its adjoint and sum over $j$:

$$
\rho_\psi=\sum_j\sqrt{\rho_\psi}\,M_j^\dagger M_j\sqrt{\rho_\psi}=\sum_jp_j\,V_j^\dagger\rho_\phi V_j ,
$$

so by Uhlmann's theorem $\lambda_\psi\prec\lambda_\phi$.

Step 3, sufficiency. If $\lambda_\psi\prec\lambda_\phi$ then $\rho_\psi=\sum_jp_jU_j\rho_\phi U_j^\dagger$. Define (on the support of $\rho_\psi$)

$$
M_j=\sqrt{p_j\,\rho_\phi}\;U_j^\dagger\,\rho_\psi^{-1/2} .
$$

Then $\sum_jM_j^\dagger M_j=\rho_\psi^{-1/2}\big(\sum_jp_jU_j\rho_\phi U_j^\dagger\big)\rho_\psi^{-1/2}=\mathbb 1$, so this is a valid measurement, and $M_j\rho_\psi M_j^\dagger=p_j\rho_\phi$: every outcome leaves a pure state with the Schmidt coefficients of $\lvert\phi\rangle$, which local unitaries rotate into $\lvert\phi\rangle$. $\blacksquare$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $M_j$ | Alice's measurement (Kraus) operator for outcome $j$ | dimensionless |
| $p_j$ | probability of outcome $j$ | dimensionless |
| $U_j,V_j$ | unitaries on $\mathcal H_A$ | dimensionless |
| $\rho_\psi,\rho_\phi$ | Alice's reduced states of $\lvert\psi\rangle$, $\lvert\phi\rangle$ | dimensionless |

Script `02_majorisation_locc.py` builds the $M_j$ for a four-level example and checks the protocol outcome by outcome. Four consequences follow directly from (1.2) and (1.3).

1. *The Schmidt rank cannot increase*, and the maximally entangled state $\lambda=(1/d,\dots,1/d)$ can be converted into every state of the same dimension.
2. *Every Schur-concave function of $\lambda$ is a monotone.* The entropy of entanglement $S(\rho_\psi)=-\sum_i\lambda_i\log\lambda_i$ is one, so it cannot increase. So are all Rényi entropies.
3. *There are incomparable states.* For $d\ge3$ majorisation is only a partial order: pairs exist with neither $\lambda_\psi\prec\lambda_\phi$ nor $\lambda_\phi\prec\lambda_\psi$ (Worked example 1). No single number captures single-copy entanglement.
4. *Catalysis.* A conversion that is impossible may become possible when the parties borrow an entangled state $\lvert c\rangle$ that is returned unchanged: $\lambda_\psi\not\prec\lambda_\phi$ but $\lambda_\psi\otimes\lambda_c\prec\lambda_\phi\otimes\lambda_c$ (Jonathan and Plenio 1999).

When (1.3) fails the conversion can still succeed with some probability. Vidal (1999) found the optimum:

$$
P_{\max}(\psi\to\phi)=\min_{1\le l\le d}\ \frac{\sum_{i=l}^{d}\lambda_{\psi,i}^\downarrow}{\sum_{i=l}^{d}\lambda_{\phi,i}^\downarrow} .
\tag{1.4}
$$

**Symbols**

- $P_{\max}$: largest probability with which LOCC converts $\lvert\psi\rangle$ into $\lvert\phi\rangle$ (dimensionless).
- $l$: index at which the tail sums start (dimensionless); terms with zero denominator are omitted.

Each tail sum $\sum_{i\ge l}\lambda_i^\downarrow$ is itself a monotone, and (1.4) says that the conversion is limited by the monotone that would otherwise increase the most. For two qubits, turning $(0.8,0.2)$ into a Bell pair $(0.5,0.5)$ succeeds with probability at most $0.2/0.5=0.4$.

### 1.3 Many copies: concentration, dilution and the ebit

The single-copy theory is rigid. With many copies it becomes simple. Take $n$ copies of $\lvert\psi\rangle=\sqrt{1-q}\,\lvert00\rangle+\sqrt q\,\lvert11\rangle$:

$$
\lvert\psi\rangle^{\otimes n}=\sum_{s\in\{0,1\}^n}(1-q)^{(n-\lvert s\rvert)/2}\,q^{\lvert s\rvert/2}\,\lvert s\rangle_A\lvert s\rangle_B .
$$

**Symbols**

- $s$: an $n$-bit string labelling a computational-basis state of Alice's (and of Bob's) $n$ qubits; $\lvert s\rvert$: the number of ones in $s$, its Hamming weight (dimensionless).
- $q$: weight of the smaller Schmidt term of one copy (dimensionless, $0\le q\le\tfrac12$); $n$: number of copies.

The amplitude depends on $s$ only through $\lvert s\rvert$. If Alice measures the Hamming weight (the projector onto the span of all $\lvert s\rangle$ with $\lvert s\rvert=k$) and finds $k$, the state collapses to an equal superposition of the $\binom nk$ strings of that weight: a maximally entangled state of Schmidt rank $\binom nk$, worth $\log_2\binom nk$ ebits. No communication is needed. The outcome $k$ has the binomial distribution, which concentrates at $k\approx nq$, and $\log_2\binom{n}{nq}= n\,h(q)-O(\log n)$. Hence the yield per copy tends to

$$
\lim_{n\to\infty}\frac{\text{ebits obtained}}{n}=h(q)=S(\rho_\psi) .
\tag{1.5}
$$

**Symbols**

- $k$: measured Hamming weight (dimensionless, $0\le k\le n$).
- $S(\rho_\psi)$: entropy of entanglement of one copy (ebits).

This is **entanglement concentration** (Bennett, Bernstein, Popescu and Schumacher 1996). The reverse, **dilution**, also works at the same rate: Alice prepares $\lvert\psi\rangle^{\otimes n}$ locally, compresses Bob's halves into $nS(\rho_\psi)+o(n)$ qubits (Schumacher compression), and teleports them using that many ebits. So for pure states the distillable entanglement $E_D$ and the entanglement cost $E_C$ coincide,

$$
E_D(\psi)=E_C(\psi)=S(\rho_\psi) .
$$

**Symbols**

- $E_D$: distillable entanglement, the number of Bell pairs obtainable per copy in the limit of many copies (ebits).
- $E_C$: entanglement cost, the number of Bell pairs consumed per copy to prepare the state in the same limit (ebits).

Interconversion is then asymptotically reversible, like a Carnot cycle. The entropy of entanglement is therefore the unique measure for pure bipartite states in the many-copy limit: any other additive, asymptotically continuous monotone must agree with it. Compare the single-copy optimum for $q=0.2$, which is 0.4 ebit on average, with $h(0.2)=0.722$. For mixed states reversibility fails (Section 3).

## 2. Entropic tools

### 2.1 Relative entropy

The **quantum relative entropy** of $\rho$ with respect to $\sigma$ is

$$
S(\rho\Vert\sigma)=\operatorname{Tr}\rho\,(\log\rho-\log\sigma) ,
\tag{2.1}
$$

taken as $+\infty$ if the support of $\rho$ is not contained in that of $\sigma$.

**Symbols**

- $\rho,\sigma$: density operators on the same Hilbert space (dimensionless).
- $S(\rho\Vert\sigma)$: relative entropy (bits); not symmetric and not a distance.

Operationally, $2^{-nS(\rho\Vert\sigma)}$ is the optimal rate at which the probability of mistaking $\sigma^{\otimes n}$ for $\rho^{\otimes n}$ decays (quantum Stein's lemma). When $\rho$ and $\sigma$ commute it is the Kullback–Leibler divergence of their eigenvalue distributions.

**Klein's inequality:** $S(\rho\Vert\sigma)\ge0$, with equality only for $\rho=\sigma$. *Proof.* Write $\rho=\sum_ip_i\lvert i\rangle\langle i\rvert$ and $\sigma=\sum_jq_j\lvert j'\rangle\langle j'\rvert$, and let $P_{ij}=\lvert\langle i\vert j'\rangle\rvert^2$, a doubly stochastic matrix. Then

$$
S(\rho\Vert\sigma)=\sum_ip_i\Big(\log p_i-\sum_jP_{ij}\log q_j\Big)\ \ge\ \sum_ip_i\,(\log p_i-\log r_i),\qquad r_i=\sum_jP_{ij}q_j .
$$

**Symbols**

- $p_i$, $\lvert i\rangle$: eigenvalues and eigenvectors of $\rho$; $q_j$, $\lvert j'\rangle$: those of $\sigma$ (dimensionless).
- $P_{ij}=\lvert\langle i\vert j'\rangle\rvert^2$: overlap matrix; its rows and columns each sum to one.
- $r_i$: the probability distribution obtained by applying $P$ to $q$.

The inequality is the concavity of the logarithm. The right side is the classical divergence between the distributions $p$ and $r$, which is non-negative. $\blacksquare$ Two immediate uses: with $\sigma=\mathbb 1/d$, $S(\rho)\le\log d$; with $\sigma=\rho_A\otimes\rho_B$, subadditivity $S(\rho_{AB})\le S(\rho_A)+S(\rho_B)$.

### 2.2 Mutual information, conditional entropy, strong subadditivity

For a state $\rho_{AB}$ define

$$
I(A{:}B)=S(\rho_A)+S(\rho_B)-S(\rho_{AB})=S(\rho_{AB}\Vert\rho_A\otimes\rho_B),\qquad S(A\vert B)=S(\rho_{AB})-S(\rho_B) .
\tag{2.2}
$$

**Symbols**

- $I(A{:}B)$: quantum mutual information (bits), the total correlation between $A$ and $B$; $\ge0$.
- $S(A\vert B)$: conditional entropy (bits); **can be negative**.

For a Bell pair $S(\rho_{AB})=0$ and $S(\rho_B)=1$, so $I(A{:}B)=2$ bits, twice the classical maximum for two bits, and $S(A\vert B)=-1$. A negative conditional entropy is impossible classically (knowing the whole cannot be less uncertain than knowing a part) and is a sufficient condition for entanglement. Its negative, $I(A\rangle B)=S(\rho_B)-S(\rho_{AB})$, is the **coherent information**, which will reappear as a distillation rate (3.7) and as the quantum capacity (2.6). The Araki–Lieb inequality $S(\rho_{AB})\ge\lvert S(\rho_A)-S(\rho_B)\rvert$ bounds how negative it can be: $S(A\vert B)\ge-S(\rho_A)$.

The deepest inequality of the subject is **strong subadditivity** (Lieb and Ruskai 1973): for any state of three systems,

$$
S(\rho_{ABC})+S(\rho_B)\le S(\rho_{AB})+S(\rho_{BC})
\quad\Longleftrightarrow\quad I(A{:}BC)\ge I(A{:}B) .
\tag{2.3}
$$

**Symbols**

- $\rho_{ABC}$: state of three systems; $\rho_{AB}$, $\rho_{BC}$, $\rho_B$ its reductions (dimensionless).

The second form says that discarding part of a system cannot increase its correlation with another. It is a special case of the **monotonicity of relative entropy** (Lindblad 1975, Uhlmann 1977): for every quantum channel $\mathcal N$ (completely positive trace-preserving map, [Module 14](../14-open-systems-decoherence/README.md)),

$$
S\big(\mathcal N(\rho)\Vert\mathcal N(\sigma)\big)\le S(\rho\Vert\sigma) .
\tag{2.4}
$$

**Symbols**

- $\mathcal N$: quantum channel acting on both arguments (dimensionless).

Processing cannot make two states easier to tell apart. This is the quantum **data-processing inequality**, and it is the one result of this section that is not proved here; a self-contained proof from operator convexity is in Nielsen and Chuang, Section 11.4, and in Wilde, Chapters 11–12 (see Further reading). Everything else follows from it. Taking $\rho=\rho_{ABC}$, $\sigma=\rho_A\otimes\rho_{BC}$ and $\mathcal N=\operatorname{Tr}_C$ in (2.4), and using the relative-entropy form of $I$ in (2.2), gives $I(A{:}B)\le I(A{:}BC)$, which is (2.3). More generally $I(A{:}B)$ cannot increase under any channel applied to $A$ alone or $B$ alone.

### 2.3 The Holevo bound

Alice encodes a classical letter $x$, drawn with probability $p_x$, in a quantum state $\rho_x$ and sends it to Bob, who measures and obtains $y$. How much can Bob learn? Describe the letter by a classical register, $\rho_{XQ}=\sum_xp_x\lvert x\rangle\langle x\rvert\otimes\rho_x$. Its mutual information is $I(X{:}Q)=S(\rho)-\sum_xp_xS(\rho_x)$ with $\rho=\sum_xp_x\rho_x$. Bob's measurement is a channel on $Q$ alone, so by data processing

$$
I(X{:}Y)\le\chi\equiv S\Big(\sum_xp_x\rho_x\Big)-\sum_xp_xS(\rho_x) .
\tag{2.5}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $p_x,\rho_x$ | probability of letter $x$ and the state that encodes it | dimensionless |
| $I(X{:}Y)$ | classical mutual information between the letter and Bob's outcome | bits |
| $\chi$ | Holevo quantity of the ensemble $\{p_x,\rho_x\}$ | bits |

This is the **Holevo bound** (1973). Since $\chi\le S(\rho)\le\log d$, a $d$-level system carries at most $\log d$ classical bits: a qubit holds one bit, however many real parameters its state has. Non-orthogonal states do worse: for the two states $\lvert0\rangle$ and $\lvert+\rangle$ with equal probability, $\chi=h(\cos^2\tfrac\pi8)=0.601$ bit, and the best single measurement extracts only 0.399 bit (Problem 3). Dense coding does not contradict the bound: the two bits are carried by a two-qubit state, half of which was sent earlier.

### 2.4 Channel capacities in outline

A noisy channel $\mathcal N$ has several capacities, depending on what is sent and what help is allowed. Each is an optimised entropic quantity.

$$
C(\mathcal N)=\lim_{n\to\infty}\frac1n\,\chi_{\max}\big(\mathcal N^{\otimes n}\big),\qquad
C_E(\mathcal N)=\max_{\rho}I(A{:}B),\qquad
Q(\mathcal N)=\lim_{n\to\infty}\frac1n\max_\rho I(A\rangle B)_{\mathcal N^{\otimes n}} .
\tag{2.6}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $C$ | classical capacity; $\chi_{\max}$ is (2.5) for the output states, maximised over input ensembles | bits per use |
| $C_E$ | entanglement-assisted classical capacity; $I(A{:}B)$ is evaluated on the state obtained by sending half of a purification of the input $\rho$ through $\mathcal N$ | bits per use |
| $Q$ | quantum capacity (qubits transmitted, or ebits generated); $I(A\rangle B)$ is the coherent information of the same state | qubits per use |

The first is the Holevo–Schumacher–Westmoreland theorem (1997–98), the second is due to Bennett, Shor, Smolin and Thapliyal (2002), the third to Lloyd, Shor and Devetak (1997–2005). Three facts distinguish the quantum theory from Shannon's. (i) $C_E$ is a single optimisation, like Shannon's formula, but $C$ and $Q$ require the limit $n\to\infty$ because entangled inputs across channel uses can help: the Holevo quantity is not additive (Hastings 2009) and neither is the coherent information. (ii) As a result the quantum capacity of the qubit depolarising channel was still not known in closed form in 2026. (iii) Two channels that each have $Q=0$ can have $Q>0$ when used together (**superactivation**, Smith and Yard 2008). For simple channels the answers are clean: an erasure channel that loses the qubit with probability $\varepsilon$ has $C=1-\varepsilon$, $C_E=2(1-\varepsilon)$ and $Q=\max(0,1-2\varepsilon)$; an optical fibre of transmittance $\eta$ (the pure-loss bosonic channel) has $Q=\max\{0,\log_2[\eta/(1-\eta)]\}$, which vanishes at 3 dB of loss. Allowing unlimited two-way classical communication raises the fibre's capacity to $-\log_2(1-\eta)$, the bound that governs repeaterless key distribution (Section 9.4).

## 3. Mixed-state entanglement

### 3.1 The separability problem and the partial transpose

For pure states "is it entangled?" is answered by one singular-value decomposition. For mixed states the question is hard: deciding whether a given $\rho_{AB}$ has a decomposition (1.1) is NP-hard in the dimension (Gurvits 2003). What exists is a set of one-sided tests. The most important uses the **partial transpose**,

$$
\langle i\,j\vert\,\rho^{T_B}\,\vert k\,l\rangle=\langle i\,l\vert\,\rho\,\vert k\,j\rangle .
\tag{3.1}
$$

**Symbols**

- $\lvert i\rangle,\lvert k\rangle$: basis states of $A$; $\lvert j\rangle,\lvert l\rangle$: basis states of $B$.
- $\rho^{T_B}$: $\rho$ with the indices of $B$ transposed (dimensionless). Its eigenvalues do not depend on the basis chosen or on which party is transposed.

**PPT criterion (Peres 1996).** If $\rho$ is separable then $\rho^{T_B}\ge0$. The proof is one line: $(\rho_A\otimes\rho_B)^{T_B}=\rho_A\otimes\rho_B^T$, and $\rho_B^T$ is again a density operator, so (1.1) maps to a positive operator. A state with a negative eigenvalue of $\rho^{T_B}$ ("NPT") is therefore entangled. Transposition is the standard example of a map that is positive but not completely positive (Module 14): harmless on a system alone, it can produce negative eigenvalues when applied to half of an entangled state. The Horodeckis (1996) showed that for $2\times2$ and $2\times3$ systems the criterion is also sufficient. In higher dimensions it is not (Section 3.4).

The reference family for this module is the two-qubit **Werner state**,

$$
\rho_W(p)=p\,\lvert\psi^-\rangle\langle\psi^-\rvert+(1-p)\,\frac{\mathbb 1}{4},\qquad \lvert\psi^-\rangle=\frac{\lvert01\rangle-\lvert10\rangle}{\sqrt2} .
\tag{3.2}
$$

**Symbols**

- $p$: weight of the singlet, often called the visibility (dimensionless, $0\le p\le1$; the operator is a state down to $p=-\tfrac13$).
- $F=\langle\psi^-\vert\rho_W\vert\psi^-\rangle=(1+3p)/4$: singlet fidelity (dimensionless).

It models a perfect singlet source followed by isotropic noise, and it is invariant under $U\otimes U$. In the basis $\{\lvert00\rangle,\lvert01\rangle,\lvert10\rangle,\lvert11\rangle\}$ the partial transpose moves the coherence $-\tfrac p2\lvert01\rangle\langle10\rvert$ to $-\tfrac p2\lvert00\rangle\langle11\rvert$; the eigenvalues of $\rho_W^{T_B}$ are $(1+p)/4$ three times and $(1-3p)/4$. So $\rho_W$ is entangled if and only if $p>\tfrac13$, that is $F>\tfrac12$.

### 3.2 Negativity

The size of the violation of the PPT condition is a computable measure (Vidal and Werner 2002):

$$
\mathcal N(\rho)=\frac{\lVert\rho^{T_B}\rVert_1-1}{2}=\sum_{\mu_i<0}\lvert\mu_i\rvert,\qquad
E_N(\rho)=\log_2\lVert\rho^{T_B}\rVert_1 .
\tag{3.3}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\lVert X\rVert_1$ | trace norm, the sum of the singular values of $X$ | dimensionless |
| $\mu_i$ | eigenvalues of $\rho^{T_B}$ | dimensionless |
| $\mathcal N$ | negativity. From here on $\mathcal N(\rho)$ always means this, not the channel $\mathcal N$ of Section 2 | dimensionless; $0\le\mathcal N\le(d-1)/2$ |
| $E_N$ | logarithmic negativity | ebits |

Both are monotones under LOCC. $E_N$ is additive, $E_N(\rho\otimes\sigma)=E_N(\rho)+E_N(\sigma)$, and is an upper bound on the distillable entanglement. It does *not* reduce to the entropy of entanglement on pure states: for Schmidt weights $\lambda_i$, $\lVert\rho^{T_B}\rVert_1=(\sum_i\sqrt{\lambda_i})^2$, so $E_N=2\log_2\sum_i\sqrt{\lambda_i}$, the Rényi entropy of order $\tfrac12$, which is at least $S$. For the Werner state, $\mathcal N=\max\{0,(3p-1)/4\}$ and $E_N=\log_2(2F)$ for $F>\tfrac12$.

A negative eigenvalue of $\rho^{T_B}$ with eigenvector $\lvert\eta\rangle$ gives an **entanglement witness**: the observable $W=\lvert\eta\rangle\langle\eta\rvert^{T_B}$ has $\operatorname{Tr}(W\sigma)=\langle\eta\vert\sigma^{T_B}\vert\eta\rangle\ge0$ on every separable $\sigma$ and $\operatorname{Tr}(W\rho)<0$. For the singlet this is $W=\tfrac12\mathbb 1-\lvert\psi^-\rangle\langle\psi^-\rvert$, which says that a two-qubit state with singlet fidelity above $\tfrac12$ is entangled. Witnesses are what experiments measure (Section 10).

### 3.3 Entanglement of formation and concurrence

The pure-state measure extends to mixed states by the **convex roof**: the least average pure-state entanglement needed to build $\rho$,

$$
E_F(\rho)=\min_{\{q_k,\psi_k\}}\ \sum_kq_k\,S\big(\operatorname{Tr}_B\lvert\psi_k\rangle\langle\psi_k\rvert\big),\qquad \rho=\sum_kq_k\lvert\psi_k\rangle\langle\psi_k\rvert .
\tag{3.4}
$$

**Symbols**

- $\{q_k,\lvert\psi_k\rangle\}$: any ensemble of pure states that averages to $\rho$ (dimensionless).
- $E_F$: entanglement of formation (ebits).

The minimisation is over all decompositions and is intractable in general. For two qubits Wootters (1998) solved it. Define the spin-flipped state $\tilde\rho=(\sigma_y\otimes\sigma_y)\,\rho^*\,(\sigma_y\otimes\sigma_y)$, with the complex conjugate taken in the computational basis, and let $\ell_1\ge\ell_2\ge\ell_3\ge\ell_4$ be the square roots of the eigenvalues of $\rho\tilde\rho$. Then

$$
C(\rho)=\max\{0,\ \ell_1-\ell_2-\ell_3-\ell_4\},\qquad
E_F(\rho)=h\!\left(\frac{1+\sqrt{1-C^2}}{2}\right) .
\tag{3.5}
$$

**Symbols**

- $C$: concurrence (dimensionless, $0\le C\le1$). From here on $C$ means concurrence, not the classical capacity of (2.6).
- $\ell_i$: square roots of the eigenvalues of $\rho\tilde\rho$, which are real and non-negative (dimensionless).

For a pure state $a\lvert00\rangle+b\lvert01\rangle+c\lvert10\rangle+d\lvert11\rangle$ the concurrence is $C=\lvert\langle\psi\vert\tilde\psi\rangle\rvert=2\lvert ad-bc\rvert$, twice the modulus of the determinant of the coefficient matrix, and $C^2=4\det\rho_A$. For the Werner state $\rho\tilde\rho=\rho_W^2$, so the $\ell_i$ are the eigenvalues $(1+3p)/4$ and $(1-p)/4$ (three times), and $C=\max\{0,(3p-1)/2\}=\max\{0,2F-1\}$.

Concurrence and negativity are different orderings of the two-qubit states. Always $2\mathcal N\le C$, with equality for pure states and Werner states. A Bell pair whose second qubit has passed through an amplitude-damping channel with decay probability $\gamma$ ([Module 14](../14-open-systems-decoherence/README.md)) has $C=\sqrt{1-\gamma}$ but $\mathcal N=(1-\gamma)/2$, so $2\mathcal N=C^2$. At $C=\tfrac12$ the Werner state has $\mathcal N=0.25$ and the damped pair has $\mathcal N=0.125$ (script 01, centre panel of its figure).

### 3.4 Distillation, cost, relative entropy of entanglement, and bound entanglement

Operational measures are defined by asymptotic rates under LOCC. The **distillable entanglement** $E_D(\rho)$ is the largest number of Bell pairs obtainable per copy of $\rho$, with fidelity tending to one. The **entanglement cost** $E_C(\rho)$ is the least number of Bell pairs consumed per copy to prepare $\rho$; it equals the regularised entanglement of formation, $E_C=\lim_n E_F(\rho^{\otimes n})/n\le E_F$. A geometric measure sits between them, the **relative entropy of entanglement** (Vedral, Plenio, Rippin and Knight 1997),

$$
E_R(\rho)=\min_{\sigma\ \text{separable}}S(\rho\Vert\sigma) .
\tag{3.6}
$$

**Symbols**

- $E_R$: relative entropy of entanglement (ebits): the "distance", in the sense of (2.1), from $\rho$ to the set of separable states. Monotonicity (2.4) makes it an LOCC monotone at once, because LOCC maps the separable set into itself.

The measures are ordered:

$$
S(\rho_B)-S(\rho_{AB})\ \le\ E_D\ \le\ E_R\ \le\ E_F,\qquad E_D\le E_C\le E_F,\qquad E_D\le E_N .
\tag{3.7}
$$

The leftmost term is the **hashing bound** (Devetak and Winter 2005): the coherent information is an achievable distillation rate with one-way communication. All of these reduce to $S(\rho_A)$ on pure states except $E_N$. For the Werner state with $F\ge\tfrac12$, $E_R=1-h(F)$. Worked example 2 evaluates the whole chain for a state measured from orbit.

Practical distillation uses **recurrence protocols** (Bennett et al. 1996; Deutsch et al. 1996): the parties take two noisy pairs, apply a CNOT on each side from one pair to the other, measure the target pair and keep the source pair if their results agree. For Werner pairs of fidelity $F$ the kept pair has fidelity

$$
F'=\frac{F^2+\tfrac19(1-F)^2}{F^2+\tfrac23F(1-F)+\tfrac59(1-F)^2} .
\tag{3.8}
$$

**Symbols**

- $F$, $F'$: singlet fidelity before and after one round (dimensionless). The denominator is the probability that the round succeeds.

Two details are needed to make the protocol work as stated. One party first applies $\sigma_y$ to each of their qubits, which turns the singlet component into $\lvert\Phi^+\rangle$, the state for which agreeing results signal success. And the kept pair is no longer of Werner form, so before the next round the $\sigma_y$ is undone and the pair is twirled (the same random rotation applied on both sides), which restores the form (3.2) without changing $F'$. Iterating (3.8) assumes this.

$F'$ exceeds $F$ exactly when $\tfrac12<F<1$. Since every entangled two-qubit state can be brought to a Werner state with $F>\tfrac12$ by local filtering and twirling, *all two-qubit entanglement is distillable* (Horodecki, Horodecki and Horodecki 1997).

In higher dimensions this fails. **A PPT state cannot be distilled.** The proof has three steps. (i) LOCC preserves the PPT property: $[(A\otimes B)\rho(A\otimes B)^\dagger]^{T_B}=(A\otimes B^*)\rho^{T_B}(A\otimes B^*)^\dagger\ge0$. (ii) Tensor powers of PPT states are PPT. (iii) A PPT state has small overlap with any maximally entangled state $\lvert\Phi_d\rangle$: using $\operatorname{Tr}(XY)=\operatorname{Tr}(X^{T_B}Y^{T_B})$ and $(\lvert\Phi_d\rangle\langle\Phi_d\rvert)^{T_B}=\mathbb F/d$ with $\mathbb F$ the swap operator, whose eigenvalues are $\pm1$,

$$
\langle\Phi_d\vert\rho\vert\Phi_d\rangle=\frac1d\operatorname{Tr}\big(\rho^{T_B}\,\mathbb F\big)\le\frac1d .
$$

**Symbols**

- $\lvert\Phi_d\rangle=d^{-1/2}\sum_{i=1}^d\lvert ii\rangle$: maximally entangled state of two $d$-level systems.
- $\mathbb F$: swap operator, $\mathbb F\lvert ij\rangle=\lvert ji\rangle$ (dimensionless).

So no LOCC protocol acting on any number of copies of a PPT state can produce a state with fidelity above $\tfrac12$ to a Bell pair. Yet PPT entangled states exist (Horodecki 1997). They are **bound entangled**: $E_C>0$ (Bell pairs must be spent to make them) but $E_D=0$ (none can be recovered). This is the irreversibility of mixed-state entanglement in its starkest form.

A transparent construction uses an **unextendible product basis** (Bennett et al. 1999): a set of orthogonal product states with no further product state orthogonal to all of them. For two qutrits the five "Tiles" states are

$$
\lvert0\rangle\frac{\lvert0\rangle-\lvert1\rangle}{\sqrt2},\quad
\lvert2\rangle\frac{\lvert1\rangle-\lvert2\rangle}{\sqrt2},\quad
\frac{\lvert0\rangle-\lvert1\rangle}{\sqrt2}\lvert2\rangle,\quad
\frac{\lvert1\rangle-\lvert2\rangle}{\sqrt2}\lvert0\rangle,\quad
\frac{(\lvert0\rangle+\lvert1\rangle+\lvert2\rangle)(\lvert0\rangle+\lvert1\rangle+\lvert2\rangle)}{3} .
$$

**Symbols**

- $\lvert0\rangle,\lvert1\rangle,\lvert2\rangle$: orthonormal basis of one qutrit (a three-level system); in each product the first factor belongs to $A$ and the second to $B$ (dimensionless).
- $P_i$ (used below): projector onto the $i$-th of these five states; $\rho_{\rm BE}$: the bound entangled state built from them (dimensionless).

A product state $\lvert a\rangle\lvert b\rangle$ orthogonal to all five would need $\lvert a\rangle$ orthogonal to three of the five first factors, or $\lvert b\rangle$ orthogonal to three of the second factors; but any three of either set span $\mathbb C^3$. Let $P_i$ be the five projectors and $\rho_{\rm BE}=\tfrac14(\mathbb 1-\sum_iP_i)$. Its range contains no product state, so it cannot be a mixture of product states: it is entangled. Its partial transpose is $\tfrac14(\mathbb 1-\sum_iP_i^{T_B})$, and since the states are real product states $P_i^{T_B}=P_i$: the state is PPT. To *detect* such entanglement one needs a test other than the partial transpose. The **realignment** (or computable cross-norm) criterion is one: reshuffle the indices differently,

$$
\langle i\,k\vert\,\mathcal R(\rho)\,\vert j\,l\rangle=\langle i\,j\vert\,\rho\,\vert k\,l\rangle,\qquad \rho\ \text{separable}\ \Rightarrow\ \lVert\mathcal R(\rho)\rVert_1\le1 .
\tag{3.9}
$$

**Symbols**

- $\mathcal R(\rho)$: realigned matrix, a $d_A^2\times d_B^2$ matrix whose rows are labelled by the two $A$ indices and columns by the two $B$ indices (dimensionless). For a product state it has rank one and trace norm one; the bound for mixtures follows from the triangle inequality.

For the Tiles state $\lVert\mathcal R(\rho_{\rm BE})\rVert_1=1.087$ (script 01). Bound entanglement has been prepared in the laboratory. The first report, with four photonic qubits in the Smolin state (Amselem and Bourennane 2009), was disputed (Lavoie et al. 2010, who argued that the claim was not supported by the published data and reported their own four-photon demonstration), and bound entanglement of four trapped ions was reported in the same year (Barreiro et al. 2010). It is not useless: it can be "activated" to help distil other states, and some PPT states yield secret key although they yield no Bell pairs (Horodecki, Horodecki, Horodecki and Oppenheim 2005). Whether there are bound entangled states with a *non-positive* partial transpose has been open since 1999 and was still open in 2026.

## 4. Monogamy

Classical correlations can be shared without limit: any number of parties can hold copies of the same random bit. Entanglement cannot. If $A$ and $B$ are in a pure Bell state, the state of any three systems is $\lvert\Phi^+\rangle\langle\Phi^+\rvert_{AB}\otimes\rho_C$, because a pure state has no correlations with anything outside it. So $C$ is uncorrelated with $A$, let alone entangled with it. Coffman, Kundu and Wootters (2000) made the trade-off quantitative for three qubits in a pure state:

$$
C^2_{A\vert BC}\ \ge\ C^2_{AB}+C^2_{AC} .
\tag{4.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $C_{AB}$, $C_{AC}$ | concurrence (3.5) of the two-qubit reduced states $\rho_{AB}$, $\rho_{AC}$ | dimensionless |
| $C^2_{A\vert BC}$ | squared concurrence between qubit $A$ and the pair $BC$; for a pure state of $ABC$ it equals $4\det\rho_A$ | dimensionless, between 0 and 1 |

The squared concurrence is called the **tangle**. Qubit $A$ has a budget, $4\det\rho_A\le1$, and its entanglement with $B$ and with $C$ separately must fit inside it. What is left over,

$$
\tau_{ABC}=C^2_{A\vert BC}-C^2_{AB}-C^2_{AC}=4\,\lvert d_1-2d_2+4d_3\rvert ,
\tag{4.2}
$$

is the **three-tangle**. Here, for $\lvert\psi\rangle=\sum_{ijk}a_{ijk}\lvert ijk\rangle$,

$$
\begin{aligned}
d_1&=a_{000}^2a_{111}^2+a_{001}^2a_{110}^2+a_{010}^2a_{101}^2+a_{100}^2a_{011}^2,\\
d_2&=a_{000}a_{111}(a_{011}a_{100}+a_{101}a_{010}+a_{110}a_{001})+a_{011}a_{100}(a_{101}a_{010}+a_{110}a_{001})+a_{101}a_{010}a_{110}a_{001},\\
d_3&=a_{000}a_{110}a_{101}a_{011}+a_{111}a_{001}a_{010}a_{100} .
\end{aligned}
$$

**Symbols**

- $a_{ijk}$: amplitudes of the three-qubit state in the computational basis (dimensionless).
- $\tau_{ABC}$: three-tangle (dimensionless, $0\le\tau\le1$). The combination $d_1-2d_2+4d_3$ is Cayley's hyperdeterminant of the $2\times2\times2$ array $a_{ijk}$.

The hyperdeterminant form shows what the definition does not: $\tau$ is the same whichever qubit is singled out, and it is invariant under invertible local operations of unit determinant. It measures entanglement that is genuinely tripartite. Two states mark the extremes:

- **GHZ**, $(\lvert000\rangle+\lvert111\rangle)/\sqrt2$: $\rho_{AB}=\tfrac12(\lvert00\rangle\langle00\rvert+\lvert11\rangle\langle11\rvert)$ is separable, so $C_{AB}=C_{AC}=0$, while $C^2_{A\vert BC}=1$. All the entanglement is tripartite, $\tau=1$, and losing one qubit destroys it.
- **W**, $(\lvert001\rangle+\lvert010\rangle+\lvert100\rangle)/\sqrt3$: $C^2_{AB}=C^2_{AC}=\tfrac49$ and $C^2_{A\vert BC}=4\cdot\tfrac13\cdot\tfrac23=\tfrac89$, so (4.1) is saturated and $\tau=0$. All the entanglement is pairwise, and it survives the loss of a qubit.

Script 01 checks (4.1) and (4.2) on these and on 2000 random states. Osborne and Verstraete (2006) proved the $n$-qubit generalisation $C^2_{A_1\vert A_2\dots A_n}\ge\sum_{k\ge2}C^2_{A_1A_k}$. Not every measure obeys an inequality of this form (the entanglement of formation itself does not), but monogamy as a qualitative fact is general: a state $\rho_{AB}$ that can be extended to $\rho_{AB_1\dots B_k}$ with every $\rho_{AB_i}=\rho_{AB}$ for all $k$ must be separable (Doherty, Parrilo and Spedalieri 2004). Monogamy is why entanglement-based cryptography is possible (Section 9): correlations that Alice and Bob verify to be nearly maximal cannot be shared with an eavesdropper. It is also the core of the black-hole firewall argument in [Module 28](../28-curved-spacetime-holography/README.md).

## 5. Multipartite entanglement

### 5.1 Classes: GHZ and W

For $n$ qubits the two families of Section 4 generalise to

$$
\lvert\mathrm{GHZ}_n\rangle=\frac{\lvert0\rangle^{\otimes n}+\lvert1\rangle^{\otimes n}}{\sqrt2},\qquad
\lvert W_n\rangle=\frac{1}{\sqrt n}\big(\lvert10\cdots0\rangle+\lvert01\cdots0\rangle+\dots+\lvert0\cdots01\rangle\big) .
\tag{5.1}
$$

**Symbols**

- $n$: number of qubits (dimensionless). GHZ stands for Greenberger, Horne and Zeilinger.

With more than two parties there is no single maximally entangled state from which all others can be made. Classify states by **SLOCC** (stochastic LOCC: conversion with non-zero probability): $\lvert\psi\rangle\sim\lvert\phi\rangle$ when $\lvert\phi\rangle=(A_1\otimes\dots\otimes A_n)\lvert\psi\rangle$ with every $A_k$ invertible. Dür, Vidal and Cirac (2000) showed that three qubits have exactly six classes: product states, three classes in which one qubit is in a product state with an entangled pair, and two classes of genuine three-party entanglement, represented by GHZ ($\tau>0$) and W ($\tau=0$). A W state cannot be turned into a GHZ state by local means even probabilistically, nor the reverse. The GHZ class is generic; the W class has measure zero but is the more robust against loss. For four or more qubits the number of classes is infinite, by counting: a state has $2(2^n-1)$ real parameters and the local invertible operations supply only $6n$.

A mixed state is **genuinely multipartite entangled** (GME) if it is not a mixture of states each separable across some bipartition. The standard certificate is a fidelity witness,

$$
W_{\rm GHZ}=\tfrac12\,\mathbb 1-\lvert\mathrm{GHZ}_n\rangle\langle\mathrm{GHZ}_n\rvert,\qquad \operatorname{Tr}(W_{\rm GHZ}\,\rho)<0\ \Longleftrightarrow\ F_{\rm GHZ}>\tfrac12\ \Rightarrow\ \rho\ \text{is GME} .
\tag{5.2}
$$

**Symbols**

- $F_{\rm GHZ}=\langle\mathrm{GHZ}_n\vert\rho\vert\mathrm{GHZ}_n\rangle$: fidelity with the target (dimensionless).

The implication holds because the largest overlap of a pure state with any state that is a product across a given cut is its largest squared Schmidt coefficient across that cut, and for the GHZ state that is $\tfrac12$ for every cut. (For $W_n$ the threshold is $(n-1)/n$.) Every "largest entangled state" record is a claim that $F_{\rm GHZ}>\tfrac12$ (Section 10).

### 5.2 Graph and stabiliser states

A large and tractable family is defined by a graph $G$ with one qubit per vertex. Prepare every qubit in $\lvert+\rangle=(\lvert0\rangle+\lvert1\rangle)/\sqrt2$ and apply a controlled-$Z$ gate, $CZ=\operatorname{diag}(1,1,1,-1)$, along every edge:

$$
\lvert G\rangle=\prod_{(a,b)\in E}CZ_{ab}\ \lvert+\rangle^{\otimes n} .
\tag{5.3}
$$

**Symbols**

- $E$: edge set of the graph; $a,b$: vertices, each carrying a qubit.
- $CZ_{ab}$: controlled-$Z$ gate on qubits $a$ and $b$ (dimensionless; symmetric, and all $CZ$ gates commute).

Since $X_a\lvert+\rangle=\lvert+\rangle$ and $CZ_{ab}\,X_a\,CZ_{ab}=X_aZ_b$, the state is the unique simultaneous $+1$ eigenstate of the $n$ commuting operators

$$
K_a=X_a\prod_{b\in N(a)}Z_b,\qquad K_a\lvert G\rangle=\lvert G\rangle\quad(a=1,\dots,n) .
\tag{5.4}
$$

**Symbols**

- $N(a)$: the neighbours of vertex $a$ in the graph.
- $K_a$: stabiliser generator attached to vertex $a$ (dimensionless; Hermitian, eigenvalues $\pm1$).

The state is thus specified by $n$ operators rather than $2^n$ amplitudes. This is the **stabiliser formalism**; states fixed by an abelian group of Pauli products are stabiliser states, and every stabiliser state is equivalent to a graph state under local Clifford gates (Van den Nest, Dehaene and De Moor 2004). Examples: the star graph is $\lvert\mathrm{GHZ}_n\rangle$ after a Hadamard on each leaf; a line gives the one-dimensional cluster state; the square lattice gives the two-dimensional cluster state, on which single-qubit measurements alone suffice for universal quantum computation (Raussendorf and Briegel 2001). The code states of [Module 16](../16-quantum-computation/README.md) are stabiliser states. $W_n$ is not.

Entanglement of graph states is computed from the graph. Split the vertices into sets $A$ and $B$ and let $\Gamma_{AB}$ be the $\lvert A\rvert\times\lvert B\rvert$ block of the adjacency matrix connecting them. Then (Hein, Eisert and Briegel 2004)

$$
S(\rho_A)=\operatorname{rank}_{\mathbb F_2}\Gamma_{AB}\quad\text{bits} .
\tag{5.5}
$$

**Symbols**

- $\Gamma_{AB}$: adjacency block between $A$ and $B$, entries 0 or 1.
- $\operatorname{rank}_{\mathbb F_2}$: rank computed with arithmetic modulo 2.

The reduced state is maximally mixed on a subspace, so its spectrum is flat and all Rényi entropies agree. A contiguous cut of a line graph has one edge across it, giving exactly one bit; cutting out an interior block gives two, and separating the even from the odd sites of a 12-qubit line gives six (script 04 checks (5.5) against the state vector for these cuts); a cut of an $L\times L$ lattice down the middle gives $L$ bits, an area law ([Module 27](../27-entanglement-in-field-theory/README.md)).

### 5.3 Bell inequalities for many parties

For the three-qubit GHZ state the stabiliser relations give perfect correlations:

$$
XXX\,\lvert\mathrm{GHZ}_3\rangle=+\lvert\mathrm{GHZ}_3\rangle,\qquad XYY\,\lvert\mathrm{GHZ}_3\rangle=YXY\,\lvert\mathrm{GHZ}_3\rangle=YYX\,\lvert\mathrm{GHZ}_3\rangle=-\lvert\mathrm{GHZ}_3\rangle .
$$

**Symbols**

- $XXX$, $XYY$, ...: tensor products of single-qubit Pauli operators, $XYY=X\otimes Y\otimes Y$ with the first factor acting on qubit 1 (dimensionless, eigenvalues $\pm1$).
- $x_k$, $y_k$ (used below): hypothetical predetermined outcomes $\pm1$ of an $X$ or a $Y$ measurement on qubit $k=1,2,3$.

Suppose each qubit carried predetermined values $x_k,y_k=\pm1$. The last three relations give $(x_1y_2y_3)(y_1x_2y_3)(y_1y_2x_3)=-1$; but the left side is $x_1x_2x_3\,y_1^2y_2^2y_3^2=x_1x_2x_3$, which the first relation says is $+1$. This is the GHZ argument: a contradiction with local realism from perfect correlations, without inequalities. As an inequality (Mermin 1990),

$$
\langle M_3\rangle=\langle XXX\rangle-\langle XYY\rangle-\langle YXY\rangle-\langle YYX\rangle\ \le\ 2\ \ \text{(local hidden variables)},\qquad \langle M_3\rangle_{\rm GHZ}=4 .
\tag{5.6}
$$

**Symbols**

- $M_3$: Mermin operator for three qubits (dimensionless). $XYY$ abbreviates $X\otimes Y\otimes Y$.

For $n$ qubits the ratio of the quantum to the local bound of the corresponding (Mermin–Ardehali–Belinskii–Klyshko) inequalities grows as $2^{(n-1)/2}$: the violation of local realism is exponentially large in the number of parties, while the tolerable noise per qubit stays roughly constant (Problem 7).

## 6. Entanglement, steering and Bell nonlocality

Entanglement was defined by what the state *is* (not of the form 1.1). Nonlocality is defined by what the measurement statistics *do*. The two notions coincide for pure states and separate for mixed states, with a third notion in between.

Alice and Bob choose measurement settings $x$, $y$ and obtain outcomes $a$, $b$. The statistics $p(ab\vert xy)$ are **Bell-local** if they have a local-hidden-variable (LHV) model, and the state is **unsteerable** (from Alice to Bob) if they have a local-hidden-state (LHS) model in which Bob's side is quantum:

$$
p(ab\vert xy)=\int d\lambda\,q(\lambda)\,p_A(a\vert x,\lambda)\,p_B(b\vert y,\lambda)\quad\text{(LHV)},
\tag{6.1}
$$

$$
p(ab\vert xy)=\int d\lambda\,q(\lambda)\,p_A(a\vert x,\lambda)\,\operatorname{Tr}\big(B_{b\vert y}\,\rho_\lambda\big)\quad\text{(LHS)} .
\tag{6.2}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $x,y$ | Alice's and Bob's measurement settings | labels |
| $a,b$ | their outcomes | labels |
| $\lambda$, $q(\lambda)$ | hidden variable and its probability density | $q$ integrates to 1 |
| $p_A(a\vert x,\lambda)$, $p_B(b\vert y,\lambda)$ | arbitrary local response functions | dimensionless |
| $\rho_\lambda$ | a quantum state held by Bob, depending on $\lambda$ | dimensionless |
| $B_{b\vert y}$ | Bob's measurement operators (a POVM for each $y$) | dimensionless |

A separable state (1.1) gives statistics in which *both* responses are quantum, $\operatorname{Tr}(A_{a\vert x}\rho_A^{(\lambda)})\operatorname{Tr}(B_{b\vert y}\rho_B^{(\lambda)})$. Each model is a special case of the next, so

$$
\text{separable}\ \subset\ \text{unsteerable}\ \subset\ \text{Bell-local},
\qquad\text{equivalently}\qquad
\text{Bell-nonlocal}\ \Rightarrow\ \text{steerable}\ \Rightarrow\ \text{entangled} .
$$

**Steering** is Schrödinger's 1935 word for what Alice does in the EPR argument: by choosing her measurement she chooses the *ensemble* into which Bob's state is decomposed. The modern definition (Wiseman, Jones and Doherty 2007) says the effect is real when no LHS model can explain it, that is, when Bob, who trusts his own apparatus but not Alice's, must conclude that the state is entangled. Steering cannot signal: Bob's average state is unchanged.

**Werner states show that both inclusions are strict.** The singlet correlations are scaled by $p$:

$$
E(\mathbf a,\mathbf b)=\operatorname{Tr}\big[\rho_W(p)\,(\mathbf a\cdot\boldsymbol\sigma)\otimes(\mathbf b\cdot\boldsymbol\sigma)\big]=-p\,\mathbf a\cdot\mathbf b,\qquad
\sigma_{\pm\vert\mathbf a}=\operatorname{Tr}_A\big[(\Pi_\pm^{\mathbf a}\otimes\mathbb 1)\rho_W\big]=\tfrac14\big(\mathbb 1\mp p\,\mathbf a\cdot\boldsymbol\sigma\big) .
\tag{6.3}
$$

**Symbols**

- $\mathbf a,\mathbf b$: unit vectors, the directions of the spin measurements (dimensionless).
- $E(\mathbf a,\mathbf b)$: correlation of the $\pm1$ outcomes (dimensionless).
- $\Pi^{\mathbf a}_\pm=\tfrac12(\mathbb 1\pm\mathbf a\cdot\boldsymbol\sigma)$: Alice's projectors; $\sigma_{\pm\vert\mathbf a}$: Bob's unnormalised conditional state (its trace is the probability of Alice's outcome).

*CHSH.* Here and in Section 9, $S$ without an argument is the CHSH parameter of Module 13 (dimensionless; a combination of four correlations $E$ that local hidden variables bound by 2 and quantum mechanics by $2\sqrt2$), not an entropy. With the optimal settings of Module 13, $S=2\sqrt2\,p$, so the CHSH inequality $S\le2$ is violated if and only if $p>1/\sqrt2\approx0.707$.

*A local-hidden-state model at $p=\tfrac12$.* Let $\lambda$ be a unit vector distributed uniformly on the sphere, let Bob hold the pure state $\rho_\lambda=\tfrac12(\mathbb 1+\boldsymbol\lambda\cdot\boldsymbol\sigma)$, and let Alice, asked to measure along $\mathbf a$, announce $+$ when $\mathbf a\cdot\boldsymbol\lambda<0$. Then

$$
\sigma_{+\vert\mathbf a}=\int_{\mathbf a\cdot\boldsymbol\lambda<0}\frac{d^2\lambda}{4\pi}\,\frac{\mathbb 1+\boldsymbol\lambda\cdot\boldsymbol\sigma}{2}
=\frac14\Big(\mathbb 1-\tfrac12\,\mathbf a\cdot\boldsymbol\sigma\Big),
$$

where $d^2\lambda/4\pi$ is the uniform measure on the unit sphere. The second equality holds because the mean of $\boldsymbol\lambda$ over a hemisphere is half the unit vector along its axis. This is exactly (6.3) with $p=\tfrac12$ (script 01 checks it by Monte Carlo). Adding noise only helps, so for $p\le\tfrac12$ every projective measurement by Alice is reproduced by a model in which nothing happens to Bob's system at all. This is Werner's 1989 model, read as a steering model. In 2024 Renner, and independently Zhang and Chitambar, proved that the same threshold holds for all generalised measurements: $\rho_W(p)$ is unsteerable, hence Bell-local, for $p\le\tfrac12$ whatever is measured. Conversely, for $p>\tfrac12$ steering can be demonstrated, although only with many settings as $p\to\tfrac12$ (two settings need $p>1/\sqrt2$, three need $p>1/\sqrt3$).

*The window between steering and CHSH.* The largest $p$ for which an LHV model reproduces all projective measurements is $p_L=1/K_G(3)$, where $K_G(3)$ is Grothendieck's constant of order three (Acín, Gisin and Toner 2006). Its value is not known exactly; the best bounds in 2023 were $1.4367\le K_G(3)\le1.4546$ (Designolle et al.), so $0.6875\le p_L\le0.6961$. Putting the thresholds together:

| Visibility $p$ | $\rho_W(p)$ is | First shown |
|---|---|---|
| $p\le\tfrac13$ | separable | Werner 1989; Peres 1996 |
| $\tfrac13<p\le\tfrac12$ | entangled, unsteerable and Bell-local for all measurements | Werner 1989 (projective); Renner, Zhang and Chitambar 2024 (general) |
| $\tfrac12<p\le p_L$, with $0.6875\le p_L\le0.6961$ | steerable, Bell-local for all projective measurements | Wiseman et al. 2007; Acín et al. 2006 |
| $p_L<p\le1/\sqrt2\approx0.7071$ | Bell-nonlocal, but only with inequalities using many settings; CHSH is satisfied | Acín et al. 2006 |
| $p>1/\sqrt2$ | CHSH-violating | CHSH inequality (Module 13) |

Whether generalised measurements can reveal nonlocality for $\tfrac12<p\le p_L$ was open as of 2026. Three further facts complete the picture. Every entangled *pure* state violates a CHSH inequality (Gisin 1991), so the hierarchy collapses for pure states. Steering is directional: there are states that Alice can steer but Bob cannot. And the hierarchy is operational: it tells you which devices must be trusted. Certifying entanglement with a witness requires trusting both parties' apparatus; steering certifies it when only Bob's is trusted; a Bell violation certifies it when neither is. The three levels are the security assumptions of standard, one-sided device-independent and fully device-independent cryptography (Section 9).

## 7. Contextuality

Bell's theorem excludes hidden variables that are *local*. The Kochen–Specker theorem excludes hidden variables that are **noncontextual**, with no reference to space, separation or entanglement.

A hidden-variable theory assigns to each observable $A$ a definite value $v(A)$, one of its eigenvalues, which a measurement reveals. It is noncontextual if $v(A)$ does not depend on which other, compatible observables are measured together with $A$. Because commuting observables can be measured jointly and their outcomes then obey any functional relation between the operators, the values must satisfy $v(AB)=v(A)v(B)$ whenever $[A,B]=0$.

**Kochen–Specker theorem (1967).** In a Hilbert space of dimension three or more, no noncontextual value assignment exists.

The original proof used 117 directions in three dimensions. In dimension four there is a proof that fits in a table (Mermin 1990, Peres 1990). Take two qubits and the nine observables

$$
\begin{array}{ccc|c}
X\otimes\mathbb 1 & \mathbb 1\otimes X & X\otimes X & +\mathbb 1\\
\mathbb 1\otimes Z & Z\otimes\mathbb 1 & Z\otimes Z & +\mathbb 1\\
X\otimes Z & Z\otimes X & Y\otimes Y & +\mathbb 1\\ \hline
+\mathbb 1 & +\mathbb 1 & -\mathbb 1 &
\end{array}
\tag{7.1}
$$

**Symbols**

- Entries: two-qubit Pauli observables (dimensionless, eigenvalues $\pm1$). The margins give the product of the three operators in each row and column.

Every observable has eigenvalues $\pm1$. The three in any row commute with each other, as do the three in any column, so each row and each column is a jointly measurable set, a **context**. Each observable belongs to two contexts. The products are operator identities: for instance $(X\otimes Z)(Z\otimes X)=XZ\otimes ZX=(-iY)\otimes(iY)=Y\otimes Y$, so the third row multiplies to $+\mathbb 1$, while $(X\otimes X)(Z\otimes Z)=XZ\otimes XZ=-Y\otimes Y$, so the third column multiplies to $-\mathbb 1$. A noncontextual assignment needs nine numbers $v=\pm1$ whose products along the rows are $+1,+1,+1$ and along the columns $+1,+1,-1$. Multiply all six conditions together: the row conditions give $\prod v=+1$, the column conditions give $\prod v=-1$. No assignment exists. $\blacksquare$

The argument is **state-independent**: it uses only the operators. It can be made into an inequality testable in the laboratory (Cabello 2008). With $R_k$ and $C_k$ the products of the three outcomes measured in row $k$ and column $k$,

$$
\langle\chi\rangle=\langle R_1\rangle+\langle R_2\rangle+\langle R_3\rangle+\langle C_1\rangle+\langle C_2\rangle-\langle C_3\rangle\ \le\ 4\ \ \text{(noncontextual)},\qquad \langle\chi\rangle_{\rm QM}=6\ \ \text{(every state)} .
\tag{7.2}
$$

**Symbols**

- $R_k$, $C_k$: product of the three $\pm1$ outcomes obtained when the observables of row $k$ (column $k$) are measured together (dimensionless).
- $\langle\chi\rangle$: the combination of the six average products defined by (7.2) (dimensionless, between $-6$ and $6$). It is unrelated to the Holevo quantity $\chi$ of (2.5).

The bound 4 holds because at most five of the six conditions can be met by fixed values (script 03 enumerates all $2^9$ assignments). Kirchmair et al. (2009) tested (7.2) with two trapped ${}^{40}\mathrm{Ca}^+$ ions and sequential non-demolition measurements, finding values well above 4 (about 5.5 at best) for a range of input states, including separable ones.

Four remarks place the result.

1. *Dimension.* A single qubit ($d=2$) admits a noncontextual model for projective measurements, so contextuality starts at $d=3$. The simplest state-dependent test, the KCBS inequality (Klyachko et al. 2008), uses five projectors on a spin-1 system, cyclically orthogonal: $\sum_{i=1}^5\langle P_i\rangle\le2$ for noncontextual models, against a quantum maximum of $\sqrt5\approx2.236$. It was violated with single photons by Lapkiewicz et al. (2011). No entanglement and no composite system is involved.
2. *Bell's theorem as a special case.* If the observables in a context belong to different, spacelike-separated parties, compatibility is guaranteed by locality and noncontextuality becomes Bell locality. The square (7.1) converts directly: in the **magic-square game** Alice is given a row and Bob a column, each must return three signs obeying the product rule of (7.1), and they win if they agree on the shared cell. Sharing two Bell pairs and measuring the observables of their row and column, they win every time; the best classical strategy wins 8 times in 9 (script 03).
3. *Loopholes.* A contextuality test on one system must measure compatible observables in sequence, and real measurements are neither perfectly compatible nor perfectly sharp. The inequalities can be corrected for this, but there is no analogue of spacelike separation to enforce the assumption, so these experiments rest on more modelling than a loophole-free Bell test does.
4. *A resource.* Contextuality has turned out to be the property that distinguishes quantum computation from efficiently simulable stabiliser circuits: for qudits of odd prime dimension, a state is useful for magic-state distillation only if it exhibits contextuality with respect to stabiliser measurements (Howard et al. 2014; [Module 16](../16-quantum-computation/README.md)).

## 8. Continuous-variable entanglement

### 8.1 The two-mode squeezed vacuum and the EPR state

The entangled state of the original Einstein–Podolsky–Rosen paper was not a pair of spins but a pair of particles with perfectly correlated positions and anticorrelated momenta. Its physical realisation is a state of two harmonic-oscillator modes, in practice two beams of light. Use dimensionless quadratures for each mode,

$$
x=\frac{a+a^\dagger}{\sqrt2},\qquad p=\frac{a-a^\dagger}{i\sqrt2},\qquad[x,p]=i .
$$

**Symbols**

- $a$, $a^\dagger$: annihilation and creation operators of the mode, $[a,a^\dagger]=1$ (dimensionless).
- $x$, $p$: dimensionless position and momentum quadratures.

In this convention the vacuum has $\operatorname{Var}x=\operatorname{Var}p=\tfrac12$. (In the notation of [Module 04](../04-harmonic-oscillator/README.md), $x=\hat x/(\sqrt2\,x_{\rm zpf})$ and $p=\hat p/(\sqrt2\,p_{\rm zpf})$.) The **two-mode squeezed vacuum** (TMSV) is

$$
\lvert\psi_r\rangle=e^{\,r(a^\dagger b^\dagger-ab)}\lvert0,0\rangle=\frac{1}{\cosh r}\sum_{n=0}^{\infty}\tanh^nr\ \lvert n\rangle_A\lvert n\rangle_B .
\tag{8.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $a$, $b$ | annihilation operators of modes $A$ and $B$ | dimensionless |
| $r\ge0$ | two-mode squeeze parameter | dimensionless |
| $\lvert n\rangle$ | number (Fock) state with $n$ quanta | dimensionless |
| $x_A,p_A,x_B,p_B$ | quadratures of the two modes (used below) | dimensionless |

It is produced by non-degenerate parametric down-conversion, whose interaction Hamiltonian $i\hbar g(a^\dagger b^\dagger-ab)$ creates photons in pairs ($r=gt$), or by interfering two oppositely squeezed single-mode vacua on a 50:50 beam splitter. Equation (8.1) is already a Schmidt decomposition, with weights $\lambda_n=(1-\tanh^2r)\tanh^{2n}r$. These are geometric, so each mode alone is in a *thermal* state with mean occupation $\bar n=\sinh^2r$, and the entropy of entanglement is the thermal entropy of Module 04,

$$
S=\cosh^2r\,\log_2\cosh^2r-\sinh^2r\,\log_2\sinh^2r\ \ \xrightarrow{\ r\gg1\ }\ \frac{2r}{\ln2}-\log_2\frac4e .
$$

Entanglement makes a pure state look locally like heat. The same structure, with $\tanh^2r$ equal to the Boltzmann factor at the Unruh temperature, is the Unruh effect ([Module 28](../28-curved-spacetime-holography/README.md)). In the Heisenberg picture the transformation is $a\to a\cosh r+b^\dagger\sinh r$, $b\to b\cosh r+a^\dagger\sinh r$, so $x_A-x_B\to e^{-r}(x_A-x_B)$ and $p_A+p_B\to e^{-r}(p_A+p_B)$, giving

$$
\operatorname{Var}(x_A-x_B)=\operatorname{Var}(p_A+p_B)=e^{-2r} .
\tag{8.2}
$$

**Symbols**

- $\operatorname{Var}O=\langle O^2\rangle-\langle O\rangle^2$: variance of the observable $O$ (dimensionless here; 1 for each of these combinations in the two-mode vacuum).

The two combinations commute, $[x_A-x_B,\,p_A+p_B]=i-i=0$, so nothing prevents both from being sharp. As $r\to\infty$ the state tends to the (unnormalisable) EPR state, whose position-space wavefunction is $\psi(x_A,x_B)\propto\delta(x_A-x_B)$, or equivalently $\tilde\psi(p_A,p_B)\propto\delta(p_A+p_B)$ in momentum space: a simultaneous eigenstate of $x_A-x_B$ and $p_A+p_B$ with both eigenvalues zero. Measuring $x_A$ predicts $x_B$, measuring $p_A$ predicts $p_B$. (EPR's original state had $x_A-x_B=x_0$, a fixed separation; the constant changes nothing.) Squeezing is quoted in decibels, $-10\log_{10}e^{-2r}$; 10 dB is $r=1.15$.

### 8.2 The Duan and Simon criteria

**Duan criterion.** For a product state, $\operatorname{Var}(x_A-x_B)+\operatorname{Var}(p_A+p_B)=[\operatorname{Var}x_A+\operatorname{Var}p_A]+[\operatorname{Var}x_B+\operatorname{Var}p_B]$, and each bracket is at least $2\sqrt{\operatorname{Var}x\operatorname{Var}p}\ge1$ by the uncertainty relation. For a mixture $\sum_kq_k\rho_k$, the variance of any observable is at least the average of the variances in the components. Therefore (Duan, Giedke, Cirac and Zoller 2000)

$$
\rho\ \text{separable}\ \Rightarrow\ \operatorname{Var}(x_A-x_B)+\operatorname{Var}(p_A+p_B)\ \ge\ 2 .
\tag{8.3}
$$

The TMSV gives $2e^{-2r}<2$ for every $r>0$. The left side is measured directly by homodyne detection of the two beams, so (8.3) is an experimental entanglement witness requiring two settings.

**Simon criterion.** Collect the quadratures as $R=(x_A,p_A,x_B,p_B)$ and define the covariance matrix and the symplectic form

$$
\sigma_{ij}=\tfrac12\langle R_iR_j+R_jR_i\rangle-\langle R_i\rangle\langle R_j\rangle,\qquad
\Omega=\begin{pmatrix}0&1\\-1&0\end{pmatrix}\oplus\begin{pmatrix}0&1\\-1&0\end{pmatrix},\qquad
\sigma+\tfrac i2\Omega\ge0 .
\tag{8.4}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\sigma$ | $4\times4$ real symmetric covariance matrix; a Gaussian state is fixed by $\sigma$ and the means | dimensionless |
| $\Omega$ | symplectic form, $[R_i,R_j]=i\Omega_{ij}$ | dimensionless |
| $\nu_\pm$ | symplectic eigenvalues of $\sigma$: the moduli of the eigenvalues of $i\Omega\sigma$ (used below) | dimensionless |

The inequality is the uncertainty principle for two modes; equivalently both symplectic eigenvalues satisfy $\nu_\pm\ge\tfrac12$. They are the variances of the normal modes into which a canonical transformation brings $\sigma$ (Williamson's theorem), the phase-space counterpart of a normal-mode decomposition. For the TMSV,

$$
\sigma_r=\frac12\begin{pmatrix}\cosh2r\,\mathbb 1_2&\sinh2r\,Z\\ \sinh2r\,Z&\cosh2r\,\mathbb 1_2\end{pmatrix},\qquad Z=\operatorname{diag}(1,-1) .
$$

**Symbols**

- $\sigma_r$: covariance matrix of the two-mode squeezed vacuum (8.1) in the ordering $(x_A,p_A,x_B,p_B)$; $\mathbb 1_2$: the $2\times2$ identity (dimensionless).

Transposition of a density operator is time reversal, which in phase space is the mirror reflection $p\to-p$ (the Wigner function obeys $W(x,p)\to W(x,-p)$). Partial transposition is therefore $p_B\to-p_B$, and the PPT criterion becomes: the reflected matrix $\tilde\sigma$ must still obey (8.4). With $\tilde\nu_-$ the smaller symplectic eigenvalue of $\tilde\sigma$ (Simon 2000; Vidal and Werner 2002),

$$
\rho\ \text{separable}\ \Rightarrow\ \tilde\nu_-\ge\tfrac12,\qquad E_N=\max\{0,\,-\log_2(2\tilde\nu_-)\} .
\tag{8.5}
$$

**Symbols**

- $\tilde\sigma$: covariance matrix after $p_B\to-p_B$; $\tilde\nu_-$: its smallest symplectic eigenvalue (dimensionless).
- $E_N$: logarithmic negativity (3.3) of the Gaussian state (ebits).

For Gaussian states of one mode against one mode (indeed one against any number) the criterion is necessary and sufficient. For the TMSV the reflection turns the block $\sinh2r\,Z$ into $\sinh2r\,\mathbb 1$, and $\tilde\nu_\pm=\tfrac12e^{\pm2r}$, so

$$
E_N=\frac{2r}{\ln2}\ \text{ebits},
$$

about 0.33 ebit per decibel of squeezing, in agreement with the direct evaluation $\lVert\rho^{T_B}\rVert_1=(\sum_n\sqrt{\lambda_n})^2=e^{2r}$. Loss is equally simple: a channel of transmittance $\eta$ maps $\sigma\to\eta\,\sigma+(1-\eta)\tfrac12\mathbb 1$, and with the same loss on both arms $\tilde\nu_-=\tfrac12[1-\eta(1-e^{-2r})]$. This is below $\tfrac12$ for every $\eta>0$: loss alone degrades Gaussian entanglement but never destroys it completely, while $E_N$ saturates at $-\log_2(1-\eta)$ however hard the source is squeezed (Worked example 3; script 04 confirms the formula against a Fock-space calculation). A caution for network design: Gaussian entanglement cannot be distilled with Gaussian operations alone (Eisert, Scheel and Plenio 2002), so repeaters for continuous variables need a non-Gaussian element such as photon counting.

## 9. Quantum key distribution

### 9.1 BB84 and the intercept-resend attack

A one-time pad is perfectly secret if the two parties share a random key as long as the message and use it once. Quantum key distribution (QKD) is a method of growing such a key over an insecure quantum channel and an authenticated public classical channel. In **BB84** (Bennett and Brassard 1984):

1. Alice sends qubits, each prepared at random in one of the four states $\lvert0\rangle,\lvert1\rangle$ ($Z$ basis) or $\lvert\pm\rangle$ ($X$ basis).
2. Bob measures each in $Z$ or $X$ at random.
3. They announce their bases and keep the rounds in which the bases agree (**sifting**, half the rounds).
4. They reveal a random sample of the sifted bits to estimate the **quantum bit error rate** $Q$.
5. If $Q$ is below a threshold they correct the remaining errors (**information reconciliation**) and compress the result with a randomly chosen hash function (**privacy amplification**).

The simplest attack shows why errors measure eavesdropping. Eve intercepts a fraction $f$ of the qubits, measures each in $Z$ or $X$ at random and sends on the state she found. On a sifted round she intercepted, she chose the wrong basis with probability $\tfrac12$, in which case her resent state gives Bob a random result, wrong half the time. Hence

$$
Q=\frac f4,\qquad\text{Eve knows a fraction}\ \frac f2\ \text{of the sifted key} .
\tag{9.1}
$$

**Symbols**

- $f$: fraction of qubits intercepted (dimensionless).
- $Q$: probability that a sifted bit differs between Alice and Bob (dimensionless). Throughout Section 9 $Q$ is this error rate, not the quantum capacity of (2.6).

Full interception gives 25 % errors. The disturbance is not a feature of this attack: it follows from the impossibility of distinguishing non-orthogonal states without disturbing them. But intercept-resend is not the best attack, and a security proof must bound what *any* attack allowed by quantum mechanics can learn.

### 9.2 The idea of the security proof

*Step 1: an entanglement-based picture.* Alice preparing a random $Z$ or $X$ eigenstate is indistinguishable, to anyone outside her laboratory, from Alice preparing $\lvert\Phi^+\rangle$, sending half and later measuring her half in $Z$ or $X$. So BB84 is equivalent to a protocol in which a source, which may as well be Eve, distributes pairs. The most general attack is then a pure state $\rho_{ABE}$ of all the pairs and Eve's system.

*Step 2: an uncertainty relation with quantum memory.* For Alice's two complementary qubit measurements and any state of three systems (Berta et al. 2010),

$$
H(Z_A\vert E)+H(X_A\vert B)\ \ge\ 1 .
\tag{9.2}
$$

**Symbols**

- $Z_A$, $X_A$: the classical outcomes of Alice's measurement in the $Z$ or $X$ basis.
- $H(\,\cdot\,\vert E)$, $H(\,\cdot\,\vert B)$: conditional von Neumann entropies (2.2) of that outcome given Eve's system or Bob's system (bits).

If Bob can predict Alice's $X$ outcome, Eve is ignorant of her $Z$ outcome. This is monogamy (Section 4) in entropic form.

*Step 3: the key rate.* One-way post-processing extracts secret bits at the rate (Devetak and Winter 2005) $r=H(Z_A\vert E)-H(Z_A\vert B)$: Eve's ignorance, minus what must be disclosed to correct Bob's errors. Insert (9.2) and bound Bob's conditional entropies by the binary entropy of the observed error rates, $H(X_A\vert B)\le h(Q_X)$ and $H(Z_A\vert B)\le h(Q_Z)$:

$$
r\ \ge\ 1-h(Q_X)-h(Q_Z)=1-2h(Q)\quad\text{for}\ Q_X=Q_Z=Q .
\tag{9.3}
$$

**Symbols**

- $r$: secret bits per sifted bit in the limit of many rounds (dimensionless). In this section $r$ is a key rate, not the squeeze parameter of Section 8.
- $Q_X,Q_Z$: error rates in the two bases (dimensionless).

The rate vanishes at $Q=11.0\,\%$. This is the result first obtained by Shor and Preskill (2000) by a different route: they showed that error correction plus privacy amplification is equivalent to distilling Bell pairs with a quantum error-correcting code ([Module 16](../16-quantum-computation/README.md)), one half correcting bit errors and the other phase errors. Everything Eve might do is covered; nothing is assumed about her technology. What *is* assumed is everything inside the laboratories: that Alice's source emits the stated qubit states, that Bob's detectors measure the stated observables, and that nothing else leaks. With finitely many rounds $n$ there are corrections of order $1/\sqrt n$ from parameter estimation, and the security statement becomes "the key is indistinguishable from an ideal one except with probability $\epsilon$".

### 9.3 E91 and device independence

Ekert's protocol (1991, "E91") starts from distributed entangled pairs: Alice and Bob each measure their half along randomly chosen directions, use the rounds with matching directions for key, and use the others to test a CHSH inequality, whose violation was Ekert's evidence that no eavesdropper holds a copy of the outcomes. If the devices are trusted the Bell test is not needed: measuring each half in $Z$ or $X$ at random (the BBM92 protocol of Bennett, Brassard and Mermin, 1992) is exactly the entanglement-based picture of Step 1, with the same rate (9.3), and it is what satellite entanglement-based QKD implements. In its modern, **device-independent** (DI) form, the Bell test replaces the assumptions about the devices: if the observed statistics violate a Bell inequality without loopholes, the outcomes cannot have been predetermined, whatever is inside the boxes, and monogamy bounds Eve's knowledge in terms of the CHSH value $S$ alone. Against collective attacks (Acín et al. 2007),

$$
r\ \ge\ 1-h(Q)-h\!\left(\frac{1+\sqrt{(S/2)^2-1}}{2}\right) .
\tag{9.4}
$$

**Symbols**

- $S$: observed CHSH value, $2<S\le2\sqrt2$ (dimensionless).
- $Q$: error rate of the key-generating measurement pair (dimensionless).

At $S=2\sqrt2$ the last term vanishes and Eve knows nothing; at $S=2$ it is 1 and she may know everything. For Werner-type noise ($S=2\sqrt2\,p$, $Q=(1-p)/2$) the rate is positive only for $p>0.857$, that is $S>2.42$ and $Q<7.1\,\%$, together with closure of the detection loophole. This is far more demanding than (9.3), and it took until 2022 for three experiments to meet it: Nadlinger et al. with trapped ions 2 m apart, Zhang et al. with atoms 400 m apart, and Liu et al. with photons. Only the first distilled an actual key with finite-size security (about $10^5$ bits in eight hours); the other two demonstrated statistics that give a positive asymptotic rate. In 2026 a group at USTC reported device-independent key generation between single-atom nodes with finite-size security over 11 km of fibre and a positive asymptotic rate up to 100 km (Lu et al., *Science*). The rates remain far below those of ordinary QKD.

### 9.4 Practice: sources, loss and repeaters

Real systems depart from the ideal protocol in ways that security proofs have had to absorb.

- *Weak laser pulses* occasionally contain two photons, one of which Eve can keep. The **decoy-state** method (Hwang 2003; Lo, Ma and Chen 2005) varies the pulse intensity at random to bound the single-photon contribution, restoring a key rate proportional to the channel transmittance $\eta$.
- *Detectors* are the usual target of practical attacks (for instance blinding avalanche photodiodes with bright light, Lydersen et al. 2010). **Measurement-device-independent** QKD (Lo, Curty and Qi 2012) has both parties send states to an untrusted middle station that performs a Bell measurement, removing all detector side channels.
- *Loss* is the fundamental limit. Fibre transmittance is $\eta=10^{-\alpha L/10}$ with $\alpha\approx0.2$ dB/km at 1550 nm (0.16 dB/km for the best fibre), and the no-cloning theorem forbids amplification. Any protocol over a lossy channel without a repeater obeys the bound of Pirandola, Laurenza, Ottaviani and Banchi (PLOB, 2017),

$$
K\ \le\ -\log_2(1-\eta)\ \approx\ 1.44\,\eta\quad(\eta\ll1) .
\tag{9.5}
$$

**Symbols**

- $K$: secret bits per channel use (dimensionless); $\eta$: channel transmittance (dimensionless).
- $\alpha$: attenuation (dB/km); $L$: fibre length (km).

**Twin-field** QKD (Lucamarini et al. 2018) has both parties send phase-locked weak pulses to a middle station where single-photon interference is detected; a key bit then needs only one photon to survive half the distance, and the rate scales as $\sqrt\eta$, beating (9.5) without a quantum memory (the middle station is the repeater in the sense of the bound).

State of the art, as verified in 2026:

| What | Value | Reference |
|---|---|---|
| Longest fibre QKD | 1002 km, twin-field; 0.0034 bit/s (asymptotic analysis; 952 km with finite-size analysis) | Liu et al., Phys. Rev. Lett. 2023 |
| Satellite-to-ground BB84 (*Micius*, 500 km orbit) | up to 1200 km slant range, kilohertz key rates | Liao et al., Nature 2017 |
| Entanglement-based QKD, no trusted relay | ground stations 1120 km apart, 0.12 bit/s | Yin et al., Nature 2020 |
| Integrated network | 4600 km: fibre backbone Beijing–Shanghai with trusted nodes, plus satellite links | Chen et al., Nature 2021 |
| Intercontinental, microsatellite as trusted relay | Beijing–Stellenbosch, 12 900 km | Li et al., Nature 2025 |
| Device-independent QKD | 11 km with finite-size security; positive asymptotic rate to 100 km | Lu et al., Science 2026 |

Two qualifications apply. The long fibre networks rely on **trusted nodes**, where the key exists in classical form and must be physically protected; only entanglement-based or repeater-based links remove that assumption. And QKD has a competitor: post-quantum public-key cryptography, standardised by NIST in 2024, which needs no new hardware but rests on computational assumptions. Several national security agencies (among them the NSA in the United States, the NCSC in the United Kingdom, ANSSI in France and the BSI in Germany, in position papers issued between 2020 and 2024) recommend the latter for most uses; QKD's distinctive claim is security that does not depend on future algorithms or computers.

**Quantum repeaters** aim to remove both the trusted nodes and the exponential loss. Entanglement is created over short segments, stored in quantum memories, purified (3.8) and extended by **entanglement swapping**, a Bell measurement on two memories at a node that teleports entanglement across it (Briegel, Dür, Cirac and Zoller 1998). In 2024 three groups reported entanglement between quantum memories over deployed metropolitan fibre: silicon-vacancy centres linked through a 35 km fibre loop in Boston (Knaut et al.), three atomic-ensemble nodes up to 12.5 km apart in Hefei (Liu et al.), and nitrogen-vacancy centres in Delft and The Hague, 10 km apart (Stolk et al.). These are elementary links. As of 2026 no repeater chain has outperformed direct transmission over a deployed long-distance link.

## 10. Detecting entanglement in practice, and random states

### 10.1 State tomography

The density operator of $n$ qubits can be expanded in Pauli products,

$$
\rho=\frac{1}{2^n}\sum_{P\in\{\mathbb 1,X,Y,Z\}^{\otimes n}}\operatorname{Tr}(\rho P)\,P .
\tag{10.1}
$$

**Symbols**

- $P$: a tensor product of $n$ single-qubit Pauli or identity operators; $\operatorname{Tr}(\rho P)=\langle P\rangle$ is its expectation value (dimensionless).

Measuring all $4^n-1$ non-trivial expectation values therefore determines the state. Local measurements in the $3^n$ settings (each qubit in $X$, $Y$ or $Z$) provide them. This is a linear inverse problem and has the usual pathologies: with finite counts the linear estimate (10.1) is generally not a positive operator, so one fits a physical state instead, typically by maximum likelihood, which is a constrained and biased estimator whose errors need care. The fundamental obstacle is the exponential number of parameters. Full tomography has been carried through for registers of about ten qubits and no further: Häffner et al. (2005) reconstructed an eight-ion W state from $3^8=6561$ settings. Compressed sensing reduces the cost for nearly pure states, and matrix-product-state tomography for states with limited entanglement, but for generic states there is no shortcut.

### 10.2 Certifying entanglement without tomography

In practice one asks a narrower question and designs the measurement for it.

*Witnesses.* A fidelity witness such as (5.2) needs only the expectation value of one projector. For the GHZ state,

$$
F_{\rm GHZ}=\tfrac12\big(P_{0\cdots0}+P_{1\cdots1}\big)+\lvert\rho_{0\cdots0,\,1\cdots1}\rvert .
\tag{10.2}
$$

**Symbols**

- $P_{0\cdots0}$, $P_{1\cdots1}$: populations of the two basis states (dimensionless).
- $\rho_{0\cdots0,1\cdots1}$: the coherence between them (dimensionless). It is obtained from the amplitude of the oscillation, $\propto\cos(n\varphi)$, of the parity after every qubit is rotated about an equatorial axis at angle $\varphi$.

About $n+1$ settings therefore suffice instead of $3^n$. With this method IBM reported in October 2025 a 120-qubit GHZ state on a superconducting processor with $F_{\rm GHZ}=0.56(3)$, above the threshold $\tfrac12$ of (5.2), using error detection with post-selection that kept 28 % of the runs (a preprint at the time of writing). For graph states whose graph is two-colourable (the line and square-lattice cluster states, and the star graph), the $n$ stabilisers (5.4) give witnesses measurable in two local settings: $X$ on one colour and $Z$ on the other, and the reverse (Tóth and Gühne 2005).

*Randomised measurements.* Applying random single-qubit rotations before measuring, and correlating the outcomes across repetitions, gives the purity $\operatorname{Tr}\rho_A^2$ of any subsystem and hence its second Rényi entropy, without reconstructing $\rho$ (Brydges et al. 2019, for partitions of up to 10 ions). The **classical shadow** method (Huang, Kueng and Preskill 2020) organises the same data so that $M$ local observables can be predicted from a number of runs growing only as $\log M$.

*Device-independent certification.* A Bell violation certifies entanglement with no trust in the apparatus (Section 6), and a maximal one identifies the state: $S=2\sqrt2$ is achieved only by a state equivalent to a Bell pair (self-testing).

### 10.3 Page's theorem: the entanglement of a typical state

How entangled is a pure state chosen at random? Let $\lvert\psi\rangle$ be drawn from the uniform (Haar) measure on a system $A\otimes B$ of dimensions $m\le n$. The average purity of $\rho_A$ can be computed exactly. Write the purity with two copies of the state and the operator $\mathbb F_A$ that swaps the two copies of $A$: $\operatorname{Tr}\rho_A^2=\operatorname{Tr}[(\lvert\psi\rangle\langle\psi\rvert)^{\otimes2}(\mathbb F_A\otimes\mathbb 1_{BB})]$. The Haar average of two copies of a pure state in dimension $D=mn$ is the normalised projector onto the symmetric subspace, $(\mathbb 1+\mathbb F_A\mathbb F_B)/[D(D+1)]$. Since $\operatorname{Tr}\mathbb F_A=m$ and $\mathbb F^2=\mathbb 1$,

$$
\big\langle\operatorname{Tr}\rho_A^2\big\rangle=\frac{\operatorname{Tr}[\mathbb F_A\otimes\mathbb 1_{BB}]+\operatorname{Tr}[\mathbb 1_{AA}\otimes\mathbb F_B]}{mn(mn+1)}=\frac{mn^2+m^2n}{mn(mn+1)}=\frac{m+n}{mn+1} .
\tag{10.3}
$$

**Symbols**

- $m,n$: dimensions of $A$ and $B$ (dimensionless), $m\le n$; in this section $n$ is a dimension, not a number of qubits.
- $\mathbb F_A,\mathbb F_B$: operators swapping the two copies of $A$ (of $B$); $\langle\cdot\rangle$: Haar average.

For $n\gg m$ this is $\approx1/m+1/n$, barely above the minimum $1/m$. Because $S\ge-\ln\operatorname{Tr}\rho_A^2$ and $-\ln$ is convex, $\langle S\rangle\ge\ln m-\ln(1+m/n)$: a random state is within $m/n$ nats of maximal entanglement. The exact mean was conjectured by Page (1993) and proved soon after (Foong and Kanno 1994; Sánchez-Ruiz 1995; Sen 1996):

$$
\langle S(\rho_A)\rangle=\sum_{k=n+1}^{mn}\frac1k-\frac{m-1}{2n}\ \approx\ \ln m-\frac{m}{2n}\ \ \text{nats} .
\tag{10.4}
$$

**Symbols**

- $\langle S(\rho_A)\rangle$: Haar-averaged entanglement entropy, here in nats (divide by $\ln2$ for bits).

For $N$ qubits cut into $k$ and $N-k$, the entropy is $k$ bits minus $2^{2k-N}/(2\ln2)$: maximal to exponential accuracy for any subsystem smaller than half, and short of maximal by only $1/(2\ln2)=0.72$ bit at the half cut. The fluctuations are exponentially small too (script 04). Three consequences are worth keeping.

1. *Typical states look locally thermal.* Any subsystem smaller than half of a random pure state is almost exactly maximally mixed. This is the kinematic core of thermalisation in closed quantum systems ([Module 25](../25-many-body/README.md)).
2. *Volume law versus area law.* Random states have entropy proportional to subsystem size. Ground states of local Hamiltonians have entropy proportional to the boundary ([Module 27](../27-entanglement-in-field-theory/README.md)); they occupy a tiny, atypical corner of Hilbert space, which is why tensor networks can represent them.
3. *The Page curve.* If a black hole evaporates unitarily and its internal dynamics scramble information, the radiation is a subsystem of a random-like pure state: its entropy follows (10.4), rising until half the degrees of freedom have been emitted and then falling ([Module 28](../28-curved-spacetime-holography/README.md)).

A final caution against reading "more entangled" as "more useful": almost all states are *too* entangled to serve as resources for measurement-based quantum computation (Gross, Flammia and Eisert 2009). Useful entanglement is structured.

## Worked examples

### Worked example 1: what LOCC can and cannot do to a pure state

*Two qubits.* Alice and Bob share a Bell pair, $\lambda=(0.5,0.5)$, and want $\lvert\phi\rangle=\sqrt{0.8}\lvert00\rangle+\sqrt{0.2}\lvert11\rangle$, $\lambda_\phi=(0.8,0.2)$. Since $0.5\le0.8$, (1.3) holds and the conversion is certain. The construction of Section 1.2 with $\rho_\psi=\mathbb 1/2$ and the two permutations of $\rho_\phi$ gives Alice's measurement $M_1=\operatorname{diag}(\sqrt{0.8},\sqrt{0.2})$, $M_2=\operatorname{diag}(\sqrt{0.2},\sqrt{0.8})$, with $M_1^\dagger M_1+M_2^\dagger M_2=\mathbb 1$. Outcome 1 (probability $\tfrac12$) leaves $\lvert\phi\rangle$; outcome 2 leaves $\sqrt{0.2}\lvert00\rangle+\sqrt{0.8}\lvert11\rangle$, and both parties flip their qubit. One classical bit is sent. The entanglement falls from 1 to $h(0.2)=0.722$ ebit and cannot be recovered from this copy: the reverse conversion succeeds with probability at most $0.2/0.5=0.4$ by (1.4), achieved by the filter $M=\operatorname{diag}(\tfrac12,1)$, which passes with probability $0.8\times\tfrac14+0.2=0.4$ and leaves equal amplitudes.

*Two four-level systems.* Take $\lambda_1=(0.4,0.4,0.1,0.1)$ and $\lambda_2=(0.5,0.25,0.25,0)$.

| $k$ | 1 | 2 | 3 | 4 |
|---|---|---|---|---|
| partial sums of $\lambda_1$ | 0.40 | 0.80 | 0.90 | 1 |
| partial sums of $\lambda_2$ | 0.50 | 0.75 | 1.00 | 1 |

At $k=1$ the first is smaller; at $k=2$ it is larger. Neither majorises the other: the states are **incomparable**, and neither can be made from the other with certainty, although $\lvert\psi_1\rangle$ has the larger entropy (1.722 against 1.500 ebits). Probabilistically, (1.4) for $\psi_1\to\psi_2$ gives the tail ratios $1/1$, $0.6/0.5$, $0.2/0.25$, and the minimum is $P_{\max}=0.8$. For $\psi_2\to\psi_1$ the last ratio is $0/0.1$, so $P_{\max}=0$: the Schmidt rank cannot grow from 3 to 4.

*Catalysis.* Lend the parties a two-qubit state with $\lambda_c=(0.6,0.4)$. The products, sorted, have partial sums

| $k$ | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---|---|---|---|---|---|---|---|
| $\lambda_1\otimes\lambda_c$ | 0.24 | 0.48 | 0.64 | 0.80 | 0.86 | 0.92 | 0.96 | 1 |
| $\lambda_2\otimes\lambda_c$ | 0.30 | 0.50 | 0.65 | 0.80 | 0.90 | 1.00 | 1 | 1 |

and now every entry of the first row is at most the one below it. So $\lvert\psi_1\rangle\lvert c\rangle\to\lvert\psi_2\rangle\lvert c\rangle$ is possible with certainty, and the catalyst is returned intact. Script 02 reproduces these numbers.

### Worked example 2: entanglement delivered from orbit

In 2017 the *Micius* satellite distributed polarisation-entangled photon pairs to two ground stations 1203 km apart (Yin et al., *Science*). The measured CHSH value was $S=2.37\pm0.09$ and the state fidelity $0.869\pm0.085$. Model the delivered state as a Werner state and ask what it is worth.

*Visibility.* $p=S/2\sqrt2=0.838$, so $F=(1+3p)/4=0.878$, consistent with the measured fidelity. The state is far above the entanglement threshold $p=\tfrac13$ and above the CHSH threshold 0.707.

*Measures.* From Section 3: concurrence $C=2F-1=0.757$; negativity $\mathcal N=(3p-1)/4=0.378$; $E_N=\log_2(2F)=0.813$; $E_F=h\big(\tfrac12+\tfrac12\sqrt{1-C^2}\big)=h(0.827)=0.665$; $E_R=1-h(F)=0.466$; hashing bound $1-S(\rho)=1-[h(F)+(1-F)\log_23]=0.274$. In ebits per pair,

$$
\underbrace{0.274}_{\text{hashing}}\ \le\ E_D\ \le\ \underbrace{0.466}_{E_R}\ \le\ \underbrace{0.665}_{E_F}\ ,\qquad E_D\le\underbrace{0.813}_{E_N} ,
$$

as (3.7) requires. To *make* such pairs from Bell pairs costs at most 0.665 each; from them one can distil between 0.27 and 0.47 Bell pairs each. The gap is the irreversibility of mixed-state entanglement.

*Distillation by recurrence.* One round of (3.8) gives $F'=0.909$ with success probability 0.851, consuming two pairs per attempt: a yield of 0.43 improved pairs per input pair. Six rounds reach $F=0.984$ at a yield of 0.9 %. Recurrence is simple but wasteful; it is used to get above the fidelity at which hashing-type protocols become efficient.

*Key.* With errors $Q=(1-p)/2=8.1\,\%$ in each basis, (9.3) gives $r=1-2h(0.081)=0.19$ secret bit per sifted pair: the link could generate key, though the uncertainty on $S$ spans $r=0.08$ to $0.31$. Device-independent key is not available: (9.4) needs $S>2.42$, and here $r_{\rm DI}=-0.09$. The measured pair rate was about 1 per second, so this was a demonstration, not a service; the same group reached 0.12 bit/s of entanglement-based key over 1120 km in 2020.

### Worked example 3: 10 dB of two-mode squeezing, before and after a fibre

Eberle, Händchen and Schnabel (2013) produced two-mode squeezed vacuum at 1550 nm with about 10 dB of squeezing. For an ideal TMSV with $e^{-2r}=0.1$:

- $r=\tfrac12\ln10=1.151$; mean photon number per mode $\bar n=\sinh^2r=2.03$.
- Duan sum (8.3): $2e^{-2r}=0.20$, a factor ten below the separability bound of 2.
- $E_N=2r/\ln2=3.32$ ebits; entropy of entanglement $S=2.77$ ebits. The entropy is the operational figure for a pure state (Section 1.3), so a state with two photons per mode on average is worth nearly three Bell pairs per copy in the many-copy limit, although it cannot be converted into them by Gaussian operations. The logarithmic negativity is larger, as it always is for a pure state that is not maximally entangled (Section 3.2).

Now send each beam through 15 km of fibre at 0.2 dB/km, so $\eta=10^{-0.3}=0.50$ per arm. From Section 8.2, $2\tilde\nu_-=1-\eta(1-e^{-2r})=0.549$:

- Duan sum $=2\times0.549=1.10$: still below 2, still entangled.
- $E_N=-\log_20.549=0.87$ ebit, down from 3.32. Three decibels of loss has removed three quarters of the logarithmic negativity.
- The ceiling for *any* squeezing at this loss is $-\log_2(1-\eta)=1.00$ ebit, so the 10 dB source is already within 14 % of it. More squeezing would not help; less loss would.

At 50 km per arm ($\eta=0.1$) the state is still entangled, with $E_N=0.14$ ebit against a ceiling of 0.15. The pattern is general for continuous variables: strongly squeezed states are fragile, and the entanglement that survives a lossy channel is set by the channel, not the source.

### Worked example 4: BB84 errors, key and the rate–loss wall

*An attack below threshold.* Eve intercepts $f=30\,\%$ of the qubits. By (9.1) the users see $Q=7.5\,\%$, and she knows 15 % of the sifted key. They cannot tell this from 7.5 % of innocent noise, and need not: (9.3) gives $r=1-2h(0.075)=0.231$. Of every 1000 sifted bits, $1000\,h(0.075)=384$ are spent on error correction and a further 384 are removed by privacy amplification, leaving 231 bits about which Eve knows nothing. The removal is far more than the 150 bits she holds, because the proof must cover the best attack compatible with $Q=7.5\,\%$, not the one actually made. If she raises $f$ above $4\times11.0\,\%=44\,\%$ the protocol aborts. She can stop the key; she cannot learn it.

*Loss.* Over $L=1002$ km of fibre at 0.16 dB/km the loss is 160 dB, $\eta=9.3\times10^{-17}$. The repeaterless bound (9.5) is $1.3\times10^{-16}$ bit per pulse: with a 1 GHz source, about four bits per year, for *any* point-to-point protocol. Twin-field QKD scales as $\sqrt\eta=9.6\times10^{-9}$, eight orders of magnitude better, and the 2023 experiment over this distance reported 0.0034 bit/s. That is one 256-bit key per 21 hours: a proof of scaling. For comparison, a satellite downlink loses photons mainly by diffraction, as $1/L^2$ and not exponentially, which is why the 1203 km link of Worked example 2 was between 12 and 17 orders of magnitude more efficient than fibre of the same length.

### Worked example 5: how entangled is a random state?

For two qubits ($m=n=2$), (10.4) gives $\langle S\rangle=\tfrac13+\tfrac14-\tfrac14=\tfrac13$ nat $=0.48$ bit: a random two-qubit pure state has about half an ebit. For 12 qubits cut in half ($m=n=64$), $\langle S\rangle=6-0.72=5.28$ bits, and script 04 finds a sample-to-sample standard deviation of 0.012 bit. For 53 qubits, the size of the 2019 Sycamore random-circuit experiment, cut into 26 and 27, $\langle S\rangle=26-\tfrac{1}{4\ln2}=25.64$ bits out of a possible 26, and the average purity (10.3) of the smaller half is $1.5\times2^{-26}$. By contrast a 53-qubit GHZ state or one-dimensional cluster state has exactly 1 bit across the same cut. Deep random circuits produce states near the top of this range, which is what makes them hard to simulate classically, and structured states near the bottom are what tensor networks ([Module 25](../25-many-body/README.md)) exploit.

## Applications

**Quantum key distribution.** The deployed technology of this module; Section 9.4 gives the 2026 state of the art. Commercial fibre systems run decoy-state BB84 or continuous-variable protocols over metropolitan distances at kilobit- to megabit-per-second key rates; national backbones use trusted nodes; satellites extend the reach to intercontinental distances with the satellite as a trusted relay.

**Certified randomness.** A Bell violation certifies that outcomes were not predetermined, so it certifies fresh random bits with no trust in the devices (Pironio et al. 2010, with two ions; Bierhorst et al. 2018, with a loophole-free photonic test at NIST). In 2025 a different route was demonstrated on a 56-qubit trapped-ion computer: randomness certified by the classical hardness of simulating random circuits rather than by nonlocality (Liu et al., *Nature*).

**Entanglement-enhanced measurement.** Squeezed light in gravitational-wave detectors and spin-squeezed or GHZ-type states in atomic clocks and interferometers are applications of Sections 5 and 8; [Module 17](../17-quantum-metrology-sensing/README.md) derives what they gain. Nichol et al. (2022) entangled two ${}^{88}\mathrm{Sr}^+$ optical clocks 2 m apart through a photonic link and observed the reduced uncertainty in their frequency comparison.

**Quantum computing.** Stabiliser states and their entropies (Section 5.2) are the language of error correction, and GHZ fidelity (10.2) is a standard benchmark of processors. Distillation (3.8) reappears as magic-state distillation and as the purification step of every repeater and modular-computer architecture.

**Many-body physics.** Entanglement entropy has been measured in optical lattices by interfering two copies of a many-body state (Islam et al. 2015) and by randomised measurements on ion chains (Brydges et al. 2019). Negativity and mutual information are the tools for mixed and thermal states in [Module 27](../27-entanglement-in-field-theory/README.md).

**Gravity as a quantum channel.** Section 1 has a direct foundational use. LOCC cannot create entanglement; therefore, if two masses that interact only gravitationally become entangled, the gravitational interaction cannot be a classical channel (Bose et al. 2017; Marletto and Vedral 2017). The experiment needs micron-scale masses in superposition and has not been performed as of 2026; [Module 29](../29-foundations-interpretations/README.md) and [Module 30](../30-frontiers/README.md) discuss its status and interpretation.

**Geophysics.** No geophysical instrument in service uses the entanglement theory of this module directly, and it would be misleading to suggest otherwise. The points of contact are indirect: entangled and squeezed states in the atom interferometers and clocks proposed for gravimetry and chronometric geodesy (Module 17), quantum-secured links for satellites and critical infrastructure, and methods (tomography as a constrained inverse problem, compressed sensing, random-matrix typicality) that a geophysicist will recognise and can contribute to.

## Computational lab

Run each script from the repository root, for example `.venv/bin/python modules/15-entanglement-theory/code/01_entanglement_measures.py`. Each asserts its results against the closed forms quoted in the text.

**`01_entanglement_measures.py`** implements the partial transpose (3.1), negativity (3.3), Wootters' concurrence (3.5) and the realignment norm (3.9). It checks them on pure states, Werner states and the amplitude-damped Bell pair of Section 3.3; verifies $S_{\max}=2\sqrt2\,p$ and, by Monte Carlo over the hidden variable, the local-hidden-state model of Section 6 at $p=\tfrac12$; confirms on 3000 random states that $2\mathcal N\le C$; shows that the Tiles state is PPT with realignment norm 1.087; and tests the monogamy relations (4.1)–(4.2) on GHZ, W and 2000 random three-qubit states.

![Entanglement measures for Werner states with the hierarchy thresholds; concurrence against negativity for random two-qubit states; the Coffman-Kundu-Wootters inequality for three qubits](figures/entanglement_measures.png)

*Left:* measures of the Werner state against $p$. The grey region is separable; vertical lines mark the onset of entanglement, steering and CHSH violation, and the red band is the interval containing $p_L$. All four measures are positive throughout the region where no Bell inequality can be violated. *Centre:* concurrence against $2\mathcal N$ for random mixed states; the damped Bell pair runs close to the lower edge. *Right:* every random pure state lies below the CKW line; the W state sits on it and the GHZ state at the opposite corner. Try: replace amplitude damping by dephasing; plot $E_F$ against $E_N$; find the two-qubit states of given $C$ with the smallest $\mathcal N$.

**`02_majorisation_locc.py`** tests majorisation (1.2) and Nielsen's criterion (1.3), then follows the proof: it writes $\lambda_\psi$ as a mixture of permutations of $\lambda_\phi$, builds the operators $M_j$, checks $\sum_jM_j^\dagger M_j=\mathbb 1$, and verifies that each outcome is carried to the target with unit fidelity by local unitaries. It reproduces Worked example 1, including the catalysis, estimates how often two random states are comparable, and evaluates the entanglement-concentration yield.

![Lorenz curves of two incomparable states; fraction of comparable random pairs against local dimension; entanglement concentration yield against number of copies](figures/majorisation_locc.png)

*Left:* cumulative Schmidt weights. A state can be converted into any state whose curve lies on or above its own; the two curves of Worked example 1 cross. *Centre:* the fraction of random pairs that are comparable is 1 for qubits and falls steadily with dimension (0.08 at $d=32$): incomparability is the rule. *Right:* yield of the Hamming-weight measurement for $q=0.2$, approaching $h(0.2)=0.722$ from below as $h-\tfrac{1}{2n}\log_2[2\pi e\,nq(1-q)]$; it passes the best single-copy average (0.4) at about seven copies. Try: search for a catalyst for another incomparable pair; implement Vidal's optimal probabilistic protocol.

**`03_bb84_and_mermin_peres.py`** simulates BB84 qubit by qubit with an intercept-resend eavesdropper and checks (9.1) for eleven values of $f$, then repeats the attack in the intermediate ("Breidbart") basis, which causes the same 25 % errors but gives Eve 0.40 bit per sifted bit instead of 0.50. It locates the zeros of (9.3) and (9.4), evaluates the numbers of Worked example 2, and runs a small end-to-end key extraction with a random-matrix hash, in which error correction is charged at the Shannon limit and not implemented, and a single wrong bit in a guess of the reconciled key is seen to change about half of the final key bits. The second half verifies every statement of Section 7 about the square (7.1), enumerates the 512 noncontextual assignments, and plays the magic-square game.

![BB84 error rate and eavesdropper knowledge against interception fraction; asymptotic key rates against error rate; distribution of the Mermin-Peres quantity over noncontextual assignments](figures/bb84_mermin_peres.png)

*Left:* simulated error rate and the fraction of key known to Eve, against (9.1). *Centre:* key rates. The dotted curve is what would be secure if intercept-resend were the only attack; the solid curves are secure against all attacks, and the device-independent one is the most demanding. *Right:* the values of $\chi$ over all noncontextual assignments never exceed 4; quantum mechanics gives 6. Try: add the six-state protocol (a third basis), for which $Q=f/3$ and the threshold is higher; give Bob's detectors dark counts.

**`04_page_and_two_mode_squeezing.py`** samples Haar-random states and compares the mean entropy and purity with (10.4) and (10.3) for five small systems, draws the Page curve of 12 qubits with GHZ and cluster states for contrast, checks the graph-state formula (5.5) on contiguous and non-contiguous cuts of the cluster state, and measures the concentration of the entropy. The second half builds the two-mode squeezed vacuum in Fock space, checks (8.2), (8.3) and $E_N=2r/\ln2$, applies loss with exact Kraus operators, and compares the logarithmic negativity with (8.5).

![Page curve for 12 qubits with GHZ and cluster states; mean deficit and standard deviation of the half-cut entropy against system size; logarithmic negativity of a lossy two-mode squeezed vacuum against squeezing](figures/page_and_squeezing.png)

*Left:* sampled entropies lie on Page's curve, just below the maximum, and far above the single bit of the GHZ and cluster states. *Centre:* the deficit at the half cut tends to $1/(2\ln2)$ bit while the spread falls as $2^{-N/2}$. *Right:* $E_N$ against squeezing for four transmittances $\eta$ per arm, with the ceilings $-\log_2(1-\eta)$ dotted (the ceiling for $\eta=0.9$, 3.32 ebits, coincides by accident with $E_N$ of the lossless 10 dB state). Try: unequal loss in the two arms; add thermal noise and find where the state becomes separable; replace Haar-random states by the output of a random brickwork circuit and watch the Page curve fill in with depth.

## Common pitfalls

- **"Correlated" is not "entangled".** The state $\tfrac12(\lvert00\rangle\langle00\rvert+\lvert11\rangle\langle11\rvert)$ is perfectly correlated in one basis and separable. Entanglement shows up as correlation in two or more incompatible bases, or as a negative conditional entropy.
- **Zero negativity does not mean separable.** PPT is necessary for separability and sufficient only for $2\times2$, $2\times3$ and certain Gaussian cases. Bound entangled states have $\mathcal N=0$.
- **Entangled does not mean distillable, steerable or Bell-nonlocal.** A Werner state with $p=0.45$ is entangled and distillable, yet has a local model for every measurement. A PPT entangled state is not even distillable.
- **There is no single measure of mixed-state entanglement.** $E_D$, $E_R$, $E_F$ and $E_N$ differ numerically and can order states differently; quote which one you mean. $E_N$ does not reduce to the entropy on pure states.
- **Entropy of a subsystem measures entanglement only for globally pure states.** For a mixed $\rho_{AB}$, $S(\rho_A)$ includes classical uncertainty; use a mixed-state measure.
- **More entanglement is not more nonlocality, nor more usefulness.** Detection-loophole-free Bell tests work better with weakly entangled states, W states survive losses that destroy GHZ states, and typical (nearly maximally entangled) states are useless for measurement-based computation.
- **Steering and teleportation do not signal.** Bob's reduced state never depends on what Alice does; the classical message is indispensable.
- **Majorisation runs "backwards".** LOCC takes $\lvert\psi\rangle$ to $\lvert\phi\rangle$ when $\lambda_\psi\prec\lambda_\phi$: the target is the more ordered, less entangled state. And two states of equal entropy need not be interconvertible.
- **QKD security is not "Eve causes 25 % errors".** That figure belongs to one naive attack. The proof bounds the information available to any attack from the observed error rate, and its guarantees hold only for devices that match the model, which is where real systems have been broken.
- **"Unconditional security" is conditional** on authenticated classical communication, on the correctness of quantum mechanics, and, except in device-independent protocols, on the device model. Trusted-node networks add the nodes to the list.
- **Contextuality is not nonlocality.** It needs neither entanglement nor separated parties, and the experimental loopholes are different.
- **A record GHZ fidelity above $\tfrac12$ certifies genuine multipartite entanglement, not a high-quality state.** Check also what post-selection was applied.

## Summary

| Equation | Meaning |
|---|---|
| $\rho=\sum_kq_k\rho_A^{(k)}\otimes\rho_B^{(k)}$ (1.1) | Separable state; everything else is entangled |
| $\lvert\psi\rangle\to\lvert\phi\rangle$ by LOCC iff $\lambda_\psi\prec\lambda_\phi$ (1.3) | Nielsen: LOCC can only make Schmidt spectra less uniform |
| $P_{\max}=\min_l\sum_{i\ge l}\lambda_{\psi,i}/\sum_{i\ge l}\lambda_{\phi,i}$ (1.4) | Vidal: best probabilistic conversion |
| $E_D=E_C=S(\rho_A)$ for pure states (1.5) | Asymptotic reversibility; the ebit is the unit |
| $S(\rho\Vert\sigma)=\operatorname{Tr}\rho(\log\rho-\log\sigma)\ge0$ (2.1) | Relative entropy; Klein's inequality |
| $S(\rho_{ABC})+S(\rho_B)\le S(\rho_{AB})+S(\rho_{BC})$ (2.3) | Strong subadditivity |
| $S(\mathcal N(\rho)\Vert\mathcal N(\sigma))\le S(\rho\Vert\sigma)$ (2.4) | Data processing: channels cannot increase distinguishability |
| $I(X{:}Y)\le\chi=S(\rho)-\sum_xp_xS(\rho_x)$ (2.5) | Holevo bound; one qubit carries at most one bit |
| $\rho$ separable $\Rightarrow\rho^{T_B}\ge0$ (3.1) | PPT criterion; sufficient only in $2\times2$ and $2\times3$ |
| $\mathcal N=(\lVert\rho^{T_B}\rVert_1-1)/2$, $E_N=\log_2\lVert\rho^{T_B}\rVert_1$ (3.3) | Negativity and logarithmic negativity |
| $C=\max\{0,\ell_1-\ell_2-\ell_3-\ell_4\}$, $E_F=h\big(\tfrac{1+\sqrt{1-C^2}}{2}\big)$ (3.5) | Concurrence and entanglement of formation of two qubits |
| $S(\rho_B)-S(\rho_{AB})\le E_D\le E_R\le E_F$, $E_D\le E_N$ (3.7) | Ordering of the measures; hashing bound |
| PPT $\Rightarrow E_D=0$; $\lVert\mathcal R(\rho)\rVert_1>1\Rightarrow$ entangled (3.9) | Bound entanglement and how to detect it |
| $C^2_{A\vert BC}\ge C^2_{AB}+C^2_{AC}$ (4.1) | Monogamy (CKW); the residual is the three-tangle |
| $K_a=X_a\prod_{b\in N(a)}Z_b$, $K_a\lvert G\rangle=\lvert G\rangle$ (5.4) | Graph state from its stabilisers |
| $S(\rho_A)=\operatorname{rank}_{\mathbb F_2}\Gamma_{AB}$ (5.5) | Entanglement of a graph state from the graph |
| $F_{\rm GHZ}>\tfrac12\Rightarrow$ GME (5.2) | Fidelity witness for genuine multipartite entanglement |
| Werner: entangled $p>\tfrac13$; steerable $p>\tfrac12$; CHSH $p>1/\sqrt2$ (Section 6) | Entanglement $\supsetneq$ steering $\supsetneq$ nonlocality |
| $\langle\chi\rangle\le4$ noncontextual, $=6$ quantum (7.2) | Mermin–Peres square: state-independent contextuality |
| $\lvert\psi_r\rangle=\operatorname{sech}r\sum_n\tanh^nr\,\lvert n,n\rangle$ (8.1) | Two-mode squeezed vacuum; EPR state as $r\to\infty$ |
| $\operatorname{Var}(x_A-x_B)+\operatorname{Var}(p_A+p_B)\ge2$ if separable (8.3) | Duan criterion |
| $E_N=\max\{0,-\log_2 2\tilde\nu_-\}$; TMSV: $2r/\ln2$ (8.5) | Simon criterion and Gaussian log-negativity |
| $Q=f/4$ (9.1) | BB84 errors from intercept-resend |
| $r\ge1-2h(Q)$ (9.3) | BB84 key rate against all attacks; zero at 11.0 % |
| $r\ge1-h(Q)-h\big(\tfrac{1+\sqrt{(S/2)^2-1}}{2}\big)$ (9.4) | Device-independent key rate from the CHSH value |
| $K\le-\log_2(1-\eta)$ (9.5) | Repeaterless (PLOB) bound on key per channel use |
| $\langle\operatorname{Tr}\rho_A^2\rangle=(m+n)/(mn+1)$ (10.3) | Mean purity of a subsystem of a random state |
| $\langle S\rangle\approx\ln m-m/2n$ (10.4) | Page: random states are almost maximally entangled |

## Further reading

**Textbooks and lecture notes**

- M. A. Nielsen and I. L. Chuang, *Quantum Computation and Quantum Information* (Cambridge, 2000): chapter 11 (entropy, strong subadditivity), chapter 12 (Holevo bound, capacities, majorisation and Nielsen's theorem, entanglement distillation, quantum key distribution).
- M. M. Wilde, *Quantum Information Theory*, 2nd edition (Cambridge, 2017), arXiv:1106.1445: chapters 11–12 (entropies and their inequalities) and the capacity chapters.
- J. Preskill, *Lecture Notes for Physics 229: Quantum Information and Computation* (Caltech), chapters on quantum Shannon theory and on entanglement.
- J. Watrous, *The Theory of Quantum Information* (Cambridge, 2018): separability, LOCC and majorisation with full proofs.
- A. Peres, *Quantum Theory: Concepts and Methods* (Kluwer, 1993): chapter 7 on contextuality.
- I. Bengtsson and K. Życzkowski, *Geometry of Quantum States* (Cambridge, 2nd edition 2017): the separable set, random states and Page's formula.

**Reviews**

- R. Horodecki, P. Horodecki, M. Horodecki and K. Horodecki, "Quantum entanglement", Rev. Mod. Phys. **81**, 865 (2009), arXiv:quant-ph/0702225.
- O. Gühne and G. Tóth, "Entanglement detection", Phys. Rep. **474**, 1 (2009), arXiv:0811.2803.
- N. Brunner, D. Cavalcanti, S. Pironio, V. Scarani and S. Wehner, "Bell nonlocality", Rev. Mod. Phys. **86**, 419 (2014), arXiv:1303.2849.
- R. Uola, A. C. S. Costa, H. C. Nguyen and O. Gühne, "Quantum steering", Rev. Mod. Phys. **92**, 015001 (2020), arXiv:1903.06663.
- C. Budroni, A. Cabello, O. Gühne, M. Kleinmann and J.-Å. Larsson, "Kochen-Specker contextuality", Rev. Mod. Phys. **94**, 045007 (2022), arXiv:2102.13036.
- C. Weedbrook et al., "Gaussian quantum information", Rev. Mod. Phys. **84**, 621 (2012), arXiv:1110.3234.
- F. Xu, X. Ma, Q. Zhang, H.-K. Lo and J.-W. Pan, "Secure quantum key distribution with realistic devices", Rev. Mod. Phys. **92**, 025002 (2020), arXiv:1903.09051.
- M. Hein, J. Eisert and H. J. Briegel, "Multiparty entanglement in graph states", Phys. Rev. A **69**, 062311 (2004), arXiv:quant-ph/0307130.

**Papers: entanglement theory**

- R. F. Werner, Phys. Rev. A **40**, 4277 (1989). Werner states and the first local model for an entangled state.
- C. H. Bennett, H. J. Bernstein, S. Popescu and B. Schumacher, Phys. Rev. A **53**, 2046 (1996). Concentration and dilution.
- C. H. Bennett, D. P. DiVincenzo, J. A. Smolin and W. K. Wootters, Phys. Rev. A **54**, 3824 (1996). Mixed-state entanglement and distillation.
- A. Peres, Phys. Rev. Lett. **77**, 1413 (1996); M. Horodecki, P. Horodecki and R. Horodecki, Phys. Lett. A **223**, 1 (1996). The partial-transpose criterion.
- M. Horodecki, P. Horodecki and R. Horodecki, Phys. Rev. Lett. **80**, 5239 (1998). Bound entanglement.
- C. H. Bennett et al., Phys. Rev. Lett. **82**, 5385 (1999). Unextendible product bases.
- E. Amselem and M. Bourennane, Nature Phys. **5**, 748 (2009); J. Lavoie, R. Kaltenbaek, M. Piani and K. J. Resch, Phys. Rev. Lett. **105**, 130501 (2010). Bound entanglement of four photons, and the dispute over the first claim.
- W. K. Wootters, Phys. Rev. Lett. **80**, 2245 (1998). Concurrence.
- V. Vedral, M. B. Plenio, M. A. Rippin and P. L. Knight, Phys. Rev. Lett. **78**, 2275 (1997). Relative entropy of entanglement.
- M. A. Nielsen, Phys. Rev. Lett. **83**, 436 (1999); G. Vidal, Phys. Rev. Lett. **83**, 1046 (1999); D. Jonathan and M. B. Plenio, Phys. Rev. Lett. **83**, 3566 (1999). Majorisation, optimal probability, catalysis.
- G. Vidal and R. F. Werner, Phys. Rev. A **65**, 032314 (2002). Negativity.
- V. Coffman, J. Kundu and W. K. Wootters, Phys. Rev. A **61**, 052306 (2000); T. J. Osborne and F. Verstraete, Phys. Rev. Lett. **96**, 220503 (2006). Monogamy.
- W. Dür, G. Vidal and J. I. Cirac, Phys. Rev. A **62**, 062314 (2000). GHZ and W classes.
- E. H. Lieb and M. B. Ruskai, J. Math. Phys. **14**, 1938 (1973). Strong subadditivity.
- D. N. Page, Phys. Rev. Lett. **71**, 1291 (1993), arXiv:gr-qc/9305007. Average entropy of a subsystem.

**Papers: steering, nonlocality, contextuality**

- H. M. Wiseman, S. J. Jones and A. C. Doherty, Phys. Rev. Lett. **98**, 140402 (2007). Steering defined.
- A. Acín, N. Gisin and B. Toner, Phys. Rev. A **73**, 062105 (2006). Werner states and Grothendieck's constant.
- S. Designolle et al., Phys. Rev. Research **5**, 043059 (2023), arXiv:2302.04721. Current bounds on $K_G(3)$.
- M. J. Renner, Phys. Rev. Lett. **132**, 250202 (2024), arXiv:2309.12290; Y. Zhang and E. Chitambar, Phys. Rev. Lett. **132**, 250201 (2024), arXiv:2309.09960. The exact steering threshold for all measurements.
- S. Kochen and E. P. Specker, J. Math. Mech. **17**, 59 (1967); N. D. Mermin, Phys. Rev. Lett. **65**, 3373 (1990) and Rev. Mod. Phys. **65**, 803 (1993); A. Peres, Phys. Lett. A **151**, 107 (1990).
- A. Cabello, Phys. Rev. Lett. **101**, 210401 (2008); G. Kirchmair et al., Nature **460**, 494 (2009); R. Lapkiewicz et al., Nature **474**, 490 (2011).
- M. Howard, J. Wallman, V. Veitch and J. Emerson, Nature **510**, 351 (2014). Contextuality and computation.

**Papers: continuous variables**

- L.-M. Duan, G. Giedke, J. I. Cirac and P. Zoller, Phys. Rev. Lett. **84**, 2722 (2000); R. Simon, Phys. Rev. Lett. **84**, 2726 (2000).
- Z. Y. Ou, S. F. Pereira, H. J. Kimble and K. C. Peng, Phys. Rev. Lett. **68**, 3663 (1992). The EPR paradox realised with light.
- T. Eberle, V. Händchen and R. Schnabel, Opt. Express **21**, 11546 (2013), arXiv:1305.3383.

**Papers: quantum cryptography and networks**

- C. H. Bennett and G. Brassard, in *Proceedings of IEEE International Conference on Computers, Systems and Signal Processing*, Bangalore (1984), p. 175; A. K. Ekert, Phys. Rev. Lett. **67**, 661 (1991).
- P. W. Shor and J. Preskill, Phys. Rev. Lett. **85**, 441 (2000), arXiv:quant-ph/0003004; I. Devetak and A. Winter, Proc. R. Soc. A **461**, 207 (2005); M. Berta et al., Nature Phys. **6**, 659 (2010), arXiv:0909.0950.
- C. H. Bennett, G. Brassard and N. D. Mermin, Phys. Rev. Lett. **68**, 557 (1992). Entanglement-based BB84 (BBM92).
- A. Acín et al., Phys. Rev. Lett. **98**, 230501 (2007). Device-independent security.
- H.-K. Lo, X. Ma and K. Chen, Phys. Rev. Lett. **94**, 230504 (2005); H.-K. Lo, M. Curty and B. Qi, Phys. Rev. Lett. **108**, 130503 (2012); M. Lucamarini et al., Nature **557**, 400 (2018).
- S. Pirandola, R. Laurenza, C. Ottaviani and L. Banchi, Nature Commun. **8**, 15043 (2017). The repeaterless bound.
- J. Yin et al., Science **356**, 1140 (2017); S.-K. Liao et al., Nature **549**, 43 (2017); J. Yin et al., Nature **582**, 501 (2020); Y.-A. Chen et al., Nature **589**, 214 (2021). Satellite and network experiments.
- Y. Liu et al., Phys. Rev. Lett. **130**, 210801 (2023), arXiv:2303.15795. Twin-field QKD over 1002 km.
- Y. Li et al., "Microsatellite-based real-time quantum key distribution", Nature **640**, 47 (2025), arXiv:2408.10994.
- D. P. Nadlinger et al., Nature **607**, 682 (2022); W. Zhang et al., Nature **607**, 687 (2022); W.-Z. Liu et al., Phys. Rev. Lett. **129**, 050502 (2022). Device-independent QKD.
- B.-W. Lu et al., Science **391**, 592 (2026), arXiv:2602.09596. Device-independent QKD with single atoms over up to 100 km.
- H.-J. Briegel, W. Dür, J. I. Cirac and P. Zoller, Phys. Rev. Lett. **81**, 5932 (1998); C. M. Knaut et al., Nature **629**, 573 (2024); J.-L. Liu et al., Nature **629**, 579 (2024); A. J. Stolk et al., Sci. Adv. **10**, eadp6442 (2024). Repeaters and metropolitan memory links.

**Papers: detection**

- H. Häffner et al., Nature **438**, 643 (2005). Eight-ion W state by full tomography.
- T. Brydges et al., Science **364**, 260 (2019); H.-Y. Huang, R. Kueng and J. Preskill, Nature Phys. **16**, 1050 (2020), arXiv:2002.08953.
- G. Tóth and O. Gühne, Phys. Rev. Lett. **94**, 060501 (2005). Witnesses for graph states from two local settings.
- A. Javadi-Abhari et al., "Big cats: entanglement in 120 qubits and beyond", arXiv:2510.09520 (2025).
