# Module 15: Problems

Difficulty marks are defined in [the notation page](../notation.md). Equation numbers refer to the [module notes](README.md). Entropies are in bits and $h(x)=-x\log_2x-(1-x)\log_2(1-x)$ throughout. Where physical constants are needed use $\hbar=1.05457\times10^{-34}$ J s, $k_B=1.38065\times10^{-23}$ J/K, $c=2.99792\times10^8$ m/s, $e=1.60218\times10^{-19}$ C. Solutions are in [solutions.md](solutions.md).

| # | Topic | Mark | Type |
|---|---|---|---|
| 1 | Majorisation and LOCC for two qutrits | ★ | analytic |
| 2 | A Bell pair mixed with a product state: PPT, negativity, concurrence, witness | ★ | analytic |
| 3 | Conditional entropy of Werner states; the Holevo bound for two non-orthogonal states | ★★ | analytic |
| 4 | The 2015 Delft loophole-free Bell test as a Werner state | ★★ | real system |
| 5 | Monogamy in W-type states | ★★ | analytic |
| 6 | Graph states: stabilisers and entanglement from the graph | ★★ | analytic |
| 7 | Mermin's inequality and noisy GHZ states | ★★ | analytic |
| 8 | A 10 dB two-mode squeezed source at 1550 nm | ★★ | real system |
| 9 | A fibre BB84 link with real detector parameters | ★★ | real system |
| 10 | Seven claims to criticise | ★★ | explain |
| 11 | Free, bound and no entanglement in one family of two-qutrit states | ★★★ | computational |
| 12 | E91 with finite statistics and the device-independent rate | ★★★ | computational |
| 13 | The Page curve, and how a random circuit reaches it | ★★★ | computational |

---

## Problem 1 ★ Majorisation and LOCC for two qutrits

**Given.** Three pure states of two qutrits with squared Schmidt coefficients

$$
\lambda_\alpha=(\tfrac12,\tfrac12,0),\qquad\lambda_\beta=(0.6,0.2,0.2),\qquad\lambda_\gamma=(\tfrac13,\tfrac13,\tfrac13).
$$

**Find.**

(a) For each ordered pair, whether the first state can be converted into the second by LOCC with certainty, using (1.3).

(b) The optimal probabilities $P_{\max}(\alpha\to\beta)$ and $P_{\max}(\beta\to\alpha)$ from (1.4).

(c) The entropy of entanglement of each state in ebits. Is "more entropy" sufficient for convertibility?

(d) An explicit set of measurement operators $\{M_j\}$ for Alice that implements $\gamma\to\alpha$, with the check that $\sum_jM_j^\dagger M_j=\mathbb 1$, and the state left after each outcome.

## Problem 2 ★ A Bell pair mixed with a product state

**Given.** The two-qubit state

$$
\rho(q)=q\,\lvert\Phi^+\rangle\langle\Phi^+\rvert+(1-q)\,\lvert01\rangle\langle01\rvert,\qquad\lvert\Phi^+\rangle=\frac{\lvert00\rangle+\lvert11\rangle}{\sqrt2},\quad0\le q\le1 ,
$$

where $q$ is the probability that the source emitted the Bell pair.

**Find.**

(a) The eigenvalues of the partial transpose $\rho^{T_B}$, and the range of $q$ for which $\rho$ is entangled.

(b) The negativity $\mathcal N(q)$ and logarithmic negativity $E_N(q)$ from (3.3).

(c) The concurrence $C(q)$ from (3.5) and the entanglement of formation at $q=\tfrac12$. (For a density matrix whose only non-zero off-diagonal elements are $\rho_{00,11}$ and $\rho_{01,10}$, (3.5) reduces to $C=2\max\{0,\ \lvert\rho_{00,11}\rvert-\sqrt{\rho_{01,01}\rho_{10,10}},\ \lvert\rho_{01,10}\rvert-\sqrt{\rho_{00,00}\rho_{11,11}}\}$; you may use this.)

(d) The relation between $2\mathcal N$ and $C$ for this family. Compare $\mathcal N$ at $C=\tfrac12$ with the Werner state of the same concurrence.

(e) The range of $q$ in which the fidelity witness $W=\tfrac12\mathbb 1-\lvert\Phi^+\rangle\langle\Phi^+\rvert$ detects the entanglement. Comment.

## Problem 3 ★★ Conditional entropy and the Holevo bound

**Given.** (i) The Werner state $\rho_W(p)$ of (3.2). (ii) An ensemble in which Alice sends $\lvert0\rangle$ or $\lvert+\rangle=(\lvert0\rangle+\lvert1\rangle)/\sqrt2$ with probability $\tfrac12$ each.

**Find.**

(a) $S(\rho_W)$, the mutual information $I(A{:}B)$ and the conditional entropy $S(A\vert B)$ as functions of $p$; their values at $p=\tfrac13$, $1/\sqrt2$ and 1; and the value of $p$ above which $S(A\vert B)<0$ (numerically, three significant figures). Where does that threshold sit in the hierarchy of Section 6?

(b) The Holevo quantity $\chi$ of ensemble (ii), and the mutual information obtained by Bob if he measures in the orthonormal basis placed symmetrically about the two states, $\{\cos\tfrac\pi8\lvert0\rangle-\sin\tfrac\pi8\lvert1\rangle,\ \sin\tfrac\pi8\lvert0\rangle+\cos\tfrac\pi8\lvert1\rangle\}$, and guesses the nearer state. Compare with $\chi$.

(c) A derivation, from strong subadditivity (2.3) and a purification, of the inequality $S(A\vert B)+S(A\vert C)\ge0$ for every three-party state, and a one-sentence interpretation.

## Problem 4 ★★ The 2015 Delft loophole-free Bell test as a Werner state

**Given.** Hensen et al. (2015) entangled two electron spins in diamond, 1.3 km apart, by entanglement swapping, and in 245 trials measured a CHSH value $S=2.42\pm0.20$. The trials accumulated at about one per hour (245 in roughly 220 hours). Model the spin–spin state as a Werner state.

**Find.**

(a) The visibility $p$, the singlet fidelity $F$, the concurrence, the negativity, $E_F$ and $E_R$ implied by the central value of $S$, and the range of $F$ allowed by the quoted uncertainty.

(b) The asymptotic key rates (9.3) and (9.4) that such pairs would support. Is device-independent key distribution possible with them?

(c) The statistical significance of the violation as quoted, treating the uncertainty as Gaussian; the number of trials, and the running time at the same rate, needed for a $5\sigma$ violation if the central value were unchanged.

(d) The number of rounds of the recurrence protocol (3.8) needed to exceed $F=0.99$ starting from the fidelity of (a), and the number of raw pairs consumed per purified pair. Combine with (c) to say what this implies for a repeater built from such links.

## Problem 5 ★★ Monogamy in W-type states

**Given.** The three-qubit state $\lvert\psi\rangle=a\lvert100\rangle+b\lvert010\rangle+c\lvert001\rangle$ with $\lvert a\rvert^2+\lvert b\rvert^2+\lvert c\rvert^2=1$; qubits are labelled $A,B,C$ from the left.

**Find.**

(a) The reduced state $\rho_{AB}$ and its concurrence $C_{AB}$, and by symmetry $C_{AC}$ and $C_{BC}$. (The formula quoted in Problem 2(c) applies.)

(b) $C^2_{A\vert BC}$, and hence the three-tangle (4.2). Is (4.1) saturated?

(c) The amplitudes that maximise the total pairwise tangle $C_{AB}^2+C_{AC}^2+C_{BC}^2$, and its maximum.

(d) For the $n$-qubit state $\lvert W_n\rangle$ of (5.1): the concurrence of any pair and a check of the $n$-qubit monogamy inequality of Section 4.

(e) The entanglement of formation left between $A$ and $B$ when qubit $C$ of $\lvert W_3\rangle$ is lost, compared with the same loss from $\lvert\mathrm{GHZ}_3\rangle$.

## Problem 6 ★★ Graph states: stabilisers and entanglement from the graph

**Given.** Graph states (5.3) for: the path on three vertices, 1–2–3; the path on four vertices, 1–2–3–4; and the four-cycle 1–2–3–4–1.

**Find.**

(a) The stabiliser generators (5.4) of the four-vertex path, with a check that two of them that share qubits commute.

(b) The entanglement entropy of the four-vertex path state for the bipartitions $\{1\}\vert\{2,3,4\}$, $\{1,2\}\vert\{3,4\}$, $\{1,3\}\vert\{2,4\}$ and $\{1,4\}\vert\{2,3\}$, from (5.5).

(c) The same for the four-cycle and the bipartitions $\{1,2\}\vert\{3,4\}$ and $\{1,3\}\vert\{2,4\}$.

(d) A proof that the three-vertex path state becomes $\lvert\mathrm{GHZ}_3\rangle$ when a Hadamard gate is applied to qubits 1 and 3, both by transforming the state and by transforming the stabilisers.

(e) A reason, based on the remark after (5.5), why $\lvert W_3\rangle$ is not a stabiliser state.

## Problem 7 ★★ Mermin's inequality and noisy GHZ states

**Given.** The Mermin operator $M_3$ of (5.6) and the noisy state $\rho_v=v\,\lvert\mathrm{GHZ}_3\rangle\langle\mathrm{GHZ}_3\rvert+(1-v)\,\mathbb 1/8$ with visibility $0\le v\le1$.

**Find.**

(a) A proof that local hidden variables give $\lvert\langle M_3\rangle\rvert\le2$. (Hint: consider the product of the four terms for fixed values $x_k,y_k=\pm1$.)

(b) $\langle M_3\rangle$ in the state $\rho_v$ and the visibility above which (5.6) is violated.

(c) The visibility above which the witness (5.2) certifies genuine three-party entanglement, and the visibility above which $\rho_v$ is entangled across the cut $A\vert BC$ according to the PPT criterion. Arrange the three thresholds in order and say what each interval means.

(d) For $n$ qubits the quantum-to-local ratio is $2^{(n-1)/2}$. Find the critical visibility for violation as a function of $n$ and the smallest $n$ for which a state that is 99 % white noise still violates the inequality. Why does this not make large GHZ states easy to certify in practice?

## Problem 8 ★★ A 10 dB two-mode squeezed source at 1550 nm

**Given.** Eberle, Händchen and Schnabel (2013) generated two-mode squeezed vacuum at wavelength $\lambda=1550$ nm and reported an "EPR covariance product"

$$
\mathcal E\equiv4\operatorname{Var}(x_A\vert x_B)\operatorname{Var}(p_A\vert p_B)=0.0309\pm0.0002 ,
$$

where $\operatorname{Var}(x_A\vert x_B)=\min_g\operatorname{Var}(x_A-g\,x_B)$ is the variance of Alice's quadrature given the best linear estimate from Bob's, in the convention of Section 8 (vacuum variance $\tfrac12$). $\mathcal E<1$ demonstrates EPR steering (the Reid criterion).

**Find.**

(a) $\operatorname{Var}(x_A\vert x_B)$ and $\mathcal E$ for an ideal two-mode squeezed vacuum with squeeze parameter $r$, using the covariance matrix of Section 8.2. (For jointly distributed variables, $\min_g\operatorname{Var}(u-gv)=\operatorname{Var}u-\operatorname{Cov}(u,v)^2/\operatorname{Var}v$.)

(b) The squeeze parameter $r$, and the squeezing in dB, of the ideal state with the measured $\mathcal E$; its Duan sum (8.3), logarithmic negativity and entropy of entanglement.

(c) The mean photon number of one beam alone and the temperature of the thermal state it is in, in kelvin.

(d) $\mathcal E$ after each beam has passed through a channel of transmittance $\eta$. Show that $\mathcal E<1$ if and only if $\eta>\tfrac12$, whatever the squeezing. Compare with the fate of entanglement under the same loss, and give the length of standard fibre (0.2 dB/km) per arm at which steering is lost.

## Problem 9 ★★ A fibre BB84 link with real detector parameters

**Given.** The detector and fibre parameters of the 122 km experiment of Gobby, Yuan and Shields (2004), as commonly tabulated: fibre attenuation $\alpha=0.21$ dB/km; Bob's overall detection efficiency $\eta_B=4.5\,\%$; dark-count probability per gate $Y_0=1.7\times10^{-6}$; misalignment error $e_d=3.3\,\%$; clock rate 2 MHz. Assume, to keep the analysis simple, an ideal single-photon source and the asymptotic rate (9.3). The probability that Bob registers a click per pulse and the error rate are

$$
G=\eta+Y_0,\qquad Q=\frac{e_d\,\eta+\tfrac12Y_0}{\eta+Y_0},\qquad\eta=\eta_B\,10^{-\alpha L/10},
$$

and the secret key per pulse is $R=\tfrac12G\,[1-2h(Q)]$, the factor $\tfrac12$ being the sifting ratio.

**Symbols.** $L$: fibre length (km). $\eta$: probability that an emitted photon is detected. $G$: gain (clicks per pulse). A dark count gives a random bit, hence the factor $\tfrac12$ in $Q$.

**Find.**

(a) $Q$ and the secret key rate in bit/s at $L=50$, 100 and 150 km.

(b) The maximum distance, analytically and numerically, and what limits it.

(c) The maximum distance if the detectors are replaced by superconducting nanowire detectors with $\eta_B=0.8$ and $Y_0=10^{-8}$, with the same fibre and with ultra-low-loss fibre at 0.16 dB/km.

(d) The ratio of the key rate per pulse in (a) at 100 km to the repeaterless bound (9.5) for the fibre alone. What accounts for the gap?

## Problem 10 ★★ Seven claims to criticise

**Given.** Seven statements, each of which is wrong or seriously incomplete.

**Find.** For each, what is wrong, and the correct statement, in a short paragraph that uses the results of the module.

(a) "Alice can steer Bob's state. So if they share a Bell pair, she can send him a bit instantly by choosing whether to measure $Z$ or $X$."

(b) "We computed the partial transpose of our two-qutrit state and all its eigenvalues are positive. The state is therefore separable."

(c) "Our source makes Werner states with $p=0.60$. They are entangled, so a well-designed CHSH experiment on these pairs will show a violation; and since no Bell inequality is violated by them, they are useless for device-independent protocols whatever we do."

(d) "The error rate on our BB84 link was 3 %, which is what our detector model predicts from dark counts and misalignment. So there was no eavesdropper and privacy amplification can be skipped."

(e) "State A has 1.72 ebits of entanglement and state B has 1.50. Alice and Bob hold one copy of A, so they can turn it into B by LOCC."

(f) "A qubit is specified by two real angles, each of which needs infinitely many bits to write down. So one qubit can carry an unlimited amount of classical information."

(g) "Our processor prepared a 60-qubit GHZ state with fidelity $0.51\pm0.03$, which demonstrates 60-qubit entanglement and a high-quality state."

## Problem 11 ★★★ Free, bound and no entanglement in one family (computational)

**Given.** The two-qutrit states of Horodecki, Horodecki and Horodecki (1999),

$$
\rho_a=\tfrac27\,\lvert\Phi_3\rangle\langle\Phi_3\rvert+\tfrac a7\,\sigma_++\tfrac{5-a}{7}\,\sigma_-,\qquad2\le a\le5 ,
$$

with $\lvert\Phi_3\rangle=(\lvert00\rangle+\lvert11\rangle+\lvert22\rangle)/\sqrt3$, $\sigma_+=\tfrac13(\lvert01\rangle\langle01\rvert+\lvert12\rangle\langle12\rvert+\lvert20\rangle\langle20\rvert)$ and $\sigma_-=\tfrac13(\lvert10\rangle\langle10\rvert+\lvert21\rangle\langle21\rvert+\lvert02\rangle\langle02\rvert)$. The parameter $a$ is dimensionless. The family is known to be separable for $2\le a\le3$.

**Find.** Extending `01_entanglement_measures.py` (its functions `partial_transpose`, `negativity` and `realignment_norm` work for $d_A=d_B=3$):

(a) The smallest eigenvalue of $\rho_a^{T_B}$ as a function of $a$, numerically, and the range of $a$ in which the state is PPT. Confirm the boundary analytically from the block structure of $\rho_a^{T_B}$, and give $\mathcal N(a)$ in closed form.

(b) The realignment norm (3.9) as a function of $a$ and the range in which it detects entanglement.

(c) A classification of the interval $2\le a\le5$ into separable, bound entangled and distillable ("free") entangled states, stating for each boundary which result of Section 3 establishes it. The answer should include a table of the two quantities at $a=2,\,2.5,\,3,\,3.5,\,4,\,4.5,\,5$.

(d) An upper bound on the distillable entanglement at $a=5$.

## Problem 12 ★★★ E91 with finite statistics (computational)

**Given.** A source of Werner pairs with visibility $p$. Alice measures spin along directions at angles $0$ or $\pi/2$ in the $x$–$z$ plane; Bob along $\pi/4$ or $-\pi/4$ for the Bell test, and along $0$ for key generation (he flips his bit). The correlation is $E=-p\cos(\theta_A-\theta_B)$, and each product of outcomes is $+1$ with probability $(1+E)/2$. In each of the four Bell-test setting pairs $N$ pairs are measured; $N$ further pairs are used to estimate the key error rate $Q$.

**Find.** Extending `03_bb84_and_mermin_peres.py` (its functions `h2` and `rate_di` can be reused):

(a) The expected $S$, $Q$ and device-independent rate (9.4) for $p=0.95$, 0.92, 0.88 and 0.86.

(b) By Monte Carlo at $p=0.92$, the mean and standard deviation of the estimated $S$ for $N=200$, $10^3$, $10^4$ and $10^5$, compared with the prediction $\sigma_S^2=\sum_{\rm settings}(1-E^2)/N$.

(c) The fraction of simulated experiments in which $S$ exceeds the device-independent threshold $2.424$ by three standard deviations, for each $N$, and the $N$ at which this becomes likely, compared with an analytic estimate.

(d) The standard deviation of the inferred key rate at each $N$, and which of $S$ or $Q$ dominates it.

The answer should be a table for each part and a short statement of what limits a device-independent experiment at small $N$.

## Problem 13 ★★★ The Page curve, and how a random circuit reaches it (computational)

**Given.** A register of $N$ qubits. In part one it is in a single Haar-random pure state and is divided into a "radiation" subsystem of the first $k$ qubits and a remainder of $N-k$. In part two it starts in $\lvert0\rangle^{\otimes N}$ and evolves under a brickwork circuit: layer $t=1,2,\dots$ applies independent Haar-random two-qubit unitaries to the pairs $(1,2),(3,4),\dots$ for odd $t$ and $(2,3),(4,5),\dots$ for even $t$.

**Find.** Extending `04_page_and_two_mode_squeezing.py` (its functions `page_entropy` and `cut_entropy_bits` can be reused):

(a) For $N=14$ and one random state, the entropy $S_{\rm rad}(k)$ in bits for $k=1,\dots,13$ against (10.4), and the "information" $I(k)=k-S_{\rm rad}(k)$, the amount by which the radiation falls short of being maximally mixed. Compare $I(k)$ with $2^{2k-N}/(2\ln2)$ for $k\le N/2$ and explain its behaviour for $k>N/2$.

(b) For $N=12$, the half-cut entropy averaged over 30 random circuits as a function of depth $t$ up to 40. Estimate the initial growth rate per layer and the depth at which the entropy is within 0.1 bit of the Page value.

(c) The entropy of the first three qubits against depth for the same circuits. Why does it saturate sooner?

(d) A two- or three-sentence statement of what (a)–(c) imply for the classical simulation of such circuits by a matrix-product state of bond dimension $\chi$ ([Module 25](../25-many-body/README.md)).
