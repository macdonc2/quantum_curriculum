# Module 16: Problems

Difficulty marks are defined in [the notation page](../notation.md). Equation numbers refer to the [module notes](README.md). Qubits are ordered with the first qubit leftmost and most significant, $Z\lvert0\rangle=+\lvert0\rangle$, and logarithms are base 2 unless written $\ln$. One year is $3.156\times10^7$ s. Solutions are in [solutions.md](solutions.md).

| # | Topic | Mark | Type |
|---|---|---|---|
| 1 | Gate identities, Pauli propagation and gate-synthesis cost | ★ | analytic |
| 2 | The Bernstein–Vazirani algorithm | ★ | analytic |
| 3 | The phase-estimation kernel | ★★ | analytic |
| 4 | Order finding and factoring for $N=35$ | ★★ | analytic |
| 5 | Grover's algorithm: exact cases, overshoot and an unknown number of solutions | ★★ | analytic |
| 6 | Grover's algorithm against AES and SHA-256 with a depth limit | ★★ | real system |
| 7 | Trotter error for a detuned, driven superconducting qubit | ★★ | real system |
| 8 | Knill–Laflamme conditions: the bit-flip code and the $[[4,2,2]]$ code | ★★ | analytic |
| 9 | The Steane code: syndromes, failure probability and a transversal gate | ★★ | analytic |
| 10 | Two surface-code experiments and the size of a one-hour memory | ★★ | real system |
| 11 | RSA-2048 against a 256-bit elliptic curve, and Mosca's inequality | ★★ | real system |
| 12 | Eight claims to criticise | ★★ | explain |
| 13 | How many counting qubits does order finding need? | ★★★ | computational |
| 14 | The Shor code under depolarising and biased noise | ★★★ | computational |

---

## Problem 1 ★ Gate identities, Pauli propagation and gate-synthesis cost

**Given.** The gates $H$, $S$, $T$ and CNOT of (1.2), with the first qubit of a CNOT as control, and the Pauli matrices $X,Y,Z$.

**Find.**

(a) $HXH$, $HZH$ and $HYH$, by matrix multiplication.

(b) The state produced from $\lvert00\rangle$ by $H$ on the first qubit followed by CNOT, and the state produced from $\lvert000\rangle$ by $H$ on the first qubit followed by CNOTs from qubit 1 to qubit 2 and from qubit 1 to qubit 3.

(c) The operators $\mathrm{CNOT}\,(P\otimes Q)\,\mathrm{CNOT}$ for the four cases $P\otimes Q=X\otimes\mathbb 1,\ \mathbb 1\otimes X,\ Z\otimes\mathbb 1,\ \mathbb 1\otimes Z$. State in one sentence what this means for the spread of bit-flip and phase-flip errors.

(d) An algorithm contains $10^6$ single-qubit $z$-rotations by arbitrary angles and must have total synthesis error below $10^{-2}$ in operator norm. Using (1.4) and the Ross–Selinger count of $3\log_2(1/\epsilon)$ $T$ gates for a rotation synthesised to operator-norm accuracy $\epsilon$ (dimensionless), find the accuracy needed per rotation and the total number of $T$ gates.

**Answer form.** Operators as Pauli products with signs; states as kets; two numbers for (d).

## Problem 2 ★ The Bernstein–Vazirani algorithm

**Given.** A function $f:\{0,1\}^n\to\{0,1\}$ of the form $f(x)=s\cdot x\oplus b$, where $s\in\{0,1\}^n$ is an unknown string, $b\in\{0,1\}$ an unknown bit, $s\cdot x=\sum_ls_lx_l \bmod 2$, and $f$ is available as the oracle (3.1).

**Find.**

(a) The state after the circuit of Section 3 ($H^{\otimes n}$, phase oracle, $H^{\otimes n}$) acting on $\lvert0^n\rangle$, and the measurement outcome.

(b) The outcome explicitly for $n=4$, $s=1011$, by writing the amplitude of a general outcome $z$ as a sum over $x$.

(c) The number of queries a classical algorithm needs to determine $s$, with a reason why it cannot do better.

(d) Whether the algorithm learns $b$.

**Answer form.** A ket for (a), a bit string for (b), a number with a one-line argument for (c), yes or no with a reason for (d).

## Problem 3 ★★ The phase-estimation kernel

**Given.** Phase estimation with $t$ counting qubits on an eigenvector with eigenphase $\varphi$ (in turns), and its outcome distribution (4.4).

**Find.**

(a) A derivation of (4.4) from the state (4.3), showing the geometric series.

(b) For $t=6$ and $\varphi=0.3183$: the most likely outcome $m$, its probability, the probability of the second most likely outcome, and their sum. Compare the sum with $8/\pi^2$.

(c) The value of $\varphi$ (relative to the grid of spacing $2^{-t}$) for which the best outcome is least likely, and that probability in the limit of large $t$.

(d) The number of counting qubits needed to obtain $\varphi$ to 10 bits with failure probability at most 1 %, from (4.5), and the total number of applications of $U$ in that circuit.

(e) If $U=e^{-iH\tau/\hbar}$, the total coherent evolution time needed to resolve energies to $h\times1$ Hz, and the statement of this result in the language of spectral estimation.

**Answer form.** A derivation, then numbers to three significant figures.

## Problem 4 ★★ Order finding and factoring for $N=35$

**Given.** $N=35$ and the base $a=2$. Use $n=6$ work qubits and $t=2n+1=13$ counting qubits, so the counting register has $2^{13}=8192$ values.

**Find.**

(a) The order $r$ of 2 modulo 35.

(b) The peak positions $m_s=\operatorname{round}(8192\,s/r)$ for $s=0,\dots,r-1$, which values of $s$ give $r$ from a single run, and the single-run success probability if every peak were exact.

(c) For the outcome $m=4779$: the continued-fraction expansion of $4779/8192$, its convergents, and the value of $r$ recovered.

(d) For the outcome $m=2731$: the same, and why the run fails. Show that combining it with a second run that returned $m=2048$ recovers $r$.

(e) The factors of 35 obtained from $r$.

(f) The fraction of the 24 bases $a$ coprime to 35 for which the reduction of Section 5.1 succeeds (even $r$ and $a^{r/2}\not\equiv-1$). You may tabulate the orders by hand or by a few lines of code. Compare with the bound of Section 5.1.

**Answer form.** Integers and fractions; a table for (f).

## Problem 5 ★★ Grover's algorithm: exact cases, overshoot and an unknown number of solutions

**Given.** Grover's algorithm on $N$ items of which $M$ are marked, with success probability (6.3).

**Find.**

(a) A proof that when $M=N/4$ a single iteration succeeds with certainty. Check it for $N=4$, $M=1$ by writing out the four amplitudes after the oracle and after the reflection about $\lvert s\rangle$.

(b) For $N=8$, $M=1$: the success probability after 1, 2 and 3 iterations.

(c) For $N=2^{20}$, $M=1$: $k_{\rm opt}$, the success probability there, and the success probability if $2k_{\rm opt}$ iterations are run instead.

(d) The algorithm of (c) is run with $k_{\rm opt}$ iterations chosen for $M=1$, but there are in fact $M=4$ marked items. The success probability, and the correct number of iterations.

(e) A simple strategy that works when $M$ is unknown, with its expected success probability per attempt. (Consider choosing $k$ at random.)

**Answer form.** Probabilities to three significant figures; a short argument for (a) and (e).

## Problem 6 ★★ Grover's algorithm against AES and SHA-256 with a depth limit

**Given.** A key search on AES with a $k$-bit key ($k=128$ or 256) has $N=2^k$, $M=1$. Finding a preimage of a SHA-256 digest has $N=2^{256}$. Assume one Grover iteration takes $t_{\rm iter}=1$ µs of wall-clock time on an error-corrected machine, and that a machine can run at most $D$ iterations coherently (a depth limit in the spirit of NIST's MAXDEPTH).

**Find.**

(a) For AES-128 with no depth limit: the number of iterations and the run time on one machine; the run time with $S=10^6$ machines; and the iteration time that would let one machine finish in 10 years.

(b) An expression for the number of machines $S$ and the total number of iterations (summed over machines) when each machine is limited to $D$ iterations, using (6.6). Evaluate both for AES-128 with $D=2^{40}$ and $D=2^{64}$.

(c) The same for a SHA-256 preimage with $D=2^{64}$ and $D=2^{96}$.

(d) For AES-256 with no depth limit, the run time on one machine as a multiple of the age of the universe ($1.38\times10^{10}$ years).

(e) One paragraph: what these numbers imply for the choice between AES-128 and AES-256, and for SHA-256.

**Answer form.** Numbers as powers of 2 or in years, to two or three significant figures.

## Problem 7 ★★ Trotter error for a detuned, driven superconducting qubit

**Given.** A transmon qubit driven with Rabi frequency $\Omega/2\pi=10$ MHz at detuning $\Delta/2\pi=10$ MHz has, in the rotating frame, the Hamiltonian

$$
H=A+B,\qquad A=\frac{\hbar\Omega}{2}X,\qquad B=\frac{\hbar\Delta}{2}Z .
$$

Here $\Omega$ is the drive strength (rad/s), $\Delta$ the difference between qubit and drive frequencies (rad/s), and $X,Z$ are Pauli matrices. The pulse lasts $t=100$ ns. Suppose the evolution is to be compiled into alternating $x$- and $z$-rotations by a product formula with $r$ steps.

**Find.**

(a) The exact propagator $U(t)$ as a rotation (axis and angle), and the probability of finding the qubit in $\lvert1\rangle$ if it starts in $\lvert0\rangle$.

(b) $\lVert[A,B]\rVert$, and the first-order bound (7.2) as a function of $r$. The number of steps it requires for an error of $10^{-3}$.

(c) $\lVert[B,[B,A]]\rVert$ and $\lVert[A,[A,B]]\rVert$, the second-order bound (7.3), and the number of steps it requires for $10^{-3}$.

(d) Numerically (a few lines of Python), the actual operator-norm errors of both formulas at $r=100$ and the actual minimum $r$ for $10^{-3}$. By what factor is each bound loose?

(e) Why a product formula is pointless for this particular problem, and what feature of an $n$-qubit Hamiltonian makes it worthwhile.

**Answer form.** Closed forms with numerical values; $r$ as integers.

## Problem 8 ★★ Knill–Laflamme conditions: the bit-flip code and the $[[4,2,2]]$ code

**Given.** (i) The three-qubit bit-flip code (10.1) with projector $P=\lvert000\rangle\langle000\rvert+\lvert111\rangle\langle111\rvert$. (ii) The four-qubit code with stabiliser generators $XXXX$ and $ZZZZ$.

**Find.**

(a) The matrix $c_{ab}$ of (10.4) for the bit-flip code and the error set $\{\mathbb 1,X_1,X_2,X_3\}$. Is the code degenerate for this set?

(b) A demonstration that (10.4) fails for the set $\{\mathbb 1,Z_1\}$, by computing $PZ_1P$.

(c) For the four-qubit code: the number of encoded qubits, and a proof using the stabiliser criterion of Section 10.4 that every single-qubit Pauli error is detected. A pair of single-qubit errors that cannot be distinguished, and the reason the code therefore cannot correct an error at an unknown location. The distance.

(d) A proof that the four-qubit code corrects the loss of one qubit at a *known* location, and the recovery procedure.

(e) The quantum Hamming bound: for a non-degenerate code encoding one qubit and correcting any single-qubit error, each of the $1+3n$ errors must map the code space to an orthogonal copy. The smallest $n$ this allows.

**Answer form.** Matrices, short proofs, integers.

## Problem 9 ★★ The Steane code: syndromes, failure probability and a transversal gate

**Given.** The Steane code of Section 10.5 with the parity-check matrix $H_{\rm Ham}$ printed there (column $j$ is the binary expansion of $j$, first row least significant), used for both $X$-type and $Z$-type generators. Depolarising noise applies $X$, $Y$ or $Z$ to each qubit independently with probability $p/3$ each. The decoder corrects $X$ and $Z$ errors separately, flipping the qubit the syndrome points to.

**Find.**

(a) The two syndromes (from the $Z$-type and from the $X$-type checks) produced by the error $Y_5$, and the correction applied.

(b) What the decoder does to the error $X_1X_2$, and the operator that results from error plus correction. Show that it is a logical operator and not a stabiliser.

(c) The number of weight-2 Pauli errors (out of $\binom72\times9=189$) that cause a logical failure, and hence the leading term $P_L\approx c\,p^2$.

(d) The estimate $p^*\approx1/c$ of the pseudo-threshold, compared with the exact value 0.0811 from script 04. Why is the estimate low?

(e) The action of $S^{\otimes7}$ on $\lvert0_L\rangle$ and $\lvert1_L\rangle$, using the facts that $\lvert0_L\rangle$ is the uniform superposition of the 8 Hamming codewords of even weight (weights 0 and 4) and $\lvert1_L\rangle$ of the 8 of odd weight (weights 3 and 7). Which logical gate is it?

**Answer form.** Syndromes as integers 0–7; counts; a $2\times2$ matrix for (e).

## Problem 10 ★★ Two surface-code experiments and the size of a one-hour memory

**Given.** Google's 2023 experiment: logical error per cycle 3.028 % at distance 3 and 2.914 % at distance 5. Google's Willow experiment (2024): $\varepsilon_7=1.43\times10^{-3}$ per cycle at distance 7, $\Lambda=2.14$, cycle time 1.1 µs; in repetition-code runs, correlated error bursts about once per hour. A distance-$d$ surface code uses $2d^2-1$ physical qubits. Use $\varepsilon_{d+2}=\varepsilon_d/\Lambda$, (10.8).

**Find.**

(a) $\Lambda$ for the 2023 device, and the distance and number of physical qubits it would need for $\varepsilon=10^{-6}$ per cycle if that $\Lambda$ persisted.

(b) For the Willow distance-7 memory: the number of cycles, and the time, for which the logical qubit survives with probability 99 %.

(c) The logical error per cycle needed to store a qubit for one hour with failure probability 1 %, and the distance and physical qubit count needed at $\Lambda=2.14$.

(d) The same distance and qubit count if the hardware improved to $\Lambda=4$ and to $\Lambda=10$ (keep $\varepsilon_7$ fixed as the starting point, which is pessimistic).

(e) The error per cycle contributed by one correlated burst per hour, if each burst destroys the logical state. Compare with the requirement in (c) and state the consequence.

**Answer form.** Numbers to two or three significant figures; distances as odd integers.

## Problem 11 ★★ RSA-2048 against a 256-bit elliptic curve, and Mosca's inequality

**Given.** Factoring an $n$-bit RSA modulus by the 2019 construction costs about $0.3n^3$ Toffoli gates and $3n$ logical qubits (5.6). Gidney's 2025 estimate for $n=2048$: $6.5\times10^9$ Toffolis in total over an expected 9.2 runs of 12.07 hours each, on a machine with a 1 µs code cycle. The 2026 Google estimate for the discrete logarithm on a 256-bit curve: $9\times10^7$ Toffolis on fewer than 1200 logical qubits.

**Find.**

(a) The Toffoli and logical-qubit counts from (5.6) for $n=1024$, 2048, 3072 and 4096. By what factors does doubling the key from 2048 to 4096 bits raise the attacker's cost? The cost of the legitimate private-key operation also scales as about $n^3$. What follows?

(b) The average Toffoli rate of the 2025 factoring estimate, and the time the elliptic-curve computation would take at the same rate.

(c) The ratio of Toffoli counts, RSA-2048 to the 256-bit curve. Compare with the naive ratio $(2048/256)^3$ and explain the difference qualitatively. Classically the curve is the *stronger* of the two (about $2^{128}$ against about $2^{112}$ operations). What has changed?

(d) On a neutral-atom machine with a 1 ms cycle and no additional parallelism, the factoring run time implied by scaling the 2025 estimate. The preprint of Cain et al. quotes 97 days with about $10^5$ atoms. What factor of parallelism does that imply?

(e) An exploration company holds seismic survey data that must stay confidential for $x=15$ years and expects to need $y=5$ years to migrate its file-transfer systems to post-quantum key agreement. For which values of $z$ in (13.1) are data sent during the migration period exposed? For data already transmitted last year, which of $x,y,z$ matter? Does the same reasoning apply to the digital signatures on its software updates?

**Answer form.** A table for (a); numbers and short arguments for the rest.

## Problem 12 ★★ Eight claims to criticise

**Given.** Eight statements of the kind found in press releases, pitch decks and seminar questions.

**Find.** For each, what is wrong or missing, in three to six sentences, citing the relevant section or equation.

(a) "A quantum computer evaluates a function on all $2^n$ inputs at once, so it solves NP-complete problems in polynomial time."

(b) "Processors with over 1000 physical qubits already exist and RSA-2048 needs about 1400 qubits, so RSA will fall within a year or two."

(c) "Grover's algorithm halves the key length, so AES-128 offers 64-bit security against a quantum attacker and is as breakable as DES was."

(d) "HHL solves an $N\times N$ linear system in time $O(\log N)$. Full-waveform inversion on $10^9$ unknowns will therefore run in seconds on a quantum computer."

(e) "Quantum error correction cannot work: errors are continuous, so there are infinitely many to correct, and measuring the qubits to find them destroys the superposition."

(f) "Our variational eigensolver reached chemical accuracy for H$_2$ on real hardware, so scaling to FeMoco is an engineering matter of adding qubits."

(g) "Google's 2019 supremacy experiment was later simulated classically, which shows that quantum computers offer no real advantage."

(h) "QKD is secured by the laws of physics, so an organisation that deploys it does not need post-quantum cryptography."

**Answer form.** Short prose.

## Problem 13 ★★★ How many counting qubits does order finding need?

**Given.** Script `01_statevector_simulator.py`, which provides `order(a, N)`, `shor_exact(r, t)` (the exact outcome distribution of order finding with $t$ counting qubits, equal to the average of the kernel (4.4) over $s=0,\dots,r-1$), `shor_distribution(a, N, t)` (the same from the gate-level simulation) and `postprocess(m, t, a, N)`. The text takes $t=2n+1$.

**Find.** Extend the script to compute, for $(N,a)=(21,2)$ and $(35,2)$ and for $t$ from $n-2$ to $2n+3$:

(a) the probability that a single run returns $r$ (the candidate is the denominator of the best rational approximation to $m/2^t$ with denominator below $N$);

(b) the probability that the least common multiple of the candidates from two runs, and from three runs, equals $r$;

(c) the ideal values of (a) and (b) when every peak is exact, by enumerating $s$;

(d) a check of `shor_exact` against the 19-qubit gate-level simulation for $N=35$, $t=13$.

Then answer: at what $t$ does the algorithm start to work at all, and why there? How much is gained beyond $t=2n+1$? Is $t=2n+1$ necessary or merely sufficient?

**Answer form.** A table of probabilities against $t$, and a paragraph.

## Problem 14 ★★★ The Shor code under depolarising and biased noise

**Given.** The nine-qubit code (10.3) with the eight checks of Section 10.2. Decoder: in each block of three, a bit flip is corrected by majority vote; the two $X$-type checks identify at most one block as having a phase flip, and $Z$ is applied to the first qubit of that block. Script `04_error_correction_thresholds.py` does the corresponding calculation for the Steane code by enumerating all $4^7$ Pauli errors.

**Find.**

(a) By hand: which weight-2 Pauli errors defeat the decoder, their number out of $\binom92\times9=324$, and the leading term of $P_L$ under depolarising noise of strength $p$. Compare with the Steane code's $16.3\,p^2$.

(b) By enumerating all $4^9=262\,144$ Pauli errors: the number of failing errors at each weight, the exact $P_L(p)$, its value at $p=10^{-3},10^{-2},0.05$ against the Steane code's, and the pseudo-threshold.

(c) Closed forms for $P_L$ under pure bit-flip noise ($X$ with probability $p$) and under pure dephasing ($Z$ with probability $p$), checked against the enumeration, with their leading terms and pseudo-thresholds. Which kind of noise does the Shor code handle better, and why?

(d) Four levels of concatenation starting from $p=0.01$ for both codes, with the number of physical qubits per logical qubit at each level. Which code gives the lower error per physical qubit used?

**Answer form.** Counts, polynomials evaluated at the stated points, thresholds to three significant figures, a short discussion.
