# Module 16: Quantum computation and error correction

## Overview

A quantum computer is a device that prepares $n$ two-level systems in a product state, applies a chosen sequence of unitary operations to them, and measures. Modules 13 to 15 supplied every physical ingredient: tensor-product state spaces and entanglement ([Module 13](../13-density-matrices-entanglement/README.md)), noise as quantum channels ([Module 14](../14-open-systems-decoherence/README.md)), and stabiliser states and the entropic limits on what a measurement can extract ([Module 15](../15-entanglement-theory/README.md)). This module asks what such a device can compute, what it cannot, and what it takes to build one that works when every component is faulty.

The first half is algorithms. Three ideas carry almost all of it: the quantum Fourier transform and phase estimation (which give Shor's factoring algorithm and energy estimation in chemistry), amplitude amplification (Grover's search and its proof of optimality), and Hamiltonian simulation (the original motivation, and still the most credible application). Quantum linear algebra and variational algorithms are treated with their caveats stated as plainly as their claims, including for the wave-equation and inverse problems a geophysicist would hope to accelerate. The second half is fault tolerance: how a continuum of possible errors is reduced to a discrete set, the Knill–Laflamme conditions, stabiliser and CSS codes, the surface code, the threshold theorem, magic states and low-density parity-check codes. It ends with the hardware platforms compared by their measured numbers and a dated account of the state of the art.

Because public-key cryptography is the one place where a quantum computer would change something outside physics, Section 13 treats the cryptographic consequences in full: which primitives Shor's algorithm breaks and at what estimated cost, what Grover's algorithm does and does not do to symmetric ciphers, the harvest-now-decrypt-later problem, the post-quantum standards and their status, the migration deadlines agencies have set, and the argument between quantum key distribution and post-quantum cryptography. Experimental and policy statements in Sections 11 to 13 were checked against primary sources in December 2026 and carry their dates; this part of the module will age fastest.

**Prerequisites.** [Module 13](../13-density-matrices-entanglement/README.md) (qubits, tensor products, entanglement, teleportation), [Module 14](../14-open-systems-decoherence/README.md) (channels, Kraus operators, the depolarising, dephasing and amplitude-damping channels, $T_1$ and $T_2$) and [Module 15](../15-entanglement-theory/README.md) (stabiliser states, Holevo bound, quantum key distribution). Section 7 uses second quantisation from [Module 11](../11-identical-particles/README.md) and the two-level dynamics of [Module 08](../08-time-dependent-dynamics/README.md).

**Learning objectives.** After this module you will be able to

- write a small quantum circuit, compute its action by hand or with a statevector simulator you have written yourself, and say what a universal gate set is and what the Solovay–Kitaev theorem guarantees;
- derive the quantum Fourier transform circuit and the outcome distribution of phase estimation, and use them to find the order of an integer and factor a small number, including the continued-fraction step;
- derive Grover's algorithm geometrically, prove that no quantum algorithm searches faster than $\sqrt N$, and explain why the speed-up parallelises badly;
- bound the error of a Trotter product formula by commutators, estimate gate counts, and describe in outline how modern simulation methods improve on it;
- state what the HHL algorithm delivers and list the conditions under which its exponential advantage survives, for a linear system that comes from a discretised wave equation;
- state the limits of variational algorithms;
- construct the bit-flip, phase-flip, Shor, Steane and surface codes from their stabilisers, check the Knill–Laflamme conditions, and decode a syndrome;
- derive the double-exponential error suppression of concatenated codes and the $(p/p_{\rm th})^{(d+1)/2}$ scaling of the surface code, and turn a measured error-suppression factor into a qubit overhead;
- read a hardware specification or a "quantum advantage" claim critically;
- say exactly which cryptographic primitives are broken by which algorithm at what estimated cost, apply Mosca's inequality, and explain the post-quantum standards, their assumptions and their migration deadlines.

**Units and conventions.** Qubit states, gates and probabilities are dimensionless. Kets are written with the first qubit leftmost and most significant: $\lvert x\rangle$ for an integer $x=\sum_{l=1}^n x_l 2^{n-l}$ means $\lvert x_1x_2\dots x_n\rangle$. Hats on operators are dropped. Hamiltonians carry energy units and $\hbar$ is explicit (Section 7). Logarithms are base 2 unless written $\ln$. "Error rate" always means a probability per operation.

## Bridge from wave physics

Interference is not what makes a quantum computer powerful. Every algorithm in this module is a linear wave computation, and each could be run on classical waves if one mode were supplied per basis state: $2^n$ modes for $n$ qubits. What quantum mechanics adds is that $n$ two-level systems *have* a $2^n$-dimensional state space without anyone building $2^n$ modes ([Module 13](../13-density-matrices-entanglement/README.md)). What it takes away is access: the amplitudes are not recorded anywhere, and a measurement returns $n$ bits. Every algorithm is an arrangement in which the few bits that can be read carry the answer.

| Quantum computing | What you already know | Where the map fails |
|---|---|---|
| Quantum Fourier transform (Section 4) | The discrete Fourier transform of a length-$N$ vector. The FFT costs $N\log N$ operations; the QFT costs $O(\log^2N)$ gates | You never see the spectrum. A measurement draws one frequency index with probability equal to the normalised power. Useful only when the power is concentrated in a few lines |
| Phase estimation (Section 4.2) | Estimating the frequency of a sinusoid from a record of length $T$: resolution $1/T$, Dirichlet-kernel leakage when the frequency falls between bins | The mathematics is identical, eq. (4.4). The "record" is made by applying a unitary $2^t$ times coherently, so resolution is paid for in circuit depth |
| Period finding in Shor's algorithm (Section 5) | Reading a period off a line spectrum; rational approximation of a measured frequency | The sequence has $2^{2n}$ terms and is never written down |
| Grover iteration (Section 6) | Two reflections compose to a rotation; a resonant drive rotating a two-level system ([Module 08](../08-time-dependent-dynamics/README.md)) | With classical waves the search needs $N$ modes and saves nothing |
| Trotter product formulas (Section 7) | Operator splitting: the split-step Fourier (phase-screen) method and Strang splitting, with the same commutator error analysis | None as numerical analysis. The cost is counted in gates, and the state vector is never stored |
| Linear-system algorithms (Section 8) | Solving $A\mathbf x=\mathbf b$; the condition number controlling iterative solvers | The output is a quantum state proportional to $\mathbf x$, from which only a few global functionals can be estimated |
| Variational algorithms (Section 9) | A nonlinear inverse problem with a noisy misfit function, local minima and vanishing gradients | The misfit is estimated by sampling, with error $\propto 1/\sqrt{\text{shots}}$ |
| Parity checks and syndromes (Section 10) | Linear error-correcting codes; a residual that depends on the error and not on the signal | The checks must reveal nothing about the encoded state, and there are two non-commuting kinds of error to catch |
| Threshold (Sections 10.6, 10.7) | A percolation threshold: below it error clusters stay finite, above it they span the system | The picture is qualitative. Decoding fails well before the error clusters themselves percolate (10.9 % against 50 % for bonds on a square lattice), because a cluster only has to be long enough to make the decoder's guess ambiguous. The exact statistical-mechanics counterpart is the order–disorder transition of a random-bond Ising model, not percolation |

The analogy to hold on to is spectral estimation. Phase estimation is a periodogram, Shor's algorithm is a periodogram of a sequence too long to write down, and the Heisenberg-limited scaling of [Module 17](../17-quantum-metrology-sensing/README.md) is the statement that frequency resolution is the reciprocal of the coherent record length. The analogy to drop is "quantum parallelism" as a picture of trying every answer at once. A uniform superposition over all inputs is easy to make and by itself useless, because measuring it returns one random input.

## 1. The circuit model

### 1.1 Qubits, gates and measurement

The state of $n$ qubits is a unit vector in $(\mathbb C^2)^{\otimes n}$, with $N=2^n$ complex amplitudes in the computational basis. A computation starts in $\lvert0\rangle^{\otimes n}$, applies a sequence of **gates** (unitaries acting on one or two qubits at a time), and ends with a measurement of some qubits in the computational basis, with outcome probabilities given by the Born rule. The sequence is a **circuit**; its **width** is the number of qubits, its **size** the number of gates, and its **depth** the number of time steps when gates on disjoint qubits run in parallel.

Any single-qubit unitary is, up to a global phase, a rotation of the Bloch sphere ([Module 13](../13-density-matrices-entanglement/README.md)):

$$
R_{\hat{\mathbf n}}(\theta)=\exp\!\Big(-\frac{i\theta}{2}\,\hat{\mathbf n}\cdot\boldsymbol\sigma\Big)=\cos\frac\theta2\,\mathbb 1-i\sin\frac\theta2\,(n_xX+n_yY+n_zZ).
\tag{1.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\hat{\mathbf n}=(n_x,n_y,n_z)$ | unit vector, the rotation axis on the Bloch sphere (the hat marks a unit vector here, not an operator) | dimensionless |
| $\theta$ | rotation angle | rad |
| $X,Y,Z$ | Pauli matrices $\sigma_x,\sigma_y,\sigma_z$ | dimensionless |

Physically this is a resonant pulse of area $\theta$ ([Module 08](../08-time-dependent-dynamics/README.md)). The named gates used throughout are

$$
H=\frac{1}{\sqrt2}\begin{pmatrix}1&1\\1&-1\end{pmatrix},\quad
S=\begin{pmatrix}1&0\\0&i\end{pmatrix},\quad
T=\begin{pmatrix}1&0\\0&e^{i\pi/4}\end{pmatrix},\quad
\mathrm{CNOT}=\lvert0\rangle\langle0\rvert\otimes\mathbb 1+\lvert1\rangle\langle1\rvert\otimes X .
\tag{1.2}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $H$ | Hadamard gate; exchanges the $Z$ and $X$ bases, $HZH=X$ | dimensionless |
| $S$, $T$ | phase gates, $S=T^2$, $Z=S^2$; $T$ is a rotation by $\pi/4$ about $z$ up to a phase | dimensionless |
| CNOT | controlled-NOT: flips the second (target) qubit when the first (control) is $\lvert1\rangle$ | dimensionless |

Other two-qubit gates are equivalent to CNOT up to single-qubit gates: controlled-$Z$ is $(\mathbb 1\otimes H)\,\mathrm{CNOT}\,(\mathbb 1\otimes H)$. The three-qubit **Toffoli** gate flips its target when both controls are 1; it is universal for reversible classical logic, so any classical circuit can be run on a quantum computer with at most a constant-factor overhead in gates and some extra work qubits.

Two rules describe how Pauli operators pass through a CNOT, and they are used constantly in error correction: an $X$ on the control before the gate equals $X$ on both qubits after it, and a $Z$ on the target before equals $Z$ on both after. Bit flips propagate from control to target, phase flips from target to control.

### 1.2 Universal gate sets and the Solovay–Kitaev theorem

A gate set is **universal** if circuits over it can approximate any unitary on any number of qubits to any accuracy. Three facts organise the subject (Nielsen and Chuang, Section 4.5, gives the constructions).

1. *CNOT plus all single-qubit gates is exactly universal.* Any $2^n\times2^n$ unitary is a product of at most $2^{n-1}(2^n-1)$ unitaries each acting on two basis states, and each of those is built from CNOTs and single-qubit gates. The count is exponential in $n$: almost all unitaries are useless as algorithms because they cannot be reached with polynomially many gates.
2. *A finite set suffices for approximation.* $\{H,T,\mathrm{CNOT}\}$ is universal. $H$ and $T$ generate rotations about two axes by angles that are irrational multiples of $\pi$, so their products are dense in the single-qubit unitaries.
3. *The approximation is efficient.* The **Solovay–Kitaev theorem**: if a finite gate set closed under inverses generates a dense subgroup of $SU(2)$, then any single-qubit unitary can be approximated to accuracy $\epsilon$ in operator norm by a product of

$$
O\big(\log^{c}(1/\epsilon)\big)\ \text{gates},\qquad c\approx3.97\ \text{(Dawson and Nielsen 2006)},
\tag{1.3}
$$

found by a classical algorithm that runs in time polynomial in $\log(1/\epsilon)$.

**Symbols**

- $\epsilon$: operator-norm distance between the target unitary and the circuit (dimensionless).
- $c$: a constant depending on the construction. Kuperberg (2023) lowered it to about 1.44 for general gate sets; for the specific set Clifford + $T$, number-theoretic synthesis reaches $c=1$, with about $3\log_2(1/\epsilon)$ $T$ gates for a $z$-rotation (Ross and Selinger 2016), so 100 $T$ gates for $\epsilon=10^{-10}$.

So the choice of gate set changes costs only by a polylogarithmic factor. Errors accumulate at worst linearly: for unitaries $U_i$ and approximations $V_i$,

$$
\big\lVert U_G\cdots U_1-V_G\cdots V_1\big\rVert\ \le\ \sum_{i=1}^{G}\lVert U_i-V_i\rVert ,
\tag{1.4}
$$

which follows by replacing one gate at a time and using the unitary invariance of the norm.

**Symbols**

- $G$: number of gates in the circuit (dimensionless).
- $\lVert\cdot\rVert$: operator (spectral) norm.

A circuit of $G$ gates therefore needs each gate accurate to $\epsilon/G$. This is the requirement that error correction (Section 10) exists to meet: a factoring circuit has $G\sim10^{10}$.

The role of $T$ is specific. $H$, $S$ and CNOT generate the **Clifford group**, the unitaries that map Pauli operators to Pauli operators under conjugation. Circuits of Clifford gates acting on $\lvert0\rangle^{\otimes n}$ produce stabiliser states ([Module 15](../15-entanglement-theory/README.md), Section 5.2), described by $n$ generators rather than $2^n$ amplitudes, and can be simulated classically in time $O(n)$ per gate and $O(n^2)$ per measurement (the **Gottesman–Knill theorem**; the costs are those of the tableau algorithm of Aaronson and Gottesman 2004). They can be highly entangled and still classically easy. All of the quantum advantage sits in the non-Clifford gates, and the usual measure of a fault-tolerant algorithm's cost is its **$T$ count** or Toffoli count (a Toffoli costs 7 $T$ gates in the textbook decomposition, which script 01 verifies, or 4 with measurement-assisted constructions).

### 1.3 What a circuit cannot do

- *Read its own state.* By the Holevo bound ([Module 15](../15-entanglement-theory/README.md), eq. 2.5), $n$ qubits yield at most $n$ bits. Estimating an amplitude or expectation value to additive error $\epsilon$ takes $O(1/\epsilon^2)$ repetitions by sampling, or $O(1/\epsilon)$ coherent repetitions by amplitude estimation (Section 6.2).
- *Copy an unknown state* (no-cloning, [Module 13](../13-density-matrices-entanglement/README.md)), so there is no fan-out of quantum data and no checkpointing.
- *Load classical data for free.* Preparing a general $n$-qubit state costs of order $2^n$ gates. A "quantum random-access memory" that would load $N$ numbers in superposition in $O(\log N)$ time requires $O(N)$ physical components kept coherent, and no such device has been built at scale.

## 2. Complexity classes in brief

Complexity theory classifies decision problems by how the resources needed grow with the input length $n$.

| Class | Definition | Examples |
|---|---|---|
| P | solvable by a deterministic classical algorithm in time polynomial in $n$ | linear programming, primality testing |
| BPP | as P, with random bits and error probability $\le\tfrac13$ | believed equal to P |
| NP | a proposed solution can be *checked* in polynomial time | satisfiability, travelling salesman (decision version), factoring |
| BQP | solvable by a polynomial-size quantum circuit with error $\le\tfrac13$ | factoring, discrete logarithm, simulating local Hamiltonian dynamics |
| QMA | a quantum proof state can be checked by a BQP verifier | ground-state energy of a local Hamiltonian to inverse-polynomial precision |
| PSPACE | solvable with polynomial memory | contains all of the above |

What is proved: $\mathrm P\subseteq\mathrm{BPP}\subseteq\mathrm{BQP}\subseteq\mathrm{PSPACE}$, the last because a Feynman sum over computational paths ([Module 12](../12-path-integrals/README.md)) can be evaluated one path at a time in polynomial memory. What is not proved: that any of these inclusions is strict. A proof that $\mathrm{BQP}\ne\mathrm{BPP}$ would separate P from PSPACE, which is far beyond current techniques. The evidence for quantum advantage is therefore of three kinds: problems such as factoring where the best known classical algorithm is super-polynomial and the quantum one is polynomial; proven separations in the number of oracle queries (Sections 3 and 6); and arguments that classical simulation of certain sampling experiments would collapse the polynomial hierarchy (Section 12).

Three points correct common overstatements. Factoring is in NP and co-NP and is not believed to be NP-complete, so Shor's algorithm says nothing about NP-complete problems. For unstructured search the quantum speed-up is exactly quadratic and no more (Section 6.2), so quantum computers are not expected to solve NP-complete problems in polynomial time. And finding ground states is QMA-hard in general: a quantum computer does not make all of quantum chemistry easy (Section 7.3).

## 3. Deutsch–Jozsa and phase kickback

The first algorithm with a provable separation is artificial, but it contains the two mechanisms every later algorithm uses. A function $f:\{0,1\}^n\to\{0,1\}$ is promised to be either constant or balanced (0 on exactly half its inputs). A classical deterministic algorithm needs $2^{n-1}+1$ evaluations in the worst case. A function is supplied to a quantum computer as a unitary **oracle**,

$$
U_f\,\lvert x\rangle\lvert y\rangle=\lvert x\rangle\lvert y\oplus f(x)\rangle .
\tag{3.1}
$$

**Symbols**

- $x\in\{0,1\}^n$: input register; $y\in\{0,1\}$: output qubit; $\oplus$: addition modulo 2.
- $U_f$: a reversible circuit computing $f$; it is unitary because it permutes basis states.

*Phase kickback.* Put the output qubit in $\lvert-\rangle=(\lvert0\rangle-\lvert1\rangle)/\sqrt2$. Then

$$
U_f\,\lvert x\rangle\lvert-\rangle=(-1)^{f(x)}\,\lvert x\rangle\lvert-\rangle ,
\tag{3.2}
$$

because flipping $y$ exchanges the two terms of $\lvert-\rangle$ and so multiplies it by $-1$. The value of the function has become a phase on the *input* register, and the output qubit is unchanged and can be ignored.

*Interference.* Since $H\lvert x_l\rangle=\big(\lvert0\rangle+(-1)^{x_l}\lvert1\rangle\big)/\sqrt2$, Hadamards on all $n$ qubits act as $H^{\otimes n}\lvert x\rangle=2^{-n/2}\sum_z(-1)^{x\cdot z}\lvert z\rangle$ with $x\cdot z=\sum_lx_lz_l$. Apply $H^{\otimes n}$ to $\lvert0\rangle^{\otimes n}$, then the phase oracle (3.2), then $H^{\otimes n}$ again. The amplitude of the all-zeros outcome is

$$
\langle 0^n\vert\,H^{\otimes n}\,U_f\,H^{\otimes n}\,\lvert0^n\rangle=\frac{1}{2^n}\sum_{x}(-1)^{f(x)} ,
\tag{3.3}
$$

which is $\pm1$ if $f$ is constant and $0$ if $f$ is balanced. One query decides with certainty.

The separation is weaker than it looks: a classical *randomised* algorithm that evaluates $f$ at $k$ random points and answers "constant" when all $k$ values agree errs only when $f$ is balanced and the samples happen to agree, with probability at most $2\times2^{-k}=2^{1-k}$, so the exponential gap is only against deterministic algorithms. The same circuit applied to $f(x)=s\cdot x$ returns the hidden string $s$ in one query (Bernstein–Vazirani; Problem 2), and Simon's 1994 variant gave the first exponential separation from randomised algorithms and the template for Shor's.

## 4. The quantum Fourier transform and phase estimation

### 4.1 The transform and its circuit

The **quantum Fourier transform** on $n$ qubits is the unitary

$$
F\,\lvert j\rangle=\frac{1}{\sqrt N}\sum_{k=0}^{N-1}e^{2\pi i\,jk/N}\,\lvert k\rangle,\qquad N=2^n .
\tag{4.1}
$$

**Symbols**

- $j,k\in\{0,\dots,N-1\}$: basis-state labels read as integers (dimensionless).
- $F$: the $N\times N$ matrix with entries $e^{2\pi ijk/N}/\sqrt N$. With this sign it is $\sqrt N$ times the *inverse* discrete Fourier transform in the convention of most numerical libraries.

It is the discrete Fourier transform applied to the amplitudes. Its efficiency comes from a factorisation. Write $k=\sum_{l=1}^nk_l2^{n-l}$, so that $jk/N=\sum_lk_l\,j/2^{l}$, and the sum over $k$ factorises into a product over the bits $k_l$:

$$
F\,\lvert j\rangle=\bigotimes_{l=1}^{n}\frac{\lvert0\rangle+e^{2\pi i\,j/2^{l}}\lvert1\rangle}{\sqrt2} .
\tag{4.2}
$$

**Symbols**

- $l$: labels the output qubits, $l=1$ the most significant.
- $e^{2\pi ij/2^l}$: depends only on the $l$ least significant bits of $j$, because integer multiples of $2\pi$ drop out. In binary-fraction notation $j/2^l \bmod 1=0.j_{n-l+1}\dots j_n$.

The output is a product state: the QFT of a basis state has no entanglement. The $l$-th factor is produced from the input qubit holding $j_{n-l+1}$ by a Hadamard, which gives the phase $e^{2\pi i\,0.j_{n-l+1}}=(-1)^{j_{n-l+1}}$, followed by controlled phase gates $\operatorname{diag}(1,e^{2\pi i/2^m})$ from each less significant input qubit, which append the remaining binary digits. Doing this for every qubit and reversing their order with swaps gives the circuit: $n$ Hadamards, $n(n-1)/2$ controlled phases and $\lfloor n/2\rfloor$ swaps, $O(n^2)$ gates against the $O(n2^n)$ operations of an FFT on the same vector. Controlled rotations by angles below the gate error can be dropped, leaving $O(n\log n)$ gates (Coppersmith 1994). Script 01 builds the circuit and checks it against (4.1).

The comparison with the FFT is unfair in the direction that matters. The FFT returns all $N$ Fourier coefficients. The QFT returns a state whose measurement yields one index $k$ with probability $\lvert\tilde\psi_k\rvert^2$. That is useful when the spectrum consists of a few sharp lines, as it does for a periodic sequence.

### 4.2 Phase estimation

Let $U$ be a unitary with an eigenvector $\lvert u\rangle$, $U\lvert u\rangle=e^{2\pi i\varphi}\lvert u\rangle$. **Phase estimation** (Kitaev 1995) measures $\varphi$ given the ability to apply controlled-$U^{2^m}$. Take $t$ counting qubits in $\lvert0\rangle$, apply $H$ to each, and let the counting qubit of binary weight $2^m$ control $U^{2^m}$ acting on $\lvert u\rangle$. By phase kickback, exactly as in (3.2), the eigenvalue is written onto the counting register:

$$
\frac{1}{\sqrt{2^t}}\sum_{k=0}^{2^t-1}\lvert k\rangle\,U^k\lvert u\rangle=\Big(\frac{1}{\sqrt{2^t}}\sum_{k=0}^{2^t-1}e^{2\pi i\varphi k}\,\lvert k\rangle\Big)\otimes\lvert u\rangle .
\tag{4.3}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\varphi\in[0,1)$ | eigenphase in turns | dimensionless |
| $t$ | number of counting qubits | dimensionless |
| $k$ | value of the counting register; the number of times $U$ has been applied in that branch | dimensionless |

The counting register holds a sampled complex sinusoid of frequency $\varphi$, $2^t$ samples long. If $\varphi=b/2^t$ exactly, comparison with (4.1) shows the state is $F\lvert b\rangle$, and the inverse QFT returns $b$ with certainty. In general, applying $F^\dagger$ and measuring gives the integer $m$ with probability

$$
P(m)=\Big\lvert\frac{1}{2^t}\sum_{k=0}^{2^t-1}e^{2\pi ik(\varphi-m/2^t)}\Big\rvert^2=\frac{\sin^2(\pi2^t\delta)}{2^{2t}\sin^2(\pi\delta)},\qquad\delta=\varphi-\frac{m}{2^t},
\tag{4.4}
$$

by summing the geometric series.

**Symbols**

- $m\in\{0,\dots,2^t-1\}$: measured integer; $m/2^t$ is the estimate of $\varphi$.
- $\delta$: offset between the true phase and the estimate (turns).

This is the squared Dirichlet kernel, the spectral leakage of a rectangular window of length $2^t$. For the nearest grid point $\lvert\delta\rvert\le2^{-(t+1)}$, and using $\sin x\ge2x/\pi$ on the numerator and $\sin x\le x$ on the denominator gives $P\ge4/\pi^2\approx0.405$. The two nearest grid points together have probability at least $8/\pi^2\approx0.81$. To obtain $\varphi$ to $n$ bits with failure probability at most $\epsilon$ it suffices to take (Nielsen and Chuang, Section 5.2.1)

$$
t=n+\Big\lceil\log_2\Big(2+\frac{1}{2\epsilon}\Big)\Big\rceil .
\tag{4.5}
$$

**Symbols**

- $n$: number of bits of $\varphi$ required (in this equation only; elsewhere $n$ is a qubit count).
- $\epsilon$: allowed probability that the estimate is off by more than $2^{-n}$.

Three properties matter later.

*Cost.* The circuit applies $U$ a total of $2^t-1$ times. Precision $2^{-t}$ costs $2^t$ coherent applications: error inversely proportional to total evolution time, the Heisenberg scaling of [Module 17](../17-quantum-metrology-sensing/README.md), against the $1/\sqrt{\text{repetitions}}$ of independent sampling.

*Superpositions of eigenvectors.* If the target register starts in $\sum_jc_j\lvert u_j\rangle$, linearity gives outcome $\varphi_j$ with probability $\lvert c_j\rvert^2$ (each smeared by (4.4)), and leaves the register in the corresponding $\lvert u_j\rangle$. Phase estimation is a projective measurement of $U$ in its eigenbasis. Shor's algorithm uses this to avoid preparing an eigenvector; quantum chemistry is limited by it (Section 7.3).

*Classical feedback.* The inverse QFT followed by measurement can be done one counting qubit at a time, measuring the least significant bit first and feeding the result forward as a phase correction. A single counting qubit, reset and reused, then suffices. Resource estimates for factoring assume this.

## 5. Shor's algorithm

### 5.1 From factoring to order finding

Let $N$ be an odd composite integer that is not a prime power, and $a$ an integer coprime to $N$. The **order** of $a$ modulo $N$ is the least positive $r$ with $a^r\equiv1\pmod N$. If $r$ is even,

$$
a^r-1=(a^{r/2}-1)(a^{r/2}+1)\equiv0\pmod N .
\tag{5.1}
$$

**Symbols**

- $N$: the integer to be factored, $n=\lceil\log_2N\rceil$ bits long.
- $a$: a randomly chosen base, $1<a<N$, $\gcd(a,N)=1$.
- $r$: multiplicative order of $a$ modulo $N$.

$N$ cannot divide the first factor, since $r$ is the least exponent giving 1. If it does not divide the second either, then $N$ shares a nontrivial factor with each, and $\gcd(a^{r/2}\pm1,N)$, computed by Euclid's algorithm, are nontrivial factors. For $N$ with $m\ge2$ distinct odd prime factors, a random $a$ gives an even $r$ with $a^{r/2}\not\equiv-1$ with probability at least $1-2^{-(m-1)}\ge\tfrac12$ (Shor 1997; the proof uses the Chinese remainder theorem and the cyclic structure of the multiplicative group modulo a prime power). The bound is attained at $N=21$, where 6 of the 12 invertible residues work. Everything in this reduction is classical and fast. The hard part is finding $r$, which is the period of the sequence $a^x\bmod N$.

### 5.2 Order finding by phase estimation

Define a unitary on $n$ qubits by modular multiplication,

$$
U_a\,\lvert y\rangle=\lvert ay\bmod N\rangle\quad(0\le y<N),
\tag{5.2}
$$

and the identity on $y\ge N$.

**Symbols**

- $U_a$: modular-multiplication unitary on the $n$-qubit work register (dimensionless).
- $y$: integer labelling a basis state of the work register, $0\le y<2^n$.

It permutes basis states because $a$ is invertible modulo $N$, and $U_a^r=\mathbb 1$ on the relevant subspace, so its eigenvalues are $r$-th roots of unity. The eigenvectors built on the orbit of 1 are

$$
\lvert u_s\rangle=\frac{1}{\sqrt r}\sum_{k=0}^{r-1}e^{-2\pi i\,sk/r}\,\lvert a^k\bmod N\rangle,\qquad U_a\lvert u_s\rangle=e^{2\pi i\,s/r}\lvert u_s\rangle,\qquad s=0,\dots,r-1 .
\tag{5.3}
$$

**Symbols**

- $s$: integer labelling the eigenvector; the eigenphase is $\varphi_s=s/r$.

Preparing a $\lvert u_s\rangle$ would require knowing $r$. But the uniform superposition of them is trivial,

$$
\frac{1}{\sqrt r}\sum_{s=0}^{r-1}\lvert u_s\rangle=\lvert1\rangle ,
\tag{5.4}
$$

since $\sum_se^{-2\pi isk/r}=r\,\delta_{k0}$. So phase estimation of $U_a$ on the state $\lvert1\rangle$ returns an estimate of $s/r$ for a uniformly random $s$. The controlled powers $U_a^{2^m}=U_{a^{2^m}\bmod N}$ are modular multiplications by constants that are computed classically by repeated squaring. The whole quantum circuit is modular exponentiation, $\lvert x\rangle\lvert1\rangle\to\lvert x\rangle\lvert a^x\bmod N\rangle$, followed by an inverse QFT on $x$.

*Extracting $r$.* Take $t=2n+1$ counting qubits. With probability at least $4/\pi^2$ the measured $m$ satisfies

$$
\Big\lvert\frac{m}{2^t}-\frac sr\Big\rvert\le\frac{1}{2^{t+1}}<\frac{1}{2N^2}<\frac{1}{2r^2} .
\tag{5.5}
$$

**Symbols**

- $m$: the measured value of the counting register; $t$: its number of qubits.
- $s/r$: the eigenphase selected by the measurement, with $s$ uniform on $0,\dots,r-1$.

A theorem of Legendre states that if a fraction $s/r$ satisfies $\lvert x-s/r\rvert<1/(2r^2)$ then $s/r$ is a convergent of the continued-fraction expansion of $x$. So expanding $m/2^t$ and taking the convergent with the largest denominator below $N$ yields $s/r$ in lowest terms. If $\gcd(s,r)=1$ the denominator is $r$; this happens with probability $\phi(r)/r$, where $\phi$ is Euler's totient function, which is bounded below by a constant over $\ln\ln r$. Otherwise the denominator is a proper divisor of $r$, which is detected by checking $a^r\bmod N$, and the least common multiple of the denominators from two or three runs gives $r$ with high probability. Worked example 1 carries this out for $N=15$ and $N=21$.

*Cost.* The counting register needs $2n+1$ bits (one logical qubit, reset and reused, with the classical feedback of Section 4.2), the work register $n$, and the arithmetic some scratch space: about $2n$ to $3n$ logical qubits in the classic constructions. Modular exponentiation is $2n$ controlled modular multiplications, each $O(n^2)$ gates by schoolbook arithmetic, so

$$
\text{gates}=O(n^3),\qquad\text{optimised: about }0.3\,n^3\ \text{Toffoli gates and }3n\ \text{logical qubits (Gidney and Ekerå 2021)} .
\tag{5.6}
$$

**Symbols**

- $n$: bit length of $N$. A Toffoli gate is the unit of cost because it is the non-Clifford gate of reversible arithmetic (Section 1.2).

For $n=2048$ this is $0.3\times2048^3\approx2.6\times10^9$ Toffolis. The best classical algorithm, the general number field sieve, takes $\exp\big[(64/9)^{1/3}(\ln N)^{1/3}(\ln\ln N)^{2/3}(1+o(1))\big]$ operations, about $2^{112}$ for 2048 bits by the usual calibration. The classical record is RSA-250 (829 bits), factored in 2020 with about 2700 core-years (Boudot et al.). Section 12 gives the current estimates of the physical resources for the quantum attack.

### 5.3 Discrete logarithms and the hidden subgroup problem

Given a generator $g$ of a cyclic group of prime order $q$ and an element $h=g^x$, the **discrete logarithm problem** is to find $x$. Shor's second algorithm solves it with a two-dimensional period. Define

$$
f(a,b)=g^{a}h^{-b}=g^{\,a-xb},\qquad a,b\in\mathbb Z_q .
\tag{5.7}
$$

**Symbols**

- $g$: group generator; $q$: its (prime) order; $h=g^x$: the public value; $x\in\mathbb Z_q$: the secret exponent.
- $a,b$: integers held in two quantum registers.

$f$ is constant on the cosets of the subgroup generated by $(x,1)$: $f(a+x,b+1)=f(a,b)$. Preparing $\sum_{a,b}\lvert a\rangle\lvert b\rangle\lvert f(a,b)\rangle$ and Fourier transforming both registers yields a uniformly random pair $(c,d)$ orthogonal to the period, $xc+d\equiv0\pmod q$, from which $x=-d\,c^{-1}\bmod q$. The circuit is two exponentiations in the group. Nothing in the argument uses what the group is. For the multiplicative group modulo a prime it breaks finite-field Diffie–Hellman and DSA; for the group of points of an elliptic curve, where the group operation is point addition, it breaks ECDH and ECDSA.

Factoring and discrete logarithm are both instances of the **abelian hidden subgroup problem**: a function on an abelian group is constant on cosets of an unknown subgroup, and the Fourier transform over the group reveals the subgroup's annihilator. The quantum Fourier transform solves every abelian case efficiently. The non-abelian cases that would matter (the dihedral group, related to lattice problems; the symmetric group, related to graph isomorphism) have resisted thirty years of effort. That gap is the reason post-quantum cryptography is possible (Section 13.4).

## 6. Grover search and its optimality

### 6.1 The algorithm as a rotation

Let $f:\{0,\dots,N-1\}\to\{0,1\}$ mark $M$ of $N$ items, with no structure to exploit. Classically, finding a marked item takes $N/M$ evaluations on average. Grover's algorithm (1996) takes $O(\sqrt{N/M})$.

Use the phase oracle $O_f\lvert x\rangle=(-1)^{f(x)}\lvert x\rangle$ of (3.2) and the uniform superposition $\lvert s\rangle=N^{-1/2}\sum_x\lvert x\rangle=H^{\otimes n}\lvert0^n\rangle$. Let $\lvert\omega\rangle$ be the normalised uniform superposition of the marked items and $\lvert\omega_\perp\rangle$ that of the unmarked ones. Then

$$
\lvert s\rangle=\sin\theta\,\lvert\omega\rangle+\cos\theta\,\lvert\omega_\perp\rangle,\qquad\sin\theta=\sqrt{M/N} .
\tag{6.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $N$ | number of items, $2^n$ | dimensionless |
| $M$ | number of marked items | dimensionless |
| $\lvert\omega\rangle$, $\lvert\omega_\perp\rangle$ | uniform superpositions of marked and of unmarked items | dimensionless |
| $\theta$ | angle between $\lvert s\rangle$ and the unmarked subspace | rad |

The **Grover iteration** is

$$
\mathcal G=\big(2\lvert s\rangle\langle s\rvert-\mathbb 1\big)\,O_f .
\tag{6.2}
$$

**Symbols**

- $\mathcal G$: the Grover iteration, a unitary on the $n$-qubit register (dimensionless); $O_f$ and $\lvert s\rangle$ are the phase oracle and uniform superposition defined above.

In the plane spanned by $\lvert\omega\rangle$ and $\lvert\omega_\perp\rangle$, $O_f$ is the reflection about $\lvert\omega_\perp\rangle$ (it flips the sign of the $\lvert\omega\rangle$ component), and $2\lvert s\rangle\langle s\rvert-\mathbb 1$ is the reflection about $\lvert s\rangle$. Two reflections about axes separated by $\theta$ compose to a rotation by $2\theta$. Starting at angle $\theta$ from $\lvert\omega_\perp\rangle$, after $k$ iterations the state is at angle $(2k+1)\theta$:

$$
\mathcal G^k\lvert s\rangle=\sin\big[(2k+1)\theta\big]\lvert\omega\rangle+\cos\big[(2k+1)\theta\big]\lvert\omega_\perp\rangle,\qquad P_{\rm success}(k)=\sin^2\big[(2k+1)\theta\big] .
\tag{6.3}
$$

**Symbols**

- $k$: number of iterations, each using one oracle call.

The success probability first peaks at

$$
k_{\rm opt}=\operatorname{round}\Big(\frac{\pi}{4\theta}-\frac12\Big)\approx\frac\pi4\sqrt{\frac NM},\qquad P_{\rm success}(k_{\rm opt})\ge1-\frac MN .
\tag{6.4}
$$

**Symbols**

- $k_{\rm opt}$: the number of iterations that brings $(2k+1)\theta$ closest to $\pi/2$.

Further iterations *reduce* the success probability: the state rotates past the target. The reflection about $\lvert s\rangle$ is $H^{\otimes n}(2\lvert0^n\rangle\langle0^n\rvert-\mathbb 1)H^{\otimes n}$, a multiply-controlled phase costing $O(n)$ gates, so the cost is dominated by the oracle. Script 02 runs the circuit and compares sampled success frequencies with (6.3).

### 6.2 Optimality, amplitude amplification and parallel search

**Theorem** (Bennett, Bernstein, Brassard and Vazirani 1997). Any quantum algorithm that finds a single marked item among $N$ with probability at least $\tfrac12$ uses $\Omega(\sqrt N)$ oracle calls.

*Proof.* A general algorithm alternates oracle calls with arbitrary fixed unitaries: $\lvert\psi_k^x\rangle=V_kO_xV_{k-1}O_x\cdots V_1O_x\lvert\psi_0\rangle$ when item $x$ is marked, where $O_x=\mathbb 1-2\lvert x\rangle\langle x\rvert$ acts on the query register. Let $\lvert\psi_k\rangle$ be the state of the same algorithm when nothing is marked ($O_x\to\mathbb 1$). Define the total deviation

$$
D_k=\sum_{x=0}^{N-1}\big\lVert\,\lvert\psi_k^x\rangle-\lvert\psi_k\rangle\,\big\rVert^2 .
\tag{6.5}
$$

**Symbols**

- $\lvert\psi_k^x\rangle$: state after $k$ queries when $x$ is the marked item; $\lvert\psi_k\rangle$: state when the oracle is the identity.
- $V_k$: the algorithm's $k$-th unitary, independent of $x$.
- $D_k$: summed squared distance between the two (dimensionless).

*Growth is at most quadratic.* One more query gives $\lvert\psi_{k+1}^x\rangle-\lvert\psi_{k+1}\rangle=V_{k+1}\big[O_x(\lvert\psi_k^x\rangle-\lvert\psi_k\rangle)+(O_x-\mathbb 1)\lvert\psi_k\rangle\big]$, and $\lVert(O_x-\mathbb 1)\lvert\psi_k\rangle\rVert=2\lVert P_x\lvert\psi_k\rangle\rVert$ with $P_x$ the projector onto query value $x$. By the triangle inequality, $\lVert\psi_k^x-\psi_k\rVert\le2\sum_{j<k}\lVert P_x\psi_j\rVert$. Squaring, applying Cauchy–Schwarz to the sum over $j$, and using $\sum_x\lVert P_x\psi_j\rVert^2=1$,

$$
D_k\le\sum_x4k\sum_{j<k}\lVert P_x\psi_j\rVert^2=4k^2 .
$$

The point is that the unmarked run $\lvert\psi_j\rangle$ has total weight 1 to spread over $N$ possible query values, so on average each $x$ is "looked at" with amplitude only $N^{-1/2}$ per query.

*Success needs $D\propto N$.* If measuring $\lvert\psi_k^x\rangle$ returns $x$ with probability at least $\tfrac12$ for every $x$, the $N$ states $\lvert\psi_k^x\rangle$ are nearly orthogonal to one another, and they cannot all be close to the single state $\lvert\psi_k\rangle$. Quantitatively $D_k\ge cN$ with $c=(\sqrt2-\sqrt{2-\sqrt2})^2\approx0.42$ (Nielsen and Chuang, Section 6.6). Combining, $k\ge\sqrt{cN}/2\approx0.32\sqrt N$. $\blacksquare$

Grover's $(\pi/4)\sqrt N$ is within a factor 2.4 of this bound, and Zalka (1999) showed it is exactly optimal. Since any NP problem can be attacked by searching its $2^n$ candidate solutions, the theorem says that a quantum computer treating such a problem as a black box gains a square root and nothing more.

**Amplitude amplification** (Brassard, Høyer, Mosca and Tapp 2002) generalises the construction: if a circuit $A$ produces a "good" state with probability $a$, replacing $\lvert s\rangle$ by $A\lvert0\rangle$ in (6.2) boosts the success probability to near 1 with $O(1/\sqrt a)$ uses of $A$ instead of $O(1/a)$. Applying phase estimation to $\mathcal G$, whose eigenphases are $\pm2\theta$, estimates $a$ to additive error $\epsilon$ with $O(1/\epsilon)$ uses (**amplitude estimation**), the quadratic speed-up over Monte Carlo sampling.

**Parallel search.** Grover iterations must be applied one after another to one coherent register. With $S$ quantum computers the best strategy is to give each a share $N/S$ of the search space (Zalka 1999):

$$
t_{\rm wall}(S)=\frac\pi4\sqrt{\frac NS}\,t_{\rm iter},\qquad\text{total work}=S\cdot\frac\pi4\sqrt{\frac NS}=\frac\pi4\sqrt{NS}\ \text{iterations} .
\tag{6.6}
$$

**Symbols**

- $S$: number of independent quantum computers.
- $t_{\rm iter}$: wall-clock time of one Grover iteration (s); $t_{\rm wall}$: time to solution (s).

A classical search run on $S$ machines is $S$ times faster. A quantum search is $\sqrt S$ times faster, and its total work *grows* as $\sqrt S$. Buying a factor of $10^3$ in time costs a factor of $10^6$ in hardware. This is the central fact about Grover's algorithm for cryptography (Section 13.2, Worked example 2).

## 7. Hamiltonian simulation

### 7.1 Product formulas

Feynman's 1982 proposal was to compute the dynamics of a quantum system with another, controllable one. The task: given a Hamiltonian $H$ on $n$ qubits, a time $t$ and an accuracy $\epsilon$, produce a circuit within $\epsilon$ of

$$
U(t)=e^{-iHt/\hbar} .
\tag{7.1}
$$

**Symbols**

- $H$: Hamiltonian (J); $t$: evolution time (s); $H t/\hbar$ is dimensionless.

Classically this costs memory and time exponential in $n$. Lloyd (1996) showed it is efficient on a quantum computer whenever $H=\sum_{j=1}^LH_j$ is a sum of polynomially many terms that each act on a few qubits, as physical Hamiltonians are. Each $e^{-iH_j\tau/\hbar}$ is then a small circuit. For example, $e^{-i\theta Z_1Z_2}$ is a CNOT, a $z$-rotation of the target by $2\theta$, and a CNOT. The terms do not commute, so the exponential of the sum is not the product of exponentials, but for a short step it nearly is.

Take two terms, $H=A+B$, and split the time into $r$ steps $\tau=t/r$. Expanding both sides to second order in $\tau$ (set $\hbar=1$ for the derivation),

$$
e^{-iA\tau}e^{-iB\tau}-e^{-i(A+B)\tau}=-\tfrac12[A,B]\,\tau^2+O(\tau^3) ,
$$

so one step errs by $\tfrac12\lVert[A,B]\rVert\tau^2$ to leading order, and by (1.4) the errors of $r$ steps add. The bound holds without the higher-order terms (Childs, Su, Tran, Wiebe and Zhu 2021):

$$
\Big\lVert\big(e^{-iA\tau/\hbar}e^{-iB\tau/\hbar}\big)^r-e^{-i(A+B)t/\hbar}\Big\rVert\ \le\ \frac{t^2}{2r\hbar^2}\,\big\lVert[A,B]\big\rVert .
\tag{7.2}
$$

**Symbols**

- $A,B$: the two parts of the Hamiltonian (J), each a sum of mutually commuting terms.
- $r$: number of Trotter steps; $\tau=t/r$: step length (s).

This is the Lie–Trotter splitting. The symmetric (Strang) splitting, familiar from split-step wave propagation, cancels the $\tau^2$ term:

$$
\Big\lVert\big(e^{-iA\tau/2\hbar}e^{-iB\tau/\hbar}e^{-iA\tau/2\hbar}\big)^r-e^{-i(A+B)t/\hbar}\Big\rVert\ \le\ \frac{t^3}{r^2\hbar^3}\Big(\frac{1}{12}\big\lVert[B,[B,A]]\big\rVert+\frac{1}{24}\big\lVert[A,[A,B]]\big\rVert\Big) .
\tag{7.3}
$$

Adjacent half-steps merge, so it costs the same number of gates per step as (7.2). Suzuki's recursion builds formulas of any even order $2k$, with error $O(t^{2k+1}/r^{2k})$ and a number of exponentials per step growing as $5^{k-1}$. Solving (7.2) and (7.3) for the number of steps: accuracy $\epsilon$ needs $r=O(t^2/\epsilon)$ at first order and $r=O(t^{3/2}/\epsilon^{1/2})$ at second. Dimensions check: $\lVert[A,B]\rVert t^2/\hbar^2$ is (energy $\times$ time$/\hbar)^2$, a pure number.

Two features make product formulas better in practice than their worst-case bounds. The error is controlled by commutators, which for a lattice Hamiltonian with local interactions scale with the number of sites rather than its square, and vanish for terms that commute. And the bounds are not tight even in operator norm: script 03 finds the first-order error of an 8-spin Heisenberg chain a factor 9 below (7.2).

### 7.2 Modern methods in outline

Product formulas cost $\mathrm{poly}(1/\epsilon)$ gates. Three later ideas reach $\log(1/\epsilon)$.

*Linear combinations of unitaries.* Write $H=\sum_l\alpha_lP_l$ with $P_l$ Pauli strings and $\alpha_l>0$ (signs absorbed into $P_l$). A non-unitary sum of unitaries can be applied probabilistically: prepare an ancilla register in $\sum_l\sqrt{\alpha_l/\lambda}\,\lvert l\rangle$, apply $P_l$ controlled on $\lvert l\rangle$, and un-prepare. Projecting the ancilla back onto its initial state applies $H/\lambda$ to the system, where

$$
\lambda=\sum_l\lvert\alpha_l\rvert .
\tag{7.4}
$$

**Symbols**

- $\alpha_l$: coefficient of the $l$-th Pauli string $P_l$ in $H$ (J).
- $\lambda$: the 1-norm of the coefficients (J); an upper bound on $\lVert H\rVert$.

A unitary $W$ on system plus ancilla whose top-left block is $H/\lambda$ is called a **block encoding** of $H$.

*Qubitisation* (Low and Chuang 2019). From a block encoding one constructs a "walk operator" that, on each eigenvector of $H$ with energy $E$, acts as a rotation by $\pm\arccos(E/\lambda)$ in a two-dimensional subspace. The spectrum of $H$ has been mapped exactly, with no Trotter error, onto the eigenphases of a unitary that costs one block encoding per application. Phase estimation on the walk operator then measures $E$ directly.

*Quantum signal processing and the quantum singular value transformation* (Low and Chuang 2017; Gilyén, Su, Low and Wiebe 2019). Interleaving the walk operator with single-qubit rotations of chosen angles applies a chosen polynomial of degree $d$ to every eigenvalue of $H/\lambda$ using $d$ block encodings. Choosing the polynomial to approximate $e^{-ixt}$ gives time evolution with

$$
O\Big(\frac{\lambda t}{\hbar}+\frac{\log(1/\epsilon)}{\log\log(1/\epsilon)}\Big)\ \text{block encodings},
\tag{7.5}
$$

**Symbols**

- $\lambda t/\hbar$: the evolution time in units set by the norm (7.4), dimensionless; $\epsilon$: operator-norm error of the simulated evolution.

This count is optimal in both $t$ and $\epsilon$. Choosing the polynomial to approximate $1/x$ gives matrix inversion (Section 8), and a step function gives eigenstate filtering. Most quantum algorithms with a proven speed-up can be written as one instance of this construction (Martyn, Rossi, Tan and Chuang 2021).

No method beats linear scaling in $t$ for general Hamiltonians: the **no-fast-forwarding theorem** (Berry, Ahokas, Cleve and Sanders 2007) shows that simulating time $t$ takes $\Omega(t)$ gates. A quantum computer follows the dynamics in real time, up to a factor.

### 7.3 Chemistry and materials

The electronic-structure Hamiltonian in a basis of $N_{\rm so}$ spin-orbitals is ([Module 11](../11-identical-particles/README.md))

$$
H=\sum_{pq}h_{pq}\,a_p^\dagger a_q+\frac12\sum_{pqrs}h_{pqrs}\,a_p^\dagger a_q^\dagger a_ra_s .
\tag{7.6}
$$

**Symbols**

- $a_p^\dagger,a_p$: fermionic creation and annihilation operators for spin-orbital $p$.
- $h_{pq}$, $h_{pqrs}$: one- and two-electron integrals (J, usually quoted in hartree, $E_h=4.36\times10^{-18}$ J $=27.2$ eV).

Qubits are not fermions, so the anticommutation relations must be encoded. The **Jordan–Wigner transformation** assigns one qubit per spin-orbital, $\lvert1\rangle$ meaning occupied, and

$$
a_p=\Big(\prod_{q<p}Z_q\Big)\frac{X_p+iY_p}{2} .
\tag{7.7}
$$

**Symbols**

- $(X_p+iY_p)/2=\lvert0\rangle\langle1\rvert_p$: empties orbital $p$.
- $\prod_{q<p}Z_q$: the parity of the occupied orbitals before $p$, which supplies the sign $(-1)$ for each fermion the operator is moved past.

The string of $Z$s makes $\{a_p,a_q^\dagger\}=\delta_{pq}$ hold. Each term of (7.6) becomes a sum of Pauli strings, and the methods of Sections 7.1 and 7.2 apply. The algorithm for a ground-state energy is then: prepare a trial state, run phase estimation on $e^{-iH\tau/\hbar}$ or on the qubitised walk operator, and read the energy. The target is **chemical accuracy**, 1 kcal/mol $=1.6\times10^{-3}\,E_h$, the precision needed to predict reaction rates at room temperature.

Three numbers set the cost: the number of qubits ($N_{\rm so}$ plus ancillas), the norm $\lambda$ (which sets the number of walk steps, about $\pi\lambda/2\epsilon$ for energy precision $\epsilon$), and the cost of one block encoding. The standard benchmark is the iron–molybdenum cofactor of nitrogenase (FeMoco), the active site of biological nitrogen fixation, whose electronic structure is beyond reliable classical treatment. Estimates fell from of order $10^{14}$ to $10^{15}$ $T$ gates (Reiher et al. 2017) to $5.3\times10^9$ Toffoli gates and 2142 logical qubits (J. Lee et al. 2021, using tensor hypercontraction to compress the two-electron integrals), which those authors translated into about four million physical qubits and four days under the same hardware assumptions as the 2019 factoring estimate of Section 12. Worked example 4 reconstructs the order of magnitude.

Two caveats are as important as the gate counts.

*The initial state.* By Section 4.2, phase estimation returns the ground energy with probability $\lvert\langle\phi\vert E_0\rangle\rvert^2$, the squared overlap of the trial state with the true ground state. For weakly correlated molecules a Hartree–Fock determinant has large overlap, but those are the molecules classical methods already handle. For strongly correlated systems the overlap of simple trial states can decay exponentially with system size, and in the worst case the problem is QMA-hard (Section 2). S. Lee et al. (2023) examined the evidence and concluded that an *exponential* quantum advantage for ground-state chemistry has not been established for generic molecules; polynomial advantages for specific hard cases remain plausible. Script 03 shows the mechanism on a spin chain: started from the Néel state, phase estimation lands on the ground state 13 % of the time.

*Dynamics are a safer bet.* Time evolution from a simple initial state has no state-preparation problem and is BQP-complete, so it is as hard classically as anything a quantum computer can do. Quench dynamics of spin models, the Fermi–Hubbard model ([Module 25](../25-many-body/README.md)), and lattice gauge theories ([Module 23](../23-gauge-theories/README.md)) are the applications for which the case is strongest, and they are where the contested advantage claims of Section 12 are being made.

## 8. Quantum linear algebra: HHL and its caveats

### 8.1 The algorithm

Harrow, Hassidim and Lloyd (2009) gave a quantum algorithm for linear systems. Let $A$ be an $N\times N$ Hermitian matrix with eigenvalues $\lambda_j$ and eigenvectors $\lvert u_j\rangle$, scaled so that $1/\kappa\le\lvert\lambda_j\rvert\le1$, and let $\lvert b\rangle=\sum_j\beta_j\lvert u_j\rangle$ be a normalised right-hand side held in $\log_2N$ qubits. The algorithm is spectral division done coherently:

1. Run phase estimation of $e^{iAt_0}$ on $\lvert b\rangle$, writing an estimate of each eigenvalue into a register: $\sum_j\beta_j\lvert u_j\rangle\lvert\tilde\lambda_j\rangle$.
2. Rotate an ancilla qubit by an angle that depends on the register: $\lvert0\rangle\to\sqrt{1-C^2/\tilde\lambda_j^2}\,\lvert0\rangle+(C/\tilde\lambda_j)\lvert1\rangle$.
3. Run phase estimation backwards to erase the eigenvalue register.
4. Measure the ancilla. On outcome 1 the system is left in

$$
\lvert x\rangle=\frac{\sum_j(\beta_j/\lambda_j)\lvert u_j\rangle}{\big\lVert\sum_j(\beta_j/\lambda_j)\lvert u_j\rangle\big\rVert}=\frac{A^{-1}\lvert b\rangle}{\lVert A^{-1}\lvert b\rangle\rVert} .
\tag{8.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $A$ | system matrix, Hermitian (a general matrix is embedded as $\begin{pmatrix}0&A\\A^\dagger&0\end{pmatrix}$) | dimensionless after scaling |
| $\kappa$ | condition number, ratio of largest to smallest singular value | dimensionless |
| $\beta_j$ | components of $\lvert b\rangle$ in the eigenbasis of $A$ | dimensionless |
| $C$ | a constant $\le1/\kappa$ so that the rotation is well defined | dimensionless |
| $t_0$ | evolution time in the phase estimation, of order $\kappa/\epsilon$ in units where $\lVert A\rVert=1$ | dimensionless |

Outcome 1 occurs with probability $C^2\sum_j\lvert\beta_j\rvert^2/\lambda_j^2\ge C^2$ (because $\lvert\lambda_j\rvert\le1$), which is $1/\kappa^2$ for the largest allowed $C=1/\kappa$, and which amplitude amplification raises to order one in $O(\kappa)$ rounds. Resolving the smallest eigenvalue to relative accuracy $\epsilon$ needs evolution for a time $O(\kappa/\epsilon)$. With $A$ $s$-sparse and simulated by the methods of Section 7,

$$
\text{HHL: }\ \tilde O\big(\log N\cdot s^2\kappa^2/\epsilon\big),\qquad\text{best known: }\ O\big(s\,\kappa\,\log(1/\epsilon)\big)\ \text{queries},
\tag{8.2}
$$

the second from eigenvalue filtering and discrete adiabatic methods (Childs, Kothari and Somma 2017; Costa et al. 2022), and optimal in $\kappa$.

**Symbols**

- $s$: maximum number of nonzero entries per row of $A$.
- $\epsilon$: accuracy of the output state in norm.
- $\tilde O$: suppresses polylogarithmic factors.

Against the $O(Ns\sqrt\kappa\log(1/\epsilon))$ of conjugate gradients for a positive-definite matrix, the dependence on $N$ has gone from linear to logarithmic. That is the claimed exponential speed-up.

### 8.2 The fine print

The statement is correct and the speed-up is real for the problem as posed. The problem as posed is not the one a numerical analyst solves. Following Aaronson (2015), four conditions must all hold.

1. *The right-hand side must be loadable.* $\lvert b\rangle$ has to be prepared in time $\mathrm{polylog}(N)$. For a source that has a compact formula this is possible. For $N$ measured data values it costs $O(N)$ gates or a quantum RAM (Section 1.3), and either removes the exponential advantage.
2. *The matrix must be sparse and computable.* Hamiltonian simulation needs a circuit that returns the nonzero entries of any given row. A finite-difference stencil on a regular grid with constant coefficients qualifies. A stencil whose coefficients are an arbitrary velocity model stored as $N$ numbers is again a data-loading problem.
3. *The condition number must be small.* The cost is linear in $\kappa$. For discretised differential operators $\kappa$ grows polynomially with $N$.
4. *The answer must be a few numbers.* The output is the state $\lvert x\rangle$, not the vector $\mathbf x$. One can estimate $\langle x\vert M\vert x\rangle$ for an observable $M$ to additive error $\epsilon$ at a cost of $O(1/\epsilon)$ repetitions. Reading out all components takes at least $N$ repetitions.

There is a fifth consideration. When the data are given in a form that permits classical sampling proportional to magnitude (the natural classical analogue of having $\lvert b\rangle$), and the matrix has low rank, Tang (2019) and successors showed that classical randomised algorithms achieve the same $\mathrm{polylog}(N)$ scaling. Several proposed quantum machine-learning speed-ups were "dequantised" in this way. The speed-up that survives is for sparse, high-rank, well-conditioned systems with structured inputs and scalar outputs.

### 8.3 Wave equations and inverse problems

Take the case a geophysicist cares about: a frequency-domain or implicit time-domain wave solve on a grid of $N=n^d$ points in $d$ dimensions, inside an inversion loop.

*Conditioning.* The second-difference Laplacian with $n$ points per side has $\kappa=\cot^2[\pi/2(n+1)]\approx4(n+1)^2/\pi^2$ in any dimension, so $\kappa\propto N^{2/d}$ (script 03 checks this). A quantum solver then costs $\tilde O(N^{2/d})$: $N^{2/3}$ in three dimensions, against $O(N)$ for classical multigrid and $O(N^{4/3})$ for unpreconditioned conjugate gradients. The exponential advantage has become a polynomial one, and it is zero in two dimensions and negative in one. Montanaro and Pallister (2016) reached the same conclusion for the finite-element method in general: for fixed spatial dimension the quantum advantage is at most polynomial. The Helmholtz operator is indefinite and worse conditioned near resonances; preconditioning can be done quantumly (Clader, Jacobs and Sprouse 2013) but only for preconditioners that are themselves sparse and computable.

*Time-domain simulation.* The wave equation can be mapped to a Schrödinger equation with a Hamiltonian built from a square root of the discrete Laplacian (Costa, Jordan and Ostrander 2019), avoiding the linear solve. Babbush, Berry, Kothari, Somma and Wiebe (2023) proved that simulating $2^n$ coupled classical oscillators with sparse, efficiently computable couplings for time $t$ takes $\mathrm{poly}(n,t)$ quantum gates, and that the problem is BQP-complete, so no classical algorithm can match it unless quantum computers are classically simulable. That is a real exponential speed-up for wave propagation. Its conditions are the same four: the masses and spring constants must be given by a formula and not by a table, the initial state must be efficiently preparable, and the output is a global quantity such as the kinetic energy in a region, estimated to additive precision.

*The inversion loop.* Full-waveform inversion needs, per iteration, the wavefield at receivers and a gradient with respect to $N$ model parameters. The model is an $N$-component table (condition 2 fails without quantum RAM). A seismogram sample is a single amplitude of the normalised state, typically of magnitude $N^{-1/2}$, so estimating it to fixed relative accuracy costs of order $\sqrt N$ repetitions by amplitude estimation (condition 4). The gradient is $N$ numbers. Each of these costs returns the algorithm to polynomial scaling in $N$, with large constants from error correction. As of 2026 there is no end-to-end analysis showing a quantum advantage for seismic imaging or inversion at any problem size, and the honest expectation is a polynomial speed-up at best for specific sub-tasks (a global misfit value, a spectral property of a structured medium). The place where quantum computers may eventually matter to Earth science is upstream, in the electronic-structure calculations that supply mineral physics (Applications).

## 9. Variational algorithms and their limits

Before error-corrected machines exist, the available circuits are shallow. Variational algorithms were designed for this regime. A parametrised circuit $U(\boldsymbol\theta)$ prepares a trial state, the quantum device estimates a cost function, and a classical optimiser updates the parameters. In the **variational quantum eigensolver** (VQE; Peruzzo et al. 2014) the cost is the energy, bounded below by the ground energy by the variational principle of [Module 07](../07-approximation-methods/README.md):

$$
E(\boldsymbol\theta)=\langle0\vert U^\dagger(\boldsymbol\theta)\,H\,U(\boldsymbol\theta)\vert0\rangle=\sum_l\alpha_l\,\langle P_l\rangle_{\boldsymbol\theta}\ \ge\ E_0 .
\tag{9.1}
$$

**Symbols**

- $\boldsymbol\theta$: vector of circuit parameters (rotation angles, rad).
- $\langle P_l\rangle_{\boldsymbol\theta}$: expectation of the Pauli string $P_l$ in the trial state, estimated by repeated measurement.
- $E_0$: exact ground-state energy (J).

The **quantum approximate optimisation algorithm** (QAOA; Farhi, Goldstone and Gutmann 2014) applies the same loop to combinatorial problems, alternating $p$ layers of evolution under a cost Hamiltonian and a mixing Hamiltonian. These methods have run on every hardware platform. Their limits are now well characterised.

*Sampling cost.* Each $\langle P_l\rangle$ is estimated from shots with variance $\le1/\text{shots}$, so energy precision $\epsilon$ needs of order $\lambda^2/\epsilon^2$ shots per energy evaluation, with $\lambda$ from (7.4). For a molecule with $\lambda\sim10\,E_h$ and chemical accuracy this is about $4\times10^7$ shots for each of thousands of optimiser steps. Phase estimation pays $\lambda/\epsilon$; VQE trades circuit depth for a quadratically worse dependence on precision.

*Barren plateaus.* For circuits expressive enough to explore the state space (forming an approximate unitary 2-design), the gradient of the cost has zero mean and a variance that vanishes exponentially in the number of qubits (McClean et al. 2018):

$$
\operatorname{Var}_{\boldsymbol\theta}\big[\partial_{\theta_k}E\big]=O\big(2^{-n}\big) .
\tag{9.2}
$$

**Symbols**

- $\operatorname{Var}_{\boldsymbol\theta}$: variance over random initial parameters; $n$: number of qubits.

The landscape is flat almost everywhere, and resolving the gradient needs exponentially many shots. This is concentration of measure, the same phenomenon as Page's theorem ([Module 15](../15-entanglement-theory/README.md), Section 10.3). Noise produces plateaus independently (Wang et al. 2021), and even without plateaus the optimisation is NP-hard in general (Bittel and Kliesch 2021).

*Noise.* Without error correction a circuit of $G$ gates at error rate $p$ produces the intended state with probability about $(1-p)^G$. Beyond $G\sim1/p$ the output approaches the maximally mixed state, and classical algorithms match or beat the device for optimisation (Stilck França and García-Patrón 2021). At $p=10^{-3}$ that is about a thousand two-qubit gates.

*Classical simulability.* Circuit families restricted enough to avoid barren plateaus tend to live in a polynomially small subspace that classical methods can simulate (Cerezo et al. 2023, stated by the authors as a conjecture supported by case analysis).

The position in 2026: no variational experiment has produced a result that could not have been obtained classically at lower cost, and no scaling argument says one will. QAOA at depth $p=1$ on 3-regular MaxCut guarantees an approximation ratio 0.692, below the 0.878 of the classical Goemans–Williamson algorithm. These methods remain useful as state-preparation heuristics that may raise the overlap for phase estimation (Section 7.3). Error mitigation (extrapolating to zero noise, or cancelling noise probabilistically) extends what uncorrected devices can estimate, at a sampling cost that grows exponentially with circuit size; it is a bridge technique and not a substitute for error correction.

## 10. Quantum error correction

Section 1.2 showed that a circuit of $10^{10}$ gates needs gate errors near $10^{-11}$, and Section 11 will show that hardware delivers $10^{-3}$ to $10^{-4}$. Classical computing closes such gaps with redundancy. Three objections were once thought to rule that out for qubits: no-cloning forbids copying the data; measuring to check for errors destroys superpositions; and errors form a continuum. All three are answered by one construction.

### 10.1 Repetition codes and the digitisation of errors

Encode one qubit in three, not by copying the state but by spreading it over an entangled pair of basis states:

$$
a\lvert0\rangle+b\lvert1\rangle\ \longmapsto\ a\lvert000\rangle+b\lvert111\rangle .
\tag{10.1}
$$

**Symbols**

- $a,b$: amplitudes of the encoded (logical) qubit, $\lvert a\rvert^2+\lvert b\rvert^2=1$.
- $\lvert000\rangle\equiv\lvert0_L\rangle$, $\lvert111\rangle\equiv\lvert1_L\rangle$: the logical basis states (codewords).

Two CNOTs do this. Now measure the two parities $Z_1Z_2$ and $Z_2Z_3$, each by coupling the pair to an ancilla qubit and measuring the ancilla. Both codewords are $+1$ eigenstates of both operators, so on an undamaged state the measurement returns $(+1,+1)$ and learns nothing about $a$ and $b$. A bit flip $X_1$ gives $(-1,+1)$, $X_2$ gives $(-1,-1)$, $X_3$ gives $(+1,-1)$. The pair of outcomes is the **syndrome**. It identifies the error without identifying the state, and applying the same $X$ again repairs it. If each qubit flips independently with probability $p$, the correction fails when two or more flip. For the distance-$d$ repetition code ($d$ qubits, majority vote),

$$
P_L=\sum_{k=(d+1)/2}^{d}\binom dk p^k(1-p)^{d-k}\ \approx\ \binom{d}{(d+1)/2}\,p^{(d+1)/2}\quad(p\ll1) ,
\tag{10.2}
$$

which is $3p^2-2p^3$ for $d=3$.

**Symbols**

- $p$: physical bit-flip probability per qubit; $P_L$: probability that the decoded logical bit is wrong.
- $d$: code distance, here the number of qubits (odd).

$P_L<p$ for all $p<\tfrac12$, and $P_L\to0$ exponentially in $d$: the threshold of this code against this noise is $\tfrac12$.

*Digitisation.* Suppose qubit 1 suffers not a flip but a small rotation, $e^{-i\varepsilon X_1}=\cos\varepsilon\,\mathbb 1-i\sin\varepsilon\,X_1$. The state becomes $\cos\varepsilon\,\lvert\psi_L\rangle-i\sin\varepsilon\,X_1\lvert\psi_L\rangle$, a superposition of "no error" and "flip on qubit 1", which have different syndromes. The syndrome measurement collapses it: with probability $\cos^2\varepsilon$ the outcome is $(+1,+1)$ and the state is exactly $\lvert\psi_L\rangle$; with probability $\sin^2\varepsilon$ it is $(-1,+1)$ and the state is exactly $X_1\lvert\psi_L\rangle$, which the correction repairs. The measurement has converted an analogue error into a digital one. The same holds for entanglement with an environment: any Kraus operator on one qubit ([Module 14](../14-open-systems-decoherence/README.md)) is a combination of $\mathbb 1,X,Y,Z$, so a code that corrects $X$, $Z$ and $Y=iXZ$ on a qubit corrects every error on that qubit.

*Phase flips.* The code (10.1) does nothing against $Z$ errors; $Z_1$ maps $a\lvert000\rangle+b\lvert111\rangle$ to $a\lvert000\rangle-b\lvert111\rangle$, a logical error. Since $HZH=X$, the same code in the rotated basis, $\lvert\pm_L\rangle=\lvert{\pm}{\pm}{\pm}\rangle$ with checks $X_1X_2$ and $X_2X_3$, corrects one phase flip and no bit flips.

### 10.2 The Shor code

Shor (1995) concatenated the two: encode against phase flips, then encode each of the three qubits against bit flips.

$$
\lvert0_L\rangle=\frac{\big(\lvert000\rangle+\lvert111\rangle\big)^{\otimes3}}{2\sqrt2},\qquad
\lvert1_L\rangle=\frac{\big(\lvert000\rangle-\lvert111\rangle\big)^{\otimes3}}{2\sqrt2} .
\tag{10.3}
$$

**Symbols**

- $\lvert0_L\rangle,\lvert1_L\rangle$: the two codewords, on nine qubits in three blocks of three. Within a block, $\lvert000\rangle\pm\lvert111\rangle$ is the bit-flip code applied to $\lvert\pm\rangle$.

Six checks $Z_1Z_2,Z_2Z_3,Z_4Z_5,Z_5Z_6,Z_7Z_8,Z_8Z_9$ locate a bit flip within each block. Two checks $X_1X_2X_3X_4X_5X_6$ and $X_4X_5X_6X_7X_8X_9$ compare the signs of adjacent blocks and locate a phase flip to a block. A $Y$ error triggers both sets. Nine qubits protect one against an arbitrary error on any single qubit. The code is **degenerate**: $Z_1$, $Z_2$ and $Z_3$ have the same effect on every codeword, so they need not be told apart, and the correction for "phase flip in block 1" works for all three. Quantum codes can exploit ignorance that classical codes cannot.

### 10.3 The Knill–Laflamme conditions

When can a set of errors be corrected? Let $P$ be the projector onto the code space and $\{E_a\}$ the error operators (Kraus operators of the noise, or a basis for them).

**Theorem** (Knill and Laflamme 1997; Bennett, DiVincenzo, Smolin and Wootters 1996). A recovery operation correcting every error in the span of $\{E_a\}$ exists if and only if

$$
P\,E_a^\dagger E_b\,P=c_{ab}\,P\qquad\text{for all }a,b ,
\tag{10.4}
$$

with $c_{ab}$ a Hermitian matrix of numbers.

**Symbols**

- $P$: projector onto the code space, $P=\sum_i\lvert i_L\rangle\langle i_L\rvert$.
- $E_a$: error operators on the physical qubits.
- $c_{ab}$: complex numbers independent of the codeword. Equivalently $\langle i_L\vert E_a^\dagger E_b\vert j_L\rangle=c_{ab}\delta_{ij}$.

The condition says two things. Off-diagonal in the codewords ($i\ne j$): different codewords hit by any errors remain orthogonal, so they are never confused. Diagonal: the overlap $\langle i_L\vert E_a^\dagger E_b\vert i_L\rangle$ is the same for every codeword, so the environment, which effectively measures which error occurred, learns nothing about which codeword was present. The second is the quantum addition and is the information–disturbance principle of [Module 15](../15-entanglement-theory/README.md) used constructively.

*Proof of sufficiency.* Diagonalise the Hermitian matrix, $c=u\,\mathrm{diag}(d_k)\,u^\dagger$, and define new error operators $F_k=\sum_au_{ak}E_a$, which span the same space and satisfy $PF_k^\dagger F_lP=d_k\delta_{kl}P$. For each $k$ with $d_k\ne0$ the polar decomposition gives $F_kP=\sqrt{d_k}\,U_kP$ with $U_k$ unitary, and the condition becomes $PU_k^\dagger U_lP=\delta_{kl}P$: the subspaces $U_k(\text{code})$ are mutually orthogonal copies of the code space. A general error $E=\sum_kf_kF_k$ maps $\lvert\psi_L\rangle$ to $\sum_kf_k\sqrt{d_k}\,U_k\lvert\psi_L\rangle$. Measure which subspace the state is in (this is the syndrome measurement) and apply $U_k^\dagger$. Every branch returns exactly $\lvert\psi_L\rangle$. Errors with $d_k=0$ annihilate the code space and never occur. Necessity is proved in Nielsen and Chuang, Theorem 10.1. $\blacksquare$

The construction corrects all linear combinations of the $E_a$ at once, which is the digitisation of Section 10.1 in general form. A code has **distance** $d$ if the lowest-weight Pauli operator that violates (10.4) acts on $d$ qubits. It then corrects any error on $\lfloor(d-1)/2\rfloor$ qubits, detects any on $d-1$, and corrects $d-1$ errors at known locations (erasures, such as a lost atom or photon). A code with $n$ physical qubits, $k$ logical qubits and distance $d$ is written $[[n,k,d]]$; (10.1) is $[[3,1,1]]$ as a quantum code and (10.3) is $[[9,1,3]]$.

### 10.4 The stabiliser formalism

Nearly all codes in use are defined by their checks. Let $\mathcal S$ be an abelian subgroup of the $n$-qubit Pauli group that does not contain $-\mathbb 1$, generated by $n-k$ independent commuting Pauli products $g_1,\dots,g_{n-k}$. The **stabiliser code** is their joint $+1$ eigenspace, with projector and dimension

$$
P=\prod_{i=1}^{n-k}\frac{\mathbb 1+g_i}{2},\qquad\operatorname{Tr}P=\frac{2^n}{2^{n-k}}=2^k .
\tag{10.5}
$$

**Symbols**

- $g_i$: stabiliser generators; Hermitian Pauli products with eigenvalues $\pm1$.
- $\mathcal S$: the stabiliser group, of order $2^{n-k}$.
- $k$: number of encoded qubits.

The trace follows because the product expands into the $2^{n-k}$ elements of $\mathcal S$, each traceless except the identity. Everything about the code follows from commutation relations.

*Syndromes.* A Pauli error $E$ either commutes or anticommutes with each generator. If $g_iE=-Eg_i$ then $g_iE\lvert\psi_L\rangle=-E\lvert\psi_L\rangle$: measuring $g_i$ returns $-1$. The syndrome is the list of generators that anticommute with $E$.

*Which errors are correctable.* For Pauli errors, $E_a^\dagger E_b$ is a Pauli product and one of three things. It anticommutes with some generator, and then $PE_a^\dagger E_bP=0$: the errors have different syndromes. It is in $\mathcal S$, and then $PE_a^\dagger E_bP=\pm P$: the errors act identically on the code (degeneracy). Or it commutes with every generator without being in $\mathcal S$: then it maps the code space to itself nontrivially, and (10.4) fails. Operators of the third kind are the **logical operators**. They form the normaliser of $\mathcal S$ modulo $\mathcal S$, and the distance is the smallest weight among them.

*Examples.* The bit-flip code has $\mathcal S=\langle Z_1Z_2,Z_2Z_3\rangle$, logical $\bar X=X_1X_2X_3$ and $\bar Z=Z_1$ (weight 1, hence distance 1). The Shor code has the eight generators of Section 10.2, with $\bar Z=X^{\otimes9}$ and $\bar X=Z^{\otimes9}$. The smallest code correcting one arbitrary error is $[[5,1,3]]$, generated by the cyclic shifts of $XZZXI$.

*Measuring a check* of weight $w$ uses one ancilla and $w$ two-qubit gates. Those gates are themselves faulty, and by Section 1.1 a single fault on the ancilla can spread to several data qubits. Designing the extraction so that one fault causes at most one data error per code block is the subject of **fault tolerance**, and it is why a code's performance must be quoted for a stated noise model: **code-capacity** (errors on data only, perfect measurement), **phenomenological** (measurement outcomes also wrong with probability $p$), or **circuit-level** (every gate, preparation, idle step and measurement fails with probability $p$).

### 10.5 CSS codes and the Steane code

A **Calderbank–Shor–Steane (CSS) code** has generators that are each all-$X$ or all-$Z$. Write the supports of the $X$-type generators as the rows of a binary matrix $H_X$ and those of the $Z$-type generators as $H_Z$. An $X$ string and a $Z$ string commute exactly when their supports overlap on an even number of qubits, so the only requirement is

$$
H_XH_Z^{\mathsf T}=0\pmod2,\qquad k=n-\operatorname{rank}H_X-\operatorname{rank}H_Z .
\tag{10.6}
$$

**Symbols**

- $H_X$, $H_Z$: binary parity-check matrices with $n$ columns; ranks over the field $\mathbb F_2$.

Any pair of classical linear codes satisfying this orthogonality gives a quantum code. Decoding splits into two classical problems: $X$ errors, with binary pattern $\mathbf e_X$, are detected by the $Z$ checks through the syndrome $H_Z\mathbf e_X$, and $Z$ errors by the $X$ checks.

The **Steane code** takes $H_X=H_Z=H_{\rm Ham}$, the parity-check matrix of the $[7,4,3]$ Hamming code,

$$
H_{\rm Ham}=\begin{pmatrix}1&0&1&0&1&0&1\\0&1&1&0&0&1&1\\0&0&0&1&1&1&1\end{pmatrix} ,
$$

**Symbols**

- $H_{\rm Ham}$: binary $3\times7$ parity-check matrix of the classical Hamming code (dimensionless). The subscript distinguishes it from the Hadamard gate $H$ of (1.2) and from a Hamiltonian.

Its rows have even weight and even pairwise overlap, so (10.6) holds. The code is $[[7,1,3]]$. Column $j$ is the binary expansion of $j$ (first row least significant), so the syndrome read as an integer is the position of the flipped qubit. $\bar X=X^{\otimes7}$ and $\bar Z=Z^{\otimes7}$, with weight-3 representatives such as $X_1X_2X_3$.

Its importance is in how gates act. Applying the Hadamard gate $H$ to every qubit exchanges the $X$ and $Z$ generators, so it preserves the code space, and it exchanges $\bar X$ and $\bar Z$: it is the logical Hadamard. Such a **transversal** gate, one physical gate per qubit with no interactions inside a block, cannot spread one fault to two qubits of the same block, so it is automatically fault-tolerant. In the Steane code the Hadamard, $S$ (as $S^{\otimes7}=\bar S^\dagger$) and CNOT (qubit by qubit between two blocks) are all transversal: the whole Clifford group. Script 04 verifies the code space, (10.4) for all single-qubit errors, and these gates. $T$ is not transversal, and it cannot be: the **Eastin–Knill theorem** (2009) states that no code that detects single-qubit errors has a universal set of transversal gates. Section 10.8 supplies the missing gate.

### 10.6 The surface code

Kitaev's surface code (1997; planar form by Bravyi and Kitaev 1998) is the CSS code that hardware with nearest-neighbour couplings in two dimensions can implement. In the rotated layout, data qubits sit on the sites of a $d\times d$ square grid. The plaquettes are coloured as a checkerboard: each plaquette of one colour carries an $X$ check on its four corner qubits, each of the other colour a $Z$ check, with two-qubit checks completing the pattern along the edges ($X$-type on two opposite edges, $Z$-type on the other two). Adjacent plaquettes share two qubits, so (10.6) holds. There are $d^2-1$ independent checks, hence one logical qubit. $\bar Z$ is a string of $Z$s along one edge, $\bar X$ a string of $X$s along an adjacent edge. They cross at one qubit and anticommute, and no logical operator is shorter:

$$
[[\,d^2,\ 1,\ d\,]],\qquad\text{physical qubits including one measurement qubit per check: }2d^2-1 .
$$

The geometry of errors is what makes the code work. A chain of $X$ errors anticommutes only with the $Z$ plaquettes at its two ends, because every plaquette in its interior meets it twice. The syndrome is therefore the set of chain *endpoints*, pairs of point defects, and a chain can also end unseen on the appropriate boundary. (These defects are the anyons of the toric code, [Module 26](../26-topological-phases/README.md).) The decoder sees the defects and must guess a chain. Any guess with the same endpoints differs from the true chain by a closed loop, which is a product of checks and acts trivially, unless error plus correction together stretch from one boundary to the opposite one, which is a logical operator. **Minimum-weight perfect matching** pairs the defects with the shortest total chain length and runs in polynomial time (Dennis, Kitaev, Landahl and Preskill 2002). When measurements are also faulty, the checks are repeated for about $d$ rounds and the matching is done in a three-dimensional space-time graph, in which a measurement error is a time-like edge.

*Why a threshold exists.* Consider $X$ errors with probability $p$ per qubit and perfect measurement. Minimum-weight decoding fails only if error plus correction contains a path of some length $\ell\ge d$ joining the two boundaries, and on that path the true errors occupy at least $\ell/2$ sites, since otherwise the decoder would have found a lighter correction. The probability that at least half of $\ell$ given sites are in error is at most $\binom{\ell}{\ell/2}p^{\ell/2}\le2^\ell p^{\ell/2}$. The number of non-backtracking paths of length $\ell$ starting from a given boundary plaquette is at most $3^\ell$, and there are $d$ starting points. Therefore

$$
P_L\ \le\ d\sum_{\ell\ge d}\big(6\sqrt p\,\big)^{\ell} ,
\tag{10.7}
$$

which vanishes exponentially in $d$ whenever $6\sqrt p<1$, that is $p<1/36\approx2.8\,\%$.

**Symbols**

- $\ell$: length of a boundary-to-boundary path (number of data qubits on it).
- $P_L$: logical $X$ failure probability of the distance-$d$ code.

The argument is the Peierls argument for the Ising model, and it gives a lower bound on the threshold. The true code-capacity thresholds are 10.3 % for matching and 10.9 % for optimal decoding, the latter known because optimal decoding maps exactly onto the phase transition of a two-dimensional random-bond Ising model. Script 04 computes the optimal-decoding failure probability exactly for $d=3,5,7$ and finds the curves crossing at 9 to 10 %, drifting upward with $d$. With faulty measurements the threshold is about 3 %, and under circuit-level noise 0.5 to 1 % (Fowler, Mariantoni, Martinis and Cleland 2012), among the highest known for codes with local checks in two dimensions.

*Scaling below threshold.* The shortest failing configuration has $(d+1)/2$ errors on a path of length $d$, so $P_L\propto p^{(d+1)/2}$ at small $p$. Simulations and experiments are summarised by

$$
\varepsilon_d\ \approx\ A\Big(\frac{p}{p_{\rm th}}\Big)^{(d+1)/2},\qquad\Lambda\equiv\frac{\varepsilon_d}{\varepsilon_{d+2}}\approx\frac{p_{\rm th}}{p} .
\tag{10.8}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\varepsilon_d$ | logical error probability per round of syndrome measurement, at distance $d$ | dimensionless |
| $p$ | physical error rate per operation; $p_{\rm th}$ its threshold value, about $10^{-2}$ for circuit-level noise | dimensionless |
| $A$ | a prefactor of order 0.03 to 0.1 | dimensionless |
| $\Lambda$ | error-suppression factor per step $d\to d+2$; $\Lambda>1$ defines "below threshold" | dimensionless |

$\Lambda$ is the figure of merit that experiments report. A logical error rate $\varepsilon$ requires $d\approx2\log(A/\varepsilon)/\log\Lambda$, so the qubit overhead $2d^2$ grows as the square of the logarithm of the target: polylogarithmic, with a constant set by how far below threshold the hardware operates. At $\Lambda=10$ and $\varepsilon=10^{-12}$, $d=21$ and about $10^3$ physical qubits per logical qubit (Worked example 3).

### 10.7 The threshold theorem

The surface-code threshold is numerical. The theorem that fault-tolerant computation is possible in principle was proved with **concatenated** codes, and the argument is short. Use a distance-3 code such as Steane's, with fault-tolerant gadgets for every operation. An encoded operation fails only if at least two faults occur among the $R$ locations of its gadget, so its failure probability is at most $cp^2$, with $c\le\binom R2$ the number of harmful pairs. Now encode each physical qubit of the gadget in the same code again. The level-2 failure probability is $c(cp^2)^2$, and after $k$ levels

$$
p_k\ \le\ p_{\rm th}\Big(\frac{p}{p_{\rm th}}\Big)^{2^k},\qquad p_{\rm th}=\frac1c .
\tag{10.9}
$$

**Symbols**

- $p_k$: failure probability of a level-$k$ encoded operation.
- $c$: number of pairs of fault locations in a level-1 gadget that cause a logical error; $R$: number of locations in the gadget.

Below $p_{\rm th}$ the error falls double-exponentially in $k$, while the size of a gadget grows as $R^k$, only exponentially. To run $G$ gates with total failure probability $\epsilon$ needs $p_k\le\epsilon/G$, that is $2^k\ge\log(Gp_{\rm th}/\epsilon)/\log(p_{\rm th}/p)$, and the overhead per gate is $R^k=(2^k)^{\log_2R}$, a power of a logarithm.

**Threshold theorem** (Aharonov and Ben-Or; Kitaev; Knill, Laflamme and Zurek, 1996–98). If every operation fails independently with probability below a constant $p_{\rm th}$, an ideal circuit of $G$ gates can be simulated to accuracy $\epsilon$ by a noisy circuit of $G\cdot\mathrm{polylog}(G/\epsilon)$ gates.

Rigorous lower bounds on $p_{\rm th}$ for concatenated codes are of order $10^{-5}$ to $10^{-4}$ (Aliferis, Gottesman and Preskill 2006 proved $p_{\rm th}\ge2.7\times10^{-5}$ for what they call adversarial independent stochastic noise); the surface code's numerical 1 % is why it displaced them. Script 04 iterates the exact one-level failure probability of the Steane code and shows the flow to zero or to failure on either side of the fixed point.

The assumptions deserve as much attention as the conclusion. Errors must be local and at most weakly correlated in space and time. Operations must run in parallel, because idle qubits decay. Fresh ancillas must be supplied continuously, because error correction is a refrigerator that pumps entropy out through measured ancillas. Classical decoding must keep pace with the syndrome stream. And errors that leave the qubit subspace (leakage, atom loss) need separate treatment. Correlated bursts are the assumption most at risk in practice: the repetition-code experiment of Section 12 hit an error floor set by rare events affecting many qubits at once.

### 10.8 Fault-tolerant gates and magic states

By Eastin–Knill, some gate of a universal set must be done non-transversally. In the surface code the Clifford gates are performed by **lattice surgery** (measuring joint logical operators of adjacent patches by temporarily merging them; Horsman et al. 2012) or transversally where qubits can be moved. The $T$ gate is obtained by **state injection**, which consumes one copy of the **magic state**

$$
\lvert T\rangle=T\lvert+\rangle=\frac{\lvert0\rangle+e^{i\pi/4}\lvert1\rangle}{\sqrt2} .
$$

**Symbols**

- $\lvert T\rangle$: the magic state for the $T$ gate, a single-qubit state (dimensionless); $\lvert+\rangle=(\lvert0\rangle+\lvert1\rangle)/\sqrt2$.

Apply a CNOT from the data qubit, in state $\lvert\psi\rangle$, to the magic-state qubit and measure the latter in the $Z$ basis. Outcome 0 leaves $T\lvert\psi\rangle$ on the data qubit; outcome 1 leaves $T^\dagger\lvert\psi\rangle$ up to a global phase, repaired by the Clifford gate $S$ since $ST^\dagger=T$ (script 01 verifies both branches). A non-Clifford gate has been replaced by Clifford operations plus a resource state, which can be prepared offline and checked.

Magic states prepared directly are only as good as the physical gates. **Distillation** (Bravyi and Kitaev 2005) improves them using only Clifford operations. The 15-qubit punctured Reed–Muller code $[[15,1,3]]$ is special in having a transversal $T$. Fifteen noisy copies, each wrong with probability $p$, are consumed to apply that transversal gate; the code's checks are measured and the output is discarded if any fires. An error passes undetected only if it forms a logical operator, of which the lightest have weight 3, and there are 35 of those:

$$
p_{\rm out}=35\,p^3+O(p^4) .
\tag{10.10}
$$

**Symbols**

- $p$: error probability of each input magic state; $p_{\rm out}$: of the output state.

One round takes $10^{-3}$ to $3.5\times10^{-8}$ and a second to $1.5\times10^{-21}$, at 15 inputs per output per round. Through the 2010s these "factories" were estimated to consume most of the qubits of a fault-tolerant computer. Two developments changed that: optimised layouts (Litinski 2019), and **magic state cultivation** (Gidney, Shutty and Jones 2024), which grows a single high-fidelity $T$ state inside a surface-code patch with post-selection, at a reported cost comparable to a logical CNOT for output error rates down to about $10^{-9}$. The $T$ gate remains the costliest logical operation, which is why algorithm costs are quoted in $T$ or Toffoli counts.

### 10.9 Quantum LDPC codes

The surface code encodes one qubit per patch, and its overhead of $2d^2$ per logical qubit is a consequence of locality. For any stabiliser code with geometrically local checks in two dimensions (Bravyi, Poulin and Terhal 2010),

$$
k\,d^2\ \le\ C\,n .
\tag{10.11}
$$

**Symbols**

- $n,k,d$: physical qubits, logical qubits and distance; $C$: a constant of order one.

The surface code saturates it with $k=1$. To do better the checks must connect distant qubits. A **quantum low-density parity-check (qLDPC) code** keeps every check acting on a bounded number of qubits and every qubit in a bounded number of checks, but drops geometric locality. Hypergraph-product codes (Tillich and Zémor 2014) reach $k\propto n$ with $d\propto\sqrt n$. In 2021–22 Panteleev and Kalachev, and then Leverrier and Zémor and others, constructed "good" codes with both $k$ and $d$ proportional to $n$, settling a twenty-year-old question, and Gottesman (2014) had shown that such codes allow fault tolerance with constant, rather than polylogarithmic, space overhead.

The practical instance is IBM's bivariate bicycle code $[[144,12,12]]$ (Bravyi et al. 2024): 144 data and 144 check qubits protect 12 logical qubits, with weight-6 checks, each qubit coupled to six others (four neighbours and two long-range links), and a circuit-level threshold near 0.7 %. Twelve surface-code patches of the same distance would need $12\times(2\cdot12^2-1)=3444$ qubits, twelve times more. The price is long-range connectivity, harder logical gates, and decoders less mature than matching. Platforms with movable qubits (ions, atoms) get the connectivity for free; superconducting chips need multilayer wiring. The lowest factoring estimates of Section 12 rest on codes of this kind.

## 11. Hardware

A platform must supply long-lived qubits, one- and two-qubit gates, measurement and reset, all with errors below threshold, in parallel, at scale. The table collects representative published figures. Each row is a snapshot with its date; best values for different metrics were often not achieved on the same device.

| Platform | Qubit | Two-qubit error (date) | Two-qubit gate time | Coherence | Scale demonstrated | Connectivity |
|---|---|---|---|---|---|---|
| Superconducting circuits | transmon: anharmonic LC oscillator at 4–7 GHz, 10–20 mK ([Module 25](../25-many-body/README.md)) | 0.3 % average on Google's 105-qubit Willow (2024); below 0.1 % on the best couplers of IBM's Heron processors (2025) | 20–70 ns | $T_1\sim$ 70–300 µs | 100–160 qubits at these fidelities | fixed, nearest-neighbour in 2-D |
| Trapped ions | hyperfine or optical levels of Yb$^+$, Ba$^+$, Ca$^+$ in RF traps | $7.9\times10^{-4}$ on Quantinuum's 98-qubit Helios (2025); about $10^{-4}$ reported in few-qubit laboratory systems (2025) | 10 µs–1 ms, plus ion transport | seconds to minutes | 98 qubits | all-to-all, by shuttling ions |
| Neutral atoms | hyperfine levels of Rb, Cs, Sr, Yb in optical tweezers; gates through Rydberg blockade | 0.5 % (Evered et al. 2023); about 0.15 % (arXiv:2604.25987, 2026 preprint) | $\sim$200 ns for the gate; cycle times of order 1 ms with atom transport and readout | 1–10 s | 6100 atoms trapped (2025); circuits on up to 448 (2025) | reconfigurable by moving atoms |
| Photonics | a photon in two modes, or optical squeezed states | fusion-measurement fidelity 99.2 % on PsiQuantum's manufactured chipset (2025) | set by detector and switch speeds, ns | loss, not decoherence, is the error | component-level demonstrations; boson sampling with $10^2$ photons | arbitrary, by optical routing |
| Semiconductor spins | electron or hole spin in a Si or Ge quantum dot, or a donor nucleus | below 1 % (three groups, 2022) | 10–100 ns | $T_2^*\sim$ 1–100 µs, ms with echo, in $^{28}$Si | 6–12 qubits | nearest-neighbour |

Reading the table against Section 10: superconducting qubits are fast (a surface-code cycle of about 1 µs) but each has a few hundred microseconds of coherence and fixed wiring, so they are the natural home of the surface code and are limited by fabrication yield, wiring and cryogenics. Ions and atoms have the best coherence and connectivity, suiting qLDPC codes and transversal gates, with a clock 100 to 1000 times slower; a computation of $10^{10}$ logical operations then takes months instead of hours unless it is heavily parallelised. Photonic approaches have no idle decoherence and trivial networking but must reach fault tolerance through probabilistic fusion gates with loss per component of order $10^{-3}$. Spin qubits are the smallest (about 100 nm) and are made on the same lines as transistors, and are the least developed in number.

Three approaches aim to build protection into the qubit. **Cat qubits** store information in superpositions of coherent states of a driven oscillator ([Module 04](../04-harmonic-oscillator/README.md)), suppressing bit flips exponentially in photon number so that the code need only handle phase flips (demonstrations by Alice & Bob and by AWS, 2024–25). **Dual-rail and erasure qubits** convert the dominant errors into detectable erasures, which codes correct twice as efficiently (Section 10.3). **Topological qubits** based on Majorana zero modes ([Module 26](../26-topological-phases/README.md)) would have intrinsically protected Clifford gates; Microsoft's 2025 announcement of such a device was met with published criticism of the evidence, and as of 2026 no topological qubit with measured coherence and gate fidelity has been independently confirmed.

## 12. State of the art

Everything in this section is dated, and was checked against the cited papers or announcements in December 2026. "Preprint" means not yet peer reviewed at that date; "company-reported" means the only source is the organisation that did the work.

### 12.1 Quantum-advantage experiments and the classical replies

A **quantum advantage** (or supremacy) experiment performs some task, useful or not, beyond the reach of classical computers. The standard task is **random circuit sampling**: apply a random circuit and sample bit strings from the output distribution. Simulating an ideal circuit of this kind exactly is classically hard under plausible complexity assumptions (Section 2). Fidelity is estimated by the linear cross-entropy benchmark, which compares the samples with ideal probabilities computed classically, so it can be checked directly only where classical simulation is still feasible and is extrapolated beyond that.

| Date | Experiment | Claim | Classical reply |
|---|---|---|---|
| Oct 2019 | Google Sycamore, 53 superconducting qubits, 20 cycles (Arute et al., *Nature*) | 200 s against an estimated 10 000 years on a supercomputer | Tensor-network contraction produced samples of comparable fidelity in 15 h on 512 GPUs (Pan, Chen and Zhang 2022), and later work brought the classical cost below the experiment's own run time. The 2019 claim no longer stands |
| Dec 2020 | USTC Jiuzhang, Gaussian boson sampling, 76 detected photons (Zhong et al., *Science*) | sampling beyond classical reach | A classical algorithm exploiting photon loss reproduced the benchmarks of this and later photonic experiments (Oh et al. 2024) |
| Jun 2023 | IBM, 127-qubit kicked Ising dynamics with error mitigation (Kim et al., *Nature*) | expectation values beyond exact classical methods | Reproduced within weeks by tensor-network and sparse Pauli methods on modest hardware (Tindall et al. 2024; Begušić, Gray and Chan 2024) |
| Dec 2024 | Google Willow, 105 qubits, random circuit sampling | under 5 minutes against an estimated $10^{25}$ years | No classical reproduction reported as of this writing. The task has no known use |
| Mar 2025 | USTC Zuchongzhi 3.0, 83 qubits, 32 cycles (Gao et al., *Phys. Rev. Lett.*) | comparable in scale to Willow | As above |
| Mar 2025 | D-Wave annealer, quench dynamics of spin glasses (King et al., *Science*) | simulation beyond classical reach | Parts of the claim reproduced classically within weeks (Tindall et al.; Mauron and Carleo, 2025 preprints) |
| Oct 2025 | Google "Quantum Echoes": out-of-time-order correlators on Willow (*Nature*) | 13 000 times faster than the best classical algorithm tried; the output is an expectation value another quantum computer can check | Under examination |
| Jul 2026 | IBM hardware, three papers announced 30 July: with the University of Chicago (a structured variant of circuit sampling), with Algorithmiq (56-qubit operator-spreading dynamics) and with Qedma | advantage claims posted to an open "advantage tracker" inviting classical challenges | Open; no verdict as of December 2026 |

Two lessons hold regardless of how the open cases resolve. First, each claim is a comparison against the best classical algorithm known on the day, and classical algorithms improved by many orders of magnitude under the pressure of these experiments. Second, without error correction the advantage is confined to a window: noise makes the output distribution of a deep random circuit converge to uniform, and Aharonov et al. (2023) proved that random circuit sampling at a fixed noise rate per gate can be simulated classically in polynomial time asymptotically. None of these experiments computes anything of practical use, and none is relevant to cryptography.

### 12.2 Error correction: what has been demonstrated

- **Below-threshold surface-code memory.** Google's 2023 experiment found the distance-5 surface code marginally better than distance-3 (2.914 % against 3.028 % logical error per cycle). On the Willow processor (preprint August 2024, *Nature* 2025) the logical error per cycle fell by $\Lambda=2.14\pm0.02$ for each increase of the distance by two, reaching $(0.143\pm0.003)\,\%$ per cycle at distance 7 on 101 qubits. The distance-7 logical qubit lived $2.4\pm0.3$ times longer than the best physical qubit on the chip. A distance-5 code was decoded in real time with 63 µs average latency at a 1.1 µs cycle. Repetition codes up to distance 29 reached a floor near $10^{-10}$ per cycle set by correlated events occurring about once an hour.
- **Many logical qubits.** Harvard, MIT and QuEra operated up to 48 logical qubits on 280 neutral atoms with transversal entangling gates (Bluvstein et al., *Nature* 2024), then demonstrated the elements of a universal architecture on up to 448 atoms, including surface-code operation 2.14 times below threshold with atom-loss detection (preprint arXiv:2506.20661, June 2025; *Nature* **649**, 2026). QuEra, with Harvard and MIT, reported magic-state distillation on logical qubits (Sales Rodriguez et al., arXiv:2412.15165).
- **Logical operations better than physical ones.** Quantinuum and Microsoft reported logical two-qubit circuits on trapped ions with error rates far below the physical ones in 2024 (company-reported factors up to 800), using small codes with post-selection.
- **Larger suppression factors.** A Quantinuum preprint of October 2026 (arXiv:2610.24077) reports triangular colour codes of distance 3, 5 and 7 on the 98-qubit Helios processor with logical error per round falling from $5.5\times10^{-4}$ to $3.8\times10^{-5}$ to $5\times10^{-6}$, suppression factors of about 14 and 8 per step (the authors quote $\Lambda\approx12$), against Willow's 2.14. The distance-7 figure rests on a handful of observed logical failures, so its uncertainty is about a factor of two either way, and no logical gates were run at that distance. Not yet peer reviewed.

What had not been demonstrated at the end of 2026, as far as the sources checked for this module show: a logical qubit at the $10^{-10}$ to $10^{-12}$ error rates algorithms require; a fault-tolerant computation with more than a few tens of logical qubits and non-Clifford gates at useful depth; or any error-corrected computation that could not be simulated classically. The largest integers factored by running Shor's algorithm on real hardware are still 15 and 21, with circuits simplified using knowledge of the answer (Worked example 1); larger numbers reported as factored on quantum devices used other methods that are not known to scale.

### 12.3 Resource estimates for breaking public-key cryptography

A resource estimate compiles Shor's algorithm to a specific error-correcting code and hardware model and reports physical qubits and wall-clock time. Unless noted, the assumptions are a physical error rate of $10^{-3}$, a 1 µs code cycle and a 10 µs classical reaction time, which is a superconducting-style machine somewhat better than Willow.

**Factoring a 2048-bit RSA modulus**

| Year | Authors | Physical qubits | Run time | Basis |
|---|---|---|---|---|
| 2012 | Fowler et al. | about $10^9$ | about 1 day | surface code, early arithmetic |
| 2019 | Gidney and Ekerå (*Quantum* 2021) | $2\times10^7$ | 8 hours | surface code, lattice surgery; about $3\times10^9$ Toffolis, a bit over $3n$ logical qubits |
| 2025 | Gidney (arXiv:2505.15917) | under $10^6$ | under a week | approximate residue arithmetic (after Chevignard, Fouque and Schrottenloher), yoked surface codes for idle storage, magic-state cultivation; $6.5\times10^9$ Toffolis, under 1600 logical qubits |
| 2026 | Webster et al., "Pinnacle" (arXiv:2602.11457, preprint) | under $10^5$ | not stated in the abstract; about a month according to secondary reports | qLDPC codes, which need long-range connectivity |
| 2026 | Cain et al. (arXiv:2603.28627, preprint) | $1.0\times10^5$ atoms, or $1.1$–$1.4\times10^4$ | 97 days for the larger machine; for the smaller ones no figure in days is given in the text, only "roughly two orders of magnitude longer" than the paper's 10-day elliptic-curve run, that is, years | neutral atoms, 1 ms cycle, high-rate qLDPC codes, reconfigurable connectivity; described by the authors as preliminary |
| 2026 | Alice & Bob (arXiv:2610.37839, company-reported preprint, October) | about $2.3\times10^4$ cat qubits | about 3 days | noise-biased cat qubits with LDPC-type codes; assumes phase-flip errors of $5\times10^{-4}$ per operation and no bit flips, on a platform whose largest error-correction demonstration so far has about a dozen cat qubits |

**256-bit elliptic-curve discrete logarithm** (the P-256 and secp256k1 curves)

| Year | Authors | Resources | Basis |
|---|---|---|---|
| 2017 | Roetteler, Naehrig, Svore and Lauter | 2330 logical qubits, $1.3\times10^{11}$ Toffolis | first detailed circuits |
| 2023 | Litinski | about $5\times10^7$ Toffolis per key | improved arithmetic, photonic architecture |
| 2023 | Gouzien et al. (*Phys. Rev. Lett.*) | 126 133 cat qubits, 9 hours | repetition-code cat qubits |
| 2026 | Babbush et al., Google (arXiv:2603.28846) | under 1200 logical qubits and $9\times10^7$ Toffolis, or under 1450 and $7\times10^7$; under $5\times10^5$ physical qubits, minutes of run time | surface code. The circuits were withheld and a zero-knowledge proof of the counts published |
| 2026 | Cain et al. (preprint) | about 26 000 atoms; "a few days" in the abstract, 10 days in the main text | neutral atoms, as above |

The trend over fourteen years is a reduction by three to four orders of magnitude in qubit count, almost all of it from algorithms and codes and none from changed hardware assumptions. The remaining gap is still large: the estimates need $10^5$ to $10^6$ physical qubits at $10^{-3}$ error sustaining $10^8$ to $10^{10}$ non-Clifford gates, and the best demonstrated processors have about $10^2$ qubits at that error rate and logical circuits of tens of gates. The sub-$10^5$ estimates assume connectivity, decoders and logical gate schemes that have not been demonstrated at scale; they show what is not ruled out. No credible public estimate of *when* such a machine will exist can be derived from physics alone, which is why the security community plans by deadlines instead (Section 13).

## 13. Cryptographic consequences

### 13.1 What Shor's algorithm breaks, and why

Public-key cryptography in use before 2024 rests on two problems, and Section 5 solves both in polynomial time.

| Primitive | Used for | Hard problem | Quantum attack |
|---|---|---|---|
| RSA (encryption, signatures) | TLS certificates, code signing, S/MIME, older key transport | factoring $N=pq$ | Shor, Section 5.2 |
| Finite-field Diffie–Hellman, DSA, ElGamal | key agreement (IKE, older TLS), signatures | discrete logarithm in $\mathbb Z_p^*$ | Shor, Section 5.3 |
| Elliptic-curve Diffie–Hellman (X25519, P-256) | key agreement in TLS 1.3, SSH, Signal, WireGuard | discrete logarithm on an elliptic curve | Shor, Section 5.3 |
| ECDSA, EdDSA (Ed25519), Schnorr, BLS | certificates, code signing, cryptocurrencies | discrete logarithm on an elliptic curve | Shor, Section 5.3 |
| AES, ChaCha20; SHA-2, SHA-3; HMAC | bulk encryption, hashing, authentication | none with exploitable structure | Grover only, Section 13.2 |

The reason is structural. RSA and discrete-logarithm systems all hide a secret in the period of a function on an abelian group, and the quantum Fourier transform finds periods. The break is total: the private key is recovered from the public key alone.

Three quantitative points follow from Section 5.2.

*Larger keys do not help.* The attack costs $O(n^3)$ gates and $O(n)$ qubits. Doubling an RSA modulus to 4096 bits raises the quantum cost by a factor of about 8 in gates and 2 in qubits, while slowing every legitimate operation. No key size is both usable and safe.

*Elliptic curves fall first.* Classically, a 256-bit curve and a 3072-bit RSA modulus both offer about 128-bit security, because the best attack on a curve is generic ($\sqrt q\approx2^{128}$ group operations) while factoring is sub-exponential. Shor's algorithm depends only on the bit length of the group, so the curve's short keys become a weakness: the 2026 estimates put it at about 70 times fewer Toffoli gates than RSA-2048.

*Speed matters for signatures.* An attacker who needs days per key can decrypt recorded traffic but cannot forge a signature inside a live protocol run. An attacker who needs minutes can. The Google estimate of minutes for a 256-bit curve is why that paper discusses interception of cryptocurrency transactions between broadcast and confirmation.

### 13.2 What Grover's algorithm does and does not do

Symmetric ciphers and hash functions have no periodic structure, and the only known generic quantum attack is the search of Section 6. Recovering a $k$-bit key from known plaintext takes $(\pi/4)2^{k/2}$ sequential evaluations of the cipher in superposition. The folklore that "Grover halves the key length" turns AES-128 into a 64-bit cipher on paper. It does not in practice, for the three reasons of Section 6.2.

1. *The iterations are sequential.* $2^{64}$ is small for a parallel classical attack, but it is $1.4\times10^{19}$ coherent, error-corrected executions of the AES circuit *in series*. At one iteration per microsecond, which is far faster than any proposed fault-tolerant machine could evaluate AES, that is $4.6\times10^5$ years (Worked example 2).
2. *Parallelism is nearly useless.* By (6.6), $S$ machines gain $\sqrt S$. Finishing in one year needs $2\times10^{11}$ machines.
3. *The constant is large.* Each iteration is a reversible AES evaluation on about 3000 logical qubits for AES-128 (Grassl et al. 2016), under full error correction.

NIST's security categories express this by bounding the circuit depth an attacker can run: key search on AES-128 is costed at $2^{170}/\text{MAXDEPTH}$ quantum gates, with MAXDEPTH between $2^{40}$ and $2^{96}$, so between $2^{130}$ and $2^{74}$ gates, against $2^{143}$ classical gates. NIST continues to treat AES-128 as secure; the NSA's CNSA 2.0 suite requires AES-256, where Grover's $2^{128}$ sequential iterations are out of reach under any assumption.

For hash functions, Grover finds preimages of an $n$-bit hash in $2^{n/2}$ iterations: $2^{128}$ for SHA-256. For collisions, the Brassard–Høyer–Tapp algorithm uses $O(2^{n/3})$ queries but needs a quantum-accessible memory of the same size, and when hardware is costed realistically it does not beat the classical parallel collision search at $2^{n/2}$ (Bernstein 2009). SHA-256 and SHA-3 are unaffected in practice; SHA-384 is the conservative choice. Protocols built only from symmetric primitives, and hash-based signatures, survive.

### 13.3 Harvest now, decrypt later

The threat to confidentiality does not wait for the quantum computer. Ciphertext recorded today, with the key agreement that protected it, can be stored and decrypted when the machine exists. Mosca's inequality states when that matters:

$$
x+y>z\quad\Longrightarrow\quad\text{data are exposed} .
\tag{13.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $x$ | security shelf-life: how long the data must remain confidential | years |
| $y$ | migration time: how long until the system protecting them is quantum-safe | years |
| $z$ | time until a cryptographically relevant quantum computer exists | years |

$x$ and $y$ are properties of an organisation and can be known. $z$ cannot, and the correct response to Section 12.3 is to treat it as a distribution with real weight in the 2030s. The inequality separates the two halves of the problem. For **confidentiality**, exposure begins when the data are transmitted, so key agreement must migrate first and soonest for data with long $x$: health and genomic records, state and commercial secrets, anything subject to multi-decade retention. For **authentication**, a signature only needs to resist forgery while it is being relied on, so signatures can migrate later, except where they are long-lived: firmware and code-signing roots, legal archives, and blockchain addresses whose public keys are exposed.

### 13.4 Post-quantum cryptography

**Post-quantum cryptography (PQC)** runs on classical computers and is built on problems with no known efficient quantum algorithm. The families differ in what they assume.

*Lattices.* The **learning with errors** problem (Regev 2005): given a random matrix and a noisy linear image of a secret,

$$
\mathbf b=A\mathbf s+\mathbf e\pmod q ,
\tag{13.2}
$$

find $\mathbf s$.

**Symbols**

- $A$: public uniformly random matrix over $\mathbb Z_q$; $q$: a modulus (3329 in ML-KEM).
- $\mathbf s$: secret vector with small entries; $\mathbf e$: error vector with small entries; $\mathbf b$: public vector.

Without $\mathbf e$ this is Gaussian elimination. With it, it is a closest-vector problem on a lattice, for which the best known classical and quantum algorithms take time exponential in the dimension. Geophysicists will recognise an inverse problem made deliberately ill-posed by noise that defeats rounding. **Module-LWE** replaces integers by polynomials in $\mathbb Z_q[x]/(x^{256}+1)$ to shrink keys; the module rank (2, 3 or 4) sets the security level. Its companion **Module-SIS** (short integer solution) asks for a short nonzero vector $\mathbf z$ with $A\mathbf z=0\pmod q$ over the same ring; forging an ML-DSA signature requires solving it, while recovering the signing key requires Module-LWE. Regev's worst-case to average-case reduction gives asymptotic confidence. Concrete parameters are set by estimating the cost of lattice-reduction attacks, with a margin, and the extra algebraic structure of module lattices is an additional assumption. The relevant non-abelian hidden subgroup problem (Section 5.3) remains unsolved.

*Hash-based signatures* assume only that a hash function resists preimage and collision attacks, which every other signature scheme also needs. They are the most conservative option and have large signatures. Stateful variants (LMS, XMSS; NIST SP 800-208, 2020) are small and fast but fail catastrophically if a one-time key is reused.

*Codes.* Decoding a random linear code is NP-hard, and McEliece's 1978 system built on it has withstood every attack since; its public keys are hundreds of kilobytes. HQC uses quasi-cyclic codes for smaller keys.

**The NIST standards and their status (December 2026)**

| Standard | Algorithm (origin) | Type | Basis | Status | Example sizes (security category) |
|---|---|---|---|---|---|
| FIPS 203 | ML-KEM (CRYSTALS-Kyber) | key encapsulation | Module-LWE | final, 13 August 2024 | ML-KEM-768 (category 3): public key 1184 B, ciphertext 1088 B |
| FIPS 204 | ML-DSA (CRYSTALS-Dilithium) | signature | Module-LWE and Module-SIS | final, 13 August 2024 | ML-DSA-65 (category 3): public key 1952 B, signature 3309 B |
| FIPS 205 | SLH-DSA (SPHINCS+) | signature | hash functions only | final, 13 August 2024 | SLH-DSA-128s (category 1): public key 32 B, signature 7856 B |
| FIPS 206 | FN-DSA (Falcon) | signature | NTRU lattices | draft submitted for approval August 2025; no final standard found as of this writing | Falcon-512 (category 1): signature about 666 B |
| FIPS 207 (planned) | HQC | key encapsulation | quasi-cyclic codes | selected 11 March 2025 as a non-lattice backup to ML-KEM; draft pending, final expected 2027 | larger than ML-KEM |

For comparison, an X25519 public key is 32 bytes and an Ed25519 signature 64. NIST's process for additional signatures advanced nine candidates to a third round on 14 May 2026. Supporting documents are SP 800-227 on key encapsulation (September 2025) and NIST IR 8547 on the transition (final 27 October 2026).

**Attacks on candidates, as a caution.** The standards are young, and three candidates failed late.

- **SIKE**, an isogeny-based key exchange that reached NIST's fourth round, was broken in July 2022 by Castryck and Decru with a classical attack that recovered keys in about an hour on one processor core. The underlying idea had been in the mathematical literature since 1997.
- **Rainbow**, a multivariate signature scheme and third-round finalist, was broken in February 2022 by Beullens: key recovery in a weekend on a laptop.
- **HAWK**, a lattice signature candidate in the 2026 third round, was withdrawn by its authors on 29 July 2026 after an attack, reported by NIST as discovered by an AI model, that roughly halved the lattice dimension an attacker must reduce.

None of these touched the standardised schemes, whose underlying problems have been studied for longer. They are the reason for three engineering practices. **Hybrid** key agreement runs a classical and a post-quantum scheme together and derives the key from both, so that it is secure if either holds; hybrids of X25519 with a lattice scheme (ML-KEM-768 in TLS 1.3) are what browsers, OpenSSH and messaging protocols deployed from 2022–24 onward. **Diversity**: HQC and SLH-DSA were standardised because they do not rest on lattices. **Crypto-agility**: systems should be able to replace an algorithm without redesign. Implementation attacks (timing and power side channels, of which several were found in early ML-KEM implementations) are a separate and continuing concern.

**Migration timelines set by agencies** (as published; check the primary documents before relying on a date)

| Authority | Requirement |
|---|---|
| United States, NSM-10 (2022) | goal of mitigating as much of the quantum risk as is feasible in federal systems by 2035 |
| United States, Executive Order 14412 (22 June 2026) | federal high-value assets and high-impact systems to use post-quantum key establishment by the end of 2030 and post-quantum signatures by the end of 2031 |
| NIST IR 8547 (draft November 2024, final 27 October 2026) | the draft proposed deprecating 112-bit-security RSA and elliptic-curve schemes after 2030 and disallowing all quantum-vulnerable public-key schemes after 2035. NIST's announcement says the final report supports the Executive Order's 2030 and 2031 dates and keeps 2035 as the overall target. A secondary summary reports that the final text extends the post-2030 deprecation to every approved strength (including P-256, P-384 and RSA-3072) and permits hybrid key establishment in which at least one component is approved; I have not checked those two points against the report itself |
| NSA, CNSA 2.0 (2022, updated) | national security systems: ML-KEM-1024, ML-DSA-87, AES-256, SHA-384 or SHA-512, and LMS or XMSS for firmware; new acquisitions compliant from 2027, with mandatory use phased in by about 2030–33 depending on system type |
| Australia, ASD Information Security Manual (guidance of December 2024, restated 2025) | cease using RSA, Diffie–Hellman, ECDH and ECDSA by the end of 2030; hybrids neither recommended nor prohibited |
| United Kingdom, NCSC (March 2025) | discovery and a migration plan by 2028; highest-priority migrations by 2031; complete by 2035 |
| European Union, coordinated roadmap (June 2025) | member states to begin by the end of 2026; high-risk use cases by the end of 2030; as much as feasible by 2035 |

Key agreement is the easy half: a hybrid exchange adds about a kilobyte in each direction to a handshake and was deployed in browsers without user action. Signatures are the hard half. Certificate chains with several multi-kilobyte signatures, constrained devices, and hardware roots of trust with twenty-year lifetimes are where migration effort concentrates.

### 13.5 Quantum key distribution versus post-quantum cryptography

Quantum key distribution ([Module 15](../15-entanglement-theory/README.md), Section 9) and PQC answer the same threat by opposite means, and each side has a real argument.

*The case for QKD.* Its security rests on physics and not on a conjecture about the hardness of a mathematical problem. A recorded QKD exchange cannot be attacked later by a better algorithm or a larger computer, so it defeats harvest-now-decrypt-later categorically, including against discoveries nobody anticipates; Section 13.4 shows such discoveries do happen. Authentication of the classical channel, which QKD needs, only has to hold at the time of the exchange.

*The case against relying on it.* QKD solves key agreement only. It provides no signatures, and it must itself be authenticated, with a pre-shared key or with post-quantum signatures, so it cannot replace PQC. It needs dedicated optical hardware and a direct optical path; distance without trusted intermediate nodes is limited by loss ([Module 15](../15-entanglement-theory/README.md), eq. 9.5), and trusted nodes reintroduce the classical security problem. Its proofs cover an idealised device, while deployed systems have been broken through detector and source side channels. An adversary can deny service by disturbing the channel. And it does not address stored data, software updates, or any endpoint.

*Where authorities stand.* The NSA does not approve QKD for national security systems. The UK NCSC does not endorse it for government or military use. A joint position paper of the French, German, Dutch and Swedish agencies (January 2024) judges it suitable only for niche use cases at present and gives priority to PQC migration. China, the EU (through its EuroQCI programme), Japan and South Korea are nonetheless building QKD networks, on the argument that for the highest-value links a physical-layer defence in depth is worth its cost.

A fair summary: the two are not substitutes. PQC is necessary for everyone, deployable in software, and rests on assumptions that are plausible and young. QKD is an optional additional layer for point-to-point links whose owners can afford it and want insurance against the failure of those assumptions; combining a QKD key with a PQC key, so that an attacker must break both, is the configuration its serious advocates propose. For an organisation deciding where to spend effort in 2026, the inventory of cryptography in use and the migration of key agreement come first.

## Worked examples

### Worked example 1: factoring 15 and 21 by order finding

These are the two numbers that have been factored by Shor's algorithm on real hardware: 15 with seven nuclear spins in a molecule (Vandersypen et al. 2001) and with five trapped ions (Monz et al. 2016), and 21 with photons (Martín-López et al. 2012).

*$N=15$, $a=7$.* Powers of 7 modulo 15: $7,4,13,1$. So $r=4$. With $n=4$ work qubits and $t=2n+1=9$ counting qubits, $2^t=512$ is a multiple of $r$, and by (4.4) the outcome is exactly $m\in\{0,128,256,384\}$, each with probability $\tfrac14$, corresponding to $s/r=0,\tfrac14,\tfrac12,\tfrac34$. Outcomes 128 and 384 give denominator 4. Outcome 256 gives $\tfrac12$, denominator 2, and $7^2=4\ne1$, so it is rejected; outcome 0 gives nothing. One run succeeds with probability $\tfrac12=\phi(4)/4$. Then $a^{r/2}=7^2\equiv4$, and $\gcd(4-1,15)=3$, $\gcd(4+1,15)=5$.

*$N=21$, $a=2$.* Powers of 2 modulo 21: $2,4,8,16,11,1$. So $r=6$, which does not divide $2^t$, and the peaks have width. With $n=5$, $t=11$, $2^t=2048$, the six peaks sit at $2048s/6=0,\ 341.3,\ 682.7,\ 1024,\ 1365.3,\ 1706.7$. The nearest integers $341,683,1365,1707$ each occur with probability 0.114 and the exact ones $0,1024$ with 0.167, in total 0.79, the rest being leakage into neighbouring bins. Suppose the measurement returns $m=1707$. The continued fraction is

$$
\frac{1707}{2048}=\cfrac{1}{1+\cfrac{1}{5+\cfrac{1}{170+\cfrac12}}},\qquad\text{convergents }\ \frac11,\ \frac56,\ \frac{851}{1021},\ \frac{1707}{2048} .
$$

The last convergent with denominator below 21 is $\tfrac56$, so $r=6$, confirmed by $2^6=64\equiv1$. Then $2^3=8$, $\gcd(7,21)=7$ and $\gcd(9,21)=3$. Had the outcome been $m=683$, the convergents $\tfrac12,\tfrac13$ give denominator 3, and $2^3\ne1$: the run fails because $s=2$ shares a factor with $r$. A second failed run returning $m=1024$ gives denominator 2, and $\operatorname{lcm}(3,2)=6$ recovers $r$. Script 01 finds a single-run success probability of 0.328, close to $\phi(6)/6=\tfrac13$.

The 21 experiment used one recycled counting qubit and a compiled work register, and the 15 experiments used circuits simplified with knowledge of the answer's structure. Neither is evidence about scaling. They are demonstrations that the pieces work.

### Worked example 2: Grover's algorithm against an AES-128 key

*Given.* One plaintext–ciphertext pair identifies a 128-bit key uniquely, so $N=2^{128}$, $M=1$. Assume, generously, that one Grover iteration (a full reversible AES evaluation, its inverse, and the reflection, all error-corrected) takes $t_{\rm iter}=1$ µs.

*Sequential attack.* By (6.4), $k_{\rm opt}=(\pi/4)\,2^{64}=1.45\times10^{19}$ iterations, taking $1.45\times10^{13}$ s $=4.6\times10^5$ years on one machine.

*Parallel attack.* By (6.6), $S$ machines take $4.6\times10^5/\sqrt S$ years. To finish in one year, $S=(4.6\times10^5)^2=2.1\times10^{11}$ quantum computers, each with several thousand logical qubits. A classical brute-force attack with the same number of processors would be $2.1\times10^{11}$ times faster than one processor; the quantum attack is $4.6\times10^5$ times faster than one quantum processor.

*With a depth limit.* If no machine can run more than $2^{40}$ iterations coherently, each must search a space of $2^{80}/(\pi/4)^2$, so $2^{47.3}$ machines are needed and the total work is $2^{87.3}$ iterations, against $2^{63.7}$ for the unconstrained sequential attack. Limiting depth by a factor $f$ multiplies total work by $f$.

*AES-256.* $k_{\rm opt}=2.7\times10^{38}$ iterations, $8.5\times10^{24}$ years at the same rate.

The comparison with Section 12.3 is the point: the same hypothetical machine that breaks RSA-2048 in a week makes no impression on AES-128.

### Worked example 3: from a measured suppression factor to the size of a logical qubit

*Given.* Google's Willow experiment measured $\varepsilon_7=1.43\times10^{-3}$ per cycle at distance 7 and $\Lambda=2.14$ per increase of $d$ by 2.

*Extrapolation.* From (10.8), $\varepsilon_d=\varepsilon_7\,\Lambda^{-(d-7)/2}$. A target $\varepsilon$ needs $(d-7)/2\ge\ln(\varepsilon_7/\varepsilon)/\ln\Lambda$ steps.

| Target $\varepsilon$ per cycle | Steps | Distance $d$ | Physical qubits $2d^2-1$ |
|---|---|---|---|
| $10^{-6}$ | $\lceil9.55\rceil=10$ | 27 | 1457 |
| $10^{-12}$ | $\lceil27.7\rceil=28$ | 63 | 7937 |

At $\Lambda=2.14$ a logical qubit good enough for a factoring computation costs about 8000 physical qubits, and a thousand of them 8 million.

*What better hardware buys.* If the physical error rate is halved, $\Lambda\approx p_{\rm th}/p$ doubles to about 4.3, the number of steps to $10^{-12}$ falls to $\lceil21.1/1.46\rceil=15$ (starting from the same $\varepsilon_7$, which is pessimistic), $d=37$, and the cost is 2737 qubits. At $\Lambda=10$ with prefactor $A=0.1$, (10.8) gives $\varepsilon_d=0.1\times10^{-(d+1)/2}$ and $d=21$, 881 qubits. The overhead depends on the *logarithm* of $\Lambda$ in the denominator, so each factor of two in physical error near threshold is worth a factor of several in qubits. This is why the resource estimates of Section 12.3 assume $p=10^{-3}$, three times better than Willow's two-qubit gates, and why Gidney's 2025 estimate uses $d=25$ patches of $2(d+1)^2=1352$ qubits.

### Worked example 4: phase estimation for the nitrogenase cofactor

*Given.* The FeMoco active-space Hamiltonian of Reiher et al. in the tensor-hypercontraction representation has $\lambda=306\,E_h$ (J. Lee et al. 2021). Target: chemical accuracy, $\epsilon=1.6\times10^{-3}\,E_h$.

*Walk steps.* Phase estimation on the qubitised walk operator resolves energy $\epsilon$ with about $\pi\lambda/2\epsilon=\pi\times306/(2\times1.6\times10^{-3})=3.0\times10^5$ applications of the block encoding. This is the Heisenberg-limited count: the total phase accumulated, $\lambda/\epsilon$, is the inverse of the fractional resolution.

*Gates.* The published total of $5.3\times10^9$ Toffolis then implies of order $10^4$ Toffolis per block encoding, spent mostly on loading the Hamiltonian coefficients from a classical table into superposition. With 2142 logical qubits and the hardware model of Section 12.3, the authors arrive at about four million physical qubits and four days.

*Compare a variational estimate.* By Section 9, sampling the same energy to the same precision costs of order $(\lambda/\epsilon)^2\approx4\times10^{10}$ circuit repetitions per energy evaluation if $\lambda$ is used as the scale of the estimator's standard deviation (grouping and tighter variance bounds reduce this by one to two orders of magnitude). The square is the price of not having long coherent circuits.

*Caveat.* The count assumes an initial state with order-one overlap with the ground state. For FeMoco that assumption is unproven (Section 7.3).

### Worked example 5: auditing the 2025 estimate for RSA-2048

*Given* (Gidney 2025): $6.5\times10^9$ Toffoli gates expected in total over an expected 9.2 runs of 12.07 hours each (each run yields the factors only with some probability, so several are expected); 1537 logical qubits including idle ones (1399 in the algorithm's own count); surface-code patches of distance 25 for active qubits; 897 864 physical qubits; cycle time 1 µs; target logical error $10^{-15}$ per logical qubit per cycle.

*Patch size.* $2(d+1)^2=2\times26^2=1352$ physical qubits per active logical qubit, as the paper states.

*Toffoli rate.* $9.2\times12.07$ h $=111$ h $=4.6$ days $=4.0\times10^5$ s, so the average rate is $6.5\times10^9/4.0\times10^5=1.6\times10^4$ Toffolis per second, one every 62 µs, or 62 code cycles. The design has only six magic-state factories, which between them deliver one Toffoli-equivalent (CCZ) state roughly every 25 µs, so the pace is set mainly by magic-state supply and by the layout of lattice-surgery operations, not by qubit count alone.

*Error budget.* One run lasts $12.07\times3600/10^{-6}=4.3\times10^{10}$ cycles. With 1537 logical qubits at $10^{-15}$ per qubit per cycle, the expected number of logical errors per run is $1537\times4.3\times10^{10}\times10^{-15}=0.067$, so $e^{-0.067}=93.5\,\%$ of runs are clean. The paper rounds the qubit count up to 1600, giving $6.9\times10^{13}$ qubit-cycles and 93.3 %, and dividing 4.63 days by that fraction gives its headline 4.96 days. This is the calculation that fixes the code distance.

*Space-time volume.* 2019: $2\times10^7$ qubits $\times$ 8 h $=6.7\times10^6$ qubit-days. 2025: $10^6$ qubits $\times$ 5 days $=5\times10^6$ qubit-days. The twenty-fold reduction in qubits was bought almost entirely with time: the space-time volume fell by a quarter. That trade is available because the attacker of Section 13.3 is patient.

## Applications

**Cryptographic migration** is the application already under way, and it is driven by a machine that does not exist. Section 13 is the practical content. For an Earth-science organisation the exposure is the ordinary one (remote access, data transfer, software distribution) plus two specific items: long-lived proprietary data such as exploration surveys, to which Mosca's inequality applies with large $x$; and field instruments with decade-long lifetimes that authenticate their data with digital signatures, as stations of treaty-verification seismic networks do, where the signature scheme is fixed in hardware.

**Quantum simulation.** Analogue simulators (hundreds of neutral atoms in Rydberg arrays, ion chains, ultracold atoms in optical lattices; [Module 25](../25-many-body/README.md)) already study dynamics of spin and Hubbard models in regimes that challenge classical methods, without error correction and without universality. Digital simulation of chemistry (nitrogenase, cytochrome P450, battery cathode materials) and of lattice gauge theories awaits machines with $10^3$ logical qubits and $10^9$ to $10^{10}$ Toffoli gates.

**Mineral physics.** The first-principles calculations behind equations of state, elasticity and transport of mantle and core materials are electronic-structure problems of the type of Section 7.3. Density functional theory ([Module 11](../11-identical-particles/README.md)) handles most of them, and is least reliable for strongly correlated iron-bearing phases, where spin transitions and partially filled $d$ shells matter. These are candidates for quantum simulation in principle. I know of no published resource estimate for a geophysical material, and the initial-state caveat applies.

**Seismic imaging and inversion.** No quantum advantage is established or, on the analysis of Section 8.3, likely to be exponential. Claims to the contrary should be checked against the four conditions listed there.

**Certified randomness and verification.** Random circuit sampling has one proposed use, generating random numbers whose freshness is certified by the classical hardness of the sampling task ([Module 15](../15-entanglement-theory/README.md), Applications).

**Error correction beyond computing.** Stabiliser codes are used in proposals for error-corrected sensing ([Module 17](../17-quantum-metrology-sensing/README.md)), in entanglement distillation for repeaters ([Module 15](../15-entanglement-theory/README.md)), and as models of topological order ([Module 26](../26-topological-phases/README.md)) and of holographic duality ([Module 28](../28-curved-spacetime-holography/README.md)).

## Computational lab

Run each script from the repository root, for example `.venv/bin/python modules/16-quantum-computation/code/01_statevector_simulator.py`. Each asserts its results against the equations of the text.

**`01_statevector_simulator.py`** is a complete statevector simulator in about forty lines: the state is a rank-$n$ tensor and a gate is one tensor contraction. It checks the gate identities of Section 1, the seven-$T$ decomposition of the Toffoli gate, $T$-gate teleportation from a magic state, Deutsch–Jozsa, the QFT circuit against (4.1) and its product form (4.2) for every basis state, the phase-estimation distribution against (4.4) and the bound (4.5), and then runs order finding for $N=15$ and $N=21$ with the modular exponentiation as controlled permutations and the continued-fraction step on sampled outcomes.

![Phase estimation outcome distribution against the Dirichlet kernel; failure probability against extra counting qubits; order-finding distribution for N = 21](figures/qft_phase_estimation_shor.png)

*Left:* the simulated 6-bit phase estimation of $\varphi=0.3183$ against (4.4); the best outcome has probability 0.62. *Centre:* worst-case probability of missing by more than $2^{-4}$ against the number of extra counting qubits, with the bound behind (4.5); each extra qubit halves the failure probability. *Right:* the outcome distribution of order finding for $N=21$, $a=2$, with peaks at multiples of $2^{11}/6$ of two heights (0.167 where the multiple is an integer, 0.114 where it is not). Try: $N=35$ with $a=2$ (17 qubits); replace the final QFT by the one-qubit semiclassical version; add a depolarising error after each gate and watch the peaks sink into a uniform background.

**`02_grover_search.py`** runs Grover's circuit on 10 qubits, samples 2000 measurements after each iteration for $M=1,4,16$ marked items and compares with (6.3); fits the $(\pi/4)\sqrt N$ law; evaluates the two quantities of the optimality proof on Grover's own run ($D_k\le4k^2$, and $D\ge0.42N$ at success); checks (6.6) by splitting a $2^{12}$-item search among 1, 4, 16 and 64 simulated machines (iterations per machine 50, 25, 12, 6; total work growing as $\sqrt S$); and computes the key-search numbers of Worked example 2.

![Sampled Grover success probability against theory for three numbers of marked items; query counts against search-space size with the lower bound; time to find an AES-128 key against number of machines](figures/grover.png)

*Left:* sampled success frequencies on the curve $\sin^2[(2k+1)\theta]$, including the decline after the optimum. *Centre:* optimal query count against $N$, between the classical $(N+1)/2$ and the lower bound $\sqrt{cN}/2$. *Right:* time to find an AES-128 key against the number of machines; the horizontal line is one year. Try: implement amplitude estimation by phase estimation on $\mathcal G$ using script 01; find the expected number of queries when $M$ is unknown.

**`03_trotter_phase_estimation_conditioning.py`** builds an 8-spin Heisenberg chain with $J/h=1$ kHz, measures first- and second-order Trotter errors against the exact propagator and checks them against (7.2) and (7.3); computes what phase estimation returns when started from the Néel state; shows the $\tau^2$ bias of a Trotterised energy; and checks the condition number of the discrete Laplacian used in Section 8.3.

![Trotter error against number of steps with commutator bounds; phase-estimation spectrum from the Néel state; condition number of the discretised Laplacian against problem size](figures/trotter_qpe_conditioning.png)

*Left:* errors fall as $1/r$ and $1/r^2$, below the bounds by factors of 9 and 4. *Centre:* phase estimation samples the spectrum with weights $\lvert\langle E_j\vert\phi\rangle\rvert^2$ (red); the ground state at $-3.37$ kHz has weight 0.13, and two excited states have more (0.22 at $-2.98$ kHz). *Right:* $\kappa\propto N^{2/d}$. Try: a fourth-order Suzuki formula; a longer chain with a matrix-free propagator; an initial state improved by a few variational layers, and its effect on the ground-state weight.

**`04_error_correction_thresholds.py`** treats three codes. For the repetition code it compares Monte Carlo with (10.2). For the Steane code it builds the code space, verifies (10.4) for all single-qubit errors and the transversal gates of Section 10.5, enumerates all $4^7$ Pauli errors to obtain the exact failure probability under depolarising noise, and iterates it to show concatenation. For the rotated surface code at $d=3,5,7$ it computes the exact failure probability of optimal decoding under independent $X$ errors, by a Walsh–Hadamard transform over the $2^{(d^2+1)/2}$ classes of errors, cross-checks by sampling, and confirms that the exact values lie below the counting bound (10.7).

![Repetition-code failure probability; Steane code with concatenation; surface code d = 3, 5, 7 under code-capacity noise](figures/qec_thresholds.png)

*Left:* repetition code, all distances crossing at $p=\tfrac12$. *Centre:* the Steane code helps only below its pseudo-threshold $p^*=0.081$ for this idealised noise (leading behaviour $P_L=16.3\,p^2$); each further level squares the improvement. *Right:* surface-code curves cross near 9.3 % ($d=3,5$) and 9.9 % ($d=5,7$), approaching 10.9 % from below; at $p=1\,\%$ each step in distance gains a factor 6.4. These are code-capacity numbers: with noisy gates and measurements the threshold is ten times lower. Try: depolarising noise with correlated $X$ and $Z$ decoding; biased noise on a rectangular patch; a phenomenological model with repeated noisy syndrome measurement on the repetition code.

## Common pitfalls

- **"A quantum computer tries all answers in parallel."** It prepares a superposition of all inputs, from which a measurement returns one. Speed-ups come from interference arranged by problem structure (periodicity for Shor, a two-dimensional rotation for Grover). Where there is no structure the gain is at most quadratic, provably.
- **Qubit counts without error rates mean little.** A thousand qubits at 1 % error cannot run a circuit of a thousand gates. The useful numbers are two-qubit error, $\Lambda$, and the number of logical operations demonstrated.
- **Physical and logical qubits differ by a factor of $10^2$ to $10^4$.** "RSA-2048 needs about 1500 qubits" and "needs a million qubits" are the same estimate.
- **The QFT is not a faster FFT.** It transforms amplitudes that cannot be read out.
- **HHL does not solve $A\mathbf x=\mathbf b$ in the sense a numerical analyst means.** It prepares a state proportional to $\mathbf x$, under conditions on $A$, $\mathbf b$, $\kappa$ and the readout.
- **Entanglement is not sufficient for a speed-up.** Clifford circuits generate maximal entanglement and are classically simulable.
- **A quantum-advantage experiment is not a useful computation,** and a refuted advantage claim is not evidence that quantum computing fails. Sampling experiments and fault-tolerant algorithms are different programmes.
- **Grover does not halve the security of AES in any practical sense.** The $2^{64}$ iterations are sequential and do not parallelise.
- **Doubling RSA or elliptic-curve key sizes is not a defence.** Shor's algorithm is polynomial.
- **Symmetric cryptography is not broken; public-key cryptography is, and the threat to confidentiality is already active** through recorded traffic.
- **Post-quantum does not mean proven secure.** It means no efficient quantum attack is known. SIKE, Rainbow and HAWK show that candidates fail.
- **QKD does not remove the need for PQC,** because it needs authentication and gives no signatures.
- **Error correction does not require errors to be rare bit flips.** Syndrome measurement digitises arbitrary errors. What it requires is that errors be local and weakly correlated.
- **A code's threshold depends on the noise model.** 50 % for the repetition code against bit flips, 10.9 % for the surface code with perfect measurement, about 1 % with circuit noise. Quote the model.

## Summary

| Equation | Meaning |
|---|---|
| $\lVert U_G\cdots U_1-V_G\cdots V_1\rVert\le\sum_i\lVert U_i-V_i\rVert$ (1.4) | Gate errors add at worst linearly; $G$ gates need error $\epsilon/G$ each |
| $O(\log^c(1/\epsilon))$ gates (1.3) | Solovay–Kitaev: any universal set approximates any gate efficiently |
| $U_f\lvert x\rangle\lvert-\rangle=(-1)^{f(x)}\lvert x\rangle\lvert-\rangle$ (3.2) | Phase kickback |
| $F\lvert j\rangle=N^{-1/2}\sum_ke^{2\pi ijk/N}\lvert k\rangle=\bigotimes_l(\lvert0\rangle+e^{2\pi ij/2^l}\lvert1\rangle)/\sqrt2$ (4.1, 4.2) | QFT and its product form; $O(n^2)$ gates |
| $P(m)=\sin^2(\pi2^t\delta)/[2^{2t}\sin^2(\pi\delta)]$ (4.4) | Phase estimation outcome distribution; $P(\text{best})\ge4/\pi^2$ |
| $U_a\lvert u_s\rangle=e^{2\pi is/r}\lvert u_s\rangle$, $\sum_s\lvert u_s\rangle=\sqrt r\lvert1\rangle$ (5.3, 5.4) | Order finding is phase estimation of modular multiplication |
| $\lvert m/2^t-s/r\rvert<1/2r^2$ (5.5) | Continued fractions recover $s/r$ |
| $f(a,b)=g^ah^{-b}$ has period $(x,1)$ (5.7) | Discrete logarithm as two-dimensional period finding |
| $P_{\rm success}=\sin^2[(2k+1)\theta]$, $\sin\theta=\sqrt{M/N}$ (6.3) | Grover; optimum at $k\approx(\pi/4)\sqrt{N/M}$ |
| $D_k\le4k^2$, success needs $D_k\ge cN$ (6.5) | No quantum search beats $\sqrt N$ |
| $t_{\rm wall}=(\pi/4)\sqrt{N/S}\,t_{\rm iter}$ (6.6) | $S$ machines give only $\sqrt S$ |
| Trotter error $\le t^2\lVert[A,B]\rVert/2r\hbar^2$ (7.2) | First-order product formula; second order $\propto t^3/r^2$ (7.3) |
| $O(\lambda t/\hbar+\log(1/\epsilon))$ block encodings (7.5) | Optimal Hamiltonian simulation |
| $a_p=(\prod_{q<p}Z_q)(X_p+iY_p)/2$ (7.7) | Jordan–Wigner transformation |
| $\lvert x\rangle\propto\sum_j(\beta_j/\lambda_j)\lvert u_j\rangle$, cost $\propto\kappa$ (8.1, 8.2) | HHL: a state proportional to $A^{-1}\mathbf b$, with four conditions |
| $\operatorname{Var}[\partial_\theta E]=O(2^{-n})$ (9.2) | Barren plateaus |
| $P_L\approx\binom{d}{(d+1)/2}p^{(d+1)/2}$ (10.2) | Repetition code |
| $PE_a^\dagger E_bP=c_{ab}P$ (10.4) | Knill–Laflamme: errors are correctable iff they reveal nothing about the codeword |
| $\operatorname{Tr}P=2^k$ for $n-k$ generators (10.5) | Stabiliser code dimension |
| $H_XH_Z^{\mathsf T}=0$, $k=n-\operatorname{rank}H_X-\operatorname{rank}H_Z$ (10.6) | CSS codes |
| $P_L\le d\sum_{\ell\ge d}(6\sqrt p)^\ell$ (10.7) | A threshold exists for the surface code |
| $\varepsilon_d\approx A(p/p_{\rm th})^{(d+1)/2}$, $\Lambda=\varepsilon_d/\varepsilon_{d+2}$ (10.8) | Surface-code scaling; overhead $2d^2$ per logical qubit |
| $p_k\le p_{\rm th}(p/p_{\rm th})^{2^k}$ (10.9) | Concatenation: the threshold theorem |
| $p_{\rm out}=35p^3$ (10.10) | 15-to-1 magic-state distillation |
| $kd^2\le Cn$ (10.11) | Limit of local codes in two dimensions; qLDPC codes evade it |
| $x+y>z$ (13.1) | Mosca: data are exposed if shelf-life plus migration time exceeds time to a quantum computer |
| $\mathbf b=A\mathbf s+\mathbf e\bmod q$ (13.2) | Learning with errors, the basis of ML-KEM and ML-DSA |

## Further reading

**Textbooks and lecture notes**

- M. A. Nielsen and I. L. Chuang, *Quantum Computation and Quantum Information* (Cambridge, 2000): chapter 4 (circuits, universality), chapter 5 (QFT, phase estimation, order finding, hidden subgroups), chapter 6 (search and its optimality), chapter 10 (error correction, stabilisers, fault tolerance), appendices 3 and 4 (Solovay–Kitaev, number theory).
- J. Preskill, *Lecture Notes for Physics 219/229: Quantum Computation* (Caltech), chapter 7 (error correction) and the chapter on fault tolerance.
- A. Yu. Kitaev, A. H. Shen and M. N. Vyalyi, *Classical and Quantum Computation* (American Mathematical Society, 2002): complexity classes and phase estimation.
- R. de Wolf, *Quantum Computing: Lecture Notes*, arXiv:1907.09415: concise and current on algorithms and lower bounds.
- D. Gottesman, *Stabilizer Codes and Quantum Error Correction*, PhD thesis, Caltech (1997), arXiv:quant-ph/9705052.

**Reviews**

- A. Montanaro, "Quantum algorithms: an overview", npj Quantum Inf. **2**, 15023 (2016), arXiv:1511.04206.
- A. M. Dalzell et al., "Quantum algorithms: a survey of applications and end-to-end complexities", arXiv:2310.03011 (2023).
- B. M. Terhal, "Quantum error correction for quantum memories", Rev. Mod. Phys. **87**, 307 (2015), arXiv:1302.3428.
- A. G. Fowler, M. Mariantoni, J. M. Martinis and A. N. Cleland, "Surface codes: towards practical large-scale quantum computation", Phys. Rev. A **86**, 032324 (2012), arXiv:1208.0928.
- M. Cerezo et al., "Variational quantum algorithms", Nat. Rev. Phys. **3**, 625 (2021), arXiv:2012.09265.
- J. Preskill, "Quantum computing in the NISQ era and beyond", Quantum **2**, 79 (2018), arXiv:1801.00862.
- S. Aaronson, "Read the fine print", Nat. Phys. **11**, 291 (2015).
- D. J. Bernstein and T. Lange, "Post-quantum cryptography", Nature **549**, 188 (2017).

**Algorithms: original papers**

- P. W. Shor, "Polynomial-time algorithms for prime factorization and discrete logarithms on a quantum computer", SIAM J. Comput. **26**, 1484 (1997), arXiv:quant-ph/9508027.
- L. K. Grover, "Quantum mechanics helps in searching for a needle in a haystack", Phys. Rev. Lett. **79**, 325 (1997), arXiv:quant-ph/9706033.
- C. H. Bennett, E. Bernstein, G. Brassard and U. Vazirani, "Strengths and weaknesses of quantum computing", SIAM J. Comput. **26**, 1510 (1997), arXiv:quant-ph/9701001.
- C. Zalka, "Grover's quantum searching algorithm is optimal", Phys. Rev. A **60**, 2746 (1999), arXiv:quant-ph/9711070.
- S. Lloyd, "Universal quantum simulators", Science **273**, 1073 (1996).
- A. M. Childs, Y. Su, M. C. Tran, N. Wiebe and S. Zhu, "Theory of Trotter error with commutator scaling", Phys. Rev. X **11**, 011020 (2021), arXiv:1912.08854.
- G. H. Low and I. L. Chuang, "Hamiltonian simulation by qubitization", Quantum **3**, 163 (2019), arXiv:1610.06546.
- A. Gilyén, Y. Su, G. H. Low and N. Wiebe, "Quantum singular value transformation and beyond", Proc. STOC 2019, arXiv:1806.01838.
- A. W. Harrow, A. Hassidim and S. Lloyd, "Quantum algorithm for linear systems of equations", Phys. Rev. Lett. **103**, 150502 (2009), arXiv:0811.3171.
- A. Montanaro and S. Pallister, "Quantum algorithms and the finite element method", Phys. Rev. A **93**, 032324 (2016), arXiv:1512.05903.
- P. C. S. Costa, S. Jordan and A. Ostrander, "Quantum algorithm for simulating the wave equation", Phys. Rev. A **99**, 012323 (2019), arXiv:1711.05394.
- R. Babbush, D. W. Berry, R. Kothari, R. D. Somma and N. Wiebe, "Exponential quantum speedup in simulating coupled classical oscillators", Phys. Rev. X **13**, 041041 (2023), arXiv:2303.13012.
- J. Lee et al., "Even more efficient quantum computations of chemistry through tensor hypercontraction", PRX Quantum **2**, 030305 (2021), arXiv:2011.03494.
- S. Lee et al., "Evaluating the evidence for exponential quantum advantage in ground-state quantum chemistry", Nat. Commun. **14**, 1952 (2023), arXiv:2208.02199.
- J. R. McClean, S. Boixo, V. N. Smelyanskiy, R. Babbush and H. Neven, "Barren plateaus in quantum neural network training landscapes", Nat. Commun. **9**, 4812 (2018), arXiv:1803.11173.

**Error correction: original papers**

- P. W. Shor, "Scheme for reducing decoherence in quantum computer memory", Phys. Rev. A **52**, R2493 (1995).
- A. M. Steane, "Error correcting codes in quantum theory", Phys. Rev. Lett. **77**, 793 (1996).
- E. Knill and R. Laflamme, "Theory of quantum error-correcting codes", Phys. Rev. A **55**, 900 (1997), arXiv:quant-ph/9604034.
- E. Dennis, A. Kitaev, A. Landahl and J. Preskill, "Topological quantum memory", J. Math. Phys. **43**, 4452 (2002), arXiv:quant-ph/0110143.
- S. Bravyi and A. Kitaev, "Universal quantum computation with ideal Clifford gates and noisy ancillas", Phys. Rev. A **71**, 022316 (2005), arXiv:quant-ph/0403025.
- B. Eastin and E. Knill, "Restrictions on transversal encoded quantum gate sets", Phys. Rev. Lett. **102**, 110502 (2009), arXiv:0811.4262.
- S. Bravyi, D. Poulin and B. Terhal, "Tradeoffs for reliable quantum information storage in 2D systems", Phys. Rev. Lett. **104**, 050503 (2010), arXiv:0909.5200.
- S. Bravyi et al., "High-threshold and low-overhead fault-tolerant quantum memory", Nature **627**, 778 (2024), arXiv:2308.07915.

**Experiments and resource estimates**

- F. Arute et al., "Quantum supremacy using a programmable superconducting processor", Nature **574**, 505 (2019).
- F. Pan, K. Chen and P. Zhang, "Solving the sampling problem of the Sycamore quantum circuits", Phys. Rev. Lett. **129**, 090502 (2022), arXiv:2111.03011.
- Google Quantum AI and collaborators, "Quantum error correction below the surface code threshold", Nature **638**, 920 (2025), arXiv:2408.13687.
- D. Bluvstein et al., "Logical quantum processor based on reconfigurable atom arrays", Nature **626**, 58 (2024), arXiv:2312.03982.
- C. Gidney and M. Ekerå, "How to factor 2048 bit RSA integers in 8 hours using 20 million noisy qubits", Quantum **5**, 433 (2021), arXiv:1905.09749.
- C. Gidney, "How to factor 2048 bit RSA integers with less than a million noisy qubits", arXiv:2505.15917 (2025).
- M. Roetteler, M. Naehrig, K. M. Svore and K. Lauter, "Quantum resource estimates for computing elliptic curve discrete logarithms", ASIACRYPT 2017, arXiv:1706.06752.
- R. Babbush et al., "Securing elliptic curve cryptocurrencies against quantum vulnerabilities: resource estimates and mitigations", arXiv:2603.28846 (2026).

**Cryptography**

- NIST, FIPS 203 (ML-KEM), FIPS 204 (ML-DSA) and FIPS 205 (SLH-DSA), August 2024; NIST IR 8547, "Transition to Post-Quantum Cryptography Standards" (final, October 2026); csrc.nist.gov.
- O. Regev, "On lattices, learning with errors, random linear codes, and cryptography", J. ACM **56**, 34 (2009).
- M. Mosca, "Cybersecurity in an era with quantum computers: will we be ready?", IEEE Security & Privacy **16**(5), 38 (2018).
- W. Castryck and T. Decru, "An efficient key recovery attack on SIDH", EUROCRYPT 2023, IACR ePrint 2022/975.
- M. Grassl, B. Langenberg, M. Roetteler and R. Steinwandt, "Applying Grover's algorithm to AES: quantum resource estimates", PQCrypto 2016, arXiv:1512.04965.
- ANSSI, BSI, NLNCSA and the Swedish NCSA and Armed Forces, "Position Paper on Quantum Key Distribution" (January 2024).
