# Module 13 problems: Density matrices and entanglement

Difficulty marks are defined in [notation.md](../notation.md). Equation numbers refer to the [module notes](README.md). Constants (CODATA 2022): $\hbar=1.054572\times10^{-34}$ J s, $h=6.626070\times10^{-34}$ J s, $k_B=1.380649\times10^{-23}$ J/K, $c=2.997925\times10^{8}$ m/s, $N_A=6.022141\times10^{23}\ \text{mol}^{-1}$; shielded proton gyromagnetic ratio $\gamma_p'/2\pi=42.5764$ MHz/T. Entropies are in nats unless bits are asked for; $h(x)=-x\ln x-(1-x)\ln(1-x)$. Pauli matrices are $X,Y,Z$, and $\lvert\pm\rangle=(\lvert0\rangle\pm\lvert1\rangle)/\sqrt2$.

Problems 2, 6 and 10 are set in real systems, as are parts of 7 and 9. Problems 12 and 13 are computational. Problem 11 asks for explanation and criticism.

---

## Problem 1 ★ One state, two descriptions

A source emits $\lvert0\rangle$ or $\lvert+\rangle$, each with probability $\tfrac12$.

(a) Write the density matrix $\rho$ in the computational basis. Find its Bloch vector $\mathbf r$, its eigenvalues, its purity $\operatorname{Tr}\rho^2$ and its entropy in nats and in bits.

(b) Find an ensemble of two *orthogonal* states that has the same $\rho$. Give the two states and their probabilities.

(c) Give the probability of the outcome $+1$ when $X$ is measured, when $Y$ is measured, and when $(X+Z)/\sqrt2$ is measured.

(d) A colleague proposes to tell the two preparations of (a) and (b) apart by measuring many emitted qubits. Explain in one or two sentences why this fails.

## Problem 2 ★ Thermal states: a superconducting qubit and a proton in an MRI magnet

A two-level system with transition frequency $\nu$ and Hamiltonian $H=-\tfrac12h\nu Z$ is in thermal equilibrium at temperature $T$.

(a) Show from (1.4) that the Bloch vector is $\mathbf r=(0,0,\tanh x)$ with $x=h\nu/2k_BT$, and that the excited-state population is $p_1=1/(1+e^{2x})$.

(b) A transmon qubit has $\nu=5.00$ GHz. Compute $p_1$, the purity and the entropy (in bits) at $T=20$ mK and at $T=50$ mK.

(c) The protons of water in a clinical MRI magnet are at $B=3.0$ T and $T=310$ K. Compute the Larmor frequency, the polarisation $r$, and the number of protons by which "up" exceeds "down" in a $1\ \text{mm}^3$ voxel of water (molar mass 18.015 g/mol, density $1.00\ \text{g/cm}^3$).

(d) To what temperature would the protons at 3.0 T have to be cooled for $r=0.5$?

Give numerical answers to three significant figures.

## Problem 3 ★★ Partial trace, entropies and a hidden entanglement

Two qubits are in the mixed state $\rho_{AB}=\tfrac12\lvert\Phi^+\rangle\langle\Phi^+\rvert+\tfrac12\lvert01\rangle\langle01\rvert$.

(a) Write $\rho_{AB}$ as a $4\times4$ matrix in the basis $\lvert00\rangle,\lvert01\rangle,\lvert10\rangle,\lvert11\rangle$ and compute $\rho_A$ and $\rho_B$ by (2.2).

(b) Compute $S(\rho_A)$, $S(\rho_B)$, $S(\rho_{AB})$, the conditional entropy $S(\rho_{AB})-S(\rho_B)$ and the mutual information, in bits. Check the inequalities (4.4).

(c) Compute the partial transpose $\rho_{AB}^{T_B}$ and its eigenvalues. Is the state entangled?

(d) What does the comparison of (b) and (c) tell you about negative conditional entropy as a test for entanglement?

## Problem 4 ★ A Schmidt decomposition by hand

Two qubits are in the state $\lvert\Psi\rangle=(\lvert00\rangle+\lvert01\rangle+\lvert10\rangle)/\sqrt3$.

(a) Write the coefficient matrix $c$ and compute $\rho_A=cc^\dagger$ and its eigenvalues. Show that $\lvert\Psi\rangle$ is entangled without computing anything else.

(b) Give the Schmidt coefficients $s_1,s_2$ and the Schmidt vectors $\lvert u_k\rangle$, $\lvert v_k\rangle$, and verify (3.2) by expanding.

(c) Compute the entanglement entropy in nats and in ebits, and the concurrence, both from $C=2\lvert ad-bc\rvert$ and from $C=2s_1s_2$.

(d) Show that a two-qubit pure state with coefficient matrix $c$ is a product state if and only if $\det c=0$.

## Problem 5 ★★ Steering, and why cloning would allow signalling

Alice and Bob share $\lvert\Phi^+\rangle$.

(a) Alice measures $\hat{\mathbf n}\cdot\boldsymbol\sigma$ on her qubit, with $\hat{\mathbf n}=(n_x,n_y,n_z)$, and obtains $\pm1$. Show that Bob's qubit is left in the pure state with Bloch vector $\pm(n_x,-n_y,n_z)$, each with probability $\tfrac12$. (Hint: for any operator $M$, $(M\otimes\mathbb 1)\lvert\Phi^+\rangle=(\mathbb 1\otimes M^T)\lvert\Phi^+\rangle$. Prove this first.)

(b) Alice chooses to measure $Z$ or $X$. Write the two ensembles she prepares for Bob, verify that they have the same density matrix, and find the unitary matrix $W$ of (1.7) that relates them.

(c) Suppose Bob had a machine that produced $N$ perfect copies of his qubit. He measures $Z$ on every copy and guesses "Alice measured $Z$" if all $N$ results agree, and "Alice measured $X$" otherwise. Find the probability that his guess is wrong, and evaluate it for $N=10$.

(d) State which step of (c) is forbidden, and by which theorem.

## Problem 6 ★★ The ETH Zurich Bell test with superconducting circuits

Storz et al. (2023) entangled two transmon qubits housed in separate cryostats and connected by a 30 m cryogenic waveguide. From $n=2^{20}$ trials they obtained $S=2.0747\pm0.0033$. The measured straight-line distance between the qubits was 32.82 m, and each trial, from the choice of settings to the end of the readout, took 107.4 ns.

(a) Use (5.8) to reproduce the quoted uncertainty, assuming four equal $\lvert E_{xy}\rvert$ and equal numbers of trials per setting pair.

(b) By how many standard errors does $S$ exceed the local bound? Convert $S$ to the winning fraction of the CHSH game and estimate $\log_{10}$ of the probability that a local model with winning probability $\tfrac34$ per trial would do at least as well. A Gaussian tail estimate $P\approx e^{-z^2/2}/(z\sqrt{2\pi})$ is sufficient.

(c) Model the state as a Werner state. Find its visibility $p$, Bell-state fidelity and concurrence. From state tomography, corrected for readout errors, the authors report a Bell-state fidelity of 0.804 and a concurrence of 0.765; comment on both.

(d) Show that the timing closes the locality loophole, and find the smallest separation at which a 107.4 ns trial could do so. What does this say about why earlier superconducting Bell tests could not?

## Problem 7 ★★ CHSH with a partially entangled pure state

Take $\lvert\psi_\theta\rangle=\cos\theta\lvert00\rangle+\sin\theta\lvert11\rangle$ with $0<\theta\le\pi/4$.

(a) Compute $\langle Z\otimes Z\rangle$, $\langle X\otimes X\rangle$, $\langle Z\otimes X\rangle$ and $\langle X\otimes Z\rangle$.

(b) Let Alice measure $A_0=Z$, $A_1=X$ and Bob $B_0=\cos\varphi\,Z+\sin\varphi\,X$, $B_1=\cos\varphi\,Z-\sin\varphi\,X$. Find $S(\varphi)$ and maximise over $\varphi$. Express the maximum in terms of the concurrence.

(c) Evaluate the optimal $\varphi$ and $S_{\max}$ for $\theta=45^\circ$, for the state $0.961\lvert HH\rangle+0.276\lvert VV\rangle$ of the 2015 NIST experiment, and for $\theta=5^\circ$.

(d) The result of (b) is a special case of (10.9). Verify this by computing the matrix $T$. What does the result imply about which pure two-qubit states can violate a Bell inequality?

## Problem 8 ★★ Three qubits: GHZ and W

(a) Verify the four eigenvalue equations (6.2) by acting on $\lvert000\rangle$ and $\lvert111\rangle$.

(b) Show that for any assignment of values $x_i,y_i=\pm1$ to the three particles, $M=x_1x_2x_3-x_1y_2y_3-y_1x_2y_3-y_1y_2x_3$ satisfies $\lvert M\rvert\le2$. What is the quantum value for the GHZ state?

(c) A noisy source produces $\rho=p\lvert\text{GHZ}\rangle\langle\text{GHZ}\rvert+(1-p)\mathbb 1/8$. For which $p$ does it violate the inequality of (b)?

(d) Compute the reduced state of two of the qubits for the GHZ state and for $\lvert W\rangle=(\lvert001\rangle+\lvert010\rangle+\lvert100\rangle)/\sqrt3$. For each, decide whether the pair is entangled, using the partial transpose. Interpret the difference.

## Problem 9 ★★ Variations on teleportation

(a) Alice and Bob share the singlet $\lvert\Psi^-\rangle$ instead of $\lvert\Phi^+\rangle$. Using $\lvert\Psi^-\rangle=(\mathbb 1\otimes XZ)\lvert\Phi^+\rangle$ (prove it) and (8.1), find the correction Bob must apply for each of Alice's four Bell-measurement outcomes.

(b) In the protocol of Section 8.1, Bob receives nothing and applies no correction. Compute his fidelity $\lvert\langle\psi\vert\psi_{\text{Bob}}\rangle\rvert^2$ averaged over Alice's outcomes and over input states uniformly distributed on the Bloch sphere.

(c) Bob receives only the bit $m_1$ and applies $X^{m_1}$. Compute the same average. Compare with the classical limit.

(d) Ren et al. (2017) teleported photon polarisation states from the ground to a satellite with average fidelity $0.80\pm0.01$. If all the imperfection is attributed to a shared Werner-type pair, what was its visibility? Was that pair entangled? Could it have violated CHSH?

## Problem 10 ★★ A repeater chain and the cost of fibre

Telecom fibre attenuates light at 1550 nm by about 0.20 dB/km.

(a) A source emits $10^9$ entangled photon pairs per second and one photon of each pair is sent through 1000 km of fibre. How long is the mean wait for one photon to arrive? Repeat for 100 km.

(b) To avoid this, the 1000 km is divided into $n$ equal links. Each link is supplied with a Werner-type pair of visibility $p_0=0.95$, and adjacent links are joined by ideal entanglement swapping. Use (8.5) to find the visibility of the end-to-end pair.

(c) Find the largest $n$ for which the end-to-end pair (i) still violates CHSH, (ii) is still entangled, (iii) teleports with fidelity above 0.90.

(d) Swapping does not by itself remove the exponential loss, since all $n$ links must succeed. Explain qualitatively which two additional ingredients turn the scheme into one whose rate falls only polynomially with distance. (No calculation is required.)

## Problem 11 ★★ Explain and criticise

Each statement below is wrong or seriously misleading. For each, say precisely what is wrong and give the correct statement, citing the relevant equation or section of the notes.

(a) "When Alice measures her particle of a singlet pair, Bob's particle instantly changes from an undetermined state to a definite one, so information has travelled faster than light."

(b) "The reduced density matrix of one particle of a Bell pair is $\mathbb 1/2$, which means the particle is really either spin-up or spin-down and we just do not know which."

(c) "Bell's theorem shows that hidden variables are impossible."

(d) "Two seismometers 1000 km apart record ambient noise that is strongly correlated. This is the classical analogue of entanglement, and with the right processing the correlations could violate a Bell inequality."

(e) "Our experiment measured $S=2.5\pm0.1$ using coincidence counts from detectors of 20% efficiency, which rules out all local hidden-variable theories at five standard deviations."

(f) "A state is entangled if and only if it violates a Bell inequality."

## Problem 12 ★★★ Computational: exploiting the detection loophole

Extend `02_chsh_bell_test.py` to show how a *local* model can appear to violate CHSH when undetected events are discarded.

(a) Implement the following model. The hidden variable is a bit $x_g$, uniformly random. Alice's device outputs $A=+1$ if her setting $x$ equals $x_g$ and registers *no detection* otherwise. Bob's device always fires, with $B=-1$ if $x_g=1$ and $y=1$, and $B=+1$ otherwise. Verify that the model is local, simulate it with random settings, and compute $S$ from the coincidences only. What is Alice's detection efficiency?

(b) Now let a fraction $q$ of the pairs follow the model of (a) and the rest give $A=B=+1$ always. Derive the post-selected value $S(q)$ and Alice's efficiency $\eta_A(q)$. Find the $q$ for which the model imitates the quantum maximum $2\sqrt2$, and confirm by simulation.

(c) Show analytically and numerically that if every non-detection is assigned the outcome $+1$ instead of being discarded, the model satisfies $\lvert S\rvert\le2$.

(d) Simulate the quantum singlet with detection efficiency $\eta$ on both sides (each particle is detected independently with probability $\eta$), assign $+1$ to non-detections, and verify $S'=\eta^2\,2\sqrt2+2(1-\eta)^2$ of Section 5.6 at $\eta=1$, $0.9$, $0.828$ and $0.75$. The formula assumes settings for which the ideal value is $S=+2\sqrt2$; the settings of Section 5.4 give $-2\sqrt2$ for the singlet, so reverse both of Bob's directions first.

(e) In two or three sentences: what does an experimenter have to do to exclude the model of (b)?

## Problem 13 ★★★ Computational: the same fidelity, different nonlocality

Extend `04_werner_ppt_concurrence.py`.

(a) For the dephased Bell state $\rho_q=(1-q)\lvert\Phi^+\rangle\langle\Phi^+\rvert+q\lvert\Phi^-\rangle\langle\Phi^-\rvert$, where $0\le q\le1$ is the probability of a phase flip, derive the concurrence, the negativity and $S_{\max}$ from (10.9) as functions of $q$, and confirm them numerically.

(b) Compare $\rho_q$ with the Werner state of the same Bell-state fidelity $F$ (the overlap with $\lvert\Phi^+\rangle$ for $\rho_q$ with $q<\tfrac12$, and with $\lvert\Psi^-\rangle$ for the Werner state), for $F=0.95$, $0.8$, $0.6$ and $0.55$. Tabulate concurrence, negativity and $S_{\max}$ for both. Which quantities depend only on $F$, and which depend on the kind of noise?

(c) Generate 50,000 random two-qubit mixed states from the Hilbert–Schmidt measure, as in the script. Estimate the fraction that are entangled and the fraction that can violate CHSH. Test numerically the bounds $2\sqrt2\,C\le S_{\max}\le2\sqrt{1+C^2}$ (Verstraete and Wolf 2002). Which of the states of part (a), the Werner states, and the family $w\lvert\Phi^+\rangle\langle\Phi^+\rvert+(1-w)\lvert01\rangle\langle01\rvert$ of Problem 3 saturate one of the bounds?

(d) State what your results imply for an experimenter who wants to certify entanglement with a CHSH measurement alone.
