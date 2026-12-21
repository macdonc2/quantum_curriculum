# Module 29 problems: Foundations and interpretations

Difficulty: ★ routine, ★★ needs several steps or some care, ★★★ extended or open-ended. Constants: $\hbar = 1.0546\times10^{-34}$ J s, $h = 6.626\times10^{-34}$ J s, $m_0 = 1\ \text{u} = 1.6605\times10^{-27}$ kg, $G = 6.674\times10^{-11}\ \text{m}^3\,\text{kg}^{-1}\,\text{s}^{-2}$. Equation numbers refer to the README.

---

## Problem 1 ★ — The von Neumann chain and the improper mixture

A system with orthonormal states $\lvert s_1\rangle,\lvert s_2\rangle$ is prepared in $c_1\lvert s_1\rangle+c_2\lvert s_2\rangle$ and measured by an apparatus according to (1.1), giving (1.2) with orthonormal pointer states $\lvert m_1\rangle,\lvert m_2\rangle$.

(a) A second apparatus with orthonormal pointer states $\lvert n_1\rangle,\lvert n_2\rangle$ reads the first pointer: $\lvert m_k\rangle\lvert n_0\rangle\mapsto\lvert m_k\rangle\lvert n_k\rangle$. Show that the probability that the second apparatus reads $k$ equals $\lvert c_k\rvert^2$, the probability for reading the first pointer directly. (Answer: one line of algebra.)

(b) Show that the reduced density operator of $S$ after (1.2) is the same as that of the proper mixture "$\lvert s_1\rangle$ with probability $\lvert c_1\rvert^2$, otherwise $\lvert s_2\rangle$". (Answer: a $2\times2$ matrix.)

(c) Find an observable of $S+M$ whose statistics distinguish the entangled state (1.2) from the proper mixture of $\lvert s_1m_1\rangle$ and $\lvert s_2m_2\rangle$, and give the probability of "yes" in each case for $c_1 = c_2 = 1/\sqrt2$. (Answer: an operator and two numbers.)

(d) In two or three sentences, say why (c) does not contradict the claim that decoherence makes such a measurement impossible in practice.

---

## Problem 2 ★ — GRW and CSL in numbers

Use $\lambda = 10^{-16}\ \text{s}^{-1}$, $r_C = 10^{-7}$ m.

(a) For superpositions separated by much more than $r_C$, give the GRW collapse time for a proton, a C$_{60}$ molecule (720 u), a sodium cluster of $1.72\times10^5$ u, and a 1 g pointer. (Answer: four times, in years or seconds.)

(b) Using the point-like limit of (5.4), give the CSL decoherence rate for C$_{60}$ (radius about 0.5 nm) with the two branches separated by 1 μm. Compare with the GRW rate for the same molecule. (Answer: two rates in $\text{s}^{-1}$ and their ratio.)

(c) Explain in one sentence why a bound on $\lambda$ obtained from a 1 g pointer cannot be applied directly to GRW, even though the same symbol is used.

---

## Problem 3 ★ — Bohmian trajectories you can do by hand

(a) Show from (4.1) that a particle in any real stationary state, for example the hydrogen 1s state or the ground state of a box, is at rest. Use (4.3) to say what balances the force $-\nabla V$. (Answer: $\mathbf v = 0$ and an equation for $Q$.)

(b) For the hydrogen state $\psi_{n\ell m}\propto R_{n\ell}(r)P_\ell^m(\cos\theta)e^{im\phi}$, show that the electron moves on a circle about the $z$-axis and give its speed as a function of $r$ and $\theta$. (Answer: $v_\phi(r,\theta)$, with $\mu$ the reduced mass.)

(c) A free Gaussian packet $\psi(x,0)\propto e^{-x^2/4\sigma_0^2}$ has $\lvert\psi(x,t)\rvert^2$ Gaussian with width $\sigma(t) = \sigma_0\sqrt{1+(t/t_s)^2}$, $t_s = 2m\sigma_0^2/\hbar$. Using equivariance alone (no integration of (4.1)), show that the trajectory starting at $x_0$ is $x(t) = x_0\,\sigma(t)/\sigma_0$.

(d) For C$_{60}$ (720 u) with $\sigma_0 = 5$ nm, give $t_s$ and the position after 1 ms of the trajectory that starts at $x_0 = \sigma_0$. (Answer: a time in s, a distance in μm.)

---

## Problem 4 ★★ — The quantum switch

(a) Show that with the control in $\lvert +\rangle = (\lvert 0\rangle+\lvert 1\rangle)/\sqrt2$, (9.2) produces $\lvert +\rangle\tfrac12\{U_A,U_B\}\lvert\psi\rangle+\lvert -\rangle\tfrac12[U_B,U_A]\lvert\psi\rangle$.

(b) Take $U_A = X$ and $U_B = \cos\varphi\,X+\sin\varphi\,Z$ ($X$, $Z$ Pauli matrices). Check that $U_B$ is unitary, and find the probability that the control is found in $\lvert -\rangle$, for arbitrary $\lvert\psi\rangle$. (Answer: a function of $\varphi$.)

(c) Hence show that a single control measurement decides with certainty whether $U_A$, $U_B$ commute or anticommute when one of the two is promised. (Answer: which control outcome corresponds to which case.)

(d) In two sentences: why does this experiment, as realised with photons, not by itself establish that "the order of events was indefinite"?

---

## Problem 5 ★★ — PBR with noise

(a) Verify that the four vectors (7.4) are orthonormal and that $\langle\xi_k\vert$ annihilates the $k$-th product state in the order $\lvert 00\rangle,\lvert 0+\rangle,\lvert +0\rangle,\lvert ++\rangle$.

(b) Each qubit preparation is depolarised: $\rho = (1-p)\lvert\psi\rangle\langle\psi\rvert+p\,\mathbb 1/2$. Derive $\sum_kP(k\vert k) = 2p-p^2$.

(c) For $p = 0.03$, give the bound (7.5) on $\omega(\mu_0,\mu_+)$ and the overlap a maximally $\psi$-epistemic model would need. Is maximal $\psi$-epistemicity excluded? (Answer: two numbers and yes or no.)

(d) Find the noise $p^*$ above which this experiment excludes nothing about maximal $\psi$-epistemicity. (Answer: a closed form and its value.)

---

## Problem 6 ★★ — Leggett–Garg with relaxation (computational, real system)

(a) A superconducting qubit is driven at $\Omega/2\pi = 10$ MHz and has $T_2 = 20\ \mu$s (pure dephasing). Use (7.10) to find $K_{\max}$ and the optimal $\tau$. (Answer: two numbers.)

(b) Extend `code/02_leggett_garg_qubit.py` to include energy relaxation: Lindblad operators $\sqrt{1/T_1}\,\sigma_-$, where $\sigma_-$ takes the excited state to the ground state ($\sigma_z = +1$), and $\sqrt{\gamma_\phi/2}\,\sigma_z$ with $\gamma_\phi = 1/T_2-1/(2T_1)$. Take a strongly damped qubit: $\Omega/2\pi = 1$ MHz, $T_1 = 0.3\ \mu$s, $T_2 = 0.4\ \mu$s. Compute $K(\tau)$ from projective two-time correlators with the first measurement at $t = 0$, and give $K_{\max}$ and the optimal $\Omega\tau$ for the initial states ground, excited and maximally mixed. (Answer: a table of three rows.)

(c) Explain why the result depends on the initial state when $T_1$ is finite but not when only dephasing acts. Compare with pure dephasing at the same $T_2$.

---

## Problem 7 ★★ — The 172 kDa cluster interferometer (real system)

Pedalino et al. (Nature 649, 866, 2026) interfered sodium clusters of mass about $1.72\times10^5$ u moving at $v = 160$ m/s through three gratings of period $d = 133$ nm separated by $L = 0.983$ m.

(a) Compute the de Broglie wavelength, the Talbot length $d^2/\lambda_{\rm dB}$ and the time $2L/v$ in the interferometer. (Answer: three numbers.)

(b) Treat the cluster as a homogeneous sphere of bulk sodium density $968\ \text{kg}\,\text{m}^{-3}$ and the branches as separated by $d$. Give the CSL decoherence factor $\Gamma\cdot2L/v$ for $\lambda = 10^{-16}$ and $10^{-8}\ \text{s}^{-1}$ at $r_C = 10^{-7}$ m. (Answer: two dimensionless numbers.)

(c) Keeping $v$, $d$ and $L$ fixed, what cluster mass would make $\Gamma\cdot2L/v = 1$ for GRW-strength CSL? Why does the answer differ from the naive point-like estimate? (Answer: a mass in u and a sentence.)

---

## Problem 8 ★★ — The LISA Pathfinder bound at all $r_C$ (real system)

Use the data of Worked example 2 (cubes of $L = 46$ mm, $M = 1.928$ kg; per-cube acceleration spectral density $S_a = (5.2\times10^{-15})^2/2\ \text{m}^2\,\text{s}^{-4}\,\text{Hz}^{-1}$).

(a) Show that for $r_C\ll L$ the bound is $\lambda<S_am_0^2L^4/(16\pi\hbar^2r_C^2)$, and for $r_C\gg L$ it is $\lambda<S_am_0^2r_C^2/\hbar^2$. (Answer: derivation from (8.1) and the point-like $\Lambda$.)

(b) Find the $r_C$ at which the two asymptotes cross and compare with the minimum of the exact bound computed from (8.1) (use `code/03_collapse_models_vs_experiment.py`). (Answer: two lengths and the bound at the minimum.)

(c) Tabulate the exact bound for $r_C = 10^{-7},10^{-5},10^{-3},10^{-1}$ m.

---

## Problem 9 ★★ — Diósi–Penrose for a levitated nanosphere (real system)

A silica sphere ($\varrho_m = 2200\ \text{kg}\,\text{m}^{-3}$) of radius $R = 1\ \mu$m is put into a superposition of two positions separated by $\Delta x$.

(a) Using (5.8) and $\tau_{\rm DP} = \hbar/E_\Delta$, give $\tau_{\rm DP}$ for $\Delta x = 1$ nm, 100 nm, $R$ and $2R$. (Answer: four times.)

(b) Show that at fixed $s = \Delta x/R$, $\tau_{\rm DP}\propto R^{-5}$, and find the radius for which $\tau_{\rm DP} = 1$ s at $\Delta x = R$. Give the mass in u. (Answer: a radius and a mass.)

(c) For $\Delta x = 1$ nm the homogeneous-density model is questionable. Why, and in which direction does a granular (atomic) mass distribution change $E_\Delta$? (Answer: two or three sentences.)

---

## Problem 10 ★★★ — Local Friendliness with a weak friend (computational)

In `code/04_pbr_wigner_friend.py`, the friend's measurement (setting $x = 1$ for Alice, $y = 1$ for Bob) is projective. Replace it by an unsharp measurement with effects $(\mathbb 1\pm\eta\,\hat n\cdot\boldsymbol\sigma)/2$, $0<\eta\le1$, keeping the other settings projective and the shared state $\lvert\Phi^+\rangle$ mixed with white noise of weight $1-v$.

(a) For $\eta = 1, 0.8, 0.5$, minimise the critical visibility against the LF polytope (7.13) over all six measurement directions in the $x$–$z$ plane. (Answer: three numbers.)

(b) Guess a closed form $v_c(\eta)$ and justify it with a CHSH-type argument in which Alice uses settings 1 and 2 and Bob settings 2 and 3. Explain why LF bounds this combination by 2. (Answer: a formula and an argument.)

(c) What does the result suggest about Local Friendliness tests in which the "friend" is only weakly correlated with the system?

---

## Problem 11 ★★★ — Coarse-graining, histories and trajectories (computational)

Use the C$_{60}$ double slit of `code/01_bohmian_double_slit.py` ($d = 200$ nm, $\sigma_0 = 5$ nm, $t = 60\ \mu$s).

(a) With no which-way marker ($\gamma = 1$), compute the consistency violation $\max_j\lvert\operatorname{Re}D(+,-;j)\rvert/\sqrt{D(+,+;j)D(-,-;j)}$ of the history set {slit, screen bin} for bins $0.5, 1, 2, 4, 6$ fringe spacings wide, using the script's bins (edges starting at $-8\ \mu$m, bins holding probability above $10^{-3}$). Then scan widths from 0.5 to 8 fringes in steps of 0.25. Is there a width above which the violation stays below 0.1? (Answer: a table and a yes or no with explanation.)

(b) Why does the violation not vanish for bins exactly one fringe wide? Relate your answer to the envelope width $\sigma(t)$.

(c) With fine bins, what marker overlap $\gamma$ gives a violation of 0.1?

(d) Compare the fraction of the 801 Bohmian trajectories ending within half a fringe spacing of the axis with the Born probability of that region. What property of the theory does the agreement test?

---

## Problem 12 ★★ — Dissecting Frauchiger–Renner (explain)

(a) From (7.12), verify the three vanishing amplitudes and $P(\overline{\rm ok},{\rm ok}) = 1/12$.

(b) Write out the chain of inferences that leads from "$\bar W$ obtains $\overline{\rm ok}$" to "$W$ obtains fail", saying at each step which agent makes the inference, using which assumption.

(c) For each of Everett, de Broglie–Bohm, QBism and a collapse model, identify the first step of your chain that the interpretation rejects and say why in one sentence.

---

## Problem 13 ★ — Explain and criticise

Each statement below is partly right. For each, say in three to five sentences what is right, what is wrong, and give a sharper version.

(a) "Decoherence has solved the measurement problem; the remaining debate is philosophy."

(b) "Bell's theorem proves that nature is nonlocal."

(c) "The PBR theorem proves that the wave function is real."

(d) "The 16 μg mechanical cat state (Bild et al. 2023) rules out collapse models at the microgram scale."

(e) "Experiments have now violated Local Friendliness, so observers' outcomes are not absolute."

---

## Problem 14 ★★ — Counting parameters in reconstructions

(a) Show that a density matrix on $\mathbb C^N$ has $K = N^2$ real parameters when unnormalised, and check that $K_{AB} = K_AK_B$ for two qubits.

(b) For real quantum mechanics (states are real symmetric matrices) $K = N(N+1)/2$. Compare $K_{AB}$ for two rebits (as a $4\times4$ real system) with $K_AK_B$, and say which of Hardy's assumptions fails. (Answer: two integers and a name.)

(c) For quaternionic quantum mechanics, $K = N(2N-1)$. Give $K$ for $N = 2$ and compare $K$ for $N = 4$ with $K_AK_B$ for two $N = 2$ systems. What does the inequality say about whether two quaternionic systems can be combined tomographically locally?

(d) Explain in two sentences why $K = N^r$ with $r = 1$ is excluded by Hardy's continuity axiom.
