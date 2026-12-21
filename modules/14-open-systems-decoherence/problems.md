# Module 14 problems: Open systems and decoherence

Difficulty marks are defined in the [notation page](../notation.md). Equation numbers such as (3.8) refer to the [module notes](README.md). Qubit conventions are those of the notes: $\lvert 0\rangle$ is the ground state, $\sigma_z\lvert 0\rangle = +\lvert 0\rangle$, $\sigma_- = \lvert 0\rangle\langle 1\rvert$. Constants: $\hbar = 1.0546\times10^{-34}$ J s, $k_B = 1.3807\times10^{-23}$ J/K, $h/k_B = 4.799\times10^{-11}$ K/Hz, atomic mass unit $1.6605\times10^{-27}$ kg.

Problems 4, 5, 6, 9, 10 and 14 are set in real systems. Problems 11 and 12 are computational. Problem 13 asks for explanation and criticism.

---

## Problem 1 ★ Two descriptions of the same dephasing

The dephasing channel (2.1) has Kraus operators $K_0 = \sqrt{1-p}\,\mathbb 1$ and $K_1 = \sqrt p\,\sigma_z$, with $0\le p\le\tfrac12$.

(a) Show that the three operators $K_a' = \sqrt{1-2p}\,\mathbb 1$, $K_b' = \sqrt{2p}\,\lvert 0\rangle\langle 0\rvert$, $K_c' = \sqrt{2p}\,\lvert 1\rangle\langle 1\rvert$ satisfy the completeness relation (1.3) and define the same channel.

(b) The two sets must be related by $K_j' = \sum_ku_{jk}K_k$ with $u$ unitary, after padding the shorter set with a zero operator. Find the first two columns of the $3\times3$ matrix $u$ and verify that they are orthonormal.

(c) State in one sentence each the physical story that each Kraus set tells about what the environment did.

(d) A qubit prepared in $\lvert +\rangle = (\lvert 0\rangle+\lvert 1\rangle)/\sqrt2$ passes through the channel with $p = 0.1$. Give its Bloch vector, its purity $\operatorname{Tr}\rho^2$ and its von Neumann entropy in bits.

## Problem 2 ★ The Choi matrix of amplitude damping

For the amplitude-damping channel (2.2) with decay probability $\gamma$:

(a) Compute $\mathcal E(\lvert i\rangle\langle j\rvert)$ for the four matrix units and write the $4\times4$ Choi matrix (1.5) in the basis $\lvert 00\rangle,\lvert 01\rangle,\lvert 10\rangle,\lvert 11\rangle$ (first label: input copy; second: output).

(b) Find its eigenvalues and confirm that the channel is completely positive and trace preserving. What is the minimum number of Kraus operators?

(c) Use (1.6) to recover Kraus operators from the eigenvectors and compare with (2.2).

(d) Repeat (a) and (b) for the transpose map $\rho\to\rho^T$ and state the conclusion.

## Problem 3 ★★ Why $T_2$ cannot exceed $2T_1$

A phenomenological model of a qubit at zero temperature says: after a time $t$ the excited population has been multiplied by $1-p$ with $p = 1-e^{-t/T_1}$ (the lost population appearing in the ground state), and the off-diagonal elements have been multiplied by $c = e^{-t/T_2}$, with $T_1$ and $T_2$ treated as independent parameters.

(a) Write the Choi matrix of this map and find its four eigenvalues in terms of $p$ and $c$.

(b) Show that the map is completely positive for all $t\ge0$ if and only if $T_2\le2T_1$.

(c) Take $T_2 = 4T_1$ and $t = T_1$. One qubit of the pair $\lvert\Phi^+\rangle = (\lvert 00\rangle+\lvert 11\rangle)/\sqrt2$ is subjected to the map. Give the lowest eigenvalue of the resulting two-qubit operator, and say what it would mean experimentally.

(d) Explain in physical terms why relaxation forces dephasing but dephasing does not force relaxation.

## Problem 4 ★★ Dephasing by classical noise: an NV centre in a noisy field

A qubit has $H(t) = -\tfrac12\hbar\,\delta\omega(t)\,\sigma_z$ in the frame rotating at its mean frequency, where $\delta\omega(t)$ is a classical, stationary, zero-mean Gaussian random process with white spectrum, $\langle\delta\omega(t)\,\delta\omega(t')\rangle = S_0\,\delta(t-t')$. $S_0$ is the two-sided spectral density $\bar S_\parallel(\omega)$ of Section 7.4, in $\text{rad}^2\,\text{s}^{-1}$.

(a) For one realisation of the noise the evolution is a rotation about $z$ by the angle $\varphi(t) = \int_0^t\delta\omega\,dt'$. Average over realisations and show that the result is the dephasing channel (2.1) with $1-2p = e^{-S_0t/2}$.

(b) Show that the averaged state obeys the Lindblad equation $\dot\rho = \tfrac12\gamma_\phi\,\mathcal D[\sigma_z]\rho$ and identify $\gamma_\phi$. Compare with (7.8).

(c) A channel of the form $\rho\to\sum_jq_jU_j\rho U_j^\dagger$, with probabilities $q_j$ and unitaries $U_j$, is called random-unitary. Show that every random-unitary channel leaves the maximally mixed state fixed, and deduce that amplitude damping is not random-unitary. What does this say about modelling spontaneous emission by a fluctuating classical field?

(d) *Numbers.* The electron spin of a nitrogen-vacancy centre has gyromagnetic ratio $\gamma_e = 1.761\times10^{11}\ \text{rad s}^{-1}\text{T}^{-1}$ ($28.0$ GHz/T). It sits in a magnetic field with white noise of *one-sided* amplitude spectral density $1\ \text{nT}/\sqrt{\text{Hz}}$. Convert this to $S_0$ and give $T_\phi$. State clearly the relation you use between one-sided spectra in Hz and two-sided spectra in rad/s.

## Problem 5 ★★ Photon-number states in the Paris cavity

The superconducting cavity of Deléglise et al. (2008) has energy damping time $T_c = 1/\kappa = 0.13$ s and thermal occupation $\bar n = 0.05$ at 0.8 K. Its field obeys (3.13).

(a) From (3.13) derive the equations of motion for $\langle a\rangle$ and $\langle a^\dagger a\rangle$ and solve them. Which of the two depends on temperature?

(b) Derive the rate equation for the photon-number populations $p_n = \langle n\rvert\rho\lvert n\rangle$ and show that its stationary solution is the thermal distribution.

(c) Show that a Fock state $\lvert n\rangle$ is depopulated at the initial rate $\kappa[n(\bar n+1)+(n+1)\bar n]$. Evaluate the lifetimes of $\lvert 1\rangle$, $\lvert 2\rangle$ and $\lvert 4\rangle$ and of the vacuum in this cavity.

(d) A coherent state with $\lvert\alpha\rvert^2 = 4$ and the Fock state $\lvert 4\rangle$ have the same mean energy. Compare what the bath does to each of them over the first 30 ms, and relate the comparison to the idea of a pointer state.

## Problem 6 ★★ A levitated nanosphere

A silica sphere (radius $a = 71.5$ nm, density 2200 kg/m³, relative permittivity $\varepsilon\approx2.1$) is held in an optical trap in which its centre of mass oscillates at $\Omega/2\pi = 305$ kHz, in nitrogen-dominated residual gas (take molecular mass 28.96 u) at 300 K and pressure $1\times10^{-6}$ mbar. These are close to the parameters of the ground-state cooling experiment of Delić et al. (Science 367, 892, 2020).

(a) Compute the mass, the zero-point amplitude $x_{\rm zpf} = \sqrt{\hbar/2m\Omega}$, and the localisation constant $\Lambda_{\rm gas}$ from (6.6). Check that the conditions for (6.6) hold for separations of order $x_{\rm zpf}$.

(b) Show from (6.7) that the mean energy grows at the rate $\hbar^2\Lambda/m$, and hence that the gas heats the oscillator at $\Gamma_{\rm heat} = 2\Lambda x_{\rm zpf}^2$ phonons per second. Evaluate it. How many oscillations does the particle complete before it absorbs one phonon from the gas?

(c) One would like to release the particle and keep a superposition of two positions $\Delta x = 100$ nm apart coherent for 1 s. What gas pressure is needed? Say which regime of (6.3) applies and why.

(d) Evaluate $\Lambda$ for 300 K blackbody radiation from (6.5) and the corresponding decoherence rate at $\Delta x = 100$ nm. What does the answer imply about the apparatus? Repeat for walls at 77 K.

## Problem 7 ★★ Null results and waiting times

A two-level atom with decay rate $\Gamma$ is watched by an ideal photon counter.

(a) The atom starts in $a\lvert g\rangle+b\lvert e\rangle$ with no drive. Derive the no-click state (4.3) from the effective Hamiltonian, and the probability $P_0(t)$ that no click has occurred by time $t$. What is $P_0(\infty)$, and why is it not zero?

(b) Show that averaging over the click and no-click branches reproduces the solution of the master equation for $\rho_{ee}(t)$ and $\rho_{ge}(t)$.

(c) Now the atom is driven on resonance with Rabi frequency $\Omega>\Gamma/2$ and has just emitted a photon. Show that the probability density for the delay $\tau$ until the next photon is

$$
w(\tau) = \Gamma\,\frac{\Omega^2}{4\mu^2}\,e^{-\Gamma\tau/2}\sin^2(\mu\tau),\qquad\mu = \tfrac12\sqrt{\Omega^2-\Gamma^2/4} ,
$$

where $\mu$ is defined by this equation (rad/s). Verify that it is normalised.

(d) For $\Omega = 3\Gamma$ compute the mean waiting time and compare it with the inverse of the steady-state photon emission rate $\Gamma\rho_{ee}$ from Module 08, equation (5.5). What feature of $w(\tau)$ expresses photon antibunching?

## Problem 8 ★★ Unambiguous discrimination of two polarisations

A photon is prepared, with equal prior probability, in horizontal polarisation $\lvert\psi_1\rangle = \lvert H\rangle$ or at 45°, $\lvert\psi_2\rangle = (\lvert H\rangle+\lvert V\rangle)/\sqrt2$. Let $s = \lvert\langle\psi_1\vert\psi_2\rangle\rvert$.

(a) Consider the projective strategy "measure in the basis $\{\lvert H\rangle,\lvert V\rangle\}$". Which outcomes allow a certain conclusion, and what is the overall probability of reaching one?

(b) For the three-outcome POVM of Section 5.1, show that $E_?\ge0$ requires $c\le1/(1+s)$.

(c) Show that with the largest allowed $c$ each state is identified with probability $1-s$ and never misidentified. Evaluate for this problem and compare with (a).

(d) If errors are allowed, the minimum probability of error for two equally likely pure states is $\tfrac12\big(1-\sqrt{1-s^2}\big)$ (Helstrom's bound, which you may quote). Evaluate it and explain why it does not contradict (c).

## Problem 9 ★★ NMR relaxation in a sandstone

Use (W4.1) with water at 25 °C ($D = 2.3\times10^{-9}\ \text{m}^2/\text{s}$, $T_{2B} = 2.5$ s), surface relaxivity $\rho_2 = 10\ \mu$m/s, and a tool with gradient $G = 0.17$ T/m and echo spacing $T_E = 1.2$ ms. $\gamma_p = 2.675\times10^{8}\ \text{rad s}^{-1}\text{T}^{-1}$.

(a) Compute $T_2$ for spherical pores of radius 0.5 $\mu$m and 20 $\mu$m, listing the three contributions to the rate.

(b) Check the fast-diffusion assumption for both. Then estimate how far a water molecule diffuses during one $T_2$ in the larger pore, and say what this implies for the interpretation of the $T_2$ distribution as a pore-size distribution.

(c) Methane at reservoir conditions has a diffusion coefficient of order $1\times10^{-7}\ \text{m}^2/\text{s}$. Compute the gradient-diffusion term for gas and for water at $T_E = 0.6$, 1.2 and 2.4 ms, and explain how repeating the log with two echo spacings distinguishes gas from water.

(d) Carbonates typically have lower surface relaxivity; take $\rho_2 = 3\ \mu$m/s. The empirical bound-fluid cutoffs are 33 ms in sandstones and about 92 ms in carbonates. To what pore radius does each correspond (surface term only), and what does the comparison suggest?

## Problem 10 ★★ $1/f$ flux noise and the echo in a tunable transmon

The frequency of a flux-tunable transmon depends on the magnetic flux $\Phi$ through its SQUID loop. Away from the "sweet spot" take the sensitivity $\partial\omega_q/\partial\Phi = 2\pi\times2.0\ \text{GHz}/\Phi_0$, where $\Phi_0 = h/2e$ is the flux quantum. The flux noise has one-sided spectral density $S_\Phi^{(1)}(f) = A_\Phi/f$ with $A_\Phi = (1\ \mu\Phi_0)^2$, a typical value for superconducting circuits.

(a) Show that the two-sided spectrum of the frequency noise in angular units is $\bar S_\parallel(\omega) = A/\lvert\omega\rvert$ with $A = \pi(\partial\omega_q/\partial\Phi)^2A_\Phi$, and evaluate $A$.

(b) Using (7.9) with the Hahn-echo filter function, show that the echo decays as $\exp[-(t/T_{2E})^2]$ with $T_{2E} = \sqrt{2\pi/(A\ln2)}$. You may use $\int_0^\infty\sin^4v\,/v^3\,dv = \ln2$. Evaluate $T_{2E}$.

(c) For free evolution the integral diverges at low frequency and must be cut off at $\omega_{\rm ir}\approx2\pi/T_{\rm exp}$, where $T_{\rm exp}$ is the total duration of the experiment. Show that $\chi_\phi(t)\approx(At^2/2\pi)\,[\ln(1/\omega_{\rm ir}t)+\tfrac32-\gamma_E]$, with $\gamma_E = 0.5772$ Euler's constant, and estimate $T_2^*$ for $T_{\rm exp} = 1000$ s.

(d) Explain why the Lindblad equation cannot describe this qubit, and why tunable transmons are operated at the flux where $\partial\omega_q/\partial\Phi = 0$.

## Problem 11 ★★★ Thermal decoherence of a cat state (analytic and computational)

(a) Let $\chi(\xi,t) = \operatorname{Tr}[\rho(t)D(\xi)]$ be the symmetrically ordered characteristic function of an oscillator, with $D(\xi) = e^{\xi a^\dagger-\xi^*a}$ the displacement operator of Module 04. Using $[a,D] = \xi D$, $[a^\dagger,D] = \xi^*D$ and the adjoint form of (3.13) in the rotating frame, show that

$$
\frac{\partial\chi}{\partial t} = -\frac\kappa2\Big(\xi\frac{\partial}{\partial\xi}+\xi^*\frac{\partial}{\partial\xi^*}\Big)\chi-\kappa\big(\bar n+\tfrac12\big)\lvert\xi\rvert^2\chi ,
$$

where $\xi$ is a complex variable (dimensionless), and that the solution is $\chi(\xi,t) = \chi(\xi e^{-\kappa t/2},0)\exp[-(\bar n+\tfrac12)(1-e^{-\kappa t})\lvert\xi\rvert^2]$.

(b) Show that the operator $\lvert\alpha\rangle\langle-\alpha\rvert$ has characteristic function $e^{-\lvert\xi+2\alpha\rvert^2/2}$, and that the mean parity of any operator $O$ is $\operatorname{Tr}(O\,\Pi) = \tfrac{1}{2\pi}\int\chi_O(\xi)\,d^2\xi$, with $\Pi = (-1)^{a^\dagger a}$. Hence derive (3.16), including the expression for $T_D$.

(c) Explain the origin of each of the two thermal corrections in $T_D$.

(d) *Computational.* Modify `03_cat_state_decoherence_wigner.py` to run with $\bar n = 0.5$ and $\bar n = 2$ (you will need a larger Fock truncation; say how you chose it). Verify (3.16) and report $T_D$ for each. Then show numerically and analytically that the Wigner function is non-negative for all $t\ge T_c\ln[(2+2\bar n)/(1+2\bar n)]$, whatever the initial state.

## Problem 12 ★★★ Continuous measurement of a driven qubit (computational)

A qubit with $H = \tfrac12\hbar\Omega\,\sigma_x$ has $\sigma_z$ measured continuously with strength $k$ and efficiency $\eta = 1$, as in (5.3).

(a) Write a simulation of single trajectories. A robust scheme is to alternate, in each step $\Delta t$, the unitary $e^{-i\Omega\sigma_x\Delta t/2}$ with the measurement update $\lvert\psi\rangle\to e^{4k\sigma_z\Delta y}\lvert\psi\rangle/\lVert\cdot\rVert$, where $\Delta y = \langle\sigma_z\rangle\Delta t+\Delta W/\sqrt{8k}$. Explain why this is equivalent to (5.3) for small $\Delta t$ and why it preserves purity exactly.

(b) *Born rule.* With $\Omega = 0$ and initial state $\sqrt{0.7}\,\lvert 0\rangle+\sqrt{0.3}\,\lvert 1\rangle$, run a few thousand trajectories for a time $5/k$. Report the fraction that end near $\lvert 0\rangle$ and explain the result analytically by showing that $\langle\sigma_z\rangle$ is a martingale.

(c) *Ensemble average.* Show from (5.3) that the trajectory average of $r_z = \langle\sigma_z\rangle$ obeys $\ddot r_z+4k\,\dot r_z+\Omega^2r_z = 0$, solve it for $r_z(0)=1$, and compare with the average of your trajectories for $k = 0.1\,\Omega$.

(d) *Zeno regime.* For $k = 2\Omega$ run one long trajectory, count the switches between $r_z\approx+1$ and $r_z\approx-1$, and compare the switching rate with $\Omega^2/8k$. Describe what an individual trajectory looks like in the two regimes of (c) and (d).

## Problem 13 ★★ Four claims to assess

For each statement say whether it is right, wrong, or right in a restricted sense, and justify your answer in a paragraph using the results of this module.

(a) "Decoherence solves the measurement problem: once the density matrix of the apparatus is diagonal in the pointer basis, the apparatus *is* in one of the pointer states and we merely do not know which."

(b) "With enough refocusing pulses the coherence time of a qubit can be extended without limit, in particular beyond $2T_1$."

(c) "A teleseismic wavefront that has lost its coherence across an array, because of scattering in the heterogeneous crust, has decohered in exactly the sense that a dust grain decoheres by scattering air molecules."

(d) "Since the Kraus decomposition of a channel is not unique, quantum jumps are an artefact of the mathematics and do not really happen."

## Problem 14 ★★ Thermal noise of a geophone

A 4.5 Hz geophone element has a moving mass $m = 11$ g and is damped at 0.6 of critical, so $Q = 1/(2\times0.6) = 0.83$. Treat it as an Ohmic-damped oscillator at $T = 300$ K.

(a) Starting from (7.4) in the classical limit, show that the fluctuating force has one-sided spectral density $S_F^{(1)} = 4k_BT\,m\omega_0/Q$ and that the equivalent input acceleration noise is $S_a^{(1)} = 4k_BT\,\omega_0/(mQ)$, independent of frequency.

(b) Evaluate the acceleration noise amplitude in $\text{m}\,\text{s}^{-2}/\sqrt{\text{Hz}}$ and in units of $10^{-9}g/\sqrt{\text{Hz}}$ ($g = 9.81\ \text{m/s}^2$).

(c) Compute the r.m.s. thermal displacement of the mass from equipartition and compare it with the zero-point amplitude $x_{\rm zpf}$. At what temperature would the mode have $\bar n = 1$?

(d) Equipartition fixes the mean energy of the mode at $k_BT$ regardless of $Q$. Explain why a high-$Q$ suspension nevertheless gives a quieter instrument, and what in the quantum form of (7.2) cannot be reduced by any choice of $Q$ or $T$.
