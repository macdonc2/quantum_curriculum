# Module 04 problems: The harmonic oscillator

Difficulty marks are defined in [notation.md](../notation.md): ★ direct application (15–30 minutes), ★★ multi-step (about an hour), ★★★ computational or research-flavoured (several hours). Equation numbers refer to the [module notes](README.md). Full solutions are in [solutions.md](solutions.md).

Constants: $\hbar = 1.0546\times10^{-34}$ J s, $h = 2\pi\hbar = 6.6261\times10^{-34}$ J s, $k_B = 1.3807\times10^{-23}$ J/K, atomic mass unit $\text{u} = 1.6605\times10^{-27}$ kg, $e = 1.6022\times10^{-19}$ C, $c = 2.9979\times10^{8}$ m/s, $R = 8.3145$ J mol⁻¹ K⁻¹, $N_A = 6.0221\times10^{23}$ mol⁻¹.

Throughout, $x_{\rm zpf}=\sqrt{\hbar/2m\omega}$ and $p_{\rm zpf}=\sqrt{\hbar m\omega/2}$ are the zero-point amplitudes of (1.2), $\hat a$ is the annihilation operator of (2.1), and $\lvert n\rangle$ are the number states.

---

## Problem 1 ★ Matrix elements and a quartic perturbation

An oscillator of mass $m$ and angular frequency $\omega$ is in the number state $\lvert n\rangle$.

(a) Using only $\hat x = x_{\rm zpf}(\hat a+\hat a^\dagger)$ and (2.5), show that $\langle n\vert\hat x^4\vert n\rangle = 3x_{\rm zpf}^4\,(2n^2+2n+1)$.

(b) Show that $\langle n\vert\hat x^3\vert n\rangle = 0$, and give the one-line symmetry reason.

(c) A weak quartic term $\lambda\hat x^4$ (with $\lambda$ in J/m⁴) is added to the Hamiltonian. To first order in $\lambda$, each level shifts by the expectation value of the perturbation in the unperturbed state (a result derived in [Module 07](../07-approximation-methods/README.md); take it as given). Find the transition frequencies $(E_{n+1}-E_n)/\hbar$ and state whether a positive $\lambda$ makes the level spacing grow or shrink with $n$.

*Answer form:* closed-form expressions in $n$, $x_{\rm zpf}$, $\lambda$, $\omega$.

## Problem 2 ★ Why the vibrations of air are frozen (real system)

The harmonic vibrational wavenumbers of the two main constituents of air are $\omega_e = 2358.57$ cm⁻¹ for $^{14}\mathrm{N}_2$ and $\omega_e = 1580.19$ cm⁻¹ for $^{16}\mathrm{O}_2$ (Huber and Herzberg, as tabulated in the NIST Chemistry WebBook). Treat each vibration as a harmonic oscillator with $\hbar\omega = hc\,\omega_e$.

(a) Compute the characteristic vibrational temperature $\theta_{\rm vib}=\hbar\omega/k_B$ of each molecule.

(b) Using the Einstein function (7.4), compute the vibrational contribution to the molar heat capacity of each gas at $T=300$ K and at $T=1000$ K, in J mol⁻¹ K⁻¹.

(c) For air taken as 79% N₂ and 21% O₂ by mole, what fraction of the translational-plus-rotational value $C_V=\tfrac52R$ does vibration add at 300 K and at 1000 K?

(d) What is the mean number of vibrational quanta per N₂ molecule at 300 K?

*Answer form:* numbers with units, two to three significant figures.

## Problem 3 ★ A kilogram-scale oscillator near its ground state (real system)

In the experiment of Whittle et al. (2021), the differential motion of the LIGO mirrors was turned by feedback into an oscillator of effective mass $m = 10$ kg and frequency $\omega/2\pi = 148$ Hz, and cooled to a reported mean occupation $\bar n = 10.8$ at an effective temperature of 77 nK.

(a) Compute $x_{\rm zpf}$, $p_{\rm zpf}$, the zero-point velocity $p_{\rm zpf}/m$, and $\hbar\omega/k_B$.

(b) How many quanta would this mode hold in equilibrium at 300 K, and what would its r.m.s. displacement be?

(c) Compute $k_BT/\hbar\omega$ and the Bose–Einstein occupation (7.2) at $T = 77$ nK. Which one reproduces the quoted 10.8, and why do they differ by almost exactly $\tfrac12$?

(d) Compute the r.m.s. displacement at $\bar n = 10.8$ from (7.3).

(e) If the ground state of this oscillator were squeezed by 3 dB in position, what would $r$, $\Delta x$ and the mean number of quanta be?

*Answer form:* numbers with units.

## Problem 4 ★★ Coherent states of a trapped ion (real system)

A $^9\mathrm{Be}^+$ ion ($m = 9.012$ u) is confined in a harmonic trap with $\omega/2\pi = 11.2$ MHz, as in Worked example 2.

(a) Starting from the expansion (5.2), prove that $\langle\beta\vert\alpha\rangle = \exp(-\tfrac12\lvert\alpha\rvert^2-\tfrac12\lvert\beta\rvert^2+\beta^*\alpha)$ and hence $\lvert\langle\beta\vert\alpha\rangle\rvert^2 = e^{-\lvert\alpha-\beta\rvert^2}$.

(b) Two coherent states have the same mean momentum and mean positions differing by $\Delta X$. Express their overlap in terms of $\Delta X/x_{\rm zpf}$. How far apart, in nm, must the two wave packets be for the overlap $\lvert\langle\beta\vert\alpha\rangle\rvert^2$ to be below 1%?

(c) The ion is prepared in a coherent state with $\lvert\alpha\rvert = 3$. Find the mean number of quanta, its standard deviation, the mean energy in units of $\hbar\omega$ and in µeV, the probability of finding the ion in $\lvert0\rangle$, the amplitude of the oscillation of $\langle\hat x\rangle$ in nm, and the peak value of $\langle\hat p\rangle/m$ in m/s.

(d) Using the Heisenberg-picture solution (4.1), show that $\Delta x(t) = x_{\rm zpf}$ at all times for a coherent state, without using (5.7).

*Answer form:* derivations for (a), (d); numbers with units for (b), (c).

## Problem 5 ★★ Squeezing by a sudden change of frequency

An oscillator of mass $m$ is in the ground state of a well of frequency $\omega$. At $t=0$ the frequency is changed instantaneously to $\omega'$.

(a) Show that immediately after the change the state is a squeezed vacuum of the new oscillator, and find the squeeze parameter $r$ and which quadrature (position or momentum) is squeezed, as a function of $\omega'/\omega$.

(b) Find the mean number of quanta of the new oscillator, and check your result by computing the mean energy $\langle\hat p^2/2m+\tfrac12m\omega'^2\hat x^2\rangle$ directly in the old ground state.

(c) Using (6.4), find the probability that a measurement finds the new oscillator in its ground state, and in its second excited state.

(d) Give $\Delta x(t)$ for $t>0$.

(e) Evaluate $r$, the squeezing in dB, $\bar n$ and the two probabilities of (c) for $\omega'/\omega = 4$.

*Answer form:* closed-form expressions, then numbers.

## Problem 6 ★★ The Wigner function of one quantum, from the definition

(a) Using the wavefunction $\psi_1(x)$ of (3.3) in the definition (8.1), compute $W_1(x,p)$ by direct integration. Work in the dimensionless variables $q = x/\ell$ and $\kappa = p\ell/\hbar$, and show that your result agrees with (8.7) for $n=1$.

(b) Verify that $\int W_1\,dp = \lvert\psi_1(x)\rvert^2$.

(c) Find the region of phase space where $W_1<0$. What is its extent in position, in units of $x_{\rm zpf}$, and what area does it occupy in units of $h = 2\pi\hbar$?

(d) Compute the integral of $W_1$ over the negative region and the "negativity volume" $\iint\lvert W_1\rvert\,dx\,dp-1$.

*Answer form:* derivation; closed-form numbers for (c), (d).

## Problem 7 ★★ Explain and criticise

Each statement below contains an error or a misleading claim. For each, say what is wrong and give the correct statement, with a supporting estimate or equation where one is needed. A good answer is one short paragraph per item.

(a) "After the 2004 Sumatra–Andaman earthquake the Earth's mode $_0S_2$ was in the number state $\lvert n\rangle$ with $n\approx10^{47}$."

(b) "A squeezed state has $\Delta x<x_{\rm zpf}$, so it beats the Heisenberg uncertainty principle."

(c) "The Wigner function of a thermal state is a positive Gaussian, so a thermal oscillator is a classical object and its heat capacity is $k_B$."

(d) "Because every mode of a crystal has zero-point energy $\tfrac12\hbar\omega$, a crystal at $T=0$ is a reservoir from which that energy could in principle be extracted."

(e) "A phonon of wavenumber $k$ in a chain of $N$ atoms means that one particular atom is vibrating with energy $\hbar\omega_k$."

## Problem 8 ★★ The recoil-free fraction of $^{57}$Fe (real system)

The Mössbauer transition of $^{57}$Fe emits a $\gamma$-ray of energy $E_\gamma = 14.41$ keV from a nucleus of mass $M = 56.94$ u. The excited state has a half-life of 98.3 ns.

(a) Compute the photon wavenumber $k$, the recoil energy $E_R=\hbar^2k^2/2M$ of a free nucleus (in meV and as a temperature $E_R/k_B$), and the natural linewidth $\Gamma=\hbar/\tau$ (with $\tau$ the mean life). By what factor does the recoil shift of a free nucleus exceed the linewidth?

(b) A single oscillator in the number state $\lvert n\rangle$ receives the momentum kick $e^{ik\hat x}=\hat D(i\eta)$ of (9.6). Use the result $\langle n\vert\hat D(\gamma)\vert n\rangle = e^{-\lvert\gamma\rvert^2/2}L_n(\lvert\gamma\rvert^2)$ from Section 8.3 to show that, for $\eta\ll1$, the probability that $n$ is unchanged is $1-\eta^2(2n+1)$ to leading order.

(c) In a crystal the displacement of an atom along the photon direction is a sum over normal modes $s$, each contributing its own small $\eta_s = k\,x_{{\rm zpf},s}$, where $x_{{\rm zpf},s}$ is the zero-point amplitude of the atom's motion in mode $s$. Argue that the probability $f$ that *no* mode changes its occupation, for a crystal in thermal equilibrium, is $f=\exp(-k^2\langle\hat x^2\rangle)$, where $\langle\hat x^2\rangle$ is the atom's total mean-square displacement along the photon direction.

(d) In the Debye model, with the density of states (11.2) and $N$ atoms of mass $M$, show that

$$
k^2\langle\hat x^2\rangle = \frac{6E_R}{k_B\theta_D}\left[\frac14+\Big(\frac{T}{\theta_D}\Big)^2\int_0^{\theta_D/T}\frac{t\,dt}{e^t-1}\right].
$$

(e) Evaluate $f$ for $^{57}$Fe in α-iron ($\theta_D = 470$ K) at $T=0$ and at $T = 295$ K, and the r.m.s. displacement $\sqrt{\langle\hat x^2\rangle}$ at both temperatures. (The integral must be done numerically at 295 K.)

*Answer form:* derivations; numbers with units.

## Problem 9 ★★ Switching on a force: sudden versus adiabatic (real system)

A force is switched on with a finite rise time, $F(t) = F_0\,(1-e^{-t/\tau})$ for $t>0$, acting on an oscillator initially in its ground state.

(a) Use (9.3) to find $\alpha(t)$ for $t\gg\tau$. Show that it consists of a constant part $\alpha_{\rm eq}$, which is the classical equilibrium displacement $x_{\rm eq}=F_0/m\omega^2$ expressed in units of $2x_{\rm zpf}$, and a part rotating at $\omega$.

(b) Hence show that, relative to the displaced equilibrium, the oscillator is left in a coherent state with mean number of quanta

$$
\bar n_{\rm exc} = \left(\frac{x_{\rm eq}}{2x_{\rm zpf}}\right)^{2}\frac{1}{1+\omega^2\tau^2}.
$$

(c) Interpret the limits $\omega\tau\to0$ and $\omega\tau\to\infty$. Obtain the first directly, without (9.3), from the overlap of the old ground state with the states of the displaced well.

(d) For the $^9\mathrm{Be}^+$ ion of Problem 4 ($\omega/2\pi = 11.2$ MHz), a uniform electric field of 100 V/m is switched on. Compute $x_{\rm eq}$ and $\alpha_{\rm eq}$, and then $\bar n_{\rm exc}$ and the probability of remaining in the (displaced) ground state for rise times $\tau = 0$, 10 ns, 100 ns and 1 µs.

*Answer form:* derivation; a small table of numbers for (d).

## Problem 10 ★★ Zero-point motion in a chain (real numbers)

Consider the chain of Section 10.2 with $N\gg1$ atoms in its ground state.

(a) From (10.6), show that the zero-point variance of a bond length is

$$
\big\langle(\hat u_{j+1}-\hat u_j)^2\big\rangle = \frac{\hbar}{2NK}\sum_{k\ne0}\omega_k \;\xrightarrow{N\to\infty}\; \frac{2\hbar}{\pi\sqrt{Km}} .
$$

(b) Show that the zero-point energy per atom is $(2/\pi)\hbar\sqrt{K/m}$ for $N\to\infty$.

(c) Show that at temperature $T$ the bond-length variance becomes $\frac{\hbar}{2NK}\sum_{k\ne0}\omega_k\coth(\hbar\omega_k/2k_BT)$, and that its high-temperature limit is $k_BT/K$, independent of $\hbar$ and of $m$.

(d) Show that, in contrast, the variance of a single atom's displacement, $\langle\hat u_j^2\rangle$ with the centre of mass held fixed, grows as $(\hbar/2\pi m\omega_0)\ln N$ in the ground state, where $\omega_0=\sqrt{K/m}$. What does this say about long-range order in a one-dimensional crystal?

(e) Evaluate (a) and (b) for a chain with the mass of an iron atom, $m = 55.845$ u, spacing $d = 2.48$ Å, and $K$ chosen to give a sound speed $c = 5.94$ km/s. Express the r.m.s. bond fluctuation in pm and as a percentage of $d$, and the zero-point energy per atom in meV. At what temperature does the classical bond fluctuation $\sqrt{k_BT/K}$ equal the zero-point value?

*Answer form:* derivations; numbers with units for (e).

## Problem 11 ★★ Is the mantle classical? (real system)

Forsterite, Mg₂SiO₄, has at ambient conditions $v_P = 8.59$ km/s, $v_S = 5.02$ km/s, density $\rho = 3222$ kg/m³, molar mass 140.69 g/mol, and seven atoms per formula unit.

(a) Compute the atomic number density, the Debye velocity and the Debye temperature from (11.3).

(b) Compute the classical (Dulong–Petit) heat capacity per mole of formula units and per kilogram.

(c) Using the Debye function (11.4) (numerical integration is needed), compute $C_V$ as a fraction of the classical value at 300 K, 1600 K and 2000 K. Compare the two high-temperature values with the expansion (11.5).

(d) Below what temperature is the Debye heat capacity less than half its classical value?

(e) In one or two sentences each: why is the quantum correction to the lattice heat capacity of the upper mantle small, and what do Worked example 3 and Figure 6 suggest about the reliability of your 300 K value?

*Answer form:* numbers with units; short prose for (e).

## Problem 12 ★★★ Decoherence of a cat state (computational)

Extend `code/02_coherent_squeezed_wigner.py`. A damped oscillator in a zero-temperature environment obeys the master equation ([Module 14](../14-open-systems-decoherence/README.md) derives it; here it is a recipe)

$$
\frac{d\hat\rho}{dt} = -\frac{i}{\hbar}[\hat H,\hat\rho]+\kappa\Big(\hat a\hat\rho\hat a^\dagger-\tfrac12\hat a^\dagger\hat a\hat\rho-\tfrac12\hat\rho\hat a^\dagger\hat a\Big),
$$

with $\kappa$ the energy damping rate (s⁻¹) and $\hat H=\hbar\omega\hat a^\dagger\hat a$. In QuTiP this is `qutip.mesolve(H, rho0, tlist, c_ops=[np.sqrt(kappa) * a])`.

(a) Starting from the even cat state $\propto\lvert\gamma\rangle+\lvert-\gamma\rangle$ with $\gamma=2$, integrate to $\kappa t = 1$ and plot the Wigner function at $\kappa t = 0$, 0.05, 0.2 and 1. Work in the frame rotating at $\omega$ (set $\hat H=0$); explain why that is legitimate here.

(b) Compute the mean number $\langle\hat n\rangle(t)$ and the parity $\langle\hat\Pi\rangle(t)$, and compare the parity with the analytic prediction

$$
\langle\hat\Pi\rangle(t) = \frac{e^{-2\gamma^2e^{-\kappa t}}+e^{-2\gamma^2(1-e^{-\kappa t})}}{1+e^{-2\gamma^2}} .
$$

Assert agreement to $10^{-5}$.

(c) Derive that formula, given that under this master equation a coherent state $\lvert\gamma\rangle$ evolves into $\lvert\gamma e^{-\kappa t/2}\rangle$ and the operator $\lvert\gamma\rangle\langle-\gamma\rvert$ evolves into $e^{-2\gamma^2(1-e^{-\kappa t})}\lvert\gamma e^{-\kappa t/2}\rangle\langle-\gamma e^{-\kappa t/2}\rvert$.

(d) From (c), the interference term decays initially at the rate $2\gamma^2\kappa$. Show that correspondingly $d\langle\hat\Pi\rangle/dt = -2\gamma^2\kappa\tanh\gamma^2$ at $t=0$, and confirm this numerically for $\gamma = 1, 2, 3$. State the result in words: how does the lifetime of the superposition compare with the lifetime of the energy, and what does that imply for an object with $\gamma\sim10^{10}$?

*Answer form:* a script with assertions, one figure, and a paragraph of interpretation.

## Problem 13 ★★★ Entanglement in the ground state of coupled oscillators (computational)

Two oscillators of mass $m$ and frequency $\omega$ are coupled by a spring: $\hat H=\sum_{j=1,2}\big(\hat p_j^2/2m+\tfrac12m\omega^2\hat x_j^2\big)+\tfrac12K(\hat x_1-\hat x_2)^2$. Let $\epsilon = K/m\omega^2$ be the dimensionless coupling.

(a) Derive (10.8): the reduced state of oscillator 1 in the ground state is thermal with $2\bar n_1+1 = (\omega_++\omega_-)/2\sqrt{\omega_+\omega_-}$, and write the entanglement entropy $S(\epsilon)$ using (7.5), with $k_B$ set to 1 (entropy in nats).

(b) Find the leading behaviour of $\bar n_1$ and $S$ for $\epsilon\ll1$ and for $\epsilon\gg1$.

(c) Verify (a) numerically for $\epsilon = 0.1$, 1.5 and 10 by diagonalising $\hat H$ in a truncated two-mode Fock space, tracing out oscillator 2, and computing the von Neumann entropy of the result. Report how many Fock levels per oscillator are needed for six-digit agreement at each coupling.

(d) Extend `code/04_phonon_chain.py`: for the chain with an added on-site spring (so that $\omega_k^2=\omega_p^2+4\omega_0^2\sin^2(kd/2)$, with correlation length $\xi=d\,\omega_0/\omega_p$), compute the entanglement entropy between the left and right halves of an *open* chain (free ends) of 400 sites cut in the middle, for $\xi/d = 5, 10, 20, 40$. Show that it grows as $\tfrac16\ln\xi$, half the coefficient found in the script for a block with two ends, and explain the factor of two.

(e) Explain in a paragraph why the reduced state looks thermal although the whole system is in a pure state at zero temperature, and what plays the role of the "temperature".

*Answer form:* derivation; a script with assertions; a short explanation.
