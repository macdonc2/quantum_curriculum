# Module 02 problems: The formalism

Fourteen problems. Difficulty marks are defined in [notation.md](../notation.md): ★ direct application, ★★ multi-step, ★★★ computational or research-flavoured. Equation numbers refer to the [module notes](README.md). Solutions are in [solutions.md](solutions.md).

Constants to use where needed: $\hbar = 1.0546\times10^{-34}$ J s, $h = 6.6261\times10^{-34}$ J s, $k_B = 1.3806\times10^{-23}$ J/K, $e = 1.6022\times10^{-19}$ C, $c = 2.9979\times10^{8}$ m/s, $m_e = 9.1094\times10^{-31}$ kg, atomic mass unit $u = 1.6605\times10^{-27}$ kg, $\hbar c = 1.9733\times10^{-7}$ eV m.

| # | Topic | Mark | Type |
|---|---|---|---|
| 1 | Born rule and Lüders rule for spin 1 | ★ | calculation |
| 2 | A polariser stack that rotates polarisation | ★ | real system |
| 3 | The proton-precession magnetometer | ★ | real system |
| 4 | Momentum on an interval and on a half-line | ★★ | proof |
| 5 | Uncertainty relations on the Bloch sphere | ★★ | proof |
| 6 | Chirped Gaussians: vibroseis and delta-kick collimation | ★★ | real system |
| 7 | Mandelstam–Tamm bounds for ammonia and for a free electron | ★★ | real system |
| 8 | Heisenberg picture and the standard quantum limit | ★★ | real system |
| 9 | Reactor and accelerator neutrino experiments | ★★ | real system |
| 10 | The matter resonance inside the Earth | ★★ | real system |
| 11 | Strangeness oscillations of neutral kaons | ★★ | real system |
| 12 | The Bloch–Siegert shift | ★★ | computational |
| 13 | Continuous measurement and the Zeno crossover | ★★★ | computational |
| 14 | Four statements to criticise | ★ | explain |

---

## Problem 1 ★ Born rule and Lüders rule for spin 1

A spin-1 particle has a three-dimensional state space with basis $\lvert{+1}\rangle,\lvert 0\rangle,\lvert{-1}\rangle$, the eigenvectors of $\hat S_z$ with eigenvalues $+\hbar, 0, -\hbar$. In this basis

$$
\hat S_x = \frac{\hbar}{\sqrt2}\begin{pmatrix}0&1&0\\1&0&1\\0&1&0\end{pmatrix},
\qquad
\lvert\varphi\rangle = \frac{1}{\sqrt3}\bigl(\lvert{+1}\rangle+\lvert 0\rangle+\lvert{-1}\rangle\bigr).
$$

**Symbols:** $\hat S_x,\hat S_z$ are components of the spin angular momentum (J s); $\lvert\varphi\rangle$ is the prepared state.

(a) Find the eigenvalues and normalised eigenvectors of $\hat S_x$ and write its spectral decomposition (2.1).

(b) $\hat S_x$ is measured on $\lvert\varphi\rangle$. Give the probability of each outcome, the expectation value $\langle\hat S_x\rangle$ and the uncertainty $\Delta S_x$.

(c) Instead, $\hat S_z^2$ is measured on $\lvert\varphi\rangle$. Its eigenvalue $\hbar^2$ is doubly degenerate. Give the probability of each outcome and the state after each.

(d) After the measurement of $\hat S_z^2$ in (c), and without sorting on its result, $\hat S_x$ is measured. Find the distribution of $\hat S_x$ outcomes. Repeat with $\hat S_z$ in place of $\hat S_z^2$ as the first measurement. You now have three distributions for $\hat S_x$: from (b) and the two of this part. Explain in two or three sentences why they differ.

*Answer form:* exact fractions or surds, with decimal values to three figures.

## Problem 2 ★ A polariser stack that rotates polarisation

Horizontally polarised photons meet a stack of $N$ linear polarisers. The transmission axis of the $k$th polariser is at angle $k\pi/2N$ to the horizontal, so that the last is vertical.

(a) For ideal polarisers show that the transmitted fraction is $T_N = \cos^{2N}(\pi/2N)$ and that every transmitted photon is vertically polarised. Evaluate $T_N$ for $N = 1, 2, 3, 5, 10$.

(b) Show that $T_N\approx\exp(-\pi^2/4N)$ for large $N$ and find the smallest $N$ for which $T_N\ge0.90$, checking your answer against the exact formula.

(c) Real polarisers lose light. Suppose each transmits a fraction $\kappa = 0.98$ of the photons polarised along its axis and none of those polarised perpendicular to it. Find the number $N_{\rm opt}$ that maximises the transmission and the maximum transmission.

(d) State which element of the quantum Zeno effect (section 10) corresponds to each of: the polarisers, the angle step $\pi/2N$, the loss $1-\kappa$.

*Answer form:* numbers to three significant figures; a short paragraph for (d).

## Problem 3 ★ The proton-precession magnetometer

A proton-precession magnetometer polarises the protons in a hydrogen-rich liquid with a strong field along $x$, switches that field off abruptly, and records the signal from the proton magnetisation precessing about the Earth's field $\mathbf B = B\hat{\mathbf z}$. Take $B = 48.0$ µT and the proton gyromagnetic ratio $\gamma_p/2\pi = 42.577$ MHz/T. The spin Hamiltonian is $\hat H = -\gamma_p B\,\hat S_z$ with $\hat S_z = \tfrac{\hbar}{2}\sigma_z$.

(a) Write $\hat H$ in the form (8.3), give the precession vector $\boldsymbol\Omega$ and compute the precession frequency in Hz.

(b) A proton starts in the $+x$ eigenstate of $\sigma_x$. Find its Bloch vector $\mathbf r(t)$, state the sense of rotation, and give the probability that a measurement of $\sigma_x$ at time $t$ yields $+1$.

(c) What frequency change corresponds to a field change of 1 nT? If a frequency could be resolved only to the reciprocal of the record length, how long a record would 1 nT require? Comment on why real instruments, whose signals last a few seconds, do much better than this.

(d) Compute the energy splitting $\hbar\gamma_pB$ in eV and the equilibrium polarisation $\tanh(\hbar\gamma_pB/2k_BT)$ at $T=300$ K, first in the Earth's field and then in a polarising field of 10 mT. What does this say about why the polarising field is needed?

*Answer form:* numerical values with units to three or four significant figures.

## Problem 4 ★★ Momentum on an interval and on a half-line

Let $\hat p = -i\hbar\,d/dx$ act on square-integrable functions on $[0,L]$.

(a) Derive (2.4) and show that the boundary term vanishes for all $\phi,\psi$ in the domain if the domain is defined by $\psi(L) = e^{i\alpha}\psi(0)$ with a fixed real $\alpha$. Find the eigenvalues and normalised eigenfunctions, and check that the eigenfunctions are orthogonal.

(b) Now define the domain by $\psi(0)=\psi(L)=0$. Show that $\hat p$ is symmetric on this domain but has no eigenfunctions in it. Show that its adjoint, which acts as $-i\hbar\,d/dx$ on functions with no boundary condition, has every complex number as an eigenvalue. Conclude that $\hat p$ with these boundary conditions is not an observable.

(c) On the half-line $[0,\infty)$ with $\psi(0)=0$, show that the adjoint has a normalisable eigenfunction with eigenvalue $+i\hbar\kappa$ for every $\kappa>0$ but none with eigenvalue $-i\hbar\kappa$. (This asymmetry is what prevents any self-adjoint extension.)

(d) Interpret (c) using section 7.1: what goes wrong with the translation operator $\hat T(a)$ on a half-line?

(e) The Hamiltonian of a particle in a box, $\hat H = -(\hbar^2/2m)\,d^2/dx^2$ with $\psi(0)=\psi(L)=0$, is self-adjoint, although it is "$\hat p^2/2m$" and $\hat p$ with these boundary conditions is not. Verify that $\hat H$ has a complete orthonormal set of eigenfunctions in its domain and explain why there is no contradiction.

*Answer form:* derivations; eigenvalues and eigenfunctions as formulas.

## Problem 5 ★★ Uncertainty relations on the Bloch sphere

Let $\hat A = \mathbf a\cdot\boldsymbol\sigma$ and $\hat B = \mathbf b\cdot\boldsymbol\sigma$ with unit vectors $\mathbf a,\mathbf b$, and let the state have Bloch vector $\mathbf r$. You may use $(\mathbf a\cdot\boldsymbol\sigma)(\mathbf b\cdot\boldsymbol\sigma) = (\mathbf a\cdot\mathbf b)\mathbb{1} + i(\mathbf a\times\mathbf b)\cdot\boldsymbol\sigma$.

(a) Show that $(\Delta A)^2 = 1-(\mathbf a\cdot\mathbf r)^2$, $\operatorname{Cov}(A,B) = \mathbf a\cdot\mathbf b-(\mathbf a\cdot\mathbf r)(\mathbf b\cdot\mathbf r)$ and $\tfrac{1}{2i}\langle[\hat A,\hat B]\rangle = (\mathbf a\times\mathbf b)\cdot\mathbf r$.

(b) Using the Gram-determinant identity $[(\mathbf a\times\mathbf b)\cdot\mathbf r]^2 = \det G$, where $G$ is the $3\times3$ matrix of scalar products of $\mathbf a,\mathbf b,\mathbf r$, prove that

$$
(\Delta A)^2(\Delta B)^2 - \operatorname{Cov}(A,B)^2 - \bigl[(\mathbf a\times\mathbf b)\cdot\mathbf r\bigr]^2 = \bigl(1-\lvert\mathbf r\rvert^2\bigr)\bigl(1-(\mathbf a\cdot\mathbf b)^2\bigr).
$$

Hence every pure state ($\lvert\mathbf r\rvert=1$) saturates the Schrödinger relation (5.1), as section 5.2 argued abstractly.

(c) For $\mathbf a=\hat{\mathbf x}$, $\mathbf b=\hat{\mathbf y}$, find all pure states that saturate the Robertson relation (5.2), and all pure states for which the Robertson bound is zero. Check (a) and (b) numerically for the state with $\theta=60°$, $\phi=45°$.

(d) Looking ahead to Module 13: a mixed state of a two-level system has a Bloch vector with $\lvert\mathbf r\rvert<1$, and the formulas of (a) still hold. What does the identity in (b) say about mixed states?

*Answer form:* proofs; for (c) a geometric description of the sets of states and numbers to three figures.

## Problem 6 ★★ Chirped Gaussians: vibroseis and delta-kick collimation

(a) For the wavefunction (5.4) with $x_0=p_0=0$, compute $\Delta x$, $\Delta p$ and $\operatorname{Cov}(x,p)$ by direct integration and confirm (5.5).

(b) *Vibroseis.* Model a sweep as $s(t) = \exp(-t^2/4\sigma_t^2)\exp[i(\omega_ct+\tfrac12\kappa t^2)]$, a Gaussian envelope of rms duration $\sigma_t$ (for $\lvert s\rvert^2$) with linearly swept instantaneous angular frequency $\omega_c+\kappa t$. Take a sweep from 8 to 80 Hz in 12 s, so $\kappa = 2\pi\times6\ \text{rad/s}^2$, and $\sigma_t = 3$ s. Using the correspondence $x\to t$, $p/\hbar\to\omega$, find the chirp parameter $\beta$, the rms bandwidth $\sigma_\omega$ (of the power spectrum $\lvert S(\omega)\rvert^2$), the product $\sigma_t\sigma_\omega$, and the rms duration of the wavelet obtained when the spectral phase is removed and the amplitude spectrum $\lvert S(\omega)\rvert$ is kept. Then find the rms duration of the true correlated (Klauder) wavelet, the autocorrelation of the sweep, whose amplitude spectrum is $\lvert S(\omega)\rvert^2$. All rms durations refer to the squared modulus of the signal.

(c) *Matter waves.* A ⁸⁷Rb atom ($m = 86.909\,u$) starts in a minimum-uncertainty Gaussian packet with $\sigma_0 = 1.0$ µm and expands freely for $t = 100$ ms. Compute the spreading time $\tau = 2m\sigma_0^2/\hbar$, the chirp parameter $\beta$, the width $\sigma(t)$ and the rms velocity spread.

(d) At that moment a brief harmonic potential is flashed on. It multiplies the wavefunction by $\exp(-i\beta x^2/4\sigma^2)$, exactly cancelling the chirp ("delta-kick collimation"). Find the new velocity spread and express both spreads as effective temperatures $T_{\rm eff} = m(\Delta v)^2/k_B$. Explain in what sense the correlation in (b) and the kick in (d) are, and are not, the same operation.

*Answer form:* derivation for (a); numbers with units to three figures for (b) to (d).

## Problem 7 ★★ Mandelstam–Tamm bounds for ammonia and for a free electron

(a) A two-level system with energies $E_0\mp A$ and eigenstates $\lvert S\rangle,\lvert A\rangle$ is prepared in $\lvert\psi\rangle = \cos\alpha\lvert S\rangle+\sin\alpha\lvert A\rangle$. Compute $\Delta E$ and the survival probability $S(t)$, and prove directly that $S(t)\ge\cos^2(\Delta E\,t/\hbar)$ for $0\le t\le\pi\hbar/2\Delta E$. For which $\alpha$ is the bound saturated? For which $\alpha$ does the state ever become orthogonal to its initial value?

(b) For ammonia ($2A = h\times23.870$ GHz) prepared in $\lvert L\rangle = (\lvert S\rangle+\lvert A\rangle)/\sqrt2$, compute the time to reach $\lvert R\rangle$ and compare with the bound (6.8).

(c) A free electron is prepared in a Gaussian packet at rest with $\sigma_0 = 1.0$ nm. Show that $\Delta E = \hbar^2/(4\sqrt2\,m\sigma_0^2)$ and that the survival probability is $S(t) = [1+(t/2\tau)^2]^{-1/2}$ with $\tau = 2m\sigma_0^2/\hbar$. Evaluate $\tau$, $\Delta E$ in meV, and the Mandelstam–Tamm time $\pi\hbar/2\Delta E$. Verify the short-time expansion (6.9) and comment on whether the bound is informative here.

*Answer form:* proofs for (a) and the formulas in (c); numbers to three figures.

## Problem 8 ★★ Heisenberg picture and the standard quantum limit

A free particle of mass $m$ has $\hat H = \hat p^2/2m$.

(a) Solve the Heisenberg equations of motion and show that for any initial state

$$
(\Delta x)^2_t = (\Delta x)^2_0 + \frac{2t}{m}\operatorname{Cov}(x,p)_0 + \frac{t^2}{m^2}(\Delta p)^2_0 .
$$

**Symbols:** the subscript denotes the time at which the variance or covariance is evaluated.

(b) For an initial minimum-uncertainty Gaussian of width $\sigma_0$, find the $\sigma_0$ that minimises $(\Delta x)_t$ at a given later time $t$, and the minimum value.

(c) Evaluate that minimum for (i) a 40 kg mirror of a gravitational-wave interferometer with $t=10$ ms, and (ii) a ⁸⁷Rb atom ($m=86.909\,u$) in an atom gravimeter with $t=0.10$ s. Does (ii) limit the gravimeter's sensitivity to $g$? Answer qualitatively.

(d) Show that an initial chirped Gaussian (5.4) with $\beta<0$ has a width that first decreases, reaching the minimum $\sigma/\sqrt{1+\beta^2}$. Explain why this does not contradict (6.5).

*Answer form:* derivations; numbers with units to two figures.

## Problem 9 ★★ Reactor and accelerator neutrino experiments

Use (W1.3) and the parameters $\Delta m^2_{21} = 7.49\times10^{-5}$ eV², $\Delta m^2_{31} = 2.513\times10^{-3}$ eV², $\Delta m^2_{32} = 2.438\times10^{-3}$ eV², $\sin^22\theta_{13} = 0.0866$, and an effective $\sin^22\theta = 0.993$ for muon-neutrino disappearance.

(a) *NOvA.* $L = 810$ km. Find the muon-neutrino survival probability at $E = 2.0$ GeV and the energy of the first oscillation maximum (phase $\pi/2$).

(b) *Daya Bay.* For reactor antineutrinos of $E=4.0$ MeV, compute the disappearance probability $1-P_{ee}\approx\sin^22\theta_{13}\sin^2(1.267\,\Delta m^2_{31}L/E)$ at a far detector ($L=1.65$ km) and at a near detector ($L=0.50$ km). Why does the experiment use both?

(c) *Coherence.* The two mass components of a neutrino of energy $E$ travel at slightly different speeds. Show that $\Delta v/c\approx\Delta m^2c^4/2E^2$ and compute the separation of the $\nu_1$ and $\nu_3$ components of a 4 MeV antineutrino after 52.5 km. What does this imply about the size of the neutrino wave packet if the oscillation is to remain visible?

(d) *JUNO.* At $L = 52.5$ km the survival probability contains a fast oscillation governed by $\Delta m^2_{31}$. Find its phase at $E = 3.0$ MeV and the energy interval $\delta E$ over which the fast oscillation completes one cycle near 3 MeV. Compare with a detector energy resolution of $3\%/\sqrt{E[\text{MeV}]}$.

*Answer form:* numbers to two or three significant figures with units.

## Problem 10 ★★ The matter resonance inside the Earth

In matter of electron density $n_e$ the two-flavour Hamiltonian (W1.2) for the $\nu_e$–$\nu_x$ system (with $\nu_x$ the relevant combination of $\nu_\mu$ and $\nu_\tau$) acquires an extra term $V$ in the $\nu_e\nu_e$ element, with $V = 7.63\times10^{-14}\ \text{eV}\times\rho[\text{g/cm}^3]\,Y_e$.

**Symbols:** $\rho$ is the mass density, $Y_e$ the number of electrons per nucleon, $\theta$ the vacuum mixing angle, and $a\equiv2EV/\Delta m^2c^4$ (dimensionless).

(a) Using (8.6), show that the mixing angle in matter obeys

$$
\sin^22\theta_m = \frac{\sin^22\theta}{(\cos2\theta-a)^2+\sin^22\theta},
$$

and that the level splitting is $(\Delta m^2c^4/2E)\sqrt{(\cos2\theta-a)^2+\sin^22\theta}$. Identify the resonance condition, the minimum gap and the full width at half maximum of the resonance in $a$.

(b) Take $\Delta m^2_{31} = 2.513\times10^{-3}$ eV² and $\sin^2\theta_{13} = 0.02215$. Compute the resonance energy and the width in energy for the crust ($\rho=2.8$, $Y_e=0.50$), the mantle ($\rho=4.5$, $Y_e=0.496$) and the outer core ($\rho=11.0$, $Y_e=0.467$).

(c) At resonance the oscillation length is $L_{\rm osc}/\sin2\theta$, with $L_{\rm osc}$ the vacuum value. A neutrino crosses the mantle along the longest chord that just misses the core (Earth radius 6371 km, core radius 3480 km). Treating the mantle as uniform with the density of (b), compute the $\nu_e\to\nu_x$ transition probability at the resonance energy and compare it with the vacuum probability for the same $L$ and $E$.

(d) For which sign of $\Delta m^2_{31}$ do neutrinos experience the resonance, and for which do antineutrinos (for which $V\to-V$)? Explain how this allows the mass ordering to be measured.

*Answer form:* derivation for (a); numbers to two or three figures for (b) and (c).

## Problem 11 ★★ Strangeness oscillations of neutral kaons

The strong interaction produces neutral kaons in states of definite strangeness, $\lvert K^0\rangle$ and $\lvert\bar K^0\rangle$. Neglecting CP violation, the states with definite mass and lifetime are $\lvert K_S\rangle = (\lvert K^0\rangle+\lvert\bar K^0\rangle)/\sqrt2$ and $\lvert K_L\rangle = (\lvert K^0\rangle-\lvert\bar K^0\rangle)/\sqrt2$. In the kaon rest frame each evolves as $\lvert K_j(t)\rangle = e^{-im_jc^2t/\hbar}e^{-\Gamma_jt/2}\lvert K_j\rangle$, $j=S,L$.

**Data (Particle Data Group):** $\Delta m\,c^2/\hbar\equiv(m_L-m_S)c^2/\hbar = 0.5293\times10^{10}\ \text{s}^{-1}$; lifetimes $\tau_S = 1/\Gamma_S = 8.954\times10^{-11}$ s and $\tau_L = 1/\Gamma_L = 5.116\times10^{-8}$ s; kaon rest energy 497.6 MeV. Here $t$ is proper time.

(a) Write the effective Hamiltonian in the $K_S,K_L$ basis and explain why it is not Hermitian and what that means physically.

(b) A kaon is produced as $\lvert K^0\rangle$ at $t=0$. Derive the probabilities $P(t)$ and $\bar P(t)$ of finding it as $K^0$ and as $\bar K^0$ at time $t$.

(c) Compute $\Delta m\,c^2$ in eV, the ratio $\Delta m/m_K$, the oscillation period, and the phase accumulated in one $K_S$ lifetime. Evaluate $P$ and $\bar P$ at $t=\tau_S$, $4\tau_S$ and $10\tau_S$, and find the time at which they are first equal.

(d) Long after $\tau_S$ the beam is pure $K_L$. It passes through a slab of matter in which the $K^0$ amplitude is multiplied by $f=0.9$ and the $\bar K^0$ amplitude by $\bar f=0.7$ (antikaons are absorbed more strongly; ignore phase shifts). Find the probabilities that a kaon emerges as $K_L$ and as $K_S$, and relate the result to the Stern–Gerlach chain of section 9.1.

*Answer form:* formulas for (a), (b); numbers to three figures for (c), (d).

## Problem 12 ★★ The Bloch–Siegert shift (computational)

Section 8.5 dropped the counter-rotating term of (8.8). This problem measures its leading effect by extending `code/01_two_level_bloch.py`.

(a) Let $\hat U_T$ be the exact propagator of $\hat H(t) = -\tfrac12\hbar\omega_0\sigma_z+\hbar\Omega_R\cos(\omega t)\sigma_x$ over one drive period $T = 2\pi/\omega$. Show that within the rotating-wave approximation its eigenvalues are $-e^{\mp i\Omega_{\rm eff}T/2}$ with $\Omega_{\rm eff} = \sqrt{\Omega_R^2+\delta^2}$, so that $\Omega_{\rm eff} = (\omega/\pi)\arccos(-\tfrac12\operatorname{Tr}\hat U_T)$. Adopt this as the *definition* of $\Omega_{\rm eff}$ beyond the approximation, and define the resonance as the drive frequency that minimises it.

(b) Compute $\hat U_T$ numerically and find the resonance frequency $\omega_{\rm res}$ for $\Omega_R/\omega_0 = 0.02, 0.05, 0.1, 0.2, 0.3$.

(c) Compare $\omega_{\rm res}-\omega_0$ with the Bloch–Siegert prediction $\Omega_R^2/4\omega_0$. Over what range of $\Omega_R/\omega_0$ does the prediction hold to 1 per cent?

(d) An NMR logging tool drives proton spins with a linearly polarised radio-frequency field. Take $\omega_0/2\pi = 2$ MHz and a $\pi/2$ pulse lasting 20 µs (representative values). Compute $\Omega_R/\omega_0$ and the fractional Bloch–Siegert shift. Would it matter against a fractional linewidth of order $10^{-3}$, as in the strongly inhomogeneous field of such a tool?

*Answer form:* a table of $\omega_{\rm res}-\omega_0$ against prediction; a short code listing or description.

## Problem 13 ★★★ Continuous measurement and the Zeno crossover (computational)

A two-level system is driven on resonance, $\boldsymbol\Omega = \Omega_R\hat{\mathbf x}$, starting in $\lvert 0\rangle$. Projective measurements of $\sigma_z$ occur at random times, as a Poisson process of rate $\gamma$ (independent of the state).

(a) Show that the ensemble-averaged Bloch vector obeys $\dot r_y = -\Omega_Rr_z-\gamma r_y$, $\dot r_z = \Omega_Rr_y$, and hence

$$
\ddot r_z+\gamma\dot r_z+\Omega_R^2r_z = 0, \qquad r_z(0)=1,\quad\dot r_z(0)=0 .
$$

Solve it in the underdamped ($\gamma<2\Omega_R$) and overdamped ($\gamma>2\Omega_R$) regimes.

(b) Extend `code/03_born_rule_and_zeno.py` to simulate individual trajectories with Poisson-timed measurements, for $\gamma/\Omega_R = 0.1, 1, 4, 20$, and compare the ensemble average of $r_z(t)$ with (a).

(c) Show that for $\gamma\gg\Omega_R$ the population leaves $\lvert 0\rangle$ exponentially at the rate $\Omega_R^2/2\gamma$ per unit time (that is, $r_z\approx e^{-\Omega_R^2t/\gamma}$), which *decreases* as the measurement rate grows. Explain the difference between this continuous Zeno regime and the pulsed formula (10.2).

(d) Apply (c) to a measurement pulse of the experiment in Worked example 3, taking $\gamma$ equal to the photon scattering rate (72 photons in 2.4 ms) and $\Omega_R=\pi/(256\ \text{ms})$. How much population is transferred during one 2.4 ms pulse? Then compute the corrected prediction for $n = 4, 8, 16, 32, 64$ assuming no evolution during the pulses, and compare with the "prediction" column of the table in Worked example 3. State one physical respect in which taking $\gamma$ equal to the scattering rate is only a rough model.

*Answer form:* derivation; a figure or table comparing simulation and theory; numbers for (d).

## Problem 14 ★ Four statements to criticise

Each statement below is common and at least partly wrong. For each, say precisely what is wrong and give the correct statement, in a short paragraph.

(a) "The uncertainty principle says that measuring a particle's position disturbs its momentum by at least $\hbar/2\Delta x$."

(b) "Because $\Delta E\,\Delta t\ge\hbar/2$, energy conservation can be violated by $\Delta E$ for a time $\hbar/2\Delta E$."

(c) "An atom in the state $(\lvert 0\rangle+\lvert 1\rangle)/\sqrt2$ is really in level 0 or level 1; the superposition just expresses our ignorance of which."

(d) "The collapse of the state vector on measurement is the same thing as updating a posterior in a Bayesian inversion when new data arrive."

*Answer form:* four paragraphs. For (c), name an experiment or calculation from this module that distinguishes the two descriptions. For (d), say what is right about the analogy before saying where it fails.
