# Module 08: Problems

Difficulty marks are defined in [the notation page](../notation.md). Equation numbers refer to the [module notes](README.md). Unless a problem says otherwise use $\hbar = 1.05457\times10^{-34}$ J s, $e = 1.60218\times10^{-19}$ C, $c = 2.99792\times10^{8}$ m/s, $\varepsilon_0 = 8.85419\times10^{-12}$ F/m, $k_B = 1.38065\times10^{-23}$ J/K, $a_0 = 0.529177$ Å, atomic mass unit $1.66054\times10^{-27}$ kg, $g = 9.80665\ \text{m/s}^2$. Solutions are in [solutions.md](solutions.md).

| # | Topic | Mark | Type |
|---|---|---|---|
| 1 | A kicked oscillator: first order against the exact answer | ★ | analytic, real numbers |
| 2 | Tritium $\beta$ decay and the sudden approximation | ★ | real system |
| 3 | From the golden rule to the Born cross-section | ★★ | analytic |
| 4 | The sodium D2 line | ★ | real system |
| 5 | A strontium lattice clock as a geopotential meter | ★★ | real system |
| 6 | The Hahn echo and what it filters | ★★ | analytic |
| 7 | Landau–Zener in the Sun: the MSW effect | ★★ | real system |
| 8 | A spin in a rotating field, exactly | ★★ | analytic |
| 9 | Berry phases and Chern numbers of a spin 1 | ★★ | computational |
| 10 | Ramsey fringes in a thermal beam | ★★ | computational |
| 11 | Decay near a band edge | ★★★ | computational |
| 12 | Six claims to criticise | ★★ | explain |

---

## Problem 1 ★ A kicked oscillator: first order against the exact answer

**Given.** A harmonic oscillator of mass $m$ and angular frequency $\omega_0$ is in its ground state $\lvert0\rangle$. A spatially uniform force $F(t) = F_0e^{-t^2/\tau^2}$ acts on it, so $\hat V(t) = -F(t)\,\hat x$. Here $F_0$ is the peak force (N) and $\tau$ the pulse duration (s). Use $\langle1\vert\hat x\vert0\rangle = \sqrt{\hbar/2m\omega_0}$.

**Find.**

(a) The first-order probability $P_{0\to1}$ from (2.2), as a formula. For which $\tau$, at fixed $F_0$, is it largest?

(b) Explain why $P_{0\to2}$ vanishes at first order, and state the power of $F_0$ with which it first appears.

(c) The forced oscillator is exactly solvable: it ends in a coherent state $\lvert\alpha\rangle$ (Module 04) with $\lvert\alpha\rvert^2 = \lvert\tilde F(\omega_0)\rvert^2/2m\hbar\omega_0$, where $\tilde F(\omega) = \int F(t)e^{i\omega t}dt$, and $P_n = e^{-\lvert\alpha\rvert^2}\lvert\alpha\rvert^{2n}/n!$. Derive the expression for $\alpha$ from the Heisenberg equation of motion of $\hat a$, and compare the exact $P_1$ and $P_2$ with your answers to (a) and (b).

(d) Numbers: a single ${}^{40}\mathrm{Ca}^+$ ion (mass 39.96 u) in a trap with $\omega_0 = 2\pi\times1.00$ MHz is kicked by an electric field pulse of peak amplitude 0.100 V/m. Evaluate $\lvert\alpha\rvert^2$, the first-order $P_{0\to1}$ and the exact $P_1$ for $\tau = 0.10\ \mu$s and for $\tau = 1.0\ \mu$s. Which limit of Section 4 does each represent?

## Problem 2 ★ Tritium $\beta$ decay and the sudden approximation

**Given.** A tritium atom in its ground state decays, ${}^3\mathrm H\to{}^3\mathrm{He}^++e^-+\bar\nu_e$. The $\beta$ electron has mean kinetic energy 5.7 keV and maximum 18.6 keV. Hydrogen-like wavefunctions for nuclear charge $Z$, in atomic units: $\psi_{1s} = (Z^3/\pi)^{1/2}e^{-Zr}$ and $\psi_{2s} = (Z^3/8\pi)^{1/2}(1-Zr/2)e^{-Zr/2}$.

**Find.**

(a) Justify the sudden approximation by comparing the time the $\beta$ electron takes to cross one Bohr radius with the orbital time scale $\hbar/E_h = 2.42\times10^{-17}$ s.

(b) The probabilities that the $\mathrm{He}^+$ ion is left in its $1s$ and in its $2s$ state, as exact fractions and decimals.

(c) Why is the probability of every state with $\ell\ne0$ zero?

(d) Given that the probability of the $ns$ state of $\mathrm{He}^+$, with $n$ the principal quantum number, is $P_n = 2^9n^5(n-2)^{2n-4}/(n+2)^{2n+4}$ (for $n=2$ read the factor $(n-2)^{0}$ as 1), find numerically the total probability that the ion is left in a bound state, and hence the probability that the atomic electron is ejected (shake-off).

(e) The mean energy of the atomic electron just after the decay is $\langle1s_{Z=1}\vert\hat H_{Z=2}\vert1s_{Z=1}\rangle$. Evaluate it and compare with the $\mathrm{He}^+$ ground-state energy. What does the difference do to the maximum energy available to the $\beta$ electron and the neutrino on average, and why does it matter for a neutrino-mass measurement?

## Problem 3 ★★ From the golden rule to the Born cross-section

**Given.** A particle of mass $m$ and momentum $\hbar\mathbf k$ scatters from a static potential $V(\mathbf x)$. Use plane-wave states $L^{-3/2}e^{i\mathbf k\cdot\mathbf x}$ in a box of volume $L^3$ and the density of states (3.3).

**Find.**

(a) The rate $dw$ of transitions into solid angle $d\Omega$ about the direction $\hat{\mathbf k}'$, from (3.2). Show that energy conservation forces $\lvert\mathbf k'\rvert = \lvert\mathbf k\rvert$.

(b) The differential cross-section, defined as $dw$ divided by the incident flux. Show that $L$ cancels and that

$$
\frac{d\sigma}{d\Omega} = \left(\frac{m}{2\pi\hbar^2}\right)^{2}\lvert\tilde V(\mathbf q)\rvert^2,
\qquad
\tilde V(\mathbf q) = \int V(\mathbf x)\,e^{-i\mathbf q\cdot\mathbf x}\,d^3x,
\qquad
\mathbf q = \mathbf k'-\mathbf k .
$$

Here $\tilde V(\mathbf q)$ (J m$^3$) is the Fourier transform of the potential at the momentum transfer $\hbar\mathbf q$.

(c) Evaluate it for the screened Coulomb potential $V(r) = (Z_1Z_2e^2/4\pi\varepsilon_0r)\,e^{-\mu r}$, with $\mu$ an inverse screening length, and take $\mu\to0$ to obtain the Rutherford formula in terms of the kinetic energy $E$ and the scattering angle $\theta$.

(d) Evaluate the Rutherford cross-section for 5.0 MeV $\alpha$ particles on gold ($Z = 79$) at $\theta = 60^\circ$, in barns per steradian ($1\ \text{b} = 10^{-28}\ \text{m}^2$; $e^2/4\pi\varepsilon_0 = 1.440$ MeV fm).

(e) In two or three sentences: which result of seismic or acoustic scattering theory is this, and which of the golden rule's validity conditions corresponds to the condition for the Born approximation there?

## Problem 4 ★ The sodium D2 line

**Given.** The $3p\,{}^2P_{3/2}$ level of sodium has lifetime $\tau = 16.25$ ns and decays only to the ground level $3s\,{}^2S_{1/2}$, emitting light of vacuum wavelength $\lambda = 589.16$ nm. Mass of ${}^{23}\mathrm{Na}$: 22.99 u. Treat the transition as a closed two-level system driven with matched polarisation, so that (5.5) applies with $I_{\rm sat} = \pi hc\Gamma/3\lambda^3$.

**Find.**

(a) The natural linewidth in MHz and the quality factor $\nu_0/\Delta\nu$.

(b) The effective dipole matrix element $\lvert\mathbf d_{eg}\rvert$ from (8.3), in units of $ea_0$.

(c) The saturation intensity in mW/cm$^2$, and the electric field amplitude and Rabi frequency (as a multiple of $\Gamma$) at that intensity.

(d) The resonant cross-section $3\lambda^2/2\pi$. Compare it with the geometric area $\pi a_0^2$.

(e) The Doppler width (full width at half maximum) of the line in a vapour at 500 K, and its ratio to the natural width.

(f) The maximum force that resonant light can exert on a sodium atom, the corresponding acceleration in units of $g$, and the distance in which an atom moving at 680 m/s (the mean speed at 500 K) could be stopped if it stayed in resonance.

## Problem 5 ★★ A strontium lattice clock as a geopotential meter

**Given.** The ${}^1S_0\to{}^3P_0$ clock transition of ${}^{87}\mathrm{Sr}$ has $\nu_0 = 429\,228\,004\,229\,873$ Hz. A clock interrogates $N = 1000$ atoms by Ramsey's method with free-evolution time $T = 0.50$ s, once per second. Lunar data: $GM_{\rm Moon} = 4.903\times10^{12}\ \text{m}^3\,\text{s}^{-2}$, Earth–Moon distance $3.844\times10^{8}$ m, Earth radius $6.371\times10^{6}$ m.

**Find.**

(a) The width of the central fringe and the line $Q$.

(b) The fractional frequency uncertainty after one cycle from (W1.1), and the averaging time needed to reach $1\times10^{-18}$ if projection noise is the only noise and successive cycles are independent.

(c) The height difference between two such clocks that produces a fractional frequency difference of $1\times10^{-18}$, and the frequency difference in hertz between a clock at sea level and one 1000 m higher.

(d) An order-of-magnitude estimate of the fractional frequency modulation that the Moon's tidal potential produces between distant clocks, using the scale $GM_{\rm Moon}R_\oplus^2/d^3$ of the degree-2 tidal potential. Is it negligible at $10^{-18}$?

(e) Explain in a few sentences why a clock comparison measures a potential difference and not a height difference, and what reference surface it therefore gives access to.

## Problem 6 ★★ The Hahn echo and what it filters

**Given.** A two-level atom starts in $\lvert g\rangle$, Bloch vector $(u,v,w) = (0,0,-1)$. Pulses are ideal: so short and strong that the detuning can be neglected during them, and each rotates the Bloch vector about the $u$ axis according to (5.3). Between pulses the drive is off and the detuning $\delta(t)$ may depend on time. The sequence is: $\pi/2$ pulse; wait $T/2$; $\pi$ pulse; wait $T/2$; $\pi/2$ pulse.

**Find.**

(a) Show that the final excitation probability is $P_e = \sin^2[(\varphi_1-\varphi_2)/2]$ with $\varphi_1 = \int_0^{T/2}\delta\,dt$ and $\varphi_2 = \int_{T/2}^{T}\delta\,dt$. What is $P_e$ for any constant detuning? What would it be without the $\pi$ pulse?

(b) $P_e$ for a linearly drifting detuning $\delta(t) = \delta_0+\beta t$.

(c) $\varphi_1-\varphi_2$ for $\delta(t) = \delta_m\cos(\omega_mt+\vartheta)$. At which modulation frequency is the sequence most sensitive, and what is its response at $\omega_m\to0$ and at $\omega_mT = 4\pi$?

(d) In an atom gravimeter the three pulses are two-photon transitions with effective wavevector $k_{\rm eff}$ along the vertical, and for a freely falling atom the detuning is the Doppler shift $\delta(t) = k_{\rm eff}(v_0+gt)$. Show that the fringe phase is independent of the launch velocity $v_0$ and find it. Evaluate it for rubidium with $k_{\rm eff} = 4\pi/(780\ \text{nm})$ and a pulse separation of 0.10 s, and find the relative resolution in $g$ if the phase is read to 1 mrad.

## Problem 7 ★★ Landau–Zener in the Sun: the MSW effect

**Given.** In the two-flavour approximation an electron neutrino of energy $E$ propagating through matter of electron number density $n_e$ obeys $i\hbar c\,d\psi/dr = \hat H\psi$ in the basis $(\nu_e,\nu_\mu)$, with

$$
\hat H = \frac{\Delta m^2c^4}{4E}\begin{pmatrix}-\cos2\theta&\sin2\theta\\ \sin2\theta&\cos2\theta\end{pmatrix}+\begin{pmatrix}V_e&0\\0&0\end{pmatrix},
\qquad
V_e = \sqrt2\,G_Fn_e .
$$

**Symbols and data.** $\Delta m^2c^4 = 7.5\times10^{-5}\ \text{eV}^2$ is the difference of squared masses; $\theta$ is the vacuum mixing angle, $\sin^2\theta = 0.307$; $V_e$ is the potential energy of $\nu_e$ from forward scattering on electrons, with $\sqrt2\,G_FN_A\ \text{cm}^{-3} = 7.63\times10^{-14}$ eV per mole of electrons per cm$^3$; $r$ is distance along the path. In the Sun $n_e\approx90\,N_A\ \text{cm}^{-3}$ where ${}^8\mathrm B$ neutrinos are produced and falls roughly exponentially with scale height $r_0 = R_\odot/10.54 = 6.60\times10^{7}$ m. $\hbar c = 1.9733\times10^{-7}$ eV m. Take $E = 10$ MeV.

**Find.**

(a) The electron density at which the two diagonal elements are equal (the resonance), in units of $N_A\ \text{cm}^{-3}$. Is it crossed on the way out of the Sun?

(b) Map the neighbourhood of the resonance onto (6.1), with $ct$ for $r$: identify $W$ and $\alpha$, and show that the Landau–Zener exponent is $2\pi W^2/\hbar\alpha = \pi\gamma/2$ with $\gamma = (\Delta m^2c^4\sin^22\theta/2E\cos2\theta)(r_0/\hbar c)$. Evaluate $\gamma$ and the jump probability.

(c) The neutrino is produced as $\nu_e$ at high density. Find the mixing angle in matter at the production point, and the probability $P_{ee}$ that it is detected as $\nu_e$ on Earth, assuming adiabatic propagation and averaging over the oscillation phase. Compare with the phase-averaged probability for vacuum oscillations alone.

(d) Below what neutrino energy is there no resonance in the Sun? What does the theory then predict for the low-energy (pp, $E\lesssim0.4$ MeV) solar neutrinos?

## Problem 8 ★★ A spin in a rotating field, exactly

**Given.** $\hat H(t) = \tfrac12\hbar\omega_L\,\hat{\mathbf n}(t)\cdot\boldsymbol\sigma$ with $\hat{\mathbf n}(t) = (\sin\theta\cos\omega_rt,\ \sin\theta\sin\omega_rt,\ \cos\theta)$: a field of fixed magnitude at angle $\theta$ to the $z$ axis, rotating about it at angular velocity $\omega_r$. At $t=0$ the spin is in the eigenstate $\lvert+\hat{\mathbf n}(0)\rangle$.

**Find.**

(a) Show that $\lvert\psi(t)\rangle = e^{-i\omega_rt\sigma_z/2}\lvert\chi(t)\rangle$ turns the problem into a time-independent one for $\lvert\chi\rangle$, with $\hat{\tilde H} = \tfrac12\hbar\,[\omega_L\hat{\mathbf n}(0)\cdot\boldsymbol\sigma-\omega_r\sigma_z]$, and write $\hat{\tilde H} = \tfrac12\hbar\omega_{\rm eff}\,\hat{\mathbf m}\cdot\boldsymbol\sigma$ with $\omega_{\rm eff}$ and the unit vector $\hat{\mathbf m}$ given explicitly.

(b) Find the overlap $\langle\psi(0)\vert\psi(T_r)\rangle$ after one turn, $T_r = 2\pi/\omega_r$, exactly.

(c) Hence find the probability that the spin is not in $\lvert+\hat{\mathbf n}\rangle$ after one turn, and show that it is at most $(\omega_r\sin\theta)^2/\omega_{\rm eff}^2$.

(d) Expand the phase of the overlap to first order in $\omega_r/\omega_L$ and identify the dynamical phase, the Berry phase and the leading correction, confirming (7.6).

(e) A neutron (Larmor frequency 2916 Hz in a field of 1.00 G) passes through a region where the field direction makes one turn on a cone with $\theta = 60^\circ$. How long must the turn take if the non-adiabatic correction to the phase is to be below 1% of the Berry phase, in a field of 1.00 G and in a field of 100 G? How far does a neutron moving at 2200 m/s travel in that time?

## Problem 9 ★★ Berry phases and Chern numbers of a spin 1

**Given.** Script `03_berry_phase_holonomy.py` evaluates the discrete Berry phase (7.3) for spin-½. Spin-1 matrices in the basis $m = 1,0,-1$: $J_z = \operatorname{diag}(1,0,-1)$, $J_x = \tfrac{1}{\sqrt2}\begin{pmatrix}0&1&0\\1&0&1\\0&1&0\end{pmatrix}$, $J_y = \tfrac{1}{\sqrt2}\begin{pmatrix}0&-i&0\\i&0&-i\\0&i&0\end{pmatrix}$ (in units of $\hbar$).

**Find.**

(a) Extend the script to $\hat H = \hat{\mathbf n}\cdot\hat{\mathbf J}$ and compute the Berry phase of each of the three eigenstates for $\hat{\mathbf n}$ carried once round circles of polar angle $\theta = 30^\circ$, $50^\circ$, $75^\circ$ and $110^\circ$ (cones about the $z$ axis, the last one opening downwards), in the sense of increasing azimuth. Compare with (7.5).

(b) The Chern number of a level is $C = (1/2\pi)\oint\mathbf F\cdot d\mathbf S$ over the whole sphere of directions. Compute it by covering the sphere with a grid, evaluating the Berry phase (7.3) around every cell, and adding. Confirm $C_m = -2m$. Why must the result be an integer, and why must the three add to zero?

(c) Now add a term that breaks rotational symmetry: $\hat H = \hat{\mathbf n}\cdot\hat{\mathbf J}+\epsilon\hat J_z^2$, with $\epsilon$ a dimensionless constant. Compute the three Chern numbers for $\epsilon = 0.5$ and $\epsilon = 1.5$. Explain the change by finding the value of $\epsilon$ and the directions $\hat{\mathbf n}$ at which two levels become degenerate.

## Problem 10 ★★ Ramsey fringes in a thermal beam

**Given.** Before laser cooling, caesium clocks used a thermal atomic beam passing through two microwave interaction zones of length $l = 1.0$ cm separated by $L = 1.0$ m. Atoms leave an oven at 360 K, and the flux-weighted speed distribution in the beam is $\propto v^3e^{-v^2/\alpha^2}$ with $\alpha = \sqrt{2k_BT_{\rm oven}/M}$ and $M = 132.9$ u. An atom of speed $v$ has $\tau = l/v$ and $T = L/v$ in (5.6). The Rabi frequency $\Omega$ is the same for all atoms.

**Find.**

(a) Extend script `01_rabi_ramsey_bloch_floquet.py` to average (5.6) over the beam distribution. Find the Rabi frequency that maximises the signal on resonance, expressed as $\Omega l/\alpha$, and the peak transition probability.

(b) Plot the averaged lineshape against detuning in hertz. Find the full width at half maximum of the central fringe and express it as a multiple of $\alpha/L$. Compare with $1/2T$ for a single speed.

(c) Describe what has happened to the side fringes, and explain why the central fringe survives the averaging. What is the optical analogue?

(d) How long would a thermal-beam clock have to be to match the 1 Hz line of the fountain in Worked Example 1?

## Problem 11 ★★★ Decay near a band edge

**Given.** Script `04_golden_rule_quasicontinuum.py` treats a level in the middle of a wide flat band. Move it near the lower edge: the ladder levels are now $E_k = (k+\tfrac12)d$, $k = 0,\dots,5999$, with spacing $d = 0.01$ meV, so that they fill a band from 0 to $B = 60$ meV (placing the levels at the midpoints of cells of width $d$ makes the sum over the ladder the midpoint rule for the integral over the band), the coupling is constant with golden-rule width $\Gamma = 2\pi W^2/d = 0.5$ meV, and the level sits at $E_0$ above the edge. The integral that gave (3.7), evaluated at an energy $E$ outside the band, gives the (real) self-energy there, $\Sigma(E) = (\Gamma/2\pi)\ln[\lvert E\rvert/\lvert B-E\rvert]$, with energies measured from the lower band edge. Use $\hbar = 0.65821$ meV ps.

**Find.**

(a) Compute the survival probability out to 60 lifetimes $\hbar/\Gamma$ for $E_0/\Gamma = 10,\ 1$ and $0.3$. Describe what you see.

(b) Show from the resolvent $G_{00}(z) = [z-E_0-\Sigma(z)]^{-1}$ that for a flat band with a sharp edge there is always one eigenstate *below* the band, at the root $E_b<0$ of $E_b-E_0 = \Sigma(E_b)$, in which the level has weight $Z_b = [1-\Sigma'(E_b)]^{-1}$. Evaluate $E_b$ and $Z_b$ for the three cases and compare with exact diagonalisation.

(c) Show that the survival probability tends at long times to $Z_b^2$, and check it numerically.

(d) For $E_0 = 10\,\Gamma$ compare the fitted decay rate and the energy shift of the level with the golden rule and with (3.7).

(e) Comment: where do band edges of this kind occur for an atom coupled to electromagnetic radiation, and what does (c) mean there?

## Problem 12 ★★ Six claims to criticise

For each statement say whether it is right, wrong or misleading, and give the reasoning in a few sentences with reference to the equations of the notes.

(a) "The delta function in Fermi's golden rule shows that the decay products have exactly the energy of the initial state."

(b) "The golden rule is first-order perturbation theory, so it is only valid for times much shorter than the lifetime."

(c) "The rotating-wave approximation neglects the counter-rotating term because it is much smaller than the co-rotating one."

(d) "If the Hamiltonian changes slowly compared with $\hbar$ divided by the energy gap, the system stays in its instantaneous eigenstate."

(e) "The Berry phase is a phase, phases of state vectors are unobservable, so it has no physical consequences; in any case it can be removed by redefining the phases of the eigenstates."

(f) "An atom in an excited stationary state has no oscillating dipole moment, so it cannot radiate. Spontaneous emission therefore proves that the excited states are not really stationary states."
