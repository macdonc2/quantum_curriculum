# Module 19: Problems

Difficulty marks are defined in [the notation page](../notation.md). Equation numbers refer to the [module notes](README.md). Natural units ($\hbar=c=1$, Heaviside–Lorentz) are used unless a problem restores SI units, which every problem with laboratory numbers does. Use $\hbar=1.05457\times10^{-34}$ J s, $c=2.99792\times10^8$ m/s, $\hbar c=3.16153\times10^{-26}$ J m $=197.327$ eV nm, $k_B=1.38065\times10^{-23}$ J/K, $e=1.60218\times10^{-19}$ C, $\varepsilon_0=8.85419\times10^{-12}$ F/m, $\mu_0=1.25664\times10^{-6}$ N/A$^2$, $\mu_B=9.27401\times10^{-24}$ J/T, $a_0=0.529177$ Å, $\alpha=1/137.036$, $\zeta(3)=1.20206$. Solutions are in [solutions.md](solutions.md).

| # | Topic | Mark | Type |
|---|---|---|---|
| 1 | A string on an elastic foundation as a Klein–Gordon field | ★ | analytic, numbers |
| 2 | Mode algebra and the equal-time correlator | ★ | analytic |
| 3 | Vacuum fluctuations seen by a finite probe | ★★ | analytic, real numbers |
| 4 | From the commutator to the wave-equation Green's function | ★★ | analytic |
| 5 | Charge, antiparticles and why their masses must be equal | ★★ | analytic |
| 6 | Casimir energies for other boundary conditions | ★★ | analytic, numbers |
| 7 | A torsion-pendulum Casimir measurement | ★★ | real system |
| 8 | Statistics, vacuum energy and Pauli's sum rules | ★★ | analytic |
| 9 | Counting photons from a laser, a lamp and the sky | ★★ | real system |
| 10 | The 21 cm line | ★★ | real system |
| 11 | Six claims to criticise | ★★ | explain |
| 12 | Noise correlations and the Green's function on a lattice | ★★★ | computational |
| 13 | Casimir energy of a massive field, with a lattice cutoff | ★★★ | computational |
| 14 | The mass dependence of the area law | ★★★ | computational |

---

## Problem 1 ★ A string on an elastic foundation as a Klein–Gordon field

**Given.** A stretched string of mass per unit length $\rho$ and tension $\tau$ rests on an elastic foundation that exerts a restoring force $-\kappa u$ per unit length. Its Lagrangian density is

$$
\mathcal L=\tfrac12\rho\,u_t^2-\tfrac12\tau\,u_x^2-\tfrac12\kappa\,u^2 .
$$

Here $u(x,t)$ is the transverse displacement (m), $\rho$ is in kg/m, $\tau$ in N and $\kappa$ in N/m$^2$. For the numbers take $\rho=5.0$ g/m, $\tau=100$ N, $\kappa=2.0\times10^4$ N/m$^2$.

**Find.**

(a) The equation of motion from (1.3), the dispersion relation, and the wave speed $c_s$ and cutoff frequency $\omega_c$ that play the roles of $c$ and $m$ in (1.10). Give $c_s$ and $\omega_c/2\pi$ numerically.

(b) The energy density $\mathcal E$ and energy flux $S$ from (1.6), and a direct check that $\partial_t\mathcal E+\partial_xS=0$ on solutions.

(c) For the travelling wave $u=A\cos(kx-\omega t)$: the time-averaged $\langle\mathcal E\rangle$ and $\langle S\rangle$, and the velocity $\langle S\rangle/\langle\mathcal E\rangle$. Evaluate the phase and group velocities at 500 Hz.

(d) The static displacement produced by a point force $F_0$ applied at $x=0$, and the decay length for the numbers given. What is the corresponding statement for the field (1.8)?

(e) If this string were quantised, what would be the rest energy and the "mass" $\hbar\omega_c/c_s^2$ of its quanta? Give both numerically.

## Problem 2 ★ Mode algebra and the equal-time correlator

**Given.** The expansions (2.2) of $\phi$ and $\pi=\dot\phi$ and the equal-time commutators (2.1).

**Find.**

(a) An expression for $a_{\mathbf p}$ as an integral over $\phi(0,\mathbf x)$ and $\pi(0,\mathbf x)$, and from it and (2.1) the commutator $[a_{\mathbf p},a^\dagger_{\mathbf q}]$.

(b) $[H,a^\dagger_{\mathbf p}]$ from (2.6), and hence $e^{iHt}a_{\mathbf p}e^{-iHt}$.

(c) The equal-time vacuum correlator of the massless field, $\langle0\vert\phi(0,\mathbf x)\phi(0,\mathbf y)\vert0\rangle$, by direct integration of (3.1) with a convergence factor $e^{-\eta\lvert\mathbf p\rvert}$, $\eta\to0^+$. Check the result against (3.3).

(d) For the one-particle state $\lvert f\rangle=\int\!\frac{d^3p}{(2\pi)^3}f(\mathbf p)\,a^\dagger_{\mathbf p}\lvert0\rangle$ with $f$ a function of mass dimension $-3/2$: the normalisation condition on $f$, the expectation values $\langle f\vert H\vert f\rangle$ and $\langle f\vert\phi(x)\vert f\rangle$, and the amplitude $\langle0\vert\phi(x)\vert f\rangle$. In one sentence, why is $\langle f\vert\phi(x)\vert f\rangle$ what it is?

## Problem 3 ★★ Vacuum fluctuations seen by a finite probe

**Given.** A probe measures the field averaged over a Gaussian region of width $s$: $\phi_s=\int d^3x\,g_s(\mathbf x)\,\phi(0,\mathbf x)$ with $g_s(\mathbf x)=(2\pi s^2)^{-3/2}e^{-\lvert\mathbf x\rvert^2/2s^2}$, whose Fourier transform is $e^{-\lvert\mathbf k\rvert^2s^2/2}$. For the electromagnetic field in Coulomb gauge, (7.3) gives the vacuum correlation in Fourier space $\langle0\vert E_i(\mathbf k)E_j(\mathbf k')^\dagger\vert0\rangle=(2\pi)^3\delta^3(\mathbf k-\mathbf k')\,\tfrac12\lvert\mathbf k\rvert\,(\delta_{ij}-\hat k_i\hat k_j)$.

**Find.**

(a) $\langle0\vert\phi_s^2\vert0\rangle$ for the massless scalar field, as a function of $s$.

(b) $\langle0\vert\lvert\mathbf E_s\rvert^2\vert0\rangle$ for the smeared electric field $\mathbf E_s=\int d^3x\,g_s\mathbf E$, in natural units and then in SI units (V$^2$/m$^2$).

(c) The rms vacuum field in V/m for $s=1\ \mu$m and $s=5\ \mu$m. For which $s$ is it 20 V/cm? Compare with the rms electric field of blackbody radiation at 300 K (all frequencies), and find the probe size at which the two are equal.

(d) Explain in two or three sentences why the result of (b) is not in conflict with the statement that the vacuum has zero energy after normal ordering, and why a probe cannot extract this energy.

## Problem 4 ★★ From the commutator to the wave-equation Green's function

**Given.** For the massless field the two-point function (3.1) is

$$
D(x)=\frac{1}{4\pi^2}\,\frac{1}{r^2-(t-i\eta)^2},\qquad\eta\to0^+,
$$

with $x=(t,\mathbf r)$, $r=\lvert\mathbf r\rvert$, and the identity $\dfrac{1}{u\pm i\eta}=\mathrm P\dfrac1u\mp i\pi\delta(u)$, where P denotes the principal value.

**Find.**

(a) The commutator $[\phi(x),\phi(0)]$ as a distribution, and from (3.7) the retarded Green's function $G_R(t,r)$. Confirm that it is the classical Green's function of the wave equation.

(b) The Feynman propagator $D_F(x)$ for $m=0$ in the form $A\,\mathrm P\dfrac{1}{x^2}+B\,\delta(x^2)$ with $x^2=t^2-r^2$: find the constants $A$ and $B$.

(c) An expression for $D_F$ in terms of $G_R$, the advanced function $G_A(x)=G_R(-x)$ and the symmetrised vacuum correlation $D_1(x)=\langle0\vert\{\phi(x),\phi(0)\}\vert0\rangle$. Which part is fixed by classical wave theory and which part is quantum?

(d) In the massive case the commutator is non-zero *inside* the light cone as well as on it. State what this means for the propagation of a sharp pulse, and name a classical wave system with the same property.

## Problem 5 ★★ Charge, antiparticles and why their masses must be equal

**Given.** The complex field (4.3) with the current (4.2).

**Find.**

(a) The charge $Q=\int d^3x\,j^0$ in terms of $a$, $b$ and their conjugates, showing the time-dependent cross terms cancel, and the normal-ordered form (4.4).

(b) The commutators $[Q,\phi(x)]$ and $[Q,\phi^\dagger(x)]$, and the charge of the states $\phi(x)\lvert0\rangle$ and $\phi^\dagger(x)\lvert0\rangle$.

(c) $\langle0\vert\phi(x)\phi^\dagger(y)\vert0\rangle$, $\langle0\vert\phi^\dagger(y)\phi(x)\vert0\rangle$ and $[\phi(x),\phi^\dagger(y)]$ in terms of the function $D$ of (3.1).

(d) Suppose the $b$-quanta had mass $m'\neq m$ (so that the negative-frequency part of $\phi$ is built with $E'_{\mathbf p}=\sqrt{\lvert\mathbf p\rvert^2+m'^2}$). Using (3.3) and $K_1(z)=\dfrac1z+\dfrac z2\Big[\ln\dfrac z2+\gamma-\dfrac12\Big]+O(z^3\ln z)$, evaluate the equal-time commutator $[\phi(0,\mathbf x),\phi^\dagger(0,\mathbf y)]$ at separation $r\ll1/m$ to first order in $\delta m=m-m'$. What do you conclude? ($\gamma=0.5772$ is Euler's constant.)

## Problem 6 ★★ Casimir energies for other boundary conditions

**Given.** A massless scalar field in one space dimension, regulated as in (5.1) with a smooth cutoff function $f$, and the Euler–Maclaurin result $\sum_{n\ge1}nf(n\varepsilon)=I_1/\varepsilon^2-\tfrac1{12}+O(\varepsilon^2)$.

**Find.**

(a) The Casimir energy of a ring of circumference $L$ (periodic boundary conditions). Show that the divergent part is the same energy density $\rho_\Lambda$ as in (5.3).

(b) The Casimir energy for a segment of length $a$ with a Dirichlet condition at one end and a Neumann condition at the other, and the sign of the force.

(c) By considering the three results (Dirichlet–Dirichlet, periodic, Dirichlet–Neumann), explain in a sentence or two why there can be no general rule that "the Casimir force is attractive".

(d) Numbers. A longitudinal acoustic mode of a carbon nanotube has $c_s\approx2\times10^4$ m/s. Using (5.5), estimate the force between two clamped points $L=100$ nm apart from this one branch, and the temperature below which the zero-point result is the relevant one.

## Problem 7 ★★ A torsion-pendulum Casimir measurement

**Given.** A gold-coated spherical lens with radius of curvature $R=12$ cm faces a gold-coated flat plate at closest separation $a$, at $T=300$ K (the scale of the torsion-pendulum experiments of Lamoreaux 1997 and Sushkov et al. 2011). Gold: $\hbar\omega_p=9.0$ eV. In the proximity-force approximation the force is $2\pi R$ times the interaction free energy per unit area of parallel plates. For ideal plates at $a\gg\hbar c/k_BT$ that free energy is $-\zeta(3)k_BT/8\pi a^2$; the Drude prescription gives half of this. The electrostatic force between a sphere and a plate at potential difference $V$ is $F_{\rm el}=\pi\varepsilon_0RV^2/a$ for $a\ll R$.

**Find.**

(a) The zero-temperature ideal-conductor force $F_0$ at $a=1$, 3 and 5 μm, in pN.

(b) The penetration depth $\delta$ for gold and the first-order conductivity correction at $a=1\ \mu$m.

(c) The potential difference $V$ that would produce an electrostatic force equal to $F_0$ at 1 μm and at 3 μm. Comment on what this implies for the experiment.

(d) The high-temperature force for the two prescriptions at $a=5\ \mu$m, and the separation at which the ideal high-temperature force equals $F_0$. Which regime is the 0.7–7 μm experiment in, and why can it distinguish the prescriptions?

## Problem 8 ★★ Statistics, vacuum energy and Pauli's sum rules

**Given.** The Dirac Hamiltonian in the form (6.4), valid before any choice of commutation relations, and the integral

$$
\int_0^\Lambda p^2\sqrt{p^2+m^2}\,dp=\frac{\Lambda^4}{4}+\frac{m^2\Lambda^2}{4}+\frac{m^4}{32}-\frac{m^4}{8}\ln\frac{2\Lambda}{m}+O\!\Big(\frac{m^6}{\Lambda^2}\Big).
$$

**Find.**

(a) The spectrum of $H$ if $a$ and $b$ obey commutation relations, and why this is unacceptable. The spectrum if they obey (6.5).

(b) In a box (discrete modes, $\{c,c^\dagger\}=1$) show that the number operator $n=c^\dagger c$ of a fermionic mode satisfies $n^2=n$, and state its eigenvalues.

(c) The zero-point energy density $\rho_{\rm vac}$ with a momentum cutoff $\Lambda\gg m$ for one bosonic degree of freedom of mass $m$, keeping all terms that do not vanish as $\Lambda\to\infty$.

(d) A theory contains fields labelled $i$ with masses $m_i$ and $g_i$ degrees of freedom each (a real scalar has $g=1$, a photon 2, a Dirac fermion 4), bosons contributing with sign $+$ and fermions with sign $-$. Find the three conditions on the spectrum under which every cutoff-dependent term in the total vacuum energy cancels (Pauli, 1951), and say whether a photon and an electron–positron field alone satisfy the first.

## Problem 9 ★★ Counting photons from a laser, a lamp and the sky

**Given.** (i) A helium–neon laser, 1.0 mW at 632.8 nm, attenuated by a factor $10^{-9}$ and detected with quantum efficiency $\eta=0.70$ in gates of 100 ns. (ii) A single-mode thermal source giving the same mean count per gate. (iii) A lamp filtered to a bandwidth $\Delta\lambda=1.0$ nm at 632.8 nm. (iv) A single-mode, single-polarisation receiver observing the cosmic background ($T=2.7255$ K) at 100 GHz with bandwidth 10 GHz.

**Find.**

(a) For (i): the mean count $\mu$ per gate and the probabilities of 0, 1 and at least 2 counts. Why does attenuation followed by inefficient detection leave the statistics Poissonian?

(b) For (ii): the same three probabilities, and the ratio of the two-count probabilities $P_{\rm thermal}(2)/P_{\rm laser}(2)$. To what does this ratio tend as $\mu\to0$, and why?

(c) For (iii): the coherence time, the number of modes $\mathcal M$ in a 100 ns gate, and the fractional excess of the count variance over the Poisson value when the mean count per gate is 1. What has to change for the bunching to be seen?

(d) For (iv): the occupation number $\bar n$, the photon arrival rate, the fractional fluctuation of the number of photons collected in 1 s, and the corresponding uncertainty in the temperature of the background. Which term of (8.4) dominates?

## Problem 10 ★★ The 21 cm line

**Given.** The ground state of hydrogen is split by the hyperfine interaction into $F=1$ (upper) and $F=0$ (lower), separated by $\nu_0=1420.406$ MHz. The transition is magnetic dipole: the coupling is $-\boldsymbol\mu\cdot\mathbf B$ with $\boldsymbol\mu\simeq-2\mu_B\mathbf S/\hbar$ the electron's magnetic moment (the proton's is negligible), and the magnetic field of one photon in a box has rms amplitude $\mathcal E_{\mathbf k}/c$ with $\mathcal E_{\mathbf k}$ from (7.5).

**Find.**

(a) By repeating the derivation of (10.2), the spontaneous emission rate for a magnetic dipole transition in terms of $\lvert\boldsymbol\mu_{ge}\rvert^2=\sum_i\lvert\langle g\vert\mu_i\vert e\rangle\rvert^2$.

(b) $\lvert\boldsymbol\mu_{ge}\rvert^2$ for the decay of any one of the $F=1$ states to $F=0$, treating the two states as the triplet and singlet of the electron and proton spins.

(c) The rate $A_{21}$ and the lifetime in years.

(d) The mean occupation of the radiation modes at $\nu_0$ in the cosmic background at 2.7255 K, and the total rate at which an atom in the upper level makes the transition.

(e) The 21 cm luminosity of a galaxy containing $5\times10^9$ solar masses of atomic hydrogen ($M_\odot=1.988\times10^{30}$ kg, $m_{\rm H}=1.6735\times10^{-27}$ kg), assuming three quarters of the atoms are in the upper level, and the reason that assumption is good.

## Problem 11 ★★ Six claims to criticise

For each statement say what is right in it, what is wrong, and give the correct statement in a few sentences, citing the relevant equation of the notes.

(a) "The field $\phi(x)$ is the relativistic wavefunction of the particle, and $\lvert\phi(x)\rvert^2$ is the probability density for finding it at $x$."

(b) "Since $\langle0\vert\phi(x)\phi(y)\vert0\rangle\neq0$ at spacelike separation, quantum field theory allows information to travel faster than light, though only with exponentially small probability."

(c) "The Casimir force has been measured, so the zero-point energy of the vacuum is real, and the cosmological-constant problem is an experimental fact and not a theoretical prejudice."

(d) "A laser beam delivering $10^{15}$ photons per second is a stream of $10^{15}$ particles per second. The wave description is an approximation to this."

(e) "The Feynman propagator carries positive energies forward in time and negative energies backward in time. Antiparticles are therefore particles that travel into the past."

(f) "Normal ordering is cheating. It removes an infinite energy by hand, and a correct theory would not need it."

## Problem 12 ★★★ Noise correlations and the Green's function on a lattice

**Given.** The lattice field of script 01: a ring of $N$ sites, spacing $a$, circumference $L=Na$, mass $m=1$, with mode frequencies (9.1) (in units $c_s=1$, $d=a$, $\omega_0=m$). In a thermal state at temperature $T$ the symmetrised correlation function and the commutator function are

$$
C_T(t,x)=\frac1L\sum_k\cos(kx)\,\cos(\omega_kt)\,\frac{\coth(\omega_k/2T)}{2\omega_k},\qquad
G(t,x)=\frac1L\sum_k\cos(kx)\,\frac{\sin\omega_kt}{\omega_k},
$$

where $x$ is the separation of the two "receivers" and $G=G_R$ for $t>0$. Represent receivers of finite size by multiplying each term by $e^{-k^2s^2/2}$ with $s=0.2$.

**Find.**

(a) Analytically, the exact relation between $\partial_tC_T$ and $G$ mode by mode, its classical limit (3.13), and the first quantum correction to the classical relation, expressed through a time derivative of $G$.

(b) Numerically, with $N=2048$, $L=40$, $x=3$ and $0\le t\le10$: the maximum over $t$ of $\lvert-\partial_tC_T/T-G\rvert$ for $T=50$, 10, 2 and 0.5, before and after including the correction of (a). Plot $-\partial_tC_T/T$ against $G$ for $T=50$ and $T=0.5$.

(c) At $T=0$ and with $m\to0$ (use $m=10^{-4}$, $L=400$, $N=4096$, $s=0.3$), compare $-\partial_tC_0(t,x)$ with the continuum prediction, which you should derive, at $(t,x)=(2,6)$, $(10,4)$ and $(1,8)$. Is the vacuum noise correlation causal?

(d) In a few sentences: what does this imply for an attempt to retrieve a Green's function by cross-correlating the noise of a system in its quantum ground state? Give the frequency above which a mode at 10 mK is in that regime.

## Problem 13 ★★★ Casimir energy of a massive field, with a lattice cutoff

**Given.** A scalar field of mass $m$ in one space dimension with Dirichlet walls a distance $L$ apart has mode frequencies $\omega_n=\sqrt{m^2+n^2\pi^2/L^2}$. The Abel–Plana formula states that, for suitable $F$,

$$
\sum_{n=1}^\infty F(n)-\int_0^\infty F(n)\,dn+\tfrac12F(0)=i\int_0^\infty\frac{F(it)-F(-it)}{e^{2\pi t}-1}\,dt .
$$

Also given: $\int_m^\infty\sqrt{y^2-m^2}\,e^{-by}\,dy=(m/b)\,K_1(mb)$.

**Find.**

(a) Using Abel–Plana with $F(n)=\tfrac12\omega_n$, and taking $\sqrt{m^2+(\pm it)^2\pi^2/L^2}=\pm i\sqrt{t^2\pi^2/L^2-m^2}$ for $t>mL/\pi$, the Casimir energy as an integral and as a series of Bessel functions. Identify the terms on the left-hand side with bulk and surface energies.

(b) The limits $mL\ll1$ and $mL\gg1$.

(c) Numerically: for a chain of $N$ unit masses with unit nearest-neighbour springs, an on-site spring $m^2$ and clamped ends (so $L=N+1$ and $\omega_n^2=m^2+4\sin^2(n\pi/2L)$), compute the zero-point energy $E_0(N)$ and its second difference $E_0(N+1)-2E_0(N)+E_0(N-1)$. Compare with $d^2E_{\rm Cas}/dL^2$ from (a) for $m=0$, 0.02, 0.05, 0.1 and $L=20$, 40, 80. Why does the second difference isolate the Casimir term?

(d) The electron field has $m_e=0.511$ MeV. Estimate the factor by which its contribution to the force between plates 1 μm apart is suppressed relative to that of a massless field. Why, in one sentence, is the Casimir effect a property of the photon field alone?

## Problem 14 ★★★ The mass dependence of the area law

**Given.** Script 04 shows that the entanglement entropy of a strip of width $w$ on an $N_x\times N_y$ lattice is $\sum_{k_y}S_{\rm 1D}\big(w;\mu(k_y)\big)$ with $\mu^2=m^2+4\sin^2(k_y/2)$, where $S_{\rm 1D}(w;\mu)$ is the entropy of a block of $w$ sites in a chain of mass $\mu$ (lattice spacing 1). For a block much longer than $1/\mu$ and $\mu\ll1$, conformal field theory gives $S_{\rm 1D}\simeq-\tfrac13\ln\mu+c_1$, that is, $-\tfrac16\ln\mu$ for each of the two ends of the block.

**Find.**

(a) Numerically, using the functions of script 04, the saturated block entropy for $\mu=0.4$, 0.2, 0.1, 0.05, 0.025, and the slope of $S_{\rm 1D}$ against $\ln\mu$ between successive values.

(b) Analytically, from the mode decomposition and the result quoted above, the leading dependence on $m$ of the entropy per unit boundary length, $\sigma(m)=S_{\rm strip}/2N_y$, for $m\ll1$. (Differentiate with respect to $m^2$ and note which $k_y$ dominate.)

(c) Numerically, $\sigma(m)$ for $m=0.05$, 0.1, 0.15, 0.2, 0.3, 0.4 with $w=120$, $N_x=1024$ and 256 transverse wavenumbers on the shifted grid $k_y=2\pi(n+\tfrac12)/N_y$. Compare the slope $d\sigma/dm$, extrapolated to $m\to0$, with (b).

(d) Which of the two terms, $\sigma(0)$ or the term linear in $m$, would survive unchanged on a different lattice, and why? Relate your answer to Section 9 of the notes.
