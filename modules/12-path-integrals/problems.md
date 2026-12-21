# Module 12: Problems

Difficulty marks follow [the notation page](../notation.md): ★ direct, ★★ multi-step, ★★★ extended or computational. Equation numbers refer to the [module text](README.md). Unless a problem says otherwise, $K$ is the propagator (1.1), $K_0$ the free propagator (2.1), $\hbar$, $m$, $\omega$ have their usual meanings, and numerical answers should be given to two or three significant figures with units. Solutions are in [solutions.md](solutions.md).

Constants: $h=6.626\times10^{-34}$ J s, $\hbar=1.0546\times10^{-34}$ J s, $k_B=1.381\times10^{-23}$ J/K, $e=1.602\times10^{-19}$ C, atomic mass unit $u=1.6605\times10^{-27}$ kg, $\mu_0=4\pi\times10^{-7}$ T m/A.

---

## Problem 1 ★ Composition of free propagators

(a) By completing the square in the intermediate coordinate $x_1$, show that $\int K_0(x_2,t_2;x_1,0)\,K_0(x_1,t_1;x_0,0)\,dx_1=K_0(x_2,t_1+t_2;x_0,0)$. Use $\int_{-\infty}^\infty e^{i\alpha u^2}du=\sqrt{i\pi/\alpha}$ for $\alpha>0$.

(b) Explain in one or two sentences why this result shows that the prefactor $(m/2\pi i\hbar\varepsilon)^{N/2}$ of (1.5) is forced, and not a convention.

(c) Apply $K_0$ to the unnormalised Gaussian $\psi(x_a,0)=e^{-x_a^2/2\sigma^2}$ ($\sigma$ a length) and show that $\psi(x_b,T)\to\psi(x_b,0)$ as $T\to0^+$. State the time scale on which the result departs from the initial state.

*Answer form:* derivations; for (c) a closed expression for $\psi(x_b,T)$.

## Problem 2 ★★ The Schrödinger equation from one time slice

A wavefunction is advanced through one short step by $\psi(x,t+\varepsilon)=\int K_\varepsilon(x,x')\,\psi(x',t)\,dx'$, with $K_\varepsilon$ the short-time kernel (1.4). Put $x'=x+\eta$, expand $\psi(x+\eta,t)$ in powers of $\eta$ and the kernel to first order in $\varepsilon$, and show that the terms of order $\varepsilon$ give $i\hbar\,\partial_t\psi=-(\hbar^2/2m)\,\partial_x^2\psi+V\psi$. You will need the moments $\langle\eta^n\rangle$ of the complex Gaussian $\sqrt{m/2\pi i\hbar\varepsilon}\,e^{im\eta^2/2\hbar\varepsilon}$. Explain why it does not matter, at this order, whether $V$ is evaluated at $x$, at $x'$ or at the midpoint, and why the same is not true of a vector potential.

*Answer form:* derivation with the order of each discarded term stated.

## Problem 3 ★ Fresnel zones for fullerene molecules

In the experiment of Arndt et al. (Nature 401, 680, 1999), C$_{60}$ molecules (mass $720\,u$) with most probable speed $v=220$ m/s passed through a grating of period $d=100$ nm and were detected $L_2=1.25$ m downstream. Take the distance from the collimating source slit to the grating as $L_1=1.0$ m.

(a) Find the de Broglie wavelength $\lambda$.

(b) Find the Fresnel radius $r_F$ (3.2) at the grating, and the number of grating periods across the first Fresnel zone (diameter $2r_F$).

(c) Find the spacing of the diffraction orders at the detector.

(d) Repeat (a) and (b) for a silica sphere of diameter 1 $\mu$m and density 2000 kg/m$^3$ at the same speed, and state what the result implies for observing interference with it in this geometry.

*Answer form:* numbers with units and a one-sentence conclusion for (d).

## Problem 4 ★★ What the oscillator kernel contains

(a) Continue (2.3), (2.4), (2.5) to imaginary time $T=-i\tau$ and write the Euclidean kernel $K_E(x_b,x_a;\tau)$.

(b) Expand it for $\omega\tau\gg1$ through the first two orders in $e^{-\omega\tau}$ and, by comparing with (5.4), read off $E_0$, $\varphi_0(x)$, $E_1$ and $\varphi_1(x)$.

(c) Return to real time. Put $\omega T=\pi-\eta$ with $0<\eta\ll1$ and show that $K\to-i\,\delta(x_b+x_a)$ as $\eta\to0$. State what this means for an arbitrary wavefunction, and what the factor $-i$ corresponds to in ray theory.

*Answer form:* expressions for the four quantities in (b); a derivation for (c).

## Problem 5 ★★ A box by the method of images: rays and modes

A particle is confined to $0<x<L$ by hard walls. Consider

$$
K_{\rm box}(x_b,x_a;T)=\sum_{n=-\infty}^{\infty}\left[K_0(x_b-x_a+2nL;T)-K_0(x_b+x_a+2nL;T)\right],
$$

where $K_0(y;T)=\sqrt{m/2\pi i\hbar T}\,e^{imy^2/2\hbar T}$.

(a) Identify the classical path to which each term corresponds, and show that $K_{\rm box}$ vanishes at $x_b=0$ and $x_b=L$.

(b) Using the Poisson summation formula $\sum_nf(y+2nL)=(1/2L)\sum_k\tilde f(\pi k/L)\,e^{i\pi ky/L}$, with $\tilde f(q)=\int f(y)e^{-iqy}dy$, show that
$K_{\rm box}=\sum_{j=1}^\infty(2/L)\sin(j\pi x_b/L)\sin(j\pi x_a/L)\,e^{-iE_jT/\hbar}$ with $E_j=\hbar^2\pi^2j^2/2mL^2$.

(c) Each reflection multiplies the amplitude by $-1$. Express this as a Morse index per reflection and compare with the index of a smooth turning point (Module 07, section 5.3). In real time every term of either sum has the same modulus, so neither series converges absolutely; the useful question is how many terms are needed when $K_{\rm box}$ is applied to a wave packet whose largest significant momentum is $p_{\max}$. Estimate that number for representation (a) and for representation (b) as a function of $T$, and say which is the more economical at short and at long times. State also what happens in imaginary time, $T=-i\tau$.

*Answer form:* derivations; for (c) the two estimates, the crossover time, and one or two sentences on imaginary time.

## Problem 6 ★★ The fixed-energy Green's function by stationary phase

(a) For a free particle in one dimension insert (2.1) into (3.6) and evaluate the time integral by stationary phase, for $x=\lvert x_b-x_a\rvert>0$ and $E>0$. Show that the result is $G_0=(1/i\hbar v)\,e^{ikx}$ with $v=\sqrt{2E/m}$ and $k=mv/\hbar$, which is the exact answer (Module 01, equation 8.8).

(b) For a general potential let $W(x_b,x_a;E)=\int_{x_a}^{x_b}p\,dx$ and let $\tau(E)=\partial W/\partial E=\int dx/v$ be the classical transit time, so that $S_{\rm cl}(x_b,x_a;T)=W-ET$ with $E$ fixed by $\tau(E)=T$. Show that
$\partial^2S_{\rm cl}/\partial T^2=-1/\tau'(E)$ and $-\partial^2S_{\rm cl}/\partial x_b\partial x_a=-1/[v_av_b\,\tau'(E)]$, where $\tau'=d\tau/dE<0$, and hence derive (3.7).

(c) State the amplitude law contained in (3.7) in the language of ray theory.

*Answer form:* derivations.

## Problem 7 ★★ A rubidium gravimeter and gradiometer

A light-pulse interferometer uses $^{87}$Rb (mass $86.909\,u$) and two-photon transitions at $\lambda=780.24$ nm, with $T=100$ ms between pulses. Take $g=9.81\ \text{m/s}^2$.

(a) Find the effective wavenumber $k$, the recoil velocity, the largest separation of the arms, and the phase $kgT^2$.

(b) If the phase is resolved to 1 mrad per shot, what is the resolution in $g$, in m/s$^2$, in $\mu$Gal ($1\ \mu\text{Gal}=10^{-8}\ \text{m/s}^2$) and as a fraction of $g$?

(c) Using the result of Worked example 1 that the phase is $k[\bar z(0)-2\bar z(T)+\bar z(2T)]$ for any quadratic Lagrangian, with $\bar z$ the mean trajectory obeying $\ddot{\bar z}=-g+\Gamma\bar z$, derive (W1.3) to first order in the gradient $\Gamma$.

(d) The atoms are released from rest at $z_0=0$ at the first pulse. At what height is the measured $g$ the local value, and what fractional error is made by ignoring the gradient $\Gamma=3.086\times10^{-6}\ \text{s}^{-2}$?

(e) Two clouds separated vertically by $\Delta z=1.0$ m are interrogated by the same laser pulses. Find the difference of their phases and say why this differential measurement is useful.

*Answer form:* numbers with units; a derivation for (c).

## Problem 8 ★ Flux, fringes and SQUIDs

(a) Chambers (1960) placed an iron whisker about 1 $\mu$m in diameter in the shadow of an electron biprism. Taking the whisker as uniformly magnetised along its axis with $B=2.15$ T, find the enclosed flux and the Aharonov–Bohm phase in units of $2\pi$.

(b) A SQUID has a loop of area $(100\ \mu\text{m})^2$. How many flux quanta $\Phi_s=h/2e$ thread it when it is perpendicular to the Earth's field of 50 $\mu$T? What does this imply for a sensor that is moved or rotated while operating?

(c) A rock sample with magnetic moment $1.0\times10^{-10}$ A m$^2$ is placed on the axis of the loop, 1.0 cm away, with its moment along the axis. Using the on-axis dipole field $B=\mu_0\mathcal M/2\pi r^3$ ($\mathcal M$ the moment, $r$ the distance), find the flux through the loop in units of $\Phi_s$ and compare with a flux noise of $10^{-6}\,\Phi_s/\sqrt{\text{Hz}}$.

*Answer form:* numbers with units and one sentence each for the implications.

## Problem 9 ★★★ The fluctuation determinant of an instanton

Let $\bar x(\tau)$ be the instanton of a symmetric double well, centred at $\tau=0$, with $d\bar x/d\tau\to C\,e^{-\omega\lvert\tau\rvert}$ for $\lvert\tau\rvert\to\infty$ ($C$ a velocity). Let $M=-\partial_\tau^2+W(\tau)$ with $W=V''(\bar x)/m$, and $M_0=-\partial_\tau^2+\omega^2$, both on $[-\mathcal T/2,\mathcal T/2]$ with Dirichlet conditions and $\omega\mathcal T\gg1$.

(a) Show that $d\bar x/d\tau$ satisfies $My=0$.

(b) Let $u(\tau)=\sqrt{m/S_0}\,d\bar x/d\tau$ (even, normalised, $u\to Ae^{-\omega\lvert\tau\rvert}$ with $A=C\sqrt{m/S_0}$) and let $v(\tau)$ be the second solution of $My=0$ with Wronskian $uv'-u'v=1$. Find the asymptotic form of $v$ and its parity. Using the Euclidean Gel'fand–Yaglom formula ($\det M/\det M_0=\psi(\mathcal T/2)/\psi_0(\mathcal T/2)$, where $M\psi=0$, $\psi(-\mathcal T/2)=0$, $\psi'(-\mathcal T/2)=1$), show that $\det M/\det M_0=2e^{-\omega\mathcal T}$.

(c) The smallness of this ratio is due to one eigenvalue $\lambda_0$ of $M$. By solving $M\psi_\lambda=\lambda\psi_\lambda$ to first order in $\lambda$ with the same initial conditions and imposing $\psi_\lambda(\mathcal T/2)=0$, show that $\lambda_0=4\omega A^2e^{-\omega\mathcal T}$.

(d) Hence show that $\det{}'M/\det M_0=1/2\omega A^2$ and that $\Delta E=2\hbar\,C\sqrt{m\omega/\pi\hbar}\;e^{-S_0/\hbar}$. Evaluate $C$ for the potential (6.1) and recover (6.7).

*Answer form:* derivations; the final formula in terms of $S_0$.

## Problem 10 ★★ How big is a ring polymer?

(a) For a free particle, show that in the closed-path ensemble of (5.5) the displacement between two points of the path separated by imaginary time $\tau$ has $\langle[x(\tau)-x(0)]^2\rangle=(\hbar/m)\,\tau\,(1-\tau/\beta\hbar)$, and hence that the mean-square radius of gyration about the centroid is $R_g^2=\beta\hbar^2/12m$.

(b) Evaluate the thermal wavelength $\Lambda=h/\sqrt{2\pi mk_BT_{\rm th}}$ and $R_g$ for a proton at 300 K and for a $^4$He atom ($4.0026\,u$) at 4.2 K and 2.17 K.

(c) Liquid $^4$He has density 145 kg/m$^3$. Find the mean interatomic spacing $n^{-1/3}$ and the degeneracy parameter $n\Lambda^3$ at 2.17 K, and explain in terms of paths why the liquid changes character near this temperature although $R_g$ is still much smaller than the spacing.

*Answer form:* derivation for (a); numbers in ångström for (b), (c); a short explanation.

## Problem 11 ★★ Computational: tunnelling in real time

Extend `code/01_propagator_time_slicing.py`. Using its unitary sliced kernel (same grid, $\varepsilon=\pi/32\omega$) with the double-well potential (6.1), $a=2.5\sqrt{\hbar/m\omega}$:

(a) Obtain the two lowest eigenstates $\varphi_0,\varphi_1$ by diagonalisation on the same grid, form the state $(\varphi_0-\varphi_1)/\sqrt2$ or $(\varphi_0+\varphi_1)/\sqrt2$, whichever is localised in the left well, propagate it, and record the probability $P_R(t)$ of finding the particle at $x>0$. Compare the time of the first maximum with $\pi\hbar/\Delta E$.

(b) Repeat starting from the Gaussian ground state of the left well treated as a harmonic oscillator. Explain the differences.

(c) Check that the norm is conserved to rounding error, and say why that is not automatic for a sampled Fresnel kernel.

*Answer form:* the numbers $\Delta E$, $\pi\hbar/\Delta E$, the time and height of the first maximum of $P_R$ in each case, and brief explanations.

## Problem 12 ★★ Second-order perturbation theory from the generating functional

An oscillator is perturbed by $V_{\rm int}=g\,x^3$ ($g$ in J/m$^3$).

(a) From (9.4) and (9.5) derive $\langle x(\tau_1)x(\tau_2)x(\tau_3)x(\tau_4)\rangle_0$ and confirm Wick's theorem for four points.

(b) Show that $\langle x^3(\tau)\,x^3(0)\rangle_0=6\,[\hbar D(\tau)]^3+9\,[\hbar D(0)]^2\,\hbar D(\tau)$, and draw or describe the two diagrams.

(c) Expanding (9.6) to second order and using $Z[0]\propto e^{-E_0\mathcal T/\hbar}$, show that $\Delta E_0=-(g^2/2\hbar)\int_{-\infty}^{\infty}\langle x^3(\tau)x^3(0)\rangle_0\,d\tau$ and evaluate it.

(d) Check the answer against ordinary second-order perturbation theory, using $\langle1\vert\hat x^3\vert0\rangle=3x_{\rm zpf}^3$ and $\langle3\vert\hat x^3\vert0\rangle=\sqrt6\,x_{\rm zpf}^3$ with $x_{\rm zpf}=\sqrt{\hbar/2m\omega}$, and identify which diagram corresponds to which intermediate state.

*Answer form:* $\Delta E_0$ in terms of $g,\hbar,m,\omega$.

## Problem 13 ★★ Explain or criticise

Assess each statement. Say what is right in it, what is wrong or misleading, and how you would restate it.

(a) "The path integral shows that an electron really travels along all possible paths at once, but mostly along paths close to the classical one."

(b) "The Aharonov–Bohm effect proves that the vector potential, and not the magnetic field, is the physically real quantity."

(c) "The instanton solution shows that a particle takes a time of about $2/\omega$ to tunnel through the barrier."

(d) "A path-integral molecular-dynamics simulation with 32 beads follows the real-time quantum motion of the protons in ice."

(e) "Ray theory is to the wave equation exactly what classical mechanics is to the time-dependent Schrödinger equation."

*Answer form:* a short paragraph for each.

## Problem 14 ★★★ Computational: a proton and a deuteron in a hydrogen bond

Extend `code/02_pimc_oscillator_double_well.py` to the model of Worked example 4: the double well (6.1) with $V_0=100$ meV and $2a=0.40$ Å at 300 K, for a proton and for a deuteron.

(a) As validation, derive (5.7), and show that the partition function of the $P$-bead oscillator is $Z_P=1/[2\sinh(Pu/2)]$ with $2\sinh(u/2)=\beta\hbar\omega/P$. Find the leading correction to the free energy for large $P$.

(b) Express the model in oscillator units: find $a$ in units of $\sqrt{\hbar/m\omega}$ and $\beta\hbar\omega$ for each isotope.

(c) Run the sampler for $P=1,4,16,64$ and tabulate the ratio of the position density at the midpoint to its maximum. Compare with the exact values from `code/03_instanton_double_well.py` (0.96 for H, 0.60 for D) and with the classical value.

(d) State how many beads are needed and relate this to $\beta\hbar\omega$. What would a simulation with classical nuclei conclude about the symmetry of this bond and about its isotope dependence?

*Answer form:* derivation for (a); a table for (c); short answers for (d).
