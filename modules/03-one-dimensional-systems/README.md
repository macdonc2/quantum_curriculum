# Module 03: One-dimensional systems

## Overview

One dimension is where quantum mechanics becomes a calculation rather than a set of postulates. The time-independent Schrödinger equation in 1D is a second-order ordinary differential equation of exactly the type you solve for plane waves in a layered Earth, and almost every method you own carries over: matching at interfaces, propagator matrices, reflection and transmission coefficients, trapped modes, leaky modes, stop bands. This module develops the quantum versions with their own vocabulary (bound states, tunnelling, the S-matrix, resonances, Bloch bands) and marks where the interpretation differs although the mathematics is the same.

The module is also where the theory first meets devices and nature with quantitative success. The exponential sensitivity of tunnelling to barrier width and height explains why a scanning tunnelling microscope resolves single atoms, why the alpha-decay half-lives of heavy nuclei span 24 orders of magnitude for little more than a factor of two in decay energy, why uranium-238 and thorium-232 are still present to heat the Earth and to date it, and how a flash memory cell holds charge for a decade and is rewritten in a millisecond. Periodic potentials give the band structure on which all of semiconductor physics rests.

Later modules build on this: WKB ([Module 07](../07-approximation-methods/README.md)) refines the tunnelling exponent, scattering theory ([Module 09](../09-scattering-theory/README.md)) generalises the S-matrix and its poles, instantons ([Module 12](../12-path-integrals/README.md)) recompute the double-well splitting, and band theory underlies [Module 25](../25-many-body/README.md) and [Module 26](../26-topological-phases/README.md).

**Prerequisites.** [Module 01](../01-origins-and-wave-mechanics/README.md) (Schrödinger equation, probability current, wave packets) and [Module 02](../02-formalism/README.md) (eigenvalue problems for Hermitian operators, the two-level system).

**Learning objectives.** After this module you will be able to

- solve for the bound states of square, delta and double wells, and state and prove the general properties of 1D bound states (non-degeneracy, node count, parity, existence);
- compute reflection and transmission through steps and barriers, and estimate tunnelling probabilities for smooth barriers with the Gamow factor;
- build the transfer matrix and S-matrix of an arbitrary layered potential, and translate each object into its Thomson–Haskell or reflectivity-method counterpart;
- construct the retarded Green's function of a 1D potential from two scattering solutions, and read bound states, the continuum and resonances from its poles and cut;
- analyse resonant tunnelling through a double barrier as a Fabry–Pérot cavity, and relate resonance width to lifetime;
- derive Bloch's theorem and the Kronig–Penney band structure, and extract group velocities and effective masses;
- compute spectra numerically by finite differences, shooting and the Numerov method, with error control;
- make quantitative estimates for the STM, alpha decay, field emission, quantum wells, resonant tunnelling diodes, flash memory and the ammonia inversion.

## Bridge from wave physics

Fix the frequency of an acoustic wave in a horizontally layered fluid and separate the horizontal dependence $e^{i\omega p x}$. With constant density the pressure obeys

$$
\frac{d^2 P}{dz^2} + \omega^2\left(\frac{1}{c(z)^2} - p^2\right)P = 0 .
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $P(z)$ | pressure amplitude at depth $z$ | Pa |
| $c(z)$ | sound speed | m/s |
| $p$ | horizontal slowness (ray parameter) | s/m |
| $\omega$ | angular frequency | rad/s |

The time-independent Schrödinger equation (1.1) below is the same equation with $\omega^2(1/c^2 - p^2) \to 2m(E-V)/\hbar^2$. Everything that follows from the ODE alone is therefore shared, and the dictionary is exact:

| Quantum mechanics (fixed $E$) | Layered-medium wave physics (fixed $\omega$, $p$) |
|---|---|
| local wavenumber $k(x)=\sqrt{2m(E-V)}/\hbar$ | vertical wavenumber $\omega\sqrt{1/c^2-p^2}$ |
| potential barrier, $V>E$ | high-velocity layer beyond critical incidence, $p>1/c$ |
| tunnelling | frustrated total internal reflection through a thin fast layer |
| position-dependent mass $m(x)$ | density $\rho(z)$ (acoustics); $1/m \leftrightarrow$ rigidity $\mu$ (SH waves) |
| bound state in a well | trapped mode in a low-velocity channel (Love wave, SOFAR channel) |
| propagator of $(\psi,\psi'/m)$ across a layer | Thomson–Haskell layer matrix for (displacement, traction) |
| S-matrix and its composition rule | reflection/transmission operators and Kennett's addition rules |
| resonance (quasi-bound state) | leaky mode; Fabry–Pérot peak; thin-bed tuning |
| retarded Green's function $G^R(x,x';E)$ (Section 5.4) | fixed-frequency Green's function of the stack with the radiation condition |
| band gap of a periodic potential | stop band of a periodically layered medium (Bragg reflection) |

Where the map fails, or needs care:

1. **Dispersion.** The correspondence holds frequency by frequency. In the time domain the Schrödinger equation is first order in $t$ with $\omega = \hbar k^2/2m$ in free space, so pulses always disperse and there is no analogue of a non-dispersive wavelet.
2. **What the amplitude means.** $T$ is not the fraction of a wave's energy that gets through. A single electron is detected whole, on one side or the other, with probabilities $T$ and $R$ ([Module 01](../01-origins-and-wave-mechanics/README.md)). The tunnelling current in a device is the statistical outcome of many such all-or-nothing events, which is why it has shot noise.
3. **Eigenvalue role.** In a trapped-mode problem you fix $\omega$ and solve for the horizontal wavenumber. In quantum mechanics the eigenvalue is $E$, which enters the ODE the way $-\omega^2p^2$ does. Bound-state energies between the well bottom and the asymptotic potential correspond to phase velocities between the layer and half-space velocities.
4. **Polarisation.** The scalar problem has a $2\times2$ propagator, like SH or acoustic waves. P–SV coupling ($4\times4$) corresponds to multichannel scattering, which appears in [Module 09](../09-scattering-theory/README.md).

## 1. The stationary problem in one dimension

A state of definite energy has the form $\psi(x)e^{-iEt/\hbar}$ ([Module 01](../01-origins-and-wave-mechanics/README.md)), and $\psi$ obeys

$$
-\frac{\hbar^2}{2m}\frac{d^2\psi}{dx^2} + V(x)\,\psi = E\,\psi . \tag{1.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\psi(x)$ | spatial part of a stationary-state wavefunction | $\text{m}^{-1/2}$ if normalisable |
| $V(x)$ | potential energy | J |
| $E$ | energy eigenvalue | J |
| $m$ | particle mass | kg |

Where $E>V$ the solutions oscillate with local wavenumber $k$; where $E<V$ (classically forbidden) they are real exponentials with decay constant $\kappa$:

$$
k(x) = \frac{\sqrt{2m\,(E-V(x))}}{\hbar}, \qquad \kappa(x) = \frac{\sqrt{2m\,(V(x)-E)}}{\hbar} .
$$

**Symbols**

- $k(x)$: local wavenumber in an allowed region, rad/m.
- $\kappa(x)$: local decay constant in a forbidden region, $\text{m}^{-1}$. The amplitude falls by $e$ over the *penetration depth* $1/\kappa$.

**Matching conditions.** Integrating (1.1) over a vanishing interval around a point $x_0$ gives

$$
\psi'(x_0^+) - \psi'(x_0^-) = \frac{2m}{\hbar^2}\lim_{\epsilon\to0}\int_{x_0-\epsilon}^{x_0+\epsilon} \bigl(V(x)-E\bigr)\psi\,dx . \tag{1.2}
$$

For a finite jump in $V$ the right side vanishes, so $\psi$ and $\psi'$ are continuous. For $V = g\,\delta(x-x_0)$ the slope jumps by $(2mg/\hbar^2)\psi(x_0)$ while $\psi$ stays continuous. At an infinite wall $\psi=0$ and $\psi'$ is unconstrained.

**Symbols**

- $g$: strength of a delta-function potential, J m (negative for a well).
- $\psi' \equiv d\psi/dx$.

In semiconductor heterostructures the band-edge effective mass ([Section 8](#8-periodic-potentials-and-bands)) differs from layer to layer, and the Hermitian form of the kinetic energy is the BenDaniel–Duke operator

$$
-\frac{\hbar^2}{2}\frac{d}{dx}\!\left(\frac{1}{m(x)}\frac{d\psi}{dx}\right) + V(x)\psi = E\psi , \tag{1.3}
$$

whose matching conditions are continuity of $\psi$ and of $\psi'/m$. These are the acoustic conditions (pressure and $\rho^{-1}\partial_z P$ continuous) with $m\leftrightarrow\rho$.

**Symbols**

- $m(x)$: position-dependent effective mass, kg; piecewise constant in a layered structure.

**The Wronskian and the current.** For two solutions $\psi_1,\psi_2$ of (1.1) with energies $E_1, E_2$,

$$
\frac{d}{dx}\bigl(\psi_1\psi_2' - \psi_1'\psi_2\bigr) = \frac{2m}{\hbar^2}\,(E_1-E_2)\,\psi_1\psi_2 . \tag{1.4}
$$

At equal energies the Wronskian $W = \psi_1\psi_2'-\psi_1'\psi_2$ is constant. Applied to $\psi^*$ and $\psi$ it says that the probability current $j = (\hbar/m)\,\mathrm{Im}(\psi^*\psi')$ is independent of $x$ in a stationary state: flux conservation.

**Symbols**

- $W$: Wronskian of two solutions, units of $\psi_1\psi_2/\text{m}$.
- $j$: probability current, $\text{s}^{-1}$ in 1D.

**Structure of the spectrum.** Let $V\to V_\pm$ as $x\to\pm\infty$ with $V_-\le V_+$. For $E<V_-$ both tails are exponentials and only special energies allow decay on both sides: a discrete set of normalisable *bound states*. For $V_-<E<V_+$ there is one bounded solution for every $E$ (a wave totally reflected). For $E>V_+$ there are two (incidence from the left and from the right): the continuum of *scattering states*, normalised to flux or to a delta function rather than to unity.

## 2. General properties of bound states

Four theorems hold for any reasonable $V(x)$ on the line. Most fail in higher dimensions.

**(a) Bound states are non-degenerate.** If $\psi_1$ and $\psi_2$ are bound states with the same energy, $W$ is constant by (1.4) and vanishes at infinity, so $\psi_1'/\psi_1=\psi_2'/\psi_2$ everywhere and $\psi_2\propto\psi_1$. A corollary: since $\psi^*$ solves the same real equation, a bound-state wavefunction can be taken real. The theorem fails on a ring (periodic boundary conditions: $e^{\pm ikx}$ are degenerate) and wherever an impenetrable wall disconnects the line.

**(b) Parity.** If $V(-x)=V(x)$, the parity operator $\hat\Pi\psi(x)=\psi(-x)$ commutes with $\hat H$. By (a) each bound state is an eigenfunction of $\hat\Pi$: even or odd.

**(c) Node theorem.** Order the bound states by energy, $E_1<E_2<\dots$. The $n$-th has exactly $n-1$ nodes, and between two adjacent nodes of $\psi_n$ lies a node of $\psi_{n+1}$. The interlacing follows from (1.4): let $a<b$ be adjacent nodes of $\psi_1$ (possibly $\pm\infty$) with $\psi_1>0$ between them, and let $E_2>E_1$. Integrating (1.4),

$$
\psi_1'(a)\,\psi_2(a) - \psi_1'(b)\,\psi_2(b) = -\frac{2m}{\hbar^2}(E_2-E_1)\int_a^b\psi_1\psi_2\,dx .
$$

If $\psi_2$ were positive throughout $(a,b)$ the left side would be $\ge0$ (because $\psi_1'(a)\ge0\ge\psi_1'(b)$) and the right side negative, a contradiction. So $\psi_2$ changes sign between any two nodes of $\psi_1$, including the "nodes" at infinity. That the count rises by exactly one per level is the Sturm oscillation theorem (Landau and Lifshitz, §21). The ground state is nodeless. This is the same Sturm–Liouville theorem that makes the overtone number $n$ of a toroidal mode ${}_nT_\ell$ equal to the number of zero crossings of its radial eigenfunction in the mantle (it does not hold for spheroidal modes, which obey a coupled system and not a single second-order equation), and it is the basis of the node-counting eigenvalue search in [Section 9](#9-numerical-methods).

**(d) Any attractive well binds.** Suppose $V\to0$ at infinity and $\int V\,dx<0$. Rayleigh's principle ($E_1\le\langle\psi\vert\hat H\vert\psi\rangle$ for any normalised trial function; [Module 07](../07-approximation-methods/README.md) develops it) with the trial function $\psi_\alpha=\sqrt{\alpha}\,e^{-\alpha\lvert x\rvert}$ gives

$$
\langle \hat H\rangle_\alpha = \frac{\hbar^2\alpha^2}{2m} + \alpha\int V(x)\,e^{-2\alpha\lvert x\rvert}dx \;\xrightarrow{\ \alpha\to0\ }\; \alpha\int V\,dx + O(\alpha^2) < 0 .
$$

**Symbols**

- $\alpha$: variational inverse width of the trial function, $\text{m}^{-1}$.

So $E_1<0$: there is at least one bound state however weak the well. The kinetic cost of spreading out falls as $\alpha^2$ while the potential gain falls only as $\alpha$. In three dimensions the corresponding powers are $\alpha^2$ and $\alpha^3$ and a weak well does not bind. The wave-physics twin is that the fundamental Love mode has no cut-off frequency (Problem 4).

## 3. Wells

### 3.1 The infinite well

For $V=0$ on $0<x<L$ and $\psi(0)=\psi(L)=0$,

$$
\psi_n(x) = \sqrt{\frac{2}{L}}\,\sin\frac{n\pi x}{L}, \qquad E_n = \frac{n^2\pi^2\hbar^2}{2mL^2}, \qquad n = 1,2,3,\dots \tag{3.1}
$$

**Symbols**

- $L$: width of the well, m.
- $n$: quantum number; the state has $n-1$ interior nodes, as (c) requires.

This is a string with fixed ends, except that the eigenvalue goes as $n^2$ because $E\propto k^2$. The lowest energy is not zero: confinement to $L$ forces a momentum spread $\sim\hbar/L$ ([Module 02](../02-formalism/README.md)). An electron in a 1 nm box has $E_1 = 0.376$ eV; in the 8 nm GaAs layer of Worked example 2, where the effective mass is $0.067\,m_e$, $E_1 = 88$ meV, several times the room-temperature $k_BT$ of 25 meV.

### 3.2 The finite well

Take $V=0$ for $\lvert x\rvert<a/2$ and $V=V_0$ outside, and look for $0<E<V_0$. By parity the interior solution is $\cos kx$ or $\sin kx$, and outside it is $e^{-\kappa\lvert x\rvert}$. Continuity of $\psi'/\psi$ at $x=a/2$ gives

$$
k\tan\frac{ka}{2} = \kappa \quad(\text{even}), \qquad -k\cot\frac{ka}{2} = \kappa \quad(\text{odd}), \qquad k^2+\kappa^2 = \frac{2mV_0}{\hbar^2} . \tag{3.2}
$$

With the dimensionless variables $z = ka/2$ and $z_0 = (a/2)\sqrt{2mV_0}/\hbar$ these are

$$
z\tan z = \sqrt{z_0^2 - z^2}\quad(\text{even}), \qquad -z\cot z = \sqrt{z_0^2-z^2}\quad(\text{odd}) . \tag{3.3}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $a$ | well width | m |
| $V_0$ | well depth | J |
| $k,\ \kappa$ | interior wavenumber and exterior decay constant | $\text{m}^{-1}$ |
| $z$ | $ka/2$, half the phase accumulated across the well | dimensionless |
| $z_0$ | well strength; the single parameter that fixes the spectrum in units of $\hbar^2/2ma^2$ | dimensionless |

The left sides of (3.3) rise from 0 to $\infty$ on successive intervals of width $\pi/2$; the right side is a quarter circle of radius $z_0$. Hence:

- the number of bound states is $N = 1+\lfloor 2z_0/\pi\rfloor$, alternating even, odd, even, …, and never zero, as (d) demands;
- **deep well**, $z_0\gg1$: the low roots are $z_n\approx(n\pi/2)(1-1/z_0)$, i.e. the infinite-well levels (3.1) for a well of effective width $a+2/\kappa_0$ with $\kappa_0=\sqrt{2mV_0}/\hbar$. The wavefunction leaks one penetration depth into each wall;
- **shallow well**, $z_0\ll1$: one state with $\kappa\approx mV_0a/\hbar^2$, bound by only $mV_0^2a^2/2\hbar^2$, with most of its probability outside the well.

These are also the dispersion equations of Love waves in a layer of thickness $H$ over a half-space. With vertical wavenumber $\nu_1$ in the layer, decay constant $\nu_2$ in the half-space and rigidities $\mu_{1,2}$, the Love-wave equation $\tan(\nu_1H) = \mu_2\nu_2/\mu_1\nu_1$ is the even case of (3.2) with $a=2H$ (the free surface acts as the symmetry plane), $k\to\nu_1$, $\kappa\to\nu_2$ and the weights $1/m\to\mu$ of (1.3). Problem 4 works this out.

### 3.3 The delta well

Let $V=g\,\delta(x)$ with $g<0$. Outside the origin $\psi=Ae^{-\kappa\lvert x\rvert}$, and the slope condition (1.2), $-2\kappa A = (2mg/\hbar^2)A$, fixes a single bound state:

$$
\kappa_0 = \frac{m\lvert g\rvert}{\hbar^2}, \qquad E = -\frac{m g^2}{2\hbar^2}, \qquad \psi(x) = \sqrt{\kappa_0}\,e^{-\kappa_0\lvert x\rvert} . \tag{3.4}
$$

**Symbols**

- $\kappa_0$: decay constant of the delta-well bound state, $\text{m}^{-1}$.
- $A$: amplitude of the wavefunction at the origin, $\text{m}^{-1/2}$; normalisation fixes $A=\sqrt{\kappa_0}$.

This is the shallow limit of the finite well with $g=-V_0a$. It is the right model whenever the range of a potential is short compared with the size of the state it binds, and it is the quantum relative of replacing a thin bed by a single reflectivity spike.

## 4. Scattering states: step, barrier and tunnelling

### 4.1 Reflection and transmission coefficients

For $E$ above the asymptotic potential on the left, a particle incident from the left is described by

$$
\psi(x) = \begin{cases} e^{ik_Lx} + r\,e^{-ik_Lx}, & x\to-\infty,\\[2pt] t\,e^{ik_Rx}, & x\to+\infty,\end{cases}
\qquad R = \lvert r\rvert^2, \quad T = \frac{k_R}{k_L}\lvert t\rvert^2 . \tag{4.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $k_L,\ k_R$ | asymptotic wavenumbers on the left and right | rad/m |
| $r,\ t$ | reflection and transmission amplitudes | dimensionless, complex |
| $R,\ T$ | reflection and transmission probabilities (ratios of reflected and transmitted to incident probability current) | dimensionless |

The factor $k_R/k_L$ is the ratio of group velocities $\hbar k/m$: probabilities are ratios of currents, not of $\lvert\psi\rvert^2$. Constancy of $j$ (Section 1) gives $R+T=1$. The stationary state (4.1) is the limit of a long wave packet; a packet with normalised wavenumber amplitude $\tilde\psi(k)$ is transmitted with probability $\int\lvert\tilde\psi(k)\rvert^2T(k)\,dk$.

### 4.2 The potential step

Let $V=0$ for $x<0$ and $V=V_0$ for $x>0$. For $E>V_0$, continuity of $\psi$ and $\psi'$ at $x=0$ gives

$$
r = \frac{k_1-k_2}{k_1+k_2}, \qquad t = \frac{2k_1}{k_1+k_2}, \qquad T = \frac{4k_1k_2}{(k_1+k_2)^2} . \tag{4.2}
$$

**Symbols**

- $k_1=\sqrt{2mE}/\hbar$, $k_2=\sqrt{2m(E-V_0)}/\hbar$: wavenumbers on the two sides, rad/m.

This is the normal-incidence reflection coefficient with impedance $\propto 1/k$. A classical particle with $E>V_0$ is always transmitted; a wave reflects from any change of impedance, including a downward step ($V_0<0$), and $R\to1$ as $E\to0^+$ for a step of either sign.

For $E<V_0$ put $k_2=i\kappa$. Then

$$
r = \frac{k_1-i\kappa}{k_1+i\kappa} = e^{-2i\theta}, \qquad \theta = \arctan\frac{\kappa}{k_1}, \qquad \psi(x>0) = \frac{2k_1}{k_1+i\kappa}\,e^{-\kappa x} . \tag{4.3}
$$

**Symbols**

- $\theta$: half the phase lag on total reflection, rad; runs from $\pi/2$ at $E\to0$ to $0$ at $E=V_0$.

Reflection is total, $\lvert r\rvert=1$, with a phase shift: the standing wave on the left is $2e^{-i\theta}\cos(k_1x+\theta)$. On the right the wavefunction is an evanescent tail carrying no current (its phase is constant). This is post-critical reflection, phase shift included. The energy derivative of the phase is a time delay: the reflected part of a packet is $\int\tilde a(E)\,e^{i[\arg r(E)-k_1x-Et/\hbar]}dE$, and its peak is where the phase is stationary in $E$ (the argument that gives the group velocity in [Module 01](../01-origins-and-wave-mechanics/README.md)), which is later than for a hard wall by $\tau = \hbar\,d(\arg r)/dE = 2/(v\kappa)$ with $v=\hbar k_1/m$ and $\tilde a(E)$ the packet's energy amplitude, as if the packet travelled a distance $1/\kappa$ into the step and back (for a beam, the lateral version is the Goos–Hänchen shift).

### 4.3 The rectangular barrier

Let $V=V_0$ for $0<x<a$ and zero elsewhere. Inside the barrier the general solution, written in terms of its value and slope at the left edge, is $\psi(x)=\psi(0)\cosh\kappa x+\psi'(0)\,\kappa^{-1}\sinh\kappa x$ for $E<V_0$. Feeding in $\psi(0)=1+r$, $\psi'(0)=ik(1-r)$ and demanding $\psi(a)=t$, $\psi'(a)=ikt$ (with $t$ referred to the right edge) gives two linear equations whose solution is

$$
t = \left[\cosh\kappa a - i\,\frac{k^2-\kappa^2}{2k\kappa}\sinh\kappa a\right]^{-1},
$$

and therefore

$$
T = \left[1+\frac{V_0^2\,\sinh^2\kappa a}{4E\,(V_0-E)}\right]^{-1}, \qquad E<V_0 . \tag{4.4}
$$

For $E>V_0$, $\kappa\to -ik_2$:

$$
T = \left[1+\frac{V_0^2\,\sin^2k_2a}{4E\,(E-V_0)}\right]^{-1}, \qquad E>V_0 . \tag{4.5}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $a$ | barrier width | m |
| $V_0$ | barrier height | J |
| $k=\sqrt{2mE}/\hbar$ | wavenumber outside | rad/m |
| $\kappa=\sqrt{2m(V_0-E)}/\hbar$ | decay constant inside, $E<V_0$ | $\text{m}^{-1}$ |
| $k_2=\sqrt{2m(E-V_0)}/\hbar$ | wavenumber inside, $E>V_0$ | rad/m |

*Tunnelling.* For $E<V_0$ the transmission is non-zero. When the barrier is opaque, $\kappa a\gg1$,

$$
T \approx \frac{16E\,(V_0-E)}{V_0^2}\;e^{-2\kappa a} . \tag{4.6}
$$

For an electron and a barrier 4.5 eV above its energy, $\kappa = 10.9\ \text{nm}^{-1}$, so each additional ångström of barrier reduces $T$ by a factor $e^{2\kappa\times0.1\,\text{nm}}=8.8$.

*Over-barrier resonances.* For $E>V_0$, $T=1$ exactly when $k_2a=n\pi$: a whole number of half-wavelengths fits in the barrier and the reflections from its two faces cancel. Between these energies $T$ dips, most deeply near odd multiples of $\pi/2$. This is the transparency of a half-wavelength layer and the maximum reflection of a quarter-wavelength layer: thin-bed tuning (Section 6). The same formula with $V_0<0$ describes a well, and the first transmission maximum of slow electrons crossing an attractive region is the 1D version of the Ramsauer–Townsend effect ([Module 09](../09-scattering-theory/README.md)).

*The top of the barrier.* At $E=V_0$, $T=[1+mV_0a^2/2\hbar^2]^{-1}$, well below 1. Nothing special happens at the classical threshold.

**Frustrated total internal reflection** is not an analogy to (4.4); it is (4.4). For an acoustic or SH wave incident beyond the critical angle on a fast layer of thickness $a$ between two identical slower half-spaces, replace $k\to\omega\sqrt{1/c_1^2-p^2}$ and $\kappa\to\omega\sqrt{p^2-1/c_2^2}$; with a density or rigidity contrast, use the weights of (1.3). The transmitted energy fraction falls as $e^{-2\kappa a}$, so a fast layer much thinner than $1/\kappa$ (a fraction of a wavelength) is nearly transparent to post-critical energy. The optical demonstration uses two prisms separated by a sub-wavelength gap; J. C. Bose did it with microwaves in 1897.

### 4.4 Smooth barriers: the Gamow factor

Real barriers are not rectangular. Slice a smooth barrier into slabs of width $\Delta x_j$ on which $V$ is nearly constant. If each slab is itself opaque, waves reflected back and forth inside the barrier are exponentially small corrections, and the amplitude simply decays by $e^{-\kappa_j\Delta x_j}$ across each slab. Multiplying,

$$
T \approx \exp\!\left[-2\int_{x_1}^{x_2}\kappa(x)\,dx\right] \equiv e^{-2G}, \qquad \kappa(x)=\frac{\sqrt{2m\,(V(x)-E)}}{\hbar} . \tag{4.7}
$$

**Symbols**

- $x_1,x_2$: classical turning points, where $V(x)=E$, m.
- $G$: Gamow exponent, dimensionless.

The prefactor of order one in (4.6) came from the abrupt edges; for a barrier that varies slowly on the scale $1/\kappa$ it is replaced by 1, as the WKB connection formulas show ([Module 07](../07-approximation-methods/README.md)). Equation (4.7) requires $G\gg1$ and $\lvert d\kappa/dx\rvert\ll\kappa^2$ away from the turning points. It is the evanescent continuation of the eikonal phase $\int k\,dx$, and the most useful formula in this module (Worked examples 3 and 5).

## 5. Transfer matrices and the S-matrix

### 5.1 The layer propagator

For a stack of layers, each with constant potential $V_j$, mass $m_j$ and thickness $d_j$, collect the two quantities that are continuous at interfaces into a state vector $\Psi=(\psi,\ \psi'/m)^{\mathsf T}$. Solving (1.3) within a layer gives $\Psi$ at its right face in terms of $\Psi$ at its left face:

$$
\Psi(x_j+d_j) = P_j\,\Psi(x_j), \qquad
P_j = \begin{pmatrix} \cos k_jd_j & \dfrac{m_j}{k_j}\sin k_jd_j \\[8pt] -\dfrac{k_j}{m_j}\sin k_jd_j & \cos k_jd_j \end{pmatrix} . \tag{5.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\Psi$ | state vector $(\psi,\ \psi'/m)$ | components differ by a factor $\text{m}^{-1}\,\text{kg}^{-1}$ |
| $P_j$ | propagator (transfer matrix) of layer $j$; real, $\det P_j=1$ | diagonal entries dimensionless; $P_{12}$ in kg m, $P_{21}$ in $\text{kg}^{-1}\,\text{m}^{-1}$ |
| $k_j=\sqrt{2m_j(E-V_j)}/\hbar$ | wavenumber in layer $j$; equal to $i\kappa_j$ when $E<V_j$, turning $\cos,\sin$ into $\cosh,\sinh$ | $\text{m}^{-1}$ |
| $d_j$ | thickness of layer $j$ | m |

Because $\Psi$ is continuous, the propagator of the whole stack is the ordered product

$$
P = P_N\cdots P_2P_1, \qquad \det P = 1 . \tag{5.2}
$$

**Symbols**

- $N$: number of layers. $P$: propagator of the whole stack.

$P$ is real for real $E$, and $\det P=1$ is flux conservation (constancy of the Wronskian). Equation (5.1) is, entry for entry, the Thomson–Haskell matrix for SH waves in a homogeneous layer, with $\Psi\leftrightarrow$ (displacement $u_y$, traction $\mu\,\partial_zu_y$), $1/m\leftrightarrow\mu$ and $k\leftrightarrow$ vertical wavenumber.

### 5.2 Amplitudes from the propagator

Let the stack occupy $0<x<D$ between uniform leads with $q_L=k_L/m_L$ and $q_R=k_R/m_R$. Inserting the left form of (4.1) at $x=0$ and $\psi=t\,e^{ik_R(x-D)}$ at $x=D$ into $\Psi(D)=P\,\Psi(0)$ and solving,

$$
t = \frac{2iq_L}{\mathcal D}, \qquad r = \frac{P_{21}+iq_LP_{22}-iq_RP_{11}+q_Lq_RP_{12}}{\mathcal D}, \qquad
\mathcal D = iq_LP_{22}+iq_RP_{11}+q_Lq_RP_{12}-P_{21} , \tag{5.3}
$$

with $T=(q_R/q_L)\lvert t\rvert^2$.

**Symbols**

- $q_{L,R}=k_{L,R}/m_{L,R}$: the admittance-like combinations in the two leads, $\text{m}^{-1}\,\text{kg}^{-1}$.
- $P_{ab}$: entries of the stack propagator (5.2).
- $\mathcal D(E)$: the common denominator; its zeros are the poles of the scattering amplitudes.
- $D$: total thickness of the stack, m.

Equations (4.2)–(4.5) are special cases (Problem 6; script `01`).

**Bound states are poles.** Below both asymptotic potentials $k_{L,R}=i\kappa_{L,R}$, and the "incident" term in (4.1) becomes the solution that grows away from the stack. A normalisable state must have none of it, which means $r,t\to\infty$: $\mathcal D(E)=0$, or

$$
\frac{\kappa_L}{m_L}P_{22} + \frac{\kappa_R}{m_R}P_{11} + \frac{\kappa_L\kappa_R}{m_Lm_R}P_{12} + P_{21} = 0 . \tag{5.4}
$$

**Symbols**

- $\kappa_{L,R}=\sqrt{2m_{L,R}(V_{L,R}-E)}/\hbar$: decay constants in the two leads, $\text{m}^{-1}$; $V_{L,R}$ are the lead potentials.

This one real equation contains (3.2) and (3.4), and it is the secular function whose roots a surface-wave code searches for. Bound states and scattering are two regions of one analytic function of $E$; [Module 09](../09-scattering-theory/README.md) develops this.

### 5.3 The S-matrix

The transfer matrix relates left to right. The scattering matrix relates outgoing to incoming. With flux-normalised amplitudes $a=\sqrt{q}\,A$ for the waves $A_Le^{ik_Lx}+B_Le^{-ik_Lx}$ on the left and $A_Re^{ik_Rx}+B_Re^{-ik_Rx}$ on the right,

$$
\begin{pmatrix} b_L \\ a_R \end{pmatrix} = S \begin{pmatrix} a_L \\ b_R \end{pmatrix}, \qquad
S = \begin{pmatrix} r & t' \\ t & r' \end{pmatrix}, \qquad S^\dagger S=\mathbb 1, \qquad S^{\mathsf T}=S . \tag{5.5}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $S$ | scattering matrix, $2\times2$, a function of $E$ | dimensionless |
| $A_{L,R},\ B_{L,R}$ | amplitudes of the right-going ($A$) and left-going ($B$) waves in the two leads | same as $\psi$ |
| $a_L,\ b_R$ | flux-normalised amplitudes of the waves moving towards the scatterer | dimensionless |
| $b_L,\ a_R$ | flux-normalised amplitudes of the waves moving away | dimensionless |
| $r,\ t$ | amplitudes for incidence from the left (flux-normalised) | dimensionless |
| $r',\ t'$ | amplitudes for incidence from the right | dimensionless |

Unitarity is conservation of probability, $\lvert a_L\rvert^2+\lvert b_R\rvert^2=\lvert b_L\rvert^2+\lvert a_R\rvert^2$. The symmetry $t=t'$ follows from time-reversal invariance (if $\psi$ is a solution for real $V$, so is $\psi^*$) and is the reciprocity theorem. Together they force $\lvert r\rvert=\lvert r'\rvert$ and $r'=-r^*t/t^*$: a barrier is equally transparent from both sides however asymmetric it is (Problem 6).

**Composition.** Two scatterers in series, with all amplitudes referred to a common point between them, combine as

$$
t_{12} = \frac{t_2\,t_1}{1-r_1'r_2}, \qquad r_{12} = r_1 + \frac{t_1'\,r_2\,t_1}{1-r_1'r_2} . \tag{5.6}
$$

**Symbols**

- Subscripts 1, 2: the left and right scatterer. $r_1'$ is the reflection amplitude of scatterer 1 seen from the right; $r_2$ that of scatterer 2 seen from the left.

Expanding $(1-r_1'r_2)^{-1}=\sum_n(r_1'r_2)^n$ displays the sum over reverberations between the two scatterers. Equation (5.6) is Kennett's addition rule for reflection and transmission operators, with $(1-r_1'r_2)^{-1}$ the reverberation operator. A product of propagators through a thick forbidden region contains both $e^{+\kappa d}$ and $e^{-\kappa d}$ and loses the small solution to rounding error once $e^{2\kappa d}$ exceeds $10^{16}$, corrupting resonances and bound states behind thick barriers. The recursion (5.6) involves only bounded quantities and is stable, which is why reflectivity-type recursions displaced Haskell products at high frequency.

| Quantum mechanics | Seismology of layered media |
|---|---|
| state vector $(\psi,\psi'/m)$ | displacement–traction vector (SH) or pressure–velocity vector (acoustic) |
| layer propagator (5.1) and product (5.2) | Thomson–Haskell layer matrices and their product |
| $r(E)$, $t(E)$ from (5.3) | plane-wave reflectivity of a stack at fixed $(\omega,p)$: the integrand of the reflectivity method |
| bound-state condition (5.4) | Love-wave secular equation |
| composition rule (5.6) | Kennett recursion; reverberation operator |
| complex zeros of $\mathcal D$ | leaky modes |
| Green's function $G^R(x,x';E)$ of (5.8) | fixed-frequency response of the stack to a point (plane) source |

### 5.4 The Green's function of a 1D potential

Sections 5.2 and 5.3 treated bound states and scattering as two aspects of one function $\mathcal D(E)$. The object behind that statement is the resolvent $(E-\hat H)^{-1}$. Its position-space kernel is the energy-domain Green's function,

$$
\left[E+\frac{\hbar^2}{2m}\frac{\partial^2}{\partial x^2}-V(x)\right]G(x,x';E)=\delta(x-x') . \tag{5.7}
$$

**Symbols**

- $G(x,x';E)$: amplitude at $x$ due to a unit point source at $x'$, at energy $E$; units $\text{J}^{-1}\,\text{m}^{-1}$.
- $x'$: source position, m.

Under the dictionary of the Bridge section this is the fixed-frequency (Helmholtz) Green's function of a layered medium, and it is built the same way. For $x\ne x'$, $G$ solves (1.1) in $x$. At $x=x'$ it is continuous, and integrating (5.7) across the source as in (1.2) shows that its slope jumps by $2m/\hbar^2$. Let $\psi_L(x)$ be the solution of (1.1) that obeys the boundary condition at $x\to-\infty$ and $\psi_R(x)$ the one that obeys it at $x\to+\infty$. Then

$$
G(x,x';E)=\frac{2m}{\hbar^2}\,\frac{\psi_L(x_<)\,\psi_R(x_>)}{W[\psi_L,\psi_R]},\qquad W[\psi_L,\psi_R]=\psi_L\psi_R'-\psi_L'\psi_R . \tag{5.8}
$$

**Symbols**

- $x_<,\ x_>$: the smaller and the larger of $x$ and $x'$, m.
- $\psi_L,\ \psi_R$: solutions of (1.1) at energy $E$ satisfying the left and right boundary conditions; any normalisation, since it cancels against $W$.
- $W[\psi_L,\psi_R]$: their Wronskian, independent of $x$ by (1.4).

**Boundary conditions and the $i\epsilon$ prescription.** Below both lead potentials the boundary condition is decay, and $G$ is real and unique (away from the bound-state energies, where it has poles). In the continuum no solution decays and a choice has to be made. The *retarded* function $G^R$ takes both solutions outgoing: $\psi_R\propto e^{+ik_Rx}$ on the far right and $\psi_L\propto e^{-ik_Lx}$ on the far left. Equivalently, evaluate (5.8) at $E+i\epsilon$ with $\epsilon\to0^+$: then $\mathrm{Im}\,k>0$, the outgoing waves are the ones that decay, and the single rule "take the decaying solution" covers every energy. With the time dependence $e^{-iEt/\hbar}$ of the notation page, $G^R$ is the one-sided Fourier transform of the propagator $K$ of [Module 01](../01-origins-and-wave-mechanics/README.md), which is why it is the causal choice:

$$
G^R(x,x';E)=-\frac{i}{\hbar}\int_0^\infty K(x,t;x',0)\,e^{i(E+i\epsilon)t/\hbar}\,dt .
$$

**Symbols**

- $K(x,t;x',0)=\langle x\vert e^{-i\hat Ht/\hbar}\vert x'\rangle$: time-domain propagator, $\text{m}^{-1}$.
- $\epsilon$: positive infinitesimal energy, J; it makes the integral converge and selects outgoing waves.

The *advanced* function $G^A$ takes incoming waves ($E-i\epsilon$); for real $V$, $G^A=(G^R)^*$. (In texts that use $e^{+i\omega t}$ the roles of $\pm i\epsilon$ are exchanged.) For a free particle $\psi_{L,R}=e^{\mp ikx}$ and $W=2ik$, so

$$
G_0^R(x,x';E)=\frac{m}{i\hbar^2k}\,e^{ik\lvert x-x'\rvert}=\frac{e^{ik\lvert x-x'\rvert}}{i\hbar v},\qquad k=\frac{\sqrt{2mE}}{\hbar},\quad v=\frac{\hbar k}{m} ,
$$

which is $2m/\hbar^2$ times the one-dimensional Helmholtz Green's function $e^{ik\lvert x-x'\rvert}/2ik$.

**Symbols**

- $G_0^R$: retarded Green's function for $V=0$. $v$: particle (group) velocity, m/s.

**Amplitudes from $G$.** For a stack on $0<x<D$ between identical leads, $\psi_R$ is the scattering state (4.1) for incidence from the left and $\psi_L$ the one for incidence from the right, $t'e^{-ikx}$ in the left lead. Evaluating the Wronskian there gives $W=2ikt'$, and (5.8) becomes

$$
G^R(x,x';E)=\frac{1}{i\hbar v}\times
\begin{cases}
e^{ik\lvert x-x'\rvert}+r\,e^{-ik(x+x')}, & x,\,x'\le0,\\[2pt]
t\,e^{ik(x-D)}\,e^{-ikx'}, & x'\le0,\ x\ge D .
\end{cases} \tag{5.9}
$$

A source in front of the stack produces the direct wave plus the reflected wave, and behind the stack the transmitted wave: the reflection and transmission responses of the reflectivity method. In particular $t(E)=i\hbar v\,G^R(D,0;E)$, which in electron-transport theory is called the Fisher–Lee relation. Script `01` checks (5.9) by computing $G^R$ without transfer matrices.

**Analytic structure.** By (5.3), $r$ and $t$ carry the denominator $\mathcal D(E)$, so (5.9) shows that $G^R$ is singular where $\mathcal D$ vanishes. Three kinds of singularity occur, and each has a wave-physics counterpart.

- *Poles on the real axis*, below both lead potentials, are the bound states. There $W=0$, which means $\psi_L\propto\psi_R$: one solution decays on both sides. The residue is $\psi_n(x)\psi_n(x')$. These are the trapped modes.
- *A branch cut* runs along the continuum, because $k=\sqrt{2m(E-V_\pm)}/\hbar$ changes sign between $E+i\epsilon$ and $E-i\epsilon$. Across it $G^R-G^A=2i\,\mathrm{Im}\,G^R$, and $-\pi^{-1}\,\mathrm{Im}\,G^R(x,x;E)$ is the local density of states: the number of states per unit energy and length at $x$, equal to $1/\pi\hbar v$ for a free particle. This is the body-wave continuum. In the Tersoff–Hamann approximation (1985; an s-wave tip, low bias) the STM current is proportional to this quantity for the sample, evaluated at the Fermi energy and at the position of the tip.
- *Poles on the second sheet*, reached by continuing $G^R$ downwards through the cut to $\mathrm{Im}\,k<0$, lie at $E_r-i\Gamma/2$. They are the resonances of Section 6. Their "eigenfunctions" are outgoing and grow exponentially away from the structure, so they are not states in Hilbert space; they are the leaky modes. A pole close to the real axis produces the Breit–Wigner peak (6.3) in $t=i\hbar v\,G^R$.

The first two are summarised by the spectral representation

$$
G^R(x,x';E)=\sum_n\frac{\psi_n(x)\,\psi_n^*(x')}{E-E_n}+\sum_{\sigma}\int\frac{\psi_{E'\sigma}(x)\,\psi_{E'\sigma}^*(x')}{E-E'+i\epsilon}\,dE' .
$$

**Symbols**

- $\psi_n,\ E_n$: normalised bound states and their energies.
- $\psi_{E'\sigma}$: scattering states normalised to $\delta(E-E')$, units $\text{J}^{-1/2}\,\text{m}^{-1/2}$; $\sigma$ labels incidence from the left or from the right. The integral runs over the continuum.

**Dyson's equation.** Split $\hat H=\hat H_0+\hat V$. Then $G=G_0+G_0\hat VG$, which for $V=g\,\delta(x)$ on a free background is an algebraic equation for $G(0,x')$ with the solution

$$
G(x,x';E)=G_0(x,x';E)+G_0(x,0;E)\,\frac{g}{1-g\,G_0(0,0;E)}\,G_0(0,x';E),\qquad 1-g\,G_0^R(0,0;E)=1+\frac{img}{\hbar^2k} .
$$

The middle factor is the sum of the geometric series $g+gG_0g+gG_0gG_0g+\dots$ of repeated scatterings (the Born series, summed), the same structure as the reverberation operator in (5.6). Comparing with (5.9), $t=[1-gG_0^R(0,0)]^{-1}=1/(1+i\beta)$ with $\beta=mg/\hbar^2k$ (Problem 6). The pole is at $k=-img/\hbar^2$. For a well ($g<0$) this is $k=i\kappa_0$, the bound state (3.4). For a barrier ($g>0$) it has $\mathrm{Im}\,k<0$: it lies on the second sheet and is not a bound state. [Module 09](../09-scattering-theory/README.md) develops the same equations in three dimensions (Lippmann–Schwinger equation, T-matrix, analytic S-matrix).

**Self-energy of the leads.** The same algebra removes the leads from a numerical problem. In the discretisation (9.1) of Section 9, a uniform lead beyond the last grid point carries only an outgoing wave, $\psi_{j+1}=e^{i\theta}\psi_j$, and substituting this into the last row of the difference equation closes the system exactly. The finite matrix to invert is $E-H-\Sigma_L-\Sigma_R$, where each lead contributes to its end site the complex, energy-dependent term

$$
\Sigma(E)=-\frac{\hbar^2}{2mh^2}\,e^{i\theta},\qquad E-V_{\rm lead}=\frac{\hbar^2}{mh^2}\,(1-\cos\theta) .
$$

**Symbols**

- $\Sigma(E)$: self-energy of a semi-infinite lead, J; it acts only on the grid point adjacent to the lead.
- $h$: grid spacing, m. $\theta$: phase advance per grid step in the lead ($kh$ for small $h$), rad, taken with $\mathrm{Im}\,\theta\ge0$ for $G^R$.
- $V_{\rm lead}$: potential in the lead, J.

Its imaginary part, $-(\hbar^2/2mh^2)\sin\theta=-\hbar v/2h$, makes the truncated Hamiltonian non-Hermitian: probability on the end site leaks into the lead at the rate $v/h$, with nothing returned. This is an exact absorbing boundary for the discrete problem at one energy, and it is how script `01` computes $G^R$. Self-energies reappear, with the same meaning (the effect of the eliminated part of a system on the part kept: a level shift from $\mathrm{Re}\,\Sigma$ and a decay rate $-2\,\mathrm{Im}\,\Sigma/\hbar$), in [Module 09](../09-scattering-theory/README.md) and in the field-theory modules.

## 6. Resonant tunnelling

Put two barriers in series with a well of width $w$ between them. From (5.6), with the propagation phase $e^{2ikw}$ for the round trip in the well absorbed into the reflection phases,

$$
T = \frac{T_1T_2}{\bigl\lvert 1-\sqrt{R_1R_2}\,e^{i\phi}\bigr\rvert^2}, \qquad \phi = 2kw+\arg r_1'+\arg r_2 . \tag{6.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $T_{1,2},\ R_{1,2}$ | transmission and reflection probabilities of each barrier alone | dimensionless |
| $w$ | well width between the barriers | m |
| $k$ | wavenumber in the well | rad/m |
| $\phi$ | round-trip phase in the well, including the reflection phases | rad |

Off resonance the denominator is of order one and $T\approx T_1T_2$, the product one would guess. When $\phi=2\pi n$ the reverberations add in phase and

$$
T_{\rm res} = \frac{T_1T_2}{(1-\sqrt{R_1R_2})^2}\;\approx\;\frac{4T_1T_2}{(T_1+T_2)^2}\quad(T_{1,2}\ll1) . \tag{6.2}
$$

**Symbols**

- $T_{\rm res}$: transmission at the centre of a resonance, dimensionless. $n$: integer labelling the resonance.

$T_{\rm res}$ equals 1 for identical barriers *no matter how opaque each one is*. Two barriers that each pass one electron in a million together pass every electron at exactly the right energy, in the steady state (Problem 10 examines how much this idealisation claims). This is the Fabry–Pérot interferometer: the well is the cavity and the barriers are the mirrors. In the steady state the amplitude inside the well has built up to $\sim1/\sqrt{T_1}$ times the incident amplitude, so that the small leakage through the second barrier equals the incident flux.

The condition $\phi=2\pi n$ is the quantisation condition for the well with the walls' reflection phases in place of hard-wall phases, so the resonances sit at the energies of the *quasi-bound states* of the well. Expanding $\phi$ to first order in $E-E_r$ in (6.1) gives the Breit–Wigner form

$$
T(E) \approx \frac{\Gamma_L\Gamma_R}{(E-E_r)^2+\Gamma^2/4}, \qquad \Gamma=\Gamma_L+\Gamma_R, \qquad \Gamma_{L,R} = \frac{T_{1,2}}{d\phi/dE} = \hbar\,\nu_a\,T_{1,2}, \qquad \nu_a = \frac{v}{2w_{\rm eff}} . \tag{6.3}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $E_r$ | resonance energy | J |
| $\Gamma_{L,R}$ | partial widths for escape through the left and right barriers | J |
| $\Gamma$ | full width at half maximum | J |
| $\nu_a$ | attempt frequency: the rate at which a particle in the well strikes one barrier | $\text{s}^{-1}$ |
| $v=\hbar k/m$ | velocity in the well | m/s |
| $w_{\rm eff}$ | effective well width, $\approx w+2/\kappa$, defined by $d\phi/dE = 2w_{\rm eff}/\hbar v$ | m |

The width has a direct physical meaning. A particle placed in the well escapes at the rate $\nu_a(T_1+T_2)$: attempts per second times probability per attempt. The quasi-bound state therefore decays as $e^{-t/\tau}$ with

$$
\tau = \frac{\hbar}{\Gamma} .
$$

**Symbols**

- $\tau$: lifetime of the quasi-bound state, s.

A state with lifetime $\tau$ has a Lorentzian energy distribution of width $\hbar/\tau$. The unit transmission on resonance is a steady-state result that takes a time of order $\tau$ to establish, like the ring-up of a cavity. In the complex-energy plane the resonance is a zero of $\mathcal D$ at $E_r-i\Gamma/2$: a leaky mode. With one barrier made impenetrable, $\nu_aT$ is Gamow's formula for the alpha-decay rate (Worked example 3).

**Thin-bed tuning** is the low-finesse limit of the same formula. A single bed with interface reflection coefficients $r_1,r_2$ has reflectivity $(r_1+r_2e^{2ikd})/(1+r_1r_2e^{2ikd})$ by (5.6); for a bed with $r_2=-r_1$ this peaks at a thickness of a quarter wavelength (the tuning thickness) and vanishes at half a wavelength, which is the $E>V_0$ behaviour of (4.5). In seismology the reflection coefficients are a few per cent and the resonance is broad. In a semiconductor double barrier $R_{1,2}$ are within a few per cent of unity ($T_1=0.02$ in Worked example 4) and the resonance is sharp enough to dominate the current–voltage characteristic.

## 7. The double well and tunnelling splitting

Two identical wells separated by a barrier have, by parity, even and odd eigenstates. If the barrier were impenetrable each level $E_0$ would be doubly degenerate (the exception to theorem (a)). Tunnelling lifts the degeneracy by a small amount $\Delta E$, with the nodeless even state lower.

An exactly solvable case is a pair of delta wells, $V=g[\delta(x-d/2)+\delta(x+d/2)]$ with $g<0$. Using $\cosh\kappa x$ or $\sinh\kappa x$ between the wells, $e^{-\kappa\lvert x\rvert}$ outside, and the jump condition (1.2) at $x=d/2$:

$$
\kappa_\pm = \kappa_0\left(1\pm e^{-\kappa_\pm d}\right), \qquad
\Delta E = E_--E_+ \approx 4\lvert E_0\rvert\,e^{-\kappa_0d}\quad(\kappa_0d\gg1) . \tag{7.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $d$ | separation of the two wells | m |
| $\kappa_\pm$ | decay constants of the even ($+$) and odd ($-$) states | $\text{m}^{-1}$ |
| $E_\pm=-\hbar^2\kappa_\pm^2/2m$ | their energies | J |
| $\kappa_0,\ E_0$ | decay constant and energy (3.4) of a single well | $\text{m}^{-1}$, J |
| $\Delta E$ | tunnelling splitting | J |

In the basis of states localised in the left and right wells, $\lvert L\rangle,\lvert R\rangle=(\lvert+\rangle\pm\lvert-\rangle)/\sqrt2$, this is the two-level system of [Module 02](../02-formalism/README.md) with off-diagonal element $-\Delta E/2$. A particle prepared in the left well is not in a stationary state; the probability of finding it on the right is $\sin^2(\Delta E\,t/2\hbar)$, and it oscillates back and forth with period $2\pi\hbar/\Delta E$.

Two points of general validity are visible in (7.1). First, the splitting is proportional to the tunnelling *amplitude* $e^{-\kappa_0d}$, the overlap of one well's tail with the other well, whereas a decay *rate* through the same barrier is proportional to the probability $e^{-2\kappa_0d}$. Second, the splitting is exponentially sensitive to mass through $\kappa$. Both are borne out by ammonia (Applications). When the wells are too close, $\kappa_0d<1$, the odd state is not bound at all.

## 8. Periodic potentials and bands

### 8.1 Bloch's theorem

Let $V(x+a)=V(x)$. The translation $\hat T_a\psi(x)=\psi(x+a)$ commutes with $\hat H$ and is unitary, so energy eigenstates can be chosen as eigenstates of $\hat T_a$ with eigenvalue of unit modulus:

$$
\psi_q(x+a) = e^{iqa}\,\psi_q(x) \quad\Longleftrightarrow\quad \psi_q(x) = e^{iqx}u_q(x),\quad u_q(x+a)=u_q(x) . \tag{8.1}
$$

**Symbols**

- $a$: period of the potential, m.
- $q$: Bloch wavenumber (crystal momentum divided by $\hbar$), rad/m, defined modulo $2\pi/a$; the interval $-\pi/a<q\le\pi/a$ is the first Brillouin zone.
- $u_q(x)$: cell-periodic part of the Bloch function.

In propagator language, let $M$ be the product (5.2) across one period. Equation (8.1) says $\Psi(0)$ is an eigenvector of $M$ with eigenvalue $e^{iqa}$. Since $M$ is real with unit determinant, its eigenvalues are $\lambda$ and $1/\lambda$ with $\lambda+1/\lambda=\operatorname{Tr}M$, hence

$$
\cos qa = \tfrac12\operatorname{Tr}M(E) \equiv F(E) . \tag{8.2}
$$

**Symbols**

- $M(E)$: propagator across one period, dimensionless determinant 1.
- $F(E)$: half its trace, a real function of energy.

Where $\lvert F\rvert\le1$, $q$ is real: an allowed *band* of extended states. Where $\lvert F\rvert>1$, $\lambda$ is real, $q=n\pi/a+i\,\mathrm{Im}\,q$, and every solution grows or decays by $e^{\pm\lvert\mathrm{Im}\,q\rvert a}$ per period: a *gap*, with no normalisable or bounded states in an infinite crystal. Gaps open at $q=n\pi/a$, the Bragg condition $2a=n\lambda$, where reflections from successive cells add in phase. This is the stop band of a periodically layered medium, and the Bloch wave in a gap is the evanescent wave that a Bragg mirror supports.

### 8.2 The Kronig–Penney model

For wells of width $w$ ($V=0$) alternating with barriers of width $b$ ($V=V_0$), $a=w+b$, the trace of $P_bP_w$ from (5.1) is

$$
\cos qa = \cos kw\,\cosh\kappa b + \frac{\kappa^2-k^2}{2k\kappa}\,\sin kw\,\sinh\kappa b , \qquad E<V_0, \tag{8.3}
$$

and for $E>V_0$ the same with $\kappa\to-ik_2$. In the limit $b\to0$, $V_0\to\infty$ at fixed area $g=V_0b$ (the Dirac comb),

$$
\cos qa = \cos ka + P\,\frac{\sin ka}{ka}, \qquad P = \frac{mga}{\hbar^2} . \tag{8.4}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $w,\ b$ | well and barrier widths; $a=w+b$ | m |
| $k,\ \kappa$ | wavenumber in the well and decay constant in the barrier, as in (4.4) | $\text{m}^{-1}$ |
| $P$ | dimensionless strength of the Dirac comb | dimensionless |

Above the barriers, (8.3) reads $\cos k_1w\cos k_2b-\tfrac12(k_1/k_2+k_2/k_1)\sin k_1w\sin k_2b$, which is Rytov's dispersion relation for a periodic two-layer medium at normal incidence with the impedance ratio $Z_1/Z_2$ in place of $k_2/k_1$.

The band edges are where $F=\pm1$; the states there are standing waves, even or odd about the centre of the well, and the gap is the energy difference between the standing wave concentrated in the wells and the one concentrated in the barriers. For a weak potential the gap at $q=n\pi/a$ is $2\lvert V_n\rvert$, twice the $n$-th Fourier coefficient of $V$ ([Module 07](../07-approximation-methods/README.md), degenerate perturbation theory; Problem 9 checks it for the comb).

### 8.3 Group velocity and effective mass

A wave packet of Bloch states centred on $q$ moves with the group velocity, and near a band edge $E_0$ at $q_0$ the dispersion is parabolic:

$$
v_g = \frac1\hbar\frac{dE}{dq}, \qquad E \approx E_0+\frac{\hbar^2(q-q_0)^2}{2m^*}, \qquad \frac{1}{m^*} = \frac{1}{\hbar^2}\frac{d^2E}{dq^2}\bigg\vert_{q_0} . \tag{8.5}
$$

Expanding (8.2) about the edge gives the effective mass directly from the dispersion function:

$$
m^* = -\frac{\hbar^2}{a^2}\,F'(E_0)\quad(q_0=0), \qquad m^* = +\frac{\hbar^2}{a^2}\,F'(E_0)\quad(q_0=\pi/a) . \tag{8.6}
$$

**Symbols**

- $v_g$: group velocity of a Bloch wave packet, m/s; zero at band edges.
- $m^*$: effective mass, kg; positive at a band minimum, negative at a band maximum.
- $F'(E_0)$: derivative of $F$ at the band edge, $\text{J}^{-1}$.

Near a band minimum, an electron in the periodic potential responds to slowly varying additional forces as a free particle of mass $m^*$. All the periodic scattering has been absorbed into one number. This is the justification for the effective-mass equation (1.3) used throughout this module: the "electron of mass $0.067\,m_e$" in GaAs is a Bloch wave packet at the bottom of the conduction band of the three-dimensional crystal. A negative $m^*$ at a band top is the origin of holes ([Module 11](../11-identical-particles/README.md), [Module 25](../25-many-body/README.md)). The relation to effective-medium theory is close but not exact: Backus averaging also replaces a fine periodic stack by a homogeneous medium for long waves, but the acoustic pass band starts at $\omega=0$ with linear dispersion, whereas the lowest quantum band starts at a finite energy $E_0>V_{\min}$ with quadratic dispersion.

### 8.4 Finite stacks and the tight-binding limit

A real superlattice or Bragg mirror has $N$ periods. For a unimodular matrix, $M^N=M\,U_{N-1}(F)-\mathbb 1\,U_{N-2}(F)$ with $U_{N-1}(\cos\theta)=\sin N\theta/\sin\theta$ (Chebyshev polynomials of the second kind), which gives for a stack between identical leads

$$
\frac{1}{T_N} = 1+\left(\frac{1}{T_1}-1\right)\frac{\sin^2Nqa}{\sin^2qa} . \tag{8.7}
$$

**Symbols**

- $T_1,\ T_N$: transmission of one period and of $N$ periods, dimensionless.

Inside a band $T_N$ oscillates, reaching 1 at the $N-1$ energies where $\sin Nqa=0$. Inside a gap $q$ is complex and $T_N\sim e^{-2N\lvert\mathrm{Im}\,q\rvert a}$.

When the barriers are thick, each well keeps its own level $E_0$ and couples to its neighbours through a small tunnelling amplitude $t_h$. Bloch's theorem applied to the chain of localised states gives

$$
E(q) = E_0-2t_h\cos qa, \qquad m^* = \frac{\hbar^2}{2t_ha^2} . \tag{8.8}
$$

**Symbols**

- $t_h$: hopping (tunnelling) amplitude between adjacent wells, J; half the double-well splitting of Section 7, $t_h=\Delta E/2$.

The band width is $4t_h$, twice the splitting of two wells: $N$ coupled wells turn one level into $N$, spread over $4t_h$, exactly as $N$ coupled pendulums turn one frequency into a pass band. Bands are broadened atomic (or single-well) levels in this limit, and broken free-particle parabolas in the weak-potential limit; (8.2) interpolates between them.

## 9. Numerical methods

**Finite-difference diagonalisation.** On a grid $x_j=x_0+jh$ with $\psi_0=\psi_N=0$, the three-point Laplacian turns (1.1) into a symmetric tridiagonal eigenvalue problem,

$$
-\frac{\hbar^2}{2m}\,\frac{\psi_{j+1}-2\psi_j+\psi_{j-1}}{h^2}+V_j\psi_j = E\,\psi_j . \tag{9.1}
$$

**Symbols**

- $h$: grid spacing, m. $\psi_j,V_j$: values at $x_j$. $N$: number of grid intervals.

The lowest few eigenpairs cost $O(N)$ operations. The method's error is its numerical dispersion, familiar from finite-difference wave modelling: a discrete plane wave has $E=(2\hbar^2/mh^2)\sin^2(kh/2)$ instead of $\hbar^2k^2/2m$. For the infinite well the discrete problem is solved exactly by sampled sines:

$$
E_n^{\rm FD} = \frac{2\hbar^2}{mh^2}\sin^2\frac{n\pi h}{2L} = E_n\left[1-\frac{1}{12}\left(\frac{n\pi h}{L}\right)^2+\dots\right] . \tag{9.2}
$$

**Symbols**

- $E_n^{\rm FD}$: $n$-th eigenvalue of the discrete problem (9.1) for the infinite well of width $L=Nh$, J; $E_n$ is the exact value (3.1).

Errors are second order in $h$ and grow with $n$ as the number of points per wavelength falls. Two practical points: the box must extend several penetration depths $1/\kappa$ beyond the turning points of the highest state wanted, and a discontinuity in $V$ should fall midway between grid points; at an arbitrary position it degrades the convergence towards first order.

**Shooting.** Alternatively treat (1.1) as an initial-value problem. Start deep in the left forbidden region with the decaying solution, integrate to the right at a trial $E$, and adjust $E$ until the solution also decays on the right. Theorem (c) makes this robust: the number of nodes of the shot solution equals the number of eigenvalues below the trial energy, so bisection on the node count brackets the $n$-th level without any risk of skipping one. Because the growing exponential contaminates any solution integrated into a forbidden region, the final refinement integrates inward from both sides and matches $\psi'/\psi$ at an interior point.

**Numerov's method** is the integrator of choice for equations of the form $\psi''=-f(x)\psi$ with no first-derivative term. Combining the Taylor expansions of $\psi_{j\pm1}$ and using the equation itself to express $\psi''''=-(f\psi)''$ by a second difference gives

$$
\left(1+\frac{h^2f_{j+1}}{12}\right)\psi_{j+1} = 2\left(1-\frac{5h^2f_j}{12}\right)\psi_j-\left(1+\frac{h^2f_{j-1}}{12}\right)\psi_{j-1}+O(h^6), \qquad f=\frac{2m\,(E-V)}{\hbar^2} . \tag{9.3}
$$

**Symbols**

- $f(x)$: the local $k^2$ (negative in forbidden regions), $\text{m}^{-2}$; $f_j=f(x_j)$.

The global error is $O(h^4)$ for the cost of a three-term recurrence, provided $V$ is smooth.

**Transfer matrices** are exact for piecewise-constant potentials and second-order accurate in the slab width for smooth ones. They are the natural tool for scattering states and, through (5.4) and (8.2), also give bound states and bands. Where forbidden regions are thick, use (5.6) instead of matrix products.

## Worked examples

The numbers below are reproduced by the scripts in `code/` (or by a cited problem).

### Example 1. Why a scanning tunnelling microscope sees atoms

A tungsten tip is held a distance $s\approx0.5$ nm above a metal surface, with a bias of 0.1 V. Electrons at the Fermi level face a vacuum barrier whose height is about the work function, $\varphi\approx4.5$ eV, and whose width is $s$. Since $eV_{\rm bias}\ll\varphi$ the barrier is nearly rectangular, and by (4.6) the current varies as

$$
I(s)\propto e^{-2\kappa s}, \qquad \kappa = \frac{\sqrt{2m_e\varphi}}{\hbar} = 10.9\ \text{nm}^{-1} = 1.09\ \text{Å}^{-1} .
$$

**Symbols**

- $s$: tip–sample gap, m. $\varphi$: work function (barrier height above the Fermi level), J. $I$: tunnelling current, A. $m_e$: electron mass.

The probability density decays with length $1/2\kappa = 0.46$ Å. Moving the tip by 1 Å changes the current by $e^{2\kappa\cdot1\text{Å}}=8.8$; by 1 pm, 2.2 %. A feedback loop that holds the current constant to 2 % therefore holds the gap constant to 0.9 pm, far below the 0.1–1 Å corrugation of a surface. The same exponential gives the lateral resolution: an atom of the tip sitting one atomic layer (2.5 Å) behind the apex atom contributes $e^{-2\kappa\cdot2.5\text{Å}}=0.4$ % of the current, so the image is formed by essentially one atom. No lens is involved; the resolution comes from the evanescent decay length.

### Example 2. Levels of a GaAs quantum well and a thermal-infrared detector

An 8 nm layer of GaAs between Al$_{0.3}$Ga$_{0.7}$As barriers confines conduction electrons ($m^*=0.067\,m_e$) in a well of depth $V_0=0.23$ eV. With $\hbar^2/2m^* = 0.5687\ \text{eV nm}^2$,

$$
z_0 = \frac a2\sqrt{\frac{2m^*V_0}{\hbar^2}} = 4\ \text{nm}\times\sqrt{\frac{0.23}{0.5687}}\ \text{nm}^{-1} = 2.544 ,
$$

so $N=1+\lfloor2z_0/\pi\rfloor=2$ bound states. Solving (3.3) numerically gives $z_1=1.116$ (even) and $z_2=2.141$ (odd), i.e.

$$
E_n = \frac{\hbar^2}{2m^*}\left(\frac{2z_n}{a}\right)^2:\qquad E_1 = 44.3\ \text{meV},\quad E_2 = 162.9\ \text{meV}.
$$

The infinite-well formula (3.1) would give 87.7 and 350.8 meV, the second above the barrier: it is wrong by a factor of two here because $z_0$ is not large. The ground state decays into the barriers with $1/\kappa=1.75$ nm and has 5.9 % of its probability there.

The transition $E_2-E_1=118.6$ meV corresponds to a photon wavelength $hc/\Delta E = 10.5\ \mu$m, in the middle of the 8–14 $\mu$m atmospheric window. Choosing the layer thickness chooses the wavelength. This is the operating principle of the quantum-well infrared photodetector, and the Thermal Infrared Sensor on Landsat 8 uses arrays of GaAs/AlGaAs quantum wells of this kind for its bands near 11 and 12 $\mu$m. (With the heavier barrier mass, $0.092\,m_e$, and the matching conditions of (1.3), the levels shift to 40.9 and 156.7 meV; Problem 12.)

### Example 3. The half-life of uranium-238

$^{238}$U decays to $^{234}$Th by emitting an alpha particle with decay energy $Q=4.270$ MeV. Gamow's model (1928; independently Gurney and Condon): the alpha particle is pre-formed inside the nucleus, where the strong force holds it in a well of radius $R$; outside, it feels only the Coulomb repulsion $V(r)=2Z_de^2/4\pi\varepsilon_0r$. For zero angular momentum, $u(r)=r\psi(r)$ obeys the 1D equation (1.1) on $r>0$ with the reduced mass ([Module 06](../06-central-potentials-hydrogen/README.md)), so (4.7) applies between $R$ and the outer turning point $b$:

$$
2G = \frac2\hbar\int_R^b\sqrt{2\mu\left(\frac{2Z_de^2}{4\pi\varepsilon_0r}-Q\right)}\,dr
  = \frac{2b}{\hbar}\sqrt{2\mu Q}\,\Bigl[\arccos\sqrt{x}-\sqrt{x(1-x)}\Bigr], \qquad b=\frac{2Z_de^2}{4\pi\varepsilon_0Q},\quad x=\frac Rb . \tag{W3.1}
$$

**Symbols**

| Symbol | Meaning | Value for $^{238}$U |
|---|---|---|
| $Q$ | decay energy: kinetic energy of relative motion at infinity | 4.270 MeV |
| $Z_d$ | proton number of the daughter | 90 |
| $\mu$ | reduced mass of alpha and daughter | $\mu c^2=3665$ MeV |
| $R$ | channel radius, $r_0(A_d^{1/3}+4^{1/3})$ with daughter mass number $A_d=234$ and radius parameter $r_0$ | 9.11 fm for $r_0=1.176$ fm |
| $b$ | outer turning point, where $V(b)=Q$ | 60.7 fm |
| $e^2/4\pi\varepsilon_0$ | Coulomb constant | 1.440 MeV fm |

The integral is elementary with the substitution $r=b\cos^2\vartheta$ ($\vartheta$ is only an integration variable). The barrier is 28.5 MeV high at $R$ and 52 fm thick. The result is sensitive to $R$: $d(2G)/dR=-(2/\hbar)\sqrt{2\mu(V(R)-Q)}=-4.3\ \text{fm}^{-1}$, so a 0.1 fm change in $R$ changes the half-life by 50 %. Numerically $2G=88.8$, so the probability of transmission per encounter is $e^{-2G}=2.7\times10^{-39}$. Inside, take the speed to be $v=\sqrt{2Q/\mu}=1.45\times10^7$ m/s (a convention: the well depth is unknown, and only the prefactor is affected), so that the alpha particle strikes the barrier $\nu_a=v/2R=7.9\times10^{20}$ times per second. By the argument below (6.3) the decay rate is $\nu_ae^{-2G}$:

$$
T_{1/2} = \frac{\ln2}{\nu_a\,e^{-2G}} = 3.2\times10^{17}\ \text{s} = 1.0\times10^{10}\ \text{yr},
$$

against the measured half-life $T_{1/2}=4.47\times10^9$ yr. The radius parameter $r_0=1.176$ fm was not tuned to uranium: it is the single value that best fits 23 even–even nuclei from $^{212}$Po (0.29 $\mu$s) to $^{144}$Nd ($2.3\times10^{15}$ yr), which the model then reproduces with an rms error of a factor 2.2 over 29 decades (script `04`).

Expanding the bracket for $x\ll1$, $\arccos\sqrt x-\sqrt{x(1-x)}\approx\pi/2-2\sqrt x$, gives the Geiger–Nuttall law, found empirically in 1911:

$$
\log_{10}T_{1/2} \approx 1.70\,\frac{Z_d}{\sqrt{Q/\text{MeV}}} - C(Z_d,R), \qquad 1.70 = \frac{2\pi\alpha\sqrt{2\mu c^2/\text{MeV}}}{\ln10} , \tag{W3.2}
$$

**Symbols**

- $\alpha\approx1/137.036$: fine-structure constant. $C$: a term that depends on $Z_d$ and $R$, and on $Q$ only through $\ln\nu_a$.

The steepness matters: $d\log_{10}T_{1/2}/dQ=-8.5$ per MeV for $^{238}$U. Had $Q$ been 10 % larger, the half-life would have been about 2 Myr, and no primordial uranium would remain.

### Example 4. A resonant tunnelling structure

Two 5 nm Al$_{0.3}$Ga$_{0.7}$As barriers ($V_0=0.23$ eV) enclose a 5 nm GaAs well ($m^*=0.067\,m_e$ throughout). The isolated well has its ground level at 80.2 meV by (3.3). The transfer-matrix calculation gives a transmission resonance at $E_r=80.1$ meV with $T=1$, where a single barrier has $T_1=2.1\times10^{-2}$ and two incoherent barriers would give $T_1^2=4.5\times10^{-4}$.

For the width, (6.3) needs the attempt frequency. At $E_r$: $k=0.375\ \text{nm}^{-1}$, $v=\hbar k/m^*=6.5\times10^5$ m/s, $\kappa=0.513\ \text{nm}^{-1}$, $w_{\rm eff}=w+2/\kappa=8.9$ nm, so $\nu_a=v/2w_{\rm eff}=3.6\times10^{13}\ \text{s}^{-1}$ and

$$
\Gamma = \hbar\nu_a(T_1+T_2) = 1.02\ \text{meV}, \qquad \tau=\frac\hbar\Gamma = 0.65\ \text{ps} .
$$

The numerical full width is 1.03 meV ($\tau=0.64$ ps); the 1 % difference is the $O(T_1)$ error of (6.3). Under bias, current flows when the resonance is aligned with occupied states in the emitter and collapses when it is pulled below the emitter band edge, giving a region of negative differential resistance. The intrinsic response time is $\tau$: about $1/2\pi\tau=0.25$ THz for this structure, and correspondingly higher for the 1–2 nm barriers used in terahertz oscillators.

### Example 5. Field emission and flash memory

A field $F$ applied to a metal surface turns the vacuum step into a triangular barrier, $V(x)=\varphi-eFx$ above the Fermi level, with turning points $0$ and $\varphi/eF$. Equation (4.7) gives

$$
2G = \frac2\hbar\int_0^{\varphi/eF}\sqrt{2m(\varphi-eFx)}\,dx = \frac{4\sqrt{2m}}{3\hbar e}\,\frac{\varphi^{3/2}}{F} = \frac{b_{\rm FN}\,\varphi^{3/2}}{F}, \qquad b_{\rm FN} = 6.83\ \text{eV}^{-3/2}\,\text{V nm}^{-1}\ \ (m=m_e) . \tag{W5.1}
$$

**Symbols**

- $F$: electric field at the surface, V/m. $\varphi$: barrier height above the Fermi level, J. $b_{\rm FN}$: the second Fowler–Nordheim constant.

For tungsten ($\varphi=4.5$ eV) at $F=5$ V/nm, $2G=13.0$. Summing over the incident electrons gives the Fowler–Nordheim current density $J=(a_{\rm FN}F^2/\varphi)\,e^{-b_{\rm FN}\varphi^{3/2}/F}$ with $a_{\rm FN}=e^3/8\pi h=1.54\times10^{-6}\ \text{A eV V}^{-2}$: $1.9\times10^{7}\ \text{A m}^{-2}$ at 5 V/nm and $1.1\times10^{3}\ \text{A m}^{-2}$ at 3 V/nm. A plot of $\ln(J/F^2)$ against $1/F$ is a straight line whose slope measures $\varphi$. Script `01` confirms the exponent against an exact staircase calculation to about 1 %.

A flash memory cell stores charge on a floating gate isolated by about 8 nm of SiO$_2$. For electrons in silicon the barrier is $\varphi_B=3.15$ eV and the tunnelling mass in the oxide is about $0.42\,m_e$, so $b_{\rm FN}\to b_{\rm FN}\sqrt{0.42}$ and $b_{\rm FN}\varphi_B^{3/2}=24.7$ V/nm.

- *Writing.* A programming pulse sets $F\approx1$ V/nm (10 MV/cm): $2G=24.7$, $J\sim20\ \text{A m}^{-2}$. The stored charge is of order $10^{-2}\ \text{C m}^{-2}$ (oxide capacitance $4\times10^{-3}\ \text{F m}^{-2}$ times a few volts), so writing takes about a millisecond or less.
- *Holding.* With the stored charge alone the field is about 0.25 V/nm; the voltage across the oxide (2 V) is less than $\varphi_B$, so the barrier is a trapezoid across the full 8 nm and (4.7) gives $2G=77$, $J\sim10^{-23}\ \text{A m}^{-2}$. Ideal tunnelling would take far longer than the age of the universe to discharge the gate.
- *Scaling limit.* The same calculation for a 4 nm oxide gives $2G=43$ and a leakage of $10^{-8}\ \text{A m}^{-2}$, which removes a tenth of the charge in about a day. Halving the oxide costs almost fifteen orders of magnitude in retention. Practical tunnel oxides stay near 7–8 nm because defects created by repeated writing open two-step paths through the oxide, each step a much thinner barrier.

A change of a factor of four in field moves the current by 24 orders of magnitude: that ratio between write and hold is what makes the device a memory.

## Applications

**Scanning tunnelling microscopy.** Binnig, Rohrer, Gerber and Weibel demonstrated tunnelling through a controllable vacuum gap and the first STM images of surfaces in 1982, and resolved the $7\times7$ reconstruction of Si(111) atom by atom in 1983 (Nobel Prize 1986). The same exponential transducer, a tunnelling tip a nanometre from a proof mass, was developed in the early 1990s as a displacement sensor for micromachined accelerometers (Kenny and co-workers).

**Alpha decay, radiogenic heat and geochronology.** Tunnelling sets the clocks and the heat budget of the solid Earth. The half-lives of $^{238}$U (4.47 Gyr) and $^{232}$Th (14.0 Gyr) are comparable to the age of the Earth (4.54 Gyr) because their $Q$-values happen to give $2G\approx89$–$90$; that is why they survive, and why they are still decaying fast enough to matter. About 85 % of the energy released along each decay chain is alpha-particle $Q$-value. Alpha decays alone supply 87 $\mu$W per kg of $^{238}$U in secular equilibrium (the accepted total with betas and gammas is about 95) and 24 $\mu$W per kg of $^{232}$Th (total about 26). For a silicate Earth of $4.0\times10^{24}$ kg with about 20 ppb U and 80 ppb Th (McDonough and Sun 1995), each element contributes about 8 TW; with $^{40}$K, which decays by the weak interaction and not by tunnelling, radiogenic power is about 20 TW of the $47\pm2$ TW surface heat flow (Davies and Davies 2010). Geoneutrino detectors measure the U and Th part directly: KamLAND's 2011 analysis, combined with Borexino data, gave $20.0^{+8.8}_{-8.6}$ TW, and its 2022 update favours models with 10–20 TW over those near 30 TW.

The same decays are the U–Pb and Th–Pb chronometers; the alpha particles themselves, retained as $^4$He, are the (U–Th)/He thermochronometer; intermediate daughters such as $^{234}$U (245 kyr) and $^{230}$Th (75 kyr) date carbonates over the late Quaternary; and $^{147}$Sm, an alpha emitter with $Q=2.3$ MeV and $T_{1/2}=1.06\times10^{11}$ yr, is the parent of the Sm–Nd system. Each timescale is the Geiger–Nuttall law evaluated at a different $Q$. The constancy of these decay rates under geological conditions follows from the scales in Example 3: the barrier is tens of MeV high and tens of femtometres wide, and pressures and temperatures in the Earth perturb the electronic environment at the eV level (Problem 11).

**Field emission.** Fowler and Nordheim's 1928 theory was an early success of wave mechanics in solids. Cold field-emission tips are the brightest electron sources, standard in high-resolution electron microscopes.

**Semiconductor heterostructures.** Dingle, Wiegmann and Henry (1974) observed the quantised levels of GaAs quantum wells optically. Quantum wells are the active regions of most semiconductor lasers and of infrared detectors (Example 2), and the quantum cascade laser (Faist et al. 1994) is built from the intersubband transitions and resonant tunnelling of Sections 3 and 6. Tsu and Esaki (1973) predicted, and Chang, Esaki and Tsu (1974) observed, resonant tunnelling through a double barrier; Sollner et al. (1983) showed the response extends to terahertz frequencies. Room-temperature resonant-tunnelling-diode oscillators had reached fundamental frequencies close to 2 THz by the time of the 2021 review by Asada and Suzuki. Esaki's tunnel diode (1958) was the first tunnelling device, and semiconductor superlattices with engineered minibands (Section 8) were proposed by Esaki and Tsu in 1970.

**Flash memory.** Every solid-state drive stores its bits by Fowler–Nordheim tunnelling (Example 5), in descendants of the floating-gate cell of Kahng and Sze (1967). Most three-dimensional NAND made since the mid-2010s holds the charge in traps in a silicon-nitride layer instead of on a conducting gate, but it is written and erased through the tunnel oxide in the same way. The same physics, direct tunnelling through gate oxides below about 2 nm, forced the replacement of SiO$_2$ by thicker high-permittivity dielectrics in logic transistors in the late 2000s.

**Ammonia inversion.** In NH$_3$ the nitrogen atom sits 0.38 Å above the plane of the hydrogens and can tunnel through the plane, across a barrier of about 2020 cm$^{-1}$ (0.25 eV). The ground vibrational level is split by $\Delta E/hc=0.79\ \text{cm}^{-1}$: the inversion transition near 24 GHz, on which Gordon, Zeiger and Townes built the first maser in 1954. A molecule prepared with the nitrogen on one side inverts every $\pi\hbar/\Delta E=21$ ps. In ND$_3$ the splitting is $0.053\ \text{cm}^{-1}$: raising the reduced mass by a factor 1.7 lowers the tunnelling rate fifteen-fold. A quartic double-well model with no fitted parameter gives 1.4 and 0.09 $\text{cm}^{-1}$ (script `02`), right in ratio and within a factor of two in magnitude.

## Computational lab

Run each script from the repository root, e.g. `.venv/bin/python modules/03-one-dimensional-systems/code/01_transfer_matrix_tunnelling.py`. Each asserts its results against closed forms.

**`01_transfer_matrix_tunnelling.py`** implements (5.1)–(5.3) for an arbitrary stack with optional layer-dependent mass. It checks the step and rectangular barrier against (4.2)–(4.5); shows that a staircase approximation to the smooth barrier $V_0/\cosh^2(x/w)$ converges to the exact transmission as the inverse square of the number of slabs; verifies (6.1) and (6.3) on the double barrier of Example 4; recovers the Fowler–Nordheim exponent (W5.1) from a 4000-slab triangular barrier; and computes the retarded Green's function of the rectangular barrier by inverting the finite-difference Hamiltonian (9.1) with exact outgoing-wave boundaries, confirming the free-particle form, the transmission amplitude through (5.9) and the Dyson result for a delta barrier.

![Transmission of a rectangular barrier](figures/barrier_transmission.png)

*Left: transmission of a 1 eV, 1 nm barrier for an electron. The classical result is a step; the quantum result tunnels below $V_0$ and has reflection minima at $k_2a=n\pi$ (grey lines) above it. Right: the tunnelling regime on a log scale. The opaque-barrier formula (4.6) is accurate until $E$ approaches $V_0$; the bare exponential misses the prefactor.*

![Resonant tunnelling through a double barrier](figures/double_barrier_resonance.png)

*Left: transmission of the double barrier of Example 4. On resonance it reaches 1, two thousand times the incoherent estimate $T_1^2$; away from resonance it falls below $T_1^2$. Right: $\lvert\psi\rvert^2$ for unit incident amplitude. On resonance the density in the well is about $4/T_1\approx190$ times the incident density.*

Try: make the barriers unequal and confirm (6.2); switch on the mass discontinuity (`m_layers`); add a third barrier and watch the resonance split into a doublet (two coupled wells, Section 7).

**`02_bound_states_numerics.py`** builds the tridiagonal Hamiltonian (9.1) and a Numerov shooter (9.3) with node counting. It verifies (9.2) to rounding error, reproduces the levels of Example 2, confirms the node theorem on every computed state, and demonstrates $h^2$ against $h^4$ convergence on the Pöschl–Teller well $-V_0/\cosh^2(x/w)$, whose levels are known exactly.

![Bound states of a finite quantum well](figures/finite_well_states.png)

*The two bound states of the 8 nm GaAs well of Example 2, drawn at their energies, with tails in the barriers.*

![Convergence of finite differences and Numerov](figures/convergence_fd_numerov.png)

*Level errors against grid spacing. Numerov gains two orders of accuracy for the same three-point stencil.*

![Ammonia inversion model](figures/ammonia_double_well.png)

*Left: quartic model of the NH$_3$ inversion potential with its two lowest doublets (even states blue, odd orange). The splitting of the lower doublet is invisible on this scale; that of the upper one, nearer the barrier top, is not. Right: computed and measured ground-state splittings for NH$_3$ and ND$_3$.*

Try: replace the square well by a triangular one (an inversion layer) and compare with the zeros of the Airy function; lower the ammonia barrier and plot $\ln\Delta E$ against $\sqrt{V_b}$.

**`03_kronig_penney_bands.py`** computes the minibands of a 5 nm/2 nm GaAs/AlGaAs superlattice from (8.2)–(8.3), checks them against a finite-difference Hamiltonian with Bloch boundary conditions, takes the Dirac-comb limit (8.4), compares effective masses from (8.6) with the curvature of $E(q)$, and verifies (8.7) and the tight-binding relation between band width and double-well splitting.

![Kronig-Penney bands and stop bands](figures/kronig_penney_bands.png)

*Left: the function $F(E)$; bands (shaded) are where $\lvert F\rvert\le1$. Centre: $E(q)$ in the first Brillouin zone with the folded free-particle parabola. The lowest miniband is 70 meV wide; its effective mass is $1.11\,m^*$ at the bottom and $-0.30\,m^*$ at the top. Right: transmission of 2, 5 and 20 periods. The gaps of the infinite lattice appear as stop bands whose depth grows exponentially with $N$, and each band contains $N-1$ unit-transmission peaks.*

Try: introduce a single wider well in the middle of a 20-period stack and find the defect state that appears in the gap (a transmission spike: the principle of a cavity in a Bragg mirror); randomise the layer thicknesses (Problem 13).

**`04_gamow_alpha_decay.py`** evaluates (W3.1) for 23 even–even alpha emitters, checks the closed form against quadrature, fits the single radius parameter $r_0$, and tests the Geiger–Nuttall slope (W3.2).

![Gamow half-lives against measurement](figures/gamow_half_lives.png)

*Left: computed against measured half-lives over 29 decades, with one fitted parameter. Centre: Geiger–Nuttall lines for each element. Right: residuals against neutron number. The outlier is $^{210}$Po, whose 126 neutrons form a closed shell; the model has no nuclear structure in it and overestimates that decay rate twenty-fold.*

Try: add an angular-momentum barrier $\hbar^2\ell(\ell+1)/2\mu r^2$ and estimate the hindrance for $\ell=2$; replace the sharp radius by a smooth nuclear potential.

## Common pitfalls

- **"The particle borrows energy to get over the barrier."** No energy is borrowed, and no time–energy uncertainty argument is needed or valid. A stationary state has one energy $E$ everywhere; the wavefunction is simply non-zero in the forbidden region, where a position measurement can find the particle (at the cost of disturbing its energy).
- **Reading $\lvert t\rvert^2$ as the transmission probability.** It is $T=(k_R/k_L)\lvert t\rvert^2$ when the two sides differ. For a step, $t=2k_1/(k_1+k_2)$ exceeds 1 when $k_2<k_1$.
- **Amplitude against probability.** A decay rate or current goes as $e^{-2G}$; a level splitting or hopping amplitude goes as $e^{-G}$.
- **Trusting the prefactor of the Gamow formula.** The exponent is robust; the prefactor depends on the shape of the barrier near the turning points and on the attempt frequency. With $2G\approx90$, a 1 % error in the exponent is a factor of 2.5 in the rate. Expansions such as (W3.2) explain trends and should not be used for absolute rates.
- **Carrying over 1D theorems.** Non-degeneracy, the node count and the guaranteed bound state are one-dimensional results; all three fail in 3D. (The guaranteed bound state survives in 2D, with a binding energy exponentially small in the well strength; the other two do not.)
- **Crystal momentum is not momentum.** A Bloch state is not a momentum eigenstate; $\hbar q$ is conserved only modulo $2\pi\hbar/a$, and the velocity is $\hbar^{-1}dE/dq$, not $\hbar q/m$.
- **Tunnelling is neither instantaneous nor superluminal.** The saturation of the group delay with barrier thickness (the Hartman effect) does not permit signalling faster than a free particle; the transmitted packet is an exponentially small, reshaped front part of the incident one.
- **Seismological sign habits.** Reflection coefficients here are for $\psi$, with $e^{-iEt/\hbar}$ time dependence. Compare with pressure, not displacement, coefficients, and conjugate when importing formulas written for $e^{+i\omega t}$.

## Summary

| Equation | Meaning |
|---|---|
| $-\frac{\hbar^2}{2m}\psi''+V\psi=E\psi$ (1.1) | stationary states; same ODE as a monochromatic wave in a layered medium |
| $\psi,\ \psi'/m$ continuous; $\Delta\psi'=(2mg/\hbar^2)\psi$ at a delta (1.2) | matching conditions |
| $z\tan z=\sqrt{z_0^2-z^2}$, $-z\cot z=\sqrt{z_0^2-z^2}$ (3.3) | finite well; $1+\lfloor2z_0/\pi\rfloor$ bound states |
| $T=[1+V_0^2\sinh^2\kappa a/4E(V_0-E)]^{-1}$ (4.4) | rectangular barrier; frustrated total reflection |
| $T\approx e^{-2\int\kappa\,dx}$ (4.7) | Gamow factor for a smooth barrier |
| $P_j$ of (5.1); $P=\prod P_j$, $\det P=1$ | layer propagator (Thomson–Haskell) |
| $t=2iq_L/\mathcal D$; $\mathcal D(E)=0$ (5.3), (5.4) | amplitudes from the propagator; bound states as poles |
| $t_{12}=t_2t_1/(1-r_1'r_2)$ (5.6) | composition of scatterers (Kennett's rule) |
| $G=(2m/\hbar^2)\,\psi_L(x_<)\psi_R(x_>)/W$; $t=i\hbar v\,G^R(D,0;E)$ (5.8), (5.9) | Green's function from two solutions; poles are bound states, second-sheet poles are resonances |
| $T=T_1T_2/\lvert1-\sqrt{R_1R_2}e^{i\phi}\rvert^2$ (6.1) | double barrier as a Fabry–Pérot cavity |
| $\Gamma=\hbar\nu_a(T_1+T_2)$, $\tau=\hbar/\Gamma$ (6.3) | resonance width and lifetime |
| $\Delta E\approx4\lvert E_0\rvert e^{-\kappa_0d}$ (7.1) | tunnelling splitting; oscillation period $2\pi\hbar/\Delta E$ |
| $\psi_q(x+a)=e^{iqa}\psi_q(x)$; $\cos qa=\tfrac12\operatorname{Tr}M$ (8.1), (8.2) | Bloch's theorem; bands where $\lvert\tfrac12\operatorname{Tr}M\rvert\le1$ |
| $v_g=\hbar^{-1}dE/dq$, $1/m^*=\hbar^{-2}d^2E/dq^2$ (8.5) | group velocity and effective mass |
| $E(q)=E_0-2t_h\cos qa$ (8.8) | tight-binding band of width $4t_h$ |
| $2G=(2b/\hbar)\sqrt{2\mu Q}\,[\arccos\sqrt x-\sqrt{x(1-x)}]$ (W3.1) | Coulomb-barrier exponent for alpha decay |
| $2G=b_{\rm FN}\varphi^{3/2}/F$ (W5.1) | Fowler–Nordheim exponent for field emission |

## Further reading

**Textbooks**

- D. J. Griffiths and D. F. Schroeter, *Introduction to Quantum Mechanics*, 3rd ed. (Cambridge, 2018), chapter 2 (wells, delta potential, scattering) and section 5.3 (Bloch's theorem, Dirac comb).
- L. D. Landau and E. M. Lifshitz, *Quantum Mechanics: Non-Relativistic Theory*, 3rd ed., §21–§25: one-dimensional motion, the potential well, the transmission coefficient (including the $\cosh^{-2}$ barrier of script `01`).
- C. Cohen-Tannoudji, B. Diu and F. Laloë, *Quantum Mechanics*, vol. 1, complement H$_{\rm I}$ (square potentials) and complements M$_{\rm III}$–O$_{\rm III}$ (bound states, scattering states and periodic structures in one dimension).
- E. Merzbacher, *Quantum Mechanics*, 3rd ed. (Wiley, 1998), chapter 6, for transfer and S-matrices.
- N. W. Ashcroft and N. D. Mermin, *Solid State Physics* (1976), chapter 8 and its problem 1 (periodic potentials via transmission and reflection amplitudes).
- J. H. Davies, *The Physics of Low-Dimensional Semiconductors* (Cambridge, 1998), chapters 4 and 5.
- P. Markoš and C. M. Soukoulis, *Wave Propagation: From Electrons to Photonic Crystals and Left-Handed Materials* (Princeton, 2008): transfer matrices for electrons and classical waves side by side.
- B. L. N. Kennett, *Seismic Wave Propagation in Stratified Media* (Cambridge, 1983), for the seismological side of Section 5.
- E. N. Economou, *Green's Functions in Quantum Physics*, 3rd ed. (Springer, 2006), for Section 5.4 and its extensions.

**Papers**

- G. Gamow, "Zur Quantentheorie des Atomkernes", *Z. Phys.* **51**, 204 (1928); R. W. Gurney and E. U. Condon, "Wave mechanics and radioactive disintegration", *Nature* **122**, 439 (1928).
- H. Geiger and J. M. Nuttall, *Phil. Mag.* **22**, 613 (1911).
- R. H. Fowler and L. Nordheim, "Electron emission in intense electric fields", *Proc. R. Soc. Lond. A* **119**, 173 (1928).
- R. de L. Kronig and W. G. Penney, "Quantum mechanics of electrons in crystal lattices", *Proc. R. Soc. Lond. A* **130**, 499 (1931).
- W. T. Thomson, *J. Appl. Phys.* **21**, 89 (1950); N. A. Haskell, *Bull. Seismol. Soc. Am.* **43**, 17 (1953).
- D. J. BenDaniel and C. B. Duke, *Phys. Rev.* **152**, 683 (1966).
- R. Tsu and L. Esaki, "Tunneling in a finite superlattice", *Appl. Phys. Lett.* **22**, 562 (1973); L. L. Chang, L. Esaki and R. Tsu, *Appl. Phys. Lett.* **24**, 593 (1974).
- G. Binnig, H. Rohrer, Ch. Gerber and E. Weibel, "Surface studies by scanning tunneling microscopy", *Phys. Rev. Lett.* **49**, 57 (1982).
- J. Tersoff and D. R. Hamann, "Theory of the scanning tunneling microscope", *Phys. Rev. B* **31**, 805 (1985).
- D. J. Griffiths and C. A. Steinke, "Waves in locally periodic media", *Am. J. Phys.* **69**, 137 (2001): equation (8.7) and its uses across wave physics.
- A. Gando et al. (KamLAND), "Partial radiogenic heat model for Earth revealed by geoneutrino measurements", *Nature Geosci.* **4**, 647 (2011).
- S. Abe et al. (KamLAND), "Abundances of uranium and thorium elements in Earth estimated by geoneutrino spectroscopy", *Geophys. Res. Lett.* **49**, e2022GL099566 (2022), arXiv:2205.14934.
- J. H. Davies and D. R. Davies, *Solid Earth* **1**, 5 (2010): the surface heat flow.
- W. F. McDonough and S.-s. Sun, "The composition of the Earth", *Chem. Geol.* **120**, 223 (1995): the U and Th abundances used in Applications.
