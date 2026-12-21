# Module 01: Origins and the Schrödinger equation

## Overview

Between 1900 and 1927 a short list of experiments showed that light delivers energy and momentum in lumps and that electrons diffract. This module goes through those experiments with their numbers, then builds the equation that replaced Newtonian mechanics. A geophysicist can do the construction unaided: take the dispersion relation that the experiments dictate, $\hbar\omega = \hbar^2k^2/2m + V$, and write down the linear wave equation that has it. The result is the Schrödinger equation.

Two things about that equation deserve attention from someone who already knows waves. First, it is not the acoustic wave equation with different constants. It is first order in time, its solutions are necessarily complex, and it is dispersive even in empty space. Second, it is nevertheless an equation you have already solved: it is identical, term for term, to the narrow-angle parabolic wave equation of seismic migration and ocean acoustics, with time playing the role of the propagation coordinate. Split-step Fourier propagation of a wavefunction and phase-shift-plus-thin-lens downward continuation are the same algorithm.

What has no counterpart in classical wave physics is the meaning of the field. A detector never registers a fraction of an electron; $\lvert\psi\rvert^2$ gives the probability density for where the whole particle is found. The module sets up that rule, the conservation law that makes it consistent, and the tools used for the rest of the course: the propagator, the momentum representation, Ehrenfest's theorem, and the exactly solvable Gaussian wave packet.

**Prerequisites.** [Module 00](../00-orientation/README.md) (Dirac notation is used only in passing here).

**Learning objectives.** After this module you will be able to

- state what blackbody radiation, the photoelectric effect, Compton scattering, atomic spectra and electron diffraction each established, and reproduce the numbers;
- compute de Broglie wavelengths, relativistically where needed, and decide when a system will show wave behaviour;
- obtain the Schrödinger equation from its dispersion relation, and explain why it must be complex and first order in time;
- translate narrow-angle parabolic-equation results (Gaussian beams, split-step migration, trapped modes) into statements about a quantum particle, and say where the translation stops;
- derive the continuity equation and compute probability currents;
- use the free propagator and the momentum representation, including the far-field limit;
- relate the propagator to the retarded Green's function and the resolvent $(E+i\epsilon-\hat H)^{-1}$, and identify the latter with the outgoing Helmholtz Green's function;
- solve the spreading Gaussian packet and estimate spreading times for real systems;
- derive Ehrenfest's theorem and state when it gives classical motion;
- compute the gravitationally induced phase in a matter-wave interferometer.

## Bridge from wave physics

| You know | Here it becomes | Status of the analogy |
|---|---|---|
| Normal-mode counting in a cavity or an elastic body | Planck's mode counting for blackbody radiation | Exact for the counting; the new element is that each mode's energy is quantised in steps of $h\nu$ |
| Dispersion relation $\omega(\mathbf{k})$ determines the wave equation | $\hbar\omega = \hbar^2k^2/2m + V$ determines the Schrödinger equation | Exact |
| Flexural waves on a beam or plate, $\omega\propto k^2$ | Free matter waves, $\omega = \hbar k^2/2m$ | Same dispersion, same $v_g = 2v_p$; but the beam equation has both signs of $\omega$ and a real field |
| Narrow-angle (15°) parabolic equation, $e^{ik_0z}$ carrier removed | Time-dependent Schrödinger equation | Mathematically identical (Section 5) |
| Phase-shift plus thin-lens (split-step Fourier) migration; Tappert's PE; multislice | Split-operator solution of the Schrödinger equation | Same algorithm |
| Gaussian beam, Rayleigh range, Gouy phase | Spreading Gaussian wave packet | Identical formulas |
| Fresnel and Fraunhofer diffraction | Free propagator and its far-field limit | Identical kernels |
| Frequency-domain (Helmholtz) Green's function with the radiation condition | Energy-domain Green's function $(E+i\epsilon-\hat H)^{-1}$ | Identical up to the factor $2m/\hbar^2$ (Section 8); but one pole per mode instead of the pair at $\pm\omega_n$ |
| Energy density and energy flux of a wavefield | Probability density and probability current | Same conservation-law structure; entirely different meaning |
| Ray theory as the high-frequency limit | Classical mechanics as the $\hbar\to0$ limit; Ehrenfest's theorem | Same asymptotics ([Module 07](../07-approximation-methods/README.md)) |

The map fails in three places, and they are where the new physics lives.

1. **The field is not an observable disturbance.** A hydrophone records $p(\mathbf{x},t)$. Nothing records $\psi(\mathbf{x},t)$. Each run of an experiment yields one localised detection, and $\lvert\psi\rvert^2$ is the distribution of those detections over many identically prepared runs.
2. **$\psi$ does not live in physical space once there is more than one particle.** For $N$ particles it is a function on $3N$-dimensional configuration space. No classical wavefield has this property, and it is the origin of entanglement ([Module 13](../13-density-matrices-entanglement/README.md)).
3. **The parabolic equation is an approximation to a second-order equation; the Schrödinger equation is the exact law of non-relativistic quantum mechanics.** It is, though, itself a paraxial approximation of the relativistic Klein–Gordon equation along the time axis (Section 3.3).

## 1. The experiments that forced the theory

### 1.1 Blackbody radiation

A cavity with walls at temperature $T$ fills with electromagnetic radiation whose spectrum depends only on $T$. Computing it is a normal-mode problem. The number of electromagnetic modes per unit volume with frequency between $\nu$ and $\nu+d\nu$ is $8\pi\nu^2\,d\nu/c^3$: the count of wavevectors in a spherical shell, times two polarisations. This is the same Weyl counting that gives the asymptotic density of normal modes of an elastic body. Classical statistical mechanics assigns every harmonic mode a mean energy $k_BT$, which gives the Rayleigh–Jeans law

$$
u_\nu^{\text{RJ}}(\nu,T) = \frac{8\pi\nu^2}{c^3}\,k_BT .
\tag{1.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $u_\nu$ | energy density of radiation per unit frequency | $\text{J m}^{-3}\,\text{Hz}^{-1}$ |
| $\nu$ | frequency, $\omega/2\pi$ | Hz |
| $T$ | absolute temperature | K |
| $k_B$ | Boltzmann constant, $1.380649\times10^{-23}$ | J/K |
| $c$ | speed of light, $299\,792\,458$ | m/s |

Equation (1.1) agrees with experiment at low frequency and is absurd at high frequency: integrated over $\nu$ it gives infinite energy. Applied to the elastic normal modes of a solid, equipartition predicts a temperature-independent heat capacity, which fails at low temperature for the same reason.

Planck (1900) found the formula that fits, and the assumption that produces it: a mode of frequency $\nu$ can hold only the energies $0, h\nu, 2h\nu,\dots$. With Boltzmann weights $e^{-nh\nu/k_BT}$ the mean energy of the mode is a ratio of geometric series:

$$
\langle E\rangle = \frac{\sum_{n=0}^\infty nh\nu\,e^{-nh\nu/k_BT}}{\sum_{n=0}^\infty e^{-nh\nu/k_BT}} = \frac{h\nu}{e^{h\nu/k_BT}-1} .
\tag{1.2}
$$

**Symbols**

- $\langle E\rangle$: mean thermal energy of one mode of frequency $\nu$ (J).
- $h$: Planck constant, $6.62607015\times10^{-34}$ J s (exact in the SI since 2019); $\hbar = h/2\pi$.
- $n$: number of quanta in the mode, a non-negative integer (dimensionless).

This tends to $k_BT$ for $h\nu\ll k_BT$ and to $h\nu\,e^{-h\nu/k_BT}$ for $h\nu\gg k_BT$. Modes whose quantum is large compared with $k_BT$ are frozen out, and the divergence disappears. Multiplying by the mode density gives the Planck law, in energy-density and in radiance form:

$$
u_\nu(\nu,T) = \frac{8\pi h\nu^3}{c^3}\,\frac{1}{e^{h\nu/k_BT}-1},
\tag{1.3}
$$

$$
B_\nu(\nu,T) = \frac{c}{4\pi}\,u_\nu = \frac{2h\nu^3}{c^2}\,\frac{1}{e^{h\nu/k_BT}-1}.
\tag{1.4}
$$

**Symbols**

- $B_\nu$: spectral radiance, the power per unit area, per unit solid angle, per unit frequency, in $\text{W m}^{-2}\,\text{Hz}^{-1}\,\text{sr}^{-1}$. Radio astronomers use $1\ \text{Jy} = 10^{-26}\ \text{W m}^{-2}\,\text{Hz}^{-1}$.

Two integrated consequences are used constantly:

$$
\lambda_{\max}T = \frac{hc}{4.9651\,k_B} = 2.898\times10^{-3}\ \text{m K},
\qquad
M = \pi\int_0^\infty B_\nu\,d\nu = \sigma_{\text{SB}}T^4,\quad \sigma_{\text{SB}} = \frac{2\pi^5k_B^4}{15h^3c^2}.
\tag{1.5}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\lambda_{\max}$ | wavelength at which the radiance per unit wavelength, $B_\lambda$, peaks | m |
| $M$ | radiant exitance: total power emitted per unit area of a black surface | $\text{W m}^{-2}$ |
| $\sigma_{\text{SB}}$ | Stefan–Boltzmann constant, $5.670\times10^{-8}$ | $\text{W m}^{-2}\,\text{K}^{-4}$ |

The peak of $B_\nu$ is at a different place, $h\nu_{\max} = 2.821\,k_BT$, because $B_\nu\,d\nu$ and $B_\lambda\,d\lambda$ are densities in different variables.

Numbers. The Sun's effective temperature of 5772 K gives $\lambda_{\max} = 502$ nm and $M = 6.29\times10^{7}\ \text{W m}^{-2}$, which diluted by $(R_\odot/1\,\text{au})^2$ is the solar constant, 1361 $\text{W m}^{-2}$. The cosmic microwave background is the most accurate blackbody ever measured: the FIRAS instrument on COBE found a Planck spectrum with rms deviations below 50 parts per million of the peak brightness (Fixsen et al. 1996), at a temperature now given as $T = 2.7255\pm0.0006$ K (Fixsen 2009). Its $B_\nu$ peaks at 160.2 GHz and it contains 411 photons per $\text{cm}^3$. Script 01 fits those data.

Planck's fit to the 1900 laboratory spectra gave $h = 6.55\times10^{-34}$ J s and the first accurate value of $k_B$. An absolute thermal spectrum at a temperature known from thermometry fixes two constants: its shape depends on $h/k_BT$, which gives $h/k_B$, and its height then gives $h$.

### 1.2 The photoelectric effect

Light of frequency $\nu$ falling on a clean metal surface ejects electrons. Lenard's measurements (1902) showed three things a classical wave cannot explain: the maximum electron energy does not depend on the light intensity; it increases with frequency; below a threshold frequency no electrons emerge however intense the light. Einstein (1905) proposed that light of frequency $\nu$ transfers energy to matter only in quanta $h\nu$:

$$
K_{\max} = h\nu - \phi, \qquad eV_{\text{stop}} = K_{\max}.
\tag{1.6}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $K_{\max}$ | maximum kinetic energy of the photoelectrons | J (quoted in eV) |
| $\phi$ | work function of the surface: minimum energy needed to remove an electron | J (2 to 6 eV for metals) |
| $V_{\text{stop}}$ | retarding potential that just stops the current | V |
| $e$ | elementary charge, $1.602176634\times10^{-19}$ | C |

Millikan (1916) verified the straight line $V_{\text{stop}}(\nu)$ and obtained $h$ from its slope, $h/e = 4.136\times10^{-15}$ V/Hz, to 0.5 per cent. For sodium, $\phi\approx2.36$ eV: the threshold is at 525 nm, and 400 nm light (photon energy $hc/\lambda = 1240\ \text{eV nm}/400\ \text{nm} = 3.10$ eV) gives $K_{\max} = 0.74$ eV.

The absence of a time delay is the sharpest argument. At an intensity of $1\ \text{W m}^{-2}$ a classical wave delivers $3\times10^{-20}$ W to the cross-section of one atom, $\pi(0.1\ \text{nm})^2$, and would need 12 s to supply 2.36 eV. Emission is observed to begin within nanoseconds.

A caution. The photoelectric effect shows that energy exchange between light and matter is quantised. It can be reproduced by a quantised atom driven by a classical field (Lamb and Scully 1969), so by itself it does not prove that the field consists of photons. The clean proof is that a single photon at a beam splitter is never detected in both outputs (Grangier, Roger and Aspect 1986). Field quantisation is the subject of [Module 19](../19-free-quantum-fields/README.md).

### 1.3 Compton scattering

If light carries energy $h\nu$ in quanta, relativity assigns each quantum a momentum $E/c$:

$$
p = \frac{h\nu}{c} = \frac{h}{\lambda} = \hbar k .
\tag{1.7}
$$

**Symbols**

- $\lambda$: wavelength (m); $k = 2\pi/\lambda$.

Compton (1923) tested this by scattering molybdenum $K_\alpha$ X-rays ($\lambda = 71.1$ pm, 17.4 keV) from graphite. Treat the event as a collision between a photon and an electron at rest. Let $p$ and $p'$ be the photon momenta before and after, and $\theta$ the scattering angle. Momentum conservation gives the electron momentum $p_e^2 = p^2 + p'^2 - 2pp'\cos\theta$. Energy conservation reads $pc + m_ec^2 = p'c + \sqrt{p_e^2c^2 + m_e^2c^4}$. Moving $p'c$ to the left, squaring and substituting $p_e^2$:

$$
\begin{aligned}
(p - p' + m_ec)^2 &= p^2 + p'^2 - 2pp'\cos\theta + m_e^2c^2 \\
\Rightarrow\quad m_ec\,(p-p') &= pp'\,(1-\cos\theta).
\end{aligned}
$$

Dividing by $m_ec\,pp'$ and using $p = h/\lambda$,

$$
\lambda' - \lambda = \lambda_C\,(1-\cos\theta), \qquad \lambda_C = \frac{h}{m_ec} = 2.4263\ \text{pm}.
\tag{1.8}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\lambda,\ \lambda'$ | X-ray wavelength before and after scattering | m |
| $\theta$ | angle between incident and scattered photon | rad |
| $m_e$ | electron mass, $9.109\times10^{-31}$ | kg |
| $\lambda_C$ | Compton wavelength of the electron | m |

The shift is independent of the incident wavelength and of the target material, exactly as observed. A classical wave scattered by a charge (Thomson scattering) keeps its frequency. Worked example 2 does the numbers.

### 1.4 Atomic spectra

Hot dilute gases emit at sharp, reproducible frequencies. For hydrogen all of them fit the Rydberg formula

$$
\frac{1}{\lambda} = R_H\left(\frac{1}{n_1^2}-\frac{1}{n_2^2}\right), \qquad n_2 > n_1 \ge 1 .
\tag{1.9}
$$

**Symbols**

- $R_H$: Rydberg constant for hydrogen, $1.09678\times10^{7}\ \text{m}^{-1}$ (the infinite-nuclear-mass value is $R_\infty = 1.0973732\times10^{7}\ \text{m}^{-1}$).
- $n_1, n_2$: positive integers labelling the series ($n_1 = 2$ is the visible Balmer series) and the line within it.

The vacuum wavelengths for $n_1 = 2$ are 656.5, 486.3, 434.2 and 410.3 nm. Every observed frequency is a difference of two terms (the Ritz combination principle). Bohr (1913) read this as $h\nu = E_{n_2}-E_{n_1}$ between discrete atomic energy levels

$$
E_n = -\frac{hcR_\infty}{n^2} = -\frac{13.606\ \text{eV}}{n^2} .
\tag{1.10}
$$

**Symbols**

- $E_n$: energy of the $n$th level of hydrogen relative to the ionisation threshold (J or eV); $n$ is the principal quantum number.

Franck and Hertz (1914) confirmed discrete levels directly: electrons passing through mercury vapour lose energy only in steps of 4.9 eV, and the vapour then emits the 253.7 nm line, whose photon energy is 4.89 eV.

A classical atom has no such levels, and no ground state at all: an orbiting electron radiates and spirals inward in about $10^{-11}$ s. Bohr's orbits gave the right energies for the wrong reasons (the ground state has zero orbital angular momentum, not $\hbar$; [Module 06](../06-central-potentials-hydrogen/README.md)). What a geophysicist should take from spectra is this: discrete frequencies are the signature of a confined wave. The Earth has a discrete spectrum of free oscillations because elastic waves are confined to a finite body. An atom with a discrete spectrum must contain a wave, and it is the electron.

## 2. Matter waves

### 2.1 The de Broglie relations

De Broglie (1924) proposed that the relations established for light hold for every particle:

$$
E = \hbar\omega, \qquad \mathbf{p} = \hbar\mathbf{k}, \qquad \lambda = \frac{h}{p}.
\tag{2.1}
$$

**Symbols**

- $E$, $\mathbf{p}$: energy (J) and momentum (kg m/s) of the particle; $\omega$, $\mathbf{k}$: angular frequency (rad/s) and wavevector (rad/m) of its wave; $\lambda = 2\pi/k$: de Broglie wavelength (m).

The pairing is the only one consistent with relativity, since $(E/c,\mathbf{p})$ and $(\omega/c,\mathbf{k})$ are both four-vectors. It also makes a wave packet move with the particle: the group velocity is $\partial\omega/\partial k = \partial E/\partial p$, which is the particle velocity by Hamilton's equation, for any $E(p)$.

For an electron accelerated from rest through a potential difference $V_a$, non-relativistically $p = \sqrt{2m_eeV_a}$ and

$$
\lambda = \frac{h}{\sqrt{2m_eeV_a}} = \frac{1.2264\ \text{nm}}{\sqrt{V_a/\text{volt}}} .
\tag{2.2}
$$

Above a few keV use the relativistic momentum, $p^2c^2 = E_k^2 + 2E_km_ec^2$:

$$
\lambda = \frac{h}{\sqrt{2m_eE_k\left(1 + E_k/2m_ec^2\right)}} .
\tag{2.3}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $V_a$ | accelerating potential difference | V |
| $E_k$ | kinetic energy, $eV_a$ for an electron | J |
| $m_ec^2$ | electron rest energy, 511.0 keV | J |

Representative values (script 04): 54 eV electron, 0.167 nm; 300 keV electron, 1.97 pm; thermal neutron at 25 meV, 0.181 nm; a $\text{C}_{60}$ molecule at 220 m/s, 2.5 pm. Wave behaviour is visible when $\lambda$ is not negligible compared with the apertures, lattice spacings or path differences in the apparatus.

### 2.2 Electron diffraction

Davisson and Germer (1927) scattered 54 eV electrons from a nickel crystal and found a sharp maximum 50° from the incident beam, where the surface rows of atoms, acting as a grating of spacing 0.215 nm, put the first-order maximum of a 0.165 nm wave (worked example 1). G. P. Thomson independently photographed Debye–Scherrer rings from electrons transmitted through thin films.

### 2.3 One particle at a time

Diffraction of a beam might be a collective effect. It is not. Merli, Missiroli and Pozzi (1976) and Tonomura and co-workers (1989) used an electron biprism in an electron microscope at currents so low that one electron at a time was in the instrument. Each electron produces one localised spot on the detector. The spots look random at first; after thousands of them, fringes appear. Bach, Pope, Liou and Batelaan (2013) did the textbook version with a real double slit: 600 eV electrons ($\lambda = 50$ pm), slits 62 nm wide and 272 nm apart, about one detection per second, and a movable mask to open either slit or both. With either slit alone there are no two-slit fringes, only the broad single-slit diffraction envelope; with both open the fringes are there, and the pattern is not the sum of the single-slit patterns.

These facts are the content of wave–particle duality: detection is always of whole particles at points; the distribution of points is the squared modulus of a wave amplitude that passed through both slits; and the wave belongs to each particle individually. Script 03 reproduces the build-up.

### 2.4 Large molecules

How massive can an interfering object be? Arndt and co-workers (1999) diffracted $\text{C}_{60}$ (720 Da, $\lambda = 2.5$ pm) from a 100 nm grating. In 2019 the Vienna group reported interference of oligoporphyrin molecules of more than 25 000 Da, about 2000 atoms, with de Broglie wavelengths down to 53 fm, in a 2 m Talbot–Lau interferometer (Fein et al. 2019). The record as of late 2026 is the same group's interference of sodium nanoparticles containing more than 7000 atoms, with masses above 170 000 Da, velocities near 160 m/s and wavelengths of 10 to 22 fm, using three gratings that are standing waves of 266 nm ultraviolet light, with period 133 nm (Pedalino et al. 2026). The wavelength is five to six orders of magnitude smaller than the particle, which is about 8 nm across. The 2019 and 2026 experiments use near-field (Talbot–Lau) self-imaging rather than far-field diffraction because the diffraction angles, $\lambda/d\sim10^{-7}$ rad with $d$ the grating period, are too small to resolve.

"Record" needs a qualifier: these are the most massive objects whose centre of mass has been shown to interfere over separations larger than the object. Far heavier mechanical resonators have been put in superpositions of vibrational states separated by much less than an atomic diameter (for example a 16 µg acoustic resonator; Bild et al. 2023). How to compare such experiments is taken up in [Module 29](../29-foundations-interpretations/README.md).

## 3. From the dispersion relation to the Schrödinger equation

### 3.1 Construction

A non-relativistic particle of mass $m$ in a region of constant potential energy $V$ has $E = p^2/2m + V$. With (2.1) this is a dispersion relation,

$$
\hbar\omega = \frac{\hbar^2k^2}{2m} + V .
\tag{3.1}
$$

**Symbols**

- $V$: potential energy of the particle (J). Its zero is arbitrary; see Section 4.

Seek the linear equation satisfied by every plane wave whose $\omega$ and $\mathbf{k}$ obey (3.1):

$$
\psi(\mathbf{x},t) = A\,e^{i(\mathbf{k}\cdot\mathbf{x}-\omega t)} .
\tag{3.2}
$$

**Symbols**

- $A$: constant complex amplitude (units of $\psi$, $\text{m}^{-d/2}$ in $d$ dimensions).

On (3.2), $i\hbar\,\partial_t$ multiplies by $\hbar\omega$ and $-\hbar^2\nabla^2$ multiplies by $\hbar^2k^2$, so (3.1) holds for every $\mathbf{k}$ if and only if

$$
i\hbar\,\frac{\partial\psi}{\partial t} = -\frac{\hbar^2}{2m}\nabla^2\psi + V(\mathbf{x},t)\,\psi .
\tag{3.3}
$$

This is the time-dependent Schrödinger equation (1926). The derivation fixes it only for constant $V$; letting $V$ vary in space and time is a postulate, justified by its consequences: the hydrogen spectrum to a few parts in $10^{5}$ before relativistic corrections, chemistry, and every result in this course up to Module 17. Linearity is likewise a postulate; it is what makes interference possible.

For time-independent $V$, separable solutions $\psi = \varphi(\mathbf{x})\,e^{-iEt/\hbar}$ satisfy the time-independent Schrödinger equation

$$
-\frac{\hbar^2}{2m}\nabla^2\varphi + V(\mathbf{x})\,\varphi = E\,\varphi .
\tag{3.4}
$$

**Symbols**

- $\varphi(\mathbf{x})$: spatial part of a stationary state ($\text{m}^{-d/2}$); $E$: its energy (J), an eigenvalue.

It is a Helmholtz equation, $\nabla^2\varphi + k^2(\mathbf{x})\varphi = 0$ with local wavenumber $k^2 = 2m(E-V)/\hbar^2$, so $\sqrt{E-V}$ acts as a refractive index. Modules 03, 07 and 09 exploit that second analogy (bound states as trapped modes, WKB as ray theory, scattering as scattering). It is distinct from the time-domain analogy of Section 5; keep them apart.

### 3.2 Why first order in time, and why complex

The acoustic wave equation comes from $\omega^2 = c^2k^2$ (in this comparison and in Sections 4 and 5, $c$ is the sound speed in m/s, not the speed of light) and is second order in time. Equation (3.1) is linear in $\omega$, so (3.3) is first order. Two consequences follow.

*Initial data.* $\psi(\mathbf{x},0)$ alone determines the future. There is no independent "initial velocity" $\partial_t\psi$. The wavefunction is the complete state.

*Complexity.* Write $\psi = R + iI$ with $R$, $I$ real. For $V = 0$, (3.3) is the pair $\partial_tR = -(\hbar/2m)\nabla^2I$ and $\partial_tI = (\hbar/2m)\nabla^2R$. Neither $R$ nor $I$ can evolve alone; they behave like a coordinate and its conjugate momentum. Eliminating $I$,

$$
\frac{\partial^2R}{\partial t^2} + \left(\frac{\hbar}{2m}\right)^2\nabla^4R = 0 ,
\tag{3.5}
$$

which in one dimension is the Euler–Bernoulli equation for flexural waves on a thin beam, $\rho_bA_b\,\partial_t^2w + E_YI_b\,\partial_x^4w = 0$, with $\sqrt{E_YI_b/\rho_bA_b}$ replaced by $\hbar/2m$.

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $R,\ I$ | real and imaginary parts of $\psi$ | $\text{m}^{-d/2}$ |
| $w(x,t)$ | transverse displacement of the beam | m |
| $E_YI_b$ | flexural rigidity (Young's modulus times second moment of area) | $\text{N m}^2$ |
| $\rho_bA_b$ | mass per unit length of the beam | kg/m |

The match is exact: flexural waves have $\omega\propto k^2$ and a group velocity twice the phase velocity, as matter waves do. Indeed (3.5) factorises as $(i\partial_t + \tfrac{\hbar}{2m}\nabla^2)(-i\partial_t + \tfrac{\hbar}{2m}\nabla^2)R = 0$, and the Schrödinger equation is one factor. The difference is that the real field $R$ contains both $\omega = +\hbar k^2/2m$ and $\omega = -\hbar k^2/2m$, whereas $\psi$ contains only the positive branch. A free-particle $\psi$ is to its real part what an analytic signal is to a seismogram: the positive-frequency half, complex by construction. Schrödinger first wrote down the real fourth-order equation and abandoned it because it does not extend to time-dependent $V$.

### 3.3 The Schrödinger equation as a paraxial approximation in time

The relativistic relation $E^2 = p^2c^2 + m^2c^4$ gives, by the same substitution, the Klein–Gordon equation

$$
-\hbar^2\frac{\partial^2\Phi}{\partial t^2} = -\hbar^2c^2\nabla^2\Phi + m^2c^4\,\Phi .
\tag{3.6}
$$

**Symbols**

- $\Phi(\mathbf{x},t)$: relativistic scalar wavefunction (treated properly as a field in [Module 18](../18-relativistic-qm/README.md)).

This is a real second-order wave equation with a cut-off frequency $mc^2/\hbar$, the same form as the equation for a waveguide mode. For a slow particle nearly all of the phase advance is the rest-energy oscillation. Remove it: $\Phi = e^{-imc^2t/\hbar}\,\psi$. Substituting,

$$
i\hbar\,\frac{\partial\psi}{\partial t} - \frac{\hbar^2}{2mc^2}\frac{\partial^2\psi}{\partial t^2} = -\frac{\hbar^2}{2m}\nabla^2\psi .
$$

If the envelope $\psi$ varies slowly on the carrier period, that is, if kinetic energies are small compared with $mc^2$, the second term is negligible and (3.3) with $V=0$ remains. This is step for step the derivation of the parabolic wave equation from the Helmholtz equation (Section 5): factor out a carrier, drop the second derivative of the envelope along the propagation axis. The carrier here is enormous, $m_ec^2/h = 1.24\times10^{20}$ Hz for an electron. What the approximation discards is also parallel: the paraxial equation loses the back-scattered wave, and the Schrödinger equation loses the negative-frequency branch, which in the full theory describes antiparticles.

## 4. How it differs from the wave equation you know

| | Acoustic wave equation $\partial_t^2p = c^2\nabla^2p$ | Schrödinger equation (3.3), $V=0$ |
|---|---|---|
| Order in time | second | first |
| Field | real, directly measurable | complex, not directly measurable |
| Initial data | $p$ and $\partial_tp$ | $\psi$ only |
| Dispersion | $\omega = \pm ck$, non-dispersive | $\omega = \hbar k^2/2m$, dispersive |
| PDE type | hyperbolic: sharp wavefronts, finite speed | formally parabolic ("diffusion with imaginary diffusivity $i\hbar/2m$"): no wavefronts, no finite speed |
| Conserved quadratic quantity | energy $\int(\tfrac12\rho_0\lvert\mathbf v\rvert^2 + p^2/2\rho_0c^2)\,d^3x$ | $\int\lvert\psi\rvert^2d^3x$ |
| Time reversal | $t\to-t$ | $t\to-t$ together with $\psi\to\psi^*$ |
| Pulse of fixed shape | propagates unchanged (1-D) | always spreads |

**Symbols**

- $p(\mathbf{x},t)$: acoustic pressure perturbation (Pa); $\mathbf v(\mathbf{x},t)$: particle velocity of the fluid (m/s); $\rho_0$: mass density of the medium ($\text{kg m}^{-3}$); $c$: sound speed (m/s). In this table $p$ is a pressure, not a momentum.

**Phase and group velocity.** From $\omega = \hbar k^2/2m$,

$$
v_p = \frac{\omega}{k} = \frac{\hbar k}{2m} = \frac{v}{2}, \qquad
v_g = \frac{d\omega}{dk} = \frac{\hbar k}{m} = v, \qquad
\frac{d^2\omega}{dk^2} = \frac{\hbar}{m}.
\tag{4.1}
$$

**Symbols**

- $v_p$, $v_g$: phase and group velocity (m/s); $v = p/m$: classical particle velocity (m/s).

The group velocity is the particle velocity. The phase velocity is half of it and is not observable: adding a constant $V_0$ to the potential multiplies every wavefunction by $e^{-iV_0t/\hbar}$, which changes $\omega$ and $v_p$ and no measurable quantity. (With the rest energy included, $v_p = c^2/v > c$.) Only differences of $\omega$ are physical.

The third quantity in (4.1) is the group-velocity dispersion. It is non-zero in vacuum. A packet containing a spread $\sigma_k$ of wavenumbers contains a spread $\hbar\sigma_k/m$ of group velocities, so it lengthens at that rate. Surface-wave trains disperse because the Earth is layered; a matter wave disperses because slower and faster components of the same particle separate. Section 9 solves this exactly.

**No finite propagation speed.** Since $v_g$ grows without bound with $k$, a wavefunction initially confined to a finite region is non-zero everywhere at any later time. This is a defect of the non-relativistic theory, not a physical signal velocity; it is repaired in relativistic quantum field theory ([Module 19](../19-free-quantum-fields/README.md)).

## 5. The paraxial wave equation is the Schrödinger equation

### 5.1 Derivation and dictionary

Take a monochromatic acoustic field $P(x,z)\,e^{-i\omega t}$ in a medium of sound speed $c(x,z)$, in two dimensions for brevity. It obeys the Helmholtz equation

$$
\frac{\partial^2P}{\partial x^2} + \frac{\partial^2P}{\partial z^2} + k_0^2\,n^2(x,z)\,P = 0 .
\tag{5.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $P(x,z)$ | complex pressure amplitude at angular frequency $\omega$ | Pa |
| $z$ | principal propagation coordinate (depth in migration, range in ocean acoustics) | m |
| $x$ | transverse coordinate | m |
| $c_0$ | reference sound speed | m/s |
| $k_0 = \omega/c_0$ | reference wavenumber | rad/m |
| $n = c_0/c(x,z)$ | refractive index | dimensionless |

For energy travelling within a modest angle of $+z$, remove the carrier:

$$
P(x,z) = u(x,z)\,e^{ik_0z}.
\tag{5.2}
$$

**Symbols**

- $u(x,z)$: slowly varying complex envelope (Pa).

Substitution gives $\partial_z^2u + 2ik_0\,\partial_zu + \partial_x^2u + k_0^2(n^2-1)u = 0$. Dropping $\partial_z^2u$ against $2ik_0\,\partial_zu$ leaves the narrow-angle parabolic equation (Leontovich and Fock 1946; Claerbout's 15° equation; Tappert's PE):

$$
i\,\frac{\partial u}{\partial z} = -\frac{1}{2k_0}\frac{\partial^2u}{\partial x^2} + \frac{k_0}{2}\left(1-n^2\right)u .
\tag{5.3}
$$

Divide (3.3) by $\hbar$ and compare. Both are

$$
i\,\frac{\partial u}{\partial s} = -\frac{\kappa}{2}\frac{\partial^2u}{\partial x^2} + W(x,s)\,u ,
\tag{5.4}
$$

**Symbols**

| Symbol | Schrödinger | Paraxial | Units |
|---|---|---|---|
| $s$ (evolution coordinate) | $t$ | $z$ | s or m |
| $\kappa$ | $\hbar/m$ | $1/k_0 = c_0/\omega$ | $\text{m}^2/\text{s}$ or m |
| $W$ | $V/\hbar$ | $k_0(1-n^2)/2$ | rad/s or rad/m |
| $u$ | $\psi$ | envelope $u$ | $\text{m}^{-1/2}$ or Pa |

The identity is exact, and it holds with any number of transverse dimensions: the Schrödinger equation in $d$ space dimensions is the paraxial equation in $d+1$. The rest of the dictionary follows.

| Quantum particle | Paraxial wave |
|---|---|
| time $t$ | range or depth $z$ |
| $m/\hbar$ | $k_0$ |
| momentum $p = \hbar k$ | transverse wavenumber $k_x$ |
| velocity $v = \hbar k/m$ | ray slope $dx/dz = k_x/k_0\approx\theta$ |
| potential well, $V<0$ | low-velocity channel, $n>1$ (SOFAR duct, coal seam, optical fibre) |
| potential barrier | high-velocity layer |
| bound state with energy $E$ | trapped mode; $-E/\hbar$ is its excess axial wavenumber $k_z-k_0$ |
| tunnelling | evanescent leakage through a high-velocity layer |
| $\int\lvert\psi\rvert^2dx$ conserved | power through each plane $z=$ const conserved (real $n$) |
| $\sigma_x\sigma_p\ge\hbar/2$ | aperture times angular spread $\ge 1/2k_0$ |
| classical limit $\hbar\to0$ | ray limit $\omega\to\infty$ |
| time-dependent $V(x,t)$ | range-dependent medium $n(x,z)$ |

Seismology often uses the opposite sign for the time dependence, in which case (5.3) appears as its complex conjugate. Split-step Fourier migration uses the thin-lens phase $k_0(n-1)$ instead of $k_0(n^2-1)/2$; they agree to first order in $n-1$.

### 5.2 What the paraxial step discards, and its relativistic twin

In a homogeneous medium the exact one-way solution of (5.1) is a phase shift in the $k_x$ domain, $\tilde P(k_x,z+\Delta z) = \tilde P(k_x,z)\,e^{ik_z\Delta z}$ (Gazdag's phase-shift migration), with

$$
k_z = \sqrt{k_0^2-k_x^2} = k_0 - \frac{k_x^2}{2k_0} - \frac{k_x^4}{8k_0^3} - \dots
\tag{5.5}
$$

**Symbols**

- $k_z$: axial wavenumber (rad/m); $\tilde P(k_x,z)$: transverse Fourier transform of $P$.

The first term is the carrier, the second is the kinetic term of (5.3), and the rest is the wide-angle error. Compare $E = \sqrt{m^2c^4+p^2c^2} = mc^2 + p^2/2m - p^4/8m^3c^2 + \dots$: carrier, Schrödinger kinetic energy, and the leading relativistic correction that appears in the fine structure of hydrogen ([Module 06](../06-central-potentials-hydrogen/README.md)). The quartic terms enter the two evolution equations with opposite relative sign, because the Helmholtz dispersion surface is a circle and the relativistic one a hyperbola; there are evanescent waves in one and none in the other.

### 5.3 Split-step Fourier propagation

Equation (5.4) has two terms, each trivial in one representation: the derivative term is a multiplication in the wavenumber domain and $W$ is a multiplication in the space domain. Alternate them:

$$
u(x,s+\Delta s) = e^{-iW\Delta s/2}\;\mathcal{F}^{-1}\!\left[e^{-i\kappa k^2\Delta s/2}\;\mathcal{F}\!\left[e^{-iW\Delta s/2}\,u(x,s)\right]\right] + O(\Delta s^3).
\tag{5.6}
$$

**Symbols**

- $\mathcal{F}$, $\mathcal{F}^{-1}$: Fourier transform over $x$ and its inverse; $k$: transform variable (rad/m); $\Delta s$: step (s or m).

The symmetric (Strang) arrangement makes the local error third order, so the global error is second order in $\Delta s$. The error exists only because the two operations do not commute. If $W$ is constant (5.6) is exact, and if $W$ is linear in $x$ the only error is a position-independent phase. Every factor has unit modulus, so the scheme conserves $\int\lvert u\rvert^2dx$ to round-off for any step size.

This algorithm was introduced for the acoustic parabolic equation by Hardin and Tappert (1973). In exploration seismology the same two factors are the phase shift in $(\omega,k_x)$ and the thin-lens correction in $(\omega,x)$ of split-step Fourier migration (Stoffa et al. 1990). In electron microscopy it is the multislice method (Cowley and Moodie 1957). In quantum dynamics it is the split-operator method (Feit, Fleck and Steiger 1982). If you have written a phase-shift migration code, you have written a Schrödinger solver.

## 6. The Born rule and the probability current

### 6.1 The rule

Born (1926) supplied the interpretation that the single-electron experiments of Section 2.3 demand. For one particle,

$$
dP = \lvert\psi(\mathbf{x},t)\rvert^2\,d^3x
\tag{6.1}
$$

is the probability that a position measurement at time $t$ finds the particle in the volume $d^3x$ at $\mathbf{x}$. Since the particle is somewhere,

$$
\int\lvert\psi(\mathbf{x},t)\rvert^2\,d^3x = 1 .
\tag{6.2}
$$

**Symbols**

- $dP$: probability (dimensionless); $\rho\equiv\lvert\psi\rvert^2$: probability density ($\text{m}^{-3}$, or $\text{m}^{-d}$ in $d$ dimensions).

Three remarks. The theory predicts distributions, not individual outcomes; whether that is fundamental is discussed in [Module 29](../29-foundations-interpretations/README.md), but every experiment to date is consistent with it. An overall phase $e^{i\alpha}$ of $\psi$ drops out of (6.1) and of every other prediction, whereas relative phases between components do not: they are what interference measures. And a plane wave (3.2) is not normalisable; like the plane wave of seismology it is an idealisation, to be read as a uniform beam of density $\lvert A\rvert^2$ or used as a basis for building packets.

### 6.2 Conservation of probability

Rule (6.2) can only be imposed at all times if (3.3) preserves the integral. Differentiate $\rho = \psi^*\psi$ and use (3.3) and its conjugate, with $V$ real:

$$
\begin{aligned}
\frac{\partial\rho}{\partial t} &= \psi^*\frac{\partial\psi}{\partial t} + \psi\frac{\partial\psi^*}{\partial t} \\
  &= \frac{i\hbar}{2m}\left(\psi^*\nabla^2\psi - \psi\nabla^2\psi^*\right) \\
  &= \frac{i\hbar}{2m}\,\nabla\cdot\left(\psi^*\nabla\psi - \psi\nabla\psi^*\right).
\end{aligned}
$$

The potential terms cancel. Hence the continuity equation

$$
\frac{\partial\rho}{\partial t} + \nabla\cdot\mathbf{j} = 0 ,
\tag{6.3}
$$

$$
\mathbf{j} = \frac{\hbar}{2mi}\left(\psi^*\nabla\psi - \psi\nabla\psi^*\right) = \frac{\hbar}{m}\operatorname{Im}\left(\psi^*\nabla\psi\right).
\tag{6.4}
$$

**Symbols**

- $\mathbf{j}(\mathbf{x},t)$: probability current density, probability crossing unit area per unit time ($\text{m}^{-2}\,\text{s}^{-1}$; in one dimension $\text{s}^{-1}$).

Integrating (6.3) over all space, the norm is constant provided $\mathbf{j}\to0$ at infinity. This has the structure of acoustic energy conservation, $\partial_t\mathcal{E} + \nabla\cdot(p\mathbf{v}) = 0$, where $\mathcal{E}$ is the acoustic energy density ($\text{J m}^{-3}$) and $p\mathbf{v}$, pressure times particle velocity, is the energy flux ($\text{W m}^{-2}$), with density and flux both quadratic in the field. Useful special cases:

- Plane wave (3.2): $\mathbf{j} = \lvert A\rvert^2\,\hbar\mathbf{k}/m = \rho\,\mathbf{v}$. Density times velocity, as for a beam of classical particles.
- Real $\psi$ (a standing wave): $\mathbf{j} = 0$. Current requires a spatially varying phase.
- Polar form $\psi = \sqrt{\rho}\,e^{iS/\hbar}$ with real $S$:

$$
\mathbf{j} = \rho\,\frac{\nabla S}{m} .
\tag{6.5}
$$

**Symbols**

- $S(\mathbf{x},t)$: phase of $\psi$ in units of $\hbar$ (J s). In the short-wavelength limit it obeys the Hamilton–Jacobi equation, the mechanical counterpart of the eikonal equation ([Module 07](../07-approximation-methods/README.md)).

The local flow velocity is $\nabla S/m$: probability flows along the gradient of the phase, as energy flows along rays normal to wavefronts.

If $V$ is given an imaginary part, $V\to V - i\Gamma/2$ with $\Gamma>0$ an energy (J), the same calculation gives $\partial_t\rho + \nabla\cdot\mathbf{j} = -(\Gamma/\hbar)\rho$: probability is removed at the rate $\Gamma/\hbar$ ($\text{s}^{-1}$). Such "optical potentials" are used to model absorption of neutrons and of electrons in matter, and are the counterpart of a complex velocity representing attenuation.

## 7. Momentum space and expectation values

With the transform convention of the [notation page](../notation.md), $\tilde\psi(p,t)$ is the amplitude of the plane-wave component of momentum $p$ in $\psi(x,t)$. Parseval's theorem gives $\int\lvert\tilde\psi\rvert^2dp = \int\lvert\psi\rvert^2dx = 1$, and $\lvert\tilde\psi(p,t)\rvert^2dp$ is the probability that a momentum measurement gives a value in $dp$. This is not an independent assumption: Section 8 shows that the position distribution long after free release is the initial momentum distribution, so time of flight measures momentum.

Mean values follow from the densities. In one dimension, using the derivative theorem,

$$
\langle x\rangle = \int\psi^*\,x\,\psi\,dx, \qquad
\langle p\rangle = \int p\,\lvert\tilde\psi\rvert^2dp = \int\psi^*\left(-i\hbar\frac{\partial}{\partial x}\right)\psi\,dx .
\tag{7.1}
$$

**Symbols**

- $\langle x\rangle$, $\langle p\rangle$: expectation values, the means of many measurements on identically prepared systems (m; kg m/s).

So in the position representation momentum acts as the operator $\hat p = -i\hbar\,\partial_x$, and position as multiplication by $x$. They do not commute: $[\hat x,\hat p]\psi = -i\hbar\,x\,\partial_x\psi + i\hbar\,\partial_x(x\psi) = i\hbar\,\psi$. With $\hat H = \hat p^2/2m + V(\hat x)$, equation (3.3) reads $i\hbar\,\partial_t\psi = \hat H\psi$. [Module 02](../02-formalism/README.md) builds the general theory on this.

Free evolution is trivial in momentum space, because plane waves are the normal modes of empty space:

$$
\tilde\psi(p,t) = \tilde\psi(p,0)\,e^{-ip^2t/2m\hbar} .
\tag{7.2}
$$

The momentum distribution of a free particle never changes; only the phases do, and those phases produce the spreading in $x$.

The widths $\sigma_x$ and $\sigma_p$ of the two distributions (standard deviations, in m and kg m/s) obey the bandwidth theorem of Fourier analysis, which with $p = \hbar k$ reads

$$
\sigma_x\,\sigma_p \ge \frac{\hbar}{2} .
\tag{7.3}
$$

Equality holds only for a Gaussian with no chirp. The inequality $\sigma_x\sigma_k\ge\tfrac12$ is familiar. Its quantum content comes from the Born rule applying to both distributions: no state of a particle has both position and momentum sharp. [Module 02](../02-formalism/README.md) proves the general form.

## 8. The free-particle propagator

Since (7.2) solves the free problem, transform back:

$$
\psi(x,t) = \int_{-\infty}^{\infty}K(x,t;x',0)\,\psi(x',0)\,dx' ,
\tag{8.1}
$$

where $K = \int\frac{dp}{2\pi\hbar}\,e^{ip(x-x')/\hbar - ip^2t/2m\hbar}$. Complete the square in the exponent, $-\frac{it}{2m\hbar}\left[p - \frac{m(x-x')}{t}\right]^2 + \frac{im(x-x')^2}{2\hbar t}$, and use the Fresnel integral $\int e^{-ap^2}dp = \sqrt{\pi/a}$ with $a = it/2m\hbar$:

$$
K(x,t;x',0) = \sqrt{\frac{m}{2\pi i\hbar t}}\;\exp\left[\frac{im(x-x')^2}{2\hbar t}\right].
\tag{8.2}
$$

**Symbols**

- $K(x,t;x',0)$: propagator, the amplitude to be at $x$ at time $t$ having started at $x'$ at time 0 ($\text{m}^{-1}$ in one dimension). The square root is taken with $\sqrt{i} = e^{i\pi/4}$.

In $d$ dimensions the prefactor is raised to the power $d$ and $(x-x')^2\to\lvert\mathbf{x}-\mathbf{x}'\rvert^2$. Check: $K$ has units of inverse length in 1-D, tends to $\delta(x-x')$ as $t\to0^+$, and satisfies (3.3) (verified symbolically in script 04).

$K$ is the Green's function of the initial-value problem. Under the dictionary of Section 5 ($m/\hbar\to k_0$, $t\to z$) it is the Fresnel diffraction kernel,

$$
K\;\longrightarrow\;\sqrt{\frac{k_0}{2\pi iz}}\;\exp\left[\frac{ik_0(x-x')^2}{2z}\right] = \frac{1}{\sqrt{i\lambda z}}\exp\left[\frac{i\pi(x-x')^2}{\lambda z}\right],
\tag{8.3}
$$

where $\lambda = 2\pi/k_0$ is the wavelength of the classical wave (m). So every Fresnel-diffraction result is a free-particle result. A beam of particles of speed $v$ along $z$ realises this literally: its transverse wavefunction at distance $L$ from an aperture is (8.1) with $t = L/v$, and $m/\hbar t = 2\pi/\lambda L$ where $\lambda$ is the de Broglie wavelength (m).

Two features differ from the wave-equation Green's function $\delta(t-r/c)/4\pi r$. First, $\lvert K\rvert^2 = m/2\pi\hbar t$ is independent of $x$: a particle localised at a point contains all momenta equally and spreads over all space at once (Section 4). Second, the phase of $K$ is $S_{\text{cl}}/\hbar$ with $S_{\text{cl}} = m(x-x')^2/2t$ the classical action of the straight path from $x'$ to $x$. That is the seed of the path integral ([Module 12](../12-path-integrals/README.md)).

**Far field.** Expand the exponent of (8.2) as $\frac{im}{2\hbar t}(x^2 - 2xx' + x'^2)$. If the initial state is confined to $\lvert x'\rvert\lesssim a$ and $t\gg ma^2/\hbar$, the $x'^2$ term is negligible (the Fraunhofer condition, Fresnel number $a^2/\lambda L\ll1$). What remains is a Fourier transform:

$$
\psi(x,t)\simeq\sqrt{\frac{m}{it}}\;e^{imx^2/2\hbar t}\;\tilde\psi\!\left(p=\frac{mx}{t},0\right),
\qquad
\lvert\psi(x,t)\rvert^2\simeq\frac{m}{t}\left\lvert\tilde\psi\!\left(\frac{mx}{t},0\right)\right\rvert^2 .
\tag{8.4}
$$

**Symbols**

- $a$: spatial extent of the initial wavefunction (m).

At late times a particle found at $x$ is one that had momentum $mx/t$. Time-of-flight imaging of cold atoms, and every far-field diffraction pattern, measure $\lvert\tilde\psi\rvert^2$. For two slits of width $a$ and separation $d$ (both in m), uniformly illuminated, (8.4) gives

$$
\lvert\psi(x,L)\rvert^2 = \frac{2a}{\lambda L}\,\cos^2\!\left(\frac{\pi d\,x}{\lambda L}\right)\operatorname{sinc}^2\!\left(\frac{\pi a\,x}{\lambda L}\right),\qquad \operatorname{sinc}u\equiv\frac{\sin u}{u},
\tag{8.5}
$$

with fringe period $\lambda L/d$: 44 µm for the Bach et al. slits at an assumed distance $L = 0.24$ m (the paper does not give the distance; the fringes were magnified electrostatically before detection).

**The energy domain: retarded Green's function and resolvent.** For a time-independent Hamiltonian the kernel $K$ is the position representation of the evolution operator, $K(x,t;x',t') = \langle x\vert e^{-i\hat H(t-t')/\hbar}\vert x'\rangle$, and it is defined for either sign of $t-t'$. The causal object, the counterpart of the retarded Green's function of the wave equation, is

$$
G_R(x,t;x',t') = -\frac{i}{\hbar}\,\Theta(t-t')\,K(x,t;x',t'),
\qquad
\left(i\hbar\,\frac{\partial}{\partial t} - \hat H\right)G_R = \delta(x-x')\,\delta(t-t') .
\tag{8.6}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $G_R$ | retarded Green's function: the response at $(x,t)$ to a unit impulsive source at $(x',t')$ | $\text{J}^{-1}\,\text{m}^{-1}\,\text{s}^{-1}$ in one dimension |
| $\Theta$ | Heaviside step function | dimensionless |
| $\hat H$ | Hamiltonian, acting on the unprimed coordinate | J |

The source term arises because the derivative of the step is $\delta(t-t')$ and $K\to\delta(x-x')$ as $t\to t'$; for $t>t'$, $G_R$ obeys the homogeneous equation. The advanced function $G_A = +(i/\hbar)\,\Theta(t'-t)\,K$ satisfies the same inhomogeneous equation and vanishes after the source instead of before it. Now transform over $\tau = t-t'$, with the sign that goes with the time dependence $e^{-iEt/\hbar}$:

$$
G(x,x';E) = \int_{-\infty}^{\infty}G_R\,e^{i(E+i\epsilon)\tau/\hbar}\,d\tau
  = \langle x\vert\,(E + i\epsilon - \hat H)^{-1}\,\vert x'\rangle , \qquad \epsilon\to0^+ .
\tag{8.7}
$$

**Symbols**

- $G(x,x';E)$: energy-domain Green's function, the position-space kernel of the resolvent $(E+i\epsilon-\hat H)^{-1}$ ($\text{J}^{-1}\,\text{m}^{-1}$ in one dimension).
- $\epsilon$: a positive energy (J), taken to zero at the end.

The second equality is $-(i/\hbar)\int_0^\infty e^{i(E+i\epsilon-\hat H)\tau/\hbar}\,d\tau$, which converges at $\tau\to\infty$ only because of $\epsilon$. This is the $i\epsilon$ prescription, and it is the device a seismologist uses when a little attenuation is added to select the outgoing solution of the Helmholtz equation: causality in time becomes a radiation condition in frequency. For the free particle the transform is elementary in momentum space, where (7.2) makes the evolution diagonal:

$$
G_0(x,x';E) = \int_{-\infty}^{\infty}\frac{dp}{2\pi\hbar}\,\frac{e^{ip(x-x')/\hbar}}{E + i\epsilon - p^2/2m}
  = \frac{m}{i\hbar^2k}\,e^{ik\lvert x-x'\rvert}, \qquad k = \frac{\sqrt{2mE}}{\hbar} .
\tag{8.8}
$$

**Symbols**

- $G_0$: free-particle energy-domain Green's function ($\text{J}^{-1}\,\text{m}^{-1}$); $k$: wavenumber at energy $E$ (rad/m), with the root chosen so that $\operatorname{Im}k>0$ when $\epsilon>0$.

The integrand has poles at $p = \pm(\hbar k + i0^+)$; for $x>x'$ the contour closes in the upper half-plane and picks up $p = +\hbar k$, for $x<x'$ it closes below and picks up $p = -\hbar k$. The result is $2m/\hbar^2$ times the outgoing Green's function $e^{ik\lvert x-x'\rvert}/2ik$ of the one-dimensional Helmholtz equation $(\partial_x^2+k^2)g = \delta(x-x')$, as it must be, because (3.4) is a Helmholtz equation. In three dimensions the same steps give $-(m/2\pi\hbar^2)\,e^{ikr}/r$ with $r = \lvert\mathbf{x}-\mathbf{x}'\rvert$. Replacing $+i\epsilon$ by $-i\epsilon$ moves the poles the other way and gives the advanced, incoming-wave function $e^{-ik\lvert x-x'\rvert}$, the transform of $G_A$. For $E<0$, $k = i\sqrt{2m\lvert E\rvert}/\hbar$ and $G_0$ is real and decays exponentially: nothing propagates below the continuum. Script 04 checks (8.8) by numerical integration.

As a function of complex $E$, $G_0$ is analytic except for a branch cut along $E\ge0$, inherited from $\sqrt{E}$: the cut is the continuous spectrum, and the retarded and advanced functions are the values just above and just below it. The discontinuity across the cut is $-2\pi i$ times the density of states: $-(1/\pi)\operatorname{Im}G_0(x,x;E+i\epsilon) = m/\pi\hbar^2k$ states per unit length and per unit energy, which is $(2/2\pi\hbar)\,dp/dE$ counted directly. With a potential, the eigenfunctions of $\hat H$ give the spectral representations

$$
K(x,t;x',0) = \sum_n\varphi_n(x)\,\varphi_n^*(x')\,e^{-iE_nt/\hbar},
\qquad
G(x,x';E) = \sum_n\frac{\varphi_n(x)\,\varphi_n^*(x')}{E - E_n + i\epsilon} ,
\tag{8.9}
$$

**Symbols**

- $\varphi_n(x)$, $E_n$: orthonormal eigenfunctions of $\hat H$ ($\text{m}^{-1/2}$) and their energies (J); the sum is over bound states and includes an integral over the continuum.

This is the normal-mode sum for the response of the Earth, with one structural difference. The elastic wave equation is second order in time, so each mode contributes poles at $\pm\omega_n$ and a term $\sin(\omega_nt)/\omega_n$ to the impulse response; the Schrödinger equation is first order, so each state contributes one pole at $E_n$ and a pure phase $e^{-iE_nt/\hbar}$. Bound states are isolated poles of $G$ on the real axis below the continuum, the continuum is the cut, and resonances (leaky modes) are poles on the second Riemann sheet, reached by continuing through the cut. [Module 03](../03-one-dimensional-systems/README.md) and [Module 09](../09-scattering-theory/README.md) develop this, together with Dyson's equation $G = G_0 + G_0VG$, which builds $G$ from $G_0$ and is the origin of the Born series.

Quantum field theory uses a third prescription, Feynman's, which propagates positive-frequency components forward in time and negative-frequency components backward. A single non-relativistic particle has no negative-frequency branch (Section 3.3), so its Feynman propagator coincides with the retarded one; the distinction first matters in [Module 19](../19-free-quantum-fields/README.md).

## 9. The Gaussian wave packet, solved exactly

Take as initial state a Gaussian of rms width $\sigma_0$ centred at $x_0$, with carrier momentum $p_0$:

$$
\psi(x,0) = \frac{1}{(2\pi\sigma_0^2)^{1/4}}\exp\left[-\frac{(x-x_0)^2}{4\sigma_0^2} + \frac{ip_0(x-x_0)}{\hbar}\right].
\tag{9.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\sigma_0$ | initial standard deviation of $\lvert\psi\rvert^2$ | m |
| $x_0$ | initial mean position | m |
| $p_0$ | mean momentum; $v_0 = p_0/m$ | kg m/s |

Its transform is also Gaussian,

$$
\tilde\psi(p,0) = \left(\frac{2\sigma_0^2}{\pi\hbar^2}\right)^{1/4}\exp\left[-\frac{\sigma_0^2(p-p_0)^2}{\hbar^2} - \frac{ipx_0}{\hbar}\right],
\qquad \sigma_p = \frac{\hbar}{2\sigma_0},
\tag{9.2}
$$

so (9.1) has $\sigma_x\sigma_p = \hbar/2$: it is a minimum-uncertainty state. Multiplying by the phase (7.2) and transforming back is one more Gaussian integral (or apply (8.1); script 04 checks the result both ways). The result is

$$
\psi(x,t) = \frac{1}{(2\pi\sigma_0^2)^{1/4}\sqrt{1+it/t_s}}\exp\left[-\frac{(x-x_0-v_0t)^2}{4\sigma_0^2\,(1+it/t_s)} + \frac{ip_0(x-x_0)}{\hbar} - \frac{ip_0^2t}{2m\hbar}\right],
\tag{9.3}
$$

$$
\lvert\psi(x,t)\rvert^2 = \frac{1}{\sqrt{2\pi}\,\sigma(t)}\exp\left[-\frac{(x-x_0-v_0t)^2}{2\sigma(t)^2}\right],
\qquad
\sigma(t) = \sigma_0\sqrt{1+\left(\frac{t}{t_s}\right)^2},
\tag{9.4}
$$

$$
t_s = \frac{2m\sigma_0^2}{\hbar} .
\tag{9.5}
$$

**Symbols**

- $\sigma(t)$: standard deviation of position at time $t$ (m); $t_s$: spreading time, after which the width has grown by $\sqrt2$ (s).

Reading the solution:

1. **The centre moves at the group velocity** $v_0 = p_0/m$; the carrier phase moves at $v_0/2$.
2. **Spreading is ballistic.** Equation (9.4) is $\sigma^2 = \sigma_0^2 + (\sigma_pt/m)^2$: the initial width and the dispersal of the velocity spread $\sigma_p/m$, added in quadrature. For $t\gg t_s$, $\sigma\simeq\hbar t/2m\sigma_0$. The tighter the initial confinement, the faster the spreading.
3. **The packet becomes chirped.** The local wavenumber is $\partial_x\arg\psi = p_0/\hbar + (x-x_0-v_0t)\,(t/t_s)/[2\sigma(t)^2]$, which for $t\gg t_s$ tends to $m(x-x_0)/\hbar t$. Fast components lead and slow ones trail, as in a dispersed surface-wave train (visible in the real part plotted in the lab figure). The momentum distribution has not changed; $\sigma_x\sigma_p = (\hbar/2)\sqrt{1+(t/t_s)^2}$ grows because position and momentum have become correlated.
4. **It is a Gaussian beam.** With $m/\hbar\to k_0$ and $t\to z$, $t_s\to 2k_0\sigma_0^2 = k_0w_0^2/2$, the Rayleigh range $z_R$ of a beam of waist radius $w_0 = 2\sigma_0$; (9.4) is $w(z) = w_0\sqrt{1+(z/z_R)^2}$; and the phase of $(1+it/t_s)^{-1/2}$, namely $-\tfrac12\arctan(t/t_s)$, is the Gouy phase.
5. **Spreading is reversible.** Unlike diffusion, the evolution is unitary. Conjugating $\psi$, which reverses the chirp, makes the packet contract back to $\sigma_0$.

Worked example 3 evaluates $t_s$ for real systems.

## 10. Ehrenfest's theorem

How do expectation values move? From (6.3) in one dimension, integrating by parts with $\rho$, $j\to0$ at infinity,

$$
\frac{d\langle x\rangle}{dt} = \int x\,\frac{\partial\rho}{\partial t}\,dx = -\int x\,\frac{\partial j}{\partial x}\,dx = \int j\,dx = \frac{\langle p\rangle}{m},
\tag{10.1}
$$

the last step from (6.4) and (7.1) after one more integration by parts. For the momentum, differentiate (7.1) and use $i\hbar\,\partial_t\psi = \hat H\psi$, $-i\hbar\,\partial_t\psi^* = \hat H\psi^*$:

$$
\frac{d\langle p\rangle}{dt} = \int\left[(\hat H\psi^*)\,\partial_x\psi - \psi^*\,\partial_x(\hat H\psi)\right]dx = -\int\psi^*\,\frac{\partial V}{\partial x}\,\psi\,dx = -\left\langle\frac{\partial V}{\partial x}\right\rangle .
\tag{10.2}
$$

The kinetic terms cancel after two integrations by parts, and of the potential terms only the derivative of $V$ survives. Together,

$$
m\,\frac{d^2\langle x\rangle}{dt^2} = -\left\langle\frac{\partial V}{\partial x}\right\rangle .
\tag{10.3}
$$

This is Ehrenfest's theorem (1927). It is exact, and it is not Newton's second law, because the right-hand side is the average of the force over the packet, not the force at the average position. Expanding about $\langle x\rangle$,

$$
\left\langle\frac{\partial V}{\partial x}\right\rangle = V'(\langle x\rangle) + \tfrac12V'''(\langle x\rangle)\,\sigma_x^2 + \dots
\tag{10.4}
$$

**Symbols**

- $V'$, $V'''$: first and third derivatives of $V(x)$ ($\text{J m}^{-1}$, $\text{J m}^{-3}$).

The centroid follows the classical trajectory when the second term is negligible, that is, when the force departs little from a linear function of $x$ across the packet. This is the condition under which a beam follows a ray: the medium must be smooth on the scale of the beam width. For potentials that are at most quadratic (free particle, uniform gravity or electric field, harmonic oscillator) the correction vanishes identically and the centroid is exactly classical for any packet, however wide. Script 02 verifies this for a uniform field and for a parabolic well.

Ehrenfest's theorem says nothing about the phase. In uniform gravity the centroid of every packet falls with acceleration $g$ regardless of mass, yet the phase accumulated depends on $m/\hbar$ and is measurable (worked example 4).

## Worked examples

### Example 1: The Davisson–Germer peak

*Given.* Electrons of kinetic energy 54 eV strike the (111) face of a nickel crystal at normal incidence. Rows of surface atoms are $D = 0.215$ nm apart. A scattering maximum is observed at $\theta = 50°$ from the incident direction.

*Solution.* From (2.2), $\lambda = 1.2264\ \text{nm}/\sqrt{54} = 0.1669$ nm (the relativistic correction is below $10^{-4}$). Electrons of this energy penetrate only a few atomic layers, so the surface acts as a reflection grating: the path difference between waves from adjacent rows is $D\sin\theta$, and the first-order maximum is at $\sin\theta = \lambda/D = 0.776$, $\theta = 50.9°$. Conversely the observed 50° implies $\lambda = D\sin\theta = 0.165$ nm, within 1.3 per cent of $h/p$.

*Comment.* A residual of 1°, in a peak several degrees wide, is within the accuracy of the measurement. It is not a refraction effect: the direction of a beam leaving a surface grating is fixed by conservation of the momentum component parallel to the surface, so $D\sin\theta = \lambda$ holds with the vacuum wavelength whatever happens inside the crystal. Refraction shows up elsewhere. Inside the metal the electron's potential energy is lower by an "inner potential" $V_0$ of order 10 to 15 eV, so its kinetic energy is higher and its wavelength shorter: the crystal has a refractive index $n = \sqrt{1+V_0/E_k}\approx1.09$ for $V_0 = 10$ eV at 54 eV. That shifts the energies at which scattering from successive atomic layers reinforces a given beam, and Davisson and Germer did find their intensity maxima displaced from the positions computed with the vacuum wavelength; Bethe (1928) explained the displacements with the inner potential. Matter-wave optics has Snell's law.

### Example 2: Compton shift of molybdenum $K_\alpha$ radiation

*Given.* $\lambda = 71.07$ pm ($E = hc/\lambda = 17.45$ keV), scattered by graphite through 90° and 135°.

*Solution.* From (1.8), $\Delta\lambda = 2.426$ pm at 90° and $2.426\,(1+0.7071) = 4.142$ pm at 135°. The scattered wavelengths are 73.50 pm and 75.21 pm, fractional shifts of 3.4 and 5.8 per cent, easily resolved by a crystal spectrometer. The electron recoil energy is $hc/\lambda - hc/\lambda'$: 576 eV at 90°, 961 eV at 135°.

*Comment.* The recoil energy far exceeds the 10 eV binding of carbon's valence electrons, so treating them as free and at rest is justified. Compton also saw an unshifted line: when the electron is not ejected the whole atom recoils, and (1.8) with $m_e$ replaced by the mass of a carbon atom gives a shift $4.6\times10^{-5}$ times smaller. For visible light the fractional shift is $\lambda_C/\lambda\sim5\times10^{-6}$, which is why the effect needed X-rays.

### Example 3: How fast do wave packets spread?

*Given.* Gaussian packets of initial width $\sigma_0$ for several objects. *Find* $t_s$ from (9.5) and the width after a stated time from (9.4).

| Object | $m$ (kg) | $\sigma_0$ | $t_s = 2m\sigma_0^2/\hbar$ | Width later |
|---|---|---|---|---|
| Electron localised to an atom | $9.11\times10^{-31}$ | 0.1 nm | $1.7\times10^{-16}$ s | 0.58 mm after 1 ns |
| Neutron | $1.675\times10^{-27}$ | 1 µm | 32 µs | 3.1 cm after 1 s |
| $\text{C}_{60}$ behind a narrow slit | $1.20\times10^{-24}$ | 100 nm | 0.23 ms | 2.0 µm after 4.5 ms (1 m at 220 m/s) |
| 170 kDa sodium cluster | $2.82\times10^{-22}$ | 100 nm | 54 ms | 0.15 µm after 60 ms |
| 1 pg dust grain | $10^{-15}$ | 1 nm | 19 s | 1.4 nm after 19 s |
| 1 g marble | $10^{-3}$ | 1 µm | $1.9\times10^{19}$ s | unchanged |

*Comments.* An electron released from atomic confinement spreads at $\hbar/2m\sigma_0 = 580$ km/s; in matter, potentials hold it. The $\text{C}_{60}$ line explains how a molecule can illuminate several slits of a 100 nm grating coherently: its transverse wavefunction has grown to micrometres by the time it arrives. For the marble $t_s$ is 44 times the age of the universe. The dust grain is the interesting case: 19 s is not long, yet dust grains are never seen to delocalise. The reason is the environment: scattered air molecules and thermal photons record the grain's position and destroy the coherence of the packet long before $t_s$ ([Module 14](../14-open-systems-decoherence/README.md)).

### Example 4: Gravity in the Schrödinger equation — the COW experiment

*Given.* Colella, Overhauser and Werner (1975) split a beam of neutrons of wavelength $\lambda = 0.1445$ nm by Bragg reflection in a perfect silicon crystal at A, redirected the two beams at B and C, and recombined them at D. The paths ABD and ACD enclose a parallelogram of area $A_0 = 10.52\ \text{cm}^2$. Rotating the interferometer by an angle $\phi$ about the incident beam AB raises the parallel segment CD to a height $H\sin\phi$ above AB, where $H$ is the perpendicular distance between the two segments, each of length $\ell$, so $A_0 = \ell H$. *Find* the phase difference between the two paths.

*Solution.* The potential is $V = m_ngz$. A stationary state of energy $E$ has local wavenumber given by $\hbar^2k(z)^2/2m_n + m_ngz = E$, so to first order in the tiny ratio $m_ngz/E$

$$
k(z) = k - \frac{m_n^2g\,z}{\hbar^2k} .
\tag{W4.1}
$$

The sloping segments AC and BD cover the same heights and contribute equally to both paths. The horizontal segments differ: CD is traversed with the smaller wavenumber. The phase difference is $[k - k(H\sin\phi)]\,\ell$:

$$
\Delta\Phi = q\,\sin\phi, \qquad q = \frac{m_n^2g\,\ell H}{\hbar^2k} = \frac{2\pi\lambda\,m_n^2\,g\,A_0}{h^2} = \frac{m_n\,g\,A_0}{\hbar\,v} .
\tag{W4.2}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $k$, $k(z)$ | neutron wavenumber on AB and at height $z$ above it | rad/m |
| $m_n$ | neutron mass, $1.675\times10^{-27}$ | kg |
| $g$ | local gravitational acceleration, 9.800 at Columbia, Missouri | $\text{m s}^{-2}$ |
| $A_0 = \ell H$ | area enclosed by the two paths | $\text{m}^2$ |
| $\phi$ | tilt of the interferometer plane from horizontal | rad |
| $v = h/m_n\lambda$ | neutron speed, 2738 m/s here | m/s |
| $q$ | phase difference for a vertical interferometer plane | rad |

Numerically $q = 59.8$ rad: tilting from horizontal to vertical sweeps 9.5 fringes. The counting rate at D varies as $1+C\cos(q\sin\phi)$ with $C$ the fringe contrast. COW measured $q = 54.3\pm2.0$ rad and attributed the shortfall mainly to bending of the crystal under its own weight as it was tilted. Later experiments measured the bending separately and included the Sagnac phase of the Earth's rotation and corrections from dynamical diffraction in the crystal slabs. The most precise perfect-crystal measurements (Littrell, Allman and Werner 1997) lie about one per cent below theory, with quoted uncertainties several times smaller; that discrepancy had not been conclusively explained when the subject was reviewed by Abele and Leeb (2012). An experiment with very cold neutrons and grating beam splitters, which has no crystal to bend, agrees with theory within its accuracy of one per cent (van der Zouw et al. 2000).

*Comments.* (i) The scales are remarkable. The neutron's kinetic energy is 39 meV; the potential difference between the paths is $m_ngH\approx3$ neV; in the 13 µs spent on a horizontal segment a classical neutron falls 0.8 nm (taking $\ell = 3.5$ cm, $H = 3.0$ cm as an illustrative split of $A_0$). The interferometer converts this into nine fringes because the phase is $V\,t/\hbar$ and $\hbar$ is small. (ii) Mass does not cancel. Classical trajectories in a gravitational field are independent of $m$. The quantum phase is not: $q$ depends on $m_n/\hbar$, the same combination that plays the role of $k_0$ in Section 5. Gravity enters (3.3) as an ordinary potential energy, and this experiment was the first to show it. (iii) Nothing here conflicts with the equivalence principle: the same phase follows in a freely falling frame, where the interferometer accelerates upward.

### Example 5: Wavelength and resolution of an electron microscope

*Given.* A transmission electron microscope at 300 kV with objective-lens spherical aberration coefficient $C_s = 1$ mm.

*Solution.* $E_k/2m_ec^2 = 300/1022 = 0.294$, so relativity matters. From (2.3), $\lambda = 1.969$ pm; the non-relativistic (2.2) gives 2.239 pm, 14 per cent too long. A perfect lens accepting semi-angle $\alpha$ resolves $0.61\lambda/\alpha$. Round magnetic lenses have unavoidable positive spherical aberration (Scherzer 1936), which limits the usable aperture. Balancing diffraction against aberration gives the optimum $\alpha\approx1.41(\lambda/C_s)^{1/4} = 9.4$ mrad and the Scherzer point resolution

$$
d_{\min}\approx0.66\,C_s^{1/4}\lambda^{3/4} = 0.195\ \text{nm}.
$$

**Symbols**

- $C_s$: spherical aberration coefficient (m); $\alpha$: aperture semi-angle (rad); $d_{\min}$: smallest resolvable spacing (m).

*Comment.* The resolution is a hundred wavelengths, set by the lens and not by $\lambda$. Multipole aberration correctors (Haider et al. 1998) brought it to about 50 pm. Electron ptychography, a waveform inversion of recorded diffraction patterns for the specimen's transmission function, reached an instrumental blur below 20 pm in 2021, where thermal vibration of the atoms becomes the limit (Chen et al. 2021). The forward model in that inversion is the multislice algorithm: equation (5.6) with $s$ the depth in the specimen, $\kappa = 1/k$ and $W = V/\hbar v$, obtained from (3.4) by the paraxial step of Section 5.

## Applications

**Electron microscopy and diffraction.** Example 5. Low-energy electron diffraction, the descendant of Davisson–Germer, determines surface structures; transmission microscopy images crystal structures and defects in minerals down to single atomic columns.

**Neutron optics and interferometry.** Thermal neutrons have wavelengths matched to interatomic spacings and energies matched to phonons, which makes neutron scattering the standard probe of lattice dynamics and of hydrogen positions in minerals. Perfect-crystal interferometers (Rauch, Treimer and Bonse 1974) made the neutron's phase measurable: the gravitational phase of Example 4; the Sagnac phase due to the Earth's rotation, of order a radian for a $10\ \text{cm}^2$ loop (Werner, Staudenmann and Colella 1979); and the sign change of a spin-½ wavefunction under a $2\pi$ rotation ([Module 05](../05-angular-momentum-and-spin/README.md)).

**Atom interferometry and gravimetry.** Replace the crystal by light pulses and the neutron by a cold atom and the COW phase becomes $k_{\text{eff}}\,g\,T^2$, with $k_{\text{eff}}$ the momentum kick of the light divided by $\hbar$ and $T$ the time between pulses (Kasevich and Chu 1991). Free-fall times of a fraction of a second give absolute measurements of $g$ at the level of parts in $10^{9}$ (Peters, Chung and Chu 1999), and field-deployable absolute gravimeters and gradiometers now exist. This is the most direct point of contact between this course and geophysical instrumentation; [Module 17](../17-quantum-metrology-sensing/README.md) treats it in detail.

**Thermal radiation.** The Planck law underlies pyrometry, infrared remote sensing and the determination of the CMB temperature. In microwave radiometry of the Earth $h\nu/k_BT\approx1.6\times10^{-3}$ at 10 GHz and 300 K, so the Rayleigh–Jeans law (1.1) is accurate and radiance is quoted as a "brightness temperature" proportional to it.

**Photoelectric and Compton effects in detectors and logging.** Photomultipliers and photoelectron spectroscopy rest on (1.6). Gamma-gamma density logging rests on Compton scattering: at the 662 keV of a $^{137}\text{Cs}$ source it is the dominant interaction in rock, with a rate proportional to electron density and hence nearly to bulk density, while the photoelectric absorption that takes over below about 100 keV depends steeply on atomic number and gives the lithology-sensitive photoelectric factor.

## Computational lab

Run each script from the repository root, for example `.venv/bin/python modules/01-origins-and-wave-mechanics/code/02_split_step_wave_packets.py`. Each asserts its results against analytic values.

**`01_blackbody_planck_vs_rayleigh_jeans.py`** fits the FIRAS monopole spectrum (43 channels, 68 to 640 GHz) with (1.4) and with (1.1). The Planck fit returns $T = 2.725$ K with $\chi^2 = 45$ for 42 degrees of freedom. The published table is a 2.725 K blackbody plus measured residuals, so $T$ is recovered by construction; the content is that the residuals are within their errors, a few parts in $10^5$ of the peak (error-weighted rms $5\times10^{-5}$). Rayleigh–Jeans fails by a factor of $10^{10}$ in $\chi^2$ even when fitted only to the lowest channels, where $h\nu/k_BT$ is already 1.2. A two-parameter fit recovers $h$ to one part in $10^5$. The fitted $T$ and $h$ are circular for the same reason; the independent checks are the low- and high-frequency limits of (1.2), the Wien roots, (1.5) by quadrature and the photon density, and the script recovers the solar constant from a 5772 K blackbody.

![FIRAS spectrum with Planck and Rayleigh-Jeans fits](figures/blackbody_firas.png)

![Solar spectrum as a 5772 K blackbody](figures/blackbody_sun.png)

**`02_split_step_wave_packets.py`** implements (5.6) once, for the generic equation (5.4), and uses it four ways. (A) A free 0.1 eV electron packet with $\sigma_0 = 2$ nm ($t_s = 69$ fs) agrees with (9.3) to $10^{-12}$; note the chirp in the real part at $3t_s$. The momentum width stays at $\hbar/2\sigma_0$ while $\sigma_x\sigma_p$ grows to $\sqrt{10}\,\hbar/2$, and propagating the conjugated wavefunction for another $3t_s$ returns the initial packet to $10^{-13}$. (B) In a uniform field of 10 V/µm the centroid follows the classical parabola, the width equals the free one, and the density is the same with 10 steps as with 300. (C) In a 10 meV parabolic well the centroid oscillates classically, the width breathes, and the error falls as $\Delta t^2$. (D) Called with $\kappa = 1/k_0$, the same function propagates a 100 Hz acoustic beam in water and reproduces $w(z) = w_0\sqrt{1+(z/z_R)^2}$ and the Gouy phase $-\tfrac12\arctan(z/z_R)$; against the exact one-way operator (5.5) it agrees to $10^{-3}$ for a 100 m waist and shows a clear phase error for a 10 m waist. *Try:* a low-velocity channel $n(x)$ and find its trapped modes; a barrier and watch tunnelling (the subject of [Module 03](../03-one-dimensional-systems/README.md)).

![Free Gaussian packet, width versus time, and convergence of the splitting](figures/split_step_gaussian.png)

![Electron packet in time and acoustic beam in range from the same solver](figures/paraxial_identity.png)

**`03_double_slit_buildup.py`** propagates a 600 eV electron from two 62 nm slits with the Fresnel kernel (8.3), confirms the far-field formula (8.5), then draws single detections from $\lvert\psi\rvert^2$. With 7 electrons there is nothing to see; by 6235, the number in the published build-up, the fringes are plain. It checks that the interference term integrates to zero (interference moves probability, it creates none) and that a histogram of $2\times10^5$ events is statistically consistent with (8.5). The slit-to-detector distance is not given in the paper; 0.24 m is assumed. *Try:* add a random phase between the slits on each shot and watch the fringes disappear; this is a first model of decoherence.

![Double-slit pattern building up from single electron detections](figures/double_slit_buildup.png)

**`04_matter_wave_scales_and_cow.py`** computes the matter-wave, Compton, microscope and spreading numbers quoted in this module from CODATA constants and asserts them, evaluates the COW phase (W4.2) against the exact $k(z)$, verifies (8.2), (9.3) and (6.3) symbolically, and checks the energy-domain Green's function (8.8) by numerical integration at complex energy. The tilt-scan panel is simulated, not data. *Try:* add the Sagnac phase $2m_n\boldsymbol{\Omega}\cdot\mathbf{A}_0/\hbar$ for your latitude.

![de Broglie wavelength versus mass, and a simulated COW tilt scan](figures/matter_wave_scales_cow.png)

## Common pitfalls

- **Treating $\psi$ as a physical wave in space.** It works for one particle and fails for two. $\psi$ is a probability amplitude on configuration space.
- **"The electron is smeared out."** Detection is always of a whole electron at a point. What spreads is the amplitude for where that point will be.
- **Reading meaning into the phase velocity.** $v_p = v/2$ (or $c^2/v$) depends on the zero of energy. Use the group velocity.
- **Confusing spreading with diffusion.** Wave-packet spreading is unitary and reversible; diffusion is neither. The two equations differ by a factor of $i$, and that factor is everything.
- **Mixing the two wave analogies.** Time-dependent Schrödinger ↔ paraxial equation, with $t\leftrightarrow z$. Time-independent Schrödinger ↔ Helmholtz equation, with $\sqrt{E-V}\leftrightarrow$ index. A potential well is a low-velocity region in both, but the dictionaries are different.
- **Carrying sign conventions across unexamined.** The $+i\hbar$ in (3.3) goes with $e^{-i\omega t}$ ([notation](../notation.md)). A propagator written for $e^{+i\omega t}$ is the complex conjugate of ours and runs backward in time if used with (3.3).
- **Using (2.2) at high voltage.** At 100 kV the non-relativistic wavelength is 5 per cent off; at 300 kV, 14 per cent.
- **"The photoelectric effect proves photons exist."** It proves quantised energy exchange (Section 1.2).
- **"Ehrenfest's theorem means averages behave classically."** Only when the force is nearly linear in $x$ across the packet, (10.4).
- **Reading (7.3) as a statement about measurement disturbance.** As derived here it is a property of any state: the position and momentum distributions are Fourier-conjugate.

## Summary

| Equation | Meaning |
|---|---|
| $u_\nu = \dfrac{8\pi h\nu^3}{c^3}\dfrac{1}{e^{h\nu/k_BT}-1}$ | Planck spectrum; mode energies come in units of $h\nu$ |
| $K_{\max} = h\nu-\phi$ | Light transfers energy in quanta $h\nu$ |
| $\lambda'-\lambda = \dfrac{h}{m_ec}(1-\cos\theta)$ | Light quanta carry momentum $h/\lambda$ |
| $E = \hbar\omega,\ \mathbf{p} = \hbar\mathbf{k}$ | de Broglie relations for all particles |
| $i\hbar\,\partial_t\psi = -\dfrac{\hbar^2}{2m}\nabla^2\psi + V\psi$ | Schrödinger equation; from $\hbar\omega = \hbar^2k^2/2m+V$ |
| $v_g = \hbar k/m = 2v_p$ | Group velocity is the particle velocity; vacuum is dispersive |
| $i\,\partial_zu = -\dfrac{1}{2k_0}\partial_x^2u + \dfrac{k_0}{2}(1-n^2)u$ | Paraxial wave equation: the same equation with $t\to z$, $\hbar/m\to1/k_0$ |
| $dP = \lvert\psi\rvert^2d^3x$ | Born rule |
| $\partial_t\rho+\nabla\cdot\mathbf{j} = 0,\ \mathbf{j} = \dfrac{\hbar}{m}\operatorname{Im}(\psi^*\nabla\psi)$ | Probability is locally conserved |
| $\hat p = -i\hbar\,\partial_x,\ [\hat x,\hat p] = i\hbar$ | Momentum in the position representation |
| $K = \sqrt{\dfrac{m}{2\pi i\hbar t}}\,e^{im(x-x')^2/2\hbar t}$ | Free propagator; the Fresnel kernel |
| $\lvert\psi(x,t)\rvert^2\to\dfrac{m}{t}\lvert\tilde\psi(mx/t)\rvert^2$ | Far field measures the momentum distribution |
| $G_0(x,x';E) = \dfrac{m}{i\hbar^2k}\,e^{ik\lvert x-x'\rvert}$ | Retarded energy-domain Green's function: $2m/\hbar^2$ times the outgoing Helmholtz Green's function |
| $\sigma(t) = \sigma_0\sqrt{1+(t/t_s)^2},\ t_s = 2m\sigma_0^2/\hbar$ | Gaussian packet spreading; Rayleigh range in time |
| $m\,\dfrac{d^2\langle x\rangle}{dt^2} = -\langle\partial_xV\rangle$ | Ehrenfest's theorem |
| $\Delta\Phi = \dfrac{m\,g\,A_0}{\hbar v}\sin\phi$ | Gravitational phase in a matter-wave interferometer |

## Further reading

**Textbooks**

- D. J. Griffiths and D. F. Schroeter, *Introduction to Quantum Mechanics*, 3rd ed. (Cambridge, 2018), chapters 1 and 2 (the free particle is section 2.4; the Gaussian packet is a problem there).
- C. Cohen-Tannoudji, B. Diu and F. Laloë, *Quantum Mechanics*, vol. 1, chapter I and its complements (including the Gaussian packet and its spreading).
- R. P. Feynman, R. B. Leighton and M. Sands, *The Feynman Lectures on Physics*, vol. III, chapters 1 to 3.
- J. J. Sakurai and J. Napolitano, *Modern Quantum Mechanics*, section 2.7 (gravity in quantum mechanics and the COW experiment).
- D. J. Tannor, *Introduction to Quantum Mechanics: A Time-Dependent Perspective* (University Science Books, 2007), for wave packets and the split-operator method.
- M. Longair, *Quantum Concepts in Physics* (Cambridge, 2013), for the history told with the physics.
- H. Rauch and S. A. Werner, *Neutron Interferometry*, 2nd ed. (Oxford, 2015).
- F. B. Jensen, W. A. Kuperman, M. B. Porter and H. Schmidt, *Computational Ocean Acoustics*, 2nd ed. (Springer, 2011), chapter 6 (parabolic equations); J. F. Claerbout, *Imaging the Earth's Interior* (Blackwell, 1985).

**Papers**

- R. A. Millikan, Phys. Rev. 7, 355 (1916); A. H. Compton, Phys. Rev. 21, 483 (1923); C. Davisson and L. H. Germer, Phys. Rev. 30, 705 (1927).
- E. Schrödinger, "An undulatory theory of the mechanics of atoms and molecules", Phys. Rev. 28, 1049 (1926).
- P. Grangier, G. Roger and A. Aspect, Europhys. Lett. 1, 173 (1986).
- P. G. Merli, G. F. Missiroli and G. Pozzi, "On the statistical aspect of electron interference phenomena", Am. J. Phys. 44, 306 (1976).
- A. Tonomura, J. Endo, T. Matsuda, T. Kawasaki and H. Ezawa, "Demonstration of single-electron buildup of an interference pattern", Am. J. Phys. 57, 117 (1989).
- R. Bach, D. Pope, S.-H. Liou and H. Batelaan, "Controlled double-slit electron diffraction", New J. Phys. 15, 033018 (2013); arXiv:1210.6243.
- M. Arndt et al., "Wave–particle duality of C60 molecules", Nature 401, 680 (1999).
- Y. Y. Fein et al., "Quantum superposition of molecules beyond 25 kDa", Nat. Phys. 15, 1242 (2019).
- S. Pedalino, B. E. Ramírez-Galindo, R. Ferstl, K. Hornberger, M. Arndt and S. Gerlich, "Probing quantum mechanics with nanoparticle matter-wave interferometry", Nature 649, 866 (2026); arXiv:2507.21211.
- K. Hornberger, S. Gerlich, P. Haslinger, S. Nimmrichter and M. Arndt, "Colloquium: Quantum interference of clusters and molecules", Rev. Mod. Phys. 84, 157 (2012).
- R. Colella, A. W. Overhauser and S. A. Werner, "Observation of gravitationally induced quantum interference", Phys. Rev. Lett. 34, 1472 (1975).
- S. A. Werner, J.-L. Staudenmann and R. Colella, Phys. Rev. Lett. 42, 1103 (1979) (Sagnac phase of the Earth's rotation); J.-L. Staudenmann, S. A. Werner, R. Colella and A. W. Overhauser, Phys. Rev. A 21, 1419 (1980) (gravity and rotation together).
- K. C. Littrell, B. E. Allman and S. A. Werner, Phys. Rev. A 56, 1767 (1997) (the most precise COW-type measurements); G. van der Zouw et al., Nucl. Instrum. Methods A 440, 568 (2000) (very cold neutrons, grating interferometer).
- H. Abele and H. Leeb, "Gravitation and quantum interference experiments with neutrons", New J. Phys. 14, 055010 (2012); arXiv:1207.2953 (review, with a table of all COW-type results).
- M. Kasevich and S. Chu, Phys. Rev. Lett. 67, 181 (1991) (atom interferometry with light pulses); A. Peters, K. Y. Chung and S. Chu, Nature 400, 849 (1999) (atom-interferometer gravimetry).
- D. J. Fixsen et al., Astrophys. J. 473, 576 (1996) (FIRAS spectrum); D. J. Fixsen, Astrophys. J. 707, 916 (2009) (CMB temperature).
- R. H. Hardin and F. D. Tappert, SIAM Rev. 15, 423 (1973); M. D. Feit, J. A. Fleck and A. Steiger, J. Comput. Phys. 47, 412 (1982).
- J. Gazdag, Geophysics 43, 1342 (1978) (phase-shift migration); P. L. Stoffa et al., Geophysics 55, 410 (1990) (split-step Fourier migration).
- M. Haider et al., "Electron microscopy image enhanced", Nature 392, 768 (1998) (aberration correction); Z. Chen et al., "Electron ptychography achieves atomic-resolution limits set by lattice vibrations", Science 372, 826 (2021).
- M. Bild et al., "Schrödinger cat states of a 16-microgram mechanical oscillator", Science 380, 274 (2023).
