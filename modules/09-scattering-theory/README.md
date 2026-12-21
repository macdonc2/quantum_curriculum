# Module 09: Scattering theory

## Overview

Almost everything known about the structure of matter below the resolution of a microscope was learned by throwing something at it and recording where the pieces went. Rutherford found the nucleus this way, Hofstadter measured its size, von Laue and the Braggs found the atomic arrangement of crystals, and the mass and width of every unstable particle in the tables come from a peak in a cross section. Scattering theory is the link between what a detector counts and the Hamiltonian that caused it.

For this reader most of the mathematics is already in hand. The time-independent Schrödinger equation is a Helmholtz equation, its integral form (the Lippmann–Schwinger equation) is the integral equation of seismic scattering with the same Green's function, the Born approximation is single scattering, and the exact inverse theory of Gel'fand, Levitan and Marchenko is the direct ancestor of Marchenko imaging. The module therefore moves quickly through the shared machinery and spends its time on what is new: cross sections as probabilities, the unitarity of the S-matrix and what it forces (the optical theorem, the unitarity limit), the low-energy universality expressed by the scattering length, and the analytic structure that ties bound states, virtual states and resonances together as poles of one function.

**Prerequisites.** [Module 03](../03-one-dimensional-systems/README.md) (transfer and scattering matrices, the 1D Green's function, resonant tunnelling), [Module 05](../05-angular-momentum-and-spin/README.md) (spherical harmonics), [Module 06](../06-central-potentials-hydrogen/README.md) (radial equation, spherical Bessel functions, reduced mass), [Module 07](../07-approximation-methods/README.md) (WKB). The golden rule of [Module 08](../08-time-dependent-dynamics/README.md) is used once, in Section 8.3.

**Learning objectives.** After this module you will be able to

- define differential and total cross sections and compute count rates, attenuation lengths and mean free paths from them;
- derive the Lippmann–Schwinger equation from the Helmholtz Green's function, state what the $i\epsilon$ prescription selects, and read off the scattering amplitude;
- compute Born amplitudes and form factors, state quantitatively when the Born approximation and the Born series fail, and translate each statement into seismic imaging;
- expand in partial waves, compute phase shifts analytically and numerically, and use the optical theorem and the unitarity limit;
- characterise low-energy scattering by a scattering length and effective range and relate them to shallow bound and virtual states;
- recognise a resonance in a phase shift, extract its energy, width, lifetime and time delay, and identify it with a pole of the S-matrix and with a leaky mode;
- explain a Feshbach resonance as a discrete state coupled to a continuum and use the formula for the scattering length near one;
- state what is special about Coulomb scattering and why the Rutherford formula is exact;
- derive the Marchenko equation on the line, solve it in simple cases, and explain what Marchenko imaging borrows from it.

## Bridge from wave physics

Write the stationary Schrödinger equation for a particle of energy $E=\hbar^2k^2/2m$ as

$$
\bigl(\nabla^2+k^2\bigr)\psi(\mathbf r)=U(\mathbf r)\,\psi(\mathbf r),\qquad U(\mathbf r)=\frac{2m}{\hbar^2}V(\mathbf r). \tag{0.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $m$ | mass of the particle, or the reduced mass of a two-body system ([Module 06](../06-central-potentials-hydrogen/README.md), Section 1.1) | kg |
| $k$ | wavenumber of the free particle, $k=\sqrt{2mE}/\hbar$ | rad/m |
| $V(\mathbf r)$ | potential energy; assumed to vanish faster than $1/r$ at large $r$ except in Section 9 | J |
| $U(\mathbf r)$ | reduced potential | $\text{m}^{-2}$ |

The constant-density acoustic equation at angular frequency $\omega$, $(\nabla^2+\omega^2/c^2(\mathbf r))p=0$, has the same form with $k=\omega/c_0$ and $U=k^2\,[1-c_0^2/c^2(\mathbf r)]$ for a reference speed $c_0$. Everything in Sections 1–3 follows from (0.1) alone and so holds for both.

| Quantum scattering | Seismic or acoustic scattering | Where the map fails |
|---|---|---|
| Reduced potential $U(\mathbf r)$ | $k^2\,[1-c_0^2/c^2(\mathbf r)]$ | $U$ does not depend on energy; the acoustic "potential" grows as $\omega^2$ |
| Lippmann–Schwinger equation (2.3) | Integral equation for the total field in terms of the background Green's function | None |
| Born approximation; Born series | Single scattering; multiple-scattering series (internal multiples) | Convergence conditions differ because of the $\omega^2$ |
| $f_B\propto\tilde U(\mathbf k'-\mathbf k)$ | Fourier diffraction theorem; Ewald sphere; wavenumber illumination | None |
| Form factor of a charge distribution | Far-field radiation pattern of a finite source; array response | None |
| Distorted-wave Born approximation | Born scattering about a smooth background model | None |
| Partial wave $\ell$, impact parameter $b=(\ell+\tfrac12)/k$ | Spherical-harmonic degree, ray parameter $p=(\ell+\tfrac12)/\omega$ | None (the Jeans relation of [Module 07](../07-approximation-methods/README.md)) |
| Phase shift $2\delta_\ell$; deflection angle $\Theta=2\,d\delta_\ell/d\ell$ | $\omega\,[\tau(p)-\tau_{\rm free}(p)]$, the delay time relative to a homogeneous reference; angular distance $\Delta(p)=-d\tau/dp=\pi-\Theta$ | Exact only in the WKB limit |
| Optical theorem | Forward-scattering (extinction) theorem; scattering attenuation | None |
| Resonance $E_r-i\Gamma/2$; $Q=E_r/\Gamma$ | Leaky mode with complex eigenfrequency; $Q=\omega_r/2\gamma$ | Anelastic $Q$ is absorption, not radiation |
| Wigner time delay $2\hbar\,d\delta/dE$ | Group delay $d\phi/d\omega$ of a reflection response | None |
| Unitarity and reciprocity of $S$ | Energy conservation; source–receiver reciprocity | Absorption breaks unitarity in both |
| Eikonal phase $\chi(b)$ | Straight-ray phase delay, phase screen | See below |
| Marchenko equation | Marchenko equation of data-driven focusing | None in one dimension |

Three differences matter throughout.

*Energy dependence.* The quantum potential is fixed and $k^2$ grows with energy, so the scatterer becomes relatively weaker: $U/k^2=V/E\to0$. In acoustics $U/k^2=1-c_0^2/c^2$ is the same at all frequencies. The Born approximation for a quantum potential therefore always becomes accurate at high energy (the accumulated phase error across a scatterer of size $a$ is $Ua/2k$, falling as $1/k$), whereas for a velocity anomaly the phase error $k\,a\,(1-c_0^2/c^2)/2$ grows with frequency. This is why cycle skipping is a high-frequency disease in waveform inversion and has no counterpart in the high-energy scattering of a particle by a fixed potential.

*What is measured.* A particle detector counts. It measures $\lvert f\rvert^2$ and loses the phase of the scattered wave, except through interference with another amplitude. A seismometer records the wavefield itself. Diffraction crystallography has a "phase problem" for this reason; reflection seismology does not. The exact inverse methods of Section 12 need the phase, which is why they have found more use in geophysics than in nuclear physics.

*What is conserved.* $\lvert\psi\rvert^2$ is a probability density, and its conservation (unitarity) is exact for a real potential. Loss is modelled by a complex potential, and then describes particles leaving the channel being observed, for example by reacting, not a dissipation of energy into heat.

## 1. Cross sections and the stationary scattering state

### 1.1 Cross sections

A uniform beam with flux $J_{\rm inc}$ (particles per unit area per unit time) falls on a single target. A detector subtending solid angle $d\Omega$ in the direction $(\theta,\phi)$ counts $dN$ particles per unit time. The **differential cross section** is the ratio

$$
\frac{d\sigma}{d\Omega}(\theta,\phi)=\frac{1}{J_{\rm inc}}\frac{dN}{d\Omega},\qquad \sigma=\int\frac{d\sigma}{d\Omega}\,d\Omega . \tag{1.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $J_{\rm inc}$ | incident flux | $\text{m}^{-2}\,\text{s}^{-1}$ |
| $dN$ | count rate into $d\Omega$, per target particle | $\text{s}^{-1}$ |
| $\theta,\phi$ | polar and azimuthal scattering angles, measured from the beam direction | rad |
| $d\sigma/d\Omega$ | differential cross section | $\text{m}^2\,\text{sr}^{-1}$ |
| $\sigma$ | total cross section; 1 barn (b) $=10^{-28}\ \text{m}^2=100\ \text{fm}^2$ | $\text{m}^2$ |

$\sigma$ is the area of beam whose particles are removed by one target. For a slab of $n$ independent targets per unit volume the beam intensity falls as $e^{-n\sigma x}$, so the mean free path is $1/n\sigma$. That is the same statement as the scattering attenuation of a seismic wave by a distribution of small heterogeneities. "Independent" hides two assumptions: the targets are far enough apart that each sees the unperturbed beam, and their scattered waves add incoherently. Section 4.3 treats the opposite case of a crystal, where they add coherently.

Two bodies interacting through $V(\mathbf r_1-\mathbf r_2)$ reduce to one body of reduced mass $m$ scattering from a fixed centre. Cross sections and angles are then those of the centre-of-mass frame; converting to the laboratory frame is kinematics and is not pursued here.

### 1.2 The stationary scattering state

A steady beam is described by a solution of (0.1) consisting of an incident plane wave and an outgoing spherical wave,

$$
\psi_{\mathbf k}^{(+)}(\mathbf r)\ \xrightarrow{\ r\to\infty\ }\ e^{i\mathbf k\cdot\mathbf r}+f(\mathbf k',\mathbf k)\,\frac{e^{ikr}}{r},\qquad \mathbf k'=k\,\hat{\mathbf r}. \tag{1.2}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\psi_{\mathbf k}^{(+)}$ | stationary scattering state with outgoing-wave boundary condition | dimensionless with this normalisation |
| $\mathbf k$ | incident wavevector | rad/m |
| $\mathbf k'$ | wavevector of the scattered particle, of magnitude $k$ (elastic scattering), pointing to the detector | rad/m |
| $f(\mathbf k',\mathbf k)$ | scattering amplitude; written $f(\theta)$ for a central potential | m |

With the time factor $e^{-iEt/\hbar}$ of the notation page, $e^{ikr}/r$ is outgoing. The state is not normalisable; like a monochromatic plane wave it is the limit of a wave packet much longer than any length in the problem, and the beam flux is carried by the first term.

The probability current $\mathbf j=(\hbar/m)\,\mathrm{Im}(\psi^*\nabla\psi)$ of [Module 01](../01-origins-and-wave-mechanics/README.md) is $\hbar\mathbf k/m$ for the incident wave and $(\hbar k/m)\lvert f\rvert^2\hat{\mathbf r}/r^2$ for the scattered wave. The rate into a detector of area $r^2d\Omega$ is therefore $(\hbar k/m)\lvert f\rvert^2d\Omega$, and dividing by the incident flux gives

$$
\frac{d\sigma}{d\Omega}=\lvert f(\mathbf k',\mathbf k)\rvert^2 . \tag{1.3}
$$

The interference between the two terms of (1.2) has been dropped. Away from the forward direction it is absent because a real beam has a finite width and the detector sits outside it. In the forward direction it cannot be dropped: it is what removes flux from the beam, and Section 5.2 shows that it fixes $\sigma$ in terms of $f(\mathbf k,\mathbf k)$.

## 2. The Green's function and the Lippmann–Schwinger equation

### 2.1 The Helmholtz Green's function

Treat the right-hand side of (0.1) as a source. The Green's function satisfies

$$
\bigl(\nabla^2+k^2\bigr)G_0(\mathbf r,\mathbf r')=\delta^3(\mathbf r-\mathbf r'),\qquad
G_0^{(\pm)}(\mathbf r,\mathbf r')=-\frac{e^{\pm ik\lvert\mathbf r-\mathbf r'\rvert}}{4\pi\lvert\mathbf r-\mathbf r'\rvert}. \tag{2.1}
$$

**Symbols**

- $G_0^{(\pm)}$: free Green's function with outgoing ($+$) or incoming ($-$) waves; units $\text{m}^{-1}$. Much of the seismological literature puts $-\delta$ on the right, which removes the minus sign.

This is the function you already use. It is worth deriving once in the way that generalises. In Fourier space $G_0=\int d^3q\,(2\pi)^{-3}\,e^{i\mathbf q\cdot\mathbf R}/(k^2-q^2)$ with $\mathbf R=\mathbf r-\mathbf r'$, and the angular integral leaves

$$
G_0(R)=\frac{1}{4\pi^2 iR}\int_{-\infty}^{\infty}\frac{q\,e^{iqR}}{k^2-q^2}\,dq .
$$

**Symbols**

- $\mathbf q$, $q$: Fourier (wavevector) variable conjugate to $\mathbf R$, rad/m. $R=\lvert\mathbf r-\mathbf r'\rvert$: source–receiver distance, m.

The integrand has poles on the path of integration at $q=\pm k$, and the integral means nothing until they are displaced. Replace $k^2\to k^2+i\epsilon$ with $\epsilon\to0^+$: the poles move to $q=\pm(k+i\epsilon/2k)$, closing in the upper half-plane picks up $q=+k$, and the result is $G_0^{(+)}$. The opposite sign gives $G_0^{(-)}$, and the principal value gives the standing wave $-\cos(kR)/4\pi R$. (The Feynman prescription of relativistic field theory, which is retarded for positive frequencies and advanced for negative ones, is not a fourth choice here: $\hat H_0$ has only positive energies, and for those it coincides with the retarded one. It becomes distinct in [Module 19](../19-free-quantum-fields/README.md).)

The prescription has three equivalent readings. (i) It is the Sommerfeld radiation condition. (ii) It is causality: $E+i\epsilon$ makes the transform $\int_0^\infty e^{i(E+i\epsilon)t/\hbar}(\dots)\,dt$ over the response *after* the source converge, exactly as for the retarded function of [Module 03](../03-one-dimensional-systems/README.md), Section 5.4. (iii) It is an infinitesimal absorption that makes the outgoing wave the one that decays. In operator form,

$$
\hat G_0^{(\pm)}(E)=\frac{1}{E-\hat H_0\pm i\epsilon},\qquad \langle\mathbf r\vert\hat G_0^{(\pm)}(E)\vert\mathbf r'\rangle=\frac{2m}{\hbar^2}\,G_0^{(\pm)}(\mathbf r,\mathbf r') . \tag{2.2}
$$

**Symbols**

- $\hat H_0=\hat{\mathbf p}^2/2m$: free Hamiltonian, J. $\hat G_0^{(\pm)}(E)$: free resolvent, retarded ($+$) or advanced ($-$); its position kernel has units $\text{J}^{-1}\,\text{m}^{-3}$. $\epsilon$: positive infinitesimal energy, J.

The resolvent $(z-\hat H_0)^{-1}$ is analytic in the complex energy $z$ except on the spectrum of $\hat H_0$, the positive real axis, where it has a branch cut: $G_0^{(+)}$ and $G_0^{(-)}$ are its values just above and just below. Their difference is $-2\pi i\,\delta(E-\hat H_0)$, whose trace is $-2\pi i$ times the density of states.

### 2.2 The integral equation

The solution of (0.1) that reduces to the plane wave $\phi_{\mathbf k}=e^{i\mathbf k\cdot\mathbf r}$ when $U=0$ and contains only outgoing scattered waves is

$$
\psi_{\mathbf k}^{(+)}(\mathbf r)=\phi_{\mathbf k}(\mathbf r)+\int G_0^{(+)}(\mathbf r,\mathbf r')\,U(\mathbf r')\,\psi_{\mathbf k}^{(+)}(\mathbf r')\,d^3r',
\qquad
\lvert\psi^{(+)}\rangle=\lvert\phi\rangle+\hat G_0^{(+)}\hat V\,\lvert\psi^{(+)}\rangle . \tag{2.3}
$$

**Symbols**

- $\phi_{\mathbf k}$, $\lvert\phi\rangle$: incident plane wave, a solution of the free equation; dimensionless with the normalisation of (1.2). $\hat V$: potential-energy operator, J.

This is the **Lippmann–Schwinger equation**. It is the differential equation and the boundary condition in one statement. In the far field $\lvert\mathbf r-\mathbf r'\rvert\approx r-\hat{\mathbf r}\cdot\mathbf r'$, so $G_0^{(+)}\to-(e^{ikr}/4\pi r)\,e^{-i\mathbf k'\cdot\mathbf r'}$, and comparison with (1.2) gives an exact expression for the amplitude:

$$
f(\mathbf k',\mathbf k)=-\frac{1}{4\pi}\int e^{-i\mathbf k'\cdot\mathbf r'}\,U(\mathbf r')\,\psi_{\mathbf k}^{(+)}(\mathbf r')\,d^3r'
=-\frac{m}{2\pi\hbar^2}\,\langle\phi_{\mathbf k'}\vert\hat V\vert\psi_{\mathbf k}^{(+)}\rangle . \tag{2.4}
$$

Only the wavefunction inside the range of the potential is needed. In seismic language: the scattered field is radiated by secondary sources $U\psi$ located where the medium differs from the reference, and the far field is their Fourier transform evaluated on the outgoing wavevector.

### 2.3 The T-operator, Dyson's equation and the full resolvent

Define $\hat T$ by $\hat V\lvert\psi_{\mathbf k}^{(+)}\rangle=\hat T\lvert\phi_{\mathbf k}\rangle$. Multiplying (2.3) by $\hat V$ gives

$$
\hat T(E)=\hat V+\hat V\,\hat G_0^{(+)}(E)\,\hat T(E),\qquad f(\mathbf k',\mathbf k)=-\frac{m}{2\pi\hbar^2}\,\langle\phi_{\mathbf k'}\vert\hat T(E)\vert\phi_{\mathbf k}\rangle . \tag{2.5}
$$

**Symbols**

- $\hat T(E)$: transition operator, J. Its matrix elements between plane waves $e^{i\mathbf k\cdot\mathbf r}$ have units $\text{J}\,\text{m}^3$. Only the "on-shell" elements with $\lvert\mathbf k'\rvert=\lvert\mathbf k\rvert=\sqrt{2mE}/\hbar$ are observable.

The full resolvent $\hat G(E)=(E-\hat H+i\epsilon)^{-1}$, with $\hat H=\hat H_0+\hat V$, obeys **Dyson's equation**

$$
\hat G=\hat G_0+\hat G_0\hat V\hat G=\hat G_0+\hat G_0\hat T\hat G_0,\qquad \hat T=\hat V+\hat V\hat G\hat V . \tag{2.6}
$$

**Symbols**

- $\hat G(E)$: full retarded resolvent; its kernel $\langle\mathbf r\vert\hat G\vert\mathbf r'\rangle$ is the response at $\mathbf r$ to a point source at $\mathbf r'$ in the presence of the scatterer; $\text{J}^{-1}\,\text{m}^{-3}$.

(The first form follows from the operator identity $A^{-1}=B^{-1}+B^{-1}(B-A)A^{-1}$ with $A=E-\hat H$, $B=E-\hat H_0$.) $\hat G_0\hat T\hat G_0$ is the scattered part of the Green's function: propagate freely to the scatterer, scatter to all orders, propagate freely away.

Inserting the complete set of eigenstates of $\hat H$, bound states and scattering states together, gives the **spectral representation**

$$
\hat G(z)=\sum_n\frac{\lvert\psi_n\rangle\langle\psi_n\rvert}{z-E_n}+\int\frac{d^3k}{(2\pi)^3}\,\frac{\lvert\psi_{\mathbf k}^{(+)}\rangle\langle\psi_{\mathbf k}^{(+)}\rvert}{z-\hbar^2k^2/2m}. \tag{2.7}
$$

**Symbols**

- $z$: complex energy, J; the physical (retarded) function is the limit $z\to E+i\epsilon$. $\lvert\psi_n\rangle$: normalised bound states of $\hat H$, with energies $E_n<0$. $\lvert\psi_{\mathbf k}^{(+)}\rangle$: the scattering states (1.2), which satisfy $\langle\psi_{\mathbf k}^{(+)}\vert\psi_{\mathbf k'}^{(+)}\rangle=(2\pi)^3\delta^3(\mathbf k-\mathbf k')$.

This is the eigenfunction expansion of a Green's function that you know from normal-mode theory, with one difference of emphasis: the continuum is not a nuisance to be discretised away but the part that describes scattering. As a function of complex energy $\hat G(z)$ therefore has the singularities found in one dimension in [Module 03](../03-one-dimensional-systems/README.md), Section 5.4: poles at the bound-state energies with residues $\lvert\psi_n\rangle\langle\psi_n\rvert$, and, from the integral over a continuum of poles, a cut along $E>0$ whose discontinuity is $-2\pi i\,\delta(E-\hat H)$, the spectral density of the continuum. Since $\hat T=\hat V+\hat V\hat G\hat V$, the T-matrix and the scattering amplitude inherit them. A bound state is a pole of the scattering amplitude at an unphysical (negative) energy; a resonance will turn out to be a pole reached by continuing through the cut. Section 8 makes this precise for each partial wave.

## 3. The Born approximation and the Born series

### 3.1 The series

Iterating (2.3) or (2.5) generates the **Born series**

$$
\hat T=\hat V+\hat V\hat G_0^{(+)}\hat V+\hat V\hat G_0^{(+)}\hat V\hat G_0^{(+)}\hat V+\cdots,\qquad
\psi^{(+)}=\phi+G_0^{(+)}U\phi+G_0^{(+)}UG_0^{(+)}U\phi+\cdots \tag{3.1}
$$

The $n$-th term is $n$-fold scattering with free propagation in between: primaries, first-order internal multiples, and so on. Keeping the first term of $\hat T$ (that is, replacing $\psi^{(+)}$ by $\phi$ in (2.4)) is the **first Born approximation**:

$$
f_B(\mathbf k',\mathbf k)=-\frac{1}{4\pi}\int e^{-i\mathbf q\cdot\mathbf r}\,U(\mathbf r)\,d^3r=-\frac{m}{2\pi\hbar^2}\,\tilde V(\mathbf q),
\qquad \mathbf q=\mathbf k'-\mathbf k,\quad q=2k\sin\frac{\theta}{2}. \tag{3.2}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\mathbf q$ | wavevector transfer; $\hbar\mathbf q$ is the momentum given to the particle | rad/m |
| $\tilde V(\mathbf q)$ | Fourier transform $\int V(\mathbf r)e^{-i\mathbf q\cdot\mathbf r}d^3r$ (no $2\pi$ factors) | $\text{J}\,\text{m}^3$ |
| $\theta$ | scattering angle between $\mathbf k$ and $\mathbf k'$ | rad |

For a central potential the angular integral gives

$$
f_B(\theta)=-\frac{1}{q}\int_0^\infty r\,U(r)\,\sin(qr)\,dr . \tag{3.3}
$$

*Example: the Yukawa potential.* For $U(r)=g\,\mu\,e^{-\mu r}/r$,

$$
f_B(\theta)=-\frac{g\,\mu}{q^2+\mu^2}, \tag{3.4}
$$

$$
\sigma_B=2\pi\int_0^\pi\lvert f_B\rvert^2\sin\theta\,d\theta=\frac{\pi}{k^2}\int_0^{4k^2}\frac{g^2\mu^2}{(q^2+\mu^2)^2}\,d(q^2)=\frac{4\pi g^2}{4k^2+\mu^2}. \tag{3.5}
$$

**Symbols**

- $\mu$: inverse range of the potential, $\text{m}^{-1}$. $g$: dimensionless strength; $g>0$ is repulsive. $\sigma_B$: total cross section in the first Born approximation, $\text{m}^2$. In terms of $V(r)=V_0\,e^{-\mu r}/(\mu r)$, $g=2mV_0/\hbar^2\mu^2$.

The amplitude depends on angle and energy only through $q$, which is the signature of single scattering. At $q\ll\mu$ the scattering is isotropic; at $q\gg\mu$ it falls as $q^{-2}$ and is confined to a forward cone $\theta\lesssim\mu/k$.

### 3.2 When it is valid

The approximation replaces $\psi^{(+)}$ by $\phi$ inside the scatterer, so it requires the first-order scattered wave there to be small. Evaluating $\lvert G_0^{(+)}U\phi\rvert$ at the centre of a potential of strength $U_0$ and range $a$ gives two regimes:

$$
\text{low energy }(ka\lesssim1):\ \ \lvert U_0\rvert a^2\ll1,\qquad\qquad
\text{high energy }(ka\gg1):\ \ \frac{\lvert U_0\rvert a}{2k}=\frac{\lvert V_0\rvert a}{\hbar v}\ll1 . \tag{3.6}
$$

**Symbols**

- $U_0=2mV_0/\hbar^2$: typical magnitude of the reduced potential, $\text{m}^{-2}$. $a$: its range, m. $v=\hbar k/m$: particle speed, m/s.

The low-energy condition says the potential is much too weak to bind a state (a square well first binds at $\lvert U_0\rvert a^2=\pi^2/4$). The high-energy condition says that the phase accumulated by a ray crossing the potential, relative to free propagation, is small. That phase is what the eikonal approximation of Section 11 keeps to all orders. For a quantum potential the condition always holds at sufficiently high energy. For the acoustic problem the same quantity is $ka\,\lvert1-c_0^2/c^2\rvert/2$ and grows with frequency.

Script `02` tests these statements on the Yukawa potential (Figure 2a). For $\lvert g\rvert=0.2$ the Born total cross section is within 25 % at all energies. For $g=-1.5$ it is low by a factor of 43 at $k=0.05\mu$, because the attractive Yukawa potential acquires a zero-energy bound state at $g=-1.680$ and the true cross section is diverging towards it. For $g=+3$ it is high by a factor of 5 at low energy. At $k=8\mu$ all cases agree with Born to within $0.02\lvert g\rvert$.

### 3.3 Convergence of the series, and unitarity

The Born series is a Neumann series and converges when every eigenvalue of the kernel $G_0^{(+)}U$ has modulus below one. At zero energy the kernel is real, and it has an eigenvalue $\eta$ exactly when the rescaled potential $U/\eta$ has a zero-energy bound state (the eigenfunction satisfies $\psi=\eta^{-1}G_0U\psi$, the homogeneous Lippmann–Schwinger equation for $U/\eta$). An eigenvalue of modulus one or more therefore corresponds to a scale factor $\lambda=1/\eta$ of modulus at most one. Hence the criterion: *the series converges at $E=0$ if and only if the potential, with its strength scaled by any complex factor of modulus at most one, has no zero-energy bound state* (no zero-energy solution that stays bounded at infinity). For the Yukawa potential the series in $g$ for the scattering length has radius of convergence $1.680$ (script `02`, checks 5 and 6). The singularity lies on the attractive side, yet it destroys convergence for $g=+2.5$ too: the repulsive potential has a perfectly finite scattering length $1.197/\mu$, and the partial sums of its Born series grow geometrically. A series in powers of the scatterer strength knows nothing about the sign of the scatterer.

At high energy the kernel shrinks as $1/k$ and the series converges for any bounded short-range potential. A bound state or resonance, which is a pole of $\hat T$, can never be produced by a finite number of terms.

The first Born amplitude of a real potential satisfies $f_B(\mathbf k',\mathbf k)=f_B(\mathbf k,\mathbf k')^*$, so the forward amplitude $f_B(\mathbf k,\mathbf k)$ is real. The optical theorem (5.7) demands $\mathrm{Im}\,f(\mathbf k,\mathbf k)=k\sigma/4\pi>0$. First-order Born therefore violates conservation of probability: it scatters particles without removing them from the beam. The imaginary part appears at second order, where it equals $k\sigma_B/4\pi$ exactly (check 4 of script `02`). The same defect is familiar in seismology: single-scattering synthetics do not conserve energy.

### 3.4 The correspondence with seismic imaging

Equation (3.2) is the central formula of linearised imaging. One experiment with incident direction $\hat{\mathbf k}$ and receiver direction $\hat{\mathbf k}'$ at wavenumber $k$ measures one Fourier coefficient of the scatterer, at $\mathbf q=\mathbf k'-\mathbf k$.

- **Ewald sphere and resolution.** For fixed $\mathbf k$ the accessible $\mathbf q$ lie on a sphere of radius $k$ centred on $-\mathbf k$. The largest is $2k$ (backscattering), so the finest recoverable wavelength is $\lambda/2$. Small $q$ requires small scattering angles: transmission experiments see the long wavelengths of the medium and reflection experiments the short ones. This is the wavenumber-illumination diagram of exploration seismology and the reason reflection data alone leave a gap at intermediate wavenumbers.
- **Diffraction tomography.** Collecting $\tilde U(\mathbf q)$ over many directions and frequencies and inverting the Fourier transform is diffraction tomography (Devaney 1982; Wu and Toksöz 1987). The Fourier diffraction theorem is (3.2).
- **Born inversion and migration.** Writing the data as a linear operator on the model, $d=L\,U$ with $L$ given by (2.4) with $\psi^{(+)}\to\phi$, migration is the adjoint $L^\dagger d$ and Born inversion is the (weighted) least-squares inverse. With a smooth background in place of free space, $\phi$ and $G_0$ become the background wavefield and Green's function. The quantum name for this is the **distorted-wave Born approximation**: split $U=U_1+U_2$, solve $U_1$ exactly for distorted waves $\chi^{(\pm)}$, and treat $U_2$ to first order, $f\approx f_1-\tfrac{1}{4\pi}\langle\chi_{\mathbf k'}^{(-)}\vert U_2\vert\chi_{\mathbf k}^{(+)}\rangle$.

The failures correspond as well. (i) Second and higher terms of (3.1) are internal multiples; a single-scattering inversion maps them to structure that is not there. (ii) A large accumulated phase, the violation of the second condition in (3.6), is a wrong background velocity. (iii) Strong low-wavenumber scattering violates the first condition; Section 12 and Worked example 5 show that in one dimension the Born inversion then fails at every depth behind the first scatterer, and that the Marchenko equation repairs it exactly.

## 4. Form factors

### 4.1 Rutherford scattering as the limit of Yukawa

A screened Coulomb interaction between charges $Z_1e$ and $Z_2e$ is the Yukawa potential with $g\mu=2mZ_1Z_2e^2/4\pi\varepsilon_0\hbar^2$. Letting the screening length go to infinity in (3.4) gives $f_B=-g\mu/q^2$ and

$$
\frac{d\sigma}{d\Omega}=\left(\frac{Z_1Z_2e^2}{16\pi\varepsilon_0E}\right)^{2}\frac{1}{\sin^4(\theta/2)} . \tag{4.1}
$$

**Symbols**

- $Z_1e,\ Z_2e$: charges of projectile and target, C. $E$: kinetic energy in the centre-of-mass frame, J. $\varepsilon_0$: vacuum permittivity.

This is the **Rutherford formula**. $\hbar$ has cancelled, and the result coincides with the one Rutherford derived in 1911 from classical hyperbolic orbits. Section 9 shows that it is also the exact quantum result, and why the Born derivation had no right to work.

### 4.2 Scattering from an extended charge distribution

Replace the point target by a charge $Z_2e$ spread with normalised density $\rho(\mathbf r)$. The potential is the convolution of $\rho$ with the Coulomb potential, so its Fourier transform is the product of the two transforms, and

$$
\frac{d\sigma}{d\Omega}=\left(\frac{d\sigma}{d\Omega}\right)_{\rm point}\lvert F(\mathbf q)\rvert^2,\qquad F(\mathbf q)=\int\rho(\mathbf r)\,e^{-i\mathbf q\cdot\mathbf r}\,d^3r,\qquad F(0)=1 . \tag{4.2}
$$

**Symbols**

- $\rho(\mathbf r)$: charge density divided by the total charge, $\text{m}^{-3}$. $F(\mathbf q)$: **form factor**, dimensionless.

The cross section is that of a point charge times the squared Fourier transform of the shape. Every array-response and source-finiteness calculation has this structure: the far-field spectrum of an extended earthquake source is the point-source spectrum times the transform of the slip distribution. For a spherical distribution $F(q)=(4\pi/q)\int_0^\infty\rho(r)\sin(qr)\,r\,dr$, and expanding the sine,

$$
F(q)=1-\frac{q^2\langle r^2\rangle}{6}+\frac{q^4\langle r^4\rangle}{120}-\cdots,\qquad \langle r^2\rangle=-6\,\frac{dF}{d(q^2)}\bigg\vert_{q=0}. \tag{4.3}
$$

**Symbols**

- $\langle r^n\rangle=\int r^n\rho\,d^3r$: radial moments of the charge distribution, $\text{m}^n$. $\langle r^2\rangle^{1/2}$ is the rms charge radius.

The slope at the origin gives the rms radius, with no model. Resolving structure of size $R$ needs $q\gtrsim1/R$; for a uniform sphere $F=3j_1(qR)/qR$ has its first zero at $qR=4.493$. Three cases:

- **Nuclei.** Electrons of several hundred MeV have $q$ up to a few $\text{fm}^{-1}$. Hofstadter's measurements at Stanford from 1953 showed that nuclear charge densities are nearly constant inside and fall to zero over a surface layer about 2.4 fm thick, with radius $R\approx1.2\,A^{1/3}$ fm for mass number $A$. Worked example 3 treats $^{208}$Pb.
- **The proton.** Its form factor is close to the dipole $(1+q^2/\Lambda^2)^{-2}$ with $\hbar^2c^2\Lambda^2=0.71\ \text{GeV}^2$, the transform of an exponential density, which gives an rms radius of $\sqrt{12}/\Lambda=0.81$ fm. The measured value is 0.84 fm ([Module 06](../06-central-potentials-hydrogen/README.md), Worked example 4).
- **Atoms.** X-rays scatter from the electron cloud. The atomic form factor is the transform of the electron number density, equal to the number of electrons $Z$ at $q=0$ and falling off at $q\sim1/a_0$.

The first Born approximation is adequate for electrons on light nuclei. For lead, where $Z\alpha=0.60$, the distortion of the electron wave by the nuclear charge fills in the diffraction zeros and shifts them slightly; quantitative analyses use partial waves in the Coulomb field.

### 4.3 Crystals: Laue, Bragg and the structure factor

Let the scatterer be a periodic array, $U(\mathbf r)=\sum_{\mathbf R}U_{\rm cell}(\mathbf r-\mathbf R)$, the sum running over $N$ lattice vectors. Then

$$
f_B(\mathbf q)=-\frac{1}{4\pi}\,\tilde U_{\rm cell}(\mathbf q)\sum_{\mathbf R}e^{-i\mathbf q\cdot\mathbf R},
\qquad
\sum_{\mathbf R}e^{-i\mathbf q\cdot\mathbf R}=\begin{cases}N,&\mathbf q=\mathbf G\\ \approx0,&\text{otherwise.}\end{cases} \tag{4.4}
$$

**Symbols**

- $\mathbf R$: lattice vectors, m. $\mathbf G$: reciprocal-lattice vectors, defined by $e^{i\mathbf G\cdot\mathbf R}=1$ for all $\mathbf R$, rad/m. $N$: number of unit cells illuminated coherently.

Scattering is concentrated in sharp beams at $\mathbf k'-\mathbf k=\mathbf G$ (the **Laue condition**), with intensity proportional to $N^2$ in an angular width proportional to $1/N^{1/3}$. Since $\lvert\mathbf G\rvert=2\pi n/d$ for lattice planes of spacing $d$ and $q=2k\sin(\theta/2)$, the Laue condition is **Bragg's law** $2d\sin\theta_B=n\lambda$ with $\theta_B=\theta/2$ the angle between beam and planes. The lattice sum is the array factor of a three-dimensional antenna array.

The lattice fixes where the beams are; the contents of the cell fix how strong they are. For atoms at positions $\mathbf d_j$ in the cell,

$$
\tilde U_{\rm cell}(\mathbf G)\ \propto\ S_{\mathbf G}=\sum_j f_j(\mathbf G)\,e^{-i\mathbf G\cdot\mathbf d_j}. \tag{4.5}
$$

**Symbols**

- $S_{\mathbf G}$: structure factor. $f_j(\mathbf G)$: scattering strength of atom $j$: the atomic form factor for X-rays, or the scattering length $b_j$ for neutrons (Section 6.3). In both cases the amplitude scattered by one atom is $-f_j$ times a factor common to all the atoms (the classical electron radius and a polarisation factor for X-rays, unity for neutrons), so the overall sign drops out of $\lvert S_{\mathbf G}\rvert^2$; only the relative signs of the $f_j$ within a cell matter, and for neutrons some $b_j$ are negative. $\mathbf d_j$: position of atom $j$ in the unit cell, m.

For a body-centred cubic lattice described with a cubic cell containing identical atoms at $(0,0,0)$ and $(\tfrac12,\tfrac12,\tfrac12)$, $S\propto1+(-1)^{h+k+l}$, so reflections with $h+k+l$ odd are absent. Such systematic absences identify the lattice type; the intensities $\lvert S_{\mathbf G}\rvert^2$ then constrain the atomic positions. Because only $\lvert S_{\mathbf G}\rvert^2$ is measured, the phases needed to invert the Fourier series are missing. This is the **phase problem** of crystallography.

Thermal motion multiplies each $f_j$ by a Debye–Waller factor $e^{-q^2\langle u^2\rangle/6}$, with $\langle u^2\rangle$ the three-dimensional mean-square displacement of the atom: it weakens the beams without broadening them, which is formula (4.3) applied to the smeared position of an atom.

## 5. Partial waves

### 5.1 Phase shifts

For a central potential angular momentum is conserved, and the three-dimensional problem separates into independent radial problems, as in [Module 06](../06-central-potentials-hydrogen/README.md). The plane wave is a superposition of all of them:

$$
e^{ikz}=\sum_{\ell=0}^{\infty}(2\ell+1)\,i^\ell\,j_\ell(kr)\,P_\ell(\cos\theta),\qquad
j_\ell(kr)\ \xrightarrow{\ kr\to\infty\ }\ \frac{e^{i(kr-\ell\pi/2)}-e^{-i(kr-\ell\pi/2)}}{2ikr}. \tag{5.1}
$$

**Symbols**

- $P_\ell$: Legendre polynomial. $j_\ell$: spherical Bessel function. $z=r\cos\theta$ is the beam axis.

Each term is an incoming spherical wave and an outgoing one of equal strength. With the potential present the radial function $u_\ell(r)$ of each partial wave obeys

$$
\frac{d^2u_\ell}{dr^2}+\left[k^2-U(r)-\frac{\ell(\ell+1)}{r^2}\right]u_\ell=0,\qquad u_\ell(0)=0, \tag{5.2}
$$

and beyond the range of $U$ it is a combination of the two free solutions,

$$
u_\ell(r)=kr\bigl[\cos\delta_\ell\;j_\ell(kr)-\sin\delta_\ell\;n_\ell(kr)\bigr]\ \xrightarrow{\ kr\to\infty\ }\ \sin\!\Bigl(kr-\frac{\ell\pi}{2}+\delta_\ell\Bigr). \tag{5.3}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $u_\ell(r)$ | reduced radial function, $r$ times the radial wavefunction | dimensionless here |
| $n_\ell$ | spherical Neumann function, $n_\ell(x)\to-\cos(x-\ell\pi/2)/x$ | dimensionless |
| $\delta_\ell(k)$ | phase shift of partial wave $\ell$ | rad |

The potential cannot change the incoming wave, and because probability is conserved separately in each $\ell$ it cannot change the magnitude of the outgoing wave either. All it can do is shift its phase. Comparing (5.3) with (5.1), the outgoing wave is multiplied by

$$
S_\ell(k)=e^{2i\delta_\ell(k)} . \tag{5.4}
$$

**Symbols**

- $S_\ell$: partial-wave S-matrix element, the ratio of outgoing amplitude with the potential to that without; $\lvert S_\ell\rvert=1$ for a real potential.

This is the three-dimensional version of the reflection coefficient of a half-line: unit modulus, all the information in the phase. An attractive potential shortens the local wavelength and pulls the wave in, $\delta_\ell>0$; a repulsive one pushes it out, $\delta_\ell<0$. Subtracting (5.1) from the full wave leaves a purely outgoing remainder, which is the scattered wave:

$$
f(\theta)=\frac{1}{2ik}\sum_\ell(2\ell+1)\,(S_\ell-1)\,P_\ell(\cos\theta)=\frac1k\sum_\ell(2\ell+1)\,e^{i\delta_\ell}\sin\delta_\ell\,P_\ell(\cos\theta), \tag{5.5}
$$

$$
\sigma=\frac{4\pi}{k^2}\sum_\ell(2\ell+1)\sin^2\delta_\ell . \tag{5.6}
$$

No approximation has been made. The partial cross section is bounded, $\sigma_\ell\le4\pi(2\ell+1)/k^2$: the **unitarity limit**, reached when $\delta_\ell=\pi/2$. No potential, however strong, can scatter more in one partial wave.

### 5.2 The optical theorem

Set $\theta=0$ in (5.5), where $P_\ell=1$, and compare with (5.6):

$$
\sigma_{\rm tot}=\frac{4\pi}{k}\,\mathrm{Im}\,f(0). \tag{5.7}
$$

**Symbols**

- $\sigma_{\rm tot}$: total cross section, everything removed from the beam, $\text{m}^2$; equal to $\sigma$ of (5.6) when the scattering is purely elastic. $f(0)$: forward scattering amplitude $f(\theta=0)$, m.

The total cross section is fixed by the imaginary part of the forward amplitude. The reason is flux conservation: particles removed from the beam are removed by destructive interference between the incident wave and the forward-scattered wave, which is the only place the two overlap. The theorem does not depend on spherical symmetry (Section 10 gives the general form), and it survives absorption. If particles can be lost from the elastic channel, $\lvert S_\ell\rvert<1$ and

$$
\sigma_{\rm el}=\frac{\pi}{k^2}\sum_\ell(2\ell+1)\lvert1-S_\ell\rvert^2,\qquad
\sigma_{\rm abs}=\frac{\pi}{k^2}\sum_\ell(2\ell+1)\bigl(1-\lvert S_\ell\rvert^2\bigr),
$$

**Symbols**

- $\sigma_{\rm el}$, $\sigma_{\rm abs}$: elastic and absorption (reaction) cross sections, $\text{m}^2$; $\sigma_{\rm tot}$ is their sum.

and (5.7) still gives $\sigma_{\rm el}+\sigma_{\rm abs}$. Absorption without elastic scattering is impossible: $S_\ell\ne1$ in both formulas. A perfectly absorbing disc of radius $a\gg1/k$ has $S_\ell=0$ for $\ell<ka$, so $\sigma_{\rm abs}=\sigma_{\rm el}=\pi a^2$: the elastic part is the diffracted wave that forms the shadow. In seismology (5.7) is the forward-scattering theorem behind estimates of scattering attenuation.

### 5.3 Computing phase shifts

Let the potential vanish for $r>R$. Inside, integrate (5.2) outwards from the origin. At $r=R$ only the logarithmic derivative matters, and matching it to (5.3) gives

$$
\tan\delta_\ell=\frac{k\,j_\ell'(kR)-\gamma_\ell\,j_\ell(kR)}{k\,n_\ell'(kR)-\gamma_\ell\,n_\ell(kR)},\qquad
\gamma_\ell=\frac{1}{u_\ell/r}\frac{d(u_\ell/r)}{dr}\bigg\vert_{r=R^-}. \tag{5.8}
$$

**Symbols**

- $\gamma_\ell$: logarithmic derivative of the interior radial wavefunction at the matching radius, $\text{m}^{-1}$. Primes on $j_\ell$, $n_\ell$ denote derivatives with respect to their argument.

For a square well of depth $V_0$ the interior solution is $j_\ell(Kr)$ with $K^2=k^2+K_0^2$, $K_0^2=2mV_0/\hbar^2$, so $\gamma_\ell=Kj_\ell'(KR)/j_\ell(KR)$. For a **hard sphere** of radius $a$ the wavefunction vanishes at $r=a$, $\gamma_\ell\to\infty$, and

$$
\tan\delta_\ell=\frac{j_\ell(ka)}{n_\ell(ka)},\qquad \delta_0=-ka . \tag{5.9}
$$

The s-wave is simply pushed out by $a$. At low energy $\sigma\to4\pi a^2$, four times the geometrical cross-section: a long wave diffracts around the sphere and sees its whole surface. At high energy $\sigma\to2\pi a^2$, twice geometrical: half is reflection, half is the forward diffraction peak that makes the shadow, as in the absorbing disc.

### 5.4 Which partial waves matter

A particle with angular momentum $\hbar(\ell+\tfrac12)$ and momentum $\hbar k$ has impact parameter $b=(\ell+\tfrac12)/k$. If the potential has range $a$, waves with $\ell\gtrsim ka$ are kept out by the centrifugal barrier and their phase shifts are small. At low energy only $\ell=0$ survives, and the scattering is isotropic whatever the shape of the potential. Quantitatively, for a potential of short range,

$$
\delta_\ell(k)\ \propto\ k^{2\ell+1}\qquad(k\to0). \tag{5.10}
$$

This threshold law follows from (5.11) with $j_\ell(kr)\approx(kr)^\ell/(2\ell+1)!!$.

An exact integral formula for the phase shift comes from the Wronskian of $u_\ell$ with the free solution $kr\,j_\ell(kr)$. Using (5.2) for both, $\tfrac{d}{dr}\bigl[kr\,j_\ell\,u_\ell'-(kr\,j_\ell)'u_\ell\bigr]=kr\,j_\ell\,U\,u_\ell$; integrating from 0 to $\infty$ with the asymptotic forms gives $-k\sin\delta_\ell$ on the left, so

$$
\sin\delta_\ell=-\int_0^\infty r\,j_\ell(kr)\,U(r)\,u_\ell(r)\,dr\quad\text{(exact)},\qquad
\tan\delta_\ell\approx-k\int_0^\infty U(r)\,j_\ell^2(kr)\,r^2\,dr\quad\text{(Born)}. \tag{5.11}
$$

The second form replaces $u_\ell$ by the free solution and is the partial-wave projection of (3.2); it is accurate whenever $\delta_\ell$ is small, in particular for all large $\ell$. In practice one computes the low partial waves exactly and the rest from (5.11).

Script `01` integrates (5.2) by the Numerov method for arbitrary $U(r)$ and checks it against (5.8) and (5.9) (Figure 1a).

## 6. Low-energy scattering

### 6.1 Scattering length and effective range

When $ka\ll1$ the wave cannot resolve the potential, and the whole scattering process is summarised by one or two numbers. For $\ell=0$ and a short-range potential,

$$
k\cot\delta_0(k)=-\frac1a+\frac12\,r_e\,k^2+O(k^4). \tag{6.1}
$$

**Symbols**

- $a$: **scattering length**, m; any sign and any magnitude. $r_e$: **effective range**, m; of the order of the range of the potential.

*Derivation (Bethe 1949).* Let $u_k$ be the s-wave solution at wavenumber $k$ and $v_k(r)=\sin(kr+\delta_0)/\sin\delta_0$ its asymptotic form continued to the origin, both normalised so that $u_k\to v_k$ at large $r$; then $v_k(0)=1$ and $v_k'(0)=k\cot\delta_0$. For two wavenumbers, (5.2) gives $(u_1u_2'-u_2u_1')'=(k_1^2-k_2^2)u_1u_2$, and the same for the $v$'s. Integrate both from 0 to $\infty$ and subtract. The upper limits cancel, $u(0)=0$, and the lower limit of the $v$ equation leaves

$$
k_2\cot\delta_0(k_2)-k_1\cot\delta_0(k_1)=(k_2^2-k_1^2)\int_0^\infty\bigl(v_1v_2-u_1u_2\bigr)\,dr .
$$

The integrand vanishes outside the potential, and inside it the functions depend on energy only through $k^2\ll\lvert U\rvert$. Setting $k_1=0$ and neglecting that dependence gives (6.1) with

$$
-\frac1a=\lim_{k\to0}k\cot\delta_0,\qquad r_e=2\int_0^\infty\bigl[v_0^2(r)-u_0^2(r)\bigr]\,dr,\qquad v_0(r)=1-\frac ra . \tag{6.2}
$$

**Symbols**

- $u_0$, $v_0$: zero-energy solution and its exterior form. The scattering length is the intercept of the straight line that $u_0$ becomes outside the potential.

Two potentials of different shape but the same $a$ and $r_e$ are indistinguishable at low energy ("shape independence"). At $k\to0$, $\delta_0\to-ka$, $f\to-a$ and

$$
\sigma\ \to\ 4\pi a^2 .
$$

More generally, keeping only the first term of (6.1), $f=1/(k\cot\delta_0-ik)=-a/(1+ika)$ and $\sigma=4\pi a^2/(1+k^2a^2)$, which reaches the unitarity limit $4\pi/k^2$ when $k\lvert a\rvert\gg1$.

### 6.2 The square well, and what a large scattering length means

For the square well, $u_0=\sin K_0r$ inside and $\propto(r-a)$ outside. Matching logarithmic derivatives, and evaluating (6.2),

$$
a=R\left(1-\frac{\tan K_0R}{K_0R}\right), \tag{6.3}
$$

$$
r_e=R\left(1-\frac{R^2}{3a^2}-\frac{1}{K_0^2\,a\,R}\right). \tag{6.4}
$$

**Symbols**

- $R$: radius of the square well, m. $K_0=\sqrt{2mV_0}/\hbar$: wavenumber inside the well at zero energy, for a well of depth $V_0>0$ (Section 5.3), $\text{m}^{-1}$. The product $K_0R$ is the dimensionless strength of the well.

As the well deepens, $a$ starts at zero, becomes negative, and diverges to $-\infty$ as $K_0R\to\pi/2$, which is exactly where the first bound state appears ([Module 06](../06-central-potentials-hydrogen/README.md), Section 2.3). Just beyond, $a$ is large and positive. The pattern repeats at each new bound state. A large $\lvert a\rvert$ therefore signals a state close to zero energy, and its sign says on which side:

$$
a\gg R:\ \text{a shallow bound state with}\quad E_b=-\frac{\hbar^2\kappa^2}{2m},\qquad \kappa\approx\frac1a . \tag{6.5}
$$

**Symbols**

- $\kappa$: decay constant of the bound state, $u\propto e^{-\kappa r}$ outside the well, $\text{m}^{-1}$. $E_b$: its energy, J.

The reason is that the exterior zero-energy solution $1-r/a$ and the exterior bound-state solution $e^{-\kappa r}\approx1-\kappa r$ must join onto nearly the same interior function. More precisely, a bound state is a solution that is purely "outgoing" at imaginary wavenumber $k=i\kappa$, so it sits where the amplitude $1/(k\cot\delta_0-ik)$ has a pole:

$$
k\cot\delta_0=ik\ \ \text{at}\ \ k=i\kappa\quad\Longrightarrow\quad\kappa=\frac1a+\frac12\,r_e\,\kappa^2 . \tag{6.6}
$$

For $a<0$ the same equation has a solution with $\kappa<0$: a wavefunction that grows as $e^{\lvert\kappa\rvert r}$ and is not a state at all. It is called a **virtual state**. It is a pole of the amplitude all the same, and it produces the same large low-energy cross section. Worked example 2 finds one of each in the neutron–proton system. A positive scattering length does not imply repulsion: the deuteron channel has $a=+5.4$ fm in a purely attractive potential.

### 6.3 The pseudopotential and neutron scattering lengths

Since only $a$ matters at low energy, the true potential may be replaced by any other with the same scattering length. The most convenient is the contact interaction

$$
V_{\rm ps}(\mathbf r)=\frac{2\pi\hbar^2a}{m}\,\delta^3(\mathbf r), \tag{6.7}
$$

**Symbols**

- $V_{\rm ps}$: pseudopotential, J. $m$: reduced mass of the colliding pair, kg. $\delta^3(\mathbf r)$: three-dimensional delta function, $\text{m}^{-3}$; the coefficient $2\pi\hbar^2a/m$ has units $\text{J}\,\text{m}^3$.

chosen so that its first Born amplitude (3.2) is exactly $-a$. It is to be used in first order only (a three-dimensional delta function treated exactly scatters nothing or requires regularisation). For a slow neutron and a nucleus bound in a solid, $m$ is the neutron mass and $a$ is the bound scattering length $b$: this is the **Fermi pseudopotential**, the basis of neutron diffraction (Section 4.3) and neutron optics. For two identical atoms of mass $M$ the reduced mass is $M/2$ and the coupling is $4\pi\hbar^2a/M$, the interaction constant of the Gross–Pitaevskii equation for dilute quantum gases ([Module 25](../25-many-body/README.md)).

Unlike X-ray form factors, which grow smoothly with $Z$, neutron scattering lengths vary irregularly from isotope to isotope because each is set by the nearest nuclear resonances:

| Nucleus | $^1$H | $^2$H | C | O | V | Fe | Ni |
|---|---|---|---|---|---|---|---|
| coherent $b$ (fm) | $-3.74$ | $6.67$ | $6.65$ | $5.80$ | $-0.38$ | $9.45$ | $10.3$ |

(Values from Sears 1992.) Neutrons therefore locate hydrogen in the presence of heavy atoms, distinguish hydrogen from deuterium, and see vanadium hardly at all, which is why sample cans are made of it.

### 6.4 Long-range tails and the Ramsauer–Townsend effect

The expansion (6.1) assumes the potential falls off faster than any power. An electron approaching a neutral atom polarises it, and at large distance feels $V=-\alpha_de^2/(8\pi\varepsilon_0r^4)$, that is $U=-\alpha_d/(a_0r^4)$. The $r^{-4}$ tail introduces terms that are not analytic in $k^2$ (O'Malley, Spruch and Rosenberg 1961):

$$
\tan\delta_0=-Ak-\frac{\pi\alpha_d}{3a_0}\,k^2+O(k^3\ln k),\qquad
\tan\delta_\ell=\frac{\pi\alpha_d}{a_0}\,\frac{k^2}{(2\ell+3)(2\ell+1)(2\ell-1)}\quad(\ell\ge1). \tag{6.8}
$$

**Symbols**

- $\alpha_d$: static dipole polarisability volume of the atom, $\text{m}^3$. $a_0$: Bohr radius. $A$: electron–atom scattering length, m.

The higher partial waves follow from (5.11) with the tail alone and scale as $k^2$, not $k^{2\ell+1}$: the threshold law (5.10) fails for a power-law tail. For the heavy noble gases $A$ is negative (for argon the measurements of the 1980s give $A\approx-1.45\,a_0$; analyses of the 1960s gave values near $-1.7\,a_0$). The s-wave phase shift then starts out positive and is pulled back through zero by the $k^2$ term, at an energy of a few tenths of an eV, where the other partial waves are still small. At that energy the atom is almost transparent. This is the **Ramsauer–Townsend effect**, discovered in 1921: the total cross section of argon falls from $4\pi A^2=7.4\ \text{Å}^2$ at zero energy to a few tenths of an $\text{Å}^2$ near 0.3 eV before rising to more than $20\ \text{Å}^2$ above 10 eV. It was one of the first observations that could not be explained without the wave nature of the electron: a classical particle cannot pass through an atom undeflected. Script `01` reproduces the effect with a model polarisation potential (Figure 1b).

## 7. Resonances, time delay and Levinson's theorem

### 7.1 The Breit–Wigner formula

A partial wave has a **resonance** when its phase shift rises by about $\pi$ over a narrow range of energy. Near it,

$$
\delta_\ell(E)=\delta_{\rm bg}+\arctan\frac{\Gamma/2}{E_r-E}, \tag{7.1}
$$

$$
\sigma_\ell(E)=\frac{4\pi}{k^2}(2\ell+1)\,\frac{\Gamma^2/4}{(E-E_r)^2+\Gamma^2/4}\qquad(\delta_{\rm bg}=0). \tag{7.2}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $E_r$ | resonance energy | J |
| $\Gamma$ | resonance width, full width at half maximum of (7.2) | J |
| $\delta_{\rm bg}$ | background phase shift, slowly varying | rad |

The arctangent is taken to rise continuously from 0 to $\pi$. With no background the cross section is a Lorentzian that touches the unitarity limit at $E_r$. With a background the resonant and non-resonant amplitudes interfere and the line is asymmetric,

$$
\sin^2\delta_\ell=\sin^2\delta_{\rm bg}\,\frac{(\varepsilon+q_F)^2}{1+\varepsilon^2},\qquad \varepsilon=\frac{E-E_r}{\Gamma/2},\qquad q_F=-\cot\delta_{\rm bg},
$$

**Symbols**

- $\varepsilon$: detuning in units of the half-width. $q_F$: Fano asymmetry parameter. Both dimensionless.

with an exact zero at $\varepsilon=-q_F$ next to the peak (the Fano profile; visible in Figure 3). When the compound state can decay into several channels $c$ with partial widths $\Gamma_c$, $\Gamma=\sum_c\Gamma_c$, the cross section from entrance channel $a$ to exit channel $b$ is

$$
\sigma_{a\to b}(E)=\frac{\pi}{k^2}\,g_J\,\frac{\Gamma_a\Gamma_b}{(E-E_r)^2+\Gamma^2/4},\qquad g_J=\frac{2J+1}{(2s_1+1)(2s_2+1)}. \tag{7.3}
$$

**Symbols**

- $\Gamma_c$: partial width for decay into channel $c$, J. $J$: angular momentum of the resonance. $s_1,s_2$: spins of projectile and target. $g_J$: statistical factor, the fraction of spin states that can form the resonance.

Summing over $b$, the peak total cross section is $(4\pi/k^2)\,g_J\,\Gamma_a/\Gamma$. This is the three-dimensional form of the resonant-tunnelling formula (6.3) of [Module 03](../03-one-dimensional-systems/README.md).

### 7.2 What a resonance is

A resonance is a state that would be bound if the potential did not let it leak. In a **shape resonance** the leak is tunnelling through a barrier in the effective potential: the centrifugal barrier for $\ell\ge1$, the Coulomb barrier for charged particles, or a barrier in $V$ itself. At $E=E_r$ the wave inside the barrier is enhanced by a factor of order $E_r/\Gamma$ in probability; off resonance it is suppressed. Script `03` shows this for the potential $V=V_0(r/L)^2e^{-r/L}$: the probability inside the barrier, as a function of energy, is a Lorentzian of width $\Gamma$ whose peak is 90 times the value for a free wave of the same asymptotic amplitude ($E_r/\Gamma=134$), while twelve widths below the resonance it is 14 times *smaller* than the free value.

Because the interior amplitude as a function of energy is proportional to $1/(E-E_r+i\Gamma/2)$, a wave packet broad compared with $\Gamma$ leaves behind an interior amplitude whose time dependence is the Fourier transform of that pole:

$$
\psi_{\rm in}(t)\ \propto\ e^{-iE_rt/\hbar}\,e^{-\Gamma t/2\hbar},\qquad \lvert\psi_{\rm in}\rvert^2\propto e^{-t/\tau},\qquad \tau=\frac{\hbar}{\Gamma}. \tag{7.4}
$$

**Symbols**

- $\tau$: mean lifetime of the quasi-bound state, s.

An exponentially decaying state and a Lorentzian line are the same thing seen in time and in energy. The quality factor of the oscillation is $Q=E_r/\Gamma$.

### 7.3 Time delay

Build an outgoing packet from (5.4): its phase is $kr+2\delta_\ell(E)-Et/\hbar$. Stationarity with respect to $E$ gives $r=v\,(t-\Delta t)$ with

$$
\Delta t=2\hbar\,\frac{d\delta_\ell}{dE}. \tag{7.5}
$$

**Symbols**

- $\Delta t$: Wigner time delay of the scattered packet relative to free propagation, s. $v=\hbar k/m$.

This is the group delay of a reflection response, $d\phi/d\omega$ with $\phi=2\delta$. A hard sphere gives $\Delta t=-2a/v$: the wave turns back at $r=a$ and gains the time it would have spent going to the origin and back. Causality forbids a larger advance than this, which gives Wigner's bound $d\delta_\ell/dk\gtrsim-R$ for a potential of range $R$. There is no upper bound: at a resonance (7.1) gives $\Delta t=4\hbar/\Gamma$ at the peak, and averaging $\Delta t$ over the Lorentzian line gives $2\hbar/\Gamma=2\tau$. The particle is held for a time of the order of the lifetime of the quasi-bound state.

### 7.4 Resonances and leaky modes

The correspondence with leaky modes is exact. A leaky mode of a waveguide or of a layered half-space is a solution with outgoing radiation only, which exists at a complex frequency $\omega_r-i\gamma$; its amplitude decays in time as $e^{-\gamma t}$ and grows exponentially with distance from the guide. The resonance is the same object: a solution of (5.2) with a purely outgoing wave exists at the complex energy $E_r-i\Gamma/2$ (Section 8), it decays as (7.4) with $\gamma=\Gamma/2\hbar$, and it grows with $r$. Neither is a member of the Hilbert space or of the mode sum, and both show up in the real-frequency response as a Lorentzian peak with $Q=\omega_r/2\gamma=E_r/\Gamma$. The one caution is that the finite $Q$ of the Earth's normal modes is mostly anelastic absorption, which has no counterpart in potential scattering. The analogue of radiation damping is a mode that loses energy by radiating into a half-space, such as the leaking modes that make up the PL wavetrain.

### 7.5 Levinson's theorem and the density of states

Enclose the system in a sphere of large radius $L$ with $u_\ell(L)=0$. By (5.3) the allowed wavenumbers satisfy $kL-\ell\pi/2+\delta_\ell(k)=n\pi$, so the number of states with wavenumber below $k$ differs from the free count by $\delta_\ell(k)/\pi$. Differentiating, the potential changes the density of continuum states by

$$
\Delta\rho_\ell(E)=\frac{2\ell+1}{\pi}\,\frac{d\delta_\ell}{dE}. \tag{7.6}
$$

**Symbols**

- $\Delta\rho_\ell(E)$: change in the number of states per unit energy in partial wave $\ell$ (all $2\ell+1$ magnetic substates), $\text{J}^{-1}$.

So the time delay (7.5) and the density of states are the same function: a resonance is a Lorentzian bump in the density of states containing one state. Switching on the potential cannot create or destroy states; it can only move them. Those that leave the continuum between $k=0$ and $k=\infty$ must reappear as bound states, which gives **Levinson's theorem**

$$
\delta_\ell(0)-\delta_\ell(\infty)=n_\ell\,\pi, \tag{7.7}
$$

**Symbols**

- $n_\ell$: number of bound states of angular momentum $\ell$ (not counting the $2\ell+1$ degeneracy).

with $\delta_\ell$ defined as a continuous function of $k$. (If an s-wave state sits exactly at zero energy, add $\pi/2$ to the right-hand side.) The scattering data on the real axis count the bound states below it. Section 8 gives a proof by contour integration; script `01` verifies (7.7) for wells holding zero to three bound states.

## 8. The analytic structure of the S-matrix

### 8.1 Jost functions

Bound states, virtual states and resonances are all solutions of the radial equation with a purely outgoing wave, at different complex values of $k$. To see them in one picture, consider $\ell=0$ and define two kinds of solution of (5.2) by where their boundary condition is imposed.

The **Jost solutions** are fixed at infinity:

$$
f(\pm k,r)\ \xrightarrow{\ r\to\infty\ }\ e^{\pm ikr}. \tag{8.1}
$$

**Symbols**

- $f(\pm k,r)$: Jost solutions of (5.2) with $\ell=0$, dimensionless; not to be confused with the scattering amplitude $f(\theta)$. $k$ may be complex.

The **regular solution** $\varphi(k,r)$ is fixed at the origin by $\varphi(k,0)=0$, $\varphi'(k,0)=1$. Its boundary conditions do not involve $k$, and (5.2) depends on $k$ only through $k^2$, so $\varphi$ is an entire function of $k^2$. Expressing it in terms of the Jost solutions (the coefficients follow from the two conditions at the origin and the Wronskian $W[f(-k),f(k)]=2ik$),

$$
\varphi(k,r)=\frac{1}{2ik}\Bigl[\mathcal F(-k)\,f(k,r)-\mathcal F(k)\,f(-k,r)\Bigr],\qquad \mathcal F(k)=f(k,0),\qquad S_0(k)=\frac{\mathcal F(-k)}{\mathcal F(k)}. \tag{8.2}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $f(\pm k,r)$ | Jost solutions, outgoing ($+$) and incoming ($-$) for real $k>0$ | dimensionless |
| $\varphi(k,r)$ | regular solution | m |
| $\mathcal F(k)$ | **Jost function**; $\mathcal F\to1$ as $\lvert k\rvert\to\infty$ and $\mathcal F\equiv1$ for $U=0$ | dimensionless |

The S-matrix is the ratio of the outgoing to the incoming coefficient, as in (5.4). (Conventions differ: several standard texts define the Jost function with $k\to-k$.) The properties that matter are these.

- For $\mathrm{Im}\,k>0$ the solution $f(k,r)$ decays at infinity, and the integral equation that defines it converges; $\mathcal F(k)$ is analytic in the upper half-plane for any potential with $\int_0^\infty r\lvert U\rvert\,dr<\infty$. If $U$ decays as $e^{-\mu r}$ it is analytic for $\mathrm{Im}\,k>-\mu/2$, and if $U$ has finite range it is entire.
- For real $U$, $\mathcal F(-k^*)=\mathcal F(k)^*$. On the real axis $\mathcal F(k)=\lvert\mathcal F(k)\rvert e^{-i\delta_0(k)}$, and $\lvert S_0\rvert=1$.
- $S_0$ has a pole wherever $\mathcal F(k)=0$. There the regular solution is proportional to $f(k,r)$ alone: purely outgoing.

### 8.2 The meaning of the poles

| Location of the zero of $\mathcal F$ in the $k$ plane | Wavefunction at large $r$ | Name | Energy $E=\hbar^2k^2/2m$ |
|---|---|---|---|
| $k=i\kappa$, $\kappa>0$ | $e^{-\kappa r}$, normalisable | bound state | real, negative, physical sheet |
| $k=-i\kappa$, $\kappa>0$ | $e^{+\kappa r}$ | virtual (antibound) state | real, negative, second sheet |
| $k=\pm k_r-i\gamma$, $k_r,\gamma>0$ | $e^{\pm ik_rr}\,e^{+\gamma r}$ | resonance (and its mirror image) | $E_r\mp i\Gamma/2$, second sheet |

There can be no zeros in the upper half-plane off the imaginary axis: such a solution would be a normalisable eigenfunction of a Hermitian Hamiltonian with complex eigenvalue. In the lower half-plane nothing forbids them. The map $E\propto k^2$ covers the energy plane twice. The upper half $k$-plane is the *physical sheet*, on which the resolvent $\hat G(E)$ of Section 2.3 is analytic except for bound-state poles and the cut along $E>0$; the lower half $k$-plane is the *second sheet*, reached by continuing down through the cut. Physical scattering takes place on the upper lip of the cut, and a pole just below it on the second sheet, at $k_p=k_r-i\gamma$, dominates the nearby real axis:

$$
S_0(k)\approx e^{2i\delta_{\rm bg}}\,\frac{k-k_p^*}{k-k_p}\quad\Longrightarrow\quad
S_0(E)\approx e^{2i\delta_{\rm bg}}\,\frac{E-E_r-i\Gamma/2}{E-E_r+i\Gamma/2},\qquad E_r-\frac{i\Gamma}{2}=\frac{\hbar^2k_p^2}{2m}. \tag{8.3}
$$

**Symbols**

- $k_p$: position of the resonance pole, $\text{m}^{-1}$; $\gamma=-\mathrm{Im}\,k_p$. For a narrow resonance $\Gamma=2\hbar v\gamma$ with $v=\hbar k_r/m$.

The numerator is forced by unitarity on the real axis. The phase of (8.3) is (7.1). So the Breit–Wigner formula is the statement that $S$ has a simple pole near the real axis, and nothing more. The pole wavefunction, the **Gamow state**, grows as $e^{\gamma r}$, like a leaky mode. The growth has a simple meaning: with the time factor it is $e^{\gamma r-\Gamma t/2\hbar}$, constant along $r=vt$. What is far away was emitted earlier, when there was more inside.

Script `03` finds the pole of the model potential directly, by integrating (5.2) at complex $k$ and solving $\mathcal F(k)=0$, and compares it with the Breit–Wigner fit on the real axis, the time delay, and the decay rate in a time-domain simulation. All agree to better than 1 % (Figure 3).

*Levinson's theorem by contour integration.* $\mathcal F$ is analytic in the upper half-plane and tends to 1 on a large semicircle, so the number of its zeros there is $(2\pi)^{-1}$ times the change of $\arg\mathcal F$ along the real axis. Since $\arg\mathcal F(k)=-\delta_0(k)$ and $\delta_0$ is odd in $k$, that change is $2[\delta_0(0)-\delta_0(\infty)]$, which is (7.7).

*How poles move.* As an attractive potential is weakened, each bound-state pole slides down the positive imaginary axis. For $\ell=0$ it passes through $k=0$ (where $a=\pm\infty$) and continues down the negative imaginary axis as a virtual state; there is no barrier, and no narrow s-wave resonance results. For $\ell\ge1$ the pole reaching $k=0$ meets its partner from below and the pair moves off into the lower half-plane as $\pm k_r-i\gamma$, close to the real axis because the centrifugal barrier makes $\Gamma\propto k^{2\ell+1}$ small: a bound state turns into a shape resonance.

The effective-range amplitude $f=1/(-1/a+\tfrac12r_ek^2-ik)$ is the simplest case: with $r_e=0$ its one pole is at $k=i/a$, a bound state for $a>0$ and a virtual state for $a<0$, as found in Section 6.2.

### 8.3 Feshbach resonances

A shape resonance needs a barrier. A **Feshbach resonance** needs a second channel. Suppose the colliding pair can exist in two internal states: an *open* channel in which they can separate at the available energy, and a *closed* channel whose threshold lies higher, so that it supports only bound states at this energy. Let $\hat P$ and $\hat Q$ project onto the two. Writing the Schrödinger equation in blocks and eliminating the closed-channel component gives an equation for the open channel alone,

$$
\Bigl[E-\hat H_{PP}-\hat H_{PQ}\,\frac{1}{E-\hat H_{QQ}}\,\hat H_{QP}\Bigr]\hat P\lvert\psi\rangle=0 . \tag{8.4}
$$

**Symbols**

- $\hat H_{PP}=\hat P\hat H\hat P$, $\hat H_{QQ}=\hat Q\hat H\hat Q$: Hamiltonians within the open and closed channels. $\hat H_{PQ}=\hat P\hat H\hat Q$: coupling between them. All in J.

The third term is an energy-dependent effective interaction: the system makes a virtual excursion into the closed channel and returns. It is singular at the bound-state energies of $\hat H_{QQ}$. Near one such state $\lvert\phi_Q\rangle$ of energy $E_Q$, keep only its pole. The effective interaction is then separable and the problem is solved exactly: the scattering state is the background state $\lvert\psi_E^{\rm bg}\rangle$ of $\hat H_{PP}$ plus a term with the denominator

$$
E-E_Q-\Sigma(E),\qquad \Sigma(E)=\langle\phi_Q\vert\hat H_{QP}\,\frac{1}{E-\hat H_{PP}+i\epsilon}\,\hat H_{PQ}\vert\phi_Q\rangle=\Delta_Q(E)-\frac{i}{2}\Gamma(E), \tag{8.5}
$$

$$
\Gamma(E)=2\pi\,\bigl\lvert\langle\phi_Q\vert\hat H_{QP}\vert\psi_E^{\rm bg}\rangle\bigr\rvert^2 .
$$

**Symbols**

- $\Sigma(E)$: self-energy of the closed-channel bound state due to its coupling to the continuum, J. $\Delta_Q$: the resulting level shift, J. $\Gamma$: its decay width, J. $\lvert\psi_E^{\rm bg}\rangle$: open-channel scattering state normalised to $\delta(E-E')$.

$\Gamma/\hbar$ is the golden-rule decay rate of [Module 08](../08-time-dependent-dynamics/README.md), and the denominator is the Breit–Wigner form with $E_r=E_Q+\Delta_Q$. A discrete state embedded in a continuum acquires a shift and a width given by the real and imaginary parts of one self-energy. This structure recurs for an excited atom coupled to the radiation field and for every unstable particle in field theory.

*Tuning.* If the two channels have different magnetic moments, a magnetic field $B$ shifts the closed-channel state relative to the open threshold: $E_r=\delta\mu\,(B-B_0)$. For s-waves near threshold $\Gamma(E)\propto k$. Using (7.1) at $k\to0$, $\delta_0\approx-ka_{\rm bg}+\Gamma(k)/2E_r$, so $a=-\lim\delta_0/k$ becomes

$$
a(B)=a_{\rm bg}\left(1-\frac{\Delta_B}{B-B_0}\right),\qquad \Delta_B=\frac{1}{a_{\rm bg}\,\delta\mu}\,\lim_{k\to0}\frac{\Gamma(k)}{2k}. \tag{8.6}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $a_{\rm bg}$ | background scattering length of the open channel | m |
| $B_0$ | field at which the (shifted) closed-channel state crosses threshold | T |
| $\delta\mu$ | difference of the magnetic moments of the two channels | J/T |
| $\Delta_B$ | width of the resonance in field | T |

The scattering length can be set to any value, positive, negative or zero, by turning a knob. On the side where $a>0$ there is a real, weakly bound molecular state with energy (6.5). The Applications section gives numbers.

## 9. Coulomb scattering

The Coulomb potential $V=Z_1Z_2e^2/4\pi\varepsilon_0r$ falls off too slowly for anything in Sections 1–8 to apply as it stands. The phase accumulated relative to a free wave, $-\int^r(U/2k)\,dr'$, grows like $\ln r$ and never converges, so there are no asymptotically free waves, no finite phase shifts in the sense of (5.3), and an infinite total cross section. The strength of the interaction is measured by the **Sommerfeld parameter**

$$
\eta=\frac{Z_1Z_2e^2}{4\pi\varepsilon_0\hbar v}=Z_1Z_2\,\alpha\,\frac cv . \tag{9.1}
$$

**Symbols**

- $\eta$: Sommerfeld parameter, dimensionless; positive for repulsion. $v$: relative speed. $\alpha\approx1/137.036$: fine-structure constant.

$\eta$ is the eikonal parameter $\lvert V\rvert a/\hbar v$ of (3.6) with $\lvert V\rvert a$ replaced by the scale-free product $Vr$. The Born condition is $\lvert\eta\rvert\ll1$, and $\lvert\eta\rvert\gg1$ is the condition for classical orbits (the de Broglie wavelength is then much smaller than the distance of closest approach).

The problem is nevertheless exactly solvable, because the Schrödinger equation with a $1/r$ potential separates in parabolic coordinates, a consequence of the hidden symmetry of [Module 06](../06-central-potentials-hydrogen/README.md). The solution is a confluent hypergeometric function, and at large $r-z$ it becomes a distorted plane wave plus a distorted spherical wave,

$$
\psi\ \to\ e^{i[kz+\eta\ln k(r-z)]}+f_C(\theta)\,\frac{e^{i[kr-\eta\ln2kr]}}{r},\qquad
f_C(\theta)=-\frac{\eta}{2k\sin^2(\theta/2)}\,\exp\!\Bigl[-i\eta\ln\sin^2\frac\theta2+2i\sigma_0\Bigr]. \tag{9.2}
$$

**Symbols**

- $f_C$: Coulomb scattering amplitude, m. $\sigma_0=\arg\Gamma(1+i\eta)$: s-wave Coulomb phase, rad ($\Gamma$ here is the gamma function).

Since $\eta/2k=Z_1Z_2e^2/(16\pi\varepsilon_0E)$, the modulus of $f_C$ is the Born amplitude of Section 4.1, and

$$
\frac{d\sigma}{d\Omega}=\lvert f_C\rvert^2=\text{the Rutherford formula (4.1), exactly, for every }\eta. \tag{9.3}
$$

The exact, the first-Born and the classical cross sections coincide. This is a peculiarity of the $1/r$ potential and not evidence that the Born approximation is valid: for $\alpha$ particles on gold $\eta\approx18$. The higher Born terms do not vanish; they sum to the phase factor in (9.2). That phase is unobservable for distinguishable particles but not otherwise. For two identical particles the amplitudes $f_C(\theta)$ and $f_C(\pi-\theta)$ interfere, and the phase $\eta\ln\tan^2(\theta/2)$ produces oscillations in the angular distribution (Mott scattering; [Module 11](../11-identical-particles/README.md)).

The same solution gives the probability density at zero separation relative to a plane wave,

$$
\lvert\psi(0)\rvert^2=\frac{2\pi\eta}{e^{2\pi\eta}-1}\ \xrightarrow{\ \eta\gg1\ }\ 2\pi\eta\,e^{-2\pi\eta}. \tag{9.4}
$$

**Symbols**

- $\lvert\psi(0)\rvert^2$: probability density of the Coulomb scattering state at zero separation, for an incident wave of unit amplitude as in (9.2); dimensionless (a ratio to the plane-wave value 1).

For repulsion this is the Gamow factor, the tunnelling probability through the Coulomb barrier that sets the rate of $\alpha$ decay ([Module 03](../03-one-dimensional-systems/README.md), Worked example 3) and of thermonuclear fusion. For attraction ($\eta<0$) it is an enhancement, $2\pi\lvert\eta\rvert$ at low speed.

When a short-range force acts as well, as between a proton and a nucleus, the partial-wave analysis is repeated with Coulomb functions in place of $j_\ell$ and $n_\ell$. The phase shifts are then defined relative to the Coulomb wave, and the amplitude is $f_C$ plus a nuclear term. In a real target the Coulomb field is screened beyond the atomic radius, which removes the divergence of $\sigma$ at angles too small to matter.

## 10. Unitarity, reciprocity and time reversal

Three general properties of the amplitude hold beyond partial waves.

**Unitarity.** Conservation of probability makes the scattering operator, which maps incoming to outgoing free states, unitary. In terms of the amplitude,

$$
f(\mathbf k',\mathbf k)-f^*(\mathbf k,\mathbf k')=\frac{ik}{2\pi}\int f^*(\mathbf k'',\mathbf k')\,f(\mathbf k'',\mathbf k)\,d\Omega_{\mathbf k''} . \tag{10.1}
$$

**Symbols**

- $\mathbf k''$: an intermediate wavevector of magnitude $k$, integrated over all directions.

*Derivation.* From (2.5) and its adjoint, $\hat T-\hat T^\dagger=\hat T^\dagger(\hat G_0^{(+)}-\hat G_0^{(-)})\hat T=-2\pi i\,\hat T^\dagger\delta(E-\hat H_0)\hat T$. Insert plane waves, for which $\delta(E-\hat H_0)$ becomes $(mk/8\pi^3\hbar^2)\int d\Omega_{\mathbf k''}\lvert\phi_{\mathbf k''}\rangle\langle\phi_{\mathbf k''}\rvert$, and convert to $f$ with (2.5). Setting $\mathbf k'=\mathbf k$ gives the optical theorem (5.7) for a potential of any shape. Equation (10.1) is nonlinear in $f$: it is the reason a first-order amplitude cannot be unitary, and it ties the phase of $f$ to its modulus. In the seismological literature the corresponding statements are reciprocity theorems of the correlation type.

**Reciprocity.** If $V$ is real and local and there is no magnetic field, $\hat H$ is a real symmetric operator in the position representation. Then so is its resolvent, $\langle\mathbf r\vert\hat G\vert\mathbf r'\rangle=\langle\mathbf r'\vert\hat G\vert\mathbf r\rangle$ (source–receiver reciprocity), and so is $\hat T=\hat V+\hat V\hat G\hat V$. Taking plane-wave matrix elements,

$$
f(\mathbf k',\mathbf k)=f(-\mathbf k,-\mathbf k') . \tag{10.2}
$$

The amplitude is unchanged when the source and detector directions are exchanged and reversed. This is time-reversal invariance: the reversed motion is also a solution ([Module 10](../10-symmetries/README.md)). With spin, the spins must be reversed too; in a magnetic field $\mathbf B$, the right-hand side is the amplitude in the field $-\mathbf B$. If the potential is also inversion-symmetric, $f(\mathbf k',\mathbf k)=f(-\mathbf k',-\mathbf k)$, and the two together give $f(\mathbf k',\mathbf k)=f(\mathbf k,\mathbf k')$, the equality of a process and its inverse (detailed balance).

**Causality.** The retarded response vanishes before the source acts, which is what makes $\hat G(E)$ and $\mathcal F(k)$ analytic in the upper half-plane. Dispersion relations of Kramers–Kronig type follow, relating the real part of the forward amplitude to an integral over the total cross section. Section 12 uses causality in its bluntest form.

## 11. The eikonal approximation

At high energy the partial-wave sum has many terms and the Born approximation may still fail, because (3.6) involves $\lvert V\rvert a/\hbar v$ and not $\lvert V\rvert/E$. If $\lvert V\rvert\ll E$ and $ka\gg1$, rays are nearly straight, and the dominant effect of the potential is the phase it adds along each one. Writing $\psi=e^{ikz}\Phi$ with $\Phi$ slowly varying and dropping $\nabla^2\Phi$ (the paraxial approximation) gives $2ik\,\partial_z\Phi=U\Phi$, so

$$
\psi(\mathbf b,z)=\exp\!\Bigl[ikz-\frac{i}{2k}\int_{-\infty}^{z}U(\mathbf b,z')\,dz'\Bigr],\qquad
\chi(\mathbf b)=-\frac{1}{2k}\int_{-\infty}^{\infty}U(\mathbf b,z)\,dz=-\frac{1}{\hbar v}\int_{-\infty}^{\infty}V(\mathbf b,z)\,dz . \tag{11.1}
$$

**Symbols**

- $\mathbf b$: impact-parameter vector, the transverse position of the ray, m. $\chi(\mathbf b)$: total eikonal phase accumulated along the straight ray at $\mathbf b$, rad.

This is the straight-ray integral of linearised travel-time tomography, $\chi=\int\delta k\,dz$ with $\delta k=-U/2k$ the perturbation of the local wavenumber (in a non-dispersive medium, $\omega$ times the travel-time perturbation), written for a matter wave: a phase screen. Substituting (11.1) into the exact formula (2.4) and doing the $z$ integral (the integrand is a total derivative when $\mathbf q$ is taken transverse, valid for small angles) gives, for a central potential,

$$
f(\theta)=-ik\int_0^\infty J_0(qb)\,\bigl[e^{i\chi(b)}-1\bigr]\,b\,db . \tag{11.2}
$$

**Symbols**

- $J_0$: Bessel function of order zero. $q=2k\sin(\theta/2)\approx k\theta$.

Three checks. (i) For $\lvert\chi\rvert\ll1$, $e^{i\chi}-1\approx i\chi$ and (11.2) reduces to the Born amplitude (3.2). (ii) It is the partial-wave sum (5.5) with $\ell+\tfrac12\to kb$, $P_\ell(\cos\theta)\to J_0(qb)$ and $2\delta_\ell\to\chi(b)$; the eikonal phase is the WKB phase shift evaluated along a straight path. (iii) It satisfies the optical theorem identically: $\sigma_{\rm tot}=4\pi\int_0^\infty[1-\cos\chi(b)]\,b\,db$, so unlike first Born it conserves probability.

With complex $\chi$ the same formula describes absorption. A black disc, $e^{i\chi}=0$ for $b<R$, gives $f=ikR\,J_1(qR)/q$: the Airy diffraction pattern, with $\sigma_{\rm el}=\sigma_{\rm abs}=\pi R^2$. This is the starting point of Glauber's theory of high-energy scattering from nuclei, in which the phases of the individual nucleons add. The approximation fails at large angles ($\theta\gtrsim(ka)^{-1/2}$), where ray bending matters.

## 12. Inverse scattering: from Gel'fand–Levitan–Marchenko to Marchenko imaging

### 12.1 The question

Does the scattering data determine the potential? In the Born approximation the answer is the Fourier inversion of Section 3.4. The remarkable result of Gel'fand and Levitan (1951) and Marchenko (1955) is that in one dimension the *exact* nonlinear inverse problem reduces to a linear integral equation. The cleanest setting is the whole line, which is also the one that maps onto a layered Earth.

### 12.2 The Marchenko equation on the line

Consider $\psi''+[k^2-U(x)]\psi=0$ for $-\infty<x<\infty$ with $U\to0$ at both ends. It is the fixed-frequency form of the wave equation

$$
\frac{\partial^2w}{\partial x^2}-\frac{\partial^2w}{\partial t^2}=U(x)\,w,\qquad w(x,t)=\frac{1}{2\pi}\int\psi(x,k)\,e^{-ikt}\,dk, \tag{12.1}
$$

**Symbols**

- $w(x,t)$: wavefield in the time domain. Units are chosen so that the wave speed is 1; $t$ is then a length and $k$ plays the role of frequency. $U$ has units $\text{m}^{-2}$.

in which wavefronts travel at unit speed whatever $U$ is (a "plasma" or Klein–Gordon-type wave equation). Illuminate from the right:

$$
\psi(x,k)\ \to\ \begin{cases}e^{-ikx}+R(k)\,e^{ikx},&x\to+\infty\\ T(k)\,e^{-ikx},&x\to-\infty.\end{cases} \tag{12.2}
$$

**Symbols**

- $R(k)$, $T(k)$: reflection and transmission amplitudes for incidence from the right, dimensionless, with $\lvert R\rvert^2+\lvert T\rvert^2=1$ and $R(-k)=R(k)^*$. They are the elements $r'$ and $t'$ of the S-matrix of [Module 03](../03-one-dimensional-systems/README.md).

In the time domain the incident wave is the impulse $\delta(x+t)$, and the reflected wave recorded at a point $x_r$ to the right of the scatterer is $F(x_r-t)$ with

$$
F(X)=\frac{1}{2\pi}\int_{-\infty}^{\infty}R(k)\,e^{ikX}\,dk . \tag{12.3}
$$

**Symbols**

- $F(X)$: reflection impulse response, $\text{m}^{-1}$; real. $X$ has the meaning of position minus time. If the potential vanishes for $x>x_0$ then $F(X)=0$ for $X>2x_0$: nothing is recorded before the two-way time to the nearest scatterer.

*Step 1: a causal representation of the Jost solution.* Let $f_+(x,k)$ be the solution equal to $e^{ikx}$ to the right of the scatterer. Its time-domain version is a field that emerges on the right as the pure impulse $\delta(t-x)$. Because fronts travel at unit speed, at any $x$ this field is zero before $t=x$, starts with the same unattenuated impulse, and is followed by a coda:

$$
f_+(x,k)=e^{ikx}+\int_x^\infty K(x,y)\,e^{iky}\,dy
\quad\Longleftrightarrow\quad
\delta(t-x)+K(x,t)\,\theta(t-x). \tag{12.4}
$$

**Symbols**

- $K(x,y)$: Marchenko kernel, $\text{m}^{-1}$, defined for $y\ge x$; $\theta$ is the unit step.

Substituting the right-hand form into (12.1), the terms multiplying $\theta(t-x)$ give $K_{xx}-K_{yy}=U(x)K$, and the terms multiplying $\delta(t-x)$ give

$$
U(x)=-2\,\frac{d}{dx}K(x,x). \tag{12.5}
$$

The potential is read off the kernel at the wavefront.

*Step 2: causality of the physical field.* Since $f_+(x,k)$ and $f_+(x,-k)$ are independent solutions and (12.2) fixes the coefficients on the right, $\psi(x,k)=f_+(x,-k)+R(k)f_+(x,k)$ for all $x$. Transform to the time domain with (12.4) and (12.3):

$$
w(x,t)=\delta(x+t)+K(x,-t)+F(x-t)+\int_x^\infty K(x,z)\,F(z-t)\,dz .
$$

This is the response to an impulse that reaches the point $x$ at time $t=-x$. It must vanish before then. Writing $y=-t$, the condition for $y>x$ is the **Marchenko equation**

$$
K(x,y)+F(x+y)+\int_x^\infty K(x,z)\,F(z+y)\,dz=0,\qquad y>x . \tag{12.6}
$$

For each $x$ this is a linear Fredholm equation of the second kind for $K(x,\cdot)$, with the data as its kernel. Solve it, apply (12.5), and the potential is recovered. Only $F(X)$ with $X>2x$ enters: to find the medium down to a given depth one needs the reflection response up to the corresponding two-way time, and no more.

If the potential has bound states at $k=i\kappa_n$, the physical field has poles there and $F$ acquires the extra terms $\sum_nc_n^2e^{-\kappa_nX}$, with $c_n$ the norming constants of the bound states. The data are then $R(k)$ together with $\{\kappa_n,c_n\}$, and for potentials that decay sufficiently fast they determine $U$ uniquely (Faddeev; Deift and Trubowitz 1979).

### 12.3 What it adds to the Born inversion

If $K$ is small the integral in (12.6) is of second order, $K(x,y)\approx-F(x+y)$, and (12.5) gives the single-scattering inversion

$$
U_B(x)=4\,F'(2x). \tag{12.7}
$$

**Symbols**

- $U_B(x)$: the potential inferred by single-scattering (Born) inversion, $\text{m}^{-2}$. $F'$: derivative of $F$ with respect to its argument.

This is time-to-depth conversion: the potential at depth $x$ is the derivative of the trace at two-way coordinate $2x$. The integral term corrects for everything single scattering leaves out, namely transmission losses and internal multiples in the overburden, exactly and without knowing the overburden. Figure 4 shows both inversions for two barriers; Worked example 5 does a case by hand.

A one-dimensional acoustic medium fits this framework. In the travel-time coordinate $\xi=\int dz/c$, with impedance $Z=\rho c$, the pressure obeys $p_{\xi\xi}-p_{tt}=(Z'/Z)\,p_\xi$, and the substitution $p=\sqrt Z\,\psi$ turns it into (12.1) with $U=\sqrt Z\,(1/\sqrt Z)''$ (Ware and Aki 1969). The normal-incidence seismic inverse problem for a layered medium *is* the quantum inverse problem on the line.

### 12.4 Focusing, and Marchenko imaging

The kernel has a physical meaning of its own (Rose 2002). Send in from the right an impulse timed to reach a chosen point $x_f$ at $t=0$, followed by the coda $K(x_f,\cdot)$:

$$
w_{\rm inc}(x,t)=\delta(x+t-x_f)+K(x_f,\,x+t)
\quad\Longrightarrow\quad
w(x,t=0)=\delta(x-x_f). \tag{12.8}
$$

**Symbols**

- $x_f$: the chosen focal point, m. $w_{\rm inc}$: the wave sent in from the right, a function of $x+t$ only.

Here $K(x_f,y)$ is understood to vanish for $y<x_f$, so the coda arrives after the impulse. At $t=0$ the whole wavefield, incident coda and all reverberations, has collapsed to a single impulse at $x_f$, with nothing anywhere else. (Problem 12 proves this from (12.6).) The coda is exactly the signal that cancels, by destructive interference, every wave that the medium between the surface and $x_f$ would otherwise scatter back. Script `04` verifies (12.8) for a focal point behind two barriers. So the solution of the Marchenko equation is a *focusing function*: computed from reflection data recorded on one side, it tells you what to send in to make the medium behave, at one instant, as if a point source were sitting inside it.

**Marchenko imaging** (Broggini and Snieder 2012; Wapenaar, Broggini, Slob and Snieder 2013; Wapenaar et al. 2014) carries this to three dimensions. From the reflection response measured at the surface and an estimate of the direct arrival from a subsurface point, obtained from a smooth velocity model, coupled Marchenko-type equations are solved iteratively for up- and down-going focusing functions. These give the Green's function from a virtual source at that point to the surface, including all internal multiples with correct amplitudes, and an image formed from it is free of the artefacts that internal multiples create in conventional migration. The first field-data applications appeared within a few years (for example Ravasi et al. 2016, on a North Sea data set).

What carries over from Section 12.2 is the logic: causality of the wavefield, expressed through a time window that separates the direct wave from the coda, plus reciprocity and energy conservation, yields a linear equation whose kernel is the data. What does not carry over is the guarantee. The three-dimensional scheme assumes a lossless medium, complete and well-sampled surface data with a known wavelet, and a direct arrival that can be separated in time from the scattered coda; it neglects evanescent and horizontally propagating waves; and it is a redatuming method, not a proof that the data determine the medium.

### 12.5 The radial problem, non-uniqueness and solitons

For a central potential and fixed $\ell$ the equations are the same on the half-line. With $F(X)=(2\pi)^{-1}\int[1-S_\ell(k)]e^{ikX}dk+\sum_nc_n^2e^{-\kappa_nX}$ (for $\ell=0$), equations (12.6) and (12.5) hold unchanged. The Gel'fand–Levitan equation is the companion built on the regular solution instead of the Jost solution, with a kernel constructed from the spectral density $k/\pi\lvert\mathcal F(k)\rvert^2$.

Two cautions for the physical problem. First, the phase shift alone does not fix the potential when there are bound states: each norming constant $c_n$ is a free parameter, giving families of **phase-equivalent potentials** (Bargmann 1949) with identical $\delta_\ell(k)$ and identical bound-state energies. Second, the data required are $\delta_\ell(k)$ at *all* energies for one $\ell$, whereas experiments provide many $\ell$ over a limited range of energy, and at high energy the non-relativistic potential picture fails. Exact inversion has therefore been more of a conceptual than a practical tool in nuclear physics.

The bound-state terms have a famous application. If $R(k)\equiv0$ and there is one bound state, $F=c^2e^{-\kappa X}$, the Marchenko equation is solved by a kernel separable in $x$ and $y$, and the result is $U(x)=-2\kappa^2\,\mathrm{sech}^2[\kappa(x-x_0)]$, with $e^{2\kappa x_0}=c^2/2\kappa$: a reflectionless well (script `04`, check 2). Gardner, Greene, Kruskal and Miura (1967) showed that if $U(x,t)$ evolves by the Korteweg–de Vries equation, its scattering data evolve trivially, so that (12.6) solves the nonlinear equation. The reflectionless potentials are the solitons.

## Worked examples

### Worked example 1: Rutherford's experiment in numbers

*Given.* Geiger and Marsden scattered $\alpha$ particles from radon-daughter sources, the most energetic line being 7.69 MeV ($^{214}$Po), from gold foils ($Z=79$, density $19.32\ \text{g cm}^{-3}$, molar mass 197.0 g/mol) about $0.4\ \mu$m thick. Find the distance of closest approach, the fraction of particles scattered through more than $90^\circ$, and the regime of the collision.

*Solution.* Gold is 49 times heavier than the projectile, so laboratory and centre-of-mass quantities differ by about 2 % and the difference is ignored. With $e^2/4\pi\varepsilon_0=1.440$ MeV fm, a head-on collision turns around at

$$
d=\frac{Z_1Z_2e^2}{4\pi\varepsilon_0E}=\frac{2\times79\times1.440\ \text{MeV fm}}{7.69\ \text{MeV}}=29.6\ \text{fm}.
$$

**Symbols**

- $d$: distance of closest approach in a head-on collision, m.

In terms of $d$, (4.1) reads $d\sigma/d\Omega=(d/4)^2/\sin^4(\theta/2)$, and integrating over $\theta>\theta_0$ gives $\sigma(\theta>\theta_0)=\pi(d/2)^2\cot^2(\theta_0/2)$. For $\theta_0=90^\circ$,

$$
\sigma(\theta>90^\circ)=\frac{\pi d^2}{4}=688\ \text{fm}^2=6.9\ \text{b}.
$$

The number density of gold nuclei is $n=5.91\times10^{28}\ \text{m}^{-3}$, so the probability of a backward scattering in the foil is $n\,t\,\sigma=5.91\times10^{28}\times4\times10^{-7}\times6.88\times10^{-28}=1.6\times10^{-5}$, about one particle in 60 000. Rutherford's 1911 paper quotes the observation as "about 1 in 20 000" for a foil of this thickness; given the uncertainties in foil thickness and beam energy at the time, the agreement was the point. A uniformly charged atom-sized sphere (Thomson's model) would give essentially zero.

*Regime.* The $\alpha$ speed is $v/c=\sqrt{2E/m_\alpha c^2}=0.064$, so $\eta=2\times79\times\alpha\,c/v=18$. The reduced wavelength is $1/k=0.82$ fm, much less than $d$: the motion is classical, the Born condition $\eta\ll1$ is badly violated, and the agreement of (4.1) with experiment is owed to (9.3). Finally $d=29.6$ fm is four times the radius of the gold nucleus, $1.2\times197^{1/3}=7.0$ fm, so the $\alpha$ never touches it and sees a point charge. For aluminium ($Z=13$) at the same energy $d=5.6$ fm in the centre-of-mass frame, equal to the sum of the two nuclear radii, and departures from (4.1) at large angles were observed in the 1920s. They gave early estimates of nuclear size.

### Worked example 2: neutron–proton scattering at low energy

*Given.* The measured s-wave parameters are $a_t=5.424$ fm, $r_t=1.759$ fm for total spin 1 (triplet) and $a_s=-23.71$ fm, $r_s=2.75$ fm for total spin 0 (singlet). Find the zero-energy cross section, and the bound or virtual state in each channel.

*Solution.* An unpolarised neutron meets an unpolarised proton in the triplet state with probability $3/4$ and the singlet with probability $1/4$. From Section 6.1,

$$
\sigma(0)=4\pi\Bigl(\tfrac34a_t^2+\tfrac14a_s^2\Bigr)=\pi\bigl(3\times5.424^2+23.71^2\bigr)\ \text{fm}^2=2043\ \text{fm}^2=20.4\ \text{b}.
$$

The measured value is 20.5 b. The triplet channel alone would give 2.8 b; 86 % of the cross section comes from the singlet channel, whose scattering length is ten times the range of the nuclear force.

*Triplet.* $a_t>0$ and large: a bound state. From (6.6), $\kappa=(1-\sqrt{1-2r_t/a_t})/r_t=0.2315\ \text{fm}^{-1}$, and with $\hbar^2/2m=41.47$ MeV fm$^2$ (reduced mass)

$$
B=\frac{\hbar^2\kappa^2}{2m}=41.47\times0.2315^2\ \text{MeV}=2.223\ \text{MeV}.
$$

The deuteron binding energy is 2.2246 MeV. Two numbers from scattering at a few MeV predict the bound state to 0.1 %. Without the effective-range term, $B=\hbar^2/2ma_t^2=1.41$ MeV: the correction is large because $r_t/a_t=0.32$ is not small.

*Singlet.* $a_s<0$: no bound state, but a virtual state at $k=-i\kappa_v$ with $\kappa_v+\tfrac12r_s\kappa_v^2=1/\lvert a_s\rvert$, giving $\kappa_v=0.0400\ \text{fm}^{-1}$ and $\hbar^2\kappa_v^2/2m=66$ keV. The singlet deuteron misses being bound by 66 keV in a well some 30 MeV deep. Because the pole is so close to threshold, $\sigma$ stays near 20 b only up to a few keV and has fallen substantially by a laboratory energy of 150 keV, where $k\lvert a_s\rvert=1$.

*Check.* Script `01` fits a square well to $(a_t,r_t)$, recovers both from the numerically integrated phase shifts and obtains a deuteron binding energy within 1 % of the measured value: shape independence at work. (The well it finds, 34.0 MeV deep with radius 2.09 fm, is close to the one fitted to the binding energy in [Module 06](../06-central-potentials-hydrogen/README.md), Worked example 1.)

### Worked example 3: the size of the lead nucleus from electron scattering

*Given.* The rms charge radius of $^{208}$Pb is 5.50 fm. Electrons of 502 MeV are scattered elastically. Where is the first diffraction minimum, and what does the form factor say about the shape?

*Solution.* At this energy the electron is ultra-relativistic, $k=E/\hbar c=502/197.33=2.544\ \text{fm}^{-1}$, and the nucleus hardly recoils. A uniform sphere with the same rms radius has $R=\sqrt{5/3}\times5.50=7.10$ fm, and its form factor $3j_1(qR)/qR$ first vanishes at $qR=4.493$:

$$
q_1=\frac{4.493}{7.10\ \text{fm}}=0.633\ \text{fm}^{-1},\qquad \theta_1=2\arcsin\frac{q_1}{2k}=14.3^\circ .
$$

**Symbols**

- $q_1$: wavevector transfer at the first zero of the form factor, $\text{fm}^{-1}$. $\theta_1$: the corresponding scattering angle, from $q=2k\sin(\theta/2)$.

Successive zeros follow at intervals of about $\pi/R=0.44\ \text{fm}^{-1}$, that is every $10^\circ$ or so. A realistic charge density is the Fermi distribution $\rho\propto[1+e^{(r-c)/a_F}]^{-1}$ with $c=6.62$ fm and $a_F=0.55$ fm. Script `02` computes its form factor: rms radius 5.52 fm, first zero at $q=0.667\ \text{fm}^{-1}$ ($\theta=15.1^\circ$), and maxima between the zeros that fall much faster than for the sharp-edged sphere (Figure 2b).

**Symbols**

- $c$: radius at which the Fermi density falls to half its central value, m. $a_F$: surface diffuseness, m; the density falls from 90 % to 10 % over $4.4\,a_F=2.4$ fm.

*Interpretation.* The spacing of the minima measures the radius and the rate at which the envelope falls measures the surface thickness: a sharp edge gives an envelope $\propto q^{-4}$, a diffuse one an exponential fall. At 502 MeV the cross section drops by about twelve orders of magnitude between forward angles and $q\approx3.5\ \text{fm}^{-1}$, which is the range over which it was measured at Saclay in the 1970s. To obtain the rms radius from the slope (4.3) alone one needs $q^2\langle r^2\rangle/6\ll1$, that is $q\ll0.45\ \text{fm}^{-1}$.

### Worked example 4: the 6.67 eV neutron resonance of uranium-238

*Given.* $^{238}$U (spin 0) has an s-wave neutron resonance at a laboratory energy of 6.67 eV with neutron width $\Gamma_n\approx1.49$ meV and radiative (capture) width $\Gamma_\gamma\approx23.0$ meV. Find the peak cross sections, the lifetime of the compound state, and compare with the geometrical scale.

*Solution.* For a spin-$\tfrac12$ neutron on a spin-0 target in an s-wave, $J=\tfrac12$ and $g_J=2/(2\times1)=1$. The centre-of-mass energy is $6.67\times238/239=6.64$ eV and the reduced mass is $0.9958\,m_n$, so

$$
k^2=\frac{2mE}{\hbar^2}=3.19\times10^{-7}\ \text{fm}^{-2},\qquad \frac{4\pi}{k^2}=3.94\times10^{7}\ \text{fm}^2=3.94\times10^5\ \text{b}.
$$

With $\Gamma=\Gamma_n+\Gamma_\gamma=24.5$ meV, (7.3) gives at the peak

$$
\sigma_{\rm tot}=\frac{4\pi}{k^2}\frac{\Gamma_n}{\Gamma}=2.40\times10^4\ \text{b},\qquad
\sigma_{\gamma}=\frac{4\pi}{k^2}\frac{\Gamma_n\Gamma_\gamma}{\Gamma^2}=2.25\times10^4\ \text{b},\qquad
\sigma_{\rm el}=\frac{4\pi}{k^2}\frac{\Gamma_n^2}{\Gamma^2}=1.5\times10^3\ \text{b}.
$$

The geometrical cross section of the nucleus, $4\pi R^2$ with $R=7.4$ fm, is 7 b. On resonance the nucleus presents a target 3400 times larger than itself, because the relevant length is the neutron's wavelength ($1/k=1770$ fm), not the nuclear radius. Away from resonances the cross section is about 9 b.

The lifetime is $\tau=\hbar/\Gamma=6.58\times10^{-16}\ \text{eV s}/0.0245\ \text{eV}=2.7\times10^{-14}$ s. A 6.67 eV neutron travels at $3.6\times10^4$ m/s and would cross the nucleus in $2R/v=4\times10^{-19}$ s. The compound nucleus lives $10^5$ transit times: the neutron's energy is shared among many nucleons and takes that long to be concentrated on one particle again or radiated. $Q=E_r/\Gamma=270$.

*Interpretation.* Since $\Gamma_\gamma\gg\Gamma_n$ the resonance mostly captures. Capture in this and the neighbouring resonances removes neutrons that are slowing down in a reactor, which is why natural-uranium reactors need the fuel in lumps separated by moderator. (In a real material at temperature the peak is lowered and broadened by the thermal motion of the nuclei, with the area preserved.)

### Worked example 5: Marchenko inversion of a delta barrier by hand

*Given.* The reflection amplitude of an unknown one-dimensional scatterer, measured from the right, is $R(k)=g/(2ik-g)$ with $g>0$. Invert it, (a) in the Born approximation, (b) exactly.

*Solution.* The only singularity of $R$ is a pole at $k=-ig/2$ in the lower half-plane, so there is no bound state. Closing the contour in (12.3),

$$
F(X)=\begin{cases}-\dfrac g2\,e^{gX/2},&X<0\\[4pt] 0,&X>0.\end{cases}
$$

The response starts at $X=0$, so the scatterer begins at $x=0$, and it is a decaying exponential in time: no later arrivals.

(a) *Born.* From (12.7), $U_B(x)=4F'(2x)$. The jump of $F$ at $X=0$ contributes $4\times\tfrac g2\,\delta(2x)=g\,\delta(x)$, and the smooth part contributes $-g^2e^{gx}$ for $x<0$:

$$
U_B(x)=g\,\delta(x)-g^2e^{gx}\,\theta(-x).
$$

The Born inversion finds the reflector, with the right strength, and then invents a negative tail behind it whose integral is $-g$, equal and opposite to the reflector itself. The tail is the low-frequency failure of single scattering: the Born reflection amplitude $g/2ik$ diverges as $k\to0$, whereas the true one tends to $-1$, and the inversion compensates.

(b) *Marchenko.* For $x>0$ all arguments of $F$ in (12.6) are positive, so $K=0$ and $U=0$. For $x<0$ try $K(x,y)=A$ for $x<y<-x$ and zero beyond. For $y$ in that range $F(x+y)=-\tfrac g2e^{g(x+y)/2}$ and

$$
\int_x^{-x}A\,F(z+y)\,dz=A\int_x^{-y}\Bigl(-\frac g2\Bigr)e^{g(z+y)/2}dz=-A\bigl[1-e^{g(x+y)/2}\bigr],
$$

so (12.6) becomes $(A-\tfrac g2)\,e^{g(x+y)/2}=0$, that is $A=g/2$. (For $y>-x$ every term vanishes.) Hence $K(x,x)=\tfrac g2\,\theta(-x)$ and, by (12.5),

$$
U(x)=-2\frac{d}{dx}\Bigl[\frac g2\,\theta(-x)\Bigr]=g\,\delta(x).
$$

The exact inversion returns the delta barrier and nothing else. The coda $K(x_f,\cdot)=g/2$, a boxcar of duration $2\lvert x_f\rvert$ following the impulse, is what must be sent in to focus at a point $x_f<0$ behind the barrier, as in (12.8).

## Applications

**The nucleus and its size.** Rutherford scattering (1911) established the nuclear atom (Worked example 1). Elastic electron scattering (Hofstadter, from 1953; Nobel Prize 1961) measured nuclear charge densities through (4.2) and showed that nuclear matter has a nearly constant density of about 0.16 nucleons per $\text{fm}^3$.

**Diffraction.** X-ray diffraction (von Laue 1912; W. H. and W. L. Bragg 1913) rests on (4.4) and (4.5). With Cu K$\alpha$ radiation, $\lambda=1.5406$ Å, the (111) planes of silicon ($d=3.1356$ Å) reflect at $\theta_B=14.22^\circ$. In mineral physics, diffraction of synchrotron X-rays from samples in laser-heated diamond-anvil cells determines crystal structures at the pressures of the deep Earth; the post-perovskite phase of MgSiO$_3$, now the standard explanation of the D″ seismic discontinuity, was identified this way at about 125 GPa and 2500 K (Murakami et al. 2004). Neutron diffraction (Shull and Wollan from 1946; Nobel Prize 1994 to Shull and Brockhouse) uses thermal neutrons, whose wavelength at 25 meV is 1.81 Å, and the scattering lengths of Section 6.3. It locates hydrogen in hydrous minerals and ices and, through the neutron's magnetic moment, determines magnetic structures.

**Neutron optics and logging.** Averaged over a material with number density $n$, the pseudopotential (6.7) is a constant potential step $2\pi\hbar^2nb/m_n$. For nickel it is 245 neV. Neutrons slower than 6.8 m/s are totally reflected at any angle of incidence and can be stored in a bottle for minutes, which is how the neutron lifetime and the limits on its electric dipole moment are measured; such neutrons rise only 2.4 m against gravity. At the other extreme of sophistication, the neutron porosity log of borehole geophysics works because hydrogen has a large cross section (the 20 b of Worked example 2) and the same mass as the neutron, so that it both scatters and slows neutrons more effectively than any other element in rock.

**The Ramsauer–Townsend effect** (Section 6.4) makes the heavy noble gases nearly transparent to electrons of a few tenths of an eV. It controls electron drift velocities in gas-filled and liquid-argon particle detectors.

**Feshbach resonances in ultracold atoms.** Magnetically tuned resonances were first observed in a Bose–Einstein condensate of sodium at 907 G (Inouye et al. 1998) and are now the standard control knob of the field. For $^{85}$Rb the resonance at $B_0=155.04$ G has $\Delta_B=10.7$ G and $a_{\rm bg}=-443\,a_0$: by (8.6) the scattering length passes through zero at 165.7 G, is $+240\,a_0$ at 162 G, and is $+1980\,a_0$ (105 nm) at 157 G, where (6.5) gives a molecular state bound by $h\times11$ kHz, some $10^{10}$ times weaker than a chemical bond. A condensate of $^{85}$Rb, which collapses at zero field because $a<0$, is stable between 155 and 166 G. In $^6$Li a resonance at 832 G, several hundred gauss wide, allows a two-component Fermi gas to be taken continuously from a condensate of molecules ($a>0$) to a Bardeen–Cooper–Schrieffer superfluid of pairs ($a<0$) through the unitary point $a=\pm\infty$, where the cross section is $4\pi/k^2$ and the gas has no length scale but the interparticle spacing ([Module 25](../25-many-body/README.md)). The standard review is Chin et al. (2010).

**Resonances as particles and as reaction rates.** The 6.67 eV resonance of Worked example 4 is one of thousands in heavy nuclei that set reactor behaviour. In stars, helium burns to carbon through a resonance of $^{12}$C at 7.65 MeV, 0.38 MeV above the energy of three $\alpha$ particles (the Hoyle state), without which the rate would be many orders of magnitude lower. In particle physics every unstable particle is a pole of an S-matrix. The $Z$ boson appears in $e^+e^-$ annihilation as a Breit–Wigner peak (7.3) with $E_r=91.19$ GeV and $\Gamma=2.495$ GeV; because each light neutrino species adds a partial width that lowers the peak, the measured line shape counts them: $2.984\pm0.008$ in the 2006 analysis of the LEP data, revised to $2.996\pm0.007$ in 2020 ([Module 24](../24-standard-model/README.md)).

**Seismic imaging.** Migration and linearised waveform inversion are the Born approximation of Section 3.4 about a smooth background. Marchenko redatuming and imaging (Section 12.4) descend from the exact inverse theory; applications to field data date from about 2015 onwards.

## Computational lab

Run each script from the repository root, for example `.venv/bin/python modules/09-scattering-theory/code/01_phase_shifts_numerov.py`. Each asserts its results against analytic values and prints the comparisons.

**`01_phase_shifts_numerov.py`** integrates the radial equation (5.2) by the fourth-order Numerov method and extracts $\delta_\ell$ by matching to (5.3) at two radii. It checks the hard sphere (5.9) for $\ell\le6$ to $10^{-8}$, the square well (5.8), and the $h^4$ convergence of the method. It then fits a square well to the neutron–proton triplet parameters and predicts the deuteron (Worked example 2), verifies Levinson's theorem (7.7) for wells with zero to three bound states, and follows the hard-sphere cross section from $4\pi a^2$ to $2\pi a^2$. Finally it models electron–argon scattering with a polarisation potential fitted to the measured polarisability and scattering length, confirms the expansions (6.8), and finds the Ramsauer–Townsend minimum.

![Phase shifts of the hard sphere, the hard-sphere cross section, and Levinson's theorem](figures/phase_shifts_checks.png)

*Figure 1a. Left: hard-sphere phase shifts, analytic (lines) and Numerov (dots). Centre: the total cross section falls from four times to twice the geometrical value. Right: $\delta_0(k)$ for square wells of increasing depth; the value at $k\to0$ is $\pi$ times the number of bound states.*

![Ramsauer-Townsend effect in a model of electron-argon scattering](figures/ramsauer_townsend.png)

*Figure 1b. Model of electron–argon scattering. Left: $\delta_0$ returns to zero near 0.3 eV while $\delta_1,\delta_2$ are still small. Right: the total cross section has a deep minimum. The model puts the zero of $\delta_0$ at 0.34 eV and the minimum of the total cross section, 1.2 Å$^2$, at 0.17 eV (measured: a few tenths of an Å$^2$ near 0.3 eV). It is right in kind and in order of magnitude; the p-wave of so crude a potential is too strong.*

Things to try: add a repulsive core to the square well and watch $r_e$ change while $a$ is held fixed; find the depth at which a p-wave bound state appears and look at $\delta_1$ just before it does.

**`02_born_yukawa_form_factor.py`** compares exact partial-wave cross sections for the Yukawa potential with the Born formulas (3.4) and (3.5) over a range of coupling and energy, verifies the Born phase shifts (5.11), shows that $\mathrm{Im}\,f(0)$ approaches $k\sigma_B/4\pi$ at weak coupling (the ratio, extrapolated to $g=0$, is 1 to within $10^{-5}$), locates the critical coupling for the first bound state, and iterates the zero-energy Lippmann–Schwinger equation to exhibit convergence and divergence of the Born series. The second part computes form factors of a uniform sphere, an exponential distribution and the Fermi distribution of $^{208}$Pb.

![Born approximation against exact results for the Yukawa potential](figures/born_vs_exact_yukawa.png)

*Figure 2a. Left: ratio of exact to Born total cross section; all curves approach 1 at high energy, and attractive couplings near the bound-state threshold $g=-1.68$ exceed Born by large factors at low energy. Centre: differential cross sections for $g=-1.5$. Right: error of the partial sums of the Born series for the scattering length; the series diverges for $g=+2.5$ although the exact answer is finite.*

![Form factor of lead-208](figures/form_factor.png)

*Figure 2b. Fermi charge distribution of $^{208}$Pb and a uniform sphere of the same rms radius, with their squared form factors. The dotted curve is the Gaussian with the same rms radius, which agrees with both only at small $q$.*

Things to try: change the diffuseness $a_F$ and watch the envelope; replace the Yukawa potential by a Gaussian and find the coupling at which its Born series stops converging.

**`03_shape_resonance_breit_wigner.py`** treats one resonance four ways: as a zero of the Jost function at complex $k$ (8.2), as a Breit–Wigner fit to the phase shift (7.1), through the time delay (7.5) and the interior probability, and as exponential decay in a Crank–Nicolson time evolution (7.4). The four values of $\Gamma$ agree to better than 1 %.

![A shape resonance seen four ways](figures/shape_resonance.png)

*Figure 3. Top left: the potential and two scattering states with the same asymptotic amplitude, on resonance (scaled down by 12.5) and off. Top right: the s-wave phase shift, with the Breit–Wigner fit inset. Bottom left: time delay and interior probability are Lorentzians of width $\Gamma$; $\sin^2\delta_0$ is a Fano profile because the background phase is not zero. Bottom right: survival probability of a state released inside the barrier, against $e^{-\Gamma t/\hbar}$ with $\Gamma$ taken from the pole.*

Things to try: lower $V_0$ and follow the pole as the resonance broadens and merges with the background; look for the second, much broader, resonance above the barrier top.

**`04_marchenko_inverse_scattering.py`** computes the reflection response of a potential on the line, solves the Marchenko equation (12.6) by discretisation, and recovers the potential from (12.5). The solver is checked on the reflectionless sech$^2$ well (bound-state data only) and on the delta barrier of Worked example 5. It then demonstrates the focusing property (12.8).

![Marchenko inversion and focusing](figures/marchenko_inversion.png)

*Figure 4. Top left: reflection impulse response of two barriers; later times are to the left. Top right: the Marchenko reconstruction lies on the true potential, while the Born inversion (12.7) follows each barrier with a negative tail (compare Worked example 5) and loses the second barrier. Bottom left: the wavefield produced by an impulse followed by the Marchenko coda, incident from the right. Bottom right: at $t=0$ it is a single band-limited pulse at the focal point behind both barriers; without the coda it is not.*

Things to try: add 1 % noise to $R(k)$, or remove the band $k<0.5$, and see which inversion degrades faster; move the focal point between the barriers.

## Common pitfalls

- **"High frequency makes Born better."** True for a quantum potential, where $V/E\to0$. False for a velocity perturbation, whose reduced potential grows as $\omega^2$. The quantum and seismic Born approximations have the same form and opposite high-frequency behaviour.
- **"Rutherford's formula follows from Born, so Born is valid for Coulomb scattering."** The Born condition is $\eta\ll1$; Rutherford's experiment had $\eta\approx18$. The agreement is special to $1/r$.
- **A positive scattering length does not mean repulsion.** It means the zero-energy wavefunction has a node outside the potential, which happens for a repulsive core or for an attractive well with a bound state.
- **Phase shifts are defined modulo $\pi$ by the wavefunction.** Levinson's theorem and the time delay need $\delta_\ell(k)$ continuous in $k$. A numerical arctangent must be unwrapped, on an energy grid fine enough to follow a narrow resonance.
- **Not every peak is a resonance, and not every resonance is a peak.** A resonance is a pole: the phase rises by about $\pi$ in an energy interval $\Gamma$. With a background phase it can appear as a dip or an asymmetric wiggle. A large cross section at threshold from a large scattering length is a pole on the imaginary $k$ axis, not a resonance.
- **A Gamow state is not a state.** It is not normalisable and is not in the eigenfunction expansion. Exponential decay is correspondingly an approximation, excellent for narrow resonances at intermediate times and wrong at very short and very long times.
- **Cross sections add only for incoherent scatterers.** $N$ atoms in a crystal scatter $N^2$ times one atom into a Bragg beam and nothing between beams. The $e^{-n\sigma x}$ law assumes random positions.
- **The optical theorem involves the total cross section**, including every inelastic channel, and the exact amplitude. The first Born amplitude violates it.
- **Time delay is a property of the packet's peak**, not a dwell time measured on each particle, and a negative delay (hard sphere) is not a violation of causality.
- **Sign and normalisation conventions differ between books**: $\pm\delta$ on the right of (2.1), $e^{\pm i\omega t}$, the Jost function with $k\to-k$, and plane waves with or without $(2\pi)^{-3/2}$. Check before transcribing a formula.
- **The exact one-dimensional inverse theory needs phase, full bandwidth and losslessness.** It is not a licence to expect unique inversion from band-limited intensity data in three dimensions.

## Summary

| Equation | Meaning |
|---|---|
| $d\sigma/d\Omega=\lvert f\rvert^2$ (1.3) | Counts per unit solid angle per unit incident flux |
| $G_0^{(+)}=-e^{ikR}/4\pi R$; $\hat G_0=(E-\hat H_0+i\epsilon)^{-1}$ (2.1, 2.2) | Outgoing Helmholtz Green's function; $i\epsilon$ is causality |
| $\lvert\psi^{(+)}\rangle=\lvert\phi\rangle+\hat G_0^{(+)}\hat V\lvert\psi^{(+)}\rangle$ (2.3) | Lippmann–Schwinger equation |
| $f=-(m/2\pi\hbar^2)\langle\phi_{\mathbf k'}\vert\hat T\vert\phi_{\mathbf k}\rangle$, $\hat T=\hat V+\hat V\hat G_0\hat T$ (2.5) | Amplitude from the T-operator |
| $\hat G=\hat G_0+\hat G_0\hat V\hat G$; $\hat G(z)=\sum_n\lvert\psi_n\rangle\langle\psi_n\rvert/(z-E_n)+{}$continuum (2.6, 2.7) | Dyson's equation; bound states are poles of the resolvent, the continuum is a cut |
| $f_B=-(m/2\pi\hbar^2)\,\tilde V(\mathbf q)$ (3.2) | First Born: one Fourier component per experiment |
| $\lvert U_0\rvert a^2\ll1$ or $\lvert V_0\rvert a/\hbar v\ll1$ (3.6) | Validity of Born at low and high energy |
| $d\sigma/d\Omega=(d\sigma/d\Omega)_{\rm point}\lvert F(\mathbf q)\rvert^2$ (4.2) | Form factor; $\langle r^2\rangle=-6F'(q^2)$ at 0 |
| $\mathbf k'-\mathbf k=\mathbf G$ (4.4) | Laue condition, equivalent to Bragg's law |
| $f=k^{-1}\sum(2\ell+1)e^{i\delta_\ell}\sin\delta_\ell P_\ell$ (5.5) | Partial-wave expansion; $S_\ell=e^{2i\delta_\ell}$ |
| $\sigma_{\rm tot}=(4\pi/k)\,\mathrm{Im}\,f(0)$ (5.7) | Optical theorem |
| $k\cot\delta_0=-1/a+\tfrac12r_ek^2$ (6.1) | Effective-range expansion; $\sigma\to4\pi a^2$ |
| $\kappa=1/a+\tfrac12r_e\kappa^2$ (6.6) | Shallow bound ($\kappa>0$) or virtual ($\kappa<0$) state |
| $\delta_\ell=\delta_{\rm bg}+\arctan[(\Gamma/2)/(E_r-E)]$ (7.1) | Breit–Wigner resonance; $\tau=\hbar/\Gamma$ |
| $\Delta t=2\hbar\,d\delta_\ell/dE$ (7.5) | Wigner time delay; $(2\ell+1)/\pi$ times $d\delta_\ell/dE$ is the change in density of states |
| $\delta_\ell(0)-\delta_\ell(\infty)=n_\ell\pi$ (7.7) | Levinson's theorem |
| $S_0=\mathcal F(-k)/\mathcal F(k)$ (8.2) | Zeros of the Jost function: bound, virtual and resonance poles |
| $a(B)=a_{\rm bg}[1-\Delta_B/(B-B_0)]$ (8.6) | Scattering length near a Feshbach resonance |
| $\lvert f_C\rvert^2=$ Rutherford (9.3) | Exact for all $\eta$ |
| $f(\mathbf k',\mathbf k)=f(-\mathbf k,-\mathbf k')$ (10.2) | Reciprocity (time reversal) |
| $f=-ik\int J_0(qb)[e^{i\chi(b)}-1]\,b\,db$ (11.2) | Eikonal amplitude; unitary |
| $K+F+\int K\,F=0$, $U=-2\,dK(x,x)/dx$ (12.6, 12.5) | Marchenko equation: exact inversion of the reflection response |

## Further reading

**Textbooks**

- J. J. Sakurai and J. Napolitano, *Modern Quantum Mechanics*, 3rd ed. (Cambridge University Press, 2020), Chapter 6. Lippmann–Schwinger, Born, optical theorem, partial waves, eikonal, resonances, at about the level of this module.
- L. D. Landau and E. M. Lifshitz, *Quantum Mechanics: Non-Relativistic Theory*, 3rd ed. (Pergamon, 1977), Chapter XVII. Compact and complete on partial waves, low-energy scattering, resonances and the Coulomb problem.
- J. R. Taylor, *Scattering Theory: The Quantum Theory of Nonrelativistic Collisions* (Wiley, 1972; Dover reprint 2006). The clearest account of the time-dependent foundations and of Jost functions, Levinson's theorem and resonances as poles.
- R. G. Newton, *Scattering Theory of Waves and Particles*, 2nd ed. (Springer, 1982). The comprehensive reference, covering classical waves and quantum particles in one framework, including the inverse problem.
- K. Chadan and P. C. Sabatier, *Inverse Problems in Quantum Scattering Theory*, 2nd ed. (Springer, 1989). Gel'fand–Levitan and Marchenko theory in full.

**Papers**

- H. A. Bethe, "Theory of the effective range in nuclear scattering", *Physical Review* **76**, 38 (1949).
- E. P. Wigner, "Lower limit for the energy derivative of the scattering phase shift", *Physical Review* **98**, 145 (1955).
- H. Feshbach, "Unified theory of nuclear reactions", *Annals of Physics* **5**, 357 (1958).
- U. Fano, "Effects of configuration interaction on intensities and phase shifts", *Physical Review* **124**, 1866 (1961).
- T. F. O'Malley, L. Spruch and L. Rosenberg, "Modification of effective-range theory in the presence of a long-range ($r^{-4}$) potential", *Journal of Mathematical Physics* **2**, 491 (1961).
- R. Hofstadter, "Electron scattering and nuclear structure", *Reviews of Modern Physics* **28**, 214 (1956).
- V. F. Sears, "Neutron scattering lengths and cross sections", *Neutron News* **3**(3), 26 (1992).
- S. Inouye et al., "Observation of Feshbach resonances in a Bose–Einstein condensate", *Nature* **392**, 151 (1998).
- C. Chin, R. Grimm, P. Julienne and E. Tiesinga, "Feshbach resonances in ultracold gases", *Reviews of Modern Physics* **82**, 1225 (2010); arXiv:0812.1496.
- C. S. Gardner, J. M. Greene, M. D. Kruskal and R. M. Miura, "Method for solving the Korteweg–de Vries equation", *Physical Review Letters* **19**, 1095 (1967).
- P. Deift and E. Trubowitz, "Inverse scattering on the line", *Communications on Pure and Applied Mathematics* **32**, 121 (1979).

**The geophysical side**

- J. A. Ware and K. Aki, "Continuous and discrete inverse-scattering problems in a stratified elastic medium. I. Plane waves at normal incidence", *Journal of the Acoustical Society of America* **45**, 911 (1969).
- R. Burridge, "The Gelfand–Levitan, the Marchenko, and the Gopinath–Sondhi integral equations of inverse scattering theory, regarded in the context of inverse impulse-response problems", *Wave Motion* **2**, 305 (1980).
- A. J. Devaney, "A filtered backpropagation algorithm for diffraction tomography", *Ultrasonic Imaging* **4**, 336 (1982).
- R.-S. Wu and M. N. Toksöz, "Diffraction tomography and multisource holography applied to seismic imaging", *Geophysics* **52**, 11 (1987).
- J. H. Rose, "'Single-sided' autofocusing of sound in layered materials", *Inverse Problems* **18**, 1923 (2002).
- F. Broggini and R. Snieder, "Connection of scattering principles: a visual and mathematical tour", *European Journal of Physics* **33**, 593 (2012). The best first paper to read on how the optical theorem, time reversal, Green's function retrieval and Marchenko focusing fit together.
- K. Wapenaar, F. Broggini, E. Slob and R. Snieder, "Three-dimensional single-sided Marchenko inverse scattering, data-driven focusing, Green's function retrieval, and their mutual relations", *Physical Review Letters* **110**, 084301 (2013).
- K. Wapenaar, J. Thorbecke, J. van der Neut, F. Broggini, E. Slob and R. Snieder, "Marchenko imaging", *Geophysics* **79**, WA39 (2014).
- M. Ravasi, I. Vasconcelos, A. Kritski, A. Curtis, C. A. da Costa Filho and G. A. Meles, "Target-oriented Marchenko imaging of a North Sea field", *Geophysical Journal International* **205**, 99 (2016).
- M. Murakami, K. Hirose, K. Kawamura, N. Sata and Y. Ohishi, "Post-perovskite phase transition in MgSiO$_3$", *Science* **304**, 855 (2004).
