# Module 25: Quantum many-body physics

## Overview

Interactions together with quantum statistics produce collective states that no single-particle picture contains: superfluids that flow without friction, superconductors that expel magnetic fields and whose phase can be read with a voltmeter, Mott insulators that band theory says should be metals, magnets whose excitations are waves of spin, and phase transitions at zero temperature. The standard theory of these states consists mostly of finding the right low-energy degrees of freedom (Bogoliubov phonons, Landau quasiparticles, Cooper pairs, magnons, Jordan–Wigner fermions) and showing that they interact weakly even when the particles do not.

The second half turns to current research. Why can a classical computer find the ground state of a long quantum chain when its Hilbert space has $2^{L}$ dimensions? (Ground states obey an area law for entanglement, which matrix product states exploit.) Why does an isolated quantum system thermalise, and can disorder stop it? Anderson localisation is wave physics you already know: the same transfer matrices and the same coherent backscattering appear in seismic coda. The module ends with quantum simulators and with high-temperature superconductivity: what is established about cuprates, nickelates and hydrides, and what was retracted.

**Units.** This module departs from the natural units of Modules 18–30. Condensed-matter numbers are clearest in SI with energies in meV or eV, so $\hbar$ and $k_B$ stay explicit, and electromagnetism is in SI. Operators carry no hats. Spin operators $\mathbf S$ are dimensionless (eigenvalues of $S^z$ are $-S,\dots,S$), and the Pauli matrices are written $X, Y, Z$ as in Modules 13–17.

**Prerequisites.** [Module 11](../11-identical-particles/README.md) (second quantisation, Jordan–Wigner, Hartree–Fock, ideal Bose and Fermi gases, the Hubbard dimer and superexchange); [Module 13](../13-density-matrices-entanglement/README.md) (Schmidt decomposition, entanglement entropy); [Module 22](../22-renormalization-eft/README.md) (Ising model, critical exponents, Landau–Ginzburg theory). [Module 12](../12-path-integrals/README.md) §4.3 (flux quantisation and the SQUID) and [Module 03](../03-one-dimensional-systems/README.md) §5 (transfer matrices) are used directly. [Module 14](../14-open-systems-decoherence/README.md) is background for §8.

**Learning objectives.** After this module you should be able to:

- derive the Bogoliubov spectrum, compute sound speed, healing length and depletion of a real condensate, and apply the Landau criterion;
- solve the Gross–Pitaevskii equation for solitons and vortices;
- use Landau parameters to relate Fermi-liquid properties;
- solve the Cooper problem and the BCS gap equation and derive $2\Delta_0/k_BT_c = 3.53$;
- derive the London and Josephson equations from Ginzburg–Landau theory and explain why the photon is massive in a superconductor;
- derive spin-wave spectra and explain why magnetite is a ferrimagnet;
- solve the transverse-field Ising chain exactly;
- explain why matrix product states work for gapped one-dimensional ground states, and implement DMRG;
- state the eigenstate thermalisation hypothesis and the evidence for and against many-body localisation;
- compute one-dimensional localisation lengths for electrons and layered media, and explain coherent backscattering;
- judge claims of new superconductors against the evidence that superconductivity requires.

## Bridge from wave physics

**What maps well.**

- *The Gross–Pitaevskii equation is the nonlinear Schrödinger equation* of nonlinear optics and deep-water waves. Its dark solitons are the same objects as dark optical solitons in fibres; its long-wavelength limit is compressible irrotational fluid dynamics with sound speed $c=\sqrt{gn/m}$. Bogoliubov's spectrum is acoustic at long wavelength and free-particle-like at short: a dispersive acoustic branch, like flexural or capillary–gravity waves, with a crossover at the healing length.
- *Spin waves are elastic waves of magnetisation.* A ferromagnet's magnon has $\omega\propto k^2$, like a flexural wave on a plate; an antiferromagnet's has $\omega\propto k$, like sound.
- *Anderson localisation is multiple scattering with interference*, the physics of seismic coda. In one dimension the transfer-matrix method you use for layered media (Haskell–Thomson propagators, [Module 03](../03-one-dimensional-systems/README.md) §5) is exactly the method used here, and the O'Doherty–Anstey apparent attenuation of thinly layered sediments is one-dimensional localisation. Weak localisation of seismic waves has been observed directly (§9.5).
- *Tensor networks are low-rank compression.* The Schmidt decomposition is an SVD; a matrix product state is a chain of truncated SVDs, the same idea as a truncated-SVD regularisation in inverse theory. It works when the singular values decay fast, which the area law guarantees for ground states.

**Where the map fails.**

1. *A condensate is a single macroscopic wavefunction whose phase is physical.* Quantised circulation, flux quantisation and the Josephson effect are consequences of single-valuedness of a complex field with a definite phase. A classical wave field has a phase too, but nothing quantises its circulation, and no classical theory predicts that a voltage $V$ makes a phase rotate at $2eV/\hbar$.
2. *Statistics.* Fermions obey exclusion. The Fermi sea, the Cooper instability and Pauli-blocked superexchange have no classical counterparts; neither does the sign problem that makes fermionic and frustrated systems hard to simulate.
3. *Hilbert space is exponentially large.* A classical field on $L$ grid points needs $L$ numbers; a quantum state of $L$ spins needs $2^L$. Entanglement is what fills that space, and §§7–8 are about when it does and does not.
4. *Interference corrections are small in seismic radiative transfer*; in one- and two-dimensional electronic systems they eventually dominate and the conductance goes to zero (§9.3).

## 1. The weakly interacting Bose gas

An ideal Bose gas condenses ([Module 11](../11-identical-particles/README.md) §5.4) but is not a superfluid: its excitations are free particles, which any moving obstacle can create. Repulsion changes the long-wavelength spectrum from $\hbar^2k^2/2m$ to $\hbar ck$, and that makes flow frictionless.

### 1.1 The model

At 100 nK the de Broglie wavelength (about a micrometre) far exceeds the range of the interatomic potential (nanometres), so only s-wave scattering matters and the potential can be replaced by a contact interaction with the same scattering length ([Module 09](../09-scattering-theory/README.md)):

$$
H=\sum_{\mathbf k}\varepsilon_k\,a_{\mathbf k}^\dagger a_{\mathbf k}
+\frac{g}{2V}\sum_{\mathbf k,\mathbf k',\mathbf q}a_{\mathbf k+\mathbf q}^\dagger a_{\mathbf k'-\mathbf q}^\dagger a_{\mathbf k'}a_{\mathbf k},
\qquad
g=\frac{4\pi\hbar^2a_s}{m}.
\tag{1.1}
$$

**Symbols**

- $a_{\mathbf k}$: boson annihilation operator for plane wave $\mathbf k$ in a box of volume $V$ ($\text{m}^3$); $\varepsilon_k=\hbar^2k^2/2m$ (J).
- $g$: contact coupling (J $\text{m}^3$); $a_s$: s-wave scattering length (m), positive for repulsion.

The expansion parameter is $na_s^3$, with $n=N/V$; for ⁸⁷Rb at $n=10^{20}\ \text{m}^{-3}$ it is $1.5\times10^{-5}$.

### 1.2 Bogoliubov theory

At $T=0$ almost all atoms are in $\mathbf k=0$, so $a_0$ can be replaced by the number $\sqrt{N_0}$ (the commutator 1 is negligible beside $N_0$). Keep terms in (1.1) with at least two condensate operators. Four condensate operators give $gN_0^2/2V$. Two give direct and exchange terms such as $a_{\mathbf k}^\dagger a_0^\dagger a_0a_{\mathbf k}$ (together $2gn$ per excited atom) and anomalous terms $a_{\mathbf k}^\dagger a_{-\mathbf k}^\dagger a_0a_0$ that create *pairs* out of the condensate. Rewriting $gN_0^2/2V$ with $N_0=N-\sum'a_{\mathbf k}^\dagger a_{\mathbf k}$ removes one $gn$:

$$
H\simeq\frac{gN^2}{2V}+\sum_{\mathbf k\neq0}\Big[(\varepsilon_k+gn)\,a_{\mathbf k}^\dagger a_{\mathbf k}+\frac{gn}{2}\big(a_{\mathbf k}^\dagger a_{-\mathbf k}^\dagger+a_{-\mathbf k}a_{\mathbf k}\big)\Big].
\tag{1.2}
$$

Bogoliubov's transformation mixes a particle at $\mathbf k$ with a hole at $-\mathbf k$:

$$
a_{\mathbf k}=u_k\,b_{\mathbf k}-v_k\,b_{-\mathbf k}^\dagger,\qquad u_k^2-v_k^2=1,
\tag{1.3}
$$

**Symbols**

- $b_{\mathbf k}$: Bogoliubov quasiparticle operator; $u_k$, $v_k$: real coefficients (dimensionless); $u_k^2-v_k^2=1$ preserves $[b,b^\dagger]=1$.

Choose $u_k,v_k$ so that the coefficient of $b^\dagger b^\dagger+bb$ vanishes. With $u_k=\cosh\theta_k$, $v_k=\sinh\theta_k$ that condition is $\tanh2\theta_k=gn/(\varepsilon_k+gn)$, giving

$$
u_k^2,\ v_k^2=\frac12\Big(\frac{\varepsilon_k+gn}{E_k}\pm1\Big),
\tag{1.4}
$$

and the Hamiltonian becomes $E_0+\sum_{\mathbf k\neq0}E_k\,b_{\mathbf k}^\dagger b_{\mathbf k}$ with

$$
E_k=\sqrt{(\varepsilon_k+gn)^2-(gn)^2}=\sqrt{\varepsilon_k\,(\varepsilon_k+2gn)} .
\tag{1.5}
$$

For $\varepsilon_k\ll gn$ the spectrum is linear, $E_k\simeq\hbar ck$, and for $\varepsilon_k\gg gn$ it is $\varepsilon_k+gn$, a free particle shifted by the mean-field energy. The crossover defines two scales:

$$
c=\sqrt{\frac{gn}{m}},
\tag{1.6}
$$

$$
\xi=\frac{\hbar}{\sqrt{2mgn}}.
\tag{1.7}
$$

**Symbols**

- $E_k$: quasiparticle energy (J); $c$: sound speed (m/s); $\xi$: healing length (m), the crossover length and the distance over which the condensate recovers from a local perturbation; $\mu=gn$: chemical potential (J).

At small $k$, $u_k\simeq v_k\to\infty$: a phonon is a coherent superposition of adding and removing atoms, a density wave of the whole condensate. Script 03 recovers (1.5) from the Gross–Pitaevskii equation (§1.4) to five digits, because linearised Gross–Pitaevskii theory *is* Bogoliubov theory. Even at $T=0$, $v_k^2$ atoms per mode are out of the condensate, the **quantum depletion**:

$$
\frac{n-n_0}{n}=\frac1n\int\frac{d^3k}{(2\pi)^3}\,v_k^2=\frac{8}{3\sqrt\pi}\sqrt{na_s^3}.
\tag{1.8}
$$

**Symbols**

- $n_0$: condensate density ($\text{m}^{-3}$).

For the rubidium gas above this is 0.58 %. Liquid ⁴He is not dilute: neutron scattering finds only about 7 % of atoms in the condensate, yet the whole liquid is superfluid. Condensate fraction (occupation of one orbital) and superfluid fraction (the mass that does not respond to a moving wall) are different quantities.

### 1.3 The Landau criterion and superfluidity

Landau's argument uses only Galilean invariance. Let a fluid at $T=0$ flow past a wall at velocity $\mathbf v$. The wall can dissipate energy only by creating an excitation of momentum $\mathbf p$ and energy $E(p)$, which changes the fluid's energy in the wall frame by $E(p)+\mathbf p\cdot\mathbf v$. This can be negative only if $v>E(p)/p$, so flow is dissipationless below

$$
v_c=\min_{p}\frac{E(p)}{p}.
\tag{1.9}
$$

**Symbols**

- $v_c$: Landau critical velocity (m/s); $E(p)$: excitation energy at momentum $p$ (J).

For the ideal gas $E/p=p/2m\to0$: no superfluidity. For (1.5), $v_c=c$. In ⁴He the **roton** minimum of the measured spectrum, $E\simeq\Delta_r+(p-p_0)^2/2\mu_r$ with $\Delta_r/k_B\approx8.6$ K and $p_0/\hbar\approx1.9\ \text{Å}^{-1}$, gives $v_c\approx58$ m/s (Problem 2). Ions dragged through the liquid approach this, but flow in channels breaks down at mm/s to cm/s by nucleation of quantised vortices, which the argument leaves out.

At finite temperature the excitations form a viscous **normal fluid**; the rest is a **superfluid** with zero entropy and viscosity. With $\psi=\sqrt n\,e^{i\theta}$ the probability current becomes $n\hbar\nabla\theta/m$, so

$$
\mathbf v_s=\frac{\hbar}{m}\nabla\theta,
\qquad
\oint\mathbf v_s\cdot d\mathbf l=\frac{h}{m}\,\ell,\quad \ell\in\mathbb Z.
\tag{1.10}
$$

**Symbols**

- $\mathbf v_s$: superfluid velocity (m/s); $\theta$: condensate phase (rad); $\ell$: winding number.

The superfluid is irrotational except on lines where $\psi=0$, round which circulation is quantised in units of $h/m$: $9.97\times10^{-8}\ \text{m}^2/\text{s}$ for ⁴He, $4.59\times10^{-9}\ \text{m}^2/\text{s}$ for ⁸⁷Rb. A rotating superfluid fills with a lattice of vortices of areal density $2m\Omega/h$, which mimics rigid rotation on average (imaged in condensates by Abo-Shaeer et al., Science 292, 476, 2001).

### 1.4 The Gross–Pitaevskii equation

For inhomogeneous condensates treat the condensate as a classical field. The Heisenberg equation for the field operator is $i\hbar\partial_t\Psi=[-\hbar^2\nabla^2/2m+V_{\rm ext}+g\Psi^\dagger\Psi]\Psi$; replacing $\Psi$ by its expectation value $\psi$, which neglects the depletion (1.8), gives the **Gross–Pitaevskii (GP) equation**:

$$
i\hbar\frac{\partial\psi}{\partial t}=\Big[-\frac{\hbar^2}{2m}\nabla^2+V_{\rm ext}(\mathbf x)+g\lvert\psi\rvert^2\Big]\psi,
\qquad
\int\lvert\psi\rvert^2d^3x=N.
\tag{1.11}
$$

**Symbols**

- $\psi$: condensate wavefunction normalised to the atom number $N$, $\lvert\psi\rvert^2=n$ ($\text{m}^{-3/2}$); $V_{\rm ext}$: trap potential (J).

This is the cubic nonlinear Schrödinger equation, focusing for $g<0$, defocusing for $g>0$. Stationary states go as $e^{-i\mu t/\hbar}$. With $\psi=\sqrt n\,e^{i\theta}$, real and imaginary parts give the Madelung form:

$$
\partial_tn+\nabla\cdot(n\mathbf v_s)=0,
\qquad
m\,\partial_t\mathbf v_s+\nabla\Big(\tfrac12mv_s^2+V_{\rm ext}+gn-\frac{\hbar^2}{2m}\frac{\nabla^2\sqrt n}{\sqrt n}\Big)=0 .
\tag{1.12}
$$

These are the Euler equations of an irrotational barotropic fluid with pressure $gn^2/2$, plus a "quantum pressure" that matters only on scales of order $\xi$. Linearising gives back (1.5): $gn$ produces the acoustic part, the quantum pressure the $k^4$ part. In a large trapped condensate the quantum pressure is negligible except at the edge, so $n=(\mu-V_{\rm ext})/g$ where positive: the **Thomas–Fermi** profile.

### 1.5 Solitons and vortices

In one dimension with $g>0$, (1.11) has the dark-soliton family (Tsuzuki 1971)

$$
\psi(x,t)=\sqrt{n_0}\Big[\,i\frac{v}{c}+\sqrt{1-\frac{v^2}{c^2}}\;\tanh\!\Big(\sqrt{1-\frac{v^2}{c^2}}\;\frac{x-vt}{\sqrt2\,\xi}\Big)\Big]e^{-i\mu t/\hbar}.
\tag{1.13}
$$

**Symbols**

- $n_0$: background density, here a line density ($\text{m}^{-1}$) since the equation is one-dimensional, with $g$ replaced by a 1D coupling in J m; $v$: soliton velocity, $\lvert v\rvert<c$ (m/s).

The dip has minimum density $n_0v^2/c^2$, width $\sqrt2\,\xi/\sqrt{1-v^2/c^2}$ and a phase jump of $2\arccos(v/c)$; at $v=0$ it is a "black" node with a jump of $\pi$. Deeper solitons move more slowly and have more energy (Problem 3), so dissipation makes a dark soliton accelerate until it dissolves into sound. Dark solitons were made in ⁸⁷Rb condensates by phase imprinting (Burger et al., PRL 83, 5198, 1999). For $g<0$, the bright soliton

$$
\psi(x,t)=\sqrt{n_p}\;\mathrm{sech}\Big(\frac{x-vt}{w}\Big)\,e^{i(mvx-Et)/\hbar},\qquad w=\frac{\hbar}{\sqrt{m\lvert g\rvert n_p}},
\tag{1.14}
$$

**Symbols**

- $n_p$: peak line density ($\text{m}^{-1}$); $w$: width (m); $E=mv^2/2-\lvert g\rvert n_p/2$: energy per particle (J).

balances focusing nonlinearity against dispersion, as optical solitons in fibres do; it was made in ⁷Li (Strecker et al., Nature 417, 150, 2002; Khaykovich et al., Science 296, 1290, 2002). Script 03 propagates both kinds by the split-step Fourier method.

A quantised vortex is $\psi=\sqrt{n_0}f(r/\xi)e^{i\ell\varphi}$, with $f\to1$ far away and a core of radius about $\xi$. The flow speed is $\ell\hbar/mr$, and the energy per unit length

$$
\frac{E_v}{L}=\frac{\pi\hbar^2n_0}{m}\,\ell^2\ln\frac{R}{\xi}+\text{(core)},
\tag{1.15}
$$

**Symbols**

- $R$: distance to the container wall or the next vortex (m); $E_v/L$: vortex energy per unit length (J/m).

grows as $\ell^2$, so one vortex of charge 2 costs more than two of charge 1: rotating superfluids form arrays of singly quantised vortices.

## 2. Fermi liquids in outline

The Coulomb energy of electrons in a metal is comparable to the Fermi energy, yet the free-electron model of [Module 11](../11-identical-particles/README.md) §5.2 gets heat capacities and Fermi surfaces qualitatively right. Landau's Fermi-liquid theory (1956) explains why. Switch the interaction on adiabatically. If no phase transition intervenes, each free-particle state evolves into a **quasiparticle** with the same momentum, spin and charge, and the Fermi surface encloses the same volume (Luttinger's theorem). The energy is a functional of quasiparticle occupation changes:

$$
\delta E=\sum_{\mathbf p\sigma}\varepsilon_{\mathbf p}\,\delta n_{\mathbf p\sigma}+\frac1{2V}\sum_{\mathbf p\sigma,\mathbf p'\sigma'}f_{\mathbf p\sigma,\mathbf p'\sigma'}\,\delta n_{\mathbf p\sigma}\,\delta n_{\mathbf p'\sigma'} .
\tag{2.1}
$$

**Symbols**

- $\delta n_{\mathbf p\sigma}$: change of quasiparticle occupation (dimensionless); $\varepsilon_{\mathbf p}\simeq\mu+p_F(p-p_F)/m^*$: quasiparticle energy (J); $m^*$: effective mass (kg).
- $f$: Landau interaction function (J $\text{m}^3$); $F_l^{s,a}$: dimensionless Landau parameters, the Legendre moments of the spin-symmetric and antisymmetric parts of $f$ on the Fermi surface times the density of states.

A quasiparticle of energy $\epsilon$ above $\mu$ decays by exciting a particle–hole pair, and exclusion confines the final states to a shell of width $\epsilon$, so the decay rate goes as $\epsilon^2$:

$$
\frac{\hbar}{\tau}\propto\frac{\epsilon^2+(\pi k_BT)^2}{E_F}.
\tag{2.2}
$$

**Symbols**

- $\tau$: quasiparticle lifetime (s); $\epsilon=\varepsilon_{\mathbf p}-\mu$ (J); $E_F$: Fermi energy (J).

Since $\hbar/\tau\ll\epsilon$ as $\epsilon\to0$, quasiparticles are sharp exactly where low-temperature physics happens. Galilean invariance fixes the effective mass, and other responses follow:

$$
\frac{m^*}{m}=1+\frac{F_1^s}{3},\qquad
\frac{\kappa}{\kappa_0}=\frac{m^*/m}{1+F_0^s},\qquad
\frac{\chi}{\chi_0}=\frac{m^*/m}{1+F_0^a}.
\tag{2.3}
$$

**Symbols**

- $\kappa$, $\chi$: compressibility and spin susceptibility; $\kappa_0$, $\chi_0$: their free-gas values with the bare mass.

Liquid ³He is the cleanest Fermi liquid: at zero pressure $m^*/m\approx2.8$ ($F_1^s\approx5.4$) and $F_0^s\approx9$, so it is far stiffer than a free gas. The heat capacity is linear in $T$ with $m^*$ in place of $m$ (in heavy-fermion compounds $m^*/m$ reaches several hundred), and electron–electron scattering gives a resistivity going as $T^2$. The theory fails in one dimension, where the low-energy theory is a Luttinger liquid of separate spin and charge waves; near quantum critical points; in "strange metals" such as optimally doped cuprates, with resistivity linear in $T$; and at instabilities, the most important of which is the next section.

## 3. BCS superconductivity

Kamerlingh Onnes found in 1911 that mercury loses its resistance below 4.2 K. The theory took 46 years, because the gap depends on the coupling as $e^{-1/\lambda}$, which has no Taylor expansion about $\lambda=0$.

### 3.1 The Cooper instability

An electron passing through the crystal pulls the ions towards it; they respond on the slow time scale $1/\omega_D$, so a second electron arriving later finds excess positive charge. This retarded attraction, between electrons within about $\hbar\omega_D$ of the Fermi surface, competes with the screened Coulomb repulsion; where it wins it can be modelled as a constant attraction. The isotope effect, $T_c\propto M^{-1/2}$ (1950), was the clue that phonons are involved.

Cooper (1956) put two electrons in a singlet with opposite momenta on top of a Fermi sea that only blocks states with $\lvert\mathbf k\rvert<k_F$. With the pair state $\sum_{\mathbf k}\alpha_{\mathbf k}\lvert\mathbf k\uparrow,-\mathbf k\downarrow\rangle$ and a pair-scattering matrix element $-V$ (which includes the factor of inverse volume), the Schrödinger equation gives $(2\xi_k-E)\alpha_{\mathbf k}=V\sum'_{\mathbf k'}\alpha_{\mathbf k'}$, so

$$
1=V\sum_{\mathbf k}{}^{'}\frac{1}{2\xi_k-E}\ \simeq\ N(0)V\int_0^{\hbar\omega_D}\frac{d\xi}{2\xi+E_b},
\tag{3.1}
$$

**Symbols**

- $\xi_k=\varepsilon_k-E_F$: electron energy from the Fermi level (J); $\sum'$: sum over $0<\xi_k<\hbar\omega_D$; $\omega_D$: Debye frequency (rad/s).
- $V$: attraction (J); $N(0)$: density of states per spin at the Fermi level ($\text{J}^{-1}$), so that $N(0)V$ is dimensionless.
- $E=-E_b$: pair energy relative to $2E_F$; $E_b>0$ is the binding energy (J).

The integral is $\tfrac12\ln[(2\hbar\omega_D+E_b)/E_b]$, so for weak coupling

$$
E_b\simeq2\hbar\omega_D\,e^{-2/N(0)V}.
\tag{3.2}
$$

A bound state exists for *any* attraction. Without the Fermi sea a weak attraction in three dimensions binds nothing; the Fermi sea makes the density of states at threshold constant, as in two dimensions, and the integral diverges logarithmically. The Fermi sea is unstable to pairing. The pair is large, of size about $\hbar v_F/E_b$, and millions of others overlap it. The Cooper problem ignores that the other electrons pair too: it is the diagnosis, not the answer.

### 3.2 The BCS ground state and the gap equation

Bardeen, Cooper and Schrieffer (1957) kept only the scattering of pairs $(\mathbf k\uparrow,-\mathbf k\downarrow)\to(\mathbf k'\uparrow,-\mathbf k'\downarrow)$:

$$
H_{\rm BCS}=\sum_{\mathbf k\sigma}\xi_k\,c_{\mathbf k\sigma}^\dagger c_{\mathbf k\sigma}-\frac{V}{\mathcal V}\sum_{\mathbf k,\mathbf k'}{}^{'}c_{\mathbf k'\uparrow}^\dagger c_{-\mathbf k'\downarrow}^\dagger c_{-\mathbf k\downarrow}c_{\mathbf k\uparrow},
\tag{3.3}
$$

**Symbols**

- $c_{\mathbf k\sigma}$: electron annihilation operator; $\mathcal V$: sample volume ($\text{m}^3$); $\lambda\equiv N(0)V$, with $N(0)$ now per unit volume, is the dimensionless coupling.

Their variational state occupies each pair state with amplitude $v_k$:

$$
\lvert{\rm BCS}\rangle=\prod_{\mathbf k}\big(u_k+v_k\,c_{\mathbf k\uparrow}^\dagger c_{-\mathbf k\downarrow}^\dagger\big)\lvert0\rangle,\qquad u_k^2+v_k^2=1 .
\tag{3.4}
$$

**Symbols**

- $u_k$, $v_k$: real amplitudes (dimensionless); $v_k^2$ is the probability that the pair state $(\mathbf k\uparrow,-\mathbf k\downarrow)$ is occupied; $\lvert0\rangle$: the empty state.

Like a laser field, this state has no definite particle number; the conjugate variable, the overall phase of the $v_k$, is the macroscopic phase that the Josephson effect measures. Mean-field theory gives the same result more transparently. Define the **gap**

$$
\Delta=\frac{V}{\mathcal V}\sum_{\mathbf k}{}^{'}\langle c_{-\mathbf k\downarrow}c_{\mathbf k\uparrow}\rangle,
\qquad
H_{\rm MF}=\sum_{\mathbf k}\Big[\xi_k\big(c_{\mathbf k\uparrow}^\dagger c_{\mathbf k\uparrow}+c_{-\mathbf k\downarrow}^\dagger c_{-\mathbf k\downarrow}\big)-\Delta\,c_{\mathbf k\uparrow}^\dagger c_{-\mathbf k\downarrow}^\dagger-\Delta^*c_{-\mathbf k\downarrow}c_{\mathbf k\uparrow}\Big]+\frac{\mathcal V\lvert\Delta\rvert^2}{V},
\tag{3.5}
$$

**Symbols**

- $\Delta$: pair amplitude, the superconducting order parameter (J). It is complex, $\Delta=\lvert\Delta\rvert e^{i\phi}$.

by replacing one pair operator in each product by its mean (dropping the fluctuation term). The **Bogoliubov–Valatin** transformation diagonalises it,

$$
\gamma_{\mathbf k\uparrow}=u_k\,c_{\mathbf k\uparrow}-v_k\,c_{-\mathbf k\downarrow}^\dagger,
\qquad
\gamma_{-\mathbf k\downarrow}=u_k\,c_{-\mathbf k\downarrow}+v_k\,c_{\mathbf k\uparrow}^\dagger
\tag{3.6}
$$

**Symbols**

- $\gamma_{\mathbf k\sigma}$: quasiparticle operator, a coherent mixture of electron and hole; $\Delta$ is taken real.

This is the fermionic counterpart of (1.3), with $u^2+v^2=1$. The result is $H_{\rm MF}=E_0+\sum_{\mathbf k\sigma}E_k\gamma_{\mathbf k\sigma}^\dagger\gamma_{\mathbf k\sigma}$ with

$$
E_k=\sqrt{\xi_k^2+\lvert\Delta\rvert^2},
\tag{3.7}
$$

$$
u_k^2=\frac12\Big(1+\frac{\xi_k}{E_k}\Big),\qquad v_k^2=\frac12\Big(1-\frac{\xi_k}{E_k}\Big).
\tag{3.8}
$$

**Symbols**

- $E_k$: quasiparticle energy (J), at least $\lvert\Delta\rvert$; the minimum energy to break a pair is $2\lvert\Delta\rvert$.

The occupation $v_k^2$ is a Fermi step smeared over $\Delta$, even at $T=0$. Self-consistency, $\Delta=(V/\mathcal V)\sum'\langle c_{-\mathbf k\downarrow}c_{\mathbf k\uparrow}\rangle=(V/\mathcal V)\sum'u_kv_k$ with $u_kv_k=\Delta/2E_k$, gives at $T=0$

$$
1=\lambda\int_0^{\hbar\omega_D}\frac{d\xi}{\sqrt{\xi^2+\Delta_0^2}}=\lambda\,\mathrm{arcsinh}\frac{\hbar\omega_D}{\Delta_0},
\tag{3.9}
$$

$$
\Delta_0=\frac{\hbar\omega_D}{\sinh(1/\lambda)}\simeq2\hbar\omega_D\,e^{-1/\lambda}.
\tag{3.10}
$$

**Symbols**

- $\Delta_0$: gap at $T=0$ (J); $\lambda$ is about 0.17 for aluminium (Example 2).

The exponent is $-1/\lambda$, not the $-2/\lambda$ of (3.2): pairs formed cooperatively bind far more strongly than one pair on an inert Fermi sea. The **condensation energy** is

$$
\frac{E_s-E_n}{\mathcal V}=-\frac12N(0)\Delta_0^2 ,
\tag{3.11}
$$

**Symbols**

- $E_s$, $E_n$: ground-state energies of the superconducting and normal states (J).

tiny, because only electrons within $\Delta_0$ of the Fermi surface take part.

### 3.3 Finite temperature

At temperature $T$ thermally excited quasiparticles block pair states, and the gap equation acquires the factor $1-2f(E_k)=\tanh(E_k/2k_BT)$:

$$
\frac1\lambda=\int_0^{\hbar\omega_D}\frac{d\xi}{E}\tanh\frac{E}{2k_BT},\qquad E=\sqrt{\xi^2+\Delta(T)^2}.
\tag{3.12}
$$

$\Delta(T)$ falls to zero at $T_c$, where (3.12) with $\Delta=0$ gives $1/\lambda=\ln(2e^{\gamma_E}\hbar\omega_D/\pi k_BT_c)$:

$$
k_BT_c=\frac{2e^{\gamma_E}}{\pi}\hbar\omega_D\,e^{-1/\lambda}=1.134\,\hbar\omega_D\,e^{-1/\lambda},
\qquad
\frac{2\Delta_0}{k_BT_c}=\frac{2\pi}{e^{\gamma_E}}=3.528 .
\tag{3.13}
$$

**Symbols**

- $\gamma_E=0.5772$: Euler's constant; $T_c$: critical temperature (K).

The ratio is universal: $\omega_D$ and $\lambda$ cancel. Tunnelling gives close to 3.5 for aluminium and tin and about 4.3 for lead and mercury, where strong-coupling (Eliashberg) corrections matter. Near $T_c$, $\Delta(T)\simeq3.06\,k_BT_c\sqrt{1-T/T_c}$, the mean-field square root of a second-order transition, and the specific heat jumps by $\Delta C/C_n=12/7\zeta(3)=1.43$. Script 03 solves (3.12) and checks all of these numbers.

The superconducting state has a second length besides the penetration depth of §4: the pair size, or **coherence length**,

$$
\xi_0=\frac{\hbar v_F}{\pi\Delta_0},
\tag{3.14}
$$

**Symbols**

- $\xi_0$: BCS (Pippard) coherence length (m); $v_F$: Fermi velocity (m/s).

which is 1.6 μm in aluminium and 38 nm in niobium (Kittel's tabulated values). About $10^{11}$ electrons share a coherence volume in aluminium, which is why mean-field theory is essentially exact for conventional superconductors.

A claim of a new superconductor should be judged against three signatures (§11): zero resistance; the Meissner effect, meaning *expulsion* of a field on cooling in it, not merely exclusion of a field applied afterwards; and a thermodynamic transition with a gap seen in tunnelling, specific heat or optics.

## 4. Ginzburg–Landau theory, the Meissner effect, Josephson junctions and the Anderson–Higgs mechanism

### 4.1 Ginzburg–Landau theory

Ginzburg and Landau (1950) expanded the free energy near $T_c$ in a complex order parameter, before anyone knew what it was. Gor'kov (1959) derived the expansion from BCS theory: $\psi$ is proportional to the gap, with charge $q^*=-2e$ and mass $m^*=2m_e$:

$$
F=\int d^3x\Big[\alpha\lvert\psi\rvert^2+\frac\beta2\lvert\psi\rvert^4+\frac{1}{2m^*}\big\lvert(-i\hbar\nabla-q^*\mathbf A)\psi\big\rvert^2+\frac{\lvert\nabla\times\mathbf A\rvert^2}{2\mu_0}\Big],
\qquad \alpha=\alpha'(T-T_c).
\tag{4.1}
$$

**Symbols**

- $\psi$: order parameter with $\lvert\psi\rvert^2=n_s/2$ the pair density ($\text{m}^{-3/2}$); $n_s$: superconducting electron density ($\text{m}^{-3}$).
- $\alpha$ (J), $\alpha'$ (J/K), $\beta$ (J $\text{m}^3$): Landau coefficients, $\alpha',\beta>0$; $\mathbf A$: vector potential (T m); $\mu_0$: vacuum permeability (H/m).

This is the Landau–Ginzburg–Wilson functional of [Module 22](../22-renormalization-eft/README.md) §4 for a complex field coupled to electromagnetism. Below $T_c$ the minimum is $\lvert\psi\rvert^2=\lvert\alpha\rvert/\beta$, and the gradient terms define two lengths, over which $\lvert\psi\rvert$ recovers and a magnetic field decays:

$$
\xi_{\rm GL}=\frac{\hbar}{\sqrt{2m^*\lvert\alpha\rvert}},
\qquad
\lambda_L=\sqrt{\frac{m^*}{\mu_0q^{*2}\lvert\psi\rvert^2}}=\sqrt{\frac{m_e}{\mu_0n_se^2}},
\qquad
\kappa=\frac{\lambda_L}{\xi_{\rm GL}} .
\tag{4.2}
$$

**Symbols**

- $\xi_{\rm GL}$: coherence length (m); $\lambda_L$: London penetration depth (m); both diverge as $(1-T/T_c)^{-1/2}$. $\kappa$: Ginzburg–Landau parameter (dimensionless).

$\xi_{\rm GL}$ has the form of the healing length (1.7). For $\kappa<1/\sqrt2$ a normal–superconducting interface costs energy and the material is **type I**: it excludes field up to a critical field and then goes normal. For $\kappa>1/\sqrt2$ the interface energy is negative and, between two critical fields, field enters as a lattice of vortices each carrying one flux quantum, up to $B_{c2}=\Phi_0/2\pi\xi_{\rm GL}^2$ (Abrikosov, 1957): **type II**, which includes niobium, all magnet wire and all high-$T_c$ materials.

### 4.2 The Meissner effect

With $\lvert\psi\rvert$ uniform and $\psi=\lvert\psi\rvert e^{i\theta}$, the supercurrent $-\delta F/\delta\mathbf A$ is

$$
\mathbf j_s=\frac{q^*\lvert\psi\rvert^2}{m^*}\big(\hbar\nabla\theta-q^*\mathbf A\big).
\tag{4.3}
$$

**Symbols**

- $\mathbf j_s$: supercurrent density (A/$\text{m}^2$).

Taking the curl removes $\nabla\theta$ (where $\theta$ is smooth) and gives the London equation $\nabla\times\mathbf j_s=-\mathbf B/\mu_0\lambda_L^2$. With Ampère's law $\nabla\times\mathbf B=\mu_0\mathbf j_s$,

$$
\nabla^2\mathbf B=\frac{\mathbf B}{\lambda_L^2},
\tag{4.4}
$$

and a field parallel to a surface decays as $e^{-x/\lambda_L}$. A perfect conductor obeys only $\partial_t\mathbf B=0$ and keeps the field it had; a superconductor expels the field even when cooled in it (Meissner and Ochsenfeld, 1933), because the current responds to $\mathbf A$ itself. Free-electron estimates of $\lambda_L$ are 12.5 nm for aluminium and 22.5 nm for niobium; tabulated values are 16 nm and 39 nm.

### 4.3 Flux quantisation

Deep inside a thick ring $\mathbf j_s=0$, so $\hbar\nabla\theta=q^*\mathbf A$; integrating round the ring with $\psi$ single valued quantises the flux:

$$
\Phi=n\,\Phi_0,\qquad \Phi_0=\frac{h}{2e}=2.0678\times10^{-15}\ \text{Wb}.
\tag{4.5}
$$

**Symbols**

- $\Phi_0$: flux quantum (Wb), called $\Phi_s$ in [Module 12](../12-path-integrals/README.md) §4.3; $n$: integer. The measured factor 2 (1961) was direct evidence for pairing.

### 4.4 The Josephson effect

Join two superconductors by a weak link such as a 1–2 nm oxide barrier. Following Feynman (*Lectures* Vol. III, ch. 21), let the condensate amplitudes $\psi_j=\sqrt{n_j}e^{i\theta_j}$ obey $i\hbar\dot\psi_1=U_1\psi_1+K\psi_2$, $i\hbar\dot\psi_2=U_2\psi_2+K\psi_1$, with $U_1-U_2=q^*V$ and $K$ a real coupling. Substituting and separating real and imaginary parts, $\hbar\dot n_1=2K\sqrt{n_1n_2}\sin(\theta_2-\theta_1)$, and for $n_1\approx n_2$, $\hbar(\dot\theta_2-\dot\theta_1)=U_1-U_2$. These are the **Josephson relations** (Josephson, 1962):

$$
I=I_c\sin\varphi,\qquad \frac{d\varphi}{dt}=\frac{2eV}{\hbar},
\qquad
\varphi=\theta_2-\theta_1-\frac{2\pi}{\Phi_0}\int_1^2\mathbf A\cdot d\mathbf l .
\tag{4.6}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\varphi$ | gauge-invariant phase difference across the junction | rad |
| $I_c$ | junction critical current | A |
| $V$ | voltage across the junction; the sign follows from the choice of which side is 1 | V |

The two-level system of [Module 02](../02-formalism/README.md) has become an electrical law. At $V=0$ a supercurrent up to $I_c$ flows (dc effect); at constant $V$ the current oscillates at $f=(2e/h)V=K_JV$, with the Josephson constant $K_J=483\,597.848\ldots$ GHz/V (ac effect), and under microwaves of frequency $f$ the current–voltage curve has steps at $V_n=nf/K_J$ (Shapiro steps), which realise the volt (Example 3). For a tunnel junction, $I_cR_n=\pi\Delta(0)/2e$ at $T=0$ (Ambegaokar and Baratoff, 1963; $R_n$ is the normal-state resistance). Two junctions in a loop form a dc SQUID, modulated by flux with period $\Phi_0$ ([Module 12](../12-path-integrals/README.md) §4.3).

### 4.5 The Anderson–Higgs mechanism

Write the electromagnetic Lagrangian density in the superconductor with the GL kinetic term at fixed $\lvert\psi\rvert$:

$$
\mathcal L=\frac{\varepsilon_0}{2}\mathbf E^2-\frac{\mathbf B^2}{2\mu_0}-\frac{q^{*2}\lvert\psi\rvert^2}{2m^*}\Big(\mathbf A-\frac{\hbar}{q^*}\nabla\theta\Big)^2+\dots
\tag{4.7}
$$

**Symbols**

- $\varepsilon_0$: vacuum permittivity (F/m); $\mathbf E$: electric field (V/m).

The phase appears only in $\mathbf A-(\hbar/q^*)\nabla\theta$, so a gauge transformation absorbs it ("unitary gauge"), leaving a mass term $-\mathbf A^2/2\mu_0\lambda_L^2$. The field equation becomes the Proca equation, and transverse waves obey

$$
\omega^2=c^2k^2+\frac{c^2}{\lambda_L^2}
\quad\Longleftrightarrow\quad
m_\gamma c^2=\frac{\hbar c}{\lambda_L},
\tag{4.8}
$$

**Symbols**

- $m_\gamma$: effective photon mass inside the superconductor (kg); $c$: speed of light (m/s).

5.1 eV for niobium. The Meissner decay is the Yukawa decay of a massive field. A neutral superfluid has a gapless phase (Goldstone) mode, the Bogoliubov sound of §1; in a superconductor that mode is "eaten" and becomes the longitudinal polarisation of the massive photon, which in a metal sits at the plasma frequency (Anderson, 1963). Higgs, Englert and Brout, and Guralnik, Hagen and Kibble made the relativistic version in 1964; it gives the $W$ and $Z$ their mass ([Module 24](../24-standard-model/README.md)). The amplitude ("Higgs") mode of $\lvert\psi\rvert$, at energy $2\Delta$, was seen in NbSe$_2$ by Raman scattering (1980) and in NbN by terahertz spectroscopy (Matsunaga et al., Science 345, 1145, 2014). No local gauge symmetry is actually broken (Elitzur's theorem); the gauge-invariant content is the Meissner effect.

## 5. Strong correlations: Mott insulators and quantum magnetism

### 5.1 The Hubbard model and the Mott insulator

The Hubbard model was introduced in [Module 11](../11-identical-particles/README.md) §7:

$$
H=-t\sum_{\langle ij\rangle\sigma}\big(c_{i\sigma}^\dagger c_{j\sigma}+{\rm h.c.}\big)+U\sum_in_{i\uparrow}n_{i\downarrow}.
\tag{5.1}
$$

**Symbols**

- $t$: nearest-neighbour hopping (J); $U$: on-site repulsion (J); $n_{i\sigma}=c_{i\sigma}^\dagger c_{i\sigma}$; $\langle ij\rangle$: nearest-neighbour pairs.

At half filling band theory predicts a metal. For $U$ much larger than the bandwidth $2zt$ ($z$ neighbours) every hop costs $U$, charge freezes, and the system is a **Mott insulator** with a charge gap of roughly $U-2zt$. Its spins remain, coupled antiferromagnetically by virtual hopping with $J=4t^2/U$ (Module 11). NiO is the textbook case: Ni²⁺ has a partly filled $e_g$ shell, so band theory without magnetic order predicts a metal, yet NiO is a green, transparent insulator with a gap of about 4 eV that stays insulating far above its Néel temperature of 523 K. (Strictly, NiO and the cuprates are **charge-transfer insulators**, whose lowest charge excitation moves an electron from oxygen to the metal; Zaanen, Sawatzky and Allen, 1985.) A Mott insulator differs from a **Slater insulator**, where magnetic order opens the gap and it closes above the Néel temperature, and from an **Anderson insulator** (§9), localised by disorder. Doped, it is the parent of cuprate superconductivity (§11).

### 5.2 The Heisenberg model and spin waves

Deep in the Mott state, at low energy, only spins remain:

$$
H=J\sum_{\langle ij\rangle}\mathbf S_i\cdot\mathbf S_j .
\tag{5.2}
$$

**Symbols**

- $\mathbf S_i$: dimensionless spin operator on site $i$, spin $S$; $J$: exchange constant (J). $J>0$ is antiferromagnetic, $J<0$ ferromagnetic.

*Ferromagnet* ($J=-\lvert J\rvert$). The fully polarised state is the exact ground state. The Holstein–Primakoff representation maps each spin onto a boson $a_i$ counting the units by which $S^z_i$ is lowered:

$$
S_i^z=S-a_i^\dagger a_i,\qquad S_i^+\simeq\sqrt{2S}\,a_i,\qquad S_i^-\simeq\sqrt{2S}\,a_i^\dagger .
\tag{5.3}
$$

**Symbols**

- $a_i$: boson (spin-deviation) operator on site $i$; $S_i^\pm=S_i^x\pm iS_i^y$: spin raising and lowering operators.

Dropping terms of relative order $\langle a^\dagger a\rangle/2S$ and substituting in (5.2) gives $H=E_0+\sum_{\mathbf k}\hbar\omega_{\mathbf k}a_{\mathbf k}^\dagger a_{\mathbf k}$, with

$$
\hbar\omega_{\mathbf k}=\lvert J\rvert Sz\,(1-\gamma_{\mathbf k}),\qquad \gamma_{\mathbf k}=\frac1z\sum_{\boldsymbol\delta}e^{i\mathbf k\cdot\boldsymbol\delta}
\;\xrightarrow{\ ka\ll1\ }\;\hbar\omega\simeq Dk^2 ,
\tag{5.4}
$$

**Symbols**

- $a_{\mathbf k}$: magnon annihilation operator; $\boldsymbol\delta$: vectors to the $z$ nearest neighbours; $a$: lattice constant (m); $D$: spin-wave stiffness (J $\text{m}^2$), $D=\lvert J\rvert Sa^2$ for a simple cubic lattice.

The thermal magnon density is then $\zeta(\tfrac32)(k_BT/4\pi D)^{3/2}$, each magnon removing one unit of moment: Bloch's $T^{3/2}$ law (Problem 7). In two dimensions the integral diverges and there is no order at $T>0$ (the Mermin–Wagner theorem).

*Antiferromagnet* ($J>0$, bipartite lattice). The Néel state is not an eigenstate. Rotating one sublattice by $\pi$ and applying (5.3) gives anomalous terms $a_ia_j$ like (1.2), and a Bogoliubov transformation gives

$$
\hbar\omega_{\mathbf k}=JSz\sqrt{1-\gamma_{\mathbf k}^2},
\qquad
\langle S^z\rangle_{\rm sublattice}=S-\frac1N\sum_{\mathbf k}\frac12\Big(\frac{1}{\sqrt{1-\gamma_{\mathbf k}^2}}-1\Big).
\tag{5.5}
$$

**Symbols**

- $\langle S^z\rangle_{\rm sublattice}$: ordered moment per site in units of $\hbar$ (dimensionless); $N$: number of sites.

The spectrum is linear at small $k$. The sum in (5.5), the zero-point reduction of the moment (the analogue of the depletion (1.8)), is 0.197 on the square lattice, so a spin-½ antiferromagnet orders with $0.303$ instead of $0.5$ (quantum Monte Carlo: 0.307). In one dimension it diverges: no Néel order even at $T=0$. The Bethe-ansatz spin-½ chain has energy $J(\tfrac14-\ln2)$ per bond and gapless spin-½ excitations (spinons); integer-spin chains are gapped (Haldane, 1983). La₂CuO₄, a spin-½ square-lattice antiferromagnet with $J\approx0.13$ eV, orders near 320 K only because of weak coupling between planes.

### 5.3 Magnetism of real minerals

Rock magnetism is superexchange through oxygen, whose sign depends on bond angle and $d$-orbital filling (the Goodenough–Kanamori rules); a 180° Fe³⁺–O–Fe³⁺ bond is strongly antiferromagnetic.

- **Magnetite**, Fe₃O₄, is an inverse spinel: Fe³⁺ on the tetrahedral (A) site, Fe³⁺ and Fe²⁺ on the octahedral (B) sites. A–O–B superexchange aligns the sublattices antiparallel; the Fe³⁺ moments (5 $\mu_B$ each) cancel and the Fe²⁺ moment of 4 $\mu_B$ per formula unit remains (measured 4.1 $\mu_B$): a **ferrimagnet**, with Curie temperature about 580 °C. At the Verwey transition near 120 K the B-site electrons order, a fingerprint for magnetite in rocks.
- **Hematite**, α-Fe₂O₃, is an antiferromagnet (Néel temperature near 675 °C) whose weak net moment comes from canting by the Dzyaloshinskii–Moriya interaction $\mathbf D\cdot(\mathbf S_i\times\mathbf S_j)$, a spin–orbit effect allowed by its symmetry. Below the Morin transition near 260 K the canting vanishes.
- **Pyrrhotite**, Fe₇S₈, is ferrimagnetic because ordered vacancies leave its two sublattices unequally filled.

These minerals carry palaeomagnetic remanence and crustal anomalies, and the depth to the bottom of magnetic sources estimates the depth of magnetite's 580 °C Curie isotherm. None of this magnetism would exist without exchange, a consequence of antisymmetry ([Module 11](../11-identical-particles/README.md) §2).

## 6. Quantum phase transitions: the transverse-field Ising chain

At $T=0$ a field or pressure can drive a transition between ground states, with quantum fluctuations in place of thermal ones. The simplest example is solved exactly:

$$
H=-J\sum_{i}Z_iZ_{i+1}-h\sum_iX_i .
\tag{6.1}
$$

**Symbols**

- $J>0$: Ising coupling (J); $h\ge0$: transverse field in energy units (J), for example $g\mu_BB/2$ for a spin-½ moment in a field $B$; $X_i$, $Z_i$: Pauli matrices on site $i$; $L$: number of sites.

At $h=0$ the ground states are the two ferromagnets, $\langle Z\rangle=\pm1$; for $h\gg J$ it is $\lvert{\to}{\to}\cdots\rangle$ with $\langle Z\rangle=0$. The Kramers–Wannier duality $\mu^x_{i+1/2}=Z_iZ_{i+1}$, $\mu^z_{i+1/2}=\prod_{j\le i}X_j$ maps (6.1) to itself with $J\leftrightarrow h$, so if there is one transition it is at $h=J$.

*Exact solution.* Exchange $X\leftrightarrow Z$ and apply the Jordan–Wigner transformation of [Module 11](../11-identical-particles/README.md) §3.6: $Z_i=1-2c_i^\dagger c_i$, $X_iX_{i+1}=(c_i^\dagger-c_i)(c_{i+1}^\dagger+c_{i+1})$. The result is quadratic but does not conserve fermion number. With $c_j=L^{-1/2}\sum_ke^{ikj}c_k$,

$$
H=\sum_k\Big[2(h-J\cos k)\,c_k^\dagger c_k-iJ\sin k\,\big(c_k^\dagger c_{-k}^\dagger+c_kc_{-k}\big)\Big]-hL ,
\tag{6.2}
$$

which pairs $k$ with $-k$ exactly as BCS theory pairs $\mathbf k\uparrow$ with $-\mathbf k\downarrow$. A Bogoliubov transformation $\gamma_k=u_kc_k+iv_kc_{-k}^\dagger$ diagonalises it:

$$
H=\sum_k\varepsilon_k\Big(\gamma_k^\dagger\gamma_k-\frac12\Big),
\qquad
\varepsilon_k=2\sqrt{J^2+h^2-2Jh\cos k}.
\tag{6.3}
$$

**Symbols**

- $c_k$: Jordan–Wigner fermion in momentum space; $k$: lattice momentum (rad per site); $\gamma_k$: Bogoliubov fermion; $\varepsilon_k$: quasiparticle energy (J).

The gap is at $k=0$:

$$
\Delta=\min_k\varepsilon_k=2\lvert J-h\rvert ,
\tag{6.4}
$$

and closes at $h=J$, where $\varepsilon_k=4J\lvert\sin(k/2)\rvert$ is linear with velocity $2Ja/\hbar$. The ground-state energy per site, $-(1/2\pi)\int_0^{2\pi}(\varepsilon_k/2)dk$, is $-4J/\pi$ at $h=J$. A quasiparticle is a flipped spin for $h>J$ and a domain wall for $h<J$; duality exchanges them.

*Boundary conditions.* On a ring the parity $P=\prod_iX_i$ is conserved; for $P=+1$ the fermions are antiperiodic ($k=\pi(2n+1)/L$), for $P=-1$ periodic ($k=2\pi n/L$) with an unpaired $k=0$ mode that must be occupied. For $h<J$ the two sectors' ground states, cat states of the two ferromagnets, are split by an amount exponentially small in $L$. Script 01 reproduces both sectors by exact diagonalisation to $10^{-13}J$.

*Critical exponents.* The gap vanishes as $\lvert h-J\rvert^{\nu z}$ with $z=1$ (linear dispersion) and $\nu=1$. Pfeuty (1970) evaluated the asymptotic correlation function as a Toeplitz determinant:

$$
m=\langle Z\rangle=\Big(1-\frac{h^2}{J^2}\Big)^{1/8}\quad(h<J),
\tag{6.5}
$$

**Symbols**

- $m$: spontaneous magnetisation (dimensionless), obtained as $\sqrt{\lim_{r\to\infty}\langle Z_0Z_r\rangle}$.

so $\beta=1/8$: the exponents of the *two-dimensional classical* Ising model ([Module 22](../22-renormalization-eft/README.md)), because the imaginary-time path integral of a $d$-dimensional quantum system is a $(d+1)$-dimensional classical one ([Module 12](../12-path-integrals/README.md) §5.3). At $T>0$ imaginary time has extent $\hbar/k_BT$, and above $h=J$ a "quantum critical fan" opens in which $k_BT$ is the only energy scale.

*Real systems.* CoNb₂O₆ contains Ising chains of Co²⁺ spins, driven critical by a transverse field of about 5.5 T. There, weak interchain coupling acts as a small longitudinal field, for which Zamolodchikov (1989) predicted eight particles with masses fixed by the Lie algebra $E_8$, the lightest two in the golden ratio; Coldea et al. (Science 327, 177, 2010) measured a ratio close to 1.618 by neutron scattering. LiHoF₄ has a transverse-field critical point near 5 T (Bitko, Rosenbaum and Aeppli, 1996).

## 7. Tensor networks

### 7.1 Matrix product states

A state of $L$ sites with $d$ states each has $d^L$ amplitudes. Cut the chain after site $\ell$ and write the amplitudes as a $d^\ell\times d^{L-\ell}$ matrix. Its SVD is the Schmidt decomposition ([Module 13](../13-density-matrices-entanglement/README.md)):

$$
\lvert\psi\rangle=\sum_{\alpha=1}^{\chi_\ell}\lambda_\alpha\,\lvert\alpha\rangle_A\lvert\alpha\rangle_B,
\qquad
S_\ell=-\sum_\alpha\lambda_\alpha^2\ln\lambda_\alpha^2 .
\tag{7.1}
$$

**Symbols**

- $\lambda_\alpha\ge0$: Schmidt coefficients, $\sum\lambda_\alpha^2=1$; $\chi_\ell$: Schmidt rank at the cut; $S_\ell$: entanglement entropy of the left block (nats).

Repeating the SVD at every cut writes any state exactly as a product of matrices, a **matrix product state** (MPS):

$$
\psi_{s_1s_2\cdots s_L}=A_1^{s_1}A_2^{s_2}\cdots A_L^{s_L},
\tag{7.2}
$$

**Symbols**

- $s_j\in\{1,\dots,d\}$: local state of site $j$; $A_j^{s_j}$: a $\chi_{j-1}\times\chi_j$ matrix for each $s_j$ (with $\chi_0=\chi_L=1$); $\chi=\max_j\chi_j$: bond dimension.

Exact representation needs $\chi$ up to $d^{L/2}$. The gain is truncation: keeping the $\chi$ largest Schmidt values costs a squared-norm error equal to the discarded weight $\sum_{\alpha>\chi}\lambda_\alpha^2$ (Eckart–Young, as in truncated-SVD regularisation). An MPS has about $Ld\chi^2$ parameters, linear in $L$.

### 7.2 Why it works: the area law

A random state has $S_{L/2}\approx(L/2)\ln d$ (Page, 1993), a volume law that no small $\chi$ can represent. Ground states of local Hamiltonians are atypical. For gapped one-dimensional Hamiltonians Hastings (2007) proved

$$
S_\ell\le S_{\max}(\xi_c,d)\quad\text{for all }\ell, L,
\tag{7.3}
$$

**Symbols**

- $\xi_c$: correlation length, set by the gap; $S_{\max}$: a constant independent of $\ell$ and $L$.

the **area law**: entanglement scales with the boundary (a point, in one dimension), not the volume. With bounds on the decay of the Schmidt spectrum (Verstraete and Cirac, 2006) this guarantees that a bond dimension independent of $L$ suffices: only degrees of freedom within $\xi_c$ of the cut are entangled across it. At a critical point conformal field theory gives a logarithmic violation (Holzhey, Larsen and Wilczek 1994; Calabrese and Cardy 2004):

$$
S_\ell=\frac{c}{3}\ln\Big[\frac{L}{\pi}\sin\frac{\pi\ell}{L}\Big]+s_1\ \ \text{(periodic)},\qquad
S_\ell=\frac{c}{6}\ln\Big[\frac{2L}{\pi}\sin\frac{\pi\ell}{L}\Big]+s_1'\ \ \text{(open)},
\tag{7.4}
$$

**Symbols**

- $c$: central charge of the critical theory (dimensionless): $\tfrac12$ for the critical Ising chain, 1 for the spin-½ Heisenberg chain; $s_1$, $s_1'$: non-universal constants.

Scripts 01 and 02 find $c=0.50$ and $0.52$. The required $\chi$ then grows only as a power of $L$. In two dimensions $S$ scales with boundary length, so an MPS on a cylinder of width $W$ needs $\chi\sim e^{\alpha W}$; DMRG reaches widths of about 10–16, and projected entangled-pair states (PEPS) are used beyond. [Module 27](../27-entanglement-in-field-theory/README.md) develops (7.4).

### 7.3 DMRG and TEBD

White's density-matrix renormalisation group (1992) is variational minimisation of $\langle\psi\vert H\vert\psi\rangle$ over MPS of fixed $\chi$. Write $H$ as a matrix product operator (for (6.1), a $3\times3$ matrix of operators per site) and sweep: at each pair of sites, contract the rest into left and right "environments", solve the resulting $d^2\chi^2$-dimensional eigenproblem by Lanczos, split by SVD keeping $\chi$ values, move on. Script 02 does this in about 150 lines and reaches machine precision for a 60-site critical chain with $\chi=40$.

Time-evolving block decimation (TEBD; Vidal 2004) applies $e^{-iH\delta t/\hbar}$ as Trotterised two-site gates with SVD truncation. After a quench entanglement grows linearly in time, so $\chi$ grows exponentially and only times of tens of $\hbar/J$ are reachable. This is also why quantum-advantage claims need highly entangled states: IBM's 127-qubit kicked-Ising experiment (Kim et al., Nature 618, 500, 2023) was reproduced classically within weeks.

## 8. Thermalisation and its failure

### 8.1 The eigenstate thermalisation hypothesis

An isolated system evolves unitarily and its entropy never changes, yet isolated cold-atom systems relax to thermal values. With $\lvert\psi(0)\rangle=\sum_nc_n\lvert n\rangle$, the long-time average of $O$ is $\sum_n\lvert c_n\rvert^2O_{nn}$, which remembers every $\lvert c_n\rvert^2$; it is thermal only if $O_{nn}$ is a smooth function of energy. The **eigenstate thermalisation hypothesis** (Deutsch 1991; Srednicki 1994) asserts that for few-body observables in chaotic systems

$$
\langle m\vert O\vert n\rangle=O(\bar E)\,\delta_{mn}+e^{-S(\bar E)/2}f_O(\bar E,\omega)\,R_{mn},
\tag{8.1}
$$

**Symbols**

- $\bar E=(E_m+E_n)/2$ (J), $\hbar\omega=E_m-E_n$; $O(\bar E)$: microcanonical average (units of $O$); $S(\bar E)$: entropy in units of $k_B$; $f_O$: smooth function (units of $O$); $R_{mn}$: random numbers of zero mean and unit variance.

Each eigenstate is then thermal for local observables, and the exponentially small off-diagonal elements produce relaxation. Information is not lost but dispersed into non-local correlations: a subsystem looks thermal because it is entangled with the rest (measured in a six-site Bose–Hubbard system by Kaufman et al., Science 353, 794, 2016). ETH is a hypothesis supported by numerics. Integrable systems violate it and relax to a generalised Gibbs ensemble (the "quantum Newton's cradle", Kinoshita, Wenger and Weiss, Nature 440, 900, 2006), and "quantum many-body scars" are rare non-thermal eigenstates (§10). Chaotic spectra show level repulsion (Wigner–Dyson statistics), localised or integrable ones uncorrelated (Poisson) levels. With spacings $s_n=E_{n+1}-E_n$, the ratio

$$
r_n=\frac{\min(s_n,s_{n-1})}{\max(s_n,s_{n-1})},\qquad
\langle r\rangle_{\rm Poisson}=2\ln2-1=0.386,\quad \langle r\rangle_{\rm GOE}\approx0.531,
\tag{8.2}
$$

needs no unfolding of the density of states (Oganesyan and Huse, 2007; the GOE value is numerical, from Atas et al. 2013).

### 8.2 Many-body localisation and its contested status

Basko, Aleiner and Altshuler (2006) argued that weakly interacting electrons in strong disorder stay localised at finite energy density. Numerics on the random-field Heisenberg chain, $H=J\sum\mathbf S_i\cdot\mathbf S_{i+1}+\sum_ih_iS^z_i$ with $h_i$ uniform in $[-W,W]$, showed a crossover from GOE to Poisson statistics near $W\approx3.5$–$4J$ for up to about 22 spins (Pal and Huse 2010; Luitz, Laflorencie and Alet 2015). The proposed **many-body localised** (MBL) phase is described by quasi-local conserved operators $\tau_i^z$ ("l-bits"):

$$
H=\sum_i\tilde h_i\tau_i^z+\sum_{i<j}J_{ij}\tau_i^z\tau_j^z+\dots,\qquad J_{ij}\sim J_0\,e^{-\lvert i-j\rvert/\kappa}.
\tag{8.3}
$$

**Symbols**

- $\tau_i^z$: l-bit operators with eigenvalues $\pm1$; $\tilde h_i$, $J_{ij}$: effective fields and couplings (J); $\kappa$: localisation length of the couplings (sites).

Eigenstates are l-bit product states with area-law entanglement, so ETH fails. Distant l-bits dephase after $\hbar/J_{ij}$, so entanglement after a quench grows as $\ln t$ (Bardarson, Pollmann and Moore, 2012). Imbrie (2016) proved MBL for a spin chain under an unproved assumption about level statistics. Experiments see long-lived memory of initial conditions (Schreiber et al., Science 349, 842, 2015; Choi et al., Science 352, 1547, 2016; Smith et al., Nature Physics 12, 907, 2016). Since 2019 the existence of an MBL *phase*, stable as $L\to\infty$ and $t\to\infty$, has been disputed:

- Šuntajs, Bonča, Prosen and Vidmar (Phys. Rev. E 102, 062144, 2020) found the apparent critical disorder drifting upwards with system size; Sels and Polkovnikov (Phys. Rev. E 104, 054105, 2021) found slow dynamics deep in the supposedly localised regime.
- Abanin et al. (Ann. Phys. 427, 168415, 2021) replied that the drift is a finite-size effect consistent with MBL at larger $W$.
- **Avalanches** (De Roeck and Huveneers, 2017): a rare thermal region can thermalise its surroundings. This argues against MBL in two and more dimensions and, in one, puts any transition at much stronger disorder than early numerics suggested (Morningstar et al., Phys. Rev. B 105, 174205, 2022).

As of 2026: localisation and memory in strongly disordered systems are established on every scale experiments and exact numerics reach. Whether this is a true phase in one dimension is unresolved; in higher dimensions most practitioners expect not.

## 9. Anderson localisation and weak localisation

### 9.1 The Anderson model and transfer matrices

Anderson's (1958) model is a tight-binding lattice with random site energies:

$$
H=\sum_n\epsilon_n\lvert n\rangle\langle n\rvert-t\sum_n\big(\lvert n\rangle\langle n+1\rvert+\lvert n+1\rangle\langle n\rvert\big),\qquad \epsilon_n\in[-W/2,W/2]\ \text{uniform}.
\tag{9.1}
$$

**Symbols**

- $\epsilon_n$: on-site energy of site $n$ (J), independent random variables of variance $W^2/12$; $W$: disorder strength (J); $t$: hopping (J). Without disorder $E=-2t\cos k$, a band of width $4t$.

In one dimension $-t\psi_{n+1}-t\psi_{n-1}+\epsilon_n\psi_n=E\psi_n$ is propagated by $2\times2$ transfer matrices, as for layered media ([Module 03](../03-one-dimensional-systems/README.md) §5):

$$
\begin{pmatrix}\psi_{n+1}\\\psi_n\end{pmatrix}=M_n\begin{pmatrix}\psi_n\\\psi_{n-1}\end{pmatrix},\qquad
M_n=\begin{pmatrix}(\epsilon_n-E)/t&-1\\1&0\end{pmatrix},\qquad\det M_n=1.
\tag{9.2}
$$

**Symbols**

- $\psi_n$: wavefunction amplitude on site $n$; $E$: energy (J); $M_n$: transfer matrix of site $n$ (dimensionless).

Furstenberg's theorem states that a product of independent random unimodular matrices (not all commuting) grows exponentially with probability one:

$$
\gamma(E)=\lim_{N\to\infty}\frac1N\ln\big\lVert M_N\cdots M_1\mathbf v\big\rVert>0,\qquad \xi_{\rm loc}=\frac{1}{\gamma}.
\tag{9.3}
$$

**Symbols**

- $\gamma$: Lyapunov exponent (per site); $\xi_{\rm loc}$: localisation length (sites); $\mathbf v$: any starting vector.

A solution decaying from one end grows at the other, so *every* state of a disordered chain is localised, $\lvert\psi_n\rvert\sim e^{-\lvert n-n_0\rvert/\xi_{\rm loc}}$, however weak the disorder.

### 9.2 The localisation length at weak disorder

Treat each site as a weak scatterer. For a plane wave of wavenumber $k$, the Born reflection amplitude of site $n$ has magnitude $\lvert r_n\rvert=\lvert\epsilon_n\rvert/(2t\sin k)$. Adding one scatterer to a segment with transmission $T$ multiplies $T$ by $T_n/\lvert1-r'r_ne^{i\phi}\rvert^2$, where $r'$ is the segment's reflection amplitude and $\phi$ a propagation phase. If $\phi$ is uniformly distributed, $\langle\ln\lvert1-r'r_ne^{i\phi}\rvert^2\rangle=0$ for $\lvert r'r_n\rvert<1$, so $\langle\ln T\rangle$ decreases by $-\ln(1-\lvert r_n\rvert^2)\simeq\lvert r_n\rvert^2$ per site. Then $\langle\ln T\rangle=-2L/\xi_{\rm loc}$ with

$$
\frac{1}{\xi_{\rm loc}}=\frac{\langle\epsilon^2\rangle}{8t^2\sin^2k}=\frac{W^2}{24\,(4t^2-E^2)} .
\tag{9.4}
$$

This is the Thouless result. Note first that it is $\langle\ln T\rangle$ that decays linearly. $\ln T$ is a sum of nearly independent terms, so it is normal and $T$ log-normal, with a variance twice its mean (Anderson, Thouless, Abrahams and Fisher, Phys. Rev. B 22, 3519, 1980), and $\langle T\rangle$ is dominated by rare transparent samples:

$$
\langle\ln T\rangle=-\frac{2L}{\xi_{\rm loc}},\qquad \operatorname{var}(\ln T)\simeq\frac{4L}{\xi_{\rm loc}}\quad(L\gg\xi_{\rm loc}).
\tag{9.5}
$$

Second, at the band centre $E=0$ the phase advance per site is a quarter cycle, the phases are not random, and the exact result (Kappus and Wegner, 1981; Derrida and Gardner, 1984) is smaller by $8\Gamma(\tfrac34)^2/\Gamma(\tfrac14)^2=0.914$, so $\xi_{\rm loc}(0)=105.0\,t^2/W^2$ instead of $96\,t^2/W^2$. Script 04 confirms (9.4), (9.5) and this anomaly by transfer matrices.

### 9.3 Dimension and the scaling theory

Abrahams, Anderson, Licciardello and Ramakrishnan (1979) organised localisation around one quantity, the dimensionless conductance $g=G/(e^2/h)$ of a cube of side $L$, and assumed that its flow under $L\to bL$ depends only on $g$ itself:

$$
\beta(g)=\frac{d\ln g}{d\ln L}\simeq
\begin{cases}d-2-a/g,& g\gg1\ \text{(Ohm's law plus interference correction)}\\ \ln(g/g_c'),& g\ll1\ \text{(localised, }g\sim e^{-L/\xi_{\rm loc}})\end{cases}
\tag{9.6}
$$

**Symbols**

- $G$: conductance (S); $d$: dimension; $a>0$: coefficient of the weak-localisation correction for systems with time-reversal and spin-rotation symmetry; $g_c'$: constant.

In $d\le2$, $\beta<0$ everywhere and every state is eventually localised (in two dimensions only logarithmically, so a good metal film can have a localisation length of kilometres). In $d=3$, $\beta$ crosses zero at $g_c$: a mobility edge and a genuine metal–insulator critical point. Strong spin–orbit coupling reverses the sign of $a$ (antilocalisation). Localisation of matter waves was observed in one dimension with condensates (Billy et al., Nature 453, 891, 2008; Roati et al., Nature 453, 895, 2008) and of ultrasound in three dimensions (Hu et al., Nature Physics 4, 945, 2008); claims for light in three dimensions have not survived scrutiny.

### 9.4 Localisation in a layered Earth

An acoustic wave at normal incidence on layers of constant density and random sound speed obeys $p''+(\omega/c(x))^2p=0$ with $p$, $p'$ continuous: a one-dimensional Schrödinger equation. Write $(c_0/c)^2=1+\eta(x)$ with $\langle\eta\rangle=0$. The argument of §9.2 with the Born reflectivity of a slab gives

$$
\gamma(\omega)=\frac{k_0^2\,S_\eta(2k_0)}{8},\qquad S_\eta(q)=\int_{-\infty}^\infty\langle\eta(0)\eta(x)\rangle e^{iqx}dx,\qquad k_0=\frac{\omega}{c_0}.
\tag{9.7}
$$

**Symbols**

- $\eta(x)$: relative fluctuation of the squared slowness (dimensionless); $c_0$: reference speed with $c_0^{-2}=\langle c^{-2}\rangle$ (m/s); $S_\eta$: power spectrum of $\eta$ (m); $\gamma$: amplitude decay rate of the transmitted wave (1/m).

The medium backscatters through its Fourier component at $2k_0$, the Bragg condition of reflectivity modelling. For independent layers of thickness $d$, $S_\eta(q)=\langle\eta^2\rangle d\,\mathrm{sinc}^2(qd/2)$, so $\gamma\propto\omega^2$ at low frequency. Script 04 checks (9.7) for 1 m layers with ±15 % speed variations: the localisation length is 24 km at 50 Hz and 0.37 km at 480 Hz. A pulse loses amplitude to interfering multiple reflections and looks attenuated in a perfectly elastic medium: the O'Doherty–Anstey effect (Geophysical Prospecting 19, 430, 1971), or stratigraphic filtering, is one-dimensional Anderson localisation.

### 9.5 Weak localisation and coherent backscattering

A wave returning to its start can traverse a loop in either direction; in reciprocal media the two time-reversed paths have identical phase, so the return probability is *twice* the classical one. Fewer waves travel on, and in a two-dimensional metal the conductivity is reduced by (with spin degeneracy)

$$
\delta\sigma=-\frac{e^2}{\pi^2\hbar}\ln\frac{L_\phi}{\ell},
\tag{9.8}
$$

**Symbols**

- $\delta\sigma$: correction to the sheet conductance (S); $e^2/\pi^2\hbar=2.47\times10^{-5}$ S; $L_\phi$: phase-coherence length, limited by inelastic scattering and decreasing with temperature (m); $\ell$: elastic mean free path (m).

A magnetic field gives the paths an Aharonov–Bohm phase difference $4\pi\Phi/(h/e)$ and removes the correction: negative magnetoresistance, setting in near $\hbar/4eL_\phi^2$ (0.16 mT for $L_\phi=1\ \mu$m).

For classical waves the same pairing produces **coherent backscattering**, a cone of doubled intensity of angular width about $\lambda/\ell$ in the backscattering direction, seen with light in 1984–85. Its seismic counterpart was observed by Larose, Margerin, van Tiggelen and Campillo (PRL 93, 048501, 2004) on the Puy des Goules volcano: with a reproducible vertical impact at 15–30 Hz, the coda energy near the source was enhanced by a factor close to 2 within a spot about one wavelength wide, appearing about 0.7 s after the shot and stable by 1.7 s. The reciprocity behind it also underlies ambient-noise interferometry (Problem 11).

## 10. Quantum simulators

Feynman (1982) suggested studying a hard quantum model by building it. **Cold atoms in optical lattices.** Counter-propagating beams of wavelength $\lambda_L$ make a potential $V_0\sin^2(\pi x/a)$, period $a=\lambda_L/2$, with energy unit $E_r=\hbar^2\pi^2/2ma^2$ (the recoil energy). Bosons in the lowest band realise the **Bose–Hubbard model**,

$$
H=-J\sum_{\langle ij\rangle}b_i^\dagger b_j+\frac U2\sum_in_i(n_i-1)-\mu\sum_in_i,
\tag{10.1}
$$

**Symbols**

- $b_i$: boson annihilation operator in the Wannier orbital of site $i$; $n_i=b_i^\dagger b_i$; $J$: tunnelling (J), from the width of the lowest Bloch band; $U=g\int\lvert w\rvert^4d^3x$: on-site interaction (J), with $w$ the Wannier function; $\mu$: chemical potential (J).

Deepening the lattice lowers $J$ exponentially and raises $U$ slowly. At integer filling the ground state changes from superfluid to **Mott insulator**, with fixed atom number per site and a gap of order $U$. Mean-field theory puts the transition at $U/zJ=3+2\sqrt2=5.83$ for one atom per site (Problem 10); quantum Monte Carlo gives $U/J=29.34$ on the cubic lattice (Capogrosso-Sansone, Prokof'ev and Svistunov, PRB 75, 134302, 2007). Greiner et al. (Nature 415, 39, 2002) observed it with ⁸⁷Rb (Example 4). Quantum gas microscopes image single atoms on single sites and have imaged antiferromagnetism in the Fermi–Hubbard model (Mazurenko et al., Nature 545, 462, 2017).

**Rydberg arrays.** Atoms in optical tweezers, excited to Rydberg states ($n\sim50$–100), interact by van der Waals forces $C_6/r^6$; within the blockade radius $R_b=(C_6/\hbar\Omega)^{1/6}$ ($\Omega$ the Rabi frequency) two cannot both be excited. They realise Ising-type models of any geometry: 51 atoms in 2017 (Bernien et al., Nature 551, 579), whose unexpected revivals were later explained as many-body scars; 256 in two dimensions (Ebadi et al., Nature 595, 227, 2021); signatures of a topological spin liquid (Semeghini et al., Science 374, 1242, 2021). In 2025 a tweezer array held over 6,100 atoms as qubits (Manetsch et al., Nature, 2025). Simulators are most valuable where DMRG and quantum Monte Carlo fail: doped fermions, frustrated magnets, long-time dynamics.

## 11. Open problems: high-temperature superconductivity

BCS–Eliashberg theory with density-functional input now predicts $T_c$ for conventional superconductors. The open problems are the materials it does not cover.

**Cuprates.** Bednorz and Müller (Z. Phys. B 64, 189, 1986) found superconductivity near 30 K in La–Ba–Cu–O; YBa₂Cu₃O₇ superconducts at 93 K (Wu et al., 1987), above the boiling point of nitrogen; HgBa₂Ca₂Cu₃O₈ (Hg-1223) holds the ambient-pressure record of about 133–135 K (1993) and reaches about 164 K under some 30 GPa (Gao et al., 1994). In 2026 the Chu–Deng group reported 151 K at ambient pressure in Hg-1223 retained after a pressure quench (PNAS, 2026); as of this writing it has not been independently reproduced. Established: pairs of charge $2e$; a $d_{x^2-y^2}$ gap with nodes (phase-sensitive SQUID experiments; Tsuei and Kirtley, Rev. Mod. Phys. 72, 969, 2000); a parent charge-transfer insulator with $J\approx0.13$ eV; a pseudogap, competing charge order and a strange-metal normal state. Not established: the pairing mechanism, for which spin fluctuations are the leading candidate. Large-scale numerics find no superconductivity in the two-dimensional Hubbard model (5.1) with nearest-neighbour hopping only, where stripes win (Qin et al., PRX 10, 031016, 2020), but d-wave superconductivity coexisting with stripes once next-neighbour hopping is added (Xu et al., Science 384, eadh7691, 2024).

**Nickelates.** Thin films of infinite-layer Nd₀.₈Sr₀.₂NiO₂ superconduct near 9–15 K (Li et al., Nature 572, 624, 2019). Bulk La₃Ni₂O₇ under 14–44 GPa shows superconductivity near 80 K (Sun et al., Nature 621, 493, 2023). In 2025 compressively strained thin films of the same family superconducted at ambient pressure with onsets of roughly 26–42 K (Ko et al., Nature 638, 935, 2025) and above 40 K in (La,Pr)₃Ni₂O₇ (Zhou et al., Nature 640, 641, 2025); higher onsets have since been reported in preprints. They resemble the cuprates structurally but have two active $d$ orbitals; their pairing mechanism is under active study.

**Hydrides at megabar pressures.** Ashcroft (1968) argued that light, stiff hydrogen lattices should give high BCS $T_c$, as (3.13) with large $\omega_D$ suggests. H₃S superconducts at 203 K near 150 GPa (Drozdov et al., Nature 525, 73, 2015), with an isotope effect, as density-functional theory predicted; LaH₁₀ at about 250 K near 170 GPa (Drozdov et al., Nature 569, 528, 2019; 260 K in Somayazulu et al., PRL 122, 027001, 2019). Measurements on micrometre samples in diamond-anvil cells are hard and the magnetic evidence was debated; in 2025 tunnelling spectroscopy found a fully open gap of about 60 meV in H₃S and 44 meV in D₃S (Du et al., Nature 641, 619, 2025), strong support for phonon-mediated pairing. The obstacle to use is the pressure, about 1.5 million atmospheres.

**Retracted and failed claims.** Room-temperature superconductivity was claimed in a carbonaceous sulfur hydride at 288 K and 267 GPa (Snider et al., Nature 586, 373, 2020; retracted by the journal in September 2022 over data processing), then near-ambient superconductivity at 294 K and 1 GPa in nitrogen-doped lutetium hydride (Dasenbrock-Gammon et al., Nature 615, 244, 2023; retracted in November 2023 at the request of most of its authors after concerns about the resistance data). Physical Review Letters retracted a further paper by the group in 2023. In July 2023 preprints claimed ambient superconductivity in copper-doped lead apatite ("LK-99"); replications found none, and the resistance drop was traced to a structural transition of a Cu₂S impurity near 104 °C. Zero resistance alone, partial levitation, or diamagnetism without field-cooled expulsion do not establish superconductivity (§3.3), and neither do single-group results without raw data. Other open problems: the strange metal, quantum spin liquids in real materials (no consensus on any candidate), and MBL (§8.2).

## Worked examples

### Example 1. A rubidium condensate

*A ⁸⁷Rb condensate has peak density $n=1.0\times10^{20}\ \text{m}^{-3}$; the scattering length is $a_s=100.4\,a_0=5.31$ nm. Find the chemical potential, sound speed, healing length and depletion, and compare with the ideal-gas transition temperature.*

With $m=86.909$ u $=1.443\times10^{-25}$ kg, (1.1) gives $g=4\pi\hbar^2a_s/m=5.15\times10^{-51}$ J m³. Then

- $\mu=gn=5.15\times10^{-31}$ J, i.e. $\mu/k_B=37$ nK or $\mu/h=777$ Hz;
- $c=\sqrt{gn/m}=1.89$ mm/s from (1.6);
- $\xi=\hbar/\sqrt{2mgn}=0.27\ \mu$m from (1.7), comparable to the spacing $n^{-1/3}=0.22\ \mu$m and far below typical cloud radii of 5–20 μm, so the Thomas–Fermi profile holds;
- $na_s^3=1.5\times10^{-5}$, and (1.8) gives a depletion of 0.58 %;
- the ideal-gas $T_c$ at this density ([Module 11](../11-identical-particles/README.md), eq. 5.14) is 398 nK, so $\mu\approx0.09\,k_BT_c$.

Interactions are weak on the scale of $k_BT_c$, yet they control everything at long wavelength. By the Landau criterion a laser "spoon" stirred through this condensate dissipates nothing below 1.9 mm/s; in practice vortex shedding begins earlier. A singly quantised vortex flows at $h/2\pi mr=0.15$ mm/s at $r=5\ \mu$m.

### Example 2. Aluminium as a BCS superconductor

*Aluminium has $T_c=1.175$ K, Debye temperature 428 K, conduction-electron density $1.81\times10^{29}\ \text{m}^{-3}$ and Fermi energy 11.7 eV. Find the BCS coupling, the gap, the pair-breaking frequency, the condensation energy and the thermodynamic critical field.*

From (3.13), $1/\lambda=\ln(1.134\times428/1.175)=6.02$, so $\lambda=0.166$. The gap is $\Delta_0=1.764\,k_BT_c=0.179$ meV, and photons above $2\Delta_0/h=86$ GHz break pairs: the principle of aluminium kinetic-inductance detectors in millimetre-wave astronomy.

The free-electron density of states per spin is $N(0)=3n/4E_F=1.16\times10^{28}\ \text{eV}^{-1}\text{m}^{-3}$, so the condensation energy (3.11) is $\tfrac12N(0)\Delta_0^2=29.6\ \text{J/m}^3$. Setting this equal to $B_c^2/2\mu_0$, the cost of expelling a field, gives $B_c=8.6$ mT against the measured 10.5 mT: good agreement for inputs of only $T_c$ and the electron density. With $\xi_0=1.6\ \mu$m and $\lambda_L=16$ nm, $\kappa\ll1/\sqrt2$ (type I), and $n\xi_0^3\approx7\times10^{11}$ electrons share a coherence volume.

### Example 3. The Josephson volt and the mass of the photon in niobium

*(a) How many Josephson junctions, each biased on its first Shapiro step at 20 GHz, are needed to produce 10 V? (b) What is the photon's mass in niobium, where $\lambda_L=39$ nm?*

(a) Since the 2019 SI redefinition $e$ and $h$ are exact, so $K_J=2e/h=483\,597.848\,4$ GHz/V exactly. One junction at 20 GHz holds $f/K_J=41.36\ \mu$V, so 10 V needs $2.42\times10^5$ junctions in series, phase-locked to one microwave source referenced to an atomic clock. The voltage does not depend on junction material, area or temperature: it is a property of the phase of a macroscopic wavefunction.

(b) From (4.8), $m_\gamma c^2=197.33\ \text{eV nm}/39\ \text{nm}=5.1$ eV. The same mechanism gives the $W$ boson 80.4 GeV and the weak force a range $\hbar c/M_Wc^2=2.5\times10^{-3}$ fm, with a Higgs condensate in place of Cooper pairs.

### Example 4. The superfluid–Mott-insulator transition of Greiner et al. (2002)

*⁸⁷Rb atoms are loaded into a simple cubic lattice made with $\lambda_L=852$ nm light. At what lattice depth $V_0=sE_r$ should the transition occur, and how does that compare with the observed depth of about $13E_r$?*

Here $a=426$ nm and $E_r=h\times3.16$ kHz $=k_B\times152$ nK. The separable lattice gives three Mathieu equations; $J$ is a quarter of the lowest band's width, and $U=g\big(\int w^4dx\big)^3$ with $w$ the one-dimensional Wannier function, computed numerically. At $s=13$:

- $J/E_r=0.0099$, i.e. $J/h=31$ Hz;
- $U/E_r=0.341$, i.e. $U/h=1.08$ kHz ($U/k_B=52$ nK);
- $U/J=34.5$ and $U/zJ=5.8$ with $z=6$.

The critical $U/J=29.34$ is reached at $s=12.4$, consistent with the observed loss of coherence near $13E_r$; in the trap, Mott shells of one, two and three atoms per site smear the transition. The harmonic approximation to $w$ gives $U/E_r=0.43$ (26 % high), and the asymptotic $J/E_r\approx(4/\sqrt\pi)s^{3/4}e^{-2\sqrt s}$ gives 0.0114 (15 % high).

## Applications

- **Superconducting magnets.** NbTi and Nb₃Sn wire (type II) carry MRI magnets (1.5–3 T clinically) and the 8.3 T dipoles of the Large Hadron Collider; REBCO tape made the 20 T large-bore fusion test magnet of MIT and Commonwealth Fusion Systems (2021).
- **SQUIDs and gravimeters in geophysics.** SQUIDs ([Module 12](../12-path-integrals/README.md)) reach field noise of a few fT/$\sqrt{\text{Hz}}$ and are the sensors of cryogenic rock magnetometers for palaeomagnetic remanence, scanning SQUID microscopes for thin sections, and some transient-electromagnetic and magnetotelluric receivers. Superconducting gravimeters levitate a niobium sphere on persistent currents and are the reference instruments for Earth tides.
- **Quantum computing and metrology.** Transmon qubits are capacitively shunted Josephson junctions ([Module 16](../16-quantum-computation/README.md)); the Josephson volt (Example 3) and the quantum Hall ohm ([Module 26](../26-topological-phases/README.md)) realise the SI electrical units.
- **Rock magnetism** (§5.3): Curie temperatures, Verwey and Morin transitions and hysteresis identify the carriers of remanence.
- **Seismology.** Coda analysis uses radiative transfer with the weak-localisation correction (§9.5); scattering loss from layering (§9.4) must be separated from intrinsic attenuation in Q estimates from vertical seismic profiles.
- **Computation.** DMRG is a standard tool of quantum chemistry for strongly correlated molecules.

## Computational lab

Run each script from the repository root, e.g. `.venv/bin/python modules/25-many-body/code/01_tfim_exact_diagonalisation.py`; each asserts its results against analytic values and takes under 15 s.

**`01_tfim_exact_diagonalisation.py`.** Diagonalises (6.1) in each parity sector for $L=4$–14 and checks both sector energies against the free-fermion formulas to $10^{-13}J$, the energy $-4J/\pi$ at $h=J$ with its CFT finite-size correction, the order parameter (6.5), and $c=\tfrac12$ from (7.4).

![Exact diagonalisation of the transverse-field Ising chain](figures/tfim_exact_diagonalisation.png)

*What to look for.* Panel (b): for $h>J$ the sector gap is the quasiparticle gap $2(h-J)$; for $h<J$ it is the cat-state splitting, which shrinks exponentially with $L$ (the excitation gap within each sector is $2(J-h)$). Panel (d): in the ordered phase $S\approx\ln2$ at every cut, from the cat superposition. *Try:* add a longitudinal field $-h_z\sum Z_i$ and watch the degeneracy lift.

**`02_dmrg_tfim.py`.** Two-site DMRG (§7.3) from scratch. For a 60-site open chain at $h=J$ it matches the exact free-fermion energy to $10^{-14}$ (relative) and the exact entanglement entropy at every bond to $10^{-11}$.

![DMRG for the transverse-field Ising chain](figures/dmrg_tfim.png)

*What to look for.* Panel (c) is §7.2 in one picture: gapped Schmidt spectra fall by ten orders of magnitude within ten values, critical ones much more slowly; panel (b) shows the cost in $\chi$. *Try:* the Heisenberg chain against its Bethe-ansatz energy (Problem 12).

**`03_bcs_gap_and_gp_solitons.py`.** Part A solves (3.12) at all temperatures and checks (3.10), (3.13), the $\sqrt{1-T/T_c}$ law and the specific-heat jump. Part B integrates the 1D GP equation by split-step Fourier, recovering the Bogoliubov dispersion (1.5) to five digits, grey-soliton speed and depth, and an unchanging bright soliton.

![BCS gap equation](figures/bcs_gap.png)

![Gross–Pitaevskii dynamics](figures/gp_solitons.png)

*What to look for.* GP panel (a): the points follow $cq$ at small $q$ and bend into the free-particle curve near $q\sim1/\xi$. *Try:* collide the grey solitons (run to $t=80$) and measure their position shifts; imprint a phase step on a uniform condensate and watch it shed solitons and sound.

**`04_anderson_localisation.py`.** Transfer matrices for (9.1): Lyapunov exponents against (9.4), the Kappus–Wegner anomaly, the transmission law (9.5); and the layered acoustic medium against (9.7).

![Anderson localisation in one dimension](figures/anderson_localisation.png)

*What to look for.* Panel (b): var$(\ln T)$ grows twice as fast as $-\langle\ln T\rangle$, as (9.5) predicts; the typical sample transmits far less than the average one. Panel (c): the localisation length falls as $f^{-2}$, kilometres at seismic frequencies for metre-scale layering. *Try:* a correlated (von Kármán) velocity model, with (9.7) evaluated from its power spectrum (Problem 13).

## Common pitfalls

- **"Condensation is superfluidity."** An ideal condensate has $v_c=0$; helium is fully superfluid with a 7 % condensate.
- **"Superconductivity is perfect conductivity."** A perfect conductor freezes the field it had; a superconductor expels it (§4.2). Zero resistance alone is not evidence of superconductivity.
- **"The gap is a Cooper pair's binding energy."** That scales as $e^{-2/\lambda}$, the gap as $e^{-1/\lambda}$.
- **Treating Cooper pairs as small bosons.** That is the BEC end of the BCS–BEC crossover (seen in Fermi gases near Feshbach resonances); metals have $k_F\xi_0\sim10^3$–$10^4$.
- **"The photon gets a mass because gauge symmetry is broken."** Local gauge symmetry cannot break; the gauge-invariant statement is the Meissner effect (§4.5).
- **Confusing Mott, band, Slater and Anderson insulators.** Interaction, filling, magnetic order and disorder are different causes.
- **Expecting order in low dimensions.** No continuous-symmetry breaking at $T>0$ in two dimensions (Mermin–Wagner); layered magnets order through weak interlayer coupling.
- **Fitting central charges with the wrong formula.** Use (7.4) with $c/3$ (periodic) or $c/6$ (open), and avoid the parity oscillations of open chains.
- **"DMRG works in any dimension."** Its cost is exponential in the width of a two-dimensional system.
- **Averaging $T$ instead of $\ln T$** in localised systems.
- **Treating many-body localisation as settled** (§8.2), or a single resistance drop as a discovery (§11).

## Summary

| Equation | Meaning |
|---|---|
| $E_k=\sqrt{\varepsilon_k(\varepsilon_k+2gn)}$ | Bogoliubov spectrum: phonons at long wavelength, particles at short |
| $c=\sqrt{gn/m}$, $\xi=\hbar/\sqrt{2mgn}$ | sound speed and healing length of a condensate |
| $(n-n_0)/n=(8/3\sqrt\pi)\sqrt{na_s^3}$ | quantum depletion |
| $v_c=\min_pE(p)/p$ | Landau criterion for frictionless flow |
| $\oint\mathbf v_s\cdot d\mathbf l=\ell h/m$ | quantised circulation |
| $i\hbar\partial_t\psi=[-\hbar^2\nabla^2/2m+V+g\lvert\psi\rvert^2]\psi$ | Gross–Pitaevskii equation |
| $m^*/m=1+F_1^s/3$, $\hbar/\tau\propto\epsilon^2$ | Fermi-liquid effective mass and quasiparticle lifetime |
| $E_b\simeq2\hbar\omega_De^{-2/\lambda}$ | Cooper pair binding on a Fermi sea |
| $E_k=\sqrt{\xi_k^2+\Delta^2}$ | BCS quasiparticle energy |
| $\Delta_0\simeq2\hbar\omega_De^{-1/\lambda}$, $k_BT_c=1.134\hbar\omega_De^{-1/\lambda}$ | gap and critical temperature |
| $2\Delta_0/k_BT_c=3.53$ | universal weak-coupling ratio |
| $\lambda_L=\sqrt{m_e/\mu_0n_se^2}$, $\kappa=\lambda_L/\xi_{\rm GL}$ | penetration depth; type I if $\kappa<1/\sqrt2$ |
| $\Phi=nh/2e$ | flux quantisation |
| $I=I_c\sin\varphi$, $\dot\varphi=2eV/\hbar$ | Josephson relations |
| $m_\gamma c^2=\hbar c/\lambda_L$ | Anderson–Higgs photon mass |
| $\hbar\omega=\lvert J\rvert Sz(1-\gamma_k)$; $JSz\sqrt{1-\gamma_k^2}$ | ferro- and antiferromagnetic spin waves |
| $\varepsilon_k=2\sqrt{J^2+h^2-2Jh\cos k}$ | transverse-field Ising quasiparticles; gap $2\lvert J-h\rvert$ |
| $m=(1-h^2/J^2)^{1/8}$ | Ising order parameter, $\beta=1/8$ |
| $S_\ell\le{\rm const}$; $S_\ell=(c/3)\ln[(L/\pi)\sin(\pi\ell/L)]$ | area law (gapped); CFT law (critical) |
| $O_{mn}=O(\bar E)\delta_{mn}+e^{-S/2}f_OR_{mn}$ | eigenstate thermalisation hypothesis |
| $1/\xi_{\rm loc}=W^2/24(4t^2-E^2)$ | 1D localisation length at weak disorder |
| $\langle\ln T\rangle=-2L/\xi_{\rm loc}$ | transmission of a localised sample |
| $\gamma=k_0^2S_\eta(2k_0)/8$ | localisation in a layered medium |
| $\delta\sigma=-(e^2/\pi^2\hbar)\ln(L_\phi/\ell)$ | 2D weak-localisation correction |

## Further reading

**Textbooks.**

- L. Pitaevskii and S. Stringari, *Bose–Einstein Condensation and Superfluidity* (Oxford, 2016): Bogoliubov theory, the GP equation, solitons and vortices.
- C. J. Pethick and H. Smith, *Bose–Einstein Condensation in Dilute Gases*, 2nd ed. (Cambridge, 2008).
- M. Tinkham, *Introduction to Superconductivity*, 2nd ed. (McGraw–Hill 1996; Dover 2004): chapters 3 (BCS), 4 (Ginzburg–Landau), 5 (type II), 6 (Josephson effect).
- J. F. Annett, *Superconductivity, Superfluids and Condensates* (Oxford, 2004): the most accessible first course on §§1–4.
- P. Coleman, *Introduction to Many-Body Physics* (Cambridge, 2015); A. Altland and B. Simons, *Condensed Matter Field Theory*, 2nd ed. (Cambridge, 2010).
- A. Auerbach, *Interacting Electrons and Quantum Magnetism* (Springer, 1994).
- S. Sachdev, *Quantum Phase Transitions*, 2nd ed. (Cambridge, 2011).
- E. Akkermans and G. Montambaux, *Mesoscopic Physics of Electrons and Photons* (Cambridge, 2007): weak localisation and coherent backscattering for electrons and classical waves.
- C. Kittel, *Introduction to Solid State Physics*, 8th ed. (Wiley, 2005), ch. 10 for tabulated superconducting lengths.

**Reviews.**

- I. Bloch, J. Dalibard and W. Zwerger, "Many-body physics with ultracold gases," Rev. Mod. Phys. 80, 885 (2008), arXiv:0704.3011.
- U. Schollwöck, "The density-matrix renormalization group in the age of matrix product states," Ann. Phys. 326, 96 (2011), arXiv:1008.3477.
- J. Eisert, M. Cramer and M. B. Plenio, "Area laws for the entanglement entropy," Rev. Mod. Phys. 82, 277 (2010), arXiv:0808.3773.
- L. D'Alessio, Y. Kafri, A. Polkovnikov and M. Rigol, "From quantum chaos and eigenstate thermalization to statistical mechanics and thermodynamics," Adv. Phys. 65, 239 (2016), arXiv:1509.06411.
- D. A. Abanin, E. Altman, I. Bloch and M. Serbyn, "Many-body localization, thermalization, and entanglement," Rev. Mod. Phys. 91, 021001 (2019), arXiv:1804.11065.
- F. Evers and A. D. Mirlin, "Anderson transitions," Rev. Mod. Phys. 80, 1355 (2008), arXiv:0707.4378.
- B. Keimer, S. A. Kivelson, M. R. Norman, S. Uchida and J. Zaanen, "From quantum matter to high-temperature superconductivity in copper oxides," Nature 518, 179 (2015), arXiv:1409.4673.
- A. Browaeys and T. Lahaye, "Many-body physics with individually controlled Rydberg atoms," Nature Physics 16, 132 (2020), arXiv:2002.07413.

**Original papers.** N. N. Bogoliubov, J. Phys. USSR 11, 23 (1947); L. N. Cooper, Phys. Rev. 104, 1189 (1956); J. Bardeen, L. N. Cooper and J. R. Schrieffer, Phys. Rev. 108, 1175 (1957); B. D. Josephson, Phys. Lett. 1, 251 (1962); P. W. Anderson, Phys. Rev. 109, 1492 (1958) and Phys. Rev. 130, 439 (1963); E. Abrahams, P. W. Anderson, D. C. Licciardello and T. V. Ramakrishnan, Phys. Rev. Lett. 42, 673 (1979); P. Pfeuty, Ann. Phys. 57, 79 (1970); S. R. White, Phys. Rev. Lett. 69, 2863 (1992); M. B. Hastings, J. Stat. Mech. P08024 (2007), arXiv:0705.2024; P. Calabrese and J. Cardy, J. Stat. Mech. P06002 (2004), arXiv:hep-th/0405152; J. M. Deutsch, Phys. Rev. A 43, 2046 (1991); M. Srednicki, Phys. Rev. E 50, 888 (1994), arXiv:cond-mat/9403051; E. Larose, L. Margerin, B. A. van Tiggelen and M. Campillo, Phys. Rev. Lett. 93, 048501 (2004), arXiv:cond-mat/0403173; R. F. O'Doherty and N. A. Anstey, Geophys. Prospect. 19, 430 (1971); M. Greiner et al., Nature 415, 39 (2002).
