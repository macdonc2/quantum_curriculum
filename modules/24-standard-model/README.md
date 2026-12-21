# Module 24: The Standard Model

## Overview

The Standard Model is a gauge theory with group $SU(3)_c\times SU(2)_L\times U(1)_Y$, three generations of chiral fermions and one complex scalar doublet. [Module 23](../23-gauge-theories/README.md) built the $SU(3)$ part. The electroweak part differs from QCD in two ways: its symmetry is hidden by the vacuum, so three of its four gauge bosons are massive; and it treats left- and right-handed fermions differently, so fermion masses cannot be written down directly. Both features come from the Higgs field, whose vacuum value sets the $W$ and $Z$ masses and whose Yukawa couplings set the fermion masses, the quark mixing matrix and the only established source of CP violation.

We go from spontaneous symmetry breaking and Goldstone's theorem to the Higgs mechanism (abelian first, with the superconductor as prototype, then $SU(2)\times U(1)$), then fermions, anomalies, flavour, neutrino masses and oscillations, the Higgs boson as measured, precision tests and the $W$ mass, and what the model leaves unexplained. Two geoscience topics are worked with real numbers: geoneutrinos, whose flux measures the Earth's radiogenic heat, and neutrino propagation through the Earth, where oscillations depend on the electron density along the path.

Particle data are from the 2026 Review of Particle Physics (PDG) unless stated otherwise; oscillation parameters are from the NuFIT 6.0 global fit (data to September 2024), with JUNO results to December 2026 noted.

**Prerequisites.** [Module 23](../23-gauge-theories/README.md) (non-abelian gauge theory, anomalies, the $\theta$ vacuum, axions). [Module 22](../22-renormalization-eft/README.md) (running couplings, Fermi theory as an effective theory, naturalness). [Module 21](../21-qed/README.md) and [Module 20](../20-interacting-fields/README.md) for Feynman rules and decay rates; [Module 18](../18-relativistic-qm/README.md) for Dirac spinors and chirality; [Module 08](../08-time-dependent-dynamics/README.md) for the adiabatic theorem and Landau–Zener transitions.

**Learning objectives.** After this module you should be able to:

- count Goldstone bosons for a symmetry-breaking pattern, and say when the rule fails;
- derive the gauge-boson masses of the abelian Higgs model and of $SU(2)_L\times U(1)_Y$, and relate the abelian case to the London depth of a superconductor;
- compute tree-level electroweak relations ($v$, $\sin^2\theta_W$, $m_W$, $Z$ widths) and the size of radiative corrections;
- list the fermion representations, verify anomaly cancellation, and identify accidental symmetries;
- count CKM parameters, compute the Jarlskog invariant and explain the GIM mechanism;
- derive vacuum and matter oscillation probabilities and compute them through a layered Earth;
- compute the geoneutrino signal of a simple Earth model and connect it to the heat budget;
- run the gauge couplings at one loop and assess grand unification, proton decay and supersymmetry against 2026 data.

## Bridge from wave physics

**Goldstone modes are acoustic modes.** A crystal breaks translation symmetry; a uniform translation costs nothing and a long-wavelength deformation costs energy that vanishes as $k\to0$. Acoustic phonons are the Goldstone modes of broken translations, as the zero-frequency rigid-body modes are among the Earth's free oscillations.

**The Higgs mechanism is the plasma frequency.** In the ionosphere $\omega^2=\omega_p^2+c^2k^2$: the photon acquires a gap (a mass) and a longitudinal polarisation, the plasma oscillation, absorbed from the electrons' collective mode. Anderson (1963) saw that the same happens in a superconductor, and that this lets a gauge field be massive without explicit symmetry breaking. The $W$ and $Z$ are massive for this reason. The analogy fails in that the electroweak "medium" is the Lorentz-invariant vacuum, so the mass is the same in every frame.

**Neutrino oscillations are two-mode beating; matter effects are mode conversion.** A flavour state is a superposition of mass eigenstates with slightly different phase velocities, so flavour beats along the path like energy between coupled waveguide modes. Matter adds a flavour-dependent refractive index; where local eigenvalues approach, a slowly varying medium converts one mode into the other adiabatically (the MSW effect). A layered Earth gives a product of layer propagators, as in Thomson–Haskell matrices. The analogy breaks because the index difference ($\sim10^{-22}$) is seen only through interference, never as a travel time, and the detector records a flavour probability, not a phase.

**Geoneutrinos are a potential-field problem.** The flux is a volume integral of the U and Th distribution with Green's function $1/4\pi r^2$, and inverting it is non-unique in the same way as gravity.

## 1. Spontaneous symmetry breaking

### 1.1 A discrete symmetry

Take a real scalar field with the symmetry $\phi\to-\phi$:

$$
\mathcal L=\tfrac12\,\partial_\mu\phi\,\partial^\mu\phi-V(\phi),
\qquad
V(\phi)=-\tfrac12\mu^2\phi^2+\tfrac14\lambda\phi^4 .
\tag{1.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\phi(x)$ | real scalar field | mass dimension 1 |
| $\mu^2$ | mass parameter; $\mu^2>0$ here, so the origin is a maximum | mass dimension 2 |
| $\lambda$ | quartic coupling, $\lambda>0$ for stability | dimensionless |

For $\mu^2>0$ the minima are at $\phi=\pm v$, $v=\mu/\sqrt\lambda$. In infinite volume the tunnelling amplitude between them vanishes (it scales as $e^{-c\,\text{volume}}$) and they are superselection sectors. Expanding about one, $\phi=v+h$, gives $V=\text{const}+\mu^2h^2+\lambda vh^3+\tfrac14\lambda h^4$, so $m_h^2=2\mu^2=2\lambda v^2$. The symmetry of $\mathcal L$ is not a symmetry of the state: that is "spontaneously broken".

### 1.2 A continuous symmetry and its Goldstone boson

A complex field with a $U(1)$ symmetry $\varphi\to e^{i\alpha}\varphi$:

$$
\mathcal L=\partial_\mu\varphi^*\partial^\mu\varphi+\mu^2\lvert\varphi\rvert^2-\lambda\lvert\varphi\rvert^4,
\qquad
\varphi=\frac{1}{\sqrt2}\,(v+h)\,e^{i\pi/v},\quad v=\frac{\mu}{\sqrt\lambda}.
\tag{1.2}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\varphi(x)$ | complex scalar field | mass dimension 1 |
| $h(x)$ | radial (amplitude) fluctuation | mass dimension 1 |
| $\pi(x)$ | angular (phase) fluctuation | mass dimension 1 |
| $v$ | vacuum value, $\langle\lvert\varphi\rvert\rangle=v/\sqrt2$ | mass dimension 1 |

The minima form a circle $\lvert\varphi\rvert=v/\sqrt2$. Substituting,

$$
\mathcal L=\tfrac12(\partial h)^2+\tfrac12\Big(1+\frac hv\Big)^2(\partial\pi)^2-\mu^2h^2-\lambda vh^3-\tfrac14\lambda h^4+\text{const}.
\tag{1.3}
$$

The radial mode has $m_h^2=2\mu^2$. The phase $\pi$ has no potential, because shifting it is the symmetry: it is massless and couples only through derivatives. Script 01 checks that the Hessian of the four-component (Higgs-doublet) potential has three zero eigenvalues and one equal to $m_h^2$.

### 1.3 Goldstone's theorem

Goldstone's theorem (Goldstone, Salam and Weinberg 1962): in a Lorentz-invariant theory with a conserved current, if the vacuum is not invariant under the charge there is a massless spin-0 particle. Let $\Phi$ be a field with $\langle0\vert\delta\Phi\vert0\rangle=\langle0\vert\,i[Q,\Phi(0)]\,\vert0\rangle\neq0$, $Q=\int d^3x\,j^0$, and define

$$
F^\mu(p)=\int d^4x\,e^{ip\cdot x}\,\langle0\vert[j^\mu(x),\Phi(0)]\vert0\rangle .
\tag{1.4}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $j^\mu(x)$ | conserved Noether current, $\partial_\mu j^\mu=0$ | mass dimension 3 |
| $Q$ | the corresponding charge | dimensionless |
| $\Phi$ | a field (elementary or composite) whose symmetry variation $\delta\Phi$ has a non-zero vacuum value: the order parameter | depends on $\Phi$ |
| $F^\mu(p)$ | Fourier transform of the vacuum commutator | depends on $\Phi$ |

Lorentz invariance forces $F^\mu(p)=p^\mu\rho(p^2)\epsilon(p^0)$, with $\epsilon(p^0)$ the sign of the energy. Conservation gives $p^2\rho(p^2)=0$, so $\rho=c\,\delta(p^2)$; and $c\neq0$ because integrating the $\mu=0$ component over space recovers $\langle[Q,\Phi]\rangle\neq0$. So there are massless states with $\langle0\vert j^\mu\vert\pi(\mathbf p)\rangle\neq0$, carrying the quantum numbers of $j^0$. For a group $G$ broken to $H$:

$$
N_{\text{Goldstone}}=\dim G-\dim H .
\tag{1.5}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $G$, $H$ | symmetry group of $\mathcal L$ and the subgroup that leaves the vacuum invariant | |
| $\dim G$ | number of generators | dimensionless |

Examples: $O(N)\to O(N-1)$ gives $N-1$; two-flavour chiral symmetry $SU(2)_L\times SU(2)_R\to SU(2)_V$ gives three pions, light rather than massless because quark masses break the symmetry explicitly ([Module 23](../23-gauge-theories/README.md), section 8); electroweak $SU(2)\times U(1)\to U(1)$ gives three.

Caveats: the theorem needs infinite volume; Goldstone fluctuations destroy order in two dimensions at finite temperature (Mermin–Wagner, Coleman); and without Lorentz invariance (1.5) can fail. A Heisenberg ferromagnet breaks $SU(2)\to U(1)$ but has one magnon branch with $\omega\propto k^2$, because its two broken generators are canonically conjugate (Watanabe and Murayama 2012 give the general counting).

## 2. The Higgs mechanism

### 2.1 The abelian Higgs model

Now make the $U(1)$ local by coupling $\varphi$ to a photon. With the covariant derivative of notation.md for a field of charge $q$ (in units of $e$),

$$
\mathcal L=-\tfrac14F_{\mu\nu}F^{\mu\nu}+(D_\mu\varphi)^*(D^\mu\varphi)+\mu^2\lvert\varphi\rvert^2-\lambda\lvert\varphi\rvert^4,
\qquad D_\mu=\partial_\mu+iqeA_\mu .
\tag{2.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $A_\mu$ | gauge (photon) field | mass dimension 1 |
| $F_{\mu\nu}=\partial_\mu A_\nu-\partial_\nu A_\mu$ | field strength | mass dimension 2 |
| $q$ | charge of $\varphi$ in units of $e$ | dimensionless |
| $e$ | elementary charge, $e^2/4\pi=\alpha$ | dimensionless |

$\mathcal L$ is invariant under $\varphi\to e^{-iqe\alpha(x)}\varphi$, $A_\mu\to A_\mu+\partial_\mu\alpha$. In the polar form (1.2) the phase $\pi(x)$ can be removed by a gauge transformation with $qe\alpha=\pi/v$. In this *unitary gauge* $\varphi=(v+h)/\sqrt2$ is real and

$$
\lvert D_\mu\varphi\rvert^2=\tfrac12(\partial h)^2+\tfrac12\,q^2e^2(v+h)^2A_\mu A^\mu
\quad\Longrightarrow\quad
m_A=\lvert q\rvert\,e\,v,\qquad m_h=\sqrt{2\lambda}\,v .
\tag{2.2}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $m_A$ | mass of the gauge boson | mass dimension 1 |
| $m_h$ | mass of the remaining scalar, the Higgs boson of this model | mass dimension 1 |

Count degrees of freedom: massless photon (2) plus complex scalar (2) before; massive vector (3) plus real scalar (1) after. The Goldstone has become the vector's longitudinal polarisation. Expanding (2.2) also gives $(m_A^2/v)hA^2+\tfrac12q^2e^2h^2A^2$: the Higgs couples to the vector in proportion to its mass squared, a pattern that recurs for $W$, $Z$ and every fermion.

Unitary gauge displays the spectrum, but its propagator $-i(\eta_{\mu\nu}-k_\mu k_\nu/m_A^2)/(k^2-m_A^2)$ does not fall at large $k$ and hides renormalisability. In $R_\xi$ gauges one keeps $\pi$ and adds $-\frac{1}{2\xi}(\partial_\mu A^\mu-\xi m_A\pi)^2$, which cancels the $A$–$\pi$ mixing; $\pi$ and the ghosts then have mass $\sqrt\xi\,m_A$, and these unphysical poles cancel in $S$-matrix elements. This is how 't Hooft and Veltman (1971–72) proved the theory renormalisable.

### 2.2 The superconductor

The physical prototype predates particle physics. Ginzburg–Landau theory (1950) describes a superconductor by an order parameter $\psi(\mathbf x)$, the condensate wavefunction of Cooper pairs, with free-energy density (SI units, for this subsection only)

$$
f=a\lvert\psi\rvert^2+\tfrac{b}{2}\lvert\psi\rvert^4+\frac{1}{2m^*}\big\lvert(-i\hbar\nabla-q^*\mathbf A)\psi\big\rvert^2+\frac{B^2}{2\mu_0}.
\tag{2.3}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\psi$ | Ginzburg–Landau order parameter, $\lvert\psi\rvert^2=n_s/2$ the density of Cooper pairs | $\text{m}^{-3/2}$ |
| $a$, $b$ | Landau coefficients; $a<0$ below $T_c$ | J, J m$^3$ |
| $m^*=2m_e$, $q^*=-2e$ | mass and charge of a Cooper pair | kg, C |
| $\mathbf A$, $\mathbf B=\nabla\times\mathbf A$ | vector potential and magnetic field | T m, T |
| $n_s$ | density of superconducting electrons | $\text{m}^{-3}$ |

Below $T_c$, $\lvert\psi\rvert$ takes a fixed non-zero value; the phase is the Goldstone mode. With the phase gauged away and $\lvert\psi\rvert$ constant, varying with respect to $\mathbf A$ gives the London equation $\mathbf j=-(q^{*2}\lvert\psi\rvert^2/m^*)\mathbf A$. Combined with Ampère's law $\nabla\times\mathbf B=\mu_0\mathbf j$ this gives $\nabla^2\mathbf B=\mathbf B/\lambda_L^2$:

$$
\lambda_L=\sqrt{\frac{m_e}{\mu_0\,n_s\,e^2}},
\qquad
m_\gamma c^2=\frac{\hbar c}{\lambda_L}.
\tag{2.4}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\lambda_L$ | London penetration depth: magnetic fields decay as $e^{-x/\lambda_L}$ inside | m |
| $m_\gamma$ | effective photon mass inside the superconductor | eV$/c^2$ |

The Meissner effect is the static form of a massive photon of range $\lambda_L$. In natural units (2.4) is $m_A=\lvert q\rvert ev$ of (2.2), with the pair density in place of $v^2$. The Higgs boson has a counterpart too: the amplitude mode at twice the gap, seen in NbSe$_2$ (Sooryakumar and Klein 1980) and NbN (Matsunaga et al. 2014).

The analogy is imperfect: Ginzburg–Landau theory is non-relativistic and its Cooper pairs are composite. But the key step is the same. In a neutral superfluid the phase mode stays a sound wave; in a superconductor the Coulomb interaction lifts it to the plasma frequency. That lifting is the Higgs mechanism.

### 2.3 What is and is not broken

A gauge symmetry is a redundancy of description, and Elitzur's theorem (1975) shows it cannot break spontaneously: $\langle\varphi\rangle\neq0$ is a statement in a fixed gauge. The gauge-invariant content is a mass gap in the vector channel and no massless Goldstone particle. For a fundamental Higgs the "Higgs" and "confinement" regimes are continuously connected (Fradkin and Shenker 1979). None of this changes perturbative predictions; it changes how the mechanism should be described.

## 3. Electroweak theory

### 3.1 Gauge group, Higgs doublet and covariant derivative

The electroweak gauge fields are $W^a_\mu$ ($a=1,2,3$) for $SU(2)_L$ with coupling $g$, and $B_\mu$ for $U(1)_Y$ with coupling $g'$. The Higgs field $\Phi$ is a complex $SU(2)$ doublet with hypercharge $Y=\tfrac12$. For any field in this module,

$$
D_\mu=\partial_\mu-ig\,W^a_\mu T^a-ig'\,Y B_\mu,
\qquad
Q=T^3+Y,
\qquad
\Phi=\begin{pmatrix}\phi^+\\ \phi^0\end{pmatrix}.
\tag{3.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $W^a_\mu$, $B_\mu$ | $SU(2)_L$ and $U(1)_Y$ gauge fields | mass dimension 1 |
| $g$, $g'$ | $SU(2)_L$ and $U(1)_Y$ couplings | dimensionless |
| $T^a$ | $SU(2)$ generators in the field's representation: $\sigma^a/2$ on doublets, 0 on singlets | dimensionless |
| $Y$ | weak hypercharge | dimensionless |
| $Q$ | electric charge in units of $e$ | dimensionless |
| $\phi^+$, $\phi^0$ | charged and neutral complex components of $\Phi$ | mass dimension 1 |

The non-abelian sign follows Module 23. The electromagnetic part of (3.1) comes out as $-ieQA_\mu$, opposite to notation.md's $+ieQA_\mu$; they differ by $A_\mu\to-A_\mu$, which changes no observable. Hypercharge is normalised by $Q=T^3+Y$ (Peskin and Schroeder); some texts use $Q=T^3+Y/2$.

The Lagrangian of the gauge and Higgs sectors is

$$
\mathcal L=-\tfrac14W^a_{\mu\nu}W^{a\mu\nu}-\tfrac14B_{\mu\nu}B^{\mu\nu}+(D_\mu\Phi)^\dagger(D^\mu\Phi)-V(\Phi),
\qquad
V(\Phi)=-\mu^2\Phi^\dagger\Phi+\lambda(\Phi^\dagger\Phi)^2 .
\tag{3.2}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $W^a_{\mu\nu}$, $B_{\mu\nu}$ | field strengths, $W^a_{\mu\nu}=\partial_\mu W^a_\nu-\partial_\nu W^a_\mu+g\epsilon^{abc}W^b_\mu W^c_\nu$ | mass dimension 2 |
| $V(\Phi)$ | Higgs potential | mass dimension 4 |

### 3.2 Gauge-boson masses

The minimum is at $\Phi^\dagger\Phi=v^2/2$ with $v^2=\mu^2/\lambda$. Using the $SU(2)$ freedom, choose

$$
\langle\Phi\rangle=\frac{1}{\sqrt2}\begin{pmatrix}0\\ v\end{pmatrix},
\qquad
m_h^2=2\lambda v^2=2\mu^2 .
\tag{3.3}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $v$ | Higgs vacuum expectation value, 246.22 GeV (eq. 3.8) | mass dimension 1 |
| $m_h$ | Higgs boson mass | mass dimension 1 |

Of the four generators, $T^1$, $T^2$ and $T^3-Y$ change $\langle\Phi\rangle$; $Q=T^3+Y$ annihilates it. By (1.5) there are three Goldstones and three massive gauge bosons:

$$
\lvert D_\mu\langle\Phi\rangle\rvert^2=\frac{v^2}{8}\Big[g^2\big((W^1_\mu)^2+(W^2_\mu)^2\big)+\big(gW^3_\mu-g'B_\mu\big)^2\Big].
\tag{3.4}
$$

The mass eigenstates and masses are

$$
W^\pm_\mu=\frac{W^1_\mu\mp iW^2_\mu}{\sqrt2},\quad m_W=\frac{gv}{2};
\qquad
Z_\mu=\frac{gW^3_\mu-g'B_\mu}{\sqrt{g^2+g'^2}},\quad m_Z=\frac{\sqrt{g^2+g'^2}\,v}{2};
\qquad
A_\mu=\frac{g'W^3_\mu+gB_\mu}{\sqrt{g^2+g'^2}},\quad m_A=0 .
\tag{3.5}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $W^\pm_\mu$ | charged weak bosons | mass dimension 1 |
| $Z_\mu$ | neutral weak boson | mass dimension 1 |
| $A_\mu$ | photon | mass dimension 1 |
| $m_W$, $m_Z$ | $W$ and $Z$ masses: 80.36 GeV and 91.1876 GeV | mass dimension 1 |

Define the weak mixing angle by $\cos\theta_W=g/\sqrt{g^2+g'^2}$, so $Z=\cos\theta_W W^3-\sin\theta_W B$ and $A=\sin\theta_W W^3+\cos\theta_W B$. Rewriting (3.1) in the mass basis,

$$
D_\mu=\partial_\mu-i\frac{g}{\sqrt2}\big(W^+_\mu T^++W^-_\mu T^-\big)-i\frac{g}{\cos\theta_W}Z_\mu\big(T^3-\sin^2\theta_W\,Q\big)-ieQA_\mu,
\qquad
e=g\sin\theta_W=g'\cos\theta_W .
\tag{3.6}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\theta_W$ | weak mixing (Weinberg) angle | dimensionless |
| $T^\pm=T^1\pm iT^2$ | $SU(2)$ raising and lowering operators | dimensionless |

Script 01 builds the $(W^1,W^2,W^3,B)$ mass matrix symbolically from (3.4) and confirms these eigenvalues and the photon eigenvector. A consequence with no free parameter is

$$
\rho\equiv\frac{m_W^2}{m_Z^2\cos^2\theta_W}=1 .
\tag{3.7}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\rho$ | ratio of charged- to neutral-current strengths at low energy | dimensionless |

It holds because $V$ depends only on $\Phi^\dagger\Phi$, the sum of squares of four real fields, giving an accidental $SU(2)_L\times SU(2)_R$ symmetry broken to a diagonal "custodial" $SU(2)$ under which $W^{1,2,3}$ form a triplet. A Higgs triplet with a vacuum value would spoil it; the measured $\rho$ agrees with the Standard Model to a few parts in $10^4$.

### 3.3 The scale: $v$ from the muon lifetime

At momentum transfers far below $m_W$, $W$ exchange gives the Fermi interaction ([Module 22](../22-renormalization-eft/README.md), section 6.3) with $G_F/\sqrt2=g^2/(8m_W^2)$. Using $m_W=gv/2$,

$$
v=\big(\sqrt2\,G_F\big)^{-1/2}=246.22\ \text{GeV},
\qquad
\sin^2\theta_W\cos^2\theta_W=\frac{\pi\alpha}{\sqrt2\,G_F\,m_Z^2}\quad\text{(tree level)}.
\tag{3.8}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $G_F$ | Fermi constant, $1.16638\times10^{-5}\ \text{GeV}^{-2}$, from the muon lifetime | mass dimension $-2$ |
| $\alpha$ | fine-structure constant (which value, $\alpha(0)$ or $\alpha(m_Z)$, matters: see below) | dimensionless |

The second relation follows from $e=g\sin\theta_W$ and $m_W=m_Z\cos\theta_W$ and predicts $m_W$. With $\alpha(0)=1/137.036$ it gives $\sin^2\theta_W=0.2122$, $m_W=80.94$ GeV; with $\alpha(m_Z)=1/128.94$, which includes the running from light-fermion loops ([Module 22](../22-renormalization-eft/README.md), section 5.4), $0.2310$ and $79.97$ GeV. The measured $80.3625\pm0.0077$ GeV is missed by 0.5–0.7 %, about a hundred times the error: quantum corrections are essential (section 8).

### 3.4 Charged and neutral currents

Fermion kinetic terms $\bar\psi i\gamma^\mu D_\mu\psi$ with (3.6) give the interactions

$$
\mathcal L_{\text{int}}=\frac{g}{\sqrt2}\big(W^+_\mu J^{\mu+}+W^-_\mu J^{\mu-}\big)+\frac{g}{\cos\theta_W}Z_\mu J^\mu_Z+eA_\mu J^\mu_{\text{em}},
\tag{3.9}
$$

$$
J^{\mu+}=\bar\nu_L\gamma^\mu e_L+\bar u_L\gamma^\mu d_L+\dots,
\qquad
J^\mu_Z=\sum_f\bar f\gamma^\mu\big(T^3_fP_L-Q_f\sin^2\theta_W\big)f
=\sum_f\tfrac12\bar f\gamma^\mu\big(g_V^f-g_A^f\gamma^5\big)f,
\tag{3.10}
$$

$$
g_V^f=T^3_f-2Q_f\sin^2\theta_W,\qquad g_A^f=T^3_f,\qquad P_L=\tfrac12(1-\gamma^5).
\tag{3.11}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $J^{\mu\pm}$ | charged currents (left-handed only); $J^{\mu-}=(J^{\mu+})^\dagger$ | mass dimension 3 |
| $J^\mu_Z$, $J^\mu_{\text{em}}=\sum_fQ_f\bar f\gamma^\mu f$ | neutral weak and electromagnetic currents | mass dimension 3 |
| $f_L=P_Lf$ | left-handed (negative-chirality) projection of a Dirac field $f$ | mass dimension 3/2 |
| $T^3_f$ | third component of weak isospin of $f_L$: $+\tfrac12$ for $\nu,u$; $-\tfrac12$ for $e,d$ | dimensionless |
| $g_V^f$, $g_A^f$ | vector and axial couplings of fermion $f$ to the $Z$ | dimensionless |

The charged current is purely left-handed: parity violation is maximal. At the $Z$ pole the partial width to a massless fermion pair is

$$
\Gamma(Z\to f\bar f)=N_c\,\frac{G_F\,m_Z^3}{6\sqrt2\,\pi}\,\big[(g_V^f)^2+(g_A^f)^2\big]\big(1+\delta_{\text{QCD}}\big),
\tag{3.12}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $N_c$ | number of colours: 3 for quarks, 1 for leptons | dimensionless |
| $\delta_{\text{QCD}}$ | QCD correction for quarks, $\alpha_s/\pi+\dots\approx0.04$ | dimensionless |

For a neutrino $g_V=g_A=\tfrac12$ and $\Gamma_\nu=G_Fm_Z^3/(12\sqrt2\pi)=165.9$ MeV. With $\sin^2\theta_W\to\sin^2\theta_{\text{eff}}=0.23154$ script 01 finds $\Gamma_Z=2484$ MeV, against the measured $2495.5\pm2.3$ MeV.

### 3.5 Why the Higgs boson is needed: unitarity

With Proca masses put in by hand and no Higgs, the amplitude for longitudinal $W_L^+W_L^-\to W_L^+W_L^-$ ($\epsilon_L^\mu\approx p^\mu/m_W$) grows like $s/v^2$ and violates partial-wave unitarity near 1 TeV. Higgs exchange cancels the growth. By the equivalence theorem, at $s\gg m_W^2$ a longitudinal $W$ acts as the eaten Goldstone, whose self-coupling is $\lambda=m_h^2/2v^2$; unitarity of the $J=0$ channel then requires $m_h\lesssim(8\pi\sqrt2/3G_F)^{1/2}\approx1.0$ TeV (Lee, Quigg and Thacker 1977). This "no-lose theorem" motivated the LHC.

## 4. Fermions

### 4.1 Chirality

A Dirac field splits as $\psi=\psi_L+\psi_R$, $\psi_{L,R}=P_{L,R}\psi$, $P_R=\tfrac12(1+\gamma^5)$. For massless particles chirality equals helicity; for massive ones they differ at order $m/E$. The kinetic term does not mix chiralities, so they can carry different gauge charges; a mass term does, $m\bar\psi\psi=m(\bar\psi_L\psi_R+\bar\psi_R\psi_L)$. Since $\psi_L$ is a doublet and $\psi_R$ a singlet with different hypercharge, $m\bar\psi\psi$ is not gauge invariant: every fermion mass must come from the Higgs.

### 4.2 One generation

Each generation consists of the fields below. For anomaly calculations right-handed fields are replaced by their left-handed conjugates ($u^c$ for $u_R$, with conjugate representation and opposite charges), giving fifteen left-handed Weyl fields per generation.

| Field | $SU(3)_c$ | $SU(2)_L$ | $Y$ | $Q=T^3+Y$ |
|---|---|---|---|---|
| $Q_L=(u_L,d_L)$ | 3 | 2 | $+\tfrac16$ | $+\tfrac23,\ -\tfrac13$ |
| $u_R$ | 3 | 1 | $+\tfrac23$ | $+\tfrac23$ |
| $d_R$ | 3 | 1 | $-\tfrac13$ | $-\tfrac13$ |
| $L_L=(\nu_L,e_L)$ | 1 | 2 | $-\tfrac12$ | $0,\ -1$ |
| $e_R$ | 1 | 1 | $-1$ | $-1$ |
| $\nu_R$ (not in the minimal model) | 1 | 1 | $0$ | $0$ |
| $\Phi$ (scalar) | 1 | 2 | $+\tfrac12$ | $+1,\ 0$ |

The three generations $(u,d,e,\nu_e)$, $(c,s,\mu,\nu_\mu)$, $(t,b,\tau,\nu_\tau)$ have identical gauge quantum numbers. A right-handed neutrino would be a complete gauge singlet, which is why the minimal model can omit it.

### 4.3 Yukawa couplings and fermion masses

The most general renormalisable gauge-invariant coupling of fermions to the Higgs is

$$
\mathcal L_Y=-Y^d_{ij}\,\bar Q_{Li}\,\Phi\,d_{Rj}-Y^u_{ij}\,\bar Q_{Li}\,\tilde\Phi\,u_{Rj}-Y^e_{ij}\,\bar L_{Li}\,\Phi\,e_{Rj}+\text{h.c.},
\qquad
\tilde\Phi=i\sigma^2\Phi^*=\begin{pmatrix}\phi^{0*}\\ -\phi^-\end{pmatrix}.
\tag{4.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $Y^u$, $Y^d$, $Y^e$ | complex $3\times3$ Yukawa matrices in generation space | dimensionless |
| $i,j$ | generation indices, 1 to 3 | |
| $\tilde\Phi$ | conjugate doublet, hypercharge $-\tfrac12$, needed to give up-type quarks mass | mass dimension 1 |

Each term is a singlet (e.g. $\bar Q_L$, $\Phi$, $d_R$ have $Y=-\tfrac16,\tfrac12,-\tfrac13$). With $\Phi\to\langle\Phi\rangle+h$ the mass matrices are $M^f=Y^fv/\sqrt2$; after diagonalisation (section 5), for each fermion

$$
m_f=\frac{y_f\,v}{\sqrt2},\qquad
\mathcal L\supset-m_f\bar ff\Big(1+\frac hv\Big).
\tag{4.2}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $y_f$ | eigenvalue (singular value) of the Yukawa matrix for fermion $f$ | dimensionless |
| $m_f$ | fermion mass | mass dimension 1 |

The Higgs couples to each fermion in proportion to its mass. The Yukawas span six orders of magnitude: $y_e=2.9\times10^{-6}$, $y_\mu=6.1\times10^{-4}$, $y_\tau=0.010$, $y_b=0.024$ (at $m_b(m_b)=4.18$ GeV), $y_t=0.99$. The model accommodates these numbers without explaining them. And about 99 % of the proton's mass is QCD binding energy ([Module 23](../23-gauge-theories/README.md)), not Higgs-generated quark mass.

### 4.4 Anomaly cancellation

A chiral triangle loop can break a classical symmetry ([Module 23](../23-gauge-theories/README.md), section 9). For a gauge symmetry that is fatal: the Ward identities that remove unphysical polarisations fail. With all fermions written as left-handed Weyl fields, every $\operatorname{Tr}\big[T^a\{T^b,T^c\}\big]$ must vanish:

$$
\begin{aligned}
SU(3)^3:&\quad \textstyle\sum A(R)=0, &\qquad SU(3)^2\,U(1)_Y:&\quad \textstyle\sum_{\text{triplets}}Y=0,\\
SU(2)^2\,U(1)_Y:&\quad \textstyle\sum_{\text{doublets}}Y=0, &\qquad U(1)_Y^3:&\quad \textstyle\sum Y^3=0,\\
\text{grav}^2\,U(1)_Y:&\quad \textstyle\sum Y=0, &\qquad SU(2)\ \text{(global)}:&\quad \text{even number of doublets}.
\end{aligned}
\tag{4.3}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $A(R)$ | cubic anomaly coefficient of a representation: $+1$ for $\mathbf 3$, $-1$ for $\bar{\mathbf 3}$ | dimensionless |
| sums | over left-handed Weyl fields, counting colour and isospin components | |

$SU(2)^3$ and $SU(2)\,U(1)^2$ vanish automatically; the last line is Witten's global anomaly (1982). For one generation ($Q$, $u^c$, $d^c$, $L$, $e^c$ with $Y=\tfrac16,-\tfrac23,\tfrac13,-\tfrac12,1$):

- $SU(3)^3$: $Q$ contributes two triplets, $u^c$ and $d^c$ one antitriplet each: $2-1-1=0$.
- $SU(3)^2U(1)$: $2\cdot\tfrac16-\tfrac23+\tfrac13=0$.
- $SU(2)^2U(1)$: $3\cdot\tfrac16+(-\tfrac12)=0$. Quarks cancel leptons only because $N_c=3$.
- $U(1)^3$: $6\,(\tfrac16)^3+3\,(-\tfrac23)^3+3\,(\tfrac13)^3+2\,(-\tfrac12)^3+1^3=\tfrac1{36}-\tfrac{32}{36}+\tfrac{4}{36}-\tfrac{9}{36}+\tfrac{36}{36}=0$.
- grav$^2U(1)$: $6\cdot\tfrac16+3(-\tfrac23)+3\cdot\tfrac13+2(-\tfrac12)+1=0$.
- Global $SU(2)$: three quark doublets plus one lepton doublet, four in all.

Each generation is separately anomaly-free, and the cancellation ties quarks to leptons: equivalently, the charges of a generation sum to zero, $3(\tfrac23-\tfrac13)-1=0$. Given the representations, anomaly cancellation plus the existence of Yukawa couplings fixes all hypercharges up to normalisation (problem 5). Script 01 checks (4.3) exactly.

### 4.5 Accidental symmetries

Nobody imposes baryon or lepton number. With this field content every renormalisable gauge-invariant term happens to conserve $B$ ($\tfrac13$ per quark) and $L_e$, $L_\mu$, $L_\tau$: *accidental* symmetries, which explain proton stability and the absence of $\mu\to e\gamma$. Higher-dimension operators break them ([Module 22](../22-renormalization-eft/README.md), section 6.6): the dimension-five Weinberg operator violates $L$ by two and gives neutrino masses; dimension-six operators like $QQQL/\Lambda^2$ mediate proton decay. Even the renormalisable theory violates them through anomalies:

$$
\partial_\mu j^\mu_B=\partial_\mu j^\mu_L=N_g\,\frac{g^2}{32\pi^2}\,W^a_{\mu\nu}\tilde W^{a\mu\nu},
\tag{4.4}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $j^\mu_B$, $j^\mu_L$ | baryon- and lepton-number currents | mass dimension 3 |
| $N_g$ | number of generations, 3 | dimensionless |
| $\tilde W^{a\mu\nu}=\tfrac12\epsilon^{\mu\nu\rho\sigma}W^a_{\rho\sigma}$ | dual field strength | mass dimension 2 |

so $B-L$ is conserved while $B+L$ changes by $2N_g=6$ in transitions between $SU(2)$ vacua of different winding, the electroweak analogue of the QCD $\theta$-vacuum structure ([Module 23](../23-gauge-theories/README.md), section 10). At zero temperature the rate $\propto e^{-16\pi^2/g^2}\approx10^{-161}$ ('t Hooft 1976) is negligible; above the electroweak crossover (about 160 GeV) thermal transitions over the barrier, the *sphaleron* (energy about 9 TeV), are fast. This underlies electroweak baryogenesis and leptogenesis.

## 5. Flavour: the CKM matrix, CP violation and GIM

### 5.1 From Yukawa matrices to the CKM matrix

Diagonalise each mass matrix with two unitary matrices, $M^u=U^u_L\hat M^uU^{u\dagger}_R$, $M^d=U^d_L\hat M^dU^{d\dagger}_R$, and rotate the fields accordingly. Kinetic terms and photon and $Z$ couplings ($\bar u_L\gamma^\mu u_L$ etc.) are unchanged; only the charged current, linking up to down, notices:

$$
J^{\mu+}=\bar u_{Li}\gamma^\mu\,V_{ij}\,d_{Lj},
\qquad
V=U^{u\dagger}_L\,U^d_L=\begin{pmatrix}V_{ud}&V_{us}&V_{ub}\\ V_{cd}&V_{cs}&V_{cb}\\ V_{td}&V_{ts}&V_{tb}\end{pmatrix}.
\tag{5.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $U^{u,d}_{L,R}$ | unitary matrices diagonalising the quark mass matrices | dimensionless |
| $\hat M^{u}$, $\hat M^d$ | diagonal mass matrices, $\operatorname{diag}(m_u,m_c,m_t)$ and $\operatorname{diag}(m_d,m_s,m_b)$ | mass dimension 1 |
| $V$ | Cabibbo–Kobayashi–Maskawa (CKM) matrix, unitary | dimensionless |

The Higgs couplings are proportional to the mass matrices, so also diagonal. Hence no flavour-changing neutral currents at tree level: all flavour change goes through $W$ exchange weighted by $V$.

**Counting.** A unitary $n\times n$ matrix has $n^2$ parameters; $2n-1$ relative quark phases can be absorbed, leaving $(n-1)^2$: $\tfrac12n(n-1)$ angles and $\tfrac12(n-1)(n-2)$ phases. Two generations: one angle (Cabibbo), no phase. Three: three angles and one phase, which is why Kobayashi and Maskawa (1973) predicted a third generation to explain kaon CP violation.

### 5.2 Parametrisations and measured values

The standard parametrisation, with $s_{ij}=\sin\theta_{ij}$ and $c_{ij}=\cos\theta_{ij}$, is

$$
V=\begin{pmatrix}1&0&0\\0&c_{23}&s_{23}\\0&-s_{23}&c_{23}\end{pmatrix}
\begin{pmatrix}c_{13}&0&s_{13}e^{-i\delta}\\0&1&0\\-s_{13}e^{i\delta}&0&c_{13}\end{pmatrix}
\begin{pmatrix}c_{12}&s_{12}&0\\-s_{12}&c_{12}&0\\0&0&1\end{pmatrix}.
\tag{5.2}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\theta_{12}$, $\theta_{23}$, $\theta_{13}$ | quark mixing angles | rad |
| $\delta$ | Kobayashi–Maskawa CP-violating phase | rad |

The hierarchy $s_{13}\ll s_{23}\ll s_{12}$ is explicit in the Wolfenstein form, $s_{12}=\lambda$, $s_{23}=A\lambda^2$, $s_{13}e^{i\delta}=A\lambda^3(\rho+i\eta)$:

$$
V=\begin{pmatrix}1-\lambda^2/2&\lambda&A\lambda^3(\rho-i\eta)\\-\lambda&1-\lambda^2/2&A\lambda^2\\A\lambda^3(1-\rho-i\eta)&-A\lambda^2&1\end{pmatrix}+O(\lambda^4).
\tag{5.3}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\lambda$, $A$, $\rho$, $\eta$ | Wolfenstein parameters; $\lambda\approx0.225$ is the sine of the Cabibbo angle | dimensionless |
| $\bar\rho$, $\bar\eta$ | $\rho$, $\eta$ times $(1-\lambda^2/2+\dots)$, defined so that the apex of the unitarity triangle is exactly $(\bar\rho,\bar\eta)$ | dimensionless |

The PDG 2026 fit gives $\lambda=0.22517\pm0.00068$, $A=0.826^{+0.017}_{-0.015}$, $\bar\rho=0.1576\pm0.0092$, $\bar\eta=0.3556\pm0.0070$. Script 01 builds the exact unitary matrix from these and reproduces the PDG magnitudes, e.g. $\lvert V_{ub}\rvert=0.00376$, $\lvert V_{td}\rvert=0.00862$.

Unitarity gives six triangle relations; $V_{ud}V_{ub}^*+V_{cd}V_{cb}^*+V_{td}V_{tb}^*=0$, divided by $V_{cd}V_{cb}^*$, is a triangle with base $(0,0)$–$(1,0)$ and apex $(\bar\rho,\bar\eta)$. From the fit $\beta=22.9^\circ$, $\gamma=66.1^\circ$; $\sin2\beta=0.710\pm0.011$ is measured in $B^0\to J/\psi K_S$ (BaBar and Belle, 2001 onwards). The directly measured first row, $\lvert V_{ud}\rvert^2+\lvert V_{us}\rvert^2+\lvert V_{ub}\rvert^2=0.9984\pm0.0007$, is 2.3$\sigma$ short of unitarity; the cause is unresolved.

### 5.3 CP violation and the Jarlskog invariant

CP maps $V\to V^*$. Since phases of $V$ depend on field conventions, every physical CP-violating quantity is proportional to the rephasing invariant

$$
J=\operatorname{Im}\big(V_{us}V_{cb}V_{ub}^*V_{cs}^*\big)=c_{12}s_{12}c_{23}s_{23}c_{13}^2s_{13}\sin\delta,
\tag{5.4}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $J$ | Jarlskog invariant; twice the area of every unitarity triangle | dimensionless |

with $J=(3.16^{+0.13}_{-0.11})\times10^{-5}$ (PDG 2026), against a maximum $1/(6\sqrt3)\approx0.096$. CP violation also requires non-degenerate masses in each quark sector. It has been observed in kaons (1964), $B$ mesons (2001), charm (LHCb 2019) and baryons ($A_{CP}=(2.45\pm0.46\pm0.10)\%$ in $\Lambda_b^0\to pK^-\pi^+\pi^-$, LHCb, Nature 643, 1223, 2025), all consistent with the single KM phase.

### 5.4 The GIM mechanism

With two generations $\bar d\gamma^\mu d+\bar s\gamma^\mu s$ is invariant under rotations of $(d,s)$, so there is no $\bar s\gamma^\mu d\,Z$ coupling. With the up quark alone, the Cabibbo-rotated doublet would give one $\propto\sin\theta_C\cos\theta_C$ and make $K_L\to\mu^+\mu^-$ far too fast; Glashow, Iliopoulos and Maiani (1970) cancelled it with a charm doublet. At one loop, e.g. the $K^0$–$\bar K^0$ box,

$$
\mathcal A(s\to d)\propto\sum_{i=u,c,t}V_{is}^*V_{id}\,F\!\Big(\frac{m_i^2}{m_W^2}\Big),
\tag{5.5}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $F(x)$ | loop function of the internal quark mass | dimensionless |
| $V_{is}^*V_{id}$ | CKM weights; their sum is zero by unitarity | dimensionless |

and unitarity removes any mass-independent part, leaving differences such as $F(m_c^2/m_W^2)-F(m_u^2/m_W^2)\approx m_c^2/m_W^2$. Gaillard and Lee (1974) used the kaon mass difference to estimate $m_c\approx1.5$ GeV before the $J/\psi$ was found. The charm-loop formula $\Delta m_K\approx\frac{G_F^2}{6\pi^2}f_K^2B_Km_Km_c^2\lvert V_{cd}V_{cs}\rvert^2\eta_{cc}$ with $f_K=156$ MeV, $B_K=0.76$, $\eta_{cc}\approx1.4$ gives $2.3\times10^{-15}$ GeV, two-thirds of the measured $3.48\times10^{-15}$ GeV (the rest is long-distance). GIM suppression makes $B_s\to\mu^+\mu^-$, $b\to s\gamma$ and $K\to\pi\nu\bar\nu$ rare, hence sensitive to new physics; in loops with the top quark ($m_t\gg m_W$) it is lifted, which is why top loops dominate $B$–$\bar B$ mixing.

## 6. Neutrino masses and oscillations

### 6.1 Mass terms

In the minimal Standard Model neutrinos are massless; oscillations (Super-Kamiokande 1998, SNO 2001–2002, KamLAND 2002) show at least two are massive. A *Dirac* mass needs $\nu_R$ and $y_\nu\bar L\tilde\Phi\nu_R$ with $y_\nu\sim3\times10^{-13}$ for $m_\nu\sim0.05$ eV. Because $\nu_R$ is a singlet, a *Majorana* mass $\tfrac12M\overline{\nu_R^c}\nu_R$ is also allowed, with $M$ unconstrained. With both,

$$
\mathcal L_{\text{mass}}=-\frac12\begin{pmatrix}\overline{\nu_L}&\overline{\nu_R^c}\end{pmatrix}\begin{pmatrix}0&m_D\\ m_D&M\end{pmatrix}\begin{pmatrix}\nu_L^c\\ \nu_R\end{pmatrix}+\text{h.c.},
\qquad
m_\nu\simeq\frac{m_D^2}{M},\quad m_N\simeq M\quad(M\gg m_D).
\tag{6.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\nu^c=C\bar\nu^T$ | charge-conjugate field | mass dimension 3/2 |
| $m_D$ | Dirac mass from the Higgs vacuum value | mass dimension 1 |
| $M$ | Majorana mass of the singlet $\nu_R$ | mass dimension 1 |
| $m_\nu$, $m_N$ | light and heavy mass eigenvalues | mass dimension 1 |

This is the type-I *seesaw*: $m_D\sim m_t$ and $m_\nu\sim0.05$ eV give $M\sim6\times10^{14}$ GeV. Integrating out $\nu_R$ yields the Weinberg operator ([Module 22](../22-renormalization-eft/README.md), section 6.6); the light neutrinos are then Majorana and $L$ is violated by two units. Dirac or Majorana is the central open question.

### 6.2 The PMNS matrix

Diagonalising the lepton mass matrices puts a mixing matrix in the charged current: $\nu_\alpha=\sum_iU_{\alpha i}\nu_i$ ($\alpha=e,\mu,\tau$; $i=1,2,3$), with

$$
U=R_{23}\,U_{13}(\delta)\,R_{12}\cdot\operatorname{diag}\big(1,\,e^{i\alpha_{21}/2},\,e^{i\alpha_{31}/2}\big).
\tag{6.2}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $U$ | Pontecorvo–Maki–Nakagawa–Sakata (PMNS) matrix | dimensionless |
| $\theta_{12},\theta_{23},\theta_{13}$, $\delta$ | lepton mixing angles and Dirac CP phase (written $\delta_{\text{CP}}$) | rad |
| $\alpha_{21},\alpha_{31}$ | Majorana phases; physical only if neutrinos are Majorana | rad |

Unlike the CKM matrix, $U$ has two large angles. NuFIT 6.0 (Esteban et al. 2024; normal ordering, with Super-Kamiokande atmospheric data):

| Parameter | Best fit $\pm1\sigma$ |
|---|---|
| $\sin^2\theta_{12}$ | $0.308^{+0.012}_{-0.011}$ |
| $\sin^2\theta_{23}$ | $0.470^{+0.017}_{-0.013}$ (octant unresolved: without SK it is 0.561) |
| $\sin^2\theta_{13}$ | $0.02215^{+0.00056}_{-0.00058}$ |
| $\delta_{\text{CP}}$ | $212^{+26}_{-41}$ degrees (3$\sigma$ range 124–364) |
| $\Delta m^2_{21}$ | $(7.49\pm0.19)\times10^{-5}\ \text{eV}^2$ |
| $\Delta m^2_{31}$ | $(+2.513^{+0.021}_{-0.019})\times10^{-3}\ \text{eV}^2$ |

with $\Delta m^2_{ij}=m_i^2-m_j^2$. JUNO (20 kt of scintillator 52.5 km from two reactor complexes, running since August 2025) reports in a September 2026 preprint (arXiv:2609.37895, 207 live days) $\sin^2\theta_{12}=0.3036\pm0.0064$ and $\Delta m^2_{21}=(7.388\pm0.078)\times10^{-5}$ eV$^2$. The leptonic $J_{\max}=0.0333\pm0.0007$ is a thousand times the quark value; whether $\sin\delta\neq0$ is not established.

### 6.3 Oscillations in vacuum

A neutrino produced with charged lepton $\alpha$ is $\lvert\nu_\alpha\rangle=\sum_iU^*_{\alpha i}\lvert\nu_i\rangle$. At common energy $E\gg m_i$, eigenstate $i$ acquires relative phase $e^{-im_i^2L/2E}$ over distance $L$ (wave-packet decoherence is negligible on Earth):

$$
P(\nu_\alpha\to\nu_\beta)=\Big\lvert\sum_iU^*_{\alpha i}U_{\beta i}e^{-im_i^2L/2E}\Big\rvert^2
=\delta_{\alpha\beta}-4\sum_{i>j}\operatorname{Re}X^{\alpha\beta}_{ij}\sin^2\Delta_{ij}+2\sum_{i>j}\operatorname{Im}X^{\alpha\beta}_{ij}\sin2\Delta_{ij},
\tag{6.3}
$$

$$
X^{\alpha\beta}_{ij}=U^*_{\alpha i}U_{\beta i}U_{\alpha j}U^*_{\beta j},
\qquad
\Delta_{ij}=\frac{\Delta m^2_{ij}L}{4E}=1.267\,\frac{\Delta m^2_{ij}[\text{eV}^2]\,L[\text{km}]}{E[\text{GeV}]}.
\tag{6.4}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $L$ | baseline | km |
| $E$ | neutrino energy | GeV |
| $X^{\alpha\beta}_{ij}$ | quartic products of PMNS elements; $\operatorname{Im}X^{e\mu}_{ij}=\pm J$ | dimensionless |
| $\Delta_{ij}$ | oscillation phase | rad |

For antineutrinos $U\to U^*$, flipping the $\operatorname{Im}X$ term: leptonic CP violation appears as $P(\nu_\mu\to\nu_e)\neq P(\bar\nu_\mu\to\bar\nu_e)$. For two states,

$$
P(\nu_\alpha\to\nu_\beta)=\sin^22\theta\,\sin^2\!\Big(1.267\,\frac{\Delta m^2L}{E}\Big),\qquad\alpha\neq\beta .
\tag{6.5}
$$

At 4 MeV the oscillation length $4\pi E/\Delta m^2$ is 3.9 km for $\Delta m^2_{31}$ and 132 km for $\Delta m^2_{21}$: hence Daya Bay (about 1.6 km) for $\theta_{13}$, KamLAND (about 180 km) for $\Delta m^2_{21}$, and JUNO at 52.5 km, at the first $\Delta m^2_{21}$ minimum while resolving the ordering-dependent $\Delta m^2_{31}$ wiggles. Oscillations cannot measure the absolute mass scale or the Majorana phases.

### 6.4 Matter effects

In matter, coherent forward scattering gives a flavour-dependent refractive index. Only $\nu_e$ has a charged-current forward amplitude on electrons. After a Fierz rearrangement the interaction is $-\frac{G_F}{\sqrt2}[\bar\nu_e\gamma^\mu(1-\gamma^5)\nu_e][\bar e\gamma_\mu(1-\gamma^5)e]$, and for unpolarised electrons at rest $\langle\bar e\gamma_\mu(1-\gamma^5)e\rangle=N_e\delta_{\mu0}$, leaving $-\sqrt2G_FN_e\,\nu_{eL}^\dagger\nu_{eL}$, a potential energy

$$
V_{\text{CC}}=\sqrt2\,G_F\,N_e=7.63\times10^{-14}\ \text{eV}\times Y_e\,\frac{\rho}{\text{g cm}^{-3}} .
\tag{6.6}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $N_e$ | electron number density | mass dimension 3 ($\text{cm}^{-3}$) |
| $Y_e$ | electrons per nucleon: 0.5 for light elements, 0.494 for the mantle, about 0.466 for an iron-rich core | dimensionless |
| $\rho$ | mass density | g cm$^{-3}$ |
| $V_{\text{CC}}$ | matter potential for $\nu_e$ ($-V_{\text{CC}}$ for $\bar\nu_e$) | eV |

The neutral-current potential is common to all active flavours and drops out. In the mantle $V_{\text{CC}}\approx1.7\times10^{-13}$ eV, comparable with $\Delta m^2_{31}/2E\sim10^{-12}$ eV at 1 GeV. In the flavour basis, $i\,d\psi/dx=H\psi$ with

$$
H=\frac{1}{2E}\,U\operatorname{diag}\big(0,\Delta m^2_{21},\Delta m^2_{31}\big)U^\dagger+\operatorname{diag}\big(V_{\text{CC}}(x),0,0\big).
\tag{6.7}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\psi(x)$ | three-component flavour amplitude at position $x$ along the path | dimensionless |
| $H$ | effective Hamiltonian, the difference of wavenumbers from a common value | eV |

For two flavours in constant density $H$ is diagonalised by a matter angle:

$$
\sin^22\theta_m=\frac{\sin^22\theta}{(\cos2\theta-A)^2+\sin^22\theta},
\qquad
\Delta m^2_m=\Delta m^2\sqrt{(\cos2\theta-A)^2+\sin^22\theta},
\qquad
A=\frac{2EV_{\text{CC}}}{\Delta m^2},
\tag{6.8}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\theta_m$ | effective mixing angle in matter | rad |
| $\Delta m^2_m$ | effective mass-squared splitting in matter | eV$^2$ |
| $A$ | ratio of matter potential to vacuum splitting | dimensionless |

and (6.5) holds with $\theta\to\theta_m$, $\Delta m^2\to\Delta m^2_m$. At $A=\cos2\theta$ mixing is maximal for any vacuum angle: the MSW resonance (Wolfenstein 1978; Mikheyev and Smirnov 1985). It needs $\Delta m^2\cos2\theta>0$ for neutrinos and $<0$ for antineutrinos, so matter effects measure the sign of $\Delta m^2$: for $\Delta m^2_{21}$ fixed by solar data, for $\Delta m^2_{31}$ the open mass-ordering question. The $\Delta m^2_{31}$ resonance lies near 7 GeV in the mantle ($\rho=4.5$ g cm$^{-3}$) and 3 GeV in the core.

In the Sun a 10 MeV $^8$B neutrino is born far above resonance ($A\approx2$), almost purely in the heavier local eigenstate, and follows it adiabatically to vacuum (the adiabatic theorem of [Module 08](../08-time-dependent-dynamics/README.md); the Landau–Zener jump probability at the avoided crossing is negligible). It emerges as $\nu_2$: $P_{ee}\approx\cos^4\theta_{13}\sin^2\theta_{12}+\sin^4\theta_{13}=0.295$, close to SNO's measured value of about 0.3. Low-energy pp neutrinos are below resonance and see averaged vacuum oscillations, $P_{ee}\approx\cos^4\theta_{13}(1-\tfrac12\sin^22\theta_{12})=0.55$, as Borexino measured. The transition between regimes near 2–5 MeV is the signature of MSW.

### 6.5 Through the Earth

For a path through layers of constant density the evolution operator is a product,

$$
S=e^{-iH_nL_n}\cdots e^{-iH_2L_2}\,e^{-iH_1L_1},
\qquad
P(\nu_\alpha\to\nu_\beta)=\lvert S_{\beta\alpha}\rvert^2 ,
\tag{6.9}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $S$ | $3\times3$ unitary evolution (propagator) matrix for the whole path | dimensionless |
| $H_k$, $L_k$ | Hamiltonian (6.7) and path length in layer $k$ | eV, eV$^{-1}$ |

This is the structure of the Thomson–Haskell propagator matrix, here unitary. Script 02 implements PREM (Dziewonski and Anderson 1981), checks its mass and moment of inertia, and computes oscillograms of $P(\nu_\mu\to\nu_e)$ against energy and zenith angle. For mantle-only paths in the normal ordering it reaches 0.49 near 6–7 GeV; in the inverted ordering it stays below 0.15 for neutrinos. Core-crossing paths ($\cos\theta_z<-0.84$) show enhancement at 3–6 GeV even off resonance: *parametric resonance* (Akhmedov; Petcov, 1998), when the phases accumulated in mantle and core match, like Bragg reflection.

The matter term depends on $N_e=Y_e\rho N_A$, not $\rho$. Seismology, mass and moment of inertia constrain $\rho$; oscillations constrain $Y_e\rho$. The ratio bears on the light elements (H, C, O, Si, S) thought to cause the core's 5–10 % density deficit relative to iron, since they have $Y_e$ between 0.5 and 1 against 0.466 for iron (section 11.4).

### 6.6 Mass ordering, absolute mass and the Majorana question

**Ordering** (normal $m_1<m_2<m_3$ or inverted $m_3<m_1<m_2$) is undecided as of late 2026. NuFIT 6.0 prefers normal by $\Delta\chi^2=6.1$ only with Super-Kamiokande atmospheric data. The joint T2K–NOvA analysis (Nature 646, 818, 2025) found no strong preference. JUNO's September 2026 preprint favours normal ordering by at least 2.1$\sigma$ when combined with accelerator measurements of $\lvert\Delta m^2_{31}\rvert$. Hyper-Kamiokande (start expected around 2028), DUNE and JUNO are designed to settle it.

**Absolute mass.** Oscillations require $\sum m_\nu\ge0.059$ eV (normal) or $0.099$ eV (inverted). KATRIN's tritium endpoint gives $m_\beta=(\sum_i\lvert U_{ei}\rvert^2m_i^2)^{1/2}<0.45$ eV at 90 % CL (Science 388, 180, 2025). DESI DR2 baryon acoustic oscillations with the CMB give $\sum m_\nu<0.064$ eV at 95 % in $\Lambda$CDM (2025), pressing on the oscillation minimum; the bound relaxes to about 0.16 eV if dark energy evolves. Whether this tension is a fluctuation, a cosmological systematic or new physics is open.

**Majorana or Dirac.** Neutrinoless double-beta decay $(A,Z)\to(A,Z+2)+2e^-$ requires Majorana neutrinos, with rate $\propto\lvert m_{\beta\beta}\rvert^2=\lvert\sum_iU_{ei}^2m_i\rvert^2$. KamLAND-Zen ($^{136}$Xe) finds $T_{1/2}>3.8\times10^{26}$ yr (90 % CL), so $m_{\beta\beta}<28$–122 meV, the range reflecting nuclear matrix elements uncertain by a factor two to three (Phys. Rev. Lett. 135, 262501, 2025).

## 7. The Higgs boson

### 7.1 Couplings and decays

In unitary gauge, (3.2) and (4.2) give every Higgs coupling in terms of masses and $v$:

$$
\mathcal L_h=\Big(m_W^2W^+_\mu W^{-\mu}+\tfrac12m_Z^2Z_\mu Z^\mu\Big)\Big(1+\frac hv\Big)^2-\sum_fm_f\bar ff\,\frac hv-\frac{m_h^2}{2v}h^3-\frac{m_h^2}{8v^2}h^4 .
\tag{7.1}
$$

Once $m_h$ is known every coupling is predicted; $m_h=125.20$ GeV gives $\lambda=m_h^2/2v^2=0.129$. The width to a fermion pair is

$$
\Gamma(h\to f\bar f)=N_c\,\frac{G_F\,m_h\,m_f^2}{4\sqrt2\,\pi}\,\beta_f^3,
\qquad
\beta_f=\sqrt{1-4m_f^2/m_h^2},
\tag{7.2}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\beta_f$ | velocity of $f$ in the Higgs rest frame; $\beta^3$ reflects the $P$-wave decay of a scalar to a fermion pair | dimensionless |

For quarks $m_f$ is the $\overline{\text{MS}}$ mass at $\mu=m_h$ ($m_b(m_h)\approx2.79$ GeV) and QCD corrections multiply by about 1.2; script 01 gets $\Gamma(\tau\tau)=0.26$ MeV and $\Gamma(b\bar b)=2.4$ MeV. The predicted total width is 4.1 MeV, with branching ratios $b\bar b$ 58 %, $WW^*$ 21 %, $gg$ 8 %, $\tau\tau$ 6.3 %, $c\bar c$ 2.9 %, $ZZ^*$ 2.6 %, $\gamma\gamma$ 0.23 %, $Z\gamma$ 0.15 %, $\mu\mu$ 0.022 %. The $gg$ and $\gamma\gamma$ modes go through loops (top; $W$ and top interfering destructively), and gluon fusion dominates production at the LHC.

### 7.2 Discovery and measured properties (status 2026)

ATLAS and CMS announced the discovery on 4 July 2012 (Phys. Lett. B 716, 1 and 30). From the PDG Higgs review of June 2026:

- **Mass.** PDG average $m_h=125.20\pm0.11$ GeV. The most precise single results: ATLAS Run 1+2 combination $125.11\pm0.11$ GeV, CMS $4\ell$ $125.08\pm0.11$ GeV.
- **Spin and parity.** $0^{++}$ strongly favoured; $\gamma\gamma$ decay excludes spin 1 (Landau–Yang).
- **Signal strength.** Global $\mu=1.023^{+0.056}_{-0.053}$ (ATLAS), $1.014^{+0.055}_{-0.053}$ (CMS); theory is now the largest uncertainty.
- **Couplings.** $W$, $Z$, $t$, $b$, $\tau$ couplings measured to 5–10 %, all consistent with (7.1); evidence above 3$\sigma$ for $h\to\mu^+\mu^-$ in each experiment (the first second-generation coupling); about 3$\sigma$ for $h\to Z\gamma$ combined; charm coupling below about three times its predicted value.
- **Width.** From off-shell versus on-shell $ZZ$ production (assuming equal couplings in both): $4.3^{+2.7}_{-1.9}$ MeV (ATLAS), $3.0^{+2.0}_{-1.5}$ MeV (CMS).
- **Self-coupling.** Not yet observed: the ATLAS–CMS Run 2 combination gives $-0.71<\kappa_\lambda<6.1$ (95 % CL) for the trilinear coupling in units of its predicted value; the high-luminosity LHC aims at about 30 %.

### 7.3 Is the vacuum stable?

$\lambda$ runs: the top loop drives it down, gauge loops up. For $m_h=125$ GeV and $m_t\approx173$ GeV, next-to-next-to-leading-order analyses (Degrassi et al. 2012; Buttazzo et al. 2013) find $\lambda<0$ above about $10^{10}$–$10^{11}$ GeV, so our vacuum is metastable, with a lifetime vastly longer than the age of the universe. The conclusion shifts by an order of magnitude in scale per GeV of $m_t$ and assumes no new physics up to that scale: it describes how the Standard Model extrapolates, not the fate of the universe.

## 8. Precision electroweak tests and the W mass

### 8.1 Loops that know about heavy particles

Beyond tree level, the relation (3.8) becomes

$$
m_W^2\Big(1-\frac{m_W^2}{m_Z^2}\Big)=\frac{\pi\alpha(0)}{\sqrt2\,G_F}\,\frac{1}{1-\Delta r},
\qquad
\Delta\rho_t=\frac{3\,G_F\,m_t^2}{8\sqrt2\,\pi^2}\approx0.0093 .
\tag{8.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\Delta r$ | radiative correction, 0.036 from the measured masses (script 01) | dimensionless |
| $\Delta\rho_t$ | top–bottom contribution to $\rho-1$ from the splitting of the $(t,b)$ doublet | dimensionless |

$\Delta r\approx\Delta\alpha-(\cos^2\theta_W/\sin^2\theta_W)\Delta\rho+\dots$, with $\Delta\alpha\approx0.059$ from the running of $\alpha$. The top term is quadratic in $m_t$ because a fermion whose mass comes from a Higgs coupling does not decouple; the Higgs enters only logarithmically (Veltman's screening). LEP and SLC data pointed to a top mass near 175 GeV, with an uncertainty of order 20 GeV, before CDF and D0 found it in 1995. Today, omitting each in turn from the PDG 2026 fit, the data predict $m_t=173.7\pm1.5$ GeV (measured $172.60\pm0.27$) and $m_h=111^{+19}_{-17}$ GeV (measured 125.2). Heavy new particles coupling to $W$ and $Z$ appear as oblique parameters: $-0.072\le S\le0.039$ and $-0.027\le T\le0.058$ at 95 % (each alone).

### 8.2 The W mass

| Measurement | $m_W$ (MeV) |
|---|---|
| LEP 2 combination | $80376\pm33$ |
| D0 (2012) | $80375\pm23$ |
| LHCb (2021) | $80354\pm32$ |
| CDF II (Science 376, 170, 2022) | $80433.5\pm9.4$ |
| ATLAS (2024 reanalysis of 7 TeV data) | $80366.5\pm15.9$ |
| CMS (2024) | $80360.2\pm9.9$ |
| PDG 2026 average, without CDF | $80362.5\pm7.7$ |
| Standard Model, indirect (PDG 2026 fit without $m_W$) | $80357\pm6$ |

The CDF result lay about 7$\sigma$ above the Standard Model and prompted hundreds of new-physics papers. The LHC measurements since agree with the Standard Model and each other; the PDG 2026 average has $p=0.97$ without CDF and $0.0006$ with it. The CDF value is generally regarded as an unexplained outlier, though no specific flaw has been identified.

## 9. What the Standard Model does not explain

The Standard Model has 19 parameters (three gauge couplings, two Higgs parameters, nine charged-fermion masses, four CKM parameters, $\bar\theta$), plus seven or nine for neutrinos. No measurement within its domain contradicts it at 5$\sigma$ as of 2026: the muon $g-2$ discrepancy disappeared when the 2025 Theory Initiative white paper adopted lattice hadronic vacuum polarisation, and LHCb's 2022 reanalysis found the lepton-universality ratios $R_K$, $R_{K^*}$ consistent with the Standard Model. What the model fails to account for:

- **Dark matter.** $\Omega_ch^2=0.120$, five times the baryon density; no Standard Model particle qualifies (neutrinos give $\Omega_\nu h^2=\sum m_\nu/93.1\ \text{eV}<0.001$). LZ excludes spin-independent WIMP–nucleon cross-sections above $2.2\times10^{-48}$ cm$^2$ at 40 GeV (Phys. Rev. Lett. 135, 011802, 2025).
- **Baryon asymmetry.** $n_B/n_\gamma\approx6.1\times10^{-10}$. Sakharov's conditions are met qualitatively, but for $m_h=125$ GeV the electroweak transition is a crossover (no departure from equilibrium), and CKM CP violation, $J$ times quark mass differences in units of $T\sim100$ GeV, is of order $10^{-20}$.
- **Neutrino mass** needs new fields ($\nu_R$) or a new scale (section 6.1).
- **Hierarchy problem**: quadratic sensitivity of the Higgs mass to heavy thresholds ([Module 22](../22-renormalization-eft/README.md), section 7.1).
- **Strong CP**: $\lvert\bar\theta\rvert<10^{-10}$ unexplained ([Module 23](../23-gauge-theories/README.md), section 10.3). The electron EDM bound $\lvert d_e\rvert<4.1\times10^{-30}\,e$ cm (JILA, Science 381, 46, 2023) probes new CP violation up to about 10 TeV.
- **Gravity** is absent except as an effective theory ([Module 22](../22-renormalization-eft/README.md), section 8); the cosmological constant is unexplained.
- **Flavour**: why three generations, the mass hierarchy, small quark but large lepton mixing.

## 10. Beyond the Standard Model

### 10.1 Grand unification and proton decay

$SU(5)$ (Georgi and Glashow 1974) puts a generation into $\bar{\mathbf 5}=(d^c,L)$ and $\mathbf{10}=(Q,u^c,e^c)$. Charge quantisation follows (generators are traceless, so $Q_e=-3Q_d$), the anomalies of $\bar{\mathbf 5}$ and $\mathbf{10}$ cancel, and the couplings must meet at a scale $M_X$. With $\alpha_1=\tfrac53\alpha_Y$, one-loop running is

$$
\frac{1}{\alpha_i(\mu)}=\frac{1}{\alpha_i(m_Z)}-\frac{b_i}{2\pi}\ln\frac{\mu}{m_Z},
\qquad
b_i=-\frac{11}{3}C_2(G_i)+\frac23\sum_{\text{Weyl}}T_i(R)+\frac13\sum_{\text{scalars}}T_i(R),
\tag{10.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\alpha_i=g_i^2/4\pi$ | gauge couplings: $i=1$ hypercharge (GUT-normalised), 2 weak, 3 strong | dimensionless |
| $b_i$ | one-loop coefficients; SM $(\tfrac{41}{10},-\tfrac{19}{6},-7)$, MSSM $(\tfrac{33}{5},1,-3)$ | dimensionless |
| $C_2(G)$ | quadratic Casimir of the adjoint, $N$ for $SU(N)$, 0 for $U(1)$ | dimensionless |
| $T(R)$ | index of representation $R$: $\tfrac12$ for a fundamental; $\tfrac35Y^2$ per component for $U(1)$ | dimensionless |

and at $M_X$, $\sin^2\theta_W=3/8$. Script 04 derives the $b_i$ from the field content and runs $\alpha_i^{-1}(m_Z)=59.0,\,29.6,\,8.5$. In the Standard Model the pairwise crossings spread from $10^{13}$ to $10^{17}$ GeV; demanding unification predicts $\sin^2\theta_W(m_Z)=0.208$ against the measured 0.2312. $X$-boson exchange gives a dimension-six proton-decay amplitude $\sim g^2/M_X^2$, so

$$
\tau_p\sim\frac{M_X^4}{\alpha_G^2\,m_p^5},
\tag{10.2}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $M_X$ | mass of the heavy $SU(5)$ gauge bosons | GeV |
| $\alpha_G$ | unified coupling at $M_X$ | dimensionless |
| $m_p$ | proton mass | GeV |

up to hadronic factors of order 1–10. Minimal $SU(5)$ with Standard Model running ($M_X\approx7\times10^{14}$ GeV) gives $\tau_p\sim10^{31}$ yr; Super-Kamiokande finds $\tau(p\to e^+\pi^0)>2.4\times10^{34}$ yr (90 % CL; Phys. Rev. D 102, 112011, 2020). Minimal non-supersymmetric $SU(5)$ is excluded twice over. $SO(10)$, whose $\mathbf{16}$ holds a full generation including $\nu_R$, remains viable with intermediate scales.

### 10.2 Supersymmetry after the LHC

Supersymmetry pairs fermions with bosons. In the MSSM, superpartner loops cancel the Higgs mass's quadratic sensitivity, the lightest neutralino can be dark matter, and with superpartners near 1 TeV the couplings meet at $(1$–$2.5)\times10^{16}$ GeV with $\alpha_G^{-1}\approx26$ (script 04; exact one-loop unification would predict $\sin^2\theta_W=0.229$, or 0.231 with superpartners at $m_Z$, against 0.2312 measured). The LHC has found no superpartner: in simplified models Run 2 excludes gluinos up to roughly 2 TeV and top squarks up to roughly 1.2 TeV, less for compressed spectra, and $m_h=125$ GeV (above the MSSM tree bound $m_h\le m_Z$) needs multi-TeV stops or large stop mixing. Supersymmetry as a solution of the hierarchy problem now needs per-cent-level tuning or non-minimal structure; whether it exists at any scale is open.

### 10.3 Other directions

- **Leptogenesis.** Out-of-equilibrium, CP-violating decays of heavy $\nu_R$ make a lepton asymmetry that sphalerons convert to baryons (Fukugita and Yanagida 1986); viable for $M\gtrsim10^9$ GeV in the simplest version.
- **Axions** solve strong CP and could be dark matter ([Module 23](../23-gauge-theories/README.md), section 10.4); haloscopes have reached QCD-axion sensitivity in narrow mass ranges near a few $\mu$eV, without a signal.
- **Composite Higgs** models (a pseudo-Goldstone Higgs, like the pion) and **light, feebly coupled particles** (sterile neutrinos, dark photons) are constrained but not excluded; the LSND and MiniBooNE short-baseline anomalies have not been confirmed.

## 11. Neutrinos as probes of the Earth

### 11.1 Geoneutrino sources

The $^{238}$U ($^{232}$Th) chain reaches lead after eight (six) $\alpha$ and six (four) $\beta^-$ decays, each $\beta^-$ emitting an $\bar\nu_e$. Per kilogram of element,

$$
\ell=\frac{f\,N_A}{A_{\text{el}}}\,\frac{\ln2}{T_{1/2}}\,n_{\bar\nu},
\qquad
h=\frac{f\,N_A}{A_{\text{el}}}\,\frac{\ln2}{T_{1/2}}\,\big(Q-\langle E_{\bar\nu}\rangle\big),
\tag{11.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\ell$, $h$ | antineutrino luminosity and heat production per kg of element | kg$^{-1}$ s$^{-1}$, W kg$^{-1}$ |
| $f$ | atomic abundance of the parent isotope in the element | dimensionless |
| $A_{\text{el}}$ | molar mass of the element | kg mol$^{-1}$ |
| $T_{1/2}$ | half-life: $4.468\times10^9$ yr ($^{238}$U), $1.405\times10^{10}$ yr ($^{232}$Th), $1.248\times10^9$ yr ($^{40}$K) | s |
| $n_{\bar\nu}$ | antineutrinos per chain decay: 6 (U), 4 (Th) | dimensionless |
| $Q-\langle E_{\bar\nu}\rangle$ | heat deposited per chain decay: 47.7 MeV ($^{238}$U), 40.4 MeV ($^{232}$Th) | J |

Script 03 obtains $\ell_U=7.4\times10^7$ and $\ell_{Th}=1.6\times10^7$ kg$^{-1}$s$^{-1}$, $h_U=98$ and $h_{Th}=26$ $\mu$W kg$^{-1}$, $h_K=3.4$ nW kg$^{-1}$, matching Fiorentini, Lissia and Mantovani (2007). Only $^{234m}$Pa and $^{214}$Bi (U chain) and $^{212}$Bi and $^{228}$Ac (Th chain) have endpoints above the 1.806 MeV threshold of inverse beta decay, $\bar\nu_e+p\to e^++n$; $^{40}$K and $^{235}$U antineutrinos are invisible to it.

### 11.2 Flux and signal

The flux at a detector at $\mathbf r_D$ is a Green's-function integral over the source distribution:

$$
\Phi(\mathbf r_D)=\langle P_{ee}\rangle\int d^3r\,\frac{a(\mathbf r)}{4\pi\lvert\mathbf r-\mathbf r_D\rvert^2},
\qquad
a(\mathbf r)=\rho(\mathbf r)\,c(\mathbf r)\,\ell .
\tag{11.2}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\Phi$ | $\bar\nu_e$ flux at the detector | cm$^{-2}$ s$^{-1}$ |
| $a(\mathbf r)$ | antineutrino emission per unit volume | m$^{-3}$ s$^{-1}$ |
| $c(\mathbf r)$ | mass fraction of U or Th | dimensionless |
| $\langle P_{ee}\rangle$ | survival probability averaged over the source volume and spectrum | dimensionless |

For a uniform spherical shell $r_1<r<r_2$ seen from radius $D\ge r_2$ the integral is elementary:

$$
\Phi=\frac{\langle P_{ee}\rangle\,a}{2D}\big[F(r_2)-F(r_1)\big],
\qquad
F(r)=rD+\frac{r^2-D^2}{2}\ln\frac{D+r}{D-r},
\tag{11.3}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $r_1$, $r_2$ | inner and outer radii of the shell | m |
| $D$ | distance of the detector from the Earth's centre | m |
| $F(r)$ | antiderivative of $r\ln[(D+r)/(D-r)]$ | m$^2$ |

Script 03 checks (11.3) against direct integration. A full ball seen from its surface gives $aR/2$; a thin shell of thickness $h$ gives $\tfrac12ah[1+\ln(2R/h)]$, whose logarithm is the near-field weighting that makes the crust within a few hundred kilometres dominate. Baselines far exceed the oscillation length (about 100 km at 3 MeV), so

$$
\langle P_{ee}\rangle=\cos^4\theta_{13}\Big(1-\tfrac12\sin^22\theta_{12}\Big)+\sin^4\theta_{13}=0.549 .
\tag{11.4}
$$

Signals are quoted in terrestrial neutrino units (1 TNU = one inverse-beta-decay event per $10^{32}$ free protons per year at full efficiency). Folding $\sigma(E)\approx9.52\times10^{-44}\,\text{cm}^2\,E_ep_e/\text{MeV}^2$, $E_e=E-1.293$ MeV (Vogel and Beacom 1999), with the chain spectra gives

$$
S\,[\text{TNU}]=12.8\,\Phi_U+4.04\,\Phi_{Th},
\tag{11.5}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $S$ | geoneutrino signal | TNU |
| $\Phi_U$, $\Phi_{Th}$ | $\bar\nu_e$ fluxes at the detector from the U and Th chains, in $10^6$ cm$^{-2}$ s$^{-1}$ | $10^6$ cm$^{-2}$ s$^{-1}$ |
| $E_e$, $p_e$ | positron energy and momentum | MeV |

The coefficients are from Fiorentini et al. (2007). Script 03 builds approximate spectra from the four main branches and reproduces both coefficients within 1 %, but only with the relativistic Fermi function; the non-relativistic one gives 25 % less, because Coulomb attraction by a $Z\approx84$–92 daughter enhances slow electrons and hence energetic antineutrinos.

### 11.3 What the measurements say

KamLAND (18 years to 2020, including years with most Japanese reactors off) detected $174^{+31}_{-29}$ geoneutrinos, separated U from Th for the first time, disfavoured high-heat models at 99.76 % CL and excluded a fully radiogenic Earth at 5.2$\sigma$ for a homogeneous mantle (Geophys. Res. Lett. 49, e2022GL099566, 2022). Borexino (3263 days to 2019) measured $47.0^{+8.4}_{-7.7}{}^{+2.4}_{-1.9}$ TNU, including a mantle signal of $21.2^{+9.6}_{-9.0}$ TNU after subtracting its crustal model, i.e. $24.6^{+11.1}_{-10.4}$ TW of mantle U+Th heat (Phys. Rev. D 101, 012009, 2020). SNO+ reported a first signal in 2025, and $49^{+13}_{-12}$ TNU from 685 live days in a 2026 analysis. Surface heat flow is about 46 TW; bulk-silicate-Earth (BSE) models give about 10–15 TW of radiogenic heat ("low-Q"), 17–22 TW ("medium-Q") or above 25 TW ("high-Q"), and the ratio to heat loss constrains the Earth's thermal history. KamLAND favours low to medium radiogenic heat, Borexino medium to high; both depend on the crust subtracted. JUNO should collect several hundred geoneutrinos a year, against a large reactor background.

### 11.4 Oscillation and absorption tomography

*Absorption tomography* uses neutrinos above about 10 TeV, for which the Earth is opaque along diameters. From one year of IceCube data, Donini, Palomares-Ruiz and Salvado (Nature Physics 15, 37, 2019) found an Earth mass of $6.0^{+1.6}_{-1.3}\times10^{24}$ kg: a demonstration, not a competitive measurement. *Oscillation tomography* uses the 2–10 GeV matter effect (section 6.5) to measure $Y_e\rho$ along core-crossing paths, and with $\rho$ from seismology constrains the core's light-element content. Studies for Hyper-Kamiokande, DUNE, the IceCube Upgrade and KM3NeT-ORCA project per-cent-level constraints on core $Y_e$ only after about a decade of data.

## Worked examples

### Example 1: The photon mass inside a superconductor

*Problem.* The measured London penetration depths at low temperature are about 16 nm for aluminium and 39 nm for niobium. What photon mass do they correspond to, and how does the free-electron estimate for Al compare? Compare with the ionosphere.

*Solution.* By (2.4), $m_\gamma c^2=\hbar c/\lambda_L$ with $\hbar c=197.3$ eV nm: 12.3 eV for Al and 5.1 eV for Nb. If all conduction electrons condensed, Al ($n=1.81\times10^{29}$ m$^{-3}$) would have $\lambda_L=\sqrt{m_e/\mu_0ne^2}=12.5$ nm; the measured value is larger because of nonlocal (Pippard) effects, but the scale is right. In the ionospheric F layer, $N_e\approx10^{12}$ m$^{-3}$ gives $f_p=9.0$ MHz, $\hbar\omega_p=3.7\times10^{-8}$ eV and screening length $c/\omega_p=5.3$ m. For the $W$, $m_W=80$ GeV and range $\hbar c/m_Wc^2=2.5\times10^{-3}$ fm. One mechanism, spanning 18 orders of magnitude in mass.

### Example 2: Electroweak numbers and the number of neutrinos

*Problem.* From $G_F=1.16638\times10^{-5}$ GeV$^{-2}$, $m_W=80.3625$ GeV and $m_Z=91.1876$ GeV, find $v$, $g$, $g'$, $e$ and the on-shell $\sin^2\theta_W$. Then use the LEP measurement $\Gamma_{\text{inv}}/\Gamma_{\ell\ell}=5.942\pm0.016$ to count light neutrinos.

*Solution.* (3.8) gives $v=246.22$ GeV; then $g=2m_W/v=0.6528$, $\sin^2\theta_W=1-m_W^2/m_Z^2=0.2233$, $g'=g\tan\theta_W=0.3500$, $e=g\sin\theta_W=0.3085$, so $e^2/4\pi=1/132.0$: neither $1/137$ nor $1/128$, the mismatch being $\Delta r=0.036$ of (8.1). For charged leptons with $\sin^2\theta_{\text{eff}}=0.2315$, (3.11) gives $g_V=-0.037$, $g_A=-\tfrac12$, so $\Gamma_{\nu\bar\nu}/\Gamma_{\ell\ell}=1/[4(g_V^2+g_A^2)]=1.989$ (1.991 with all corrections). Hence $N_\nu=5.942/1.991=2.984\pm0.008$. LEP quoted $2.9840\pm0.0082$ (Phys. Rep. 427, 257, 2006); a re-evaluation of the luminosity measurement moved it to $2.9963\pm0.0074$ (Janot and Jadach 2020). A fourth light neutrino coupling to the $Z$ is excluded.

### Example 3: Matter effects on an atmospheric neutrino crossing the Earth

*Problem.* For $\Delta m^2_{31}=2.513\times10^{-3}$ eV$^2$ and $\sin^2\theta_{13}=0.0222$, find the MSW resonance energy in the lower mantle ($\rho=4.5$ g cm$^{-3}$, $Y_e=0.494$) and in the outer core ($\rho=11$, $Y_e=0.466$). Estimate the oscillation maximum for a mantle path, and compare with the full calculation.

*Solution.* (6.6) gives $V=1.70\times10^{-13}$ eV (mantle) and $3.91\times10^{-13}$ eV (core). Resonance at $A=\cos2\theta_{13}$, i.e. $E=\Delta m^2\cos2\theta_{13}/2V=7.1$ GeV (mantle) and 3.1 GeV (core). There $\sin^22\theta_m=1$ and $\Delta m^2_m=\Delta m^2\sin2\theta_{13}=7.4\times10^{-4}$ eV$^2$, so full conversion needs $1.267\,\Delta m^2_mL/E=\pi/2$: $L\approx1.2\times10^4$ km, about a diameter, while mantle-only chords are at most 10,800 km. With $P(\nu_\mu\to\nu_e)\approx\sin^2\theta_{23}\sin^22\theta_m\sin^2(\dots)$ the maximum is about $\sin^2\theta_{23}=0.47$. Script 02 (three flavours, PREM) finds 0.49 near 6–7 GeV and $\cos\theta_z\approx-0.8$ for normal ordering, under 0.15 for inverted: this difference is how atmospheric-neutrino detectors determine the ordering.

### Example 4: Geoneutrinos and the Earth's radiogenic heat

*Problem.* Take a bulk silicate Earth with 20 ppb U, 80 ppb Th and 240 ppm K (McDonough and Sun 1995), a continental crust of mass $2.1\times10^{22}$ kg with 1.3 ppm U, 5.6 ppm Th and 1.5 % K (Rudnick and Gao 2003), and the rest of the U, Th and K uniformly in the mantle. Find the radiogenic heat and the signal at a continental site, modelling the local crust as a 35 km shell of density 2800 kg m$^{-3}$.

*Solution.* The BSE mass is $M_\oplus-M_{\text{core}}=4.04\times10^{24}$ kg. By (11.1), heat is 8.0 TW (U), 8.5 TW (Th), 3.3 TW (K), total 19.7 TW, of which the crust holds 6.8 TW. The mantle then has 13.3 ppb U and 51 ppb Th at mean density 4430 kg m$^{-3}$, so $a_U=13.3\times10^{-9}\times4430\times7.41\times10^7=4.4\times10^3$ m$^{-3}$s$^{-1}$. (11.3) with $r_1=3480$ km, $r_2=6336$ km, $D=6371$ km gives $\Phi_U=0.549\,a_U\times2.70\times10^6$ m $=0.65\times10^6$ cm$^{-2}$s$^{-1}$, i.e. 8.3 TNU by (11.5); thorium adds 2.2 TNU. The crustal shell gives 22.8 + 6.8 = 29.6 TNU, for a total of 40 TNU, inside the Borexino range ($47^{+9}_{-8}$ TNU). The model gives 0.98 TNU of mantle signal per TW of mantle U+Th heat (Borexino's conversion: 0.86). Raising BSE heat to the full 46 TW surface heat flow, crust fixed, gives about 61 TNU (figure in the Computational lab). As in any potential-field problem, the crust near the detector dominates and limits what can be said about the mantle.

## Applications

- **Colliders.** The LHC (Run 3 at 13.6 TeV; high-luminosity upgrade planned for about 2030) measures Higgs couplings, $m_W$ and rare processes; proposed $e^+e^-$ Higgs factories would measure the Higgs width to about 1 % via $e^+e^-\to Zh$ recoil.
- **Neutrinos.** Reactors (Daya Bay, JUNO), long-baseline beams (T2K, NOvA; Hyper-Kamiokande and DUNE under construction), atmospheric (Super-Kamiokande, IceCube, KM3NeT), tritium endpoint (KATRIN), double-beta decay (KamLAND-Zen, LEGEND, nEXO, CUPID).
- **Geoscience.** Geoneutrino detectors (KamLAND, Borexino, SNO+, JUNO; proposed ocean-bottom detectors to see the mantle without continental crust) and neutrino tomography of the core (section 11). Reactor antineutrino monitoring is studied for nuclear safeguards.
- **Tabletop tests.** Electron and neutron EDMs, and atomic parity violation in caesium, which measures the nuclear weak charge $Q_W\approx Z(1-4\sin^2\theta_W)-N$ (dominated by neutrons).

## Computational lab

**`code/01_symmetry_breaking_and_electroweak.py`**: Higgs-potential Hessian (three Goldstone zero modes, $m_h^2=2\lambda v^2$), symbolic gauge-boson mass matrix, tree-level relations and $\Delta r$, exact anomaly cancellation, $Z$ and Higgs widths, and the CKM matrix and unitarity triangle from the PDG 2026 fit. Look for $\Gamma_Z$ within 0.5 % of measurement, $N_\nu=2.99$, $J=3.16\times10^{-5}$. Modify: add a Higgs triplet vacuum value and recompute $\rho$.

![Higgs potential and CKM unitarity triangle](figures/higgs_potential_and_ut.png)

**`code/02_neutrino_oscillations.py`**: PMNS from NuFIT 6.0; numerical evolution checked against (6.3) in vacuum and (6.8) in constant matter; PREM (checking $M_\oplus$ and $I/MR^2=0.3308$) and propagation by (6.9). Look for the mantle resonance near 6–7 GeV in the normal ordering only, the core structure below the dashed line ($\cos\theta_z=-0.84$), and the CP and ordering differences at 1300 km. Modify: change core $Y_e$ (problem 10).

![Vacuum and DUNE-like oscillation probabilities](figures/oscillation_vacuum.png)

![Earth oscillograms and PREM](figures/oscillogram_earth.png)

**`code/03_geoneutrinos.py`**: specific luminosities and heat, the shell formula (11.3) against direct integration, $\langle P_{ee}\rangle$, approximate detected spectra, and the simple Earth of Example 4. Look for the U spectrum reaching 3.27 MeV ($^{214}$Bi) while Th stops at 2.25 MeV, which is how experiments separate them. Modify: add oceanic crust and a continental fraction (problem 11).

![Geoneutrino spectra and signal versus heat](figures/geoneutrinos.png)

**`code/04_gauge_coupling_running.py`**: $b_i$ from field content, one-loop running (checked against numerical integration), unification tests in SM and MSSM, proton-lifetime estimates. Modify: vary $M_{\text{SUSY}}$ (problem 13).

![One-loop running of the gauge couplings](figures/gauge_coupling_running.png)

## Common pitfalls

- **"The Higgs gives particles their mass."** It gives the $W$, $Z$ and elementary fermions their masses. Most of the mass of ordinary matter is QCD binding energy, and neutrino masses may have a different origin.
- **"Goldstone bosons are eaten, so Goldstone's theorem fails."** The theorem concerns global symmetries. For gauge symmetries the would-be Goldstones are unphysical in unitary gauge and appear as longitudinal polarisations; in $R_\xi$ gauges they are present with gauge-dependent masses that cancel in physical amplitudes.
- **Mixing up chirality and helicity.** They coincide only for massless particles; $\pi^+\to e^+\nu$ is suppressed relative to $\mu^+\nu$ by $(m_e/m_\mu)^2$ because a massless lepton could not have the helicity angular momentum requires.
- **Using vacuum formulas for GeV neutrinos crossing the Earth.** There the matter term is comparable to $\Delta m^2_{31}/2E$, and oscillations measure only $\Delta m^2_{ij}$ and mixing, never absolute masses.
- **Using the wrong $\alpha$ or $\sin^2\theta_W$.** $\alpha(0)$, $\alpha(m_Z)$, on-shell $\sin^2\theta_W=0.2234$, $\overline{\text{MS}}$ $\hat s^2_Z=0.2312$ and $\sin^2\theta_{\text{eff}}=0.2315$ differ; mixing them in tree-level formulae costs about 1 %.
- **Reading geoneutrino flux as mantle heat.** The nearby crust dominates and must be modelled from geology; $^{40}$K, about a sixth of radiogenic heat, is invisible to inverse beta decay.

## Summary

| Equation | Meaning |
|---|---|
| $N_{\text{Goldstone}}=\dim G-\dim H$ (1.5) | one massless boson per broken generator (relativistic) |
| $m_A=\lvert q\rvert ev$, $m_h=\sqrt{2\lambda}v$ (2.2) | abelian Higgs mechanism |
| $\lambda_L=\sqrt{m_e/\mu_0n_se^2}$ (2.4) | London depth = inverse photon mass in a superconductor |
| $m_W=gv/2$, $m_Z=\sqrt{g^2+g'^2}v/2$ (3.5) | electroweak gauge-boson masses |
| $v=(\sqrt2G_F)^{-1/2}=246$ GeV (3.8) | electroweak scale from the muon lifetime |
| $m_f=y_fv/\sqrt2$ (4.2) | fermion masses from Yukawa couplings |
| $\sum Y^3=\sum Y=0$, etc. (4.3) | anomaly cancellation, generation by generation |
| $V=U^{u\dagger}_LU^d_L$ (5.1) | CKM matrix: no tree-level FCNC |
| $J=c_{12}s_{12}c_{23}s_{23}c_{13}^2s_{13}\sin\delta$ (5.4) | the measure of CP violation |
| $m_\nu\simeq m_D^2/M$ (6.1) | seesaw |
| $P=\sin^22\theta\sin^2(1.267\Delta m^2L/E)$ (6.5) | two-flavour vacuum oscillation |
| $V_{\text{CC}}=\sqrt2G_FN_e$ (6.6) | matter potential for $\nu_e$ |
| $\sin^22\theta_m=\sin^22\theta/[(\cos2\theta-A)^2+\sin^22\theta]$ (6.8) | MSW resonance |
| $\Gamma(h\to f\bar f)\propto N_cm_f^2$ (7.2) | Higgs couples in proportion to mass |
| $\Delta\rho_t=3G_Fm_t^2/8\sqrt2\pi^2$ (8.1) | non-decoupling of the top quark |
| $\alpha_i^{-1}(\mu)=\alpha_i^{-1}(m_Z)-(b_i/2\pi)\ln(\mu/m_Z)$ (10.1) | one-loop running; unification test |
| $\Phi=\langle P_{ee}\rangle\int a/4\pi r^2\,dV$ (11.2) | geoneutrino flux |
| $S=12.8\Phi_U+4.04\Phi_{Th}$ TNU (11.5) | flux to signal |

## Further reading

- M. E. Peskin and D. V. Schroeder, *An Introduction to Quantum Field Theory* (1995), chapters 11 (spontaneous symmetry breaking), 20 (the Higgs mechanism and the Glashow–Weinberg–Salam theory) and 21 (quantisation of spontaneously broken gauge theories).
- C. Quigg, *Gauge Theories of the Strong, Weak, and Electromagnetic Interactions*, 2nd edition (2013): the most physical account of electroweak theory and its tests.
- C. Giunti and C. W. Kim, *Fundamentals of Neutrino Physics and Astrophysics* (2007): oscillations in vacuum and matter in full.
- Particle Data Group, *Review of Particle Physics* (2026 edition, pdg.lbl.gov): reviews 10 (electroweak model), 11 (Higgs boson), 12 (CKM matrix) and 14 (neutrino mixing).
- I. Esteban, M. C. Gonzalez-Garcia, M. Maltoni, I. Martinez-Soler, J. P. Pinheiro and T. Schwetz, "NuFit-6.0: updated global analysis of three-flavor neutrino oscillations", *JHEP* **12**, 216 (2024), arXiv:2410.05380.
- L. Wolfenstein, "Neutrino oscillations in matter", *Phys. Rev. D* **17**, 2369 (1978); E. Kh. Akhmedov, "Parametric resonance of neutrino oscillations and passage of solar and atmospheric neutrinos through the Earth", *Nucl. Phys. B* **538**, 25 (1999), arXiv:hep-ph/9805272.
- G. Fiorentini, M. Lissia and F. Mantovani, "Geo-neutrinos and Earth's interior", *Phys. Rep.* **453**, 117 (2007), arXiv:0707.3203.
- Borexino Collaboration, "Comprehensive geoneutrino analysis with Borexino", *Phys. Rev. D* **101**, 012009 (2020), arXiv:1909.02257. KamLAND Collaboration, "Abundances of uranium and thorium elements in Earth estimated by geoneutrino spectroscopy", *Geophys. Res. Lett.* **49**, e2022GL099566 (2022), arXiv:2205.14934.
- A. Donini, S. Palomares-Ruiz and J. Salvado, "Neutrino tomography of Earth", *Nature Physics* **15**, 37 (2019), arXiv:1803.05901.
- S. Weinberg, "A model of leptons", *Phys. Rev. Lett.* **19**, 1264 (1967); P. W. Higgs, *Phys. Rev. Lett.* **13**, 508 (1964); F. Englert and R. Brout, *Phys. Rev. Lett.* **13**, 321 (1964).
- D. Buttazzo et al., "Investigating the near-criticality of the Higgs boson", *JHEP* **12**, 089 (2013), arXiv:1307.3536.
