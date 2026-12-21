# Module 23: Functional methods and non-abelian gauge theory

## Overview

Two threads meet in this module. The first is the path integral of [Module 12](../12-path-integrals/README.md) extended to fields: generating functionals, Feynman rules, Schwinger–Dyson equations, the effective action and Grassmann integration for fermions. Gauge theories need it, because the path integral handles redundant variables cleanly through the Faddeev–Popov procedure and BRST symmetry.

The second thread is physical: Yang–Mills theory and quantum chromodynamics (QCD). The QCD coupling decreases at short distances (asymptotic freedom) and grows at long ones, so perturbation theory fails near 1 GeV, below which QCD confines quarks, breaks chiral symmetry and generates almost all visible mass. The module ends with what perturbation theory cannot see: anomalies, instantons, the $\theta$ vacuum, the strong CP problem and the axion.

The unit system is natural units, $\hbar = c = 1$, with the conventions of [notation.md](../notation.md): metric $\operatorname{diag}(+,-,-,-)$, $D_\mu = \partial_\mu - igA^a_\mu T^a$ with $\operatorname{Tr}(T^aT^b) = \tfrac12\delta^{ab}$.

**Prerequisites.** [Module 12](../12-path-integrals/README.md) (path integrals, Euclidean time, instantons in quantum mechanics), [Module 20](../20-interacting-fields/README.md) (Feynman diagrams, LSZ), [Module 21](../21-qed/README.md) (abelian gauge invariance, QED loops), [Module 22](../22-renormalization-eft/README.md) (renormalisation group, running couplings). Modules 08 (Berry's phase) and 10 (Lie groups) are used in Section 4.

**Learning objectives.** After working through this module you will be able to:

- derive Feynman rules, Schwinger–Dyson equations and the one-loop effective action from $Z[J]$;
- evaluate Gaussian Grassmann integrals and explain the fermion-loop sign;
- carry out Faddeev–Popov gauge fixing and state what BRST symmetry guarantees;
- build Yang–Mills theory for any compact group and read it as connection and curvature;
- compute the one-loop running of $\alpha_s$, extract $\Lambda_{\text{QCD}}$, and compare with measurements from 1.8 GeV to 1.6 TeV;
- set up a lattice gauge theory, measure Wilson loops by Monte Carlo and tell an area law from a perimeter law;
- explain chiral symmetry breaking and why the pion is light;
- derive the axial anomaly and predict the $\pi^0\to\gamma\gamma$ width;
- explain the $\theta$ vacuum, the strong CP problem and the axion, with numbers.

## Bridge from wave physics

The generating functional $Z[J]$ is the response of a medium to an arbitrary source, nonlinearity included; its functional derivatives are the multi-point correlation functions, just as the response to a point force in a linear medium is the Green's function. The free theory gives the Feynman Green's function of [Module 19](../19-free-quantum-fields/README.md), with the $i\epsilon$ prescription coming from convergence of the integral rather than a boundary condition.

A gauge field has an analogue in ray theory. The polarisation of a shear wave is parallel-transported along a curved ray, and when the ray tangent traces a closed loop on the unit sphere the polarisation returns rotated by the enclosed solid angle (Rytov's rotation). That rotation is the holonomy of a connection; a non-abelian gauge field is a connection of this kind with an internal space ($\mathbb{C}^3$ for quark colour) in place of the transverse plane. Berry's phase ([Module 08](../08-time-dependent-dynamics/README.md)) is the quantum version.

The map fails in three places. Gauge redundancy has no elastic counterpart: S-wave polarisation is measurable, the gauge potential $A_\mu$ is not, and treating it as physical makes the path integral diverge. The nonlinearity of Yang–Mills theory is built into the gauge structure (gluons carry colour), not into a material. And low-energy QCD is strongly coupled, with no ray or Born approximation to fall back on; Monte Carlo sampling of a probability distribution over $10^9$ variables replaces them.

## 1. The path integral for fields and its generating functionals

### 1.1 From particles to fields

[Module 12](../12-path-integrals/README.md) wrote the propagator of a particle as $\int\mathcal{D}x\,e^{iS[x]}$. A scalar field $\phi(x)$ is a particle coordinate for every point of space, $q_{\mathbf x}(t)\to\phi(\mathbf x,t)$, so the time-ordered correlation functions become

$$
\langle\Omega\vert T\,\phi(x_1)\cdots\phi(x_n)\vert\Omega\rangle=
\frac{\int\mathcal{D}\phi\;\phi(x_1)\cdots\phi(x_n)\,e^{iS[\phi]}}{\int\mathcal{D}\phi\;e^{iS[\phi]}},
\qquad
S[\phi]=\int d^4x\left[\tfrac12\partial_\mu\phi\,\partial^\mu\phi-\tfrac12 m^2\phi^2-\tfrac{\lambda}{4!}\phi^4\right].
\tag{1.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\phi(x)$ | real scalar field at spacetime point $x=(t,\mathbf x)$ | mass dimension 1 |
| $\vert\Omega\rangle$ | interacting vacuum | dimensionless |
| $T$ | time ordering | |
| $\mathcal{D}\phi$ | integration over all field configurations, $\prod_x d\phi(x)$ on a grid | |
| $S[\phi]$ | action | dimensionless ($\hbar=1$) |
| $m$ | mass of the field quanta | mass dimension 1 |
| $\lambda$ | quartic coupling | dimensionless |

Time ordering comes automatically from time slicing, and the vacuum is projected out by taking time along $t(1-i\epsilon)$, as in Module 12. Rotating fully to $t=-i\tau$ gives the Euclidean weight $e^{-S_E}$, $S_E=\int d^4x_E\,[\tfrac12(\partial\phi)^2+\tfrac12m^2\phi^2+\tfrac{\lambda}{4!}\phi^4]$, which is positive and can be sampled by Monte Carlo (Section 7).

### 1.2 Generating functionals

Add a source $J(x)$ coupled linearly to the field and define

$$
Z[J]=\int\mathcal{D}\phi\;\exp\!\left(iS[\phi]+i\!\int d^4x\,J(x)\phi(x)\right)\equiv e^{iW[J]} .
\tag{1.2}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $J(x)$ | external source | mass dimension 3 |
| $Z[J]$ | generating functional of all correlation functions | dimensionless |
| $W[J]$ | generating functional of connected correlation functions | dimensionless |

Each functional derivative $-i\,\delta/\delta J(x)$ brings down one factor of $\phi(x)$, so

$$
\langle T\phi(x_1)\cdots\phi(x_n)\rangle=\frac{1}{Z[0]}\left(-i\frac{\delta}{\delta J(x_1)}\right)\cdots\left(-i\frac{\delta}{\delta J(x_n)}\right)Z[J]\Big\vert_{J=0}.
\tag{1.3}
$$

Derivatives of $W$ give the connected correlators: $Z$ and $W$ are the moment- and cumulant-generating functionals of probability theory.

For the free theory ($\lambda=0$) the integral is Gaussian. Write $S_0=-\tfrac12\int\phi(\partial^2+m^2-i\epsilon)\phi$ after integrating by parts, and complete the square by shifting $\phi\to\phi+\phi_J$ with $(\partial^2+m^2-i\epsilon)\phi_J=J$. The shift has unit Jacobian and leaves

$$
Z_0[J]=Z_0[0]\,\exp\!\left[-\frac12\int d^4x\,d^4y\;J(x)\,D_F(x-y)\,J(y)\right],
\qquad
D_F(x-y)=\int\frac{d^4k}{(2\pi)^4}\,\frac{i\,e^{-ik\cdot(x-y)}}{k^2-m^2+i\epsilon}.
\tag{1.4}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $D_F(x-y)$ | Feynman propagator, $=\langle 0\vert T\phi(x)\phi(y)\vert 0\rangle$ | mass dimension 2 |
| $k$ | four-momentum integration variable | mass dimension 1 |
| $\epsilon$ | positive infinitesimal | mass dimension 2 |

Differentiating twice gives $\langle T\phi(x)\phi(y)\rangle_0=D_F(x-y)$; the $+i\epsilon$ comes from the convergence factor that projects onto the vacuum, not from a radiation condition. $W_0=\tfrac i2JD_FJ$ is the self-energy of the source mediated by the field, as $\tfrac12\int f\,G\,f$ is the energy of a load on an elastic body.

### 1.3 The effective action

$W[J]$ is a functional of the source, which is not physical. A Legendre transform trades it for a functional of the field expectation value $\phi_c(x)=\delta W/\delta J(x)=\langle\phi(x)\rangle_J$:

$$
\Gamma[\phi_c]=W[J]-\int d^4x\,J(x)\,\phi_c(x),
\qquad
\frac{\delta\Gamma}{\delta\phi_c(x)}=-J(x).
\tag{1.5}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\phi_c(x)$ | classical field: the expectation value of $\phi$ in the presence of $J$ | mass dimension 1 |
| $\Gamma[\phi_c]$ | effective action, generating functional of one-particle-irreducible (1PI) vertices | dimensionless |

Without sources the true vacuum extremises $\Gamma$, not $S$; for constant $\phi_c$, $\Gamma=-(\text{volume})\times V_{\text{eff}}(\phi_c)$, the effective potential that decides spontaneous symmetry breaking (Module 24). The $n$-th derivative of $\Gamma$ is the sum of 1PI diagrams with $n$ amputated legs; the second is the inverse full propagator, which is Dyson's equation of [Module 20](../20-interacting-fields/README.md).

The loop expansion is an expansion in $\hbar$: with $e^{iS/\hbar}$, a diagram with $V$ vertices and $I$ internal lines carries $\hbar^{I-V}=\hbar^{L-1}$, $L$ being the number of loops. At leading order $\Gamma=S$ (tree level); at next order, expand $S$ to second order about $\phi_c$ and do the Gaussian integral. In Euclidean signature ($Z_E=\int\mathcal D\phi\,e^{-S_E+\int J\phi}=e^{W_E}$, $\Gamma_E=\int J\phi_c-W_E$),

$$
\Gamma_E[\phi_c]=S_E[\phi_c]+\frac{\hbar}{2}\operatorname{Tr}\ln\!\left(\frac{\delta^2S_E}{\delta\phi\,\delta\phi}\Big\vert_{\phi_c}\right)+O(\hbar^2).
\tag{1.6}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\Gamma_E$, $S_E$, $W_E$ | Euclidean effective action, action and connected generating functional | dimensionless |
| $\operatorname{Tr}\ln$ | functional trace of the logarithm of an operator, $=\ln\det$ | dimensionless |
| $\delta^2S_E/\delta\phi\delta\phi$ | fluctuation operator, $-\partial^2+m^2+\tfrac{\lambda}{2}\phi_c^2$ for (1.1) | mass dimension 2 (as a differential operator) |

The one-loop term is the zero-point energy of small oscillations about $\phi_c$, the field version of the Gaussian prefactor of the semiclassical propagator in Module 12; for constant $\phi_c$ in $\phi^4$ theory it gives the Coleman–Weinberg potential. Script 01 computes $\Gamma$ exactly for a one-variable "field theory" and finds that (1.6) cuts the error of the tree-level action by a factor of about nine.

## 2. Feynman rules and Schwinger–Dyson equations

### 2.1 Feynman rules from the path integral

With interactions, pull the interaction out of the integral by replacing each field in it with a source derivative:

$$
Z[J]=\exp\!\left[-\frac{i\lambda}{4!}\int d^4z\left(-i\frac{\delta}{\delta J(z)}\right)^{4}\right]Z_0[J].
\tag{2.1}
$$

Acting on the Gaussian (1.4), each pair of derivatives closes a propagator, generating every Wick contraction. The Feynman rules of Module 20 follow with no operator ordering: $D_F$ per line, $-i\lambda$ per vertex, momentum conservation at vertices, $\int d^4k/(2\pi)^4$ per loop, and a symmetry factor. These are easiest to check in zero dimensions (one variable, propagator 1): $\int\frac{d\phi}{\sqrt{2\pi}}e^{-\phi^2/2-\lambda\phi^4/4!}=\sum_k\frac{1}{k!}(-\tfrac{\lambda}{24})^k(4k-1)!!$, whose $O(\lambda)$ term $-\tfrac18$ is the figure-eight diagram with symmetry factor 8. The series is asymptotic ([Module 07](../07-approximation-methods/README.md); script 01): its coefficients grow like $k!$ because the integral diverges for $\lambda<0$.

### 2.2 Schwinger–Dyson equations

A functional integral of a total derivative vanishes. For any functional $F[\phi]$,

$$
0=\int\mathcal{D}\phi\,\frac{\delta}{\delta\phi(x)}\Big(F[\phi]\,e^{iS[\phi]}\Big)
\quad\Longrightarrow\quad
\left\langle \frac{\delta F}{\delta\phi(x)}\right\rangle=-i\left\langle F\,\frac{\delta S}{\delta\phi(x)}\right\rangle .
\tag{2.2}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $F[\phi]$ | any functional of the field, e.g. a product of fields | varies |
| $\delta S/\delta\phi(x)$ | classical equation of motion, $-(\partial^2+m^2)\phi-\tfrac{\lambda}{6}\phi^3$ for (1.1) | mass dimension 3 |

With $F=\phi(y)$ this reads

$$
(\partial_x^2+m^2)\,\langle T\phi(x)\phi(y)\rangle+\frac{\lambda}{6}\langle T\phi^3(x)\phi(y)\rangle=-i\,\delta^4(x-y).
\tag{2.3}
$$

The field equation holds inside correlators up to a contact term. At $\lambda=0$, (2.3) defines the Green's function; for $\lambda\neq0$ it ties the two-point function to the four-point function, and so on: an infinite hierarchy like the BBGKY hierarchy of kinetic theory. Its truncations underlie non-perturbative functional methods, and expanding it in $\lambda$ regenerates perturbation theory. In zero dimensions, Euclidean, with $S=\tfrac12\phi^2+\tfrac{\lambda}{24}\phi^4$ and $F=\phi^n$,

$$
n\,\langle\phi^{n-1}\rangle=\langle\phi^{n+1}\rangle+\frac{\lambda}{6}\langle\phi^{n+3}\rangle,
\tag{2.4}
$$

which script 01 verifies by quadrature and solves perturbatively to give $\langle\phi^2\rangle=1-\tfrac{\lambda}{2}+\tfrac{2}{3}\lambda^2+O(\lambda^3)$.

Applied to a symmetry transformation, the same argument gives the Ward–Takahashi identities. If the measure is not invariant, the Noether current is not conserved even though the action is: the anomaly of Section 9.

## 3. Fermions and Grassmann integration

### 3.1 Grassmann variables

Fermion fields anticommute, so a path integral over them needs anticommuting numbers. Grassmann generators $\theta_1,\dots,\theta_N$ satisfy $\theta_i\theta_j=-\theta_j\theta_i$, so $\theta_i^2=0$ and every function is a polynomial of finite degree: $f(\theta)=a+b\,\theta$ for one generator. The integral (Berezin's) is defined by translation invariance, $\int d\theta\,f(\theta+\eta)=\int d\theta\,f(\theta)$, which forces

$$
\int d\theta\;1=0,\qquad \int d\theta\;\theta=1,
\qquad
\int d\bar\theta\,d\theta\;\theta\,\bar\theta=1 .
\tag{3.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\theta$, $\bar\theta$ | independent Grassmann generators (for a complex fermion, $\bar\theta$ plays the role of the conjugate) | dimensionless here |
| $d\theta$ | Grassmann differential, itself anticommuting | |

Integration is the same operation as differentiation. Under a rescaling $\theta\to\theta'=a\theta$ the measure must satisfy $\int d\theta'\,\theta'=1$, so $d\theta'=a^{-1}d\theta$: the Jacobian of a Grassmann change of variables is the inverse of the bosonic one. That single fact produces the anomaly in Section 9.

### 3.2 Gaussian integrals

For one pair, $e^{-\bar\theta a\theta}=1-\bar\theta a\theta$ and (3.1) gives $\int d\bar\theta\,d\theta\,e^{-\bar\theta a\theta}=a$. For $n$ pairs and an $n\times n$ matrix $A$, expanding the exponential, only the term containing each generator exactly once survives, and reordering it produces the sign of each permutation:

$$
\int\prod_{i=1}^n d\bar\theta_i\,d\theta_i\;e^{-\bar\theta_i A_{ij}\theta_j}=\det A,
\tag{3.2}
$$

$$
\int\prod_{i=1}^n d\bar\theta_i\,d\theta_i\;\theta_k\bar\theta_l\;e^{-\bar\theta_i A_{ij}\theta_j}=\det A\,(A^{-1})_{kl}.
\tag{3.3}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $A$, $A_{ij}$ | any complex $n\times n$ matrix (no positivity needed) | dimensionless |
| $\det A$, $A^{-1}$ | determinant and inverse | dimensionless |

The bosonic analogue, $\int\prod_i\frac{d^2z_i}{\pi}e^{-z^\dagger Az}=(\det A)^{-1}$, needs the Hermitian part of $A$ positive. Both give $A^{-1}$ as the two-point function, but fermions give $\det^{+1}$ and bosons $\det^{-1}$. Script 01 builds a Grassmann algebra on the computer, checks (3.2) and (3.3) against `numpy.linalg` for $n\le5$, checks the Pfaffian version for real generators, and verifies that a fermionic and a bosonic Gaussian with the same matrix multiply to 1.

### 3.3 The Dirac field

For the free Dirac field, $\psi(x)$ and $\bar\psi(x)$ are independent Grassmann-valued fields and

$$
Z[\eta,\bar\eta]=\int\mathcal{D}\bar\psi\,\mathcal{D}\psi\;
\exp\!\left(i\!\int d^4x\,[\bar\psi(i\not{\partial}-m)\psi+\bar\eta\psi+\bar\psi\eta]\right)
=\det(i\not\partial-m)\,\exp\!\left(-\int d^4x\,d^4y\,\bar\eta(x)S_F(x-y)\eta(y)\right),
\tag{3.4}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\psi$, $\bar\psi$ | Dirac field and its conjugate, Grassmann-valued | mass dimension 3/2 |
| $\eta$, $\bar\eta$ | Grassmann sources | mass dimension 5/2 |
| $S_F(x-y)$ | Feynman propagator of the Dirac field, $\int\frac{d^4p}{(2\pi)^4}\frac{i(\not p+m)}{p^2-m^2+i\epsilon}e^{-ip\cdot(x-y)}$ | mass dimension 3 |

so $\langle T\psi(x)\bar\psi(y)\rangle=S_F(x-y)$. Integrating out a fermion in a background $A_\mu$ gives $\det(i\not D-m)=\exp\operatorname{Tr}\ln(i\not D-m)$ where a scalar gives $\det^{-1}$; the power $+1$ is the minus sign of closed fermion loops. Lattice QCD uses exactly this: quarks are integrated out, leaving $\det(\not D+m)$ as a weight on the gauge fields (Section 7).

## 4. Yang–Mills theory

### 4.1 Lie algebras in one paragraph

A compact Lie group $G$ (here $SU(N)$, the $N\times N$ unitary matrices of unit determinant) is generated by Hermitian matrices $T^a$, $a=1,\dots,N^2-1$, with

$$
[T^a,T^b]=if^{abc}T^c,\qquad \operatorname{Tr}(T^aT^b)=\tfrac12\delta^{ab},\qquad
\sum_a T^aT^a=C_F\,\mathbb 1,\quad C_F=\frac{N^2-1}{2N},\qquad f^{acd}f^{bcd}=C_A\delta^{ab},\quad C_A=N .
\tag{4.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $T^a$ | generators in the representation at hand; $\lambda^a/2$ (Gell-Mann matrices) for quarks in $SU(3)$ | dimensionless |
| $f^{abc}$ | structure constants, totally antisymmetric | dimensionless |
| $C_F$, $C_A$ | quadratic Casimirs of the fundamental and adjoint representations; $4/3$ and $3$ for $SU(3)$ | dimensionless |

Quarks transform in the fundamental representation on $\mathbb C^N$ (colour); gluons in the adjoint, $(T^a_{\text{adj}})_{bc}=-if^{abc}$, so there are eight. The index $T(R)$, defined by $\operatorname{Tr}_R(T^aT^b)=T(R)\delta^{ab}$, is $\tfrac12$ for the fundamental and $N$ for the adjoint. For $SU(2)$ ([Module 10](../10-symmetries/README.md)) $f^{abc}=\epsilon^{abc}$ and the Casimirs are $j(j+1)$.

### 4.2 Local symmetry and the covariant derivative

Demand invariance under $\psi(x)\to U(x)\psi(x)$ with $U(x)\in SU(N)$ varying from point to point. $\partial_\mu\psi$ compares colour frames rotated differently at neighbouring points and so is not covariant; a connection $A_\mu=A_\mu^aT^a$ repairs this:

$$
D_\mu=\partial_\mu-igA_\mu^aT^a,
\qquad
A_\mu\to U A_\mu U^{-1}-\frac{i}{g}\,(\partial_\mu U)\,U^{-1}
\quad\Longrightarrow\quad D_\mu\psi\to U\,D_\mu\psi .
\tag{4.2}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $A^a_\mu(x)$ | gauge field (gluon field for $SU(3)$) | mass dimension 1 |
| $g$ | gauge coupling; $\alpha_s=g^2/4\pi$ for QCD | dimensionless in 4D |
| $U(x)$ | local gauge transformation, $SU(N)$-valued | dimensionless |
| $D_\mu$ | covariant derivative | mass dimension 1 |

The check is one line: $D'_\mu(U\psi)=(\partial_\mu U)\psi+U\partial_\mu\psi-igUA_\mu\psi-(\partial_\mu U)\psi=UD_\mu\psi$. For an infinitesimal transformation $U=1+i\alpha^aT^a$,

$$
\delta A^a_\mu=\frac1g\,\partial_\mu\alpha^a+f^{abc}A^b_\mu\alpha^c=\frac1g\,(D_\mu\alpha)^a,
\qquad (D_\mu)^{ab}=\delta^{ab}\partial_\mu+gf^{acb}A^c_\mu ,
\tag{4.3}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\alpha^a(x)$ | infinitesimal gauge parameters | dimensionless |
| $(D_\mu)^{ab}$ | covariant derivative in the adjoint representation | mass dimension 1 |

The first term is the abelian gauge transformation of [Module 21](../21-qed/README.md); the second rotates the gluon field itself, because gluons carry colour. With $N=1$, $T=1$ and $g\to -eQ$ this reduces to the QED covariant derivative of notation.md.

### 4.3 Field strength and the Yang–Mills Lagrangian

The commutator of two covariant derivatives contains no derivative of $\psi$; it is a matrix multiplying $\psi$ and therefore transforms covariantly:

$$
F_{\mu\nu}\equiv\frac{i}{g}[D_\mu,D_\nu]=\partial_\mu A_\nu-\partial_\nu A_\mu-ig[A_\mu,A_\nu],
\qquad
F^a_{\mu\nu}=\partial_\mu A^a_\nu-\partial_\nu A^a_\mu+gf^{abc}A^b_\mu A^c_\nu,
\qquad F_{\mu\nu}\to UF_{\mu\nu}U^{-1}.
\tag{4.4}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $F_{\mu\nu}=F^a_{\mu\nu}T^a$ | field strength; its chromo-electric and chromo-magnetic components are defined as in electromagnetism | mass dimension 2 |

The lowest-dimension gauge-invariant, Lorentz-invariant, renormalisable Lagrangian for quarks and gluons is

$$
\mathcal L_{\text{QCD}}=-\frac14F^a_{\mu\nu}F^{a\,\mu\nu}+\sum_{f}\bar\psi_f\,(i\not D-m_f)\,\psi_f+\theta\,\frac{g^2}{32\pi^2}F^a_{\mu\nu}\tilde F^{a\,\mu\nu},
\qquad \tilde F^{a\,\mu\nu}=\tfrac12\epsilon^{\mu\nu\rho\sigma}F^a_{\rho\sigma}.
\tag{4.5}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\psi_f$ | quark field of flavour $f\in\{u,d,s,c,b,t\}$, a colour triplet of Dirac spinors | mass dimension 3/2 |
| $m_f$ | quark mass (scheme dependent; $\overline{\text{MS}}$ at 2 GeV for light quarks) | mass dimension 1 |
| $\theta$ | vacuum angle, dimensionless and periodic with period $2\pi$ (Section 10) | dimensionless |
| $\tilde F^{a\,\mu\nu}$ | dual field strength; $\epsilon^{0123}=-1$ as in Peskin and Schroeder | mass dimension 2 |

Expanding $-\tfrac14F^aF^a$ gives the gluon kinetic term, a three-gluon vertex of order $g$ and a four-gluon vertex of order $g^2$: gluons are their own source, and $D^\mu F^a_{\mu\nu}=-gj^a_\nu$ is nonlinear even without quarks. Gauge invariance forbids a gluon mass and fixes all couplings to one constant $g$. The $\theta$ term is a total derivative, invisible in perturbation theory; Sections 9 and 10 show why it matters.

### 4.4 The geometric picture

This is the geometry of a fibre bundle: a copy of colour space sits above each spacetime point, and $A_\mu$ is a connection defining parallel transport between them. Along a path $\mathcal C$ from $y$ to $x$ the transporter is the Wilson line

$$
W_{\mathcal C}(x,y)=\mathcal P\exp\!\left(ig\int_{\mathcal C}dz^\mu\,A_\mu(z)\right),
\qquad W_{\mathcal C}(x,y)\to U(x)\,W_{\mathcal C}(x,y)\,U^{-1}(y),
\tag{4.6}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\mathcal P$ | path ordering: matrices at later points along $\mathcal C$ stand to the left | |
| $W_{\mathcal C}(x,y)$ | parallel transporter (Wilson line) from $y$ to $x$ along $\mathcal C$ | dimensionless, $SU(N)$-valued |

so $\bar\psi(x)W_{\mathcal C}(x,y)\psi(y)$ is gauge invariant. For a closed loop, $\operatorname{Tr}W_{\mathcal C}$ is gauge invariant (the holonomy). For an infinitesimal loop of area $\delta\sigma^{\mu\nu}$, $W\approx1+igF_{\mu\nu}\delta\sigma^{\mu\nu}$: the field strength is the curvature, just as the Riemann tensor measures the failure of a transported vector to return to itself. Only holonomies are observable.

Berry's phase ([Module 08](../08-time-dependent-dynamics/README.md)) is the same mathematics in parameter space: the Berry connection $\mathcal A_n=i\langle n\vert\nabla_{\mathbf R}n\rangle$ transforms as a $U(1)$ gauge field under $\lvert n\rangle\to e^{i\chi(\mathbf R)}\lvert n\rangle$, the Berry phase is its holonomy and the Berry curvature its field strength. For $k$ degenerate levels the Wilczek–Zee connection is $U(k)$-valued and non-abelian, as in (4.4). The difference is dynamical: Berry's connection is induced by a Hamiltonian, Yang–Mills' has its own action. Chern numbers ([Module 26](../26-topological-phases/README.md)) are two-dimensional relatives of the instanton number of Section 10.

## 5. Quantising gauge fields: Faddeev–Popov, ghosts and BRST

### 5.1 The problem

The integral $\int\mathcal DA\,e^{iS[A]}$ runs along gauge orbits on which $S$ is constant, producing the infinite volume of the gauge group, and the quadratic form $k^2\eta^{\mu\nu}-k^\mu k^\nu$ annihilates pure-gauge modes $\tilde A_\nu\propto k_\nu$, so there is no propagator until the redundancy is removed.

### 5.2 The Faddeev–Popov procedure

Choose a gauge condition $G^a[A]=0$ that each orbit crosses once, for example $G^a=\partial^\mu A^a_\mu-\omega^a(x)$. Write $A^\alpha$ for the gauge transform of $A$ by parameters $\alpha$, and insert the identity

$$
1=\Delta_{\text{FP}}[A]\int\mathcal D\alpha\;\delta\!\left(G[A^\alpha]\right),
\qquad
\Delta_{\text{FP}}[A]=\det\!\left(\frac{\delta G^a[A^\alpha(x)]}{\delta\alpha^b(y)}\right)
=\det\!\left(\frac1g\,\partial^\mu D_\mu^{ab}\,\delta^4(x-y)\right),
\tag{5.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $G^a[A]$ | gauge-fixing functional | mass dimension 2 |
| $\omega^a(x)$ | arbitrary function in the gauge condition | mass dimension 2 |
| $\Delta_{\text{FP}}[A]$ | Faddeev–Popov determinant, the Jacobian from $\alpha$ to $G$ | |

the functional version of $1=\lvert g'(x_0)\rvert\int dx\,\delta(g(x))$; the second form uses (4.3). $S$, $\mathcal DA$ and $\Delta_{\text{FP}}$ are gauge invariant, so changing variables $A^\alpha\to A$ removes the $\alpha$ dependence and $\int\mathcal D\alpha$ factors out. Averaging over $\omega$ with weight $\exp(-\tfrac{i}{2\xi}\int\omega^a\omega^a)$ gives

$$
Z=\int\mathcal DA\;\Delta_{\text{FP}}[A]\;\exp\!\left(i\!\int d^4x\left[-\tfrac14F^a_{\mu\nu}F^{a\mu\nu}-\frac{1}{2\xi}(\partial^\mu A^a_\mu)^2\right]\right).
\tag{5.2}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\xi$ | gauge parameter; physical results do not depend on it ($\xi=1$ is Feynman gauge, $\xi\to0$ Landau gauge) | dimensionless |

The gluon propagator is now $\dfrac{-i\delta^{ab}}{k^2+i\epsilon}\left[\eta^{\mu\nu}-(1-\xi)\dfrac{k^\mu k^\nu}{k^2}\right]$.

### 5.3 Ghosts

In QED $\partial^\mu D_\mu=\partial^2$ does not involve the field, so $\Delta_{\text{FP}}$ is a constant and can be dropped. In a non-abelian theory it depends on $A$ and must be kept. Equation (3.2) represents a determinant as a Grassmann integral, so introduce anticommuting scalar fields $c^a$, $\bar c^a$ in the adjoint representation:

$$
\Delta_{\text{FP}}[A]\propto\int\mathcal D\bar c\,\mathcal Dc\;\exp\!\left(i\!\int d^4x\;\bar c^a\left(-\partial^\mu D^{ab}_\mu\right)c^b\right),
\qquad
\mathcal L_{\text{ghost}}=-\bar c^a\partial^2c^a-gf^{abc}\,\bar c^a\,\partial^\mu\!\left(A^b_\mu c^c\right).
\tag{5.3}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $c^a$, $\bar c^a$ | Faddeev–Popov ghost and antighost: scalar, anticommuting, adjoint | mass dimension 1 |

Ghosts are spin-zero fields with Fermi statistics, so they never appear as external states. They have propagator $i\delta^{ab}/(k^2+i\epsilon)$, one ghost–gluon vertex and the fermion-loop minus sign. They cancel unphysical polarisations: a covariant-gauge gluon loop carries four, and the complex Grassmann scalar ($c$, $\bar c$) counts as $-2$, leaving 2. Script 01 shows the mechanism in miniature ($\det^{-1}\times\det^{+1}=1$). Without ghosts the gluon self-energy would contain cross sections for unphysical gluons, violating unitarity.

### 5.4 BRST symmetry

Gauge fixing breaks gauge invariance, but a global fermionic symmetry survives. Introduce an auxiliary field $B^a$ (the Nakanishi–Lautrup field), so the gauge-fixing term is $B^a\partial^\mu A^a_\mu+\tfrac{\xi}{2}B^aB^a$, which reproduces (5.2) when $B$ is integrated out. Define the transformation $s$ by

$$
sA^a_\mu=(D_\mu c)^a,\quad s\psi=igc^aT^a\psi,\quad sc^a=-\frac g2f^{abc}c^bc^c,\quad s\bar c^a=B^a,\quad sB^a=0 .
\tag{5.4}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $s$ | BRST variation (Becchi, Rouet, Stora; Tyutin), a Grassmann-odd operation | raises mass dimension by 1 |
| $B^a$ | Nakanishi–Lautrup auxiliary field | mass dimension 2 |

On $A$ and $\psi$, $s$ is a gauge transformation with parameter $g\,c^a$, so it leaves the gauge-invariant part of $\mathcal L$ alone. The rule for $sc$ is chosen so that $s^2=0$ on every field (the check on $A$ uses the Jacobi identity). The gauge-fixing and ghost terms together are BRST-exact:

$$
\mathcal L_{\text{gf}}+\mathcal L_{\text{ghost}}=s\Big[\bar c^a\big(\partial^\mu A^a_\mu+\tfrac{\xi}{2}B^a\big)\Big]
=B^a\partial^\mu A^a_\mu+\tfrac\xi2B^aB^a-\bar c^a\partial^\mu(D_\mu c)^a ,
\tag{5.5}
$$

invariant because $s^2=0$. Consequences: (i) changing the gauge condition changes $\mathcal L$ by an $s$-exact term with vanishing physical matrix elements, so amplitudes do not depend on $\xi$ or on the gauge; (ii) the Noether charge satisfies $Q_B^2=0$, and physical states form the cohomology $\ker Q_B/\operatorname{im}Q_B$, from which timelike and longitudinal gluons and ghosts drop out in "quartets" (Kugo and Ojima); (iii) BRST invariance constrains counterterms and underlies the proof that Yang–Mills theory is renormalisable ('t Hooft 1971).

Gribov (1978) showed that $\partial^\mu A_\mu=0$ meets large-field gauge orbits more than once, so Faddeev–Popov is exact only in perturbation theory. The lattice avoids the issue: the gauge-group volume is finite and gauge-invariant observables need no gauge fixing.

## 6. QCD and asymptotic freedom

### 6.1 Quarks, gluons and colour

QCD is (4.5) with $G=SU(3)$ and six quark flavours, with $\overline{\text{MS}}$ masses $m_u\approx2.2$, $m_d\approx4.7$ and $m_s\approx93$ MeV at 2 GeV, $m_c(m_c)\approx1.27$ GeV, $m_b(m_b)\approx4.18$ GeV, and $m_t\approx173$ GeV. Hadrons are colour singlets. Three facts fix $N_c=3$: the $\Delta^{++}$ ($uuu$, spin $\tfrac32$, symmetric in space, spin and flavour) needs an antisymmetric three-valued label; the ratio $R$ counts colours (Worked example 2); and $\Gamma(\pi^0\to\gamma\gamma)\propto N_c^2$ (Worked example 3).

### 6.2 Why the coupling runs the "wrong" way

In QED, virtual pairs screen charge: $\alpha(Q^2)=\alpha/[1-\tfrac{\alpha}{3\pi}\ln(Q^2/m_e^2)]$ ([Module 22](../22-renormalization-eft/README.md)). In a Lorentz-invariant vacuum $\epsilon\mu=1$, so a screening (dielectric) vacuum is diamagnetic and a paramagnetic vacuum antiscreens; the sign of the running follows from the magnetic response, which is easier to compute. In a constant colour-magnetic field $B$ along one colour direction, a charged mode of spin projection $S_z$ and gyromagnetic ratio 2 (true for Dirac and Yang–Mills fields) has Landau levels

$$
E^2=k_z^2+(2n+1)\,gB-2gB\,S_z,\qquad n=0,1,2,\dots
\tag{6.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $B$ | background colour-magnetic field (one colour component) | mass dimension 2 |
| $S_z$ | spin projection on the field direction | dimensionless |
| $k_z$ | momentum along the field | mass dimension 1 |
| $n$ | Landau-level index; degeneracy $gB/2\pi$ per unit transverse area | dimensionless |

and contributes $\pm\tfrac12E$ (bosons $+$, fermions $-$) to the vacuum energy. To second order in $B$ the spin term shifts each mode by $-(gBS_z)^2/2E^3$; summed over modes between $\sqrt{gB}$ and the cutoff $\Lambda_{\text{UV}}$ this gives an energy $\propto-S_z^2(gB)^2\ln(\Lambda_{\text{UV}}^2/gB)$ for bosons (Pauli paramagnetism). Orbital motion gives Landau diamagnetism with relative weight $-\tfrac13$. The result is

$$
u(B)=\frac{B^2}{2}\left[1-\frac{b_0\,g^2}{16\pi^2}\ln\frac{\Lambda_{\text{UV}}^2}{gB}\right],
\qquad
b_0=\sum_{\text{charged modes}}(-1)^{2S}\Big[(2S_z)^2-\tfrac13\Big]\,T(R),
\tag{6.2}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $u(B)$ | vacuum energy density in the background field | mass dimension 4 |
| $\Lambda_{\text{UV}}$ | ultraviolet cutoff | mass dimension 1 |
| $b_0$ | one-loop beta-function coefficient | dimensionless |
| $S$, $T(R)$ | spin and representation index of each field; the sum counts one term per pair of helicity states $\pm S_z$ | dimensionless |

(Nielsen 1981; Peskin and Schroeder §16.6 do the covariant background-field calculation.) The bracket defines $1/g^2(\mu)=1/g^2(\Lambda_{\text{UV}})-\tfrac{b_0}{16\pi^2}\ln(\Lambda_{\text{UV}}^2/\mu^2)$ at $\mu^2\sim gB$, which decreases at large $\mu$ if $b_0>0$. Gluons give $(4-\tfrac13)\times3=11$. Each quark flavour, two Weyl fermions with $T=\tfrac12$, gives $2\times(-1)(1-\tfrac13)\times\tfrac12=-\tfrac23$. So $b_0=11-\tfrac23n_f$, while a unit-charge Dirac fermion in QED gives $-\tfrac43$ (screening). The gluon's spin magnetic moment (the 12 in $12-1$) makes QCD asymptotically free; script 02 checks this bookkeeping.

### 6.3 The renormalisation-group equation and its solution

With $a=\alpha_s/4\pi$ and the $\overline{\text{MS}}$ scheme,

$$
\frac{da}{d\ln\mu^2}=-\left(b_0a^2+b_1a^3+b_2a^4+b_3a^5+\dots\right),
\tag{6.3}
$$

$$
b_0=\frac{11}{3}C_A-\frac43T_Fn_f=11-\frac23n_f,
\qquad
b_1=\frac{34}{3}C_A^2-4C_FT_Fn_f-\frac{20}{3}C_AT_Fn_f=102-\frac{38}{3}n_f ,
\tag{6.4}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\mu$ | renormalisation scale | GeV |
| $a$ | $\alpha_s(\mu)/4\pi$ | dimensionless |
| $n_f$ | number of quark flavours lighter than $\mu$ | dimensionless |
| $T_F$ | $=\tfrac12$, index of the fundamental representation | dimensionless |
| $b_2$, $b_3$ | three- and four-loop coefficients; scheme dependent ($b_2=\tfrac{2857}{2}-\tfrac{5033}{18}n_f+\tfrac{325}{54}n_f^2$ in $\overline{\text{MS}}$) | dimensionless |

$b_0$ and $b_1$ are scheme independent; $b_3$ is from van Ritbergen, Vermaseren and Larin (1997), and five loops are known. Asymptotic freedom needs $n_f\le16$. At one loop,

$$
\alpha_s(\mu)=\frac{\alpha_s(\mu_0)}{1+\dfrac{b_0\,\alpha_s(\mu_0)}{4\pi}\ln\dfrac{\mu^2}{\mu_0^2}}=\frac{4\pi}{b_0\ln(\mu^2/\Lambda^2)} .
\tag{6.5}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\mu_0$ | reference scale, usually $M_Z=91.188$ GeV | GeV |
| $\Lambda$ | QCD scale, the scale at which the one-loop coupling diverges; $\Lambda=\mu\exp[-2\pi/(b_0\alpha_s(\mu))]$ at one loop | GeV |

$1/\alpha_s$ is linear in $\ln\mu$ with slope $b_0/2\pi$ (Computational lab). A theory with no dimensionful parameter has produced a mass scale $\Lambda$: dimensional transmutation. Every hadron mass in the chiral limit is a pure number times $\Lambda$. Being exponential in $1/\alpha_s$, $\Lambda$ is poorly determined: the 0.76% uncertainty of $\alpha_s(M_Z)=0.1180\pm0.0009$ (Particle Data Group 2024) becomes 5% on $\Lambda^{(5)}_{\overline{\text{MS}}}=209$ MeV (script 02). At each heavy-quark mass $n_f$ changes and $\alpha_s$ is matched (continuous at one loop at $\mu=m_q(m_q)$), giving $\Lambda^{(4)}=290$ MeV and $\Lambda^{(3)}=333$ MeV.

Hadronic $\tau$ decays give $\alpha_s(m_\tau)$ between 0.31 and 0.34, depending on how the series is resummed; four-loop running from $M_Z$ gives $0.320\pm0.007$. CMS extracted $\alpha_s(Q)$ from inclusive jets at five scales from 103 GeV to 1.6 TeV (Phys. Lett. B 868 (2025) 139651); evolved from the world average, the prediction agrees with all five within $0.4\sigma$. Between $m_\tau$ and 1.6 TeV, $\alpha_s$ falls by a factor 3.9.

## 7. Confinement and lattice gauge theory

### 7.1 Wilson loops and the static potential

Consider a rectangular Wilson loop, $R$ in a spatial direction and $T$ in Euclidean time. Read along the time direction, it creates a static quark and antiquark a distance $R$ apart, lets them propagate for time $T$ and annihilates them. Inserting a complete set of states of the gauge field in the presence of the static pair,

$$
\langle W(R,T)\rangle=\Big\langle\tfrac1N\operatorname{Tr}\,\mathcal P e^{ig\oint A}\Big\rangle=\sum_n\lvert c_n\rvert^2e^{-E_n(R)T}\;\xrightarrow{T\to\infty}\;\lvert c_0\rvert^2e^{-V(R)\,T},
\tag{7.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $W(R,T)$ | rectangular Wilson loop, normalised so $W=1$ when $A=0$ | dimensionless |
| $E_n(R)$ | energies of the gauge field with static sources at separation $R$ | GeV |
| $V(R)=E_0(R)$ | static quark–antiquark potential | GeV |
| $c_n$ | overlap of the state created by the loop's spatial side with the $n$-th state | dimensionless |

This is the Euclidean transfer-matrix argument of Module 12: Euclidean time evolution filters out the ground state. Two behaviours are possible for large loops:

$$
\text{area law: }\langle W\rangle\sim e^{-\sigma RT}\Rightarrow V(R)=\sigma R;
\qquad
\text{perimeter law: }\langle W\rangle\sim e^{-c\,(R+T)}\Rightarrow V(R)\to\text{const}.
\tag{7.2}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\sigma$ | string tension, energy per unit length of the flux tube | GeV$^2$ |
| $c$ | perimeter coefficient (self-energy of the sources) | GeV |

An area law means a linear potential: colour is confined. Pure Yang–Mills lattice calculations give $\sqrt\sigma\approx0.44$ GeV, i.e. $\sigma\approx0.98$ GeV/fm, about 16 tonnes-force. At short distance one-gluon exchange gives $V\approx-\tfrac43\alpha_s/R$ ($\tfrac43=C_F$); the Cornell form $-\kappa/R+\sigma R$, $\kappa\approx0.3$–0.5, fits quarkonium spectra. The picture of a flux tube squeezed by a dual Meissner effect ('t Hooft, Mandelstam) is supported by lattice studies but not derived, and proving a mass gap in four-dimensional Yang–Mills theory is a Clay Millennium Problem. With dynamical quarks the string breaks into two mesons near $R\approx1.2$ fm.

### 7.2 The lattice

Wilson (1974) put the gauge field on a hypercubic Euclidean lattice of spacing $a$ so that gauge invariance is exact at finite $a$. Matter fields live on sites; the gauge field lives on links as the parallel transporter (4.6) across one link:

$$
U_\mu(x)=e^{igaA_\mu(x)}\in SU(N),\qquad U_\mu(x)\to\Omega(x)\,U_\mu(x)\,\Omega^\dagger(x+a\hat\mu),
\qquad
U_{\mu\nu}(x)=U_\mu(x)U_\nu(x+a\hat\mu)U^\dagger_\mu(x+a\hat\nu)U^\dagger_\nu(x).
\tag{7.3}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $a$ | lattice spacing | fm or GeV$^{-1}$ |
| $U_\mu(x)$ | link variable from site $x$ to $x+a\hat\mu$ | dimensionless, $SU(N)$-valued |
| $\Omega(x)$ | gauge transformation at site $x$ | dimensionless |
| $U_{\mu\nu}(x)$ | plaquette: the smallest closed Wilson loop | dimensionless |

The plaquette is $e^{iga^2F_{\mu\nu}+O(a^3)}$ by (4.4). The Wilson action is

$$
S_W=\beta\sum_{x}\sum_{\mu<\nu}\left[1-\frac1N\operatorname{Re}\operatorname{Tr}U_{\mu\nu}(x)\right],\qquad\beta=\frac{2N}{g^2}.
\tag{7.4}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\beta$ | lattice coupling ($\beta=6$ for $SU(3)$ corresponds to $g=1$) | dimensionless |

With $X=ga^2F_{\mu\nu}$, $1-\tfrac1N\operatorname{Re}\operatorname{Tr}e^{iX}=\tfrac{1}{2N}\operatorname{Tr}X^2+O(X^4)$, so each plaquette contributes $\tfrac{\beta g^2a^4}{2N}\operatorname{Tr}F_{\mu\nu}^2=a^4\operatorname{Tr}F_{\mu\nu}^2$, and the sum becomes $\int d^4x\,\tfrac12\sum_{\mu\nu}\operatorname{Tr}F_{\mu\nu}F_{\mu\nu}=\int d^4x\,\tfrac14F^a_{\mu\nu}F^a_{\mu\nu}$, the Euclidean Yang–Mills action, with $O(a^2)$ errors. The path integral is $\int\prod dU\,e^{-S_W}$ with the invariant (Haar) measure on the compact group, so the integral over gauge orbits is finite and no gauge fixing is needed. It is a statistical-mechanics partition function in four dimensions with a positive weight, sampled by Markov-chain Monte Carlo.

### 7.3 Strong coupling and exactly solvable cases

At small $\beta$ (strong coupling) expand $e^{-S_W}$ in characters. The Haar integrals $\int dU\,U_{ij}=0$ and $\int dU\,U_{ij}U^\dagger_{kl}=\tfrac1N\delta_{il}\delta_{jk}$ kill every term unless each link of the Wilson loop is paired with a plaquette covering it, and the cheapest way to do that is to tile the minimal surface spanned by the loop with plaquettes, each costing a factor $\beta/2N^2$:

$$
\langle W(R,T)\rangle=\left(\frac{\beta}{2N^2}\right)^{RT/a^2}\big[1+O(\beta^4)\big],
\qquad
\sigma a^2=-\ln\frac{\beta}{2N^2}+\dots
\tag{7.5}
$$

For the gauge group $Z_2$ (links $\pm1$, weight $e^{\beta UUUU}=\cosh\beta\,(1+UUUU\tanh\beta)$) the same argument gives

$$
\langle W\rangle=(\tanh\beta)^{RT/a^2}\left[1+2\,\frac{RT}{a^2}\tanh^4\beta+\dots\right],
\qquad
\langle U_{\text{plaq}}\rangle=\tanh\beta+2\tanh^5\beta+\dots\ (\text{in }d=3),
\tag{7.6}
$$

where the correction replaces one tile by the other five faces of either cube sharing it. Strong coupling confines for every group, including $U(1)$, so (7.5) proves nothing about QCD unless no phase transition separates it from the weak-coupling continuum limit. Four-dimensional $U(1)$ has one near $\beta\approx1.01$ (lattice QED does not confine), three-dimensional $Z_2$ one at $\beta_c=0.7614$, fixed by duality to the 3D Ising model. Four-dimensional $SU(3)$ shows none, and its string tension follows weak-coupling scaling.

Two-dimensional $U(1)$ is solvable at every coupling. With $\beta=1/(g^2a^2)$ the action is $\beta\sum_P(1-\cos\theta_P)$ in terms of plaquette angles $\theta_P$, and in two dimensions the plaquettes of an infinite lattice are independent variables (fix the gauge by setting links in one direction to 1). Each enclosed plaquette contributes $\langle e^{i\theta_P}\rangle=\int d\theta\,e^{i\theta+\beta\cos\theta}/\int d\theta\,e^{\beta\cos\theta}$:

$$
\langle W(R,T)\rangle=\left[\frac{I_1(\beta)}{I_0(\beta)}\right]^{RT/a^2},
\qquad
\sigma a^2=-\ln\frac{I_1(\beta)}{I_0(\beta)}\xrightarrow{\beta\to\infty}\frac{1}{2\beta}=\frac{g^2a^2}{2}.
\tag{7.7}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $I_n(\beta)$ | modified Bessel function of the first kind | dimensionless |
| $\theta_P$ | plaquette angle, $\approx ga^2F_{12}$ | dimensionless |

The continuum limit $\sigma=g^2/2$ is the energy per unit length of the uniform electric field between two opposite unit charges in one space dimension. Script 04 reproduces (7.7) by Metropolis Monte Carlo and runs the three-dimensional $Z_2$ theory through its transition. A practical estimator of $\sigma$ removes the perimeter and corner terms by a ratio, the Creutz ratio:

$$
\chi(R,T)=-\ln\frac{W(R,T)\,W(R-a,T-a)}{W(R,T-a)\,W(R-a,T)}\;\approx\;\sigma a^2 .
\tag{7.8}
$$

### 7.4 Quarks on the lattice, the continuum limit and what is computed

Asymptotic freedom tells us how to reach the continuum: inverting (6.5), the lattice spacing in physical units obeys $a\Lambda_{\text{L}}=\exp[-8\pi^2/(b_0g^2)]\times(\text{two-loop power prefactor})$, so $a\to0$ as $g\to0$, i.e. $\beta\to\infty$. In practice one picks $\beta$, computes a dimensionless observable such as $\sqrt\sigma\,a$ or $m_\Omega a$, and sets the scale from one measured quantity.

Quarks bring two problems. Naive discretisation of the Dirac operator gives $2^d=16$ species (doubling), and the Nielsen–Ninomiya theorem forbids removing them while keeping exact chiral symmetry with a local Hermitian operator. Wilson fermions give the doublers masses of order $1/a$ but break chiral symmetry; staggered fermions keep four "tastes"; domain-wall and overlap fermions obey the Ginsparg–Wilson relation and keep a lattice chiral symmetry at higher cost. Quarks are integrated out with (3.2), leaving $\det(\not D+m)$, real and positive for two degenerate flavours and sampled by Hybrid Monte Carlo. At non-zero baryon density it is complex and Monte Carlo fails: the sign problem (Section 11).

Modern calculations use spacings of 0.04–0.12 fm, boxes about 6 fm across ($96^4$ sites carry $2.7\times10^9$ real gauge variables), physical quark masses and extrapolation to $a=0$. They give the hadron spectrum, the neutron–proton mass difference, quark masses, decay constants and $\alpha_s$ (FLAG Review 2024, arXiv:2411.04268), and the hadronic vacuum polarisation in muon $g-2$ to 0.9% (Applications).

## 8. Chiral symmetry breaking and the pion

### 8.1 The symmetry and its breaking

Write $q_{L,R}=\tfrac12(1\mp\gamma^5)q$. The kinetic term does not mix them; the mass term $\bar q_LMq_R+\text{h.c.}$ does. Since $m_{u,d}\approx2$–5 MeV $\ll\Lambda$, QCD has approximately the symmetry $q_L\to Lq_L$, $q_R\to Rq_R$: $SU(2)_L\times SU(2)_R$, or $SU(3)_L\times SU(3)_R$ with strangeness. It is not realised as parity doublets: the opposite-parity partner of the $\rho(770)$, the $a_1$, is at 1230 MeV, and the nucleon's at 1535 MeV. Instead the vacuum carries a condensate

$$
\langle\bar qq\rangle=\langle\bar q_Lq_R+\bar q_Rq_L\rangle\neq0,
\qquad
SU(2)_L\times SU(2)_R\;\to\;SU(2)_V ,
\tag{8.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $q_{L,R}$ | left- and right-handed quark fields | mass dimension 3/2 |
| $\langle\bar qq\rangle$ | quark condensate, per flavour ($\langle\bar uu\rangle=\langle\bar dd\rangle$); scheme dependent, quoted in $\overline{\text{MS}}$ at 2 GeV | mass dimension 3 |
| $SU(2)_V$ | isospin, the subgroup $L=R$ that leaves the condensate invariant | |

invariant only under $L=R$. Goldstone's theorem gives a massless boson per broken generator: three pions ($\pi,K,\eta$ for $SU(3)$). Banks and Casher (1980) related the condensate to the Dirac spectrum, $\langle\bar qq\rangle=-\pi\rho(0)$ in the chiral limit with $\rho(\lambda)$ the eigenvalue density of the Euclidean Dirac operator per unit volume: symmetry breaking is a statement about the density of near-zero modes.

### 8.2 The pion decay constant and Gell-Mann–Oakes–Renner

The broken axial currents $A^a_\mu=\bar q\gamma_\mu\gamma^5\tfrac{\tau^a}{2}q$ create pions from the vacuum:

$$
\langle0\vert A^a_\mu(0)\vert\pi^b(p)\rangle=if_\pi\,p_\mu\,\delta^{ab},
\qquad f_\pi\approx92.2\ \text{MeV},
\tag{8.2}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\tau^a$ | Pauli matrices in flavour space | dimensionless |
| $A^a_\mu$ | isovector axial current | mass dimension 3 |
| $f_\pi$ | pion decay constant, measured from $\pi^+\to\mu^+\nu_\mu$ ($\sqrt2f_\pi\approx130.4$ MeV in the other common normalisation) | MeV |

A non-zero $f_\pi$ is the signal of spontaneous breaking: the current connects the vacuum to a one-particle state. With the quark masses switched on, the mass term $H_m=\int d^3x\,(m_u\bar uu+m_d\bar dd)$ breaks the symmetry explicitly. Taking the double commutator of $H_m$ with the axial charges and evaluating it in the vacuum with the pion pole saturating the intermediate states (Dashen's formula; Peskin and Schroeder §19.3) gives

$$
m_\pi^2f_\pi^2=-(m_u+m_d)\,\langle\bar uu\rangle+O(m_q^2).
\tag{8.3}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $m_\pi$ | pion mass, 135 MeV ($\pi^0$) and 139.6 MeV ($\pi^\pm$) | MeV |

So $m_\pi\propto\sqrt{m_q\Lambda}$: the pion is light because the quarks are. With $m_u+m_d\approx6.9$ MeV, (8.3) gives $(-\langle\bar uu\rangle)^{1/3}\approx0.28$ GeV, and lattice calculations confirm both the linearity of $m_\pi^2$ in $m_q$ and this size. The systematic expansion is chiral perturbation theory (Weinberg 1979; Gasser and Leutwyler 1984). The singlet $U(1)_A$ would give a ninth light pseudoscalar; the $\eta'$ at 958 MeV is not light (Sections 9 and 10).

## 9. Anomalies

### 9.1 The axial anomaly from Landau levels

A classical symmetry can fail to survive quantisation. Take a massless Dirac fermion of charge $e$ in parallel uniform fields $\mathbf E$, $\mathbf B$ along $z$. In the lowest Landau level (degeneracy $eB/2\pi$ per unit area) the spin is locked along $\mathbf B$, so helicity equals the sign of $p_z$: right-movers are right-handed, left-movers left-handed. The field drives $\dot p_z=eE$, sweeping states through the Fermi point at $eE/2\pi$ per unit length, creating right-handed particles and left-handed holes at equal rates. With $n_5=n_R-n_L$,

$$
\frac{dn_5}{dt}=2\times\frac{eB}{2\pi}\times\frac{eE}{2\pi}=\frac{e^2}{2\pi^2}\,\mathbf E\cdot\mathbf B
\quad\Longrightarrow\quad
\partial_\mu j^{\mu5}=2im\,\bar\psi\gamma^5\psi+\frac{e^2}{8\pi^2}F_{\mu\nu}\tilde F^{\mu\nu},
\tag{9.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $j^{\mu5}=\bar\psi\gamma^\mu\gamma^5\psi$ | axial current; $j^{05}=n_R-n_L$ for massless fermions | mass dimension 3 |
| $n_5$ | chiral charge density | mass dimension 3 |
| $\mathbf E$, $\mathbf B$ | electric and magnetic fields (Heaviside–Lorentz) | mass dimension 2 |

using $F_{\mu\nu}\tilde F^{\mu\nu}=4\,\mathbf E\cdot\mathbf B$ for $\epsilon^{0123}=-1$. Classically $j^{\mu5}$ is conserved at $m=0$; quantum mechanically the infinite Dirac sea lets chirality flow in from infinite momentum, and no cutoff preserves both vector and axial symmetry, so keeping charge conserved makes the axial current anomalous. Diagrammatically this is the triangle graph (Adler 1969; Bell and Jackiw 1969), exact at one loop. In the path integral it is the Jacobian of $\psi\to e^{i\alpha\gamma^5}\psi$: the Grassmann measure transforms inversely (Section 3.1), and the Jacobian $\exp(-2i\alpha\sum_n\phi_n^\dagger\gamma^5\phi_n)$, regulated gauge-invariantly on the eigenmodes $\phi_n$ of $\not D$, gives (9.1) (Fujikawa 1979). Integrated over Euclidean space it is the Atiyah–Singer index theorem: right- minus left-handed zero modes of $\not D$ equal the topological charge. The same chirality pumping gives a negative longitudinal magnetoresistance in Weyl semimetals.

### 9.2 Non-abelian version and its consequences

For QCD with $n_f$ massless flavours, replacing $e^2F\tilde F$ by $g^2\operatorname{Tr}_R$ over colour gives for the flavour-singlet axial current

$$
\partial_\mu j^{\mu5}=2n_f\,q(x),
\qquad
q(x)=\frac{g^2}{32\pi^2}F^a_{\mu\nu}\tilde F^{a\,\mu\nu},
\qquad
Q=\int d^4x_E\,q(x)\in\mathbb Z ,
\tag{9.2}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $q(x)$ | topological charge density | mass dimension 4 |
| $Q$ | topological charge (instanton number) of a Euclidean gauge field, an integer (Section 10) | dimensionless |

while flavour non-singlet axial currents have no QCD anomaly. Consequences: (i) $U(1)_A$ is not a quantum symmetry, so the $\eta'$ need not be light; the Witten–Veneziano relation $m_{\eta'}^2+m_\eta^2-2m_K^2\approx2n_f\chi_{\text{YM}}/f_\pi^2$, with $\chi_{\text{YM}}=\int d^4x\,\langle q(x)q(0)\rangle$ the pure Yang–Mills topological susceptibility, gives $\chi_{\text{YM}}^{1/4}\approx0.18$ GeV, as on the lattice. (ii) The isovector current has an electromagnetic anomaly $\propto N_c(Q_u^2-Q_d^2)$, which drives $\pi^0\to\gamma\gamma$ (Worked example 3). (iii) Gauge anomalies would destroy gauge invariance; in the Standard Model they cancel within each generation ([Module 24](../24-standard-model/README.md)).

## 10. Instantons, the $\theta$ vacuum and the strong CP problem

### 10.1 Instantons

In Euclidean space, finite action requires $F\to0$ at infinity, so $A_\mu\to iU^{-1}\partial_\mu U/g$ is a pure gauge on the 3-sphere at infinity. Maps $U:S^3\to SU(2)\subset SU(N)$ fall into classes labelled by an integer winding number ($\pi_3(SU(2))=\mathbb Z$), and that integer is the $Q$ of (9.2). Because $F^a\tilde F^a$ is a total derivative, $Q$ depends only on the behaviour at infinity. Using $\tilde F\tilde F=FF$ in Euclidean signature,

$$
S_E=\frac14\int d^4x\,F^a_{\mu\nu}F^a_{\mu\nu}
=\frac18\int d^4x\,(F^a_{\mu\nu}\mp\tilde F^a_{\mu\nu})^2\pm\frac14\int d^4x\,F^a_{\mu\nu}\tilde F^a_{\mu\nu}
\;\ge\;\frac{8\pi^2}{g^2}\,\lvert Q\rvert ,
\tag{10.1}
$$

with equality for self-dual or anti-self-dual fields. The $Q=1$ minimum is the BPST instanton (Belavin, Polyakov, Schwartz and Tyupkin 1975), a lump of field of arbitrary size $\rho$. It describes tunnelling between vacua of different winding with amplitude $\propto e^{-8\pi^2/g^2}=e^{-2\pi/\alpha_s}\approx10^{-9}$ at $\alpha_s=0.3$. Unlike the double well of Module 12, the integral over sizes runs into strong coupling, so instanton calculations are not controlled in QCD. By (9.2) an instanton flips the chirality of $2n_f$ quarks, breaking $U(1)_A$ ('t Hooft 1976).

### 10.2 The $\theta$ vacuum

In the gauge $A_0=0$, the classical vacua $\lvert n\rangle$ are labelled by the winding of the spatial gauge field, and instantons connect $\lvert n\rangle$ to $\lvert n+Q\rangle$. A "large" gauge transformation $\mathcal T$ maps $\lvert n\rangle\to\lvert n+1\rangle$ and commutes with the Hamiltonian. This is a particle in a periodic potential: the $\lvert n\rangle$ are the wells, instantons are tunnelling between neighbours, and $\mathcal T$ is lattice translation. The energy eigenstates are Bloch waves,

$$
\lvert\theta\rangle=\sum_{n=-\infty}^{\infty}e^{in\theta}\lvert n\rangle,
\qquad
\mathcal T\lvert\theta\rangle=e^{-i\theta}\lvert\theta\rangle,
\qquad
\langle\theta'\vert e^{-HT}\vert\theta\rangle=2\pi\,\delta(\theta-\theta')\sum_{Q}e^{-iQ\theta}\int\mathcal D A_{(Q)}\,e^{-S_E},
\tag{10.2}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\lvert n\rangle$ | classical gauge-field vacuum of winding number $n$ | |
| $\lvert\theta\rangle$ | $\theta$ vacuum, labelled by an angle $\theta\in[0,2\pi)$ | |
| $\mathcal T$ | large gauge transformation of unit winding | |
| $\mathcal DA_{(Q)}$ | integration over fields of topological charge $Q$ | |

with $\theta$ the Bloch "crystal momentum". The phase $e^{-iQ\theta}$ is what the $\theta$ term of (4.5) produces in Euclidean time, so choosing a $\theta$ vacuum is the same as adding $\theta q(x)$ to $\mathcal L$. Gauss's law imposes invariance under small gauge transformations only, so different $\theta$ are different theories. A particle on a ring threaded by flux is the exact analogue, with $\theta$ the Aharonov–Bohm phase. Near $\theta=0$, $E(\theta)\approx E(0)+\tfrac12\chi_{\text{top}}\theta^2$.

### 10.3 The strong CP problem

$F\tilde F\propto\mathbf E^a\cdot\mathbf B^a$ is odd under parity and time reversal, so $\theta\neq0$ violates P and CP. A chiral rotation of the quark fields changes the phase of the quark mass matrix and, by the anomaly (9.2), shifts $\theta$; the combination that cannot be rotated away is

$$
\bar\theta=\theta-\arg\det M_q .
\tag{10.3}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $M_q$ | quark mass matrix (complex in general, from the Yukawa couplings) | GeV |
| $\bar\theta$ | physical, CP-violating vacuum angle | dimensionless |

Its clearest effect is a neutron electric dipole moment, $d_n\approx(1\text{–}3)\times10^{-16}\,\bar\theta\ e\,\text{cm}$ (estimates differ by about a factor two). The PSI experiment found $d_n=(0.0\pm1.1_{\text{stat}}\pm0.2_{\text{sys}})\times10^{-26}\ e\,\text{cm}$, so $\lvert d_n\rvert<1.8\times10^{-26}\ e\,\text{cm}$ at 90% CL (Abel et al., Phys. Rev. Lett. 124, 081803 (2020)) and $\lvert\bar\theta\rvert\lesssim10^{-10}$. Nothing in the Standard Model makes $\bar\theta$ small, while the CKM phase from the same Yukawa couplings is of order one: the strong CP problem. A massless up quark would remove it, but lattice calculations exclude $m_u=0$.

### 10.4 Axions

Peccei and Quinn (1977) proposed an anomalous global $U(1)_{\text{PQ}}$ broken at a scale $f_a$; its Goldstone boson, the axion (Weinberg; Wilczek 1978), enters only via $\bar\theta+a/f_a$. QCD gives it a potential minimised at $\bar\theta_{\text{eff}}=0$ (Vafa and Witten: the vacuum energy of a vector-like gauge theory is minimal at zero $\theta$), which restores CP dynamically. With $m_a^2f_a^2=\chi_{\text{top}}$, leading-order chiral perturbation theory gives (Worked example 4)

$$
m_a=\frac{m_\pi f_\pi}{f_a}\,\frac{\sqrt{z}}{1+z}\approx5.7\ \mu\text{eV}\times\frac{10^{12}\ \text{GeV}}{f_a},
\qquad z=\frac{m_u}{m_d}\approx0.47 .
\tag{10.4}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $a(x)$ | axion field | mass dimension 1 |
| $f_a$ | axion decay constant (Peccei–Quinn breaking scale) | GeV |
| $m_a$ | axion mass | eV |
| $\chi_{\text{top}}$ | topological susceptibility of full QCD, $\chi_{\text{top}}^{1/4}\approx75$ MeV | mass dimension 4 |

For $f_a\sim10^{11}$–$10^{12}$ GeV, axions produced by early-universe misalignment would be cold dark matter. Haloscopes convert them into microwave photons of frequency $m_ac^2/h$ in a resonant cavity in a strong magnetic field; ADMX reached the weakly coupled DFSZ benchmark for 2.66–2.81 $\mu$eV in 2018 (Phys. Rev. Lett. 120, 151301) and extended it to 3.31 $\mu$eV in 2020. No axion has been found.

## 11. The QCD phase diagram and the quark–gluon plasma

At high temperature the coupling at the thermal scale $2\pi T$ is small and hadrons dissolve into a quark–gluon plasma. In pure Yang–Mills theory the Polyakov loop (a Wilson line around periodic Euclidean time, $e^{-F_q/T}$ with $F_q$ the static-quark free energy) vanishes by $Z_3$ centre symmetry in the confined phase and jumps at a first-order transition near 270 MeV. With physical quarks there is no true order parameter, and lattice QCD finds a crossover at $\mu_B=0$ with $T_{\text{pc}}=156.5\pm1.5$ MeV (HotQCD, Phys. Lett. B 795, 15 (2019)), where the chiral condensate also melts. The energy density rises steeply towards the free-gas value

$$
\frac{\varepsilon_{\text{SB}}}{T^4}=\frac{\pi^2}{30}\left(2\times8+\frac78\times2\times2\times3\times n_f\right)=\frac{\pi^2}{30}\left(16+\frac{21}{2}n_f\right)\approx15.6\ \ (n_f=3),
\tag{11.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $T$ | temperature ($k_B=1$) | MeV |
| $\varepsilon_{\text{SB}}$ | energy density of free massless gluons (2 helicities × 8 colours) and quarks (2 spins × 2 particle/antiparticle × 3 colours per flavour, Fermi factor 7/8) | GeV$^4$ |
| $\mu_B$ | baryon chemical potential | MeV |

which lattice results approach only slowly. The universe passed through the crossover about 20 $\mu$s after the Big Bang. RHIC and LHC heavy-ion collisions recreate the plasma, which flows as a nearly ideal fluid ($\eta/s$ close to $1/4\pi$), quenches jets and dissolves quarkonia in order of binding energy.

At non-zero $\mu_B$ the sign problem blocks lattice simulation. Models suggest a first-order line ending at a critical point, and colour superconductivity in cold dense quark matter; neither is established. In 2025 STAR reported a minimum of the net-proton cumulant ratio $C_4/C_2$ near $\sqrt{s_{NN}}=19.6$ GeV in central Au+Au collisions, 2–5$\sigma$ from non-critical baselines (Phys. Rev. Lett. 135, 142301); whether it signals a critical point awaits dynamical modelling.

## Worked examples

### Example 1: Running $\alpha_s$ from $M_Z$ to the $\tau$ mass, and $\Lambda_{\text{QCD}}$

**Problem.** Starting from $\alpha_s(M_Z)=0.1180$, find $\alpha_s(m_\tau)$, $m_\tau=1.777$ GeV, at one loop with flavour thresholds at $m_b=4.18$ GeV, and compare with the four-loop value and the $\tau$-decay determinations. Find the one-loop $\Lambda^{(5)}$.

**Solution.** Between $M_Z$ and $m_b$ there are five active flavours, $b_0=11-\tfrac{10}{3}=7.667$. With (6.5),

$$
\frac{b_0\alpha_s(M_Z)}{4\pi}=\frac{7.667\times0.1180}{12.566}=0.07199,\qquad
\ln\frac{m_b^2}{M_Z^2}=2\ln\frac{4.18}{91.188}=-6.165,
$$

so $\alpha_s(m_b)=0.1180/(1-0.4439)=0.2122$. Below $m_b$, $n_f=4$ and $b_0=8.333$; $m_\tau$ lies above $m_c=1.27$ GeV, so no further threshold is crossed:

$$
\frac{8.333\times0.2122}{4\pi}=0.1407,\qquad 2\ln\frac{1.777}{4.18}=-1.711,\qquad
\alpha_s(m_\tau)=\frac{0.2122}{1-0.2408}=0.280 .
$$

The coupling grows by a factor 2.4 over a factor 51 in scale. Four-loop running (script 02) gives $0.320\pm0.007$, the error propagated from $\pm0.0009$ at $M_Z$ (0.8% becomes 2.3%), and the higher-loop terms add 14%. The $\tau$ determinations, 0.31–0.34, agree with four loops, not one. Conversely, 3% at $m_\tau$ becomes 1% at $M_Z$.

At one loop, $\Lambda^{(5)}=M_Z\exp[-2\pi/(b_0\alpha_s(M_Z))]=91.188\,e^{-6.945}$ GeV $=88$ MeV, against 209 MeV in the four-loop $\overline{\text{MS}}$ definition. $\Lambda$ is defined only with a loop order and a scheme.

### Example 2: The $R$ ratio counts colours

**Problem.** Derive the parton-model value of $R=\sigma(e^+e^-\to\text{hadrons})/\sigma(e^+e^-\to\mu^+\mu^-)$, include the QCD corrections, and use the CLEO measurement $R=3.56\pm0.01\pm0.07$ at $\sqrt s=10.52$ GeV (Phys. Rev. D 57, 1350 (1998)) to determine $N_c$.

**Solution.** Far above the fermion masses and below $M_Z$, $e^+e^-\to\gamma^*\to f\bar f$ has cross section $Q_f^2\sigma_{\text{pt}}$, $\sigma_{\text{pt}}=4\pi\alpha^2/3s$, times the number of internal states. Each quark flavour comes in $N_c$ colours and hadronises with probability one, so at zeroth order $R=N_c\sum_qQ_q^2$. Real and virtual gluon corrections have cancelling infrared divergences (Kinoshita–Lee–Nauenberg), leaving a series in $\alpha_s(\sqrt s)$:

$$
R(s)=N_c\sum_{q}Q_q^2\left[1+\frac{\alpha_s}{\pi}+c_2\left(\frac{\alpha_s}{\pi}\right)^2+c_3\left(\frac{\alpha_s}{\pi}\right)^3\right],
\qquad
c_2=1.9857-0.1153\,n_f,
\tag{E2.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $s$ | square of the centre-of-mass energy | GeV$^2$ |
| $\sigma_{\text{pt}}$ | $4\pi\alpha^2/3s=86.85\ \text{nb}/(s/\text{GeV}^2)$ | nb |
| $Q_q$ | quark electric charge in units of $e$ | dimensionless |
| $c_2$, $c_3$ | second- and third-order coefficients ($\overline{\text{MS}}$, $\mu^2=s$); $c_3=-6.637-1.200n_f-0.005n_f^2-1.240\,\eta$, $\eta=(\sum Q_q)^2/(3\sum Q_q^2)$ | dimensionless |

The first correction is $\tfrac34C_F\alpha_s/\pi$, the QED $3\alpha/4\pi$ with a colour factor. $R_0=2$ for $u,d,s$, $\tfrac{10}{3}$ with charm and $\tfrac{11}{3}$ with bottom.

At 10.52 GeV, just below the open-bottom threshold, $n_f=4$ and the four-flavour coupling is $\alpha_s=0.1721$ (script 03), so $\alpha_s/\pi=0.05478$. With $c_2=1.5245$, $\eta=\tfrac{4/9}{3\times10/9}=0.133$ and $c_3=-11.686$:

$$
R=\tfrac{10}{3}\left[1+0.05478+0.00457-0.00192\right]=\tfrac{10}{3}\times1.0574=3.525 .
$$

The measurement, $3.56\pm0.07$, agrees to $0.5\sigma$. Since the prediction is proportional to $N_c$, $N_c=3\times3.56/3.525=3.03\pm0.06$; $N_c=2$ and 4 are excluded by 17 and 16 standard deviations. The hadronic cross section is $3.56\times86.85/110.7$ nb $=2.8$ nb.

Closer to threshold the comparison is less clean. BESIII measured $R$ at 14 energies from 2.2324 to 3.6710 GeV to better than 3% (Phys. Rev. Lett. 128, 062004 (2022)). Script 03 finds the data 4% above three-flavour perturbative QCD below 3.1 GeV and 9% above between 3.4 and 3.67 GeV. Part of the latter is the $J/\psi$ and $\psi(2S)$ tails; including them, BESIII still finds the 3.4–3.6 GeV average 2.7$\sigma$ above expectation, an open question.

### Example 3: $\pi^0\to\gamma\gamma$ from the anomaly

**Problem.** Use the axial anomaly to compute the $\pi^0$ width and lifetime for $N_c$ colours, and compare with experiment.

**Solution.** The isovector axial current is $A^3_\mu=\tfrac12(\bar u\gamma_\mu\gamma^5u-\bar d\gamma_\mu\gamma^5d)$. Each quark of charge $Q_qe$ contributes the anomaly (9.1) with $e^2\to Q_q^2e^2$, once per colour, so

$$
\partial^\mu A^3_\mu=\frac{N_c}{2}\,(Q_u^2-Q_d^2)\,\frac{e^2}{8\pi^2}F_{\mu\nu}\tilde F^{\mu\nu}=\frac{N_c}{3}\,\frac{\alpha}{4\pi}F_{\mu\nu}\tilde F^{\mu\nu}
\qquad(m_q\to0).
$$

The anomaly is exact and must be reproduced by the pion effective theory. Since $\partial^\mu A^3_\mu$ creates a $\pi^0$ with amplitude $f_\pi m_\pi^2$ (8.2), the pion couples to photons through $\mathcal L=\tfrac14g_{\pi\gamma\gamma}\pi^0F_{\mu\nu}\tilde F^{\mu\nu}$ with $g_{\pi\gamma\gamma}=\tfrac{N_c}{3}\alpha/(\pi f_\pi)$. The amplitude is $\mathcal M=g_{\pi\gamma\gamma}\epsilon^{\mu\nu\rho\sigma}k_{1\mu}\varepsilon^*_{1\nu}k_{2\rho}\varepsilon^*_{2\sigma}$, with $\sum\lvert\mathcal M\rvert^2=2g_{\pi\gamma\gamma}^2(k_1\cdot k_2)^2=g_{\pi\gamma\gamma}^2m_\pi^4/2$; with phase space $1/8\pi$ and a factor $\tfrac12$ for identical photons,

$$
\Gamma(\pi^0\to\gamma\gamma)=\frac{g_{\pi\gamma\gamma}^2m_\pi^3}{64\pi}=\left(\frac{N_c}{3}\right)^2\frac{\alpha^2m_\pi^3}{64\pi^3f_\pi^2}.
\tag{E3.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $g_{\pi\gamma\gamma}$ | effective $\pi^0\gamma\gamma$ coupling | GeV$^{-1}$ |
| $k_{1,2}$, $\varepsilon_{1,2}$ | photon momenta and polarisation vectors | GeV, dimensionless |

With $\alpha=1/137.036$, $m_{\pi^0}=134.977$ MeV and $f_\pi=92.21$ MeV, $\Gamma=7.76$ eV for $N_c=3$, a lifetime of $8.5\times10^{-17}$ s. PrimEx at Jefferson Lab, using Primakoff production in a nuclear Coulomb field, measured $7.802\pm0.052_{\text{stat}}\pm0.105_{\text{sys}}$ eV (PrimEx-I and II combined, Science 368, 506 (2020)): agreement to 0.5%, inside the 1.5% error. $N_c=1$ would give 0.86 eV. Naive current algebra (Sutherland, Veltman) forbade this decay in the chiral limit; the anomaly is why it happens.

### Example 4: How small is $\bar\theta$, and where should the axion be?

**Problem.** Use the neutron EDM limit to bound $\bar\theta$. Then derive the axion mass (10.4) from the chiral vacuum energy and find the microwave frequency a haloscope must tune to if $f_a=10^{12}$ GeV.

**Solution.** With $d_n=c_\theta\bar\theta\ e\,\text{cm}$ and $c_\theta$ between $1\times10^{-16}$ and $3\times10^{-16}$, the limit $\lvert d_n\rvert<1.8\times10^{-26}\ e$ cm gives $\lvert\bar\theta\rvert<1.8\times10^{-10}$ to $6\times10^{-11}$.

For the axion, rotate $\bar\theta$ into the quark mass matrix with the anomaly and minimise the leading-order chiral energy $-f_\pi^2\operatorname{Re}\operatorname{Tr}(BM_qU^\dagger)$ over the pion field $U$. For two flavours the result (Di Vecchia and Veneziano 1980) is

$$
E(\bar\theta)=-m_\pi^2f_\pi^2\sqrt{1-\frac{4z}{(1+z)^2}\sin^2\frac{\bar\theta}{2}}
\;\approx\;\text{const}+\frac12\,\frac{z}{(1+z)^2}\,m_\pi^2f_\pi^2\,\bar\theta^2 ,
$$

minimised at $\bar\theta=0$ (Vafa–Witten) with curvature $\chi_{\text{top}}=m_\pi^2f_\pi^2z/(1+z)^2$. With $\bar\theta\to a/f_a$, $m_a^2=\chi_{\text{top}}/f_a^2$, which is (10.4). For $z=0.474$, $\sqrt z/(1+z)=0.467$ and $m_af_a=134.98\times92.21\times0.467\ \text{MeV}^2=5.81\times10^3\ \text{MeV}^2$ ($\chi_{\text{top}}^{1/4}=76$ MeV). For $f_a=10^{12}$ GeV, $m_a=5.8\ \mu$eV (5.70 at next-to-leading order), and the cavity frequency is $\nu=m_ac^2/h=5.8\times10^{-6}/4.136\times10^{-15}$ Hz $=1.4$ GHz. ADMX's 2.66–3.31 $\mu$eV is 0.64–0.80 GHz, i.e. $f_a\approx(1.8$–$2.2)\times10^{12}$ GeV. The line is narrow, $\Delta\nu/\nu\sim10^{-6}$, so searches step a high-$Q$ cavity through frequency.

## Applications

**Deep inelastic scattering.** In $e^-p\to e^-X$ at large $Q^2$ the structure function $F_2$ depends almost only on Bjorken $x=Q^2/2p\cdot q$ (scaling, SLAC 1968–69). In the parton model $F_2=\sum_qQ_q^2\,xf_q(x)$, with $f_q(x)$ the density of quarks carrying momentum fraction $x$. Asymptotic freedom explains why partons look free and predicts logarithmic scaling violations (DGLAP evolution). Quarks carry only about half the proton's momentum; gluons carry the rest. Combined H1 and ZEUS data (Eur. Phys. J. C 75, 580 (2015)) fix the parton densities used at the LHC.

**Jets.** Three-jet events at PETRA (1979) were the direct observation of the gluon; four-jet angular correlations at LEP measured $C_A$ and $C_F$, consistent with $SU(3)$. Jet definitions must be infrared and collinear safe; the anti-$k_t$ algorithm (Cacciari, Salam and Soyez, JHEP 04 (2008) 063) is the LHC standard and was used in the CMS running-coupling measurement of Section 6.3.

**The origin of the proton mass.** $m_p=938.27$ MeV, while $2m_u+m_d\approx9$ MeV: about 1%. The rest is energy of confined quarks and gluons, set by $\Lambda_{\text{QCD}}$. A lattice decomposition of the energy–momentum tensor (Yang et al., Phys. Rev. Lett. 121, 212001 (2018); $\overline{\text{MS}}$ at 2 GeV) gives about 9% quark condensate, 32% quark energy, 36% gluon field energy and 23% trace anomaly (the breaking of scale invariance by the running coupling). The split is scheme dependent; the 1% is not.

**Lattice hadron masses.** BMW (Dürr et al., Science 322, 1224 (2008)) fixed the $u,d,s$ masses and the scale with three hadrons and reproduced the others within a few per cent; adding QED and $m_d\neq m_u$ (Borsanyi et al., Science 347, 1452 (2015)) gave $m_n-m_p=1.51\pm0.28$ MeV against the measured 1.293 MeV.

**Muon $g-2$ and the hadronic vacuum polarisation.** A photon line inside the muon vertex can fluctuate into hadrons. The optical theorem relates the imaginary part of the hadronic vacuum polarisation to $R(s)$, and a dispersion relation gives

$$
a_\mu^{\text{HVP,LO}}=\frac{\alpha^2}{3\pi^2}\int_{s_{\text{th}}}^{\infty}\frac{ds}{s}\,K(s)\,R(s),
\qquad
K(s)=\int_0^1dx\,\frac{x^2(1-x)}{x^2+(1-x)\,s/m_\mu^2}\;\xrightarrow{s\gg m_\mu^2}\;\frac{m_\mu^2}{3s},
\tag{A.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $a_\mu$ | muon anomalous magnetic moment $(g-2)/2$ | dimensionless |
| $K(s)$ | QED kernel | dimensionless |
| $s_{\text{th}}$ | lowest hadronic threshold, $m_{\pi^0}^2$ ($\pi^0\gamma$) | GeV$^2$ |
| $m_\mu$ | muon mass, 105.658 MeV | MeV |

Since $K(s)/s\propto1/s^2$, about 70% comes from $\pi^+\pi^-$ below 1 GeV, where only data or lattice QCD can supply $R$; script 03 finds that perturbative QCD above 1.8 GeV supplies only 7%. The 2020 data-driven value, $6931(40)\times10^{-11}$, implied a 4.2$\sigma$ discrepancy with experiment; lattice QCD then reached sub-per-cent precision and came out higher (Borsanyi et al., Nature 593, 51 (2021)), and CMD-3 (2023) disagreed with earlier $\pi^+\pi^-$ data. The 2025 White Paper (Aliberti et al., arXiv:2505.21476) used the lattice average $7132(61)\times10^{-11}$, giving $a_\mu^{\text{SM}}=116\,592\,033(62)\times10^{-11}$. Fermilab's final $116\,592\,070.5(14.8)\times10^{-11}$ (127 ppb; Phys. Rev. Lett. 135, 101802 (2025)) differs by $38(63)\times10^{-11}$. The open problem, as of 2025, is the disagreement among $e^+e^-$ data sets.

**Cosmic-ray muons in geophysics.** The muons of volcano muography (about one per cm$^2$ per minute at sea level) come from pion and kaon decays in atmospheric hadronic cascades, whose QCD-governed particle production sets the muon spectrum and hence the opacity calibration; the same cascades make the cosmogenic $^{10}$Be and $^{26}$Al used in exposure dating.

## Computational lab

All four scripts run in seconds from the repository root and assert their results against analytic values.

**`code/01_grassmann_and_zero_dim_integrals.py`** verifies (3.2), (3.3), the Pfaffian identity and the boson–fermion cancellation to machine precision; checks the Schwinger–Dyson equations (2.4); shows the asymptotic series with best truncation near order $3/(2\lambda)$; and computes $\Gamma$ by numerical Legendre transform. In panel (c) the one-loop formula (1.6) stays within 0.05 of the exact $\Gamma$ where the tree-level action is off by 0.42. Modify: add a cubic term, or compute the two-loop correction.

![Grassmann integrals, asymptotic series and effective action](figures/grassmann_zero_dim.png)

**`code/02_running_coupling.py`** integrates the four-loop equation (6.3) with thresholds, checks the closed forms (6.5) and two-loop, and the bookkeeping (6.2), and prints $\alpha_s$, $\Lambda$ and pulls against CMS. Panel (b) is the clearest display of asymptotic freedom: $1/\alpha_s$ nearly linear in $\ln Q$ with slope $b_0/2\pi$. Modify: set $n_f=17$; or start from 0.1170 and 0.1190 and watch the $\tau$-scale prediction move.

![Running of the strong coupling](figures/running_alpha_s.png)

**`code/03_r_ratio.py`** evaluates (E2.1), compares with BESIII and CLEO, scans $N_c$, checks the kernel of (A.1) in closed form and the whole formula on the QED muon loop, and integrates perturbative $R$ above 1.8 GeV, reproducing to 0.3% the 1.8–3.7 GeV value $33.45\times10^{-10}$ of Davier et al. (Eur. Phys. J. C 80, 241 (2020)). Modify: add the $J/\psi$ and $\psi(2S)$ as Breit–Wigner peaks and recompare with BESIII.

![The R ratio and the muon g-2 kernel](figures/r_ratio.png)

**`code/04_lattice_gauge_monte_carlo.py`** runs Metropolis updates of 2D compact $U(1)$ on $16^2$ at $\beta=1,2,4$: all Wilson loops agree with (7.7) within statistical errors and the fitted string tension matches $-\ln(I_1/I_0)$ to 0.3%. It then runs heat-bath updates of 3D $Z_2$ on $10^3$. Below $\beta_c=0.7614$ the plaquette follows (7.6) and the Creutz ratio (7.8) is large; above, the plaquette follows $1-8e^{-8\beta}$ (a flipped link costs $8\beta$) and the Creutz ratio vanishes (perimeter law). Between 0.68 and 0.80 the data leave both expansions: the critical region, smeared by the small lattice, where autocorrelation times grow. Modify: increase $L$ and locate the transition from the plaquette susceptibility; or try 3D $U(1)$, which confines at every $\beta$ (Polyakov).

![Wilson loops in 2D U(1) and 3D Z2 lattice gauge theory](figures/lattice_wilson_loops.png)

## Common pitfalls

- **Treating $A_\mu$ as observable.** Gauge-dependent quantities, such as the Landau-gauge gluon propagator, are not physical; Wilson loops, hadron masses and cross sections are.
- **Treating ghosts as particles or optional.** They represent a Jacobian, never appear as external states, and are required in every loop in covariant gauges.
- **Equating asymptotic freedom with confinement.** The first is perturbative and proved; the second is non-perturbative, supported by the lattice, unproved. A strong-coupling area law proves nothing: compact $U(1)$ has one too.
- **Using the Wilson loop as an order parameter with dynamical quarks.** String breaking gives large loops a perimeter law even though QCD confines; the area law diagnoses confinement only in pure gauge theory.
- **Quoting $\Lambda_{\text{QCD}}$ without labels.** It depends on scheme, $n_f$ and loop order (88 versus 209 MeV in Worked example 1); quote $\alpha_s(M_Z)$.
- **Confusing current and constituent quark masses.** $m_{u,d}$ in $\mathcal L_{\text{QCD}}$ are a few MeV; "300 MeV" constituent quarks are an effective description. The proton mass is the sum of neither.
- **Calling the anomaly a regularisation artefact.** It is regulator independent once charge is conserved and has measured consequences; a gauge anomaly is a fatal inconsistency.
- **Mixing Euclidean and Minkowski signs.** The $\theta$ term picks up an $i$ under Wick rotation and $\epsilon^{0123}$ has both signs in the literature; fix one convention, as in (9.1).
- **Ignoring autocorrelation in Monte Carlo errors.** Near transitions and at fine spacing (topological freezing) correlation times are long; bin the data.
- **Trusting a QCD series blindly.** QCD series are asymptotic like that of script 01; at $m_\tau$ the resummation choice shifts $\alpha_s$ by more than the experimental error.

## Summary

| Equation | Meaning |
|---|---|
| $Z[J]=\int\mathcal D\phi\,e^{iS+i\int J\phi}=e^{iW[J]}$ | generating functionals of all and of connected correlators |
| $\Gamma[\phi_c]=W-\int J\phi_c$, $\delta\Gamma/\delta\phi_c=-J$ | effective action: 1PI vertices; its extremum is the true vacuum |
| $\langle\delta F/\delta\phi\rangle=-i\langle F\,\delta S/\delta\phi\rangle$ | Schwinger–Dyson equations: field equations inside correlators |
| $\int d\bar\theta\,d\theta\,e^{-\bar\theta A\theta}=\det A$ | fermions give determinants (bosons give inverse determinants) |
| $D_\mu=\partial_\mu-igA^a_\mu T^a$, $F_{\mu\nu}=\tfrac ig[D_\mu,D_\nu]$ | connection and curvature of colour space |
| $\mathcal L_{\text{gh}}=\bar c^a(-\partial^\mu D^{ab}_\mu)c^b$ | Faddeev–Popov ghosts represent the gauge-fixing Jacobian |
| $\mathcal L_{\text{gf}}+\mathcal L_{\text{gh}}=s\Psi$, $s^2=0$ | BRST: physics is independent of the gauge choice |
| $b_0=\sum(-1)^{2S}[(2S_z)^2-\tfrac13]T(R)=11-\tfrac23n_f$ | asymptotic freedom from the paramagnetic gluon |
| $\alpha_s(\mu)=4\pi/[b_0\ln(\mu^2/\Lambda^2)]$ | one-loop running; dimensional transmutation |
| $\langle W(R,T)\rangle\sim e^{-\sigma RT}$ | area law: linear potential, confinement (pure gauge) |
| $S_W=\beta\sum_P[1-\tfrac1N\operatorname{Re}\operatorname{Tr}U_P]$, $\beta=2N/g^2$ | Wilson's lattice action, exactly gauge invariant |
| $m_\pi^2f_\pi^2=-(m_u+m_d)\langle\bar uu\rangle$ | Gell-Mann–Oakes–Renner: the pion is light because quarks are |
| $\partial_\mu j^{\mu5}=\tfrac{e^2}{8\pi^2}F\tilde F=\tfrac{e^2}{2\pi^2}\mathbf E\cdot\mathbf B$ | axial anomaly |
| $\Gamma(\pi^0\to\gamma\gamma)=(N_c/3)^2\alpha^2m_\pi^3/64\pi^3f_\pi^2$ | 7.76 eV; measures $N_c=3$ |
| $S_E\ge8\pi^2\lvert Q\rvert/g^2$ | instanton bound; tunnelling $\sim e^{-2\pi/\alpha_s}$ |
| $\bar\theta=\theta-\arg\det M_q$, $\lvert\bar\theta\rvert\lesssim10^{-10}$ | strong CP problem |
| $m_a\approx5.7\ \mu\text{eV}\,(10^{12}\ \text{GeV}/f_a)$ | QCD axion mass |
| $a_\mu^{\text{HVP}}=\tfrac{\alpha^2}{3\pi^2}\int\tfrac{ds}{s}K(s)R(s)$ | hadronic contribution to muon $g-2$ |

## Further reading

**Textbooks**

- M. E. Peskin and D. V. Schroeder, *An Introduction to Quantum Field Theory* (Addison-Wesley, 1995): Ch. 9 (functional methods), Ch. 11 (effective action), Chs. 15–16 (Yang–Mills, Faddeev–Popov, BRST, the background-field beta function), Ch. 17 (QCD processes), Ch. 19 (anomalies, chiral symmetry). This module follows its conventions.
- S. Weinberg, *The Quantum Theory of Fields*, Vol. II (Cambridge, 1996): Ch. 15 (non-abelian gauge theories, BRST), Ch. 19 (broken global symmetries), Ch. 22 (anomalies), Ch. 23 (instantons and $\theta$).
- M. D. Schwartz, *Quantum Field Theory and the Standard Model* (Cambridge, 2014): Chs. 25–26 (Yang–Mills theory and its quantisation), Ch. 30 (anomalies).
- S. Coleman, *Aspects of Symmetry* (Cambridge, 1985): Ch. 7, "The uses of instantons".
- C. Gattringer and C. B. Lang, *Quantum Chromodynamics on the Lattice* (Springer, Lecture Notes in Physics 788, 2010).
- R. K. Ellis, W. J. Stirling and B. R. Webber, *QCD and Collider Physics* (Cambridge, 1996).

**Papers and reviews**

- C. N. Yang and R. L. Mills, Phys. Rev. 96, 191 (1954); L. D. Faddeev and V. N. Popov, Phys. Lett. B 25, 29 (1967).
- D. J. Gross and F. Wilczek, Phys. Rev. Lett. 30, 1343 (1973); H. D. Politzer, Phys. Rev. Lett. 30, 1346 (1973); N. K. Nielsen, "Asymptotic freedom as a spin effect", Am. J. Phys. 49, 1171 (1981).
- K. G. Wilson, Phys. Rev. D 10, 2445 (1974); M. Creutz, Phys. Rev. D 21, 2308 (1980); J. B. Kogut, Rev. Mod. Phys. 51, 659 (1979).
- S. L. Adler, Phys. Rev. 177, 2426 (1969); J. S. Bell and R. Jackiw, Nuovo Cimento A 60, 47 (1969); K. Fujikawa, Phys. Rev. Lett. 42, 1195 (1979).
- A. A. Belavin, A. M. Polyakov, A. S. Schwartz and Yu. S. Tyupkin, Phys. Lett. B 59, 85 (1975); G. 't Hooft, Phys. Rev. Lett. 37, 8 (1976).
- R. D. Peccei and H. R. Quinn, Phys. Rev. Lett. 38, 1440 (1977); S. Weinberg, Phys. Rev. Lett. 40, 223 (1978); F. Wilczek, Phys. Rev. Lett. 40, 279 (1978).
- Particle Data Group, *Review of Particle Physics* (2024), review "Quantum chromodynamics"; FLAG Review 2024, arXiv:2411.04268.
- R. Aliberti et al., Phys. Rep. 1143, 1 (2025), arXiv:2505.21476 (muon $g-2$ in the Standard Model).
- CMS Collaboration, Phys. Lett. B 868, 139651 (2025), arXiv:2412.16665; BESIII Collaboration, Phys. Rev. Lett. 128, 062004 (2022), arXiv:2112.11728.
