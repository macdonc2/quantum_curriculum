# Module 22: Renormalisation and effective field theory

## Overview

The loop integrals of [Module 20](../20-interacting-fields/README.md) and [Module 21](../21-qed/README.md) diverge, and in those modules the divergences were removed by a procedure that can look like sleight of hand: compute with a cutoff, absorb the cutoff dependence into a redefinition of the mass and charge, and find that every measurable quantity comes out finite. This module explains why that works and what it means. The short answer is *separation of scales*. Physics at a long wavelength is insensitive to the details of physics at a much shorter wavelength, except through a small number of parameters. The renormalisation group (RG) is the machinery that tracks how those parameters change as the resolution changes, and an effective field theory (EFT) is the systematic expansion of long-wavelength physics in powers of (short scale)/(long scale).

The ideas were built twice, from opposite ends. In statistical mechanics Kadanoff and Wilson asked why a magnet near its Curie point and a fluid near its liquid–gas critical point have *identical* critical exponents. The answer is that coarse-graining drives both towards the same fixed point of an RG flow, and only a handful of directions away from that fixed point survive at long wavelength. In particle physics Gell-Mann, Low, Callan, Symanzik and 't Hooft found that couplings "run" with energy, which led to asymptotic freedom, the Landau pole and dimensional transmutation. Wilson showed that the two are the same idea. The modern view is that every quantum field theory we use, the Standard Model and general relativity included, is an effective theory valid below some scale. Renormalisability stops being a criterion for a correct theory and becomes a statement about which terms dominate at low energy.

The module covers both strands: real-space RG and the Ising model; Wilson's momentum-shell RG and the Wilson–Fisher fixed point; renormalised perturbation theory, the Callan–Symanzik equation and running couplings in $\phi^4$, QED and QCD; and EFT as a working method (Fermi theory, Euler–Heisenberg, chiral perturbation theory, SMEFT, gravity). It then turns to naturalness and the two large unexplained hierarchies, and ends with coarse-graining in geophysics. Backus averaging is a genuine RG step; claims that earthquakes are a critical phenomenon deserve scrutiny.

**Prerequisites.** Modules 20 and 21 (Feynman rules, one-loop integrals, vacuum polarisation). Module 12 (Euclidean path integrals and the link to statistical mechanics) is used throughout, and Module 19 for vacuum energy.

**Learning objectives.** After this module you should be able to:

- compute the mass dimension of any operator in $d$ dimensions and classify it as relevant, marginal or irrelevant;
- carry out a real-space RG step (decimation, Migdal–Kadanoff, percolation cells), find its fixed points and extract critical exponents from the linearised flow;
- derive the one-loop momentum-shell flow of $\phi^4$ theory, find the Wilson–Fisher fixed point and compute $\nu$ and $\eta$ in the $\epsilon$ expansion;
- derive the Callan–Symanzik equation, compute one-loop beta functions, solve for running couplings, and locate Landau poles and $\Lambda_{\rm QCD}$;
- build an EFT by matching (Fermi theory from $W$ exchange), estimate its range of validity by power counting, and recognise when it breaks down;
- state the hierarchy and cosmological-constant problems quantitatively and explain what assumption about the UV each one rests on;
- treat general relativity as an EFT and say which quantum corrections are calculable without a theory of quantum gravity;
- compute Backus averages, use finite-size scaling on Monte Carlo data, and judge critically when "criticality" is a justified description of a geophysical system.

## Bridge from wave physics

You already do renormalisation whenever you replace a finely layered sequence by an anisotropic effective medium. Backus (1962) showed that a stack of isotropic layers much thinner than the seismic wavelength behaves, to leading order in (layer thickness)/(wavelength), exactly like a homogeneous transversely isotropic medium with five stiffnesses, each a specific average over the layers. Detail below the wavelength is integrated out. What survives is a short list of effective constants that depend on the microstructure only through a few averages, and different microstructures with the same averages are indistinguishable at long wavelength. That is universality in its simplest form. The corrections are of relative order $(h/\lambda)^2$; they are the analogue of irrelevant operators, and they show up as weak velocity dispersion. Section 9 develops this, and script 03 checks it against exact propagator matrices.

Other familiar examples: the multipole expansion of the geoid (the far field depends on the mass distribution only through a few moments, and higher moments fall off with higher powers of $R/r$); homogenisation of a periodic medium; and replacing a fault zone of finite thickness by a displacement discontinuity with an effective stiffness. In each case the long-wavelength theory has the same form whatever the small-scale structure, and its parameters are set by matching to that structure.

Where the map fails:

1. **Elasticity is a free (quadratic) theory.** Coarse-graining a quadratic action gives another quadratic action. The parameters change, but no new nonlinear couplings are generated and nothing singular happens. The interesting RG phenomena (nontrivial fixed points, anomalous dimensions, critical exponents that are not simple fractions) come from interactions: fluctuations at one scale feed nonlinearly into the couplings at the next. Backus averaging is the analogue of RG at a Gaussian fixed point.
2. **The short-distance scale is often unknown.** In a rock the short scale is physical, for example the layer thickness. In QFT the short-distance cutoff may be unknown physics, and the point of renormalisation is that low-energy predictions do not depend on it.
3. **Logarithms.** In four dimensions the marginal couplings change logarithmically with scale. No such effect appears in classical effective-medium theory, and it is responsible for running couplings, asymptotic freedom and dimensional transmutation.

## 1. Separation of scales and dimensional analysis

### 1.1 What renormalisation is about

Suppose a theory has a short-distance scale $a$: a lattice spacing, the size of a hadron, the inverse mass of a heavy particle, or the Planck length. We measure at wavelength $\lambda \gg a$. The physics at $\lambda$ cannot depend on $a$ in a complicated way. The dependence can be organised as a series in $a/\lambda$, and the leading terms involve only a finite set of parameters. Renormalisation is the bookkeeping for this statement. It has three parts:

- **Coarse-graining.** Remove degrees of freedom with wavelengths between $a$ and $ba$ ($b>1$), and write the effect on the remaining ones as a change in the parameters of the theory.
- **Rescaling.** Rescale lengths by $b$ so that the new theory looks like the old one with a cutoff $a$. The map from old parameters to new is the *RG transformation*.
- **Following the flow.** Iterate. The behaviour at $\lambda \gg a$ is controlled by where the parameters go after $\ln(\lambda/a)/\ln b$ steps. They usually approach a *fixed point*, and the only memory of the microscopic theory is in a few *relevant* parameters that grow under the flow.

The ultraviolet divergences of perturbative QFT are a symptom of the same structure. A loop integral that diverges as the cutoff $\Lambda \to\infty$ is sensitive to short-distance physics. Renormalisability is the statement that this sensitivity can be absorbed into the finitely many parameters that would appear in the low-energy theory anyway.

### 1.2 Mass dimensions

In natural units ($\hbar = c = 1$; [notation](../notation.md)) the action $S = \int d^dx\,\mathcal{L}$ is dimensionless. With $[x] = -1$ in mass units, the Lagrangian density has $[\mathcal{L}] = d$. The kinetic terms fix the dimensions of the fields:

$$
[\phi] = \frac{d-2}{2},\qquad [\psi] = \frac{d-1}{2},\qquad [A_\mu] = \frac{d-2}{2}.
\tag{1.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $d$ | number of spacetime dimensions (Euclidean $d$ in statistical mechanics) | dimensionless |
| $[X]$ | mass dimension of $X$: $X$ scales as (mass)$^{[X]}$ | — |
| $\phi$ | real scalar field | mass dimension $(d-2)/2$ |
| $\psi$ | Dirac field | mass dimension $(d-1)/2$ |
| $A_\mu$ | gauge field | mass dimension $(d-2)/2$ |

A term $g_{\mathcal{O}}\,\mathcal{O}$ in $\mathcal{L}$, where the operator $\mathcal{O}$ has dimension $\Delta$, needs a coupling of dimension

$$
[g_{\mathcal{O}}] = d - \Delta .
\tag{1.2}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\mathcal{O}$ | local operator built from fields and derivatives | mass dimension $\Delta$ |
| $\Delta$ | mass dimension of $\mathcal{O}$ (its engineering or classical scaling dimension) | dimensionless number |
| $g_{\mathcal{O}}$ | coupling constant multiplying $\mathcal{O}$ | mass dimension $d-\Delta$ |

In $d=4$: $m^2\phi^2$ has $[m^2] = 2$; $\lambda\phi^4$ has $[\lambda] = 0$; $e\bar\psi\gamma^\mu\psi A_\mu$ has $[e] = 0$; the Fermi interaction $(\bar\psi\psi)^2$ has $\Delta = 6$, so its coupling $G_F$ has $[G_F] = -2$; the Einstein–Hilbert term $R/(16\pi G)$ has $[G] = -2$. A coupling of negative mass dimension $-n$ is written $c/M^n$ with $c$ dimensionless. Its effects at energy $E$ are then of relative size $c\,(E/M)^n$. They are small at low energy, grow with energy, and signal that the theory breaks down near $E \sim M$. Couplings of positive dimension (masses) dominate at low energy. Dimensionless couplings are equally important at all scales, up to logarithms. These three cases (negative, positive and zero mass dimension) become the *irrelevant*, *relevant* and *marginal* operators of section 3. Equation (1.2) is the classification at the Gaussian (free) fixed point; interactions shift $\Delta$ by an *anomalous dimension*.

A geophysical comparison is worth keeping in mind. In the Earth the free parameters are elastic moduli, densities and attenuation, and their coarse-grained values come from averaging over heterogeneity. In QFT the free parameters are masses and couplings, and their measured values at a given scale come from integrating out fluctuations at shorter scales. In both cases the "bare" short-scale values are not directly observable.

## 2. Kadanoff block spins and real-space renormalisation

### 2.1 The Ising model and the block-spin idea

The Ising model is the simplest system with a continuous phase transition. Spins $s_i = \pm 1$ sit on the sites of a lattice, and the Boltzmann weight is $e^{-H/T}$ with

$$
-\frac{H}{T} = K\sum_{\langle ij\rangle} s_i s_j + h\sum_i s_i ,\qquad K = \frac{J}{T}.
\tag{2.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $s_i$ | spin on site $i$, $\pm1$ | dimensionless |
| $\langle ij\rangle$ | sum over nearest-neighbour pairs | — |
| $J$ | exchange energy ($J>0$: ferromagnet) | energy ($k_B=1$) |
| $T$ | temperature | energy |
| $K$ | reduced coupling $J/T$ | dimensionless |
| $h$ | reduced magnetic field $\mu_m B/T$, with $\mu_m$ the magnetic moment per spin | dimensionless |

A Euclidean quantum field theory in $d$ dimensions is equivalent to classical statistical mechanics in $d$ dimensions ([Module 12](../12-path-integrals/README.md)): $Z = \sum e^{-H/T}$ is a path integral $\int\mathcal{D}\phi\,e^{-S_E}$. Everything in sections 2–4 therefore applies to quantum fields.

On the square lattice in $d=2$ Onsager solved the model exactly at $h=0$. It orders below the critical coupling

$$
K_c = \tfrac12\ln\!\left(1+\sqrt2\right) = 0.440687,\qquad T_c = 2.269185\,J .
$$

- $K_c$, $T_c$: critical coupling (dimensionless) and critical temperature (units of $J$, with $k_B = 1$) of the square-lattice Ising model.

Near $K_c$ the correlation length $\xi$, the distance over which spins are correlated, diverges. Kadanoff's 1966 argument runs as follows. Group the spins into blocks of side $b$ lattice spacings and give each block a single "block spin", for example by majority rule. If $\xi \gg b$, the block spins interact through some effective coupling $K'$ (and in general a field $h'$ and many further couplings). Because the blocks are $b$ times larger,

$$
\xi(K') = \frac{\xi(K)}{b}.
\tag{2.2}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\xi$ | correlation length: $\langle s_0 s_r\rangle - \langle s\rangle^2 \sim e^{-r/\xi}$ at large $r$ | lattice spacings |
| $b$ | linear block size (rescaling factor), $b>1$ | dimensionless |
| $K'$ | coupling of the block spins | dimensionless |

The map $K \mapsto K' = R_b(K)$ is the RG transformation. A *fixed point* $K^* = R_b(K^*)$ has $\xi(K^*) = \xi(K^*)/b$, so $\xi$ is zero or infinite there. The fixed points with $\xi = 0$ are the trivial ones: $K^*=0$ (infinite temperature) and $K^*=\infty$ (zero temperature). A critical point is a fixed point with $\xi=\infty$. At a critical point the system looks statistically the same at every magnification. Figure 1 in the Computational lab shows this with real Monte Carlo configurations of the 2D Ising model, blocked twice with $b=3$. Below $T_c$ blocking pushes the configuration towards complete order, and above $T_c$ towards complete disorder. At $T_c$ the blocked pictures cannot be told apart from the original.

The free energy obeys a recursion. Summing over the short-scale degrees of freedom gives a spin-independent factor $e^{-N g(K)}$ as well as the new couplings. With $N$ sites and $N/b^d$ block spins, the free energy per site $f = -\ln Z/N$ obeys

$$
f(K) = g(K) + b^{-d} f(K').
\tag{2.3}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $f(K)$ | reduced free energy per site, $-\ln Z/N$ | dimensionless |
| $g(K)$ | smooth (analytic) contribution from the summed-out spins, per original site | dimensionless |
| $N$ | number of lattice sites | dimensionless |

The local term $g$ is analytic, because summing over a finite block of spins cannot produce a singularity. All the non-analytic behaviour at the transition sits in the homogeneous part, $f_s(K) = b^{-d} f_s(K')$. This is where scaling laws come from (section 3).

### 2.2 Exact decimation of the Ising chain

In $d=1$ the RG can be carried out exactly. Sum over every second spin of a chain with coupling $K$ ($h=0$). The sum over the spin $s_2$ between $s_1$ and $s_3$ gives

$$
\sum_{s_2=\pm1} e^{K s_2(s_1+s_3)} = 2\cosh\!\big[K(s_1+s_3)\big] \equiv A\,e^{K' s_1 s_3}.
$$

Evaluating at $s_1 = s_3$ and $s_1 = -s_3$ gives $2\cosh 2K = A e^{K'}$ and $2 = A e^{-K'}$, so

$$
K' = \tfrac12\ln\cosh 2K \quad\Longleftrightarrow\quad \tanh K' = \tanh^2 K,\qquad A = 2\sqrt{\cosh 2K}.
\tag{2.4}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $A(K)$ | spin-independent factor produced by the partial sum; $g(K) = -\tfrac12 \ln A$ in (2.3) with $b=2$ | dimensionless |

Here $b=2$. The equivalence uses $\tanh(\tfrac12\ln\cosh 2K) = (\cosh 2K-1)/(\cosh2K+1) = \tanh^2K$. The chain's correlation function is $\langle s_0 s_r\rangle = (\tanh K)^r$, so $\xi = -1/\ln\tanh K$, and (2.4) gives $\xi(K') = \xi(K)/2$ exactly, as (2.2) requires. The map has only two fixed points, $K^*=0$ and $K^*=\infty$. Every finite $K$ flows to $0$ (Figure 3(a) shows the cobweb), so the chain is disordered at every $T>0$. This is the RG form of the statement that one-dimensional systems with short-range interactions have no finite-temperature phase transition. Script 02 also recovers the exact free energy $\ln Z/N = \ln(2\cosh K)$ by summing $\ln A$ along the flow.

### 2.3 Migdal–Kadanoff bond moving

In $d\ge2$ decimation generates longer-range and multi-spin couplings, and the space of couplings has to be truncated. The Migdal–Kadanoff scheme does this crudely but transparently. On a hypercubic lattice with $b=2$, first move the bonds that would connect the decimated spins onto the bonds that survive. This strengthens each surviving bond to $b^{d-1}K$. Then decimate the one-dimensional chains this leaves:

$$
\tanh K' = \tanh^b\!\big(b^{\,d-1}K\big).
\tag{2.5}
$$

Bond moving ignores fluctuations and is exact only in $d=1$. In $d=2$ with $b=2$, (2.5) has a nontrivial fixed point at $K^* = 0.3047$ (Onsager: 0.4407). The thermal exponent from its slope (section 3) gives $\nu = 1.338$ (exact: 1). As $b\to1$ the map becomes the differential flow $dK/dl = (d-1)K + \tfrac12\sinh 2K\,\ln\tanh K$, with $l = \ln b$. Its fixed point lands *exactly* on Onsager's $K_c$, because the infinitesimal scheme respects the Kramers–Wannier self-duality of the square lattice. Its $\nu = 1.327$ is still poor. For $d = 1+\epsilon$ the fixed point sits at $K^* \approx 1/(2\epsilon)$ and $1/\nu \approx \epsilon$: $d=1$ is the *lower critical dimension* of the Ising model. Script 02 checks all of these numbers. Real-space schemes give the right qualitative picture and rough exponents. Quantitative accuracy needs the systematic momentum-space expansion of section 4, or large-scale numerics.

## 3. Fixed points, scaling and universality

### 3.1 Linearising the flow

Let $\{K_a\}$ be the full set of couplings (nearest-neighbour, next-nearest, four-spin, field, and so on), and $K_a' = R_a(\{K\})$ one RG step. Near a fixed point $K^*$, write $K_a = K_a^* + \delta K_a$ and expand:

$$
\delta K_a' = \sum_c T_{ac}\,\delta K_c ,\qquad T_{ac} = \left.\frac{\partial K_a'}{\partial K_c}\right\rvert_{K^*},\qquad
T\,\mathbf{e}_i = \Lambda_i(b)\,\mathbf{e}_i,\qquad \Lambda_i(b) = b^{\,y_i}.
\tag{3.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $K_a$, $K^*_a$ | couplings and their fixed-point values | dimensionless |
| $T_{ac}$ | linearised RG map at the fixed point | dimensionless |
| $\mathbf{e}_i$, $\Lambda_i$ | eigenvectors and eigenvalues of $T$ | dimensionless |
| $y_i$ | RG eigenvalue (scaling exponent) of direction $i$ | dimensionless |
| $u_i$ | scaling field: component of $\delta K$ along $\mathbf{e}_i$, so $u_i' = b^{y_i}u_i$ | dimensionless |

The eigenvalues must be powers of $b$. Two steps with $b_1$ and $b_2$ equal one step with $b_1 b_2$, so $\Lambda(b_1)\Lambda(b_2) = \Lambda(b_1b_2)$, and the only continuous solutions are powers. (In script 02 this is visible: Migdal–Kadanoff with different $b$ gives slightly different $y_t$, because the approximation breaks the semigroup property. An exact RG does not.) The scaling fields $u_i$ are classified by the sign of $y_i$:

- **relevant**, $y_i>0$: $u_i$ grows under coarse-graining. For the Ising model there are two, the reduced temperature $t \propto K_c - K$ with $y_t$, and the field $h$ with $y_h$;
- **irrelevant**, $y_i<0$: $u_i$ shrinks. These describe almost every detail of the microscopic model: next-nearest-neighbour couplings, lattice anisotropy, four-spin terms;
- **marginal**, $y_i = 0$: linear analysis is not enough, and the coupling changes logarithmically. This is the four-dimensional case, and it is why couplings run in particle physics.

The set of couplings that flow *into* a fixed point (all relevant fields zero) is its *critical surface*. Its codimension equals the number of relevant directions. To reach a critical point experimentally you must tune that many parameters: for a magnet, $T$ and $B$; for a fluid, $T$ and $P$.

### 3.2 Scaling laws and exponents

Apply (2.2) and (2.3) to the scaling fields. After $n$ steps, $t \to b^{n y_t} t$ and $h \to b^{n y_h} h$. Stop when $b^{n y_t}\lvert t\rvert = 1$, which is when the system has been coarse-grained to the scale of its correlation length. Then

$$
\xi(t,h) = b\,\xi\!\left(b^{y_t}t,\,b^{y_h}h\right),\qquad
f_s(t,h) = b^{-d}f_s\!\left(b^{y_t}t,\,b^{y_h}h\right),
\tag{3.2}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $t$ | reduced temperature $(T-T_c)/T_c$ (scaling field with $y_t$) | dimensionless |
| $f_s$ | singular part of the free energy per site | dimensionless |
| $y_t$, $y_h$ | thermal and magnetic RG eigenvalues | dimensionless |

so $\xi \propto \lvert t\rvert^{-1/y_t}$ and $f_s \propto \lvert t\rvert^{d/y_t}\Phi(h/\lvert t\rvert^{y_h/y_t})$, where $\Phi$ is a scaling function of one variable. Differentiating $f_s$ with respect to $t$ and $h$ gives all the standard exponents in terms of the two numbers $y_t$ and $y_h$:

$$
\nu = \frac{1}{y_t},\quad \alpha = 2-\frac{d}{y_t},\quad \beta = \frac{d-y_h}{y_t},\quad \gamma = \frac{2y_h-d}{y_t},\quad \delta = \frac{y_h}{d-y_h},\quad \eta = d+2-2y_h .
\tag{3.3}
$$

**Symbols**

| Symbol | Definition | Units |
|---|---|---|
| $\nu$ | $\xi \propto \lvert t\rvert^{-\nu}$ | dimensionless |
| $\alpha$ | specific heat $C \propto \lvert t\rvert^{-\alpha}$ | dimensionless |
| $\beta$ | order parameter $m \propto (-t)^{\beta}$ for $t<0$ | dimensionless |
| $\gamma$ | susceptibility $\chi \propto \lvert t\rvert^{-\gamma}$ | dimensionless |
| $\delta$ | $m \propto h^{1/\delta}$ at $t=0$ | dimensionless |
| $\eta$ | $\langle s_0 s_r\rangle \propto r^{-(d-2+\eta)}$ at $t = 0$ | dimensionless |

Six exponents depend on two numbers, so there are four relations: $\alpha + 2\beta + \gamma = 2$ (Rushbrooke), $\gamma = \beta(\delta - 1)$ (Widom), $\gamma = \nu(2-\eta)$ (Fisher), and $2-\alpha = d\nu$ (Josephson, or hyperscaling). Measured exponents satisfy them, which is strong evidence for the RG picture. For the 2D Ising model, $y_t = 1$ and $y_h = 15/8$ exactly, so $\nu = 1$, $\alpha = 0$ (a logarithm), $\beta = 1/8$, $\gamma = 7/4$, $\delta = 15$, $\eta = 1/4$.

**Universality.** The exponents depend only on the fixed point, so only on the eigenvalues $y_i$. They do not depend on where on the critical surface the microscopic model starts. All systems whose flows end at the same fixed point share the same exponents and the same scaling functions $\Phi$, up to the scale factors of $t$ and $h$. What decides which fixed point is reached is not detailed. It is the dimension $d$, the symmetry of the order parameter ($\mathbb{Z}_2$ for Ising, O(2) for superfluids and planar magnets, O(3) for isotropic magnets), and whether the interactions are short-ranged. The liquid–gas critical point of CO$_2$, uniaxial antiferromagnets such as FeF$_2$, and binary-liquid demixing all sit in the 3D Ising class. Irrelevant fields still matter at finite $t$: they give *corrections to scaling*, such as $\xi = \xi_0\lvert t\rvert^{-\nu}(1 + a\lvert t\rvert^{\omega\nu}+\dots)$, with $\omega = -y_{\rm irr}$ the leading irrelevant exponent.

### 3.3 Finite-size scaling

A finite system of linear size $L$ cannot have $\xi > L$. $1/L$ acts as a relevant field with eigenvalue $+1$, since it doubles when lengths are halved. Choosing $b = L$ in (3.2), an observable that diverges as $\lvert t\rvert^{-x\nu}$ in the infinite system behaves as

$$
Q(t, L) = L^{x}\,\mathcal{F}_Q\!\left(t\,L^{1/\nu}\right),
\tag{3.4}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $L$ | linear system size | lattice spacings |
| $x$ | scaling exponent of $Q$ in units of length; $x = \gamma/\nu$ for $\chi$, $-2\beta/\nu$ for $\langle m^2\rangle$ | dimensionless |
| $\mathcal{F}_Q$ | universal scaling function (up to metric factors) | dimensionless |

At $t = 0$, $\langle m^2\rangle\propto L^{-2\beta/\nu}$ and $\chi \propto L^{\gamma/\nu}$. A dimensionless ratio such as the Binder cumulant $U = 1 - \langle m^4\rangle/(3\langle m^2\rangle^2)$ has $x=0$. Curves of $U$ against $T$ for different $L$ therefore cross at $T_c$, and the slope at the crossing grows as $L^{1/\nu}$. Script 01 uses exactly these relations. It finds $\beta/\nu = 0.121\pm0.003$, $\gamma/\nu = 1.759\pm0.005$ and $1/\nu = 1.00\pm0.02$ from lattices of $8^2$ to $64^2$ (exact: $1/8$, $7/4$, $1$), locates $K_c$ to within $1\times10^{-4}$ from the Binder crossing, and collapses $\langle\lvert m\rvert\rangle L^{\beta/\nu}$ onto a single curve of $tL^{1/\nu}$ (Figure 2). Finite-size scaling is how almost all modern numerical exponents are obtained.

## 4. Wilson's renormalisation group in momentum space

### 4.1 The Landau–Ginzburg–Wilson action

Close to a critical point only long-wavelength fluctuations matter, so replace the spins by a coarse-grained field $\phi(\mathbf{x})$, the local magnetisation averaged over a block. The Euclidean action allowed by the $\phi\to-\phi$ symmetry is, to the order needed,

$$
S[\phi] = \int d^dx\,\left[\tfrac12(\nabla\phi)^2 + \tfrac12 r\,\phi^2 + \frac{u}{4!}\,\phi^4\right],\qquad
Z = \int\mathcal{D}\phi\;e^{-S[\phi]},
\tag{4.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\phi(\mathbf{x})$ | coarse-grained order parameter field, Fourier components restricted to $\lvert\mathbf{k}\rvert<\Lambda$ | mass dimension $(d-2)/2$ |
| $r$ | quadratic coefficient; $r \propto T - T_0$ in Landau theory | mass dimension 2 |
| $u$ | quartic coupling, $u>0$ | mass dimension $4-d$ |
| $\Lambda$ | ultraviolet cutoff, of order the inverse lattice spacing | mass dimension 1 |

This is the Euclidean $\phi^4$ field theory. Its Minkowski version is the $\phi^4$ theory of [Module 20](../20-interacting-fields/README.md), with $r = m^2$ and $u = \lambda$. Higher terms ($\phi^6$, $(\nabla^2\phi)^2$, $\phi^2(\nabla\phi)^2$, ...) are also present. Section 4.2 shows they are irrelevant near $d=4$.

### 4.2 The Gaussian fixed point and the upper critical dimension

Set $u = 0$. Under $\mathbf{x} = b\mathbf{x}'$, $\phi(\mathbf{x}) = b^{(2-d)/2}\phi'(\mathbf{x}')$, the gradient term is unchanged and $r' = b^2 r$, $u' = b^{4-d}u$. More generally, an operator $\phi^{n}\nabla^{2m}$ has

$$
y_{n,m} = d - n\,\frac{d-2}{2} - 2m ,
\tag{4.2}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $n$, $m$ | number of fields and of pairs of derivatives in an operator | integers |
| $y_{n,m}$ | RG eigenvalue at the Gaussian fixed point; equal to $d-\Delta$ in (1.2) | dimensionless |

so $r$ is always relevant ($y = 2$, giving mean-field $\nu = 1/2$). $u$ is relevant for $d<4$ and irrelevant for $d>4$, and $\phi^6$ is irrelevant for $d>3$. For $d>4$ the Gaussian fixed point is stable apart from the thermal direction, and mean-field (Landau) exponents are exact up to corrections. $d_c = 4$ is the *upper critical dimension*. For $d<4$ the quartic coupling grows under coarse-graining, the Gaussian fixed point is unstable, and fluctuations change the exponents. Wilson's idea was to find the new fixed point perturbatively in $\epsilon = 4-d$.

### 4.3 Integrating out a momentum shell

Split $\phi = \phi_< + \phi_>$, where $\phi_<$ has $\lvert\mathbf{k}\rvert < \Lambda/b$ and $\phi_>$ has $\Lambda/b<\lvert\mathbf{k}\rvert<\Lambda$. The effective action for the slow modes is defined by

$$
e^{-S'[\phi_<]} = \int\mathcal{D}\phi_>\;e^{-S[\phi_<+\phi_>]} .
\tag{4.3}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\phi_<$, $\phi_>$ | slow (kept) and fast (shell) modes | as $\phi$ |
| $S'$ | effective (Wilsonian) action of the slow modes | dimensionless |

This is the field-theory version of summing over the spins inside a block. Write $S = S_0[\phi_<] + S_0[\phi_>] + S_I[\phi_<+\phi_>]$, with $S_0$ quadratic. Then $S' = S_0[\phi_<] + \langle S_I\rangle_> - \tfrac12\big(\langle S_I^2\rangle_> - \langle S_I\rangle_>^2\big) + \dots$, where $\langle\cdot\rangle_>$ is a Gaussian average over the shell with propagator $G_>(k) = 1/(k^2+r)$. This is the cumulant expansion. The diagrams are Feynman diagrams whose internal lines are restricted to the shell.

*First cumulant.* Expanding $(\phi_<+\phi_>)^4$, the term $6\phi_<^2\phi_>^2$ averages to $6\phi_<^2\int_> G_>$. The $u/4!$ prefactor then turns this into a mass shift, $\tfrac12\delta r\,\phi_<^2$ with $\delta r = \tfrac{u}{2}\int_>\frac{d^dk}{(2\pi)^d}\frac{1}{k^2+r}$. This is the tadpole diagram.

*Second cumulant.* The connected average of two $6\phi_<^2\phi_>^2$ vertices contracts the four fast fields in two ways and leaves $\phi_<^4$ times $\int_>G_>^2$. External momenta are neglected, which only drops higher-derivative, irrelevant terms. The result is $-\tfrac12\cdot 36\cdot (u/4!)^2\cdot 2\int_> G_>^2\,\phi_<^4 = -\tfrac{u^2}{16}\int_>G_>^2\,\phi_<^4$. Written as $\delta u\,\phi_<^4/4!$, this gives $\delta u = -\tfrac32 u^2\int_>\frac{d^dk}{(2\pi)^d}\frac{1}{(k^2+r)^2}$. This counts the $s$, $t$ and $u$ channels of the one-loop bubble at zero momentum.

At one loop the tadpole does not depend on external momentum, so the gradient term gets no correction and $\eta = 0$ at this order. Now rescale, $\mathbf{k} = \mathbf{k}'/b$ and $\phi_< = b^{(2-d)/2}\phi'$, so that the cutoff returns to $\Lambda$. For an infinitesimal step $b = e^{\delta l}$ the shell integral is $\int_>\frac{d^dk}{(2\pi)^d}F(k) = K_d\Lambda^d F(\Lambda)\,\delta l$. Introduce the dimensionless couplings

$$
\bar r = \frac{r}{\Lambda^2},\qquad \bar u = K_d\,\Lambda^{d-4}\,u,\qquad K_d = \frac{S_{d-1}}{(2\pi)^d} = \frac{2}{(4\pi)^{d/2}\Gamma(d/2)},
\tag{4.4}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\bar r$, $\bar u$ | couplings measured in units of the cutoff | dimensionless |
| $K_d$ | area of the unit sphere in $d$ dimensions divided by $(2\pi)^d$; $K_4 = 1/(8\pi^2)$, $K_3 = 1/(2\pi^2)$ | dimensionless |
| $S_{d-1}$ | area of the unit sphere $S^{d-1}$ | dimensionless |
| $l$ | RG "time", $l = \ln b$: the log of the length rescaling | dimensionless |

and the flow equations are

$$
\frac{d\bar r}{dl} = 2\bar r + \frac{\bar u}{2(1+\bar r)},\qquad
\frac{d\bar u}{dl} = \epsilon\,\bar u - \frac{3\bar u^2}{2(1+\bar r)^2},\qquad \epsilon = 4-d .
\tag{4.5}
$$

The first term of each equation is the rescaling (4.2) and the second is the shell integral. The flow runs towards long wavelengths.

### 4.4 The Wilson–Fisher fixed point and the $\epsilon$ expansion

Setting the right-hand sides of (4.5) to zero gives two fixed points: the Gaussian one $(0,0)$, and

$$
\bar u^* = \frac{2\epsilon}{3}(1+\bar r^*)^2,\qquad \bar r^* = -\frac{\epsilon}{6+\epsilon} = -\frac{\epsilon}{6} + O(\epsilon^2).
\tag{4.6}
$$

This is the *Wilson–Fisher fixed point*. For $\epsilon>0$ it lies at positive $\bar u^*$, of order $\epsilon$, so perturbation theory is controlled when $\epsilon$ is small. Linearising (4.5) about it to first order in $\epsilon$:

$$
\frac{d}{dl}\begin{pmatrix}\delta\bar r\\ \delta\bar u\end{pmatrix} =
\begin{pmatrix} 2-\epsilon/3 & 1/2\\ O(\epsilon^2) & -\epsilon\end{pmatrix}
\begin{pmatrix}\delta\bar r\\ \delta\bar u\end{pmatrix}
\;\;\Rightarrow\;\; y_t = 2-\frac{\epsilon}{3},\quad y_u = -\epsilon .
$$

The top-left entry is $2 - \bar u^*/2$ and the bottom-right is $\epsilon - 3\bar u^*$. So $\nu = 1/y_t = \tfrac12 + \tfrac{\epsilon}{12} + O(\epsilon^2)$. The quartic coupling has become *irrelevant* at the new fixed point ($y_u = -\epsilon<0$; this is the correction-to-scaling exponent $\omega = \epsilon$ at this order). A model starting from any $u_0>0$ is therefore drawn to the same fixed point: this is universality, derived. Figure 3(c) shows the flow in $d=3$. Figure 3(d) shows the exponent being *measured* from two very different bare couplings, $\bar u_0 = 0.2$ and $1.5$. Both give $\nu = 0.527$, the value of the truncated flow (4.5) at $\epsilon = 1$.

The magnetic exponent needs the momentum dependence of the two-loop self-energy. The result for the $n$-component O($n$) model, to the orders known in closed form here, is

$$
\nu = \frac12 + \frac{n+2}{4(n+8)}\epsilon + \frac{(n+2)(n^2+23n+60)}{8(n+8)^3}\epsilon^2 + O(\epsilon^3),\qquad
\eta = \frac{n+2}{2(n+8)^2}\epsilon^2 + O(\epsilon^3).
\tag{4.7}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $n$ | number of components of the order parameter; $n=1$ Ising, $n=2$ XY / superfluid, $n=3$ Heisenberg | integer |
| $\epsilon$ | $4-d$ | dimensionless |

For Ising ($n=1$), $\nu = \tfrac12 + \tfrac{\epsilon}{12} + \tfrac{7\epsilon^2}{162}$ and $\eta = \epsilon^2/54$. The series is asymptotic, not convergent; [Module 07](../07-approximation-methods/README.md) explains why perturbation series in field theory generically diverge. Resummed to five or six loops it gives the 3D exponents to a few parts in $10^3$. The most precise values now come from the conformal bootstrap: $\nu = 0.629971(4)$ and $\eta = 0.0362978(20)$ for 3D Ising (Kos, Poland, Simmons-Duffin and Vichi 2016). Worked example 1 compares the orders of the expansion with these numbers.

The truncated flow (4.5) at $\epsilon = 1$ gives $\nu = 0.527$, worse than the strict $O(\epsilon)$ result $0.583$. Equation (4.5) keeps some higher-order terms in $\epsilon$ but not all of them. Only a consistent expansion in $\epsilon$ is meaningful, and it is a warning against taking any truncated flow too literally.

Two further lessons. First, the *bare* parameters $\bar r_0$ and $\bar u_0$ (the couplings at the starting cutoff, $l=0$) are not universal and never appear in the exponents. They do set *where* the critical point is: the critical surface $\bar r_c(\bar u_0)$ in Figure 3(c) is the analogue of $T_c$, which is not universal. Second, the flow equation for $\bar u$ at $\epsilon = 0$ is $d\bar u/dl = -\tfrac32\bar u^2$. With $l = \ln(\Lambda_0/\mu)$ and $\bar u = \lambda/(8\pi^2)$ this is exactly the one-loop $\beta$ function of $\phi^4$ derived by a completely different route in the next section.

## 5. Renormalised perturbation theory and running couplings

### 5.1 Counterterms and a renormalisation scale

In particle physics we want the theory in $d=4$ with the cutoff sent to infinity, or removed by dimensional regularisation. Start from the bare Lagrangian of $\phi^4$ theory, $\mathcal{L} = \tfrac12(\partial\phi_0)^2 - \tfrac12 m_0^2\phi_0^2 - \tfrac{\lambda_0}{4!}\phi_0^4$, and rescale $\phi_0 = Z^{1/2}\phi$:

$$
\mathcal{L} = \tfrac12(\partial\phi)^2 - \tfrac12 m^2\phi^2 - \frac{\lambda}{4!}\phi^4
  + \tfrac12\delta_Z(\partial\phi)^2 - \tfrac12\delta_m\phi^2 - \frac{\delta_\lambda}{4!}\phi^4 .
\tag{5.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\phi_0$, $m_0$, $\lambda_0$ | bare field, mass and coupling | mass dimension 1, 1, 0 |
| $\phi$, $m$, $\lambda$ | renormalised field, mass and coupling | mass dimension 1, 1, 0 |
| $Z$ | field-strength renormalisation, $\delta_Z = Z-1$ | dimensionless |
| $\delta_m$, $\delta_\lambda$ | mass and coupling counterterms, $\delta_m = Z m_0^2 - m^2$, $\delta_\lambda = Z^2\lambda_0 - \lambda$ | mass dimension 2, 0 |

The counterterms are fixed, order by order, by *renormalisation conditions*: definitions of $m$ and $\lambda$ in terms of measurable amplitudes at a chosen kinematic point. For the $2\to2$ amplitude, the one-loop result ([Module 20](../20-interacting-fields/README.md); Peskin and Schroeder §10.2) is

$$
\mathcal{M}(s,t,u) = -\lambda - \frac{\lambda^2}{32\pi^2}\sum_{p^2 = s,t,u}\int_0^1 dx\,\left[\ln\frac{\Lambda_{\rm UV}^2}{m^2 - x(1-x)p^2} + c\right] - \delta_\lambda ,
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\mathcal{M}$ | invariant $2\to2$ amplitude | dimensionless |
| $s,t,u$ | Mandelstam invariants | mass dimension 2 |
| $\Lambda_{\rm UV}$ | regulator (cutoff, or $\mu e^{1/\epsilon}$-type combination in dimensional regularisation) | mass dimension 1 |
| $c$ | regulator-dependent constant | dimensionless |

Each channel diverges logarithmically. The divergence does not depend on $s,t,u$, so one constant $\delta_\lambda$ removes it. For a massless theory, or at energies far above $m$, the natural condition defines $\lambda$ at a spacelike point $s=t=u=-\mu^2$: $\mathcal{M}(-\mu^2,-\mu^2,-\mu^2) \equiv -\lambda(\mu)$. Then, for $\lvert s\rvert,\lvert t\rvert,\lvert u\rvert \gg m^2$,

$$
\mathcal{M}(s,t,u) = -\lambda(\mu) - \frac{\lambda(\mu)^2}{32\pi^2}\left[\ln\frac{-s}{\mu^2} + \ln\frac{-t}{\mu^2} + \ln\frac{-u}{\mu^2}\right] + O(\lambda^3).
\tag{5.2}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\mu$ | renormalisation scale: the momentum at which $\lambda$ is defined | mass dimension 1 |
| $\lambda(\mu)$ | renormalised coupling defined at scale $\mu$ | dimensionless |

The cutoff has gone. What replaces it is an arbitrary scale $\mu$, and the coupling is now a *function* of the scale at which it is defined. The physical amplitude cannot depend on this choice: $d\mathcal{M}/d\ln\mu = 0$. Applied to (5.2), this gives $-d\lambda/d\ln\mu + 6\lambda^2/(32\pi^2) = 0$, so

$$
\beta(\lambda) \equiv \mu\frac{d\lambda}{d\mu} = \frac{3\lambda^2}{16\pi^2} + O(\lambda^3).
\tag{5.3}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\beta(\lambda)$ | beta function: rate of change of the coupling with $\ln\mu$ | dimensionless |

Compare (4.5) at $\epsilon=0$ and $\bar r = 0$: $d\bar u/dl = -\tfrac32\bar u^2$ with $\bar u = \lambda/(8\pi^2)$ and $dl = -d\ln\mu$ gives $d\lambda/d\ln\mu = 3\lambda^2/(16\pi^2)$. The Wilsonian coarse-graining and the continuum renormalisation scale are the same object viewed from opposite ends. Wilson lowers the cutoff and watches the couplings change. In the continuum we keep the cutoff infinite and ask how the coupling must change with the scale at which it is defined.

### 5.2 The Callan–Symanzik equation

The bare $n$-point functions $G_0^{(n)}$ depend on $\lambda_0$, $m_0$ and the regulator, but not on $\mu$. The renormalised ones are $G^{(n)} = Z^{-n/2}G_0^{(n)}$. Differentiating $G_0^{(n)} = Z^{n/2}G^{(n)}(p;\lambda(\mu),m(\mu),\mu)$ with respect to $\ln\mu$ at fixed bare parameters, and setting the result to zero, gives

$$
\left[\mu\frac{\partial}{\partial\mu} + \beta(\lambda)\frac{\partial}{\partial\lambda} + \beta_m\,\frac{\partial}{\partial m} + n\,\gamma(\lambda)\right]G^{(n)}(p_1,\dots,p_n;\lambda,m,\mu) = 0,
\qquad \gamma = \tfrac12\,\mu\frac{\partial\ln Z}{\partial\mu},
\tag{5.4}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $G^{(n)}$ | renormalised $n$-point Green's function | depends on $n$ |
| $\gamma(\lambda)$ | anomalous dimension of the field | dimensionless |
| $\beta_m$ | $\mu\,dm/d\mu$ | mass dimension 1 |

This is the Callan–Symanzik (renormalisation-group) equation. Its content follows from dimensional analysis combined with (5.4). In a massless theory $G^{(2)}(p) = (i/p^2)\,\mathcal{G}(-p^2/\mu^2,\lambda)$. Rescaling $p\to sp$ is equivalent to rescaling $\mu\to\mu/s$, and (5.4) then integrates to

$$
G^{(2)}(p) = \frac{i}{p^2}\,\mathcal{G}\big(1,\bar\lambda(p)\big)\exp\!\left[-2\int_{\mu}^{\sqrt{-p^2}}\gamma\big(\bar\lambda(\mu')\big)\,\frac{d\mu'}{\mu'}\right],
\qquad \frac{d\bar\lambda(p)}{d\ln p} = \beta(\bar\lambda).
\tag{5.5}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\bar\lambda(p)$ | running coupling: solution of the $\beta$-function equation with $\bar\lambda(\mu) = \lambda$ | dimensionless |

Two consequences. First, large logarithms $\lambda^k\ln^k(p/\mu)$, which ruin fixed-order perturbation theory far from $\mu$, are resummed by evaluating the coupling at the scale of the process. Second, at a fixed point $\beta(\lambda^*)=0$ the correlator is a pure power, $G^{(2)}\propto (p^2)^{-1+\gamma(\lambda^*)}$, so the field acquires the scaling dimension $(d-2)/2+\gamma^*$ instead of its classical value $(d-2)/2$. This is the anomalous dimension, and in the critical-phenomena language $\eta = 2\gamma^*$. In $\phi^4$ theory $\gamma = \lambda^2/(12(16\pi^2)^2)$ at two loops. At the Wilson–Fisher coupling $\lambda^* = 16\pi^2\epsilon/3$ (the zero of $\beta = -\epsilon\lambda + 3\lambda^2/16\pi^2$ in $d=4-\epsilon$) this gives $\eta = \epsilon^2/54$, in agreement with (4.7).

### 5.3 Landau poles

Integrating (5.3):

$$
\lambda(\mu) = \frac{\lambda(\mu_0)}{1 - \dfrac{3\lambda(\mu_0)}{16\pi^2}\ln\dfrac{\mu}{\mu_0}} .
\tag{5.6}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\mu_0$ | reference scale at which the coupling is known | mass dimension 1 |

The coupling grows logarithmically with energy and formally diverges at $\mu_L = \mu_0\exp[16\pi^2/(3\lambda(\mu_0))]$, the *Landau pole*. Long before that, perturbation theory has failed. The pole means that $\phi^4$ theory in $d=4$ cannot be defined with an infinite cutoff unless $\lambda = 0$ at all scales. Lattice studies support this "triviality". The theory is perfectly sensible as an EFT with a cutoff below $\mu_L$. In the Wilsonian language, the Gaussian fixed point is IR-attractive in $d=4$ along the $\lambda$ direction (marginally irrelevant), and there is no UV fixed point to define the continuum limit.

### 5.4 QED: screening and the running of $\alpha$

In QED the Ward identity makes the charge renormalisation depend only on the photon field strength, $e_0 = Z_3^{-1/2}e$. The one-loop vacuum polarisation of a Dirac fermion of charge $Qe$ ([Module 21](../21-qed/README.md)) gives

$$
\beta(e) = \frac{e^3}{12\pi^2}\sum_f N_c^f Q_f^2,\qquad
\mu\frac{d\alpha}{d\mu} = \frac{2\alpha^2}{3\pi}\sum_f N_c^f Q_f^2 ,
\tag{5.7}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $e$ | electric charge (Heaviside–Lorentz), $\alpha = e^2/4\pi$ | dimensionless |
| $Q_f$ | charge of fermion $f$ in units of $e$ | dimensionless |
| $N_c^f$ | number of colours of $f$ (3 for quarks, 1 for leptons) | dimensionless |

The sum runs over fermions lighter than $\mu$. Its solution, for a single unit-charge fermion,

$$
\frac{1}{\alpha(\mu)} = \frac{1}{\alpha(\mu_0)} - \frac{2}{3\pi}\ln\frac{\mu}{\mu_0},
\tag{5.8}
$$

describes *screening*. Virtual pairs polarise the vacuum like a dielectric, so a probe at shorter distance sees more of the bare charge. Classical wave propagation offers no close analogue: here the polarisable "medium" is the vacuum's own fluctuations, and its response grows logarithmically without limit as the probe scale shrinks.

The precise statement is in terms of the renormalised vacuum polarisation in the on-shell scheme. At spacelike momentum transfer $q^2 = -Q^2<0$, the effective coupling is $\alpha_{\rm eff}(Q) = \alpha/[1-\Pi(Q^2)]$ with

$$
\Pi(Q^2) = \frac{2\alpha}{\pi}\int_0^1 dx\,x(1-x)\,\ln\!\left[1 + \frac{x(1-x)Q^2}{m^2}\right]
\;\longrightarrow\;
\begin{cases}
\dfrac{\alpha}{15\pi}\dfrac{Q^2}{m^2}, & Q\ll m,\\[2ex]
\dfrac{\alpha}{3\pi}\left[\ln\dfrac{Q^2}{m^2} - \dfrac53\right], & Q\gg m .
\end{cases}
\tag{5.9}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\Pi(Q^2)$ | renormalised one-loop vacuum polarisation, $\Pi(0)=0$ | dimensionless |
| $Q$ | spacelike momentum transfer, $Q^2 = -q^2$ | mass dimension 1 |
| $m$ | mass of the fermion in the loop | mass dimension 1 |
| $\alpha$ | $\alpha(0) = 1/137.036$, the Thomson-limit coupling | dimensionless |

The small-$Q$ limit is the Uehling term that contributes $-27$ MHz to the hydrogen $2S$ Lamb shift ([Module 21](../21-qed/README.md)). It shows *decoupling*: a fermion much heavier than the momentum transfer contributes only power-suppressed effects (Appelquist and Carazzone 1975). The large-$Q$ limit is the logarithmic running (5.8). The crossover is smooth, at $Q \approx m e^{5/6}$. Electrons, muons and taus give $\Delta\alpha_{\rm lep}(m_Z) = 0.0314$ at one loop (0.03150 at three loops). Hadrons, which must be taken from $e^+e^-\to$ hadrons data through a dispersion relation because QCD is non-perturbative at low $Q$, add about $0.0276$. Together, $\alpha(m_Z)^{-1} \approx 137.036\,(1 - 0.0315 - 0.0276) = 128.9$. The running is measured: the effective coupling extracted from Bhabha scattering at LEP rose with $Q$ as predicted.

With the electron alone, (5.8) has a Landau pole at $\ln(\mu/m_e) = 3\pi/(2\alpha) = 646$, that is $\mu\sim10^{277}$ GeV. This is absurdly far above the Planck scale $1.2\times10^{19}$ GeV, where gravity must be included anyway. QED is therefore a perfectly good EFT. Like $\phi^4$, it is believed not to exist as a strictly continuum theory on its own.

### 5.5 QCD: asymptotic freedom and dimensional transmutation

For an SU(3) gauge theory with $n_f$ quark flavours (derived in [Module 23](../23-gauge-theories/README.md); quoted here),

$$
\beta(g) = -\frac{g^3}{16\pi^2}\,b_0,\qquad
\mu\frac{d\alpha_s}{d\mu} = -\frac{b_0}{2\pi}\alpha_s^2 - \frac{b_1}{8\pi^2}\alpha_s^3 + \dots,\qquad
b_0 = 11 - \tfrac23 n_f,\quad b_1 = 102 - \tfrac{38}{3}n_f .
\tag{5.10}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $g$, $\alpha_s = g^2/4\pi$ | strong coupling | dimensionless |
| $n_f$ | number of quark flavours lighter than $\mu$ | integer |
| $b_0$, $b_1$ | one- and two-loop coefficients (scheme-independent for a mass-independent scheme) | dimensionless |

The $11$ comes from gluon self-interaction and has the opposite sign to the fermion loop: *antiscreening*. With $n_f\le16$, $b_0>0$ and the coupling *decreases* at high energy. This is asymptotic freedom (Gross and Wilczek 1973; Politzer 1973). The one-loop solution can be written without reference to any input coupling:

$$
\alpha_s(\mu) = \frac{2\pi}{b_0\ln(\mu/\Lambda_{\rm QCD})},\qquad
\Lambda_{\rm QCD} = \mu\,\exp\!\left[-\frac{2\pi}{b_0\,\alpha_s(\mu)}\right].
\tag{5.11}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\Lambda_{\rm QCD}$ | QCD scale: RG-invariant mass at which the one-loop coupling diverges | mass dimension 1 |

The classical Lagrangian of massless QCD has no dimensionful parameter. The quantum theory has one, $\Lambda_{\rm QCD}$. It is generated by the need to define the coupling at some scale, and it is RG-invariant: $d\Lambda_{\rm QCD}/d\mu = 0$ follows directly from (5.10), and script 04 checks it. This is *dimensional transmutation*. A dimensionless coupling has been traded for a mass. In the limit of massless quarks every hadron mass is a pure number times $\Lambda_{\rm QCD}$. Most of the proton mass, and hence of the mass of the rocks you study, has this origin. The Higgs-generated quark masses account for only of order 10 % of it. The pole at $\mu = \Lambda$ is not physical. It marks where perturbation theory fails and confinement sets in, and it has to be handled non-perturbatively, for example on the lattice.

Numbers (script 04): from $\alpha_s(m_Z) = 0.1180$ (PDG 2024 world average, about 1 % uncertainty), two-loop running with flavour thresholds gives $\alpha_s(m_\tau) = 0.313$, $\alpha_s(1\ \text{TeV}) = 0.087$ and $\alpha_s(10\ \text{TeV}) = 0.069$. The one-loop $\Lambda^{(5)} = 88$ MeV differs from the four-loop $\overline{\rm MS}$ value of about 0.2 GeV. $\Lambda$ is scheme- and order-dependent, while $\alpha_s$ at a fixed high scale is not, to the order computed.

## 6. Effective field theory

### 6.1 Power counting

Suppose new physics sits at a mass scale $M$, and we work at energies $E\ll M$. The most general local Lagrangian consistent with the symmetries of the light fields is

$$
\mathcal{L}_{\rm eff} = \mathcal{L}_{\Delta\le4} + \sum_{i}\frac{c_i}{M^{\Delta_i-4}}\,\mathcal{O}_i ,
\tag{6.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\mathcal{L}_{\Delta\le4}$ | operators of dimension at most 4 (masses, renormalisable couplings) | mass dimension 4 |
| $\mathcal{O}_i$ | local operator of dimension $\Delta_i>4$ | mass dimension $\Delta_i$ |
| $c_i$ | dimensionless Wilson coefficient, $O(1)$ for strong coupling or $O(g^2/16\pi^2)$, $O(g^2)$ for weak coupling | dimensionless |
| $M$ | scale of the heavy physics | mass dimension 1 |

An operator of dimension $\Delta$ contributes to a low-energy amplitude at relative order $(E/M)^{\Delta-4}$. To reach a given accuracy one keeps finitely many operators. The theory has infinitely many parameters, but only finitely many at each order, so it is as predictive as a renormalisable theory at that accuracy. Loops are consistent with this counting. In dimensional regularisation a loop with an insertion of $\mathcal{O}_i$ produces divergences proportional to operators of the same or higher dimension, absorbed by their coefficients. These coefficients then run, which resums logarithms $\ln(M/E)$. A hard cutoff can produce terms like $\Lambda^2/M^2$ that seem to violate the counting, but they are absorbed into lower-order coefficients and are not physical.

This is the Wilsonian classification (4.2) read in reverse. Irrelevant operators ($\Delta>4$) are exactly the non-renormalisable interactions. Their effects shrink at low energy, which is why the world at accessible energies is described by renormalisable theories, plus small corrections.

### 6.2 Matching and decoupling

An EFT is constructed by *matching*. Compute the same low-energy observable in the full theory and in the EFT, expand in $E/M$, and choose the $c_i$ so that the two agree at a matching scale $\mu\sim M$. Then use the RG equations of the EFT to run the $c_i$ down to $\mu\sim E$. Matching at $\mu \sim M$ avoids large logs in the matching calculation, and running resums them.

In a mass-independent scheme such as $\overline{\rm MS}$, decoupling is not automatic. A heavy fermion still contributes $\ln(\mu^2/m^2)$ to the running for $\mu\ll m$, which is large. The cure is to remove it explicitly below $\mu\approx m$, with a matching condition on the couplings. The step-function thresholds in Figure 5(a) do this for QED, and they reproduce the smooth on-shell result (5.9) away from the thresholds.

### 6.3 Fermi theory as the EFT of the weak interaction

Muon decay $\mu^-\to\nu_\mu e^-\bar\nu_e$ proceeds by $W$ exchange. Each vertex is $-i\frac{g}{\sqrt2}\gamma^\mu P_L$, with $P_L = \tfrac12(1-\gamma^5)$, and the $W$ propagator is $-i(\eta_{\mu\nu}-q_\mu q_\nu/m_W^2)/(q^2-m_W^2)$. For $q^2\ll m_W^2$ (in muon decay, $q^2\le m_\mu^2 = 1.7\times10^{-6}\,m_W^2$), expand the propagator:

$$
\frac{1}{q^2-m_W^2} = -\frac{1}{m_W^2}\left(1 + \frac{q^2}{m_W^2} + \frac{q^4}{m_W^4}+\dots\right).
\tag{6.2}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $g$ | SU(2) weak gauge coupling | dimensionless |
| $m_W$ | $W$ mass, 80.37 GeV | mass dimension 1 |
| $q$ | four-momentum carried by the $W$ | mass dimension 1 |
| $P_L$ | left-handed projector | dimensionless |

The leading term is a point interaction, a dimension-6 four-fermion operator:

$$
\mathcal{L}_{\rm Fermi} = -\frac{G_F}{\sqrt2}\big[\bar\nu_\mu\gamma^\mu(1-\gamma^5)\mu\big]\big[\bar e\gamma_\mu(1-\gamma^5)\nu_e\big],\qquad
\frac{G_F}{\sqrt2} = \frac{g^2}{8m_W^2} .
\tag{6.3}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $G_F$ | Fermi constant, $1.1663788\times10^{-5}\ \text{GeV}^{-2}$ | mass dimension $-2$ |
| $\mu$, $e$, $\nu_\mu$, $\nu_e$ | Dirac fields of the muon, electron and neutrinos | mass dimension 3/2 |

The factor $g^2/8$ is $(g/\sqrt2)^2$ times $(1/2)^2$ from writing $P_L$ as $(1-\gamma^5)/2$ at each vertex. The next term in (6.2) gives dimension-8 operators with two derivatives, suppressed by $q^2/m_W^2$. Figure 5(c) shows the truncation error falling as $(q^2/m_W^2)^1$ and $(q^2/m_W^2)^2$ for the two truncations.

Fermi theory predicts its own breakdown. The cross-section of $\nu_\mu e^-\to\mu^-\nu_e$ computed from (6.3) is $\sigma = G_F^2 s/\pi$ (for $s\gg m_\mu^2$), which grows without bound. The process is pure $s$-wave, since both incoming particles are left-handed and the total $J_z$ is zero along the beam. Partial-wave unitarity bounds the inelastic $J=0$ cross-section for this helicity state by $\pi/k^2 = 4\pi/s$, while (6.3) gives $2G_F^2s/\pi$ (twice the spin-averaged value, since only one of the two electron helicities participates). The bound is violated above

$$
\sqrt{s} = \left(\frac{\sqrt2\,\pi}{G_F}\right)^{1/2} \approx 620\ \text{GeV}.
\tag{6.4}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $s$ | square of the centre-of-mass energy | mass dimension 2 |
| $k$ | centre-of-mass momentum, $k=\sqrt{s}/2$ | mass dimension 1 |

New physics had to appear below this scale. It did: the $W$ at 80 GeV, discovered in 1983, half a century after Fermi wrote down (6.3) in 1934. The pattern recurs: the energy at which an EFT's irrelevant couplings would violate unitarity is an upper bound on where new degrees of freedom must appear.

### 6.4 Euler–Heisenberg: integrating out the electron

For photons of energy $\omega\ll m_e$, the electron can be integrated out. Gauge invariance, Lorentz invariance, and C and P allow only $F_{\mu\nu}F^{\mu\nu} = -2(\mathbf{E}^2-\mathbf{B}^2)$ and $F_{\mu\nu}\tilde F^{\mu\nu} = -4\,\mathbf{E}\cdot\mathbf{B}$, in even combinations. The leading terms are dimension 8, and matching to the one-loop electron box gives (Heisenberg and Euler 1936; Heaviside–Lorentz units)

$$
\mathcal{L}_{\rm EH} = \tfrac12(\mathbf{E}^2-\mathbf{B}^2) + \frac{2\alpha^2}{45\,m_e^4}\Big[(\mathbf{E}^2-\mathbf{B}^2)^2 + 7(\mathbf{E}\cdot\mathbf{B})^2\Big] + \dots
\tag{6.5}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\mathbf{E}$, $\mathbf{B}$ | electric and magnetic fields | mass dimension 2 |
| $m_e$ | electron mass, 0.511 MeV | mass dimension 1 |

The expansion parameter is the field over the critical field $E_c = m_e^2/e$, which is $1.32\times10^{18}$ V/m in SI (equivalently $B_c = 4.41\times10^9$ T), together with $\omega/m_e$. The theory is nonlinear: light scatters off light. By dimensional analysis the low-energy cross-section must scale as $\alpha^4\omega^6/m_e^8$. The coefficient is $973/(10125\pi)$ for unpolarised photons with centre-of-mass energy $\omega$ each, which gives $7\times10^{-66}\ \text{cm}^2$ for 1 eV photons. Light-by-light scattering was observed by ATLAS in ultra-peripheral Pb–Pb collisions (evidence 2017, observation 2019), at photon energies of several GeV, where the full box diagram rather than (6.5) applies. A static magnetic field makes the vacuum birefringent (worked example 4).

### 6.5 Chiral perturbation theory (outline)

Below about 1 GeV the degrees of freedom of QCD are not quarks and gluons but pions. They are the pseudo-Goldstone bosons of chiral symmetry breaking, SU(2)$_L\times$SU(2)$_R\to$ SU(2)$_V$. The EFT is written in terms of $U = \exp(i\pi^a\tau^a/f)$, and symmetry fixes the leading Lagrangian up to two constants:

$$
\mathcal{L}_2 = \frac{f^2}{4}\operatorname{Tr}\!\left(\partial_\mu U\,\partial^\mu U^\dagger\right) + \frac{f^2 m_\pi^2}{4}\operatorname{Tr}\!\left(U + U^\dagger\right).
\tag{6.6}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\pi^a$ | pion fields, $a = 1,2,3$ | mass dimension 1 |
| $\tau^a$ | Pauli matrices in isospin space | dimensionless |
| $f$ | pion decay constant, $\approx 92$ MeV | mass dimension 1 |
| $m_\pi$ | pion mass, $\approx 139.6$ MeV (charged) | mass dimension 1 |

The expansion is in derivatives and pion masses over $4\pi f\approx 1.2$ GeV, which is where pion loops become as large as tree graphs. Weinberg's power counting gives the chiral order $D = 2 + 2L + \sum_i(d_i-2)$ for a diagram with $L$ loops and vertices with $d_i$ derivatives or mass insertions. One-loop graphs are therefore order $p^4$, and their divergences are absorbed by the $O(p^4)$ low-energy constants of Gasser and Leutwyler (seven for two flavours, ten for three). Expanding (6.6) to four pion fields predicts the $I=0$ $\pi\pi$ $s$-wave scattering length, $a_0^0 = 7m_\pi^2/(32\pi f^2) = 0.159$ (Weinberg 1966). The two-loop chiral prediction is $0.220\pm0.005$, which agrees with the value extracted from kaon decays. The low-energy constants are fitted, or computed on the lattice, and the same Lagrangian then predicts many processes.

### 6.6 The Standard Model as an EFT: SMEFT (outline)

If new physics lies at $\Lambda\gg v = 246$ GeV, its low-energy effects are (6.1) with the Standard Model as $\mathcal{L}_{\Delta\le4}$. At dimension 5 there is exactly one operator (Weinberg 1979), $(\bar L^c\tilde H^*)(\tilde H^\dagger L)$ schematically. After symmetry breaking it gives Majorana neutrino masses $m_\nu\sim c\,v^2/\Lambda$. For $m_\nu\approx 0.05$ eV and $c\sim1$, $\Lambda\sim10^{15}$ GeV: neutrino masses are small because the operator is irrelevant. At dimension 6 there are 59 independent baryon-number-conserving operators for one generation (Grzadkowski, Iskrzyński, Misiak and Rosiek 2010), or 2499 real parameters with three generations, plus baryon-number-violating ones that mediate proton decay. Global fits to LHC, electroweak and flavour data constrain their coefficients. This is now the standard language for searching for new physics indirectly, because it is model-independent at a given order.

### 6.7 Renormalisability reinterpreted

The old view held that only renormalisable theories make sense, since otherwise infinitely many counterterms are needed. The modern view (Wilson; Weinberg; Polchinski 1984):

- Every theory is an EFT with some cutoff. Non-renormalisable terms are present but suppressed by powers of $E/M$.
- Renormalisable theories are what you see at energies far below every heavy threshold. That the Standard Model is renormalisable is evidence that new physics is heavy, not evidence that it is absent.
- Non-renormalisable theories are predictive to any finite order in $E/M$. What they cannot do is describe physics at $E\gtrsim M$, and that is a property of every theory except one valid to arbitrarily short distances.
- A theory can be valid to arbitrarily short distances only if its couplings approach a UV fixed point: the Gaussian one (asymptotic freedom, as in QCD) or an interacting one ("asymptotic safety", conjectured for gravity, with no proof).

## 7. Naturalness: the hierarchy and cosmological-constant problems

### 7.1 Relevant operators require tuning

In section 4 the mass term $r$ is relevant. To get a correlation length $\xi\gg a$ you must place the bare parameters within $\delta r\sim\Lambda^2(a/\xi)^{1/\nu}$ of the critical surface. For a magnet that means adjusting the temperature. In particle physics the Higgs mass parameter is, apart from the vacuum energy (section 7.2), the only relevant operator in the Standard Model with no symmetry protecting it, and it is set by nature, not by an experimenter.

't Hooft's criterion (1980) of *technical naturalness*: a parameter may be small without fine tuning if setting it to zero enlarges the symmetry. Then radiative corrections are proportional to the parameter itself. Fermion masses qualify (chiral symmetry), with $\delta m_f\propto m_f\ln(\Lambda/m_f)$; gauge-boson masses qualify (gauge symmetry). A scalar mass does not. Any heavy particle of mass $M$ that couples to the Higgs shifts its mass by $\delta m_H^2\sim (\kappa/16\pi^2)M^2$, where $\kappa$ is the relevant coupling. With a cutoff as a stand-in for heavy physics, the top-quark loop gives

$$
\delta m_H^2 \simeq -\frac{3y_t^2}{8\pi^2}\Lambda^2 ,
\tag{7.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $y_t$ | top Yukawa coupling, $\sqrt2 m_t/v\approx 0.99$ | dimensionless |
| $\Lambda$ | scale of new physics that couples to the Higgs | mass dimension 1 |
| $m_H$ | Higgs mass, 125.2 GeV | mass dimension 1 |

For $\Lambda = 1$ TeV this is $3.7\times10^4\ \text{GeV}^2$, comparable to $m_H^2 = 1.57\times10^4\ \text{GeV}^2$. For $\Lambda = 10$ TeV the bare parameter must cancel the correction to 0.4 %, and for $\Lambda\sim M_{\rm Pl}$ to about one part in $10^{31}$. In dimensional regularisation there is no $\Lambda^2$, and the honest statement is about *heavy thresholds*. If any particle much heavier than the Higgs couples to it (a grand-unified gauge boson, a heavy right-handed neutrino), $m_H$ is sensitive to that particle's mass. This is the *hierarchy problem*. The proposed solutions add structure at the TeV scale: supersymmetry, compositeness (the Higgs as a bound state, like the pion), or extra dimensions. Others reject the premise: the electroweak scale is anthropically selected, or set by cosmological dynamics, or naturalness is simply not a valid guide. Through LHC Run 3 (as of 2026) no new particles have been found, which forces any TeV-scale solution to be tuned at the per-cent level or better. Whether that falsifies naturalness or only its simplest implementations is contested.

### 7.2 The cosmological constant

The vacuum energy density is the coefficient of the dimension-0 operator $\mathbb{1}$, the most relevant operator of all, and it gravitates. Observation (dark energy, discovered in supernova data in 1998 and confirmed by the CMB and baryon acoustic oscillations) gives, with $H_0 = 67.4$ km/s/Mpc and $\Omega_\Lambda = 0.685$,

$$
\rho_\Lambda = \Omega_\Lambda\frac{3H_0^2}{8\pi G}\approx (2.24\ \text{meV})^4 \approx 5.3\times10^{-10}\ \text{J/m}^3 .
\tag{7.2}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\rho_\Lambda$ | dark-energy (vacuum) density | mass dimension 4 |
| $H_0$ | Hubble constant | mass dimension 1 (km/s/Mpc) |
| $\Omega_\Lambda$ | dark-energy fraction of the critical density | dimensionless |
| $G$ | Newton's constant, $G = 1/M_{\rm Pl}^2$ | mass dimension $-2$ |

Each field contributes zero-point energy ([Module 19](../19-free-quantum-fields/README.md)) of order $M^4/(16\pi^2)$ for a particle of mass $M$, with a coefficient that depends on the scheme. The electron alone gives $m_e^4\sim 3\times10^{33}\rho_\Lambda$. The electroweak transition changes the vacuum energy by roughly $m_H^2v^2/8\approx(104\ \text{GeV})^4$, about $5\times10^{54}\rho_\Lambda$. With the reduced Planck mass as cutoff the ratio is $1.4\times10^{120}$. The issue is not the size of a cutoff-dependent number. Contributions from known physics, at scales we have tested, must cancel against a bare term to some 50 or more decimal places. No symmetry is known that would do it, since supersymmetry is broken at least at the TeV scale. Weinberg's (1987) anthropic bound, that galaxies could not form if $\rho_\Lambda$ were more than about two orders of magnitude larger, remains the only argument that predicted roughly the observed value. It is controversial because it requires a landscape of vacua.

## 8. General relativity as an effective field theory

Expand the metric about flat space, $g_{\mu\nu} = \eta_{\mu\nu} + \kappa h_{\mu\nu}$ with $\kappa^2 = 32\pi G$. Einstein–Hilbert gravity is then a field theory of a massless spin-2 particle, with interactions suppressed by $\kappa E\sim E/M_{\rm Pl}$. It is non-renormalisable: $[G] = -2$. The one-loop divergences require $R^2$ and $R_{\mu\nu}R^{\mu\nu}$ counterterms. For pure gravity these vanish on shell, so the theory is one-loop finite ('t Hooft and Veltman 1974), but it diverges at two loops with a cubic-curvature counterterm (Goroff and Sagnotti 1986), and with matter it diverges already at one loop. As an EFT this is no obstacle:

$$
\mathcal{L} = \sqrt{-g}\left[\frac{2}{\kappa^2}R - \Lambda_{\rm cc} + c_1R^2 + c_2R_{\mu\nu}R^{\mu\nu} + \dots\right] + \mathcal{L}_{\rm matter},
\tag{8.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $g$ | determinant of the metric $g_{\mu\nu}$ | dimensionless |
| $R$, $R_{\mu\nu}$ | Ricci scalar and tensor | mass dimension 2 |
| $\kappa$ | $\sqrt{32\pi G}$ | mass dimension $-1$ |
| $\Lambda_{\rm cc}$ | vacuum energy density (section 7.2) | mass dimension 4 |
| $c_1$, $c_2$ | Wilson coefficients of curvature-squared terms | dimensionless |

The $R^2$ terms are suppressed relative to $R$ by $\partial^2/M_{\rm Pl}^2$. Their effects are contact terms: a term $cR^2$ yields a Yukawa correction to Newton's law with range of order $\sqrt{c}\,\ell_P$. Short-range tests of gravity down to about 50 µm therefore bound $c$ only at about $(50\ \mu\text{m}/\ell_P)^2\sim10^{61}$.

Donoghue (1994) made the key observation. Loops of massless gravitons, and of any massless particles, generate terms *non-analytic* in the momentum transfer, such as $\ln(-q^2)$ and $1/\sqrt{-q^2}$. These come from long-distance propagation, cannot be produced by any local counterterm, and are therefore independent of the unknown UV completion. They are genuine low-energy predictions of quantum gravity. For two masses the result (Bjerrum-Bohr, Donoghue and Holstein 2003, for the potential defined from the one-particle-reducible scattering amplitude) is

$$
V(r) = -\frac{Gm_1m_2}{r}\left[1 + 3\frac{G(m_1+m_2)}{rc^2} + \frac{41}{10\pi}\frac{G\hbar}{r^2c^3}\right].
\tag{8.2}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $V(r)$ | gravitational potential energy between two masses | J (SI here, to show $\hbar$ and $c$) |
| $m_1$, $m_2$ | masses | kg |
| $r$ | separation | m |

The second term is the classical post-Newtonian correction. The third is quantum and of relative size $\ell_P^2/r^2$ with $\ell_P = \sqrt{G\hbar/c^3} = 1.6\times10^{-35}$ m: $3\times10^{-70}$ at 1 m and $3\times10^{-40}$ at 1 fm. The definition of a "potential" beyond leading order is not unique, so the numerical coefficient depends on the observable chosen. The amplitude itself is unambiguous.

The lesson: there is no conflict between quantum mechanics and general relativity at accessible energies. Quantum gravity is a well-defined, predictive EFT with expansion parameter $(E/M_{\rm Pl})^2$, about $10^{-30}$ at LHC energies. The problems are at $E\sim M_{\rm Pl}$, and in situations where the EFT itself fails even at low curvature, such as the black-hole information problem ([Module 28](../28-curved-spacetime-holography/README.md)). EFT methods are now used in gravitational-wave physics. Non-relativistic GR (Goldberger and Rothstein 2006) and scattering-amplitude methods (for example Bern et al. 2019 at third post-Minkowskian order) compute the classical dynamics of compact binaries, with the finite size of the bodies encoded in Wilson coefficients such as tidal Love numbers.

## 9. Coarse-graining in geophysics

### 9.1 Backus averaging as an exact RG step

Consider a stack of layers normal to $z$, each homogeneous and isotropic with Lamé parameters $\lambda_j$, $\mu_j$, density $\rho_j$ and thickness $h_j$. For wavelengths much longer than the layering, the stress and strain fields split into two groups. Equilibrium and continuity force some components to be continuous across interfaces, and hence nearly uniform through the stack:

$$
\sigma_{zz},\ \sigma_{xz},\ \sigma_{yz}\ \ \text{(continuous traction)},\qquad
\varepsilon_{xx},\ \varepsilon_{yy},\ \varepsilon_{xy}\ \ \text{(continuous in-plane displacement)} .
\tag{9.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\sigma_{ij}$ | stress tensor | Pa |
| $\varepsilon_{ij}$ | strain tensor | dimensionless |
| $\lambda_j$, $\mu_j$ | Lamé parameters of layer $j$ | Pa |
| $h_j$ | thickness of layer $j$; $\langle X\rangle = \sum_j h_jX_j/\sum_jh_j$ | m |

The remaining components ($\varepsilon_{zz}$, $\varepsilon_{xz}$, $\varepsilon_{yz}$, $\sigma_{xx}$, $\sigma_{yy}$, $\sigma_{xy}$) jump from layer to layer, and only their thickness averages matter at long wavelength. In each layer, solve Hooke's law for the discontinuous components in terms of the continuous ones. For example $\varepsilon_{zz} = [\sigma_{zz} - \lambda(\varepsilon_{xx}+\varepsilon_{yy})]/(\lambda+2\mu)$. Average over the stack, then solve back for the averaged stresses. The result is a transversely isotropic (VTI) medium, with Voigt stiffnesses (Backus 1962)

$$
\begin{aligned}
C_{33} &= \left\langle\frac{1}{\lambda+2\mu}\right\rangle^{-1}, &
C_{44} &= \left\langle\frac{1}{\mu}\right\rangle^{-1}, &
C_{66} &= \langle\mu\rangle, \\
C_{13} &= C_{33}\left\langle\frac{\lambda}{\lambda+2\mu}\right\rangle, &
C_{11} &= \left\langle\frac{4\mu(\lambda+\mu)}{\lambda+2\mu}\right\rangle + C_{33}\left\langle\frac{\lambda}{\lambda+2\mu}\right\rangle^2, &
\rho_{\rm eff} &= \langle\rho\rangle .
\end{aligned}
\tag{9.2}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $C_{11},C_{13},C_{33},C_{44},C_{66}$ | effective VTI stiffnesses ($C_{12} = C_{11}-2C_{66}$) | Pa |
| $\rho_{\rm eff}$ | effective density | kg/m$^3$ |

For layers that are themselves VTI, the same derivation gives $C_{33} = \langle1/C_{33}\rangle^{-1}$, $C_{44} = \langle1/C_{44}\rangle^{-1}$, $C_{66} = \langle C_{66}\rangle$, $C_{13} = C_{33}\langle C_{13}/C_{33}\rangle$ and $C_{11} = \langle C_{11}-C_{13}^2/C_{33}\rangle + C_{33}\langle C_{13}/C_{33}\rangle^2$. The isotropic case is the special case $C_{11}=C_{33}=\lambda+2\mu$, $C_{13}=\lambda$, $C_{44}=C_{66}=\mu$.

Read as RG, (9.2) has every feature discussed above:

- **A closed coupling space.** Averaging VTI layers gives VTI again. Six numbers (five stiffnesses and a density) are the "couplings". This is the analogue of a renormalisable theory whose form is preserved by the flow.
- **A semigroup.** Averaging blocks of layers and then averaging the blocks equals averaging everything at once, because each formula is an arithmetic mean of some combination of moduli. Script 03 checks this to $10^{-15}$. Real-space RG schemes for the Ising model lack this property (section 3.1); Backus has it because it is exact.
- **Universality.** Infinitely many stacks with the same five averages are indistinguishable at long wavelength.
- **Irrelevant corrections.** The neglected terms are higher-gradient (dispersive) corrections of relative size $(h/\lambda)^2$. Script 03 computes the exact $4\times4$ P–SV propagator of a periodic stack and shows the Bloch wavenumbers approaching the Backus values with error $\propto(D/\lambda)^2$ at every slowness (Figure 4(a)).
- **Emergent anisotropy.** Isotropic layers give an anisotropic medium. The inequality $C_{66}\ge C_{44}$ (arithmetic mean at least the harmonic mean) means $\gamma\ge0$ always. This is a coarse-graining analogue of a symmetry being reduced (from isotropy to VTI), because the microstructure has a preferred direction.

What is missing is the interesting part of the RG. Elasticity is linear, so the "flow" has no nontrivial fixed point and no anomalous dimensions. The Backus medium is the Gaussian fixed point of this problem. At short wavelength the effective-medium description fails altogether: for $\lambda\lesssim h$ the wave sees each layer, and the travel time is the ray-theory time average $\sum h_j/v_j$ rather than the Backus value. In a random stack the crossover happens around $\lambda/h\sim10$ (Marion, Mukerji and Mavko 1994). Between the two limits, multiple scattering produces apparent attenuation and dispersion (O'Doherty–Anstey). In Green's-function language, the coherent wave obeys a Dyson equation, and integrating out the fine layering produces a frequency-dependent self-energy whose imaginary part is the scattering loss. Figure 4(b) shows the full crossover for a random shale–limestone stack: the phase velocity is 3517 m/s (Backus) at long wavelength and 3716 m/s (time average) at short wavelength.

### 9.2 Effective-medium theory and homogenisation

The same logic underlies Hashin–Shtrikman bounds, self-consistent and differential effective-medium schemes for cracked or porous rock, Gassmann fluid substitution, and two-scale homogenisation of PDEs. Homogenisation is matching in the EFT sense. An expansion in $\varepsilon = \ell/L$ (microstructure scale over macroscale) yields effective coefficients from a cell problem, and higher-order terms in the expansion are the higher-dimension operators. For composites far from any connectivity threshold, this is uncontroversial.

### 9.3 Percolation: a genuine critical point in rocks

Close to a connectivity threshold, effective-medium theory breaks down in exactly the way mean-field theory breaks down near $T_c$. Occupy bonds of a lattice (open fractures, melt channels, conducting grains) with probability $p$. An infinite connected cluster appears at $p_c$. Near $p_c$ the connectedness length diverges as $\xi\propto\lvert p-p_c\rvert^{-\nu}$, with $\nu = 4/3$ exactly in $d=2$ and $\nu\approx0.88$ in $d=3$. The conductivity of a random resistor network vanishes as $(p-p_c)^{t}$, with $t\approx1.3$ in $d=2$ and $t\approx2.0$ in $d=3$. These exponents are universal: they do not depend on the lattice, and they differ from the effective-medium prediction ($t=1$).

Percolation has an especially transparent real-space RG. On the triangular lattice, replace each triangle of three sites by one super-site that is occupied if the triangle spans, meaning at least two of its three sites are occupied:

$$
p' = p^3 + 3p^2(1-p),\qquad b = \sqrt3 .
\tag{9.3}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $p$, $p'$ | occupation probability before and after one cell renormalisation | dimensionless |

The fixed point $p^*=1/2$ is the exact threshold for site percolation on the triangular lattice. The slope there is $dp'/dp = 3/2$, giving $\nu = \ln\sqrt3/\ln(3/2) = 1.355$, within 2 % of the exact $4/3$. Script 02 also derives the five-bond Wheatstone-bridge cell for bond percolation on the square lattice, by enumerating all 32 configurations: $p' = 2p^2+2p^3-5p^4+2p^5$, with $p^* = 1/2$ (exact) and $\nu = 1.43$.

In geoscience, percolation describes the connectivity of fracture networks and the onset of fracture-controlled permeability (Berkowitz 1995), electrical conductivity of partially molten rock, and the breakdown of Archie-type laws at low porosity. Real-space renormalisation is used directly to upscale permeability fields (King 1989). The caveat is that natural fracture and pore networks are spatially correlated and have power-law length distributions, which can change the universality class. Exponents from lattice percolation should not be assumed without checking.

### 9.4 Are earthquakes critical phenomena?

Earthquakes show robust power laws. The Gutenberg–Richter law $\log_{10}N(\ge M) = a - bM$ with $b\approx1$ means a cumulative distribution of seismic moment $N(\ge M_0)\propto M_0^{-2b/3}\approx M_0^{-2/3}$. Omori's law has aftershock rates decaying as $(t+c)^{-p}$ with $p\approx1$. Faults and fracture networks are often fractal. This invited two ideas from critical phenomena. One is *self-organised criticality*: Bak and Tang (1989) and Sornette and Sornette (1989) proposed that the crust is held near a critical state by slow tectonic loading, like a sandpile; the Burridge–Knopoff and Olami–Feder–Christensen spring-block models were offered as examples. The other is the *critical-point hypothesis*: large earthquakes are approached like a critical point, with accelerating moment release beforehand (Bufe and Varnes 1993; Bowman et al. 1998).

An RG-literate assessment:

1. **Power laws are not evidence of a critical point.** Many mechanisms produce them: multiplicative growth, superposed exponentials, and the geometry of fractal fault networks. A critical point predicts a specific *set* of related exponents and scaling functions, plus data collapse under rescaling, not a single power law. The analogue of Figure 2(d) is rarely possible with seismic catalogues.
2. **Universality is not observed in the strict sense.** The $b$-value varies systematically with faulting style and differential stress, lower in thrust regimes and higher in normal-faulting regimes (Schorlemmer, Wiemer and Wyss 2005). A universal exponent would not depend on these microscopic details.
3. **The scaling range is limited.** Rupture lengths in a given fault system span a few decades, bounded by seismogenic thickness and plate geometry. Fitting exponents over two decades is precisely where finite-size and crossover effects dominate (section 3.3).
4. **Tuning.** A critical point needs a relevant parameter tuned to zero. SOC claims tuning happens automatically, but non-conservative versions of the spring-block models show only approximate criticality, and whether they are truly critical is debated.
5. **Predictions failed prospective tests.** Accelerating moment release looked convincing retrospectively. Tested with proper null hypotheses and on independent data it was not statistically significant (Hardebeck, Felzer and Michael 2008). More broadly, no precursor based on criticality has given reliable short-term prediction (Geller et al. 1997).

What survives is still useful. Scale invariance of the Gutenberg–Richter and Omori laws is an empirical fact. Statistical models built on it, such as ETAS (epidemic-type aftershock sequences), are the basis of operational aftershock forecasting. The RG language of coarse-graining fault populations, and of separating universal from non-universal features, is a sound way to think about seismicity. Calling the crust "critical" in the technical sense of sections 2–4 is a hypothesis that current data do not establish.

## Worked examples

### Worked example 1: critical exponents of the 3D Ising class

*Problem.* Use the $\epsilon$ expansion (4.7) at $\epsilon = 1$ and the scaling relations (3.3) to estimate $\nu,\eta,\gamma,\beta,\alpha$ for the 3D Ising class. Compare with mean-field theory, with the conformal bootstrap, and with the liquid–gas critical point.

*Solution.* For $n=1$: $\nu = \tfrac12+\tfrac1{12} = 0.5833$ at $O(\epsilon)$ and $0.5833+7/162 = 0.6265$ at $O(\epsilon^2)$; $\eta = 1/54 = 0.0185$ at $O(\epsilon^2)$. The scaling relations give $\gamma = \nu(2-\eta)$, $\beta = \nu(d-2+\eta)/2$ and $\alpha = 2-d\nu$:

| | $\nu$ | $\eta$ | $\gamma$ | $\beta$ | $\alpha$ |
|---|---|---|---|---|---|
| mean field (Gaussian fixed point) | 0.5 | 0 | 1 | 0.5 | 0 (jump) |
| $O(\epsilon)$ | 0.583 | 0 | 1.167 | 0.292 | 0.25 |
| $O(\epsilon^2)$ | 0.627 | 0.019 | 1.241 | 0.319 | 0.120 |
| bootstrap (Kos et al. 2016) | 0.62997 | 0.03630 | 1.2371 | 0.3264 | 0.1101 |

The mean-field $\beta$ comes from Landau theory, which gives $\beta = 1/2$ in every dimension. The relation $\beta = \nu(d-2+\eta)/2$ applies only below $d=4$. At $O(\epsilon^2)$ the series is already within 0.3–2 % for $\nu,\gamma,\beta$. The small exponent $\eta$ is off by a factor of two, which is typical of an asymptotic series used at $\epsilon=1$. Guggenheim's 1945 compilation of liquid–vapour coexistence curves for eight simple fluids (Ne, Ar, Kr, Xe, N$_2$, O$_2$, CO, CH$_4$) found $\rho_l-\rho_g\propto(-t)^{1/3}$, far from the van der Waals value $1/2$ and close to $\beta = 0.326$. Modern measurements on fluids and binary mixtures give $\beta\approx0.32$–$0.33$, consistent with the bootstrap value.

### Worked example 2: the Fermi constant from the muon lifetime, and the scale of the weak interaction

*Problem.* Given $\tau_\mu = 2.1969811\ \mu$s, $m_\mu = 105.6583755$ MeV and $m_W = 80.369$ GeV, extract $G_F$, the weak coupling $g$, and the energy at which Fermi theory would violate unitarity.

*Solution.* From (6.3) the decay rate, with $m_e\to0$, is $\Gamma = G_F^2m_\mu^5/(192\pi^3)$. With $\hbar = 6.582120\times10^{-25}$ GeV s, $\Gamma = \hbar/\tau_\mu = 2.99598\times10^{-19}$ GeV, so

$$
G_F = \left(\frac{192\pi^3\Gamma}{m_\mu^5}\right)^{1/2} = 1.16382\times10^{-5}\ \text{GeV}^{-2}.
$$

Two corrections are needed at the $10^{-3}$ level. The electron-mass phase-space factor is $F(x) = 1-8x+8x^3-x^4-12x^2\ln x$ with $x = m_e^2/m_\mu^2$, so $F = 0.999813$. The one-loop QED correction in the Fermi theory, $1+\frac{\alpha}{2\pi}\left(\frac{25}{4}-\pi^2\right) = 0.995796$, is finite, because the Fierz-rearranged Fermi interaction is a conserved vector current and $G_F$ is not renormalised by QED. Dividing $\Gamma$ by $F\times0.995796$ gives $G_F = 1.166382\times10^{-5}\ \text{GeV}^{-2}$. This agrees to 3 ppm with the MuLan value $1.1663788(6)\times10^{-5}$, which includes two-loop terms.

Matching: $g^2 = 8m_W^2G_F/\sqrt2 = 0.4262$, so $g = 0.653$ and $\alpha_W = g^2/4\pi = 0.0339$. This is about $4.6\,\alpha$. The weak interaction is not intrinsically weak. It is feeble at low energy because it is mediated by a heavy particle, and the suppression factor is $q^2/m_W^2$. The unitarity bound (6.4) is violated at $\sqrt s = (\sqrt2\pi/G_F)^{1/2} = 617$ GeV, and the naive scale $G_F^{-1/2} = 293$ GeV is of the same order. Both are above $m_W$, as consistency requires.

### Worked example 3: running couplings in numbers

*Problem.* (a) Compute the leptonic contribution to the running of $\alpha$ between $Q=0$ and $Q = m_Z$ at one loop, and hence $\alpha(m_Z)^{-1}$ given $\Delta\alpha_{\rm had} = 0.0276$. (b) Find the Landau pole of QED with only the electron. (c) From $\alpha_s(m_Z) = 0.1180$ estimate $\Lambda^{(5)}$ and $\alpha_s(1\ \text{TeV})$ at one loop.

*Solution.* (a) From the large-$Q$ form of (5.9), each lepton contributes $\frac{\alpha}{3\pi}[\ln(m_Z^2/m_\ell^2)-\frac53]$: $0.017435$ for $e$, $0.009178$ for $\mu$ and $0.004808$ for $\tau$, a total of $0.031421$. The exact one-loop integral (script 04) gives $0.031423$, and the three-loop value is $0.031498$. Then $\alpha(m_Z)^{-1} = 137.036(1-0.03150-0.0276) = 128.9$. The 6 % change in the effective coupling between atomic physics and the $Z$ pole is a routine input to electroweak precision fits.

(b) From (5.8), $1/\alpha$ reaches zero at $\ln(\mu/m_e) = 3\pi/(2\alpha) = 645.8$, that is $\mu = m_e e^{645.8}\approx 10^{277}$ GeV. This is 258 orders of magnitude above the Planck mass, $1.2\times10^{19}$ GeV. The Landau pole of QED is a statement of principle, not of practice.

(c) $b_0 = 11-10/3 = 23/3$, so $\Lambda^{(5)} = m_Z\exp[-2\pi/(b_0\alpha_s)] = 91.19\exp(-6.945)\ \text{GeV} = 88$ MeV. At 1 TeV, $\alpha_s = 0.1180/[1+0.1180\cdot(23/3)/(2\pi)\cdot\ln(1000/91.19)] = 0.0877$. Two-loop running gives 0.0868 (script 04). The coupling falls by only 26 % over a factor of 11 in energy: asymptotic freedom is logarithmic.

### Worked example 4: vacuum birefringence from the Euler–Heisenberg Lagrangian

*Problem.* A linearly polarised laser beam propagates through a transverse magnetic field $B_0 = 2.5$ T, as in the PVLAS experiment. Compute the refractive indices for polarisation parallel and perpendicular to $\mathbf{B}_0$.

*Solution.* Write $\mathbf{E} = \mathbf{e}$ and $\mathbf{B} = \mathbf{B}_0+\mathbf{b}$, with $\mathbf{e},\mathbf{b}$ the probe wave, and keep terms quadratic in the probe in (6.5), with $a\equiv 2\alpha^2/(45m_e^4)$. From $(\mathbf{E}^2-\mathbf{B}^2)^2$ the quadratic part is $-2B_0^2(\mathbf{e}^2-\mathbf{b}^2)+4(\mathbf{b}\cdot\mathbf{B}_0)^2$, and from $7(\mathbf{E}\cdot\mathbf{B})^2$ it is $7(\mathbf{e}\cdot\mathbf{B}_0)^2$.

- $\mathbf{e}\parallel\mathbf{B}_0$ (so $\mathbf{b}\perp\mathbf{B}_0$): $\mathcal{L}_2 = \tfrac12\mathbf{e}^2(1+10aB_0^2)-\tfrac12\mathbf{b}^2(1-4aB_0^2)$. The effective permittivity is $1+10aB_0^2$ and the inverse permeability $1-4aB_0^2$, so $n_\parallel^2 = (1+10aB_0^2)/(1-4aB_0^2)$ and $n_\parallel = 1+7aB_0^2$.
- $\mathbf{e}\perp\mathbf{B}_0$ (so $\mathbf{b}\parallel\mathbf{B}_0$): $\mathcal{L}_2 = \tfrac12\mathbf{e}^2(1-4aB_0^2)-\tfrac12\mathbf{b}^2(1-12aB_0^2)$, so $n_\perp = 1+4aB_0^2$.

With $B_c = m_e^2/e$ and $e^2 = 4\pi\alpha$: $n_\parallel - 1 = \frac{7\alpha}{90\pi}(B_0/B_c)^2$, $n_\perp-1 = \frac{4\alpha}{90\pi}(B_0/B_c)^2$, and

$$
\Delta n = n_\parallel - n_\perp = \frac{\alpha}{30\pi}\left(\frac{B_0}{B_c}\right)^2 = 2.5\times10^{-23}\quad\text{at } B_0 = 2.5\ \text{T},\ B_c = 4.41\times10^9\ \text{T}.
$$

This is the smallest optical anisotropy anyone has tried to measure. PVLAS used a 2.5 T rotating permanent magnet and a Fabry–Pérot cavity to lengthen the optical path. Its final report (Ejlli et al. 2020) did not detect the effect: the final uncertainty was several times the predicted value. Near magnetars, where $B\sim10^{10}$–$10^{11}$ T exceeds $B_c$, the full one-loop effective action replaces (6.5), and vacuum birefringence is expected to affect the polarisation of their X-ray emission.

### Worked example 5: Backus average of a sand–shale sequence

*Problem.* A sequence of thin, alternating shale ($V_P = 2900$ m/s, $V_S = 1400$ m/s, $\rho = 2450$ kg/m$^3$) and sand ($V_P = 3600$ m/s, $V_S = 2200$ m/s, $\rho = 2200$ kg/m$^3$) layers in equal proportions is probed by a 30 Hz wave. Representative values, not a particular well. Find the effective medium, its anisotropy, and when the description is valid.

*Solution.* The moduli are $\mu = \rho V_S^2$, $M = \lambda+2\mu = \rho V_P^2$: shale $M = 20.605$, $\mu = 4.802$, $\lambda = 11.001$ GPa; sand $M = 28.512$, $\mu = 10.648$, $\lambda = 7.216$ GPa. From (9.2) with equal weights:

- $C_{33} = [\tfrac12(1/20.605+1/28.512)]^{-1} = 23.922$ GPa;
- $C_{44} = [\tfrac12(1/4.802+1/10.648)]^{-1} = 6.619$ GPa; $C_{66} = \tfrac12(4.802+10.648) = 7.725$ GPa;
- $\langle\lambda/M\rangle = \tfrac12(0.5339+0.2531) = 0.3935$, so $C_{13} = 9.413$ GPa;
- $C_{11} = \tfrac12(15.732+17.656) + 0.3935^2\times23.922 = 24.412$ GPa.

With $\rho_{\rm eff} = 2325$ kg/m$^3$: vertical $V_{P0} = 3207.6$ m/s and $V_{S0} = 1687.3$ m/s; horizontal $V_{P90} = 3240.4$ m/s and $V_{SH90} = 1822.8$ m/s. The Thomsen parameters are $\epsilon = (C_{11}-C_{33})/2C_{33} = 0.0103$, $\gamma = (C_{66}-C_{44})/2C_{44} = 0.0835$ and $\delta = [(C_{13}+C_{44})^2-(C_{33}-C_{44})^2]/[2C_{33}(C_{33}-C_{44})] = -0.051$. The layering produces 8 % shear-wave anisotropy, enough to matter for converted-wave imaging, but only 1 % P-wave anisotropy. The negative $\delta$ means the near-vertical P-wave moveout velocity is *lower* than $V_{P0}$, by about 5 % since $V_{\rm NMO} = V_{P0}\sqrt{1+2\delta}$. That is a significant error in depth conversion if ignored.

The vertical Backus velocity, 3207.6 m/s, is barely below the time average $2/(1/2900+1/3600) = 3212.3$ m/s, because the impedances ($7.11$ and $7.92\times10^6$ Pa s/m) are similar. For the high-contrast shale–limestone stack in script 03 the difference is 5.6 %. At 30 Hz the wavelength is about 110 m. Backus applies if the layers are thinner than about $\lambda/10\approx10$ m (section 9.1), and the corrections are of order $(h/\lambda)^2$.

## Applications

- **Precision tests of the Standard Model.** Every electroweak precision observable at LEP, SLC and the LHC is computed with running couplings. Inputs are $\alpha(m_Z)$, which carries the hadronic vacuum polarisation from $e^+e^-$ data, and $\alpha_s(m_Z)$. The PDG 2024 average $\alpha_s(m_Z) = 0.1180\pm0.0009$ combines lattice QCD, $\tau$ decays, deep-inelastic scattering, event shapes and electroweak fits. These span scales from 1.8 GeV to above 100 GeV, so the agreement among them tests the QCD $\beta$ function directly.
- **Lattice QCD.** Simulations at finite lattice spacing $a$ are extrapolated to $a\to0$ using the RG. Chiral perturbation theory guides extrapolation in the quark masses. Hadron masses computed this way agree with experiment at the per-cent level, an explicit demonstration of dimensional transmutation.
- **Critical phenomena.** Exponents measured in fluids, binary mixtures, magnets and superfluid helium test universality. The most precise is the specific-heat exponent at the $^4$He superfluid transition, measured in microgravity on the Space Shuttle (Lipa et al. 2003): $\alpha = -0.0127(3)$, which implies $\nu = (2-\alpha)/3 = 0.6709(1)$. Monte Carlo and the conformal bootstrap (2019–2020) give $\nu = 0.67175(10)$ for the O(2) class, a discrepancy of about eight standard deviations. As of the latest work we found, it is unexplained.
- **Weak interactions at low energy.** Nuclear beta decay, neutrino scattering in detectors and supernova physics, and flavour physics ($b\to s\gamma$, $K$–$\bar K$ mixing) are all computed in Fermi-type EFTs. Their Wilson coefficients are matched at $m_W$ and run down with QCD.
- **SMEFT and new-physics searches.** LHC analyses report bounds on dimension-6 coefficients rather than on specific models. Proton-decay searches (Super-Kamiokande: $\tau(p\to e^+\pi^0)>2.4\times10^{34}$ yr, published 2020) bound baryon-number-violating dimension-6 operators at scales of order $10^{15}$–$10^{16}$ GeV.
- **Gravitational waves.** Post-Newtonian and post-Minkowskian EFTs of gravity supply part of the waveform models used by LIGO, Virgo and KAGRA. Neutron-star tidal deformabilities measured from GW170817 are Wilson coefficients of the worldline EFT.
- **Geophysics.** Backus upscaling of sonic and density logs is routine in seismic–well ties, anisotropic velocity-model building and AVO analysis; shale anisotropy from fine layering and aligned clays affects depth conversion. Percolation and real-space renormalisation are used to upscale permeability and to predict fracture-network connectivity for groundwater, geothermal and CO$_2$-storage reservoirs. In seismology, the scale invariance of Gutenberg–Richter and Omori statistics underlies ETAS-based operational aftershock forecasting.

## Computational lab

All scripts run from the repository root, for example `.venv/bin/python modules/22-renormalization-eft/code/01_ising_finite_size_scaling.py`. Each asserts its results against exact or analytic values.

### Script 01: the 2D Ising model by Monte Carlo (`01_ising_finite_size_scaling.py`)

A Swendsen–Wang cluster sampler, which avoids the critical slowing down of single-spin updates, for the model (2.1). Kaufman's exact partition function of the finite torus is checked against brute-force enumeration of the $4\times4$ lattice ($2^{16}$ states), and then against the Monte Carlo energy for every $L$. The script performs finite-size scaling (3.4) at $K_c$ for $L = 8$–64, single-histogram reweighting to obtain Binder-cumulant curves, a check of the Onsager–Yang magnetisation below $T_c$, and majority-rule block spins on a $486^2$ lattice. Run time about 20 s.

What to look for: the Binder cumulants cross at $T_c$ at the universal value $U^*\approx0.611$; the exponent fits recover $1/8$, $7/4$ and $1$ to within a few per cent; with the exact exponents the magnetisation curves collapse; and blocking at $T_c$ leaves the pictures statistically unchanged.

![Block spins](figures/ising_block_spins.png)

*Figure 1. Kadanoff block spins on Swendsen–Wang configurations ($486^2$ torus, majority rule, $b=3$ then $b=9$), each panel showing $54\times54$ sites of its own level. Rows: $0.96\,T_c$, $T_c$, $1.08\,T_c$.*

![Finite-size scaling](figures/ising_finite_size_scaling.png)

*Figure 2. Finite-size scaling of the 2D Ising model. (a) Binder cumulants crossing at $T_c$. (b) Fitted exponents. (c) Raw magnetisation. (d) Data collapse with $\beta/\nu = 1/8$, $\nu = 1$.*

Suggested modifications: add $L=128$ and watch the error bars on $\beta/\nu$ shrink. Replace the Binder cumulant by $\xi_{2nd}/L$ (the second-moment correlation length divided by $L$), which also crosses at $T_c$. Fit $\gamma/\nu$ using only $L\ge16$ and look for corrections to scaling.

### Script 02: RG flows and fixed points (`02_rg_flows_and_fixed_points.py`)

Four flows. Exact decimation of the Ising chain (2.4), verified by a brute-force partial trace, with the free energy recovered from the flow. Migdal–Kadanoff (2.5) in $d=2$ for several $b$ and in the $b\to1$ limit, which lands on Onsager's $K_c$, and in $d = 1+\epsilon$. Percolation cells (9.3), with the Wheatstone-bridge polynomial derived by enumeration. The one-loop Wilson flow (4.5), whose Wilson–Fisher fixed point and eigenvalues are checked against (4.6) and $y_t\to2-\epsilon/3$. Finally $\nu$ is measured from the flow itself for two different bare couplings.

![RG flows](figures/rg_flows.png)

*Figure 3. (a) Decimation of the 1D chain flows to $K=0$; Migdal–Kadanoff in 2D has an unstable fixed point. (b) Percolation cells: unstable fixed point at $p_c = 1/2$. (c) One-loop flow of $(\bar r,\bar u)$ in $d=3$, with the Gaussian and Wilson–Fisher fixed points and the critical surface. (d) $\ln\xi$ against distance from the critical surface: the same $\nu$ for two bare couplings.*

Suggested modifications: run Migdal–Kadanoff in $d=3$ and compare $\nu$ with 0.630 (the script prints 1.06; bond moving is poor in higher $d$). Add a $\bar w\phi^6$ coupling to (4.5) and verify that it is irrelevant at the Wilson–Fisher point. Generalise (4.5) to the O($n$) model, where the coefficient $3/2$ becomes $(n+8)/6$ and the tadpole $\tfrac12$ becomes $(n+2)/6$, and check $\nu$ against (4.7).

### Script 03: Backus averaging (`03_backus_coarse_graining.py`)

Implements (9.2) for VTI layers and checks it against exact wave physics: the $4\times4$ P–SV propagator of a periodic stack and the Bloch wavenumbers it implies, at three horizontal slownesses. It verifies the semigroup property, computes transmission through a 100-layer random shale–limestone stack from 1 Hz to 60 kHz, and upscales a synthetic 0.1 m well log with windows of 1, 5 and 25 m. Run time about 1 s.

![Backus coarse-graining](figures/backus_coarse_graining.png)

*Figure 4. (a) Relative error of the Backus vertical wavenumbers against the exact Bloch values, falling as $(D/\lambda)^2$. (b) Phase velocity across a random stack: the Backus value at long wavelength, the ray-theory time average at short wavelength, scattering in between. (c), (d) Well-log upscaling of $V_{P0}$ and $\gamma$. (e) Thomsen parameters of a two-component stack against shale fraction.*

What to look for: the $(D/\lambda)^2$ slope in (a), which is the irrelevant correction; the crossover in (b) between $\lambda/h\approx3$ and $100$; and in (d), the SH anisotropy $\gamma$ settling to a stable value as the window grows. Suggested modifications: make the layers themselves VTI (intrinsic shale anisotropy) and see how intrinsic and layering anisotropy combine; add attenuation via complex moduli; replace the exponential thickness distribution by a power law and look for a scale-dependent effective medium.

### Script 04: running couplings and EFT truncation (`04_running_couplings_and_eft.py`)

The exact one-loop vacuum polarisation (5.9), with its Uehling limit (to relative accuracy $(Q/m)^2$) and logarithmic limit (to $10^{-6}$) checked; the step-function decoupling approximation; $\phi^4$ and QED Landau poles; the identity between the Wilsonian coefficient $\tfrac32K_4$ and $3/(16\pi^2)$; one- and two-loop running of $\alpha_s$ with flavour thresholds; RG invariance of $\Lambda_{\rm QCD}$; and the truncation error of Fermi theory.

![Running couplings](figures/running_couplings.png)

*Figure 5. (a) $1/\alpha_{\rm eff}(Q)$ from leptons: smooth decoupling below each mass, logarithmic running above. (b) $\alpha_s(\mu)$ at one and two loops. (c) EFT truncation error against $q^2/m_W^2$ for dimension-6 and dimension-6+8 truncations. (d) Landau pole of $\phi^4$.*

Suggested modifications: add the hadronic contribution using quarks with constituent masses and see how badly it does compared with 0.0276 (it should, since QCD is non-perturbative there); add the top quark and run $\alpha_s$ to 10 TeV with $n_f = 6$; plot the Standard Model U(1)$_Y$ coupling with all fermions and find its Landau pole.

## Common pitfalls

- **"Renormalisation hides infinities under the rug."** The infinities signal sensitivity to short-distance physics, and that sensitivity is confined to a few parameters that are measured anyway. With a physical cutoff (a lattice, a rock's layering) nothing is infinite, and the same structure appears.
- **Treating the bare coupling as physical.** Bare parameters depend on the regulator. Only renormalised quantities at a stated scale and scheme are physical. $\Lambda_{\rm QCD}$ is scheme-dependent; $\alpha_s(m_Z)$ in $\overline{\rm MS}$ is a well-defined number.
- **Confusing the running coupling with an observable.** $\alpha(\mu)$ is a parameter. An effective coupling defined from a specific amplitude ($\alpha_{\rm eff}(Q)$ in (5.9)) is an observable, and the two agree only at leading log.
- **Reading a Landau pole as a prediction of new physics at that scale.** The pole lies where perturbation theory has already failed. What it shows is that the theory cannot be continued to arbitrarily high energy on its own.
- **Using a truncated flow outside its validity.** The flow (4.5) at $\epsilon = 1$ gives $\nu = 0.527$, worse than strict first order. Only consistent expansions, or non-perturbative methods, give reliable exponents.
- **Expecting universality of non-universal quantities.** $T_c$, $K_c$, $p_c$ and critical amplitudes depend on microscopic details. Exponents and amplitude ratios do not.
- **Assuming an EFT is wrong because it is non-renormalisable.** Fermi theory, chiral perturbation theory and general relativity are all predictive at low energy. What fails is extrapolation to $E\sim M$.
- **Cutoff-squared estimates taken literally.** In (7.1) the $\Lambda^2$ is a proxy for heavy-particle masses, not a physical cutoff. A naturalness argument without heavy particles coupling to the Higgs is weaker than it looks.
- **Geophysics: calling every power law "critical".** A critical point implies a family of exponents, scaling relations and data collapse. One straight line on a log–log plot does not establish it. Conversely, Backus averaging is exact at leading order for any layered medium, not an approximation of uncertain status.
- **Backus averaging at the wrong scale.** It applies for $\lambda\gtrsim10h$. Applied to sonic logs at frequencies where $\lambda\sim h$, it predicts the wrong velocity; ray theory applies there.

## Summary

| Equation | Meaning |
|---|---|
| $[g_{\mathcal{O}}] = d-\Delta$ (1.2) | Couplings of positive, zero and negative mass dimension are relevant, marginal and irrelevant at the Gaussian fixed point |
| $\xi(K') = \xi(K)/b$ (2.2) | An RG step shrinks the correlation length; fixed points have $\xi = 0$ or $\infty$ |
| $\tanh K' = \tanh^2K$ (2.4) | Exact decimation of the Ising chain: no finite-temperature transition in $d=1$ |
| $\delta K' = T\,\delta K$, $\Lambda_i = b^{y_i}$ (3.1) | Linearised flow; the sign of $y_i$ classifies directions as relevant, irrelevant or marginal |
| $\nu = 1/y_t$, $\eta = d+2-2y_h$, ... (3.3) | All critical exponents from two RG eigenvalues; four scaling relations follow |
| $Q = L^x\mathcal{F}(tL^{1/\nu})$ (3.4) | Finite-size scaling: how exponents are extracted from simulations |
| $d\bar u/dl = \epsilon\bar u - \tfrac32\bar u^2/(1+\bar r)^2$ (4.5) | One-loop Wilson flow of $\phi^4$ |
| $\nu = \tfrac12+\tfrac{\epsilon}{12}+\dots$, $\eta = \tfrac{\epsilon^2}{54}$ (4.7) | Wilson–Fisher exponents for the Ising class |
| $\beta(\lambda) = 3\lambda^2/16\pi^2$ (5.3) | $\phi^4$ coupling grows with energy; Landau pole (5.6) |
| $[\mu\partial_\mu + \beta\partial_\lambda + n\gamma]G^{(n)} = 0$ (5.4) | Callan–Symanzik: physics independent of the renormalisation scale |
| $1/\alpha(\mu) = 1/\alpha(\mu_0) - \tfrac{2}{3\pi}\ln(\mu/\mu_0)$ (5.8) | QED screening; $\alpha(m_Z)^{-1}\approx128.9$ |
| $\Pi(Q^2)\to \alpha Q^2/15\pi m^2$ (5.9) | Heavy particles decouple (Appelquist–Carazzone) |
| $\mu\,d\alpha_s/d\mu = -b_0\alpha_s^2/2\pi$, $b_0 = 11-\tfrac23n_f$ (5.10) | Asymptotic freedom |
| $\Lambda_{\rm QCD} = \mu e^{-2\pi/b_0\alpha_s(\mu)}$ (5.11) | Dimensional transmutation |
| $\mathcal{L}_{\rm eff} = \mathcal{L}_{\Delta\le4} + \sum c_i\mathcal{O}_i/M^{\Delta_i-4}$ (6.1) | EFT power counting: effects of order $(E/M)^{\Delta-4}$ |
| $G_F/\sqrt2 = g^2/8m_W^2$ (6.3) | Matching Fermi theory to $W$ exchange |
| $\mathcal{L}_{\rm EH}$ (6.5) | Light-by-light scattering and vacuum birefringence from integrating out the electron |
| $\delta m_H^2\sim -3y_t^2\Lambda^2/8\pi^2$ (7.1) | Hierarchy problem: scalar masses are not protected by symmetry |
| $\rho_\Lambda\approx(2.24\ \text{meV})^4$ (7.2) | Observed vacuum energy, $\sim10^{-120}$ of the Planck-scale estimate |
| $V = -\frac{Gm_1m_2}{r}[1+\dots+\frac{41}{10\pi}\frac{G\hbar}{r^2c^3}]$ (8.2) | Calculable long-distance quantum correction to gravity |
| $C_{33} = \langle 1/(\lambda+2\mu)\rangle^{-1}$, ... (9.2) | Backus average: exact leading-order coarse-graining of a layered medium |
| $p' = p^3+3p^2(1-p)$ (9.3) | Cell RG for percolation: $p_c = 1/2$, $\nu\approx1.36$ |

## Further reading

**Textbooks**

- M. E. Peskin and D. V. Schroeder, *An Introduction to Quantum Field Theory* (Addison-Wesley, 1995). Chapter 10 (systematics of renormalisation, counterterms in $\phi^4$), chapter 12 (Wilson's approach, Callan–Symanzik equation, running couplings), chapter 13 (critical exponents and the $\epsilon$ expansion). The best single bridge between the particle and statistical views.
- M. D. Schwartz, *Quantum Field Theory and the Standard Model* (Cambridge, 2014). Chapter 22 (non-renormalisable theories, including Fermi theory and gravity) and chapter 23 (the renormalisation group, including the Wilsonian view and critical exponents).
- J. Cardy, *Scaling and Renormalization in Statistical Physics* (Cambridge, 1996). Real-space RG, fixed points, the $\epsilon$ expansion and conformal invariance. Short and clear.
- N. Goldenfeld, *Lectures on Phase Transitions and the Renormalization Group* (Addison-Wesley, 1992). Physical intuition, careful treatment of scaling and anomalous dimensions.
- M. Kardar, *Statistical Physics of Fields* (Cambridge, 2007). Chapters 3–5: Landau–Ginzburg, scaling, momentum-shell RG done in full.
- C. P. Burgess, *Introduction to Effective Field Theory* (Cambridge, 2020). The modern EFT viewpoint across particle, nuclear, condensed-matter and gravitational physics.
- G. Mavko, T. Mukerji and J. Dvorkin, *The Rock Physics Handbook* (Cambridge, 2nd ed. 2009). Backus averaging, effective-medium theories and bounds, with the practical caveats.
- D. Stauffer and A. Aharony, *Introduction to Percolation Theory* (Taylor & Francis, 2nd ed. 1992).

**Key papers and reviews**

- L. P. Kadanoff, "Scaling laws for Ising models near $T_c$", *Physics* **2**, 263 (1966).
- K. G. Wilson and M. E. Fisher, "Critical exponents in 3.99 dimensions", *Phys. Rev. Lett.* **28**, 240 (1972).
- K. G. Wilson and J. Kogut, "The renormalization group and the $\epsilon$ expansion", *Phys. Rep.* **12**, 75 (1974).
- J. Polchinski, "Renormalization and effective Lagrangians", *Nucl. Phys. B* **231**, 269 (1984).
- T. Appelquist and J. Carazzone, "Infrared singularities and massive fields", *Phys. Rev. D* **11**, 2856 (1975).
- D. J. Gross and F. Wilczek, *Phys. Rev. Lett.* **30**, 1343 (1973); H. D. Politzer, *Phys. Rev. Lett.* **30**, 1346 (1973).
- S. Weinberg, "Phenomenological Lagrangians", *Physica A* **96**, 327 (1979).
- B. Grzadkowski, M. Iskrzyński, M. Misiak and J. Rosiek, "Dimension-six terms in the Standard Model Lagrangian", *JHEP* **10** (2010) 085, arXiv:1008.4884.
- A. V. Manohar, "Introduction to effective field theories", Les Houches lectures, arXiv:1804.05863 (2018).
- S. Weinberg, "The cosmological constant problem", *Rev. Mod. Phys.* **61**, 1 (1989).
- J. F. Donoghue, "General relativity as an effective field theory: the leading quantum corrections", *Phys. Rev. D* **50**, 3874 (1994), arXiv:gr-qc/9405057.
- N. E. J. Bjerrum-Bohr, J. F. Donoghue and B. R. Holstein, "Quantum gravitational corrections to the nonrelativistic scattering potential of two masses", *Phys. Rev. D* **67**, 084033 (2003), arXiv:hep-th/0211072.
- F. Kos, D. Poland, D. Simmons-Duffin and A. Vichi, "Precision islands in the Ising and O($N$) models", *JHEP* **08** (2016) 036, arXiv:1603.04436.
- W. Heisenberg and H. Euler, "Folgerungen aus der Diracschen Theorie des Positrons", *Z. Phys.* **98**, 714 (1936).
- J. Gasser and H. Leutwyler, "Chiral perturbation theory to one loop", *Ann. Phys.* **158**, 142 (1984).
- S. Weinberg, "Anthropic bound on the cosmological constant", *Phys. Rev. Lett.* **59**, 2607 (1987).
- W. D. Goldberger and I. Z. Rothstein, "An effective field theory of gravity for extended objects", *Phys. Rev. D* **73**, 104029 (2006), arXiv:hep-th/0409156.
- A. Ejlli et al. (PVLAS), "The PVLAS experiment: a 25 year effort to measure vacuum magnetic birefringence", *Phys. Rep.* **871**, 1 (2020).
- J. A. Lipa et al., "Specific heat of liquid helium in zero gravity very near the lambda point", *Phys. Rev. B* **68**, 174518 (2003).
- G. E. Backus, "Long-wave elastic anisotropy produced by horizontal layering", *J. Geophys. Res.* **67**, 4427 (1962).
- D. Marion, T. Mukerji and G. Mavko, "Scale effects on velocity dispersion: from ray to effective medium theories in stratified media", *Geophysics* **59**, 1613 (1994).
- P. R. King, "The use of renormalization for calculating effective permeability", *Transport in Porous Media* **4**, 37 (1989).
- B. Berkowitz, "Analysis of fracture network connectivity using percolation theory", *Math. Geol.* **27**, 467 (1995).
- P. Bak and C. Tang, "Earthquakes as a self-organized critical phenomenon", *J. Geophys. Res.* **94**, 15635 (1989).
- R. J. Geller, D. D. Jackson, Y. Y. Kagan and F. Mulargia, "Earthquakes cannot be predicted", *Science* **275**, 1616 (1997).
- J. L. Hardebeck, K. R. Felzer and A. J. Michael, "Improved tests reveal that the accelerating moment release hypothesis is statistically insignificant", *J. Geophys. Res.* **113**, B08310 (2008).
- D. Schorlemmer, S. Wiemer and M. Wyss, "Variations in earthquake-size distribution across different stress regimes", *Nature* **437**, 539 (2005).
