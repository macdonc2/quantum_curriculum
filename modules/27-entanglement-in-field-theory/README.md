# Module 27: Entanglement in field theory and many-body systems

## Overview

[Module 13](../13-density-matrices-entanglement/README.md) defined the entanglement entropy of a bipartite pure state and [Module 15](../15-entanglement-theory/README.md) gave it an operational meaning, for a handful of qubits. This module asks the question of a quantum field, or a lattice of $10^{23}$ spins. Cut space into a region $A$ and its complement: how entangled is the state across the cut, what does the answer depend on, and what survives the continuum limit?

Ground states of local Hamiltonians are weakly entangled compared with typical states: their entropy grows as the area of the boundary of $A$, not its volume. In a field theory that area law diverges, but its subleading terms are universal: they measure the central charge of a critical point, the quantum dimension of a topological phase, and the loss of degrees of freedom along a renormalisation-group flow. The vacuum restricted to a half-space is thermal with respect to the boost generator (Bisognano–Wichmann), which is the Unruh effect. The scarcity of ground-state entanglement is why tensor networks work. After a quench, entanglement grows linearly, at speeds bounded by the Lieb–Robinson velocity, up to a volume law equal to the thermodynamic entropy; measurements can arrest the growth in a sharp transition. Since 2015 several of these quantities have been measured in cold atoms, trapped ions and superconducting processors.

The module is built around exactly solvable cases: free fermions, free bosons, two-dimensional conformal field theory and the toric code. The scripts check each general claim against one of them.

**Prerequisites.** [Module 15](../15-entanglement-theory/README.md) (entropies, strong subadditivity, Page's theorem), [Module 19](../19-free-quantum-fields/README.md) (free fields, Gaussian states, eq. (3.14)) and [Module 25](../25-many-body/README.md) (spin chains, phase transitions, tensor networks, thermalisation). The conformal-field-theory facts needed are stated in Section 3. [Module 22](../22-renormalization-eft/README.md) supplies the renormalisation group for Section 10 and [Module 26](../26-topological-phases/README.md) the anyons of Section 6.

**Units.** Natural units $\hbar=c=k_B=1$; lattice models set the spacing $a=1$ and measure energy in units of a hopping constant. Worked examples restore SI units. Entropies are in nats.

**Learning objectives.** After this module you will be able to

- compute entanglement entropies of free bosons and fermions from two-point functions, and separate their universal parts from the regulator-dependent area law;
- derive $S=(c/3)\ln(l/\epsilon)$ by the replica trick, with its finite-size, finite-temperature and massive versions;
- use the Bisognano–Wichmann theorem to derive the Unruh temperature, and explain why the Reeh–Schlieder theorem leaves a region of a field with no finite entropy;
- state the area-law theorems, prove the thermal mutual-information area law, and compute the Fermi-surface violation and the topological entropy of the toric code;
- explain why MPS, PEPS and MERA work, and how MERA relates to wavelets;
- describe quench dynamics, eigenstate thermalisation, scrambling, random circuits and measurement-induced transitions, and how Rényi entropies are measured;
- prove the entropic $c$-theorem from strong subadditivity.

## Bridge from wave physics

| Entanglement in fields | Wave physics you know | Where the map fails |
|---|---|---|
| Vacuum correlations $\langle\phi(\mathbf x)\phi(\mathbf y)\rangle$ across a surface | Cross-correlation of a diffuse noise field between two receivers | The classical noise field is a mixture; the quantum vacuum is a pure state whose parts are mixed. Correlation alone does not imply entanglement |
| Area law: entropy set by modes that straddle the boundary | Only wavelengths shorter than the size of a region are "inside" it; the boundary is where near-field coupling lives | No classical quantity diverges as the grid is refined the way the entanglement entropy does |
| Correlation-matrix method (Section 2) | Covariance matrix of a Gaussian random field; Karhunen–Loève decomposition restricted to a window | The eigenvalues of the restricted quantum covariance are bounded below by the uncertainty principle; their deviation from that bound is the entanglement |
| Lieb–Robinson velocity | Maximum group velocity; the causal cone of a hyperbolic PDE | On a lattice the cone is not sharp: there are exponentially small tails outside it |
| MERA (Section 7) | Wavelets and multiresolution analysis | The coarse-graining steps must be unitary and must remove entanglement, not just smooth |
| Quench and quasiparticle picture | Wave packets emitted in pairs, separating at the group velocity | The entropy counts entangled pairs that straddle the boundary |
| Thermalisation of an isolated system | Equipartition in a diffuse wavefield after many scatterings (coda waves) | In quantum mechanics the global state stays pure; subsystems become thermal because they are entangled with the rest |

The habit that transfers best is the separation of scales: the area-law coefficient is set at the cutoff and is as non-universal as the attenuation of a particular rock; the subleading terms are set by long wavelengths and are as robust as a low-frequency travel time.

## 1. Entanglement entropy of a region in a quantum field

### 1.1 The question and the regulator

Divide space at fixed time into a region $A$ and its complement $B$. For a lattice system the Hilbert space factorises, $\mathcal H=\mathcal H_A\otimes\mathcal H_B$, and for a pure global state $\lvert\Psi\rangle$

$$
\rho_A=\operatorname{Tr}_B\lvert\Psi\rangle\langle\Psi\rvert,\qquad S_A=-\operatorname{Tr}\rho_A\ln\rho_A,\qquad S_n(A)=\frac{1}{1-n}\ln\operatorname{Tr}\rho_A^n .
\tag{1.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $A$, $B$ | a region of space and its complement | |
| $\rho_A$ | reduced density matrix of $A$ | dimensionless |
| $S_A$ | entanglement (von Neumann) entropy of $A$ | nats |
| $S_n(A)$ | Rényi entropy of order $n>0$; $S_n\to S_A$ as $n\to1$, $S_\infty=-\ln\lambda_{\max}$ | nats |

For a pure global state $S_A=S_B$, a property of what $A$ and $B$ share. In the continuum the factorisation fails: a region of a quantum field has no density matrix at all (Section 4.5). Every finite entanglement entropy below is defined with a regulator (lattice spacing $a$, or a cutoff length $\epsilon$), and the question is which parts survive $\epsilon\to0$.

### 1.2 Gaussian states

For a free scalar field on a lattice, $H=\tfrac12\sum_j\pi_j^2+\tfrac12\sum_{jk}\phi_jK_{jk}\phi_k$, the ground state is Gaussian and is fixed by $X=\langle\phi\phi\rangle=\tfrac12K^{-1/2}$ and $P=\langle\pi\pi\rangle=\tfrac12K^{1/2}$. A Gaussian state restricted to $A$ is Gaussian, with the correlators restricted to $A$. Its entropy, derived in [Module 19](../19-free-quantum-fields/README.md), eq. (3.14), is

$$
S_A=\sum_k\Big[\big(\nu_k+\tfrac12\big)\ln\big(\nu_k+\tfrac12\big)-\big(\nu_k-\tfrac12\big)\ln\big(\nu_k-\tfrac12\big)\Big],\qquad \nu_k^2\in\operatorname{spec}(X_AP_A).
\tag{1.2}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\phi_j,\pi_j$ | field and conjugate momentum at lattice site $j$ | dimensionless with $a=1$ |
| $K$ | coupling ("stiffness") matrix of the lattice field | $a^{-2}$ |
| $X_A$, $P_A$ | $\langle\phi_j\phi_k\rangle$ and $\langle\pi_j\pi_k\rangle$ restricted to $j,k\in A$ | dimensionless |
| $\nu_k$ | symplectic eigenvalues, $\nu_k\ge\tfrac12$ | dimensionless |

Each $\nu_k=\bar n_k+\tfrac12$ belongs to an effective thermal oscillator, a normal mode of the region. The uncertainty principle forces $\nu_k\ge\tfrac12$, and the excess is entanglement with $B$. Restricting a covariance to a window and diagonalising it is a Karhunen–Loève decomposition; what has no classical counterpart is the bound $\tfrac12$ and the purity of the global state.

### 1.3 Srednicki's sphere

Srednicki (1993) took a massless scalar in three dimensions and a ball of radius $R$. Writing $\phi(\mathbf x)=\sum_{lm}r^{-1}\varphi_{lm}(r)Y_l^m(\theta,\phi)$ and discretising the radius, $r=ja$ with $j=1,\dots,N$, gives one independent radial chain per $(l,m)$:

$$
H=\sum_{lm}H_l,\qquad H_l=\frac{1}{2a}\sum_{j=1}^{N}\left[\pi_{lm,j}^2+\Big(j+\tfrac12\Big)^2\Big(\frac{\varphi_{lm,j}}{j}-\frac{\varphi_{lm,j+1}}{j+1}\Big)^2+\frac{l(l+1)}{j^2}\varphi_{lm,j}^2\right].
\tag{1.3}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\varphi_{lm,j}$, $\pi_{lm,j}$ | radial field of angular momentum $(l,m)$ at radius $ja$, and its conjugate momentum | dimensionless |
| $a$ | radial lattice spacing (the ultraviolet cutoff) | length, mass dimension $-1$ |
| $N$ | number of radial sites; the system is a ball of radius $Na$ | dimensionless |
| $l$, $m$ | angular-momentum quantum numbers | dimensionless |

Angles are not discretised; the $l(l+1)/j^2$ term makes chains with $l\gg j$ stiff and nearly unentangled. A ball of radius $R=(n+\tfrac12)a$ is the first $n$ sites of every chain, so

$$
S(R)=\sum_{l=0}^{\infty}(2l+1)\,S_l(n),\qquad S(R)\simeq\kappa\,\frac{R^2}{a^2}\quad(R\gg a),\qquad \kappa\approx0.295 .
\tag{1.4}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $S_l(n)$ | entropy (1.2) of the first $n$ sites of chain $l$ | nats |
| $\kappa$ | area-law coefficient for this regulator | dimensionless |

Script 02 evaluates (1.4) for $R$ up to $60.5a$ and finds $\kappa=0.2954$ (Srednicki quoted 0.30); a fit allowing an $R^3$ term returns a coefficient of order $10^{-9}$. The partial waves that contribute are those with $l$ up to a few times $R/a$, the angular resolution of a sphere of radius $R$ with cutoff $a$; there are $\sim(R/a)^2$ of them, each contributing an order-one entropy from the oscillators next to the boundary. Bombelli, Koul, Lee and Sorkin (1986) had found the same scaling, motivated by black-hole entropy.

In general, with a finite correlation length (or at a critical point in more than one dimension), the correlations that make $\rho_A$ mixed are concentrated within a few cutoff lengths of $\partial A$, and each boundary patch of size $\epsilon^{d-1}$ contributes an order-one entropy:

$$
S_A=c_{d-1}\frac{\lvert\partial A\rvert}{\epsilon^{d-1}}+\dots
\tag{1.5}
$$

- $d$: number of spatial dimensions (spacetime dimension $D=d+1$); $\lvert\partial A\rvert$: area of the boundary ($\text{length}^{d-1}$); $\epsilon$: short-distance cutoff (length); $c_{d-1}$: non-universal coefficient (dimensionless).

### 1.4 What is universal

The coefficient depends on the regulator, like the self-energy of a point charge. For a smooth region of size $R$ in a relativistic theory, locality makes the divergent terms local geometric integrals over $\partial A$, each with its own power of $\epsilon$:

$$
S_A=c_{d-1}\Big(\frac{R}{\epsilon}\Big)^{d-1}+c_{d-3}\Big(\frac{R}{\epsilon}\Big)^{d-3}+\dots+
\begin{cases}
(-1)^{\frac{d-1}{2}}\,4a\,\ln(R/\epsilon), & d\ \text{odd}\\
(-1)^{\frac{d}{2}}\,F, & d\ \text{even}
\end{cases}
\tag{1.6}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $c_{d-1},c_{d-3},\dots$ | regulator-dependent coefficients | dimensionless |
| $a$ | for a sphere at a conformal fixed point in odd $d$ (even spacetime dimension): the "$a$-type" trace-anomaly coefficient, normalised so that $a=c/12$ in $d=1$; not the lattice spacing | dimensionless |
| $F$ | universal constant term, for even $d$ (odd spacetime dimension) | dimensionless |

Under $\epsilon\to\lambda\epsilon$ every power-law term changes but the coefficient of the logarithm does not, so it is universal (for non-spherical regions in $d=3$ a second anomaly coefficient also enters). In odd spacetime dimension there is no logarithm, and the constant $F$ is universal if the regulator respects the geometry; mutual information (Section 4.6) defines it cleanly. In particular:

- $d=1$ (1+1 dimensions): $S=(c/3)\ln(l/\epsilon)$ for an interval at a critical point, $c$ the central charge (Section 3); this is (1.6) with $4a=c/3$.
- $d=2$: for a disk at a conformal fixed point, $S=\alpha R/\epsilon-F$ (Section 10); corners add logarithms with universal coefficients; topological phases have a constant $-\gamma$ (Section 6).
- $d=3$: for a sphere in a conformal field theory the logarithm is $-4a\ln(R/\epsilon)$, with $a$ the coefficient of the Euler density in the trace anomaly. For a conformally coupled real scalar, $a=1/360$ in this normalisation, so

$$
S(R)=\kappa\frac{R^2}{\epsilon^2}-\frac{1}{90}\ln\frac{R}{\epsilon}+\text{const}\qquad(\epsilon=a\ \text{for Srednicki's lattice}).
\tag{1.7}
$$

Script 02 recovers $-0.01102$ for the logarithm, 1% from $-1/90=-0.01111$, from a lattice that knows nothing about the trace anomaly: the subleading term is physics, the leading term is not.

## 2. Free fermions: the correlation-matrix method

The fermionic counterpart of (1.2) is the method of script 01. Take any Gaussian state of a quadratic Hamiltonian $H=\sum_{ij}t_{ij}c_i^\dagger c_j$ (ground state, thermal state, or an evolving Slater determinant), with block correlation matrix

$$
C_{ij}=\langle c_i^\dagger c_j\rangle,\qquad i,j\in A .
\tag{2.1}
$$

- $c_i$, $c_i^\dagger$: fermion annihilation and creation operators at site $i$ ($\{c_i,c_j^\dagger\}=\delta_{ij}$); $C$: Hermitian $\lvert A\rvert\times\lvert A\rvert$ matrix with eigenvalues $\nu_k\in[0,1]$.

**Claim (Peschel 2003).** The reduced density matrix is

$$
\rho_A=\frac{1}{Z_A}\exp\Big(-\sum_{ij\in A}h_{ij}\,c_i^\dagger c_j\Big),\qquad h^{T}=\ln\big[(\mathbb 1-C)\,C^{-1}\big].
\tag{2.2}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $h$ | single-particle entanglement Hamiltonian of $A$ | dimensionless |
| $Z_A$ | normalisation $\operatorname{Tr}e^{-\sum h_{ij}c_i^\dagger c_j}$ | dimensionless |

*Proof.* Every correlation function of operators inside $A$ is a correlation function of the global Gaussian state, so it obeys Wick's theorem with contractions given by $C$. A state on $\mathcal H_A$ is determined by the expectation values of all operators on $\mathcal H_A$. The Gaussian operator on the right of (2.2) also obeys Wick's theorem; choose $h$ so that its two-point function equals $C$, and the two states agree on every operator, hence are equal. To find $h$, diagonalise $h=\sum_k\varepsilon_k\,\varphi_k\varphi_k^\dagger$ and define $f_k=\sum_i\varphi_k(i)^*c_i$. Then $\rho_A\propto\prod_ke^{-\varepsilon_kf_k^\dagger f_k}$, each mode is thermal with occupation $\nu_k=(e^{\varepsilon_k}+1)^{-1}$, and $\langle c_i^\dagger c_j\rangle=\sum_k\varphi_k(i)^*\varphi_k(j)\nu_k$, i.e. $C^T$ has the eigenvectors of $h$ and eigenvalues $\nu_k$. $\square$

The entropy is a sum of binary entropies, and the Rényi entropies follow the same way:

$$
\varepsilon_k=\ln\frac{1-\nu_k}{\nu_k},\qquad S_A=-\sum_k\big[\nu_k\ln\nu_k+(1-\nu_k)\ln(1-\nu_k)\big],\qquad S_n=\frac{1}{1-n}\sum_k\ln\big[\nu_k^n+(1-\nu_k)^n\big].
\tag{2.3}
$$

- $\varepsilon_k$: single-particle entanglement energies (dimensionless); the many-body entanglement spectrum is $\{\sum_kn_k\varepsilon_k\}$, $n_k\in\{0,1\}$, shifted by $\ln Z_A$.

A $2^{\lvert A\rvert}$-dimensional problem has become $\lvert A\rvert$-dimensional; script 01 checks (2.3) against brute-force diagonalisation to $10^{-10}$. Only modes with $\nu_k$ away from 0 and 1 contribute. Pairing terms ($c_i^\dagger c_j^\dagger$) need the $2\lvert A\rvert$-dimensional Majorana correlation matrix instead, used in script 01 for the transverse-field Ising chain.

The test case for the rest of the module is the half-filled hopping chain, $H=-\tfrac12\sum_j(c_j^\dagger c_{j+1}+\text{h.c.})$, with dispersion $\epsilon_k=-\cos k$, Fermi momentum $k_F=\pi/2$ and Fermi velocity $v=1$. Its ground-state correlations on the infinite chain are

$$
C_{ij}=\int_{-k_F}^{k_F}\frac{dk}{2\pi}e^{ik(i-j)}=\frac{\sin[k_F(i-j)]}{\pi(i-j)},\qquad C_{ii}=\frac{k_F}{\pi}.
\tag{2.4}
$$

- $k$: lattice wavenumber ($a^{-1}$, in $[-\pi,\pi)$); $k_F$: Fermi wavenumber.

The kernel (2.4) is the sinc kernel of band-limited signals: $C_A$ is the matrix whose eigenvectors are the discrete prolate spheroidal sequences (Slepian 1978), the tapers of Thomson's multitaper spectral analysis that seismologists use routinely. Its eigenvalues are close to 1 for about $k_Fl/\pi$ modes, close to 0 for most of the rest, and intermediate for a number of modes that grows only as $\ln l$ (the transition band). Each intermediate mode contributes order $\ln2$: that is where the logarithm of Section 3 comes from in this model, with the Fermi points playing the role of the band edges.

## 3. The replica trick and two-dimensional conformal field theory

### 3.1 Rényi entropies as partition functions

The vacuum wavefunctional $\Psi[\varphi]=\langle\varphi\vert0\rangle$ is a Euclidean path integral over the half-plane $\tau<0$ ([Module 12](../12-path-integrals/README.md)), so $\langle\varphi'\vert\rho\vert\varphi\rangle=\Psi[\varphi']\Psi^*[\varphi]$ is the path integral over the plane slit along $\tau=0$, with $\varphi'$ just above the slit and $\varphi$ just below. Tracing over $B$ sews the slit closed along $B$, leaving a slit along $A$. Gluing the upper edge of the slit in copy $j$ to the lower edge in copy $j+1$, for $n$ copies, computes $\operatorname{Tr}\rho_A^n$:

$$
\operatorname{Tr}\rho_A^n=\frac{Z_n}{Z_1^{\,n}},\qquad S_A=\lim_{n\to1}\frac{1}{1-n}\ln\frac{Z_n}{Z_1^n}=-\frac{\partial}{\partial n}\Big(\ln Z_n-n\ln Z_1\Big)\Big\vert_{n=1}.
\tag{3.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $Z_n$ | Euclidean partition function on the $n$-sheeted surface $\mathcal R_n$ branched over the endpoints of $A$ | dimensionless |
| $Z_1$ | partition function on the plane; the denominator normalises $\operatorname{Tr}\rho_A=1$ | dimensionless |

This is the replica trick: compute for integer $n\ge2$, then continue to $n\to1$ (uniquely, by Carlson's theorem, if $\operatorname{Tr}\rho_A^n$ is analytic and not too fast-growing in $n$). Equivalently, the branch points are local "twist fields" $\mathcal T_n$, $\tilde{\mathcal T}_n$ of the $n$-fold product theory that permute the copies cyclically, and $\operatorname{Tr}\rho_A^n=\langle\mathcal T_n(u)\tilde{\mathcal T}_n(v)\rangle$ for $A=[u,v]$.

### 3.2 The interval in a CFT

In a two-dimensional conformal field theory the holomorphic stress tensor $T(w)$ transforms under a conformal map $w\to\zeta$ as

$$
T(w)=\Big(\frac{d\zeta}{dw}\Big)^2T(\zeta)+\frac{c}{12}\{\zeta,w\},\qquad \{\zeta,w\}=\frac{\zeta'''}{\zeta'}-\frac32\Big(\frac{\zeta''}{\zeta'}\Big)^2 .
\tag{3.2}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $w=x+i\tau$ | complex Euclidean coordinate | length |
| $T(w)$ | holomorphic component of the stress tensor, normalised as $T=-2\pi T_{ww}$ | $\text{length}^{-2}$ |
| $c$ | central charge: $c=1$ for a free boson or a Dirac fermion, $c=\tfrac12$ for a Majorana fermion (critical Ising) | dimensionless |
| $\{\zeta,w\}$ | Schwarzian derivative | $\text{length}^{-2}$ |

The anomalous term is the only place $c$ enters; it is also what gives the Casimir energy $-\pi c/6L$ of a CFT on a circle of circumference $L$ (with velocity 1). The map

$$
\zeta=\Big(\frac{w-u}{w-v}\Big)^{1/n}
\tag{3.3}
$$

unfolds $\mathcal R_n$ onto the plane: going $n$ times round $u$ on $\mathcal R_n$ is once round $\zeta=0$. On the plane $\langle T(\zeta)\rangle=0$. Using $\{z^{1/n},z\}=(1-n^{-2})/2z^2$ and that the inner Möbius map has zero Schwarzian,

$$
\langle T(w)\rangle_{\mathcal R_n}=\frac{c}{24}\Big(1-\frac{1}{n^2}\Big)\frac{(v-u)^2}{(w-u)^2(w-v)^2}.
\tag{3.4}
$$

In the $n$-copy theory the total stress tensor is the sum over sheets, so its expectation value with the twist fields inserted is $n$ times (3.4). The conformal Ward identity says that a pair of primary operators of weight $h$ at $u$ and $v$ gives exactly $h(v-u)^2/[(w-u)^2(w-v)^2]$. Therefore the twist field is a primary of weight

$$
h_n=\bar h_n=\frac{c}{24}\Big(n-\frac1n\Big),\qquad \operatorname{Tr}\rho_A^n=c_n\Big(\frac{l}{\epsilon}\Big)^{-\frac{c}{6}(n-\frac1n)},
\tag{3.5}
$$

and hence (Holzhey, Larsen and Wilczek 1994; Calabrese and Cardy 2004)

$$
S_n(A)=\frac{c}{6}\Big(1+\frac1n\Big)\ln\frac{l}{\epsilon}+c_n',\qquad S_A=\frac{c}{3}\ln\frac{l}{\epsilon}+c_1'.
\tag{3.6}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $h_n,\bar h_n$ | holomorphic and antiholomorphic weights of the twist field | dimensionless |
| $l=v-u$ | length of the interval | length |
| $\epsilon$ | ultraviolet cutoff (lattice spacing) | length |
| $c_n$, $c_n'=\ln c_n/(1-n)$ | non-universal constants | dimensionless |

The "area" of the boundary of an interval is two points, each contributing $(c/6)\ln(l/\epsilon)$. All Rényi entropies are fixed by $c$, with $S_n/S_1=(1+1/n)/2$. Script 01 fits $c=1.0001$ for the hopping chain from blocks of 8 to 512 sites. The constant is a property of the lattice: for even $l$, $S-\tfrac13\ln l$ converges to $0.72607=\tfrac13\ln2+0.49502$, the value obtained exactly by Jin and Korepin (2004) from the Fisher–Hartwig asymptotics of Toeplitz determinants.

### 3.3 Finite size, finite temperature, boundaries, mass

Any geometry that is a conformal image of the plane follows by mapping the two-point function of twist fields. Two cases matter most.

*A ring of circumference $L$.* The map $w\to e^{2\pi iw/L}$ takes the plane to a cylinder of circumference $L$ in space, which replaces $l$ by the chord length:

$$
S_A=\frac{c}{3}\ln\Big[\frac{L}{\pi\epsilon}\sin\frac{\pi l}{L}\Big]+c_1'.
\tag{3.7}
$$

*Temperature $T=1/\beta$, infinite line.* The cylinder is now periodic in imaginary time, so $L\to i\beta v$:

$$
S_A=\frac{c}{3}\ln\Big[\frac{\beta v}{\pi\epsilon}\sinh\frac{\pi l}{\beta v}\Big]+c_1'\ \xrightarrow{\ l\gg\beta v\ }\ \frac{\pi c}{3}\frac{T}{v}\,l .
\tag{3.8}
$$

- $L$: system size (length); $\beta=1/T$: inverse temperature (energy$^{-1}$, $k_B=1$); $v$: velocity of the critical modes (velocity; 1 in a relativistic theory, $\hbar=1$).

For $l\ll\beta v$ this is the zero-temperature logarithm; for $l\gg\beta v$ it is extensive, with the thermal entropy density of a CFT, $s=\pi cT/3v$; the crossover length is $\xi_T=\beta v/\pi$. The same $c$ fixes the low-temperature specific heat per length, $\pi cT/3v$ (Blöte, Cardy and Nightingale 1986; Affleck 1986), which is how $c$ is measured in a material (Worked example 1). Script 01 confirms (3.7) and (3.8), and that the large-$l$ slope equals the lattice entropy density to $10^{-3}$.

*Boundaries and masses.* An interval of length $l$ ending at the boundary of a half-line has one entangling point, and $S=(c/6)\ln(2l/\epsilon)+\tilde c_1'$. Off criticality, with correlation length $\xi\gg\epsilon$ and $l\gg\xi$, each entangling point contributes $(c/6)\ln(\xi/\epsilon)$:

$$
S_A\simeq\mathcal A\,\frac{c}{6}\ln\frac{\xi}{\epsilon},
\tag{3.9}
$$

- $\mathcal A$: number of boundary points of $A$ (dimensionless); $\xi$: correlation length (length).

so a gapped chain obeys an area law with a coefficient that diverges logarithmically as the gap closes. Section 4.3 verifies (3.9) exactly for the transverse-field Ising chain.

## 4. Modular Hamiltonians, the Unruh effect and the Reeh–Schlieder theorem

### 4.1 The modular Hamiltonian

Any density matrix with full rank can be written as a Gibbs state,

$$
\rho_A=\frac{e^{-K_A}}{\operatorname{Tr}e^{-K_A}},
\tag{4.1}
$$

- $K_A$: modular (or entanglement) Hamiltonian of $A$, a dimensionless Hermitian operator on $\mathcal H_A$; its eigenvalues are the entanglement spectrum.

In general $K_A$ is non-local, but for the vacuum and the simplest regions it is local and known exactly.

### 4.2 The Bisognano–Wichmann theorem

Take $A$ to be the half-space $x^1>0$ at $t=0$, in the vacuum of a Lorentz-invariant theory. By Section 3.1, $\rho_A$ is the path integral over the Euclidean $(x^1,\tau)$ plane slit along $x^1>0$. In polar coordinates $x^1=r\cos\theta$, $\tau=r\sin\theta$, going from the lower lip ($\theta=0^+$) to the upper lip ($\theta=2\pi^-$) is evolution in angle through $2\pi$, and Euclidean rotations are generated by the Wick-rotated boost

$$
K=\int_{x^1>0}d^{d}x\;x^1\,T_{00}(\mathbf x),
\tag{4.2}
$$

so the path integral computes $\langle\varphi'\vert e^{-2\pi K}\vert\varphi\rangle$, and

$$
\rho_A=\frac{e^{-2\pi K}}{Z},\qquad K_A=2\pi K .
\tag{4.3}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $T_{00}$ | energy density | mass dimension $d+1$ |
| $K$ | generator of boosts restricted to the right wedge | dimensionless |
| $x^1$ | distance from the entangling plane | length |

This is the Bisognano–Wichmann theorem (1975, 1976), proved for Wightman fields without path integrals (the modular operator of the wedge algebra is $e^{-2\pi K}$). The half-space is thermal with respect to the boost, with a local inverse temperature $2\pi x^1$ that vanishes at the entangling surface. In a regulated theory the logarithmic coordinate $\ln x^1$ runs over a length $W\approx\ln(\xi/\epsilon)$, so for a free field the entanglement spectrum is equally spaced with spacing $\propto\pi^2/W$. For a CFT a conformal map takes the wedge to a ball of radius $R$ (Hislop and Longo 1982; Casini, Huerta and Myers 2011):

$$
K_{\text{ball}}=2\pi\int_{\lvert\mathbf x\rvert<R}d^dx\;\frac{R^2-\lvert\mathbf x\rvert^2}{2R}\,T_{00}(\mathbf x).
\tag{4.4}
$$

- $R$: radius of the ball (length). In $d=1$ the ball is the interval $(-R,R)$, and the weight $\beta(x)=2\pi(R^2-x^2)/2R$ vanishes linearly at both ends.

### 4.3 A lattice check: the corner transfer matrix

For a gapped lattice model the analogue of (4.3) can be exact. For the transverse-field Ising chain $H=-\sum_j\sigma^z_j-\lambda\sum_j\sigma^x_j\sigma^x_{j+1}$, Baxter's corner transfer matrices give the half-chain reduced density matrix as the exponential of the lattice boost operator, and its single-particle entanglement energies (Peschel, Kaulke and Legeza 1999) are

$$
\varepsilon_j=\begin{cases}(2j+1)\,\varepsilon,&\lambda<1\\ 2j\,\varepsilon,&\lambda>1\end{cases},\qquad \varepsilon=\pi\frac{K(k')}{K(k)},\quad k=\min(\lambda,\lambda^{-1}),\ k'=\sqrt{1-k^2},
\tag{4.5}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\lambda$ | ratio of Ising coupling to transverse field; $\lambda=1$ is the critical point | dimensionless |
| $j=0,1,2,\dots$ | level index | dimensionless |
| $K(k)$ | complete elliptic integral of the first kind, modulus $k$ | dimensionless |

Script 01 reproduces (4.5) to $10^{-5}$ from a 400-site chain. Near criticality $K(k)\simeq\ln(4/k')$, so $\varepsilon\simeq\pi^2/\ln(16/(1-\lambda^2))$, an equally spaced spectrum with spacing $\propto1/\ln\xi$. Summing the binary entropies of equally spaced levels, $S\simeq\varepsilon^{-1}\tfrac12\int_0^\infty dx\,[\ln(1+e^{-x})+x/(e^x+1)]=\pi^2/12\varepsilon\simeq\tfrac1{12}\ln\xi$, which is (3.9) with $c=\tfrac12$ and one entangling point. For an interval of the critical hopping chain the two lowest positive levels have ratio 3.05 at $l=512$, approaching the odd-integer ratio 3 that (4.4) predicts.

### 4.4 The Unruh effect

Rindler coordinates cover the right wedge $x^1>\lvert t\rvert$: $t=\xi\sinh\eta$, $x^1=\xi\cosh\eta$. Boosts shift the rapidity $\eta$. An observer at fixed $\xi$ has proper time $\tau_p=\xi\eta$ and proper acceleration $a=1/\xi$. The generator of that observer's proper-time translations is $H_{\tau}=K/\xi$, so (4.3) reads $\rho_A\propto e^{-2\pi\xi H_\tau}$: the observer sees the Minkowski vacuum as a thermal state at

$$
T_U=\frac{a}{2\pi}=\frac{\hbar a}{2\pi ck_B}=4.06\times10^{-21}\,\text{K}\times\frac{a}{1\ \text{m s}^{-2}} .
\tag{4.6}
$$

- $a$: proper acceleration ($\text{m s}^{-2}$ in the SI form); $T_U$: Unruh temperature (K).

This is the Unruh effect (Fulling 1973; Davies 1975; Unruh 1976); the position dependence $1/2\pi\xi$ is Tolman's law. In terms of modes, the Minkowski vacuum pairs Rindler modes of the left ($L$) and right ($R$) wedges:

$$
\lvert0_M\rangle=\prod_{\omega,\mathbf k_\perp}\sqrt{1-e^{-2\pi\omega}}\sum_{n=0}^{\infty}e^{-\pi\omega n}\,\lvert n\rangle_L\lvert n\rangle_R ,
\tag{4.7}
$$

- $\omega$: dimensionless boost frequency ($K$ eigenvalue); $\lvert n\rangle_{L,R}$: Rindler number states; $\mathbf k_\perp$: transverse momentum.

a product of two-mode squeezed vacua ([Module 15](../15-entanglement-theory/README.md), Section 8.1) with $\tanh r=e^{-\pi\omega}$, each half thermal with Boltzmann factor $e^{-2\pi\omega}$. "Thermal" means the restriction of an entangled pure state to one wedge; operationally, a two-level (Unruh–DeWitt) detector on the accelerated trajectory is excited at the Boltzmann rate set by $T_U$. No direct detection exists (2026). Analogue experiments, such as matter-wave emission from a Bose–Einstein condensate with modulated interactions (Hu, Feng, Zhang and Chin 2019), test the kinematics, not the vacuum of a fundamental field. Hawking radiation has the same structure ([Module 28](../28-curved-spacetime-holography/README.md)).

### 4.5 Reeh–Schlieder, and why a region has no entropy

**Reeh–Schlieder theorem (1961).** In a relativistic QFT, for any open region $\mathcal O$ of spacetime, however small, the vectors $P\vert0\rangle$, with $P$ any polynomial in fields smeared in $\mathcal O$, are dense in the whole Hilbert space.

Operators in a small laboratory, acting on the vacuum, can approximate any state, including one with a particle on the Moon. There is no signalling: the operators are not unitary, and the success amplitude is tiny. This is the field-theory version of the fact that, for a maximally entangled state, Alice's operators generate all of Bob's states. Consequences: no local operator annihilates the vacuum, and local algebras are of von Neumann type $\text{III}_1$, with no trace, no density matrices and no finite entropy (Witten 2018). The divergence of (1.5) states that the vacuum is infinitely entangled at short distances across any surface.

### 4.6 Finite quantities: mutual information and relative entropy

Quantities that compare two states, or two separated regions, are finite and regulator-independent. For disjoint $A$ and $B$,

$$
I(A{:}B)=S_A+S_B-S_{A\cup B}\ \ge0 .
\tag{4.8}
$$

- $I(A{:}B)$: mutual information (nats). The boundary divergences of $S_A$ and $S_B$ cancel against those of $S_{A\cup B}$ when the regions are separated by a finite distance.

For the Dirac fermion in 1+1 dimensions, intervals of lengths $l_1$, $l_2$ a distance $d$ apart (Casini, Fosco and Huerta 2005):

$$
I(A{:}B)=\frac13\ln\frac{(l_1+d)(l_2+d)}{d\,(l_1+l_2+d)} .
\tag{4.9}
$$

Script 01 reproduces (4.9) on the lattice to 0.001 for $d\ge4$. Mutual information bounds every connected correlation (Wolf, Verstraete, Hastings and Cirac 2008): by Pinsker's inequality $S(\rho\Vert\sigma)\ge\tfrac12\lVert\rho-\sigma\rVert_1^2$ applied to $\rho_{AB}$ and $\rho_A\otimes\rho_B$,

$$
I(A{:}B)\ \ge\ \frac{\big(\langle O_AO_B\rangle-\langle O_A\rangle\langle O_B\rangle\big)^2}{2\lVert O_A\rVert^2\lVert O_B\rVert^2},
\tag{4.10}
$$

- $O_A$, $O_B$: any bounded operators on $A$ and $B$; $\lVert\cdot\rVert$: operator norm.

The relative entropy $S(\rho_A\Vert\sigma_A)=\operatorname{Tr}\rho_A(\ln\rho_A-\ln\sigma_A)$ of two states of one region is also finite. With $\sigma_A=e^{-K_A}/Z$ it equals $\Delta\langle K_A\rangle-\Delta S_A\ge0$, which vanishes to first order around $\sigma$, giving the first law of entanglement

$$
\delta S_A=\delta\langle K_A\rangle
\tag{4.11}
$$

for first-order variations. With (4.4), $\delta S$ of a ball is a weighted integral of the energy density, the identity from which holography derives the linearised Einstein equations ([Module 28](../28-curved-spacetime-holography/README.md)).

## 5. Area laws on the lattice: theorems and violations

### 5.1 Lieb–Robinson bounds

A lattice has no exact light cone, but it has an effective one. For $H=\sum_Xh_X$ with each term $h_X$ supported on a set of bounded diameter and bounded norm, Lieb and Robinson (1972) proved

$$
\big\lVert[O_A(t),O_B]\big\rVert\ \le\ C\,\lVert O_A\rVert\,\lVert O_B\rVert\,e^{-(\mathrm{dist}(A,B)-v_{\mathrm{LR}}\lvert t\rvert)/\xi_{\mathrm{LR}}},
\tag{5.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $O_A(t)=e^{iHt}O_Ae^{-iHt}$ | operator supported on $A$, in the Heisenberg picture | |
| $v_{\mathrm{LR}}$ | Lieb–Robinson velocity, of order (interaction strength) $\times$ (range) | sites per unit time |
| $C$, $\xi_{\mathrm{LR}}$ | constants depending on the lattice and interaction | dimensionless, sites |

The proof expands $O_A(t)$ in nested commutators with $H$: a commutator that reaches $B$ needs at least $\mathrm{dist}(A,B)$ factors of $H$, so it is suppressed by $(v\lvert t\rvert)^n/n!$ with $n\ge\mathrm{dist}(A,B)$. For the hopping chain this is exact and explicit: $\{c_x(t),c_0^\dagger\}=[e^{-iht}]_{x0}=i^{\lvert x\rvert}J_{\lvert x\rvert}(t)$, a Bessel function, and

$$
\lvert J_x(t)\rvert\le\frac{(t/2)^{\lvert x\rvert}}{\lvert x\rvert!},
\tag{5.2}
$$

- $J_x$: Bessel function of the first kind of integer order $x$; $t$ in units where the maximal group velocity is 1.

which is super-exponentially small for $\lvert x\rvert\gg et/2$. Script 03 verifies both statements: the front travels at the maximum group velocity, and the precursor outside it is evanescent, below $10^{-8}$ by $\lvert x\rvert=1.5t+10$. Lieb–Robinson bounds imply exponential decay of correlations in gapped ground states (Hastings and Koma 2006) and bound entanglement growth by $O(v_{\mathrm{LR}}\lvert\partial A\rvert)$ per unit time (Bravyi, Hastings and Verstraete 2006).

### 5.2 Gapped ground states

**Theorem (Hastings 2007).** For a one-dimensional Hamiltonian with finite-range interactions, local dimension $q$ and a unique ground state separated by a gap $\Delta$, the entropy of any interval is bounded by a constant independent of its length, $S\le S_{\max}(\Delta,q,v_{\mathrm{LR}})$.

Hastings's constant grows as $e^{O(v_{\mathrm{LR}}\ln q/\Delta)}$; Arad, Kitaev, Landau and Vazirani (2013) made it polynomial in $\ln q/\Delta$. In two and more dimensions the area law for gapped ground states is believed but unproved in general (2026); it is proved for special classes, including two-dimensional frustration-free Hamiltonians with a local gap (Anshu, Arad and Gosset 2022), and for gapped quadratic bosons and fermions in any dimension (Plenio, Eisert, Dreissig and Cramer 2005; reviewed by Eisert, Cramer and Plenio 2010). Equation (3.9) shows how the bound diverges as $\Delta\to0$.

### 5.3 Thermal states: an area law for mutual information

At $T>0$ the entropy of a region is extensive, but its mutual information with the rest obeys an area law, with a two-line proof (Wolf, Verstraete, Hastings and Cirac 2008). Split $H=H_A+H_B+H_\partial$, where $H_\partial$ contains the terms that cross the boundary. The Gibbs state $\rho$ minimises the free energy $F(\sigma)=\operatorname{Tr}\sigma H-TS(\sigma)$, so $F(\rho)\le F(\rho_A\otimes\rho_B)$. The $H_A$ and $H_B$ terms are equal on both sides because the marginals agree, leaving

$$
I(A{:}B)\ \le\ \beta\,\operatorname{Tr}\big[(\rho_A\otimes\rho_B-\rho)H_\partial\big]\ \le\ 2\beta\lVert H_\partial\rVert\ \propto\ \beta\,\lvert\partial A\rvert .
\tag{5.3}
$$

- $\beta=1/T$; $\lVert H_\partial\rVert$: norm of the boundary terms, proportional to the number of bonds cut.

Tajik et al. (2023) tested this bound in a one-dimensional quantum-field simulator (Section 9).

### 5.4 Violations: critical points and Fermi surfaces

In one dimension a critical ground state violates the area law logarithmically, by (3.6). In higher dimensions, critical bosonic theories (relativistic CFTs, free massless scalars) still obey the area law, with universal subleading terms; script 02 is an example. The robust violation comes from a Fermi surface. Widom's conjecture on the asymptotics of truncated Fourier operators, applied to entanglement by Gioev and Klich (2006) and proved by Sobolev (2013), gives for free fermions for a region $L\Omega$ (a fixed shape $\Omega$ scaled by $L$) and a Fermi sea $\Gamma$ in $d$ dimensions

$$
S=\frac{L^{d-1}\ln L}{12\,(2\pi)^{d-1}}\int_{\partial\Omega}\int_{\partial\Gamma}\big\lvert\mathbf n_x\cdot\mathbf n_k\big\rvert\,dS_x\,dS_k+o(L^{d-1}\ln L) .
\tag{5.4}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\Omega$, $\partial\Omega$ | shape of the region (unit size) and its boundary | dimensionless |
| $\Gamma$, $\partial\Gamma$ | Fermi sea and Fermi surface in momentum space | $a^{-d}$, $a^{-(d-1)}$ |
| $\mathbf n_x$, $\mathbf n_k$ | unit normals to $\partial\Omega$ and $\partial\Gamma$ | dimensionless |
| $dS_x$, $dS_k$ | surface elements | |

The physics is one-dimensional: each pair of Fermi points along a line crossing the boundary contributes $\tfrac13\ln L$, as in a chain, and the integral counts these channels. In $d=1$ the region is an interval with two endpoints and the Fermi surface is two points, so the double integral is $2\times2=4$ and (5.4) gives $\tfrac13\ln L$, the CFT result with $c=1$. For a strip of width $l$ on a cylinder of circumference $L_y$, the transverse momentum $k_y$ is conserved, the problem splits into $L_y$ chains, and every chain whose $k_y$ crosses the Fermi surface contributes $\tfrac13\ln l$. Script 01 finds $dS/d\ln l=10.002$ for the half-filled square lattice with $L_y=32$, where 30 channels cross: the prediction is $30/3=10$. The entanglement of a metal is therefore $\propto L^{d-1}\ln L$, more than any gapped or bosonic critical state.

## 6. Topological entanglement entropy and the entanglement spectrum

### 6.1 The constant term

In a gapped two-dimensional phase with topological order the entropy of a disk-like region with smooth boundary of length $L$ is (Kitaev and Preskill 2006; Levin and Wen 2006)

$$
S_A=\alpha L-\gamma+O(e^{-L/\xi}),\qquad \gamma=\ln\mathcal D,\qquad \mathcal D=\sqrt{\textstyle\sum_a d_a^2} .
\tag{6.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\alpha$ | non-universal area-law coefficient | $\text{length}^{-1}$ |
| $\gamma$ | topological entanglement entropy | nats |
| $d_a$ | quantum dimension of anyon type $a$ ($d_a=1$ for abelian anyons) | dimensionless |
| $\mathcal D$ | total quantum dimension | dimensionless |

For the toric code (four abelian anyons) $\mathcal D=2$; for the $\nu=1/m$ Laughlin state $\mathcal D=\sqrt m$. The toric code makes (6.1) transparent. Its ground state, in the $\sigma^z$ basis with spins on links, is the equal-weight superposition of all closed-loop configurations of flipped spins ([Module 26](../26-topological-phases/README.md)). Cut out a region $A$ whose boundary crosses $n_\partial$ links. Inside and outside are linked only through the pattern of occupied boundary links, and closure makes the number of occupied links even. The Schmidt decomposition is labelled by the $2^{n_\partial-1}$ allowed patterns, all with equal weight:

$$
S_A=(n_\partial-1)\ln2 .
\tag{6.2}
$$

- $n_\partial$: number of links cut by $\partial A$ (dimensionless).

The $-\ln2$ is a global constraint, invisible to any local measurement near the boundary. To isolate $\gamma$ from a region with corners and an unknown $\alpha$, Kitaev and Preskill took three regions $A,B,C$ meeting at a point and forming a disk:

$$
S_{\mathrm{topo}}=S_A+S_B+S_C-S_{AB}-S_{BC}-S_{CA}+S_{ABC}=-\gamma ,
\tag{6.3}
$$

in which every boundary and corner contribution cancels. Levin and Wen used an annulus instead. Satzinger et al. (2021) prepared the toric-code ground state on 31 superconducting qubits and, from second Rényi entropies (for this state all Rényi entropies coincide), measured $S_{\mathrm{topo}}\approx-0.95\ln2$ (Worked example 3).

### 6.2 The entanglement spectrum

Li and Haldane (2008) observed that the spectrum of $K_A$ for a quantum Hall state, organised by momentum along the cut, reproduces the counting of the chiral edge theory: $1,1,2,3,5,7,\dots$ states for a chiral boson. The reason is Bisognano–Wichmann in a gapped setting: $K_A$ is, to leading order, a boundary Hamiltonian at an effective temperature set by the bulk correlation length, $K_A\simeq\beta_{\mathrm{eff}}H_{\mathrm{edge}}$ (Qi, Katsura and Ludwig 2012). The spectrum carries more information than $S_A$: its degeneracies diagnose symmetry-protected phases (the spin-1 Haldane chain has an exactly two-fold degenerate entanglement spectrum; Pollmann, Turner, Berg and Oshikawa 2010).

## 7. Tensor networks: a geometry of entanglement

A matrix product state (MPS) of $N$ sites with local dimension $q$ is

$$
\lvert\psi\rangle=\sum_{s_1\dots s_N}\operatorname{Tr}\big[A^{[1]s_1}A^{[2]s_2}\cdots A^{[N]s_N}\big]\lvert s_1\dots s_N\rangle ,\qquad S_A\le\ln\chi\ \ \text{for any cut}.
\tag{7.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $s_j$ | basis state of site $j$, $s_j=1,\dots,q$ | |
| $A^{[j]s_j}$ | $\chi\times\chi$ matrices (one for each $s_j$) | dimensionless |
| $\chi$ | bond dimension | dimensionless |

Cutting one bond leaves a Schmidt decomposition with at most $\chi$ terms, so an MPS obeys an area law by construction. The converse is why DMRG works: a chain whose Rényi entropies $S_\alpha$ for some $\alpha<1$ obey an area law is approximated to accuracy $\varepsilon$ with $\chi$ polynomial in $N/\varepsilon$ (Verstraete and Cirac 2006; Schuch, Wolf, Verstraete and Cirac 2008). A volume-law state needs $\chi\sim q^{N/2}$. At a critical point a finite $\chi$ imposes an effective correlation length $\xi_\chi\propto\chi^{\kappa}$, with $\kappa=6/[c(\sqrt{12/c}+1)]$ (Pollmann, Mukerjee, Turner and Moore 2009), so the logarithm (3.6) is reproduced up to $\tfrac{c}{6}\ln\xi_\chi$.

A projected entangled-pair state (PEPS; Verstraete and Cirac 2004) puts a tensor with one bond per neighbour at each site of a two-dimensional lattice, so $S_A\le\lvert\partial A\rvert\ln\chi$: the area law is built into the geometry. Exact contraction of a PEPS is #P-hard in general.

The multiscale entanglement renormalisation ansatz (MERA; Vidal 2007) is a hierarchical circuit for critical states: at each scale, two-site unitaries ("disentanglers") remove short-range entanglement and isometries map two sites to one. The causal cone of a block of $l$ sites has bounded width at every scale and closes after about $\log_2l$ scales, each contributing a bounded number of cut bonds, so

$$
S_A\ \lesssim\ \text{const}\times\ln\chi\,\log_2l ,
\tag{7.2}
$$

the logarithm of a 1+1-dimensional CFT. MERA is a discrete multiresolution analysis. A wavelet filter bank splits a signal into coarse and detail halves at each scale with orthogonal filters; the Haar transform is a MERA with trivial disentanglers. Evenbly and White (2016) built MERAs for the critical Ising chain (free fermions) whose layers are Daubechies-type wavelet transforms, made rigorous for free fermions by Haegeman et al. (2018). The difference from seismic wavelet processing is the goal: an orthogonal wavelet transform makes a smooth signal sparse, a MERA layer makes an entangled state less entangled before coarse-graining it. With scale as an extra dimension the network is a discretised hyperbolic plane in which $S_A$ is the length of the minimal cut separating $A$, a lattice version of the Ryu–Takayanagi formula (Swingle 2012; [Module 28](../28-curved-spacetime-holography/README.md)).

## 8. Entanglement dynamics

### 8.1 Quenches and the quasiparticle picture

Prepare a low-entanglement state, such as the ground state of one Hamiltonian, and evolve it with another, $H$ (a "quench"). The initial state has extensive energy above the ground state of $H$ and acts as a uniform source of pairs of quasiparticles with momenta $\pm k$, entangled only with each other (Calabrese and Cardy 2005). After time $t$ the members of a pair created at $x_0$ are at $x_0\pm v_kt$, with $v_k=d\epsilon_k/dk$. A pair contributes its entanglement $s(k)$ to $S_A$ only if exactly one member is in $A$. For an interval of length $l$, the set of $x_0$ for which this holds has length $2\min(2\lvert v_k\rvert t,l)$; integrating over pairs (each counted once, so a factor $\tfrac12$ against an integral over all $k$) gives

$$
S_A(t)=\int_{-\pi}^{\pi}\frac{dk}{2\pi}\,s(k)\,\min\big(2\lvert v_k\rvert t,\ l\big),
\tag{8.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $v_k$ | group velocity of mode $k$ | sites per unit time |
| $s(k)$ | entropy carried by the pair containing mode $k$; for free fermions $s(k)=-n_k\ln n_k-(1-n_k)\ln(1-n_k)$, with $n_k$ the conserved mode occupation | nats |

$S$ grows linearly until $t\approx l/2v_{\max}$ and saturates at $l\int s(k)\,dk/2\pi$, the thermodynamic entropy of the stationary state (a generalised Gibbs ensemble for an integrable model). For free fermions (8.1) is exact in the scaling limit $t,l\to\infty$ at fixed $t/l$ (Fagotti and Calabrese 2008). For the Néel state $\lvert1010\dots\rangle$ evolving under the hopping chain, $n_k=\tfrac12$ for every $k$, so $s=\ln2$ and $dS/dt=(4\ln2/\pi)v_{\max}=0.883\,v_{\max}$ nats per unit time ($v_{\max}$ in sites per unit time). (The Néel state breaks translation by one site, so its partners are $k$ and $k+\pi$, with relative velocity $2\lvert v_k\rvert$; Problem 9.) Script 03 measures 0.885, and saturation at $l\ln2$.

Chaotic systems have no stable quasiparticles, yet $S_A(t)$ still grows linearly, at an entanglement velocity $v_E<v_B\le v_{\mathrm{LR}}$, with $v_B$ the butterfly velocity of Section 8.4 (Kim and Huse 2013); in random circuits $S_A(t)$ is the free energy of a spacetime "membrane" (Nahum, Ruhman, Vijay and Haah 2017; Jonay, Huse and Nahum 2018). In a many-body-localised system it grows only as $\ln t$ (Bardarson, Pollmann and Moore 2012).

### 8.2 Eigenstate thermalisation and volume laws

The long-time state of an isolated chaotic system is described by the eigenstate thermalisation hypothesis (Deutsch 1991; Srednicki 1994): in the energy eigenbasis, matrix elements of local observables take the form

$$
\langle E_m\vert O\vert E_n\rangle=O(\bar E)\,\delta_{mn}+e^{-S_{\mathrm{th}}(\bar E)/2}f_O(\bar E,\omega)\,R_{mn},
\tag{8.2}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\lvert E_m\rangle$ | energy eigenstates | |
| $\bar E=(E_m+E_n)/2$, $\omega=E_m-E_n$ | mean energy and energy difference | energy |
| $O(\bar E)$ | microcanonical expectation value, a smooth function | units of $O$ |
| $S_{\mathrm{th}}(E)$ | thermodynamic entropy at energy $E$ | nats |
| $f_O$ | smooth spectral function; $R_{mn}$ random numbers of zero mean and unit variance | |

If local observables are thermal in each eigenstate, then for $A$ smaller than half the system $\rho_A$ is close to the Gibbs state of $A$ at the temperature fixed by $E$, and $S_A=s_{\mathrm{th}}(E)\lvert A\rvert$: excited eigenstates obey a volume law with the thermal entropy density as coefficient. At infinite temperature the comparison is a random state, with Page's mean ([Module 15](../15-entanglement-theory/README.md), eq. (10.4))

$$
\langle S_A\rangle=\sum_{k=n+1}^{mn}\frac1k-\frac{m-1}{2n}\ \approx\ \ln m-\frac{m}{2n},\qquad m=q^{\lvert A\rvert}\le n=q^{N-\lvert A\rvert}.
\tag{8.3}
$$

- $m$, $n$: Hilbert-space dimensions of $A$ and of the rest; $N$: total number of sites.

Script 03 diagonalises a 12-spin non-integrable Ising chain: half-chain entropy 0.35 nats in the ground state, 3.37 nats on average in mid-spectrum eigenstates, against the Page value 3.66. The deficit is genuine: energy conservation, which random states lack, lowers eigenstate entropies at the half cut by an amount of order one (Vidmar and Rigol 2017).

### 8.3 The Page curve

For a random-like pure state of $N$ qubits, a growing part $R$ of $k$ qubits has $S_R\approx k\ln2$ while $k<N/2$ and $(N-k)\ln2$ after (script 04, panel (a)). Page (1993) applied this to the radiation of an evaporating black hole: if evaporation is unitary, the radiation entropy must rise and then fall, peaking at the "Page time", whereas Hawking's calculation gives an entropy that keeps rising. The gravitational calculation of the turnover is in [Module 28](../28-curved-spacetime-holography/README.md).

### 8.4 Scrambling and out-of-time-order correlators

Where locally lost information goes is measured by the growth of a local operator $W$, through the out-of-time-order correlator (OTOC)

$$
C(x,t)=\tfrac12\big\langle[W_x(t),V_0]^\dagger[W_x(t),V_0]\big\rangle_\beta=1-\operatorname{Re}F(x,t),\qquad F=\big\langle W_x(t)^\dagger V_0^\dagger W_x(t)V_0\big\rangle_\beta,
\tag{8.4}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $W_x$, $V_0$ | unitary Hermitian local operators (e.g. Pauli operators) at sites $x$ and 0 | dimensionless |
| $\langle\cdot\rangle_\beta$ | thermal expectation value at inverse temperature $\beta$ | |
| $F(x,t)$ | out-of-time-order correlator; four operators not in time order | dimensionless |

$C$ is zero until the support of $W_x(t)$ reaches site 0 and approaches 1 once the operator has scrambled there. The front moves at the butterfly velocity $v_B\le v_{\mathrm{LR}}$; for brickwork circuits of Haar-random gates on qudits of dimension $q$, the front is a biased random walk with $v_B=(q^2-1)/(q^2+1)$ in units of the circuit light cone (Nahum, Vijay and Haah 2018; von Keyserlingk, Rakovszky, Pollmann and Sondhi 2018), $v_B=3/5$ for qubits. In systems with many degrees of freedom per site (large-$N$ models), $C$ grows exponentially before saturating, $C\sim N^{-1}e^{\lambda_Lt}$, and Maldacena, Shenker and Stanford (2016) proved

$$
\lambda_L\le\frac{2\pi k_BT}{\hbar}.
\tag{8.5}
$$

- $\lambda_L$: quantum Lyapunov exponent ($\text{s}^{-1}$); $T$: temperature (K). The $2\pi$ is the same as in (4.6): in both cases a periodic Euclidean direction (angle $2\pi$, or imaginary time $\beta$) is continued to real time.

Black holes and the Sachdev–Ye–Kitaev model saturate it. After the scrambling time $t_*\sim\lambda_L^{-1}\ln N$, thrown-in information is recoverable only from a large fraction of all degrees of freedom; Hayden and Preskill (2007) showed that a black hole past its Page time returns a thrown-in diary to a holder of its early radiation after about $t_*$.

### 8.5 Random circuits and measurement-induced transitions

Random unitary circuits are the minimal model of chaotic dynamics: only locality and unitarity. Gate averages map entanglement and OTOCs onto classical statistical mechanics, and script 04 shows a 12-qubit brickwork circuit's half-chain entropy growing linearly to the Page value.

Now interleave the unitary layers with projective measurements of each qubit with probability $p$ per layer (Li, Chen and Fisher 2018; Skinner, Ruhman and Nahum 2019; Chan, Nandkishore, Pretko and Smith 2019). Unitaries create entanglement at a rate proportional to the boundary, measurements destroy it at a rate proportional to the volume, yet the volume law survives a finite measurement rate: below $p_c$ the steady-state entropy is $\propto L$, above it the state obeys an area law. For Haar-random qubit circuits $p_c=0.17(1)$ (Zabalo et al. 2020); for the zeroth Rényi entropy the problem maps exactly to bond percolation, with $p_c=\tfrac12$. In the volume-law phase the circuit is a dynamically generated quantum error-correcting code: measurements cannot learn the encoded information fast enough to collapse it. Script 04 shows the two regimes for $L=8$, 10 and 12: at $p=0.05$ the entropy grows by 0.77 nats from $L=8$ to $L=12$, at $p=0.5$ it is $0.09$ nats for all three sizes.

The transition lives in individual quantum trajectories; the outcome-averaged state is maximally mixed for every $p>0$. Observing it naively requires repeating the same measurement record, at a cost $e^{O(pLt)}$. Experiments have circumvented this with a reference qubit whose purification diagnoses the phase (Noel et al. 2022, trapped ions), with mid-circuit readout on a few superconducting qubits, showing the volume-to-area crossover and a finite-size data collapse (Koh et al. 2023), and with space-time duality and classical decoding on up to 70 superconducting qubits (Google Quantum AI and collaborators, Hoke et al. 2023).

## 9. Measuring entanglement in the laboratory

Entropy is not an observable: it is a non-linear function of the state. Rényi entropies of integer order are linear in $n$ copies, through the swap trick

$$
\operatorname{Tr}\rho_A^2=\operatorname{Tr}\big[(\rho\otimes\rho)\,\mathbb F_A\big],
\tag{9.1}
$$

- $\mathbb F_A$: operator exchanging the two copies of $A$ (eigenvalues $\pm1$).

*Interference of twins.* Islam et al. (2015) prepared two copies of a four-site Bose–Hubbard chain in an optical lattice, interfered them on a tunnelling beam splitter and read the parity of each site's atom number, whose mean is $\langle\mathbb F_A\rangle$. Kaufman et al. (2016) used six-site chains to watch local entropies rise to thermal values while the global state stayed pure.

*Randomised measurements.* With one copy, apply independent Haar-random unitaries $u_j$ to the qubits of $A$ and measure in the computational basis, many times. For one qubit the Haar average of the two-copy projector $u^{\dagger\otimes2}\lvert ss'\rangle\langle ss'\rvert u^{\otimes2}$ is $(\mathbb 1+\mathbb F)/6$ if $s=s'$ and $(2\mathbb 1-\mathbb F)/6$ if not; weighting by $(-2)^{-D(s,s')}$ and summing gives $\mathbb F/2$. Taking the product over the qubits of $A$ (Elben et al. 2018; Brydges et al. 2019):

$$
\operatorname{Tr}\rho_A^2=2^{N_A}\sum_{\mathbf s,\mathbf s'}(-2)^{-D(\mathbf s,\mathbf s')}\ \overline{P_u(\mathbf s)P_u(\mathbf s')},
\tag{9.2}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $N_A$ | number of qubits in $A$ | |
| $\mathbf s,\mathbf s'$ | measured bit strings | |
| $D(\mathbf s,\mathbf s')$ | Hamming distance | |
| $P_u(\mathbf s)$ | probability of outcome $\mathbf s$ after the random unitaries $u$; the bar is the average over $u$ | dimensionless |

Brydges et al. (2019) measured second Rényi entropies of up to ten-qubit partitions of a 20-ion chain this way. The cost still grows exponentially with $N_A$, but more slowly than tomography.

*Entanglement Hamiltonians and fields.* Joshi et al. (2023) learned the modular Hamiltonian of subsystems of up to 20 sites of a 51-ion chain and found it local, with a Bisognano–Wichmann-like profile. Tajik et al. (2023) used a pair of one-dimensional Bose gases as a quantum-field simulator, reconstructed von Neumann entropies from measured field correlations, and found a mutual information that scales with the boundary of the regions, as (5.3) requires. These experiments reach tens of qubits: enough to see scaling, not the continuum.

## 10. Entropic $c$- and $F$-theorems

Renormalisation-group flows lose degrees of freedom; Zamolodchikov (1986) proved this in two dimensions with a function that decreases along flows and equals $c$ at fixed points. Entanglement gives a cleaner proof (Casini and Huerta 2004). In a Lorentz-invariant 1+1-dimensional theory, $S$ depends only on the proper length of an interval. Choose two boosted intervals $X$, $Y$, each of proper length $\sqrt{rR}$, whose union has the causal development of an interval of length $R$ and whose intersection that of an interval of length $r$ (they exist, by elementary Minkowski geometry). Strong subadditivity, $S_X+S_Y\ge S_{X\cup Y}+S_{X\cap Y}$, then gives

$$
2S\big(\sqrt{rR}\big)\ \ge\ S(R)+S(r)\quad\Longrightarrow\quad \frac{d^2S}{d(\ln l)^2}\le0\quad\Longrightarrow\quad \frac{dC}{dl}\le0,\qquad C(l)\equiv l\frac{dS}{dl}.
\tag{10.1}
$$

- $C(l)$: entropic $c$-function (dimensionless); at a fixed point, (3.6) gives $C=c/3$.

The cutoff-dependent constant drops out of $C$, and since $C$ is non-increasing, $c_{\mathrm{UV}}\ge c_{\mathrm{IR}}$. For a massive free field, $C$ falls from $c/3$ at $l\ll\xi$ to 0 at $l\gg\xi$ (Problem 11).

In 2+1 dimensions the disk entropy is $S(R)=\alpha R/\epsilon-F$, and

$$
\mathcal F(R)=R\,\frac{dS}{dR}-S(R)
\tag{10.2}
$$

removes the area term, equals $F$ at a fixed point, and is non-increasing along flows (Casini and Huerta 2012, from strong subadditivity on boosted circles). At conformal points $F=-\ln Z_{S^3}$, the free energy on the three-sphere (the $F$-theorem conjecture of Jafferis, Klebanov, Pufu and Safdi 2011). For a free conformal real scalar $F=\tfrac{\ln2}{8}-\tfrac{3\zeta(3)}{16\pi^2}=0.0638$, and for a free two-component Dirac fermion $F=\tfrac{\ln2}{4}+\tfrac{3\zeta(3)}{8\pi^2}=0.2190$. In 3+1 dimensions the analogue is the $a$-theorem of Komargodski and Schwimmer (2011), with $a$ as in (1.6); Casini, Testé and Torroba (2017) gave an entropic proof.

## Worked examples

### Worked example 1: the central charge of a real spin chain

*Sr$_2$CuO$_3$ contains chains of spin-½ Cu$^{2+}$ ions, spacing $a=3.91$ Å, coupled by an antiferromagnetic exchange $J=241\pm11$ meV (inelastic neutron scattering, Walters et al. 2009). The low-energy theory of the Heisenberg chain is a $c=1$ CFT with spinon velocity $v=\pi Ja/2\hbar$. Find $v$, the crossover length $\xi_T=\hbar v/\pi k_BT$ at 10 K and 300 K, the entropy of a 100-site block, and the specific-heat coefficient.*

$v=\pi(0.241\times1.602\times10^{-19}\ \text{J})(3.91\times10^{-10}\ \text{m})/(2\times1.0546\times10^{-34}\ \text{J s})=2.25\times10^{5}$ m/s, $7.5\times10^{-4}c$. Then $\xi_T=55$ nm (140 sites) at 10 K and 1.8 nm (4.7 sites) at 300 K. By (3.8), a block of $l=100$ sites at 10 K has $l<\xi_T$: its entropy exceeds the ground-state value $\tfrac13\ln100+c_1'=1.54+c_1'$ nats by only 0.03 nats. At 300 K, $l\gg\xi_T$ and $S\approx s\,l$ with $s=\pi k_BTa/3\hbar v=0.0715$ nats per site, 7.2 nats, essentially all of it thermal. The entanglement entropy is not directly measurable in a crystal, but $c$ is: the same CFT gives a heat capacity per unit length $\pi ck_B^2T/3\hbar v$, i.e. per mole of Cu

$$
\frac{C}{T}=\frac{2R\,k_B}{3J}\ (c=1)=\frac{2\times8.314}{3\times2797\ \text{K}}\ \text{J mol}^{-1}\text{K}^{-1}=1.98\ \text{mJ mol}^{-1}\text{K}^{-2},
$$

- $R$: gas constant ($\text{J mol}^{-1}\text{K}^{-1}$); $J/k_B=2797$ K.

a linear-in-$T$ magnetic specific heat, separable from the phonon $T^3$ term. (A marginally irrelevant operator of the Heisenberg chain adds small logarithmic corrections.)

### Worked example 2: how hot is the vacuum for an accelerating observer?

*Evaluate (4.6) for $a=g$, find the acceleration needed for $T_U=1$ K, and the distance to the Rindler horizon in each case.*

$T_U=\hbar g/2\pi ck_B=(1.0546\times10^{-34})(9.81)/(2\pi\times2.998\times10^8\times1.381\times10^{-23})=3.98\times10^{-20}$ K. For 1 K, $a=2\pi ck_B/\hbar=2.47\times10^{20}\ \text{m s}^{-2}$. The horizon is at proper distance $\xi=c^2/a$ behind the observer: $9.2\times10^{15}$ m (0.97 light-year) for $g$, and 0.36 mm for $T_U=1$ K. The thermal wavelength $\hbar c/k_BT_U=2\pi\xi$ is always set by the distance to the horizon, which is why the effect is so hard to see. For a detector with a 1 µeV level splitting the Boltzmann factor is $e^{-0.0116}$ at 1 K and $e^{-2.9\times10^{17}}$ at $g$.

### Worked example 3: the topological entanglement entropy of the toric code on a processor

*Show that (6.3) gives $-\ln2$ for the toric code, and interpret the measured $S_{\mathrm{topo}}=-0.95\ln2$ (Satzinger et al. 2021).*

Let $A$, $B$, $C$ form a disk, with outside $O$, and let $n_{XY}$ be the number of links joining $X$ and $Y$. By (6.2) each connected region has $S=(n_\partial-1)\ln2$, with $n_\partial(A)=n_{AB}+n_{AC}+n_{AO}$, $n_\partial(AB)=n_{AC}+n_{BC}+n_{AO}+n_{BO}$, and so on. In the combination (6.3), $n_{AB}$ appears with coefficients $+1$ (from $A$), $+1$ ($B$), $-1$ ($BC$), $-1$ ($CA$): zero. $n_{AO}$ appears as $+1$ ($A$), $-1$ ($AB$), $-1$ ($CA$), $+1$ ($ABC$): zero. Every boundary term cancels, leaving seven constants $-\ln2$ with signs $+3-3+1$: total $-\ln2$. The measured $-0.66$ nats is within 5% of $-0.69$. Noise adds to each $S_X$ a contribution roughly proportional to the number of qubits in $X$; these cancel in (6.3) like the boundary terms, which makes the combination robust, but their fluctuations limit its precision.

### Worked example 4: entanglement growth in an optical lattice

*Hard-core bosons in a one-dimensional optical lattice with tunnelling $J/h=100$ Hz start in the density wave $\lvert1010\dots\rangle$. Estimate the entropy growth rate of a 10-site block, when growth stops, and the saturation value.*

By the Jordan–Wigner transformation, one-dimensional hard-core bosons have the same block entropies as free fermions, so script 03 applies. The dispersion is $\epsilon_k=-2J\cos k$, the maximal group velocity $v_{\max}=2Ja/\hbar=4\pi\times100\ \text{s}^{-1}=1.26$ sites per ms, and (8.1) with $s=\ln2$ gives

$$
\frac{dS}{dt}=\frac{4\ln2}{\pi}\,v_{\max}=\frac{8\ln2}{\pi}\,\frac{J}{\hbar}=1.11\ \text{nats per ms}.
$$

The fastest pairs straddle the block when $2v_{\max}t=l$, at $t=4.0$ ms; slower pairs keep adding entropy, and $S$ approaches $10\ln2=6.9$ nats (infinite temperature at half filling) over the next tens of milliseconds. With residual interactions the growth stays linear and the saturation value becomes the thermal entropy at the energy of the initial state.

### Worked example 5: the entanglement entropy of a sphere with a Planck cutoff

*Evaluate (1.7) for one real scalar field, a sphere of radius 1 m and $\epsilon=\ell_P=\sqrt{\hbar G/c^3}=1.616\times10^{-35}$ m, and compare with the Bekenstein–Hawking entropy $A/4\ell_P^2$ of a black hole of the same area.*

The area term is $0.295\,(1/1.616\times10^{-35})^2=1.13\times10^{69}$ nats; $A/4\ell_P^2=\pi R^2/\ell_P^2=1.20\times10^{70}$. The ratio, 0.094 per scalar field, depends on the lattice and means nothing by itself; the common scaling is what motivated Bombelli et al. and Srednicki. Each species adds an area-proportional entropy, just as each species renormalises Newton's constant, and the two effects match (Susskind and Uglum 1994). The universal term is $-\tfrac{1}{90}\ln(R/\ell_P)=-0.89$ nats: tiny, but cutoff-independent.

## Applications

- **Numerical many-body physics.** DMRG and MPS methods are the standard tool for one-dimensional quantum matter and strongly correlated quantum chemistry, at a cost set by the entanglement of the target state. Fits to (3.6)–(3.7) locate critical points and measure $c$; (6.3) and entanglement spectra identify topological order in numerical ground states, for example in searches for kagome spin liquids.
- **Quantum simulators and processors.** Rényi entropies, mutual information and OTOCs are benchmark observables (Section 9); Mi et al. (2021) measured OTOCs on 53 superconducting qubits.
- **Black holes and holography.** The area law, Unruh effect, Page curve and scrambling are the inputs to the information problem and the Ryu–Takayanagi formula ([Module 28](../28-curved-spacetime-holography/README.md)).
- **Quantum error correction.** The volume-law phase of monitored circuits is a dynamically generated code, and the topological entropy quantifies the long-range entanglement that protects the surface code ([Module 16](../16-quantum-computation/README.md)).
- **Geophysical data.** The tensor-train format for compressing high-dimensional arrays (Oseledets 2011) is an MPS, and low-rank tensor methods are used for seismic interpolation and denoising. They succeed when the data's "entanglement" across a cut between index groups is low, in the sense of (7.1).

## Computational lab

**`01_free_fermion_entanglement.py`** (about 2 s). Peschel's method (2.3), checked against brute-force diagonalisation; $c$ from (3.6); the ring (3.7) and finite temperature (3.8); mutual information (4.9); the TFIM entanglement spectrum against (4.5); the Fermi-surface coefficient of (5.4) on a cylinder.

![Free-fermion entanglement: logarithm and thermal crossover, ring, mutual information, equally spaced entanglement spectrum](figures/free_fermion_entanglement.png)

Look at panel (d): the TFIM levels lie on $2j+1$ until they fall below double precision ($1-\nu<10^{-11}$), the practical limit of the method. *Try:* dimerise the hopping to open a gap and watch $C(l)=l\,dS/dl$ fall from $1/3$ to 0 (Problem 11).

**`02_srednicki_sphere_area_law.py`** (about 6 s). Srednicki's radial chains (1.3), summed exactly for $l<1000$ and with the perturbative tail beyond; fits $\kappa$ and the logarithm.

![Srednicki's sphere: area law, the universal logarithm, partial-wave content](figures/srednicki_sphere.png)

Panel (c) is the physics: partial waves up to $l\sim R/a$ contribute comparably, and there are $\sim(R/a)^2$ of them. *Try:* add a mass to $K$; reduce $N$ to 200 and watch the logarithm degrade while $\kappa$ does not.

**`03_quench_dynamics_and_eth.py`** (about 12 s). Néel quench against (8.1); the Bessel light cone and bound (5.2); all eigenstates of a 12-spin non-integrable chain.

![Quench dynamics, Lieb–Robinson cone and volume-law eigenstates](figures/quench_and_eth.png)

In panel (c) the arch is the thermal entropy of half the chain as a function of energy; its narrowness is ETH. *Try:* set $h_z=0$ (the model becomes free) and watch it broaden.

**`04_random_circuits_page_mipt.py`** (about 17 s). Page curve against (8.3), brickwork growth, monitored circuits for $L=8,10,12$.

![Page curve, random-circuit growth and the measurement-induced transition](figures/random_circuits.png)

In panel (c) the curves fan out with $L$ at small $p$ (volume law) and collapse at large $p$ (area law); the crossing drifts towards $p_c=0.17$ as $L$ grows. *Try:* compute OTOCs in the same circuit and measure $v_B$ (Problem 13).

## Common pitfalls

- **Quoting the area-law coefficient as physics.** It depends on the regulator. Only the universal terms of (1.6), mutual information and relative entropy are properties of the continuum theory.
- **Equating entanglement entropy with thermal entropy.** They coincide for a subsystem of a thermalised pure state and in the Bisognano–Wichmann sense; at finite temperature $S_A$ mixes both, and mutual information or negativity separates them.
- **"The Unruh effect means the vacuum is full of particles."** Particle number is observer-dependent; what is invariant is that the Minkowski vacuum restricted to a wedge is a mixed state. An inertial detector sees nothing; an accelerated one is excited.
- **Assuming Hilbert spaces factorise.** In gauge theories Gauss's law ties the two sides of a surface; the entropy depends on the treatment of edge modes, and only universal terms are unambiguous.
- **Confusing Rényi and von Neumann entropies.** Experiments measure $S_2$; its universal coefficients differ from those of $S_1$ (for example $(c/4)\ln l$ instead of $(c/3)\ln l$ in 1+1 dimensions).
- **Reading a volume law as "more quantum".** Random states are locally indistinguishable from mixed states and too entangled for most tasks.
- **Expecting measurement-induced transitions in the averaged state.** Averaged over outcomes, the state is maximally mixed for any $p>0$; the transition lives in individual trajectories.

## Summary

| Equation | Meaning |
|---|---|
| $S_A=-\operatorname{Tr}\rho_A\ln\rho_A$, $S_n=\frac{1}{1-n}\ln\operatorname{Tr}\rho_A^n$ (1.1) | entanglement and Rényi entropies of a region |
| $S_A\simeq c_{d-1}\lvert\partial A\rvert/\epsilon^{d-1}$ (1.5) | area law; coefficient not universal |
| $S=\kappa R^2/\epsilon^2-\tfrac1{90}\ln(R/\epsilon)$ (1.7) | sphere in a free scalar; the logarithm is universal |
| $\varepsilon_k=\ln[(1-\nu_k)/\nu_k]$, $S=\sum h(\nu_k)$ (2.3) | Peschel: free-fermion entanglement from the correlation matrix |
| $\operatorname{Tr}\rho_A^n=Z_n/Z_1^n$ (3.1) | replica trick |
| $S=\frac c3\ln\frac l\epsilon$; $S_n=\frac c6(1+\frac1n)\ln\frac l\epsilon$ (3.6) | interval in a 1+1-dimensional CFT |
| $\frac c3\ln[\frac{L}{\pi\epsilon}\sin\frac{\pi l}{L}]$, $\frac c3\ln[\frac{\beta v}{\pi\epsilon}\sinh\frac{\pi l}{\beta v}]$ (3.7–3.8) | finite size and finite temperature |
| $\rho_A=e^{-2\pi K}/Z$ (4.3) | Bisognano–Wichmann: half-space is thermal in boost time |
| $T_U=\hbar a/2\pi ck_B$ (4.6) | Unruh temperature |
| $I(A{:}B)=S_A+S_B-S_{AB}$ (4.8) | finite, regulator-independent |
| $I(A{:}B)\le2\beta\lVert H_\partial\rVert$ (5.3) | thermal area law |
| $S\propto L^{d-1}\ln L$ (5.4) | Fermi surfaces violate the area law |
| $S=\alpha L-\ln\mathcal D$ (6.1) | topological entanglement entropy |
| $S\le\ln\chi$ (7.1) | MPS bond dimension bounds entanglement |
| $S(t)=\int\frac{dk}{2\pi}s(k)\min(2\lvert v_k\rvert t,l)$ (8.1) | quasiparticle picture of quenches |
| $\langle S\rangle\approx\ln m-\frac{m}{2n}$ (8.3) | Page: random states are almost maximally entangled |
| $\lambda_L\le2\pi k_BT/\hbar$ (8.5) | bound on chaos |
| $C(l)=l\,dS/dl$ non-increasing (10.1) | entropic $c$-theorem |

## Further reading

*Reviews and books*

- P. Calabrese and J. Cardy, "Entanglement entropy and conformal field theory", J. Phys. A 42, 504005 (2009), arXiv:0905.4013: the replica derivation and quenches.
- H. Casini and M. Huerta, "Entanglement entropy in free quantum field theory", J. Phys. A 42, 504007 (2009), arXiv:0905.2562.
- I. Peschel and V. Eisler, "Reduced density matrices and entanglement entropy in free lattice models", J. Phys. A 42, 504003 (2009), arXiv:0906.1663.
- J. Eisert, M. Cramer and M. B. Plenio, "Area laws for the entanglement entropy", Rev. Mod. Phys. 82, 277 (2010), arXiv:0808.3773.
- E. Witten, "Notes on some entanglement properties of quantum field theory", Rev. Mod. Phys. 90, 045003 (2018), arXiv:1803.04993: Reeh–Schlieder and modular theory.
- T. Nishioka, "Entanglement entropy: holography and renormalization group", Rev. Mod. Phys. 90, 035007 (2018), arXiv:1801.10352.
- L. D'Alessio, Y. Kafri, A. Polkovnikov and M. Rigol, "From quantum chaos and eigenstate thermalization to statistical mechanics and thermodynamics", Adv. Phys. 65, 239 (2016), arXiv:1509.06411.
- M. P. A. Fisher, V. Khemani, A. Nahum and S. Vijay, "Random quantum circuits", Annu. Rev. Condens. Matter Phys. 14, 335 (2023), arXiv:2207.14280.
- A. Elben et al., "The randomized measurement toolbox", Nat. Rev. Phys. 5, 9 (2023), arXiv:2203.11374.

*Original papers cited*

- L. Bombelli, R. K. Koul, J. Lee and R. D. Sorkin, Phys. Rev. D 34, 373 (1986); M. Srednicki, Phys. Rev. Lett. 71, 666 (1993), arXiv:hep-th/9303048.
- C. Holzhey, F. Larsen and F. Wilczek, Nucl. Phys. B 424, 443 (1994), arXiv:hep-th/9403108; P. Calabrese and J. Cardy, J. Stat. Mech. P06002 (2004), arXiv:hep-th/0405152; quenches: J. Stat. Mech. P04010 (2005), arXiv:cond-mat/0503393.
- I. Peschel, J. Phys. A 36, L205 (2003), arXiv:cond-mat/0212631.
- J. J. Bisognano and E. H. Wichmann, J. Math. Phys. 16, 985 (1975) and 17, 303 (1976); W. G. Unruh, Phys. Rev. D 14, 870 (1976).
- M. B. Hastings, J. Stat. Mech. P08024 (2007), arXiv:0705.2024; M. M. Wolf, F. Verstraete, M. B. Hastings and J. I. Cirac, Phys. Rev. Lett. 100, 070502 (2008), arXiv:0704.3906.
- D. Gioev and I. Klich, Phys. Rev. Lett. 96, 100503 (2006), arXiv:quant-ph/0504151.
- A. Kitaev and J. Preskill, Phys. Rev. Lett. 96, 110404 (2006), arXiv:hep-th/0510092; M. Levin and X.-G. Wen, Phys. Rev. Lett. 96, 110405 (2006), arXiv:cond-mat/0510613; H. Li and F. D. M. Haldane, Phys. Rev. Lett. 101, 010504 (2008), arXiv:0805.0332.
- G. Vidal, Phys. Rev. Lett. 99, 220405 (2007), arXiv:cond-mat/0512165; G. Evenbly and S. R. White, Phys. Rev. Lett. 116, 140403 (2016), arXiv:1602.01166.
- J. Maldacena, S. H. Shenker and D. Stanford, JHEP 08, 106 (2016), arXiv:1503.01409; P. Hayden and J. Preskill, JHEP 09, 120 (2007), arXiv:0708.4025.
- B. Skinner, J. Ruhman and A. Nahum, Phys. Rev. X 9, 031009 (2019), arXiv:1808.05953; A. Zabalo et al., Phys. Rev. B 101, 060301 (2020), arXiv:1911.00008.
- H. Casini and M. Huerta, Phys. Lett. B 600, 142 (2004), arXiv:hep-th/0405111; Phys. Rev. D 85, 125016 (2012), arXiv:1202.5650.

*Experiments*

- R. Islam et al., Nature 528, 77 (2015), arXiv:1509.01160; A. M. Kaufman et al., Science 353, 794 (2016), arXiv:1603.04409.
- T. Brydges et al., Science 364, 260 (2019), arXiv:1806.05747.
- K. J. Satzinger et al., Science 374, 1237 (2021), arXiv:2104.01180; X. Mi et al., Science (2021), arXiv:2101.08870.
- C. Noel et al., Nat. Phys. 18, 760 (2022), arXiv:2106.05881; J. M. Koh et al., Nat. Phys. (2023), arXiv:2203.04338; Google Quantum AI and collaborators (J. C. Hoke et al.), Nature 622, 481 (2023), arXiv:2303.04792.
- M. K. Joshi et al., Nature 624, 539 (2023), arXiv:2306.00057; M. Tajik et al., Nat. Phys. 19 (2023), arXiv:2206.10563.
