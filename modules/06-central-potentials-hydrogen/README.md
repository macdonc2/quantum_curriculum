# Module 06: Central potentials and hydrogen

## Overview

A particle in a spherically symmetric potential is the quantum problem closest to what a global seismologist does for a living: separate the angles with spherical harmonics, solve a radial eigenvalue problem for each angular degree, and label the modes by radial order and degree. This module does that for the free particle, the spherical well, the isotropic oscillator and the Coulomb potential, and then spends most of its length on hydrogen, because hydrogen is where quantum mechanics is tested hardest. The 1S–2S interval is measured to 4 parts in $10^{15}$, and the comparison with theory reaches below one part in $10^{12}$.

Hydrogen is treated in layers of decreasing energy scale: the Bohr levels ($\sim 10$ eV), fine structure ($\sim 10^{-4}$ eV, relativity and spin), the Lamb shift ($\sim 4\times10^{-6}$ eV, quantum electrodynamics, deferred to Module 21), and hyperfine structure ($\sim 6\times10^{-6}$ eV, the proton's magnetic moment). Then come external fields: Zeeman and Stark effects, and the general problem of a charge in an electromagnetic field, where the vector potential enters the Hamiltonian directly. That last topic introduces gauge invariance, Landau levels and the Aharonov–Bohm effect, all of which return in the field-theory and topological-matter modules. The module closes with an outline of many-electron atoms, enough to read a periodic table and to see why a ruby is red.

First-order perturbation theory is used freely from section 6 on: the energy shift caused by a small term $\hat H'$ is its expectation value in the unperturbed state, and in a degenerate level one diagonalises $\hat H'$ within the level. [Module 07](../07-approximation-methods/README.md) derives this properly.

**Prerequisites.** [Module 05](../05-angular-momentum-and-spin/README.md) (spherical harmonics, spin-½, addition of angular momentum) and through it Modules 02–04.

**Learning objectives.** After this module you will be able to:

- reduce any central-potential problem to a radial equation and solve it analytically or numerically;
- derive the hydrogen spectrum twice, from the radial equation and algebraically from the Runge–Lenz vector, and explain the $n^2$ degeneracy;
- compute fine and hyperfine splittings to a fraction of a percent and say what physics is responsible for the remainder;
- set up and diagonalise Zeeman and Stark Hamiltonians in a degenerate shell;
- write the Hamiltonian of a charge in an electromagnetic field, change gauge correctly, and derive Landau levels and their degeneracy;
- explain shell structure, Hund's rules and crystal-field splitting at the level needed to read the spectroscopy and mineral-physics literature.

## Bridge from wave physics

**What carries over exactly.**

- *Mode labels.* A spheroidal mode ${}_nS_\ell^m$ of a spherically symmetric Earth and a hydrogen orbital $\psi_{n\ell m_\ell}$ are both radial functions multiplying spherical harmonics of degree $\ell$ (a scalar $Y_\ell^{m_\ell}$ for the orbital, vector spherical harmonics built from $Y_\ell^{m}$ for the displacement field), and both have a $(2\ell+1)$-fold degeneracy in $m_\ell$ for the same reason: the operator commutes with rotations. The radial problems are both Sturm–Liouville problems on $0<r<\infty$ or $0<r<a$.
- *Spherical Bessel functions.* The regular free solutions $j_\ell(kr)$ are the radial eigenfunctions of the toroidal oscillations of a homogeneous elastic sphere and of the acoustic modes of a fluid sphere. Only the boundary condition differs (hard wall for a quantum well, vanishing traction for the sphere). Script 01 plots both mode diagrams on the same axes.
- *The centrifugal barrier and the turning point.* The term $\hbar^2\ell(\ell+1)/2mr^2$ makes the radial solution evanescent below $r_t\approx(\ell+\tfrac12)/k$. This is the turning radius of the ray with ray parameter $p=(\ell+\tfrac12)/\omega$, Jeans' relation. The identification of $\ell+\tfrac12$ with $kr_t$ is the same in both subjects and reappears in the WKB treatment of Module 07.
- *Splitting of multiplets.* Rotation of the Earth splits each $(2\ell+1)$-multiplet by an amount linear in $m_\ell$, through the Coriolis force. A magnetic field does the same to an atom (the Zeeman effect), and the correspondence is exact: the Coriolis force $2m\,\mathbf v\times\boldsymbol\Omega$ has the form of the magnetic force $q\,\mathbf v\times\mathbf B$ with $q\mathbf B\leftrightarrow 2m\boldsymbol\Omega$. Inertial oscillations of the ocean are cyclotron orbits, and the Sagnac phase of a ring-laser gyroscope is the rotational twin of the Aharonov–Bohm phase of section 9.

**Where the map fails.**

- The eigenvalue is the energy $E=\hbar\omega$, entering through a first-order time derivative, not $\omega^2$. Bound states have $E<0$ and are evanescent at large $r$ with no outer boundary needed; the Earth's modes are confined by its surface.
- The Coulomb potential has an extra degeneracy in $\ell$ that no Earth model has. It comes from a hidden symmetry special to $1/r$ (section 5) and disappears under any perturbation of the radial law, much as a satellite orbit stops closing when $J_2$ is switched on.
- Spin has no counterpart in scalar or elastic wave theory. Fine structure couples a two-component internal degree of freedom to the orbital motion.
- The electromagnetic potentials enter the wave equation through the phase of $\psi$, and the theory is invariant under a local change of that phase. Elastodynamics has no gauge freedom of this kind.
- The $1/r$ potential supports infinitely many bound states accumulating at $E=0$. A finite-range well has finitely many, and in three dimensions it may have none.

## 1. Separation in spherical coordinates

### 1.1 Two bodies to one

Two particles interacting through $V(\lvert\mathbf r_1-\mathbf r_2\rvert)$ separate, exactly as in classical mechanics, into free centre-of-mass motion and relative motion with the reduced mass. The relative Hamiltonian is

$$
\hat H=\frac{\hat{\mathbf p}^2}{2m}+V(r),\qquad m=\frac{m_1m_2}{m_1+m_2},\qquad \mathbf r=\mathbf r_1-\mathbf r_2 .
\tag{1.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $m_1,m_2$ | masses of the two particles | kg |
| $m$ | reduced mass; throughout this module $m$ is a mass | kg |
| $\mathbf r$, $r$ | relative coordinate and its magnitude | m |
| $\hat{\mathbf p}=-i\hbar\nabla_{\mathbf r}$ | momentum conjugate to $\mathbf r$ | kg m/s |
| $V(r)$ | potential energy, depending on distance only | J |

Because $m$ is taken by the mass, magnetic quantum numbers always carry a subscript here: $m_\ell$, $m_s$, $m_j$. For hydrogen $m=m_em_p/(m_e+m_p)=0.99946\,m_e$; the 0.054 % difference from $m_e$ is some eleven orders of magnitude larger than the fractional uncertainty of the best measurement ($4\times10^{-15}$ for the $1S$–$2S$ interval), so it is never ignored in practice.

### 1.2 The radial equation

The Laplacian splits into a radial part and the angular momentum operator of Module 05:

$$
\nabla^2=\frac{1}{r^2}\frac{\partial}{\partial r}\Bigl(r^2\frac{\partial}{\partial r}\Bigr)-\frac{\hat{\mathbf L}^2}{\hbar^2r^2}.
\tag{1.2}
$$

**Symbols**

- $\hat{\mathbf L}=\hat{\mathbf r}\times\hat{\mathbf p}$: orbital angular momentum (J s), with $\hat{\mathbf L}^2Y_\ell^{m_\ell}=\hbar^2\ell(\ell+1)Y_\ell^{m_\ell}$.

Since $[\hat H,\hat{\mathbf L}]=0$, the stationary states can be chosen as $\psi(\mathbf r)=R(r)\,Y_\ell^{m_\ell}(\theta,\phi)$. Substituting, and writing $R(r)=u(r)/r$ to remove the first derivative (the same substitution that turns a spherically spreading wave into a one-dimensional one), gives

$$
-\frac{\hbar^2}{2m}\frac{d^2u}{dr^2}+V_{\rm eff}(r)\,u=E\,u,\qquad
V_{\rm eff}(r)=V(r)+\frac{\hbar^2\ell(\ell+1)}{2mr^2},\qquad u(0)=0 .
\tag{1.3}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $R(r)$ | radial wavefunction | $\text{m}^{-3/2}$ |
| $u(r)=rR(r)$ | reduced radial wavefunction, normalised as $\int_0^\infty\lvert u\rvert^2dr=1$ | $\text{m}^{-1/2}$ |
| $\ell$ | orbital quantum number, $0,1,2,\dots$ (letters s, p, d, f, g) | dimensionless |
| $m_\ell$ | magnetic quantum number, $-\ell\dots\ell$; absent from (1.3) | dimensionless |
| $V_{\rm eff}$ | effective potential: true potential plus centrifugal barrier | J |
| $E$ | energy eigenvalue | J |

Equation (1.3) is a one-dimensional Schrödinger equation on the half-line. Three points need care.

*Behaviour at the origin.* If $r^2V\to0$ as $r\to0$, the centrifugal term dominates and $u\sim r^{\ell+1}$ or $u\sim r^{-\ell}$. For $\ell\ge1$ the second is not normalisable. For $\ell=0$ it is normalisable, but $R\sim1/r$ is not a solution of the Schrödinger equation at the origin, because $\nabla^2(1/r)=-4\pi\delta^3(\mathbf r)$ and there is no delta function in $V$ to balance it. Hence $u(0)=0$ for every $\ell$, with $u\sim r^{\ell+1}$. Only s-states have $\psi(0)\neq0$; this single fact controls the Darwin term, hyperfine structure and nuclear-size effects below.

*Degeneracy.* $m_\ell$ does not appear in (1.3), so every level is at least $(2\ell+1)$-fold degenerate. Any further degeneracy between different $\ell$ signals extra symmetry.

*Radial quantum number.* For each $\ell$ the bound solutions are indexed by the number of nodes $n_r=0,1,2,\dots$ of $u$ in $r>0$, by the oscillation theorem of Module 03.

## 2. Free particle and spherical well

### 2.1 Spherical Bessel functions

With $V=0$ and $E=\hbar^2k^2/2m>0$, equation (1.3) becomes the spherical Bessel equation. The solution regular at the origin is

$$
R_{k\ell}(r)=j_\ell(kr),\qquad
j_\ell(x)\xrightarrow{x\to0}\frac{x^\ell}{(2\ell+1)!!},\qquad
j_\ell(x)\xrightarrow{x\to\infty}\frac{\sin(x-\ell\pi/2)}{x}.
\tag{2.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $k$ | radial wavenumber, $k=\sqrt{2mE}/\hbar$ | rad/m |
| $j_\ell$ | spherical Bessel function of the first kind; $j_0=\sin x/x$, $j_1=\sin x/x^2-\cos x/x$ | dimensionless |
| $(2\ell+1)!!$ | double factorial $1\cdot3\cdot5\cdots(2\ell+1)$ | dimensionless |

The irregular partner $n_\ell(x)\sim-(2\ell-1)!!/x^{\ell+1}$ and the outgoing combination $h_\ell^{(1)}=j_\ell+in_\ell\sim(-i)^{\ell+1}e^{ix}/x$ are needed whenever the origin is excluded, as in the scattering theory of [Module 09](../09-scattering-theory/README.md). The transition of $j_\ell$ from power law to oscillation happens at $x\approx\ell+\tfrac12$: a particle with angular momentum $\hbar\sqrt{\ell(\ell+1)}\approx\hbar(\ell+\tfrac12)$ and momentum $\hbar k$ has classical impact parameter $b=(\ell+\tfrac12)/k$ and does not penetrate inside it.

### 2.2 Infinite spherical well

For $V=0$ inside $r<a$ and a hard wall at $r=a$, the condition $j_\ell(ka)=0$ gives

$$
E_{n_r\ell}=\frac{\hbar^2z_{n_r\ell}^2}{2ma^2}.
\tag{2.2}
$$

**Symbols**

- $a$: well radius (m).
- $z_{n_r\ell}$: the $(n_r+1)$-th positive zero of $j_\ell$ (dimensionless). $z_{n_r0}=(n_r+1)\pi$; the lowest few are $z=3.142$ (1s), $4.493$ (1p), $5.763$ (1d), $6.283$ (2s), $6.988$ (1f), $7.725$ (2p), in the nuclear convention where the leading number counts states of given $\ell$.

There is no degeneracy between different $\ell$. Filling these levels with two spin states each closes shells at 2, 8, 18, 20, 34, 40, 58 particles. Clusters of sodium atoms, whose valence electrons move in a roughly uniform spherical well, are observed to be unusually abundant at 8, 20, 40 and 58 atoms (Knight et al. 1984). The traction-free elastic sphere obeys $(\ell-1)j_\ell(z)=z\,j_{\ell+1}(z)$ instead, which gives the toroidal eigenfrequencies $\omega=\beta z/a$ for shear speed $\beta$, with fundamental ${}_0T_2$ at $z=2.501$.

### 2.3 Finite spherical well

Let $V=-V_0$ for $r<a$ and $0$ outside, and look for an s-wave bound state with $E=-B<0$. Then $u=A\sin Kr$ inside and $u=Ce^{-\kappa r}$ outside. Continuity of $u'/u$ at $r=a$ gives

$$
K\cot Ka=-\kappa,\qquad K=\frac{\sqrt{2m(V_0-B)}}{\hbar},\qquad \kappa=\frac{\sqrt{2mB}}{\hbar}.
\tag{2.3}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $V_0$ | well depth ($>0$) | J |
| $B$ | binding energy ($>0$) | J |
| $K$, $\kappa$ | interior wavenumber, exterior decay constant | 1/m |

This is the condition for the *odd* states of a one-dimensional well of half-width $a$, because $u(0)=0$. A bound state needs $Ka>\pi/2$, that is

$$
V_0>\frac{\pi^2\hbar^2}{8ma^2}.
$$

Unlike in one dimension, a weak attractive well in three dimensions binds nothing. Worked example 1 applies (2.3) to the deuteron.

## 3. The isotropic oscillator

For

$$
\hat H=\frac{\hat{\mathbf p}^2}{2m}+\tfrac12m\omega^2r^2
\tag{3.1}
$$

the Cartesian separation of Module 04 gives $E=\hbar\omega(n_x+n_y+n_z+\tfrac32)$ immediately. In spherical coordinates the substitution $u=r^{\ell+1}e^{-r^2/2b^2}v(r^2/b^2)$ with $b=\sqrt{\hbar/m\omega}$ turns (1.3) into the associated Laguerre equation, whose polynomial solutions $v=L_{n_r}^{(\ell+1/2)}$ exist when

$$
E=\hbar\omega\bigl(2n_r+\ell+\tfrac32\bigr)\equiv\hbar\omega\bigl(N+\tfrac32\bigr).
\tag{3.2}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\omega$ | oscillator angular frequency | rad/s |
| $b$ | oscillator length | m |
| $N=2n_r+\ell$ | principal oscillator quantum number, $0,1,2,\dots$ | dimensionless |
| $L_p^{(\alpha)}$ | associated Laguerre polynomial of degree $p$ | dimensionless |

For given $N$ the allowed values are $\ell=N,N-2,\dots,1$ or $0$, all of parity $(-1)^N$, and $\sum(2\ell+1)=\tfrac12(N+1)(N+2)$ agrees with the Cartesian count. The degeneracy between different $\ell$ is again larger than rotation symmetry requires. Here the extra symmetry is SU(3): with $\hat a_i$ ($i=x,y,z$) the Cartesian lowering operators of Module 04, the nine operators $\hat a_i^\dagger\hat a_j$ all commute with $\hat H=\hbar\omega(\sum_i\hat a_i^\dagger\hat a_i+\tfrac32)$; their trace is $\hat H$ itself (up to the factor $\hbar\omega$ and the zero-point constant), and the other eight generate SU(3), of which the three antisymmetric combinations are the components of $\hat{\mathbf L}$. The oscillator and the Coulomb potential are the only central potentials in which every bound classical orbit closes (Bertrand's theorem), and they are the only two with such "accidental" degeneracy. The oscillator is the starting point of the nuclear shell model and describes atoms in the harmonic traps of Modules 11 and 17.

## 4. Hydrogen

### 4.1 Scales

A nucleus of charge $Ze$ attracts an electron through

$$
V(r)=-\frac{Ze^2}{4\pi\varepsilon_0r}.
\tag{4.1}
$$

The only length and energy that can be built from $\hbar$, $m$ and $e^2/4\pi\varepsilon_0$ are

$$
a=\frac{4\pi\varepsilon_0\hbar^2}{me^2},\qquad
E_h=\frac{\hbar^2}{ma^2}=\frac{e^2}{4\pi\varepsilon_0a}=\alpha^2mc^2,\qquad
\alpha=\frac{e^2}{4\pi\varepsilon_0\hbar c}\approx\frac{1}{137.036}.
\tag{4.2}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $Z$ | nuclear charge number (1 for hydrogen) | dimensionless |
| $e$ | elementary charge ($>0$; the electron has charge $-e$) | C |
| $\varepsilon_0$ | vacuum permittivity | F/m |
| $a$ | Bohr radius for reduced mass $m$; $a_0=0.529177$ Å when $m=m_e$ | m |
| $E_h$ | Hartree energy; $27.2114$ eV when $m=m_e$. The Rydberg energy is $E_h/2=13.6057$ eV | J |
| $\alpha$ | fine-structure constant | dimensionless |

The relation $E_h=\alpha^2mc^2$ says that the electron's speed is of order $\alpha c$: hydrogen is non-relativistic because $\alpha$ is small, and relativistic corrections will be of relative order $\alpha^2\approx5.3\times10^{-5}$.

### 4.2 Solving the radial equation

For a bound state write $E=-\hbar^2\kappa^2/2m$. Equation (1.3) with (4.1) is

$$
\frac{d^2u}{dr^2}=\Bigl[\frac{\ell(\ell+1)}{r^2}-\frac{2Z}{ar}+\kappa^2\Bigr]u .
$$

**Symbols**

- $\kappa=\sqrt{-2mE}/\hbar$: decay constant of the bound state (1/m).

At large $r$ the solution is $e^{-\kappa r}$, and at small $r$ it is $r^{\ell+1}$ (section 1.2). Factoring out both, $u=r^{\ell+1}e^{-\kappa r}v(r)$, leaves

$$
r\,v''+2(\ell+1-\kappa r)\,v'+2\Bigl[\frac{Z}{a}-\kappa(\ell+1)\Bigr]v=0 .
$$

A power series $v=\sum_{q\ge0}c_qr^q$ satisfies the two-term recursion

$$
c_{q+1}=\frac{2\bigl[\kappa(q+\ell+1)-Z/a\bigr]}{(q+1)(q+2\ell+2)}\,c_q .
\tag{4.3}
$$

**Symbols**

- $v(r)$: the part of $u$ left after removing its behaviour at $0$ and $\infty$ (dimensionless up to normalisation).
- $c_q$: series coefficients ($\text{m}^{-q}$ relative to $c_0$).

If the series does not terminate, $c_{q+1}/c_q\to2\kappa/q$, which is the series of $e^{2\kappa r}$, and $u\sim e^{+\kappa r}$ is not normalisable. So the series must stop at some $q=n_r$: $\kappa(n_r+\ell+1)=Z/a$. With the *principal quantum number* $n=n_r+\ell+1$,

$$
\kappa_n=\frac{Z}{na},\qquad
E_n=-\frac{Z^2E_h}{2n^2},\qquad n=1,2,3,\dots,\qquad \ell=0,1,\dots,n-1 .
\tag{4.4}
$$

**Symbols**

- $n$: principal quantum number (dimensionless).
- $n_r=n-\ell-1$: number of radial nodes (dimensionless).

The energy depends on $n_r$ and $\ell$ only through their sum. Each level therefore contains

$$
\sum_{\ell=0}^{n-1}(2\ell+1)=n^2
\tag{4.5}
$$

orbital states, or $2n^2$ with spin. Transition frequencies between levels $n_1<n_2$ follow the Rydberg formula $\nu=cR_\infty(m/m_e)Z^2(1/n_1^2-1/n_2^2)$, where the Rydberg constant $R_\infty=E_h/(2hc)$ (units $\text{m}^{-1}$) is evaluated at $m=m_e$. For hydrogen this gives Lyman-$\alpha$ ($2\to1$) at 121.57 nm and Balmer-$\alpha$ ($3\to2$) at 656.47 nm in vacuum.

The terminating series are associated Laguerre polynomials, and the normalised radial functions are

$$
R_{n\ell}(r)=\sqrt{\Bigl(\frac{2Z}{na}\Bigr)^{3}\frac{(n-\ell-1)!}{2n\,(n+\ell)!}}\;e^{-\rho/2}\rho^{\ell}L_{n-\ell-1}^{(2\ell+1)}(\rho),\qquad \rho=\frac{2Zr}{na}.
\tag{4.6}
$$

**Symbols**

- $\rho$: scaled radius (dimensionless).
- $L_p^{(\alpha)}(\rho)$: associated Laguerre polynomial in the convention of Abramowitz–Stegun, SciPy and SymPy, with $L_0^{(\alpha)}=1$ and $L_1^{(\alpha)}=1+\alpha-\rho$. Several older textbooks use a different convention; compare low-order functions before mixing sources.

For $Z=1$:

$$
R_{10}=\frac{2}{a^{3/2}}e^{-r/a},\qquad
R_{20}=\frac{1}{\sqrt2\,a^{3/2}}\Bigl(1-\frac{r}{2a}\Bigr)e^{-r/2a},\qquad
R_{21}=\frac{1}{2\sqrt6\,a^{3/2}}\frac{r}{a}\,e^{-r/2a}.
$$

The states of maximal $\ell=n-1$ have no radial nodes and $\lvert u\rvert^2$ peaked at $r=n^2a/Z$, the Bohr orbit radius. These "circular" states are the closest quantum objects to classical Kepler orbits. For $E>0$ the spectrum is continuous and the radial functions are Coulomb waves, whose phase grows as $kr+(Z/ka)\ln 2kr$; the logarithm reflects the infinite range of $1/r$ and complicates scattering theory (Module 09).

### 4.3 Atomic units

Setting $\hbar=m_e=e=4\pi\varepsilon_0=1$ makes $a_0$ and $E_h$ the units of length and energy, and $c=1/\alpha$. Atomic and molecular physics papers use these units by default.

| Quantity | Atomic unit | SI value |
|---|---|---|
| length | $a_0$ | $5.29177\times10^{-11}$ m |
| energy | $E_h$ | $4.35974\times10^{-18}$ J $=27.2114$ eV |
| time | $\hbar/E_h$ | $2.4189\times10^{-17}$ s (24.2 as) |
| velocity | $\alpha c$ | $2.1877\times10^{6}$ m/s |
| electric field | $E_h/ea_0$ | $5.1422\times10^{11}$ V/m |
| magnetic flux density | $\hbar/ea_0^2$ | $2.3505\times10^{5}$ T |

The last two rows explain why laboratory fields are perturbations for low-lying states: 1 kV/cm is $2\times10^{-7}$ and 1 T is $4\times10^{-6}$ atomic units.

### 4.4 Expectation values

Most hydrogen expectation values needed later follow from the Hellmann–Feynman theorem: if $\hat H(\lambda)\lvert\psi\rangle=E(\lambda)\lvert\psi\rangle$ with $\langle\psi\vert\psi\rangle=1$, then

$$
\frac{dE}{d\lambda}=\Bigl\langle\psi\Bigl\vert\frac{\partial\hat H}{\partial\lambda}\Bigr\vert\psi\Bigr\rangle ,
\tag{4.7}
$$

because the terms containing $d\lvert\psi\rangle/d\lambda$ sum to $E\,d\langle\psi\vert\psi\rangle/d\lambda=0$.

**Symbols**

- $\lambda$: any real parameter on which the Hamiltonian depends (units as appropriate).

*Take $\lambda=Z$.* Then $\partial\hat H/\partial Z=-e^2/4\pi\varepsilon_0r$ and $dE_n/dZ=-ZE_h/n^2$, so $\langle1/r\rangle=Z/an^2$. This is the virial theorem: $\langle V\rangle=2E_n$, $\langle T\rangle=-E_n$.

*Take $\lambda=\ell$,* treated as a continuous parameter of the radial Hamiltonian at fixed $n_r$. Then $\partial\hat H/\partial\ell=\hbar^2(2\ell+1)/2mr^2$ and $E=-Z^2E_h/2(n_r+\ell+1)^2$ gives $\partial E/\partial\ell=Z^2E_h/n^3$, so $\langle1/r^2\rangle=Z^2/[a^2n^3(\ell+\tfrac12)]$.

*Radial force balance.* In a stationary state $\langle[\hat H,\hat p_r]\rangle=0$ with $\hat p_r=-i\hbar\,d/dr$ acting on $u$, so $\langle dV_{\rm eff}/dr\rangle=0$ for $\ell\ge1$ (for $\ell=0$ a boundary term at the origin survives; Problem 4): the mean Coulomb attraction balances the mean centrifugal force, $(Ze^2/4\pi\varepsilon_0)\langle r^{-2}\rangle=(\hbar^2\ell(\ell+1)/m)\langle r^{-3}\rangle$.

Collecting these, with $\langle r\rangle$ from direct integration of (4.6):

$$
\langle r\rangle=\frac{a}{2Z}\bigl[3n^2-\ell(\ell+1)\bigr],
\tag{4.8}
$$

$$
\Bigl\langle\frac1r\Bigr\rangle=\frac{Z}{an^2},
\tag{4.9}
$$

$$
\Bigl\langle\frac1{r^2}\Bigr\rangle=\frac{Z^2}{a^2n^3(\ell+\frac12)},
\tag{4.10}
$$

$$
\Bigl\langle\frac1{r^3}\Bigr\rangle=\frac{Z^3}{a^3n^3\,\ell(\ell+\frac12)(\ell+1)}\quad(\ell\ge1),
\tag{4.11}
$$

$$
\lvert\psi_{n00}(0)\rvert^2=\frac{Z^3}{\pi a^3n^3}.
\tag{4.12}
$$

**Symbols**

- $\langle\,\cdot\,\rangle$: expectation value in the state $\psi_{n\ell m_\ell}=R_{n\ell}Y_\ell^{m_\ell}$; the results do not depend on $m_\ell$.
- $\psi_{n00}(0)=R_{n0}(0)/\sqrt{4\pi}$: value of an s-state wavefunction at the nucleus ($\text{m}^{-3/2}$).

Script 01 confirms (4.8)–(4.11) from numerically computed eigenfunctions. Note the pattern: inverse powers of $r$ weight the region near the nucleus and scale as $n^{-3}$, the probability of finding the electron there, while $\langle r\rangle\propto n^2$.

## 5. Why the levels are degenerate: the Runge–Lenz vector and SO(4)

### 5.1 A conserved vector

In the classical Kepler problem with $V=-\gamma/r$ the orbit is a closed ellipse that does not precess. A fixed ellipse has a fixed direction, the major axis, so there must be a conserved vector beyond $\mathbf L$. It is

$$
\mathbf A=\mathbf p\times\mathbf L-m\gamma\,\hat{\mathbf r},\qquad \gamma=\frac{Ze^2}{4\pi\varepsilon_0}.
\tag{5.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\gamma$ | strength of the $1/r$ potential | J m |
| $\mathbf A$ | Runge–Lenz vector; points from the focus to the perihelion, with magnitude $m\gamma\times$(eccentricity). Not to be confused with the vector potential of section 9 | $\text{kg}^2\,\text{m}^3\,\text{s}^{-2}$ |
| $\hat{\mathbf r}$ | unit vector $\mathbf r/r$ (in this formula the hat means "unit", not "operator") | dimensionless |

Conservation is a two-line check: $\dot{\mathbf p}=-\gamma\hat{\mathbf r}/r^2$ and $\mathbf L=m\mathbf r\times\dot{\mathbf r}$ give $\dot{\mathbf p}\times\mathbf L=-(m\gamma/r^2)\,\hat{\mathbf r}\times(\mathbf r\times\dot{\mathbf r})=m\gamma\,[\dot{\mathbf r}/r-\mathbf r(\hat{\mathbf r}\cdot\dot{\mathbf r})/r^2]=m\gamma\,d\hat{\mathbf r}/dt$. Any departure from $1/r$ destroys the conservation law and the ellipse precesses: general relativity for Mercury, the $J_2$ of the Earth for satellites, and core penetration for the valence electron of an alkali atom.

In quantum mechanics $\hat{\mathbf p}\times\hat{\mathbf L}$ is not Hermitian, and the correct operator (Pauli 1926) is the symmetrised form

$$
\hat{\mathbf A}=\tfrac12\bigl(\hat{\mathbf p}\times\hat{\mathbf L}-\hat{\mathbf L}\times\hat{\mathbf p}\bigr)-m\gamma\,\frac{\hat{\mathbf r}}{r}.
\tag{5.2}
$$

It has the following properties, where $\hat H=\hat{\mathbf p}^2/2m-\gamma/r$:

$$
[\hat H,\hat{\mathbf A}]=0,\qquad \hat{\mathbf A}\cdot\hat{\mathbf L}=\hat{\mathbf L}\cdot\hat{\mathbf A}=0,
\tag{5.3}
$$

$$
[\hat L_i,\hat A_j]=i\hbar\,\epsilon_{ijk}\hat A_k,\qquad
[\hat A_i,\hat A_j]=-2m\hat H\;i\hbar\,\epsilon_{ijk}\hat L_k,
\tag{5.4}
$$

$$
\hat{\mathbf A}^2=2m\hat H\bigl(\hat{\mathbf L}^2+\hbar^2\bigr)+m^2\gamma^2 .
\tag{5.5}
$$

**Symbols**

- $\epsilon_{ijk}$: Levi-Civita symbol; repeated indices summed.

The first relation in (5.4) only says that $\hat{\mathbf A}$ is a vector. The others are direct but lengthy commutator algebra from $[\hat x_i,\hat p_j]=i\hbar\delta_{ij}$; the steps are written out in Problem 6 and its solution, and script 03 verifies all five identities by applying the differential operators to a generic test function. Equation (5.5) is the quantum form of the classical $\mathbf A^2=2mE\,\mathbf L^2+m^2\gamma^2$; the extra $\hbar^2$ matters, as the next step shows.

### 5.2 The spectrum without solving a differential equation

Restrict attention to the eigenspace of $\hat H$ with eigenvalue $E<0$, where $\hat H$ can be replaced by the number $E$, and rescale $\hat{\mathbf K}=\hat{\mathbf A}/\sqrt{-2mE}$. Then (5.4) becomes

$$
[\hat L_i,\hat L_j]=i\hbar\epsilon_{ijk}\hat L_k,\qquad
[\hat L_i,\hat K_j]=i\hbar\epsilon_{ijk}\hat K_k,\qquad
[\hat K_i,\hat K_j]=i\hbar\epsilon_{ijk}\hat L_k .
$$

These six operators generate rotations in four dimensions, the group SO(4). The combinations

$$
\hat{\mathbf M}=\tfrac12(\hat{\mathbf L}+\hat{\mathbf K}),\qquad \hat{\mathbf N}=\tfrac12(\hat{\mathbf L}-\hat{\mathbf K})
$$

**Symbols**

- $\hat{\mathbf K}$: rescaled Runge–Lenz vector (J s).
- $\hat{\mathbf M},\hat{\mathbf N}$: two mutually commuting angular momenta (J s).

each obey the angular momentum algebra and commute with each other, so the algebra is that of two independent spins: $\mathfrak{so}(4)=\mathfrak{su}(2)\oplus\mathfrak{su}(2)$. From Module 05, $\hat{\mathbf M}^2=\hbar^2\mu(\mu+1)$ and $\hat{\mathbf N}^2=\hbar^2\nu(\nu+1)$ with $\mu,\nu\in\{0,\tfrac12,1,\dots\}$. The constraint $\hat{\mathbf L}\cdot\hat{\mathbf K}=0$ from (5.3) gives $\hat{\mathbf M}^2-\hat{\mathbf N}^2=0$, so $\mu=\nu$. Finally (5.5) reads $\hat{\mathbf K}^2+\hat{\mathbf L}^2+\hbar^2=-m\gamma^2/2E$, and $\hat{\mathbf K}^2+\hat{\mathbf L}^2=2(\hat{\mathbf M}^2+\hat{\mathbf N}^2)=4\hbar^2\mu(\mu+1)$, hence

$$
\hbar^2(2\mu+1)^2=-\frac{m\gamma^2}{2E}\quad\Longrightarrow\quad E=-\frac{m\gamma^2}{2\hbar^2n^2},\qquad n=2\mu+1=1,2,3,\dots
$$

**Symbols**

- $\mu,\nu$: the "spin" quantum numbers of $\hat{\mathbf M}$ and $\hat{\mathbf N}$ (dimensionless, integer or half-integer; equal to each other here). Not to be confused with a magnetic moment or a frequency.

This is (4.4), since $m\gamma^2/\hbar^2=Z^2E_h$. The level is the $(\mu,\mu)$ representation, of dimension $(2\mu+1)^2=n^2$, and since $\hat{\mathbf L}=\hat{\mathbf M}+\hat{\mathbf N}$ is the sum of two spins $\mu$, it contains $\ell=0,1,\dots,2\mu=n-1$ once each. The "accidental" degeneracy is the dimension of an irreducible representation of a larger symmetry group. Pauli obtained the hydrogen spectrum this way from matrix mechanics in 1926, before the Schrödinger equation was available. Fock (1935) made the symmetry geometric: in momentum space, the bound states of energy $E$ are the hyperspherical harmonics on a three-sphere.

Two consequences are used below. First, $\hat{\mathbf A}$ changes $\ell$ by $\pm1$ at fixed $n$, so the eigenstates of $\hat A_z$ mix $\ell$ and have no definite parity. Second, within one shell the position operator is proportional to it,

$$
\hat{\mathbf r}\;\longrightarrow\;-\frac{3na}{2Z\hbar}\,\hat{\mathbf K}\qquad(\text{matrix elements within shell } n),
\tag{5.6}
$$

the quantum form of the classical statement that the time-averaged position on a Kepler ellipse lies $\tfrac32\times$(semi-major axis)$\times$(eccentricity) from the focus, on the aphelion side. Since $\hat K_z=\hat M_z-\hat N_z$ has eigenvalues $\hbar k$ with $k=-(n-1),\dots,n-1$, the operator $\hat z$ restricted to a shell has eigenvalues $\tfrac32nk\,a/Z$. Script 03 confirms this spectrum numerically for $n=2,3,4$; it is the linear Stark effect of section 8.

## 6. Fine structure

The Schrödinger Hamiltonian is the lowest order of an expansion in $v/c\sim Z\alpha$. Three corrections appear at relative order $(Z\alpha)^2$. All follow from expanding the Dirac equation ([Module 18](../18-relativistic-qm/README.md)); here each is motivated physically and evaluated in first-order perturbation theory. Throughout, $E_n$ is the Bohr energy (4.4) and the recurring combination is

$$
\frac{E_n^2}{2mc^2}=\frac{Z^4\alpha^2E_h}{8n^4},\qquad \alpha^2E_h=1.4490\ \text{meV}=h\times350.38\ \text{GHz}.
$$

### 6.1 Relativistic kinetic energy

Expanding $\sqrt{p^2c^2+m^2c^4}-mc^2=p^2/2m-p^4/8m^3c^2+\dots$ gives

$$
\hat H_{\rm rel}=-\frac{\hat{\mathbf p}^4}{8m^3c^2}.
\tag{6.1}
$$

This operator commutes with $\hat{\mathbf L}$ and does not act on spin, so it is already diagonal in the degenerate shell and its first-order shift is its expectation value. Using $\hat{\mathbf p}^2\lvert n\ell\rangle=2m(E_n-V)\lvert n\ell\rangle$ and the Hermiticity of $\hat{\mathbf p}^2$, $\langle\hat{\mathbf p}^4\rangle=4m^2\langle(E_n-V)^2\rangle$, and with (4.9), (4.10):

$$
E_{\rm rel}=-\frac{1}{2mc^2}\Bigl[E_n^2+2E_n\gamma\Bigl\langle\frac1r\Bigr\rangle+\gamma^2\Bigl\langle\frac1{r^2}\Bigr\rangle\Bigr]
=-\frac{E_n^2}{2mc^2}\Bigl[\frac{4n}{\ell+\frac12}-3\Bigr].
\tag{6.2}
$$

**Symbols**

- $\hat H_{\rm rel}$, $E_{\rm rel}$: relativistic kinetic-energy correction and its first-order shift (J). The subscripts so, D, fs and hf below label the spin–orbit, Darwin, total fine-structure and hyperfine terms in the same way.

### 6.2 Spin–orbit coupling

In the electron's rest frame the nucleus moves and its electric field $\boldsymbol{\mathcal E}$ appears partly as a magnetic field $\mathbf B'=-\mathbf v\times\boldsymbol{\mathcal E}/c^2$. For a central potential energy $V(r)$ the field at the electron is $\boldsymbol{\mathcal E}=(1/e)(dV/dr)\,\hat{\mathbf r}$, so $\mathbf B'=(1/emc^2r)(dV/dr)\,\mathbf L$. The electron's magnetic moment $\boldsymbol\mu_s=-g_s(e/2m)\mathbf S$ with $g_s=2$ then has energy $-\boldsymbol\mu_s\cdot\mathbf B'$. The rest frame is not inertial, and the resulting Thomas precession halves the result; the Dirac equation of Module 18 produces the factor automatically. This leaves

$$
\hat H_{\rm so}=\frac{1}{2m^2c^2}\,\frac1r\frac{dV}{dr}\;\hat{\mathbf L}\cdot\hat{\mathbf S}
=\frac{\gamma}{2m^2c^2r^3}\,\hat{\mathbf L}\cdot\hat{\mathbf S}\quad\text{(Coulomb)}.
\tag{6.3}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\boldsymbol{\mathcal E}$ | electric field ($\mathcal E$ is used for fields so that $E$ stays an energy) | V/m |
| $\hat{\mathbf S}$ | electron spin, $s=\tfrac12$ | J s |
| $g_s$ | electron spin g-factor; 2 in Dirac theory, $2(1+a_e)$ with $a_e=1.1597\times10^{-3}$ in nature | dimensionless |
| $\boldsymbol\mu_s$ | electron spin magnetic moment | J/T |

$\hat H_{\rm so}$ commutes with $\hat{\mathbf J}=\hat{\mathbf L}+\hat{\mathbf S}$ but not with $\hat{\mathbf L}$ or $\hat{\mathbf S}$ separately, so the good basis in the degenerate shell is the coupled one, $\lvert n\,\ell\,j\,m_j\rangle$ with $j=\ell\pm\tfrac12$ (Module 05), in which $\hat{\mathbf L}\cdot\hat{\mathbf S}=\tfrac12(\hat{\mathbf J}^2-\hat{\mathbf L}^2-\hat{\mathbf S}^2)$ is diagonal. With (4.11),

$$
E_{\rm so}=\frac{E_n^2}{mc^2}\;\frac{n\,[\,j(j+1)-\ell(\ell+1)-\tfrac34\,]}{\ell(\ell+\frac12)(\ell+1)}\qquad(\ell\ge1),
\tag{6.4}
$$

and $E_{\rm so}=0$ for $\ell=0$. The bracket equals $\ell$ for $j=\ell+\tfrac12$ and $-(\ell+1)$ for $j=\ell-\tfrac12$: the state with spin parallel to $\mathbf L$ lies higher.

### 6.3 Darwin term

A relativistic electron cannot be localised better than its reduced Compton wavelength $\hbar/mc=\alpha a_0=386$ fm, so it samples the potential averaged over a region of that size. Averaging a smooth function over a small isotropic displacement $\boldsymbol\delta$ adds $\tfrac16\langle\delta^2\rangle\nabla^2V$; the Dirac equation fixes the coefficient:

$$
\hat H_{\rm D}=\frac{\hbar^2}{8m^2c^2}\nabla^2V=\frac{\pi\hbar^2\gamma}{2m^2c^2}\,\delta^3(\mathbf r),\qquad
E_{\rm D}=\frac{\pi\hbar^2\gamma}{2m^2c^2}\lvert\psi(0)\rvert^2=\frac{E_n^2}{2mc^2}\,4n\,\delta_{\ell0},
\tag{6.5}
$$

using $\nabla^2(-\gamma/r)=4\pi\gamma\,\delta^3(\mathbf r)$ and (4.12). Only s-states are affected.

**Symbols**

- $\delta^3(\mathbf r)$: three-dimensional Dirac delta function ($\text{m}^{-3}$).
- $\delta_{\ell0}$: Kronecker delta, 1 for $\ell=0$ and 0 otherwise.

### 6.4 The result

Adding (6.2), (6.4) and (6.5), the dependence on $\ell$ cancels and for both $j=\ell\pm\tfrac12$ (and for $\ell=0$)

$$
E_{\rm fs}=-\frac{E_n^2}{2mc^2}\Bigl[\frac{4n}{j+\frac12}-3\Bigr]
=-\frac{Z^4\alpha^2E_h}{2n^3}\Bigl[\frac{1}{j+\frac12}-\frac{3}{4n}\Bigr].
\tag{6.6}
$$

**Symbols**

- $j$: total electronic angular momentum quantum number, $\tfrac12,\tfrac32,\dots,n-\tfrac12$ (dimensionless). Levels are named $n\ell_j$ with $\ell$ as a capital letter: $2P_{3/2}$.

Every level moves down. States with the same $n$ and $j$ but different $\ell$, such as $2S_{1/2}$ and $2P_{1/2}$, remain exactly degenerate, although the three contributions differ greatly between them (Worked example 2). The degeneracy survives to all orders in $Z\alpha$ in the exact Dirac solution for a point nucleus:

$$
E_{nj}=mc^2\Bigl[1+\frac{(Z\alpha)^2}{(n-\delta_j)^2}\Bigr]^{-1/2},\qquad
\delta_j=j+\tfrac12-\sqrt{(j+\tfrac12)^2-(Z\alpha)^2}.
\tag{6.7}
$$

**Symbols**

- $E_{nj}$: Dirac energy including the rest energy $mc^2$ (J).
- $\delta_j$: relativistic defect of the principal quantum number (dimensionless); $\delta_j\approx(Z\alpha)^2/(2j+1)$ for $Z\alpha\ll1$.

Its expansion is $mc^2+E_n+E_{\rm fs}+O(\alpha^6mc^2)$. The scaling $Z^4$ makes fine structure a dominant effect in heavy atoms.

### 6.5 The Lamb shift

In 1947 Lamb and Retherford found that $2S_{1/2}$ lies above $2P_{1/2}$ by about 1000 MHz, contradicting (6.7). Their own refinements and later microwave measurements settled on 1058 MHz: $1057.845(9)$ MHz (Lundeen and Pipkin 1981) and $1057.830(3)$ MHz (Bezginov et al. 2019). The shift is of order $\alpha^3\ln(1/\alpha)\,E_h$ and comes from the coupling of the electron to the quantised electromagnetic field: the electron's self-energy and the polarisation of the vacuum. It is calculated in [Module 21](../21-qed/README.md). Like the Darwin term it acts where $\lvert\psi(0)\rvert^2\neq0$, so it scales as $n^{-3}$ and is largest for $1S$ (8.17 GHz).

## 7. Hyperfine structure and the 21 cm line

The proton has spin $\hat{\mathbf I}$ with $I=\tfrac12$ and a magnetic moment

$$
\hat{\boldsymbol\mu}_p=g_p\frac{e}{2m_p}\hat{\mathbf I}=g_p\mu_N\frac{\hat{\mathbf I}}{\hbar},\qquad
\hat{\boldsymbol\mu}_e=-g_s\mu_B\frac{\hat{\mathbf S}}{\hbar},\qquad
\mu_B=\frac{e\hbar}{2m_e},\quad \mu_N=\frac{e\hbar}{2m_p}.
\tag{7.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\hat{\mathbf I}$ | nuclear spin | J s |
| $\hat{\boldsymbol\mu}_p$, $\hat{\boldsymbol\mu}_e$ | magnetic moment operators of the proton and of the electron spin ($\hat{\boldsymbol\mu}_e$ is the $\boldsymbol\mu_s$ of section 6.2) | J/T |
| $g_p$ | proton g-factor, $5.5857$; far from 2 because the proton is composite | dimensionless |
| $\mu_B$ | Bohr magneton, $5.7884\times10^{-5}$ eV/T; $\mu_B/h=13.996$ GHz/T | J/T |
| $\mu_N$ | nuclear magneton, $\mu_B/1836.15$; $\mu_N/h=7.6226$ MHz/T | J/T |

The magnetic field of a point dipole $\boldsymbol\mu$ is

$$
\mathbf B(\mathbf r)=\frac{\mu_0}{4\pi}\,\frac{3(\boldsymbol\mu\cdot\hat{\mathbf r})\hat{\mathbf r}-\boldsymbol\mu}{r^3}+\frac{2\mu_0}{3}\,\boldsymbol\mu\,\delta^3(\mathbf r).
$$

**Symbols**

- $\mathbf B(\mathbf r)$: magnetic flux density at displacement $\mathbf r$ from the dipole (T); $\hat{\mathbf r}=\mathbf r/r$ is the unit vector.
- $\mu_0=1/\varepsilon_0c^2$: vacuum permeability (T m/A).

The delta-function term is the field inside the source: it is what makes the volume integral of $\mathbf B$ over a sphere centred on the dipole equal $\tfrac{2}{3}\mu_0\boldsymbol\mu$, as for a uniformly magnetised sphere of any radius. For an s-state the first term averages to zero over angles, and only the contact term contributes to the hyperfine Hamiltonian $\hat H_{\rm hf}=-\hat{\boldsymbol\mu}_e\cdot\mathbf B_p$, where $\mathbf B_p$ is the field of the proton's moment at the electron:

$$
\hat H_{\rm hf}=\frac{2\mu_0}{3}\,g_sg_p\,\mu_B\mu_N\,\delta^3(\mathbf r)\,\frac{\hat{\mathbf S}\cdot\hat{\mathbf I}}{\hbar^2}.
\tag{7.2}
$$

With total angular momentum $\hat{\mathbf F}=\hat{\mathbf S}+\hat{\mathbf I}$, $\hat{\mathbf S}\cdot\hat{\mathbf I}=\tfrac12\hbar^2[F(F+1)-\tfrac32]$ equals $+\tfrac14\hbar^2$ for the triplet $F=1$ and $-\tfrac34\hbar^2$ for the singlet $F=0$. The splitting of the $nS$ level is therefore, using (4.12) and $\mu_0e^2=4\pi\alpha\hbar/c$,

$$
\Delta E_{\rm hf}=E_{F=1}-E_{F=0}=\frac{2\mu_0}{3}g_sg_p\mu_B\mu_N\lvert\psi_{n00}(0)\rvert^2
=\frac{g_s}{2}\cdot\frac{4}{3}\,g_p\,\frac{m_e}{m_p}\,\frac{\alpha^2E_h}{n^3}\Bigl(\frac{m}{m_e}\Bigr)^{3}.
\tag{7.3}
$$

**Symbols**

- $F$: total angular momentum quantum number of the atom (dimensionless).
- $(m/m_e)^3$: reduced-mass factor from $\lvert\psi(0)\rvert^2\propto a^{-3}$, with $m$ the reduced mass. In the last form $E_h$ is the Hartree energy for $m=m_e$.

Hyperfine structure is smaller than fine structure by roughly $g_pm_e/m_p\sim3\times10^{-3}$. For $n=1$, (7.3) gives 1420.49 MHz (Worked example 3). The measured value is

$$
\nu_{\rm hf}(1S)=1\,420.405\,751\,768(1)\ \text{MHz},\qquad \lambda=21.106\ \text{cm},\qquad h\nu/k_B=68\ \text{mK}.
$$

Here $\lambda=c/\nu_{\rm hf}$ is the wavelength and $h\nu/k_B$ the equivalent temperature. The triplet lies above the singlet. The transition between them is magnetic dipole and very slow: the spontaneous lifetime is about $1.1\times10^{7}$ years. It is nevertheless the most important line in radio astronomy, because interstellar space contains enough hydrogen to compensate. For $\ell\ge1$ the delta term is absent and the dipole–dipole and orbital terms give smaller splittings: 59 MHz for $2P_{1/2}$ and 24 MHz for $2P_{3/2}$, against 178 MHz for $2S_{1/2}$. Deuterium ($I=1$, smaller moment) has $\nu_{\rm hf}=327.38$ MHz.

## 8. Atoms in external fields

### 8.1 Zeeman effect

A uniform field $\mathbf B=B\hat{\mathbf z}$ couples to the orbital and spin magnetic moments (the orbital part is derived from minimal coupling in section 9.1):

$$
\hat H_Z=\frac{\mu_B}{\hbar}\bigl(\hat L_z+g_s\hat S_z\bigr)B+\frac{e^2B^2}{8m_e}\,(\hat x^2+\hat y^2).
\tag{8.1}
$$

**Symbols**

- $B$: magnetic flux density (T).
- $\hat H_Z$: Zeeman Hamiltonian (J); $\hat L_z$, $\hat S_z$ are the components of orbital and spin angular momentum along the field.
- $\hat x,\hat y$: electron coordinates perpendicular to the field (m).

The second, diamagnetic, term is of relative size about $n^4B/(5\times10^5\ \text{T})$ compared with the first and is dropped here; it matters for Rydberg atoms and in the $10^2$–$10^5$ T fields of magnetic white dwarfs. Which basis diagonalises the linear term depends on how $\mu_BB$ compares with the fine-structure splitting.

*Weak field.* $\hat H_Z$ is a perturbation on levels of definite $j$. Within such a level any vector operator has matrix elements proportional to those of $\hat{\mathbf J}$ (the projection theorem, a case of the Wigner–Eckart theorem of [Module 10](../10-symmetries/README.md)): $\langle\hat S_z\rangle=\langle\hat{\mathbf S}\cdot\hat{\mathbf J}\rangle\,m_j/\hbar j(j+1)$. With $\hat L_z+2\hat S_z=\hat J_z+\hat S_z$ and $\hat{\mathbf S}\cdot\hat{\mathbf J}=\tfrac12(\hat{\mathbf J}^2+\hat{\mathbf S}^2-\hat{\mathbf L}^2)$, taking $g_s=2$,

$$
E_Z=g_J\,\mu_BB\,m_j,
\tag{8.2}
$$

$$
g_J=1+\frac{j(j+1)+s(s+1)-\ell(\ell+1)}{2j(j+1)}.
\tag{8.3}
$$

**Symbols**

- $s$: electron spin quantum number, $\tfrac12$ (dimensionless).
- $g_J$: Landé g-factor (dimensionless); $2$ for $S_{1/2}$, $\tfrac23$ for $P_{1/2}$, $\tfrac43$ for $P_{3/2}$.
- $m_j$: eigenvalue of $\hat J_z/\hbar$ (dimensionless).

Each level splits into $2j+1$ equally spaced sublevels, but with a different spacing for each level, so spectral lines split into many components (the historically "anomalous" Zeeman effect, unexplained until spin was introduced in 1925).

*Strong field (Paschen–Back).* When $\mu_BB$ exceeds the fine structure, $\hat H_Z$ is diagonalised first, in the uncoupled basis, and $\hat H_{\rm fs}$ is the perturbation:

$$
E=\mu_BB\,(m_\ell+2m_s)+E_{\rm rel}+E_{\rm D}+\xi_{n\ell}\,m_\ell m_s,\qquad
\xi_{n\ell}=\frac{\hbar^2\gamma}{2m^2c^2}\Bigl\langle\frac1{r^3}\Bigr\rangle .
\tag{8.4}
$$

**Symbols**

- $\xi_{n\ell}$: spin–orbit constant, defined so that $\hat H_{\rm so}=\xi_{n\ell}\hat{\mathbf L}\cdot\hat{\mathbf S}/\hbar^2$ within the subshell (J). For hydrogen $2p$, $\xi/h=7.30$ GHz.

The crossover for $n=2$ is at $B\approx(10.95\ \text{GHz})/(14.0\ \text{GHz/T})=0.78$ T. In between, one diagonalises $\hat H_{\rm fs}+\hat H_Z$ numerically (script 03); $m_j=m_\ell+m_s$ is conserved at every field.

*Hyperfine levels.* The same analysis applies with $(\mathbf L,\mathbf S,\mathbf J)\to(\mathbf J,\mathbf I,\mathbf F)$: at weak field $E=g_F\mu_BB\,m_F$, with the nuclear moment negligible. For hydrogen $1S$, $F=1$ has $g_F=1$ (14.0 Hz/nT), and the crossover field is only $0.05$ T. Alkali ground-state Zeeman frequencies are what optically pumped magnetometers measure: 3.50 Hz/nT for caesium $F=4$ ($g_F=\tfrac14$).

### 8.2 Stark effect

A uniform electric field $\mathcal E\hat{\mathbf z}$ adds

$$
\hat H_S=e\,\mathcal E\,\hat z
\tag{8.5}
$$

for an electron of charge $-e$, where $\mathcal E$ is the field strength (V/m) and $\hat H_S$ the Stark Hamiltonian (J). $\hat z$ is odd under parity, so its expectation value vanishes in any state of definite parity: a non-degenerate atomic level has no permanent electric dipole moment and no first-order Stark shift. Hydrogen is the exception, because states of opposite parity ($\ell$ and $\ell\pm1$) are degenerate. Diagonalising $\hat H_S$ in the shell with (5.6) gives

$$
E_S=\tfrac32\,n\,k\;\frac{ea\,\mathcal E}{Z},\qquad k=-(n-1),\dots,n-1,\quad\text{multiplicity } n-\lvert k\rvert .
\tag{8.6}
$$

**Symbols**

- $\mathcal E$: applied electric field strength (V/m).
- $k$: integer labelling the Stark sublevels; in parabolic coordinates $k=n_1-n_2$ (dimensionless).

For $n=2$ the only nonzero matrix element is $\langle2s\vert\hat z\vert2p,m_\ell{=}0\rangle=-3a$, so the eigenstates are $(\lvert2s\rangle\pm\lvert2p_0\rangle)/\sqrt2$ with energies $\mp3ea\mathcal E$, and $\lvert2p,\pm1\rangle$ are unshifted. These states have a permanent dipole moment $3ea_0$ (7.6 debye); at 1 kV/cm, $3ea_0\mathcal E/h=3.84$ GHz.

That number is comparable to the fine structure, so real hydrogen is not in the degenerate regime at such fields. The states that mix are $2S_{1/2}$ and $2P_{1/2}$, separated by the Lamb shift $L$, with coupling $\sqrt3\,ea_0\mathcal E$. The two-level problem gives a splitting $\sqrt{L^2+12(ea_0\mathcal E)^2}$: quadratic in $\mathcal E$ below about 240 V/cm and linear above (script 03). The same mixing makes the metastable $2S$ state (lifetime 0.12 s) decay through $2P$ (1.6 ns) in a modest field, which is how $2S$ atoms are detected.

For a non-degenerate state the shift starts at second order,

$$
\Delta E=-\tfrac12\,\alpha_d\,\mathcal E^2,\qquad \alpha_d(1S)=\tfrac92\,(4\pi\varepsilon_0)\,a_0^3 ,
\tag{8.7}
$$

**Symbols**

- $\alpha_d$: static dipole polarisability ($\text{C m}^2/\text{V}$); $\alpha_d/4\pi\varepsilon_0$ is a volume, $0.667\ \text{Å}^3$ for hydrogen.

a result obtained exactly in Problem 10 and by perturbation theory in Module 07. Even at 100 kV/cm the ground-state shift is only 5.6 MHz. Finally, the total potential $-e^2/4\pi\varepsilon_0r+e\mathcal Ez$ has a saddle point, over which the electron escapes classically when $\mathcal E>E_h/(16n^4ea_0)$: $3\times10^{10}$ V/m for $n=1$ but only 51 V/cm for $n=50$.

## 9. A charged particle in an electromagnetic field

### 9.1 Minimal coupling

The classical Lagrangian $\tfrac12m\mathbf v^2+q\,\mathbf v\cdot\mathbf A-q\varphi$ reproduces the Lorentz force. Its canonical momentum is $\mathbf p=m\mathbf v+q\mathbf A$, not $m\mathbf v$, and the Hamiltonian is $(\mathbf p-q\mathbf A)^2/2m+q\varphi$. Quantisation imposes $[\hat x_i,\hat p_j]=i\hbar\delta_{ij}$ on the *canonical* pair, so $\hat{\mathbf p}=-i\hbar\nabla$ still, and

$$
\hat H=\frac{1}{2m}\bigl(\hat{\mathbf p}-q\mathbf A(\hat{\mathbf r},t)\bigr)^2+q\,\varphi(\hat{\mathbf r},t).
\tag{9.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $q$ | charge of the particle ($-e$ for an electron) | C |
| $\mathbf A$ | vector potential, $\mathbf B=\nabla\times\mathbf A$ | T m |
| $\varphi$ | scalar potential, $\boldsymbol{\mathcal E}=-\nabla\varphi-\partial_t\mathbf A$ | V |
| $\hat{\boldsymbol\pi}=\hat{\mathbf p}-q\mathbf A$ | kinetic momentum $m\hat{\mathbf v}$ | kg m/s |

This prescription, $\mathbf p\to\mathbf p-q\mathbf A$, is called minimal coupling. The components of the kinetic momentum do not commute:

$$
[\hat\pi_i,\hat\pi_j]=-q\bigl([\hat p_i,A_j]+[A_i,\hat p_j]\bigr)=i\hbar q\,(\partial_iA_j-\partial_jA_i)=i\hbar q\,\epsilon_{ijk}B_k .
\tag{9.2}
$$

In a magnetic field the velocity components are incompatible observables. Everything in section 9.3 follows from this.

For a uniform field take $\mathbf A=\tfrac12\mathbf B\times\mathbf r$ (the symmetric gauge, with $\nabla\cdot\mathbf A=0$). Expanding the square in (9.1),

$$
\hat H=\frac{\hat{\mathbf p}^2}{2m}-\frac{q}{2m}\,\mathbf B\cdot\hat{\mathbf L}+\frac{q^2}{8m}\,(\mathbf B\times\hat{\mathbf r})^2+q\varphi ,
$$

which for $q=-e$ is the orbital Zeeman term and the diamagnetic term of (8.1). The spin term $-\hat{\boldsymbol\mu}_s\cdot\mathbf B$ has to be added by hand in non-relativistic theory; the Dirac equation supplies it with $g_s=2$.

### 9.2 Gauge invariance

The potentials are not unique: for any function $\chi(\mathbf r,t)$,

$$
\mathbf A'=\mathbf A+\nabla\chi,\qquad \varphi'=\varphi-\partial_t\chi,\qquad \psi'=e^{iq\chi/\hbar}\,\psi
\tag{9.3}
$$

**Symbols**

- $\chi(\mathbf r,t)$: gauge function (T m$^2$ = Wb).

describe the same physics. The fields are unchanged, and since $(\hat{\mathbf p}-q\mathbf A')e^{iq\chi/\hbar}\psi=e^{iq\chi/\hbar}(\hat{\mathbf p}-q\mathbf A)\psi$ and $(i\hbar\partial_t-q\varphi')e^{iq\chi/\hbar}\psi=e^{iq\chi/\hbar}(i\hbar\partial_t-q\varphi)\psi$, the transformed wavefunction satisfies the Schrödinger equation with the transformed potentials. Gauge-invariant quantities are $\lvert\psi\rvert^2$, the kinetic momentum, and the probability current

$$
\mathbf j=\frac1m\operatorname{Re}\bigl[\psi^*(\hat{\mathbf p}-q\mathbf A)\psi\bigr].
\tag{9.4}
$$

**Symbols**

- $\mathbf j(\mathbf r,t)$: probability current density ($\text{m}^{-2}\,\text{s}^{-1}$), obeying $\partial_t\lvert\psi\rvert^2+\nabla\cdot\mathbf j=0$; multiply by $q$ for the electric current density.

The canonical momentum $\hat{\mathbf p}$ and the phase of $\psi$ at a point are not gauge invariant and are not observable. The combination $\nabla-iq\mathbf A/\hbar$ is the spatial part of the covariant derivative $D_\mu$ of the notation page. [Module 21](../21-qed/README.md) turns the logic around: requiring invariance under local phase changes *forces* the existence of a field $A_\mu$ coupled in this way.

### 9.3 Landau levels

Take $\mathbf B=B\hat{\mathbf z}$ with $B>0$ and $\varphi=0$. Motion along $z$ is free, with conserved momentum $p_z$. In the plane, $[\hat\pi_x,\hat\pi_y]=i\hbar qB$ is a canonical commutator up to a constant, so $\hat\pi_x$ and $\hat\pi_y$ play the roles of position and momentum of a one-dimensional oscillator. With $\sigma=\operatorname{sgn}(q)$ (the sign of $qB$) define

$$
\hat a=\frac{\hat\pi_x+i\sigma\hat\pi_y}{\sqrt{2\hbar\lvert q\rvert B}},\qquad [\hat a,\hat a^\dagger]=1,\qquad
\hat\pi_x^2+\hat\pi_y^2=\hbar\lvert q\rvert B\,(2\hat a^\dagger\hat a+1),
\tag{9.5}
$$

so that

$$
E_{n,p_z}=\hbar\omega_c\bigl(n+\tfrac12\bigr)+\frac{p_z^2}{2m},\qquad \omega_c=\frac{\lvert q\rvert B}{m},\qquad n=0,1,2,\dots
\tag{9.6}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\omega_c$ | cyclotron angular frequency; $\omega_c/2\pi=28.0$ GHz/T for a free electron | rad/s |
| $n$ | Landau level index (not the principal quantum number) | dimensionless |
| $\hat a$ | lowering operator for the Landau level index | dimensionless |
| $\sigma$ | sign of the charge, $\pm1$ (for $B>0$) | dimensionless |
| $p_z$ | momentum along the field | kg m/s |

The spectrum of the planar motion is discrete and enormously degenerate. Classically the orbit is a circle whose radius fixes the energy and whose centre can be anywhere; the centre coordinates $\hat X=\hat x+\hat\pi_y/qB$ and $\hat Y=\hat y-\hat\pi_x/qB$ commute with $\hat H$ and supply the degeneracy. To count it, use the Landau gauge $\mathbf A=(0,Bx,0)$. Then $\hat p_y$ commutes with $\hat H$, and $\psi=e^{ik_yy}\phi(x)$ gives

$$
\Bigl[\frac{\hat p_x^2}{2m}+\tfrac12m\omega_c^2(x-x_0)^2\Bigr]\phi=E\phi,\qquad x_0=\frac{\hbar k_y}{qB},\qquad \ell_B=\sqrt{\frac{\hbar}{\lvert q\rvert B}} .
\tag{9.7}
$$

**Symbols**

- $k_y$: wavenumber along $y$ (rad/m); it sets the centre $x_0$ of the oscillator, not the energy.
- $\phi(x)$: the $x$-dependent factor of the wavefunction ($\text{m}^{-1/2}$); $x_0$: its centre (m).
- $\ell_B$: magnetic length, the oscillator length of (9.7); $25.66\ \text{nm}/\sqrt{B/\text{T}}$ for $\lvert q\rvert=e$, independent of mass.

In a sample of size $L_x\times L_y$ with periodic boundary conditions in $y$, $k_y=2\pi\times\text{integer}/L_y$, and requiring $0<x_0<L_x$ leaves

$$
N_\phi=\frac{\lvert q\rvert B\,L_xL_y}{h}=\frac{\Phi}{\Phi_0},\qquad \Phi_0=\frac{h}{\lvert q\rvert}
\tag{9.8}
$$

**Symbols**

- $L_x,L_y$: sample dimensions (m); $N_\phi$: number of states in one Landau level (dimensionless).
- $\Phi=BL_xL_y$: magnetic flux through the sample (Wb).
- $\Phi_0$: flux quantum; $h/e=4.1357\times10^{-15}$ Wb.

states per Landau level: one state per flux quantum, $2.418\times10^{14}\ \text{m}^{-2}$ per tesla. The states look entirely different in the symmetric gauge (rings around the origin, $\psi\propto(x+i\sigma y)^{p}e^{-(x^2+y^2)/4\ell_B^2}$ with $p=0,1,2,\dots$ in the lowest level), but the spectrum and the count are the same, as script 04 verifies. Because $[\hat X,\hat Y]=-i\hbar/qB$, the two centre coordinates cannot both be sharp, and each state occupies an area $2\pi\ell_B^2$. Landau levels are the starting point of the quantum Hall effects ([Module 26](../26-topological-phases/README.md)).

Including spin adds $g_s\mu_BB\,m_s$. For a free electron $\hbar\omega_c=2\mu_BB$, so with $g_s=2$ the levels $(n,\uparrow)$ and $(n+1,\downarrow)$ would coincide. The small mismatch is $a_e\hbar\omega_c$, and measuring it for a single electron in a Penning trap gives $g_s/2=1.001\,159\,652\,180\,59(13)$ (Fan et al. 2023), which Module 21 compares with the QED prediction.

### 9.4 The Aharonov–Bohm effect: a first look

Suppose a particle moves where $\mathbf B=0$ but $\mathbf A\neq0$, for example outside a long solenoid. Locally $\mathbf A=\nabla\chi$ with $\chi(\mathbf r)=\int^{\mathbf r}\mathbf A\cdot d\mathbf l$, and by (9.3) the solution is $\psi=e^{iq\chi/\hbar}\psi^{(0)}$ with $\psi^{(0)}$ the field-free solution. But around the solenoid $\chi$ is multivalued: by Stokes' theorem it changes by the enclosed flux $\Phi$ in one circuit. Two partial waves passing on opposite sides therefore acquire a relative phase

$$
\Delta\phi_{AB}=\frac{q}{\hbar}\oint\mathbf A\cdot d\mathbf l=\frac{q\Phi}{\hbar}=2\pi\operatorname{sgn}(q)\,\frac{\Phi}{\Phi_0} .
\tag{9.9}
$$

**Symbols**

- $\Delta\phi_{AB}$: Aharonov–Bohm phase (rad); gauge invariant, because it depends only on the flux.

The interference pattern shifts although the particle never enters the field. The cleanest demonstration is by Tonomura et al. (1986), using electron holography on toroidal magnets coated in superconducting niobium to exclude any stray field. For a particle confined to a ring of radius $R$ threaded by $\Phi$, where $A_\phi=\Phi/2\pi R$, the eigenfunctions are $e^{im_\ell\phi}$ with

$$
E_{m_\ell}=\frac{\hbar^2}{2mR^2}\Bigl(m_\ell-\frac{q\Phi}{h}\Bigr)^2,\qquad m_\ell=0,\pm1,\pm2,\dots
\tag{9.10}
$$

**Symbols**

- $R$: ring radius (m); $\phi$ is the azimuthal angle and $A_\phi$ the azimuthal component of $\mathbf A$ on the ring (T m).
- $m_\ell$: integer eigenvalue of the canonical $\hat L_z/\hbar$ (dimensionless).

The spectrum is periodic in $\Phi$ with period $\Phi_0$: a whole number of flux quanta is undetectable. The local description uses a potential that is not unique; the gauge-invariant description uses the fields, which act non-locally. Which to regard as fundamental is a question the formalism leaves open. [Module 12](../12-path-integrals/README.md) rederives (9.9) from the path integral, and Module 08 relates it to the Berry phase. With $q\mathbf B\to2m\boldsymbol\Omega$ it becomes the Sagnac phase $2m\boldsymbol\Omega\cdot\mathbf S/\hbar$ of a matter-wave gyroscope enclosing area $\mathbf S$ (Module 17).

## 10. Many-electron atoms in outline

For $N$ electrons

$$
\hat H=\sum_{i=1}^N\Bigl[\frac{\hat{\mathbf p}_i^2}{2m_e}-\frac{Ze^2}{4\pi\varepsilon_0r_i}\Bigr]+\sum_{i<j}\frac{e^2}{4\pi\varepsilon_0\lvert\mathbf r_i-\mathbf r_j\rvert},
\tag{10.1}
$$

**Symbols**

- $\mathbf r_i,\hat{\mathbf p}_i$: position and momentum of electron $i$ (m, kg m/s).

and the repulsion is not small: in helium, ignoring it gives $-108.8$ eV for the ground state against the measured $-79.0$ eV. No exact solution exists. The organising idea is the **central-field approximation**: each electron moves in a spherically symmetric potential $V_{\rm cf}(r)$ produced by the nucleus and the averaged charge of the others, determined self-consistently (Hartree–Fock, [Module 11](../11-identical-particles/README.md)). $V_{\rm cf}$ tends to $-Ze^2/4\pi\varepsilon_0r$ near the nucleus and to $-(Z-N+1)e^2/4\pi\varepsilon_0r$ far away.

Three consequences follow from sections 1–5.

1. *Orbitals keep the labels $n\ell$,* since the potential is central, but $V_{\rm cf}$ is not $1/r$, so the SO(4) degeneracy is gone. Low-$\ell$ orbitals penetrate the screening cloud, feel more of the nuclear charge and lie lower: $E_{ns}<E_{np}<E_{nd}$. For a single valence electron this is summarised by a quantum defect, $E_{n\ell}=-E_h/2(n-\delta_\ell)^2$; sodium has $\delta_s\approx1.37$ for $3s$ (from its 5.139 eV ionisation energy) and $\delta_d\approx0.01$.
2. *The Pauli principle* (Module 11) allows at most $2(2\ell+1)$ electrons in a subshell. Filling subshells in order of energy, approximately the order of increasing $n+\ell$ (1s, 2s, 2p, 3s, 3p, 4s, 3d, 4p, 5s, 4d, 5p, 6s, 4f, 5d, 6p, 7s, ...), generates the periodic table with its row lengths 2, 8, 8, 18, 18, 32, 32. Chemistry is set by the outermost subshell: alkalis ($ns^1$), halogens ($np^5$), noble gases (closed $np^6$), transition metals (filling $3d$, $4d$, $5d$), lanthanides (filling $4f$).
3. *Within a configuration,* the residual electron repulsion splits the states into **terms** ${}^{2S+1}L$ of definite total $L$ and $S$, by electronvolts; spin–orbit coupling then splits each term into levels ${}^{2S+1}L_J$. This ordering of effects (LS coupling) holds for light atoms; for heavy atoms spin–orbit coupling, which grows steeply with $Z$, wins and $jj$ coupling is the better description.

**Hund's rules** give the ground level of a configuration: (1) maximise $S$; (2) for that $S$, maximise $L$; (3) $J=\lvert L-S\rvert$ if the subshell is less than half full, $J=L+S$ if more. The first rule reflects exchange: a spin-symmetric state has an antisymmetric spatial wavefunction. The textbook argument is that this keeps the electrons apart; accurate calculations show the energy gain comes largely from reduced screening of the nucleus. Examples: carbon $2p^2\to{}^3P_0$; nitrogen $2p^3\to{}^4S_{3/2}$; $\text{Cr}^{3+}$ $3d^3\to{}^4F_{3/2}$; $\text{Fe}^{2+}$ $3d^6\to{}^5D_4$; $\text{Fe}^{3+}$ $3d^5\to{}^6S_{5/2}$.

**Crystal fields.** An ion in a mineral is not in a spherical environment. Six oxygen neighbours at the corners of an octahedron split the five $d$ orbitals into a lower triplet $t_{2g}$ (lobes between the ligands) and an upper doublet $e_g$ (lobes pointing at them), separated by $\Delta_o\approx1$–$2.5$ eV for $3d$ ions. That is the energy of visible and near-infrared photons, and is why transition-metal minerals are coloured (Applications). When $\Delta_o$ exceeds the exchange energy gained by Hund's first rule, the ion abandons the high-spin arrangement and pairs its electrons in $t_{2g}$; pressure raises $\Delta_o$ and drives this spin transition in the iron of the lower mantle.

## Worked examples

### Worked example 1: the deuteron as a spherical well

*Given.* The deuteron is the only bound state of a neutron and a proton, with binding energy $B=2.2246$ MeV, spin 1 and $\ell=0$ (to a good approximation). Model the nuclear force as a square well of radius $a=2.1$ fm. Find the depth $V_0$ and the probability that the nucleons are farther apart than $a$.

*Solution.* The reduced mass is $m=m_pm_n/(m_p+m_n)$, $mc^2=469.46$ MeV, and $\hbar c=197.327$ MeV fm. From (2.3),

$$
\kappa=\frac{\sqrt{2mc^2B}}{\hbar c}=\frac{\sqrt{2\times469.46\times2.2246}}{197.327}\ \text{fm}^{-1}=0.2316\ \text{fm}^{-1},\qquad \frac1\kappa=4.32\ \text{fm}.
$$

The decay length is already twice the range of the force. The threshold depth for any bound state is $\pi^2(\hbar c)^2/(8mc^2a^2)=23.2$ MeV. Solving $K\cot Ka=-\kappa$ numerically (script 01) gives $Ka=1.8305$, a little past $\pi/2=1.5708$, and

$$
V_0=B+\frac{(\hbar c)^2K^2}{2mc^2}=2.22+31.51=33.7\ \text{MeV}.
$$

With $u=A\sin Kr$ inside and $A\sin(Ka)\,e^{-\kappa(r-a)}$ outside, the probabilities are proportional to $a/2-\sin(2Ka)/4K=1.192$ fm inside and $\sin^2(Ka)/2\kappa=2.017$ fm outside, so

$$
P(r>a)=\frac{2.017}{1.192+2.017}=0.63 .
$$

*Interpretation.* The deuteron is bound by 2.2 MeV in a 34 MeV well, and the nucleons spend nearly two thirds of the time outside the range of their interaction, in the classically forbidden region. A second s-state would need $Ka>3\pi/2$, that is $V_0>209$ MeV, so there are no excited states. The well for antiparallel spins is slightly shallower than threshold, which is why there is no bound singlet deuteron, dineutron or diproton. Such weakly bound "halo" states are universal: their properties depend on $\kappa$ and hardly at all on the shape of the potential.

### Worked example 2: the fine structure of $n=2$, term by term

*Given.* Hydrogen, $n=2$. Evaluate (6.2), (6.4), (6.5) for $2S_{1/2}$, $2P_{1/2}$, $2P_{3/2}$ and compare the $2P_{3/2}$–$2P_{1/2}$ interval with experiment.

*Solution.* The unit is $u\equiv E_2^2/2mc^2=\alpha^2E_h/128=11.32\ \mu\text{eV}=h\times2.7373$ GHz.

| Level | Kinetic (6.2) | Spin–orbit (6.4) | Darwin (6.5) | Total | Total (GHz) |
|---|---|---|---|---|---|
| $2S_{1/2}$ | $-13u$ | $0$ | $+8u$ | $-5u$ | $-13.687$ |
| $2P_{1/2}$ | $-\tfrac73u$ | $-\tfrac83u$ | $0$ | $-5u$ | $-13.687$ |
| $2P_{3/2}$ | $-\tfrac73u$ | $+\tfrac43u$ | $0$ | $-u$ | $-2.737$ |

For example, the kinetic term of $2S$ is $-u[4\cdot2/\tfrac12-3]=-13u$, and the spin–orbit term of $2P_{3/2}$ is $2u\cdot2\cdot1/(1\cdot\tfrac32\cdot2)=\tfrac43u$. The $2S_{1/2}$ and $2P_{1/2}$ totals agree although no individual term does. The interval is

$$
\Delta\nu=4u/h=\frac{\alpha^2E_h}{32h}=10\,949.3\ \text{MHz}.
$$

Three refinements, each computed in script 02: the exact Dirac formula (6.7) adds 0.4 MHz; the reduced mass multiplies by $m/m_e=0.999456$, giving 10 943.7 MHz; and because the interval is entirely spin–orbit, which is proportional to $g_s-1=1+2a_e$, the anomalous moment multiplies by $1.002319$, giving 10 969.08 MHz. The measured value, from the Lamb shift $1057.845(9)$ MHz plus the $2P_{3/2}$–$2S_{1/2}$ interval $9911.200(12)$ MHz, is 10 969.045(15) MHz.

*Interpretation.* Perturbation theory with three physical inputs reproduces the interval to 4 parts in $10^6$; the remaining 0.04 MHz is the size of the neglected recoil and higher-order QED terms. The Lamb shift itself, 10 % of the interval, is absent from every line of the table.

### Worked example 3: the 21 cm line

*Given.* $g_p=5.58569$, $m_e/m_p=1/1836.153$, $\alpha^2E_h/h=350.377$ GHz, $a_e=1.15965\times10^{-3}$. Predict the hyperfine frequency of ground-state hydrogen.

*Solution.* Equation (7.3) with $g_s=2$, $n=1$ and infinite proton mass:

$$
\nu_0=\frac43\times5.58569\times\frac{350.377\ \text{GHz}}{1836.153}=1421.16\ \text{MHz}.
$$

The electron moment is larger by $g_s/2=1+a_e$: $\nu=1422.81$ MHz. The density at the proton is reduced by $(m/m_e)^3=(1+m_e/m_p)^{-3}=0.998368$: $\nu=1420.49$ MHz. The measured frequency is $1420.4058$ MHz.

*Interpretation.* Two corrections of order $10^{-3}$, with opposite signs, are both needed to reach agreement at the $6\times10^{-5}$ level. The residual comes from higher-order QED and, at the level of tens of parts per million, from the finite size and internal structure of the proton, which is what limits the theory. The experiment, done with hydrogen masers, is good to $10^{-12}$: this is a case where measurement is six orders of magnitude ahead of calculation, and the comparison is used to learn about the proton.

### Worked example 4: the proton radius in electronic and muonic hydrogen

*Given.* The proton's charge is spread over a distribution with rms radius $r_p\approx0.84$ fm. Find the resulting shift of $nS$ levels in ordinary hydrogen and in muonic hydrogen ($\mu^-p$, $m_\mu=206.768\,m_e$).

*Solution.* Let $\delta V(\mathbf r)$ be the difference between the electron's potential energy in the field of the extended charge and of a point charge. It is nonzero only for $r\lesssim r_p\ll a$, where $\psi\approx\psi(0)$, so $\Delta E=\lvert\psi(0)\rvert^2\int\delta V\,d^3r$. Using $\nabla^2r^2=6$, integrating by parts twice, and Poisson's equation $\nabla^2\delta V=(e/\varepsilon_0)(\rho-\rho_{\rm point})$,

$$
\int\delta V\,d^3r=\frac16\int r^2\,\nabla^2\delta V\,d^3r=\frac{Ze^2}{6\varepsilon_0}\,r_p^2,
$$

since $\int r^2\rho\,d^3r=Ze\,r_p^2$ by definition and the point charge contributes nothing. With (4.12),

$$
\Delta E_{nS}=\frac{Ze^2}{6\varepsilon_0}\lvert\psi_{n00}(0)\rvert^2r_p^2=\frac{2Z^4}{3n^3}\,E_h\Bigl(\frac{r_p}{a}\Bigr)^2 ,
\tag{W4.1}
$$

**Symbols**

- $\rho(\mathbf r)$: nuclear charge density (C/m$^3$); $r_p^2=\int r^2\rho\,d^3r/Ze$.
- $a$, $E_h$: Bohr radius and Hartree energy of the system, both evaluated with its reduced mass.

The shift is positive (less binding) and scales as $m^3$. For electronic hydrogen, $a=0.52946$ Å and $E_h=27.197$ eV: $\Delta E_{1S}/h=1.105$ MHz and $\Delta E_{2S}/h=0.138$ MHz, which is $1.3\times10^{-4}$ of the $2S$–$2P$ Lamb shift. For muonic hydrogen the reduced mass is $185.84\,m_e$, so $a=284.75$ fm and

$$
\Delta E_{2S}=5.20\ \text{meV}\times\Bigl(\frac{r_p}{\text{fm}}\Bigr)^2=3.67\ \text{meV}=h\times888\ \text{GHz},
$$

which is 1.8 % of the muonic $2S$–$2P$ splitting of 202.4 meV (a splitting dominated by vacuum polarisation, with $2S$ *below* $2P$). The ratio of the two shifts is $(185.84/0.99946)^3=6.4\times10^6$.

*Interpretation.* The muon orbits 186 times closer, so the muonic Lamb shift is a proton-radius meter. In 2010 the $2S$–$2P$ line of muonic hydrogen was found near 6.0 μm, displaced by $5.20\times(0.8768^2-0.8418^2)$ meV $=0.31$ meV $\approx75$ GHz from where the then-accepted radius put it, four times the 18.6 GHz natural linewidth. The full theory replaces the coefficient 5.20 by 5.2275 meV/fm$^2$ and adds a small two-photon-exchange term.

### Worked example 5: Landau levels in a GaAs two-dimensional electron gas

*Given.* Electrons at a GaAs/AlGaAs interface: effective mass $m^*=0.067\,m_e$, sheet density $n_s=3.0\times10^{15}\ \text{m}^{-2}$, g-factor $g^*=-0.44$, field $B=5$ T perpendicular to the layer.

*Solution.* From (9.6)–(9.8) with $m\to m^*$:

$$
\hbar\omega_c=\frac{\hbar eB}{m^*}=8.64\ \text{meV}\ (100\ \text{K}),\qquad
\ell_B=\sqrt{\frac{\hbar}{eB}}=11.5\ \text{nm},\qquad
\frac{eB}{h}=1.21\times10^{15}\ \text{m}^{-2}.
$$

The Zeeman splitting $\lvert g^*\rvert\mu_BB=0.13$ meV is 70 times smaller than $\hbar\omega_c$, the reverse of the free-electron case, because the small band mass raises $\omega_c$ but not $\mu_B$. The filling factor is $\nu=n_sh/eB=2.48$: the two spin states of $n=0$ are full and $n=1$ is a quarter full. Exactly $\nu=2$ is reached at $B=n_sh/2e=6.20$ T and $\nu=1$ at 12.4 T.

*Interpretation.* For the levels to be resolved one needs $k_BT\ll\hbar\omega_c$ (a few kelvin is ample) and many cyclotron orbits between collisions, $\omega_c\tau=\mu B\gg1$ with $\tau$ the momentum-relaxation time (s) and $\mu=e\tau/m^*$ the mobility; a modest $\mu=10\ \text{m}^2/\text{V s}$ gives 50. Under these conditions the Hall resistance at $\nu=2$ is $h/2e^2=12\,906.4\ \Omega$ to parts in $10^{10}$. Why a quantity built from $h$ and $e$ alone survives disorder is the subject of Module 26.

## Applications

**Precision spectroscopy of hydrogen and the Rydberg constant.** The $1S$–$2S$ transition is driven by two counter-propagating 243 nm photons, which cancels the first-order Doppler shift, and has a natural width of 1.3 Hz. Its frequency is $2\,466\,061\,413\,187\,035(10)$ Hz (Parthey et al. 2011), a fractional uncertainty of $4\times10^{-15}$. Theory expresses each level as $-hcR_\infty(m/m_e)/n^2$ plus the Dirac, recoil and QED corrections plus the nuclear-size term (W4.1), so two unknowns, $R_\infty$ and $r_p$, must be fitted to at least two transitions. The CODATA 2022 value is $R_\infty=10\,973\,731.568\,157(12)\ \text{m}^{-1}$, a relative uncertainty of $1.1\times10^{-12}$.

**The proton radius puzzle and its status.** Until 2010, hydrogen spectroscopy and electron–proton scattering gave $r_p\approx0.88$ fm (CODATA 2010: $0.8775(51)$ fm). The muonic hydrogen Lamb shift gave $0.84184(67)$ fm (Pohl et al. 2010), refined to $0.84087(39)$ fm (Antognini et al. 2013): 4 % smaller and a discrepancy of five to seven standard deviations. Explanations proposed ranged from new muon-specific forces to errors in the Rydberg constant. Since then most new measurements in ordinary hydrogen have come out small: $2S$–$4P$ (Beyer et al. 2017, $0.8335(95)$ fm), the Lamb shift (Bezginov et al. 2019, $0.833(10)$ fm), $1S$–$3S$ in Garching (Grinin et al. 2020, $0.848$ fm) and the PRad scattering experiment (Xiong et al. 2019, $0.831(14)$ fm). Two did not: $1S$–$3S$ in Paris (Fleurbaey et al. 2018, $0.877(13)$ fm) and $2S$–$8D$ (Brandt et al. 2022, $0.8584(51)$ fm). CODATA 2022 adopted $r_p=0.84075(64)$ fm, driven by the muonic value. In 2026 two groups reported hydrogen measurements precise enough to decide the matter without muonic input: the Garching group measured the $2S$–$6P$ frequency to 0.7 parts in $10^{12}$, giving $r_p=0.8406(15)$ fm (Maisenbacher et al. 2026), and a group at Colorado State measured $2S$–$nS$ for $n=8,9,10$, giving $r_p=0.8433(31)$ fm (Bullis et al. 2026). Both agree with muonic hydrogen. As of late 2026 the working consensus is that the proton radius is 0.841 fm, that the puzzle most probably arose from underestimated systematic errors in older electronic measurements, and that no new physics is required. The older outliers are not individually explained, and the new electron- and muon-scattering experiments (PRad-II, which took data in 2026, and MUSE) had not published radii at the time of writing.

**The 21 cm line and hydrogen masers.** The line was detected in 1951 and maps neutral hydrogen through the Galaxy; its Doppler shift gave the flat galactic rotation curves that are part of the evidence for dark matter. The active hydrogen maser, oscillating on the same transition, has a fractional frequency stability near $10^{-15}$ over an hour and is the local oscillator at every geodetic VLBI station, so Earth-orientation parameters and the terrestrial reference frame rest on it.

**The caesium second.** Since 1967 the SI second has been defined by fixing the ground-state hyperfine frequency of $^{133}$Cs ($I=\tfrac72$; $F=3\leftrightarrow4$) at $9\,192\,631\,770$ Hz exactly. It is the same contact interaction (7.2), enhanced by the large nuclear charge. Caesium fountain clocks realise it to a few parts in $10^{16}$. Optical clocks are now about a hundred times better (Module 17), and the metrology community's roadmap, as of 2026, aims at redefining the second no earlier than 2030.

**Magnetometers.** Proton-precession and Overhauser magnetometers measure the proton Larmor frequency, 0.042577 Hz/nT (2.1 kHz in a 50 μT field). Optically pumped caesium, potassium and helium magnetometers use electronic Zeeman frequencies some 80 to 660 times higher (3.5 Hz/nT for caesium, 7.0 Hz/nT for potassium, 28 Hz/nT for metastable $^4$He; section 8.1); the absolute scalar magnetometers on the Swarm satellites are optically pumped $^4$He instruments. These are the standard tools of geomagnetic observatories and aeromagnetic surveying; Module 17 treats their quantum limits.

**Rydberg atoms.** With $n\sim50$–$100$ an atom is of order a micrometre across ($\langle r\rangle=0.8$ μm at $n=100$), bound by about a millielectronvolt, with neighbouring levels separated by microwave frequencies (51.1 GHz between the $n=50$ and 51 circular states used in Haroche's cavity-QED experiments). Lifetimes grow as $n^3$, polarisabilities as $n^7$ and the van der Waals interaction between two atoms as $n^{11}$. The last makes one excited atom shift its neighbours out of resonance over several micrometres (Rydberg blockade), the mechanism of two-qubit gates in neutral-atom quantum processors, with reported fidelities of 99.5 % in 2023 (Evered et al.; Module 16). Their large dipole moments also make Rydberg vapours SI-traceable sensors of radio-frequency electric fields.

**Positronium.** The $e^+e^-$ atom has $m=m_e/2$: binding energy 6.80 eV, radius $2a_0$. With no nucleus it is a purely leptonic test of bound-state QED. Its "hyperfine" splitting is not suppressed by a mass ratio and is of fine-structure size, $\tfrac{7}{12}\alpha^2E_h=h\times204.4$ GHz at leading order (measured: 203.39 GHz), of which $\tfrac{3}{12}$ comes from virtual annihilation into a photon. The singlet decays to two photons in 125 ps and the triplet to three in 142 ns. Laser cooling of positronium was first demonstrated in 2024 (Glöggler et al.; Shu et al.), a step towards precision spectroscopy and gravity measurements on a matter–antimatter system.

**Mineral colour and the deep Earth.** Ruby and emerald both owe their colour to $\text{Cr}^{3+}$ ($3d^3$) on an octahedral site. In ruby ($\text{Al}_2\text{O}_3$) $\Delta_o\approx2.2$ eV and the absorption bands leave red; in emerald (beryl) the weaker field, $\Delta_o\approx2.0$ eV, shifts the bands and leaves green. The $\text{Fe}^{2+}$ crystal-field band near 1 μm is how olivine and pyroxene are identified in reflectance spectra of planetary surfaces. In ferropericlase $(\text{Mg,Fe})\text{O}$, compression raises $\Delta_o$ until $\text{Fe}^{2+}$ goes from high spin ($S=2$) to low spin ($S=0$) over roughly 40–70 GPa, mid-lower-mantle pressures (Badro et al. 2003), changing density, elasticity and iron partitioning, with consequences for interpreting seismic velocities there.

**Landau levels.** Beyond the quantum Hall resistance standard ($h/e^2=25\,812.807\ \Omega$, exact in the SI since 2019), the cyclotron frequency in a Penning trap is how atomic masses are compared to parts in $10^{11}$, and oscillations of magnetisation periodic in $1/B$ as Landau levels cross the Fermi energy (de Haas–van Alphen effect) are the classic probe of Fermi surfaces.

## Computational lab

Run each script from the repository root, for example `.venv/bin/python modules/06-central-potentials-hydrogen/code/01_radial_solver.py`. Each asserts its results against analytic values.

**`01_radial_solver.py`** discretises (1.3) on a uniform grid, which makes the Hamiltonian a symmetric tridiagonal matrix, and removes the leading $O(h^2)$ error by Richardson extrapolation. It reproduces the hydrogen energies to $10^{-9}E_h$, the expectation values (4.8)–(4.11), the zeros of $j_\ell$ for the spherical well, the oscillator ladder (3.2), and the deuteron of Worked example 1. Look at how slowly $\langle1/r^2\rangle$ converges for s-states: the integrand $\lvert u\rvert^2/r^2$ tends to the nonzero value $\lvert R(0)\rvert^2$ at the origin, the grid sum omits the half-weight end point there, and the error is $O(h)$ (0.5 % for $1s$ at $h=0.005\,a_0$) instead of $O(h^2)$. The script also recomputes the deuteron's outside probability from the numerical eigenfunction. *Try:* replace the Coulomb potential by a screened one, $-e^{-r/\lambda}/r$, and watch the $\ell$-degeneracy lift and the number of bound states become finite.

![Effective potential, levels and radial densities of hydrogen](figures/hydrogen_radial.png)

![Mode diagram of a homogeneous sphere: quantum well and toroidal elastic modes](figures/sphere_modes.png)

The second figure is the quantum well's version of a seismologist's $\omega$–$\ell$ diagram. Both families lie above the line $z=\ell+\tfrac12$, where the turning point reaches the surface; the elastic fundamental branch hugs it, lying above it by an amount that grows only as $\ell^{1/3}$. At large $\ell$ these are whispering-gallery modes, SH waves trapped against the free surface by its curvature. They are the homogeneous sphere's counterpart of Love waves, with one difference a seismologist should keep in mind: a homogeneous flat half-space supports no Love wave at all, so here the trapping is purely geometric.

**`02_fine_and_hyperfine_structure.py`** evaluates the three fine-structure terms from numerically integrated radial functions, checks their sum against (6.6) and (6.7), and compares with measured hydrogen intervals: the $2P$ fine-structure interval, $1S$–$2S$, the H–D isotope shift, and the 21 cm line. It also produces the numbers of Worked example 4. The $1S$–$2S$ comparison is instructive: Bohr with infinite nuclear mass is off by $5\times10^{-4}$, the reduced mass brings that to $9\times10^{-6}$, Dirac to $3\times10^{-6}$, and the 7.1 GHz that remains is the difference of the $1S$ and $2S$ Lamb shifts.

![Fine structure of the n = 2 and n = 3 levels](figures/fine_structure_levels.png)

**`03_stark_zeeman_manifolds.py`** builds $\hat H_{\rm fs}+\hat H_Z+\hat H_S$ in the uncoupled basis of the $n=2$ and $n=3$ shells and diagonalises it. It checks the Landé factors, the Paschen–Back limit, an analytic $2\times2$ intermediate-field block, the Stark pattern (8.6) for $n=2,3,4$, the two-level Lamb-shift formula, and the Runge–Lenz identities (5.3)–(5.5). *Try:* add the hyperfine interaction to the $1S$ level and reproduce the Breit–Rabi diagram (Problem 12).

![Zeeman effect in n = 2 from weak field to Paschen–Back](figures/zeeman_n2.png)

![Stark effect: n = 2 with fine structure and Lamb shift; n = 3 degenerate shell](figures/stark_n2_n3.png)

In the Zeeman figure the eight $n=2$ states start as two groups ($j=\tfrac12$ and $\tfrac32$) and regroup by $m_\ell+2m_s$ above about 1 T. In the Stark figure the left panel starts quadratically because of the Lamb shift.

**`04_landau_levels.py`** treats a GaAs conduction electron at 5 T four ways: the Landau-gauge oscillator (9.7); a lattice on a torus, where each level holds exactly $N_\phi$ states; a lattice with hard walls in two gauges, whose Hamiltonians differ but whose spectra agree to $10^{-13}$; and an Aharonov–Bohm ring (9.10).

![Landau levels on a torus, edge states with hard walls, and the Aharonov–Bohm ring](figures/landau_levels.png)

In the middle panel the states between the plateaus live within about a magnetic length of the walls: the confining potential bends the Landau levels upward at the boundary. These edge states carry the current in the quantum Hall effect. *Try:* increase the flux per plaquette towards $\tfrac13$ and watch the Landau levels broaden into the bands of the Hofstadter butterfly.

## Common pitfalls

- **Treating $u(0)=0$ as optional for s-states.** $R\sim1/r$ is square-integrable but is not an eigenfunction; see section 1.2.
- **Using $-i\hbar\,\partial_r$ as "the radial momentum".** It is not Hermitian on $0<r<\infty$ with the measure $r^2dr$, and even the symmetrised $-i\hbar(\partial_r+1/r)$ has no self-adjoint extension. Work with $\hat{\mathbf p}^2$ and (1.2).
- **Confusing the three "n"s.** The principal quantum number is $n=n_r+\ell+1$; nuclear and cluster physics label by $n_r+1$; the Landau index is unrelated.
- **Forgetting the reduced mass.** It shifts every hydrogen line by 0.054 %, enters hyperfine structure cubed, and is the entire reason muonic hydrogen and positronium differ from hydrogen.
- **Thinking $\hat{\mathbf p}^4$ is harmless for s-states.** $\hat{\mathbf p}^4$ is not Hermitian on $\ell=0$ hydrogen functions because of boundary terms at the origin. The route used in (6.2), $\langle\hat{\mathbf p}^2\psi\vert\hat{\mathbf p}^2\psi\rangle$, is the correct one.
- **Applying the weak-field Landé formula at the wrong scale.** The relevant comparison is with the splitting being resolved: 0.78 T for $n=2$ fine structure, but 0.05 T for ground-state hyperfine structure.
- **Expecting a linear Stark effect in general.** It needs degenerate states of opposite parity. Polar molecules appear to have one only because their opposite-parity levels are very closely spaced.
- **Identifying $\hat{\mathbf p}$ with $m\hat{\mathbf v}$ in a magnetic field.** $\hat{\mathbf p}$ is gauge dependent. Currents, kinetic energies and forces involve $\hat{\mathbf p}-q\mathbf A$. In particular $k_y$ in (9.7) is a position label, not a velocity.
- **Reading the Aharonov–Bohm effect as action at a distance by $\mathbf B$,** or as proof that $\mathbf A$ is "real" in a particular gauge. Only the flux, a gauge-invariant holonomy, is observable.
- **Taking orbital filling rules literally.** The $n+\ell$ ordering has some twenty exceptions (Cr, Cu, ...), and configurations are only approximate labels for correlated states.

## Summary

| Equation | Meaning |
|---|---|
| $-\frac{\hbar^2}{2m}u''+\bigl[V+\frac{\hbar^2\ell(\ell+1)}{2mr^2}\bigr]u=Eu$, $u(0)=0$ | Radial equation; one 1D problem per $\ell$ (1.3) |
| $E=\hbar^2z_{n_r\ell}^2/2ma^2$, $j_\ell(z)=0$ | Spherical well; same functions as a homogeneous sphere's modes (2.2) |
| $E=\hbar\omega(2n_r+\ell+\tfrac32)$ | Isotropic oscillator; SU(3) degeneracy (3.2) |
| $E_n=-Z^2E_h/2n^2$, $E_h=\alpha^2mc^2$ | Bohr levels, $n^2$-fold degenerate (4.4) |
| $\hat{\mathbf A}=\tfrac12(\hat{\mathbf p}\times\hat{\mathbf L}-\hat{\mathbf L}\times\hat{\mathbf p})-m\gamma\hat{\mathbf r}/r$ | Runge–Lenz vector; with $\hat{\mathbf L}$ generates SO(4) (5.2) |
| $E_{\rm fs}=-\frac{Z^4\alpha^2E_h}{2n^3}\bigl[\frac{1}{j+1/2}-\frac{3}{4n}\bigr]$ | Fine structure: kinetic + spin–orbit + Darwin (6.6) |
| $\Delta E_{\rm hf}=\frac43g_p\frac{m_e}{m_p}\frac{\alpha^2E_h}{n^3}$ | Hyperfine splitting of $nS$ for $g_s=2$ and infinite proton mass; 21 cm line (7.3) |
| $E_Z=g_J\mu_BB\,m_j$ | Weak-field Zeeman effect (8.2) |
| $E_S=\tfrac32nk\,ea\mathcal E/Z$ | Linear Stark effect in a degenerate shell (8.6) |
| $\hat H=(\hat{\mathbf p}-q\mathbf A)^2/2m+q\varphi$ | Minimal coupling (9.1) |
| $\mathbf A\to\mathbf A+\nabla\chi$, $\psi\to e^{iq\chi/\hbar}\psi$ | Gauge transformation (9.3) |
| $E_n=\hbar\omega_c(n+\tfrac12)$, $N_\phi=\Phi/\Phi_0$ | Landau levels; one state per flux quantum (9.6), (9.8) |
| $\Delta\phi_{AB}=q\Phi/\hbar$ | Aharonov–Bohm phase (9.9) |
| $\Delta E_{nS}=\frac{2Z^4}{3n^3}E_h(r_p/a)^2$ | Finite nuclear size shift (W4.1) |

## Further reading

**Textbooks**

- D. J. Griffiths and D. F. Schroeter, *Introduction to Quantum Mechanics*, 3rd ed. (Cambridge, 2018): chapter 4 (three dimensions, hydrogen) and chapter 7 (fine structure, Zeeman effect, hyperfine splitting).
- J. J. Sakurai and J. Napolitano, *Modern Quantum Mechanics*, 3rd ed. (Cambridge, 2020): section 2.7 (potentials and gauge transformations), 3.7 (central potentials), 4.1 (SO(4) symmetry of the Coulomb problem), 5.3 (hydrogen-like atoms).
- L. D. Landau and E. M. Lifshitz, *Quantum Mechanics: Non-Relativistic Theory*, 3rd ed. (Pergamon, 1977): chapters V (central field, including the Coulomb problem in parabolic coordinates), X (the atom, including the Stark effect in hydrogen) and XV (motion in a magnetic field).
- H. A. Bethe and E. E. Salpeter, *Quantum Mechanics of One- and Two-Electron Atoms* (Springer, 1957): the standard reference for everything in sections 4–8.
- C. J. Foot, *Atomic Physics* (Oxford, 2005): chapters 2 (hydrogen), 4–5 (alkalis, LS coupling), 6 (hyperfine structure and isotope shift).
- T. F. Gallagher, *Rydberg Atoms* (Cambridge, 1994).
- R. G. Burns, *Mineralogical Applications of Crystal Field Theory*, 2nd ed. (Cambridge, 1993).

**Papers**

- W. Pauli, Z. Phys. **36**, 336 (1926): the hydrogen spectrum from the Runge–Lenz vector. V. Fock, Z. Phys. **98**, 145 (1935): the SO(4) symmetry in momentum space.
- W. E. Lamb and R. C. Retherford, Phys. Rev. **72**, 241 (1947).
- Y. Aharonov and D. Bohm, Phys. Rev. **115**, 485 (1959). A. Tonomura et al., Phys. Rev. Lett. **56**, 792 (1986).
- C. G. Parthey et al., Phys. Rev. Lett. **107**, 203001 (2011): the $1S$–$2S$ frequency.
- R. Pohl et al., Nature **466**, 213 (2010); A. Antognini et al., Science **339**, 417 (2013): muonic hydrogen.
- A. Beyer et al., Science **358**, 79 (2017); H. Fleurbaey et al., Phys. Rev. Lett. **120**, 183001 (2018); N. Bezginov et al., Science **365**, 1007 (2019); W. Xiong et al., Nature **575**, 147 (2019); A. Grinin et al., Science **370**, 1061 (2020); A. D. Brandt et al., Phys. Rev. Lett. **128**, 023001 (2022), arXiv:2111.08554.
- L. Maisenbacher et al., "Sub-part-per-trillion test of the Standard Model with atomic hydrogen", Nature (2026), arXiv:2602.14980. R. G. Bullis et al., Phys. Rev. Lett. **136**, 123001 (2026), arXiv:2604.26401.
- P. J. Mohr, D. B. Newell, B. N. Taylor and E. Tiesinga, "CODATA recommended values of the fundamental physical constants: 2022", Rev. Mod. Phys. **97**, 025002 (2025), arXiv:2409.03787.
- S. G. Karshenboim, Phys. Rep. **422**, 1 (2005): review of precision physics of simple atoms.
- X. Fan, T. G. Myers, B. A. D. Sukra and G. Gabrielse, Phys. Rev. Lett. **130**, 071801 (2023): electron magnetic moment.
- W. D. Knight et al., Phys. Rev. Lett. **52**, 2141 (1984): shell structure in sodium clusters.
- S. J. Evered et al., Nature **622**, 268 (2023): Rydberg-blockade gates. L. T. Glöggler et al., Phys. Rev. Lett. **132**, 083402 (2024) and K. Shu et al., Nature **633**, 793 (2024): laser cooling of positronium.
- J. Badro et al., Science **300**, 789 (2003): spin transition of iron in ferropericlase.
