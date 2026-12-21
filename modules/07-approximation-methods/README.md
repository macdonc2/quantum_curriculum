# Module 07: Approximation methods

## Overview

Almost no Hamiltonian of physical interest can be diagonalised in closed form. Hydrogen and the harmonic oscillator are the exceptions; helium, every molecule, every solid and every interacting field theory are the rule. This module develops the four approximation schemes on which the rest of quantum physics runs, and is honest about where each one stops working.

**Perturbation theory** expands about a solvable problem in powers of a small parameter. **The variational method** turns the eigenvalue problem into a minimisation and gives rigorous upper bounds. **The WKB approximation** expands in powers of $\hbar$ about classical mechanics, and is ray theory under another name. **The Born–Oppenheimer approximation** separates fast electrons from slow nuclei and is the reason the words "molecular structure" and "crystal structure" mean anything. The final theory section explains a fact that is usually left out of first courses and is essential for field theory: perturbation series in quantum mechanics generically *diverge*, for a physical reason, and are nevertheless useful.

You already own most of this module. Degenerate perturbation theory is the theory of normal-mode splitting, the variational principle is Rayleigh's principle, the Hellmann–Feynman theorem is the statement that the Fréchet kernel of an eigenfrequency is the mode's energy density, and WKB is the eikonal and transport equations with caustic phase shifts. The module makes each identification precise and says where it fails.

**Prerequisites.** [Module 03](../03-one-dimensional-systems/README.md) (bound states, tunnelling), [Module 04](../04-harmonic-oscillator/README.md) (ladder operators), [Module 05](../05-angular-momentum-and-spin/README.md) (angular momentum, spherical harmonics), [Module 06](../06-central-potentials-hydrogen/README.md) (hydrogen, atomic units).

**Learning objectives.** After this module you will be able to

- derive and apply non-degenerate perturbation theory through second order in the energy and first order in the state, and judge when it is valid;
- set up and diagonalise the splitting matrix of a degenerate level, use symmetry to find the good zeroth-order states, and construct the second-order effective Hamiltonian;
- translate between quantum degenerate perturbation theory and the splitting of the Earth's normal-mode multiplets;
- use the Hellmann–Feynman theorem to obtain expectation values, forces and sensitivity kernels;
- bound ground-state energies variationally, set up a Rayleigh–Ritz generalised eigenproblem and interpret its convergence;
- derive the WKB wavefunction, the connection formulas, the Bohr–Sommerfeld rule and the tunnelling exponent, and map each onto ray theory;
- state the Born–Oppenheimer approximation, estimate the electronic, vibrational and rotational energy scales, and say when it breaks down;
- explain why perturbation series diverge, truncate an asymptotic series optimally, and outline Borel summation.

## Bridge from wave physics

The correspondences below are exact unless a qualification is given.

| Quantum mechanics | Geophysics | Where the map fails |
|---|---|---|
| First-order energy shift $\langle n\vert\hat V\vert n\rangle$ | Fréchet (sensitivity) kernel of an eigenfrequency; first Born approximation | Seismic eigenvalue is $\omega^2$, and density perturbations also change the inner product |
| Degenerate level split by $\hat V$; secular matrix | Multiplet ${}_nS_\ell$ split by rotation, ellipticity, lateral heterogeneity; splitting matrix | Anelasticity makes the seismic operator non-Hermitian |
| Zeeman effect, shift $\propto m$ | Coriolis splitting, shift $\propto m$ | None at first order: both are $\boldsymbol\Omega\cdot$(angular momentum) |
| Variational principle, Rayleigh–Ritz | Rayleigh's principle, Rayleigh–Ritz | None |
| WKB phase $S_0/\hbar$; eikonal $\lvert\nabla S_0\rvert^2 = p^2$ | $\omega T$; eikonal $\lvert\nabla T\rvert^2 = c^{-2}$ | The quantum "medium" is dispersive: $p$ depends on $E$ |
| Amplitude $\propto p^{-1/2}$; transport equation | Geometrical spreading | None |
| Classical turning point | Ray turning point, caustic | None; Airy function in both |
| Phase $\pi/2$ lost at each turning point (Maslov index) | Phase shift $\pi/2$ at each caustic (KMAH index) | None |
| Bohr–Sommerfeld quantisation | Constructive interference of multiply reflected rays; $\omega\tau(p_{\rm ray}) = 2\pi(n+\tfrac14)$ | None |
| Langer substitution $\ell(\ell+1)\to(\ell+\tfrac12)^2$ | Jeans relation $\omega p_{\rm ray} = \ell+\tfrac12$, with $p_{\rm ray}$ the ray parameter | None |
| Tunnelling | Evanescent coupling through a thin high-velocity layer | None for monochromatic waves |
| Born–Oppenheimer | Adiabatic (local-mode) theory in a slowly varying waveguide | Small parameter is a mass ratio, not a length ratio |

Two structural differences should be kept in mind throughout. First, the Schrödinger equation is first order in time, so its eigenvalue is $E = \hbar\omega$ and perturbations shift $\omega$ directly; the elastic equation of motion is second order, its eigenvalue is $\omega^2$, and $\delta(\omega^2) = 2\omega\,\delta\omega$. Second, in the seismic eikonal equation the slowness $1/c(\mathbf x)$ is a property of the medium, the same at all frequencies. In the quantum eikonal equation the local wavenumber $p(\mathbf x)/\hbar = \sqrt{2m(E-V(\mathbf x))}/\hbar$ depends on the energy, so every energy has its own set of rays. The rays are the trajectories of classical mechanics.

Almost nothing in the *methods* of this module is intrinsically "quantum": what is new is the interpretation of $\lvert\psi\rvert^2$ and the appearance of $\hbar$ as the small parameter. The mathematics is that of linear self-adjoint eigenvalue problems, which is why it transfers so completely. One caution applies to the applications. For helium, for molecules and for the van der Waals force the wavefunction is a field on the configuration space of all the particles (six dimensions for two electrons), not a wave in physical space, and electron correlation, the subject of Worked Examples 1 and 3, has no counterpart in single-wave physics.

## 1. Non-degenerate perturbation theory

### 1.1 Setting up the expansion

Split the Hamiltonian into a part whose spectrum is known and a remainder,

$$
\hat H = \hat H_0 + \lambda \hat V, \qquad \hat H_0\,\lvert n^{(0)}\rangle = E_n^{(0)}\,\lvert n^{(0)}\rangle .
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\hat H_0$ | unperturbed Hamiltonian, exactly solvable | J |
| $\hat V$ | perturbation | J |
| $\lambda$ | bookkeeping parameter counting powers of $\hat V$; set to 1 at the end | dimensionless |
| $\lvert n^{(0)}\rangle$, $E_n^{(0)}$ | orthonormal eigenstates and eigenvalues of $\hat H_0$ | dimensionless, J |

Assume for now that the level $E_n^{(0)}$ is non-degenerate. Seek the eigenstate of $\hat H$ that reduces to $\lvert n^{(0)}\rangle$ as $\lambda\to0$ as a power series,

$$
E_n = E_n^{(0)} + \lambda E_n^{(1)} + \lambda^2 E_n^{(2)} + \dots, \qquad
\lvert n\rangle = \lvert n^{(0)}\rangle + \lambda \lvert n^{(1)}\rangle + \lambda^2\lvert n^{(2)}\rangle + \dots
$$

**Symbols**

- $E_n^{(k)}$: $k$-th order correction to the energy (J).
- $\lvert n^{(k)}\rangle$: $k$-th order correction to the state. We impose *intermediate normalisation* $\langle n^{(0)}\vert n\rangle = 1$, that is $\langle n^{(0)}\vert n^{(k)}\rangle = 0$ for $k\ge1$; the state is normalised to unity at the end.

Substituting into $\hat H\lvert n\rangle = E_n\lvert n\rangle$ and collecting powers of $\lambda$ gives a hierarchy of inhomogeneous equations with the same operator on the left:

$$
\begin{aligned}
\lambda^1:&\quad (\hat H_0 - E_n^{(0)})\,\lvert n^{(1)}\rangle = (E_n^{(1)} - \hat V)\,\lvert n^{(0)}\rangle, \\
\lambda^2:&\quad (\hat H_0 - E_n^{(0)})\,\lvert n^{(2)}\rangle = (E_n^{(1)} - \hat V)\,\lvert n^{(1)}\rangle + E_n^{(2)}\,\lvert n^{(0)}\rangle .
\end{aligned}
\tag{1.1}
$$

The operator $\hat H_0 - E_n^{(0)}$ is singular: it annihilates $\lvert n^{(0)}\rangle$. By the Fredholm alternative each equation is solvable only if its right-hand side is orthogonal to $\lvert n^{(0)}\rangle$. These solvability conditions *are* the energy corrections. It is the same mechanism that removes secular terms in any multiple-scale expansion.

### 1.2 First and second order

Project the first line of (1.1) onto $\langle n^{(0)}\rvert$. The left side vanishes because $\hat H_0$ is Hermitian, leaving

$$
E_n^{(1)} = \langle n^{(0)}\vert \hat V\vert n^{(0)}\rangle .
\tag{1.2}
$$

The first-order shift is the expectation value of the perturbation in the unperturbed state. Project the same equation onto $\langle k^{(0)}\rvert$ with $k\neq n$ to get the components of the first-order state:

$$
\lvert n^{(1)}\rangle = \sum_{k\neq n} \frac{V_{kn}}{E_n^{(0)} - E_k^{(0)}}\,\lvert k^{(0)}\rangle,
\qquad V_{kn} \equiv \langle k^{(0)}\vert\hat V\vert n^{(0)}\rangle .
\tag{1.3}
$$

**Symbols**

- $V_{kn}$: matrix element of the perturbation between unperturbed states (J). The sum runs over all other eigenstates of $\hat H_0$, including an integral over any continuum.

Project the second line of (1.1) onto $\langle n^{(0)}\rvert$ and use intermediate normalisation:

$$
E_n^{(2)} = \langle n^{(0)}\vert\hat V\vert n^{(1)}\rangle = \sum_{k\neq n}\frac{\lvert V_{kn}\rvert^2}{E_n^{(0)} - E_k^{(0)}} .
\tag{1.4}
$$

Continuing one more order gives $E_n^{(3)} = \langle n^{(1)}\vert(\hat V - E_n^{(1)})\vert n^{(1)}\rangle$: the first-order state fixes the energy through third order. In general the state through order $k$ determines the energy through order $2k+1$ (Wigner's $2k+1$ rule), a consequence of the variational principle of Section 4.

Four remarks carry most of the physics.

1. **Level repulsion.** In (1.4) a state $k$ lying above $n$ pushes $E_n$ down, and one lying below pushes it up. For the ground state every denominator is negative, so $E_0^{(2)}\le 0$ always.
2. **Validity.** The expansion parameter is not $\lambda$ but the set of ratios $\lvert V_{kn}\rvert/\lvert E_n^{(0)} - E_k^{(0)}\rvert$. A weak perturbation acting on closely spaced levels is not weak; that case is Section 2.
3. **Dimensions and limits.** $E^{(1)}$ is linear and $E^{(2)}$ quadratic in $\hat V$, both with units of energy. If $\hat V = c\,\mathbb 1$ then $E^{(1)} = c$ and all higher corrections vanish, as they must.
4. **Avoiding the sum.** The sum in (1.4) is often infinite and includes a continuum. Two ways round it: solve the inhomogeneous differential equation (1.1) for $\lvert n^{(1)}\rangle$ directly (the Dalgarno–Lewis method, Worked Example 2), or bound the sum by replacing every denominator by a constant and using completeness (the closure, or Unsöld, approximation, Worked Examples 2 and 3).

Equation (1.2) is the quantum form of a statement you use routinely. If a mode with eigenfunction $\mathbf s$ has its medium perturbed, its frequency shift is the perturbation weighted by the unperturbed mode's energy density; no knowledge of how the eigenfunction changes is needed at first order. Equation (1.3), in which the perturbed mode acquires admixtures of every other mode weighted by inverse frequency separation, is mode coupling.

## 2. Degenerate perturbation theory

### 2.1 The problem and its exact reformulation

Suppose $E_n^{(0)}$ is $g$-fold degenerate, with eigenstates $\lvert n^{(0)},a\rangle$, $a=1,\dots,g$, spanning a subspace $\mathcal D$. Formula (1.3) then has vanishing denominators between members of $\mathcal D$. The difficulty is real: any orthonormal basis of $\mathcal D$ is an equally good set of eigenstates of $\hat H_0$, but an arbitrarily small $\hat V$ selects particular combinations, and unless we start from those the perturbed states are not close to the unperturbed ones.

The cleanest treatment handles $\mathcal D$ exactly and everything else perturbatively. Let

$$
\hat P = \sum_{a=1}^{g}\lvert n^{(0)},a\rangle\langle n^{(0)},a\rvert, \qquad \hat Q = \mathbb 1 - \hat P .
$$

**Symbols**

- $\hat P$: projector onto the degenerate subspace $\mathcal D$ of dimension $g$ (dimensionless).
- $\hat Q$: projector onto its orthogonal complement.

Apply $\hat P$ and $\hat Q$ to $(\hat H_0+\hat V)\lvert\psi\rangle = E\lvert\psi\rangle$, using $\hat P\hat H_0\hat Q = 0$:

$$
\begin{aligned}
(E_n^{(0)} + \hat P\hat V\hat P)\,\hat P\lvert\psi\rangle + \hat P\hat V\hat Q\;\hat Q\lvert\psi\rangle &= E\,\hat P\lvert\psi\rangle,\\
\hat Q\hat V\hat P\;\hat P\lvert\psi\rangle + \hat Q\hat H\hat Q\;\hat Q\lvert\psi\rangle &= E\,\hat Q\lvert\psi\rangle .
\end{aligned}
$$

Solve the second line for $\hat Q\lvert\psi\rangle$ and substitute in the first. The result is an eigenvalue problem that lives entirely in $\mathcal D$:

$$
\hat H_{\rm eff}(E)\,\hat P\lvert\psi\rangle = E\,\hat P\lvert\psi\rangle,
\qquad
\hat H_{\rm eff}(E) = E_n^{(0)}\hat P + \hat P\hat V\hat P + \hat P\hat V\hat Q\,\frac{1}{E - \hat Q\hat H\hat Q}\,\hat Q\hat V\hat P .
\tag{2.1}
$$

**Symbols**

- $\lvert\psi\rangle$, $E$: an exact eigenstate of $\hat H = \hat H_0+\hat V$ and its exact energy (J).
- $\hat H_{\rm eff}(E)$: energy-dependent effective Hamiltonian acting on $\mathcal D$ (J). The inverse is taken within the $\hat Q$ subspace.

Equation (2.1) is exact (it is the Feshbach, or Löwdin, partitioning). Perturbation theory consists of expanding the last term.

### 2.2 First order: the secular (splitting) matrix

To first order in $\hat V$ the last term of (2.1) is dropped. The energy shifts are the eigenvalues of the $g\times g$ Hermitian matrix of the perturbation restricted to $\mathcal D$:

$$
\sum_{b=1}^{g} W_{ab}\,c_b = E^{(1)} c_a, \qquad W_{ab} = \langle n^{(0)},a\vert\hat V\vert n^{(0)},b\rangle .
\tag{2.2}
$$

**Symbols**

- $W_{ab}$: secular matrix; in seismology, the splitting matrix (J).
- $c_a$: components in $\mathcal D$ of the correct zeroth-order state $\sum_a c_a\lvert n^{(0)},a\rangle$ (dimensionless).

The $g$ eigenvalues $E^{(1)}_\alpha$ are the first-order shifts, and the eigenvectors are the "good" zeroth-order states, the ones into which the exact states pass continuously as $\hat V\to0$. Three consequences:

- **Diagonal sum rule.** $\sum_\alpha E^{(1)}_\alpha = \operatorname{Tr}W$. The centroid of the multiplet moves by the average of the diagonal elements whatever the off-diagonal ones are.
- **Symmetry does the diagonalisation.** If an operator $\hat A$ commutes with both $\hat H_0$ and $\hat V$ and has distinct eigenvalues within $\mathcal D$, then $W$ is already diagonal in the eigenbasis of $\hat A$. For a perturbation symmetric about the $z$ axis, $\hat A = \hat L_z$ and $m$ remains a good quantum number.
- **Selection rules.** Matrix elements of a perturbation $\propto Y_s^t$ between states of angular degree $\ell$ vanish unless $s$ is even, $0\le s\le 2\ell$ and $t = m-m'$ (parity and the triangle rule; [Module 05](../05-angular-momentum-and-spin/README.md), [Module 10](../10-symmetries/README.md)).

**Quantum example: linear Stark effect of hydrogen $n=2$.** Neglecting spin, the level is four-fold degenerate ($2s$, $2p_{m=0,\pm1}$). A uniform field $\mathcal E$ along $z$ gives $\hat V = e\mathcal E\hat z$, which commutes with $\hat L_z$ and is odd under parity, so the only non-zero elements of $W$ connect $2s$ and $2p_0$: $\langle 2s\vert\hat z\vert 2p_0\rangle = -3a_0$. The $2\times2$ block has eigenvalues $\pm3e\mathcal Ea_0$ with eigenvectors $(\lvert2s\rangle\mp\lvert2p_0\rangle)/\sqrt2$; the $m=\pm1$ states are unshifted at this order. The good states carry a permanent dipole moment $3ea_0$, possible only because hydrogen's $\ell$-degeneracy lets states of opposite parity mix at no cost. A non-degenerate state of definite parity has no linear Stark effect (Worked Example 2).

### 2.3 Second order

If $W$ leaves some degeneracy unresolved, or more accuracy is needed, keep the last term of (2.1) to second order. Replacing $E\to E_n^{(0)}$ and $\hat Q\hat H\hat Q\to\hat Q\hat H_0\hat Q$ in the resolvent changes the result only at third order, so

$$
\hat H_{\rm eff} = E_n^{(0)}\hat P + \hat P\hat V\hat P + \sum_{k\notin\mathcal D}\frac{\hat P\hat V\lvert k^{(0)}\rangle\langle k^{(0)}\rvert\hat V\hat P}{E_n^{(0)} - E_k^{(0)}} + O(\hat V^3) .
\tag{2.3}
$$

Its eigenvalues are the energies correct through second order. When $g=1$, (2.3) reduces to (1.2) plus (1.4). Script 04 verifies that the errors of (2.2) and (2.3) scale as the second and third power of the perturbation strength.

When levels are close but not exactly degenerate, put all of them in $\mathcal D$ and diagonalise $\hat P(\hat H_0+\hat V)\hat P$ exactly (quasi-degenerate perturbation theory). The two-level case is worth remembering:

$$
E_\pm = \tfrac12(E_a+E_b) \pm \sqrt{\tfrac14(E_a-E_b)^2 + \lvert V_{ab}\rvert^2} .
\tag{2.4}
$$

**Symbols**

- $E_a$, $E_b$: energies of the two close levels including their diagonal shifts $V_{aa}$, $V_{bb}$ (J).
- $V_{ab}$: coupling between them (J).

For $\lvert V_{ab}\rvert\ll\lvert E_a-E_b\rvert$, expanding the root recovers (1.4); for $E_a=E_b$ it gives the degenerate result $\pm\lvert V_{ab}\rvert$. Levels that would cross as a parameter varies instead repel (an avoided crossing), with minimum gap $2\lvert V_{ab}\rvert$. Seismologists meet this as the coupling of near-degenerate multiplets and as the osculation of surface-wave dispersion branches.

### 2.4 The Earth's normal-mode multiplets are this problem

For a spherically symmetric, non-rotating, elastic, isotropic (SNREI) Earth, each mode ${}_nS_\ell$ or ${}_nT_\ell$ is $(2\ell+1)$-fold degenerate in the azimuthal order $m$. The cause is the same as for the $m$-degeneracy of any central-potential level: the operator commutes with rotations, so each eigenspace carries an irreducible representation of SO(3). (Hydrogen's additional degeneracy in $\ell$ has no seismic counterpart.) Rotation, ellipticity and lateral heterogeneity are small perturbations that break the symmetry and split each multiplet into $2\ell+1$ *singlets*.

Write the displacement as $\mathbf s(\mathbf x)e^{-i\omega t}$. In the frame rotating with the Earth,

$$
-\omega^2\rho\,\mathbf s - 2i\omega\rho\,\boldsymbol\Omega\times\mathbf s + \mathcal H\mathbf s = 0 .
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\mathbf s(\mathbf x)$ | displacement eigenfunction | m |
| $\rho(\mathbf x)$ | density | $\text{kg m}^{-3}$ |
| $\mathcal H$ | elastic-gravitational operator, self-adjoint for an elastic Earth | $\text{N m}^{-3}$ per m of displacement |
| $\boldsymbol\Omega = \Omega\hat{\mathbf z}$ | Earth's angular velocity, $\Omega = 7.292\times10^{-5}$ | rad/s |

The unperturbed problem $\mathcal H_0\mathbf s = \omega_0^2\rho_0\mathbf s$ is a generalised Hermitian eigenproblem with inner product $\langle\mathbf s\vert\mathbf s'\rangle_\rho = \int\rho_0\,\mathbf s^*\cdot\mathbf s'\,dV$. Perturb $\mathcal H_0\to\mathcal H_0+\delta\mathcal H$, $\rho_0\to\rho_0+\delta\rho$, add the Coriolis term, write $\mathbf s = \sum_m c_m\mathbf s_m$ within one multiplet (singlets normalised to $\langle\mathbf s_m\vert\mathbf s_{m'}\rangle_\rho = \delta_{mm'}$), set $\omega = \omega_0+\delta\omega$ and project onto $\mathbf s_m$. To first order

$$
\sum_{m'} H_{mm'}\,c_{m'} = \delta\omega\,c_m,
\qquad
H_{mm'} = \frac{1}{2\omega_0}\int \mathbf s_m^*\cdot\big(\delta\mathcal H - \omega_0^2\,\delta\rho\big)\mathbf s_{m'}\,dV \;-\; \Omega\int\rho_0\,\mathbf s_m^*\cdot\big(i\hat{\mathbf z}\times\mathbf s_{m'}\big)\,dV .
\tag{2.5}
$$

**Symbols**

- $H_{mm'}$: splitting matrix of the multiplet, a $(2\ell+1)\times(2\ell+1)$ Hermitian matrix (rad/s).
- $\omega_0$: degenerate angular eigenfrequency of the multiplet in the spherical reference model with operator $\mathcal H_0$ and density $\rho_0(r)$ (rad/s).
- $\delta\omega$: shift of a singlet's angular frequency from $\omega_0$ (rad/s).
- $\delta\mathcal H$, $\delta\rho$: aspherical perturbations of the elastic-gravitational operator (same units as $\mathcal H$) and of the density ($\text{kg m}^{-3}$).
- $\mathbf s_m$: the $2\ell+1$ degenerate eigenfunctions of the reference model, normalised so that $\int\rho_0\,\mathbf s_m^*\cdot\mathbf s_{m'}\,dV = \delta_{mm'}$ (units $\text{kg}^{-1/2}$); $c_m$: expansion coefficients of the perturbed singlet (dimensionless).
- $dV$: volume element; integrals run over the whole Earth ($\text{m}^3$).

This is (2.2) with two cosmetic changes: the factor $1/2\omega_0$, because the eigenvalue is $\omega^2$, and the $-\omega_0^2\delta\rho$ term, because a density perturbation changes the inner product as well as the operator.

**Rotation is a Zeeman effect.** The operator $\mathbf s\mapsto i\hat{\mathbf z}\times\mathbf s$ is $\hat S_z$, the $z$ component (in units of $\hbar$) of the spin-1 angular momentum carried by the vector index of a field, with matrices $(\hat S_k)_{ij} = -i\epsilon_{kij}$ ([Module 05](../05-angular-momentum-and-spin/README.md)). The Coriolis term in (2.5) is therefore $-\Omega\langle\hat S_z\rangle_\rho$. It commutes with rotations about $\hat{\mathbf z}$, so it is diagonal in $m$, and by the Wigner–Eckart theorem ([Module 10](../10-symmetries/README.md)) its diagonal elements are proportional to $m$:

$$
\omega_m = \omega_0 - m\,\beta\,\Omega, \qquad m = -\ell,\dots,\ell .
\tag{2.6}
$$

**Symbols**

- $\omega_m$: angular frequency of the singlet of azimuthal order $m$, in the frame rotating with the Earth (rad/s).
- $\beta$: Coriolis splitting parameter of the multiplet, $\beta = \langle\hat S_z\rangle_\rho/m$ (dimensionless). For toroidal modes $\beta = 1/[\ell(\ell+1)]$ exactly; for spheroidal modes it depends on the radial eigenfunctions.
- $m$: azimuthal order for the dependence $e^{i(m\phi-\omega t)}$ used in this curriculum, so $m>0$ is a pattern travelling eastward. With the $e^{+i\omega t}$ convention common in seismology the sign of $m$ is reversed. Independently of convention, westward-travelling singlets have the higher frequency in the Earth-fixed frame.

Compare the Zeeman effect: $\hat V = -\gamma\mathbf B\cdot\hat{\mathbf J}$ gives equally spaced levels $-\gamma\hbar Bm$. The correspondence is Larmor's theorem. The Coriolis force $2m\mathbf v\times\boldsymbol\Omega$ and the magnetic force $q\mathbf v\times\mathbf B$ have the same form, so to first order a magnetic field is equivalent to a rotating frame. The identification is not an analogy.

For the gravest mode ${}_0S_2$, $f_0 = 0.3093$ mHz (period about 54 minutes) and $\beta\approx0.40$. With $\Omega/2\pi = 11.606\ \mu$Hz the five singlets are spaced by $\beta\Omega/2\pi\approx4.6\ \mu$Hz, a fractional splitting of 1.5%. Resolving them needs records longer than $1/(4.6\ \mu\text{Hz})\approx60$ hours, and the mode's $Q\approx500$ gives a linewidth near $0.6\ \mu$Hz, so the quintet is cleanly resolved in superconducting-gravimeter records after great earthquakes (Rosat, Hinderer and Rivera, 2003).

**Ellipticity and heterogeneity.** Hydrostatic ellipticity is an axisymmetric degree-2 perturbation. It too is invariant under rotations about $\hat{\mathbf z}$, so it stays diagonal in $m$, and by the Wigner–Eckart theorem an axisymmetric degree-2 perturbation contributes a shift of the form $a + c\,m^2$. Together with second-order Coriolis terms this gives Dahlen's (1968) formula $\omega_m = \omega_0(1 + a + bm + cm^2)$. General lateral heterogeneity of spherical-harmonic degree $s$ and order $t$ contributes

$$
H_{mm'} = \omega_0\sum_{s\ \text{even}}^{2\ell}\ \sum_{t=-s}^{s} c_{st}\int Y_\ell^{m*}\,Y_s^t\,Y_\ell^{m'}\,d\Omega .
\tag{2.7}
$$

**Symbols**

- $c_{st}$: splitting-function coefficients, radial integrals of the degree-$s$, order-$t$ structure against the multiplet's kernels (dimensionless).
- $Y_\ell^m$: spherical harmonics ([Module 05](../05-angular-momentum-and-spin/README.md)); $d\Omega$ is the element of solid angle (sr).

The selection rules of Section 2.2 are now geophysical statements. An isolated multiplet is blind to odd-degree structure at first order; it sees only even degrees up to $2\ell$; and only the $s=0$ part moves its centroid. The eigenvalues of (2.7) are the observed singlet frequencies, and inverting them for $c_{st}$ is the splitting-function method (Giardini, Li and Woodhouse, 1987). Modes sensitive to the core whose splitting exceeded the prediction from rotation, ellipticity and mantle structure ("anomalously split" modes) were the first normal-mode evidence for anisotropy of the inner core (Woodhouse, Giardini and Li, 1986), an interpretation that is now standard although the detailed pattern of the anisotropy is still debated.

**Where the map fails.** (i) Attenuation makes $\mathcal H$ non-Hermitian: eigenfrequencies become complex and left and right eigenvectors differ. (ii) The Coriolis term is linear in $\omega$, so beyond first order the problem is a quadratic eigenvalue problem. (iii) Many multiplets are close in frequency and must be treated together as in (2.4); for instance Coriolis coupling mixes ${}_nS_\ell$ with ${}_{n'}T_{\ell\pm1}$.

## 3. The Hellmann–Feynman theorem

Let the Hamiltonian depend on a real parameter $\lambda$ (a field strength, a nuclear coordinate, a charge, a mass) and let $\lvert n(\lambda)\rangle$ be a normalised eigenstate with energy $E_n(\lambda)$. Then

$$
\frac{dE_n}{d\lambda} = \Big\langle n(\lambda)\Big\vert\frac{\partial\hat H}{\partial\lambda}\Big\vert n(\lambda)\Big\rangle .
\tag{3.1}
$$

**Symbols**

- $\lambda$: any real parameter on which $\hat H$ depends smoothly (its own units; not the bookkeeping parameter of Section 1).
- $\partial\hat H/\partial\lambda$: derivative of the Hamiltonian at fixed operators $\hat{\mathbf x}$, $\hat{\mathbf p}$ (J per unit of $\lambda$).

*Proof.* Differentiate $E_n = \langle n\vert\hat H\vert n\rangle$. The two terms in which the state is differentiated combine to $E_n\,\partial_\lambda\langle n\vert n\rangle = 0$, because $\hat H\lvert n\rangle = E_n\lvert n\rangle$ and the norm is fixed. Only the explicit derivative of $\hat H$ survives. $\blacksquare$

The theorem is first-order perturbation theory (1.2) applied at an arbitrary $\lambda$ rather than at $\lambda=0$, and it has the same content: the first-order change of an eigenvalue does not require the change of the eigenvector. Uses:

- **Expectation values without integrals.** Differentiating hydrogen's $E_n$ with respect to $e^2$ or $\ell$ gives $\langle1/r\rangle$ and $\langle1/r^2\rangle$ (Problem 5).
- **Forces.** With $\lambda$ a nuclear coordinate $\mathbf R_I$, the force on nucleus $I$ is $-\langle\partial\hat H/\partial\mathbf R_I\rangle$. Because only the electron–nucleus and nucleus–nucleus Coulomb terms depend on $\mathbf R_I$, this is the classical electrostatic force exerted on the nucleus by the electron charge density $-e\lvert\psi\rvert^2$ and the other nuclei (Feynman, 1939). Every ab initio molecular-dynamics and lattice-dynamics code computes forces this way.
- **Sensitivity kernels.** For the generalised eigenproblem of Section 2.4 the same two-line proof gives $\partial(\omega^2)/\partial\lambda = \langle\mathbf s\vert\partial_\lambda\mathcal H - \omega^2\partial_\lambda\rho\vert\mathbf s\rangle/\langle\mathbf s\vert\rho\vert\mathbf s\rangle$. With $\lambda$ the value of a modulus or the density at a given radius, this is the Fréchet kernel of the eigenfrequency.

The theorem holds for exact eigenstates and for variational states that are fully optimised in a basis independent of $\lambda$. If the basis moves with $\lambda$ (atom-centred orbitals when $\lambda$ is a nuclear position) extra "Pulay" terms appear.

## 4. The variational principle and Rayleigh–Ritz

### 4.1 The principle

For any normalisable trial state $\lvert\psi\rangle$,

$$
E[\psi] \equiv \frac{\langle\psi\vert\hat H\vert\psi\rangle}{\langle\psi\vert\psi\rangle} \;\ge\; E_0 .
\tag{4.1}
$$

**Symbols**

- $E[\psi]$: energy functional, or Rayleigh quotient (J).
- $E_0$: exact ground-state energy (J).

*Proof.* Expand $\lvert\psi\rangle = \sum_n a_n\lvert n\rangle$ in exact eigenstates. Then $E[\psi] = \sum_n\lvert a_n\rvert^2E_n/\sum_n\lvert a_n\rvert^2$ is a weighted mean of the eigenvalues, which cannot be less than the smallest. $\blacksquare$

More is true. Setting the first variation of $E[\psi]$ to zero gives $(\hat H - E)\lvert\psi\rangle = 0$: *every* eigenstate is a stationary point of the Rayleigh quotient, and the stationary values are the eigenvalues. Consequently a trial state with an error of order $\epsilon$ has an energy error of order $\epsilon^2$:

$$
E[\psi_0 + \epsilon\chi] = E_0 + \epsilon^2\,\langle\chi\vert(\hat H - E_0)\vert\chi\rangle + O(\epsilon^3), \qquad \langle\psi_0\vert\chi\rangle = 0 .
\tag{4.2}
$$

**Symbols**

- $\psi_0$: exact normalised ground state; $\chi$: normalised error direction orthogonal to it; $\epsilon$: its amplitude (dimensionless).

This is why crude trial functions give good energies, and it is the content of Wigner's $2k+1$ rule. It is also a warning: other expectation values computed from the same trial state are in error at *first* order in $\epsilon$.

For classical normal modes the identical statement, $\omega^2 = \langle\mathbf s\vert\mathcal H\vert\mathbf s\rangle/\langle\mathbf s\vert\rho\vert\mathbf s\rangle$ stationary at each eigenfunction and minimal at the gravest, is Rayleigh's principle. The numerator is twice the peak potential energy and the denominator, times $\omega^2$, twice the peak kinetic energy: the quotient returns $\omega^2$ when the two peak energies are equal, and Rayleigh's principle says that this value is stationary. In quantum mechanics the quotient returns the eigenvalue $E = \hbar\omega$ itself rather than $\omega^2$, because the Schrödinger equation is first order in time; nothing else changes.

### 4.2 Rayleigh–Ritz: linear variation

Take the trial state to be a linear combination of $N$ fixed, not necessarily orthogonal, basis functions, $\lvert\psi\rangle = \sum_{i=1}^Nc_i\lvert\phi_i\rangle$. Stationarity of (4.1) with respect to the coefficients gives the generalised eigenvalue problem

$$
\sum_{j=1}^N\big(H_{ij} - E\,S_{ij}\big)c_j = 0, \qquad H_{ij} = \langle\phi_i\vert\hat H\vert\phi_j\rangle, \quad S_{ij} = \langle\phi_i\vert\phi_j\rangle .
\tag{4.3}
$$

**Symbols**

- $H_{ij}$: Hamiltonian matrix in the chosen basis (J); $S_{ij}$: overlap (Gram) matrix (dimensionless); $c_j$: expansion coefficients.

Its $N$ eigenvalues $E_1^{(N)}\le E_2^{(N)}\le\dots$ have a property much stronger than (4.1), the Hylleraas–Undheim–MacDonald theorem: the $k$-th Ritz value is an upper bound to the $k$-th exact eigenvalue, and adding a basis function can only lower each one, $E_k^{(N+1)}\le E_k^{(N)}$. So excited states are bounded too, and convergence is monotonic from above. The proof is the Cauchy interlacing theorem for bordered Hermitian matrices combined with the min–max characterisation of eigenvalues.

Rayleigh–Ritz is how eigenproblems are solved in practice in both fields. Computing the modes of a laterally heterogeneous Earth by diagonalising in a basis of spherical-Earth modes is (4.3) with $\omega^2$ for $E$; degenerate perturbation theory (2.2) is (4.3) with the basis restricted to one multiplet. Quantum chemistry's "configuration interaction" is (4.3) in a basis of Slater determinants ([Module 11](../11-identical-particles/README.md)).

Trial functions may also depend non-linearly on parameters (an exponent, a width). If one of them is an overall length scale, optimising it makes the trial state satisfy the virial theorem ($2\langle\hat T\rangle = -\langle\hat V\rangle$ for Coulomb forces), a useful check that script 03 applies.

## 5. The WKB approximation

### 5.1 Derivation: eikonal and transport

Consider the stationary Schrödinger equation in one dimension, $-\tfrac{\hbar^2}{2m}\psi'' + V\psi = E\psi$. Write the wavefunction as a phase,

$$
\psi(x) = \exp\!\Big[\frac{i}{\hbar}S(x)\Big]
\quad\Longrightarrow\quad
\big(S'\big)^2 - i\hbar\,S'' = p^2(x), \qquad p(x) \equiv \sqrt{2m\,[E - V(x)]} .
\tag{5.1}
$$

**Symbols**

- $S(x)$: complex phase function (J s).
- $p(x)$: local classical momentum (kg m/s); real where $E>V$, imaginary where $E<V$.

Equation (5.1) is exact. It is a Riccati equation in which $\hbar$ multiplies the highest derivative, which invites the expansion

$$
S = S_0 + \frac{\hbar}{i}S_1 + \Big(\frac{\hbar}{i}\Big)^2S_2 + \dots
\tag{5.2}
$$

**Symbols**

- $S_0(x)$: leading-order phase, the classical action (J s). $S_1(x)$: first correction, which fixes the amplitude (dimensionless). $S_k(x)$: $k$-th correction, with units $(\text{J s})^{1-k}$. The functions $S_k$ do not depend on $\hbar$.

At order $\hbar^0$: $(S_0')^2 = p^2$, the **eikonal equation**, which is also the time-independent Hamilton–Jacobi equation of classical mechanics. Its solutions are $S_0 = \pm\int^xp\,dx'$. At order $\hbar^1$: $2S_0'S_1' + S_0'' = 0$, the **transport equation**, with solution $S_1 = -\tfrac12\ln p$. Hence

$$
\psi_\pm(x) \simeq \frac{C_\pm}{\sqrt{p(x)}}\exp\!\Big[\pm\frac{i}{\hbar}\int^xp(x')\,dx'\Big] \quad (E>V),
\qquad
\psi_\pm(x) \simeq \frac{C_\pm}{\sqrt{\lvert p(x)\rvert}}\exp\!\Big[\pm\frac{1}{\hbar}\int^x\lvert p(x')\rvert\,dx'\Big] \quad (E<V).
\tag{5.3}
$$

**Symbols**

- $C_\pm$: constants fixed by boundary conditions and normalisation.

The phase accumulates at the local wavenumber $k(x) = p(x)/\hbar$. The amplitude $\propto p^{-1/2}$ makes the probability current $(\hbar/m)\operatorname{Im}(\psi^*\psi') = \lvert C\rvert^2/m$ independent of $x$, and gives a probability density $\propto1/p\propto1/v$: the time a classical particle spends in $dx$.

In three dimensions, with $\psi = A\,e^{iS_0/\hbar}$ and $A$, $S_0$ real, the same two orders read

$$
\lvert\nabla S_0\rvert^2 = 2m\,[E - V(\mathbf x)], \qquad \nabla\cdot\big(A^2\,\nabla S_0\big) = 0 .
\tag{5.4}
$$

**Symbols**

- $A(\mathbf x)$: real amplitude ($\text{m}^{-3/2}$); $S_0(\mathbf x)$: real phase, Hamilton's characteristic function (J s).

Put these beside the ray-theory equations for $\nabla^2u + (\omega^2/c^2)u = 0$ with $u = A\,e^{i\omega T}$: $\lvert\nabla T\rvert^2 = c^{-2}$ and $\nabla\cdot(A^2\nabla T) = 0$. They are the same equations under $S_0/\hbar\leftrightarrow\omega T$ and $p/\hbar\leftrightarrow\omega/c$. The characteristics of the eikonal equation are rays in one language and classical trajectories in the other; the transport equation conserves flux along a ray tube in both. The expansion parameter is $1/\omega$ there and $\hbar$ here. "High frequency" and "semiclassical" are the same limit: wavelength short compared with the scale on which the medium varies.

### 5.2 Validity

The expansion (5.2) is useful if the $\hbar S_1$ term is a small correction to the $S_0$ term in (5.1), that is $\hbar\lvert S_0''\rvert\ll(S_0')^2$:

$$
\Big\lvert\frac{d}{dx}\Big(\frac{\hbar}{p}\Big)\Big\rvert = \frac{\hbar\,m\,\lvert V'(x)\rvert}{\lvert p(x)\rvert^3} \ll 1 .
\tag{5.5}
$$

**Symbols**

- $V'(x) = dV/dx$: gradient of the potential, minus the classical force (N).
- $\hbar/p$: reduced de Broglie wavelength, the local wavelength divided by $2\pi$ (m).

The reduced wavelength $\hbar/p$ must change little over one reduced wavelength. This fails where $V$ changes abruptly (treat such points as interfaces, with exact matching), and it fails at every classical turning point $E = V(a)$, where $p\to0$ and (5.3) diverges. The divergence is the caustic singularity of ray theory. The exact wavefunction is finite there.

### 5.3 Turning points: Airy functions and connection formulas

Near a turning point $x=a$ linearise the potential, $V(x)\simeq E + V'(a)(x-a)$. The Schrödinger equation becomes Airy's equation,

$$
\frac{d^2\psi}{dz^2} = z\,\psi, \qquad z = \frac{x-a}{l_A}, \qquad l_A = \Big(\frac{\hbar^2}{2m\,V'(a)}\Big)^{1/3} .
$$

**Symbols**

- $z$: scaled distance from the turning point (dimensionless), positive on the forbidden side for $V'(a)>0$.
- $l_A$: width of the turning-point (caustic) boundary layer (m).

Its solutions $\operatorname{Ai}(z)$, $\operatorname{Bi}(z)$ have the asymptotic forms, with $\zeta = \tfrac23\lvert z\rvert^{3/2}$,

$$
\begin{aligned}
z\to+\infty:&\quad \operatorname{Ai}\simeq\frac{e^{-\zeta}}{2\sqrt\pi\,z^{1/4}}, &\operatorname{Bi}&\simeq\frac{e^{+\zeta}}{\sqrt\pi\,z^{1/4}},\\
z\to-\infty:&\quad \operatorname{Ai}\simeq\frac{\cos(\zeta-\pi/4)}{\sqrt\pi\,\lvert z\rvert^{1/4}}, &\operatorname{Bi}&\simeq-\frac{\sin(\zeta-\pi/4)}{\sqrt\pi\,\lvert z\rvert^{1/4}} .
\end{aligned}
$$

**Symbols**

- $\operatorname{Ai}(z)$, $\operatorname{Bi}(z)$: Airy functions of the first and second kind, the two standard real solutions of $\psi'' = z\psi$ (dimensionless). $\operatorname{Ai}$ decays on the forbidden side; $\operatorname{Bi}$ grows there.
- $\zeta = \tfrac23\lvert z\rvert^{3/2}$: the WKB phase (allowed side) or exponent (forbidden side) measured from the turning point (dimensionless).

For the linear potential $\lvert p\rvert\propto\lvert z\rvert^{1/2}$ and $\tfrac1\hbar\lvert\int_a^xp\,dx'\rvert = \zeta$, so these asymptotic forms *are* WKB solutions (5.3). If the WKB condition (5.5) already holds at distances from $a$ where the linearisation is still accurate, the Airy function interpolates between the WKB forms on the two sides. Reading off the correspondence gives the **connection formulas** for a turning point with the allowed region on its left ($x<a$):

$$
\begin{aligned}
\frac{2}{\sqrt{p}}\cos\!\Big(\frac1\hbar\int_x^ap\,dx' - \frac\pi4\Big)
\;&\longleftarrow\;
\frac{1}{\sqrt{\lvert p\rvert}}\exp\!\Big(-\frac1\hbar\int_a^x\lvert p\rvert\,dx'\Big),\\
\frac{1}{\sqrt{p}}\sin\!\Big(\frac1\hbar\int_x^ap\,dx' - \frac\pi4\Big)
\;&\longrightarrow\;
-\frac{1}{\sqrt{\lvert p\rvert}}\exp\!\Big(+\frac1\hbar\int_a^x\lvert p\rvert\,dx'\Big).
\end{aligned}
\tag{5.6}
$$

For a turning point with the allowed region on the right, mirror the formulas. The arrows mark the direction in which each can be used safely: a decaying solution continues uniquely into the allowed region, but a small admixture of the decaying solution is invisible beneath a growing one, so the reverse inference is unstable.

Read the first formula as a reflection problem. The standing wave $\cos(w-\pi/4)$, with $w = \tfrac1\hbar\int_x^ap\,dx'$, is the sum of an incident wave $e^{-i(w-\pi/4)}$ and a reflected wave $e^{+i(w-\pi/4)}$. The reflection coefficient is $e^{-i\pi/2}$, against $e^{-i\pi} = -1$ for a hard wall at $a$ (a node there, $\psi\propto\sin w$). That is the $\pi/2$ phase shift a wave suffers on touching a caustic, and the Hilbert-transformed pulse shape of a seismic phase that has passed through one.

A single formula valid through the turning point (the uniform, or Langer, approximation) replaces the linear $z$ by a stretched variable defined by $\tfrac23\zeta_u^{3/2} = \tfrac1\hbar\lvert\int_a^xp\,dx'\rvert$ and writes $\psi\propto(\zeta_u/p^2)^{1/4}\operatorname{Ai}(\pm\zeta_u)$. Script 02 shows it tracking the exact oscillator eigenfunction to $10^{-3}$ everywhere.

**Caustics in more than one dimension.** A one-dimensional turning point is the simplest caustic. In two or three dimensions the transport equation in (5.4) says that the flux $A^2\,p\,J$ is constant along each ray, so $A\propto(pJ)^{-1/2}$, where $J$ is the cross-sectional area of an infinitesimal ray tube (the Jacobian of the map from ray labels to position, $\text{m}^2$ in three dimensions). For the scalar wave equation of Section 5.1 the same statement reads $A^2J/c = \text{const}$. A caustic is the envelope of a family of rays, the surface on which $J = 0$. The leading-order amplitude diverges there and the exact field does not, exactly as at a turning point. Across a simple (fold) caustic the field in the normal direction is again an Airy function, with a boundary layer whose width scales as the two-thirds power of the wavelength, like $l_A$; there are two rays through each point on the lit side and an evanescent tail on the dark side, and each ray that touches the caustic loses a phase $\pi/2$. A focus, where the tube collapses in two directions at once, costs $\pi$. Counting these losses along a ray gives the KMAH index of seismology and the Maslov index of semiclassical mechanics; they are the same integer. The turning radius $r_t$ of Section 5.6 is a caustic in this sense: the sphere $r = r_t$ is the envelope of all rays with the same ray parameter. For a bound system with several degrees of freedom whose classical motion is integrable, the one-dimensional rule (5.7) below generalises to one condition per independent closed loop $C_i$ in phase space, $\oint_{C_i}\mathbf p\cdot d\mathbf q = 2\pi\hbar\,(n_i + \mu_i/4)$ (Einstein–Brillouin–Keller quantisation), with $\mu_i$ the number of caustic contacts on the loop counted as in (5.7). When the classical motion is chaotic there are no such loops and no such rule; the semiclassical spectrum is then given by a sum over periodic orbits ([Module 12](../12-path-integrals/README.md)).

### 5.4 Bohr–Sommerfeld quantisation

In a potential well with turning points $x_1<x_2$, a bound state must decay on both sides. The first formula of (5.6), applied at $x_2$ and (mirrored) at $x_1$, gives two expressions for $\psi$ in the well,

$$
\psi\propto\frac{1}{\sqrt p}\cos\!\Big(\frac1\hbar\int_{x_1}^{x}p\,dx' - \frac\pi4\Big)
\quad\text{and}\quad
\psi\propto\frac{1}{\sqrt p}\cos\!\Big(\frac1\hbar\int_{x}^{x_2}p\,dx' - \frac\pi4\Big) .
$$

The sum of the two arguments is independent of $x$; the two cosines agree up to a sign for all $x$ only if that sum is a multiple of $\pi$. Therefore

$$
\frac1\hbar\int_{x_1}^{x_2}p(x)\,dx = \Big(n + \frac{\mu}{4}\Big)\pi, \qquad n = 0,1,2,\dots
\tag{5.7}
$$

**Symbols**

- $n$: number of nodes of the eigenfunction (dimensionless).
- $\mu$: Maslov index of the closed orbit: 1 for each smooth turning point and 2 for each hard wall. Two smooth turning points give $\mu=2$, hence $\oint p\,dx = (n+\tfrac12)h$.

Equation (5.7) is a resonance condition: the phase accumulated in a round trip, $\tfrac1\hbar\oint p\,dx$, minus the reflection phases $\mu\pi/2$, must be a multiple of $2\pi$. It is the constructive-interference condition for a multiply reflected ray. Some facts about it:

- It is exact for the harmonic oscillator and for the Morse potential, and accurate to better than 1% for $n\gtrsim2$ in a generic smooth well (script 02).
- Differentiating with respect to $n$ and using $\partial p/\partial E = 1/v$ gives the level spacing $dE_n/dn = \hbar\omega_{\rm cl}(E)$, with $\omega_{\rm cl}$ the angular frequency of the classical orbit. This is the correspondence principle.
- For the radial equation the centrifugal term must be taken as $\hbar^2(\ell+\tfrac12)^2/2mr^2$ rather than $\hbar^2\ell(\ell+1)/2mr^2$ (the Langer correction), because the singular point $r=0$ violates (5.5). With it, (5.7) gives the hydrogen spectrum exactly.

### 5.5 Tunnelling

Let a particle be incident from the left on a smooth barrier with turning points $a<b$. To the right of $b$ there is only a transmitted wave, $\psi = \tfrac{F}{\sqrt p}e^{i(w_b+\pi/4)}$ with $w_b = \tfrac1\hbar\int_b^xp\,dx'$, which equals $\tfrac{F}{\sqrt p}[-\sin(w_b-\tfrac\pi4) + i\cos(w_b-\tfrac\pi4)]$. Carry it leftwards through $b$ with the mirrored formulas (5.6), write the barrier integrals from $a$ instead of $b$, and carry the result through $a$. The result is expressed through the barrier-penetration integral

$$
\gamma \equiv \frac1\hbar\int_a^b\lvert p(x)\rvert\,dx = \frac1\hbar\int_a^b\sqrt{2m\,[V(x)-E]}\;dx .
$$

**Symbols**

- $\gamma$: barrier-penetration integral (dimensionless); $e^{-\gamma}$ is the amplitude attenuation across the barrier.
- $a$, $b$: inner and outer classical turning points, $V(a) = V(b) = E$ (m).
- $F$: amplitude constant of the transmitted wave (units $\text{kg}^{1/2}\,\text{s}^{-1/2}$ for a wavefunction normalised per unit length; it cancels from $T$).
- $w_b(x)$, $w_a(x)$: WKB phases measured from the turning points $b$ (rightwards) and $a$ (leftwards) (dimensionless).

In terms of $\gamma$, the wave to the left of $a$ is $\tfrac{F}{\sqrt p}[2e^{\gamma}\cos(w_a-\tfrac\pi4) - \tfrac i2e^{-\gamma}\sin(w_a-\tfrac\pi4)]$ with $w_a = \tfrac1\hbar\int_x^ap\,dx'$. The right-moving part of this has amplitude $F(e^\gamma+\tfrac14e^{-\gamma})$, so the transmission probability is

$$
T = \frac{e^{-2\gamma}}{\big(1+\tfrac14e^{-2\gamma}\big)^2} \simeq e^{-2\gamma} \qquad (\gamma\gg1) .
\tag{5.8}
$$

**Symbols**

- $T$: transmission probability, the ratio of transmitted to incident probability current (dimensionless).

Only the leading form is trustworthy, since the derivation used a connection formula in its unsafe direction. A uniform treatment (Kemble) gives $T = 1/(1+e^{2\gamma})$, exact for a parabolic barrier and correct at the barrier top ($T=\tfrac12$). Comparison with the exactly solvable Eckart barrier (script 02) shows what WKB delivers: the exponent is right, and the prefactor is in error by a factor $1+O(\hbar)$, about 14% for the 1 eV barrier with width parameter 1 nm used there.

A particle confined behind a barrier strikes it $\omega_{\rm cl}/2\pi$ times per second and escapes with probability $T$ each time, so the decay rate of a metastable state is

$$
\Gamma \simeq \frac{\omega_{\rm cl}}{2\pi}\,e^{-2\gamma} .
\tag{5.9}
$$

**Symbols**

- $\Gamma$: decay rate ($\text{s}^{-1}$); the state's energy acquires an imaginary part $-\hbar\Gamma/2$.
- $\omega_{\rm cl}$: classical angular frequency of oscillation in the well (rad/s).

The same reasoning gives the splitting $\Delta E\simeq(\hbar\omega_{\rm cl}/\pi)\,e^{-\gamma}$ of the doublets of a symmetric double well. Both results reappear as instanton calculations in [Module 12](../12-path-integrals/README.md).

### 5.6 Modes and rays on a sphere

To leading order in $1/\omega$, and after the Langer correction, the radial equation for a wave of angular degree $\ell$ in a sphere with wave speed $\beta(r)$ is $u'' + [\omega^2/\beta^2 - (\ell+\tfrac12)^2/r^2]u = 0$. Define the ray parameter by

$$
p_{\rm ray} = \frac{\ell+\tfrac12}{\omega}, \qquad k_r(r) = \omega\sqrt{\frac{1}{\beta^2(r)} - \frac{p_{\rm ray}^2}{r^2}} .
$$

**Symbols**

- $\beta(r)$: wave speed at radius $r$ (m/s); shear speed for the toroidal modes used below. (Not the Coriolis splitting parameter $\beta$ of Section 2.4; both usages are standard in seismology.)
- $u(r)$: radial eigenfunction, scaled so that the radial equation has no first-derivative term; $r$: radius (m).
- $p_{\rm ray}$: ray parameter (horizontal slowness), $r\sin i/\beta$ along a ray, with $i$ the angle between the ray and the radial direction (s/rad). The first relation is Jeans' formula.
- $k_r(r)$: radial wavenumber (rad/m), which vanishes at the turning radius $r_t$, where $r_t/\beta(r_t) = p_{\rm ray}$.

This is (5.1) with $E - V\to\omega^2/\beta^2$ and a centrifugal barrier. A mode trapped between a turning point at $r_t$ and the free surface at $r=a$ (in this section $a$ is the radius of the sphere, not a turning point), where the reflection phase is zero, has $\mu=1$, and (5.7) becomes

$$
\omega\,\tau(p_{\rm ray}) = 2\pi\big(n+\tfrac14\big), \qquad \tau(p_{\rm ray}) \equiv 2\int_{r_t}^{a}\sqrt{\frac{1}{\beta^2} - \frac{p_{\rm ray}^2}{r^2}}\;dr .
\tag{5.10}
$$

**Symbols**

- $\tau(p_{\rm ray})$: intercept (delay) time of one surface-to-surface leg, $\tau = T - p_{\rm ray}\Delta$ with $T$ the travel time and $\Delta$ the angular distance (s).
- $n$: overtone number.

This is the mode–ray duality in one line: an eigenfrequency ${}_n\omega_\ell$ is a frequency at which the ray with parameter $(\ell+\tfrac12)/\omega$ interferes constructively with itself after each bounce, allowing for the $\pi/2$ lost at the turning caustic. The intercept time $\tau$ plays the role of the radial action $\oint p_r\,dr$; the relation $d\tau/dp_{\rm ray} = -\Delta$ is the classical-mechanics identity $\partial J_r/\partial L = -\Delta\phi$. Script 02 tests (5.10) against the exact toroidal modes of a uniform sphere. It is accurate to better than 1% for overtones with $\ell\ge20$, and poor for the fundamental branch at low $\ell$, where the turning point lies within a wavelength of the surface and (5.5) fails. Those are surface waves, for which ray theory in the radial direction is the wrong tool.

The complementary statement, that a sum over modes can be rewritten by Poisson summation as a sum over ray arrivals, has an exact quantum counterpart in the semiclassical propagator and trace formula of [Module 12](../12-path-integrals/README.md).

## 6. The Born–Oppenheimer approximation

A molecule or crystal contains electrons of mass $m_e$ and nuclei of masses $M_I\ge1836\,m_e$. Write the Hamiltonian as

$$
\hat H = \hat T_N + \hat H_{\rm el}(\mathbf r;\mathbf R), \qquad \hat T_N = -\sum_I\frac{\hbar^2}{2M_I}\nabla_{\mathbf R_I}^2 .
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\mathbf r$, $\mathbf R$ | all electron coordinates; all nuclear coordinates | m |
| $\hat T_N$ | nuclear kinetic energy | J |
| $\hat H_{\rm el}$ | electron kinetic energy plus all Coulomb interactions, including nucleus–nucleus repulsion; contains $\mathbf R$ only as a parameter | J |

**Step 1: clamp the nuclei.** For each fixed $\mathbf R$ solve the electronic problem

$$
\hat H_{\rm el}(\mathbf r;\mathbf R)\,\varphi_k(\mathbf r;\mathbf R) = E_k(\mathbf R)\,\varphi_k(\mathbf r;\mathbf R) .
\tag{6.1}
$$

**Symbols**

- $\varphi_k(\mathbf r;\mathbf R)$: $k$-th electronic eigenfunction at nuclear configuration $\mathbf R$, normalised in $\mathbf r$.
- $E_k(\mathbf R)$: its eigenvalue, the $k$-th *potential-energy surface* (J).

**Step 2: expand.** The $\varphi_k$ are complete in $\mathbf r$ for every $\mathbf R$, so the exact wavefunction can be written $\Psi(\mathbf r,\mathbf R) = \sum_k\chi_k(\mathbf R)\varphi_k(\mathbf r;\mathbf R)$. Substituting and projecting onto $\varphi_j$ gives coupled equations for the nuclear functions,

$$
\big[\hat T_N + E_j(\mathbf R)\big]\chi_j(\mathbf R) + \sum_k\hat\Lambda_{jk}\,\chi_k(\mathbf R) = E\,\chi_j(\mathbf R),
\qquad
\hat\Lambda_{jk} = -\sum_I\frac{\hbar^2}{2M_I}\Big[2\langle\varphi_j\vert\nabla_I\varphi_k\rangle\cdot\nabla_I + \langle\varphi_j\vert\nabla_I^2\varphi_k\rangle\Big] .
\tag{6.2}
$$

**Symbols**

- $\Psi(\mathbf r,\mathbf R)$, $E$: exact molecular eigenfunction and its total energy (J).
- $\chi_k(\mathbf R)$: nuclear wavefunction on surface $k$.
- $M_I$: mass of nucleus $I$ (kg); $\nabla_I\equiv\nabla_{\mathbf R_I}$: gradient with respect to its position ($\text{m}^{-1}$).
- $\hat\Lambda_{jk}$: non-adiabatic coupling operator, arising because $\hat T_N$ differentiates the $\mathbf R$-dependence of $\varphi_k$ (J). Brackets denote integration over $\mathbf r$ only.

**Step 3: drop $\hat\Lambda$.** What is left is a Schrödinger equation for the nuclei alone, moving on a single surface:

$$
\big[\hat T_N + E_j(\mathbf R)\big]\chi(\mathbf R) = E\,\chi(\mathbf R) .
\tag{6.3}
$$

The electronic eigenvalue has become the potential energy for nuclear motion. Its minimum defines the equilibrium structure, its curvature the vibrational frequencies, and its gradient, by the Hellmann–Feynman theorem (3.1), the forces.

**Why it works.** Let $a$ be a bond length and $E_{\rm el}\sim\hbar^2/m_ea^2$ the electronic energy scale. The surface varies by $E_{\rm el}$ over a distance $a$, so its stiffness is $k\sim E_{\rm el}/a^2$ and the vibrational quantum is $\hbar\sqrt{k/M}\sim E_{\rm el}\sqrt{m_e/M}$. The zero-point amplitude is $\delta\sim a\,(m_e/M)^{1/4}$, and rotation costs $\hbar^2/Ma^2\sim E_{\rm el}\,m_e/M$. With $\kappa\equiv(m_e/M)^{1/4}$,

$$
E_{\rm el} : E_{\rm vib} : E_{\rm rot} \sim 1 : \kappa^2 : \kappa^4, \qquad \delta/a\sim\kappa .
$$

**Symbols**

- $E_{\rm el}$, $E_{\rm vib}$, $E_{\rm rot}$: characteristic electronic, vibrational and rotational energy spacings (J).
- $M$: a typical nuclear (reduced) mass (kg); $a$: bond length (m); $k$: bond stiffness, the curvature of the potential-energy surface ($\text{J m}^{-2}$); $\delta$: zero-point amplitude of nuclear vibration (m).
- $\kappa = (m_e/M)^{1/4}$: the Born–Oppenheimer expansion parameter (dimensionless), about 0.15 for a proton and 0.05 for $M = 100$ u.

For $\mathrm H_2^+$, the least favourable case, script 03 finds a well depth of 2.79 eV, $\hbar\omega_e = 0.288$ eV (2325 $\text{cm}^{-1}$) and a rotational constant of 3.7 meV. The successive ratios are 0.10 and 0.013, against $\kappa^2 = 0.033$; the scaling holds up to factors of order unity. The coupling $\hat\Lambda$ contributes at relative order $\kappa^4$ to the energy.

**When it fails.** Differentiating (6.1) with respect to $\mathbf R_I$ and projecting onto $\varphi_j$ gives an off-diagonal Hellmann–Feynman relation,

$$
\langle\varphi_j\vert\nabla_I\varphi_k\rangle = \frac{\langle\varphi_j\vert(\nabla_I\hat H_{\rm el})\vert\varphi_k\rangle}{E_k(\mathbf R) - E_j(\mathbf R)} \qquad (j\neq k) .
\tag{6.4}
$$

The coupling is large wherever two surfaces approach: at avoided crossings, where transitions are governed by the Landau–Zener formula, and at conical intersections, where the electronic state acquires a Berry phase when the nuclei encircle the degeneracy (both in [Module 08](../08-time-dependent-dynamics/README.md)). The approximation also fails in metals in the sense that there is no gap, although the smallness of $m_e/M$ still rescues most results (Migdal's theorem, [Module 25](../25-many-body/README.md)).

The structure is that of adiabatic mode theory in a range-dependent waveguide. Local vertical modes $\varphi_k(z;x)$ are computed at each horizontal position $x$, their local wavenumbers $k_k(x)$ act as the "potential" for horizontal propagation, and mode coupling is proportional to $\partial_x\varphi_k$ and inversely proportional to the separation of local eigenvalues, exactly as in (6.4). The difference is the origin of the slowness: a small mass ratio rather than a small lateral gradient.

A consequence of practical importance in geochemistry: $E_j(\mathbf R)$ does not depend on the nuclear masses, so isotopologues share one potential-energy surface and differ only through $\hat T_N$, mainly in their zero-point energies. That is the origin of equilibrium isotope fractionation (Problem 10).

## 7. Large-order behaviour: why perturbation series diverge

### 7.1 An example computed to sixtieth order

Take the quartic anharmonic oscillator in units $\hbar = m = \omega = 1$,

$$
\hat H = \tfrac12\hat p^2 + \tfrac12\hat x^2 + g\,\hat x^4, \qquad E_0(g)\sim\tfrac12 + \sum_{n=1}^\infty\epsilon_n\,g^n .
\tag{7.1}
$$

**Symbols**

- $g$: dimensionless coupling; in physical units $g = \lambda_4\hbar/(m^2\omega^3)$ for a potential term $\lambda_4x^4$.
- $\epsilon_n$: Rayleigh–Schrödinger coefficients of the ground-state energy in units of $\hbar\omega$.

Equations (1.2) and (1.4) with ladder operators ([Module 04](../04-harmonic-oscillator/README.md)) give $\epsilon_1 = \tfrac34$ and $\epsilon_2 = -\tfrac{21}{8}$ (Problem 1). Script 01 computes the coefficients exactly by a recursion:

$$
E_0(g)\sim\tfrac12 + \tfrac34g - \tfrac{21}{8}g^2 + \tfrac{333}{16}g^3 - \tfrac{30885}{128}g^4 + \tfrac{916731}{256}g^5 - \dots
\tag{7.2}
$$

The coefficients alternate in sign and grow without limit. Bender and Wu (1969, 1973) found their asymptotic form,

$$
\epsilon_n\simeq(-1)^{n+1}\,\frac{\sqrt6}{\pi^{3/2}}\;3^n\;\Gamma\!\big(n+\tfrac12\big)\,\Big[1 - \frac{95}{72\,n} + \dots\Big], \qquad n\to\infty ,
\tag{7.3}
$$

where $\Gamma$ is the Euler gamma function, $\Gamma(n+\tfrac12)\approx n!/\sqrt n$. Factorial growth beats any power, so the series has zero radius of convergence: it diverges for every $g\neq0$. Script 01 confirms (7.3) to three significant figures at $n=60$.

### 7.2 The physical reason: Dyson's argument

If the series converged for some $g>0$ it would define a function analytic in a disc around $g=0$, and so would converge for small negative $g$ as well. But for $g<0$ the potential $\tfrac12x^2 - \lvert g\rvert x^4$ is unbounded below. However small $\lvert g\rvert$ is, a particle near the origin can tunnel through the barrier and escape; there is no ground state, only a metastable resonance with a complex energy. The physics at $g=0^-$ is qualitatively different from that at $g=0^+$, so $E_0(g)$ cannot be analytic at the origin, and its Taylor series cannot converge.

Dyson (1952) gave this argument for quantum electrodynamics. Under $\alpha\to-\alpha$ like charges attract, and the vacuum is unstable against the creation of electron–positron pairs that separate into clusters of like charge. Observables cannot be analytic at $\alpha=0$, and the QED perturbation series is expected to be asymptotic, not convergent. The same reasoning applies to the Stark effect: in any uniform field the potential $e\mathcal Ez$ is unbounded below, the atom can ionise by tunnelling, and the series whose first term is the polarisability of Worked Example 2 diverges.

The argument is quantitative. $E_0(g)$ is analytic in the complex $g$ plane cut along the negative real axis, where its imaginary part is half the tunnelling decay rate. Cauchy's theorem expresses each Taylor coefficient as an integral over the discontinuity across the cut,

$$
\epsilon_n = \frac1\pi\int_{-\infty}^{0}\frac{\operatorname{Im}E_0(g'+i0)}{g'^{\,n+1}}\,dg' .
\tag{7.4}
$$

**Symbols**

- $g'$: integration variable running along the cut, the negative real coupling axis (dimensionless).
- $\operatorname{Im}E_0(g'+i0)$: imaginary part of the continued ground-state energy just above the cut (units of $\hbar\omega$). The values just above and just below the cut are complex conjugates; one is the decaying resonance and the other its time reverse, and $\lvert\operatorname{Im}E_0\rvert = \hbar\Gamma/2$.

The WKB rate (5.9) supplies the integrand. For $g' = -\lvert g\rvert$ at energy near zero the barrier extends from $x\approx0$ to $x_b = (2\lvert g\rvert)^{-1/2}$, and

$$
2\gamma = 2\int_0^{x_b}\sqrt{x^2 - 2\lvert g\rvert x^4}\;dx = \frac{1}{3\lvert g\rvert},
\qquad\text{so}\qquad
\operatorname{Im}E_0\propto\lvert g\rvert^{-1/2}\,e^{-1/(3\lvert g\rvert)} .
$$

The exponent is the barrier integral at zero energy. The power $\lvert g\rvert^{-1/2}$ comes from doing the integral at the actual energy $E = \tfrac12$ instead: lowering the barrier by $E$ changes the exponent by $-E\,\partial(2\gamma)/\partial E\simeq E\ln(\text{const}/\lvert g\rvert)$, where the logarithm is the long (imaginary) time the under-barrier motion spends near the origin, so $e^{-2\gamma}$ acquires a factor $\lvert g\rvert^{-E} = \lvert g\rvert^{-1/2}$ (Problem 11(d) uses the same argument for excited states). Inserting this in (7.4) and substituting $u = 1/(3\lvert g'\rvert)$ gives $\epsilon_n\propto(-1)^{n+1}3^n\int_0^\infty u^{n-1/2}e^{-u}du = (-1)^{n+1}3^n\,\Gamma(n+\tfrac12)$, which is (7.3). **The factorial growth of perturbation theory at large order is the tunnelling instability at negative coupling.** The number 3 is the inverse of the barrier action.

### 7.3 Asymptotic series and optimal truncation

A series $\sum\epsilon_ng^n$ is *asymptotic* to $f(g)$ if, for each fixed $N$, the error of the $N$-term partial sum vanishes faster than $g^N$ as $g\to0$. That is a statement about small $g$ at fixed order, not about high order at fixed $g$. For fixed $g$ the terms $\lvert\epsilon_ng^n\rvert\sim n!\,(3g)^n$ first decrease, reach a minimum at an order $n^*$, and then grow:

$$
n^*\approx\frac{1}{3g}, \qquad \text{smallest term}\sim\text{best attainable error}\sim e^{-1/(3g)} ,
\tag{7.5}
$$

**Symbols**

- $n^*$: order of the smallest term of the series at coupling $g$, the optimal order of truncation (dimensionless).

Truncating at $n^*$ is the best one can do by direct summation. At $g=0.02$ script 01 finds the best partial sum at order 16 with error $3\times10^{-8}$, against $e^{-1/(3g)} = 6\times10^{-8}$. At $g=0.1$ the best partial sum is the second, with error $10^{-2}$, and the fortieth is wrong by $6\times10^{25}$. The irreducible error $e^{-1/(3g)}$ has the form of a tunnelling amplitude. The function and all its derivatives vanish as $g\to0^+$, so its Taylor series about $g=0$ is identically zero: such terms are invisible to perturbation theory at every order. They are called non-perturbative.

### 7.4 Borel summation in outline

The divergent series still determines $E_0(g)$. Divide out the factorial growth by defining the Borel transform, then undo the division with $\int_0^\infty e^{-t}t^n\,dt = n!$:

$$
B(t) = \sum_{n=1}^\infty\frac{\epsilon_n}{n!}\,t^n, \qquad E_0(g) = \tfrac12 + \int_0^\infty e^{-t}\,B(gt)\,dt .
\tag{7.6}
$$

**Symbols**

- $B(t)$: Borel transform of the series; $t$: Borel variable (dimensionless).

By (7.3) the series for $B$ converges for $\lvert t\rvert<\tfrac13$, with its nearest singularity at $t=-\tfrac13$. If $B$ can be continued analytically along the whole positive real axis, the integral exists and defines the Borel sum. For the anharmonic oscillator this is proven to equal the exact energy (Graffi, Grecchi and Simon, 1970). In practice the continuation is done with Padé approximants or, when the position of the singularity is known, with a conformal map of the cut $t$ plane onto the unit disc. Script 01 does the latter and recovers $E_0(g=1) = 0.80377065$ with an error of $4\times10^{-6}$ from 30 coefficients and $3\times10^{-8}$ from 60, in a regime where the raw series is useless beyond its first term.

When the singularities of $B(t)$ lie on the *positive* axis the integral is ambiguous by an amount of order $e^{-A/g}$. This happens when the instability is present at positive coupling. The symmetric double well (real tunnelling between minima) and the renormalons of QCD are examples. The ambiguity is cancelled by explicit non-perturbative contributions from instantons ([Module 12](../12-path-integrals/README.md)). The systematic theory of this interplay is called resurgence. For field theory the lesson is practical: QED works because $n^*$, of order $1/\alpha\approx137$, is far beyond any computable order ([Module 21](../21-qed/README.md)), while in QCD at low energy the coupling is of order one and non-perturbative methods are unavoidable ([Module 23](../23-gauge-theories/README.md)).

## Worked examples

Energies are quoted in hartree, $E_h = e^2/(4\pi\varepsilon_0a_0) = 27.2114$ eV, and lengths in Bohr radii, $a_0 = 0.529177$ Å ([Module 06](../06-central-potentials-hydrogen/README.md)).

### Example 1. The ground state of helium

The non-relativistic Hamiltonian for two electrons and a fixed nucleus of charge $Ze$ is

$$
\hat H = -\frac{\hbar^2}{2m_e}\big(\nabla_1^2+\nabla_2^2\big) - \frac{Ze^2}{4\pi\varepsilon_0}\Big(\frac1{r_1}+\frac1{r_2}\Big) + \frac{e^2}{4\pi\varepsilon_0\,r_{12}} .
\tag{W1.1}
$$

**Symbols**

- $r_1$, $r_2$: distances of the electrons from the nucleus (m); $r_{12} = \lvert\mathbf r_1-\mathbf r_2\rvert$.
- $Z$: nuclear charge number, 2 for helium.

**Perturbation theory.** Treat the last term as $\hat V$. The unperturbed ground state is a product of hydrogen-like $1s$ orbitals, $\psi_0 = (Z^3/\pi a_0^3)\,e^{-Z(r_1+r_2)/a_0}$, with $E^{(0)} = -Z^2E_h = -108.85$ eV. The first-order shift (1.2) is the electrostatic energy of two overlapping spherical charge clouds of density $\rho(r) = (Z^3/\pi)e^{-2Zr}$ (atomic units). By Gauss's law the potential of one cloud is $\Phi(r) = \tfrac1r - e^{-2Zr}(Z+\tfrac1r)$, and

$$
E^{(1)} = \int_0^\infty4\pi r^2\rho(r)\,\Phi(r)\,dr = 4Z^3\Big[\frac1{4Z^2} - \frac1{32Z^2} - \frac1{16Z^2}\Big]E_h = \frac58\,Z\,E_h = 34.01\ \text{eV} .
\tag{W1.2}
$$

**Symbols**

- $\rho(r)$: probability density of one electron in the hydrogen-like $1s$ orbital ($a_0^{-3}$); $r$ in units of $a_0$.
- $\Phi(r)$: electrostatic potential energy of a unit test charge in the field of that cloud ($E_h$). The three terms in the bracket are the integrals of $r\,e^{-2Zr}$, $Z r^2e^{-4Zr}$ and $r\,e^{-4Zr}$.

So $E\approx-2.750\,E_h = -74.83$ eV. The "perturbation" is 31% of $E^{(0)}$, hardly small, yet the result is within 5.3% of the exact value.

**Variation.** Each electron partly screens the nucleus from the other. Keep the product form but let the exponent be a parameter, $\psi_\zeta = (\zeta^3/\pi a_0^3)\,e^{-\zeta(r_1+r_2)/a_0}$. The kinetic energy is $\zeta^2$, the nuclear attraction $-2Z\zeta$ and the repulsion $\tfrac58\zeta$:

$$
E(\zeta) = \Big[\zeta^2 - 2Z\zeta + \tfrac58\zeta\Big]E_h
\;\;\Longrightarrow\;\;
\zeta^* = Z - \tfrac5{16} = 1.6875, \qquad E_{\min} = -\big(Z-\tfrac5{16}\big)^2E_h = -77.49\ \text{eV} .
\tag{W1.3}
$$

**Symbols**

- $\zeta$: effective nuclear charge seen by each electron (dimensionless variational parameter).

At $\zeta = Z$ this reproduces the first-order result, which shows that $E^{(0)}+E^{(1)} = \langle\psi_0\vert\hat H\vert\psi_0\rangle$ is itself a variational upper bound.

**Rayleigh–Ritz.** Hylleraas (1929) put the interelectronic distance into the trial function, $\psi = e^{-\zeta s}\sum c_{lmn}\,s^l\,t^{2m}\,u^n$ with $s = r_1+r_2$, $t = r_1-r_2$, $u = r_{12}$. Script 03 solves (4.3) in this basis:

| Method | $E$ ($E_h$) | $E$ (eV) | Error (eV) |
|---|---|---|---|
| Zeroth order | $-4.0000$ | $-108.85$ | $-29.83$ |
| First-order perturbation theory | $-2.7500$ | $-74.83$ | $+4.18$ |
| Through second order ($E^{(2)} = -0.1577\,E_h$) | $-2.9077$ | $-79.12$ | $-0.11$ |
| One-parameter variational, $\zeta = 27/16$ | $-2.8477$ | $-77.49$ | $+1.53$ |
| Hylleraas, 3 terms ($1$, $u$, $t^2$) | $-2.9024$ | $-78.979$ | $+0.035$ |
| Hylleraas, 13 terms | $-2.90364$ | $-79.012$ | $+0.002$ |
| Hylleraas, 34 terms | $-2.903721$ | $-79.0143$ | $+0.0001$ |
| Exact non-relativistic (Pekeris 1959 and later) | $-2.903724$ | $-79.0144$ | 0 |
| Experiment, $-(I_1+I_2)$ for ${}^4$He | | $-79.0052$ | |

Three things to notice. Variational results approach from above; the second-order perturbative result overshoots, because a truncated perturbation series is not a bound. Adding the single term $u = r_{12}$ to the screened product lowers the energy from $-2.8477$ to $-2.8911\,E_h$, below the $-2.8617\,E_h$ that is the best any product of orbitals can do (the Hartree–Fock limit): the electrons avoid each other, and no product of orbitals can say so. This missing *correlation energy* is the central problem of electronic-structure theory ([Module 11](../11-identical-particles/README.md)). Finally, the 0.009 eV between the exact non-relativistic value and experiment is not an error of the method. It is mainly the finite nuclear mass ($+0.011$ eV) and relativistic and radiative corrections that together amount to about $-0.002$ eV.

The same code with $Z=1$ treats the hydride ion $\mathrm H^-$. The one-parameter function gives $-(11/16)^2 = -0.4727\,E_h$, above the $-0.5\,E_h$ of a hydrogen atom plus a free electron, and so fails to predict binding. Three Hylleraas terms give $-0.5253\,E_h$. $\mathrm H^-$ is bound, by 0.754 eV experimentally, and exists only because of correlation.

### Example 2. Polarisability of hydrogen and the quadratic Stark effect

A hydrogen atom in its ground state is placed in a uniform field $\mathcal E\hat{\mathbf z}$; $\hat V = e\mathcal E\hat z$. The first-order shift vanishes because $\lvert\psi_{100}\rvert^2$ is even and $z$ is odd. The second-order shift defines the static polarisability $\alpha$:

$$
E^{(2)} = -\tfrac12\,\alpha\,\mathcal E^2, \qquad \alpha = 2e^2\sum_{k\neq0}\frac{\lvert\langle k\vert\hat z\vert0\rangle\rvert^2}{E_k^{(0)} - E_0^{(0)}} .
\tag{W2.1}
$$

**Symbols**

- $\mathcal E$: applied electric field (V/m). The atomic unit of field is $E_h/ea_0 = 5.142\times10^{11}$ V/m.
- $\alpha$: polarisability, induced dipole moment per unit field ($\text{C}^2\,\text{m}^2\,\text{J}^{-1}$); $\alpha/4\pi\varepsilon_0$ is a volume.

**Bounds.** Keeping only the $n=2$ term, with $\langle210\vert z\vert100\rangle = 2^{15/2}3^{-5}a_0 = 0.7449\,a_0$ and $E_2 - E_1 = \tfrac38E_h$, gives a lower bound $\alpha\ge2.96$ atomic units ($4\pi\varepsilon_0a_0^3$). Replacing every denominator by the smallest one and using completeness, $\sum_k\lvert\langle k\vert z\vert0\rangle\rvert^2 = \langle z^2\rangle = a_0^2$, gives an upper bound $\alpha\le\tfrac{16}{3} = 5.33$.

**Exact value (Dalgarno–Lewis).** Instead of summing, solve the first of equations (1.1) directly. In atomic units, with field strength $\tilde{\mathcal E}$,

$$
\big(\hat H_0 + \tfrac12\big)\psi^{(1)} = -\tilde{\mathcal E}\,r\cos\theta\;\psi_{100}
\quad\Longrightarrow\quad
\psi^{(1)} = -\tilde{\mathcal E}\,\Big(r + \frac{r^2}{2}\Big)\cos\theta\;\psi_{100},
$$

as is verified by substitution.

**Symbols**

- $\tilde{\mathcal E} = \mathcal E/(E_h/ea_0)$: field strength in atomic units (dimensionless).
- $\psi^{(1)}$: first-order correction to the ground-state wavefunction ($a_0^{-3/2}$); $\psi_{100} = \pi^{-1/2}e^{-r}$ is the unperturbed ground state and $-\tfrac12$ its energy in $E_h$.
- $r$, $\theta$: spherical coordinates of the electron, with $z = r\cos\theta$ along the field ($a_0$, rad).

Then, using $\langle\cos^2\theta\rangle = \tfrac13$, $\langle r^2\rangle = 3$ and $\langle r^3\rangle = \tfrac{15}{2}$,

$$
E^{(2)} = \langle\psi_{100}\vert\tilde{\mathcal E}\,r\cos\theta\vert\psi^{(1)}\rangle = -\tfrac13\tilde{\mathcal E}^2\Big(\langle r^2\rangle + \tfrac12\langle r^3\rangle\Big) = -\tfrac94\tilde{\mathcal E}^2
\quad\Longrightarrow\quad
\alpha = \tfrac92\,(4\pi\varepsilon_0)\,a_0^3 .
\tag{W2.2}
$$

**Numbers.** $\alpha/4\pi\varepsilon_0 = 0.667\ \text{Å}^3$, or $\alpha = 7.42\times10^{-41}\ \text{C}^2\text{m}^2\text{J}^{-1}$. In a strong laboratory field of $10^7$ V/m ($\tilde{\mathcal E} = 1.9\times10^{-5}$) the ground state shifts by $-2.3\times10^{-8}$ eV, or $-5.6$ MHz in frequency units. In the same field the linear Stark splitting of $n=2$ (Section 2.2) is $3e\mathcal Ea_0 = 1.6$ meV, or 384 GHz, nearly five orders of magnitude larger. The linear formula with coefficient $3ea_0$ requires $3e\mathcal Ea_0$ to exceed the fine-structure splitting of $n=2$ (45 $\mu$eV), that is $\mathcal E\gg3\times10^5$ V/m. In weaker fields $2P_{3/2}$ is no longer degenerate with the other levels on the scale of the perturbation and responds quadratically, while $2S_{1/2}$ and $2P_{1/2}$, separated only by the Lamb shift (4.4 $\mu$eV), keep a linear effect with a reduced coefficient until $\mathcal E\lesssim3\times10^4$ V/m; below that the response of every $n=2$ level is quadratic (Problem 3).

### Example 3. The van der Waals interaction between two hydrogen atoms

Two ground-state hydrogen atoms are separated by $R\gg a_0$ along $z$. Each is neutral and spherical, so the leading interaction is between their fluctuating dipoles:

$$
\hat V = \frac{e^2}{4\pi\varepsilon_0R^3}\big(x_1x_2 + y_1y_2 - 2z_1z_2\big) .
\tag{W3.1}
$$

**Symbols**

- $(x_i,y_i,z_i)$: position of electron $i$ relative to its own proton (m); $R$: distance between the protons (m).

*First order:* $\langle\hat V\rangle = 0$, since $\langle x_i\rangle = 0$ in a spherical state. *Second order:* by (1.4) the shift is negative and proportional to $\hat V^2$,

$$
E^{(2)} = -\frac{C_6}{R^6}, \qquad C_6 = \sum_{k_1,k_2\neq0}\frac{\lvert\langle k_1k_2\vert(x_1x_2+y_1y_2-2z_1z_2)\vert00\rangle\rvert^2}{E_{k_1}+E_{k_2}-2E_1} \quad\text{(atomic units)}.
\tag{W3.2}
$$

**Symbols**

- $C_6$: dispersion coefficient ($E_ha_0^6$ in atomic units).

Both atoms must be excited, because $\langle k\vert x\vert1s\rangle$ vanishes for $k=1s$. Every denominator is therefore at least $2\times\tfrac38 = \tfrac34E_h$. Closure with this smallest denominator gives an upper bound, using $\langle(x_1x_2+y_1y_2-2z_1z_2)^2\rangle = \langle x^2\rangle^2 + \langle y^2\rangle^2 + 4\langle z^2\rangle^2 = 6a_0^4$:

$$
C_6\le\frac{6}{3/4} = 8 .
$$

A variational trial function $\psi_0(1+A\hat V)$, minimised over $A$, gives $E\le-\langle\hat V^2\rangle^2/\langle\hat V(\hat H_0-E_0)\hat V\rangle = -6/R^6$, hence $C_6\ge6$. The accurate value is $C_6 = 6.499\,E_ha_0^6$. At $R = 8a_0$ (4.2 Å) the attraction is $2.5\times10^{-5}E_h = 0.67$ meV, about $k_B\times8$ K.

The physics is in the structure of (W3.2). No static moments are involved: the interaction arises from correlated zero-point fluctuations of the two dipoles, it is always attractive between ground-state atoms because $E_0^{(2)}\le0$, and it scales as $\alpha_1\alpha_2$ times an excitation energy (London's formula, Problem 13). At separations beyond the wavelength of the dominant transitions, retardation changes $R^{-6}$ to $R^{-7}$ (Casimir and Polder; [Module 19](../19-free-quantum-fields/README.md)).

### Example 4. $\mathrm H_2^+$ and the chemical bond

One electron and two protons a fixed distance $R$ apart: the electronic problem (6.1) in its simplest form. Take as trial function the sum of $1s$ orbitals centred on the two protons A and B (LCAO), $\psi_+ = \phi_A+\phi_B$ with $\phi = (\zeta^3/\pi)^{1/2}e^{-\zeta r}$ in atomic units. The Rayleigh quotient is

$$
E_+(R) = \frac{H_{AA}+H_{AB}}{1+S}, \qquad S = \langle\phi_A\vert\phi_B\rangle = e^{-w}\big(1+w+\tfrac13w^2\big), \quad w = \zeta R,
\tag{W4.1}
$$

with $H_{AA} = \tfrac12\zeta^2 - \zeta - \zeta\big[\tfrac1w - e^{-2w}(1+\tfrac1w)\big] + \tfrac1R$ and $H_{AB} = -\tfrac12\zeta^2S + (\zeta-2)\,\zeta e^{-w}(1+w) + \tfrac SR$.

**Symbols**

- $\phi_A$, $\phi_B$: normalised $1s$ orbitals with exponent $\zeta$ centred on protons A and B; $r$ is the distance from the orbital's own proton ($a_0$).
- $E_+(R)$: variational energy of the symmetric (bonding) combination at internuclear distance $R$ ($E_h$; $R$ in $a_0$).
- $w = \zeta R$: internuclear distance in units of the orbital's decay length (dimensionless).
- $S$: overlap integral (dimensionless); $H_{AA}$, $H_{AB}$: diagonal and off-diagonal matrix elements of $\hat H_{\rm el}$ including the proton repulsion $1/R$ ($E_h$).

Results from script 03, with the dissociation limit $\mathrm H(1s)+\mathrm p$ at $-0.5\,E_h$:

| Trial function | $R_e$ ($a_0$) | $E_{\min}$ ($E_h$) | $D_e$ (eV) |
|---|---|---|---|
| LCAO, $\zeta = 1$ | 2.49 | $-0.5648$ | 1.76 |
| LCAO, $\zeta$ optimised ($\zeta = 1.238$ at $R_e$) | 2.00 | $-0.5865$ | 2.35 |
| Rayleigh–Ritz in spheroidal coordinates (converged) | 1.997 | $-0.6026$ | 2.79 |

The antisymmetric combination $\phi_A-\phi_B$ is repulsive at all $R$ in this approximation. (The exact antibonding curve is repulsive too, apart from a very shallow well at $R\approx12.5\,a_0$, some $6\times10^{-5}E_h$ deep, produced by the polarisation of the atom by the distant proton, which a single $1s$ orbital cannot describe.) Three lessons. The crudest function already binds, because the off-diagonal element $H_{AB}$ (a tunnelling amplitude between two wells, in the language of Section 5.5) splits the degenerate pair $\phi_A$, $\phi_B$ exactly as in (2.4). Allowing the orbitals to contract ($\zeta>1$) recovers more than half of the missing energy and the correct bond length; at the optimum the virial theorem holds, $\langle\hat T\rangle = -E = 0.5865\,E_h$, so the bond forms with an *increase* of kinetic energy over the atom's $0.5\,E_h$ and a larger decrease of potential energy. And the converged curve, used as the potential in (6.3), gives $\hbar\omega_e = 2325\ \text{cm}^{-1}$ against the spectroscopic $2322\ \text{cm}^{-1}$.

### Example 5. Alpha decay as WKB tunnelling

An $\alpha$ particle of energy $Q$ inside a nucleus faces the Coulomb barrier $V(r) = 2Z_de^2/(4\pi\varepsilon_0r)$ outside the nuclear radius $R_N$. The outer turning point is $b = 2Z_de^2/(4\pi\varepsilon_0Q)$, and the barrier integral of Section 5.5 can be done in closed form:

$$
\gamma = \frac1\hbar\int_{R_N}^{b}\sqrt{2\mu\Big(\frac{2Z_de^2}{4\pi\varepsilon_0r} - Q\Big)}\,dr = \frac{b\sqrt{2\mu Q}}{\hbar}\Big[\arccos\sqrt{x} - \sqrt{x(1-x)}\Big], \qquad x = \frac{R_N}{b} .
\tag{W5.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $Z_d$ | charge number of the daughter nucleus | dimensionless |
| $Q$ | kinetic energy released | J (quoted in MeV) |
| $\mu$ | reduced mass of $\alpha$ and daughter | kg |
| $R_N$ | nuclear radius, here $1.2\,(A_d^{1/3}+4^{1/3})$ fm with $A_d$ the daughter mass number | m |

The decay rate follows from (5.9) with attempt frequency $v/2R_N$, $v = \sqrt{2Q/\mu}$.

| Nuclide | $Q$ (MeV) | $R_N$ (fm) | $b$ (fm) | $2\gamma$ | $t_{1/2}$ predicted | $t_{1/2}$ measured |
|---|---|---|---|---|---|---|
| ${}^{238}$U | 4.270 | 9.30 | 60.7 | 88.0 | $1.5\times10^{17}$ s | $1.41\times10^{17}$ s ($4.47\times10^9$ yr) |
| ${}^{212}$Po | 8.954 | 9.01 | 26.4 | 32.3 | $6\times10^{-8}$ s | $3.0\times10^{-7}$ s |

A factor of two in energy changes the half-life by 24 orders of magnitude, and a one-line WKB estimate with a schematic nuclear radius reproduces both ends to within a factor of five. The near-perfect agreement for ${}^{238}$U is partly luck: the prefactor is uncertain by an order of magnitude or more (the same recipe, with $Q = 5.407$ MeV, underestimates the 138-day half-life of ${}^{210}$Po forty-fold). The exponent is not uncertain. This is the quantitative basis of the Geiger–Nuttall law, and of the fact that the uranium–lead geochronometer runs on a tunnelling probability of $e^{-88}$.

## Applications

**Normal-mode seismology.** Section 2.4 is the working theory of the field. Singlet frequencies of the gravest multiplets, resolved in superconducting-gravimeter and long-period seismometer records after the largest earthquakes (Peru 2001, Sumatra–Andaman 2004), are inverted through the splitting matrix (2.7) for even-degree structure of the mantle and core and for the density of the deep Earth. Rayleigh's principle supplies the kernels. Mode coupling beyond the isolated-multiplet approximation is quasi-degenerate perturbation theory, or full Rayleigh–Ritz.

**Optical clocks and the quadratic Stark effect.** Thermal radiation at 300 K has an rms electric field of about 830 V/m. Acting on the differential polarisability of the two clock states, it shifts the 429 THz strontium lattice-clock transition by $-2.28$ Hz, a fractional shift of $5\times10^{-15}$. That is nearly four orders of magnitude larger than the systematic uncertainty of the best clocks, which by 2024–25 was below $10^{-18}$ ($8.1\times10^{-19}$ for the JILA strontium lattice clock in 2024, $5.5\times10^{-19}$ for the NIST aluminium-ion clock in 2025). The shift must therefore be known to about a part in $10^4$, which requires the polarisabilities to that accuracy (Middelmann et al., 2012) and, because the shift scales as $T^4$, the temperature of the atoms' surroundings to about ten millikelvin. This is second-order perturbation theory (W2.1) as a metrological systematic. [Module 17](../17-quantum-metrology-sensing/README.md) takes up the clocks and their use in chronometric geodesy.

**Tunnelling devices and measurements.** In the scanning tunnelling microscope (Binnig and Rohrer, 1981) the current through the vacuum gap falls as $e^{-2\kappa d}$ with $\kappa = \sqrt{2m_eW}/\hbar\approx1.1\ \text{Å}^{-1}$ for a work function $W = 4.5$ eV, a factor of nearly nine per ångström, which is the source of its sub-atomic vertical resolution. Field emission (Problem 8), $\alpha$ decay (Worked Example 5) and thermonuclear fusion rates in stars are the same integral. The 23.87 GHz inversion line of ammonia, the transition of the first maser (1954), is a double-well tunnelling splitting.

**Gravitational quantum states.** Ultracold neutrons bouncing on a horizontal mirror occupy the Airy-function states of the linear potential $m_ngz$. Nesvizhevsky et al. (2002) observed that neutrons are not transmitted through a slit narrower than about 15 $\mu$m, the height of the lowest state, whose energy is 1.41 peV. Bohr–Sommerfeld with one hard wall reproduces the levels to better than 1% (script 02).

**Ab initio mineral physics.** The standard computational route to the properties of minerals at deep-Earth conditions combines everything in this module. Born–Oppenheimer separates electrons from nuclei; the electronic ground state at fixed nuclei is found variationally (density functional theory, [Module 11](../11-identical-particles/README.md)); forces and stresses come from the Hellmann–Feynman theorem; phonon frequencies come from second-order perturbation theory in the nuclear displacements (density functional perturbation theory); and free energies follow in the quasi-harmonic approximation. The prediction and discovery in 2004 of the post-perovskite phase of $\mathrm{MgSiO_3}$ near 125 GPa and 2500 K, conditions of the D″ layer, was made by experiment (Murakami et al.) and by this kind of calculation (Oganov and Ono) within months of each other. Dispersion forces (Worked Example 3) are absent from the standard local functionals and must be added for layered minerals. Quantum Monte Carlo, which applies the variational principle with explicitly correlated trial functions of the Hylleraas type, is used where density functionals are not accurate enough.

**Isotope geochemistry.** Because isotopologues share a Born–Oppenheimer surface, equilibrium isotope fractionation between phases is a difference of vibrational zero-point and thermal free energies, computable from the phonon spectra. Palaeothermometry with oxygen isotopes rests on it.

## Computational lab

Run each script from the repository root, for example `.venv/bin/python modules/07-approximation-methods/code/01_anharmonic_series_divergence.py`. Every script asserts its results against analytic or independently computed values.

**`01_anharmonic_series_divergence.py`** computes the coefficients $\epsilon_n$ of (7.1) exactly to order 60 with a Bender–Wu recursion in rational arithmetic, checks the first four against (7.2) and the sixtieth against (7.3), compares partial sums with energies from matrix diagonalisation, and Borel-sums the series by (7.6).

![Divergence of the anharmonic-oscillator perturbation series, the large-order law, and Borel summation](figures/anharmonic_divergence.png)

*Left:* error of the $N$-term partial sum. Each curve falls, bottoms out near $N = 1/(3g)$ (dotted lines) at an error close to $e^{-1/(3g)}$, then rises without limit. *Centre:* exact coefficients divided by the leading Bender–Wu form, with the $1/n$ correction. *Right:* error of the Borel sum against the number of coefficients used; the same numbers that produce the left panel determine the energy to $10^{-7}$ at $g=1$. Try: change the perturbation to $gx^6$ (the recursion generalises; the growth becomes $(2n)!$); compute the first excited state by starting the recursion from $x\,e^{-x^2/2}$ (Problem 11).

**`02_wkb_quantisation_tunnelling_rays.py`** tests Section 5 on real systems.

![WKB energies, wavefunction, tunnelling and toroidal modes against exact results](figures/wkb_vs_exact.png)

*A:* relative error of Bohr–Sommerfeld energies for the quartic oscillator and for the neutron bouncer; the script also verifies that (5.7) is exact for a Morse model of $\mathrm H_2$ and, with the Langer correction, for hydrogen. *B:* the $n=12$ oscillator eigenfunction. The WKB form (5.3) is indistinguishable from the exact function except within a few $l_A$ of the turning point, where it diverges; the uniform Airy approximation is accurate throughout. *C:* transmission through an Eckart barrier for an electron, exact against (5.8) and the Kemble form; the offset between exact and WKB curves is the $O(\hbar)$ prefactor error, smaller for the wider barrier. For the 1 nm barrier the Kemble form stays within 15% of the exact transmission at every energy up to the barrier top, where the bare $e^{-2\gamma}$ overshoots by more than 50%. *D:* error of the ray-theoretical eigenfrequencies (5.10) of the toroidal modes of a uniform sphere, with (dashed) and without (solid) the first correction for the free-surface boundary condition. Try: replace the uniform sphere by a two-layer model and watch (5.10) fail for rays that graze the discontinuity.

**`03_variational_helium_h2plus.py`** reproduces Worked Examples 1 and 4: helium with one parameter and with Hylleraas bases of up to 34 terms (all integrals in closed form), $\mathrm H^-$, and the $\mathrm H_2^+$ potential curves from LCAO and from a converged Rayleigh–Ritz calculation in spheroidal coordinates.

![Variational convergence for helium and potential curves of the hydrogen molecular ion](figures/variational_helium_h2plus.png)

*Left:* the Rayleigh–Ritz bound decreases monotonically towards the exact energy, as the Hylleraas–Undheim–MacDonald theorem requires. *Right:* Born–Oppenheimer curves of $\mathrm H_2^+$. Try: remove all basis functions containing $u$ and see the helium energy stall at the radial limit near $-2.879\,E_h$; compute $D_0$ for $\mathrm H_2^+$ and $\mathrm D_2^+$ from the curve.

**`04_multiplet_splitting.py`** is degenerate perturbation theory for an $\ell=2$ multiplet of a particle on a sphere, perturbed by rotation-like, ellipticity-like and random aspherical terms, compared with exact diagonalisation.

![Splitting of an l = 2 multiplet: level diagram, error scaling, and odd-degree structure](figures/multiplet_splitting.png)

*Left:* the quintet under successive perturbations. Rotation alone gives the equally spaced Zeeman pattern; an axisymmetric degree-2 term adds a shift proportional to $m^2$. *Centre:* the errors of (2.2) and (2.3) scale as $\epsilon^2$ and $\epsilon^3$. *Right:* structure of odd degree produces no first-order splitting; what remains is second order and is given by (2.3). The script also evaluates (2.6) for ${}_0S_2$. Try: move a second multiplet close to the first by changing $\hat H_0$ and observe the breakdown of the isolated-multiplet approximation and its repair by (2.4).

## Common pitfalls

- **"Small perturbation" is not a property of $\hat V$ alone.** The criterion is $\lvert V_{kn}\rvert\ll\lvert E_n^{(0)}-E_k^{(0)}\rvert$. Near-degenerate levels must be treated as degenerate.
- **Using (1.2) in an arbitrary basis of a degenerate level.** The diagonal elements of $W$ are the first-order shifts only in the basis that diagonalises $W$. Find a symmetry operator that commutes with $\hat V$, or diagonalise.
- **Treating a variational energy as a measure of wavefunction quality.** The energy error is second order in the wavefunction error; other expectation values are first order. A function with an excellent energy can have a poor dipole moment or density at the nucleus.
- **Expecting truncated perturbation theory to bound the energy.** Only $E^{(0)}+E^{(1)}$ is an upper bound. Helium through second order lies below the exact value.
- **Applying the connection formulas in the wrong direction,** or to a turning point that is not isolated. If two turning points are within a few $l_A$ of each other (energy near a barrier top or a well bottom) use a parabolic, not a linear, comparison equation.
- **Forgetting the reflection phases.** $\oint p\,dx = nh$ is the old quantum theory and is wrong by the Maslov term; hard walls and soft turning points contribute differently. Forgetting the Langer replacement in radial problems is the same error.
- **Carrying seismological signs across unchanged.** Time dependence $e^{-i\omega t}$ here against $e^{+i\omega t}$ in much of the mode literature changes the sign of $m$ in (2.6) and of every caustic phase.
- **Reading a few decreasing terms as evidence of convergence.** Terms of an asymptotic series decrease until order $n^*$. Adding more terms beyond that makes the answer worse.
- **Identifying "Born–Oppenheimer" with "nuclei are classical".** The approximation separates the motions. The nuclei are still quantum on the electronic surface: zero-point energy, tunnelling of protons and isotope effects are all within it.

## Summary

| Equation | Meaning |
|---|---|
| $E_n^{(1)} = \langle n^{(0)}\vert\hat V\vert n^{(0)}\rangle$ (1.2) | First-order shift is the expectation value of the perturbation |
| $E_n^{(2)} = \sum_{k\ne n}\lvert V_{kn}\rvert^2/(E_n^{(0)}-E_k^{(0)})$ (1.4) | Second order: level repulsion; negative for the ground state |
| $\sum_bW_{ab}c_b = E^{(1)}c_a$ (2.2) | Degenerate level: diagonalise the perturbation in the degenerate subspace |
| $\hat H_{\rm eff} = E^{(0)}\hat P + \hat P\hat V\hat P + \sum_{k\notin\mathcal D}\hat P\hat V\lvert k\rangle\langle k\rvert\hat V\hat P/(E^{(0)}-E_k)$ (2.3) | Second-order effective Hamiltonian in the subspace |
| $E_\pm = \bar E\pm\sqrt{\tfrac14\Delta^2+\lvert V_{ab}\rvert^2}$ (2.4) | Two-level avoided crossing; $\bar E$ mean, $\Delta$ difference of the two levels |
| $\omega_m = \omega_0 - m\beta\Omega$ (2.6) | Coriolis splitting of a normal-mode multiplet, a Zeeman effect |
| $dE_n/d\lambda = \langle\partial\hat H/\partial\lambda\rangle$ (3.1) | Hellmann–Feynman: forces and sensitivity kernels from the unperturbed state |
| $E[\psi] = \langle\psi\vert\hat H\vert\psi\rangle/\langle\psi\vert\psi\rangle\ge E_0$ (4.1) | Variational principle; Rayleigh's principle |
| $\sum_j(H_{ij}-ES_{ij})c_j = 0$ (4.3) | Rayleigh–Ritz generalised eigenproblem; monotonic upper bounds |
| $\psi\simeq Cp^{-1/2}\exp(\pm\tfrac i\hbar\int p\,dx)$ (5.3) | WKB: eikonal phase and transport amplitude |
| $\hbar m\lvert V'\rvert/\lvert p\rvert^3\ll1$ (5.5) | WKB validity; fails at turning points (caustics) |
| $\tfrac1\hbar\int_{x_1}^{x_2}p\,dx = (n+\tfrac\mu4)\pi$ (5.7) | Bohr–Sommerfeld with Maslov index $\mu$ |
| $T\simeq e^{-2\gamma}$, $\gamma = \tfrac1\hbar\int_a^b\lvert p\rvert dx$ (5.8) | Tunnelling probability |
| $\omega\,\tau(p_{\rm ray}) = 2\pi(n+\tfrac14)$, $\omega p_{\rm ray} = \ell+\tfrac12$ (5.10) | Mode–ray duality for a sphere with a free surface |
| $[\hat T_N + E_j(\mathbf R)]\chi = E\chi$ (6.3) | Born–Oppenheimer: electronic eigenvalue is the nuclear potential |
| $\epsilon_n\sim(-1)^{n+1}\sqrt6\,\pi^{-3/2}3^n\Gamma(n+\tfrac12)$ (7.3) | Factorial divergence of the anharmonic-oscillator series |
| $n^*\approx1/(3g)$, error $\sim e^{-1/(3g)}$ (7.5) | Optimal truncation of an asymptotic series |
| $E_0 = \tfrac12+\int_0^\infty e^{-t}B(gt)\,dt$ (7.6) | Borel summation |

## Further reading

**Textbooks**

- J. J. Sakurai and J. Napolitano, *Modern Quantum Mechanics*, chapter 5 (approximation methods). Concise and at the level of this module.
- D. J. Griffiths and D. F. Schroeter, *Introduction to Quantum Mechanics*, 3rd edition, chapters 7–9 (perturbation theory, variational principle, WKB). More elementary, with many worked cases.
- L. D. Landau and E. M. Lifshitz, *Quantum Mechanics: Non-Relativistic Theory*, chapters VI (perturbation theory) and VII (the quasi-classical case). The classic treatment of WKB and connection formulas.
- C. M. Bender and S. A. Orszag, *Advanced Mathematical Methods for Scientists and Engineers*, the chapters on WKB theory and on the summation of series. The best account of asymptotics for a reader with your background.
- H. A. Bethe and E. E. Salpeter, *Quantum Mechanics of One- and Two-Electron Atoms*. The helium atom, the Stark effect and Hylleraas coordinates in full detail.
- F. A. Dahlen and J. Tromp, *Theoretical Global Seismology* (Princeton, 1998). Rayleigh's principle, perturbation theory, rotational and elliptical splitting, and mode–ray duality, in the seismological conventions.

**Papers**

- E. A. Hylleraas, Z. Phys. **54**, 347 (1929). The correlated variational calculation of helium.
- C. L. Pekeris, Phys. Rev. **115**, 1216 (1959). Helium to nine figures.
- M. Born and R. Oppenheimer, Ann. Phys. (Leipzig) **84**, 457 (1927).
- R. P. Feynman, "Forces in molecules", Phys. Rev. **56**, 340 (1939).
- F. J. Dyson, "Divergence of perturbation theory in quantum electrodynamics", Phys. Rev. **85**, 631 (1952). Two pages.
- C. M. Bender and T. T. Wu, "Anharmonic oscillator", Phys. Rev. **184**, 1231 (1969); "Anharmonic oscillator. II", Phys. Rev. D **7**, 1620 (1973).
- S. Graffi, V. Grecchi and B. Simon, Phys. Lett. B **32**, 631 (1970). Borel summability of the anharmonic oscillator.
- J. C. Le Guillou and J. Zinn-Justin (eds), *Large-Order Behaviour of Perturbation Theory* (North-Holland, 1990). Reprint volume with commentary.
- M. V. Berry and K. E. Mount, "Semiclassical approximations in wave mechanics", Rep. Prog. Phys. **35**, 315 (1972).
- G. Backus and F. Gilbert, "The rotational splitting of the free oscillations of the Earth", Proc. Natl Acad. Sci. USA **47**, 362 (1961).
- F. A. Dahlen, "The normal modes of a rotating, elliptical Earth", Geophys. J. R. Astron. Soc. **16**, 329 (1968).
- D. Giardini, X.-D. Li and J. H. Woodhouse, "Three-dimensional structure of the Earth from splitting in free-oscillation spectra", Nature **325**, 405 (1987).
- J. H. Woodhouse, D. Giardini and X.-D. Li, "Evidence for inner core anisotropy from free oscillations", Geophys. Res. Lett. **13**, 1549 (1986).
- S. Rosat, J. Hinderer and L. Rivera, Geophys. Res. Lett. **30**, 2111 (2003). The ${}_0S_2$ quintet in superconducting-gravimeter records.
- V. V. Nesvizhevsky et al., "Quantum states of neutrons in the Earth's gravitational field", Nature **415**, 297 (2002).
- T. Middelmann, S. Falke, C. Lisdat and U. Sterr, "High accuracy correction of blackbody radiation shift in an optical lattice clock", Phys. Rev. Lett. **109**, 263004 (2012); arXiv:1208.2848.
- M. Murakami et al., Science **304**, 855 (2004); A. R. Oganov and S. Ono, Nature **430**, 445 (2004). Post-perovskite $\mathrm{MgSiO_3}$.
