# Module 26: Topological phases

## Overview

Most phases of matter are told apart by a local order parameter and the symmetry it breaks. The phases in this module are told apart by integers that no local measurement can see: how many times a map from the Brillouin zone wraps a sphere, how many times a vector winds round the origin, how many ground states a system has on a torus. The integers cannot change unless the energy gap closes, so they survive disorder and smooth deformation and show up as exactly quantised responses. The Hall resistance of a two-dimensional electron gas is $h/(\nu e^2)$, with $\nu$ an integer or simple fraction, to parts in $10^{10}$ in samples whose disorder differs from device to device; that is why the SI has fixed $h$ and $e$ exactly since 2019.

The module applies the Berry phase of [Module 08](../08-time-dependent-dynamics/README.md) to Bloch bands, obtaining the Chern number and the integer quantum Hall effect (TKNN, Laughlin's gauge argument, edge states). The same machinery classifies the SSH chain, Chern insulators (Haldane, Qi–Wu–Zhang), $\mathbb{Z}_2$ topological insulators (Kane–Mele, BHZ) and Weyl semimetals. Interactions then give what band theory cannot: the fractional quantum Hall effect, anyons and topological order, with the toric code as solvable model and Chern–Simons theory as field theory. Kitaev's chain explains Majorana zero modes and why their observation is still contested in 2026; the Haldane spin chain shows topology protected by symmetry. The last section needs no $\hbar$: topological photonic and mechanical lattices, and equatorial Kelvin and Yanai waves, whose existence follows from a Chern number of 2.

*Units.* Modules 18–30 normally use natural units. This module works instead in SI with $\hbar$ and $e>0$ explicit, because its measurable content is quantisation in units of $e^2/h$; the electron charge is $-e$. Lattice models use energies in units of a hopping amplitude and wavenumbers in units of $1/a$.

**Prerequisites.** [Module 08](../08-time-dependent-dynamics/README.md) (adiabatic theorem, Berry phase, the discrete formula 7.3), [Module 25](../25-many-body/README.md) (lattice models, Bogoliubov–de Gennes, matrix-product states), [Module 06](../06-central-potentials-hydrogen/README.md) §9 (Landau levels, Aharonov–Bohm), [Module 03](../03-one-dimensional-systems/README.md) (Bloch bands). Section 8 uses the stabiliser formalism of [Module 16](../16-quantum-computation/README.md) and the gauge-theory language of [Module 23](../23-gauge-theories/README.md); topological entanglement entropy is in [Module 27](../27-entanglement-in-field-theory/README.md).

**Learning objectives.** After working through this module you will be able to:

- compute Berry curvatures and Chern numbers analytically for two-band models and numerically by the Fukui–Hatsugai–Suzuki method;
- derive the quantised Hall conductance three ways (TKNN, flux insertion, edge counting), explain why plateaus need disorder, and read Hall conductances off the Hofstadter butterfly;
- find the invariants and end states of the SSH and Kitaev chains and name the symmetry that protects each;
- evaluate the $\mathbb{Z}_2$ invariant from parity eigenvalues and explain the HgTe quantum-well transition;
- derive the charge and statistics of Laughlin quasiparticles and the ground-state degeneracy of the toric code, and say what the 2020 anyon experiments measured;
- assess claims about Majorana zero modes and fractional Chern insulators against the experimental record as of 2026;
- show that equatorial Kelvin and Yanai waves are the two topological interface modes of the rotating shallow-water equations, and compute them for the Pacific.

## Bridge from wave physics

Sections 1–6 and 12 concern the eigenvectors of a Hermitian matrix that depends on parameters, so they apply to any linear wave field: the Bloch Hamiltonian $H(\mathbf{k})$ is the dispersion matrix of a periodic medium. A geophysicist knows the eigenvalues (dispersion curves, band gaps of layered media). Topology concerns how the polarisation of a mode twists as $\mathbf{k}$ moves through the Brillouin zone. The Berry phase is the holonomy behind Rytov's rotation of S-wave polarisation along a twisted ray (Module 08, §7.4), with $\mathbf{k}$ as the path. A Chern number counts how often the polarisation field is forced to twist over the zone, and the bulk-boundary correspondence says an interface between media whose Chern numbers differ by $n$ carries $n$ one-way guided modes. Love and Rayleigh waves are guided by interfaces too, but nothing forces them to exist or forbids backscattering; a chiral topological mode exists because of an integer and cannot backscatter.

The map is exact for the rotating shallow-water equations of Section 12. It fails in three places. Electrons fill bands up to a Fermi level, so a filled band's Chern number becomes a *response* quantised in units of $e^2/h$; a classical wave field has no Fermi level and no quantised response, only a count of interface modes. Classical time reversal squares to $+1$, so bosonic waves have no Kramers protection, and most time-reversal-invariant "topological" acoustic and photonic designs are protected only by lattice symmetries. And Sections 7–10 concern interacting many-body states with no linear-wave counterpart.

## 1. Berry phase in Bloch bands

### 1.1 Berry connection and curvature

Bloch eigenstates $\psi_{n\mathbf{k}}(\mathbf{r}) = e^{i\mathbf{k}\cdot\mathbf{r}}u_{n\mathbf{k}}(\mathbf{r})$ have cell-periodic parts that are eigenvectors of the Bloch Hamiltonian

$$
\hat H(\mathbf{k}) = e^{-i\mathbf{k}\cdot\hat{\mathbf{r}}}\,\hat H\,e^{i\mathbf{k}\cdot\hat{\mathbf{r}}},
\qquad
\hat H(\mathbf{k})\,\lvert u_{n\mathbf{k}}\rangle = E_n(\mathbf{k})\,\lvert u_{n\mathbf{k}}\rangle .
\tag{1.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $n$ | band index | dimensionless |
| $\mathbf{k}$ | crystal momentum (wavevector) in the Brillouin zone (BZ) | $\text{m}^{-1}$ |
| $u_{n\mathbf{k}}(\mathbf{r})$ | cell-periodic part of the Bloch function | $\text{m}^{-d/2}$ |
| $\hat H(\mathbf{k})$ | Bloch Hamiltonian on functions periodic in one cell (a finite matrix in a tight-binding model) | J |
| $E_n(\mathbf{k})$ | band energy | J |

Every $\hat H(\mathbf{k})$ acts on the *same* space, so $\mathbf{k}$ is a parameter in Module 08's sense and the BZ is a closed parameter space (a torus in 2D). The Berry connection and curvature of band $n$ are

$$
\mathbf{A}_n(\mathbf{k}) = i\,\langle u_{n\mathbf{k}}\vert\nabla_{\mathbf{k}}u_{n\mathbf{k}}\rangle,
\qquad
\Omega_n(\mathbf{k}) = \partial_{k_x}A_{n,y}-\partial_{k_y}A_{n,x}
= -2\,\operatorname{Im}\langle\partial_{k_x}u_{n}\vert\partial_{k_y}u_{n}\rangle .
\tag{1.2}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\mathbf{A}_n(\mathbf{k})$ | Berry connection of band $n$ (Module 08 eq. 7.1 with $\mathbf{R}\to\mathbf{k}$) | m |
| $\Omega_n(\mathbf{k})$ | Berry curvature, the $z$ component of $\nabla_{\mathbf{k}}\times\mathbf{A}_n$ in two dimensions | $\text{m}^2$ |

Under $\lvert u_{n\mathbf{k}}\rangle\to e^{i\chi(\mathbf{k})}\lvert u_{n\mathbf{k}}\rangle$ the connection shifts by $-\nabla_{\mathbf{k}}\chi$ and $\Omega_n$ is unchanged. Inserting a complete set of states turns $\Omega_n$ into Module 08's eq. (7.2): curvature is concentrated where bands nearly touch.

### 1.2 The Chern number

$$
C_n = \frac{1}{2\pi}\int_{\text{BZ}}\Omega_n(\mathbf{k})\,d^2k \;\in\;\mathbb{Z}.
\tag{1.3}
$$

**Symbols**

- $C_n$: first Chern number of band $n$ (dimensionless integer), defined when band $n$ is separated by gaps from its neighbours everywhere in the BZ.

If a smooth, single-valued phase convention existed over the whole torus, Stokes' theorem would give $\int\Omega\,d^2k = 0$, because the torus has no boundary. A non-zero $C_n$ is an *obstruction* to such a gauge. Cover the BZ by two patches with smooth gauges related on their common boundary by $\lvert u^{II}\rangle = e^{i\chi}\lvert u^{I}\rangle$; Stokes on each patch gives $\int\Omega\,d^2k = \oint\nabla\chi\cdot d\mathbf{k}$, and single-valuedness of $e^{i\chi}$ makes this $2\pi\times$integer. This is Dirac's monopole quantisation, and the monopole is the simplest case: a spin-½ in a field $\mathbf{d}$ ranging over a sphere around $\mathbf{d}=0$ has $C=\mp1$ for the upper and lower states (Module 08, eq. 7.5). Every two-band model reduces to it:

$$
\hat H(\mathbf{k}) = d_0(\mathbf{k})\,\mathbb{1}+\mathbf{d}(\mathbf{k})\cdot\boldsymbol\sigma,
\qquad
E_\pm = d_0\pm\lvert\mathbf{d}\rvert,
\qquad
\Omega_\mp(\mathbf{k}) = \pm\frac12\,\hat{\mathbf{d}}\cdot\bigl(\partial_{k_x}\hat{\mathbf{d}}\times\partial_{k_y}\hat{\mathbf{d}}\bigr).
\tag{1.4}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $d_0(\mathbf{k})$, $\mathbf{d}(\mathbf{k})$ | coefficients of the identity and of the Pauli matrices $\boldsymbol\sigma$ (acting on an orbital or sublattice index, not necessarily spin) | J |
| $\hat{\mathbf{d}} = \mathbf{d}/\lvert\mathbf{d}\rvert$ | unit vector on the sphere | dimensionless |
| $\Omega_-$, $\Omega_+$ | curvature of the lower and upper band | $\text{m}^2$ |

The lower band's curvature is half the solid angle swept by $\hat{\mathbf{d}}$ per unit area of $\mathbf{k}$, so $C_- = -C_+$ is the number of times $\mathbf{k}\mapsto\hat{\mathbf{d}}(\mathbf{k})$ covers the sphere: its degree. To compute a degree, pick a point on the sphere, find its preimages, and add $\pm1$ according to whether the map preserves orientation there (Section 4). Near a generic band touching, $\mathbf{d}\approx(v\,\delta k_x, v\,\delta k_y, m)$, a two-dimensional Dirac point contributing $\pm\tfrac12\operatorname{sgn}(m)$ to $C_-$, so $C_-$ jumps by $\pm1$ when $m$ changes sign. Integers change only where gaps close; that is all "topological protection" means.

**Symmetries.** Time reversal maps $\mathbf{k}\to-\mathbf{k}$ and complex-conjugates, so $\Omega_n(-\mathbf{k}) = -\Omega_n(\mathbf{k})$ and every Chern number vanishes; inversion gives $\Omega_n(-\mathbf{k}) = \Omega_n(\mathbf{k})$. A Chern number needs broken time reversal: a magnetic field, magnetic order, or (Section 12) the Earth's rotation.

### 1.3 Anomalous velocity and the Hall conductance

Drive a wave packet in band $n$ with a weak uniform force, $\hbar\dot{\mathbf{k}} = Q\mathbf{E}$. First-order adiabatic perturbation theory (Module 08, §4.2) mixes in the other bands, $\lvert u_n\rangle - i\hbar\sum_{m\ne n}\lvert u_m\rangle\langle u_m\vert\partial_t u_n\rangle/(E_n-E_m)$. The expectation value of the velocity operator $\hbar^{-1}\nabla_{\mathbf{k}}\hat H(\mathbf{k})$ in this state, using $\langle u_m\vert\nabla\hat H\vert u_n\rangle = (E_n-E_m)\langle u_m\vert\nabla u_n\rangle$, is

$$
\dot{\mathbf{r}} = \frac{1}{\hbar}\nabla_{\mathbf{k}}E_n(\mathbf{k})-\dot{\mathbf{k}}\times\Omega_n(\mathbf{k})\,\hat{\mathbf{z}} .
\tag{1.5}
$$

**Symbols**

- $\dot{\mathbf{r}}$: velocity of the wave-packet centre (m/s); $Q$: carrier charge (C), $-e$ for an electron; $\mathbf{E}$: electric field (V/m).

The *anomalous velocity* is perpendicular to the force, with $\Omega$ acting as a magnetic field in $\mathbf{k}$ space (Xiao, Chang and Niu 2010, §III). For a filled band the first term integrates to zero. With $\mathbf{E} = E\hat{\mathbf{x}}$, $j_y = Q\sum_n\int\dot y\,d^2k/(2\pi)^2 = (Q^2/h)\bigl(\sum_n C_n\bigr)E$, so

$$
\sigma_{xy} = -\frac{Q^2}{h}\sum_{n\ \text{filled}}C_n ,
\qquad
\sigma_{yx} = -\sigma_{xy} .
\tag{1.6}
$$

**Symbols**

- $\sigma_{xy}$: Hall conductivity, defined by $j_x = \sigma_{xy}E_y$ (in two dimensions it has units of conductance, S); $h = 2\pi\hbar$.

This is the TKNN formula (Thouless, Kohmoto, Nightingale and den Nijs 1982), derived there from the Kubo formula. Its sign is independent of the sign of $Q$ but depends on conventions for $\mathbf{A}$, orientation and $\sigma_{xy}$ that differ between texts. Here a $C=+1$ band of electrons in $\mathbf{B} = B\hat{\mathbf{z}}$, $B>0$, gives $\sigma_{xy} = -e^2/h$, agreeing with the classical drift $\mathbf{E}\times\mathbf{B}/B^2$; script 03 confirms the sign independently through Streda's formula. A filled band of fermions with $C\ne0$ is a *Chern insulator*.

### 1.4 Chern numbers on a grid

A naive discretisation of (1.2) needs a smooth gauge, which does not exist when $C\ne0$. Fukui, Hatsugai and Suzuki (2005) used instead Module 08's gauge-invariant product (7.3) round each plaquette of a grid:

$$
U_\mu(\mathbf{k}) = \langle u_{n\mathbf{k}}\vert u_{n,\mathbf{k}+\delta_\mu}\rangle,
\qquad
F(\mathbf{k}) = -\arg\Bigl[U_1(\mathbf{k})\,U_2(\mathbf{k}+\delta_1)\,U_1(\mathbf{k}+\delta_2)^{*}\,U_2(\mathbf{k})^{*}\Bigr]\in(-\pi,\pi],
\qquad
C_n = \frac{1}{2\pi}\sum_{\text{plaquettes}}F .
\tag{1.7}
$$

**Symbols**

- $\delta_1$, $\delta_2$: grid steps along the two reciprocal-lattice directions ($\text{m}^{-1}$); $U_\mu$: overlap of eigenvectors at neighbouring grid points (complex, dimensionless); $F$: Berry flux through one plaquette (rad).

Arbitrary eigenvector phases cancel in each product, and on the closed torus every link appears twice with opposite orientation, so $\sum F$ is $2\pi$ times an integer on *any* grid, equal to the true $C_n$ once each plaquette's flux is below $\pi$. Script 01 gets $C=-1$ to 12 digits on a $6\times6$ grid for the Qi–Wu–Zhang model, where a Riemann sum of (1.4) is off by 6.5%.

## 2. The integer quantum Hall effect

### 2.1 The experiment and the naive explanation

Von Klitzing, Dorda and Pepper (1980) measured the Hall voltage of a silicon MOSFET inversion layer at 1.5 K and 18 T while sweeping the gate voltage. Where the classical Hall resistance $B/(n_se)$ would rise smoothly, they found plateaus with

$$
R_{xy} = \frac{V_H}{I} = \frac{h}{\nu e^2},\qquad R_{xx} = 0,\qquad \nu = 1,2,3,\dots
\tag{2.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $R_{xy}$ | Hall resistance: transverse voltage $V_H$ divided by current $I$ | Ω |
| $R_{xx}$ | longitudinal resistance | Ω |
| $n_s$ | areal density of the two-dimensional electron gas (2DEG) | $\text{m}^{-2}$ |
| $\nu$ | filling factor on a plateau | dimensionless |

independent of sample, material and geometry. A conductivity tensor with $\sigma_{xx}=0$ inverts to $\rho_{xx}=0$, $\rho_{xy} = -1/\sigma_{xy}$: zero resistance accompanies zero longitudinal conductivity, a dissipationless state.

Landau levels (Module 06, §9.3) make the integer plausible. For charge $-e$ in $\mathbf{B} = B\hat{\mathbf{z}}$ each level holds $eB/h$ states per unit area, so $\nu = n_sh/(eB)$ levels are filled. In crossed fields every electron drifts at $\mathbf{E}\times\mathbf{B}/B^2$, giving $\sigma_{xy} = -n_se/B = -\nu e^2/h$. But that holds at any density: it gives quantisation at isolated densities, not plateaus.

### 2.2 Plateaus need disorder; Laughlin's argument explains their precision

Disorder broadens each Landau level. States in the tails are localised on equipotentials of the random potential; only states near the band centre extend across the sample. With the Fermi level among localised states, changing $n_s$ or $B$ fills states that carry no current, and $\sigma_{xy}$ stays fixed: plateaus *require* disorder. Why the plateau value is still exact needs a topological argument.

Laughlin (1981) bent the sample into an annulus and threaded a flux $\Phi(t)$ through the hole. A slow change of $\Phi$ induces an azimuthal EMF $-\dot\Phi$ and hence a radial Hall current $\sigma_{xy}\dot\Phi$ in magnitude. After one flux quantum $\Phi_0 = h/e$ the Hamiltonian is gauge-equivalent to the original (the spectrum of Module 06's eq. 9.10 is periodic in $\Phi$). If the bulk is gapped (localised states count, because their energies return to themselves) and the ground state is unique, the only possible net effect is that an integer number $p$ of electrons has moved from one edge to the other:

$$
\lvert\sigma_{xy}\rvert\,\Phi_0 = p\,e
\quad\Longrightarrow\quad
\lvert\sigma_{xy}\rvert = p\,\frac{e^2}{h}.
\tag{2.2}
$$

**Symbols**

- $\Phi$: flux through the hole of the annulus (Wb); $\Phi_0 = h/e$: flux quantum (Wb); $p$: an integer.

(In the symmetric gauge, adding $\Phi_0$ moves each ring-shaped state outward to its neighbour's place, pushing one electron per filled level across.) The argument needs neither a clean sample nor non-interacting electrons. If the ground state is $q$-fold degenerate, $q$ flux quanta may be needed to return to it and $\sigma_{xy} = (p/q)e^2/h$ is allowed: the fractional effect (Section 7). Applied to a slowly modulated one-dimensional insulator, the same reasoning gives Thouless's quantised pump (1983; cold atoms, 2016).

### 2.3 Edge states

Near the sample edge the confining potential bends the Landau levels up through the Fermi level. A Landau-gauge state $e^{ik_yy}\phi(x-x_0)$, $x_0 = -\hbar k_y/(eB)$, has energy rising as $x_0$ approaches a wall, and group velocity $\hbar^{-1}\partial E/\partial k_y$ of opposite signs on opposite edges. Each filled level therefore contributes one *chiral* edge channel per edge. Each channel has conductance $e^2/h$ (Landauer–Büttiker); with the two edges at electrochemical potentials $\mu_L$ and $\mu_R$ set by the contacts they leave,

$$
I = \nu\,\frac{e}{h}\,(\mu_L-\mu_R),
\qquad
V_H = \frac{\mu_L-\mu_R}{e}
\quad\Longrightarrow\quad
R_{xy} = \frac{h}{\nu e^2}.
\tag{2.3}
$$

**Symbols**

- $\mu_L$, $\mu_R$: electrochemical potentials of the two edges (J).

To backscatter, an electron must cross the insulating bulk to the other edge, so $R_{xx}=0$. The number of chiral edge channels equals the sum of the Chern numbers of the filled bands, the **bulk-boundary correspondence** (Hatsugai 1993). Script 01 verifies it on a ribbon.

### 2.4 The Hofstadter butterfly

When the magnetic length is comparable to the lattice spacing, take a square lattice (spacing $a$, hopping $t$) with flux $\alpha$ flux quanta per plaquette. The Peierls substitution multiplies each hopping by $\exp(i\frac{Q}{\hbar}\int\mathbf{A}\cdot d\mathbf{l})$. In the Landau gauge a hop along $+y$ in column $m$ acquires phase $2\pi\alpha m$, and a Bloch wave $e^{ik_yna}\psi_m$ obeys Harper's equation

$$
-t\,(\psi_{m+1}+\psi_{m-1}) - 2t\cos(k_ya-2\pi\alpha m)\,\psi_m = E\,\psi_m,
\qquad
\alpha = \frac{QBa^2}{h} .
\tag{2.4}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $t$ | nearest-neighbour hopping amplitude | J |
| $a$ | lattice constant | m |
| $\psi_m$ | amplitude on column $m$ | dimensionless |
| $\alpha$ | flux per plaquette in units of $h/\lvert Q\rvert$, signed by the charge | dimensionless |

For $\alpha = p/q$ the magnetic cell holds $q$ sites and the band splits into $q$ subbands; plotted against $\alpha$ the spectrum is Hofstadter's (1976) fractal butterfly. At small $\alpha$ the band bottom has effective mass $\hbar^2/(2ta^2)$ and the lowest subbands are Landau levels with $\hbar\omega_c = 4\pi t\lvert\alpha\rvert$, shifted by the quartic term $-(ta^4/12)(k_x^4+k_y^4)$ of the cosine band:

$$
E_n \simeq -4t + 4\pi t\lvert\alpha\rvert\bigl(n+\tfrac12\bigr) - \frac{\pi^2\alpha^2t}{2}\bigl(2n^2+2n+1\bigr).
\tag{2.5}
$$

(No new symbols; the last term uses $\langle X^4\rangle = \tfrac34(2n^2+2n+1)$ for oscillator level $n$ and $a^2/\ell_B^2 = 2\pi\lvert\alpha\rvert$.) Script 03 confirms (2.5) to $6\times10^{-6}t$ for $n=0$ at $\alpha=1/60$.

With $r$ subbands filled the density is $r/q$ electrons per plaquette. Continuity along a gap as $\alpha$ varies requires this to be $s_r+t_r\alpha$ with integers $s_r$, $t_r$ (TKNN), which is the **Diophantine equation**

$$
r = q\,s_r + p\,t_r,\qquad \lvert t_r\rvert\le q/2,\qquad \sigma_{xy}^{(r)} = t_r\,\frac{Q^2}{h}.
\tag{2.6}
$$

**Symbols**

- $r$: number of filled subbands ($1\le r\le q-1$); $s_r$, $t_r$: integers labelling the gap.

The link to $\sigma_{xy}$ is Streda's formula, a Maxwell relation valid with the Fermi level in a gap:

$$
\sigma_{xy} = \left(\frac{\partial\rho}{\partial B}\right)_{\mu},
\tag{2.7}
$$

**Symbols**

- $\rho$: charge density (C $\text{m}^{-2}$); $\mu$: chemical potential (J).

For filled Landau levels $\rho = -e\nu eB/h$ and (2.7) gives $-\nu e^2/h$; along gap $r$ of the butterfly $\rho = Q(s_r+t_r\alpha)/a^2$ and it gives (2.6). Script 03 computes every subband's Chern number with (1.7) for eight values of $\alpha$, confirms $-\sum C_n = t_r$ in every gap, and checks Streda on a finite torus by adding flux quanta one at a time and counting states below a gap. Near the band centre $\sigma_{xy}$ is large and of reversed sign (for $\alpha = 1/7$ the gaps give $1,2,3,-3,-2,-1$), as for holes near a band top.

$\alpha\sim1$ needs $\sim5\times10^4$ T when $a\sim0.3$ nm, but only about 25 T in a graphene/hBN moiré superlattice (period 14 nm, cell about 170 nm$^2$), where the butterfly's gaps and their Diophantine Hall conductances were seen in 2013 (Dean et al.; Ponomarenko et al.; Hunt et al.).

### 2.5 The resistance standard and the 2019 SI

Since 20 May 2019 the SI fixes $h = 6.626\,070\,15\times10^{-34}$ J s and $e = 1.602\,176\,634\times10^{-19}$ C, so

$$
R_K = \frac{h}{e^2} = 25\,812.807\,459\,30\ldots\ \Omega
\tag{2.8}
$$

**Symbols**

- $R_K$: von Klitzing constant (Ω).

is exact. From 1990 to 2019 resistance was maintained through the conventional value $R_{K\text{-}90} = 25\,812.807\ \Omega$; the redefinition shifted practical resistance values by $1.78\times10^{-8}$ and practical voltages (through $K_J = 2e/h$) by $1.07\times10^{-7}$. Universality is tested by direct comparison: epitaxial graphene and GaAs plateaus agree to $(-4.7\pm8.6)\times10^{-11}$ (Janssen et al. 2011). Graphene is preferred because its Dirac Landau gap, $\sqrt{2e\hbar v_F^2B}\approx115$ meV at 10 T, tolerates higher temperature and current. Quantum anomalous Hall films (Section 4.3) give $h/e^2$ at zero field, and in 2024 reproduced $R_K$ within $(4.4\pm8.7)\times10^{-9}$ (Patel et al.).

## 3. One dimension: the SSH chain

Su, Schrieffer and Heeger (1979) modelled polyacetylene as a chain with alternating bonds. With sites $A$, $B$ in each cell,

$$
\hat H = \sum_{n}\Bigl(v\,\hat c^\dagger_{A,n}\hat c_{B,n}+w\,\hat c^\dagger_{B,n}\hat c_{A,n+1}+\text{h.c.}\Bigr),
\qquad
H(k) = \begin{pmatrix}0 & v+w e^{-ik}\\ v+we^{ik} & 0\end{pmatrix},
\qquad
E_\pm(k) = \pm\lvert v+we^{ik}\rvert .
\tag{3.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\hat c_{A,n}$, $\hat c_{B,n}$ | annihilation operators on sites $A$, $B$ of cell $n$ | dimensionless |
| $v$, $w$ | intra-cell and inter-cell hopping amplitudes (real, positive) | J |
| $k$ | Bloch wavenumber times the cell length, $-\pi<k\le\pi$ | dimensionless |

The gap $2\lvert v-w\rvert$ closes only at $v=w$. Hopping connects only $A$ to $B$, so $\sigma_zH(k)\sigma_z = -H(k)$ (*chiral* symmetry) and $\mathbf{d}(k) = (v+w\cos k,\ w\sin k,\ 0)$ stays in a plane. Its winding number about the origin is

$$
W = \frac{1}{2\pi i}\oint_{-\pi}^{\pi}\frac{d}{dk}\ln\bigl(v+we^{ik}\bigr)\,dk =
\begin{cases}1 & w>v\\ 0 & w<v,\end{cases}
\tag{3.2}
$$

**Symbols**

- $W$: winding number (dimensionless integer).

which can change only if the gap closes or chiral symmetry is broken. The lower band's Zak phase $\oint A\,dk = \pi W$ mod $2\pi$ carries the same information but depends on where the cell boundary is drawn.

On a half-infinite chain starting with $A_1$, a zero-energy state on the $A$ sublattice must satisfy $v\psi_{A,n}+w\psi_{A,n+1} = 0$ (the equation on site $B_n$), so

$$
\psi_{A,n} = \psi_{A,1}\left(-\frac{v}{w}\right)^{n-1},\qquad \psi_{B,n}=0,
\tag{3.3}
$$

normalisable exactly when $W=1$. On a chain of $N$ cells the two end states hybridise, and script 02 confirms to six digits at $N=24$ that

$$
E_\pm \simeq \pm\,w\left(1-\frac{v^2}{w^2}\right)\left(\frac{v}{w}\right)^{N}.
\tag{3.4}
$$

(No new symbols in 3.3–3.4.) Random hoppings preserve chiral symmetry and leave the end states at $E=0$ (to $10^{-12}$ in the script); random on-site energies break it and move them. Protection is always relative to a symmetry and a gap. In polyacetylene a domain wall between the two dimerisations binds such a zero mode, giving solitons with charge $\pm e$ and spin 0, or charge 0 and spin ½. The Zak-phase difference $\pi$ between the two phases was measured with cold atoms by Atala et al. (2013).

## 4. Chern insulators without Landau levels

### 4.1 The Qi–Wu–Zhang model

The simplest lattice Chern insulator (Qi, Wu and Zhang 2006), in units of the hopping, is

$$
H(\mathbf{k}) = \sin k_x\,\sigma_x+\sin k_y\,\sigma_y+(m+\cos k_x+\cos k_y)\,\sigma_z .
\tag{4.1}
$$

**Symbols**

- $m$: mass parameter (units of the hopping); $k_x,k_y$: wavenumbers times $a$.

The gap closes at $\mathbf{k}=(0,0)$ for $m=-2$, at $(0,\pi)$ and $(\pi,0)$ for $m=0$, and at $(\pi,\pi)$ for $m=2$. The preimages of the north pole $\hat{\mathbf{d}} = \hat{\mathbf{z}}$ are the points with $\sin k_x = \sin k_y = 0$ and $d_z>0$, each counted with the sign of $\det\partial(d_x,d_y)/\partial(k_x,k_y) = \cos k_x\cos k_y$:

$$
C_- = \sum_{\mathbf{k}^*:\ d_z(\mathbf{k}^*)>0}\operatorname{sgn}(\cos k^*_x\cos k^*_y)
=\begin{cases}+1 & -2<m<0\\ -1 & 0<m<2\\ 0 & \lvert m\rvert>2.\end{cases}
\tag{4.2}
$$

Script 01 reproduces (4.2) and finds, on a ribbon of the $C_-=-1$ phase, one chiral mode on each edge with opposite velocities.

### 4.2 The Haldane model

Haldane (1988) showed that a quantum Hall effect needs no Landau levels. On graphene's honeycomb lattice add a sublattice potential $\pm M$ (breaking inversion) and a second-neighbour hopping $t_2e^{\pm i\phi}$ arranged so the net flux per cell is zero but time reversal is broken. The Bloch Hamiltonian is $d_0\mathbb{1}+\mathbf{d}\cdot\boldsymbol\sigma$ with

$$
\begin{aligned}
d_x+id_y &= t_1\sum_{i=1}^{3}e^{i\mathbf{k}\cdot\boldsymbol\delta_i},\qquad
d_0 = 2t_2\cos\phi\sum_{i=1}^{3}\cos(\mathbf{k}\cdot\mathbf{b}_i),\\
d_z &= M-2t_2\sin\phi\sum_{i=1}^{3}\sin(\mathbf{k}\cdot\mathbf{b}_i).
\end{aligned}
\tag{4.3}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\boldsymbol\delta_i$ | vectors from an $A$ site to its three $B$ neighbours | m |
| $\mathbf{b}_i$ | second-neighbour vectors, $\mathbf{b}_1 = \boldsymbol\delta_2-\boldsymbol\delta_3$ and cyclic | m |
| $t_1$, $t_2$ | first- and second-neighbour hopping amplitudes | J |
| $\phi$ | phase of the second-neighbour hopping | rad |
| $M$ | sublattice potential ($+M$ on $A$, $-M$ on $B$) | J |

With $a=1$ and $\boldsymbol\delta_1 = (0,1)$, $\boldsymbol\delta_{2,3} = (\pm\tfrac{\sqrt3}{2},-\tfrac12)$, the Dirac points are $\mathbf{K} = (4\pi/3\sqrt3,\,0)$ and $\mathbf{K}' = -\mathbf{K}$, where $\sum_i\sin(\mathbf{k}\cdot\mathbf{b}_i) = \mp3\sqrt3/2$, so the Dirac masses are $d_z = M\pm3\sqrt3\,t_2\sin\phi$. Near each point $(d_x,d_y)$ is linear in $\mathbf{q} = \mathbf{k}-\mathbf{K}$, with orientation $s = \operatorname{sgn}\det\partial(d_x,d_y)/\partial(q_x,q_y) = -1$ at $K$ and $+1$ at $K'$ (opposite chirality). Each point contributes $\tfrac12 s\operatorname{sgn}(d_z)$ to $C_-$ (Problem 1), the rest of the zone cannot change an integer, and $C_-=0$ for large $\lvert M\rvert$ fixes the constant:

$$
C_- = \tfrac12\Bigl[\operatorname{sgn}\bigl(M-3\sqrt3\,t_2\sin\phi\bigr)-\operatorname{sgn}\bigl(M+3\sqrt3\,t_2\sin\phi\bigr)\Bigr],
\tag{4.4}
$$

which is $-\operatorname{sgn}(\sin\phi)$ for $\lvert M\rvert<3\sqrt3\,t_2\lvert\sin\phi\rvert$ and zero otherwise; script 01 confirms it over the whole $(\phi, M)$ plane. (The overall sign depends on conventions, such as which sublattice carries $+M$ and the orientation of the $\mathbf{k}$ plane, so published versions differ by a sign.) Masses of the same sign at $K$ and $K'$ give a trivial insulator, opposite signs a Chern insulator.

### 4.3 Realisations

A Chern insulator in a material needs magnetic order and band inversion. The quantum anomalous Hall effect, $R_{xy}=h/e^2$ at zero field, was first seen in Cr-doped (Bi,Sb)$_2$Te$_3$ films at 30 mK (Chang et al. 2013), in MnBi$_2$Te$_4$ flakes at 1.4 K (Deng et al. 2020), and in twisted bilayer graphene aligned with hBN (Serlin et al. 2020). The Haldane model itself was realised with $^{40}$K atoms in a circularly shaken optical lattice, the shaking breaking time reversal (Jotzu et al. 2014; Floquet engineering, Module 08 §9).

## 5. Time-reversal symmetry and $\mathbb{Z}_2$ topological insulators

### 5.1 Kramers pairs and the $\mathbb{Z}_2$ invariant

Time reversal for spin-½ electrons is antiunitary with $\Theta^2=-1$ (Module 10), so levels are Kramers-degenerate, and at the time-reversal-invariant momenta (TRIM) $\boldsymbol\Gamma_i\equiv-\boldsymbol\Gamma_i$ bands come in degenerate pairs. Chern numbers vanish, but a finer invariant survives. At an edge, a single Kramers pair of counter-propagating edge modes (spin up right-moving, spin down left-moving) crossing at an edge TRIM cannot be gapped by any time-reversal-invariant perturbation, because the crossing states are Kramers partners; two pairs can be. The edge thus carries the parity of the number of crossing Kramers pairs, and the bulk the Kane–Mele invariant $\nu\in\{0,1\}$. With inversion symmetry (Fu and Kane 2007),

$$
(-1)^{\nu} = \prod_{i}\ \prod_{m=1}^{N_{\text{occ}}/2}\xi_{2m}(\boldsymbol\Gamma_i),
\tag{5.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\nu$ | $\mathbb{Z}_2$ invariant; 1 for a topological insulator | dimensionless |
| $\boldsymbol\Gamma_i$ | the TRIM (four in two dimensions, eight in three) | $\text{m}^{-1}$ |
| $\xi_{2m}(\boldsymbol\Gamma_i)$ | parity eigenvalue ($\pm1$) of the $m$-th occupied Kramers pair | dimensionless |
| $N_{\text{occ}}$ | number of occupied bands | dimensionless |

so an odd number of band inversions at TRIM makes an insulator topological; this is how materials are screened. Kane and Mele (2005) proposed graphene with spin–orbit coupling: for conserved $s_z$ it is two Haldane models with $C_\uparrow = -C_\downarrow = 1$, a quantum *spin* Hall insulator with helical edge states. Rashba coupling destroys $s_z$ conservation but not $\nu$. Graphene's spin–orbit gap is only tens of μeV.

### 5.2 HgTe quantum wells: the BHZ model

In HgTe the $s$-like $\Gamma_6$ band lies *below* the $p$-like $\Gamma_8$ band, the reverse of CdTe. In a HgTe well between CdTe barriers the lowest electron ($E_1$) and heavy-hole ($H_1$) subbands exchange order as the well thickness passes $d_c$. Bernevig, Hughes and Zhang (2006) wrote each spin block near $\Gamma$ as

$$
h_\uparrow(\mathbf{k}) = \epsilon(\mathbf{k})+A(k_x\sigma_x-k_y\sigma_y)+(M-Bk^2)\,\sigma_z,
\qquad h_\downarrow(\mathbf{k}) = h_\uparrow^*(-\mathbf{k}),
\tag{5.2}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\epsilon(\mathbf{k})$ | particle–hole asymmetric part, $C_0-Dk^2$ | J |
| $A$ | Dirac velocity parameter ($\hbar v$) | J m |
| $M$ | Dirac mass; changes sign at $d=d_c$ | J |
| $B$ | band-curvature parameter | J $\text{m}^2$ |

$\hat{\mathbf{d}}$ points along $\operatorname{sgn}(M)\hat{\mathbf{z}}$ at $k=0$ and $-\operatorname{sgn}(B)\hat{\mathbf{z}}$ as $k\to\infty$, so it covers the sphere once, $\lvert C_\uparrow\rvert=1$, exactly when $M/B>0$ (inverted bands). For HgTe/Hg$_{0.3}$Cd$_{0.7}$Te wells $d_c\approx6.3$ nm. König et al. (2007) measured conductance near $2e^2/h$ (one helical channel on each of two edges) in micrometre-long 7.3 nm wells, and insulating behaviour at 5.5 nm. Longer edges conduct less: helical channels backscatter through magnetic impurities and interactions, so quantisation is far less robust than for chiral channels. Monolayer WTe$_2$ shows the effect up to about 100 K (Wu et al. 2018).

### 5.3 Three dimensions and the periodic table

In three dimensions the strong index $\nu_0$, from (5.1) over eight TRIM, forces an odd number of surface Dirac cones with spin locked perpendicular to momentum:

$$
H_{\text{surf}}(\mathbf{k}) = \hbar v_F\,(\boldsymbol\sigma\times\mathbf{k})\cdot\hat{\mathbf{n}} .
\tag{5.3}
$$

**Symbols**

- $v_F$: surface Dirac velocity (m/s); $\hat{\mathbf{n}}$: surface normal; $\boldsymbol\sigma$: electron spin.

Predicted in 2006–2007 (Fu, Kane and Mele; Moore and Balents; Roy), they were found by photoemission in Bi$_{1-x}$Sb$_x$ (Hsieh et al. 2008) and Bi$_2$Se$_3$, with a 0.3 eV bulk gap and a single Dirac cone (Xia et al. 2009). A magnetised surface has a half-quantised Hall conductance $e^2/2h$; the bulk response is axion electrodynamics with $\theta=\pi$, consistent with quantised Faraday and Kerr rotations reported in 2016–2017.

The invariant that applies depends on whether time reversal $\Theta$ and particle–hole conjugation $\Xi$ exist and square to $\pm1$, and whether chiral symmetry is present (Altland and Zirnbauer 1997). For non-interacting fermions this gives a periodic table (Schnyder, Ryu, Furusaki and Ludwig 2008; Kitaev 2009). The classes used here:

| Class | $\Theta^2$ | $\Xi^2$ | chiral | $d=1$ | $d=2$ | $d=3$ | Example |
|---|---|---|---|---|---|---|---|
| A | none | none | no | 0 | $\mathbb{Z}$ | 0 | quantum Hall, Chern insulators |
| AIII | none | none | yes | $\mathbb{Z}$ | 0 | $\mathbb{Z}$ | SSH chain |
| AII | $-1$ | none | no | 0 | $\mathbb{Z}_2$ | $\mathbb{Z}_2$ | HgTe wells, Bi$_2$Se$_3$ |
| D | none | $+1$ | no | $\mathbb{Z}_2$ | $\mathbb{Z}$ | 0 | Kitaev chain, $p+ip$ superconductor |
| BDI | $+1$ | $+1$ | yes | $\mathbb{Z}$ | 0 | 0 | Kitaev chain with real couplings |
| DIII | $-1$ | $+1$ | yes | $\mathbb{Z}_2$ | $\mathbb{Z}_2$ | $\mathbb{Z}$ | $^3$He-B |

Crystalline symmetries add further phases, and interactions can reduce a classification: the BDI chain's $\mathbb{Z}$ becomes $\mathbb{Z}_8$ (Fidkowski and Kitaev 2010).

## 6. Weyl and Dirac semimetals

In three dimensions two bands touch generically at points, since three parameters can tune the three components of $\mathbf{d}$ to zero. Near such a point

$$
H(\mathbf{k}) = \hbar v\,\chi\,(\mathbf{k}-\mathbf{k}_0)\cdot\boldsymbol\sigma,
\tag{6.1}
$$

**Symbols**

- $\mathbf{k}_0$: position of the Weyl node ($\text{m}^{-1}$); $v$: velocity (m/s); $\chi=\pm1$: chirality.

The node is a Berry monopole: a sphere around it carries Chern number $\chi$ for the lower band in this module's convention. Perturbations only move it; it disappears only by annihilating a node of opposite chirality, and on a lattice chiralities sum to zero (Nielsen–Ninomiya), so nodes come in pairs and require broken $\mathcal{T}$ or $\mathcal{P}$. A slice of fixed $k_z$ between two nodes is a two-dimensional Chern insulator, and its edge states trace a *Fermi arc* on the surface joining the projections of the nodes. In parallel $\mathbf{E}$ and $\mathbf{B}$ the chiral zeroth Landau levels pump charge between nodes:

$$
\frac{dn_\chi}{dt} = \chi\,\frac{e^2}{4\pi^2\hbar^2}\,\mathbf{E}\cdot\mathbf{B},
\tag{6.2}
$$

**Symbols**

- $n_\chi$: density of electrons near nodes of chirality $\chi$ ($\text{m}^{-3}$).

the Adler–Bell–Jackiw anomaly (Module 23, §9) in a crystal. Its signature, negative longitudinal magnetoresistance, is easily mimicked by inhomogeneous current flow. TaAs was established as a Weyl semimetal in 2015 by photoemission of Fermi arcs (Xu et al.; Lv et al.), the year Weyl points were seen in a microwave photonic crystal (Lu et al.). With both $\mathcal{T}$ and $\mathcal{P}$, nodes of opposite chirality can coincide, protected by a rotation symmetry: Dirac semimetals such as Na$_3$Bi and Cd$_3$As$_2$ (2014).

## 7. The fractional quantum Hall effect

### 7.1 The Laughlin state

Tsui, Störmer and Gossard (1982) found a plateau at $\nu=1/3$ in a high-mobility GaAs/AlGaAs heterostructure. In a partly filled Landau level the kinetic energy is quenched, the Coulomb interaction alone selects the state, and there is no small parameter. Lowest-Landau-level wavefunctions are $f(z)\,e^{-\lvert z\rvert^2/4\ell_B^2}$ with $f$ analytic and $z = x-iy$ for electrons in $\mathbf{B} = B\hat{\mathbf{z}}$ (Module 06 with $\sigma=-1$; many texts reverse $B$ and write $z = x+iy$). Laughlin (1983) proposed

$$
\Psi_m(z_1,\dots,z_N) = \prod_{i<j}(z_i-z_j)^m\,\exp\Bigl(-\sum_k\frac{\lvert z_k\rvert^2}{4\ell_B^2}\Bigr),\qquad m \text{ odd}.
\tag{7.1}
$$

**Symbols**

- $z_k$: complex coordinate of electron $k$ (m); $\ell_B = \sqrt{\hbar/eB}$: magnetic length (m); $m$: odd integer, required by antisymmetry.

The highest power of each $z_k$ is $m(N-1)$, so the droplet covers an area $2\pi\ell_B^2mN$ and $\nu = 1/m$. $\Psi_3$ is the exact, unique, gapped zero-energy ground state of the interaction that penalises only relative angular momentum 1, and its overlap with the Coulomb ground state of small systems exceeds 0.99. The *plasma analogy* shows it is a uniform liquid: $\lvert\Psi_m\rvert^2 = e^{-\beta U}$ with $\beta = 2/m$ and

$$
U = -m^2\sum_{i<j}\ln\frac{\lvert z_i-z_j\rvert}{\ell_B}+\frac{m}{4\ell_B^2}\sum_k\lvert z_k\rvert^2 ,
\tag{7.2}
$$

(no new symbols) the energy of a two-dimensional Coulomb plasma of charge-$m$ particles in a uniform background that neutralises them at density $1/(2\pi m\ell_B^2)$. For $m\lesssim70$ this plasma is a liquid: the electron density is uniform and perturbations are screened within $\sim\ell_B$.

### 7.2 Fractional charge and statistics

Thread a flux $\Phi_0$ through a point $w$. By Section 2.2 a charge $\sigma_{xy}\Phi_0 = e/m$ is expelled, leaving a *quasihole* with wavefunction $\prod_i(z_i-w)\Psi_m$: in the plasma, a unit impurity charge screened by $1/m$ of an electron. Its charge is $+e/m$. Carrying a quasihole round a loop gives a Berry phase (Arovas, Schrieffer and Wilczek 1984) equal to the Aharonov–Bohm phase of charge $e/m$ less $2\pi$ times the number of electrons enclosed. A second quasihole inside the loop reduces that number by $1/m$ and adds $2\pi/m$. A full braid is two exchanges, so

$$
e^{*} = \frac{e}{m},\qquad \theta = \frac{\pi}{m}\quad(\text{sign set by the direction of } \mathbf{B}).
\tag{7.3}
$$

**Symbols**

- $e^*$: quasiparticle charge (C); $\theta$: phase acquired on exchanging two quasiparticles (rad); $0$ for bosons, $\pi$ for fermions, anything else an *anyon*, possible only in two dimensions.

Jain's composite fermions (electrons bound to two flux quanta) explain $\nu = p/(2p+1)$ as integer states in a reduced field.

**Experiments.** Shot noise of the current backscattered at a quantum point contact at $\nu = 1/3$ is $S = 2e^*I_B$ with $e^*=e/3$ (de-Picciotto et al. 1997; Saminadayar et al. 1997). Statistics took until 2020. Bartolomei et al. (2020) collided dilute anyons from two sources at a beam splitter; the current cross-correlations depend on exchange statistics and gave $\theta=\pi/3$. Nakamura et al. (2020) built a GaAs Fabry–Pérot interferometer with Coulomb charging suppressed; each quasiparticle added inside the loop shifted the interference phase by $2\pi/3 = 2\theta$. Graphene interferometers have since measured abelian braiding at more than one filling (Werkmeister et al. 2025).

The $\nu = 5/2$ plateau (Willett et al. 1987) is believed to be non-abelian, of the Moore–Read (Pfaffian) type or a relative, with charge-$e/4$ quasiparticles. Charge $e/4$ has been measured, and a thermal Hall conductance near $\tfrac52\,\pi^2k_B^2T/3h$ (Banerjee et al. 2018) favours a non-abelian state, though which one is debated. As of December 2026 no quantum Hall experiment has conclusively demonstrated non-abelian braiding; interferometers with gate-defined antidots in bilayer graphene appeared in 2026 preprints. Braiding *simulated* on quantum processors (2023) tests the mathematics, not a material.

## 8. Topological order

### 8.1 Degeneracy on a torus and the toric code

On a torus the Laughlin state has $m$ ground states, split by an amount exponentially small in system size and indistinguishable by any local operator. Translating a quasiparticle–quasihole pair round the two cycles defines operators with $T_1T_2 = e^{2\pi i/m}T_2T_1$, whose smallest representation is $m$-dimensional; on a genus-$g$ surface the degeneracy is $m^g$. Wen (1990) called this *topological order*: degeneracy set by the topology of space, anyonic excitations, and a topological entanglement entropy $\gamma = \ln\mathcal{D}$ (Module 27), with total quantum dimension $\mathcal{D}=\sqrt{m}$ for Laughlin states. No local order parameter detects it and no symmetry is involved.

Kitaev's toric code (1997, published 2003) is solvable. Put a qubit on every edge of an $L\times L$ square lattice on a torus:

$$
\hat H = -J\sum_v A_v - J\sum_p B_p,\qquad A_v = \prod_{j\in\text{star}(v)}X_j,\qquad B_p = \prod_{j\in\partial p}Z_j .
\tag{8.1}
$$

**Symbols**

- $X_j$, $Z_j$: Pauli operators on qubit $j$; $J$: energy scale (J); star$(v)$: the four edges meeting at vertex $v$; $\partial p$: the four edges of plaquette $p$.

All terms commute (a star and a plaquette share zero or two edges), so ground states have every $A_v = B_p = 1$. There are $2L^2$ qubits and $2L^2$ constraints, but $\prod_vA_v = \prod_pB_p = 1$ leaves $2L^2-2$ independent ones, so the ground space has dimension 4 for every $L$. A vertex with $A_v = -1$ is an $e$ particle and a plaquette with $B_p = -1$ an $m$ particle; each is a boson, but $e$ round $m$ gives $-1$ and their bound state is a fermion. The ground states are distinguished by $Z$ strings round the two cycles, the logical operators of the surface code (Module 16). Toric-code states have been prepared on a superconducting processor with topological entanglement entropy close to $\ln2$ (Satzinger et al. 2021), and a related spin liquid on a Rydberg-atom array (Semeghini et al. 2021).

### 8.2 Chern–Simons theory in outline

The field theory of the Laughlin state has an emergent $U(1)$ gauge field $a_\mu$ whose flux is the electron current, $j^\mu = \frac{1}{2\pi}\epsilon^{\mu\nu\lambda}\partial_\nu a_\lambda$. In natural units ($\hbar=1$, this subsection only),

$$
\mathcal{L} = -\frac{m}{4\pi}\epsilon^{\mu\nu\lambda}a_\mu\partial_\nu a_\lambda + \frac{e}{2\pi}\epsilon^{\mu\nu\lambda}A_\mu\partial_\nu a_\lambda - a_\mu\,j^\mu_{\text{qp}} .
\tag{8.2}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $a_\mu$ | emergent gauge field in $2+1$ dimensions | mass dimension 1 |
| $A_\mu$ | external electromagnetic potential | mass dimension 1 |
| $\epsilon^{\mu\nu\lambda}$ | Levi-Civita symbol, indices $0,1,2$ | dimensionless |
| $j^\mu_{\text{qp}}$ | current of quasiparticles of unit $a$-charge | mass dimension 2 |

The Chern–Simons term contains no metric and only one derivative, so once time reversal is broken it dominates the Maxwell term at long wavelength (Module 22's power counting). Eliminating $a$ through its equation of motion gives $\mathcal{L}_{\text{eff}} = \frac{e^2}{4\pi m}\epsilon^{\mu\nu\lambda}A_\mu\partial_\nu A_\lambda$, a Hall conductance $e^2/2\pi m$, which is $(1/m)e^2/h$ with $\hbar$ restored. A quasiparticle binds $1/m$ of a flux of $a$, hence charge $e/m$ and statistics $\theta = \pi/m$, and on a torus the Wilson loops of $a$ obey the algebra of Section 8.1. Multi-component states replace $m$ by a matrix $K$: $\sigma_{xy} = t^{T}K^{-1}t\,e^2/h$, $\theta = \pi l^TK^{-1}l$, degeneracy $\lvert\det K\rvert$. Non-abelian Chern–Simons theories describe non-abelian anyons, and their Wilson loops compute knot invariants (Witten 1989).

## 9. The Kitaev chain and Majorana zero modes

### 9.1 The model

Kitaev (2001) studied spinless fermions with $p$-wave pairing:

$$
\hat H = \sum_j\Bigl[-\mu\bigl(\hat c_j^\dagger\hat c_j-\tfrac12\bigr) - t\bigl(\hat c_j^\dagger\hat c_{j+1}+\text{h.c.}\bigr) + \Delta\bigl(\hat c_j\hat c_{j+1}+\text{h.c.}\bigr)\Bigr].
\tag{9.1}
$$

**Symbols**

- $\mu$: chemical potential (J); $t$: hopping (J); $\Delta$: pairing amplitude, real and positive (J).

Write $\hat c_j = \tfrac12(\gamma_{A,j}+i\gamma_{B,j})$ with Majorana operators $\gamma^\dagger = \gamma$, $\gamma^2 = 1$, all distinct ones anticommuting:

$$
\hat H = \frac{i}{2}\sum_j\Bigl[-\mu\,\gamma_{A,j}\gamma_{B,j}+(\Delta-t)\,\gamma_{A,j}\gamma_{B,j+1}+(\Delta+t)\,\gamma_{B,j}\gamma_{A,j+1}\Bigr].
\tag{9.2}
$$

At $t=\Delta=0$ Majoranas pair on each site: trivial. At $\mu=0$, $\Delta=t$ they pair between sites, $\hat H = it\sum_j\gamma_{B,j}\gamma_{A,j+1}$, and $\gamma_{A,1}$, $\gamma_{B,N}$ drop out. They form one zero-energy fermion $\hat f = \tfrac12(\gamma_{A,1}+i\gamma_{B,N})$ shared between the ends, and the two ground states differ in fermion parity. The Bogoliubov–de Gennes spectrum (Module 25)

$$
E(k) = \pm\sqrt{(2t\cos k+\mu)^2+4\Delta^2\sin^2k}
\tag{9.3}
$$

closes only at $\mu=\pm2t$. For $\lvert\mu\rvert<2t$ the BdG vector $(-2t\cos k-\mu,\ 2\Delta\sin k)$ winds once round the origin and Kitaev's $\mathbb{Z}_2$ index $\operatorname{sgn}(\mu^2-4t^2)$ is $-1$. The end Majoranas decay as $\lvert x\rvert^j$ with $x$ the roots of

$$
(t+\Delta)\,x^2+\mu\,x+(t-\Delta) = 0,
\tag{9.4}
$$

(no new symbols in 9.2–9.4) and on $N$ sites the ground-state splitting is $\propto\lvert x_{\max}\rvert^N$, which script 02 confirms.

With $2n$ Majorana zero modes there are $2^{n-1}$ degenerate states at fixed parity, and exchanging two ($\gamma_i\to\gamma_j$, $\gamma_j\to-\gamma_i$) applies $\exp(\pi\gamma_j\gamma_i/4)$ (Ivanov 2001): Ising-type non-abelian anyons. Information in the shared parity is immune to local perturbations that preserve the gap. Braiding alone gives only Clifford gates, so universality needs an extra non-topological ingredient.

### 9.2 Realisations and their status

A nanowire with strong Rashba spin–orbit coupling (InAs, InSb), a field along the wire and proximity-induced pairing from Al or NbTiN becomes topological when (Lutchyn, Sau and Das Sarma 2010; Oreg, Refael and von Oppen 2010)

$$
V_Z = \tfrac12 g\mu_BB > \sqrt{\Delta^2+\mu^2} .
\tag{9.5}
$$

**Symbols**

- $V_Z$: Zeeman energy (J); $g$: effective $g$-factor (about 50 in InSb, 15 in InAs); $\mu_B$: Bohr magneton (J/T); $B$: field (T); $\Delta$: induced gap (J); $\mu$: chemical potential from the band bottom (J).

The record, stated candidly:

- *Zero-bias peaks* (Mourik et al. 2012, InSb/NbTiN, fields of order 0.1–1 T) were widely reproduced but are also produced by trivial Andreev bound states, smooth confinement, disorder and the Kondo effect. A 2018 *Nature* report of a quantised $2e^2/h$ peak was retracted in 2021.
- *Microsoft's programme* introduced a "topological gap protocol" based on non-local conductance (Phys. Rev. B 2023) and in February 2025 published in *Nature* a single-shot interferometric measurement of fermion parity in InAs–Al wires, announced alongside a "topological qubit" chip. The journal's editorial team stated in the peer-review file that the results "do not represent evidence for the presence of Majorana zero modes". H. F. Legg argued that the protocol can label trivial or gapless regions as topological; a *Nature* Matters Arising making that case was accepted in 2026 with a reply from the authors, who stand by their results. The question is open.
- *Quantum-dot chains* tuned to the sweet spot of (9.1) with two sites (Dvir et al. 2023) and three (Bordin et al. 2025) are fine-tuned rather than protected, but can be checked against (9.1) site by site.
- *Other platforms* (magnetic atom chains on Pb, Nadj-Perge et al. 2014; vortex cores in Fe(Te,Se)) show zero-energy features whose interpretation is similarly debated.

As of December 2026 no solid-state experiment has demonstrated non-abelian exchange of Majorana zero modes.

## 10. Symmetry-protected phases: the Haldane chain

Haldane (1983) argued that the antiferromagnetic Heisenberg chain $J\sum\hat{\mathbf{S}}_i\cdot\hat{\mathbf{S}}_{i+1}$ is gapless for half-integer spin but gapped for integer spin; for $S=1$ numerics give a gap $0.4105J$ and correlation length about 6 sites (White and Huse 1993), and neutron scattering on CsNiCl$_3$ and NENP confirmed the gap in the 1980s. Affleck, Kennedy, Lieb and Tasaki (1987) found a model in the same phase with an exact ground state:

$$
\hat H_{\text{AKLT}} = \sum_i\Bigl[\hat{\mathbf{S}}_i\cdot\hat{\mathbf{S}}_{i+1}+\tfrac13\bigl(\hat{\mathbf{S}}_i\cdot\hat{\mathbf{S}}_{i+1}\bigr)^2\Bigr] = \sum_i\Bigl[2P_2(i,i+1)-\tfrac23\Bigr].
\tag{10.1}
$$

**Symbols**

- $\hat{\mathbf{S}}_i$: spin-1 operators on site $i$ (units of $\hbar$; energy unit $J=1$); $P_2(i,i+1)$: projector onto total spin 2 of the pair.

Write each spin 1 as two symmetrised spin-½s and form a singlet across every bond. No neighbouring pair then has total spin 2, every $P_2$ annihilates the state, and $E_0 = -\tfrac23(L-1)$ on an open chain of $L$ sites, the lowest possible. The unpaired spin-½ at each end makes the open-chain ground state four-fold degenerate (script 02 confirms this by exact diagonalisation). The state is a matrix-product state (Module 25) with $A^{+1} = \sqrt{2/3}\,\sigma^+$, $A^{0} = -\sqrt{1/3}\,\sigma_z$, $A^{-1} = -\sqrt{2/3}\,\sigma^-$, from which

$$
\langle\hat S^z_0\hat S^z_r\rangle = \frac43\left(-\frac13\right)^{r},
\qquad
\Bigl\langle\hat S^z_0\,e^{i\pi\sum_{0<k<r}\hat S^z_k}\,\hat S^z_r\Bigr\rangle = -\frac49\quad(r\ge1).
\tag{10.2}
$$

(No new symbols.) Spin correlations decay over $1/\ln3 = 0.91$ sites, but the string order of den Nijs and Rommelse (1989) is long-ranged: delete the $m=0$ sites and the $\pm1$ alternate perfectly.

This is a *symmetry-protected topological* (SPT) phase: short-range entangled, without anyons or degeneracy on a ring, yet distinct from a product state *as long as* a symmetry is kept. Any one of time reversal, bond-centred inversion, or the $\mathbb{Z}_2\times\mathbb{Z}_2$ group of $\pi$ rotations suffices (Pollmann, Turner, Berg and Oshikawa 2010): the edge spin-½ carries a *projective* representation that no symmetric local perturbation can remove. Break all of them and the phase connects smoothly to a trivial one. Edge spin-½s were seen by ESR in NENP with chains cut by impurities (Hagiwara et al. 1990), and more recently in nanographene spin chains (2021) and cold-atom Fermi–Hubbard ladders (2022).

## 11. Moiré materials and fractional Chern insulators

Graphene layers twisted by $\theta$ form a moiré pattern of period $\lambda = a/[2\sin(\theta/2)]$, 12.8 nm at $1.1°$ ($a = 0.246$ nm). Near this "magic" angle the Dirac velocity vanishes and the two central bands become nearly flat (Bistritzer and MacDonald 2011); correlated insulators and superconductivity followed (Cao et al. 2018). Aligning with hBN breaks sublattice symmetry, gives the flat bands Chern numbers, and produced a quantised anomalous Hall effect (Serlin et al. 2020).

A flat band with a Chern number is a lattice Landau level. Partly filled, with interactions exceeding the bandwidth, it can host a lattice Laughlin state, a *fractional Chern insulator* (FCI), with no magnetic field (five theory groups, 2011). It helps if the Berry curvature is nearly uniform and the quantum metric satisfies the "ideal band" condition, as in the lowest Landau level. FCIs were seen in Hofstadter bands of bilayer graphene on hBN at 30 T (Spanton et al. 2018). At zero field the *fractional quantum anomalous Hall* effect was reported in 2023 in twisted bilayer MoTe$_2$ near $3.7°$: optically (Cai et al.), thermodynamically (Zeng et al.) and in transport with $R_{xy}\approx3h/2e^2$ at hole filling $2/3$ (Park et al.; Xu et al.). Lu et al. (2024) reported it in rhombohedral pentalayer graphene on hBN at $\nu = 2/3, 3/5, 4/7, \dots$; at lower temperature the same group then found an "extended" integer anomalous Hall state over a range of fillings (Lu et al. 2025), so that phase diagram is still being mapped. The MoTe$_2$ states are confirmed by several groups and regarded as established; whether any moiré system hosts non-abelian states is open.

## 12. Topology of classical waves

### 12.1 Photonic, phononic and mechanical lattices

Sections 1–6 used only eigenvectors of a Hermitian matrix, so they apply to any linear wave field with conserved energy. Haldane and Raghu (2008) showed that photonic crystals of gyromagnetic material, which break time reversal through the Faraday effect, can have Chern bands. Wang, Chong, Joannopoulos and Soljačić (2009) built one from yttrium-iron-garnet rods in a magnetic field and observed a one-way microwave edge mode that passed round a metal obstacle without reflection. Time reversal can also be broken by rotation (circulating air in acoustic lattices; spinning gyroscopes, Nash et al. 2015) or by periodic driving (helical waveguide arrays, Rechtsman et al. 2013). Time-reversal-invariant analogues of the quantum spin Hall effect use a "pseudospin" (silicon ring resonators, Hafezi et al. 2013; coupled pendula, Süsstrunk and Huber 2015), but without Kramers degeneracy they are protected only by crystalline symmetries that disorder breaks. Kane and Lubensky (2014) found topological floppy modes in isostatic frames.

### 12.2 Equatorial Kelvin and Yanai waves

The linearised rotating shallow-water equations model the first baroclinic mode of the equatorial ocean and equatorial waves in the atmosphere:

$$
\partial_t\eta+H\nabla\cdot\mathbf{u} = 0,\qquad
\partial_tu-fv = -g\,\partial_x\eta,\qquad
\partial_tv+fu = -g\,\partial_y\eta .
\tag{12.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\eta$ | surface (or interface) displacement | m |
| $\mathbf{u} = (u,v)$ | eastward and northward velocity | m/s |
| $H$ | mean (or equivalent) depth | m |
| $g$ | gravitational (or reduced) acceleration | $\text{m s}^{-2}$ |
| $f$ | Coriolis parameter, $2\Omega_E\sin(\text{latitude})$ | $\text{s}^{-1}$ |

With $c = \sqrt{gH}$, $h' = (g/c)\eta$ and a plane wave $e^{i(k_xx+k_yy-\omega t)}$ at constant $f$, (12.1) becomes $\omega\psi = \mathcal{H}\psi$ for $\psi = (h',u,v)$:

$$
\mathcal{H}(k_x,k_y,f) = \begin{pmatrix}0 & ck_x & ck_y\\ ck_x & 0 & if\\ ck_y & -if & 0\end{pmatrix},
\qquad
\omega \in \Bigl\{0,\ \pm\sqrt{f^2+c^2k^2}\Bigr\}.
\tag{12.2}
$$

**Symbols**

- $c$: gravity-wave speed (m/s); $\psi$: state vector, with $\tfrac12\lvert\psi\rvert^2$ the energy per unit mass ($\text{m}^2\text{s}^{-2}$); $k = \lvert\mathbf{k}\rvert$.

$\mathcal{H}$ is Hermitian because energy is conserved. Its bands are the Poincaré (inertia–gravity) waves and the geostrophic band $\omega=0$, with the eigenvalues of a spin 1 in a "field" $(ck_x,ck_y,f)$, touching only at $k=0$, $f=0$. Delplace, Marston and Venaille (2017) treated $(k_x,k_y,f)$ as a parameter space. The touching point is a Berry monopole, and on a sphere around it the bands carry the Chern numbers of a spin 1 in a monopole field:

$$
\bigl(C_{\omega<0},\ C_{\omega=0},\ C_{\omega>0}\bigr) = (-2,\ 0,\ +2)
\tag{12.3}
$$

in this module's convention (script 04). Equivalently, the Chern number of the upper band jumps by 2 between $f<0$ and $f>0$. On the Earth $f\approx\beta y$ changes sign at the equator, with $\beta = 2\Omega_E/R_E = 2.29\times10^{-11}\ \text{m}^{-1}\text{s}^{-1}$, so the equator is an interface across which the Chern number changes by 2, and exactly two modes must cross the gap between the Rossby–geostrophic band and the upper Poincaré band. They are the two modes of Matsuno's (1966) exact $\beta$-plane solution that have no $f$-plane counterpart:

$$
\text{Kelvin: } \omega = ck,\quad \eta\propto e^{-y^2/2L_{eq}^2},\quad v = 0;\qquad
\text{Yanai: } \omega = \frac{ck}{2}+\sqrt{\frac{c^2k^2}{4}+\beta c},
\tag{12.4}
$$

**Symbols**

- $k$: zonal wavenumber ($\text{m}^{-1}$), positive eastward; $L_{eq} = \sqrt{c/\beta}$: equatorial deformation radius (m); $\beta$: northward gradient of $f$ ($\text{m}^{-1}\text{s}^{-1}$).

All other equatorial modes obey

$$
\frac{\omega^2}{c^2}-k^2-\frac{\beta k}{\omega} = (2n+1)\frac{\beta}{c},\qquad n = 1,2,\dots,
\tag{12.5}
$$

and each Poincaré branch enters and leaves the upper band without crossing the gap. Script 04 solves the $\beta$-plane problem between walls, matches (12.4)–(12.5), and counts the spectral flow: above the Rossby band the equatorial branches cross any frequency with net multiplicity $+2$, while the coastal Kelvin waves trapped at the two walls contribute $-2$, so the total for a closed basin is zero.

What topology adds is the guarantee that exactly two such modes exist for *any* smooth $f(y)$ that changes sign, and that they are unidirectional. It does not protect them from scattering by coastlines, mean currents or topography, which violate its assumptions. And since the $(k_x,k_y)$ plane is not compact, single-band Chern numbers at fixed $f$ need a small-scale regularisation such as odd viscosity (Souslov et al. 2019; Tauber, Delplace and Venaille 2019).

## Worked examples

### Example 1. A quantum Hall plateau in GaAs

*A GaAs 2DEG has $n_s = 3.0\times10^{15}\ \text{m}^{-2}$ and $m^* = 0.067m_e$. Where is $\nu = 2$, how well protected is it at 1.5 K, and what is $R_{xy}$?*

$B = n_sh/(2e) = 6.20$ T, $\hbar\omega_c = \hbar eB/m^* = 10.7$ meV (124 K) and $\ell_B = 10.3$ nm. The Zeeman splitting ($g=-0.44$) is only 0.16 meV, so $\nu=2$, with the Fermi level midway between Landau levels 0 and 1, is the strong plateau. Thermal activation across the gap is suppressed by $e^{-\hbar\omega_c/2k_BT}\approx10^{-18}$ at 1.5 K; in practice dissipation comes from disorder and from the current, which is why standards run at tens of μA or less. On the plateau $R_{xy} = h/2e^2 = 12\,906.403\,73\ \Omega$, carried by two chiral edge channels.

### Example 2. The Laughlin state at $\nu=1/3$

*A GaAs 2DEG ($\epsilon_r = 12.9$) has $n_s = 1.0\times10^{15}\ \text{m}^{-2}$. Find the field for $\nu=1/3$, the Coulomb scale and the shot noise of a quasiparticle current.*

$B = 3n_sh/e = 12.4$ T, $\ell_B = 7.28$ nm and $e^2/(4\pi\epsilon_0\epsilon_r\ell_B) = 15.3$ meV (178 K). Numerics give a gap near $0.1e^2/(4\pi\epsilon_0\epsilon_r\ell_B)\approx18$ K for an ideal layer; measured gaps are several times smaller because of finite layer thickness, Landau-level mixing ($\hbar\omega_c = 21$ meV is not large compared with 15 meV) and disorder. A point contact backscattering $I_B = 1$ nA of quasiparticles gives shot noise $S = 2e^*I_B = 1.07\times10^{-28}\ \text{A}^2/\text{Hz}$, a third of the electron value.

### Example 3. When is an InSb nanowire topological?

*An InSb wire ($g\approx50$) has induced gap $\Delta = 0.25$ meV and Rashba coupling $\alpha_R = 0.2$ eV Å. Find the critical field at $\mu=0$ and $\mu = 0.5$ meV, and the Majorana localisation length for a topological gap of 0.1 meV.*

From (9.5), $B_c = 2\sqrt{\Delta^2+\mu^2}/(g\mu_B)$ = 0.17 T at $\mu=0$ and 0.39 T at $\mu = 0.5$ meV. The spin–orbit velocity is $\alpha_R/\hbar = 3.0\times10^4$ m/s, so $\xi\approx\hbar v/\Delta_{\text{top}} = 200$ nm. A 1 μm wire separates the Majoranas by only $5\xi$, a splitting of order $e^{-5}\approx0.7\%$ of the gap, and potential disorder along the wire competes with the sub-meV scales of (9.5). These are the quantitative reasons the experiments are hard to interpret.

### Example 4. Kelvin and Yanai waves in the equatorial Pacific and atmosphere

*For the first baroclinic mode of the Pacific, $c = 2.8$ m/s. Find $L_{eq}$, the Kelvin crossing time and Yanai periods; repeat for the atmosphere with equivalent depth 25 m.*

With $\beta = 2.29\times10^{-11}\ \text{m}^{-1}\text{s}^{-1}$, $L_{eq} = \sqrt{c/\beta} = 350$ km and $1/\sqrt{\beta c} = 1.45$ days. A Kelvin wave crosses $140°$ of longitude (15 600 km) in 64 days; downwelling Kelvin waves forced by westerly wind bursts carry warm anomalies east at the onset of El Niño. From (12.4), a 1000 km Yanai wave has period 23 days if westward ($k<0$) and 3.5 days if eastward. In the atmosphere $c = \sqrt{gH} = 15.7$ m/s and $L_{eq} = 830$ km; a westward Yanai wave of zonal wavenumber 4 has period 5.0 days, matching the 4–5 day stratospheric waves of Yanai and Maruyama (1966).

## Applications

- **Electrical metrology.** Graphene quantum Hall arrays realise the ohm at national metrology institutes; with Josephson standards and the Kibble balance they realise the volt, ohm and kilogram from $h$ and $e$. Zero-field quantum anomalous Hall standards reached the $10^{-8}$ level in 2022–2024.
- **Topological photonics.** One-way microwave waveguides, topological lasers (2018) and delay lines, within the limits of Section 12.1.
- **Quantum computing.** The surface code (Module 16) is an engineered topological order; Majorana hardware remains unproven (Section 9.2).
- **Geophysical fluids.** Equatorial Kelvin and Yanai waves organise tropical variability from El Niño to the Madden–Julian oscillation; coastal Kelvin waves carry tides and storm surges (Problem 7).

## Computational lab

**`01_chern_numbers.py`** implements (1.7) and checks it on the monopole ($C=\pm1$), on the Qi–Wu–Zhang model against (4.2), and on the Haldane model against (4.4) at 1432 points; compares it with a Riemann sum of (1.4); and counts chiral edge modes on a 60-site QWZ ribbon.

![QWZ Chern number versus mass, Berry curvature, Haldane phase diagram, and edge states on a ribbon](figures/chern_numbers.png)

Note the curvature concentrated along $k_x=\pi$ and $k_y=\pi$, where the gap is smallest, and the edge modes crossing the gap with opposite slopes on the two edges. *Try:* build the Haldane model on a zigzag ribbon. The script's Haldane check uses a skewed $\mathbf{k}$ grid; a left-handed reciprocal basis silently flips the sign of $C$, which is why it also checks one point on a Cartesian grid.

**`02_ssh_kitaev_aklt.py`** computes SSH winding numbers, end states and their splitting (3.3)–(3.4) with chiral-preserving and chiral-breaking disorder; the Kitaev chain's spectrum (9.3), winding, sweet-spot modes and splitting (9.4); and the AKLT ground states by exact diagonalisation and (10.2) from the exact MPS.

![SSH spectrum and end state, exponential splitting of end modes, Kitaev chain spectrum and Majorana wavefunctions, AKLT correlations and string order](figures/ssh_kitaev_aklt.png)

Note the zero-energy lines ending exactly at $v/w=1$ and $\mu=\pm2t$. *Try:* Problem 3(c) numerically, and Problem 11.

**`03_hofstadter_tknn.py`** draws the butterfly (2.4), checks the Landau-level limit (2.5), computes every subband's Chern number for eight fluxes against the Diophantine equation (2.6), and verifies Streda's formula (2.7) on a torus.

![Hofstadter butterfly with Landau levels, and the Hall conductance in each gap at flux 1/7](figures/hofstadter.png)

Note the sign reversal of $\sigma_{xy}$ at the band centre. *Try:* Problem 10 ($\alpha=1/4$, touching bands).

**`04_equatorial_waves.py`** computes (12.3) on a sphere in $(k_x,k_y,f)$, solves the $\beta$-plane problem on a staggered grid and matches (12.4)–(12.5) to $2\times10^{-3}$, and counts the spectral flow of equatorial and wall-trapped modes.

![Equatorial beta-plane spectrum with Kelvin and Yanai modes, and their meridional structure](figures/equatorial_waves.png)

*Try:* Problem 12 ($f = f_0\tanh(y/w)$).

## Common pitfalls

- **"Topological" does not mean robust to everything.** Protection holds only while the gap stays open and the defining symmetry is kept: helical edges backscatter when time reversal is broken, SSH end states move when chiral symmetry is broken, photonic pseudospin modes scatter at defects.
- **Quantised $\sigma_{xy}$ needs disorder.** Plateaus require localised states; a perfectly clean sample has none.
- **Open-path Berry phases are not observable.** The Zak phase depends on the unit cell; only closed-loop phases, curvatures and Chern numbers are physical.
- **Signs of Chern numbers are conventions** (definition of $\mathbf{A}$, orientation, sign of charge and of $\sigma_{xy}$). Only relative signs are physical; state the convention.
- **A zero-bias peak is not a Majorana.** Trivial Andreev states reproduce every local signature.
- **Classical topological waves have no quantised response**, only a count of interface modes; and continuum Chern numbers need a compact parameter space or a regularisation.
- **Topological order is not symmetry breaking.** The degenerate ground states on a torus have no local order parameter.

## Summary

| Equation | Meaning |
|---|---|
| $\mathbf{A}_n = i\langle u_n\vert\nabla_{\mathbf{k}}u_n\rangle$, $\Omega_n = \nabla_{\mathbf{k}}\times\mathbf{A}_n$ (1.2) | Berry connection and curvature of a band |
| $C_n = \frac{1}{2\pi}\int_{\text{BZ}}\Omega_n\,d^2k\in\mathbb{Z}$ (1.3) | Chern number: obstruction to a smooth gauge |
| $\Omega_\mp = \pm\frac12\hat{\mathbf{d}}\cdot(\partial_x\hat{\mathbf{d}}\times\partial_y\hat{\mathbf{d}})$ (1.4) | two-band curvature; $C$ is the degree of $\hat{\mathbf{d}}$ |
| $\sigma_{xy} = -(e^2/h)\sum C_n$ (1.6) | TKNN formula |
| $R_{xy} = h/\nu e^2$, $R_{xx}=0$ (2.1) | integer quantum Hall effect |
| $r = qs_r+pt_r$, $\sigma_{xy} = t_re^2/h$ (2.6) | Hall conductance of Hofstadter gaps |
| $\sigma_{xy} = (\partial\rho/\partial B)_\mu$ (2.7) | Streda formula |
| $R_K = h/e^2 = 25\,812.807\,459\ldots\ \Omega$ (2.8) | exact in the SI since 2019 |
| $W = \frac{1}{2\pi i}\oint d\ln(v+we^{ik})$ (3.2) | SSH winding number |
| $C_- = \frac12[\operatorname{sgn}(M-3\sqrt3t_2\sin\phi)-\operatorname{sgn}(M+3\sqrt3t_2\sin\phi)]$ (4.4) | Haldane phase diagram |
| $(-1)^\nu = \prod_{i}\prod_m\xi_{2m}(\boldsymbol\Gamma_i)$ (5.1) | Fu–Kane $\mathbb{Z}_2$ index |
| $\Psi_m = \prod(z_i-z_j)^me^{-\sum\lvert z\rvert^2/4\ell_B^2}$ (7.1) | Laughlin state, $\nu = 1/m$ |
| $e^* = e/m$, $\theta = \pi/m$ (7.3) | fractional charge and statistics |
| $\hat H = -\sum A_v-\sum B_p$ (8.1) | toric code; four ground states on a torus |
| $E = \pm\sqrt{(2t\cos k+\mu)^2+4\Delta^2\sin^2k}$ (9.3) | Kitaev chain; topological for $\lvert\mu\rvert<2t$ |
| $\frac12g\mu_BB>\sqrt{\Delta^2+\mu^2}$ (9.5) | nanowire topological criterion |
| $\langle S^z_0e^{i\pi\sum S^z}S^z_r\rangle = -4/9$ (10.2) | AKLT string order |
| $(C_-,C_0,C_+) = (-2,0,2)$ (12.3) | shallow-water bands; two equatorial modes |
| $\omega = ck$; $\omega = ck/2+\sqrt{c^2k^2/4+\beta c}$ (12.4) | Kelvin and Yanai waves |

## Further reading

**Textbooks and lecture notes**

- B. A. Bernevig and T. L. Hughes, *Topological Insulators and Topological Superconductors* (Princeton, 2013): the standard graduate text for Sections 1–6 and 9.
- J. K. Asbóth, L. Oroszlány and A. Pályi, *A Short Course on Topological Insulators* (Springer, Lecture Notes in Physics 919, 2016), arXiv:1509.02295: SSH, Thouless pump, QWZ and bulk-boundary correspondence.
- S. M. Girvin and K. Yang, *Modern Condensed Matter Physics* (Cambridge, 2019): the chapters on quantum Hall effects and topological insulators.
- D. Tong, *Lectures on the Quantum Hall Effect*, arXiv:1606.06687 (2016).
- D. Vanderbilt, *Berry Phases in Electronic Structure Theory* (Cambridge, 2018).
- X.-G. Wen, *Quantum Field Theory of Many-Body Systems* (Oxford, 2004): fractional quantum Hall effect and topological order.

**Reviews**

- D. Xiao, M.-C. Chang and Q. Niu, Rev. Mod. Phys. 82, 1959 (2010) (Berry phase effects in electronic properties).
- M. Z. Hasan and C. L. Kane, Rev. Mod. Phys. 82, 3045 (2010); X.-L. Qi and S.-C. Zhang, Rev. Mod. Phys. 83, 1057 (2011).
- C.-K. Chiu, J. C. Y. Teo, A. P. Schnyder and S. Ryu, Rev. Mod. Phys. 88, 035005 (2016) (classification).
- N. P. Armitage, E. J. Mele and A. Vishwanath, Rev. Mod. Phys. 90, 015001 (2018) (Weyl and Dirac semimetals).
- C. Nayak, S. H. Simon, A. Stern, M. Freedman and S. Das Sarma, Rev. Mod. Phys. 80, 1083 (2008) (non-abelian anyons).
- J. Alicea, Rep. Prog. Phys. 75, 076501 (2012) (Majorana fermions in solid-state systems).
- T. Ozawa et al., Rev. Mod. Phys. 91, 015006 (2019) (topological photonics).

**Key papers**

- K. von Klitzing, G. Dorda and M. Pepper, Phys. Rev. Lett. 45, 494 (1980); D. C. Tsui, H. L. Störmer and A. C. Gossard, Phys. Rev. Lett. 48, 1559 (1982).
- R. B. Laughlin, Phys. Rev. B 23, 5632 (1981); Phys. Rev. Lett. 50, 1395 (1983); D. J. Thouless, M. Kohmoto, M. P. Nightingale and M. den Nijs, Phys. Rev. Lett. 49, 405 (1982); D. R. Hofstadter, Phys. Rev. B 14, 2239 (1976).
- T. Fukui, Y. Hatsugai and H. Suzuki, J. Phys. Soc. Jpn. 74, 1674 (2005).
- W. P. Su, J. R. Schrieffer and A. J. Heeger, Phys. Rev. Lett. 42, 1698 (1979); F. D. M. Haldane, Phys. Rev. Lett. 61, 2015 (1988); X.-L. Qi, Y.-S. Wu and S.-C. Zhang, Phys. Rev. B 74, 085308 (2006).
- C. L. Kane and E. J. Mele, Phys. Rev. Lett. 95, 226801 and 146802 (2005); B. A. Bernevig, T. L. Hughes and S.-C. Zhang, Science 314, 1757 (2006); M. König et al., Science 318, 766 (2007); L. Fu and C. L. Kane, Phys. Rev. B 76, 045302 (2007).
- D. P. Arovas, J. R. Schrieffer and F. Wilczek, Phys. Rev. Lett. 53, 722 (1984); H. Bartolomei et al., Science 368, 173 (2020), arXiv:2006.13157; J. Nakamura, S. Liang, G. C. Gardner and M. J. Manfra, Nat. Phys. 16, 931 (2020), arXiv:2006.14115.
- A. Yu. Kitaev, Phys.-Usp. 44, 131 (2001), arXiv:cond-mat/0010440; Ann. Phys. 303, 2 (2003), arXiv:quant-ph/9707021; X.-G. Wen and Q. Niu, Phys. Rev. B 41, 9377 (1990).
- Microsoft Azure Quantum, Nature 638, 651 (2025), arXiv:2401.09549, with its peer-review file; H. F. Legg, arXiv:2502.19560 and arXiv:2503.08944; T. Dvir et al., Nature 614, 445 (2023).
- I. Affleck, T. Kennedy, E. H. Lieb and H. Tasaki, Phys. Rev. Lett. 59, 799 (1987); F. Pollmann, A. M. Turner, E. Berg and M. Oshikawa, Phys. Rev. B 81, 064439 (2010).
- R. Bistritzer and A. H. MacDonald, PNAS 108, 12233 (2011); H. Park et al., Nature 622, 74 (2023); J. Cai et al., Nature 622, 63 (2023); Z. Lu et al., Nature 626, 759 (2024).
- Z. Wang, Y. Chong, J. D. Joannopoulos and M. Soljačić, Nature 461, 772 (2009); P. Delplace, J. B. Marston and A. Venaille, Science 358, 1075 (2017), arXiv:1702.07583; T. Matsuno, J. Meteorol. Soc. Jpn. 44, 25 (1966).
