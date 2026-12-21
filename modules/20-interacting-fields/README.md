# Module 20: Interacting fields

## Overview

[Module 19](../19-free-quantum-fields/README.md) quantised fields whose equations of motion are linear. Every mode was an independent oscillator, nothing scattered, nothing decayed. This module adds interactions, terms in the Lagrangian of cubic and higher order in the fields, and builds the machinery that turns such a Lagrangian into numbers that are measured: cross sections, decay rates and lifetimes. The machinery is perturbation theory organised by Feynman diagrams. It rests on four results derived here: the Dyson series for the time-evolution operator in the interaction picture, the Gell-Mann–Low formula that expresses correlation functions of the interacting vacuum in terms of free fields, Wick's theorem that reduces products of free fields to products of propagators, and the LSZ reduction formula that extracts scattering amplitudes from correlation functions.

The reader already knows the structure. An amplitude expanded in powers of the coupling is a Born series ([Module 09](../09-scattering-theory/README.md)); the full propagator obeys a Dyson equation with a self-energy, as the mean wavefield in a random medium does; and the Källén–Lehmann representation is the resolvent of Module 09 in relativistic dress. What is new is that particles are created and destroyed, that loops contain divergent integrals over all momenta, and that the divergences can be absorbed into a few measured parameters. Sections 8 and 9 do the first loops in full; renormalisation proper is [Module 22](../22-renormalization-eft/README.md).

Two theories are used throughout: $\phi^4$ theory, a scalar with a quartic self-interaction, and Yukawa theory, a Dirac fermion coupled to a scalar, which is exactly how the Higgs couples to fermions. The applications carry real numbers: the range of the nuclear force from pion exchange, the Higgs branching ratios, and the muon lifetime from Fermi theory, worked through to $2.197\ \mu\text{s}$.

**Prerequisites.** [Module 09](../09-scattering-theory/README.md) (Lippmann–Schwinger equation, Born series, T-matrix, optical theorem, resolvent and its analytic structure), [Module 19](../19-free-quantum-fields/README.md) (canonical quantisation, Feynman propagators $D_F$ and $S_F$, relativistic normalisation). Also used: the interaction picture of [Module 08](../08-time-dependent-dynamics/README.md), large-order behaviour and Borel summation from [Module 07](../07-approximation-methods/README.md), Section 7, and the Dirac traces of [Module 18](../18-relativistic-qm/README.md), (4.8)–(4.9).

**Units.** Natural units, $\hbar=c=1$, metric $\eta=\operatorname{diag}(+1,-1,-1,-1)$, conventions of Peskin and Schroeder, as on the [notation page](../notation.md). Conversions: $\hbar c=197.327\ \text{MeV fm}$, $\hbar=6.582\times10^{-25}\ \text{GeV s}$, $1\ \text{GeV}^{-2}=0.3894\ \text{mb}$.

**Learning objectives.** After this module you will be able to

- derive the Dyson series and the Gell-Mann–Low formula, and prove Wick's theorem;
- draw every Feynman diagram of $\phi^4$ and Yukawa theory to a given order, compute its symmetry factor, and write its value in position and momentum space, including fermion signs;
- distinguish disconnected, connected, amputated and one-particle-irreducible diagrams, and sum the self-energy into the full propagator;
- derive the Källén–Lehmann representation and the LSZ formula, and compute decay rates and cross sections with two-, three- and $n$-body phase space;
- take the non-relativistic limit of a tree amplitude, recover a potential, and identify the diagram expansion with the Born series;
- evaluate one-loop integrals with Feynman parameters, Wick rotation, cutoff and dimensional regularisation, and say which parts depend on the regulator;
- check a loop amplitude against the optical theorem, cutting rules and a dispersion relation;
- use zero-dimensional field theory to count diagrams and see why the series is asymptotic.

## Bridge from wave physics

| Interacting field theory | Wave physics | Where the map fails |
|---|---|---|
| Dyson series for $U(t,t_0)$ | Neumann (Born) series for the wavefield in a perturbed medium | Exact; the series is in time-ordered products because the "perturbation" is an operator |
| Feynman diagram expansion of a $2\to2$ amplitude | Multiple-scattering series | Vertices create and destroy waves; loops, crossed boxes and pair creation have no fixed-number counterpart |
| Tree-level exchange of a massive particle | Static Green's function of $(-\nabla^2+\mu^2)$: the screened, evanescent field of a point source | Exact in the static limit (Section 7.3) |
| Self-energy $\Sigma$, Dyson equation $G=G_0+G_0\Sigma G$ | Mean (coherent) wave in a random medium: Foldy–Lax, Bourret; $\operatorname{Im}\Sigma$ is scattering attenuation | In a random medium $\Sigma$ comes from averaging over realisations; in field theory from the fluctuations of the vacuum, with no average taken |
| Wick's theorem | Isserlis' theorem: moments of a Gaussian random field are sums of products of covariances | The "covariance" $D_F$ is complex and time-ordered; for fermions the sum carries signs |
| Optical theorem, unitarity | Energy conservation; extinction theorem | None (Module 09, Section 5.2) |
| Dispersion relation for a loop amplitude | Kramers–Kronig relation between attenuation and velocity dispersion ($Q$ and $c(\omega)$) | Mathematically identical (Section 9.3). The variable is $s=E_{\rm cm}^2$ instead of $\omega$ |
| Ultraviolet divergence of a loop | Divergent self-field of a point scatterer in 3D; the Helmholtz $G(\mathbf r,\mathbf r)$ is infinite | In the seismic problem the scatterer has a size. Field theory has no known size and absorbs the divergence into measured constants |
| Running coupling, $\lambda$ growing like $\ln s$ | Logarithmic velocity dispersion of a constant-$Q$ Earth | Same mathematics; the physical origin (virtual pairs) has no seismic analogue |

The deepest point of contact is the Born series. A seismologist knows that first-order scattering misses multiples and violates energy conservation, and that a trapped mode cannot appear at any finite order. All three statements carry over. What does not is the fixed cast of characters: a scattered wave can turn into a different kind of wave, or into several, which is why the expansion is organised by diagrams rather than by scattering order alone.

## 1. The interaction picture and the Dyson series

### 1.1 Splitting the Hamiltonian

Take $\phi^4$ theory,

$$
\mathcal L=\tfrac12\partial_\mu\phi\,\partial^\mu\phi-\tfrac12m^2\phi^2-\frac{\lambda}{4!}\phi^4,
\qquad
H=H_0+H_{\rm int},\qquad H_{\rm int}=\int d^3x\,\frac{\lambda}{4!}\phi^4 .
\tag{1.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\phi(x)$ | real scalar field | mass dimension 1 |
| $m$ | mass parameter | mass dimension 1 |
| $\lambda$ | quartic coupling; the $4!$ cancels the permutations of four identical fields | dimensionless in four dimensions |
| $H_0$ | free Klein–Gordon Hamiltonian of Module 19, (2.4) | mass dimension 1 |
| $H_{\rm int}$ | interaction Hamiltonian; $=-L_{\rm int}$ because the interaction contains no time derivatives | mass dimension 1 |

The second theory is Yukawa theory, a Dirac field $\psi$ of mass $m_\psi$ and a real scalar of mass $M$,

$$
\mathcal L_{\rm Yuk}=\bar\psi(i\not{\partial}-m_\psi)\psi+\tfrac12(\partial\phi)^2-\tfrac12M^2\phi^2-g\,\phi\,\bar\psi\psi .
\tag{1.2}
$$

- $g$: Yukawa coupling (dimensionless). The Higgs field couples to each fermion $f$ in this way with $g=m_f/v$, $v=246.22\ \text{GeV}$ (Worked example 2).

A coupling's mass dimension matters. With $[\phi]=1$ and $[\psi]=3/2$, the action is dimensionless only if $[\lambda]=0$ and $[g]=0$. A $\phi^3$ coupling has dimension 1 and a four-fermion coupling $G_F(\bar\psi\psi)^2$ has dimension $-2$. Section 8.4 shows that this number fixes how fast loops diverge.

### 1.2 The interaction picture

Fix a reference time $t_0$. Define interaction-picture fields by evolving the Heisenberg field at $t_0$ with $H_0$ alone:

$$
\phi_I(t,\mathbf x)=e^{iH_0(t-t_0)}\,\phi(t_0,\mathbf x)\,e^{-iH_0(t-t_0)} .
$$

(No new symbols.) Because $H_0$ is the free Hamiltonian, $\phi_I$ is exactly the free field of Module 19, with mode expansion $\int\frac{d^3p}{(2\pi)^3}\frac{1}{\sqrt{2E_{\mathbf p}}}(a_{\mathbf p}e^{-ip\cdot x}+a^\dagger_{\mathbf p}e^{ip\cdot x})$. The full Heisenberg field is $\phi(x)=U^\dagger(t,t_0)\,\phi_I(x)\,U(t,t_0)$ with

$$
U(t,t_0)=e^{iH_0(t-t_0)}e^{-iH(t-t_0)},\qquad
i\frac{\partial}{\partial t}U(t,t_0)=H_I(t)\,U(t,t_0),\qquad H_I(t)=e^{iH_0(t-t_0)}H_{\rm int}e^{-iH_0(t-t_0)}=\int d^3x\,\frac{\lambda}{4!}\phi_I^4 .
\tag{1.3}
$$

**Symbols**

- $U(t,t_0)$: interaction-picture evolution operator (dimensionless, unitary), $U(t_0,t_0)=1$.
- $H_I(t)$: interaction Hamiltonian written in terms of interaction-picture fields.

This is Module 08's construction applied to a field. The differential equation is equivalent to $U(t,t_0)=1-i\int_{t_0}^tdt_1\,H_I(t_1)U(t_1,t_0)$, and iterating it gives a Neumann series:

$$
U(t,t_0)=1+(-i)\int_{t_0}^{t}dt_1H_I(t_1)+(-i)^2\int_{t_0}^{t}dt_1\int_{t_0}^{t_1}dt_2\,H_I(t_1)H_I(t_2)+\cdots
$$

In the $n$-th term the operators stand in time order, latest to the left. Integrating instead over the whole cube $[t_0,t]^n$ with the time-ordering symbol $\mathsf T$ counts each ordering $n!$ times, so

$$
U(t,t_0)=\sum_{n=0}^\infty\frac{(-i)^n}{n!}\int_{t_0}^{t}\!dt_1\cdots\int_{t_0}^{t}\!dt_n\;\mathsf T\{H_I(t_1)\cdots H_I(t_n)\}\equiv\mathsf T\exp\Big[-i\int_{t_0}^{t}dt'\,H_I(t')\Big].
\tag{1.4}
$$

- $\mathsf T$: time ordering, later times to the left.

This is the Dyson series, the time-domain Born series for the evolution operator. For $t_1>t_2>t_3$ one has $U(t_1,t_2)U(t_2,t_3)=U(t_1,t_3)$, and the same formula defines $U(t_1,t_2)$ for any pair of times.

### 1.3 The interacting vacuum: the Gell-Mann–Low formula

Correlation functions of the interacting theory are vacuum expectation values in the true ground state $\lvert\Omega\rangle$ of $H$, not in the free vacuum $\lvert0\rangle$ of $H_0$. The interaction picture reaches $\lvert\Omega\rangle$ from $\lvert0\rangle$ by the same device that selects the vacuum in the Feynman propagator (Module 19, Section 3.3). Expand $\lvert0\rangle$ in eigenstates of $H$ and evolve for a long time with a slightly complex time:

$$
e^{-iHT}\lvert0\rangle=e^{-iE_0T}\lvert\Omega\rangle\langle\Omega\vert0\rangle+\sum_{n\neq0}e^{-iE_nT}\lvert n\rangle\langle n\vert0\rangle\ \xrightarrow{\ T\to\infty(1-i\epsilon)\ }\ e^{-iE_0T}\lvert\Omega\rangle\langle\Omega\vert0\rangle ,
$$

- $E_0$: ground-state energy of $H$; $E_n>E_0$: excited states; $\epsilon>0$ small.

because every excited state is damped by $e^{-(E_n-E_0)\epsilon T}$ relative to the ground state. The assumption is $\langle\Omega\vert0\rangle\neq0$: the free vacuum overlaps the interacting one. Since $H_0\lvert0\rangle=0$, $e^{-iH(T+t_0)}\lvert0\rangle=U(t_0,-T)\lvert0\rangle$, so $\lvert\Omega\rangle$ is $U(t_0,-T)\lvert0\rangle$ up to a constant. Insert this on both sides of $\phi(x)\phi(y)$ with $x^0>y^0$, write each Heisenberg field as $U^\dagger\phi_IU$, compose the $U$'s, and divide by $\langle\Omega\vert\Omega\rangle=1$ written the same way, which removes the unknown phases and overlaps. The result, for any number of fields,

$$
\langle\Omega\vert\mathsf T\{\phi(x_1)\cdots\phi(x_n)\}\vert\Omega\rangle=\lim_{T\to\infty(1-i\epsilon)}\frac{\langle0\vert\mathsf T\big\{\phi_I(x_1)\cdots\phi_I(x_n)\exp\big[-i\int_{-T}^{T}dt\,H_I(t)\big]\big\}\vert0\rangle}{\langle0\vert\mathsf T\big\{\exp\big[-i\int_{-T}^{T}dt\,H_I(t)\big]\big\}\vert0\rangle},
\tag{1.5}
$$

- $\langle\Omega\vert\mathsf T\{\cdots\}\vert\Omega\rangle$: the $n$-point correlation (Green's) function of the interacting theory.

is the Gell-Mann–Low formula (Gell-Mann and Low 1951; the algebra is set out step by step in Peskin and Schroeder, Section 4.2). The right-hand side involves only free fields and the free vacuum, so it can be expanded in $\lambda$. The path-integral form of (1.5), a ratio of functional integrals, is [Module 23](../23-gauge-theories/README.md); Section 4 does it for a field theory with no spacetime.

## 2. Wick's theorem and Feynman diagrams

### 2.1 Wick's theorem

Split the free field into its annihilation and creation parts, $\phi_I=\phi^++\phi^-$, with $\phi^+\propto a$ and $\phi^-\propto a^\dagger$. Normal ordering $N\{\cdots\}$ moves every $\phi^+$ to the right, so $\langle0\vert N\{\cdots\}\vert0\rangle=0$ for any product of fields. For $x^0>y^0$,

$$
\phi_I(x)\phi_I(y)=N\{\phi_I(x)\phi_I(y)\}+[\phi^+(x),\phi^-(y)],\qquad[\phi^+(x),\phi^-(y)]=D(x-y),
$$

where $D(x-y)=\langle0\vert\phi(x)\phi(y)\vert0\rangle$ is a c-number (Module 19, (3.1)). With the opposite time order the roles of $x$ and $y$ exchange, so $\mathsf T\{\phi_I(x)\phi_I(y)\}=N\{\phi_I(x)\phi_I(y)\}+D_F(x-y)$. Call $D_F(x-y)$ the **contraction** of the two fields. The theorem is

$$
\mathsf T\{\phi_I(x_1)\phi_I(x_2)\cdots\phi_I(x_n)\}=N\{\phi_I(x_1)\cdots\phi_I(x_n)+\text{all possible contractions}\},
\tag{2.1}
$$

where "all possible contractions" means every way of replacing one or more pairs of fields by $D_F$ of their separation, with the remaining fields left inside $N$.

*Proof by induction.* Suppose (2.1) holds for $n-1$ fields, and relabel so that $x_1$ is the latest time. Then $\mathsf T\{\phi_1\cdots\phi_n\}=(\phi_1^++\phi_1^-)\,\mathsf T\{\phi_2\cdots\phi_n\}$, and by hypothesis the second factor is a normal-ordered sum. The $\phi_1^-$ term is already normal ordered. Moving $\phi_1^+$ to the right through each $\phi_k^-$ produces a commutator $[\phi_1^+,\phi_k^-]=D(x_1-x_k)$, which equals $D_F(x_1-x_k)$ because $x_1^0>x_k^0$. The result is every term of the induction hypothesis with $\phi_1$ either left uncontracted or contracted with each of the other fields in turn, which is (2.1) for $n$ fields. $\square$

Taking the vacuum expectation value kills every term that leaves a field uncontracted:

$$
\langle0\vert\mathsf T\{\phi_I(x_1)\cdots\phi_I(x_{2k})\}\vert0\rangle=\sum_{\text{pairings}}\ \prod_{\text{pairs}}D_F(x_i-x_j),
\tag{2.2}
$$

(no new symbols) a sum of $(2k-1)!!$ terms, and zero for an odd number of fields. A geophysicist has seen (2.2) for real random variables: it is Isserlis' theorem for the moments of a zero-mean Gaussian field, with $D_F$ in place of the covariance. The free vacuum is a Gaussian state (Module 19, Section 3.4), and that is the whole reason Wick's theorem holds. An interacting vacuum is not Gaussian, which is what the expansion of the exponential in (1.5) corrects order by order.

**Fermions.** For the Dirac field the contraction is $\psi(x)\bar\psi(y)\to S_F(x-y)$ (Module 19, (6.8)), and $\psi\psi$, $\bar\psi\bar\psi$ contract to zero. Because fermion fields anticommute, (2.1) holds with a sign $(-1)^P$ on each term, where $P$ is the number of transpositions needed to bring each contracted pair next to each other. These signs are the exclusion principle, and they produce the $-1$ for every closed fermion loop and the relative signs between exchange diagrams in Section 3.2.

### 2.2 Diagrams in position space

Apply (1.5) and (2.2) to the two-point function at first order in $\lambda$. The numerator contains

$$
\Big\langle0\Big\vert\mathsf T\Big\{\phi(x)\phi(y)\Big(\frac{-i\lambda}{4!}\Big)\int d^4z\,\phi(z)^4\Big\}\Big\vert0\Big\rangle
=3\Big(\frac{-i\lambda}{4!}\Big)D_F(x-y)\!\int\! d^4z\,D_F(z-z)^2+12\Big(\frac{-i\lambda}{4!}\Big)\!\int\! d^4z\,D_F(x-z)D_F(z-z)D_F(z-y).
$$

(No new symbols.) In the second term $\phi(x)$ can be contracted with any of the four $\phi(z)$, $\phi(y)$ with any of the remaining three, and the last two with each other: 12 ways. Each term is drawn as a diagram: a point for each external coordinate, a four-line vertex for each $z$, a line for each $D_F$. The first term is a free propagator times a disconnected "figure-eight" vacuum bubble; the second is the tadpole, a propagator with a loop attached at one vertex.

The factor $1/4!$ is almost always cancelled by the number of ways of attaching lines to a vertex, and $1/n!$ from the exponential by the number of ways of permuting $n$ vertices. What is left over is the **symmetry factor** $S$ of the diagram, the number of permutations of lines and vertices that leave the diagram unchanged. Here $12/4!=1/2$, so $S=2$ for the tadpole (swapping the two ends of the loop), and $3/4!=1/8$, so $S=8$ for the figure-eight (swap the ends of either loop, and swap the loops). The **position-space Feynman rules** for $\langle\Omega\vert\mathsf T\{\phi(x_1)\cdots\phi(x_n)\}\vert\Omega\rangle$ in $\phi^4$ theory are:

1. a line between points $x$ and $y$: $D_F(x-y)$;
2. a vertex at $z$: $-i\lambda\int d^4z$;
3. an external point: 1;
4. divide by the symmetry factor $S$.

$S$ is a product of a factor 2 for each line that starts and ends on the same vertex, $\ell!$ for each set of $\ell$ lines joining the same two vertices, and further factors for symmetries that exchange vertices. Section 4 checks these rules by brute-force enumeration of Wick pairings.

### 2.3 Vacuum bubbles cancel

Let $V_1,V_2,\dots$ be the values of the distinct connected vacuum bubbles (diagrams with no external points), each including its own symmetry factor. A general diagram in the numerator of (1.5) is a piece connected to the external points times $n_i$ copies of each bubble $V_i$. The $n_i$ identical copies can be permuted, which is one more symmetry, so the diagram carries $\prod_iV_i^{n_i}/n_i!$. Summing over all $n_i$ independently,

$$
\text{numerator of (1.5)}=\Big(\sum\text{diagrams with no vacuum bubbles}\Big)\times\exp\Big(\sum_iV_i\Big),
\tag{2.3}
$$

(no new symbols) and the denominator is the same exponential alone. So the correlation function is the sum of all diagrams with no disconnected vacuum bubbles. The bubbles are not meaningless: $\exp(\sum_iV_i)=\langle0\vert U(T,-T)\vert0\rangle\propto e^{-iE_0\cdot2T}$, and each bubble is proportional to $\int d^4z=\mathcal V\cdot2T$ (spatial volume $\mathcal V$), so the bubbles compute the vacuum energy density $E_0/\mathcal V$. For the figure-eight, $E_0/\mathcal V=\lambda D_F(0)^2/8=\tfrac{\lambda}{8}\langle0\vert\phi^2\vert0\rangle^2$, which is first-order perturbation theory, $\langle0\vert\tfrac{\lambda}{4!}\phi^4\vert0\rangle$ with the Gaussian fourth moment $3\langle\phi^2\rangle^2$. The same logic makes the logarithm of the vacuum-to-vacuum amplitude the sum of *connected* bubbles only; Section 4 tests it.

## 3. Momentum space, Yukawa theory, and the structure of diagrams

### 3.1 Momentum-space rules for $\phi^4$

Insert $D_F(x-y)=\int\frac{d^4p}{(2\pi)^4}\frac{i\,e^{-ip\cdot(x-y)}}{p^2-m^2+i\epsilon}$ into each line of a position-space diagram. The integral over each vertex position, $\int d^4z\,e^{-i(p_1+p_2-p_3-p_4)\cdot z}=(2\pi)^4\delta^4(p_1+p_2-p_3-p_4)$, enforces four-momentum conservation at that vertex. What remains is

1. each internal line with momentum $p$: $\dfrac{i}{p^2-m^2+i\epsilon}$;
2. each vertex: $-i\lambda$, with momentum conserved;
3. each momentum not fixed by conservation: $\int\frac{d^4\ell}{(2\pi)^4}$;
4. divide by $S$; one overall factor $(2\pi)^4\delta^4(\sum p_{\rm in}-\sum p_{\rm out})$ per connected piece.

With $I$ internal lines and $V$ vertices there are $I$ momenta, $V$ delta functions, one of which survives as overall conservation, so

$$
L=I-V+1
\tag{3.1}
$$

- $L$: number of independent loop momenta (number of loops).

Tree diagrams have $L=0$ and no integrals; each loop brings an unrestricted four-momentum integral, where divergences can arise. Internal lines are off shell, $p^2\neq m^2$; these "virtual particles" are Fourier components of the Green's function between two vertices, as evanescent components in a near-field calculation are not propagating waves.

### 3.2 Yukawa theory

For the Lagrangian (1.2), with fermion lines carrying arrows in the direction of fermion number flow:

| Element | Factor |
|---|---|
| scalar propagator, momentum $q$ | $\dfrac{i}{q^2-M^2+i\epsilon}$ |
| fermion propagator, momentum $p$ along the arrow | $\dfrac{i(\not{p}+m_\psi)}{p^2-m_\psi^2+i\epsilon}$ |
| vertex | $-ig$ |
| incoming fermion / outgoing fermion | $u^s(p)$ / $\bar u^s(p)$ |
| incoming antifermion / outgoing antifermion | $\bar v^s(p)$ / $v^s(p)$ |
| external scalar | 1 |
| closed fermion loop | $-\operatorname{Tr}[\cdots]$ |

Spinor factors are written against the arrow, so that a fermion line reads $\bar u\cdots u$ from its end to its start. The external factors come from contracting a field with an external state, $\psi(x)\lvert\mathbf p,s\rangle=u^s(p)e^{-ip\cdot x}\lvert0\rangle$ and so on, using the mode expansion of Module 19, (6.3). The relative sign between diagrams is fixed by the number of fermion-field transpositions. For fermion–fermion scattering $\psi(p_1)\psi(p_2)\to\psi(p_1')\psi(p_2')$ there are two tree diagrams, scalar exchange in the $t$ channel and in the $u$ channel, and

$$
i\mathcal M=(-ig)^2\left[\bar u(p_1')u(p_1)\,\frac{i}{t-M^2}\,\bar u(p_2')u(p_2)-\bar u(p_2')u(p_1)\,\frac{i}{u-M^2}\,\bar u(p_1')u(p_2)\right],
\tag{3.2}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\mathcal M$ | invariant amplitude, defined in (5.1) | mass dimension 0 for $2\to2$ |
| $s=(p_1+p_2)^2$, $t=(p_1-p_1')^2$, $u=(p_1-p_2')^2$ | Mandelstam invariants; $s+t+u=\sum m_i^2$ | mass dimension 2 |

with spin labels suppressed. The minus sign is Fermi statistics: the amplitude is antisymmetric under exchange of the two outgoing fermions. The overall sign of (3.2) is convention; only the relative sign is physical.

### 3.3 Connected, amputated and one-particle-irreducible diagrams

Three classes of diagram matter. A diagram is **connected** if every part is joined to every other. It is **amputated** if the propagators on its external legs, together with every correction on those legs, are removed. It is **one-particle irreducible** (1PI) if it stays connected after any single internal line is cut. The four-point function at order $\lambda^2$ contains the connected one-loop "fish" diagrams in the $s$, $t$ and $u$ channels (each $S=2$), which are 1PI, and diagrams with a tadpole on an external leg, which are connected but not 1PI and are removed by amputation.

Let $-i\Sigma(p^2)$ be the sum of all amputated 1PI two-point diagrams, the **self-energy**. Any two-point diagram is a chain of 1PI blobs joined by single propagators, so the full propagator is a geometric series:

$$
\int d^4x\,e^{ip\cdot x}\langle\Omega\vert\mathsf T\{\phi(x)\phi(0)\}\vert\Omega\rangle=\frac{i}{p^2-m_0^2}+\frac{i}{p^2-m_0^2}(-i\Sigma)\frac{i}{p^2-m_0^2}+\cdots=\frac{i}{p^2-m_0^2-\Sigma(p^2)+i\epsilon},
\tag{3.3}
$$

**Symbols**

- $m_0$: the mass parameter in the Lagrangian, now distinguished from the physical mass $m$; $\Sigma(p^2)$: self-energy (mass dimension 2).

This is Dyson's equation, $G=G_0+G_0\Sigma G$, the same equation as (2.6) of Module 09 with the potential replaced by the self-energy, and the same equation that governs the mean wavefield in a random medium. The physical mass is the pole, $m^2=m_0^2+\Sigma(m^2)$, and the residue there is

$$
Z=\Big[1-\frac{d\Sigma}{dp^2}\Big\vert_{p^2=m^2}\Big]^{-1}.
\tag{3.4}
$$

- $Z$: field-strength renormalisation, the residue of the full propagator at its pole (dimensionless).

If $\Sigma$ acquires an imaginary part at $p^2=m^2$, which happens when the particle can decay, the pole leaves the real axis. Near it the propagator is $iZ/(p^2-m^2+im\Gamma)$ with $\operatorname{Im}\Sigma(m^2)=-m\Gamma$, the relativistic Breit–Wigner form; Section 9 shows that this $\Gamma$ is the decay rate. In the random-medium analogue, $\operatorname{Im}\Sigma$ is the attenuation of the coherent wave by scattering out of it.

## 4. Zero-dimensional field theory

A field theory in zero dimensions has one point and no derivatives, so its "path integral" is one ordinary integral. Every combinatorial statement of Sections 2 and 3 can be checked against an exact answer, and the behaviour of the series at large order, which in four dimensions is a research problem, can be seen completely. Take

$$
Z(\lambda)=\int_{-\infty}^{\infty}\frac{d\phi}{\sqrt{2\pi}}\exp\Big(-\frac{\phi^2}{2}-\frac{\lambda}{4!}\phi^4\Big)=\sqrt{\frac{3}{2\pi\lambda}}\,e^{3/4\lambda}\,K_{1/4}\Big(\frac{3}{4\lambda}\Big),
\tag{4.1}
$$

**Symbols**

- $\phi$: a single real variable (dimensionless); $\lambda>0$: coupling (dimensionless); $K_\nu$: modified Bessel function of the second kind.

normalised so that $Z(0)=1$. Gaussian moments are $\langle\phi^{2k}\rangle_0=(2k-1)!!$, the number of complete pairings of $2k$ objects: Wick's theorem with a propagator equal to 1. Expanding the exponential,

$$
Z(\lambda)\sim\sum_{n=0}^{\infty}a_n\lambda^n,\qquad a_n=\frac{(-1)^n\,(4n-1)!!}{n!\,(4!)^n}=\sum_{\substack{\text{vacuum diagrams}\\ \text{with }n\text{ vertices}}}\frac{(-1)^n}{S}.
\tag{4.2}
$$

- $a_n$: coefficient of $\lambda^n$; $S$: symmetry factor of each diagram, as in Section 2.2.

The second equality is the content of the Feynman rules: every diagram evaluates to $(-1)^n/S$ because propagators are 1 and vertices $-\lambda$. At $n=1$, $3/24=1/8$, the figure-eight. At $n=2$, $a_2=35/384$. Script `01` enumerates all $7!!=105$ pairings of two four-legged vertices and sorts them by the number of lines joining the vertices: 9 pairings give the disconnected product of two figure-eights ($1/(2!\cdot8^2)=1/128$), 72 give the diagram with two lines between the vertices and a loop on each ($S=16$), and 24 give the four-line "watermelon" ($S=48$). Indeed $1/128+1/16+1/48=35/384$.

The logarithm keeps only connected diagrams (Section 2.3), and the two-point function $G=\langle\phi^2\rangle$ divided by its own vacuum bubbles gives a Dyson equation with a self-energy. Script `01` computes, in exact rational arithmetic,

$$
\ln Z=-\frac{\lambda}{8}+\frac{\lambda^2}{12}-\frac{11\lambda^3}{96}+\cdots,\qquad \frac{\lambda^2}{12}=\frac{\lambda^2}{16}+\frac{\lambda^2}{48},
\tag{4.3}
$$

so the disconnected $1/128$ has gone, and

$$
G=1-\frac{\lambda}{2}+\frac{2\lambda^2}{3}-\cdots=\frac{1}{1+\Sigma},\qquad \Sigma=\frac{\lambda}{2}-\frac{5\lambda^2}{12}+\frac{5\lambda^3}{6}-\cdots
\tag{4.4}
$$

- $G$: full two-point function (dimensionless); $\Sigma$: zero-dimensional self-energy, minus the sum of 1PI two-point diagrams (the sign makes $1+\Sigma$ the "mass squared").

At order $\lambda^2$ the two-point function has three diagrams: the chain of two tadpoles ($S=4$), the tadpole with a second tadpole on its loop ($S=4$), and the sunset ($S=6$): $\tfrac14+\tfrac14+\tfrac16=\tfrac23$. The chain is one-particle reducible and is generated by the geometric series; only the other two enter $\Sigma$, as $-(\tfrac14+\tfrac16)=-\tfrac{5}{12}$.

**Large orders.** Using $(4n-1)!!=2^{2n}\Gamma(2n+\tfrac12)/\sqrt\pi$ and the duplication formula, (4.2) can be written exactly as $a_n=(-\tfrac23)^n\Gamma(n+\tfrac14)\Gamma(n+\tfrac34)/(\sqrt2\,\pi\,n!)$, so

$$
a_n\simeq\Big(-\frac{2}{3}\Big)^n\frac{(n-1)!}{\sqrt2\,\pi}\Big[1-\frac{3}{16n}+O(n^{-2})\Big],\qquad n\to\infty .
\tag{4.5}
$$

(No new symbols.) The coefficients grow factorially, so the series has zero radius of convergence. In zero dimensions all diagrams have the same magnitude, so the factorial is purely a count: the number of diagrams with $n$ vertices grows like $n!$. Dyson's argument (Module 07, Section 7.2) explains the rate. For $\lambda<0$ the integral (4.1) diverges at large $\phi$; continued from $\lambda>0$ it acquires an imaginary part controlled by the non-trivial saddle point of the exponent $\mathcal S(\phi)=\phi^2/2+\lambda\phi^4/24$, at $\phi^2=-6/\lambda$, where $\mathcal S=3/(2\lvert\lambda\rvert)$. So $\operatorname{Im}Z\propto e^{-3/(2\lvert\lambda\rvert)}$, and the dispersion integral of Module 07, (7.4), turns $e^{-3/2\lvert\lambda\rvert}$ into coefficients growing like $(2/3)^nn!$. The partial sums at fixed $\lambda$ are best near order $n^*\approx3/(2\lambda)$ with error of order $e^{-3/(2\lambda)}$: at $\lambda=0.1$, script `01` finds the best truncation at order 15 with error $2\times10^{-8}$.

**Borel summation.** Dividing $a_n$ by $n!$ removes the growth. The Borel transform and the Borel sum are

$$
B(t)=\sum_{n=0}^\infty\frac{a_n}{n!}t^n={}_2F_1\Big(\tfrac14,\tfrac34;1;-\tfrac{2t}{3}\Big),\qquad Z(\lambda)=\int_0^\infty e^{-t}\,B(\lambda t)\,dt ,
\tag{4.6}
$$

- $B(t)$: Borel transform (dimensionless); $t$: Borel variable; ${}_2F_1$: Gauss hypergeometric function.

where the hypergeometric form follows from the exact $a_n$ above with $\Gamma(\tfrac14)\Gamma(\tfrac34)=\pi\sqrt2$. $B$ has a branch point at $t=-3/2$, the saddle-point action, and none on the positive axis, so the integral exists and the series is Borel summable to the exact $Z$. Script `01` reconstructs $B$ from the first $N$ coefficients by the conformal map $\lambda t=6w/(1-w)^2$, which sends the $t$-plane cut along $(-\infty,-3/2]$ onto the unit disc $\lvert w\rvert<1$, and gets $Z(1)$ to $10^{-12}$ from 20 coefficients, where the best partial sum is wrong by $4\times10^{-2}$ (figure in the Computational lab).

In four dimensions the counting, the cancellation of bubbles and the Dyson resummation carry over exactly, and so does factorial growth from the number of diagrams, which Lipatov (1977) computed from the saddle point of the field-theory path integral as done here for one variable. Four-dimensional theories have a second source of factorial growth, single diagrams whose loop integrals grow factorially (renormalons, [Module 22](../22-renormalization-eft/README.md)). Borel summability has been proved for $\phi^4$ in two and three spacetime dimensions, not in four. QED is unaffected in practice: its optimal order is of order $1/\alpha\approx137$.

## 5. The S-matrix, the Källén–Lehmann representation and LSZ reduction

### 5.1 The S-matrix

Experiments prepare separated wave packets in the far past and detect them in the far future. The *in* states $\lvert\alpha\ \text{in}\rangle$ are eigenstates of the full $H$ that look like free particles with momenta $\alpha$ at $t\to-\infty$; *out* states look free at $t\to+\infty$. The S-matrix is their overlap, $S_{\beta\alpha}=\langle\beta\ \text{out}\vert\alpha\ \text{in}\rangle$, and its non-trivial part defines the invariant amplitude:

$$
\langle p_1\cdots p_n\vert\, iT\,\vert k_1\cdots k_m\rangle=(2\pi)^4\delta^4\Big(\sum k_j-\sum p_i\Big)\,i\mathcal M(k_1\cdots k_m\to p_1\cdots p_n),\qquad S=1+iT,
\tag{5.1}
$$

**Symbols**

- $T$: transition operator; $\mathcal M$: invariant amplitude, Lorentz invariant with the state normalisation $\langle\mathbf p\vert\mathbf q\rangle=2E_{\mathbf p}(2\pi)^3\delta^3(\mathbf p-\mathbf q)$; mass dimension $4-n-m$.

Module 09 wrote the same object for one particle in a potential as $\langle\mathbf k'\vert S\vert\mathbf k\rangle=\delta^3(\mathbf k'-\mathbf k)-2\pi i\,\delta(E'-E)\langle\mathbf k'\vert\hat T\vert\mathbf k\rangle$ with non-relativistic normalisation; the signs differ by convention, and Section 7.2 gives the exact dictionary.

### 5.2 The Källén–Lehmann spectral representation

Insert a complete set of eigenstates of the four-momentum between the fields of the exact two-point function. Group the states into sectors $\lambda$ (one-particle states, two-particle states with given relative momentum, and so on); each sector contains a boosted copy $\lvert\lambda_{\mathbf p}\rangle$ of a rest-frame state $\lvert\lambda_0\rangle$ with invariant mass $m_\lambda$, and $\mathbb 1=\lvert\Omega\rangle\langle\Omega\rvert+\sum_\lambda\int\frac{d^3p}{(2\pi)^32E_{\mathbf p}(\lambda)}\lvert\lambda_{\mathbf p}\rangle\langle\lambda_{\mathbf p}\rvert$. Translation and Lorentz invariance give $\langle\Omega\vert\phi(x)\vert\lambda_{\mathbf p}\rangle=e^{-ip\cdot x}\langle\Omega\vert\phi(0)\vert\lambda_0\rangle$ for a scalar field. Assume $\langle\Omega\vert\phi\vert\Omega\rangle=0$. Then each sector contributes a free two-point function of mass $m_\lambda$, and

$$
\langle\Omega\vert\phi(x)\phi(y)\vert\Omega\rangle=\int_0^\infty d\mu^2\,\rho(\mu^2)\,D(x-y;\mu^2),\qquad \rho(\mu^2)=\sum_\lambda\delta(\mu^2-m_\lambda^2)\,\big\lvert\langle\Omega\vert\phi(0)\vert\lambda_0\rangle\big\rvert^2\ \ge0 .
\tag{5.2}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\rho(\mu^2)$ | spectral density; $\rho=\delta(\mu^2-m^2)$ for a free field | mass dimension $-2$ |
| $D(x-y;\mu^2)$ | free vacuum two-point function of a field of mass $\mu$ (Module 19, (3.1)) | mass dimension 2 |

The same steps for the time-ordered product give, in momentum space,

$$
\int d^4x\,e^{ip\cdot x}\langle\Omega\vert\mathsf T\{\phi(x)\phi(0)\}\vert\Omega\rangle=\frac{iZ}{p^2-m^2+i\epsilon}+\int_{\mu_{\rm th}^2}^{\infty}d\mu^2\,\rho_c(\mu^2)\,\frac{i}{p^2-\mu^2+i\epsilon},
\tag{5.3}
$$

- $Z=\lvert\langle\Omega\vert\phi(0)\vert\mathbf p=0\rangle\rvert^2$: one-particle weight, the residue of (3.4); $\rho_c$: continuum part of $\rho$; $\mu_{\rm th}$: lowest multi-particle threshold.

The one-particle states give an isolated pole at the physical mass with residue $Z$; multi-particle states give a branch cut starting at $\mu_{\rm th}$, which is $2m$ in general and $3m$ in $\phi^4$ theory, where the symmetry $\phi\to-\phi$ stops $\phi$ from creating two particles. This is the resolvent of Module 09, (2.7), with $p^2$ as the energy variable: poles are stable particles, cuts are continua, and an unstable particle is a pole on the second sheet reached through the cut. For a field with canonical commutator $[\phi(\mathbf x),\dot\phi(\mathbf y)]=i\delta^3(\mathbf x-\mathbf y)$, taking the time derivative of the commutator of (5.2) at equal times gives the sum rule $\int_0^\infty\rho\,d\mu^2=1$, hence $0\le Z\le1$, with $Z=1$ only for a free field. Two caveats: the sum rule is formal when the integral over $\rho_c$ diverges, as it does in four dimensions without a regulator; and positivity fails for the unphysical fields of covariant gauge theories (Module 23).

### 5.3 LSZ reduction

Diagrams compute correlation functions; experiments measure the S-matrix. The bridge (Lehmann, Symanzik and Zimmermann 1955) uses two facts. First, for a free field the annihilation operator is recovered by a Wronskian-type projection: with $p^0=E_{\mathbf p}$ and $f\overset{\leftrightarrow}{\partial_0}g\equiv f\,\partial_0g-(\partial_0f)\,g$,

$$
a(\mathbf p)=i\int d^3x\,e^{ip\cdot x}\,\overset{\leftrightarrow}{\partial_0}\,\phi_{\rm free}(x),
$$

(no new symbols; $a(\mathbf p)$ normalised so that $a^\dagger(\mathbf p)\lvert0\rangle=\lvert\mathbf p\rangle$), which is checked by inserting the mode expansion: the positive-frequency part gives $2E_{\mathbf p}$ times $a$, the negative-frequency part cancels. Second, as $t\to\mp\infty$ the interacting field behaves, between wave-packet states, like $\sqrt Z$ times a free field, $\phi\to\sqrt Z\,\phi_{\rm in/out}$; the factor $\sqrt Z$ is the overlap of (5.3). Now integrate a total time derivative over all time:

$$
i\int d^4x\,\partial_0\Big(e^{ip\cdot x}\overset{\leftrightarrow}{\partial_0}\phi\Big)=\sqrt Z\,\big[a_{\rm out}(\mathbf p)-a_{\rm in}(\mathbf p)\big]=i\int d^4x\,e^{ip\cdot x}\,(\partial^2+m^2)\,\phi(x).
\tag{5.4}
$$

(No new symbols.) The second equality uses $\partial_0^2e^{ip\cdot x}=-E_{\mathbf p}^2e^{ip\cdot x}=-(\lvert\mathbf p\rvert^2+m^2)e^{ip\cdot x}$ and integration by parts in space. Equation (5.4) is the whole idea: what goes out minus what came in is the source of the field equation, $(\partial^2+m^2)\phi$, zero for a free field. Write the in-state creation operators and the out-state annihilation operators of an S-matrix element in this way one at a time; because each $a_{\rm in}$ stands at $t=-\infty$ and each $a_{\rm out}$ at $t=+\infty$, the fields that replace them come out time-ordered (Srednicki, Chapter 5, carries out this step in detail). For momenta that are all different, so that no particle passes through unscattered,

$$
\prod_{i=1}^{n}\int d^4x_i\,e^{ip_i\cdot x_i}\prod_{j=1}^{m}\int d^4y_j\,e^{-ik_j\cdot y_j}\,\langle\Omega\vert\mathsf T\{\phi(x_1)\cdots\phi(x_n)\phi(y_1)\cdots\phi(y_m)\}\vert\Omega\rangle
\ \underset{p_i^2,k_j^2\to m^2}{\sim}\ \prod_{i}\frac{i\sqrt Z}{p_i^2-m^2+i\epsilon}\prod_{j}\frac{i\sqrt Z}{k_j^2-m^2+i\epsilon}\,\langle p_1\cdots p_n\vert S\vert k_1\cdots k_m\rangle .
\tag{5.5}
$$

(No new symbols.) In words: the S-matrix element is the coefficient of the product of single-particle poles of the Fourier-transformed correlation function. The poles come from the full propagators on the external legs, which by (3.3)–(3.4) are $iZ/(p^2-m^2)$ near the pole. Dividing them out leaves one factor $\sqrt Z$ per leg times the amputated diagrams, so

$$
i\mathcal M\,(2\pi)^4\delta^4\Big(\sum k-\sum p\Big)=\big(\sqrt Z\big)^{n+m}\times\Big(\text{sum of connected, amputated diagrams with on-shell external momenta}\Big).
\tag{5.6}
$$

(No new symbols.) For fermions the external factors become the spinors of Section 3.2. At tree level $Z=1$; in $\phi^4$ theory the one-loop self-energy is a constant (Section 8.1), so $Z=1+O(\lambda^2)$. Self-energy insertions on external legs are *not* included in $\mathcal M$; their effect is entirely in the mass and in $\sqrt Z$.

## 6. Decay rates, cross sections and phase space

### 6.1 From $\mathcal M$ to rates

Put the system in a box of volume $\mathcal V$ for a time $\mathcal T$. Then $(2\pi)^3\delta^3(0)=\mathcal V$, $(2\pi)^4\delta^4(0)=\mathcal V\mathcal T$, a state $\lvert\mathbf p\rangle$ has norm $2E_{\mathbf p}\mathcal V$, and a momentum cell $d^3p$ holds $\mathcal V\,d^3p/(2\pi)^3$ states. The transition probability from one particle $A$ to an $n$-particle state, $\lvert\langle f\vert S\vert A\rangle\rvert^2/(\langle f\vert f\rangle\langle A\vert A\rangle)$, summed over the cells, is then proportional to $\mathcal T$, and every $\mathcal V$ cancels. The rate is $\frac{1}{2E_A}\lvert\mathcal M\rvert^2d\Pi_n$, with the Lorentz-invariant phase-space measure

$$
d\Pi_n=\prod_{f=1}^{n}\frac{d^3p_f}{(2\pi)^3\,2E_f}\ (2\pi)^4\delta^4\Big(P-\sum_fp_f\Big).
\tag{6.1}
$$

- $d\Pi_n$: $n$-body phase space; $P$: total initial four-momentum; mass dimension of $\int d\Pi_n$ is $2n-4$.

For two initial particles the probability per unit time is divided by the flux $\lvert\mathbf v_A-\mathbf v_B\rvert/\mathcal V$ and by the target density $1/\mathcal V$. So

$$
d\Gamma=\frac{1}{2M}\,\overline{\lvert\mathcal M\rvert^2}\,d\Pi_n,\qquad
d\sigma=\frac{\overline{\lvert\mathcal M\rvert^2}\,d\Pi_n}{4E_AE_B\lvert\mathbf v_A-\mathbf v_B\rvert},\qquad 4E_AE_B\lvert\mathbf v_A-\mathbf v_B\rvert=4\sqrt{(p_A\cdot p_B)^2-m_A^2m_B^2},
\tag{6.2}
$$

**Symbols**

- $\Gamma$: decay rate in the rest frame of the parent of mass $M$ (mass dimension 1); lifetime $\tau=1/\Gamma$ ($\tau=\hbar/\Gamma$ in SI).
- $\sigma$: cross section (mass dimension $-2$); $\overline{\lvert\mathcal M\rvert^2}$: squared amplitude averaged over initial and summed over final spins.
- The flux form on the right holds for collinear beams; in the centre-of-mass frame it equals $4\lvert\mathbf p_{\rm cm}\rvert\sqrt s$.

When the final state contains $k$ identical particles, the integral over $d\Pi_n$ counts each configuration $k!$ times and must be divided by $k!$. This is the golden rule of Module 08 with relativistic normalisation; the energy delta function has become a four-dimensional one.

### 6.2 Two and three bodies

For two bodies the delta function fixes the magnitude of the momentum in the centre-of-mass frame, leaving the direction free:

$$
\int d\Pi_2=\int\frac{d\Omega}{4\pi}\,\frac{\lvert\mathbf p^*\rvert}{4\pi\sqrt s},\qquad \lvert\mathbf p^*\rvert=\frac{\sqrt{\lambda_K(s,m_1^2,m_2^2)}}{2\sqrt s},\qquad \lambda_K(a,b,c)=a^2+b^2+c^2-2ab-2bc-2ca .
\tag{6.3}
$$

- $\mathbf p^*$: momentum of either daughter in the centre-of-mass frame; $\lambda_K$: Källén triangle function (mass dimension 4); $d\Omega$: solid angle of particle 1.

For massless daughters $\int d\Pi_2=1/8\pi$. Combining (6.2) and (6.3), $d\sigma/d\Omega_{\rm cm}=\lvert\mathcal M\rvert^2\lvert\mathbf p_f\rvert/(64\pi^2s\lvert\mathbf p_i\rvert)$, and a two-body decay has $\Gamma=\lvert\mathbf p^*\rvert\,\overline{\lvert\mathcal M\rvert^2}/(8\pi M^2)$ when $\mathcal M$ is isotropic.

Three-body phase space factorises into two-body pieces. Insert $1=\int d^4q\,\delta^4(q-p_1-p_2)\int ds_{12}\,\delta(q^2-s_{12})$ into (6.1); the integrals regroup as $d\Pi_3=d\Pi_2(M\to q\,p_3)\,\frac{ds_{12}}{2\pi}\,d\Pi_2(q\to p_1p_2)$. In the parent rest frame the first factor is $\lvert\mathbf p_3\rvert d\Omega_3/(16\pi^2M)$. In the $(12)$ rest frame the second is $\lvert\mathbf p_1^*\rvert d\Omega_1^*/(16\pi^2m_{12})$, and $s_{23}$ is linear in $\cos\theta_1^*$ with $ds_{23}=2\lvert\mathbf p_1^*\rvert\lvert\mathbf p_3^*\rvert\,d\cos\theta_1^*$. Using $\lvert\mathbf p_3^*\rvert m_{12}=\lvert\mathbf p_3\rvert M$ (both equal $\tfrac12\sqrt{\lambda_K(M^2,s_{12},m_3^2)}$) and integrating the three angles that $\mathcal M$ cannot depend on for an unpolarised decay,

$$
d\Pi_3=\frac{ds_{12}\,ds_{23}}{128\pi^3M^2},\qquad d\Gamma=\frac{\overline{\lvert\mathcal M\rvert^2}}{256\pi^3M^3}\,ds_{12}\,ds_{23},
\tag{6.4}
$$

- $s_{12}=(p_1+p_2)^2=m_{12}^2$, $s_{23}=(p_2+p_3)^2$: Dalitz variables (mass dimension 2).

Phase space is uniform in the Dalitz plane, so any structure in a measured Dalitz plot is dynamics (Dalitz introduced the plot in 1953 for $K\to3\pi$). The three-body volume is the area of the allowed region over $128\pi^3M^2$; at fixed $s_{12}$ the allowed $s_{23}$ interval has length $4\lvert\mathbf p_2^*\rvert\lvert\mathbf p_3^*\rvert$, so

$$
\int d\Pi_3=\frac{1}{128\pi^3M^2}\int_{(m_1+m_2)^2}^{(M-m_3)^2}\frac{ds_{12}}{s_{12}}\sqrt{\lambda_K(s_{12},m_1^2,m_2^2)\,\lambda_K(M^2,s_{12},m_3^2)} .
\tag{6.5}
$$

(No new symbols.) For massless particles (6.5) gives $M^2/(256\pi^3)$.

### 6.3 Many bodies

The same factorisation gives the recursion $\Pi_n(s)=\int_0^s\frac{ds'}{2\pi}\,\frac{s-s'}{8\pi s}\,\Pi_{n-1}(s')$ for massless particles, where $(s-s')/8\pi s$ is (6.3) with one daughter of mass $\sqrt{s'}$. With $\Pi_{n-1}\propto s'^{\,n-3}$ the integral is elementary, and induction from $\Pi_2=1/8\pi$ gives

$$
\Pi_n(s)=\int d\Pi_n=\frac{(2\pi)^{4-3n}(\pi/2)^{n-1}\,s^{n-2}}{(n-1)!\,(n-2)!}.
\tag{6.6}
$$

- $\Pi_n(s)$: total $n$-body massless phase space at centre-of-mass energy squared $s$ (mass dimension $2n-4$).

Each extra particle costs a factor $s/[16\pi^2n(n-1)]$. So each additional final-state particle suppresses a rate by roughly its coupling over $16\pi^2$; through the optical theorem of Section 9 this is also the "$16\pi^2$" that accompanies every loop. Script `02` checks (6.3)–(6.6) by Monte Carlo, including the RAMBO algorithm of Kleiss, Stirling and Ellis (1986) for $n$ massless particles.

## 7. Tree-level processes and the Born series

### 7.1 Scalar scattering in $\phi^4$ theory

The lowest-order four-point diagram is a single vertex. By (5.6), $\mathcal M(\phi\phi\to\phi\phi)=-\lambda$, independent of angle and energy. With two identical particles in the final state,

$$
\sigma(\phi\phi\to\phi\phi)=\frac12\int d\Omega\,\frac{\lambda^2}{64\pi^2s}=\frac{\lambda^2}{32\pi s}
\tag{7.1}
$$

(no new symbols), for any mass, because $\lvert\mathbf p_f\rvert=\lvert\mathbf p_i\rvert$ in elastic scattering. The amplitude is a contact interaction, the field-theory version of a point scatterer.

### 7.2 Yukawa exchange and its non-relativistic limit

In the scattering of two distinguishable fermions only the $t$-channel term of (3.2) survives. In the non-relativistic limit, $\bar u^{s'}(p')u^s(p)\to2m_\psi\delta^{ss'}$ and $t=(p_1-p_1')^2\to-\lvert\mathbf q\rvert^2$ with $\mathbf q=\mathbf p_1'-\mathbf p_1$, so

$$
\mathcal M\to\frac{g^2\,(2m_\psi)^2}{\lvert\mathbf q\rvert^2+M^2}\,\delta^{s_1s_1'}\delta^{s_2s_2'} .
\tag{7.2}
$$

(No new symbols.) To compare with Module 09, match normalisations. In the centre-of-mass frame $d\sigma/d\Omega=\lvert\mathcal M\rvert^2/(64\pi^2s)$, while Module 09, (1.3), has $d\sigma/d\Omega=\lvert f\rvert^2$. So $f=\mathcal M/(8\pi\sqrt s)$, with the phase fixed by requiring both to satisfy the optical theorem with a positive imaginary part (Section 9). In the first Born approximation, Module 09 (3.2), $f_B=-(m_r/2\pi)\tilde V(\mathbf q)$, with $m_r$ the reduced mass and $\tilde V(\mathbf q)=\int d^3r\,e^{-i\mathbf q\cdot\mathbf r}V(\mathbf r)$. With $\sqrt s\to m_1+m_2$ the two agree when $\mathcal M=-4m_1m_2\tilde V(\mathbf q)$. For (7.2) that gives $\tilde V=-g^2/(\lvert\mathbf q\rvert^2+M^2)$, and Fourier transforming,

$$
V(r)=-\frac{g^2}{4\pi}\,\frac{e^{-Mr}}{r}.
\tag{7.3}
$$

(No new symbols.) This is the Yukawa potential, attractive, with range $1/M$ ($\hbar/Mc$ in SI). Exchange of a massless particle gives the Coulomb $1/r$. The same calculation for fermion–antifermion scattering also gives attraction: scalar exchange attracts everything, while vector exchange (Module 21) repels like charges and attracts opposite ones. Tree-level exchange is the first Born approximation to the potential it defines.

### 7.3 How exact is the correspondence?

In the static limit it is exact. Let the fermions be infinitely heavy, so that $\bar\psi\psi$ becomes a fixed density $\rho(\mathbf x)$ and $H=H_0[\phi]+g\int d^3x\,\rho\,\phi$. This Hamiltonian is quadratic plus linear in $\phi$, so it is diagonalised by shifting $\phi$ by the classical static solution of $(-\nabla^2+M^2)\phi_{\rm cl}=-g\rho$, and the ground-state energy is shifted by exactly

$$
\Delta E=-\frac{g^2}{2}\int d^3x\,d^3y\;\rho(\mathbf x)\,\frac{e^{-M\lvert\mathbf x-\mathbf y\rvert}}{4\pi\lvert\mathbf x-\mathbf y\rvert}\,\rho(\mathbf y),
\tag{7.4}
$$

(no new symbols) with no approximation in $g$. For two point sources the cross term is exactly (7.3), with no corrections at higher order: the sum of all ladder and crossed-ladder exchanges between static sources is $e^{-iV(r)T}$, the single exchange exponentiated. The self-terms are infinite, $\propto G(\mathbf x,\mathbf x)$: the classical self-energy of a point source, absorbed into the source's mass. This is the same divergence as that of a point scatterer in Module 09, Section 6.3, absorbed there into the measured scattering length.

For finite masses the Lippmann–Schwinger equation $T=V+VG_0T$ becomes the Bethe–Salpeter equation $\mathcal M=K+KG_2\mathcal M$, whose kernel $K$ is the sum of two-particle-irreducible diagrams. Tree exchange is the first Born term; the box diagram contains the second Born term (from the region where both intermediate fermions are nearly on shell) plus corrections suppressed by powers of $v/c$ and $M/m_\psi$; the crossed box and pair-creation diagrams have no potential-scattering counterpart. The lessons of Module 09 transfer intact: a bound state (the deuteron, hydrogen) is a pole of $\mathcal M$ that appears at no finite order, and the first Born amplitude is real and violates the optical theorem.

## 8. First loops

### 8.1 Wick rotation and the tadpole

The one-loop self-energy of $\phi^4$ theory is the tadpole, $-i\Sigma=\frac{-i\lambda}{2}\int\frac{d^4\ell}{(2\pi)^4}\frac{i}{\ell^2-m^2+i\epsilon}$. The poles in $\ell^0$ sit at $\pm(E_\ell-i\epsilon')$, in the second and fourth quadrants. The contour along the real axis can therefore be rotated anticlockwise onto the imaginary axis without crossing a pole: $\ell^0=i\ell_E^4$, $\ell^2=-\ell_E^2$, $d^4\ell=i\,d^4\ell_E$. This is the Wick rotation, the same continuation that relates the Feynman propagator to the Euclidean one in Module 19, Section 3.3. It gives

$$
\int\frac{d^4\ell}{(2\pi)^4}\frac{i}{\ell^2-m^2+i\epsilon}=\int\frac{d^4\ell_E}{(2\pi)^4}\frac{1}{\ell_E^2+m^2}\equiv I_1,\qquad \Sigma_{\rm 1\,loop}=\frac{\lambda}{2}\,I_1 ,
\tag{8.1}
$$

- $\ell_E$: Euclidean loop momentum, $\ell_E^2=(\ell^4_E)^2+\lvert\boldsymbol\ell\rvert^2\ge0$; $I_1$: tadpole integral (mass dimension 2).

Physically $I_1=D_F(0)=\langle0\vert\phi^2\vert0\rangle$: the mass shift is the coupling times the zero-point fluctuation of the field, which Module 19 showed to diverge. With a cutoff $\lvert\ell_E\rvert<\Lambda$ and $\int d^4\ell_E=2\pi^2\int\ell_E^3d\ell_E$,

$$
I_1=\frac{1}{16\pi^2}\Big[\Lambda^2-m^2\ln\Big(1+\frac{\Lambda^2}{m^2}\Big)\Big].
\tag{8.2}
$$

- $\Lambda$: ultraviolet cutoff (mass dimension 1).

A cutoff on the spatial momentum instead, $\int^{\Lambda}d^3p/[(2\pi)^32E_{\mathbf p}]$, gives a $\Lambda^2$ coefficient twice as large. The quadratic divergence depends on the regulator. The term $+m^2\ln m^2/16\pi^2$, equivalently $d^2I_1/d(m^2)^2=1/(16\pi^2m^2)$ as $\Lambda\to\infty$, is the same in both and in dimensional regularisation below: it is the universal, physical part (script `04`, check 2).

### 8.2 The bubble and Feynman parameters

At order $\lambda^2$ the $2\to2$ amplitude has three one-loop diagrams, one in each channel, each with $S=2$. After Wick rotation,

$$
\mathcal M=-\lambda+\frac{\lambda^2}{2}\big[B(s)+B(t)+B(u)\big],\qquad B(p^2)=\int\frac{d^4\ell_E}{(2\pi)^4}\frac{1}{(\ell_E^2+m^2)\big((\ell_E+p_E)^2+m^2\big)},
\tag{8.3}
$$

- $B(p^2)$: bubble integral (dimensionless), defined for Euclidean $p_E$ with $p_E^2=-p^2>0$ and continued to physical $p^2$.

Combine denominators with $\frac{1}{AB}=\int_0^1\frac{dx}{[xA+(1-x)B]^2}$ (a Feynman parameter), complete the square, and shift $\ell_E\to\ell_E-xp_E$:

$$
B(p^2)=\int_0^1dx\int\frac{d^4\ell_E}{(2\pi)^4}\frac{1}{(\ell_E^2+\Delta)^2},\qquad \Delta=m^2-x(1-x)\,p^2 .
\tag{8.4}
$$

- $x$: Feynman parameter (dimensionless); $\Delta$: effective mass squared of the loop (mass dimension 2), positive for $p^2<4m^2$.

The loop integral is now spherically symmetric. It diverges logarithmically, and with a cutoff

$$
B(p^2)=\frac{1}{16\pi^2}\int_0^1dx\Big[\ln\Big(1+\frac{\Lambda^2}{\Delta}\Big)-\frac{\Lambda^2}{\Lambda^2+\Delta}\Big],\qquad
B(p^2)-B(0)=-\frac{1}{16\pi^2}L(p^2),\quad L(s)=\int_0^1dx\,\ln\Big(1-\frac{x(1-x)s}{m^2}-i\epsilon\Big).
\tag{8.5}
$$

- $L(s)$: finite function (dimensionless); $L(0)=0$, $L(s)\approx-s/6m^2$ for small $s$, $L\to\ln(s/m^2)-2-i\pi$ for $s\gg m^2$.

The divergence is a constant: all dependence on momentum is in the finite, regulator-independent $L$. Above the threshold $s=4m^2$ the argument of the logarithm turns negative on an interval of $x$, and the $-i\epsilon$ (inherited from the Feynman propagators) selects $\operatorname{Im}L=-\pi\beta$, $\beta=\sqrt{1-4m^2/s}$. In closed form, $L=-2+2a\arctan(1/a)$ with $a=\sqrt{4m^2/s-1}$ for $0<s<4m^2$, and $L=-2+\beta\ln\frac{1+\beta}{1-\beta}-i\pi\beta$ above threshold. Shifting the loop momentum is legitimate here because the integral is at most logarithmically divergent; with a cutoff, shifting a linearly or quadratically divergent integral changes it by a finite amount, one reason the cutoff is inconvenient.

### 8.3 Dimensional regularisation

A cutoff breaks Lorentz invariance and, in gauge theories, gauge invariance. Dimensional regularisation ('t Hooft and Veltman 1972) evaluates the loop in $d$ dimensions, where it converges, and continues in $d$. With the Schwinger representation $A^{-n}=\Gamma(n)^{-1}\int_0^\infty d\alpha\,\alpha^{n-1}e^{-\alpha A}$ and the Gaussian integral $\int d^d\ell\,e^{-\alpha\ell^2}=(\pi/\alpha)^{d/2}$,

$$
\int\frac{d^d\ell_E}{(2\pi)^d}\frac{1}{(\ell_E^2+\Delta)^n}=\frac{\Gamma(n-d/2)}{(4\pi)^{d/2}\,\Gamma(n)}\,\Delta^{d/2-n}
\ \xrightarrow{\ n=2,\ d=4-\varepsilon\ }\ \frac{1}{16\pi^2}\Big(\frac{2}{\varepsilon}-\gamma_E+\ln4\pi-\ln\Delta+O(\varepsilon)\Big).
\tag{8.6}
$$

- $d$: number of spacetime dimensions, continued to non-integer values; $\varepsilon=4-d$; $\gamma_E=0.5772$: Euler–Mascheroni constant; $\Gamma$: Euler gamma function.

(Writing the coupling as $\lambda\mu^\varepsilon$, with an arbitrary scale $\mu$, keeps it dimensionless and turns $\ln\Delta$ into $\ln(\Delta/\mu^2)$.) The divergence is a pole at $d=4$. In the bubble the $1/\varepsilon$ pole replaces $\ln\Lambda^2$ and $B(s)-B(0)$ is again $-L/16\pi^2$. For the tadpole, $n=1$ gives $I_1=-\frac{m^2}{16\pi^2}\big(\frac{2}{\varepsilon}-\gamma_E+\ln4\pi+1-\ln m^2\big)$: no $\Lambda^2$ at all, a pole proportional to $m^2$, and the same universal $m^2\ln m^2$ as (8.2). The power divergence is an artefact of the regulator; the logarithm is physics.

### 8.4 Where the divergences come from, and counterterms

The divergences come from large loop momenta, which in position space means coinciding interaction points. The bubble is $\int d^4z\,D_F(x-z)^2\cdots$, and $D_F(x)\sim-1/(4\pi^2x^2)$ at short distances, so $D_F^2\sim1/x^4$ is not integrable at $x=0$ in four dimensions. The product of two propagators is ill-defined only at a point, so the ambiguity is a multiple of $\delta^4(x-z)$: a local term, indistinguishable from a shift of the coupling in the Lagrangian. That is why divergences can be absorbed into the parameters of a Lagrangian with local interactions.

Which diagrams diverge is decided by power counting. A diagram with $L$ loops and $I$ internal lines has superficial degree of divergence $D=4L-2I$ (powers of momentum in the numerator minus the denominator). With (3.1) and the count of line-ends, $4V=2I+E$, for $E$ external lines,

$$
D=4-E\qquad(\phi^4\ \text{in four dimensions}).
\tag{8.7}
$$

- $D$: superficial degree of divergence ($D=0$: logarithmic; $D=2$: quadratic); $E$: number of external lines.

Only the two-point ($D=2$) and four-point ($D=0$) functions diverge, at every order, so three parameters absorb all divergences: the mass, the coupling and the field normalisation. Theories with this property are **renormalisable**. In general each vertex with a coupling of mass dimension $[g_i]$ adds $-[g_i]$ to $D$; a coupling of negative dimension, such as the Fermi constant $G_F$ ($[G_F]=-2$), makes $D$ grow with order, and new divergences, requiring new counterterms, appear at every order. Section 1.1 flagged this.

In renormalised perturbation theory one writes the Lagrangian in terms of the physical mass and coupling and adds counterterms $\tfrac12\delta_Z(\partial\phi)^2-\tfrac12\delta_m\phi^2-\tfrac{\delta_\lambda}{4!}\phi^4$, which act as new vertices, fixed order by order by conditions on measured quantities. At one loop the tadpole is cancelled by $\delta_m=-\lambda I_1/2$ (so that $m$ stays the pole mass), $\delta_Z=0$ because the tadpole does not depend on $p$, and imposing $\mathcal M=-\lambda$ at $s=4m^2$, $t=u=0$ fixes $\delta_\lambda=\frac{\lambda^2}{2}[B(4m^2)+2B(0)]$. The result is finite and regulator independent:

$$
\mathcal M(s,t,u)=-\lambda-\frac{\lambda^2}{32\pi^2}\big[L(s)-L(4m^2)+L(t)+L(u)\big]+O(\lambda^3),\qquad L(4m^2)=-2 .
\tag{8.8}
$$

(No new symbols.) At large $s$ and fixed angle each $L\approx\ln(\lvert s\rvert/m^2)$, so $-\operatorname{Re}\mathcal M$ grows like $\lambda+\frac{3\lambda^2}{32\pi^2}\ln(s/m^2)$: the effective coupling increases logarithmically with energy. Written as $d\lambda/d\ln\mu=3\lambda^2/16\pi^2$ this is the one-loop beta function of $\phi^4$ theory; its meaning, and the proof that divergences are absorbed at every order (the BPHZ theorem), are [Module 22](../22-renormalization-eft/README.md).

## 9. Unitarity, the optical theorem and cutting rules

### 9.1 The optical theorem

Probability conservation is $S^\dagger S=1$. With $S=1+iT$,

$$
-i\big(T-T^\dagger\big)=T^\dagger T .
\tag{9.1}
$$

Take matrix elements between two-particle states $a$ and $b$, insert a complete set of final states $f$ on the right, and strip the overall delta function:

$$
-i\big[\mathcal M(a\to b)-\mathcal M^*(b\to a)\big]=\sum_f\int d\Pi_f\;\mathcal M^*(b\to f)\,\mathcal M(a\to f).
\tag{9.2}
$$

- $\sum_f\int d\Pi_f$: sum over all intermediate multi-particle states with the measure (6.1), including $1/k!$ for identical particles.

For $a=b$ the left side is $2\operatorname{Im}\mathcal M(a\to a)$ and the right side, by (6.2), is $4E_{\rm cm}\lvert\mathbf p_{\rm cm}\rvert\sigma_{\rm tot}$:

$$
\operatorname{Im}\mathcal M(k_1k_2\to k_1k_2)=2E_{\rm cm}\lvert\mathbf p_{\rm cm}\rvert\,\sigma_{\rm tot}(k_1k_2\to\text{anything}).
\tag{9.3}
$$

(No new symbols.) With $f=\mathcal M/8\pi\sqrt s$ and $k=\lvert\mathbf p_{\rm cm}\rvert$ this is $\operatorname{Im}f(0)=k\sigma_{\rm tot}/4\pi$, Module 09, (5.7). For a one-particle state the same argument gives $\operatorname{Im}\mathcal M(a\to a)=M\Gamma$, which with $\mathcal M=-\Sigma$ is the statement $\operatorname{Im}\Sigma(M^2)=-M\Gamma$ of Section 3.3: the width of the propagator pole is the decay rate.

Check it on (8.8). In the forward direction $t=0$ and $u=4m^2-s<0$, so only $L(s)$ has an imaginary part, and $\operatorname{Im}\mathcal M=\lambda^2\beta/32\pi$. On the right, $\sigma_{\rm tot}=\lambda^2/32\pi s$ from (7.1) and $2E_{\rm cm}\lvert\mathbf p_{\rm cm}\rvert=s\beta$. They agree. The tree amplitude $-\lambda$ is real; the imaginary part required by unitarity is supplied by the loop, as the second Born term restores the optical theorem in Module 09.

### 9.2 Cutting rules

Equation (9.2) holds diagram by diagram. Cutkosky (1960) showed that the discontinuity of a Feynman diagram across its branch cut in an external invariant is obtained by cutting the diagram into two pieces in all ways consistent with the channel, replacing each cut propagator by its on-shell delta function,

$$
\frac{i}{p^2-m^2+i\epsilon}\ \longrightarrow\ 2\pi\,\delta(p^2-m^2)\,\theta(p^0),
\tag{9.4}
$$

(no new symbols) and integrating over the cut momenta, which reproduces the right side of (9.2). For the bubble, $2\operatorname{Im}B(s)=\int d\Pi_2=\beta/8\pi$, matching $\operatorname{Im}L=-\pi\beta$. Consequences: an amplitude is real below the lowest threshold in each channel; each new threshold (two particles, three particles, a heavier pair) opens a new cut and produces a cusp in the real part; and the imaginary part of every loop is a product of lower-order amplitudes. Unitarity therefore fixes the imaginary part of a one-loop amplitude from tree amplitudes, and the real part from the imaginary part, as follows.

### 9.3 Dispersion relations

$L(s)$ is analytic in the complex $s$-plane cut along $s\ge4m^2$, vanishes at $s=0$, and grows only logarithmically. Cauchy's theorem on a contour wrapping the cut, with one subtraction to tame the growth, gives

$$
L(s)=\frac{s}{\pi}\int_{4m^2}^{\infty}ds'\,\frac{\operatorname{Im}L(s')}{s'(s'-s-i\epsilon)} .
\tag{9.5}
$$

- $s'$: integration variable along the cut (mass dimension 2).

Script `04` rebuilds $\operatorname{Re}L$ from $\operatorname{Im}L=-\pi\beta$ to seven digits. This is a Kramers–Kronig relation in $s$. Analyticity in $s$ follows from causality (fields commute at spacelike separation), as analyticity in $\omega$ of a material response follows from causality in time. A seismologist knows the consequence: an Earth with frequency-independent $Q$ must have velocity dispersion logarithmic in frequency (the Kramers–Kronig argument behind the $1+\frac{1}{\pi Q}\ln(\omega/\omega_0)$ correction used to reconcile body-wave and normal-mode velocities). Here an imaginary part that tends to a constant at large $s$ forces a real part growing like $\ln s$: the logarithmic running of the coupling in (8.8) is required by unitarity and causality alone.

## Worked examples

### Example 1. The range of the nuclear force from pion exchange

Yukawa (1935) reasoned backwards from (7.3): a force of range $R$ needs an exchanged quantum of mass $\hbar/Rc$. Taking $R\approx2\ \text{fm}$ gives $mc^2\approx\hbar c/R=197.3/2\approx99\ \text{MeV}$, about $190\,m_e$, close to his estimate of roughly $200\,m_e$. The pion, found in 1947, has $m_{\pi^\pm}=139.570\ \text{MeV}$ and $m_{\pi^0}=134.977\ \text{MeV}$, so

$$
R_\pi=\frac{\hbar c}{m_\pi c^2}=\frac{197.327\ \text{MeV fm}}{139.570\ \text{MeV}}=1.414\ \text{fm}\quad(1.462\ \text{fm for }\pi^0).
$$

(No new symbols.) Heavier exchanges are shorter ranged: the $\rho$ and $\omega$ (775 and 783 MeV) reach $0.25\ \text{fm}$, and $\omega$ exchange supplies much of the short-range repulsion and spin–orbit force; and the $W$ boson (80.4 GeV) reaches $2.5\times10^{-3}\ \text{fm}$, which is why the weak interaction looks pointlike in muon decay (Example 3).

The real pion couples to nucleons through $\gamma^5$, not through the scalar vertex of (1.2). The non-relativistic limit of $\bar u(p')\gamma^5u(p)$ is proportional to $\boldsymbol\sigma\cdot\mathbf q$, so each vertex carries a spin and a momentum, and the Fourier transform of $(\boldsymbol\sigma_1\cdot\mathbf q)(\boldsymbol\sigma_2\cdot\mathbf q)/(\lvert\mathbf q\rvert^2+m_\pi^2)$ gives the one-pion-exchange potential

$$
V_{\rm OPE}(r)=\frac{f^2}{4\pi}\,\frac{m_\pi}{3}\,(\boldsymbol\tau_1\cdot\boldsymbol\tau_2)\Big[\boldsymbol\sigma_1\cdot\boldsymbol\sigma_2+S_{12}\Big(1+\frac{3}{x}+\frac{3}{x^2}\Big)\Big]\frac{e^{-x}}{x},\qquad x=m_\pi r,
\tag{E1.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $f^2/4\pi\approx0.075$ | pion–nucleon coupling in pseudovector form; equivalent to $g_{\pi NN}^2/4\pi=(f^2/4\pi)(2M_N/m_\pi)^2\approx13.6$ | dimensionless |
| $\boldsymbol\sigma_i$, $\boldsymbol\tau_i$ | Pauli matrices for the spin and isospin of nucleon $i$ | dimensionless |
| $S_{12}=3(\boldsymbol\sigma_1\cdot\hat{\mathbf r})(\boldsymbol\sigma_2\cdot\hat{\mathbf r})-\boldsymbol\sigma_1\cdot\boldsymbol\sigma_2$ | tensor operator | dimensionless |
| $M_N$ | nucleon mass, 938.9 MeV | mass dimension 1 |

with a contact term omitted. The radial dependence is still $e^{-m_\pi r}/r$: the range is set by the propagator, the spin structure by the vertex. Numbers: the prefactor is $0.075\times139.57/3=3.49\ \text{MeV}$. In the deuteron channel ($S=1$, $T=0$: $\boldsymbol\sigma_1\cdot\boldsymbol\sigma_2=1$, $\boldsymbol\tau_1\cdot\boldsymbol\tau_2=-3$) at $r=1/m_\pi=1.41\ \text{fm}$ the central part is $-3\times3.49\times e^{-1}=-3.85\ \text{MeV}$, and the tensor part has seven times that coefficient multiplying $S_{12}$. The tensor force from pion exchange mixes the $^3S_1$ and $^3D_1$ states of the deuteron and gives it its quadrupole moment. Pion exchange is the long-range, model-independent part of the nuclear force.

### Example 2. Higgs decay widths and branching ratios

The Higgs boson couples to each fermion through the Yukawa vertex with $g=m_f/v$. The decay $\phi\to\psi\bar\psi$ has one diagram, $i\mathcal M=-ig\,\bar u(p_1)v(p_2)$. Summing over spins with the completeness relations of Module 18,

$$
\sum_{\rm spins}\lvert\mathcal M\rvert^2=g^2\operatorname{Tr}\big[(\not{p}_1+m_f)(\not{p}_2-m_f)\big]=4g^2(p_1\cdot p_2-m_f^2)=2g^2M^2\beta_f^2,\qquad \beta_f=\sqrt{1-\frac{4m_f^2}{M^2}},
$$

(no new symbols beyond $\beta_f$, the daughter velocity in the rest frame) using $2p_1\cdot p_2=M^2-2m_f^2$. With (6.2) and (6.3), $\int d\Pi_2=\beta_f/8\pi$, and

$$
\Gamma(\phi\to f\bar f)=\frac{N_c\,g^2M}{8\pi}\,\beta_f^3,\qquad g=\frac{m_f}{v}.
\tag{E2.1}
$$

- $N_c$: number of colours, 3 for quarks and 1 for leptons.

The $\beta^3$ is a p-wave threshold factor: a scalar decaying to a fermion pair through $\bar\psi\psi$ produces it with orbital angular momentum $L=1$. With $M=m_h=125.20\ \text{GeV}$ (Particle Data Group 2024) and $v=246.22\ \text{GeV}$:

- $h\to\tau^+\tau^-$ ($m_\tau=1.777\ \text{GeV}$): $\Gamma=0.259\ \text{MeV}$.
- $h\to\mu^+\mu^-$: $\Gamma=0.92\ \text{keV}$. The ratio to $\tau\tau$ is $3.54\times10^{-3}$, essentially $(m_\mu/m_\tau)^2$. Couplings proportional to mass are the signature of the Higgs mechanism, and this ratio tests it directly.
- $h\to b\bar b$ with the $b$-quark pole mass $4.78\ \text{GeV}$: $\Gamma=5.6\ \text{MeV}$. This exceeds the total Standard Model width of about $4.1\ \text{MeV}$, so something is wrong. The fix is the running of the coupling: QCD loops make the effective $b$ mass at the scale $m_h$ about $2.8\ \text{GeV}$ (the $\overline{\rm MS}$ mass), giving $1.9\ \text{MeV}$, and the QCD correction $1+5.67\,\alpha_s/\pi+\cdots\approx1.24$ (with $\alpha_s(m_h)=0.113$) brings it to $2.4\ \text{MeV}$.
- $h\to c\bar c$ with $m_c(m_h)\approx0.61\ \text{GeV}$ and the same QCD factor: $0.11\ \text{MeV}$.

Divided by the total width of 4.1 MeV (which also includes $h\to WW^*$, $gg$, $ZZ^*$ and $\gamma\gamma$, none of them single tree-level Yukawa vertices), the branching ratios come out at $58\%$ for $b\bar b$, $6.3\%$ for $\tau\tau$, $2.8\%$ for $c\bar c$ and $2.2\times10^{-4}$ for $\mu\mu$. These are within a few per cent of the full Standard Model calculations. The $b\bar b$ case carries a general lesson: a tree formula with the wrong value of the coupling can be off by a factor of 2.5, and loops tell you which value to use.

### Example 3. The muon lifetime from Fermi theory

At momentum transfers far below $M_W$ the $W$ propagator $1/(q^2-M_W^2)$ in $\mu^-\to\nu_\mu W^{-*}\to\nu_\mu e^-\bar\nu_e$ is a constant, and the interaction is the four-fermion contact term of Fermi theory, exactly as a contact $\phi^4$ vertex is the low-energy limit of a heavy exchange. The amplitude, with momenta $\mu(p)\to e(p')\,\nu_\mu(k)\,\bar\nu_e(k')$, is

$$
\mathcal M=\frac{G_F}{\sqrt2}\big[\bar u(k)\gamma^\mu(1-\gamma^5)u(p)\big]\big[\bar u(p')\gamma_\mu(1-\gamma^5)v(k')\big],\qquad \frac{G_F}{\sqrt2}=\frac{g_W^2}{8M_W^2},
$$

**Symbols**

- $G_F=1.16638\times10^{-5}\ \text{GeV}^{-2}$: Fermi constant (mass dimension $-2$); $g_W$: weak coupling; $M_W$: $W$ mass.
- $(1-\gamma^5)$: projector onto left-handed chirality, times 2.

**Squared amplitude.** Summing over all spins gives a product of two traces, $\frac{G_F^2}{2}\operatorname{Tr}[\not{k}\gamma^\mu(1-\gamma^5)(\not{p}+m_\mu)\gamma^\nu(1-\gamma^5)]\operatorname{Tr}[\not{p}'\gamma_\mu(1-\gamma^5)\not{k}'\gamma_\nu(1-\gamma^5)]$. The mass terms drop out because they carry an odd number of $\gamma$ matrices or the product $(1+\gamma^5)(1-\gamma^5)=0$, and the electron mass drops out of the second trace for the same reason. Each trace is $8[a^\mu b^\nu+a^\nu b^\mu-\eta^{\mu\nu}a\cdot b]$ plus a term $\propto\epsilon^{\alpha\mu\beta\nu}a_\alpha b_\beta$ (Module 18, (4.8)). Contracting, the symmetric parts give $128[(k\cdot p')(p\cdot k')+(k\cdot k')(p\cdot p')]$, and the antisymmetric parts, with $\epsilon^{\alpha\mu\beta\nu}\epsilon_{\gamma\mu\delta\nu}=-2(\delta^\alpha_\gamma\delta^\beta_\delta-\delta^\alpha_\delta\delta^\beta_\gamma)$, give $128[(k\cdot p')(p\cdot k')-(k\cdot k')(p\cdot p')]$. Averaging over the muon spin,

$$
\overline{\lvert\mathcal M\rvert^2}=64\,G_F^2\,(p\cdot k')(p'\cdot k).
\tag{E3.1}
$$

(No new symbols.) Script `03` builds explicit spinors and checks (E3.1) event by event to $10^{-14}$.

**Spectrum.** Integrate over the neutrino pair first. With $q=k+k'=p-p'$, Lorentz covariance and the two contractions $\eta_{\alpha\beta}$ and $q_\alpha q_\beta$ fix $\int d\Pi_2(q\to kk')\,k^\alpha k'^\beta=\frac{1}{96\pi}(q^2\eta^{\alpha\beta}+2q^\alpha q^\beta)$ for massless neutrinos (the coefficient follows from contracting both sides with $\eta_{\alpha\beta}$ and $q_\alpha q_\beta$). In the muon rest frame with $m_e\to0$ and electron energy $E$, $p\cdot p'=m_\mu E$, $q^2=m_\mu^2-2m_\mu E$, $p\cdot q=m_\mu^2-m_\mu E$ and $p'\cdot q=m_\mu E$, so $(p_\beta p'_\alpha)(q^2\eta^{\alpha\beta}+2q^\alpha q^\beta)=m_\mu E(3m_\mu^2-4m_\mu E)$. Multiplying by the electron phase space $d^3p'/[(2\pi)^32E]=E\,dE/4\pi^2$ and by $64G_F^2/2m_\mu$,

$$
\frac{d\Gamma}{dx}=\frac{G_F^2m_\mu^5}{96\pi^3}\,x^2(3-2x),\qquad x=\frac{2E}{m_\mu}\in[0,1].
\tag{E3.2}
$$

(No new symbols.) This is the Michel spectrum, peaked at the endpoint, with mean $\langle x\rangle=0.7$. The $\nu_\mu$ has the same spectrum, and the $\bar\nu_e$ has $12x^2(1-x)$ (Problem 10).

**Rate and lifetime.** Integrating, $\int_0^1x^2(3-2x)\,dx=\tfrac12$. Restoring the electron mass in the phase space and adding the one-loop QED correction (Kinoshita and Sirlin 1959),

$$
\Gamma_\mu=\frac{G_F^2m_\mu^5}{192\pi^3}\,F\Big(\frac{m_e^2}{m_\mu^2}\Big)\Big[1+\frac{\alpha}{2\pi}\Big(\frac{25}{4}-\pi^2\Big)\Big],\qquad F(r)=1-8r+8r^3-r^4-12r^2\ln r .
\tag{E3.3}
$$

(No new symbols.) Numbers, with $m_\mu=105.658\ \text{MeV}$: $G_F^2m_\mu^5/192\pi^3=3.0092\times10^{-19}\ \text{GeV}$, so $\tau_\mu=\hbar/\Gamma=6.5821\times10^{-25}/3.0092\times10^{-19}=2.1874\ \mu\text{s}$ at lowest order. The electron-mass factor is $F=0.99981$, giving $2.1878\ \mu\text{s}$, and the QED factor is $1-0.0042=0.99580$, giving $2.1970\ \mu\text{s}$. The measured value is $2.1969811(22)\ \mu\text{s}$.

The five-digit agreement is not a test: $G_F$ is *defined* by this formula from the measured lifetime (with QED corrections to two loops). What is tested is everything else. (i) The same $G_F$ predicts the $\tau$ lepton: replacing $m_\mu$ by $m_\tau=1.7769\ \text{GeV}$ gives $\Gamma(\tau\to e\nu\bar\nu)=4.03\times10^{-13}\ \text{GeV}$, and dividing by the measured branching ratio $0.1782$ predicts $\tau_\tau=291.0\ \text{fs}$ against the measured $290.3\ \text{fs}$, a test of lepton universality at the 0.3% level. (ii) The Michel spectrum shape tests the $V-A$ structure. (iii) $G_F$ from muon decay agrees with the value implied by $M_W$, $\alpha$ and the weak mixing angle once electroweak loops are included (Module 24).

### Example 4. One-loop $\phi^4$ scattering at 1 TeV

Take a scalar with the mass and quartic coupling of the Higgs boson, $m=125.2\ \text{GeV}$ and $\lambda=3m_h^2/v^2=0.776$, but no other interactions (the real Higgs also has a cubic self-coupling and gauge couplings, so this is $\phi^4$ theory with realistic numbers, not a Standard Model prediction). At $\sqrt s=1\ \text{TeV}$, $s/m^2=63.8$ and $\beta=0.968$.

- Tree level, (7.1): $\sigma=\lambda^2/32\pi s=6.0\times10^{-9}\ \text{GeV}^{-2}=2.33\ \text{pb}$.
- One loop at $90^\circ$, (8.8), with $t=u=-(s-4m^2)/2$: $L(s)=1.992-3.042i$, $L(t)=L(u)=1.686$, $L(4m^2)=-2$. So $\mathcal M=-0.776-\frac{0.776^2}{32\pi^2}(7.364-3.042i)=-0.790+0.0058i$. The magnitude of the real part has grown by 1.8% relative to the threshold value: the coupling has grown with energy, as Section 8.4 said.
- Optical theorem, (9.3): forward, $\operatorname{Im}\mathcal M=\lambda^2\beta/32\pi=5.79\times10^{-3}$, and $2E_{\rm cm}\lvert\mathbf p_{\rm cm}\rvert\sigma=s\beta\cdot\lambda^2/(32\pi s)$ is the same number.
- The one-loop running $1/\lambda(\mu)=1/\lambda(\mu_0)-\frac{3}{16\pi^2}\ln(\mu/\mu_0)$ hits a Landau pole at $\ln(\mu/\mu_0)=16\pi^2/3\lambda=68$, about $10^{31}\ \text{GeV}$. In the real Standard Model the top-quark loop dominates and drives the Higgs quartic down instead (Module 24).

## Applications

- **The Fermi constant.** MuLan at PSI measured $\tau_\mu$ to 1 ppm (2013); through (E3.3) and its two-loop extension this fixes $G_F$ to 0.5 ppm, a basic input of electroweak fits.
- **Muography.** A cosmic-ray muon travels $\gamma c\tau_\mu$ with $c\tau_\mu=658.6\ \text{m}$, so a few-GeV muon made 15 km up reaches the ground. Its absorption in rock is used to image volcano interiors, and found a previously unknown void in the Great Pyramid (Morishima et al., Nature 2017).
- **Geoneutrinos and Fermi theory.** The cross section for $\bar\nu_ep\to e^+n$, by which KamLAND and Borexino detect antineutrinos from uranium and thorium decay in the Earth, follows from the same four-fermion amplitude with its normalisation fixed by the neutron lifetime: $\sigma\approx9.6\times10^{-44}\ \text{cm}^2\,(E_ep_e/\text{MeV}^2)$ at low energy (Vogel and Beacom 1999, updated for $\tau_n=878\ \text{s}$).
- **Helicity suppression in pion decay.** $\pi^+\to e^+\nu$ is suppressed relative to $\mu^+\nu$ by $(m_e/m_\mu)^2$ times phase space, $1.28\times10^{-4}$ at tree level (Problem 6). PIENU at TRIUMF measured $1.2344(30)\times10^{-4}$ (Phys. Rev. Lett. 115, 071801, 2015), in agreement with the radiatively corrected Standard Model value $1.2352\times10^{-4}$.
- **The Higgs width.** A 4 MeV width is far too narrow to see in a mass peak. CMS (Nature Physics 18, 1329, 2022) and ATLAS (Phys. Lett. B 846, 138223, 2023) measured it indirectly from off-shell production, $3.2^{+2.4}_{-1.7}\ \text{MeV}$ and $4.5^{+3.3}_{-2.5}\ \text{MeV}$, consistent with the 4.1 MeV built from widths like (E2.1).
- **Event generators.** LHC simulations integrate $\lvert\mathcal M\rvert^2$ over (6.1) by Monte Carlo, as script `02` does, and Dalitz analyses of $D$ and $B$ decays measure dynamics against the flat background of (6.4).

## Computational lab

Run each script from the repository root, e.g. `.venv/bin/python modules/20-interacting-fields/code/01_zero_dimensional_phi4.py`; each takes seconds and asserts its results.

**`01_zero_dimensional_phi4.py`.** Checks (4.1) against quadrature, enumerates the Wick pairings at first and second order and recovers the symmetry factors, computes $\ln Z$, $G$ and $\Sigma$ to eighth order in exact fractions, (4.3)–(4.4), and tests the large-order form (4.5), optimal truncation and Borel summation (4.6). In panel (b) compare the minimum of each curve with $3/2\lambda$; in panel (d) 20 Borel-summed coefficients beat the best partial sum by ten orders of magnitude. *Modify:* add a source term $J\phi$ and generate the connected four-point function and the 1PI vertex (Problem 9); or replace $\phi^4$ by $\phi^3+\phi^4$ and watch the Borel singularity move.

![Zero-dimensional phi^4 theory](figures/zero_dimensional_phi4.png)

**`02_phase_space_monte_carlo.py`.** Generates two-body, sequential three-body and RAMBO $n$-body events; checks (6.3)–(6.6), the flatness of the $D^+\to K^-\pi^+\pi^+$ Dalitz plot, the $N^{-1/2}$ convergence of Monte Carlo whatever the dimension, and (7.1) at 1 TeV. *Modify:* weight the Dalitz events by a Breit–Wigner in $m^2(K\pi)$ at the $K^*(892)$ and see the band appear.

![Phase space](figures/phase_space.png)

**`03_muon_decay.py`.** Verifies (E3.1) against explicit spinor sums, computes $\Gamma_\mu$ by Monte Carlo, quadrature and (E3.3), compares the spectra with $2x^2(3-2x)$ and $12x^2(1-x)$, and predicts the $\tau$ lifetime. Panel (b) shows the matrix element reshaping a Dalitz plot that phase space alone would fill uniformly. *Modify:* fix the muon spin instead of averaging and measure the electron angular asymmetry (Problem 10).

![Muon decay](figures/muon_decay.png)

**`04_one_loop_integrals.py`.** Checks the Wick rotation on one mode, the tadpole with two cutoffs (8.2), the bubble by direct four-dimensional quadrature against the Feynman-parameter form (8.4)–(8.5), $L(s)$ across threshold, the dimensional-regularisation formula (8.6) at non-integer $d$, the optical theorem (9.3), the dispersion relation (9.5), and the logarithmic growth of (8.8). In panel (c) see the cusp of $\operatorname{Re}L$ at $s=4m^2$ where $\operatorname{Im}L$ switches on. *Modify:* give the two internal lines different masses and check the threshold moves to $(m_1+m_2)^2$ (Problem 11).

![One-loop integrals](figures/one_loop_integrals.png)

## Common pitfalls

- **Symmetry factors from the wrong source.** $S$ counts automorphisms of the diagram with labelled external points. External legs are never permuted; vacuum diagrams can have symmetries that exchange vertices.
- **Including self-energies on external legs.** LSZ replaces them by $\sqrt Z$; inserting them in $\mathcal M$ gives $1/(p^2-m^2)$ on shell, an infinity.
- **Forgetting $1/k!$ for identical final particles,** or applying it twice when the amplitude has already been symmetrised.
- **Losing fermion signs.** Closed loops carry $-1$; diagrams differing by exchange of identical fermions have a relative minus sign.
- **Treating virtual particles as particles.** Internal lines are off shell Fourier components of a Green's function; energy is conserved at every vertex.
- **Thinking divergences make predictions infinite.** Predictions in terms of measured parameters are finite; only the relation between bare and measured parameters diverges.
- **Reading meaning into power divergences.** The $\Lambda^2$ of the tadpole depends on the regulator (Section 8.1) and is absent in dimensional regularisation; logarithms are universal.
- **Calling the muon lifetime a prediction.** $G_F$ is extracted from it (Example 3).
- **Expecting the perturbation series to converge.** It is asymptotic (Section 4); in practice it is truncated long before the optimal order.

## Summary

| Equation | Meaning |
|---|---|
| $U=\mathsf T\exp[-i\int dt\,H_I(t)]$ (1.4) | Dyson series: the Born series for the evolution operator |
| $\langle\Omega\vert\mathsf T\{\phi\cdots\}\vert\Omega\rangle=\langle0\vert\mathsf T\{\phi_I\cdots e^{-i\int H_I}\}\vert0\rangle/\langle0\vert\mathsf T\{e^{-i\int H_I}\}\vert0\rangle$ (1.5) | interacting correlators from free fields |
| $\mathsf T\{\phi_1\cdots\phi_n\}=N\{\phi_1\cdots\phi_n+\text{contractions}\}$ (2.1) | Wick's theorem; Isserlis for a Gaussian vacuum |
| $\tilde G=i/(p^2-m_0^2-\Sigma)$ (3.3) | Dyson equation; pole at the physical mass |
| $a_n\simeq(-2/3)^n(n-1)!/\sqrt2\pi$ (4.5) | perturbation series is asymptotic; Borel summable in zero dimensions |
| $\rho(\mu^2)\ge0$, pole $iZ/(p^2-m^2)$ plus cut (5.2)–(5.3) | Källén–Lehmann: the propagator as a resolvent |
| $i\mathcal M(2\pi)^4\delta^4=(\sqrt Z)^{n}\times$ amputated diagrams (5.6) | LSZ: amplitudes are residues of poles |
| $d\Gamma=\overline{\lvert\mathcal M\rvert^2}d\Pi_n/2M$, $d\sigma=\overline{\lvert\mathcal M\rvert^2}d\Pi_n/4E_AE_B\lvert\mathbf v_A-\mathbf v_B\rvert$ (6.2) | rates from amplitudes |
| $\int d\Pi_2=\lvert\mathbf p^*\rvert/4\pi\sqrt s$ (6.3); $d\Pi_3=ds_{12}ds_{23}/128\pi^3M^2$ (6.4) | two-body phase space; flat Dalitz plot |
| $V(r)=-(g^2/4\pi)e^{-Mr}/r$ (7.3) | tree exchange is the first Born approximation of a Yukawa potential |
| $\int d^d\ell_E(\ell_E^2+\Delta)^{-n}/(2\pi)^d=\Gamma(n-d/2)\Delta^{d/2-n}/(4\pi)^{d/2}\Gamma(n)$ (8.6) | master formula of dimensional regularisation |
| $D=4-E$ (8.7) | $\phi^4$ is renormalisable: only two- and four-point functions diverge |
| $\mathcal M=-\lambda-\frac{\lambda^2}{32\pi^2}[L(s)-L(4m^2)+L(t)+L(u)]$ (8.8) | renormalised one-loop amplitude; coupling grows like $\ln s$ |
| $\operatorname{Im}\mathcal M(\text{forward})=2E_{\rm cm}\lvert\mathbf p_{\rm cm}\rvert\sigma_{\rm tot}$ (9.3) | optical theorem; loops supply what trees lack |
| $L(s)=\frac{s}{\pi}\int ds'\operatorname{Im}L(s')/s'(s'-s)$ (9.5) | dispersion relation: Kramers–Kronig in $s$ |
| $\Gamma_\mu=G_F^2m_\mu^5/192\pi^3$ (E3.3) | muon decay; $\tau_\mu=2.197\ \mu\text{s}$ |

## Further reading

- M. E. Peskin and D. V. Schroeder, *An Introduction to Quantum Field Theory* (1995): Chapter 4 (interaction picture, Wick's theorem, Feynman rules, cross sections, Yukawa theory), Sections 7.1–7.3 (Källén–Lehmann, LSZ, optical theorem), Sections 10.1–10.2 (power counting, one-loop renormalisation of $\phi^4$).
- M. Srednicki, *Quantum Field Theory* (2007): Chapter 5 for the cleanest derivation of LSZ, Chapters 9–11 for Feynman rules and cross sections, Chapter 14 for one-loop corrections to the propagator.
- M. D. Schwartz, *Quantum Field Theory and the Standard Model* (2014): Chapters 5–7 (cross sections, the S-matrix, Feynman rules).
- S. Weinberg, *The Quantum Theory of Fields*, Vol. I (1995): Chapter 3 (the S-matrix from first principles) and Chapter 10 (spectral representations and the reduction formula without perturbation theory).
- A. Zee, *Quantum Field Theory in a Nutshell*: Chapter I.7 starts the diagram expansion from the zero-dimensional integral of Section 4.
- Original papers: F. J. Dyson, Phys. Rev. 75, 486 (1949); G. C. Wick, Phys. Rev. 80, 268 (1950); M. Gell-Mann and F. Low, Phys. Rev. 84, 350 (1951); H. Lehmann, K. Symanzik and W. Zimmermann, Nuovo Cimento 1, 205 (1955); R. E. Cutkosky, J. Math. Phys. 1, 429 (1960); G. 't Hooft and M. Veltman, Nucl. Phys. B 44, 189 (1972); T. Kinoshita and A. Sirlin, Phys. Rev. 113, 1652 (1959); R. Kleiss, W. J. Stirling and S. D. Ellis, Comput. Phys. Commun. 40, 359 (1986).
- Experiments quoted: MuLan Collaboration, Phys. Rev. D 87, 052003 (2013); CMS Collaboration, Nature Physics 18, 1329 (2022), arXiv:2202.06923; ATLAS Collaboration, Phys. Lett. B 846, 138223 (2023), arXiv:2304.01532; PIENU Collaboration, Phys. Rev. Lett. 115, 071801 (2015), arXiv:1506.05845; P. Vogel and J. F. Beacom, Phys. Rev. D 60, 053003 (1999).
- For the seismic side of Section 9.3: H. Kanamori and D. L. Anderson, "Importance of physical dispersion in surface wave and free oscillation problems: review", Rev. Geophys. Space Phys. 15, 105 (1977).
