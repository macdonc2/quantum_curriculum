# Module 21: Quantum electrodynamics

## Overview

Quantum electrodynamics (QED) is the quantum field theory of electrons, positrons and photons, and by extension of any charged lepton. It is the most precisely tested physical theory: the electron's magnetic moment is predicted and measured to about one part in $10^{12}$, and the comparison fixes the fine-structure constant to a tenth of a part per billion. It is also the theory behind a large part of applied radiation physics: the Klein–Nishina cross section sets the response of every gamma-gamma density tool in a borehole, the Bethe–Heitler cross sections set the radiation length of rock, and the energy-loss formulae set how far a cosmic-ray muon penetrates a volcano.

Sections 1–7 build the theory from the gauge principle and work the tree-level processes. Sections 8–13 do the one-loop corrections: self-energy, vacuum polarisation and the running coupling, the vertex and $g-2$, infrared divergences, renormalisation and the Lamb shift. Section 14 compares theory with the best measurements as of late 2026, and sections 15–16 turn the cross sections into the physics of borehole logging and muon radiography. The machinery (Feynman rules, Feynman parameters, dimensional regularisation) is from Module 20; general renormalisation theory is Module 22.

**Prerequisites.** [Module 18](../18-relativistic-qm/README.md) (Dirac equation, spinors, gamma matrices), [Module 19](../19-free-quantum-fields/README.md) (quantised Dirac and Maxwell fields, propagators), [Module 20](../20-interacting-fields/README.md) (Feynman rules, cross sections, first loops). [Module 06](../06-central-potentials-hydrogen/README.md) for hydrogen fine structure and [Module 09](../09-scattering-theory/README.md) for the Born approximation are used in sections 4 and 13.

**Learning objectives.** After this module you should be able to:

- derive the QED Lagrangian from local phase invariance and read off its Feynman rules;
- compute spin-summed amplitudes with traces, and check them with explicit matrices;
- derive the $e^+e^-\to\mu^+\mu^-$, Klein–Nishina, Mott, Rutherford, Bhabha and Møller cross sections;
- use the Ward identity to justify polarisation sums and explain charge universality;
- compute vacuum polarisation, the running of $\alpha$ and the Uehling potential, and $a=\alpha/2\pi$ from the vertex;
- explain how infrared divergences cancel, and estimate the Lamb shift to 0.02 per cent;
- state the 2026 status of $g-2$, $\alpha$, the proton radius and positronium, with numbers;
- compute gamma-ray attenuation and density-log response for a rock of given composition, and the minimum muon energy and flux for a muography survey.

## Bridge from wave physics

**Tree diagrams are Born approximations.** The lowest-order amplitude for scattering of an electron in a Coulomb field (section 4.5) is exactly the first Born approximation of Module 09 applied to the Dirac equation: the amplitude is the Fourier transform of the potential at the momentum transfer, multiplied by a spinor matrix element. Seismic Born imaging has the same structure.

**Propagators are Feynman Green's functions.** The fermion propagator $i(\not{p}+m)/(p^2-m^2+i\epsilon)$ and the photon propagator $-i\eta_{\mu\nu}/(q^2+i\epsilon)$ are the Fourier-space Green's functions of the Dirac and wave equations with the Feynman $i\epsilon$, which propagates positive frequencies forward in time and negative frequencies backward (Module 19). In a static problem the photon propagator reduces to $1/\lvert\mathbf{q}\rvert^2$, the Fourier transform of $1/4\pi r$.

**Self-energies and the Dyson equation.** Wave propagation in a random medium is described by a mean field obeying a Dyson equation $G = G_0 + G_0\Sigma G$, where the mass operator $\Sigma$ encodes multiple scattering and produces attenuation and dispersion of the coherent wave. Loop corrections in QED have exactly this form: the electron self-energy shifts the pole (the mass) and its residue, and the photon self-energy $\Pi(q^2)$ is the vacuum's dielectric function, with an absorptive part above the pair threshold tied to its real part by a Kramers–Kronig relation (section 9).

**Screening.** Virtual pairs screen a point charge, so the effective charge grows at short distance. The Uehling correction to the Coulomb potential is a superposition of Yukawa potentials, one per mass in the pair continuum: a spectral representation like those used for attenuation laws in viscoelastic media.

**Where the map fails.** The vacuum has no rest frame, so its "dielectric function" must be Lorentz invariant: it depends only on $q^2$, and gauge invariance forces the tensor structure $(q^2\eta^{\mu\nu}-q^\mu q^\nu)$. There is no grain size to cut off loop integrals, which diverge; renormalisation has a classical counterpart only in the effective-medium sense of Module 22. Fermion loops carry a minus sign no classical wave theory produces. The soft-photon divergences of section 11 have a classical origin (a flat radiated energy spectrum), but their resolution, that only inclusive rates are finite, is a statement about quantum measurement.

## 1. The gauge principle and the QED Lagrangian

### 1.1 Local phase invariance

The free Dirac Lagrangian $\bar\psi(i\gamma^\mu\partial_\mu - m)\psi$ is invariant under a global phase $\psi\to e^{i\theta}\psi$, with Noether current $\bar\psi\gamma^\mu\psi$. Under a phase that varies in spacetime the derivative picks up $i(\partial_\mu\theta)\psi$. Invariance is restored by a vector field $A_\mu$ in the covariant derivative of `notation.md`:

$$
D_\mu = \partial_\mu + ieQA_\mu,
\qquad
\psi \to e^{i\theta(x)}\psi,
\qquad
A_\mu \to A_\mu - \frac{1}{eQ}\,\partial_\mu\theta .
\tag{1.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\psi(x)$ | Dirac field of the charged fermion | mass dimension 3/2 |
| $A_\mu(x)$ | electromagnetic four-potential | mass dimension 1 |
| $e$ | magnitude of the electron charge, $e = \sqrt{4\pi\alpha}\approx 0.3028$ in Heaviside–Lorentz natural units | dimensionless |
| $Q$ | charge of the field in units of $e$; $Q=-1$ for the electron and muon | dimensionless |
| $\theta(x)$ | local phase (gauge function) | dimensionless |

Then $D_\mu\psi\to e^{i\theta}D_\mu\psi$. The field strength $F_{\mu\nu}=\partial_\mu A_\nu-\partial_\nu A_\mu$ is invariant, which is why the photon's kinetic term must be built from it. A mass term $\tfrac12 m_\gamma^2 A_\mu A^\mu$ is not invariant, so the photon is massless (current bound $m_\gamma < 10^{-18}$ eV from the solar-wind magnetic field, PDG).

### 1.2 The Lagrangian and field equations

The most general gauge-invariant, Lorentz-invariant, parity-conserving Lagrangian with terms of mass dimension at most four is

$$
\mathcal{L}_{\text{QED}} = \bar\psi\,(i\gamma^\mu D_\mu - m)\,\psi - \tfrac14 F_{\mu\nu}F^{\mu\nu}
= \bar\psi(i\not{\partial}-m)\psi - \tfrac14 F_{\mu\nu}F^{\mu\nu} - eQ\,\bar\psi\gamma^\mu\psi\,A_\mu .
\tag{1.2}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $m$ | fermion mass | mass dimension 1 |
| $F_{\mu\nu}$ | field strength; $F^{0i} = -E^i$, $F^{ij} = -\epsilon^{ijk}B^k$ | mass dimension 2 |
| $\bar\psi = \psi^\dagger\gamma^0$ | Dirac adjoint | mass dimension 3/2 |

The restriction to dimension four makes the theory renormalisable (section 12); a Pauli term $\bar\psi\sigma^{\mu\nu}\psi F_{\mu\nu}$ has dimension five and appears only as a loop effect (section 10). Varying (1.2) gives

$$
(i\not{D} - m)\psi = 0,
\qquad
\partial_\mu F^{\mu\nu} = j^\nu \equiv eQ\,\bar\psi\gamma^\nu\psi ,
\tag{1.3}
$$

the Dirac equation in an external field and Maxwell's equations with the Dirac current as source ($j^\nu$: electromagnetic current, mass dimension 3). For the electron $j^0 = -e\psi^\dagger\psi$, a negative charge density, as it should be. Antisymmetry of $F$ gives $\partial_\nu j^\nu = 0$: current conservation is a consequence of the gauge structure, and it is the origin of the Ward identity (section 6).

### 1.3 Gauge fixing and the photon propagator

The quadratic operator for $A_\mu$ in (1.2), $-k^2\eta^{\mu\nu}+k^\mu k^\nu$, annihilates pure-gauge modes $A_\mu\propto k_\mu$ and so has no inverse. One adds a gauge-fixing term $-\frac{1}{2\xi}(\partial_\mu A^\mu)^2$ (justified properly by the Faddeev–Popov procedure of Module 23). The inverse is then the photon propagator

$$
\tilde D_{\mu\nu}(q) = \frac{-i}{q^2+i\epsilon}\left[\eta_{\mu\nu} - (1-\xi)\frac{q_\mu q_\nu}{q^2}\right],
\tag{1.4}
$$

with $\xi$ the gauge parameter (dimensionless; $\xi=1$ Feynman gauge, $\xi=0$ Landau gauge). Physical amplitudes do not depend on $\xi$, because the $q_\mu q_\nu$ terms are contracted into conserved currents and vanish (section 6). We use Feynman gauge throughout.

## 2. Feynman rules

From (1.2) and Module 20, the rules for an amplitude $i\mathcal{M}$ are:

| Element | Factor |
|---|---|
| vertex (fermion of charge $Q$, photon index $\mu$) | $-ieQ\gamma^\mu$; for $e^-$ and $\mu^-$ this is $+ie\gamma^\mu$ |
| internal fermion, momentum $p$ along the arrow | $\dfrac{i(\not{p}+m)}{p^2-m^2+i\epsilon}$ |
| internal photon | $\dfrac{-i\eta_{\mu\nu}}{q^2+i\epsilon}$ |
| incoming fermion / outgoing fermion | $u^s(p)$ / $\bar u^s(p)$ |
| incoming antifermion / outgoing antifermion | $\bar v^s(p)$ / $v^s(p)$ |
| incoming / outgoing photon | $\epsilon_\mu(k)$ / $\epsilon^*_\mu(k)$ |
| closed loop | $\int d^4k/(2\pi)^4$; a factor $-1$ for each fermion loop |
| identical fermions | relative sign $-1$ between diagrams differing by exchange of two external fermions |

Momentum is conserved at each vertex; spinors are normalised to $\bar u u = 2m$ (Module 18). Relative signs between diagrams matter; overall phases do not.

For a two-body process $1+2\to 3+4$ in the centre-of-mass (CM) frame, Module 20 gives

$$
\left(\frac{d\sigma}{d\Omega}\right)_{\text{CM}} = \frac{1}{64\pi^2 s}\,\frac{\lvert\mathbf{p}_f\rvert}{\lvert\mathbf{p}_i\rvert}\,\overline{\lvert\mathcal{M}\rvert^2},
\tag{2.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $s = (p_1+p_2)^2$ | squared CM energy (Mandelstam $s$); also $t=(p_1-p_3)^2$, $u=(p_1-p_4)^2$ | mass dimension 2 |
| $\mathbf{p}_i$, $\mathbf{p}_f$ | initial and final CM three-momenta | mass dimension 1 |
| $\overline{\lvert\mathcal{M}\rvert^2}$ | squared amplitude averaged over initial and summed over final spins | dimensionless for $2\to2$ |
| $d\Omega$ | solid angle of particle 3 | sr |

To convert to laboratory units use $(\hbar c)^2 = 0.389379\ \text{mb GeV}^2$.

## 3. Trace technology

Unpolarised cross sections need $\sum_{\text{spins}}\lvert\mathcal{M}\rvert^2$. Writing $\lvert\bar u\Gamma u\rvert^2 = \bar u\Gamma u\,\bar u\bar\Gamma u$ with $\bar\Gamma=\gamma^0\Gamma^\dagger\gamma^0$, the spin sums (Module 18)

$$
\sum_s u^s(p)\bar u^s(p) = \not{p}+m,
\qquad
\sum_s v^s(p)\bar v^s(p) = \not{p}-m
\tag{3.1}
$$

turn the sum into a trace of a product of gamma matrices. For photons, the sum over the two physical polarisations can be replaced by

$$
\sum_{\lambda=1,2}\epsilon^{\lambda}_\mu(k)\,\epsilon^{\lambda*}_\nu(k) \;\to\; -\eta_{\mu\nu},
\tag{3.2}
$$

which is legitimate only because of the Ward identity (section 6). The traces follow from the Clifford algebra $\{\gamma^\mu,\gamma^\nu\}=2\eta^{\mu\nu}$, cyclicity of the trace and $\operatorname{Tr}\mathbb{1}=4$:

$$
\begin{aligned}
&\operatorname{Tr}(\text{odd number of }\gamma\text{'s}) = 0,
\qquad
\operatorname{Tr}(\not{a}\not{b}) = 4\,a\cdot b,\\
&\operatorname{Tr}(\not{a}\not{b}\not{c}\not{d}) = 4\left[(a\cdot b)(c\cdot d) - (a\cdot c)(b\cdot d) + (a\cdot d)(b\cdot c)\right],
\end{aligned}
\tag{3.3}
$$

where $a,b,c,d$ are arbitrary four-vectors. Longer strings follow recursively: $\operatorname{Tr}(\not{a}_1\cdots\not{a}_{n}) = \sum_{k=2}^{n}(-1)^k(a_1\cdot a_k)\operatorname{Tr}(\not{a}_2\cdots\widehat{\not{a}_k}\cdots\not{a}_n)$ (hat: omitted), proved by anticommuting $\not{a}_1$ to the right and using cyclicity; odd traces vanish by inserting $(\gamma^5)^2=\mathbb{1}$. With $\gamma^5 = i\gamma^0\gamma^1\gamma^2\gamma^3$,

$$
\operatorname{Tr}\gamma^5 = \operatorname{Tr}(\gamma^5\not{a}\not{b}) = 0,
\qquad
\operatorname{Tr}(\gamma^5\gamma^\mu\gamma^\nu\gamma^\rho\gamma^\sigma) = -4i\,\epsilon^{\mu\nu\rho\sigma},\quad \epsilon^{0123}=+1 ,
\tag{3.4}
$$

($\epsilon^{\mu\nu\rho\sigma}$: totally antisymmetric symbol, so $\epsilon_{0123}=-1$). The sign is fixed by direct computation: $\gamma^0\gamma^1\gamma^2\gamma^3 = -i\gamma^5$, so $\operatorname{Tr}(\gamma^5\gamma^0\gamma^1\gamma^2\gamma^3) = -4i$. Textbooks differ in the sign convention for $\epsilon$, so check before borrowing a formula; the script uses the equivalent form $+4i\,\epsilon^{\mu\nu\rho\sigma}$ with $\epsilon^{0123}=-1$. Contractions in four dimensions:

$$
\gamma^\mu\gamma_\mu = 4,\quad
\gamma^\mu\not{a}\gamma_\mu = -2\not{a},\quad
\gamma^\mu\not{a}\not{b}\gamma_\mu = 4\,a\cdot b,\quad
\gamma^\mu\not{a}\not{b}\not{c}\gamma_\mu = -2\not{c}\not{b}\not{a}.
\tag{3.5}
$$

In $d$ dimensions (needed in section 8) these become $\gamma^\mu\gamma_\mu=d$, $\gamma^\mu\not{a}\gamma_\mu=-(d-2)\not{a}$, and so on. Every identity in (3.3)–(3.5) is basis independent, and script `01_traces_and_ee_to_mumu.py` checks all of them with random four-vectors in both the Dirac and Weyl bases.

## 4. Electron–positron annihilation to muons, and its crossings

### 4.1 Amplitude and spin sum

$e^-(p)\,e^+(p')\to\mu^-(k)\,\mu^+(k')$ has a single diagram at lowest order: annihilation into a virtual photon of momentum $q=p+p'$, $q^2=s$. With the rules of section 2 (both vertices $+ie\gamma$),

$$
\mathcal{M} = \frac{e^2}{s}\,\left[\bar v(p')\gamma^\mu u(p)\right]\left[\bar u(k)\gamma_\mu v(k')\right],
\tag{4.1}
$$

dropping an overall phase. Averaging over the four initial spin states and summing over the final ones, (3.1) gives a product of two traces:

$$
\frac14\sum_{\text{spins}}\lvert\mathcal{M}\rvert^2 = \frac{e^4}{4s^2}\,
\operatorname{Tr}\!\left[(\not{p}'-m_e)\gamma^\mu(\not{p}+m_e)\gamma^\nu\right]
\operatorname{Tr}\!\left[(\not{k}+m_\mu)\gamma_\mu(\not{k}'-m_\mu)\gamma_\nu\right],
\tag{4.2}
$$

with $m_e$, $m_\mu$ the electron and muon masses. By (3.3) the first trace is $4[p'^\mu p^\nu + p'^\nu p^\mu - \eta^{\mu\nu}(p\cdot p' + m_e^2)]$ and the second has the same form. Contracting the two tensors term by term (nine products, most of which cancel),

$$
\frac14\sum\lvert\mathcal{M}\rvert^2 = \frac{8e^4}{s^2}\left[(p\cdot k)(p'\cdot k') + (p\cdot k')(p'\cdot k) + m_\mu^2\,(p\cdot p') + m_e^2\,(k\cdot k') + 2m_e^2m_\mu^2\right].
\tag{4.3}
$$

### 4.2 Cross section

In the CM frame, with $m_e\to0$ ($m_e^2/s<10^{-5}$ at any muon-producing energy), take $p=E(1,0,0,1)$, $p'=E(1,0,0,-1)$, $k=(E,\lvert\mathbf{k}\rvert\sin\theta,0,\lvert\mathbf{k}\rvert\cos\theta)$, $s=4E^2$. Then $p\cdot k = p'\cdot k' = E(E-\lvert\mathbf{k}\rvert\cos\theta)$, $p\cdot k' = p'\cdot k = E(E+\lvert\mathbf{k}\rvert\cos\theta)$, $p\cdot p'=2E^2$, and

$$
\frac14\sum\lvert\mathcal{M}\rvert^2 = e^4\left[\left(1+\frac{m_\mu^2}{E^2}\right) + \left(1-\frac{m_\mu^2}{E^2}\right)\cos^2\theta\right],
\tag{4.4}
$$

where $E=\sqrt{s}/2$ is the beam energy and $\theta$ the angle between $e^-$ and $\mu^-$. Inserting in (2.1) with $\lvert\mathbf{k}\rvert/E=\beta$ (muon velocity, $\beta^2 = 1-4m_\mu^2/s$) gives $d\sigma/d\Omega = (\alpha^2/4s)\,\beta\,[2-\beta^2+\beta^2\cos^2\theta]$, and integrating over angles,

$$
\sigma(e^+e^-\to\mu^+\mu^-) = \frac{4\pi\alpha^2}{3s}\,\beta\,\frac{3-\beta^2}{2}
\;\xrightarrow{\;s\gg m_\mu^2\;}\;
\frac{4\pi\alpha^2}{3s} = \frac{86.85\ \text{nb}}{s\,[\text{GeV}^2]} .
\tag{4.5}
$$

Checks: the cross section vanishes at threshold like $\beta$ and peaks at $\sqrt{s}=0.250$ GeV at 1.01 µb; at high energy $s\,\sigma$ is constant because $s$ is the only scale. This "point cross section" is the unit for $R = \sigma(e^+e^-\to\text{hadrons})/\sigma(\mu\mu)$ (Module 23).

### 4.3 Helicity structure

Why $1+\cos^2\theta$? In the massless limit the vector coupling connects only an $e^-$ and $e^+$ of opposite helicity, so the virtual photon has spin projection $\pm1$ along the beam. The four surviving helicity amplitudes (computed with explicit spinors in script 01) are

$$
\lvert\mathcal{M}(e^-_Re^+_L\to\mu^-_R\mu^+_L)\rvert^2 = e^4(1+\cos\theta)^2,
\qquad
\lvert\mathcal{M}(e^-_Re^+_L\to\mu^-_L\mu^+_R)\rvert^2 = e^4(1-\cos\theta)^2,
\tag{4.6}
$$

and the same with $L\leftrightarrow R$ throughout; the subscripts $R,L$ denote helicity $\pm\tfrac12$. The angular factors are $\lvert d^1_{1,\pm1}(\theta)\rvert^2$ for a spin-1 intermediate state (Module 05); the other twelve combinations are suppressed by $m^2/E^2$, and the average is $e^4(1+\cos^2\theta)$.

### 4.4 The $Z$ boson at PETRA energies

Above about 10 GeV the $Z$ boson (mass $M_Z = 91.1880$ GeV, width $\Gamma_Z=2.4955$ GeV, PDG 2024) contributes a second diagram. Its interference with the photon adds a $\cos\theta$-odd term. At tree level, with massless leptons,

$$
s\,\frac{d\sigma}{d\Omega} = \frac{\alpha^2}{4}\left[F_1(s)\,(1+\cos^2\theta) + 2F_2(s)\cos\theta\right],
\qquad
\begin{aligned}
F_1 &= 1 + 2g_V^2\,\mathrm{Re}\,\chi + (g_V^2+g_A^2)^2\lvert\chi\rvert^2,\\
F_2 &= 2g_A^2\,\mathrm{Re}\,\chi + 4g_V^2g_A^2\lvert\chi\rvert^2,
\end{aligned}
\tag{4.7}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\chi(s) = \dfrac{s}{(s-M_Z^2+iM_Z\Gamma_Z)\,4\sin^2\theta_W\cos^2\theta_W}$ | ratio of $Z$ to photon propagators times couplings | dimensionless |
| $g_V = -\tfrac12+2\sin^2\theta_W$, $g_A=-\tfrac12$ | vector and axial couplings of a charged lepton to the $Z$ | dimensionless |
| $\sin^2\theta_W\approx0.2312$ | effective weak mixing angle | dimensionless |

The forward–backward asymmetry is $A_{FB} = 3F_2/(4F_1)\approx \tfrac32 g_A^2\,\mathrm{Re}\,\chi$, which is $-0.087$ at $\sqrt{s}=34.4$ GeV. Worked example 1 compares this with JADE data from PETRA (DESY). The weak interaction itself is Module 24.

### 4.5 Crossing: $e\mu$ scattering, Mott and Rutherford

In the massless limit (4.4) reads $\overline{\lvert\mathcal{M}\rvert^2} = 2e^4(t^2+u^2)/s^2$. The amplitude for $e^-\mu^-\to e^-\mu^-$ is obtained by crossing the incoming positron and outgoing muon, which exchanges $s\leftrightarrow t$ (and an overall sign of $\overline{\lvert\mathcal{M}\rvert^2}$ for each crossed fermion, here two, so none):

$$
\overline{\lvert\mathcal{M}\rvert^2}(e^-\mu^-\to e^-\mu^-) = 2e^4\,\frac{s^2+u^2}{t^2}.
\tag{4.8}
$$

The $1/t^2$ is the photon propagator at spacelike momentum transfer $t = q^2 = -\lvert\mathbf{q}\rvert^2$ in the CM frame: the forward peak of Coulomb scattering.

Now let the target be infinitely heavy and of charge $Ze$: an external static field $A^0(\mathbf{x}) = Ze/(4\pi r)$, i.e. $\tilde A^0(\mathbf{q}) = Ze/\lvert\mathbf{q}\rvert^2$. The amplitude for an electron of momentum $\mathbf{p}$ scattering to $\mathbf{p}'$ is $\mathcal{M} = (Ze^2/\lvert\mathbf{q}\rvert^2)\,\bar u(p')\gamma^0u(p)$, and for potential scattering with relativistic normalisation $d\sigma/d\Omega = \overline{\lvert\mathcal{M}\rvert^2}/16\pi^2$. Averaging over the initial spin, $\tfrac12\operatorname{Tr}[(\not{p}'+m)\gamma^0(\not{p}+m)\gamma^0] = 2(2E^2 - p\cdot p' + m^2) = 4E^2[1-\beta^2\sin^2(\theta/2)]$, and with $\lvert\mathbf{q}\rvert^2 = 4\lvert\mathbf{p}\rvert^2\sin^2(\theta/2)$,

$$
\frac{d\sigma}{d\Omega}\bigg\vert_{\text{Mott}} = \frac{Z^2\alpha^2}{4\lvert\mathbf{p}\rvert^2\beta^2\sin^4(\theta/2)}\left[1-\beta^2\sin^2\frac{\theta}{2}\right]
\;\xrightarrow{\;\beta\to0\;}\;
\frac{Z^2\alpha^2}{16E_k^2\sin^4(\theta/2)} ,
\tag{4.9}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $Z$ | nuclear charge number | dimensionless |
| $\mathbf{p}$, $E$, $\beta$ | electron momentum, energy, velocity | mass dimension 1, 1, dimensionless |
| $E_k = \tfrac12 m\beta^2$ | non-relativistic kinetic energy | mass dimension 1 |
| $\theta$ | scattering angle | rad |

The limit is Rutherford's formula, which is also the exact non-relativistic quantum result (Module 09). The factor $1-\beta^2\sin^2(\theta/2)$ is the effect of spin: a relativistic electron cannot scatter straight back, because the vector coupling conserves helicity. Corrections are of relative order $Z\alpha$ (second Born term) and from the nuclear form factor at $\lvert\mathbf{q}\rvert\gtrsim 1/R_{\text{nucleus}}$, which is how nuclear radii are measured.

### 4.6 Bhabha and Møller scattering in outline

When the external fermions are identical there are two diagrams. For Bhabha scattering $e^+e^-\to e^+e^-$ they are $s$-channel annihilation and $t$-channel exchange; for Møller scattering $e^-e^-\to e^-e^-$ they are $t$- and $u$-channel exchange, with a relative minus sign from Fermi statistics. The squares and the interference term follow from the same traces; in the massless limit

$$
\begin{aligned}
\overline{\lvert\mathcal{M}\rvert^2}_{\text{Bhabha}} &= 2e^4\left[\frac{s^2+u^2}{t^2} + \frac{2u^2}{st} + \frac{t^2+u^2}{s^2}\right],\\
\overline{\lvert\mathcal{M}\rvert^2}_{\text{Møller}} &= 2e^4\left[\frac{s^2+u^2}{t^2} + \frac{2s^2}{tu} + \frac{s^2+t^2}{u^2}\right].
\end{aligned}
\tag{4.10}
$$

The first and last terms are the squares of the individual diagrams, each a crossing of (4.8); the middle term is the interference. Small-angle Bhabha scattering, dominated by $1/t^2$ and almost pure QED, is how $e^+e^-$ colliders measure luminosity (at LEP to better than 0.1 per cent).

## 5. Compton scattering and the Klein–Nishina formula

### 5.1 Amplitude and spin sum

For $\gamma(k)\,e^-(p)\to\gamma(k')\,e^-(p')$ there are two diagrams: absorption followed by emission ($s$-channel, internal momentum $p+k$) and emission followed by absorption ($u$-channel, internal momentum $p-k'$). Using $(p+k)^2-m^2 = 2p\cdot k$ and $(p-k')^2-m^2 = -2p\cdot k'$,

$$
\mathcal{M} = -e^2\,\epsilon^*_\mu(k')\,\epsilon_\nu(k)\;\bar u(p')\left[\frac{\gamma^\mu(\not{p}+\not{k}+m)\gamma^\nu}{2p\cdot k} + \frac{\gamma^\nu(\not{p}-\not{k}'+m)\gamma^\mu}{-2p\cdot k'}\right]u(p).
\tag{5.1}
$$

Summing over photon polarisations with (3.2) and over electron spins with (3.1),

$$
\frac14\sum\lvert\mathcal{M}\rvert^2 = \frac{e^4}{4}\,\operatorname{Tr}\!\left[(\not{p}'+m)\,\Gamma^{\mu\nu}(\not{p}+m)\,\bar\Gamma_{\mu\nu}\right],
\tag{5.2}
$$

with $\Gamma^{\mu\nu}$ the bracket of (5.1) and $\bar\Gamma_{\mu\nu}=\gamma^0\Gamma^\dagger_{\mu\nu}\gamma^0$. With (3.5) the traces of up to eight gamma matrices reduce, after a page of algebra (Peskin and Schroeder section 5.5), to

$$
\frac14\sum\lvert\mathcal{M}\rvert^2 = 2e^4\left[\frac{p\cdot k'}{p\cdot k} + \frac{p\cdot k}{p\cdot k'} + 2m^2\left(\frac{1}{p\cdot k}-\frac{1}{p\cdot k'}\right) + m^4\left(\frac{1}{p\cdot k}-\frac{1}{p\cdot k'}\right)^2\right].
\tag{5.3}
$$

Script 02 evaluates (5.1) for all sixteen spin and polarisation states and reproduces (5.3) to $10^{-14}$.

### 5.2 The laboratory frame

Let the electron be at rest, $p=(m,\mathbf{0})$, and the photon have energy $\omega$ before and $\omega'$ after scattering through angle $\theta$. Then

$$
p\cdot k = m\omega,\qquad p\cdot k' = m\omega',
\tag{5.4}
$$

and energy–momentum conservation, $(p+k-k')^2=m^2$, gives $m(\omega-\omega') = \omega\omega'(1-\cos\theta)$, i.e. the Compton formula

$$
\omega' = \frac{\omega}{1+(\omega/m)(1-\cos\theta)} .
\tag{5.5}
$$

The wavelength shift is $(2\pi/m)(1-\cos\theta)$, with $2\pi\hbar/m_ec = 2.426$ pm. Backscattered photons from a high-energy source approach $m/2 = 255.5$ keV: the backscatter peak in gamma-ray spectra. With (5.4) and (5.5), $1/(p\cdot k)-1/(p\cdot k') = -(1-\cos\theta)/m^2$, and the bracket in (5.3) collapses to $\omega'/\omega+\omega/\omega'-\sin^2\theta$. The two-body phase space in the lab gives $d\sigma/d\Omega = \overline{\lvert\mathcal{M}\rvert^2}\,(\omega'/\omega)^2/(64\pi^2m^2)$, so

$$
\frac{d\sigma}{d\Omega} = \frac{r_e^2}{2}\left(\frac{\omega'}{\omega}\right)^2\left[\frac{\omega'}{\omega}+\frac{\omega}{\omega'}-\sin^2\theta\right],
\qquad r_e = \frac{\alpha}{m} = 2.8179\ \text{fm},
\tag{5.6}
$$

the Klein–Nishina formula (1929), with $r_e$ the classical electron radius. At $\omega\ll m$ it becomes the classical Thomson cross section $\tfrac12 r_e^2(1+\cos^2\theta)$, the dipole radiation pattern of an electron driven by an unpolarised wave; as $\omega$ grows, large-angle scattering is suppressed.

### 5.3 Total cross section

Integrating (5.6) over angles, with $x = \omega/m$,

$$
\sigma_{\text{KN}} = 2\pi r_e^2\left\{\frac{1+x}{x^2}\left[\frac{2(1+x)}{1+2x}-\frac{\ln(1+2x)}{x}\right]+\frac{\ln(1+2x)}{2x}-\frac{1+3x}{(1+2x)^2}\right\}.
\tag{5.7}
$$

Its limits are

$$
\sigma_{\text{KN}} \to \sigma_T\left(1-2x+\tfrac{26}{5}x^2-\cdots\right)\ (x\ll1),
\qquad
\sigma_{\text{KN}}\to \frac{\pi r_e^2}{x}\left(\ln 2x+\tfrac12\right)\ (x\gg1),
\tag{5.8}
$$

where $\sigma_T = 8\pi r_e^2/3 = 0.66525$ b is the Thomson cross section. At the Cs-137 line (661.7 keV, $x=1.295$) $\sigma_{\text{KN}} = 0.2562$ b per electron, 38.5 per cent of Thomson, and the mean fraction of the photon energy given to the electron is 0.382. Both are computed in script 02.

Equation (5.7) treats electrons as free and at rest, accurate to better than a per cent above a few hundred keV; at lower energies binding and coherent (Rayleigh) scattering matter (tabulated in NIST XCOM).

## 6. The Ward identity

Write any amplitude with an external photon as $\mathcal{M} = \epsilon_\mu(k)\mathcal{M}^\mu(k)$. The Ward identity is

$$
k_\mu\,\mathcal{M}^\mu(k) = 0
\tag{6.1}
$$

whenever all other external charged particles are on shell. For Compton scattering: replace $\epsilon_\nu(k)$ by $k_\nu$ in (5.1). In the first term, $(\not{p}+\not{k}+m)\not{k}u(p) = [(\not{p}+m)\not{k}]u(p) = [2p\cdot k - \not{k}(\not{p}-m)]u(p) = 2p\cdot k\,u(p)$, using $\not{k}\not{k}=k^2=0$ and the Dirac equation $(\not{p}-m)u=0$; the term becomes $\bar u(p')\gamma^\mu u(p)$. In the second, $\bar u(p')\not{k}(\not{p}'-\not{k}+m) = 2p'\cdot k\,\bar u(p')$ in the same way, and $p'\cdot k = p\cdot k'$ by momentum conservation; the term becomes $-\bar u(p')\gamma^\mu u(p)$. The sum vanishes; neither diagram does alone (script 02 checks both statements numerically). The general proof uses $\partial_\mu j^\mu=0$ inside time-ordered products. For the vertex function $\Gamma^\mu(p',p)$ and full propagator $S(p)$ the Ward–Takahashi identity reads

$$
-i\,q_\mu\Gamma^\mu(p+q,p) = S^{-1}(p+q) - S^{-1}(p),
\tag{6.2}
$$

where $\Gamma^\mu$ is normalised so that $\Gamma^\mu = \gamma^\mu$ at tree level and $S = i/(\not{p}-m)$ at tree level. Two consequences run through the rest of the module.

1. **Polarisation sums.** With the null vector $\tilde k = (k^0,-\mathbf{k})$, the sum over the two transverse polarisations is $-\eta_{\mu\nu} + (k_\mu\tilde k_\nu + \tilde k_\mu k_\nu)/(k\cdot\tilde k)$, and the extra terms vanish by (6.1). This justifies (3.2).
2. **Charge universality.** At $q\to0$, (6.2) gives $Z_1=Z_2$ (section 12), so charge is renormalised only by vacuum polarisation, the same for every particle. That is why electron and proton charges are equal and opposite to better than $10^{-21}$ despite the proton's strong-interaction dressing.

## 7. Bremsstrahlung, pair production and the radiation length

### 7.1 Why the cross sections are logarithmic

An electron passing a nucleus emits a photon (bremsstrahlung); a photon converts into $e^+e^-$ in the field of a nucleus (pair production). The two are related by crossing; their Born cross sections were derived by Bethe and Heitler (1934). We give the physics and results; Heitler's book and Tsai (1974) give the derivations.

Both cross sections are of order $\alpha Z^2 r_e^2$ times a logarithm. The logarithm counts the range of momentum transfers $\lvert\mathbf{q}\rvert$ to the nucleus that contribute with equal weight, as for any Coulomb process ($d\sigma\propto d\lvert\mathbf{q}\rvert^2/\lvert\mathbf{q}\rvert^4$ times a phase-space factor $\propto\lvert\mathbf{q}\rvert^2$). The lower end is the minimum longitudinal momentum transfer needed to put the final state on shell; for bremsstrahlung with $E, E-k\gg m$,

$$
q_{\min} = \frac{m^2k}{2E(E-k)} ,
\tag{7.1}
$$

($E$: electron energy before emission). The upper end is of order $m$. When $q_{\min}$ falls below the inverse Thomas–Fermi radius of the atom, $\sim\alpha m Z^{1/3}$, the atomic electrons screen the nucleus and the cutoff becomes $1/r_{\text{atom}}$ instead: this is "complete screening", reached for electron energies above a few hundred MeV except at the tip of the spectrum, $y = k/E\to1$. The logarithm then becomes $\ln(184\,Z^{-1/3})$, the ratio of the atomic radius to the electron Compton wavelength with a constant from the Thomas–Fermi form factor.

### 7.2 Complete-screening spectra and the radiation length

With complete screening the bremsstrahlung spectrum takes the form

$$
\frac{d\sigma_{\text{brem}}}{dk} = \frac{A}{X_0N_A\,k}\left(\frac43-\frac43y+y^2\right),\qquad y = \frac{k}{E},
\tag{7.2}
$$

which defines the radiation length $X_0$; a term smaller by a factor of order $1/(9L_{\text{rad}})$, about 3 per cent, is dropped. Tsai's evaluation, including the atomic electrons and the Coulomb correction to the Born approximation, is

$$
\frac{1}{X_0} = 4\alpha r_e^2\,\frac{N_A}{A}\left\{Z^2\left[L_{\text{rad}}-f(Z)\right] + Z\,L'_{\text{rad}}\right\},
\qquad
L_{\text{rad}} = \ln(184.15\,Z^{-1/3}),\quad L'_{\text{rad}} = \ln(1194\,Z^{-2/3}),
\tag{7.3}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $X_0$ | radiation length (as a column density) | g cm$^{-2}$ |
| $A$ | molar mass | g mol$^{-1}$ |
| $N_A$ | Avogadro constant | mol$^{-1}$ |
| $k$ | photon energy | MeV |
| $f(Z)$ | Coulomb correction, $f\approx 1.202\,(\alpha Z)^2$ for small $\alpha Z$ | dimensionless |
| $L_{\text{rad}}$, $L'_{\text{rad}}$ | screening logarithms for the nucleus and the atomic electrons (valid for $Z>4$) | dimensionless |

Since $\int_0^1(\tfrac43-\tfrac43y+y^2)dy = 1$, the energy-weighted integral of (7.2) is $E\,A/(X_0N_A)$: a high-energy electron loses energy as $dE/dX = -E/X_0$, so $X_0$ is the e-folding column density. For PDG "standard rock" ($Z=11$, $A=22$, $\rho=2.65$ g cm$^{-3}$), (7.3) gives $X_0 = 26.54$ g cm$^{-2}$ (10.0 cm); script 04 reproduces PDG values for nine materials to 0.1 per cent.

Pair production with complete screening is the crossed spectrum,

$$
\frac{d\sigma_{\text{pair}}}{dx} = \frac{A}{X_0N_A}\left[1-\frac43x(1-x)\right],\qquad x = \frac{E_+}{k},
\tag{7.4}
$$

($E_+$: positron energy). Without screening, the high-energy Born cross section in the field of a nucleus is

$$
\sigma_{\text{pair}} = \alpha Z^2r_e^2\left[\frac{28}{9}\ln\frac{2k}{m} - \frac{218}{27}\right] \quad (m\ll k\ll m/\alpha Z^{1/3}),
\tag{7.5}
$$

and with complete screening, integrating (7.4),

$$
\sigma_{\text{pair}} = \frac79\,\frac{A}{X_0N_A}.
\tag{7.6}
$$

A high-energy photon converts after a mean free path $\tfrac97X_0$. The threshold is $2m=1.022$ MeV in a nuclear field and $4m$ in an electron's field; script 02 uses Maximon's series, which reduces to (7.5) at high energy.

### 7.3 Critical energy and showers

Ionisation loss (section 16) is about 2 MeV per g cm$^{-2}$ and radiative loss is $E/X_0$; they are equal at the critical energy $E_c\approx610\ \text{MeV}/(Z+1.24)$, about 50 MeV in rock. Above $E_c$ bremsstrahlung and pair production alternate in a cascade that doubles the particle number per radiation length, so the shower maximum lies near $t_{\max}\approx\ln(E_0/E_c)/\ln 2$ radiation lengths (Heitler's toy model). A 1 TeV electron shower in rock peaks after about 14 $X_0$, 1.4 m. For a muon both radiative processes are suppressed by $(m_e/m_\mu)^2 = 1/42{,}753$, which is why muons reach kilometres into rock (section 16).

## 8. Loops: divergences and the electron self-energy

### 8.1 Which diagrams diverge

A one-loop diagram integrates over a loop momentum $\ell$ with $d^4\ell$ and divides by one power of $\ell$ per fermion propagator and two per photon propagator. Counting powers for a diagram with $N_e$ external electron lines and $N_\gamma$ external photons gives the superficial degree of divergence

$$
D = 4 - \tfrac32 N_e - N_\gamma ,
\tag{8.1}
$$

independent of the number of loops because $e$ is dimensionless. Only three amplitudes have $D\geq0$ and survive: the electron self-energy ($D=1$), vacuum polarisation ($D=2$) and the vertex ($D=0$). Three-photon amplitudes vanish (Furry's theorem) and light-by-light scattering is finite by gauge invariance. Each divergence is absorbed into a parameter of (1.2): this is renormalisability (Module 22).

We regulate by continuing to $d = 4-\varepsilon$ dimensions (Module 20). After combining denominators with Feynman parameters and shifting the loop momentum, every one-loop integral reduces to

$$
\int\frac{d^d\ell}{(2\pi)^d}\,\frac{1}{(\ell^2-\Delta)^2} = \frac{i}{(4\pi)^{d/2}}\,\Gamma\!\left(2-\tfrac d2\right)\Delta^{d/2-2}
= \frac{i}{16\pi^2}\left[\frac{2}{\varepsilon}-\gamma_E+\ln\frac{4\pi}{\Delta}+O(\varepsilon)\right],
\tag{8.2}
$$

and its relatives with $\ell^2$ in the numerator. Here $\Delta$ (mass dimension 2) depends on Feynman parameters and external momenta, $\gamma_E=0.5772$, and the $2/\varepsilon$ pole plays the role of $\ln\Lambda^2$ with a momentum cutoff $\Lambda$.

### 8.2 The self-energy

The one-loop electron self-energy, with a small photon mass $\mu$ to control infrared behaviour, is

$$
-i\Sigma_2(p) = (ie)^2\int\frac{d^4k}{(2\pi)^4}\,\gamma^\nu\frac{i(\not{k}+m)}{k^2-m^2+i\epsilon}\gamma_\nu\,\frac{-i}{(p-k)^2-\mu^2+i\epsilon}.
\tag{8.3}
$$

Using $\gamma^\nu\not{k}\gamma_\nu = -(d-2)\not{k}$, $\gamma^\nu\gamma_\nu=d$, a Feynman parameter $x$ and (8.2),

$$
\Sigma_2(p) = \frac{\alpha}{2\pi}\int_0^1dx\,(2m - x\not{p})\left[\frac{2}{\varepsilon}-\gamma_E+\ln\frac{4\pi\tilde\mu^2}{\Delta_\Sigma}\right] + (\text{finite terms linear in }m,\not{p}),
\qquad
\Delta_\Sigma = -x(1-x)p^2 + x\mu^2 + (1-x)m^2 ,
\tag{8.4}
$$

with $\tilde\mu$ the arbitrary scale of dimensional regularisation. The full propagator is a geometric (Dyson) series of self-energy insertions,

$$
S(p) = \frac{i}{\not{p}-m_0} + \frac{i}{\not{p}-m_0}(-i\Sigma)\frac{i}{\not{p}-m_0}+\cdots = \frac{i}{\not{p}-m_0-\Sigma(p)},
\tag{8.5}
$$

exactly the Dyson equation of the random-medium problem in the Bridge section. Here $m_0$ is the mass parameter in the Lagrangian. The physical mass $m$ is the position of the pole, $m - m_0 - \Sigma(\not{p}=m) = 0$, so at one loop $\delta m = m - m_0 = \Sigma_2(\not{p}=m) = (3\alpha/4\pi)\,m\,(2/\varepsilon + \text{finite})$, or $(3\alpha/4\pi)\,m\ln(\Lambda^2/m^2)$ with a cutoff. The residue at the pole is $Z_2 = [1-d\Sigma/d\not{p}\vert_{\not{p}=m}]^{-1}$, which enters every external line through LSZ (Module 20).

The mass shift is proportional to $m$ and only logarithmically divergent, because at $m=0$ chiral symmetry forbids generating a mass; the classical self-energy of a charged sphere of radius $a$ diverges linearly, as $\alpha/a$. $\Sigma(p)$ has an imaginary part for $p^2 > (m+\mu)^2$, where the dressed state could decay to an electron and a photon; the electron pole sits at the edge of this cut.

## 9. Vacuum polarisation and the running coupling

### 9.1 The polarisation tensor

The photon self-energy $i\Pi^{\mu\nu}(q)$ is the electron loop with two photon legs. The Ward identity $q_\mu\Pi^{\mu\nu}=0$ forces

$$
\Pi^{\mu\nu}(q) = (q^2\eta^{\mu\nu}-q^\mu q^\nu)\,\Pi(q^2),
\tag{9.1}
$$

with $\Pi(q^2)$ dimensionless. Summing insertions as in (8.5), and dropping $q^\mu q^\nu$ terms that vanish against conserved currents, the full photon propagator is

$$
\frac{-i\eta_{\mu\nu}}{q^2\left[1-\Pi(q^2)\right]} .
\tag{9.2}
$$

The pole stays at $q^2=0$ (the photon stays massless), with residue $Z_3 = 1/(1-\Pi(0))$. Photon exchange always carries $e_0^2/(1-\Pi(q^2))$, so the charge measured at long distance is $e^2 = Z_3e_0^2$, $e_0$ being the Lagrangian parameter.

### 9.2 The one-loop result

The loop gives, with the Feynman parameter $x$, $\Pi_2(q^2) = -(2\alpha/\pi)\int_0^1dx\,x(1-x)\,[2/\varepsilon-\gamma_E+\ln(4\pi\tilde\mu^2/\Delta)]$ and $\Delta = m^2-x(1-x)q^2$. The divergence is a constant; it disappears from the renormalised function $\hat\Pi_2(q^2) = \Pi_2(q^2)-\Pi_2(0)$:

$$
\hat\Pi_2(q^2) = -\frac{2\alpha}{\pi}\int_0^1dx\,x(1-x)\ln\frac{m^2}{m^2-x(1-x)q^2},
\tag{9.3}
$$

and to this order the effective coupling at momentum transfer $q$ is

$$
\alpha_{\text{eff}}(q^2) = \frac{\alpha}{1-\hat\Pi_2(q^2)},\qquad \alpha = \alpha_{\text{eff}}(0) = 1/137.035\,999\,177(21)\ \ (\text{CODATA 2022}).
\tag{9.4}
$$

Two limits matter. For $\lvert q^2\rvert\ll m^2$, expanding the logarithm,

$$
\hat\Pi_2(q^2) \simeq -\frac{\alpha}{15\pi}\,\frac{q^2}{m^2},
\tag{9.5}
$$

and for spacelike $q^2=-Q^2$ with $Q^2\gg m^2$, using $\int_0^1 x(1-x)\ln[x(1-x)]\,dx = -5/18$,

$$
\hat\Pi_2(-Q^2) \simeq \frac{\alpha}{3\pi}\left[\ln\frac{Q^2}{m^2}-\frac53\right].
\tag{9.6}
$$

The coupling grows logarithmically with $Q$: at short distance one sees more of the bare charge. At the $Z$ mass the three leptons give $\Delta\alpha_{\text{lep}} = 0.03142$ at one loop (script 03; 0.03150 with higher loops). Quarks give $\Delta\alpha_{\text{had}}\approx0.0277$, obtained from $e^+e^-\to$ hadrons data via (9.7). Together $1/\alpha(M_Z^2)\approx 128.9$, 6 per cent stronger than the coupling that governs atoms.

**Dispersion relation.** For timelike $q^2 > 4m^2$ the argument of the logarithm in (9.3) goes negative over part of the $x$ range, and with the $+i\epsilon$ prescription $\hat\Pi_2$ acquires the imaginary part

$$
\mathrm{Im}\,\hat\Pi_2(q^2) = -\frac{\alpha}{3}\sqrt{1-\frac{4m^2}{q^2}}\left(1+\frac{2m^2}{q^2}\right)\theta(q^2-4m^2),
\qquad
\hat\Pi_2(q^2) = \frac{q^2}{\pi}\int_{4m^2}^\infty\frac{d\sigma'}{\sigma'}\,\frac{\mathrm{Im}\,\hat\Pi_2(\sigma')}{\sigma'-q^2-i\epsilon},
\tag{9.7}
$$

($\theta$: step function; $\sigma'$: integration variable, mass dimension 2). The imaginary part is the rate of real pair creation (optical theorem); the once-subtracted Kramers–Kronig relation reconstructs the real part from it.

### 9.3 The Uehling potential

For a static source, $q^0=0$ and $q^2=-\lvert\mathbf{q}\rvert^2$. The potential energy of a charge $-e$ near a nucleus $Ze$ is the Fourier transform of $-4\pi Z\alpha/[\lvert\mathbf{q}\rvert^2(1-\hat\Pi_2)]\simeq -(4\pi Z\alpha/\lvert\mathbf{q}\rvert^2)(1+\hat\Pi_2)$. Insert the dispersion relation (9.7): the correction becomes a superposition of terms $1/(\sigma'+\lvert\mathbf{q}\rvert^2)$, each the Fourier transform of a Yukawa potential $e^{-\sqrt{\sigma'}r}/4\pi r$. Substituting $\sigma' = 4m^2u^2$,

$$
V(r) = -\frac{Z\alpha}{r}\left[1+\frac{2\alpha}{3\pi}K(2mr)\right],
\qquad
K(x) = \int_1^\infty du\,e^{-xu}\left(1+\frac{1}{2u^2}\right)\frac{\sqrt{u^2-1}}{u^2},
\tag{9.8}
$$

the Uehling potential (1935), with $r$ the distance (mass dimension $-1$) and $m$ the electron mass: a sum of Yukawa potentials of range $1/2mu\leq 1/2m = 193$ fm weighted by the pair spectral density. Its limits are

$$
K(2mr)\simeq \ln\frac{1}{mr}-\gamma_E-\frac56\quad (mr\ll1),
\qquad
K(2mr)\simeq\frac{3\sqrt\pi}{8}\,\frac{e^{-2mr}}{(mr)^{3/2}}\quad (mr\gg1).
\tag{9.9}
$$

Inside $1/m = 386$ fm the potential exceeds Coulomb by a logarithmically growing amount, the running coupling (9.6) in position space; outside, screening is complete.

For an atomic electron, whose orbit is $137$ times larger than $1/m$, the correction acts as a contact interaction. Integrating the $q^2$ term of (9.5) gives $\delta V = -(4Z\alpha^2/15m^2)\,\delta^3(\mathbf{x})$, and with $\lvert\psi_{nS}(0)\rvert^2 = (Z\alpha m_r)^3/\pi n^3$,

$$
\Delta E_{nS}^{\text{VP}} = -\frac{4\alpha(Z\alpha)^4}{15\pi n^3}\,\frac{m_r^3}{m^2},
\tag{9.10}
$$

($m_r$: reduced mass of the atom) while $l>0$ levels, which vanish at the origin, are hardly shifted. For hydrogen 2S, (9.10) gives $-27.08$ MHz; the exact expectation value of (9.8) is $-26.85$ MHz, the difference being the next order in $Z\alpha$. In muonic hydrogen the Bohr radius ($0.74/m_e$) is comparable to the range of the potential, the contact approximation fails badly, and the full integral gives $E(2P)-E(2S) = 205.0$ meV, the largest term in the muonic Lamb shift (script 03).

## 10. The vertex and the anomalous magnetic moment

### 10.1 Form factors

Between on-shell spinors, Lorentz invariance, parity and current conservation allow only two structures in the electron–photon vertex:

$$
\bar u(p')\Gamma^\mu u(p) = \bar u(p')\left[\gamma^\mu F_1(q^2) + \frac{i\sigma^{\mu\nu}q_\nu}{2m}F_2(q^2)\right]u(p),
\qquad q = p'-p,\quad \sigma^{\mu\nu} = \tfrac{i}{2}[\gamma^\mu,\gamma^\nu],
\tag{10.1}
$$

with $F_1$, $F_2$ the Dirac and Pauli form factors (dimensionless). At tree level $F_1=1$, $F_2=0$, and $F_1(0)=1$ to all orders because it measures the charge. The Gordon identity, valid between on-shell spinors,

$$
\bar u(p')\gamma^\mu u(p) = \bar u(p')\left[\frac{(p'+p)^\mu}{2m}+\frac{i\sigma^{\mu\nu}q_\nu}{2m}\right]u(p),
\tag{10.2}
$$

splits the current into convective and spin parts. In a static magnetic field the $\sigma^{ij}$ term gives, non-relativistically, $-\boldsymbol{\mu}\cdot\mathbf{B}$ with $\boldsymbol\mu = g\,(e/2m)\,\mathbf{S}$ and

$$
g = 2\left[F_1(0)+F_2(0)\right] = 2+2F_2(0),\qquad a \equiv \frac{g-2}{2} = F_2(0).
\tag{10.3}
$$

The Dirac equation's $g=2$ (Module 18) is the tree-level statement; $a$ is the anomalous magnetic moment.

### 10.2 Schwinger's calculation

The one-loop vertex has the photon stretched across the vertex: $\bar u(p')\delta\Gamma^\mu u(p) = 2ie^2\int\frac{d^4k}{(2\pi)^4}\,\frac{\bar u(p')[\not{k}\gamma^\mu\not{k}'+m^2\gamma^\mu-2m(k+k')^\mu]u(p)}{[(k-p)^2+i\epsilon][k'^2-m^2+i\epsilon][k^2-m^2+i\epsilon]}$, with $k'=k+q$, where the numerator has been simplified with (3.5). Introduce Feynman parameters $x,y,z$ ($x+y+z=1$) and shift $k = \ell - yq + zp$. The denominator becomes $(\ell^2-\Delta_V)^3$ with $\Delta_V = -xyq^2+(1-z)^2m^2$. In the numerator, terms odd in $\ell$ vanish, $\ell^\mu\ell^\nu\to\ell^2\eta^{\mu\nu}/d$, and the $\ell$-independent part, after using the Dirac equation and the Gordon identity, is

$$
\bar u(p')\left\{\gamma^\mu\left[(1-x)(1-y)q^2+(1-4z+z^2)m^2\right] + \frac{i\sigma^{\mu\nu}q_\nu}{2m}\,2m^2z(1-z) + q^\mu\,m(z-2)(x-y)\right\}u(p).
\tag{10.4}
$$

The $q^\mu$ term is odd under $x\leftrightarrow y$ while $\Delta_V$ is even, so it integrates to zero, as current conservation requires. Script 01 checks (10.4) numerically with explicit spinors. The $\sigma^{\mu\nu}$ coefficient is finite (the divergent $\ell^2$ term multiplies only $\gamma^\mu$), and doing the $\ell$ integral with $\int d^4\ell/(2\pi)^4\,(\ell^2-\Delta)^{-3} = -i/(32\pi^2\Delta)$,

$$
F_2(q^2) = \frac{\alpha}{2\pi}\int_0^1dx\,dy\,dz\,\delta(x+y+z-1)\,\frac{2m^2z(1-z)}{\Delta_V},
\qquad
F_2(0) = \frac{\alpha}{2\pi}\int_0^1dz\int_0^{1-z}dy\,\frac{2z(1-z)}{(1-z)^2} = \frac{\alpha}{2\pi}.
\tag{10.5}
$$

This is Schwinger's result (1948): $a_e = \alpha/2\pi = 0.001\,161\,41$, within 0.15 per cent of experiment, and the same for the muon and tau; lepton-mass dependence starts at two loops.

## 11. Infrared divergences and soft photons

$F_1(q^2)$ at one loop needs both an ultraviolet counterterm (section 12) and an infrared regulator: the integrand behaves as $d^4k/k^4$ near $k=0$, and the photon mass $\mu$ is needed. At large spacelike momentum transfer the result is the Sudakov double logarithm,

$$
F_1(q^2) \simeq 1-\frac{\alpha}{2\pi}\ln\frac{-q^2}{m^2}\,\ln\frac{-q^2}{\mu^2}\qquad(-q^2\gg m^2).
\tag{11.1}
$$

The elastic probability depends on the unphysical $\mu$ and vanishes as $\mu\to0$. But no detector can distinguish elastic scattering from scattering with photons softer than its resolution $E_\ell$. A soft photon $k$ emitted from external legs multiplies the amplitude by the eikonal factor $e\,(p'\cdot\epsilon^*/p'\cdot k - p\cdot\epsilon^*/p\cdot k)$, the Fourier transform of the classical current of a charge whose velocity jumps from $\mathbf{v}$ to $\mathbf{v}'$. Squaring and integrating over phase space,

$$
d\sigma(p\to p'+\gamma) = d\sigma(p\to p')\,\frac{\alpha}{\pi}\int_\mu^{E_\ell}\frac{dk}{k}\,\mathcal{I}(\mathbf{v},\mathbf{v}'),
\qquad
\mathcal{I}\to 2\ln\frac{-q^2}{m^2}\ \ (-q^2\gg m^2),
\tag{11.2}
$$

($\mathcal{I}$: angular integral of the squared eikonal factor, dimensionless; $E_\ell$: detector energy threshold). The $1/k$ spectrum is the classical flat energy spectrum of a sudden acceleration (Jackson, chapter 15): infinitely many photons, finite energy. Adding (11.2) to the square of (11.1), the $\ln\mu$ terms cancel:

$$
d\sigma_{\text{measured}} = d\sigma_0\left[1-\frac{\alpha}{\pi}\ln\frac{-q^2}{m^2}\ln\frac{-q^2}{E_\ell^2}+\cdots\right].
\tag{11.3}
$$

This is the Bloch–Nordsieck theorem: rates inclusive over unresolved soft photons are finite order by order (the double logarithms exponentiate at all orders). They are large: for $-q^2 = (34\ \text{GeV})^2$ and $E_\ell = 1$ GeV the correction is about $-0.36$. As $m\to0$ collinear divergences appear too, the QED version of the jet physics of Module 23.

## 12. One-loop renormalisation of QED

Rewrite (1.2) in terms of renormalised fields $\psi = Z_2^{-1/2}\psi_0$, $A = Z_3^{-1/2}A_0$ and the physical charge and mass, and move the differences into counterterms:

$$
\mathcal{L} = \bar\psi(i\not\partial-m)\psi - \tfrac14F^2 - eQ\bar\psi\gamma^\mu\psi A_\mu
+ \bar\psi(i\delta_2\not\partial-\delta_m)\psi - \tfrac14\delta_3F^2 - eQ\,\delta_1\bar\psi\gamma^\mu\psi A_\mu ,
\tag{12.1}
$$

with $\delta_2 = Z_2-1$, $\delta_3 = Z_3-1$, $\delta_1 = Z_1-1$, $Z_1 = Z_2Z_3^{1/2}e_0/e$, and $\delta_m = Z_2m_0-m$. Four on-shell conditions fix them: the electron pole at the physical mass with residue one, photon residue one at $q^2=0$, and vertex $e\gamma^\mu$ at $q=0$ (the Thomson-limit charge). At one loop, in Feynman gauge,

$$
\delta_2 = \delta_1 = -\frac{\alpha}{4\pi}\left[\frac{2}{\varepsilon}+\text{finite}\right],
\qquad
\delta_3 = -\frac{\alpha}{3\pi}\left[\frac{2}{\varepsilon}+\text{finite}\right].
\tag{12.2}
$$

$\delta_1=\delta_2$ is the Ward identity (6.2), true to all orders, so $e_0 = Z_3^{-1/2}e$. Every one-loop amplitude computed with (12.1) is finite; (9.3), (10.5) and the renormalised $F_1$ are predictions. The scale dependence (9.6) can be written as a renormalisation-group equation:

$$
\frac{d\alpha(Q)}{d\ln Q} = \frac{2\alpha^2}{3\pi}\sum_f Q_f^2N_c^f ,
\tag{12.3}
$$

summed over fermions lighter than $Q$ ($Q_f$: charge in units of $e$; $N_c^f$: colours, 3 for quarks). For one lepton, $\alpha(Q) = \alpha/[1-(2\alpha/3\pi)\ln(Q/m)]$ blows up at $Q = m\exp(3\pi/2\alpha)\sim10^{280}$ MeV (the Landau pole), a sign that QED is an effective theory (Module 22).

## 13. The Lamb shift

The Dirac equation makes $2S_{1/2}$ and $2P_{1/2}$ of hydrogen degenerate (Module 06); Lamb and Retherford (1947) found $2S_{1/2}$ higher by about 1 GHz. In Bethe's non-relativistic estimate the bound electron emits and reabsorbs transverse photons; second-order perturbation theory in the dipole coupling diverges linearly, but subtracting the same expression for a free electron (a mass renormalisation) leaves a logarithm, which Bethe cut off at $k\sim m$:

$$
\Delta E_n = \frac{2\alpha}{3\pi m^2}\sum_k\lvert\langle k\vert\mathbf{p}\vert n\rangle\rvert^2(E_k-E_n)\ln\frac{m}{\lvert E_k-E_n\rvert}
= \frac{4\alpha(Z\alpha)^4m}{3\pi n^3}\,\ln\frac{m}{k_0(n)}\,\delta_{l0},
\tag{13.1}
$$

where $\lvert k\rangle$ are hydrogen eigenstates (bound and continuum) and $k_0(n)$ is a weighted mean excitation energy, defined by the second equality. The sum rule $\sum_k\lvert\mathbf{p}_{kn}\rvert^2(E_k-E_n) = \tfrac12\langle n\vert\nabla^2V\vert n\rangle = 2\pi Z\alpha\lvert\psi_n(0)\rvert^2$ explains why only S states shift: the electron's position jitters through virtual-photon emission, which matters only where $\nabla^2V\neq0$, at the nucleus. Bethe's estimate was 1040 MHz.

The full relativistic result at order $\alpha(Z\alpha)^4$ and the next order are

$$
\Delta E_{nl} = \frac{\alpha(Z\alpha)^4}{\pi n^3}\frac{m_r^3}{m^2}\left[A_{41}\ln(Z\alpha)^{-2}+A_{40}+Z\alpha\,A_{50}+\cdots\right],
\tag{13.2}
$$

$$
A_{41} = \tfrac43\delta_{l0},\qquad
A_{40} = -\tfrac43\ln k_0(n,l) + \left(\tfrac{10}{9}-\tfrac{4}{15}\right)\delta_{l0} - \frac{1-\delta_{l0}}{2\kappa(2l+1)},
\tag{13.3}
$$

$$
A_{50} = \left[4\pi\left(\tfrac{139}{128}-\tfrac12\ln2\right)+\tfrac{5\pi}{48}\right]\delta_{l0},
\tag{13.4}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\ln k_0(n,l)$ | Bethe logarithm, $k_0$ in units of the Rydberg energy; $\ln k_0(2,0) = 2.811\,770$, $\ln k_0(2,1) = -0.030\,017$ | dimensionless |
| $\kappa$ | Dirac quantum number, $\kappa = (l-j)(2j+1)$; $+1$ for $P_{1/2}$, $-2$ for $P_{3/2}$ | dimensionless |
| $A_{ij}$ | coefficient of $\alpha(Z\alpha)^i\ln^j(Z\alpha)^{-2}$ | dimensionless |

In $A_{40}$, $10/9$ completes Bethe's calculation relativistically, with the anomalous moment (Kroll and Lamb; French and Weisskopf, 1949), $-4/15$ is vacuum polarisation (9.10), and the $l>0$ term is the anomalous moment acting on the fine structure; in $A_{50}$, $5\pi/48$ is vacuum polarisation (Eides, Grotch and Shelyuto 2001 tabulate all known coefficients). For $n=2$ the unit $\alpha^5m_r^3/(8\pi m^2)$ is 101.57 MHz, and

| Contribution to $E(2S_{1/2})-E(2P_{1/2})$ | MHz |
|---|---|
| $A_{41}$ term, $\tfrac43\ln\alpha^{-2}$ | 1332.6 |
| Bethe logarithms, $\tfrac43[\ln k_0(2,1)-\ln k_0(2,0)]$ | $-384.8$ |
| constants $\tfrac{10}{9}-\tfrac{4}{15}+\tfrac16$ | 102.7 |
| order $\alpha(Z\alpha)^4$ total | 1050.5 |
| order $\alpha(Z\alpha)^5$ | 7.1 |
| sum | 1057.6 |
| measured | 1057.8 |

The remaining 0.2 MHz is higher-order QED, recoil and the proton's finite size ($0.1955\,r_p^2$ MHz/fm$^2$ for 2S, 0.14 MHz). At the kHz level of modern theory the finite-size term dominates the uncertainty, which is how hydrogen spectroscopy measures $r_p$ (section 14.3).

## 14. Precision tests

### 14.1 The electron anomaly and $\alpha$

The QED series for $a_e$ is

$$
a_e = \sum_{n\ge1}C_{2n}\left(\frac{\alpha}{\pi}\right)^n + a_e(\mu,\tau) + a_e(\text{hadronic}) + a_e(\text{weak}),
\tag{14.1}
$$

where the mass-independent coefficients $C_{2n}$ (dimensionless) come from diagrams with only electrons and photons. $C_2 = \tfrac12$ (Schwinger), and

$$
C_4 = \frac{197}{144}+\frac{\pi^2}{12}-\frac{\pi^2}{2}\ln2+\frac34\zeta(3) = -0.328\,478\,965\,579\ldots
\tag{14.2}
$$

(Petermann; Sommerfield, 1957). $C_6 = 1.181\,241\,456\ldots$ is analytic (Laporta and Remiddi 1996), $C_8 = -1.912\,245\,76\ldots$ semi-analytic (Laporta 2017), $C_{10}$ numerical. The other terms in (14.1) total about $4\times10^{-12}$, and script 03 shows the series through $C_8$ agrees with experiment to $5\times10^{-12}$.

Fan, Myers, Sukra and Gabrielse (2023) compared the cyclotron and spin-flip frequencies of one electron in a Penning trap: $a_e = 0.001\,159\,652\,180\,59(13)$, 0.11 ppb. Since $da_e/d\alpha^{-1}\approx -8.45\times10^{-6}$, this gives $\alpha^{-1} = 137.035\,999\,166(15)$. Independently, atom interferometry measures the recoil $\hbar k/m_{\text{atom}}$ of an atom absorbing a photon, hence $h/m_{\text{atom}}$ and, through known mass ratios, $\alpha^2 = 2R_\infty h/(m_ec)$: $\alpha^{-1} = 137.035\,999\,046(27)$ with caesium (Parker et al. 2018) and $137.035\,999\,206(11)$ with rubidium (Morel et al. 2020). These disagree by 5.5 standard deviations; as of 2026 the electron $g-2$ test of QED is limited by this discrepancy (Problem 9).

### 14.2 The muon anomaly

For the muon, loops of heavier particles are enhanced by $(m_\mu/m_e)^2\approx4.3\times10^4$. QED provides 99.994 per cent of $a_\mu$, but the uncertainty is dominated by hadronic vacuum polarisation (HVP), the quark-loop analogue of section 9.

- **Experiment.** Fermilab E989 published its final result in 2025: $a_\mu = 116\,592\,070.5(14.8)\times10^{-11}$ (127 ppb), Phys. Rev. Lett. 135, 101802. Combined with Brookhaven E821, $a_\mu^{\text{exp}} = 116\,592\,071.5(14.5)\times10^{-11}$.
- **Theory.** The Muon $g-2$ Theory Initiative's 2025 White Paper (Physics Reports 1143, 2025; arXiv:2505.21476) gives $a_\mu^{\text{SM}} = 116\,592\,033(62)\times10^{-11}$. It uses lattice-QCD calculations of leading-order HVP, $7132(61)\times10^{-11}$, because the data-driven dispersive evaluations from $e^+e^-\to\pi^+\pi^-$ (the method of (9.7)) have become mutually inconsistent since the CMD-3 measurement of 2023.
- **Status.** $a_\mu^{\text{exp}}-a_\mu^{\text{SM}} = 38(63)\times10^{-11}$, 0.6 standard deviations. The 4–5$\sigma$ "anomaly" of 2021–2023 against the 2020 White Paper disappeared because the theory changed, not the experiment. Theory is now four times less precise than experiment; the open problem is the inconsistency of $e^+e^-$ data.

### 14.3 Hydrogen, muonic hydrogen and the proton radius

Hydrogen intervals (1S–2S is measured to $10^{-15}$) determine $R_\infty$ and $r_p$ through the theory of section 13. In muonic hydrogen the Bohr radius is 186 times smaller and $r_p$ is a 2 per cent effect on the Lamb shift (Worked example 3). Pohl et al. (2010) and Antognini et al. (2013) found $r_p = 0.84087(39)$ fm, 7 standard deviations below the then-accepted 0.8775(51) fm: the "proton radius puzzle". Later hydrogen measurements (Beyer et al. 2017: 0.8335(95) fm; Bezginov et al. 2019: 0.833(10) fm) and electron scattering (PRad, Xiong et al. 2019: 0.831(14) fm) mostly agree with the small value; one 1S–3S measurement (Fleurbaey et al. 2018) does not. CODATA 2022 recommends $r_p = 0.84075(64)$ fm. Most regard the puzzle as experimental, though the scatter among hydrogen measurements is not fully understood.

### 14.4 Positronium

Positronium ($e^+e^-$) tests bound-state QED without nuclear structure, with maximal recoil and an annihilation channel. At leading order the ground-state hyperfine interval is $\tfrac{7}{12}\alpha^4m_e = 204.39$ GHz (the 7 is 4 from the magnetic interaction plus 3 from virtual annihilation into one photon), and the order-$\alpha$ correction $-\frac{\alpha}{\pi}(\frac{32}{21}+\frac67\ln2)$ brings it to 203.38 GHz. Measurements give 203.39 GHz at the ppm level; a 2014 measurement agrees with the full theory (which includes $O(\alpha^2)$ and $O(\alpha^3\ln\alpha)$ terms) to about one standard deviation and differs from the experiments of the 1970s–80s by 2.6 standard deviations. The para- and ortho-positronium decay rates, $\Gamma(p\text{-Ps}\to2\gamma) = \alpha^5m_e/2 = 8.03\ \text{ns}^{-1}$ and $\Gamma(o\text{-Ps}\to3\gamma) = 2(\pi^2-9)\alpha^6m_e/9\pi = 7.21\ \mu\text{s}^{-1}$ at leading order, agree with experiment once the $O(\alpha)$ corrections (2.4 per cent for o-Ps) are included. In the $n=2$ fine structure a 2020 measurement of the $2^3S_1\to2^3P_0$ interval disagreed with theory by 4.5 standard deviations (Gurung et al.); later measurements of a neighbouring interval agree with theory, and the status of the 2020 result should be checked in the current literature.

## 15. Gamma rays in rock: the physics of density and lithology logging

The attenuation of a narrow gamma-ray beam in a material of density $\rho$ is $I = I_0e^{-\mu x}$ with

$$
\frac{\mu}{\rho} = \frac{N_A}{M}\sum_j n_j\left[\sigma_{\text{pe}}(Z_j) + Z_j\,\sigma_{\text{KN}} + \sigma_{\text{pair}}(Z_j)\right],
\tag{15.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\mu$ | linear attenuation coefficient | cm$^{-1}$ |
| $M$ | molar mass of the formula unit | g mol$^{-1}$ |
| $n_j$, $Z_j$ | number of atoms of element $j$ per formula unit, and their atomic number | dimensionless |
| $\sigma_{\text{pe}}$, $\sigma_{\text{pair}}$ | photoelectric and pair cross sections per atom | cm$^2$ |

Photoabsorption goes roughly as $Z^{4.6}E^{-3.15}$ (the empirical fit used in log analysis), Compton as $Z$ (the number of electrons) times $\sigma_{\text{KN}}$, and pair production as $Z(Z+1)$ above 1.022 MeV. The crossovers are at 44 keV and 17 MeV in quartz, 63 keV and 15 MeV in calcite, 246 keV and 8 MeV in barite (script 02). The Compton window between them contains the logging sources Cs-137 (662 keV) and Co-60 (1.17, 1.33 MeV) and the natural K, U and Th lines.

**Density.** In the Compton window (15.1) reduces to $\mu = \rho\,(N_A Z/M)\,\sigma_{\text{KN}}$: the tool measures electrons per unit volume. Logging convention defines the electron-density index

$$
\rho_e = \rho\,\frac{2\sum_jn_jZ_j}{M},
\qquad
\rho_{\text{log}} = 1.0704\,\rho_e - 0.1883\ \text{g cm}^{-3},
\tag{15.2}
$$

so that $\rho_e = \rho$ when $2Z/A=1$; the calibration makes $\rho_{\text{log}}$ exact for water-filled limestone. Most rock-forming minerals have $2Z/A\approx0.999$, so the tool reads true density; hydrogen ($2Z/A=1.98$) and chlorine- or heavy-element-rich minerals do not (Worked example 2). The tool's Cs-137 source and two detectors, a few tens of centimetres apart against the borehole wall, count photons Compton-scattered in the formation; the count rate falls roughly exponentially with $\rho_e$, and the near detector corrects for mudcake.

**Lithology.** Photons that have scattered several times reach 40–100 keV, where photoabsorption competes. The ratio of counts in a low-energy window to a Compton window measures the photoelectric index

$$
P_e = \frac{\sum_jn_jZ_j\,(Z_j/10)^{3.6}}{\sum_jn_jZ_j}\ \ \text{barn/electron},
\tag{15.3}
$$

an electron-weighted average of $Z^{3.6}$ (from the $Z^{4.6}$ per-atom scaling). Quartz has $P_e=1.81$, dolomite 3.14, calcite 5.08 and barite 267, so $P_e$ separates sandstone, dolomite and limestone and flags barite mud (Bertozzi, Ellis and Wahl 1981).

## 16. Muon energy loss and muography

Cosmic-ray muons arrive at sea level at about 70 m$^{-2}$ s$^{-1}$ sr$^{-1}$ vertically above 1 GeV, mean energy about 4 GeV, spectrum steepening from $E^{-2.7}$ to $E^{-3.7}$. Muography infers the column density $X = \int\rho\,dl$ along each line of sight from their transmission.

A muon loses energy by ionisation according to the Bethe formula,

$$
-\frac{dE}{dX}\bigg\vert_{\text{ion}} = K\frac{Z}{A}\frac{1}{\beta^2}\left[\frac12\ln\frac{2m_e\beta^2\gamma^2W_{\max}}{I^2}-\beta^2-\frac{\delta(\beta\gamma)}{2}\right],
\tag{16.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $K = 4\pi N_Ar_e^2m_e$ | 0.307075 | MeV cm$^2$ mol$^{-1}$ |
| $W_{\max}$ | largest energy transfer to an electron in one collision | MeV |
| $I$ | mean excitation energy (136.4 eV for standard rock) | eV |
| $\delta$ | density-effect correction | dimensionless |
| $\gamma$ | Lorentz factor of the muon | dimensionless |

(16.1) is the Born approximation for scattering off atomic electrons; the logarithm is again the range of momentum transfers. It has a minimum of about 1.7 MeV cm$^2$ g$^{-1}$ at $\beta\gamma\approx3.5$ and rises slowly. Above a few hundred GeV, bremsstrahlung (suppressed by $(m_e/m_\mu)^2$), direct pair production and photonuclear interactions take over, all proportional to $E$:

$$
-\frac{dE}{dX} = a(E) + b(E)\,E,
\tag{16.2}
$$

with $a\approx 2$–$2.6$ MeV cm$^2$ g$^{-1}$ from (16.1) and $b\approx4\times10^{-6}$ cm$^2$ g$^{-1}$ in standard rock above 1 TeV (Groom, Mokhov and Striganov 2001). They are equal at the muon critical energy, about 0.7 TeV in rock, compared with 50 MeV for electrons. With $a$ and $b$ constant, integrating (16.2) gives the range and the minimum energy needed to cross a column density $X$:

$$
R(E) = \frac1b\ln\left(1+\frac{bE}{a}\right),
\tag{16.3}
$$

$$
E_{\min}(X) = \frac{a}{b}\left(e^{bX}-1\right).
\tag{16.4}
$$

For $bX\ll1$, $E_{\min}\approx aX$, about 6 GeV per 10 m of rock; for a kilometre, $bX\approx1$ and $E_{\min}\approx1$ TeV. The transmitted flux is the surface spectrum integrated above $E_{\min}(X)$, and because that spectrum is steep a fractional change in $X$ changes the flux 3 to 5 times as much (script 04). Multiple scattering, rms angle $\theta_0\approx(13.6\ \text{MeV}/p)\sqrt{x/X_0}$, blurs the image and ties muography back to $X_0$.

## Worked examples

### Worked example 1: muon pairs at PETRA

*JADE measured $e^+e^-\to\mu^+\mu^-$ at $\sqrt{s}=34.4$ GeV. Predict the total cross section and angular distribution, and test them against the data.*

From (4.5), $\sigma = 86.85\ \text{nb GeV}^2/(34.4\ \text{GeV})^2 = 0.0734$ nb (the muon-mass correction is $\sim10^{-7}$). The QED angular distribution is $s\,d\sigma/d\Omega = (\alpha^2/4)(\hbar c)^2(1+\cos^2\theta) = 5.18\,(1+\cos^2\theta)$ nb GeV$^2$. Fitting the twelve JADE bins (script 01; data as tabulated by Wilson 2024) with a free normalisation $R$ and asymmetry gives $R = 0.980\pm0.019$ and $A_{FB} = -0.107\pm0.020$. The normalisation confirms (4.5) at 2 per cent, but the asymmetry is five standard deviations from zero: QED alone gives $\chi^2 = 38$ for 12 bins. With (4.7), $A_{FB}=-0.087$ and $\chi^2 = 9.3$: $\gamma$–$Z$ interference, seen 50 GeV below the $Z$ pole.

### Worked example 2: the density log in sandstone and salt

*A density tool with a Cs-137 source logs (a) a water-filled quartz sandstone of 20 per cent porosity and (b) a halite bed. What does it read, and how far into the rock does it see?*

(a) Quartz: $\mathrm{SiO_2}$, $Z=30$ electrons per formula unit, $M=60.08$ g mol$^{-1}$, $2Z/M = 0.9986$, grain density 2.654 g cm$^{-3}$, so $\rho_e = 2.650$. Water: $2Z/M = 10\times2/18.015 = 1.1102$, $\rho_e=1.110$. The bulk density is $0.8\times2.654+0.2\times1.000 = 2.323$ g cm$^{-3}$; the bulk electron-density index is $0.8\times2.650+0.2\times1.110 = 2.342$; (15.2) gives $\rho_{\text{log}} = 2.319$ g cm$^{-3}$, 0.004 below the truth, a porosity error of 0.2 per cent. With $\sigma_{\text{KN}}(662\ \text{keV}) = 0.2562$ b per electron, $\mu = 0.1807$ cm$^{-1}$ and the mean free path is 5.5 cm.

(b) Halite: NaCl, $Z = 28$, $M = 58.44$, $2Z/M = 0.9582$, $\rho = 2.165$ g cm$^{-3}$, $\rho_e = 2.075$, $\rho_{\text{log}} = 2.032$ g cm$^{-3}$: 0.133 g cm$^{-3}$ low, because chlorine and sodium have fewer electrons per nucleon than oxygen and silicon. Its $P_e$ of 4.65 is close to calcite's 5.08; density separates them.

### Worked example 3: the proton radius in muonic hydrogen

*Why does a muonic-hydrogen Lamb shift measured to 2 µeV determine $r_p$ to 0.05 per cent, and what part of the theory matters most?*

The finite-size shift of an S level is $\Delta E = \tfrac23(Z\alpha)^4m_r^3r_p^2/n^3$ (Module 07: first-order perturbation theory with a smeared charge). With $m_r = 94.97$ MeV and $n=2$, this is $5.20$ meV fm$^{-2}\times r_p^2$ (script 03; the full value, with small relativistic corrections, is 5.23). The difference between $r_p = 0.8775$ and $0.8409$ fm is therefore 0.33 meV, about 150 times the experimental uncertainty. The largest QED term is vacuum polarisation: (9.8) integrated over the exact 2S and 2P wavefunctions gives $E(2P)-E(2S) = 205.0$ meV, which must be known to $10^{-5}$ for the extraction. The contact formula (9.10) would give 720 meV, wrong by a factor 3.5, because the muon orbits at $0.74/m_e$, inside the range of the Uehling potential. The self-energy, dominant in ordinary hydrogen, contributes only about $-0.7$ meV, because it scales with the muon's own mass.

### Worked example 4: muography of a pyramid

*A detector sits below a 100 m limestone path ($\rho = 2.6$ g cm$^{-3}$). Estimate the minimum muon energy, the transmitted flux, the contrast produced by a 10 m void along the line of sight, and the angular blur.*

$X = 2.6\times10^4$ g cm$^{-2}$. Integrating (16.2) with the Bethe $a(E)$ gives $E_{\min} = 61$ GeV (script 04); the constant-$a$ form (16.4) with $a=2.4$ MeV cm$^2$ g$^{-1}$ gives 64 GeV. Integrating Gaisser's vertical spectrum above $E_{\min}$ gives $3.6\times10^4$ muons m$^{-2}$ sr$^{-1}$ day$^{-1}$. A 10 m void reduces $X$ by 10 per cent and raises the flux by 28 per cent. A $5\sigma$ excess needs $N = (5/0.28)^2 = 319$ muons through the void's solid angle; for a $5\times5$ m$^2$ void at 60 m ($6.9\times10^{-3}$ sr) and 1 m$^2$ of detector that is 1.3 days at vertical flux. Inclined lines of sight, efficiencies and systematics stretch real campaigns to months. With $x/X_0 = 980$ the Highland formula gives $\theta_0\approx9$ mrad at 61 GeV/c (an extrapolation beyond its calibrated range), a 0.9 m blur at 100 m: metre-scale voids are resolvable.

## Applications

- **Precision tests.** Penning-trap $a_e$ (Harvard, then Northwestern), storage-ring $a_\mu$ (CERN, Brookhaven E821, Fermilab E989; J-PARC planned), and atom-recoil $\alpha$ (LKB Paris, Berkeley); section 14.
- **Collider luminosity.** Small-angle Bhabha scattering (4.10).
- **Borehole and airborne gamma-ray methods.** Density and $P_e$ tools (section 15), and spectral natural-gamma tools resolving K-40 (1.461 MeV) and the U and Th series (Tl-208, 2.614 MeV) through Compton degradation; airborne gamma spectrometry maps K, U and Th with the same physics.
- **Calorimetry and shielding.** Electromagnetic calorimeters are sized in radiation lengths (about 25 $X_0$ for a 100 GeV shower); shielding uses (15.1).
- **Muography.** Alvarez and colleagues searched Khafre's pyramid for hidden chambers with spark chambers (Science 1970) and found none. ScanPyramids found the "Big Void", at least 30 m long, above the Grand Gallery of Khufu's pyramid with three independent detector technologies (Morishima et al., Nature 2017), and characterised the North Face Corridor (Procureur et al., Nature Communications 2023). Tanaka and colleagues imaged the crater floor of Mt Asama (EPSL 2007); muography now monitors volcanoes such as Sakurajima, Etna and La Soufrière de Guadeloupe and is used in tunnels and mines. Muon *scattering* tomography exploits the $X_0$ dependence of multiple scattering to find high-$Z$ material in cargo.
- **PET.** Detection of the two 511 keV annihilation photons, attenuated in tissue mainly by Compton scattering.

## Computational lab

All scripts run from the repository root in a few seconds and assert their results against analytic values.

**`code/01_traces_and_ee_to_mumu.py`** checks (3.3)–(3.5) in the Dirac and Weyl bases and the spin sums (3.1); computes $\tfrac14\sum\lvert\mathcal{M}\rvert^2$ for $e^+e^-\to\mu^+\mu^-$ by brute force over sixteen spin states against (4.3)–(4.4), the helicity amplitudes (4.6) and the cross section (4.5); fits the JADE data with (4.7); and checks (10.2) and (10.4). Caveat: the source tables label the data $(s/w)\,d\sigma/d\cos\theta$, but their size matches $s\,d\sigma/d\Omega$, which is how they are used.

![e+e- to mu+mu-: angular shape at three energies, JADE data at 34.4 GeV with QED and gamma-Z predictions, total cross section](figures/ee_mumu.png)

Look for: isotropy at threshold; the forward–backward asymmetry in the data; the $Z$ resonance. *Modifications:* add the radiative tail of initial-state radiation using (11.2); add a hadronic channel and compute $R$.

**`code/02_klein_nishina_and_rock_attenuation.py`** verifies (5.3), (5.6) and the Ward identity (6.1) with explicit matrices and polarisation vectors; checks (5.7) and (5.8); computes for seven minerals the electron density, Compton attenuation, density-log reading (15.2) and $P_e$ (15.3); and assembles photoelectric, Compton and pair attenuation, matching the NIST water table to 1.5 per cent from 0.3 to 20 MeV.

![Klein-Nishina angular distribution, total Compton cross section, and Compton kinematics](figures/klein_nishina.png)

![Attenuation regimes in quartz and calcite, and density-log reading against true density for seven minerals](figures/rock_attenuation.png)

Look for: the forward peaking of Compton scattering above $m_e$; the Compton window between about 50 keV and 15 MeV; halite and barite off the diagonal. *Modifications:* add a shale (illite) and a coal; replace the empirical photoelectric fit by NIST photoabsorption data and see where the fit fails; simulate a two-detector tool by single-scattering Monte Carlo.

**`code/03_running_alpha_uehling_lamb.py`** checks (9.3) against (9.5)–(9.6) and computes $\Delta\alpha_{\text{lep}}(M_Z^2)$; checks (9.8) against (9.9); computes vacuum-polarisation shifts in hydrogen and muonic hydrogen against (9.10); evaluates the Lamb shift (13.2)–(13.4); and sums the $a_e$ series (14.1).

![Running of alpha with lepton loops, the Uehling function with its limits, and the muonic hydrogen 2S density against the Uehling correction](figures/running_alpha_uehling.png)

Look for: $1/\alpha$ falling by 4.3 between 1 MeV and 100 GeV from leptons alone; the muonic 2S density sitting inside the range of the Uehling correction. *Modifications:* add the hadronic contribution from a simple $\rho$-resonance model of $\mathrm{Im}\,\Pi$ via (9.7); compute the Uehling shift in muonic helium or in a heavy muonic atom.

**`code/04_radiation_length_and_muography.py`** checks (7.3) against the PDG radiation lengths of nine materials and the normalisation of (7.2), (7.4); computes (16.1) with the Sternheimer density effect against PDG minima for silicon and water; integrates (16.2) against (16.3); and computes $E_{\min}$, flux and exposure for Worked example 4 and a 1 km volcano path.

![Muon energy loss in standard rock, minimum energy versus rock thickness, and transmitted vertical flux](figures/muography.png)

Look for: the crossover of ionisation and radiative loss near 0.6 TeV (0.7 TeV in the PDG tables, which use an energy-dependent $b$); $E_{\min}$ growing exponentially beyond a kilometre. *Modifications:* use an energy-dependent $b(E)$; replace Gaisser's formula by one valid at large zenith angles and redo the volcano case for a horizontal line of sight; propagate a 1 per cent density uncertainty into the inferred opacity.

## Common pitfalls

- **Unpolarised means averaged.** Average initial spins and polarisations ($\tfrac14$ for two fermions, $\tfrac12$ per photon), sum final ones; factors of 2 and 4 are the commonest error.
- **$-\eta_{\mu\nu}$ for an incomplete amplitude.** (3.2) relies on the Ward identity for the full gauge-invariant set of diagrams; applied to one Compton diagram it gives nonsense.
- **"The divergences mean the theory is wrong."** They are absorbed into the measured mass and charge, and every prediction here is finite; QED's incompleteness shows only at the Landau pole.
- **$\alpha$ as a constant at all scales.** $\alpha(M_Z)\approx1/128.9$; using 1/137 in electroweak physics is a 6 per cent error.
- **A density tool measures mass density.** It measures electron density; salt, gypsum, coal and hydrocarbons need corrections.
- **Muon range linear in depth.** Above about 0.7 TeV radiative losses dominate and $E_{\min}$ grows exponentially (16.4); the near-horizontal spectrum relevant for volcanoes also differs from the vertical one.
- **"The muon $g-2$ anomaly."** It was a 4–5$\sigma$ tension with 2020 theory and is $0.6\sigma$ with 2025 theory: date every recent-result statement.

## Summary

| Equation | Meaning |
|---|---|
| $D_\mu = \partial_\mu+ieQA_\mu$ (1.1) | local phase invariance requires the photon |
| $\mathcal{L} = \bar\psi(i\not{D}-m)\psi-\tfrac14F^2$ (1.2) | the QED Lagrangian |
| $\operatorname{Tr}(\not{a}\not{b}\not{c}\not{d}) = 4[(ab)(cd)-(ac)(bd)+(ad)(bc)]$ (3.3) | trace technology |
| $\sigma(e^+e^-\to\mu^+\mu^-) = 4\pi\alpha^2/3s$ (4.5) | point cross section, 86.85 nb GeV$^2$/$s$ |
| Mott (4.9) | Rutherford times the spin factor $1-\beta^2\sin^2(\theta/2)$ |
| $\omega' = \omega/[1+(\omega/m)(1-\cos\theta)]$ (5.5) | Compton kinematics |
| Klein–Nishina (5.6), (5.7) | Compton cross section; Thomson limit $8\pi r_e^2/3$ |
| $k_\mu\mathcal{M}^\mu = 0$ (6.1) | Ward identity: gauge invariance of amplitudes |
| $X_0$ (7.3); $dE/dX = -E/X_0$ | radiation length: e-folding of electron energy |
| $\sigma_{\text{pair}} = \tfrac79 A/(X_0N_A)$ (7.6) | photon conversion length $\tfrac97X_0$ |
| $D = 4-\tfrac32N_e-N_\gamma$ (8.1) | only three divergent amplitudes: renormalisable |
| $\alpha_{\text{eff}} = \alpha/(1-\hat\Pi_2)$ (9.4), (9.6) | running coupling, $\Delta\alpha\propto(\alpha/3\pi)\ln Q^2/m^2$ |
| Uehling (9.8), (9.10) | vacuum polarisation as a sum of Yukawa potentials; $-27$ MHz on H(2S) |
| $a = F_2(0) = \alpha/2\pi$ (10.3), (10.5) | Schwinger's anomalous moment |
| Sudakov and soft emission (11.1)–(11.3) | infrared divergences cancel in inclusive rates |
| $\delta_1=\delta_2$, $e_0 = Z_3^{-1/2}e$ (12.2) | charge renormalised by vacuum polarisation only |
| Lamb shift (13.2)–(13.4) | 1057.6 MHz from two orders, measured 1057.8 |
| $\rho_e = \rho\,2Z/A$, $P_e$ (15.2), (15.3) | what density and lithology logs measure |
| $E_{\min} = (a/b)(e^{bX}-1)$ (16.4) | minimum muon energy to cross column density $X$ |

## Further reading

**Textbooks.**

- M. E. Peskin and D. V. Schroeder, *An Introduction to Quantum Field Theory* (Addison-Wesley, 1995): chapters 5 (tree-level QED), 6 (vertex, $g-2$, infrared), 7 (self-energy, vacuum polarisation, Ward identity), 10 (renormalisation). Same conventions as this module.
- M. D. Schwartz, *Quantum Field Theory and the Standard Model* (Cambridge, 2014): chapters 13 (tree-level QED), 16 (vacuum polarisation), 17 ($g-2$), 18 (mass renormalisation), 19 (renormalised perturbation theory), 20 (infrared divergences).
- V. B. Berestetskii, E. M. Lifshitz and L. P. Pitaevskii, *Quantum Electrodynamics* (2nd ed., Pergamon, 1982): bremsstrahlung, pair production, bound states.
- W. Heitler, *The Quantum Theory of Radiation* (3rd ed., Oxford, 1954).
- D. V. Ellis and J. M. Singer, *Well Logging for Earth Scientists* (2nd ed., Springer, 2007): tool physics for section 15.

**Papers and reviews.**

- O. Klein and Y. Nishina, Z. Phys. 52, 853 (1929). H. Bethe and W. Heitler, Proc. R. Soc. A 146, 83 (1934). E. A. Uehling, Phys. Rev. 48, 55 (1935).
- W. E. Lamb and R. C. Retherford, Phys. Rev. 72, 241 (1947). H. A. Bethe, Phys. Rev. 72, 339 (1947). J. Schwinger, Phys. Rev. 73, 416 (1948).
- Y.-S. Tsai, "Pair production and bremsstrahlung of charged leptons", Rev. Mod. Phys. 46, 815 (1974).
- M. I. Eides, H. Grotch and V. A. Shelyuto, "Theory of light hydrogenic bound states", Phys. Rep. 342, 63 (2001).
- X. Fan, T. G. Myers, B. A. D. Sukra and G. Gabrielse, "Measurement of the electron magnetic moment", Phys. Rev. Lett. 130, 071801 (2023), arXiv:2209.13084.
- R. H. Parker et al., Science 360, 191 (2018); L. Morel et al., Nature 588, 61 (2020): $\alpha$ from atom recoil.
- Muon $g-2$ Collaboration, "Measurement of the positive muon anomalous magnetic moment to 127 ppb", Phys. Rev. Lett. 135, 101802 (2025). R. Aliberti et al., "The anomalous magnetic moment of the muon in the Standard Model: an update", Phys. Rep. 1143, 1 (2025), arXiv:2505.21476.
- R. Pohl et al., Nature 466, 213 (2010); A. Antognini et al., Science 339, 417 (2013): muonic hydrogen.
- J. Bertozzi, D. V. Ellis and J. S. Wahl, "The physical foundation of formation lithology logging with gamma rays", Geophysics 46, 1439 (1981).
- D. E. Groom, N. V. Mokhov and S. I. Striganov, "Muon stopping power and range tables 10 MeV–100 TeV", At. Data Nucl. Data Tables 78, 183 (2001).
- Particle Data Group, S. Navas et al., Phys. Rev. D 110, 030001 (2024): reviews "Passage of particles through matter" and "Cosmic rays".
- K. Morishima et al., Nature 552, 386 (2017); S. Procureur et al., Nat. Commun. 14, 1144 (2023); H. K. M. Tanaka et al., Earth Planet. Sci. Lett. 263, 104 (2007).
- J. S. Wilson, "EFT at JADE: a case study", arXiv:2407.03468 (2024): source of the tabulated JADE data used in script 01.
