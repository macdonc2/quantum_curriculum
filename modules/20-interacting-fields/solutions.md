# Module 20: Solutions

Equation numbers without a prefix refer to the [README](README.md). Natural units throughout. Every number below was computed (Python, with the constants listed at the top of [problems.md](problems.md)).

---

### Problem 1 — Symmetry factors

A symmetry factor counts the permutations of internal lines and vertices, with external points held fixed, that map the diagram to itself.

(a) **Sunset, $S=6$.** The two vertices are distinguished by which external point they attach to, so they cannot be exchanged. The three lines joining them can be permuted in $3!=6$ ways.

(b) **Cactus, $S=4$.** Vertex $v_1$ sits on the external line and is joined to $v_2$ by two lines; $v_2$ carries a self-loop. Exchanging the two $v_1$–$v_2$ lines gives a factor 2, reversing the self-loop at $v_2$ another 2.

(c) **Chain of two tadpoles, $S=4$.** Each vertex carries its own self-loop, each reversible: $2\times2$. The vertices are fixed by the external points.

(d) **One-loop fish, $S=2$.** The two lines of the bubble can be exchanged.

(e) **Two-bubble chain, $S=4$.** Each of the two bubbles contributes a factor 2.

(f) **Watermelon, $S=48$.** The four lines can be permuted in $4!=24$ ways and the two vertices exchanged: $48$. (Check by counting: of the 105 pairings of the eight fields at second order, $4!=24$ join every leg of one vertex to the other, and $24/(2!\,(4!)^2)=1/48$.)

**Check.** In zero dimensions every propagator is 1 and every vertex $-\lambda$, so each order-$\lambda^2$ two-point diagram contributes $(+\lambda^2)/S$. The order-$\lambda^2$ diagrams of $G=\langle\phi^2\rangle$ are exactly (a), (b) and (c): $\tfrac16+\tfrac14+\tfrac14=\tfrac23$, the coefficient in (4.4). $\checkmark$

---

### Problem 2 — Wick's theorem at first order

(a) Three pairings: $\langle0\vert\mathsf T\{\phi_1\phi_2\phi_3\phi_4\}\vert0\rangle=D_{12}D_{34}+D_{13}D_{24}+D_{14}D_{23}$ with $D_{ij}=D_F(x_i-x_j)$; $(4-1)!!=3$ terms.

(b) There are eight fields: four external and four at $z$. Classify by how many external fields contract with the vertex (it must be an even number: 0, 2 or 4).

| Type | Count | Value |
|---|---|---|
| all four external fields attached to $z$ | $4!=24$ | $\frac{24}{4!}(-i\lambda)\int d^4z\,D_{1z}D_{2z}D_{3z}D_{4z}$, $S=1$ |
| two external fields contracted together, two attached to $z$, last two $z$ legs contracted | $6\times(4\cdot3)\times1=72$ | for each of the 6 pairs, e.g. $D_{12}\cdot\frac{-i\lambda}{2}\int d^4z\,D_{3z}D_{zz}D_{z4}$, $S=2$ |
| external fields paired among themselves, vertex closed on itself | $3\times3=9$ | $(D_{12}D_{34}+\dots)\times\frac{-i\lambda}{8}\int d^4z\,D_{zz}^2$, $S=8$ |

$24+72+9=105=7!!$. $\checkmark$

(c) The 9 contain the figure-eight vacuum bubble; they are the first-order term of $(\text{free four-point function})\times e^{\sum V_i}$ and cancel against the denominator. The 72 are disconnected: a free propagator times a propagator with a tadpole. In LSZ they have only two particle poles each, not four, so they describe two particles of which one passes through unscattered and the other has its mass corrected; they contribute nothing to $\mathcal M$. Only the 24 fully connected contractions remain; amputating the four $D_F$ gives $i\mathcal M=-i\lambda$, so $\mathcal M=-\lambda$ (Section 7.1).

---

### Problem 3 — Fermion–antifermion scattering in Yukawa theory

(a) Exchange ($t$-channel): the fermion line runs $p_1\to p_1'$ and the antifermion line $p_2\to p_2'$, joined by a scalar of momentum $q=p_1-p_1'$. Annihilation ($s$-channel): $\psi\bar\psi$ annihilate into a scalar of momentum $p_1+p_2$, which produces the final pair. Contracting the fields with $\lvert p_1,\bar p_2\rangle=a^\dagger_{1}b^\dagger_{2}\lvert0\rangle$ and $\langle p_1',\bar p_2'\rvert=\langle0\vert b_{2'}a_{1'}$ and counting crossings of the contraction lines (an odd number for the exchange term, even for annihilation) gives

$$
i\mathcal M=-(-ig)^2\,\bar u(p_1')u(p_1)\,\frac{i}{t-M^2}\,\bar v(p_2)v(p_2')+(-ig)^2\,\bar v(p_2)u(p_1)\,\frac{i}{s-M^2}\,\bar u(p_1')v(p_2').
$$

The relative sign is what matters.

(b) In the Weyl basis $\gamma^0=\begin{pmatrix}0&1\\1&0\end{pmatrix}$, so at rest $\bar v=v^\dagger\gamma^0=\sqrt m(-\eta^\dagger,\eta^\dagger)$ and $\bar v(p_2)u(p_1)=m(-\eta^\dagger\xi+\eta^\dagger\xi)=0$. The annihilation diagram vanishes at threshold, and in the non-relativistic limit it is suppressed by $\lvert\mathbf p\rvert/m$. (A scalar couples to a fermion pair only in a $P$ wave: compare the $\beta^3$ of (E2.1).)

(c) With $\bar u(p_1')u(p_1)\to2m\,\delta^{s_1s_1'}$, $\bar v(p_2)v(p_2')\to-2m\,\delta^{s_2s_2'}$ and $t\to-\lvert\mathbf q\rvert^2$:

$$
i\mathcal M\to-(-g^2)(2m)(-2m)\frac{i}{-(\lvert\mathbf q\rvert^2+M^2)}=\frac{4im^2g^2}{\lvert\mathbf q\rvert^2+M^2},\qquad \mathcal M=\frac{4m^2g^2}{\lvert\mathbf q\rvert^2+M^2}.
$$

This is the same as (7.2) for two fermions. The minus sign from $\bar vv=-2m$ is cancelled by the minus sign from fermion ordering. By $\mathcal M=-4m^2\tilde V$, $\tilde V=-g^2/(\lvert\mathbf q\rvert^2+M^2)$, and

$$
V(r)=-\frac{g^2}{4\pi}\frac{e^{-Mr}}{r},
$$

which is attractive, as between two fermions. Scalar exchange is even under charge conjugation and couples to $\bar\psi\psi$, which has the same sign for particles and antiparticles: it attracts everything. Vector exchange couples to the charge $\bar\psi\gamma^0\psi$, which changes sign, and so it repels like charges (Module 21).

---

### Problem 4 — Ranges of the forces

(a) $R=\hbar c/mc^2$ with $\hbar c=197.327\ \text{MeV fm}$:

| Exchange | $mc^2$ | $R$ (fm) |
|---|---|---|
| $\pi^\pm$ | 139.570 MeV | 1.414 |
| $\pi^0$ | 134.977 MeV | 1.462 |
| $\omega$ | 782.66 MeV | 0.252 |
| $W$ | 80.377 GeV | $2.455\times10^{-3}$ |
| $Z$ | 91.188 GeV | $2.164\times10^{-3}$ |
| $h$ | 125.20 GeV | $1.576\times10^{-3}$ |

(b) Pion exchange, with $R\approx1.4\ \text{fm}$, exceeds the nucleon radius. It acts between nucleons that do not overlap, where treating them as point sources is a fair approximation, and it gives the long-range tail of the nuclear force. Omega exchange ($0.25\ \text{fm}$) acts where the nucleons overlap. There a potential between point nucleons is a model, not a derivation, and in QCD the short-range repulsion comes from quark structure. $W$, $Z$ and Higgs exchange reach $\sim2\times10^{-3}\ \text{fm}$, far inside the nucleon. Between nucleons they are contact interactions, which is why Fermi theory works for nuclear beta decay, while in high-energy scattering they resolve the quarks (deep-inelastic neutrino scattering).

(c) $G_Fm_p^2=1.16638\times10^{-5}\times0.93827^2=1.03\times10^{-5}$, compared with $\alpha=7.30\times10^{-3}$. The weak interaction is weak because its natural coupling $g_W^2/4\pi\approx1/30$ is divided by $(M_W/E)^2$ at low energy $E$: its effective strength is suppressed by the large mass of the exchanged boson, not by a small coupling.

---

### Problem 5 — Higgs decays to fermions

(a) One diagram: $i\mathcal M=-ig\,\bar u^{s_1}(p_1)v^{s_2}(p_2)$. Then

$$
\sum_{s_1s_2}\lvert\mathcal M\rvert^2=g^2\sum\bar u(p_1)v(p_2)\,\bar v(p_2)u(p_1)=g^2\operatorname{Tr}[(\not p_1+m)(\not p_2-m)]=4g^2(p_1\cdot p_2-m^2).
$$

With $M^2=(p_1+p_2)^2=2m^2+2p_1\cdot p_2$, $p_1\cdot p_2-m^2=\tfrac12(M^2-4m^2)=\tfrac12M^2\beta^2$, so $\sum\lvert\mathcal M\rvert^2=2g^2M^2\beta^2$. The two-body phase space (6.3) is $\lvert\mathbf p^*\rvert/(4\pi M)=\beta/8\pi$, since $\lvert\mathbf p^*\rvert=\tfrac12M\beta$. So $\Gamma=\frac{1}{2M}\cdot2g^2M^2\beta^2\cdot\frac{\beta}{8\pi}\cdot N_c=\frac{N_cg^2M\beta^3}{8\pi}$. One $\beta$ is phase space; $\beta^2$ comes from the matrix element, which vanishes at threshold because the scalar density $\bar u v$ connects the $0^{++}$ state only to a $^3P_0$ pair.

(b) With $g=m_f/v$, $M=125.20\ \text{GeV}$:

- $\tau\tau$: $g=1.77686/246.22=7.217\times10^{-3}$, $\beta=0.9996$, $\Gamma=0.2591\ \text{MeV}$, $B=0.259/4.1=6.3\%$.
- $\mu\mu$: $\Gamma=0.917\ \text{keV}$, $B=2.24\times10^{-4}$. The ratio to $\tau\tau$ is $3.54\times10^{-3}=(m_\mu/m_\tau)^2\times(\beta_\mu/\beta_\tau)^3$.

(c) $N_c=3$: with $m_b=4.78\ \text{GeV}$, $\Gamma=5.58\ \text{MeV}$; with $m_b(m_h)=2.79\ \text{GeV}$, $\Gamma=1.91\ \text{MeV}$. The first exceeds the total width of 4.1 MeV and so cannot be right. The Yukawa coupling, like any coupling, depends on the scale at which it is probed, and the decay probes it at $\mu\sim m_h$. QCD loops make $m_b(\mu)$ fall from 4.18 GeV at $\mu=m_b$ to about 2.8 GeV at $\mu=m_h$; using the running mass resums the large logarithms $\alpha_s\ln(m_h^2/m_b^2)$ that would otherwise appear in the corrections. With the residual QCD factor 1.24 the width becomes 2.37 MeV ($B\approx58\%$).

(d) $\beta=\sqrt{1-4(172.5)^2/500^2}=0.7238$, $g=0.7006$, and $\Gamma=3\times0.7006^2\times500\times0.7238^3/(8\pi)=11.1\ \text{GeV}$. $\Gamma/M=2.2\%$: still a narrow resonance, but far broader than the 125 GeV Higgs ($\Gamma/M=3\times10^{-5}$), because the top coupling is of order one.

---

### Problem 6 — Charged-pion decay and helicity suppression

(a) Write $p_\mu=(p_\ell+p_\nu)_\mu$. The massless-neutrino Dirac equation gives $\bar u(p_\nu)\not p_\nu=0$. For the antilepton spinor $(\not p_\ell+m_\ell)v(p_\ell)=0$, so $\not p_\ell v=-m_\ell v$, and $\not p_\ell$ must be moved through $(1-\gamma^5)$: $\gamma^\mu(1-\gamma^5)p_{\ell\mu}=\not p_\ell(1-\gamma^5)=(1+\gamma^5)\not p_\ell$. Hence

$$
\mathcal M=\frac{G_F}{\sqrt2}V_{ud}f_\pi\,\bar u(p_\nu)(1+\gamma^5)\not p_\ell v(p_\ell)=-\frac{G_F}{\sqrt2}V_{ud}f_\pi\,m_\ell\,\bar u(p_\nu)(1+\gamma^5)v(p_\ell),
$$

proportional to $m_\ell$. Squaring and summing,

$$
\sum\lvert\mathcal M\rvert^2=\frac{G_F^2V_{ud}^2f_\pi^2m_\ell^2}{2}\operatorname{Tr}\big[\not p_\nu(1+\gamma^5)(\not p_\ell-m_\ell)(1-\gamma^5)\big].
$$

The mass term vanishes because $(1+\gamma^5)(1-\gamma^5)=0$. In the other term $(1+\gamma^5)\not p_\ell(1-\gamma^5)=\not p_\ell(1-\gamma^5)^2=2\not p_\ell(1-\gamma^5)$, and $\operatorname{Tr}[\not p_\nu\not p_\ell(1-\gamma^5)]=4p_\nu\cdot p_\ell$. With $2p_\nu\cdot p_\ell=m_\pi^2-m_\ell^2$,

$$
\sum\lvert\mathcal M\rvert^2=4G_F^2V_{ud}^2f_\pi^2m_\ell^2\,p_\nu\cdot p_\ell=2G_F^2V_{ud}^2f_\pi^2m_\ell^2(m_\pi^2-m_\ell^2).
$$

(b) Two-body decay: $\Gamma=\frac{1}{2m_\pi}\sum\lvert\mathcal M\rvert^2\frac{\lvert\mathbf p^*\rvert}{4\pi m_\pi}$ with $\lvert\mathbf p^*\rvert=(m_\pi^2-m_\ell^2)/2m_\pi$:

$$
\Gamma=\frac{2G_F^2V_{ud}^2f_\pi^2m_\ell^2(m_\pi^2-m_\ell^2)^2}{16\pi m_\pi^3}=\frac{G_F^2V_{ud}^2f_\pi^2}{8\pi}m_\pi m_\ell^2\Big(1-\frac{m_\ell^2}{m_\pi^2}\Big)^2 .
$$

(c) $\Gamma(\mu\nu)=2.471\times10^{-17}\ \text{GeV}$, so $\tau_\pi=\hbar/\Gamma=26.64\ \text{ns}$, 2.3% longer than the measured 26.03 ns. The difference is the electroweak radiative correction, about $+2\%$ in the rate, most of it the short-distance enhancement of semileptonic decays relative to muon decay ($\approx\frac{2\alpha}{\pi}\ln(M_Z/m_\rho)$), together with the roughly 1% uncertainty of $f_\pi$.

$R_{e/\mu}=(m_e/m_\mu)^2\big[(1-m_e^2/m_\pi^2)/(1-m_\mu^2/m_\pi^2)\big]^2=2.339\times10^{-5}\times5.487=1.2833\times10^{-4}$. PIENU measured $1.2344(30)\times10^{-4}$. The 3.8% difference is the QED radiative correction to the ratio (real and virtual photons), which brings the Standard Model value to $1.2352\times10^{-4}$, in agreement with experiment. $f_\pi$ and $V_{ud}$ cancel in the ratio, which is why it is a clean test of $e$–$\mu$ universality.

(d) The pion has spin 0. In its rest frame the lepton and neutrino fly back to back, so their spins must be opposite and their helicities equal. The $V-A$ current produces a left-handed (negative-helicity) neutrino, and the antilepton must then also have negative helicity. But $(1-\gamma^5)$ couples to a *right*-handed antilepton chirality, and for an antiparticle of mass $m_\ell$ and energy $E$ the amplitude to have the "wrong" helicity is of order $m_\ell/E$. The amplitude is therefore proportional to $m_\ell$, and the rate to $m_\ell^2$. The positron is nearly massless at 70 MeV, so its decay is suppressed by $(m_e/m_\mu)^2$ despite the factor 5.5 gain in phase space.

---

### Problem 7 — The Källén–Lehmann representation

(a) From (5.2), $\langle\Omega\vert[\phi(x),\phi(y)]\vert\Omega\rangle=\int d\mu^2\rho(\mu^2)[D(x-y;\mu^2)-D(y-x;\mu^2)]$. For a free field of any mass, $\partial_{y^0}[D(x-y)-D(y-x)]$ at $x^0=y^0$ is the vacuum expectation value of $[\phi(\mathbf x),\pi(\mathbf y)]=i\delta^3(\mathbf x-\mathbf y)$, independent of the mass. So

$$
\langle\Omega\vert[\phi(t,\mathbf x),\dot\phi(t,\mathbf y)]\vert\Omega\rangle=i\delta^3(\mathbf x-\mathbf y)\int_0^\infty d\mu^2\,\rho(\mu^2).
$$

If the interacting field also has the canonical commutator (true when the interaction has no derivatives, so $\pi=\dot\phi$), the left side is $i\delta^3$, and $\int\rho=1$. With $\rho=Z\delta(\mu^2-m^2)+\rho_c$ and $\rho_c\ge0$, $Z=1-\int\rho_c\le1$, and $Z=\lvert\langle\Omega\vert\phi(0)\vert\mathbf 0\rangle\rvert^2\ge0$.

(b) The symmetry $\phi\to-\phi$ of $\phi^4$ theory is exact, so states have a definite parity of particle number, and $\phi$, being odd, connects the vacuum only to odd-number states: 1, 3, 5, .... The lowest continuum is the three-particle threshold $(3m)^2$. It first appears in the self-energy at order $\lambda^2$, in the sunset diagram, whose three internal lines can all go on shell (the cut of Problem 1(a)). The order-$\lambda$ tadpole is momentum independent and has no cut.

(c) For real $p^2$,

$$
\int_{-\infty}^{\infty}d\mu^2\,\frac{1}{\pi}\frac{m\Gamma}{(\mu^2-m^2)^2+m^2\Gamma^2}\,\frac{i}{p^2-\mu^2+i\epsilon}=\frac{i}{p^2-m^2+im\Gamma}.
$$

To see this, write the Lorentzian as $\frac{1}{2\pi i}\big[\frac{1}{\mu^2-m^2-im\Gamma}-\frac{1}{\mu^2-m^2+im\Gamma}\big]$ and close the $\mu^2$ contour in the lower half-plane, where the only pole is at $\mu^2=m^2-im\Gamma$ (the propagator's pole $\mu^2=p^2+i\epsilon$ is in the upper half). The true $\rho$ starts at a threshold rather than at $-\infty$, but for $\Gamma\ll m$ the error is of relative order $\Gamma/m$. The function so defined is analytic in the upper half of the physical sheet; its pole at $p^2=m^2-im\Gamma$ lies on the second sheet, reached by continuing $p^2$ downward through the cut. In time, $p^0=\sqrt{m^2-im\Gamma}\approx m-i\Gamma/2$ gives $e^{-imt}e^{-\Gamma t/2}$: an exponentially decaying state.

(d) Module 09's resolvent $(E-\hat H)^{-1}$ has poles at bound states and a cut along the continuum, and the spectral weights are $\lvert\langle n\vert\psi\rangle\rvert^2\ge0$. Equation (5.3) is the same object for the field, with $p^2$ as the energy, one-particle states as the "bound state" pole, multi-particle states as the cut, and unstable particles as second-sheet poles, exactly as resonances were in Module 09, Section 7.

---

### Problem 8 — The optical theorem for a scalar decaying to fermions

(a) $(-ig)^2$: two vertices. The two fermion propagators $i(\not\ell+m)/(\ell^2-m^2)$ and $i(\not\ell+\not p+m)/((\ell+p)^2-m^2)$ carry the loop momentum. The trace arises because the spinor indices run round a closed loop. The $-1$ arises because closing the loop requires one anticommutation of fermion fields, $\langle\bar\psi_x\psi_x\bar\psi_y\psi_y\rangle\to-\operatorname{Tr}[S_F(x-y)S_F(y-x)]$. No symmetry factor: the two fermion lines are distinguishable by the arrow.

(b) Unitarity (9.2) with $a=b=\phi(p)$ and $\mathcal M(\phi\to\phi)=-\Sigma(p^2)$ gives $-2\operatorname{Im}\Sigma=\int d\Pi_2\sum\lvert\mathcal M(\phi\to\psi\bar\psi)\rvert^2$. The cutting rule gives the same thing explicitly. Cut both lines, set $\ell+p=p_1$ (the outgoing fermion) and $\ell=-p_2$ (the line runs backwards in time, so it is the antifermion with positive-energy momentum $p_2$). The numerator of that line becomes $-\not p_2+m=-(\not p_2-m)$; this sign cancels the $-1$ of the loop, leaving $+g^2\operatorname{Tr}[(\not p_1+m)(\not p_2-m)]$, the spin-summed squared decay amplitude of Problem 5(a), positive as unitarity demands. With $\sum\lvert\mathcal M\rvert^2=2g^2p^2\beta^2$ and $\int d\Pi_2=\beta/8\pi$, where $\beta(p^2)=\sqrt{1-4m_\psi^2/p^2}$:

$$
\operatorname{Im}\Sigma(p^2)=-\frac{g^2}{8\pi}\,p^2\,\Big(1-\frac{4m_\psi^2}{p^2}\Big)^{3/2}\,\theta(p^2-4m_\psi^2).
$$

(c) At $p^2=M^2$: $\operatorname{Im}\Sigma=-M\cdot\frac{g^2M\beta^3}{8\pi}=-M\Gamma$ with $\Gamma$ from (E2.1) at $N_c=1$. $\checkmark$ The full propagator $i/(p^2-M_0^2-\Sigma)$ then has its pole at $p^2\approx M^2-iM\Gamma$, in the lower half-plane, so the state decays as $e^{-\Gamma t/2}$ in amplitude. Had the sign been opposite, the "decay" would be exponential growth, violating unitarity.

---

### Problem 9 — Computational: the zero-dimensional four-point function

Code (add to script `01`, reusing `double_factorial_odd`, `series_div` and the coefficients `A` of $Z$):

```python
def moment_series(p, nmax):
    """Coefficients of lam^n in <phi^p exp(-lam phi^4/24)>_0 (unnormalised)."""
    return [Fraction((-1)**n * double_factorial_odd((p + 4*n)//2), factorial(n) * 24**n)
            for n in range(nmax + 1)]

def mul(a, b, nmax):
    return [sum(a[k] * b[n - k] for k in range(n + 1)) for n in range(nmax + 1)]

NM = 30
G2s = series_div(moment_series(2, NM), A, NM)
G4s = series_div(moment_series(4, NM), A, NM)
G4c = [g4 - 3*gg for g4, gg in zip(G4s, mul(G2s, G2s, NM))]
A4 = series_div(G4c, mul(mul(G2s, G2s, NM), mul(G2s, G2s, NM), NM), NM)
assert A4[1] == -1 and A4[2] == Fraction(3, 2)
```

(a) Results:

| $n$ | 0 | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---|---|---|---|---|---|---|
| $G_4$ | 3 | $-4$ | $33/4$ | $-68/3$ | $619/8$ | | |
| $G_4^c$ | 0 | $-1$ | $7/2$ | $-149/12$ | $197/4$ | $-15905/72$ | |
| $A_4$ | 0 | $-1$ | $3/2$ | $-21/4$ | $45/2$ | $-1775/16$ | $4905/8$ |

and $A_4$ continues $-119825/32$, $3605575/144$, ....

(b) Order $\lambda$: the single vertex, $(-\lambda)\times4!/4!$, $S=1$: $-1$. $\checkmark$ Order $\lambda^2$: the 1PI fish in three channels, each $(-\lambda)^2/2$: $3\times\tfrac12=\tfrac32$. $\checkmark$ Diagrams with tadpoles on external legs are present in $G_4^c$ but removed by dividing by $G^4$. As a check, $G_4^c=A_4G^4=(-\lambda+\tfrac32\lambda^2)(1-2\lambda+\dots)=-\lambda+\tfrac72\lambda^2+\dots$. $\checkmark$

(c) The exact $\lambda_R=-A_4$ from quadrature, against partial sums of orders 1, 2, 3, 4, 6:

| $\lambda$ | exact $\lambda_R$ | order 1 | order 2 | order 3 | order 4 | order 6 |
|---|---|---|---|---|---|---|
| 0.1 | 0.088724 | 0.1 | 0.085 | 0.09025 | 0.08800 | 0.088496 |
| 0.5 | 0.349555 | 0.5 | 0.125 | 0.781 | $-0.625$ | $-6.74$ |

The effective coupling is *smaller* than the bare one: fluctuations screen the interaction. This is the zero-dimensional ancestor of the counterterm $\delta_\lambda$ of Section 8.4, with no divergence because there is no momentum integral. At $\lambda=0.1$ the partial sums close in on the answer with alternating errors, the behaviour of an asymptotic series below its optimal order. At $\lambda=0.5$ the series is useless beyond first order, although $\lambda_R(0.5)$ is a perfectly smooth number.

(d) The ratio $A_{4,n}/A_{4,n-1}$ is $-7.87$ at $n=10$, $-14.20$ at $n=20$ and $-20.79$ at $n=30$. Divided by $n$ this is $-0.787$, $-0.710$, $-0.693$, approaching $-2/3$, the same rate as $a_n$ in (4.5). A fit of $\ln\lvert A_{4,n}\rvert$ against $(2/3)^n(n-1)!$ leaves an extra power close to $n^2$. Both features have the same origin. The large-order behaviour is set by the same saddle point $\mathcal S=3/2\lvert\lambda\rvert$, hence the same Borel singularity at $t=-3/2$ and the same ratio $2/3$. Inserting $\phi^4$ into the integrand multiplies the $n$-th coefficient by the value of $\phi^4$ at the dominant field, $\phi^2\propto n$, which gives the extra $n^2$. The connected and 1PI functions are therefore Borel summable in exactly the same way as $Z$.

---

### Problem 10 — Muon decay: the antineutrino spectrum and polarised muons

(a) Let $k'$ be the $\bar\nu_e$ momentum and integrate over the electron ($p'$) and $\nu_\mu$ ($k$), both massless, with $q=p'+k=p-k'$. The same tensor integral as in Example 3 gives $\int d\Pi_2\,p'^\alpha k^\beta=\frac{1}{96\pi}(q^2\eta^{\alpha\beta}+2q^\alpha q^\beta)$, and contracting with $\eta_{\alpha\beta}$, $\int d\Pi_2\,(p'\cdot k)=\frac{1}{96\pi}(4q^2+2q^2)=\frac{q^2}{16\pi}$. In the muon rest frame $p\cdot k'=m_\mu E$ and $q^2=m_\mu^2-2m_\mu E$, with $E$ the antineutrino energy. Then

$$
d\Gamma=\frac{64G_F^2}{2m_\mu}\,m_\mu E\,\frac{m_\mu^2-2m_\mu E}{16\pi}\,\frac{E\,dE}{4\pi^2}=\frac{G_F^2}{2\pi^3}E^2(m_\mu^2-2m_\mu E)\,dE=\frac{G_F^2m_\mu^5}{16\pi^3}x^2(1-x)\,dx .
$$

$\int_0^1x^2(1-x)dx=\tfrac{1}{12}$ returns $\Gamma=G_F^2m_\mu^5/192\pi^3$, and the normalised spectrum is $12x^2(1-x)$. $\checkmark$ The $\bar\nu_e$ spectrum vanishes at the endpoint: at $x=1$ the electron and $\nu_\mu$ would have to be collinear, and $V-A$ forbids the configuration, a helicity argument like that of Problem 6(d).

(b) For a muon in a definite spin state $u\bar u=(\not p+m_\mu)\tfrac12(1+\gamma^5\not s)$. In the first trace this matrix sits between $\gamma^\mu(1-\gamma^5)$ and $\gamma^\nu(1-\gamma^5)$. Only terms with an odd number of $\gamma^\mu$'s survive between the two chiral projectors, so of $\not p+m+\not p\gamma^5\not s+m\gamma^5\not s$ only $\not p$ and $m\gamma^5\not s$ remain. Then $(1-\gamma^5)\gamma^5=-(1-\gamma^5)$ turns $m\gamma^5\not s$ into $-m\not s$. The net effect is $\not p+m\to\tfrac12(\not p-m\not s)$ in the trace. The unpolarised sum gave $128G_F^2(p\cdot k')(p'\cdot k)$, so

$$
\sum_{\text{final spins}}\lvert\mathcal M\rvert^2=64G_F^2\,[(p-m_\mu s)\cdot k']\,(p'\cdot k).
$$

(c) Code (after running script `03`, which defines `GAMMA`, `P_LEFT2`, `spinor_u`, `spinor_v`, `bar`, `events_mu_decay`):

```python
def msq_polarised(p, pe, knu, knb, s_mu=0):
    """|M|^2 for a muon with spin up along z (s_mu = 0), summed over final spins."""
    u_mu = spinor_u(p, M_MU, s_mu)
    total = 0.0
    for s_nu in (0, 1):
        c1 = np.array([bar(spinor_u(knu, 0.0, s_nu)) @ GAMMA[m] @ P_LEFT2 @ u_mu for m in range(4)])
        for s_e in (0, 1):
            ub = bar(spinor_u(pe, M_E, s_e))
            for s_nb in (0, 1):
                c2 = np.array([ub @ GAMMA[m] @ P_LEFT2 @ spinor_v(knb, 0.0, s_nb) for m in range(4)])
                amp = (G_F / sqrt(2)) * (c1[0]*c2[0] - c1[1:] @ c2[1:])
                total += abs(amp)**2
    return total
```

Against $64G_F^2[(p-m_\mu s)\cdot k'](p'\cdot k)$ with $s=(0,0,0,1)$, the largest relative deviation over 20 events is $2\times10^{-15}$. With $2\times10^6$ weighted events and the closed form, the measured asymmetry in bins of $x$ is

| $x$ | 0.05 | 0.25 | 0.45 | 0.65 | 0.85 | 0.95 |
|---|---|---|---|---|---|---|
| Monte Carlo $A(x)$ | $+0.292$ | $+0.193$ | $+0.057$ | $-0.181$ | $-0.546$ | $-0.823$ |
| $-(2x-1)/(3-2x)$ | $+0.310$ | $+0.200$ | $+0.048$ | $-0.176$ | $-0.538$ | $-0.818$ |

with differences consistent with bin width and statistics. Analytically, integrating over the neutrino pair as in Example 3 with $p\to p-m_\mu s$: in the rest frame with $m_e=0$, $s\cdot p'=-E\cos\theta$ and $s\cdot q=E\cos\theta$. So $(p-m_\mu s)\cdot p'=m_\mu E(1+\cos\theta)$ and $(p-m_\mu s)\cdot q=m_\mu^2-m_\mu E(1+\cos\theta)$, and the bracket $q^2(\tilde p\cdot p')+2(\tilde p\cdot q)(p'\cdot q)$ becomes $m_\mu E[3m_\mu^2-4m_\mu E+\cos\theta(m_\mu^2-4m_\mu E)]$. With $x=2E/m_\mu$,

$$
\frac{d\Gamma}{dx\,d\cos\theta}=\frac{G_F^2m_\mu^5}{192\pi^3}\,x^2\big[(3-2x)-(2x-1)\cos\theta\big].
$$

Integrating over $x$ ($\int x^2(3-2x)=\tfrac12$, $\int x^2(2x-1)=\tfrac16$) gives $d\Gamma/d\cos\theta\propto1-\tfrac13\cos\theta$, so $A=-1/3$ (Monte Carlo: $-0.332$). Electrons from $\mu^-$ prefer to go opposite to the muon spin, most strongly at high energy. For $\mu^+$ the sign is reversed.

(d) Because the decay direction tracks the spin, a detector at fixed direction counts high-energy decay positrons at a rate modulated as $1+A\cos(\omega t+\varphi)$ while the spin precesses at $\omega$. Muon spin rotation in condensed matter reads local magnetic fields from $\omega$. The muon $g-2$ experiments store $\mu^+$ in a uniform field and count positrons above an energy threshold, where the asymmetry is largest, to extract the anomalous precession frequency $\omega_a\propto a_\mu B$. Parity violation in the decay is the analyser that makes the measurement possible.

---

### Problem 11 — Unequal masses in the bubble

(a) With $A=\ell_E^2+m_1^2$ and $B=(\ell_E+p_E)^2+m_2^2$, $xA+(1-x)B=\ell_E^2+2(1-x)\ell_E\cdot p_E+(1-x)p_E^2+xm_1^2+(1-x)m_2^2$. Shift $\ell_E\to\ell_E-(1-x)p_E$ to get $\ell_E^2+\Delta$ with

$$
\Delta(x)=xm_1^2+(1-x)m_2^2-x(1-x)s,\qquad s=p^2=-p_E^2 .
$$

(b) *From $\Delta$.* By (8.6), $B=\frac{1}{16\pi^2}\int dx\,[\text{const}-\ln(\Delta-i\epsilon)]$. For $\Delta<0$, $\ln(\Delta-i\epsilon)=\ln\lvert\Delta\rvert-i\pi$, so $\operatorname{Im}B=\frac{1}{16\pi}\times(\text{length of the }x\text{ interval where }\Delta<0)$. $\Delta=0$ is the quadratic $sx^2-(s+m_1^2-m_2^2)x+m_2^2=0$, whose roots are real only if $(s+m_1^2-m_2^2)^2-4sm_2^2=\lambda_K(s,m_1^2,m_2^2)>0$, that is for $s>(m_1+m_2)^2$ (or $s<(m_1-m_2)^2$, where both roots fall outside $[0,1]$). The root separation is $\sqrt{\lambda_K}/s$. Hence $\operatorname{Im}B=\sqrt{\lambda_K}/(16\pi s)$.

*From the cut.* $2\operatorname{Im}B=\int d\Pi_2$ (no symmetry factor now, the lines being different), and (6.3) gives $\int d\Pi_2=\lvert\mathbf p^*\rvert/(4\pi\sqrt s)=\sqrt{\lambda_K}/(8\pi s)$. The same result. $\checkmark$ For $m_1=m_2$, $\sqrt{\lambda_K}/s=\beta$ and this reduces to $\beta/16\pi$.

(c) At $m_1=1$, $m_2=2$, $s=16$: $\lambda_K=256+1+16-32-128-8=105$ and $\operatorname{Im}B=\sqrt{105}/(256\pi)=0.0127410$. Modifying `l_numeric` to use $\Delta(x)$ above, with break points at the roots, gives $-\operatorname{Im}L/16\pi^2=0.0127410$ (agreement to $10^{-9}$). $\operatorname{Re}L$ at $s=8.9$, 8.99, 9.0, 9.01, 9.1 is $-0.782$, $-0.979$, $-1.076$, $-1.074$, $-1.056$: it falls steeply into threshold and turns sharply at $s=9=(m_1+m_2)^2$, the square-root cusp produced by the opening of the cut.

---

### Problem 12 — The tadpole three ways

(a) (8.6) with $n=1$: $I_1=\frac{\Gamma(1-d/2)}{(4\pi)^{d/2}}(m^2)^{d/2-1}$. With $d=4-\varepsilon$: $\Gamma(-1+\varepsilon/2)=-\frac{2}{\varepsilon}-1+\gamma_E+O(\varepsilon)$, $(m^2)^{1-\varepsilon/2}=m^2(1-\tfrac\varepsilon2\ln m^2)$ and $(4\pi)^{-2+\varepsilon/2}=\frac{1}{16\pi^2}(1+\tfrac\varepsilon2\ln4\pi)$, so

$$
I_1=-\frac{m^2}{16\pi^2}\Big[\frac{2}{\varepsilon}+1-\gamma_E+\ln4\pi-\ln m^2\Big]+O(\varepsilon)
$$

(with $\ln m^2\to\ln(m^2/\mu^2)$ once the scale $\mu$ is restored).

(b) 4D cutoff: $\frac{1}{16\pi^2}[\Lambda^2-m^2\ln(\Lambda^2/m^2)+O(m^4/\Lambda^2)]$, whose $m^2\ln m^2$ term is $+\frac{m^2\ln m^2}{16\pi^2}$. Spatial cutoff: $\frac{1}{8\pi^2}[\Lambda\sqrt{\Lambda^2+m^2}-m^2\operatorname{arsinh}(\Lambda/m)]$, and with $\operatorname{arsinh}(\Lambda/m)\to\ln(2\Lambda/m)=\tfrac12\ln(4\Lambda^2/m^2)$ the term is $+\frac{m^2\ln m^2}{16\pi^2}$. In dimensional regularisation, from (a), it is also $+\frac{m^2\ln m^2}{16\pi^2}$. The non-analytic dependence on $m^2$ comes from the infrared region of the integral, momenta of order $m$, which no ultraviolet regulator touches. That is why it is universal. Script `04` checks this as $d^2I_1/d(m^2)^2=1/16\pi^2m^2$.

(c) $\delta m^2/m^2=0.776\times(1.22\times10^{19})^2/(32\pi^2\times125.2^2)=2.3\times10^{31}$. To keep the physical mass at 125 GeV, the bare $m_0^2$ must cancel this to 31 significant figures: the fine-tuning, or hierarchy, problem. Dimensional regularisation sets the $\Lambda^2$ term to zero, but that only says the problem is not about the regulator. Suppose a heavy particle of mass $M_H$ couples to $\phi$, for example through $\tfrac{\kappa}{4}\phi^2H^2$. Its loop then gives $\delta m^2\sim\frac{\kappa}{16\pi^2}M_H^2\ln(M_H^2/\mu^2)$ in any scheme. That is a physical threshold correction proportional to the heavy mass squared, and it must again be cancelled. The light scalar's mass is sensitive to every heavier scale it couples to. Whether nature has such scales, and what protects $m_h$ if so, is open ([Module 22](../22-renormalization-eft/README.md), [Module 30](../30-frontiers/README.md)).

---

### Problem 13 — Explain and criticise

(a) Four-momentum is conserved exactly at every vertex; nothing is borrowed. Internal lines are off shell ($q^2\neq M^2$) because they are Fourier components of a Green's function, not particles. The range comes from Fourier analysis: the static Green's function of $(-\nabla^2+M^2)$ is $e^{-Mr}/4\pi r$, evanescent beyond $1/M$, exactly as a wave below cutoff in a waveguide decays over $1/\sqrt{m^2-\omega^2}$. The uncertainty-principle story gives the right scale by dimensional analysis, but it is not the mechanism and does not give the $1/r$ prefactor or the sign.

(b) Vacuum bubbles factor out of every correlation function and cancel exactly against the normalisation $\langle\Omega\vert\Omega\rangle$ in (1.5); they never contribute to S-matrix elements, which are amplitudes relative to the vacuum. What they compute, the vacuum energy density, is a separate observable. In flat-space particle physics it is unobservable (only differences, such as the Casimir energy of Module 19, are measured). Coupled to gravity it acts as a cosmological constant, and the mismatch between its natural size and the observed value is the cosmological constant problem. That is a real problem, but it is not a scattering amplitude.

(c) The series is asymptotic. For small coupling its first $\sim1/\lambda$ terms approach the exact answer, with an irreducible error of order $e^{-c/\lambda}$ (Section 4 and Module 07). For QED, $c/\alpha\sim137$ and the attainable precision is far beyond any measurement; the electron $g-2$ is computed to fifth order and agrees with experiment to about $10^{-12}$ in absolute terms (Module 21). Where the series has been studied it can sometimes be Borel summed (Section 4), and non-perturbative methods (the lattice) exist where the coupling is large. Divergence limits the precision of perturbation theory at fixed coupling; it does not make predictions indefinite.

(d) This confuses two different expansions. Internal multiples in a linear wave problem are higher-order terms of the Born series, $G_0VG_0VG_0\cdots$, repeated insertions of the medium perturbation on a single propagating line. In diagram language these are all tree-like (no closed loops), as is every solution of a classical wave equation: the classical limit of field theory is the sum of tree diagrams, and loops carry powers of $\hbar$. A loop describes quantum fluctuations, virtual particle–antiparticle pairs, with no counterpart in seismic wave propagation. The remedy for multiples is higher-order Born terms or exact methods such as Marchenko redatuming (Module 09), not loops.

(e) $G_F$ is *defined* by the muon lifetime: the Particle Data Group's value is extracted from $\tau_\mu$ with (E3.3) and its two-loop extension. Reproducing $\tau_\mu$ from $G_F$ is circular. The genuine tests use the same $G_F$ elsewhere: the $\tau$ lifetime and its leptonic branching ratios (Problem 14), the Michel spectrum and its angular distribution (Problem 10), nuclear beta decay with $V_{ud}$, and consistency with $M_W$, $M_Z$ and $\alpha$ through the electroweak relation $G_F/\sqrt2=g_W^2/8M_W^2$ plus loop corrections. Fermi theory's success is that one constant fits all of these.

---

### Problem 14 — Tau decays and lepton universality

(a) $G_F^2m_\tau^5/192\pi^3=4.0476\times10^{-13}\ \text{GeV}$. $F(m_e^2/m_\tau^2)=0.9999993$, $F(m_\mu^2/m_\tau^2)=0.97256$, and the QED factor is $0.99580$. So

$$
\Gamma(\tau\to e\nu\bar\nu)=4.031\times10^{-13}\ \text{GeV},\qquad \Gamma(\tau\to\mu\nu\bar\nu)=3.920\times10^{-13}\ \text{GeV},
$$

with ratio $0.9726$ against the measured $17.39/17.82=0.976$.

(b) $\tau_\tau=B_e\hbar/\Gamma_e=0.1782\times6.5821\times10^{-25}/4.031\times10^{-13}=291.0\ \text{fs}$, against the measured 290.3 fs: agreement to 0.24%, a test that the $\tau$ couples to the $W$ with the same strength as the $\mu$ and the $e$.

(c) *Naive count.* The virtual $W^-$ decays to $e\bar\nu_e$, $\mu\bar\nu_\mu$ or $d'\bar u$ in three colours (heavier quark pairs are kinematically closed), all with the same coupling: five equal channels, $B_e=1/5=20\%$, and $\tau_\tau=0.20\hbar/\Gamma_e=327\ \text{fs}$, 12% too long.

*Improved.* In units of $\Gamma_e$ the muon channel is $0.9726$ and the hadronic channel is $3(\lvert V_{ud}\rvert^2+\lvert V_{us}\rvert^2)(1+\alpha_s/\pi)=3\times0.998\times1.105=3.310$, so $B_e=1/(1+0.973+3.310)=18.9\%$ and $\tau_\tau=309\ \text{fs}$. Higher QCD orders ($\approx5.2(\alpha_s/\pi)^2$ and beyond) increase the hadronic width further and bring $B_e$ to the measured 17.8%. Measuring the hadronic width of the $\tau$ this way is one of the standard determinations of $\alpha_s$ at a low scale. The count of colours is visible in a lifetime: without $N_c=3$ the estimate would be $B_e=1/3$.
