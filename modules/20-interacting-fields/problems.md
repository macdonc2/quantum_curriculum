# Module 20: Problems

Natural units ($\hbar=c=1$) and the conventions of the [README](README.md) throughout. Equation numbers refer to the README. Useful values: $\hbar c=197.327\ \text{MeV fm}$, $\hbar=6.5821\times10^{-25}\ \text{GeV s}$, $G_F=1.16638\times10^{-5}\ \text{GeV}^{-2}$, $v=246.22\ \text{GeV}$, $m_e=0.510999\ \text{MeV}$, $m_\mu=105.6584\ \text{MeV}$, $m_\tau=1776.86\ \text{MeV}$, $m_{\pi^\pm}=139.5704\ \text{MeV}$, $m_h=125.20\ \text{GeV}$.

---

### Problem 1 ★ — Symmetry factors

In $\phi^4$ theory find the symmetry factor $S$ of each diagram, explaining which permutations of lines and vertices leave it unchanged:

(a) the two-point "sunset": two external points joined to two vertices, which are joined to each other by three lines;
(b) the two-point "cactus": a tadpole whose loop carries a second tadpole (one vertex on the external line, a second vertex on its loop with its own self-loop);
(c) the chain of two tadpoles on one external line;
(d) the one-loop four-point "fish" in the $s$ channel;
(e) the two-loop four-point chain of two $s$-channel bubbles;
(f) the vacuum "watermelon", two vertices joined by four lines.

Then check (a)–(c) against the zero-dimensional coefficient $G_2=\tfrac23$ in (4.4). Give each answer as an integer.

---

### Problem 2 ★ — Wick's theorem at first order

(a) Use (2.2) to write $\langle0\vert\mathsf T\{\phi_1\phi_2\phi_3\phi_4\}\vert0\rangle$ for a free field, where $\phi_i=\phi_I(x_i)$. How many terms are there?

(b) At first order in $\lambda$, the numerator of (1.5) for the four-point function contains $\langle0\vert\mathsf T\{\phi_1\phi_2\phi_3\phi_4\,(-i\lambda/4!)\int d^4z\,\phi(z)^4\}\vert0\rangle$. Classify all $7!!=105$ complete contractions into diagram types, give the number of contractions of each type, and write the value of each type with its symmetry factor.

(c) Which of these survive after dividing by the vacuum bubbles, and which contribute to the scattering amplitude through (5.6)? State the answer as a list of diagrams and the resulting $\mathcal M$.

---

### Problem 3 ★★ — Fermion–antifermion scattering in Yukawa theory

For $\psi(p_1)\bar\psi(p_2)\to\psi(p_1')\bar\psi(p_2')$ in Yukawa theory (1.2):

(a) Draw the two tree diagrams and write $i\mathcal M$ using the rules of Section 3.2, including the relative sign.

(b) Show that in the non-relativistic limit the annihilation ($s$-channel) diagram vanishes. (Hint: evaluate $\bar v(p_2)u(p_1)$ at $\mathbf p_1=\mathbf p_2=0$ in the Weyl basis, $u=\sqrt m(\xi,\xi)$, $v=\sqrt m(\eta,-\eta)$.)

(c) Take the non-relativistic limit of the exchange diagram, using $\bar v(p_2)v(p_2')\to-2m\,\delta^{ss'}$ (with the spin label convention of Peskin and Schroeder). Include the extra sign from the fermion ordering and show that the potential between a fermion and an antifermion is attractive and equal to (7.3).

Give $\mathcal M$ as a formula and the potential as a function of $r$.

---

### Problem 4 ★ — Ranges of the forces

(a) Compute the range $\hbar/mc$ in femtometres for exchange of a $\pi^\pm$ (139.570 MeV), $\pi^0$ (134.977 MeV), $\omega$ (782.66 MeV), $W$ (80.377 GeV), $Z$ (91.188 GeV) and Higgs boson (125.20 GeV).

(b) The proton charge radius is $0.84\ \text{fm}$. Which of these exchanges can resolve the internal structure of the nucleon, and which act as contact interactions between nucleons? Answer in one or two sentences per exchange.

(c) Fermi theory's coupling $G_F$ has dimension $-2$. Form the dimensionless strength of the weak interaction at the proton mass scale, $G_Fm_p^2$ with $m_p=938.27\ \text{MeV}$, and compare it with $\alpha=1/137$. Explain in one sentence why the weak interaction is weak.

---

### Problem 5 ★★ — Higgs decays to fermions

(a) Derive (E2.1) from the rules of Section 3.2, the spin sums of Module 18 and the two-body phase space (6.3). Show where the factor $\beta_f^3$ comes from.

(b) Evaluate $\Gamma(h\to\tau^+\tau^-)$ and $\Gamma(h\to\mu^+\mu^-)$ in MeV and keV. Using the Standard Model total width $\Gamma_h=4.1\ \text{MeV}$, give the branching ratios.

(c) Evaluate $\Gamma(h\to b\bar b)$ with the $b$-quark pole mass $4.78\ \text{GeV}$ and with the running mass $m_b(m_h)=2.79\ \text{GeV}$, with $N_c=3$ and no QCD correction. Which is physically sensible, and why?

(d) A hypothetical scalar of mass $500\ \text{GeV}$ couples to the top quark ($m_t=172.5\ \text{GeV}$) with the Standard Model strength $g=m_t/v$. Compute $\Gamma(S\to t\bar t)$ in GeV and comment on whether it is narrow.

---

### Problem 6 ★★ — Charged-pion decay and helicity suppression

The $\pi^+\to\ell^+\nu_\ell$ amplitude is
$\mathcal M=\frac{G_F}{\sqrt2}V_{ud}\,f_\pi\,p_\mu\,\bar u(p_\nu)\gamma^\mu(1-\gamma^5)v(p_\ell)$, where $p=p_\ell+p_\nu$ is the pion momentum, $f_\pi=130.2\ \text{MeV}$ is the pion decay constant (defined by $\langle0\vert\bar d\gamma^\mu\gamma^5u\vert\pi^+(p)\rangle=if_\pi p^\mu$) and $V_{ud}=0.97373$.

(a) Use the Dirac equation for the massless neutrino and the massive lepton to show that $\mathcal M\propto m_\ell$, and compute $\sum_{\rm spins}\lvert\mathcal M\rvert^2$.

(b) Show that
$\Gamma(\pi\to\ell\nu)=\frac{G_F^2V_{ud}^2f_\pi^2}{8\pi}\,m_\pi m_\ell^2\Big(1-\frac{m_\ell^2}{m_\pi^2}\Big)^2$.

(c) Compute the pion lifetime (assume $\mu\nu$ dominates) in ns and compare with the measured $26.03\ \text{ns}$. Compute $R_{e/\mu}=\Gamma(e\nu)/\Gamma(\mu\nu)$ and compare with the PIENU measurement $1.2344(30)\times10^{-4}$. Attribute the residual differences.

(d) Explain physically, using helicity and angular momentum, why the decay to the lighter lepton is suppressed even though it has more phase space.

---

### Problem 7 ★★ — The Källén–Lehmann representation

(a) From (5.2) and the canonical equal-time commutator $[\phi(t,\mathbf x),\dot\phi(t,\mathbf y)]=i\delta^3(\mathbf x-\mathbf y)$, derive the sum rule $\int_0^\infty\rho(\mu^2)\,d\mu^2=1$ and hence $0\le Z\le1$.

(b) In $\phi^4$ theory, explain why the continuum in $\rho$ starts at $\mu^2=9m^2$ rather than $4m^2$. In which diagram does the three-particle cut first appear, and at what order in $\lambda$?

(c) Suppose a particle of mass $m$ is unstable with width $\Gamma\ll m$, and near $\mu^2=m^2$ take $\rho(\mu^2)=\frac1\pi\frac{m\Gamma}{(\mu^2-m^2)^2+m^2\Gamma^2}$. Show that the propagator (5.3) is approximately $i/(p^2-m^2+im\Gamma)$ for real $p^2$ near $m^2$, and say where its pole is and on which sheet of the complex $p^2$ plane.

(d) Explain the correspondence with the resolvent of Module 09, (2.7), in two or three sentences.

---

### Problem 8 ★★ — The optical theorem for a scalar decaying to fermions

In Yukawa theory with $M>2m_\psi$, the one-loop scalar self-energy is a fermion loop,
$-i\Sigma(p^2)=(-1)(-ig)^2\int\frac{d^4\ell}{(2\pi)^4}\operatorname{Tr}\Big[\frac{i(\not\ell+m_\psi)}{\ell^2-m_\psi^2}\frac{i(\not\ell+\not p+m_\psi)}{(\ell+p)^2-m_\psi^2}\Big]$.

(a) Explain the origin of each factor, including the $-1$.

(b) Use the cutting rule (9.4) to compute $\operatorname{Im}\Sigma(p^2)$ for $p^2>4m_\psi^2$. (Cut both fermion lines; one of the cut lines becomes the outgoing antifermion, so its numerator becomes $\not{p}_2-m_\psi$ with $p_2$ the antifermion momentum.)

(c) Show that $\operatorname{Im}\Sigma(M^2)=-M\Gamma(\phi\to\psi\bar\psi)$ with $\Gamma$ given by (E2.1) at $N_c=1$, and explain what the sign means for the location of the pole.

Give $\operatorname{Im}\Sigma$ as a closed-form function of $p^2$.

---

### Problem 9 ★★★ — Computational: the zero-dimensional four-point function

Extend script `01`.

(a) Compute the exact series of $G_4=\langle\phi^4\rangle$ (normalised by $Z$), of the connected function $G_4^c=G_4-3G^2$ and of the amputated connected function $A_4=G_4^c/G^4$, in exact rational arithmetic, to order $\lambda^8$.

(b) Identify the diagrams that give the order-$\lambda$ and order-$\lambda^2$ coefficients of $A_4$, with their symmetry factors, and show that they agree with your series.

(c) Define the zero-dimensional "renormalised coupling" $\lambda_R=-A_4$. Compare its partial sums with the exact value at $\lambda=0.1$ and $\lambda=0.5$, and describe what you see.

(d) Examine the ratio of successive coefficients of $A_4$ and compare its growth with that of $a_n$ in (4.5).

Give a table of coefficients and a short paragraph of interpretation.

---

### Problem 10 ★★★ — Muon decay: the antineutrino spectrum and polarised muons

(a) Starting from (E3.1), integrate over the electron and the muon neutrino (take $m_e=0$) and show that the $\bar\nu_e$ spectrum is $\frac{1}{\Gamma}\frac{d\Gamma}{dx}=12x^2(1-x)$ with $x=2E_{\bar\nu}/m_\mu$.

(b) For a muon polarised along $\hat{\mathbf z}$, replace the spin sum $\sum u\bar u=\not p+m_\mu$ by $u\bar u=(\not p+m_\mu)\tfrac12(1+\gamma^5\not s)$ with $s^\mu=(0,\hat{\mathbf z})$, and show that the squared amplitude (summed over final spins, not averaged over the muon spin) becomes $64G_F^2\,[(p-m_\mu s)\cdot k']\,(p'\cdot k)$.

(c) Computational: modify script `03` to fix the muon spin and verify (b) event by event. Measure the electron angular distribution, and show that for $\mu^-$
$\frac{d\Gamma}{dx\,d\cos\theta}\propto x^2\big[(3-2x)-(2x-1)\cos\theta\big]$,
where $\theta$ is the angle between the electron and the muon spin. Give the integrated asymmetry $A$ in $d\Gamma/d\cos\theta\propto1+A\cos\theta$.

(d) Explain how this asymmetry is used to measure the muon's spin precession in a magnetic field (as in muon $g-2$ and muon spin rotation experiments).

---

### Problem 11 ★★ — Unequal masses in the bubble

(a) Repeat the Feynman-parameter derivation of (8.4) for internal lines of masses $m_1$ and $m_2$, and find $\Delta(x)$.

(b) Show that $\operatorname{Im}B(s)=\sqrt{\lambda_K(s,m_1^2,m_2^2)}/(16\pi s)$ for $s>(m_1+m_2)^2$ and zero below, in two ways: from the sign of $\Delta$ and from the cutting rule with (6.3).

(c) Computational: modify `l_numeric` in script `04` to take two masses and check (b) numerically at $m_1=1$, $m_2=2$, $s=16$, and confirm that $\operatorname{Re}B$ has a cusp at $s=9$.

Give $\Delta(x)$, the closed form of $\operatorname{Im}B$ and its value at the test point.

---

### Problem 12 ★★ — The tadpole three ways, and what the quadratic divergence would mean

(a) Evaluate the tadpole $I_1$ in dimensional regularisation from (8.6) with $n=1$ and expand to $O(\varepsilon^0)$.

(b) Show that the coefficient of $m^2\ln m^2$ is the same in the four-dimensional cutoff (8.2), the spatial cutoff of Section 8.1 and dimensional regularisation.

(c) Take the 4D cutoff literally, with $\Lambda=1.22\times10^{19}\ \text{GeV}$ (the Planck mass), $\lambda=0.776$ and $m=125.2\ \text{GeV}$. Compute the one-loop mass shift $\delta m^2=\lambda\Lambda^2/32\pi^2$ in units of $m^2$, and explain what fine-tuning of the bare mass this implies. Then explain why dimensional regularisation does not make this problem go away if new heavy particles of mass $M_H$ couple to $\phi$. Give a number and a short paragraph.

---

### Problem 13 ★ — Explain and criticise

Each statement below is wrong or misleading. Say what is wrong and give the correct statement, in a short paragraph each.

(a) "Virtual particles borrow energy $\Delta E$ for a time $\hbar/\Delta E$ allowed by the uncertainty principle; that is why the Yukawa range is $\hbar/mc$."

(b) "Vacuum bubbles are the vacuum energy, which is physical (it gravitates), so dropping them from scattering amplitudes is an error."

(c) "Because the perturbation series diverges for every coupling, quantum field theory makes no definite predictions beyond lowest order."

(d) "A seismic Born-imaging code is a tree-level Feynman-diagram calculation, so adding one-loop diagrams would let it image internal multiples."

(e) "The muon lifetime computed from $G_F$ agrees with experiment to 5 parts in $10^6$, a triumph of Fermi theory."

---

### Problem 14 ★★ — Tau decays and lepton universality

(a) Use (E3.3) with $m_\mu\to m_\tau$ to compute $\Gamma(\tau\to e\nu\bar\nu)$ and $\Gamma(\tau\to\mu\nu\bar\nu)$ in GeV, including the mass factor $F$ for the final lepton and the QED factor.

(b) The measured branching ratio is $B(\tau\to e\nu\bar\nu)=17.82\%$. Predict the $\tau$ lifetime in fs and compare with the measured $290.3\ \text{fs}$.

(c) Estimate $B(\tau\to e\nu\bar\nu)$ from first principles by counting decay channels: the $W^{-*}$ can produce $e\bar\nu_e$, $\mu\bar\nu_\mu$, or $d'\bar u$ in three colours. First ignore all corrections; then include the muon phase-space factor, $\lvert V_{ud}\rvert^2+\lvert V_{us}\rvert^2\approx1$, and the QCD factor $1+\alpha_s/\pi$ with $\alpha_s(m_\tau)=0.33$. Give both estimates as percentages and the lifetime each implies.
