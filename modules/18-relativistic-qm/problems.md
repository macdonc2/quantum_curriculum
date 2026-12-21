# Module 18 problems: Relativistic quantum mechanics

Fourteen problems. Difficulty: ★ routine, ★★ requires thought, ★★★ substantial. Equation and section numbers refer to the [README](README.md). Natural units ($\hbar=c=1$) are used unless SI units are written. Problems 1, 3, 4, 5, 7, 8, 9, 10 and 12 use real systems and real numbers; Problems 11, 12 and 13 are computational and extend the module's scripts; Problem 14 asks you to criticise flawed statements.

Constants: $\hbar c=197.327$ MeV fm, $\hbar=6.58212\times10^{-16}$ eV s, $c=2.99792\times10^{8}$ m/s, $\alpha=1/137.036$, $k_B=8.61733\times10^{-5}$ eV/K, $1\ \text{GeV}^{-2}=0.389379$ mb, $eB=59.157\ \text{eV}^2$ per tesla. Masses: $m_e=0.510999$ MeV, $m_\mu=105.658$ MeV, $m_{\pi^\pm}=139.570$ MeV, $m_{K^\pm}=493.677$ MeV, $m_p=938.272$ MeV. Graphene: $\hbar v_F=658.2$ meV nm.

---

## Problem 1 ★ — Natural units in use

Convert, showing which power of $\hbar$ and $c$ is restored in each case.

**(a)** The range of a force carried by a particle of mass $m$ is its reduced Compton wavelength $1/m$. Compute it in fm for the charged pion and for the proton.

**(b)** The neutral pion has decay width $\Gamma=7.80$ eV. Find its mean lifetime in seconds, and the distance it travels in one lifetime if its energy is 10 GeV ($m_{\pi^0}=134.98$ MeV).

**(c)** At energies well above the muon mass the cross-section for $e^+e^-\to\mu^+\mu^-$ is $\sigma=4\pi\alpha^2/3s$, where $\sqrt s$ is the total energy in the centre-of-mass frame. Compute $\sigma$ in nanobarns at $\sqrt s=10$ GeV.

**(d)** At what temperature does $k_BT$ equal the threshold $2m_e$ for creating an electron–positron pair?

*Answer form:* six numbers with units (two each for (a) and (b), one each for (c) and (d)).

---

## Problem 2 ★★ — Boosts do not commute: Thomas precession

Use the Lorentz algebra (2.3) and the convention $U=\exp(-i\boldsymbol\theta\cdot\mathbf J-i\boldsymbol\zeta\cdot\mathbf K)$ of section 2.1.

**(a)** Using $e^Ae^B=\exp\bigl(A+B+\tfrac12[A,B]+\dots\bigr)$, show that a boost of small rapidity $\boldsymbol\zeta$ followed by a boost of small rapidity $\delta\boldsymbol\zeta$ is, to second order, a single boost of rapidity $\boldsymbol\zeta+\delta\boldsymbol\zeta$ combined with a rotation by the vector $\delta\boldsymbol\theta=\tfrac12\,\boldsymbol\zeta\times\delta\boldsymbol\zeta$. Check the case $\boldsymbol\zeta=\zeta_1\hat{\mathbf x}$, $\delta\boldsymbol\zeta=\zeta_2\hat{\mathbf y}$ against the result quoted in section 2.1 and found by script 01.

**(b)** A particle moves with velocity $\mathbf v$ ($v\ll1$) and acceleration $\mathbf a$. A force that exerts no torque changes the velocity without turning the spin *as judged in the particle's instantaneous rest frame*: the state at $t+dt$ is the state at rest, boosted first by $\delta\boldsymbol\zeta=\mathbf a\,dt$ and then by $\boldsymbol\zeta=\mathbf v$. Use (a), with the order of the two boosts as stated here, to show that relative to the state defined by a single pure boost from the laboratory the spin turns at the angular velocity $\boldsymbol\omega_T=\tfrac12\,\mathbf a\times\mathbf v$ (in SI units, $\mathbf a\times\mathbf v/2c^2$). For uniform circular motion at angular frequency $\omega_{\rm orb}$, show that $\omega_T=\tfrac12v^2\omega_{\rm orb}$ in magnitude and that the sense is opposite to that of the orbit.

**(c)** An electron moves on a circular orbit of radius $r$ in the Coulomb field of a charge $Ze$, with orbital angular momentum $\mathbf L$. In its rest frame the electron sees a magnetic field $\mathbf B'=-\mathbf v\times\boldsymbol{\mathcal E}$, and a moment with $g=2$ precesses in it at angular velocity $\boldsymbol\Omega_{\rm L}=(e/m)\mathbf B'$. Show that $\boldsymbol\Omega_{\rm L}=(Z\alpha/m^2r^3)\,\mathbf L$ and that $\boldsymbol\omega_T=-\tfrac12\boldsymbol\Omega_{\rm L}$, so that the net precession corresponds to the spin–orbit coefficient $1/2m^2$ of (7.8) and not $1/m^2$.

**(d)** Evaluate $\hbar\omega_T$ in eV and $\omega_T/2\pi$ in GHz for the $n=2$ circular Bohr orbit of hydrogen ($v=\alpha/2$, $r=4/\alpha m$), and compare with the $2P$ fine-structure splitting $\alpha^4m/32$.

*Answer form:* derivations for (a)–(c); two numbers and a ratio for (d).

---

## Problem 3 ★★ — The Klein step for bosons, and electrons inside nuclei

**(a)** A Klein–Gordon particle of charge such that its potential energy is $V(x)$ obeys $(i\partial_t-V)^2\phi=(-\partial_x^2+m^2)\phi$. Show that the conserved density and current are $\rho=i(\phi^*\dot\phi-\phi\dot\phi^*)-2V\lvert\phi\rvert^2$ and $j=-i(\phi^*\partial_x\phi-\phi\,\partial_x\phi^*)$, and that for a stationary state $\phi\propto e^{-iEt}$, $\rho=2(E-V)\lvert\phi\rvert^2$.

**(b)** For the step $V=0$ ($x<0$), $V=V_0$ ($x>0$) and a wave of energy $E>m$ incident from the left, $\phi$ and $\partial_x\phi$ are continuous at $x=0$. With wavenumbers $p$ and $p'$ on the two sides, find $R$ and $T$ (ratios of reflected and transmitted current to incident current). In the Klein regime $V_0>E+m$, choose the sign of $p'$ by requiring that the transmitted wave has group velocity away from the step, and show that then $T<0$ and $R>1$. What is the sign of the charge density on the right?

**(c)** Evaluate $R$ and $T$ for $E=2m$, $V_0=10m$ for the Klein–Gordon particle and, from (9.2), for a Dirac particle. Interpret the difference between $R>1$ for the boson and $R<1$ for the fermion in the language of pair creation at the step.

**(d)** Before the discovery of the neutron in 1932, nuclei were thought to contain electrons. Take an electron confined within $R=5$ fm, so that its momentum is at least $p\approx1/R$. Compute $p$ and $E$ in MeV. Show that a wall of height $V_0$ reflects it totally only if $V_0$ lies within a window of width $2m_e$, and compute the transmission (9.2) for $V_0=45$ MeV and 60 MeV. Estimate how long the electron stays inside. Would smoothing the wall over $L=2$ fm help? (Use the criterion of section 9.2.)

*Answer form:* derivations for (a), (b); four numbers and an interpretation for (c); numbers and a short argument for (d).

---

## Problem 4 ★★ — The hydrogen atom according to Klein and Gordon

Schrödinger's first relativistic equation for hydrogen was the Klein–Gordon equation with the Coulomb potential energy $V=-Z\alpha/r$: $(E-V)^2\phi=(-\nabla^2+m^2)\phi$ for a stationary state of energy $E$.

**(a)** With $\phi=\frac{u(r)}{r}Y_\ell^{m_\ell}$, show that

$$
\frac{d^2u}{dr^2}+\Bigl[-\frac{\ell(\ell+1)-(Z\alpha)^2}{r^2}+\frac{2EZ\alpha}{r}-(m^2-E^2)\Bigr]u=0 .
$$

**(b)** Compare with the radial Schrödinger equation for hydrogen, $u''+[-\ell(\ell+1)/r^2+2mZ\alpha/r-\kappa_b^2]u=0$, whose bound states have $\kappa_b=mZ\alpha/(n_r+\ell+1)$ with $n_r=0,1,\dots$ Deduce without further calculation that

$$
E_{n\ell}=m\Bigl[1+\frac{(Z\alpha)^2}{(n-\delta_\ell)^2}\Bigr]^{-1/2},\qquad\delta_\ell=\ell+\tfrac12-\sqrt{(\ell+\tfrac12)^2-(Z\alpha)^2},\qquad n=n_r+\ell+1 .
$$

Here $\kappa_b$ is the decay constant of the bound state (mass dimension 1) and $n$ the principal quantum number.

**(c)** Expand to order $(Z\alpha)^4$ and compare with (8.7). For hydrogen compute the Klein–Gordon prediction for the $n=2$ splitting ($2p$ above $2s$) in GHz and its ratio to the Dirac value for $2P_{3/2}-2P_{1/2}$. (The measured splitting was known in 1926 to be about 11 GHz.)

**(d)** For what $Z$ does the Klein–Gordon $s$ state cease to exist for a point nucleus? Compare with the Dirac equation.

**(e)** The equation is nevertheless correct for a spinless particle. In pionic hydrogen (a $\pi^-$ bound to a proton) the reduced mass is $\mu=121.497$ MeV. Compute the Bohr energy of the $3p\to1s$ X-ray and the Klein–Gordon correction to the $1s$ level, in eV. The strong interaction shifts the $1s$ level by about 7 eV; is the relativistic correction negligible in extracting it?

*Answer form:* derivation; a formula; two frequencies and a ratio; a value of $Z$; two energies and a sentence.

---

## Problem 5 ★★ — Trace technology and the Mott factor

**(a)** From the Clifford algebra alone prove $\operatorname{Tr}(\not{a}\not{b})=4\,a\cdot b$ and $\gamma^\mu\not{a}\gamma_\mu=-2\not{a}$ for arbitrary four-vectors $a$, $b$.

**(b)** Show that $[\bar u(p')\gamma^\nu u(p)]^*=\bar u(p)\gamma^\nu u(p')$, and use the spin sums (6.4) and the traces (4.8) to show

$$
L^{\mu\nu}\equiv\sum_{s,s'}\bar u(p',s')\gamma^\mu u(p,s)\,\bigl[\bar u(p',s')\gamma^\nu u(p,s)\bigr]^*=4\bigl[p'^\mu p^\nu+p'^\nu p^\mu-\eta^{\mu\nu}(p\cdot p'-m^2)\bigr].
$$

**(c)** An electron scatters elastically from a fixed point charge (a static potential $A^0$), so that only $L^{00}$ enters, $E'=E$ and the angle between $\mathbf p$ and $\mathbf p'$ is $\theta$. Show that

$$
\tfrac12L^{00}=4E^2\bigl(1-v^2\sin^2\tfrac\theta2\bigr),
$$

where $v=\lvert\mathbf p\rvert/E$. A spinless particle would give $4E^2$. The extra factor multiplies the Rutherford cross-section to give the Mott cross-section.

**(d)** For electrons of kinetic energy 1.00 MeV, compute $v$ and the factor at $\theta=90^\circ$ and $180^\circ$. Explain in terms of helicity why backward scattering is suppressed as $v\to1$.

*Answer form:* proofs for (a)–(c); three numbers and a short explanation for (d).

---

## Problem 6 ★★ — The Majorana equation

**(a)** Show that every solution of the Majorana equation (6.7), $i\bar\sigma^\mu\partial_\mu\psi_L=m\,i\sigma^2\psi_L^*$, satisfies the Klein–Gordon equation $(\partial^2+m^2)\psi_L=0$. You will need $\sigma^\mu\bar\sigma^\nu\partial_\mu\partial_\nu=\partial^2$ and $\sigma^2\bar\sigma^{\mu*}\sigma^2=\sigma^\mu$; prove both.

**(b)** Show that (6.7) is not invariant under $\psi_L\to e^{i\theta}\psi_L$ unless $m=0$, and say what this implies for the electric charge of a Majorana particle.

**(c)** Verify that $\psi_M=(\psi_L,\,i\sigma^2\psi_L^*)$ satisfies $\psi_C=\psi$ with $\psi_C=-i\gamma^2\psi^*$ in the Weyl basis, and that (6.7) is the Dirac equation (5.6) for $\psi_M$.

**(d)** In neutrinoless double beta decay a neutrino emitted at one vertex with the helicity of an antineutrino must be absorbed at the other as a neutrino. The amplitude carries the wrong-helicity factor $m_\nu/2E$ of (6.6). Evaluate $(m_\nu/2E)^2$ for $m_\nu=0.1$ eV and $E=1$ MeV, and comment on why half-life limits above $10^{26}$ yr are needed to probe such masses.

*Answer form:* proofs for (a)–(c); one number and a sentence for (d).

---

## Problem 7 ★ — Helicity, chirality and leptonic decays

**(a)** Starting from (6.5), derive the weights (6.6) and show that they are $w_{L,R}=\tfrac12(1\mp v)$ with $v=p/E$.

**(b)** Repeat Worked example 3 for the charged kaon: compute $\Gamma(K\to e\nu)/\Gamma(K\to\mu\nu)$ and the speed and wrong-chirality weight of each charged lepton. The measured ratio is $2.49\times10^{-5}$.

**(c)** At the LEP collider electrons had energy 45.6 GeV. What fraction of the density of a positive-helicity electron was left-chiral? Explain why, at such energies, "helicity is conserved at a vector vertex" is a good rule.

*Answer form:* a derivation; a ratio and four numbers; one number and an explanation.

---

## Problem 8 ★★ — Dirac Landau levels: magnetars and graphene

An electron (charge $-e$) moves in a uniform magnetic field $\mathbf B=B\hat{\mathbf z}$.

**(a)** From (7.1) with $\Phi=0$ show that the upper two components of a stationary state satisfy $(E^2-m^2)\varphi=(\boldsymbol\sigma\cdot\boldsymbol\pi)^2\varphi=(\boldsymbol\pi^2+e\,\boldsymbol\sigma\cdot\mathbf B)\varphi$. Using $[\pi_x,\pi_y]=-ieB$, show that $\pi_x^2+\pi_y^2$ has the spectrum $(2\nu+1)eB$, $\nu=0,1,2,\dots$, and hence that the exact energies are

$$
E_n(p_z)=\sqrt{m^2+p_z^2+2neB},\qquad n=0,1,2,\dots
$$

State the spin degeneracy of each level and explain why the $n=0$ level is special. What value of $g$ was needed for this?

**(b)** Recover the non-relativistic Landau levels and Zeeman energy for $eB\ll m^2$. For $B=1$ T compute $eB/m_e$ in eV.

**(c)** A magnetar has a surface field of order $10^{11}$ T. Compute $B/B_c$ with $B_c=m_e^2/e$, the energy of the first excited Landau level, and the value the non-relativistic formula would give.

**(d)** For graphene, (9.6) with $\mathbf p\to\boldsymbol\pi$ gives $E_n=\pm v_F\sqrt{2\hbar eBn}$. Derive this from (a) and compute $E_1$ in meV and in kelvin at $B=10$ T. Compare with the cyclotron energy of a conventional two-dimensional electron gas in GaAs ($m^*=0.067m_e$) at the same field, and explain why the quantum Hall effect in graphene survives at room temperature. What is the significance of the $n=0$ level?

*Answer form:* derivation and formula; numbers with units for (b)–(d), with one-sentence interpretations.

---

## Problem 9 ★★★ — Breit's g-factor of a bound electron

Derive (8.9). The electron ($q=-e$) is in the $1S_{1/2}$, $m_j=+\tfrac12$ state of a hydrogen-like ion, in a weak uniform field $\mathbf B=B\hat{\mathbf z}$ with $\mathbf A=\tfrac12\mathbf B\times\mathbf r$.

**(a)** Show that the perturbation in (7.1) is $H'=\tfrac{e}{2}\,\mathbf B\cdot(\mathbf r\times\boldsymbol\alpha)$.

**(b)** The state is (8.2) with $\mathcal Y_{\frac12 0}^{\frac12}=\chi_+/\sqrt{4\pi}$ and lower angular function $-\boldsymbol\sigma\cdot\hat{\mathbf r}\,\chi_+/\sqrt{4\pi}$, where $\chi_+$ is the spin-up spinor. Show that

$$
\langle H'\rangle=-\frac{2eB}{3}\int_0^\infty r\,G(r)F(r)\,dr .
$$

You will need $[\boldsymbol\sigma\cdot\hat{\mathbf r},(\mathbf r\times\boldsymbol\sigma)_z]=2ir\,(\sigma_z-\hat r_z\,\boldsymbol\sigma\cdot\hat{\mathbf r})$; prove it.

**(c)** Defining $g$ by $\langle H'\rangle=g\mu_BBm_j$ with $\mu_B=e/2m$, obtain the first equality in (8.9). Evaluate the integral with the ground-state functions (8.8) to obtain $g=\tfrac23(1+2\gamma)$.

**(d)** Evaluate $g$ and $g-2$ for hydrogen, ${}^{12}\text{C}^{5+}$, ${}^{28}\text{Si}^{13+}$ and ${}^{118}\text{Sn}^{49+}$. At what $Z$ does the binding correction equal in magnitude the leading free-electron QED correction $\alpha/\pi$ to $g$? Use the measured $g({}^{118}\text{Sn}^{49+})=1.910\,562\,059(1)$ to find the sum of all corrections beyond the Dirac equation.

*Answer form:* derivations for (a)–(c); a table of eight numbers, a value of $Z$ and one difference for (d).

---

## Problem 10 ★★ — C and P for fermion–antifermion bound states

**(a)** Using section 10, show that a bound state of a spin-½ fermion and its antifermion with orbital angular momentum $L$ and total spin $S$ has parity $P=-(-1)^L$ and charge-conjugation eigenvalue $C=(-1)^{L+S}$. (For $C$: charge conjugation exchanges the two particles. Collect the signs from exchanging positions, spins, and the two fermion operators.)

**(b)** The photon has $C=-1$. Show that the ground state of para-positronium (${}^1S_0$) can decay to two photons and that ortho-positronium (${}^3S_1$) needs at least three.

**(c)** Positronium is hydrogen with reduced mass $m_e/2$. Compute its ground-state binding energy. Given that slow $e^+e^-$ pairs in the spin-singlet state annihilate at the rate $\Gamma=4\pi\alpha^2\lvert\psi(0)\rvert^2/m_e^2$, compute the lifetime of para-positronium in seconds. ($\lvert\psi(0)\rvert^2=1/\pi a^3$ with $a$ the positronium Bohr radius.)

**(d)** List $J^{PC}$ for all fermion–antifermion states with $L=0$ and $L=1$. Identify the entries for the $\pi^0$, the $\rho^0$ and the $J/\psi$ from the facts that $\pi^0\to\gamma\gamma$ and that the other two are produced singly in $e^+e^-$ annihilation through one virtual photon. Show that $J^{PC}=0^{--}$, $0^{+-}$ and $1^{-+}$ cannot be made from a fermion and its antifermion.

*Answer form:* short derivations; an energy and a lifetime; a table and three short arguments.

---

## Problem 11 ★★ — Computational: opening a gap in graphene

Klein tunnelling prevents a gate from switching off a graphene transistor. A gap changes this. Add a mass term to (9.6): $H=v_F\boldsymbol\sigma\cdot\mathbf p+\Delta\,\sigma_z+V(x)$, with gap $2\Delta$. At normal incidence this is (9.1) with $m\to\Delta$ and energies measured from mid-gap.

**(a)** Show analytically that for a rectangular barrier of height $V_0$ and width $D$ in the Klein regime,

$$
T=\Bigl[\cos^2(p'D)+\Bigl(\frac{1+\varrho^2}{2\varrho}\Bigr)^2\sin^2(p'D)\Bigr]^{-1},
$$

with $\varrho$ as in (9.2), and that when the energy lies at mid-gap inside the barrier ($V_0=E$),

$$
T=\Bigl[\cosh^2(\kappa_gD)+\frac{\Delta^2}{E^2-\Delta^2}\sinh^2(\kappa_gD)\Bigr]^{-1},\qquad\kappa_g=\frac{\Delta}{\hbar v_F}.
$$

**(b)** Extend `03_klein_tunnelling.py` (its solver accepts any $2\times2$ mass matrix) to compute $T$ at normal incidence for $E=82.5$ meV, $D=100$ nm, barrier $V_0=200$ meV, and gaps $2\Delta=0,20,40,60,80$ meV. Assert agreement with the first formula. Then set $V_0=E$ and find the gap for which $T=10^{-4}$.

**(c)** Explain the two results physically, using the three regimes of section 9.1.

*Answer form:* derivation; a table of five transmissions; one gap in meV; a short explanation.

---

## Problem 12 ★★★ — Computational: the size of the nucleus

The Dirac $1s$ density $\propto r^{2\gamma-2}$ is singular at a point nucleus, so heavy-atom levels are sensitive to nuclear size.

**(a)** Model the nucleus as a uniformly charged sphere of radius $R=1.2A^{1/3}$ fm: $V=-\frac{Z\alpha}{2R}\bigl(3-r^2/R^2\bigr)$ for $r<R$ and $-Z\alpha/r$ outside. Show that near $r=0$ the regular solution of (8.3) for $\kappa=-1$ is $G\propto r$, $F\propto-\tfrac13(E-m-V(0))\,r^2$.

**(b)** Modify the shooting solver of `02_dirac_hydrogen_and_heavy_atoms.py` to use this potential and starting condition, and compute the shift of the $1s$ level for ${}^{200}\text{Hg}^{79+}$ and ${}^{238}\text{U}^{91+}$ in eV. Check the modified code by recovering (8.6) when the point potential is restored.

**(c)** The non-relativistic first-order estimate is $\Delta E=\tfrac23(Z\alpha)^4m^3\langle r^2\rangle$ with $\langle r^2\rangle=\tfrac35R^2$. Evaluate it for the two ions and for hydrogen (proton rms charge radius 0.841 fm; give this one in MHz). By what factor does it fail for the heavy ions, and why?

**(d)** Compare your uranium result with the $1s$ Lamb shift of about 460 eV quoted in the Applications section. What does this imply for tests of QED in heavy ions?

*Answer form:* a short derivation; two shifts in eV; three estimates and two ratios; a short comment.

---

## Problem 13 ★★ — Computational: watching a packet meet a Klein step

Script 04 evolves free packets. Add a potential by the split-step method: $e^{-iH\,dt}\approx e^{-iV\,dt/2}\,e^{-iH_0\,dt}\,e^{-iV\,dt/2}$, where the free step is the exact one in the script and $V$ is diagonal in position.

**(a)** Use the Sauter step $V=\tfrac12V_0[1+\tanh(x/L)]$ with $m=1$. Start from the positive-energy projection of a Gaussian packet of width $8/m$ centred at $x_0=-60/m$ with mean momentum $k_0=\sqrt3\,m$ (energy $2m$), and evolve to $t=130/m$. For $V_0=5m$ and $L=0.05,0.3,1,2$ (in units of $1/m$), compute the probability to be found at $x>0$ and compare with (9.4) at $E=2m$, and with (9.4) averaged over the momentum distribution of the packet.

**(b)** Repeat for $V_0=2m$ and explain the result.

**(c)** For $V_0=5m$, $L=0.3$: compute the mean wavenumber $\langle k\rangle$ and the mean of the free Hamiltonian $\langle H_0\rangle$ in the transmitted packet. In which direction is it moving? Reconcile the signs.

*Answer form:* a table of numerical against analytic transmissions; one number for (b); two numbers and an explanation for (c).

---

## Problem 14 ★★ — Criticise

Each statement is wrong or seriously misleading. Say what is wrong and give the correct statement in two to four sentences.

**(a)** "The Klein–Gordon density can be negative, but the Dirac density $\psi^\dagger\psi$ is positive. So the Dirac equation, unlike the Klein–Gordon equation, is a consistent quantum mechanics of a single particle."

**(b)** "The velocity operator $\boldsymbol\alpha$ has eigenvalues $\pm c$. Therefore a measurement of the instantaneous velocity of an electron always gives the speed of light, and the observed slower motion is an average over zitterbewegung."

**(c)** "A left-handed electron is one whose spin points opposite to its momentum."

**(d)** "Antiparticles are holes in the Dirac sea, so every particle that has an antiparticle must obey the exclusion principle."

**(e)** "The Dirac equation predicts $g=2$. The proton has $g=5.59$, so the proton does not obey the Dirac equation and is not a spin-½ particle in the relativistic sense."

**(f)** "In the Klein paradox more current is reflected than is incident, which shows that the Dirac equation violates conservation of probability."

*Answer form:* six short paragraphs.
