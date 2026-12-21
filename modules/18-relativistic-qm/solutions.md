# Module 18 solutions: Relativistic quantum mechanics

Worked solutions to the [problems](problems.md). Equation numbers refer to the [README](README.md). Natural units unless SI units are written. Numerical answers were computed in Python with CODATA constants from `scipy.constants`; the computational problems state which script was extended and how.

---

## Problem 1 ★ — Natural units in use

**(a)** A length from an energy needs $\hbar c$: $\ell=\hbar c/mc^2$.

$$
\frac{1}{m_\pi}=\frac{197.327\ \text{MeV fm}}{139.570\ \text{MeV}}=1.414\ \text{fm},\qquad\frac{1}{m_p}=\frac{197.327}{938.272}\ \text{fm}=0.2103\ \text{fm}.
$$

The first is the range of the nuclear force (Yukawa's argument, run backwards, predicted the pion mass). The second is the scale below which a proton cannot be localised without creating pairs; it is smaller than the proton's charge radius, 0.84 fm.

**(b)** A time from an energy needs $\hbar$: $\tau=\hbar/\Gamma=6.58212\times10^{-16}\ \text{eV s}/7.80\ \text{eV}=8.44\times10^{-17}$ s. At 10 GeV, $\gamma_v=E/m=10\,000/134.98=74.09$ and $v\approx1$, so the mean decay length is $\gamma_vv\,c\tau=74.08\times2.998\times10^{8}\times8.44\times10^{-17}\ \text{m}=1.87\ \mu$m. Neutral pions decay essentially where they are made.

**(c)** $\sigma$ has mass dimension $-2$; multiply by $(\hbar c)^2$. With $s=100\ \text{GeV}^2$:

$$
\sigma=\frac{4\pi}{3\times(137.036)^2\times100}\ \text{GeV}^{-2}=2.231\times10^{-6}\ \text{GeV}^{-2}=2.231\times10^{-6}\times0.389379\ \text{mb}=0.869\ \text{nb}.
$$

(A useful form: $\sigma=86.9\ \text{nb}/s[\text{GeV}^2]$.)

**(d)** $T=2m_e/k_B=1.021998\times10^{6}\ \text{eV}/8.61733\times10^{-5}\ \text{eV K}^{-1}=1.186\times10^{10}$ K. Above roughly this temperature (in the first seconds of the universe, and in the core of a collapsing star) thermal radiation is in equilibrium with a gas of electron–positron pairs.

---

## Problem 2 ★★ — Boosts do not commute: Thomas precession

**(a)** The second transformation acts on the left: $U=e^{B}e^{A}$ with $A=-i\boldsymbol\zeta\cdot\mathbf K$ and $B=-i\,\delta\boldsymbol\zeta\cdot\mathbf K$. To second order $U=\exp\bigl(A+B+\tfrac12[B,A]\bigr)$. From (2.3),

$$
[B,A]=(-i)^2\,\delta\zeta^i\zeta^j\,[K^i,K^j]=-\delta\zeta^i\zeta^j\,(-i\epsilon^{ijk}J^k)=i\,(\delta\boldsymbol\zeta\times\boldsymbol\zeta)\cdot\mathbf J ,
$$

so

$$
U=\exp\Bigl(-i(\boldsymbol\zeta+\delta\boldsymbol\zeta)\cdot\mathbf K-i\,\delta\boldsymbol\theta\cdot\mathbf J\Bigr),\qquad\delta\boldsymbol\theta=-\tfrac12\,\delta\boldsymbol\zeta\times\boldsymbol\zeta=\tfrac12\,\boldsymbol\zeta\times\delta\boldsymbol\zeta .
$$

At this order the exponent can be split into a boost and a rotation in either order. For $\boldsymbol\zeta=\zeta_1\hat{\mathbf x}$ then $\delta\boldsymbol\zeta=\zeta_2\hat{\mathbf y}$: $\delta\boldsymbol\theta=\tfrac12\zeta_1\zeta_2\,\hat{\mathbf z}$, a rotation about $+z$ by $\tfrac12\zeta_1\zeta_2$, as quoted in section 2.1. Script 01 finds $\theta_W=2\arctan[\tanh(\zeta_1/2)\tanh(\zeta_2/2)]\to\tfrac12\zeta_1\zeta_2$ with the same sign.

**(b)** Now the small boost comes *first*: the state is $U(\boldsymbol\zeta)\,U(\delta\boldsymbol\zeta)\lvert\text{rest},\sigma\rangle$. Exchanging the roles of the two boosts in (a) changes the sign of the commutator, so

$$
U(\boldsymbol\zeta)U(\delta\boldsymbol\zeta)=U_{\rm boost}(\boldsymbol\zeta+\delta\boldsymbol\zeta)\,U_{\rm rot}(\delta\boldsymbol\theta),\qquad\delta\boldsymbol\theta=\tfrac12\,\delta\boldsymbol\zeta\times\boldsymbol\zeta=\tfrac12\,\mathbf a\times\mathbf v\,dt ,
$$

using $\boldsymbol\zeta\approx\mathbf v$ and $\delta\boldsymbol\zeta\approx\mathbf a\,dt$ for small velocities. The right-hand side is the state reached from rest by a single pure boost to the new velocity (the definition of a spin state of a moving particle in (2.9)), with the spin first rotated by $\delta\boldsymbol\theta$. So relative to the laboratory's description the spin turns at $\boldsymbol\omega_T=\tfrac12\,\mathbf a\times\mathbf v$ although no torque acts. Restoring units, rapidity is $v/c$, so $\boldsymbol\omega_T=\mathbf a\times\mathbf v/2c^2$. This is the Wigner rotation of (2.9) for an infinitesimal boost.

For a circular orbit in the $xy$ plane traversed counter-clockwise, $\mathbf v=v\,\hat{\boldsymbol\varphi}$ and $\mathbf a=-v\,\omega_{\rm orb}\,\hat{\mathbf r}$, so $\mathbf a\times\mathbf v=-v^2\omega_{\rm orb}\,\hat{\mathbf r}\times\hat{\boldsymbol\varphi}=-v^2\omega_{\rm orb}\,\hat{\mathbf z}$ and

$$
\boldsymbol\omega_T=-\tfrac12v^2\,\omega_{\rm orb}\,\hat{\mathbf z},
$$

opposite in sense to the orbital angular velocity $+\omega_{\rm orb}\hat{\mathbf z}$.

**(c)** The field of the nucleus at the electron is $\boldsymbol{\mathcal E}=(Ze/4\pi r^3)\,\mathbf r$. Then

$$
\mathbf B'=-\mathbf v\times\boldsymbol{\mathcal E}=\frac{Ze}{4\pi r^3}\,\mathbf r\times\mathbf v=\frac{Ze}{4\pi mr^3}\,\mathbf L,\qquad\boldsymbol\Omega_{\rm L}=\frac em\mathbf B'=\frac{Z\alpha}{m^2r^3}\,\mathbf L ,
$$

with $e^2/4\pi=\alpha$. (The sign of the precession: $\boldsymbol\mu=-(e/m)\mathbf S$ for $g=2$, and $\dot{\mathbf S}=\boldsymbol\mu\times\mathbf B'=(e/m)\mathbf B'\times\mathbf S$.) The acceleration is $\mathbf a=-e\boldsymbol{\mathcal E}/m=-(Z\alpha/mr^3)\,\mathbf r$, so

$$
\boldsymbol\omega_T=\tfrac12\,\mathbf a\times\mathbf v=-\frac{Z\alpha}{2mr^3}\,\mathbf r\times\mathbf v=-\frac{Z\alpha}{2m^2r^3}\,\mathbf L=-\tfrac12\boldsymbol\Omega_{\rm L}.
$$

The net precession is $\tfrac12\boldsymbol\Omega_{\rm L}=(Z\alpha/2m^2r^3)\mathbf L$, the precession generated by $H=\frac{1}{2m^2}\frac1r\frac{dV}{dr}\mathbf L\cdot\mathbf S$ with $V=-Z\alpha/r$, which is the spin–orbit term of (7.8). The Dirac equation contains the Thomas half automatically because its boosts satisfy (2.3).

**(d)** $\omega_{\rm orb}=v/r=(\alpha/2)(\alpha m/4)=\alpha^2m/8$ and $\omega_T=\tfrac12v^2\omega_{\rm orb}=\alpha^4m/64$:

$$
\hbar\omega_T=\frac{(137.036)^{-4}\times510\,999\ \text{eV}}{64}=2.264\times10^{-5}\ \text{eV},\qquad\frac{\omega_T}{2\pi}=5.475\ \text{GHz}.
$$

This is exactly half of the $2P$ fine-structure splitting $\alpha^4m/32=4.528\times10^{-5}$ eV (10.949 GHz). Without the Thomas term the predicted splitting would be twice the observed one, which is how the factor was found in 1926.

---

## Problem 3 ★★ — The Klein step for bosons, and electrons inside nuclei

**(a)** Write the equation as $-\ddot\phi-2iV\dot\phi+V^2\phi=-\partial_x^2\phi+m^2\phi$ (for time-independent $V$). Multiply by $\phi^*$ and subtract the complex conjugate equation multiplied by $\phi$:

$$
-(\phi^*\ddot\phi-\phi\ddot\phi^*)-2iV(\phi^*\dot\phi+\phi\dot\phi^*)=-(\phi^*\partial_x^2\phi-\phi\,\partial_x^2\phi^*).
$$

The left side is $-\partial_t\bigl[\phi^*\dot\phi-\phi\dot\phi^*+2iV\lvert\phi\rvert^2\bigr]$ and the right side $-\partial_x\bigl[\phi^*\partial_x\phi-\phi\,\partial_x\phi^*\bigr]$. Multiplying by $-i$ gives $\partial_t\rho+\partial_xj=0$ with

$$
\rho=i(\phi^*\dot\phi-\phi\dot\phi^*)-2V\lvert\phi\rvert^2,\qquad j=-i(\phi^*\partial_x\phi-\phi\,\partial_x\phi^*).
$$

For $\phi\propto e^{-iEt}$, $i(\phi^*\dot\phi-\phi\dot\phi^*)=2E\lvert\phi\rvert^2$, so $\rho=2(E-V)\lvert\phi\rvert^2$. This is the gauge-covariant replacement $i\partial_t\to i\partial_t-V$ in (3.2).

**(b)** $\phi=e^{ipx}+r\,e^{-ipx}$ for $x<0$ and $t\,e^{ip'x}$ for $x>0$, with $p=\sqrt{E^2-m^2}$ and $p'^2=(E-V_0)^2-m^2$. Continuity of $\phi$ and $\partial_x\phi$: $1+r=t$, $p(1-r)=p't$, so

$$
t=\frac{2p}{p+p'},\qquad r=\frac{p-p'}{p+p'} .
$$

A wave $e^{ikx}$ has $j=2k$. The incident, reflected and transmitted currents are $2p$, $-2p\lvert r\rvert^2$ and $2p'\lvert t\rvert^2$:

$$
R=\Bigl(\frac{p-p'}{p+p'}\Bigr)^2,\qquad T=\frac{4pp'}{(p+p')^2},\qquad R+T=1 .
$$

In the Klein regime $p'$ is real, and the group velocity inside is $\partial E/\partial p'=p'/(E-V_0)$, negative for $p'>0$. The outgoing wave therefore has $p'=-\sqrt{(V_0-E)^2-m^2}<0$. Then $T<0$ and $R=1-T>1$. The density on the right is $\rho=2(E-V_0)\lvert t\rvert^2<0$: negative charge density moving to the right is a negative current, consistent with $T<0$.

**(c)** $E=2m$, $V_0=10m$: $p=\sqrt3\,m=1.732m$, $p'=-\sqrt{63}\,m=-7.937m$.

- Klein–Gordon: $T=4(1.732)(-7.937)/(1.732-7.937)^2=-1.428$, $R=2.428$.
- Dirac: $\varrho=\frac{p'}{p}\frac{E+m}{E-V_0+m}=\frac{-7.937}{1.732}\times\frac{3}{-7}=1.964$, so $T=4\varrho/(1+\varrho)^2=0.894$ and $R=0.106$.

*Interpretation.* In the field theory the step is unstable: each mode in the energy window $m<E<V_0-m$ emits particle–antiparticle pairs spontaneously, the particle to the left and the antiparticle to the right, with mean number $\lvert T\rvert$ per mode. The one-particle coefficients describe how an incident particle changes that. For a boson the incident particle *stimulates* emission into its own mode: the outgoing flux on the left exceeds the incident flux, $R=1+\lvert T\rvert>1$, and the antiparticles going right carry the opposite charge, $T<0$. For a fermion the incident particle *blocks* emission into its mode by the exclusion principle: with the mode occupied exactly one electron leaves to the left, so relative to the spontaneous background $T$ the incident electron adds only $R=1-T<1$. Both are statements about many-particle states that the one-particle equation can only hint at.

**(d)** $p\approx1/R=197.327/5\ \text{MeV}=39.5$ MeV and $E=\sqrt{p^2+m_e^2}=39.5$ MeV: ultra-relativistic, and forty times the energy of electrons observed in $\beta$ decay. From section 9.1 a wall reflects totally only for $E-m_e<V_0<E+m_e$, that is $38.96<V_0<39.98$ MeV, a window of width $2m_e=1.02$ MeV. Any lower and the electron passes over; any higher and it is in the Klein regime. From (9.2), with $p'=-\sqrt{(V_0-E)^2-m_e^2}$:

| $V_0$ (MeV) | $\lvert p'\rvert$ (MeV) | $\varrho$ | $T$ |
|---|---|---|---|
| 45 | 5.51 | 1.111 | 0.9972 |
| 60 | 20.52 | 1.039 | 0.9996 |

The electron reaches a wall every $2R/c=3.3\times10^{-23}$ s and passes it with probability close to one: it is gone in about $10^{-23}$ s. Smoothing does not help. By section 9.2, Klein tunnelling is suppressed only if the rise of $2m_e$ takes much more than a Compton wavelength, 386 fm; a wall of thickness 2 fm is $0.005/m_e$ and (9.4) gives $T=0.9970$ for $V_0=45$ MeV. A potential cannot hold an electron in a nucleus. (The actual Coulomb potential energy of an electron at the surface of a lead nucleus is about $-17$ MeV, less than the required kinetic energy in any case.) Electrons emitted in $\beta$ decay are created in the decay, which needs a theory in which particle number changes.

---

## Problem 4 ★★ — The hydrogen atom according to Klein and Gordon

**(a)** $(E+Z\alpha/r)^2\phi=(-\nabla^2+m^2)\phi$ gives $\nabla^2\phi+\bigl[E^2-m^2+2EZ\alpha/r+(Z\alpha)^2/r^2\bigr]\phi=0$. With $\phi=(u/r)Y_\ell^{m_\ell}$, $\nabla^2\phi=\bigl[u''-\ell(\ell+1)u/r^2\bigr]Y/r$, so

$$
u''+\Bigl[-\frac{\ell(\ell+1)-(Z\alpha)^2}{r^2}+\frac{2EZ\alpha}{r}-(m^2-E^2)\Bigr]u=0 .
$$

**(b)** This is the Schrödinger radial equation with three substitutions: $\ell(\ell+1)\to\lambda(\lambda+1)\equiv\ell(\ell+1)-(Z\alpha)^2$, $mZ\alpha\to EZ\alpha$, and $\kappa_b^2\to m^2-E^2$. The first gives

$$
\lambda=-\tfrac12+\sqrt{(\ell+\tfrac12)^2-(Z\alpha)^2}
$$

(the root that keeps $u\propto r^{\lambda+1}$ regular and reduces to $\ell$ when $Z\alpha\to0$). The series solution of Module 06 never used the fact that $\ell$ is an integer, only that the power series in $r$ terminates, which gives $\kappa_b=mZ\alpha/(n_r+\ell+1)$ with integer $n_r$. Hence here

$$
\sqrt{m^2-E^2}=\frac{EZ\alpha}{n_r+\lambda+1}=\frac{EZ\alpha}{n-\delta_\ell},\qquad\delta_\ell=\ell-\lambda=\ell+\tfrac12-\sqrt{(\ell+\tfrac12)^2-(Z\alpha)^2},
$$

and solving, $E_{n\ell}=m\bigl[1+(Z\alpha)^2/(n-\delta_\ell)^2\bigr]^{-1/2}$. It is the Dirac formula (8.6) with $j+\tfrac12$ replaced by $\ell+\tfrac12$.

**(c)** The expansion is therefore (8.7) with the same replacement:

$$
E_{n\ell}=m-\frac{(Z\alpha)^2m}{2n^2}-\frac{(Z\alpha)^4m}{2n^4}\Bigl[\frac{n}{\ell+\frac12}-\frac34\Bigr]+\dots
$$

For $n=2$ the bracket is $4-\tfrac34=\tfrac{13}{4}$ for $2s$ and $\tfrac43-\tfrac34=\tfrac{7}{12}$ for $2p$, so

$$
E_{2p}-E_{2s}=\frac{\alpha^4m}{32}\Bigl(\frac{13}{4}-\frac{7}{12}\Bigr)=\frac{\alpha^4m}{12}=1.2075\times10^{-4}\ \text{eV}=29.20\ \text{GHz}.
$$

The Dirac value is $\alpha^4m/32=10.95$ GHz. The ratio is $8/3$. The order-$(Z\alpha)^4$ term here is exactly the expectation value of the relativistic kinetic correction $-\mathbf p^4/8m^3$ of Module 06, equation (6.2), which has the same bracket $n/(\ell+\tfrac12)-\tfrac34$. So to this order the Klein–Gordon equation contains the kinetic correction and nothing else: no spin–orbit coupling, and no Darwin term either, since a spinless particle has none at order $1/m^2$. The kinetic term alone spreads the $n=2$ levels 2.7 times too widely. This is why Schrödinger set it aside.

**(d)** $\delta_\ell$ is real only for $Z\alpha\le\ell+\tfrac12$. For $\ell=0$ this is $Z\le137.036/2=68.5$: the $s$ states of a point nucleus cease to exist at $Z=69$. In the Dirac equation the condition is $Z\alpha\le j+\tfrac12=1$, $Z\le137$. The attractive $-(Z\alpha)^2/r^2$ term causes "fall to the centre" when it exceeds the centrifugal barrier, and spin doubles the critical charge.

**(e)** The pionic Rydberg is $\alpha^2\mu/2=121.497\times10^{6}\ \text{eV}/(2\times137.036^2)=3234.9$ eV. The $3p\to1s$ line has Bohr energy $\tfrac89\times3234.9=2875.5$ eV. The correction to $1s$ is

$$
\Delta E_{1s}=-\frac{\alpha^4\mu}{2}\Bigl[\frac{1}{1/2}-\frac34\Bigr]=-\frac58\alpha^4\mu=-0.215\ \text{eV}
$$

(the exact formula gives $-0.2154$ eV), which raises the X-ray energy by 0.21 eV; the correction to $3p$, $-\tfrac{\alpha^4\mu}{2\times81}\bigl[\tfrac{3}{3/2}-\tfrac34\bigr]=-0.0027$ eV, is eighty times smaller. This is 3% of the strong-interaction shift of about 7 eV. Since that shift is measured to better than 1%, the relativistic correction must be included, along with a larger vacuum-polarisation correction of about 3 eV. For a spinless particle the Klein–Gordon equation is the right starting point.

---

## Problem 5 ★★ — Trace technology and the Mott factor

**(a)** $\operatorname{Tr}(\not{a}\not{b})=a_\mu b_\nu\operatorname{Tr}(\gamma^\mu\gamma^\nu)$. By cyclicity $\operatorname{Tr}(\gamma^\mu\gamma^\nu)=\tfrac12\operatorname{Tr}\{\gamma^\mu,\gamma^\nu\}=\eta^{\mu\nu}\operatorname{Tr}\mathbb 1=4\eta^{\mu\nu}$, so $\operatorname{Tr}(\not{a}\not{b})=4a\cdot b$.

For the contraction, first $\gamma^\mu\gamma_\mu=\tfrac12\eta_{\mu\nu}\{\gamma^\mu,\gamma^\nu\}=\eta_{\mu\nu}\eta^{\mu\nu}=4$. Then, moving $\gamma^\mu$ through $\gamma^\nu$ with $\gamma^\mu\gamma^\nu=2\eta^{\mu\nu}-\gamma^\nu\gamma^\mu$,

$$
\gamma^\mu\not{a}\gamma_\mu=a_\nu\bigl(2\eta^{\mu\nu}-\gamma^\nu\gamma^\mu\bigr)\gamma_\mu=2\not{a}-4\not{a}=-2\not{a}.
$$

**(b)** $\bar u'\gamma^\nu u$ is a number, so its complex conjugate is its Hermitian conjugate: $(u'^\dagger\gamma^0\gamma^\nu u)^\dagger=u^\dagger\gamma^{\nu\dagger}\gamma^0u'=u^\dagger\gamma^0(\gamma^0\gamma^{\nu\dagger}\gamma^0)u'=\bar u\gamma^\nu u'$, using $\gamma^0\gamma^{\nu\dagger}\gamma^0=\gamma^\nu$. Then, writing spinor indices,

$$
L^{\mu\nu}=\sum_{s,s'}\bar u'_a\gamma^\mu_{ab}u_b\,\bar u_c\gamma^\nu_{cd}u'_d=\Bigl(\sum_{s'}u'_d\bar u'_a\Bigr)\gamma^\mu_{ab}\Bigl(\sum_su_b\bar u_c\Bigr)\gamma^\nu_{cd}=\operatorname{Tr}\bigl[(\not{p}'+m)\gamma^\mu(\not{p}+m)\gamma^\nu\bigr].
$$

Terms with three gamma matrices vanish. From (4.8),

$$
\operatorname{Tr}(\not{p}'\gamma^\mu\not{p}\gamma^\nu)=4\bigl(p'^\mu p^\nu-\eta^{\mu\nu}p\cdot p'+p'^\nu p^\mu\bigr),\qquad m^2\operatorname{Tr}(\gamma^\mu\gamma^\nu)=4m^2\eta^{\mu\nu},
$$

and the sum is the stated result. (Checked numerically for random momenta to $10^{-15}$.)

**(c)** $L^{00}=4\bigl[2EE'-(EE'-\mathbf p\cdot\mathbf p')+m^2\bigr]=4\bigl[EE'+\mathbf p\cdot\mathbf p'+m^2\bigr]$. With $E'=E$, $\mathbf p\cdot\mathbf p'=p^2\cos\theta$ and $m^2=E^2-p^2$:

$$
L^{00}=4\bigl[2E^2-p^2(1-\cos\theta)\bigr]=8E^2\bigl[1-v^2\sin^2\tfrac\theta2\bigr].
$$

Averaging over the two initial spins gives $\tfrac12L^{00}=4E^2(1-v^2\sin^2\tfrac\theta2)$. For a spinless particle the vertex factor is $(p+p')^0=2E$, squared: $4E^2$.

**(d)** $E=1.511$ MeV, $v^2=1-(0.511/1.511)^2=0.8856$, $v=0.941$. The factor is $1-v^2/2=0.557$ at $90^\circ$ and $1-v^2=0.114$ at $180^\circ$ (which is $1/\gamma_v^2$).

A static potential couples to $\bar\psi\gamma^0\psi=\psi_L^\dagger\psi_L+\psi_R^\dagger\psi_R$ (section 5.3), which does not mix chiralities. As $v\to1$ chirality and helicity coincide, so helicity is conserved. Backward scattering reverses the momentum, so conserving helicity requires reversing the spin. But the potential is spherically symmetric and the target has no spin, so the component of angular momentum along the beam axis, which is purely spin for motion along that axis, must be conserved. The two requirements conflict and the amplitude vanishes, up to the wrong-chirality admixture of amplitude $\sim m/E$: hence the factor $1-v^2=m^2/E^2$.

---

## Problem 6 ★★ — The Majorana equation

**(a)** *First identity.* $\partial_\mu\partial_\nu$ is symmetric, so only $\tfrac12(\sigma^\mu\bar\sigma^\nu+\sigma^\nu\bar\sigma^\mu)$ matters. For $\mu=\nu=0$ it is $\mathbb 1$; for $\mu=0$, $\nu=i$ it is $\tfrac12(-\sigma^i+\sigma^i)=0$; for $\mu=i$, $\nu=j$ it is $-\tfrac12\{\sigma^i,\sigma^j\}=-\delta^{ij}$. So it equals $\eta^{\mu\nu}$ and $\sigma^\mu\bar\sigma^\nu\partial_\mu\partial_\nu=\partial^2$.

*Second identity.* $\bar\sigma^{\mu*}=(\mathbb 1,-\boldsymbol\sigma^*)$, and $\sigma^2\boldsymbol\sigma^*\sigma^2=-\boldsymbol\sigma$ (check: $\sigma^1$, $\sigma^3$ are real and anticommute with $\sigma^2$; $\sigma^{2*}=-\sigma^2$). So $\sigma^2\bar\sigma^{\mu*}\sigma^2=(\mathbb 1,\boldsymbol\sigma)=\sigma^\mu$.

*Now the equation.* Complex-conjugate (6.7), noting that $i\sigma^2$ is a real matrix:

$$
-i\,\bar\sigma^{\mu*}\partial_\mu\psi_L^*=m\,i\sigma^2\psi_L .
$$

Multiply on the left by $\sigma^2$ and insert $(\sigma^2)^2=1$: $-i\,(\sigma^2\bar\sigma^{\mu*}\sigma^2)\,\partial_\mu(\sigma^2\psi_L^*)=im\,\psi_L$, that is

$$
\sigma^\mu\partial_\mu\bigl(\sigma^2\psi_L^*\bigr)=-m\,\psi_L .
\tag{$*$}
$$

Apply $i\sigma^\nu\partial_\nu$ to (6.7). The left side becomes $i\sigma^\nu\partial_\nu\,i\bar\sigma^\mu\partial_\mu\psi_L=-\partial^2\psi_L$. The right side becomes $m\,i\cdot i\,\sigma^\nu\partial_\nu(\sigma^2\psi_L^*)=-m(-m\psi_L)=m^2\psi_L$ by ($*$). Hence $(\partial^2+m^2)\psi_L=0$: each component describes a particle of mass $m$.

**(b)** Under $\psi_L\to e^{i\theta}\psi_L$ the left side of (6.7) acquires $e^{i\theta}$ and the right side $e^{-i\theta}$. The equation is unchanged only if $e^{2i\theta}=1$ or $m=0$. A conserved charge is the generator of such a phase symmetry (Module 10), and coupling to the electromagnetic field requires the symmetry to hold for arbitrary $\theta(x)$. So a massive Majorana particle carries no electric charge and no conserved lepton number; only a sign, $\psi_L\to-\psi_L$, survives.

**(c)** In the Weyl basis $\gamma^2=\begin{pmatrix}0&\sigma^2\\-\sigma^2&0\end{pmatrix}$. With $\psi_M^*=(\psi_L^*,\,i\sigma^2\psi_L)$:

$$
-i\gamma^2\psi_M^*=-i\begin{pmatrix}\sigma^2\,i\sigma^2\psi_L\\-\sigma^2\psi_L^*\end{pmatrix}=\begin{pmatrix}\psi_L\\i\sigma^2\psi_L^*\end{pmatrix}=\psi_M .
$$

With $\psi_R\equiv i\sigma^2\psi_L^*$, the first of (5.6) is (6.7) itself. The second, $i\sigma^\mu\partial_\mu\psi_R=m\psi_L$, reads $-\sigma^\mu\partial_\mu(\sigma^2\psi_L^*)=m\psi_L$, which is ($*$). So $\psi_M$ obeys the Dirac equation, with half the independent components.

**(d)** $(m_\nu/2E)^2=(0.1/2\times10^{6})^2=2.5\times10^{-15}$. The decay rate is proportional to the square of the (effective) Majorana mass and is suppressed by a factor of this order relative to what a second-order weak process with an unsuppressed neutrino exchange would give. That is why the observable is a half-life of $10^{26}$ years or more, about $10^{16}$ times the age of the universe, and why detectors need of order a tonne of isotope ($4\times10^{27}$ nuclei per tonne of ${}^{136}\text{Xe}$ give about 30 decays per year at a half-life of $10^{26}$ yr). Because the rate goes as $m^2$, halving the mass limit requires four times the half-life sensitivity.

---

## Problem 7 ★ — Helicity, chirality and leptonic decays

**(a)** In the Weyl basis the upper block is $\psi_L$ and the lower $\psi_R$. For $u_{h=+\frac12}$ in (6.5), $u^\dagger P_Lu=(E-p)\xi_+^\dagger\xi_+=E-p$ and $u^\dagger P_Ru=E+p$, with total $u^\dagger u=2E$. So $w_L=(E-p)/2E=\tfrac12(1-v)$ and $w_R=\tfrac12(1+v)$. For $E\gg m$, $E-p=m^2/(E+p)\approx m^2/2E$ and $w_L\approx m^2/4E^2$.

**(b)** The argument of Worked example 3 is unchanged with $m_\pi\to m_K$:

$$
\frac{\Gamma(K\to e\nu)}{\Gamma(K\to\mu\nu)}=\frac{m_e^2}{m_\mu^2}\Bigl(\frac{m_K^2-m_e^2}{m_K^2-m_\mu^2}\Bigr)^2=2.339\times10^{-5}\times(1.0480)^2=2.569\times10^{-5}.
$$

In the kaon rest frame $v_\ell=p/E_\ell=(m_K^2-m_\ell^2)/(m_K^2+m_\ell^2)$ and the wrong-chirality weight is $\tfrac12(1-v_\ell)=m_\ell^2/(m_K^2+m_\ell^2)$:

| Lepton | $v$ | $w_L$ of the positive-helicity state |
|---|---|---|
| $e$ | 0.999 997 9 | $1.07\times10^{-6}$ |
| $\mu$ | 0.9124 | 0.0438 |

The measured ratio $2.49\times10^{-5}$ is 3% below the lowest-order value; the difference is radiative. The kaon is heavier than the pion, both leptons are faster, and the phase-space factor is closer to one, so the ratio is closer to the bare $m_e^2/m_\mu^2$.

**(c)** $w_L=m^2/4E^2=(0.511\times10^{-3}/(2\times45.6))^2=3.1\times10^{-11}$. Vector and axial-vector couplings ($\bar\psi\gamma^\mu\psi$ and $\bar\psi\gamma^\mu\gamma^5\psi$) connect $\psi_L$ to $\psi_L$ and $\psi_R$ to $\psi_R$ only (table in section 5.3). Since a helicity eigenstate at this energy is a chirality eigenstate up to an amplitude $m/2E=5.6\times10^{-6}$, the helicity of the electron line is preserved at every photon or $Z$ vertex to that accuracy. This is why only two of the four helicity combinations of $e^+e^-$ annihilate.

---

## Problem 8 ★★ — Dirac Landau levels: magnetars and graphene

**(a)** With $\psi=e^{-iEt}(\varphi,\chi)$ in the Dirac basis and $\Phi=0$, (7.1) gives $(E-m)\varphi=\boldsymbol\sigma\cdot\boldsymbol\pi\,\chi$ and $(E+m)\chi=\boldsymbol\sigma\cdot\boldsymbol\pi\,\varphi$. Eliminating $\chi$: $(E^2-m^2)\varphi=(\boldsymbol\sigma\cdot\boldsymbol\pi)^2\varphi$. From section 7.1, $(\boldsymbol\sigma\cdot\boldsymbol\pi)^2=\boldsymbol\pi^2-q\,\boldsymbol\sigma\cdot\mathbf B=\boldsymbol\pi^2+e\,\boldsymbol\sigma\cdot\mathbf B$ for $q=-e$.

With $[\pi_x,\pi_y]=iqB=-ieB$, define $a=(\pi_x-i\pi_y)/\sqrt{2eB}$. Then $[a,a^\dagger]=\frac{1}{2eB}\bigl(i[\pi_x,\pi_y]-i[\pi_y,\pi_x]\bigr)=1$ and $\pi_x^2+\pi_y^2=2eB(a^\dagger a+\tfrac12)$, with spectrum $(2\nu+1)eB$. $\pi_z=p_z$ commutes with everything. So with $\sigma_z=s=\pm1$,

$$
E^2=m^2+p_z^2+(2\nu+1+s)\,eB=m^2+p_z^2+2n\,eB,\qquad n=\nu+\tfrac12(1+s)=0,1,2,\dots
$$

Each $n\ge1$ arises twice, from $(\nu,s)=(n,-1)$ and $(n-1,+1)$; $n=0$ arises once, from $\nu=0$, $s=-1$ (spin antiparallel to $\mathbf B$, moment parallel). Each also has the orbital Landau degeneracy $eB/2\pi$ per unit area. The $n=0$ level has $E=\sqrt{m^2+p_z^2}$, independent of $B$: the zero-point energy of the orbit, $\tfrac12\omega_c$, is cancelled exactly by the spin energy $-\tfrac12\cdot\tfrac g2\omega_c$. Both the cancellation and the pairing of levels require $g=2$ exactly, which is what minimal coupling gives.

**(b)** For $eB,p_z^2\ll m^2$: $E\approx m+p_z^2/2m+n\,eB/m=m+p_z^2/2m+(\nu+\tfrac12)\omega_c+\tfrac s2\omega_c$ with $\omega_c=eB/m$: Landau levels plus the Zeeman energy $2\mu_BB\,s/2$. For 1 T, $eB/m_e=59.157\ \text{eV}^2/510\,999\ \text{eV}=1.158\times10^{-4}$ eV ($=2\mu_BB$, or 28.0 GHz).

**(c)** $eB=59.157\times10^{11}\ \text{eV}^2=5.916\ \text{MeV}^2$, and $B/B_c=eB/m_e^2=5.916/0.2611=22.7$. The first excited level at $p_z=0$ is $E_1=\sqrt{m_e^2+2eB}=\sqrt{0.261+11.83}\ \text{MeV}=3.48$ MeV, 2.97 MeV above the ground level. The non-relativistic formula would give $eB/m_e=11.6$ MeV, too large by a factor of four. In such a field electrons are confined to the $n=0$ level up to MeV energies and move essentially in one dimension along the field lines, which determines the opacity and the X-ray spectra of these stars.

**(d)** For graphene $H=v_F\boldsymbol\sigma\cdot\boldsymbol\pi$ in two dimensions, so $E^2=v_F^2(\boldsymbol\sigma\cdot\boldsymbol\pi)^2=v_F^2(\pi_x^2+\pi_y^2+e\hbar B\sigma_z)=2\hbar eBv_F^2\,n$, which is (a) with $m=0$, $p_z=0$, $c\to v_F$: $E_n=\pm v_F\sqrt{2\hbar eBn}$. The magnetic length is $\ell_B=\sqrt{\hbar/eB}=8.11$ nm at 10 T, and

$$
E_1=\hbar v_F\,\frac{\sqrt2}{\ell_B}=658.2\ \text{meV nm}\times\frac{1.4142}{8.113\ \text{nm}}=114.7\ \text{meV}=1331\ \text{K}.
$$

For GaAs, $\hbar\omega_c=\hbar eB/m^*=1.158\ \text{meV}/0.067=17.3$ meV $=200$ K. At 300 K, $k_BT=25.9$ meV: the graphene gap is 4.4 $k_BT$ at 10 T and 9.4 $k_BT$ at 45 T (where $E_1=243$ meV), while the GaAs gap is below $k_BT$. The $\sqrt B$ law, a consequence of the linear dispersion, makes the first gap large; the quantum Hall effect was observed in graphene at room temperature in 2007 in fields of tens of tesla.

The $n=0$ level lies at zero energy, shared equally between the electron and hole bands, and exists for any $B$. It is the level whose orbital zero-point energy is cancelled by the pseudospin term. It makes the Hall conductance $\sigma_{xy}=\pm(4e^2/h)(n+\tfrac12)$, half-integer in units of the fourfold degeneracy, which was the experimental proof in 2005 that graphene's carriers obey the Dirac equation.

---

## Problem 9 ★★★ — Breit's g-factor of a bound electron

**(a)** In (7.1), $\boldsymbol\alpha\cdot(\mathbf p-q\mathbf A)$ with $q=-e$ contains $H'=e\,\boldsymbol\alpha\cdot\mathbf A=\tfrac e2\,\boldsymbol\alpha\cdot(\mathbf B\times\mathbf r)=\tfrac e2\,\mathbf B\cdot(\mathbf r\times\boldsymbol\alpha)$, by the cyclic property of the triple product. There is no separate spin term: in the four-component theory the whole magnetic interaction is this one operator, which is odd (it connects large and small components).

**(b)** *The commutator.* $(\mathbf r\times\boldsymbol\sigma)_z=\epsilon_{zbc}r_b\sigma_c$ and $[\sigma_a,\sigma_c]=2i\epsilon_{acd}\sigma_d$, so

$$
[\boldsymbol\sigma\cdot\hat{\mathbf r},(\mathbf r\times\boldsymbol\sigma)_z]=2i\,\hat r_ar_b\,\epsilon_{zbc}\epsilon_{acd}\,\sigma_d=2i\,\hat r_ar_b\bigl(\delta_{zd}\delta_{ab}-\delta_{za}\delta_{bd}\bigr)\sigma_d=2ir\bigl(\sigma_z-\hat r_z\,\boldsymbol\sigma\cdot\hat{\mathbf r}\bigr),
$$

using $\epsilon_{zbc}\epsilon_{acd}=\epsilon_{czb}\epsilon_{cda}=\delta_{zd}\delta_{ba}-\delta_{za}\delta_{bd}$.

*The matrix element.* The state is

$$
\psi=\frac{1}{r\sqrt{4\pi}}\begin{pmatrix}G\,\chi_+\\-iF\,\boldsymbol\sigma\cdot\hat{\mathbf r}\,\chi_+\end{pmatrix},\qquad(\mathbf r\times\boldsymbol\alpha)_z=\begin{pmatrix}0&(\mathbf r\times\boldsymbol\sigma)_z\\(\mathbf r\times\boldsymbol\sigma)_z&0\end{pmatrix}.
$$

Then

$$
\psi^\dagger(\mathbf r\times\boldsymbol\alpha)_z\psi=\frac{GF}{4\pi r^2}\Bigl[-i\,\chi_+^\dagger(\mathbf r\times\boldsymbol\sigma)_z\,\boldsymbol\sigma\cdot\hat{\mathbf r}\,\chi_++i\,\chi_+^\dagger\,\boldsymbol\sigma\cdot\hat{\mathbf r}\,(\mathbf r\times\boldsymbol\sigma)_z\chi_+\Bigr]=\frac{i\,GF}{4\pi r^2}\,\chi_+^\dagger\bigl[\boldsymbol\sigma\cdot\hat{\mathbf r},(\mathbf r\times\boldsymbol\sigma)_z\bigr]\chi_+ .
$$

With the commutator and $\chi_+^\dagger\sigma_z\chi_+=1$, $\chi_+^\dagger\boldsymbol\sigma\cdot\hat{\mathbf r}\chi_+=\hat r_z=\cos\theta$, this is $-\frac{2GF}{4\pi r}\sin^2\theta$. Integrating over $r^2dr\,d\Omega$ with $\int\sin^2\theta\,d\Omega=8\pi/3$:

$$
\langle(\mathbf r\times\boldsymbol\alpha)_z\rangle=-\frac43\int_0^\infty rGF\,dr,\qquad\langle H'\rangle=\frac{eB}{2}\Bigl(-\frac43\Bigr)\int_0^\infty rGF\,dr=-\frac{2eB}{3}\int_0^\infty rGF\,dr .
$$

**(c)** Setting this equal to $g\mu_BBm_j=g\,\frac{e}{2m}B\cdot\frac12$ gives $g=-\frac{8m}{3}\int_0^\infty rGF\,dr$.

For the ground state, $F=-\sqrt{(1-\gamma)/(1+\gamma)}\,G$ and $G^2\propto r^{2\gamma}e^{-2Z\alpha mr}$. Normalisation $\int(G^2+F^2)dr=1$ gives $\int G^2dr=\tfrac12(1+\gamma)$. The mean of $r$ in the distribution $r^{2\gamma}e^{-2\lambda r}$ is $\Gamma(2\gamma+2)/[2\lambda\,\Gamma(2\gamma+1)]=(2\gamma+1)/2\lambda$ with $\lambda=Z\alpha m$. So

$$
\int_0^\infty rGF\,dr=-\sqrt{\frac{1-\gamma}{1+\gamma}}\cdot\frac{1+\gamma}{2}\cdot\frac{2\gamma+1}{2Z\alpha m}=-\frac{\sqrt{1-\gamma^2}\,(2\gamma+1)}{4Z\alpha m}=-\frac{2\gamma+1}{4m},
$$

since $\sqrt{1-\gamma^2}=Z\alpha$. Therefore $g=\tfrac23(1+2\gamma)=\tfrac23\bigl(1+2\sqrt{1-(Z\alpha)^2}\bigr)$. For $Z\alpha\to0$, $g\to2$: the free value is recovered from an operator that only connects large to small components, because the small component is $\sim(\boldsymbol\sigma\cdot\mathbf p/2m)$ times the large one. Script 02 confirms the integral by quadrature.

**(d)**

| Ion | $Z\alpha$ | $g$ from (8.9) | $g-2$ | $-\tfrac23(Z\alpha)^2$ |
|---|---|---|---|---|
| H | 0.00730 | 1.999 964 50 | $-3.550\times10^{-5}$ | $-3.550\times10^{-5}$ |
| ${}^{12}\text{C}^{5+}$ | 0.0438 | 1.998 721 35 | $-1.2786\times10^{-3}$ | $-1.2780\times10^{-3}$ |
| ${}^{28}\text{Si}^{13+}$ | 0.1022 | 1.993 023 57 | $-6.976\times10^{-3}$ | $-6.958\times10^{-3}$ |
| ${}^{118}\text{Sn}^{49+}$ | 0.3649 | 1.908 079 21 | $-9.192\times10^{-2}$ | $-8.875\times10^{-2}$ |

The binding correction equals $\alpha/\pi=2.323\times10^{-3}$ in magnitude when $\tfrac23(Z\alpha)^2=\alpha/\pi$, that is $Z=\sqrt{3/2\pi\alpha}=8.1$: oxygen. Below it the QED correction dominates the departure from 2; above it binding does.

For tin, measured minus Dirac is $1.910\,562\,06-1.908\,079\,21=0.002\,482\,85$. This is the sum of QED, nuclear-size and nuclear-recoil corrections. It exceeds the free-electron $\alpha/\pi$ by 7%: the bound-state QED correction is itself modified by the strong field, which is what the experiment tests.

---

## Problem 10 ★★ — C and P for fermion–antifermion bound states

**(a)** *Parity.* The orbital wavefunction contributes $(-1)^L$. From section 10, $\gamma^0u(\tilde p)=+u(p)$ and $\gamma^0v(\tilde p)=-v(p)$: the fermion and antifermion have opposite intrinsic parities, with product $-1$. So $P=-(-1)^L$.

*Charge conjugation.* Write the state as $\sum\Psi(\mathbf x_1s_1;\mathbf x_2s_2)\,b^\dagger(\mathbf x_1s_1)\,d^\dagger(\mathbf x_2s_2)\lvert0\rangle$ with $b^\dagger$ creating the fermion and $d^\dagger$ the antifermion. C exchanges $b^\dagger\leftrightarrow d^\dagger$. To restore the original form, (i) reorder the two operators, giving $-1$ because they anticommute; (ii) relabel $1\leftrightarrow2$, which exchanges the arguments of $\Psi$. Exchanging positions gives $(-1)^L$; exchanging spins gives $+1$ for the symmetric triplet and $-1$ for the singlet, $(-1)^{S+1}$. Altogether $C=(-1)(-1)^L(-1)^{S+1}=(-1)^{L+S}$.

**(b)** A state of $n$ photons has $C=(-1)^n$, and electromagnetism conserves C. ${}^1S_0$: $C=(-1)^{0+0}=+1$, so $n$ is even; two photons are allowed. ${}^3S_1$: $C=(-1)^{0+1}=-1$, so $n$ is odd; one photon is excluded by energy–momentum conservation (a single photon cannot have the invariant mass $2m_e$), leaving three. Each extra photon costs a factor of order $\alpha$ in rate, which is why ortho-positronium lives about a thousand times longer.

**(c)** Binding energy: $\tfrac12\alpha^2\mu$ with $\mu=m_e/2$, so $\alpha^2m_e/4=6.803$ eV, half the Rydberg. The Bohr radius is $a=1/\alpha\mu=2/\alpha m_e$, so $\lvert\psi(0)\rvert^2=\alpha^3m_e^3/8\pi$ and

$$
\Gamma=\frac{4\pi\alpha^2}{m_e^2}\cdot\frac{\alpha^3m_e^3}{8\pi}=\frac{\alpha^5m_e}{2},\qquad\tau=\frac{2\hbar}{\alpha^5m_ec^2}=\frac{2\times6.58212\times10^{-16}\ \text{eV s}}{(137.036)^{-5}\times510\,999\ \text{eV}}=1.245\times10^{-10}\ \text{s}.
$$

The measured lifetime is 0.125 ns. Each photon has energy 511 keV less half the binding energy.

**(d)**

| State ${}^{2S+1}L_J$ | $P=-(-1)^L$ | $C=(-1)^{L+S}$ | $J^{PC}$ |
|---|---|---|---|
| ${}^1S_0$ | $-$ | $+$ | $0^{-+}$ |
| ${}^3S_1$ | $-$ | $-$ | $1^{--}$ |
| ${}^1P_1$ | $+$ | $-$ | $1^{+-}$ |
| ${}^3P_{0,1,2}$ | $+$ | $+$ | $0^{++},1^{++},2^{++}$ |

$\pi^0\to\gamma\gamma$ requires $C=+1$; the lightest quark–antiquark state is ${}^1S_0$, so the $\pi^0$ is $0^{-+}$. A state made from one virtual photon has the photon's quantum numbers $1^{--}$: the $\rho^0$ and $J/\psi$ are ${}^3S_1$.

Exclusions. $0^{--}$: $P=-$ needs even $L$; $J=0$ then needs $L=S$, so $L=S=0$, which has $C=+$. $0^{+-}$: $P=+$ needs odd $L$; $J=0$ needs $L=S=1$, which has $C=(-1)^2=+$. $1^{-+}$: even $L$ with $J=1$ needs $S=1$ and $L=0$ or 2, both with $C=(-1)^{L+1}=-$. None can be a fermion–antifermion pair. A meson with such "exotic" quantum numbers must contain something more, which is why searches for $1^{-+}$ states are searches for hybrid mesons with gluonic excitation.

---

## Problem 11 ★★ — Computational: opening a gap in graphene

**(a)** Work in units $\hbar v_F=1$. In a region of constant $V$ the solutions of (9.1) are $(1,\pm a)^{\mathsf T}e^{\pm ikx}$ with $a=k/(E-V+m)$. Let $a_1=p/(E+\Delta)$ outside and $a_2=p'/(E-V_0+\Delta)$ inside, $\varrho=a_2/a_1$. Write the solution as $(1,a_1)e^{ipx}+r(1,-a_1)e^{-ipx}$ for $x<0$, $A(1,a_2)e^{ip'x}+B(1,-a_2)e^{-ip'x}$ inside, and $t(1,a_1)e^{ip(x-D)}$ beyond. Continuity of both components:

$$
1+r=A+B,\quad1-r=\varrho(A-B);\qquad Ae^{ip'D}+Be^{-ip'D}=t,\quad\varrho\bigl(Ae^{ip'D}-Be^{-ip'D}\bigr)=t .
$$

The second pair gives $Ae^{ip'D}=\tfrac t2(1+\varrho^{-1})$, $Be^{-ip'D}=\tfrac t2(1-\varrho^{-1})$. Adding the first pair, $2=A(1+\varrho)+B(1-\varrho)$, so

$$
2=\frac{t}{2\varrho}\Bigl[(1+\varrho)^2e^{-ip'D}-(1-\varrho)^2e^{ip'D}\Bigr]\quad\Longrightarrow\quad\frac1t=\cos p'D-i\,\frac{1+\varrho^2}{2\varrho}\sin p'D ,
$$

and $T=\lvert t\rvert^2$ is the stated formula for real $\varrho$. With $\Delta=0$, $\varrho=1$ and $T=1$ for every $D$ and $V_0$.

At mid-gap inside, $E-V_0=0$: $p'=i\kappa_g$ with $\kappa_g=\Delta$, and $\varrho=\frac{i\Delta}{p}\cdot\frac{E+\Delta}{\Delta}=i\sqrt{(E+\Delta)/(E-\Delta)}\equiv ia$. Then $\bigl(\tfrac{1+\varrho^2}{2\varrho}\bigr)^2=-\tfrac{(a^2-1)^2}{4a^2}=-\tfrac{\Delta^2}{E^2-\Delta^2}$, $\cos^2(i\kappa_gD)=\cosh^2\kappa_gD$ and $\sin^2(i\kappa_gD)=-\sinh^2\kappa_gD$, giving

$$
T=\Bigl[\cosh^2\kappa_gD+\frac{\Delta^2}{E^2-\Delta^2}\sinh^2\kappa_gD\Bigr]^{-1}.
$$

**(b)** The solver in script 03 takes the mass term as a matrix; for normal incidence in gapped graphene pass `(Delta / HBAR_VF) * SZ` as `mass_matrix` to `transmission`, with energies divided by $\hbar v_F$. For a rectangular barrier the integration can also be replaced by one matrix exponential, $\psi(0)=\exp(-AD)\,\psi(D)$ with $A=i\sigma_x[(E-V_0)-\Delta\sigma_z]$, the outgoing and incoming waves being identified by `modes` as in the script. Both were run. With the script's `transmission` and the barrier edges smoothed over 0.02 nm the result agrees with the formula of (a) to $10^{-5}$; the matrix exponential agrees to all the digits shown.

| Gap $2\Delta$ (meV) | 0 | 20 | 40 | 60 | 80 |
|---|---|---|---|---|---|
| $T$, $V_0=200$ meV | 1.000 | 0.968 | 0.856 | 0.679 | 0.561 |
| $T$, $V_0=E=82.5$ meV | 1.0000 | 0.172 | $8.6\times10^{-3}$ | $3.8\times10^{-4}$ | $1.6\times10^{-5}$ |

Solving $T=10^{-4}$ in the second row with a root finder gives $2\Delta=68.5$ meV ($\kappa_gD=5.2$).

**(c)** With $V_0=200$ meV the energy inside the barrier lies in the valence band: the Klein regime $V_0>E+\Delta$. The gap makes the spinors on the two sides differ ($\varrho\ne1$), so there is some reflection and Fabry–Pérot oscillation, but the transmission stays of order one. A gap alone does not switch the device off. With $V_0=E$ the energy lies in the gap inside the barrier: the regime of total reflection, $E-\Delta<V_0<E+\Delta$, in which the wave is evanescent and $T\approx4e^{-2\kappa_gD}(1-\Delta^2/E^2)$. A gapped device can be switched off, but only by tuning the gate so that the Fermi level sits in the gap under it, and only if $2\Delta D/\hbar v_F\gg1$. This is the problem 3(d) window again: confinement exists only in a band of width $2\Delta$.

---

## Problem 12 ★★★ — Computational: the size of the nucleus

**(a)** Near the origin $V\approx V(0)=-3Z\alpha/2R$, a constant, and for $\kappa=-1$ equations (8.3) read $G'-G/r=(E+m-V)F$ and $F'+F/r=-(E-m-V)G$. Try $G=r$: the left side of the first vanishes, so $F$ is of higher order. With $F=br^2$ the second gives $3br=-(E-m-V(0))\,r$, so $b=-\tfrac13(E-m-V(0))$, and the first then corrects $G$ at order $r^3$. The other solution behaves as $G\sim r^{-1}$ and is not normalisable. Unlike the point-nucleus case there is no fractional power: the density is finite at the origin.

**(b)** Changes to the solver of script 02 (energies in units of $m$, lengths in $1/m$):

```python
def potential(r, za, R):
    return np.where(r < R, -za * (3.0 - (r / R) ** 2) / (2.0 * R), -za / r)

# outward start at r0 = 1e-4 R, kappa = -1:
V0 = -1.5 * za / R
y0 = [r0, -(energy - 1.0 - V0) / 3.0 * r0**2]
# integrate with max_step = R / 5 so that the kink at r = R is resolved
```

The inward integration from large $r$ and the matching of $F/G$ at an intermediate radius are unchanged, and the root is bracketed around the point-nucleus energy. With the point potential and the $r^\gamma$ start restored, the code returns $E=m\sqrt{1-(Z\alpha)^2}$ to $10^{-16}m$.

| Ion | $R$ (fm) | Point-nucleus binding (keV) | Shift of $1s$ (eV) |
|---|---|---|---|
| ${}^{200}\text{Hg}^{79+}$ | 7.018 | 96.116 | $+54.3$ |
| ${}^{238}\text{U}^{91+}$ | 7.437 | 132.280 | $+194.3$ |

The level is raised (less bound), because the potential inside the nucleus is less attractive than $-Z\alpha/r$.

**(c)** $\Delta E_{\rm NR}=\tfrac23(Z\alpha)^4m^3\langle r^2\rangle=\tfrac25(Z\alpha)^4m\,(mR)^2$:

| | $\Delta E_{\rm NR}$ | Dirac (b) | Ratio |
|---|---|---|---|
| Hg | 7.84 eV | 54.3 eV | 6.9 |
| U | 15.4 eV | 194.3 eV | 12.6 |
| H ($r_p=0.841$ fm) | $4.58\times10^{-9}$ eV $=1.11$ MHz | not computed; the relativistic change is of relative order $\alpha^2$ | 1 |

The non-relativistic formula assumes a constant electron density $\lvert\psi(0)\rvert^2$ over the nucleus. The Dirac density rises towards the nucleus as $r^{2\gamma-2}$ (with $2\gamma-2=-0.38$ for Hg and $-0.52$ for U), and the wavefunction is also more compact (8.8), so the density at $r\sim R$, a distance $10^{-2}$ of the orbit radius, is many times the Schrödinger value. First-order perturbation theory with the *point-nucleus Dirac* wavefunction overshoots instead (69 eV and 281 eV), because that wavefunction is singular where the true one is regular; for heavy nuclei the problem has to be solved, not perturbed. The shift scales roughly as $R^{2\gamma}$.

**(d)** The 194 eV found here for uranium is about 40% of the 460 eV Lamb shift, which is defined as the whole departure from the point-nucleus Dirac energy; the rest is QED (self-energy and vacuum polarisation). The uniform sphere used here has rms radius $\sqrt{3/5}\,R=5.76$ fm, close to the measured 5.86 fm, and with $\Delta E\propto R^{2\gamma}$, $2\gamma=1.48$, a 1% uncertainty in the radius moves the level by about 3 eV. Tests of strong-field QED in heavy ions are therefore limited by nuclear structure once experiments reach the eV level, which is why isotope differences and specific combinations of levels in which the nuclear size cancels are used.

---

## Problem 13 ★★ — Computational: watching a packet meet a Klein step

**(a)** Additions to script 04, using its functions `evolve` (the exact free evolution over a time step) and `project_positive` on its own grid, with $dt=0.02/m$ (a coarser grid of $2^{13}$ points on a box of length $600/m$ gives the same numbers):

```python
V = 0.5 * V0 * (1.0 + np.tanh(X / L))
half = np.exp(-0.5j * V * dt)
for _ in range(n_steps):
    psi = half * psi
    psi = evolve(psi, dt)
    psi = half * psi
T_num = np.sum(np.abs(psi[:, X > 0]) ** 2) * DX
```

The potential term is a phase common to both components, so the splitting is unitary and the norm is conserved to $10^{-11}$. The packet has momentum spread $1/(2\times8)=0.06m$ about $k_0$; its positive-energy projection has momentum weight $\lvert\tilde f(k)\rvert^2\cdot\tfrac12(1+m/E_k)$, over which (9.4) is averaged.

| $L$ (units of $1/m$) | $T$ numerical | (9.4) averaged over the packet | (9.4) at $E=2m$ |
|---|---|---|---|
| 0.05 | 0.8159 | 0.8161 | 0.8164 |
| 0.3 | 0.6507 | 0.6507 | 0.6510 |
| 1.0 | 0.2511 | 0.2511 | 0.2514 |
| 2.0 | 0.0631 | 0.0631 | 0.0632 |

(The sharp-step value from (9.2) is 0.8234.) The time-dependent calculation reproduces the stationary result: a normalised packet, most of which ends up inside a "barrier" higher than its energy when the wall is thin, and which is turned back when the wall is a few Compton wavelengths thick.

**(b)** For $V_0=2m$ the energy $2m$ lies in the window $E-m<V_0<E+m$ of total reflection: the numerical transmitted probability is $2\times10^{-11}$. A *lower* step reflects everything while a *higher* one transmits most of the packet. Nothing like this happens for the Schrödinger equation.

**(c)** For the transmitted packet $\langle k\rangle=-2.83\,m$ and $\langle H_0\rangle=-3.00\,m$, while its centre is at $x=+57/m$ and moving to the right. The transmitted wave is on the lower branch, $E-V_0=-\sqrt{k^2+m^2}$: its kinetic energy $E-V_0=2m-5m=-3m$ is negative, its wavenumber is $-\sqrt{9-1}\,m=-2.83m$, and its group velocity is $\partial E/\partial k=-k/\sqrt{k^2+m^2}=+0.94$. Velocity and momentum are opposite, as (9.3) requires. In hole language the packet on the right is the absence of a negative-energy electron: a positron with momentum $+2.83m$, energy $+3m$ and velocity $+0.94$, moving in a potential that is attractive for it. The one-particle norm is conserved throughout, but the state has been carried into the part of the spectrum that the single-particle interpretation was supposed to exclude.

---

## Problem 14 ★★ — Criticise

**(a)** A positive density is necessary but not sufficient. The Dirac Hamiltonian still has negative-energy eigenstates, any localised state or any varying potential mixes them in, and the consequences (Klein tunnelling, zitterbewegung, the instability of every atom against radiative decay to negative energies) are unphysical for one particle. Both equations are consistent only as equations for a quantum field. The positive quantity $\psi^\dagger\psi$ becomes, after quantisation, a charge density that takes both signs.

**(b)** The eigenstates of $\alpha^i$ are superpositions of positive- and negative-energy solutions in equal measure, so they are not states of a physical electron; and the three components of $\boldsymbol\alpha$ do not commute, so "the velocity is $c$" is not even a consistent statement about all components. For a packet built from positive energies $\langle\boldsymbol\alpha\rangle=\langle\mathbf p/E\rangle$ with no oscillation (script 04). The measurable velocity is the group velocity $\mathbf p/E<1$. Zitterbewegung is interference between the two signs of energy; what survives physically is the Darwin term.

**(c)** That is negative *helicity*. *Left-handed* in the sense used for the weak interaction means chirality: the $\psi_L$ component, an eigenstate of $\gamma^5$ with eigenvalue $-1$. For a massless particle the two coincide. For a massive one helicity depends on the observer (overtake the electron and it flips) while chirality is Lorentz invariant but not conserved, and a negative-helicity electron is a mixture of both chiralities with right-handed weight $(E-p)/2E$. Pion decay (Worked example 3) depends on exactly this difference.

**(d)** Hole theory needs the exclusion principle, but the conclusion is backwards: bosons have antiparticles too ($\pi^+$ and $\pi^-$, $W^+$ and $W^-$), and the Klein–Gordon equation has the same negative-energy solutions with no possible sea. Antiparticles follow from Lorentz invariance and causality for any charged field (section 9.6), not from the exclusion principle. The sea is a device that happens to work for fermions; the field-theoretic statement, that the negative-frequency part of the field creates antiparticles, covers both cases.

**(e)** The prediction $g=2$ is for the *minimally coupled* Dirac equation, appropriate for a structureless particle. Lorentz and gauge invariance allow an additional term $\propto\bar\psi\sigma^{\mu\nu}F_{\mu\nu}\psi$ (a Pauli term) with an arbitrary coefficient, which shifts $g$. The proton is a spin-½ particle and its plane-wave states are Dirac spinors; it has a large Pauli term because it is a composite of quarks and gluons with a size of about 0.84 fm. Even the electron has $g-2=0.00232$ from radiative corrections. A value of $g$ far from 2 signals structure, not a failure of the spinor description.

**(f)** $R>1$ arises only if the transmitted wave is chosen with $p'>0$, which in the Klein region has group velocity *towards* the step, so it is not an outgoing wave. With the correct choice, (9.2) gives $0<T<1$ and $R+T=1$: the Dirac current is conserved, as the continuity equation (4.6) guarantees for any potential. What is strange is not a violation of conservation but that $T$ does not vanish for an arbitrarily high step. (For the Klein–Gordon equation $R>1$ does occur with the correct boundary condition, Problem 3, and there too the current is conserved: $T<0$. It signals stimulated pair creation.)
