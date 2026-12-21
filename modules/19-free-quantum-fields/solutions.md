# Module 19: Solutions

Equation numbers refer to the [module notes](README.md); the problems are in [problems.md](problems.md). Numerical answers were computed with the constants listed at the head of the problem set.

---

## Problem 1 ★ A string on an elastic foundation as a Klein–Gordon field

**(a)** From (1.3) with $\partial\mathcal L/\partial u_t=\rho u_t$, $\partial\mathcal L/\partial u_x=-\tau u_x$, $\partial\mathcal L/\partial u=-\kappa u$:

$$
\rho\,u_{tt}-\tau\,u_{xx}+\kappa\,u=0 .
$$

Substituting $e^{i(kx-\omega t)}$ gives $\omega^2=c_s^2k^2+\omega_c^2$ with $c_s=\sqrt{\tau/\rho}$ and $\omega_c=\sqrt{\kappa/\rho}$. Dividing the equation by $\tau$ and measuring time in units in which $c_s=1$, it is $(\partial_t^2-\partial_x^2+m^2)u=0$ with $m=\omega_c/c_s$: the Klein–Gordon equation (1.9) in one space dimension. Numerically

$$
c_s=\sqrt{\frac{100}{5.0\times10^{-3}}}=141\ \text{m/s},\qquad\omega_c=\sqrt{\frac{2.0\times10^4}{5.0\times10^{-3}}}=2000\ \text{rad/s},\qquad\frac{\omega_c}{2\pi}=318\ \text{Hz}.
$$

**(b)** From (1.6), $\mathcal E=T^t{}_t=\rho u_t^2-\mathcal L$ and $S=T^x{}_t=(\partial\mathcal L/\partial u_x)u_t$:

$$
\mathcal E=\tfrac12\rho u_t^2+\tfrac12\tau u_x^2+\tfrac12\kappa u^2,\qquad S=-\tau\,u_x\,u_t .
$$

Then $\partial_t\mathcal E=\rho u_tu_{tt}+\tau u_xu_{xt}+\kappa uu_t$ and $\partial_xS=-\tau u_{xx}u_t-\tau u_xu_{xt}$, so $\partial_t\mathcal E+\partial_xS=u_t(\rho u_{tt}-\tau u_{xx}+\kappa u)=0$ by the equation of motion. The foundation stores energy but transmits none: it adds to $\mathcal E$ and not to $S$.

**(c)** With $u=A\cos(kx-\omega t)$, $\langle u_t^2\rangle=\tfrac12\omega^2A^2$, $\langle u_x^2\rangle=\tfrac12k^2A^2$, $\langle u^2\rangle=\tfrac12A^2$, $\langle u_xu_t\rangle=-\tfrac12k\omega A^2$:

$$
\langle\mathcal E\rangle=\tfrac14A^2(\rho\omega^2+\tau k^2+\kappa)=\tfrac12\rho\,\omega^2A^2,\qquad\langle S\rangle=\tfrac12\tau\,k\,\omega A^2,
$$

using $\tau k^2+\kappa=\rho\omega^2$. Their ratio is $\tau k/\rho\omega=c_s^2k/\omega=d\omega/dk$: energy travels at the group velocity. At 500 Hz, $\omega=3142\ \text{rad/s}$, $k=\sqrt{\omega^2-\omega_c^2}/c_s=17.1\ \text{rad/m}$, so $v_{\rm ph}=\omega/k=183$ m/s and $v_g=c_s^2k/\omega=109$ m/s. Their product is $c_s^2=2.0\times10^4\ \text{m}^2/\text{s}^2$, the analogue of $v_{\rm ph}v_g=c^2$ for a relativistic particle.

**(d)** The static equation is $\tau u''-\kappa u=-F_0\,\delta(x)$. Away from the origin $u\propto e^{-\lvert x\rvert/\ell}$ with $\ell=\sqrt{\tau/\kappa}=c_s/\omega_c$, and integrating across the origin, $\tau[u']=-F_0$, fixes the amplitude:

$$
u(x)=\frac{F_0\,\ell}{2\tau}\,e^{-\lvert x\rvert/\ell},\qquad\ell=\frac{c_s}{\omega_c}=7.1\ \text{cm},\qquad\frac{u(0)}{F_0}=0.35\ \text{mm/N}.
$$

For the field (1.8) in three dimensions a static point source gives the Yukawa form $e^{-mr}/4\pi r$: a massive field mediates a force of range $1/m$ (with constants restored, $\hbar/mc$).

**(e)** $\hbar\omega_c=2.1\times10^{-31}\ \text{J}=1.3\times10^{-12}$ eV, and $\hbar\omega_c/c_s^2=1.05\times10^{-35}$ kg. The quanta are "massive phonons" with this rest energy and a "Compton wavelength" $c_s/\omega_c=\ell$. At room temperature the lowest mode holds $k_BT/\hbar\omega_c\approx2\times10^{10}$ of them, so the string is classical.

## Problem 2 ★ Mode algebra and the equal-time correlator

**(a)** Fourier transform (2.2) and its time derivative at $t=0$:

$$
\int d^3x\,e^{-i\mathbf p\cdot\mathbf x}\phi(\mathbf x)=\frac{1}{\sqrt{2E_{\mathbf p}}}\big(a_{\mathbf p}+a^\dagger_{-\mathbf p}\big),\qquad
\int d^3x\,e^{-i\mathbf p\cdot\mathbf x}\pi(\mathbf x)=-i\sqrt{\frac{E_{\mathbf p}}{2}}\big(a_{\mathbf p}-a^\dagger_{-\mathbf p}\big).
$$

Multiply the first by $E_{\mathbf p}$, the second by $i$, and add:

$$
a_{\mathbf p}=\frac{1}{\sqrt{2E_{\mathbf p}}}\int d^3x\,e^{-i\mathbf p\cdot\mathbf x}\big[E_{\mathbf p}\,\phi(\mathbf x)+i\,\pi(\mathbf x)\big].
$$

Then, with $a^\dagger_{\mathbf q}=(2E_{\mathbf q})^{-1/2}\int d^3y\,e^{i\mathbf q\cdot\mathbf y}[E_{\mathbf q}\phi(\mathbf y)-i\pi(\mathbf y)]$ and (2.1),

$$
[a_{\mathbf p},a^\dagger_{\mathbf q}]=\frac{1}{2\sqrt{E_{\mathbf p}E_{\mathbf q}}}\int d^3x\,d^3y\,e^{-i\mathbf p\cdot\mathbf x+i\mathbf q\cdot\mathbf y}\Big(-iE_{\mathbf p}[\phi(\mathbf x),\pi(\mathbf y)]+iE_{\mathbf q}[\pi(\mathbf x),\phi(\mathbf y)]\Big) =
\frac{E_{\mathbf p}+E_{\mathbf q}}{2\sqrt{E_{\mathbf p}E_{\mathbf q}}}\int d^3x\,e^{-i(\mathbf p-\mathbf q)\cdot\mathbf x}=(2\pi)^3\delta^3(\mathbf p-\mathbf q).
$$

The same computation with two $a$'s gives $(E_{\mathbf p}-E_{\mathbf q})\,\delta^3(\mathbf p+\mathbf q)=0$.

**(b)** $[H,a^\dagger_{\mathbf p}]=\int\!\frac{d^3q}{(2\pi)^3}E_{\mathbf q}\,a^\dagger_{\mathbf q}[a_{\mathbf q},a^\dagger_{\mathbf p}]=E_{\mathbf p}a^\dagger_{\mathbf p}$, and its conjugate $[H,a_{\mathbf p}]=-E_{\mathbf p}a_{\mathbf p}$. The Heisenberg equation $\dot a_{\mathbf p}=i[H,a_{\mathbf p}]=-iE_{\mathbf p}a_{\mathbf p}$ integrates to $e^{iHt}a_{\mathbf p}e^{-iHt}=a_{\mathbf p}e^{-iE_{\mathbf p}t}$, which is the time dependence built into (2.2).

**(c)** With $E_{\mathbf p}=p$ and $\mathbf r=\mathbf x-\mathbf y$, the angular integral of $e^{i\mathbf p\cdot\mathbf r}$ is $4\pi\sin(pr)/pr$:

$$
D(0,\mathbf r)=\int\!\frac{d^3p}{(2\pi)^3}\frac{e^{i\mathbf p\cdot\mathbf r}e^{-\eta p}}{2p}=\frac{1}{4\pi^2r}\int_0^\infty\sin(pr)\,e^{-\eta p}\,dp=\frac{1}{4\pi^2r}\,\frac{r}{r^2+\eta^2}\ \to\ \frac{1}{4\pi^2r^2}.
$$

This is (3.3) with $\sigma=r$ and $m\to0$ (since $K_1(z)\to1/z$).

**(d)** $\langle f\vert f\rangle=\int\!\frac{d^3p\,d^3q}{(2\pi)^6}f^*(\mathbf q)f(\mathbf p)\langle0\vert a_{\mathbf q}a^\dagger_{\mathbf p}\vert0\rangle=\int\!\frac{d^3p}{(2\pi)^3}\lvert f(\mathbf p)\rvert^2=1$. Then $\langle f\vert H\vert f\rangle=\int\!\frac{d^3p}{(2\pi)^3}E_{\mathbf p}\lvert f(\mathbf p)\rvert^2$, so $\lvert f\rvert^2/(2\pi)^3$ is the momentum-space probability density. The field has zero expectation value, $\langle f\vert\phi(x)\vert f\rangle=0$, because each term of $\phi$ changes the number of quanta by one and $\lvert f\rangle$ has exactly one. The amplitude is

$$
\langle0\vert\phi(x)\vert f\rangle=\int\!\frac{d^3p}{(2\pi)^3}\frac{f(\mathbf p)}{\sqrt{2E_{\mathbf p}}}\,e^{-ip\cdot x},
$$

a positive-frequency solution of the Klein–Gordon equation. It plays the part of a wavefunction, but because of the factor $(2E_{\mathbf p})^{-1/2}$ its modulus squared is not the probability density conjugate to $\lvert f\rvert^2$; there is no local position probability density for a relativistic particle.

## Problem 3 ★★ Vacuum fluctuations seen by a finite probe

**(a)** $\phi_s=\int\!\frac{d^3k}{(2\pi)^3}\tilde g_s(\mathbf k)^*\tilde\phi(\mathbf k)$ with $\tilde g_s=e^{-k^2s^2/2}$, and from (3.1) the vacuum has $\langle\tilde\phi(\mathbf k)\tilde\phi(\mathbf k')^\dagger\rangle=(2\pi)^3\delta^3(\mathbf k-\mathbf k')/2k$. Hence

$$
\langle\phi_s^2\rangle=\int\!\frac{d^3k}{(2\pi)^3}\frac{e^{-k^2s^2}}{2k}=\frac{1}{4\pi^2}\int_0^\infty k\,e^{-k^2s^2}dk=\frac{1}{8\pi^2s^2}.
$$

It is finite for any $s>0$ and diverges as $s\to0$, as stated in Section 3.1.

**(b)** Contracting the given correlator with $\delta_{ij}$ gives $\tfrac12k\cdot2=k$ (two polarisations), so

$$
\langle\lvert\mathbf E_s\rvert^2\rangle=\int\!\frac{d^3k}{(2\pi)^3}\,k\,e^{-k^2s^2}=\frac{1}{2\pi^2}\int_0^\infty k^3e^{-k^2s^2}dk=\frac{1}{4\pi^2s^4}.
$$

In Heaviside–Lorentz natural units $\lvert\mathbf E\rvert^2$ is an energy density. Restoring constants, $\varepsilon_0\langle\lvert\mathbf E_s\rvert^2\rangle_{\rm SI}=\hbar c/4\pi^2s^4$:

$$
\langle\lvert\mathbf E_s\rvert^2\rangle_{\rm SI}=\frac{\hbar c}{4\pi^2\varepsilon_0\,s^4}.
$$

Check of dimensions: $\hbar c/\varepsilon_0$ has units $\text{J m}/(\text{C}^2\text{J}^{-1}\text{m}^{-1})=\text{V}^2\text{m}^2$, divided by $\text{m}^4$.

**(c)** $\hbar c/4\pi^2\varepsilon_0=9.04\times10^{-17}\ \text{V}^2\text{m}^2$, so

| $s$ | $E_{\rm rms}$ |
|---|---|
| 1 μm | $9.5\times10^3$ V/m (95 V/cm) |
| 5 μm | $3.8\times10^2$ V/m (3.8 V/cm) |

and $E_{\rm rms}=2000$ V/m at $s=(9.04\times10^{-17}/4\times10^6)^{1/4}=2.2\ \mu$m. Blackbody radiation at 300 K has energy density $u=(\pi^2/15)(k_BT)^4/(\hbar c)^3=6.13\times10^{-6}\ \text{J/m}^3$, shared equally between $\mathbf E$ and $\mathbf B$, so $\varepsilon_0\langle E^2\rangle=u$ and $E_{\rm rms}=\sqrt{u/\varepsilon_0}=8.3\times10^2$ V/m. The two are equal when $\hbar c/4\pi^2s^4=u$, at $s=3.4\ \mu$m. A probe smaller than a few microns sees more field noise from the vacuum than from room-temperature radiation, which is why the vacuum field can be sampled at all with micron-scale, femtosecond-scale probes.

**(d)** Normal ordering sets $\langle0\vert{:}\mathcal H{:}\vert0\rangle=0$, but the fluctuation $\langle0\vert\mathbf E_s^2\vert0\rangle$ is the variance of an operator whose mean is zero and is not changed by subtracting a constant from $H$: it comes from $[a,a^\dagger]\neq0$. No energy can be extracted, because the vacuum is the state of lowest energy; a detector in its ground state coupled to the field has no lower state to give energy to. What the probe registers is noise in its own output, for example in the polarisation of a probe pulse, not absorbed power.

## Problem 4 ★★ From the commutator to the wave-equation Green's function

**(a)** Write $(t-i\eta)^2=t^2-2i\eta t$, so $D(x)=\dfrac{1}{4\pi^2}\dfrac{1}{u+i\eta\,\operatorname{sgn}t}$ with $u=r^2-t^2$ (a positive factor multiplying $\eta$ is immaterial). Then $D(-x)$, obtained by $t\to-t$, has $-i\eta\operatorname{sgn}t$, and with the given identity

$$
[\phi(x),\phi(0)]=D(x)-D(-x)=\frac{1}{4\pi^2}\big(-2\pi i\operatorname{sgn}t\;\delta(u)\big)=-\frac{i}{2\pi}\operatorname{sgn}(t)\,\delta(t^2-r^2).
$$

It is supported on the light cone only. From (3.7), using $\delta(t^2-r^2)=\delta(t-r)/2r$ for $t>0$,

$$
G_R(t,r)=i\,\theta(t)\,[\phi(x),\phi(0)]=\frac{\theta(t)}{2\pi}\,\delta(t^2-r^2)=\frac{\delta(t-r)}{4\pi r},
$$

the retarded Green's function of $\partial_t^2-\nabla^2$: an impulse at the origin arrives at distance $r$ at time $t=r$ (that is, $r/c$), with amplitude $1/4\pi r$, and nothing before or after.

**(b)** For $t>0$, $D_F=D(x)$; for $t<0$, $D_F=D(-x)$, which has the opposite sign of $\operatorname{sgn}t$ in the denominator. In both cases the denominator is $u+i\eta=-(x^2-i\eta)$:

$$
D_F(x)=-\frac{1}{4\pi^2}\,\frac{1}{x^2-i\eta}=-\frac{1}{4\pi^2}\,\mathrm P\frac{1}{x^2}-\frac{i}{4\pi}\,\delta(x^2),
$$

so $A=-1/4\pi^2$ and $B=-i/4\pi$. Unlike $D$, it is a function of $x^2$ alone, even in $t$.

**(c)** With $G_R=i\theta(t)[D(x)-D(-x)]$ and $G_A(x)=G_R(-x)=i\theta(-t)[D(-x)-D(x)]$,

$$
{-}\tfrac i2\big(G_R+G_A\big)=\tfrac12\operatorname{sgn}(t)\big[D(x)-D(-x)\big],\qquad\tfrac12D_1=\tfrac12\big[D(x)+D(-x)\big],
$$

and their sum is $D(x)$ for $t>0$ and $D(-x)$ for $t<0$:

$$
D_F=-\tfrac i2\big(G_R+G_A\big)+\tfrac12D_1 .
$$

For $m=0$ the first term is $-\tfrac i2\cdot\tfrac{1}{2\pi}\delta(x^2)$, the $B$ term, and the second is $-\mathrm P/4\pi^2x^2$, the $A$ term, as found in (b). The first term is the half-retarded, half-advanced Green's function of classical wave theory; it involves only the commutator and contains no $\hbar$. The second is the vacuum correlation: it is a solution of the homogeneous wave equation, non-zero at spacelike separation, and proportional to $\hbar$ when units are restored. All the quantum content of the Feynman propagator is in $D_1$.

**(d)** For $m\neq0$ the commutator is $-\tfrac{i}{2\pi}\operatorname{sgn}(t)\big[\delta(x^2)-\tfrac{m}{2\sqrt{x^2}}J_1(m\sqrt{x^2})\,\theta(x^2)\big]$: a sharp front on the cone followed by a wake that fills its interior. A delta-function pulse does not stay a pulse; later arrivals follow the front, because frequency components travel at different group velocities $k/\omega<1$. Huygens' principle in its strict form fails. Classical systems with the same behaviour: the string on an elastic foundation of Problem 1, electromagnetic waves in a plasma or a waveguide, and any wave in two space dimensions (a membrane, surface waves), where the tail appears even without dispersion.

## Problem 5 ★★ Charge, antiparticles and why their masses must be equal

**(a)** $Q=i\int d^3x\,(\phi^\dagger\dot\phi-\dot\phi^\dagger\phi)$. From (4.3), with $E\equiv E_{\mathbf p}$,

$$
\phi=\int\!\frac{d^3p}{(2\pi)^3}\frac{a_{\mathbf p}e^{-ip\cdot x}+b^\dagger_{\mathbf p}e^{ip\cdot x}}{\sqrt{2E}},\qquad
\dot\phi=\int\!\frac{d^3p}{(2\pi)^3}\frac{-iE\,a_{\mathbf p}e^{-ip\cdot x}+iE\,b^\dagger_{\mathbf p}e^{ip\cdot x}}{\sqrt{2E}} .
$$

The $\mathbf x$ integral sets the momenta equal (or opposite, in the cross terms):

$$
i\!\int\!d^3x\,\phi^\dagger\dot\phi=\int\!\frac{d^3p}{(2\pi)^3}\tfrac12\Big(a^\dagger_{\mathbf p}a_{\mathbf p}-b_{\mathbf p}b^\dagger_{\mathbf p}-a^\dagger_{\mathbf p}b^\dagger_{-\mathbf p}e^{2iEt}+b_{\mathbf p}a_{-\mathbf p}e^{-2iEt}\Big),
$$

$$
{-}i\!\int\!d^3x\,\dot\phi^\dagger\phi=\int\!\frac{d^3p}{(2\pi)^3}\tfrac12\Big(a^\dagger_{\mathbf p}a_{\mathbf p}-b_{\mathbf p}b^\dagger_{\mathbf p}+a^\dagger_{\mathbf p}b^\dagger_{-\mathbf p}e^{2iEt}-b_{\mathbf p}a_{-\mathbf p}e^{-2iEt}\Big).
$$

The cross terms cancel in the sum, as they must for a conserved quantity, and

$$
Q=\int\!\frac{d^3p}{(2\pi)^3}\big(a^\dagger_{\mathbf p}a_{\mathbf p}-b_{\mathbf p}b^\dagger_{\mathbf p}\big)\ \xrightarrow{\ \text{normal ordering}\ }\ \int\!\frac{d^3p}{(2\pi)^3}\big(a^\dagger_{\mathbf p}a_{\mathbf p}-b^\dagger_{\mathbf p}b_{\mathbf p}\big).
$$

Normal ordering removes the constant $-V\!\int d^3p/(2\pi)^3$, the "charge of the vacuum".

**(b)** $[Q,a_{\mathbf p}]=-a_{\mathbf p}$ and $[Q,b^\dagger_{\mathbf p}]=-b^\dagger_{\mathbf p}$ (the second because $[-b^\dagger b,b^\dagger]=-b^\dagger$). Both terms of $\phi$ therefore obey the same relation:

$$
[Q,\phi(x)]=-\phi(x),\qquad[Q,\phi^\dagger(x)]=+\phi^\dagger(x).
$$

If $Q\lvert\psi\rangle=q\lvert\psi\rangle$ then $Q\,\phi\lvert\psi\rangle=(q-1)\phi\lvert\psi\rangle$: $\phi$ lowers the charge by one and $\phi^\dagger$ raises it. Acting on the vacuum, $\phi(x)\lvert0\rangle$ contains one antiparticle (charge $-1$) and $\phi^\dagger(x)\lvert0\rangle$ one particle (charge $+1$).

**(c)** Only $a\,a^\dagger$ contributes to the first and $b\,b^\dagger$ to the second:

$$
\langle0\vert\phi(x)\phi^\dagger(y)\vert0\rangle=\int\!\frac{d^3p}{(2\pi)^3}\frac{e^{-ip\cdot(x-y)}}{2E_{\mathbf p}}=D(x-y),\qquad
\langle0\vert\phi^\dagger(y)\phi(x)\vert0\rangle=\int\!\frac{d^3p}{(2\pi)^3}\frac{e^{+ip\cdot(x-y)}}{2E_{\mathbf p}}=D(y-x),
$$

and since the commutator is a c-number, $[\phi(x),\phi^\dagger(y)]=D(x-y)-D(y-x)$, zero for spacelike separation by (3.6).

**(d)** With different masses the first term is unchanged and the second is built with $E'_{\mathbf p}$: at equal times and separation $r$,

$$
[\phi(0,\mathbf x),\phi^\dagger(0,\mathbf y)]=D_m(r)-D_{m'}(r),\qquad D_m(r)=\frac{m}{4\pi^2r}K_1(mr).
$$

Using the given expansion, $D_m(r)=\dfrac{1}{4\pi^2r^2}+\dfrac{m^2}{8\pi^2}\Big[\ln\dfrac{mr}{2}+\gamma-\dfrac12\Big]+\dots$ The leading term is independent of the mass and cancels. Differentiating the second with respect to $m$,

$$
[\phi(0,\mathbf x),\phi^\dagger(0,\mathbf y)]\simeq\frac{m\,\delta m}{4\pi^2}\Big[\ln\frac{mr}{2}+\gamma\Big]\neq0 .
$$

Field operators at spacelike separation would fail to commute, logarithmically at short distance, and a measurement at $\mathbf y$ could affect one at $\mathbf x$ at the same instant. Microcausality requires $m'=m$ exactly. The equality of particle and antiparticle masses is thus a prediction of local relativistic field theory (it is part of the CPT theorem), and a tested one: the charge-to-mass ratios of the proton and antiproton agree to 16 parts in $10^{12}$ (BASE collaboration, Nature 601, 53 (2022)).

## Problem 6 ★★ Casimir energies for other boundary conditions

**(a)** On a ring the modes are $e^{ik_nx}$ with $k_n=2\pi n/L$, $n=\pm1,\pm2,\dots$ ($n=0$ has zero frequency and contributes nothing). Each $\lvert n\rvert$ occurs twice:

$$
E=\frac12\cdot2\sum_{n\ge1}\frac{2\pi n}{L}f\!\Big(\frac{2\pi n}{L\Lambda}\Big)=\frac{2\pi}{L}\Big[\frac{I_1}{\varepsilon^2}-\frac1{12}\Big],\qquad\varepsilon=\frac{2\pi}{L\Lambda},
$$

so

$$
E=\frac{I_1\Lambda^2}{2\pi}\,L-\frac{\pi}{6L}.
$$

The divergent term is $\rho_\Lambda L$ with the same $\rho_\Lambda=I_1\Lambda^2/2\pi$ as in (5.3): the regulated vacuum energy density does not depend on the boundary conditions. $E_{\rm Cas}=-\pi/6L$, four times the Dirichlet value at the same length. (A Dirichlet interval of length $a$ has the frequencies of a ring of circumference $2a$, each once instead of twice: $\tfrac12\times\big[-\pi/(6\cdot2a)\big]=-\pi/24a$.)

**(b)** With $u(0)=0$ and $u'(a)=0$ the modes are $\sin[(n+\tfrac12)\pi x/a]$, $\omega_n=(n+\tfrac12)\pi/a$, $n=0,1,2,\dots$ The half-integers are all multiples of $\tfrac12$ minus the integers, so with $g(x)=xf(\varepsilon x)$, $\varepsilon=\pi/a\Lambda$,

$$
\sum_{n\ge0}g(n+\tfrac12)=\sum_{k\ge1}g(k/2)-\sum_{k\ge1}g(k)=\frac12\Big[\frac{I_1}{(\varepsilon/2)^2}-\frac1{12}\Big]-\Big[\frac{I_1}{\varepsilon^2}-\frac1{12}\Big]=\frac{I_1}{\varepsilon^2}+\frac1{24}.
$$

Hence

$$
E=\frac{\pi}{2a}\Big[\frac{I_1}{\varepsilon^2}+\frac{1}{24}\Big]=\rho_\Lambda\,a+\frac{\pi}{48\,a},\qquad F=-\frac{\partial E_{\rm Cas}}{\partial a}=+\frac{\pi}{48\,a^2}.
$$

The energy is positive and the force is repulsive, half the magnitude of the Dirichlet–Dirichlet attraction.

**(c)** The universal term is $-\pi/24a$, $-\pi/6L$ or $+\pi/48a$ depending only on the boundary conditions: its sign is not fixed by any general principle. What is universal is the mechanism (the dependence of the mode spectrum on geometry), not the direction. In electromagnetism the analogue of mixed boundary conditions is a perfect conductor facing a perfectly permeable plate, which repel; real repulsion is obtained with a suitable intervening fluid (Munday et al. 2009).

**(d)** From (5.5) with constants restored, $E_{\rm Cas}=-\pi\hbar c_s/24L$ and

$$
F=\frac{\pi\hbar c_s}{24L^2}=\frac{\pi(1.055\times10^{-34})(2\times10^4)}{24\,(10^{-7})^2}=2.8\times10^{-17}\ \text{N},
$$

attractive, with $\lvert E_{\rm Cas}\rvert=2.8\times10^{-24}\ \text{J}=0.017$ meV. Thermal phonons change the result once the lowest mode is thermally occupied, $k_BT\gtrsim\hbar\pi c_s/L$; the scale is $T^*=\hbar c_s/k_BL=1.5$ K. Below about 1 K the zero-point formula applies; well above it the interaction is thermal and of order $k_BT/L$ per branch. The force is about five million times smaller than the electromagnetic Casimir force in worked example 1 (154 pN) because $c_s/c\sim10^{-4}$ and there is one channel instead of a continuum of transverse modes.

## Problem 7 ★★ A torsion-pendulum Casimir measurement

**(a)** $F_0=2\pi R\cdot\pi^2\hbar c/720a^3=\pi^3\hbar cR/360a^3$. With $\pi^3\hbar cR/360=3.268\times10^{-28}\ \text{N m}^3$:

| $a$ | $F_0$ |
|---|---|
| 1 μm | 327 pN |
| 3 μm | 12.1 pN |
| 5 μm | 2.61 pN |

**(b)** $\delta=c/\omega_p=\hbar c/\hbar\omega_p=197.327\ \text{eV nm}/9.0\ \text{eV}=21.9$ nm. The sphere–plate force follows the energy, so by (5.8) the factor is $1-4\delta/a=0.912$ at 1 μm: $F\approx298$ pN, a 9% reduction. (At 3 μm it is 3%.)

**(c)** Setting $\pi\varepsilon_0RV^2/a=F_0$:

$$
V=\sqrt{\frac{F_0\,a}{\pi\varepsilon_0R}}=\sqrt{\frac{\pi^2\hbar c}{360\,\varepsilon_0}}\;\frac1a=\frac{9.9\times10^{-9}\ \text{V m}}{a},
$$

that is 9.9 mV at 1 μm and 3.3 mV at 3 μm. Contact-potential differences between nominally identical metal films, and patch potentials across one film, are typically tens of millivolts. The electrostatic force therefore exceeds the Casimir force over most of the range unless it is nulled with an applied voltage, and because it falls as $1/a$ while the Casimir force falls as $1/a^3$, any residual dominates at large separation. Modelling the residual patch force is the main systematic of this class of experiment.

**(d)** High-temperature limit: $F_T=2\pi R\,\zeta(3)k_BT/8\pi a^2=\zeta(3)k_BTR/4a^2$ for the ideal (or plasma) prescription and half of that for Drude. At $a=5\ \mu$m and 300 K, with $k_BT=4.14\times10^{-21}$ J,

$$
F_T^{\rm plasma}=\frac{1.202\times4.14\times10^{-21}\times0.12}{4\times(5\times10^{-6})^2}=5.97\ \text{pN},\qquad F_T^{\rm Drude}=2.99\ \text{pN}.
$$

Equating $F_T$ (ideal) to $F_0$:

$$
a=\frac{\pi^3}{90\,\zeta(3)}\,\frac{\hbar c}{k_BT}=0.287\times7.63\ \mu\text{m}=2.2\ \mu\text{m}.
$$

(The crossover of 3.3 μm quoted in Section 5.3 is for the pressure between parallel plates, which falls faster with $a$ than the energy does; the sphere–plate force follows the energy.)

The experiment spans both regimes: quantum (zero-point) at 0.7 μm, thermal beyond about 2–3 μm. At 5 μm the two prescriptions differ by a factor of two, 3 pN against 6 pN, with $F_0=2.6$ pN no longer a guide to either. A torsion pendulum resolving a fraction of a piconewton can tell them apart, provided the electrostatic background of part (c), about the same size at these distances for a residual of 2 mV, is modelled correctly. That proviso is where the dispute lies.

## Problem 8 ★★ Statistics, vacuum energy and Pauli's sum rules

**(a)** With commutators, $-b\,b^\dagger=-b^\dagger b-(2\pi)^3\delta^3(0)$, so apart from a constant

$$
H=\int\!\frac{d^3p}{(2\pi)^3}\sum_sE_{\mathbf p}\big(a^{s\dagger}_{\mathbf p}a^s_{\mathbf p}-b^{s\dagger}_{\mathbf p}b^s_{\mathbf p}\big),
$$

and $[H,b^\dagger]=-E\,b^\dagger$: each $b$-quantum lowers the energy by $E_{\mathbf p}$. With bosonic operators the occupation numbers are unbounded, so the spectrum has no lower bound and there is no ground state. Coupled to radiation, the system would emit energy for ever. With (6.5), $-b\,b^\dagger=+b^\dagger b-(2\pi)^3\delta^3(0)$ and

$$
H=\int\!\frac{d^3p}{(2\pi)^3}\sum_sE_{\mathbf p}\big(a^{s\dagger}_{\mathbf p}a^s_{\mathbf p}+b^{s\dagger}_{\mathbf p}b^s_{\mathbf p}\big)+\text{const}:
$$

the spectrum is that of free particles of two kinds with positive energies, bounded below by the vacuum.

**(b)** $n^2=c^\dagger c\,c^\dagger c=c^\dagger(1-c^\dagger c)c=c^\dagger c-(c^\dagger)^2c^2=n$, since $\{c,c\}=0$ gives $c^2=0$. An operator with $n^2=n$ has eigenvalues 0 and 1 only: the exclusion principle.

**(c)** For one bosonic degree of freedom,

$$
\rho_{\rm vac}=\int^\Lambda\!\frac{d^3p}{(2\pi)^3}\frac{E_{\mathbf p}}{2}=\frac{1}{4\pi^2}\int_0^\Lambda p^2\sqrt{p^2+m^2}\,dp =
\frac{\Lambda^4}{16\pi^2}+\frac{m^2\Lambda^2}{16\pi^2}-\frac{m^4}{32\pi^2}\ln\frac{2\Lambda}{m}+\frac{m^4}{128\pi^2}.
$$

(The quoted expansion of the integral was checked numerically: for $m=1$, $\Lambda=100$ it gives 25002499.369 against 25002499.370 by quadrature.)

**(d)** Each field contributes $\pm g_i$ times the expression in (c) with $m\to m_i$. Collecting by cutoff dependence:

$$
\rho_{\rm vac}^{\rm tot}=\frac{\Lambda^4}{16\pi^2}\sum_i(\pm)g_i+\frac{\Lambda^2}{16\pi^2}\sum_i(\pm)g_im_i^2-\frac{\ln2\Lambda}{32\pi^2}\sum_i(\pm)g_im_i^4+\frac{1}{32\pi^2}\sum_i(\pm)g_im_i^4\Big(\ln m_i+\frac14\Big).
$$

The cutoff-dependent terms cancel if and only if

$$
\sum_i(\pm)g_i=0,\qquad\sum_i(\pm)g_i\,m_i^2=0,\qquad\sum_i(\pm)g_i\,m_i^4=0 ,
$$

that is, equal numbers of bosonic and fermionic degrees of freedom, with equal sums of squared and of fourth-power masses. The remainder is then finite, $\frac{1}{32\pi^2}\sum(\pm)g_im_i^4\ln m_i$, and vanishes only if in addition that sum is zero. A photon and an electron–positron field give $\sum(\pm)g=2-4=-2\neq0$, so already the quartic divergence survives, with a negative sign. Exact supersymmetry would satisfy all conditions by pairing every boson with a fermion of the same mass; the observed spectrum has no such pairing. Note also that a momentum cutoff is not Lorentz invariant, so the coefficients (though not the sum rules for the leading terms) depend on the regulator; the physical statement is only that nothing known makes the sum small.

## Problem 9 ★★ Counting photons from a laser, a lamp and the sky

**(a)** Photon energy $hc/\lambda=3.139\times10^{-19}$ J, so the laser emits $1.0\times10^{-3}/3.139\times10^{-19}=3.19\times10^{15}$ photons per second. After attenuation, $3.19\times10^6\ \text{s}^{-1}$, and

$$
\mu=3.19\times10^6\times0.70\times10^{-7}=0.223 .
$$

Poisson statistics: $P(0)=e^{-\mu}=0.800$, $P(1)=\mu e^{-\mu}=0.178$, $P(\ge2)=1-e^{-\mu}(1+\mu)=0.0215$.

A linear loss is a beam splitter that mixes the mode with a vacuum mode: $a\to\sqrt\eta\,a+\sqrt{1-\eta}\,v$. A coherent state $\lvert\alpha\rangle$ is an eigenstate of $a$, and under this map it becomes the coherent state $\lvert\sqrt\eta\,\alpha\rangle$ times a coherent state in the loss channel, a product. So loss maps coherent states to coherent states with reduced amplitude, and the counts remain Poissonian with mean $\eta\lvert\alpha\rvert^2$. (Equivalently, random deletion of events from a Poisson process leaves a Poisson process.)

**(b)** Thermal state with mean $\mu$ (loss also maps thermal states to thermal states): $P(n)=\mu^n/(1+\mu)^{n+1}$, so $P(0)=0.818$, $P(1)=0.149$, $P(\ge2)=[\mu/(1+\mu)]^2=0.0332$. The two-count probabilities are $\mu^2/(1+\mu)^3=0.0272$ for the thermal source and $\tfrac12\mu^2e^{-\mu}=0.0199$ for the laser:

$$
\frac{P_{\rm thermal}(2)}{P_{\rm laser}(2)}=\frac{2\,e^{\mu}}{(1+\mu)^3}=1.37\ \xrightarrow{\ \mu\to0\ }\ 2 .
$$

The limit is $g^{(2)}(0)=2$ of (8.4): for weak light the probability of a pair is $\tfrac12g^{(2)}(0)\mu^2$, and thermal photons arrive in pairs twice as often as independent ones.

**(c)** $\Delta\nu=c\,\Delta\lambda/\lambda^2=7.5\times10^{11}$ Hz, coherence time $1/\Delta\nu=1.3$ ps, and $\mathcal M=t_{\rm int}\Delta\nu=10^{-7}\times7.5\times10^{11}=7.5\times10^4$ modes per gate (per transverse mode and polarisation). The variance is $\mu+\mu^2/\mathcal M$, so at $\mu=1$ the fractional excess over Poisson is $\mu/\mathcal M=1.3\times10^{-5}$: unobservable. To see bunching one needs $\mathcal M\sim1$, that is, a detector faster than the coherence time or light narrowed until the coherence time exceeds the detector response (a bandwidth below about 10 MHz for a 100 ns gate), and a single transverse mode.

**(d)** $x=h\nu/k_BT=(6.626\times10^{-34}\times10^{11})/(1.381\times10^{-23}\times2.7255)=1.761$, so $\bar n=1/(e^x-1)=0.208$. One spatial mode and one polarisation deliver $\Delta\nu$ temporal modes per second, so the arrival rate is $\bar n\,\Delta\nu=2.08\times10^9\ \text{s}^{-1}$ (0.14 pW). In time $\tau$ there are $\mathcal M=\Delta\nu\,\tau$ independent modes, each with variance $\bar n(1+\bar n)$:

$$
\frac{\Delta N}{N}=\sqrt{\frac{1+\bar n}{\bar n\,\Delta\nu\,\tau}}=\sqrt{\frac{1.208}{0.208\times10^{10}}}=2.4\times10^{-5}\quad(\tau=1\ \text{s}).
$$

Since $d\bar n/dT=\bar n(1+\bar n)\,x/T$, a fractional change $\Delta N/N$ corresponds to $\Delta T=T\,(\Delta N/N)/[(1+\bar n)x]$:

$$
\Delta T=\frac{2.7255\times2.41\times10^{-5}}{1.208\times1.761}=31\ \mu\text{K}\quad\text{in one second}.
$$

This is the limit set by the statistics of the photons themselves for an ideal single-mode receiver of this bandwidth. Real detectors approach it only from above, and sky maps reach the microkelvin level by integrating many detectors for years. The variance $\bar n+\bar n^2$ has particle and wave parts in the ratio $1:\bar n=1:0.21$: shot noise dominates at 100 GHz, but the wave term is not negligible, and below about 40 GHz, where $\bar n>1$, it takes over and the expression becomes the radiometer equation.

## Problem 10 ★★ The 21 cm line

**(a)** Replace $-\mathbf d\cdot\mathbf E$ by $-\boldsymbol\mu\cdot\mathbf B$. The magnetic field of mode $(\mathbf k,\lambda)$ points along $\hat{\mathbf k}\times\boldsymbol\epsilon_\lambda$ with amplitude $\mathcal E_{\mathbf k}/c$, so the matrix element is $(\mathcal E_{\mathbf k}/c)\,(\hat{\mathbf k}\times\boldsymbol\epsilon^*_\lambda)\cdot\boldsymbol\mu_{ge}$ up to a phase. The vectors $\hat{\mathbf k}\times\boldsymbol\epsilon_\lambda$ are again two orthonormal vectors perpendicular to $\hat{\mathbf k}$, so the polarisation sum and angular integral are as before, $(8\pi/3)\lvert\boldsymbol\mu_{ge}\rvert^2$. The result is (10.2) with $\lvert\mathbf d_{ge}\rvert^2\to\lvert\boldsymbol\mu_{ge}\rvert^2/c^2$:

$$
\Gamma_{\rm M1}=\frac{\omega_0^3\,\lvert\boldsymbol\mu_{ge}\rvert^2}{3\pi\varepsilon_0\hbar c^5}=\frac{\mu_0\,\omega_0^3\,\lvert\boldsymbol\mu_{ge}\rvert^2}{3\pi\hbar c^3}.
$$

**(b)** Write electron spin first. The singlet is $\lvert0,0\rangle=(\lvert\uparrow\downarrow\rangle-\lvert\downarrow\uparrow\rangle)/\sqrt2$ and the $M=0$ triplet state $\lvert1,0\rangle=(\lvert\uparrow\downarrow\rangle+\lvert\downarrow\uparrow\rangle)/\sqrt2$. The electron operator $S_z$ gives $S_z\lvert1,0\rangle=\tfrac\hbar2\lvert0,0\rangle$, while $S_x,S_y$ change $M$ and have no matrix element to $\lvert0,0\rangle$ from $M=0$. So $\langle0,0\vert\mathbf S\vert1,0\rangle=(0,0,\hbar/2)$ and

$$
\lvert\boldsymbol\mu_{ge}\rvert^2=\Big(\frac{2\mu_B}{\hbar}\Big)^2\frac{\hbar^2}{4}=\mu_B^2 .
$$

For $\lvert1,1\rangle=\lvert\uparrow\uparrow\rangle$: $S_-\lvert\uparrow\uparrow\rangle=\hbar\lvert\downarrow\uparrow\rangle$, whose overlap with the singlet is $-\hbar/\sqrt2$, so $\langle S_x\rangle=-\hbar/2\sqrt2$, $\lvert\langle S_y\rangle\rvert=\hbar/2\sqrt2$, $\langle S_z\rangle=0$, and again $\sum_i\lvert\langle S_i\rangle\rvert^2=\hbar^2/4$. The rate is the same for all three upper states, as rotational invariance requires.

**(c)** $\omega_0=2\pi\times1.420406\times10^9=8.925\times10^9\ \text{rad/s}$.

$$
A_{21}=\frac{(1.2566\times10^{-6})(8.925\times10^9)^3(9.274\times10^{-24})^2}{3\pi\,(1.0546\times10^{-34})(2.998\times10^8)^3}=2.87\times10^{-15}\ \text{s}^{-1},
$$

a lifetime of $3.49\times10^{14}\ \text{s}=1.1\times10^7$ years. (The tabulated value is $2.884\times10^{-15}\ \text{s}^{-1}$. The 0.5% difference has two sources of similar size, both entering squared: the electron's anomalous moment, $g_e/2=1.00116$, and the proton's moment, whose matrix element between triplet and singlet adds $g_p\mu_N/2\mu_B=0.00152$ to the electron's. Including both gives $2.869\times10^{-15}\times(1.00268)^2=2.884\times10^{-15}\ \text{s}^{-1}$.) Compared with the $2p$ state (worked example 4), the rate is smaller by $2\times10^{23}$: a factor $(\nu_{2p}/\nu_0)^3=5\times10^{18}$ from the density of photon states and the field per photon, and a factor $(\mu_B/c)^2/(0.555\,e^2a_0^2)=2.4\times10^{-5}\approx\alpha^2/2$ from the weaker coupling of a magnetic dipole.

**(d)** $h\nu_0/k_BT=0.0250$, so $\bar n=1/(e^{0.0250}-1)=39.5$. The upper-level atom emits into each mode at a rate proportional to $\bar n+1$, so its total downward rate is $(1+\bar n)A_{21}=1.16\times10^{-13}\ \text{s}^{-1}$, one transition per $2.7\times10^5$ years, of which 97.5% is stimulated emission. Absorption out of the lower level proceeds at $3\bar nA_{21}$ (three final states), which maintains the thermal ratio of populations. In interstellar gas, collisions between hydrogen atoms and scattering of Lyman α photons usually exchange the populations faster than either radiative process.

**(e)** The energy $h\nu_0=5.9\ \mu$eV corresponds to $h\nu_0/k_B=0.068$ K, far below any gas or radiation temperature in a galaxy, so the four hyperfine states are almost equally populated: three quarters of the atoms are in $F=1$. The number of atoms is $5\times10^9\times1.988\times10^{30}/1.6735\times10^{-27}=5.9\times10^{66}$, and spontaneous emission gives

$$
L=\tfrac34N\,A_{21}\,h\nu_0=0.75\times5.9\times10^{66}\times2.87\times10^{-15}\times9.41\times10^{-25}\ \text{J}=1.2\times10^{28}\ \text{W},
$$

about thirty solar luminosities in one line. (Stimulated emission and absorption nearly cancel when the level populations are in the ratio 3:1, which is why only $A_{21}$ appears.) Each atom radiates $2\times10^{-39}$ W; the line is observable only because of the number of atoms, and it is observable at all because the field has modes for the atom to decay into.

## Problem 11 ★★ Six claims to criticise

**(a)** Right: for a one-particle state $\lvert f\rangle$ the amplitude $\langle0\vert\phi(x)\vert f\rangle$ is a positive-frequency solution of the Klein–Gordon equation and reduces to the Schrödinger wavefunction (times $e^{-imt}/\sqrt{2m}$) in the non-relativistic limit. Wrong: $\phi(x)$ is an operator, not a state. It is the dynamical variable, the analogue of the displacement of the chain, and the state is a vector in Fock space (Section 2.4). A real field has no conserved positive density at all, and for the complex field the density $j^0$ of (4.2) is a charge density of either sign. There is no position eigenstate for a relativistic particle: $\phi(\mathbf x)\lvert0\rangle$ has overlap $D(0,\mathbf x-\mathbf y)\neq0$ with $\phi(\mathbf y)\lvert0\rangle$ over a Compton wavelength, by (3.3). A particle can be localised only to within $1/m$, beyond which the attempt creates pairs.

**(b)** Right: the correlation function is non-zero outside the light cone, falling as $e^{-mr}$ by (3.3). Wrong: a correlation is not a signal. Whether an operation at $y$ can change the statistics of a measurement at $x$ is decided by the commutator, which vanishes identically at spacelike separation, (3.6), not approximately. The retarded Green's function (3.7), which is the response to a source, is zero outside the cone. The spacelike correlations are of the same kind as those between two halves of an entangled pair: they are present in the vacuum state (Section 3.5), can be revealed by comparing records afterwards, and cannot be used to send anything.

**(c)** Right: the measurements are real, they agree with the theory at the per cent level, and for ideal plates the zero-point sum gives the correct answer. Wrong in the inference. The measured quantity is the dependence of the energy on the plate separation, from which the divergent, geometry-independent $\rho_\Lambda$ drops out, (5.3) and (5.6); the experiment says nothing about its value. The force can equally be computed as the retarded van der Waals interaction between fluctuating charges in the two bodies (Lifshitz), with no reference to vacuum energy, and it vanishes as the coupling $\alpha\to0$, which is hidden when ideal boundary conditions are imposed (Section 5.3). The cosmological-constant problem is that naive estimates of the absolute vacuum energy density, (2.5), exceed the observed dark-energy density by many orders of magnitude; that remains a statement about a theoretical estimate whose gravitational effect has not been observed.

**(d)** Right: a photodetector registers discrete events at that mean rate, and the energy of the beam is $\hbar\omega$ times that number. Wrong: the state of an ideal laser mode is a coherent state (8.2), an eigenstate of the annihilation operator, in which the photon number is not definite ($\Delta N=\sqrt{\bar N}$) and the field has a definite classical amplitude and phase with vacuum noise added. The occupation per mode is of order $10^9$ (worked example 3), so the wave description is the accurate one and "particles" are how the field exchanges energy with a detector. Neither description is an approximation to the other: both are aspects of the quantum field, and which is useful is decided by the occupation number per mode, not by the photon rate.

**(e)** Right as a statement about the contour: the $i\varepsilon$ prescription closes the contour so that $e^{-iE\lvert t\rvert}$ appears for both signs of $t$, (3.9), and in the frequency domain the propagator is outgoing for $\omega>0$ and incoming for $\omega<0$, (3.12). Wrong as physics: nothing propagates into the past. For the complex field, $D_F(x-y)=\langle0\vert T\phi(x)\phi^\dagger(y)\vert0\rangle$ describes a particle created at $y$ and absorbed at $x$ when $x^0>y^0$, and an antiparticle created at $x$ and absorbed at $y$ when $y^0>x^0$; both have positive energy and both move forward in time (Section 4). The "backward in time" language is a mnemonic for the fact that one function covers both orderings. Antiparticles are required by causality, (3.6) for a charged field, and by the positivity of the energy.

**(f)** Right: the subtraction is put in by hand, and the theory does not determine the absolute energy. Wrong: nothing observable in non-gravitational physics depends on the zero of energy, so removing a constant from $H$ changes no prediction. Energy differences, transition rates and forces are untouched, Casimir forces included, since they come from the change of the zero-point energy with geometry and not from its value. The classical expression $\tfrac12\pi^2+\dots$ does not fix the order of non-commuting factors, so (2.6) with one ordering is as legitimate a quantisation as another; normal ordering is the choice that gives the vacuum zero energy and momentum, as Lorentz invariance of the vacuum requires. The one place where the constant would matter is gravity, and there the problem is real and unsolved. A fair summary: normal ordering is a renormalisation of a parameter (the cosmological constant) that the theory cannot predict in any case.

## Problem 12 ★★★ Noise correlations and the Green's function on a lattice

**(a)** Differentiating term by term,

$$
{-}\partial_tC_T(t,x)=\frac1L\sum_k\cos(kx)\,\frac{\sin\omega_kt}{\omega_k}\cdot\frac{\omega_k}{2}\coth\frac{\omega_k}{2T}.
$$

Each mode of $-\partial_tC_T$ is the corresponding mode of $G$ multiplied by $\tfrac12\omega\coth(\omega/2T)$, the mean energy of an oscillator at temperature $T$ (in frequency space this is the fluctuation–dissipation theorem of Section 3.4). Expanding,

$$
\frac{\omega}{2}\coth\frac{\omega}{2T}=T\Big[1+\frac{1}{12}\Big(\frac{\omega}{T}\Big)^2-\frac{1}{720}\Big(\frac{\omega}{T}\Big)^4+\dots\Big].
$$

The leading term gives $-\partial_tC_T=T\,G$, which is (3.13) for $t>0$: equipartition, every mode carrying energy $T$. Since $\omega_k^2\sin\omega_kt=-\partial_t^2\sin\omega_kt$, the next term is

$$
{-}\frac{1}{T}\,\partial_tC_T=G-\frac{1}{12T^2}\,\partial_t^2G+O(T^{-4}),
$$

with $\hbar^2$ multiplying the correction when units are restored. The expansion is useful only if $T$ exceeds the highest frequency retained, here about $1/s$ because of the receiver window.

**(b)** A direct evaluation of the sums (401 time samples) gives, with $\max\lvert G\rvert=0.278$ on this interval:

| $T$ | $\max\lvert-\partial_tC_T/T-G\rvert$ | after the $1/12T^2$ correction |
|---|---|---|
| 50 | $1.3\times10^{-4}$ | $4\times10^{-8}$ |
| 10 | $3.1\times10^{-3}$ | $2.6\times10^{-5}$ |
| 2 | $6.8\times10^{-2}$ | $1.1\times10^{-2}$ |
| 0.5 | 0.59 | 0.68 (no improvement) |

The first column scales as $T^{-2}$ and the second as $T^{-4}$ between $T=50$ and 10, as the expansion predicts. At $T=50$ the two curves are indistinguishable on a plot: zero until $t=x=3$, then the oscillating wake $\tfrac12J_0(m\sqrt{t^2-x^2})$ smoothed by the receiver. At $T=0.5$, below the gap $m=1$ so that every mode is in the quantum regime, the scaled correlation derivative is several times too large, its high-frequency content is over-weighted by $\omega/2T$, and it is not zero before the arrival: its maximum for $t<2$ is $1.6\times10^{-2}$, against $10^{-7}$ for $G$ (and $3\times10^{-5}$ at $T=2$). The series has broken down, since the widest retained frequencies have $\omega/T\approx10$.

**(c)** At $T=0$, $\coth\to1$ and $-\partial_tC_0=\frac1L\sum_k\tfrac12\cos(kx)\sin(\omega_kt)$. In the continuum with $m=0$,

$$
{-}\partial_tC_0=\frac{1}{2\pi}\int_0^\infty\cos(kx)\sin(kt)\,dk=\frac{1}{4\pi}\Big[\mathrm P\frac{1}{t+x}+\mathrm P\frac{1}{t-x}\Big]=\frac{1}{2\pi}\,\frac{t}{t^2-x^2},
$$

using $\int_0^\infty\sin(ku)\,dk=\mathrm P(1/u)$. The lattice sums give

| $(t,x)$ | lattice | $t/2\pi(t^2-x^2)$ |
|---|---|---|
| (2, 6) | $-0.01005$ | $-0.00995$ |
| (10, 4) | $0.018950$ | $0.018947$ |
| (1, 8) | $-0.002541$ | $-0.002526$ |

(the residual per cent differences at spacelike points are the effect of the receiver width $s$). The classical Green's function for these parameters is $\tfrac12\theta(t-\lvert x\rvert)$: zero at the first and third points, which are outside the cone. The vacuum correlation is not zero there. It is a smooth algebraic function with a pole on the cone and no step. It is *not* causal, and there is no contradiction: it is the derivative of $D_1$, the symmetrised vacuum correlation of Problem 4(c), which is non-zero at spacelike separation, while the commutator still vanishes there.

**(d)** Noise interferometry (correlating the ambient field at two receivers to obtain the response of one to a source at the other) rests on equipartition, $\tfrac12\omega\coth(\omega/2T)\to T$, which makes the noise spectrum proportional to the imaginary part of the response at every frequency with the same constant. In the ground state the weighting is $\omega/2$ instead: the correlation still contains all the information in $\operatorname{Im}\tilde G_R$, but to recover $G_R$ one must divide the spectrum by $\tfrac12\omega\coth(\omega/2T)$ frequency by frequency, not just differentiate in time, and the raw time-domain correlation has acausal-looking precursors. The crossover is at $\hbar\omega\approx2k_BT$. At 10 mK, $k_BT/h=208$ MHz, so modes above roughly 0.4 GHz are in the quantum regime; a 5 GHz superconducting resonator has $\hbar\omega/k_BT=24$. Seismic noise is at the other extreme, with $\hbar\omega/k_BT\sim10^{-13}$, and the classical relation is exact for all practical purposes; its difficulties are the uneven distribution of sources, not quantum mechanics.

## Problem 13 ★★★ Casimir energy of a massive field, with a lattice cutoff

**(a)** With $F(n)=\tfrac12\sqrt{m^2+n^2\pi^2/L^2}$, the zero-point energy is $E_0=\sum_{n\ge1}F(n)$ and Abel–Plana gives

$$
E_0=\int_0^\infty F(n)\,dn-\tfrac12F(0)+i\int_0^\infty\frac{F(it)-F(-it)}{e^{2\pi t}-1}\,dt .
$$

*First term.* With $k=n\pi/L$, $\int_0^\infty F\,dn=\dfrac L\pi\displaystyle\int_0^\infty\tfrac12\omega_k\,dk=L\int_{-\infty}^{\infty}\frac{dk}{2\pi}\frac{\omega_k}{2}=\rho_{\rm vac}L$: the divergent bulk energy, proportional to $L$ (a regulator is understood; the formula is applied to the regulated sum).

*Second term.* $-\tfrac12F(0)=-m/4$: independent of $L$, a surface energy of $-m/8$ per wall.

*Third term.* For $t<mL/\pi$ the square root is real and the same for $\pm it$, so the numerator vanishes. For $t>mL/\pi$ the function has a branch cut and $F(it)-F(-it)=\tfrac12\cdot2i\sqrt{t^2\pi^2/L^2-m^2}$. With $i\cdot i=-1$ and $y=\pi t/L$:

$$
E_{\rm Cas}(L)=-\frac{L}{\pi}\int_m^\infty\frac{\sqrt{y^2-m^2}}{e^{2Ly}-1}\,dy .
$$

It is finite without any regulator: the Bose-like factor cuts the integral off at $y\sim1/L$. Expanding $(e^{2Ly}-1)^{-1}=\sum_{n\ge1}e^{-2nLy}$ and using the given integral with $b=2nL$:

$$
E_{\rm Cas}(L)=-\frac{m}{2\pi}\sum_{n=1}^\infty\frac{K_1(2nmL)}{n}.
$$

The $n$-th term has the form of a contribution from a path that crosses the cavity $2n$ times, of length $2nL$.

**(b)** For $mL\ll1$, $K_1(z)\to1/z$ and $E_{\rm Cas}\to-\dfrac{m}{2\pi}\displaystyle\sum_n\frac{1}{2n^2mL}=-\frac{\zeta(2)}{4\pi L}=-\frac{\pi}{24L}$, which is (5.3). For $mL\gg1$, $K_1(z)\to\sqrt{\pi/2z}\,e^{-z}$ and the first term dominates:

$$
E_{\rm Cas}\to-\sqrt{\frac{m}{16\pi L}}\;e^{-2mL}.
$$

The effect is exponentially small once the walls are further apart than the Compton wavelength: vacuum correlations of a massive field decay as $e^{-mr}$, (3.3), and the walls cannot "see" each other. Numerically for $m=0.1$: at $L=5$ the series gives $-0.01097$ (the massless value is $-0.02618$); at $L=20$, $-1.999\times10^{-4}$ against the asymptotic $-1.83\times10^{-4}$; at $L=60$, $-3.65\times10^{-8}$ against $-3.54\times10^{-8}$.

**(c)** On the chain, $E_0(N)=\tfrac12\sum_{n=1}^N\sqrt{m^2+4\sin^2(n\pi/2L)}$ with $L=N+1$ is finite, and for large $L$ has the form $\rho L+\sigma+E_{\rm Cas}(L)+\dots$, in which $\rho$ and $\sigma$ depend on the lattice (for $m=0$, $\rho=2/\pi$ and $\sigma=-\tfrac12$ by (5.5)) and far exceed the Casimir term. A second difference in $L$ annihilates any term of the form $\rho L+\sigma$ exactly, without needing to know $\rho$ or $\sigma$, and leaves $E''_{\rm Cas}(L)$ up to corrections of relative order $1/L^2$. From (a), with $z=2nmL$ and $K_1''(z)=K_1(z)(1+2/z^2)+K_0(z)/z$,

$$
\frac{d^2E_{\rm Cas}}{dL^2}=-\frac{2m^3}{\pi}\sum_{n\ge1}n\,K_1''(2nmL)\ \xrightarrow{\ m\to0\ }\ -\frac{\pi}{12L^3}.
$$

Results (ratio of the lattice second difference to the continuum $E''_{\rm Cas}$):

| $m$ | $L=20$ | $L=40$ | $L=80$ |
|---|---|---|---|
| 0 | 1.0031 | 1.0008 | 1.0002 |
| 0.02 | 1.0033 | 1.0009 | 1.0004 |
| 0.05 | 1.0041 | 1.0020 | 1.0019 |
| 0.1 | 1.008 | 1.007 | 1.01 |

For example at $m=0.05$, $L=40$ the second difference is $-1.3713\times10^{-6}$ against $-1.3686\times10^{-6}$, in a zero-point energy of about 25. The agreement is at the level of the expected lattice corrections. For $m=0$ the ratio is $1+(1+\pi^2/40)/L^2$: the 1 comes from replacing a second derivative of $1/L$ by a second difference, and the $\pi^2/40$ from the next term of the cotangent formula; this gives 1.0031, 1.0008, 1.0002, as found. For $m\neq0$ there is an additional lattice correction of relative order $m^2$, which arises because on the lattice an evanescent wave decays as $e^{-\kappa x}$ with $2\sinh(\kappa/2)=m$, so that $\kappa<m$ slightly. The entry at $m=0.1$, $L=80$ is a difference of $2.5\times10^{-11}$ between numbers of order 50 and is at the limit of double precision; for larger $mL$ the method fails for that reason and extended precision would be needed. The lesson is the same as in Section 5: a physical cutoff makes everything finite, the cutoff-dependent pieces are extensive or constant, and the universal piece is what is left.

**(d)** The electron's reduced Compton wavelength is $\hbar/m_ec=386$ fm, so at $a=1\ \mu$m, $2m_ea=2\times10^{-6}/3.86\times10^{-13}=5.2\times10^6$. Its contribution is suppressed by $e^{-2m_ea}\approx e^{-5.2\times10^6}\approx10^{-2.2\times10^6}$ relative to a massless field (the power-law prefactor and the fermionic sign and boundary conditions do not matter at this level). Every massive field is frozen out exponentially at separations beyond its Compton wavelength, so at laboratory distances only massless fields contribute, and the photon is the only one that couples to plates.

## Problem 14 ★★★ The mass dependence of the area law

**(a)** With `block_entropy_1d(2000, mu, 300)` from script 04 (block of 300 sites in a ring of 2000, so the block is at least 7 correlation lengths long in every case):

| $\mu$ | $S_{\rm 1D}$ | slope $\Delta S/\Delta\ln\mu$ to the next row |
|---|---|---|
| 0.4 | 0.3333 | $-0.306$ |
| 0.2 | 0.5453 | $-0.324$ |
| 0.1 | 0.7702 | $-0.331$ |
| 0.05 | 0.9993 | $-0.3325$ |
| 0.025 | 1.2298 | |

The slope tends to $-\tfrac13$, that is $-\tfrac16\ln\mu$ per end, as quoted. Compare the massless result of script 04, $S=\tfrac13\ln\ell$: the correlation length $1/\mu$ takes over from the block length $\ell$ once $\ell\gg1/\mu$.

**(b)** In the limit of a long strip edge the sum over $k_y$ becomes an integral, and with two boundaries of length $N_y$ each,

$$
\sigma(m)=\frac{1}{2N_y}\sum_{k_y}S_{\rm 1D}\big(\mu(k_y)\big)\to\frac12\int_{-\pi}^{\pi}\frac{dk_y}{2\pi}\,S_{\rm 1D}\Big(\sqrt{m^2+4\sin^2(k_y/2)}\Big).
$$

At $m=0$ the integrand has only an integrable logarithmic singularity at $k_y=0$, so $\sigma(0)$ is finite: it is a number of order 0.1 fixed by the whole Brillouin zone, that is, by the lattice. Now differentiate with respect to $m^2$. Since $\partial\mu^2/\partial m^2=1$,

$$
\frac{d\sigma}{d(m^2)}=\frac12\int\frac{dk_y}{2\pi}\frac{dS_{\rm 1D}}{d(\mu^2)},\qquad\frac{dS_{\rm 1D}}{d(\mu^2)}\simeq-\frac{1}{6\mu^2}\quad(\mu\ll1).
$$

For small $m$ the integral is dominated by $\lvert k_y\rvert\lesssim m$, where $\mu^2\simeq m^2+k_y^2$ and the small-$\mu$ form is valid; the rest of the zone contributes a finite constant to $d\sigma/d(m^2)$, which is subleading. Then

$$
\frac{d\sigma}{d(m^2)}\simeq-\frac{1}{12}\int_{-\infty}^{\infty}\frac{dk_y}{2\pi}\frac{1}{m^2+k_y^2}=-\frac{1}{24\,m},\qquad\text{so}\qquad\sigma(m)=\sigma(0)-\frac{m}{12}+O(m^2).
$$

The entropy per unit boundary length falls linearly with the mass, with coefficient $-\tfrac1{12}$ in units of the inverse lattice spacing. (In two space dimensions the area-law term is $\propto1/a$ with a non-universal coefficient, and the first universal correction is $-m/12$ per unit length; this is a known result for a free scalar, obtained here from the transverse-mode decomposition.)

**(c)** Summing `block_entropy_1d(1024, mu, 120)` over the shifted grid:

| $m$ | 0.05 | 0.1 | 0.15 | 0.2 | 0.3 | 0.4 |
|---|---|---|---|---|---|---|
| $\sigma(m)$ | 0.07338 | 0.06950 | 0.06580 | 0.06229 | 0.05576 | 0.04988 |

The finite-difference slopes are $-0.0776$, $-0.0739$, $-0.0704$, $-0.0653$, $-0.0588$ at the midpoints $m=0.075$, 0.125, 0.175, 0.25, 0.35. A straight-line extrapolation of the first three to $m=0$ gives $-0.0830$; a quadratic fit to the first four values of $\sigma$ gives $\sigma(m)=0.07744-0.0830\,m+0.036\,m^2$. The prediction is $-1/12=-0.0833$: agreement to 0.4%. The intercept $\sigma(0)=0.0774$ agrees with the strip coefficient 0.0776 found in script 04 by a different extrapolation. Doubling or halving the number of transverse wavenumbers changes $\sigma(0.1)$ only in the eighth decimal place; the shifted grid avoids the $k_y=0$ mode, whose entropy grows as $-\tfrac13\ln m$. (For $m=0.05$ the strip is $wm=6$ correlation lengths wide, enough for saturation at the accuracy quoted.)

**(d)** The term $-m/12$ survives. It comes from $k_y\lesssim m\ll1$ and $\mu\ll1$, where the lattice dispersion is indistinguishable from the continuum one and only the universal coefficient $\tfrac16$ of the one-dimensional logarithm enters. The constant $\sigma(0)$ is an integral over the whole Brillouin zone, including $k_y\sim\pi$ where the dispersion is lattice-specific: on a triangular lattice, or with next-nearest-neighbour springs, it would take a different value. This is the pattern of Section 9 and of the Casimir calculation: the cutoff-dependent part (the area-law coefficient here, $\rho_\Lambda$ there, the zero-point energy $\tfrac98Nk_B\Theta_D$ of a crystal) is large and depends on microscopic detail, while the part that depends on long-wavelength physics (here on $m$) is universal and calculable in the continuum theory. In a crystal the cutoff is physical and the non-universal coefficient is a real, in principle measurable, property; for a fundamental field it is unknown, and the area-law coefficient of the vacuum is one of the open questions connecting field theory to gravity (the Bekenstein–Hawking entropy has the same area scaling, with the Planck length in the place of the spacing; whether it can be understood as entanglement entropy is taken up in Modules 27 and 28).
