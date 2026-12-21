# Module 12: Solutions

Worked solutions to [problems.md](problems.md). Equation numbers refer to the [module text](README.md). Numerical values were computed with CODATA constants; the two computational problems quote the output of the scripts described in them.

---

## Problem 1 ★ Composition of free propagators

**(a)** The product of the two kernels is

$$
\frac{m}{2\pi i\hbar\sqrt{t_1t_2}}\exp\left\{\frac{im}{2\hbar}\left[\frac{(x_2-x_1)^2}{t_2}+\frac{(x_1-x_0)^2}{t_1}\right]\right\}.
$$

Collect powers of $x_1$ in the bracket. With $1/t_r\equiv1/t_1+1/t_2=(t_1+t_2)/t_1t_2$ and $\bar x\equiv t_r\,(x_2/t_2+x_0/t_1)$,

$$
\frac{(x_2-x_1)^2}{t_2}+\frac{(x_1-x_0)^2}{t_1}=\frac{(x_1-\bar x)^2}{t_r}+\left[\frac{x_2^2}{t_2}+\frac{x_0^2}{t_1}-t_r\left(\frac{x_2}{t_2}+\frac{x_0}{t_1}\right)^2\right].
$$

The remainder in square brackets simplifies:

$$
x_2^2\left[\frac1{t_2}-\frac{t_1}{t_2(t_1+t_2)}\right]+x_0^2\left[\frac1{t_1}-\frac{t_2}{t_1(t_1+t_2)}\right]-\frac{2x_2x_0}{t_1+t_2}=\frac{(x_2-x_0)^2}{t_1+t_2}.
$$

The integral over $x_1$ is $\int e^{im(x_1-\bar x)^2/2\hbar t_r}dx_1=\sqrt{2\pi i\hbar t_r/m}$. Multiplying the prefactors,

$$
\frac{m}{2\pi i\hbar\sqrt{t_1t_2}}\sqrt{\frac{2\pi i\hbar\,t_1t_2}{m\,(t_1+t_2)}}=\sqrt{\frac{m}{2\pi i\hbar(t_1+t_2)}},
$$

so the result is $K_0(x_2,t_1+t_2;x_0,0)$.

**(b)** The composition law (1.2) must hold for any division of the time interval. The calculation shows that it holds for kernels normalised as $\sqrt{m/2\pi i\hbar t}$ and for no other power of $t$ or constant: a kernel $c\,t^{-1/2}e^{imx^2/2\hbar t}$ composes to $c^2\sqrt{2\pi i\hbar/m}\,(t_1+t_2)^{-1/2}e^{\dots}$, which equals $c\,(t_1+t_2)^{-1/2}e^{\dots}$ only if $c=\sqrt{m/2\pi i\hbar}$. The measure in (1.5) is one such factor per slice.

**(c)** With $\psi(x_a,0)=e^{-x_a^2/2\sigma^2}$,

$$
\psi(x_b,T)=\sqrt{\frac{m}{2\pi i\hbar T}}\int\exp\left[\frac{im(x_b-x_a)^2}{2\hbar T}-\frac{x_a^2}{2\sigma^2}\right]dx_a .
$$

The exponent is $-\tfrac12Ax_a^2+Bx_a+\tfrac{im}{2\hbar T}x_b^2$ with $A=1/\sigma^2-im/\hbar T$ and $B=-imx_b/\hbar T$; the Gaussian integral is $\sqrt{2\pi/A}\,e^{B^2/2A}$. Writing $\zeta=1+i\hbar T/m\sigma^2$, one has $A=-(im/\hbar T)\zeta$, the prefactor becomes $\zeta^{-1/2}$, and the exponent combines to $-x_b^2/2\sigma^2\zeta$:

$$
\psi(x_b,T)=\frac{1}{\sqrt{1+i\hbar T/m\sigma^2}}\exp\left[-\frac{x_b^2}{2\sigma^2\,(1+i\hbar T/m\sigma^2)}\right].
$$

As $T\to0^+$ this tends to $e^{-x_b^2/2\sigma^2}$, so $K_0$ acts as a delta function on smooth functions. The departure sets in on the time scale $T\sim m\sigma^2/\hbar$, the spreading time of Module 01 section 9.

## Problem 2 ★★ The Schrödinger equation from one time slice

With $x'=x+\eta$ and the potential evaluated, for the moment, at $x$,

$$
\psi(x,t+\varepsilon)=\sqrt{\frac{m}{2\pi i\hbar\varepsilon}}\int d\eta\;e^{im\eta^2/2\hbar\varepsilon}\left[1-\frac{i\varepsilon}{\hbar}V(x)+O(\varepsilon^2)\right]\left[\psi+\eta\,\psi'+\tfrac12\eta^2\psi''+\tfrac16\eta^3\psi'''+\tfrac1{24}\eta^4\psi''''+\dots\right],
$$

with $\psi$ and its derivatives evaluated at $(x,t)$. The Gaussian weight $w(\eta)=\sqrt{m/2\pi i\hbar\varepsilon}\,e^{im\eta^2/2\hbar\varepsilon}$ has variance $s^2=i\hbar\varepsilon/m$, so

$$
\langle1\rangle=1,\qquad\langle\eta\rangle=\langle\eta^3\rangle=0,\qquad\langle\eta^2\rangle=\frac{i\hbar\varepsilon}{m},\qquad\langle\eta^4\rangle=3\left(\frac{i\hbar\varepsilon}{m}\right)^2=O(\varepsilon^2).
$$

Each power of $\eta^2$ counts as one power of $\varepsilon$. Keeping terms through order $\varepsilon$:

$$
\psi+\varepsilon\,\partial_t\psi=\psi+\frac{i\hbar\varepsilon}{2m}\psi''-\frac{i\varepsilon}{\hbar}V\psi+O(\varepsilon^2).
$$

The terms of order $\varepsilon^0$ agree, which is the statement that the kernel is correctly normalised. The terms of order $\varepsilon$ give, after multiplying by $i\hbar/\varepsilon$,

$$
i\hbar\,\partial_t\psi=-\frac{\hbar^2}{2m}\psi''+V\psi .
$$

*Where $V$ is evaluated.* Replacing $V(x)$ by $V(x+c\eta)$ with $c=\tfrac12$ or 1 adds $-(i\varepsilon/\hbar)\,c\,\eta\,V'(x)$ to the first bracket. Its average against $\psi$ vanishes ($\langle\eta\rangle=0$) and against $\eta\psi'$ gives $\varepsilon\langle\eta^2\rangle=O(\varepsilon^2)$. So the choice is immaterial. A vector potential enters the exponent as $-(iq/\hbar)\,\eta\,A(x+c\eta)$ (the displacement in the step is $x-x'=-\eta$), with $\eta$ and not $\varepsilon$ in front. Expanding, the term $-(iq/\hbar)\,c\,\eta^2A'(x)$ has average $-(iq/\hbar)\,c\,(i\hbar\varepsilon/m)A'=(qc\,\varepsilon/m)A'$, which is of order $\varepsilon$ and depends on $c$. Different $c$ give Hamiltonians differing by a multiple of $(\hbar q/m)\,\partial_xA$, that is, different orderings of $\hat p$ and $A(\hat x)$; $c=\tfrac12$ gives the symmetric, Hermitian one.

## Problem 3 ★ Fresnel zones for fullerene molecules

**(a)** $m=720\times1.6605\times10^{-27}=1.196\times10^{-24}$ kg, so $\lambda=h/mv=6.626\times10^{-34}/(1.196\times10^{-24}\times220)=2.52\times10^{-12}$ m $=2.52$ pm.

**(b)** $L_1L_2/(L_1+L_2)=1.0\times1.25/2.25=0.556$ m, so $r_F=\sqrt{2.52\times10^{-12}\times0.556}=1.18\times10^{-6}$ m $=1.18\ \mu$m. The first zone, of diameter $2r_F=2.37\ \mu$m, spans about 24 grating periods. Paths through some two dozen slits arrive with phases within $\pi$ of the stationary one, so they interfere: the molecule's centre of mass is not localised to one slit by the geometry.

**(c)** $\lambda L_2/d=2.52\times10^{-12}\times1.25/10^{-7}=3.15\times10^{-5}$ m $=31.5\ \mu$m.

**(d)** The sphere has mass $\tfrac43\pi(0.5\times10^{-6})^3\times2000=1.05\times10^{-15}$ kg, so $\lambda=h/mv=2.9\times10^{-21}$ m and $r_F=\sqrt{2.9\times10^{-21}\times0.556}=4.0\times10^{-11}$ m. The bundle of paths that add coherently is narrower than an atom and $10^4$ times narrower than the sphere itself. No aperture in this geometry can offer the particle two alternatives inside one Fresnel zone, so its propagation is ray-like (classical); interference would require either far longer flight times or a far finer and more distant structure, before decoherence (Module 14) is even considered.

## Problem 4 ★★ What the oscillator kernel contains

**(a)** With $T=-i\tau$: $\sin\omega T=-i\sinh\omega\tau$, $\cos\omega T=\cosh\omega\tau$, and $iS_{\rm cl}/\hbar\to-S_E/\hbar$:

$$
K_E(x_b,x_a;\tau)=\sqrt{\frac{m\omega}{2\pi\hbar\sinh\omega\tau}}\exp\left\{-\frac{m\omega}{2\hbar\sinh\omega\tau}\left[(x_a^2+x_b^2)\cosh\omega\tau-2x_ax_b\right]\right\}.
$$

**(b)** For large $\omega\tau$: $\sinh\omega\tau=\tfrac12e^{\omega\tau}(1-e^{-2\omega\tau})$, $\coth\omega\tau=1+2e^{-2\omega\tau}+\dots$, $1/\sinh\omega\tau=2e^{-\omega\tau}+\dots$. Then

$$
K_E=\sqrt{\frac{m\omega}{\pi\hbar}}\,e^{-\omega\tau/2}\,e^{-m\omega(x_a^2+x_b^2)/2\hbar}\left[1+\frac{2m\omega}{\hbar}\,x_ax_b\,e^{-\omega\tau}+O(e^{-2\omega\tau})\right].
$$

Comparing with $\sum_n\varphi_n(x_b)\varphi_n(x_a)e^{-E_n\tau/\hbar}$:

$$
E_0=\tfrac12\hbar\omega,\quad\varphi_0(x)=\left(\frac{m\omega}{\pi\hbar}\right)^{1/4}e^{-m\omega x^2/2\hbar};\qquad
E_1=\tfrac32\hbar\omega,\quad\varphi_1(x)=\sqrt{\frac{2m\omega}{\hbar}}\,x\,\varphi_0(x).
$$

These are the results of Module 04. Continuing the expansion generates the whole Hermite series.

**(c)** With $\omega T=\pi-\eta$: $\sin\omega T=\sin\eta\simeq\eta$ and $\cos\omega T\simeq-1$, so from (2.4) and (2.5)

$$
K\simeq\sqrt{\frac{m\omega}{2\pi i\hbar\eta}}\exp\left[-\frac{im\omega}{2\hbar\eta}(x_a+x_b)^2\right].
$$

Set $u=x_a+x_b$ and $\alpha=m\omega/2\hbar\eta\to\infty$. Acting on a smooth function of $x_a$, the kernel $\sqrt{\alpha/i\pi}\,e^{-i\alpha u^2}$ oscillates ever faster away from $u=0$ and has total weight

$$
\sqrt{\frac{\alpha}{i\pi}}\int e^{-i\alpha u^2}du=\sqrt{\frac{\alpha}{i\pi}}\sqrt{\frac{\pi}{i\alpha}}=\frac1i=-i,
$$

so $K\to-i\,\delta(x_a+x_b)$. Hence $\psi(x,\pi/\omega)=-i\,\psi(-x,0)$ for any initial state: half a period produces a perfect inverted image with a phase $e^{-i\pi/2}$. Classically every trajectory from $x_a$ reaches $-x_a$ at that time whatever its momentum, a focus. The factor $-i$ is the $\pi/2$ phase advance on passing through a line focus, Morse (KMAH) index $\mu=1$ in (2.7). The same result follows from $\psi=\sum c_n\varphi_ne^{-i(n+1/2)\pi}=e^{-i\pi/2}\sum c_n(-1)^n\varphi_n$ and the parity $(-1)^n$ of $\varphi_n$.

## Problem 5 ★★ A box by the method of images: rays and modes

**(a)** Unfold the box by reflecting it repeatedly in its walls. A straight line in the unfolded space from $x_a$ to the image point $x_b+2nL$ is a classical path in the box with $2\lvert n\rvert$ reflections; a straight line to $-x_b+2nL$, of length $\lvert x_b+x_a-2nL\rvert$, is a path with an odd number of reflections. Since $K_0$ depends on the square of its argument, the first set of terms are the even-reflection paths with weight $+1$ and the second set the odd-reflection paths with weight $-1$: each reflection contributes a factor $-1$.

At $x_b=0$: using $K_0(-y)=K_0(y)$, the term $K_0(-x_a+2nL)=K_0(x_a-2nL)$ cancels the term $-K_0(x_a+2n'L)$ with $n'=-n$. At $x_b=L$: $K_0(L-x_a+2nL)$ cancels $-K_0(L+x_a+2n'L)$ with $n'=-n-1$, because $L+x_a-2(n+1)L=-(L-x_a+2nL)$. So $K_{\rm box}$ vanishes on both walls. It also satisfies the free Schrödinger equation inside and reduces to $\delta(x_b-x_a)$ as $T\to0$ (only the $n=0$ direct term has its singularity inside the box), so it is the propagator.

**(b)** The Fourier transform of the free kernel is $\tilde K_0(q)=e^{-i\hbar q^2T/2m}$. Poisson summation gives

$$
\sum_nK_0(y+2nL)=\frac{1}{2L}\sum_{k=-\infty}^{\infty}e^{-iE_kT/\hbar}\,e^{i\pi ky/L},\qquad E_k=\frac{\hbar^2\pi^2k^2}{2mL^2}.
$$

Apply it with $y=x_b-x_a$ and $y=x_b+x_a$ and subtract:

$$
K_{\rm box}=\frac{1}{2L}\sum_ke^{-iE_kT/\hbar}e^{i\pi kx_b/L}\left[e^{-i\pi kx_a/L}-e^{i\pi kx_a/L}\right]
  =\frac{1}{2L}\sum_ke^{-iE_kT/\hbar}e^{i\pi kx_b/L}\left(-2i\sin\frac{\pi kx_a}{L}\right).
$$

The $k=0$ term vanishes. Combining $k$ and $-k$, which have the same $E_k$: $(-2i\sin\theta_a)(e^{i\theta_b}-e^{-i\theta_b})=(-2i)(2i)\sin\theta_a\sin\theta_b=4\sin\theta_a\sin\theta_b$. Therefore

$$
K_{\rm box}=\sum_{j=1}^{\infty}\frac2L\sin\frac{j\pi x_b}{L}\sin\frac{j\pi x_a}{L}\,e^{-iE_jT/\hbar},
$$

the eigenfunction expansion with the box states of Module 03.

**(c)** A factor $-1=e^{-i\pi}=e^{-i\mu\pi/2}$ with $\mu=2$: a hard wall counts as two units of Morse index, against one unit ($e^{-i\pi/2}$) for a smooth turning point. This is the same distinction as in the Bohr–Sommerfeld rule of Module 07, where a hard wall contributes $\tfrac12$ and a soft turning point $\tfrac14$ to the quantum-number offset. The sum over images is a sum over ray arrivals (direct, once reflected, twice reflected, and so on); the sum over $j$ is a sum over normal modes; Poisson summation converts one into the other.

*How many terms.* Every image term has modulus $\sqrt{m/2\pi\hbar T}$ and every mode term has modulus at most $2/L$, so neither series converges absolutely: both define $K_{\rm box}$ as a distribution, to be applied to a wavefunction. Apply it to a packet with momenta up to $p_{\max}$. In the image sum, the term with displacement $y_n$ has a point of stationary phase in $x_a$ only if some momentum in the packet carries the particle that far, $\lvert y_n\rvert\lesssim p_{\max}T/m$; the other terms integrate to nearly zero. Since the image points are spaced by $L$ on average, the number of terms needed is

$$
N_{\rm rays}\approx1+\frac{p_{\max}T}{mL},
$$

the number of reflections the fastest component has undergone. In the mode sum the packet has appreciable overlap only with modes of $\hbar\pi j/L\lesssim p_{\max}$, so

$$
N_{\rm modes}\approx\frac{p_{\max}L}{\pi\hbar},
$$

independent of $T$. Here $N_{\rm rays}$, $N_{\rm modes}$ are numbers of terms (dimensionless) and $p_{\max}$ is the largest significant momentum in the packet (kg m/s). The ray sum is the more economical for $T\ll mL^2/\pi\hbar$ and the mode sum for $T\gg mL^2/\pi\hbar$; the crossover is the time $mL^2/\pi\hbar$, one quarter of the revival time $4mL^2/\pi\hbar$ after which every state in the box recurs. This is the seismological rule: body-wave (ray) sums for the early part of the record, normal-mode sums for the late part.

In imaginary time the statement becomes one about genuine convergence. With $T=-i\tau$ the image terms are Gaussians $\propto\exp[-m(2nL)^2/2\hbar\tau]$ and the mode terms decay as $\exp(-\hbar\pi^2j^2\tau/2mL^2)$: the image sum converges rapidly for $\tau\ll mL^2/\hbar$, the mode sum for $\tau\gg mL^2/\hbar$, and the equality of the two is Jacobi's identity for the theta function (the heat kernel on an interval). This is the mode–ray duality of Module 07 section 5.6 in its simplest exact form.

## Problem 6 ★★ The fixed-energy Green's function by stationary phase

**(a)** The phase is $f(t)=mx^2/2t+Et$. Then $f'(t)=-mx^2/2t^2+E=0$ at $t_*=x\sqrt{m/2E}=x/v$, the classical transit time. There,

$$
f(t_*)=\frac{mxv}{2}+\frac{mv^2}{2}\frac xv=mvx=\hbar kx,\qquad f''(t_*)=\frac{mx^2}{t_*^3}=\frac{mv^3}{x}>0 .
$$

The stationary-phase formula gives

$$
G_0\simeq\frac{1}{i\hbar}\sqrt{\frac{m}{2\pi i\hbar t_*}}\sqrt{\frac{2\pi i\hbar}{f''(t_*)}}\,e^{ikx}
  =\frac{1}{i\hbar}\sqrt{\frac{m\,x}{t_*\,mv^3}}\,e^{ikx}=\frac{1}{i\hbar v}\,e^{ikx}=\frac{m}{i\hbar^2k}\,e^{ikx},
$$

which is Module 01, equation (8.8), exactly. (The exact integral is a modified Bessel function of order $\tfrac12$, for which the leading asymptotic term is the whole function.)

**(b)** From $S_{\rm cl}=W-ET$ with $\partial W/\partial E=\tau(E)=T$: $\partial S_{\rm cl}/\partial T=(\partial W/\partial E-T)\,\partial E/\partial T-E=-E$. Differentiating again, $\partial^2S_{\rm cl}/\partial T^2=-\partial E/\partial T=-1/\tau'(E)$. Since $\tau'(E)=-\int dx/mv^3<0$, this is positive.

For the mixed derivative, $-\partial S_{\rm cl}/\partial x_a=p_a=p(x_a;E)$, so at fixed $T$

$$
  -\frac{\partial^2S_{\rm cl}}{\partial x_b\,\partial x_a}=\frac{\partial p_a}{\partial E}\left(\frac{\partial E}{\partial x_b}\right)_T=\frac{1}{v_a}\left(\frac{\partial E}{\partial x_b}\right)_T .
$$

Differentiating the constraint $T=\int_{x_a}^{x_b}dx/v(x,E)$ with respect to $x_b$ at fixed $T$: $0=1/v_b+\tau'(E)\,(\partial E/\partial x_b)_T$, so $(\partial E/\partial x_b)_T=-1/v_b\tau'$ and

$$
  -\frac{\partial^2S_{\rm cl}}{\partial x_b\,\partial x_a}=-\frac{1}{v_av_b\,\tau'(E)}=\frac{1}{v_av_b\,\lvert\tau'\rvert}.
$$

Insert the Van Vleck form (3.5) into (3.6). The phase $S_{\rm cl}+Et$ is stationary at the transit time for energy $E$, where it equals $W$ and has second derivative $1/\lvert\tau'\rvert$:

$$
G^R_{\rm sc}=\frac{1}{i\hbar}\sqrt{\frac{1}{2\pi i\hbar}\frac{1}{v_av_b\lvert\tau'\rvert}}\;\sqrt{2\pi i\hbar\,\lvert\tau'\rvert}\;e^{iW/\hbar}=\frac{1}{i\hbar\sqrt{v_av_b}}\exp\left[\frac i\hbar\int_{x_a}^{x_b}p\,dx\right],
$$

which is (3.7) for $x_b>x_a$; the other ordering follows by symmetry. Part (a) is the case of constant $v$.

**(c)** $\lvert G\rvert^2v(x_b)$ is independent of $x_b$: the probability flux carried away from the source is the same through every point, so the amplitude varies as $v^{-1/2}=(m/p)^{1/2}$. This is the transport equation of WKB (Module 07 section 5.1) and the conservation of energy flux along a ray tube; in one dimension there is no geometrical spreading and only the change of "impedance" $p(x)$ remains. The symmetric dependence on $v_a$ and $v_b$ is source–receiver reciprocity.

## Problem 7 ★★ A rubidium gravimeter and gradiometer

**(a)** $k=4\pi/\lambda=4\pi/(780.24\times10^{-9})=1.611\times10^7$ rad/m. Recoil velocity $\hbar k/m=1.0546\times10^{-34}\times1.611\times10^7/(86.909\times1.6605\times10^{-27})=1.18\times10^{-2}$ m/s. Largest separation $v_rT=1.18$ mm. Phase $kgT^2=1.611\times10^7\times9.81\times(0.1)^2=1.58\times10^6$ rad.

**(b)** $\delta g=\delta\varphi/kT^2=10^{-3}/(1.611\times10^7\times10^{-2})=6.2\times10^{-9}\ \text{m/s}^2=0.62\ \mu$Gal, a fraction $6.3\times10^{-10}$ of $g$.

**(c)** For any smooth $f$, $f(t-h)-2f(t)+f(t+h)=h^2f''(t)+\tfrac1{12}h^4f''''(t)+O(h^6)$. Apply it at $t=T$ with $h=T$. From the equation of motion, $\ddot{\bar z}(T)=-g+\Gamma\bar z(T)$ and $\bar z''''=\Gamma\ddot{\bar z}=-\Gamma g+O(\Gamma^2)$. To zeroth order in $\Gamma$, $\bar z(T)=z_0+\bar v_0T-\tfrac12gT^2$. Hence

$$
\bar z(0)-2\bar z(T)+\bar z(2T)=T^2\left[-g+\Gamma\left(z_0+\bar v_0T-\tfrac12gT^2\right)\right]-\tfrac1{12}\Gamma gT^4+O(\Gamma^2),
$$

and multiplying by $k$,

$$
\Delta\varphi=-kT^2\left[g-\Gamma(z_0+\bar v_0T)+\left(\tfrac12+\tfrac1{12}\right)\Gamma gT^2\right]=-kT^2\left[g-\Gamma(z_0+\bar v_0T)+\tfrac7{12}\Gamma gT^2\right],
$$

which is (W1.3). The $O(h^6)$ term involves the sixth derivative, of order $\Gamma^2$.

**(d)** The bracket is $g-\Gamma h_{\rm eff}$ with $h_{\rm eff}=z_0+\bar v_0T-\tfrac7{12}gT^2$, the value of $g(z)=g-\Gamma z$ at height $h_{\rm eff}$. With $z_0=0$ and $\bar v_0=v_r/2=5.9$ mm/s (one arm is at rest, the other has the recoil velocity): $h_{\rm eff}=0.6\ \text{mm}-57.2\ \text{mm}=-5.7$ cm. The instrument reports $g$ at a point 5.7 cm below the release point. Ignoring the gradient misassigns $g$ by $\Gamma\lvert h_{\rm eff}\rvert=3.086\times10^{-6}\times0.057=1.7\times10^{-7}\ \text{m/s}^2$, a fraction $1.8\times10^{-8}$, some thirty times the single-shot resolution of (b).

**(e)** The two clouds have the same $\bar v_0$ and $T$ and differ by $\Delta z$ in $z_0$, so from (W1.3) $\Delta\varphi_{\rm upper}-\Delta\varphi_{\rm lower}=k\Gamma\Delta z\,T^2=1.611\times10^7\times3.086\times10^{-6}\times1.0\times10^{-2}=0.50$ rad. Vibration of the mirror that defines the optical wavefronts, the dominant noise of a single gravimeter, shifts both phases equally and cancels in the difference. The gradiometer therefore measures $\Gamma$, and changes in it due to nearby masses, on a moving or noisy platform.

## Problem 8 ★ Flux, fringes and SQUIDs

**(a)** $\Phi=B\pi r^2=2.15\times\pi\times(0.5\times10^{-6})^2=1.69\times10^{-12}$ Wb. In units of $h/e=4.136\times10^{-15}$ Wb this is 408: the Aharonov–Bohm phase is $408\times2\pi$. An absolute shift of that size cannot be read from a periodic pattern; Chambers used a tapered whisker, whose flux varies along its length, so that the fringes are tilted by an amount that measures the change of enclosed flux.

**(b)** $\Phi=50\times10^{-6}\times10^{-8}=5.0\times10^{-13}$ Wb, which is $5.0\times10^{-13}/2.068\times10^{-15}=242$ flux quanta. Tilting the loop by a milliradian away from the perpendicular changes the flux by only $242\,(1-\cos10^{-3})\approx10^{-4}\,\Phi_s$, but tilting it by a milliradian when it lies nearly parallel to the field changes it by $0.24\,\Phi_s$, and turning it over sweeps through 484 periods. Because the response (4.6) is periodic, a moving sensor must count flux quanta without losing lock, which sets a slew-rate requirement on its feedback electronics; measurements at the $10^{-6}\,\Phi_s$ level are made with the sensor fixed inside magnetic shields, as in a rock magnetometer.

**(c)** $B=\mu_0\mathcal M/2\pi r^3=(4\pi\times10^{-7})(10^{-10})/(2\pi\times10^{-6})=2.0\times10^{-11}$ T. The flux is $2.0\times10^{-11}\times10^{-8}=2.0\times10^{-19}$ Wb $=9.7\times10^{-5}\,\Phi_s$. With noise $10^{-6}\,\Phi_s/\sqrt{\text{Hz}}$ the signal-to-noise ratio is about 100 in a 1 Hz bandwidth, for the bare loop. Rock magnetometers gain several orders of magnitude over this with pickup coils that enclose the sample.

## Problem 9 ★★★ The fluctuation determinant of an instanton

**(a)** The instanton satisfies $m\,d^2\bar x/d\tau^2=V'(\bar x)$. Differentiating with respect to $\tau$: $m\,d^2(\bar x')/d\tau^2=V''(\bar x)\,\bar x'$, that is, $(-\partial_\tau^2+W)\,\bar x'=0$. The zero mode exists because the action does not depend on where the instanton is centred.

**(b)** Far from the centre $W\to\omega^2$ and solutions are $e^{\pm\omega\tau}$. Given $u$, the second solution is $v(\tau)=u(\tau)\int_0^\tau ds/u(s)^2$, which is odd because $u$ is even, and has $uv'-u'v=1$. For $\tau\to+\infty$ write $v\to c\,e^{\omega\tau}$: then $uv'-u'v=Ae^{-\omega\tau}c\,\omega e^{\omega\tau}+\omega Ae^{-\omega\tau}c\,e^{\omega\tau}=2\omega Ac=1$, so

$$
v(\tau)\to\pm\frac{e^{\omega\lvert\tau\rvert}}{2\omega A}\qquad(\tau\to\pm\infty).
$$

The solution with $\psi(-\mathcal T/2)=0$, $\psi'(-\mathcal T/2)=1$ is

$$
\psi(\tau)=u(-\tfrac{\mathcal T}2)\,v(\tau)-v(-\tfrac{\mathcal T}2)\,u(\tau),
$$

since its value at $-\mathcal T/2$ is zero and its slope there is the Wronskian. Write $u_e=u(\mathcal T/2)=Ae^{-\omega\mathcal T/2}$ and $v_e=v(\mathcal T/2)=e^{\omega\mathcal T/2}/2\omega A$. By parity $u(-\mathcal T/2)=u_e$ and $v(-\mathcal T/2)=-v_e$, so $\psi(\tau)=u_ev(\tau)+v_eu(\tau)$ and

$$
\psi(\tfrac{\mathcal T}2)=2u_ev_e=\frac1\omega .
$$

For $M_0$ the corresponding solution is $\psi_0(\tau)=\sinh[\omega(\tau+\mathcal T/2)]/\omega$, with $\psi_0(\mathcal T/2)=\sinh(\omega\mathcal T)/\omega\simeq e^{\omega\mathcal T}/2\omega$. Hence $\det M/\det M_0=2e^{-\omega\mathcal T}$.

**(c)** Let $g(\tau,s)=u(s)v(\tau)-v(s)u(\tau)$. It satisfies $M_\tau g=0$, $g(\tau,\tau)=0$ and $\partial_\tau g\vert_{s=\tau}=1$. Define $\chi(\tau)=\int_{-\mathcal T/2}^\tau g(\tau,s)\,\psi(s)\,ds$. Then $\chi'=\int\partial_\tau g\,\psi\,ds$ and $\chi''=\psi+\int\partial_\tau^2g\,\psi\,ds=\psi+W\chi$, so $M\chi=-\psi$, with $\chi=\chi'=0$ at $-\mathcal T/2$. Therefore $\psi_\lambda=\psi-\lambda\chi$ satisfies $M\psi_\lambda=\lambda\psi=\lambda\psi_\lambda+O(\lambda^2)$ with the required initial conditions. At the far end,

$$
\chi(\tfrac{\mathcal T}2)=\int_{-\mathcal T/2}^{\mathcal T/2}\left[u(s)v_e-v(s)u_e\right]\left[u_ev(s)+v_eu(s)\right]ds
  =v_e^2\int u^2\,ds-u_e^2\int v^2\,ds,
$$

the cross terms cancelling identically. The first integral is 1 by normalisation. The second is dominated by the ends: $\int v^2ds\simeq2\int^{\mathcal T/2}e^{2\omega s}ds/4\omega^2A^2=e^{\omega\mathcal T}/4\omega^3A^2$, so $u_e^2\int v^2=1/4\omega^3$, which is negligible beside $v_e^2=e^{\omega\mathcal T}/4\omega^2A^2$. The eigenvalue condition $\psi_\lambda(\mathcal T/2)=0$ reads $1/\omega=\lambda\,e^{\omega\mathcal T}/4\omega^2A^2$:

$$
\lambda_0=4\omega A^2\,e^{-\omega\mathcal T}.
$$

It is positive and exponentially small: the Dirichlet walls slightly squeeze the would-be zero mode. First-order perturbation theory in $\lambda$ is justified because $\lambda_0$ is far below the next eigenvalue, which is of order $\omega^2$.

**(d)** Dividing, $\det{}'M/\det M_0=2e^{-\omega\mathcal T}/4\omega A^2e^{-\omega\mathcal T}=1/2\omega A^2$, independent of $\mathcal T$. From (6.6),

$$
K=\sqrt{\frac{S_0}{2\pi\hbar}}\sqrt{2\omega}\,A=\sqrt{\frac{S_0}{2\pi\hbar}}\sqrt{2\omega}\;C\sqrt{\frac{m}{S_0}}=C\sqrt{\frac{m\omega}{\pi\hbar}},
\qquad
\Delta E=2\hbar Ke^{-S_0/\hbar}=2\hbar\,C\sqrt{\frac{m\omega}{\pi\hbar}}\;e^{-S_0/\hbar}.
$$

Dimensions: $C$ is a velocity and $\sqrt{m\omega/\hbar}$ an inverse length, so $K$ is a rate. The result has a transparent reading: $\sqrt{m\omega/\pi\hbar}$ is the oscillator ground-state probability density at the bottom of the well, and $C$ is the coefficient of the instanton's approach to it.

For (6.1), $\bar x=a\tanh(\omega\tau/2)$ and $\bar x'=(a\omega/2)\operatorname{sech}^2(\omega\tau/2)\to2a\omega\,e^{-\omega\lvert\tau\rvert}$, so $C=2a\omega$. With $S_0=\tfrac23m\omega a^2$, $C^2m\omega/\pi\hbar=4a^2\omega^3m/\pi\hbar=6\omega^2S_0/\pi\hbar$, and

$$
\Delta E=2\hbar\omega\sqrt{\frac{6S_0}{\pi\hbar}}\;e^{-S_0/\hbar},
$$

which is (6.7). As checks, $A^2=C^2m/S_0=6\omega$, $\det{}'M/\det M_0=1/12\omega^2$ and $\lambda_0=24\omega^2e^{-\omega\mathcal T}$; script 03 finds these numerically (for $\omega\mathcal T=20$: $\det M/\det M_0=4.123\times10^{-9}$ against $2e^{-20}=4.122\times10^{-9}$, and $\lambda_0=4.946\times10^{-8}\omega^2$ against $4.947\times10^{-8}\omega^2$).

## Problem 10 ★★ How big is a ring polymer?

**(a)** Put $\mathcal L=\beta\hbar$. In the closed-path ensemble the path goes from $x(0)$ to $x(\tau)$ in imaginary time $\tau$ and returns in $\mathcal L-\tau$. With $y=x(\tau)-x(0)$ the weight is the product of two free Euclidean kernels (5.3),

$$
K_E^{(0)}(y;\tau)\,K_E^{(0)}(-y;\mathcal L-\tau)\propto\exp\left[-\frac{my^2}{2\hbar}\left(\frac1\tau+\frac1{\mathcal L-\tau}\right)\right],
$$

a Gaussian in $y$ with variance $\langle y^2\rangle=(\hbar/m)\,\tau(\mathcal L-\tau)/\mathcal L=(\hbar/m)\,\tau\,(1-\tau/\beta\hbar)$.

The radius of gyration about the centroid $x_c=\mathcal L^{-1}\int x\,d\tau$ obeys the identity $R_g^2=\mathcal L^{-1}\int\langle(x(\tau)-x_c)^2\rangle d\tau=(2\mathcal L^2)^{-1}\iint\langle[x(\tau)-x(\tau')]^2\rangle\,d\tau\,d\tau'$. By translation invariance along the ring the double integral is $\mathcal L\int_0^{\mathcal L}\langle y^2\rangle_s\,ds$, so

$$
R_g^2=\frac{1}{2\mathcal L}\int_0^{\mathcal L}\frac\hbar m\,s\left(1-\frac s{\mathcal L}\right)ds=\frac{\hbar}{2m\mathcal L}\left(\frac{\mathcal L^2}{2}-\frac{\mathcal L^2}{3}\right)=\frac{\hbar\mathcal L}{12m}=\frac{\beta\hbar^2}{12m}.
$$

In terms of the thermal wavelength, $\Lambda^2=2\pi\beta\hbar^2/m$, so $R_g=\Lambda/\sqrt{24\pi}=0.115\,\Lambda$.

**(b)**

| Particle | $T_{\rm th}$ (K) | $\Lambda$ (Å) | $R_g$ (Å) |
|---|---|---|---|
| proton | 300 | 1.00 | 0.116 |
| $^4$He | 4.2 | 4.26 | 0.49 |
| $^4$He | 2.17 | 5.92 | 0.68 |

For example, for helium at 2.17 K: $\Lambda=6.626\times10^{-34}/\sqrt{2\pi\times6.646\times10^{-27}\times1.381\times10^{-23}\times2.17}=5.92\times10^{-10}$ m.

**(c)** $n=145/6.646\times10^{-27}=2.18\times10^{28}\ \text{m}^{-3}$, so $n^{-1/3}=3.58$ Å, and $n\Lambda^3=4.5$ at 2.17 K (the ideal-gas condensation criterion is 2.61).

$R_g$ describes a ring that closes on itself, the path of a distinguishable particle. For identical bosons the trace also includes paths in which particle $i$ ends where particle $j$ started, with $j$ ending at $i$ or passing the displacement on to a third particle. The cost of such an open segment covering a distance $d$ in imaginary time $\beta\hbar$ is, from the free kernel, $\exp(-md^2/2\beta\hbar^2)=\exp(-\pi d^2/\Lambda^2)$: the relevant length is the end-to-end spread $\sqrt{\beta\hbar^2/m}=\Lambda/\sqrt{2\pi}=2.4$ Å at 2.17 K, not $R_g$. For $d=3.58$ Å the factor is $e^{-1.15}=0.32$ at 2.17 K and $0.11$ at 4.2 K. Near 2 K exchange is therefore unsuppressed, permutation cycles involving many atoms proliferate, and when they span the sample the liquid is superfluid (the $\lambda$ transition at 2.17 K). The interatomic repulsion, neglected in this estimate, lowers the transition below the ideal-gas value of 3.1 K but does not change the mechanism.

## Problem 11 ★★ Computational: tunnelling in real time

A minimal extension, appended to script 01 so that its grid `x`, `N`, `DX`, time step `EPS` and free kernel `K_free` are in scope ($N=1024$, $\varepsilon=\pi/32$, units $\hbar=m=\omega=1$):

```python
from scipy.linalg import eigh

a = 2.5
V = (x**2 - a**2)**2 / (8 * a**2)
hk = np.exp(-0.5j * V * EPS)
U = hk[:, None] * K_free * hk[None, :]          # unitary short-time kernel
# exact eigenstates on the same grid (sinc DVR, as in script 03)
idx = np.arange(N); dd = idx[:, None] - idx[None, :]
kin = np.where(dd == 0, np.pi**2 / 3, 2 * (-1.0)**dd / np.where(dd == 0, 1, dd)**2) / (2 * DX**2)
E, W = eigh(kin + np.diag(V), subset_by_index=[0, 3])
left = (W[:, 0] + W[:, 1]) / np.sqrt(2)
if np.sum(left**2 * x) > 0:                      # choose the combination with <x> < 0
    left = (W[:, 0] - W[:, 1]) / np.sqrt(2)
U8 = np.linalg.matrix_power(U, 8)                # sample every 8 steps
psi = left.astype(complex); PR = []
for s in range(170):
    psi = U8 @ psi
    PR.append(np.sum(np.abs(psi[x > 0])**2))
```

**(a)** Diagonalisation gives $E_0=0.41981$, $E_1=0.48075$, $E_2=1.0505$, $E_3=1.4768$ (units $\hbar\omega$), so $\Delta E=0.06094\,\hbar\omega$ and $\pi\hbar/\Delta E=51.55/\omega$. Starting from the localised combination, $P_R(t)$ follows $P_{\max}\sin^2(\Delta E\,t/2\hbar)$ and first peaks at $t=51.8/\omega$ with $P_R=0.984$. The time agrees with $\pi\hbar/\Delta E$ within the sampling interval of $8\varepsilon=0.79/\omega$ and the Trotter shift of the levels (relative size about $\varepsilon^2/24\sim4\times10^{-4}$ for the well frequency, somewhat larger for the splitting). The maximum is 0.984 and not 1 because at $S_0/\hbar=4.2$ the combinations $(\varphi_0\pm\varphi_1)/\sqrt2$ are not confined to one side: each has 1.6% of its probability across the barrier.

**(b)** The Gaussian $\pi^{-1/4}e^{-(x+a)^2/2}$ has only 92% of its norm in the lowest doublet. $P_R(t)$ again rises to a first broad maximum, 0.99 at $t\approx49.5/\omega$, but carries a ripple of amplitude up to 0.1 with period 10 to 11 $\omega^{-1}$, that is $2\pi\hbar/(E_2-E_0)$ and $2\pi\hbar/(E_2-E_1)$. The remaining 8% is mostly in $\varphi_2$ (6%) and $\varphi_3$, states above the barrier top ($V_0=0.78\,\hbar\omega$), which are not localised in either well and move on the time scale of the well frequency. Tunnelling at the rate $\Delta E/\hbar$ is a property of the doublet; a state prepared with weight outside it shows faster, non-tunnelling dynamics as well. The ammonia maser works because the molecule is prepared in the doublet and nothing else is thermally accessible.

**(c)** $\sum\lvert\psi\rvert^2\Delta x$ stays equal to 1 to about $10^{-12}$ over the whole run, as it must since $U$ is a product of unitary matrices. This is not automatic: the continuous free kernel has constant modulus, and truncating it to a finite grid, or sampling the chirp $e^{im(x-x')^2/2\hbar\varepsilon}$ too coarsely, gives a matrix that is far from unitary. The sampled kernel is exactly unitary only on a periodic grid with $\varepsilon=mL\,\Delta x/2\pi\hbar$, where it is the discrete Fourier representation of $e^{-i\hat p^2\varepsilon/2m\hbar}$ on the grid momenta. For other time steps the kinetic factor should be applied in momentum space (the split-step method), which is the same matrix product evaluated without sampling the chirp.

## Problem 12 ★★ Second-order perturbation theory from the generating functional

**(a)** Write $Z_0[J]/Z_0[0]=e^{Q}$ with $Q=(1/2\hbar)\iint J\,D\,J$, and $\partial_i\equiv\hbar\,\delta/\delta J(\tau_i)$. Then $\partial_iQ=\int D(\tau_i-\tau')J(\tau')\,d\tau'\equiv B_i$ (linear in $J$) and $\partial_jB_i=\hbar D_{ij}$. Differentiating four times,

$$
\partial_1\partial_2\partial_3\partial_4\,e^Q=\left[B_1B_2B_3B_4+\hbar\left(D_{12}B_3B_4+\text{5 more}\right)+\hbar^2\left(D_{12}D_{34}+D_{13}D_{24}+D_{14}D_{23}\right)\right]e^Q .
$$

At $J=0$ all $B_i$ vanish and

$$
\langle x_1x_2x_3x_4\rangle_0=\hbar^2\left[D_{12}D_{34}+D_{13}D_{24}+D_{14}D_{23}\right],
$$

the sum over the three ways of pairing four points.

**(b)** Six points, three at $\tau$ and three at 0, have 15 complete pairings. A pairing either joins every point at $\tau$ to a point at 0, in $3!=6$ ways, each contributing $[\hbar D(\tau)]^3$; or joins two of the points at $\tau$ to each other (3 choices), two of the points at 0 to each other (3 choices), and the remaining pair across, in $3\times3=9$ ways, each contributing $[\hbar D(0)]^2\,\hbar D(\tau)$. Pairings with no line between $\tau$ and 0 are impossible for an odd number of points at each vertex. Total $6+9=15$:

$$
\langle x^3(\tau)x^3(0)\rangle_0=6\,[\hbar D(\tau)]^3+9\,[\hbar D(0)]^2\,\hbar D(\tau).
$$

The first diagram has two vertices joined by three lines. The second has two vertices joined by one line, each vertex carrying a closed loop (a "tadpole").

**(c)** From (9.6) at $J=0$,

$$
\frac{Z[0]}{Z_0[0]}=\left\langle\exp\left[-\frac g\hbar\int x^3d\tau\right]\right\rangle_0=1+\frac{g^2}{2\hbar^2}\iint\langle x^3(\tau)x^3(\tau')\rangle_0\,d\tau\,d\tau'+O(g^4),
$$

the first-order term vanishing because $\langle x^3\rangle_0=0$. The correlation depends on $\tau-\tau'$ only, so the double integral is $\mathcal T\int\langle x^3(\tau)x^3(0)\rangle_0d\tau$. Comparing with $Z[0]/Z_0[0]=e^{-\Delta E_0\mathcal T/\hbar}=1-\Delta E_0\mathcal T/\hbar+\dots$,

$$
\Delta E_0=-\frac{g^2}{2\hbar}\int_{-\infty}^\infty\langle x^3(\tau)x^3(0)\rangle_0\,d\tau .
$$

With $D(\tau)=e^{-\omega\lvert\tau\rvert}/2m\omega$: $\int D^3d\tau=(2m\omega)^{-3}\,(2/3\omega)$ and $D(0)^2\int D\,d\tau=(2m\omega)^{-3}\,(2/\omega)$. Hence

$$
\int\langle x^3x^3\rangle_0\,d\tau=\frac{\hbar^3}{(2m\omega)^3\,\omega}\left[6\cdot\frac23+9\cdot2\right]=\frac{22\,\hbar^3}{8m^3\omega^4},
\qquad
\Delta E_0=-\frac{11\,g^2\hbar^2}{8\,m^3\omega^4}.
$$

**(d)** Ordinary perturbation theory gives $\Delta E_0=-g^2\sum_{n\ne0}\lvert\langle n\vert\hat x^3\vert0\rangle\rvert^2/(E_n-E_0)=-g^2x_{\rm zpf}^6\left[9/\hbar\omega+6/3\hbar\omega\right]=-11\,g^2x_{\rm zpf}^6/\hbar\omega$. With $x_{\rm zpf}^6=\hbar^3/8m^3\omega^3$ this is $-11g^2\hbar^2/8m^3\omega^4$, in agreement. The contributions are in the ratio $9:2$ for $n=1$ and $n=3$, and so are the diagrams: the tadpole diagram gives $9\times2=18$ and the three-line diagram $6\times\tfrac23=4$. The single line $D(\tau)\propto e^{-\omega\lvert\tau\rvert}$ is propagation of one quantum (intermediate state $n=1$, energy denominator $\hbar\omega$); three lines $D^3\propto e^{-3\omega\lvert\tau\rvert}$ are three quanta (intermediate state $n=3$, denominator $3\hbar\omega$). The integral over $\tau$ of each exponential is what produces the energy denominator.

## Problem 13 ★★ Explain or criticise

**(a)** Right: the amplitude is a sum over all paths, and when $S\gg\hbar$ only paths within about a Fresnel radius (3.2) of a classical path contribute to the sum. Wrong or misleading: the word "travels" and the word "mostly". The formalism assigns each path a complex amplitude of the same modulus, not a probability, so no path is more travelled than another; the classical path is distinguished by stationary phase, by constructive interference of its neighbours. The paths are nowhere differentiable and have no velocity. And nothing in the formalism says the electron is on a path between preparation and detection: what is predicted is the probability of the detection. Restated: "The amplitude for a transition is the sum of $e^{iS/\hbar}$ over all paths; in the classical limit the sum is dominated, through interference, by the neighbourhoods of the classical paths."

**(b)** Right: a description that is local, in which the particle interacts only with quantities defined where it is, requires the potentials, since $\mathbf B$ vanishes there. Wrong: $\mathbf A$ itself is not observable. It can be changed by a gauge transformation without physical effect, and the measured phase depends only on the gauge-invariant holonomy $\exp[(iq/\hbar)\oint\mathbf A\cdot d\mathbf x]$, equivalently on the enclosed flux, modulo $h/\lvert q\rvert$. One may say either that the fields act non-locally, or that the potentials act locally but are not unique; the formalism does not choose (Module 06 section 9.4). Restated: "The effect shows that in quantum mechanics the electromagnetic field enters through the loop phase factor, which carries more information than $\mathbf B$ in the region accessible to the particle and less than $\mathbf A$."

**(c)** Right: the instanton is localised within about $2/\omega$ in $\tau$, and the tunnel splitting is computed from it. Wrong: $\tau$ is imaginary time, a device for projecting on low-energy states; the instanton is the dominant configuration in a Euclidean sum, not a trajectory in real time, and its width is independent of the barrier's opacity, which no physical traversal time could be. The observable time scale is $h/\Delta E$, the period of oscillation between the wells, exponentially longer than $1/\omega$. Whether a "tunnelling time" can be defined operationally at all, and how, is a separate and still debated question on which the instanton says nothing. Restated: "The width $2/\omega$ of the instanton is the correlation time over which a path that crosses the barrier differs from one that stays in a well; the time for the particle to be found on the other side is $\pi\hbar/\Delta E$."

**(d)** Right: with enough beads such a simulation gives exact equilibrium properties of the quantum protons: structure, zero-point delocalisation, isotope effects, free energies. Wrong: the motion of the beads is a sampling device. Imaginary-time correlations within a ring are related to real-time dynamics only through an analytic continuation that is ill-conditioned. Approximate schemes (centroid and ring-polymer molecular dynamics) use the bead dynamics to estimate real-time correlation functions and are exact only in special limits (short times, harmonic or classical limits). And "32 beads" is adequate only if $\beta\hbar\omega_{\max}/32\ll1$: for an O–H stretch at 100 K, $\beta\hbar\omega\approx49$ and it is not. Restated: "…samples the equilibrium quantum distribution of the protons; dynamical information requires further approximation."

**(e)** Right: both are stationary-phase limits of a wave theory, with rays as stationary paths, geometrical spreading as the Van Vleck determinant, and caustic phases as Morse indices. Wrong: "exactly". The exact pairings are (i) ray theory for the Helmholtz equation at fixed $\omega$ with classical mechanics at fixed $E$ (Fermat and Maupertuis, travel time and abbreviated action), and (ii) the time-dependent Schrödinger equation with the paraxial wave equation. The wave equation is second order in time, its rays do not depend on frequency, and its small parameter is the ratio of wavelength to scale length, whereas quantum rays depend on energy and the small parameter is $\hbar/S$. Classical mechanics in the time domain (Hamilton's principle at fixed transit time) corresponds to stationary phase applied to the propagator, for which the wave equation has no first-order-in-time analogue. Restated: "Ray theory at fixed frequency is to the Helmholtz equation what classical mechanics at fixed energy is to the time-independent Schrödinger equation."

## Problem 14 ★★★ Computational: a proton and a deuteron in a hydrogen bond

**(a)** With $V=\tfrac12m\omega^2x^2$ and $x_j=P^{-1/2}\sum_k\tilde x_k\,e^{2\pi ijk/P}$, $\sum_j(x_{j+1}-x_j)^2=\sum_k4\sin^2(\pi k/P)\,\lvert\tilde x_k\rvert^2$ and $\sum_jx_j^2=\sum_k\lvert\tilde x_k\rvert^2$. The exponent of (5.6) becomes

$$
  -\beta\sum_k\left[2\kappa_P\sin^2\frac{\pi k}{P}+\frac{m\omega^2}{2P}\right]\lvert\tilde x_k\rvert^2=-\frac{\beta m}{2P}\sum_k\left(\omega_k^2+\omega^2\right)\lvert\tilde x_k\rvert^2,\qquad\omega_k=\frac{2P}{\beta\hbar}\sin\frac{\pi k}{P}.
$$

Each mode is Gaussian with $\langle\lvert\tilde x_k\rvert^2\rangle=P/\beta m(\omega^2+\omega_k^2)$, and $\langle x_j^2\rangle=P^{-1}\sum_k\langle\lvert\tilde x_k\rvert^2\rangle$ gives (5.7).

For $Z_P$, each mode integral gives $\sqrt{2\pi P/\beta m(\omega^2+\omega_k^2)}$; with the prefactor $(mP/2\pi\beta\hbar^2)^{P/2}$ and $\varepsilon=\beta\hbar/P$,

$$
Z_P=\prod_{k=0}^{P-1}\frac{1}{\varepsilon\sqrt{\omega^2+\omega_k^2}}=\prod_{k=0}^{P-1}\left[\varepsilon^2\omega^2+2-2\cos\frac{2\pi k}{P}\right]^{-1/2}.
$$

Define $u$ by $2\cosh u=2+\varepsilon^2\omega^2$, equivalently $2\sinh(u/2)=\varepsilon\omega=\beta\hbar\omega/P$. The identity $\prod_{k=0}^{P-1}[2\cosh u-2\cos(2\pi k/P)]=2\cosh Pu-2=4\sinh^2(Pu/2)$ gives

$$
Z_P=\frac{1}{2\sinh(Pu/2)} .
$$

The sliced oscillator is an oscillator with frequency $\tilde\omega=(2P/\beta\hbar)\operatorname{arcsinh}(\beta\hbar\omega/2P)$. For large $P$, $\operatorname{arcsinh}y=y-y^3/6+\dots$ gives $\tilde\omega=\omega\,[1-(\beta\hbar\omega)^2/24P^2+\dots]$, and the free energy $F_P=\beta^{-1}\ln[2\sinh(\beta\hbar\tilde\omega/2)]$ is

$$
F_P-F=-\frac{\hbar\omega}{2}\coth\frac{\beta\hbar\omega}{2}\cdot\frac{(\beta\hbar\omega)^2}{24P^2}+O(P^{-4}).
$$

Check against script 01: for $\beta\hbar\omega=4$, $P=128$ the predicted relative error of $Z$ is $\beta\lvert F_P-F\rvert=2\coth2\times16/(24\times128^2)=8.44\times10^{-5}$, as found.

**(b)** From Worked example 4: for H, $\hbar\omega=288$ meV, and $S_0/\hbar=\tfrac23(a/\ell)^2=1.85$ with $\ell=\sqrt{\hbar/m\omega}$, so $a=1.666\,\ell$ ($\ell=0.120$ Å); $\beta\hbar\omega=288/25.85=11.1$. For D, $\hbar\omega=204$ meV, $S_0/\hbar=2.62$, $a=1.981\,\ell$, $\beta\hbar\omega=7.88$.

**(c)** The functions of script 02 are used unchanged. For each isotope and each $P$,

```python
pot = lambda x: (x**2 - a**2)**2 / (8 * a**2)
dpot = lambda x: x * (x**2 - a**2) / (2 * a**2)
blocks = [] if P == 1 else ([P] if P <= 8 else [8, P])
out = run_pimc(pot, dpot, beta, P, rings=1000, blocks=blocks, n_equil=200, n_meas=800,
               x_init=a, flip=True, shift=0.7)
hist, edges = np.histogram(out["samples"], bins=61, range=(-4.575, 4.575), density=True)
ratio = hist[30] / hist.max()          # bin 30 is centred on x = 0
```

The rigid shift is the only move for $P=1$, where the ring is a single classical particle; the reflection `flip` makes the starting well irrelevant. The bins have width $0.15\,\ell$. The statistical scatter between independent runs is about 0.02. As a check that does not depend on sampling, the exact $P$-bead value follows from the diagonal of the $P$th power of the short-time Euclidean kernel (the function `euclid_kernel` of script 01 with this potential and $\varepsilon=\beta\hbar/P$); for $P=1$ it is $e^{-\beta V(x)}$.

| $P$ | H: PIMC | H: exact at this $P$ | D: PIMC | D: exact at this $P$ |
|---|---|---|---|---|
| 1 (classical) | 0.02 | 0.021 | 0.02 | 0.021 |
| 4 | 0.50 | 0.512 | 0.37 | 0.372 |
| 16 | 0.93 | 0.928 | 0.57 | 0.583 |
| 64 | 0.96 | 0.954 | 0.59 | 0.600 |
| $P\to\infty$ (script 03) | | 0.96 | | 0.60 |

All entries are $\rho(0)/\rho_{\max}$. The run takes a few seconds. $P=1$ reproduces the classical $e^{-\beta V_0}=0.021$ for both isotopes, as it must: one bead is a classical particle.

**(d)** Convergence to a few per cent needs $P$ between 16 and 64 for both isotopes, that is, $P$ a few times $\beta\hbar\omega$ (7.9 and 11.1), in line with the estimate of (a): the frequency error $(\beta\hbar\omega)^2/24P^2$ is 2% at $P=16$ for H. A simulation with classical nuclei finds a strongly bimodal distribution, hence an asymmetric bond with the hydrogen attached to one neighbour, and finds it identically for H and D, since the classical configurational distribution does not contain the mass. It would place the symmetrisation at the higher pressure at which the barrier itself disappears and would predict no isotope shift of the transition; both conclusions are contradicted by experiment in ice (Applications).
