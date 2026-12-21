# Module 04 solutions: The harmonic oscillator

Solutions to the [problems](problems.md). Equation numbers refer to the [module notes](README.md). Numerical values were computed with CODATA constants (`scipy.constants`) and are rounded at the end; intermediate values are quoted to one more figure than is significant.

Throughout, $x_{\rm zpf}=\sqrt{\hbar/2m\omega}$, $p_{\rm zpf}=\sqrt{\hbar m\omega/2}$, $\ell=\sqrt2\,x_{\rm zpf}$, and $\hbar = 2x_{\rm zpf}p_{\rm zpf}$.

---

## Problem 1 ★ Matrix elements and a quartic perturbation

**(a)** Since $\hat x$ is Hermitian, $\langle n\vert\hat x^4\vert n\rangle = \lVert\hat x^2\lvert n\rangle\rVert^2$, so only $\hat x^2\lvert n\rangle$ is needed. Using $\hat a\hat a^\dagger = \hat n+1$,

$$
(\hat a+\hat a^\dagger)^2 = \hat a^2+\hat a^{\dagger2}+\hat a\hat a^\dagger+\hat a^\dagger\hat a = \hat a^2+\hat a^{\dagger2}+2\hat n+1 ,
$$

and with (2.5),

$$
(\hat a+\hat a^\dagger)^2\lvert n\rangle = \sqrt{n(n-1)}\,\lvert n-2\rangle + (2n+1)\,\lvert n\rangle + \sqrt{(n+1)(n+2)}\,\lvert n+2\rangle .
$$

The three kets are orthonormal, so the squared norm is the sum of the squared coefficients:

$$
\langle n\vert\hat x^4\vert n\rangle = x_{\rm zpf}^4\big[n(n-1)+(2n+1)^2+(n+1)(n+2)\big] = x_{\rm zpf}^4\,(6n^2+6n+3) = 3x_{\rm zpf}^4\,(2n^2+2n+1).
$$

Check: for $n=0$ this is $3x_{\rm zpf}^4$, the fourth moment $3\sigma^4$ of a Gaussian of variance $\sigma^2=x_{\rm zpf}^2$. (Script 01 verifies the formula for $n<55$.)

**(b)** $\hat x^3\propto(\hat a+\hat a^\dagger)^3$ is a sum of products of three ladder operators, each of which changes $n$ by an odd number ($\pm1$ or $\pm3$). None returns $\lvert n\rangle$ to itself, so the diagonal element vanishes. Symmetry reason: $\psi_n$ has definite parity, so $\lvert\psi_n(x)\rvert^2$ is even and the integral of the odd function $x^3\lvert\psi_n\rvert^2$ is zero.

**(c)** To first order,

$$
E_n = \hbar\omega\big(n+\tfrac12\big) + 3\lambda x_{\rm zpf}^4\,(2n^2+2n+1).
$$

The difference of the bracket between $n+1$ and $n$ is $2(2n+1)+2 = 4(n+1)$, so

$$
\frac{E_{n+1}-E_n}{\hbar} = \omega + \frac{12\lambda x_{\rm zpf}^4}{\hbar}\,(n+1) = \omega + \frac{3\lambda\hbar}{m^2\omega^2}\,(n+1).
$$

For $\lambda>0$ the spacing grows linearly with $n$: the well is stiffer than a parabola at large amplitude, and the classical frequency of a hardening spring rises with amplitude. The levels are no longer equally spaced, so a wave packet no longer revives exactly after one period.

Two remarks. The result is valid while the correction is small, $12\lambda x_{\rm zpf}^4(n+1)\ll\hbar\omega$, which fails at large $n$ however small $\lambda$ is. And real molecular potentials soften with amplitude (the spacing *decreases* with $v$ in Worked example 1): there the dominant anharmonic term is cubic, which by (b) contributes nothing at first order and gives a negative shift at second order.

---

## Problem 2 ★ Why the vibrations of air are frozen

**(a)** $\theta_{\rm vib} = hc\,\omega_e/k_B$, and $hc/k_B = 1.4388$ cm K:

$$
\theta_{\rm vib}(\mathrm{N_2}) = 1.4388\times2358.57 = 3393\ \text{K}, \qquad
\theta_{\rm vib}(\mathrm{O_2}) = 1.4388\times1580.19 = 2274\ \text{K}.
$$

**(b)** Per mole, $C_{\rm vib} = R\,f_E(u)$ with $u=\theta_{\rm vib}/T$ and $f_E(u)=u^2e^u/(e^u-1)^2$.

| Gas | $T$ (K) | $u$ | $f_E(u)$ | $C_{\rm vib}$ (J mol⁻¹ K⁻¹) |
|---|---|---|---|---|
| N₂ | 300 | 11.31 | $1.57\times10^{-3}$ | 0.013 |
| N₂ | 1000 | 3.393 | 0.414 | 3.44 |
| O₂ | 300 | 7.579 | $2.94\times10^{-2}$ | 0.244 |
| O₂ | 1000 | 2.274 | 0.661 | 5.50 |

At 300 K the large-$u$ form $f_E\approx u^2e^{-u}$ is accurate: for N₂, $11.31^2\,e^{-11.31}=1.57\times10^{-3}$.

**(c)** For the mixture, $C_{\rm vib}=0.79\,C_{\rm vib}(\mathrm{N_2})+0.21\,C_{\rm vib}(\mathrm{O_2})$:

- 300 K: $0.79\times0.013+0.21\times0.244 = 0.062$ J mol⁻¹ K⁻¹, which is 0.30% of $\tfrac52R = 20.79$ J mol⁻¹ K⁻¹;
- 1000 K: $0.79\times3.44+0.21\times5.50 = 3.88$ J mol⁻¹ K⁻¹, 19% of $\tfrac52R$.

At room temperature air behaves as a gas of rigid rotors, $C_V=\tfrac52R$ and $C_p/C_V=1.40$, because the vibrational quantum is eleven (N₂) or eight (O₂) times $k_BT$. Classical equipartition would give each vibration a full $R$ and $C_V=\tfrac72R$. The sound speed of air, through $C_p/C_V$, is therefore a quantum-mechanical number.

**(d)** $\bar n = 1/(e^{u}-1) = 1/(e^{11.31}-1) = 1.2\times10^{-5}$ for N₂ at 300 K: about one molecule in 80,000 is vibrationally excited.

---

## Problem 3 ★ A kilogram-scale oscillator near its ground state

$m=10$ kg, $\omega = 2\pi\times148\ \text{Hz} = 929.9$ rad/s.

**(a)**

$$
x_{\rm zpf} = \sqrt{\frac{\hbar}{2m\omega}} = \sqrt{\frac{1.0546\times10^{-34}}{2\times10\times929.9}} = 7.53\times10^{-20}\ \text{m},
$$

$$
p_{\rm zpf} = \sqrt{\frac{\hbar m\omega}{2}} = 7.00\times10^{-16}\ \text{kg m/s}, \qquad
\frac{p_{\rm zpf}}{m} = 7.0\times10^{-17}\ \text{m/s}, \qquad
\frac{\hbar\omega}{k_B} = 7.10\ \text{nK}.
$$

The zero-point amplitude is about $10^{-4}$ of a proton radius. That such a displacement is within reach of measurement is a statement about LIGO's sensitivity, about $10^{-20}$ m Hz$^{-1/2}$ at these frequencies.

**(b)** At 300 K, $k_BT/\hbar\omega = 300/7.10\times10^{-9} = 4.2\times10^{10}$ quanta, and by equipartition $x_{\rm rms}=\sqrt{k_BT/m\omega^2} = 2.2\times10^{-14}$ m (equivalently $x_{\rm zpf}\sqrt{2\bar n+1}$).

**(c)** At $T=77$ nK, $u=\hbar\omega/k_BT = 0.0922$:

$$
\frac{k_BT}{\hbar\omega} = 10.84, \qquad \bar n = \frac{1}{e^{u}-1} = 10.35 .
$$

The quoted 10.8 is $k_BT/\hbar\omega$: the two reported numbers are related by the classical relation $k_BT_{\rm eff}=\hbar\omega\,\bar n$ (indeed $10.8\times7.10$ nK $=76.7$ nK), not by the Bose–Einstein function. The two numbers differ by $\tfrac12$ because, for small $u$,

$$
\frac{1}{e^u-1} = \frac1u-\frac12+\frac{u}{12}-\cdots,
$$

that is, $\bar n+\tfrac12\approx k_BT/\hbar\omega$: at high temperature the *total* mean energy $\hbar\omega(\bar n+\tfrac12)$, zero-point term included, equals the equipartition value $k_BT$, up to corrections of relative order $u^2/12$. With ten quanta the distinction is already a 5% effect; in the ground-state regime the two definitions of temperature differ completely.

**(d)** $x_{\rm rms} = x_{\rm zpf}\sqrt{2\bar n+1} = 7.53\times10^{-20}\times\sqrt{22.6} = 3.6\times10^{-19}$ m.

**(e)** 3 dB of squeezing means the variance is reduced by $10^{-0.3}=0.501$: $e^{-2r}=10^{-0.3}$, so

$$
r = \tfrac12\times0.3\ln10 = 0.345, \qquad
\Delta x = x_{\rm zpf}\,e^{-r} = 0.708\,x_{\rm zpf} = 5.3\times10^{-20}\ \text{m}, \qquad
\langle\hat n\rangle = \sinh^2r = 0.124 .
$$

The momentum spread rises to $1.41\,p_{\rm zpf}$. The squeezed vacuum is not the ground state and has more energy than it, by $0.124\,\hbar\omega$.

---

## Problem 4 ★★ Coherent states of a trapped ion

$m = 9.012\ \text{u} = 1.4965\times10^{-26}$ kg, $\omega = 2\pi\times11.2\ \text{MHz}=7.037\times10^{7}$ rad/s, so $x_{\rm zpf}=7.08$ nm and $\hbar\omega = 4.63\times10^{-8}$ eV.

**(a)** From (5.2) and $\langle m\vert n\rangle=\delta_{mn}$,

$$
\langle\beta\vert\alpha\rangle = e^{-(\lvert\alpha\rvert^2+\lvert\beta\rvert^2)/2}\sum_{n=0}^\infty\frac{(\beta^*\alpha)^n}{n!} = \exp\!\big(-\tfrac12\lvert\alpha\rvert^2-\tfrac12\lvert\beta\rvert^2+\beta^*\alpha\big).
$$

Taking the squared modulus, the exponent becomes $-\lvert\alpha\rvert^2-\lvert\beta\rvert^2+\beta^*\alpha+\beta\alpha^* = -\lvert\alpha-\beta\rvert^2$, so $\lvert\langle\beta\vert\alpha\rangle\rvert^2=e^{-\lvert\alpha-\beta\rvert^2}$.

**(b)** By (5.3), equal mean momenta mean equal imaginary parts, and $\alpha-\beta = \Delta X/2x_{\rm zpf}$. Hence

$$
\lvert\langle\beta\vert\alpha\rangle\rvert^2 = \exp\!\left[-\frac{(\Delta X)^2}{4x_{\rm zpf}^2}\right].
$$

(This is the overlap of two Gaussians of r.m.s. width $x_{\rm zpf}$ in probability, whose centres are $\Delta X$ apart.) For an overlap below 0.01, $\Delta X > 2x_{\rm zpf}\sqrt{\ln100} = 4.29\,x_{\rm zpf} = 30.4$ nm.

**(c)** With $\lvert\alpha\rvert=3$:

- $\bar n = \lvert\alpha\rvert^2 = 9$ and $\Delta n=\sqrt{\bar n}=3$ (Poisson);
- $\langle\hat H\rangle = \hbar\omega(\bar n+\tfrac12) = 9.5\,\hbar\omega = 0.44$ µeV;
- $P(0) = e^{-9} = 1.2\times10^{-4}$;
- amplitude of $\langle\hat x\rangle$: $2x_{\rm zpf}\lvert\alpha\rvert = 6\times7.08\ \text{nm} = 42.5$ nm;
- peak $\langle\hat p\rangle/m = 2p_{\rm zpf}\lvert\alpha\rvert/m$, which equals $\omega$ times the position amplitude: $7.037\times10^{7}\times42.5\times10^{-9} = 2.99$ m/s.

The ion swings through 85 nm peak to peak with a blur of 7 nm: already a recognisable classical oscillation at nine quanta.

**(d)** Write $\delta\hat x=\hat x-\langle\hat x\rangle$, $\delta\hat p=\hat p-\langle\hat p\rangle$ for the operators at $t=0$. Equation (4.1) is linear, so the same relation holds for the deviations, and

$$
\big(\Delta x(t)\big)^2 = \langle\delta\hat x^2\rangle\cos^2\omega t+\frac{\langle\delta\hat p^2\rangle}{m^2\omega^2}\sin^2\omega t+\frac{\langle\delta\hat x\,\delta\hat p+\delta\hat p\,\delta\hat x\rangle}{m\omega}\sin\omega t\cos\omega t .
$$

For a coherent state, $\langle\delta\hat x^2\rangle=x_{\rm zpf}^2$ and $\langle\delta\hat p^2\rangle/m^2\omega^2 = p_{\rm zpf}^2/m^2\omega^2 = x_{\rm zpf}^2$ by (5.3). For the cross term, put $\delta\hat a=\hat a-\alpha$, so that $\delta\hat x = x_{\rm zpf}(\delta\hat a+\delta\hat a^\dagger)$ and $\delta\hat p=-ip_{\rm zpf}(\delta\hat a-\delta\hat a^\dagger)$. Then

$$
\delta\hat x\,\delta\hat p+\delta\hat p\,\delta\hat x = -2i\,x_{\rm zpf}p_{\rm zpf}\big(\delta\hat a^2-\delta\hat a^{\dagger2}\big),
$$

whose expectation value vanishes because $\delta\hat a\lvert\alpha\rangle=0$ and $\langle\alpha\vert\delta\hat a^\dagger=0$. Therefore $(\Delta x(t))^2 = x_{\rm zpf}^2(\cos^2\omega t+\sin^2\omega t)=x_{\rm zpf}^2$ at all times. The three ingredients are equal variances in the scaled variables and no $x$–$p$ correlation: the noise distribution is a circle in phase space, and a circle is unchanged by rotation. A squeezed state fails the first condition and its width oscillates, as in (6.5).

---

## Problem 5 ★★ Squeezing by a sudden change of frequency

**(a)** The state does not change during an instantaneous change of the Hamiltonian; what changes is the set of operators that diagonalise $\hat H$. Let $\hat a$ be the annihilation operator of the old oscillator and $\hat b$ that of the new one, with zero-point amplitudes $x_{\rm zpf}=\sqrt{\hbar/2m\omega}$ and $x'_{\rm zpf}=\sqrt{\hbar/2m\omega'}$ (and similarly $p_{\rm zpf}$, $p'_{\rm zpf}$). Substituting $\hat x = x'_{\rm zpf}(\hat b+\hat b^\dagger)$ and $\hat p=-ip'_{\rm zpf}(\hat b-\hat b^\dagger)$ into (2.1),

$$
\hat a = \frac{x'_{\rm zpf}}{2x_{\rm zpf}}(\hat b+\hat b^\dagger)+\frac{p'_{\rm zpf}}{2p_{\rm zpf}}(\hat b-\hat b^\dagger)
  = \hat b\cosh\sigma+\hat b^\dagger\sinh\sigma,
\qquad e^{\sigma} = \frac{x'_{\rm zpf}}{x_{\rm zpf}} = \sqrt{\frac{\omega}{\omega'}},
$$

because $p'_{\rm zpf}/p_{\rm zpf}=\sqrt{\omega'/\omega}=e^{-\sigma}$. Here $\sigma=\tfrac12\ln(\omega/\omega')$ is a real number of either sign. The initial state obeys $\hat a\lvert\psi\rangle=0$, that is

$$
\big(\hat b\cosh\sigma+\hat b^\dagger\sinh\sigma\big)\lvert\psi\rangle = 0 .
$$

Compare with Section 6: the squeezed vacuum $\hat S(\xi)\lvert0'\rangle$ of the new oscillator (ground state $\lvert0'\rangle$) is the state annihilated by $\hat S\hat b\hat S^\dagger = \hat b\cosh r+\hat b^\dagger e^{i\theta}\sinh r$. So $\lvert\psi\rangle$ is a squeezed vacuum with

$$
r = \lvert\sigma\rvert = \tfrac12\Big\lvert\ln\frac{\omega'}{\omega}\Big\rvert, \qquad
\theta = \begin{cases}0 & \omega'<\omega \quad(\text{position squeezed})\\ \pi & \omega'>\omega\quad(\text{momentum squeezed}).\end{cases}
$$

This is as it must be. If the trap is tightened ($\omega'>\omega$), the old ground state is wider than the new zero-point width, $\Delta x = x_{\rm zpf}=x'_{\rm zpf}e^{r}$, and correspondingly narrower in momentum, $\Delta p = p'_{\rm zpf}e^{-r}$. If the trap is loosened, the old state is too narrow in position: $\Delta x = x'_{\rm zpf}e^{-r}$.

**(b)** $\bar n=\sinh^2r$ with $e^{\pm r}=(\omega'/\omega)^{\pm1/2}$ (for either sign of $\sigma$):

$$
\bar n = \frac14\Big(\sqrt{\frac{\omega'}{\omega}}-\sqrt{\frac{\omega}{\omega'}}\Big)^{2} = \frac{(\omega'-\omega)^2}{4\,\omega\,\omega'} .
$$

Direct check. In the old ground state $\langle\hat p^2\rangle = \hbar m\omega/2$ and $\langle\hat x^2\rangle=\hbar/2m\omega$, so the mean energy in the new well is

$$
\Big\langle\frac{\hat p^2}{2m}+\frac12m\omega'^2\hat x^2\Big\rangle = \frac{\hbar\omega}{4}+\frac{\hbar\omega'^2}{4\omega}.
$$

Setting this equal to $\hbar\omega'(\bar n+\tfrac12)$ gives $\bar n = \omega/4\omega'+\omega'/4\omega-\tfrac12 = (\omega'-\omega)^2/4\omega\omega'$, in agreement.

**(c)** From (6.4) the amplitude of $\lvert0'\rangle$ is $(\cosh r)^{-1/2}$ and that of $\lvert2'\rangle$ is $-e^{i\theta}\tanh r\,\sqrt{2}/2\,(\cosh r)^{-1/2}$. With $\cosh r = (\omega+\omega')/2\sqrt{\omega\omega'}$ and $\tanh r = \lvert\omega'-\omega\rvert/(\omega'+\omega)$,

$$
P(0) = \frac{1}{\cosh r} = \frac{2\sqrt{\omega\omega'}}{\omega+\omega'}, \qquad
P(2) = \frac{\tanh^2r}{2\cosh r} = \frac12\Big(\frac{\omega'-\omega}{\omega'+\omega}\Big)^{2}P(0).
$$

Odd levels are never populated: the old ground state is even in $x$, and so must be every component of its expansion.

**(d)** From (4.1) with the new frequency, and no $x$–$p$ correlation at $t=0$ (the wavefunction is real),

$$
\big(\Delta x(t)\big)^2 = \langle\hat x^2\rangle\cos^2\omega't+\frac{\langle\hat p^2\rangle}{m^2\omega'^2}\sin^2\omega't = \frac{\hbar}{2m\omega}\Big[\cos^2\omega't+\frac{\omega^2}{\omega'^2}\sin^2\omega't\Big].
$$

The width breathes at $2\omega'$ between the old zero-point width and $\omega/\omega'$ times it. In terms of the new zero-point width the two extremes are $x'_{\rm zpf}e^{\pm r}$, which is (6.5).

**(e)** For $\omega'/\omega=4$: $r=\tfrac12\ln4=\ln2=0.693$; the squeezing is $20\log_{10}e^{r}=20\log_{10}2=6.02$ dB (in momentum); $\bar n = 9/16 = 0.5625$; $\cosh r = 5/4$ and $\tanh r=3/5$, so

$$
P(0) = 0.800, \qquad P(2) = \tfrac12\times0.36\times0.8 = 0.144 .
$$

The remaining 5.6% is in $n=4,6,\ldots$ (the next two terms are 0.039 and 0.012). Even a fourfold jump in frequency leaves the oscillator in its new ground state four times out of five.

---

## Problem 6 ★★ The Wigner function of one quantum, from the definition

**(a)** From (3.3) with $H_1(q)=2q$,

$$
\psi_1(x) = \Big(\frac{2}{\sqrt\pi\,\ell}\Big)^{1/2}q\,e^{-q^2/2}, \qquad q = x/\ell .
$$

In (8.1) put $y=2\ell t$, so that the two arguments are $q\mp t$ and $e^{ipy/\hbar}=e^{2i\kappa t}$ with $\kappa=p\ell/\hbar$. The wavefunction is real, and

$$
\psi_1\big(x-\tfrac y2\big)\,\psi_1\big(x+\tfrac y2\big) = \frac{2}{\sqrt\pi\,\ell}\,(q^2-t^2)\,e^{-q^2-t^2}.
$$

Therefore

$$
W_1 = \frac{1}{2\pi\hbar}\cdot2\ell\cdot\frac{2}{\sqrt\pi\,\ell}\;e^{-q^2}\int_{-\infty}^{\infty}(q^2-t^2)\,e^{-t^2+2i\kappa t}\,dt .
$$

The two Gaussian integrals are $\int e^{-t^2+2i\kappa t}dt=\sqrt\pi\,e^{-\kappa^2}$ and, differentiating this twice with respect to $\kappa$ (which brings down $-4t^2$), $\int t^2e^{-t^2+2i\kappa t}dt=\sqrt\pi\,(\tfrac12-\kappa^2)\,e^{-\kappa^2}$. Hence

$$
W_1(x,p) = \frac{1}{\pi\hbar}\,\big(2q^2+2\kappa^2-1\big)\,e^{-(q^2+\kappa^2)} .
$$

To compare with (8.7): since $x_{\rm zpf}=\ell/\sqrt2$ and $p_{\rm zpf}=\hbar/\sqrt2\,\ell$, (8.4) gives $\beta=(q+i\kappa)/\sqrt2$ and $\lvert\beta\rvert^2=\tfrac12(q^2+\kappa^2)$. With $L_1(z)=1-z$, (8.7) reads $W_1 = -\frac{1}{\pi\hbar}e^{-2\lvert\beta\rvert^2}(1-4\lvert\beta\rvert^2)$, which is the expression above.

**(b)** With $dp=(\hbar/\ell)\,d\kappa$, $\int e^{-\kappa^2}d\kappa=\sqrt\pi$ and $\int\kappa^2e^{-\kappa^2}d\kappa=\sqrt\pi/2$,

$$
\int W_1\,dp = \frac{1}{\pi\ell}\,e^{-q^2}\sqrt\pi\,\big(2q^2+1-1\big) = \frac{2}{\sqrt\pi\,\ell}\,q^2e^{-q^2} = \lvert\psi_1(x)\rvert^2 .
$$

The marginal is non-negative although $W_1$ is not: at $x=0$ the negative values near $p=0$ are exactly cancelled by positive values at larger $\lvert p\rvert$, giving the node of $\psi_1$.

**(c)** $W_1<0$ where $q^2+\kappa^2<\tfrac12$, i.e. $\lvert\beta\rvert<\tfrac12$: the interior of the ellipse

$$
\Big(\frac{x}{x_{\rm zpf}}\Big)^{2}+\Big(\frac{p}{p_{\rm zpf}}\Big)^{2}<1 .
$$

It extends to $\pm x_{\rm zpf}$ in position and $\pm p_{\rm zpf}$ in momentum, and its area is $\pi x_{\rm zpf}p_{\rm zpf}=\pi\hbar/2=h/4$. The negative region is a quarter of a Planck cell: it cannot be resolved by any measurement that respects the uncertainty relation, which is why negativity never shows up as a negative probability.

**(d)** In polar coordinates $\rho^2=q^2+\kappa^2$, with $dx\,dp=\hbar\,dq\,d\kappa=\hbar\,\rho\,d\rho\,d\varphi$ and then $s=\rho^2$,

$$
\iint_{W_1<0}W_1\,dx\,dp = 2\int_0^{1/\sqrt2}(2\rho^2-1)\,e^{-\rho^2}\rho\,d\rho = \int_0^{1/2}(2s-1)\,e^{-s}\,ds = \Big[-(2s+1)\,e^{-s}\Big]_0^{1/2} = 1-\frac{2}{\sqrt e} = -0.213 .
$$

Since $\iint W_1=1$, the positive part integrates to $1.213$, and

$$
\iint\lvert W_1\rvert\,dx\,dp-1 = 2\times0.213 = \frac{4}{\sqrt e}-2 = 0.426 .
$$

Script 02 obtains 0.4263 on its grid, and 0.73, 0.98, 1.19 for $n=2,3,4$: the negativity volume grows with $n$, slowly.

---

## Problem 7 ★★ Explain and criticise

**(a)** The number of quanta is the right order of magnitude; the state is wrong. A number state has $\langle\hat x\rangle(t)=0$ at all times and no phase: every seismometer would record zero mean displacement, with only the variance raised. What is observed is an oscillation of definite phase, fixed by the origin time and mechanism of the earthquake. The source acts on the mode as a classical force, and by Section 9 a classical force acting on the ground state produces a coherent state $\lvert\alpha\rangle$ with $\lvert\alpha\rvert^2\approx10^{47}$, in which the number of quanta is uncertain by $\lvert\alpha\rvert\approx3\times10^{23}$. More accurately still, the mode was not in its ground state beforehand but in a thermal state with $\bar n_{\rm th}\sim10^{16}$–$10^{17}$ quanta, and the earthquake displaced that: a displaced thermal state, whose noise is $\sqrt{2\bar n_{\rm th}+1}\sim10^{8}$ times the zero-point value and still only $10^{-16}$ of the amplitude.

**(b)** The uncertainty relation bounds the product $\Delta x\,\Delta p\ge\hbar/2$, not either factor. A squeezed vacuum has $\Delta x=x_{\rm zpf}e^{-r}$ and $\Delta p=p_{\rm zpf}e^{+r}$, product exactly $\hbar/2$ by (6.3). The zero-point value $x_{\rm zpf}$ is the spread in the ground state of one particular Hamiltonian, not a limit of principle. What squeezing beats is the "standard quantum limit" of a measurement that uses coherent states; the price appears in the conjugate variable, and a quarter period later in $x$ itself (6.5).

**(c)** Two errors. First, a positive Wigner function says the state can be modelled as a probability distribution on phase space, but not that the distribution is the classical Boltzmann one. By (7.3) and (8.5) the thermal Gaussian has variance $x_{\rm zpf}^2\coth(\hbar\omega/2k_BT)$, which contains $\hbar$ and tends to $x_{\rm zpf}^2$, not zero, as $T\to0$. The classical value $k_BT/m\omega^2$ is recovered only for $k_BT\gg\hbar\omega$. Second, the heat capacity follows from the energy $\hbar\omega(\bar n+\tfrac12)$ and is $k_Bf_E(\hbar\omega/k_BT)$, (7.4), which is exponentially small for $k_BT\ll\hbar\omega$: 0.0016 $k_B$ for the N₂ stretch at 300 K (Problem 2). The discreteness of the levels, which is what freezes the heat capacity, is invisible in the smooth Gaussian $W$; it shows in how the width of that Gaussian depends on temperature.

**(d)** Energy can be extracted from a system only by taking it to a state of lower energy. The zero-point energy is the energy of the ground state, the lowest eigenvalue of $\hat H$; there is no state below it, so with the Hamiltonian fixed nothing can be extracted, by any process. The zero-point energy does have consequences when the Hamiltonian itself is changed, because $\sum_s\tfrac12\hbar\omega_s$ depends on masses, force constants and boundary conditions: it contributes to the cohesive energy and molar volume of a crystal, it differs between isotopes (Section 2.4), and its dependence on plate separation gives the Casimir force. Work can then be obtained once, as the system relaxes to a configuration of lower ground-state energy, exactly as for any other potential energy. That is not a reservoir.

**(e)** A phonon is one quantum in a normal mode, and a normal mode of a periodic chain is a plane wave in which every atom moves with the same amplitude. In the state with one phonon of wavenumber $k$, (10.6) gives each atom's mean-square displacement an increase of $\hbar/Nm\omega_k$ over its ground-state value (the mode's contribution $(\hbar/2Nm\omega_k)(2n_k+1)$ goes from $n_k=0$ to 1), and the energy $\hbar\omega_k$ is shared equally, $\hbar\omega_k/N$ per atom. There is no "which atom": the excitation is delocalised over the whole chain, with $\langle\hat u_j\rangle=0$ everywhere. An excitation localised near one atom is a superposition of one-phonon states over a range of $k$, a wave packet, which is not a stationary state and spreads and propagates at the group velocity $d\omega_k/dk$. The statement confuses the phonon with the Einstein-model picture of independent atomic oscillators.

---

## Problem 8 ★★ The recoil-free fraction of $^{57}$Fe

**(a)** $E_\gamma = 14.41$ keV, $M=56.94\ \text{u}=9.455\times10^{-26}$ kg.

$$
k = \frac{E_\gamma}{\hbar c} = \frac{14.41\times10^{3}\ \text{eV}}{197.327\ \text{eV nm}} = 73.03\ \text{nm}^{-1} = 7.303\times10^{10}\ \text{rad/m}\quad(\lambda = 86.0\ \text{pm}),
$$

$$
E_R = \frac{\hbar^2k^2}{2M} = \frac{E_\gamma^2}{2Mc^2} = \frac{(14.41\times10^{3}\ \text{eV})^2}{2\times56.94\times931.494\times10^{6}\ \text{eV}} = 1.957\ \text{meV}, \qquad \frac{E_R}{k_B} = 22.7\ \text{K}.
$$

The mean life is $\tau = t_{1/2}/\ln2 = 141.8$ ns, so $\Gamma=\hbar/\tau = 4.64$ neV, a fractional width $\Gamma/E_\gamma=3.2\times10^{-13}$. Then $E_R/\Gamma = 4.2\times10^{5}$. A free nucleus emits at $E_\gamma-E_R$ and absorbs at $E_\gamma+E_R$; the two lines are separated by $2E_R$, nearly a million linewidths, and resonant absorption between free nuclei at rest is impossible.

**(b)** $P(n\to n)=\lvert\langle n\vert\hat D(i\eta)\vert n\rangle\rvert^2 = e^{-\eta^2}\big[L_n(\eta^2)\big]^2$. The Laguerre polynomial begins $L_n(z)=1-nz+O(z^2)$, so to first order in $\eta^2$

$$
P(n\to n) = (1-\eta^2)(1-n\eta^2)^2+O(\eta^4) = 1-\eta^2(2n+1)+O(\eta^4).
$$

The factor $2n+1$ is $\langle n\vert\hat x^2\vert n\rangle/x_{\rm zpf}^2$: to this order $P(n\to n)=1-k^2\langle\hat x^2\rangle$, the first two terms of $\langle e^{-ik\hat x}\rangle\langle e^{ik\hat x}\rangle$.

**(c)** Write the displacement of the emitting atom along the photon direction as $\hat x=\sum_sx_{{\rm zpf},s}(\hat a_s+\hat a_s^\dagger)$. Operators of different modes commute, so the kick factorises,

$$
e^{ik\hat x} = \prod_s\hat D_s(i\eta_s), \qquad \eta_s = k\,x_{{\rm zpf},s},
$$

with $\hat D_s$ the displacement operator of mode $s$. If the crystal is in the number state $\{n_s\}$, the probability that no occupation changes is the product of the single-mode probabilities of (b). In a crystal of $N$ atoms the modal mass is $NM$, so each $\eta_s^2=k^2\hbar/2NM\omega_s$ is of order $1/N$ and the leading-order form of (b) is exact as $N\to\infty$:

$$
P(\{n_s\}\to\{n_s\}) = \prod_s\big[1-\eta_s^2(2n_s+1)\big] \;\to\; \exp\!\Big[-\sum_s\eta_s^2(2n_s+1)\Big],
$$

the neglected terms being $O(\eta_s^4)$ each and $O(1/N)$ in total. In thermal equilibrium the modes are statistically independent, so the average of the product is the product of the averages, and $n_s\to\bar n_s$:

$$
f = \exp\!\Big[-k^2\sum_sx_{{\rm zpf},s}^2(2\bar n_s+1)\Big] = e^{-k^2\langle\hat x^2\rangle},
$$

because by (7.3) each mode contributes $x_{{\rm zpf},s}^2(2\bar n_s+1)$ to $\langle\hat x^2\rangle$ and the contributions of independent modes add. In words: the momentum $\hbar k$ is always delivered to the lattice, but with probability $f$ it goes entirely into the centre-of-mass motion of the whole crystal, whose recoil energy $\hbar^2k^2/2NM$ is negligible, and no phonon is created. The single-oscillator answer $e^{-\eta^2}$ has become $e^{-\sum_s\eta_s^2(2\bar n_s+1)}$.

**(d)** For a monatomic crystal the three-dimensional version of (10.6) gives each mode a displacement of the atom of zero-point size $\sqrt{\hbar/2NM\omega_s}$ along the mode's polarisation direction. Averaged over the three polarisations (or for a cubic crystal), a third of the $3N$ modes contribute to motion along any given direction, so

$$
\langle\hat x^2\rangle = \frac13\int_0^{\omega_D}g(\omega)\,\frac{\hbar}{2NM\omega}\coth\frac{\hbar\omega}{2k_BT}\,d\omega, \qquad g(\omega)=\frac{9N\omega^2}{\omega_D^3},
$$

where $g$ is (11.2) rewritten using $\int_0^{\omega_D}g\,d\omega=3N$. Using $\coth(u/2)=1+2/(e^u-1)$ and substituting $t=\hbar\omega/k_BT$ in the second term,

$$
\langle\hat x^2\rangle = \frac{3\hbar}{2M\omega_D^3}\left[\frac{\omega_D^2}{2}+2\Big(\frac{k_BT}{\hbar}\Big)^{2}\int_0^{\theta_D/T}\frac{t\,dt}{e^t-1}\right]
  = \frac{3\hbar}{M\omega_D}\left[\frac14+\Big(\frac{T}{\theta_D}\Big)^{2}\int_0^{\theta_D/T}\frac{t\,dt}{e^t-1}\right].
$$

Multiplying by $k^2$ and using $\hbar^2k^2/M=2E_R$ and $\hbar\omega_D=k_B\theta_D$ gives the stated result,

$$
k^2\langle\hat x^2\rangle = \frac{6E_R}{k_B\theta_D}\left[\frac14+\Big(\frac{T}{\theta_D}\Big)^2\int_0^{\theta_D/T}\frac{t\,dt}{e^t-1}\right].
$$

Limits: at $T=0$ the exponent is $3E_R/2k_B\theta_D$ (zero-point motion alone); for $T\gg\theta_D$ the integral tends to $\theta_D/T$ and the exponent to $6E_RT/k_B\theta_D^2$, linear in $T$ as equipartition requires.

**(e)** With $E_R/k_B=22.72$ K and $\theta_D=470$ K, $6E_R/k_B\theta_D = 0.2900$.

- $T=0$: exponent $0.2900/4=0.0725$, so $f=e^{-0.0725}=0.930$ and $\sqrt{\langle\hat x^2\rangle}=\sqrt{0.0725}/k=3.7$ pm.
- $T=295$ K: $\theta_D/T=1.593$, and numerical integration gives $\int_0^{1.593}t\,dt/(e^t-1)=1.068$. The bracket is $0.25+(0.6277)^2\times1.068=0.671$, the exponent is $0.1945$, $f=0.823$ and $\sqrt{\langle\hat x^2\rangle}=6.0$ pm.

So more than 80% of the $\gamma$-rays emitted by $^{57}$Fe in iron at room temperature carry the full transition energy, with a line only neV wide; measured recoil-free fractions for α-iron at room temperature are close to 0.8. The r.m.s. displacement, 6 pm, is small compared with the wavelength over $2\pi$, $1/k=13.7$ pm, which is the Lamb–Dicke condition. Even at $T=0$ the fraction is not 1: zero-point motion alone costs 7%. The 14.4 keV line is usable because $E_R\ll k_B\theta_D$; for a 1 MeV $\gamma$-ray $E_R$ would be 5000 times larger and $f$ negligible.

---

## Problem 9 ★★ Switching on a force: sudden versus adiabatic

**(a)** From (9.3) with $F(t')=F_0(1-e^{-t'/\tau})$,

$$
\alpha(t) = \frac{ix_{\rm zpf}F_0}{\hbar}\,e^{-i\omega t}\left[\frac{e^{i\omega t}-1}{i\omega}-\frac{e^{(i\omega-1/\tau)t}-1}{i\omega-1/\tau}\right].
$$

For $t\gg\tau$ the term $e^{(i\omega-1/\tau)t}$ is negligible, and

$$
\alpha(t) = \frac{x_{\rm zpf}F_0}{\hbar\omega}\big(1-e^{-i\omega t}\big)+\frac{ix_{\rm zpf}F_0}{\hbar}\,\frac{e^{-i\omega t}}{i\omega-1/\tau}.
$$

The constant part is $\alpha_{\rm eq}=x_{\rm zpf}F_0/\hbar\omega$. With $\hbar=2m\omega x_{\rm zpf}^2$ this is $F_0/(2m\omega^2x_{\rm zpf}) = x_{\rm eq}/2x_{\rm zpf}$, which by (5.3) is the amplitude of a coherent state centred on the classical equilibrium position $x_{\rm eq}=F_0/m\omega^2$ with zero momentum. Collecting the terms in $e^{-i\omega t}$:

$$
-\frac{1}{\omega}+\frac{i\tau}{i\omega\tau-1} = \frac{-(i\omega\tau-1)+i\omega\tau}{\omega(i\omega\tau-1)} = -\frac{1}{\omega(1-i\omega\tau)},
$$

so

$$
\alpha(t) = \alpha_{\rm eq}\left[1-\frac{e^{-i\omega t}}{1-i\omega\tau}\right]\qquad(t\gg\tau).
$$

**(b)** With the constant force on, the Hamiltonian is $\hbar\omega(\hat a^\dagger\hat a+\tfrac12)-F_0x_{\rm zpf}(\hat a+\hat a^\dagger) = \hbar\omega(\hat b^\dagger\hat b+\tfrac12)-F_0^2/2m\omega^2$ with $\hat b=\hat a-\alpha_{\rm eq}$: an oscillator centred on $x_{\rm eq}$. By Section 9 the state obeys $\hat a\lvert\psi(t)\rangle=\alpha(t)\lvert\psi(t)\rangle$, hence

$$
\hat b\,\lvert\psi(t)\rangle = \big(\alpha(t)-\alpha_{\rm eq}\big)\lvert\psi(t)\rangle = -\frac{\alpha_{\rm eq}\,e^{-i\omega t}}{1-i\omega\tau}\,\lvert\psi(t)\rangle .
$$

This is a coherent state of the displaced oscillator, circulating at $\omega$ about the new equilibrium, with

$$
\bar n_{\rm exc} = \lvert\alpha(t)-\alpha_{\rm eq}\rvert^2 = \frac{\alpha_{\rm eq}^2}{1+\omega^2\tau^2} = \left(\frac{x_{\rm eq}}{2x_{\rm zpf}}\right)^{2}\frac{1}{1+\omega^2\tau^2}.
$$

The same follows from (9.4) applied to the part of the force that varies: $\dot F$ has spectrum $F_0/(1-i\omega\tau)$, a low-pass filter.

**(c)** *Sudden limit, $\omega\tau\to0$.* $\bar n_{\rm exc}=\alpha_{\rm eq}^2$, and the probability of being found in the new ground state is $e^{-\alpha_{\rm eq}^2}$. Directly: the state has no time to change, so it is still the old ground state, $\hat a\lvert\psi\rangle=0$, i.e. $\hat b\lvert\psi\rangle=-\alpha_{\rm eq}\lvert\psi\rangle$. Seen from the new well it is the coherent state $\lvert-\alpha_{\rm eq}\rangle$, a ground-state Gaussian sitting a distance $x_{\rm eq}$ from the minimum, and its overlap with the new ground state is, by (5.8), $e^{-\alpha_{\rm eq}^2}=\exp(-x_{\rm eq}^2/4x_{\rm zpf}^2)$: the overlap of two identical Gaussians displaced by $x_{\rm eq}$ (Problem 4b). The classical counterpart is a mass released at rest a distance $x_{\rm eq}$ from equilibrium, which oscillates with energy $\tfrac12m\omega^2x_{\rm eq}^2=\hbar\omega\,\alpha_{\rm eq}^2$.

*Adiabatic limit, $\omega\tau\to\infty$.* $\bar n_{\rm exc}\to\alpha_{\rm eq}^2/\omega^2\tau^2\to0$: the oscillator follows the moving minimum and stays in the instantaneous ground state. The suppression here is only a power law, because this particular $F(t)$ has a discontinuous slope at $t=0$, which puts a $1/\omega^2$ tail on its spectrum. A switch-on that is smooth to all orders (a Gaussian-rounded step, say) gives an excitation exponentially small in $\omega\tau$.

**(d)** For $^9\mathrm{Be}^+$, $F_0=eE_0$ with $E_0=100$ V/m:

$$
x_{\rm eq} = \frac{eE_0}{m\omega^2} = \frac{1.602\times10^{-19}\times100}{1.4965\times10^{-26}\times(7.037\times10^{7})^2} = 216\ \text{nm}, \qquad
\alpha_{\rm eq} = \frac{216\ \text{nm}}{2\times7.08\ \text{nm}} = 15.3, \qquad \alpha_{\rm eq}^2 = 233 .
$$

| $\tau$ | $\omega\tau$ | $\bar n_{\rm exc}$ | $P(\text{ground})=e^{-\bar n_{\rm exc}}$ |
|---|---|---|---|
| 0 | 0 | 233 | $4\times10^{-102}$ |
| 10 ns | 0.704 | 156 | $2\times10^{-68}$ |
| 100 ns | 7.04 | 4.6 | 0.0099 |
| 1 µs | 70.4 | 0.047 | 0.954 |

The crossover is at $\tau\sim1/\omega=14$ ns, but because $\alpha_{\rm eq}^2$ is large the ramp must be slower than about $\alpha_{\rm eq}/\omega\approx0.2$ µs before the ion is likely to stay in its ground state. This is the constraint on moving ions between zones of a segmented trap without heating them: the transport waveform must have negligible spectral weight at the trap frequency.

---

## Problem 10 ★★ Zero-point motion in a chain

Write $\omega_0=\sqrt{K/m}$, so that $\omega_k=2\omega_0\lvert\sin(kd/2)\rvert$.

**(a)** From (10.6) the centre-of-mass term cancels in the difference, and

$$
\hat u_{j+1}-\hat u_j = \sum_{k\ne0}\sqrt{\frac{\hbar}{2Nm\omega_k}}\Big[\hat a_k\,e^{ikjd}\big(e^{ikd}-1\big)+\hat a_k^\dagger\,e^{-ikjd}\big(e^{-ikd}-1\big)\Big].
$$

In the ground state the only non-zero expectation values of pairs of ladder operators are $\langle\hat a_k\hat a_{k'}^\dagger\rangle=\delta_{kk'}$, so

$$
\big\langle(\hat u_{j+1}-\hat u_j)^2\big\rangle = \sum_{k\ne0}\frac{\hbar}{2Nm\omega_k}\,\big\lvert e^{ikd}-1\big\rvert^2 = \sum_{k\ne0}\frac{\hbar}{2Nm\omega_k}\,4\sin^2\frac{kd}{2} = \frac{\hbar}{2NK}\sum_{k\ne0}\omega_k ,
$$

using $4\sin^2(kd/2)=\omega_k^2/\omega_0^2=m\omega_k^2/K$. For $N\to\infty$ the sum becomes an integral over the Brillouin zone, $\frac1N\sum_k\to\frac{d}{2\pi}\int_{-\pi/d}^{\pi/d}dk$:

$$
\frac1N\sum_k\omega_k \to \frac{2\omega_0}{2\pi}\int_{-\pi}^{\pi}\Big\lvert\sin\frac{\phi}{2}\Big\rvert\,d\phi = \frac{4\omega_0}{\pi},
\qquad
\big\langle(\hat u_{j+1}-\hat u_j)^2\big\rangle \to \frac{2\hbar\omega_0}{\pi K} = \frac{2\hbar}{\pi\sqrt{Km}} .
$$

For comparison, an isolated mass held by two fixed springs (frequency $\sqrt2\,\omega_0$) has $\langle\hat u^2\rangle=\hbar/(2\sqrt2\sqrt{Km})=0.354\,\hbar/\sqrt{Km}$; the bond variance in the chain is $0.637\,\hbar/\sqrt{Km}$.

**(b)** $E_0=\sum_{k\ne0}\tfrac12\hbar\omega_k$ (the $k=0$ free-particle term contributes nothing in its lowest state), so

$$
\frac{E_0}{N} = \frac\hbar2\cdot\frac1N\sum_k\omega_k \to \frac{2}{\pi}\,\hbar\omega_0 = \frac{2}{\pi}\,\hbar\sqrt{\frac Km} .
$$

Comparing with (a): $E_0/N = K\langle(\hat u_{j+1}-\hat u_j)^2\rangle$, i.e. the mean potential energy per bond, $\tfrac12K\langle\cdot\rangle$, is half of the zero-point energy per atom, as the virial theorem requires.

**(c)** In thermal equilibrium the modes are independent and $\langle\hat a_k\hat a_k^\dagger+\hat a_k^\dagger\hat a_k\rangle=2\bar n_k+1=\coth(\hbar\omega_k/2k_BT)$, while $\langle\hat a_k\hat a_{k'}\rangle=0$. Each term of the sum in (a) is multiplied by this factor:

$$
\big\langle(\hat u_{j+1}-\hat u_j)^2\big\rangle_T = \frac{\hbar}{2NK}\sum_{k\ne0}\omega_k\coth\frac{\hbar\omega_k}{2k_BT}.
$$

For $k_BT\gg\hbar\omega_k$ for all $k$ (that is, $k_BT\gg2\hbar\omega_0$), $\coth z\to1/z$ and each term becomes $2k_BT/\hbar$:

$$
\big\langle(\hat u_{j+1}-\hat u_j)^2\big\rangle_T \to \frac{\hbar}{2NK}\,(N-1)\,\frac{2k_BT}{\hbar} \to \frac{k_BT}{K} .
$$

This is classical equipartition for the bond, $\tfrac12K\langle(\Delta u)^2\rangle=\tfrac12k_BT$. Neither $\hbar$ nor $m$ appears: classical configurational averages depend only on the potential energy.

**(d)** From (10.6), with the centre of mass fixed (drop $\hat Q_0$),

$$
\langle\hat u_j^2\rangle = \sum_{k\ne0}\frac{\hbar}{2Nm\omega_k} = \frac{\hbar}{4Nm\omega_0}\sum_{\nu=1}^{N-1}\frac{1}{\sin(\pi\nu/N)} .
$$

Unlike the sum in (a), this one is dominated by the long-wavelength modes, where $\sin(\pi\nu/N)\approx\pi\nu/N$. The two ends of the range ($\nu$ near 1 and near $N-1$) contribute equally, each giving $\frac N\pi\sum_{\nu=1}^{\sim N/2}\frac1\nu\approx\frac N\pi\ln N$, so

$$
\langle\hat u_j^2\rangle \simeq \frac{\hbar}{4Nm\omega_0}\cdot\frac{2N}{\pi}\ln N = \frac{\hbar}{2\pi m\omega_0}\,\ln N .
$$

(The exact large-$N$ form is $\frac{\hbar}{2\pi m\omega_0}[\ln N+\gamma_E+\ln(2/\pi)]$, with $\gamma_E=0.5772$ the Euler constant; the bracket is $\ln N+0.126$. Direct summation for $N=10^{3}$ gives $1.1194\,\hbar/m\omega_0$ against $1.1194$ from this formula.)

The displacement of an atom from its lattice site grows without bound as the chain lengthens, although every bond length fluctuates by only a finite amount: the long-wavelength modes, each of large zero-point amplitude because $\omega_k\to0$, add up to a slow random wandering of the lattice. A one-dimensional harmonic crystal therefore has no true long-range positional order even at $T=0$. The divergence is only logarithmic, so correlations decay as power laws (quasi-long-range order) and for any realistic $N$ the wandering is small. At $T>0$ the corresponding sum is $\sum_kk_BT/Nm\omega_k^2\propto N$, and order is destroyed outright. In three dimensions the phase-space factor $k^2\,dk$ removes the divergence in both cases, and crystals exist.

**(e)** $m=55.845\ \text{u}=9.273\times10^{-26}$ kg, $d=2.48$ Å, $c=5.94$ km/s. From $c=d\sqrt{K/m}$:

$$
\omega_0 = \frac cd = 2.395\times10^{13}\ \text{rad/s}, \qquad K = m\omega_0^2 = 53.2\ \text{N/m}, \qquad \hbar\omega_0 = 15.77\ \text{meV}.
$$

(The maximum phonon frequency is $2\omega_0/2\pi=7.6$ THz.) Then

$$
\sqrt{\big\langle(\hat u_{j+1}-\hat u_j)^2\big\rangle} = \sqrt{\frac{2\hbar}{\pi\sqrt{Km}}} = 5.50\ \text{pm} = 2.2\%\ \text{of } d,
\qquad
\frac{E_0}{N} = \frac2\pi\,\hbar\omega_0 = 10.0\ \text{meV}.
$$

The classical fluctuation equals the zero-point one when $k_BT/K=2\hbar\omega_0/\pi K$, i.e.

$$
T = \frac{2\hbar\omega_0}{\pi k_B} = 116\ \text{K},
$$

which is the zero-point energy per atom expressed as a temperature. Below roughly this temperature the atoms of the chain move mainly because of the uncertainty principle, not because of heat. Script 04 reproduces all three numbers.

---

## Problem 11 ★★ Is the mantle classical?

**(a)** Number density of atoms, with seven atoms per formula unit:

$$
n_{\rm at} = \frac{7N_A\rho}{M_{\rm mol}} = \frac{7\times6.0221\times10^{23}\times3222}{0.14069} = 9.654\times10^{28}\ \text{m}^{-3}.
$$

Debye velocity from (11.3):

$$
\frac{3}{v_D^3} = \frac{1}{(8590)^3}+\frac{2}{(5020)^3} = 1.578\times10^{-12}+1.581\times10^{-11} = 1.739\times10^{-11}\ \text{s}^3\,\text{m}^{-3}
\;\Rightarrow\; v_D = 5567\ \text{m/s}.
$$

The shear term is ten times the compressional one, so $v_D$ lies close to $v_S$. With $(6\pi^2n_{\rm at})^{1/3}=1.788\times10^{10}$ rad/m,

$$
\theta_D = \frac{\hbar v_D}{k_B}\big(6\pi^2n_{\rm at}\big)^{1/3} = \frac{1.0546\times10^{-34}\times5567\times1.788\times10^{10}}{1.3807\times10^{-23}} = 760\ \text{K}.
$$

**(b)** One mole of formula units contains $7N_A$ atoms, so $C_V^{\rm cl}=3\times7R=21R=174.6$ J mol⁻¹ K⁻¹, or $174.6/0.14069=1241$ J kg⁻¹ K⁻¹.

**(c)** Evaluating $f_D(z)=\frac{3}{z^3}\int_0^zt^4e^t(e^t-1)^{-2}dt$ by numerical quadrature at $z=\theta_D/T$:

| $T$ (K) | $z=\theta_D/T$ | $f_D(z)$ | $1-z^2/20$ | $C_V$ (J kg⁻¹ K⁻¹) |
|---|---|---|---|---|
| 300 | 2.534 | 0.740 | 0.679 | 919 |
| 1600 | 0.475 | 0.9888 | 0.9887 | 1227 |
| 2000 | 0.380 | 0.9928 | 0.9928 | 1232 |

At mantle temperatures the two-term expansion (11.5) is accurate to $10^{-4}$; at 300 K it is 8% low, as expected for $z>1$ (the next term, $+z^4/560$, repairs most of that).

**(d)** Solving $f_D(z)=\tfrac12$ numerically gives $z=4.02$, so the Debye heat capacity falls below half its classical value for $T<\theta_D/4.02=189$ K.

**(e)** *Upper mantle.* At 1600–2000 K, $T$ is two to three times $\theta_D$, so every mode has $\hbar\omega<k_BT$ and holds at least a few quanta; the quantum deficit is $z^2/20\approx1\%$. In convection and thermal-history calculations the lattice heat capacity of the mantle may be taken as $3k_B$ per atom, with anharmonic and $C_p-C_V$ corrections of a few percent that are larger than the quantum one. (Pressure raises $\theta_D$, but temperature along the geotherm rises too and $T/\theta_D$ stays above about 2.)

*Reliability at 300 K.* Poor at the 10–15% level. For MgO, Worked example 3 found that the elastic Debye temperature underestimates $C_V$ by 13% at room temperature, because the real spectrum is not $\propto\omega^2$ up to a sharp cutoff. Forsterite, with 28 atoms in its primitive cell, has 3 acoustic and 81 optical branches spread from roughly 4 to 30 THz (its SiO₄ stretching modes lie well above the Debye cutoff of 15.8 THz), so a single-parameter Debye spectrum is a cruder approximation still. The 0.74 above should be read as "roughly three quarters", and quantitative work uses a measured or computed density of states (for example Kieffer-type models). The high-temperature results are robust, because as $T\to\infty$ every model tends to $3Nk_B$ and the leading correction depends only on the mean-square frequency.

---

## Problem 12 ★★★ Decoherence of a cat state

**(a) Rotating frame.** In the interaction picture with respect to $\hat H=\hbar\omega\hat a^\dagger\hat a$, $\hat a\to\hat a\,e^{-i\omega t}$. The damping term contains $\hat a$ and $\hat a^\dagger$ only in the combinations $\hat a\hat\rho\hat a^\dagger$, $\hat a^\dagger\hat a\hat\rho$ and $\hat\rho\hat a^\dagger\hat a$, in which the phase factors cancel, so the dissipator has the same form in the rotating frame and the Hamiltonian term disappears. Physically: free evolution rotates the Wigner function rigidly at $\omega$ (Section 8.1) and the damping is isotropic in phase space, so the two commute. Setting $\hat H=0$ shows the state as seen by an observer co-rotating with the oscillation; the parity and $\langle\hat n\rangle$ are unaffected because they are rotation-invariant.

**Script.** The following extends script 02 (same conventions: phase-space coordinate $\beta$ of (8.4), vacuum peak $2/\pi$). It runs in about two seconds.

```python
import numpy as np
import qutip as qt
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

N = 60            # Fock-space truncation (levels); populated levels stay below about 25
kappa = 1.0       # energy damping rate; sets the unit of time (1/kappa)
a = qt.destroy(N)
parity = (1j * np.pi * a.dag() * a).expm()          # (-1)^n


def even_cat(gamma):
    return (qt.coherent(N, gamma) + qt.coherent(N, -gamma)).unit()


def parity_exact(gamma, t):
    s = np.exp(-kappa * t)
    return (np.exp(-2 * gamma**2 * s) + np.exp(-2 * gamma**2 * (1 - s))) / (1 + np.exp(-2 * gamma**2))


# (a), (b): gamma = 2 in the rotating frame (H = 0)
gamma = 2.0
tlist = np.linspace(0, 1, 201)                      # times in units of 1/kappa
H = 0 * a.dag() * a
res = qt.mesolve(H, even_cat(gamma), tlist, c_ops=[np.sqrt(kappa) * a],
                 e_ops=[a.dag() * a, parity],
                 options={"atol": 1e-12, "rtol": 1e-10, "store_states": True})
n_t, par_t = res.expect
n0 = gamma**2 * np.tanh(gamma**2)                   # <n> of the even cat
assert np.max(np.abs(n_t - n0 * np.exp(-kappa * tlist))) < 1e-6
assert np.max(np.abs(par_t - parity_exact(gamma, tlist))) < 1e-5

xv = np.linspace(-4, 4, 161)                        # grid for Re beta and Im beta
fig, axes = plt.subplots(1, 4, figsize=(14, 3.6), sharey=True)
for ax, kt in zip(axes, (0.0, 0.05, 0.2, 1.0)):
    i = np.argmin(np.abs(tlist - kt))
    W = qt.wigner(res.states[i], xv, xv, g=2)       # g = 2: axes are Re beta, Im beta
    ax.contourf(xv, xv, W, 61, cmap="RdBu_r", vmin=-2 / np.pi, vmax=2 / np.pi)   # blue: negative
    ax.set_title(rf"$\kappa t = {kt}$, min $W$ = {W.min():.3f}")
    ax.set_xlabel(r"Re $\beta$")
    print(f"kappa t = {kt:4.2f}: <n> = {n_t[i]:.3f}, parity = {par_t[i]:.4f}, min W = {W.min():+.4f}")
axes[0].set_ylabel(r"Im $\beta$")
fig.savefig("cat_decoherence.png", dpi=150, bbox_inches="tight")

# (d): initial slope of the parity, d<Pi>/dt = Tr(Pi L[rho]) at t = 0
for g in (1.0, 2.0, 3.0):
    rho0 = qt.ket2dm(even_cat(g))
    L_rho = kappa * (a * rho0 * a.dag() - 0.5 * (a.dag() * a * rho0 + rho0 * a.dag() * a))
    slope = (parity * L_rho).tr().real
    exact = -2 * g**2 * kappa * np.tanh(g**2)
    assert abs(slope - exact) < 1e-8
    print(f"gamma = {g}: d<Pi>/dt(0) = {slope:.6f} kappa, analytic {exact:.6f} kappa")
```

**Output and what the figure shows.**

| $\kappa t$ | $\langle\hat n\rangle$ | $\langle\hat\Pi\rangle$ (numerical = analytic) | $\min W$ (units of $1/2\hbar$) |
|---|---|---|---|
| 0 | 3.997 | 1.0000 | $-0.469$ |
| 0.05 | 3.802 | 0.6772 | $-0.313$ |
| 0.2 | 3.273 | 0.2359 | $-0.105$ |
| 1 | 1.471 | 0.0591 | $0.000$ |

At $\kappa t=0$ the Wigner function is that of Figure 3: two blobs at $\beta=\pm2$ and fringes between them. At $\kappa t=0.05$, when the energy has fallen by 5%, the fringe contrast is already down by a third; at $\kappa t=0.2$ it is a faint ripple; at $\kappa t=1$ nothing negative is left and the two blobs, now at $\pm2e^{-1/2}=\pm1.21$, are those of a mixture. The blobs move slowly inwards and the fringes vanish quickly. $W$ at the origin equals $(2/\pi)\langle\hat\Pi\rangle$ at each time, as (8.6) requires.

**(b)** $\langle\hat n\rangle(t)=\langle\hat n\rangle(0)\,e^{-\kappa t}$ with $\langle\hat n\rangle(0)=\gamma^2\tanh\gamma^2=3.997$ (slightly below $\gamma^2$ because the even cat contains only even $n$). The parity agrees with the formula to better than $10^{-5}$; both assertions pass.

**(c) Derivation.** Write $\gamma_t=\gamma e^{-\kappa t/2}$, $c(t)=e^{-2\gamma^2(1-e^{-\kappa t})}$ and $\mathcal N^2=2(1+e^{-2\gamma^2})$. The initial density operator is

$$
\hat\rho(0) = \frac{1}{\mathcal N^2}\Big(\lvert\gamma\rangle\langle\gamma\rvert+\lvert-\gamma\rangle\langle-\gamma\rvert+\lvert\gamma\rangle\langle-\gamma\rvert+\lvert-\gamma\rangle\langle\gamma\rvert\Big),
$$

and the master equation is linear, so each term evolves as given:

$$
\hat\rho(t) = \frac{1}{\mathcal N^2}\Big(\lvert\gamma_t\rangle\langle\gamma_t\rvert+\lvert-\gamma_t\rangle\langle-\gamma_t\rvert+c(t)\,\lvert\gamma_t\rangle\langle-\gamma_t\rvert+c(t)\,\lvert-\gamma_t\rangle\langle\gamma_t\rvert\Big).
$$

Parity reflects phase space: from (5.2), $\hat\Pi\lvert\alpha\rangle=\sum_n(-1)^n(\ldots)\lvert n\rangle=\lvert-\alpha\rangle$. Hence

$$
\operatorname{Tr}\big(\hat\Pi\,\lvert\gamma_t\rangle\langle\gamma_t\rvert\big) = \langle\gamma_t\vert-\gamma_t\rangle = e^{-2\gamma_t^2}, \qquad
\operatorname{Tr}\big(\hat\Pi\,\lvert\gamma_t\rangle\langle-\gamma_t\rvert\big) = \langle-\gamma_t\vert-\gamma_t\rangle = 1,
$$

using the overlap of Problem 4(a). The two "blob" terms each give $e^{-2\gamma_t^2}$ and the two interference terms each give $c(t)$:

$$
\langle\hat\Pi\rangle(t) = \frac{2e^{-2\gamma_t^2}+2c(t)}{\mathcal N^2} = \frac{e^{-2\gamma^2e^{-\kappa t}}+e^{-2\gamma^2(1-e^{-\kappa t})}}{1+e^{-2\gamma^2}} .
$$

The second term in the numerator is the coherence between the two components; the first is the small overlap of the two blobs at the origin, which grows as they approach each other and becomes 1 when the state has relaxed to the vacuum.

(The two given facts can themselves be checked in one line each. A coherent state is an eigenstate of $\hat a$, so the "jump" term $\hat a\hat\rho\hat a^\dagger$ does not change it and the remaining terms shrink its amplitude as a non-Hermitian Hamiltonian $-i\hbar\kappa\hat a^\dagger\hat a/2$ would. For the off-diagonal operator, the jump term gives $\hat a\lvert\gamma_t\rangle\langle-\gamma_t\rvert\hat a^\dagger=-\gamma_t^2\lvert\gamma_t\rangle\langle-\gamma_t\rvert$, of sign opposite to the diagonal case, and this sign is what makes $c(t)$ decay at the rate $2\kappa\gamma_t^2$.)

**(d)** Differentiating at $t=0$:

$$
\frac{d}{dt}e^{-2\gamma^2e^{-\kappa t}}\Big\vert_0 = 2\gamma^2\kappa\,e^{-2\gamma^2}, \qquad
\frac{d}{dt}e^{-2\gamma^2(1-e^{-\kappa t})}\Big\vert_0 = -2\gamma^2\kappa,
$$

$$
\frac{d\langle\hat\Pi\rangle}{dt}\Big\vert_0 = -2\gamma^2\kappa\,\frac{1-e^{-2\gamma^2}}{1+e^{-2\gamma^2}} = -2\gamma^2\kappa\tanh\gamma^2 .
$$

The script evaluates $\operatorname{Tr}(\hat\Pi\,\dot{\hat\rho})$ at $t=0$ directly from the right-hand side of the master equation:

| $\gamma$ | numerical $d\langle\hat\Pi\rangle/dt$ | $-2\gamma^2\kappa\tanh\gamma^2$ |
|---|---|---|
| 1 | $-1.523188\,\kappa$ | $-1.523188\,\kappa$ |
| 2 | $-7.994634\,\kappa$ | $-7.994634\,\kappa$ |
| 3 | $-17.999999\,\kappa$ | $-17.999999\,\kappa$ |

*In words.* The energy decays at the rate $\kappa$ whatever the state. The coherence between the two components decays at $2\gamma^2\kappa=\kappa D^2/2$, where $D=2\gamma$ is the distance between them in phase space in the units of (8.4): faster than the energy by half the squared separation measured in zero-point units, or equivalently by twice the mean number of quanta. The reason is that each quantum lost to the environment carries away information about which component the oscillator is in (the sign of the field amplitude), and the superposition does not survive the loss of even one quantum; quanta leave at the rate $\kappa\bar n$. For $\gamma\sim10^{10}$, an object displaced by $10^{10}$ zero-point amplitudes, the superposition would decay $10^{20}$ times faster than the energy. A macroscopic pendulum with a damping time of an hour would decohere in $10^{-17}$ s, far less than one period. Within standard quantum mechanics this is sufficient, with no change to the theory at large scales, to explain why interference between macroscopically distinct oscillation states is not seen ([Module 14](../14-open-systems-decoherence/README.md)). Whether the theory does hold unmodified at such scales is an experimental question, taken up in [Module 29](../29-foundations-interpretations/README.md). It is also why the experiments in the Applications section need oscillators with very large quality factors and small $\gamma$.

---

## Problem 13 ★★★ Entanglement in the ground state of coupled oscillators

**(a)** In terms of $\hat x_\pm=(\hat x_1\pm\hat x_2)/\sqrt2$ and $\hat p_\pm=(\hat p_1\pm\hat p_2)/\sqrt2$ (an orthogonal transformation, so $[\hat x_\pm,\hat p_\pm]=i\hbar$ and the cross-commutators vanish), $(\hat x_1-\hat x_2)^2=2\hat x_-^2$ and

$$
\hat H = \frac{\hat p_+^2}{2m}+\frac12m\omega_+^2\hat x_+^2+\frac{\hat p_-^2}{2m}+\frac12m\omega_-^2\hat x_-^2, \qquad \omega_+=\omega,\quad\omega_-=\omega\sqrt{1+2\epsilon}.
$$

The ground state is the product of the two normal-mode ground states. By (2.7), $\langle\hat x_\pm^2\rangle=\hbar/2m\omega_\pm$, $\langle\hat p_\pm^2\rangle=\hbar m\omega_\pm/2$, and all cross-moments between the $+$ and $-$ modes, and between $x$ and $p$, vanish. With $\hat x_1=(\hat x_++\hat x_-)/\sqrt2$,

$$
\langle\hat x_1^2\rangle = \tfrac12\big(\langle\hat x_+^2\rangle+\langle\hat x_-^2\rangle\big) = \frac{\hbar}{4m}\Big(\frac1{\omega_+}+\frac1{\omega_-}\Big), \qquad
\langle\hat p_1^2\rangle = \frac{\hbar m}{4}(\omega_++\omega_-), \qquad \langle\hat x_1\hat p_1+\hat p_1\hat x_1\rangle=0 .
$$

*The reduced state is Gaussian.* The two-oscillator Wigner function is a Gaussian in $(x_1,p_1,x_2,p_2)$; the reduced state of oscillator 1 has the Wigner function obtained by integrating over $(x_2,p_2)$, which is again a Gaussian, centred at the origin, with the variances just computed and no $x_1$–$p_1$ correlation.

*It is a thermal state.* Compare with (8.5) and (7.3). A thermal state of an oscillator of mass $m$ and frequency $\tilde\omega$ has a Gaussian Wigner function with $\langle\hat x^2\rangle=(\hbar/2m\tilde\omega)(2\bar n+1)$ and $\langle\hat p^2\rangle=(\hbar m\tilde\omega/2)(2\bar n+1)$. Two numbers, $\tilde\omega$ and $\bar n$, can always be chosen to match two variances: the ratio fixes $\tilde\omega=\sqrt{\langle\hat p_1^2\rangle/\langle\hat x_1^2\rangle}/m=\sqrt{\omega_+\omega_-}$, and the product fixes

$$
2\bar n_1+1 = \frac2\hbar\sqrt{\langle\hat x_1^2\rangle\langle\hat p_1^2\rangle} = \frac{\omega_++\omega_-}{2\sqrt{\omega_+\omega_-}} .
$$

A state is determined by its Wigner function, so the reduced state *is* the thermal state of a fictitious oscillator of frequency $\sqrt{\omega_+\omega_-}$ with mean occupation $\bar n_1$. Its entropy, (7.5) with $k_B=1$, depends only on $\bar n_1$:

$$
S(\epsilon) = (\bar n_1+1)\ln(\bar n_1+1)-\bar n_1\ln\bar n_1, \qquad
\bar n_1 = \frac12\left[\frac{1+s}{2\sqrt s}-1\right],\quad s=\frac{\omega_-}{\omega_+}=\sqrt{1+2\epsilon}.
$$

A compact form: with $s=e^{2\chi}$, i.e. $\chi=\tfrac14\ln(1+2\epsilon)$, $2\bar n_1+1=\cosh\chi$ and $\bar n_1=\sinh^2(\chi/2)$.

**(b)** *Weak coupling.* $\chi\approx\epsilon/2$, so $\bar n_1\approx\chi^2/4=\epsilon^2/16$, and for $\bar n_1\ll1$, (7.5) gives $S\approx\bar n_1(1-\ln\bar n_1)$:

$$
\bar n_1\approx\frac{\epsilon^2}{16}, \qquad S\approx\frac{\epsilon^2}{16}\Big[1+\ln\frac{16}{\epsilon^2}\Big]\qquad(\epsilon\ll1).
$$

The entanglement is second order in the coupling, with a logarithm. At $\epsilon=0.01$ the exact values are $\bar n_1=6.13\times10^{-6}$ and $S=7.97\times10^{-5}$; the approximations give $6.25\times10^{-6}$ and $8.11\times10^{-5}$.

*Strong coupling.* $s\approx\sqrt{2\epsilon}\gg1$, so $2\bar n_1+1\approx\tfrac12\sqrt s$, and for $\bar n_1\gg1$, $S\approx\ln\bar n_1+1$:

$$
\bar n_1\approx\frac{(2\epsilon)^{1/4}}{4}-\frac12, \qquad S\approx\frac14\ln(2\epsilon)+1-\ln4\qquad(\epsilon\gg1).
$$

The entropy grows without bound but only logarithmically. At $\epsilon=10^{4}$: exact $\bar n_1=2.494$, $S=2.092$; approximations 2.473 and 2.090. In this limit the relative coordinate is frozen, $x_1\approx x_2$, while the centre of mass is as free as before: each oscillator's position is uncertain but perfectly correlated with the other's.

**(c)** Work in units $\hbar=m=\omega=1$, so $\hat H=\sum_j(\hat a_j^\dagger\hat a_j+\tfrac12)+\tfrac\epsilon2(\hat q_1-\hat q_2)^2$ with $\hat q_j=(\hat a_j+\hat a_j^\dagger)/\sqrt2$. The first half of the script below builds this in a product basis of `nf` levels per oscillator, finds the ground state, reshapes it into the matrix $\psi_{n_1n_2}$, forms the reduced density matrix $\psi\psi^{T}$ and computes $-\sum_ip_i\ln p_i$ from its eigenvalues. Results:

| $\epsilon$ | $S$ exact (nats) | $S$ Fock space | levels per oscillator for relative error $<10^{-6}$ | $E_0/\hbar\omega$ |
|---|---|---|---|---|
| 0.1 | 0.0044483 | 0.0044483 | 6 | 1.0477226 |
| 1.5 | 0.1368078 | 0.1368078 | 12 | 1.5000000 |
| 10 | 0.4492720 | 0.4492722 | 22 | 2.7912878 |

The ground-state energy agrees with $(\omega_++\omega_-)/2$. The number of levels needed grows with coupling because, in the basis of the *uncoupled* oscillators, the relative mode is squeezed by $r=\tfrac12\ln(\omega_-/\omega)$ (Problem 5), and by (6.4) its number distribution falls off only as $\tanh^{2k}r$. A basis adapted to $\sqrt{\omega_+\omega_-}$ would converge faster.

```python
import numpy as np
import scipy.sparse as sp
from scipy.linalg import eigvals, eigvalsh
from scipy.sparse.linalg import eigsh


def S_thermal(nu):
    """Entropy (nats) of a one-mode Gaussian state with 2 nbar + 1 = nu."""
    nb = (nu - 1) / 2
    return (nb + 1) * np.log(nb + 1) - nb * np.log(nb)


def S_exact(eps):
    s = np.sqrt(1 + 2 * eps)                        # omega_- / omega_+
    return S_thermal((1 + s) / (2 * np.sqrt(s)))    # eq. (10.8)


def S_fock(eps, nf):
    """Ground-state energy and entanglement entropy in a truncated two-mode Fock space."""
    a = sp.diags(np.sqrt(np.arange(1, nf)), 1, format="csr")   # annihilation operator
    one = sp.identity(nf, format="csr")
    q = (a + a.T) / np.sqrt(2)                                  # x / ell
    q1, q2 = sp.kron(q, one), sp.kron(one, q)
    num = sp.diags(np.arange(nf) + 0.5)
    H = sp.kron(num, one) + sp.kron(one, num) + 0.5 * eps * (q1 - q2) @ (q1 - q2)
    E0, v = eigsh(H.tocsc(), k=1, which="SA", tol=1e-13)        # units of hbar omega
    psi = v[:, 0].reshape(nf, nf)                               # psi[n1, n2]
    p = eigvalsh(psi @ psi.T)                                   # spectrum of rho_1
    p = p[p > 1e-15]
    return E0[0], float(-np.sum(p * np.log(p)))


for eps in (0.1, 1.5, 10.0):
    S_ex, E_ex = S_exact(eps), 0.5 * (1 + np.sqrt(1 + 2 * eps))
    for nf in range(4, 121, 2):
        E0, S = S_fock(eps, nf)
        if abs(S - S_ex) < 1e-6 * S_ex and abs(E0 - E_ex) < 1e-6:
            break
    assert abs(S - S_ex) < 1e-6
    print(f"eps = {eps:5.1f}: S exact {S_ex:.7f}, Fock {S:.7f} with {nf} levels; E0 = {E0:.7f}")


# (d) open pinned chain cut in the middle; units hbar = m = omega0 = 1
def half_chain_entropy(n_sites, w_pin):
    K = (np.diag(np.full(n_sites, w_pin**2 + 2.0))
         - np.diag(np.ones(n_sites - 1), 1) - np.diag(np.ones(n_sites - 1), -1))
    K[0, 0] -= 1.0
    K[-1, -1] -= 1.0                                # free ends have one neighbour
    w2, U = np.linalg.eigh(K)                       # squared normal-mode frequencies, mode shapes
    w = np.sqrt(w2)
    X = (U / (2 * w)) @ U.T                         # <u u^T> = K^(-1/2) / 2
    P = (U * (w / 2)) @ U.T                         # <p p^T> = K^(+1/2) / 2
    h = n_sites // 2
    nu = 2 * np.sqrt(np.clip(eigvals(X[:h, :h] @ P[:h, :h]).real, 0.25, None))
    nu = nu[nu > 1 + 1e-12]                         # symplectic eigenvalues of the left half
    return float(np.sum(S_thermal(nu)))


xis = np.array([5.0, 10.0, 20.0, 40.0])             # correlation length in units of d
S_half = np.array([half_chain_entropy(400, 1 / xi) for xi in xis])
slopes = np.diff(S_half) / np.diff(np.log(xis))
print("S(half chain):", np.round(S_half, 4), " slopes:", np.round(slopes, 4))
assert abs(slopes[-1] - 1 / 6) < 0.005
```

**(d)** For the open chain the potential-energy matrix (in units $m\omega_0^2$) is tridiagonal, with $\omega_p^2/\omega_0^2+2$ on the diagonal ($+1$ at the two ends) and $-1$ beside it. Its eigenvalues are the squared mode frequencies. In the ground state each normal mode has $\langle\hat Q_s^2\rangle=\hbar/2m\omega_s$ and $\langle\hat P_s^2\rangle=\hbar m\omega_s/2$, which transformed back to site coordinates gives the covariance matrices $\langle\hat u\hat u^{T}\rangle=\tfrac{\hbar}{2m}\mathsf K^{-1/2}$ and $\langle\hat p\hat p^{T}\rangle=\tfrac{\hbar m}{2}\mathsf K^{1/2}$, with $\mathsf K$ the matrix of squared frequencies. The reduced state of the left half is the Gaussian state with the corresponding $200\times200$ blocks $\mathsf X_A$, $\mathsf P_A$. It is a product of independent thermal modes, the generalisation of (a), whose values of $2\bar n+1$ are $\nu_i=(2/\hbar)\sqrt{\text{eigenvalues of }\mathsf X_A\mathsf P_A}$, and its entropy is $\sum_iS(\nu_i)$ (this is the method of script 04). Results:

| $\xi/d$ | 5 | 10 | 20 | 40 |
|---|---|---|---|---|
| $S$ (half chain, one cut), nats | 0.2726 | 0.3851 | 0.4997 | 0.6149 |
| $S$ (block of 256 sites, two cuts; script 04) | 0.5453 | 0.7702 | 0.9993 | 1.2298 |

The slopes $dS/d\ln\xi$ between successive columns are 0.162, 0.165 and 0.166 for the half chain, tending to $\tfrac16$, and each entry of the first row is half of the entry below it to four figures.

*The factor of two.* Only a few symplectic eigenvalues differ appreciably from 1, and the corresponding modes are localised within a few $\xi$ of the cut: the entanglement between two regions lives at their common boundary, because ground-state correlations decay over the distance $\xi$. The entropy therefore counts boundary points, not sites. A half chain has one boundary point and a block in a ring has two, and once the block is much longer than $\xi$ the two ends contribute independently, giving exactly twice the single-cut value. This is the one-dimensional area law, with Calabrese and Cardy's coefficient $c/6$ per boundary point and $c=1$ for a single bosonic field. In $D$ dimensions the same reasoning gives an entropy proportional to the area of the boundary ([Module 27](../27-entanglement-in-field-theory/README.md)).

**(e)** The whole system is in a single state vector, with zero entropy. Oscillator 1 alone has no state vector because the ground state, written in the variables $(x_1,x_2)$, is not a product: it is $\propto\exp[-m\omega_+(x_1+x_2)^2/4\hbar-m\omega_-(x_1-x_2)^2/4\hbar]$, whose cross term $x_1x_2$ vanishes only if $\omega_+=\omega_-$. Predictions for measurements on oscillator 1 require averaging over everything oscillator 2 might be doing, and that average is a mixture ([Module 13](../13-density-matrices-entanglement/README.md)). It has the *thermal* form because the state is Gaussian and any one-mode Gaussian state with zero mean is, up to a rescaling of $x$ against $p$, a thermal state: there is nothing else it could be. The "temperature" is not a property of any reservoir. It is defined by $\bar n_1=1/(e^{\hbar\tilde\omega/k_BT_{\rm eff}}-1)$ with $\tilde\omega=\sqrt{\omega_+\omega_-}$, and is set entirely by the coupling: $k_BT_{\rm eff}=\hbar\tilde\omega/\ln(1+1/\bar n_1)$ vanishes as $\epsilon\to0$. What plays the role of thermal noise is the zero-point motion of the *normal modes*, which oscillator 1 shares with its partner; the entropy $S$ measures correlations with the partner, not ignorance about a heat bath. No energy can be extracted from this "heat", and the purity is restored as soon as both oscillators are measured together. The same mechanism, with the partner replaced by the field modes beyond a horizon, gives the Unruh and Hawking temperatures ([Module 27](../27-entanglement-in-field-theory/README.md), [Module 28](../28-curved-spacetime-holography/README.md)); there, unlike here, the effective temperature is a genuine one that a detector registers.
