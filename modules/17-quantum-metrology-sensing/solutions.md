# Module 17 solutions: Quantum metrology and sensing

Equation numbers refer to the [module notes](README.md); the problems are in [problems.md](problems.md). Numerical answers were computed in Python with the constants listed at the head of the problem sheet and are rounded to the precision shown.

---

## Problem 1 ★ The information in a fringe

**(a)** One atom has two outcomes with probabilities $p_1$ and $p_0=1-p_1$, and $\partial_\phi p_0=-\partial_\phi p_1$. Equation (1.1) gives

$$
F_1=\frac{(\partial_\phi p_1)^2}{p_1}+\frac{(\partial_\phi p_1)^2}{1-p_1}=\frac{(\partial_\phi p_1)^2}{p_1(1-p_1)} .
$$

With $p_1=\tfrac12(1+V\cos\phi)$: $\partial_\phi p_1=-\tfrac12V\sin\phi$ and $p_1(1-p_1)=\tfrac14(1-V^2\cos^2\phi)$, so $F_1=V^2\sin^2\phi/(1-V^2\cos^2\phi)$. Fisher information is additive over independent atoms, so $F=NF_1$, which is (1.3).

**(b)** $\delta\phi\ge1/\sqrt F$ for one shot.

- $V=0.4$, $\phi=\pi/2$: $F=NV^2=3.2\times10^{4}$, $\delta\phi=1/(V\sqrt N)=5.59$ mrad.
- $V=0.4$, $\phi=0.2$: $F/N=0.16\times0.03947/(1-0.16\times0.96053)=7.46\times10^{-3}$, $F=1492$, $\delta\phi=25.9$ mrad, which is 4.6 times worse.
- $V=1$: $F=N\sin^2\phi/(1-\cos^2\phi)=N$ at every phase, $\delta\phi=1/\sqrt N=2.24$ mrad in both cases.

**(c)** For $V<1$, $F\to NV^2\phi^2/(1-V^2)\to0$. For $V=1$, $F=N$ for all $\phi\ne0$, so the limit is $N$. At the bottom of a fringe the slope $\partial_\phi p_1$ vanishes. With $V<1$ the binomial variance $p_1(1-p_1)=(1-V^2)/4$ stays finite there, so a small phase change is buried in noise that does not depend on it. With $V=1$ the probability of the "wrong" port itself goes to zero as $\phi^2/4$, and so does its variance: one is counting rare events against no background, and the ratio of squared slope to variance stays finite. Any background, however small, restores the first case, which is why real instruments work at mid-fringe.

**(d)** $\nu=(5.59/0.580)^2=93$ shots, which at 1.85 shots per second take 50 s.

## Problem 2 ★ A cavity, a water table, and the choice of instrument

**(a)** The missing mass is $M=\tfrac43\pi R^3\rho=\tfrac43\pi(3.0)^3\times2500=2.83\times10^{5}$ kg. At a horizontal offset $x$ the vertical attraction is $GMz/(x^2+z^2)^{3/2}$.

- Peak: $\delta g=-GM/z^2=-6.674\times10^{-11}\times2.83\times10^{5}/64=-2.95\times10^{-7}\ \text{m s}^{-2}=-29.5\ \mu$Gal.
- Half-width: $(1+x^2/z^2)^{-3/2}=\tfrac12$ gives $x=z\sqrt{2^{2/3}-1}=0.766\,z=6.1$ m.
- Gradient: $\lvert\partial(\delta g)/\partial z\rvert=2GM/z^3=7.37\times10^{-8}\ \text{s}^{-2}=74$ E.

**(b)** $10^{-8}/3.086\times10^{-6}\ \text{m}=3.2$ mm.

**(c)** The slab adds a surface density $1000\times0.25\times1.0=250\ \text{kg m}^{-2}$: $\delta g=2\pi G\times250=1.05\times10^{-7}\ \text{m s}^{-2}=10.5\ \mu$Gal. A signal-to-noise ratio of 5 needs a noise of $2.1\ \mu$Gal: $\tau=(50/2.1)^2=570$ s, about ten minutes.

**(d)** *Cavity profile.* The anomaly is $30\ \mu$Gal with a full width at half maximum of 12 m, so stations every 2 to 3 m are needed, some 40 of them. A spring gravimeter reading to $5\ \mu$Gal in a minute gives a signal-to-noise ratio of 6 per station, and its drift is handled by returning to a base station every hour. This is the standard microgravity survey and the right tool: the target is a spatial variation over an hour, for which a relative instrument is sufficient. An atom gravimeter would reach $2\ \mu$Gal in ten minutes per station and need no base ties, but takes ten times longer per station. A gradiometer of the Birmingham type, with clouds 0.5 m and 1.5 m above the ground, would see $GM(1/8.5^2-1/9.5^2)/1\ \text{m}=52$ E (less than the 74 E point value at the surface, because the baseline is not small compared with the depth), at 20 E per station.

*Water table.* The signal is $10\ \mu$Gal developing over months. A spring gravimeter drifts by more than that in a day, so it can be used only in repeated campaigns tied to an absolute reference. The choice is between a superconducting gravimeter (the quietest, with a drift of a few $\mu$Gal per year, which is acceptable here but must be checked against an absolute instrument) and an absolute instrument: periodic visits with a falling-corner-cube gravimeter ($2\ \mu$Gal) or a continuously running atom gravimeter (below $1\ \mu$Gal stability over a month, no drift, no wear).

## Problem 3 ★★ Three probes for the same interferometer

**(a)** (i) The coherent spin state along $x$ is a product of $(\lvert0\rangle+\lvert1\rangle)/\sqrt2$. Each atom has $\langle\sigma_z\rangle=0$ and $\langle\sigma_z^2\rangle=1$, so $\operatorname{Var}(\sigma_z/2)=\tfrac14$; the atoms are independent, so $(\Delta J_z)^2=N/4$ and $F_Q=4(\Delta J_z)^2=N$. (ii) In the GHZ state $J_z=\pm N/2$ with probability $\tfrac12$ each: $\langle J_z\rangle=0$, $\langle J_z^2\rangle=N^2/4$, $F_Q=N^2$.

**(b)** $\sigma_z^2=\mathbb 1$, so $\operatorname{Var}(\sigma_z/2)=\tfrac14(1-\langle\sigma_z\rangle^2)\le\tfrac14$, for pure or mixed states. In the proof of (2.5), additivity gives $F_Q\le N$ for each *product* state, using $F_Q\le4(\Delta G)^2$. A separable state is a convex mixture $\sum_kq_k\rho^{(k)}_1\otimes\cdots\otimes\rho^{(k)}_N$ of product states; convexity, $F_Q(\sum_kq_k\rho_k)\le\sum_kq_kF_Q(\rho_k)$, then extends the bound to the mixture.

**(c)** The generator is $J_y$ and the state is pure, so $F_Q=4(\Delta J_y)^2$. In $\lvert j,0\rangle$: $\langle J_y\rangle=0$ (the operators $J_\pm$ change $m$), and by the symmetry of the state about the $z$ axis $\langle J_x^2\rangle=\langle J_y^2\rangle=\tfrac12\langle J^2-J_z^2\rangle=\tfrac12j(j+1)$. With $j=N/2$,

$$
F_Q=2j(j+1)=\frac{N(N+2)}{2} .
$$

This is half the Heisenberg value $N^2$ for large $N$, from a state with no phase reference between its two halves.

**(d)** For $N=100$: coherent spin state $\delta\phi\ge1/\sqrt{100}=0.100$ rad; GHZ $1/100=0.010$ rad; twin-Fock $1/\sqrt{5100}=0.0140$ rad.

**(e)** $\langle J_z\rangle=0$ because $m=0$, and $\langle J_x\rangle=\langle J_y\rangle=0$ because $J_\pm$ change $m$. So $\langle\mathbf J\rangle=0$: on the sphere the state is a ring around the equator, not a blob. A rotation by $\phi$ about $y$ tilts the ring. The mean of $J_z$ stays zero for every $\phi$, so the mean population difference is useless and the squeezing parameter (4.1) is not defined. The tilt shows up in the *width* of the distribution: $\langle J_z^2\rangle=\tfrac12j(j+1)\sin^2\phi$. One must measure the variance of the population difference (or its full distribution, or the parity), which requires counting atoms with single-particle resolution. This is the general situation for states beyond the squeezing optimum, noted at the end of Section 4.1.

## Problem 4 ★★ Entanglement against dephasing in a clock

Throughout, $\sigma_y=\delta\omega/(2\pi\nu_0)$ with $2\pi\nu_0=2.697\times10^{15}$ rad/s.

**(a)** From (3.2), $(\delta\omega)^2=e^{2\gamma T}/(NT\tau)$. Setting the derivative of $e^{2\gamma T}/T$ to zero gives $2\gamma T=1$: $T=1/2\gamma=5.0$ s, and $(\delta\omega)^2=2e\gamma/(N\tau)$. Numerically $\delta\omega=\sqrt{2e\times0.10/10^{4}}=7.37\times10^{-3}\ \text{rad s}^{-1}$ at $\tau=1$ s, so

$$
A=\frac{7.37\times10^{-3}}{2.697\times10^{15}}=2.7\times10^{-18} .
$$

**(b)** From (3.3) the optimum is $T=1/(2N\gamma)=0.50$ ms and $A$ is the same, $2.7\times10^{-18}$. The clock would have to prepare a $10^4$-atom GHZ state, interrogate it and read it out two thousand times per second with no dead time, to gain nothing. Any dead time makes it worse than the uncorrelated clock.

**(c)** Minimise $f(T)=(\xi^2+e^{2\gamma T}-1)/T$ with $\xi^2=0.1$. The stationarity condition $e^{2\gamma T}(2\gamma T-1)=\xi^2-1$ has the root $\gamma T=0.196$: $T=1.96$ s. Then $f=0.2959\ \text{s}^{-1}$, $\delta\omega=\sqrt{f/N}=5.44\times10^{-3}\ \text{rad s}^{-1}$ and $A=2.0\times10^{-18}$. The gain over (a) is 1.36 in standard deviation (1.84 in variance), out of a possible $\sqrt{10}=3.16$.

**(d)** At $T=0.5$ s, $e^{2\gamma T}-1=0.1052$.

- Uncorrelated: $(\delta\omega)^2=1.1052/(10^4\times0.5)$, $\delta\omega=1.487\times10^{-2}\ \text{rad s}^{-1}$, $A=5.5\times10^{-18}$.
- Squeezed: $(\delta\omega)^2=0.2052/(10^4\times0.5)$, $\delta\omega=6.41\times10^{-3}\ \text{rad s}^{-1}$, $A=2.4\times10^{-18}$.

The gain is 2.32 in standard deviation (5.4 in variance). When the interrogation time is fixed by something other than atomic decoherence and $T\ll T_2$, the noise that dephasing adds back, $2\gamma T=0.1$, is small, and most of the squeezing survives. In (c) the unsqueezed clock was free to use $T=T_2/2$, where the added noise is of order one and squeezing can only help by shortening $T$. This is the first bullet of Section 3.3. Note also that the squeezed clock at $T=0.5$ s ($2.4\times10^{-18}$) beats the *optimal* unsqueezed clock at $T=5$ s ($2.7\times10^{-18}$), with a laser ten times less coherent.

## Problem 5 ★★ A ten-metre atomic fountain

**(a)** $k_{\rm eff}gT^2=1.6106\times10^{7}\times9.81\times(1.15)^2=2.09\times10^{8}$ rad. The scale factor is $k_{\rm eff}T^2=2.13\times10^{7}\ \text{rad}/(\text{m s}^{-2})$, so $1\ \mu$Gal is 0.213 rad.

**(b)** The first pulse is a time $T$ before the apex. Height risen: $\tfrac12gT^2=6.49$ m. Speed at the first pulse: $gT=11.3$ m/s. The arms differ in velocity by $\hbar k_{\rm eff}/m=1.0546\times10^{-34}\times1.6106\times10^{7}/1.4432\times10^{-25}=11.77$ mm/s for a time $T$, so the maximum separation is $1.35$ cm: each atom is in a superposition of two places more than a centimetre apart.

**(c)** $\sigma_g^{\rm shot}=1/(\sqrt N\,k_{\rm eff}T^2)=1/(10^{3}\times2.13\times10^{7})=4.7\times10^{-11}\ \text{m s}^{-2}=4.8\times10^{-12}g=4.7\times10^{-3}\ \mu$Gal.

**(d)** From (5.8), $\sqrt{S_a}=\sigma_g^{\rm shot}\sqrt{3T}=4.7\times10^{-11}\times1.857=8.7\times10^{-11}\ \text{m s}^{-2}/\sqrt{\text{Hz}}$, a thousand times below a quiet site, and this at all frequencies below about $1/2T=0.4$ Hz, which include the microseism band. No isolation system comes close. Such an instrument cannot use its sensitivity as a gravimeter. It is used differentially: two clouds or two isotopes share the mirror, and the vibration cancels as in (5.9). Its applications are tests of the equivalence principle, gradiometry, and searches for new forces.

**(e)** With a gradient, $g$ depends on height, $g(z)=g(z_{\rm ref})-\Gamma_{zz}(z-z_{\rm ref})$ with $z$ upwards. Shifting the whole trajectory by $\delta z_0$ changes the acceleration at every point of it by $\Gamma_{zz}\delta z_0$ in magnitude, and by (5.4) the phase by $k_{\rm eff}\Gamma_{zz}\,\delta z_0\,T^2$. With $\Gamma_{zz}=3.086\times10^{-6}\ \text{s}^{-2}$: $1.6106\times10^{7}\times3.086\times10^{-6}\times1.3225=65.7$ rad/m, or 66 mrad per millimetre. The projection noise is $1/\sqrt N=1$ mrad, reached at $\delta z_0=15\ \mu$m. The launch position must be reproducible to tens of micrometres (and the launch velocity correspondingly), or the gradient must be compensated. In a 10 m fountain the gravity gradient is a leading source of noise and systematic error, which it is not at $T=60$ ms.

## Problem 6 ★★ The gravimeter as a filter

**(a)** Write the second difference as $[x(2T)-x(T)]-[x(T)-x(0)]=\int_T^{2T}v\,dt-\int_0^Tv\,dt$ with $v(t)=v(0)+\int_0^ta(s)\,ds$. The constant $v(0)$ cancels. Exchanging the order of integration, an impulse of acceleration at time $s$ contributes to $v(t)$ for all $t>s$:

- if $s<T$ it contributes for a duration $T$ in the second interval and $T-s$ in the first: net weight $T-(T-s)=s$;
- if $s>T$ it contributes for $2T-s$ in the second interval only.

Hence $\delta\Phi=k_{\rm eff}\int_0^{2T}w(s)a(s)\,ds$ with $w=s$ for $s<T$ and $w=2T-s$ for $s>T$.

**(b)** The triangle is the convolution of two rectangles of width $T$ and unit height (which has peak value $T$ and base $2T$), centred at $t=T$. The Fourier transform of one rectangle has modulus $\lvert2\sin(\omega T/2)/\omega\rvert$, and the transform of a convolution is the product, so

$$
\lvert H(\omega)\rvert=\left[\frac{2\sin(\omega T/2)}{\omega}\right]^2=\frac{4\sin^2(\omega T/2)}{\omega^2} .
$$

For $\omega T\ll1$, $\sin(\omega T/2)\to\omega T/2$ and $\lvert H\rvert\to T^2$. Zeros: $\omega T/2=n\pi$, that is $f=n/T$, $n=1,2,\dots$

**(c)** With the one-sided density $S_a(f)$ defined so that $\operatorname{Var}(a)=\int_0^\infty S_a\,df$, the phase variance is $\sigma_\Phi^2=k_{\rm eff}^2\int_0^\infty S_a(f)\lvert H(2\pi f)\rvert^2df$. For constant $S_a$, Parseval's theorem gives $\int_{-\infty}^{\infty}\lvert H\rvert^2df=\int w^2dt=2\int_0^Tt^2dt=2T^3/3$, and the one-sided integral is half of it. So $\sigma_\Phi^2=k_{\rm eff}^2S_aT^3/3$. Dividing by the scale factor $k_{\rm eff}T^2$: $\sigma_g^{\rm shot}=\sqrt{S_a/3T}$.

**(d)** (i) $a_0=(2\pi\times0.20)^2\times1.0\times10^{-6}=1.58\times10^{-6}\ \text{m s}^{-2}=158\ \mu$Gal. At 0.2 Hz, $\omega T/2=0.0377$ and $\lvert H\rvert/T^2=0.9995$: no attenuation. Phase amplitude $k_{\rm eff}a_0\lvert H\rvert=1.6106\times10^{7}\times1.58\times10^{-6}\times3.6\times10^{-3}=0.092$ rad. The gravimeter reads the microseism as $\pm158\ \mu$Gal of shot-to-shot scatter (112 $\mu$Gal rms).

(ii) At 25 Hz, $\omega T/2=3\pi/2$, $\sin^2=1$ and $\lvert H\rvert/T^2=4/(3\pi)^2=0.045$. With no attenuation the phase would be $k_{\rm eff}a_0T^2=0.58$ rad; the actual amplitude is $0.58\times0.045=0.026$ rad, equivalent to $0.045\times10^{-5}\ \text{m s}^{-2}=45\ \mu$Gal. If the pump is not synchronised with the cycle this appears as noise of $45/\sqrt2=32\ \mu$Gal rms per shot; if it is synchronised, as a bias.

(iii) At $f=n/T=16.7,\ 33.3,\ 50.0$ Hz, and so on.

**(e)** The corner is $1/2T$. For $1/2T<0.2$ Hz, $T>2.5$ s. A dropped cloud would fall $\tfrac12g(2T)^2=123$ m, and a fountain would need 31 m. On the ground the microseism cannot be filtered out by the atoms; it is removed by measuring it (hybridisation), by isolation, or by differencing.

## Problem 7 ★★ The tunnel survey

**(a)** $k_{\rm eff}LT^2\times1\ \text{E}=1.6106\times10^{7}\times1.0\times(0.085)^2\times10^{-9}=1.164\times10^{-4}$ rad: 0.116 mrad per E. The 150 E peak is 17.5 mrad, the value quoted in the paper.

**(b)** A sensitivity of 44 E/$\sqrt{\text{Hz}}$ at $T_c=1.5$ s is $44/\sqrt{1.5}=35.9$ E per shot, or $35.9\times0.1164=4.18$ mrad. Setting $\sqrt{2/N}=4.18\times10^{-3}$ gives $N=1.1\times10^{5}$ atoms per cloud, the same order as the roughly $10^5$ atoms per cloud reported in the paper.

**(c)** $(466/20)^2=543$ s, nine minutes, in line with the paper's statement that 20 E is reached within ten minutes. At the projection-noise limit $(44/20)^2=4.8$ s. The ratio is $(466/44)^2=112$.

**(d)** A line mass a distance $z$ directly below gives $\delta g=2G\lambda/z$. The lower cloud is at $z$, the upper at $z+L$, and the gradiometer measures

$$
\frac{\delta g(z)-\delta g(z+L)}{L}=\frac{2G\lambda}{L}\left[\frac1z-\frac1{z+L}\right]=\frac{2G\lambda}{z(z+L)} .
$$

For $z=1.89+0.5=2.39$ m: $2G\lambda=1.014\times10^{-6}\ \text{m}^2\text{s}^{-2}$ in magnitude, and the signal is $1.014\times10^{-6}/(2.39\times3.39)=1.25\times10^{-7}\ \text{s}^{-2}=125$ E, close to the 150 E of the paper's model, which includes the real geometry. For a peak of $3\times20=60$ E: $z(z+1)=1.014\times10^{-6}/6\times10^{-8}=16.9\ \text{m}^2$, $z=3.64$ m, so the centre could be 3.1 m below ground. Because a line-mass gradient falls as $1/z^2$, the depth range is short: doubling the depth costs a factor of four in signal and sixteen in averaging time.

**(e)** Both clouds are interrogated by the same laser pulses reflected from the same mirror. A mirror displacement adds the same phase $k_{\rm eff}[x(0)-2x(T)+x(2T)]$ to both interferometers, so it cancels in the difference (5.9). Each interferometer's own fringe is scrambled, but the pair of outputs for each shot lies on an ellipse whose shape depends only on the differential phase (problem 13). The price is that the common signal, $g$ itself, is lost.

## Problem 8 ★★ Squeezed light, loss and the standard quantum limit

**(a)** $X_{\rm in}$ and $X_{\rm vac}$ are operators on different modes and are uncorrelated, and the vacuum has unit variance in the normalisation (4.5). So $\operatorname{Var}X_{\rm out}=\eta\operatorname{Var}X_{\rm in}+(1-\eta)\operatorname{Var}X_{\rm vac}=\eta V_{\rm in}+1-\eta$. (The coefficients $\sqrt\eta$ and $\sqrt{1-\eta}$ are fixed by requiring $[X_{1,\rm out},X_{2,\rm out}]=2i$.)

**(b)** $V_{\rm in}=10^{-1.7}=0.01995$. Solving (3.6), $\eta=(1-V_{\rm out})/(1-V_{\rm in})$.

- 5.8 dB: $V_{\rm out}=10^{-0.58}=0.2630$, $\eta=0.752$ (loss 25%).
- 4.0 dB: $V_{\rm out}=10^{-0.40}=0.3981$, $\eta=0.614$ (loss 39%).

The answer is insensitive to the assumed 17 dB: with an infinitely squeezed source the losses would be 26% and 40%. (Phase noise between the squeezed field and the local oscillator also degrades squeezing; attributing everything to loss gives an upper bound on the loss.)

**(c)** $h_{\rm SQL}=\sqrt{8\hbar/(m\Omega^2L^2)}$ with $\Omega=2\pi\times70$ rad/s: $\sqrt{8\times1.0546\times10^{-34}/(40\times(439.8)^2\times(3995)^2)}=2.6\times10^{-24}\ \text{Hz}^{-1/2}$.

**(d)** $P=mc\,\Omega_{\rm SQL}^2/(8k)$ with $k=2\pi/1064\ \text{nm}=5.905\times10^{6}$ rad/m and $\Omega_{\rm SQL}=251.3$ rad/s: for 40 kg, $P=1.6\times10^{7}$ W; for 1 g, 400 W. Sixteen megawatts on a mirror is not available. The detectors reach $\Omega_{\rm SQL}/2\pi$ of tens of hertz with a few hundred kilowatts because each arm is a cavity: the light makes many round trips, which multiplies both its phase response to mirror motion and its radiation-pressure force (Section 9). The scaling with mass shows why table-top optomechanics uses gram-scale and smaller mirrors, and why a gravitational-wave detector, with the heaviest mirrors, is the hardest place to see radiation-pressure noise and the place where it nevertheless had to be confronted.

**(e)** Below the SQL when $\tfrac12(\mathcal K+1/\mathcal K)V<1$: $\mathcal K+1/\mathcal K<4$, so $2-\sqrt3<\mathcal K<2+\sqrt3$, that is $0.268<\mathcal K<3.73$. With $\mathcal K=(\Omega_{\rm SQL}/\Omega)^2$ the band is $f_{\rm SQL}/\sqrt{3.73}<f<f_{\rm SQL}/\sqrt{0.268}$: 21 Hz to 77 Hz, with the largest margin, 3 dB, at 40 Hz. Jia et al. report sub-SQL quantum noise from 35 to 75 Hz. The model reproduces the upper edge and is too optimistic at the lower edge, where in the real detector the filter cavity's loss and imperfect rotation reduce the effective squeezing.

## Problem 9 ★ Josephson and SQUID numbers

**(a)** $2e/h=2\times1.6022\times10^{-19}/6.6261\times10^{-34}=4.836\times10^{14}$ Hz/V $=483.6$ MHz/$\mu$V. $\Phi_s=h/2e=2.068\times10^{-15}$ Wb.

**(b)** $E_J=\hbar I_0/2e=\Phi_sI_0/2\pi=3.29\times10^{-21}$ J. At 4.2 K, $k_BT=5.80\times10^{-23}$ J and $E_J/k_BT=57$. At 77 K, $k_BT=1.06\times10^{-21}$ J and the ratio is 3.1. The junction phase is a degree of freedom held in a potential of depth of order $E_J$. Thermal fluctuations must be small compared with it for the supercurrent to be stable, so a junction that works at 4 K with 10 $\mu$A is thermally smeared at 77 K: high-temperature devices need larger critical currents and are noisier.

**(c)** A current $I$ in the pickup loop makes a field $B=\mu_0I/2a$ at its centre. A small loop of area $A_s$ there, coaxial, receives a flux $\mu_0IA_s/2a$, so the mutual inductance is $M=\mu_0A_s/2a$. Mutual inductance is symmetric: a current $I_s$ in the small loop puts a flux $MI_s=\mu_0(I_sA_s)/2a=\mu_0m/2a$ through the pickup loop. Numerically $\Phi=4\pi\times10^{-7}\times10^{-12}/0.04=3.1\times10^{-17}$ Wb $=0.015\,\Phi_s$.

**(d)** The SQUID sees $1.5\times10^{-4}\,\Phi_s$, against $10^{-6}\,\Phi_s$ of noise in 1 Hz: a signal-to-noise ratio of 150. The intrinsic noise of the sensor corresponds to about $7\times10^{-15}\ \text{A m}^2/\sqrt{\text{Hz}}$. On these assumptions the practical floor of a rock magnetometer is not the SQUID. It is set by the sample holder, by flux motion in the shield and pickup structure, and by the environment, so further sensor improvements do not help. (The 1% transfer efficiency is an assumed, representative value.)

**(e)** $50\ \mu\text{T}/2\ \text{fT}=2.5\times10^{10}$ in a 1 Hz bandwidth. The two properties: the SQUID is a vector sensor, so a rotation of $4\times10^{-11}$ rad in the Earth's field already produces a signal equal to the noise; and its response is periodic in flux, so the flux-locked loop must follow every change without losing count of flux quanta, which sets a slew-rate requirement that motion and power-line interference can exceed.

## Problem 10 ★★ Reading an ODMR spectrum

**(a)** $b=28.025\ \text{GHz/T}\times50\ \mu\text{T}=1.401$ MHz. The states $m_s=\pm1$ are at $D\pm b$ and $m_s=0$ at zero: resonances at $2871.401$ MHz and $2868.599$ MHz.

**(b)** $H/h=DS_z^2+bS_x$. In the basis $\lvert0\rangle$, $\lvert B\rangle=(\lvert+1\rangle+\lvert-1\rangle)/\sqrt2$, $\lvert A\rangle=(\lvert+1\rangle-\lvert-1\rangle)/\sqrt2$, the operator $S_x$ connects only $\lvert0\rangle$ and $\lvert B\rangle$, with matrix element 1 (since $\langle\pm1\vert S_x\vert0\rangle=1/\sqrt2$). So $\lvert A\rangle$ is an eigenstate with energy $D$, and the other two come from

$$
\begin{pmatrix}0&b\\ b&D\end{pmatrix}:\qquad E_\pm=\frac D2\pm\sqrt{\frac{D^2}4+b^2}\simeq\begin{cases}D+b^2/D\\ -b^2/D .\end{cases}
$$

The resonances from the lowest state are at $D+b^2/D$ and $D+2b^2/D$. With $b^2/D=(1.401)^2/2870$ MHz $=0.68$ kHz: $D+0.68$ kHz and $D+1.37$ kHz (a direct numerical diagonalisation gives 0.684 and 1.368 kHz). A transverse field shifts the lines a thousand times less than the same field along the axis. To first order in $b/D$ an NV centre measures the *projection* of $\mathbf B$ on its axis.

**(c)** The four axes are along $(1,1,1)$, $(1,-1,-1)$, $(-1,1,-1)$ and $(-1,-1,1)$, each divided by $\sqrt3$. All make the same angle with $[001]$, with $\lvert\cos\rvert=1/\sqrt3$. The axial field is $50/\sqrt3=28.9\ \mu$T for all four, so the four orientations coincide: two resonances, at $D\pm0.809$ MHz (plus a common shift below a kilohertz from the transverse component). For a general direction the four projections differ and eight lines appear. The four unit vectors sum to zero, so the four projections sum to zero and three are independent: enough to determine the three components of $\mathbf B$. The spectrum gives magnitudes of projections; a small known bias field resolves the signs.

**(d)** Solving for $R$: $R=\left[\dfrac{4}{3\sqrt3}\dfrac{\Delta\nu}{(\gamma_e/2\pi)C_o\,\eta_B}\right]^2=\left[\dfrac{0.770\times10^{6}}{2.8025\times10^{10}\times0.02\times4\times10^{-6}}\right]^2=(343)^2=1.2\times10^{5}$ photons per second per pixel.

**(e)** A shift of 74 kHz read as a Zeeman shift at 28.025 kHz/$\mu$T is $2.6\ \mu$T per kelvin, as large as the signal of worked example 5. Temperature moves both resonances in the same direction and an axial field moves them in opposite directions, so the field is taken from the *difference* of the two resonance frequencies and the temperature from their mean.

## Problem 11 ★★ Clocks, heights and uplift

The redshift per unit height is $g/c^2=9.807/(2.9979\times10^{8})^2=1.091\times10^{-16}\ \text{m}^{-1}$.

**(a)** $1.091\times10^{-16}\times0.33=3.6\times10^{-17}$, or $3.6\times10^{-17}\times1.121\times10^{15}=0.040$ Hz.

**(b)** $1.09\times10^{-19}$ per millimetre. A resolution of $7.6\times10^{-21}$ corresponds to $7.6\times10^{-21}/1.091\times10^{-16}\ \text{m}=0.07$ mm.

**(c)** $\sigma_y(1\ \text{s})=\dfrac{1}{2\pi\times4.29228\times10^{14}\times1.0}\sqrt{\dfrac{2.0}{2000}}=3.708\times10^{-16}\times0.0316=1.17\times10^{-17}$. One clock reaches $10^{-18}$ in $(11.7)^2=137$ s. The difference of two has twice the variance: 275 s. (Real clocks are limited by the laser through the Dick effect and are several times worse; see Section 8.1.)

**(d)** An uplift of 1 cm/yr raises the clock in the Earth's field: its frequency increases by $1.09\times10^{-18}$ per year relative to a reference off the uplift area. Two campaigns each uncertain by $\sigma$ give a difference uncertain by $\sqrt2\sigma$.

- Clocks: $3\sqrt2\times10^{-18}/(1.09\times10^{-18}\ \text{yr}^{-1})=3.9$ years.
- Gravity: $3\sqrt2\times2\ \mu\text{Gal}/(2\ \mu\text{Gal yr}^{-1})=4.2$ years.

The two methods are, at these uncertainties, equally sensitive to uplift.

**(e)** The clock responds to $\delta W=-g\,\delta h+\delta V$, where $\delta V$ is the change of potential due to the redistributed mass. The first term is $1.09\times10^{-18}$ per centimetre whatever the mass does. The second is the change of the geoid itself, which in Fennoscandia is roughly half a millimetre per year against a centimetre per year of uplift, a correction of a few percent. So the ratio of frequency change to height change is nearly the same in both scenarios: the clock measures height above the geoid and is almost blind to the mass. The gravimeter's ratio changes by a third between the two scenarios. A clock (or GNSS) supplies the height change; gravity, combined with that height change, supplies the mass change; neither alone separates the two. The clock adds something GNSS does not: a height change referred directly to the equipotential, which is the quantity that matters for sea level.

## Problem 12 ★★★ Computational: noise that is common to all atoms

**(a)** In the computational basis $J_z\lvert x\rangle=(N/2-n_x)\lvert x\rangle$. Under $e^{-i\theta J_z}$ the element $\rho_{xy}$ acquires the factor $e^{i\theta(n_x-n_y)}$. Averaging over a Gaussian $\theta$ of variance $s^2$ gives $\exp[-s^2(n_x-n_y)^2/2]$, which is the stated factor if $s^2=2\gamma T$. For one atom ($n_x-n_y=\pm1$) the coherence decays as $e^{-\gamma T}$, so $\gamma$ is the single-atom rate. The GHZ state has a single coherence, between $n=0$ and $n=N$, which is multiplied by $e^{-N^2\gamma T}$. Its fringe visibility is $V=e^{-N^2\gamma T}$ and, as in (3.3), $F_Q=N^2V^2=N^2e^{-2N^2\gamma T}$.

**(b)** Only the dephasing function changes.

```python
def dephase_collective(rho, N, gT):
    """Collective dephasing: element (x, y) is multiplied by exp(-gT (n_x - n_y)^2),
    n_x = number of qubits in |1>. gT = gamma * T (dimensionless)."""
    n = popcount(np.arange(2**N)).astype(float)
    return rho * np.exp(-gT * (n[:, None] - n[None, :]) ** 2)

for N in range(2, 9):
    G = jz_diag(N)                                   # J_z eigenvalues, dimensionless
    F_ghz = qfi(dephase_collective(proj(ghz(N)), N, 0.01), G)
    assert np.isclose(F_ghz, N**2 * np.exp(-2 * N**2 * 0.01), rtol=1e-8)

    def R(psi, gT):                                  # N tau (delta omega)^2 / (2 gamma)
        return N / (2 * gT * qfi(dephase_collective(proj(psi), N, gT), G))

    r_prod = minimize_scalar(lambda x: R(css_x(N), x), bounds=(1e-3, 3), method="bounded")
    r_ghz = minimize_scalar(lambda x: R(ghz(N), x), bounds=(1e-4, 1), method="bounded")
    print(N, r_prod.fun, r_prod.x, r_ghz.fun, r_ghz.x)
```

The assertion passes for every $N$.

**(c)** The estimate of $\phi$ from the mean spin has two independent errors: the projection noise, of variance $1/N$ by (2.3), and the random common rotation $\theta$ itself, of variance $2\gamma T$, which is indistinguishable from the signal. So $\operatorname{Var}\hat\phi\approx1/N+2\gamma T$, and for nearly Gaussian statistics this estimator is optimal, giving $F_Q\approx(1/N+2\gamma T)^{-1}$. Numerically:

| $N$ | $\gamma T$ | $F_Q$ (exact) | $(1/N+2\gamma T)^{-1}$ |
|---|---|---|---|
| 4 | 0.01 | 3.703 | 3.704 |
| 4 | 0.05 | 2.851 | 2.857 |
| 4 | 0.20 | 1.523 | 1.538 |
| 8 | 0.01 | 6.896 | 6.897 |
| 8 | 0.05 | 4.440 | 4.444 |
| 8 | 0.20 | 1.901 | 1.905 |

For comparison, independent dephasing at $\gamma T=0.2$ leaves $F_Q=Ne^{-0.4}=5.36$ for $N=8$. Collective noise is far more damaging, because it is not averaged over the atoms.

**(d)**

| $N$ | product: $R_{\min}$ | at $\gamma T$ | $R_{\min}/N$ | GHZ: $R_{\min}$ | at $\gamma T$ |
|---|---|---|---|---|---|
| 2 | 3.61 | 0.473 | 1.80 | 5.44 | 0.1250 |
| 3 | 4.55 | 0.451 | 1.52 | 8.15 | 0.0556 |
| 4 | 5.53 | 0.435 | 1.38 | 10.87 | 0.0313 |
| 5 | 6.53 | 0.422 | 1.31 | 13.59 | 0.0200 |
| 6 | 7.54 | 0.412 | 1.26 | 16.31 | 0.0139 |
| 7 | 8.55 | 0.403 | 1.22 | 19.03 | 0.0102 |
| 8 | 9.56 | 0.397 | 1.19 | 21.75 | 0.0078 |

The GHZ column is $eN$ at $\gamma T=1/2N^2$ to all digits, as follows from minimising $e^{2N^2\gamma T}/(N^2T\tau)$.

**(e)** Since $(\delta\omega)^2\tau=2\gamma R/N$:

- Product state: $(\delta\omega)^2\tau=2\gamma\times(1.80,\dots,1.19)$, falling towards $2\gamma$ as $N$ grows. From (c), $(\delta\omega)^2\tau\approx1/(NT)+2\gamma$: the first term can be made small, the second cannot. More atoms do not help beyond removing the projection noise.
- GHZ state: $(\delta\omega)^2\tau=2e\gamma$ for every $N$, worse than the product state by a factor approaching $e$.

With collective noise there is no $1/N$ at all in the limit, and maximal entanglement is harmful: the GHZ coherence decays at $N^2$ times the single-atom rate, the scaling observed by Monz et al., which more than cancels its $N^2$ Fisher information. The floor $2\gamma/\tau$ is simply the statement that a common white frequency noise cannot be told apart from the signal by any state, so it can only be averaged in time.

Two readings of this result. If the collective fluctuation is an *unwanted* disturbance of the quantity of interest (ambient field noise on a magnetometer, vibration of a gravimeter's mirror), the remedy is not more atoms or entanglement but a differential measurement or a state insensitive to the common mode: the gradiometer of (5.9), and the third bullet of Section 3.3. If the collective fluctuation is the thing to be measured, as with the laser of an optical clock, whose frequency wander the atoms exist to track, then it is signal, and it limits the usable Ramsey time $T$. At that fixed $T$, short compared with the atoms' own $T_2$, squeezing gives its full benefit: the first bullet of Section 3.3 and problem 4(d).

## Problem 13 ★★★ Computational: a gradiometer with scrambled fringes

**(a)** $x=\cos\theta$ and $y=\cos(\theta+\phi)=x\cos\phi-\sin\theta\sin\phi$. So $y-x\cos\phi=-\sin\theta\sin\phi$; squaring, $(y-x\cos\phi)^2=(1-x^2)\sin^2\phi$, which rearranges to $x^2+y^2-2xy\cos\phi=\sin^2\phi$. The common phase $\theta$ has been eliminated: it only decides where on the ellipse a shot falls. For $\phi=\pi/2$ the ellipse is a circle, for $\phi\to0$ it collapses to the line $y=x$.

**(b)** The measured fraction has binomial variance $P(1-P)/N$, so $\operatorname{Var}(x)=4P_{\rm u}(1-P_{\rm u})/N=(1-x^2)/N=\sin^2\theta/N$ and $\operatorname{Var}(y)=\sin^2(\theta+\phi)/N$. In the Gaussian approximation the Fisher matrix is $F_{ab}=\sum_{q=x,y}(\partial_aq)(\partial_bq)/\operatorname{Var}(q)$. Using $\partial_\theta x=-\sin\theta$, $\partial_\phi x=0$, $\partial_\theta y=\partial_\phi y=-\sin(\theta+\phi)$:

$$
F=N\begin{pmatrix}2&1\\1&1\end{pmatrix},\qquad F^{-1}=\frac1N\begin{pmatrix}1&-1\\-1&2\end{pmatrix},\qquad\operatorname{Var}\hat\phi\ge\frac2N
$$

(rows and columns ordered $\theta,\phi$). The sines cancel: with projection-limited detection every point of the ellipse is equally informative, because where the slope is small the binomial noise is small too (compare problem 1c). After 360 shots $\delta\phi\ge\sqrt{2/(10^{5}\times360)}=0.236$ mrad, which is $0.236/0.1164=2.0$ E.

**(c)** Reference implementation:

```python
import numpy as np
from scipy.optimize import minimize_scalar

rng = np.random.default_rng(1713)
k_eff = 4 * np.pi / 780.241e-9          # rad/m
T, L, E = 0.085, 1.0, 1e-9              # s, m, s^-2
per_E = k_eff * E * L * T**2            # rad per Eotvos (README eq. 5.9)

def simulate(phi, shots, vib_rms, N, sigma_d=0.0):
    """Return x = 1 - 2 P_u and y = 1 - 2 P_l for `shots` shots. vib_rms in rad."""
    theta = rng.normal(0.0, vib_rms, shots)
    p_u = 0.5 * (1 - np.cos(theta))
    p_l = 0.5 * (1 - np.cos(theta + phi))
    f_u = rng.binomial(N, p_u) / N + rng.normal(0, sigma_d, shots)
    f_l = rng.binomial(N, p_l) / N + rng.normal(0, sigma_d, shots)
    return 1 - 2 * f_u, 1 - 2 * f_l

def correlation_estimate(x, y):
    return np.arccos(np.mean(x * y) / np.sqrt(np.mean(x * x) * np.mean(y * y)))

def ellipse_estimate(x, y):
    cost = lambda c: np.sum((x * x + y * y - 2 * x * y * c - (1 - c * c)) ** 2)
    res = minimize_scalar(cost, bounds=(-0.999, 0.999), method="bounded",
                          options={"xatol": 1e-12})
    return np.arccos(res.x)

phi_true = np.pi / 2 + 150 * per_E
for est in (ellipse_estimate, correlation_estimate):
    out = np.array([est(*simulate(phi_true, 360, 30.0, 100_000)) for _ in range(1000)])
    out = (out - np.pi / 2) / per_E
    print(est.__name__, out.mean(), out.std())
```

Results from 1000 simulated stations, true signal 150 E:

| Estimator | Mean (E) | Standard deviation (E) |
|---|---|---|
| Ellipse equation | 150.0 | 2.5 |
| Correlation | 159 | 318 |
| Cramér–Rao bound (b) | | 2.0 |

The ellipse fit is unbiased at this level and within a factor 1.23 of the bound (a weighted fit would close the gap). The correlation estimator is more than a hundred times worse, and its error does not depend on $N$. The reason is that it relies on averages over $\theta$ equalling their expectation values. For $\phi\approx\pi/2$, $xy=-\tfrac12\sin2\theta$, whose sample mean over 360 random phases fluctuates by $(1/\sqrt8)/\sqrt{360}=0.0186$; dividing by $\langle x^2\rangle=\tfrac12$ gives an error of 0.037 rad in $\phi$, which is 320 E. The estimator confuses the accident of which phases the vibration happened to produce with a change of ellipse shape. The ellipse equation holds for each shot separately, so the distribution of $\theta$ is irrelevant.

**(d)** Repeating the simulation with detection noise: $\sigma_d=0.005$ gives 13 E per station, $\sigma_d=0.0075$ to $0.008$ gives 19 to 21 E, $\sigma_d=0.010$ gives 25 E (each from 1000 simulated stations, so uncertain by about 2%). So $\sigma_d\approx0.008$: a noise of 0.8% in each normalised population, five times the projection noise $1/(2\sqrt N)=0.16\%$ at mid-fringe. Per shot this is 43 mrad of differential phase, and at 1.5 s per shot about 460 E/$\sqrt{\text{Hz}}$. A realistic account of the 466 E/$\sqrt{\text{Hz}}$ would also include imperfect contrast and noise that is not common to the two clouds.

**(e)** Thirty radians of phase is $30/(k_{\rm eff}T^2)=2.6\times10^{-4}\ \text{m s}^{-2}=26$ mGal rms from shot to shot, with the fringe index unknown. The tunnel's signal in $g$ is about $40\ \mu$Gal. A single interferometer on this site measures nothing useful unless the mirror motion is recorded and subtracted to better than a part in a thousand, which is the hybrid scheme of Section 5.4.

## Problem 14 ★★ Explain and criticise: a press release

**(1) "A million entangled atoms … Heisenberg limit … a thousand times more sensitive than any classical gravimeter."** Three errors. First, the factor $\sqrt N=1000$ compares the Heisenberg limit with the projection noise *of the same atoms*, not with a classical instrument. Second, it is not available: with any fixed rate of dephasing or loss the gain from entanglement is a constant, at most $\sqrt e=1.65$ in the regime of (3.5), and the squeezing actually demonstrated in a light-pulse atom interferometer is 1.7 dB (a factor 1.2). Third, projection noise is not what limits a gravimeter. A field instrument with a projection-noise limit near $7\ \mu\text{Gal}/\sqrt{\text{Hz}}$ operates at $50\ \mu\text{Gal}/\sqrt{\text{Hz}}$ because of vibration (worked example 1), so removing the projection noise entirely would change the result by about 1%. And the comparison with classical instruments goes the other way: a superconducting gravimeter has 0.1 to 0.3 $\mu\text{Gal}/\sqrt{\text{Hz}}$.

**(2) "Immune to ground vibration."** The atoms are in free fall, but their position is read against a ruler fixed to a mirror on the ground. By the equivalence principle the instrument cannot tell acceleration of the atoms from acceleration of the mirror: (5.6). Vibration of $2.5\times10^{-7}\ \text{m s}^{-2}/\sqrt{\text{Hz}}$ gives $59\ \mu$Gal per shot at $T=60$ ms, and in the summit area of Etna, in strong volcanic tremor, the same type of instrument was noisier than at a quiet site. What is true: a *gradiometer* rejects vibration as a common mode.

**(3) "No calibration and no corrections."** Half right. The scale factor $k_{\rm eff}T^2$ rests on a laser wavelength and a clock, so the instrument is absolute and needs no calibration against another gravimeter; that is its real distinction. But absolute is not the same as free of systematic error. The accuracy budget of Section 5.5 (wavefront aberration at several $\mu$Gal, Coriolis at $10\ \mu$Gal per mm/s, tilt at $1\ \mu$Gal per $45\ \mu$rad, light shifts, the reference height at $3\ \mu$Gal per cm) limits the best instruments to 2 to 4 $\mu$Gal, and tides ($\pm150\ \mu$Gal), air pressure and polar motion must be corrected exactly as for any gravimeter.

**(4) "Will replace superconducting gravimeters."** No. For continuous observatory records the superconducting instrument is two orders of magnitude quieter than a field atom gravimeter (0.1 to 0.3 against $50\ \mu\text{Gal}/\sqrt{\text{Hz}}$) and resolves nanoGal signals in the tidal and normal-mode bands. What it lacks is an absolute scale and freedom from drift and steps. The two are complementary: the atom gravimeter is the absolute, drift-free reference, and is the instrument of choice where a cryogenic observatory instrument is impractical.

**(5) "On a drone … a kilometre below … in seconds."** Take a generous target: a sphere of radius 200 m and density contrast $300\ \text{kg m}^{-3}$ centred 1 km down. Its mass is $1.0\times10^{10}$ kg and its anomaly $GM/d^2=67\ \mu$Gal, with a gradient of 1.3 E. A stationary instrument at $50\ \mu\text{Gal}/\sqrt{\text{Hz}}$ needs about a minute for a signal-to-noise ratio of 10, per point. On a moving platform the accelerations are $0.1$ to $1\ \text{m s}^{-2}$, $10^{7}$ to $10^{8}\ \mu$Gal. The demonstrated performance of airborne atom gravimetry is 0.6 to 4 mGal after filtering over kilometres of track, ten to sixty times the signal, and a 1.3 E gradient is far below what any gradiometer resolves in seconds. The anomaly is also 1.5 km wide, so no instrument "maps" it from one spot.

**What is true.** An atom gravimeter is the only gravimeter that is absolute and can also run continuously for months without drift, wear or recalibration, and its test masses are identical from one instrument to the next. That makes it the natural instrument for long absolute time series in hard places and for repeat surveys without base-station ties; its sensitivity is ordinary.
