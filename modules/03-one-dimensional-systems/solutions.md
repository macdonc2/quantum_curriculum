# Module 03 solutions: One-dimensional systems

Equation numbers refer to the [module notes](README.md); problem statements are in [problems.md](problems.md). Numerical values were computed with the constants $\hbar^2/2m_e = 0.038100\ \text{eV nm}^2$, $\hbar = 6.582\times10^{-16}$ eV s, $\hbar c=197.327$ MeV fm.

---

## Problem 1 ★ The delta-well bound state in position and momentum

**(a)** $\int\lvert\psi\rvert^2dx = 2\kappa_0\int_0^\infty e^{-2\kappa_0x}dx = 1$. By symmetry $\langle x\rangle=0$, and

$$
\langle x^2\rangle = 2\kappa_0\int_0^\infty x^2e^{-2\kappa_0x}dx = 2\kappa_0\cdot\frac{2}{(2\kappa_0)^3} = \frac{1}{2\kappa_0^2}.
$$

**(b)** With $p_0\equiv\hbar\kappa_0$,

$$
\tilde\psi(p) = \frac{\sqrt{\kappa_0}}{\sqrt{2\pi\hbar}}\int_{-\infty}^{\infty}e^{-\kappa_0\lvert x\rvert}e^{-ipx/\hbar}dx
  = \frac{\sqrt{\kappa_0}}{\sqrt{2\pi\hbar}}\,\frac{2\kappa_0}{\kappa_0^2+p^2/\hbar^2}
  = \sqrt{\frac{2}{\pi}}\,\frac{p_0^{3/2}}{p^2+p_0^2}.
$$

The momentum density $\lvert\tilde\psi\rvert^2 = (2p_0^3/\pi)(p^2+p_0^2)^{-2}$ is a squared Lorentzian of half-width $p_0$. Using $\int_{-\infty}^\infty dp/(p^2+p_0^2)^2=\pi/2p_0^3$ and $\int_{-\infty}^\infty p^2dp/(p^2+p_0^2)^2=\pi/2p_0$:

$$
\int\lvert\tilde\psi\rvert^2dp = 1, \qquad \langle p^2\rangle = \frac{2p_0^3}{\pi}\cdot\frac{\pi}{2p_0} = p_0^2 = \hbar^2\kappa_0^2 .
$$

The $p^{-4}$ tail is the signature of the cusp at $x=0$; $\langle p^4\rangle$ diverges.

**(c)** $\Delta x = 1/(\sqrt2\,\kappa_0)$, $\Delta p=\hbar\kappa_0$, so $\Delta x\,\Delta p=\hbar/\sqrt2\approx0.707\,\hbar$, above the bound $\hbar/2$, which only a Gaussian saturates.

**(d)** $\langle\hat T\rangle=\langle p^2\rangle/2m=\hbar^2\kappa_0^2/2m = mg^2/2\hbar^2 = \lvert E\rvert$. $\langle\hat V\rangle=g\lvert\psi(0)\rvert^2=g\kappa_0=-mg^2/\hbar^2=2E$. The sum is $-mg^2/2\hbar^2=E$. The relation $\langle\hat T\rangle=-\tfrac12\langle\hat V\rangle$ is the virial theorem for a potential that scales as $V(\lambda x)=\lambda^{-1}V(x)$, which $\delta(x)$ does.

**(e)** The classically allowed region is the single point $x=0$, where $V=-\infty$; everywhere else $E<V=0$. The probability of being in the forbidden region is therefore 1. The bound state is entirely an evanescent wave. The probability of being beyond $\lvert x\rvert=1/\kappa_0$ is $e^{-2}=0.135$.

---

## Problem 2 ★ Ultracold neutrons and neutron guides

**(a)** Number density: $N=\rho N_A/M = (8908\ \text{kg m}^{-3})(6.022\times10^{23}\ \text{mol}^{-1})/(0.05869\ \text{kg mol}^{-1}) = 9.14\times10^{28}\ \text{m}^{-3}$. Then

$$
V_F = \frac{2\pi(1.0546\times10^{-34})^2(9.14\times10^{28})(10.3\times10^{-15})}{1.675\times10^{-27}}\ \text{J} = 3.93\times10^{-26}\ \text{J} = 245\ \text{neV}.
$$

**(b)** Total reflection at any angle requires the whole kinetic energy to be below the step: $\tfrac12m_nv_c^2=V_F$, so $v_c=\sqrt{2V_F/m_n}=6.85$ m/s. Against gravity, $m_ng_{\rm grav}=102.5$ neV per metre, so the neutron rises $V_F/m_ng_{\rm grav}=2.39$ m. Ultracold neutrons can be held in a bottle a few metres tall with nickel walls and no lid; this is how the neutron lifetime and electric dipole moment are measured.

**(c)** $E=\tfrac12m_nv^2=130.7$ neV, so $V_F-E=114.5$ neV and

$$
\kappa=\frac{\sqrt{2m_n(V_F-E)}}{\hbar} = 7.43\times10^{7}\ \text{m}^{-1}, \qquad \frac1\kappa = 13.5\ \text{nm}.
$$

The wavefunction penetrates some fifty atomic layers. The delay is $\tau=2/(v\kappa)=2/(5.0\times7.43\times10^7)\ \text{s}=5.4$ ns, the time to travel $2/\kappa=27$ nm at 5 m/s.

**(d)** The step depends only on the coordinate normal to the surface, so the motion parallel to the surface separates and is free. The normal motion is the 1D step problem of Section 4.2 with energy $E_\perp=\hbar^2k^2\sin^2\theta/2m_n$, $k=2\pi/\lambda$. Total reflection occurs when $E_\perp<V_F$:

$$
\sin^2\theta_c = \frac{V_F}{\hbar^2k^2/2m_n} = \frac{2\pi\hbar^2Nb_c}{m_n}\cdot\frac{2m_n\lambda^2}{4\pi^2\hbar^2} = \frac{Nb_c\lambda^2}{\pi}
\quad\Longrightarrow\quad \sin\theta_c=\lambda\sqrt{\frac{Nb_c}{\pi}} .
$$

For nickel $\sqrt{Nb_c/\pi}=1.73\times10^{7}\ \text{m}^{-1}$, i.e. 1.73 mrad per ångström. At $\lambda=1.8$ Å, $\theta_c=3.12$ mrad $=0.179^\circ$. This is total external reflection: the neutron refractive index of nickel is below 1 by $V_F/2E\approx5\times10^{-6}$ at 25 meV. It is the exact matter-wave counterpart of post-critical reflection at a fast half-space.

---

## Problem 3 ★ Apparent barrier height in an STM

**(a)** $I_2/I_1=e^{-2\kappa\,\Delta s}$ with $\Delta s=1.00$ Å:

$$
\kappa=\frac{\ln(1.00/0.12)}{2\times1.00\ \text{Å}} = \frac{2.120}{2.00\ \text{Å}} = 1.060\ \text{Å}^{-1}, \qquad
\varphi_{\rm app}=\frac{\hbar^2\kappa^2}{2m_e} = 3.810\ \text{eV Å}^2\times(1.060\ \text{Å}^{-1})^2 = 4.28\ \text{eV}.
$$

**(b)** $\delta\kappa/\kappa = \delta(\ln\text{ratio})/\ln\text{ratio} = 0.05/2.120=2.4$ %. Since $\varphi\propto\kappa^2$, $\delta\varphi/\varphi=4.7$ %, i.e. $\varphi_{\rm app}=4.3\pm0.2$ eV. The logarithm makes the measurement forgiving.

**(c)** $\delta I/I=2\kappa\,\delta s$, so $\delta s=0.01/(2\times1.060\ \text{Å}^{-1})=4.7\times10^{-3}$ Å $=0.47$ pm.

**(d)** Any one of: (i) the image potential rounds and lowers the barrier, increasingly so as the gap closes, so the effective height at sub-nanometre gaps is below the work function; (ii) the tip and sample attract and deform elastically, so the true gap changes by less than the piezo displacement and $\kappa$ is underestimated; (iii) adsorbates or a contamination layer in the gap provide a lower barrier. All three reduce the apparent barrier; values well below the work function are commonly reported, especially in air.

---

## Problem 4 ★★ Love waves from the finite well

**(a)** In each homogeneous region the SH equation is $\mu U''+(\rho\omega^2-\mu k_x^2)U=0$, i.e. $U''+(\omega^2/\beta^2-k_x^2)U=0$. Compare with (1.3) in a layer, $\psi''+(2m/\hbar^2)(E-V)\psi=0$, with continuity of $\psi$ and $\psi'/m$:

| Love waves | Quantum well |
|---|---|
| $U(z)$ | $\psi(x)$ |
| $\mu$ | $1/m$ |
| $\nu_1^2=\omega^2/\beta_1^2-k_x^2$ | $k^2=2m_w(E-V_{\rm well})/\hbar^2$ |
| $\nu_2^2=k_x^2-\omega^2/\beta_2^2$ | $\kappa^2=2m_b(V_0-E)/\hbar^2$ |
| free surface, $U'(0)=0$ | symmetry plane of an even state |

The stress-free condition $\mu U'(0)=0$ is the condition satisfied at the centre of a symmetric well by even states. So the layer of thickness $H$ with a free surface is half of a symmetric well of width $a=2H$, and only its even states are admissible; odd states have $U(0)=0$, a rigid surface. With unequal masses the even condition of (3.2) reads $(k/m_w)\tan(ka/2)=\kappa/m_b$, which translates to

$$
\mu_1\nu_1\tan(\nu_1H)=\mu_2\nu_2 ,
$$

the Love-wave dispersion relation.

**(b)** $\nu_1^2+\nu_2^2=\omega^2(1/\beta_1^2-1/\beta_2^2)$, so with $z=\nu_1H$: $\nu_2H=\sqrt{z_0^2-z^2}$ and the dispersion relation is

$$
z\tan z=\frac{\mu_2}{\mu_1}\sqrt{z_0^2-z^2},\qquad 0<z\le z_0 .
$$

On each interval $z\in[n\pi,\,n\pi+\pi/2)$ the left side rises monotonically from 0 to $+\infty$, while the right side falls monotonically to 0 at $z=z_0$. They cross exactly once on every such interval that starts below $z_0$, i.e. for $n\pi<z_0$, and nowhere else (on $(n\pi+\pi/2,(n+1)\pi)$ the left side is negative). The number of modes is therefore the number of integers $n\ge0$ with $n\pi<z_0$: $1+\lfloor z_0/\pi\rfloor$. The $n=0$ root exists for any $z_0>0$: the fundamental mode has no cut-off. This is theorem (d) of Section 2, that any attractive 1D well has a bound state (a slow layer of any thickness on a faster half-space is an attractive well at any frequency). Mode $n$ appears when $z_0=n\pi$:

$$
\omega_n=\frac{n\pi}{H\sqrt{1/\beta_1^2-1/\beta_2^2}},
$$

which does not involve $\mu_2/\mu_1$, because at cut-off $\nu_2=0$ and the right side vanishes whatever its prefactor.

**(c)** $\sqrt{1/\beta_1^2-1/\beta_2^2}=\sqrt{0.07716-0.04938}\ \text{s km}^{-1}=0.1667\ \text{s km}^{-1}$. The first higher mode cuts off at $f_1=\omega_1/2\pi=1/(2\times35\times0.1667)\ \text{Hz}=0.0857$ Hz (period 11.7 s). At 0.2 Hz, $z_0=2\pi(0.2)(35)(0.1667)=7.33$ and $1+\lfloor7.33/\pi\rfloor=3$ modes. At 1 Hz, $z_0=36.65$ and there are 12 modes.

**(d)** For $z_0\ll1$ the root has $z\approx z_0$ and $\tan z\approx z$, so $\nu_2H=(\mu_1/\mu_2)z\tan z\approx(\mu_1/\mu_2)z_0^2$:

$$
\frac{1}{\nu_2}\approx\frac{\mu_2}{\mu_1}\,\frac{H}{z_0^2}=\frac{\mu_2}{\mu_1}\,\frac{1}{\omega^2H\,(1/\beta_1^2-1/\beta_2^2)}\;\propto\;\omega^{-2} .
$$

For the model, $\mu_1=\rho_1\beta_1^2=3.63\times10^{10}$ Pa, $\mu_2=6.68\times10^{10}$ Pa, $\mu_2/\mu_1=1.84$. At 100 s, $z_0=0.3665$ and $1/\nu_2\approx1.84\times35\ \text{km}/0.1343=480$ km (solving the dispersion relation exactly gives 478 km, with phase velocity 4.45 km/s, just below $\beta_2$). The wave lives almost entirely in the half-space and barely notices the layer. This is the shallow-well bound state of Section 3.2: a state bound by an amount quadratic in the well strength, with nearly all its probability in the classically forbidden region and a decay length far larger than the well.

**(e)** In the quantum problem the potential is fixed and one asks for the eigenvalues $E$. In the Love-wave problem the "well strength" $z_0$ is proportional to $\omega$, so each frequency is a different quantum well, and the eigenvalue sought is $k_x^2$ (which plays the role of $-E$); the dispersion curve $c(\omega)$ is a one-parameter family of bound-state problems. In addition a Love mode is a wave travelling horizontally with a group velocity $d\omega/dk_x$, whereas the 1D bound state has no second dimension to travel in, and $\lvert\psi\rvert^2$ is a probability density, not an energy density.

---

## Problem 5 ★★ The quarter-wave matching layer

**(a)** With uniform mass use $\Psi=(\psi,\psi')$. Demand a solution with no reflected wave: $\Psi(0)=(1,\,ik_1)^{\mathsf T}$ and $\Psi(d)=t\,(1,\,ik_3)^{\mathsf T}$. Applying (5.1) with $c=\cos k_2d$, $s=\sin k_2d$:

$$
t = c+\frac{ik_1}{k_2}s, \qquad ik_3t=-k_2s+ik_1c .
$$

Substituting the first into the second and separating real and imaginary parts (all $k$ real):

$$
\text{Re:}\quad -\frac{k_1k_3}{k_2}\,s=-k_2\,s, \qquad \text{Im:}\quad k_3\,c=k_1\,c .
$$

Since $k_3\ne k_1$ the second requires $c=0$, so $s=\pm1$, and then the first requires $k_2^2=k_1k_3$. The conditions are

$$
k_2=\sqrt{k_1k_3}, \qquad k_2d=\frac\pi2+n\pi\ \ \Bigl(d=\frac{\lambda_2}{4},\frac{3\lambda_2}{4},\dots\Bigr).
$$

The layer wavenumber is the geometric mean (equivalently the "impedance" $1/k$ is the geometric mean) and the layer is a quarter wavelength thick.

**(b)** Wavenumbers scale as $\sqrt{E-V}$: $k_1\propto\sqrt{0.10}$, $k_3\propto\sqrt{0.30}$, so $k_3/k_1=\sqrt3$. The bare step reflects

$$
R=\left(\frac{k_1-k_3}{k_1+k_3}\right)^2=\left(\frac{1-\sqrt3}{1+\sqrt3}\right)^2=0.0718 .
$$

Matching requires $E-V_2=\sqrt{(E-V_1)(E-V_3)}=\sqrt{0.10\times0.30}\ \text{eV}=0.1732$ eV, so $V_2=-0.0732$ eV: a step down of 73 meV, followed by a further 127 meV. Then $k_2=\sqrt{0.067\times0.1732/0.03810}\ \text{nm}^{-1}=0.552\ \text{nm}^{-1}$ and $d=\pi/2k_2=2.85$ nm. (Numerical check with the solver of script `01`: $\lvert r\rvert<10^{-15}$.)

**(c)** No. Both conditions are satisfied at one energy only: $k_2d=\pi/2$ fixes $E$, and $k_2^2=k_1k_3$ holds at only one $E$ because the three wavenumbers depend differently on energy. Near the design energy $R$ rises quadratically with detuning, so a wave packet whose energy spread is small compared with the spacing $\sim\hbar^2k_2\pi/(m\,d)$ between quarter-wave conditions is transmitted almost perfectly, and a broad one is not. The classical device is the quarter-wave anti-reflection coating on a lens, or equivalently the quarter-wave matching layer on an ultrasonic transducer.

---

## Problem 6 ★★ Structure of transfer and scattering matrices

**(a)** $\det P_j=\cos^2k_jd_j+\sin^2k_jd_j=1$. For $k_j=i\kappa_j$ the entries become $\cosh\kappa_jd_j$, $(m_j/\kappa_j)\sinh\kappa_jd_j$, $+(\kappa_j/m_j)\sinh\kappa_jd_j$, and $\det=\cosh^2-\sinh^2=1$; the matrix is real in both cases. The current is $j=(\hbar/m)\,\mathrm{Im}(\psi^*\psi')=\hbar\,\mathrm{Im}(\Psi_1^*\Psi_2)=(\hbar/2i)\,\Psi^\dagger J\Psi$ with $J=\begin{pmatrix}0&1\\-1&0\end{pmatrix}$. For any real $2\times2$ matrix, $P^{\mathsf T}JP=(\det P)\,J$. Hence $\Psi^\dagger J\Psi$ is the same on both sides of a layer if and only if $\det P=1$.

**(b)** *Step.* A stack of zero thickness has $P=\mathbb 1$, so $\mathcal D=i(q_L+q_R)$ and

$$
t=\frac{2q_L}{q_L+q_R}=\frac{2k_1}{k_1+k_2},\qquad r=\frac{iq_L-iq_R}{i(q_L+q_R)}=\frac{k_1-k_2}{k_1+k_2}
$$

for equal masses: equation (4.2).

*Delta.* From (1.2), $\psi$ is continuous and $\psi'/m$ jumps by $(2g/\hbar^2)\psi$, so $P=\begin{pmatrix}1&0\\2g/\hbar^2&1\end{pmatrix}$. With $q_L=q_R=q=k/m$: $\mathcal D=2iq-2g/\hbar^2=2iq(1+i\beta)$ where $\beta=g/\hbar^2q=mg/\hbar^2k$. Then

$$
t=\frac{2iq}{\mathcal D}=\frac{1}{1+i\beta},\qquad r=\frac{P_{21}+iq-iq}{\mathcal D}=\frac{2g/\hbar^2}{2iq(1+i\beta)}=\frac{-i\beta}{1+i\beta} .
$$

$T=1/(1+\beta^2)$, $R=\beta^2/(1+\beta^2)$, and the same for a well ($g<0$) as for a barrier.

**(c)** *Time reversal.* If $\psi$ solves the real equation so does $\psi^*$. On the left $\psi^*=a_L^*e^{-ikx}+b_L^*e^{ikx}$, i.e. the amplitude vector $(a,b)\to(b^*,a^*)=\sigma_x(a,b)^*$, and likewise on the right. So $M\sigma_xv^*=\sigma_x(Mv)^*$ for all $v$, i.e. $\sigma_xM\sigma_x=M^*$: $M_{22}=M_{11}^*$, $M_{21}=M_{12}^*$. Call $M_{11}=\alpha$, $M_{12}=\beta_M$.

*Current conservation.* $\lvert a_R\rvert^2-\lvert b_R\rvert^2=\lvert a_L\rvert^2-\lvert b_L\rvert^2$ for all inputs means $M^\dagger\sigma_zM=\sigma_z$; the (1,1) element gives $\lvert\alpha\rvert^2-\lvert\beta_M\rvert^2=1$, which is also $\det M=1$.

*Amplitudes.* Incidence from the left: $(a_L,b_L)=(1,r)$, $(a_R,b_R)=(t,0)$. The second row gives $0=\beta_M^*+\alpha^*r$, so $r=-\beta_M^*/\alpha^*$; the first gives $t=\alpha+\beta_Mr=(\lvert\alpha\rvert^2-\lvert\beta_M\rvert^2)/\alpha^*=1/\alpha^*$. Incidence from the right: $(a_L,b_L)=(0,t')$, $(a_R,b_R)=(r',1)$; the second row gives $1=\alpha^*t'$, so $t'=1/\alpha^*=t$, and the first gives $r'=\beta_Mt'=\beta_M/\alpha^*$.

*Checks.* $\lvert r\rvert^2+\lvert t\rvert^2=(\lvert\beta_M\rvert^2+1)/\lvert\alpha\rvert^2=1$, and the same for the primed pair. Orthogonality of the columns of $S$: $r^*t'+t^*r'=(-\beta_M/\alpha)(1/\alpha^*)+(1/\alpha)(\beta_M/\alpha^*)=0$. So $S^\dagger S=\mathbb 1$, and $S^{\mathsf T}=S$ because $t=t'$. Finally $-r^*t/t^*=(\beta_M/\alpha)(1/\alpha^*)(\alpha)=\beta_M/\alpha^*=r'$.

**(d)** *Delta well.* $P_{11}=P_{22}=1$, $P_{12}=0$, $P_{21}=2g/\hbar^2$, equal masses and $\kappa_L=\kappa_R=\kappa$: (5.4) gives $2\kappa/m+2g/\hbar^2=0$, i.e. $\kappa=-mg/\hbar^2=m\lvert g\rvert/\hbar^2$ for $g<0$, which is (3.4). For $g>0$ there is no positive root and no bound state.

*Finite well.* One layer of width $a$ with $V=0$ between barriers $V_0$, uniform mass: $P_{11}=P_{22}=\cos ka$, $P_{12}=(m/k)\sin ka$, $P_{21}=-(k/m)\sin ka$. Equation (5.4) becomes

$$
\frac{2\kappa}{m}\cos ka+\frac{\kappa^2}{mk}\sin ka-\frac km\sin ka=0\quad\Longrightarrow\quad 2\cot ka=\frac k\kappa-\frac\kappa k .
$$

With $\theta=ka/2$ and $2\cot2\theta=\cot\theta-\tan\theta$, this is $\cot\theta-\tan\theta=k/\kappa-\kappa/k$, a quadratic in $\tan\theta$ with roots $\tan\theta=\kappa/k$ and $\tan\theta=-k/\kappa$: the even and odd conditions of (3.2).

---

## Problem 7 ★★ Resonant tunnelling through two delta barriers

**(a)** For one barrier, $r=-i\beta/(1+i\beta)$ with $\beta=mg/\hbar^2k=\Omega/kd>0$, and by symmetry $r'=r$. Its phase is $\arg r=-\pi/2-\arctan\beta$. The round-trip phase in (6.1) is

$$
\phi=2kd+2\arg r=2kd-\pi-2\arctan\beta .
$$

Resonance, $\phi=2\pi n$, means $kd=(n+\tfrac12)\pi+\arctan\beta$, so $\tan kd=\tan(\tfrac\pi2+\arctan\beta)=-1/\beta=-kd/\Omega$. As $\Omega\to\infty$ the right side tends to $0^-$, so $kd\to n\pi$ from below: writing $kd=n\pi-\epsilon$, $-\epsilon\approx-n\pi/\Omega$, i.e. $kd\approx n\pi(1-1/\Omega)$. The hard-wall levels are approached from below because the wavefunction leaks a little through each barrier, which makes the well effectively wider.

**(b)** With $x=kd$ and $\Omega=10$, the root of $\tan x=-x/10$ in $(\pi/2,\pi)$ is $x=2.8628$:

$$
\frac{E_r}{\varepsilon_0}=x^2=8.195 \quad(\text{hard wall: }\pi^2=9.870),\qquad \beta=\frac{\Omega}{x}=3.493,\qquad T_1=\frac{1}{1+\beta^2}=0.0757 .
$$

For the width, $\phi(x)=2x-\pi-2\arctan(\Omega/x)$ gives

$$
\frac{d\phi}{dx}=2+\frac{2\Omega}{x^2+\Omega^2}=2.185,\qquad \frac{dE}{dx}=2x\,\varepsilon_0,\qquad \frac{d\phi}{dE}=\frac{2.185}{2(2.8628)\,\varepsilon_0}=\frac{0.3816}{\varepsilon_0} .
$$

By (6.3), $\Gamma=(T_1+T_2)/(d\phi/dE)=0.1515/0.3816\ \varepsilon_0=0.397\,\varepsilon_0$. A direct numerical evaluation of (6.1) gives a full width at half maximum of $0.413\,\varepsilon_0$. The 4 % difference is the error of the small-$T_1$ expansion behind (6.3); using the exact half-maximum condition of (6.1), $\Gamma=4\arcsin\bigl(T_1/2\sqrt{R_1}\bigr)/(d\phi/dE)$, gives $0.413\,\varepsilon_0$.

**(c)** $\varepsilon_0=(0.5687\ \text{eV nm}^2)/(10\ \text{nm})^2=5.687$ meV. $g=\Omega\hbar^2/m^*d=2\Omega\varepsilon_0d=1.137$ eV nm, the area of a 1.1 eV barrier 1.03 nm thick (an AlAs layer four monolayers thick is of this order). Then

$$
E_r=8.195\times5.687\ \text{meV}=46.6\ \text{meV},\qquad \Gamma=0.397\times5.687\ \text{meV}=2.26\ \text{meV}\ (2.35\ \text{meV numerically}),
$$

$$
\tau=\frac{\hbar}{\Gamma}=\frac{0.6582\ \text{meV ps}}{2.26\ \text{meV}}=0.29\ \text{ps}.
$$

**(d)** A delta barrier becomes more transparent with energy ($T_1=1/(1+\Omega^2/x^2)$), and the particle also strikes the barriers more often. Both raise $\Gamma=\hbar\nu_a(T_1+T_2)$. Check: the second root is $x=5.761$ ($E=33.2\,\varepsilon_0=189$ meV), where $T_1=0.249$, three times larger, and $\nu_a\propto x$ is twice as large. Formula (6.3) gives $\Gamma\approx15$ meV, about seven times the first width (only a rough value, since $T_1$ is no longer small).

---

## Problem 8 ★★ The Geiger–Nuttall law for polonium

**(a)** The data in the fitting variables:

| Isotope | $Q^{-1/2}$ (MeV$^{-1/2}$) | $\log_{10}(T_{1/2}/\text{s})$ |
|---|---|---|
| $^{212}$Po | 0.33419 | $-6.531$ |
| $^{214}$Po | 0.35730 | $-3.786$ |
| $^{216}$Po | 0.38053 | $-0.842$ |
| $^{218}$Po | 0.40439 | $+2.269$ |

Least squares gives $A=125.5\ \text{MeV}^{1/2}$, $B=-48.55$. The residuals are $+0.07,-0.08,-0.05,+0.06$ decades: the line reproduces nine decades of half-life to within 20 %.

**(b)** $2\pi\alpha Z_d\sqrt{2\mu c^2}/\ln10=2\pi(82)\sqrt{2\times3656}/(137.036\times2.3026)=139.6\ \text{MeV}^{1/2}$. The fitted slope is 10 % smaller. Exact agreement is not expected because (W3.2) keeps only the first two terms of the expansion of (W3.1) in $x=R/b$. The next term, $+(2b/3\hbar)\sqrt{2\mu Q}\,x^{3/2}\propto Q$, grows with $Q$ and so reduces the slope against $Q^{-1/2}$; here $x=R/b$ runs from 0.23 ($^{218}$Po) to 0.34 ($^{212}$Po), which is not small. The attempt frequency $\nu_a\propto\sqrt Q$ adds a further weak dependence.

**(c)** $Q^{-1/2}=0.43005$, so $\log_{10}T_{1/2}=125.5\times0.43005-48.55=5.43$: $T_{1/2}=2.7\times10^5$ s $=3.1$ days. The measured value is 138.4 days, 45 times longer.

**(d)** The four fitted isotopes have $N=128$ to $134$: each has neutrons outside the closed shell at $N=126$, and those are the neutrons that go into the alpha particle. $^{210}$Po has exactly $N=126$; forming an alpha particle requires breaking the closed neutron shell, so the probability that an alpha cluster is present at the nuclear surface is much smaller. The barrier exponent $2G$ depends only on $Q$, $Z_d$ and $R$, none of which is anomalous, so the deficit must be in the prefactor: the model's assumption that a pre-formed alpha particle strikes the barrier $\nu_a$ times per second. The "attempt frequency" is really $\nu_a$ times a pre-formation probability, which is roughly constant along a series of similar nuclei (hence the straight lines) and drops at a shell closure. The Geiger–Nuttall line measures barrier physics; departures from it measure nuclear structure. Script `04` shows the same thing: with one global radius parameter, $^{210}$Po is the single large outlier.

---

## Problem 9 ★★ Band edges and effective mass of the Dirac comb

**(a)** *Top of band 1.* $F(\pi)=\cos\pi+P\sin\pi/\pi=-1$ for every $P$. The state is $\psi=\sin(\pi x/a)$, which vanishes at every delta function and therefore does not feel the comb at all; its energy is the free value $\pi^2\hbar^2/2ma^2$.

*Other root of $F=-1$.* Using $1+\cos x=2\cos^2(x/2)$ and $\sin x=2\sin(x/2)\cos(x/2)$,

$$
F+1=2\cos\frac x2\left[\cos\frac x2+\frac Px\sin\frac x2\right]=0 ,
$$

so either $x=\pi$ or $\tan(x/2)=-x/P$. For $P>0$ the latter needs $\tan(x/2)<0$, i.e. $x\in(\pi,2\pi)$: this is $x_1$, the bottom of band 2. Between $\pi$ and $x_1$, $F<-1$ (since $F'(\pi)=-P/\pi<0$): the gap.

*Bottom of band 1.* $F-1=-2\sin^2(x/2)+(2P/x)\sin(x/2)\cos(x/2)=2\sin(x/2)\bigl[(P/x)\cos(x/2)-\sin(x/2)\bigr]$, which vanishes for $x\in(0,\pi)$ only when $\tan(x/2)=P/x$. For $x<x_0$, $F>1$ (indeed $F(0)=1+P$): no states below $x_0$.

**(b)** Put $x_1=\pi+\delta$: $\tan(\pi/2+\delta/2)=-\cot(\delta/2)\approx-2/\delta$ must equal $-(\pi+\delta)/P\approx-\pi/P$, so $\delta\approx2P/\pi$. The gap is $x_1^2-\pi^2\approx2\pi\delta=4P$ in units of $\hbar^2/2ma^2$:

$$
E_{\rm gap}\approx4P\,\frac{\hbar^2}{2ma^2}=\frac{2\hbar^2}{ma^2}\cdot\frac{mga}{\hbar^2}=\frac{2g}{a} .
$$

The Fourier coefficients of $V(x)=g\sum_n\delta(x-na)$ are $V_n=a^{-1}\int_{\rm cell}g\,\delta(x)e^{-2\pi inx/a}dx=g/a$ for every $n$, so $2\lvert V_1\rvert=2g/a$. For the band bottom, $\tan(x/2)\approx x/2=P/x$ gives $x_0^2\approx2P$, so $E_0\approx2P\hbar^2/2ma^2=g/a$, which is the $n=0$ Fourier coefficient, the spatial average of the potential: the first-order perturbation shift of the $k=0$ state.

**(c)** $E=\hbar^2x^2/2ma^2$ gives $dE/dx=\hbar^2x/ma^2$, so $dF/dE=F'(x)\,ma^2/\hbar^2x$. Inserting in (8.6):

$$
\frac{m^*}{m}=\mp\frac{F'(x)}{x}\qquad(\text{upper sign for }q_0=0,\ \text{lower for }q_0=\pi/a).
$$

With $F'(x)=-\sin x+P\cos x/x-P\sin x/x^2$, $F'(\pi)=-P/\pi$. The top of band 1 is at $q_0=\pi/a$, so $m^*/m=+F'(\pi)/\pi=-P/\pi^2$: negative, as it must be at a maximum, and small in magnitude for a weak comb, where the gap is small and the band bends over sharply.

**(d)** For $P=3$:

- $x_0=1.9765$: band 1 runs from $E=3.906$ to $E=\pi^2=9.870$ (units $\hbar^2/2ma^2$).
- $x_1=4.3493$: band 2 starts at $E=18.916$. The gap is $9.046$ (the weak-comb estimate $4P=12$ is 30 % too large: $P=3$ is not weak).
- Bottom of band 1 ($q_0=0$): $m^*/m=-F'(x_0)/x_0=1.125$.
- Top of band 1: $m^*/m=-3/\pi^2=-0.304$.
- Bottom of band 2 ($q_0=\pi/a$): $m^*/m=+F'(x_1)/x_1=0.193$.

The pattern is general: masses are light on either side of a small gap and heavy in narrow bands. Compare the Kronig–Penney superlattice of script `03` ($1.11$, $-0.30$, $0.19$ in units of the bulk mass), whose barriers have nearly the same area, $P=2.83$.

---

## Problem 10 ★★ Three statements to criticise

**(a)** A stationary scattering state has a single, exactly defined energy $E$ on both sides of the barrier and inside it; nothing is borrowed and nothing is repaid. There is no time operator and $\Delta E\,\Delta t\gtrsim\hbar$ is not a licence for temporary violations of energy conservation ([Module 02](../02-formalism/README.md)). The slogan also fails quantitatively. It suggests a threshold (transmission if the crossing time $a/v$ is shorter than $\hbar/(V_0-E)$) where the true dependence is a smooth exponential $e^{-2\kappa a}$ with $\kappa=\sqrt{2m(V_0-E)}/\hbar$; it cannot produce the prefactor of (4.6), the oscillations above the barrier, or resonances. The correct statement is the wave one: the solution of (1.1) in the forbidden region is a real exponential, the amplitude at the far side is suppressed by $e^{-\kappa a}$, and it joins on to a propagating wave. The particle does not go over the barrier; an energy measurement on a transmitted particle returns $E$.

**(b)** Two errors. First, "imaginary momentum" confuses the local wavenumber with the outcome of a momentum measurement. The momentum operator is Hermitian and every measurement of it returns a real number; the evanescent piece $e^{-\kappa x}$ on a finite interval is a superposition of real plane waves with a spread of order $\hbar\kappa$ (Problem 1(b) is the extreme example). What is negative is the local quantity $E-V(x)$, which is not an observable with a value at a point. Second, the particle can be observed in the barrier: $\lvert\psi\rvert^2\ne0$ there, and Problem 1(e) and the 6 % of Worked example 2 are probabilities of exactly that. An STM operates by coupling to the evanescent tails of surface electrons. The reason there is no paradox is that locating the particle within the barrier to an accuracy $\Delta x\lesssim1/\kappa$ (which is needed to be sure it is *in* the forbidden region rather than just outside) imparts a momentum spread $\Delta p\gtrsim\hbar\kappa$, i.e. a kinetic energy of order $\hbar^2\kappa^2/2m=V_0-E$. After the measurement the particle's energy is uncertain by at least the amount it was "missing". One can never establish both that the particle is inside the barrier and that its kinetic energy is negative.

**(c)** $T=1$ is a property of the steady state at one sharply defined energy, and it is wrong on three counts to say the barriers are absent.

*Bandwidth.* The resonance has width $\Gamma=\hbar\nu_a(T_1+T_2)$. With $T_1=10^{-6}$ and $\nu_a\sim4\times10^{13}\ \text{s}^{-1}$ (Worked example 4), $\Gamma\approx5\times10^{-8}$ eV. An electron wave packet with energy spread $\delta E\gg\Gamma$ is transmitted with probability of order $\Gamma/\delta E$; only the sliver of its spectrum inside the resonance gets through.

*Time.* Even for a packet narrow enough in energy, transmission is delayed by the dwell time: the phase of $t(E)$ sweeps through $\pi$ across the resonance, so the group delay at its centre is $2\hbar/\Gamma=2\tau\approx3\times10^{-8}$ s here. During that time the amplitude in the well builds up to $\sim1/\sqrt{T_1}$ times the incident amplitude; the well holds $\sim1/T_1$ times the probability density of the incident beam. The electron spends a long time between the barriers, which is the opposite of passing straight through.

*Coherence.* The build-up requires the reverberations to stay in phase for a time $\tau$. In a real semiconductor an electron scatters inelastically from phonons within about a picosecond, which destroys the phase memory long before 30 ns. The transmission is then sequential (tunnel in, lose phase, tunnel out): the peak value falls from 1 to roughly $\Gamma/(\Gamma+\Gamma_\varphi)$, with $\Gamma_\varphi=\hbar/\tau_\varphi$ the dephasing width, while the peak broadens to $\Gamma+\Gamma_\varphi$ ([Module 14](../14-open-systems-decoherence/README.md)). Unit transmission through very opaque barriers is therefore not observable in practice; devices use $T_1\sim10^{-2}$, for which $\tau$ is sub-picosecond.

---

## Problem 11 ★★ Are alpha-decay clocks pressure-proof?

**(a)** $1\ \text{MeV fm}^{-3}=1.602\times10^{-13}\ \text{J}/10^{-45}\ \text{m}^3=1.6\times10^{32}$ Pa, so 360 GPa $=2.2\times10^{-21}\ \text{MeV fm}^{-3}$. With a bulk modulus of $4\ \text{MeV fm}^{-3}$, $\delta V/V\sim6\times10^{-22}$ and $\delta R/R\sim2\times10^{-22}$. The nucleus is not compressed in any meaningful sense, and in any case the pressure in a solid is transmitted by the electrons, not applied to the nucleus. The nuclear well, $R$ and $Q$ are untouched.

**(b)** $d\ln T_{1/2}/dQ=-8.5\times\ln10=-19.6\ \text{MeV}^{-1}=-1.96\times10^{-5}\ \text{eV}^{-1}$. A 10 V change in potential acting on charge $2e$ would be $\delta Q=20$ eV:

$$
\left\lvert\frac{\delta\lambda}{\lambda}\right\rvert=\left\lvert\frac{\delta T_{1/2}}{T_{1/2}}\right\rvert\le1.96\times10^{-5}\ \text{eV}^{-1}\times20\ \text{eV}=4\times10^{-4} .
$$

To change the rate by 1 % would need $\delta Q\approx500$ eV.

**(c)** Add a constant electrostatic potential $U$ to the whole region $r<b$, including the interior of the nucleus. The alpha particle's potential energy rises by $2eU$ everywhere in that region, and so does its total energy, since it starts inside the region (the energy of the parent nucleus, charge $Ze$, rises by $ZeU$, and that of daughter plus alpha by $(Z-2)eU+2eU$). The integrand $\sqrt{2\mu(V-E)}$ of (W3.1) is unchanged at every point of the barrier, and so is $G$. All that changes is the kinetic energy with which the alpha particle eventually emerges from the atom, far outside the barrier.

Only the *variation* of the electronic potential between $r=0$ and $r=b=61$ fm can affect the rate. The potential of a charge cloud that is smooth on a scale $\ell$ varies by a fraction $\sim(b/\ell)^2$ of its central value over a distance $b\ll\ell$ (inside a uniform charge density the potential is quadratic in $r$). For the valence electrons $\ell\sim0.5$ Å $=5\times10^4$ fm, so the factor is $(61/5\times10^4)^2\sim10^{-6}$, and the 10 V change contributes a change in the barrier of order $10^{-5}$ eV. The real effect is $\lvert\delta\lambda/\lambda\rvert\sim10^{-9}$ or smaller, not $4\times10^{-4}$.

For the inner electrons the relevant scale is the K-shell radius $a_0/Z=575$ fm, the smallest length in the atom. Because even this is ten times $b$, the whole 20 kV of electronic potential is close to uniform across the barrier and, by the argument above, mostly drops out of the exponent; what remains is a fixed, environment-independent correction (it is why careful alpha-decay systematics use a "screening-corrected" $Q$). Pressure and chemistry do not reach the K shell.

**(d)** An age scales as $1/\lambda$. The generous bound gives $\delta t/t\le4\times10^{-4}$: at most 1.2 Myr in 3 Gyr, already below the $\approx0.1$ % (3 Myr) uncertainty of the decay constant itself. The realistic estimate of (c) is about six orders of magnitude smaller still. And a zircon in the crust is at a few GPa at most, not 360 GPa. The colleague's concern has no quantitative basis: the clock is protected by the six orders of magnitude between nuclear (MeV, fm) and chemical (eV, Å) scales, and additionally by the cancellation in (c).

**(e)** Electron capture is not a tunnelling process whose rate the electrons perturb; the electron is a participant. The rate is proportional to the electron density at the nucleus, $\lvert\psi_e(0)\rvert^2$, summed over occupied s-states. In $^7$Be, with only four electrons, the 2s valence electrons contribute a few per cent of that density, and their wavefunctions are directly modified by chemical bonding and compression. The dependence is linear and first-order, and changes in the $^7$Be decay rate of order 0.1–1 % have been measured between chemical forms and under high pressure. Alpha decay depends on the electrons only through a potential that is almost uniform over the barrier.

---

## Problem 12 ★★★ Bound states as poles, with a mass discontinuity

**(a)** Using the helpers of script `01` (`wavenumber`, `layer_propagator`, the constant `C2`), the secular function (5.4) and a root finder are:

```python
def secular(E, V_layers, d_layers, m_layers, V_left, V_right, m_left, m_right):
    """Left side of README eq. (5.4); real for E below both barriers."""
    P = np.eye(2, dtype=complex)
    for V, d, m in zip(V_layers, d_layers, m_layers):
        P = layer_propagator(E, V, d, m) @ P
    kL = np.sqrt(m_left * (V_left - E) / C2)     # decay constant on the left, 1/nm
    kR = np.sqrt(m_right * (V_right - E) / C2)   # decay constant on the right, 1/nm
    return (kL / m_left * P[1, 1] + kR / m_right * P[0, 0]
            + kL * kR / (m_left * m_right) * P[0, 1] + P[1, 0]).real

def bound_states(*stack, n_scan=6000):
    E_top = min(stack[3], stack[4])              # lower of the two barrier heights, eV
    E = np.linspace(1e-5, E_top - 1e-5, n_scan)
    f = np.array([secular(e, *stack) for e in E])
    return [brentq(secular, E[i], E[i + 1], args=stack, xtol=1e-15)
            for i in np.where(f[:-1] * f[1:] < 0)[0]]
```

For `stack = ([0.0], [8.0], [0.067], 0.23, 0.23, 0.067, 0.067)` this returns 44.300 and 162.943 meV, the values of Worked example 2 and of the finite-difference solver in script `02`. The secular function has no poles (unlike $\tan$-based forms), so a simple sign scan is safe.

**(b)** Barrier mass $m_b=(0.067+0.083\times0.3)\,m_e=0.0919\,m_e$. Matching $\psi$ and $\psi'/m$ at $x=a/2$ for $\cos kx$ or $\sin kx$ inside and $e^{-\kappa x}$ outside gives

$$
\frac{k}{m_w}\tan\frac{ka}{2}=\frac{\kappa}{m_b}\quad(\text{even}),\qquad-\frac{k}{m_w}\cot\frac{ka}{2}=\frac{\kappa}{m_b}\quad(\text{odd}),
$$

with $k=\sqrt{2m_wE}/\hbar$ and $\kappa=\sqrt{2m_b(V_0-E)}/\hbar$. Both this and the secular function give

| | $E_1$ (meV) | $E_2$ (meV) | $E_2-E_1$ (meV) | $\lambda$ ($\mu$m) |
|---|---|---|---|---|
| uniform mass $0.067\,m_e$ | 44.30 | 162.94 | 118.64 | 10.45 |
| barrier mass $0.0919\,m_e$ | 40.86 | 156.66 | 115.80 | 10.71 |

The absorption line moves by $+0.26\ \mu$m (2.5 %), comparable to the spacing of the two Landsat thermal bands: the mass discontinuity matters at the level of device design.

**(c)** Stack: 8 nm well, 2 nm barrier, 8 nm well.

| | levels (meV) | ground splitting (meV) | period $h/\Delta E$ (ps) |
|---|---|---|---|
| uniform mass | 36.83, 50.69, 146.36, 190.21 | 13.86 | 0.298 |
| with $m_b=0.0919\,m_e$ | 35.03, 46.23, 142.79, 179.78 | 11.20 | 0.369 |

Each single-well level has become an even–odd doublet, the upper doublet split more widely because it lies closer to the top of the barrier. An electron placed in one well oscillates to the other and back in 0.3–0.4 ps. (A 2 nm barrier is thin: the splitting is a third of the single-well ground energy, and the two-level picture of Section 7 is only a fair approximation.)

**(d)** In the even condition the right side is $(m_w/m_b)\kappa=\sqrt{m_w/m_b}\,\sqrt{2m_w(V_0-E)}/\hbar$: the well behaves like a uniform-mass well in which the barrier height seen from the level, $V_0-E$, is reduced by the factor $m_w/m_b=0.73$. Physically, the heavier mass makes the kinetic energy of the evanescent tails cheaper, so the boundary condition at the well edge is "softer", the interior wavelength can be longer, and the levels fall. For the coupled wells the same heavier mass increases $\kappa$ in the barrier and so reduces the tunnelling splitting, as the table shows.

---

## Problem 13 ★★★ Disorder, localisation and stratigraphic filtering

**(a)** A sketch of the calculation, reusing the layer propagator and the transmission formula of script `03`:

```python
rng = np.random.default_rng(0)

def sample_T(E, N, sigma, n_real):
    """Transmission of n_real random stacks of N periods (GaAs leads); E in eV."""
    out = []
    for _ in range(n_real):
        u = rng.uniform(-1, 1, size=2 * N)
        P = np.eye(2, dtype=complex)
        for j in range(N):
            P = layer(E, 0.0, w * (1 + sigma * u[2 * j])) @ P       # well
            P = layer(E, V0, b * (1 + sigma * u[2 * j + 1])) @ P    # barrier
        P = layer(E, 0.0, w) @ P                                    # final GaAs spacer
        k = np.sqrt(E / C)
        t = 2j * k / (1j * k * (P[0, 0] + P[1, 1]) - P[1, 0] + k**2 * P[0, 1])
        out.append(abs(t) ** 2)
    return np.array(out)
```

Here `layer(E, V, d)` is the $2\times2$ propagator (5.1) for uniform mass. Results at $E=85$ meV from one run with the seed above, calling `sample_T(0.085, N, sigma, 200)` in the order of the table (the standard error of each mean is 0.03–0.4):

| $\sigma$ | $\langle\ln T_N\rangle$ at $N=25,\ 50,\ 100,\ 200$ | slope per period | $\xi/a$ |
|---|---|---|---|
| 0 | $-0.96,\ -0.01,\ -0.04,\ -0.15$ | none | $\infty$ |
| 0.05 | $-0.95,\ -0.77,\ -1.02,\ -1.78$ | $\approx-0.005$ | $\approx370$ |
| 0.1 | $-1.19,\ -1.76,\ -3.04,\ -5.02$ | $-0.022$ | 91 |
| 0.2 | $-2.80,\ -5.75,\ -10.33,\ -19.43$ | $-0.094$ | 21 |

With another seed or call order the numbers move within the statistical scatter, about 10 % in $\xi$ for $\sigma\ge0.1$. For the perfect lattice $T_N$ just oscillates with $N$ between the envelope values allowed by (8.7) and never decays. With any disorder $\langle\ln T_N\rangle$ falls linearly: the transmission decays *exponentially* with the length of the stack, at an energy where the perfect lattice has a pass band. For $\sigma=0.05$ the localisation length exceeds the longest stack, so the linear regime is only just reached and $\xi$ is poorly determined by these four points; stacks of $N=200$, 400 and 800 (100 realisations each) give $\xi/a$ between 300 and 370 depending on the seed, and a larger run ($N=400$, 800, 1600; 300 realisations each) gives $\xi/a\approx335$.

**(b)** $\xi\propto\sigma^{-2}$: halving the disorder quadruples $\xi$ (21, 91, about 335; ratios 4.3 and 3.7, equal to 4 within the 10 % statistical scatter). Each imperfect period differs from the perfect one by a perturbation of order $\sigma$, which scatters a Bloch wave backwards with an amplitude of order $\sigma$ and random sign. Backscattered *intensity* per period is therefore of order $\sigma^2$, and intensities from different periods add because their phases are random. The mean free path for backscattering, and with it the localisation length (in 1D they are the same up to a factor of order one), is $a/\sigma^2$ times a number that depends on energy.

**(c)** At $\sigma=0.1$ (200 realisations, $N=50$, 100, 200; values move by about 10 % with the seed): $\xi/a\approx45$ at 60 meV, 80–90 at 85 meV, 35 at 110 meV, and 150–170 at 300 meV. Within the lowest miniband (52–122 meV) the localisation length is longest near mid-band and shorter towards both edges, where the Bloch wave is close to a Bragg condition, its group velocity falls towards zero, and a small change in the phase accumulated per period is enough to reflect it. At 300 meV the electron is above the barriers, in the wide second band, where it is weakly scattered by each layer and the same geometric disorder is less effective.

**(d)** $T$ has an extremely broad, skewed distribution. At $N=200$, $\sigma=0.1$ (2000 realisations): $\langle\ln T\rangle=-5.3$, so the typical transmission is $e^{-5.3}=5\times10^{-3}$ (the median is $6\times10^{-3}$); but $\langle T\rangle=0.06$, twelve times larger, because 15 % of the realisations have $T>0.1$ and a few have $T\approx1$. Those are stacks that happen to contain a resonance at this energy, exactly as in Section 6. The arithmetic mean is dominated by these rare samples and does not describe a typical one. $\ln T$, by contrast, is a sum of many weakly correlated contributions (one per period), so it is approximately normally distributed with mean and variance both proportional to $N$ (here the standard deviation is 2.8), and its mean is self-averaging: a single long sample has $\ln T/N$ close to the ensemble value. This is why the localisation length is defined through $\langle\ln T\rangle$.

**(e)** Replace the electron by a plane seismic wave at normal incidence and the superlattice by a finely layered sedimentary sequence with random impedance fluctuations. The same propagator product gives the transmission response. Its exponential decay with thickness, at a rate proportional to the power spectrum of the reflectivity at twice the wavenumber, is stratigraphic filtering: the apparent attenuation of a transmitted pulse by multiple scattering, with no intrinsic absorption (O'Doherty and Anstey 1971). The localisation length is the distance over which the coherent transmitted amplitude falls by $e$, i.e. $\xi\leftrightarrow2Qc/\omega$ in terms of an apparent quality factor $Q$ at frequency $\omega$ and velocity $c$. The $\sigma^{-2}$ law is the statement that apparent attenuation is proportional to the variance of the reflection coefficients. In quantum mechanics this is Anderson localisation: in one dimension every eigenstate of a disordered potential is exponentially localised, however weak the disorder ([Module 25](../25-many-body/README.md)). One difference in emphasis: the seismologist usually records a broadband pulse, which averages over energy and so sees the self-averaged decay directly, whereas a monochromatic electron sees the wildly fluctuating $T$ of part (d).
