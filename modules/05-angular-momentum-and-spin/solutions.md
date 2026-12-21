# Module 05 solutions: Angular momentum and spin

Equation numbers refer to the [module notes](README.md); problem statements and constants are in [problems.md](problems.md). Numerical answers were computed with the CODATA 2022 constants in `scipy.constants`.

---

## Problem 1 ★ Uncertainty in the state $\lvert j,m\rangle$

**(a)** $\hat J_x=(\hat J_++\hat J_-)/2$, and by (2.6) $\hat J_\pm\lvert j,m\rangle\propto\lvert j,m\pm1\rangle$, which is orthogonal to $\lvert j,m\rangle$. So $\langle\hat J_x\rangle=\langle\hat J_y\rangle=0$.

For the squares, use $\hat J_x^2+\hat J_y^2=\hat{\mathbf J}^2-\hat J_z^2$, whose expectation value by (2.4) is $\hbar^2[j(j+1)-m^2]$. The two terms are equal: $\hat J_x^2-\hat J_y^2=\tfrac12(\hat J_+^2+\hat J_-^2)$ changes $m$ by $\pm2$ and has zero expectation value. Therefore

$$
\langle\hat J_x^2\rangle=\langle\hat J_y^2\rangle=\frac{\hbar^2}{2}\bigl[j(j+1)-m^2\bigr],\qquad
\Delta J_x=\Delta J_y=\hbar\sqrt{\frac{j(j+1)-m^2}{2}} .
$$

**(b)** $[\hat J_x,\hat J_y]=i\hbar\hat J_z$, so the bound is $\tfrac12\hbar\lvert\langle\hat J_z\rangle\rvert=\tfrac12\hbar^2\lvert m\rvert$. The product is $\Delta J_x\Delta J_y=\tfrac12\hbar^2[j(j+1)-m^2]$. The inequality $j(j+1)-m^2\ge\lvert m\rvert$ is $j(j+1)\ge\lvert m\rvert(\lvert m\rvert+1)$, true because $\lvert m\rvert\le j$, with equality only for $\lvert m\rvert=j$. The stretched states $\lvert j,\pm j\rangle$ are minimum-uncertainty states for the transverse components (they are the spin coherent states; compare the oscillator ground state in Module 04).

**(c)** $\cos\vartheta=m/\sqrt{j(j+1)}$. For $j=m=2$: $\cos\vartheta=2/\sqrt6$, $\vartheta=35.26^\circ$. For $j=m=1000$: $\vartheta=1.81^\circ$. For large $j$, $\vartheta\approx1/\sqrt j$ radians: the angular spread of the direction of $\mathbf J$ shrinks as $j^{-1/2}$ and the classical picture of a vector with a definite direction is recovered. The transverse fluctuation $\hbar\sqrt j$ grows in absolute terms but shrinks relative to the length $\hbar j$.

---

## Problem 2 ★ A spin-½ pointing in a general direction

**(a)** From (4.4) with $\theta=60^\circ$, $\phi=90^\circ$:

$$
\lvert\hat{\mathbf n},+\rangle=\cos30^\circ\,\lvert\uparrow\rangle+e^{i\pi/2}\sin30^\circ\,\lvert\downarrow\rangle=\begin{pmatrix}\sqrt3/2\\ i/2\end{pmatrix}.
$$

**(b)** The spin direction is $\langle\boldsymbol\sigma\rangle=\hat{\mathbf n}=(\sin\theta\cos\phi,\sin\theta\sin\phi,\cos\theta)=(0,\sqrt3/2,1/2)$. For any axis $\hat{\mathbf a}$ the probability of $+\hbar/2$ is $\tfrac12(1+\langle\boldsymbol\sigma\cdot\hat{\mathbf a}\rangle)=\tfrac12(1+\hat{\mathbf n}\cdot\hat{\mathbf a})$, because $\tfrac12(1+\boldsymbol\sigma\cdot\hat{\mathbf a})$ is the projector onto spin up along $\hat{\mathbf a}$.

- $\hat S_z$: $\tfrac12(1+\tfrac12)=\tfrac34=0.750$. Direct check: $\lvert\sqrt3/2\rvert^2=3/4$.
- $\hat S_x$: $\tfrac12(1+0)=\tfrac12$. Direct check: $\lvert\langle x,+\vert\psi\rangle\rvert^2=\lvert(\sqrt3/2+i/2)/\sqrt2\rvert^2=\tfrac12$.
- $\hat S_y$: $\tfrac12(1+\sqrt3/2)=0.933$. Direct check with $\lvert y,+\rangle=(1,i)^T/\sqrt2$: $\langle y,+\vert\psi\rangle=(\sqrt3/2+(-i)(i/2))/\sqrt2=(\sqrt3+1)/(2\sqrt2)$, squared $(4+2\sqrt3)/8=0.933$.

**(c)** After the measurement the state is $\lvert\uparrow\rangle$. The probability of spin up along $\hat{\mathbf n}$ is $\lvert\langle\hat{\mathbf n},+\vert\uparrow\rangle\rvert^2=\cos^2(\theta/2)=\tfrac34$. It is not 1 because the measurement of $\hat S_z$ changed the state; $\hat S_z$ and $\hat{\mathbf S}\cdot\hat{\mathbf n}$ do not commute, so the earlier preparation along $\hat{\mathbf n}$ is not preserved. The angle between the two directions is 60°, and the probability is $\cos^2$ of *half* that angle.

---

## Problem 3 ★★ The Stern–Gerlach experiment with its original dimensions

**(a)** Silver has the configuration $[\text{Kr}]\,4d^{10}5s^1$. Closed shells have zero total orbital and zero total spin angular momentum. The single valence electron is in an $s$ state, $\ell=0$, so the atom has $J=S=\tfrac12$ and its magnetic moment is that of one electron spin, $g_e\mu_B/2\approx\mu_B$. Nuclear moments are of order $\mu_N=\mu_B/1836$, so the force on the nuclear moment is three orders of magnitude smaller. The nuclear spin ($I=\tfrac12$ for both ${}^{107}$Ag and ${}^{109}$Ag) could matter only through the hyperfine coupling, about 2 GHz; in the magnet's field of a few tenths of a tesla or more the electron Zeeman energy (28 GHz/T) exceeds it, so the electron spin is largely decoupled from the nuclear spin and each atom has $\mu_z\approx\pm\mu_B$. Two beams ($2J+1=2$) result.

**(b)** Gradient $\partial B_z/\partial z=10\ \text{T/cm}=1000\ \text{T/m}$. By (5.3), with $\lvert\gamma\hbar m_s\rvert=\mu_B$:

- force $F=\mu_B\,\partial B_z/\partial z=9.27\times10^{-24}\times10^{3}=9.27\times10^{-21}$ N;
- mass $M=107.87\times1.6605\times10^{-27}=1.791\times10^{-25}$ kg, acceleration $a=F/M=5.18\times10^{4}\ \text{m s}^{-2}$;
- speed $v=\sqrt{3k_BT/M}=548\ \text{m s}^{-1}$, time in the magnet $t=0.035/548=6.38\times10^{-5}$ s;
- deflection of each beam $\tfrac12at^2=0.105$ mm, so the two beams are separated by **0.21 mm**.

Gerlach and Stern observed a separation of about 0.2 mm. The deflection angle is $at/v=6$ mrad.

**(c)** The deflection scales as $1/v^2$. Slower atoms are deflected more, so each of the two lines is smeared outward into a band with a spread of order the deflection itself; the centre stays depleted because no atoms have zero moment component. (In the original experiment the beam was a ribbon and the gradient was strongest near the knife-edge pole, giving the lip-shaped pattern.) A classical moment with random orientation has $\mu_z=\mu\cos\vartheta$ uniformly distributed between $-\mu$ and $+\mu$, and would give a single continuous band with its maximum at the undeflected position. The observed gap at the centre is the evidence for quantisation of the component along the field.

---

## Problem 4 ★ Proton precession across the Earth's field

**(a)** $f=(\gamma_p'/2\pi)B=42.5764\times10^{6}\ \text{Hz/T}\times B$:

| $B$ | $f$ |
|---|---|
| 22 µT | 936.7 Hz |
| 50 µT | 2128.8 Hz |
| 67 µT | 2852.6 Hz |

**(b)** At 50 µT one period is $1/f=0.4697$ ms, so 2048 cycles take 0.962 s. A change of 1 nT is a fractional change $1/50\,000=2\times10^{-5}$ in the frequency and therefore in the elapsed time: $0.962\ \text{s}\times2\times10^{-5}=19\ \mu$s. For 0.1 nT the timing must be good to 1.9 µs. A quartz clock of a few megahertz does this easily; the limit in practice is the noise on the zero crossings, not the clock.

**(c)** $\Delta f=0.0425764\ \text{Hz/nT}\times30\ \text{nT}=1.28$ Hz.

**(d)** The field differs by $500\ \text{nT/m}\times0.1\ \text{m}=50$ nT across the bottle, a spread of Larmor frequencies of $50\times0.0426=2.1$ Hz. Spins on opposite sides of the bottle are out of phase by a full cycle after $1/(2.1\ \text{Hz})\approx0.47$ s, and the net signal has collapsed by then (for a uniform spread of full width $W$ the envelope is $\lvert\sin\pi Wt/\pi Wt\rvert$, with its first zero at $t=1/W$). The count of 2048 cycles needs 0.96 s of usable signal, so the reading fails or becomes noisy: the instrument reports a gradient-induced loss of signal. This is the practical gradient tolerance of proton magnetometers, and the reason optically pumped sensors with small cells are preferred near strong sources.

---

## Problem 5 ★★ The geomagnetic dipole in three conventions

**(a)** With $\hat{\mathbf r}=(\sin\theta\cos\phi,\sin\theta\sin\phi,\cos\theta)$,

$$
\mathbf g\cdot\hat{\mathbf r}=g_1^1\sin\theta\cos\phi+h_1^1\sin\theta\sin\phi+g_1^0\cos\theta,
$$

which is the bracket in $V_1$. The scalar potential of a point dipole (with $\mathbf B=-\nabla V$) is $V=\mu_0\,\mathbf m\cdot\hat{\mathbf r}/4\pi r^2$. Equating to $a^3\mathbf g\cdot\hat{\mathbf r}/r^2$ gives $\mathbf m=(4\pi a^3/\mu_0)\mathbf g$.

Numbers: $\lvert\mathbf g\rvert=\sqrt{29350.0^2+1410.3^2+4545.5^2}=29\,733$ nT (the equatorial surface field of the dipole), and

$$
\lvert\mathbf m\rvert=\frac{4\pi\,(6.3712\times10^{6})^3\times2.9733\times10^{-5}}{1.2566\times10^{-6}}=7.69\times10^{22}\ \text{A m}^2 .
$$

$\mathbf m$ is parallel to $\mathbf g$, whose $z$ component is large and negative: the dipole moment points towards the geographic south. The geomagnetic north pole is in the direction $\hat{\mathbf n}=-\mathbf g/\lvert\mathbf g\rvert$:

- colatitude $\theta_0=\arccos(-g_1^0/\lvert\mathbf g\rvert)=\arccos(0.98711)=9.21^\circ$, latitude **80.79° N**;
- longitude $\phi_0=\operatorname{atan2}(-h_1^1,-g_1^1)=\operatorname{atan2}(-4545.5,\,1410.3)=-72.76^\circ$, that is **72.76° W**.

**(b)** Schmidt semi-normalised functions are $\bar P_{\ell m}/\sqrt{2\ell+1}$ (table in Section 3.4); for $\ell=1$, $\bar P_{10}=\sqrt3\cos\theta$ and $\bar P_{11}=\sqrt3\sin\theta$ by (3.10). So the fully normalised coefficients of $\mathbf g\cdot\hat{\mathbf r}$ are $\bar C_{10}=g_1^0/\sqrt3$, $\bar C_{11}=g_1^1/\sqrt3$, $\bar S_{11}=h_1^1/\sqrt3$, and (3.12) gives

$$
c_{10}=\sqrt{\frac{4\pi}{3}}\,g_1^0,\qquad
c_{11}=-\sqrt{\frac{2\pi}{3}}\,(g_1^1-ih_1^1),\qquad
c_{1,-1}=\sqrt{\frac{2\pi}{3}}\,(g_1^1+ih_1^1).
$$

Numerically $c_{10}=-60\,069$ nT, $c_{11}=(2041.0+6578.3\,i)$ nT, $c_{1,-1}=(-2041.0+6578.3\,i)$ nT. Check: $c_{1,-1}=-c_{11}^*$ as required for a real field, and $\sum_m\lvert c_{1m}\rvert^2=(4\pi/3)\lvert\mathbf g\rvert^2$, that is $\sqrt{\sum\lvert c\rvert^2}=60\,854$ nT $=\sqrt{4\pi/3}\times29\,733$ nT.

**(c)** $\mathbf g\cdot\hat{\mathbf r}=-\lvert\mathbf g\rvert\,\hat{\mathbf n}\cdot\hat{\mathbf r}=-\lvert\mathbf g\rvert P_1(\cos\psi)$ with $\psi$ the angle from the geomagnetic pole. The addition theorem (7.9) for $\ell=1$ gives $P_1(\cos\psi)=\tfrac{4\pi}{3}\sum_mY_1^m(\hat{\mathbf r})Y_1^{m*}(\hat{\mathbf n})$, hence

$$
c_{1m}=-\frac{4\pi}{3}\,\lvert\mathbf g\rvert\,Y_1^{m*}(\theta_0,\phi_0).
$$

Check for $m=0$: $Y_1^0=\sqrt{3/4\pi}\cos\theta_0$, so $c_{10}=-\sqrt{4\pi/3}\,\lvert\mathbf g\rvert\cos\theta_0=-\sqrt{4\pi/3}\times29\,733\times0.98711=-60\,069$ nT, as in (b). For $m=1$: $Y_1^{1*}=-\sqrt{3/8\pi}\sin\theta_0e^{-i\phi_0}$, so $c_{11}=\sqrt{2\pi/3}\,\lvert\mathbf g\rvert\sin\theta_0\,e^{-i\phi_0}=1.4472\times29\,733\times0.16007\times e^{+i72.76^\circ}=(2041+6578\,i)$ nT.

Interpretation: with the spherical components (8.3), $g_{\pm1}=\mp(g_x\pm ig_y)/\sqrt2$, $g_0=g_z$, the result of (b) is $c_{1m}=\sqrt{4\pi/3}\;g_m^*$. A degree-1 field *is* a vector, a spin-1 object, and its three complex coefficients are the spherical components of that vector. Rotating the field with $D^1$ (7.7) is the same as rotating $\mathbf g$ with the $3\times3$ matrix $R$, as checked in `03_wigner_d_rotation.py`.

---

## Problem 6 ★★ Coupling $\ell=1$ to spin-½, and the sodium D lines

**(a)** Apply $\hat J_-$ to the left side with (2.6), $j=m=\tfrac32$: $\hat J_-\lvert\tfrac32,\tfrac32\rangle=\hbar\sqrt{\tfrac{15}{4}-\tfrac34}\,\lvert\tfrac32,\tfrac12\rangle=\hbar\sqrt3\,\lvert\tfrac32,\tfrac12\rangle$. Apply $\hat L_-+\hat S_-$ to the right side: $\hat L_-\lvert1,1\rangle=\hbar\sqrt2\lvert1,0\rangle$ and $\hat S_-\lvert\uparrow\rangle=\hbar\lvert\downarrow\rangle$. Hence

$$
\lvert\tfrac32,\tfrac12\rangle=\sqrt{\tfrac23}\,\lvert1,0\rangle\lvert\uparrow\rangle+\sqrt{\tfrac13}\,\lvert1,1\rangle\lvert\downarrow\rangle .
$$

The state $\lvert\tfrac12,\tfrac12\rangle$ lies in the same two-dimensional $M=\tfrac12$ subspace and is orthogonal to this. The Condon–Shortley rule makes the coefficient of the product state with $m_1=j_1$ (here $\lvert1,1\rangle\lvert\downarrow\rangle$) positive:

$$
\lvert\tfrac12,\tfrac12\rangle=-\sqrt{\tfrac13}\,\lvert1,0\rangle\lvert\uparrow\rangle+\sqrt{\tfrac23}\,\lvert1,1\rangle\lvert\downarrow\rangle .
$$

Check with (6.6), $\ell=1$, $M=\tfrac12$. Upper sign: coefficients $+\sqrt{(1+\tfrac12+\tfrac12)/3}=\sqrt{2/3}$ and $\sqrt{(1-\tfrac12+\tfrac12)/3}=\sqrt{1/3}$. Lower sign: $-\sqrt{(1-\tfrac12+\tfrac12)/3}=-\sqrt{1/3}$ and $\sqrt{(1+\tfrac12+\tfrac12)/3}=\sqrt{2/3}$. Both agree.

**(b)** $P(\uparrow)=\tfrac13$, $P(\downarrow)=\tfrac23$, so $\langle\hat S_z\rangle=\tfrac\hbar2(\tfrac13-\tfrac23)=-\hbar/6$. The total projection is $+\hbar/2$, but the spin is more likely down than up; the orbital part carries $\langle\hat L_z\rangle=+2\hbar/3$. This is the projection theorem (8.7) at work: $\langle\hat S_z\rangle=M\hbar\,\langle\hat{\mathbf J}\cdot\hat{\mathbf S}\rangle/\hbar^2j(j+1)$ with $\hat{\mathbf J}\cdot\hat{\mathbf S}=\tfrac12(\hat{\mathbf J}^2+\hat{\mathbf S}^2-\hat{\mathbf L}^2)\to\tfrac{\hbar^2}{2}(\tfrac34+\tfrac34-2)=-\tfrac{\hbar^2}{4}$, giving $\tfrac12\hbar\times(-\tfrac14)/\tfrac34=-\hbar/6$.

**(c)** By (6.5), $\hat{\mathbf L}\cdot\hat{\mathbf S}\to\tfrac{\hbar^2}{2}[j(j+1)-\ell(\ell+1)-s(s+1)]=\tfrac{\hbar^2}{2}[j(j+1)-\tfrac{11}{4}]$:

- $j=\tfrac32$: $\tfrac12(\tfrac{15}{4}-\tfrac{11}{4})=\tfrac12$, energy $+\zeta/2$ (4 states);
- $j=\tfrac12$: $\tfrac12(\tfrac34-\tfrac{11}{4})=-1$, energy $-\zeta$ (2 states).

Weighted mean: $4\times\tfrac\zeta2+2\times(-\zeta)=0$. This is general: $\operatorname{Tr}(\hat{\mathbf L}\cdot\hat{\mathbf S})=0$ over the product space, because each component of $\hat{\mathbf L}$ is traceless. The splitting is $\tfrac32\zeta$.

**(d)** Both lines end on the same level, so the splitting of the upper levels is

$$
\Delta E=hc\Bigl(\frac{1}{\lambda_2}-\frac{1}{\lambda_1}\Bigr),\qquad\frac{1}{589.158\ \text{nm}}-\frac{1}{589.756\ \text{nm}}=1719.6\ \text{m}^{-1}=17.20\ \text{cm}^{-1}.
$$

Multiplying by $hc=1.23984\times10^{-6}$ eV m gives $\Delta E=2.132$ meV, and by $c$ gives $\Delta E/h=515.5$ GHz. Then, from the splitting $\tfrac32\zeta$ of part (c), $\zeta=\tfrac23\Delta E=1.421$ meV ($\zeta/h=343.7$ GHz). The wavelengths must be known to seven figures to give the difference to four: the splitting is 0.1% of the transition energy. For comparison the same splitting in hydrogen's $2p$ level is 10.97 GHz; it grows steeply with nuclear charge (Module 06).

---

## Problem 7 ★★ Hydrogen hyperfine levels in a magnetic field (Breit–Rabi)

Write product states as $\lvert m_S,m_I\rangle$, electron first.

**(a)** $\hat{\mathbf S}\cdot\hat{\mathbf I}$ is a scalar under simultaneous rotation of both spins, so it commutes with every component of $\hat{\mathbf F}$, in particular $\hat F_z$. $\hat S_z$ commutes with $\hat S_z+\hat I_z$. Hence $[\hat H,\hat F_z]=0$ and $m_F=m_S+m_I$ is conserved. But $\hat{\mathbf F}^2=\hat{\mathbf S}^2+\hat{\mathbf I}^2+2\hat{\mathbf S}\cdot\hat{\mathbf I}$ and

$$
[\hat{\mathbf S}\cdot\hat{\mathbf I},\hat S_z]=\hat I_x[\hat S_x,\hat S_z]+\hat I_y[\hat S_y,\hat S_z]=i\hbar(\hat S_x\hat I_y-\hat S_y\hat I_x)\ne0,
$$

so the Zeeman term mixes $F=1$ with $F=0$. The field is a vector, a rank-1 perturbation; by (8.5) it can connect $F$ and $F\pm1$ with the same $m_F$.

**(b)** $m_F=\pm1$: the states $\lvert\uparrow\uparrow\rangle$ and $\lvert\downarrow\downarrow\rangle$ are alone in their sectors. $\hat{\mathbf S}\cdot\hat{\mathbf I}=\hbar^2/4$ on both, so

$$
E_{1,\pm1}=\frac A4\pm\frac{A\,x}{2}.
$$

$m_F=0$: basis $\{\lvert\uparrow\downarrow\rangle,\lvert\downarrow\uparrow\rangle\}$. Using $\hat{\mathbf S}\cdot\hat{\mathbf I}=\hat S_z\hat I_z+\tfrac12(\hat S_+\hat I_-+\hat S_-\hat I_+)$, the diagonal elements of the hyperfine term are $-A/4$ and the off-diagonal elements $A/2$. The Zeeman term adds $\pm Ax/2$ on the diagonal:

$$
\hat H\big\vert_{m_F=0}=\begin{pmatrix}-\tfrac A4+\tfrac{Ax}{2}&\tfrac A2\\[2pt]\tfrac A2&-\tfrac A4-\tfrac{Ax}{2}\end{pmatrix},\qquad
E_{\pm}=-\frac A4\pm\frac A2\sqrt{1+x^2}.
$$

At $x=0$ these are $+A/4$ (the $F=1$, $m_F=0$ state) and $-3A/4$ ($F=0$), as in Worked example 3. (Verified numerically by diagonalising the $4\times4$ matrix.)

**(c)** $x=1$ at $B=A/g_e\mu_B=h\times1420.4058\ \text{MHz}/(2.00232\times9.2740\times10^{-24}\ \text{J/T})=50.7$ mT.

For $x\ll1$ the eigenstates are the coupled states $\lvert F,m_F\rangle$: the hyperfine interaction locks the two spins together and the field is a perturbation. For $x\gg1$ they are the product states $\lvert m_S,m_I\rangle$ with $E\approx g_e\mu_BB\,m_S+A\,m_Sm_I$: the electron spin is quantised along the field and the proton sees the electron's average hyperfine field. The Earth's field, $x\approx10^{-3}$, is deep in the first regime; a 0.34 T ESR spectrometer or a 1 T Stern–Gerlach magnet is in the second.

**(d)** The $m_F=\pm1$ energies are exactly linear: $E=A/4+g_F\mu_BB\,m_F$ with $g_F=g_e/2=1.0012$. The shift is $g_e\mu_B/2h=14.01$ Hz per nT; the two states are 0.70 MHz from the zero-field position in 50 µT.

For the $m_F=0$ pair, $E_+-E_-=A\sqrt{1+x^2}\approx A(1+x^2/2)$, so the transition frequency is

$$
\nu=\nu_0+\frac{\nu_0x^2}{2}=\nu_0+\frac{(g_e\mu_B)^2}{2hA}\,B^2,\qquad\frac{(g_e\mu_B)^2}{2hA}=2.765\times10^{11}\ \text{Hz T}^{-2}.
$$

At 50 µT, $x=9.87\times10^{-4}$ and the shift is **691 Hz**. There is no linear term, which is why this is the "clock" transition. A hydrogen maser runs in a shielded field of order 0.1 µT, where the shift is 2.8 mHz, 2 parts in $10^{12}$, and is calibrated by measuring the linear Zeeman frequency of the $m_F=\pm1$ levels.

**(e)** The nuclear Zeeman term $-g_p\mu_NB\hat I_z/\hbar$ has $g_p\mu_N/g_e\mu_B=1/658$, 0.15% of the electronic one. In the $m_F=0$ block it replaces $x$ by $x(1+1/658)$, raising the quadratic coefficient by 0.3% to $2.773\times10^{11}\ \text{Hz T}^{-2}$; it shifts the $m_F=\pm1$ levels by $\mp21$ Hz per µT.

---

## Problem 8 ★★ Observing the sign change of a spinor with neutrons

**(a)** $v=h/m_n\lambda=6.6261\times10^{-34}/(1.67493\times10^{-27}\times1.82\times10^{-10})=2174\ \text{m s}^{-1}$. The neutron spends a time $l/v$ in the field and precesses at $\lvert\gamma_n\rvert B$ by (5.5), so

$$
\frac{\alpha}{Bl}=\frac{\lvert\gamma_n\rvert}{v}=\frac{1.83247\times10^{8}}{2174}=8.43\times10^{4}\ \text{rad T}^{-1}\text{m}^{-1}.
$$

$\alpha=2\pi$ requires $Bl=7.45\times10^{-5}$ T m $=74.5$ G cm.

**(b)** Up to a common normalisation the forward beam is $\lvert\psi\rangle=e^{i\chi}\lvert s\rangle+e^{-i\alpha\sigma_z/2}\lvert s\rangle$, where $\lvert s\rangle$ is the incident spinor.

Spin up: $e^{-i\alpha\sigma_z/2}\lvert\uparrow\rangle=e^{-i\alpha/2}\lvert\uparrow\rangle$, so

$$
I_\uparrow\propto\bigl\lvert e^{i\chi}+e^{-i\alpha/2}\bigr\rvert^2=2\bigl[1+\cos(\chi+\alpha/2)\bigr].
$$

Spin down: $I_\downarrow\propto2[1+\cos(\chi-\alpha/2)]$. An unpolarised beam is an equal incoherent mixture:

$$
\frac{I}{I_0}=\tfrac12\bigl[1+\cos\chi\,\cos(\alpha/2)\bigr].
$$

**(c)** The intensity depends on $\alpha/2$, so it returns to itself only when $\alpha$ increases by $4\pi$. At $\alpha=2\pi$ the fringe pattern in $\chi$ is inverted: the spin in beam II has been turned through a full circle and its spinor has acquired the factor $-1$ relative to beam I. One period is $Bl=1.49\times10^{-4}$ T m, 149 G cm; at $B=5$ mT that is $l=2.98$ cm (traversed in 14 µs). The 1975 experiments found the $4\pi$ periodicity.

There is no conflict with the unobservability of a global phase. The $-1$ here multiplies one of two interfering components of a single wavefunction, so it is a relative phase. Had both beams passed through the field the factor would be common and nothing would change.

---

## Problem 9 ★★ Tidal species from the addition theorem

**(a)** From (7.9) with $\ell=2$, $P_2(\cos\psi)=\tfrac{4\pi}{5}\sum_mY_2^m(\theta,\phi)Y_2^{m*}(\theta',\phi')$ with $\theta=90^\circ-\varphi$, $\theta'=90^\circ-\delta$, $\phi-\phi'=H$. Insert the table of Section 3.2.

- $m=0$: $\tfrac{4\pi}{5}\cdot\tfrac{5}{16\pi}(3\cos^2\theta-1)(3\cos^2\theta'-1)=P_2(\cos\theta)P_2(\cos\theta')=P_2(\sin\varphi)P_2(\sin\delta)$.
- $m=\pm1$: $\tfrac{4\pi}{5}\cdot\tfrac{15}{8\pi}\sin\theta\cos\theta\sin\theta'\cos\theta'\,(e^{iH}+e^{-iH})=3\sin\theta\cos\theta\sin\theta'\cos\theta'\cos H=\tfrac34\sin2\varphi\sin2\delta\cos H$.
- $m=\pm2$: $\tfrac{4\pi}{5}\cdot\tfrac{15}{32\pi}\sin^2\theta\sin^2\theta'\,(e^{2iH}+e^{-2iH})=\tfrac34\cos^2\varphi\cos^2\delta\cos2H$.

The sum is the stated formula.

**(b)** As the Earth turns, $H$ increases by $2\pi$ per lunar day (24 h 50 min). The term of order $m$ varies as $\cos mH$: $m$ cycles per lunar day. In the language of Section 7.2, a rotation of the Earth by angle $\alpha$ about the polar axis multiplies the coefficient $c_{2m}$ by $e^{-im\alpha}$, because $Y_2^m$ is an eigenfunction of the generator $\hat L_z$ with eigenvalue $m\hbar$. So $m=\pm1$ is the diurnal species, $m=\pm2$ the semidiurnal, and $m=0$ does not see the rotation at all; it varies only through the slow change of the Moon's declination and distance (fortnightly and monthly), hence long-period. The tidal "species number" is the quantum number $m$.

**(c)**

| | $m=0$ | $m=1$ | $m=2$ |
|---|---|---|---|
| $\varphi=45^\circ$, $\delta=28.6^\circ$ | $P_2(\sin45^\circ)P_2(\sin28.6^\circ)=0.25\times(-0.1563)=-0.039$ | $\tfrac34\sin90^\circ\sin57.2^\circ=0.630$ | $\tfrac34\times0.5\times0.7709=0.289$ |
| $\varphi=45^\circ$, $\delta=0$ | $0.25\times(-0.5)=-0.125$ | 0 | 0.375 |

Diurnal tides vanish when the Moon is on the equator and are largest at mid-latitudes at high declination. The long-period term vanishes where $P_2(\sin\varphi)=0$: $\sin\varphi=1/\sqrt3$, $\varphi=35.26^\circ$.

**(d)** In axes whose pole is the sub-lunar direction the pattern is $c_{20}Y_2^0$. The rotation that carries $\hat{\mathbf z}$ to the Moon's direction in geographic axes has $\beta=90^\circ-\delta$ and $\alpha$ equal to the Moon's longitude. By (7.7) and (7.3), $c'_{2m}=D^2_{m0}c_{20}=e^{-im\alpha}d^{\,2}_{m0}(\beta)\,c_{20}$, which by (7.8) is $\sqrt{4\pi/5}\,Y_2^{m*}(\beta,\alpha)c_{20}$. Reading the $Y_2^m$ table:

$$
d^{\,2}_{00}=P_2(\cos\beta)=P_2(\sin\delta),\qquad
d^{\,2}_{\pm1,0}=\mp\sqrt{\tfrac32}\sin\beta\cos\beta=\mp\sqrt{\tfrac38}\sin2\delta,\qquad
d^{\,2}_{\pm2,0}=\sqrt{\tfrac38}\sin^2\beta=\sqrt{\tfrac38}\cos^2\delta .
$$

These are the declination factors of the three species in (a), and the phase $e^{-im\alpha}$ supplies the dependence on hour angle. (`03_wigner_d_rotation.py` checks these $d^{\,2}_{m0}$ numerically.)

---

## Problem 10 ★★ Selection rules for normal-mode splitting

**(a)** $\int Y_\ell^{m*}Y_s^tY_\ell^{m'}d\Omega=(-1)^m\int Y_\ell^{-m}Y_s^tY_\ell^{m'}d\Omega$, and by (8.6) this contains $\begin{pmatrix}\ell&s&\ell\\0&0&0\end{pmatrix}\begin{pmatrix}\ell&s&\ell\\-m&t&m'\end{pmatrix}$. It vanishes unless

- $-m+t+m'=0$, so $t=m-m'$;
- $(\ell,s,\ell)$ satisfy the triangle rule, $0\le s\le2\ell$;
- $\ell+s+\ell$ is even, so $s$ is even.

For $\ell=2$: $s=0,2,4$. A real field has $c_{s,-t}=(-1)^tc_{st}^*$, so degree $s$ contributes $2s+1$ real numbers: $1+5+9=15$. A general $5\times5$ Hermitian matrix has 25. The splitting matrix of scalar structure is therefore a restricted Hermitian matrix. The missing $10=3+7$ parameters are those of tensor operators of rank 1 and 3: any $(2\ell+1)\times(2\ell+1)$ matrix can be expanded in tensor operators of ranks $0,\dots,2\ell$, with $\sum_{s=0}^{2\ell}(2s+1)=(2\ell+1)^2$ components, and scalar structure supplies only the even ranks. The Earth's rotation supplies a rank-1 term (Worked example 4); it can do so because the Coriolis force is not a structural perturbation and is odd under time reversal. In general the count of even-rank parameters is $(\ell+1)(2\ell+1)$.

**(b)** For $t=0$ only diagonal elements survive:

$$
H_{mm}=c_{20}\,(-1)^m(2\ell+1)\sqrt{\frac{5}{4\pi}}\begin{pmatrix}\ell&2&\ell\\0&0&0\end{pmatrix}(-1)^{\ell-m}\frac{3m^2-\ell(\ell+1)}{\sqrt{(2\ell-1)\ell(2\ell+1)(\ell+1)(2\ell+3)}} .
$$

The sign factors combine to $(-1)^\ell$, independent of $m$, so $H_{mm}\propto3m^2-\ell(\ell+1)$. For $\ell=2$ the pattern is $3m^2-6$: $-6$ for $m=0$, $-3$ for $m=\pm1$, $+6$ for $m=\pm2$. The sum is $-6-3-3+6+6=0$. In general $\sum_{m=-\ell}^{\ell}3m^2=\ell(\ell+1)(2\ell+1)$, which cancels $(2\ell+1)\ell(\ell+1)$. The quadratic pattern is the same as the quadrupole shift of an atomic level with $J=\ell$ in an axially symmetric electric field gradient.

**(c)** The mean shift is $\operatorname{Tr}H/(2\ell+1)$. By (7.9) with $\hat{\mathbf r}=\hat{\mathbf n}$, $\sum_m\lvert Y_\ell^m(\hat{\mathbf r})\rvert^2=(2\ell+1)/4\pi$, so

$$
\operatorname{Tr}H=\sum_{s,t}c_{st}\int\Bigl(\sum_m\lvert Y_\ell^m\rvert^2\Bigr)Y_s^t\,d\Omega=\frac{2\ell+1}{4\pi}\sum_{s,t}c_{st}\int Y_s^t\,d\Omega=\frac{2\ell+1}{\sqrt{4\pi}}\,c_{00},
$$

since $\int Y_s^td\Omega=\sqrt{4\pi}\,\delta_{s0}\delta_{t0}$. Only the spherical average of the perturbation moves the centre of the multiplet; aspherical structure splits the multiplet about an unshifted mean. A multiplet summed over all its singlets is rotationally invariant, so it can respond only to the rotationally invariant part of the perturbation.

**(d)** For two spheroidal multiplets the coupling matrix element has the same angular integral with $\ell'$ in place of one $\ell$: it requires $\lvert\ell-\ell'\rvert\le s\le\ell+\ell'$ and $\ell+\ell'+s$ even. With $s=1$: $\ell'=\ell\pm1$. The first condition, $\lvert\ell'-\ell\rvert\le1$, is the triangle rule and comes from rotational symmetry. The second excludes $\ell'=\ell$ and comes from parity: $Y_1^t$ is odd under inversion, so it connects only states of opposite parity $(-1)^\ell$. This is the same pair of rules that gives $\Delta\ell=\pm1$ for electric dipole transitions in atoms. (For spheroidal–toroidal coupling the parity condition is reversed, because toroidal harmonics of degree $\ell$ have parity $(-1)^{\ell+1}$.)

---

## Problem 11 ★★ Explain and criticise

**(a)** A uniform sphere has moment of inertia $\tfrac25m_er^2$. Setting $\tfrac25m_er^2\omega=\hbar/2$ gives an equatorial speed $v=\omega r=5\hbar/4m_er$. For $r=2.82\times10^{-15}$ m, $v=5.1\times10^{10}\ \text{m s}^{-1}=171c$. For $r=10^{-18}$ m, $v\approx5\times10^{5}c$. A literal rotating body is excluded by relativity. Two further failures: a rotating charge distribution with the same charge-to-mass ratio throughout has $g=1$, not 2; and a rotating body returns to itself after $2\pi$. Correct statement: spin is an intrinsic angular momentum, defined as the generator of rotations acting on the internal (two-component) state. It adds to orbital angular momentum, is conserved together with it, and carries a magnetic moment, but it is not motion of matter in space.

**(b)** The precession frequency (5.5) depends only on the magnitude $\lvert\mathbf B\rvert$: the instrument is a scalar (total-field) magnetometer. The sensor orientation affects only the signal amplitude, which is proportional to the component of the prepared magnetisation perpendicular to $\mathbf B$. If the polarising-coil axis is parallel to the field there is no precessing component and no signal (a dead zone), but the frequency of whatever signal exists is unchanged. Component measurements need a different sensor (a fluxgate) or bias coils.

**(c)** $\cos2\phi=\tfrac12(e^{2i\phi}+e^{-2i\phi})$, so by the relation displayed between (3.11) and (3.12), $\bar P_{22}\cos2\phi=\sqrt{2\pi}\,(Y_2^2+Y_2^{-2})$: the function is an equal superposition of $m=+2$ and $m=-2$. A measurement of $\hat L_z$ gives $+2\hbar$ or $-2\hbar$ with probability ½ each, and $\langle\hat L_z\rangle=0$. What is sharp is $\hat L_z^2=4\hbar^2$ (and $\hat{\mathbf L}^2=6\hbar^2$). The standing pattern carries no net angular momentum about the axis; the travelling patterns $e^{\pm2i\phi}$ do.

**(d)** The first half is true of rotations acting on vectors, not of the operators that represent rotations on spinors. The sign is unobservable only if the whole system is rotated. If one part of a system, or one branch of a wavefunction, is rotated by $2\pi$ relative to the rest, the sign is a relative phase and changes interference patterns, as measured with neutrons in 1975 (Problem 8). The sign also forbids coherent superpositions of integer and half-integer angular momentum.

**(e)** This confuses resolution with precision. The line width limits the ability to separate two nearby lines. The centre of a single line can be located to a small fraction of its width, the fraction being set by the signal-to-noise ratio and the number of independent samples: `04_proton_precession_earth_field.py` gives 5 mHz (0.13 nT) for a line 0.3 Hz wide, about 60 times better than the naive figure, and the simulation attains the Cramér–Rao bound. A shorter $T_2^*$ does degrade precision, because there is less signal to fit, but not in the way stated.

---

## Problem 12 ★★★ Computational: adding many spins

**(a)** Build $\hat S_i^{(k)}=\mathbb 1\otimes\dots\otimes\tfrac\hbar2\sigma_i\otimes\dots\otimes\mathbb 1$ with `numpy.kron`, sum over $k$, form $\hat{\mathbf S}^2$, and convert each eigenvalue $\hbar^2S(S+1)$ to $S$; the number of multiplets is the number of eigenvalues divided by $2S+1$. Result:

| $N$ | multiplets (number × $S$) | check $\sum(2S+1)\times\text{number}=2^N$ |
|---|---|---|
| 2 | 1×0, 1×1 | 4 |
| 3 | 2×½, 1×$\tfrac32$ | 8 |
| 4 | 2×0, 3×1, 1×2 | 16 |
| 5 | 5×½, 4×$\tfrac32$, 1×$\tfrac52$ | 32 |
| 6 | 5×0, 9×1, 5×2, 1×3 | 64 |
| 7 | 14×½, 14×$\tfrac32$, 6×$\tfrac52$, 1×$\tfrac72$ | 128 |
| 8 | 14×0, 28×1, 20×2, 7×3, 1×4 | 256 |

**(b)** A product state with $n_\downarrow$ spins down has $M=N/2-n_\downarrow$, so the number of product states with a given $M$ is $\binom{N}{N/2-M}$. Each multiplet of spin $S$ contributes one state to every $M$ with $\lvert M\rvert\le S$. The number of multiplets with spin exactly $S$ is therefore the number of states with $M=S$ minus the number with $M=S+1$:

$$
n(S)=\binom{N}{N/2-S}-\binom{N}{N/2-S-1}.
$$

For $N=8$, $S=0$: $\binom84-\binom83=70-56=14$; $S=1$: $56-28=28$; $S=2$: $28-8=20$; $S=3$: $8-1=7$; $S=4$: 1. These match the table; the extended script asserts agreement of the formula with the diagonalisation for every $N$ from 2 to 8 and every $S$.

**(c)** Couple spins 1 and 2 first. $S_{12}=0$ with spin 3 gives a doublet; $S_{12}=1$ with spin 3 gives a quartet and a second doublet. For $M=+\tfrac12$:

$$
\lvert D_0\rangle=\tfrac{1}{\sqrt2}\bigl(\lvert\uparrow\downarrow\uparrow\rangle-\lvert\downarrow\uparrow\uparrow\rangle\bigr),\qquad
\lvert D_1\rangle=\sqrt{\tfrac23}\,\lvert\uparrow\uparrow\downarrow\rangle-\tfrac{1}{\sqrt6}\bigl(\lvert\uparrow\downarrow\uparrow\rangle+\lvert\downarrow\uparrow\uparrow\rangle\bigr).
$$

The second is the $\lvert\tfrac12,\tfrac12\rangle$ state of Problem 6(a) with the spin-1 pair in place of $\ell=1$. Numerically both satisfy $\hat{\mathbf S}^2\lvert D\rangle=\tfrac34\hbar^2\lvert D\rangle$ (residual $10^{-16}$), they are orthogonal, and $\hat{\mathbf S}^{(1)}\cdot\hat{\mathbf S}^{(2)}$ has eigenvalue $-\tfrac34\hbar^2$ on $\lvert D_0\rangle$ and $+\tfrac14\hbar^2$ on $\lvert D_1\rangle$, by (6.5). The total spin and its projection do not label the states completely; an intermediate coupling is needed. Choosing a different pair to couple first gives a different basis of the same two-dimensional space, related by a $2\times2$ matrix of 6j symbols.

**(d)** Fourteen. A uniform magnetic field couples to the spins through $-\gamma\mathbf B\cdot\hat{\mathbf S}_{\text{total}}$, and every singlet satisfies $\hat{\mathbf S}_{\text{total}}\lvert\psi\rangle=0$. A fluctuating uniform field therefore has no effect on any state in the 14-dimensional singlet space, neither on energies nor on relative phases. Information stored in that subspace is immune to this noise: a decoherence-free subspace ([Module 14](../14-open-systems-decoherence/README.md), [Module 16](../16-quantum-computation/README.md)). The fields must be the same at all the spins for this to hold.

---

## Problem 13 ★★★ Computational: beyond the rotating-wave approximation

**(a)** In the rotating-wave approximation the linear drive is replaced by its co-rotating component and (5.7) applies in the rotating frame: $\hat{\tilde H}$ is static with eigenvalues $\pm\hbar\Omega/2$. The lab-frame propagator over one period is $\hat U(T)=e^{-i\omega T\hat S_z/\hbar}e^{-i\hat{\tilde H}T/\hbar}$, and $e^{-2\pi i\hat S_z/\hbar}=-\mathbb 1$ for spin ½. So the eigenvalues of $\hat U(T)$ are $-e^{\mp i\Omega T/2}$ and the difference of quasi-energies is $\Omega=\sqrt{\Delta^2+\Omega_1^2}$ (modulo $\omega$), smallest, and equal to $\lvert\Omega_1\rvert$, at $\Delta=0$. Beyond the approximation the same quantity is still well defined, and its minimum (an avoided crossing of the two quasi-energies) defines the resonance.

**(b)** Method: divide one period into 2000 steps, multiply the exact $2\times2$ exponentials of the midpoint Hamiltonian, diagonalise the product, take the difference of the eigenphases divided by $T$, fold it into $[0,\omega/2]$, and minimise over $\omega$ with `scipy.optimize.minimize_scalar`. Results, with $\omega_0=1$:

| $\Omega_1/\omega_0$ | resonance $\omega/\omega_0$ | shift | $\Omega_1^2/4\omega_0^2$ | ratio |
|---|---|---|---|---|
| 0.05 | 1.000624 | $6.24\times10^{-4}$ | $6.25\times10^{-4}$ | 0.999 |
| 0.1 | 1.002489 | $2.489\times10^{-3}$ | $2.500\times10^{-3}$ | 0.996 |
| 0.2 | 1.009827 | $9.83\times10^{-3}$ | $1.000\times10^{-2}$ | 0.983 |
| 0.3 | 1.021640 | $2.164\times10^{-2}$ | $2.250\times10^{-2}$ | 0.962 |

The resonance moves to higher frequency by the Bloch–Siegert shift $\Omega_1^2/4\omega_0$, with corrections of relative order $(\Omega_1/\omega_0)^2$ visible at strong drive. The minimum gap stays within 1% of $\Omega_1$. Physically, the counter-rotating field, detuned by $2\omega_0$, produces a small level shift (the magnetic analogue of an AC Stark shift) of each spin state.

**(c)** A linear field of amplitude 10 µT is two rotating fields of 5 µT, so $\Omega_1/\omega_0=B_1/B_0=0.1$. The shift is $2.49\times10^{-3}\times2128.8\ \text{Hz}=5.3$ Hz. Interpreted as a field, $5.3\ \text{Hz}\times23.49\ \text{nT/Hz}=124$ nT, or 0.25% of $B_0$: large compared with the 0.1 nT resolution of a magnetometer. Free-precession magnetometers avoid the problem because the frequency is measured with the drive off. It matters for driven schemes and for Earth's-field NMR pulses, where it is one reason pulse flip angles deviate from $\gamma B_1t$.

**(d)** The counter-rotating term makes the spin direction wobble at frequency about $2\omega$ with angular amplitude of order $\Omega_1/2\omega_0$ on top of the slow Rabi nutation. The instantaneous flip probability therefore carries a fast ripple of relative size several percent for $\Omega_1/\omega_0=0.1$, and its maximum over time depends on where the ripple happens to peak. Near the top of a Rabi cycle the ripple enters at second order, so the maximum is depressed by about $(\Omega_1/2\omega_0)^2\sim10^{-3}$ by an amount that depends on the phase of the ripple when the slow nutation peaks. Numerically (lab-frame integration with a tolerance of $10^{-11}$, sampled 200 000 times per Rabi period), the maximum flip probability over six Rabi periods is 1.0000, 0.9994, 0.9994 and 0.9994 at $\omega/\omega_0=0.9975$, 1.0000, 1.0025 and 1.0050, and the value at 1.0025 becomes 1.0000 if the window is doubled: flat to $10^{-3}$ across a band wider than the Bloch–Siegert shift, dependent on the observation window, and not peaked at the true resonance. The quasi-energy gap, or equivalently the period of the stroboscopically sampled motion, is free of the ripple.

---

## Problem 14 ★★★ Computational: computing rotation matrices at high degree

**(a)** Largest error of Wigner's formula (7.4) over all elements of $d^{\,\ell}(\pi/2)$, in double precision, against the eigendecomposition reference:

| $\ell$ | 5 | 10 | 15 | 20 | 25 | 30 | 35 | 40 | 50 | 60 |
|---|---|---|---|---|---|---|---|---|---|---|
| error | $6\times10^{-15}$ | $9\times10^{-15}$ | $5\times10^{-13}$ | $1\times10^{-11}$ | $4\times10^{-10}$ | $1\times10^{-8}$ | $2\times10^{-7}$ | $5\times10^{-6}$ | $6\times10^{-3}$ | 5 |

The formula is good to six digits up to about $\ell=37$ and has lost all significance by $\ell\approx55$. The reference agrees with `scipy.linalg.expm` and is orthogonal to $10^{-14}$ at every degree. The entries below $10^{-12}$ are at the level of the reference itself and vary by a small factor with the implementation (order of operations, how the factorials are formed); from $\ell=15$ upward the errors are reproducible to about a factor of two. For $\ell\ge50$ the factorial prefactor must be formed as a product of four square roots, since the product of the four factorials overflows double precision.

**(b)** Formula (7.4) is an alternating sum. At $\beta=\pi/2$ the individual terms grow exponentially with $\ell$ while the result is at most 1 in magnitude. For $m=m'=0$, for example, the terms are $(-1)^k\binom{\ell}{k}^22^{-\ell}$, the largest of which is about $2^{\ell}\times2/\pi\ell$. So about $\ell\log_{10}2\approx0.3\ell$ decimal digits are lost to cancellation, one digit per 3.3 degrees, and the 16 digits of double precision are exhausted between $\ell=55$ and 60. The table follows this law to within a factor of a few: the estimate (largest term times $10^{-16}$) gives $2\times10^{-9}$ at $\ell=30$ and $1\times10^{-3}$ at $\ell=50$, against $1\times10^{-8}$ and $6\times10^{-3}$ observed. Exact rational arithmetic (as in sympy) avoids the problem at great cost.

The eigendecomposition involves no cancellation: the symmetric eigensolver is backward stable, $V$ is unitary to rounding error, and the product of unitary matrices is computed with error of order machine precision times a modest power of $\ell$. The eigenvalues need no computation: $\hat J_y$ is related to $\hat J_z$ by a rotation, so its eigenvalues are $m=-\ell,\dots,\ell$.

**(c)** The eigendecomposition of a $(2\ell+1)\times(2\ell+1)$ matrix costs of order $(2\ell+1)^3$ operations, so all degrees to $L$ cost about $\sum_\ell(2\ell+1)^3\approx2L^4$: $6\times10^{6}$ for $L=40$ (negligible) and $4.6\times10^{13}$ for $L=2190$ (with the prefactor of order 10 of a symmetric eigensolver, some hours on one core, with a largest matrix of $4381^2$ elements), and it would have to be repeated for each new $\beta$.

Strategy: a rotation about $y$ is a rotation about $z$ conjugated by a fixed quarter-turn, $R_y(\beta)=R_x(-\tfrac\pi2)R_z(\beta)R_x(\tfrac\pi2)$ with $R_x(\theta)=R_z(-\tfrac\pi2)R_y(\theta)R_z(\tfrac\pi2)$. Using (7.3) for each factor,

$$
d^{\,\ell}_{m'm}(\beta)=i^{\,m'-m}\sum_{k=-\ell}^{\ell}d^{\,\ell}_{km'}\bigl(\tfrac\pi2\bigr)\,d^{\,\ell}_{km}\bigl(\tfrac\pi2\bigr)\,e^{-ik\beta}
$$

(verified numerically to $10^{-15}$). Only the fixed matrices $d^{\,\ell}(\pi/2)$ are needed, once, from a stable three-term recursion in $\ell$ or $m$, and they can be stored; any rotation is then a pair of diagonal phase multiplications and Fourier sums. Equivalently, to rotate coefficients one applies in sequence: phases $e^{-im\gamma}$, the fixed matrix, phases $e^{-ik\beta}$, the fixed matrix transposed, phases $e^{-im'\alpha}$, with the factors of $i$ absorbed. The cost per rotation is that of two matrix–vector products per degree, $O(L^3)$ in total, and the method is stable to very high degree. This is the approach used, in several variants, in geodetic and seismological software.
