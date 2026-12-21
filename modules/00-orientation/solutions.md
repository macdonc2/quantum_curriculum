# Module 00: Solutions

Worked solutions to [problems.md](problems.md). Equation numbers such as (5.11) refer to the [lecture notes](README.md). Numerical values were computed with the CODATA 2022 constants in `scipy.constants`.

---

## Problem 1

**(a)** $\langle\psi\vert\psi\rangle=\dfrac{30}{L^5}\displaystyle\int_0^Lx^2(L-x)^2dx=\dfrac{30}{L^5}\,L^5\Big(\dfrac13-\dfrac24+\dfrac15\Big)=30\cdot\dfrac1{30}=1.$

**(b)** Write $\kappa=n\pi/L$ and integrate by parts twice. The boundary terms vanish at both stages, the first because $x(L-x)$ vanishes at the ends and the second because $\sin\kappa x$ does:

$$
\int_0^Lx(L-x)\sin\kappa x\,dx=\frac1\kappa\int_0^L(L-2x)\cos\kappa x\,dx=\frac{2}{\kappa^2}\int_0^L\sin\kappa x\,dx=\frac{2}{\kappa^3}\big[1-\cos\kappa L\big]=\frac{2L^3}{n^3\pi^3}\big[1-(-1)^n\big].
$$

Therefore

$$
c_n=\sqrt{\frac2L}\sqrt{\frac{30}{L^5}}\cdot\frac{2L^3}{n^3\pi^3}\big[1-(-1)^n\big]=
\begin{cases}\dfrac{8\sqrt{15}}{n^3\pi^3},&n\ \text{odd},\\[2mm]0,&n\ \text{even}.\end{cases}
$$

The even coefficients vanish by symmetry: $\psi$ is even about the midpoint $x=L/2$, while $u_n$ is odd about it for even $n$. Numerically $c_1=0.99928$, $c_3=0.03701$, $c_5=0.00799$.

**(c)** $\sum_n\lvert c_n\rvert^2=\dfrac{960}{\pi^6}\sum_{n\ \text{odd}}\dfrac1{n^6}=\dfrac{960}{\pi^6}\cdot\dfrac{\pi^6}{960}=1$. The first term is $\lvert c_1\rvert^2=960/\pi^6=0.9986$: the parabola is almost the ground state.

**(d)** Function space:

$$
\langle\psi\rvert\hat x\lvert\psi\rangle=\int_0^Lx\,\lvert\psi(x)\rvert^2dx=\frac L2,\qquad
\langle\psi\rvert\hat x^2\lvert\psi\rangle=\frac{30}{L^5}\int_0^Lx^4(L-x)^2dx=30L^2\Big(\frac15-\frac26+\frac17\Big)=\frac{2L^2}{7}.
$$

The first follows from the symmetry of $\lvert\psi\rvert^2$ about $L/2$. Matrix notation: insert the identity (4.1) twice,

$$
\langle\psi\rvert\hat x\lvert\psi\rangle=\sum_{n,m}c_n^*\,x_{nm}\,c_m,\qquad x_{nm}=\langle n\rvert\hat x\lvert m\rangle=\frac2L\int_0^Lx\,\sin\frac{n\pi x}{L}\sin\frac{m\pi x}{L}\,dx .
$$

**(e)** The kernel is $P_1(x,x')=u_1(x)u_1^*(x')=\dfrac2L\sin\dfrac{\pi x}{L}\sin\dfrac{\pi x'}{L}$, and

$$
(\hat P_1\psi)(x)=\int_0^LP_1(x,x')\psi(x')\,dx'=c_1\,u_1(x)=\frac{8\sqrt{15}}{\pi^3}\sqrt{\frac2L}\,\sin\frac{\pi x}{L}.
$$

Its squared norm is $\lvert c_1\rvert^2=0.9986$, which Module 02 will identify as the probability of finding the ground-state energy.

---

## Problem 2

**(a)** $\det(\sigma_y-\mu)=\mu^2-1$, so the eigenvalues are $\mu=\pm1$. Because $\sigma_y^2=\mathbb{1}$, the projectors are $\hat P_\pm=\tfrac12(\mathbb{1}\pm\sigma_y)$ (check: $\hat P_\pm^2=\tfrac14(\mathbb{1}\pm2\sigma_y+\sigma_y^2)=\hat P_\pm$, $\hat P_++\hat P_-=\mathbb{1}$, $\sigma_y=\hat P_+-\hat P_-$). By (5.2),

$$
e^{-i\theta\sigma_y/2}=e^{-i\theta/2}\hat P_++e^{+i\theta/2}\hat P_-=\cos\frac\theta2\,\mathbb{1}-i\sin\frac\theta2\,\sigma_y=\begin{pmatrix}\cos\frac\theta2&-\sin\frac\theta2\\[1mm]\sin\frac\theta2&\cos\frac\theta2\end{pmatrix}.
$$

Power series: even powers of $\sigma_y$ are $\mathbb{1}$ and odd powers are $\sigma_y$, so $\sum_k(-i\theta/2)^k\sigma_y^k/k!=\cos(\theta/2)\mathbb{1}-i\sin(\theta/2)\sigma_y$, the same. The result is a real rotation matrix through angle $\theta/2$; the half-angle is the signature of spin ½ (Module 05).

**(b)** $M$ has eigenvalues 3 and 1 with eigenvectors $(1,1)/\sqrt2$ and $(1,-1)/\sqrt2$, so

$$
\hat P_3=\frac12\begin{pmatrix}1&1\\1&1\end{pmatrix},\qquad\hat P_1=\frac12\begin{pmatrix}1&-1\\-1&1\end{pmatrix}.
$$

$$
\sqrt M=\sqrt3\,\hat P_3+\hat P_1=\frac12\begin{pmatrix}\sqrt3+1&\sqrt3-1\\\sqrt3-1&\sqrt3+1\end{pmatrix}=\begin{pmatrix}1.3660&0.3660\\0.3660&1.3660\end{pmatrix},
$$

$$
\ln M=\ln3\,\hat P_3+\ln1\,\hat P_1=\frac{\ln3}{2}\begin{pmatrix}1&1\\1&1\end{pmatrix}=\begin{pmatrix}0.5493&0.5493\\0.5493&0.5493\end{pmatrix}.
$$

Check: $(\sqrt M)^2$ has diagonal $\tfrac14[(\sqrt3+1)^2+(\sqrt3-1)^2]=2$ and off-diagonal $\tfrac12(\sqrt3+1)(\sqrt3-1)=1$.

**(c)** By (5.3), $(z-M)^{-1}=\dfrac{\hat P_3}{z-3}+\dfrac{\hat P_1}{z-1}$. Direct inversion: $\det(z-M)=(z-2)^2-1=(z-1)(z-3)$ and

$$
(z-M)^{-1}=\frac{1}{(z-1)(z-3)}\begin{pmatrix}z-2&1\\1&z-2\end{pmatrix}.
$$

The pole sum has diagonal element $\tfrac12\big[\tfrac1{z-3}+\tfrac1{z-1}\big]=\tfrac{z-2}{(z-1)(z-3)}$ and off-diagonal element $\tfrac12\big[\tfrac1{z-3}-\tfrac1{z-1}\big]=\tfrac{1}{(z-1)(z-3)}$, in agreement. The residue at each pole is the projector onto the corresponding eigenspace. This is how eigenfunctions are extracted from a Green's function, in seismology and in quantum mechanics alike.

---

## Problem 3

**(a)** From (2.3), $\langle f,\hat pg\rangle-\langle\hat pf,g\rangle=-i\hbar\,[f^*(L)g(L)-f^*(0)g(0)]$. If $g(L)=e^{i\theta}g(0)$ this is $-i\hbar\,g(0)\,[f^*(L)e^{i\theta}-f^*(0)]$, which vanishes for every admissible $g$ (i.e. every value of $g(0)$) if and only if $f^*(L)e^{i\theta}=f^*(0)$, that is $f(L)=e^{i\theta}f(0)$. So the set of $f$ on which the adjoint is defined is exactly the domain of the operator, and the adjoint acts in the same way: the operator is self-adjoint.

Eigenfunctions: $-i\hbar u'=pu$ gives $u=Ce^{ipx/\hbar}$; the boundary condition requires $e^{ipL/\hbar}=e^{i\theta}$, so

$$
p_n=\frac{\hbar}{L}(2\pi n+\theta),\quad n\in\mathbb{Z},\qquad u_n(x)=\frac{1}{\sqrt L}e^{ip_nx/\hbar}.
$$

With $g(0)=g(L)=0$ the boundary term vanishes for all $f,g$ in the domain, so the operator is symmetric. But the only solutions of $-i\hbar u'=pu$ are $Ce^{ipx/\hbar}$, which vanish nowhere, so no eigenfunction satisfies the boundary conditions. (The adjoint, defined on functions with no boundary condition, has every complex number as an eigenvalue. Neither is an acceptable observable.)

**(b)** Integrating by parts once, with $\psi(0)=\psi(L)=0$,

$$
\langle E\rangle=\frac{\hbar^2}{2m}\int_0^L\lvert\psi'\rvert^2dx=\frac{\hbar^2}{2m}\frac{30}{L^5}\int_0^L(L-2x)^2dx=\frac{\hbar^2}{2m}\frac{30}{L^5}\frac{L^3}{3}=\frac{5\hbar^2}{mL^2}.
$$

This is $10/\pi^2=1.0132$ times $E_1$, consistent with $\lvert c_1\rvert^2=0.9986$.

**(c)** (i) $\hat H\psi=-\dfrac{\hbar^2}{2m}\sqrt{\dfrac{30}{L^5}}\,(-2)=\dfrac{\hbar^2}{m}\sqrt{\dfrac{30}{L^5}}$, a constant. Applying the differential expression again gives zero, so method (i) yields $\langle E^2\rangle=0$.

(ii) $\lVert\hat H\psi\rVert^2=\dfrac{\hbar^4}{m^2}\dfrac{30}{L^5}\cdot L=\dfrac{30\hbar^4}{m^2L^4}$.

(iii) $\displaystyle\sum_{n\ \text{odd}}\frac{960}{n^6\pi^6}\Big(\frac{n^2\pi^2\hbar^2}{2mL^2}\Big)^2=\frac{960}{\pi^6}\frac{\pi^4\hbar^4}{4m^2L^4}\sum_{n\ \text{odd}}\frac1{n^2}=\frac{240\hbar^4}{\pi^2m^2L^4}\cdot\frac{\pi^2}{8}=\frac{30\hbar^4}{m^2L^4}.$

Methods (ii) and (iii) agree; (i) is wrong. It also cannot be right on general grounds, since $\langle E^2\rangle\ge\langle E\rangle^2>0$.

*Explanation.* The operator $\hat H$ is the differential expression together with its domain: twice-differentiable functions that vanish at $0$ and $L$. The state $\psi$ is in that domain, but $\hat H\psi$ is a non-zero constant, which does not vanish at the walls and so is *not* in the domain. The symbol $\hat H(\hat H\psi)$ is therefore undefined, and blindly applying $-(\hbar^2/2m)\,d^2/dx^2$ to the constant computes something else. The self-adjoint operator $\hat H^2$ is defined through the spectral decomposition, $\hat H^2=\sum_nE_n^2\lvert n\rangle\langle n\rvert$, and $\psi$ is not in its domain either: $\sum_nE_n^4\lvert c_n\rvert^2\propto\sum n^2$ diverges. What exists is the expectation value $\sum_nE_n^2\lvert c_n\rvert^2=\lVert\hat H\psi\rVert^2$, which is (ii) and (iii). In Dirac notation the trap is that $\langle\psi\rvert\hat H^2\lvert\psi\rangle$ invites one to act twice to the right; the safe reading is $\langle\hat H\psi\vert\hat H\psi\rangle$, one factor acting each way.

A wave-physics reading of the same fact: the sine series of the constant $\hat H\psi$ converges to a square wave that jumps at the walls. Differentiating it twice term by term gives a divergent series representing derivatives of delta functions at $x=0$ and $x=L$; integrated against $\psi$, which vanishes linearly there, those boundary terms give exactly $30\hbar^4/m^2L^4$. Method (i) drops them.

**(d)** With $m=m_e$ and $L=1.00$ nm, $\hbar^2/m_eL^2=1.2208\times10^{-20}$ J $=0.07620$ eV. Then

$$
\langle E\rangle=5\times0.07620=0.381\ \text{eV},\qquad E_1=\frac{\pi^2}{2}\times0.07620=0.376\ \text{eV},\qquad\Delta E=\sqrt{30-25}\times0.07620=0.170\ \text{eV}.
$$

The uncertainty is large even though the state is 99.86 % ground state, because the small admixture of $n=3$ lies 3.0 eV higher ($E_3=9E_1=3.38$ eV) and the tail of the distribution, $\lvert c_n\rvert^2\propto n^{-6}$, is heavy enough to matter for the second moment and to make the fourth moment diverge.

---

## Problem 4

**(a)** For $p,p'>0$, $\delta(E-E')=\delta(p-p')\big/\lvert dE/dp\rvert=(m/p)\,\delta(p-p')$. Since $\langle{\pm p}\vert{\pm p'}\rangle=\delta(p-p')$ and $\langle{+p}\vert{-p'}\rangle=\delta(p+p')=0$ for positive arguments,

$$
\lvert E,\pm\rangle=\sqrt{\frac mp}\,\lvert{\pm p}\rangle,\qquad\langle x\vert E,\pm\rangle=\sqrt{\frac{m}{2\pi\hbar p}}\,e^{\pm ipx/\hbar}=\frac{1}{\sqrt{hv}}\,e^{\pm ipx/\hbar}.
$$

Units: $(\text{J s}\cdot\text{m s}^{-1})^{-1/2}=(\text{J m})^{-1/2}$, as required for $\int dE\,dx\,\lvert\langle x\vert E\rangle\rvert^2$ to be dimensionless. The density $\lvert\langle x\vert E,\pm\rangle\rvert^2=1/hv$ corresponds to a flux $v\times1/hv=1/h$: energy-normalised states carry the same particle flux per unit energy at every energy. This is why they are the natural basis for transmission problems (Modules 03 and 09), and it is the quantum form of normalising modes to unit energy flux.

**(b)** By (4.8) the number of states with $\lvert\mathbf{p}\rvert<p$ is the phase-space volume divided by $(2\pi\hbar)^3$:

$$
\mathcal{N}=\frac{V}{(2\pi\hbar)^3}\cdot\frac{4\pi}{3}p^3=\frac{Vp^3}{6\pi^2\hbar^3}=\frac{V(2mE)^{3/2}}{6\pi^2\hbar^3}.
$$

With $E=k_BT$ and $\lambda_{th}^3=(2\pi\hbar)^3/(2\pi mk_BT)^{3/2}$,

$$
\frac{\mathcal{N}(k_BT)}{V/\lambda_{th}^3}=\frac{(2mk_BT)^{3/2}}{6\pi^2\hbar^3}\cdot\frac{8\pi^3\hbar^3}{(2\pi mk_BT)^{3/2}}=\frac{8\pi^3}{6\pi^2\,\pi^{3/2}}=\frac{4}{3\sqrt\pi}=0.752 .
$$

**(c)** $m=4.652\times10^{-26}$ kg, $\lambda_{th}=1.904\times10^{-11}$ m, $V/\lambda_{th}^3=1.448\times10^{29}$, so

$$
\mathcal{N}(k_BT)=0.752\times1.448\times10^{29}=1.09\times10^{29}.
$$

Number of molecules: $N=PV/k_BT=101\,325\times10^{-3}/(1.380649\times10^{-23}\times300)=2.45\times10^{22}$. Mean occupation: $N/\mathcal{N}=2.2\times10^{-7}$. The density of states is $d\mathcal{N}/dE=\tfrac32\mathcal{N}/E$, so the mean level spacing near $k_BT$ is $\tfrac23k_BT/\mathcal{N}=\tfrac23\times0.02585\ \text{eV}/1.09\times10^{29}=1.6\times10^{-31}$ eV.

*Conclusion.* The translational spectrum is a continuum for every practical purpose (spacing $10^{-29}k_BT$), and the states are so sparsely occupied that the chance of two molecules competing for one state is negligible, so quantum statistics is irrelevant. Both tests of Section 8 say "classical", for different reasons.

---

## Problem 5

**(a)** For $n=1$ the claim is (5.14). Assume it for $n$. Using $[\hat A,\hat B\hat C]=[\hat A,\hat B]\hat C+\hat B[\hat A,\hat C]$,

$$
[\hat x,\hat p^{\,n+1}]=[\hat x,\hat p^{\,n}]\hat p+\hat p^{\,n}[\hat x,\hat p]=i\hbar n\hat p^{\,n-1}\hat p+i\hbar\hat p^{\,n}=i\hbar(n+1)\hat p^{\,n}.
$$

For $f(\hat p)=\sum_nf_n\hat p^{\,n}$, linearity gives $[\hat x,f(\hat p)]=i\hbar\sum_nnf_n\hat p^{\,n-1}=i\hbar f'(\hat p)$.

**(b)** Take $\hat A=ia\hat p/\hbar$, $\hat B=\hat x$ in (5.9). $[\hat A,\hat B]=(ia/\hbar)[\hat p,\hat x]=(ia/\hbar)(-i\hbar)=a$, a multiple of the identity, so all higher nested commutators vanish and $e^{ia\hat p/\hbar}\hat xe^{-ia\hat p/\hbar}=\hat x+a$.

Consistency with (5.5): let $\hat T=e^{-ia\hat p/\hbar}$, which shifts wavefunctions by $+a$. Then $\langle\hat T\psi\rvert\hat x\lvert\hat T\psi\rangle=\langle\psi\rvert\hat T^\dagger\hat x\hat T\lvert\psi\rangle=\langle\psi\rvert(\hat x+a)\lvert\psi\rangle=\langle x\rangle+a$: the mean position of the shifted state is larger by $a$, as it must be.

**(c)** $\hat D^\dagger=\tfrac12(\hat p^\dagger\hat x^\dagger+\hat x^\dagger\hat p^\dagger)=\tfrac12(\hat p\hat x+\hat x\hat p)=\hat D$. Commutators:

$$
[\hat x\hat p,\hat x]=\hat x[\hat p,\hat x]=-i\hbar\hat x,\quad[\hat p\hat x,\hat x]=[\hat p,\hat x]\hat x=-i\hbar\hat x\ \Rightarrow\ [\hat D,\hat x]=-i\hbar\hat x ;
$$

$$
[\hat x\hat p,\hat p]=[\hat x,\hat p]\hat p=i\hbar\hat p,\quad[\hat p\hat x,\hat p]=\hat p[\hat x,\hat p]=i\hbar\hat p\ \Rightarrow\ [\hat D,\hat p]=+i\hbar\hat p .
$$

Hadamard lemma with $\hat A=i\lambda\hat D/\hbar$: $[\hat A,\hat x]=(i\lambda/\hbar)(-i\hbar\hat x)=\lambda\hat x$, so the $k$-fold nested commutator is $\lambda^k\hat x$ and the series sums to $e^\lambda\hat x$. Likewise $[\hat A,\hat p]=-\lambda\hat p$ gives $e^{-\lambda}\hat p$. The product $\hat x\hat p$ and the commutator $[\hat x,\hat p]$ are unchanged: a dilation of position is compensated by a contraction of momentum, the operator form of the Fourier scaling theorem.

**(d)** In the position representation $\hat D=-\tfrac{i\hbar}{2}(x\partial_x+\partial_xx)=-i\hbar\,(x\partial_x+\tfrac12)$, so $e^{-i\lambda\hat D/\hbar}=e^{-\lambda/2}\,e^{-\lambda x\partial_x}$. The operator $x\partial_x=\partial/\partial(\ln x)$ generates translations in $\ln x$ (apply the argument of (5.5) to the variable $\ln\lvert x\rvert$ on each half-line), so $e^{-\lambda x\partial_x}\psi(x)=\psi(e^{-\lambda}x)$. Hence

$$
\big(e^{-i\lambda\hat D/\hbar}\psi\big)(x)=e^{-\lambda/2}\,\psi(e^{-\lambda}x).
$$

Unitarity: $\int e^{-\lambda}\lvert\psi(e^{-\lambda}x)\rvert^2dx=\int\lvert\psi(y)\rvert^2dy$ with $y=e^{-\lambda}x$. Consistency: the new wavefunction is the old one stretched by $e^{\lambda}$, so $\langle x\rangle\to e^\lambda\langle x\rangle$, which is the statement $\hat U^\dagger\hat x\hat U=e^\lambda\hat x$ with $\hat U=e^{-i\lambda\hat D/\hbar}$. The factor $e^{-\lambda/2}$, which came from the symmetric ordering in $\hat D$, is what keeps the norm fixed. This operator reappears as the squeeze operator in Module 04.

---

## Problem 6

**(a)** Let $\hat X=iq\hat x/\hbar$, $\hat Y=-ia\hat p/\hbar$. Then $[\hat X,\hat Y]=(iq/\hbar)(-ia/\hbar)[\hat x,\hat p]=(qa/\hbar^2)(i\hbar)=iqa/\hbar$, a number, so (5.11) applies: $e^{\hat X}e^{\hat Y}=e^{\hat X+\hat Y+iqa/2\hbar}$, i.e.

$$
e^{i(q\hat x-a\hat p)/\hbar}=e^{-iqa/2\hbar}\,e^{iq\hat x/\hbar}\,e^{-ia\hat p/\hbar}.
$$

**(b)** In the position representation, using (4.6), $\langle x\rvert e^{ik\hat x}\lvert p\rangle=e^{ikx}\,e^{ipx/\hbar}/\sqrt{2\pi\hbar}=e^{i(p+\hbar k)x/\hbar}/\sqrt{2\pi\hbar}=\langle x\vert p+\hbar k\rangle$ for all $x$, so $e^{ik\hat x}\lvert p\rangle=\lvert p+\hbar k\rangle$. (Equivalently, by Problem 5(a) with $x\leftrightarrow p$, $e^{-ik\hat x}\hat pe^{ik\hat x}=\hat p+\hbar k$.)

Numbers: $k=2\pi/780.241\ \text{nm}=8.0529\times10^6$ rad/m and $m=86.909\times1.66054\times10^{-27}=1.4432\times10^{-25}$ kg, so

$$
v_r=\frac{\hbar k}{m}=\frac{1.05457\times10^{-34}\times8.0529\times10^{6}}{1.4432\times10^{-25}}=5.88\ \text{mm/s},\qquad\frac{\hbar k_{\rm eff}}{m}=2v_r=11.8\ \text{mm/s}.
$$

**(c)** From (5.17), $\hat T(a)\hat B(q)=e^{-iaq/\hbar}\hat B(q)\hat T(a)$. Therefore

$$
\hat T^\dagger\hat B^\dagger\,\hat T\hat B=e^{-iaq/\hbar}\,\hat T^\dagger\hat B^\dagger\hat B\hat T=e^{-iaq/\hbar}\,\mathbb{1}.
$$

Going around a rectangle in phase space (boost, translate, un-boost, un-translate) returns every state to itself multiplied by a phase equal to minus the enclosed area $aq$ over $\hbar$. With $q=\hbar k_{\rm eff}$ the phase is $-k_{\rm eff}a$, and it reaches $2\pi$ in magnitude for

$$
a=\frac{2\pi}{k_{\rm eff}}=\frac{\lambda}{2}=390\ \text{nm}.
$$

For the gravimeter, $a=gT^2=9.81\times(0.100)^2=9.81$ cm and $k_{\rm eff}=1.6106\times10^7$ rad/m, so the phase is $k_{\rm eff}gT^2=1.58\times10^6$ rad. A phase resolution of 1 mrad corresponds to

$$
\delta g=\frac{10^{-3}}{k_{\rm eff}T^2}=\frac{10^{-3}}{1.6106\times10^{5}}=6.2\times10^{-9}\ \text{m s}^{-2},\qquad\frac{\delta g}{g}=6.3\times10^{-10}.
$$

The atom's position is being read against a ruler of period 390 nm; the large lever arm $k_{\rm eff}T^2$ is what makes atom interferometers competitive absolute gravimeters (Module 17).

**(d)** With $[\hat p,V(\hat x)]=-i\hbar V'(\hat x)$,

$$
[\hat T,\hat V]=\frac{1}{2m}\big(\hat p[\hat p,\hat V]+[\hat p,\hat V]\hat p\big)=-\frac{i\hbar}{2m}\big(\hat pV'+V'\hat p\big).
$$

Then, using $[\hat V,\hat p]=+i\hbar V'$ and the fact that $\hat V$ commutes with $V'$,

$$
[\hat V,[\hat T,\hat V]]=-\frac{i\hbar}{2m}\big([\hat V,\hat p]V'+V'[\hat V,\hat p]\big)=-\frac{i\hbar}{2m}\cdot2i\hbar\,V'^2=\frac{\hbar^2}{m}\,\big(V'(\hat x)\big)^2 .
$$

This is $\hbar^2F^2/m$ with $F=-V'$ the classical force: a multiplication operator, positive, largest where the force is largest. In (5.13b) with $\hat A=-i\hat T\Delta t/\hbar$ and $\hat B=-i\hat V\Delta t/\hbar$ per step, the error terms are of order $\Delta t^3$ times $[\hat T,[\hat T,\hat V]]$ and $[\hat V,[\hat T,\hat V]]$. The second is concentrated where $\lvert F\rvert$ is large; the first, $[\hat T,[\hat T,\hat V]]=-(\hbar^2/4m^2)(\hat p^2V''+2\hat pV''\hat p+V''\hat p^2)$, is large where the curvature $V''$ is large and for high-momentum components. So the splitting is least accurate at steep walls and sharp features of the potential, and for fast particles: exactly where split-step migration struggles (strong lateral velocity contrasts and steep propagation angles).

---

## Problem 7

**(a)** $\hat a\hat a^\dagger=\sum_{n\ge1}n\,\lvert n-1\rangle\langle n-1\rvert=\sum_{n\ge0}(n+1)\lvert n\rangle\langle n\rvert$ and $\hat a^\dagger\hat a=\sum_{n\ge1}n\,\lvert n\rangle\langle n\rvert$, so $[\hat a,\hat a^\dagger]=\sum_{n\ge0}\lvert n\rangle\langle n\rvert=\mathbb{1}$. Then

$$
[\hat x,\hat p]=\frac{\ell}{\sqrt2}\cdot\frac{-i\hbar}{\ell\sqrt2}\,[\hat a+\hat a^\dagger,\hat a-\hat a^\dagger]=-\frac{i\hbar}{2}\big(-[\hat a,\hat a^\dagger]+[\hat a^\dagger,\hat a]\big)=i\hbar\,[\hat a,\hat a^\dagger]=i\hbar .
$$

**(b)** In the truncated space the sums stop: $aa^\dagger=\sum_{n=1}^{N-1}n\,\lvert n-1\rangle\langle n-1\rvert=\operatorname{diag}(1,2,\dots,N-1,0)$, because there is no state $\lvert N\rangle$ for $a^\dagger$ to raise $\lvert N-1\rangle$ into; and $a^\dagger a=\operatorname{diag}(0,1,\dots,N-1)$. Hence

$$
[a,a^\dagger]=\operatorname{diag}(1,1,\dots,1,-(N-1))=\mathbb{1}_N-N\lvert N-1\rangle\langle N-1\rvert ,
$$

and by the algebra of (a), $[X,P]=i\hbar\operatorname{diag}(1,\dots,1,-(N-1))$. Trace: $(N-1)\cdot1-(N-1)=0$, as (5.15) demands. Script 1 confirms this for $N=40$.

**(c)** $\hat x\hat p=-\tfrac{i\hbar}{2}(\hat a+\hat a^\dagger)(\hat a-\hat a^\dagger)=-\tfrac{i\hbar}{2}(\hat a^2-\hat a\hat a^\dagger+\hat a^\dagger\hat a-\hat a^{\dagger2})$. Only the middle terms have diagonal elements: $\langle n\rvert\hat x\hat p\lvert n\rangle=-\tfrac{i\hbar}{2}(-(n+1)+n)=+\tfrac{i\hbar}{2}$. Similarly $\langle n\rvert\hat p\hat x\lvert n\rangle=-\tfrac{i\hbar}{2}((n+1)-n)=-\tfrac{i\hbar}{2}$.

So "$\operatorname{Tr}(\hat x\hat p)$" is $\sum_n i\hbar/2$ and "$\operatorname{Tr}(\hat p\hat x)$" is $-\sum_ni\hbar/2$: both diverge. Cyclicity of the trace, $\operatorname{Tr}(AB)=\operatorname{Tr}(BA)$, is a theorem only when the traces exist (for trace-class operators), and its proof by exchanging the order of a double sum fails here. The difference, taken term by term, is $i\hbar$ per basis state, exactly what $[\hat x,\hat p]=i\hbar$ says. The truncation makes the sums finite, at the cost of pushing the whole discrepancy into the last state.

---

## Problem 8

**(a)** By (6.3),

$$
\sigma_z\otimes\mathbb{1}=\begin{pmatrix}1&0&0&0\\0&1&0&0\\0&0&-1&0\\0&0&0&-1\end{pmatrix},\qquad\mathbb{1}\otimes\sigma_x=\begin{pmatrix}0&1&0&0\\1&0&0&0\\0&0&0&1\\0&0&1&0\end{pmatrix}.
$$

Both products equal $\sigma_z\otimes\sigma_x=\begin{pmatrix}0&1&0&0\\1&0&0&0\\0&0&0&-1\\0&0&-1&0\end{pmatrix}$, since $(\sigma_z\otimes\mathbb{1})(\mathbb{1}\otimes\sigma_x)=\sigma_z\otimes\sigma_x=(\mathbb{1}\otimes\sigma_x)(\sigma_z\otimes\mathbb{1})$: they commute. And

$$
(\sigma_x\otimes\sigma_x)(\sigma_z\otimes\sigma_z)=(\sigma_x\sigma_z)\otimes(\sigma_x\sigma_z)=(-i\sigma_y)\otimes(-i\sigma_y)=-\,\sigma_y\otimes\sigma_y ,
$$

using $\sigma_x\sigma_z=\begin{pmatrix}0&-1\\1&0\end{pmatrix}=-i\sigma_y$. Note that $\sigma_x\otimes\sigma_x$ and $\sigma_z\otimes\sigma_z$ commute (the two minus signs from $\sigma_z\sigma_x=-\sigma_x\sigma_z$ cancel), although $\sigma_x$ and $\sigma_z$ do not: a fact used heavily in Modules 13 and 16.

**(b)** If $c_{mn}=a_mb_n$ then $\det c=a_0b_0a_1b_1-a_0b_1a_1b_0=0$. Conversely, if a $2\times2$ matrix has zero determinant its rank is at most one, so its rows are proportional and it can be written $c_{mn}=a_mb_n$. (For general dimensions the criterion is rank one.)

- $\lvert\Psi_1\rangle$: $c=\tfrac12\begin{pmatrix}1&1\\1&1\end{pmatrix}$, $\det c=0$. Product: $\tfrac1{\sqrt2}(\lvert0\rangle+\lvert1\rangle)\otimes\tfrac1{\sqrt2}(\lvert0\rangle+\lvert1\rangle)$.
- $\lvert\Psi_2\rangle$: $c=\tfrac1{\sqrt2}\begin{pmatrix}1&0\\0&1\end{pmatrix}$, $\det c=\tfrac12\ne0$. Entangled.
- $\lvert\Psi_3\rangle$: $c=\tfrac12\begin{pmatrix}1&1\\1&-1\end{pmatrix}$, $\det c=-\tfrac12\ne0$. Entangled, although every coefficient has the same modulus as in the product state $\lvert\Psi_1\rangle$: entanglement can sit entirely in a relative sign.

**(c)** $\ln\Psi=\ln\mathcal{N}-(x_1^2+x_2^2)/4\sigma^2-\kappa x_1x_2$. A nowhere-vanishing function is a product $f(x_1)g(x_2)$ if and only if its logarithm is a sum of a function of $x_1$ and a function of $x_2$, i.e. $\partial^2\ln\Psi/\partial x_1\partial x_2=0$. Here that derivative is $-\kappa$, so $\Psi$ is a product if and only if $\kappa=0$.

The probability density is $\lvert\Psi\rvert^2\propto\exp(-\tfrac12\mathbf{x}^{\mathsf T}A\mathbf{x})$ with

$$
A=\begin{pmatrix}1/\sigma^2&2\kappa\\2\kappa&1/\sigma^2\end{pmatrix},\qquad A^{-1}=\frac{1}{\sigma^{-4}-4\kappa^2}\begin{pmatrix}1/\sigma^2&-2\kappa\\-2\kappa&1/\sigma^2\end{pmatrix},
$$

positive definite for $\lvert\kappa\rvert<1/2\sigma^2$. By (7.5),

$$
\langle x_1x_2\rangle=(A^{-1})_{12}=-\frac{2\kappa\,\sigma^4}{1-4\kappa^2\sigma^4}.
$$

Positive $\kappa$ anticorrelates the positions. (For a pure state a correlated position density always implies a non-product state. The converse fails: the non-separability can sit in the phase of $\Psi$ and show up only in other observables.)

**(d)** $2^N\times16$ bytes: $N=30$: $1.72\times10^{10}$ bytes $=17$ GB (a laptop or workstation). $N=40$: $1.76\times10^{13}$ bytes $=17.6$ TB (a large cluster). $N=50$: $1.80\times10^{16}$ bytes $=18$ PB, more than the main memory of any computer existing in 2026. (The largest full state-vector simulation reported so far, 50 qubits on the JUPITER exascale machine in 2025, fitted only by compressing each amplitude to 2 bytes, about 2 PB in all; De Raedt et al., arXiv:2511.03359.) Each added qubit doubles the requirement.

---

## Problem 9

**(a)** Differentiate $I(a)=\int e^{-ax^2}dx=\sqrt\pi\,a^{-1/2}$:

$$
\int x^2e^{-ax^2}dx=-\frac{dI}{da}=\frac{\sqrt\pi}{2}a^{-3/2},\qquad\int x^4e^{-ax^2}dx=\frac{d^2I}{da^2}=\frac{3\sqrt\pi}{4}a^{-5/2}.
$$

Dividing by $I$: $\langle x^2\rangle=1/2a$, $\langle x^4\rangle=3/4a^2=3\langle x^2\rangle^2$. The factor 3 is the number of ways of pairing four objects: Wick's theorem in its simplest instance.

**(b)** Write $\beta=m/2\hbar$. The integrand is $\dfrac{m}{2\pi i\hbar\sqrt{t_1t_2}}\exp\{i\beta[(x-y)^2/t_1+(y-x')^2/t_2]\}$ and the exponent, as a function of $y$, is $-ay^2+by+c$ with

$$
a=-i\beta\,\frac{t_1+t_2}{t_1t_2},\qquad b=-2i\beta\Big(\frac{x}{t_1}+\frac{x'}{t_2}\Big),\qquad c=i\beta\Big(\frac{x^2}{t_1}+\frac{x'^2}{t_2}\Big).
$$

Here $\operatorname{Re}a=0$: this is a Fresnel integral, (7.3) taken on the boundary of its domain as in (7.4). It converges conditionally, and is defined by giving $m$ (or $1/t$) a small positive imaginary part, which makes $\operatorname{Re}a>0$, and taking the limit. Then

$$
\sqrt{\frac\pi a}=\sqrt{\frac{2\pi i\hbar\,t_1t_2}{m(t_1+t_2)}},\qquad\frac{b^2}{4a}=\frac{-4\beta^2(x/t_1+x'/t_2)^2}{-4i\beta(t_1+t_2)/t_1t_2}=-i\beta\,\frac{(xt_2+x't_1)^2}{t_1t_2(t_1+t_2)} .
$$

Adding $c$:

$$
c+\frac{b^2}{4a}=i\beta\,\frac{(x^2t_2+x'^2t_1)(t_1+t_2)-(xt_2+x't_1)^2}{t_1t_2(t_1+t_2)}=i\beta\,\frac{t_1t_2(x-x')^2}{t_1t_2(t_1+t_2)}=\frac{im(x-x')^2}{2\hbar(t_1+t_2)} .
$$

The prefactor is $\dfrac{m}{2\pi i\hbar\sqrt{t_1t_2}}\sqrt{\dfrac{2\pi i\hbar t_1t_2}{m(t_1+t_2)}}=\sqrt{\dfrac{m}{2\pi i\hbar(t_1+t_2)}}$. Together these are $K(x-x',t_1+t_2)$. The composition law is the kernel form of $\hat U(t_1)\hat U(t_2)=\hat U(t_1+t_2)$; iterating it $N$ times is the starting point of the path integral (Module 12), and in optics it is the statement that two successive Fresnel propagations equal one.

**(c)** $\tau=2m\sigma^2/\hbar$, $\sigma_v=\hbar/2m\sigma$, $\sigma(t)=\sigma\sqrt{1+(t/\tau)^2}$, and for $t\gg\tau$, $\sigma(t)\approx\sigma_vt$. The sphere has mass $m=\rho\pi d^3/6=2200\times\pi\times(10^{-7})^3/6=1.152\times10^{-18}$ kg.

| Object | $m$ (kg) | $\sigma$ | $\tau$ | $\sigma_v$ | $\sigma(1\ \text{ms})$ | $\sigma(1\ \text{s})$ |
|---|---|---|---|---|---|---|
| electron | $9.109\times10^{-31}$ | 1.0 nm | 17.3 fs | 57.9 km/s | 57.9 m | 57.9 km |
| $^{87}$Rb | $1.443\times10^{-25}$ | 1.0 μm | 2.74 ms | 0.365 mm/s | 1.06 μm | 0.365 mm |
| silica sphere | $1.152\times10^{-18}$ | 3.0 pm | 0.197 μs | 15.3 μm/s | 15.3 nm | 15.3 μm |

*Interpretation.* A free electron localised to a nanometre delocalises over macroscopic distances almost instantly; electrons stay localised only when something confines them. A cold atom spreads on laboratory time scales, which is what atom interferometry exploits. The nanosphere is the instructive case: its wave packet would spread from picometres to 15 μm in one second of undisturbed free fall, more than a hundred times its own diameter. Nothing in the Schrödinger equation prevents this; what prevents it in practice is that gas collisions and scattered photons localise the sphere long before (Module 14). The spreading rate $\sigma_v=\hbar/2m\sigma$ is just the bandwidth theorem.

---

## Problem 10

**(a)** $E=k_BT=4.142\times10^{-21}$ J $=25.85$ meV.

$$
\lambda=\frac{h}{\sqrt{2m_nE}}=\frac{6.6261\times10^{-34}}{\sqrt{2\times1.67493\times10^{-27}\times4.142\times10^{-21}}}=1.78\ \text{Å},\qquad v=\sqrt{\frac{2E}{m_n}}=2.22\ \text{km/s}.
$$

Bragg: $\sin\theta=\lambda/2d=1.779/5.64=0.315$, $\theta=18.4^\circ$. Thermal neutrons have wavelengths matched to interatomic spacings, which is why reactors are sources for crystallography. (The thermal de Broglie wavelength as defined in (8.3) is 1.00 Å at 300 K; it differs from $h/\sqrt{2mk_BT}$ by the factor $1/\sqrt\pi$.)

**(b)** With $n=\rho/m$ and (8.3):

| Liquid | $T$ (K) | $n$ ($\text{m}^{-3}$) | $\lambda_{th}$ (Å) | $n^{-1/3}$ (Å) | $n\lambda_{th}^3$ |
|---|---|---|---|---|---|
| $^4$He | 4.22 | $1.88\times10^{28}$ | 4.25 | 3.76 | 1.44 |
| Ne | 27.1 | $3.60\times10^{28}$ | 0.747 | 3.03 | 0.0150 |
| Ar | 87.3 | $2.10\times10^{28}$ | 0.296 | 3.62 | $5.4\times10^{-4}$ |

**(c)** Only helium has a thermal wavelength exceeding the interatomic spacing; neon is marginal ($\lambda_{th}$ a quarter of the spacing, with measurable quantum corrections to its thermodynamics) and argon is classical. "Cold" is not the criterion: what matters is the combination $mT$ at the temperature where the substance is still a liquid. Helium is quantum because it is light *and* its interatomic attraction is so weak that it remains liquid at 4 K, where a heavier or more strongly bound substance would long since have frozen into a lattice with atoms localised to much less than the spacing. For the same reason helium does not freeze at all under its own vapour pressure: the zero-point kinetic energy of confining an atom to a lattice site exceeds the binding energy gained.

---

## Problem 11

**(a)** $hf$, $hf/k_B$ and $\bar n=1/(e^{hf/k_BT}-1)$:

| Oscillator | $f$ | $hf$ (eV) | $hf/k_B$ (K) | $T$ (K) | $hf/k_BT$ | $\bar n$ |
|---|---|---|---|---|---|---|
| Earth, $_0S_0$ | 0.814 mHz | $3.37\times10^{-18}$ | $3.9\times10^{-14}$ | 3000 | $1.3\times10^{-17}$ | $7.7\times10^{16}$ |
| pendulum | 1.00 Hz | $4.14\times10^{-15}$ | $4.8\times10^{-11}$ | 300 | $1.6\times10^{-13}$ | $6.3\times10^{12}$ |
| quartz fork | 32 768 Hz | $1.36\times10^{-10}$ | $1.6\times10^{-6}$ | 300 | $5.2\times10^{-9}$ | $1.9\times10^{8}$ |
| microwave resonator | 6.0 GHz | $2.48\times10^{-5}$ | 0.288 | 0.025 | 11.5 | $1.0\times10^{-5}$ |
| CO$_2$ bend | 20.0 THz | 0.0827 | 960 | 300 | 3.20 | 0.043 |
| CO$_2$ bend | 20.0 THz | 0.0827 | 960 | 220 | 4.36 | 0.013 |

(For the CO$_2$ mode $f=c\tilde\nu=2.998\times10^{10}\ \text{cm/s}\times667\ \text{cm}^{-1}=2.00\times10^{13}$ Hz.)

**(b)** The first three are deep in the classical regime. The microwave resonator has ground-state probability $1-e^{-11.5}=0.99999$: it is in its quantum ground state simply by being cold, because its frequency was chosen so that $hf/k_B=0.29$ K exceeds the 25 mK of a dilution refrigerator by an order of magnitude. (The experiment reported a measured upper bound $\bar n<0.07$, limited by the measurement rather than by the Boltzmann factor.) To reach the ground state of the 1 Hz pendulum the same way would need $T\lesssim10^{-10}$ K, which is why low-frequency oscillators are instead cooled by measurement and feedback. The CO$_2$ bending mode is mostly in its ground state but has a thermally excited fraction of a few per cent that depends steeply on temperature between 220 and 300 K; that temperature dependence of the 15 μm band matters for radiative transfer in the atmosphere.

**(c)** $E_n=n^2\pi^2\hbar^2/2m^*L^2$ with $m^*=0.067m_e$, $L=10.0$ nm:

$$
E_1=\frac{\pi^2(1.05457\times10^{-34})^2}{2\times0.067\times9.1094\times10^{-31}\times(10^{-8})^2}=8.99\times10^{-21}\ \text{J}=56.1\ \text{meV},\qquad E_2-E_1=3E_1=168\ \text{meV}.
$$

At 300 K, $k_BT=25.9$ meV, so $(E_2-E_1)/k_BT=6.5$ and the Boltzmann factor for the second subband is $1.5\times10^{-3}$: the motion across the well is frozen into its ground state at room temperature, and the electrons form a two-dimensional gas. A photon with energy 168 meV has wavelength $hc/E=7.4$ μm, in the mid-infrared; transitions between such subbands are the basis of quantum-well infrared detectors and quantum cascade lasers. The small effective mass is essential: for a free electron in the same well $E_1$ would be only 3.8 meV.

---

## Problem 12

The code below extends script 1 (same constants and grid conventions).

```python
import numpy as np
from scipy import constants as const
from scipy.linalg import eigh

hbar, m_e, eV = const.hbar, const.m_e, const.e   # [J s], [kg], [J]

# ---------- (a) five-point Laplacian on the oscillator of script 1 ----------
omega = 0.1 * eV / hbar                 # oscillator frequency [rad/s]
ell = np.sqrt(hbar / (m_e * omega))     # oscillator length [m]
L = 24 * ell                            # box length [m]

def kinetic_fd4(N, h):
    """Fourth-order kinetic energy matrix [J] on a periodic grid of spacing h [m]."""
    j = np.arange(N)
    D2 = np.zeros((N, N))
    D2[j, j] = -30 / 12
    for s, c in ((1, 16 / 12), (2, -1 / 12)):
        D2[j, (j + s) % N] = c
        D2[j, (j - s) % N] = c
    return -hbar**2 / (2 * m_e) * D2 / h**2

exact = 0.1 * eV * (np.arange(6) + 0.5)
hs, errs = [], []
for N in (64, 96, 128, 192, 256):
    h = L / N
    x = -L / 2 + h * np.arange(N)
    E = eigh(kinetic_fd4(N, h) + np.diag(0.5 * m_e * omega**2 * x**2), eigvals_only=True)[:6]
    hs.append(h); errs.append(np.abs(E - exact).max() / (0.1 * eV))
print("order:", np.polyfit(np.log(hs[1:]), np.log(errs[1:]), 1)[0])

# ---------- (b), (c) Poschl-Teller well, Fourier spectral ----------
a = 1e-9                                # width parameter [m]
E0 = hbar**2 / (2 * m_e * a**2)         # energy unit hbar^2/(2 m a^2) [J]
lam = 2.5
V0 = lam * (lam + 1) * E0               # well depth [J]

def spectral_T(N, h):
    k = 2 * np.pi * np.fft.fftfreq(N, d=h)
    F = np.fft.fft(np.eye(N), axis=0) / np.sqrt(N)
    return (F.conj().T @ np.diag((hbar * k)**2 / (2 * m_e)) @ F).real

for Lbox, N in ((40e-9, 512), (80e-9, 1024), (160e-9, 2048)):
    h = Lbox / N
    x = -Lbox / 2 + h * np.arange(N)
    E = eigh(spectral_T(N, h) + np.diag(-V0 / np.cosh(x / a)**2), eigvals_only=True)
    print(Lbox, E[E < 0] / eV * 1e3)
    for Emax in (0.050 * eV, 0.200 * eV):
        print("   ", np.sum((E > 0) & (E < Emax)), Lbox * np.sqrt(2 * m_e * Emax) / (np.pi * hbar))
```

**(a)** The symbol of the five-point stencil is $-[30-32\cos kh+2\cos2kh]/12h^2=-k^2+h^4k^6/90+O(h^6k^8)$, so the kinetic energy is $\hbar^2k^2/2m$ reduced by $\hbar^2h^4k^6/180m$. To first order the level shift is

$$
\delta E_n=-\frac{h^4}{180\,m\hbar^4}\langle n\rvert\hat p^{\,6}\lvert n\rangle=-\frac{h^4}{180\,\ell^4}\cdot\frac58(4n^3+6n^2+8n+3)\,\hbar\omega ,
$$

using $\hbar^2/m\ell^2=\hbar\omega$. Measured maximum errors of $E_0\dots E_5$ in units of $\hbar\omega$:

| $N$ | $h/\ell$ | error |
|---|---|---|
| 64 | 0.375 | $4.3\times10^{-2}$ |
| 96 | 0.250 | $8.9\times10^{-3}$ |
| 128 | 0.1875 | $2.9\times10^{-3}$ |
| 192 | 0.125 | $5.8\times10^{-4}$ |
| 256 | 0.09375 | $1.84\times10^{-4}$ |

The fitted order is 3.96. For $n=5$ and $h/\ell=0.09375$ the prediction is $(0.09375)^4/180\times\tfrac58\times693=1.86\times10^{-4}$, against $1.84\times10^{-4}$ measured. The three-point stencil at the same $N$ has error $1.7\times10^{-2}$.

For the first derivative, $P_{jk}=-i\hbar D_{jk}$ with $D_{j,j\pm1}=\pm8/12h$, $D_{j,j\pm2}=\mp1/12h$. Since $X$ is diagonal, $[X,P]_{jk}=(x_j-x_k)P_{jk}$, and $x_j-x_{j\pm s}=\mp sh$, so in the interior

$$
\frac{[X,P]_{j,j\pm1}}{i\hbar}=\frac{8}{12}=\frac23,\qquad\frac{[X,P]_{j,j\pm2}}{i\hbar}=-\frac{2}{12}=-\frac16,\qquad\frac{[X,P]_{jj}}{i\hbar}=0 .
$$

That is, $[X,P]/i\hbar$ is the weighted average $\big[4(f_{j+1}+f_{j-1})-(f_{j+2}+f_{j-2})\big]/6=f_j-\tfrac{h^4}{6}f_j''''+O(h^6)$: the identity to fourth order on smooth vectors, with a zero diagonal and (including the wrap-around elements) zero trace. The numerical matrix confirms the four values. On the unit Gaussian of width $\ell$ at $h/\ell=0.375$ the measured $\lVert Cg-g\rVert=7.6\times10^{-3}$, against the leading-order estimate $(h^4/6)\lVert g''''\rVert=(h^4/6)\sqrt{105}/4\ell^4=8.4\times10^{-3}$. The pattern is general: a stencil of order $2r$ gives a commutator that is the identity to order $h^{2r}$ on resolved vectors, and the spectral derivative is the $r\to\infty$ limit.

**(b)** $\hbar^2/2m_ea^2=38.10$ meV, so $V_0=8.75\times38.10=333.4$ meV and the formula gives $E_n=-38.10\,(2.5-n)^2$ meV:

| $n$ | exact (meV) | spectral, $L=40$ nm, $N=512$ (meV) |
|---|---|---|
| 0 | $-238.1239$ | $-238.1239$ |
| 1 | $-85.7246$ | $-85.7246$ |
| 2 | $-9.5250$ | $-9.5250$ |

Agreement is to better than $10^{-7}$ meV for $n=0,1$ and to $3\times10^{-7}$ meV for $n=2$ at $L=40$ nm. The weakly bound state is the one sensitive to the box: its wavefunction decays as $e^{-\kappa\lvert x\rvert}$ with $\kappa=(\lambda-n)/a=0.5\ \text{nm}^{-1}$, so at the box edge $\lvert x\rvert=20$ nm it has fallen to $e^{-10}$, and the overlap with its periodic images shifts the energy by an amount of order $e^{-\kappa L}\approx2\times10^{-9}$ times the well depth, a few $10^{-7}$ meV as observed. For $L=80$ nm the residual is below the eight digits printed.

**(c)** Counts of positive-energy eigenvalues:

| $L$ (nm) | $0<E<50$ meV | $(L/\pi\hbar)\sqrt{2mE}$ | $0<E<200$ meV | $(L/\pi\hbar)\sqrt{2mE}$ |
|---|---|---|---|---|
| 40 | 14 | 14.6 | 28 | 29.2 |
| 80 | 28 | 29.2 | 56 | 58.3 |
| 160 | 56 | 58.3 | 114 | 116.7 |

*Interpretation.* The free-particle estimate follows from (4.8): states with $\lvert p\rvert<\sqrt{2mE}$ number $(L/2\pi\hbar)\times2\sqrt{2mE}$. The count is proportional to $L$ at fixed $E$: the "continuum" of a finite box is a set of discrete levels whose spacing shrinks as $1/L$, and sums over them become integrals with the measure $L\,dp/2\pi\hbar$, exactly as Section 4.3 states. The lowest positive levels move down as $1/L^2$ (0.33, 0.07, 0.016 meV for the three boxes), so no gap separates them from $E=0$ in the limit.

The counts fall short of the free-particle value by one to three states, a deficit that does not grow with $L$. The total number of states of the $N\times N$ matrix is fixed, and the well has pulled three states out of the continuum to make the three bound states; the continuum is depleted by a number of order the number of bound states. In scattering language the density of continuum states is changed by $(1/\pi)\,d\delta/dE$, where $\delta(E)$ is the scattering phase shift, and the integrated change equals minus the number of bound states. This is Levinson's theorem, proved in Module 09; here it is visible in a table of eigenvalue counts. (The count fluctuates by about one because it is an integer compared with a smooth function, and because the phase shifts have not fully decayed at 200 meV.)

---

## Problem 13

**(a)** Write the exact step as $e^{\Delta t\,\hat L}$ with $\hat L=-i(\hat T+\hat V)/\hbar$. The Strang step is symmetric in time, $S_2(\Delta t)S_2(-\Delta t)=\mathbb{1}$, so its BCH exponent is odd in $\Delta t$; this is the reason (5.13b) has no term of order $1/n$, and it means

$$
S_2(\Delta t)=\exp\big(\Delta t\,\hat L+\Delta t^3\hat E_3+\Delta t^5\hat E_5+\cdots\big),
$$

where $\hat E_3$ is the double-commutator combination in (5.13b). The composition $S_2(w_1\Delta t)S_2(w_0\Delta t)S_2(w_1\Delta t)$ has the palindromic form $e^{\hat X}e^{\hat Y}e^{\hat X}$, whose BCH exponent is $2\hat X+\hat Y$ plus double and higher nested commutators, with no single-commutator term (the same symmetry argument). Here $\hat X$ and $\hat Y$ are both $\Delta t\,\hat L\times$(number) plus $O(\Delta t^3)$, so the leading parts commute and the double commutators are $O(\Delta t^5)$. The exponent is therefore

$$
(2w_1+w_0)\,\Delta t\,\hat L+(2w_1^3+w_0^3)\,\Delta t^3\,\hat E_3+O(\Delta t^5).
$$

Requiring $2w_1+w_0=1$ (consistency) and $2w_1^3+w_0^3=0$ (cancellation) gives $w_0=-2^{1/3}w_1$ and $w_1=1/(2-2^{1/3})=1.3512$, $w_0=-1.7024$. The local error is $O(\Delta t^5)$ and the global error $O(\Delta t^4)$.

**(b)** Using `strang_step` built from the arrays of script 3:

```python
w1 = 1 / (2 - 2**(1 / 3)); w0 = 1 - 2 * w1

def strang_step(psi, dt):
    half = np.exp(-1j * V_x * dt / (2 * hbar))
    return half * np.fft.ifft(np.exp(-1j * T_k * dt / hbar) * np.fft.fft(half * psi))

def yoshida_step(psi, dt):
    return strang_step(strang_step(strang_step(psi, w1 * dt), w0 * dt), w1 * dt)
```

Errors $\lVert\psi_{\rm split}-\psi_{\rm exact}\rVert$ after 0.3 periods (12.4 fs) with $n$ steps:

| $n$ | Strang | Yoshida |
|---|---|---|
| 10 | $1.30\times10^{-2}$ | $4.95\times10^{-4}$ |
| 20 | $3.23\times10^{-3}$ | $3.08\times10^{-5}$ |
| 40 | $8.07\times10^{-4}$ | $1.92\times10^{-6}$ |
| 80 | $2.02\times10^{-4}$ | $1.20\times10^{-7}$ |
| 160 | $5.04\times10^{-5}$ | $7.50\times10^{-9}$ |
| 320 | $1.26\times10^{-5}$ | $4.69\times10^{-10}$ |

Fitted exponents: $-2.00$ and $-4.00$. Each halving of the step reduces the Yoshida error by 16.

**(c)** Strang: error $\approx1.29/n^2$, so $10^{-8}$ needs $n\approx1.1\times10^4$ steps, one FFT pair each (adjacent half-steps of the potential can be merged): about 11 000 FFT pairs. Yoshida: error $\approx4.9/n^4$, so $n\approx149$ steps, three FFT pairs each: about 450 FFT pairs, confirmed by a run with $n=149$ (error $9.97\times10^{-9}$). The fourth-order method is some 25 times cheaper at this accuracy, and the advantage grows as the tolerance tightens; at loose tolerances ($10^{-2}$) the two cost about the same.

**(d)** A negative weight means a sub-step backwards in time. For the Schrödinger equation every factor $e^{\mp i\hat Tw\Delta t/\hbar}$ is unitary for either sign of $w$, so backward steps are as stable as forward ones; they merely enlarge the error constant, since the sub-steps ($1.35\Delta t$, $-1.70\Delta t$) are longer than $\Delta t$. For the heat equation, or for imaginary-time evolution $e^{-\hat H\tau/\hbar}$, the kinetic factor for a negative sub-step is $e^{+\lvert w\rvert\Delta\tau\,\hbar k^2/2m}$, which amplifies every Fourier component by an amount growing exponentially with $k^2$: the backward heat equation, which is ill-posed. Rounding noise at the Nyquist wavenumber is amplified without bound. This is not a defect of these particular weights: it is a theorem (Sheng 1989; Suzuki 1991) that any splitting into exponentials of $\hat T$ and $\hat V$ of order higher than two with real coefficients must contain negative ones. The ways out are complex coefficients with positive real parts, or enlarging the set of exponentials to include the double commutator $[\hat V,[\hat T,\hat V]]=\hbar^2V'^2/m$ of Problem 6(d), which is a function of $x$ and therefore as cheap to exponentiate as $\hat V$ itself.

---

## Problem 14

**(a)** $\lvert x_0\rangle$ is a generalised eigenvector, a distribution, not an element of the Hilbert space; its "norm" $\langle x_0\vert x_0\rangle=\delta(0)$ is undefined, not 1. No preparation produces it: it would have a completely undetermined momentum and infinite mean kinetic energy. A particle "located at $x_0$" is described by a normalised wave packet $\psi(x)$ concentrated near $x_0$ with some finite width, and the correct statements are $\langle x\vert x'\rangle=\delta(x-x')$ and $\int\lvert\psi\rvert^2dx=1$. The kets $\lvert x\rangle$ are a basis in the sense of (4.4): $\lvert\langle x\vert\psi\rangle\rvert^2dx$ is the probability of finding the particle in $dx$. They also carry units ($\text{m}^{-1/2}$), which a normalised state does not.

**(b)** The trace of an operator on an infinite-dimensional space exists only for a restricted class (trace-class operators), and $\operatorname{Tr}(AB)=\operatorname{Tr}(BA)$ is guaranteed only when the traces involved exist. Neither $\hat x\hat p$ nor $\hat p\hat x$ nor the identity has a trace; Problem 7(c) shows the diagonal sums diverge. So the manipulation is invalid at its first step, and no inconsistency follows. What the argument does prove is that the relation has no finite-dimensional representation, and, with a little more work, that $\hat x$ and $\hat p$ cannot both be bounded. The relation is perfectly consistent: the operators $x$ and $-i\hbar\,d/dx$ on $L^2(\mathbb{R})$ realise it.

**(c)** The thermal de Broglie wavelength characterises the *thermal state*: it is the coherence length of the centre-of-mass motion of a grain in equilibrium at temperature $T$, and its smallness says that a room-temperature grain is described for all practical purposes by a classical ensemble. It says nothing about states that are not thermal. Quantum mechanics places no mass limit on superpositions; interference has been observed with clusters of more than 7000 atoms, whose de Broglie wavelength in the beam is $\sim10^{-14}$ m, also far smaller than the particle. What matters for interference is that the wavelength be matched to a grating or path separation and that the coherence survive. The real obstacle for a dust grain is decoherence: collisions with gas molecules and emission, absorption and scattering of thermal photons each carry away which-path information, at rates that grow steeply with size (Module 14). The correct statement is: "preparing and preserving a spatial superposition of a dust grain is extremely difficult because of environmental decoherence; whether any fundamental limit exists is an open experimental question" (Module 29).

**(d)** One electron's wavefunction does obey a linear wave equation, and diffraction, interference, tunnelling and dispersion carry over from classical waves. Three things in the statement are wrong. First, the wave is not a physical field: $\psi$ is complex, its overall phase is unobservable, and $\lvert\psi\rvert^2$ is a probability density. Second, the wavefunction of two electrons is a single function $\Psi(\mathbf{x}_1,\mathbf{x}_2)$ on six-dimensional configuration space (and antisymmetric under exchange, Module 11), not two waves in three-dimensional space; states that are not products have no description as a pair of ordinary waves, and their correlations cannot be reproduced by any such description (Bell's theorem, Module 13). Third, a detector never registers part of an electron: each detection is a whole electron at one place, and the wave gives only the probability of where. A seismometer samples a field that is there regardless; an electron detector produces a discrete event whose statistics, over many repetitions, build up $\lvert\psi\rvert^2$. The accurate version: "an electron's state evolves like a wave between preparation and detection, but what it is a wave *of* is probability amplitude, defined on the configuration space of the whole system."
