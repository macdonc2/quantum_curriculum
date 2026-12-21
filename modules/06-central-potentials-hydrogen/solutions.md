# Module 06 solutions: Central potentials and hydrogen

Equation numbers refer to the [module notes](README.md). Numerical answers were computed with CODATA 2022 constants (SciPy) and are quoted to the precision the inputs justify.

---

## Problem 1 ★ — Where is the electron in ground-state hydrogen?

**(a)** $u(r)=rR_{10}=2a^{-3/2}re^{-r/a}$, so $\lvert u\rvert^2=4a^{-3}r^2e^{-2r/a}$. Setting the derivative to zero, $2r-2r^2/a=0$, gives $r_{\rm mp}=a$. From (4.8), $\langle r\rangle=\tfrac12a(3-0)=1.5a$. The mean exceeds the mode because the distribution has a long tail.

**(b)** $-e^2/4\pi\varepsilon_0r_c=-E_h/2=-e^2/8\pi\varepsilon_0a$ gives $r_c=2a$. With $x=2r/a$,

$$
P(r>2a)=\int_{2a}^\infty\frac{4r^2}{a^3}e^{-2r/a}dr=\frac12\int_4^\infty x^2e^{-x}dx=\frac12\bigl(x^2+2x+2\bigr)e^{-x}\Big\vert_{x=4}=13e^{-4}=0.238 .
$$

Nearly a quarter of the probability lies in the classically forbidden region. This is typical of low-lying states; the fraction falls for large quantum numbers.

**(c)** For $r\le r_p\ll a$ the density is constant, $\lvert\psi(0)\rvert^2=1/\pi a^3$, so

$$
P(r<r_p)\approx\frac{4\pi r_p^3}{3}\cdot\frac{1}{\pi a^3}=\frac43\Bigl(\frac{r_p}{a}\Bigr)^3=\frac43\Bigl(\frac{0.84\times10^{-15}}{5.295\times10^{-11}}\Bigr)^3=5.3\times10^{-15}.
$$

The quantities that depend on the electron being at the nucleus are proportional to $\lvert\psi(0)\rvert^2$: the Darwin term (6.5), the hyperfine contact interaction (7.2), the leading part of the Lamb shift, and the finite-size shift (W4.1). The last is this probability times the scale of the potential difference inside the proton, which is why it is as small as $10^{-10}E_h$.

---

## Problem 2 ★ — Colour of a CdSe quantum dot

**(a)** The $1s$ level of (2.2) has $z=\pi$: $E=\hbar^2\pi^2/2m^*a^2$. With $\hbar^2/2m_e=(\hbar c)^2/2m_ec^2=(197.327\ \text{eV nm})^2/(2\times510\,999\ \text{eV})=0.038100\ \text{eV nm}^2$,

$$
E_e=\frac{0.038100\times\pi^2}{0.13\times(2.0)^2}\ \text{eV}=0.723\ \text{eV},\qquad
E_h=\frac{0.038100\times\pi^2}{0.45\times4.0}\ \text{eV}=0.209\ \text{eV}.
$$

(Here $E_h$ denotes the hole energy, not the Hartree.) The sum is 0.932 eV.

**(b)** $e^2/4\pi\varepsilon_0=1.4400$ eV nm, so

$$
E_C=\frac{1.786\times1.4400}{10\times2.0}\ \text{eV}=0.129\ \text{eV}.
$$

The coefficient: both particles have $\lvert u\rvert^2=(2/a)\sin^2(\pi r/a)$, and for spherically symmetric densities the mean of $1/\lvert\mathbf r_1-\mathbf r_2\rvert$ is the mean of $1/\max(r_1,r_2)$. Numerical quadrature gives $1.7861/a$.

**(c)** For $a=2.0$ nm,

$$
E=1.74+0.932-0.129=2.54\ \text{eV},\qquad\lambda=\frac{1239.84\ \text{eV nm}}{2.54\ \text{eV}}=487\ \text{nm}.
$$

For $a=4.0$ nm the confinement term is four times smaller (0.233 eV) and the Coulomb term two times smaller (0.064 eV): $E=1.91$ eV, $\lambda=650$ nm. The bulk edge is at $1239.84/1.74=713$ nm. So the dot goes from deep red through red to blue-green as it shrinks from bulk to 4 nm to 2 nm radius, which is the size-tunable colour for which the 2023 Nobel Prize in Chemistry was awarded.

The model overestimates the shift for small dots because (i) the confining barrier is finite, so the wavefunctions leak out and the kinetic energy is lower than for a hard wall, and (ii) the bands are not parabolic: at energies approaching 1 eV above the band edge the effective mass is larger than at the band edge.

**(d)** $E(1p)-E(1s)=(4.4934^2-\pi^2)\times0.038100/(0.13\times4.0)\ \text{eV}=0.756$ eV, thirty times $k_BT=0.0259$ eV at 300 K. The electron is frozen in the $1s$ state at room temperature, which is why such dots behave as "artificial atoms".

---

## Problem 3 ★★ — The oscillator shell model and the nuclear magic numbers

**(a)** In Cartesian form the number of $(n_x,n_y,n_z)$ with sum $N$ is $\binom{N+2}{2}=\tfrac12(N+1)(N+2)$; with two spin states, $(N+1)(N+2)$. In spherical form $N=2n_r+\ell$, so $\ell=N,N-2,\dots$:

| $N$ | $\ell$ values (nuclear labels) | Capacity | Cumulative |
|---|---|---|---|
| 0 | 0 (1s) | 2 | 2 |
| 1 | 1 (1p) | 6 | 8 |
| 2 | 2, 0 (1d, 2s) | 12 | 20 |
| 3 | 3, 1 (1f, 2p) | 20 | 40 |
| 4 | 4, 2, 0 (1g, 2d, 3s) | 30 | 70 |
| 5 | 5, 3, 1 (1h, 2f, 3p) | 42 | 112 |
| 6 | 6, 4, 2, 0 (1i, 2g, 3d, 4s) | 56 | 168 |

Check: for $N=4$, $2[(9)+(5)+(1)]=30$. The oscillator closures are 2, 8, 20, 40, 70, 112, 168. Only the first three are observed.

**(b)** $\hat{\mathbf L}\cdot\hat{\mathbf S}/\hbar^2=\tfrac12[j(j+1)-\ell(\ell+1)-\tfrac34]$ equals $\ell/2$ for $j=\ell+\tfrac12$ and $-(\ell+1)/2$ for $j=\ell-\tfrac12$. Hence

$$
E_{j=\ell+1/2}-E_{j=\ell-1/2}=-\xi\Bigl[\frac{\ell}{2}+\frac{\ell+1}{2}\Bigr]=-\xi\bigl(\ell+\tfrac12\bigr).
$$

For $\xi>0$ the level with $j=\ell+\tfrac12$ is lower, the opposite of the atomic ordering, and the splitting grows with $\ell$.

**(c)** The sublevel with largest $\ell=N$ and $j=N+\tfrac12$ holds $2j+1=2N+2$ nucleons.

- Shell 3 loses $1f_{7/2}$ (8 nucleons), which sits alone in the gap between shells 2 and 3. Closure: $20+8=28$.
- The rest of shell 3 ($20-8=12$ nucleons: $2p_{3/2}$, $1f_{5/2}$, $2p_{1/2}$) is joined by $1g_{9/2}$ (10) from shell 4: $28+12+10=50$.
- The rest of shell 4 ($30-10=20$) plus $1h_{11/2}$ (12) from shell 5: $50+20+12=82$.
- The rest of shell 5 ($42-12=30$) plus $1i_{13/2}$ (14) from shell 6: $82+30+14=126$.

These are the observed magic numbers 28, 50, 82, 126. The closure at 20 survives because $1f_{7/2}$ does not come down as far as shell 2; the oscillator closure at 40 survives only weakly (as a subshell closure, for example in $^{90}$Zr).

**(d)** $\hbar\omega=41\times208^{-1/3}\ \text{MeV}=41/5.925=6.9$ MeV. The intruder level must drop by a sizeable fraction of this, so the spin–orbit splitting for $\ell\sim5$ is several MeV.

The electromagnetic formula (6.3) applied to a proton in the Coulomb field of the nucleus gives, at the nuclear surface $R\approx7$ fm,

$$
\frac{\hbar^2}{2m_p^2c^2}\frac{Ze^2}{4\pi\varepsilon_0R^3}=\frac{(\hbar c)^2}{2(m_pc^2)^2}\,\frac{Z\alpha\hbar c}{R^3}=\frac{(197.3)^2}{2(938.3)^2}\ \text{fm}^2\times\frac{82\times1.44\ \text{MeV fm}}{343\ \text{fm}^3}\approx8\ \text{keV}
$$

per unit of $\hat{\mathbf L}\cdot\hat{\mathbf S}/\hbar^2$: too small by two orders of magnitude. It also cannot be the mechanism because neutrons, which have no charge, show the same magic numbers as protons. Applying the Thomas form $(1/2m^2c^2)(1/r)(dV/dr)$ to the nuclear mean field ($V_0\approx50$ MeV falling over a surface thickness of about 1 fm at $R\approx7$ fm) gives $0.022\ \text{fm}^2\times50\ \text{MeV}/(7\ \text{fm}^2)\approx0.16$ MeV, still too small and of the atomic sign, with $j=\ell+\tfrac12$ higher. The nuclear spin–orbit interaction is a property of the strong force between nucleons. In relativistic mean-field models it arises from large scalar and vector potentials that nearly cancel in the central potential but add in the spin–orbit term.

---

## Problem 4 ★★ — Hellmann–Feynman, velocities and a boundary term

**(a)** $E_n=-Z^2E_h/2n^2$ with $E_h=e^2/4\pi\varepsilon_0a$.

*$\lambda=Z$:* $\partial\hat H/\partial Z=-e^2/4\pi\varepsilon_0r$ and $\partial E_n/\partial Z=-ZE_h/n^2$, so

$$
\Bigl\langle\frac1r\Bigr\rangle=\frac{ZE_h}{n^2}\cdot\frac{4\pi\varepsilon_0}{e^2}=\frac{Z}{an^2}.
$$

*$\lambda=\ell$:* in the radial Hamiltonian $\partial\hat H/\partial\ell=\hbar^2(2\ell+1)/2mr^2$. At fixed $n_r$, $n=n_r+\ell+1$ and $\partial E/\partial\ell=Z^2E_h/n^3$. With $E_h=\hbar^2/ma^2$,

$$
\Bigl\langle\frac1{r^2}\Bigr\rangle=\frac{Z^2\hbar^2}{ma^2n^3}\cdot\frac{2m}{\hbar^2(2\ell+1)}=\frac{Z^2}{a^2n^3(\ell+\frac12)}.
$$

*Kinetic energy:* $\langle\hat{\mathbf p}^2\rangle/2m=E_n-\langle V\rangle=E_n+ZE_h\cdot Z/n^2=-E_n=Z^2E_h/2n^2$. So $\langle\hat{\mathbf p}^2\rangle=mZ^2E_h/n^2=m^2Z^2\alpha^2c^2/n^2$ using $E_h=\alpha^2mc^2$, and

$$
v_{\rm rms}=\frac{\sqrt{\langle\hat{\mathbf p}^2\rangle}}{m}=\frac{Z\alpha c}{n}.
$$

**(b)** $Z\alpha=92/137.036=0.6714$, so $v_{\rm rms}=0.67c$: not a small parameter.

- Bohr: $Z^2E_h/2=8464\times13.6057\ \text{eV}=115.16$ keV.
- First-order fine structure (6.6) with $n=1$, $j=\tfrac12$: $-Z^4\alpha^2E_h/8=-(92)^4\times1.4490\ \text{meV}/8=-12.98$ keV. Binding: $128.13$ keV.
- Dirac (6.7) with $n=1$: $\delta=1-\sqrt{1-(Z\alpha)^2}$, so $E=m_ec^2\sqrt{1-(Z\alpha)^2}=510.999\ \text{keV}\times\sqrt{1-0.45072}=378.72$ keV. Binding: $510.999-378.72=132.28$ keV.

The first-order treatment recovers 76 % of the relativistic correction; the expansion parameter $(Z\alpha)^2=0.45$ is too large for it to do better. The exact Dirac value overshoots the measured 131.8 keV by about 0.46 keV. That remainder is the $1S$ "Lamb shift" of hydrogen-like uranium: QED self-energy and vacuum polarisation, plus a finite-nuclear-size shift of about 0.2 keV (the uranium nucleus has $r\approx5.9$ fm, no longer negligible against the $1s$ radius $a_0/92=575$ fm). Heavy hydrogen-like ions test QED in fields of order $10^{16}$ V/cm, where the expansion in $Z\alpha$ is useless.

**(c)** For $\ell=0$, $u''=(2m/\hbar^2)(V-E)u$ with real $u$. Multiply by $u'$ and integrate from 0 to $\infty$:

$$
\int_0^\infty u'u''\,dr=\tfrac12\bigl[u'^2\bigr]_0^\infty=-\tfrac12u'(0)^2 ,
$$

$$
\frac{2m}{\hbar^2}\int_0^\infty(V-E)\,uu'\,dr=\frac{m}{\hbar^2}\Bigl\{\bigl[(V-E)u^2\bigr]_0^\infty-\int_0^\infty\frac{dV}{dr}u^2dr\Bigr\}=-\frac{m}{\hbar^2}\Bigl\langle\frac{dV}{dr}\Bigr\rangle .
$$

The boundary term vanishes because $u^2\sim r^2$ at the origin and $r^2V\to0$. Equating, $\langle dV/dr\rangle=(\hbar^2/2m)\lvert u'(0)\rvert^2$. Since $u=rR$, $u'(0)=R(0)=\sqrt{4\pi}\,\psi(0)$, which gives the second form. Physically: the mean force on an s-electron does not vanish; it is balanced by the "pressure" of the wavefunction against the origin, where $u$ is forced to zero.

Check for Coulomb, $dV/dr=\gamma/r^2$ with $\gamma=Z\hbar^2/ma$: from (4.10) with $\ell=0$, $\gamma\langle r^{-2}\rangle=(Z\hbar^2/ma)\cdot2Z^2/a^2n^3=2Z^3\hbar^2/ma^3n^3$. From (4.12), $(2\pi\hbar^2/m)\cdot Z^3/\pi a^3n^3=2Z^3\hbar^2/ma^3n^3$. They agree.

---

## Problem 5 ★★ — Criticise four statements

**(a)** *Right:* the degeneracy is not required by rotational symmetry, which only guarantees $2\ell+1$. *Wrong:* it is not an accident. The Coulomb Hamiltonian commutes with the Runge–Lenz vector as well as with $\hat{\mathbf L}$; together they generate SO(4), and each level is one irreducible representation of dimension $n^2$ (section 5). *Corrected:* "The $\ell$-degeneracy reflects a dynamical symmetry specific to the $1/r$ potential, the quantum counterpart of the fact that Kepler orbits close. Any deviation from $1/r$ removes it."

**(b)** *Right:* the two levels are exactly degenerate in the Dirac equation with a point Coulomb source. *Wrong:* relativity breaks SO(4). Levels with the same $n$ and different $j$ split at order $\alpha^2$, so the $n^2$-fold multiplets are gone, and $\hat{\mathbf A}$ no longer commutes with the Hamiltonian. The surviving two-fold degeneracy between states of the same $n$, $j$ and opposite parity is due to a different conserved quantity of the Dirac–Coulomb problem, the Johnson–Lippmann operator, which reduces to $\hat{\boldsymbol\sigma}\cdot\hat{\mathbf A}$ in the non-relativistic limit. *Corrected:* "Dirac theory keeps a remnant of the Coulomb dynamical symmetry that pairs states of equal $j$ and opposite parity. That remnant is broken by the radiative corrections of QED (the Lamb shift) and by the finite size of the nucleus."

**(c)** *Right:* a non-degenerate stationary state of definite parity has $\langle\hat{\mathbf r}\rangle=0$, so its first-order Stark shift vanishes. (A permanent dipole along the spin would also violate time-reversal symmetry; searches for an electron EDM bound it below about $4\times10^{-30}\,e\,$cm as of 2023.) *Wrong:* "always quadratic". Excited hydrogen has degenerate states of opposite parity and a linear effect (8.6), with dipole moments of order $n^2ea_0$. More generally, whenever $e\mathcal Ed$ exceeds the spacing between two opposite-parity levels coupled by the dipole operator, the response becomes linear: Rydberg atoms at volts per centimetre, polar molecules at kilovolts per centimetre. *Corrected:* "The Stark shift of an isolated level is quadratic at weak field. It becomes linear when the field mixes opposite-parity levels strongly, which in hydrogen happens at arbitrarily weak field apart from the fine structure and Lamb shift."

**(d)** *Right:* a description that is local, with the particle interacting only with fields at its own position, requires the potentials; the fields alone at the particle's location do not determine the interference pattern. *Wrong:* $\mathbf A$ itself is not observable. It can be changed by a gauge transformation without changing any prediction, and the measured phase (9.9) depends only on the enclosed flux. *Corrected:* "What is physical is the gauge-invariant phase factor $\exp(iq\oint\mathbf A\cdot d\mathbf l/\hbar)$ around closed loops. One may describe the effect either with a local but gauge-dependent potential or with a gauge-invariant field acting non-locally; the two descriptions make the same predictions." This is the first appearance of the idea, central to Modules 21 and 23, that the fundamental variables of a gauge theory are holonomies.

---

## Problem 6 ★★★ — The Runge–Lenz algebra

Hats are dropped. Repeated indices are summed. Basic commutators: $[x_i,p_j]=i\hbar\delta_{ij}$, $[L_i,v_j]=i\hbar\epsilon_{ijk}v_k$ for any vector operator $\mathbf v$ ($\mathbf r$, $\mathbf p$, $\mathbf L$, $\mathbf A$), and $[\mathbf L,f(r)]=0$. Also $\mathbf r\cdot\mathbf L=\mathbf L\cdot\mathbf r=0$ and $\mathbf p\cdot\mathbf L=\mathbf L\cdot\mathbf p=0$: for example $\mathbf p\cdot\mathbf L=\epsilon_{ijk}p_ix_jp_k=\epsilon_{ijk}(x_jp_i-i\hbar\delta_{ij})p_k=0$ by antisymmetry.

**(a)** $(\mathbf L\times\mathbf p)_i=\epsilon_{ijk}L_jp_k=\epsilon_{ijk}(p_kL_j+i\hbar\epsilon_{jkl}p_l)=-(\mathbf p\times\mathbf L)_i+i\hbar\,\epsilon_{ijk}\epsilon_{ljk}\,p_l=-(\mathbf p\times\mathbf L)_i+2i\hbar p_i$, using $\epsilon_{ijk}\epsilon_{ljk}=2\delta_{il}$. Hence

$$
\mathbf A=\tfrac12(\mathbf p\times\mathbf L-\mathbf L\times\mathbf p)-m\gamma\frac{\mathbf r}{r}=\mathbf p\times\mathbf L-i\hbar\mathbf p-m\gamma\frac{\mathbf r}{r}\equiv\mathbf B-m\gamma\,\mathbf n,\qquad\mathbf n\equiv\frac{\mathbf r}{r}.
$$

**(b)** Split $H=p^2/2m-\gamma/r$ and $\mathbf A=\mathbf B-m\gamma\mathbf n$.

1. $[p^2,\mathbf B]=0$, because $p^2$ commutes with $\mathbf p$ and with $\mathbf L$.

2. $[-\gamma/r,\mathbf B]$: since $1/r$ commutes with $\mathbf L$, only $[1/r,\mathbf p]=i\hbar\nabla(1/r)=-i\hbar\,\mathbf r/r^3$ is needed:

$$
\Bigl[-\frac\gamma r,\mathbf p\times\mathbf L-i\hbar\mathbf p\Bigr]=-\gamma\Bigl(-i\hbar\frac{\mathbf r}{r^3}\times\mathbf L-i\hbar\cdot\bigl(-i\hbar\frac{\mathbf r}{r^3}\bigr)\Bigr)=i\hbar\gamma\,\frac{\mathbf r\times\mathbf L}{r^3}+\gamma\hbar^2\frac{\mathbf r}{r^3}.
$$

With $\mathbf r\times\mathbf L=\mathbf r(\mathbf r\cdot\mathbf p)-r^2\mathbf p$ (no ordering ambiguity: all $x$'s stand to the left), the first term is $i\hbar\gamma[\mathbf r(\mathbf r\cdot\mathbf p)/r^3-\mathbf p/r]$.

3. $[p^2/2m,-m\gamma\mathbf n]=-(\gamma/2)[p^2,\mathbf n]$. With $f=x_i/r$: $\partial_jf=\delta_{ij}/r-x_ix_j/r^3$ and $\nabla^2f=-2x_i/r^3$, so

$$
[p^2,n_i]=\frac{2\hbar^2x_i}{r^3}-2i\hbar\Bigl(\frac{p_i}{r}-\frac{x_i(\mathbf r\cdot\mathbf p)}{r^3}\Bigr),
\qquad
-\frac\gamma2[p^2,n_i]=-\frac{\gamma\hbar^2x_i}{r^3}+i\hbar\gamma\Bigl(\frac{p_i}{r}-\frac{x_i(\mathbf r\cdot\mathbf p)}{r^3}\Bigr).
$$

4. $[-\gamma/r,-m\gamma\mathbf n]=0$.

Adding 2 and 3, every term cancels: $[H,\mathbf A]=0$.

**(c)** $\mathbf A\cdot\mathbf L=(\mathbf p\times\mathbf L)\cdot\mathbf L-i\hbar\,\mathbf p\cdot\mathbf L-m\gamma\,\mathbf n\cdot\mathbf L$. The last two vanish. For the first, $(\mathbf p\times\mathbf L)\cdot\mathbf L=\epsilon_{ijk}p_jL_kL_i=p_j(\mathbf L\times\mathbf L)_j=i\hbar\,\mathbf p\cdot\mathbf L=0$, using $\mathbf L\times\mathbf L=i\hbar\mathbf L$. So $\mathbf A\cdot\mathbf L=0$. Then $\mathbf L\cdot\mathbf A=\mathbf A\cdot\mathbf L+[L_i,A_i]=0+i\hbar\epsilon_{iik}A_k=0$.

**(d)** $\mathbf A^2=\mathbf B^2-m\gamma(\mathbf B\cdot\mathbf n+\mathbf n\cdot\mathbf B)+m^2\gamma^2$.

*$\mathbf B^2$.* Three pieces:

- $(\mathbf p\times\mathbf L)^2=(\delta_{jl}\delta_{km}-\delta_{jm}\delta_{kl})p_jL_kp_lL_m=p_jL_kp_jL_k-p_j(L_kp_k)L_j$. The second term has $\mathbf L\cdot\mathbf p=0$. In the first, $L_kp_j=p_jL_k+i\hbar\epsilon_{kjl}p_l$, and the extra term $i\hbar\epsilon_{kjl}p_jp_lL_k$ vanishes by antisymmetry. So $(\mathbf p\times\mathbf L)^2=p^2L^2$.
- $(\mathbf p\times\mathbf L)\cdot\mathbf p=\epsilon_{ijk}p_jL_kp_i=\epsilon_{ijk}p_j(p_iL_k+i\hbar\epsilon_{kil}p_l)=0+i\hbar\cdot2\delta_{jl}p_jp_l=2i\hbar p^2$.
- $\mathbf p\cdot(\mathbf p\times\mathbf L)=\epsilon_{ijk}p_ip_jL_k=0$.

Therefore $\mathbf B^2=p^2L^2-i\hbar(2i\hbar p^2+0)+(-i\hbar)^2p^2=p^2L^2+2\hbar^2p^2-\hbar^2p^2=p^2(L^2+\hbar^2)$.

*Cross terms.* $\mathbf n\cdot(\mathbf p\times\mathbf L)=r^{-1}\epsilon_{ijk}x_ip_jL_k=r^{-1}\mathbf L\cdot\mathbf L=L^2/r$. For the other order use $L_kx_i=x_iL_k+i\hbar\epsilon_{kil}x_l$:

$$
(\mathbf p\times\mathbf L)\cdot\mathbf n=\epsilon_{ijk}p_jL_kx_i\frac1r=\epsilon_{ijk}p_jx_iL_k\frac1r+2i\hbar\,p_jx_j\frac1r=\frac{L^2}{r}+2i\hbar\,\mathbf p\cdot\mathbf n ,
$$

where $\epsilon_{ijk}p_jx_i=\epsilon_{ijk}x_ip_j$. So

$$
\mathbf B\cdot\mathbf n+\mathbf n\cdot\mathbf B=\frac{2L^2}{r}+2i\hbar\,\mathbf p\cdot\mathbf n-i\hbar(\mathbf p\cdot\mathbf n+\mathbf n\cdot\mathbf p)=\frac{2L^2}{r}+i\hbar[\mathbf p\cdot,\mathbf n]=\frac{2L^2}{r}+\hbar^2\nabla\cdot\mathbf n=\frac{2}{r}(L^2+\hbar^2),
$$

using $\mathbf p\cdot\mathbf n-\mathbf n\cdot\mathbf p=-i\hbar\nabla\cdot\mathbf n$ and $\nabla\cdot(\mathbf r/r)=2/r$.

*Result.* $\mathbf A^2=p^2(L^2+\hbar^2)-(2m\gamma/r)(L^2+\hbar^2)+m^2\gamma^2=2mH(L^2+\hbar^2)+m^2\gamma^2$, where $1/r$ and $p^2$ commute with $L^2$ so the ordering is immaterial.

**(e)** $\mathbf A\times\mathbf A=\mathbf B\times\mathbf B-m\gamma(\mathbf B\times\mathbf n+\mathbf n\times\mathbf B)$, since $\mathbf n\times\mathbf n=0$.

*$\mathbf B\times\mathbf B$.* Let $\mathbf C=\mathbf p\times\mathbf L$, so $\mathbf B=\mathbf C-i\hbar\mathbf p$ and $\mathbf B\times\mathbf B=\mathbf C\times\mathbf C-i\hbar(\mathbf C\times\mathbf p+\mathbf p\times\mathbf C)$.

- $\mathbf p\times\mathbf C$: $\epsilon_{ijk}p_j\epsilon_{klm}p_lL_m=p_i(\mathbf p\cdot\mathbf L)-p^2L_i=-p^2L_i$.
- $\mathbf C\times\mathbf p$: $\epsilon_{ijk}\epsilon_{jlm}p_lL_mp_k=p_kL_ip_k-p_i(\mathbf L\cdot\mathbf p)=p_k(p_kL_i+i\hbar\epsilon_{ikl}p_l)=p^2L_i$.

  These cancel.
- $\mathbf C\times\mathbf C$: $(\mathbf C\times\mathbf C)_i=\epsilon_{ijk}C_j\epsilon_{klm}p_lL_m=C_jp_iL_j-(\mathbf C\cdot\mathbf p)L_i$. From (d), $\mathbf C\cdot\mathbf p=2i\hbar p^2$. For the first term, $[p_i,C_j]=\epsilon_{jab}p_a[p_i,L_b]=i\hbar\epsilon_{jab}\epsilon_{ibc}p_ap_c=i\hbar(p_ip_j-\delta_{ij}p^2)$, so $C_jp_i=p_iC_j-i\hbar(p_ip_j-\delta_{ij}p^2)$ and

$$
C_jp_iL_j=p_i(\mathbf C\cdot\mathbf L)-i\hbar p_i(\mathbf p\cdot\mathbf L)+i\hbar p^2L_i=i\hbar p^2L_i ,
$$

  since $\mathbf C\cdot\mathbf L=0$ by (c). Hence $\mathbf C\times\mathbf C=i\hbar p^2\mathbf L-2i\hbar p^2\mathbf L=-i\hbar p^2\mathbf L$.

So $\mathbf B\times\mathbf B=-i\hbar\,p^2\mathbf L$.

*$\mathbf B\times\mathbf n+\mathbf n\times\mathbf B$.* First the $\mathbf p\times\mathbf L$ part:

- $(\mathbf r\times(\mathbf p\times\mathbf L))_i=x_jp_iL_j-x_jp_jL_i=(p_ix_j+i\hbar\delta_{ij})L_j-(\mathbf r\cdot\mathbf p)L_i=i\hbar L_i-(\mathbf r\cdot\mathbf p)L_i$, using $\mathbf r\cdot\mathbf L=0$.
- $((\mathbf p\times\mathbf L)\times\mathbf r)_i=p_kL_ix_k-p_i(\mathbf L\cdot\mathbf r)=p_k(x_kL_i+i\hbar\epsilon_{ikl}x_l)=(\mathbf p\cdot\mathbf r)L_i-i\hbar L_i$.

Dividing by $r$ (on the left in the first, on the right in the second, where it commutes with $\mathbf L$) and adding:

$$
\mathbf n\times\mathbf C+\mathbf C\times\mathbf n=\Bigl[(\mathbf p\cdot\mathbf r)\frac1r-\frac1r(\mathbf r\cdot\mathbf p)\Bigr]\mathbf L=(\mathbf p\cdot\mathbf n-\mathbf n\cdot\mathbf p)\mathbf L=-\frac{2i\hbar}{r}\mathbf L .
$$

The $-i\hbar\mathbf p$ part contributes $-i\hbar(\mathbf n\times\mathbf p+\mathbf p\times\mathbf n)_i=-i\hbar\epsilon_{ijk}[n_j,p_k]=\hbar^2\epsilon_{ijk}\partial_kn_j=0$, because $\partial_kn_j$ is symmetric. So $\mathbf B\times\mathbf n+\mathbf n\times\mathbf B=-2i\hbar\mathbf L/r$.

*Result.*

$$
\mathbf A\times\mathbf A=-i\hbar p^2\mathbf L+\frac{2i\hbar m\gamma}{r}\mathbf L=-2m\,i\hbar\Bigl(\frac{p^2}{2m}-\frac\gamma r\Bigr)\mathbf L=-2mH\,i\hbar\,\mathbf L .
$$

Since $(\mathbf A\times\mathbf A)_k=\epsilon_{kij}A_iA_j=\tfrac12\epsilon_{kij}[A_i,A_j]$, contracting with $\epsilon_{kab}$ gives $[A_a,A_b]=\epsilon_{abk}(\mathbf A\times\mathbf A)_k=-2mH\,i\hbar\,\epsilon_{abk}L_k$, the second relation of (5.4). The cell "Runge–Lenz identities" in `code/03_stark_zeeman_manifolds.py` confirms all of these numerically.

---

## Problem 7 ★★ — Fine structure of the Balmer-α line

**(a)** (6.6) with $\alpha^2E_h/h=350.377$ GHz:

| Level | $j$ | $E_{\rm fs}/h$ (GHz) |
|---|---|---|
| $2S_{1/2}$, $2P_{1/2}$ | 1/2 | $-\tfrac{350.377}{16}(1-\tfrac38)=-13.687$ |
| $2P_{3/2}$ | 3/2 | $-\tfrac{350.377}{16}(\tfrac12-\tfrac38)=-2.737$ |
| $3S_{1/2}$, $3P_{1/2}$ | 1/2 | $-\tfrac{350.377}{54}(1-\tfrac14)=-4.866$ |
| $3P_{3/2}$, $3D_{3/2}$ | 3/2 | $-\tfrac{350.377}{54}(\tfrac12-\tfrac14)=-1.622$ |
| $3D_{5/2}$ | 5/2 | $-\tfrac{350.377}{54}(\tfrac13-\tfrac14)=-0.541$ |

**(b)** Offsets $\Delta\nu=[E_{\rm fs}(\text{upper})-E_{\rm fs}(\text{lower})]/h$:

| Transition | $\Delta\nu$ (GHz) | Group |
|---|---|---|
| $3S_{1/2}\to2P_{3/2}$ | $-4.866+2.737=-2.129$ | I |
| $3D_{3/2}\to2P_{3/2}$ | $-1.622+2.737=+1.115$ | I |
| $3D_{5/2}\to2P_{3/2}$ | $-0.541+2.737=+2.197$ | I |
| $3P_{1/2}\to2S_{1/2}$ | $-4.866+13.687=+8.820$ | II |
| $3S_{1/2}\to2P_{1/2}$ | $+8.820$ | II |
| $3P_{3/2}\to2S_{1/2}$ | $-1.622+13.687=+12.064$ | II |
| $3D_{3/2}\to2P_{1/2}$ | $+12.064$ | II |

Seven components ($3D_{5/2}\to2P_{1/2}$ is forbidden by $\Delta j$), five distinct frequencies at this order. Group I ends on $2P_{3/2}$, group II on the $j=\tfrac12$ levels. The separation of the strongest components is

$$
12.064-2.197=9.87\ \text{GHz}=0.329\ \text{cm}^{-1},\qquad\Delta\lambda=\frac{\lambda^2\Delta\nu}{c}=\frac{(656.47\ \text{nm})^2\times9.87\ \text{GHz}}{c}=14.2\ \text{pm}.
$$

It is close to the $n=2$ fine-structure interval (10.95 GHz), reduced by the $3D$ splitting.

**(c)** $\nu_0=c/\lambda=456.67$ THz and $Mc^2=938.78$ MeV for the hydrogen atom:

$$
\Delta\nu_D=\nu_0\sqrt{\frac{8\ln2\times8.617\times10^{-5}\ \text{eV/K}\times T}{938.78\times10^6\ \text{eV}}}=5.64\ \text{GHz at 300 K},\qquad1.46\ \text{GHz at 20 K}.
$$

At room temperature the Doppler width is more than half the doublet separation, so the two groups are only partly resolved and the structure within each group not at all. Even at 20 K the width exceeds the 1.06 GHz Lamb shift, which moves the $2S_{1/2}$ components relative to the $2P_{1/2}$ ones. Optical spectroscopy in the 1930s and 40s gave hints of a discrepancy but could not settle it. Lamb and Retherford avoided the Doppler problem by driving the $2S_{1/2}\to2P$ transitions directly with microwaves, whose Doppler width is smaller by the frequency ratio (about $10^{-5}$ of the optical one), in a beam of metastable $2S$ atoms detected by quenching (section 8.2). Doppler-free optical methods (saturation and two-photon spectroscopy) came with lasers in the 1970s.

---

## Problem 8 ★ — The 21 cm line in the Galaxy and in deuterium

**(a)** $h\nu/k_B=(6.626\times10^{-34}\times1.4204\times10^9)/(1.381\times10^{-23})=0.0682$ K. With degeneracies $2F+1=3$ and 1,

$$
\frac{N_{F=1}}{N_{F=0}}=3\,e^{-0.0682/100}=3\times0.99932=2.998 .
$$

Three quarters of all atoms are in the upper level at any realistic temperature, since $k_BT\gg h\nu$. Collisions maintain this population, and each excited atom radiates with a lifetime of $1.1\times10^7$ yr. The column density of hydrogen along a galactic line of sight is so large ($10^{21}$ atoms per cm$^2$ and more) that the emission is easily detected.

**(b)** $\Delta\nu=-\nu v/c=-1420.406\ \text{MHz}\times(2.20\times10^5/2.998\times10^8)=-1.042$ MHz (to lower frequency for recession). Receiver channels a few kHz wide resolve velocities of about 1 km/s.

**(c)** The contact Hamiltonian (7.2) holds for any nucleus with $g_p\to g_N$ and $\hat{\mathbf I}$ of spin $I$. $\hat{\mathbf S}\cdot\hat{\mathbf I}=\tfrac12\hbar^2[F(F+1)-I(I+1)-\tfrac34]$, and the difference between $F=I+\tfrac12$ and $F=I-\tfrac12$ is $\tfrac12\hbar^2[(I+\tfrac12)(I+\tfrac32)-(I-\tfrac12)(I+\tfrac12)]=\hbar^2(I+\tfrac12)$. So

$$
\Delta E_{\rm hf}=\frac{2\mu_0}{3}g_sg_N\mu_B\mu_N\lvert\psi(0)\rvert^2\,(I+\tfrac12),
$$

which reduces to (7.3) for $I=\tfrac12$. For deuterium ($I=1$) the factor is $\tfrac32$, and

$$
\frac{\nu_D}{\nu_H}=\frac32\,\frac{g_d}{g_p}\Bigl(\frac{1+m_e/m_p}{1+m_e/m_d}\Bigr)^3=\frac32\times\frac{0.857438}{5.585695}\times(1.000272)^3=0.230259\times1.000817=0.230447 .
$$

$\nu_D=0.230447\times1420.406\ \text{MHz}=327.33$ MHz, against the measured 327.384 MHz. The 0.017 % difference is a nuclear-structure effect: the deuteron is large and loosely bound, and the electron's spin interacts with a magnetisation spread over several femtometres rather than with a point moment.

---

## Problem 9 ★★ — Zeeman patterns of the sodium D lines in a sunspot

**(a)** $\Delta\nu=c(1/\lambda_2-1/\lambda_1)=2.99792\times10^8(1/588.995-1/589.592)\times10^9\ \text{Hz}=515$ GHz, or $h\Delta\nu=2.13$ meV. (The wavelengths are in air, refractive index 1.00028; dividing by it changes the result by 0.03 %, below the precision quoted.) (Compare 10.9 GHz for hydrogen $2p$: sodium's valence electron penetrates the core and feels a large effective charge.) At 0.30 T, $\mu_BB/h=13.996\times0.30=4.20$ GHz, less than 1 % of the fine structure, so the weak-field formula applies.

**(b)** From (8.3) with $s=\tfrac12$:

- ${}^2S_{1/2}$ ($\ell=0$, $j=\tfrac12$): $g_J=1+\frac{3/4+3/4-0}{2\cdot3/4}=2$.
- ${}^2P_{1/2}$ ($\ell=1$, $j=\tfrac12$): $g_J=1+\frac{3/4+3/4-2}{3/2}=\tfrac23$.
- ${}^2P_{3/2}$ ($\ell=1$, $j=\tfrac32$): $g_J=1+\frac{15/4+3/4-2}{15/2}=\tfrac43$.

**(c)** The shift of a component is $(g_um_u-g_lm_l)\mu_BB/h$, with $u$ the upper ($P$) and $l$ the lower ($S$) level.

*D$_1$*: upper sublevels $g_um_u=\pm\tfrac13$, lower $g_lm_l=\pm1$.

| $m_u\to m_l$ | Type | Shift ($\mu_BB/h$) |
|---|---|---|
| $+\tfrac12\to+\tfrac12$ | $\pi$ | $\tfrac13-1=-\tfrac23$ |
| $-\tfrac12\to-\tfrac12$ | $\pi$ | $+\tfrac23$ |
| $+\tfrac12\to-\tfrac12$ | $\sigma$ | $\tfrac13+1=+\tfrac43$ |
| $-\tfrac12\to+\tfrac12$ | $\sigma$ | $-\tfrac43$ |

Four lines at $\pm\tfrac23,\pm\tfrac43$.

*D$_2$*: upper sublevels $g_um_u=\pm\tfrac23,\pm2$.

| $m_u\to m_l$ | Type | Shift ($\mu_BB/h$) |
|---|---|---|
| $\pm\tfrac12\to\pm\tfrac12$ | $\pi$ | $\pm(\tfrac23-1)=\mp\tfrac13$ |
| $\pm\tfrac32\to\pm\tfrac12$ | $\sigma$ | $\pm(2-1)=\pm1$ |
| $\pm\tfrac12\to\mp\tfrac12$ | $\sigma$ | $\pm(\tfrac23+1)=\pm\tfrac53$ |

Six lines at $\pm\tfrac13,\pm1,\pm\tfrac53$. Neither pattern is the three-line "normal" Zeeman triplet at $0,\pm1$, which appears only when both levels have the same $g$ (for example singlet-to-singlet transitions, where spin plays no part).

**(d)** $\mu_BB/h=4.20$ GHz. In wavelength, $\Delta\lambda=\lambda^2\Delta\nu/c=(589.3\times10^{-9})^2\times4.20\times10^9/2.998\times10^8=4.86$ pm. The outer D$_2$ components are separated by $\tfrac{10}{3}\times4.86=16$ pm, comparable to the thermal and turbulent width of solar lines (roughly 10 pm), which is why Hale saw the sunspot lines as broadened and split doublets and could confirm the interpretation from their circular polarisation.

---

## Problem 10 ★★ — Exact polarisability of ground-state hydrogen

**(a)** With $\psi_1=F\psi_0$,

$$
\nabla^2(F\psi_0)=\psi_0\nabla^2F+2\nabla F\cdot\nabla\psi_0+F\nabla^2\psi_0 ,
$$

so $(\hat H_0-E_0)(F\psi_0)=F(\hat H_0-E_0)\psi_0-\tfrac12\psi_0\nabla^2F-\nabla F\cdot\nabla\psi_0$. The first term vanishes. For $\psi_0\propto e^{-r}$, $\nabla\psi_0=-\hat{\mathbf r}\psi_0$, so $-\nabla F\cdot\nabla\psi_0=(\partial F/\partial r)\psi_0$. Dividing the first-order equation by $\psi_0$:

$$
-\tfrac12\nabla^2F+\frac{\partial F}{\partial r}=-\mathcal Er\cos\theta .
$$

**(b)** For $F=g(r)\cos\theta$, $\nabla^2F=[g''+2g'/r-2g/r^2]\cos\theta$ (an $\ell=1$ angular function). With $g=c_1r+c_2r^2$: $g''=2c_2$, $2g'/r=2c_1/r+4c_2$, $-2g/r^2=-2c_1/r-2c_2$, so $\nabla^2(g\cos\theta)=4c_2\cos\theta$. Inserting $F=-\mathcal Eg\cos\theta$:

$$
-\tfrac12(-\mathcal E)(4c_2)+(-\mathcal E)(c_1+2c_2r)=-\mathcal Er\quad\Longrightarrow\quad2c_2-c_1=0,\quad2c_2=1 .
$$

So $c_2=\tfrac12$, $c_1=1$:

$$
\psi_1=-\mathcal E\Bigl(r+\frac{r^2}{2}\Bigr)\cos\theta\;\psi_0 .
$$

It is orthogonal to $\psi_0$ by its angular dependence, as required.

**(c)**

$$
E^{(2)}=\langle\psi_0\vert\mathcal Er\cos\theta\vert\psi_1\rangle=-\mathcal E^2\Bigl\langle\Bigl(r^2+\frac{r^3}{2}\Bigr)\cos^2\theta\Bigr\rangle_{1s}=-\frac{\mathcal E^2}{3}\Bigl(\langle r^2\rangle+\tfrac12\langle r^3\rangle\Bigr).
$$

For $1s$, $\langle r^k\rangle=4\int_0^\infty r^{k+2}e^{-2r}dr=(k+2)!/2^{k+1}$: $\langle r^2\rangle=3$, $\langle r^3\rangle=\tfrac{15}{2}$. Hence

$$
E^{(2)}=-\frac{\mathcal E^2}{3}\Bigl(3+\frac{15}{4}\Bigr)=-\frac94\mathcal E^2,\qquad\alpha_d=\frac92\ \text{atomic units}.
$$

The atomic unit of polarisability is $e^2a_0^2/E_h=4\pi\varepsilon_0a_0^3$, so $\alpha_d=\tfrac92(4\pi\varepsilon_0)a_0^3=7.42\times10^{-41}\ \text{C m}^2/\text{V}$, and $\alpha_d/4\pi\varepsilon_0=0.667\ \text{Å}^3$. This is (8.7).

**(d)** The induced dipole is $d=\alpha_d\mathcal E$. In atomic units $\mathcal E=10^7/5.142\times10^{11}=1.94\times10^{-5}$, so $d=4.5\times1.94\times10^{-5}=8.8\times10^{-5}\,ea_0$: the centroid of the electron cloud moves by $8.8\times10^{-5}a_0=4.6$ fm, a few proton radii, in one of the largest static fields achievable in the laboratory. The energy shift is $-\tfrac94\mathcal E^2E_h=-8.5\times10^{-10}E_h$, or $-5.6$ MHz.

---

## Problem 11 ★★★ — Computational: sum over states, and a screened Coulomb potential

**(a)** With $\lvert1s\rangle=R_{10}Y_0^0$ and $\lvert k\rangle=R_{k1}Y_1^0$, the angular integral is $\langle Y_1^0\vert\cos\theta\vert Y_0^0\rangle=1/\sqrt3$, so $\lvert\langle k\vert z\vert1s\rangle\rvert^2=\tfrac13\bigl(\int u_{k1}\,r\,u_{10}\,dr\bigr)^2$. Code, appended to script 01:

```python
def polarisability(r_max, n_points, n_states):
    """Sum-over-states polarisability of H(1s) in atomic units, in a box of radius r_max."""
    E0, r, u0 = radial_eigs(coulomb, 0, r_max, n_points, 1)
    E1, r, u1 = radial_eigs(coulomb, 1, r_max, n_points, n_states)
    h = r[1] - r[0]
    dip = (u1 * (u0[:, 0] * r)[:, None]).sum(axis=0) * h   # radial dipole integrals
    terms = 2.0 * dip**2 / 3.0 / (E1 - E0[0])
    return terms, E1

for r_max, n_points, n_states in [(40, 8000, 400), (60, 12000, 800), (80, 16000, 1500)]:
    terms, E1 = polarisability(r_max, n_points, n_states)
    print(r_max, terms.sum(), terms[0])
```

Output:

| $r_{\max}/a_0$ | $\alpha_d$ (a.u.) | $2p$ term |
|---|---|---|
| 40 | 4.50009 | 2.95970 |
| 60 | 4.50009 | 2.95970 |
| 80 | 4.50009 | 2.95970 |

(i) The sum converges to $4.50009$; the $9\times10^{-5}$ excess is the $O(h^2)$ grid error at $h=0.005$ and goes away under Richardson extrapolation (grids with $h=0.01$ and $0.005$ give $4.50034$ and $4.50009$, which extrapolate to $4.5000000$). The $2p$ state alone gives $2.960$, or 65.8 %. (ii) The result does not depend on $r_{\max}$ at the $10^{-8}$ level. The box changes the individual high-lying states drastically (it turns the continuum and the upper Rydberg series into a discrete set of box states) but the sum is controlled by completeness of the $\ell=1$ basis over the region where $r\,u_{10}$ is nonzero, which any box larger than about $20a_0$ provides. This is the standard "pseudostate" technique for continuum sums.

**(b)** Each bound term is $\tfrac23\lvert\langle n1\vert r\vert10\rangle\rvert^2/(\tfrac12-\tfrac1{2n^2})$. For $n=2$: $2^8\cdot2^7\cdot1^{-1}/3^9=1.6648$, giving $2.9596$ (in agreement with (a)); $n=3$ gives $0.4005$. Summing to $n=4000$ (the terms fall as $n^{-3}$):

$$
\alpha_d^{\rm bound}=3.6633,\qquad\alpha_d^{\rm continuum}=4.5-3.6633=0.8367\ (18.6\ \%).
$$

Nearly a fifth of the polarisability comes from virtual excitation to unbound states. Any calculation that sums over bound hydrogen states only is wrong by that amount, a warning that applies to every "sum over states" in atomic physics.

**(c)** With `radial_eigs(lambda r: -np.exp(-r/lam)/r, l, 150.0, 30000, k)`:

| $\lambda/a_0$ | $E_{1s}$ | $E_{2s}$ | $E_{2p}$ | $E_{2p}-E_{2s}$ |
|---|---|---|---|---|
| $\infty$ | $-0.50000$ | $-0.12500$ | $-0.12500$ | 0 |
| 50 | $-0.48029$ | $-0.10615$ | $-0.10596$ | $1.8\times10^{-4}$ |
| 20 | $-0.45181$ | $-0.08177$ | $-0.08074$ | $1.0\times10^{-3}$ |
| 10 | $-0.40705$ | $-0.04993$ | $-0.04653$ | $3.4\times10^{-3}$ |
| 5 | $-0.32681$ | $-0.01211$ | $-0.00410$ | $8.0\times10^{-3}$ |

(Energies in $E_h$.) The $2s$ level lies below $2p$. A perturbative check for $\lambda\gg1$: $-e^{-r/\lambda}/r=-1/r+1/\lambda-r/2\lambda^2+\dots$, so $E\approx E_n+1/\lambda-\langle r\rangle/2\lambda^2$. For $1s$ at $\lambda=50$: $-0.5+0.02-0.0003=-0.4803$, as computed. With $\langle r\rangle_{2s}=6$ and $\langle r\rangle_{2p}=5$ from (4.8), $E_{2p}-E_{2s}\approx1/2\lambda^2=2.0\times10^{-4}$ at $\lambda=50$, close to the table.

Relation to section 5: the Yukawa potential is not $1/r$, the Runge–Lenz vector is no longer conserved, and the SO(4) multiplet splits into its SO(3) components labelled by $\ell$. The direction of the splitting is fixed by a general theorem (Baumgartner, Grosse and Martin 1984): if $\nabla^2V<0$ for all $r>0$, the state with lower $\ell$ lies lower within each Coulomb multiplet, and the reverse if $\nabla^2V>0$. Here $\nabla^2V=-e^{-r/\lambda}/\lambda^2r<0$. By Poisson's equation that sign means the nucleus is surrounded by a screening charge of sign opposite to its own, which is the situation of a valence electron in an atom, so the same ordering $E_{ns}<E_{np}<E_{nd}$ holds in alkali atoms (section 10).

**(d)** Near threshold an s-state extends to enormous radii, so use a large box (`r_max = 2000`, 40000 points) and extrapolate. The computed energies are $-1.72\times10^{-3}$, $-1.99\times10^{-4}$, $-4.8\times10^{-5}$ at $\lambda=0.90,0.86,0.85$. For an s-wave threshold $\sqrt{-E}$ vanishes linearly in $\lambda-\lambda_c$; the last two points give $\sqrt{-E}=0.0141,0.0069$, hence $\lambda_c\approx0.85-0.0069/0.72=0.84\,a_0$. (The literature value is $0.8399\,a_0$.)

This is the same phenomenon as the square-well threshold $V_0a^2>\pi^2\hbar^2/8m$ of section 2.3: a short-range attractive potential in three dimensions binds only if (depth) × (range)$^2$ exceeds a number of order $\hbar^2/m$. For the Yukawa potential depth × range$^2\sim(e^2/4\pi\varepsilon_0\lambda)\lambda^2$, and the condition is $\lambda>0.84\,a_0$. Physically: in a plasma dense enough that the Debye length falls below about one Bohr radius, hydrogen has no bound states at all (pressure ionisation, the Mott transition).

---

## Problem 12 ★★★ — Computational: the Breit–Rabi diagram and atomic clocks

**(a)** Code in the style of script 03:

```python
import numpy as np
from scipy import constants as const

H = const.h
NU_HF = 1420.405751768e6                       # Hz
MU_B = const.physical_constants["Bohr magneton"][0]      # J/T
MU_N = const.physical_constants["nuclear magneton"][0]   # J/T
G_S, G_P = 2.00231930436, 5.5856946893

sx = np.array([[0, 1], [1, 0]]) / 2
sy = np.array([[0, -1j], [1j, 0]]) / 2
sz = np.array([[1, 0], [0, -1]]) / 2
I2 = np.eye(2)
S_dot_I = sum(np.kron(s, s) for s in (sx, sy, sz))       # in units of hbar^2

def levels(B):
    """Four ground-state energies of hydrogen (Hz) in a field B (T)."""
    Hm = (H * NU_HF * S_dot_I + G_S * MU_B * B * np.kron(sz, I2)
          - G_P * MU_N * B * np.kron(I2, sz))
    return np.linalg.eigvalsh(Hm) / H
```

At $B=0$ this returns $-1065.304$ MHz once ($F=0$, $-\tfrac34\nu_{\rm hf}$) and $+355.101$ MHz three times ($F=1$, $+\tfrac14\nu_{\rm hf}$). Plotting `levels(B)` for $0\le B\le0.2$ T shows the triplet fanning out linearly at first, with the $m_F=0$ member curving upward and the singlet curving downward; by 0.2 T ($x\approx4$) the levels have regrouped into two pairs labelled by $m_s=\pm\tfrac12$, at $(-3250.3,-2443.1)$ and $(+2540.1,+3153.3)$ MHz. The splitting within each pair, 807 and 613 MHz, is tending to the high-field value $\tfrac12\nu_{\rm hf}=710$ MHz (shifted by $\pm g_p\mu_NB/h=\pm8.5$ MHz from the proton's own Zeeman energy), which no longer depends on the electron's coupling to the field. This is the Paschen–Back regime of the hyperfine structure.

**(b)** $\hat{\mathbf S}\cdot\hat{\mathbf I}=\hat S_z\hat I_z+\tfrac12(\hat S_+\hat I_-+\hat S_-\hat I_+)$ conserves $m_F=m_s+m_I$.

*$m_F=\pm1$:* the states $\lvert\pm\tfrac12,\pm\tfrac12\rangle$ are alone in their sectors, with $\hat S_z\hat I_z=\hbar^2/4$:

$$
E_{\pm1}=\frac{h\nu_{\rm hf}}{4}\pm\tfrac12(g_s\mu_B-g_p\mu_N)B ,
$$

exactly linear, slope $\pm13.99$ GHz/T.

*$m_F=0$:* in the basis $\{\lvert+\tfrac12,-\tfrac12\rangle,\lvert-\tfrac12,+\tfrac12\rangle\}$, $\hat S_z\hat I_z=-\hbar^2/4$ on both, the flip-flop term has matrix element $\hbar^2/2$, and the Zeeman energies are $\pm\tfrac12(g_s\mu_B+g_p\mu_N)B=\pm\tfrac12h\nu_{\rm hf}x$:

$$
\hat H_{m_F=0}=h\nu_{\rm hf}\begin{pmatrix}-\tfrac14+\tfrac x2&\tfrac12\\ \tfrac12&-\tfrac14-\tfrac x2\end{pmatrix},\qquad
E=h\nu_{\rm hf}\Bigl[-\tfrac14\pm\tfrac12\sqrt{1+x^2}\Bigr].
$$

Numerically, at $B=0.01$ T the matrix gives $(-1079.037,\ 215.190,\ 368.834,\ 495.013)$ MHz and the formulas give the same to all digits shown; likewise at 0.0507 T and 0.2 T. $x=1$ at

$$
B=\frac{h\nu_{\rm hf}}{g_s\mu_B+g_p\mu_N}=\frac{1420.406\ \text{MHz}}{28\,025+42.6\ \text{MHz/T}}=0.0506\ \text{T},
$$

the crossover field quoted in section 8.1.

**(c)** The clock transition frequency is $\nu=\nu_{\rm hf}\sqrt{1+x^2}\approx\nu_{\rm hf}(1+\tfrac12x^2)$, so

$$
\Delta\nu=\frac{(g_s\mu_B+g_p\mu_N)^2}{2h^2\nu_{\rm hf}}B^2=2.773\times10^{11}\ \text{Hz/T}^2\times B^2 .
$$

At 100 nT: $\Delta\nu=2.77$ mHz, a fractional shift of $1.95\times10^{-12}$. A 1 % error in $B$ changes it by 2 %, $5.5\times10^{-5}$ Hz, or $3.9\times10^{-14}$ of the frequency. By contrast the $m_F=\pm1$ states shift by 14.0 Hz per nT, 1.4 kHz at 100 nT, and a 1 % field error would cost 14 Hz, $10^{-8}$ of the frequency. The $m_F=0\leftrightarrow0$ transition has no first-order Zeeman shift, which is the defining property of a "clock transition".

**(d)** For caesium the two $m_F=0$ states mix in the same way (the $2\times2$ block has the same structure for any $I$, with the two states $\lvert m_J=\pm\tfrac12,m_I=\mp\tfrac12\rangle$), and

$$
\Delta\nu=\frac{(g_J-g_I)^2\mu_B^2}{2h^2\nu_{\rm hf}}B^2=\frac{(2.002939\times13.9962\times10^9)^2}{2\times9.19263\times10^9}\ \text{Hz/T}^2=4.2745\times10^{10}\ \text{Hz/T}^2 ,
$$

the standard value $427.45\ \text{Hz/G}^2$. In the Earth's field, $\Delta\nu=4.2745\times10^{10}\times(5\times10^{-5})^2=107$ Hz, a fractional shift of $1.2\times10^{-8}$. Worse, the geomagnetic field varies by tens of nT daily and by more during storms; a 10 nT change alters the shift by $2\times4.27\times10^{10}\times5\times10^{-5}\times10^{-8}=0.043$ Hz, or $5\times10^{-12}$, four orders of magnitude above the accuracy of a fountain clock. Clocks are therefore enclosed in several layers of magnetic shielding and run in a small, uniform, well-measured bias field of order 100 nT, where the shift is $4\times10^{-4}$ Hz and can be calibrated to a part in $10^{16}$ of the clock frequency using the field-sensitive $m_F\neq0$ lines as an in-situ magnetometer. A magnetometer does the opposite: it uses the $m_F\neq0$ sublevels, whose frequencies move by 3.5 Hz/nT, and treats the quadratic term as a nuisance (it produces the "heading error" of alkali magnetometers, because it splits the otherwise equally spaced Zeeman resonances by an orientation-dependent amount).

---

## Problem 13 ★★ — The lowest Landau level in the symmetric gauge

**(a)** With $q>0$, $\boldsymbol\pi=\mathbf p-q\mathbf A$ has $\pi_x=p_x+\tfrac12qBy$, $\pi_y=p_y-\tfrac12qBx$. Then

$$
\pi_x+i\pi_y=-i\hbar(\partial_x+i\partial_y)+\tfrac12qB(y-ix)=-2i\hbar\,\partial_{\bar w}-\tfrac{i}{2}qB\,w .
$$

Here $\sigma=+1$, and $\sqrt{2\hbar qB}=\sqrt2\,\hbar/\ell_B$ with $qB=\hbar/\ell_B^2$, so

$$
\hat a=\frac{\ell_B}{\sqrt2\,\hbar}\Bigl(-2i\hbar\,\partial_{\bar w}-\frac{i\hbar}{2\ell_B^2}w\Bigr)=-i\sqrt2\,\ell_B\Bigl(\partial_{\bar w}+\frac{w}{4\ell_B^2}\Bigr).
$$

Acting on $\psi=f(w)e^{-w\bar w/4\ell_B^2}$: $\partial_{\bar w}f(w)=0$ for analytic $f$, and $\partial_{\bar w}e^{-w\bar w/4\ell_B^2}=-(w/4\ell_B^2)e^{-w\bar w/4\ell_B^2}$, so $\hat a\psi=0$. By (9.5), $\hat H\psi=\tfrac12\hbar\omega_c\psi$: every such function is in the lowest Landau level. The infinite freedom in $f$ is the degeneracy.

**(b)** $\hat L_z=-i\hbar(x\partial_y-y\partial_x)=\hbar(w\partial_w-\bar w\partial_{\bar w})$. On $\psi_p=w^pe^{-w\bar w/4\ell_B^2}$, $w\partial_w$ gives $p-w\bar w/4\ell_B^2$ and $\bar w\partial_{\bar w}$ gives $-w\bar w/4\ell_B^2$; the difference is $p$. So $\hat L_z\psi_p=p\hbar\,\psi_p$.

Norm: $\int\lvert\psi_p\rvert^2d^2r=2\pi\int_0^\infty r^{2p+1}e^{-r^2/2\ell_B^2}dr=\pi(2\ell_B^2)^{p+1}p!$, using $t=r^2/2\ell_B^2$. So

$$
\psi_p=\frac{w^p\,e^{-\lvert w\rvert^2/4\ell_B^2}}{\sqrt{\pi\,p!\,(2\ell_B^2)^{p+1}}},\qquad
\langle r^2\rangle=\frac{(2\ell_B^2)^{p+2}(p+1)!}{(2\ell_B^2)^{p+1}p!}=2(p+1)\,\ell_B^2 .
$$

Note that the canonical angular momentum is positive although a positive charge circulates clockwise about $+\hat{\mathbf z}$: the kinetic angular momentum $m(\mathbf r\times\mathbf v)_z$ is negative, and $\hat L_z$ includes the gauge-dependent piece $q(\mathbf r\times\mathbf A)_z=\tfrac12qBr^2$.

**(c)** $\lvert\psi_p\rvert^2\propto r^{2p}e^{-r^2/2\ell_B^2}$ is maximal at $r_p^2=2p\,\ell_B^2$. The flux through that circle is $B\pi r_p^2=2\pi pB\ell_B^2=2\pi p\hbar/q=p\,h/q=p\,\Phi_0$: successive states enclose one more flux quantum each. The states that fit in a disc of radius $R$ have $r_p<R$, that is $p<R^2/2\ell_B^2$, so

$$
N=\frac{R^2}{2\ell_B^2}=\frac{\pi R^2B}{h/q}=\frac{\Phi}{\Phi_0},
$$

the same as (9.8) found in the Landau gauge with entirely different-looking wavefunctions.

**(d)** $\ell_B=25.66\ \text{nm}/\sqrt{10}=8.11$ nm. $N=eB\,S/h=2.418\times10^{14}\ \text{T}^{-1}\text{m}^{-2}\times10\ \text{T}\times10^{-6}\ \text{m}^2=2.4\times10^9$ states per level per spin orientation.

---

## Problem 14 ★ — Aharonov–Bohm oscillations in a gold ring, and their rotational twin

**(a)** The phase difference between the two arms changes by $2\pi$ when the enclosed flux changes by $\Phi_0=h/e$. With area $S=\pi(0.41\ \mu\text{m})^2=5.28\times10^{-13}\ \text{m}^2$,

$$
\Delta B=\frac{h/e}{S}=\frac{4.1357\times10^{-15}\ \text{Wb}}{5.28\times10^{-13}\ \text{m}^2}=7.8\ \text{mT},
$$

in agreement with the observed 7.6 mT within the uncertainty of the effective area (the ring has finite width, so paths enclose a range of areas). Electrons that go around the ring before interfering enclose twice the flux and give a second harmonic of period $h/2e$: $3.9$ mT.

**(b)** It does not invalidate the identification of the period, which depends only on the enclosed flux, but it means the electrons do experience $\mathbf B$ directly, so the experiment is a demonstration of flux-periodic interference rather than of the pure effect with $\mathbf B=0$ on the path. The field in the wire also dephases different paths, which limits the number of observable oscillations. In the Tonomura experiment the flux is confined inside a toroidal magnet covered by a superconductor, whose Meissner effect guarantees that no field leaks into the region traversed by the electron wave; a phase shift (of $\pi$, because the superconductor quantises the trapped flux in units of $h/2e$) is observed nonetheless.

**(c)** Expand, using $\nabla\cdot(\boldsymbol\Omega\times\mathbf r)=0$ so that $\hat{\mathbf p}$ commutes with the dot product:

$$
\frac{(\hat{\mathbf p}-m\boldsymbol\Omega\times\mathbf r)^2}{2m}=\frac{\hat{\mathbf p}^2}{2m}-(\boldsymbol\Omega\times\mathbf r)\cdot\hat{\mathbf p}+\frac m2(\boldsymbol\Omega\times\mathbf r)^2=\frac{\hat{\mathbf p}^2}{2m}-\boldsymbol\Omega\cdot\hat{\mathbf L}+\frac m2(\boldsymbol\Omega\times\mathbf r)^2 ,
$$

since $(\boldsymbol\Omega\times\mathbf r)\cdot\mathbf p=\boldsymbol\Omega\cdot(\mathbf r\times\mathbf p)$. Hence

$$
\frac{\hat{\mathbf p}^2}{2m}-\boldsymbol\Omega\cdot\hat{\mathbf L}=\frac{(\hat{\mathbf p}-m\boldsymbol\Omega\times\mathbf r)^2}{2m}-\frac m2(\boldsymbol\Omega\times\mathbf r)^2 .
$$

Comparing with (9.1): $q\mathbf A\leftrightarrow m\boldsymbol\Omega\times\mathbf r$, $q\mathbf B=\nabla\times(q\mathbf A)\leftrightarrow2m\boldsymbol\Omega$, and $q\varphi\leftrightarrow-\tfrac12m(\boldsymbol\Omega\times\mathbf r)^2$, the centrifugal potential. The Coriolis force $2m\mathbf v\times\boldsymbol\Omega$ is the "magnetic" force. By (9.9) the phase between two arms enclosing area $S$ is

$$
\Delta\phi=\frac{1}{\hbar}\oint m(\boldsymbol\Omega\times\mathbf r)\cdot d\mathbf l=\frac{2m\Omega S}{\hbar},
$$

the Sagnac phase for matter waves.

**(d)** $M=132.9\times1.6605\times10^{-27}\ \text{kg}=2.207\times10^{-25}$ kg:

$$
\Delta\phi=\frac{2\times2.207\times10^{-25}\times7.292\times10^{-5}\times2.0\times10^{-5}}{1.0546\times10^{-34}}=6.1\ \text{rad}.
$$

For light, $8\pi\Omega S/\lambda c=8\pi\times7.292\times10^{-5}\times2.0\times10^{-5}/(633\times10^{-9}\times2.998\times10^8)=1.9\times10^{-10}$ rad. The ratio is $Mc^2/2\hbar\omega\approx3\times10^{10}$: per unit area an atom interferometer is ten orders of magnitude more sensitive to rotation than an optical one. Optical gyroscopes recover the difference with enormously larger areas (kilometres of fibre, or the 16 m$^2$ of a large ring laser), higher flux and continuous operation; Module 17 compares the two as instruments.
