# Module 10 solutions: Symmetries

Worked solutions to the [problems](problems.md). Equation and section numbers refer to the [README](README.md). Every number was computed in Python with CODATA constants; the code for the two computational problems is given in full and was run as printed.

---

## Problem 1 ★ — Antiunitary operators and the sign of $\hat\Theta^2$

**(a)** Let $\hat\Theta_1$, $\hat\Theta_2$ be antiunitary. Linearity: $\hat\Theta_1\hat\Theta_2(a\lvert\psi\rangle)=\hat\Theta_1(a^*\hat\Theta_2\lvert\psi\rangle)=a\,\hat\Theta_1\hat\Theta_2\lvert\psi\rangle$; two conjugations cancel. Inner products: by (1.2) applied twice,

$$
\langle\hat\Theta_1\hat\Theta_2\phi\vert\hat\Theta_1\hat\Theta_2\psi\rangle=\langle\hat\Theta_2\phi\vert\hat\Theta_2\psi\rangle^{*}=\bigl(\langle\phi\vert\psi\rangle^{*}\bigr)^{*}=\langle\phi\vert\psi\rangle .
$$

A linear operator that preserves all inner products and is invertible is unitary.

**(b)** $\hat K$ conjugates components, so for any matrix $\hat K U\hat K=U^*$ and $\hat K^2=\mathbb 1$. Then $\hat\Theta^2=\hat U\hat K\hat U\hat K=U\,(\hat KU\hat K)=UU^*$.

Suppose $UU^*=c\,\mathbb 1$. Since $UU^*$ is unitary, $\lvert c\rvert=1$. Multiply on the left by $U^{-1}=U^\dagger$: $U^*=c\,U^\dagger$. Take the complex conjugate: $U=c^*\,U^{T}$. Transpose this: $U^T=c^*\,U$. Substitute the second into the first: $U=(c^*)^2U$. Hence $(c^*)^2=1$ and $c=\pm1$.

The result does not depend on the basis or on the phase convention for $\hat\Theta$, because $(e^{i\alpha}\hat\Theta)^2=e^{i\alpha}\hat\Theta e^{i\alpha}\hat\Theta=e^{i\alpha}e^{-i\alpha}\hat\Theta^2$. A unitary symmetry can always be rephased so that its square is $+\mathbb 1$; an antiunitary one cannot, and that is why the sign has physical consequences.

**(c)** From (3.4), $\hat\Theta\lvert j,m\rangle=(-1)^{j-m}\lvert j,-m\rangle$, and since $\hat K$ leaves the basis kets alone the columns of $U$ are these images.

Spin-½, basis $(\uparrow,\downarrow)$: $\uparrow\,\to(-1)^0\downarrow$ and $\downarrow\,\to(-1)^1\uparrow$:

$$
U=\begin{pmatrix}0&-1\\1&0\end{pmatrix}=-i\sigma_y,\qquad UU^*=U^2=\begin{pmatrix}-1&0\\0&-1\end{pmatrix}=-\mathbb 1 .
$$

Spin-1, basis $(m=1,0,-1)$: $\lvert1\rangle\to(-1)^0\lvert-1\rangle$, $\lvert0\rangle\to(-1)^1\lvert0\rangle$, $\lvert-1\rangle\to(-1)^2\lvert1\rangle$:

$$
U=\begin{pmatrix}0&0&1\\0&-1&0\\1&0&0\end{pmatrix},\qquad UU^*=U^2=\mathbb 1 .
$$

Both agree with $\hat\Theta^2=(-1)^{2j}$, eq. (3.5).

---

## Problem 2 ★ — Boosting a thermal neutron

**(a)** $\lambda_0=h/m_nv_0=6.62607\times10^{-34}/(1.67493\times10^{-27}\times2200)=1.798\times10^{-10}$ m $=1.798$ Å. Kinetic energy $\tfrac12m_nv_0^2=4.053\times10^{-21}$ J $=25.30$ meV. The wavenumber is $k_0=m_nv_0/\hbar=3.494$ Å$^{-1}$.

**(b)** With $\mathbf v=-u\hat{\mathbf x}$, (2.6) gives

$$
\psi'(x,t)=\exp\Bigl[\frac i\hbar\bigl(-m_nu\,x-\tfrac12m_nu^2t\bigr)\Bigr]\,e^{i[k_0(x+ut)-\omega_0t]}=e^{i(k'x-\omega't)},
$$

$$
k'=k_0-\frac{m_nu}{\hbar},\qquad\omega'=\omega_0-k_0u+\frac{m_nu^2}{2\hbar} .
$$

Check: $\dfrac{\hbar k'^2}{2m_n}=\dfrac{\hbar k_0^2}{2m_n}-k_0u+\dfrac{m_nu^2}{2\hbar}=\omega'$, so the boosted wave is again a free-particle solution.

Numbers: $m_nu/\hbar=1.588$ Å$^{-1}$, so $k'=3.494-1.588=1.906$ Å$^{-1}$, $\lambda'=2\pi/k'=3.297$ Å, which is $h/(m_n\times1200\ \text{m/s})$ as it should be. The kinetic energy is $\hbar\omega'=7.527$ meV $=\tfrac12m_n(1200\ \text{m/s})^2$.

**(c)** The pressure of a sound wave is a scalar field: its value at a given event is the same for both observers. With $x=x'+ut$, $\cos(kx-\omega t)=\cos[kx'-(\omega-ku)t]$. The wavelength is unchanged and the frequency is Doppler-shifted to $\omega-ku$.

The neutron's wavefunction is not a scalar under boosts: (2.6) multiplies it by $e^{im\mathbf v\cdot\mathbf x/\hbar}$, which changes the wavelength. It must, because the wavelength encodes the momentum, and the momentum of a particle depends on the frame. The sound wave's wavelength is a property of a disturbance in a medium that defines a preferred frame; a matter wave has no medium, and its phase is not an observable field.

**(d)** Write $\psi'=e^{i\varphi}\,\psi(\mathbf x-\mathbf vt,t)$ with $\varphi=(m\mathbf v\cdot\mathbf x-\tfrac12mv^2t)/\hbar$ real. Then $\lvert\psi'\rvert^2=\lvert\psi(\mathbf x-\mathbf vt,t)\rvert^2$: the density is carried along rigidly. For the current, $\nabla\psi'=e^{i\varphi}\bigl[(im\mathbf v/\hbar)\psi+\nabla\psi\bigr]$, so

$$
\psi'^*\nabla\psi'=\frac{im\mathbf v}{\hbar}\lvert\psi\rvert^2+\psi^*\nabla\psi,\qquad
\mathbf j'=\frac\hbar m\,\text{Im}(\psi'^*\nabla\psi')=\mathbf v\,\lvert\psi\rvert^2+\mathbf j,
$$

with $\psi$ and $\mathbf j$ evaluated at $(\mathbf x-\mathbf vt,t)$. This is the Galilean transformation of a current density, $\mathbf j'=\mathbf j+\rho\mathbf v$. The phase factor in (2.6) is exactly what is needed to produce the term $\rho\mathbf v$.

---

## Problem 3 ★ — Atomic levels at trigonal and tetragonal sites

**(a)** From (4.6): $\chi^1(2\pi/3)=\sin\pi/\sin(\pi/3)=0$, $\chi^1(\pi)=\sin(3\pi/2)/\sin(\pi/2)=-1$; $\chi^2(2\pi/3)=\sin(5\pi/3)/\sin(\pi/3)=-1$, $\chi^2(\pi)=\sin(5\pi/2)/\sin(\pi/2)=+1$. The character of a reflection is $(-1)^\ell\chi^\ell(\pi)$: $(-1)(-1)=+1$ for $\ell=1$ and $(+1)(+1)=+1$ for $\ell=2$.

| | $E$ | $2C_3$ | $3\sigma_v$ |
|---|---|---|---|
| $\chi^{\ell=1}$ | 3 | 0 | 1 |
| $\chi^{\ell=2}$ | 5 | $-1$ | 1 |

Reduction with (4.4) and Table 4.1 ($\lvert G\rvert=6$):

- $\ell=1$: $a_{A_1}=\tfrac16(3+0+3)=1$, $a_{A_2}=\tfrac16(3+0-3)=0$, $a_E=\tfrac16(6+0+0)=1$. So $p\to A_1\oplus E$: a singlet ($p_z$) and a doublet ($p_x,p_y$).
- $\ell=2$: $a_{A_1}=\tfrac16(5-2+3)=1$, $a_{A_2}=\tfrac16(5-2-3)=0$, $a_E=\tfrac16(10+2+0)=2$. So $d\to A_1\oplus2E$: a singlet ($d_{z^2}$) and two doublets.

The two $E$ doublets of the $d$ level have the same symmetry, so the crystal field can mix them: the eigenstates are combinations of $(d_{x^2-y^2},d_{xy})$ and $(d_{xz},d_{yz})$ that symmetry alone does not fix. (The same result follows from the last column of Table 4.1.)

**(b)** The classes of $D_4$ lie in the following classes of $O$: $2C_4\subset6C_4$; $C_2=C_4^2\subset3C_2$; $2C_2'$ (about $x$, $y$) $\subset3C_2$; $2C_2''$ (about face diagonals) $\subset6C_2'$. Reading the characters from the table of $O$:

| | $E$ | $2C_4$ | $C_2$ | $2C_2'$ | $2C_2''$ |
|---|---|---|---|---|---|
| $E$ of $O$ | 2 | 0 | 2 | 2 | 0 |
| $T_2$ of $O$ | 3 | $-1$ | $-1$ | $-1$ | 1 |

With $\lvert D_4\rvert=8$:

- $E$: $a_{A_1}=\tfrac18(2+0+2+4+0)=1$, $a_{B_1}=\tfrac18(2-0+2+4-0)=1$, $a_{A_2}=\tfrac18(2+0+2-4-0)=0$, $a_{B_2}=\tfrac18(2-0+2-4+0)=0$, $a_E=\tfrac18(4+0-4)=0$. So $E\to A_1\oplus B_1$.
- $T_2$: $a_{A_1}=\tfrac18(3-2-1-2+2)=0$, $a_{A_2}=\tfrac18(3-2-1+2-2)=0$, $a_{B_1}=\tfrac18(3+2-1-2-2)=0$, $a_{B_2}=\tfrac18(3+2-1+2+2)=1$, $a_E=\tfrac18(6+0+2+0+0)=1$. So $T_2\to B_2\oplus E$.

**(c)** A $d$ level at a tetragonal site splits as $2+3\to(1+1)+(1+2)$: four levels, three singlets and one doublet. Assignments: $d_{z^2}$ is invariant under every operation, $A_1$; $d_{x^2-y^2}$ changes sign under $C_4$ and is even under $C_2'$, $B_1$; $d_{xy}$ changes sign under $C_4$ and under $C_2'$ ($y\to-y$), $B_2$; $(d_{xz},d_{yz})$ are exchanged by $C_4$ and form $E$. Script 03 finds exactly this $1+1+1+2$ pattern numerically (with inversion included the labels become $a_{1g}$, $b_{1g}$, $b_{2g}$, $e_g$ of $D_{4h}$).

---

## Problem 4 ★★ — A Kramers ion and a non-Kramers centre in a magnetic field

**(a)** From Worked example 2 the levels are $\pm\sqrt{D^2+3E^2}$, each doubly degenerate. With $D/h=-5.745$ GHz and $E/h=0.50$ GHz: $\sqrt{33.005+0.750}=5.810$ GHz. The four levels are $-5.810,-5.810,+5.810,+5.810$ GHz, and the zero-field transition moves from $2\lvert D\rvert/h=11.49$ GHz to $11.62$ GHz. No degeneracy is lifted. The strain is a T-even perturbation, and with three electrons $\hat\Theta^2=-1$.

**(b)** With $E=0$ the Hamiltonian is diagonal in $m$: $E_m=D(m^2-\tfrac54)+g\mu_BBm$. The $m=\pm\tfrac32$ doublet (at $D$) splits by $3g\mu_BB$, the $m=\pm\tfrac12$ doublet (at $-D$) by $g\mu_BB$. With $g\mu_BB/h=1.98\times13.996\ \text{GHz/T}\times0.010\ \text{T}=277$ MHz, the splittings are 831 MHz and 277 MHz. Both are linear in $B$ from $B=0$.

**(c)** At $B=0$: the $m=0$ state is at $D(0-\tfrac23)=-1913.3$ MHz. The states $m=\pm1$ have diagonal energy $\tfrac13D=956.7$ MHz and are coupled by $E$ (Worked example 2), giving $956.7\pm5.0$: levels at 951.7 and 961.7 MHz. Three singlets.

With the field, the $\{+1,-1\}$ block is

$$
\begin{pmatrix}\tfrac13D+b&E\\E&\tfrac13D-b\end{pmatrix},\qquad b=g\mu_BB,
$$

with eigenvalues $\tfrac13D\pm\sqrt{E^2+b^2}$. The separation is $2\sqrt{E^2+b^2}$.

At $B=0$: $2E/h=10.0$ MHz. At $B=0.10$ mT: $b/h=2.003\times13.996\ \text{GHz/T}\times10^{-4}\ \text{T}=2.803$ MHz, and the separation is $2\sqrt{25.00+7.86}=11.46$ MHz. The field changed the separation by 1.46 MHz, where a linear Zeeman effect would have given $2b/h=5.61$ MHz. For $b\ll E$ the shift is quadratic, $2\sqrt{E^2+b^2}\approx2E+b^2/E$: the strain-split NV centre is insensitive to small fields to first order, which is why NV magnetometry applies a bias field with $b\gg E$.

**(d)** Since $\lvert\psi\rangle$ is non-degenerate and $[\hat H,\hat\Theta]=0$, $\hat\Theta\lvert\psi\rangle$ is an eigenstate with the same energy and so $\hat\Theta\lvert\psi\rangle=e^{i\alpha}\lvert\psi\rangle$. Apply (1.2) in the form $\langle\hat\Theta\phi\vert\hat\Theta\chi\rangle=\langle\chi\vert\phi\rangle$ with $\lvert\phi\rangle=\lvert\psi\rangle$ and $\lvert\chi\rangle=\hat O\lvert\psi\rangle$:

$$
\langle\hat\Theta\psi\vert\hat\Theta\hat O\psi\rangle=\langle\hat O\psi\vert\psi\rangle=\langle\psi\vert\hat O\vert\psi\rangle
$$

(Hermiticity of $\hat O$). On the left, $\hat\Theta\hat O\lvert\psi\rangle=(\hat\Theta\hat O\hat\Theta^{-1})\hat\Theta\lvert\psi\rangle=-e^{i\alpha}\hat O\lvert\psi\rangle$ and $\langle\hat\Theta\psi\rvert=e^{-i\alpha}\langle\psi\rvert$, so the left side is $-\langle\psi\vert\hat O\vert\psi\rangle$. Hence $\langle\psi\vert\hat O\vert\psi\rangle=0$. $\blacksquare$

Applied to $\hat O=\hat S_z$: a non-degenerate level of a T-invariant Hamiltonian has no magnetic moment and no first-order Zeeman shift.

The proof used $\hat\Theta\lvert\psi\rangle\propto\lvert\psi\rangle$. In a Kramers doublet that is impossible: by (3.6) $\hat\Theta\lvert\psi\rangle$ is orthogonal to $\lvert\psi\rangle$. The same manipulation then gives $\langle\hat\Theta\psi\vert\hat O\vert\hat\Theta\psi\rangle=-\langle\psi\vert\hat O\vert\psi\rangle$: the two members of the doublet have opposite moments, and the doublet splits linearly, as in (b).

---

## Problem 5 ★★ — Is BF$_3$ planar?

**(a)** Characters of the vector representation: $E$: 3; $C_3$: $1+2\cos120^\circ=0$; $C_2$: $1+2\cos180^\circ=-1$; $\sigma_h$: $+1$; $S_3$: $-1+2\cos120^\circ=-2$; $\sigma_v$: $+1$. Atoms left in place: all four by $E$ and $\sigma_h$; the boron only by $C_3$ and $S_3$; the boron and one fluorine by $C_2$ and by $\sigma_v$.

| | $E$ | $2C_3$ | $3C_2$ | $\sigma_h$ | $2S_3$ | $3\sigma_v$ |
|---|---|---|---|---|---|---|
| $N_g$ | 4 | 1 | 2 | 4 | 1 | 2 |
| $\chi_V$ | 3 | 0 | $-1$ | 1 | $-2$ | 1 |
| $\chi_{3N}$ | 12 | 0 | $-2$ | 4 | $-2$ | 2 |

Reduction ($\lvert G\rvert=12$):

- $a_{A_1'}=\tfrac1{12}(12+0-6+4-4+6)=1$
- $a_{A_2'}=\tfrac1{12}(12+0+6+4-4-6)=1$
- $a_{E'}=\tfrac1{12}(24+0+0+8+4+0)=3$
- $a_{A_1''}=\tfrac1{12}(12+0-6-4+4-6)=0$
- $a_{A_2''}=\tfrac1{12}(12+0+6-4+4+6)=2$
- $a_{E''}=\tfrac1{12}(24+0+0-8-4+0)=1$

So $\Gamma_{3N}=A_1'\oplus A_2'\oplus3E'\oplus2A_2''\oplus E''$ (dimension $1+1+6+2+2=12$). From the last column of the table, $\Gamma_V=E'\oplus A_2''$ and $\Gamma_R=A_2'\oplus E''$. By (4.8),

$$
\Gamma_{\rm vib}=A_1'\oplus2E'\oplus A_2'' ,
$$

six coordinates in four frequencies.

**(b)** Infrared: species in $\Gamma_V=E'\oplus A_2''$. Raman: species in the symmetric square of $\Gamma_V$, which by (4.9) or from the quadratic functions in the table is $2A_1'\oplus E'\oplus E''$.

| Species | Number | Infrared | Raman |
|---|---|---|---|
| $A_1'$ | 1 | no | yes |
| $E'$ | 2 | yes | yes |
| $A_2''$ | 1 | yes | no |

Planar: three infrared bands, three Raman bands, two coincidences.

**(c)** Pyramidal ($C_{3v}$): $\Gamma_{\rm vib}=2A_1\oplus2E$, all four infrared and Raman active: four infrared bands, four Raman bands, four coincidences. The observations (one band Raman only, one infrared only, two in both) match the planar prediction exactly and contradict the pyramidal one. Assignment: 888 cm$^{-1}$ is $A_1'$ (the symmetric stretch); 691 cm$^{-1}$ is $A_2''$ (the out-of-plane motion of boron against the fluorines); 1454 and 480 cm$^{-1}$ are the two $E'$ modes (in-plane stretch and bend). BF$_3$ is planar. The structure has been read off from a count of spectral lines.

**(d)** The boron atom lies on every symmetry element, so every operation leaves it in place and its three displacement components transform as the vector representation, $E'\oplus A_2''$. A normal mode of species $A_1'$ can contain no boron displacement, because $A_1'$ does not occur there: in the breathing mode the three fluorines move radially and the boron stays at rest. Its frequency cannot depend on the boron mass. In the $A_2''$ and $E'$ modes the boron moves, and their frequencies shift with the isotope.

---

## Problem 6 ★★ — Nuclear polarisation in the Wu experiment

**(a)** $T^*=\mu B/k_B=3.799\times3.658\times10^{-4}\ \text{K/T}\times10\ \text{T}=13.9$ mK. The populations are $p_m\propto e^{ym/I}$ with $y=\mu B/k_BT=T^*/T$, and

$$
P=\frac{\langle m\rangle}{I}=\frac{2I+1}{2I}\coth\Bigl(\frac{2I+1}{2I}y\Bigr)-\frac{1}{2I}\coth\Bigl(\frac{y}{2I}\Bigr)
$$

(the Brillouin function; for $y\ll1$, $P\approx\frac{I+1}{3I}y$).

| $T$ | $y$ | $P$ |
|---|---|---|
| 1 K | 0.0139 | 0.0056 |
| 10 mK | 1.39 | 0.48 |
| 3 mK | 4.63 | 0.87 |

(The values were checked by summing over the eleven substates directly.) Even at 1 K, in a field at the nucleus of 10 T, the nuclei are essentially unpolarised: nuclear moments are two thousand times smaller than electronic ones. The experiment needed millikelvin temperatures, reached by adiabatic demagnetisation of the paramagnetic salt itself.

**(b)** $W(\pi)/W(0)=(1-AP\beta)/(1+AP\beta)$ with $A=-1$ and $\beta=v/c=0.6$, that is $(1+0.6P)/(1-0.6P)$:

| $T$ | $W(\pi)/W(0)$ |
|---|---|
| 1 K | 1.007 |
| 10 mK | 1.82 |
| 3 mK | 3.18 |

At millikelvin temperatures the effect is of order one: more electrons leave opposite to the nuclear spin than along it.

**(c)** Reversing the field reverses the nuclear polarisation $\langle\hat{\mathbf J}\rangle$ and leaves the detector, and so the detected momentum direction $\mathbf p_e$, where it was. A change in rate means the rate depends on the sign of $\langle\hat{\mathbf J}\rangle\cdot\mathbf p_e$. Under parity $\mathbf p_e\to-\mathbf p_e$ (polar) and $\mathbf J\to\mathbf J$ (axial), so $\hat{\mathbf J}\cdot\hat{\mathbf p}_e$ is a pseudoscalar. If the decay Hamiltonian commuted with $\hat\Pi$, then starting from the polarised nuclear state (which has definite parity) the distribution of final states would be invariant under $\mathbf p_e\to-\mathbf p_e$ at fixed $\mathbf J$, that is $W(\theta)=W(\pi-\theta)$, and a term in $\cos\theta$ would be forbidden. The observed asymmetry is a non-zero expectation value of the pseudoscalar $\hat{\mathbf J}\cdot\hat{\mathbf p}_e$, so parity is not a symmetry of the weak interaction. In mirror language: the mirror image of the experiment has the electrons leaving preferentially *along* the spin, and that process does not occur.

**(d)** A distribution in even powers of $\cos\theta$ satisfies $W(\theta)=W(\pi-\theta)$ whether or not parity is conserved; it depends on the alignment of the nuclei (on $\langle m^2\rangle$), not on the sense of the polarisation. The $\gamma$ decay is electromagnetic and conserves parity, so nothing else is possible for it. Its anisotropy therefore measures how well ordered the nuclear spins are, which gives the temperature and hence $P$, and it does so independently of the effect being tested. The disappearance of the $\gamma$ anisotropy as the crystal warmed, in step with the disappearance of the $\beta$ asymmetry, tied the asymmetry to the nuclear polarisation.

---

## Problem 7 ★★ — What a neutron EDM experiment has to resolve

**(a)** With both fields along $z$, $\hat H=-(\mu_nB\pm d_n\mathcal E)\hat\sigma_z$, upper sign for parallel fields. The two spin states are separated by $2\lvert\mu_nB\pm d_n\mathcal E\rvert$, and the precession frequency is this divided by $h$:

$$
h\nu_{\parallel}=2\lvert\mu_nB+d_n\mathcal E\rvert,\qquad h\nu_{\text{anti}}=2\lvert\mu_nB-d_n\mathcal E\rvert,\qquad\lvert\nu_\parallel-\nu_{\text{anti}}\rvert=\frac{4\lvert d_n\rvert\mathcal E}{h},
$$

since $\lvert d_n\mathcal E\rvert\ll\lvert\mu_nB\rvert$. At the bound, $d_n\mathcal E=1.8\times10^{-26}\ e\,\text{cm}\times1.1\times10^{4}$ V/cm $=1.98\times10^{-22}$ eV, and

$$
\Delta\nu=\frac{4\times1.98\times10^{-22}\ \text{eV}}{4.1357\times10^{-15}\ \text{eV s}}=1.9\times10^{-7}\ \text{Hz}.
$$

**(b)** $\nu_L=29.165\ \text{MHz/T}\times1.0\times10^{-6}$ T $=29.2$ Hz, so $\Delta\nu/\nu_L=6.6\times10^{-9}$. A change in the magnetic field of $\delta B=\Delta\nu/(\lvert\gamma_n\rvert/2\pi)=6.6\times10^{-15}$ T $=6.6$ fT, correlated with the reversal of the electric field, would look the same. That is $10^{-10}$ of the Earth's field. The experiment therefore needs magnetic shielding, a magnetometer occupying the same volume as the neutrons (a co-magnetometer of $^{199}$Hg atoms was used), and control of every effect by which reversing a high voltage can change the magnetic field, such as leakage currents.

**(c)**

| Quantity | P | T |
|---|---|---|
| $\mathbf B$ (axial; produced by currents) | $+$ | $-$ |
| $\boldsymbol{\mathcal E}$ (polar; produced by charges) | $-$ | $+$ |
| $\hat{\boldsymbol\sigma}$ (angular momentum) | $+$ | $-$ |
| $\hat{\boldsymbol\sigma}\cdot\mathbf B$ | $+$ | $+$ |
| $\hat{\boldsymbol\sigma}\cdot\boldsymbol{\mathcal E}$ | $-$ | $-$ |

The magnetic term is invariant under both. The electric term is odd under each separately (and even under PT): a non-zero $d_n$ requires violation of P and of T.

**(d)** $2\pi\,\Delta\nu\,T=2\pi\times1.915\times10^{-7}\times180=2.2\times10^{-4}$ rad per cycle. To resolve it with $\delta\varphi\approx1/\sqrt N$ needs $N\approx1/(2.2\times10^{-4})^2=2\times10^{7}$ detected neutrons at unit signal-to-noise. Ultracold-neutron sources deliver of order $10^4$ neutrons per cycle, so reaching and passing this sensitivity takes many thousands of cycles: the bound is the result of years of data.

---

## Problem 8 ★★ — Counting the components of property tensors

**(a)** $\chi_V$ for rotations by $0$, $2\pi/3$, $\pi$, $\pi/2$ is $3$, $0$, $-1$, $1$. For $\chi_S$ we need the class of $g^2$: $C_3^2$ is again a three-fold rotation; $C_2^2=E$; $C_4^2=C_2$.

- $E$: $\chi_S=\tfrac12(9+3)=6$
- $C_3$: $\tfrac12(0+0)=0$
- $C_2$ (any two-fold rotation): $\tfrac12(1+3)=2$
- $C_4$: $\tfrac12(1+(-1))=0$

Group averages:

- $O$: $\tfrac1{24}(6+8\cdot0+3\cdot2+6\cdot0+6\cdot2)=\tfrac{24}{24}=1$
- $D_4$: $\tfrac18(6+2\cdot0+2+2\cdot2+2\cdot2)=\tfrac{16}8=2$
- $D_2$: $\tfrac14(6+2+2+2)=3$
- $C_2$: $\tfrac12(6+2)=4$

**(b)** For $D_4$, $\chi_{\rm el}(g)=\tfrac12[\chi_S(g)^2+\chi_S(g^2)]$ with $\chi_S$ from (a):

- $E$: $\tfrac12(36+6)=21$
- $C_4$ ($g^2=C_2$): $\tfrac12(0+2)=1$
- $C_2$, $C_2'$, $C_2''$ ($g^2=E$): $\tfrac12(4+6)=5$

$$
n_{\rm el}=\tfrac18(21+2\cdot1+5+2\cdot5+2\cdot5)=\tfrac{48}{8}=6 ,
$$

the constants $c_{11},c_{12},c_{13},c_{33},c_{44},c_{66}$ of a tetragonal crystal of the higher Laue class (stishovite, rutile), as in the table of Section 8.3.

**(c)** $D_4$: $\tfrac18(3+2\cdot1+(-1)+2(-1)+2(-1))=0$. $C_{4v}$: the mirrors have $\chi_V=-1+2\cos0=+1$, so $\tfrac18(3+2\cdot1+(-1)+2\cdot1+2\cdot1)=1$. A crystal of class $4mm$ ($C_{4v}$) has one invariant polar vector, along the four-fold axis, and can carry a spontaneous polarisation; a crystal of class $422$ ($D_4$) cannot, because its two-fold axes perpendicular to $z$ reverse any vector along $z$. Both lack an inversion centre, which shows that the absence of inversion is necessary but not sufficient for a polar axis.

**(d)** The permittivity at optical frequencies is a symmetric second-rank tensor. One independent component (cubic) means $\varepsilon_{ij}=\varepsilon\,\delta_{ij}$: the crystal is optically isotropic, with a single refractive index. Two (tetragonal, and likewise trigonal and hexagonal) means one value along the principal axis and another perpendicular to it: uniaxial. Three (orthorhombic) means three principal values with axes fixed by symmetry: biaxial. Four (monoclinic) means three principal values and one angle that orients two of the principal axes in the plane normal to the two-fold axis: biaxial, with an orientation that symmetry leaves free and that varies with wavelength.

The same cubic crystal has three elastic constants where an isotropic solid has two, so its elastic wave speeds depend on direction, with anisotropy measured by $2c_{44}/(c_{11}-c_{12})\ne1$. The difference is the rank of the tensor: a rank-2 symmetric tensor contains harmonics of degree 0 and 2 only, and a cubic group has no invariant of degree 2; a rank-4 elastic tensor also contains degree 4, where the cubic invariant $x^4+y^4+z^4-\tfrac35r^4$ appears (Section 8.3).

---

## Problem 9 ★★ — The Gell-Mann–Okubo relation

**(a)** Evaluate $I(I+1)-\tfrac14Y^2$: for $N$ and $\Xi$ it is $\tfrac34-\tfrac14=\tfrac12$; for $\Lambda$, 0; for $\Sigma$, 2. So

$$
m_N=a+b+\tfrac12c,\qquad m_\Xi=a-b+\tfrac12c,\qquad m_\Lambda=a,\qquad m_\Sigma=a+2c .
$$

Then $2(m_N+m_\Xi)=4a+2c$ and $3m_\Lambda+m_\Sigma=4a+2c$:

$$
2(m_N+m_\Xi)=3m_\Lambda+m_\Sigma .
$$

**(b)** Left side: $2(938.92+1318.28)=4514.4$ MeV. Right side: $3\times1115.68+1193.15=4540.2$ MeV. They differ by 25.8 MeV, or 0.57 %. Solving for the $\Lambda$: $m_\Lambda=\tfrac13[2(m_N+m_\Xi)-m_\Sigma]=1107.1$ MeV, against 1115.7 MeV measured (0.8 % low). The splittings being described are of order 100 to 400 MeV, so a first-order symmetry-breaking formula accounts for them to better than a tenth.

**(c)** With $I=1+\tfrac12Y$: $I(I+1)-\tfrac14Y^2=(1+\tfrac12Y)(2+\tfrac12Y)-\tfrac14Y^2=2+\tfrac32Y$. The mass is linear in $Y$,

$$
M=(a+2c)+(b+\tfrac32c)\,Y ,
$$

so the four isospin multiplets are equally spaced. The measured spacings are $1384.6-1232=152.6$ MeV and $1533.4-1384.6=148.8$ MeV, mean 150.7 MeV. Prediction: $m_{\Omega}=1533.4+150.7=1684$ MeV. Measured: 1672.5 MeV, a difference of 0.7 %. In 1962 this was a prediction of a particle not yet seen, with its mass, strangeness $-3$ and, because the mass lies below every threshold for strong decay, a long weak-decay lifetime. It was found in 1964.

**(d)** The mass operator is an octet tensor operator $\hat T^{\mathbf 8}$, and its matrix elements within a multiplet $R$ are governed by the number of times $R$ occurs in $\mathbf 8\otimes R$, the multiplicity $n$ of (5.2). In $\mathbf 8\otimes\mathbf 8$ the octet occurs twice, so within the baryon octet there are two independent reduced matrix elements (the constants $b$ and $c$; in the particle-physics literature, the $F$ and $D$ couplings). In $\mathbf 8\otimes\mathbf{10}$ the decuplet occurs once, so within the decuplet there is one, and the splitting is proportional to a single operator, $Y$. This is a case where the general form (5.4) with $n>1$ is needed; it never arises for SU(2).

---

## Problem 10 ★★ — The size of CP violation from kaon decay rates

**(a)** Partial widths are branching ratio over lifetime. With equal phase space the rates are in the ratio of the squared amplitudes:

$$
\lvert\eta_{+-}\rvert^2=\frac{B(K_L\to\pi^+\pi^-)/\tau_L}{B(K_S\to\pi^+\pi^-)/\tau_S}=\frac{1.967\times10^{-3}/5.116\times10^{-8}\ \text{s}}{0.6920/8.954\times10^{-11}\ \text{s}}=\frac{3.845\times10^{4}\ \text{s}^{-1}}{7.728\times10^{9}\ \text{s}^{-1}}=4.975\times10^{-6},
$$

so $\lvert\eta_{+-}\rvert=2.23\times10^{-3}$.

**(b)** $c\tau_S=2.684$ cm and $c\tau_L=15.34$ m. At 1.0 GeV/$c$, $\beta\gamma=p/mc=1000/497.6=2.010$, so the mean decay lengths are $\beta\gamma c\tau=5.39$ cm and 30.8 m. After 15 m the surviving fractions are $e^{-1500/5.39}=e^{-278}\approx10^{-121}$ for $K_S$ and $e^{-15/30.8}=0.61$ for $K_L$. A few metres of flight path remove the short-lived component completely; what remains is, to any accuracy one could want, a pure $K_L$ beam.

**(c)** If CP were conserved, the two states with definite lifetimes would be CP eigenstates, and each could decay only to final states of its own CP. The short-lived state decays to two pions, CP $=+1$. The long-lived state, which decays hadronically to three pions with CP $=-1$, would then have CP $=-1$ and could never decay to $\pi^+\pi^-$. In a beam that contains only $K_L$, any $\pi^+\pi^-$ decay (two oppositely charged tracks whose invariant mass is the kaon mass and whose total momentum points along the beam) is therefore a transition between states of opposite CP. The measured amplitude ratio is small, $2.2\times10^{-3}$, but not zero. Either the $K_L$ is not a CP eigenstate (it contains a small admixture of the CP-even state; this is the dominant effect) or the decay amplitude itself violates CP; both occur.

**(d)** By the CPT theorem the combined operation CPT is an exact symmetry of any local Lorentz-invariant quantum field theory. If CP is violated and CPT is not, T must be violated by the same interaction. T violation in the neutral-kaon system has also been observed directly, as a difference between the rates of $K^0\to\bar K^0$ and $\bar K^0\to K^0$.

---

## Problem 11 ★★★ — Computational: the vibrations of methane

Append the following to `code/01_point_groups_and_vibrations.py`. It uses the script's functions `rot`, `mirror`, `close_group`, `conjugacy_classes`, `character_table`, `check_table`, `index_of`, `bond`, `angle`, `analyse` and its dictionary `GROUPS`.

```python
# --- Problem 11: methane, point group Td -------------------------------------
TD = close_group([-rot(EZ, np.pi / 2), rot([1, 1, 1], 2 * np.pi / 3)])  # S4 about z, C3 about [111]
SIGMA_D = mirror([1, -1, 0])  # one of the six diagonal mirror planes


def name_td(chi_of):
    """Mulliken label in Td from the dimension and the character on sigma_d."""
    key = (round(chi_of(np.eye(3)).real), round(chi_of(SIGMA_D).real))
    return {(1, 1): "A1", (1, -1): "A2", (2, 0): "E", (3, -1): "T1", (3, 1): "T2"}[key]


classes = conjugacy_classes(TD)
chi = character_table(TD, classes)
size, dims = check_table(TD, classes, chi)  # asserts (4.2) and (4.3)
cls_of = {i: c for c, cl in enumerate(classes) for i in cl}
labels = [name_td(lambda g, row=row: row[cls_of[index_of(TD, g)]]) for row in chi]
GROUPS["Td"] = dict(elems=TD, classes=classes, chi=chi, size=size, labels=labels)
print("\nTd: order", len(TD), " class sizes", size, " tr(g) per class",
      [int(round(np.trace(TD[c[0]]))) for c in classes])
for lab, row in zip(labels, chi):
    print(f"   {lab:3s}", np.round(row.real).astype(int))

R_CH = 1.087 * ANG  # C-H bond length, m
X_CH4 = np.array([[0, 0, 0], [1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]]) * R_CH / np.sqrt(3)
PAIRS = [(1, 2), (1, 3), (1, 4), (2, 3), (2, 4), (3, 4)]
K_R, K_THETA = 505.25, 5.00e-19  # N/m, J/rad^2


def build_methane(m_h):
    coords = [bond(0, i) for i in range(1, 5)] + [angle(i, 0, j) for i, j in PAIRS]
    fmat = np.diag([K_R] * 4 + [K_THETA] * 6)
    return X_CH4, np.array([M_C] + [m_h] * 4), coords, fmat


_build = build
for label, m_h in (("CH4", M_H), ("CD4", 2.01410 * AMU)):
    build = lambda name, m_h=m_h: build_methane(m_h) if name == "CH4" else _build(name)
    levels, _, _, gamma = analyse("CH4", "Td", np.array([-0.4, 0.1, 0.1, 0.1, 0.1]))
    assert gamma == "A1 + E + 2T2"
    assert [(lv["deg"], lv["irrep"], lv["ir"], lv["raman"]) for lv in levels] == [
        (3, "T2", True, True), (2, "E", False, True), (1, "A1", False, True), (3, "T2", True, True)]
    print(label, "wavenumbers:", np.round([lv["wn"] for lv in levels], 1))
build = _build
nu1 = np.sqrt(K_R / M_H) / (2 * np.pi * C_CM)
print(f"sqrt(k_r/m_H)/(2 pi c) = {nu1:.1f} cm^-1;  CD4: {nu1 * np.sqrt(1.00783 / 2.01410):.1f} cm^-1")
```

The function `analyse` already asserts that the translations and rotations have zero frequency, that every level is a single irrep whose dimension equals its degeneracy, that the classification of the eigenvectors agrees with the reduction (4.4)–(4.8), and that the infrared rule agrees with a numerical dipole derivative. The effective charges passed to it serve only that last test.

**(a)** Output:

```text
Td: order 24  class sizes [1 6 8 3 6]  tr(g) per class [3, -1, 0, -1, 1]
   A1  [1 1 1 1 1]
   A2  [ 1 -1  1  1 -1]
   E   [ 2  0 -1  2  0]
   T2  [ 3 -1  0 -1  1]
   T1  [ 3  1  0 -1 -1]
```

The classes, in the order found, are $E$, $6S_4$ (trace $-1$), $8C_3$ (trace 0), $3C_2$ (trace $-1$) and $6\sigma_d$ (trace $+1$). In the conventional order:

| $T_d$ | $E$ | $8C_3$ | $3C_2$ | $6S_4$ | $6\sigma_d$ |
|---|---|---|---|---|---|
| $A_1$ | 1 | 1 | 1 | 1 | 1 |
| $A_2$ | 1 | 1 | 1 | $-1$ | $-1$ |
| $E$ | 2 | $-1$ | 2 | 0 | 0 |
| $T_1$ | 3 | 0 | $-1$ | 1 | $-1$ |
| $T_2$ | 3 | 0 | $-1$ | $-1$ | 1 |

Five classes, five irreps, $1+1+4+9+9=24$. The table is the same as that of $O$ (the two groups are isomorphic), but the vector $(x,y,z)$ belongs to $T_2$ in $T_d$ and to $T_1$ in $O$, because the classes of order 6 contain improper operations here.

**(b)** The script prints `CH4 in Td: Gamma_vib = A1 + E + 2T2`. By hand: atoms left in place $N_g=(5,2,1,1,3)$ for $(E,8C_3,3C_2,6S_4,6\sigma_d)$ (a $C_3$ fixes C and the H on its axis; $C_2$ and $S_4$ fix only C; a $\sigma_d$ contains C and two H). $\chi_V=(3,0,-1,-1,1)$, so $\chi_{3N}=(15,0,-1,-1,3)$ and

- $a_{A_1}=\tfrac1{24}(15+0-3-6+18)=1$
- $a_{A_2}=\tfrac1{24}(15+0-3+6-18)=0$
- $a_E=\tfrac1{24}(30+0-6+0+0)=1$
- $a_{T_1}=\tfrac1{24}(45+0+3-6-18)=1$
- $a_{T_2}=\tfrac1{24}(45+0+3+6+18)=3$

$\Gamma_{3N}=A_1\oplus E\oplus T_1\oplus3T_2$. Translations are $\Gamma_V=T_2$ and rotations $\Gamma_R=T_1$ (character $\det(g)\chi_V$), so

$$
\Gamma_{\rm vib}=A_1\oplus E\oplus2T_2 ,
$$

nine coordinates in four frequencies.

**(c)** Output for CH$_4$:

```text
CH4 in Td: Gamma_vib = A1 + E + 2T2
   vector (x,y,z) spans      : T2
   symmetric square spans    : A1 + E + T2
     1305.9 cm^-1  x3  T2   IR yes  Raman yes
     1462.2 cm^-1  x2  E    IR no   Raman yes
     2917.0 cm^-1  x1  A1   IR no   Raman yes
     3082.3 cm^-1  x3  T2   IR yes  Raman yes
```

| Computed (cm$^{-1}$) | Observed (cm$^{-1}$) | Degeneracy | Species | Infrared | Raman |
|---|---|---|---|---|---|
| 1305.9 | 1306 | 3 | $T_2$ | yes | yes |
| 1462.2 | 1534 | 2 | $E$ | no | yes |
| 2917.0 | 2917 | 1 | $A_1$ | no | yes |
| 3082.3 | 3019 | 3 | $T_2$ | yes | yes |

Methane has two infrared bands (the two $T_2$ modes, at 3019 and 1306 cm$^{-1}$; the second, at 7.7 µm, is the one responsible for most of its greenhouse effect) and four Raman bands. There is no inversion centre, so mutual exclusion does not apply and the $T_2$ modes appear in both spectra.

**(d)** The two unfitted frequencies are 1462 against 1534 cm$^{-1}$ ($-4.7$ %) and 3082 against 3019 cm$^{-1}$ ($+2.1$ %). A two-constant force field without interaction terms gets the pattern exactly, as symmetry guarantees for any $T_d$-invariant potential, and the positions to a few per cent.

The $A_1$ mode: the carbon atom lies on every symmetry element, so its displacement transforms as $\Gamma_V=T_2$ and cannot appear in a mode of species $A_1$. The only totally symmetric motion of the four hydrogens is the breathing mode, in which each moves along its own bond by the same amount $s$. Every bond stretches by $s$ and every H–C–H angle is unchanged, so the potential energy is $4\cdot\tfrac12k_rs^2$ and the kinetic energy $4\cdot\tfrac12m_{\rm H}\dot s^2$:

$$
\tilde\nu_1=\frac{1}{2\pi c}\sqrt{\frac{k_r}{m_{\rm H}}}=2917.0\ \text{cm}^{-1},
$$

independent of the carbon mass and of $k_\theta$, as the last line of output confirms. In CD$_4$ with the same force field it becomes $2917.0\times\sqrt{1.00783/2.01410}=2063.4$ cm$^{-1}$, which is what the full calculation prints (`CD4 wavenumbers: [ 980.2 1034.3 2063.4 2298.3]`). The other modes shift by smaller factors because the carbon atom takes part in them.

---

## Problem 12 ★★★ — Computational: piezoelectricity in the 32 crystal classes

Append the following to `code/03_crystal_field_and_elastic_classes.py`. It uses the script's `rot`, `close_group`, `chi_elastic`, `count_by_projector`, `INV`, `EX` and `EZ`.

```python
# --- Problem 12: the 32 crystal classes --------------------------------------
def mirror(normal):
    """Reflection in the plane through the origin with the given normal."""
    n = np.asarray(normal, float) / np.linalg.norm(normal)
    return np.eye(3) - 2 * np.outer(n, n)


def cn(n):
    return rot(EZ, 2 * np.pi / n)


C2X, C3D = rot(EX, np.pi), rot([1, 1, 1], 2 * np.pi / 3)
CLASSES = {  # international symbol (Schoenflies): generators, expected order
    "1 (C1)": ([], 1), "-1 (Ci)": ([INV], 2),
    "2 (C2)": ([cn(2)], 2), "m (Cs)": ([mirror(EZ)], 2), "2/m (C2h)": ([cn(2), INV], 4),
    "222 (D2)": ([cn(2), C2X], 4), "mm2 (C2v)": ([cn(2), mirror(EX)], 4), "mmm (D2h)": ([cn(2), C2X, INV], 8),
    "4 (C4)": ([cn(4)], 4), "-4 (S4)": ([-cn(4)], 4), "4/m (C4h)": ([cn(4), INV], 8),
    "422 (D4)": ([cn(4), C2X], 8), "4mm (C4v)": ([cn(4), mirror(EX)], 8),
    "-42m (D2d)": ([-cn(4), C2X], 8), "4/mmm (D4h)": ([cn(4), C2X, INV], 16),
    "3 (C3)": ([cn(3)], 3), "-3 (S6)": ([cn(3), INV], 6), "32 (D3)": ([cn(3), C2X], 6),
    "3m (C3v)": ([cn(3), mirror(EX)], 6), "-3m (D3d)": ([cn(3), C2X, INV], 12),
    "6 (C6)": ([cn(6)], 6), "-6 (C3h)": ([cn(3), mirror(EZ)], 6), "6/m (C6h)": ([cn(6), INV], 12),
    "622 (D6)": ([cn(6), C2X], 12), "6mm (C6v)": ([cn(6), mirror(EX)], 12),
    "-6m2 (D3h)": ([cn(3), mirror(EZ), C2X], 12), "6/mmm (D6h)": ([cn(6), C2X, INV], 24),
    "23 (T)": ([cn(2), C3D], 12), "m-3 (Th)": ([cn(2), C3D, INV], 24), "432 (O)": ([cn(4), C3D], 24),
    "-43m (Td)": ([-cn(4), C3D], 24), "m-3m (Oh)": ([cn(4), C3D, INV], 48)}


def chi_s(g):
    return (np.trace(g) ** 2 + np.trace(g @ g)) / 2


def average(elems, f):
    val = sum(f(g) for g in elems) / len(elems)
    assert abs(val - round(val)) < 1e-9
    return int(round(val))


table = {}
print("\nclass          |G|  inversion  polar  piezo  elastic")
for name, (gens, order) in CLASSES.items():
    elems = close_group(gens)
    assert len(elems) == order
    centro = any(np.allclose(g, INV) for g in elems)
    n_vec = average(elems, np.trace)
    n_piezo = average(elems, lambda g: np.trace(g) * chi_s(g))
    n_el = average(elems, chi_elastic)
    # Laue class: add the inversion, then keep the proper rotations
    laue = close_group(gens + [INV])
    proper = [g for g in laue if np.linalg.det(g) > 0]
    assert n_el == average(proper, chi_elastic) == count_by_projector(proper)[0]
    assert not (centro and (n_vec or n_piezo)), "odd-rank tensors vanish with an inversion centre"
    table[name] = (order, centro, n_vec, n_piezo, n_el)
    print(f"{name:13s} {order:3d}  {'yes' if centro else 'no ':9s}  {n_vec:5d}  {n_piezo:5d}  {n_el:7d}")

n_centro = sum(t[1] for t in table.values())
piezo = [k for k, t in table.items() if t[3] > 0]
polar = [k for k, t in table.items() if t[2] > 0]
odd_one = [k for k, t in table.items() if not t[1] and t[3] == 0]
print(f"\n{len(table)} classes, {n_centro} with inversion, {len(piezo)} piezoelectric, {len(polar)} polar")
print("no inversion centre and not piezoelectric:", odd_one)
assert (len(table), n_centro, len(piezo), len(polar)) == (32, 11, 20, 10) and odd_one == ["432 (O)"]
assert table["32 (D3)"][3] == 2 and table["1 (C1)"][3] == 18

# independent check for quartz: rank of the group average on tensors d_ijk = d_ikj
quartz = close_group(CLASSES["32 (D3)"][0])
avg = sum(np.einsum("ia,jb,kc->ijkabc", g, g, g) for g in quartz).reshape(27, 27) / len(quartz)
eye = np.eye(3)
sym = (np.einsum("ia,jb,kc->ijkabc", eye, eye, eye) + np.einsum("ia,jc,kb->ijkabc", eye, eye, eye)).reshape(27, 27) / 2
assert np.linalg.matrix_rank(avg @ sym, tol=1e-9) == 2
print("quartz: projector rank 2")
```

Output:

```text
class          |G|  inversion  polar  piezo  elastic
1 (C1)          1  no             3     18       21
-1 (Ci)         2  yes            0      0       21
2 (C2)          2  no             1      8       13
m (Cs)          2  no             2     10       13
2/m (C2h)       4  yes            0      0       13
222 (D2)        4  no             0      3        9
mm2 (C2v)       4  no             1      5        9
mmm (D2h)       8  yes            0      0        9
4 (C4)          4  no             1      4        7
-4 (S4)         4  no             0      4        7
4/m (C4h)       8  yes            0      0        7
422 (D4)        8  no             0      1        6
4mm (C4v)       8  no             1      3        6
-42m (D2d)      8  no             0      2        6
4/mmm (D4h)    16  yes            0      0        6
3 (C3)          3  no             1      6        7
-3 (S6)         6  yes            0      0        7
32 (D3)         6  no             0      2        6
3m (C3v)        6  no             1      4        6
-3m (D3d)      12  yes            0      0        6
6 (C6)          6  no             1      4        5
-6 (C3h)        6  no             0      2        5
6/m (C6h)      12  yes            0      0        5
622 (D6)       12  no             0      1        5
6mm (C6v)      12  no             1      3        5
-6m2 (D3h)     12  no             0      1        5
6/mmm (D6h)    24  yes            0      0        5
23 (T)         12  no             0      1        3
m-3 (Th)       24  yes            0      0        3
432 (O)        24  no             0      0        3
-43m (Td)      24  no             0      1        3
m-3m (Oh)      48  yes            0      0        3

32 classes, 11 with inversion, 20 piezoelectric, 10 polar
no inversion centre and not piezoelectric: ['432 (O)']
quartz: projector rank 2
```

**(a)** The 32 groups have the orders listed, and 11 of them contain the inversion. Those 11 are the Laue classes.

**(b)** Twenty crystal classes are piezoelectric. With an inversion centre the count is zero for a simple reason: the inversion multiplies a tensor of odd rank by $-1$, so the only invariant one is zero (in the formula, $\chi_V\chi_S$ is odd under $g\to-g$ and the sum cancels in pairs). Of the 21 classes without an inversion centre, one is still not piezoelectric: 432 ($O$). Its proper rotations alone are numerous enough to average every third-rank tensor symmetric in two indices to zero. Absence of an inversion centre is necessary, not sufficient.

$\alpha$-Quartz (class 32) has two independent piezoelectric constants, conventionally $d_{11}$ and $d_{14}$, which the projector rank confirms. A triclinic crystal of class 1 has all $3\times6=18$.

**(c)** Ten classes are polar: 1, 2, $m$, $mm2$, 4, $4mm$, 3, $3m$, 6, $6mm$. These are the classes that can be pyroelectric and ferroelectric. Each has one invariant vector (along the unique axis), except $m$, which has two (any vector in the mirror plane), and 1, which has three. Every polar class is piezoelectric, and not conversely: quartz is piezoelectric and not pyroelectric.

**(d)** The last column takes only the values 21, 13, 9, 7, 6, 5, 3 and is the same for every group in a Laue class; the script asserts that it equals the count for the proper rotations of the group obtained by adding the inversion, both from the character formula (8.3) and from the rank of the projector. An even-rank tensor does not see the inversion, so elasticity distinguishes 11 Laue classes (and only 8 distinct numbers of constants), while an odd-rank property such as piezoelectricity distinguishes many more of the 32 classes. That is why the elastic tensor cannot tell quartz from a centrosymmetric trigonal crystal, and a piezoelectric measurement can.

---

## Problem 13 ★★ — Find the errors

**(a)** The selection rule (3.2) forbids a dipole moment in a state of definite parity, and the statement assumes that the 1.85 D refers to such a state. It does not. The 1.85 D is the dipole moment in the frame fixed to the molecule. The rotational eigenstates of a free water molecule have definite parity and $\langle\hat{\mathbf d}\rangle=0$ in the laboratory: the dipole points in all directions with a symmetric distribution. Levels of opposite parity are separated only by rotational energies (of order 10 cm$^{-1}$), so the molecule is highly polarisable, and once $d\mathcal E$ exceeds the spacing the response is that of a rigid dipole. The "permanent" moment is a transition moment between close-lying states of opposite parity. Electromagnetism conserves parity.

**(b)** The conclusion (optical transitions are vertical in the reduced zone) is right; the argument is not. $\hbar\mathbf k$ is not the momentum of the electron. A Bloch state is not an eigenstate of $\hat{\mathbf p}$, momentum is not conserved because the crystal potential is not translation invariant, and the expectation value of $\hat{\mathbf p}$ in a Bloch state is $m\,\partial E_n/\hbar\,\partial\mathbf k$, not $\hbar\mathbf k$. What is conserved is the label of the irreducible representation of the lattice translation group, modulo a reciprocal-lattice vector: (8.2), $\mathbf k'=\mathbf k+\mathbf q+\mathbf G$. With the photon's $\mathbf q$ about $10^{-3}$ of the zone width, $\mathbf k'=\mathbf k$ in the reduced zone. The true momentum balance is closed by the lattice as a whole, which takes up $\hbar\mathbf G$.

**(c)** A gauge transformation relates two descriptions of the same physical state. It is a redundancy, not a symmetry that maps states to different states, and it produces no degeneracy (Section 7). The Landau degeneracy comes from a genuine symmetry: a uniform magnetic field looks the same from every point, so the Hamiltonian commutes with the magnetic translations. These are physical translations (combined with a gauge transformation so as to leave $\hat H$ form-invariant), and they do not commute with one another, eq. (7.3). A non-commuting symmetry group has no one-dimensional faithful representations, so the levels are degenerate, with one state per flux quantum through the sample. Gauge invariance plays a supporting part only, in that the degeneracy comes out the same in every gauge.

**(d)** Two errors. First, the Kramers partner of a state is its time reverse $\hat\Theta\lvert\psi\rangle$, not "the other spin direction"; the theorem makes no reference to spin being a good quantum number. Second, spin–orbit coupling $\propto\hat{\mathbf L}\cdot\hat{\mathbf S}$ is even under time reversal (both factors change sign), so it commutes with $\hat\Theta$ and the proof (3.6) goes through unchanged at any coupling strength and in any electrostatic environment. The condition that matters is an odd number of electrons, $\hat\Theta^2=-1$. Strong spin–orbit coupling changes the character of the doublets (their $g$-factors become anisotropic and can differ greatly from 2) but cannot split them. Conversely, an ion with an even number of electrons has no Kramers protection however "spin-like" its states.

**(e)** $\hat\Pi$ is unitary and Hermitian, with eigenvalues $\pm1$ that are conserved when $[\hat H,\hat\Pi]=0$. $\hat\Theta$ is antiunitary and has no such eigenvalues: if $\hat\Theta\lvert\psi\rangle=\lambda\lvert\psi\rangle$ then $e^{i\alpha}\lvert\psi\rangle$, the same physical state, has eigenvalue $\lambda e^{-2i\alpha}$, so the phase $\lambda$ carries no information (Section 1.2). When $\hat\Theta^2=-1$ no state is an eigenvector of $\hat\Theta$ at all. Time-reversal invariance gives no conserved quantum number. What it gives is Kramers degeneracy, the possibility of choosing real wavefunctions for spinless systems, relations between amplitudes for reversed processes (reciprocity), and the vanishing of T-odd expectation values in non-degenerate states.

**(f)** "A vector tied to the spin" hides the transformation properties that decide the matter. The spin is an axial vector and odd under T. A magnetic moment is also axial and T-odd (it reverses when currents reverse), so $\hat{\boldsymbol\mu}=\gamma\hat{\mathbf J}$ is consistent with both P and T, and the energy $-\hat{\boldsymbol\mu}\cdot\mathbf B$ is invariant because $\mathbf B$ is axial and T-odd as well. An electric dipole moment is a polar vector and T-even (a separation of charges), so $\hat{\mathbf d}\propto\hat{\mathbf J}$ equates quantities that transform oppositely under P and under T, and can hold only if both symmetries are violated; equivalently $\hat{\boldsymbol\sigma}\cdot\boldsymbol{\mathcal E}$ is odd under each (Problem 7c).
