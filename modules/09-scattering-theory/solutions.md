# Module 09: Solutions

Worked solutions to [problems.md](problems.md). Equation numbers refer to the [module text](README.md). Numerical values were computed with Python using the constants in `scipy.constants`; short listings are given for the computational problems.

---

## Problem 1 ★ Cross sections, attenuation and count rates

**(a)** The number density of cadmium atoms is

$$
n=\frac{\rho}{M}=\frac{8.65\times10^{3}\ \text{kg m}^{-3}}{112.41\times1.6605\times10^{-27}\ \text{kg}}=4.63\times10^{28}\ \text{m}^{-3}.
$$

With $\sigma=2520\ \text{b}=2.52\times10^{-25}\ \text{m}^2$, $n\sigma=1.168\times10^{4}\ \text{m}^{-1}$ and the mean free path is $1/n\sigma=85.6\ \mu$m. The transmissions are

$$
e^{-n\sigma x}=e^{-5.84}=2.9\times10^{-3}\ \ (0.5\ \text{mm}),\qquad e^{-11.68}=8.5\times10^{-6}\ \ (1.0\ \text{mm}).
$$

A millimetre of cadmium is opaque to thermal neutrons, which is why it is the standard shielding and beam-defining material. The cross section is more than 2000 times the geometrical area of the nucleus ($\pi R^2\approx1.05$ b for $R=1.2A^{1/3}$ fm $=5.8$ fm) because of an s-wave resonance of $^{113}$Cd at 0.18 eV, in the manner of Worked example 4.

**(b)** Water has $n=997/(18.015\times1.6605\times10^{-27})=3.33\times10^{28}$ molecules per $\text{m}^3$, each with two protons and one oxygen nucleus. The scatterers are independent (incoherent sum), so

$$
n\,(2\sigma_{\rm H}+\sigma_{\rm O})=3.33\times10^{28}\times(40.8+3.76)\times10^{-28}\ \text{m}^{-1}=148.5\ \text{m}^{-1},
$$

a mean free path of 6.7 mm. The fraction of collisions with hydrogen is $40.8/44.56=92\,\%$. Since a neutron loses on average half its energy in a collision with a proton and only about 11 % in one with oxygen, hydrogen does essentially all the moderating. This is the basis of the neutron porosity log.

**(c)** The sample contains $N=1.00\times10^{-3}\ \text{kg}/(50.94\times1.6605\times10^{-27}\ \text{kg})=1.18\times10^{22}$ atoms. The scattering is isotropic, so $d\sigma/d\Omega=\sigma/4\pi=0.404$ b/sr. The detector subtends $\Delta\Omega=10\ \text{cm}^2/(100\ \text{cm})^2=1.0\times10^{-3}$ sr. By the definition (1.1) of the cross section,

$$
\text{rate}=J\,N\,\frac{d\sigma}{d\Omega}\,\Delta\Omega=10^{12}\ \text{m}^{-2}\text{s}^{-1}\times1.18\times10^{22}\times4.04\times10^{-29}\ \text{m}^2\times10^{-3}=4.8\times10^{2}\ \text{s}^{-1}.
$$

*Check on "thin".* Vanadium has $n=7.2\times10^{28}\ \text{m}^{-3}$ and also absorbs with about 5 b, so the total attenuation coefficient is about $73\ \text{m}^{-1}$; a plate 1 mm thick attenuates by 7 %, which sets the size of the correction a careful calibration would apply.

---

## Problem 2 ★ Born scattering from a Gaussian, quantum and seismic

**(a)** The Fourier transform of a Gaussian is a Gaussian: $\int e^{-i\mathbf q\cdot\mathbf r}e^{-r^2/2s^2}d^3r=(2\pi)^{3/2}s^3e^{-q^2s^2/2}$. From (3.2),

$$
f_B(\theta)=-\frac{U_0}{4\pi}(2\pi)^{3/2}s^3e^{-q^2s^2/2}=-\sqrt{\frac{\pi}{2}}\;U_0s^3\,e^{-q^2s^2/2},\qquad q=2k\sin\frac\theta2 .
$$

Since $q\,dq=k^2\sin\theta\,d\theta$, the solid-angle integral is $d\Omega=2\pi q\,dq/k^2$ with $0<q<2k$:

$$
\sigma_B=\frac{2\pi}{k^2}\cdot\frac{\pi}{2}U_0^2s^6\int_0^{2k}e^{-q^2s^2}q\,dq=\frac{\pi^2U_0^2s^4}{2k^2}\Bigl(1-e^{-4k^2s^2}\Bigr).
$$

For $ks\ll1$ this is $2\pi^2U_0^2s^6=4\pi\lvert f_B(0)\rvert^2$: isotropic and independent of energy. For $ks\gg1$ it is $\pi^2U_0^2s^4/2k^2$, falling as $1/E$, with the scattering confined to a forward cone $\theta\lesssim1/ks$. The ratio of backward ($q=2k$) to forward ($q=0$) differential cross section is $e^{-4k^2s^2}$.

**(b)** With $a\to s$ in (3.6): $\lvert U_0\rvert s^2\ll1$ at low energy, $\lvert U_0\rvert s/2k\ll1$ at high energy. The exact central eikonal phase is, from (11.1),

$$
\chi(0)=-\frac{1}{2k}\int_{-\infty}^{\infty}U_0\,e^{-z^2/2s^2}dz=-\sqrt{\frac\pi2}\;\frac{U_0\,s}{k},
$$

which is $2.5$ times the order-of-magnitude parameter $U_0s/2k$. The Born approximation needs $\lvert\chi(0)\rvert\ll1$.

**(c)** Put $U_0=\epsilon k^2$:

$$
\sigma_B=\frac{\pi^2\epsilon^2k^2s^4}{2}\Bigl(1-e^{-4k^2s^2}\Bigr)\ \longrightarrow\
\begin{cases}2\pi^2\epsilon^2k^4s^6\propto\omega^4,&ks\ll1\\[3pt] \tfrac12\pi^2\epsilon^2k^2s^4\propto\omega^2,&ks\gg1 .\end{cases}
$$

The low-frequency limit is Rayleigh scattering. The cross section now *rises* with frequency in both regimes, and the central phase $\chi(0)=-\sqrt{\pi/2}\,\epsilon\,ks$ grows linearly. For $\epsilon=0.02$, $s=5$ km (geometrical area $\pi s^2=78.5\ \text{km}^2$):

| $\lambda$ (km) | $ks$ | $\sigma_B$ ($\text{km}^2$) | backward/forward | $\lvert\chi(0)\rvert$ (rad) |
|---|---|---|---|---|
| 20 | 1.57 | 0.122 | $5\times10^{-5}$ | 0.039 |
| 8 | 3.93 | 0.761 | $2\times10^{-27}$ | 0.098 |
| 1.6 | 19.6 | 19.0 | $\sim e^{-1542}$ | 0.49 |

At 20 km and 8 km the phase is a few hundredths to a tenth of a radian and Born is safe. At 1.6 km the wave is advanced by half a radian (a twelfth of a cycle) across the anomaly; the Born amplitude is in error by tens of per cent in phase-sensitive quantities, and for a body a few times larger or stronger it fails outright. A smooth anomaly produces essentially no backscatter once $ks\gtrsim2$: reflection seismology sees edges, and transmission tomography sees smooth bodies.

---

## Problem 3 ★★ Three claims to criticise

**(a)** The first sentence is true; the inference is false. The Born condition for a Coulomb field is $\eta=Z_1Z_2\alpha c/v\ll1$ (Section 9), and for Rutherford's $\alpha$ particles on gold $\eta\approx18$–$21$ (Worked example 1, Problem 8): the experiment was deep in the *classical* regime, about as far from the Born regime as one can get. The agreement is a peculiarity of the $1/r$ potential, for which the exact amplitude (9.2) differs from the Born amplitude only by a phase factor, so that Born, exact quantum mechanics and classical mechanics give the same $\lvert f\rvert^2$. The phase matters as soon as two amplitudes interfere, as in the scattering of identical particles, and there the Born result is wrong at large $\eta$.

**(b)** The first sentence is true for a fixed potential: the high-energy criterion in (3.6) is $\lvert V_0\rvert a/\hbar v\ll1$, which improves as $v$ grows. The second sentence is false. A velocity perturbation corresponds to $U=\epsilon\,\omega^2/c_0^2$, so the same criterion reads $\lvert\epsilon\rvert ka/2\ll1$: the accumulated travel-time error must be a small fraction of a period, and this *fails* as the frequency is raised (Problem 2c, Problem 11). Single-scattering theory for seismic waves is a low-frequency, small-contrast, small-body approximation. The qualification that rescues practice is that one linearises about a smooth background that already carries the travel times, so that the remaining perturbation is the rough, short-scale reflectivity, whose integrated phase effect is small. When the background is wrong by more than a fraction of a period, linearised inversion converges to the wrong model (cycle skipping).

**(c)** False in both its premise and its conclusion. A purely repulsive potential has no bound states, but it can have resonances: the repulsive delta shell of Problem 9 traps a particle inside it for a time $\hbar/\Gamma$. And the absence of bound states of $U$ does not guarantee convergence. By Section 3.3 the series converges at zero energy only if $\lambda U$ has no zero-energy bound state for every complex $\lambda$ with $\lvert\lambda\rvert\le1$, and $\lambda=-1$ is included: a repulsive potential whose attractive mirror image binds has a divergent Born series. For the Yukawa potential this happens for $g>1.68$, and script `02` shows the partial sums for $g=+2.5$ growing geometrically although the exact scattering length is finite. What is true is the high-energy statement: for any bounded short-range potential the series converges once $k$ is large enough.

---

## Problem 4 ★★ Structure factors of rock salt: KCl and NaCl

**(a)** With $\mathbf G\cdot\mathbf d=2\pi(hx+ky+lz)$ for an atom at $(x,y,z)a$, each Cl$^-$ carries an extra factor $e^{-i\pi h}=(-1)^h$ relative to its K$^+$ partner, and (4.5) factorises:

$$
S_{hkl}=\bigl[f_{\rm K}+(-1)^hf_{\rm Cl}\bigr]\,\bigl[1+(-1)^{h+k}+(-1)^{h+l}+(-1)^{k+l}\bigr].
$$

If $h,k,l$ have the same parity all three sums are even and the second bracket is 4. If one differs from the other two, two of the three sums are odd and the bracket is $1+1-1-1=0$. Hence $S_{hkl}=4[f_{\rm K}+(-1)^hf_{\rm Cl}]$ for unmixed indices and zero for mixed ones. (When the indices are unmixed, $(-1)^h=(-1)^k=(-1)^l$, so the choice of $h$ is not special.)

**(b)** If $f_{\rm K}=f_{\rm Cl}$ the all-odd reflections vanish as well. Only all-even indices survive, $(hkl)=2(h'k'l')$ with $h',k',l'$ any integers, which are the reflections of a *simple cubic* lattice of side $a/2=3.147$ Å. To X-rays, KCl looks like a simple cubic array of identical atoms. Bragg saw exactly this, while NaCl and KBr showed the extra, weaker, odd reflections of the true face-centred lattice.

**(c)** From $2d\sin\theta_B=\lambda$ with $d=a/\sqrt{h^2+k^2+l^2}$:

| $(hkl)$ | $d$ (Å) | $\theta_B$ |
|---|---|---|
| (111) | 3.633 | $12.24^\circ$ (absent for X-rays) |
| (200) | 3.147 | $14.17^\circ$ |
| (220) | 2.225 | $20.26^\circ$ |

**(d)** For neutrons $f_j\to b_j$, independent of $q$:

$$
\left\lvert\frac{S_{111}}{S_{200}}\right\rvert^2=\left(\frac{b_{\rm K}-b_{\rm Cl}}{b_{\rm K}+b_{\rm Cl}}\right)^2=\left(\frac{-5.91}{13.25}\right)^2=0.20 .
$$

The (111) reflection is present at a fifth of the strength of (200). Neutron scattering lengths are nuclear properties with no relation to the electron number, so neutrons distinguish two ions that X-rays cannot.

**(e)** Na$^+$ has 10 electrons and Cl$^-$ has 18: $\lvert S_{111}/S_{200}\rvert^2\approx(8/28)^2=0.08$. The odd reflections are weak but present. (At the actual $q$ of these reflections each form factor is somewhat below its electron number, by different amounts, so the estimate is good only to a factor of order 1.5.)

---

## Problem 5 ★★ The hard sphere just above zero energy

Write $x=ka$.

**(a)** From (5.9), $\delta_0=-x$ exactly, and $\tan\delta_1=j_1(x)/n_1(x)\approx(x/3)/(-1/x^2)=-x^3/3$, so $\delta_1\approx-x^3/3$. Similarly $\delta_2=O(x^5)$.

**(b)** In (5.5) keep $\ell=0,1$. Using $e^{i\delta}\sin\delta=\sin\delta\cos\delta+i\sin^2\delta$,

$$
e^{i\delta_0}\sin\delta_0=-x+\tfrac23x^3+i\,x^2+O(x^4),\qquad 3\,e^{i\delta_1}\sin\delta_1\cos\theta=-x^3\cos\theta+O(x^6),
$$

so that

$$
f(\theta)=-a\Bigl[1-ix-\tfrac23x^2+x^2\cos\theta+O(x^3)\Bigr].
$$

Squaring, the real part contributes $1-\tfrac43x^2+2x^2\cos\theta$ and the imaginary part $x^2$:

$$
\frac{d\sigma}{d\Omega}=a^2\Bigl[1-\frac{x^2}{3}+2x^2\cos\theta\Bigr],\qquad \sigma=4\pi a^2\Bigl[1-\frac{x^2}{3}\Bigr],
$$

the $\cos\theta$ term integrating to zero. Numerically at $x=0.1$ the exact partial-wave sum gives $d\sigma/d\Omega=1.0165a^2$ forward and $0.9770a^2$ backward, against $1.0167$ and $0.9767$ from the formula, and $\sigma/4\pi a^2=0.99670$ against $0.99667$.

**(c)** $k\cot\delta_0=-k\cot(ka)=-\dfrac1a\Bigl(1-\dfrac{x^2}{3}-\dots\Bigr)=-\dfrac1a+\dfrac{a}{3}k^2$. Comparing with (6.1): the scattering length is $a$ and the effective range is $r_e=\tfrac23a$.

**(d)** At $\theta=0$, $\mathrm{Im}\,f(0)=k^{-1}\sum(2\ell+1)\sin^2\delta_\ell=k^{-1}\bigl[x^2-\tfrac13x^4+O(x^6)\bigr]$, using $\sin^2x=x^2-x^4/3$; the p-wave contributes only at order $x^6$. Then

$$
\frac{4\pi}{k}\,\mathrm{Im}\,f(0)=\frac{4\pi}{k^2}\Bigl[x^2-\frac{x^4}{3}\Bigr]=4\pi a^2\Bigl[1-\frac{x^2}{3}\Bigr]=\sigma .
$$

Note that the leading term of $\mathrm{Im}\,f$ is second order in $x$ while the leading term of $\mathrm{Re}\,f$ is zeroth order: the optical theorem relates $\sigma\sim\lvert f\rvert^2$ to a small part of $f$, which is why it fails for a first-order approximation.

**(e)** Forward: the coefficient of $\cos\theta$ is positive. Both $\delta_0$ and $\delta_1$ are negative (the sphere pushes every partial wave outwards), so the s- and p-wave amplitudes have the same sign at $\theta=0$, where $P_1=+1$, and interfere constructively there; at $\theta=\pi$, $P_1=-1$ and they interfere destructively. The asymmetry is first order in the small p-wave amplitude because it is an interference term.

---

## Problem 6 ★★ Universal bound states: the helium dimer and a Feshbach molecule

**(a)** From $E_b=\hbar^2/Ma^2$ with $E_b=k_B\times1.1\ \text{mK}=1.52\times10^{-26}$ J and $M=6.646\times10^{-27}$ kg,

$$
a=\frac{\hbar}{\sqrt{ME_b}}=\frac{1.0546\times10^{-34}}{\sqrt{6.646\times10^{-27}\times1.52\times10^{-26}}}\ \text{m}=1.05\times10^{-8}\ \text{m}=105\ \text{Å}.
$$

With $u\propto e^{-r/a}$ the radial probability density is $(2/a)e^{-2r/a}$, so $\langle r\rangle=a/2=52$ Å, which is the value extracted from the diffraction experiment ($52\pm4$ Å; Grisenti et al., *Physical Review Letters* **85**, 2284 (2000)). The probability of a separation beyond 14 Å is $e^{-28/105}=0.77$. The two atoms spend three quarters of their time further apart than the range of the force that binds them, in the classically forbidden region. The dimer is a quantum halo: its size is set by the binding energy through $\kappa=1/a$ and has nothing to do with the 3 Å position of the potential minimum. (A later measurement by Coulomb-explosion imaging, Zeller et al., *PNAS* **113**, 14651 (2016), gave a larger binding energy, $151.9\pm13.3$ neV or 1.76 mK, for which the same formula gives $a\approx83$ Å; the argument is unchanged. The effective range of the He–He potential, about 7 Å, gives a 7 % correction through (6.6).)

**(b)** Invert (8.6): $B=B_0+\Delta_B/(1-a/a_{\rm bg})$.

- $a=+100\,a_0$: $1-a/a_{\rm bg}=1.2257$, $B=155.04+8.73=163.77$ G.
- $a=+1000\,a_0$: $1-a/a_{\rm bg}=3.257$, $B=155.04+3.285=158.32$ G.

For the second, $a=5.29\times10^{-8}$ m and $M=1.410\times10^{-25}$ kg:

$$
E_b=\frac{\hbar^2}{Ma^2}=2.82\times10^{-29}\ \text{J}=h\times42.5\ \text{kHz}=k_B\times2.04\ \mu\text{K}.
$$

The sensitivity is $da/dB=a_{\rm bg}\Delta_B/(B-B_0)^2=-443\times10.7/3.285^2=-439\,a_0$ per gauss.

**(c)** One per cent of $1000\,a_0$ is $10\,a_0$, requiring $\delta B=10/439\ \text{G}=23$ mG out of 158 G, a stability of 1.4 parts in $10^4$. This is routine with care, and it is the reason the positions of Feshbach resonances are quoted to milligauss. At $a=100\,a_0$ the scattering length is comparable to the range of the potential, about $80\,a_0$, and the expansion behind (6.5) has no small parameter: the correction (6.6) is of relative order $r_e/a\sim1$, the bound state is no longer a halo, and its energy depends on the details of the potential and of the closed channel. The universal formula is good only for $a\gg80\,a_0$; at $1000\,a_0$ the correction is still several per cent.

---

## Problem 7 ★★ The Z boson as a Breit–Wigner resonance

**(a)** Two spin-$\tfrac12$ particles forming $J=1$: $g_J=3/(2\times2)=\tfrac34$. At $E=E_r$, (7.3) gives $\sigma=(\pi/k^2)\,g_J\,4\Gamma_a\Gamma_b/\Gamma^2=3\pi\Gamma_{ee}\Gamma_{\rm had}/k^2\Gamma_Z^2$. With $k=M_Zc^2/2\hbar c$, $1/k^2=4(\hbar c)^2/(M_Zc^2)^2$, so

$$
\sigma^0_{\rm had}=\frac{12\pi(\hbar c)^2}{(M_Zc^2)^2}\,\frac{\Gamma_{ee}\Gamma_{\rm had}}{\Gamma_Z^2}
=\frac{12\pi\times0.38938\ \text{GeV}^2\,\text{mb}}{(91.1876\ \text{GeV})^2}\times\frac{0.08391\times1.7444}{2.4952^2}=4.15\times10^{-5}\ \text{mb}=41.5\ \text{nb}.
$$

The prefactor alone, $12\pi(\hbar c)^2/M_Z^2=1765$ nb, is the unitarity limit for this channel; the peak is lower by $\Gamma_{ee}\Gamma_{\rm had}/\Gamma_Z^2=0.0235$ because the $Z$ couples weakly to electrons.

**(b)** $\tau=\hbar/\Gamma_Z=6.582\times10^{-25}\ \text{GeV s}/2.4952\ \text{GeV}=2.64\times10^{-25}$ s, and $Q=M_Z/\Gamma_Z=36.5$. In that time light travels 0.08 fm: the $Z$ never leaves the collision point, and is known only as a pole.

**(c)** $\Gamma_{\rm inv}=\Gamma_Z-\Gamma_{\rm had}-3\Gamma_{\ell\ell}=2495.2-1744.4-251.9=498.9$ MeV, and $498.9/167.2=2.98$: three light neutrino species. (The LEP analyses fit the ratio $\Gamma_{\rm inv}/\Gamma_{\ell\ell}$ to cancel common uncertainties, and obtain $2.984\pm0.008$.)

**(d)** With $N$ species $\Gamma_Z=1996.3+167.2N$ MeV: 2330.8 MeV for $N=2$ and 2665.2 MeV for $N=4$, against 2498.0 MeV for $N=3$. The peak cross section scales as $1/\Gamma_Z^2$:

$$
\sigma^0_{\rm had}(N=2)=47.6\ \text{nb},\qquad\sigma^0_{\rm had}(N=3)=41.4\ \text{nb},\qquad\sigma^0_{\rm had}(N=4)=36.4\ \text{nb}.
$$

Each additional species lowers the peak by 13 % while widening the resonance by 7 %. The peak height is the more sensitive counter because an invisible channel takes probability from the visible ones without contributing to what is detected: by (7.3) the visible peak is proportional to $\Gamma_{ee}\Gamma_{\rm had}/\Gamma_Z^2$, a product of two branching ratios, each of which falls when a new channel opens. A height can also be measured without an absolute energy calibration at the $10^{-4}$ level, which a width requires.

---

## Problem 8 ★ Sommerfeld parameters and the Gamow factor

**(a)** $\eta=Z_1Z_2\,\alpha\,c/v$.

- 5.5 MeV $\alpha$ on gold: $v/c=\sqrt{2\times5.5/3727.4}=0.0543$; $\eta=2\times79/(137.04\times0.0543)=21$. Classical ($\eta\gg1$); Born fails.
- 100 eV electron on a proton: $v/c=\sqrt{2\times10^{-4}/0.511}=0.0198$; $\lvert\eta\rvert=1/(137.04\times0.0198)=0.37$. Neither limit; Born is a rough guide only.
- 100 keV electron on gold: $\lvert\eta\rvert=79/(137.04\times0.548)=1.05$. Neither limit. (For hydrogen at the same energy $\eta=0.013$ and Born is excellent.)

Born is justified for fast light projectiles on light targets. For heavy nuclei $Z\alpha$ is not small at any speed, since $v<c$: $\eta\ge Z\alpha=0.58$ for gold. That the non-relativistic cross section is nevertheless Rutherford's in all three cases is the special property (9.3); for the relativistic electron on gold, spin and higher-order corrections in $Z\alpha$ (Mott scattering) change the cross section substantially.

**(b)** With $Z_1=Z_2=1$ and $E=\tfrac12mv^2$, $c/v=\sqrt{mc^2/2E}$ and

$$
2\pi\eta=2\pi\alpha\sqrt{\frac{mc^2}{2E}}=\sqrt{\frac{2mc^2(\pi\alpha)^2}{E}}=\sqrt{\frac{E_G}{E}},\qquad
E_G=2mc^2(\pi\alpha)^2=938.27\ \text{MeV}\times\Bigl(\frac{\pi}{137.036}\Bigr)^2=493\ \text{keV},
$$

using $2m=m_p$ for two protons.

**(c)**

| $E$ (keV) | $2\pi\eta$ | $e^{-2\pi\eta}$ |
|---|---|---|
| 1.3 | 19.5 | $3.5\times10^{-9}$ |
| 6 | 9.07 | $1.2\times10^{-4}$ |
| 20 | 4.97 | $7.0\times10^{-3}$ |

The reaction rate is the product of the Maxwell–Boltzmann factor $e^{-E/k_BT}$, which falls with energy, and the tunnelling factor $e^{-\sqrt{E_G/E}}$, which rises steeply: between 1.3 and 6 keV the first falls by a factor of 37 and the second rises by a factor of 33 000. The product peaks where the exponent $E/k_BT+\sqrt{E_G/E}$ is least, at $E_0=(E_Gk_B^2T^2/4)^{1/3}=5.9$ keV for $k_BT=1.3$ keV, so fusion is carried by the rare protons in the tail of the distribution with four to five times the thermal energy.

---

## Problem 9 ★★★ Resonances as poles: the delta shell

Write $z=kR$ and measure energies in units of $\hbar^2/2mR^2$, so $E=z^2$.

**(a)** Continuity at $R$: $A\sin kR=\sin(kR+\delta_0)$. Jump: $k\cos(kR+\delta_0)-Ak\cos kR=(\lambda/R)\sin(kR+\delta_0)$. Dividing the second by the first,

$$
k\cot(kR+\delta_0)=k\cot kR+\frac{\lambda}{R}.
$$

As $k\to0$ with $\delta_0\to-ka$: $k\cot k(R-a)\to1/(R-a)$ and $k\cot kR\to1/R$, so $1/(R-a)=(1+\lambda)/R$ and

$$
a=R\,\frac{\lambda}{1+\lambda}.
$$

For $\lambda\to\infty$, $a\to R$ (hard sphere). For $-1<\lambda<0$, $a<0$. At $\lambda=-1$, $a$ diverges, and for $\lambda<-1$ there is a bound state (one only: a delta shell has a single s-wave bound state).

**(b)** A pole of $S_0$ is a solution with only an outgoing wave outside, $u=e^{ikr}$, whose logarithmic derivative is $ik$. The matching condition becomes $ik=k\cot kR+\lambda/R$, that is $z\,(i-\cot z)=\lambda$. Since

$$
i-\cot z=i\,\frac{(e^{iz}-e^{-iz})-(e^{iz}+e^{-iz})}{e^{iz}-e^{-iz}}=\frac{-2i}{e^{2iz}-1},
$$

the condition is $e^{2iz}-1=-2iz/\lambda$, or $e^{2iz}=1-2iz/\lambda$.

**(c)** For $\lambda\to\infty$ the roots are $z=n\pi$, the levels of the closed sphere. Put $z=n\pi+\varepsilon$ and expand $e^{2i\varepsilon}=1+2i\varepsilon-2\varepsilon^2$:

$$
2i\varepsilon-2\varepsilon^2=-\frac{2i(n\pi+\varepsilon)}{\lambda}.
$$

First order: $\varepsilon_1=-n\pi/\lambda$. Second order, with $\varepsilon=\varepsilon_1+\varepsilon_2$: $2i\varepsilon_2-2n^2\pi^2/\lambda^2=2in\pi/\lambda^2$, so $\varepsilon_2=n\pi/\lambda^2-i\,n^2\pi^2/\lambda^2$. Hence

$$
z_n\approx n\pi\Bigl(1-\frac1\lambda+\frac1{\lambda^2}\Bigr)-i\,\frac{n^2\pi^2}{\lambda^2},\qquad
E=z_n^2\approx n^2\pi^2\Bigl(1-\frac2\lambda\Bigr)-i\,\frac{2n^3\pi^3}{\lambda^2}.
$$

Identifying $E=E_r-i\Gamma/2$: $E_r\approx n^2\pi^2(1-2/\lambda)$ and $\Gamma\approx4n^3\pi^3/\lambda^2$. The pole is in the lower half $k$-plane, as it must be, and the ratio $\Gamma/E_r\approx4n\pi/\lambda^2$ is small for an opaque shell: the "normal modes" of the closed cavity have become leaky modes.

**(d)** Inside, the particle moves with speed $v=\hbar k/m$ and strikes the shell once per round trip $2R$: attempt frequency $v/2R$. The transmission probability of a one-dimensional barrier $U=(\lambda/R)\delta(x)$ is $[1+(\lambda/2kR)^2]^{-1}\approx4z^2/\lambda^2$ ([Module 03](../03-one-dimensional-systems/README.md)). So

$$
\Gamma=\hbar\,\frac{v}{2R}\,\frac{4z^2}{\lambda^2}=\frac{\hbar^2}{2mR^2}\cdot2z\cdot\frac{4z^2}{\lambda^2}\cdot\frac12=\frac{\hbar^2}{2mR^2}\,\frac{4z^3}{\lambda^2},
$$

which with $z=n\pi$ is the result of (c). The decay rate is the rate of knocking on the wall times the probability of getting through, exactly as for alpha decay.

**(e)** Newton iteration on $F(z)=e^{2iz}-1+2iz/\lambda$, started from the asymptotic root, converges in a few steps:

| $\lambda$ | $z_1$ numerical | $z_1$ from (c) | $\Gamma$ numerical | $4\pi^3/\lambda^2$ |
|---|---|---|---|---|
| 20 | $2.99578-0.02054\,i$ | $2.99237-0.02467\,i$ | 0.2462 | 0.3101 |
| 50 | $3.08029-0.00369\,i$ | $3.08002-0.00395\,i$ | 0.04551 | 0.04961 |

The asymptotic width is 26 % too large at $\lambda=20$ and 9 % at $\lambda=50$: the next correction is of relative order $1/\lambda$ with a coefficient of about $-4$ (the two rows give $0.794=1-4.1/20$ and $0.917=1-4.1/50$).

For the time delay at $\lambda=20$, solve (a) for $\delta_0(z)$ on the real axis, make it continuous, and differentiate with respect to $E=z^2$:

```python
import numpy as np
lam = 20.0
z = np.linspace(2.6, 3.4, 4001)
delta = np.arctan2(1.0, 1/np.tan(z) + lam/z) - z      # cot(z+delta) = cot z + lam/z
delta = 0.5*np.unwrap(2*delta)
delay = 2*np.gradient(delta, z**2)                    # units of hbar/(hbar^2/2mR^2)
print(z[delay.argmax()]**2, delay.max())              # 8.975  15.93
```

The delay peaks at $E=8.975$ (pole: $E_r=8.974$) with the value 15.93, against $4/\Gamma=16.25$. The difference, $-0.32$, is the background: far from resonance the shell is a hard sphere with $\delta_0\approx-z$, whose delay is $2\,d(-z)/dE=-1/z=-0.33$. Peak delay equals $4\hbar/\Gamma$ plus the background delay, as in script `03`.

---

## Problem 10 ★★★ (computational) A p-wave shape resonance on the way to becoming a bound state

A listing that does parts (a)–(d), using the closed form (5.8) for the real-axis phase shift and explicit formulas for $j_1$ and $h_1^{(1)}$ at complex argument:

```python
import numpy as np
from scipy.special import spherical_jn as jn, spherical_yn as yn
from scipy.optimize import curve_fit

def delta1(E, K0):                                    # eq. (5.8), l = 1, R = 1
    k, K = np.sqrt(E), np.sqrt(E + K0**2)
    g = K*jn(1, K, derivative=True)/jn(1, K)
    t = (k*jn(1, k, derivative=True) - g*jn(1, k))/(k*yn(1, k, derivative=True) - g*yn(1, k))
    return 0.5*np.unwrap(2*np.arctan(t))              # continuous in E

j1  = lambda z: np.sin(z)/z**2 - np.cos(z)/z
j1p = lambda z: 2*np.cos(z)/z**2 - 2*np.sin(z)/z**3 + np.sin(z)/z
h1  = lambda z: -np.exp(1j*z)*(z + 1j)/z**2
h1p = lambda z: -1j*np.exp(1j*z)/z + 2*np.exp(1j*z)*(z + 1j)/z**3

def pole(K0, k):                                      # Newton on the matching condition
    def F(k):
        K = np.sqrt(k*k + K0*K0)
        return k*h1p(k)*j1(K) - K*j1p(K)*h1(k)
    for _ in range(60):
        k = k - F(k)*1e-7/(F(k + 1e-7) - F(k))
    return k

bw = lambda E, Er, G, b0, b1: b0 + b1*(E - Er) + np.arctan2(G/2, Er - E)

for K0, guess in ((3.1, 0.3 - 0.03j), (3.0, 0.53 - 0.1j), (2.8, 0.8 - 0.25j)):
    Ep = pole(K0, guess)**2
    Er, G = Ep.real, -2*Ep.imag
    E = np.linspace(max(Er - 3*G, 1e-4), Er + 3*G, 1201)
    d = delta1(E, K0)
    fit, _ = curve_fit(bw, E, d - d[0], p0=[Er, G, 0, 0])
    print(K0, Er, G, fit[0], fit[1], 2*np.gradient(d, E).max(), 4/G)
```

**(a)** For $K_0R=3.1$ the phase shift starts as $\delta_1\approx7.53\,(kR)^3$ (the ratio $\delta_1/k^3$ is 7.530, 7.556, 7.658 at $kR=0.01,0.02,0.04$), confirming the threshold law (5.10), then rises steeply near $E=0.086$ (passing $\pi/2$ at $E=0.091$, a little above $E_r$ because the background phase is negative), reaches a maximum of 2.63 rad and falls slowly back. It does not complete a full rise of $\pi$ because the background phase is falling.

**(b), (c), (d)** Results, in units of $\hbar^2/2mR^2$:

| $K_0R$ | pole $k_pR$ | $E_r$ (pole) | $\Gamma$ (pole) | $E_r$ (fit) | $\Gamma$ (fit) | peak delay | $4/\Gamma$ | max $\delta_1$ |
|---|---|---|---|---|---|---|---|---|
| 3.1 | $0.2943-0.0291\,i$ | 0.0858 | 0.0343 | 0.0860 | 0.0343 | 115.0 | 116.7 | 2.63 |
| 3.0 | $0.5392-0.0999\,i$ | 0.2808 | 0.2155 | 0.2836 | 0.2213 | 17.6 | 18.6 | 2.21 |
| 2.8 | $0.8256-0.2449\,i$ | 0.6217 | 0.8088 | 0.6266 | 0.8838 | 4.35 | 4.95 | 1.72 |

For $K_0R=3.1$ the fit and the pole agree to 0.3 % in $E_r$ and 0.1 % in $\Gamma$, and the peak delay is $4/\Gamma$ less a background of 1.7. The resonance is the p-wave bound state that will appear at $K_0R=\pi$, held above threshold by the centrifugal barrier $2/r^2$.

*Threshold law.* A centrifugal barrier of order $\ell$ transmits in proportion to $k^{2\ell+1}$, so $\Gamma\propto k_r^3$ for $\ell=1$. Between the two deeper wells $\Gamma$ changes by a factor $0.2155/0.0343=6.28$ and $(k_r)^3$ by $(0.5392/0.2943)^3=6.15$. As $K_0R\to\pi$ the pole moves to the origin with $\Gamma/E_r\propto k_r\to0$: a p-wave resonance becomes arbitrarily sharp as it approaches threshold. An s-wave has no barrier and does the opposite, turning into a virtual state on the negative imaginary axis (Section 8.2).

*At $K_0R=2.8$* the pole has $\Gamma/E_r=1.3$ and $\Gamma/2$ is comparable to the distance to threshold. The fit still returns numbers but they depend on the fitting window (the fitted $\Gamma$ is 9 % from the pole value), the phase rises only to $0.55\pi$, and $\Gamma$ varies appreciably across the resonance, as $k^3$. The pole remains perfectly well defined; what has been lost is the description of the cross section by a single Lorentzian. "Broad resonance" and "background" are not sharply distinct.

**(e)** Extending the grid (logarithmically spaced, from $E=10^{-10}$ to $10^{8}$) and unwrapping, the continuous phase gives $[\delta_1(0)-\delta_1(E_{\max})]/\pi=-0.0002$ for $K_0R=3.1$, $0.9998$ for $K_0R=3.3$ and $0.9994$ for $K_0R=6.0$. The small residuals are the slowly decaying tail $\delta_1\approx K_0^2R^2/2kR$ at the top of the grid ($4.8\times10^{-4}$ rad for $K_0R=3.1$), which vanishes as $E_{\max}\to\infty$; the differences are $0$, $\pi$ and $\pi$. The p-wave thresholds are at $j_0(K_0R)=0$, that is $K_0R=\pi,2\pi,\dots$, so these are zero, one and one bound states, as (7.7) requires. As $K_0R$ passes through $\pi$ the steep rise of the resonance moves down to $E=0$ and becomes a jump of $\pi$ in $\delta_1(0)$: the resonance has become the bound state.

---

## Problem 11 ★★★ (computational) Born at high frequency: quantum potential against velocity anomaly

**(a)** From (3.3) with $U=U_0$ for $r<a$:

$$
f_B=-\frac{U_0}{q}\int_0^ar\sin(qr)\,dr=-\frac{U_0}{q}\Bigl[\frac{\sin qr}{q^2}-\frac{r\cos qr}{q}\Bigr]_0^a=-U_0\,\frac{\sin qa-qa\cos qa}{q^3}.
$$

As in Problem 2, $d\Omega=2\pi q\,dq/k^2$, so

$$
\sigma_B=\frac{2\pi}{k^2}\int_0^{2k}\lvert f_B(q)\rvert^2\,q\,dq=\frac{2\pi U_0^2a^4}{k^2}\int_0^{2ka}\frac{(\sin x-x\cos x)^2}{x^5}\,dx .
$$

The integral tends to $\tfrac14$ as $ka\to\infty$, so $\sigma_B\to\pi U_0^2a^4/2k^2$.

**(b), (c)** Listing (lengths in units of $a$):

```python
import numpy as np
from scipy.special import spherical_jn as jn, spherical_yn as yn, spherical_in as inn
from scipy.integrate import quad

def sigma_exact(ka, U0a2):
    K2 = ka**2 - U0a2                                  # (interior wavenumber * a)^2
    l = np.arange(int(ka + 8*ka**(1/3) + 12) + 1)
    if K2 > 0:
        K = np.sqrt(K2);  g = K*jn(l, K, derivative=True)/jn(l, K)
    else:                                              # evanescent inside
        K = np.sqrt(-K2); g = K*inn(l, K, derivative=True)/inn(l, K)
    t = (ka*jn(l, ka, derivative=True) - g*jn(l, ka))/(ka*yn(l, ka, derivative=True) - g*yn(l, ka))
    return 4*np.pi/ka**2*np.sum((2*l + 1)*t**2/(1 + t**2))      # eq. (5.6)

def sigma_born(ka, U0a2):
    f2 = lambda q: (U0a2*(np.sin(q) - q*np.cos(q))/q**3)**2
    return 2*np.pi/ka**2*quad(lambda q: f2(q)*q, 1e-9, 2*ka, limit=800)[0]
```

Ratio $\sigma_{\rm exact}/\sigma_B$, with the phase parameter $\lvert U_0\rvert a/2k$ in brackets:

| $ka$ | quantum, $U_0a^2=1$ | acoustic, $\epsilon=0.02$ | acoustic, $\epsilon=+0.1$ | acoustic, $\epsilon=-0.1$ |
|---|---|---|---|---|
| 0.5 | 0.536 (1.00) | 0.996 (0.005) | 0.982 (0.025) | 1.018 (0.025) |
| 2 | 0.888 (0.25) | 0.994 (0.02) | 0.966 (0.10) | 1.018 (0.10) |
| 5 | 0.991 (0.10) | 0.996 (0.05) | 0.967 (0.25) | 0.997 (0.25) |
| 10 | 0.999 (0.05) | 0.996 (0.10) | 0.931 (0.50) | 0.953 (0.50) |
| 20 | 1.000 (0.025) | 0.990 (0.20) | 0.780 (1.0) | 0.808 (1.0) |
| 40 | 1.000 (0.013) | 0.964 (0.40) | 0.371 (2.0) | 0.414 (2.0) |
| 80 | 1.000 (0.006) | 0.865 (0.80) | 0.046 (4.0) | 0.050 (4.0) |

The two families run in opposite directions. For the quantum potential Born is poor at low energy (the limit as $k\to0$ is $[3(1-\tanh1)]^2=0.51$, since $\lvert U_0\rvert a^2=1$ is not small) and becomes exact as $ka$ grows. For the velocity anomaly it is excellent at low frequency, where $\lvert U_0\rvert a^2=\lvert\epsilon\rvert(ka)^2$ is small, and fails progressively as the frequency rises. In both, the error is governed by the appropriate parameter of (3.6): the ratio departs from 1 by a few per cent when the phase parameter is near 0.3–0.5 and by tens of per cent when it reaches 1, regardless of the sign of $\epsilon$.

**(d)** A 5 % slow region has $\epsilon=1-1/0.95^2=-0.108$. With $c_0=8$ km/s and $a=50$ km:

| period (s) | $ka$ | $\lvert\epsilon\rvert ka/2$ | $\sigma_{\rm exact}/\sigma_B$ | $\sigma_{\rm exact}/\pi a^2$ |
|---|---|---|---|---|
| 50 | 0.79 | 0.04 | 1.04 | 0.002 |
| 20 | 1.96 | 0.11 | 1.02 | 0.022 |
| 10 | 3.93 | 0.21 | 1.00 | 0.089 |
| 5 | 7.85 | 0.42 | 0.97 | 0.35 |
| 2 | 19.6 | 1.06 | 0.79 | 1.77 |
| 1 | 39.3 | 2.12 | 0.37 | 3.33 |

The total cross section is still within 3 % at 5 s, but the phase through the centre of the body is by then $2\times0.42=0.85$ rad, and quantities that depend on phase (the waveform, the forward amplitude) are in error before the angle-integrated cross section is. Single scattering is trustworthy for periods longer than about 5 to 10 s for this body and should not be used at 2 s or below, where the travel-time anomaly through the centre, $2a\,(1/c-1/c_0)=0.66$ s, is a third of a period or more. This is the regime of teleseismic body waves, which is why their travel times are interpreted with ray or finite-frequency kernels about a reference model and not with Born scattering from the whole anomaly.

**(e)** The exact cross section tends to $2\pi a^2$, twice the geometrical area, about which it oscillates with decaying amplitude: for $\epsilon=0.1$ the computed $\sigma/\pi a^2$ is 2.96, 1.48, 2.13, 1.87, 1.99 at $ka=40,80,160,320,640$. Once the phase shift through the body is many radians, every ray that hits it is removed from the forward beam (refracted or reflected elsewhere), which accounts for $\pi a^2$, and the shadow it leaves is filled in by diffraction through small angles, which by Babinet's principle scatters another $\pi a^2$. This is the black-disc limit of Problem 13 and the result quoted for the hard sphere in Section 5.3. The oscillation is interference between the wave transmitted through the body and the wave diffracted round it; in the eikonal approximation $\sigma/\pi a^2=2-(4/\rho)\sin\rho+(4/\rho^2)(1-\cos\rho)$ with $\rho=2ka(c_0/c-1)$ the phase shift through the centre relative to the background, which reproduces the numbers above to within 10 % at $ka=40$ and 80 (3.17 and 1.62) and within 1 % from $ka=320$ on (1.88, 1.98). The Born cross section meanwhile grows without limit as $\pi a^2(\epsilon ka)^2/2$, exceeding the unitarity-limited truth by the factor $(\epsilon ka)^2/4$: single scattering takes more out of the beam than the beam contains.

---

## Problem 12 ★★★ The focusing property of the Marchenko kernel

**(a)** A left-going wave with spectrum $A(k)$ is $(2\pi)^{-1}\int A(k)\,e^{-ik(x+t)}dk$. With $A(k)=f_+(x_f,k)=e^{ikx_f}+\int_{x_f}^\infty K(x_f,y)e^{iky}dy$ from (12.4),

$$
\frac{1}{2\pi}\int f_+(x_f,k)\,e^{-ik(x+t)}dk=\delta(x+t-x_f)+K(x_f,x+t),
$$

which is the incident wave of (12.8). The solution of (12.1) that reduces to $e^{-ikx}+R(k)e^{ikx}$ on the right is $f_+(x,-k)+R(k)f_+(x,k)$, because $f_+(x,\pm k)$ are the solutions equal to $e^{\pm ikx}$ there. Superposing with weight $A(k)e^{-ikt}$ gives the stated $w(x,t)$.

**(b)** Insert (12.4) for both Jost solutions:

$$
\frac{1}{2\pi}\int e^{iky}f_+(x,-k)\,dk=\delta(y-x)+\int_x^\infty K(x,z)\,\delta(y-z)\,dz=\delta(y-x)+K(x,y),
$$

$$
\frac{1}{2\pi}\int e^{iky}R(k)f_+(x,k)\,dk=F(x+y)+\int_x^\infty K(x,z)\,F(z+y)\,dz,
$$

using the definition (12.3) of $F$. Adding,

$$
B(x,y)=\delta(y-x)+K(x,y)+F(x+y)+\int_x^\infty K(x,z)F(z+y)\,dz .
$$

For $y>x$ the last three terms are the left side of (12.6) and vanish, so $B(x,y)=\delta(y-x)$ for $y\ge x$. For $y<x$, $K(x,y)=0$ and

$$
B(x,y)=G(x,y)\equiv F(x+y)+\int_x^\infty K(x,z)F(z+y)\,dz\qquad(y<x),
$$

which is not zero in general.

**(c)** At $t=0$, with $f_+(x_f,k)=e^{ikx_f}+\int_{x_f}^\infty K(x_f,y)e^{iky}dy$ and the definition of $B$,

$$
w(x,0)=B(x,x_f)+\int_{x_f}^\infty K(x_f,y)\,B(x,y)\,dy .
$$

If $x<x_f$, then in the first term $y=x_f>x$ and in the integral $y\ge x_f>x$, so by (b) every $B$ is $\delta(y-x)$ with $y\neq x$, and $w(x,0)=0$. This is causality: every part of the incident wave is at or to the right of the leading impulse, which at $t=0$ has only just reached $x_f$, and nothing travels faster than the front. The Marchenko equation was itself derived from this requirement.

**(d)** Let $x>x_f$. Split the integral at $y=x$. For $y>x$, $B=\delta(y-x)$ contributes $K(x_f,x)$; for $y<x$, $B=G$. So

$$
w(x,0)=G(x,x_f)+K(x_f,x)+\int_{x_f}^{x}K(x_f,y)\,G(x,y)\,dy .
$$

Written out,

$$
\begin{aligned}
w(x,0)={}&K(x_f,x)+F(x+x_f)+\int_x^\infty K(x,z)F(z+x_f)\,dz\\
&+\int_{x_f}^xK(x_f,y)F(x+y)\,dy+\int_{x_f}^xdy\,K(x_f,y)\int_x^\infty dz\,K(x,z)F(z+y).
\end{aligned}
$$

*First use of (12.6), at $(x_f,x)$:* $K(x_f,x)+F(x_f+x)=-\int_{x_f}^\infty K(x_f,y)F(y+x)\,dy$. This cancels the part $x_f<y<x$ of the fourth term, leaving

$$
w(x,0)=-\int_x^\infty K(x_f,y)F(y+x)\,dy+\int_x^\infty K(x,z)F(z+x_f)\,dz+\int_{x_f}^xdy\,K(x_f,y)\int_x^\infty dz\,K(x,z)F(z+y).
$$

*Second use, at $(x_f,z)$ with $z>x>x_f$:* $F(z+x_f)=-K(x_f,z)-\int_{x_f}^\infty K(x_f,y)F(y+z)\,dy$. Substituting in the middle term, its double integral runs over $y>x_f$ and combines with the last term, which runs over $x_f<y<x$ with the opposite sign, to leave $y>x$:

$$
w(x,0)=-\int_x^\infty K(x_f,y)F(y+x)\,dy-\int_x^\infty K(x,z)K(x_f,z)\,dz-\int_x^\infty dy\,K(x_f,y)\int_x^\infty dz\,K(x,z)F(z+y).
$$

Renaming $z\to y$ in the middle term and collecting,

$$
w(x,0)=-\int_x^\infty K(x_f,y)\Bigl[K(x,y)+F(x+y)+\int_x^\infty K(x,z)F(z+y)\,dz\Bigr]dy .
$$

*Third use, at $(x,y)$ with $y>x$:* the bracket is zero. Hence $w(x,0)=0$ for $x>x_f$ as well.

The field at $t=0$ therefore vanishes everywhere except at $x=x_f$, where $B(x,x_f)$ contains $\delta(x_f-x)$ with unit weight and nothing else is singular. So $w(x,0)=\delta(x-x_f)$. Everything the medium has reflected by $t=0$, and everything in the coda that is still on its way in, cancel exactly to the right of the focus. Nothing was assumed about the medium to the left of $x_f$, and nothing needed to be known about it: $K(x_f,\cdot)$ is determined through (12.6) by $F$ at arguments greater than $2x_f$, that is by the reflection response up to the two-way time of the focal point.

**(e)** For $U=g\,\delta(x)$: $F(X)=-\tfrac g2e^{gX/2}\theta(-X)$ and $K(x_f,y)=\tfrac g2$ for $x_f<y<\lvert x_f\rvert$, zero otherwise. An incident wave $h(x+t)$ produces on the right the reflected wave $\int h(s)\,F(x-t+s)\,ds$ (a shift of the impulse by $s$ in $x+t$ is a delay by $s$). Here $h(s)=\delta(s-x_f)+\tfrac g2$ on $x_f<s<\lvert x_f\rvert$. At $t=0$ and $0<x<\lvert x_f\rvert$:

- incident coda: $K(x_f,x)=\tfrac g2$ (the impulse itself is at $x_f<0$);
- reflected impulse: $F(x+x_f)=-\tfrac g2e^{g(x+x_f)/2}$, since $x+x_f<0$;
- reflected coda: $\dfrac g2\displaystyle\int_{x_f}^{-x}\Bigl(-\frac g2\Bigr)e^{g(x+s)/2}ds=-\frac g2\Bigl[1-e^{g(x+x_f)/2}\Bigr]$, the upper limit being where the argument of $F$ changes sign.

The sum is $\tfrac g2-\tfrac g2e^{g(x+x_f)/2}-\tfrac g2+\tfrac g2e^{g(x+x_f)/2}=0$. For $x>\lvert x_f\rvert$ each term vanishes separately. Between the focus and the barrier, $x_f<x<0$, the field is the transmitted wave; with $T=1+R$ for a delta barrier it is $h(x)+\int h(s)F(s-x)\,ds=\tfrac g2+F(x_f-x)+\tfrac g2\int_{x_f}^{x}(-\tfrac g2)e^{g(s-x)/2}ds=0$ by the same arithmetic. Only the impulse at $x_f$ survives. Physically: the reflection of the leading impulse from the barrier is an exponential tail, and the boxcar coda is the incident wave whose own reflection and transmission cancel that tail and itself.

---

## Problem 13 ★★ The nucleus as a black disc

**(a)** With $e^{i\chi}-1=-1$ for $b<R$ and $0$ beyond, (11.2) gives

$$
f(\theta)=ik\int_0^RJ_0(qb)\,b\,db=ik\,\frac{R\,J_1(qR)}{q},
$$

using $\int_0^xJ_0(t)\,t\,dt=xJ_1(x)$. This is the Fraunhofer amplitude of a circular disc (the Airy pattern). With $d\Omega=2\pi q\,dq/k^2$ and the upper limit $2k$ replaced by infinity, which is legitimate for $kR\gg1$,

$$
\sigma_{\rm el}=\frac{2\pi}{k^2}\int_0^\infty k^2R^2\,\frac{J_1^2(qR)}{q^2}\,q\,dq=2\pi R^2\int_0^\infty\frac{J_1^2(x)}{x}\,dx=\pi R^2 .
$$

The absorption cross section is the rate at which flux disappears: every ray with $b<R$ is removed, so $\sigma_{\rm abs}=\int(1-\lvert e^{i\chi}\rvert^2)\,d^2b=\pi R^2$. A perfect absorber necessarily scatters elastically as much as it absorbs, because removing part of a wavefront diffracts the rest (shadow scattering).

**(b)** As $q\to0$, $J_1(qR)\to qR/2$, so $f(0)=ikR^2/2$ and

$$
\frac{4\pi}{k}\,\mathrm{Im}\,f(0)=\frac{4\pi}{k}\cdot\frac{kR^2}{2}=2\pi R^2=\sigma_{\rm el}+\sigma_{\rm abs}.
$$

The optical theorem holds with the *total* cross section, absorption included, and the eikonal amplitude satisfies it exactly.

**(c)** The reduced mass is $m_n\times208/209$ and the centre-of-mass energy $14\times208/209=13.93$ MeV:

$$
\frac1k=\frac{\hbar c}{\sqrt{2mc^2E}}=\frac{197.33\ \text{MeV fm}}{\sqrt{2\times935.1\times13.93}\ \text{MeV}}=1.22\ \text{fm}.
$$

Then $R+1/k=\sqrt{\sigma_{\rm tot}/2\pi}=\sqrt{540\ \text{fm}^2/2\pi}=9.27$ fm, so

$$
R=8.05\ \text{fm},\qquad r_0=\frac{R}{208^{1/3}}=1.36\ \text{fm}.
$$

This is larger than the charge radius parameter 1.2 fm (equivalent uniform radius 7.1 fm for lead). The neutron responds to the nuclear force, which reaches about a femtometre beyond the matter distribution, and to a surface that is diffuse; a real nucleus at 14 MeV is also not perfectly black (the mean free path of a 14 MeV neutron in nuclear matter is a few fm), which the fit absorbs into $R$. Radii of $1.3$–$1.4\,A^{1/3}$ fm from fast-neutron total cross sections were the accepted nuclear sizes until electron scattering gave the charge distribution directly. The correct reading is not that one of the numbers is wrong, but that "the radius" depends on the probe.

**(d)** Partial waves with $\ell\lesssim kR=8.05/1.22=6.6$ are absorbed: $\ell=0$ to 6 fully, with $\ell=7$ partially (the $R+1/k$ prescription corresponds to $\ell_{\max}+1\approx7.6$). The first zero of $J_1$ is at 3.832, so with the effective radius $R+1/k$,

$$
\sin\frac{\theta_1}{2}=\frac{3.832}{2k(R+1/k)}=\frac{3.832\times1.22}{2\times9.27}=0.253,\qquad\theta_1\approx29^\circ .
$$

(With $R$ alone the estimate is $34^\circ$.) Elastic scattering of 14 MeV neutrons from heavy nuclei does show a forward diffraction peak followed by minima at intervals of about $30^\circ$, and the contrast with Worked example 3 is instructive: there the same Airy-like pattern arose from the Born amplitude of a weak, transparent scatterer, here from a completely opaque one. Diffraction measures the size of the object in both cases; only the filling-in of the minima distinguishes them.
