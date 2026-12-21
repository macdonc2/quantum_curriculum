# Module 01 solutions

Equation numbers refer to the [module notes](README.md); problems are in [problems.md](problems.md). Numerical answers were computed with CODATA constants (`scipy.constants`).

---

## Problem 1 ★ Planck's constant from a sodium photocell

**(a)** Frequencies $\nu = c/\lambda$ for the five lines: 11.817, 9.590, 8.213, 7.408, 6.879 $\times10^{14}$ Hz. Equation (1.6) gives $V_{\text{stop}} = (h/e)\,\nu - \phi/e$, a straight line. An unweighted least-squares fit to the five points gives

$$
\frac{h}{e} = 4.139\times10^{-15}\ \text{V/Hz}, \qquad \frac{\phi}{e} = 2.361\ \text{V}.
$$

Hence $h = 4.139\times10^{-15}\times1.602\times10^{-19} = 6.632\times10^{-34}$ J s, which is 0.09 per cent above the SI value $6.626\times10^{-34}$ J s. The discrepancy is the rounding of the voltages to 0.01 V. The work function is $\phi = 2.36$ eV.

A two-point check using the extreme lines: slope $= (2.53-0.49)/[(11.817-6.879)\times10^{14}] = 4.13\times10^{-15}$ V/Hz.

**(b)** The threshold is where the fitted line crosses zero: $\nu_0 = \phi/h = 5.70\times10^{14}$ Hz, $\lambda_0 = hc/\phi = 1239.84/2.36 = 525$ nm. The 546.1 nm line has photon energy $1239.84/546.1 = 2.270$ eV, less than $\phi$. No photocurrent, however bright the line. This is the feature a classical wave cannot produce.

**(c)** Power intercepted: $1\ \text{W m}^{-2}\times\pi(10^{-10}\ \text{m})^2 = 3.14\times10^{-20}$ W. Energy needed: $2.36\ \text{eV} = 3.78\times10^{-19}$ J. Time $= 3.78\times10^{-19}/3.14\times10^{-20} = 12$ s. Observed: photoelectrons appear with no measurable delay, on nanosecond time scales or shorter, at a rate proportional to the intensity. In the quantum description the rate of emission events is proportional to intensity, and each event transfers a full $h\nu$.

---

## Problem 2 ★ Thermal emission of the Earth and the Rayleigh–Jeans limit

**(a)** With $x = h\nu/k_BT$, $B_\nu\propto x^3/(e^x-1)$. Setting the derivative to zero: $3x^2(e^x-1) - x^3e^x = 0$, i.e. $3(1-e^{-x}) = x$. Iterating $x\leftarrow3(1-e^{-x})$ from $x=3$ converges to $x_\nu = 2.821$.

For wavelength, $\lvert d\nu/d\lambda\rvert = c/\lambda^2$, so $B_\lambda = 2hc^2\lambda^{-5}/(e^{hc/\lambda k_BT}-1)\propto x^5/(e^x-1)$ with $x = hc/\lambda k_BT$. The same steps give $5(1-e^{-x}) = x$, with root $x_\lambda = 4.965$. The two peaks are at different wavelengths, $\lambda(\nu_{\max})/\lambda_{\max} = 4.965/2.821 = 1.76$, because the two functions are densities with respect to different variables.

**(b)** $\lambda_{\max} = hc/(4.965\,k_BT) = 2.898\times10^{-3}\ \text{m K}/288\ \text{K} = 10.06$ µm, in the thermal-infrared atmospheric window. $M = \sigma_{\text{SB}}T^4 = 5.670\times10^{-8}\times288^4 = 390\ \text{W m}^{-2}$.

**(c)** $x = h\nu/k_BT = (6.626\times10^{-34}\times1.413\times10^{9})/(1.381\times10^{-23}\times288) = 2.35\times10^{-4}$. From (1.4),

$$
T_B = \frac{c^2B_\nu}{2\nu^2k_B} = \frac{h\nu}{k_B}\frac{1}{e^x-1} = T\,\frac{x}{e^x-1} = T\left(1-\frac{x}{2}+\frac{x^2}{12}-\dots\right),
$$

so $T - T_B\simeq Tx/2 = h\nu/2k_B$, independent of $T$. At 1.413 GHz this is 0.034 K, well below the radiometric accuracy of such instruments (of order 1 K), so working in brightness temperature is fully justified. At 183 GHz, $h\nu/2k_B = 4.39$ K (the exact value at 288 K is 4.37 K), which is not negligible; millimetre-wave sounders must use the Planck function.

---

## Problem 3 ★★ Compton scattering and the gamma-gamma density log

**(a)** Put $\lambda = hc/E$ and $\lambda' = hc/E'$ in (1.8): $hc/E' - hc/E = (h/m_ec)(1-\cos\theta)$. Multiply by $E/hc$: $E/E' = 1 + (E/m_ec^2)(1-\cos\theta)$, so

$$
E' = \frac{E}{1+\epsilon\,(1-\cos\theta)}, \qquad \epsilon = \frac{E}{m_ec^2} = \frac{661.7}{511.0} = 1.295 .
$$

**(b)** $\theta = 90°$: $E' = 661.7/2.295 = 288.3$ keV. $\theta = 180°$: $E' = 661.7/3.590 = 184.3$ keV. The electron receives $E - E'$, which is largest for backscatter: the Compton edge is $661.7 - 184.3 = 477.4$ keV. Because $\epsilon>1$ the photon loses most of its energy in a single large-angle scattering; after a few scatterings its energy is in the range where photoelectric absorption competes.

**(c)** Counting electrons and molar masses:

| Compound | $Z$ | $A$ (g/mol) | $2Z/A$ |
|---|---|---|---|
| Quartz $\text{SiO}_2$ | $14+16 = 30$ | 60.08 | 0.9986 |
| Calcite $\text{CaCO}_3$ | $20+6+24 = 50$ | 100.09 | 0.9991 |
| Water $\text{H}_2\text{O}$ | $2+8 = 10$ | 18.015 | 1.1102 |

For the common rock-forming elements $Z/A\approx\tfrac12$, so $\rho_e\approx\rho$. Hydrogen is the exception: it has one electron per nucleon instead of one per two.

Sandstone: bulk density $\rho_b = 0.8\times2.648 + 0.2\times1.000 = 2.318\ \text{g cm}^{-3}$. Electron density index $\rho_e = 0.8\times2.648\times0.9986 + 0.2\times1.000\times1.1102 = 2.337\ \text{g cm}^{-3}$. The tool's primary measurement overestimates the bulk density by 0.8 per cent, entirely because of the hydrogen in the pore water. Logging practice removes this with an empirical linear transform, $\rho_{\log} = 1.0704\,\rho_e - 0.1883$, constructed to be exact for water-filled limestone (it returns 2.710 for calcite and 1.000 for water); here it gives 2.314, within 0.2 per cent of the truth.

The physics to retain: Compton scattering is scattering from individual, effectively free electrons, so its rate counts electrons and is blind to chemistry. That is precisely what (1.8) says by containing no property of the target.

---

## Problem 4 ★ When is a gas a quantum gas?

$\lambda_{\text{th}} = h/\sqrt{2\pi mk_BT}$.

**(a)** Nitrogen: $m = 28.01\times1.6605\times10^{-27} = 4.652\times10^{-26}$ kg; $k_BT = 4.142\times10^{-21}$ J. $\lambda_{\text{th}} = 6.626\times10^{-34}/\sqrt{2\pi\times4.652\times10^{-26}\times4.142\times10^{-21}} = 1.90\times10^{-11}$ m. $n = P/k_BT = 101325/4.142\times10^{-21} = 2.45\times10^{25}\ \text{m}^{-3}$ (spacing 3.4 nm). $n\lambda_{\text{th}}^3 = 1.7\times10^{-7}$. Classical, by seven orders of magnitude.

**(b)** $^{87}\text{Rb}$: $m = 1.443\times10^{-25}$ kg, $k_BT = 1.381\times10^{-30}$ J. $\lambda_{\text{th}} = 5.92\times10^{-7}$ m, larger than the wavelength of visible light. $n = 10^{20}\ \text{m}^{-3}$, spacing 0.22 µm. $n\lambda_{\text{th}}^3 = 21$. Quantum degenerate: Bose–Einstein condensation of an ideal gas sets in at $n\lambda_{\text{th}}^3 = 2.612$ ([Module 11](../11-identical-particles/README.md)).

**(c)** Electrons in copper: $\lambda_{\text{th}} = 6.626\times10^{-34}/\sqrt{2\pi\times9.109\times10^{-31}\times4.142\times10^{-21}} = 4.30$ nm, against a spacing $n^{-1/3} = 0.23$ nm. $n\lambda_{\text{th}}^3 = 6.8\times10^{3}$. Completely degenerate at room temperature; classical statistics fails badly, which is why the electronic heat capacity of metals is about a hundred times smaller than equipartition predicts.

**(d)** Liquid helium: $n = 145/(4.003\times1.6605\times10^{-27}) = 2.18\times10^{28}\ \text{m}^{-3}$; $\lambda_{\text{th}} = 0.592$ nm at 2.17 K, spacing 0.36 nm; $n\lambda_{\text{th}}^3 = 4.5$. Quantum. The superfluid transition at 2.17 K occurs where this number is of order one, although helium is a strongly interacting liquid and the ideal-gas criterion is only a guide.

The pattern: low mass, low temperature and high density favour quantum behaviour. Electrons are quantum in every solid; atoms only when very cold or very dense.

---

## Problem 5 ★★ Galilean boosts and the frame dependence of the de Broglie wavelength

**(a)** Write $\psi' = \psi(\xi,t)\,e^{i\theta}$ with $\xi = x - vt$ and $\theta = (mvx - \tfrac12mv^2t)/\hbar$. Then, with derivatives of $\psi$ taken with respect to its own arguments,

$$
\begin{aligned}
\partial_t\psi' &= \left[\partial_t\psi - v\,\partial_\xi\psi - \frac{imv^2}{2\hbar}\psi\right]e^{i\theta},\\
\partial_x\psi' &= \left[\partial_\xi\psi + \frac{imv}{\hbar}\psi\right]e^{i\theta},\\
\partial_x^2\psi' &= \left[\partial_\xi^2\psi + \frac{2imv}{\hbar}\partial_\xi\psi - \frac{m^2v^2}{\hbar^2}\psi\right]e^{i\theta}.
\end{aligned}
$$

Therefore

$$
i\hbar\,\partial_t\psi' + \frac{\hbar^2}{2m}\partial_x^2\psi'
  = \left[i\hbar\,\partial_t\psi - i\hbar v\,\partial_\xi\psi + \tfrac12mv^2\psi + \frac{\hbar^2}{2m}\partial_\xi^2\psi + i\hbar v\,\partial_\xi\psi - \tfrac12mv^2\psi\right]e^{i\theta}.
$$

The terms in $v$ cancel in pairs, leaving $[i\hbar\,\partial_t\psi + (\hbar^2/2m)\partial_\xi^2\psi]e^{i\theta} = 0$.

**(b)** For $\psi = e^{i(kx-\omega t)}$: $\psi' = \exp\{i[k(x-vt) - \omega t + mvx/\hbar - mv^2t/2\hbar]\}$, a plane wave with

$$
k' = k + \frac{mv}{\hbar}, \qquad \omega' = \omega + kv + \frac{mv^2}{2\hbar}.
$$

With $\omega = \hbar k^2/2m$: $\hbar k'^2/2m = \hbar k^2/2m + kv + mv^2/2\hbar = \omega'$. So (3.1) holds, and $p' = \hbar k' = p + mv$, $E' = E + pv + \tfrac12mv^2$, the Galilean transformation of momentum and kinetic energy.

**(c)** For sound, the pattern of crests is a property of the medium's displacement field at an instant; viewing it from a moving frame cannot change the distance between crests, only the rate at which they pass. For a matter wave $\lambda = h/p$ and momentum is frame dependent, so the wavelength must be too. A particle at rest has infinite wavelength; seen from a moving frame it has $\lambda = h/mv$. The mechanism is the extra phase factor $e^{i\theta}$: $\psi$ is not a scalar under boosts. Nothing observable is harmed, because the factor has unit modulus: $\lvert\psi'(x,t)\rvert^2 = \lvert\psi(x-vt,t)\rvert^2$, the density simply translates. This is one more sign that $\psi$ is not a physical displacement field.

**(d)** The packet at rest is (9.3) with $p_0 = 0$ and centre $x_0$: $\psi_0(x,t) = (2\pi\sigma_0^2)^{-1/4}(1+it/t_s)^{-1/2}\exp[-(x-x_0)^2/4\sigma_0^2(1+it/t_s)]$. Boost with $v = v_0 = p_0/m$:

$$
\psi'(x,t) = \psi_0(x-v_0t,t)\,\exp\left[\frac{ip_0x}{\hbar} - \frac{ip_0^2t}{2m\hbar}\right].
$$

This is (9.3) apart from the constant phase $e^{-ip_0x_0/\hbar}$, which is unobservable.

---

## Problem 6 ★★ Probability current of travelling and evanescent waves

Use $j = (\hbar/m)\operatorname{Im}(\psi^*\partial_x\psi)$.

**(a)** $\partial_x\psi = ik(Ae^{ikx} - Be^{-ikx})$, so

$$
\psi^*\partial_x\psi = ik\left(\lvert A\rvert^2 - \lvert B\rvert^2 - A^*B\,e^{-2ikx} + AB^*e^{2ikx}\right).
$$

The last two terms are $AB^*e^{2ikx} - \text{c.c.}$, purely imaginary, so they contribute a real number after multiplying by $ik$ and drop out of the imaginary part. Hence

$$
j = \frac{\hbar k}{m}\left(\lvert A\rvert^2 - \lvert B\rvert^2\right).
$$

Right-going flux minus left-going flux. The interference term appears in the density, $\rho = \lvert A\rvert^2+\lvert B\rvert^2 + 2\operatorname{Re}(A^*Be^{-2ikx})$, but not in the current.

**(b)** $\partial_x\psi = \kappa(-Ce^{-\kappa x} + De^{\kappa x})$, so

$$
\psi^*\partial_x\psi = \kappa\left(-\lvert C\rvert^2e^{-2\kappa x} + \lvert D\rvert^2e^{2\kappa x} + C^*D - CD^*\right).
$$

The first two terms are real. $C^*D - CD^* = 2i\operatorname{Im}(C^*D)$. Hence

$$
j = \frac{2\hbar\kappa}{m}\operatorname{Im}(C^*D).
$$

**(c)** A single evanescent wave ($D = 0$ or $C = 0$) carries no current: it is a real function times a constant phase. This is total reflection: behind a totally reflecting interface the field is non-zero but transports nothing. Current through an evanescent region requires both the decaying and the growing exponential, with a phase difference between them. That is tunnelling: the growing term is generated by the far side of a barrier of finite thickness, and its amplitude, hence $j$, is exponentially small in the thickness. The classical counterpart is frustrated total internal reflection in optics, or leakage of a trapped seismic or acoustic mode through a thin high-velocity layer. [Module 03](../03-one-dimensional-systems/README.md) computes the transmitted fraction.

**(d)** A stationary state has $\psi = \varphi(x)e^{-iEt/\hbar}$, so $\rho = \lvert\varphi\rvert^2$ is independent of time and (6.3) reduces to $\partial_xj = 0$. Both results above are indeed independent of $x$, even though the densities are not.

---

## Problem 7 ★★ The SOFAR channel as a harmonic potential

**(a)** Matching $2\varepsilon x^2/B^2 = x^2/2L^2$ gives

$$
L = \frac{B}{2\sqrt{\varepsilon}} = \frac{1300}{2\times0.08585} = 7571\ \text{m}.
$$

The index is $n = c_1/c\simeq1 - x^2/2L^2$, so $n^2\simeq1 - x^2/L^2$ and $W = k_0(1-n^2)/2 = k_0x^2/2L^2$. The dictionary has $W\leftrightarrow V/\hbar = m\Omega^2x^2/2\hbar$ and $k_0\leftrightarrow m/\hbar$, so $k_0/L^2\leftrightarrow(m/\hbar)\Omega^2$, i.e.

$$
\Omega\leftrightarrow\frac{1}{L}.
$$

The oscillator "frequency" is a spatial frequency in range, $1/L = 1.32\times10^{-4}$ rad/m.

**(b)** Ehrenfest's theorem (10.3) translated ($t\to z$, $m\to k_0$, $V\to W$ in units with $\hbar = 1$) reads $k_0\,d^2\langle x\rangle/dz^2 = -\langle\partial_xW\rangle = -k_0\langle x\rangle/L^2$. Because $W$ is quadratic the average of the force is the force at the average, with no correction, so

$$
\frac{d^2\langle x\rangle}{dz^2} = -\frac{\langle x\rangle}{L^2}
$$

exactly, for any beam. The centroid oscillates with period $2\pi L = 47.6$ km, independent of frequency. This is the paraxial ray cycle distance; all paraxial rays in a parabolic duct have the same cycle distance, which is why such a duct focuses.

**(c)** A width that does not change must equal its own value a quarter period later: $\sigma_m = \hbar/2m\Omega\sigma_m$, so $\sigma_m^2 = \hbar/2m\Omega\to L/2k_0$:

$$
\sigma_m = \sqrt{\frac{L}{2k_0}} = \sqrt{\frac{Lc_1}{4\pi f}} .
$$

At 50, 100 and 400 Hz: $\sigma_m = 134$, 95 and 48 m. This is the lowest trapped mode of the channel (the oscillator ground state of [Module 04](../04-harmonic-oscillator/README.md)); it narrows as $f^{-1/2}$. A beam launched narrower or wider than $\sigma_m$ breathes between $\sigma_0$ and $L/2k_0\sigma_0$ twice per cycle.

**(d)** A sketch of the modification (the `split_step` and `moments` functions are those of script 02):

```python
c1, f, B, eps = 1500.0, 100.0, 1300.0, 0.00737
k0 = 2*np.pi*f/c1
L = B/(2*np.sqrt(eps))
x = (np.arange(4096) - 2048)*(8000.0/4096)        # depth from axis, m
s_m = np.sqrt(L/(2*k0))                            # 95.07 m
u0 = (2*np.pi*s_m**2)**-0.25*np.exp(-(x - 300.0)**2/(4*s_m**2))
W_quad = k0*x**2/(2*L**2)
c_munk = c1*(1 + eps*(2*x/B + np.exp(-2*x/B) - 1))
W_munk = k0*(1 - (c1/c_munk)**2)/2
# cap W far from the axis, where the beam never goes, to avoid aliasing
for W in (np.clip(W_quad, -1, 0.05), np.clip(W_munk, -1, 0.05)):
    u, snaps = split_step(u0, x, W, 1/k0, 25.0, 8000, store_every=1)   # 200 km
    # centroid and width from moments(); cycle distance from successive
    # downward zero crossings of the centroid
```

Results:

| Medium | Cycle distance (km) | Width range (m) |
|---|---|---|
| Quadratic $W$ | 47.573 | 95.067 to 95.067 |
| Full Munk profile | 48.12 | 70 to 123 |

For the quadratic duct the numerics reproduce $2\pi L = 47.573$ km and a width constant to about one part in $10^{6}$, as (b) and (c) require (the residual comes from the splitting error and from capping $W$ far from the axis). The Munk profile is not symmetric about its axis: it is stiffer above (toward the surface, $x<0$) than below, where it tends to a linear increase. The centroid excursion becomes asymmetric ($-246$ m to $+300$ m), the cycle distance lengthens by 1 per cent, and because the potential is no longer quadratic the width is not preserved and Ehrenfest's theorem no longer closes on the centroid alone. This anharmonicity is the wave-mechanical origin of the dependence of cycle distance on ray amplitude that produces the SOFAR arrival pattern.

---

## Problem 8 ★★ Diffraction of $\text{C}_{60}$

**(a)** $m = 720.6\times1.6605\times10^{-27} = 1.197\times10^{-24}$ kg. $\lambda = h/mv = 6.626\times10^{-34}/(1.197\times10^{-24}\times220) = 2.52\times10^{-12}$ m $= 2.52$ pm. The angle between orders is $\lambda/d = 2.52\times10^{-12}/10^{-7} = 25.2$ µrad, and at 1.25 m the orders are $31.5$ µm apart. The wavelength is about 280 times smaller than the molecule. Nothing in the theory requires the wavelength to exceed the size of the object; the wave describes the centre-of-mass coordinate.

**(b)** Coherence width $\lambda D/s = 2.52\times10^{-12}\times1.04/10^{-5} = 262$ nm, between two and three grating periods. So each molecule's centre-of-mass wavefunction is coherent across two to three slits; that is enough for diffraction orders at the grating angle, with peaks broader than an ideal many-slit grating would give. Far field: the Fresnel number of the coherent patch is $(262\ \text{nm})^2/(\lambda L) = 6.9\times10^{-14}/(2.52\times10^{-12}\times1.25) = 0.022\ll1$. The detector is in the Fraunhofer regime and (8.4) applies: the pattern is the momentum distribution imposed by the grating.

**(c)** The position of order $n$ is $x_n = n\lambda L/d\propto1/v$. A fractional spread $\Delta v/v\approx0.6$ smears the $n$th order over $\Delta x_n\approx0.6\,n\times31.5$ µm $= 19n$ µm, while the spacing between orders stays 31.5 µm. The first order (width about 19 µm, plus the 10 µm-scale collimation and detector widths) is distinguishable from the zeroth. The second order is smeared over 38 µm, more than the order spacing, and merges with its neighbours. The zeroth order is unaffected because it does not depend on $\lambda$. This is the temporal-coherence limit familiar from white-light fringes: the coherence length of the beam is about $\lambda\,v/\Delta v\approx1.7\lambda$, so path differences beyond about two wavelengths do not interfere. Later experiments selected velocities to narrow the spread.

---

## Problem 9 ★★ Spreading of an arbitrary free packet

**(a)** From the transform convention, $\psi(x) = (2\pi\hbar)^{-1/2}\int\tilde\psi(p)e^{ipx/\hbar}dp$. Then

$$
x\,\psi(x) = \frac{1}{\sqrt{2\pi\hbar}}\int\tilde\psi(p)\left(-i\hbar\frac{\partial}{\partial p}\right)e^{ipx/\hbar}dp
  = \frac{1}{\sqrt{2\pi\hbar}}\int\left(i\hbar\frac{\partial\tilde\psi}{\partial p}\right)e^{ipx/\hbar}dp ,
$$

after integrating by parts (the boundary term vanishes for a normalisable state). So multiplication by $x$ corresponds to $i\hbar\,\partial_p$ acting on $\tilde\psi$.

**(b)** From (7.2), $\tilde\psi(p,t) = \tilde\psi_0(p)\,e^{-ip^2t/2m\hbar}$. Apply $\hat x$:

$$
i\hbar\,\partial_p\tilde\psi(p,t) = e^{-ip^2t/2m\hbar}\left(i\hbar\,\partial_p + \frac{pt}{m}\right)\tilde\psi_0(p).
$$

This identity holds with any function of $p$ in place of $\tilde\psi_0$: moving $i\hbar\,\partial_p$ through the phase factor turns it into $i\hbar\,\partial_p + pt/m$. Applying it $n$ times gives $\hat x^n\tilde\psi(p,t) = e^{-ip^2t/2m\hbar}(\hat x + \hat pt/m)^n\tilde\psi_0$, where $\hat x = i\hbar\,\partial_p$ and $\hat p = p$ on the right act on the initial state. Since the phase cancels against its conjugate in any expectation value,

$$
\langle x\rangle_t = \left\langle\hat x + \frac{\hat pt}{m}\right\rangle_0 = \langle x\rangle_0 + \frac{\langle p\rangle t}{m},
\qquad
\langle x^2\rangle_t = \langle x^2\rangle_0 + \frac{t}{m}\langle\hat x\hat p+\hat p\hat x\rangle_0 + \frac{t^2}{m^2}\langle p^2\rangle .
$$

Subtracting $\langle x\rangle_t^2 = \langle x\rangle_0^2 + 2\langle x\rangle_0\langle p\rangle t/m + \langle p\rangle^2t^2/m^2$:

$$
\sigma_x^2(t) = \sigma_x^2(0) + \frac{t}{m}\left[\langle\hat x\hat p+\hat p\hat x\rangle_0 - 2\langle x\rangle_0\langle p\rangle\right] + \frac{t^2}{m^2}\sigma_p^2
  = \sigma_x^2(0) + \frac{2C_0}{m}t + \frac{\sigma_p^2}{m^2}t^2 .
$$

The free particle's operators evolve exactly like classical free-particle variables, $x(t) = x(0) + p\,t/m$; the result is the variance of that sum. (This is the Heisenberg picture of [Module 02](../02-formalism/README.md).)

**(c)** For (9.1) take $x_0 = 0$, $p_0 = 0$ without loss of generality (shifts change neither variances nor covariance). The wavefunction is then real, and for any real $\psi$: $\langle\hat x\hat p+\hat p\hat x\rangle = -i\hbar\int\psi\,(2x\,\partial_x\psi + \psi)\,dx = -i\hbar\int[\partial_x(x\psi^2)]\,dx = 0$. So $C_0 = 0$ and $\sigma_x^2(t) = \sigma_0^2 + \sigma_p^2t^2/m^2$ with $\sigma_p = \hbar/2\sigma_0$: this is (9.4), since $\sigma_pt/m = \sigma_0t/t_s$.

At a later time $t_1$, restart the clock. The same formula with initial data at $t_1$ gives $d\sigma_x^2/dt\rvert_{t_1} = 2C(t_1)/m$. Differentiating the result just found, $d\sigma_x^2/dt = 2\sigma_p^2t/m^2$. Hence $C(t) = \sigma_p^2t/m$. Then

$$
\sigma_x^2\sigma_p^2 - C^2 = \left(\sigma_0^2 + \frac{\sigma_p^2t^2}{m^2}\right)\sigma_p^2 - \frac{\sigma_p^4t^2}{m^2} = \sigma_0^2\sigma_p^2 = \frac{\hbar^2}{4}.
$$

The product $\sigma_x\sigma_p$ grows, but only because a covariance develops; the Gaussian saturates the stronger Schrödinger–Robertson inequality $\sigma_x^2\sigma_p^2 - C^2\ge\hbar^2/4$ at all times. In phase-space language the uncertainty ellipse shears at constant area.

**(d)** $\sigma_x^2(t)$ is a parabola in $t$ with positive curvature. It initially decreases if and only if $C_0<0$: position and momentum anticorrelated, so that the parts of the packet on the right are moving left. The minimum is at

$$
t_{\min} = -\frac{mC_0}{\sigma_p^2}, \qquad \sigma_{x,\min}^2 = \sigma_x^2(0) - \frac{C_0^2}{\sigma_p^2}.
$$

This is a focused beam before its waist, or a chirped pulse compressing in a dispersive line. Every free packet eventually spreads, as $\sigma_x\to\sigma_pt/m$.

---

## Problem 10 ★★ Gravity and rotation in a neutron interferometer

**(a)** $v = h/m_n\lambda = 6.626\times10^{-34}/(1.675\times10^{-27}\times1.419\times10^{-10}) = 2788$ m/s.

$$
q = \frac{2\pi\lambda m_n^2gA_0}{h^2} = \frac{2\pi\times1.419\times10^{-10}\times(1.675\times10^{-27})^2\times9.80\times1.0152\times10^{-3}}{(6.626\times10^{-34})^2} = 56.7\ \text{rad}.
$$

Check with the other form: $m_ngA_0/\hbar v = (1.675\times10^{-27}\times9.80\times1.0152\times10^{-3})/(1.0546\times10^{-34}\times2788) = 56.7$ rad. This is the theoretical value tabulated for this interferometer in the review by Abele and Leeb (2012), following Rauch and Werner; the measured value was 54.2 rad, the 4 per cent shortfall being attributed to bending of the crystal. One fringe requires $q\sin\phi = 2\pi$: $\sin\phi = 2\pi/56.7 = 0.1108$, $\phi = 6.36°$. A full rotation to vertical sweeps $q/2\pi = 9.0$ fringes.

**(b)** $q$ scales as $\lambda A_0$: $q = 56.7\times(0.1060/0.1419)\times(7.332/10.152) = 30.6$ rad.

**(c)** $2m_n\Omega A_0/\hbar = 2\times1.675\times10^{-27}\times7.292\times10^{-5}\times1.0152\times10^{-3}/1.0546\times10^{-34} = 2.35$ rad for $\mathbf{A}_0$ parallel to the rotation axis. The rotation axis makes an angle equal to the colatitude with the vertical. (i) Normal horizontal and north: $\boldsymbol\Omega\cdot\hat{\mathbf n} = \Omega\cos(\text{latitude})$, $\Delta\Phi_S = 2.35\times\cos38.95° = 1.83$ rad. (ii) Normal vertical: $\Omega\sin(\text{latitude})$, $\Delta\Phi_S = 2.35\times0.629 = 1.48$ rad. These are about 3 per cent of $q$: small, but far larger than the precision of the gravity measurement, so the Sagnac term has to be included in any quantitative test. It was measured separately by Werner, Staudenmann and Colella (1979) by rotating the interferometer about a vertical axis, which changes $\boldsymbol\Omega\cdot\mathbf{A}_0$ without changing the gravitational phase.

**(d)** $\Delta\Phi_{\text{grav}} = (m_n/\hbar)\,(gA_0\sin\phi/v)$ and $\Delta\Phi_S = (m_n/\hbar)\,(2\boldsymbol\Omega\cdot\mathbf{A}_0)$. Each is $m/\hbar$ times a quantity fixed by geometry, velocity and the acceleration or rotation of the laboratory. In the gravitational phase the mass enters once as inertial mass (through $\lambda = h/m_iv$, or equivalently the kinetic term of the Schrödinger equation) and once as gravitational mass (through $V = m_ggz$), so the measured $q$ tests $m_im_g$. The Sagnac phase is purely inertial and involves $m_i$ alone. Agreement of both with the same $m_n/\hbar$ is a test of the equivalence of inertial and gravitational mass for a quantum particle in a regime where the trajectory is not what is measured.

---

## Problem 11 ★★★ Computational: a double slit in time

**(a)** At late times (8.4) gives $\lvert\psi(x,t)\rvert^2 = (m/t)\lvert\tilde\psi(mx/t,0)\rvert^2$. The transform of the two-packet state is the single-packet transform times $2\cos(pd/2\hbar)$ (shift theorem), so $\lvert\tilde\psi(p)\rvert^2\propto e^{-2\sigma_0^2p^2/\hbar^2}\cos^2(pd/2\hbar)$, with period $h/d$ in $p$. In position, $p = mx/t$, so the fringe period is

$$
\Lambda(t) = \frac{ht}{md} .
$$

The packets overlap appreciably when $\sigma(t)\approx d/2$, i.e. $t\approx(d/2\sigma_0)\,t_s = 10\,t_s = 0.69$ ps, with $t_s = 2m_e\sigma_0^2/\hbar = 69.1$ fs.

**(b)** Each packet evolves by (9.3) with $p_0 = 0$ and centres $\pm d/2$. Writing $\tau = t/t_s$ and $G_\pm(x,t)$ for the normalised Gaussian densities of width $\sigma(t)$ centred at $\pm d/2$, the two amplitudes have moduli $\sqrt{G_\pm}$ and phases $\tau(x\mp d/2)^2/4\sigma_0^2(1+\tau^2)$ plus a common term. The phase difference is $-\tau xd/2\sigma_0^2(1+\tau^2)$. Hence

$$
\lvert\psi(x,t)\rvert^2 = \mathcal{N}^2\left[G_+ + G_- + 2\sqrt{G_+G_-}\,\cos\left(\frac{\tau\,x\,d}{2\sigma_0^2(1+\tau^2)}\right)\right],
$$

with $\mathcal N^2 = [2(1+e^{-d^2/8\sigma_0^2})]^{-1}\approx\tfrac12$. The exact fringe period is

$$
\Lambda(t) = \frac{4\pi\sigma_0^2(1+\tau^2)}{\tau d} = \frac{ht}{md}\left(1+\frac{t_s^2}{t^2}\right),
$$

which reduces to (a) for $t\gg t_s$. The fringes have appreciable amplitude only where $\sqrt{G_+G_-}$ is appreciable, that is, once the packets overlap.

**(c)** Free propagation needs only one kinetic step:

```python
kap = hbar/m_e; s0 = 2e-9; d = 40e-9
N, Lb = 16384, 3200e-9
x = (np.arange(N) - N//2)*(Lb/N)
g = lambda x0: (2*np.pi*s0**2)**-0.25*np.exp(-(x - x0)**2/(4*s0**2))
psi0 = g(d/2) + g(-d/2)
psi0 /= np.sqrt(np.sum(abs(psi0)**2)*(Lb/N))
psi = split_step(psi0, x, np.zeros(N), kap, t, 1)
```

Results (numerical density against the formula of (b), maximum difference relative to the peak):

| $t$ (ps) | $t/t_s$ | $\sigma(t)$ (nm) | max difference | $ht/md$ (nm) | exact $\Lambda$ (nm) | spacing of central maxima (nm) |
|---|---|---|---|---|---|---|
| 0.2 | 2.9 | 6.1 | $9\times10^{-13}$ | 3.64 | 4.07 | no visible fringes |
| 0.5 | 7.2 | 14.6 | $3\times10^{-12}$ | 9.09 | 9.27 | 9.18 |
| 2.0 | 28.9 | 57.9 | $3\times10^{-12}$ | 36.37 | 36.41 | 35.7 |

The numerical solution agrees with the analytic density to round-off. At 0.2 ps the packets (width 6 nm, separation 40 nm) do not overlap and the density is two separate humps. At 2 ps about three fringes fit under the envelope. The directly measured spacing of adjacent maxima is slightly smaller than $\Lambda$ because the sloping envelopes pull the maxima toward the centre; fitting the formula of (b), or dividing out the envelope first, removes that bias.

**(d)** The momentum distribution, $\propto e^{-2\sigma_0^2p^2/\hbar^2}\cos^2(pd/2\hbar)$, has fringes from $t=0$ and never changes, by (7.2). The interference is therefore present in the state all along. What changes is where it is visible: at early times it is in the momentum distribution only, and free evolution maps momentum onto position, (8.4). "The fringes appear when the packets overlap" is a statement about the position representation, not about when the superposition comes into being. Operationally, a time-of-flight measurement at any $t$ long enough reads out $\lvert\tilde\psi\rvert^2$; this is how interference of separated atomic clouds is observed.

---

## Problem 12 ★★★ Computational: losing the fringes

**(a)** For a single shot with relative phase $\varphi$, the far-field amplitude is $\psi_L + e^{i\varphi}\psi_R$ up to normalisation, where $\psi_{L,R}$ differ in the far field only by the phase $e^{\pm i\pi dx/\lambda L}$. The conditional density is $P(x\mid\varphi) = E(x)[1+\cos(2\pi x/\Lambda+\varphi)]$ with $E(x) = (a/\lambda L)\operatorname{sinc}^2(\pi ax/\lambda L)$ normalised to unit integral and $\Lambda = \lambda L/d$. Averaging over $\varphi$ with a normal density of standard deviation $s$:

$$
\langle\cos(\theta+\varphi)\rangle_\varphi = \operatorname{Re}\left[e^{i\theta}\langle e^{i\varphi}\rangle\right] = e^{-s^2/2}\cos\theta ,
$$

using the characteristic function of a Gaussian, $\langle e^{i\varphi}\rangle = e^{-s^2/2}$. So $P(x) = E(x)[1+\mathcal V\cos(2\pi x/\Lambda)]$ with $\mathcal V = e^{-s^2/2}$.

**(b)** 

$$
\left\langle\cos\frac{2\pi x}{\Lambda}\right\rangle = \int E(x)\cos\frac{2\pi x}{\Lambda}\,dx + \frac{\mathcal V}{2}\int E(x)\,dx + \frac{\mathcal V}{2}\int E(x)\cos\frac{4\pi x}{\Lambda}\,dx .
$$

The Fourier transform of $\operatorname{sinc}^2(\pi ax/\lambda L)$ is a triangle supported on spatial frequencies $\lvert f\rvert<a/\lambda L$. The first and third integrals are that transform evaluated at $f = d/\lambda L$ and $2d/\lambda L$, both outside the support when $d>a$. They vanish, leaving $\langle\cos(2\pi x/\Lambda)\rangle = \mathcal V/2$. With $N$ detections the statistical error of the estimator $2\overline{\cos}$ is about $\sqrt{2/N}$.

**(c)** Sampling by rejection: draw $x$ from the envelope by inverse-CDF, draw $\varphi$, accept with probability $\tfrac12[1+\cos(2\pi x/\Lambda+\varphi)]$.

```python
xg = np.linspace(-30*envelope, 30*envelope, 400001)
cdf = np.cumsum(np.sinc(a*xg/(lam*L))**2); cdf /= cdf[-1]
def sample(n, s, eta=0.0):
    out = []
    while sum(map(len, out)) < n:
        xs = np.interp(rng.random(2*n), cdf, xg)
        phi = rng.normal(0, s, 2*n) if s > 0 else np.zeros(2*n)
        which = rng.random(2*n) < eta                 # path recorded on this shot
        acc = np.where(which, 0.5, 0.5*(1 + np.cos(2*np.pi*xs/fringe + phi)))
        out.append(xs[rng.random(2*n) < acc])
    return np.concatenate(out)[:n]
V_est = 2*np.mean(np.cos(2*np.pi*sample(200_000, s)/fringe))
```

Results for $N = 2\times10^5$ (statistical error 0.003):

| $s$ (rad) | 0 | 0.5 | 1.0 | 1.5 | 2.0 | 3.0 |
|---|---|---|---|---|---|---|
| estimated $\mathcal V$ | 0.997 | 0.881 | 0.606 | 0.330 | 0.138 | 0.008 |
| $e^{-s^2/2}$ | 1.000 | 0.882 | 0.607 | 0.325 | 0.135 | 0.011 |

Agreement within the statistical error. A phase jitter of 3 rad erases the fringes.

**(d)** With probability $1-\eta$ the shot contributes $E(x)[1+\cos(2\pi x/\Lambda)]$; with probability $\eta$ the path is known, the two amplitudes do not interfere, and the shot contributes $\tfrac12(P_L+P_R) = E(x)$. The mixture is $E(x)[1+(1-\eta)\cos(2\pi x/\Lambda)]$, so $\mathcal V = 1-\eta$. Simulation: $\eta = 0.25, 0.5, 0.75$ give $\mathcal V = 0.747, 0.503, 0.250$.

On the screen alone the two mechanisms cannot be told apart: $s = \sqrt{-2\ln(1-\eta)}$ gives the identical distribution. This is general. Any process that leaves a record of the path somewhere, or that imprints a random relative phase, reduces the interference term by a factor, and the screen statistics depend only on that factor. The difference lies in whether the lost coherence could in principle be recovered (a classical random phase that is known, or measured, can be compensated shot by shot) and in correlations with the detector or environment. [Module 13](../13-density-matrices-entanglement/README.md) introduces the density matrix, which describes both cases with the same off-diagonal element, and [Module 14](../14-open-systems-decoherence/README.md) treats the dynamics.

---

## Problem 13 ★★ Explain or criticise

**(a)** The photoelectric effect establishes that light of frequency $\nu$ exchanges energy with matter in quanta $h\nu$, (1.6), with no accumulation delay. All of its features follow from a quantised atom (discrete and continuum electron states) driven by a classical electromagnetic wave treated with time-dependent perturbation theory: the transition rate is proportional to intensity, begins immediately, and requires $h\nu$ to exceed the binding energy. So the effect by itself does not require quantisation of the field (Lamb and Scully 1969). The Compton effect, with its recoil electrons detected in coincidence with the scattered photons (Bothe and Geiger 1925), is the evidence usually cited next, and it does rule out theories in which energy is conserved only on average; but its kinematics can also be reproduced with a classical field scattering from an electron wave. The decisive evidence is the anticorrelation of single-photon detections at a beam splitter (Grangier, Roger and Aspect 1986), which no classical-field model reproduces.

**(b)** If each electron went through one definite slit, the pattern with both open would be the sum of the single-slit patterns, $\tfrac12(P_L+P_R)$, which has no fringes. The observed pattern is $\lvert\psi_L+\psi_R\rvert^2/2 = \tfrac12(P_L+P_R)+\operatorname{Re}(\psi_L^*\psi_R)$. The interference term is measured directly in the experiment of Bach et al. (2013), where a mask opens either slit or both. Ignorance of a definite path is a classical mixture and gives no cross term. When the path is actually recorded, the fringes disappear (Problem 12d). The correct statement is that the amplitude, not the probability, is summed over the two paths. Whether there is nevertheless a definite path that the standard formalism does not describe is an interpretive question ([Module 29](../29-foundations-interpretations/README.md)); what is excluded is any such account in which the pattern is an average over independent single-slit behaviours.

**(c)** What spreads is the probability amplitude for the result of a position measurement on a point-like particle. Whenever the electron is detected it is found whole, at a point, with its full charge and mass; no experiment finds a fraction of an electron or an electron of larger radius. The width $\sigma(t)$ of (9.4) describes the scatter of detection positions over many identically prepared runs. The electron's charge radius is unmeasurably small at all times; scattering experiments bound it below $10^{-18}$ m.

**(d)** The phase velocity is the speed of surfaces of constant phase of a single plane-wave component. It is not the speed of anything observable: it changes when a constant is added to the potential energy (and becomes $c^2/v>c$ if the rest energy is included), while no measurement changes. Probability density moves with the group velocity, $d\omega/dk = \hbar k/m = v$, as the centroid of (9.4) shows. Nothing lags.

**(e)** Formally, (3.3) with $V=0$ is $\partial_t\psi = (i\hbar/2m)\nabla^2\psi$, and the substitution $t\to-i\tau$ does turn it into a diffusion equation; that connection is real and useful ([Module 12](../12-path-integrals/README.md)). But the factor of $i$ changes the character of the solutions completely. Diffusion is irreversible, damps each Fourier component as $e^{-Dk^2t}$, erases information and has a maximum principle. Schrödinger evolution multiplies each component by a pure phase $e^{-i\hbar k^2t/2m}$, (7.2): it is unitary, reversible (conjugate the wavefunction and the packet re-contracts), preserves the momentum distribution exactly, and supports interference. Widths grow as $t$ at late times, not $\sqrt t$. Quantum spreading is dispersion, not diffusion.

**(f)** Ehrenfest's theorem (10.3) is $m\,d^2\langle x\rangle/dt^2 = -\langle V'(x)\rangle$. Newton's law for the mean would need $-V'(\langle x\rangle)$ on the right. The two agree only if $V$ is at most quadratic, or approximately when the packet is narrow compared with the scale on which the force varies, (10.4). A free packet spreads, so even if the condition holds initially it eventually fails in any anharmonic potential. Moreover a state can satisfy Ehrenfest's theorem and be nothing like a classical particle: a superposition of two well-separated packets has a perfectly smooth $\langle x\rangle(t)$ halfway between them, where the particle is never found. The classical limit requires, in addition, an explanation of why such superpositions are not seen for large objects, which is decoherence ([Module 14](../14-open-systems-decoherence/README.md)).

---

## Problem 14 ★ Relativistic corrections as wide-angle error

**(a)** The exact kinetic energy is $E_k = \sqrt{m^2c^4+p^2c^2} - mc^2 = \dfrac{p^2}{2m} - \dfrac{p^4}{8m^3c^2} + \dots$. So

$$
\frac{p^2/2m - E_k}{E_k}\simeq\frac{p^4/8m^3c^2}{p^2/2m} = \frac{p^2}{4m^2c^2}\simeq\frac{E_k}{2mc^2}.
$$

The result is in fact exact, not merely leading order. Squaring $E_k + mc^2 = \sqrt{m^2c^4+p^2c^2}$ gives $p^2c^2 = E_k^2 + 2E_kmc^2$, the relation used in (2.3), so

$$
\frac{p^2}{2m} = E_k\left(1+\frac{E_k}{2mc^2}\right)
\quad\Longrightarrow\quad
\frac{p^2/2m - E_k}{E_k} = \frac{E_k}{2mc^2}\ \text{exactly}.
$$

For electrons ($2m_ec^2 = 1022$ keV): 54 eV, $5.3\times10^{-5}$; 600 eV, $5.9\times10^{-4}$; 100 keV, 0.098; 300 keV, 0.294. The Schrödinger expression overestimates the kinetic energy at given momentum. The Davisson–Germer and Bach experiments are safely non-relativistic; an electron microscope is not.

**(b)** A plane wave at angle $\theta$ has $k_x = k_0\sin\theta$. From (5.5) the exact deficit is $k_0-k_z = k_0(1-\cos\theta) = \dfrac{k_x^2}{2k_0} + \dfrac{k_x^4}{8k_0^3} + \dots$, and the paraxial equation keeps the first term. The fractional error is

$$
\frac{k_x^4/8k_0^3}{k_x^2/2k_0} = \frac{k_x^2}{4k_0^2} = \tfrac14\sin^2\theta .
$$

At 15°: $\tfrac14\sin^215° = 0.0167$. (The exact fractional shortfall of the paraxial value is $1 - \sin^2\theta/[2(1-\cos\theta)] = \sin^2(\theta/2) = 0.0170$; the paraxial equation underestimates $k_0-k_z$.) Setting $E_k/2m_ec^2 = 0.0167$ gives $E_k = 17$ keV. A 17 keV electron is to the Schrödinger equation what a 15° ray is to the 15-degree equation.

**(c)** $k_0 = 2\pi\times100/1500 = 0.4189$ rad/m, $k_x = k_0\sin15° = 0.1084$ rad/m. Exact $k_z = k_0\cos15° = 0.40461$ rad/m; paraxial $k_0 - k_x^2/2k_0 = 0.40485$ rad/m. The difference, $2.43\times10^{-4}$ rad/m, accumulates to 2.4 rad over 10 km, more than a third of a cycle.

So no: what matters is not the fractional error in the dispersion relation but the accumulated phase error compared with one radian, and specifically the error in the phase *difference* between components that are made to interfere. In migration, plane-wave components at different angles must add coherently at the image point, so a phase error that depends on angle defocuses the image; hence the wide-angle corrections to the parabolic equation. For a matter wave the same logic applies: an error common to all interfering components is an unobservable overall phase, and what counts is the differential error across the momenta present in the state. A quasi-monoenergetic 300 keV beam in a microscope is handled accurately by a Schrödinger-type paraxial equation provided the relativistic wavelength and mass are used in its coefficients, because the corrections are nearly the same for all the small-angle components of the beam.
