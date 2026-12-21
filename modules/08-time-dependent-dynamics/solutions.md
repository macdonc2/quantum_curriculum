# Module 08: Solutions

Worked solutions to [problems.md](problems.md). Equation numbers refer to the [module notes](README.md). Numerical values were computed with the constants in `scipy.constants`; the code listed for Problems 9 to 11 was run to produce the numbers quoted.

---

## Problem 1 ★ A kicked oscillator: first order against the exact answer

**(a)** The matrix element is $V_{10}(t) = -F(t)\langle1\vert\hat x\vert0\rangle = -F_0e^{-t^2/\tau^2}\sqrt{\hbar/2m\omega_0}$, and the Bohr frequency is $\omega_{10} = \omega_0$. Its Fourier transform is $\tilde V_{10}(\omega_0) = -F_0\tau\sqrt\pi\,e^{-\omega_0^2\tau^2/4}\sqrt{\hbar/2m\omega_0}$, so by (2.2), or directly (2.3),

$$
P_{0\to1} = \frac{\pi F_0^2\tau^2}{2m\hbar\omega_0}\,e^{-\omega_0^2\tau^2/2} .
$$

The factor $\tau^2e^{-\omega_0^2\tau^2/2}$ is largest at $\tau = \sqrt2/\omega_0$, where the pulse lasts about a fifth of an oscillation period: long enough to deliver impulse, short enough to contain the frequency $\omega_0$.

**(b)** $\hat x\propto\hat a+\hat a^\dagger$ connects $\lvert0\rangle$ only to $\lvert1\rangle$, so $V_{20} = 0$ and (2.1) gives nothing. At second order (2.4) the path $0\to1\to2$ contributes an amplitude proportional to $F_0^2$, so $P_{0\to2}\propto F_0^4$.

**(c)** With $\hat H = \hbar\omega_0(\hat a^\dagger\hat a+\tfrac12)-F(t)\sqrt{\hbar/2m\omega_0}\,(\hat a+\hat a^\dagger)$, the Heisenberg equation is

$$
\dot{\hat a} = \frac{i}{\hbar}[\hat H,\hat a] = -i\omega_0\hat a+\frac{i\,F(t)}{\sqrt{2m\hbar\omega_0}},
\qquad
\hat a(t) = e^{-i\omega_0t}\left[\hat a(-\infty)+\frac{i}{\sqrt{2m\hbar\omega_0}}\int_{-\infty}^{t}F(t')e^{i\omega_0t'}dt'\right] .
$$

The operator is shifted by a c-number, which is the definition of a displacement: the state that was annihilated by $\hat a$ before the pulse is afterwards an eigenstate of $\hat a$ with eigenvalue $\alpha e^{-i\omega_0t}$, $\alpha = i\tilde F(\omega_0)/\sqrt{2m\hbar\omega_0}$. So $\lvert\alpha\rvert^2 = \lvert\tilde F(\omega_0)\rvert^2/2m\hbar\omega_0$, which for the Gaussian is exactly the expression in (a). The exact probabilities are Poissonian:

$$
P_1 = \lvert\alpha\rvert^2e^{-\lvert\alpha\rvert^2},\qquad P_2 = \tfrac12\lvert\alpha\rvert^4e^{-\lvert\alpha\rvert^2} .
$$

First-order theory gives the leading term $\lvert\alpha\rvert^2$ of $P_1$ and misses the depletion factor $e^{-\lvert\alpha\rvert^2}$, which is of relative order $\lvert\alpha\rvert^2$, the total transition probability. $P_2$ begins at $\lvert\alpha\rvert^4\propto F_0^4$, as (b) said. Perturbation theory is an expansion in $\lvert\alpha\rvert^2$, and it is good exactly when the mean number of quanta delivered is small.

**(d)** $m = 39.96\times1.66054\times10^{-27} = 6.636\times10^{-26}$ kg, $F_0 = eE = 1.602\times10^{-20}$ N, $\omega_0 = 6.283\times10^{6}$ rad/s.

| $\tau$ | $\omega_0\tau$ | $\lvert\alpha\rvert^2$ = first-order $P_{0\to1}$ | exact $P_1$ | exact $P_2$ |
|---|---|---|---|---|
| 0.10 µs | 0.63 | 0.0753 | 0.0698 | $2.6\times10^{-3}$ |
| 1.0 µs | 6.3 | $2.5\times10^{-8}$ | $2.5\times10^{-8}$ | $3\times10^{-16}$ |

The short pulse is in the sudden regime ($\omega_0\tau<1$): it delivers an impulse and first-order theory is 8% high, the size of $\lvert\alpha\rvert^2$. The long pulse, only ten times longer, is adiabatic: the ion follows the slowly moving equilibrium position and is left unexcited, the suppression $e^{-\omega_0^2\tau^2/2} = 2.7\times10^{-9}$ being the spectral content of a smooth pulse at $\omega_0$. (Peak response, at $\tau = \sqrt2/\omega_0 = 0.225\ \mu$s, is $\lvert\alpha\rvert^2 = 0.17$.)

---

## Problem 2 ★ Tritium $\beta$ decay and the sudden approximation

**(a)** At 5.7 keV, $\gamma = 1+5.7/511 = 1.0112$ and $v/c = \sqrt{1-\gamma^{-2}} = 0.148$, so the electron crosses a Bohr radius in $a_0/v = 1.2\times10^{-18}$ s; at 18.6 keV, $v/c = 0.263$ and the time is $6.7\times10^{-19}$ s. Both are 20 to 40 times shorter than $\hbar/E_h = 2.4\times10^{-17}$ s, so $(T\Delta E/\hbar)^2\sim10^{-3}$ and the sudden approximation is good to about that level. (The nuclear charge itself changes in a far shorter time.)

**(b)** By (4.1) the probability is the squared overlap of the old state with the new eigenstate. In atomic units, with $Z=1$ before and $Z'=2$ after,

$$
\langle1s_{Z'}\vert1s_{Z}\rangle = 4\pi\,\frac{(ZZ')^{3/2}}{\pi}\int_0^\infty e^{-(Z+Z')r}r^2dr = \frac{8(ZZ')^{3/2}}{(Z+Z')^3} = \frac{8\cdot2^{3/2}}{27},
\qquad
P_{1s} = \frac{512}{729} = 0.7023 .
$$

For $2s$ with $Z'=2$: $\psi_{2s} = \pi^{-1/2}(1-r)e^{-r}$, so

$$
\langle2s_{Z'=2}\vert1s_{Z=1}\rangle = 4\int_0^\infty(1-r)\,e^{-2r}r^2dr = 4\left(\frac{2}{8}-\frac{6}{16}\right) = -\frac12,
\qquad
P_{2s} = \frac14 .
$$

**(c)** The initial state is spherically symmetric and the change in the Hamiltonian (the nuclear charge) is too. Angular momentum is conserved through the change, and the overlap of an $\ell=0$ function with any $\ell\ne0$ function vanishes by orthogonality of the spherical harmonics. (The recoil of the nucleus, neglected here, breaks this slightly.)

**(d)** Evaluating $P_n$: 0.70233, 0.25000, 0.01274, 0.00385, 0.00172, 0.00093 for $n = 1,\dots,6$, falling as $2^9e^{-8}/n^3$ for large $n$. Summing numerically to $n = 2\times10^5$ (the remainder is below $10^{-11}$) gives

$$
\sum_{n=1}^\infty P_n = 0.97373,
\qquad
P_{\rm shake\text{-}off} = 1-0.97373 = 0.0263 .
$$

So 70.2% of decays leave $\mathrm{He}^+$ in its ground state, 27.1% in a bound excited state and 2.6% doubly ionised.

**(e)** For the hydrogen $1s$ state $\langle\hat T\rangle = \tfrac12E_h$ and $\langle1/r\rangle = 1/a_0$, so $\langle\hat H_{Z=2}\rangle = \tfrac12E_h-2E_h = -1.5\,E_h = -40.8$ eV, against the $\mathrm{He}^+$ ground-state energy $-2E_h = -54.4$ eV. On average the ion keeps $0.5\,E_h = 13.6$ eV of electronic excitation, which is not available to the leptons. More to the point, the excitation is not the same in every decay: 70% of decays have the full endpoint energy and the rest have endpoints lower by at least the $1s\to2s$ energy of $\mathrm{He}^+$, 40.8 eV. The measured $\beta$ spectrum near its endpoint is a sum of branches with different endpoints, weighted by these probabilities. A neutrino mass is inferred from the shape of the spectrum within tens of eV of the endpoint, so the final-state distribution (for the $\mathrm T_2$ molecule, which adds rotational and vibrational excitations on the eV scale) must be computed and folded in, and its uncertainty is one of the systematic uncertainties of such experiments.

---

## Problem 3 ★★ From the golden rule to the Born cross-section

**(a)** The matrix element between box-normalised plane waves is

$$
V_{fi} = \frac{1}{L^3}\int e^{-i\mathbf k'\cdot\mathbf x}V(\mathbf x)e^{i\mathbf k\cdot\mathbf x}d^3x = \frac{\tilde V(\mathbf q)}{L^3},\qquad\mathbf q = \mathbf k'-\mathbf k .
$$

The golden rule (3.2) with the density of final states (3.3), $\rho\,d\Omega = L^3m\hbar k'\,d\Omega/(2\pi\hbar)^3$, gives

$$
dw = \frac{2\pi}{\hbar}\,\frac{\lvert\tilde V(\mathbf q)\rvert^2}{L^6}\,\frac{L^3\,m\hbar k'}{(2\pi\hbar)^3}\,d\Omega .
$$

The delta function in (3.2) sets $E_f = E_i$; the potential is static, so it can supply momentum but no energy, and $\hbar^2k'^2/2m = \hbar^2k^2/2m$ gives $k' = k$. Hence $q = 2k\sin(\theta/2)$.

**(b)** The incident state has one particle in $L^3$ moving at $v = \hbar k/m$, a flux $\hbar k/mL^3$. Dividing,

$$
\frac{d\sigma}{d\Omega} = \frac{dw/d\Omega}{\hbar k/mL^3} = \frac{2\pi}{\hbar}\,\frac{\lvert\tilde V\rvert^2}{L^3}\,\frac{m\hbar k}{(2\pi\hbar)^3}\,\frac{mL^3}{\hbar k} = \left(\frac{m}{2\pi\hbar^2}\right)^2\lvert\tilde V(\mathbf q)\rvert^2 .
$$

All powers of $L$ cancel: the rate is proportional to $1/L^3$ because one particle in a larger box is a weaker beam, and so is the flux. Units: $(\text{kg}/\text{J}^2\text{s}^2)^2(\text{J m}^3)^2 = \text{m}^2$ after using $\text{J} = \text{kg m}^2\text{s}^{-2}$.

**(c)** For a spherically symmetric potential $\tilde V(q) = (4\pi/q)\int_0^\infty V(r)\sin(qr)\,r\,dr$. With $V = (C/r)e^{-\mu r}$, $C = Z_1Z_2e^2/4\pi\varepsilon_0$,

$$
\tilde V(q) = \frac{4\pi C}{q}\int_0^\infty e^{-\mu r}\sin(qr)\,dr = \frac{4\pi C}{q^2+\mu^2},
\qquad
\frac{d\sigma}{d\Omega} = \left(\frac{2mC}{\hbar^2}\right)^2\frac{1}{(q^2+\mu^2)^2} .
$$

As $\mu\to0$, with $q^2 = 4k^2\sin^2(\theta/2)$ and $E = \hbar^2k^2/2m$,

$$
\frac{d\sigma}{d\Omega} = \left(\frac{2mC}{4\hbar^2k^2}\right)^2\frac{1}{\sin^4(\theta/2)} = \left(\frac{Z_1Z_2e^2}{16\pi\varepsilon_0E}\right)^2\frac{1}{\sin^4(\theta/2)} .
$$

This is Rutherford's formula. $\hbar$ has cancelled, and the first Born approximation happens to give the exact classical and exact quantum result for the Coulomb potential (Module 09 explains the coincidence). The screening is needed in the intermediate steps because the unscreened integral does not converge.

**(d)** $Z_1Z_2e^2/4\pi\varepsilon_0 = 2\times79\times1.440 = 227.5$ MeV fm. Dividing by $4E = 20$ MeV gives 11.38 fm; squaring, 129.4 fm$^2$; dividing by $\sin^4 30^\circ = 1/16$,

$$
\frac{d\sigma}{d\Omega} = 2.07\times10^{3}\ \text{fm}^2/\text{sr} = 20.7\ \text{b/sr} .
$$

**(e)** It is the first Born approximation for scattering by a weak heterogeneity: the scattered amplitude in direction $\hat{\mathbf k}'$ is proportional to the Fourier component of the perturbation at the scattering vector $\mathbf k'-\mathbf k$, which is the basis of diffraction tomography and of Born inversion of seismic reflection data. The golden rule's requirement that depletion of the initial state be negligible ($wt\ll1$ in first order) is the Born requirement that the incident wave be little changed in crossing the scatterer: single scattering. Its failure is multiple scattering, and the cure in both cases is to replace $V$ by the full transition operator.

---

## Problem 4 ★ The sodium D2 line

**(a)** $\Gamma = 1/\tau = 6.154\times10^{7}\ \text{s}^{-1}$, so $\Delta\nu = \Gamma/2\pi = 9.79$ MHz. With $\nu_0 = c/\lambda = 5.088\times10^{14}$ Hz, $Q = \nu_0/\Delta\nu = 5.2\times10^{7}$.

**(b)** Inverting (8.3) with $A = \Gamma$ and $\omega_0 = 2\pi c/\lambda = 3.197\times10^{15}$ rad/s,

$$
\lvert\mathbf d_{eg}\rvert = \sqrt{\frac{3\pi\varepsilon_0\hbar c^3\,\Gamma}{\omega_0^3}} = 2.11\times10^{-29}\ \text{C m} = 2.49\,ea_0 .
$$

A valence electron in a $3s\to3p$ transition has a dipole of a few $ea_0$, as it should.

**(c)** $I_{\rm sat} = \pi hc\,\Gamma/3\lambda^3 = 62.6\ \text{W/m}^2 = 6.26\ \text{mW/cm}^2$. The field amplitude follows from $I = \tfrac12\varepsilon_0cE_0^2$: $E_0 = 217$ V/m. By definition $s_0 = 2\Omega^2/\Gamma^2 = 1$ there, so $\Omega = \Gamma/\sqrt2 = 0.707\,\Gamma = 2\pi\times6.9$ MHz (and indeed $d_{eg}E_0/\hbar = 4.35\times10^{7}\ \text{rad/s} = 0.707\,\Gamma$). A few milliwatts per square centimetre, a field nine orders of magnitude below the atomic unit of field ($5.1\times10^{11}$ V/m), saturates the transition because the drive is resonant.

**(d)** $\sigma_0 = 3\lambda^2/2\pi = 1.66\times10^{-13}\ \text{m}^2$, which is $1.9\times10^{7}$ times $\pi a_0^2 = 8.8\times10^{-21}\ \text{m}^2$. To resonant light the atom is a disc of radius 230 nm.

**(e)** $\Delta\nu_D = \nu_0\sqrt{8\ln2\,k_BT/Mc^2}$ with $M = 3.818\times10^{-26}$ kg and $T = 500$ K gives 1.70 GHz, 174 times the natural width. In a vapour only the fraction of atoms whose velocity along the beam Doppler-shifts them to within about $\Gamma$ of the light is resonant.

**(f)** Each scattered photon transfers momentum $\hbar k$ on average (the re-emission is symmetric), and by (5.5) the scattering rate saturates at $\Gamma/2$:

$$
F_{\max} = \hbar k\,\frac\Gamma2 = \frac{h}{\lambda}\,\frac{\Gamma}{2} = 3.46\times10^{-20}\ \text{N},
\qquad
a_{\max} = \frac{F_{\max}}{M} = 9.1\times10^{5}\ \text{m/s}^2 = 9.2\times10^{4}\,g .
$$

An atom at 680 m/s would be stopped in $v^2/2a_{\max} = 0.25$ m, in 0.75 ms, after scattering $v/(\hbar k/M) = 2.3\times10^{4}$ photons (the recoil velocity is 2.95 cm/s). Staying in resonance is the difficulty: as the atom slows, its Doppler shift changes by 1.15 GHz, a hundred linewidths, which is why Zeeman slowers tune the atom with a spatially varying magnetic field.

---

## Problem 5 ★★ A strontium lattice clock as a geopotential meter

**(a)** By (5.7) the central fringe is $1/2T = 1.0$ Hz wide, so $Q = \nu_0/\Delta\nu = 4.3\times10^{14}$.

**(b)** From (W1.1),

$$
\frac{\delta\nu}{\nu_0} = \frac{1}{2\pi\,\nu_0\,T\sqrt N} = \frac{1}{2\pi\times4.292\times10^{14}\times0.50\times31.6} = 2.3\times10^{-17}
$$

per cycle. Independent cycles average as the inverse square root of their number, so $10^{-18}$ needs $(2.3\times10^{-17}/10^{-18})^2 = 550$ cycles, about nine minutes. (A caesium fountain with the same $T$ and a thousand times more atoms starts at $3.5\times10^{-14}$ and would need 40 years.)

**(c)** $\Delta\nu/\nu = g\,\Delta h/c^2$ with $g/c^2 = 1.091\times10^{-16}\ \text{m}^{-1}$: $10^{-18}$ corresponds to $\Delta h = 9.2$ mm. For $\Delta h = 1000$ m the fractional shift is $1.09\times10^{-13}$, which at 429 THz is 46.8 Hz, forty-seven linewidths. The higher clock runs fast.

**(d)** $GM_{\rm Moon}R_\oplus^2/d^3 = 4.903\times10^{12}\times(6.371\times10^{6})^2/(3.844\times10^{8})^3 = 3.5\ \text{m}^2\text{s}^{-2}$. Divided by $c^2$ this is $3.9\times10^{-17}$. The degree-2 tidal potential varies over the Earth's surface between $-\tfrac12$ and $+1$ times this scale, and the Earth's elastic response changes what a clock fixed to the ground sees by a factor of order one, so two clocks a continent apart see a relative modulation of a few $10^{-17}$ with semi-diurnal and diurnal periods (the Sun adds a little under half as much). That is tens of times larger than $10^{-18}$. Tides must be modelled, and conversely are measurable with clocks.

**(e)** The redshift between two clocks at rest on the rotating Earth depends on the difference of the potential that is constant on level surfaces: gravitational plus centrifugal, $W$. General relativity gives $\Delta\nu/\nu = \Delta W/c^2$ to this order, with no reference to the path between the clocks or to their geometric separation. Height enters only through $\Delta W\approx g\,\Delta h$, and $g$ varies from place to place. Two clocks on the same equipotential tick at the same rate whatever their ellipsoidal heights. A clock network therefore measures differences of geopotential number directly, and so realises the surface to which heights are referred, the geoid, and physical (orthometric or normal) heights, without the accumulating errors of spirit levelling over long distances and independently of the satellite gravity models used to turn GNSS ellipsoidal heights into physical ones.

---

## Problem 6 ★★ The Hahn echo and what it filters

**(a)** Use (5.3). During a pulse the vector rotates about the $u$ axis: $\dot v = -\Omega w$, $\dot w = \Omega v$, so after a rotation angle $\vartheta$, $v\to v\cos\vartheta-w\sin\vartheta$ and $w\to w\cos\vartheta+v\sin\vartheta$. Between pulses $\dot u = \delta v$, $\dot v = -\delta u$: a rotation about the $w$ axis by the accumulated angle $\varphi = \int\delta\,dt$, $u\to u\cos\varphi+v\sin\varphi$, $v\to v\cos\varphi-u\sin\varphi$.

1. Start: $(0,0,-1)$. After the $\pi/2$ pulse: $(0,1,0)$.
2. After the first wait: $(\sin\varphi_1,\cos\varphi_1,0)$.
3. The $\pi$ pulse sends $v\to-v$, $w\to-w$: $(\sin\varphi_1,-\cos\varphi_1,0)$.
4. After the second wait: $u = \sin\varphi_1\cos\varphi_2-\cos\varphi_1\sin\varphi_2 = \sin(\varphi_1-\varphi_2)$, $v = -\cos\varphi_1\cos\varphi_2-\sin\varphi_1\sin\varphi_2 = -\cos(\varphi_1-\varphi_2)$.
5. The final $\pi/2$ pulse gives $w = v_{\rm before} = -\cos(\varphi_1-\varphi_2)$.

Hence $P_e = \tfrac12(1+w) = \sin^2[(\varphi_1-\varphi_2)/2]$. For a constant detuning $\varphi_1 = \varphi_2$ and $P_e = 0$ whatever its value: the atom is returned to the ground state. Without the $\pi$ pulse step 3 is absent, the angles add, $w = \cos(\varphi_1+\varphi_2)$ and $P_e = \cos^2(\delta T/2)$, which is (5.7). The echo trades the sensitivity to $\delta$ that a clock wants for immunity to it.

**(b)** $\varphi_1 = \delta_0T/2+\beta T^2/8$ and $\varphi_2 = \delta_0T/2+3\beta T^2/8$, so $\varphi_1-\varphi_2 = -\beta T^2/4$ and $P_e = \sin^2(\beta T^2/8)$. The constant part has cancelled; the drift has not.

**(c)** Integrating, with $a = \omega_mT/2$,

$$
\varphi_1-\varphi_2 = \frac{\delta_m}{\omega_m}\bigl[2\sin(a+\vartheta)-\sin\vartheta-\sin(2a+\vartheta)\bigr] = \frac{4\delta_m}{\omega_m}\,\sin^2\!\Bigl(\frac{\omega_mT}{4}\Bigr)\sin\Bigl(\frac{\omega_mT}{2}+\vartheta\Bigr),
$$

using $\sin\vartheta+\sin(2a+\vartheta) = 2\sin(a+\vartheta)\cos a$. The envelope $(4\delta_m/\omega_m)\sin^2(\omega_mT/4)$ vanishes as $\omega_m\to0$ (like $\delta_m\omega_mT^2/4$: slow noise is rejected), vanishes again at $\omega_mT = 4\pi$ (two full periods of modulation, one in each half, each integrating to zero), and is largest where $\tan x = 2x$ with $x = \omega_mT/4$, that is at $\omega_mT = 4.66$ (modulation frequency $0.74/T$), where it equals $0.72\,\delta_mT$. This is close to the condition $\omega_mT = 2\pi$ under which the sign reversal by the $\pi$ pulse is synchronous with the sign reversal of the modulation, where the envelope is $2\delta_mT/\pi = 0.64\,\delta_mT$. The echo is a band-pass filter centred a little below $1/T$. Applying $n$ equally spaced $\pi$ pulses moves the pass band to $n/2T$ and narrows it, which is the principle of noise spectroscopy with CPMG sequences.

**(d)** Here $\delta_0 = k_{\rm eff}v_0$ and $\beta = k_{\rm eff}g$. By (b) the fringe phase is $\varphi_1-\varphi_2 = -k_{\rm eff}g\,T^2/4$, independent of $v_0$: the echo cancels the Doppler shift of the launch velocity, which differs from atom to atom, and keeps the acceleration, which is common to all. With pulse separation $T_s = T/2$ the phase is $k_{\rm eff}gT_s^2$ in magnitude. For rubidium, $k_{\rm eff} = 4\pi/780\ \text{nm} = 1.611\times10^{7}\ \text{m}^{-1}$ and $T_s = 0.10$ s:

$$
\lvert\varphi_1-\varphi_2\rvert = 1.611\times10^{7}\times9.807\times(0.10)^2 = 1.58\times10^{6}\ \text{rad} .
$$

A phase resolution of 1 mrad gives $\delta g/g = 10^{-3}/1.58\times10^{6} = 6\times10^{-10}$, or $0.6\ \mu$Gal ($6\times10^{-9}\ \text{m/s}^2$). This is the working principle of the absolute quantum gravimeter of Module 17.

---

## Problem 7 ★★ Landau–Zener in the Sun: the MSW effect

Preliminaries: $\sin^2\theta = 0.307$ gives $\cos2\theta = 0.386$, $\sin2\theta = 0.9225$, $\sin^22\theta = 0.851$. Write $k\equiv\Delta m^2c^4/2E = 7.5\times10^{-5}/2\times10^{7}\ \text{eV} = 3.75\times10^{-12}$ eV.

**(a)** The diagonal elements are equal when $V_e = k\cos2\theta = 1.45\times10^{-12}$ eV. Dividing by $7.63\times10^{-14}$ eV per $N_A\ \text{cm}^{-3}$,

$$
n_e^{\rm res} = 19.0\ N_A\ \text{cm}^{-3} .
$$

The neutrino is born at about $90\,N_A\ \text{cm}^{-3}$ and leaves through vanishing density, so it crosses the resonance. (With the exponential profile of the problem, $n_e = 90\,N_Ae^{-r/r_0}\ \text{cm}^{-3}$ measured from the production point, the crossing is at $r = r_0\ln(90/19.0) = 1.56\,r_0 = 0.15\,R_\odot$; in the standard solar model, where the same exponential describes the density outside the core, it lies at about a quarter of the solar radius from the centre.)

**(b)** Subtracting the mean of the diagonal elements, $\hat H = \tfrac12(V_e-k\cos2\theta)\sigma_z+\tfrac12k\sin2\theta\,\sigma_x$. Comparing with (6.1),

$$
W = \tfrac12k\sin2\theta,\qquad \alpha t\to V_e(r)-k\cos2\theta,\qquad \alpha = \Bigl\lvert\frac{dV_e}{dt}\Bigr\rvert = c\,\frac{V_e}{r_0}\Big\vert_{\rm res} = \frac{c\,k\cos2\theta}{r_0},
$$

using $n_e\propto e^{-r/r_0}$ and $r = ct$. Then

$$
\frac{2\pi W^2}{\hbar\alpha} = \frac{2\pi\,k^2\sin^22\theta/4}{\hbar c\,k\cos2\theta/r_0} = \frac{\pi}{2}\,\frac{k\sin^22\theta}{\cos2\theta}\,\frac{r_0}{\hbar c} = \frac{\pi}{2}\gamma .
$$

Numerically $k\sin^22\theta/\cos2\theta = 8.27\times10^{-12}$ eV; divided by $\hbar c = 1.9733\times10^{-7}$ eV m this is $4.19\times10^{-5}\ \text{m}^{-1}$; times $r_0 = 6.60\times10^{7}$ m,

$$
\gamma = 2.8\times10^{3},\qquad P_{\rm dia} = e^{-\pi\gamma/2} = e^{-4300} .
$$

The crossing is adiabatic beyond any conceivable correction. Physically: the oscillation length at resonance, $2\pi\hbar c/(k\sin2\theta)\approx360$ km, is tiny compared with the scale height of 66 000 km. The neutrino follows its instantaneous eigenstate.

**(c)** In matter the mixing angle $\theta_m$ diagonalises $\hat H$: $\tan2\theta_m = \sin2\theta/(\cos2\theta-x)$ with $x = V_e/k$. At production $x = 90\times7.63\times10^{-14}/3.75\times10^{-12} = 1.83$, so

$$
\cos2\theta_m = \frac{\cos2\theta-x}{\sqrt{(\cos2\theta-x)^2+\sin^22\theta}} = \frac{-1.446}{1.715} = -0.843,\qquad\theta_m = 73.7^\circ .
$$

The $\nu_e$ is born mostly as the *heavier* matter eigenstate: $\lvert\nu_e\rangle = \cos\theta_m\lvert\nu_{1m}\rangle+\sin\theta_m\lvert\nu_{2m}\rangle$ with $\sin^2\theta_m = 0.92$. Adiabatic propagation preserves the two populations while the eigenstates turn into the vacuum mass eigenstates $\lvert\nu_1\rangle,\lvert\nu_2\rangle$, whose $\nu_e$ content is $\cos^2\theta$ and $\sin^2\theta$. Their relative phase is scrambled by the enormous number of oscillation lengths and the spread of production points, so probabilities add:

$$
P_{ee} = \cos^2\theta_m\cos^2\theta+\sin^2\theta_m\sin^2\theta = \tfrac12\bigl(1+\cos2\theta_m\cos2\theta\bigr) = \tfrac12(1-0.843\times0.386) = 0.34 .
$$

Vacuum oscillations alone, phase-averaged, would give $1-\tfrac12\sin^22\theta = 0.57$. In the limit of very high production density $\theta_m\to90^\circ$ and $P_{ee}\to\sin^2\theta = 0.31$: the neutrino emerges as pure $\nu_2$. The deficit of high-energy solar $\nu_e$ to about a third, with the total flux of all flavours intact, is what the SNO experiment found: a ratio of charged-current to neutral-current rates of about a third for ${}^8\mathrm B$ neutrinos. It is an avoided crossing swept adiabatically: the state keeps its label and changes its character, exactly as in Section 6 with $P_{\rm dia}=0$.

**(d)** A resonance exists only if the production density exceeds $n_e^{\rm res}\propto1/E$. Setting $n_e^{\rm res} = 90\,N_A\ \text{cm}^{-3}$ gives $E = 10\ \text{MeV}\times19.0/90 = 2.1$ MeV. Below about 2 MeV there is no level crossing. For pp neutrinos at 0.3 MeV, $x = 0.055$, the matter term is a small perturbation, $\theta_m\approx\theta$, and $P_{ee}\approx0.57$, the vacuum value. The theory therefore predicts a survival probability that falls from about 0.57 below 1 MeV, through 0.40 at 5 MeV, to about a third at 10 MeV and above, and the measured rates of pp, ${}^7\mathrm{Be}$ and ${}^8\mathrm B$ neutrinos follow that pattern.

---

## Problem 8 ★★ A spin in a rotating field, exactly

**(a)** $\hat{\mathbf n}(t)\cdot\boldsymbol\sigma = e^{-i\omega_rt\sigma_z/2}\,[\hat{\mathbf n}(0)\cdot\boldsymbol\sigma]\,e^{i\omega_rt\sigma_z/2}$, because $e^{-i\phi\sigma_z/2}$ rotates a spin operator by $\phi$ about $z$ (Module 05). Substituting $\lvert\psi\rangle = e^{-i\omega_rt\sigma_z/2}\lvert\chi\rangle$ in the Schrödinger equation, the derivative of the exponential contributes $\tfrac12\hbar\omega_r\sigma_z$ on the left, and

$$
i\hbar\,\frac{d}{dt}\lvert\chi\rangle = \hat{\tilde H}\lvert\chi\rangle,\qquad
\hat{\tilde H} = \frac\hbar2\bigl[\omega_L\hat{\mathbf n}(0)\cdot\boldsymbol\sigma-\omega_r\sigma_z\bigr] = \frac{\hbar\omega_{\rm eff}}{2}\,\hat{\mathbf m}\cdot\boldsymbol\sigma,
$$

$$
\omega_{\rm eff} = \sqrt{\omega_L^2+\omega_r^2-2\omega_L\omega_r\cos\theta},\qquad
\hat{\mathbf m} = \frac{(\omega_L\sin\theta,\ 0,\ \omega_L\cos\theta-\omega_r)}{\omega_{\rm eff}} .
$$

In the rotating frame the spin sees a static effective field, tilted from $\hat{\mathbf n}(0)$ towards $-z$.

**(b)** After one turn $e^{-i\omega_rT_r\sigma_z/2} = e^{-i\pi\sigma_z} = -\mathbb 1$, so $\lvert\psi(T_r)\rangle = -e^{-i\hat{\tilde H}T_r/\hbar}\lvert\psi(0)\rangle$. With $e^{-i\hat{\tilde H}t/\hbar} = \cos(\omega_{\rm eff}t/2)-i\sin(\omega_{\rm eff}t/2)\,\hat{\mathbf m}\cdot\boldsymbol\sigma$ and $\langle+\hat{\mathbf n}\vert\hat{\mathbf m}\cdot\boldsymbol\sigma\vert+\hat{\mathbf n}\rangle = \hat{\mathbf m}\cdot\hat{\mathbf n}(0)\equiv\cos\beta$,

$$
\langle\psi(0)\vert\psi(T_r)\rangle = -\Bigl[\cos\frac{\omega_{\rm eff}T_r}{2}-i\cos\beta\,\sin\frac{\omega_{\rm eff}T_r}{2}\Bigr],
\qquad
\cos\beta = \frac{\omega_L-\omega_r\cos\theta}{\omega_{\rm eff}} .
$$

**(c)** $P_{\rm leave} = 1-\lvert\langle\psi(0)\vert\psi(T_r)\rangle\rvert^2 = (1-\cos^2\beta)\sin^2(\omega_{\rm eff}T_r/2)$, and $1-\cos^2\beta = [\omega_{\rm eff}^2-(\omega_L-\omega_r\cos\theta)^2]/\omega_{\rm eff}^2 = \omega_r^2\sin^2\theta/\omega_{\rm eff}^2$. So

$$
P_{\rm leave} = \frac{\omega_r^2\sin^2\theta}{\omega_{\rm eff}^2}\,\sin^2\frac{\pi\,\omega_{\rm eff}}{\omega_r}\;\le\;\frac{\omega_r^2\sin^2\theta}{\omega_{\rm eff}^2} .
$$

This is Rabi's formula: the spin precesses about $\hat{\mathbf m}$, which makes the small angle $\beta\approx\omega_r\sin\theta/\omega_L$ with $\hat{\mathbf n}$. It agrees with (4.6): here $\lvert\langle-\vert\dot{\hat H}\vert+\rangle\rvert = \tfrac12\hbar\omega_L\omega_r\sin\theta$ and the gap is $\hbar\omega_L$, so the adiabaticity parameter is $\omega_r\sin\theta/2\omega_L$, whose square, times four for the worst phase, is the bound above.

**(d)** For $\omega_r\ll\omega_L$, $\cos\beta = 1-O(\omega_r^2/\omega_L^2)$, so to first order the bracket in (b) is $e^{-i\omega_{\rm eff}T_r/2}$ and the phase of the overlap is $\pi-\omega_{\rm eff}T_r/2$. Expanding,

$$
\omega_{\rm eff} = \omega_L-\omega_r\cos\theta+\frac{\omega_r^2\sin^2\theta}{2\omega_L}+\dots,
\qquad
\frac{\omega_{\rm eff}T_r}{2} = \frac{\omega_LT_r}{2}-\pi\cos\theta+\frac{\pi}{2}\sin^2\theta\,\frac{\omega_r}{\omega_L}+\dots
$$

$$
\arg\langle\psi(0)\vert\psi(T_r)\rangle = \underbrace{-\frac{\omega_LT_r}{2}}_{\text{dynamical}}+\underbrace{\pi(1+\cos\theta)}_{\equiv-\pi(1-\cos\theta)\ (\mathrm{mod}\ 2\pi)}-\frac{\pi}{2}\sin^2\theta\,\frac{\omega_r}{\omega_L}+\dots
$$

The first term is $-E_+T_r/\hbar$ with $E_+ = \tfrac12\hbar\omega_L$. The second is the Berry phase $-\Omega_C/2$ of (7.5), with $\Omega_C = 2\pi(1-\cos\theta)$; note that it came out of the *dynamics*, as the $\omega_r$-independent part of what is left after the dynamical phase is removed. The third is the correction in (7.6). Script 03 confirms all three numerically.

**(e)** The ratio of the correction to the Berry phase is

$$
\frac{(\pi/2)\sin^2\theta\,(\omega_r/\omega_L)}{\pi(1-\cos\theta)} = \frac{1+\cos\theta}{2}\,\frac{\omega_r}{\omega_L} = 0.75\,\frac{\omega_r}{\omega_L}\quad(\theta = 60^\circ),
$$

so 1% requires $\omega_r/\omega_L<0.0133$. At 1.00 G, $\omega_L/2\pi = 2916$ Hz and the turn must take longer than $1/(0.0133\times2916\ \text{Hz}) = 25.7$ ms, in which a 2200 m/s neutron travels 57 m. At 100 G the time is 0.257 ms and the distance 0.57 m, a practical length for a helical coil. The probability of a spin flip is then at most $(0.0133\times\sin60^\circ)^2 = 1.3\times10^{-4}$. The phase error is first order in the slowness and the population error second order, so the phase is the more demanding test of adiabaticity.

---

## Problem 9 ★★ Berry phases and Chern numbers of a spin 1

```python
import numpy as np

rng = np.random.default_rng(9)
r2 = 1 / np.sqrt(2)
JX = r2 * np.array([[0, 1, 0], [1, 0, 1], [0, 1, 0]], dtype=complex)
JY = r2 * np.array([[0, -1j, 0], [1j, 0, -1j], [0, 1j, 0]])
JZ = np.diag([1.0, 0.0, -1.0]).astype(complex)


def unit(th, ph):
    return np.array([np.sin(th) * np.cos(ph), np.sin(th) * np.sin(ph), np.cos(th)])


def states(n, eps=0.0):
    """Eigenvectors of n.J + eps Jz^2 as columns, ascending energy, each with a random phase."""
    _, v = np.linalg.eigh(n[0] * JX + n[1] * JY + n[2] * JZ + eps * JZ @ JZ)
    return v * np.exp(2j * np.pi * rng.random(3))


def wrap(a):
    return (a + np.pi) % (2 * np.pi) - np.pi


# (a) cones: column 2 is m = +1, column 1 is m = 0, column 0 is m = -1
N = 2000
phis = np.linspace(0, 2 * np.pi, N, endpoint=False)
for deg in (30, 50, 75, 110):
    th = np.deg2rad(deg)
    vs = [states(unit(th, p)) for p in phis]
    solid = 2 * np.pi * (1 - np.cos(th))
    for col, m in ((2, 1), (1, 0), (0, -1)):
        prod = np.prod([np.vdot(vs[k][:, col], vs[(k + 1) % N][:, col]) for k in range(N)])
        gamma = -np.angle(prod)                                   # eq. (7.3)
        assert abs(wrap(gamma + m * solid)) < 1e-4                # eq. (7.5)
        print(f"theta = {deg:3d} deg, m = {m:+d}: gamma = {gamma:+.5f}, -m Omega (wrapped) = {wrap(-m * solid):+.5f}")


# (b), (c) Chern numbers from the Berry phase of every cell of a (theta, phi) grid
def chern(eps, nth=60, nph=120):
    th = np.linspace(0, np.pi, nth + 1)
    ph = np.linspace(0, 2 * np.pi, nph, endpoint=False)
    v = np.array([[states(unit(t, p), eps) for p in ph] for t in th])   # (nth+1, nph, 3, 3)
    total = np.zeros(3)
    for i in range(nth):
        for j in range(nph):
            jp = (j + 1) % nph
            for b in range(3):
                corners = [v[i, j, :, b], v[i + 1, j, :, b], v[i + 1, jp, :, b], v[i, jp, :, b]]  # counter-clockwise from outside
                loop = np.prod([np.vdot(corners[k], corners[(k + 1) % 4]) for k in range(4)])
                total[b] += -np.angle(loop)
    return total / (2 * np.pi)


for eps in (0.0, 0.5, 1.5):
    c = chern(eps)
    assert np.allclose(c, np.round(c), atol=1e-6) and abs(c.sum()) < 1e-6
    print(f"eps = {eps}: Chern numbers (lowest, middle, highest level) = {np.round(c).astype(int)}")
```

**(a)** Output (phases in radians, wrapped into $(-\pi,\pi]$):

| $\theta$ | $\Omega_C$ (sr) | $\gamma_{+1}$ | $\gamma_0$ | $\gamma_{-1}$ | $-\Omega_C$ wrapped |
|---|---|---|---|---|---|
| $30^\circ$ | 0.8418 | $-0.84179$ | 0.00000 | $+0.84179$ | $-0.84179$ |
| $50^\circ$ | 2.2444 | $-2.24443$ | 0.00000 | $+2.24443$ | $-2.24443$ |
| $75^\circ$ | 4.6570 | $+1.62621$ | 0.00000 | $-1.62621$ | $+1.62621$ |
| $110^\circ$ | 8.4322 | $-2.14898$ | 0.00000 | $+2.14898$ | $-2.14898$ |

In every case $\gamma_m = -m\,\Omega_C$ modulo $2\pi$, as (7.5) states: a spin-1 state with $m = 1$ acquires the whole solid angle where a spin-½ acquires half, and the $m=0$ state acquires nothing. This is the quantum statement behind the rotation of a polarisation vector by $\Omega_C$ (Section 7.4): the two circular polarisations are $m = \pm1$.

**(b)** For $\epsilon = 0$ the code returns $(+2,0,-2)$ for the levels in ascending order, which are $m = -1,0,+1$: $C_m = -2m$, the flux $-4\pi m$ of the monopole field $\mathbf F_m = -m\mathbf R/R^3$ divided by $2\pi$.

*Why an integer.* The Berry phases of all the cells add up to the phase of a product in which every link between neighbouring grid points appears twice, once in each direction, because the sphere has no boundary. The two appearances are complex conjugates, so the full product is real and positive: the sum of the cell phases is a multiple of $2\pi$. Equivalently, shrinking the bounding loop $C$ of (7.2) to a point must give $e^{i\gamma} = 1$. The number is exact on any grid fine enough that each cell phase is smaller than $\pi$ in magnitude, which is why the lattice method is preferred to integrating the curvature formula.

*Why they sum to zero.* The three eigenvectors at each point form a unitary matrix, and the sum of the three Berry connections is $i\operatorname{Tr}(U^\dagger\nabla U) = -\nabla\arg\det U$, a pure gradient with no curvature. Curvature can only be moved between levels, not created.

**(c)** For $\epsilon = 0.5$: $(+2,0,-2)$, unchanged. For $\epsilon = 1.5$: $(0,+2,-2)$. The lowest and middle levels have exchanged two units; the top level is untouched.

A Chern number is an integer and cannot change continuously. It can change only when the level touches another somewhere on the sphere, at which point (7.2) is singular and the eigenvector is undefined. Look along the axis, where $\hat H$ is diagonal. At $\hat{\mathbf n} = +\hat{\mathbf z}$ the energies are $m+\epsilon m^2 = (1+\epsilon,\ 0,\ -1+\epsilon)$ for $m = (1,0,-1)$: the lower two meet at $\epsilon = 1$. At $\hat{\mathbf n} = -\hat{\mathbf z}$ they are $-m+\epsilon m^2 = (-1+\epsilon,\ 0,\ 1+\epsilon)$: again the lower two meet at $\epsilon = 1$. So at $\epsilon = 1$ two degeneracy points, one at each pole, pass through the unit sphere of directions together, each carrying one unit of Chern number from the lowest level to the middle one. The highest level never touches another for $\epsilon>0$ and keeps $C = -2$. In the three-dimensional space of $\mathbf R = R\,\hat{\mathbf n}$ the degeneracies are point sources of curvature, and the Chern number of a sphere counts the charge inside it; changing $\epsilon$ at fixed $R=1$ is equivalent to moving the sphere across the charges. This is the mechanism of every topological transition in Module 26, where the sphere becomes a Brillouin zone.

---

## Problem 10 ★★ Ramsey fringes in a thermal beam

```python
import numpy as np
from scipy import constants as C
from scipy.optimize import brentq, minimize_scalar


def ramsey(delta, omega, tau, T):
    """Eq. (5.6)."""
    gen = np.sqrt(omega**2 + delta**2)
    s, c = np.sin(0.5 * gen * tau), np.cos(0.5 * gen * tau)
    return 4 * omega**2 / gen**2 * s**2 * (c * np.cos(0.5 * delta * T) - delta / gen * s * np.sin(0.5 * delta * T)) ** 2


M = 132.905 * C.atomic_mass            # caesium mass, kg
ALPHA = np.sqrt(2 * C.k * 360.0 / M)   # most probable speed in the oven, m/s
L_ARM, L_DRIFT = 0.010, 1.0            # interaction length and separation, m
v = np.linspace(0.02, 5.0, 2000) * ALPHA             # speeds, m/s
wgt = (v / ALPHA) ** 3 * np.exp(-(v / ALPHA) ** 2)   # beam (flux-weighted) distribution
wgt /= wgt.sum()


def beam(f, omega):
    """Velocity-averaged transition probability at detuning f (Hz)."""
    d = 2 * np.pi * np.atleast_1d(f)[:, None]
    return (ramsey(d, omega, L_ARM / v, L_DRIFT / v) * wgt).sum(axis=1)


best = minimize_scalar(lambda om: -beam(0.0, om)[0], bounds=(0.5 * ALPHA / L_ARM, 4 * ALPHA / L_ARM), method="bounded")
omega_opt = best.x
print(f"alpha = {ALPHA:.1f} m/s; optimum Omega l/alpha = {omega_opt * L_ARM / ALPHA:.3f} (0.6 pi = {0.6 * np.pi:.3f}); peak = {-best.fun:.3f}")
f = np.linspace(-1500, 1500, 6001)
sig = beam(f, omega_opt)
i0 = len(f) // 2
first_min = i0 + np.argmax(np.diff(sig[i0:]) > 0)
fwhm = 2 * brentq(lambda x: np.interp(x, f, sig) - 0.5 * sig[i0], 0, f[first_min])
print(f"central fringe FWHM = {fwhm:.1f} Hz = {fwhm * L_DRIFT / ALPHA:.3f} alpha/L; first minimum {sig[first_min]:.3f} at {f[first_min]:.0f} Hz")
print(f"signal at +-1000 Hz: {sig[np.abs(f - 1000).argmin()]:.3f}")
v_p = np.sqrt(1.5) * ALPHA  # most probable speed in the beam
print(f"single speed {v_p:.0f} m/s: 1/(2T) = {v_p / (2 * L_DRIFT):.0f} Hz")
print(f"length for a 1 Hz line: {fwhm * L_DRIFT / 1.0:.0f} m")
```

Output:

```
alpha = 212.2 m/s; optimum Omega l/alpha = 1.885 (0.6 pi = 1.885); peak = 0.766
central fringe FWHM = 134.8 Hz = 0.635 alpha/L; first minimum 0.117 at 128 Hz
signal at +-1000 Hz: 0.387
single speed 260 m/s: 1/(2T) = 130 Hz
length for a 1 Hz line: 135 m
```

**(a)** $\alpha = 212$ m/s. On resonance (5.6) gives $\sin^2(\Omega\tau)$ for each atom, with $\tau = l/v$ different for each speed, so no power gives every atom a $\pi/2$ pulse. The average is largest at $\Omega l/\alpha = 1.885 = 0.600\,\pi$, slightly more than the $\pi/2$ that would suit atoms of speed $\alpha$ because the beam distribution is weighted towards faster atoms, and the peak transition probability is 0.77 instead of 1. (The optimum, $0.600\pi$, is the value Ramsey gives in *Molecular Beams* for this velocity distribution, and the width found in (b), $0.635\,\alpha/L$, is within about 2% of his quoted $0.65\,\alpha/L$.)

**(b)** The central fringe has full width 135 Hz at half its peak value, $0.635\,\alpha/L$. An atom at the most probable beam speed $\sqrt{3/2}\,\alpha = 260$ m/s alone would give $1/2T = v/2L = 130$ Hz, so the averaged width is what a typical atom gives, as it must be.

**(c)** The first minimum, which is zero for one speed, is filled in to 0.12; the first side maximum reaches only 0.47; and beyond a few hundred hertz the pattern has flattened to a featureless pedestal of 0.39, the incoherent sum of two Rabi pulses. The fringe phase $\delta T = \delta L/v$ depends on speed everywhere except at $\delta = 0$, where it vanishes for all atoms: the central fringe is the one place where all velocity classes interfere constructively. At detuning $\delta$ the spread of phases is of order $\delta L/\alpha$, and fringes disappear once this exceeds about $\pi$. The optical analogue is white-light interference in a two-beam interferometer: fringes of all wavelengths coincide only at zero path difference, so only the central fringe and a few neighbours are visible, and that is how zero path difference is found. For a clock the washing out is helpful, because the central fringe is unmistakable. The cost is the width.

**(d)** The width scales as $0.635\,\alpha/L$, so 1 Hz needs $L = 135$ m: not a laboratory instrument, and the atoms, half a second in flight, would fall more than a metre on the way. Laboratory thermal-beam standards reached a few metres and linewidths of some tens of hertz. The fountain gets its 1 Hz from atoms moving at 2 m/s instead of 200 m/s, which is what laser cooling made possible, and it uses gravity to turn them round so that one cavity serves as both interaction zones.

---

## Problem 11 ★★★ Decay near a band edge

```python
import numpy as np
from scipy.optimize import brentq

HBAR = 0.6582119569               # meV ps
D, GAMMA, B = 0.01, 0.5, 60.0     # ladder spacing, golden-rule width, band width, meV
W = np.sqrt(GAMMA * D / (2 * np.pi))             # coupling, meV
EK = (np.arange(round(B / D)) + 0.5) * D         # ladder from D/2 to B - D/2, meV
T = np.linspace(0, 60, 3001) * HBAR / GAMMA      # times up to 60 lifetimes, ps (t_H = 414 ps)


def sigma(E):
    """Self-energy outside the band, meV."""
    return GAMMA / (2 * np.pi) * np.log(abs(E) / abs(B - E))


for x in (10.0, 1.0, 0.3):
    e0 = x * GAMMA
    n = len(EK) + 1
    h = np.zeros((n, n))
    h[0, 0] = e0
    h[np.arange(1, n), np.arange(1, n)] = EK
    h[0, 1:] = h[1:, 0] = W
    en, vec = np.linalg.eigh(h)
    wts = vec[0] ** 2
    p = np.abs(np.exp(-1j * np.outer(T, en) / HBAR) @ wts) ** 2
    y = brentq(lambda y: -np.exp(y) - e0 - sigma(-np.exp(y)), -700, np.log(50))   # solve for y = ln|E_b|
    e_b = -np.exp(y)                                                     # bound state below the band, meV
    z_b = 1 / (1 - GAMMA / (2 * np.pi) * (1 / e_b + 1 / (B - e_b)))      # its weight on the level
    late = T * GAMMA / HBAR > 40
    print(f"E0 = {x:4.1f} Gamma: E_b = {e_b:.3e} meV (exact {en[0]:.3e}), Z_b = {z_b:.3e} (exact {wts[0]:.3e}), "
          f"late-time P = {p[late].mean():.4f}, Z_b^2 = {z_b**2:.4f}")
    if x == 10.0:
        fit = (T * GAMMA / HBAR > 0.5) & (T * GAMMA / HBAR < 8)
        rate = -np.polyfit(T[fit], np.log(p[fit]), 1)[0] * HBAR / GAMMA
        phase = np.unwrap(np.angle(np.exp(-1j * np.outer(T[fit], en) / HBAR) @ wts))
        shift = -HBAR * np.polyfit(T[fit], phase, 1)[0] - e0
        z = e0 + 0j
        for _ in range(200):   # pole on the second sheet
            z = e0 + GAMMA / (2 * np.pi) * (np.log(z / (B - z)) - 1j * np.pi)
        print(f"    rate = {rate:.4f} Gamma/hbar (pole: {-2 * z.imag / GAMMA:.4f}); shift = {shift:.4f} meV "
              f"(eq. 3.7: {sigma(e0):.4f}; pole: {z.real - e0:.4f})")
        print(f"    P at 20, 40, 60 lifetimes: {p[1000]:.2e}, {p[2000]:.2e}, {p[3000]:.2e}; exp(-rate*20) = {np.exp(-rate * 20):.2e}")
```

Output:

```
E0 = 10.0 Gamma: E_b = -3.095e-26 meV (exact 4.813e-03), Z_b = 3.889e-25 (exact 4.384e-05), late-time P = 0.0000, Z_b^2 = 0.0000
    rate = 1.0183 Gamma/hbar (pole: 1.0183); shift = -0.1941 meV (eq. 3.7: -0.1908; pole: -0.1941)
    P at 20, 40, 60 lifetimes: 7.77e-09, 3.06e-09, 1.50e-09; exp(-rate*20) = 1.43e-09
E0 =  1.0 Gamma: E_b = -5.570e-02 meV (exact -5.565e-02), Z_b = 4.120e-01 (exact 4.124e-01), late-time P = 0.1719, Z_b^2 = 0.1697
E0 =  0.3 Gamma: E_b = -2.780e-01 meV (exact -2.780e-01), Z_b = 7.783e-01 (exact 7.783e-01), late-time P = 0.6059, Z_b^2 = 0.6057
```

The run takes about a minute, almost all of it in the three $6001\times6001$ diagonalisations. The ladder levels sit at the midpoints $E_k = (k+\tfrac12)d$, as the problem specifies. With that choice $\sum_kW^2/(E-E_k)$ is the midpoint rule for the integral that defines $\Sigma(E)$, accurate to $O(d^2/E^2)$ outside the band, and the diagonalisation reproduces the continuum values of $E_b$ and $Z_b$ to three figures. A ladder that starts at $E_k = 0$ puts a level exactly on the edge and changes them at the level of a few per cent (for $E_0 = \Gamma$: $E_b = -0.0586$ meV and $Z_b = 0.403$ instead of $-0.0557$ meV and $0.412$), a reminder that everything in this problem is controlled by the states within a few $d$ to a few $\Gamma$ of the edge.

**(a)** Survival probability at selected times (in units of $\hbar/\Gamma$):

| $E_0/\Gamma$ | $t=1$ | 2 | 5 | 10 | 20 | 60 |
|---|---|---|---|---|---|---|
| 10 | 0.374 | 0.136 | $6.3\times10^{-3}$ | $4.2\times10^{-5}$ | $7.8\times10^{-9}$ | $1.5\times10^{-9}$ |
| 1 | 0.581 | 0.335 | 0.128 | 0.129 | 0.160 | 0.166 |
| 0.3 | 0.654 | 0.533 | 0.588 | 0.618 | 0.615 | 0.604 |
| $e^{-t}$ | 0.368 | 0.135 | $6.7\times10^{-3}$ | $4.5\times10^{-5}$ | $2.1\times10^{-9}$ | $9\times10^{-27}$ |

Ten widths from the edge the decay is exponential over four to five decades at very nearly the golden-rule rate (the survival probability stays within a few per cent of $1.03\,e^{-1.018\,\Gamma t/\hbar}$ down to $10^{-4}$), then gives way to a slowly falling tail at the $10^{-8}$ to $10^{-9}$ level. One width from the edge the decay is slower than the golden rule from the start, is not exponential, and stops: 17% of the population never leaves. At $0.3\,\Gamma$ most of it stays.

**(b)** Outside the band $\Sigma(E)$ is real, so $G_{00}$ has a pole on the real axis wherever $f(E)\equiv E-E_0-\Sigma(E) = 0$. For $E<0$, $\Sigma(E) = (\Gamma/2\pi)\ln[\lvert E\rvert/(B+\lvert E\rvert)]$ runs from 0 at $E\to-\infty$ to $-\infty$ at $E\to0^-$, so $f\to-\infty$ and $f\to+\infty$ at the two ends, and $f' = 1-\Sigma'>0$ since $\Sigma'(E) = (\Gamma/2\pi)[1/E+1/(B-E)]<0$ there. There is exactly one root $E_b<0$, however large $E_0$: the logarithmic divergence of the level shift at a sharp edge always pushes one state out of the band. Near the pole $G_{00}\approx Z_b/(E-E_b)$ with $Z_b = 1/f'(E_b) = [1-\Sigma'(E_b)]^{-1}$, and by the spectral representation (Module 02, equation 6.11) the residue is the weight $\lvert\langle0\vert b\rangle\rvert^2$ of the level in the bound eigenstate.

| $E_0/\Gamma$ | $E_b$ (meV), root | $E_b$, diagonalisation | $Z_b$, formula | $Z_b$, diagonalisation |
|---|---|---|---|---|
| 10 | $-3.1\times10^{-26}$ | (not resolved) | $3.9\times10^{-25}$ | (not resolved) |
| 1 | $-0.0557$ | $-0.0556$ | 0.412 | 0.412 |
| 0.3 | $-0.2780$ | $-0.2780$ | 0.778 | 0.778 |

For $E_0\gg\Gamma$ the root is $E_b\approx-B\,e^{-2\pi E_0/\Gamma}$ with weight $Z_b\approx2\pi\lvert E_b\rvert/\Gamma$: it exists, but its binding energy is $10^{-24}$ of the level spacing of the discretised band and it has no observable consequence. (An analogous state above the upper edge has weight of order $e^{-2\pi(B-E_0)/\Gamma}$.)

**(c)** The survival amplitude is the sum over eigenstates $\sum_n\lvert\langle0\vert n\rangle\rvert^2e^{-iE_nt/\hbar}$. The bound state contributes $Z_be^{-iE_bt/\hbar}$, of constant modulus. The states in the band form a continuum whose contributions dephase, so their sum tends to zero (as a power law, because of the edge). Hence $P_{\rm surv}\to Z_b^2$. Numerically, averaging from 40 to 60 lifetimes: 0.172 against $Z_b^2 = 0.170$ for $E_0 = \Gamma$, and 0.606 against 0.606 for $E_0 = 0.3\,\Gamma$. The residual difference in the first case is the slowly decaying interference between the bound-state term and the band contribution. The population that stays is not "the level": it is the level dressed by a cloud of band states, an exact eigenstate of the coupled system, and the atom is found excited with probability $Z_b$ in it.

**(d)** Fitted between 0.5 and 8 lifetimes, the decay rate is $1.018\,\Gamma/\hbar$ and the energy of the level is shifted by $-0.194$ meV. Equation (3.7) with $E_{\min} = 0$, $E_{\max} = 60$ meV and $E_0 = 5$ meV gives $\Delta = (0.5/2\pi)\ln(5/55) = -0.191$ meV: the many states above push the level down. Solving $z = E_0+\Sigma(z)$ on the second sheet instead of evaluating $\Sigma$ at $E_0$ gives a pole at shift $-0.194$ meV and width $1.018\,\Gamma$, reproducing both fitted values to four figures. The 2% excess over the golden rule is the $O(\Gamma/B)$-type correction of Section 3.3, here of order $\Gamma/E_0$ because the nearest structure in the continuum is the edge. The tail at $10^{-9}$ is the branch-point contribution that Section 3.3 said must be there: it is what remains when the pole term has died away, and with a discretised band it is computed correctly as long as $t\ll t_H$.

**(e)** The density of electromagnetic modes has an edge wherever propagation is forbidden over a range of frequencies: at the cut-off of a waveguide, and at the edges of the band gap of a photonic crystal (a periodic dielectric, the optical counterpart of the periodic potentials of Module 03). An atom whose transition frequency lies near such an edge does not decay exponentially. Part of its excitation remains indefinitely, in a state in which the atom is dressed by a localised, non-propagating photon cloud, the atom–photon bound state predicted by John and Wang (1990). Spontaneous emission is in this sense not a property of the atom but of the atom and the continuum together, and it can be suppressed, enhanced or made reversible by engineering the continuum. The golden rule describes only the case in which the continuum is featureless on the scale of $\Gamma$.

---

## Problem 12 ★★ Six claims to criticise

**(a) Misleading.** The delta function is the long-time limit (3.1) of a function of width $2\pi\hbar/t$, and that limit is cut off by the lifetime itself. The summed theory gives the Lorentzian (3.8): the *unperturbed* energies of the final states are spread over a width $\Gamma = \hbar/\tau$ around $E_0+\Delta$. Nothing is violated, because the initial state $\lvert0\rangle$ is not an eigenstate of the full Hamiltonian; its own energy distribution is the same Lorentzian, (3.9), and each exact eigenstate conserves its energy exactly. For radiating atoms $\Gamma/E\sim10^{-7}$ to $10^{-8}$ and the statement is an excellent approximation; it is a property of narrow resonances, not a law.

**(b) Wrong as a conclusion, right as a description of the derivation.** The first-order derivation needs $wt\ll1$. But summing the series (Section 3.3), or solving the model of Section 3.4 exactly, gives $e^{-wt}$ with the same $w$ for all $t$ in the window $\hbar/B\ll t\ll t_H$, which for decay into a true continuum extends to many lifetimes. The first-order calculation correctly gives the *rate*; the exponential follows because the rate does not depend on how much population has already left. The actual limits are structure in the continuum on the scale of $\Gamma$, discreteness of the final states, and the very short and very long times at which no decay is exponential.

**(c) Wrong.** For a linearly oscillating field the two rotating components have equal amplitude, $\tfrac12\hbar\Omega$ each. In the frame rotating with one of them the other oscillates at $2\omega$; it is neglected because it is detuned by $\omega+\omega_0$ instead of $\omega-\omega_0$, so its effect is suppressed by the ratio of energy denominators, $\Omega/(\omega+\omega_0)$ in amplitude. In the Floquet picture (Section 9.2) the approximation keeps the nearly degenerate pair of states and treats the others as far away. Their leading effect is the Bloch–Siegert shift $\Omega^2/4\omega_0$, (9.3), not a small change of the coupling. The approximation fails when $\Omega$ is not small compared with $\omega_0$, however the amplitudes compare.

**(d) Incomplete on two counts.** First, the criterion (4.6) compares the *matrix element of $\dot{\hat H}$ between the two states* with the gap *squared*; "slowly compared with $\hbar$/gap" is not a statement about either. A Hamiltonian can change rapidly in ways that do not couple the levels, and a small gap is penalised twice. Second, even (4.6) is not sufficient: a weak perturbation oscillating at the Bohr frequency satisfies it at all times and produces complete population transfer in a time $\pi/\Omega$, because the phase factor in (4.3) that was supposed to average the coupling away is cancelled by the oscillation of the coupling. The theorem requires the absence of such resonances, or, in its rigorous form, a path $\hat H(t/T)$ with an open gap traversed in a time $T\to\infty$. And when it does hold, the failure probability for a smooth sweep is exponentially small, (6.3), not a power of the slowness.

**(e) Wrong, twice.** The *overall* phase of a state vector is unobservable; a *relative* phase between two components, or between two systems of which one went round the circuit and the other did not, is what every interferometer measures, and the Berry phase has been measured that way with neutrons, photons, nuclear spins and electrons in solids. And it cannot be removed: a redefinition $\lvert n\rangle\to e^{i\chi(\mathbf R)}\lvert n\rangle$ changes $\gamma(C)$ by $-\oint\nabla\chi\cdot d\mathbf R$, which is a multiple of $2\pi$ for a single-valued $\chi$ on a closed circuit, so $e^{i\gamma(C)}$ is unchanged, as the manifestly convention-independent form (7.3) shows. What a redefinition can do is move the phase around along an *open* path, which is why the phase went unremarked for fifty years: only closed circuits have an invariant meaning.

**(f) The premise is right and the conclusion is the right one, with a qualification about what "state" means.** In an eigenstate of the atomic Hamiltonian $\langle\hat{\mathbf d}\rangle = 0$ (and is static in any case), so a classical field sourced by the mean dipole gives no radiation; semiclassical theory indeed has no spontaneous emission from an exactly excited state. The resolution is that the atomic Hamiltonian is not the whole Hamiltonian. The state "atom excited, no photons" is an eigenstate of $\hat H_{\rm atom}+\hat H_{\rm field}$ but not of the full Hamiltonian including $-\hat{\mathbf d}\cdot\hat{\mathbf E}$ with a quantised field, which couples it to the continuum "atom in the ground state, one photon". It is a discrete state embedded in a continuum, and Section 3.3 applies: it decays at the rate (8.3), acquires the width $\Gamma$ and the shift $\Delta$ (the Lamb shift). So the excited states of an atom coupled to the radiation field are resonances, not stationary states; only the ground state is truly stationary. What the claim gets wrong, if anything, is the suggestion that this is paradoxical. The mean dipole vanishing does not prevent emission, because the coupling involves the dipole *operator*, whose matrix element between $\lvert e\rangle$ and $\lvert g\rangle$ is not zero.
