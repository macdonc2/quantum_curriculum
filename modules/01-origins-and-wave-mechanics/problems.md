# Module 01 problems: Origins and the Schrödinger equation

Difficulty marks are defined in [notation](../notation.md). Equation numbers refer to the [module notes](README.md). Constants: $h = 6.626\times10^{-34}$ J s, $\hbar = 1.0546\times10^{-34}$ J s, $c = 2.998\times10^{8}$ m/s, $k_B = 1.381\times10^{-23}$ J/K, $e = 1.602\times10^{-19}$ C, $m_e = 9.109\times10^{-31}$ kg ($m_ec^2 = 511.0$ keV), $m_n = 1.675\times10^{-27}$ kg, $1\ \text{Da} = 1.6605\times10^{-27}$ kg, $hc = 1239.84$ eV nm.

Full solutions are in [solutions.md](solutions.md).

---

## Problem 1 ★ Planck's constant from a sodium photocell

A clean sodium surface is illuminated in turn with five lines of a mercury lamp. The stopping potentials are:

| Wavelength $\lambda$ (nm) | 253.7 | 312.6 | 365.0 | 404.7 | 435.8 |
|---|---|---|---|---|---|
| $V_{\text{stop}}$ (V) | 2.53 | 1.61 | 1.04 | 0.70 | 0.49 |

(a) Fit a straight line to $V_{\text{stop}}$ against frequency $\nu = c/\lambda$ and obtain $h/e$ (in V/Hz), $h$ (in J s) and the work function $\phi$ (in eV). Compare $h$ with the SI value.

(b) What is the threshold wavelength? What photocurrent do you expect from the bright green mercury line at 546.1 nm?

(c) The lamp delivers $1\ \text{W m}^{-2}$ at 404.7 nm. Estimate classically how long an atom of cross-section $\pi(0.1\ \text{nm})^2$ would need to absorb the energy $\phi$. What is observed?

*Answer form:* $h/e$, $h$ and $\phi$ to three significant figures; a wavelength in nm; a time in seconds.

## Problem 2 ★ Thermal emission of the Earth and the Rayleigh–Jeans limit

(a) Starting from (1.4), show that $B_\nu$ peaks where $x = h\nu/k_BT$ satisfies $3(1-e^{-x}) = x$, and that $B_\lambda = B_\nu\lvert d\nu/d\lambda\rvert$ peaks where $x = hc/\lambda k_BT$ satisfies $5(1-e^{-x}) = x$. Solve both numerically.

(b) For the Earth's mean surface temperature, $T = 288$ K, find $\lambda_{\max}$ and the radiant exitance $M$ of a black surface.

(c) Satellite radiometers that map soil moisture and sea-surface salinity (SMOS, SMAP) observe at $\nu = 1.413$ GHz. Evaluate $x = h\nu/k_BT$ at 288 K. Define the Rayleigh–Jeans brightness temperature $T_B\equiv c^2B_\nu/2\nu^2k_B$. Show that for a blackbody $T - T_B\simeq h\nu/2k_B$ when $x\ll1$, independent of $T$, and evaluate it at 1.413 GHz and at 183 GHz (a water-vapour sounding channel).

*Answer form:* the two roots to four figures; $\lambda_{\max}$ in µm; $M$ in $\text{W m}^{-2}$; temperature offsets in K.

## Problem 3 ★★ Compton scattering and the gamma-gamma density log

A density logging tool carries a $^{137}\text{Cs}$ source emitting photons of energy $E = 661.7$ keV.

(a) Rewrite (1.8) as a relation between photon energies: show that $E' = E/[1+\epsilon(1-\cos\theta)]$ with $\epsilon = E/m_ec^2$, where $E'$ is the scattered photon energy and $\theta$ the scattering angle.

(b) Find $E'$ for $\theta = 90°$ and $180°$, and the largest energy that a single scattering can give to an electron (the Compton edge).

(c) The Compton scattering rate per unit volume is proportional to the electron number density $n_e = N_A\rho\,Z/A$, with $\rho$ the mass density, $Z$ the number of electrons and $A$ the molar mass (g/mol) of the formula unit, and $N_A$ Avogadro's number. The tool therefore measures the "electron density index" $\rho_e\equiv2\rho Z/A$. Evaluate $2Z/A$ for quartz ($\text{SiO}_2$, $A = 60.08$), calcite ($\text{CaCO}_3$, $A = 100.09$) and water ($\text{H}_2\text{O}$, $A = 18.015$). For a quartz sandstone of 20 per cent water-filled porosity (grain density 2.648, water 1.000 $\text{g cm}^{-3}$), compare $\rho_e$ with the true bulk density and explain the origin of the difference.

*Answer form:* a derivation; energies in keV; $2Z/A$ to four figures; densities in $\text{g cm}^{-3}$ with the percentage difference.

## Problem 4 ★ When is a gas a quantum gas?

The thermal de Broglie wavelength of a particle of mass $m$ in a gas at temperature $T$ is $\lambda_{\text{th}} = h/\sqrt{2\pi mk_BT}$ (the de Broglie wavelength at a kinetic energy of $\pi k_BT$). Wave behaviour of the gas as a whole matters when $\lambda_{\text{th}}$ is comparable with the interparticle spacing, that is, when the phase-space density $n\lambda_{\text{th}}^3\gtrsim1$, with $n$ the number density.

Compute $\lambda_{\text{th}}$ and $n\lambda_{\text{th}}^3$ for

(a) nitrogen ($m = 28.01$ Da) at 300 K and 1 atm;

(b) $^{87}\text{Rb}$ atoms ($m = 86.91$ Da) at 100 nK and $n = 10^{14}\ \text{cm}^{-3}$, typical of a Bose–Einstein condensation experiment;

(c) conduction electrons in copper, $n = 8.47\times10^{28}\ \text{m}^{-3}$, at 300 K;

(d) liquid $^4\text{He}$ ($m = 4.003$ Da, density $145\ \text{kg m}^{-3}$) at 2.17 K.

State in each case whether classical statistical mechanics should be trusted.

*Answer form:* $\lambda_{\text{th}}$ in metres and the dimensionless $n\lambda_{\text{th}}^3$ for each case, with a one-line verdict.

## Problem 5 ★★ Galilean boosts and the frame dependence of the de Broglie wavelength

Let $\psi(x,t)$ solve the free Schrödinger equation (3.3) with $V=0$ in one dimension, and let $v$ be a constant velocity.

(a) Show that

$$
\psi'(x,t) = \psi(x-vt,\,t)\;\exp\left[\frac{i}{\hbar}\left(mvx - \tfrac12mv^2t\right)\right]
$$

is also a solution. It describes the same state seen from a frame moving at $-v$.

(b) Apply this to the plane wave $e^{i(kx-\omega t)}$ and find the wavenumber and frequency of $\psi'$. Verify that they satisfy (3.1).

(c) A sound wave in a medium, viewed from a moving frame, has a Doppler-shifted frequency but the same wavelength. Contrast with (b), and explain why the matter-wave result does not make $\lvert\psi\rvert^2$ frame dependent in an unphysical way.

(d) Use (a) to obtain the moving Gaussian packet (9.3) from the packet with $p_0 = 0$.

*Answer form:* derivations for (a), (b), (d); a short paragraph for (c).

## Problem 6 ★★ Probability current of travelling and evanescent waves

In one dimension, with constant complex coefficients $A, B, C, D$ and real positive $k$, $\kappa$ (both in rad/m), compute the probability current (6.4) for

(a) $\psi = A\,e^{ikx} + B\,e^{-ikx}$;

(b) $\psi = C\,e^{-\kappa x} + D\,e^{\kappa x}$.

(c) Interpret. What does (b) say about a single decaying exponential, and what is needed for probability to flow through a region where the wave is evanescent? Name the classical-wave counterpart.

(d) Show from (6.3) that for a stationary state in one dimension $j$ is independent of $x$, and check this against (a) and (b).

*Answer form:* closed-form expressions for $j$ in terms of the coefficients; a short paragraph for (c).

## Problem 7 ★★ The SOFAR channel as a harmonic potential

Near its axis the Munk canonical sound-speed profile is $c(x)\simeq c_1\left[1 + 2\varepsilon\,x^2/B^2\right]$, where $x$ is depth measured from the channel axis, $c_1 = 1500$ m/s, $\varepsilon = 0.00737$ and $B = 1300$ m.

(a) Write the profile as $c\simeq c_1[1 + x^2/2L^2]$ and find the length $L$. With $c_0 = c_1$, show that to leading order the paraxial equation (5.3) has $W(x) = k_0x^2/2L^2$, and use the dictionary of Section 5 to identify the angular frequency $\Omega$ of the equivalent quantum harmonic oscillator, $V = \tfrac12m\Omega^2x^2$.

(b) Use Ehrenfest's theorem to show that the centroid of any beam oscillates about the axis with a range period (cycle distance) $2\pi L$, independent of acoustic frequency and of beam shape. Evaluate it.

(c) A free Gaussian of rms width $\sigma_0$ released at rest in a harmonic potential has width $\hbar/2m\Omega\sigma_0$ a quarter period later (script 02, part C). Deduce the width $\sigma_m$ of the Gaussian beam that propagates along the channel without changing width. Evaluate $\sigma_m$ at 50, 100 and 400 Hz.

(d) *Computational.* Modify script 02 to propagate a 100 Hz beam of width $\sigma_m$, launched 300 m off axis, through 200 km of (i) the exactly quadratic $W$, (ii) the full Munk profile $c(x) = c_1[1+\varepsilon(\eta+e^{-\eta}-1)]$, $\eta = 2x/B$. Report the cycle distance and the range of beam widths in each case and explain the differences.

*Answer form:* $L$ in m; cycle distance in km; $\sigma_m$ in m; for (d) a small table of cycle distance and width range.

## Problem 8 ★★ Diffraction of $\text{C}_{60}$

In the first fullerene diffraction experiment (Arndt et al. 1999) $\text{C}_{60}$ molecules ($m = 720.6$ Da) with most probable speed 220 m/s passed through a grating of period $d = 100$ nm with slits about 50 nm wide, and were detected 1.25 m downstream.

(a) Find the de Broglie wavelength, the angle between adjacent diffraction orders and their separation at the detector. Compare the wavelength with the diameter of the molecule, about 0.7 nm.

(b) Suppose the beam is collimated by a slit of width $s = 10$ µm placed 1.04 m before the grating. The transverse coherence width at the grating is approximately $\lambda D/s$, with $D$ the slit-to-grating distance (the van Cittert–Zernike estimate). How many grating slits are illuminated coherently? Is the detector in the far field of that coherent patch?

(c) The beam is thermal, with a spread of speeds of about 60 per cent (full width at half maximum). Explain quantitatively why only the zeroth and first orders are distinct.

*Answer form:* wavelength in pm, angle in µrad, separation in µm; a number of slits; a quantitative argument for (c).

## Problem 9 ★★ Spreading of an arbitrary free packet

Let $\psi(x,t)$ be any normalisable free-particle state in one dimension.

(a) Show that in the momentum representation the position operator is $\hat x = i\hbar\,\partial/\partial p$.

(b) Using (7.2), show that $\langle x\rangle_t = \langle x\rangle_0 + \langle p\rangle t/m$ and

$$
\sigma_x^2(t) = \sigma_x^2(0) + \frac{2C_0}{m}\,t + \frac{\sigma_p^2}{m^2}\,t^2,
\qquad C_0 = \tfrac12\langle\hat x\hat p+\hat p\hat x\rangle_0 - \langle x\rangle_0\langle p\rangle_0 ,
$$

where $C_0$ (units J s) is the position–momentum covariance at $t=0$ and $\sigma_p$ is the (constant) momentum width.

(c) For the Gaussian (9.1) show that $C_0 = 0$, recover (9.4), and show that at later times $C(t) = \sigma_p^2t/m$ and $\sigma_x^2\sigma_p^2 - C^2 = \hbar^2/4$ for all $t$.

(d) Under what condition does a free packet initially contract? Find the time of minimum width and the minimum width.

*Answer form:* derivations; for (d) expressions for the time and value of the minimum width.

## Problem 10 ★★ Gravity and rotation in a neutron interferometer

A later version of the COW experiment (Staudenmann et al. 1980) used neutrons of wavelength $\lambda = 0.1419$ nm and enclosed area $A_0 = 10.152\ \text{cm}^2$.

(a) Compute the neutron speed and $q$ of (W4.2), taking the local gravitational acceleration as $g = 9.80\ \text{m s}^{-2}$. Through what tilt angle $\phi$ must the interferometer be rotated from horizontal to shift the pattern by one fringe?

(b) A second data set used $\lambda = 0.1060$ nm and $A_0 = 7.332\ \text{cm}^2$. Compute $q$.

(c) The Earth's rotation contributes a Sagnac phase $\Delta\Phi_S = 2m_n\boldsymbol{\Omega}\cdot\mathbf{A}_0/\hbar$, where $\boldsymbol\Omega$ is the Earth's angular velocity ($7.292\times10^{-5}$ rad/s, along the rotation axis) and $\mathbf{A}_0$ is the area vector normal to the interferometer plane. Evaluate it for the geometry of (a) at latitude 38.95° N (Columbia, Missouri) when the normal is (i) horizontal, pointing north, (ii) vertical. Compare with $q$.

(d) Both phases can be written as (mass)/$\hbar$ times a purely kinematic factor. Do so, and comment on what a comparison of the two tests.

*Answer form:* speed in m/s; phases in rad; an angle in degrees; a short comment for (d).

## Problem 11 ★★★ Computational: a double slit in time

Extend `02_split_step_wave_packets.py`. Prepare a free electron in the superposition

$$
\psi(x,0) = \mathcal{N}\left[g(x-\tfrac{d}{2}) + g(x+\tfrac{d}{2})\right], \qquad g(x) = (2\pi\sigma_0^2)^{-1/4}e^{-x^2/4\sigma_0^2},
$$

with $\sigma_0 = 2$ nm, separation $d = 40$ nm and $\mathcal N$ the normalisation constant.

(a) Predict, from (8.4), the fringe period of $\lvert\psi(x,t)\rvert^2$ at late times, and the time at which the two packets begin to overlap appreciably.

(b) Using (9.3) for each packet, derive the exact density at all times and the exact fringe period.

(c) Propagate numerically to $t = 0.2$, 0.5 and 2 ps. Compare with (b), and report the fringe period at 0.5 and 2 ps.

(d) What is the momentum distribution of this state, and how does it change with time? Relate your answer to the observation that the fringes "appear" only after the packets overlap.

*Answer form:* formulas for (a) and (b); a table of numerical against analytic results for (c); a paragraph for (d).

## Problem 12 ★★★ Computational: losing the fringes

Extend `03_double_slit_buildup.py`.

(a) Suppose each electron acquires a random relative phase $\varphi$ between the two slits, drawn independently for each shot from a normal distribution of zero mean and standard deviation $s$ (rad). Show that the ensemble pattern is $E(x)\left[1 + \mathcal{V}\cos(2\pi x/\Lambda)\right]$ with $E(x)$ the single-slit envelope, $\Lambda = \lambda L/d$ the fringe period and visibility $\mathcal V = e^{-s^2/2}$.

(b) Show that for this pattern $\mathcal V = 2\langle\cos(2\pi x/\Lambda)\rangle$, the mean being over detection positions, provided the slit separation exceeds the slit width. This gives an estimator of visibility that needs no histogram.

(c) Simulate $2\times10^5$ detections for $s = 0, 0.5, 1, 1.5, 2, 3$ and compare the estimated visibility with $e^{-s^2/2}$.

(d) Now suppose instead that a which-path detector registers the slit with probability $\eta$ on each shot and otherwise leaves the electron undisturbed. Predict and simulate the visibility. Can an experimenter who sees only the detection screen distinguish (c) from (d)?

*Answer form:* derivations for (a) and (b); a table of estimated against predicted visibility; a paragraph for the final question.

## Problem 13 ★★ Explain or criticise

Each statement below is wrong or seriously incomplete. In a short paragraph each, say what is wrong and what the correct statement is, citing the experiment or equation that settles it.

(a) "The photoelectric effect proves that light consists of particles."

(b) "In the double-slit experiment each electron goes through one slit or the other. We just do not know which, so we have to average over the two possibilities."

(c) "A wave packet spreads, so a free electron gets physically bigger as time goes on."

(d) "The phase velocity of a matter wave is half the particle velocity, so the wave lags behind the particle."

(e) "The Schrödinger equation is the diffusion equation with an imaginary diffusion coefficient, so quantum spreading is a kind of diffusion."

(f) "Ehrenfest's theorem shows that expectation values obey Newton's laws, so the classical limit is automatic."

*Answer form:* one short paragraph per statement, each naming the equation or experiment that decides the matter.

## Problem 14 ★ Relativistic corrections as wide-angle error

(a) Show that the fractional error made by the Schrödinger kinetic energy $p^2/2m$, relative to the exact relativistic kinetic energy $E_k$ of a particle of momentum $p$ and mass $m$, is $E_k/2mc^2$: first to leading order from the expansion below (5.5), then exactly. Evaluate it for electrons of 54 eV, 600 eV, 100 keV and 300 keV.

(b) Show that the fractional error of the paraxial approximation to $k_0-k_z$ in (5.5), for a plane wave travelling at angle $\theta$ to the axis, is $\tfrac14\sin^2\theta$ to leading order. At what electron kinetic energy is the Schrödinger equation as inaccurate as the "15-degree" equation is at 15°?

(c) For a 100 Hz wave in water ($c_0 = 1500$ m/s) travelling at 15° to the axis, compute the phase error of (5.3) accumulated over 10 km. Is a 1.7 per cent error in the dispersion relation harmless?

*Answer form:* derivations; fractional errors as pure numbers; an energy in keV; a phase in rad.
