# Module 17 problems: Quantum metrology and sensing

Difficulty marks are defined in the [notation page](../notation.md). Equation numbers such as (3.4) refer to the [module notes](README.md). Conventions are those of the notes: collective spin operators $J_\alpha$ are dimensionless, spectral densities are one-sided, $1\ \mu\text{Gal}=10^{-8}\ \text{m s}^{-2}$, $1\ \text{E}=10^{-9}\ \text{s}^{-2}$, and a sensitivity "per $\sqrt{\text{Hz}}$" for a gravimeter or gradiometer means the standard deviation after one second of averaging.

Constants: $\hbar=1.0546\times10^{-34}$ J s, $h=6.6261\times10^{-34}$ J s, $e=1.6022\times10^{-19}$ C, $k_B=1.3807\times10^{-23}$ J/K, $c=2.9979\times10^{8}$ m/s, $G=6.674\times10^{-11}\ \text{m}^3\text{kg}^{-1}\text{s}^{-2}$, $\mu_0=4\pi\times10^{-7}\ \text{T m A}^{-1}$, $g=9.81\ \text{m s}^{-2}$ unless stated. For $^{87}$Rb: $m=1.4432\times10^{-25}$ kg, Raman wavelength 780.24 nm, $k_{\rm eff}=1.6106\times10^{7}$ rad/m. Free-air gradient 3086 E. Electron gyromagnetic ratio $\gamma_e/2\pi=28.025$ GHz/T.

Problems 2, 5, 7, 8, 10 and 11 are set in real systems with real numbers. Problems 12 and 13 are computational and extend the module's scripts. Problem 14 asks for explanation and criticism.

---

## Problem 1 ★ The information in a fringe

An atom interferometer detects $N=2\times10^{5}$ atoms per shot. Each atom is found in the upper output port with probability $p_1=\tfrac12(1+V\cos\phi)$, with visibility $V=0.4$; $\phi$ is the interferometer phase (rad).

(a) Starting from the definition (1.1), with the two outcomes of a single atom, derive the Fisher information (1.3) for $N$ independent atoms.

(b) Give the Cramér–Rao bound on the standard deviation $\delta\phi$ of a single-shot phase estimate, in mrad, at mid-fringe ($\phi=\pi/2$) and at $\phi=0.2$ rad. Repeat for $V=1$.

(c) Take the limit $\phi\to0$ of (1.3) for $V<1$ and for $V=1$. The two limits differ. Explain in two or three sentences what happens physically at the bottom of a fringe in each case.

(d) In a rubidium gravimeter with $T=60$ ms, $1\ \mu$Gal corresponds to 0.580 mrad. How many shots at mid-fringe are needed for a statistical uncertainty of $1\ \mu$Gal, and how long does that take at 1.85 shots per second, if projection noise were the only noise?

*Answer form:* a derivation; four numbers in mrad; a short explanation; a number of shots and a time in seconds.

## Problem 2 ★ A cavity, a water table, and the choice of instrument

A karst survey looks for a spherical air-filled cavity of radius $R=3.0$ m whose centre is $z=8.0$ m below the surface, in limestone of density $\rho=2500\ \text{kg m}^{-3}$.

(a) Compute the peak gravity anomaly at the surface in $\mu$Gal, the horizontal distance from the peak at which the anomaly has fallen to half, and the peak anomaly of the vertical gradient $\partial(\delta g)/\partial z$ in E. Use the fact that a sphere attracts as a point mass at its centre.

(b) By how much must the height of a gravimeter be known for the free-air effect to stay below $1\ \mu$Gal?

(c) In the same area the water table rises by 1.0 m in rock of porosity 0.25. Treat the added water as an infinite slab and give the gravity change in $\mu$Gal. How long must an absolute atom gravimeter with a sensitivity of $50\ \mu\text{Gal}/\sqrt{\text{Hz}}$ average to resolve this change with a signal-to-noise ratio of 5?

(d) Using the table of Section 6.2, say which instrument you would use to map the cavity along a 100 m profile, and which to follow the water table over two years, with one or two sentences of justification each.

*Answer form:* three numbers for (a), a height in mm, a gravity change and a time, and two reasoned choices.

## Problem 3 ★★ Three probes for the same interferometer

Consider $N$ two-level atoms (or $N$ photons in two modes) and the collective spin operators (2.1). A Ramsey phase is imprinted by $e^{-i\phi J_z}$.

(a) Use (1.5) to compute the quantum Fisher information $F_Q$ for (i) the coherent spin state along $x$ and (ii) the GHZ state (2.6).

(b) Prove the single-particle statement used in Section 2.3: for any state of one two-level atom, $\operatorname{Var}(\sigma_z/2)\le\tfrac14$. State where the proof of (2.5) uses convexity.

(c) The *twin-Fock* state has exactly $N/2$ particles in each mode: it is the eigenstate $\lvert j=N/2,\ m=0\rangle$ of $J^2$ and $J_z$ ($N$ even). A full Mach–Zehnder interferometer (beam splitter, phase, beam splitter) acts on its input as the rotation $e^{-i\phi J_y}$. Compute $F_Q$ for the twin-Fock input, as a function of $N$.

(d) For $N=100$ give the bound on $\delta\phi$ from one shot for the three states.

(e) What is $\langle\mathbf J\rangle$ in the twin-Fock state? Explain why the mean population difference at the output carries no information about $\phi$, and say what must be measured instead.

*Answer form:* formulas in $N$; three numbers; a short explanation.

## Problem 4 ★★ Entanglement against dephasing in a clock

A strontium clock ($\nu_0=429.228$ THz) interrogates $N=10^{4}$ atoms whose coherence decays by independent dephasing at the rate $\gamma=0.10\ \text{s}^{-1}$ ($T_2=10$ s). Ignore dead time ($T_c=T$) and take the total measurement time $\tau\gg T$.

(a) From (3.2), derive the optimal Ramsey time for uncorrelated atoms and the resulting fractional frequency instability in the form $\sigma_y(\tau)=A/\sqrt{\tau/\text{s}}$. Give $A$.

(b) For a GHZ state of all $N$ atoms, give the optimal Ramsey time from (3.3) and the resulting $A$. Comment on the practicality of the Ramsey time.

(c) For a spin-squeezed state with $\xi^2=0.1$ (10 dB), minimise (3.4) over $T$ numerically. Give the optimal $T$, the value of $A$, and the gain over (a) in standard deviation.

(d) Now suppose the laser limits the Ramsey time to $T=0.5$ s. Give $A$ for uncorrelated atoms and for the 10 dB squeezed state, and the gain. Explain the difference from (c) using Section 3.3.

*Answer form:* times in seconds, values of $A$, two gain factors, a few sentences.

## Problem 5 ★★ A ten-metre atomic fountain

Several laboratories have built atomic fountains about 10 m tall for long-baseline atom interferometry. Take $^{87}$Rb atoms launched vertically, a pulse separation $T=1.15$ s with the middle pulse at the apex of the trajectory, $N=10^{6}$ detected atoms and contrast $C=1$.

(a) Compute the interferometer phase $k_{\rm eff}gT^2$ in rad, and the phase produced by a change of $1\ \mu$Gal.

(b) Find the height the atoms rise between the first pulse and the apex, their speed at the first pulse, and the maximum separation of the two arms.

(c) Compute the projection-noise-limited single-shot uncertainty in $g$, in $\text{m s}^{-2}$, in units of $g$, and in $\mu$Gal.

(d) What white mirror-acceleration noise $\sqrt{S_a}$ would produce the same single-shot uncertainty, by (5.8)? Compare with $10^{-7}\ \text{m s}^{-2}/\sqrt{\text{Hz}}$ for a quiet site and say what this implies for the way such an instrument is used.

(e) In a gravity gradient $\Gamma_{zz}$ the atoms' phase depends on where they start. Argue from (5.4) that a shift $\delta z_0$ of the whole trajectory changes the phase by $k_{\rm eff}\Gamma_{zz}\,\delta z_0\,T^2$, and find the shot-to-shot jitter of the initial height at which this equals the projection noise.

*Answer form:* numbers with units for each part and one or two sentences for (d).

## Problem 6 ★★ The gravimeter as a filter

(a) The interferometer phase due to a displacement $x(t)$ of the reference mirror is $\delta\Phi=k_{\rm eff}[x(0)-2x(T)+x(2T)]$. With $\ddot x=a(t)$, derive the weight function $w(t)$ of (5.6).

(b) Compute the Fourier transform of $w(t)$ and obtain (5.7). Show that $\lvert H\rvert\to T^2$ for $\omega T\ll1$ and locate the zeros.

(c) Derive the white-noise result (5.8), stating the convention for the spectral density.

(d) For a rubidium gravimeter with $T=60$ ms: (i) the secondary microseism moves the ground vertically by $1.0\ \mu$m in amplitude at 0.20 Hz. Give the acceleration amplitude in $\mu$Gal and the amplitude of the phase it produces. (ii) A pump vibrates the mirror with an acceleration amplitude of $10^{-5}\ \text{m s}^{-2}$ at 25 Hz. Give the phase amplitude and the equivalent error in $g$. (iii) At what vibration frequencies is the instrument blind?

(e) Could the microseism be removed by choosing $T$ so that the gravimeter's corner frequency falls below 0.2 Hz? Give the required $T$ and drop height.

*Answer form:* derivations for (a) to (c); numbers for (d) and (e).

## Problem 7 ★★ The tunnel survey

Stray et al. (2022) used a rubidium gradiometer with baseline $L=1.0$ m and $T=85$ ms. They report a noise of 466 E/$\sqrt{\text{Hz}}$, an estimated projection-noise limit of 44 E/$\sqrt{\text{Hz}}$, a statistical uncertainty of 20 E per station, and a modelled peak signal of 150 E above a tunnel of $2\ \text{m}\times2\ \text{m}$ internal cross-section whose centre they place $1.89$ m below ground.

(a) Use (5.9) to find the differential phase per Eötvös and the phase of the 150 E peak.

(b) Take a cycle time of 1.5 s (the paper gives a measurement rate of about 0.7 Hz). What single-shot differential phase noise corresponds to 44 E/$\sqrt{\text{Hz}}$, and how many atoms per cloud at contrast $C=1$ would give it? The differential phase of two independent clouds has variance $2/(C^2N)$.

(c) How long does a station take to reach 20 E at the reported noise, and how long would it take at the projection-noise limit?

(d) Model the tunnel as a horizontal line mass of $\lambda=-7600$ kg/m (air replacing soil of density $1900\ \text{kg m}^{-3}$ over 4 m$^2$) and take the lower cloud 0.5 m above the ground. Show that the gradiometer signal directly above the line is $2G\lambda/[z(z+L)]$, with $z$ the depth of the line below the lower cloud, and evaluate it for the reported depth. How deep could the centre of the same tunnel be for the peak signal to remain three times the 20 E uncertainty?

(e) The mirror of this instrument, standing on a road, vibrates enough to shift each cloud's phase by tens of radians from shot to shot. Explain in a few sentences why the gradient can still be measured.

*Answer form:* numbers with units and a short explanation.

## Problem 8 ★★ Squeezed light, loss and the standard quantum limit

(a) A loss is modelled as a beam splitter of power transmission $\eta$ whose unused port is in vacuum. Writing the output quadrature as $X_{\rm out}=\sqrt\eta\,X_{\rm in}+\sqrt{1-\eta}\,X_{\rm vac}$, derive (3.6).

(b) Suppose the squeezed-light source of a gravitational-wave detector generates 17 dB of squeezing (an assumed value). The squeezing observed in the detector output near 1 kHz is 5.8 dB at one site and 4.0 dB at the other (Ganapathy et al. 2023). What total efficiency $\eta$ does each imply?

(c) Compute the standard-quantum-limit strain $h_{\rm SQL}$ of (4.7) at 70 Hz for mirrors of 40 kg and arms of 3995 m.

(d) For a simple reflection from a free mirror, (4.8) gives $\Omega_{\rm SQL}^2=8kP/(mc)$. What power of 1064 nm light would be needed to place $\Omega_{\rm SQL}/2\pi$ at 40 Hz for a 40 kg mirror, and for a 1 g mirror? Comment.

(e) With frequency-dependent squeezing the quantum noise is $S_x/S_x^{\rm SQL}=\tfrac12(1/\mathcal K+\mathcal K)\,V$, where $\mathcal K=(\Omega_{\rm SQL}/\Omega)^2$ as in (4.8), $\Omega$ is the signal angular frequency, and $V$ is the surviving squeezed variance in vacuum units. For $V=0.5$ (3 dB) and $\Omega_{\rm SQL}/2\pi=40$ Hz, find the band of frequencies in which the noise is below the SQL, and compare it with the band reported by Jia et al. (2024).

*Answer form:* a derivation; two efficiencies; a strain per $\sqrt{\text{Hz}}$; two powers; a frequency band in Hz.

## Problem 9 ★ Josephson and SQUID numbers

(a) Evaluate the Josephson frequency-to-voltage ratio $2e/h$ in MHz per $\mu$V and the flux quantum $\Phi_s=h/2e$ in Wb.

(b) The coupling energy of a junction of critical current $I_0$ is $E_J=\hbar I_0/2e$. Evaluate $E_J/k_BT$ for $I_0=10\ \mu$A at 4.2 K and at 77 K, and say why it matters.

(c) A rock sample with a magnetic moment $m=10^{-12}\ \text{A m}^2$, pointing along the axis, sits at the centre of a circular superconducting pickup loop of radius $a=2.0$ cm. The flux it puts through the loop is $\Phi=\mu_0m/2a$. Derive this formula from the field at the centre of a current loop and the reciprocity of mutual inductance, and evaluate it in units of $\Phi_s$.

(d) If 1% of that flux reaches a SQUID whose noise is $10^{-6}\,\Phi_s/\sqrt{\text{Hz}}$, what is the signal-to-noise ratio in a 1 Hz bandwidth? What does the answer say about the origin of the practical noise level of about $10^{-12}\ \text{A m}^2$ quoted for rock magnetometers?

(e) A SQUID magnetometer with a field noise of 2 fT/$\sqrt{\text{Hz}}$ is operated unshielded in the Earth's field of 50 $\mu$T. Express the ratio of the two as a dynamic range, and name the two properties of Section 7.2 that make such operation difficult.

*Answer form:* numbers and one or two sentences per part.

## Problem 10 ★★ Reading an ODMR spectrum

Use the NV ground-state Hamiltonian (7.4) with $D=2870$ MHz. Write $b=(\gamma_e/2\pi)B$ for the field in frequency units.

(a) A field $B=50\ \mu$T lies along the NV axis. Give the two resonance frequencies ($m_s=0\to\pm1$).

(b) The same field is perpendicular to the axis, along $x$. Diagonalise (7.4) exactly, expand for $b\ll D$, and give the two resonance frequencies. Conclude what a single NV orientation measures when $b\ll D$.

(c) A diamond contains NV centres along all four $\langle111\rangle$ directions. For a field of 50 $\mu$T along the crystal's $[001]$ direction, how many distinct resonances appear and at what frequencies? How many for a field in a general direction, and why does this give the full vector?

(d) For continuous-wave ODMR with a Lorentzian line of full width $\Delta\nu$, contrast $C_o$ and detected photon rate $R$, the shot-noise-limited sensitivity is $\eta_B=\dfrac{4}{3\sqrt3}\,\dfrac{\Delta\nu}{(\gamma_e/2\pi)\,C_o\sqrt R}$ (in $\text{T}/\sqrt{\text{Hz}}$). With $\Delta\nu=1.0$ MHz and $C_o=0.02$, what photon rate per pixel gives the $4\ \mu\text{T}/\sqrt{\text{Hz}}$ of worked example 5?

(e) $D$ falls by about 74 kHz per kelvin. If only the upper resonance is tracked, what apparent field does a 1 K temperature change produce? How is this removed?

*Answer form:* frequencies in MHz (shifts in kHz where small); a photon rate; a field in $\mu$T.

## Problem 11 ★★ Clocks, heights and uplift

(a) Chou et al. (2010) raised one of two aluminium-ion clocks ($\nu_0=1.121\times10^{15}$ Hz) by 33 cm. Compute the expected fractional shift and the shift in Hz.

(b) Bothwell et al. (2022) resolved the redshift across a millimetre-scale sample of strontium atoms. Compute the redshift per millimetre. To what height difference does a fractional frequency resolution of $7.6\times10^{-21}$ correspond?

(c) A strontium lattice clock ($\nu_0=429.228$ THz) has $N=2000$ atoms, Ramsey time $T=1.0$ s, cycle time $T_c=2.0$ s and contrast $C=1$. Compute its projection-noise-limited instability at 1 s from (8.2), and the averaging time for a comparison of two such clocks to reach $1\times10^{-18}$.

(d) Fennoscandia is rising by about 1 cm per year (glacial isostatic adjustment), and the associated gravity change is about $-2\ \mu$Gal per centimetre of uplift. Give the rate of change of the frequency of a clock on the uplifting crust relative to a distant reference, per year. If each clock campaign has an uncertainty of $1\times10^{-18}$ and each absolute-gravity campaign $2\ \mu$Gal, how many years must separate two campaigns for a $3\sigma$ detection by each method?

(e) The ratio of gravity change to height change is $-3.09\ \mu$Gal/cm if no mass is added and about $-2\ \mu$Gal/cm if mantle material flows in beneath. What is the corresponding statement for the ratio of clock frequency change to height change? What, then, does each instrument contribute to a study of uplift?

*Answer form:* numbers with units; a short comparison.

## Problem 12 ★★★ Computational: noise that is common to all atoms

Script `01_fisher_information_ramsey.py` treats dephasing that acts independently on each atom. Replace it by *collective* dephasing: all atoms see the same random frequency offset, so that after a Ramsey time $T$ the density-matrix element between basis states $x$ and $y$ is multiplied by $\exp[-\gamma T(n_x-n_y)^2]$, where $n_x$ is the number of atoms in $\lvert1\rangle$ in basis state $x$ and $\gamma$ is, as before, the single-atom dephasing rate.

(a) Show that this is the effect of a rotation $e^{-i\theta J_z}$ by a Gaussian random angle $\theta$ of zero mean and variance $2\gamma T$, and that the GHZ coherence then decays as $e^{-N^2\gamma T}$.

(b) Modify the script's `dephase` function accordingly and compute, for $N=2$ to 8, the quantum Fisher information of the product (coherent spin) state and of the GHZ state. Check the GHZ result against $N^2e^{-2N^2\gamma T}$.

(c) For the product state compare your numbers with the estimate $F_Q\approx(1/N+2\gamma T)^{-1}$ and justify the estimate.

(d) As in the script, define $R=N\tau(\delta\omega)^2/2\gamma$ with $(\delta\omega)^2=1/(\nu T^2F_Q)$ and $\nu=\tau/T$, and minimise over $T$ for both states. Tabulate $R_{\min}$ and the optimal $\gamma T$ against $N$.

(e) State the conclusion in terms of $(\delta\omega)^2\tau$: how does it scale with $N$ for each state, and which state is better? Relate the result to the remark about Monz et al. (2011) in Section 3.1 and to the first bullet of Section 3.3.

*Answer form:* a short derivation, a table, and a conclusion of a few sentences. A reference implementation is in the solutions.

## Problem 13 ★★★ Computational: a gradiometer with scrambled fringes

Script `02_atom_gravimeter_noise.py` simulates a gravimeter whose mirror vibration is small enough to stay on one fringe. Simulate instead the gradiometer of problem 7 on a noisy site. In each shot the two clouds give populations

$$
P_{\rm u}=\tfrac12\left(1-\cos\theta\right),\qquad P_{\rm l}=\tfrac12\left[1-\cos(\theta+\phi)\right],
$$

**Symbols**

- $P_{\rm u}$, $P_{\rm l}$: probabilities of detecting an atom of the upper or lower cloud in the upper state (dimensionless).
- $\theta$: phase common to both clouds (rad), including the mirror vibration; take it Gaussian with an rms of 30 rad from shot to shot.
- $\phi=\phi_b+\phi_s$: differential phase (rad): a known bias $\phi_b=\pi/2$ plus the gradient signal $\phi_s$ of (5.9).

Each cloud has $N=10^{5}$ atoms detected with binomial noise. Use $L=1$ m, $T=85$ ms, a signal of 150 E, and 360 shots per station (nine minutes at 1.5 s per shot).

(a) Show that the points $(x,y)=(1-2P_{\rm u},\,1-2P_{\rm l})$ lie on the ellipse $x^2+y^2-2xy\cos\phi=\sin^2\phi$ whatever the value of $\theta$.

(b) Show from the $2\times2$ Fisher matrix for $(\theta,\phi)$ in one shot that the Cramér–Rao bound on $\phi$ is $\operatorname{Var}\hat\phi\ge2/N$ for every $\theta$. Express the bound after 360 shots in E.

(c) Implement two estimators of $\phi$ from the 360 points: (i) the correlation estimator $\cos\hat\phi=\langle xy\rangle/\sqrt{\langle x^2\rangle\langle y^2\rangle}$; (ii) a least-squares fit of the ellipse equation of (a), minimising $\sum_i[x_i^2+y_i^2-2x_iy_i\,c-(1-c^2)]^2$ over $c=\cos\phi$. From repeated simulated stations give the mean and standard deviation of each estimate in E and compare with (b). Explain why (i) is poor.

(d) Add Gaussian detection noise of standard deviation $\sigma_d$ to each measured population and find the $\sigma_d$ at which the ellipse estimator gives the 20 E per station of the real instrument.

(e) What would a single one of the two interferometers, used as a gravimeter, have measured at this site?

*Answer form:* a derivation for (a) and (b); numbers in E for (c) and (d); one or two sentences for (e). A reference implementation is in the solutions.

## Problem 14 ★★ Explain and criticise: a press release

The following text is invented but typical. Assess each numbered claim: say what is right, what is wrong, and support the judgement with a number from the module.

> (1) "Our quantum gravimeter uses a million entangled atoms. Entangled atoms reach the Heisenberg limit, so the instrument is a thousand times more sensitive than any classical gravimeter. (2) Because the atoms are in free fall, the measurement is immune to ground vibration. (3) A quantum sensor measures gravity directly against atomic constants, so it needs no calibration and no corrections. (4) It will therefore replace superconducting gravimeters at observatories. (5) Mounted on a drone, it will map density anomalies a kilometre below the surface in seconds."

Finish with two sentences stating what an atom gravimeter does offer that no classical instrument does.

*Answer form:* a short paragraph per claim, each containing at least one number.
