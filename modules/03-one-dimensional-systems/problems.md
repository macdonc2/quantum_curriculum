# Module 03 problems: One-dimensional systems

Difficulty marks are defined in [the notation page](../notation.md). Equation numbers refer to the [module notes](README.md). Useful constants: $\hbar^2/2m_e = 0.038100\ \text{eV nm}^2 = 3.8100\ \text{eV Å}^2$; $\hbar = 6.582\times10^{-16}$ eV s; $\hbar c = 197.327$ MeV fm; $e^2/4\pi\varepsilon_0 = 1.43996$ MeV fm. Full solutions are in [solutions.md](solutions.md).

---

## Problem 1 ★ The delta-well bound state in position and momentum

The single bound state of $V(x) = g\,\delta(x)$, $g<0$, is $\psi(x) = \sqrt{\kappa_0}\,e^{-\kappa_0\lvert x\rvert}$ with $\kappa_0 = m\lvert g\rvert/\hbar^2$ (equation 3.4).

**Symbols.** $g$: strength of the delta potential (J m). $m$: particle mass. $\kappa_0$: decay constant ($\text{m}^{-1}$).

(a) Verify the normalisation and compute $\langle x^2\rangle$.

(b) Compute the momentum-space wavefunction $\tilde\psi(p)$ with the Fourier convention of the notation page, and show that the momentum distribution is the square of a Lorentzian. Compute $\langle p^2\rangle$ from it.

(c) Evaluate $\Delta x\,\Delta p$ and compare with the uncertainty bound.

(d) Compute $\langle \hat T\rangle$ and $\langle \hat V\rangle$ separately and check that they sum to $E=-mg^2/2\hbar^2$.

(e) What is the probability of finding the particle in the classically forbidden region? What is the probability of finding it further than one decay length $1/\kappa_0$ from the well?

*Answer form:* closed-form expressions in terms of $\kappa_0$, $\hbar$, $m$; two numbers for (e).

---

## Problem 2 ★ Ultracold neutrons and neutron guides (real system)

A slow neutron entering a material sees the average of many short-range nuclear potentials, the Fermi pseudopotential

$$
V_F = \frac{2\pi\hbar^2}{m_n}\,N\,b_c
$$

(it follows from the low-energy scattering theory of [Module 09](../09-scattering-theory/README.md); take it as given). A flat surface is therefore a potential step of height $V_F$.

**Symbols and data.** $m_n = 1.675\times10^{-27}$ kg: neutron mass. $N$: number density of nuclei ($\text{m}^{-3}$). $b_c$: bound coherent scattering length; for natural nickel $b_c = 10.3$ fm. Nickel has density $8.908\ \text{g cm}^{-3}$ and molar mass $58.69\ \text{g mol}^{-1}$. $g_{\rm grav} = 9.81\ \text{m s}^{-2}$.

(a) Compute $V_F$ for nickel in neV.

(b) Neutrons with speed below a critical value $v_c$ are totally reflected at any angle of incidence ("ultracold neutrons") and can be stored in a nickel-coated bottle. Find $v_c$, and the height to which a neutron of that speed can rise against gravity.

(c) A neutron with $v = 5.0$ m/s strikes the wall at normal incidence. Find the penetration depth $1/\kappa$ of its wavefunction into the nickel and the reflection time delay $\tau = 2/(v\kappa)$ of Section 4.2.

(d) A thermal neutron of wavelength $\lambda = 1.8$ Å strikes the surface at a grazing angle $\theta$ (measured from the surface). Show that it is totally reflected when $\theta < \theta_c$ with $\sin\theta_c = \lambda\sqrt{Nb_c/\pi}$, and evaluate $\theta_c$ in mrad and degrees. This is how neutron guides transport beams from a reactor to an instrument.

*Answer form:* numbers with units for (a)–(c); a derivation and a number for (d).

---

## Problem 3 ★ Apparent barrier height in an STM (real system)

In a scanning tunnelling microscope operated at low bias, the feedback loop is opened and the tip retracted by $1.00$ Å. The tunnelling current falls from $1.00$ nA to $0.12$ nA.

**Symbols.** $I$: tunnelling current. $s$: tip–sample gap. $\kappa$: decay constant of the wavefunction in the gap. $\varphi_{\rm app}$: apparent barrier height, defined by $\kappa = \sqrt{2m_e\varphi_{\rm app}}/\hbar$.

(a) Using $I\propto e^{-2\kappa s}$, find $\kappa$ and $\varphi_{\rm app}$ in eV.

(b) If each current reading has a relative uncertainty of 3.5 % (so the ratio is uncertain by about 5 %), what is the uncertainty in $\varphi_{\rm app}$?

(c) With the feedback loop closed, the current noise is 1 % rms. What rms gap noise does this correspond to, in picometres?

(d) Give one physical reason why $\varphi_{\rm app}$ measured this way can come out well below the work functions of clean tip and sample.

*Answer form:* numbers with units, and one or two sentences for (d).

---

## Problem 4 ★★ Love waves from the finite well

An elastic layer of thickness $H$, shear velocity $\beta_1$ and rigidity $\mu_1$ lies on a half-space with $\beta_2>\beta_1$ and rigidity $\mu_2$. The surface $z=0$ is stress-free. SH motion $u_y = U(z)\,e^{i(k_xx-\omega t)}$ obeys

$$
\frac{d}{dz}\!\left(\mu\frac{dU}{dz}\right) + \bigl(\rho\,\omega^2 - \mu k_x^2\bigr)U = 0,
$$

with $U$ and $\mu\,dU/dz$ continuous.

**Symbols.** $U(z)$: displacement amplitude (m). $\mu$, $\rho$: rigidity (Pa) and density, constant in each region, with $\beta=\sqrt{\mu/\rho}$. $k_x$: horizontal wavenumber. $\nu_1 = \sqrt{\omega^2/\beta_1^2-k_x^2}$: vertical wavenumber in the layer. $\nu_2=\sqrt{k_x^2-\omega^2/\beta_2^2}$: decay constant in the half-space. $c=\omega/k_x$: phase velocity.

(a) Set up the dictionary between this problem and the BenDaniel–Duke equation (1.3) for a symmetric finite well of width $a=2H$, and hence write down the Love-wave dispersion relation from equation (3.2) without further calculation. Why do only the even states appear?

(b) Define $z=\nu_1H$ and $z_0=\omega H\sqrt{1/\beta_1^2-1/\beta_2^2}$. Show that the number of Love modes at frequency $\omega$ is $1+\lfloor z_0/\pi\rfloor$, and that the fundamental mode exists at all frequencies. Which theorem of Section 2 is this? Show that the cut-off frequencies of the higher modes do not depend on $\mu_2/\mu_1$.

(c) For a continental model with $H=35$ km, $\beta_1=3.6$ km/s, $\rho_1=2800\ \text{kg m}^{-3}$, $\beta_2=4.5$ km/s, $\rho_2=3300\ \text{kg m}^{-3}$: find the cut-off frequency of the first higher mode and the number of modes at 0.2 Hz and 1 Hz.

(d) In the low-frequency limit use the shallow-well result of Section 3.2 to find how the penetration depth $1/\nu_2$ of the fundamental mode into the half-space scales with $\omega$. Evaluate it at a period of 100 s for the model in (c), and comment on what the corresponding quantum state looks like.

(e) State one respect in which the correspondence is not a correspondence between the same *questions*, even though the equations are identical.

*Answer form:* dispersion relation; a proof for (b); numbers for (c), (d); a sentence for (e).

---

## Problem 5 ★★ The quarter-wave matching layer

A particle of energy $E$ moves from a region of wavenumber $k_1$ to a region of wavenumber $k_3\ne k_1$ (uniform mass). A layer of thickness $d$ and wavenumber $k_2$ is inserted between them.

(a) Using the propagator (5.1), find the conditions on $k_2$ and $d$ for which the reflection amplitude vanishes exactly.

(b) Electrons in GaAs ($m^*=0.067\,m_e$) with kinetic energy $E=0.10$ eV approach a downward potential step of 0.20 eV. Find the reflection probability of the bare step, and the potential $V_2$ (relative to the incident side) and minimum thickness $d$ of a layer that removes the reflection.

(c) Is the matching exact for a wave packet? Explain what limits the bandwidth, in one or two sentences, and state the classical device this corresponds to.

*Answer form:* two conditions for (a); three numbers for (b); a short explanation for (c).

---

## Problem 6 ★★ Structure of transfer and scattering matrices

(a) Show that the layer propagator (5.1) has unit determinant for real or imaginary $k_j$, and explain why this is equivalent to conservation of probability current.

(b) Recover the step amplitudes (4.2) from (5.3). Then find the propagator of a delta potential $V=g\,\delta(x)$ in the basis $(\psi,\psi'/m)$ and use (5.3) to obtain $t = 1/(1+i\beta)$, $r=-i\beta/(1+i\beta)$ with $\beta = mg/\hbar^2k$.

(c) Let $M$ relate flux-normalised amplitudes, $(a_R,b_R)^{\mathsf T} = M\,(a_L,b_L)^{\mathsf T}$, where $a$ multiplies $e^{+ikx}$ and $b$ multiplies $e^{-ikx}$, for a real potential with the same asymptotic wavenumber on both sides. Use time-reversal invariance and current conservation to show that

$$
M = \begin{pmatrix}\alpha & \beta_M\\ \beta_M^* & \alpha^*\end{pmatrix}, \qquad \lvert\alpha\rvert^2-\lvert\beta_M\rvert^2=1 ,
$$

and deduce $t = t' = 1/\alpha^*$, $r=-\beta_M^*/\alpha^*$, $r' = \beta_M/\alpha^*$. Verify that $S$ of (5.5) is unitary and symmetric, and that $r'=-r^*t/t^*$.

(d) Use the bound-state condition (5.4) to recover the delta-well bound state (3.4) and the finite-well conditions (3.2).

**Symbols.** $\alpha,\beta_M$: complex entries of $M$ (dimensionless); $\beta_M$ is unrelated to the $\beta$ of part (b). Primed amplitudes are for incidence from the right.

*Answer form:* derivations.

---

## Problem 7 ★★ Resonant tunnelling through two delta barriers

Two identical delta barriers $g\,\delta(x)$ and $g\,\delta(x-d)$, $g>0$, are separated by $d$. Define the dimensionless strength $\Omega = mgd/\hbar^2$ and measure energy in units of $\varepsilon_0=\hbar^2/2md^2$, so $E/\varepsilon_0 = (kd)^2$.

(a) Using the single-barrier amplitudes of Problem 6(b) and equation (6.1), show that the resonances are at the roots of $\tan kd = -kd/\Omega$, and that they approach the infinite-well levels from below as $\Omega\to\infty$.

(b) For $\Omega=10$ find the lowest resonance energy $E_r/\varepsilon_0$, the single-barrier transmission $T_1$ there, and the width $\Gamma/\varepsilon_0$ from (6.3). You will need $d\phi/dE$ including the energy dependence of the reflection phase.

(c) Translate to a GaAs structure ($m^*=0.067\,m_e$) with $d=10$ nm: give $g$ in eV nm, $E_r$ and $\Gamma$ in meV, and the lifetime $\tau$ in ps. What thickness of a 1.1 eV barrier does this $g$ correspond to?

(d) The second resonance is much broader than the first. Explain why without calculation, then check with one number.

*Answer form:* a derivation for (a); numbers for (b), (c); explanation and one number for (d).

---

## Problem 8 ★★ The Geiger–Nuttall law for polonium (real data)

Four even–even polonium isotopes decay by alpha emission to lead ($Z_d=82$):

| Isotope | $Q$ (MeV) | $T_{1/2}$ |
|---|---|---|
| $^{212}$Po | 8.954 | 294.4 ns |
| $^{214}$Po | 7.833 | 163.5 $\mu$s |
| $^{216}$Po | 6.906 | 0.144 s |
| $^{218}$Po | 6.115 | 3.097 min |

**Symbols.** $Q$: decay energy. $T_{1/2}$: half-life. $Z_d$: daughter proton number.

(a) Fit $\log_{10}(T_{1/2}/\text{s}) = A\,Q^{-1/2}+B$ (with $Q$ in MeV) to these four points by least squares. Report $A$, $B$ and the largest residual.

(b) Compare $A$ with the leading-order prediction $2\pi\alpha Z_d\sqrt{2\mu c^2}/\ln10$ from equation (W3.2), using $\mu c^2\approx3656$ MeV. Why should you not expect exact agreement?

(c) $^{210}$Po has $Q=5.407$ MeV. Predict its half-life from your fit and compare with the measured 138.4 days.

(d) Explain the discrepancy in (c) physically. ($^{210}$Po has $N=126$.) Which factor in the Gamow rate $\nu_a e^{-2G}$ must be responsible?

*Answer form:* fit parameters, a predicted half-life, and a short explanation.

---

## Problem 9 ★★ Band edges and effective mass of the Dirac comb

For the Dirac comb, $\cos qa = F(x) \equiv \cos x + P\,\sin x/x$ with $x=ka$ and $P=mga/\hbar^2>0$ (equation 8.4). Measure energies in units of $\hbar^2/2ma^2$, so $E=x^2$.

(a) Show that the top of the lowest band is at $x=\pi$ exactly, for every $P$, and describe the wavefunction there. Show that the bottom of the second band is at the root $x_1\in(\pi,2\pi)$ of $\tan(x/2)=-x/P$, and that the bottom of the lowest band is at the root $x_0\in(0,\pi)$ of $\tan(x/2)=P/x$.

(b) For $P\ll1$ show that the first gap is $2g/a$ in ordinary units, and that this equals $2\lvert V_1\rvert$ where $V_n$ are the Fourier coefficients of the comb. Show also that the band bottom is at $E_0\approx g/a$ and interpret this.

(c) Show from (8.6) that the effective mass at a band edge is $m^*/m = \mp F'(x)/x$ (upper sign for $q_0=0$), and hence that at the top of the lowest band $m^*/m=-P/\pi^2$ exactly.

(d) For $P=3$ compute the edges of the lowest band, the first gap, and $m^*/m$ at the bottom of the first and second bands.

*Answer form:* derivations for (a)–(c); five numbers for (d).

---

## Problem 10 ★★ Three statements to criticise

Each of the following appears in textbooks or popular accounts. For each, say what is wrong or misleading, and give the correct statement in terms of the results of this module.

(a) "In tunnelling the particle borrows an energy $\Delta E\approx V_0-E$ for a time $\Delta t\approx\hbar/\Delta E$ allowed by the uncertainty principle, and so hops over the barrier."

(b) "Inside the barrier the kinetic energy is negative, so the particle's momentum is imaginary. We can never observe the particle there."

(c) "On resonance a double barrier transmits with $T=1$ even if each barrier has $T_1=10^{-6}$. So an electron sent at the structure at the resonant energy passes straight through as if the barriers were absent."

*Answer form:* a paragraph for each.

---

## Problem 11 ★★ Are alpha-decay clocks pressure-proof? (real system; estimate and explain)

U–Pb geochronology assumes that the decay constant of $^{238}$U is the same in a zircon at the surface, in the lower mantle, and over 4 Gyr. A sceptical colleague points out that the pressure at the centre of the Earth is 360 GPa. Use the Gamow model to assess the concern.

**Data.** For $^{238}$U the model of Worked example 3 gives $d\log_{10}T_{1/2}/dQ=-8.5\ \text{MeV}^{-1}$, with a barrier extending from $R\approx9$ fm to $b\approx61$ fm. The nuclear-matter bulk modulus is of order $4\ \text{MeV fm}^{-3}$. The uranium K-shell radius is $a_0/Z\approx575$ fm. The atomic electrons lower the electrostatic potential at the nucleus by about 20 kV in total, almost all of it from the inner shells; assume that compressing a solid to core pressures changes this by at most about 10 V, through the valence electrons, whose density varies on a length scale of about 0.5 Å.

**Symbols.** $Q$: decay energy. $R$, $b$: inner and outer turning points. $a_0=0.529$ Å: Bohr radius.

(a) Convert 360 GPa to $\text{MeV fm}^{-3}$ and estimate the fractional change in the nuclear radius. Is the nucleus compressed?

(b) *Upper bound.* Suppose the whole 10 V change acted as a change in the decay energy $Q$ of the doubly charged alpha particle. What fractional change in the decay constant would result?

(c) *Why the bound is generous.* Explain why an electrostatic potential that is uniform over the region $r<b$ shifts $V(r)$ and the alpha particle's energy together and so cannot change the tunnelling exponent. Only the variation of the electronic potential across the barrier matters. Estimate by what factor this reduces the effect of the valence electrons, and explain why the K-shell radius is the relevant comparison for the inner electrons.

(d) What systematic error would the upper bound of (b) cause in a 3 Gyr U–Pb age? Compare with the roughly 0.1 % uncertainty of the measured decay constant.

(e) Electron-capture decay (for example $^7$Be) *is* measurably sensitive to pressure and chemistry. Why is that process different?

*Answer form:* order-of-magnitude numbers with reasoning.

---

## Problem 12 ★★★ Bound states as poles, with a mass discontinuity (computational; real system)

Extend `code/01_transfer_matrix_tunnelling.py`.

(a) Write a function that evaluates the left side of the bound-state condition (5.4) for an arbitrary stack between two semi-infinite barriers, and a root finder that returns all bound states below the lower barrier. Validate it on the 8 nm GaAs well of Worked example 2 with uniform mass $0.067\,m_e$ ($V_0=0.23$ eV): you should recover 44.30 and 162.94 meV.

(b) In Al$_x$Ga$_{1-x}$As the conduction-band mass is approximately $(0.067+0.083x)\,m_e$. Recompute the levels for $x=0.3$ barriers with the BenDaniel–Duke conditions built into (5.1). Derive the modified version of (3.2) and check your numbers against it. By how much does the $e_1\to e_2$ absorption wavelength move?

(c) Two 8 nm wells are separated by a 2 nm barrier (same materials). Find the four bound levels and the tunnelling period of an electron placed in one well, with and without the mass discontinuity.

(d) Explain the sign of the shift in (b) in physical terms.

*Answer form:* code, a table of levels in meV, wavelengths in $\mu$m, a period in ps, and a sentence for (d).

---

## Problem 13 ★★★ Disorder, localisation and stratigraphic filtering (computational)

Extend `code/03_kronig_penney_bands.py`. Take the superlattice of that script ($w=5$ nm wells, $b=2$ nm barriers, $V_0=0.23$ eV, $m^*=0.067\,m_e$) with GaAs leads, and randomise it: multiply every layer thickness independently by $1+\sigma u$ with $u$ uniform on $[-1,1]$.

**Symbols.** $\sigma$: relative disorder strength. $N$: number of periods. $a=w+b$: mean period. $\xi$: localisation length, defined by $\langle\ln T_N\rangle\approx-2Na/\xi$ for large $N$, the average being over realisations.

(a) At $E=85$ meV, inside the lowest miniband of the perfect lattice, compute $\langle\ln T_N\rangle$ over 200 realisations for $N=25,50,100,200$ and $\sigma=0,\ 0.05,\ 0.1,\ 0.2$. Show that for $\sigma>0$ it decreases linearly with $N$ and extract $\xi/a$.

(b) How does $\xi$ scale with $\sigma$? Give an argument for the scaling you find.

(c) Repeat for $\sigma=0.1$ at $E=60$, 110 and 300 meV and explain the trend.

(d) Why is $\langle\ln T\rangle$, and not $\ln\langle T\rangle$, the right quantity to average? Look at the distribution of $T$ over realisations at $N=200$, $\sigma=0.1$.

(e) Describe the seismological counterpart of this calculation and what $\xi$ corresponds to there.

*Answer form:* code, a table of $\xi/a$, and short explanations.
