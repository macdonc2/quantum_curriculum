# Module 09: Problems

Thirteen problems. Difficulty marks are explained in [the notation page](../notation.md). Equation numbers refer to the [module text](README.md). Useful constants: $\hbar c=197.327$ MeV fm, $e^2/4\pi\varepsilon_0=1.440$ MeV fm, $\alpha=1/137.036$, $m_nc^2=939.565$ MeV, $m_pc^2=938.272$ MeV, atomic mass unit $u=1.66054\times10^{-27}$ kg, Bohr radius $a_0=0.529177$ Å, $k_B=1.380649\times10^{-23}$ J/K, $h=6.62607\times10^{-34}$ J s.

Problems 1, 4, 6, 7, 8 and 13 are set in real systems with real numbers. Problems 10 and 11 are computational. Problem 3 asks for criticism, not calculation.

---

## Problem 1 ★ Cross sections, attenuation and count rates

Parts (a) and (c) use thermal neutrons (energy 25.3 meV); part (b) uses slightly faster ones. A cross section $\sigma$ and a number density $n$ of independent scatterers or absorbers give an attenuation $e^{-n\sigma x}$ over a path $x$.

(a) Natural cadmium has an absorption cross section of 2520 b for thermal neutrons, density $8.65\ \text{g cm}^{-3}$ and molar mass 112.41 g/mol. Find the mean free path, and the transmission of sheets 0.5 mm and 1.0 mm thick.

(b) For neutrons of a few eV (above thermal energies, where chemical binding can be ignored) the scattering cross sections per nucleus are 20.4 b for hydrogen and 3.76 b for oxygen. Find the mean free path in water (density $997\ \text{kg m}^{-3}$, molar mass 18.015 g/mol) and the fraction of collisions that are with hydrogen.

(c) Vanadium scatters thermal neutrons almost entirely incoherently and isotropically, with $\sigma=5.08$ b per atom (molar mass 50.94 g/mol), and is used to calibrate detectors. A 1.00 g vanadium sample, thin enough that attenuation can be ignored, sits in a beam of flux $1.0\times10^{8}\ \text{cm}^{-2}\,\text{s}^{-1}$. A detector of area $10\ \text{cm}^2$ and unit efficiency is 1.00 m away. Find the count rate.

*Answers:* lengths in µm or mm, transmissions as numbers, the rate in counts per second.

---

## Problem 2 ★ Born scattering from a Gaussian, quantum and seismic

A Gaussian reduced potential is $U(r)=U_0\,e^{-r^2/2s^2}$, with $U_0$ in $\text{m}^{-2}$ (either sign) and $s$ a length.

(a) Compute the first Born amplitude $f_B(\theta)$ from (3.2) and the Born total cross section $\sigma_B(k)$. Give the limits $ks\ll1$ and $ks\gg1$, and the ratio of backward to forward differential cross section.

(b) State the two validity conditions (3.6) for this potential. For the high-energy one, compute the eikonal phase at zero impact parameter exactly.

(c) Now let the Gaussian be a velocity anomaly in an acoustic medium: $U=k^2\epsilon\,e^{-r^2/2s^2}$ with $\epsilon=1-c_0^2/c^2$ at the centre (so $\epsilon\approx2\,\delta c/c$ for a small fractional velocity perturbation $\delta c/c$). How does $\sigma_B$ scale with frequency in the two limits? Evaluate $\sigma_B$, the backward-to-forward ratio and the central eikonal phase for $\epsilon=0.02$, $s=5$ km and wavelengths of 20 km, 8 km and 1.6 km. At which of these is the Born approximation safe?

*Answers:* closed-form expressions; for (c), numbers in $\text{km}^2$ and radians.

---

## Problem 3 ★★ Three claims to criticise

Each statement below has been made in print or in a seminar. For each, say whether it is true, false or true only with a qualification, and justify your answer with a quantitative criterion from the module. One paragraph each.

(a) "The first Born approximation reproduces the Rutherford cross section exactly. Rutherford's $\alpha$–gold experiment was therefore in the Born regime."

(b) "In quantum scattering the Born approximation becomes exact at high energy. By the wave analogy, single-scattering (Born) modelling of seismic data becomes more accurate as the frequency is raised."

(c) "A repulsive potential cannot have bound states or resonances, so its Born series converges at all energies."

---

## Problem 4 ★★ Structure factors of rock salt: KCl and NaCl

Potassium chloride has the rock-salt structure: a face-centred cubic lattice with conventional cubic cell of side $a=6.293$ Å, containing four K$^+$ at $(0,0,0)$, $(\tfrac12,\tfrac12,0)$, $(\tfrac12,0,\tfrac12)$, $(0,\tfrac12,\tfrac12)$ and four Cl$^-$ displaced from them by $(\tfrac12,0,0)$, all in units of $a$. A reflection is labelled by integers $(hkl)$, with $\mathbf G=(2\pi/a)(h,k,l)$ and plane spacing $d=a/\sqrt{h^2+k^2+l^2}$.

(a) From (4.5), show that the structure factor of the cubic cell is $S_{hkl}=4\,[f_{\rm K}+(-1)^{h}f_{\rm Cl}]$ when $h,k,l$ are all even or all odd, and zero otherwise.

(b) K$^+$ and Cl$^-$ both have 18 electrons, so their X-ray form factors are nearly equal. Which reflections are then missing? What lattice, with what cell side, would an X-ray experimenter infer? (This is what W. L. Bragg found in 1913.)

(c) For Cu K$\alpha$ X-rays, $\lambda=1.5406$ Å, find the Bragg angles $\theta_B$ of the (200) and (220) reflections, and of the (111) reflection that is missing.

(d) The neutron scattering lengths are $b_{\rm K}=3.67$ fm and $b_{\rm Cl}=9.58$ fm. Find the ratio $\lvert S_{111}/S_{200}\rvert^2$ for neutrons. Is the (111) reflection still missing?

(e) For NaCl with X-rays, take the form factors at small $q$ to be the electron numbers of Na$^+$ and Cl$^-$. Estimate $\lvert S_{111}/S_{200}\rvert^2$.

*Answers:* a derivation, a statement, angles in degrees, two ratios.

---

## Problem 5 ★★ The hard sphere just above zero energy

A hard sphere of radius $a$ scatters a particle of wavenumber $k$, with $ka\ll1$.

(a) From (5.9) find $\delta_0$ exactly and $\delta_1$ to leading order in $ka$. Use $j_1(x)\approx x/3$, $n_1(x)\approx-1/x^2$.

(b) Show that

$$
\frac{d\sigma}{d\Omega}=a^2\Bigl[1-\frac{(ka)^2}{3}+2(ka)^2\cos\theta+O\bigl((ka)^4\bigr)\Bigr],\qquad
\sigma=4\pi a^2\Bigl[1-\frac{(ka)^2}{3}+O\bigl((ka)^4\bigr)\Bigr].
$$

(c) Read off the scattering length and effective range by comparing $\delta_0$ with (6.1).

(d) Verify the optical theorem (5.7) to order $(ka)^2$ using your amplitude.

(e) Is the scattering peaked forward or backward at low energy? Explain the sign of the $\cos\theta$ term in terms of s–p interference.

*Answers:* expressions in $ka$; a one-sentence explanation for (e).

---

## Problem 6 ★★ Universal bound states: the helium dimer and a Feshbach molecule

When the scattering length $a$ of two identical atoms of mass $M$ is positive and much larger than the range of their interaction, (6.5) gives a bound state of energy $E_b=-\hbar^2/Ma^2$ (the reduced mass is $M/2$), with wavefunction $u(r)\propto e^{-r/a}$ outside the potential.

(a) The $^4$He dimer is the most weakly bound diatomic molecule known. Its binding energy, measured by diffraction of a helium molecular beam from a nanofabricated grating, is about $k_B\times1.1$ mK. Take $M=4.0026\,u$. Find $a$. Then, neglecting the small region inside the potential, find the mean separation $\langle r\rangle$ and the probability that the atoms are further apart than 14 Å, roughly the distance beyond which the interatomic potential is smaller in magnitude than the binding energy.

(b) $^{85}$Rb ($M=84.912\,u$) has a Feshbach resonance described by (8.6) with $a_{\rm bg}=-443\,a_0$, $B_0=155.04$ G and $\Delta_B=10.7$ G. At what fields is $a=+100\,a_0$ and $a=+1000\,a_0$? For the second, find the molecular binding energy as a frequency $E_b/h$ and as a temperature $E_b/k_B$, and the sensitivity $da/dB$.

(c) In (b), how stable must the magnetic field be to hold $a=1000\,a_0$ to 1 %? Comment on what limits the usefulness of the formula $E_b=-\hbar^2/Ma^2$ at $a=100\,a_0$, given that the range of the Rb–Rb van der Waals interaction is about $80\,a_0$.

*Answers:* $a$ and $\langle r\rangle$ in Å; fields in G; energies in kHz and µK.

---

## Problem 7 ★★ The Z boson as a Breit–Wigner resonance

At LEP, electrons and positrons of equal and opposite momenta annihilated at a centre-of-mass energy $E$ near the mass of the $Z$ boson, a spin-1 resonance. The measured parameters are $M_Zc^2=91.1876$ GeV, total width $\Gamma_Z=2.4952$ GeV, and partial widths $\Gamma_{ee}=83.91$ MeV (to $e^+e^-$), $\Gamma_{\ell\ell}=83.98$ MeV (average for each charged lepton pair) and $\Gamma_{\rm had}=1744.4$ MeV (to hadrons). The electron mass is negligible, so each beam particle has wavenumber $k=E/2\hbar c$. Use $(\hbar c)^2=0.38938\ \text{GeV}^2\,\text{mb}$.

(a) Using (7.3) with the correct statistical factor for two spin-$\tfrac12$ particles forming a spin-1 state, show that the peak cross section for $e^+e^-\to$ hadrons is $\sigma^0_{\rm had}=12\pi(\hbar c)^2\,\Gamma_{ee}\Gamma_{\rm had}/(M_Zc^2)^2\Gamma_Z^2$, and evaluate it in nanobarns. (The measured value, after correction for photon radiation from the beams, is 41.5 nb.)

(b) Find the lifetime of the $Z$ and its $Q$.

(c) The width not accounted for by hadrons and the three charged leptons is attributed to decays into neutrinos, which are not detected. The Standard Model predicts 167.2 MeV per light neutrino species. How many species are there?

(d) Recompute $\sigma^0_{\rm had}$ for two and for four neutrino species, holding the other partial widths fixed. Why is the peak height, and not only the width, a sensitive counter?

*Answers:* nb; seconds; a number of species with one decimal; two cross sections.

---

## Problem 8 ★ Sommerfeld parameters and the Gamow factor

(a) Compute the Sommerfeld parameter (9.1) for: 5.5 MeV $\alpha$ particles on gold ($Z=79$, $m_\alpha c^2=3727.4$ MeV); 100 eV electrons on protons ($m_ec^2=0.511$ MeV); 100 keV electrons (relativistic speed $v/c=0.548$) on gold. For which is the first Born approximation justified, and for which is classical mechanics?

(b) For two protons with centre-of-mass energy $E$, show that $2\pi\eta=\sqrt{E_G/E}$ with $E_G=2mc^2(\pi\alpha)^2$, $m$ being the reduced mass, and evaluate $E_G$.

(c) Evaluate the tunnelling factor $e^{-2\pi\eta}$ for $E=1.3$ keV (about $k_BT$ at the centre of the Sun), 6 keV (where most solar proton–proton fusion occurs) and 20 keV. Explain in two sentences why fusion proceeds mainly at energies several times $k_BT$.

*Answers:* numbers; a short explanation.

---

## Problem 9 ★★★ Resonances as poles: the delta shell

A particle moves in the s-wave potential $U(r)=(\lambda/R)\,\delta(r-R)$, with $\lambda$ dimensionless. Inside, $u=A\sin kr$; outside, $u=\sin(kr+\delta_0)$; at $r=R$, $u$ is continuous and $u'$ jumps by $(\lambda/R)u(R)$.

(a) Show that $k\cot(kR+\delta_0)=k\cot kR+\lambda/R$, and find the scattering length. For what $\lambda$ is there a bound state?

(b) Show that the S-matrix has poles where $e^{2iz}=1-2iz/\lambda$, $z=kR$.

(c) For $\lambda\gg1$ find the poles to second order in $1/\lambda$: show that $z_n\approx n\pi(1-1/\lambda+1/\lambda^2)-i\,n^2\pi^2/\lambda^2$, and hence that, in units of $\hbar^2/2mR^2$, $E_r\approx n^2\pi^2(1-2/\lambda)$ and $\Gamma\approx4n^3\pi^3/\lambda^2$.

(d) Rederive $\Gamma$ from the picture of [Module 03](../03-one-dimensional-systems/README.md): attempt frequency times transmission probability of the shell.

(e) Solve the pole equation numerically for $n=1$ with $\lambda=20$ and $\lambda=50$ and compare with (c). Then, for $\lambda=20$, compute the Wigner time delay (7.5) on the real axis and compare its peak with $4\hbar/\Gamma$.

*Answers:* derivations; a table of numerical against asymptotic pole positions.

---

## Problem 10 ★★★ (computational) A p-wave shape resonance on the way to becoming a bound state

A square well of radius $R$ and strength $K_0R$ has its first p-wave bound state when $K_0R=\pi$. Work in units $R=1$, $\hbar^2/2m=1$, so that $E=k^2$.

(a) Using `numerov_phase` from script `01` (or the closed form in `square_well_delta` there, which you can copy), compute $\delta_1(E)$ for $K_0R=3.1$ over $0<E<1$. Make it continuous and plot it. Confirm $\delta_1\propto k^3$ at small $k$.

(b) Fit the Breit–Wigner form (7.1) with a linear background to obtain $E_r$ and $\Gamma$. Compute the time delay (7.5) and compare its peak with $4\hbar/\Gamma$.

(c) Find the pole directly: for $\ell=1$ the outgoing solution outside is $h_1^{(1)}(kr)=-e^{ikr}(kr+i)/(kr)^2$; match its logarithmic derivative to that of $j_1(Kr)$ at $r=R$ and solve for complex $k$. Compare with (b).

(d) Repeat for $K_0R=3.0$ and $2.8$. Check the threshold law $\Gamma\propto k_r^{2\ell+1}$ between $3.1$ and $3.0$. What happens to the Breit–Wigner description at $2.8$?

(e) Increase $K_0R$ past $\pi$ and verify Levinson's theorem for $\ell=1$.

*Answers:* a table of $E_r$, $\Gamma$ from fit and from pole for the three depths; plots; a short discussion.

---

## Problem 11 ★★★ (computational) Born at high frequency: quantum potential against velocity anomaly

A uniform sphere of radius $a$ has reduced potential $U_0$ inside and zero outside. Its exact phase shifts follow from (5.8) with interior wavenumber $K=\sqrt{k^2-U_0}$, and its Born amplitude is $f_B=-U_0(\sin qa-qa\cos qa)/q^3$.

(a) Derive that Born amplitude from (3.3), and write the Born total cross section as a one-dimensional integral over $q$.

(b) Write a function that returns $\sigma_{\rm exact}/\sigma_B$ as a function of $ka$, summing enough partial waves. Run it for a *quantum* potential with fixed $U_0a^2=1$, for $ka$ from 0.5 to 80. (For $k^2<U_0$ the interior solution is a modified spherical Bessel function.)

(c) Run it for an *acoustic* velocity anomaly, $U_0=\epsilon k^2$ with fixed $\epsilon=1-c_0^2/c^2$, for $\epsilon=0.02$ and $\pm0.1$ over the same range. Tabulate the ratio beside the phase parameter $\lvert U_0\rvert a/2k$ of (3.6).

(d) A spherical region of radius 50 km in the upper mantle is 5 % slower than its surroundings, where the P-wave speed is 8 km/s. For P waves of period 50, 20, 10, 5, 2 and 1 s, compute $ka$, the phase parameter and the ratio of exact to Born total cross sections. Below what period would you stop trusting single-scattering theory?

(e) The exact cross section of (c) saturates at high frequency while the Born one keeps growing. To what value, and why?

*Answers:* a derivation; two tables; a period; one paragraph.

---

## Problem 12 ★★★ The focusing property of the Marchenko kernel

Use the notation of Section 12: $f_+(x,k)$ is the Jost solution (12.4), $K(x,y)$ its kernel with $K(x,y)=0$ for $y<x$, $F$ the reflection response (12.3), and assume no bound states.

(a) Show that the incident wave of (12.8) has spectrum $f_+(x_f,k)$, so that the total field is

$$
w(x,t)=\frac{1}{2\pi}\int f_+(x_f,k)\,\bigl[f_+(x,-k)+R(k)\,f_+(x,k)\bigr]\,e^{-ikt}\,dk .
$$

(b) Define $B(x,y)=(2\pi)^{-1}\int e^{iky}\,[f_+(x,-k)+R(k)f_+(x,k)]\,dk$. Show that $B(x,y)=\delta(y-x)+K(x,y)+F(x+y)+\int_x^\infty K(x,z)F(z+y)\,dz$, and that the Marchenko equation (12.6) is the statement $B(x,y)=\delta(y-x)$ for $y\ge x$.

(c) Show that $w(x,0)=B(x,x_f)+\int_{x_f}^\infty K(x_f,y)\,B(x,y)\,dy$, and hence that $w(x,0)=0$ for $x<x_f$. What physical principle does this express?

(d) For $x>x_f$, use the Marchenko equation three times (at the pairs $(x_f,x)$, $(x_f,z)$ with $z>x$, and $(x,y)$ with $y>x$) to show that $w(x,0)=0$ there too. Conclude that $w(x,0)=\delta(x-x_f)$.

(e) Check the result explicitly for the delta barrier of Worked example 5 with $x_f<0$: compute the field at $t=0$ in the region $0<x<\lvert x_f\rvert$ as the sum of incident coda, reflected impulse and reflected coda.

*Answers:* a proof in four steps and one explicit check.

---

## Problem 13 ★★ The nucleus as a black disc

(a) From the eikonal amplitude (11.2) with $e^{i\chi(b)}=0$ for $b<R$ and $1$ for $b>R$, derive $f(\theta)=ikR\,J_1(qR)/q$, and show that $\sigma_{\rm el}=\sigma_{\rm abs}=\pi R^2$. Use $\int_0^\infty J_1^2(x)\,dx/x=\tfrac12$.

(b) Verify the optical theorem for this amplitude.

(c) The total cross section of lead ($A=208$) for 14 MeV neutrons is 5.4 b. A neutron of reduced wavelength $1/k$ is absorbed if its impact parameter is less than about $R+1/k$, so use $\sigma_{\rm tot}=2\pi(R+1/k)^2$. Find $1/k$, the nuclear radius $R$ and the constant $r_0$ in $R=r_0A^{1/3}$. Compare with the charge radius parameter 1.2 fm of Section 4.2 and comment.

(d) Estimate how many partial waves are absorbed, and the angle of the first diffraction minimum of elastic scattering.

*Answers:* derivations; lengths in fm; an angle in degrees.
