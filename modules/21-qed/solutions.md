# Module 21: Solutions

Every number below was computed (Python, scipy.constants CODATA 2022 values) rather than recalled; the code for Problems 13 and 14 is given in full. Equation numbers refer to the README.

---

## Problem 1

**(a)** Write $\not{a}\gamma_\mu = -\gamma_\mu\not{a} + 2a_\mu$. Then

$$
\gamma^\mu\not{a}\gamma_\mu = \gamma^\mu(-\gamma_\mu\not{a}+2a_\mu) = -4\not{a}+2\not{a} = -2\not{a},
$$

using $\gamma^\mu\gamma_\mu = \tfrac12\{\gamma^\mu,\gamma_\mu\} = \eta^\mu{}_\mu = 4$. For two vectors, move $\gamma_\mu$ left past $\not{b}$:

$$
\gamma^\mu\not{a}\not{b}\gamma_\mu = \gamma^\mu\not{a}(-\gamma_\mu\not{b}+2b_\mu) = -(\gamma^\mu\not{a}\gamma_\mu)\not{b} + 2\not{b}\not{a} = 2\not{a}\not{b}+2\not{b}\not{a} = 4\,a\cdot b .
$$

**(b)** Anticommute $\not{a}$ step by step to the right:

$$
\not{a}\not{b}\not{c}\not{d} = 2(a\cdot b)\not{c}\not{d} - 2(a\cdot c)\not{b}\not{d} + 2(a\cdot d)\not{b}\not{c} - \not{b}\not{c}\not{d}\not{a}.
$$

Take the trace; by cyclicity $\operatorname{Tr}(\not{b}\not{c}\not{d}\not{a}) = \operatorname{Tr}(\not{a}\not{b}\not{c}\not{d})$, and $\operatorname{Tr}(\not{c}\not{d}) = 4c\cdot d$ (itself from $\operatorname{Tr}(\not{c}\not{d}) = \tfrac12\operatorname{Tr}\{\not{c},\not{d}\} = 4c\cdot d$). So $2\operatorname{Tr}(\not{a}\not{b}\not{c}\not{d}) = 8[(a\cdot b)(c\cdot d)-(a\cdot c)(b\cdot d)+(a\cdot d)(b\cdot c)]$, which is the result.

**(c)** Odd traces vanish, so

$$
\operatorname{Tr}[(\not{p}'+m)\gamma^0(\not{p}+m)\gamma^0] = \operatorname{Tr}(\not{p}'\gamma^0\not{p}\gamma^0) + m^2\operatorname{Tr}(\gamma^0\gamma^0) = 4\left[2p'^0p^0 - p'\cdot p\right] + 4m^2 ,
$$

using (b) with $a=p'$, $b=d=\hat t=(1,\mathbf 0)$, $c=p$. With $p^0=p'^0=E$ and $p\cdot p' = E^2-\lvert\mathbf{p}\rvert^2\cos\theta$,

$$
T = 2\left[E^2+\lvert\mathbf{p}\rvert^2\cos\theta+m^2\right] = 2\left[2E^2-\lvert\mathbf{p}\rvert^2(1-\cos\theta)\right] = 4E^2\left[1-\beta^2\sin^2\frac\theta2\right].
$$

This is the spin factor of the Mott cross section (4.9).

---

## Problem 2

**(a)** With $\beta = \sqrt{1-4m_\mu^2/s}$ and $\sigma = (4\pi\alpha^2/3s)\,\beta(3-\beta^2)/2$:

| $\sqrt{s}$ [GeV] | $\beta$ | $\sigma$ [nb] |
|---|---|---|
| 0.5 | 0.9063 | 343.0 |
| 3.773 | 0.99843 | 6.101 |
| 10.58 | 0.99980 | 0.7759 |

At 3.773 and 10.58 GeV the mass factor $\beta(3-\beta^2)/2$ differs from 1 by less than $10^{-5}$, so $\sigma = 86.85/s$ nb.

**(b)** $N = \sigma L = 0.7759\times10^{-33}\ \text{cm}^2\times10^{42}\ \text{cm}^{-2} = 7.76\times10^8$ muon pairs.

**(c)** The fraction is

$$
\frac{\int_{-0.8}^{0.8}(1+c^2)\,dc}{\int_{-1}^{1}(1+c^2)\,dc} = \frac{1.6+2(0.8)^3/3}{8/3} = 0.728 .
$$

**(d)** At $\sqrt{s}=0.25$ GeV, $\beta = 0.534$. The angular distribution is $\propto 2-\beta^2+\beta^2\cos^2\theta$; near threshold the muons are non-relativistic, the vector current is no longer helicity-conserving for them, and the produced pair is in an S wave, which is isotropic. The $\cos^2\theta$ term is suppressed by $\beta^2$.

---

## Problem 3

$x = \omega/m = 661.66/510.999 = 1.29483$.

**(a)** From (5.5) at $\theta=\pi$: $\omega' = \omega/(1+2x) = 184.32$ keV. The electron receives $T_{\max} = \omega-\omega' = \omega\,2x/(1+2x) = 477.33$ keV, the Compton edge seen in every Cs-137 spectrum.

**(b)** At $90°$, $\omega'/\omega = 1/(1+x) = 0.43576$ and $\sin^2\theta = 1$:

$$
\frac{d\sigma}{d\Omega} = \frac{r_e^2}{2}(0.43576)^2\left[0.43576+2.29483-1\right] = 0.16431\,r_e^2 ,
$$

against the Thomson value $0.5\,r_e^2$: a ratio of 0.329. Side scattering is strongly suppressed at this energy.

**(c)** From (5.7), $\sigma_{\text{KN}} = 0.25620$ b per electron. NaI has $11+53 = 64$ electrons per formula unit and $M = 149.894$ g mol$^{-1}$, so

$$
n_e = \frac{3.667\times6.02214\times10^{23}\times64}{149.894} = 9.429\times10^{23}\ \text{cm}^{-3},
\qquad
\mu_C = n_e\sigma_{\text{KN}} = 0.2416\ \text{cm}^{-1}.
$$

The probability of at least one Compton interaction in 5.08 cm is $1-e^{-0.2416\times5.08} = 0.707$. The true interaction probability is larger because iodine ($Z=53$) has a substantial photoelectric cross section even at 662 keV (the photopeak exists because of it), and because binding corrections and coherent scattering add a little; the Compton fraction alone underestimates the total attenuation of NaI at this energy by roughly 10–20 per cent.

---

## Problem 4

**(a)** Crossing replaces the incoming photon $k$ of Compton scattering by an outgoing photon of momentum $k_1$ ($k\to-k_1$), the outgoing electron $p'$ by an incoming positron $p_2$ ($p'\to-p_2$), and keeps $k'\to k_2$. Then $p\cdot k\to -p_1\cdot k_1$ and $p\cdot k'\to p_1\cdot k_2$. Substituting into (5.3),

$$
\frac{p_1\cdot k_2}{-p_1\cdot k_1}+\frac{-p_1\cdot k_1}{p_1\cdot k_2}+2m^2\left(-\frac{1}{p_1\cdot k_1}-\frac{1}{p_1\cdot k_2}\right)+m^4\left(\frac{1}{p_1\cdot k_1}+\frac{1}{p_1\cdot k_2}\right)^2 ,
$$

and multiplying by $-1$ for the crossed fermion (the spin sum $\sum v\bar v = \not{p}-m$ replaces $\not{p}'+m$, which is $-(\not{p}_2+m)$ evaluated at $p'=-p_2$) gives the stated result. The average over initial states is again $\tfrac14$ (two fermion spins), while the photons are now summed in the final state.

**(b)** At threshold both particles are at rest, $s=4m^2$, and each photon has energy $m$, so $p_1\cdot k_1 = p_1\cdot k_2 = m^2$. The bracket is $1+1+2m^2(2/m^2)-m^4(2/m^2)^2 = 2$, so $\overline{\lvert\mathcal{M}\rvert^2} = 4e^4$, isotropic. The cross section is

$$
\sigma = \frac{1}{2E_12E_2\,v}\int\overline{\lvert\mathcal{M}\rvert^2}\,d\Phi_2\times\frac12 ,
$$

with the $\tfrac12$ for identical photons and $\int d\Phi_2 = 1/8\pi$ for two massless particles. Hence

$$
\sigma v = \frac{1}{4m^2}\cdot4e^4\cdot\frac{1}{8\pi}\cdot\frac12 = \frac{e^4}{16\pi m^2} = \frac{\pi\alpha^2}{m^2} = \pi r_e^2 .
$$

Dirac's exact formula for annihilation on an electron at rest confirms this numerically: $\sigma v/\pi r_e^2 = 1.0000$ at $\gamma = 1.0001$, 0.814 at $\gamma=2$, 0.267 at $\gamma = 10$.

**(c)** Of the four spin states only the singlet annihilates to two photons (charge conjugation: $C = (-1)^{L+S}$ and two photons have $C=+1$), so $(\sigma v)_{\text{singlet}} = 4\pi r_e^2$. The rate is the flux times the cross section, with the "flux" of the partner given by the probability density at contact:

$$
\Gamma = (\sigma v)_{\text{singlet}}\lvert\psi(0)\rvert^2 = \frac{4\pi r_e^2}{\pi(2a_0)^3} = \frac{r_e^2}{2a_0^3} = \frac{\alpha^2/m^2}{2/(\alpha m)^3} = \frac{\alpha^5m}{2},
$$

using $r_e = \alpha/m$ and $a_0 = 1/\alpha m$. Numerically $\Gamma = 8.0325\ \text{ns}^{-1}$ and $\tau = 124.5$ ps. (The measured lifetime, about 125 ps, includes an $O(\alpha)$ correction of $-0.6$ per cent to the rate.)

---

## Problem 5

**(a)** $E = 1.511$ MeV, $\lvert\mathbf{p}\rvert = 1.42197$ MeV, $\beta = 0.94108$. The spin factor $1-\beta^2\sin^2(\theta/2)$ is 0.941 at $30°$, 0.557 at $90°$ and 0.174 at $150°$. At $90°$,

$$
\frac{d\sigma}{d\Omega} = \frac{(79\alpha)^2}{4\lvert\mathbf{p}\rvert^2\beta^2\sin^4 45°}\times0.557\times(\hbar c)^2 = 40.3\ \text{b/sr}.
$$

**(b)** For gold $Z\alpha = 0.576$, so the expansion parameter of the Born series is not small and (4.9) is only qualitative. The exact solution of the Dirac equation in a Coulomb field (Mott's partial-wave series, evaluated numerically by Doggett and Spencer and others) differs from the Born result by tens of per cent at large angles; for electrons on high-$Z$ nuclei the exact-to-Born ratio exceeds 1 at backward angles and the spin factor no longer suppresses backscattering so strongly. Electrons and positrons also differ: in Born approximation $e^-$ and $e^+$ scattering are identical, but the second Born term is odd in the charge. For light nuclei ($Z\alpha\lesssim0.1$) the McKinley–Feshbach second-order result, which adds $\pi Z\alpha\beta\sin(\theta/2)[1-\sin(\theta/2)]$ to the spin factor for electrons, suffices.

**(c)** $R_0 = \sqrt{5/3}\times3.478 = 4.490$ fm and $q = 4.493/R_0 = 1.0007$ fm$^{-1} = 197.5$ MeV. For elastic scattering at 500 MeV (recoil negligible), $q = 2p\sin(\theta/2)$, so $\sin(\theta/2) = 0.1975$ and $\theta = 22.8°$. Hofstadter's 1950s Stanford measurements found such minima and thereby measured nuclear radii.

---

## Problem 6

**(a)** For small $q^2$, $\ln[m^2/(m^2-x(1-x)q^2)] = -\ln[1-x(1-x)q^2/m^2] \simeq x(1-x)q^2/m^2$. With $\int_0^1x^2(1-x)^2dx = 1/30$,

$$
\hat\Pi_2(q^2)\simeq -\frac{2\alpha}{\pi}\cdot\frac{q^2}{30m^2} = -\frac{\alpha}{15\pi}\frac{q^2}{m^2}.
$$

**(b)** For a static source $q^2 = -\lvert\mathbf{q}\rvert^2$, so $\hat\Pi_2 = +\alpha\lvert\mathbf{q}\rvert^2/15\pi m^2$. The potential energy of an electron near the nucleus is

$$
\tilde V(\mathbf{q}) = -\frac{4\pi Z\alpha}{\lvert\mathbf{q}\rvert^2[1-\hat\Pi_2]}\simeq -\frac{4\pi Z\alpha}{\lvert\mathbf{q}\rvert^2} - \frac{4\pi Z\alpha}{\lvert\mathbf{q}\rvert^2}\cdot\frac{\alpha\lvert\mathbf{q}\rvert^2}{15\pi m^2} = -\frac{4\pi Z\alpha}{\lvert\mathbf{q}\rvert^2} - \frac{4Z\alpha^2}{15m^2}.
$$

A constant in momentum space is a delta function in position space, $\delta V = -(4Z\alpha^2/15m^2)\delta^3(\mathbf{x})$. First-order perturbation theory with $\lvert\psi_{nS}(0)\rvert^2 = (Z\alpha m_r)^3/\pi n^3$ gives (9.10):

$$
\Delta E_{nS} = -\frac{4Z\alpha^2}{15m^2}\cdot\frac{(Z\alpha m_r)^3}{\pi n^3} = -\frac{4\alpha(Z\alpha)^4m_r^3}{15\pi n^3m^2}.
$$

**(c)** For hydrogen 1S, with $m_r = m_em_p/(m_e+m_p)$, this is $-216.7$ MHz, $-2.65$ per cent of the 8.17 GHz 1S Lamb shift (and with the opposite sign: vacuum polarisation lowers S levels, self-energy raises them). P wavefunctions vanish at the origin as $r$, so the contact term gives zero; the residual 2P shift comes from the finite range $1/2m$ of the Uehling potential and is suppressed by a further $(Z\alpha m_r/m)^2\sim5\times10^{-5}$. Script 03 gives $-8\times10^{-5}$ MHz for 2P against $-26.85$ MHz for 2S.

---

## Problem 7

**(a)** With the exact one-loop $\hat\Pi_2$ of script 03 summed over $e$, $\mu$, $\tau$ at spacelike $q^2 = -Q^2$:

| $Q$ | $\sum\hat\Pi_2$ | $1/\alpha_{\text{eff}}$ |
|---|---|---|
| 1 GeV | 0.012733 | 135.29 |
| 10 GeV | 0.021282 | 134.12 |
| 91.188 GeV | 0.031423 | 132.73 |

The logarithmic formula (9.6), applied only to leptons lighter than $Q$, agrees to within 0.02 in $1/\alpha$ (at 1 GeV the $\tau$ loop is decoupled and contributes only $\approx(\alpha/15\pi)Q^2/m_\tau^2$, by (9.5)).

**(b)** Quarks are confined: at $Q\lesssim2$ GeV the relevant intermediate states are hadrons ($\pi\pi$, $\rho$, $\omega$, ...), not free quark pairs, and perturbative QCD fails. The dispersion relation (9.7) is used instead: $\mathrm{Im}\,\Pi_{\text{had}}(s)$ is proportional to the measured $\sigma(e^+e^-\to\text{hadrons})$ (optical theorem), and its weighted integral gives $\Delta\alpha_{\text{had}}(M_Z^2)\approx0.0277$, bringing $1/\alpha(M_Z^2)$ to about 128.9. Lattice QCD now provides an independent route.

**(c)** For the electron alone, $\alpha(Q) = \alpha/[1-(2\alpha/3\pi)\ln(Q/m_e)]$ diverges at $\ln(Q/m_e) = 3\pi/2\alpha$, i.e. $Q = m_e e^{3\pi/2\alpha} \approx 10^{280}$ MeV. The Planck energy is $1.22\times10^{22}$ MeV. The pole is irrelevant in practice, far beyond the scale at which gravity, and the rest of the Standard Model, must be included. It does show that QED, as a theory with a positive beta function, cannot be continued to arbitrarily short distances by itself (triviality): it is an effective theory, the subject of Module 22.

---

## Problem 8

**(a, b)** With $m=1$ the integrand is $2z(1-z)/[-xyq^2+(1-z)^2]$ with $x = 1-y-z$, integrated over $0\le z\le1$, $0\le y\le 1-z$ (scipy `dblquad`). The closed form uses $\theta = 2\,\mathrm{arcsinh}(\sqrt{-q^2}/2m)$:

| $q^2/m^2$ | quadrature $F_2/(\alpha/2\pi)$ | $\theta/\sinh\theta$ |
|---|---|---|
| $-1$ | 0.860818 | 0.860818 |
| $-10$ | 0.418840 | 0.418840 |
| $-100$ | 0.090701 | 0.090701 |
| $-10^4$ | 0.0018417 | 0.0018417 |

**(c)** For $-q^2\gg m^2$, $\theta\simeq\ln(-q^2/m^2)$ and $\sinh\theta\simeq -q^2/2m^2$, so

$$
F_2(q^2)\simeq\frac{\alpha}{\pi}\,\frac{m^2}{-q^2}\ln\frac{-q^2}{m^2}.
$$

The anomalous moment is a property of the electron's cloud of virtual photons and pairs, which has size $\sim1/m$. A probe of resolution $1/\sqrt{-q^2}\ll1/m$ sees a point Dirac particle with $g=2$; $F_2$ falls like $m^2/Q^2$, the form-factor fall-off of any extended structure of size $1/m$. The helicity-flip nature of the Pauli coupling, which needs a mass insertion, is the same fact stated in the language of chirality.

---

## Problem 9

**(a)** $a_e\simeq\alpha/2\pi = 1/(2\pi\alpha^{-1})$, so $da_e/d\alpha^{-1} = -\alpha^2/2\pi = -8.475\times10^{-6}$. The full series gives $-8.45\times10^{-6}$; the difference comes from differentiating the $C_4(\alpha/\pi)^2$ term, which changes $da_e/d\alpha$ by the fraction $4C_4\alpha/\pi\approx-0.3$ per cent, because each higher order is suppressed by $\alpha/\pi\approx0.0023$.

**(b)** $\alpha^{-1}_{\text{Rb}}-\alpha^{-1}_{\text{Cs}} = 1.60\times10^{-7}$, so the predicted $a_e$ differ by $8.45\times10^{-6}\times1.60\times10^{-7} = 1.35\times10^{-12}$, which is 10.4 times the experimental uncertainty $0.13\times10^{-12}$.

**(c)** $g-2$ minus Cs: $1.20\times10^{-7}$ in $\alpha^{-1}$, against $\sqrt{27^2+15^2}\times10^{-9} = 3.09\times10^{-8}$: 3.9 standard deviations. Rb minus $g-2$: $4.0\times10^{-8}$ against $1.86\times10^{-8}$: 2.2 standard deviations. Cs versus Rb directly: 5.5 standard deviations. (Equivalently, with $\alpha_{\text{Rb}}$ the prediction for $a_e$ is $3.4\times10^{-13}$ below experiment; with $\alpha_{\text{Cs}}$ it is $1.01\times10^{-12}$ above.)

**(d)** QED plus the Standard Model reproduces $a_e$ to about $10^{-12}$ absolute (1 ppb relative) using any of the three determinations of $\alpha$, which is an extraordinary confirmation of the theory's structure through five loops. It is not confirmed at the 0.1 ppb level of the $a_e$ measurement: the two independent $\alpha$ values disagree with each other at 5.5$\sigma$, so at least one has an unrecognised systematic error, and until that is resolved the comparison cannot be made at full precision. The honest statement is "agreement at 1 ppb, test at 0.1 ppb blocked by the $\alpha$ discrepancy".

---

## Problem 10

**(a)** Tsai's formula gives $X_0 = 16.143$ (Ca), 42.698 (C) and 34.237 (O) g cm$^{-2}$. Mass fractions in $\mathrm{CaCO_3}$ ($M = 100.086$): Ca 0.4004, C 0.1200, O 0.4796. Then

$$
\frac{1}{X_0} = \frac{0.4004}{16.143}+\frac{0.1200}{42.698}+\frac{0.4796}{34.237} = 0.04162\ \text{cm}^2\,\text{g}^{-1},
\qquad X_0 = 24.03\ \text{g cm}^{-2} = 8.87\ \text{cm}.
$$

**(b)** At 1 GeV screening is essentially complete, so the conversion mean free path is $\tfrac97X_0 = 11.4$ cm. A 1 GeV electron after 10 cm ($27.1$ g cm$^{-2}$) has mean energy $1000\,e^{-27.1/24.03} = 324$ MeV from radiation alone; ionisation removes a further $\approx2\ \text{MeV cm}^2\text{g}^{-1}\times27\ \text{g cm}^{-2}\approx 55$ MeV, small in comparison.

**(c)** $t_{\max} = \ln(10^4/50)/\ln2 = 7.6$ radiation lengths, 68 cm. Full simulations put the maximum about one radiation length earlier; the order of magnitude, tens of centimetres of rock for a 10 GeV shower, is the point.

---

## Problem 11

**(a)** From (15.2), (15.3) with the atomic data of script 02:

| Mineral | $2Z/A$ | $\rho_e$ | $\rho_{\text{log}}$ [g cm$^{-3}$] | $P_e$ [b/e] | $U$ [b cm$^{-3}$] |
|---|---|---|---|---|---|
| dolomite (2.870) | 0.9978 | 2.864 | 2.877 | 3.14 | 9.00 |
| anhydrite (2.960) | 0.9990 | 2.957 | 2.977 | 5.05 | 14.95 |
| gypsum (2.320) | 1.0223 | 2.372 | 2.350 | 3.99 | 9.46 |

Dolomite and anhydrite read 0.007 and 0.017 g cm$^{-3}$ high; gypsum's water of crystallisation raises $2Z/A$ and it reads 0.030 high. $U$ is the quantity that mixes linearly by volume, so it is used in multi-mineral inversion.

**(b)** Methane, $\mathrm{CH_4}$: $2Z/A = 1.2466$, $\rho_e = 0.187$. True bulk density $0.8\times2.654+0.2\times0.15 = 2.153$ g cm$^{-3}$; bulk $\rho_e = 0.8\times2.650+0.2\times0.187 = 2.158$; $\rho_{\text{log}} = 2.121$ g cm$^{-3}$. The density porosity is $(2.65-2.121)/(2.65-1.00) = 0.320$, against the true 0.20. For the water-filled rock $\rho_{\text{log}} = 2.319$ and the density porosity is 0.201. Gas lowers the density, and with the water calibration the analyst overestimates porosity by 12 porosity units.

**(c)** The density tool counts electrons via Compton scattering (section 15); gas has few electrons per unit volume, so density porosity reads too high. The neutron tool responds to hydrogen concentration (neutron moderation by hydrogen nuclei), and gas has low hydrogen density, so neutron porosity reads too low. The two curves therefore cross over in a gas zone ("crossover"), whereas in water- or oil-filled rock they track each other. The effect is a direct consequence of the Klein–Nishina cross section counting electrons, not mass.

---

## Problem 12

**(a)** What is right: one-loop corrections, computed naively, contain divergent integrals, and renormalisation removes them by expressing results in terms of measured parameters. What is wrong: only a fixed, finite number of parameters is used (the electron mass and the charge, measured once in the Thomson limit), and once they are fixed every other quantity is a prediction with no further freedom: $a_e$ to five loops, the Lamb shift, the running of $\alpha$, the Uehling potential. The divergences reflect the fact that the bare parameters at infinitely short distance are not observable; the relations between observables are finite. Moreover, the predicted $a_e$ agrees with measurement at $10^{-12}$ using $\alpha$ from completely different experiments (atom recoil), which cannot be the outcome of a fit.

**(b)** What is right: Fermilab measured $a_\mu$ to 127 ppb (2025), and against the 2020 Standard Model prediction the combined experimental value was 4–5$\sigma$ high in 2021–2023. What is wrong: the claim depends entirely on the theory prediction, which changed. The 2025 White Paper, using lattice-QCD hadronic vacuum polarisation, finds a difference of $38(63)\times10^{-11}$, 0.6$\sigma$. The real open problem is the disagreement among $e^+e^-\to\pi^+\pi^-$ measurements used in the dispersive method. The experiment is a superb test of the Standard Model; it has not discovered new physics.

**(c)** What is right: in the Compton-dominated regime the count rate depends on the attenuation of 662 keV photons, which is almost proportional to mass density for most rock-forming minerals. What is wrong: the Compton cross section counts electrons, so the tool measures electron density, $\rho_e = \rho\,(2Z/A)$, and the calibration (15.2) is exact only for water-filled limestone. Hydrogen-rich (gas, coal, gypsum) and chlorine-rich (halite, sylvite) formations read wrong by up to several tenths of g cm$^{-3}$ unless corrected, and a large photoelectric contribution (barite mud, heavy minerals) also biases the reading.

---

## Problem 13

**Code.** Add to the end of `code/03_running_alpha_uehling_lamb.py`:

```python
M_ALPHA = sc.physical_constants["alpha particle mass energy equivalent in MeV"][0]  # MeV
S = vp_shift("2S", MMU, M_ALPHA, Z=2)  # MeV
P = vp_shift("2P", MMU, M_ALPHA, Z=2)  # MeV
mr_he = MMU * M_ALPHA / (MMU + M_ALPHA)  # reduced mass, MeV
print(f"muHe+: Uehling E(2P)-E(2S) = {(P-S)*1e9:.2f} meV; contact formula {-contact(2, MMU, M_ALPHA, Z=2)*1e9:.0f} meV")
coef_he = (2 * ALPHA) ** 4 * mr_he**3 / 12 / HBARC_FM**2 * 1e9  # meV/fm^2
print(f"finite-size coefficient {coef_he:.2f} meV/fm^2; shift for r = 1.678 fm: {coef_he*1.678**2:.1f} meV")
print(f"Bohr radius = {ME/(2*ALPHA*mr_he):.3f} / m_e")
```

The function `vp_shift` already takes `Z`; nothing else changes.

**(a)** $m_r = 102.746$ MeV. The Uehling contribution is $E(2P)-E(2S) = 1665.8$ meV (2S shifted by $-2077.2$ meV, 2P by $-411.4$ meV). The contact formula gives 14592 meV, nearly nine times too large. The Bohr radius is $1/(Z\alpha m_r) = 0.341/m_e$, well inside the range $1/2m_e$ of the Uehling potential: the muon sees the nearly unscreened nucleus over most of its orbit, the correction is not a contact interaction, and even the 2P state is strongly shifted.

**(b)** $\tfrac{2}{3\cdot8}(2\alpha)^4m_r^3/(\hbar c)^2 = 105.32$ meV fm$^{-2}$ at this order (relativistic and recoil corrections add about 1 per cent); for $r_\alpha = 1.678$ fm the shift is 296.6 meV.

**(c)** A 0.1 per cent error in $r_\alpha$ is a 0.2 per cent error in $r_\alpha^2$, i.e. 0.59 meV in the finite-size term. The vacuum-polarisation term must therefore be known to better than about 0.6 meV out of 1666, a relative accuracy of $3.5\times10^{-4}$, which requires the two-loop (Källén–Sabry) and higher-order vacuum polarisation, relativistic corrections to the Uehling term, and nuclear polarisability. This is why muonic-atom radius extractions are as much a test of bound-state QED as a measurement of the nucleus.

---

## Problem 14

**Code.** Add to `code/04_radiation_length_and_muography.py`:

```python
X_line = 500e2 * 2.5  # opacity along the line of sight, g/cm^2
cos_z = 0.5  # cosine of the zenith angle
Em_line = Emin_of_X(X_line)  # GeV
I_line = integral_flux(Em_line, cos_z)  # cm^-2 s^-1 sr^-1
I_void = integral_flux(Emin_of_X(X_line - (2.5 - 1.5) * 50e2), cos_z)
contrast = I_void / I_line - 1
N5 = (5 / contrast) ** 2
omega = (50 / 500) ** 2  # sr
days = N5 / I_line / (1e4 * omega) / 86400
dlnI = (np.log(integral_flux(Emin_of_X(1.01 * X_line), cos_z)) - np.log(I_line)) / 0.01
N30 = I_line * 1e4 * omega * 30 * 86400
print(Em_line, I_line * 1e4 * 86400, contrast, N5, days, dlnI, 1 / np.sqrt(N30) / abs(dlnI))
```

**(a)** $X = 1.25\times10^5$ g cm$^{-2}$, $E_{\min} = 386$ GeV. Gaisser's formula at $\cos\theta = 0.5$ gives 809 muons m$^{-2}$ sr$^{-1}$ day$^{-1}$, against 490 for the vertical formula at the same $E_{\min}$. At these energies the inclined flux is larger: pions in the thinner, more horizontal atmosphere decay before interacting more often, which the $1.1E\cos\theta/115$ term encodes.

**(b)** The conduit removes $(2.5-1.5)\times5000 = 5000$ g cm$^{-2}$, 4 per cent of the opacity, and raises the flux by 13.4 per cent. A $5\sigma$ excess needs $N = (5/0.134)^2 = 1382$ muons; through 0.01 sr with 1 m$^2$ that takes 171 days.

**(c)** $d\ln I/d\ln X = -3.08$. In 30 days the detector collects 243 muons through the solid angle, so the relative opacity (mean density) precision is $1/(\sqrt{243}\times3.08) = 2.1$ per cent.

**(d)** Systematics, roughly in order of importance for real surveys:

- the open-sky muon spectrum at large zenith angles, which Gaisser's formula does not describe well below $\sim100/\cos\theta$ GeV, and its dependence on altitude, geomagnetic cutoff and atmospheric conditions (cosmic-ray physics, not QED);
- the energy-loss model: $a(E)$ depends on composition through $Z/A$ and $I$ (section 16 and the Bethe formula), and $b(E)$ on the radiative cross sections of section 7, which scale with $Z^2/A$; a few per cent in $b$ is a few per cent in $E_{\min}$ for a kilometre of rock;
- the topography and the path length $L$ along each line of sight, since only $X = \bar\rho L$ is measured;
- background: low-energy muons and electrons scattered into the line of sight, and upward-going particles, which mimic transmitted muons; multiple scattering (governed by $X_0$, section 7) sets the minimum energy cut needed to suppress them;
- detector acceptance and efficiency stability over months.

The energy-loss and multiple-scattering items are the physics of this module.
