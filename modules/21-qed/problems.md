# Module 21: Problems

Natural units ($\hbar = c = 1$) and Heaviside–Lorentz electromagnetism ($\alpha = e^2/4\pi$) throughout, with the conventions of `modules/notation.md` and of the README. Equation numbers refer to the README. Difficulty: ★ direct application, ★★ multi-step, ★★★ research-flavoured or computational.

---

## Problem 1 ★ Trace and contraction identities

Using only $\{\gamma^\mu,\gamma^\nu\} = 2\eta^{\mu\nu}$ in four dimensions, cyclicity of the trace and $\operatorname{Tr}\mathbb{1}=4$:

(a) prove $\gamma^\mu\not{a}\gamma_\mu = -2\not{a}$ and $\gamma^\mu\not{a}\not{b}\gamma_\mu = 4\,a\cdot b$ for arbitrary four-vectors $a$, $b$;

(b) prove $\operatorname{Tr}(\not{a}\not{b}\not{c}\not{d}) = 4[(a\cdot b)(c\cdot d)-(a\cdot c)(b\cdot d)+(a\cdot d)(b\cdot c)]$;

(c) evaluate $T = \tfrac12\operatorname{Tr}[(\not{p}'+m)\gamma^0(\not{p}+m)\gamma^0]$ for $p=(E,\mathbf{p})$, $p'=(E,\mathbf{p}')$, $\lvert\mathbf{p}\rvert=\lvert\mathbf{p}'\rvert$, angle $\theta$ between them, and show $T = 4E^2[1-\beta^2\sin^2(\theta/2)]$ with $\beta = \lvert\mathbf{p}\rvert/E$.

*Answer form:* short derivations; (c) as an explicit function of $E$, $\beta$, $\theta$.

---

## Problem 2 ★ Muon pairs at real colliders

Use (4.5) with $(\hbar c)^2 = 0.3893794$ mb GeV$^2$, $m_\mu = 0.1056584$ GeV and $\alpha = 1/137.036$.

(a) Compute $\sigma(e^+e^-\to\mu^+\mu^-)$ in nb at $\sqrt{s} = 0.5$ GeV, at the BESIII energy $\sqrt{s}=3.773$ GeV and at the Belle II energy $\sqrt{s}=10.58$ GeV.

(b) How many muon pairs does an integrated luminosity of 1 ab$^{-1}$ ($10^{42}$ cm$^{-2}$) at 10.58 GeV produce at lowest order?

(c) A detector covers $\lvert\cos\theta\rvert<0.8$. What fraction of the lowest-order QED events falls inside it?

(d) At $\sqrt{s}=0.25$ GeV, what is the muon velocity $\beta$, and why is the angular distribution flatter there than at 10 GeV?

*Answer form:* numbers with units; one sentence for (d).

---

## Problem 3 ★ The Cs-137 line in a NaI detector

A 661.66 keV photon from Cs-137 enters a sodium iodide crystal ($\rho = 3.667$ g cm$^{-3}$; molar masses Na 22.990, I 126.904 g mol$^{-1}$; $Z = 11$, 53). Take $m_e = 510.999$ keV and $r_e = 2.81794$ fm.

(a) Find the energy of a photon backscattered at $\theta=\pi$, and the maximum kinetic energy given to the electron (the "Compton edge").

(b) Evaluate the Klein–Nishina $d\sigma/d\Omega$ at $\theta = 90°$ in units of $r_e^2$ and compare with Thomson.

(c) Using $\sigma_{\text{KN}}$ from (5.7), compute the linear Compton attenuation coefficient of NaI and the probability that the photon Compton-scatters at least once in a 5.08 cm (2 inch) crystal. Why is the true interaction probability larger?

*Answer form:* energies in keV, cross section in units of $r_e^2$, attenuation in cm$^{-1}$, probability.

---

## Problem 4 ★★ Pair annihilation and the para-positronium lifetime

(a) The process $e^-(p_1)e^+(p_2)\to\gamma(k_1)\gamma(k_2)$ is the crossing of Compton scattering. Starting from (5.3), cross $k\to-k_1$, $k'\to k_2$, $p'\to-p_2$, include the overall sign $(-1)$ for crossing one fermion, and show

$$
\frac14\sum\lvert\mathcal{M}\rvert^2 = 2e^4\left[\frac{p_1\cdot k_2}{p_1\cdot k_1}+\frac{p_1\cdot k_1}{p_1\cdot k_2}+2m^2\left(\frac{1}{p_1\cdot k_1}+\frac{1}{p_1\cdot k_2}\right)-m^4\left(\frac{1}{p_1\cdot k_1}+\frac{1}{p_1\cdot k_2}\right)^2\right].
$$

(b) Show that for a slow positron annihilating on an electron at rest, the spin-averaged $\sigma v\to\pi r_e^2$, where $v$ is the relative velocity. (Hint: at threshold $p_1\cdot k_1 = p_1\cdot k_2 = m^2$; the two-photon phase space for $\sqrt{s}=2m$ is elementary. Remember the photons are identical.)

(c) Only the spin-singlet state annihilates into two photons, so the singlet $\sigma v$ is four times the average. Use this with the positronium ground-state density $\lvert\psi(0)\rvert^2 = 1/(\pi a_{\text{Ps}}^3)$, $a_{\text{Ps}} = 2a_0$, to derive $\Gamma(p\text{-Ps}\to2\gamma) = \alpha^5m/2$ and evaluate the lifetime in ps.

*Answer form:* algebra for (a)–(b); a formula and a number for (c).

---

## Problem 5 ★★ Electron scattering on nuclei

(a) Electrons of kinetic energy 1.00 MeV scatter on gold ($Z=79$). Compute $\beta$, the Mott spin factor $1-\beta^2\sin^2(\theta/2)$ at $30°$, $90°$ and $150°$, and the Mott cross section (4.9) at $90°$ in b/sr.

(b) The Born approximation behind (4.9) is an expansion in $Z\alpha$. Is it reliable for gold? What would you expect the exact (partial-wave) Mott cross section to do?

(c) Electrons of 500 MeV scatter on calcium-40 (rms charge radius 3.478 fm). Treating the nucleus as a uniform sphere of radius $R_0 = \sqrt{5/3}\,r_{\text{rms}}$, whose form factor $F(q) = 3[\sin qR_0 - qR_0\cos qR_0]/(qR_0)^3$ has its first zero at $qR_0 = 4.493$, at what scattering angle does the first diffraction minimum appear?

*Answer form:* numbers; one paragraph for (b).

---

## Problem 6 ★★ Vacuum polarisation as a contact interaction

(a) Expand (9.3) for $\lvert q^2\rvert\ll m^2$ to obtain (9.5).

(b) Show that the $O(q^2)$ term in the static photon propagator corresponds to a potential $\delta V(\mathbf{x}) = -(4Z\alpha^2/15m^2)\,\delta^3(\mathbf{x})$ for an electron near a nucleus of charge $Ze$, and derive (9.10).

(c) Evaluate the shift of the hydrogen 1S level in MHz (reduced mass included) and compare it with the 1S Lamb shift of about 8.17 GHz. Explain why the 2P shift is smaller by many orders of magnitude.

*Answer form:* derivation; a number in MHz; a sentence.

---

## Problem 7 ★★ The running coupling in numbers

(a) Using the one-loop leptonic vacuum polarisation (9.6) (or script 03's exact $\hat\Pi_2$), compute $1/\alpha_{\text{eff}}$ at $Q = 1$ GeV, 10 GeV and $M_Z = 91.188$ GeV with $e$, $\mu$ and $\tau$ loops ($m_\tau = 1.77686$ GeV).

(b) Explain why the hadronic contribution cannot be computed from (9.6) with quark masses, and how it is obtained instead.

(c) For QED with the electron alone, find the Landau pole and compare it with the Planck energy $1.22\times10^{19}$ GeV. What does this tell you?

*Answer form:* three numbers; two short paragraphs.

---

## Problem 8 ★★ The Pauli form factor away from $q^2=0$

(a) Starting from (10.5), compute $F_2(q^2)/(\alpha/2\pi)$ numerically for spacelike $q^2 = -m^2,\ -10m^2,\ -100m^2$ and $-10^4m^2$ (a two-dimensional quadrature).

(b) Verify that your numbers agree with the closed form $F_2(q^2) = (\alpha/2\pi)\,\theta/\sinh\theta$, with $q^2 = -4m^2\sinh^2(\theta/2)$.

(c) Interpret: what is the large-$\lvert q^2\rvert$ behaviour, and why does the electron's anomalous moment "switch off" at short distance?

*Answer form:* a table; the asymptotic form; one paragraph.

---

## Problem 9 ★★ Which $\alpha$?

Data (section 14.1): $a_e^{\text{exp}} = 0.001\,159\,652\,180\,59(13)$; $\alpha^{-1}$ inferred from it, $137.035\,999\,166(15)$; atom-recoil values $\alpha^{-1}_{\text{Cs}} = 137.035\,999\,046(27)$ and $\alpha^{-1}_{\text{Rb}} = 137.035\,999\,206(11)$.

(a) From $a_e\simeq\alpha/2\pi$, estimate $da_e/d\alpha^{-1}$, and compare with the value $-8.45\times10^{-6}$ obtained from the full series. Why are they so close?

(b) Translate the Cs–Rb difference into a difference of predicted $a_e$, in units of the experimental uncertainty.

(c) How many standard deviations separate the $g-2$ value of $\alpha^{-1}$ from each recoil value (add uncertainties in quadrature)?

(d) If you had to decide whether QED is "confirmed at 0.1 ppb", what would you say?

*Answer form:* numbers and a short paragraph.

---

## Problem 10 ★ Radiation length and showers in limestone

Pure calcite, $\mathrm{CaCO_3}$, $\rho = 2.71$ g cm$^{-3}$.

(a) Using (7.3) for Ca, C and O (or script 04), compute $X_0$ in g cm$^{-2}$ and cm, combining elements by $1/X_0 = \sum_j w_j/X_{0,j}$ with mass fractions $w_j$.

(b) What is the mean free path for pair conversion of a 1 GeV photon? What is the mean energy of a 1 GeV electron after 10 cm, counting radiative loss only?

(c) Taking a critical energy of 50 MeV, estimate the depth of the shower maximum for a 10 GeV electron with Heitler's model.

*Answer form:* lengths in cm, energies in MeV.

---

## Problem 11 ★★ Density and lithology logs

Use (15.2) and (15.3) and the atomic data of script 02. Grain densities: dolomite $\mathrm{CaMg(CO_3)_2}$ 2.870, anhydrite $\mathrm{CaSO_4}$ 2.960, gypsum $\mathrm{CaSO_4\cdot2H_2O}$ 2.320 g cm$^{-3}$.

(a) For each mineral compute $2Z/A$, $\rho_e$, the log density $\rho_{\text{log}}$, $P_e$ and the volumetric photoelectric factor $U = P_e\rho_e$ (barn cm$^{-3}$).

(b) A quartz sandstone of 20 per cent porosity is filled with methane at reservoir density 0.15 g cm$^{-3}$. Compute the true bulk density, the log density, and the "density porosity" an analyst would compute assuming matrix 2.65 and fluid 1.00 g cm$^{-3}$. Compare with the same rock filled with water.

(c) Explain, in terms of the physics of section 15, why a gas zone is identified by overlaying density and neutron porosity logs.

*Answer form:* a table; numbers; a short paragraph.

---

## Problem 12 ★ Explain and criticise

Write a short reasoned response (about 300 words in total) to each claim.

(a) "QED predicts infinite corrections, which renormalisation sweeps under the rug. Its agreement with experiment is therefore a fit, not a prediction."

(b) "The Fermilab muon $g-2$ experiment discovered physics beyond the Standard Model."

(c) "A gamma-gamma density tool measures the mass density of the formation."

*Answer form:* three paragraphs, each naming what is right and what is wrong in the claim.

---

## Problem 13 ★★★ Muonic helium (computational)

Extend `code/03_running_alpha_uehling_lamb.py` to the muonic helium ion $\mu^4\mathrm{He}^+$: $Z=2$, nuclear mass $m_\alpha = 3727.379$ MeV.

(a) Compute the one-loop electron vacuum-polarisation contribution to $E(2P)-E(2S)$ with exact non-relativistic wavefunctions, and compare it with the contact formula (9.10). Explain the size of the discrepancy using the ratio of the Bohr radius to $1/m_e$.

(b) Compute the finite-size coefficient $\tfrac{2}{3n^3}(Z\alpha)^4m_r^3$ for $n=2$ in meV fm$^{-2}$, and the finite-size shift for an alpha-particle charge radius of 1.678 fm.

(c) What fractional accuracy in the vacuum-polarisation term is required to determine the alpha-particle radius to 0.1 per cent from a measured Lamb shift?

*Answer form:* numbers in meV; a short argument for (c); your code changes.

---

## Problem 14 ★★★ Muography of a volcanic conduit (computational)

Extend `code/04_radiation_length_and_muography.py`. A detector looks through 500 m of andesite ($\rho = 2.5$ g cm$^{-3}$) along a line of sight at zenith angle $60°$. A 50 m wide conduit along the line of sight is filled with vesicular material of density 1.5 g cm$^{-3}$.

(a) Compute $E_{\min}$ for the full path and the transmitted integral flux, using Gaisser's formula with $\cos\theta = 0.5$. Compare with the vertical formula.

(b) Compute the fractional flux excess produced by the conduit and the exposure (days, for a 1 m$^2$ detector) needed for a $5\sigma$ detection if the conduit subtends $(50/500)^2$ sr.

(c) Compute $d\ln I/d\ln X$ at this opacity and use it to estimate the relative precision on the mean density along the line of sight after 30 days with the same detector and solid angle.

(d) List the main systematic errors that would limit a real survey, and say which of them depend on the physics of this module.

*Answer form:* numbers; a list for (d); your code changes.
