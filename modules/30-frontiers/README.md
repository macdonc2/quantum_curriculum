# Module 30: The frontier in 2026 and where to go next

## Overview

This module asks what quantum theory has been tested against, as of December 2026, and where the open problems lie. Part 1 (Sections 1 and 2) is about evidence: how a frontier claim is quantified, and the most precisely tested predictions. Part 2 (Sections 3 to 9) surveys the open problems by area, with quantum sensing in the geosciences treated in the most detail. Part 3 (Sections 10 and 11) is about getting into research: reading lists by track, reading the literature, and six capstone projects.

Every recent result carries a date and one of these labels. **Established**: replicated independently by different methods. **Evidence** or **hint**: significant (roughly $3\sigma$ or more) but unreplicated, or a pattern in weaker results. **Claim**: one group or a preprint. **Retracted** or **not reproduced**. Results after 2022 were checked in December 2026 against papers, collaboration releases or, where stated, agency and company statements; what could not be verified is said to be unverified or left out. Section 10.2 says how to update the survey.

Units: Sections 3 to 5 use the natural units of Modules 18 to 29; Sections 8 and 9 and the code use SI, a deliberate departure from the [notation page](../notation.md) because the numbers are those of laboratory and field instruments. Gravity is in $\mu$Gal ($10^{-8}$ m s$^{-2}$), gradients in Eötvös ($1$ E $=10^{-9}$ s$^{-2}$).

**Prerequisites.** All earlier modules in principle. In practice: [Module 17](../17-quantum-metrology-sensing/README.md) for sensing, [Module 24](../24-standard-model/README.md) for particle physics, [Module 21](../21-qed/README.md) for precision QED and muography, [Modules 25](../25-many-body/README.md) and [26](../26-topological-phases/README.md) for quantum matter, [Module 16](../16-quantum-computation/README.md) for quantum computing, [Modules 28](../28-curved-spacetime-holography/README.md) and [29](../29-foundations-interpretations/README.md) for gravity and foundations. After Sections 1 and 2 the sections can be read independently.

**Learning objectives.** After this module you will be able to

- convert p-values to significance, compute the expected significance of a counting experiment, correct for the look-elsewhere effect, and compute a tension;
- state, with numbers and dates, the most precise tests of QED, the electroweak theory and general relativity, and what each compares;
- explain how a reactor experiment fixes the neutrino mass ordering, convert a double-beta-decay limit into a Majorana-mass bound, and say what the Higgs self-coupling measures;
- read the DESI dark-energy result and the Hubble tension quantitatively, compute the energy scale of inflation from a bound on $r$, and state the cosmological constant problem as a number;
- say what table-top experiments can test about quantum gravity, and assess claims in quantum matter and quantum computing against the record;
- give the status of optical and nuclear clocks, atom interferometers and gravitational-wave detectors;
- design and invert an atom-gravimeter survey, choose between gravimeter and gradiometer, and estimate what space gravimetry, clock networks, NV microscopy, SQUIDs, optically pumped magnetometers and muography add to geophysics;
- choose a research track and start a capstone project.

## Bridge from wave physics

Almost every open problem here is an inverse problem with a trusted forward model and noisy, systematics-laden data. Extracting $H_0$, the mass ordering or a cavity's mass involves the same objects: a likelihood, a Fisher matrix, priors, degeneracies (the $\Omega_m$–$H_0$ degeneracy of cosmology is a resolution-matrix trade-off), a goodness-of-fit test.

A geophysicist's suspicion of systematics is the most useful habit to bring. The superluminal neutrinos of 2011 (a loose fibre connector), the BICEP2 B-modes of 2014 (Galactic dust), the 750 GeV diphoton bump of 2015 (a fluctuation), the muon $g-2$ anomaly of 2021–23 (a change in the theory) and the room-temperature superconductors of 2020 and 2023 (retracted) were all resolved by asking what else could produce the signal.

The habit to adjust is the threshold. A $2\sigma$ anomaly that fits the geology may be worth drilling; particle physics requires $5\sigma$ for discovery, for reasons quantified in Section 1. And where the analogy fails: geophysical inversions are usually underdetermined in the model, whereas many frontier problems are overdetermined in data and limited by theory; the 2025 muon $g-2$ measurement is four times more precise than the prediction it tests.

## 1. How a frontier claim is quantified

### 1.1 p-values and significance

A claim of new physics rejects a null hypothesis. The p-value is the probability, under the null, of data at least as extreme as observed, converted to a significance by the one-sided Gaussian tail:

$$
p=\int_Z^\infty\frac{e^{-x^2/2}}{\sqrt{2\pi}}\,dx=\tfrac12\operatorname{erfc}\!\left(\frac{Z}{\sqrt2}\right),
\qquad p(3)=1.35\times10^{-3},\quad p(5)=2.87\times10^{-7}.
\tag{1.1}
$$

**Symbols**

- $p$: p-value (dimensionless); $Z$: significance in standard deviations (dimensionless).

"$3\sigma$ evidence" and "$5\sigma$ discovery" are particle-physics conventions; two-sided values (twice the above) apply to tensions. A p-value is not the probability that the null is true: a $3\sigma$ result in a search with a prior plausibility of one in a thousand is more likely a fluctuation.

### 1.2 Expected significance of a counting experiment

Count $n$ events with known background $b$ and hypothetical signal $s$. With Poisson likelihood $L(\mu)\propto(\mu s+b)^ne^{-(\mu s+b)}$, the statistic $q_0=-2\ln[L(0)/L(\hat\mu)]$ is asymptotically $\chi^2_1$ (Wilks), so $Z=\sqrt{q_0}$:

$$
Z=\sqrt{2\left[n\ln\frac nb-(n-b)\right]},\qquad
Z_A=\sqrt{2\left[(s+b)\ln\!\left(1+\frac sb\right)-s\right]}\ \xrightarrow{\ s\ll b\ }\ \frac{s}{\sqrt b} .
\tag{1.2}
$$

**Symbols**

- $n$, $b$, $s$: observed, background and signal counts; $\mu$, $\hat\mu$: signal-strength multiplier and its best fit (all dimensionless).
- $Z_A$: Asimov significance (Cowan et al. 2011), with $n$ set to $s+b$; it approximates the median significance if the signal is real.

The limit follows from $\ln(1+x)\approx x-x^2/2$. For $s=10$, $b=4$, $s/\sqrt b=5.0$ but $Z_A=3.9$. Script 01 checks (1.2) against Monte Carlo.

### 1.3 The look-elsewhere effect

Searching $K$ effectively independent places, the chance that at least one has local p-value below $p_{\rm loc}$ is

$$
p_{\rm glob}=1-(1-p_{\rm loc})^K\approx K\,p_{\rm loc} .
\tag{1.3}
$$

**Symbols**

- $p_{\rm loc}$, $p_{\rm glob}$: local and global p-values; $K$: trials factor, for a mass scan roughly range divided by resolution (dimensionless).

With $K=50$ a local $3\sigma$ excess is a global $1.5\sigma$ one (script 01). The 2015 diphoton excess had local significances of about $3.9\sigma$ (ATLAS) and $2.6\sigma$ (CMS) but global ones of about $2\sigma$ and below $1.2\sigma$, and vanished in 2016. On a survey map of $10^4$ independent cells, a few $3\sigma$ cells are expected from noise.

### 1.4 Tension between measurements

For independent Gaussian measurements $a\pm\sigma_a$, $b\pm\sigma_b$,

$$
T=\frac{\lvert a-b\rvert}{\sqrt{\sigma_a^2+\sigma_b^2}} ,
\tag{1.4}
$$

**Symbols**

- $T$: tension in standard deviations; $a,b$ and $\sigma_a,\sigma_b$: central values and standard uncertainties.

In several dimensions, $\chi^2=\Delta^T(C_a+C_b)^{-1}\Delta$. Shared calibrators or a shared model invalidate the independence assumption, which is often the real argument behind a quoted tension.

### 1.5 Four questions to ask of any claim

1. Is the significance global, and does it include systematics?
2. Was the analysis blind? (DESI's BAO analysis was; the 2023 room-temperature superconductor claims were not.)
3. Has it been reproduced by another group with another method?
4. Are the raw data available? Claims whose data could not be shared have a poor record (Section 6).

## 2. What is established, and how well

The open problems are anomalies against a background of extraordinary agreement.

| Prediction | Result (date) | Precision of the test | What is compared |
|---|---|---|---|
| Electron magnetic moment | $a_e=0.001\,159\,652\,180\,59(13)$, Fan et al. (2023) | $1.1\times10^{-10}$ in $a_e$ | Five-loop QED with $\alpha$ from atom recoil; limited by the $5.5\sigma$ disagreement of the Cs (2018) and Rb (2020) values of $\alpha$ ([Module 21](../21-qed/README.md), Section 14.1) |
| Hydrogen 1S–2S | $2\,466\,061\,413\,187\,035(10)$ Hz, Parthey et al. (2011) | $4.2\times10^{-15}$ | Bound-state QED; in practice fixes the Rydberg constant and proton radius |
| Quantum Hall resistance | graphene and GaAs agree to $(-4.7\pm8.6)\times10^{-11}$, Janssen et al. (2011) | $8.6\times10^{-11}$ | Material independence of $h/e^2$ ([Module 26](../26-topological-phases/README.md)) |
| Muon magnetic moment | experiment 127 ppb (2025); theory 530 ppb (2025) | agreement at $0.6\sigma$ | Section 3.3 |
| Light neutrino species | $N_\nu=2.9963\pm0.0074$, LEP $Z$ line shape (Janot and Jadach 2020) | $2.5\times10^{-3}$ | Invisible $Z$ width |
| Electroweak fit | $m_W$, $\sin^2\theta_{\rm eff}$, $m_t$, $m_h$ consistent, $p\approx0.97$ without CDF's $m_W$ ([Module 24](../24-standard-model/README.md), Section 8.2) | $10^{-4}$ in $m_W$ | Loop-level consistency |
| Higgs signal strength | $\mu=1.02\pm0.05$ in each of ATLAS and CMS | 5 % | Rates against the Standard Model |
| Equivalence principle | $\eta=(-1.5\pm2.3\pm1.5)\times10^{-15}$, MICROSCOPE (Touboul et al. 2022) | $3\times10^{-15}$ | Free fall of Ti and Pt in orbit |
| Equivalence principle, quantum masses | $\eta=(1.6\pm1.8\pm3.4)\times10^{-12}$, $^{85}$Rb vs $^{87}$Rb (Asenbaum et al. 2020) | $4\times10^{-12}$ | Atoms in superposition |
| Gravitational redshift | deviation $(0.19\pm2.48)\times10^{-5}$, Galileo satellites (Delva et al. 2018) | $2.5\times10^{-5}$ | Clock rate against potential (Section 9.4) |
| Shapiro delay | $\gamma-1=(2.1\pm2.3)\times10^{-5}$, Cassini (2003) | $2.3\times10^{-5}$ | Post-Newtonian $\gamma$ |
| Gravitational radiation | double-pulsar orbital decay agrees with GR within $1.3\times10^{-4}$ (95 %), Kramer et al. (2021) | $1.3\times10^{-4}$ | Quadrupole formula, strong field |
| Speed of gravity | $-3\times10^{-15}<(v_{\rm gw}-c)/c<7\times10^{-16}$, GW170817 (2017) | $10^{-15}$ | Gravitational against gamma-ray arrival |
| CPT | proton and antiproton $q/m$ equal to 16 ppt, BASE (2022); antihydrogen 1S–2S equals hydrogen to $2\times10^{-12}$, ALPHA (2018) | $10^{-11}$ | Matter against antimatter |
| Bell inequalities | loophole-free violations (Delft, Vienna, Boulder, 2015), $p$ from 0.039 to $3.7\times10^{-31}$ | — | Quantum correlations against local hidden variables ([Module 13](../13-density-matrices-entanglement/README.md)) |

Null results test symmetries: electron EDM $<4.1\times10^{-30}\,e$ cm (JILA, 2023), probing CP-violating physics near 10 TeV through loops; neutron EDM $<1.8\times10^{-26}\,e$ cm (PSI, 2020); $p\to e^+\pi^0$ lifetime $>2.4\times10^{34}$ yr (Super-Kamiokande, 2020). Optical clocks, with systematic uncertainties of $5.5\times10^{-19}$ (Al$^+$, 2025) and $8\times10^{-19}$ (Sr, 2024), supply the precision for many tests in Section 8.

Two lessons. The most precise tests are of QED and of symmetries; anything involving the strong interaction is limited by theory at the per-cent to per-mille level. And general relativity passes every test, in weak fields to $10^{-15}$ and in strong fields to $10^{-4}$. The failure of the combined theory is not observational: quantum field theory and general relativity are incompatible at the Planck scale (Section 5), and together they do not account for most of the universe (Section 4).

## 3. Particle physics

Natural units. Background in [Module 24](../24-standard-model/README.md).

### 3.1 Neutrino mass ordering and the CP phase

Oscillations fix $\Delta m^2_{21}\approx7.5\times10^{-5}$ eV$^2$ and $\lvert\Delta m^2_{31}\rvert\approx2.5\times10^{-3}$ eV$^2$ but not the sign of the latter: normal ordering (NO, $m_1<m_2<m_3$) or inverted (IO, $m_3<m_1<m_2$).

**The reactor method.** Reactor $\bar\nu_e$ of 2–8 MeV can only be seen surviving. The survival amplitude is $\sum_i\lvert U_{ei}\rvert^2e^{-im_i^2L/2E}$; squaring with $\sum_i\lvert U_{ei}\rvert^2=1$,

$$
\begin{aligned}
P_{ee}&=1-4\sum_{i<j}\lvert U_{ei}\rvert^2\lvert U_{ej}\rvert^2\sin^2\Delta_{ij}\\
  &=1-\cos^4\theta_{13}\sin^22\theta_{12}\sin^2\Delta_{21}-\sin^22\theta_{13}\left(\cos^2\theta_{12}\sin^2\Delta_{31}+\sin^2\theta_{12}\sin^2\Delta_{32}\right),
\end{aligned}
\qquad \Delta_{ij}=\frac{\Delta m^2_{ij}L}{4E}.
\tag{3.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $U_{ei}$ | PMNS first row: $\lvert U_{e1}\rvert^2=c_{12}^2c_{13}^2$, $\lvert U_{e2}\rvert^2=s_{12}^2c_{13}^2$, $\lvert U_{e3}\rvert^2=s_{13}^2$, with $c_{ij}=\cos\theta_{ij}$, $s_{ij}=\sin\theta_{ij}$ | dimensionless |
| $\theta_{12},\theta_{13}$ | mixing angles; $s_{12}^2\approx0.31$, $s_{13}^2\approx0.022$ | rad |
| $\Delta m^2_{ij}=m_i^2-m_j^2$ | mass-squared differences | eV$^2$ |
| $L$, $E$ | baseline, energy; practically $\Delta_{ij}=1.267\,\Delta m^2_{ij}[\text{eV}^2]L[\text{m}]/E[\text{MeV}]$ | eV$^{-1}$, eV |

This is the beating of three modes recorded at one station. At JUNO's 52.5 km and 4 MeV, $\Delta_{21}=1.25$ (the slow solar dip) and $\Delta_{31}=42$ rad (an 8 per cent ripple). The ripple sums oscillations at $\Delta_{31}$ and $\Delta_{32}=\Delta_{31}-\Delta_{21}$ with weights $c_{12}^2\approx0.69$ and $s_{12}^2\approx0.31$. In NO the larger weight goes with the higher frequency, in IO with the lower; matching the two at one energy leaves a relative phase drift of order $\Delta_{21}\sim1$ across the spectrum. If $\Delta m^2_{21}$ vanished the orderings would be indistinguishable (script 02 checks this). The fringe period at 4 MeV is $\pi/\Delta_{31}=7.5$ per cent of $E$, hence JUNO's 3 per cent/$\sqrt{E/\text{MeV}}$ resolution requirement; after smearing, the NO and IO spectra differ by at most 2.8 per cent of the peak (script 02, panel (a)).

**Status, December 2026.** JUNO (20 kt liquid scintillator, southern China) began data taking in August 2025. Its first paper (Nature, June 2026) measured $\theta_{12}$ and $\Delta m^2_{21}$; it has reported no ordering result. Global fits including its first data prefer NO mildly, with $p=2$–2.6 per cent for IO (Gonzalez-Garcia et al., arXiv:2601.09791). JUNO alone is designed to reach about $3\sigma$ in roughly six years, sooner combined with accelerator data. The first joint T2K–NOvA analysis (Nature 646, 818, 2025) found no strong ordering preference and data closest to $\delta_{\rm CP}=-\pi/2$; the $3\sigma$ interval includes CP conservation for NO ($[-1.38\pi,0.30\pi]$) but excludes it for IO ($[-0.92\pi,-0.04\pi]$). Hyper-Kamiokande (start around 2028) and DUNE (beam early 2030s) are designed to settle both.

### 3.2 Neutrinoless double-beta decay

If neutrinos are Majorana particles, $(A,Z)\to(A,Z+2)+2e^-$ proceeds through virtual neutrino exchange with amplitude proportional to

$$
m_{\beta\beta}=\Big\lvert c_{12}^2c_{13}^2m_1+s_{12}^2c_{13}^2m_2e^{i\alpha}+s_{13}^2m_3e^{i\beta}\Big\rvert ,
\tag{3.2}
$$

**Symbols**

- $m_{\beta\beta}$: effective Majorana mass (eV); $m_i$: neutrino masses (eV); $\alpha,\beta$: unknown Majorana-phase combinations (rad).

and half-life

$$
\left(T^{0\nu}_{1/2}\right)^{-1}=G^{0\nu}\,g_A^4\,\lvert M^{0\nu}\rvert^2\left(\frac{m_{\beta\beta}}{m_e}\right)^2 ,
\tag{3.3}
$$

**Symbols**

- $T^{0\nu}_{1/2}$: half-life (yr); $G^{0\nu}$: phase-space factor, $1.458\times10^{-14}$ yr$^{-1}$ for $^{136}$Xe (Kotila and Iachello 2012); $g_A\approx1.27$: nucleon axial coupling; $M^{0\nu}$: nuclear matrix element, 1.1 to 4.8 for $^{136}$Xe depending on the many-body method (dimensionless).

The structure is a Born-approximation rate: coupling squared, phase space, overlap. The overlap is the weak point; the factor-of-four spread in $M^{0\nu}$ is a factor of 19 in rate. In IO with $m_3\to0$, (3.2) lies between $c_{13}^2\sqrt{\lvert\Delta m^2_{31}\rvert}\lvert\cos2\theta_{12}\rvert$ and $c_{13}^2\sqrt{\lvert\Delta m^2_{31}\rvert}$, 18 to 48 meV; in NO it can cancel to zero for lightest masses of a few meV (script 02, panel (b)).

**Status.** No signal. KamLAND-Zen: $T_{1/2}(^{136}\text{Xe})>3.8\times10^{26}$ yr (90 % CL; Phys. Rev. Lett. 135, 262501, 2025), so $m_{\beta\beta}<28$–122 meV (reproduced by script 02). For $^{76}$Ge, LEGEND-200 combined with GERDA and the Majorana Demonstrator gives $1.9\times10^{26}$ yr (2025). Tonne-scale successors (LEGEND-1000, nEXO, CUPID, KamLAND2-Zen) aim near $10^{28}$ yr, enough for the IO band (Worked example 4).

### 3.3 The muon magnetic moment

Fermilab's final result combined with Brookhaven's, $a_\mu^{\rm exp}=116\,592\,071.5(14.5)\times10^{-11}$, agrees with the 2025 Theory Initiative prediction $116\,592\,033(62)\times10^{-11}$ at $0.6\sigma$; against the 2020 prediction, $116\,591\,810(43)\times10^{-11}$, the same number would be $5.8\sigma$ off (script 01). The change came from lattice-QCD hadronic vacuum polarisation, and the open problem is the inconsistency of $e^+e^-\to\pi^+\pi^-$ data sets (CMD-3, 2023, against earlier ones). MUonE (CERN) and J-PARC E34 will provide independent checks ([Module 21](../21-qed/README.md), Section 14.2).

### 3.4 The Higgs self-coupling

The shape of the Higgs potential, which governs the electroweak phase transition, is unmeasured. With $\phi=(0,(v+h)/\sqrt2)^T$ in $V=-\mu^2\phi^\dagger\phi+\lambda(\phi^\dagger\phi)^2$ and $v^2=\mu^2/\lambda$,

$$
V=\text{const}+\lambda v^2h^2+\lambda v\,h^3+\frac{\lambda}{4}h^4,
\qquad m_h^2=2\lambda v^2,\qquad
\lambda_3\equiv\lambda v=\frac{m_h^2}{2v}=31.8\ \text{GeV}.
\tag{3.4}
$$

**Symbols**

- $\phi$: Higgs doublet; $h$: Higgs field (mass dimension 1); $\mu^2$, $\lambda$: potential parameters (mass dimension 2, 0); $v=246.2$ GeV; $m_h=125.2$ GeV.
- $\lambda_3$: cubic coefficient (mass dimension 1); $\kappa_\lambda=\lambda_3/\lambda_3^{\rm SM}$.

Given $m_h$ and $v$, (3.4) leaves the Standard Model no freedom, so $\lambda_3$ tests the quartic form of the potential; a strongly first-order transition, needed for electroweak baryogenesis, typically requires $\kappa_\lambda$ to differ from 1 by tens of per cent. It is measured in Higgs-pair production, where a top box and a $\lambda_3$ triangle interfere destructively, leaving about 31 fb at 13 TeV: 4300 pairs in 140 fb$^{-1}$, of which 11 decay to $b\bar b\gamma\gamma$ ($2\times0.58\times0.0023$) before cuts. **Status:** the first ATLAS–CMS Run 2 combination (arXiv:2602.23991, 2026) gives $-0.71<\kappa_\lambda<6.1$ (95 % CL); pair production is unobserved. The high-luminosity LHC (Run 4 from June 2030, after the shutdown that began in July 2026) was projected in 2025 to observe pair production (about $7\sigma$ combining ATLAS and CMS at 3 ab$^{-1}$, under assumed improvements in systematics; arXiv:2504.00672) and to measure $\kappa_\lambda$ to about 30 per cent; a 100 TeV collider would reach a few per cent.

### 3.5 Future colliders and other open questions

| Project | Physics | Status, December 2026 |
|---|---|---|
| HL-LHC, $pp$ 14 TeV | per-cent Higgs couplings, HH, searches | approved; Run 4 from June 2030 |
| FCC-ee, 91 km $e^+e^-$ ring, 88–365 GeV | $Z$, $W$, Higgs, top factory | feasibility study March 2025; the European Strategy update adopted by CERN Council on 22 May 2026 names it the preferred next collider; construction decision targeted for about 2028; funding unresolved |
| FCC-hh, about 85–100 TeV $pp$ | direct reach of tens of TeV | long-term, same tunnel |
| CEPC, China, 100 km $e^+e^-$ | Higgs, $Z$ factory | not in the 15th Five-Year Plan (2026–30); proponents plan resubmission for 2030 if FCC is not approved |
| Linear colliders (ILC, CLIC) | Higgs factory, upgradable | mature designs, not approved |
| Muon collider, 3–10 TeV | compact multi-TeV lepton collider | R&D recommended by the 2023 US P5 report |

Other open questions: strong CP ($\lvert\bar\theta\rvert<10^{-10}$, the axion's motivation, Section 4.4); proton decay (Hyper-Kamiokande aims towards $10^{35}$ yr); the lepton-universality anomalies in $B$ decays disappeared on LHCb's 2022 reanalysis; KM3NeT's event of about 220 PeV (Nature, 2025) is in mild tension with IceCube's non-observation of comparable events.

## 4. Cosmology

Natural units, with $c$ kept where distances are in Mpc. Background: [Modules 19](../19-free-quantum-fields/README.md) and [28](../28-curved-spacetime-holography/README.md).

### 4.1 Measuring the expansion

Six-parameter $\Lambda$CDM fits the cosmic microwave background (CMB) at cosmic-variance precision. The expansion follows

$$
H^2(z)=H_0^2\left[\Omega_r(1+z)^4+\Omega_m(1+z)^3+\Omega_{\rm DE}\,f_{\rm DE}(z)\right],
\qquad D_M=c\int_0^z\frac{dz'}{H(z')},\quad D_H=\frac{c}{H(z)} ,
\tag{4.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $H(z)$, $H_0$ | expansion rate at redshift $z$ and today; $h=H_0/100$ | km s$^{-1}$ Mpc$^{-1}$ |
| $\Omega_r,\Omega_m,\Omega_{\rm DE}$ | present density parameters (sum 1 for a flat universe) | dimensionless |
| $f_{\rm DE}(z)$ | dark-energy density relative to today (1 for $\Lambda$) | dimensionless |
| $D_M$, $D_H$ | transverse comoving and Hubble distances | Mpc |

Baryon acoustic oscillations (BAO) give the ratios

$$
\frac{D_M(z)}{r_d},\qquad \frac{D_H(z)}{r_d}=\frac{c}{H(z)\,r_d} ,
\tag{4.2}
$$

**Symbols**

- $r_d=\int_{z_d}^\infty c_s\,dz/H$: sound horizon at the drag epoch $z_d\approx1060$, about 147 Mpc in $\Lambda$CDM; $c_s$: sound speed of the photon–baryon fluid.

so through (4.1) BAO measure $\Omega_m$ and $H_0r_d$, not $H_0$. Calibrating $r_d$ needs the CMB or big-bang nucleosynthesis (BBN). In seismic terms: BAO and the CMB measure travel-time ratios against a ruler set by a wave speed in the early plasma; the distance ladder measures absolute distance.

### 4.2 Dark energy and DESI

With $d\ln\rho/d\ln a=-3(1+w)$ and the CPL form $w(a)=w_0+w_a(1-a)$ (Chevallier and Polarski 2001; Linder 2003),

$$
f_{\rm DE}(a)=a^{-3(1+w_0+w_a)}\,e^{-3w_a(1-a)},\qquad a=\frac{1}{1+z} ,
\tag{4.3}
$$

**Symbols**

- $w_0$, $w_a$: equation of state today and its slope in $a$ ($\Lambda$: $-1$, 0); $a$: scale factor (dimensionless).

**Status.** DESI Data Release 2 (March 2025, arXiv:2503.14738), BAO from over 14 million galaxies and quasars: $\Lambda$CDM fits BAO alone, with $\Omega_m=0.2975\pm0.0086$, $2.3\sigma$ from the CMB value. In $w_0w_a$, DESI + CMB prefer $w_0>-1$, $w_a<0$ at $3.1\sigma$; adding supernovae gives $2.8\sigma$ (Pantheon+), $3.8\sigma$ (Union3) or $4.2\sigma$ (DES 5-year), with $w_0=-0.752\pm0.057$, $w_a=-0.86^{+0.23}_{-0.20}$ in the last case. By (4.3) dark energy would have been phantom ($w<-1$) before $z\approx0.41$ and weakening since (script 02, panel (c)); at fixed $\Omega_m$ and $H_0$ the expansion history differs from $\Lambda$CDM by at most 3 per cent.

Reading it: the significance depends on the supernova sample, whose low-redshift calibration has been questioned, and the Dark Energy Survey's final analysis (January 2026) found only weak preference; a single quintessence field cannot cross $w=-1$; CPL is a parametrisation constrained mainly near $z\approx0.3$–0.5. Neutrino mass is entangled with it: in $\Lambda$CDM, $\sum m_\nu<0.064$ eV (95 %), between the oscillation minima of 0.059 eV (NO) and 0.099 eV (IO); in $w_0w_a$, $<0.16$ eV. Classification: **evidence**. DESI completed its five-year survey in 2026, with results expected in 2027; Euclid and the Rubin Observatory will test it independently.

### 4.3 The Hubble tension

| Method | $H_0$ (km s$^{-1}$ Mpc$^{-1}$) | Source |
|---|---|---|
| CMB, Planck, $\Lambda$CDM | $67.36\pm0.54$ | Planck 2018 |
| CMB, SPT-3G D1, $\Lambda$CDM | $66.66\pm0.60$ | arXiv:2506.20707 (2025) |
| DESI DR2 BAO + BBN + $\theta_*$ | $68.45\pm0.47$ | DESI (2025) |
| Red giants (TRGB), HST + JWST | $70.39\pm1.22\pm1.33\pm0.70$ | Freedman et al., ApJ (2025) |
| Cepheids + supernovae (SH0ES) | $73.04\pm1.04$ | Riess et al., ApJL 934, L7 (2022) |
| Local Distance Network consensus | $73.50\pm0.81$ | H0DN, A&A 708 (2026) |

By (1.4) the consensus local value is $6.3\sigma$ from Planck (H0DN quotes $7.1\sigma$ against a CMB combination); the TRGB value is $1.5\sigma$ from each side, and its difference from SH0ES has been attributed largely to sample selection. Since by (4.2) BAO + BBN fix $H_0r_d$, a local $H_0$ requires $r_d$ 8 per cent smaller, that is new physics before recombination such as early dark energy, which high-multipole CMB data from ACT and SPT increasingly constrain; the alternatives are late-time physics (constrained by BAO and supernovae) or an unidentified ladder systematic. Status: a tension of more than $5\sigma$ between methods, origin open (Worked example 1).

### 4.4 Dark matter

$\Omega_ch^2=0.120$ is required by CMB peak heights, lensing, cluster dynamics and structure growth; no Standard Model particle qualifies. **WIMPs**: the rate per nucleus is $n_\chi\sigma_A\langle v\rangle$, with $n_\chi=\rho_\chi/m_\chi$, $\rho_\chi\approx0.3$ GeV cm$^{-3}$, $\langle v\rangle\sim300$ km/s, and for spin-independent coupling $\sigma_A=\sigma_nA^2(\mu_A/\mu_n)^2$ (coherent, $\mu$ the reduced masses): about one event per tonne-year in xenon at the current limit (Problem 6). LZ excludes $2.2\times10^{-48}$ cm$^2$ at 40 GeV from 4.2 tonne-years (Phys. Rev. Lett. 135, 011802, 2025); its December 2025 analysis of 417 live days extended below 9 GeV and detected solar $^8$B neutrinos by coherent scattering, the edge of the *neutrino fog* beyond which counting cannot separate WIMPs from neutrinos. **Axions**: the QCD axion (solving strong CP) at roughly 1–100 $\mu$eV converts to photons of frequency $m_ac^2/h=241.8$ MHz per $\mu$eV in a magnetised cavity; ADMX now covers 1.10–1.31 GHz at QCD-axion sensitivity (Phys. Rev. Lett. 135, 191001, 2025), using quantum-limited amplifiers. Other candidates span 90 orders of magnitude in mass, from ultralight fields searched by clocks (Section 8) to primordial black holes; modified gravity without dark matter struggles with the CMB peaks.

### 4.5 Inflation

Inflation explains flatness, horizon-scale correlations and near-scale-invariant fluctuations as stretched quantum zero-point fluctuations. Tensor (metric) fluctuations have $\Delta_t^2=2H^2/(\pi^2M_{\rm Pl}^2)$ with $H^2=V/3M_{\rm Pl}^2$, so with $r=\Delta_t^2/A_s$:

$$
V^{1/4}=\left(\frac{3\pi^2}{2}A_s\,r\right)^{1/4}M_{\rm Pl}
=1.41\times10^{16}\ \text{GeV}\left(\frac{r}{0.036}\right)^{1/4} ,
\tag{4.4}
$$

**Symbols**

- $V$: inflaton potential energy density (mass dimension 4); $H$: Hubble rate during inflation (mass dimension 1).
- $r$: tensor-to-scalar ratio; $A_s\approx2.1\times10^{-9}$, $n_s$: scalar amplitude and spectral index; $\Delta_t^2$: tensor power (dimensionless).
- $M_{\rm Pl}=(8\pi G)^{-1/2}=2.435\times10^{18}$ GeV: reduced Planck mass.

Detecting $r$ would fix the energy scale of inflation and, in most readings, show that the metric has quantum fluctuations. **Status:** $r<0.036$ (95 %, BICEP/Keck with Planck, 2021); $n_s=0.965\pm0.004$ (Planck), shifted to about $0.974\pm0.003$ by ACT's 2025 data combined with Planck and DESI, a **hint** that pressures plateau models such as Starobinsky's. The Simons Observatory (commissioning) and LiteBIRD target $r\sim10^{-3}$, $V^{1/4}\approx6\times10^{15}$ GeV.

### 4.6 The cosmological constant problem

With $\Omega_\Lambda=0.685$, $H_0=67.4$,

$$
\rho_\Lambda=\Omega_\Lambda\frac{3H_0^2}{8\pi G}=5.3\times10^{-10}\ \text{J m}^{-3}=(2.24\ \text{meV})^4 ,
\tag{4.5}
$$

**Symbols**

- $\rho_\Lambda$: vacuum energy density (J m$^{-3}$, or mass dimension 4 via $(\hbar c)^3$); $\Omega_\Lambda$: its density parameter.

whereas zero-point energy up to a cutoff $\Lambda_{\rm UV}$ is about $\Lambda_{\rm UV}^4/16\pi^2$ ([Module 19](../19-free-quantum-fields/README.md)): $10^{120}$ times too large for the reduced Planck mass, $10^{56}$ for 1 TeV, and $10^{31}$ even for the electron loop alone. This is a failure of naturalness, not of data ([Module 22](../22-renormalization-eft/README.md), Section 7). Responses held by serious people: a tuned or anthropically selected parameter (Weinberg's 1987 argument predicted a small positive value); gravity decoupled from vacuum energy (unimodular gravity, sequestering); or dynamical dark energy with a true vacuum energy of zero, revived by DESI. None is accepted.

## 5. Quantum gravity

**Theory.** Quantised general relativity works as an effective field theory: $G$ has mass dimension $-2$, so loops are suppressed by $E^2/M_{\rm Pl}^2$ ([Module 22](../22-renormalization-eft/README.md), Section 8). The leading quantum correction to the Newtonian potential is a relative term $\tfrac{41}{10\pi}G\hbar/(r^2c^3)$ (Bjerrum-Bohr, Donoghue and Holstein 2003), $3\times10^{-70}$ at 1 m. The theory fails in the ultraviolet and says nothing about black-hole interiors, information loss or the initial singularity. String theory with holography is the most developed completion, with structural successes (black-hole entropy counting, Ryu–Takayanagi, island computations of a unitary Page curve since 2019; [Module 28](../28-curved-spacetime-holography/README.md)) but no confirmed experimental prediction and an unclear relation to a de Sitter universe. Loop quantum gravity, asymptotic safety, causal sets and dynamical triangulations are the main alternatives. Most practitioners believe black-hole evaporation preserves information; almost everything else, including whether gravity must be quantised, is open.

**Table-top tests.** Bose et al. and Marletto and Vedral (Phys. Rev. Lett. 119, 240401 and 240402, 2017) proposed placing two masses $m$ in spatial superpositions coupled only by gravity. Each branch pair acquires a phase $Gm^2\tau/(\hbar d_{ij})$; branch-dependent phases entangle the masses, which local operations and classical communication cannot do, so a classical field could not. The phase is

$$
\Delta\phi\sim\frac{Gm^2\tau}{\hbar\,d}=0.79\ \text{rad}\quad(m=10^{-14}\ \text{kg},\ \tau=2.5\ \text{s},\ d=200\ \mu\text{m}),
\tag{5.1}
$$

**Symbols**

- $m$: mass of each particle (kg); $\tau$: interaction time (s); $d$: closest separation (m); $\Delta\phi$: entangling phase (rad). SI units here.

The obstacle is coherence: a micron-sized diamond must hold a 100 $\mu$m superposition for seconds, with collisions, blackbody radiation and Casimir forces suppressed. The heaviest objects interfered so far are molecules of about 25 000 u ($4\times10^{-23}$ kg; Fein et al., Nature Physics 15, 1242, 2019), nine orders of magnitude short. Steps taken: the gravity of a 90 mg sphere measured (Westphal et al., Nature 591, 225, 2021); a 0.4 mg levitated superconducting particle coupled gravitationally to a kilogram source (Fuchs et al., Science Advances, 2024); the gravitational Aharonov–Bohm phase seen in an atom interferometer (Overstreet et al., Science 375, 226, 2022); levitated nanoparticles cooled to the ground state (Delić et al., Science 367, 892, 2020). What a positive result would prove is itself debated. The parameter-free Diósi–Penrose collapse model is excluded by the absence of its predicted radiation (Donadi et al., Nature Physics 17, 74, 2021; [Module 29](../29-foundations-interpretations/README.md)). Astrophysics adds bounds: photons from GRB 090510 place linear Lorentz-violating effects above the Planck energy (Abdo et al., Nature 462, 331, 2009).

## 6. Quantum matter

Details and references are in [Module 25](../25-many-body/README.md), Section 11, and [Module 26](../26-topological-phases/README.md), Section 11.

**Moiré systems and fractional Chern insulators.** The fractional quantum anomalous Hall effect (fractional quantum Hall without a magnetic field) in twisted MoTe$_2$ (2023) is **established** by optical, thermodynamic and transport probes in several laboratories; in rhombohedral pentalayer graphene (2024) the phase diagram is still contested. Superconductivity has been reported in twisted WSe$_2$ (two groups, Nature, 2025) and in rhombohedral graphene, including proposed chiral and field-enhanced states (2025–26). Whether any moiré system hosts non-abelian anyons is open.

**Unconventional superconductors.** The ambient-pressure record, about 133–135 K in HgBa$_2$Ca$_2$Cu$_3$O$_8$, dates from 1993; a 151 K pressure-quench result (Chu–Deng group, PNAS, 2026) is a **claim**, unreproduced and without demonstrated zero resistance according to secondary reports. Nickelates are **established**: La$_3$Ni$_2$O$_7$ near 80 K at 14–44 GPa (2023), strained films near 40 K at ambient pressure (2025). Hydrides near 200–250 K at megabar pressures are reproduced in transport, with magnetic evidence still debated. The cuprate pairing mechanism is not established.

**Claims and retractions.** Room-temperature superconductivity in carbonaceous sulfur hydride (Nature 2020) and in N-doped lutetium hydride (Nature 2023): retracted. LK-99 (2023): a Cu$_2$S impurity transition. Quantised Majorana conductance (Nature 2018): retracted 2021. Microsoft's 2025 parity-measurement paper (Nature) carried an editorial note that it does not establish Majorana modes; no topological qubit was independently confirmed by the end of 2026. The common pattern: one group, one probe, unavailable raw data. For superconductivity the minimum is zero resistance, flux expulsion on field cooling, a thermodynamic signature at $T_c$, and an independent replication.

## 7. Quantum computing

[Module 16](../16-quantum-computation/README.md), Sections 11 and 12, gives the dated record: below-threshold surface codes (Google Willow, 2024, $\Lambda=2.14$), tens of logical qubits on atoms and ions, colour-code suppression near 10 per distance step on Quantinuum Helios (2026 preprint), sampling advantages without known use, and RSA-2048 resource estimates falling from $10^9$ to under $10^6$ physical qubits (2012–2025). The governing scaling is

$$
\varepsilon_L(d)\approx A\left(\frac{p}{p_{\rm th}}\right)^{(d+1)/2}=\varepsilon_L(d_0)\,\Lambda^{-(d-d_0)/2},
\qquad n_{\rm phys}\approx2d^2 ,
\tag{7.1}
$$

**Symbols**

- $\varepsilon_L$: logical error per cycle; $p$, $p_{\rm th}\approx1\%$: physical error and threshold; $A\sim0.1$; $d$: code distance; $\Lambda=p_{\rm th}/p$: suppression per step of two in $d$; $n_{\rm phys}$: physical qubits per surface-code logical qubit (all dimensionless).

By (7.1), from $\varepsilon_L=1.4\times10^{-3}$ at $d=7$ with $\Lambda=2.14$, reaching $10^{-12}$ needs $d\approx63$, about 8000 physical qubits per logical one; with $\Lambda=10$, $d\approx25$ and about 1300. Lower physical error is worth more than more qubits. Roadmaps (company statements): IBM Starling, 200 logical qubits and $10^8$ operations, 2029; Quantinuum Apollo, fault tolerant, 2029; Google's next milestone, a long-lived logical qubit. Not demonstrated: logical error rates of $10^{-10}$, fault-tolerant computation beyond classical simulation, or Shor factoring beyond 21. No quantum speed-up is known for seismic imaging or inversion of classical data (Module 16, Section 8.3).

## 8. Precision measurement

SI units from here on.

### 8.1 Optical clocks and the redefinition of the second

Caesium fountains realise the SI second at about $10^{-16}$; optical clocks reach $5.5\times10^{-19}$ (Al$^+$, NIST, 2025) and $8\times10^{-19}$ (Sr, JILA, 2024), and ratios between species have been measured below $10^{-17}$ (Boulder Atomic Clock Optical Network, Nature 591, 564, 2021). The international roadmap requires several clocks of a chosen species near $2\times10^{-18}$, consistent inter-species ratios, adequate comparison links and optical contributions to International Atomic Time; the options are a single transition, a weighted ensemble, or fixing another constant. The 28th General Conference on Weights and Measures (Versailles, 13–15 October 2026) had a draft resolution on continued work, with the redefinition decision kept for 2030; the adopted text was not checked for this module. Intercontinental comparison is the bottleneck (Section 9.4).

### 8.2 The thorium-229 nuclear clock

$^{229}$Th has an isomer 8.4 eV above the ground state, reachable by laser. The nucleus is shielded from stray fields and can be probed at $10^{18}$ per cm$^3$ in a crystal. Because the isomer energy is a small difference of large Coulomb and nuclear energies, it should respond strongly to the fine-structure constant:

$$
\frac{\delta\nu}{\nu}=K\,\frac{\delta\alpha}{\alpha} ,
\tag{8.1}
$$

**Symbols**

- $\nu$: transition frequency (Hz); $\alpha$: fine-structure constant; $K$: sensitivity coefficient (dimensionless), from about 0.01 (Al$^+$) to 6 (Yb$^+$ octupole) for atomic clocks and estimated at $10^3$ to $10^4$ for thorium, still uncertain.

The atomic-clock bound is $\dot\alpha/\alpha=(1.0\pm1.1)\times10^{-18}$ yr$^{-1}$ (Lange et al., Phys. Rev. Lett. 126, 011102, 2021).

**Status.** In 2024 the transition was laser-excited by PTB/TU Wien (Tiedau et al., Phys. Rev. Lett. 132, 182501), UCLA (Elwell et al., Nature) and JILA (Zhang et al., Nature 633, 63), the last measuring $2\,020\,407\,384\,335(2)$ kHz against strontium: 8.35573 eV, 148.382 nm (script 02). In October 2026 PTB–TU Wien and a Tsinghua-led team reported (Nature) the first operating nuclear clocks, continuous-wave lasers at 148 nm locked to $^{229}$Th in CaF$_2$, with instabilities of $3\times10^{-12}/\sqrt{\tau/\text{s}}$ and $5\times10^{-13}/\sqrt{\tau/\text{s}}$ and crystal-limited linewidths of tens of kHz. A strontium clock is near $10^{-16}/\sqrt{\tau/\text{s}}$ (Worked example 3). A trapped-ion thorium clock, free of crystal effects, is not yet demonstrated.

### 8.3 Atom interferometers and gravitational-wave detectors

Atom interferometers measure $\alpha$ (Section 2), the equivalence principle with quantum masses, and $G$ (Rosi et al., Nature 510, 518, 2014). $G$ is the worst-known constant: CODATA's $6.67430(15)\times10^{-11}$ m$^3$ kg$^{-1}$ s$^{-2}$ (22 ppm) hides measurements that disagree by several standard errors. Long-baseline instruments (MAGIS-100 at Fermilab, AION, MIGA, ZAIGA) target ultralight dark matter and the 0.1–10 Hz gravitational-wave band.

LIGO measures strains near $10^{-21}$, $4\times10^{-18}$ m in a 4 km arm, with frequency-dependent squeezing ([Module 17](../17-quantum-metrology-sensing/README.md), Section 4). The fourth LIGO–Virgo–KAGRA run ended on 18 November 2025 with about 250 public candidates, more than all earlier runs; its loudest event, GW250114 (signal-to-noise near 80), confirmed Hawking's area theorem. The fifth run was planned, as of 2026, for no earlier than 2028. ESA adopted LISA in January 2024 for launch around 2035; the Einstein Telescope expects a site decision in 2027; pulsar timing arrays reported evidence for a nanohertz background in 2023. The site studies for third-generation detectors are among the most detailed characterisations of quiet underground sites, and Newtonian noise from seismic density fluctuations is one of their design limits.

## 9. Quantum sensing in geoscience

[Module 17](../17-quantum-metrology-sensing/README.md) derived the instruments. Here: where each stands in December 2026, and the forward models needed to plan with it.

### 9.1 The landscape

![Sensitivity landscape for gravity sensors](figures/gravity_sensor_landscape.png)

*Figure (script 03). (a) Model Allan deviations of five classes of gravimeter, with the amplitudes and time scales of geophysical signals. (b) Peak signal-to-noise, for a $10^7$ kg mass deficit, of a field atom gravimeter (quiet and noisy site) and a field atom gradiometer, against depth.*

A superconducting gravimeter is the quietest from seconds to weeks but drifts and is not portable; a spring meter is portable but drifts within hours. The field atom gravimeter is noisier at short times but has no drift and no calibration, reaching 1 $\mu$Gal in about an hour and staying there. Its niche is long absolute series (volcanoes, groundwater, subsidence, glacial isostatic adjustment) and surveys without base-station loops.

### 9.2 Field atom gravimeters and gradiometers

A sphere of anomalous mass $M$ at depth $z_0$ acts outside itself as a point mass:

$$
\Delta g(x,y)=\frac{GMz_0}{\left[(x-x_0)^2+(y-y_0)^2+z_0^2\right]^{3/2}},\qquad
x_{1/2}=z_0\sqrt{2^{2/3}-1}=0.766\,z_0 ,
\tag{9.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\Delta g$ | vertical anomaly, positive down | m s$^{-2}$ ($\mu$Gal) |
| $M=\tfrac43\pi a^3\Delta\rho$ | anomalous mass, radius $a$, density contrast $\Delta\rho$ | kg |
| $x_0,y_0,z_0$ | position and depth of the centre | m |
| $x_{1/2}$ | half-width at half maximum | m |

An air-filled cavity of radius 10 m at 40 m in limestone ($\Delta\rho=-2400$ kg m$^{-3}$) has $M=-1.0\times10^7$ kg and a peak of $-41\ \mu$Gal. The peak vertical gradient is $\Gamma_{zz}=2GM/z_0^3$, so a gravimeter with per-station noise $n_g$ and a gradiometer with $n_\Gamma$ give equal peak signal-to-noise at

$$
z^*=\frac{2n_g}{n_\Gamma} ,
\tag{9.2}
$$

**Symbols**

- $\Gamma_{zz}$: vertical gradient (s$^{-2}$, quoted in E); $n_g$ (m s$^{-2}$), $n_\Gamma$ (s$^{-2}$): per-station noise; $z^*$: crossover depth (m).

and the gradiometer wins only above it. With 50 $\mu$Gal/$\sqrt{\text{Hz}}$ for a field atom gravimeter and 466 E/$\sqrt{\text{Hz}}$ for the Birmingham atom gradiometer, $z^*=2.1$ m. The gradiometer's advantage is rejection of vibration: at a site ten times noisier, $z^*=21$ m. That is why the first field detection of a buried tunnel with a quantum sensor used a gradiometer (Stray et al., Nature 602, 590, 2022).

Integrating (9.1) over the plane, or applying the divergence theorem to the half-space below it (half of the total flux $4\pi GM$ crosses the plane),

$$
\iint\Delta g\,dx\,dy=2\pi GM ,
\tag{9.3}
$$

**Symbols**

- integration over the survey plane (m$^2$); the left side has units m$^3$ s$^{-2}$.

independent of the source's depth and shape: the one model-free result a gravity survey delivers. A survey of half-width $A$ above a point source captures the fraction $1-z_0/\sqrt{A^2+z_0^2}$. For planning, the per-station noise is

$$
\sigma_{\rm st}^2=\frac{\sigma_1^2}{\tau_{\rm occ}}+\left(\gamma_{\rm fa}\sigma_h\right)^2+\sigma_{\rm env}^2 ,
\tag{9.4}
$$

**Symbols**

- $\sigma_{\rm st}$: station noise (m s$^{-2}$); $\sigma_1$: instrument white noise at the site (m s$^{-2}/\sqrt{\text{Hz}}$); $\tau_{\rm occ}$: occupation time (s); $\gamma_{\rm fa}=3.086\times10^{-6}$ s$^{-2}$: free-air gradient; $\sigma_h$: height error (m); $\sigma_{\rm env}$: residual of tidal, atmospheric and hydrological corrections (m s$^{-2}$).

A spring meter adds residual drift between base ties; an atom gravimeter does not. With 5 minutes per station, 1 mm and 1 $\mu$Gal, $\sigma_{\rm st}=3.1\ \mu$Gal: the cavity peaks at 13 times the noise (script 04, Worked example 2).

**Status.** Exail's AQG (formerly Muquans) is the commercial field atom gravimeter. Published field work: a four-month series 2.5 km from Etna's summit (Antoni-Micollier et al., Geophys. Res. Lett., 2022); absolute marine and airborne gravimetry with cold atoms (Bidel et al., Nature Communications 9, 627, 2018; J. Geodesy 94, 20, 2020); the Birmingham tunnel. Later items are industry reports or preprints: instruments delivered for volcano monitoring on Tenerife (December 2025), a 24 km$^2$ Singapore survey using an atom gravimeter as daily absolute reference for spring meters (arXiv:2602.10557), groundwater monitoring near Berlin (EGU 2026). The absence of drift is demonstrated in the field; no geophysical discovery yet depends on it; the hybrid pattern, atoms anchoring cheaper meters, is the likely mode of use.

### 9.3 Cold-atom gravimetry from space

At orbital altitude $h$ the degree-$\ell$ part of the anomaly (half-wavelength about $20\,000/\ell$ km) is attenuated by

$$
\frac{\Delta g_\ell(R+h)}{\Delta g_\ell(R)}=\left(\frac{R}{R+h}\right)^{\ell+2} ,
\tag{9.5}
$$

**Symbols**

- $R=6371$ km; $h$: altitude (km); $\ell$: spherical-harmonic degree; $\Delta g_\ell$: degree-$\ell$ anomaly.

the spherical form of $e^{-kh}$. By (9.5), at 490 km a 200 km feature ($\ell=100$) is reduced by $5\times10^{-4}$, at 250 km by $2\times10^{-2}$; gradiometers gain a further factor of order $\ell/R$, hence GOCE's low-orbit gradiometer. Electrostatic accelerometers have low-frequency noise and uncertain scale factors; cold atoms offer an absolute scale and a flat spectrum (Module 17, Section 6.3).

**Status.** GRACE-FO (since 2018) continues GRACE's record of ice, groundwater and ocean mass. GRACE-C is scheduled for December 2028 and ESA's Next Generation Gravity Mission for 2032, together the MAGIC constellation. No cold-atom sensor has yet measured Earth's gravity from orbit. ESA's CARIOQA quantum accelerometer pathfinder entered Phase B in October 2025, launch planned around 2030; JPL's Quantum Gravity Gradiometer Pathfinder is in development (Stray et al., EPJ Quantum Technology, 2025) without an announced launch date. Cold atoms have operated in orbit (Cold Atom Laboratory on the ISS since 2018; an interferometer on the China Space Station since 2022); rotation compensation and picokelvin clouds remain hard.

### 9.4 Clock networks for geodesy

$10^{-18}$ in fractional frequency is 9.2 mm of height (Module 17, eq. 8.3). A clock comparison is independent of distance; levelling's random error grows as $\sqrt L$. With levelling error $\sigma_{\rm lev}$ per root kilometre and clock height error $\sigma_c$, clocks win beyond

$$
L^*=\left(\frac{\sigma_c}{\sigma_{\rm lev}}\right)^2 ,
\tag{9.6}
$$

**Symbols**

- $\sigma_{\rm lev}$: levelling error, about $10^{-3}$ m km$^{-1/2}$; $\sigma_c$: clock height error (m); $L^*$: crossover distance (km).

100 km for 1 cm clocks, 1 km for 1 mm clocks; more in practice, since levelling has systematic errors and cannot cross water. **Status:** seven optical clocks at INRiM, LNE-OP, NPL and PTB were compared over European fibre (Phys. Rev. Research, September 2026); a 2026 preprint reports a Yb/Sr comparison at $2\times10^{-18}$ over 1350 km. ACES reached the ISS on 21 April 2025; its caesium clock PHARAO completed commissioning in June 2026, but its hydrogen maser did not respond after launch (CNES). Its microwave link was designed for $10^{-16}$-level intercontinental comparisons, two orders short of optical clocks. Clock geodesy is regional and fibre-bound until optical free-space links mature.

### 9.5 NV-diamond microscopy for palaeomagnetism

For a dipole of moment $m$ normal to the NV layer at standoff $d$,

$$
B_{\rm peak}=\frac{\mu_0m}{2\pi d^3} ,
\tag{9.7}
$$

**Symbols**

- $m$: magnetic moment (A m$^2$); $d$: standoff (m); $\mu_0$: vacuum permeability; $B_{\rm peak}$: on-axis field (T).

With 0.4 $\mu$T noise per 5 $\mu$m pixel (20 $\mu$T $\mu$m/$\sqrt{\text{Hz}}$ for 100 s), moments of $2.5\times10^{-16}$ A m$^2$ are detectable at 5 $\mu$m, a thousandth of a saturated 1 $\mu$m magnetite grain. The $d^{-3}$ fall-off and non-unique magnetisation inversion are the potential-field problems a geophysicist knows. **Status:** the QDM decides where remanence resides. It localised remanence in Semarkona chondrules, giving a nebular field of $54\pm21\ \mu$T (Fu et al., Science 346, 1089, 2014), and showed magnetite in Jack Hills zircons to be secondary (Tang et al., PNAS 116, 407, 2019), contradicting earlier bulk evidence for a 4.2 Gyr geodynamo (Tarduno et al., Science 349, 521, 2015), which those authors still defend. QDM absolute palaeointensity methods were presented in 2026 conference abstracts.

### 9.6 SQUID and optically pumped magnetometers

A coil of $N$ turns and area $A$ senses $dB/dt$, so with voltage noise $v_n$ its field-equivalent noise is

$$
B_n^{\rm coil}(f)=\frac{v_n}{2\pi f\,NA} ,
\tag{9.8}
$$

**Symbols**

- $v_n$: voltage noise (V/$\sqrt{\text{Hz}}$); $N$: turns; $A$: area (m$^2$); $f$: frequency (Hz); $B_n^{\rm coil}$: equivalent field noise (T/$\sqrt{\text{Hz}}$).

so by (9.8) coil noise rises as $1/f$, while a SQUID's femtotesla noise is flat. Below a crossover of typically tens of hertz the SQUID wins, the band of late-time transient-EM decays from good conductors under conductive cover; SQUID receivers have been used in mineral exploration since the 2000s, and SQUID rock magnetometers are standard palaeomagnetic tools. Cryogenics limits field use. Optically pumped magnetometers are the established quantum sensors of geophysics: caesium and potassium in aeromagnetics for decades, metastable helium on ESA's Swarm, chip-scale cells on drones, and sub-fT spin-exchange-relaxation-free sensors in shielded laboratories. Survey noise is set by heading error, platform and geology, so the trend is arrays and miniaturisation.

### 9.7 Muography

[Module 21](../21-qed/README.md), Section 16, derives muon transmission through rock. If a target changes the column density by $\delta X/X$, the flux changes by $\delta\Phi/\Phi\approx-\gamma\,\delta X/X$ with $\gamma\approx3$–5, and detecting it at significance $Z$ requires $Z^2/(\delta\Phi/\Phi)^2$ muons:

$$
t=\frac{Z^2}{(\gamma\,\delta X/X)^2\,\Phi\,A_{\rm det}\,\Delta\Omega\,\epsilon} ,
\tag{9.9}
$$

**Symbols**

- $t$: exposure (s); $Z$: significance; $\gamma$: logarithmic flux sensitivity (dimensionless); $\Phi$: transmitted flux (m$^{-2}$ s$^{-1}$ sr$^{-1}$); $A_{\rm det}$: detector area (m$^2$); $\Delta\Omega$: target solid angle (sr); $\epsilon$: efficiency.

the $s\ll b$ limit of (1.2). **Status:** established for imaging. ScanPyramids found a large void in Khufu's pyramid (Morishima et al., Nature 552, 386, 2017) and a corridor later confirmed by endoscopy (Procureur et al., Nature Communications 14, 1144, 2023). Sakurajima's conduits have been monitored for years, and in 2026 Unzen's summit lava lobes were found to have mean density 1570 kg m$^{-3}$ (Oláh and colleagues, Geophys. J. Int.). The frontier is time-lapse monitoring and joint inversion with gravity, whose kernels are complementary (volume with $1/r^2$ weight against line integrals).

### 9.8 Neutrinos as probes of the Earth

[Module 24](../24-standard-model/README.md), Section 11: KamLAND and Borexino constrain radiogenic heat to roughly 10–25 TW of the 46 TW surface flow; SNO+ adds a site and JUNO should record several hundred geoneutrinos a year. Core tomography with atmospheric neutrinos needs a decade of exposure (Capstone B).

## 10. On-ramps to research

### 10.1 Reading lists by track

Each list is ordered: a text to learn from, then the reviews that bring it up to date.

- **Field theory and cosmology.** M. D. Schwartz, *Quantum Field Theory and the Standard Model* (Cambridge, 2014), Parts III–V; S. Weinberg, *The Quantum Theory of Fields*, vols 1–2 (Cambridge, 1995–96); C. P. Burgess, *Introduction to Effective Field Theory* (Cambridge, 2020); D. Baumann, *Cosmology* (Cambridge, 2022); S. M. Carroll, *Spacetime and Geometry* (Addison-Wesley, 2004); C. Gattringer and C. B. Lang, *Quantum Chromodynamics on the Lattice* (Springer, 2010). Then the Particle Data Group's annual reviews of neutrino mixing, the Higgs boson, cosmological parameters, dark matter and statistics.
- **Quantum information.** M. A. Nielsen and I. L. Chuang, *Quantum Computation and Quantum Information* (Cambridge, 10th anniversary ed., 2010); J. Watrous, *The Theory of Quantum Information* (Cambridge, 2018); M. M. Wilde, *Quantum Information Theory* (Cambridge, 2nd ed., 2017); J. Preskill's Caltech Ph219 lecture notes. Reviews: B. M. Terhal, Rev. Mod. Phys. 87, 307 (2015); A. G. Fowler et al., Phys. Rev. A 86, 032324 (2012).
- **Quantum matter.** A. Altland and B. Simons, *Condensed Matter Field Theory* (Cambridge, 2nd ed., 2010); P. Coleman, *Introduction to Many-Body Physics* (Cambridge, 2015); S. Sachdev, *Quantum Phase Transitions* (Cambridge, 2nd ed., 2011); B. A. Bernevig and T. L. Hughes, *Topological Insulators and Topological Superconductors* (Princeton, 2013). Reviews: U. Schollwöck, Ann. Phys. 326, 96 (2011) on matrix product states; E. Y. Andrei et al., Nat. Rev. Mater. 6, 201 (2021) on moiré materials.
- **Quantum sensing for geoscience.** C. L. Degen, F. Reinhard and P. Cappellaro, Rev. Mod. Phys. 89, 035002 (2017); K. Bongs et al., Nat. Rev. Phys. 1, 731 (2019); A. D. Ludlow et al., Rev. Mod. Phys. 87, 637 (2015); T. E. Mehlstäubler et al., Rep. Prog. Phys. 81, 064401 (2018) on clocks for geodesy; J. F. Barry et al., Rev. Mod. Phys. 92, 015004 (2020) on NV magnetometry; R. J. Blakely, *Potential Theory in Gravity and Magnetic Applications* (Cambridge, 1995); Y. Li and D. W. Oldenburg, Geophysics 63, 109 (1998) on 3-D gravity inversion.

### 10.2 How to read the frontier literature

Preprints appear on arXiv; INSPIRE (particle physics) and ADS (astronomy, geophysics) track citations, the fastest way to see whether a result has been confirmed or challenged. Read an experimental paper three times: first the abstract and figures; then the systematic-uncertainty table, the blinding statement and the treatment of look-elsewhere effects; then reproduce one headline number from the quantities in the paper, as this module does throughout. For a theory paper, list the assumptions and approximations before reading the conclusions. For any claim, check later versions of the preprint, comments and replies, and whether the data are public.

This module will date. To update it, recheck yearly: the Particle Data Group review, the NuFIT global neutrino fit, CODATA, the Muon $g-2$ Theory Initiative, DESI and LIGO–Virgo–KAGRA releases, and the proceedings of the main conferences (Neutrino, ICHEP, Moriond, APS March Meeting, EGU and AGU).

### 10.3 Which track

A geophysicist's advantage in inverse problems, signal processing and potential fields counts most in quantum sensing for geoscience (Capstones A, E, F), where survey design and inversion matter as much as atoms, and in computational quantum matter (C, D), where tensor networks are structured linear algebra. Field theory and quantum information need more years of formal study before original work. Capstone B bridges particle physics and seismology.

## 11. Capstone projects

Each is two to four months of part-time work ending in a short report with code; "validation" is the result the code must reproduce before it is trusted.

**A. An atom-gravimeter survey and its inversion.** *Goal:* decide whether a field atom gravimeter can map a karst cavity, an ore body or a groundwater change better than a spring meter, and at what cost in field days. *Start:* script 04. *Steps:* (1) replace the sphere by right rectangular prisms (Blakely, ch. 9) and add terrain; (2) add a spring-meter noise model with drift and base-station loops, and a hybrid in which the atom instrument anchors the spring meter; (3) invert with depth weighting and with a positivity or bound constraint; (4) compute the model resolution matrix and compare with the Cramér–Rao bound; (5) repeat as a time-lapse survey of a growing cavity. *Validation:* Gauss's theorem (9.3); Monte Carlo against Cramér–Rao, as in the script. *Extension:* joint inversion with a muography line (Capstone F).

**B. Neutrino tomography of the Earth's core.** *Goal:* how well can atmospheric neutrinos measure the core's electron fraction $Y_e$, and hence its light-element content? *Start:* [Module 24](../24-standard-model/README.md), script 02 (PREM oscillograms). *Steps:* (1) fold oscillograms with an atmospheric flux, cross sections and an energy and angle resolution typical of a large water or ice detector; (2) compute the Fisher matrix for core and mantle $Y_e$ with the oscillation parameters as nuisance parameters; (3) find the exposure for a 1 per cent constraint on core $Y_e$ in each ordering. *Validation:* the analytic two-flavour constant-density resonance (Module 24, Section 6.4); vacuum limit. *Deliverable:* a sensitivity curve against exposure, compared with published projections.

**C. DMRG study of a critical chain.** *Goal:* extract the central charge and a critical exponent of the transverse-field Ising chain at criticality. *Start:* [Module 25](../25-many-body/README.md) (matrix product states). *Steps:* write a two-site DMRG in numpy; compute the ground-state energy and the entanglement entropy $S(\ell)$ for open chains up to $L=200$; fit $S=\tfrac c6\ln\!\big[\tfrac{2L}{\pi}\sin\tfrac{\pi\ell}{L}\big]+\text{const}$ ([Module 27](../27-entanglement-in-field-theory/README.md)). *Validation:* the exact free-fermion energy of the open chain and $c=1/2$. *Extension:* the XXZ chain ($c=1$) and its Luttinger parameter.

**D. Lattice gauge theory Monte Carlo.** *Goal:* see confinement emerge numerically. *Steps:* (1) Metropolis or heat-bath for compact U(1) in two dimensions; Wilson loops must follow the exact area law $\langle W\rangle=[I_1(\beta)/I_0(\beta)]^{\rm Area}$; (2) $\mathbb Z_2$ gauge theory in three dimensions, locating its deconfinement transition, which by duality with the 3-D Ising model lies at $\beta_c=-\tfrac12\ln\tanh(0.2216544)=0.7614$; (3) optionally SU(2) in four dimensions, measuring the string tension from Creutz ratios. *Validation:* the two exact results above. *Reading:* Gattringer and Lang, chs 2–4; [Module 23](../23-gauge-theories/README.md).

**E. A quantum diamond microscope forward model.** *Goal:* decide what palaeomagnetic signal a QDM can recover from a thin section. *Steps:* (1) populate a slab with magnetite grains of realistic sizes and remanence directions; (2) compute the field on an NV layer at standoff $d$ by summing dipoles, and check it against the Fourier-domain upward continuation $e^{-k d}$; (3) project on the four NV axes, add shot noise using (7.5) of Module 17; (4) invert for grain moments with and without the unidirectional-magnetisation assumption; (5) find the smallest grain and the weakest palaeofield recoverable. *Validation:* (9.7) for a single dipole; Fourier continuation against direct summation.

**F. Time-lapse muography of a lava dome.** *Goal:* can a muon detector see a density change in a dome over weeks, and does adding gravity help? *Steps:* (1) take the energy-loss and flux model of [Module 21](../21-qed/README.md), script 04; (2) build a dome model and compute transmitted flux by direction; (3) simulate a density decrease in a conduit and compute detection time with (9.9); (4) add surface gravity stations and do a joint linearised inversion, comparing resolution kernels. *Validation:* Module 21 Worked example 4; Gauss's theorem for the gravity part.

## Worked examples

### Worked example 1: is the Hubble tension real?

*Given the values in Section 4.3, compute the tensions, and what change in the sound horizon would reconcile BAO with the local value.*

By (1.4): Local Distance Network against Planck, $(73.50-67.36)/\sqrt{0.81^2+0.54^2}=6.3\sigma$; against SPT-3G, $6.8\sigma$; against DESI+BBN, $5.4\sigma$. CCHP against Planck, $1.5\sigma$, and against the Local Distance Network, $1.5\sigma$. The two-sided p-value of a $6.3\sigma$ Gaussian tension is $3\times10^{-10}$, so if the error budgets were right the tension could not be a fluctuation; the question is entirely whether they are. BAO with BBN fix $H_0r_d$, so $H_0=73.5$ requires $r_d$ smaller by the factor $67.36/73.50$, a reduction of 8.4 per cent, from about 147 to 135 Mpc. That is the size of early-universe change a theoretical solution must produce, and it is why models with an extra component before recombination are the main candidates.

### Worked example 2: gravimeter, gradiometer or spring meter for a karst cavity

*An air-filled cavity of radius 10 m lies 40 m below a road in limestone of density 2400 kg m$^{-3}$. Which instrument, and how long?*

$M=-1.0\times10^7$ kg; peak $\Delta g=-41\ \mu$Gal; half-width $x_{1/2}=31$ m, so stations every 10 m over $\pm100$ m resolve it. A field atom gravimeter at 50 $\mu$Gal/$\sqrt{\text{Hz}}$ for 5 minutes gives 2.9 $\mu$Gal white noise per station, 3.1 $\mu$Gal with height and tidal residuals: the peak is at 13 times the noise. Script 04 shows that the four-parameter fit of 441 stations (37 hours of occupation) locates the centre to 0.7 m horizontally and 0.8 m in depth, with the mass to 2.6 per cent, and that Gauss's theorem gives the mass to 2.3 per cent with no model of the shape. The peak gradient is $2GM/z_0^3=21$ E; the Birmingham gradiometer's noise in 5 minutes is 27 E, so a gradiometer would not see this cavity at a quiet site in that time. Under a busy road, where vibration multiplies the gravimeter noise, the balance shifts (panel (b) of the landscape figure). A spring meter at a few $\mu$Gal per reading would do the one-off survey as well, if base-station loops control its drift. The atom gravimeter earns its place when the same stations are reoccupied months later to see whether the cavity is growing, because the comparison is then absolute.

### Worked example 3: how good is the first nuclear clock?

*Compare the 2026 thorium clocks with a strontium lattice clock, and estimate what they could already say about a varying $\alpha$.*

At $3\times10^{-12}/\sqrt{\tau}$ the PTB–TU Wien clock reaches $10^{-15}$ after $9\times10^6$ s (104 days); the Tsinghua clock, at $5\times10^{-13}/\sqrt{\tau}$, after 2.9 days. A strontium clock at $10^{-16}/\sqrt{\tau}$ reaches $10^{-18}$ in about three hours. The quality factor $\nu/\Delta\nu$ of the thorium resonance with its 30 kHz crystal-limited width is $2.02\times10^{15}/3\times10^4=7\times10^{10}$, four to six orders of magnitude below that of a strontium lattice clock, and that is most of the gap. With $K\sim10^3$ to $10^4$ in (8.1), a thorium–strontium comparison repeated a year apart at $10^{-15}$ would constrain $\dot\alpha/\alpha$ at $10^{-18}$ to $10^{-19}$ per year, comparable to the best atomic-clock bound. So even an unremarkable nuclear clock is a competitive probe of fundamental constants, if crystal systematics can be controlled at that level, which has not been shown.

### Worked example 4: reaching the inverted ordering in double-beta decay

*What half-life and exposure must a $^{136}$Xe experiment reach to cover the inverted-ordering band?*

The bottom of the band is $m_{\beta\beta}=18$ meV (Section 3.2). From (3.3) with $\lvert M^{0\nu}\rvert=1.1$ (least favourable), $T_{1/2}=m_e^2/(G^{0\nu}g_A^4\lvert M\rvert^2m_{\beta\beta}^2)=1.7\times10^{28}$ yr; with $\lvert M\rvert=4.8$, $8.9\times10^{26}$ yr. For an experiment with no background, the 90 % CL limit after observing nothing is set by 2.3 expected counts, and $T_{1/2}>\ln2\,N_A\,\epsilon\,a\,(Mt)/(m_A\cdot2.3)$, where $Mt$ is the exposure in kg yr, $a=0.9$ the enrichment, $\epsilon=0.8$ the efficiency and $m_A=0.136$ kg mol$^{-1}$. Solving gives exposures of 18 tonne-years and 0.9 tonne-years for the two matrix elements. A factor 4.4 in matrix element costs a factor 20 in exposure: nuclear theory matters as much as detector mass. With background the sensitivity grows only as $\sqrt{Mt/(B\,\Delta E)}$, for background index $B$ and energy window $\Delta E$, so every next-generation proposal aims for zero background.

## Applications

Section 9 is this module's applications section; in summary, for 2026: atom gravimeters monitor volcanoes and groundwater and anchor spring-meter surveys; atom gradiometers find buried infrastructure; optically pumped magnetometers fly in aeromagnetic and drone surveys; SQUIDs serve transient electromagnetics and palaeomagnetic laboratories; the QDM maps remanence in meteorites and zircons; fibre-linked optical clocks begin to unify European height systems; muography images volcanoes, monuments and mines; and satellite gravimetry (GRACE-FO, then GRACE-C and NGGM) measures ice and groundwater loss.

## Computational lab

All four scripts run from the repository root in seconds and assert their results.

**`01_statistics_of_frontier_claims.py`.** Converts between p and $Z$ (1.1); checks the Asimov formula (1.2) against Monte Carlo medians for four non-trivial cases; simulates a bump hunt in 50 windows and checks (1.3); computes the Hubble and muon $g-2$ tensions (1.4). *Look for:* how much $s/\sqrt b$ overstates significance when $s\gtrsim b$; how a $3\sigma$ local excess becomes a $1.5\sigma$ global one. *Modify:* make the windows overlap (correlated) and see the effective trials factor fall below $K$.

![Statistics of frontier claims](figures/statistics_of_claims.png)

**`02_neutrinos_cosmology_numbers.py`.** Reactor spectra for the two orderings, checked against direct PMNS evaluation and against the degenerate limit; $m_{\beta\beta}$ bands with analytic extremes and the KamLAND-Zen conversion; the CPL density (4.3) against numerical integration and DESI's phantom crossing at $z=0.41$; $V^{1/4}$ from $r$; $\rho_\Lambda=(2.24\ \text{meV})^4$; the thorium-229 energy and wavelength. *Look for:* the phase drift between the NO and IO ripples across the spectrum. *Modify:* compute $\Delta\chi^2$ between the two spectra as a function of exposure (Problem 11).

![Neutrinos and cosmology](figures/neutrinos_cosmology.png)

**`03_gravity_sensor_landscape.py`.** The landscape figure of Section 9.1: Allan-deviation models of five instrument classes, checked against synthetic series for white noise and drift, against geophysical signal boxes; and the gravimeter–gradiometer crossover (9.2). *Look for:* where each instrument's curve turns up, and how the crossover depth scales with site noise. *Modify:* add a hybrid instrument (spring meter calibrated daily by an atom gravimeter).

**`04_atom_gravimeter_survey_inversion.py`.** Capstone A starter. Forward model (9.1) checked by volume quadrature; Gauss's theorem (9.3) checked by quadrature and applied to the data; a four-parameter fit whose Monte Carlo scatter matches the Cramér–Rao bound; and a depth-weighted Tikhonov voxel inversion with $\lambda$ chosen so that $\chi^2=N$. *Look for:* panel (d), the strong negative correlation ($-0.83$) between depth and mass, the oldest ambiguity in gravity interpretation; and panel (c), where the regularised model smears the cavity downward and overestimates its mass by 20 per cent although it fits the data exactly as well as the truth. *Modify:* Problem 10.

![Atom gravimeter survey and inversion](figures/gravimeter_survey_inversion.png)

## Common pitfalls

- **Undated "current" results.** The muon $g-2$ anomaly was $5\sigma$ against 2020 theory and is $0.6\sigma$ against 2025 theory with the same experimental number. Every status statement needs a date and the version of the theory it is compared with.
- **Local significance reported as global**, and $s/\sqrt b$ used when $s$ is comparable to $b$.
- **Treating tensions as Gaussian and independent** when the inputs share calibrators or a model.
- **Reading "quantum" as "more sensitive".** A field atom gravimeter is noisier than a spring meter over a minute and far noisier than a superconducting gravimeter; its advantage is drift-free absolute accuracy. An NV ensemble is less sensitive than a SQUID; its advantage is spatial resolution at room temperature.
- **Choosing a gradiometer for depth.** Gradients fall as $z^{-3}$; a gradiometer wins for shallow targets or noisy sites (9.2), not deep ones.
- **Forgetting coverage in Gauss's theorem.** A survey of half-width equal to the source depth captures only 29 per cent of $2\pi GM$.
- **Confusing a roadmap with a result**, in quantum computing especially, and a preprint with a replication, in condensed matter especially.
- **Confusing $m_{\beta\beta}$, $m_\beta$ and $\sum m_\nu$.** Double-beta decay, tritium endpoint and cosmology measure three different combinations of masses.

## Summary

| Equation | Meaning |
|---|---|
| $p=\tfrac12\operatorname{erfc}(Z/\sqrt2)$ | significance scale: $3\sigma$ is $1.35\times10^{-3}$, $5\sigma$ is $2.87\times10^{-7}$ |
| $Z_A=\sqrt{2[(s+b)\ln(1+s/b)-s]}$ | expected significance of a counting experiment |
| $p_{\rm glob}=1-(1-p_{\rm loc})^K$ | look-elsewhere correction |
| $T=\lvert a-b\rvert/\sqrt{\sigma_a^2+\sigma_b^2}$ | tension between two measurements |
| $P_{ee}=1-4\sum_{i<j}\lvert U_{ei}\rvert^2\lvert U_{ej}\rvert^2\sin^2\Delta_{ij}$ | reactor survival; ordering from the $\Delta_{31}$, $\Delta_{32}$ interference |
| $(T_{1/2})^{-1}=G\,g_A^4\lvert M\rvert^2(m_{\beta\beta}/m_e)^2$ | double-beta decay rate and the Majorana mass |
| $\lambda_3=m_h^2/2v$ | Standard Model Higgs trilinear coupling |
| $f_{\rm DE}=a^{-3(1+w_0+w_a)}e^{-3w_a(1-a)}$ | CPL dark energy |
| $V^{1/4}=(3\pi^2A_sr/2)^{1/4}M_{\rm Pl}$ | energy scale of inflation |
| $\rho_\Lambda=(2.24\ \text{meV})^4$ | the observed vacuum energy, $10^{120}$ below the Planck estimate |
| $\Delta\phi\sim Gm^2\tau/\hbar d$ | gravitationally induced entanglement phase |
| $\varepsilon_L\propto\Lambda^{-(d-d_0)/2}$ | logical error suppression in a surface code |
| $\delta\nu/\nu=K\,\delta\alpha/\alpha$ | clock sensitivity to the fine-structure constant |
| $\Delta g=GMz_0/r^3$, $\Gamma_{zz}^{\rm peak}=2GM/z_0^3$ | sphere anomaly and gradient |
| $z^*=2n_g/n_\Gamma$ | gravimeter–gradiometer crossover depth |
| $\iint\Delta g\,dA=2\pi GM$ | Gauss's theorem: total anomalous mass |
| $(R/(R+h))^{\ell+2}$ | attenuation of degree $\ell$ at satellite altitude |
| $L^*=(\sigma_c/\sigma_{\rm lev})^2$ | distance beyond which clocks beat levelling |
| $B_{\rm peak}=\mu_0m/2\pi d^3$ | dipole field at a QDM sensor |
| $B_n^{\rm coil}=v_n/(2\pi fNA)$ | coil noise rises as $1/f$; SQUIDs win at low frequency |
| $t=Z^2/[(\gamma\,\delta X/X)^2\Phi A\Delta\Omega\epsilon]$ | muography exposure time |

## Further reading

The reading lists of Section 10.1 are the textbooks. The papers below are the primary sources for the status statements, beyond those cited in full in the text.

- G. Cowan, K. Cranmer, E. Gross and O. Vitells, "Asymptotic formulae for likelihood-based tests of new physics", Eur. Phys. J. C 71, 1554 (2011), arXiv:1007.1727.
- X. Fan, T. G. Myers, B. A. D. Sukra and G. Gabrielse, "Measurement of the electron magnetic moment", Phys. Rev. Lett. 130, 071801 (2023).
- Muon $g-2$ Collaboration, Phys. Rev. Lett. 135, 101802 (2025); R. Aliberti et al., Phys. Rep. 1143, 1 (2025), arXiv:2505.21476.
- T2K and NOvA Collaborations, "Joint neutrino oscillation analysis from the T2K and NOvA experiments", Nature 646, 818 (2025).
- KamLAND-Zen Collaboration, Phys. Rev. Lett. 135, 262501 (2025).
- DESI Collaboration, "DESI DR2 Results II: Measurements of baryon acoustic oscillations and cosmological constraints", arXiv:2503.14738 (2025).
- W. L. Freedman et al., "Status report on the Chicago-Carnegie Hubble Program (CCHP)", Astrophys. J. (2025), arXiv:2408.06153.
- H0DN, "The Local Distance Network: a community consensus report on the measurement of the Hubble constant at 1% precision", Astron. Astrophys. 708 (2026), arXiv:2510.23823.
- LZ Collaboration, Phys. Rev. Lett. 135, 011802 (2025).
- BICEP/Keck Collaboration, Phys. Rev. Lett. 127, 151301 (2021).
- S. Bose et al., Phys. Rev. Lett. 119, 240401 (2017); C. Marletto and V. Vedral, Phys. Rev. Lett. 119, 240402 (2017).
- C. Zhang et al., "Frequency ratio of the $^{229\rm m}$Th nuclear isomeric transition and the $^{87}$Sr atomic clock", Nature 633, 63 (2024).
- M. Kramer et al., "Strong-field gravity tests with the double pulsar", Phys. Rev. X 11, 041050 (2021).
- P. Touboul et al. (MICROSCOPE), Phys. Rev. Lett. 129, 121102 (2022).
- B. Stray et al., "Quantum sensing for gravity cartography", Nature 602, 590 (2022).
- R. R. Fu et al., Science 346, 1089 (2014); F. Tang et al., Proc. Natl. Acad. Sci. 116, 407 (2019).
- K. Morishima et al., Nature 552, 386 (2017); S. Procureur et al., Nat. Commun. 14, 1144 (2023).
