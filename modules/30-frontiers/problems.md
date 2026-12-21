# Module 30 problems

Difficulty: ★ short estimate or calculation; ★★ several steps or a critique; ★★★ computational project extending the module code. Unless stated otherwise use SI units, $G=6.674\times10^{-11}$ m$^3$ kg$^{-1}$ s$^{-2}$, $1\ \mu\text{Gal}=10^{-8}$ m s$^{-2}$ and $1\ \text{E}=10^{-9}$ s$^{-2}$. Significances are one-sided Gaussian, eq. (1.1) of the README, unless stated. Several problems use measured values as of December 2026; the point is the reasoning, not the last digit.

### Problem 1 ★ The look-elsewhere effect in a resonance search

A collaboration scans diphoton masses from 200 to 2000 GeV for a narrow resonance. The mass resolution is 10 per cent of the mass, so the number of effectively independent windows is $K\approx\ln(2000/200)/0.10$. The largest excess has local significance $Z_{\rm loc}=3.9$, the ATLAS value for the 750 GeV excess of 2015.

*Given:* $Z_{\rm loc}$, the mass range, the resolution. *Symbols:* $K$ (trials factor), $p_{\rm loc}$, $p_{\rm glob}$, $Z_{\rm glob}$ as in Section 1.3.

(a) Compute $K$, $p_{\rm loc}$, $p_{\rm glob}$ and $Z_{\rm glob}$.
(b) The analysis also lets the resonance width float between narrow and 10 per cent of the mass; treat this as multiplying $K$ by 5. Recompute $Z_{\rm glob}$.
(c) A large collaboration publishes about 100 such searches a year, each with $K\approx23$. How many local excesses of $3\sigma$ or more should it expect per year from noise alone? What does this imply about how to read a single $3\sigma$ bump?

*Answer form:* four numbers for (a), one for (b), one number and a sentence for (c).

### Problem 2 ★ Tensions that move

*Given (units $10^{-11}$):* the 2021 Fermilab-plus-Brookhaven muon anomaly $a_\mu=116\,592\,061(41)$; the final 2025 value $116\,592\,071.5(14.5)$; the 2020 Theory Initiative prediction $116\,591\,810(43)$; the 2025 prediction $116\,592\,033(62)$. *Given (km s$^{-1}$ Mpc$^{-1}$):* Planck $67.36\pm0.54$, SH0ES 2022 $73.04\pm1.04$, CCHP TRGB $70.39\pm1.22\,(\text{stat})\pm1.33\,(\text{sys})\pm0.70$ (a third, independent term).

*Symbols:* $T$ is the tension of eq. (1.4).

(a) Compute $T$ for the 2021 and final experimental values against the 2020 prediction, and for the final value against the 2025 prediction.
(b) Compute the CCHP total uncertainty by quadrature, and its tension with Planck and with SH0ES.
(c) Explain in three or four sentences why the $g-2$ anomaly disappeared although the experiment never changed, and why "CCHP agrees with both" does not resolve the Hubble tension.

*Answer form:* five tensions to two significant figures; a short paragraph.

### Problem 3 ★★ What JUNO has to resolve

JUNO sits $L=52.5$ km from its reactors. Take $\Delta m^2_{31}=2.53\times10^{-3}$ eV$^2$, $\Delta m^2_{21}=7.5\times10^{-5}$ eV$^2$, and $\Delta_{ij}=1.267\,\Delta m^2_{ij}L/E$ with $L$ in m, $E$ in MeV (eq. 3.1).

*Symbols:* $\Delta_{31}$ (fast phase), $\Delta_{21}$ (slow phase), $\sigma_E/E=0.03/\sqrt{E/\text{MeV}}$ (energy resolution).

(a) Compute $\Delta_{31}$ at 2, 4 and 8 MeV, the fractional period $\delta E/E=\pi/\Delta_{31}$ of the fast ripple, and the fractional resolution at each energy.
(b) How many fast fringes lie between 2 and 8 MeV?
(c) The ordering signal is a relative phase drift between the $\Delta_{31}$ and $\Delta_{32}$ components of order the change of $\Delta_{21}$ across the spectrum. Compute that change from 2 to 8 MeV. Compare it with the phase error produced at 4 MeV by a 1 per cent error in the absolute energy scale, and state what this means for the required energy-scale calibration.

*Answer form:* a table for (a); a number for (b); two phases in radians and a sentence for (c).

### Problem 4 ★★ Exposure and background in a germanium experiment

A $^{76}$Ge experiment has enrichment $a=0.9$, signal efficiency $\epsilon=0.7$, molar mass $m_A=0.0759$ kg mol$^{-1}$ and an energy window $\Delta E=3$ keV at $Q_{\beta\beta}$. Use $G^{0\nu}=2.363\times10^{-15}$ yr$^{-1}$ (Kotila and Iachello 2012), $g_A=1.27$, $\lvert M^{0\nu}\rvert$ between 2.5 and 6.0 (illustrative range), and $m_e=0.511$ MeV.

*Symbols:* $Mt$ (exposure, kg yr); $B$ (background index, counts keV$^{-1}$ kg$^{-1}$ yr$^{-1}$); $b=B\,\Delta E\,Mt$ (expected background counts); $T_{1/2}$; $m_{\beta\beta}$ (eq. 3.2, 3.3).

Use the simple 90 % CL sensitivity: the upper limit on signal counts is $S=2.3$ if $b<1$ and $S=\max(2.3,\,1.64\sqrt b)$ otherwise, and $T_{1/2}=\ln2\,N_A\,a\,\epsilon\,Mt/(m_A S)$.

(a) For $B=5\times10^{-4}$ (close to GERDA's final value) and $B=10^{-5}$ (the LEGEND-1000 goal), compute $T_{1/2}$ and the $m_{\beta\beta}$ range for $Mt=10$, 100, 1000 and $10^4$ kg yr.
(b) At what exposure does each background level leave the zero-background regime, and how does sensitivity to $m_{\beta\beta}$ scale with $Mt$ before and after?
(c) Does either design reach the bottom of the inverted-ordering band, 18 meV, for every matrix element in the range?

*Answer form:* a table; two exposures and two scaling laws; a yes or no for each design with reason.

### Problem 5 ★ Counting Higgs pairs at the HL-LHC

Take $\sigma(pp\to hh)=36$ fb at 14 TeV, integrated luminosity 3000 fb$^{-1}$, $\mathrm{BR}(h\to b\bar b)=0.582$, $\mathrm{BR}(h\to\gamma\gamma)=0.00227$. Suppose an analysis selects 10 per cent of $b\bar b\gamma\gamma$ events over a background of $b=30$ events.

*Symbols:* $N_{hh}$, $N_{bb\gamma\gamma}$, $s$, $b$, $Z_A$ (eq. 1.2).

(a) Compute $N_{hh}$, $N_{bb\gamma\gamma}$ and $s$. Why does the branching fraction carry a factor 2?
(b) Compute $Z_A$ and $s/\sqrt b$ for one experiment, and the naive combination of two identical experiments.
(c) 2025 projections by ATLAS and CMS give about $4.5\sigma$ per experiment and about $7\sigma$ combined from all channels, under optimistic systematics. Name two effects your estimate leaves out that reduce a single channel's significance.

*Answer form:* numbers to two significant figures; two named effects.

### Problem 6 ★★ What a WIMP limit means in events

LZ excludes a spin-independent WIMP–nucleon cross-section $\sigma_n=2.2\times10^{-48}$ cm$^2$ at $m_\chi=40$ GeV. Take xenon $A=131$, nuclear mass $m_N=122.3$ GeV, nucleon mass 0.9396 GeV, local density $\rho_\chi=0.3$ GeV cm$^{-3}$, mean speed $\langle v\rangle=300$ km s$^{-1}$.

*Symbols:* $\mu_A$, $\mu_n$ (WIMP–nucleus and WIMP–nucleon reduced masses); $\sigma_A=\sigma_nA^2(\mu_A/\mu_n)^2$ (coherent nuclear cross-section); $R=N_T n_\chi\sigma_A\langle v\rangle$ (rate per tonne), $N_T$ nuclei per tonne.

(a) Compute $\mu_A$, $\mu_n$ and $\sigma_A$.
(b) Compute $R$ in events per tonne-year, ignoring the nuclear form factor and the detector threshold.
(c) The form factor and a few-keV threshold remove a large fraction of the rate. Explain why a limit at this cross-section corresponds to a handful of events and why each further factor of ten in $\sigma_n$ requires roughly ten times the exposure only until the neutrino background appears.

*Answer form:* three numbers; one rate; a short paragraph.

### Problem 7 ★ Energy scales of cosmology

Use $M_{\rm Pl}=2.435\times10^{18}$ GeV, $A_s=2.1\times10^{-9}$, $\rho_\Lambda^{1/4}=2.24$ meV.

(a) From eq. (4.4) compute $V^{1/4}$ and the Hubble rate $H=\sqrt{V/3}/M_{\rm Pl}$ during inflation for $r=0.036$ and $r=10^{-3}$.
(b) An axion of mass 20 $\mu$eV converts to photons of what frequency? Estimate the size of a resonant cavity (half a wavelength) and explain why haloscopes lose sensitivity at higher axion mass.
(c) By what factor does $(100\ \text{GeV})^4$, the electroweak vacuum energy scale, exceed $\rho_\Lambda$?

*Answer form:* four numbers in GeV for (a); a frequency, a length and a sentence for (b); a power of ten for (c).

### Problem 8 ★★ Critique: gravitationally induced entanglement

A proposal (Section 5) puts two diamond microspheres of $m=10^{-14}$ kg, density 3500 kg m$^{-3}$, in superpositions for $\tau=2.5$ s with closest separation $d=200\ \mu$m.

*Symbols:* $\Delta\phi$ (eq. 5.1); $q$ (residual charge); $n$ (gas number density), $\sigma_{\rm geo}$ (geometric cross-section), $\bar v$ (mean thermal speed of helium), $\Gamma=n\sigma_{\rm geo}\bar v$ (collision rate).

(a) Compute $\Delta\phi$ and the sphere radius.
(b) A single residual electron charge on each sphere: compute the ratio of Coulomb to gravitational force. What does this demand of charge control?
(c) Each gas collision localises the sphere and destroys the superposition. Require $\Gamma\tau<1$ for helium at 1 K, taking $\sigma_{\rm geo}=\pi R^2$; compute the maximum $n$ and pressure.
(d) Suppose entanglement is observed. In a short paragraph, say what it would establish and what it would not, addressing the argument that a classical field cannot entangle and the counter-argument that the experiment probes only the Newtonian (non-radiative) limit.

*Answer form:* numbers for (a)–(c); a paragraph for (d).

### Problem 9 ★★ Clocks against levelling

*Given:* levelling error $\sigma_{\rm lev}=1$ mm km$^{-1/2}$; $\Delta\nu/\nu=g\Delta h/c^2$ with $g=9.80665$ m s$^{-2}$.

*Symbols:* $\sigma_c$ (clock height error), $L^*$ (eq. 9.6).

(a) What height difference corresponds to $10^{-18}$, and to the $10^{-16}$ design goal of the ACES microwave link?
(b) Compute $L^*$ for clocks with height errors of 1 cm and 2 mm.
(c) Give two reasons the practical crossover is shorter than $L^*$ and one reason it is longer.

*Answer form:* two heights; two distances; three short reasons.

### Problem 10 ★★★ Spring meter against atom gravimeter (computational)

Extend `code/04_atom_gravimeter_survey_inversion.py` with a relative spring gravimeter and compare the two surveys of the same karst cavity.

*Given:* the cavity, grid and fit of script 04. Survey schedule: one base-station reading, then 12 survey stations at 5 minutes each, repeated, so every loop takes 65 minutes. Spring meter model: reading noise $\sigma_r=5\ \mu$Gal per reading, linear drift 100 $\mu$Gal per day plus a random walk of $3\ \mu$Gal$/\sqrt{\text{h}}$. Drift correction: subtract the base reading interpolated linearly in time. Atom gravimeter: the white station noise of script 04, 3.07 $\mu$Gal.

*Symbols:* $\sigma_{\rm st}$ (effective station error); $(x_0,y_0,z_0,M)$ (fit parameters).

(a) Simulate the spring survey 300 times and report the per-station error after drift correction and the correlation of errors within and between loops.
(b) Fit both surveys 200 times each and report the scatter and bias of each parameter.
(c) Explain any asymmetry between the $x$ and $y$ errors in the spring survey.
(d) The cavity grows from 10 m to 10.5 m radius in a year. Compute the change of the peak anomaly and say which instrument can detect it with a repeat survey.

*Answer form:* tables of scatter; a sentence for (c); a number and a judgement for (d). Seed the generator; the run should take under a minute.

### Problem 11 ★★★ How fast does JUNO learn the ordering? (computational)

Extend `code/02_neutrinos_cosmology_numbers.py`. Generate an Asimov (noise-free) NO spectrum in 0.02 MeV bins from 1 to 8 MeV of visible energy, using its flux, cross-section and smearing. Fit it with the IO spectrum, minimising over $\Delta m^2_{31}$ (IO) and a free normalisation, with $\chi^2=\sum_i(d_i-m_i)^2/d_i$.

*Symbols:* $N$ (total events), $\Delta\chi^2=\chi^2_{\rm IO,min}-\chi^2_{\rm NO}$ (with $\chi^2_{\rm NO}=0$), resolution $a$ in $\sigma_E/E=a/\sqrt{E/\text{MeV}}$.

(a) Compute $\Delta\chi^2$ for $N=10^4$, $3\times10^4$, $10^5$ at $a=3\%$. Check that the best IO fit is not at the edge of your $\Delta m^2_{31}$ scan, and say where it is relative to the value that equalises $\Delta m^2_{ee}$.
(b) Compute $\Delta\chi^2$ at $N=10^5$ for $a=2$, 4 and 5 per cent.
(c) JUNO records about 47 reactor events per day after cuts. In this idealised model, how long until $\Delta\chi^2=9$? List three effects ignored here that make the real experiment slower.

*Answer form:* tables; a time in years; three named effects.

### Problem 12 ★★ Critique: a groundwater claim

A press release states: "A quantum gravimeter at a single station detected the depletion of a deep aquifer, 3 km down, from a 2 $\mu$Gal decline over one year." The aquifer is 20 m thick and lost pore water equivalent to a density decrease of 40 kg m$^{-3}$. The instrument's noise is 50 $\mu$Gal$/\sqrt{\text{Hz}}$.

*Symbols:* $\Delta g_{\rm slab}=2\pi G\,\Delta\rho\,t$ (infinite slab of thickness $t$); for a horizontal disc of radius $R$ at depth $z$, $\Delta g=2\pi G\,\Delta\rho\,t\,(1-z/\sqrt{z^2+R^2})$.

(a) How long must the instrument average to measure 2 $\mu$Gal at 3$\sigma$? Is statistical noise the limitation?
(b) Compute the infinite-slab signal, and the disc signal for $R=1$ km and $R=2$ km. What must be true of the aquifer for the claim to be physically possible?
(c) List at least three effects at the station that produce changes of a few $\mu$Gal per year and must be modelled before attributing the decline to the deep aquifer, with an order-of-magnitude size for each.
(d) Which of the four questions of Section 1.5 does the release fail, and what additional measurement would make the claim credible?

*Answer form:* a time; three signals in $\mu$Gal and a condition; a list; a short paragraph.

### Problem 13 ★★ Quantum diamond microscope detection limit

A 2 $\mu$m magnetite grain carries remanent magnetisation $50$ kA m$^{-1}$ (about a tenth of saturation). The QDM has sensitivity 20 $\mu$T $\mu$m$/\sqrt{\text{Hz}}$ per pixel, so the field noise for a pixel of side $p$ is $(20\ \mu\text{T}\,\mu\text{m}/p)/\sqrt{\text{Hz}}$.

*Symbols:* $m$ (moment), $d$ (standoff), $B_{\rm peak}$ (eq. 9.7), $p=2\ \mu$m (pixel), $\tau$ (integration time).

(a) Compute $m$ and $B_{\rm peak}$ at $d=10\ \mu$m, and the single-pixel signal-to-noise in 1 s.
(b) What is the smallest moment detectable at $5\sigma$ in 100 s at $d=10\ \mu$m?
(c) At what standoff does the 2 $\mu$m grain fall to $5\sigma$ in 100 s? Why does the thickness of a thin section and the polish matter more than the integration time?

*Answer form:* numbers; a sentence.

### Problem 14 ★★ Time-lapse muography of a conduit

A muon detector of area $A=10$ m$^2$ at 1 km from a lava dome views a conduit 50 m wide and 100 m tall, $\Delta\Omega\approx5\times10^{-3}$ sr. The transmitted flux along these directions is $\Phi=0.05$ m$^{-2}$ s$^{-1}$ sr$^{-1}$ (an order-of-magnitude value for about a kilometre of rock at low elevation). Efficiency $\epsilon=0.9$, flux sensitivity $\gamma=4$.

*Symbols:* $t$ (eq. 9.9), $\delta X/X$, $Z$.

(a) A 10 per cent density decrease over 30 per cent of the path gives $\delta X/X=0.03$. Compute the time to detect it at $Z=3$ and the number of muons this requires.
(b) What $\delta X/X$ is detectable at $3\sigma$ with weekly images?
(c) Model the same change as a cylinder of radius 25 m and length 200 m with $\Delta\rho=-250$ kg m$^{-3}$, treated as a point mass 300 m below a summit gravimeter. Compute the gravity change and say which method gives the better time resolution and why their combination helps.

*Answer form:* a time in days and a count; a fraction; a value in $\mu$Gal and a paragraph.
