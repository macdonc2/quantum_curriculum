# Module 24: Problems

Natural units $\hbar=c=1$ throughout unless a problem says otherwise. Equation numbers refer to the [README](README.md). Difficulty: ★ direct application, ★★ multi-step, ★★★ research-flavoured or computational. Computational problems load a script from `code/` as a module, for example

```python
import importlib.util
spec = importlib.util.spec_from_file_location("osc", "modules/24-standard-model/code/02_neutrino_oscillations.py")
osc = importlib.util.module_from_spec(spec); spec.loader.exec_module(osc)
```

which runs the script once (a few seconds) and then exposes its functions and module-level tables, which you may overwrite.

### Problem 1 ★ — Counting Goldstone bosons, and when counting fails

For each pattern, give the number of broken generators $\dim G-\dim H$ and the number and dispersion ($\omega\propto k$ or $\omega\propto k^2$) of the gapless modes.

(a) An $O(4)$-symmetric theory of four real scalars whose vacuum is $\langle\phi\rangle=(0,0,0,v)$.

(b) Three-flavour chiral symmetry $SU(3)_L\times SU(3)_R\to SU(3)_V$. Name the corresponding mesons, and say why they are not exactly massless.

(c) The electroweak Higgs doublet, but with an additional real $SU(2)$ triplet scalar of hypercharge 0 whose vacuum value points along $T^3$. With the doublet switched off, which gauge bosons would be massive?

(d) A Heisenberg ferromagnet (spins on a lattice, $H=-J\sum\mathbf S_i\cdot\mathbf S_j$, $J>0$) and a Heisenberg antiferromagnet ($J<0$). Both break $SU(2)\to U(1)$. Use $[Q^a,Q^b]=i\epsilon^{abc}Q^c$, with $Q^a$ the total spin, to explain why the two magnets have different numbers of Goldstone modes.

(e) A crystal breaks three translations and three rotations. How many acoustic phonon branches are there? Explain the apparent discrepancy with (1.5).

Answers: integers, dispersion laws, one or two sentences of reasoning each.

### Problem 2 ★ — The photon mass in real superconductors

The London penetration depth at low temperature is about $\lambda_L=37$ nm in lead and about $150$ nm in the copper-oxide plane of YBa$_2$Cu$_3$O$_7$. Lead has density 11.34 g cm$^{-3}$, molar mass 207.2 g mol$^{-1}$ and four valence electrons per atom. Use SI units with $\hbar c=197.33$ eV nm.

(a) Starting from the Ginzburg–Landau free energy (2.3) with $\lvert\psi\rvert$ fixed and the phase gauged away, derive the London equation $\mathbf j=-(q^{*2}\lvert\psi\rvert^2/m^*)\mathbf A$ and show that $\mathbf B$ decays as $e^{-x/\lambda_L}$ with $\lambda_L$ given by (2.4).

(b) Find the effective photon mass $m_\gamma c^2$ in each material.

(c) Invert (2.4) to find the superfluid electron density $n_s$ implied for each material, and compare the lead value with its valence-electron density. Suggest why the ratio is not 1.

(d) The laboratory upper bound on the photon mass in vacuum is about $10^{-18}$ eV. What range $\hbar/m_\gamma c$ does this correspond to, in astronomical units ($1.496\times10^{11}$ m)? Compare with the range of the $Z$ force ($m_Z=91.19$ GeV) in femtometres.

Answers: $m_\gamma c^2$ in eV, $n_s$ in m$^{-3}$, ranges in AU and fm.

### Problem 3 ★ — Electroweak parameters from real data

Use $G_F=1.1663785\times10^{-5}$ GeV$^{-2}$, $\alpha(0)=1/137.035999$, $m_Z=91.1876$ GeV, $m_W=80.3625$ GeV, $m_h=125.20$ GeV, $m_t=172.60$ GeV, and $\Delta\alpha=0.0592$ for the shift in $\alpha$ between $q^2=0$ and $m_Z^2$.

(a) Compute $v$, $g$, $g'$ (on-shell definition $\sin^2\theta_W=1-m_W^2/m_Z^2$), the Higgs quartic $\lambda$ and the top Yukawa $y_t$.

(b) Compute $\Delta r$ from (8.1). Compare it with $\Delta\alpha-(\cos^2\theta_W/\sin^2\theta_W)\Delta\rho_t$ and say what the difference represents.

(c) Suppose the top quark were 10 GeV heavier, everything else fixed. By how much would $\Delta\rho_t$ change, and in which direction would the predicted $m_W$ move? (Use $\delta m_W/m_W\approx\frac{c^2}{2(c^2-s^2)}\,\delta(\Delta\rho)$.)

(d) Evaluate the Lee–Quigg–Thacker bound $m_h\lesssim(8\pi\sqrt2/3G_F)^{1/2}$ and explain in two sentences why such a bound exists.

Answers: numbers to three or four significant figures; $\delta m_W$ in MeV.

### Problem 4 ★★ — The $Z$ line shape and the number of neutrinos

Use (3.11)–(3.12) with $\sin^2\theta_{\text{eff}}=0.23154$, $m_Z=91.1876$ GeV, $G_F$ as in problem 3, and a QCD correction $1+\alpha_s/\pi$ with $\alpha_s=0.118$ for quarks. Treat all fermions except the top as massless.

(a) Compute $\Gamma(Z\to\nu\bar\nu)$, $\Gamma(Z\to\ell^+\ell^-)$, $\Gamma(Z\to u\bar u)$, $\Gamma(Z\to d\bar d)$, the hadronic width (two up-type and three down-type quarks), $\Gamma_Z$ and $R_\ell=\Gamma_{\text{had}}/\Gamma_{\ell\ell}$. The measured values are $\Gamma_Z=2495.5\pm2.3$ MeV and $R_\ell=20.77$.

(b) The peak hadronic cross-section is $\sigma^0_{\text{had}}=\frac{12\pi}{m_Z^2}\frac{\Gamma_{ee}\Gamma_{\text{had}}}{\Gamma_Z^2}$. Evaluate it in nanobarns ($1\ \text{GeV}^{-2}=0.3894$ mb) for $N_\nu=2,3,4$ light neutrinos. The measured value is about 41.5 nb.

(c) Explain why $\sigma^0_{\text{had}}$ is more sensitive to $N_\nu$ than $\Gamma_Z$ alone, and what systematic uncertainty dominates its measurement.

Answers: widths in MeV, cross-sections in nb.

### Problem 5 ★★ — Hypercharges from anomaly cancellation

Take one generation of left-handed Weyl fields $Q(\mathbf 3,\mathbf 2)$, $u^c(\bar{\mathbf 3},\mathbf 1)$, $d^c(\bar{\mathbf 3},\mathbf 1)$, $L(\mathbf 1,\mathbf 2)$, $e^c(\mathbf 1,\mathbf 1)$ with unknown hypercharges $y_Q,y_u,y_d,y_L,y_e$ (for the conjugate fields), and a Higgs doublet of hypercharge $y_H\neq0$.

(a) Write the conditions for the Yukawa couplings $\bar Q\Phi d_R$, $\bar Q\tilde\Phi u_R$, $\bar L\Phi e_R$ to be gauge invariant, in terms of these unknowns.

(b) Impose the $SU(3)^2U(1)$, $SU(2)^2U(1)$ and gravitational anomaly conditions of (4.3). Show that all hypercharges are fixed in terms of $y_H$, and that with $y_H=\tfrac12$ they are those of the table in section 4.2. Then verify that $U(1)^3$ cancels automatically.

(c) Repeat (b) for $N_c$ colours instead of 3 and give the electric charges of the up and down quarks as functions of $N_c$.

(d) Add a right-handed neutrino with a Dirac Yukawa coupling. Show that $B-L$ is then free of all anomalies, including the gravitational one, so it could be gauged.

Answers: the hypercharges as fractions; $Q_u(N_c)$, $Q_d(N_c)$.

### Problem 6 ★★ — The CKM matrix in numbers

(a) Count the angles and physical phases of the quark mixing matrix for four generations.

(b) Using the PDG 2026 fit $\lambda=0.22517$, $A=0.826$, $\bar\rho=0.1576$, $\bar\eta=0.3556$, evaluate the leading Wolfenstein approximation $J\approx A^2\lambda^6\bar\eta$ and compare it with $3.16\times10^{-5}$. What fraction of the maximum possible value $1/(6\sqrt3)$ is it?

(c) Find the unitarity-triangle angles $\beta=\arg[-V_{cd}V_{cb}^*/V_{td}V_{tb}^*]$ and $\gamma$ from $(\bar\rho,\bar\eta)$, and $\sin2\beta$. Compare with the measured $\sin2\beta=0.710\pm0.011$.

(d) Using the charm-loop estimate in section 5.4 with $G_F$ as above, $f_K=0.156$ GeV, $B_K=0.76$, $m_K=0.4976$ GeV, $m_c=1.27$ GeV, $\eta_{cc}=1.4$ and $\lvert V_{cd}V_{cs}\rvert=0.2190$, compute $\Delta m_K$ and compare with the measured $3.484\times10^{-15}$ GeV. Explain in one sentence why the estimate would be zero if $m_c=m_u$.

Answers: integers for (a); $J$, angles in degrees; $\Delta m_K$ in GeV.

### Problem 7 ★★ — Reactor neutrinos at JUNO, KamLAND and Daya Bay

Reactor $\bar\nu_e$ have energies 1.8–8 MeV, peaking in detected rate near 4 MeV. Use the NuFIT 6.0 parameters of section 6.2.

(a) Find the energy of the first $\Delta m^2_{21}$ oscillation minimum at JUNO ($L=52.5$ km). Estimate the survival probability there, averaging over the fast $\Delta m^2_{31}$ oscillations.

(b) Find the period in energy of the fast $\Delta m^2_{31}$ oscillation near 4 MeV at JUNO. Why does resolving it require an energy resolution of about 3 % at 1 MeV?

(c) Evaluate $P(\bar\nu_e\to\bar\nu_e)$ at 3 and 4 MeV for Daya Bay ($L=1.6$ km) and KamLAND ($L\approx180$ km). Use `prob_constant` in script 02 (with `anti=True`) and check against (6.3). Which parameter does each experiment measure best, and why?

Answers: energies in MeV, probabilities to two decimal places.

### Problem 8 ★★ — The MSW effect in the Sun

At the centre of the Sun $\rho\approx150$ g cm$^{-3}$ and $Y_e\approx0.67$; the electron density falls roughly as $N_e(r)=N_e(0)\,e^{-r/r_0}$ with $r_0=R_\odot/10.54$, $R_\odot=6.96\times10^8$ m. Use $\Delta m^2_{21}=7.49\times10^{-5}$ eV$^2$, $\sin^2\theta_{12}=0.308$, $\sin^2\theta_{13}=0.02215$.

(a) Compute $N_e(0)$ and $V_{\text{CC}}(0)$ from (6.6).

(b) Find the resonance energy at the centre and the ratio $A$ of (6.8) at 0.3 MeV (pp), 1 MeV and 10 MeV ($^8$B).

(c) The adiabaticity parameter at resonance is $\gamma=\dfrac{\Delta m^2\sin^22\theta}{2E\cos2\theta}\,r_0$ and the Landau–Zener jump probability is $e^{-\pi\gamma/2}$. Evaluate $\gamma$ at 10 MeV and decide whether the evolution is adiabatic.

(d) Compute $P_{ee}$ for 10 MeV $^8$B neutrinos produced at the centre, including the fact that the matter angle at production is not exactly $90^\circ$: $P_{ee}=\cos^4\theta_{13}\big(\tfrac12+\tfrac12\cos2\theta_m^{(0)}\cos2\theta_{12}\big)+\sin^4\theta_{13}$. Compare with the pp value and with SNO's measurement of about 0.3.

Answers: $N_e$ in cm$^{-3}$, $V$ in eV, $E_{\text{res}}$ in MeV, $\gamma$ and $P_{ee}$ dimensionless.

### Problem 9 ★★ — Higgs decays and self-coupling

Use $m_h=125.20$ GeV, $G_F$ as above, $m_\tau=1.77693$ GeV, $m_\mu=0.10566$ GeV, $\overline{\text{MS}}$ masses $m_b(m_h)=2.79$ GeV and $m_c(m_h)=0.62$ GeV, and the QCD factor $1+5.67\,\alpha_s/\pi+35.94\,(\alpha_s/\pi)^2$ with $\alpha_s(m_h)=0.113$ for quarks. Take the total width to be 4.1 MeV.

(a) Compute $\Gamma(h\to\tau\tau)$, $\Gamma(h\to\mu\mu)$, $\Gamma(h\to b\bar b)$ and $\Gamma(h\to c\bar c)$ from (7.2), and the branching ratios.

(b) Recompute $\Gamma(h\to b\bar b)$ with the pole mass 4.78 GeV in place of $m_b(m_h)$. Which is right, and why?

(c) From (7.1), what is the coefficient of $h^3$ in GeV, and what is $\lambda$? What does the bound $-0.71<\kappa_\lambda<6.1$ say about the shape of the potential near its minimum?

(d) The decay $h\to\gamma\gamma$ has no tree-level diagram. Which loops contribute, and why does a very heavy fermion that gets its mass from the Higgs not decouple from this amplitude?

Answers: widths in MeV (keV for $\mu\mu$), branching ratios in per cent.

### Problem 10 ★★★ — Can atmospheric neutrinos weigh the core's light elements? (computational)

Script 02 assigns $Y_e=0.466$ (pure iron–nickel) to the core. Light elements (O, Si, S, C, H) raise it.

(a) Load script 02 as a module. By overwriting `osc.SHELLS` (a list of `(r_inner, r_outer, rho, Y_e)` in km and g cm$^{-3}$), compute $P(\nu_\mu\to\nu_e)$ from 2 to 10 GeV for $\cos\theta_z=-0.85,-0.9,-0.95,-1$ with core $Y_e=0.466$, 0.48 and 0.50, in the normal ordering. Note that `prob_earth` returns $\lvert S_{\beta\alpha}\rvert^2$, so $P(\nu_\mu\to\nu_e)$ is element `[:, 0, 1]`.

(b) Report the largest change $\lvert\Delta P\rvert$ between 0.466 and 0.48 for each zenith angle, and the changes when $P$ is averaged over 1 GeV energy bins. Check that a mantle-only path ($\cos\theta_z=-0.8$) is unaffected.

(c) Show numerically that raising core $Y_e$ from 0.466 to 0.48 is indistinguishable from raising the core density by the same factor. What does this imply for how neutrino and seismological data must be combined?

(d) Atmospheric neutrino detectors measure $\nu_\mu$-like and $\nu_e$-like event rates with angular resolution of order 10° and energy resolution of order 20–30 % at these energies. Using your results, explain why per-cent-level constraints on core $Y_e$ need very large exposures.

Answers: tables of $\lvert\Delta P\rvert$; a short argument.

### Problem 11 ★★★ — Geoneutrinos at sea and on land (computational)

Use script 03 (load it as a module: its `mantle`, `rho_mantle`, `LUM`, `shell_flux`, `Pee`, `CONV_U`, `CONV_TH`, `R_CMB`, `R_E` are what you need).

(a) Model an ocean-floor site as being surrounded everywhere by oceanic crust 7 km thick, density 2900 kg m$^{-3}$, 0.07 ppm U and 0.21 ppm Th, above the same mantle as Example 4. Compute the crust and mantle signals in TNU and the mantle fraction. Compare with the continental site of Example 4.

(b) Find the mantle signal per TW of mantle U+Th heat.

(c) Ignoring backgrounds, how many detected events, and how many kilotonne-years of liquid scintillator (CH$_2$, $8.6\times10^{31}$ free protons per kt), are needed to measure the mantle signal at the ocean site to 20 % (statistical)?

(d) At the continental site, assume the crustal signal is known to $\pm15\%$ from geology. Can any exposure measure the mantle signal to 20 %? What does this imply for where a mantle geoneutrino detector should be?

Answers: signals in TNU, event numbers, kt yr.

### Problem 12 ★ — Explain and criticise

Each statement below is common in popular and some technical writing. For each, say what is right, what is wrong, and give the correct statement in two or three sentences, citing the relevant section.

(a) "The Higgs field gives all particles their mass."

(b) "In the Standard Model the $SU(2)\times U(1)$ gauge symmetry is broken by the Higgs vacuum expectation value."

(c) "Neutrino oscillations show that a neutrino changes its mass as it travels."

(d) "Geoneutrino detectors measure the Earth's internal heat."

(e) "The $W$-mass anomaly shows the Standard Model is wrong."

Answers: short paragraphs.

### Problem 13 ★★★ — Unification, the superpartner scale and proton decay (computational)

(a) Show from the $SU(5)$ normalisation $\alpha_1=\tfrac53\alpha_Y$ that $\sin^2\theta_W=3/8$ where $\alpha_1=\alpha_2$.

(b) Load script 04. Extend `predict_s2` so that the coefficients are $b^{\text{SM}}$ below a threshold $M_{\text{SUSY}}$ and $b^{\text{MSSM}}$ above it. (The three unification conditions remain linear in $\sin^2\theta_W$, $\ln(M_X/m_Z)$ and $\alpha_G^{-1}$.) Tabulate the predicted $\sin^2\theta_W(m_Z)$, $M_X$, $\alpha_G^{-1}$ and the estimate (10.2) of $\tau_p$ for $M_{\text{SUSY}}=m_Z$, 0.5, 1, 3, 10 and 100 TeV.

(c) How does the prediction move per decade of $M_{\text{SUSY}}$? Given the measured $\overline{\text{MS}}$ value 0.23122, and that two-loop running and thresholds at $M_X$ shift the one-loop prediction by amounts of a few times $10^{-3}$, what can you conclude about $M_{\text{SUSY}}$?

(d) Compare the non-supersymmetric prediction and its $\tau_p$ with Super-Kamiokande's $\tau(p\to e^+\pi^0)>2.4\times10^{34}$ yr. Why is (10.2) only an order-of-magnitude estimate?

Answers: a table; a slope in units of $10^{-3}$ per decade; short conclusions.
