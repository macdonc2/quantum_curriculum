# Module 22 problems: Renormalisation and effective field theory

Natural units ($\hbar = c = k_B = 1$) unless a problem says otherwise. Difficulty marks follow [notation.md](../notation.md). Equation numbers refer to the [Module 22 README](README.md). Problems 5–9 are set in real systems with measured numbers; 10–12 are computational and extend the scripts in `code/`; 13 and 14 ask for explanation and criticism.

---

### Problem 1 ★ Power counting by dimensional analysis

Using (1.1) and (1.2), find the mass dimension of the coupling multiplying each operator below, in spacetime dimension $d$. Then classify each as relevant, marginal or irrelevant at the Gaussian fixed point in $d=4$ and in $d=3$, and give the dimension $d_m$ at which each is marginal.

(a) $\phi^6$; (b) the Yukawa coupling $\phi\bar\psi\psi$; (c) the four-fermion operator $(\bar\psi\psi)^2$; (d) $\phi^2(\partial_\mu\phi)^2$; (e) $(F_{\mu\nu}F^{\mu\nu})^2$.

*Answer form:* a table with columns operator, $\Delta(d)$, $[g](d)$, class in $d=4$, class in $d=3$, $d_m$.

---

### Problem 2 ★ Exponents from scaling dimensions: the 3D Ising class

At a critical point the spin field $\sigma$ and the energy density $\varepsilon$ have scaling dimensions $\Delta_\sigma$ and $\Delta_\varepsilon$. These are related to the RG eigenvalues of (3.1) by $y_h = d-\Delta_\sigma$ and $y_t = d-\Delta_\varepsilon$.

(a) Check these relations for the 2D Ising model, where $\Delta_\sigma = 1/8$ and $\Delta_\varepsilon = 1$, by recovering $\nu$, $\eta$, $\beta$, $\gamma$ and $\delta$.

(b) The conformal bootstrap gives, for the 3D Ising class, $\Delta_\sigma = 0.5181489(10)$ and $\Delta_\varepsilon = 1.412625(10)$ (Kos et al. 2016). Compute $\nu,\eta,\alpha,\beta,\gamma,\delta$ to four significant figures and verify the Rushbrooke, Widom and Fisher relations numerically.

*Answer form:* the six exponents for each case, and the three relations evaluated.

---

### Problem 3 ★★ Decimation of the Ising chain in a field

Add a field to the chain: $-H/T = \sum_i[Ks_is_{i+1} + \tfrac{h}{2}(s_i+s_{i+1})]$, with the field split symmetrically between the two bonds touching each site.

(a) Sum over every second spin ($b=2$) and show that the recursion relations are

$$
K' = \tfrac14\ln\frac{\cosh(2K+h)\cosh(2K-h)}{\cosh^2h},\qquad
h' = h + \tfrac12\ln\frac{\cosh(2K+h)}{\cosh(2K-h)} .
$$

(b) Show that $h=0$ is preserved by the flow, and find all fixed points with $h=0$.

(c) Linearise about the zero-temperature fixed point $K = \infty$, $h = 0$, and show that the field is relevant with $y_h = 1 = d$. What does $y_h = d$ mean physically?

(d) The thermal variable at this fixed point is best taken as $e^{-2K}$. Show that $e^{-2K'} = 2e^{-2K}$ to leading order, so $y_t = 1$ in this variable, and relate this to $\xi\propto e^{2K}$ at low temperature.

*Answer form:* derivations, the fixed points, and the two eigenvalues.

---

### Problem 4 ★★ The O($n$) Wilson–Fisher fixed point

For an $n$-component field with interaction $\frac{u}{4!}(\phi_a\phi_a)^2$, the one-loop shell flow generalises (4.5) to

$$
\frac{d\bar r}{dl} = 2\bar r + \frac{n+2}{6}\,\frac{\bar u}{1+\bar r},\qquad
\frac{d\bar u}{dl} = \epsilon\bar u - \frac{n+8}{6}\,\frac{\bar u^2}{(1+\bar r)^2}.
$$

(a) Find the Wilson–Fisher fixed point to first order in $\epsilon$, and show that $\nu = \tfrac12 + \frac{n+2}{4(n+8)}\epsilon + O(\epsilon^2)$.

(b) For $n\to\infty$ the exact result in $2<d<4$ is $\nu = 1/(d-2)$. Show that your result agrees to $O(\epsilon)$.

(c) Evaluate $\nu$ at $O(\epsilon)$ and $O(\epsilon^2)$, using (4.7), for $n = 1,2,3$ at $\epsilon=1$. Compare with the best values $\nu = 0.6300$, $0.6718$, $0.7116$ respectively.

(d) For $n = -2$ (a formal limit related to the Gaussian model), what are $\nu$ and $\eta$ to the orders given? Comment.

*Answer form:* fixed-point coordinates, the formula for $\nu$, and a table of six numbers for (c).

---

### Problem 5 ★★ How far could the Higgs self-coupling alone run?

The Standard Model Higgs potential is $V = -\mu_H^2 H^\dagger H + \lambda(H^\dagger H)^2$, with $m_H^2 = 2\lambda v^2$. Take $m_H = 125.2$ GeV and $v = 246.22$ GeV. The one-loop beta function is

$$
16\pi^2\beta_\lambda = 24\lambda^2 - 6y_t^4 + \dots,
$$

where the dots are gauge-coupling terms, $y_t = \sqrt2m_t/v$, and $m_t = 172.57$ GeV.

(a) Compute $\lambda$ at $\mu = m_H$, using the tree-level relation.

(b) Keeping only the $24\lambda^2$ term, find $\lambda$ at 1 TeV, 10 TeV and $10^{10}$ GeV, and the scale of the Landau pole.

(c) Evaluate both terms of $\beta_\lambda$ at $\mu\approx m_t$. Which wins, and what does this imply qualitatively for the running of $\lambda$ at high scales? (The full calculation, with two- and three-loop terms, finds $\lambda$ turning negative near $10^{10}$–$10^{11}$ GeV; you are not asked to reproduce this.)

*Answer form:* numbers for (a) and (b); two numbers and a paragraph for (c).

---

### Problem 6 ★ The fine-structure constant at 1 GeV

Using the exact one-loop vacuum polarisation (5.9), with $\alpha = 1/137.035999$, $m_e = 0.51099895$ MeV, $m_\mu = 105.6583755$ MeV and $m_\tau = 1776.86$ MeV, compute the contributions of $e$, $\mu$ and $\tau$ to $\Pi(Q^2)$ at $Q = 1$ GeV, and the resulting $1/\alpha_{\rm eff}$ (leptons only). For each lepton, also evaluate the leading-log formula $\frac{\alpha}{3\pi}[\ln(Q^2/m^2)-\frac53]$ and the Uehling formula $\alpha Q^2/(15\pi m^2)$. Which approximation is appropriate for each lepton, and why?

*Answer form:* a table of three $\Pi$ values with the two approximations, and $1/\alpha_{\rm eff}(1\ \text{GeV})$ to two decimal places.

---

### Problem 7 ★★ $\alpha_s$ from the $Z$ pole to the $\tau$ mass

Given $\alpha_s(m_Z) = 0.1180$ with $m_Z = 91.1876$ GeV, run $\alpha_s$ at one loop using (5.10). Use $n_f = 5$ above $m_b = 4.18$ GeV, $n_f = 4$ between $m_c = 1.27$ GeV and $m_b$, and $n_f=3$ below, with $\alpha_s$ continuous at the thresholds.

(a) Find $\alpha_s(m_b)$, $\alpha_s(m_\tau)$ with $m_\tau = 1.777$ GeV, and $\alpha_s(m_c)$.

(b) Find the one-loop $\Lambda^{(5)}$, $\Lambda^{(4)}$ and $\Lambda^{(3)}$. Why do they differ?

(c) At what scale does the one-loop three-flavour coupling reach 1? Compare it with the masses of the lightest hadrons, and comment.

(d) The two-loop result for $\alpha_s(m_\tau)$, from script 04, is 0.313. What does the size of the one- to two-loop difference tell you about the reliability of perturbative QCD at 1.8 GeV?

*Answer form:* numbers with three significant figures, and short comments for (b)–(d).

---

### Problem 8 ★ The $\tau$ lifetime from Fermi theory

Fermi theory with universal lepton couplings predicts that the decay $\tau^-\to\nu_\tau e^-\bar\nu_e$ has the same form as muon decay, with $m_\mu\to m_\tau$.

(a) Using $\tau_\mu = 2.1969811\ \mu$s, $m_\mu = 105.6583755$ MeV, $m_\tau = 1776.86$ MeV and the measured branching fraction $\mathcal{B}(\tau\to e\nu\bar\nu) = 0.1782$, predict the $\tau$ lifetime. Compare with the measured $290.3\times10^{-15}$ s.

(b) Using the phase-space factor $F(x)$ of worked example 2, predict $\mathcal{B}(\tau\to\mu\nu\bar\nu)/\mathcal{B}(\tau\to e\nu\bar\nu)$ and compare with the measured ratio $0.1739/0.1782$.

(c) Why are corrections from the dimension-8 terms of (6.2) negligible here? Estimate their size.

*Answer form:* a lifetime in fs, a ratio, and an order-of-magnitude estimate.

---

### Problem 9 ★★ Strong-field QED with lasers

The most intense laser pulses reported by 2021 reach about $10^{23}\ \text{W/cm}^2$ at focus.

(a) Compute the peak electric field (SI) and its ratio to $E_c = m_e^2c^3/(e\hbar)$. Take the peak intensity as $I = \tfrac12c\varepsilon_0E^2$.

(b) The Schwinger rate for producing pairs from vacuum in a static field is proportional to $\exp(-\pi E_c/E)$. Evaluate the exponent. Is pair production from vacuum by the laser alone observable?

(c) Is the Euler–Heisenberg Lagrangian (6.5) valid for describing a weak probe beam crossing this focus at optical frequency? State both conditions and check them. Estimate the order of magnitude of the induced change in refractive index.

*Answer form:* numbers for (a) and (b); conditions and an estimate for (c).

---

### Problem 10 ★★★ Computational: O($n$) flows and an irrelevant $\phi^6$ coupling

Extend `02_rg_flows_and_fixed_points.py`.

(a) Implement the O($n$) flow of Problem 4 and compute $\nu$ from the linearised flow at $\epsilon = 1$ for $n = 1,2,3,10,100$. Plot $\nu(n)$ against the $O(\epsilon)$ formula and the large-$n$ limit $1/(d-2)$.

(b) Repeat the "measure $\nu$ from the exit time" experiment of the script for $n=3$ with two different bare couplings, and confirm universality.

(c) At the Gaussian fixed point, what is the RG eigenvalue of a $\phi^6$ coupling in $d = 4-\epsilon$? Argue that at the Wilson–Fisher fixed point it stays negative for small $\epsilon$, so the fixed point is stable against $\phi^6$. (A full one-loop flow for the $\phi^6$ coupling is not required.)

*Answer form:* code, a figure, a table of $\nu(n)$, and the eigenvalue in (c).

---

### Problem 11 ★★ Computational: cell renormalisation for square-lattice site percolation

Site percolation on the square lattice has $p_c = 0.592746$ (numerically exact) and $\nu = 4/3$.

(a) For an $n\times n$ cell, define the renormalised occupation $p'$ as the probability that the cell contains an occupied nearest-neighbour path from its top row to its bottom row. For $n=2$, show analytically that $p' = 2p^2-p^4$, find the fixed point and $\nu = \ln n/\ln\lambda$, with $\lambda = dp'/dp$ at the fixed point.

(b) Write code that enumerates all $2^{n^2}$ configurations for $n = 3$ and $4$, and obtain $p^*$ and $\nu$.

(c) How do $p^*$ and $\nu$ converge with $n$? Explain why this spanning rule overestimates $p_c$ for small cells, and how the triangular-lattice cell (9.3) avoids the problem.

*Answer form:* polynomial coefficients, a table of $p^*$ and $\nu$ for $n=2,3,4$, and a paragraph.

---

### Problem 12 ★★★ Computational: the leading irrelevant correction to Backus averaging

For a periodic two-layer stack with thicknesses $h_1,h_2$ (period $D = h_1+h_2$), velocities $v_1,v_2$ and impedances $Z_1,Z_2$, the vertical P-wave Bloch wavenumber $K$ obeys the Rytov relation

$$
\cos KD = \cos\varphi_1\cos\varphi_2 - \tfrac12\left(\frac{Z_1}{Z_2}+\frac{Z_2}{Z_1}\right)\sin\varphi_1\sin\varphi_2,\qquad \varphi_j = \frac{\omega h_j}{v_j}.
$$

(a) Expand to $O(\omega^4)$ (sympy is fine) and show that $K = \frac{\omega}{V_B}\left[1 + \Gamma\left(\frac{\omega D}{V_B}\right)^2 + \dots\right]$, where $V_B = \sqrt{C_{33}/\langle\rho\rangle}$ is the Backus velocity. Find $\Gamma$ in closed form.

(b) Show that $\Gamma = 0$ when $Z_1 = Z_2$, and explain why physically.

(c) Evaluate $\Gamma$ for the 50/50 shale–sand stack of worked example 5, and check your series against the numerical relative errors printed by script 03 at $p = 0$.

(d) Does the phase velocity increase or decrease with frequency at long wavelength? Relate this to Figure 4(b).

*Answer form:* the formula for $\Gamma$, its numerical value, and a comparison table at $\lambda/D = 5$, 10, 20, 40.

---

### Problem 13 ★★ Explain and criticise: is the seismogenic crust at a critical point?

A colleague argues: "The Gutenberg–Richter law, with $b\approx1$ worldwide, is a power law with a universal exponent, so the crust is at a critical point. Accelerating moment release before large earthquakes is the approach to criticality, and we should be able to forecast large events from it."

(a) Convert $b = 1$ into the exponent of the cumulative seismic-moment distribution, using $M_w = \tfrac23\log_{10}M_0 - 6.07$ ($M_0$ in N m).

(b) List what you would need to observe to establish criticality in the sense of sections 2–4 of the README, and say which of these are and are not available from earthquake catalogues.

(c) Evaluate each part of the colleague's argument, citing specific evidence. Write 400–600 words.

(d) Identify one part of RG thinking that *is* useful for seismicity, and explain why.

*Answer form:* an exponent, a list, and a short essay.

---

### Problem 14 ★★ Explain: naturalness, the cosmological constant and quantum gravity in numbers

(a) From $H_0 = 67.4$ km/s/Mpc and $\Omega_\Lambda = 0.685$, compute $\rho_\Lambda$ in J/m$^3$ and $\rho_\Lambda^{1/4}$ in meV.

(b) Compare $\rho_\Lambda$ with (i) $m_e^4$, (ii) the electroweak vacuum-energy difference $m_H^2v^2/8$, (iii) $\Lambda_{\rm QCD}^4$ with $\Lambda_{\rm QCD} = 0.2$ GeV, (iv) $\bar M_{\rm Pl}^4$ with the reduced Planck mass $\bar M_{\rm Pl} = 2.435\times10^{18}$ GeV.

(c) Using (8.2), compute the relative sizes of the classical and quantum corrections to the gravitational potential between an electron and a proton at the Bohr radius. Compare with the ratio of the gravitational to the Coulomb attraction.

(d) In about 300 words, explain why (b) is regarded as a serious problem while (c) is not, even though both concern quantum effects in gravity. Your answer should use the language of relevant and irrelevant operators.

*Answer form:* numbers for (a)–(c), and a short explanation for (d).
