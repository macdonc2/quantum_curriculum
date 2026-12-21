# Module 25 problems: Quantum many-body physics

SI units with $\hbar$ and $k_B$ explicit, as in the README. Difficulty marks follow [notation.md](../notation.md). Equation numbers refer to the [Module 25 README](README.md). Problems 1, 2, 5, 6, 7, 10 and 11 are set in real systems with measured numbers; 9, 12 and 13 are computational and extend the scripts in `code/`; 14 asks for criticism rather than calculation.

---

### Problem 1 ★ A sodium condensate

A ²³Na condensate in the $\lvert F=1,m_F=-1\rangle$ state has density $n=1.0\times10^{20}\ \text{m}^{-3}$ and s-wave scattering length $a_s=52\,a_0$ ($a_0$ the Bohr radius). The atomic mass is $m=22.990$ u.

(a) Compute the contact coupling $g$ of (1.1), the chemical potential $\mu=gn$ (in nK and in Hz), the Bogoliubov sound speed $c$ (1.6), the healing length $\xi$ (1.7), the gas parameter $na_s^3$ and the quantum depletion (1.8).

(b) Compute the ideal-gas transition temperature $T_c$ at this density ([Module 11](../11-identical-particles/README.md), eq. 5.14) and the ratio $\mu/k_BT_c$. Compare all of these with the rubidium condensate of Example 1 and explain in one sentence why sound is faster in sodium.

(c) A density pulse is launched at the centre of a cigar-shaped condensate of half-length 50 μm. Estimate how long it takes to reach the end, ignoring the density variation.

*Answer form:* a table of the quantities in (a) and (b) with units, a sentence for the comparison, and a time in ms.

---

### Problem 2 ★ The Landau critical velocity of superfluid ⁴He

The measured excitation spectrum of ⁴He near the roton minimum is $E(p)=\Delta_r+(p-p_0)^2/2\mu_r$ with $\Delta_r/k_B=8.6$ K, $p_0/\hbar=1.9\ \text{Å}^{-1}$ and $\mu_r=0.16\,m_{\rm He}$ ($m_{\rm He}=4.0026$ u). The phonon part of the spectrum has $E=\hbar ck$ with $c=238$ m/s.

(a) Find the momentum $p^*$ at which $E(p)/p$ is smallest on the roton branch, and the Landau critical velocity $v_c$ of (1.9). Compare with the crude estimate $\Delta_r/p_0$.

(b) Which branch limits superflow, phonons or rotons?

(c) Flow of helium through narrow channels typically becomes dissipative at speeds of mm/s to cm/s. What process does the Landau argument leave out, and why does it give a lower critical velocity?

*Answer form:* $p^*$ in Å$^{-1}$, $v_c$ and $\Delta_r/p_0$ in m/s, and two or three sentences for (b) and (c).

---

### Problem 3 ★★ Energy and inertia of a dark soliton

Use the one-dimensional GP equation (1.11) with $V_{\rm ext}=0$, a 1D coupling $g>0$ (J m) and background line density $n_0$.

(a) Show that (1.13) solves (1.11) with $\mu=gn_0$. Find the minimum density and the total phase jump across the soliton as functions of $v/c$.

(b) The soliton's energy is measured relative to the uniform state at the same chemical potential:
$E_s=\int\big[\frac{\hbar^2}{2m}\lvert\partial_x\psi\rvert^2+\frac g2(\lvert\psi\rvert^2-n_0)^2\big]dx$. Show that
$E_s=\tfrac43\hbar c\,n_0\,(1-v^2/c^2)^{3/2}$.

(c) Using $dE_s=v\,dP$, where $P$ is the soliton's momentum, show that the soliton behaves as a particle of *negative* mass $m_s=dP/dv$ at small $v$, and find $m_s$ in units of $mn_0\xi$. Explain why weak dissipation (friction with a thermal cloud) makes a dark soliton accelerate and fill in, and why a black soliton in a harmonic trap oscillates rather than sitting still at an off-centre position.

*Answer form:* analytic expressions in (a)–(c), the number $m_s/(mn_0\xi)$, and a short physical argument.

---

### Problem 4 ★★ The BCS critical temperature and the universal ratio

(a) Set $\Delta=0$ in (3.12). Substituting $x=\xi/2k_BT_c$ and using $\int_0^A\frac{\tanh x}{x}dx\simeq\ln\frac{4e^{\gamma_E}A}{\pi}$ for $A\gg1$ ($\gamma_E$ Euler's constant), derive $k_BT_c=1.134\,\hbar\omega_D\,e^{-1/\lambda}$ and, with (3.10), $2\Delta_0/k_BT_c=2\pi/e^{\gamma_E}$.

(b) Verify the asymptotic integral numerically for $A=200$.

(c) Lead has $T_c=7.19$ K and a tunnelling gap $\Delta_0\approx1.36$ meV; niobium has $T_c=9.25$ K and $\Delta_0\approx1.55$ meV. Compute $2\Delta_0/k_BT_c$ for both and comment on what the departure from 3.53 means.

*Answer form:* a derivation for (a), a number for (b), two ratios and two sentences for (c).

---

### Problem 5 ★ Niobium Josephson junctions and a SQUID magnetometer

Take the niobium gap $\Delta_0=1.55$ meV.

(a) Using the Ambegaokar–Baratoff relation $I_cR_n=\pi\Delta_0/2e$ (§4.4), find $I_cR_n$ and the critical current of a Nb/AlO$_x$/Nb tunnel junction with normal-state resistance $R_n=10\ \Omega$.

(b) The junction is irradiated at 70 GHz. At what voltages do the first three Shapiro steps appear? What frequency would put the first step at 1 mV?

(c) Two such junctions form a dc SQUID with a pickup loop of area $A=1.0\ \text{mm}^2$. What change in perpendicular magnetic field moves the SQUID through one period of its response? If the flux noise is $10^{-6}\Phi_0/\sqrt{\text{Hz}}$, what is the field noise? Compare with the amplitude of typical magnetotelluric signals at 1 Hz (of order 0.1–1 nT) and with the Earth's field.

*Answer form:* $I_cR_n$ in mV and $I_c$ in mA; three voltages in μV and a frequency in GHz; a field period in nT and a noise in fT/$\sqrt{\text{Hz}}$.

---

### Problem 6 ★★ Niobium is type II, aluminium is type I

Pure niobium has upper critical field $B_{c2}(0)\approx0.40$ T and penetration depth $\lambda_L=39$ nm. Aluminium has $\xi_0=1.6\ \mu$m and $\lambda_L=16$ nm.

(a) From $B_{c2}=\Phi_0/2\pi\xi_{\rm GL}^2$ (§4.1), find $\xi_{\rm GL}(0)$ for niobium, then $\kappa$. Classify both metals.

(b) In GL theory $B_{c2}=\sqrt2\,\kappa\,B_c$, where $B_c$ is the thermodynamic critical field. Predict $B_c$ for niobium and compare with the measured 0.20 T.

(c) Estimate the spacing of the triangular vortex lattice in niobium at $B=0.2$ T, given that each vortex carries one flux quantum.

(d) NbTi magnet wire has $B_{c2}\approx14$ T at 4.2 K. What coherence length does this imply, and why must magnet conductors be strongly disordered alloys?

*Answer form:* $\xi_{\rm GL}$ in nm, $\kappa$, $B_c$ in T, a spacing in nm, a length in nm and one sentence.

---

### Problem 7 ★★ Bloch's $T^{3/2}$ law in iron

Iron is a ferromagnet with spin-wave stiffness $D\approx280\ \text{meV Å}^2$ (neutron scattering, low temperature), atomic density $n_{\rm Fe}=8.49\times10^{28}\ \text{m}^{-3}$ and moment $2.2\,\mu_B$ per atom at $T=0$.

(a) Starting from the quadratic dispersion (5.4), $\hbar\omega=Dk^2$, show that the thermal magnon density is $n_{\rm mag}=\zeta(\tfrac32)\,(k_BT/4\pi D)^{3/2}$.

(b) Each magnon lowers the moment by $g\mu_B=2\mu_B$. Compute the fractional reduction of the magnetisation, $\Delta M/M_0$, at 77 K, 300 K and 600 K.

(c) Compare the 300 K value with the measured ratio of the saturation magnetisations of iron at room temperature and at $T\to0$, about 0.98. Over what range of temperature should you trust the result, and why? (Compute the typical thermal magnon wavenumber $k_T=\sqrt{k_BT/D}$ at 300 K and compare with the Brillouin-zone size, about $2\ \text{Å}^{-1}$.)

*Answer form:* a derivation for (a), three percentages for (b), and a number and two sentences for (c).

---

### Problem 8 ★★ Solving the transverse-field Ising chain

(a) Starting from (6.2), write the Hamiltonian for each pair $(k,-k)$ with $0<k<\pi$ as a $2\times2$ matrix in the space $\{\lvert0\rangle,c_k^\dagger c_{-k}^\dagger\lvert0\rangle\}$ (plus the singly occupied states), and show that its eigenvalues give (6.3).

(b) Show that the ground-state energy per site of the infinite chain is $e_0(h)=-\frac{1}{2\pi}\int_0^{2\pi}\sqrt{J^2+h^2-2Jh\cos k}\;dk$, that $e_0$ is symmetric under the exchange $J\leftrightarrow h$ (the Kramers–Wannier duality of §6), and that $e_0=-4J/\pi$ at $h=J$.

(c) Compute $e_0$ numerically at $h=0.5J$ and $h=2J$, and check that the two results are related by the symmetry of (b).

(d) Show that at $h=J$ the dispersion is linear at small $k$ and find the velocity in units of $Ja/\hbar$.

*Answer form:* a derivation for (a) and (b), numbers in units of $J$ for (c), and a velocity for (d).

---

### Problem 9 ★★★ Computational: level statistics and the onset of many-body localisation

Extend the exact-diagonalisation approach of `code/01_tfim_exact_diagonalisation.py` to the random-field Heisenberg chain of §8.2,

$$
H=J\sum_{i=1}^{L}\mathbf S_i\cdot\mathbf S_{i+1}+\sum_{i=1}^{L}h_iS^z_i,\qquad h_i\ \text{uniform in }[-W,W],
$$

with periodic boundaries, $L=12$, spin-½ operators $\mathbf S_i$ (dimensionless) and $J=1$.

(a) The Hamiltonian conserves $S^z_{\rm tot}$. Build it in the $S^z_{\rm tot}=0$ sector (dimension 924) and diagonalise it fully.

(b) For $W\in\{0.5,1,2,3,4,6,8\}$, average the ratio $r_n$ of (8.2) over the middle third of the spectrum and over 40 disorder realisations. Plot $\langle r\rangle$ against $W$ with the GOE and Poisson values.

(c) Where does the crossover lie? Why should you use only one $S^z_{\rm tot}$ sector, and why is the $W\to0$ limit not a good test of GOE statistics?

(d) Explain why a crossover at $L=12$ does not establish a phase transition, citing the finite-size drift discussed in §8.2.

*Answer form:* a script, a plot or table of $\langle r\rangle(W)$ with error bars, an estimate of the crossover disorder, and a paragraph for (c) and (d).

---

### Problem 10 ★★ Mean-field theory of the Bose–Hubbard model

Decouple the hopping term of (10.1) as $b_i^\dagger b_j\to\phi^*b_j+b_i^\dagger\phi-\lvert\phi\rvert^2$ with a uniform order parameter $\phi=\langle b_i\rangle$, so that each site has the Hamiltonian $H_i=-zJ(\phi^*b_i+\phi b_i^\dagger)+zJ\lvert\phi\rvert^2+\tfrac U2n_i(n_i-1)-\mu n_i$, with $z$ the number of nearest neighbours.

(a) Treat the $\phi$ terms in second-order perturbation theory about the Mott state with $n$ atoms per site and show that the Mott state becomes unstable when

$$
\frac{1}{zJ}=\frac{n+1}{Un-\mu}+\frac{n}{\mu-U(n-1)} .
$$

(b) For $n=1$ show that the lobe's tip is at $\mu/U=\sqrt2-1$ and $(U/zJ)_c=3+2\sqrt2$.

(c) For the cubic lattice ($z=6$), compare this with quantum Monte Carlo, $(U/J)_c=29.34$, and with $U/J=34.5$ at the lattice depth $13E_r$ in Example 4. Is mean-field theory more or less accurate in three dimensions than in one, and why?

*Answer form:* a derivation for (a) and (b); the numbers $(U/J)_c^{\rm MF}$ and the QMC value of $U/zJ$, and two sentences for (c).

---

### Problem 11 ★ Coherent backscattering in seismology and weak localisation in metals

(a) In an isotropic two-dimensional diffuse field (for instance surface waves in the coda), the correlation between the field at two points a distance $r$ apart is proportional to $J_0(kr)$, with $k=2\pi/\lambda$. Explain why the coda intensity at a receiver at distance $r$ from the source is enhanced by the factor $1+J_0(kr)^2$ relative to its incoherent value.

(b) Find the full width at half maximum of the enhanced spot and the radius of its first zero, in units of $\lambda$. For waves of speed 1.0 km/s at 20 Hz, give both in metres. Why does Larose et al.'s observation (§9.5) require a source that can be repeated at exactly the same point?

(c) For a two-dimensional metal film with phase-coherence length $L_\phi=1\ \mu$m and mean free path $\ell=10$ nm, compute the weak-localisation correction (9.8) and its size relative to a sheet conductance of 0.01 S (a sheet resistance of 100 Ω). Find the field scale $\hbar/4eL_\phi^2$ at which a perpendicular field destroys the correction.

(d) Explain in two or three sentences how the reciprocity that produces coherent backscattering also underlies the recovery of Green's functions from ambient noise cross-correlation.

*Answer form:* an argument for (a); numbers in units of $\lambda$ and in metres for (b); a conductance in S, a fraction and a field in mT for (c); a short paragraph for (d).

---

### Problem 12 ★★★ Computational: DMRG for the Heisenberg chain

Modify `code/02_dmrg_tfim.py` to find the ground state of the open spin-½ Heisenberg chain $H=J\sum_{i=1}^{L-1}\mathbf S_i\cdot\mathbf S_{i+1}$ with $J=1$.

(a) Write the MPO. Using $\mathbf S_i\cdot\mathbf S_j=\tfrac12(S_i^+S_j^-+S_i^-S_j^+)+S_i^zS_j^z$, show that it needs bond dimension 5, and give $W$ in the same convention as `tfim_mpo`.

(b) Check your DMRG against exact diagonalisation for $L=12$.

(c) Compute $E_0(L)$ for $L=20,40,60,80,100$ at $\chi=64$. Fit $E_0(L)=e_\infty L+b+c/L$ and compare $e_\infty$ with the Bethe-ansatz value $\tfrac14-\ln2$. Estimate the error from $\chi$ by repeating $L=100$ at $\chi=16,32,96$.

(d) Fit the entanglement entropy at $L=100$ to (7.4) with open boundaries. Do you recover $c=1$? Why do the even and odd bonds give different answers?

*Answer form:* the MPO, a table of energies, $e_\infty$ to six digits with an error estimate, fitted values of $c$, and a sentence on the even–odd effect. Expect a run time of a few minutes.

---

### Problem 13 ★★★ Computational: localisation in a correlated layered medium

Part B of `code/04_anderson_localisation.py` uses independent 1 m layers. Real well logs are correlated. Replace the independent layers by a Gaussian AR(1) sequence for the squared-slowness fluctuation,

$$
\eta_j=\rho\,\eta_{j-1}+\sqrt{1-\rho^2}\,\sigma\,\epsilon_j,\qquad \rho=e^{-d/a},\qquad c_j=\frac{c_0}{\sqrt{1+\eta_j}},
$$

an exponentially correlated medium (the von Kármán model with Hurst exponent ½), with layer thickness $d=1$ m, correlation length $a=5$ m, $\sigma=0.10$, $c_0=3000$ m/s and $\epsilon_j$ independent standard normal numbers.

(a) Show that the power spectrum of this piecewise-constant medium is

$$
S_\eta(q)=\sigma^2d\,\mathrm{sinc}^2\Big(\frac{qd}{2}\Big)\frac{1-\rho^2}{1-2\rho\cos qd+\rho^2},\qquad \mathrm{sinc}\,x=\frac{\sin x}{x}.
$$

(b) Compute the Lyapunov exponent $\gamma(f)$ at 10, 30, 60, 100, 200 and 400 Hz by transfer matrices and compare with (9.7).

(c) Show that at low frequency correlation enhances $\gamma$ over the independent-layer value by $(1+\rho)/(1-\rho)\approx2a/d$, and that at high frequency ($k_0a\gg1$, $k_0d\ll1$) $\gamma$ tends to the constant $\sigma^2/16a$. What does a frequency-independent amplitude decay rate imply for the apparent quality factor $Q$ of the stratigraphic filter, and how could it be confused with intrinsic attenuation?

*Answer form:* a derivation for (a), a table of $\gamma$, theory, ratio and $\xi_{\rm loc}=1/\gamma$ in km, and analytic limits and two or three sentences for (c).

---

### Problem 14 ★★ Criticise: a claim of room-temperature superconductivity

A preprint reports room-temperature superconductivity at ambient pressure in a new copper-substituted compound. The evidence is: (i) four-probe resistance falls by a factor of 10 near 380 K, to a value limited by the instrument; (ii) a video in which one edge of a flake lifts off a permanent magnet while the other edge stays in contact; (iii) zero-field-cooled magnetisation that is negative below 380 K; (iv) one sample, from one group; the authors cite "BCS theory with strong electron–phonon coupling" as the mechanism.

Write a referee report of about 300–400 words. Say which signatures of §3.3 the evidence does and does not establish, what alternative explanations fit each item, what measurements would be decisive, and whether the proposed mechanism is plausible given (3.13) and what you know about $\omega_D$ and $\lambda$ in conventional superconductors.

*Answer form:* a structured critique with a recommendation.
