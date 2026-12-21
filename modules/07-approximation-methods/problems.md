# Module 07: Problems

Difficulty marks are defined in [the notation page](../notation.md). Equation numbers refer to the [module notes](README.md). Unless a problem says otherwise, use $E_h = 27.2114$ eV, $a_0 = 0.529177$ Å, $\hbar = 1.05457\times10^{-34}$ J s, $e = 1.60218\times10^{-19}$ C, $m_e = 9.10938\times10^{-31}$ kg. Solutions are in [solutions.md](solutions.md).

| # | Topic | Mark | Type |
|---|---|---|---|
| 1 | Anharmonic oscillator to second order | ★ | analytic |
| 2 | Finite size of the proton in hydrogen and muonic hydrogen | ★★ | real system |
| 3 | Linear Stark effect of hydrogen $n=2$ | ★★ | real system |
| 4 | Rotational splitting of ${}_0T_2$ and ${}_0S_2$ | ★★ | real system |
| 5 | Hellmann–Feynman: hydrogen expectation values and a loaded string | ★★ | analytic |
| 6 | Gaussian trial function for hydrogen | ★ | analytic |
| 7 | Neutrons bouncing in the Earth's gravity | ★★ | real system |
| 8 | Field emission from tungsten | ★★ | real system |
| 9 | Mode spacing and ray travel time | ★★★ | computational |
| 10 | Born–Oppenheimer and the isotopologues of hydrogen | ★★ | real system |
| 11 | Large-order behaviour: a toy integral and an excited state | ★★★ | computational |
| 12 | Four claims to criticise | ★★ | explain |
| 13 | London dispersion force from coupled oscillators; argon | ★★ | real system |

---

## Problem 1 ★ Anharmonic oscillator to second order

**Given.** $\hat H = \tfrac12\hat p^2 + \tfrac12\hat x^2 + g\hat x^4$ in units $\hbar = m = \omega = 1$, with $\hat x = (\hat a+\hat a^\dagger)/\sqrt2$, $\hat a\lvert n\rangle = \sqrt n\lvert n-1\rangle$, $\hat a^\dagger\lvert n\rangle = \sqrt{n+1}\lvert n+1\rangle$. Here $g$ is the dimensionless quartic coupling and $\lvert n\rangle$ the oscillator eigenstates with $E_n^{(0)} = n+\tfrac12$.

**Find.**

(a) The first-order shift $E_n^{(1)}$ of every level, as a polynomial in $n$.

(b) The second-order shift $E_0^{(2)}$ of the ground state, as a rational multiple of $g^2$. Confirm the coefficients $\tfrac34$ and $-\tfrac{21}8$ of (7.2).

(c) Use (a) to find the first-order correction to the spacing $E_{n+1}-E_n$ between adjacent levels. For which $n$, at given $g$, does it cease to be small compared with the unperturbed spacing $\hbar\omega = 1$? Give the scaling of that $n$ with $g$.

## Problem 2 ★★ Finite size of the proton in hydrogen and muonic hydrogen

**Given.** The proton is not a point charge. Its charge distribution has root-mean-square radius $r_p\equiv\langle r^2\rangle^{1/2}_{\rm charge} = 0.841$ fm. The lepton–proton potential therefore differs from $-e^2/(4\pi\varepsilon_0r)$ at distances $r\lesssim r_p$, which is five orders of magnitude smaller than the Bohr radius.

**Find.**

(a) Show by first-order perturbation theory that an $s$ state with density at the origin $\lvert\psi(0)\rvert^2$ is shifted by

$$
\Delta E = \frac{2\pi}{3}\,\frac{e^2}{4\pi\varepsilon_0}\,\lvert\psi(0)\rvert^2\,r_p^2 ,
$$

independently of the shape of the charge distribution. State the approximation made. (Hint: $\nabla^2r^2 = 6$ and Poisson's equation.)

(b) Evaluate $\Delta E$ for the $1S$ state of ordinary hydrogen, in eV and in MHz. Use $\lvert\psi_{nS}(0)\rvert^2 = 1/(\pi n^3a^3)$ with $a$ the Bohr radius for the appropriate reduced mass.

(c) In muonic hydrogen the electron is replaced by a muon, $m_\mu = 206.768\,m_e$; the proton mass is $1836.15\,m_e$. Evaluate $\Delta E$ for the $2S$ state in meV, and the coefficient $k$ in $\Delta E = k\,r_p^2$ in meV fm$^{-2}$. By what factor is muonic hydrogen more sensitive to $r_p$ than electronic hydrogen in the same state?

(d) Before 2010 the accepted radius, from electronic hydrogen spectroscopy and electron scattering, was 0.877 fm. By how much (in meV) does the predicted $2S$ shift in muonic hydrogen differ between 0.877 fm and 0.841 fm? Comment.

## Problem 3 ★★ Linear Stark effect of hydrogen $n=2$

**Given.** Hydrogen radial functions $R_{20} = \tfrac{1}{\sqrt2}a_0^{-3/2}(1-\tfrac{r}{2a_0})e^{-r/2a_0}$, $R_{21} = \tfrac{1}{2\sqrt6}a_0^{-3/2}\tfrac{r}{a_0}e^{-r/2a_0}$, and $Y_0^0 = 1/\sqrt{4\pi}$, $Y_1^0 = \sqrt{3/4\pi}\cos\theta$. A uniform field $\mathcal E$ along $z$ adds $\hat V = e\mathcal E\hat z$. Ignore spin, fine structure and the Lamb shift until part (d).

**Find.**

(a) Use symmetry to identify which of the 16 matrix elements of $\hat V$ in the $n=2$ subspace can be non-zero.

(b) Compute $\langle200\vert\hat z\vert210\rangle$ and hence the first-order energies and the good zeroth-order states.

(c) For $\mathcal E = 5\times10^5$ V/m (5 kV/cm) give the splitting between the outer components in eV and in GHz, and the permanent dipole moment of the shifted states in C m and in debye (1 D $= 3.33564\times10^{-30}$ C m).

(d) The real $n=2$ level is not exactly degenerate: $2P_{3/2}$ lies 10.97 GHz above $2P_{1/2}$, and $2S_{1/2}$ lies 1.058 GHz above $2P_{1/2}$ (the Lamb shift). Without further calculation, describe how the Stark shift of $n=2$ depends on $\mathcal E$ for (i) $3e\mathcal Ea_0\ll h\times1$ GHz, (ii) $3e\mathcal Ea_0\gg h\times11$ GHz. Give the field strengths that separate the regimes.

## Problem 4 ★★ Rotational splitting of ${}_0T_2$ and ${}_0S_2$

**Given.** The Earth's sidereal rotation period is 86 164 s. The degenerate frequencies of the two gravest multiplets are $f_0({}_0S_2) = 0.3093$ mHz and $f_0({}_0T_2) = 0.3793$ mHz. The Coriolis splitting is given by (2.6), $\omega_m = \omega_0 - m\beta\Omega$, where $\beta = \langle\hat S_z\rangle_\rho/m$ and $\hat S_z$ is the spin-1 operator $\mathbf s\mapsto i\hat{\mathbf z}\times\mathbf s$ acting on the displacement field.

**Find.**

(a) A toroidal eigenfunction has the form $\mathbf s = W(r)\,\hat{\mathbf L}Y_\ell^m$, where $\hat{\mathbf L} = -i\,\mathbf r\times\nabla$. Argue that such a field has orbital angular momentum quantum number $L=\ell$, spin $S=1$ and total $J=\ell$. Then use the projection theorem $\langle\hat S_z\rangle = m\,\langle\hat{\mathbf J}\cdot\hat{\mathbf S}\rangle/[J(J+1)]$ to show $\beta = 1/[\ell(\ell+1)]$.

(b) Compute the spacing in $\mu$Hz between adjacent singlets of ${}_0T_2$, the fractional splitting, and the minimum record length needed to resolve adjacent singlets.

(c) For ${}_0S_2$ take $\beta = 0.40$. List the five singlet frequencies in mHz. If the quality factor of the mode is $Q = 500$, what is the linewidth $f_0/Q$ and is the multiplet resolved in principle?

(d) An atom with a $J=2$ level and magnetic moment $\mu_B$ per unit $m$ (Bohr magneton, $\mu_B/h = 13.996$ GHz/T) shows the same five-line pattern in a magnetic field. State the precise mathematical reason the two patterns are identical in form. What field would give a Zeeman spacing equal in frequency to the ${}_0S_2$ singlet spacing?

## Problem 5 ★★ Hellmann–Feynman: hydrogen expectation values and a loaded string

**Given.** Hydrogen-like levels $E_n = -m\kappa^2/(2\hbar^2n^2)$ with $\kappa = Ze^2/4\pi\varepsilon_0$ and $n = n_r+\ell+1$, where $n_r$ is the number of radial nodes. The radial Hamiltonian for angular momentum $\ell$ is $\hat H_\ell = -\tfrac{\hbar^2}{2m}\tfrac{d^2}{dr^2} + \tfrac{\hbar^2\ell(\ell+1)}{2mr^2} - \tfrac\kappa r$ acting on $u(r) = rR(r)$.

**Find.**

(a) $\langle1/r\rangle$ in the state $(n,\ell)$ by differentiating with respect to $\kappa$.

(b) $\langle1/r^2\rangle$ by differentiating with respect to $\ell$, treated as a continuous parameter at fixed $n_r$. Justify this step.

(c) Use (a) to prove the virial theorem $\langle\hat T\rangle = -E_n$ for hydrogen.

(d) A uniform string of length $L$, tension $\tau$ and mass per unit length $\rho_0$, fixed at both ends, has modes $u_n = \sin(n\pi x/L)$, $\omega_n = (n\pi/L)\sqrt{\tau/\rho_0}$. A small bead of mass $M\ll\rho_0L$ is attached at $x_0$. Use the generalised Hellmann–Feynman relation of Section 3 to find $\delta\omega_n/\omega_n$ to first order in $M$. Identify the sensitivity kernel, and explain in one sentence why a bead at a node has no effect.

## Problem 6 ★ Gaussian trial function for hydrogen

**Given.** The hydrogen-atom Hamiltonian in atomic units, $\hat H = -\tfrac12\nabla^2 - 1/r$, and the trial function $\psi_\alpha(r) = (2\alpha/\pi)^{3/4}e^{-\alpha r^2}$ with variational parameter $\alpha>0$ (units $a_0^{-2}$).

**Find.**

(a) $E(\alpha)$, the optimal $\alpha$, and the variational energy in $E_h$ and eV. What fraction of the exact binding energy is recovered?

(b) The values of $\lvert\psi(0)\rvert^2$, $\langle1/r\rangle$ and $\langle r\rangle$ for the optimal Gaussian, compared with the exact $1/\pi$, $1$ and $\tfrac32$ (atomic units). Explain the pattern of errors using (4.2). (The contact density $\lvert\psi(0)\rvert^2$ is what the hyperfine splitting and Problem 2 depend on.)

## Problem 7 ★★ Neutrons bouncing in the Earth's gravity

**Given.** An ultracold neutron ($m_n = 1.67493\times10^{-27}$ kg) moves vertically above a perfectly reflecting horizontal mirror at $z=0$ in the potential $V = m_ngz$, $g = 9.80665\ \text{m s}^{-2}$. The exact energies are $E_n = m_ngz_0\,\lvert a_n\rvert$ where $z_0 = (\hbar^2/2m_n^2g)^{1/3}$ and $a_n = -2.3381, -4.0879, -5.5206$ are the first three zeros of $\operatorname{Ai}$.

**Find.**

(a) The Bohr–Sommerfeld condition for this problem, with the correct Maslov index, and the resulting formula for $E_n$, $n = 1,2,\dots$

(b) $z_0$ in $\mu$m; the WKB and exact energies of the lowest three states in peV; and the classical turning heights. What is the percentage error of WKB for each state?

(c) The frequency $(E_2-E_1)/h$, and the temperature $E_1/k_B$. Why can these states be observed at all, given that the apparatus is at room temperature?

## Problem 8 ★★ Field emission from tungsten

**Given.** Electrons at the Fermi level of a metal lie an energy $W$ (the work function) below the vacuum level. A strong electric field $\mathcal E$ normal to the surface turns the potential step into a triangular barrier, $V(x) - E = W - e\mathcal Ex$ for $x>0$. For tungsten $W = 4.5$ eV.

**Find.**

(a) The WKB transmission probability $T(\mathcal E)$ in closed form (the Fowler–Nordheim exponent).

(b) $T$ and the barrier width for $\mathcal E = 5.0$ V/nm and for $4.5$ V/nm. By what factor does a 10% reduction in field reduce the current?

(c) Is the WKB condition (5.5) satisfied in the barrier? Where does it fail, and does the failure matter?

(d) In a scanning tunnelling microscope the barrier is approximately rectangular, of height $W$ and width $d$. By what factor does the tunnel current change when $d$ changes by 0.1 Å?

## Problem 9 ★★★ Mode spacing and ray travel time (computational)

**Given.** The quantisation condition (5.10), $\omega\tau(p) = 2\pi(n+\tfrac14)$ with $p = (\ell+\tfrac12)/\omega$, $\tau = T - p\Delta$ and $d\tau/dp = -\Delta$. Here $T(p)$ and $\Delta(p)$ are the travel time and angular epicentral distance of one surface-to-surface leg of the ray with parameter $p$.

**Find.**

(a) By differentiating (5.10), show that

$$
\Big(\frac{\partial\omega}{\partial n}\Big)_\ell = \frac{2\pi}{T}, \qquad \Big(\frac{\partial\omega}{\partial\ell}\Big)_n = \frac{\Delta}{T} .
$$

Interpret both. What is the quantum-mechanical analogue of the first?

(b) For a uniform sphere of radius $a$ and shear speed $\beta$, write $T(p)$ and $\Delta(p)$ in closed form.

(c) Extend `code/02_wkb_quantisation_tunnelling_rays.py`: using the exact toroidal eigenfrequencies $x = \omega a/\beta$ of the uniform sphere, estimate both derivatives by centred differences for $(\ell,n) = (20,3), (20,6), (60,3), (60,6)$ and compare with $2\pi/T$ and $\Delta/T$ evaluated at $p = (\ell+\tfrac12)/\omega$. Report the agreement, and give $T$ in seconds and $\Delta$ in degrees for $(20,3)$ when $a = 6371$ km, $\beta = 5$ km/s.

(d) Explain how these two relations let one read ray travel times off a table of eigenfrequencies.

## Problem 10 ★★ Born–Oppenheimer and the isotopologues of hydrogen

**Given.** Spectroscopic constants of $\mathrm H_2$ in its ground electronic state: $\omega_e = 4401.21\ \text{cm}^{-1}$, $\omega_ex_e = 121.34\ \text{cm}^{-1}$, with vibrational term values $G(v) = \omega_e(v+\tfrac12) - \omega_ex_e(v+\tfrac12)^2$. Measured dissociation energy from the lowest level: $D_0(\mathrm H_2) = 36\,118.07\ \text{cm}^{-1}$. Atomic masses: H 1.007825 u, D 2.014102 u. Measured values for comparison: $D_0(\mathrm{HD}) = 36\,405.78\ \text{cm}^{-1}$, $D_0(\mathrm D_2) = 36\,748.36\ \text{cm}^{-1}$. $1\ \text{cm}^{-1} = 0.123984$ meV; $k_B\times300\ \text{K} = 208.5\ \text{cm}^{-1}$.

**Find.**

(a) Within the Born–Oppenheimer approximation, how do $\omega_e$ and $\omega_ex_e$ scale with the reduced mass $\mu$? Justify each.

(b) The well depth $D_e$ of the common potential curve, and predictions for $D_0(\mathrm{HD})$ and $D_0(\mathrm D_2)$. Compare with the measurements and comment on the size of the residuals.

(c) The zero-point energy change of the exchange reaction $\mathrm H_2 + \mathrm D_2\to2\,\mathrm{HD}$, and an estimate of its equilibrium constant at 300 K, given that the classical (high-temperature) value is 4. State what the estimate neglects.

(d) Explain in two or three sentences why this calculation is the prototype of equilibrium stable-isotope geochemistry.

## Problem 11 ★★★ Large-order behaviour: a toy integral and an excited state (computational)

**Given.** The "zero-dimensional field theory"

$$
Z(g) = \frac{1}{\sqrt{2\pi}}\int_{-\infty}^{\infty}e^{-x^2/2 - gx^4}\,dx ,
$$

with $g>0$ a dimensionless coupling, and script `code/01_anharmonic_series_divergence.py`.

**Find.**

(a) Expand $e^{-gx^4}$ and integrate term by term to obtain $Z(g)\sim\sum_nc_ng^n$ with $c_n$ in closed form. Find the large-$n$ behaviour of $c_n$ and the radius of convergence. Why is the term-by-term integration illegitimate?

(b) Numerically, for $g = 0.01, 0.02, 0.05$: the order of optimal truncation and the best attainable error. Compare with $1/(16g)$ and $e^{-1/(16g)}$. Where does the number 16 come from? (Find the complex saddle points of the exponent.)

(c) Modify the recursion in script 01 to treat the first excited state, writing $\psi = x\,e^{-x^2/2}\sum_ng^nB_n(x)$. Obtain the first four coefficients of $E_1(g) = \tfrac32+\sum_n\epsilon_n^{(1)}g^n$, check the first against Problem 1(a), and test numerically the Bender–Wu prediction for level $K$,

$$
\epsilon_n^{(K)}\simeq(-1)^{n+1}\,\frac{12^K}{K!}\,\frac{\sqrt6}{\pi^{3/2}}\,3^n\,\Gamma\big(n+K+\tfrac12\big) .
$$

(d) Why should the large-order growth be the same, up to the factor shown, for every level?

## Problem 12 ★★ Four claims to criticise

For each statement say whether it is right, wrong or half right, and explain in a short paragraph, citing the relevant equation or section.

(a) "Perturbation theory in QED converges rapidly because $\alpha\approx1/137$ is small."

(b) "My one-parameter variational energy for helium is within 2% of experiment, so expectation values computed from the trial wavefunction are good to about 2%."

(c) "Helium through second-order perturbation theory gives $-79.12$ eV, below the experimental $-79.01$ eV. Since the ground-state energy is a lower bound to any estimate, there must be an arithmetic error."

(d) "Ray theory breaks down at caustics. The Bohr–Sommerfeld rule and its seismological counterpart (5.10) involve rays with turning points, which are caustics. So these quantisation rules cannot be trusted."

## Problem 13 ★★ London dispersion force from coupled oscillators; argon

**Given.** Model each of two atoms as an isotropic three-dimensional harmonic oscillator (the Drude model): a charge $q$ of mass $m$ bound to a fixed centre with natural frequency $\omega_0$. Its static polarisability is $\alpha = q^2/(m\omega_0^2)$; write $\alpha' = \alpha/4\pi\varepsilon_0$ (a volume). The atoms are a distance $R$ apart along $z$ and interact through (W3.1) with $e\to q$.

**Find.**

(a) The exact normal-mode frequencies of the coupled system and hence the exact ground-state energy as a function of $R$.

(b) Expand to leading order in $\alpha'/R^3$ to obtain London's formula $\Delta E = -\tfrac34\hbar\omega_0\,\alpha'^2/R^6$. Verify that second-order perturbation theory (1.4) gives the same result, and say why first order vanishes.

(c) For argon, $\alpha' = 1.641\ \text{Å}^3$ and take $\hbar\omega_0$ equal to the ionisation energy 15.76 eV. Compute $C_6$ in eV Å$^6$ and in atomic units ($E_ha_0^6$), and compare with the accurate value 64.3 atomic units. Evaluate $-C_6/R^6$ at the Ar–Ar equilibrium separation 3.76 Å using both values, and compare with the measured well depth 12.3 meV.

(d) Is the expansion parameter $\alpha'/R^3$ small at 3.76 Å? What physics, absent from the model, determines the equilibrium separation?
