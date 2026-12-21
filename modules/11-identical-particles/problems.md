# Module 11: Problems

Difficulty marks are defined in [the notation page](../notation.md). Equation numbers refer to the [module notes](README.md). Unless a problem says otherwise, use $E_h = 27.2114$ eV, $a_0 = 0.529177$ Å, $\hbar = 1.05457\times10^{-34}$ J s, $k_B = 1.38065\times10^{-23}$ J/K, $m_e = 9.10938\times10^{-31}$ kg, $m_u = 1.66054\times10^{-27}$ kg, $c = 2.99792\times10^8$ m/s, $G = 6.6743\times10^{-11}\ \text{m}^3\text{kg}^{-1}\text{s}^{-2}$, $e^2/4\pi\varepsilon_0 = 14.400$ eV Å, $M_\odot = 1.988\times10^{30}$ kg, $R_\odot = 6.957\times10^8$ m. Solutions are in [solutions.md](solutions.md).

| # | Topic | Mark | Type |
|---|---|---|---|
| 1 | Counting and exchange for two particles in a trap | ★ | analytic |
| 2 | Operator algebra; when is a pair of fermions a boson? | ★ | analytic |
| 3 | Exchange splitting in He and $\mathrm{Li}^+$ | ★★ | real system |
| 4 | The exchange hole and the Dirac exchange energy; sodium | ★★ | analytic, real system |
| 5 | The XX spin chain by Jordan–Wigner | ★★ | analytic |
| 6 | Hartree–Fock for the Hubbard dimer: breaking symmetry | ★★ | analytic |
| 7 | From Sirius B to a neutron star | ★★ | real system |
| 8 | Intensity interferometry of Sirius | ★★ | real system |
| 9 | LDA exchange and self-interaction in H and He | ★★ | real system |
| 10 | Compressed iron and the density deficit of the inner core | ★★ | real system |
| 11 | Six claims to criticise | ★★ | explain |
| 12 | $\mathrm H^-$ and $\mathrm{Li}^+$ in Hartree–Fock and beyond | ★★★ | computational |
| 13 | The Hubbard ring: from band to Heisenberg magnet | ★★★ | computational |

---

## Problem 1 ★ Counting and exchange for two particles in a trap

**Given.** Two non-interacting particles of mass $m$ in a one-dimensional harmonic trap of angular frequency $\omega$, one in the oscillator state $n=0$ and one in $n=1$. The oscillator length is $a_{\rm ho} = \sqrt{\hbar/m\omega}$, and $\langle n\vert\hat x\vert n+1\rangle = a_{\rm ho}\sqrt{(n+1)/2}$, $\langle n\vert\hat x^2\vert n\rangle = (n+\tfrac12)\,a_{\rm ho}^2$.

**Find.**

(a) The mean square separation $\langle(x_1-x_2)^2\rangle$ in units of $a_{\rm ho}^2$ for distinguishable particles, for identical spinless bosons, and for identical fermions in the same spin state. Use (1.9).

(b) The joint probability density at coincidence, $\lvert\Psi(x,x)\rvert^2$, for the three cases, as a multiple of $\lvert\phi_0(x)\phi_1(x)\rvert^2$.

(c) The number of distinct states of $N=3$ particles in $M=5$ orbitals for distinguishable particles, bosons and fermions.

(d) Whether each of the following is a boson or a fermion: ${}^6$Li atom, ${}^7$Li atom, ${}^{23}$Na atom, ${}^{40}$K atom, the deuteron, the deuterium atom, the $\mathrm H_2$ molecule.

## Problem 2 ★ Operator algebra; when is a pair of fermions a boson?

**Given.** Operators $\hat a_\alpha$ obeying either (3.3) or (3.5), with $\hat n_\alpha = \hat a_\alpha^\dagger\hat a_\alpha$ and $\hat N = \sum_\alpha\hat n_\alpha$.

**Find.**

(a) Show that $[\hat n_\alpha,\hat a_\beta^\dagger] = \delta_{\alpha\beta}\,\hat a_\beta^\dagger$ for both statistics. State what this says about $\hat a_\beta^\dagger$ acting on an eigenstate of $\hat n_\beta$.

(b) Show that $\hat n_\alpha\hat n_\beta-\delta_{\alpha\beta}\hat n_\alpha = \hat a_\alpha^\dagger\hat a_\beta^\dagger\hat a_\beta\hat a_\alpha$ for both statistics. This is the step used to derive (3.11).

(c) Show that $[\hat N,\hat a_\alpha^\dagger\hat a_\beta] = 0$ and hence that any Hamiltonian of the form (3.9) plus (3.11) conserves particle number.

(d) For two fermion orbitals define the pair operator $\hat b^\dagger = \hat c_1^\dagger\hat c_2^\dagger$. Compute $[\hat b,\hat b^\dagger]$ in terms of $\hat n_1$ and $\hat n_2$. Under what condition does a pair of fermions behave as a boson? Give a one-sentence physical reading for a ${}^4$He atom and for a Cooper pair.

## Problem 3 ★★ Exchange splitting in He and $\mathrm{Li}^+$

**Given.** Hydrogenic radial functions in atomic units for nuclear charge $Z$: $R_{1s} = 2Z^{3/2}e^{-Zr}$, $R_{2s} = (Z^{3/2}/\sqrt2)(1-\tfrac12Zr)\,e^{-Zr/2}$. For two $s$ orbitals the exchange integral (2.3) reduces to $K = \int_0^\infty\!\int_0^\infty\rho(r_1)\rho(r_2)\,r_>^{-1}\,dr_1dr_2$ with $\rho(r) = r^2R_{1s}(r)R_{2s}(r)$ and $r_>$ the larger of $r_1,r_2$. Measured intervals between the $1s2s\,{}^1S_0$ and $1s2s\,{}^3S_1$ levels: 0.796 eV in He; 1.902 eV in $\mathrm{Li}^+$ (levels at 59.021 and 60.923 eV above the $\mathrm{Li}^+$ ground state).

**Find.**

(a) The "charge" $q(r) = \int_0^r\rho(r')\,dr'$ in closed form, and its value as $r\to\infty$. Explain the latter without calculation.

(b) $K$ as a rational multiple of $ZE_h$, using $K = 2\int_0^\infty\rho(r)\,q(r)\,r^{-1}\,dr$.

(c) The first-order prediction $2K$ for the singlet–triplet splitting of He and of $\mathrm{Li}^+$ in eV, and the ratio of measured to predicted in each case.

(d) The energies of a helium-like ion have an expansion in $1/Z$: $E = Z^2\epsilon_0+Z\epsilon_1+\epsilon_2+O(1/Z)$ in units of $E_h$. Identify which term $2K$ is. Use the two data points to estimate the $\epsilon_2$ contribution to the splitting, and predict the splitting in $\mathrm{Be}^{2+}$.

## Problem 4 ★★ The exchange hole and the Dirac exchange energy; sodium

**Given.** A free Fermi gas with $n_\uparrow = n_\downarrow = k_F^3/6\pi^2$. For electrons of one spin, the one-body density matrix is $G(\mathbf r)\equiv\langle\hat\psi_\uparrow^\dagger(\mathbf r)\hat\psi_\uparrow(\mathbf 0)\rangle = \int_{k<k_F}e^{-i\mathbf k\cdot\mathbf r}\,d^3k/(2\pi)^3$ and the pair distribution is $g_{\uparrow\uparrow}(r) = 1-\lvert G(r)\rvert^2/n_\uparrow^2$. You may use $\int_0^\infty j_1(x)^2\,x^{-1}dx = \tfrac14$.

**Find.**

(a) $G(r)$ in closed form, confirming (8.7).

(b) Show, without integrating Bessel functions, that $n_\uparrow\int[1-g_{\uparrow\uparrow}(r)]\,d^3r = 1$: the exchange hole contains exactly one electron.

(c) Each electron interacts with its own exchange hole. Show that the resulting energy per electron is $\epsilon_x = -\tfrac{3}{4\pi}(e^2/4\pi\varepsilon_0)\,k_F$, and that this is the expression in (6.8).

(d) For sodium, $n = 2.65\times10^{28}\ \text{m}^{-3}$. Evaluate $\epsilon_x$ and the mean kinetic energy per electron $\tfrac35E_F$ in eV. Comment on what the comparison says about the phrase "free-electron metal".

## Problem 5 ★★ The XX spin chain by Jordan–Wigner

**Given.** An open chain of $M$ spins $\tfrac12$ with $\hat H = -\tfrac12J\sum_{j=1}^{M-1}(X_jX_{j+1}+Y_jY_{j+1})$, $J>0$ an energy.

**Find.**

(a) The fermionic form of $\hat H$ under (3.14).

(b) Its single-particle energies $\varepsilon_k$ and orbitals, $k=1,\dots,M$. (You have met this matrix as the dynamical matrix of a string of beads with fixed ends.)

(c) The ground-state energy for $M=6$ in units of $J$, to five figures, and the total $z$-magnetisation $\tfrac12\sum_jZ_j$ of the ground state. Check against the value printed by script 01.

(d) Now close the chain into a ring by adding the bond between sites $M$ and 1. Show that $\sigma_M^+\sigma_1^- = -\hat c_M^\dagger\hat c_1\,\hat\Pi$, where $\hat\Pi = \prod_jZ_j = (-1)^{\hat N}$ and $\sigma^+ = \lvert1\rangle\langle0\rvert$. Deduce the boundary condition seen by the fermions for even and for odd $N$, and find the ground-state energy of the $M=4$ ring.

## Problem 6 ★★ Hartree–Fock for the Hubbard dimer: breaking symmetry

**Given.** The two-site Hubbard model (7.1) with two electrons. Consider the single determinant with the up-spin electron in $\cos\alpha\,\lvert1\rangle+\sin\alpha\,\lvert2\rangle$ and the down-spin electron in $\sin\alpha\,\lvert1\rangle+\cos\alpha\,\lvert2\rangle$, where $\lvert1\rangle,\lvert2\rangle$ are the site orbitals and $0\le\alpha\le\pi/4$.

**Find.**

(a) The energy $E(\alpha)$ of this determinant as a function of $s=\sin2\alpha$. Identify the value of $\alpha$ that gives restricted Hartree–Fock and confirm $E_{\rm RHF} = -2t+U/2$.

(b) The minimising $s$ and the minimum energy $E_{\rm UHF}$ for all $U/t$. Show that the solution changes character at $U_c = 2t$.

(c) For $U\gg t$ compare $E_{\rm UHF}$ with the exact ground-state energy from (7.2). What fraction of the superexchange energy does the broken-symmetry determinant recover?

(d) The site moment $\langle\hat n_{1\uparrow}-\hat n_{1\downarrow}\rangle$ and the expectation value $\langle\hat{\mathbf S}^2\rangle/\hbar^2$ in the unrestricted solution, using $\langle\hat{\mathbf S}^2\rangle/\hbar^2 = 1-\lvert\langle\phi_\uparrow\vert\phi_\downarrow\rangle\rvert^2$ for a determinant of one up and one down electron in spatial orbitals $\phi_\uparrow,\phi_\downarrow$. Evaluate $E_{\rm RHF}$, $E_{\rm UHF}$ and $E_{\rm exact}$ at $U=4t$. What has been gained and what lost by breaking the symmetry?

## Problem 7 ★★ From Sirius B to a neutron star

**Given.** Sirius B: $M = 1.018\,M_\odot$, $R = 0.008098\,R_\odot$, $\mu_e=2$. Measured gravitational redshift $80.65\pm0.77$ km/s. Neutron mass $m_n = 1.00866\,m_u$. The exact non-relativistic ($n=\tfrac32$ polytrope) radius of a cold white dwarf with $\mu_e=2$ is $R = 8826\ \text{km}\times(M/1.018\,M_\odot)^{-1/3}$ (Worked Example 3).

**Find.**

(a) Model a white dwarf as a uniform sphere of $N$ non-relativistic electrons and $N\mu_e$ nucleons, with kinetic energy $\tfrac35NE_F$ and gravitational energy $-\tfrac35GM^2/R$. Minimise the total energy over $R$ to obtain $R(M)$, and evaluate it for Sirius B. Compare with the polytrope and with the measurement.

(b) The gravitational redshift $GM/Rc$ of Sirius B in km/s, from the measured mass and radius.

(c) By inspecting how your result in (a) depends on the fermion mass and on the mass per fermion, scale the polytropic white-dwarf radius to a star of $1.4\,M_\odot$ made of neutrons. Give the radius in km.

(d) For that star compute the mean density, the Fermi wavenumber at mean density, the relativity parameter $x = \hbar k_F/m_nc$ and the compactness $GM/Rc^2$. An ideal neutron gas in Newtonian gravity would have a Chandrasekhar mass (5.12) with $\mu_em_u\to m_n$; evaluate it. The general-relativistic result for the ideal gas is $0.7\,M_\odot$ and pulsars of $2.08\pm0.07\,M_\odot$ are observed. Explain both discrepancies in a sentence each.

## Problem 8 ★★ Intensity interferometry of Sirius

**Given.** Sirius A: angular diameter $\theta_\star = 6.0$ milliarcseconds, effective temperature 9940 K. Observation at $\lambda = 500$ nm through a filter of width $\Delta\lambda = 1$ nm. The detectors and correlator have a resolving time $T_d = 10$ ns.

**Find.**

(a) The baseline at which $g^{(2)}-1$ first vanishes, and the value of $g^{(2)}-1$ at baselines of 5 m and 10 m for ideal (infinitely fast) detectors, from (8.8).

(b) The coherence time $\tau_c\approx1/\Delta\nu$ of the filtered light. The excess correlation survives only for delays within $\tau_c$; estimate the factor by which the measured $g^{(2)}-1$ is reduced when averaged over $T_d$.

(c) The mean number of photons per mode (per coherence volume and polarisation) of black-body light at this temperature and wavelength, $\delta = [e^{hc/\lambda k_BT}-1]^{-1}$. Why does the signal-to-noise ratio of an intensity interferometer depend on this number?

(d) A Michelson stellar interferometer of the same baseline must keep the two optical paths equal to a fraction of $\lambda$. To what tolerance must the paths of an intensity interferometer be matched? Relate your answer to the last paragraph of Section 8.2.

## Problem 9 ★★ LDA exchange and self-interaction in H and He

**Given.** Atomic units. Hydrogen atom: $n(r) = \pi^{-1}e^{-2r}$, one electron. Helium, approximated by the screened product of [Module 07](../07-approximation-methods/README.md): $n(r) = 2(\zeta^3/\pi)e^{-2\zeta r}$ with $\zeta = 27/16$. The Hartree energy of a density $N_e(\zeta^3/\pi)e^{-2\zeta r}$ is $E_H = \tfrac5{16}\zeta N_e^2$. LDA exchange for a spin-unpolarised density is $E_x^{\rm LDA}[n] = -C_x\int n^{4/3}d^3r$ with $C_x = \tfrac34(3/\pi)^{1/3}$; for a fully spin-polarised density it is $2^{1/3}$ times that expression.

**Find.**

(a) The exact exchange energy of the helium determinant and of the hydrogen atom, from (4.1). Explain why it is $-\tfrac12E_H$ for helium and $-E_H$ for hydrogen.

(b) $\int n^{4/3}d^3r$ for the exponential density, and hence $E_x^{\rm LDA}$ for helium. What fraction of the exact exchange does LDA recover, and what is the error in eV?

(c) The same for hydrogen with the spin-polarised formula. What is the residual self-interaction of the one electron in eV?

(d) Explain in a few sentences why an error of this sign makes approximate functionals favour delocalised electrons, and why total energies from LDA are nevertheless much better than (b) suggests.

## Problem 10 ★★ Compressed iron and the density deficit of the inner core

**Given.** The room-temperature compression of hexagonal close-packed iron measured in the diamond-anvil cell to 200 GPa (Dewaele et al. 2006) is fitted by the Vinet equation of state

$$
P(V) = 3K_0\,\frac{1-\eta}{\eta^2}\,\exp\!\big[\tfrac32(K_0'-1)(1-\eta)\big],\qquad \eta = (V/V_0)^{1/3},
$$

with $V_0 = 11.214\ \text{Å}^3$ per atom, $K_0 = 163.4$ GPa, $K_0' = 5.38$. Here $V$ is the volume per atom, $V_0$, $K_0$ and $K_0'$ the zero-pressure volume, bulk modulus and its pressure derivative. Atomic mass of iron 55.845 $m_u$. At the inner-core boundary PREM gives $P = 329$ GPa and a density of $12.76\times10^3\ \text{kg m}^{-3}$ on the solid side. Take the thermal pressure of iron at inner-core temperature and density to be $55\pm10$ GPa (from ab initio molecular dynamics and shock data; treat it as given).

**Find.**

(a) The density of hcp iron at 329 GPa and 300 K, and its isothermal bulk modulus there. Solve the equation of state numerically.

(b) The density of hot iron at the inner-core boundary, by evaluating the 300 K isotherm at the total pressure less the thermal pressure. Hence the density deficit of the inner core relative to pure iron, with the uncertainty that follows from the thermal pressure alone.

(c) A density-functional calculation with an error of 1% in the volume at fixed pressure would misplace the pressure at fixed volume by how much at these conditions? Compare with the size of the effect in (b), and say what this implies for using DFT to infer core composition.

(d) The fit is being used at a pressure 1.6 times beyond its data. Name one check you would make before trusting (a).

## Problem 11 ★★ Six claims to criticise

For each statement say whether it is right, wrong or misleading, and give the correct physics in two to four sentences.

(a) "Because of the exclusion principle, two electrons can never be found at the same point."

(b) "Every electron is antisymmetrised with every other electron in the universe, so the energy levels of an atom on Earth depend, very slightly, on what electrons in a distant galaxy are doing."

(c) "Density functional theory is a mean-field theory like Hartree–Fock, so it neglects electron correlation."

(d) "We converged the transition pressure to 0.1 GPa with respect to plane-wave cut-off and $\mathbf k$-point sampling, so our predicted transition pressure is accurate to 0.1 GPa."

(e) "The Chandrasekhar limit exists because electrons cannot move faster than light, so the degeneracy pressure saturates and can no longer rise to oppose gravity."

(f) "Hanbury Brown and Twiss showed that photons are bosons."

## Problem 12 ★★★ $\mathrm H^-$ and $\mathrm{Li}^+$ in Hartree–Fock and beyond (computational)

**Given.** Script `02_helium_hartree_fock_exchange.py`. Reference non-relativistic energies in $E_h$: $\mathrm H^-$ ground state $-0.527751$; $\mathrm{Li}^+$ ground state $-7.279913$, $2\,{}^3S$ $-5.110727$, $2\,{}^1S$ $-5.040877$. The one-electron thresholds are $-Z^2/2$.

**Find.**

(a) Change the nuclear charge to $Z=3$ (remove or adapt the helium-specific assertions). Report $E_{\rm HF}$, the orbital energy, the $s$-wave full-CI ground-state energy, and the $2\,{}^1S-2\,{}^3S$ splitting. Compare the splitting with the 1.902 eV measured and with the first-order value of Problem 3. Compare the Koopmans and $\Delta$SCF ionisation energies with the exact $75.64$ eV.

(b) Change to $Z=1$. The self-consistency loop as written does not converge. Diagnose the behaviour, and repair it by mixing the new density matrix with the old one. Report $E_{\rm HF}$ and the orbital energy. Is $\mathrm H^-$ bound in Hartree–Fock?

(c) For $Z=1$ report the full-CI ground-state energy in the $s$-wave basis. Is $\mathrm H^-$ bound at that level? What fraction of the correlation energy does radial correlation recover for $Z=1$, 2 and 3, and why does the fraction fall with $Z$?

(d) Tabulate the correlation energy in eV for $Z=1,2,3$. Comment on its dependence on $Z$ in the light of the $1/Z$ expansion of Problem 3.

## Problem 13 ★★★ The Hubbard ring: from band to Heisenberg magnet (computational)

**Given.** Script `01_fock_space_jordan_wigner_hubbard.py` and its function `fermion_ops`. The Hubbard model (7.1) on a ring of $L=4$ sites with periodic boundary conditions, at half filling with $N_\uparrow = N_\downarrow = 2$.

**Find.**

(a) Build the $256\times256$ Hamiltonian from the fermion matrices, with modes ordered (site 1 up, site 1 down, site 2 up, ...). Explain why the hopping term across the bond that closes the ring needs no special treatment when written with the $\hat c$ matrices, although it would if written by hand in Pauli matrices.

(b) Compute the ground-state energy, the double occupancy $\langle\hat n_{1\uparrow}\hat n_{1\downarrow}\rangle$, the nearest-neighbour spin correlation $\langle\hat{\mathbf S}_1\cdot\hat{\mathbf S}_2\rangle/\hbar^2$ and the gap to the lowest state with $N_\uparrow=3$, $N_\downarrow=1$, for $U/t = 0, 2, 4, 8, 20, 40$.

(c) For $U\gg t$ the model reduces to $\hat H_{\rm eff} = J_{\rm ex}\sum_{\langle ij\rangle}(\hat{\mathbf S}_i\cdot\hat{\mathbf S}_j/\hbar^2-\tfrac14)$ with $J_{\rm ex} = 4t^2/U$. Find the ground-state energy and the singlet–triplet gap of this Heisenberg ring analytically (hint: the four bonds connect the pair of sites $\{1,3\}$ only to the pair $\{2,4\}$), and compare with (b).

(d) At $U=0$ the ground state in this sector is degenerate. Explain why from the single-particle levels of the ring. Which total spin does an infinitesimal $U$ select, and is that what Hund's first rule would suggest?
