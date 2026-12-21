# Module 06 problems: Central potentials and hydrogen

Difficulty marks are explained in [the notation page](../notation.md): ★ direct, ★★ multi-step, ★★★ research-flavoured or computational. Equation numbers refer to the [module notes](README.md). Constants: $a_0=0.52918$ Å, $E_h=27.2114$ eV, $\alpha=1/137.036$, $\alpha^2E_h/h=350.377$ GHz, $\mu_B/h=13.9962$ GHz/T, $h/e=4.1357\times10^{-15}$ Wb, $\hbar c=197.327$ MeV fm $=197.327$ eV nm.

Problems 1, 2, 3, 7, 8, 9, 12 and 14 are set in real systems with real numbers. Problems 11 and 12 are computational. Problem 5 asks for criticism rather than calculation.

---

## Problem 1 ★ — Where is the electron in ground-state hydrogen?

The ground state of hydrogen is $\psi_{100}=e^{-r/a}/\sqrt{\pi a^3}$, with $a$ the Bohr radius for the reduced mass and energy $E_1=-E_h/2$.

(a) Find the most probable radius (the maximum of the radial probability density $\lvert u(r)\rvert^2$) and compare it with $\langle r\rangle$ from (4.8).

(b) A classical particle of energy $E_1$ in the potential $-e^2/4\pi\varepsilon_0r$ cannot go beyond the radius $r_c$ where $V(r_c)=E_1$. Find $r_c$ and the probability that the electron is found at $r>r_c$. Give a number.

(c) Estimate the probability that the electron is inside the proton, taken as a sphere of radius $r_p=0.84$ fm. Give a number, and say which results of the module depend on this small quantity.

## Problem 2 ★ — Colour of a CdSe quantum dot

A CdSe nanocrystal of radius $a=2.0$ nm confines an electron (effective mass $m_e^*=0.13\,m_e$) and a hole ($m_h^*=0.45\,m_e$), each modelled as a particle in an infinite spherical well. Bulk CdSe has band gap $E_g=1.74$ eV and relative permittivity $\varepsilon_r\approx10$.

(a) Using (2.2), find the confinement energies of the electron and hole in their $1s$ states, in eV.

(b) The electron–hole attraction, treated to first order with both particles in the $1s$ well state, lowers the energy by $1.786\,e^2/(4\pi\varepsilon_0\varepsilon_ra)$. Compute this in eV. (The coefficient is the mean of $a/\max(r_1,r_2)$ over the two $1s$ densities; you may verify it numerically.)

(c) Find the lowest optical transition energy and wavelength for $a=2.0$ nm and for $a=4.0$ nm, and compare with the bulk absorption edge. State one reason why the model overestimates the shift for the smallest dots.

(d) Find the $1s$–$1p$ spacing of the electron for $a=2.0$ nm and compare it with $k_BT$ at room temperature.

## Problem 3 ★★ — The oscillator shell model and the nuclear magic numbers

Nucleons in a nucleus move, to a first approximation, in an isotropic oscillator potential (3.1) with $\hbar\omega\approx41\,A^{-1/3}$ MeV, where $A$ is the mass number. Protons and neutrons fill their own levels, two spin states per orbital.

(a) Show that the level $N$ of (3.2) holds $(N+1)(N+2)$ nucleons of one kind, and list the $\ell$ values present for $N=0,\dots,6$. Hence find the shell closures predicted by the oscillator.

(b) The observed magic numbers are 2, 8, 20, 28, 50, 82, 126. Mayer and Jensen (1949) proposed a strong spin–orbit term $\hat H_{\rm so}=-\xi\,\hat{\mathbf L}\cdot\hat{\mathbf S}/\hbar^2$ with $\xi>0$. Find the splitting between $j=\ell+\tfrac12$ and $j=\ell-\tfrac12$ and state which lies lower.

(c) Assume the splitting is large enough that, in each oscillator shell $N\ge3$, the sublevel with the largest $\ell$ and $j=\ell+\tfrac12$ separates from its own shell: for $N=3$ it comes to lie in the gap below the rest of the shell, forming a shell by itself, and for $N\ge4$ it joins the remainder of shell $N-1$. Nothing else changes. Derive the closures 28, 50, 82, 126.

(d) Evaluate $\hbar\omega$ for $^{208}$Pb. The sign and size of $\xi$ (of order 1 MeV per unit of $\ell$) cannot come from (6.3). Explain why not, with an order-of-magnitude estimate.

## Problem 4 ★★ — Hellmann–Feynman, velocities and a boundary term

(a) Starting from (4.4) and the Hellmann–Feynman theorem (4.7), derive $\langle1/r\rangle$ and $\langle1/r^2\rangle$ for a hydrogen-like ion of charge $Z$, and hence $\langle\hat{\mathbf p}^2\rangle$. Show that the rms speed is $v_{\rm rms}=Z\alpha c/n$.

(b) For hydrogen-like uranium, $\text{U}^{91+}$ ($Z=92$), find $v_{\rm rms}/c$ in the ground state, the Bohr binding energy, the binding energy from first-order fine structure (6.6), and from the exact Dirac formula (6.7), all in keV. The measured value is about 131.8 keV. Comment.

(c) The force-balance argument of section 4.4 fails for $\ell=0$. Show that for an s-state of any central potential

$$
\Bigl\langle\frac{dV}{dr}\Bigr\rangle=\frac{\hbar^2}{2m}\lvert u'(0)\rvert^2=\frac{2\pi\hbar^2}{m}\lvert\psi(0)\rvert^2,
$$

where $u(r)$ is the normalised reduced radial function and $u'(0)$ its derivative at the origin (units $\text{m}^{-3/2}$). Check the result against (4.10) and (4.12) for the Coulomb potential.

## Problem 5 ★★ — Criticise four statements

Each of the following statements appears, in some form, in textbooks or lectures. For each, say what is right, what is wrong or imprecise, and give the corrected statement in two or three sentences.

(a) "The degeneracy of hydrogen levels with the same $n$ and different $\ell$ is accidental."

(b) "In Dirac theory $2S_{1/2}$ and $2P_{1/2}$ are degenerate because relativity preserves the SO(4) symmetry of the Coulomb problem."

(c) "By parity, atoms have no permanent electric dipole moment, so the Stark effect is always quadratic."

(d) "The Aharonov–Bohm effect shows that the vector potential, not the magnetic field, is the physically real quantity."

## Problem 6 ★★★ — The Runge–Lenz algebra

Let $\hat H=\hat{\mathbf p}^2/2m-\gamma/r$ and let $\hat{\mathbf A}$ be the operator (5.2). All symbols are as in section 5. The aim is to prove (5.3)–(5.5) from $[\hat x_i,\hat p_j]=i\hbar\delta_{ij}$ alone.

(a) Show that $\hat{\mathbf L}\times\hat{\mathbf p}=-\hat{\mathbf p}\times\hat{\mathbf L}+2i\hbar\hat{\mathbf p}$, so that $\hat{\mathbf A}=\hat{\mathbf B}-m\gamma\,\mathbf r/r$ with $\hat{\mathbf B}\equiv\hat{\mathbf p}\times\hat{\mathbf L}-i\hbar\hat{\mathbf p}$.

(b) Prove $[\hat H,\hat{\mathbf A}]=0$. You will need $[\hat{\mathbf p}^2,f(\mathbf r)]=-\hbar^2\nabla^2f-2i\hbar(\nabla f)\cdot\hat{\mathbf p}$ and $\hat{\mathbf r}\times\hat{\mathbf L}=\mathbf r(\mathbf r\cdot\hat{\mathbf p})-r^2\hat{\mathbf p}$.

(c) Prove $\hat{\mathbf A}\cdot\hat{\mathbf L}=\hat{\mathbf L}\cdot\hat{\mathbf A}=0$.

(d) Prove $\hat{\mathbf A}^2=2m\hat H(\hat{\mathbf L}^2+\hbar^2)+m^2\gamma^2$.

(e) Prove $\hat{\mathbf A}\times\hat{\mathbf A}=-2m\hat H\,i\hbar\,\hat{\mathbf L}$ and show that it is equivalent to the second relation of (5.4).

Give each proof as a sequence of operator identities. Index notation with $\epsilon_{ijk}$ is recommended.

## Problem 7 ★★ — Fine structure of the Balmer-α line

Balmer-α is the $n=3\to2$ transition of hydrogen at 656.47 nm (vacuum). Electric dipole transitions obey $\Delta\ell=\pm1$ and $\Delta j=0,\pm1$.

(a) Using (6.6), tabulate the fine-structure shifts of all $n=2$ and $n=3$ levels in GHz (ignore the Lamb shift and the reduced-mass factor).

(b) List the allowed fine-structure components of the line and their frequency offsets from the Bohr frequency. Show that they fall into two groups, and find the separation between the strongest component of each group ($3D_{5/2}\to2P_{3/2}$ and $3D_{3/2}\to2P_{1/2}$) in GHz, in $\text{cm}^{-1}$ and in picometres of wavelength.

(c) The Doppler width (FWHM) of a line of frequency $\nu_0$ from atoms of mass $M$ at temperature $T$ is $\nu_0\sqrt{8\ln2\,k_BT/Mc^2}$. Evaluate it for Balmer-α at 300 K and at 20 K. Could optical spectroscopy in 1947 have resolved the 1058 MHz Lamb shift? What did Lamb and Retherford do instead?

## Problem 8 ★ — The 21 cm line in the Galaxy and in deuterium

(a) Neutral hydrogen in the galactic disc has a kinetic temperature of order 100 K. Using $\nu_{\rm hf}=1420.406$ MHz, find the ratio of the populations of the $F=1$ and $F=0$ levels in thermal equilibrium. Explain why the line is seen in emission even though the excitation energy is tiny.

(b) Gas on the far side of the Galaxy recedes at 220 km/s along the line of sight. Find the shift of the line in MHz.

(c) The deuteron has spin $I=1$ and g-factor $g_d=0.857438$ (defined as in (7.1) with $\mu_N$). Generalise (7.3) to find the hyperfine splitting of ground-state deuterium as a multiple of that of hydrogen, including the reduced-mass factor ($m_e/m_p=5.4462\times10^{-4}$, $m_e/m_d=2.7244\times10^{-4}$). Compare with the measured 327.384 MHz.

## Problem 9 ★★ — Zeeman patterns of the sodium D lines in a sunspot

The sodium D lines are $3\,{}^2P_{1/2}\to3\,{}^2S_{1/2}$ (D$_1$, 589.592 nm) and $3\,{}^2P_{3/2}\to3\,{}^2S_{1/2}$ (D$_2$, 588.995 nm); these are the conventional wavelengths in air, and the 0.03 % difference from vacuum values can be ignored here. A sunspot umbra has a field $B=0.30$ T.

(a) From the two wavelengths find the fine-structure splitting of the $3p$ level in GHz and in meV, and decide whether the weak-field formula (8.2) applies at 0.30 T.

(b) Compute $g_J$ for the three levels from (8.3).

(c) Electric dipole transitions obey $\Delta m_j=0$ ($\pi$ components) or $\pm1$ ($\sigma$ components). Find the frequency shifts of all components of D$_1$ and D$_2$ in units of $\mu_BB/h$. How many distinct lines does each give?

(d) Convert $\mu_BB/h$ at 0.30 T to GHz and to a wavelength shift in picometres. This is how Hale discovered magnetic fields in sunspots in 1908.

## Problem 10 ★★ — Exact polarisability of ground-state hydrogen

Work in atomic units. A field $\mathcal E$ along $z$ perturbs hydrogen by $\hat H'=\mathcal E z=\mathcal E r\cos\theta$. Second-order perturbation theory gives $E^{(2)}=\langle\psi_0\vert\hat H'\vert\psi_1\rangle$, where the first-order wavefunction $\psi_1$ solves

$$
(\hat H_0-E_0)\psi_1=-\hat H'\psi_0,\qquad \hat H_0=-\tfrac12\nabla^2-\frac1r,\quad E_0=-\tfrac12,\quad \psi_0=\frac{e^{-r}}{\sqrt\pi}.
$$

(This is the first-order equation of perturbation theory when $\langle\psi_0\vert\hat H'\vert\psi_0\rangle=0$; Module 07 derives it.)

(a) Write $\psi_1=F(\mathbf r)\psi_0$ and show that $F$ obeys $-\tfrac12\nabla^2F+\partial F/\partial r=-\mathcal Er\cos\theta$.

(b) Solve with the ansatz $F=-\mathcal E(c_1r+c_2r^2)\cos\theta$, where $c_1$, $c_2$ are constants to be found.

(c) Compute $E^{(2)}$ and hence the polarisability $\alpha_d$ defined by $E^{(2)}=-\tfrac12\alpha_d\mathcal E^2$. Convert to SI.

(d) The $1s$ state has no permanent dipole. What is the induced dipole moment in a field of $10^7$ V/m, in units of $ea_0$, and what displacement of the electron cloud does it correspond to?

## Problem 11 ★★★ — Computational: sum over states, and a screened Coulomb potential

Extend `code/01_radial_solver.py`.

(a) The polarisability of Problem 10 can also be written as a sum over all intermediate $p$ states,

$$
\alpha_d=2\sum_k\frac{\lvert\langle k\vert z\vert1s\rangle\rvert^2}{E_k-E_{1s}}\quad\text{(atomic units)},
$$

where $k$ runs over bound and continuum states with $\ell=1$, $m_\ell=0$. In a box of radius $r_{\max}$ the continuum is discretised and the sum becomes finite. Using `radial_eigs` for $\ell=0$ and $\ell=1$, compute the sum with several hundred $p$ states and show that it converges to the result of Problem 10. Report (i) the contribution of $2p$ alone and (ii) the sensitivity to $r_{\max}$.

(b) Using the exact matrix elements $\lvert\langle n1\vert r\vert10\rangle\rvert^2=2^8n^7(n-1)^{2n-5}/(n+1)^{2n+5}$ (radial integrals in atomic units), sum the contributions of all bound states and state what fraction of $\alpha_d$ comes from the continuum.

(c) In a plasma or an electrolyte the Coulomb potential is screened: $V(r)=-e^{-r/\lambda}/r$ in atomic units, with $\lambda$ the screening length. Compute the $1s$, $2s$ and $2p$ energies for $\lambda=50,20,10,5$. Which of $2s$ and $2p$ lies lower, and why? Relate the answer to section 5.

(d) Find the critical screening length below which the potential has no bound state, to two significant figures. Compare with the threshold condition for the square well in section 2.3.

## Problem 12 ★★★ — Computational: the Breit–Rabi diagram and atomic clocks

The ground state of hydrogen in a magnetic field $B$ along $z$ is described, within the four-dimensional space of electron and proton spin, by

$$
\hat H=h\nu_{\rm hf}\frac{\hat{\mathbf S}\cdot\hat{\mathbf I}}{\hbar^2}+g_s\mu_BB\frac{\hat S_z}{\hbar}-g_p\mu_NB\frac{\hat I_z}{\hbar},
$$

with $\nu_{\rm hf}=1420.405752$ MHz, $g_s=2.002319$, $g_p=5.585695$, $\mu_N/h=7.62259$ MHz/T.

(a) Build the $4\times4$ matrix in the basis $\lvert m_s,m_I\rangle$ (as in `code/03_stark_zeeman_manifolds.py`) and plot the four levels for $0\le B\le0.2$ T.

(b) Show analytically that the two $m_F=0$ states have energies $h\nu_{\rm hf}\bigl[-\tfrac14\pm\tfrac12\sqrt{1+x^2}\bigr]$ with $x=(g_s\mu_B+g_p\mu_N)B/h\nu_{\rm hf}$, and that the $m_F=\pm1$ states are linear in $B$. Verify your numerics against these formulas. At what field is $x=1$?

(c) A hydrogen maser operates on $\lvert F=1,m_F=0\rangle\leftrightarrow\lvert F=0,0\rangle$ in a field of about 100 nT. Find the coefficient of the quadratic Zeeman shift of this transition in Hz/T$^2$, the shift at 100 nT, and the fractional frequency error caused by a 1 % uncertainty in $B$. Why is this transition used rather than one involving $m_F=\pm1$?

(d) The same formula applies to the caesium clock transition ($F=3,m_F=0\leftrightarrow F=4,m_F=0$, $\nu_{\rm hf}=9\,192\,631\,770$ Hz) with $x=(g_J-g_I)\mu_BB/h\nu_{\rm hf}$, $g_J=2.002540$ and $g_I=-0.000399$ (nuclear g-factor in units of $\mu_B$). Find the quadratic coefficient in Hz/T$^2$ and the shift in the Earth's field of 50 μT. Explain why a caesium magnetometer exposed to the Earth's field is a poor clock and why a clock is shielded.

## Problem 13 ★★ — The lowest Landau level in the symmetric gauge

A particle of charge $q>0$ and mass $m$ moves in the $xy$ plane in a field $B\hat{\mathbf z}$, $B>0$, with $\mathbf A=\tfrac12B(-y,x,0)$. Let $w=x+iy$, $\partial_w=\tfrac12(\partial_x-i\partial_y)$, $\partial_{\bar w}=\tfrac12(\partial_x+i\partial_y)$, and $\ell_B$ as in (9.7).

(a) Show that the lowering operator of (9.5) is $\hat a=-i\sqrt2\,\ell_B\bigl(\partial_{\bar w}+w/4\ell_B^2\bigr)$, and that $\hat a\psi=0$ is solved by $\psi=f(w)\,e^{-\lvert w\rvert^2/4\ell_B^2}$ for any analytic $f$.

(b) Take $f=w^p$, $p=0,1,2,\dots$. Show that $\psi_p$ is an eigenstate of the canonical $\hat L_z$ with eigenvalue $p\hbar$, normalise it, and compute $\langle r^2\rangle$.

(c) The probability density of $\psi_p$ is a ring. Find its radius of maximum density and the flux through the corresponding circle. Count the states that fit in a disc of radius $R\gg\ell_B$ and compare with (9.8).

(d) For electrons at $B=10$ T give $\ell_B$ and the number of states per Landau level in a $1\ \text{mm}^2$ sample.

## Problem 14 ★ — Aharonov–Bohm oscillations in a gold ring, and their rotational twin

(a) In 1985 Webb and collaborators measured the resistance of a gold ring of mean diameter about 0.82 μm at temperatures below 1 K as a function of a perpendicular magnetic field, and found oscillations periodic in $B$. Predict the period from (9.9), and the period of the second harmonic. (They observed about 7.6 mT.)

(b) The field in this experiment penetrates the metal of the ring itself. Does that invalidate the interpretation? In what sense is the Tonomura experiment cleaner?

(c) In a frame rotating at angular velocity $\boldsymbol\Omega$ the Hamiltonian of a free particle is $\hat{\mathbf p}^2/2m-\boldsymbol\Omega\cdot\hat{\mathbf L}$. Show that this equals $(\hat{\mathbf p}-m\boldsymbol\Omega\times\mathbf r)^2/2m$ minus the centrifugal potential, identify the effective $q\mathbf A$ and $q\mathbf B$, and write the phase shift of an interferometer enclosing area $S$ normal to $\boldsymbol\Omega$.

(d) Evaluate that phase for caesium atoms ($M=132.9$ u) in an interferometer enclosing $S=20\ \text{mm}^2$ with its normal along the Earth's rotation axis ($\Omega=7.292\times10^{-5}$ rad/s). Compare with the phase for light of wavelength 633 nm enclosing the same area, $8\pi\Omega S/\lambda c$.
