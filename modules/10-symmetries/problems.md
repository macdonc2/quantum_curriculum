# Module 10 problems: Symmetries

Thirteen problems. Difficulty: ★ routine, ★★ requires thought, ★★★ substantial. Equation and section numbers refer to the [README](README.md). Problems 2, 4, 5, 6, 7, 9 and 10 use real systems and real numbers; Problems 11 and 12 are computational and extend the module's scripts; Problem 13 asks you to criticise flawed arguments.

Constants: $h=6.62607\times10^{-34}$ J s, $\hbar=1.05457\times10^{-34}$ J s, $k_B=1.38065\times10^{-23}$ J/K, $e=1.60218\times10^{-19}$ C, $c=2.99792\times10^8$ m/s, neutron mass $m_n=1.67493\times10^{-27}$ kg, hydrogen-atom mass $m_{\rm H}=1.00783$ u with $1\ \text{u}=1.66054\times10^{-27}$ kg, Bohr magneton $\mu_B/h=13.996$ GHz/T, nuclear magneton $\mu_N/k_B=3.658\times10^{-4}$ K/T.

---

## Problem 1 ★ — Antiunitary operators and the sign of $\hat\Theta^2$

An antiunitary operator is antilinear and satisfies (1.2). In a fixed orthonormal basis write $\hat\Theta=\hat U\hat K$, where $\hat U$ is unitary with matrix $U$ and $\hat K$ conjugates the components of a vector in that basis.

**(a)** Show that the product of two antiunitary operators is linear and unitary.

**(b)** Show that $\hat\Theta^2$ has the matrix $UU^*$ (the star is the complex conjugate, not the adjoint). Suppose $\hat\Theta^2=c\,\mathbb 1$ for some number $c$. Show that $c=+1$ or $c=-1$; no other phase is possible.

**(c)** From (3.4), write the matrix $U$ for spin-½ and for spin-1 in the standard basis ordered $m=j,\dots,-j$, and verify $UU^*=-\mathbb 1$ and $+\mathbb 1$ respectively.

*Answer form:* short proofs for (a) and (b); two explicit matrices for (c).

---

## Problem 2 ★ — Boosting a thermal neutron

A thermal neutron moves along $x$ with speed $v_0=2200$ m/s. It is described by the plane wave $\psi=e^{i(k_0x-\omega_0t)}$ with $\omega_0=\hbar k_0^2/2m_n$.

**(a)** Compute the de Broglie wavelength $\lambda_0$ (in Å) and the kinetic energy (in meV).

**(b)** An observer moves along $+x$ at 1000 m/s. In the observer's frame every particle has gained the velocity $\mathbf v=-u\,\hat{\mathbf x}$ with $u=1000$ m/s. Apply the boost (2.6) to $\psi$ and read off the new wavenumber $k'$ and angular frequency $\omega'$. Verify algebraically that $\omega'=\hbar k'^2/2m_n$, and compute $\lambda'$ (Å) and the kinetic energy (meV).

**(c)** A sound wave $\cos(kx-\omega t)$ in still air is viewed by the same observer. What are its wavelength and frequency in the observer's frame? State in one or two sentences why the neutron's wavelength changes and the sound wave's does not.

**(d)** Show from (2.6) that the probability density of the boosted state is the original density displaced by $\mathbf vt$, and that the probability current $\mathbf j=(\hbar/m)\,\text{Im}(\psi^*\nabla\psi)$ becomes $\mathbf j'(\mathbf x,t)=\mathbf j(\mathbf x-\mathbf vt,t)+\mathbf v\,\lvert\psi(\mathbf x-\mathbf vt,t)\rvert^2$.

*Answer form:* numbers to three or four significant figures for (a) and (b); short derivations for (c) and (d).

---

## Problem 3 ★ — Atomic levels at trigonal and tetragonal sites

**(a)** An atom sits at a site of symmetry $C_{3v}$ (Table 4.1). A reflection is the product of the inversion and a rotation by $\pi$ about the normal to the mirror plane, so its character in the orbital representation $\ell$ is $(-1)^\ell\chi^\ell(\pi)$, with $\chi^\ell$ from (4.6). Find the characters of the $p$ ($\ell=1$) and $d$ ($\ell=2$) levels on the three classes of $C_{3v}$ and reduce them. Into how many levels, of what degeneracies, does each split?

**(b)** A cubic site is distorted tetragonally, lowering the rotation group from $O$ to $D_4$ (principal axis $z$). The character table of $D_4$ is

| $D_4$ | $E$ | $2C_4$ | $C_2\,(=C_4^2)$ | $2C_2'$ | $2C_2''$ |
|---|---|---|---|---|---|
| $A_1$ | 1 | 1 | 1 | 1 | 1 |
| $A_2$ | 1 | 1 | 1 | $-1$ | $-1$ |
| $B_1$ | 1 | $-1$ | 1 | 1 | $-1$ |
| $B_2$ | 1 | $-1$ | 1 | $-1$ | 1 |
| $E$ | 2 | 0 | $-2$ | 0 | 0 |

Here $C_2'$ are the two-fold rotations about $x$ and $y$, and $C_2''$ those about the diagonals $x=\pm y$. In the group $O$ (table in Section 4.3) the rotations about $x$ and $y$ by $\pi$ belong to the class $3C_2$, and those about the face diagonals to $6C_2'$. Decompose the irreps $E$ and $T_2$ of $O$ into irreps of $D_4$.

**(c)** State the splitting pattern of a $d$ level at a tetragonal site and assign the five real $d$ orbitals ($d_{z^2}$, $d_{x^2-y^2}$, $d_{xy}$, $d_{xz}$, $d_{yz}$) to the irreps of $D_4$.

*Answer form:* direct sums of irreps, with the arithmetic of the reduction formula shown.

---

## Problem 4 ★★ — A Kramers ion and a non-Kramers centre in a magnetic field

Use the zero-field-splitting Hamiltonian (W2.1), with spin operators in units of $\hbar$, plus a Zeeman term $g\mu_BB\hat S_z$ for a field along $z$.

*Ruby* (Cr$^{3+}$, three $d$ electrons, $S=\tfrac32$): $D/h=-5.745$ GHz, $g=1.98$. *NV$^-$ centre in diamond* (even number of electrons, $S=1$): $D/h=2870$ MHz, $g=2.003$.

**(a)** A strain lowers the symmetry of the Cr$^{3+}$ site and adds a rhombic term $E/h=0.50$ GHz. Find the four energy levels at $B=0$ (in GHz) and the zero-field transition frequency. Is any degeneracy lifted?

**(b)** With $E=0$ and $B=10$ mT, find the splitting (in MHz) of each of the two ruby doublets. How does each splitting depend on $B$?

**(c)** For the NV centre with a strain term $E/h=5.0$ MHz, find the three levels at $B=0$. Then show that with a field along $z$ the two upper levels are separated by $2\sqrt{E^2+(g\mu_BB)^2}$, and evaluate the separation at $B=0$ and at $B=0.10$ mT. Compare the change with what a linear Zeeman effect $2g\mu_BB$ would give.

**(d)** Prove the general statement behind (c): if $\lvert\psi\rangle$ is a non-degenerate eigenstate of a time-reversal-invariant Hamiltonian and $\hat O$ is a Hermitian operator that is odd under time reversal, then $\langle\psi\vert\hat O\vert\psi\rangle=0$. Explain why the proof fails for a Kramers doublet.

*Answer form:* frequencies to three or four significant figures; a proof of a few lines for (d).

---

## Problem 5 ★★ — Is BF$_3$ planar?

A molecule XY$_3$ could be pyramidal like NH$_3$ (point group $C_{3v}$) or planar (point group $D_{3h}$). Boron trifluoride has four observed fundamentals: 480 cm$^{-1}$ (infrared and Raman), 691 cm$^{-1}$ (infrared only), 888 cm$^{-1}$ (Raman only) and 1454 cm$^{-1}$ (infrared and Raman; this is the value for $^{11}$B).

The character table of $D_{3h}$, with the three-fold axis along $z$, the molecular plane $\sigma_h$, three two-fold axes $C_2$ in the plane along the bonds, and three vertical mirror planes $\sigma_v$ each containing one bond:

| $D_{3h}$ | $E$ | $2C_3$ | $3C_2$ | $\sigma_h$ | $2S_3$ | $3\sigma_v$ | transforms like |
|---|---|---|---|---|---|---|---|
| $A_1'$ | 1 | 1 | 1 | 1 | 1 | 1 | $x^2+y^2$, $z^2$ |
| $A_2'$ | 1 | 1 | $-1$ | 1 | 1 | $-1$ | $R_z$ |
| $E'$ | 2 | $-1$ | 0 | 2 | $-1$ | 0 | $(x,y)$; $(x^2-y^2,xy)$ |
| $A_1''$ | 1 | 1 | 1 | $-1$ | $-1$ | $-1$ | |
| $A_2''$ | 1 | 1 | $-1$ | $-1$ | $-1$ | 1 | $z$ |
| $E''$ | 2 | $-1$ | 0 | $-2$ | 1 | 0 | $(R_x,R_y)$; $(xz,yz)$ |

**(a)** Assuming the planar structure, find $N_g$, $\chi_V$ and $\chi_{3N}$ for each class with (4.7), and reduce to obtain $\Gamma_{\rm vib}$ with (4.8).

**(b)** Decide the infrared and Raman activity of each fundamental. How many infrared bands, how many Raman bands, and how many coincidences does the planar structure predict?

**(c)** What does the pyramidal structure predict (Worked example 1)? Which structure do the observations support, and what is the symmetry species of each observed band?

**(d)** The band at 888 cm$^{-1}$ is the same in $^{10}$BF$_3$ and $^{11}$BF$_3$, while the others shift. Explain this with a symmetry argument about the displacement of the boron atom.

*Answer form:* a direct sum of irreps for (a); a table of activities for (b); a reasoned conclusion for (c) and (d).

---

## Problem 6 ★★ — Nuclear polarisation in the Wu experiment

$^{60}$Co has nuclear spin $I=5$ and magnetic moment $\mu=3.799\,\mu_N$. In a field $B$ the energies of the substates are $E_m=-\mu Bm/I$, $m=-I,\dots,I$. In the 1957 experiment the cobalt nuclei sat in a paramagnetic crystal, where the field at the nucleus is the hyperfine field of the atom's own polarised electrons. Take $B=10$ T as an illustrative value for that field (an assumed round number, not a measured one), and take the $\beta$ electrons to have $v/c=0.6$.

**(a)** Compute the temperature $T^*=\mu B/k_B$. Then compute the polarisation $P=\langle m\rangle/I$ in thermal equilibrium at $T=1$ K, 10 mK and 3 mK.

**(b)** The angular distribution of the electrons is $W(\theta)\propto1+A\,P\,(v/c)\cos\theta$ with $A=-1$, where $\theta$ is the angle between the electron momentum and the nuclear polarisation. For each temperature in (a), compute the ratio of the counting rate at $\theta=\pi$ to that at $\theta=0$.

**(c)** The detector was fixed and the polarising field was reversed. Explain why a difference in counting rate between the two field directions demonstrates parity violation. Identify the pseudoscalar that has a non-zero expectation value.

**(d)** The $\gamma$ rays that follow the $\beta$ decay were also monitored. Their angular distribution contains only even powers of $\cos\theta$. Explain why that anisotropy can serve as a thermometer for the nuclear polarisation but cannot test parity.

*Answer form:* numbers to two or three significant figures for (a) and (b); a paragraph each for (c) and (d).

---

## Problem 7 ★★ — What a neutron EDM experiment has to resolve

A neutron at rest in parallel fields $\mathbf B$ and $\boldsymbol{\mathcal E}$ has the spin Hamiltonian $\hat H=-(\mu_n\mathbf B+d_n\boldsymbol{\mathcal E})\cdot\hat{\boldsymbol\sigma}$, where $\mu_n$ is the magnetic moment and $d_n$ the electric dipole moment. The best bound as of 2026 is $\lvert d_n\rvert<1.8\times10^{-26}\ e\,$cm (90 % confidence; PSI, 2020). Take $B=1.0$ µT, $\mathcal E=11$ kV/cm, a gyromagnetic ratio $\lvert\gamma_n\rvert/2\pi=2\lvert\mu_n\rvert/h=29.165$ MHz/T, and a free-precession time of 180 s per measurement, values representative of the experiment that set the bound.

**(a)** Find the spin-precession frequency $\nu$ for $\boldsymbol{\mathcal E}$ parallel and antiparallel to $\mathbf B$, and show that the difference is $\Delta\nu=4d_n\mathcal E/h$. Evaluate $\Delta\nu$ for $d_n$ at the bound.

**(b)** Compute the Larmor frequency $\nu_L=\lvert\gamma_n\rvert B/2\pi$ and the ratio $\Delta\nu/\nu_L$. What uncontrolled change of the magnetic field between the two configurations would mimic an EDM at the bound? Comment on what this demands of the experiment.

**(c)** Tabulate the behaviour of $\mathbf B$, $\boldsymbol{\mathcal E}$ and $\hat{\boldsymbol\sigma}$ under P and under T, and hence of the two terms of $\hat H$.

**(d)** Compute the extra precession phase $2\pi\,\Delta\nu\,T$ accumulated in one 180 s cycle at the bound. If the phase of $N$ neutrons can be determined to about $1/\sqrt N$ rad, how many neutrons must be counted in total to see this phase with unit signal-to-noise ratio?

*Answer form:* numbers to two significant figures; a table for (c).

---

## Problem 8 ★★ — Counting the components of property tensors

By Neumann's principle the number of independent components of a property tensor is the group average of its character (Section 8.3).

**(a)** A symmetric second-rank tensor (permittivity, thermal expansion, thermal conductivity) has character $\chi_S(g)=\tfrac12[\chi_V(g)^2+\chi_V(g^2)]$. Compute the number of independent components for the rotation groups $O$ (cubic), $D_4$ (tetragonal), $D_2$ (orthorhombic) and $C_2$ (monoclinic). For a proper rotation by $\phi$, $\chi_V=1+2\cos\phi$. Classes: $O$ has $E$, $8C_3$, $3C_2$, $6C_4$, $6C_2'$; $D_4$ has $E$, $2C_4$, $C_2$, $2C_2'$, $2C_2''$; $D_2$ has $E$ and three perpendicular two-fold rotations; $C_2$ has $E$ and one two-fold rotation.

**(b)** Use (8.3) to compute by hand the number of independent elastic constants for $D_4$.

**(c)** A polar vector property (spontaneous polarisation, hence pyroelectricity) has character $\chi_V(g)$, which for an improper operation (a rotation by $\phi$ combined with a reflection in the plane normal to the axis) is $-1+2\cos\phi$. Compute the number of independent components for $D_4$ and for $C_{4v}$ (classes $E$, $2C_4$, $C_2$, $2\sigma_v$, $2\sigma_d$). Which of the two crystal classes can be pyroelectric?

**(d)** Interpret the results of (a) for the propagation of light: which of these crystal systems are optically isotropic, uniaxial or biaxial? Contrast with the elastic behaviour of a cubic crystal.

*Answer form:* integers, with the class-by-class arithmetic shown; a short paragraph for (d).

---

## Problem 9 ★★ — The Gell-Mann–Okubo relation

The eight lightest spin-½ baryons form an octet of flavour SU(3). The strange-quark mass breaks the symmetry through a perturbation that transforms as the hypercharge-like ($\lambda_8$) component of an octet operator. By the Wigner–Eckart theorem (5.4) its matrix elements within an octet involve $n=2$ reduced matrix elements, and its diagonal elements take the form

$$
M=a+b\,Y+c\,\bigl[I(I+1)-\tfrac14Y^2\bigr] .
$$

**Symbols:** $M$ is the mass of an isospin multiplet (MeV/$c^2$, quoted in MeV); $Y$ is the hypercharge and $I$ the isospin of the multiplet; $a$, $b$, $c$ are constants (MeV) fixed by the dynamics, $a$ being the common mass and $b$, $c$ the two reduced matrix elements.

Isospin-averaged masses and quantum numbers: nucleon $N$ ($Y=1$, $I=\tfrac12$) 938.92 MeV; $\Lambda$ ($Y=0$, $I=0$) 1115.68 MeV; $\Sigma$ ($Y=0$, $I=1$) 1193.15 MeV; $\Xi$ ($Y=-1$, $I=\tfrac12$) 1318.28 MeV.

**(a)** Four masses and three constants leave one relation. Derive it.

**(b)** Test it with the masses given: quote both sides and the fractional discrepancy. Use the relation to predict the $\Lambda$ mass from the other three.

**(c)** The spin-$\tfrac32$ baryons form a decuplet in which $I=1+\tfrac12Y$: $\Delta$ ($Y=1$) 1232 MeV, $\Sigma^*$ ($Y=0$) 1384.6 MeV, $\Xi^*$ ($Y=-1$) 1533.4 MeV, $\Omega^-$ ($Y=-2$). Show that the mass formula predicts equal spacing, and predict the mass of the $\Omega^-$. Compare with the measured 1672.5 MeV.

**(d)** In the language of Section 5, why does the octet need two reduced matrix elements and the decuplet only one? Use the Clebsch–Gordan series $\mathbf 8\otimes\mathbf 8=\mathbf 1\oplus\mathbf 8\oplus\mathbf 8\oplus\mathbf{10}\oplus\overline{\mathbf{10}}\oplus\mathbf{27}$ and $\mathbf 8\otimes\mathbf{10}=\mathbf 8\oplus\mathbf{10}\oplus\mathbf{27}\oplus\mathbf{35}$.

*Answer form:* a derived relation; numbers in MeV to four or five significant figures; two or three sentences for (d).

---

## Problem 10 ★★ — The size of CP violation from kaon decay rates

Measured properties of the neutral kaons: lifetimes $\tau_S=8.954\times10^{-11}$ s and $\tau_L=5.116\times10^{-8}$ s; branching ratios $B(K_S\to\pi^+\pi^-)=0.6920$ and $B(K_L\to\pi^+\pi^-)=1.967\times10^{-3}$. The kaon mass is 497.6 MeV/$c^2$.

**(a)** The CP-violation parameter is the amplitude ratio $\eta_{+-}=A(K_L\to\pi^+\pi^-)/A(K_S\to\pi^+\pi^-)$. The two decays have the same final state and the same phase space. Compute $\lvert\eta_{+-}\rvert$.

**(b)** Compute the mean decay lengths $c\tau_S$ and $c\tau_L$. A beam of neutral kaons of momentum 1.0 GeV/$c$ is produced as an equal mixture of $K_S$ and $K_L$. After 15 m of flight, what fraction of each component survives? Explain how this makes a pure $K_L$ beam.

**(c)** Explain why observing $K_L\to\pi^+\pi^-$ in such a beam shows that CP is not conserved. (The two pions are in a state of zero orbital angular momentum, which has CP $=+1$; the dominant hadronic decays of the $K_L$ are to three pions in a state with CP $=-1$.)

**(d)** What does the CPT theorem then imply about time reversal?

*Answer form:* numbers to three significant figures; a short argument for (c) and (d).

---

## Problem 11 ★★★ — Computational: the vibrations of methane

Extend `code/01_point_groups_and_vibrations.py` to methane, CH$_4$, point group $T_d$ (order 24).

*Givens.* C–H bond length 1.087 Å; hydrogen atoms at the alternate corners of a cube, in the directions $(1,1,1)$, $(1,-1,-1)$, $(-1,1,-1)$, $(-1,-1,1)$. Masses 12.000 u and 1.00783 u. A valence force field with one stretching constant $k_r=505.25$ N/m for each of the four bonds and one bending constant $k_\theta=5.00\times10^{-19}$ J/rad$^2$ for each of the six H–C–H angles, with no interaction constants (the two constants were chosen to fit the bands at 2917 and 1306 cm$^{-1}$). Observed fundamentals: 1306, 1534, 2917 and 3019 cm$^{-1}$.

**(a)** Generate $T_d$ from two generators and compute its classes and character table with the script's functions. Label the irreps $A_1$, $A_2$, $E$, $T_1$, $T_2$ (a $T$ irrep is $T_2$ if its character on the diagonal mirror planes is $+1$).

**(b)** Reduce the 15-dimensional displacement representation and obtain $\Gamma_{\rm vib}$. Confirm the result by hand from (4.7) and (4.8).

**(c)** Compute the normal modes with the force field given. Report the frequencies, their degeneracies and irreps, and their infrared and Raman activity. How many infrared bands and how many Raman bands does methane have?

**(d)** Compare the two frequencies that were not fitted with the observed ones. Show that the $A_1$ frequency is $\sqrt{k_r/m_{\rm H}}/2\pi c$ exactly, and explain by symmetry why it depends on $k_r$ and the hydrogen mass alone. What does it become in CD$_4$ (deuterium mass 2.01410 u) with the same force field?

*Answer form:* a printed character table; $\Gamma_{\rm vib}$; a table of four frequencies with species and activities; code that runs.

---

## Problem 12 ★★★ — Computational: piezoelectricity in the 32 crystal classes

The piezoelectric tensor $d_{ijk}$ gives the polarisation produced by a stress, $P_i=d_{ijk}\sigma_{jk}$, and is symmetric in its last two indices. It transforms as (polar vector) $\otimes$ (symmetric second-rank tensor), so the number of independent components in a crystal with point group $G$ is

$$
n_{\rm piezo}=\frac{1}{\lvert G\rvert}\sum_{g\in G}\chi_V(g)\,\chi_S(g),\qquad\chi_V(g)=\operatorname{Tr}g,\qquad\chi_S(g)=\tfrac12\bigl[(\operatorname{Tr}g)^2+\operatorname{Tr}(g^2)\bigr] .
$$

**Symbols:** $g$ is the $3\times3$ orthogonal matrix of a point-group operation (determinant $-1$ for improper operations); $\chi_V$ and $\chi_S$ are the characters of the polar-vector representation and of its symmetric square.

Extend `code/03_crystal_field_and_elastic_classes.py`, which treats only the 11 proper rotation groups.

**(a)** Generate all 32 crystallographic point groups as sets of $3\times3$ matrices from generators (rotations, mirrors and the inversion). Check their orders, and find how many contain the inversion.

**(b)** Compute $n_{\rm piezo}$ for all 32. How many crystal classes allow piezoelectricity? Which class lacks an inversion centre and is nevertheless not piezoelectric? How many independent piezoelectric constants has $\alpha$-quartz (class 32, $D_3$)? Check the quartz value independently from the rank of a projector.

**(c)** Compute the number of invariant polar vectors for each class. How many classes are polar (pyroelectric)?

**(d)** Compute the number of elastic constants with (8.3) for all 32 groups and confirm that it depends only on the Laue class, as claimed in Section 8.3.

*Answer form:* a table with one row per crystal class; three integers answering (b) and (c); code that runs.

---

## Problem 13 ★★ — Find the errors

Each of the following statements contains at least one error of reasoning, although some reach a correct conclusion. For each, say precisely what is wrong and give the correct statement.

**(a)** "The water molecule has a permanent electric dipole moment of 1.85 D. A dipole moment is odd under parity, so by (3.2) the electromagnetic forces that bind the molecule must violate parity."

**(b)** "By Bloch's theorem an electron in a crystal has momentum $\hbar\mathbf k$. A visible photon carries negligible momentum, so conservation of momentum requires optical transitions to leave $\mathbf k$ unchanged."

**(c)** "Gauge invariance is the symmetry responsible for the degeneracy of the Landau levels, just as rotational invariance is responsible for the $2\ell+1$ degeneracy of atomic levels."

**(d)** "Kramers' theorem says that spin-up and spin-down states have the same energy in the absence of a magnetic field. In a heavy ion with strong spin–orbit coupling, spin is not a good quantum number, so the theorem does not apply."

**(e)** "Parity invariance gives states a conserved quantum number $\pm1$. Time-reversal invariance does the same: every state has a conserved time parity."

**(f)** "The magnetic moment of the neutron, like an electric dipole moment, is a vector tied to the spin. If an electric dipole moment violates time-reversal invariance, so must the magnetic moment."

*Answer form:* two to five sentences for each part.
