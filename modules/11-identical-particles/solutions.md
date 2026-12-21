# Module 11: Solutions

Equation numbers refer to the [module notes](README.md); the problems are in [problems.md](problems.md). Numerical answers were computed with the constants listed at the head of the problem set.

---

## Problem 1 ★ Counting and exchange for two particles in a trap

**(a)** In (1.9) take $a=0$, $b=1$. Oscillator states have $\langle x\rangle=0$, $\langle x^2\rangle_0 = \tfrac12a_{\rm ho}^2$, $\langle x^2\rangle_1 = \tfrac32a_{\rm ho}^2$, and $\lvert\langle0\vert\hat x\vert1\rangle\rvert^2 = \tfrac12a_{\rm ho}^2$. Then

$$
\langle(x_1-x_2)^2\rangle = \big(\tfrac12+\tfrac32\big)a_{\rm ho}^2\mp2\cdot\tfrac12a_{\rm ho}^2 =
\begin{cases}2\,a_{\rm ho}^2 & \text{distinguishable (no exchange term)}\\ 1\,a_{\rm ho}^2 & \text{bosons}\\ 3\,a_{\rm ho}^2 & \text{fermions.}\end{cases}
$$

The rms separations are in the ratio $1:\sqrt2:\sqrt3$ for bosons, distinguishable particles and fermions. No interaction has been introduced.

**(b)** For distinguishable particles in the product state $\phi_0(x_1)\phi_1(x_2)$ the coincidence density is $\lvert\phi_0(x)\phi_1(x)\rvert^2$. For (1.5), $\Psi_\pm(x,x) = (1\pm1)\phi_0(x)\phi_1(x)/\sqrt2$, so $\lvert\Psi_\pm(x,x)\rvert^2 = \tfrac12(1\pm1)^2\lvert\phi_0\phi_1\rvert^2$: **twice** the distinguishable value for bosons and **zero** for fermions.

**(c)** Distinguishable: $M^N = 5^3 = 125$. Bosons: $\binom{M+N-1}{N} = \binom73 = 35$. Fermions: $\binom MN = \binom53 = 10$.

**(d)** Count the fermions (protons, neutrons, electrons) in each object; an even number makes a boson.

| Object | $p+n+e$ | Statistics |
|---|---|---|
| ${}^6$Li atom | $3+3+3=9$ | fermion |
| ${}^7$Li atom | $3+4+3=10$ | boson |
| ${}^{23}$Na atom | $11+12+11=34$ | boson |
| ${}^{40}$K atom | $19+21+19=59$ | fermion |
| deuteron | $1+1+0=2$ | boson |
| deuterium atom | $1+1+1=3$ | fermion |
| $\mathrm H_2$ molecule | $2+0+2=4$ | boson |

${}^6$Li and ${}^{40}$K are the standard fermionic species of cold-atom experiments, ${}^7$Li, ${}^{23}$Na and ${}^{87}$Rb the bosonic ones. The exchange antisymmetry of the two protons in $\mathrm H_2$ couples nuclear spin to rotational state (ortho- and para-hydrogen), the molecular analogue of Section 2.2.

## Problem 2 ★ Operator algebra; when is a pair of fermions a boson?

Two identities do all the work: $[AB,C] = A[B,C]+[A,C]B$ and $[AB,C] = A\{B,C\}-\{A,C\}B$.

**(a)** Bosons: $[\hat a_\alpha^\dagger\hat a_\alpha,\hat a_\beta^\dagger] = \hat a_\alpha^\dagger[\hat a_\alpha,\hat a_\beta^\dagger]+[\hat a_\alpha^\dagger,\hat a_\beta^\dagger]\hat a_\alpha = \delta_{\alpha\beta}\hat a_\alpha^\dagger$. Fermions: $[\hat c_\alpha^\dagger\hat c_\alpha,\hat c_\beta^\dagger] = \hat c_\alpha^\dagger\{\hat c_\alpha,\hat c_\beta^\dagger\}-\{\hat c_\alpha^\dagger,\hat c_\beta^\dagger\}\hat c_\alpha = \delta_{\alpha\beta}\hat c_\alpha^\dagger$. The same result. If $\hat n_\beta\lvert\psi\rangle = n\lvert\psi\rangle$ then $\hat n_\beta\hat a_\beta^\dagger\lvert\psi\rangle = (\hat a_\beta^\dagger\hat n_\beta+\hat a_\beta^\dagger)\lvert\psi\rangle = (n+1)\hat a_\beta^\dagger\lvert\psi\rangle$: the operator raises the occupation by one, or gives zero. That it is called a creation operator for both statistics is justified by this commutator alone.

**(b)** Write $\hat a_\alpha\hat a_\beta^\dagger = \pm\hat a_\beta^\dagger\hat a_\alpha+\delta_{\alpha\beta}$ (upper sign bosons). Then

$$
\hat n_\alpha\hat n_\beta = \hat a_\alpha^\dagger(\hat a_\alpha\hat a_\beta^\dagger)\hat a_\beta = \pm\hat a_\alpha^\dagger\hat a_\beta^\dagger\hat a_\alpha\hat a_\beta+\delta_{\alpha\beta}\hat a_\alpha^\dagger\hat a_\beta = \hat a_\alpha^\dagger\hat a_\beta^\dagger\hat a_\beta\hat a_\alpha+\delta_{\alpha\beta}\hat n_\alpha ,
$$

where the last step used $\hat a_\alpha\hat a_\beta = \pm\hat a_\beta\hat a_\alpha$, which removes the sign in both cases. Rearranging gives the result.

**(c)** $[\hat N,\hat a_\alpha^\dagger\hat a_\beta] = [\hat N,\hat a_\alpha^\dagger]\hat a_\beta+\hat a_\alpha^\dagger[\hat N,\hat a_\beta]$. From (a), $[\hat N,\hat a_\alpha^\dagger] = \hat a_\alpha^\dagger$, and taking the adjoint, $[\hat N,\hat a_\beta] = -\hat a_\beta$. The two terms cancel. The two-body operator $\hat a_\alpha^\dagger\hat a_\beta^\dagger\hat a_\delta\hat a_\gamma$ contains two creation and two annihilation operators and its commutator with $\hat N$ is $(+1+1-1-1)$ times itself, zero. So $\hat H$ of the form (3.9) plus (3.11) commutes with $\hat N$, and each $N$-sector of Fock space evolves separately.

**(d)** With $\hat b = \hat c_2\hat c_1$:

$$
\hat b\hat b^\dagger = \hat c_2\hat c_1\hat c_1^\dagger\hat c_2^\dagger = \hat c_2(1-\hat n_1)\hat c_2^\dagger = (1-\hat n_1)(1-\hat n_2),
\qquad
\hat b^\dagger\hat b = \hat c_1^\dagger\hat c_2^\dagger\hat c_2\hat c_1 = \hat n_1\hat n_2 ,
$$

so $[\hat b,\hat b^\dagger] = 1-\hat n_1-\hat n_2$. This is the bosonic commutator only on states where the constituent orbitals are empty. A composite of two fermions is a boson to the extent that the single-fermion states from which it is built are sparsely occupied, that is, when the composites do not overlap. ${}^4$He atoms at liquid density are 3.6 Å apart and their electrons are bound within about 0.5 Å of the nucleus, so the correction is negligible and the atoms are excellent bosons. Cooper pairs in a conventional superconductor are hundreds to thousands of ångströms across and overlap heavily; the term $-\hat n_1-\hat n_2$ is then essential, and it is why BCS theory ([Module 25](../25-many-body/README.md)) is not simply Bose condensation of pairs.

## Problem 3 ★★ Exchange splitting in He and $\mathrm{Li}^+$

**(a)** $R_{1s}R_{2s} = \sqrt2\,Z^3(1-\tfrac12Zr)e^{-3Zr/2}$, so $\rho(r) = \sqrt2\,Z^3\big(r^2-\tfrac12Zr^3\big)e^{-3Zr/2}$. Observe that

$$
\frac{d}{dr}\Big[\tfrac13r^3e^{-3Zr/2}\Big] = \big(r^2-\tfrac12Zr^3\big)e^{-3Zr/2},
\qquad\text{so}\qquad
q(r) = \frac{\sqrt2}{3}\,Z^3r^3e^{-3Zr/2} .
$$

$q(\infty)=0$. It must be: $q(\infty) = \int_0^\infty R_{1s}R_{2s}\,r^2dr$ is the overlap of two orthogonal orbitals. The overlap density carries no net charge, which is why $K$ is so much smaller than $J$.

**(b)**

$$
K = 2\int_0^\infty\frac{\rho(r)\,q(r)}{r}\,dr = \frac43Z^6\int_0^\infty\big(r^4-\tfrac12Zr^5\big)e^{-3Zr}\,dr = \frac43Z^6\Big[\frac{4!}{(3Z)^5}-\frac Z2\,\frac{5!}{(3Z)^6}\Big] = \frac43Z\Big[\frac{72-60}{729}\Big] = \frac{16}{729}\,Z\,E_h .
$$

**(c)** $2K = \tfrac{32}{729}ZE_h$.

| Ion | $2K$ (eV) | Measured (eV) | Ratio |
|---|---|---|---|
| He ($Z=2$) | 2.389 | 0.796 | 0.33 |
| $\mathrm{Li}^+$ ($Z=3$) | 3.583 | 1.902 | 0.53 |

**(d)** Scaling lengths by $1/Z$ turns the Hamiltonian into $Z^2[\hat h_0+Z^{-1}/r_{12}]$, with $\hat h_0$ the two hydrogen-like one-electron terms at unit charge. So perturbation theory in the electron repulsion is an expansion in $1/Z$: the zeroth order is $Z^2\epsilon_0$, the first-order energy is $Z\epsilon_1$, the second-order energy $\epsilon_2$ is independent of $Z$. The first-order splitting $2K\propto Z$ is the difference of the $\epsilon_1$ of the singlet and triplet. The next term in the splitting is a constant $\Delta\epsilon_2$:

$$
\Delta\epsilon_2\approx0.796-2.389 = -1.59\ \text{eV (He)},\qquad 1.902-3.583 = -1.68\ \text{eV }(\mathrm{Li}^+).
$$

The two estimates agree to 5%, and the drift between them is the $O(1/Z)$ term. Taking $\Delta\epsilon_2\approx-1.70\pm0.05$ eV for the next ion, the prediction for $\mathrm{Be}^{2+}$ is $\tfrac{32}{729}\cdot4E_h-1.70 = 4.78-1.70\approx3.1$ eV. A two-term fit $\Delta\epsilon_2+\Delta\epsilon_3/Z$ through the two data points gives $\Delta\epsilon_2 = -1.86$ eV, $\Delta\epsilon_3 = +0.53$ eV and a prediction of $4.78-1.86+0.13 = 3.05$ eV. The measured interval is about 3.06 eV (look up the $1s2s\,{}^3S_1$ and ${}^1S_0$ levels of Be III in the NIST Atomic Spectra Database to check). The fractional error of first-order theory falls as $1/Z$: the series converges well for highly charged ions and poorly for helium, and for $\mathrm H^-$ ($Z=1$) it barely describes the ion at all (Problem 12).

## Problem 4 ★★ The exchange hole and the Dirac exchange energy; sodium

**(a)** Take $\mathbf r$ along the polar axis:

$$
G(r) = \frac{1}{(2\pi)^3}\int_0^{k_F}2\pi k^2dk\int_{-1}^1e^{-ikr\mu}d\mu = \frac{1}{2\pi^2r}\int_0^{k_F}k\sin kr\,dk = \frac{\sin k_Fr-k_Fr\cos k_Fr}{2\pi^2r^3} .
$$

With $x = k_Fr$ and $n_\uparrow = k_F^3/6\pi^2$ this is $G = n_\uparrow\cdot3(\sin x-x\cos x)/x^3 = n_\uparrow\,3j_1(x)/x$, and $g_{\uparrow\uparrow} = 1-[3j_1(x)/x]^2$, which is (8.7). At small $x$, $3j_1/x\to1-x^2/10$, so $g_{\uparrow\uparrow}\approx x^2/5$: the hole is quadratic at the origin, as antisymmetry requires.

**(b)** $G(\mathbf r)$ is the Fourier transform of the occupation function $\Theta(k_F-k)$. By Parseval's theorem

$$
\int\lvert G(\mathbf r)\rvert^2d^3r = \int\frac{d^3k}{(2\pi)^3}\,\Theta(k_F-k)^2 = \int_{k<k_F}\frac{d^3k}{(2\pi)^3} = n_\uparrow ,
$$

because $\Theta^2=\Theta$. Therefore $n_\uparrow\int[1-g_{\uparrow\uparrow}]\,d^3r = n_\uparrow^{-1}\int\lvert G\rvert^2d^3r = 1$. The result depends only on the occupations being 0 or 1, that is, on the state being a single determinant. It holds for any determinant, not only the uniform gas.

**(c)** Around an electron at the origin the density of same-spin electrons is $n_\uparrow g_{\uparrow\uparrow}(r)$ instead of $n_\uparrow$; opposite-spin electrons are unaffected. The Hartree energy already counts the interaction with the uniform density, so the correction per electron is the interaction with the deficit $-n_\uparrow[1-g_{\uparrow\uparrow}]$, with a factor $\tfrac12$ because each pair is counted from both ends:

$$
\epsilon_x = -\frac12\,\frac{e^2}{4\pi\varepsilon_0}\,n_\uparrow\int\frac{1}{r}\Big[\frac{3j_1(k_Fr)}{k_Fr}\Big]^24\pi r^2dr
  = -\frac12\,\frac{e^2}{4\pi\varepsilon_0}\,\frac{k_F^3}{6\pi^2}\,\frac{4\pi\cdot9}{k_F^2}\int_0^\infty\frac{j_1(x)^2}{x}\,dx
  = -\frac{3}{4\pi}\,\frac{e^2}{4\pi\varepsilon_0}\,k_F .
$$

With $k_F = (3\pi^2n)^{1/3}$: $\tfrac{3}{4\pi}(3\pi^2)^{1/3}n^{1/3} = \tfrac34(3/\pi)^{1/3}n^{1/3}$, the exchange energy per electron in (6.8). The dimensions are (energy $\times$ length) $\times$ (1/length).

**(d)** For sodium $k_F = (3\pi^2\times2.65\times10^{28})^{1/3} = 0.922\ \text{Å}^{-1}$, so

$$
\epsilon_x = -\frac{3}{4\pi}\times14.400\ \text{eV Å}\times0.922\ \text{Å}^{-1} = -3.17\ \text{eV},
\qquad
\tfrac35E_F = \tfrac35\times3.24\ \text{eV} = 1.94\ \text{eV}.
$$

The exchange energy per electron is larger in magnitude than the kinetic energy. The electrons of a "free-electron" metal are not weakly interacting in any sense. The model works because a uniform shift of every electron's energy changes no observable that depends on energy differences near $E_F$, and because the interacting system's low-energy excitations behave like weakly interacting quasiparticles (Fermi-liquid theory, [Module 25](../25-many-body/README.md)). The cohesive energy of the metal, by contrast, cannot be discussed without $\epsilon_x$.

## Problem 5 ★★ The XX spin chain by Jordan–Wigner

**(a)** By (3.15) each bond is $\tfrac12(X_jX_{j+1}+Y_jY_{j+1}) = \hat c_j^\dagger\hat c_{j+1}+\hat c_{j+1}^\dagger\hat c_j$, so

$$
\hat H = -J\sum_{j=1}^{M-1}\big(\hat c_j^\dagger\hat c_{j+1}+\hat c_{j+1}^\dagger\hat c_j\big) = \sum_{ij}h_{ij}\,\hat c_i^\dagger\hat c_j ,
$$

a one-body operator (3.9) with $h$ the $M\times M$ tridiagonal matrix having zero diagonal and $-J$ on the first off-diagonals. A strongly interacting spin problem has become free fermions.

**(b)** The eigenvectors of that matrix are standing waves that vanish at the fictitious sites 0 and $M+1$: $u_k(j) = \sqrt{2/(M+1)}\,\sin[jk\pi/(M+1)]$, with $-J[u_k(j-1)+u_k(j+1)] = -2J\cos[k\pi/(M+1)]\,u_k(j)$. Hence

$$
\varepsilon_k = -2J\cos\frac{k\pi}{M+1},\qquad k = 1,\dots,M .
$$

In terms of $\hat d_k = \sum_ju_k(j)\hat c_j$, $\hat H = \sum_k\varepsilon_k\hat d_k^\dagger\hat d_k$.

**(c)** The many-body ground state fills every negative level. For $M=6$: $\varepsilon_k/J = -1.80194,\ -1.24698,\ -0.44504,\ +0.44504,\ +1.24698,\ +1.80194$. Filling the first three,

$$
E_0 = -2J\big[\cos\tfrac\pi7+\cos\tfrac{2\pi}7+\cos\tfrac{3\pi}7\big] = -3.4940\,J ,
$$

which is the value $-3.4939592$ printed by script 01 (section 5 of its output, where $M=6$ and $J=1$). With $\hat n_j = \tfrac12(1-Z_j)$, $\tfrac12\sum_jZ_j = \tfrac M2-\hat N = 3-3 = 0$: the ground state has zero magnetisation, half filling in fermion language.

**(d)** From (3.14), $\hat c_M^\dagger\hat c_1 = (Z_1\cdots Z_{M-1})\,\sigma_M^+\sigma_1^-$. Since $Z\sigma^- = \sigma^-$ (the convention $Z\lvert0\rangle=\lvert0\rangle$), $Z_1\sigma_1^- = \sigma_1^-$ and $\hat c_M^\dagger\hat c_1 = \sigma_1^-(Z_2\cdots Z_{M-1})\sigma_M^+$. Write $Z_2\cdots Z_{M-1} = Z_1Z_M\hat\Pi$ and move $\hat\Pi$ to the right through $\sigma_M^+$, which changes the parity and so anticommutes with $\hat\Pi$: $\hat c_M^\dagger\hat c_1 = -\sigma_1^-Z_1\,Z_M\sigma_M^+\,\hat\Pi$. Finally $\sigma^-Z = -\sigma^-$ and $Z\sigma^+ = -\sigma^+$, giving $\hat c_M^\dagger\hat c_1 = -\sigma_M^+\sigma_1^-\hat\Pi$, or, since $\hat\Pi^2=1$ and $\hat\Pi$ commutes with number-conserving operators,

$$
\sigma_M^+\sigma_1^- = -\hat c_M^\dagger\hat c_1\,\hat\Pi = -(-1)^N\,\hat c_M^\dagger\hat c_1 .
$$

Compare with the bulk bonds, $\sigma_j^+\sigma_{j+1}^- = +\hat c_j^\dagger\hat c_{j+1}$. For odd $N$ the closing bond has the same sign as the others: the fermions see **periodic** boundary conditions, $k = 2\pi m/M$. For even $N$ it has the opposite sign: **antiperiodic** boundary conditions, $k = 2\pi(m+\tfrac12)/M$. In both cases $\varepsilon_k = -2J\cos k$.

For $M=4$: with $N=2$ (even) the allowed $k$ are $\pm\pi/4,\pm3\pi/4$, with energies $\mp\sqrt2J$; filling the two negative levels gives $E = -2\sqrt2\,J = -2.828J$. With $N=1$ or 3 (odd) the allowed $k$ are $0,\pm\pi/2,\pi$ with energies $-2J,0,0,2J$, giving $E=-2J$ in both cases. The ground state is in the $N=2$, zero-magnetisation sector with $E_0 = -2\sqrt2\,J$. Direct diagonalisation of the $16\times16$ spin Hamiltonian confirms $-2.828427J$, and $-2J$ in the $N=1$ and $N=3$ sectors. Had the parity factor been ignored (periodic fermions at $N=2$) the answer would have been $-2J$, wrong by 29%.

## Problem 6 ★★ Hartree–Fock for the Hubbard dimer: breaking symmetry

**(a)** With $\phi_\uparrow = (\cos\alpha,\sin\alpha)$ and $\phi_\downarrow = (\sin\alpha,\cos\alpha)$ on the two sites, the one-body density matrices are $\langle\hat c_{i\sigma}^\dagger\hat c_{j\sigma}\rangle = \phi_\sigma(i)\phi_\sigma(j)$. The hopping energy is $-t\sum_\sigma2\phi_\sigma(1)\phi_\sigma(2) = -4t\sin\alpha\cos\alpha = -2t\sin2\alpha$. For a determinant of one up and one down electron there is no exchange between them, so $\langle\hat n_{i\uparrow}\hat n_{i\downarrow}\rangle = \langle\hat n_{i\uparrow}\rangle\langle\hat n_{i\downarrow}\rangle = \cos^2\alpha\sin^2\alpha$ on each site, and the interaction energy is $2U\cos^2\alpha\sin^2\alpha = \tfrac12U\sin^22\alpha$. Therefore

$$
E(s) = -2ts+\tfrac12Us^2,\qquad s = \sin2\alpha\in[0,1].
$$

Restricted Hartree–Fock has both electrons in the same spatial orbital, $\alpha = \pi/4$, $s=1$: $E_{\rm RHF} = -2t+U/2$.

**(b)** $dE/ds = -2t+Us = 0$ at $s^* = 2t/U$, which lies in the allowed range only if $U\ge2t$. So

$$
E_{\rm UHF} = \begin{cases}-2t+\tfrac12U, & s=1, & U\le2t,\\[1ex] -\dfrac{2t^2}{U}, & s = \dfrac{2t}{U}, & U>2t .\end{cases}
$$

Below $U_c=2t$ the best determinant is the symmetric one. Above it the two spin orbitals separate towards opposite sites: the determinant lowers its repulsion by putting spin up mostly on site 1 and spin down mostly on site 2. Energy and its first derivative are continuous at $U_c$. In quantum chemistry this is the Coulson–Fischer point of a stretched bond.

**(c)** From (7.2), $E_- = \tfrac12(U-\sqrt{U^2+16t^2})\to-4t^2/U$. The broken-symmetry determinant gives $-2t^2/U$, exactly **half** of the superexchange energy. It contains the configuration $\lvert\uparrow,\downarrow\rangle$ but not its partner $\lvert\downarrow,\uparrow\rangle$, and the singlet gains a further $2t^2/U$ from resonance between the two.

**(d)** $\langle\hat n_{1\uparrow}-\hat n_{1\downarrow}\rangle = \cos^2\alpha-\sin^2\alpha = \cos2\alpha = \sqrt{1-s^2}$, which is zero for $U\le2t$ and $\sqrt{1-4t^2/U^2}$ above. The overlap of the two spatial orbitals is $\langle\phi_\uparrow\vert\phi_\downarrow\rangle = 2\sin\alpha\cos\alpha = s$, so $\langle\hat{\mathbf S}^2\rangle/\hbar^2 = 1-s^2$: zero (a pure singlet) for $U\le2t$, rising to 1 as $U\to\infty$, where the determinant $\lvert\uparrow,\downarrow\rangle$ is an equal mixture of the singlet and the $M=0$ triplet.

At $U=4t$: $E_{\rm RHF} = 0$, $E_{\rm UHF} = -0.5\,t$ with $s=\tfrac12$, site moment 0.866 and $\langle\hat{\mathbf S}^2\rangle = 0.75\,\hbar^2$; $E_{\rm exact} = -0.828\,t$. (A numerical minimisation over $\alpha$ with the matrices of script 01 reproduces these.)

*Gained:* a qualitatively correct energy at large $U$ (it tends to zero as the bond is stretched, instead of rising as $U/2$), and the right picture of electrons localising on separate atoms. *Lost:* the state is no longer a spin eigenstate and has a static magnetic moment on each atom that the true singlet ground state does not have. This is the "symmetry dilemma" of mean-field theory. The same trade is made whenever a spin-polarised DFT calculation of an antiferromagnetic insulator is used to represent a correlated state: the broken-symmetry solution gets energies and densities roughly right while misrepresenting the wavefunction.

## Problem 7 ★★ From Sirius B to a neutron star

**(a)** A uniform sphere has $n = 3N/4\pi R^3$, so $k_F = (3\pi^2n)^{1/3} = (9\pi N/4)^{1/3}/R$ and

$$
E(R) = \frac35N\,\frac{\hbar^2}{2m_e}\Big(\frac{9\pi N}{4}\Big)^{2/3}\frac1{R^2}-\frac35\,\frac{GM^2}{R},\qquad M = N\mu_em_u .
$$

Setting $dE/dR=0$ gives $2E_{\rm kin} = \lvert E_{\rm grav}\rvert$ (the virial theorem), and

$$
R = \Big(\frac{9\pi}{4}\Big)^{2/3}\frac{\hbar^2}{G\,m_e\,(\mu_em_u)^{5/3}\,M^{1/3}} .
$$

The radius decreases as $M^{-1/3}$. For Sirius B, with $(9\pi/4)^{2/3} = 3.683$, this is $7.20\times10^6$ m $=7200$ km. The exact polytrope has the same form with coefficient 4.512 in place of 3.683 (8826 km); the uniform sphere is too small by 18% because it neglects the central concentration. Both exceed the measured 5634 km by a wide margin. The non-relativistic theory is inadequate for a star at 70% of the Chandrasekhar mass: relativistic electrons are more compressible, and the star is smaller.

**(b)** $GM/Rc = (6.6743\times10^{-11}\times1.018\times1.988\times10^{30})/(0.008098\times6.957\times10^8\times2.998\times10^8) = 8.00\times10^4$ m/s $=80.0$ km/s, against $80.65\pm0.77$ km/s measured.

**(c)** In (a) the radius scales as $1/[m_f\,(\text{mass per fermion})^{5/3}]$ at fixed $M$, where $m_f$ is the mass of the degenerate fermion. For a white dwarf $m_f=m_e$ and the mass per fermion is $\mu_em_u = 2m_u$. For a neutron star $m_f = m_n$ and the mass per fermion is $m_n$. So

$$
\frac{R_{\rm NS}}{R_{\rm WD}} = \frac{m_e}{m_n}\Big(\frac{2m_u}{m_n}\Big)^{5/3} = \frac{1}{1838.7}\times3.130 = 1.702\times10^{-3}.
$$

The polytropic white-dwarf radius at $1.4\,M_\odot$ is $8826\times(1.4/1.018)^{-1/3} = 7937$ km, so $R_{\rm NS} = 13.5$ km. Measured neutron-star radii are 11–13 km. The estimate is far better than it deserves to be, as (d) shows.

**(d)** Mean density: $\bar\rho = 1.4M_\odot/(\tfrac43\pi R^3) = 2.7\times10^{17}\ \text{kg m}^{-3}$, the density of nuclear matter. Then $n = \bar\rho/m_n = 1.6\times10^{44}\ \text{m}^{-3}$, $k_F = (3\pi^2n)^{1/3} = 1.68\ \text{fm}^{-1}$, $\hbar k_Fc = 332$ MeV, and $x = 332/939.6 = 0.35$ at the mean density (0.64 at the centre of the polytrope, where the density is six times the mean). The compactness is $GM/Rc^2 = 0.153$; the radius of the star is only 3.3 Schwarzschild radii.

The Newtonian ideal-gas Chandrasekhar mass is $5.83\,M_\odot\times(m_u/m_n)^2 = 5.73\,M_\odot$.

*Why the ideal-gas limit in general relativity is only $0.7\,M_\odot$:* with $GM/Rc^2\sim0.15$, pressure and kinetic energy are themselves sources of gravity (the Tolman–Oppenheimer–Volkoff equation), so stiffening the star by raising its pressure also strengthens the pull, and the instability sets in long before the neutrons are ultra-relativistic.

*Why real neutron stars reach $2\,M_\odot$:* at $k_F\approx1.7\ \text{fm}^{-1}$ neutrons are closer together than the range of the nuclear force, whose short-range repulsion supplies more pressure than degeneracy does. The maximum mass of a neutron star is a measurement of the nuclear equation of state, not of the exclusion principle alone.

## Problem 8 ★★ Intensity interferometry of Sirius

**(a)** $\theta_\star = 6.0\ \text{mas} = 2.909\times10^{-8}$ rad. The first zero of $J_1(x)$ is at $x = 3.832$, so $d_0 = 3.832\lambda/\pi\theta_\star = 1.22\lambda/\theta_\star = 21.0$ m. At 5 m: $x = \pi\theta_\star d/\lambda = 0.914$, $\gamma = 2J_1(x)/x = 0.899$, $g^{(2)}-1 = 0.81$. At 10 m: $x = 1.828$, $\gamma = 0.637$, $g^{(2)}-1 = 0.41$.

**(b)** $\Delta\nu = c\,\Delta\lambda/\lambda^2 = 1.2\times10^{12}$ Hz, so $\tau_c\approx0.83$ ps. The correlator integrates over $T_d = 10$ ns, of which only a fraction $\tau_c/T_d\approx8\times10^{-5}$ carries excess correlation. The measured $g^{(2)}-1$ at zero baseline is of order $10^{-4}$ instead of 1. Narrowing the filter lengthens $\tau_c$ but reduces the photon rate in proportion; the two effects cancel in the signal-to-noise ratio, so the sensitivity does not depend on the optical bandwidth.

**(c)** $hc/\lambda k_BT = (6.626\times10^{-34}\times2.998\times10^8)/(5\times10^{-7}\times1.381\times10^{-23}\times9940) = 2.895$, so $\delta = 1/(e^{2.895}-1) = 0.059$. Bunching is the statement that the probability of a second photon in the same mode is enhanced by the presence of the first; if modes are nearly empty there are few pairs to enhance. The excess coincidence rate is proportional to $\delta$ times the singles rate, and the signal-to-noise ratio in a given time is proportional to $\delta$ (multiplied by the detection efficiency and by the fraction of one coherence area that each mirror covers). Hot stars are good targets and cool ones hopeless, whatever their brightness; the stars measured this way in the 1960s and 1970s were all hotter than the Sun. For a laser well above threshold $\delta\gg1$ but the light is coherent and $g^{(2)}=1$: a large $\delta$ helps only for chaotic light.

**(d)** The intensities are correlated after detection, as electrical signals of bandwidth $1/T_d$. The paths must be equal only to within a small fraction of $cT_d = 3.0$ m, say centimetres, compared with a fraction of 500 nm for the Michelson interferometer: a tolerance looser by five to six orders of magnitude. Atmospheric turbulence changes optical paths by micrometres and is irrelevant. This is the point made in Section 8.2: correlating intensities discards the optical phase and measures $\lvert\gamma\rvert^2$. The cost is sensitivity (b, c) and the loss of the phase of $\gamma$, so that only centro-symmetric source models can be fitted without further information.

## Problem 9 ★★ LDA exchange and self-interaction in H and He

**(a)** *Helium.* The Hartree energy is the classical self-energy of the whole density, $E_H = \tfrac5{16}\zeta\cdot2^2 = \tfrac54\zeta = 2.1094\,E_h$. It counts four pairings of the two charge clouds: electron 1 with 2, 2 with 1, and each electron with itself, all divided by two. The true repulsion in the determinant is one pair, $J_{1s1s} = \tfrac58\zeta$. In (4.1), with spin-orbitals $a,b\in\{1s\!\uparrow,1s\!\downarrow\}$, the direct sum is $\tfrac12\cdot4J = 2J = E_H$ and the exchange sum has only the two same-spin terms $a=b$: $E_x = -\tfrac12\cdot2J = -J$. So

$$
E_x = -\tfrac12E_H = -\tfrac58\zeta = -1.0547\,E_h .
$$

*Hydrogen.* One electron has no repulsion at all, but $E_H = \tfrac5{16} = 0.3125\,E_h\neq0$. The single $a=b$ exchange term must cancel it exactly: $E_x = -E_H = -0.3125\,E_h$. In both cases the role of exchange is to remove the interaction of each electron with itself. In helium that is half of $E_H$, in hydrogen all of it.

**(b)** For $n = N_e(\zeta^3/\pi)e^{-2\zeta r}$,

$$
\int n^{4/3}d^3r = \Big(\frac{N_e\zeta^3}{\pi}\Big)^{4/3}4\pi\int_0^\infty r^2e^{-8\zeta r/3}dr = \Big(\frac{N_e\zeta^3}{\pi}\Big)^{4/3}\frac{8\pi\cdot27}{512\,\zeta^3} = \frac{27\pi}{64}\Big(\frac{N_e}{\pi}\Big)^{4/3}\zeta .
$$

For helium ($N_e=2$, $\zeta = 1.6875$) this is $0.72584\,\zeta = 1.2249$, and with $C_x = 0.73856$,

$$
E_x^{\rm LDA} = -0.9046\,E_h .
$$

LDA recovers 85.8% of the exact $-1.0547\,E_h$. The error is $+0.150\,E_h = +4.1$ eV, far larger than any chemical energy.

**(c)** For hydrogen ($N_e=1$, $\zeta=1$) the integral is $\tfrac{27\pi}{64}\pi^{-4/3} = 0.28805$. The spin-polarised formula gives $E_x = -2^{1/3}\times0.73856\times0.28805 = -0.2680\,E_h$ against the exact $-0.3125\,E_h$. The sum $E_H+E_x^{\rm LDA} = +0.0445\,E_h = 1.21$ eV is a spurious repulsion of the electron by itself. (The LDA correlation energy, which should vanish for one electron, is about $-0.02\,E_h$ and happens to cancel half of it.)

**(d)** The residual self-repulsion is larger the more compact the electron's density, since $E_H$ of a single orbital grows as its inverse size while the approximate exchange cancels only about 86% of it. A functional with this error can therefore lower its energy by spreading an electron out: over both nuclei of a stretched $\mathrm H_2^+$, over many sites in a transition-metal oxide where the true ground state has it localised on one. This is the delocalisation error behind the metallic LDA ground state of FeO and the underestimated band gaps of Section 6.3. DFT+$U$ and hybrid functionals are partial repairs.

Total energies are nonetheless good because the LDA errors in exchange and in correlation have opposite signs. For helium the LDA correlation energy is about $-0.11\,E_h$ against the exact $-0.042\,E_h$, so the correlation error of $-0.07\,E_h$ cancels half of the $+0.15\,E_h$ exchange error. The cancellation is systematic: LDA models the exchange–correlation hole as that of a uniform gas, and although the shape of that hole is wrong for an atom, it satisfies the sum rule of Problem 4(b), which constrains the energy more than the shape does. Energy *differences* between similar bonding environments benefit further. This is the honest reason DFT works: a well-chosen uncontrolled approximation with favourable error cancellation, not a small parameter.

## Problem 10 ★★ Compressed iron and the density deficit of the inner core

**(a)** Solving $P(\eta) = 329$ GPa by bisection gives $\eta = 0.8378$, $V/V_0 = 0.5880$, $V = 6.594\ \text{Å}^3$ per atom, and

$$
\rho = \frac{55.845\,m_u}{V} = 14.06\times10^3\ \text{kg m}^{-3}
$$

(the zero-pressure density is $8.27\times10^3$; iron at the inner-core boundary is compressed by a factor 1.7). The bulk modulus $K_T = -V\,dP/dV = -(\eta/3)\,dP/d\eta$, evaluated by numerical differentiation, is 1390 GPa, eight and a half times its zero-pressure value.

**(b)** At fixed volume the pressure of the hot solid is $P_{300}(V)+P_{\rm th}$. So the volume of iron at 329 GPa and core temperature is the volume at which the cold isotherm reads $329-55 = 274$ GPa: $\eta = 0.8497$, $\rho = 13.48\times10^3\ \text{kg m}^{-3}$. Repeating with $P_{\rm th} = 45$ and 65 GPa gives 13.59 and $13.37\times10^3$. Against the PREM value 12.76:

$$
\frac{\rho_{\rm Fe}-\rho_{\rm PREM}}{\rho_{\rm Fe}} = 5.3\%\ \ (4.5\%\text{ to }6.1\%).
$$

The inner core is about 5% less dense than pure hcp iron at the same conditions, consistent with the "few per cent" quoted in the notes and requiring a few weight per cent of lighter elements (Si, S, O, C, H are the candidates). Nickel, slightly denser than iron, makes the deficit a little larger.

**(c)** $\Delta P = K_T\,\Delta V/V\approx(1200\text{ to }1400\ \text{GPa})\times0.01 = 12$ to 14 GPa. The whole density deficit of (b) corresponds to $0.053\times K_T\approx65$–75 GPa. A 1% volume error is therefore a fifth of the signal, and is as large as the uncertainty from the thermal pressure. Inferring core composition from a density deficit requires equations of state good to a few tenths of a per cent in volume for iron *and* for each candidate alloy. Uncorrected DFT is not that accurate in absolute volume (Section 6.3), so in practice calculations are anchored to static compression data where they overlap and used for what experiment cannot reach: the thermal pressure, the effect of alloying, and the liquid.

**(d)** Any one of: refit the same data with a different functional form (third-order Birch–Murnaghan) and compare the extrapolations, which differ at the per cent level at 329 GPa; compare with shock-wave (Hugoniot) or ramp-compression data, which reach and exceed core pressures, after reduction to an isotherm; compare with a DFT compression curve, which is computed at each volume and does not extrapolate; check that no phase transition intervenes between 200 and 329 GPa. A fitted equation of state is an interpolation formula, and outside its data range the choice of form is an uncontrolled assumption.

## Problem 11 ★★ Six claims to criticise

**(a) Wrong as stated.** Antisymmetry forces the wavefunction to vanish when two electrons of the *same spin* coincide. Two electrons of opposite spin may be at the same point: in the helium ground state the spatial function is symmetric and is not zero at $\mathbf r_1=\mathbf r_2$. Opposite-spin electrons are kept apart only by their Coulomb repulsion, which reduces the wavefunction at coincidence without making it vanish. That reduction is the correlation that Hartree–Fock omits.

**(b) Formally true premise, false conclusion.** The total state is antisymmetric under exchange of any two electrons. But by (1.8) the exchange terms in any expectation value contain the overlap $\phi_a^*(\xi)\phi_b(\xi)$ of the two orbitals, which for an atom here and an electron in another galaxy is zero to any number of decimal places. Antisymmetrising then changes no prediction. Energy levels depend on distant electrons only through their actual interactions, which are a separate matter.

**(c) Wrong.** The Hohenberg–Kohn theorems and the Kohn–Sham construction are exact: with the true $E_{xc}$ the Kohn–Sham equations give the exact ground-state energy and density of the fully correlated system. "Correlation" is in the name of the functional. What is true is that (i) the Kohn–Sham *equations* have mean-field form, each orbital moving in a local potential; (ii) the Kohn–Sham determinant is not the wavefunction; (iii) practical functionals treat correlation approximately and fail where it is strong (Mott insulators, stretched bonds). Hartree–Fock, by contrast, neglects correlation by definition but treats exchange exactly.

**(d) Wrong: it confuses two kinds of error.** Convergence with respect to basis and sampling removes the controlled numerical errors and shows that the equations of the chosen functional have been solved. The dominant error is the functional itself, which for a phase boundary is typically several gigapascals (98 GPa in LDA against 109 GPa in GGA for the static post-perovskite transition). The honest statement is "our PBE transition pressure is X, converged to 0.1 GPa; LDA gives Y", with the spread, calibrated against known transitions, as the uncertainty.

**(e) Wrong mechanism.** The pressure of a relativistic degenerate gas does not saturate. From (5.9) it rises without limit as $n^{4/3}$. What changes is the exponent: from $\tfrac53$ to $\tfrac43$. Hydrostatic equilibrium under self-gravity needs the pressure to rise faster than $\rho^{4/3}$ under compression, because the gravitational pressure of a star of fixed mass itself scales as $\rho^{4/3}$. At exponent exactly $\tfrac43$ the two scale identically, compression gains nothing, and only one mass is in (neutral) equilibrium. Above that mass gravity wins at every radius.

**(f) Misleading.** The correlation Hanbury Brown and Twiss measured is predicted exactly by classical wave theory for chaotic light: it is the correlation of intensity fluctuations within a coherence area. Their result is *consistent* with photons being bosons, and (8.6) gives the same formula, but a classical field does as well, so it cannot be said to have shown it. Evidence that requires quantisation comes from effects with no classical-wave description: antibunching of light from a single emitter, a Hong–Ou–Mandel dip deeper than 50%, and, for the sign of the exchange symmetry, the contrast between bunching of bosonic and antibunching of fermionic atoms.

## Problem 12 ★★★ $\mathrm H^-$ and $\mathrm{Li}^+$ in Hartree–Fock and beyond (computational)

The changes to script 02 are: set `Z`; delete or replace the assertions that compare with helium reference values; for $Z=1$ replace the update of the orbital by a mixed density matrix, `D = (1 - mix) * D + mix * np.outer(cvec, cvec)` with `mix = 0.5`, building the Fock matrix from the mixed `D`. The basis of 18 even-tempered Gaussians with exponents from 0.006 to $3.5\times10^4\ a_0^{-2}$ is adequate for all three ions: repeating $Z=1$ with 22 functions starting at 0.0015, and $Z=3$ with 20 functions starting at 0.012, changes every energy quoted below by less than $10^{-5}\,E_h$.

**(a) $\mathrm{Li}^+$.**

| Quantity | Computed | Reference |
|---|---|---|
| $E_{\rm HF}$ | $-7.23641\,E_h$ | Hartree–Fock limit $-7.23642$ |
| $\varepsilon_{1s}$ | $-2.79236\,E_h$ | |
| $1\,{}^1S$, $s$-wave full CI | $-7.25248\,E_h$ | exact $-7.27991$ |
| $2\,{}^3S$ | $-5.10936\,E_h$ | exact $-5.11073$ |
| $2\,{}^1S$ | $-5.03766\,E_h$ | exact $-5.04088$ |
| Splitting $2\,{}^1S-2\,{}^3S$ | 1.951 eV | measured 1.902 eV |

The $s$-wave splitting is 2.6% high, as it was for helium (0.818 against 0.796 eV). First-order theory gave 3.58 eV. Ionisation energy: Koopmans, $-\varepsilon_{1s} = 75.98$ eV; $\Delta$SCF, $E(\mathrm{Li}^{2+})-E_{\rm HF} = (-4.5+7.23641)E_h = 74.46$ eV; exact 75.64 eV. Koopmans is closer than $\Delta$SCF, as for helium (24.98 and 23.45 against 24.59 eV). This is a cancellation of errors: freezing the orbital of the ion makes the Koopmans ionisation energy too large, neglecting the correlation energy of the two-electron system (the one-electron ion has none) makes it too small, and the two partly cancel. $\Delta$SCF removes the first error and keeps the second.

**(b) $\mathrm H^-$.** With the undamped iteration the energy never settles: successive iterates alternate between a compact orbital and a very diffuse one. A compact orbital produces a strongly repulsive Hartree potential, whose lowest eigenfunction is diffuse; a diffuse orbital screens the proton hardly at all, and its Fock operator returns a compact orbital. The fixed-point map has slope steeper than $-1$ at the solution, so simple iteration diverges into a two-cycle. Mixing with `mix = 0.5` converges in about 20 iterations to

$$
E_{\rm HF} = -0.48793\,E_h,\qquad\varepsilon_{1s} = -0.04622\,E_h,\qquad -V/T = 2.00000 .
$$

Since $E_{\rm HF}>-0.5\,E_h$, the energy of a hydrogen atom plus a free electron at rest, **Hartree–Fock does not bind $\mathrm H^-$**: it is unstable by 0.33 eV at this level. The orbital energy is negative, so Koopmans' theorem would call the ion bound by 1.26 eV; that is the energy to remove an electron leaving the other in the diffuse Hartree–Fock orbital rather than in a relaxed hydrogen $1s$ orbital, and the frozen-orbital assumption is badly wrong here. The need for damping is typical. Self-consistency iterations for metals and for large cells suffer the same "charge sloshing", and every production code mixes densities.

**(c)** The $s$-wave full-CI ground state is $-0.51449\,E_h$ (the known radial limit is $-0.514496$). This is below $-0.5$: with radial correlation alone $\mathrm H^-$ is bound, by 0.39 eV, about half of the true 0.755 eV. The fraction of the correlation energy recovered by $s$ functions is

| $Z$ | $E_{\rm HF}$ | $s$-wave CI | Exact | Radial fraction |
|---|---|---|---|---|
| 1 | $-0.48793$ | $-0.51449$ | $-0.52775$ | 67% |
| 2 | $-2.86168$ | $-2.87902$ | $-2.90372$ | 41% |
| 3 | $-7.23641$ | $-7.25248$ | $-7.27991$ | 37% |

In $\mathrm H^-$ the dominant correlation is "in–out": one electron stays close to the proton, nearly a hydrogen $1s$, while the other sits far outside in the weak field of the polarisable neutral atom. That is a radial structure, $\varphi(r_1,r_2)\approx u(r_1)w(r_2)+w(r_1)u(r_2)$ with two different radial functions, which a single doubly occupied orbital cannot represent and an $s$-wave CI can. As $Z$ grows both electrons are held in the same compact shell, in–out correlation loses its advantage, and angular correlation (the electrons on opposite sides of the nucleus) takes a larger and eventually constant share.

**(d)**

| $Z$ | $E_{\rm corr}$ ($E_h$) | $E_{\rm corr}$ (eV) | $\lvert E_{\rm corr}/E_{\rm exact}\rvert$ |
|---|---|---|---|
| 1 | $-0.03982$ | $-1.08$ | 7.5% |
| 2 | $-0.04204$ | $-1.14$ | 1.4% |
| 3 | $-0.04351$ | $-1.18$ | 0.6% |

The correlation energy is almost independent of $Z$ while the total energy grows as $Z^2$. This is the $1/Z$ expansion again: $Z^2\epsilon_0$ and $Z\epsilon_1$ are reproduced exactly by Hartree–Fock, so the correlation energy begins at the $Z$-independent second-order term, and tends to a constant (about $-0.047\,E_h$) as $Z\to\infty$. "About 1 eV per electron pair" is this constant. It is a negligible fraction of the energy of a heavy ion and the whole of the binding of $\mathrm H^-$.

## Problem 13 ★★★ The Hubbard ring: from band to Heisenberg magnet (computational)

**(a)** With `c = fermion_ops(8)` and mode index $2(i-1)$ for site $i$ spin up and $2(i-1)+1$ for spin down, the Hamiltonian is the sum of `-t * (dag[p] @ c[q] + dag[q] @ c[p])` over the four bonds and both spins, plus `U * n[2i] @ n[2i+1]` over the sites. The matrices returned by `fermion_ops` already contain the Jordan–Wigner strings, so they satisfy (3.5) for every pair of modes whatever their separation in the ordering, and any bilinear $\hat c_p^\dagger\hat c_q$ is represented correctly. Written by hand in Pauli matrices, a hop between modes $p<q$ is $\tfrac12(X_pX_q+Y_pY_q)$ times $Z$ on every mode in between. Even a nearest-neighbour hop of an up electron passes over the intervening down mode, and the bond from site 4 back to site 1 passes over six modes. Omitting those strings gives a Hamiltonian with a different spectrum (Problem 5(d) is the simplest case).

Restricting to the sector $N_\uparrow=N_\downarrow=2$ leaves $\binom42^2 = 36$ states.

**(b)** Energies in units of $t$:

| $U/t$ | $E_0$ | $\langle\hat n_{1\uparrow}\hat n_{1\downarrow}\rangle$ | $\langle\hat{\mathbf S}_1\cdot\hat{\mathbf S}_2\rangle/\hbar^2$ | Gap to $S=1$ | $-12t^2/U$ | $4t^2/U$ |
|---|---|---|---|---|---|---|
| 0 | $-4.0000$ | (degenerate) | (degenerate) | 0 | | |
| 2 | $-2.8284$ | 0.1133 | $-0.363$ | 0.1426 | $-6$ | 2 |
| 4 | $-2.1027$ | 0.0718 | $-0.412$ | 0.2963 | $-3$ | 1 |
| 8 | $-1.3202$ | 0.0325 | $-0.460$ | 0.3323 | $-1.5$ | 0.5 |
| 20 | $-0.5857$ | 0.0070 | $-0.491$ | 0.1859 | $-0.6$ | 0.2 |
| 40 | $-0.2981$ | 0.0018 | $-0.498$ | 0.0982 | $-0.3$ | 0.1 |

The double occupancy falls from the uncorrelated value $\tfrac14$ towards zero, the neighbouring spins become increasingly antiparallel, and the spin gap is not monotonic: it grows from zero, peaks between $U=4t$ and $U=12t$ and then falls as $4t^2/U$.

**(c)** The bonds are (1,2), (2,3), (3,4), (4,1), so $\sum_{\langle ij\rangle}\hat{\mathbf S}_i\cdot\hat{\mathbf S}_j = (\hat{\mathbf S}_1+\hat{\mathbf S}_3)\cdot(\hat{\mathbf S}_2+\hat{\mathbf S}_4)\equiv\hat{\mathbf S}_A\cdot\hat{\mathbf S}_B = \tfrac12[\hat{\mathbf S}^2-\hat{\mathbf S}_A^2-\hat{\mathbf S}_B^2]$. In units of $\hbar^2$ this is $\tfrac12[S(S+1)-S_A(S_A+1)-S_B(S_B+1)]$ with $S_A,S_B\in\{0,1\}$. The minimum is $S_A=S_B=1$, $S=0$: $\tfrac12(0-2-2) = -2$. The lowest triplet has $S_A=S_B=1$, $S=1$: $\tfrac12(2-4) = -1$. Including the constant $-\tfrac14$ on each of the four bonds,

$$
E_0 = J_{\rm ex}(-2-1) = -\frac{12t^2}{U},\qquad E_{S=1}-E_0 = J_{\rm ex} = \frac{4t^2}{U},\qquad\langle\hat{\mathbf S}_1\cdot\hat{\mathbf S}_2\rangle = -\tfrac12\hbar^2 .
$$

At $U=20t$ the exact energy differs from $-12t^2/U$ by 2.4% and at $U=40t$ by 0.6%, a factor of four for a doubling of $U$: the correction is of relative order $t^2/U^2$, the next term of the strong-coupling expansion, as in (7.4). The gap (0.0982 against 0.1 at $U=40t$) and the spin correlation ($-0.498$ against $-0.5$) converge in the same way. The ground state is a singlet in which each sublattice has spin 1: the quantum version of a Néel antiferromagnet, with no static moments.

**(d)** The single-particle energies on the ring are $-2t\cos k$ with $k = 0,\pm\pi/2,\pi$: $-2t,0,0,+2t$. Four electrons fill the $k=0$ level and put two into the doubly degenerate level at zero energy, an open shell. Two electrons in two degenerate orbitals form one triplet and three singlets; in the sector $N_\uparrow=N_\downarrow$ that is four states with $E=-4t$.

The degenerate orbitals can be chosen real and confined to separate sublattices, $\phi_a\propto(1,0,-1,0)$ and $\phi_b\propto(0,1,0,-1)$. For an on-site interaction the exchange integral between them is $K_{ab} = U\sum_i\phi_a(i)^2\phi_b(i)^2 = 0$. So at first order in $U$ the triplet and the open-shell singlet remain degenerate (both shift by $\tfrac34U$; the two closed-shell singlets shift by $\tfrac54U$). The splitting appears at second order and favours the **singlet**: numerically the gap is $U^2/16t$ for small $U$ (0.00061$t$ at $U=0.1t$). Hund's first rule would suggest the triplet, but the rule rests on a positive exchange integral between degenerate orbitals that share the same region of space (2.3), and here that integral vanishes. The singlet ground state for every $U>0$ is an instance of Lieb's theorem (1989) for the half-filled Hubbard model on a bipartite lattice with equal sublattices. It connects smoothly to the Heisenberg singlet of (c), and is the same antiferromagnetic superexchange that Section 7 found for the dimer.
