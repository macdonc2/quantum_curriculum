# Module 11: Identical particles and second quantisation

## Overview

Every system so far has contained one particle, or several that could be told apart. Two electrons cannot be told apart, and quantum mechanics turns that fact into a restriction on the states the pair may occupy: the state of $N$ identical particles is either unchanged by every exchange of two of them (bosons) or changes sign under every such exchange (fermions). No force is involved. The restriction alone produces the shell structure of atoms and the periodic table, the covalent bond, the stiffness of metals, the existence and the maximum mass of white dwarfs, ferromagnetism, and Bose–Einstein condensation.

The first third of the module derives these consequences with wavefunctions. The middle third rebuilds the theory in the language that all later many-particle physics uses: Fock space and creation and annihilation operators, in which the symmetry is carried by the operator algebra and never has to be imposed by hand. This is the language of quantum field theory ([Module 19](../19-free-quantum-fields/README.md)) and of quantum matter ([Module 25](../25-many-body/README.md)). The last third is about how interacting electrons are computed in practice: Hartree–Fock theory, density functional theory, and the Hubbard model as the smallest model of what both miss. Density functional theory is given room because it is the engine of ab initio mineral physics, and a geophysicist who uses its output should know which of its errors are controlled and which are not.

The module closes with two-particle interference (the Hong–Ou–Mandel and Hanbury Brown–Twiss effects), where exchange symmetry is observed directly rather than inferred from energies.

**Prerequisites.** [Module 04](../04-harmonic-oscillator/README.md) (ladder operators, phonons) and [Module 10](../10-symmetries/README.md) (symmetry operators, irreducible representations of finite groups). The examples also use spin and the addition of angular momentum ([Module 05](../05-angular-momentum-and-spin/README.md)), hydrogenic orbitals and atomic units ([Module 06](../06-central-potentials-hydrogen/README.md)), and the variational method, perturbation theory and the Born–Oppenheimer approximation ([Module 07](../07-approximation-methods/README.md)).

**Learning objectives.** After this module you will be able to

- state the symmetrisation postulate and the spin–statistics connection, and decide whether a composite particle is a boson or a fermion;
- write Slater determinants and permanents, and decide when (anti)symmetrisation can be ignored;
- compute direct and exchange integrals and explain the ortho–para splitting of helium and the electrostatic origin of magnetic coupling;
- work in Fock space: use the (anti)commutation relations, change basis, and write any one- or two-body operator in second-quantised form;
- map fermions to qubits with the Jordan–Wigner transformation;
- derive the Hartree–Fock equations, solve them in a finite basis, and say what correlation energy is;
- derive the Fermi energy, degeneracy pressure and Sommerfeld heat capacity, the Chandrasekhar mass, and the Bose–Einstein condensation temperature, and put numbers to each;
- state and prove the Hohenberg–Kohn theorems, write the Kohn–Sham equations, and separate the controlled from the uncontrolled approximations in a density-functional calculation;
- solve the two-site Hubbard model and use it to explain the covalent bond and superexchange;
- predict the outcome of two-particle interference experiments for bosons and fermions.

## Bridge from wave physics

Half of this module maps exactly onto things you know. The other half has no classical-wave counterpart at all, and it is better to know in advance which is which.

| Quantum mechanics | Wave physics | Where the map fails |
|---|---|---|
| Occupation number $n_k$ of a single-particle mode; $\hat a_k^\dagger$ adds a particle | Excitation level of normal mode $k$; quantised mode amplitude ([Module 04](../04-harmonic-oscillator/README.md), phonons) | Exact for bosons. Fermion modes hold at most one quantum and their amplitudes anticommute; there is no classical field of which they are the quanta |
| Field operator $\hat\psi(\mathbf x) = \sum_k\phi_k(\mathbf x)\,\hat a_k$ | Modal expansion of a displacement field, $\mathbf u(\mathbf x) = \sum_k\mathbf u_k(\mathbf x)\,q_k$ | $\hat\psi$ is not Hermitian and not observable; for massive particles the number of quanta is conserved |
| Many-body wavefunction $\Psi(\mathbf x_1,\dots,\mathbf x_N)$ | None | A function on $3N$-dimensional configuration space, not a field in three dimensions. Storage grows exponentially with $N$ |
| Self-consistent field (Hartree–Fock, Kohn–Sham) | Self-gravitation in normal-mode theory: displacement changes density, Poisson's equation returns a potential that enters the equation of motion | The exchange term is a non-local integral operator with no classical origin |
| Hohenberg–Kohn theorem | A uniqueness theorem for an inverse problem: the "data" $n(\mathbf x)$ determine the "model" $v(\mathbf x)$ | It is an existence proof only; nothing about stability or construction |
| White-dwarf structure equations | Hydrostatic Earth model (Adams–Williamson); Lane–Emden equation | None. Same equations, different equation of state |
| Hanbury Brown–Twiss correlation $g^{(2)} = 1+\lvert\gamma\rvert^2$ | Cross-correlation of the *intensities* of a diffuse noise field at two receivers; van Cittert–Zernike theorem | None for chaotic light. Fermion antibunching and the Hong–Ou–Mandel dip have no classical-wave description |

Two points deserve emphasis. First, "second quantisation" is what you already did to the elastic field in Module 04: expand in normal modes, promote each mode amplitude to a ladder operator. The only new step is to apply the same construction to the Schrödinger field of a massive particle, and to learn the fermionic variant in which commutators become anticommutators. Second, exchange antisymmetry is not a wave phenomenon in ordinary space. It lives in configuration space, and the intuition of a single wave in three dimensions fails completely there. Every method in Sections 4 to 6 is a way of getting back to three-dimensional objects (orbitals, densities) without losing too much.

## 1. Exchange symmetry

### 1.1 Indistinguishability

Classical identical particles can be labelled, because each follows a trajectory that can be tracked. Quantum particles have no trajectories. Once two wavepackets of the same species have overlapped, nothing in any later measurement can say which particle is which. Write $\xi = (\mathbf x,\sigma)$ for the position and spin projection of one particle, and define the exchange operator by

$$
\hat P_{12}\,\Psi(\xi_1,\xi_2) = \Psi(\xi_2,\xi_1) .
\tag{1.1}
$$

**Symbols**

- $\xi_i = (\mathbf x_i,\sigma_i)$: position (m) and spin projection (dimensionless label) of particle $i$.
- $\Psi(\xi_1,\dots,\xi_N)$: $N$-particle wavefunction ($\text{m}^{-3N/2}$).
- $\hat P_{ij}$: operator exchanging the coordinates of particles $i$ and $j$ (dimensionless); Hermitian and unitary, with $\hat P_{ij}^2 = \mathbb 1$.

"Identical" means that the labels are not observable: every observable, the Hamiltonian included, is a symmetric function of the particle labels,

$$
[\hat P_{ij},\hat O] = 0 \quad\text{for every observable } \hat O .
\tag{1.2}
$$

**Symbols**

- $\hat O$: any observable of the $N$-particle system (units of the observable).

Since $\hat P_{ij}^2=\mathbb 1$ the eigenvalues of each exchange are $\pm1$, and since $[\hat P_{ij},\hat H]=0$ they are conserved. But (1.2) does not by itself force a state to be an eigenstate of every $\hat P_{ij}$. For $N\ge3$ the permutation group $S_N$ is non-abelian and has irreducible representations of dimension greater than one (in the language of [Module 10](../10-symmetries/README.md): $S_3$ is isomorphic to the point group $C_{3v}$ treated there, whose irreducible representations are two of dimension one and one of dimension two); states transforming under those ("parastatistics") are mathematically consistent with (1.2). Nature uses only the two one-dimensional representations. This is an independent postulate:

$$
\hat P_{ij}\,\Psi = +\Psi \ \text{for all } i,j \ \ (\text{bosons}),
\qquad
\hat P_{ij}\,\Psi = -\Psi \ \text{for all } i,j \ \ (\text{fermions}).
\tag{1.3}
$$

The sign is a fixed property of the species. Because every observable commutes with every exchange, no physical process takes a symmetric state to an antisymmetric one.

In two spatial dimensions the argument changes. Exchanging two particles twice traces a closed loop of one around the other, which in three dimensions can be contracted to nothing (hence $\hat P^2=\mathbb 1$) but in two dimensions cannot. Any phase $e^{i\theta}$ is then allowed, and such *anyons* exist as quasiparticles of fractional quantum Hall states ([Module 26](../26-topological-phases/README.md)).

### 1.2 The spin–statistics connection

Which sign a species takes is fixed by its spin:

> Particles of integer spin (photon, phonon, ${}^4$He, pion, Higgs) are bosons. Particles of half-integer spin (electron, proton, neutron, neutrino, quark, ${}^3$He) are fermions.

Within non-relativistic quantum mechanics this is an empirical rule. It is a theorem of relativistic quantum field theory (Fierz 1939, Pauli 1940): quantising an integer-spin field with anticommutators makes observables at space-like separation fail to commute, and quantising a half-integer-spin field with commutators gives an energy with no lower bound. The proof needs the machinery of [Module 19](../19-free-quantum-fields/README.md) and is given there.

A bound composite behaves as a single boson or fermion so long as the energies involved do not resolve its constituents. Exchanging two composites exchanges all their constituents, so the sign is $(-1)^{n_F}$ with $n_F$ the number of fermions in one composite. ${}^4$He (2 protons, 2 neutrons, 2 electrons) is a boson; ${}^3$He (5 fermions) is a fermion; ${}^{87}$Rb ($37+50+37=124$) is a boson; ${}^{40}$K ($19+21+19=59$) is a fermion. The two helium isotopes are chemically identical and behave utterly differently below 3 K for this reason alone.

### 1.3 Building allowed states

Products of single-particle orbitals $\phi_a(\xi)$ are not allowed states, but projections of them are. The symmetriser and antisymmetriser are

$$
\hat S_\pm = \frac1{N!}\sum_{P\in S_N}(\pm1)^{P}\,\hat P .
\tag{1.4}
$$

**Symbols**

- $P$: a permutation of the $N$ particle labels; $\hat P$ the operator that performs it.
- $(\pm1)^P$: $+1$ for bosons; for fermions the parity of $P$ ($+1$ for an even number of exchanges, $-1$ for odd).
- $\hat S_\pm$: projector onto the totally symmetric ($+$) or antisymmetric ($-$) subspace; $\hat S_\pm^2 = \hat S_\pm$.

For two particles in different orthonormal orbitals $a\ne b$,

$$
\Psi_\pm(\xi_1,\xi_2) = \frac1{\sqrt2}\big[\phi_a(\xi_1)\phi_b(\xi_2)\pm\phi_b(\xi_1)\phi_a(\xi_2)\big].
\tag{1.5}
$$

**Symbols**

- $\phi_a(\xi)$: single-particle orbital including its spin part, orthonormal: $\sum_\sigma\int\phi_a^*\phi_b\,d^3x = \delta_{ab}$ ($\text{m}^{-3/2}$).

For $N$ fermions in orbitals $a_1,\dots,a_N$ the antisymmetrised product is a **Slater determinant**,

$$
\Psi_-(\xi_1,\dots,\xi_N) = \frac1{\sqrt{N!}}\,\det\big[\phi_{a_i}(\xi_j)\big]_{i,j=1}^N ,
\tag{1.6}
$$

and for $N$ bosons the symmetrised product is a **permanent** (the determinant's expansion with every sign positive),

$$
\Psi_+(\xi_1,\dots,\xi_N) = \frac1{\sqrt{N!\,\prod_a n_a!}}\,\operatorname{perm}\big[\phi_{a_i}(\xi_j)\big]_{i,j=1}^N .
\tag{1.7}
$$

**Symbols**

- $\det[\cdot]$, $\operatorname{perm}[\cdot]$: determinant and permanent of the $N\times N$ matrix whose $(i,j)$ entry is orbital $a_i$ evaluated at the coordinates of particle $j$.
- $n_a$: number of times orbital $a$ appears in the list $a_1,\dots,a_N$ (dimensionless). For fermions every $n_a$ is 0 or 1.

Two properties of determinants carry physical weight. A determinant with two equal rows vanishes, which is the exclusion principle of Section 1.4. And a determinant is unchanged, up to a phase, when the occupied orbitals are replaced by any unitary mixture of themselves: a Slater determinant is specified by the *subspace* spanned by its orbitals, not by the orbitals individually. There is also a computational asymmetry. A determinant costs $O(N^3)$ operations; no polynomial algorithm is known for the permanent, whose exact evaluation is #P-hard (Valiant 1979). Non-interacting fermions are therefore easy to simulate classically, while sampling the output of non-interacting bosons is believed to be hard (the hardness rests on complexity-theoretic conjectures, not on a theorem), which is the basis of boson sampling ([Module 16](../16-quantum-computation/README.md)).

### 1.4 Pauli exclusion and the counting of states

If two fermions are assigned the same orbital, including the same spin projection, (1.6) is identically zero. **No two identical fermions can occupy the same single-particle state.** The original statement (Pauli 1925, for electrons in atoms) is the special case of antisymmetry for product-like states.

The symmetry changes how many states exist. For $N$ particles distributed over $M$ orbitals:

| | Number of states | $M=2,\ N=2$ |
|---|---|---|
| Distinguishable | $M^N$ | 4 |
| Bosons | $\binom{M+N-1}{N}$ | 3 |
| Fermions | $\binom{M}{N}$ | 1 |

If all allowed states are equally likely, two distinguishable particles share an orbital with probability $\tfrac12$, two bosons with probability $\tfrac23$, two fermions never. All of quantum statistical mechanics (Section 5) is this counting.

### 1.5 When does symmetrisation matter?

The joint probability density of the state (1.5) is

$$
\lvert\Psi_\pm\rvert^2 = \tfrac12\Big[\lvert\phi_a(\xi_1)\rvert^2\lvert\phi_b(\xi_2)\rvert^2+\lvert\phi_b(\xi_1)\rvert^2\lvert\phi_a(\xi_2)\rvert^2
  \pm2\,\mathrm{Re}\,\phi_a^*(\xi_1)\phi_b(\xi_1)\,\phi_b^*(\xi_2)\phi_a(\xi_2)\Big].
\tag{1.8}
$$

The last, *exchange*, term contains the product $\phi_a^*(\xi)\phi_b(\xi)$ at the same point and the same spin. If the two orbitals do not overlap, in space or in spin, it vanishes, and every prediction is the same as for distinguishable particles. An electron in a laboratory on Earth and one on the Moon are antisymmetrised in principle; doing so changes nothing. Where the orbitals do overlap, (1.8) gives for the mean square separation in one dimension

$$
\langle(x_1-x_2)^2\rangle_\pm = \langle x^2\rangle_a+\langle x^2\rangle_b-2\langle x\rangle_a\langle x\rangle_b\mp2\,\lvert\langle a\vert\hat x\vert b\rangle\rvert^2 .
\tag{1.9}
$$

**Symbols**

- $\langle x\rangle_a$, $\langle x^2\rangle_a$: moments of position in orbital $a$ (m, $\text{m}^2$).
- $\langle a\vert\hat x\vert b\rangle$: matrix element of position between the two orbitals (m).

Bosons are found closer together than distinguishable particles in the same orbitals, fermions further apart. This is loosely called an "exchange force". It is not a force: there is no potential and no mediating field, only a constraint on the state.

For a gas, the orbitals are wavepackets of size set by the thermal de Broglie wavelength, and exchange matters when neighbours overlap:

$$
n\lambda_T^3\gtrsim1,\qquad \lambda_T = \sqrt{\frac{2\pi\hbar^2}{mk_BT}} .
\tag{1.10}
$$

**Symbols**

- $n$: number density ($\text{m}^{-3}$).
- $\lambda_T$: thermal de Broglie wavelength (m).
- $T$: temperature (K); $k_B$: Boltzmann constant (J/K).

| System | $n$ ($\text{m}^{-3}$) | $T$ (K) | $\lambda_T$ | $n\lambda_T^3$ |
|---|---|---|---|---|
| Air ($\mathrm N_2$) | $2.5\times10^{25}$ | 300 | 0.019 nm | $1.7\times10^{-7}$ |
| Liquid ${}^4$He | $2.2\times10^{28}$ | 2.17 | 0.59 nm | 4.6 |
| Conduction electrons in copper | $8.5\times10^{28}$ | 300 | 4.3 nm | $6.8\times10^{3}$ |

Air is classical to a part in ten million. Electrons in a metal at room temperature are nowhere near classical, and never are below the melting point.

Exchange also enters scattering ([Module 09](../09-scattering-theory/README.md)). A detector at angle $\theta$ in the centre-of-mass frame cannot say which of two identical particles it caught, so the amplitudes $f(\theta)$ and $f(\pi-\theta)$ add before squaring: $d\sigma/d\Omega = \lvert f(\theta)\pm f(\pi-\theta)\rvert^2$ for spinless bosons ($+$) or spin-polarised fermions ($-$). At $90^\circ$ identical bosons scatter at twice the classical rate and polarised fermions not at all.

## 2. Exchange energy: helium and the origin of magnetic coupling

### 2.1 Space and spin for two electrons

The non-relativistic Hamiltonian of two electrons contains no spin operators, so its eigenfunctions factorise, $\Psi = \varphi(\mathbf r_1,\mathbf r_2)\,\chi(\sigma_1,\sigma_2)$. From [Module 05](../05-angular-momentum-and-spin/README.md), two spins $\tfrac12$ combine to total spin $S=0$ or $S=1$:

$$
\chi_{0,0} = \frac{\lvert\uparrow\downarrow\rangle-\lvert\downarrow\uparrow\rangle}{\sqrt2},
\qquad
\chi_{1,M}\in\Big\{\lvert\uparrow\uparrow\rangle,\ \frac{\lvert\uparrow\downarrow\rangle+\lvert\downarrow\uparrow\rangle}{\sqrt2},\ \lvert\downarrow\downarrow\rangle\Big\}.
\tag{2.1}
$$

**Symbols**

- $\varphi(\mathbf r_1,\mathbf r_2)$: spatial part of the two-electron wavefunction ($\text{m}^{-3}$).
- $\chi_{S,M}$: spin state of total spin $S$ and projection $M$ (dimensionless). The singlet is antisymmetric under exchange of the spins, the three triplet states symmetric.

The total wavefunction must be antisymmetric. Therefore a **singlet has a symmetric spatial function and a triplet an antisymmetric one.** The Hamiltonian does not know about spin, yet the energy depends on $S$, because $S$ dictates the spatial symmetry and the Coulomb repulsion is sensitive to that.

### 2.2 Helium: para and ortho

The ground configuration $1s^2$ puts both electrons in the same spatial orbital. The spatial function is necessarily symmetric, so the ground state is a singlet, $1\,{}^1S_0$; there is no triplet $1s^2$ state. The lowest excited configuration is $1s2s$, with two possible spatial functions $\varphi_\pm = [\phi_{1s}(\mathbf r_1)\phi_{2s}(\mathbf r_2)\pm\phi_{2s}(\mathbf r_1)\phi_{1s}(\mathbf r_2)]/\sqrt2$. They are degenerate without the electron–electron repulsion $e^2/4\pi\varepsilon_0r_{12}$. Treating the repulsion to first order ([Module 07](../07-approximation-methods/README.md); the exchange symmetry already diagonalises the perturbation in the degenerate pair) gives

$$
E_\pm = E_{1s}+E_{2s}+J\pm K ,
\tag{2.2}
$$

$$
J = \int\!\!\int\lvert\phi_a(\mathbf r_1)\rvert^2\,\frac{e^2}{4\pi\varepsilon_0r_{12}}\,\lvert\phi_b(\mathbf r_2)\rvert^2\,d^3r_1\,d^3r_2,
\qquad
K = \int\!\!\int\phi_a^*(\mathbf r_1)\phi_b^*(\mathbf r_2)\,\frac{e^2}{4\pi\varepsilon_0r_{12}}\,\phi_b(\mathbf r_1)\phi_a(\mathbf r_2)\,d^3r_1\,d^3r_2 .
\tag{2.3}
$$

**Symbols**

- $E_{1s}, E_{2s}$: one-electron energies in the field of the nucleus, $-Z^2E_h/2n^2$ (J).
- $Z$: nuclear charge number (dimensionless; 2 for helium); $n$: principal quantum number of the orbital (dimensionless; not the number density of Section 1.5).
- $E_h = m_ee^4/(4\pi\varepsilon_0)^2\hbar^2 = 27.2114$ eV: Hartree energy, the atomic unit of energy; $a_0 = 4\pi\varepsilon_0\hbar^2/m_ee^2 = 0.529177$ Å: Bohr radius, the atomic unit of length ([Module 06](../06-central-potentials-hydrogen/README.md)).
- $E_+$, $E_-$: first-order energies of the singlet (symmetric $\varphi_+$) and triplet (antisymmetric $\varphi_-$) (J).
- $J$: **direct** (Coulomb) integral, the electrostatic energy of the charge clouds $-e\lvert\phi_a\rvert^2$ and $-e\lvert\phi_b\rvert^2$ (J). Here $a=1s$, $b=2s$.
- $K$: **exchange** integral (J).
- $r_{12} = \lvert\mathbf r_1-\mathbf r_2\rvert$ (m).

$J$ is classical electrostatics. $K$ has no classical meaning but has a definite sign. It is the electrostatic self-energy of the complex "overlap density" $\rho_{ab}(\mathbf r) = \phi_a^*(\mathbf r)\phi_b(\mathbf r)$, and in Fourier space $K = (e^2/\varepsilon_0)\int\lvert\tilde\rho_{ab}(\mathbf q)\rvert^2q^{-2}\,d^3q/(2\pi)^3\ge0$, where $\tilde\rho_{ab}(\mathbf q)=\int\rho_{ab}\,e^{-i\mathbf q\cdot\mathbf r}d^3r$. Hence $E_-<E_+$: **the triplet lies below the singlet of the same configuration.** This is Hund's first rule in its simplest instance.

With hydrogenic $Z=2$ orbitals the integrals are elementary: $J = \tfrac{17}{81}ZE_h = 11.42$ eV and $K = \tfrac{16}{729}ZE_h = 1.19$ eV (script 02 confirms both by quadrature). The predicted splitting is $2K = 2.39$ eV. The measured levels are $2\,{}^3S_1$ at 19.820 eV and $2\,{}^1S_0$ at 20.616 eV above the ground state, a splitting of 0.796 eV. The sign and order of magnitude are right; the factor of three is the price of first-order theory with an unscreened $2s$ orbital. Worked Example 1 and script 02 repair it.

The usual gloss on $E_-<E_+$ is that antisymmetric electrons avoid each other and so repel less. At first order that is what (2.2) says. In accurate wavefunctions it is false: script 02 finds $\langle V_{ee}\rangle = 0.269\,E_h$ in the triplet against $0.250\,E_h$ in the singlet. The triplet wins on the electron–nucleus attraction ($-4.618$ against $-4.538\,E_h$). Because the electrons cannot coincide, the outer one is less well screened from the nucleus and the whole atom contracts.

Electric-dipole radiation does not act on spin, so transitions between singlet and triplet states are forbidden to the extent that spin–orbit coupling is negligible, which in helium it nearly is. The spectrum therefore consists of two almost unconnected systems of lines, once thought to belong to two species, **parahelium** ($S=0$) and **orthohelium** ($S=1$). The lowest ortho state $2\,{}^3S_1$ can decay only by a relativistic magnetic-dipole process and lives for about $7.9\times10^3$ s, more than two hours. Metastable helium atoms carrying this 19.8 eV are the workhorse of the atom-optics experiments of Section 8.

### 2.3 Exchange as an effective spin interaction

Using $\hat{\mathbf S}_1\cdot\hat{\mathbf S}_2 = \tfrac12[\hat{\mathbf S}^2-\tfrac32\hbar^2]$, which is $-\tfrac34\hbar^2$ in the singlet and $+\tfrac14\hbar^2$ in the triplet, the two levels (2.2) are reproduced by

$$
\hat H_{\rm eff} = E_{1s}+E_{2s}+J-\tfrac12K\Big(1+\frac{4}{\hbar^2}\,\hat{\mathbf S}_1\cdot\hat{\mathbf S}_2\Big).
\tag{2.4}
$$

**Symbols**

- $\hat{\mathbf S}_1,\hat{\mathbf S}_2$: spin operators of the two electrons (J s); $\hat{\mathbf S}=\hat{\mathbf S}_1+\hat{\mathbf S}_2$.

This looks like a coupling between spins, and is the prototype of the Heisenberg Hamiltonian of magnetism. But its strength is an electrostatic energy, of order an electronvolt. The true magnetic interaction between two electron moments is far weaker: two iron moments of $2.2\,\mu_B$ at the nearest-neighbour distance 2.48 Å have a dipolar energy of about 0.02 meV, or 0.2 K. Iron stays ferromagnetic to 1043 K ($k_BT = 0.09$ eV). **Magnetic order is a consequence of Coulomb repulsion and antisymmetry, not of magnetic forces.** The geomagnetic record in rocks exists because of exchange.

The sign in (2.4) is ferromagnetic because $\phi_a$ and $\phi_b$ are orthogonal orbitals of one atom. For orbitals on neighbouring atoms, which overlap, a second mechanism of opposite sign appears and usually wins. It is derived in Section 7 and is responsible both for the covalent bond and for antiferromagnetism.

## 3. Fock space and second quantisation

### 3.1 Occupation numbers

A symmetrised or antisymmetrised product is fixed completely by saying how many particles sit in each orbital. Which particle sits where is exactly the information that does not exist. So choose an ordered orthonormal single-particle basis $\{\lvert\alpha\rangle\}$ and label states by occupation numbers, $\lvert n_1,n_2,\dots\rangle$, with $n_\alpha\in\{0,1\}$ for fermions and $n_\alpha\in\{0,1,2,\dots\}$ for bosons. Allowing every total number $N=\sum_\alpha n_\alpha$ at once gives **Fock space**,

$$
\mathcal F_\pm = \bigoplus_{N=0}^{\infty}\hat S_\pm\,\mathcal H_1^{\otimes N},
\qquad
\langle n_1',n_2',\dots\vert n_1,n_2,\dots\rangle = \prod_\alpha\delta_{n_\alpha'n_\alpha}.
\tag{3.1}
$$

**Symbols**

- $\mathcal H_1$: single-particle Hilbert space, spanned by the orbitals $\lvert\alpha\rangle$.
- $\mathcal F_+$, $\mathcal F_-$: bosonic and fermionic Fock spaces.
- $n_\alpha$: occupation number of orbital $\alpha$ (dimensionless).

The $N=0$ sector is one-dimensional. Its single state is the **vacuum** $\lvert0\rangle$, a normalised state with no particles, not the zero vector.

### 3.2 Bosons

Define operators that change the occupation of one orbital by one, with the oscillator normalisation of [Module 04](../04-harmonic-oscillator/README.md):

$$
\hat a_\alpha^\dagger\lvert\dots n_\alpha\dots\rangle = \sqrt{n_\alpha+1}\,\lvert\dots n_\alpha+1\dots\rangle,
\qquad
\hat a_\alpha\lvert\dots n_\alpha\dots\rangle = \sqrt{n_\alpha}\,\lvert\dots n_\alpha-1\dots\rangle .
\tag{3.2}
$$

**Symbols**

- $\hat a_\alpha^\dagger$, $\hat a_\alpha$: creation and annihilation operators for orbital $\alpha$ (dimensionless).

They satisfy

$$
[\hat a_\alpha,\hat a_\beta^\dagger] = \delta_{\alpha\beta},
\qquad
[\hat a_\alpha,\hat a_\beta] = [\hat a_\alpha^\dagger,\hat a_\beta^\dagger] = 0 ,
\tag{3.3}
$$

and every basis state is built from the vacuum,

$$
\lvert n_1,n_2,\dots\rangle = \prod_\alpha\frac{(\hat a_\alpha^\dagger)^{n_\alpha}}{\sqrt{n_\alpha!}}\,\lvert0\rangle,
\qquad
\hat n_\alpha = \hat a_\alpha^\dagger\hat a_\alpha,\quad \hat N = \sum_\alpha\hat n_\alpha .
\tag{3.4}
$$

**Symbols**

- $\hat n_\alpha$, $\hat N$: number operator of orbital $\alpha$ and total number operator (dimensionless).

The algebra is that of Module 04, with a change of meaning. There, $n$ was the excitation level of one oscillator. Here it is the number of particles in one orbital. For phonons and photons the two statements are the same statement: a mode excited to level $n$ *is* $n$ quanta in that mode. Exchange symmetry is automatic, since $\hat a_\alpha^\dagger\hat a_\beta^\dagger = \hat a_\beta^\dagger\hat a_\alpha^\dagger$: the order in which particles are created leaves no trace.

### 3.3 Fermions

For fermions the order of creation must matter by a sign. Replace commutators by anticommutators:

$$
\{\hat c_\alpha,\hat c_\beta^\dagger\} = \delta_{\alpha\beta},
\qquad
\{\hat c_\alpha,\hat c_\beta\} = \{\hat c_\alpha^\dagger,\hat c_\beta^\dagger\} = 0 .
\tag{3.5}
$$

**Symbols**

- $\hat c_\alpha^\dagger$, $\hat c_\alpha$: fermion creation and annihilation operators (dimensionless). Where a formula holds for both statistics this module writes $\hat a$.

Setting $\beta=\alpha$ in the second relation gives $(\hat c_\alpha^\dagger)^2=0$: the exclusion principle is now an operator identity. The number operator $\hat n_\alpha = \hat c_\alpha^\dagger\hat c_\alpha$ obeys $\hat n_\alpha^2=\hat n_\alpha$, so its eigenvalues are 0 and 1. With basis states defined by a fixed order of creation, $\lvert n_1,n_2,\dots\rangle = (\hat c_1^\dagger)^{n_1}(\hat c_2^\dagger)^{n_2}\cdots\lvert0\rangle$, moving an operator to its place through those ahead of it produces a sign:

$$
\hat c_\alpha^\dagger\lvert\dots n_\alpha\dots\rangle = (-1)^{\nu_\alpha}(1-n_\alpha)\,\lvert\dots n_\alpha+1\dots\rangle,
\qquad
\hat c_\alpha\lvert\dots n_\alpha\dots\rangle = (-1)^{\nu_\alpha}n_\alpha\,\lvert\dots n_\alpha-1\dots\rangle,
\qquad
\nu_\alpha = \sum_{\beta<\alpha}n_\beta .
\tag{3.6}
$$

**Symbols**

- $\nu_\alpha$: number of occupied orbitals preceding $\alpha$ in the chosen order (dimensionless).

The state $\hat c_{a_1}^\dagger\cdots\hat c_{a_N}^\dagger\lvert0\rangle$ is the Slater determinant (1.6): interchanging two creation operators changes its sign, as interchanging two rows does. Script 01 checks the amplitudes against determinants, and the bosonic analogue against permanents (1.7).

### 3.4 Change of basis and field operators

Let $\{\lvert\tilde\beta\rangle\}$ be another orthonormal basis, $\lvert\tilde\beta\rangle = \sum_\alpha\lvert\alpha\rangle\langle\alpha\vert\tilde\beta\rangle$. Creating a particle in $\lvert\tilde\beta\rangle$ is creating it in that superposition:

$$
\hat a_{\tilde\beta}^\dagger = \sum_\alpha\langle\alpha\vert\tilde\beta\rangle\,\hat a_\alpha^\dagger,
\qquad
\hat a_{\tilde\beta} = \sum_\alpha\langle\tilde\beta\vert\alpha\rangle\,\hat a_\alpha .
\tag{3.7}
$$

**Symbols**

- $\hat a_{\tilde\beta}^\dagger$: creates a particle in the new orbital $\lvert\tilde\beta\rangle$; $\langle\alpha\vert\tilde\beta\rangle$: the unitary matrix relating the two bases (dimensionless).

Because the transformation is unitary, the new operators satisfy (3.3) or (3.5) again. The (anti)commutation relations are basis-independent, which is why they can serve as the definition of the statistics. Taking the new basis to be position and spin eigenstates $\lvert\mathbf x,\sigma\rangle$ gives the **field operators**

$$
\hat\psi_\sigma(\mathbf x) = \sum_\alpha\phi_\alpha(\mathbf x,\sigma)\,\hat a_\alpha,
\qquad
\hat\psi_\sigma(\mathbf x)\hat\psi_{\sigma'}^\dagger(\mathbf x')\mp\hat\psi_{\sigma'}^\dagger(\mathbf x')\hat\psi_\sigma(\mathbf x) = \delta_{\sigma\sigma'}\,\delta^3(\mathbf x-\mathbf x') ,
\tag{3.8}
$$

with the upper sign for bosons and the lower for fermions.

**Symbols**

- $\phi_\alpha(\mathbf x,\sigma) = \langle\mathbf x,\sigma\vert\alpha\rangle$: wavefunction of orbital $\alpha$ ($\text{m}^{-3/2}$).
- $\hat\psi_\sigma^\dagger(\mathbf x)$: creates a particle of spin projection $\sigma$ at the point $\mathbf x$ ($\text{m}^{-3/2}$).

The link to wavefunctions is $\Psi(\xi_1,\dots,\xi_N) = (N!)^{-1/2}\langle0\vert\hat\psi(\xi_N)\cdots\hat\psi(\xi_1)\vert\Psi\rangle$, with $\hat\psi(\xi)\equiv\hat\psi_\sigma(\mathbf x)$. Its (anti)symmetry follows from (3.8) and no longer needs to be imposed. The order of the field operators matters only for fermions and only by an overall sign: with the order written here, $\lvert\Psi\rangle = \hat c_{a_1}^\dagger\cdots\hat c_{a_N}^\dagger\lvert0\rangle$ gives exactly the determinant (1.6), while the opposite order gives it multiplied by $(-1)^{N(N-1)/2}$. For $N=2$: $\hat\psi(\xi_1)\hat c_a^\dagger\hat c_b^\dagger\lvert0\rangle = \phi_a(\xi_1)\hat c_b^\dagger\lvert0\rangle-\phi_b(\xi_1)\hat c_a^\dagger\lvert0\rangle$, and applying $\hat\psi(\xi_2)$ gives $\phi_a(\xi_1)\phi_b(\xi_2)-\phi_b(\xi_1)\phi_a(\xi_2)$.

### 3.5 Operators

**One-body operators.** Let $\hat O_1 = \sum_{i=1}^N\hat o(i)$ be a sum of the same single-particle operator over all particles: kinetic energy, external potential, density, total momentum. In the basis that diagonalises $\hat o$, with $\hat o\lvert\alpha\rangle = o_\alpha\lvert\alpha\rangle$, each particle in orbital $\alpha$ contributes $o_\alpha$, so $\hat O_1 = \sum_\alpha o_\alpha\hat n_\alpha = \sum_\alpha o_\alpha\hat a_\alpha^\dagger\hat a_\alpha$. Transforming to an arbitrary basis with (3.7):

$$
\hat O_1 = \sum_{\alpha\beta}\langle\alpha\vert\hat o\vert\beta\rangle\,\hat a_\alpha^\dagger\hat a_\beta .
\tag{3.9}
$$

**Symbols**

- $\langle\alpha\vert\hat o\vert\beta\rangle$: ordinary single-particle matrix element of $\hat o$ (units of $\hat o$).

Read from right to left: remove a particle from $\beta$, put it in $\alpha$, with amplitude $o_{\alpha\beta}$. The formula is the same for bosons and fermions and for every $N$. In the position basis,

$$
\hat n(\mathbf x) = \sum_\sigma\hat\psi_\sigma^\dagger(\mathbf x)\hat\psi_\sigma(\mathbf x),
\qquad
\hat H_1 = \sum_\sigma\int d^3x\ \hat\psi_\sigma^\dagger(\mathbf x)\Big[-\frac{\hbar^2}{2m}\nabla^2+V(\mathbf x)\Big]\hat\psi_\sigma(\mathbf x).
\tag{3.10}
$$

**Symbols**

- $\hat n(\mathbf x)$: particle-density operator ($\text{m}^{-3}$).
- $\hat H_1$: kinetic plus external-potential energy of all the particles (J); $V(\mathbf x)$ the external potential energy (J).

$\hat H_1$ looks like the expectation value of the single-particle Hamiltonian in a "wavefunction" $\hat\psi$. That resemblance is the origin of the name *second quantisation*: it looks as if the wavefunction had been quantised again. The name misleads. There is one quantisation, and $\hat\psi$ is an operator that removes a particle, not a wavefunction.

**Two-body operators.** Let $\hat V = \tfrac12\sum_{i\ne j}\hat v(i,j)$. Work first in a basis in which $\hat v$ is diagonal, $\hat v\lvert\alpha\beta\rangle = v_{\alpha\beta}\lvert\alpha\beta\rangle$ (for a potential $v(\mathbf x-\mathbf x')$ that is the position basis). Then $\hat V$ counts pairs: there are $n_\alpha n_\beta$ ordered pairs with one particle in $\alpha$ and another in $\beta\neq\alpha$, and $n_\alpha(n_\alpha-1)$ within one orbital, so $\hat V = \tfrac12\sum_{\alpha\beta}v_{\alpha\beta}(\hat n_\alpha\hat n_\beta-\delta_{\alpha\beta}\hat n_\alpha)$. Either (3.3) or (3.5) gives $\hat n_\alpha\hat n_\beta-\delta_{\alpha\beta}\hat n_\alpha = \hat a_\alpha^\dagger\hat a_\beta^\dagger\hat a_\beta\hat a_\alpha$. Transforming to a general basis:

$$
\hat V = \frac12\sum_{\alpha\beta\gamma\delta}\langle\alpha\beta\vert\hat v\vert\gamma\delta\rangle\,\hat a_\alpha^\dagger\hat a_\beta^\dagger\hat a_\delta\hat a_\gamma,
\qquad
\langle\alpha\beta\vert\hat v\vert\gamma\delta\rangle = \int\!\!\int\phi_\alpha^*(\xi_1)\phi_\beta^*(\xi_2)\,v(\xi_1,\xi_2)\,\phi_\gamma(\xi_1)\phi_\delta(\xi_2)\,d\xi_1\,d\xi_2 .
\tag{3.11}
$$

**Symbols**

- $\langle\alpha\beta\vert\hat v\vert\gamma\delta\rangle$: two-particle matrix element between unsymmetrised product states; particle 1 goes $\gamma\to\alpha$, particle 2 goes $\delta\to\beta$ (J).
- $\int d\xi$: integral over position and sum over spin projection.

Note the order $\hat a_\delta\hat a_\gamma$, the reverse of the order in the ket. For bosons it is immaterial; for fermions it fixes the sign. In the position basis,

$$
\hat V = \frac12\sum_{\sigma\sigma'}\int\!\!\int d^3x\,d^3x'\ \hat\psi_\sigma^\dagger(\mathbf x)\hat\psi_{\sigma'}^\dagger(\mathbf x')\,v(\mathbf x-\mathbf x')\,\hat\psi_{\sigma'}(\mathbf x')\hat\psi_\sigma(\mathbf x).
\tag{3.12}
$$

**Symbols**

- $v(\mathbf x-\mathbf x')$: spin-independent pair potential energy of two particles at $\mathbf x$ and $\mathbf x'$ (J); for electrons $e^2/4\pi\varepsilon_0\lvert\mathbf x-\mathbf x'\rvert$.

The many-body Hamiltonian $\hat H = \hat H_1+\hat V$ is a single operator on Fock space that describes every particle number at once and commutes with $\hat N$. Its Heisenberg equation of motion is

$$
i\hbar\,\partial_t\hat\psi_\sigma(\mathbf x,t) = \Big[-\frac{\hbar^2}{2m}\nabla^2+V(\mathbf x)\Big]\hat\psi_\sigma(\mathbf x,t)+\sum_{\sigma'}\int d^3x'\ \hat\psi_{\sigma'}^\dagger(\mathbf x',t)\,v(\mathbf x-\mathbf x')\,\hat\psi_{\sigma'}(\mathbf x',t)\,\hat\psi_\sigma(\mathbf x,t),
\tag{3.13}
$$

**Symbols**

- $\hat\psi_\sigma(\mathbf x,t) = e^{i\hat Ht/\hbar}\hat\psi_\sigma(\mathbf x)e^{-i\hat Ht/\hbar}$: field operator in the Heisenberg picture ($\text{m}^{-3/2}$); $t$: time (s). The equation is $i\hbar\,\partial_t\hat\psi = [\hat\psi,\hat H]$ evaluated with (3.8), and has the same form for bosons and fermions.

This is a Schrödinger equation for an operator field with a cubic non-linearity. For bosons with one orbital macroscopically occupied, $\hat\psi$ may be replaced by a classical field, just as $\hat a\to\alpha$ in a coherent state, and (3.13) becomes the Gross–Pitaevskii equation ([Module 25](../25-many-body/README.md)). That is the precise sense in which a Bose condensate is a classical matter wave. Fermion fields have no such limit.

### 3.6 The Jordan–Wigner transformation

The Fock space of $M$ fermion modes has dimension $2^M$, the same as $M$ qubits or spins $\tfrac12$. The naive identification of $\hat c_j$ with the lowering operator of spin $j$ fails: spin operators on different sites commute, fermion operators anticommute. Jordan and Wigner (1928) repaired it by attaching the sign of (3.6) as an operator. With the conventions of the [notation page](../notation.md) ($\lvert0\rangle$ is the empty mode and $Z\lvert0\rangle=+\lvert0\rangle$, so $\hat n_j = \tfrac12(1-Z_j)$ and $(-1)^{\hat n_j}=Z_j$),

$$
\hat c_j = \Big(\prod_{k<j}Z_k\Big)\,\sigma_j^-,
\qquad
\sigma_j^- = \tfrac12(X_j+iY_j) = \lvert0\rangle\langle1\rvert_j .
\tag{3.14}
$$

**Symbols**

- $X_j,Y_j,Z_j$: Pauli matrices acting on qubit $j$ (dimensionless).
- $\sigma_j^- = \lvert0\rangle\langle1\rvert_j$, $\sigma_j^+ = (\sigma_j^-)^\dagger = \lvert1\rangle\langle0\rvert_j$: operators that empty and fill mode $j$ (dimensionless). In spin language, with $\lvert0\rangle$ the eigenstate $Z=+1$, $\sigma^-$ as defined here *raises* $Z$; the name follows the occupation number, not the spin projection.
- $\prod_{k<j}Z_k$: the Jordan–Wigner string, equal to $(-1)^{\nu_j}$.

On one site $\{\sigma^-,\sigma^+\}=\mathbb 1$. For $j<k$ the string of $\hat c_k$ contains $Z_j$, which anticommutes with $\sigma_j^\pm$, so $\hat c_j$ and $\hat c_k^{(\dagger)}$ anticommute. Hence (3.5) holds exactly. The strings cancel in nearest-neighbour bilinears:

$$
\hat c_j^\dagger\hat c_{j+1}+\hat c_{j+1}^\dagger\hat c_j = \tfrac12\big(X_jX_{j+1}+Y_jY_{j+1}\big),
\tag{3.15}
$$

so a chain of fermions hopping between neighbours is a spin chain with XY coupling, and conversely the XY and transverse-field Ising chains are free-fermion problems in disguise (Lieb, Schultz and Mattis 1961; Problem 5). A hop between sites $j$ and $j+2$ retains one $Z_{j+1}$, and in two dimensions any ordering of the sites leaves strings whose length grows with the system. The transformation is the standard way to put electrons on a quantum computer ([Module 16](../16-quantum-computation/README.md)); the length of the strings is part of the cost.

## 4. Hartree–Fock theory

### 4.1 The energy of a determinant

Take $N$ fermions with $\hat H = \sum_i\hat h(i)+\tfrac12\sum_{i\ne j}\hat v(i,j)$, where $\hat h$ is the one-body part (kinetic energy plus external potential) and $\hat v$ the pair interaction. Hartree–Fock theory is the variational method ([Module 07](../07-approximation-methods/README.md)) with the simplest allowed trial function, a single Slater determinant $\lvert\Phi\rangle = \prod_{a\,\in\,\mathrm{occ}}\hat c_a^\dagger\lvert0\rangle$.

Work in an orthonormal basis containing the occupied orbitals. Then $\langle\Phi\vert\hat c_\alpha^\dagger\hat c_\beta\vert\Phi\rangle = \delta_{\alpha\beta}n_\alpha$. For the two-body term, $\hat c_\delta\hat c_\gamma$ removes two different occupied orbitals and $\hat c_\alpha^\dagger\hat c_\beta^\dagger$ must put the same two back. That can happen in two ways, $(\alpha,\beta)=(\gamma,\delta)$ or $(\alpha,\beta)=(\delta,\gamma)$, and by (3.5) they differ in sign: $\langle\hat c_\alpha^\dagger\hat c_\beta^\dagger\hat c_\delta\hat c_\gamma\rangle = n_\alpha n_\beta(\delta_{\alpha\gamma}\delta_{\beta\delta}-\delta_{\alpha\delta}\delta_{\beta\gamma})$. With (3.9) and (3.11),

$$
E[\Phi] = \sum_a\langle a\vert\hat h\vert a\rangle+\frac12\sum_{a,b}\Big(\langle ab\vert\hat v\vert ab\rangle-\langle ab\vert\hat v\vert ba\rangle\Big).
\tag{4.1}
$$

**Symbols**

- $a,b$: occupied spin-orbitals.
- $\langle ab\vert\hat v\vert ab\rangle$: direct integral, $J_{ab}$ of (2.3) (J).
- $\langle ab\vert\hat v\vert ba\rangle$: exchange integral, $K_{ab}$ of (2.3) (J). For a spin-independent interaction it vanishes unless $a$ and $b$ have the same spin.

The $a=b$ terms cancel, so an electron does not repel itself. For bosons in orthogonal orbitals the exchange term enters with a plus sign.

### 4.2 The Hartree–Fock equations

Minimising (4.1) over the orbitals, with Lagrange multipliers for orthonormality and using the unitary freedom among occupied orbitals to diagonalise the multiplier matrix, gives

$$
\hat f\,\phi_a = \varepsilon_a\,\phi_a,
\qquad
(\hat f\phi)(\mathbf x) = \Big[-\frac{\hbar^2}{2m}\nabla^2+V_{\rm ext}(\mathbf x)+v_H(\mathbf x)\Big]\phi(\mathbf x)-\int v_x(\mathbf x,\mathbf x')\,\phi(\mathbf x')\,d^3x' ,
\tag{4.2}
$$

$$
v_H(\mathbf x) = \int v(\mathbf x-\mathbf x')\,n(\mathbf x')\,d^3x',
\qquad
n(\mathbf x) = \sum_b\lvert\phi_b(\mathbf x)\rvert^2,
\qquad
v_x(\mathbf x,\mathbf x') = \sum_{b\,\parallel}\phi_b(\mathbf x)\,v(\mathbf x-\mathbf x')\,\phi_b^*(\mathbf x') .
\tag{4.3}
$$

**Symbols**

- $\hat f$: Fock operator (J); $\varepsilon_a$: orbital energy (J).
- $V_{\rm ext}$: external potential energy, for an atom $-Ze^2/4\pi\varepsilon_0r$ (J).
- $v_H(\mathbf x)$: Hartree potential energy, the electrostatic potential of the total electron density (J).
- $n(\mathbf x)$: electron number density ($\text{m}^{-3}$).
- $v_x(\mathbf x,\mathbf x')$: kernel of the exchange operator ($\text{J m}^{-3}$); the sum $b\parallel$ runs over occupied orbitals with the same spin as $\phi$.

Three features set the pattern for everything later. The operator depends on its own eigenfunctions, so (4.2) is a non-linear eigenproblem, solved by iterating to a **self-consistent field**. The exchange term is a non-local integral operator, expensive in extended systems. And the $b=a$ parts of $v_H$ and $v_x$ cancel, so each electron moves in the field of the other $N-1$; far from a neutral atom it sees $-e^2/4\pi\varepsilon_0r$.

Comparing (4.1) with the sum of eigenvalues of (4.2), which counts each pair interaction twice, the Hartree–Fock energy $E_{\rm HF}$ is

$$
E_{\rm HF} = \sum_a\varepsilon_a-\frac12\sum_{a,b}\Big(\langle ab\vert\hat v\vert ab\rangle-\langle ab\vert\hat v\vert ba\rangle\Big).
\tag{4.4}
$$

The orbital energies do have a direct meaning. Remove the electron in orbital $a$ and keep the other orbitals frozen: by (4.1) the energy changes by $-\langle a\vert\hat h\vert a\rangle-\sum_b(\langle ab\vert\hat v\vert ab\rangle-\langle ab\vert\hat v\vert ba\rangle)$, which is $-\varepsilon_a$. This is **Koopmans' theorem**:

$$
\varepsilon_a = E_{\rm HF}(N)-E^{\rm frozen}(N-1;\ a\text{ removed}),
\tag{4.5}
$$

so $-\varepsilon$ of the highest occupied orbital estimates the first ionisation energy.

**Symbols**

- $E_{\rm HF}(N)$: Hartree–Fock energy of the $N$-electron system (J).
- $E^{\rm frozen}(N-1)$: energy (4.1) of the determinant with orbital $a$ deleted and the others unchanged (J).

For a closed shell, $N/2$ spatial orbitals each doubly occupied, the spin sums give

$$
\hat f = \hat h+\sum_{b=1}^{N/2}\big(2\hat J_b-\hat K_b\big).
\tag{4.6}
$$

**Symbols**

- $\hat J_b$: multiplication by the potential of the density $\lvert\phi_b\rvert^2$ (J).
- $\hat K_b$: the exchange operator built from $\phi_b$ as in (4.3) (J).

Expanding the orbitals in a finite, generally non-orthogonal basis, $\phi_a = \sum_\mu C_{\mu a}\chi_\mu$, turns (4.2) into the **Roothaan equations**

$$
\mathbf F(\mathbf C)\,\mathbf C = \mathbf S\,\mathbf C\,\boldsymbol\varepsilon,
\qquad
F_{\mu\nu} = \langle\chi_\mu\vert\hat f\vert\chi_\nu\rangle,
\quad
S_{\mu\nu} = \langle\chi_\mu\vert\chi_\nu\rangle,
\tag{4.7}
$$

**Symbols**

- $\chi_\mu(\mathbf x)$: basis functions, in practice Gaussians for molecules and plane waves for crystals ($\text{m}^{-3/2}$).
- $\mathbf C$: matrix of expansion coefficients; $\mathbf S$: overlap matrix; $\boldsymbol\varepsilon$: diagonal matrix of orbital energies (J).

a generalised eigenproblem of the Rayleigh–Ritz type whose matrix must be rebuilt from its own eigenvectors until nothing changes. Script 02 solves (4.7) for helium, where on the one occupied orbital $2\hat J-\hat K = \hat J$.

### 4.3 What Hartree–Fock gets right, and correlation

For helium the converged Hartree–Fock energy is $-2.86168\,E_h$ against the exact non-relativistic $-2.90372\,E_h$: 98.6% of the total. The Koopmans ionisation energy is 24.98 eV against the measured 24.59 eV. The remainder defines the **correlation energy**,

$$
E_{\rm corr} = E_{\rm exact}-E_{\rm HF}\le0 ,
\tag{4.8}
$$

**Symbols**

- $E_{\rm exact}$: exact ground-state energy of the same Hamiltonian (J).
- $E_{\rm corr}$: correlation energy (J); $-0.0420\,E_h = -1.14$ eV for helium.

which is roughly 1 eV per electron pair in any atom or molecule. That is small against total energies and large against the energies that decide chemistry and phase stability, which are tenths of an electronvolt or less. Hartree–Fock binds $\mathrm H_2$ by 3.64 eV where the true well depth is 4.75 eV, and it fails to bind $\mathrm F_2$ at all.

The terminology is fixed by this construction. *Exchange* means the consequences of antisymmetry at the single-determinant level. *Correlation* means everything a single determinant cannot represent. The words are slightly unfortunate, since a determinant already correlates electrons of parallel spin (the exchange hole of Section 8.2); what it omits entirely is the mutual avoidance of electrons of opposite spin.

Hartree–Fock is the starting point of a systematic hierarchy. Expanding the wavefunction in all determinants that can be built from a given orbital basis and diagonalising (full configuration interaction) is exact within that basis; script 02 does this for helium. Its cost grows combinatorially, and truncated schemes such as coupled-cluster theory trade accuracy for polynomial cost. In solids the favoured route is different, and is the subject of Section 6.

## 5. Ideal quantum gases

### 5.1 Occupation statistics

For non-interacting particles in the grand canonical ensemble each orbital is an independent system that exchanges particles with a reservoir. Its partition sum is $\sum_ne^{-n(\varepsilon_\alpha-\mu)/k_BT}$, over $n=0,1$ for fermions and $n=0,1,2,\dots$ for bosons. The mean occupation follows at once:

$$
\langle\hat n_\alpha\rangle = \frac1{e^{(\varepsilon_\alpha-\mu)/k_BT}\pm1} ,
\tag{5.1}
$$

with $+$ for fermions (Fermi–Dirac) and $-$ for bosons (Bose–Einstein).

**Symbols**

- $\varepsilon_\alpha$: energy of orbital $\alpha$ (J).
- $\mu$: chemical potential, fixed by the total number of particles (J). For bosons $\mu$ must lie below the lowest $\varepsilon_\alpha$.

When every $\langle\hat n_\alpha\rangle\ll1$, which is the condition $n\lambda_T^3\ll1$ of (1.10), both reduce to the Boltzmann distribution.

### 5.2 The free Fermi gas

Put $N$ electrons in a box of volume $V$ with periodic boundary conditions. The plane-wave orbitals have density $V/(2\pi)^3$ in $\mathbf k$-space, each holding two spin states. At $T=0$ the ground state fills every orbital up to a wavenumber $k_F$:

$$
N = 2\,\frac{V}{(2\pi)^3}\,\frac{4\pi}{3}k_F^3 ,
\tag{5.2}
$$

$$
k_F = (3\pi^2n)^{1/3},
\tag{5.3}
$$

$$
E_F = \frac{\hbar^2k_F^2}{2m} = \frac{\hbar^2}{2m}(3\pi^2n)^{2/3},
\qquad
T_F = \frac{E_F}{k_B},
\qquad
v_F = \frac{\hbar k_F}{m}.
\tag{5.4}
$$

**Symbols**

- $V$: volume of the box ($\text{m}^3$). In Section 5 the symbol $V$ is a volume, not the potential energy $V(\mathbf x)$ of (3.10).
- $n = N/V$: electron number density ($\text{m}^{-3}$).
- $k_F$: Fermi wavenumber (rad/m); $E_F$: Fermi energy (J); $T_F$: Fermi temperature (K); $v_F$: Fermi velocity (m/s).

Summing $\hbar^2k^2/2m$ over the filled sphere gives the total energy, and differentiating (5.2) with respect to energy gives the density of states:

$$
E = \int_0^{k_F}\frac{\hbar^2k^2}{2m}\,\frac{2V\,4\pi k^2\,dk}{(2\pi)^3} = \frac35\,NE_F\ \propto V^{-2/3},
\qquad
g(\varepsilon) = \frac{3N}{2E_F}\sqrt{\frac{\varepsilon}{E_F}} .
\tag{5.5}
$$

**Symbols**

- $E$: total kinetic energy of the gas at $T=0$ (J).
- $g(\varepsilon)$: number of orbitals per unit energy, both spins ($\text{J}^{-1}$).

A gas of non-interacting particles at absolute zero therefore exerts a pressure,

$$
P = -\Big(\frac{\partial E}{\partial V}\Big)_N = \frac25\,nE_F = \frac{\hbar^2}{5m}(3\pi^2)^{2/3}\,n^{5/3},
\qquad
B = -V\frac{\partial P}{\partial V} = \frac53P = \frac23\,nE_F .
\tag{5.6}
$$

**Symbols**

- $P$: degeneracy pressure (Pa).
- $B$: bulk modulus of the gas (Pa).

This pressure owes nothing to temperature or to repulsion. Compressing the gas shortens every wavelength and the exclusion principle forbids the electrons from all taking the longest one. For the densities of metals it is tens of gigapascals (Worked Example 2); it is the largest single term in the stiffness of simple metals and, at higher density, holds up white dwarfs.

At $T>0$ only electrons within about $k_BT$ of $E_F$ can find an empty orbital to move into, a fraction of order $T/T_F$. Quantitatively, for any smooth $H(\varepsilon)$ the **Sommerfeld expansion** is

$$
\int_0^\infty\frac{H(\varepsilon)\,d\varepsilon}{e^{(\varepsilon-\mu)/k_BT}+1} = \int_0^\mu H(\varepsilon)\,d\varepsilon+\frac{\pi^2}{6}(k_BT)^2H'(\mu)+O(T^4),
\tag{5.7}
$$

which follows by integrating by parts and expanding about $\varepsilon=\mu$, where the derivative of the Fermi function (5.1) is a peak of width $k_BT$. Applying it to the number and to the energy with the density of states (5.5),

$$
\mu = E_F\Big[1-\frac{\pi^2}{12}\Big(\frac{T}{T_F}\Big)^2\Big],
\qquad
C_V = \frac{\pi^2}{2}\,Nk_B\,\frac{T}{T_F} = \frac{\pi^2}{3}\,g(E_F)\,k_B^2\,T\equiv\gamma T .
\tag{5.8}
$$

**Symbols**

- $H(\varepsilon)$: any function smooth on the scale $k_BT$ near $\mu$.
- $C_V$: electronic heat capacity at constant volume (J/K); $\gamma$: Sommerfeld coefficient ($\text{J K}^{-2}$).

Classical equipartition predicts $\tfrac32Nk_B$ from the conduction electrons, which is not observed; this was the central failure of the Drude model. With $T_F\sim10^5$ K, (5.8) gives about 1% of that at room temperature (Sommerfeld 1928). The linear term is visible below a few kelvin, where the lattice $T^3$ term of [Module 04](../04-harmonic-oscillator/README.md) has died away.

### 5.3 Relativistic degeneracy and white dwarfs

Compress the gas far enough and the Fermi momentum reaches $m_ec$. Define $x = p_F/m_ec = \hbar k_F/m_ec$. With the reduced Compton wavelength $\lambda_C = \hbar/m_ec = 386$ fm, $n_e = x^3/(3\pi^2\lambda_C^3)$, and $x=1$ at $n_e = 5.9\times10^{35}\ \text{m}^{-3}$. The pressure is the momentum flux, $P = \tfrac13\int pv\,dn$ with $v = pc^2/\sqrt{p^2c^2+m_e^2c^4}$:

$$
P(x) = \frac{m_ec^2}{8\pi^2\lambda_C^3}\Big[x\big(\tfrac23x^2-1\big)\sqrt{1+x^2}+\operatorname{arcsinh}x\Big]
\ \longrightarrow\
\begin{cases}
\dfrac{m_ec^2}{15\pi^2\lambda_C^3}\,x^5\ \propto n_e^{5/3}, & x\ll1,\\[2ex]
\dfrac{m_ec^2}{12\pi^2\lambda_C^3}\,x^4\ \propto n_e^{4/3}, & x\gg1.
\end{cases}
\tag{5.9}
$$

**Symbols**

- $x$: relativity parameter, Fermi momentum in units of $m_ec$ (dimensionless).
- $\lambda_C$: reduced Compton wavelength of the electron (m).
- $n_e$: electron number density ($\text{m}^{-3}$).

The first limit is (5.6). In the second the equation of state has softened from $\tfrac53$ to $\tfrac43$, and that is fatal.

In a white dwarf the electrons supply the pressure and the nuclei the mass, $\rho = \mu_em_un_e$. Hydrostatic equilibrium in Newtonian gravity is

$$
\frac{dP}{dr} = -\frac{G\,m(r)\,\rho(r)}{r^2},
\qquad
\frac{dm}{dr} = 4\pi r^2\rho(r).
\tag{5.10}
$$

**Symbols**

- $r$: distance from the centre of the star (m).
- $\rho$: mass density ($\text{kg m}^{-3}$); $m(r)$: mass inside radius $r$ (kg); $G$: gravitational constant ($\text{m}^3\,\text{kg}^{-1}\,\text{s}^{-2}$).
- $\mu_e$: nucleons per electron (dimensionless), 2 for ${}^4$He, ${}^{12}$C, ${}^{16}$O; $m_u$: atomic mass constant (kg).

These are the equations you integrate to build a hydrostatic Earth model; only the equation of state differs. At $T=0$ the Gibbs–Duhem relation is $dP = n_e\,d\tilde\mu$, with $\tilde\mu = m_ec^2\sqrt{1+x^2}\equiv m_ec^2y$ the electron chemical potential including rest energy. Then (5.10) becomes $m_ec^2\,dy/dr = -Gm\mu_em_u/r^2$: the chemical potential of an electron plus the gravitational potential energy of the nucleons that accompany it is uniform through the star. In the units $r=\ell s$ and $m = 4\pi\rho_0\ell^3u$, with $\rho_0 = \mu_em_u/(3\pi^2\lambda_C^3)$ the density at $x=1$ and $\ell = [m_ec^2/(4\pi G\rho_0\mu_em_u)]^{1/2}$,

$$
\frac{dy}{ds} = -\frac{u}{s^2},
\qquad
\frac{du}{ds} = s^2\,(y^2-1)^{3/2},
\qquad
y(0) = y_c,\ \ u(0)=0 ,
\tag{5.11}
$$

**Symbols**

- $y = \sqrt{1+x^2}$: electron chemical potential in units of $m_ec^2$ (dimensionless); $y_c$ its central value.
- $s$, $u$: radius in units of $\ell$ and enclosed mass in units of $4\pi\rho_0\ell^3$ (dimensionless). For $\mu_e=2$: $\rho_0 = 1.95\times10^9\ \text{kg m}^{-3}$, $\ell = 3885$ km, $4\pi\rho_0\ell^3 = 0.722\,M_\odot$.

integrated outward until $y=1$, the surface. This is Chandrasekhar's equation. One parameter, $y_c$, labels the family of stars. For $y_c\to1$ it reduces to the Lane–Emden equation of index $\tfrac32$, giving $R\propto M^{-1/3}$: a more massive white dwarf is *smaller*. For $y_c\to\infty$, put $y=y_c\theta$ and $s=\xi/y_c$ to get the Lane–Emden equation of index 3, $\xi^{-2}(\xi^2\theta')' = -\theta^3$. The radius shrinks as $1/y_c$ but the mass $u\to-\xi_1^2\theta'(\xi_1)\equiv\omega_3$ is independent of $y_c$. The mass therefore saturates:

$$
M_{\rm Ch} = \frac{\sqrt{3\pi}}{2}\,\omega_3\,\Big(\frac{\hbar c}{G}\Big)^{3/2}\frac{1}{(\mu_em_u)^2} = \frac{5.83}{\mu_e^2}\,M_\odot ,
\qquad \omega_3 = 2.01824 .
\tag{5.12}
$$

**Symbols**

- $M_{\rm Ch}$: Chandrasekhar mass (kg); $1.456\,M_\odot$ for $\mu_e=2$.
- $\theta(\xi)$: Lane–Emden function; $\xi_1$ its first zero; $\omega_3$ the dimensionless mass of the $n=3$ polytrope.
- $M_\odot = 1.988\times10^{30}$ kg: solar mass.

The scaling is worth seeing without the differential equation. $N$ electrons confined to radius $R$ have $p_F\sim\hbar N^{1/3}/R$. If they are relativistic the kinetic energy is $\sim N\cdot\hbar cN^{1/3}/R$, and the gravitational energy is $\sim-G(N\mu_em_u)^2/R$. Both scale as $1/R$, so there is no radius at which they balance. Either the star expands until the electrons are non-relativistic (kinetic energy $\propto R^{-2}$, which always wins at small $R$), or, if $N^{2/3}>\hbar c/G\mu_e^2m_u^2$, gravity wins at every radius. The critical number $(\hbar c/Gm_u^2)^{3/2} = 2.3\times10^{57}$ nucleons is $1.9\,M_\odot$; the factors in (5.12) do the rest. Three fundamental constants and the nucleon mass fix the mass scale of stars.

Real white dwarfs fall short of (5.12) by a few per cent because of Coulomb corrections, electron capture by nuclei at high density, and a general-relativistic instability.

### 5.4 The ideal Bose gas and Bose–Einstein condensation

For bosons $\mu\le0$ (taking the lowest orbital at zero energy), so the fugacity $z = e^{\mu/k_BT}\le1$. The number of particles that the *excited* orbitals can hold is then bounded:

$$
N_{\rm ex} = V\int\frac{d^3k}{(2\pi)^3}\,\frac{1}{z^{-1}e^{\hbar^2k^2/2mk_BT}-1} = \frac{V}{\lambda_T^3}\,g_{3/2}(z)\ \le\ \frac{V}{\lambda_T^3}\,\zeta(\tfrac32),
\qquad
g_s(z) = \sum_{k=1}^\infty\frac{z^k}{k^s}.
\tag{5.13}
$$

**Symbols**

- $N_{\rm ex}$: number of particles in orbitals other than $\mathbf k=0$ (dimensionless).
- $z$: fugacity (dimensionless).
- $g_s(z)$: Bose function (polylogarithm); $g_s(1)=\zeta(s)$, with $\zeta(\tfrac32) = 2.612$.

When $n\lambda_T^3$ exceeds 2.612 the excited orbitals are full and the surplus has nowhere to go but the single orbital $\mathbf k=0$, which acquires a finite fraction of all the particles:

$$
k_BT_c = \frac{2\pi\hbar^2}{m}\Big(\frac{n}{\zeta(3/2)}\Big)^{2/3},
\tag{5.14}
$$

$$
\frac{N_0}{N} = 1-\Big(\frac{T}{T_c}\Big)^{3/2}\qquad(T<T_c).
\tag{5.15}
$$

**Symbols**

- $T_c$: condensation temperature (K).
- $N_0$: number of particles in the lowest orbital (dimensionless).

This is a phase transition in a gas with no interactions, driven by counting alone. The heat capacity rises as $T^{3/2}$ to $1.926\,Nk_B$ at $T_c$, has a cusp there, and falls to the classical $\tfrac32Nk_B$.

Whether (5.13) is bounded depends on dimension and on the density of states. The integrand behaves as $k^2dk/k^2$ at small $k$ in three dimensions and converges; in a uniform two- or one-dimensional gas it diverges, and there is no condensation at any $T>0$. In a three-dimensional harmonic trap the density of states is $\varepsilon^2/2(\hbar\bar\omega)^3$ and the same argument gives $k_BT_c = \hbar\bar\omega\,(N/\zeta(3))^{1/3}$ and $N_0/N = 1-(T/T_c)^3$, with $\bar\omega$ the geometric mean of the three trap frequencies (Worked Example 4).

Condensation is not superfluidity. An ideal condensate has a free-particle spectrum and a critical velocity of zero; superfluid flow requires repulsive interactions ([Module 25](../25-many-body/README.md)).

## 6. Density functional theory

### 6.1 The Hohenberg–Kohn theorems

Consider $N$ electrons with $\hat H = \hat T+\hat V_{ee}+\sum_iv(\mathbf r_i)$. The kinetic energy $\hat T$ and the Coulomb repulsion $\hat V_{ee}$ are the same for every atom, molecule and mineral. A particular system is specified entirely by $N$ and by the external potential $v(\mathbf r)$ of its nuclei.

**Theorem 1.** *The ground-state density $n(\mathbf r)$ determines $v(\mathbf r)$ up to an additive constant.*

*Proof* (non-degenerate case). Suppose $v$ and $v'$ differ by more than a constant and have the same ground-state density $n$. Their ground states $\Psi$ and $\Psi'$ are different functions, because subtracting the two Schrödinger equations for a common $\Psi$ would give $\sum_i[v(\mathbf r_i)-v'(\mathbf r_i)]\Psi = (E-E')\Psi$, forcing $v-v'$ to be constant. Use $\Psi'$ as a trial function for $\hat H$; the inequality is strict:

$$
E<\langle\Psi'\vert\hat H\vert\Psi'\rangle = E'+\int\big[v(\mathbf r)-v'(\mathbf r)\big]\,n(\mathbf r)\,d^3r .
\tag{6.1}
$$

Exchanging the roles of the two systems gives $E'<E+\int[v'-v]\,n\,d^3r$. Adding the two,

$$
E+E'<E+E',
\tag{6.2}
$$

a contradiction. $\blacksquare$

**Symbols**

- $v(\mathbf r)$: external potential energy of one electron (J).
- $n(\mathbf r)$: ground-state electron density ($\text{m}^{-3}$), a function of three variables.
- $E$, $E'$: ground-state energies for $v$ and $v'$ (J).

Since $n$ fixes $v$ and hence $\hat H$, it fixes in principle every property of the system. To someone trained in inverse theory this is a uniqueness theorem: data $n(\mathbf r)$, model $v(\mathbf r)$, both functions on three-dimensional space, unique up to a trivial null space. As with most uniqueness theorems, it says nothing about how to construct the map or how well conditioned it is.

**Theorem 2.** *There is a universal functional $F[n]$ such that, for any $v$,*

$$
E_v[n] = F[n]+\int v(\mathbf r)\,n(\mathbf r)\,d^3r\ \ge\ E_0 ,
\tag{6.3}
$$

*with equality at the ground-state density.* The cleanest definition is the constrained search of Levy (1979) and Lieb (1983),

$$
F[n] = \min_{\Psi\to n}\langle\Psi\vert\hat T+\hat V_{ee}\vert\Psi\rangle ,
\tag{6.4}
$$

**Symbols**

- $F[n]$: universal functional, the least kinetic-plus-repulsion energy of any antisymmetric $\Psi$ that has density $n$ (J).
- $E_v[n]$: energy functional of the density for a given external potential $v$ (J).
- $E_0$: exact ground-state energy for the potential $v$ (J).

and with it (6.3) is the Rayleigh–Ritz principle with the minimisation done in two stages: over wavefunctions at fixed density, then over densities. The wavefunction in $3N$ dimensions has been traded for a function in three. The whole difficulty of the many-electron problem is now hidden in $F[n]$, which is not known.

### 6.2 The Kohn–Sham equations

The oldest approximation to $F$ predates the theorems. Thomas and Fermi (1927) took the kinetic energy from the uniform gas, $E/V = \tfrac35nE_F$, applied locally:

$$
T_{\rm TF}[n] = \frac{3\hbar^2}{10m_e}(3\pi^2)^{2/3}\int n(\mathbf r)^{5/3}\,d^3r .
\tag{6.5}
$$

**Symbols**

- $T_{\rm TF}[n]$: Thomas–Fermi kinetic-energy functional (J).

It gets total energies of heavy atoms roughly right and nothing else: no shell structure, and no chemical bonding at all (Teller 1962). The kinetic energy is too large and too sensitive to nodal structure to be approximated locally.

Kohn and Sham (1965) computed most of it exactly instead. Introduce a fictitious system of *non-interacting* electrons with the same density as the real one, and split

$$
F[n] = T_s[n]+E_H[n]+E_{xc}[n],
\qquad
T_s = \sum_{i}^{\rm occ}\langle\phi_i\vert{-\tfrac{\hbar^2}{2m_e}\nabla^2}\vert\phi_i\rangle,
\quad
E_H = \frac12\int\!\!\int\frac{e^2\,n(\mathbf r)n(\mathbf r')}{4\pi\varepsilon_0\lvert\mathbf r-\mathbf r'\rvert}\,d^3r\,d^3r' .
\tag{6.6}
$$

**Symbols**

- $T_s[n]$: kinetic energy of the non-interacting system with density $n$ (J).
- $E_H[n]$: Hartree energy, the classical electrostatic self-energy of the density (J).
- $E_{xc}[n]$: exchange–correlation energy, defined as whatever is left: exchange, correlation, and the difference between the true kinetic energy and $T_s$ (J).

Minimising (6.3) gives single-particle equations for the orbitals of the fictitious system:

$$
\Big[-\frac{\hbar^2}{2m_e}\nabla^2+v(\mathbf r)+v_H(\mathbf r)+v_{xc}(\mathbf r)\Big]\phi_i(\mathbf r) = \varepsilon_i\,\phi_i(\mathbf r),
\qquad
n(\mathbf r) = \sum_i^{\rm occ}\lvert\phi_i(\mathbf r)\rvert^2,
\qquad
v_{xc}(\mathbf r) = \frac{\delta E_{xc}}{\delta n(\mathbf r)} .
\tag{6.7}
$$

**Symbols**

- $\phi_i$, $\varepsilon_i$: Kohn–Sham orbitals and eigenvalues ($\text{m}^{-3/2}$, J).
- $v_{xc}(\mathbf r)$: exchange–correlation potential, a *local* multiplicative potential (J).

These have the self-consistent structure of the Hartree–Fock equations (4.2) with the non-local exchange operator replaced by a local potential, and unlike Hartree–Fock they are exact in principle. In practice $E_{xc}$ must be approximated. The local density approximation (LDA) takes it from the uniform electron gas at the local density:

$$
E_{xc}^{\rm LDA}[n] = \int n(\mathbf r)\,\epsilon_{xc}^{\rm unif}\big(n(\mathbf r)\big)\,d^3r,
\qquad
\epsilon_x^{\rm unif}(n) = -\frac34\Big(\frac3\pi\Big)^{1/3}\frac{e^2}{4\pi\varepsilon_0}\,n^{1/3} .
\tag{6.8}
$$

**Symbols**

- $\epsilon_{xc}^{\rm unif}(n)$: exchange–correlation energy per electron of a uniform gas of density $n$ (J). Its exchange part $\epsilon_x^{\rm unif}$ is the Hartree–Fock result for plane waves (Dirac 1930; Problem 4). Its correlation part is known numerically from quantum Monte Carlo (Ceperley and Alder 1980).

Generalised gradient approximations (GGA; the PBE functional of 1996 is the standard in mineral physics) add a dependence on $\lvert\nabla n\rvert$. Hybrid functionals mix in a fraction of the non-local exchange (4.3). DFT+$U$ adds a Hubbard repulsion (Section 7) on localised $d$ or $f$ shells.

### 6.3 What is and is not controlled

A density-functional calculation contains approximations of three different kinds, and they should not be confused.

**Exact in principle.** The ground-state energy and density, and everything that follows from them: forces (by the Hellmann–Feynman theorem of [Module 07](../07-approximation-methods/README.md)), stresses, equilibrium structures, elastic constants, phonon frequencies, static equations of state. At $T>0$ the same holds for the free energy (Mermin 1965).

**Approximate but convergent.** Basis-set size or plane-wave cut-off, Brillouin-zone sampling, pseudopotentials, the self-consistency threshold. Each has a parameter that can be pushed until the answer stops changing, and a careful paper shows that it was.

**Approximate and uncontrolled.** The choice of $E_{xc}$. There is no small parameter, no series of which LDA is the first term, and no bound on the error. Moving from LDA to GGA to hybrids often improves results but is not a convergent sequence. The error is estimated empirically, by comparison with experiment and with more accurate methods on similar systems. Typical sizes for solids: LDA lattice constants 1–2% too small and bulk moduli too large; PBE lattice constants about 1% too large and bulk moduli too small. An error of 1–2% in volume at a bulk modulus of a few hundred gigapascals is a pressure offset of several gigapascals, the same size as the differences between LDA and GGA predictions for deep-mantle phase boundaries.

**Not delivered even by the exact functional.** The Kohn–Sham eigenvalues are not excitation energies (the highest occupied one, which equals minus the ionisation energy, is the exception), and the Kohn–Sham determinant is not the wavefunction. Band gaps from eigenvalue differences are too small: LDA gives silicon about 0.5 eV against 1.17 eV and makes germanium a metal.

**Known systematic failures of the common functionals.** A residual self-interaction, because approximate exchange does not cancel the $a=b$ term of the Hartree energy as (4.1) does; it favours delocalised electrons. Hence the failure for Mott insulators: LDA and GGA make FeO a metal, when it is an insulator with a gap of about 2.4 eV. Spin-state energetics of iron in lower-mantle minerals are sensitive to the same error. Van der Waals attraction, a non-local correlation effect, is absent from local and semi-local functionals. And static correlation, as in a stretched bond, is missed for the reason given in the next section.

## 7. The Hubbard model

Write the electronic Hamiltonian in second-quantised form, (3.9) plus (3.11), using one localised orbital per atom. Keep the largest one-body term between different sites, hopping between nearest neighbours, and the largest interaction term, the repulsion of two electrons on the same atom. The result is the Hubbard model (1963):

$$
\hat H = -t\sum_{\langle ij\rangle,\sigma}\big(\hat c_{i\sigma}^\dagger\hat c_{j\sigma}+\hat c_{j\sigma}^\dagger\hat c_{i\sigma}\big)+U\sum_i\hat n_{i\uparrow}\hat n_{i\downarrow} .
\tag{7.1}
$$

**Symbols**

- $\hat c_{i\sigma}^\dagger$: creates an electron of spin $\sigma$ in the orbital on site $i$ (dimensionless); $\hat n_{i\sigma} = \hat c_{i\sigma}^\dagger\hat c_{i\sigma}$: its number operator.
- $t = -\langle i\vert\hat h\vert j\rangle$: hopping amplitude between neighbouring sites (J); typically 0.1–3 eV.
- $U = \langle ii\vert\hat v\vert ii\rangle$: on-site repulsion (J); typically 1–10 eV after screening.
- $\langle ij\rangle$: sum over nearest-neighbour pairs.

Hopping favours delocalised, band-like electrons; $U$ penalises the double occupancy that delocalisation entails. With one electron per site, $U\ll t$ gives a metal that Hartree–Fock or DFT describes well, and $U\gg t$ gives a **Mott insulator**, in which the electrons localise one to a site although band theory predicts a half-filled band. The model is solved exactly in one dimension (Lieb and Wu 1968) and has no exact solution in two, where it is the standard minimal model of the cuprate superconductors and is studied numerically ([Module 25](../25-many-body/README.md)).

The two-site model with two electrons can be solved by hand and contains most of the physics. There are $\binom42=6$ states. The three triplet states ($\lvert\uparrow,\uparrow\rangle$, $\lvert\downarrow,\downarrow\rangle$ and the symmetric combination of $\lvert\uparrow,\downarrow\rangle$ and $\lvert\downarrow,\uparrow\rangle$) cannot hop, since the exclusion principle forbids the doubly occupied intermediate state, and cost no $U$: $E=0$. The antisymmetric combination of the two doubly occupied ("ionic") states $\lvert\uparrow\downarrow,0\rangle$ and $\lvert0,\uparrow\downarrow\rangle$ has $E=U$. The remaining two states, the "covalent" singlet with one electron per site and the symmetric ionic singlet, are coupled by hopping with matrix element of magnitude $2t$:

$$
\hat H\Big\vert_{\{\rm cov,\,ion\}} = \begin{pmatrix}0&-2t\\-2t&U\end{pmatrix}
\quad\Longrightarrow\quad
E_\pm = \tfrac12\Big(U\pm\sqrt{U^2+16t^2}\Big).
\tag{7.2}
$$

The ground state is $\cos\vartheta\,\lvert{\rm cov}\rangle+\sin\vartheta\,\lvert{\rm ion}\rangle$ with $\tan2\vartheta = 4t/U$. Its weight on ionic configurations, shared between the two sites, gives the double occupancy

$$
\langle\hat n_{i\uparrow}\hat n_{i\downarrow}\rangle = \tfrac12\sin^2\vartheta = \frac14\Big(1-\frac{U}{\sqrt{U^2+16t^2}}\Big),
\tag{7.3}
$$

and the singlet lies below the triplet by

$$
J_{\rm ex}\equiv E_{\rm triplet}-E_- = \tfrac12\Big(\sqrt{U^2+16t^2}-U\Big)\ \longrightarrow\ \frac{4t^2}{U}-\frac{16t^4}{U^3}+\dots\qquad(U\gg t).
\tag{7.4}
$$

**Symbols**

- $\lvert{\rm cov}\rangle = (\lvert\uparrow,\downarrow\rangle-\lvert\downarrow,\uparrow\rangle)/\sqrt2$, $\lvert{\rm ion}\rangle = (\lvert\uparrow\downarrow,0\rangle+\lvert0,\uparrow\downarrow\rangle)/\sqrt2$.
- $E_\pm$: energies of the two singlets formed from $\lvert{\rm cov}\rangle$ and $\lvert{\rm ion}\rangle$ (J); $E_-$ is the ground state. $E_{\rm triplet}=0$ is the energy of the three triplet states.
- $\vartheta$: mixing angle between covalent and ionic configurations (rad).
- $J_{\rm ex}$: singlet–triplet splitting (J).

Three lessons follow.

*The covalent bond.* The dimer is a minimal model of $\mathrm H_2$. At $U=0$ the ground state has both electrons in the bonding orbital $(\phi_1+\phi_2)/\sqrt2$: the molecular-orbital picture, with covalent and ionic configurations equally weighted and double occupancy $\tfrac14$. At $U\gg t$ the ionic part is suppressed and the state tends to the Heitler–London (valence-bond) function, a singlet with one electron on each atom. The real molecule lies between. Either way the bond is a spin singlet, and its energy comes from the hopping $t$, the delocalisation of each electron over both nuclei.

*Superexchange.* For $U\gg t$ the low-energy states are one electron per site with a spin. A virtual hop onto the neighbour and back lowers the energy by $4t^2/U$, but only if the spins are antiparallel; otherwise exclusion blocks it. The effective Hamiltonian is $J_{\rm ex}(\hat{\mathbf S}_1\cdot\hat{\mathbf S}_2/\hbar^2-\tfrac14)$, *antiferromagnetic*, opposite in sign to the intra-atomic exchange (2.4). For the copper–oxygen planes of $\mathrm{La_2CuO_4}$, $t\approx0.35$ eV and $U\approx3.5$ eV give 0.14 eV, close to the value of about 0.13–0.14 eV found by neutron scattering.

*The failure of a single determinant.* Restricted Hartree–Fock puts both electrons in the bonding orbital, with energy $-2t+U/2$. It is exact at $U=0$ and wrong by $U/2$ as $U/t\to\infty$, because a single determinant of that symmetry cannot remove the ionic configurations. This is why Hartree–Fock dissociates $\mathrm H_2$ into a mixture of neutral atoms and ions, and it is the simplest instance of **static correlation**: a ground state that is intrinsically a superposition of several determinants. Problem 6 shows how allowing the determinant to break spin symmetry recovers half of $J_{\rm ex}$ at the cost of the wrong spin state.

## 8. Two-particle interference

### 8.1 The Hong–Ou–Mandel effect

A lossless beam splitter mixes two input modes into two output modes by a unitary rotation of the kind (3.7):

$$
\hat a_{\rm out} = \hat a\cos\theta+\hat b\sin\theta,
\qquad
\hat b_{\rm out} = -\hat a\sin\theta+\hat b\cos\theta .
\tag{8.1}
$$

**Symbols**

- $\hat a,\hat b$: annihilation operators of the two input modes; $\hat a_{\rm out},\hat b_{\rm out}$: of the output modes.
- $\theta$: mixing angle (rad); transmittance $T=\cos^2\theta$, reflectance $R=\sin^2\theta$. A 50:50 splitter has $\theta=\pi/4$.

Send one particle into each input: $\lvert1,1\rangle = \hat a^\dagger\hat b^\dagger\lvert0\rangle$. Inverting (8.1) and substituting,

$$
\hat a^\dagger\hat b^\dagger\lvert0\rangle = \Big[\sin\theta\cos\theta\,\big(\hat a_{\rm out}^{\dagger2}-\hat b_{\rm out}^{\dagger2}\big)+\cos^2\theta\ \hat a_{\rm out}^\dagger\hat b_{\rm out}^\dagger-\sin^2\theta\ \hat b_{\rm out}^\dagger\hat a_{\rm out}^\dagger\Big]\lvert0\rangle .
\tag{8.2}
$$

The last two terms are the two ways of getting one particle in each output: both transmitted, or both reflected. They lead to the same final state and their amplitudes must be added. For bosons the operators commute and the sum is $\cos^2\theta-\sin^2\theta$. For fermions they anticommute, the sum is $\cos^2\theta+\sin^2\theta = 1$, and the squared terms vanish. The coincidence probability is

$$
P(1,1) = \begin{cases}\cos^22\theta = (T-R)^2 & \text{bosons},\\ 1 & \text{fermions},\end{cases}
\qquad
\lvert1,1\rangle\ \xrightarrow{\ 50:50,\ \text{bosons}\ }\ \frac{\lvert2,0\rangle-\lvert0,2\rangle}{\sqrt2} .
\tag{8.3}
$$

**Symbols**

- $\lvert n_a,n_b\rangle$: state with $n_a$ and $n_b$ particles in the two modes (inputs on the left of the arrow, outputs on the right); $P(1,1)$: probability of one particle in each output.

Two identical bosons arriving together at a balanced splitter always leave together; two identical fermions never do. Distinguishable particles give $P(1,1)=T^2+R^2$, which is $\tfrac12$ for a balanced splitter. This is not one photon interfering with another in the sense of two fields adding. Each photon is in a number state with no defined phase, and no phase relation between the two is needed. What interferes are two *two-particle* amplitudes, and the relative sign between them is the exchange sign.

Real photons are wavepackets. Let the pair have joint spectral amplitude $f(\omega_1,\omega_2)$, normalised to $\int\!\!\int\lvert f\rvert^2d\omega_1d\omega_2=1$, and let one arrive later than the other by $\tau$. At a 50:50 splitter the amplitude for detecting frequencies $(\omega,\omega')$ in the two outputs is $\tfrac12[f(\omega,\omega')e^{i\omega\tau}-f(\omega',\omega)e^{i\omega'\tau}]$, and integrating its squared modulus gives

$$
P_c(\tau) = \frac12-\frac12\,\mathrm{Re}\int\!\!\int f^*(\omega_1,\omega_2)\,f(\omega_2,\omega_1)\,e^{-i(\omega_1-\omega_2)\tau}\,d\omega_1\,d\omega_2 .
\tag{8.4}
$$

For two independent photons with the same Gaussian spectrum, $f=\varphi(\omega_1)\varphi(\omega_2)$ with $\lvert\varphi(\omega)\rvert^2$ of rms width $\sigma$, this is

$$
P_c(\tau) = \tfrac12\big[1-\mathcal V\,e^{-\sigma^2\tau^2}\big],
\tag{8.5}
$$

**Symbols**

- $\omega_1,\omega_2$: angular frequencies of the two photons (rad/s).
- $f(\omega_1,\omega_2)$: joint spectral amplitude of the photon pair ($\text{s rad}^{-1}$).
- $\tau$: relative delay of the two photons at the splitter (s).
- $P_c$: probability of a coincidence, one photon in each output (dimensionless).
- $\varphi(\omega)$: spectral amplitude of a single photon, $\int\lvert\varphi\rvert^2d\omega=1$ ($\text{s}^{1/2}\,\text{rad}^{-1/2}$).
- $\sigma$: rms width of each photon's spectral intensity $\lvert\varphi(\omega)\rvert^2$ (rad/s). The dip $1-e^{-\sigma^2\tau^2}$ has full width at half maximum $2\sqrt{\ln2}/\sigma$.
- $\mathcal V\le1$: indistinguishability, the squared overlap of the two photons in every other degree of freedom (polarisation, transverse mode). $\mathcal V=1$ for identical photons; for fermions replace $-\mathcal V$ by $+\mathcal V$.

the **Hong–Ou–Mandel dip** (1987). Its width is the coherence time of the photons, about 100 fs in the original experiment, measured by translating a beam splitter by micrometres with detectors many thousands of times slower. Classical waves with random relative phase can produce a dip in intensity correlations of at most 50% visibility; a deeper dip certifies non-classical light, and its depth measures $\mathcal V$.

### 8.2 Intensity correlations: the exchange hole and Hanbury Brown–Twiss

For a Slater determinant, and for any thermal state of non-interacting particles, every correlation function reduces to products of the one-body density matrix $\langle\hat a_i^\dagger\hat a_j\rangle$ (Wick's theorem; the pair of terms in (4.1) is the simplest case). For the density fluctuations in two different modes $i\ne j$,

$$
\langle\hat n_i\hat n_j\rangle-\langle\hat n_i\rangle\langle\hat n_j\rangle = \pm\,\lvert\langle\hat a_i^\dagger\hat a_j\rangle\rvert^2 ,
\tag{8.6}
$$

with the upper sign ($+$) for bosons in a thermal state and the lower ($-$) for fermions, the convention of (3.8).

**Symbols**

- $\langle\hat a_i^\dagger\hat a_j\rangle$: one-body density matrix between modes $i$ and $j$ (dimensionless), the first-order coherence.

Fermions are anticorrelated, thermal bosons positively correlated, and the size of the effect is the squared modulus of the *first-order* coherence. Applied to positions in the free Fermi gas, with $\langle\hat\psi_\uparrow^\dagger(\mathbf r)\hat\psi_\uparrow(\mathbf 0)\rangle = \int_{k<k_F}e^{-i\mathbf k\cdot\mathbf r}d^3k/(2\pi)^3 = n_\uparrow\,3j_1(k_Fr)/k_Fr$, this gives the pair distribution of electrons with parallel spins,

$$
g_{\uparrow\uparrow}(r) = 1-\Big[\frac{3\,j_1(k_Fr)}{k_Fr}\Big]^2 ,
\qquad j_1(x) = \frac{\sin x-x\cos x}{x^2} .
\tag{8.7}
$$

**Symbols**

- $g_{\uparrow\uparrow}(r)$: probability of finding two electrons of the same spin a distance $r$ apart, relative to uncorrelated particles (dimensionless).
- $n_\uparrow = k_F^3/6\pi^2$: density of one spin species ($\text{m}^{-3}$); $j_1$: spherical Bessel function.

Each electron is surrounded by an **exchange hole** of radius about $2/k_F$ from which other electrons of the same spin are excluded, and the hole contains exactly one missing electron (Problem 4). Electrons of opposite spin are uncorrelated in the ideal gas, $g_{\uparrow\downarrow}=1$. The hole is why exchange lowers the Coulomb energy, and its uniform-gas form is the content of the LDA exchange energy (6.8).

For bosons the sign is reversed. Light from a thermal source is in a chaotic state, and the correlation of the intensities at two detectors a distance $d$ apart is

$$
g^{(2)}(d) = \frac{\langle I_1I_2\rangle}{\langle I_1\rangle\langle I_2\rangle} = 1+\lvert\gamma(d)\rvert^2,
\qquad
\gamma(d) = \frac{2J_1(x)}{x},\quad x = \frac{\pi\theta_\star d}{\lambda} ,
\tag{8.8}
$$

**Symbols**

- $g^{(2)}(d)$: normalised intensity correlation between detectors a distance $d$ (m) apart (dimensionless); the average $\langle\cdot\rangle$ is over time, or over realisations of the source.
- $I_1, I_2$: intensities at the two detectors ($\text{W m}^{-2}$).
- $\gamma(d)$: complex degree of first-order coherence between the detectors (dimensionless). The form given is the van Cittert–Zernike result for a uniform disc.
- $\theta_\star$: angular diameter of the source (rad); $\lambda$: wavelength (m); $J_1$: Bessel function of the first kind of order one; $x$: its dimensionless argument.

where $\gamma$ is the Fourier transform of the source brightness. Hanbury Brown and Twiss (1956) used this to measure the angular diameter of Sirius, $6.8\pm0.5$ milliarcseconds, with two searchlight mirrors and photomultipliers. For that diameter $g^{(2)}-1$ falls to zero at a baseline $1.22\lambda/\theta_\star\approx18$ m at $\lambda = 500$ nm; their four baselines, from 2.5 to 9.2 m, sampled the fall-off, and the diameter came from fitting (8.8) to it.

You will recognise the structure. Cross-correlating the *fields* of a diffuse noise source at two receivers gives $\gamma$, which is the basis of ambient-noise interferometry. Cross-correlating the *intensities* gives $\lvert\gamma\rvert^2$. The phase is lost, and with it the sensitivity to path fluctuations of a fraction of a wavelength, which is why the method worked through the atmosphere. For light the effect has a complete classical explanation: the intensity of a superposition of many independent emitters fluctuates, and the fluctuations are correlated over a coherence area. The same data in terms of photons say that photons from a thermal source arrive in bunches, which was controversial in 1956 and is simply (8.6). There is no classical-wave account of the fermion result. Jeltes et al. (2007) dropped clouds of metastable ${}^4$He (bosons) and ${}^3$He (fermions) onto the same detector and saw bunching in one and antibunching in the other, with nothing changed but the isotope.

## Worked examples

### Example 1. The $1s2s$ levels of helium

*Problem.* Find the energies of the $2\,{}^3S$ and $2\,{}^1S$ states of helium from (2.2), compare with experiment, and identify what first-order theory gets wrong.

*Zeroth order.* In atomic units ($E_h = 27.2114$ eV) the configuration $1s2s$ with $Z=2$ has $E^{(0)} = -\tfrac12Z^2(1+\tfrac14) = -2.5\,E_h$.

*Direct and exchange integrals.* Both orbitals are spherical, so only the monopole term $1/r_>$ of the multipole expansion of $1/r_{12}$ survives the angular integrals. With hydrogenic radial functions $R_{1s} = 2Z^{3/2}e^{-Zr}$ and $R_{2s} = (Z^{3/2}/\sqrt2)(1-\tfrac12Zr)e^{-Zr/2}$,

$$
J = \int_0^\infty\!\!\int_0^\infty R_{1s}^2(r_1)\,R_{2s}^2(r_2)\,\frac{1}{r_>}\,r_1^2r_2^2\,dr_1dr_2 = \frac{17}{81}Z,
\qquad
K = \int_0^\infty\!\!\int_0^\infty R_{1s}R_{2s}\Big\vert_{r_1}R_{1s}R_{2s}\Big\vert_{r_2}\frac{1}{r_>}\,r_1^2r_2^2\,dr_1dr_2 = \frac{16}{729}Z .
\tag{W1.1}
$$

**Symbols**

- $R_{n\ell}(r)$: hydrogenic radial functions in atomic units ($a_0^{-3/2}$); $r_>$: the larger of $r_1$, $r_2$ ($a_0$).

For $Z=2$: $J = 0.4198\,E_h$, $K = 0.0439\,E_h$.

*First order.* $E(2\,{}^3S) = -2.5+J-K = -2.1241\,E_h$ and $E(2\,{}^1S) = -2.5+J+K = -2.0364\,E_h$.

| | $2\,{}^3S$ ($E_h$) | $2\,{}^1S$ ($E_h$) | Splitting (eV) |
|---|---|---|---|
| First order, hydrogenic orbitals | $-2.1241$ | $-2.0364$ | 2.389 |
| Exact diagonalisation, $s$ functions only (script 02) | $-2.1743$ | $-2.1442$ | 0.818 |
| Exact non-relativistic | $-2.17523$ | $-2.14597$ | 0.796 |
| Experiment | | | 0.796 |

*Interpretation.* The first-order energies are too high by 1.4 eV and 3.0 eV. The error is in the orbitals, not in the idea. The outer electron in a $Z=2$ hydrogenic $2s$ orbital is far too tightly bound: it should see a charge near 1 outside the $1s$ cloud. Against the $\mathrm{He}^+(1s)$ threshold at $-2\,E_h$ the true $2\,{}^3S$ state is bound by 4.77 eV, to be compared with 3.40 eV for a hydrogen $n=2$ electron; the excess is the penetration of the $2s$ electron inside the $1s$ shell, the quantum defect of [Module 06](../06-central-potentials-hydrogen/README.md). Letting the orbitals relax, which is what diagonalising in a flexible basis does, brings both levels within 0.05 eV of the exact values with $s$ functions alone. The triplet needs less correction than the singlet because its spatial function already vanishes at $r_1=r_2$.

### Example 2. Electrons in sodium, copper, aluminium, and the Earth's core

*Problem.* Treat the conduction electrons as a free Fermi gas. Compute $E_F$, $T_F$, the degeneracy pressure and the bulk modulus, and compare with measurement. Then apply the same estimate to iron at the inner-core boundary.

*Metals.* From (5.3), (5.4) and (5.6) with the conduction-electron densities $n$ (one electron per atom for Na and Cu, three for Al):

| | $n$ ($10^{28}\ \text{m}^{-3}$) | $k_F$ ($\text{Å}^{-1}$) | $E_F$ (eV) | $T_F$ ($10^4$ K) | $v_F$ ($10^6$ m/s) | $P$ (GPa) | $B = \tfrac53P$ (GPa) | $B$ measured (GPa) |
|---|---|---|---|---|---|---|---|---|
| Na | 2.65 | 0.92 | 3.24 | 3.76 | 1.07 | 5.5 | 9.2 | 6.4 |
| Cu | 8.47 | 1.36 | 7.03 | 8.16 | 1.57 | 38 | 64 | 134 |
| Al | 18.1 | 1.75 | 11.7 | 13.5 | 2.03 | 135 | 226 | 76 |

Three things stand out. $T_F$ is tens of thousands of kelvin, so the electrons of a metal are fully degenerate at any temperature at which it is solid. The Fermi velocity is $c/300$ to $c/150$ at absolute zero. And the kinetic pressure is tens of gigapascals, in a metal sitting at zero external pressure: it is balanced by the Coulomb attraction of the electrons to the ions. The bulk modulus is the derivative of that balance. For sodium the kinetic term alone is the right size. For copper the filled $3d$ shells, absent from the model, more than double the stiffness, and for aluminium the Coulomb terms cancel two thirds of it.

*Heat capacity.* From (5.8), per mole of electrons, $\gamma = \pi^2R\,k_B/2E_F$, with $R$ the gas constant: 1.09 mJ $\text{mol}^{-1}\text{K}^{-2}$ for Na (measured 1.38) and 0.50 for Cu (measured 0.70). At 300 K the electronic heat capacity of copper is 0.6% of the lattice value $3R$.

*Iron at the inner-core boundary.* Take $\rho = 12.8\times10^3\ \text{kg m}^{-3}$ and $P = 329$ GPa. Counting the eight $3d$ and $4s$ electrons per atom as free gives $n = 1.10\times10^{30}\ \text{m}^{-3}$, $E_F = 39$ eV, $T_F = 4.5\times10^5$ K and a degeneracy pressure of 2760 GPa. Counting all 26 gives $2\times10^4$ GPa. The actual pressure is 329 GPa. The electrons in the core are degenerate ($T/T_F\approx0.01$), but the core is *not* a Fermi gas: its equation of state is the small difference between a kinetic pressure of thousands of gigapascals and a Coulomb term of nearly the same size. Kinetic energy dominates only when $P$ greatly exceeds the atomic unit of pressure, $E_h/a_0^3 = 2.9\times10^4$ GPa, which is the regime of white dwarfs and not of planets. This is why the equation of state of iron at core conditions needs the methods of Section 6, and why errors of a per cent in the exchange–correlation energy matter.

### Example 3. Sirius B

*Problem.* Sirius B has a dynamical mass $M = 1.018\pm0.011\,M_\odot$ and a radius $R = 0.008098\pm0.000046\,R_\odot$ (5634 km, with $R_\odot = 6.957\times10^8$ m the nominal solar radius) from its luminosity and spectrum (Bond et al. 2017). Predict the radius from (5.11) for a carbon–oxygen composition, $\mu_e=2$.

*Chandrasekhar mass.* From (5.12), $M_{\rm Ch} = 1.456\,M_\odot$. Sirius B is at 70% of the limit, so its centre should be relativistic.

*Non-relativistic estimate.* For $y_c\to1$, (5.11) reduces to the $n=\tfrac32$ Lane–Emden equation and its solutions obey $u_1s_1^3 = \omega_{3/2}\,\xi_1^3/8 = 16.55$, where $\xi_1 = 3.65375$ and $\omega_{3/2} = 2.71406$ are the constants of that polytrope and $(s_1,u_1)$ are the surface values. With $M/(4\pi\rho_0\ell^3) = 1.018/0.7216 = 1.411$ this gives $s_1 = (16.55/1.411)^{1/3} = 2.272$ and $R = 2.272\,\ell = 8830$ km, 57% too large.

*Full solution.* Script 03 integrates (5.11) and adjusts $y_c$ to match the mass. The result is $x_c = 2.53$, a central density $\rho_c = \rho_0x_c^3 = 3.2\times10^{10}\ \text{kg m}^{-3}$ (thirty tonnes per cubic centimetre), and

$$
R = 5583\ \text{km} = 0.00803\,R_\odot ,
$$

0.9% below the measured value. The central Fermi kinetic energy is $(\sqrt{1+x_c^2}-1)\,m_ec^2 = 0.88$ MeV, or $T_F = 10^{10}$ K, against an interior temperature of order $10^7$ K: the zero-temperature equation of state is an excellent approximation. The residual 1% has the expected sign: a real white dwarf has a thin, hot, non-degenerate envelope and is slightly larger than the cold model.

*An independent check.* General relativity predicts a gravitational redshift $GM/Rc$ for light leaving the surface. The measured mass and radius give 80.0 km/s. The value measured spectroscopically with the Hubble Space Telescope is $80.65\pm0.77$ km/s (Joyce et al. 2018). A star of one solar mass and the size of the Earth, held up by the exclusion principle, is as well tested as anything in astrophysics.

### Example 4. Bose–Einstein condensation: liquid helium and trapped rubidium

*Liquid ${}^4$He.* At saturated vapour pressure $\rho = 145\ \text{kg m}^{-3}$, so $n = 2.18\times10^{28}\ \text{m}^{-3}$, and (5.14) gives $T_c = 3.13$ K. The superfluid transition is at 2.17 K. London (1938) made this comparison and concluded that the $\lambda$ transition is Bose condensation modified by interactions. He was right, though helium is far from ideal: the heat capacity has a near-logarithmic singularity rather than a cusp, and neutron scattering finds less than 10% of the atoms in the zero-momentum state even at $T=0$.

*Trapped ${}^{87}$Rb.* Ensher et al. (1996) studied $N = 4\times10^4$ atoms in a magnetic trap with radial and axial frequencies 132 Hz and 373 Hz. In a harmonic trap the number of orbitals below energy $\varepsilon$ is $\varepsilon^3/6(\hbar\bar\omega)^3$, so

$$
N_{\rm ex}^{\max} = \int_0^\infty\frac{\varepsilon^2}{2(\hbar\bar\omega)^3}\,\frac{d\varepsilon}{e^{\varepsilon/k_BT}-1} = \zeta(3)\Big(\frac{k_BT}{\hbar\bar\omega}\Big)^3
\quad\Longrightarrow\quad
k_BT_c = \hbar\bar\omega\Big(\frac{N}{\zeta(3)}\Big)^{1/3}.
\tag{W4.1}
$$

**Symbols**

- $\bar\omega = (\omega_x\omega_y\omega_z)^{1/3}$: geometric-mean trap frequency (rad/s); here $\bar\omega/2\pi = (132^2\times373)^{1/3} = 186.6$ Hz.
- $\zeta(3) = 1.202$.

Numerically $\hbar\bar\omega/k_B = 8.96$ nK and $(N/\zeta(3))^{1/3} = 32.2$, so $T_c = 288$ nK. The measured value was $0.94\pm0.05$ of this. At $T_c$ the thermal wavelength is $\lambda_T = 0.35\ \mu$m and the density at the trap centre is $\zeta(\tfrac32)/\lambda_T^3 = 6\times10^{19}\ \text{m}^{-3}$, the uniform-gas criterion applied locally. That is 400 000 times more dilute than air, and it is quantum-degenerate because it is a billion times colder. The first-order correction for the finite number of atoms lowers $T_c$ by 2.4%, and the repulsive interaction between the atoms lowers it by a few per cent more.

## Applications

**The periodic table.** Shell filling is the exclusion principle applied to the central-field orbitals of [Module 06](../06-central-potentials-hydrogen/README.md). The first ionisation energies record it: He 24.59 eV, Li 5.39 eV; Ne 21.56 eV, Na 5.14 eV; Ar 15.76 eV, K 4.34 eV. Each closed shell is followed by an electron forced into the next one, further out and screened. If electrons were bosons every atom would be $1s^Z$, shrinking as $1/Z$ with a binding energy per electron growing as $Z^2$, and there would be no chemistry. Nor would there be bulk matter as we know it: for fermions the ground-state energy of Coulomb matter is bounded below by a constant times $N$ (Dyson and Lenard 1967; Lieb and Thirring 1975), so that two pieces of rock put together have twice the energy and twice the volume. For charged bosons the energy falls faster than $N$ and matter would not be extensive.

**The covalent bond.** $\mathrm H_2$ has a well depth of 4.75 eV at $R_e = 0.741$ Å. The Heitler–London function (1927), the $U\to\infty$ limit of Section 7, gives 3.14 eV at 0.87 Å; Hartree–Fock, the $U=0$ limit, gives 3.64 eV. Both bind, both are singlets, and neither is accurate, because the real molecule has $U/t$ of order one. The triplet built from the same two orbitals is repulsive at all bonding distances (it has only a van der Waals minimum of under a millielectronvolt near 4 Å). That is the saturation of valence: a third hydrogen atom finds no partner for its spin.

**Metals.** Worked Example 2. The Sommerfeld model also gives the Pauli spin susceptibility and, with the lattice potential of [Module 03](../03-one-dimensional-systems/README.md), band theory. Its unreasonable success in the face of electron–electron repulsion comparable to $E_F$ is explained by Landau's Fermi-liquid theory ([Module 25](../25-many-body/README.md)).

**White dwarfs, supernovae and neutron stars.** Worked Example 3. Type Ia supernovae, the standard candles that revealed the accelerating expansion of the universe (1998), are thermonuclear explosions of carbon–oxygen white dwarfs. In the classic picture the star ignites and is destroyed when accretion or a merger drives it towards $M_{\rm Ch}$; in sub-Chandrasekhar models a detonation in an accreted helium layer triggers the core well below the limit. Which channel produces most events was not settled as of 2025. Neutron stars are supported by neutron degeneracy and by the short-range repulsion between nucleons; an ideal neutron gas in general relativity supports only $0.7\,M_\odot$ (Oppenheimer and Volkoff 1939), while pulsars above $2\,M_\odot$ are observed, so there the interaction is essential (Problem 7).

**Ab initio mineral physics.** Pressure and temperature in the deep Earth are reachable in the diamond-anvil cell and by shock or laser compression, but measurements there are difficult and sparse. Density functional theory supplies the rest. Two cases:

- *The post-perovskite transition.* In 2004 Murakami et al. observed by X-ray diffraction in a laser-heated diamond-anvil cell that $\mathrm{MgSiO_3}$ perovskite (bridgmanite) transforms above about 125 GPa and 2500 K to a layered $\mathrm{CaIrO_3}$-type structure. Oganov and Ono, and Tsuchiya et al., found the same transition by DFT in the same year. The calculations supplied what the experiment could not easily measure: a Clapeyron slope of $7.5\pm0.3$ MPa/K (Tsuchiya et al., quasi-harmonic phonons) to nearly 10 MPa/K (Oganov and Ono), and the elastic anisotropy of the new phase. Pressure, slope and anisotropy are consistent with the seismic discontinuity at the top of the D″ layer, some 200–300 km above the core–mantle boundary, though the discontinuity is not seen everywhere and its identification with the transition is an inference. The same papers show the uncontrolled error of Section 6.3: the static transition pressure from Tsuchiya et al. is $98\pm3$ GPa in LDA and $109\pm4$ GPa in GGA. Eleven gigapascals is 190 km of depth in the lowermost mantle.
- *Iron at core conditions.* The static compression curve of hexagonal close-packed iron from GGA agrees with diamond-anvil measurements to within a per cent or two in density at megabar pressures. Combined with ab initio molecular dynamics for the thermal part, it shows that the outer core is roughly 5–10% and the inner core a few per cent less dense than pure iron, which constrains the light elements. The melting temperature of iron at the 329 GPa of the inner-core boundary was predicted from DFT free energies as about 6350 K (Alfè and co-workers, 2002, refining their 1999 estimate). Several later static and dynamic compression experiments give values near 6200 K with uncertainties of about 500 K, among them laser-driven compression to 1000 GPa at the National Ignition Facility (Kraus et al. 2022). Other diamond-anvil studies, using different criteria for detecting melting, have reported values lower by 500 K or more, so the agreement is good but not unanimous as of 2025. The thermal conductivity of the core is less settled: DFT transport calculations (Pozzo et al. 2012) gave values of 100 W $\text{m}^{-1}\text{K}^{-1}$ and above, high enough to challenge thermal-convection models of the early geodynamo, while two diamond-anvil experiments published together in 2016 reported about 90 and 18–44 W $\text{m}^{-1}\text{K}^{-1}$. As of the mid-2020s this was unresolved.

**Quantum gases.** Bose–Einstein condensation of dilute ${}^{87}$Rb was achieved at JILA in 1995 at about 170 nK (Anderson et al.). Condensates are the brightest sources for atom interferometry, including gravimeters and gradiometers ([Module 17](../17-quantum-metrology-sensing/README.md)). Degenerate Fermi gases in optical lattices realise the Hubbard model (7.1) with tunable $U/t$ ([Module 25](../25-many-body/README.md)).

**Two-photon interference.** The Hong–Ou–Mandel dip is the standard test of whether two photons are identical, and the elementary operation of linear-optical quantum computing and of boson sampling ([Module 16](../16-quantum-computation/README.md)). Intensity interferometry has returned to astronomy since about 2020 with arrays of Cherenkov telescopes, whose large mirrors and fast electronics suit a technique that needs light-collecting area rather than optical precision.

## Computational lab

Run each script from the repository root, for example `.venv/bin/python modules/11-identical-particles/code/01_fock_space_jordan_wigner_hubbard.py`. Every script asserts its results against analytic or independently known values.

**`01_fock_space_jordan_wigner_hubbard.py`** builds fermion operators as $2^M\times2^M$ matrices by (3.14) and truncated boson operators, and verifies (3.3) and (3.5) to machine precision. It checks that products of creation operators acting on the vacuum have determinant and permanent amplitudes (1.6), (1.7); that the spectrum of a one-body operator (3.9) is the set of sums of single-particle energies; that the interaction energy of a determinant is (4.1); the Wick factorisation (8.6); and the Jordan–Wigner identity (3.15). It then diagonalises the Hubbard dimer for 121 values of $U/t$ against (7.2)–(7.4), checks the strong-coupling series of (7.4) term by term, and evaluates the energy of single determinants with the same matrices: the restricted Hartree–Fock line $-2t+U/2$ and the symmetry-broken family of Problem 6.

![Spectrum of the two-site Hubbard model and the crossover from molecular orbital to Heitler–London](figures/hubbard_dimer.png)

*Left:* the six two-electron levels. The dashed line is restricted Hartree–Fock, tangent to the exact ground state at $U=0$ and wrong by $U/2$ at large $U$. *Right:* the singlet–triplet gap approaches $4t^2/U$ and the double occupancy falls from the uncorrelated value $\tfrac14$ towards zero. Try: add a site-energy difference $\Delta(\hat n_1-\hat n_2)$ to model a heteropolar bond; extend to a four-site ring (Problem 13).

**`02_helium_hartree_fock_exchange.py`** treats helium three ways. It evaluates $J$ and $K$ of (2.3) by quadrature and checks them against $\tfrac{17}{81}Z$ and $\tfrac{16}{729}Z$. It solves the Roothaan equations (4.7) in 18 even-tempered $s$-type Gaussians, for which every integral is in closed form, and reaches the Hartree–Fock limit $-2.86168\,E_h$ to $3\times10^{-6}\,E_h$ with the virial ratio equal to 2 to six figures. It then diagonalises the full two-electron Hamiltonian in the same basis separately for symmetric (para) and antisymmetric (ortho) spatial functions.

![Two-electron densities of the 2 1S and 2 3S states of helium and the 1s2s level scheme](figures/helium_exchange.png)

*Left and centre:* $\lvert\Psi(r_1,r_2)\rvert^2r_1^2r_2^2$ for the $2\,{}^1S$ and $2\,{}^3S$ states. The triplet vanishes on the diagonal $r_1=r_2$, and its outer maximum sits closer to the nucleus (3.5 against 4.5 $a_0$). *Right:* the two levels from first-order theory, from the $s$-wave diagonalisation and exactly. Look in the printed output for the ground state, $-2.87902\,E_h$: this is the "radial limit", which recovers 41% of the correlation energy. The rest is angular correlation and needs $p$, $d$, ... functions or the explicit $r_{12}$ of [Module 07](../07-approximation-methods/README.md). Try: $Z=1$ and $Z=3$ (Problem 12).

**`03_quantum_gases_chandrasekhar.py`** tabulates the free-electron quantities of Worked Example 2, verifies the Sommerfeld results (5.8) against numerical Fermi integrals, checks the closed-form pressure (5.9) against its defining integral, its two limits and the relation $dP = n_e\,d\tilde\mu$, integrates the white-dwarf structure equations (5.11) for 120 central densities, and computes the thermodynamics of the ideal Bose gas on both sides of $T_c$, including the trap integral (W4.1).

![White-dwarf mass-radius relation with measured stars, the approach to the Chandrasekhar mass, and the heat capacity and condensate fraction of the ideal Bose gas](figures/quantum_gases.png)

*Left:* the mass–radius relation with three white dwarfs that have dynamical masses. The dotted curve is the non-relativistic $R\propto M^{-1/3}$; the data follow the relativistic curve. *Centre:* mass against central density; the vertical line marks $p_F = m_ec$. The mass saturates at $1.456\,M_\odot$ (the script checks agreement with (5.12) to $10^{-4}$ at $x_c=10^3$). *Right:* heat capacity and condensate fraction (5.15), with the cusp at $T_c$. Try: $\mu_e = 56/26$ for an iron white dwarf; add the neutron-star scaling of Problem 7.

**`04_two_particle_interference.py`** applies the beam-splitter unitary to Fock states of bosons and fermions and verifies (8.3) at every mixing angle; evaluates (8.4) on a frequency grid for separable and for frequency-anticorrelated photon pairs, and for two photons offset in centre frequency so that their overlap is $\mathcal V = 0.8$, which tests the visibility factor in (8.5); simulates a chaotic source of 300 emitters over 40 000 realisations to test (8.8); and sums over a discrete Fermi sphere to test (8.7).

![Hong-Ou-Mandel dip for bosons and fermions, Hanbury Brown-Twiss correlation for a stellar disc, and the exchange hole](figures/two_particle_interference.png)

*Left:* coincidence probability against delay. The dip has a full width of 100 fs for photons of 10 nm bandwidth at 702 nm, a path difference of 30 μm. The frequency-anticorrelated pair from a narrow-band pump gives the same dip, although its pump coherence time is twenty times longer: the dip measures the overlap of the two photons with each other, not the coherence of the source. *Centre:* $g^{(2)}$ against baseline for a 6.0 mas disc at 500 nm. *Right:* the exchange hole. Try: an unbalanced splitter, $T=0.55$; three emitters instead of a disc, to see $\lvert\gamma\rvert^2$ as a visibility-squared curve.

## Common pitfalls

- **Treating exclusion as a force.** There is no potential between two non-interacting fermions. "Degeneracy pressure" is kinetic pressure of a gas whose momentum distribution is fixed by state counting.
- **Antisymmetrising the spatial function only.** It is the full state, space and spin, that is antisymmetric. Two electrons may share a spatial orbital if their spins form a singlet.
- **"Parallel spins repel less."** At first order the triplet has the smaller electron–electron repulsion. In accurate wavefunctions it has the larger, and wins on nuclear attraction.
- **Thinking magnetism is magnetic.** Exchange couplings are electrostatic energies, $10^3$ to $10^4$ times the dipolar interaction.
- **Reading $\hat\psi(\mathbf x)$ as a wavefunction,** or "second quantisation" as a second physical step. It is a change of representation of the same theory.
- **Dropping the order of fermion operators.** $\hat a_\delta\hat a_\gamma$ in (3.11) is not $\hat a_\gamma\hat a_\delta$. Most sign errors in many-body calculations are this one, or a forgotten Jordan–Wigner string.
- **Taking Hartree–Fock or Kohn–Sham orbitals for the electrons' wavefunctions.** They are auxiliary functions that generate an energy and a density. Kohn–Sham eigenvalue differences are not excitation energies, and a DFT band gap is not a prediction of the optical gap.
- **Quoting a DFT number without its functional.** Convergence in basis set and sampling says nothing about the exchange–correlation error. For a phase boundary, compare at least LDA and GGA and treat the spread as a lower bound on the uncertainty.
- **Confusing condensation with superfluidity,** or expecting condensation in a uniform two-dimensional gas.
- **Explaining Hong–Ou–Mandel by photons "meeting".** The photons need not overlap at a detector and carry no relative phase; two-particle amplitudes interfere. Conversely, Hanbury Brown–Twiss bunching of thermal light is fully classical; it is the *fermion* version that has no classical-wave explanation.

## Summary

| Equation | Meaning |
|---|---|
| $\hat P_{ij}\Psi = \pm\Psi$ (1.3) | Symmetrisation postulate: bosons $+$, fermions $-$ |
| $\Psi_- = (N!)^{-1/2}\det[\phi_{a_i}(\xi_j)]$ (1.6) | Slater determinant; vanishes if two orbitals coincide (Pauli) |
| $n\lambda_T^3\gtrsim1$ (1.10) | Exchange matters when thermal wavepackets overlap |
| $E_\pm = E_a+E_b+J\pm K$ (2.2) | Singlet ($+$) and triplet ($-$) of a two-orbital configuration; $K\ge0$ |
| $[\hat a_\alpha,\hat a_\beta^\dagger] = \delta_{\alpha\beta}$ (3.3); $\{\hat c_\alpha,\hat c_\beta^\dagger\} = \delta_{\alpha\beta}$ (3.5) | Boson and fermion algebras; the statistics in operator form |
| $\hat O_1 = \sum\langle\alpha\vert\hat o\vert\beta\rangle\,\hat a_\alpha^\dagger\hat a_\beta$ (3.9) | One-body operator: move a particle from $\beta$ to $\alpha$ |
| $\hat V = \tfrac12\sum\langle\alpha\beta\vert\hat v\vert\gamma\delta\rangle\,\hat a_\alpha^\dagger\hat a_\beta^\dagger\hat a_\delta\hat a_\gamma$ (3.11) | Two-body operator; note the operator order |
| $\hat c_j = (\prod_{k<j}Z_k)\,\sigma_j^-$ (3.14) | Jordan–Wigner: fermions as qubits with a parity string |
| $E = \sum_ah_{aa}+\tfrac12\sum_{ab}(J_{ab}-K_{ab})$ (4.1) | Energy of a determinant: direct minus exchange |
| $\hat f\phi_a = \varepsilon_a\phi_a$ (4.2); $\mathbf{FC} = \mathbf{SC}\boldsymbol\varepsilon$ (4.7) | Hartree–Fock and Roothaan equations; self-consistent field |
| $\varepsilon_a = E(N)-E^{\rm frozen}(N-1)$ (4.5) | Koopmans: orbital energy is minus an ionisation energy |
| $\langle\hat n\rangle = [e^{(\varepsilon-\mu)/k_BT}\pm1]^{-1}$ (5.1) | Fermi–Dirac ($+$) and Bose–Einstein ($-$) occupations |
| $E_F = (\hbar^2/2m)(3\pi^2n)^{2/3}$ (5.4) | Fermi energy |
| $P = \tfrac25nE_F\propto n^{5/3}$ (5.6) | Degeneracy pressure at $T=0$ |
| $C_V = \tfrac{\pi^2}{2}Nk_BT/T_F$ (5.8) | Electronic heat capacity, linear in $T$ |
| $M_{\rm Ch} = 5.83\,M_\odot/\mu_e^2$ (5.12) | Chandrasekhar mass, $\propto(\hbar c/G)^{3/2}m_u^{-2}$ |
| $k_BT_c = (2\pi\hbar^2/m)(n/2.612)^{2/3}$ (5.14) | Bose–Einstein condensation temperature |
| $E_v[n] = F[n]+\int vn\ge E_0$ (6.3) | Hohenberg–Kohn: the density determines everything, variationally |
| $[-\tfrac{\hbar^2}{2m}\nabla^2+v+v_H+v_{xc}]\phi_i = \varepsilon_i\phi_i$ (6.7) | Kohn–Sham equations; all approximation is in $v_{xc}$ |
| $\hat H = -t\sum(\hat c_{i\sigma}^\dagger\hat c_{j\sigma}+\text{h.c.})+U\sum\hat n_{i\uparrow}\hat n_{i\downarrow}$ (7.1) | Hubbard model |
| $J_{\rm ex} = \tfrac12(\sqrt{U^2+16t^2}-U)\to4t^2/U$ (7.4) | Singlet–triplet gap of the dimer; superexchange |
| $P(1,1) = (T-R)^2$ bosons, $1$ fermions (8.3) | Hong–Ou–Mandel |
| $g_{\uparrow\uparrow}(r) = 1-[3j_1(k_Fr)/k_Fr]^2$ (8.7) | Exchange hole of the Fermi gas |
| $g^{(2)} = 1+\lvert\gamma\rvert^2$ (8.8) | Hanbury Brown–Twiss bunching of chaotic light |

## Further reading

**Textbooks**

- J. J. Sakurai and J. Napolitano, *Modern Quantum Mechanics*, chapter 7 (identical particles, helium, multi-particle states).
- L. D. Landau and E. M. Lifshitz, *Quantum Mechanics: Non-Relativistic Theory*, chapters IX (identity of particles) and X (the atom).
- A. L. Fetter and J. D. Walecka, *Quantum Theory of Many-Particle Systems*, chapter 1 (second quantisation). The standard derivation of (3.9) and (3.11).
- A. Szabo and N. S. Ostlund, *Modern Quantum Chemistry*, chapters 2 and 3. Slater determinants, the Hartree–Fock and Roothaan equations, with a worked minimal-basis $\mathrm H_2$.
- N. W. Ashcroft and N. D. Mermin, *Solid State Physics*, chapters 2 (Sommerfeld theory), 17 (beyond the independent-electron approximation) and 32 (electron interactions and magnetism, including the two-site Hubbard model).
- R. K. Pathria and P. D. Beale, *Statistical Mechanics*, the chapters on ideal Bose and ideal Fermi systems.
- S. L. Shapiro and S. A. Teukolsky, *Black Holes, White Dwarfs and Neutron Stars* (Wiley, 1983), chapters 2 and 3.
- R. M. Martin, *Electronic Structure: Basic Theory and Practical Methods* (Cambridge), the chapters on density functional theory, the Kohn–Sham equations and exchange–correlation functionals.
- R. Wentzcovitch and L. Stixrude (eds.), *Theoretical and Computational Methods in Mineral Physics*, Reviews in Mineralogy and Geochemistry **71** (2010).
- C. C. Gerry and P. L. Knight, *Introductory Quantum Optics*. Beam splitters, Hong–Ou–Mandel and intensity correlations.

**Papers**

- W. Pauli, Phys. Rev. **58**, 716 (1940). The connection between spin and statistics.
- W. Heitler and F. London, Z. Phys. **44**, 455 (1927). The covalent bond.
- P. Jordan and E. Wigner, Z. Phys. **47**, 631 (1928).
- S. Chandrasekhar, Astrophys. J. **74**, 81 (1931). The maximum mass of ideal white dwarfs.
- P. Hohenberg and W. Kohn, Phys. Rev. **136**, B864 (1964); W. Kohn and L. J. Sham, Phys. Rev. **140**, A1133 (1965).
- M. Levy, Proc. Natl. Acad. Sci. USA **76**, 6062 (1979). The constrained-search formulation.
- J. P. Perdew, K. Burke and M. Ernzerhof, Phys. Rev. Lett. **77**, 3865 (1996). The PBE functional.
- W. Kohn, Rev. Mod. Phys. **71**, 1253 (1999). Nobel lecture; the best short account of what DFT is and is not.
- J. Hubbard, Proc. R. Soc. Lond. A **276**, 238 (1963); E. H. Lieb and F. Y. Wu, Phys. Rev. Lett. **20**, 1445 (1968).
- R. Hanbury Brown and R. Q. Twiss, Nature **177**, 27 (1956) and Nature **178**, 1046 (1956).
- C. K. Hong, Z. Y. Ou and L. Mandel, Phys. Rev. Lett. **59**, 2044 (1987).
- M. H. Anderson et al., Science **269**, 198 (1995); J. R. Ensher et al., Phys. Rev. Lett. **77**, 4984 (1996).
- T. Jeltes et al., Nature **445**, 402 (2007). Bunching of ${}^4$He and antibunching of ${}^3$He.
- M. Murakami et al., Science **304**, 855 (2004); A. R. Oganov and S. Ono, Nature **430**, 445 (2004); T. Tsuchiya et al., Earth Planet. Sci. Lett. **224**, 241 (2004). Post-perovskite.
- D. Alfè, M. J. Gillan and G. D. Price, Nature **401**, 462 (1999). Melting of iron at core pressures from first principles.
- R. G. Kraus et al., Science **375**, 202 (2022). Melting curve of iron to 1000 GPa.
- H. E. Bond et al., Astrophys. J. **840**, 70 (2017), arXiv:1703.10625; S. R. G. Joyce et al., Mon. Not. R. Astron. Soc. **481**, 2361 (2018), arXiv:1809.01240. Sirius B.

