# Module 27: Solutions

Equation numbers refer to the [README](README.md). All numerical values were computed with the repository's Python environment; the code for the computational problems is given in full.

---

### Problem 1

**(a)** From (3.5), $\operatorname{Tr}\rho_A^n=c_n(l/\epsilon)^{-\frac{c}{6}(n-\frac1n)}$. Then

$$
S_n=\frac{1}{1-n}\ln\operatorname{Tr}\rho_A^n=\frac{c}{6}\,\frac{n-\frac1n}{n-1}\ln\frac{l}{\epsilon}+c_n'=\frac{c}{6}\Big(1+\frac1n\Big)\ln\frac{l}{\epsilon}+c_n',
$$

where $c_n'=\ln c_n/(1-n)$, using $n-\frac1n=(n-1)(n+1)/n$. The coefficient of $\ln l$ is $\frac c3$ for $n=1$, $\frac c4$ for $n=2$, $\frac{2c}{9}$ for $n=3$ and $\frac c6$ for $n\to\infty$. The min-entropy $S_\infty=-\ln\lambda_{\max}$ carries exactly half the von Neumann coefficient.

**(b)** With $c=1$, $\Delta_n=\frac16(1+\frac1n)\ln2$: 0.2310, 0.1733, 0.1540 and 0.1155 nats for $n=1,2,3,\infty$.

**(c)** With $S_n=\frac{1}{1-n}\sum_k\ln[\nu_k^n+(1-\nu_k)^n]$ and $S_\infty=-\sum_k\ln\max(\nu_k,1-\nu_k)$:

| $n$ | $S_n(64)$ | $S_n(128)$ | $S_n(256)$ | $S_n(512)$ | successive differences | CFT $\Delta_n$ |
|---|---|---|---|---|---|---|
| 1 | 2.1124 | 2.3434 | 2.5745 | 2.8055 | 0.2311, 0.2310, 0.2310 | 0.2310 |
| 2 | 1.6153 | 1.7895 | 1.9632 | 2.1367 | 0.1742, 0.1737, 0.1735 | 0.1733 |
| 3 | 1.4346 | 1.5923 | 1.7487 | 1.9042 | 0.1577, 0.1564, 0.1555 | 0.1540 |
| $\infty$ | 1.0283 | 1.1493 | 1.2694 | — | 0.1210, 0.1201 | 0.1155 |

The von Neumann entropy converges at once; larger $n$ converges more slowly. The corrections to scaling of the Rényi entropies decay as $l^{-2/n}$ (with an oscillating sign between odd and even $l$: $S_2=1.6149,1.6153,1.6227$ for $l=63,64,65$), which for large $n$ is barely a decay at all; at $n=\infty$ the power law degenerates and convergence is only logarithmic. These "unusual corrections" come from the operator content at the conical singularities of the replica surface (Calabrese, Campostrini, Essler and Nienhuis 2010). Rényi entropies with large $n$ are the ones measured in experiments, so this matters when you fit $c$ to data.

---

### Problem 2

**(a)** $\gamma=E/m_ec^2=45.6/0.000511=8.92\times10^4$. Then

$$
a=\frac{\gamma^2c^2}{\rho}=\frac{(8.92\times10^4)^2(3.00\times10^8\ \text{m s}^{-1})^2}{3100\ \text{m}}=2.31\times10^{23}\ \text{m s}^{-2},
$$

and from (4.6), $T_U=4.06\times10^{-21}\ \text{K}\times2.31\times10^{23}=936$ K, or $k_BT_U=0.081$ eV. This is the largest proper acceleration routinely produced, and the Unruh temperature is room temperature times three.

**(b)** Section 4.4 used the fact that a uniformly accelerated trajectory is an orbit of the boost, so the detector's proper time translation is the boost generator $K$, and the vacuum restricted to the wedge is thermal in $K$ by Bisognano–Wichmann. A circular orbit is an orbit of a combination of a time translation and a rotation, not of a boost. The detector's response is still stationary (its excitation rate does not depend on time), but the vacuum is not a KMS state with respect to this flow, so the spectrum it sees is not Planckian, and the "temperature" one defines depends on the energy gap. Bell and Leinaas (1983) interpreted the electron spin in a storage ring as such a detector. The incomplete equilibrium polarisation of electrons in rings (the Sokolov–Ternov limit, $8/5\sqrt3=92.4\%$, rather than 100%) can be read as a spin in contact with an effective bath of temperature of order $\hbar a/ck_B$, with an $O(1)$ factor different from $1/2\pi$. The same physics is conventionally described without any reference to Unruh, as spin-flip synchrotron radiation; both descriptions give the same answer.

---

### Problem 3

**(a)** $S(L)=(4L-1)\ln2$. Comparing with (6.1) with the boundary length measured in crossed links, $\alpha=\ln2$ per link (so $4\ln2$ per unit side length in units of $L$) and $\gamma=\ln2=\ln\mathcal D$ with $\mathcal D=2$.

**(b)** The configurations inside and outside the annulus communicate only through the occupied boundary links. Closure now imposes a separate constraint on each boundary component: a loop that enters the inner disk must leave it, so the number of occupied links on the inner boundary is even; the same holds on the outer boundary. The allowed patterns are $2^{4L_1-1}\times2^{4L_2-1}$, each with equal Schmidt weight by the same argument as in Section 6.2, so

$$
S_{\text{annulus}}=(4L_1+4L_2-2)\ln2 .
$$

**(c)** Each boundary component carries its own parity constraint, i.e. a $\mathbb Z_2$ "flux" that is fixed by the global state and is therefore not entropy. Each such constraint removes one bit, $-\ln2=-\gamma$. In general $S=\alpha\lvert\partial A\rvert-b_0\gamma$ with $b_0$ the number of boundary components. In the Levin–Wen construction one subtracts combinations of annuli and disks with the same total boundary length; the area terms cancel, and the counts of boundary components differ by two, leaving $2\gamma$.

---

### Problem 4

**(a)** In an MPS, cutting one bond writes the state as $\sum_{\alpha=1}^{\chi}\lvert L_\alpha\rangle\lvert R_\alpha\rangle$, so the Schmidt rank across any bond is at most $\chi$. A block at the end of an open chain is separated from the rest by one bond, so $\operatorname{rank}\rho_A\le\chi$; a block in the middle is separated by two bonds, so $\rho_A$ is supported on the span of $\le\chi^2$ states $\lvert M_{\alpha\beta}\rangle$. Since $S\le\ln\operatorname{rank}\rho_A$, $S\le\ln\chi$ or $2\ln\chi$.

**(b)** $\kappa=6/[c(\sqrt{12/c}+1)]$ gives $\kappa=1.344$ for $c=1$ and $\kappa=2.034$ for $c=\tfrac12$. For $\xi_\chi=1000$, $\chi=1000^{1/\kappa}=171$ for the hopping chain and $30$ for the Ising chain. The ground-state entropy of a half chain cut at one bond, $\frac c6\ln\xi_\chi$, is 1.15 and 0.58 nats, well below $\ln\chi=5.1$ and 3.4: an MPS spends most of its bond dimension on the many small Schmidt values, not on the entropy.

**(c)** A volume-law half-chain entropy of $50\ln2$ needs $\chi\ge2^{50}=1.13\times10^{15}$. One tensor of size $2\chi^2$ complex numbers at 16 bytes each occupies $2\times(1.13\times10^{15})^2\times16=4.1\times10^{31}$ bytes, about $4\times10^{19}$ TB. The state itself, $2^{100}$ amplitudes, is $2\times10^{31}$ bytes: an MPS buys nothing for a volume-law state.

---

### Problem 5

**(a)** Right: the Reeh–Schlieder theorem (Section 4.5) says that acting on the vacuum with operators from any open region can approximate any state, including one with a particle on the Moon. Wrong: the operators that do this are not unitary. Implementing one requires a measurement with post-selection on a particular outcome, whose probability is exponentially small in the distance in units of the Compton wavelength. Unitary operations on Earth commute with observables on the Moon (microcausality), so the Moon's reduced state is unchanged and no signal is sent. The correct statement: the vacuum is so entangled between regions that local post-selected operations can steer remote states, exactly as in a Bell experiment, and just as useless for communication.

**(b)** Right: the reduced state of the vacuum in a region is mixed, and for the half-space it is literally a Gibbs state of the modular Hamiltonian (Section 4.2). Wrong on two counts. First, it is thermal with respect to the boost generator, not the physical Hamiltonian, and only an accelerated observer's energy is the boost. Second, the leading area term is cutoff dependent (Section 1.3), like the self-energy of a point charge; its numerical value is not a property of the field. The global vacuum is the ground state, and the ground state is passive: no cyclic unitary process can extract energy from it on average. The correct statement: the entanglement entropy is a measure of correlations across a surface; it becomes a thermodynamic entropy only with respect to the modular flow, and the area-law coefficient is a renormalisation of Newton's constant in gravitational applications (Susskind and Uglum 1994).

**(c)** Right: a uniformly accelerated detector is excited as if in a thermal bath at $T_U$ (Section 4.4). Wrong: "particle" is not an observer-independent notion. The inertial observer sees no particles in the vacuum; she describes the detector's excitation as the emission of a Minkowski quantum, with energy supplied by the agent that accelerates the detector (Unruh and Wald 1984). Both descriptions predict the same click rate. The correct statement: the Minkowski vacuum restricted to the Rindler wedge is a thermal state of the boost Hamiltonian, and a detector whose proper time is the boost time equilibrates with it.

**(d)** Right: Page's theorem (Section 8.3) says a Haar-random state has nearly maximal entanglement for every bipartition. Wrong: entanglement is not the same as computational usefulness. Preparing a Haar-random state requires a circuit of depth exponential in $N$; and most states are too entangled to serve as resources for measurement-based quantum computation, because measuring them gives outcomes that can be simulated by classical coin flips (Gross, Flammia and Eisert 2009). Useful resource states (cluster states, code states) have area-law entanglement with specific structure. The correct statement: random circuits of modest depth are useful for sampling tasks that are hard classically, but "more entangled" does not mean "more useful".

---

### Problem 6

**(a)** The Gibbs state $\rho=e^{-\beta H}/Z$ minimises $F(\sigma)=\operatorname{Tr}\sigma H-TS(\sigma)$. Take $\sigma=\rho_A\otimes\rho_B$, which has the same marginals as $\rho$ and $S(\sigma)=S_A+S_B$. Then

$$
0\le F(\rho_A\otimes\rho_B)-F(\rho)=\operatorname{Tr}[(\rho_A\otimes\rho_B-\rho)H]-T\,(S_A+S_B-S_{AB}) .
$$

Write $H=H_A+H_B+H_\partial$. The terms supported in $A$ or $B$ alone have the same expectation value in both states, so they drop out, and $I(A{:}B)=S_A+S_B-S_{AB}\le\beta\operatorname{Tr}[(\rho_A\otimes\rho_B-\rho)H_\partial]$. Each expectation is at most $\lVert H_\partial\rVert$ in magnitude, giving $2\beta\lVert H_\partial\rVert$. Because $\operatorname{Tr}(\rho_A\otimes\rho_B-\rho)=0$, we may replace $H_\partial$ by $H_\partial-\lambda\mathbb 1$ for any $\lambda$, which gives $I\le2\beta\min_\lambda\lVert H_\partial-\lambda\mathbb 1\rVert$, i.e. $\beta$ times the spread between the largest and smallest eigenvalues of $H_\partial$.

**(b)** $J\,\mathbf S_i\cdot\mathbf S_{i+1}$ has eigenvalues $+J/4$ (triplet) and $-3J/4$ (singlet): $\lVert H_\partial\rVert=3J/4$ and the spread is $J$. The basic bound is $1.5J/k_BT$, the sharpened one $J/k_BT$:

| $T$ | $2\beta\lVert H_\partial\rVert$ | sharpened $\beta J$ |
|---|---|---|
| 300 K | 14.0 nats | 9.3 nats |
| 10 K | 420 nats | 280 nats |

**(c)** For two long adjacent blocks, each of length $l\gg\xi_T$, (3.8) gives $S(l)\approx\frac c3[\ln(\beta v/2\pi\epsilon)+\pi l/\beta v]+c_1'$, so the extensive parts cancel in $I=2S(l)-S(2l)$ and

$$
I\approx\frac c3\ln\frac{\xi_T}{2\epsilon}+c_1' ,
$$

with $\xi_T=\beta v/\pi$ and $\epsilon\sim a$. With $\xi_T=4.66a$ at 300 K and $140a$ at 10 K (Worked example 1), the logarithmic part is 0.28 and 1.42 nats, plus an $O(1)$ constant (at 300 K, $\xi_T$ is only a few lattice spacings and the CFT form is marginal). The bound exceeds the true value by a factor of order 10 at 300 K and of order 100 at 10 K. As $T\to0$ the true mutual information grows as $\frac c3\ln(1/T)$ (the ground-state entanglement of an infinite critical chain diverges logarithmically), while the bound grows as $1/T$. The thermal area law is useful at high temperature and for gapped systems, where the true value saturates; at a critical point it is very loose.

---

### Problem 7

**(a)** The twist fields are primaries with $h_n=\bar h_n$, so $\operatorname{Tr}\rho_A^n\propto\langle\mathcal T_n(z_1)\tilde{\mathcal T}_n(z_2)\rangle=\lvert z_1-z_2\rvert^{-4h_n}$ on the plane. Under $w=\frac{L}{2\pi i}\ln z$ a primary transforms as $\Phi(w,\bar w)=\lvert dz/dw\rvert^{2h_n}\Phi(z,\bar z)$ with $\lvert dz/dw\rvert=2\pi\lvert z\rvert/L$. Put $z_j=e^{2\pi iw_j/L}$ with $w_1-w_2=l$ real, on the unit circle:

$$
\langle\mathcal T_n(w_1)\tilde{\mathcal T}_n(w_2)\rangle_{\text{cyl}}=\Big(\frac{2\pi}{L}\Big)^{4h_n}\big\lvert e^{2\pi iw_1/L}-e^{2\pi iw_2/L}\big\rvert^{-4h_n}=\Big[\frac{L}{\pi}\sin\frac{\pi l}{L}\Big]^{-4h_n},
$$

using $\lvert e^{i\theta_1}-e^{i\theta_2}\rvert=2\sin(\lvert\theta_1-\theta_2\rvert/2)$. With $4h_n=\frac c6(n-\frac1n)$, taking $-\partial_n$ at $n=1$ and restoring $\epsilon$ gives (3.7). For temperature the cylinder is periodic in imaginary time with circumference $\beta v$ and the interval runs along the infinite direction; this is the same geometry with $L\to i\beta v$, and $\frac{i\beta v}{\pi}\sin\frac{\pi l}{i\beta v}=\frac{\beta v}{\pi}\sinh\frac{\pi l}{\beta v}$ gives (3.8).

**(b)** For $l\gg\beta v$, $\ln\sinh x\to x-\ln2$, so $S\to\frac c3\frac{\pi l}{\beta v}$: $s=\pi cT/3v$. The entropy density is linear in $T$, so the free energy density is $f=-\pi cT^2/6v$ and the heat capacity per length is $c_V=T\,ds/dT=\pi cT/3v$. In SI units, $c_V=\pi ck_B^2T/3\hbar v$.

**(c)** Per mole of Cu, multiply by $aN_A$ and use $v=\pi Ja/2\hbar$ with $c=1$:

$$
\frac{C}{T}=\frac{\pi k_B^2aN_A}{3\hbar v}=\frac{2k_B^2N_A}{3J}=\frac{2R}{3\,(J/k_B)} .
$$

The lattice spacing cancels: the specific heat measures $J$ (more precisely, $c/v$) directly. With $R=8.314\ \text{J mol}^{-1}\text{K}^{-1}$: $C/T=1.98\ \text{mJ mol}^{-1}\text{K}^{-2}$ for $J/k_B=2797$ K and $3.26\ \text{mJ mol}^{-1}\text{K}^{-2}$ for 1700 K. A measurement discriminates in the window above the three-dimensional ordering temperature (about 5 K) and well below $J$, in practice roughly 5–30 K. The phonon contribution $\beta_{\text{ph}}T^3$ must be subtracted, which is why one plots $C/T$ against $T^2$ and reads off the intercept. Since $c=1$ is fixed by symmetry, the intercept tests the value of $J$; with $J$ known from neutrons, it tests $c$.

---

### Problem 8

**(a)** With two spin states, $n=2\times\pi k_F^2/(2\pi)^2=k_F^2/2\pi$, so $k_F=\sqrt{2\pi n}=\sqrt{2\pi\times2\times10^{15}\ \text{m}^{-2}}=1.12\times10^{8}\ \text{m}^{-1}$ and $\lambda_F=2\pi/k_F=56$ nm.

**(b)** In (5.4) with $d=2$, $\Omega$ is the unit square (boundary length 4) and $\Gamma$ the Fermi disk of radius $k_F$. For each side of the square $\mathbf n_x$ is fixed, and $\int_{\partial\Gamma}\lvert\mathbf n_x\cdot\mathbf n_k\rvert\,dS_k=k_F\int_0^{2\pi}\lvert\cos\theta\rvert\,d\theta=4k_F$. The double integral is $4\times4k_F=16k_F$, and per spin

$$
S=\frac{L\ln L}{12\cdot2\pi}\,16k_F=\frac{2}{3\pi}\,k_FL\ln(k_FL),
$$

where dimensional consistency puts $k_FL$ inside the logarithm (the difference is subleading). Two spin species double it: $S\simeq\frac{4}{3\pi}k_FL\ln(k_FL)$.

**(c)** $k_FL=112.1$, so $S\simeq\frac{4}{3\pi}\times112.1\times\ln112.1=225$ nats. An area-law estimate would be of order $k_FL\approx112$ times a non-universal constant; the logarithm multiplies it by $\ln(k_FL)=4.7$. This is a lower bound on the entanglement of any real 1 µm patch: disorder and interactions with the donor layer only add to it.

**(d)** The $L\ln L$ law is believed to survive in a Fermi liquid, with the same Widom coefficient. Swingle's argument: the low-energy excitations near each patch of Fermi surface are one-dimensional chiral modes moving along $\mathbf n_k$; each patch contributes the $\frac13\ln$ of a $c=1$ chain, weighted by how many of its modes cross $\partial A$, which reproduces (5.4). Landau quasiparticles have the same low-energy structure, with residue $Z<1$ but the same Fermi surface. Numerical work supports this, but it is not proven; in non-Fermi liquids the coefficient (and possibly the form) can change.

---

### Problem 9

**(a)** A pair emitted at $x_0$ has members at $x_0+v_1t$ and $x_0+v_2t$, separated by $\Delta=\lvert v_1-v_2\rvert t$. For an interval $[0,l]$, exactly one member is inside when one of the two points is in $[0,l]$ and the other is not. The set of $x_0$ where the left member is inside and the right outside has measure $\min(\Delta,l)$, and similarly for the other case, so the total measure is $2\min(\Delta,l)$; it depends only on the relative velocity. For partners with $v_{1,2}=\pm v$, $\Delta=2\lvert v\rvert t$. If pairs of type $k$ are emitted with density $dk/2\pi$ per unit length over half the Brillouin zone and each contributes $s(k)$, then $S=\int_{\text{half}}\frac{dk}{2\pi}s(k)\,2\min(2\lvert v_k\rvert t,l)=\int_{-\pi}^{\pi}\frac{dk}{2\pi}s(k)\min(2\lvert v_k\rvert t,l)$, which is (8.1).

**(b)** With $c_k=N^{-1/2}\sum_je^{-ikj}c_j$ and $\langle c_i^\dagger c_j\rangle=\delta_{ij}n_j$, $n_j=\frac12[1+(-1)^j]=\frac12(1+e^{i\pi j})$,

$$
\langle c_k^\dagger c_q\rangle=\frac1N\sum_je^{i(k-q)j}n_j=\tfrac12\big(\delta_{kq}+\delta_{k,q+\pi}\big).
$$

The partners are $k$ and $k+\pi$. Each two-mode subspace $\{k,k+\pi\}$ contains exactly one fermion in the state $(c_k^\dagger+c_{k+\pi}^\dagger)\lvert0\rangle/\sqrt2$, a Bell pair in mode space. With $\epsilon_k=-\cos k$, the velocities are $\sin k$ and $\sin(k+\pi)=-\sin k$: relative velocity $2\lvert\sin k\rvert$. When the two wave packets are on opposite sides of the boundary, the fermion is in an equal superposition of being inside and outside, so $s(k)=\ln2$.

**(c)** $S_{\text{qp}}(t)=\ln2\int_{-\pi}^{\pi}\frac{dk}{2\pi}\min(2\lvert\sin k\rvert t,40)$. Numerically: $S_{\text{qp}}(10)=8.83$ nats and $S_{\text{qp}}(40)=23.21$ nats, against exact 9.03 and 23.52. The relative deviation is 2.2% at $t=10$ and 1.3% at $t=40$; the absolute deviations (0.20 and 0.30 nats) are comparable. The quasiparticle picture is the leading term in the scaling limit $t,l\to\infty$ at fixed $t/l$; the $O(1)$ (and slowly growing logarithmic) corrections come from wave packets near the boundary that are only partly inside. They matter more, relatively, when $S$ is smaller.

---

### Problem 10

**(a)** For one qubit ($d=2$) the second moment of the Haar measure gives $\mathbb E_u[(u^\dagger\lvert s\rangle\langle s\rvert u)^{\otimes2}]=(\mathbb 1+\mathbb F)/[d(d+1)]=(\mathbb 1+\mathbb F)/6$, where $\mathbb F$ is the swap. Summing over the second outcome, $\sum_{s'}\mathbb E[u^\dagger\lvert s\rangle\langle s\rvert u\otimes u^\dagger\lvert s'\rangle\langle s'\rvert u]=\mathbb E[u^\dagger\lvert s\rangle\langle s\rvert u]\otimes\mathbb 1=\mathbb 1/2\otimes\mathbb 1$, so for $s'\ne s$ the average is $\frac12\mathbb 1-\frac16(\mathbb 1+\mathbb F)=(2\mathbb 1-\mathbb F)/6$. Now $\overline{P_u(s)P_u(s')}=\operatorname{Tr}[(\rho\otimes\rho)\,\mathbb E(\dots)]$. Seek weights $w_0$ (for $s=s'$) and $w_1$ (for $s\ne s'$) with $\sum_{ss'}w_{ss'}\mathbb E(\dots)=\mathbb F$:

$$
2w_0\frac{\mathbb 1+\mathbb F}{6}+2w_1\frac{2\mathbb 1-\mathbb F}{6}=\mathbb F\quad\Longrightarrow\quad w_0+2w_1=0,\ \ w_0-w_1=3\quad\Longrightarrow\quad w_0=2,\ w_1=-1 .
$$

So $w=2(-2)^{-D}$ with $D\in\{0,1\}$ the Hamming distance. For $N_A$ qubits with independent local unitaries, the swap factorises over qubits and the weights multiply: $\operatorname{Tr}\rho_A^2=\operatorname{Tr}[(\rho_A\otimes\rho_A)\mathbb F]=2^{N_A}\sum_{\mathbf s\mathbf s'}(-2)^{-D(\mathbf s,\mathbf s')}\overline{P_u(\mathbf s)P_u(\mathbf s')}$, which is (9.2).

**(b)** Pure state: $p\equiv P_u(0)$ is uniform on $[0,1]$, so $\overline{p^2}=\overline{(1-p)^2}=\frac13$ and $\overline{p(1-p)}=\frac16$. Then $2[\frac13+\frac13-\frac12(\frac16+\frac16)]=2(\frac23-\frac16)=1$. Maximally mixed: $P_u(s)=\frac12$ for every $u$, so $2[\frac14+\frac14-\frac12\cdot\frac12]=\frac12$. Both equal $\operatorname{Tr}\rho^2$.

**(c)** The estimator is exact in expectation, but it is a sum over $4^{N_A}$ outcome pairs with weights up to $2^{N_A}$ in magnitude and alternating sign, which must cancel to give a number between $2^{-N_A}$ and 1. Each $P_u(\mathbf s)$ is estimated from a finite number of shots spread over $2^{N_A}$ outcomes, and the variance of the cancelling sum grows exponentially in $N_A$. The number of unitaries times shots needed for fixed relative error grows as $2^{bN_A}$ with $b$ of order 1, which is why experiments stop at 10–20 qubits per subsystem. It is still far better than full tomography, which needs of order $4^{N_A}$ settings.

---

### Problem 11

**(a)** The code, a direct extension of script 01:

```python
import numpy as np

def ent(nu):
    nu = nu[(nu > 1e-15) & (nu < 1 - 1e-15)]
    return -np.sum(nu*np.log(nu) + (1-nu)*np.log(1-nu))

def corr_dimer(N, delta):
    t = -0.5*(1 + delta*(-1)**np.arange(N-1))
    e, v = np.linalg.eigh(np.diag(t, 1) + np.diag(t, -1))
    return v[:, :N//2] @ v[:, :N//2].T          # half filling

N = 2000
ls = np.unique((np.round(np.geomspace(4, 500, 30)/2)*2).astype(int))
for delta in [0.01, 0.02, 0.05, 0.1, 0.2]:
    C = corr_dimer(N, delta); st = N//2 - 250
    S = np.array([(ent(np.linalg.eigvalsh(C[st:st+l, st:st+l]))
                   + ent(np.linalg.eigvalsh(C[st+1:st+1+l, st+1:st+1+l])))/2 for l in ls])
    Cfun = np.diff(S)/np.diff(np.log(ls))       # C at geometric midpoints
```

Averaging over the two starting parities removes the oscillation from the alternating bonds; even $l$ removes the parity effect from the block length.

**(b)** $C(l)$ is non-increasing for every $\delta$ (the largest increase between successive points is $-3\times10^{-4}$, i.e. none). For $\delta=0.01$, $C=0.325$ at $l\approx4$, 0.281 at 16, 0.207 at 37, 0.093 at 86, 0.013 at 200 and $10^{-4}$ at 460; it starts near $\frac13$ and goes to 0. For $\delta=0.2$ it starts already reduced (0.078 at $l\approx4$) because $\xi$ is only a few sites.

**(c)** Saturation values $S(500)$: 1.997, 1.767, 1.463, 1.237, 1.021 nats for $\delta=0.01,0.02,0.05,0.1,0.2$. The local slopes $dS_{\text{sat}}/d\ln(1/\delta)$ are 0.333, 0.331, 0.326, 0.312, approaching $\frac13$ as $\delta\to0$ (a global linear fit gives 0.327). By (3.9) each of the two endpoints contributes $\frac c6\ln(\xi/\epsilon)$, so $S_{\text{sat}}=\frac c3\ln\xi+\text{const}$, and with $\xi\propto1/\delta$ and $c=1$ the slope is $\frac13$. The drift at large $\delta$ is the lattice: $\xi$ is no longer large compared with $a$.

**(d)** Plotted against $l\delta$, the curves collapse: at $l\delta\approx1$, $C=0.071,0.068,0.075,0.063$ for $\delta=0.01,0.02,0.05,0.1$, and at $l\delta\approx2$, $C=0.013,0.012,0.016,0.013$. $C$ is a universal function of $l/\xi$ in the scaling limit, the entropic $c$-function of a massive Dirac fermion (Casini, Fosco and Huerta 2005); the residual spread is lattice correction and the coarse sampling in $l$.

---

### Problem 12

**(a)** By Problem 9(b), the Néel state pairs $k$ with $k+\pi$, not with $-k$. With $\epsilon_k=-\cos k-t_2\cos2k$, $v_k=\sin k+2t_2\sin2k$ and $v_{k+\pi}=-\sin k+2t_2\sin2k$. The pair drifts with common velocity $2t_2\sin2k$, but by Problem 9(a) only the relative velocity $2\lvert\sin k\rvert$ matters. The correct quasiparticle prediction is therefore independent of $t_2$: the same $S(t)$ as for $t_2=0$.

**(b)** Exact free-fermion evolution ($N=600$ open chain, $l=40$ centred block):

```python
N, l, mid = 600, 40, 300
C0 = np.diag((np.arange(N) % 2 == 0).astype(float))
for t2 in [0.0, 0.3, 0.6]:
    h = -0.5*(np.eye(N, k=1) + np.eye(N, k=-1)) - 0.5*t2*(np.eye(N, k=2) + np.eye(N, k=-2))
    e, v = np.linalg.eigh(h)
    for t in [0, 10, 20, 30, 40, 50, 60]:
        U = (v*np.exp(-1j*e*t)) @ v.T
        Ct = U.conj().T @ C0 @ U
        S = ent(np.linalg.eigvalsh(Ct[mid-l//2:mid+l//2, mid-l//2:mid+l//2]))
```

| $t$ | 10 | 20 | 30 | 40 | 50 | 60 |
|---|---|---|---|---|---|---|
| exact, $t_2=0,0.3,0.6$ | 9.025 | 17.843 | 21.905 | 23.515 | 24.435 | 25.031 |
| quasiparticle (correct) | 8.825 | 17.651 | 21.588 | 23.213 | 24.146 | 24.756 |
| naive, $t_2=0.6$ | 12.429 | 17.976 | 20.850 | 23.580 | 24.395 | 24.688 |

The exact results for the three values of $t_2$ agree to all printed digits.

**(c)** The next-nearest-neighbour hopping connects sites of the same sublattice. In the Néel state the even sublattice is full and the odd one empty, so by Pauli blocking the hopping term annihilates the state: $H_2\lvert\text{Néel}\rangle=0$. In correlation-matrix language, $[h_2,C_0]=0$ because $h_2$ has no matrix elements between even and odd sites. On a ring $[h_1,h_2]=0$ as well (both are diagonal in $k$), so $e^{-i(H_1+H_2)t}\lvert\text{Néel}\rangle=e^{-iH_1t}\lvert\text{Néel}\rangle$ exactly. On the open chain $h_2$ differs from a function of $h_1$ only at the two ends, whose influence has not reached the block by $t=60$ (Lieb–Robinson). The lesson is general: before using the quasiparticle picture, identify the pair structure from the initial state, not from the Hamiltonian.

---

### Problem 13

**(a)** For any operator $X$ on $L$ qubits, the average of $\langle\psi\vert X\vert\psi\rangle$ over Haar-random $\lvert\psi\rangle$ is $\operatorname{Tr}X/2^L$, with fluctuations of order $2^{-L/2}\lVert X\rVert$ (quantum typicality). One random state per circuit therefore gives the infinite-temperature OTOC to about $1\%$ at $L=14$, and the average over circuits suppresses this further. In the Heisenberg picture $Z_0(t)=U^\dagger Z_0U$ with $U=\mathcal L_t\cdots\mathcal L_1$, so the last layer applied to the state, $\mathcal L_t$, is the first to act on $Z_0$. That layer must contain the gate on bond $(0,1)$; otherwise the first layer does nothing and the front is delayed by one step.

```python
rng = np.random.default_rng(11)
L, T, NC = 14, 14, 16
def haar(d):
    z = (rng.normal(size=(d, d)) + 1j*rng.normal(size=(d, d)))/np.sqrt(2)
    q, r = np.linalg.qr(z); return q*(np.diag(r)/np.abs(np.diag(r)))
def apply(psi, g, j):
    psi = np.moveaxis(psi, (j, j+1), (0, 1)); sh = psi.shape
    return np.moveaxis((g @ psi.reshape(4, -1)).reshape(sh), (0, 1), (j, j+1))
def evolve(psi, gates, dag=False):
    for j, g in (gates[::-1] if dag else gates):
        psi = apply(psi, g.conj().T if dag else g, j)
    return psi
def Z(psi, j):
    psi = psi.copy(); idx = [slice(None)]*L; idx[j] = 1; psi[tuple(idx)] *= -1; return psi
F = np.zeros((T+1, L))
for c in range(NC):
    psi0 = rng.normal(size=(2,)*L) + 1j*rng.normal(size=(2,)*L); psi0 /= np.linalg.norm(psi0)
    for t in range(1, T+1):
        gates = [(j, haar(4)) for k in range(t) for j in range((t-1-k) % 2, L-1, 2)]
        for x in range(L):            # <psi| W Z_x W Z_x |psi>, W = U^dag Z_0 U
            phi = Z(psi0, x); phi = evolve(phi, gates); phi = Z(phi, 0); phi = evolve(phi, gates, True)
            phi = Z(phi, x);  phi = evolve(phi, gates); phi = Z(phi, 0); phi = evolve(phi, gates, True)
            F[t, x] += np.vdot(psi0, phi).real/NC
Cxt = 1 - F; Cxt[0] = 0
```

This runs in about 20 s.

**(b)** $C(x,t)$ is 0 outside the light cone $x\le t$, rises to 1 behind the front, and the front broadens with time. Linear interpolation for the position where $C=\tfrac12$ gives

| $t$ (layers) | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 | 14 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| $x_{1/2}$ | 1.53 | 2.47 | 3.23 | 4.09 | 3.84 | 4.70 | 5.57 | 6.13 | 7.09 | 6.69 | 7.67 | 8.34 | 9.45 | 10.11 |

A linear fit for $3\le t\le14$ gives $v_B=0.61$ sites per layer, with a statistical uncertainty of a few hundredths from 16 circuits; the front lags well behind the light cone (1 site per layer).

**(c)** Follow the rightmost site $y$ on which the operator acts non-trivially. A Haar gate acting on sites $(y,y+1)$ maps the two-site operator to a uniformly random non-identity Pauli string on those sites ($q^4-1$ choices). The fraction with the identity on site $y+1$ is $(q^2-1)/(q^4-1)=1/(q^2+1)$. So the endpoint moves to $y+1$ with probability $p=q^2/(q^2+1)$ and stays with probability $1-p$. In the brickwork, if the endpoint advances it is again the left member of the next layer's gate; if it stays, it becomes the right member of the next gate, which can only keep it in place (probability $p$) or move it left. Labelling the endpoint by the gate it sits in, each layer moves that label by $+1$ with probability $p$ and $-1$ with probability $1-p$: a biased random walk with drift

$$
v_B=2p-1=\frac{q^2-1}{q^2+1}
$$

sites per layer, and diffusive broadening $\propto\sqrt t$. For qubits, $q=2$ and $v_B=3/5=0.6$, in agreement with the fitted $0.61$. The broadening of the front is visible in the table of $C(x,t)$.
