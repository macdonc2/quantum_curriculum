# Module 14 solutions: Open systems and decoherence

Equation numbers such as (3.8) refer to the [module notes](README.md). Numerical values were computed with the constants of `scipy.constants`.

---

## Problem 1 ★ Two descriptions of the same dephasing

**(a)** Write $P_0 = \lvert 0\rangle\langle 0\rvert$, $P_1 = \lvert 1\rangle\langle 1\rvert$. Completeness: $K_a'^\dagger K_a'+K_b'^\dagger K_b'+K_c'^\dagger K_c' = (1-2p)\mathbb 1+2p(P_0+P_1) = \mathbb 1$. Action:

$$
\sum_jK_j'\rho K_j'^\dagger = (1-2p)\rho+2p\,(P_0\rho P_0+P_1\rho P_1) = \begin{pmatrix}\rho_{00}&(1-2p)\rho_{01}\\(1-2p)\rho_{10}&\rho_{11}\end{pmatrix},
$$

since $P_0\rho P_0+P_1\rho P_1$ is the diagonal part of $\rho$. The original set gives $(1-p)\rho+p\,\sigma_z\rho\sigma_z$, and $\sigma_z\rho\sigma_z$ reverses the sign of the off-diagonal elements, so the off-diagonal factor is $(1-p)-p = 1-2p$ and the diagonal is unchanged. The two maps are identical.

**(b)** Order the original set as $(K_0,K_1,0)$. Using $P_{0,1} = \tfrac12(\mathbb 1\pm\sigma_z)$:

$$
K_a' = \sqrt{\tfrac{1-2p}{1-p}}\,K_0,\qquad
K_b' = \sqrt{\tfrac{p}{2(1-p)}}\,K_0+\tfrac{1}{\sqrt2}K_1,\qquad
K_c' = \sqrt{\tfrac{p}{2(1-p)}}\,K_0-\tfrac{1}{\sqrt2}K_1 .
$$

So the first two columns of $u$ are $\big(\sqrt{\tfrac{1-2p}{1-p}},\sqrt{\tfrac{p}{2(1-p)}},\sqrt{\tfrac{p}{2(1-p)}}\big)^T$ and $\big(0,\tfrac{1}{\sqrt2},-\tfrac{1}{\sqrt2}\big)^T$. Norms: $\tfrac{1-2p}{1-p}+\tfrac{p}{1-p} = 1$ and $\tfrac12+\tfrac12 = 1$. Inner product: $\sqrt{\tfrac{p}{2(1-p)}}\,(\tfrac{1}{\sqrt2}-\tfrac{1}{\sqrt2}) = 0$. Two orthonormal columns can always be completed to a unitary; the third column multiplies the zero operator and does not matter.

**(c)** First set: with probability $p$ the environment applied a phase flip, otherwise it did nothing. Second set: with probability $2p$ the environment measured the qubit in the $\sigma_z$ basis (and the result was discarded), otherwise it did nothing. No experiment on the qubit distinguishes the two stories; they are two ways of reading out the same environment.

**(d)** $\lvert +\rangle$ has Bloch vector $(1,0,0)$. The channel multiplies $r_x,r_y$ by $1-2p = 0.8$: $\mathbf r = (0.8,0,0)$. Purity $\operatorname{Tr}\rho^2 = \tfrac12(1+\lvert\mathbf r\rvert^2) = 0.82$. Eigenvalues $\tfrac12(1\pm0.8) = 0.9,\ 0.1$, so $S = -0.9\log_20.9-0.1\log_20.1 = 0.469$ bits.

---

## Problem 2 ★ The Choi matrix of amplitude damping

**(a)** With $K_0 = \operatorname{diag}(1,\sqrt{1-\gamma})$ and $K_1 = \sqrt\gamma\,\lvert 0\rangle\langle 1\rvert$:

$$
\mathcal E(\lvert 0\rangle\langle 0\rvert) = \lvert 0\rangle\langle 0\rvert,\quad
\mathcal E(\lvert 1\rangle\langle 1\rvert) = \gamma\lvert 0\rangle\langle 0\rvert+(1-\gamma)\lvert 1\rangle\langle 1\rvert,\quad
\mathcal E(\lvert 0\rangle\langle 1\rvert) = \sqrt{1-\gamma}\,\lvert 0\rangle\langle 1\rvert,
$$

and $\mathcal E(\lvert 1\rangle\langle 0\rvert)$ is the conjugate. Placing $\mathcal E(\lvert i\rangle\langle j\rvert)$ in block $(i,j)$:

$$
J = \begin{pmatrix}1&0&0&\sqrt{1-\gamma}\\0&0&0&0\\0&0&\gamma&0\\\sqrt{1-\gamma}&0&0&1-\gamma\end{pmatrix}.
$$

**(b)** The $\lvert 01\rangle$ row and column vanish: eigenvalue 0. $\lvert 10\rangle$ is an eigenvector with eigenvalue $\gamma$. The remaining $2\times2$ block on $\{\lvert 00\rangle,\lvert 11\rangle\}$ has trace $2-\gamma$ and determinant $(1-\gamma)-(1-\gamma) = 0$: eigenvalues $0$ and $2-\gamma$. The spectrum $\{0,0,\gamma,2-\gamma\}$ is non-negative for $0\le\gamma\le1$, so the channel is completely positive. The partial trace over the output (the trace of each $2\times2$ block) is $\begin{pmatrix}1&0\\0&\gamma+1-\gamma\end{pmatrix} = \mathbb 1$: trace preserving. The rank is 2, so two Kraus operators are the minimum.

**(c)** Eigenvalue $2-\gamma$: the unnormalised eigenvector $\lvert v\rangle = \lvert 00\rangle+\sqrt{1-\gamma}\,\lvert 11\rangle$ has $\langle v\vert v\rangle = 2-\gamma$, as (1.6) requires. Reading off $\langle a\rvert K\lvert i\rangle = (\langle i\rvert\langle a\rvert)\lvert v\rangle$: $K_{00} = 1$, $K_{11} = \sqrt{1-\gamma}$, others zero, which is $K_0$. Eigenvalue $\gamma$: $\lvert v\rangle = \sqrt\gamma\,\lvert 10\rangle$, that is input $i=1$, output $a=0$: $K = \sqrt\gamma\,\lvert 0\rangle\langle 1\rvert = K_1$. Here the eigenvector construction returns exactly (2.2); in general it returns a set related to any given one by a unitary mixing.

**(d)** $\mathcal E(\lvert i\rangle\langle j\rvert) = \lvert j\rangle\langle i\rvert$, so $J = \sum_{ij}\lvert i\rangle\langle j\rvert\otimes\lvert j\rangle\langle i\rvert$, which exchanges the two factors: $J = \mathrm{SWAP}$. Its eigenvalues are $+1$ on the three symmetric states and $-1$ on the antisymmetric state $(\lvert 01\rangle-\lvert 10\rangle)/\sqrt2$. $\operatorname{Tr}_{\rm out}J = \mathbb 1$, so the map preserves the trace, and it is positive (it preserves the spectrum of every single-qubit $\rho$), but $J\not\ge0$: it is not completely positive and is not a physical operation.

---

## Problem 3 ★★ Why $T_2$ cannot exceed $2T_1$

**(a)** The map is $\rho_{00}\to\rho_{00}+p\rho_{11}$, $\rho_{11}\to(1-p)\rho_{11}$, $\rho_{01}\to c\rho_{01}$. Repeating the construction of Problem 2,

$$
J = \begin{pmatrix}1&0&0&c\\0&0&0&0\\0&0&p&0\\c&0&0&1-p\end{pmatrix},
\qquad\text{eigenvalues}\quad 0,\quad p,\quad 1-\frac p2\pm\sqrt{\frac{p^2}{4}+c^2} .
$$

The last pair comes from the block $\begin{pmatrix}1&c\\c&1-p\end{pmatrix}$ with trace $2-p$ and determinant $1-p-c^2$.

**(b)** $p\ge0$ always. The block is positive if and only if its determinant is non-negative (its trace is positive): $c^2\le1-p$, that is $e^{-2t/T_2}\le e^{-t/T_1}$, that is $2/T_2\ge1/T_1$. If $T_2\le2T_1$ this holds for every $t$; if $T_2>2T_1$ it fails for every $t>0$. By Choi's theorem the map is completely positive for all $t$ if and only if $T_2\le2T_1$.

**(c)** $p = 1-e^{-1} = 0.632$, $c = e^{-1/4} = 0.779$. Lowest eigenvalue of $J$: $1-0.316-\sqrt{0.0999+0.6065} = -0.157$. The output operator for the input $\lvert\Phi^+\rangle$ is $J/2$ by (1.5), with lowest eigenvalue $-0.078$. It has unit trace but is not a density matrix: a projective measurement onto the corresponding eigenvector (the entangled two-qubit state $0.56\,\lvert 00\rangle-0.83\,\lvert 11\rangle$) would be assigned probability $-7.8\%$. No single-qubit experiment reveals the problem, since the map takes every single-qubit state to a valid state; the inconsistency appears only when the qubit is entangled with a spectator.

**(d)** Relaxation transfers the amplitude of $\lvert 1\rangle$ to the environment. If the probability of remaining in $\lvert 1\rangle$ is $1-p$, the amplitude that stays coherent with $\lvert 0\rangle$ is at most $\sqrt{1-p}$ (the Kraus operator $K_0$ of amplitude damping), so the coherence decays at least at half the population rate. Equivalently, the emitted photon is a record that the atom was in $\lvert 1\rangle$: energy relaxation is a measurement in the energy basis and necessarily dephases. The converse fails because the environment can learn which energy state the qubit is in without exchanging energy with it (coupling through $\sigma_z$, which commutes with $H_S$), so dephasing can be arbitrarily fast with $T_1$ infinite.

---

## Problem 4 ★★ Dephasing by classical noise: an NV centre in a noisy field

**(a)** $U = \exp[\tfrac{i}{2}\varphi\,\sigma_z]$ with $\varphi = \int_0^t\delta\omega\,dt'$, so $\rho_{00},\rho_{11}$ are unchanged and $\rho_{01}\to e^{i\varphi}\rho_{01}$. $\varphi$ is a linear functional of a Gaussian process, hence Gaussian with zero mean and variance

$$
\langle\varphi^2\rangle = \int_0^t\!\!\int_0^t\langle\delta\omega(t_1)\delta\omega(t_2)\rangle\,dt_1dt_2 = S_0t .
$$

For a zero-mean Gaussian variable $\langle e^{i\varphi}\rangle = e^{-\langle\varphi^2\rangle/2} = e^{-S_0t/2}$. The averaged state has unchanged populations and coherences multiplied by $e^{-S_0t/2}$, which is (2.1) with $1-2p = e^{-S_0t/2}$.

**(b)** $\dot\rho_{01} = -\tfrac12S_0\rho_{01}$, populations constant. The dissipator gives $\tfrac12\gamma_\phi(\sigma_z\rho\sigma_z-\rho)$, whose $01$ element is $\tfrac12\gamma_\phi(-2\rho_{01}) = -\gamma_\phi\rho_{01}$ and whose diagonal elements vanish. So $\gamma_\phi = S_0/2$, in agreement with $1/T_\phi = \tfrac12\bar S_\parallel(0)$ in (7.8).

**(c)** $\sum_jq_jU_j\tfrac{\mathbb 1}{d}U_j^\dagger = \tfrac{\mathbb 1}{d}\sum_jq_j = \tfrac{\mathbb 1}{d}$: every random-unitary channel is unital. Amplitude damping sends $\tfrac12\mathbb 1$ to $\operatorname{diag}(\tfrac12(1+\gamma),\tfrac12(1-\gamma))\ne\tfrac12\mathbb 1$, so it is not random-unitary. A classical fluctuating field drives transitions up and down at equal rates and takes the qubit to the maximally mixed state (infinite temperature). It cannot take an excited atom to its ground state and leave it there. Spontaneous emission requires a quantum bath, whose emission and absorption spectra differ: $\gamma(-\omega)\ne\gamma(\omega)$ in (3.9).

**(d)** A one-sided spectrum per hertz, $S^{(1)}(f)$, and a two-sided spectrum per rad/s, $\bar S(\omega)$, describe the same variance: $\int_0^\infty S^{(1)}(f)\,df = \int_{-\infty}^{\infty}\bar S(\omega)\,\tfrac{d\omega}{2\pi}$. Since $df = d\omega/2\pi$ and the two-sided integral covers both signs, $\bar S(\omega) = \tfrac12S^{(1)}(f)$. The field noise is $S_B^{(1)} = 10^{-18}\ \text{T}^2/\text{Hz}$, so

$$
S_0 = \tfrac12\gamma_e^2S_B^{(1)} = \tfrac12(1.761\times10^{11})^2\times10^{-18} = 1.55\times10^{4}\ \text{rad}^2\,\text{s}^{-1},\qquad
\frac{1}{T_\phi} = \frac{S_0}{2} = 7.75\times10^{3}\ \text{s}^{-1},
$$

and $T_\phi = 129\ \mu$s. The same NV centre used as a magnetometer has this as its sensing time for white field noise; real noise in diamond is far from white (Problem 10 treats the opposite extreme).

---

## Problem 5 ★★ Photon-number states in the Paris cavity

**(a)** For any operator $O$, $\tfrac{d}{dt}\langle O\rangle = \operatorname{Tr}(O\mathcal L\rho) = \langle\mathcal L^\dagger O\rangle$, where the adjoint of a dissipator is $\mathcal D^\dagger[L]O = L^\dagger OL-\tfrac12\{L^\dagger L,O\}$ and the Hamiltonian part is $\tfrac{i}{\hbar}[H,O]$.

For $O = a$: $\mathcal D^\dagger[a]a = a^\dagger aa-\tfrac12a^\dagger aa-\tfrac12aa^\dagger a = \tfrac12[a^\dagger,a]a = -\tfrac12a$, and $\mathcal D^\dagger[a^\dagger]a = aaa^\dagger-\tfrac12aa^\dagger a-\tfrac12aaa^\dagger = \tfrac12a[a,a^\dagger] = +\tfrac12a$. With $i\omega_c[a^\dagger a,a] = -i\omega_ca$:

$$
\frac{d\langle a\rangle}{dt} = -\Big(i\omega_c+\frac\kappa2(\bar n+1)-\frac\kappa2\bar n\Big)\langle a\rangle = -\Big(i\omega_c+\frac\kappa2\Big)\langle a\rangle,\qquad\langle a\rangle(t) = \langle a\rangle(0)\,e^{-i\omega_ct-\kappa t/2}.
$$

For $O = n = a^\dagger a$: $\mathcal D^\dagger[a]n = a^\dagger na-n^2 = a^\dagger[n,a] = -n$, and $\mathcal D^\dagger[a^\dagger]n = ana^\dagger-\tfrac12\{aa^\dagger,n\} = (n+1)^2-(n+1)n = n+1$. So

$$
\frac{d\langle n\rangle}{dt} = -\kappa(\bar n+1)\langle n\rangle+\kappa\bar n(\langle n\rangle+1) = -\kappa\big(\langle n\rangle-\bar n\big),\qquad\langle n\rangle(t) = \bar n+\big[\langle n\rangle(0)-\bar n\big]e^{-\kappa t}.
$$

The amplitude decays at $\kappa/2$ independent of temperature. The energy decays at $\kappa$ to the thermal value: the temperature sets where it ends, not how fast it gets there.

**(b)** Take $\langle n\rvert\cdot\lvert n\rangle$ of (3.13), using $a\lvert n\rangle = \sqrt n\lvert n-1\rangle$:

$$
\dot p_n = \kappa(\bar n+1)\big[(n+1)p_{n+1}-np_n\big]+\kappa\bar n\big[np_{n-1}-(n+1)p_n\big].
$$

The net flow between levels $n$ and $n+1$ is $\kappa(n+1)[(\bar n+1)p_{n+1}-\bar np_n]$. It vanishes for every $n$ when $p_{n+1}/p_n = \bar n/(\bar n+1) = e^{-\hbar\omega_c/k_BT}$, the Boltzmann ratio. This is detailed balance, and it makes $\dot p_n = 0$ for all $n$: the thermal state (Module 04, equation 7.1) is stationary.

**(c)** With $p_n = 1$ and all others zero, $\dot p_n = -\kappa[n(\bar n+1)+(n+1)\bar n]$. With $\kappa = 7.69\ \text{s}^{-1}$ and $\bar n = 0.05$:

| State | Rate | Lifetime |
|---|---|---|
| $\lvert 0\rangle$ | $\kappa\bar n = 0.38\ \text{s}^{-1}$ | 2.6 s |
| $\lvert 1\rangle$ | $1.15\kappa = 8.8\ \text{s}^{-1}$ | 113 ms |
| $\lvert 2\rangle$ | $2.25\kappa = 17.3\ \text{s}^{-1}$ | 58 ms |
| $\lvert 4\rangle$ | $4.45\kappa = 34.2\ \text{s}^{-1}$ | 29 ms |

The lifetime of $\lvert n\rangle$ is close to $T_c/n$: each of the $n$ photons can leak independently. (These are initial depopulation rates; at later times the level is refilled from its neighbours.)

**(d)** Both have $\langle n\rangle = 4$ initially and $\langle n\rangle = 4e^{-0.231}+0.05(1-e^{-0.231}) = 3.19$ at 30 ms. The coherent state remains, apart from the small thermal admixture, the pure coherent state $\lvert\alpha e^{-\kappa t/2}\rangle$: a numerical solution of (3.13) gives purity 0.98 and entropy 0.08 bits at 30 ms, all of it from $\bar n\ne0$. The Fock state becomes a broad mixture: at $T = 0$ the populations of $\lvert 4\rangle,\dots,\lvert 0\rangle$ are binomial with survival probability $e^{-\kappa t} = 0.794$ per photon, $(0.397,0.413,0.161,0.028,0.002)$; with $\bar n = 0.05$ the numerical solution gives $p_4 = 0.38$, purity 0.34 and entropy 1.8 bits. Same energy, same bath, same mean loss, but one state stays pure and the other does not. The lost photons leave a coherent state as a product state with the bath (the bath receives a coherent state too, Section 3.5), whereas for a Fock state the number of photons in the bath is perfectly anticorrelated with the number left in the cavity: entanglement. Coherent states are the pointer states of this coupling; number states are not, even though they are the energy eigenstates.

---

## Problem 6 ★★ A levitated nanosphere

**(a)** $m = \tfrac43\pi a^3\rho = \tfrac43\pi(7.15\times10^{-8})^3(2200) = 3.37\times10^{-18}$ kg (about $2\times10^{9}$ u). $x_{\rm zpf} = \sqrt{\hbar/2m\Omega} = \sqrt{1.0546\times10^{-34}/(2\times3.37\times10^{-18}\times1.916\times10^{6})} = 2.86\times10^{-12}$ m. Gas density $n = p/k_BT = 10^{-4}\ \text{Pa}/(4.14\times10^{-21}\ \text{J}) = 2.41\times10^{16}\ \text{m}^{-3}$. Then

$$
\Lambda_{\rm gas} = \frac{8}{3\hbar^2}\,n\,a^2\sqrt{2\pi m_{\rm gas}}\,(k_BT)^{3/2} = 4.3\times10^{27}\ \text{m}^{-2}\,\text{s}^{-1}.
$$

Conditions: the sphere must be large compared with the molecules' wavelength, and the separation small compared with it. The thermal de Broglie wavelength of the gas is $h/\sqrt{2\pi m_{\rm gas}k_BT} = 19$ pm ($\hbar/\sqrt{m_{\rm gas}k_BT} = 7.5$ pm). $a = 71.5$ nm is much larger; $x_{\rm zpf} = 2.9$ pm is smaller, though not by a large factor, so the quadratic law is adequate for superpositions on the scale of the ground state and not much beyond.

**(b)** From (6.7), $\tfrac{d}{dt}\langle p^2\rangle\vert_{\rm scatt} = -\Lambda\operatorname{Tr}(p^2[x,[x,\rho]]) = -\Lambda\langle[[p^2,x],x]\rangle$. With $[p^2,x] = -2i\hbar p$ and $[-2i\hbar p,x] = -2\hbar^2$, this is $+2\hbar^2\Lambda$. The same term leaves $\langle x^2\rangle$ unchanged, so $dE/dt = \hbar^2\Lambda/m$. In phonons, $\Gamma_{\rm heat} = \hbar\Lambda/(m\Omega) = 2\Lambda x_{\rm zpf}^2$:

$$
\Gamma_{\rm heat} = 2\times4.3\times10^{27}\times(2.86\times10^{-12})^2 = 7.1\times10^{4}\ \text{s}^{-1}.
$$

The particle completes $\Omega/\Gamma_{\rm heat} = 27$ radians of oscillation, about four cycles, per phonon absorbed. Ground-state cooling needs a cooling rate exceeding this; and since $\Gamma_{\rm heat}\propto p$, each decade of pressure buys a decade of coherence, until photon recoil from the trapping light takes over.

**(c)** $\Delta x = 100$ nm is $10^{4}$ times the gas wavelength: the short-wavelength (saturated) regime. One collision localises the particle, so the requirement is fewer than about one collision per second: $n\pi a^2\bar v<1\ \text{s}^{-1}$ with $\bar v = \sqrt{8k_BT/\pi m_{\rm gas}} = 468$ m/s, giving $n<1.3\times10^{11}\ \text{m}^{-3}$, or $p = nk_BT<5.5\times10^{-10}$ Pa $=5.5\times10^{-12}$ mbar. This is extreme-high vacuum, attainable in cryogenic chambers. Using $\Lambda\Delta x^2$ here would give a rate of $2\times10^{8}\ \text{s}^{-1}$ at this pressure, wrong by eight orders of magnitude.

**(d)** $K = (\varepsilon-1)/(\varepsilon+2) = 0.268$. At 300 K, $k_BT/\hbar c = 1.31\times10^{5}\ \text{m}^{-1}$ and

$$
\Lambda_{\rm photon} = \frac{8!\,8\,\zeta(9)}{9\pi}\,c\,a^6K^2\Big(\frac{k_BT}{\hbar c}\Big)^{9} = 3.7\times10^{14}\ \text{m}^{-2}\,\text{s}^{-1}.
$$

Validity: the dominant photons have $ka\approx8(k_BT/\hbar c)a = 0.07\ll1$, and $\Delta x = 100$ nm is far below the thermal wavelength of 48 $\mu$m, so the long-wavelength quadratic law applies. The rate is $\Lambda\Delta x^2 = 3.7\ \text{s}^{-1}$: room-temperature walls alone destroy the superposition in a quarter of a second, whatever the vacuum. Because of the $T^9$ law, walls at 77 K give $\Lambda = 1.8\times10^{9}$ and a rate of $2\times10^{-5}\ \text{s}^{-1}$. The apparatus must be cryogenic. (The particle's own thermal emission, if it is hot from absorbing trap light, is a further channel of the same kind and is usually the more serious one. The static value $\varepsilon = 2.1$ is also only a rough guide in the infrared, where silica absorbs.)

---

## Problem 7 ★★ Null results and waiting times

**(a)** With no drive, $H_{\rm eff} = -\tfrac{i\hbar}{2}\Gamma\lvert e\rangle\langle e\rvert$ in the rotating frame, so the unnormalised no-click state is $\lvert\tilde\psi(t)\rangle = e^{-iH_{\rm eff}t/\hbar}\lvert\psi(0)\rangle = a\lvert g\rangle+be^{-\Gamma t/2}\lvert e\rangle$. Its squared norm is the probability that no click has occurred:

$$
P_0(t) = \lvert a\rvert^2+\lvert b\rvert^2e^{-\Gamma t},
$$

and normalising gives (4.3). $P_0(\infty) = \lvert a\rvert^2$: with that probability the atom "was" in the ground state and never emits. The conditional state tends to $\lvert g\rangle$ continuously, with no jump.

**(b)** Click branch: the state after a click is $\lvert g\rangle$, with total weight $1-P_0(t)$, contributing nothing to $\rho_{ee}$ or $\rho_{ge}$. No-click branch, weight $P_0$: $\rho_{ee}^{\rm cond} = \lvert b\rvert^2e^{-\Gamma t}/P_0$ and $\rho_{ge}^{\rm cond} = ab^*e^{-\Gamma t/2}/P_0$. Weighted sum: $\rho_{ee} = \lvert b\rvert^2e^{-\Gamma t}$, $\rho_{ge} = ab^*e^{-\Gamma t/2}$, which is the solution of $\dot\rho = \Gamma\mathcal D[\sigma_-]\rho$ (equations 3.10 and 3.11 with $T_1 = 1/\Gamma$, $T_2 = 2/\Gamma$).

**(c)** $H_{\rm eff}/\hbar = \tfrac12\Omega(\lvert e\rangle\langle g\rvert+\lvert g\rangle\langle e\rvert)-\tfrac{i}{2}\Gamma\lvert e\rangle\langle e\rvert$. For $\lvert\tilde\psi\rangle = c_g\lvert g\rangle+c_e\lvert e\rangle$:

$$
i\dot c_g = \tfrac12\Omega c_e,\qquad i\dot c_e = \tfrac12\Omega c_g-\tfrac{i}{2}\Gamma c_e\quad\Longrightarrow\quad\ddot c_e+\tfrac12\Gamma\dot c_e+\tfrac14\Omega^2c_e = 0 .
$$

After a click $c_g = 1$, $c_e = 0$, $\dot c_e = -\tfrac{i}{2}\Omega$. The solution is $c_e(\tau) = -\tfrac{i\Omega}{2\mu}e^{-\Gamma\tau/4}\sin\mu\tau$ with $\mu^2 = \tfrac14\Omega^2-\tfrac1{16}\Gamma^2$. The no-click probability obeys $\tfrac{d}{d\tau}\langle\tilde\psi\vert\tilde\psi\rangle = -\Gamma\lvert c_e\rvert^2$ (from the anti-Hermitian part of $H_{\rm eff}$), so the density of the next click is $w(\tau) = \Gamma\lvert c_e(\tau)\rvert^2$, the stated result.

Normalisation: $\int_0^\infty e^{-\Gamma\tau/2}\sin^2\mu\tau\,d\tau = \tfrac12\big[\tfrac{2}{\Gamma}-\tfrac{\Gamma/2}{\Gamma^2/4+4\mu^2}\big]$, and $\Gamma^2/4+4\mu^2 = \Omega^2$, so the integral is $\tfrac{4\Omega^2-\Gamma^2}{4\Gamma\Omega^2} = \tfrac{4\mu^2}{\Gamma\Omega^2}$. Multiplying by $\Gamma\Omega^2/4\mu^2$ gives 1: the next photon always comes.

**(d)** The steady-state emission rate is $\Gamma\rho_{ee} = \Gamma\Omega^2/(\Gamma^2+2\Omega^2)$ on resonance. Emission is a renewal process (the atom is reset to $\lvert g\rangle$ each time), so the mean waiting time must be its inverse: $\bar\tau = (\Gamma^2+2\Omega^2)/(\Gamma\Omega^2) = 19/(9\Gamma) = 2.11/\Gamma$ for $\Omega = 3\Gamma$. Numerical integration of $\tau w(\tau)$ with $\mu = 1.479\,\Gamma$ gives $2.111/\Gamma$, and script 02 finds $2.09/\Gamma$ from 1900 simulated jumps. Antibunching is $w(0) = 0$, with $w\propto\tau^2$ at short delay: having just emitted, the atom is in the ground state and must be re-excited before it can emit again. A classical light field cannot have fewer coincidences at zero delay than at long delay.

---

## Problem 8 ★★ Unambiguous discrimination of two polarisations

$s = \lvert\langle H\vert\psi_2\rangle\rvert = 1/\sqrt2 = 0.707$.

**(a)** Outcome $V$ is impossible for $\lvert\psi_1\rangle = \lvert H\rangle$, so $V$ certifies $\lvert\psi_2\rangle$. Outcome $H$ occurs for both states and certifies nothing. The probability of a conclusive result is $\tfrac12\times0+\tfrac12\times\lvert\langle V\vert\psi_2\rangle\rvert^2 = \tfrac12(1-s^2) = 0.25$, and $\lvert\psi_1\rangle$ is never identified. Measuring instead in the basis containing $\lvert\psi_2\rangle$ identifies only $\lvert\psi_1\rangle$, again with probability 0.25. No projective measurement in two dimensions can do both: its two outcomes would have to be orthogonal to $\lvert\psi_2\rangle$ and to $\lvert\psi_1\rangle$ respectively, and those two directions are not orthogonal to each other.

**(b)** $E_1+E_2 = c\,(\lvert\psi_2^\perp\rangle\langle\psi_2^\perp\rvert+\lvert\psi_1^\perp\rangle\langle\psi_1^\perp\rvert)$. In two dimensions $\lvert\langle\psi_1^\perp\vert\psi_2^\perp\rangle\rvert = \lvert\langle\psi_1\vert\psi_2\rangle\rvert = s$. The sum of two rank-one projectors with overlap $s$ has eigenvalues $1\pm s$ (eigenvectors: the normalised sum and difference of the two vectors, with phases chosen to make the overlap real). So $E_?$ has eigenvalues $1-c(1\pm s)$, and $E_?\ge0$ requires $c\le1/(1+s)$.

**(c)** $p(1\vert\psi_2) = c\lvert\langle\psi_2^\perp\vert\psi_2\rangle\rvert^2 = 0$ and $p(2\vert\psi_1) = 0$: no errors. $p(1\vert\psi_1) = c\lvert\langle\psi_2^\perp\vert\psi_1\rangle\rvert^2 = c(1-s^2)$, and likewise $p(2\vert\psi_2)$. With $c = 1/(1+s)$: $p_{\rm success} = (1-s^2)/(1+s) = 1-s$. Here $1-s = 0.293$, against 0.25 for the projective strategy, and both states are now identifiable. (At the optimum $E_?$ has a zero eigenvalue: it is proportional to the projector on the state "between" $\lvert\psi_1\rangle$ and $\lvert\psi_2\rangle$. Realising the POVM needs a third orthogonal mode, for example a second spatial path for the photon: the Naimark extension.)

**(d)** $\tfrac12(1-\sqrt{1-s^2}) = \tfrac12(1-0.707) = 0.146$. The minimum-error measurement always answers and is right 85.4% of the time, but never certain. The unambiguous measurement is certain when it answers, which is 29.3% of the time. They optimise different figures of merit; neither violates the other's bound. Both are limited by the same fact, that non-orthogonal states cannot be perfectly distinguished, which is what makes quantum key distribution with such states possible.

---

## Problem 9 ★★ NMR relaxation in a sandstone

The gradient-diffusion rate is $D(\gamma_pGT_E)^2/12 = 2.3\times10^{-9}\times(2.675\times10^{8}\times0.17\times1.2\times10^{-3})^2/12 = 0.571\ \text{s}^{-1}$, and the bulk rate is $1/T_{2B} = 0.40\ \text{s}^{-1}$.

**(a)**

| Radius | Bulk | Surface $3\rho_2/a$ | Diffusion | Total | $T_2$ |
|---|---|---|---|---|---|
| 0.5 $\mu$m | $0.40\ \text{s}^{-1}$ | $60\ \text{s}^{-1}$ | $0.57\ \text{s}^{-1}$ | $61.0\ \text{s}^{-1}$ | 16.4 ms |
| 20 $\mu$m | $0.40\ \text{s}^{-1}$ | $1.5\ \text{s}^{-1}$ | $0.57\ \text{s}^{-1}$ | $2.47\ \text{s}^{-1}$ | 405 ms |

Small pores are entirely surface-dominated; in large pores the other two terms together are comparable with the surface term and must be corrected for before reading a pore size from $T_2$.

**(b)** $\rho_2a/D = 0.0022$ and $0.087$: fast diffusion in both (the first correction to the surface rate is the factor $1-\rho_2a/5D$, that is 0.04% and 1.7%). Equivalently, the time to diffuse across the pore, $a^2/D = 0.1$ ms and 0.17 s, is short compared with the surface relaxation time $a/3\rho_2 = 17$ ms and 0.67 s. During $T_2 = 0.4$ s a molecule in the larger pore diffuses $\sqrt{6DT_2} = 75\ \mu$m, several pore radii. If the pores are connected through throats, a molecule samples several pores before relaxing and the measured $T_2$ reflects an average surface-to-volume ratio over that neighbourhood, not a single pore. The $T_2$ distribution is a distribution of $S/V$ over diffusion-length-sized regions; it equals a pore-size distribution only when pores are weakly coupled, and it measures pore bodies, not the throats that control permeability.

**(c)** The term scales as $DT_E^2$:

| $T_E$ | Water ($D = 2.3\times10^{-9}$) | Gas ($D = 10^{-7}$) |
|---|---|---|
| 0.6 ms | $0.14\ \text{s}^{-1}$ | $6.2\ \text{s}^{-1}$ |
| 1.2 ms | $0.57\ \text{s}^{-1}$ | $24.8\ \text{s}^{-1}$ |
| 2.4 ms | $2.3\ \text{s}^{-1}$ | $99\ \text{s}^{-1}$ |

For gas the diffusion term dominates everything else (gas does not wet the grains, so its surface term is small): its apparent $T_2$ is about 160 ms, 40 ms and 10 ms at the three spacings. A gas signal therefore moves by a factor of four in $T_2$ when $T_E$ is doubled, while water in small and medium pores hardly moves. Subtracting or comparing the two logs isolates the gas. This is the "shifted-spectrum" method, a deliberate use of a dephasing mechanism as a contrast agent.

**(d)** Surface term only, $a = 3\rho_2T_2$: sandstone $3\times10\ \mu\text{m/s}\times33$ ms $=0.99\ \mu$m; carbonate $3\times3\ \mu\text{m/s}\times92$ ms $=0.83\ \mu$m. The two cutoffs, which differ by a factor of three in time, correspond to nearly the same pore size, about a micrometre. That is what one expects if the physical boundary between capillary-bound and movable water is set by pore geometry and the difference between lithologies is mostly the surface relaxivity (fewer paramagnetic sites on carbonate surfaces). It also shows why a cutoff calibrated in one formation should not be carried to another without checking $\rho_2$.

---

## Problem 10 ★★ $1/f$ flux noise and the echo in a tunable transmon

**(a)** By the conversion of Problem 4(d), the two-sided flux spectrum is $\bar S_\Phi(\omega) = \tfrac12S_\Phi^{(1)}(f) = A_\Phi/2f = \pi A_\Phi/\lvert\omega\rvert$. Frequency noise is $\delta\omega_\parallel = (\partial\omega_q/\partial\Phi)\,\delta\Phi$, so $\bar S_\parallel(\omega) = (\partial\omega_q/\partial\Phi)^2\pi A_\Phi/\lvert\omega\rvert = A/\lvert\omega\rvert$ with

$$
A = \pi\,\big(2\pi\times2.0\times10^{9}\times10^{-6}\ \text{s}^{-1}\big)^2 = \pi\,(1.257\times10^{4})^2 = 4.96\times10^{8}\ \text{rad}^2\,\text{s}^{-2}.
$$

**(b)** With $\lvert Y_t\rvert^2 = 16\sin^4(\omega t/4)/\omega^2$ and an even integrand,

$$
\chi_\phi(t) = \frac12\cdot2\int_0^\infty\frac{d\omega}{2\pi}\,\frac{A}{\omega}\,\frac{16\sin^4(\omega t/4)}{\omega^2} = \frac{A}{2\pi}\,t^2\int_0^\infty\frac{\sin^4v}{v^3}\,dv = \frac{A\ln2}{2\pi}\,t^2 ,
$$

after substituting $v = \omega t/4$ ($16\,d\omega/\omega^3 = t^2\,dv/v^3$). The integral converges at both ends: the echo filter removes the low-frequency divergence. So $\lvert\rho_{01}\rvert\propto e^{-(t/T_{2E})^2}$ with

$$
T_{2E} = \sqrt{\frac{2\pi}{A\ln2}} = \sqrt{\frac{6.283}{4.96\times10^{8}\times0.693}} = 1.35\times10^{-4}\ \text{s} = 135\ \mu\text{s}.
$$

Equivalently $1/T_{2E} = (\partial\omega_q/\partial\Phi)\sqrt{A_\Phi\ln2/2}$: the echo dephasing rate is linear in the sensitivity and in the noise *amplitude*.

**(c)** For free evolution $\lvert Y_t\rvert^2 = 4\sin^2(\omega t/2)/\omega^2 = 2(1-\cos\omega t)/\omega^2$. With $u = \omega t$ and $\epsilon = \omega_{\rm ir}t\ll1$:

$$
\chi_\phi = \frac{A}{2\pi}\,t^2\cdot2\int_\epsilon^\infty\frac{1-\cos u}{u^3}\,du .
$$

Integrating by parts twice, $\int_\epsilon^\infty\frac{1-\cos u}{u^3}du = \frac{1-\cos\epsilon}{2\epsilon^2}+\frac{\sin\epsilon}{2\epsilon}-\frac12\operatorname{Ci}(\epsilon)\to\frac14+\frac12-\frac12(\gamma_E+\ln\epsilon)$, using the cosine integral $\operatorname{Ci}(\epsilon)\approx\gamma_E+\ln\epsilon$. Hence $\chi_\phi\approx\frac{At^2}{2\pi}\big[\ln\frac{1}{\omega_{\rm ir}t}+\frac32-\gamma_E\big]$. (A numerical check at $\epsilon = 6.3\times10^{-8}$ gives 17.5056 for the bracket against 17.5056 from the formula.)

The bracket depends only logarithmically on $t$. With $\omega_{\rm ir} = 2\pi/1000\ \text{s}^{-1}$ and $t$ of a few tens of microseconds it is about 16.5; solving $\chi_\phi(T_2^*) = 1$ self-consistently gives $T_2^* = \sqrt{2\pi/(16.5A)} = 28\ \mu$s. The echo improves the coherence time by $T_{2E}/T_2^* = \sqrt{16.5/\ln2}\approx4.9$. The factor is modest, and only logarithmically sensitive to how long the experiment runs: $1/f$ noise has as much power per decade at the frequencies the echo passes as at those it removes.

**(d)** The Lindblad equation requires a bath correlation time short compared with the decay time, and gives $1/T_\phi = \tfrac12\bar S_\parallel(0)$. Here $\bar S_\parallel(0)$ is infinite and the correlation time is longer than the experiment. The decay is Gaussian, not exponential; it has no rate; it depends on the pulse sequence and even on the total averaging time. It is described by (7.9), not by (3.8). At the sweet spot $\partial\omega_q/\partial\Phi = 0$, so the qubit is insensitive to flux noise to first order and only the much smaller second-order term $\tfrac12(\partial^2\omega_q/\partial\Phi^2)\delta\Phi^2$ remains. The same idea (operate where the transition frequency is stationary with respect to the noisy parameter) is the "clock transition" of trapped ions and the reason the transmon was designed to be exponentially insensitive to charge.

---

## Problem 11 ★★★ Thermal decoherence of a cat state (analytic and computational)

**(a)** $\partial_t\chi = \operatorname{Tr}[D(\xi)\,\mathcal L\rho] = \operatorname{Tr}[\rho\,\mathcal L^\dagger D]$, with $\mathcal L^\dagger = \kappa(\bar n+1)\mathcal D^\dagger[a]+\kappa\bar n\mathcal D^\dagger[a^\dagger]$ and $\mathcal D^\dagger[L]O = L^\dagger OL-\tfrac12\{L^\dagger L,O\}$. Using the commutators,

$$
\mathcal D^\dagger[a]D = \tfrac12a^\dagger[D,a]+\tfrac12[a^\dagger,D]a = -\tfrac12\xi\,a^\dagger D+\tfrac12\xi^*Da,\qquad
\mathcal D^\dagger[a^\dagger]D = \tfrac12a[D,a^\dagger]+\tfrac12[a,D]a^\dagger = -\tfrac12\xi^*aD+\tfrac12\xi\,Da^\dagger .
$$

To express these through derivatives, treat $\xi$ and $\xi^*$ as independent and use the two disentangled forms $D = e^{\xi a^\dagger}e^{-\xi^*a}e^{-\lvert\xi\rvert^2/2} = e^{-\xi^*a}e^{\xi a^\dagger}e^{+\lvert\xi\rvert^2/2}$ (Module 04, equation 5.5):

$$
a^\dagger D = \big(\partial_\xi+\tfrac12\xi^*\big)D,\quad Da^\dagger = \big(\partial_\xi-\tfrac12\xi^*\big)D,\quad
Da = -\big(\partial_{\xi^*}+\tfrac12\xi\big)D,\quad aD = -\big(\partial_{\xi^*}-\tfrac12\xi\big)D .
$$

Then $\mathcal D^\dagger[a]D = -\tfrac12(\xi\partial_\xi+\xi^*\partial_{\xi^*})D-\tfrac12\lvert\xi\rvert^2D$ and $\mathcal D^\dagger[a^\dagger]D = +\tfrac12(\xi\partial_\xi+\xi^*\partial_{\xi^*})D-\tfrac12\lvert\xi\rvert^2D$. Weighting by $\kappa(\bar n+1)$ and $\kappa\bar n$ and taking the expectation value gives the stated equation: the first-order terms combine with weight $(\bar n+1)-\bar n = 1$ and the $\lvert\xi\rvert^2$ terms with weight $2\bar n+1$.

Solution by characteristics. The operator $\xi\partial_\xi+\xi^*\partial_{\xi^*}$ generates dilations, so try $\chi = \chi_0(\xi e^{-\kappa t/2})\,g(\xi,t)$. The first factor satisfies $\partial_t\chi_0(\xi e^{-\kappa t/2}) = -\tfrac\kappa2(\xi\partial_\xi+\xi^*\partial_{\xi^*})\chi_0(\xi e^{-\kappa t/2})$. With $g = \exp[-(\bar n+\tfrac12)u\lvert\xi\rvert^2]$, $u = 1-e^{-\kappa t}$: $\partial_tg = -(\bar n+\tfrac12)\kappa e^{-\kappa t}\lvert\xi\rvert^2g$, while $-\tfrac\kappa2(\xi\partial_\xi+\xi^*\partial_{\xi^*})g-\kappa(\bar n+\tfrac12)\lvert\xi\rvert^2g = \kappa(\bar n+\tfrac12)\lvert\xi\rvert^2(u-1)g$, and $u-1 = -e^{-\kappa t}$. The two agree, and $g(\xi,0) = 1$.

In words: damping contracts the characteristic function's argument (the state shrinks towards the origin) and multiplies it by a Gaussian (thermal and vacuum noise are added).

**(b)** $D(\xi)\lvert\alpha\rangle = e^{(\xi\alpha^*-\xi^*\alpha)/2}\lvert\alpha+\xi\rangle$ and $\langle\beta\vert\gamma\rangle = \exp(-\tfrac12\lvert\beta\rvert^2-\tfrac12\lvert\gamma\rvert^2+\beta^*\gamma)$, so

$$
\operatorname{Tr}\big[\lvert\alpha\rangle\langle-\alpha\rvert D(\xi)\big] = \langle-\alpha\rvert D(\xi)\lvert\alpha\rangle = \exp\!\Big[\tfrac12(\xi\alpha^*-\xi^*\alpha)-\tfrac12\lvert\alpha\rvert^2-\tfrac12\lvert\alpha+\xi\rvert^2-\alpha^*(\alpha+\xi)\Big] = e^{-\frac12\lvert\xi+2\alpha\rvert^2},
$$

on expanding: the exponent is $-2\lvert\alpha\rvert^2-\tfrac12\lvert\xi\rvert^2-\alpha^*\xi-\alpha\xi^*$.

Parity: the Wigner function is the Fourier transform of $\chi$, $W(\beta) = \pi^{-2}\int\chi(\xi)e^{\beta\xi^*-\beta^*\xi}d^2\xi$ in the normalisation $\int W\,d^2\beta = 1$, and $W(0) = \tfrac2\pi\operatorname{Tr}(\rho\,\Pi)$ (Module 04, equation 8.6, where $W$ is normalised per unit $dx\,dp = 2\hbar\,d^2\beta$). Hence $\operatorname{Tr}(O\,\Pi) = \tfrac{1}{2\pi}\int\chi_O\,d^2\xi$ for any operator, by linearity. Check: the vacuum has $\chi = e^{-\lvert\xi\rvert^2/2}$, integral $2\pi$, parity 1.

For the coherence operator $C = \lvert\alpha\rangle\langle-\alpha\rvert$ at time $t$, with $\eta = e^{-\kappa t}$:

$$
F(t) = \frac{1}{2\pi}\int d^2\xi\;\exp\!\Big[-\tfrac12\eta\,\big\lvert\xi+2\alpha\eta^{-1/2}\big\rvert^2-(\bar n+\tfrac12)u\,\lvert\xi\rvert^2\Big].
$$

The Gaussian integral $\int e^{-A\lvert\xi+b\rvert^2-c\lvert\xi\rvert^2}d^2\xi = \tfrac{\pi}{A+c}\exp[-\tfrac{Ac}{A+c}\lvert b\rvert^2]$ with $A = \eta/2$, $\lvert b\rvert^2 = 4\lvert\alpha\rvert^2/\eta$, $c = (\bar n+\tfrac12)u$ has $A+c = \tfrac12(1+2\bar nu)$ and $A\lvert b\rvert^2 = 2\lvert\alpha\rvert^2$:

$$
F(t) = \frac{1}{1+2\bar nu}\exp\!\Big[-\frac{(2\bar n+1)\,2\lvert\alpha\rvert^2u}{1+2\bar nu}\Big],
$$

with $F(0) = 1$. With $D^2 = 4\lvert\alpha\rvert^2$ this is (3.16). The Hermitian conjugate term gives the same, so the interference contribution to the parity of $\lvert{\rm cat}_\pm\rangle$ is $\pm2F/\mathcal N_\pm^2$. For small $t$, $u\approx\kappa t$ and $-\ln F\approx2\bar n\kappa t+(2\bar n+1)\tfrac12D^2\kappa t$, so $1/T_D = \tfrac12\kappa[D^2(1+2\bar n)+4\bar n]$.

**(c)** Both come from parity flips. From the adjoint equation, $\tfrac{d}{dt}\langle\Pi\rangle = -2\kappa(\bar n+1)\langle\Pi\,a^\dagger a\rangle-2\kappa\bar n\langle\Pi\,aa^\dagger\rangle$, because $a^\dagger\Pi a = -\Pi a^\dagger a$: each emitted or absorbed photon reverses the parity, and the parity decays at twice the jump rate. For the coherence term, $\langle-\alpha\rvert\Pi = \langle\alpha\rvert$, so the relevant jump rates are those of the coherent state $\lvert\alpha\rangle$: emission at $\kappa(\bar n+1)\lvert\alpha\rvert^2$ and absorption at $\kappa\bar n(\lvert\alpha\rvert^2+1)$. Twice their sum is $\kappa[(2\bar n+1)\tfrac12D^2+2\bar n]$, the result above. The factor $1+2\bar n$ is stimulated emission into the bath plus absorption stimulated by the field: thermal photons enhance both directions of exchange. The term $4\bar n$ is the "+1" in $aa^\dagger = a^\dagger a+1$: thermal photons enter the mode at the rate $\kappa\bar n$ even when it is empty, and each one flips the parity. It is independent of the cat's size and is the same process that gives the vacuum state its finite lifetime $1/\kappa\bar n$ in Problem 5.

**(d)** *Modification.* In script 03 set `nb` by hand and raise the truncation. The steady state has $\langle n\rangle = \bar n$ and the transient state has thermal noise added to a coherent component of $\lvert\alpha\rvert^2\approx3$ photons, so the population falls off roughly as $[\bar n/(\bar n+1)]^n$ beyond $n\sim10$; for $\bar n = 2$ a truncation of $N = 90$ leaves a tail below $10^{-14}$. A practical test is that the results do not change when $N$ is increased by 20. Running

```python
import numpy as np, qutip as qt
N = 90; alpha = np.sqrt(11.8) / 2; kappa = 1 / 0.13
a = qt.destroy(N); parity = (1j * np.pi * a.dag() * a).expm()
t = np.linspace(0, 0.05, 51)
for nb in (0.5, 2.0):
    P = []
    for sign in (+1, -1):
        psi = (qt.coherent(N, alpha) + sign * qt.coherent(N, -alpha)).unit()
        r = qt.mesolve(0 * a, psi, t, [np.sqrt(kappa * (nb + 1)) * a, np.sqrt(kappa * nb) * a.dag()],
                       e_ops=[parity], options={"atol": 1e-12, "rtol": 1e-10, "nsteps": 50000})
        P.append(r.expect[0])
    Np2, Nm2 = 2 * (1 + np.exp(-2 * alpha**2)), 2 * (1 - np.exp(-2 * alpha**2))
    F = 0.5 * (Np2 * P[0] - Nm2 * P[1]); F /= F[0]
    u = 1 - np.exp(-kappa * t)
    F_exact = np.exp(-(2 * nb + 1) * 2 * alpha**2 * u / (1 + 2 * nb * u)) / (1 + 2 * nb * u)
    print(nb, abs(F - F_exact).max(), 2 / (kappa * (4 * alpha**2 * (1 + 2 * nb) + 4 * nb)))
```

gives agreement with (3.16) to $3\times10^{-10}$ in both cases and

| $\bar n$ | $T_D$ from (3.16) |
|---|---|
| 0 | 22.0 ms |
| 0.049 | 19.8 ms |
| 0.5 | 10.2 ms |
| 2 | 3.9 ms |

*Positivity of $W$.* Write the solution of (a) in terms of $\xi' = \sqrt\eta\,\xi$: $\chi(\xi,t) = \chi_0(\xi')\exp[-(\bar n+\tfrac12)\tfrac{1-\eta}{\eta}\lvert\xi'\rvert^2]$. The Husimi $Q$ function of the initial state, $Q(\beta) = \langle\beta\rvert\rho_0\lvert\beta\rangle/\pi\ge0$, has characteristic function $\chi_0(\xi')e^{-\lvert\xi'\rvert^2/2}$ (it is the Wigner function smoothed by a vacuum-sized Gaussian). So whenever

$$
\big(\bar n+\tfrac12\big)\frac{1-\eta}{\eta}\ \ge\ \tfrac12\quad\Longleftrightarrow\quad\eta\le\frac{2\bar n+1}{2\bar n+2}\quad\Longleftrightarrow\quad t\ \ge\ T_c\ln\frac{2+2\bar n}{1+2\bar n},
$$

$\chi(\xi,t)$ is the characteristic function of $Q$ times a further Gaussian (or 1), and its Fourier transform is $Q$ convolved with a Gaussian and rescaled: non-negative for every initial state. At $\bar n = 0$ this is $t = T_c\ln2$: **no Wigner negativity survives the loss of half the energy.** For the Paris parameters the times are 90.1 ms ($\bar n = 0$) and 84.2 ms ($\bar n = 0.049$); script 03 confirms that the minimum of $W$ is negative 6 ms before and non-negative (to $10^{-7}$) 2 ms after. For $\bar n = 0.5$ and 2 the times are 52.7 ms and 23.7 ms. Note that this time does not depend on the size of the cat, whereas $T_D$ does: for large $D$ the negativity is exponentially small long before it vanishes exactly.

---

## Problem 12 ★★★ Continuous measurement of a driven qubit (computational)

**(a)** The derivation of (5.3) in Section 5.3 started from the measurement operator $M\propto\exp(4kX\Delta y-2kX^2\Delta t)$ for one interval. For $X = \sigma_z$, $X^2 = \mathbb 1$ and the second term is a number that cancels on normalisation, leaving $e^{4k\sigma_z\Delta y}$. Applying this operator exactly and normalising is therefore the measurement of which (5.3) is the first-order expansion; alternating it with the Hamiltonian step is a first-order splitting with error $O(\Delta t^2)$ per step. Because each step maps a state vector to a state vector, purity is preserved identically and positivity cannot be lost, which a direct Euler step of (5.3) does not guarantee.

```python
import numpy as np

def simulate(c0, c1, Omega, k, dt, n_steps, rng, record=False):
    """c0, c1: amplitude arrays of |0>, |1>, one entry per trajectory."""
    cs, sn = np.cos(Omega * dt / 2), np.sin(Omega * dt / 2)
    zs = np.empty((n_steps + 1, c0.size)) if record else None
    if record: zs[0] = abs(c0)**2 - abs(c1)**2
    for n in range(n_steps):
        c0, c1 = cs * c0 - 1j * sn * c1, cs * c1 - 1j * sn * c0          # exp(-i Omega sigma_x dt/2)
        z = abs(c0)**2 - abs(c1)**2
        dy = z * dt + rng.normal(size=c0.size) * np.sqrt(dt / (8 * k))   # record increment
        c0, c1 = c0 * np.exp(4 * k * dy), c1 * np.exp(-4 * k * dy)       # measurement update
        norm = np.sqrt(abs(c0)**2 + abs(c1)**2)
        c0, c1 = c0 / norm, c1 / norm
        if record: zs[n + 1] = abs(c0)**2 - abs(c1)**2
    return c0, c1, zs
```

**(b)** With `rng = np.random.default_rng(12)`, $k = 1$, $\Delta t = 0.002$, 2500 steps and 4000 trajectories starting from $(\sqrt{0.7},\sqrt{0.3})$: every trajectory ends with $\lvert r_z\rvert = 1.000$, and the fraction ending at $r_z = +1$ is $0.700$ (expected statistical error $\pm0.007$).

Analytically, from (5.3) with $H = 0$, $X = \sigma_z$ and $z = \langle\sigma_z\rangle$:

$$
dz = \operatorname{Tr}(\sigma_z\,d\rho) = \sqrt{2k}\,\operatorname{Tr}\big[\sigma_z(\sigma_z\rho+\rho\sigma_z-2z\rho)\big]\,dW = 2\sqrt{2k}\,(1-z^2)\,dW ,
$$

the double-commutator term contributing nothing because it has no diagonal elements. There is no drift: $z$ is a martingale, $\mathbb E[z(t)] = z(0) = 0.4$. The noise vanishes only at $z = \pm1$, which are absorbing, so every trajectory ends at one of them, and if $P_+$ is the probability of ending at $+1$ then $P_+-(1-P_+) = 0.4$, $P_+ = 0.7 = \lvert\langle 0\vert\psi\rangle\rvert^2$. The Born rule for the final outcome of a continuous measurement follows from the Born rule applied to each infinitesimal step. (It is not derived from nothing: the rule was used for the statistics of $\Delta y$.)

**(c)** Averaging (5.3) over $dW$ gives $\dot\rho = -\tfrac{i}{2}\Omega[\sigma_x,\rho]-k[\sigma_z,[\sigma_z,\rho]]$. The Hamiltonian rotates the Bloch vector about $x$: $\dot r_y = -\Omega r_z$, $\dot r_z = \Omega r_y$. The double commutator multiplies off-diagonal elements by $-4k$ (since $[\sigma_z,[\sigma_z,\lvert 0\rangle\langle 1\rvert]] = 4\lvert 0\rangle\langle 1\rvert$), so $\dot r_y = -\Omega r_z-4kr_y$. Differentiating, $\ddot r_z = \Omega\dot r_y = -\Omega^2r_z-4k\dot r_z$. For $r_z(0) = 1$, $\dot r_z(0) = 0$ and $2k<\Omega$:

$$
r_z(t) = e^{-2kt}\Big[\cos\nu t+\frac{2k}{\nu}\sin\nu t\Big],\qquad\nu = \sqrt{\Omega^2-4k^2} .
$$

With $\Omega = 1$, $k = 0.1$, $\Delta t = 0.005$, 3000 steps, 4000 trajectories: the largest deviation of the trajectory mean from this formula over $0\le t\le15$ is 0.022, with a standard error of the mean of up to 0.012 (largest deviation 1.9 standard errors). The ensemble mean decays to zero while every individual trajectory keeps $\lvert\mathbf r\rvert = 1$.

**(d)** For $4k>2\Omega$ the equation is overdamped, with slow rate $2k-\sqrt{4k^2-\Omega^2}\approx\Omega^2/4k$. A symmetric two-state jump process with switching rate $w$ has $\langle z\rangle$ decaying at $2w$, so $w = \Omega^2/8k$ (exactly $\tfrac12(4-\sqrt{15})\,\Omega = 0.0635\,\Omega$ for $k = 2\Omega$, against $0.0625\,\Omega$ from the leading term). One trajectory of length $4000/\Omega$ with $\Delta t = 5\times10^{-4}$, counting a switch each time $r_z$ crosses from beyond $\pm0.8$ to beyond $\mp0.8$, gave 258 switches: a rate of $0.0645\,\Omega$, with a counting error of 6%. (The run takes about a minute.)

In the weak-measurement regime of (c) a trajectory is a Rabi oscillation of full amplitude whose phase diffuses: the record $dy$ is a noisy sinusoid, and averaging over the random phase gives the damped ensemble oscillation. In the Zeno regime a trajectory sits near one pole for a time of order $8k/\Omega^2$, then switches to the other within a time of order $1/k$: a random telegraph signal, quantum jumps emerging from continuous diffusive dynamics. Increasing $k$ makes the dwell time longer. The measurement does not merely reveal which state the qubit is in; it holds it there.

---

## Problem 13 ★★ Four claims to assess

**(a) Wrong as stated; right about everything except the last step.** Decoherence does make the reduced density matrix of the apparatus diagonal in the pointer basis, with Born weights, and it does select that basis. But the reduced state is an improper mixture: it comes from tracing out an environment with which the apparatus is entangled, and the global state $\sum_ic_i\lvert a_i\rangle\lvert E_i\rangle$ still contains every branch. "Is in one of the states and we do not know which" describes a proper mixture, which has the same reduced density matrix but a different global state (no entanglement with the environment). The two are distinguishable in principle by a joint measurement on apparatus and environment, however impractical. Moreover the identification of the diagonal elements with probabilities uses the Born rule, so the argument cannot be used to explain the Born rule or the occurrence of single outcomes. What must be added, or denied, at this point is what distinguishes the interpretations (Section 6.4, Module 29).

**(b) Wrong beyond $2T_1$; right in a restricted sense below it.** Refocusing pulses change the filter function $\lvert Y_t(\omega)\rvert^2$ in (7.9) and so suppress dephasing by longitudinal noise at frequencies below the pulse rate. They can raise $T_2$ from $T_2^*$ towards $2T_1$, and for slow noise (nuclear spin baths, $1/f$ noise) the gain is large: NV-centre coherence goes from milliseconds to seconds. They do nothing about energy relaxation, which is caused by transverse noise at the qubit frequency and already costs a coherence decay rate of $1/2T_1$ (3.11). The bound $T_2\le2T_1$ follows from complete positivity (Problem 3) and no control sequence on the qubit can evade it. There are further limits in practice: the noise must be slow compared with the achievable pulse rate, and pulse imperfections accumulate. To go beyond $T_1$ one must change the bath (engineer its spectrum at $\omega_q$) or encode the information redundantly and correct errors (Module 16).

**(c) Right about the local mathematics, wrong about "exactly".** The mutual coherence function of the wavefield across the array and the density matrix $\rho(x,x')$ of the grain obey the same kind of equation, with coherence decaying as $\exp[-\tfrac12D(\Delta x)]$ or $\exp[-\Lambda\Delta x^2t]$, and both result from many weak scattering events. The differences are three. First, what is averaged: for the seismic wave it is an ensemble (over sources, frequencies or realisations of the medium); a single event in the single real Earth produces a deterministic, fully coherent field, and with a good enough velocity model the "lost" coherence is recovered, which is what migration and adaptive beamforming do. For the grain, the coherence of a single system has been transferred into entanglement with the scattered molecules, and can be recovered only by acting on those molecules. Second, the medium is not changed by the wave, but the environment is changed by the grain: each molecule carries away a record. Third, the classical field has a definite value at each receiver in each realisation; attributing a definite position to the grain in each "realisation" is precisely the step that decoherence does not license (part a). The closest classical analogue of the grain is a dephasing channel produced by classical noise (Problem 4), which is locally indistinguishable from the quantum case.

**(d) Wrong in its conclusion.** The non-uniqueness is real: the same master equation is unravelled into jumps, into diffusion, or into anything in between (Sections 1.2 and 4), and the unmonitored system has no fact of the matter about which. But the freedom corresponds to a physical choice, the way the environment is measured. Once a particular measurement is made, with a photon counter for instance, the record consists of discrete clicks at definite times, and the conditional state of the system given that record follows the corresponding jump trajectory; this is verified by further measurements on the system conditioned on the record (single-ion fluorescence, single photons leaving a cavity, the conditional tomography of superconducting qubits). Jumps are therefore real as properties of the system together with a specified monitoring of its environment, not of the system alone. The claim confuses "depends on the measurement context" with "does not happen". The same structure is familiar from Module 13: the ensemble decomposition of a mixed state is not unique either, yet each decomposition is realised by a measurement on the purifying system.

---

## Problem 14 ★★ Thermal noise of a geophone

**(a)** For Ohmic damping $J(\omega) = m\gamma_0\omega$, and in the classical limit $\coth(\hbar\omega/2k_BT)\to2k_BT/\hbar\omega$, so (7.4) gives the two-sided spectrum $\bar S_\xi(\omega) = 2m\gamma_0k_BT$. A one-sided spectrum per hertz is twice the two-sided one (Problem 4d): $S_F^{(1)} = 4m\gamma_0k_BT$. The damping rate is related to $Q$ by $\gamma_0 = \omega_0/Q$, so $S_F^{(1)} = 4k_BTm\omega_0/Q$. This is Nyquist's formula $4k_BTR$ with mechanical resistance $R = m\gamma_0$.

A ground acceleration $a_g$ acts on the mass, in the frame of the case, as the inertial force $-ma_g$. A random force of spectral density $S_F^{(1)}$ is therefore indistinguishable from a ground acceleration of spectral density $S_a^{(1)} = S_F^{(1)}/m^2 = 4k_BT\omega_0/(mQ)$, white, whatever the transfer function that follows.

**(b)** $\omega_0 = 2\pi\times4.5 = 28.3\ \text{rad/s}$, $k_BT = 4.14\times10^{-21}$ J:

$$
\sqrt{S_a^{(1)}} = \sqrt{\frac{4\times4.14\times10^{-21}\times28.3}{0.011\times0.833}} = 7.1\times10^{-9}\ \text{m}\,\text{s}^{-2}/\sqrt{\text{Hz}} = 0.73\times10^{-9}\,g/\sqrt{\text{Hz}} .
$$

This is the suspension's Brownian floor; the electronic noise of the amplifier, and the Johnson noise of the coil (the same theorem again), add to it.

**(c)** Equipartition: $\tfrac12m\omega_0^2\langle x^2\rangle = \tfrac12k_BT$, so $x_{\rm th} = \sqrt{k_BT/m\omega_0^2} = 2.2\times10^{-11}$ m. Zero point: $x_{\rm zpf} = \sqrt{\hbar/2m\omega_0} = 1.3\times10^{-17}$ m. The ratio is $1.7\times10^{6}$, the square root of $2\bar n+1$ with $\bar n\approx k_BT/\hbar\omega_0 = 1.4\times10^{12}$. $\bar n = 1$ when $e^{\hbar\omega_0/k_BT} = 2$: $T = \hbar\omega_0/(k_B\ln2) = 3.1\times10^{-10}$ K. Mechanical seismometry is classical by twelve orders of magnitude.

**(d)** The integral of the displacement spectrum over all frequencies is fixed by equipartition, but its shape is not. The displacement noise is the white force noise filtered by the mechanical response $\lvert\chi(\omega)\rvert^2$, which for high $Q$ is a narrow peak of width $\omega_0/Q$ at resonance. Raising $Q$ concentrates the fixed total into that peak and lowers the noise everywhere else in proportion to $1/Q$: the force noise itself, $4k_BTm\omega_0/Q$, falls. Signals away from the resonance, or in a band where the peak is removed by feedback, are then measured against a lower floor. This is the design principle of low-noise suspensions, from broadband seismometers to gravitational-wave detectors: dissipation is where the noise enters, so put as little dissipation as possible in the mode.

In the quantum form $\bar S = \hbar\chi''\coth(\hbar\omega/2k_BT)$ the factor $\coth$ never falls below 1: at $T\to0$ there remains $\bar S = \hbar\lvert\chi''(\omega)\rvert$, the zero-point fluctuation, tied to the dissipation that is present. Lowering the dissipation lowers $\chi''$ away from resonance but not the integrated zero-point variance $x_{\rm zpf}^2$, which depends only on $m$ and $\omega_0$. That floor, together with the back-action of whatever reads out the position (Section 5.3), is the standard quantum limit of Module 17.
