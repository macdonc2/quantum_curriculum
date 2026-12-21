# Module 13 solutions: Density matrices and entanglement

Equation numbers refer to the [module notes](README.md); problem statements and constants are in [problems.md](problems.md). Numerical answers were computed in Python with the CODATA 2022 constants in `scipy.constants`.

---

## Problem 1 ★ One state, two descriptions

**(a)** With $\lvert0\rangle\langle0\rvert=\begin{pmatrix}1&0\\0&0\end{pmatrix}$ and $\lvert+\rangle\langle+\rvert=\tfrac12\begin{pmatrix}1&1\\1&1\end{pmatrix}$, equation (1.1) gives

$$
\rho=\frac12\begin{pmatrix}1&0\\0&0\end{pmatrix}+\frac14\begin{pmatrix}1&1\\1&1\end{pmatrix}=\frac14\begin{pmatrix}3&1\\1&1\end{pmatrix}.
$$

The Bloch vector is $\mathbf r=(\operatorname{Tr}\rho X,\operatorname{Tr}\rho Y,\operatorname{Tr}\rho Z)=(\tfrac12,0,\tfrac12)$: the average of the Bloch vectors $(0,0,1)$ and $(1,0,0)$ of the two members, as it must be. Its length is $r=1/\sqrt2$. From (1.6),

$$
\lambda_\pm=\tfrac12\bigl(1\pm\tfrac{1}{\sqrt2}\bigr)=0.8536,\ 0.1464,\qquad \operatorname{Tr}\rho^2=\tfrac12(1+r^2)=\tfrac34 .
$$

(Check: the sum of squared matrix elements is $(9+1+1+1)/16=\tfrac34$.) The entropy is $S=h(0.8536)=0.4165$ nat $=0.6009$ bit. It is less than the 1 bit of classical uncertainty about which state was emitted, because the two states are not orthogonal and so are not fully distinguishable.

**(b)** The spectral decomposition is an ensemble of orthogonal states. The eigenvectors of $\rho$ have Bloch vectors $\pm\mathbf r/r=\pm(1,0,1)/\sqrt2$, at polar angle $45^\circ$ in the $x$–$z$ plane, so by (8.1) of Module 02

$$
\lvert e_+\rangle=\cos\tfrac{\pi}{8}\lvert0\rangle+\sin\tfrac{\pi}{8}\lvert1\rangle\ \ (\text{probability }0.8536),\qquad
\lvert e_-\rangle=-\sin\tfrac{\pi}{8}\lvert0\rangle+\cos\tfrac{\pi}{8}\lvert1\rangle\ \ (\text{probability }0.1464).
$$

Note $\cos^2(\pi/8)=0.8536$: $\lvert e_+\rangle$ lies "halfway" between $\lvert0\rangle$ and $\lvert+\rangle$.

**(c)** From (1.6), $p(+1\mid\hat{\mathbf n})=\tfrac12(1+\hat{\mathbf n}\cdot\mathbf r)$: for $X$, $\tfrac12(1+\tfrac12)=\tfrac34$; for $Y$, $\tfrac12$; for $(X+Z)/\sqrt2$, $\tfrac12(1+\tfrac1{\sqrt2})=0.854$.

**(d)** Every outcome probability of every measurement is $\operatorname{Tr}(P_m\rho)$, by (1.2), and the two preparations have the same $\rho$. Their measurement records are therefore statistically identical for any measurement, however many qubits are used. Only side information about the source (for example a label attached to each emission) could distinguish them.

---

## Problem 2 ★ Thermal states: a superconducting qubit and a proton in an MRI magnet

**(a)** $-H/k_BT=xZ$ with $x=h\nu/2k_BT$, so $e^{-H/k_BT}=\operatorname{diag}(e^{x},e^{-x})$ and the partition function is $\mathcal Z=2\cosh x$. Then

$$
\rho_{\text{th}}=\frac{1}{2\cosh x}\begin{pmatrix}e^{x}&0\\0&e^{-x}\end{pmatrix}=\tfrac12(\mathbb 1+\tanh x\,Z),
$$

so $\mathbf r=(0,0,\tanh x)$. The state $\lvert1\rangle$ has the higher energy $+h\nu/2$, and its population is $p_1=e^{-x}/(e^{x}+e^{-x})=1/(1+e^{2x})$.

**(b)** $h\nu/k_B=0.2400$ K for $\nu=5.00$ GHz.

| $T$ | $x$ | $r=\tanh x$ | $p_1$ | purity $\tfrac12(1+r^2)$ | $S$ (bits) |
|---|---|---|---|---|---|
| 20 mK | 6.00 | 0.999988 | $6.16\times10^{-6}$ | 0.999988 | $1.15\times10^{-4}$ |
| 50 mK | 2.40 | 0.98366 | $8.17\times10^{-3}$ | 0.9838 | 0.0684 |

The entropy is $h_2\bigl(\tfrac12(1+r)\bigr)=h_2(p_1)$. At 20 mK the qubit is in its ground state to a few parts per million, simply by sitting in the refrigerator; a rise to 50 mK already gives nearly 1% excited population. (Real devices often show effective qubit temperatures above that of the refrigerator, which is why active reset is used.)

**(c)** $\nu=\gamma_p'B/2\pi=42.5764\ \text{MHz/T}\times3.0\ \text{T}=127.7$ MHz. Then $x=h\nu/2k_BT=9.89\times10^{-6}$ and $r=\tanh x=9.89\times10^{-6}$. A cubic millimetre of water has mass $1.00\times10^{-3}$ g and contains $2\times(10^{-3}/18.015)\times N_A=6.69\times10^{19}$ protons. Since $p_\uparrow-p_\downarrow=r$, the excess is

$$
6.69\times10^{19}\times9.89\times10^{-6}=6.61\times10^{14}\ \text{protons}.
$$

Ten parts per million of the spins produce the whole MRI signal. Compare the transmon: the same formula with $x$ larger by six orders of magnitude.

**(d)** $r=0.5$ requires $x=\operatorname{artanh}0.5=0.5493$, so $T=h\nu/(2k_B\times0.5493)=5.58$ mK. Cooling a patient is not an option, which is why hyperpolarisation techniques (optical pumping of noble gases, dynamic nuclear polarisation) produce large $r$ by other means: they prepare a state far from (1.4).

---

## Problem 3 ★★ Partial trace, entropies and a hidden entanglement

**(a)** $\lvert\Phi^+\rangle\langle\Phi^+\rvert=\tfrac12(\lvert00\rangle+\lvert11\rangle)(\langle00\rvert+\langle11\rvert)$, so in the order $00,01,10,11$

$$
\rho_{AB}=\begin{pmatrix}\tfrac14&0&0&\tfrac14\\0&\tfrac12&0&0\\0&0&0&0\\\tfrac14&0&0&\tfrac14\end{pmatrix}.
$$

By (2.2), $(\rho_A)_{mm'}=\sum_n\langle mn\vert\rho\vert m'n\rangle$: $(\rho_A)_{00}=\tfrac14+\tfrac12$, $(\rho_A)_{11}=0+\tfrac14$, $(\rho_A)_{01}=\langle00\vert\rho\vert10\rangle+\langle01\vert\rho\vert11\rangle=0$. Similarly for $B$, summing over the first index:

$$
\rho_A=\begin{pmatrix}\tfrac34&0\\0&\tfrac14\end{pmatrix},\qquad \rho_B=\begin{pmatrix}\tfrac14&0\\0&\tfrac34\end{pmatrix}.
$$

Quicker: $\operatorname{Tr}_B$ is linear, the Bell state contributes $\mathbb 1/2$ to each side and $\lvert01\rangle$ contributes $\lvert0\rangle\langle0\rvert$ to $A$ and $\lvert1\rangle\langle1\rvert$ to $B$.

**(b)** $S(\rho_A)=S(\rho_B)=h_2(\tfrac14)=0.8113$ bit. The two terms of $\rho_{AB}$ are orthogonal pure states with weights $\tfrac12,\tfrac12$, so $S(\rho_{AB})=1$ bit. Conditional entropy: $1-0.8113=+0.1887$ bit. Mutual information: $2(0.8113)-1=0.6226$ bit. Inequalities (4.4): $\lvert S_A-S_B\rvert=0\le1\le1.6226$. Both hold.

**(c)** By (10.3) the partial transpose exchanges the $B$ indices of bra and ket. Diagonal elements are unchanged; the coherence $\langle00\vert\rho\vert11\rangle=\tfrac14$ moves to $\langle01\vert\rho^{T_B}\vert10\rangle$:

$$
\rho_{AB}^{T_B}=\begin{pmatrix}\tfrac14&0&0&0\\0&\tfrac12&\tfrac14&0\\0&\tfrac14&0&0\\0&0&0&\tfrac14\end{pmatrix}.
$$

The middle block has characteristic equation $\lambda^2-\tfrac12\lambda-\tfrac1{16}=0$, so $\lambda=(1\pm\sqrt2)/4=0.6036,\ -0.1036$. The eigenvalues are $\tfrac14,\tfrac14,0.6036,-0.1036$. One is negative: **the state is entangled**, with negativity 0.1036. (Its concurrence, from (10.6), is 0.5.)

**(d)** The state is entangled although its conditional entropy is positive. Negative conditional entropy is a sufficient condition for entanglement and not a necessary one; it detects only states that are, loosely, pure enough. The partial-transpose test is necessary and sufficient for two qubits.

---

## Problem 4 ★ A Schmidt decomposition by hand

**(a)** With rows labelled by $A$ and columns by $B$,

$$
c=\frac{1}{\sqrt3}\begin{pmatrix}1&1\\1&0\end{pmatrix},\qquad
\rho_A=cc^\dagger=\frac13\begin{pmatrix}2&1\\1&1\end{pmatrix}.
$$

$\operatorname{Tr}\rho_A=1$ and $\det\rho_A=\tfrac19$, so $\lambda_\pm=\tfrac12\bigl(1\pm\sqrt{1-\tfrac49}\bigr)=(3\pm\sqrt5)/6=0.8727,\ 0.1273$. The state is entangled because $\det c=-\tfrac13\ne0$: $c$ has rank 2, so there are two Schmidt terms.

**(b)** $s_k=\sqrt{\lambda_k}$: $s_1=0.9342$, $s_2=0.3568$. Because $c$ is real and symmetric its SVD follows from its eigen-decomposition. The matrix $\begin{pmatrix}1&1\\1&0\end{pmatrix}$ has eigenvalues $\varphi=(1+\sqrt5)/2=1.618$ and $-1/\varphi=-0.618$, with normalised eigenvectors

$$
\mathbf e_1=\frac{(\varphi,1)}{\sqrt{\varphi^2+1}}=(0.8507,\,0.5257),\qquad \mathbf e_2=\frac{(1,-\varphi)}{\sqrt{\varphi^2+1}}=(0.5257,\,-0.8507).
$$

So $c=\tfrac{\varphi}{\sqrt3}\mathbf e_1\mathbf e_1^T-\tfrac{1}{\varphi\sqrt3}\mathbf e_2\mathbf e_2^T$, with $\varphi/\sqrt3=0.9342=s_1$ and $1/(\varphi\sqrt3)=0.3568=s_2$. Absorbing the minus sign into $\lvert v_2\rangle$:

$$
\lvert u_1\rangle=\lvert v_1\rangle=0.8507\lvert0\rangle+0.5257\lvert1\rangle,\qquad
\lvert u_2\rangle=0.5257\lvert0\rangle-0.8507\lvert1\rangle,\quad \lvert v_2\rangle=-\lvert u_2\rangle,
$$

$$
\lvert\Psi\rangle=0.9342\,\lvert u_1\rangle\lvert v_1\rangle+0.3568\,\lvert u_2\rangle\lvert v_2\rangle .
$$

Check by expanding: the coefficient of $\lvert00\rangle$ is $0.9342(0.8507)^2-0.3568(0.5257)^2=0.6760-0.0986=0.5774=1/\sqrt3$; of $\lvert01\rangle$, $0.9342(0.8507)(0.5257)+0.3568(0.5257)(0.8507)=0.5774$; of $\lvert11\rangle$, $0.9342(0.5257)^2-0.3568(0.8507)^2=0.2582-0.2582=0$. Correct.

**(c)** $S_E=h(0.1273)=0.3813$ nat $=0.5500$ ebit. Concurrence: with $a=b=c=1/\sqrt3$, $d=0$, $C=2\lvert ad-bc\rvert=\tfrac23$; and $2s_1s_2=2\sqrt{\lambda_+\lambda_-}=2\sqrt{\det\rho_A}=\tfrac23$. They agree, as they must, since $\det\rho_A=\lvert\det c\rvert^2$.

**(d)** A product state has $c_{mn}=a_mb_n$, a rank-one matrix, whose determinant vanishes. Conversely a non-zero $2\times2$ matrix with zero determinant has rank one, and its SVD has a single term, which by (3.2) is a product state. Equivalently, $C=2\lvert\det c\rvert$ vanishes exactly for product states.

---

## Problem 5 ★★ Steering, and why cloning would allow signalling

**(a)** *Lemma.* $(M\otimes\mathbb 1)\lvert\Phi^+\rangle=\tfrac1{\sqrt2}\sum_iM\lvert i\rangle\lvert i\rangle=\tfrac1{\sqrt2}\sum_{ij}M_{ji}\lvert j\rangle\lvert i\rangle$, and $(\mathbb 1\otimes M^T)\lvert\Phi^+\rangle=\tfrac1{\sqrt2}\sum_{ij}(M^T)_{ji}\lvert i\rangle\lvert j\rangle=\tfrac1{\sqrt2}\sum_{ij}M_{ij}\lvert i\rangle\lvert j\rangle$. Relabelling $i\leftrightarrow j$ in the first shows they are equal.

Alice's outcome $\pm1$ corresponds to the projector $P_\pm=\tfrac12(\mathbb 1\pm\hat{\mathbf n}\cdot\boldsymbol\sigma)$. By the lemma the unnormalised post-measurement state is $(P_\pm\otimes\mathbb 1)\lvert\Phi^+\rangle=(\mathbb 1\otimes P_\pm^T)\lvert\Phi^+\rangle$, and Bob's unnormalised reduced state is

$$
\operatorname{Tr}_A\bigl[(\mathbb 1\otimes P_\pm^T)\lvert\Phi^+\rangle\langle\Phi^+\rvert(\mathbb 1\otimes P_\pm^{T\dagger})\bigr]=P_\pm^T\,\tfrac12\mathbb 1\,P_\pm^{T}=\tfrac12P_\pm^T ,
$$

using $\operatorname{Tr}_A\lvert\Phi^+\rangle\langle\Phi^+\rvert=\mathbb 1/2$ and the fact that $P_\pm^T=P_\pm^*$ is itself a Hermitian projector. The trace gives the probability, $\tfrac12$, and the normalised state is $P_\pm^T=\tfrac12(\mathbb 1\pm\hat{\mathbf n}\cdot\boldsymbol\sigma^T)$. Since $X^T=X$, $Z^T=Z$ and $Y^T=-Y$, this is the pure state with Bloch vector $\pm(n_x,-n_y,n_z)$.

**(b)** Measuring $Z$ ($\hat{\mathbf n}=\hat{\mathbf z}$): Bob holds $\lvert0\rangle$ or $\lvert1\rangle$, each with probability $\tfrac12$. Measuring $X$: $\lvert+\rangle$ or $\lvert-\rangle$, each with probability $\tfrac12$. Both ensembles have $\rho_B=\tfrac12\mathbb 1$. In (1.7) all probabilities are $\tfrac12$ and cancel, leaving $\lvert\phi_j\rangle=\sum_iW_{ji}\lvert\psi_i\rangle$ with $\lvert\psi_i\rangle\in\{\lvert0\rangle,\lvert1\rangle\}$, $\lvert\phi_j\rangle\in\{\lvert+\rangle,\lvert-\rangle\}$:

$$
W=\frac{1}{\sqrt2}\begin{pmatrix}1&1\\1&-1\end{pmatrix},
$$

the Hadamard matrix, which is unitary.

**(c)** If Alice measured $Z$, Bob's qubit is $\lvert0\rangle$ or $\lvert1\rangle$; all $N$ copies are identical eigenstates of $Z$ and the $N$ results agree with certainty. Bob guesses correctly. If Alice measured $X$, each copy is $\lvert+\rangle$ or $\lvert-\rangle$, and each $Z$ measurement gives $\pm1$ with probability $\tfrac12$ independently. All $N$ agree with probability $2\times2^{-N}$, in which case Bob wrongly guesses "$Z$". With the two choices equally likely,

$$
P_{\text{error}}=\tfrac12\times2^{1-N}=2^{-N},\qquad N=10:\ P_{\text{error}}=9.8\times10^{-4}.
$$

Alice could then transmit one bit, instantaneously, with error probability below $10^{-3}$.

**(d)** The copying step. By the no-cloning theorem (7.1) no machine copies both the $Z$ eigenstates and the $X$ eigenstates, because they are not mutually orthogonal. With the single qubit he actually has ($N=1$) the "all agree" test is always passed and $P_{\text{error}}=\tfrac12$: no information, consistent with (7.2). No-cloning is what protects no-signalling.

---

## Problem 6 ★★ The ETH Zurich Bell test with superconducting circuits

**(a)** $\lvert E_{xy}\rvert=S/4=0.5187$ and $N_{xy}=2^{20}/4=262{,}144$. From (5.8),

$$
\sigma_S=\sqrt{\frac{4\,(1-0.5187^2)}{262144}}=\sqrt{\frac{2.924}{262144}}=0.00334,
$$

in agreement with the quoted $0.0033$.

**(b)** $(2.0747-2)/0.0033=22.6$ standard errors. The winning fraction of the CHSH game is $\tfrac12+S/8=0.75934$ (Section 5.4), that is about 796,200 wins in 1,048,576 trials. Under a local model the number of wins is at most binomial with $p=\tfrac34$, whose standard deviation in the fraction is $\sqrt{0.75\times0.25/n}=4.229\times10^{-4}$. So

$$
z=\frac{0.75934-0.75}{4.229\times10^{-4}}=22.1,\qquad \log_{10}P\approx-\frac{z^2}{2\ln10}-\log_{10}\bigl(z\sqrt{2\pi}\bigr)=-105.9-1.7=-107.6 .
$$

The exact binomial tail (`scipy.stats.binom.logsf`) gives $\log_{10}P=-108.5$; the Gaussian formula is not accurate this far out, but the order of magnitude is right. The published bound is $P<10^{-108}$. Compare the Delft experiment of Worked example 3, with $P=0.039$: the difference is a million trials against 245.

**(c)** $p=S/2\sqrt2=0.7335$. Bell-state fidelity $(1+3p)/4=0.800$; concurrence $(3p-1)/2=0.600$. The fidelity agrees with the reported 0.804. The concurrence does not: the tomography gives 0.765, well above the Werner value. There is no contradiction. For any two-qubit state with Bell-state fidelity $F$ the concurrence satisfies $C\ge2F-1$ (a standard bound; it is easily confirmed on random states with the functions of script 04), and the Werner state, with $C=2F-1=0.61$ at $F=0.804$, is the *least* entangled state compatible with that fidelity. A reported $C$ above $2F-1$ says that the noise is not white; photon loss in the link, for example, would mix in $\lvert00\rangle$ rather than $\mathbb 1/4$. So the agreement in $F$ is a consistency check and not evidence that the state is a Werner state: Problem 13 shows that states of the same fidelity can have different $S_{\max}$, and the measured $S$ also includes readout errors (the tomography was corrected for them, the Bell test cannot be), which the Werner parameter absorbs. Note how close to the threshold the experiment operates: $p=0.7335$ against the CHSH threshold $0.7071$. The enormous significance comes from statistics, not from a large violation.

**(d)** Light takes $32.82\ \text{m}/c=109.5$ ns to cross the straight-line distance. A trial lasts 107.4 ns, so the readout on each side is complete 2.1 ns (0.62 m of light travel) before any signal carrying the other side's setting choice could arrive. The smallest separation for a 107.4 ns trial is $c\times107.4\ \text{ns}=32.2$ m. Superconducting qubits on one chip or in one cryostat are millimetres to centimetres apart, 0.01 to 0.1 ns of light travel, while their readout takes tens of nanoseconds at best. Closing the locality loophole needed both a faster readout and a 30 m link kept at millikelvin temperature so that the microwave photon carrying the entanglement survives the trip (at 5 GHz, $h\nu/k_B=0.24$ K, so a warm waveguide would swamp it with thermal photons).

---

## Problem 7 ★★ CHSH with a partially entangled pure state

**(a)** $Z\otimes Z$ leaves both $\lvert00\rangle$ and $\lvert11\rangle$ unchanged: $\langle Z\otimes Z\rangle=1$. $X\otimes X$ exchanges them: $\langle X\otimes X\rangle=2\cos\theta\sin\theta=\sin2\theta$. $Z\otimes X$ maps $\lvert00\rangle\to\lvert01\rangle$ and $\lvert11\rangle\to-\lvert10\rangle$, both orthogonal to $\lvert\psi_\theta\rangle$: $\langle Z\otimes X\rangle=0$, and likewise $\langle X\otimes Z\rangle=0$.

**(b)** By linearity,

$$
E_{00}=E_{01}=\cos\varphi\,\langle ZZ\rangle=\cos\varphi,\qquad E_{10}=\sin\varphi\,\langle XX\rangle=\sin\varphi\sin2\theta,\qquad E_{11}=-\sin\varphi\sin2\theta,
$$

$$
S(\varphi)=E_{00}+E_{01}+E_{10}-E_{11}=2\cos\varphi+2\sin2\theta\,\sin\varphi .
$$

This has the form $R\cos(\varphi-\varphi_0)$ with $\tan\varphi_0=\sin2\theta$ and

$$
S_{\max}=2\sqrt{1+\sin^22\theta}=2\sqrt{1+C^2},
$$

since the concurrence of $\lvert\psi_\theta\rangle$ is $C=2s_1s_2=\sin2\theta$.

**(c)**

| State | $\sin2\theta=C$ | optimal $\varphi$ | $S_{\max}$ |
|---|---|---|---|
| $\theta=45^\circ$ (Bell state) | 1 | $45.0^\circ$ | 2.828 |
| NIST 2015, $\theta=\arctan(0.276/0.961)=16.0^\circ$ | 0.531 | $28.0^\circ$ | 2.264 |
| $\theta=5^\circ$ | 0.174 | $9.9^\circ$ | 2.030 |

As the entanglement decreases, Bob's two settings close up around $Z$, where the correlation is perfect, and the violation shrinks but never disappears.

**(d)** $T_{ij}=\langle\sigma_i\otimes\sigma_j\rangle$. From (a), $T_{zz}=1$, $T_{xx}=\sin2\theta$, $T_{xz}=T_{zx}=0$. $Y\otimes Y$ maps $\lvert00\rangle\to i^2\lvert11\rangle$ and $\lvert11\rangle\to(-i)^2\lvert00\rangle$, so $T_{yy}=-\sin2\theta$; the remaining elements vanish by the same kind of argument (for instance $X\otimes Y$ gives $i\cos\theta\sin\theta-i\cos\theta\sin\theta=0$). So $T=\operatorname{diag}(\sin2\theta,-\sin2\theta,1)$, $T^TT=\operatorname{diag}(\sin^22\theta,\sin^22\theta,1)$, and (10.9) gives $S_{\max}=2\sqrt{1+\sin^22\theta}$: the settings of (b) are optimal. Since every two-qubit pure state can be brought to the form $\lvert\psi_\theta\rangle$ by local unitaries (Schmidt decomposition), **every entangled pure state of two qubits violates CHSH** (Gisin 1991). The gap between entanglement and Bell violation of Section 10.5 exists only for mixed states.

---

## Problem 8 ★★ Three qubits: GHZ and W

**(a)** $X\lvert0\rangle=\lvert1\rangle$, $X\lvert1\rangle=\lvert0\rangle$, $Y\lvert0\rangle=i\lvert1\rangle$, $Y\lvert1\rangle=-i\lvert0\rangle$.

- $XXX$: $\lvert000\rangle\leftrightarrow\lvert111\rangle$ with no phase, so $XXX\lvert\text{GHZ}\rangle=+\lvert\text{GHZ}\rangle$.
- $XYY$: $\lvert000\rangle\to(i)(i)\lvert111\rangle=-\lvert111\rangle$; $\lvert111\rangle\to(-i)(-i)\lvert000\rangle=-\lvert000\rangle$. Eigenvalue $-1$.
- $YXY$ and $YYX$: two factors of $Y$ again, so the same phases $i^2$ and $(-i)^2$. Eigenvalue $-1$.

**(b)** Write $M=x_1(x_2x_3-y_2y_3)-y_1(x_2y_3+y_2x_3)$. The products $x_2x_3\cdot y_2y_3$ and $x_2y_3\cdot y_2x_3$ are both equal to $\pi\equiv x_2x_3y_2y_3=\pm1$. If $\pi=+1$, then $x_2x_3=y_2y_3$ and the first bracket vanishes, while $x_2y_3=y_2x_3$ makes the second bracket $\pm2$; so $M=\mp2y_1=\pm2$. If $\pi=-1$ the roles are exchanged and $M=\pm2x_1=\pm2$. In all 64 cases $\lvert M\rvert=2$, and any probabilistic mixture has $\lvert\langle M\rangle\rvert\le2$. For the GHZ state, (6.2) gives $\langle M\rangle=1-(-1)-(-1)-(-1)=4$.

**(c)** Tensor products of Pauli matrices are traceless, so the $\mathbb 1/8$ part contributes nothing and $\langle M\rangle=4p$. The inequality is violated for $p>\tfrac12$.

**(d)** *GHZ.* $\lvert\text{GHZ}\rangle=\tfrac1{\sqrt2}(\lvert00\rangle\lvert0\rangle+\lvert11\rangle\lvert1\rangle)$; tracing out the third qubit, whose two states are orthogonal, gives

$$
\rho_{12}=\tfrac12\bigl(\lvert00\rangle\langle00\rvert+\lvert11\rangle\langle11\rvert\bigr).
$$

It is diagonal, so $\rho_{12}^{T_B}=\rho_{12}\ge0$: separable. Indeed it is written above as a mixture of two product states.

*W.* $\lvert W\rangle=\tfrac1{\sqrt3}\bigl[\lvert00\rangle\lvert1\rangle+(\lvert01\rangle+\lvert10\rangle)\lvert0\rangle\bigr]$, so

$$
\rho_{12}=\tfrac13\lvert00\rangle\langle00\rvert+\tfrac23\lvert\Psi^+\rangle\langle\Psi^+\rvert
=\frac13\begin{pmatrix}1&0&0&0\\0&1&1&0\\0&1&1&0\\0&0&0&0\end{pmatrix}.
$$

The partial transpose moves the coherence $\langle01\vert\rho\vert10\rangle$ to $\langle00\vert\rho^{T_B}\vert11\rangle$. The block on $\{\lvert00\rangle,\lvert11\rangle\}$ becomes $\tfrac13\begin{pmatrix}1&1\\1&0\end{pmatrix}$ with eigenvalues $(1\pm\sqrt5)/6=0.539,\ -0.206$. A negative eigenvalue: entangled. (The concurrence is $\tfrac23$.)

*Interpretation.* The two states are entangled in different ways. In the GHZ state the entanglement is a property of all three qubits together: losing any one destroys it completely, leaving only classical correlation. In the W state each pair remains entangled when the third qubit is lost. Neither state can be converted into the other by local operations, even probabilistically; three qubits have two inequivalent kinds of genuine tripartite entanglement (Module 15).

---

## Problem 9 ★★ Variations on teleportation

**(a)** $XZ\lvert0\rangle=X\lvert0\rangle=\lvert1\rangle$ and $XZ\lvert1\rangle=-X\lvert1\rangle=-\lvert0\rangle$, so $(\mathbb 1\otimes XZ)\tfrac1{\sqrt2}(\lvert00\rangle+\lvert11\rangle)=\tfrac1{\sqrt2}(\lvert01\rangle-\lvert10\rangle)=\lvert\Psi^-\rangle$.

The operator $XZ$ acts on Bob's qubit and commutes with everything Alice does, so applying it to both sides of (8.1),

$$
\lvert\psi\rangle_C\lvert\Psi^-\rangle_{AB}=\tfrac12\Bigl[\lvert\Phi^+\rangle\,XZ\lvert\psi\rangle+\lvert\Phi^-\rangle\,XZZ\lvert\psi\rangle+\lvert\Psi^+\rangle\,XZX\lvert\psi\rangle+\lvert\Psi^-\rangle\,XZXZ\lvert\psi\rangle\Bigr].
$$

Using $Z^2=\mathbb 1$ and $ZX=-XZ$: $XZZ=X$, $XZX=-Z$, $XZXZ=-\mathbb 1$. Global signs are irrelevant.

| Alice's outcome | Bob's state | Bob's correction |
|---|---|---|
| $\Phi^+$ | $XZ\lvert\psi\rangle$ | $ZX$ |
| $\Phi^-$ | $X\lvert\psi\rangle$ | $X$ |
| $\Psi^+$ | $Z\lvert\psi\rangle$ | $Z$ |
| $\Psi^-$ | $\lvert\psi\rangle$ | none |

With a singlet resource, the outcome $\Psi^-$ requires no correction. This is the convention of the original paper and of the first photonic experiments, which could identify only that outcome.

**(b)** The outcomes have probability $\tfrac14$ each and leave Bob with $\lvert\psi\rangle$, $Z\lvert\psi\rangle$, $X\lvert\psi\rangle$, $XZ\lvert\psi\rangle$. The fidelities are $1$, $\langle Z\rangle^2=r_z^2$, $\langle X\rangle^2=r_x^2$ and $\lvert\langle XZ\rangle\rvert^2=\lvert\langle -iY\rangle\rvert^2=r_y^2$, where $\mathbf r$ is the Bloch vector of $\lvert\psi\rangle$. The average is

$$
\bar F=\tfrac14\bigl(1+r_x^2+r_y^2+r_z^2\bigr)=\tfrac12
$$

for every input, with no need to average over inputs. This is the fidelity of $\lvert\psi\rangle$ with the maximally mixed state, as (7.2) requires: without the message Bob's qubit is $\mathbb 1/2$.

**(c)** After $X^{m_1}$ Bob holds $Z^{m_0}\lvert\psi\rangle$ with $m_0$ unknown: fidelity 1 or $r_z^2$ with equal probability, $\bar F=\tfrac12(1+r_z^2)$. Averaged over the sphere, $\langle r_z^2\rangle=\tfrac13$ and $\bar F=\tfrac23$. With one of the two bits missing, the protocol does exactly as well as the best classical strategy and no better.

**(d)** From (8.3), $p=2F-1=0.60\pm0.02$. This exceeds $\tfrac13$, so the equivalent pair is entangled, as it must be for $F>\tfrac23$. It could not violate CHSH: $S_{\max}=2\sqrt2\,p=1.70<2$, well short of the threshold $p=0.707$. Two cautions. The attribution of all infidelity to the shared pair is a modelling choice; in the experiment, imperfect two-photon interference in the Bell measurement and multi-photon emission also contributed, so the pair itself was better than $p=0.6$. And the example shows that useful teleportation does not require Bell-violating correlations (Section 10.5).

---

## Problem 10 ★★ A repeater chain and the cost of fibre

**(a)** 1000 km at 0.20 dB/km is 200 dB, a transmission of $10^{-20}$. The arrival rate is $10^9\times10^{-20}=10^{-11}\ \text{s}^{-1}$: a mean wait of $10^{11}$ s, about 3200 years. For 100 km: 20 dB, transmission $10^{-2}$, rate $10^7\ \text{s}^{-1}$, mean wait 100 ns. Exponential attenuation makes the difference between easy and impossible within one order of magnitude in distance. Classical telecommunication solves this with amplifiers, which by the no-cloning theorem cannot be used on unknown quantum states.

**(b)** Joining two links by a swap multiplies visibilities, (8.5). After $n-1$ swaps, $p_n=p_0^{\,n}=0.95^n$.

**(c)**

- (i) CHSH needs $p_n>1/\sqrt2$: $n<\ln\sqrt2/\ln(1/0.95)=6.76$, so $n=6$ ($p=0.735$; $n=7$ gives $0.698$).
- (ii) Entanglement needs $p_n>\tfrac13$: $n<\ln3/\ln(1/0.95)=21.4$, so $n=21$ ($p=0.3406$; $n=22$ gives $0.3235$).
- (iii) $F=(1+p_n)/2>0.90$ needs $p_n>0.80$: $n<4.35$, so $n=4$ ($p=0.8145$, $F=0.907$).

**(d)** If the photons of all $n$ links must survive in the same attempt, the success probability is the product of the link transmissions, which is the end-to-end transmission again: nothing is gained. The two additional ingredients are

1. **Heralding and quantum memory.** Each link is attempted repeatedly and independently; success is announced, as in the event-ready scheme of Section 9, and the entangled pair is stored in a memory until its neighbours have also succeeded. The waiting time is then set by the single-link success probability, $10^{-0.02L/n}$ for link length $L/n$ km, with only a modest overhead for synchronising the links.
2. **Entanglement purification (distillation).** Several noisy pairs are converted by local operations and classical communication into fewer pairs of higher visibility, counteracting the decay $p_0^{\,n}$ of part (b). Done in a nested fashion (Briegel, Dür, Cirac and Zoller 1998), this keeps the end-to-end visibility bounded away from the thresholds at a cost in pairs that grows polynomially with distance.

Both ingredients have been demonstrated in the laboratory on a small scale; a full repeater chain over long distances remains a research goal.

---

## Problem 11 ★★ Explain and criticise

**(a)** Two errors. First, nothing measurable at Bob's side changes: his reduced state is $\mathbb 1/2$ before and after Alice's measurement, (2.5) and (7.2), and his outcome statistics for any measurement are unaffected. What changes is Alice's ability to predict Bob's result, that is, the state *conditional on her outcome*; using that requires her outcome to be sent to Bob by an ordinary channel. Second, "information has travelled" presupposes a controllable signal. Alice cannot choose her outcome, so she cannot encode a message. The correct statement: the outcomes are correlated in a way that has no local common-cause explanation (Section 5), but the correlations cannot be used to signal.

**(b)** The reduced state is an improper mixture (Section 3.3). The ensemble "up or down along $z$" is only one of infinitely many with the same $\rho=\mathbb 1/2$ (Section 1.4); "up or down along $x$" is equally good, and which one is realised depends on what the distant partner chooses to measure. More sharply: if each particle really had a definite spin state along some axis, the pair would be in a separable state of the form (10.1) and could not violate the CHSH inequality, which it does. The correct statement: $\mathbb 1/2$ predicts all measurements on that particle alone and says nothing about a pre-existing value.

**(c)** Bell's theorem excludes hidden-variable theories that satisfy locality (factorisation) *and* measurement independence, (5.3). Non-local hidden-variable theories are not excluded, and one exists that reproduces all predictions of non-relativistic quantum mechanics (de Broglie–Bohm; Module 29). Nor is determinism the issue: the proof in Section 5.4 covers stochastic local models.

**(d)** The correlation between the two seismograms arises because both were written by the same wavefield, generated by common sources. That field is a local hidden variable in exactly the sense of (5.3), and the theorem of Section 5.4 guarantees $\lvert S\rvert\le2$ for any dichotomic quantities computed locally from the two records, whatever the processing. Classical correlation corresponds to a separable state, not an entangled one. A Bell violation needs non-commuting measurement choices on each side, (5.7), and classical field quantities all commute. The analogy that does hold is mathematical: the cross-spectral matrix of the two records is like a density matrix, and its SVD like a Schmidt decomposition (Bridge).

**(e)** With 20% detection efficiency and $S$ computed from coincidences, the result relies on the fair-sampling assumption. Local models in which the hidden variable influences whether a particle is detected can produce any coincidence-based $S$ up to 4 (Problem 12). The efficiency needed to exclude them without that assumption is 82.8% for a Bell state, or above $\tfrac23$ with partially entangled states (Section 5.6). The statement also says nothing about space-like separation or how the settings were chosen. Correct statement: the data violate CHSH by five standard errors under the fair-sampling assumption, and exclude local models that satisfy it. This was the status of every photonic Bell test before 2013–2015.

**(f)** "Only if" fails. Violation of a Bell inequality implies entanglement, since separable states are local models. But Werner states with $\tfrac13<p\le0.6875$ are entangled and admit a local hidden-variable model for all projective measurements (Section 10.5), and for $p\le1/\sqrt2$ they satisfy CHSH in particular. For pure states the two notions do coincide (Problem 7). The correct statement: Bell violation is sufficient for entanglement and not necessary; entanglement is detected in general by other means, such as the partial transpose or a witness.

---

## Problem 12 ★★★ Computational: exploiting the detection loophole

**(a)** The model is local: Alice's output (including whether she detects) is a function of her setting $x$ and the hidden variable $x_g$ only, and Bob's is a function of $y$ and $x_g$ only. Whenever Alice detects, $x=x_g$, so $B=-1$ exactly when $x=y=1$ and $AB=(-1)^{xy}$. Hence, on coincidences, $E_{00}=E_{01}=E_{10}=+1$, $E_{11}=-1$ and $S=4$: the algebraic maximum, beyond even Tsirelson's bound. Alice detects when her random setting equals the random $x_g$: efficiency $\tfrac12$. Bob's efficiency is 1.

**(b)** For each setting pair, a fraction $q$ of pairs are "faking" pairs, of which half are detected and contribute $AB=(-1)^{xy}$, and a fraction $1-q$ are plain pairs, all detected, contributing $AB=+1$. So

$$
E_{xy}=\frac{\tfrac q2(-1)^{xy}+(1-q)}{1-\tfrac q2},\qquad
S(q)=\frac{\tfrac q2\cdot4+(1-q)\cdot2}{1-\tfrac q2}=\frac{2}{1-q/2}=\frac{2}{\eta_A},\qquad \eta_A=1-\frac q2 .
$$

$S=2\sqrt2$ requires $\eta_A=1/\sqrt2=0.707$, that is $q=2-\sqrt2=0.586$. A local model reproduces the largest quantum CHSH value if one detector is allowed to miss 29% of the events in a setting-dependent way.

**(c)** If Alice's non-detections are recorded as $A=+1$, then $A=+1$ in every trial, so $E_{xy}=\langle B_y\rangle$ independent of $x$, and $S=\langle B_0\rangle+\langle B_1\rangle+\langle B_0\rangle-\langle B_1\rangle=2\langle B_0\rangle=2$. The bound is respected (saturated), as the theorem of Section 5.4 demands once every trial is counted.

Code for (a)–(d), using the conventions of script 02:

```python
import numpy as np

rng = np.random.default_rng(12)
N = 2_000_000  # trials


def analyse(x, y, A, B, keep):
    """CHSH value from the trials flagged in `keep` (coincidences)."""
    E = np.empty((2, 2))
    for i in range(2):
        for j in range(2):
            sel = keep & (x == i) & (y == j)
            E[i, j] = np.mean(A[sel] * B[sel])
    return E[0, 0] + E[0, 1] + E[1, 0] - E[1, 1]


def local_model(q):
    """With probability q the pair is a 'faking' pair, otherwise a plain one."""
    x = rng.integers(0, 2, N)            # Alice's setting
    y = rng.integers(0, 2, N)            # Bob's setting
    fake = rng.random(N) < q             # hidden variable, part 1
    xg = rng.integers(0, 2, N)           # hidden variable, part 2
    A = np.ones(N, dtype=int)            # Alice's outcome is +1 whenever she detects
    detA = ~fake | (x == xg)             # depends on x and the hidden variables only
    B = np.where(fake & (xg == 1) & (y == 1), -1, 1)   # depends on y and the hidden variables only
    return x, y, A, B, detA


everything = np.ones(N, dtype=bool)
x, y, A, B, detA = local_model(1.0)                       # (a)
print(detA.mean(), analyse(x, y, A, B, detA), analyse(x, y, A, B, everything))
x, y, A, B, detA = local_model(2 - np.sqrt(2))            # (b), (c)
print(detA.mean(), analyse(x, y, A, B, detA), analyse(x, y, A, B, everything))

# (d) quantum singlet, efficiency eta on both sides, non-detections set to +1.
a = np.array([[0.0, 1.0], [1.0, 0.0]])                    # a0 = z, a1 = x  (components x, z)
b = np.array([[-1.0, -1.0], [1.0, -1.0]]) / np.sqrt(2)    # b0 = -(x+z)/sqrt2, b1 = (x-z)/sqrt2
for eta in (1.0, 0.9, 2 / (1 + np.sqrt(2)), 0.75):
    x = rng.integers(0, 2, N); y = rng.integers(0, 2, N)
    dots = np.einsum("ij,ij->i", a[x], b[y])
    A = rng.choice([-1, 1], N)
    B = np.where(rng.random(N) < 0.5 * (1 - dots), A, -A)  # eq. (5.2)
    A = np.where(rng.random(N) < eta, A, 1)
    B = np.where(rng.random(N) < eta, B, 1)
    print(eta, analyse(x, y, A, B, everything), eta**2 * 2 * np.sqrt(2) + 2 * (1 - eta) ** 2)
```

Output (statistical errors about 0.003):

| Case | Alice's efficiency | $S$ from coincidences | $S$ with non-detections set to $+1$ |
|---|---|---|---|
| (a) $q=1$ | 0.4996 | 4.000 | 1.998 |
| (b) $q=0.586$ | 0.7068 | 2.832 | 2.001 |

**(d)** The settings in the code give $S=+2\sqrt2$ for the singlet ($E_{xy}=-\hat{\mathbf a}_x\cdot\hat{\mathbf b}_y$).

| $\eta$ | simulated $S'$ | $\eta^2\,2\sqrt2+2(1-\eta)^2$ |
|---|---|---|
| 1.000 | 2.827 | 2.828 |
| 0.900 | 2.309 | 2.311 |
| 0.828 | 2.005 | 2.000 |
| 0.750 | 1.715 | 1.716 |

Below $\eta=0.828$ the honest quantum experiment, with all trials counted, no longer violates the bound, although the coincidence-only value stays at 2.83 for every $\eta$. The two analyses bracket the problem: counting everything is safe and loses the violation at low efficiency; counting coincidences keeps the violation and is unsafe.

**(e)** The experimenter must use an analysis in which every trial counts, whether or not anything was detected: assign an outcome to non-detections, or use the Clauser–Horne/Eberhard form of the inequality, which is written directly in terms of detection probabilities. That requires overall efficiency (source collection, transmission and detector) above 82.8% for a Bell state, or above 66.7% using partially entangled states, on both sides. Alternatively the presence of a pair is heralded independently of the settings, by entanglement swapping (the event-ready scheme), and every heralded trial is counted.

---

## Problem 13 ★★★ Computational: the same fidelity, different nonlocality

**(a)** *Correlation matrix.* $\lvert\Phi^\pm\rangle$ are eigenstates of $X\otimes X$ with eigenvalues $\pm1$, of $Y\otimes Y$ with $\mp1$ and of $Z\otimes Z$ with $+1$. So $T=\operatorname{diag}(1-2q,\,-(1-2q),\,1)$ and, from (10.9),

$$
S_{\max}=2\sqrt{1+(1-2q)^2}.
$$

*Concurrence.* $\rho_q$ is real and each Bell state is an eigenstate of $Y\otimes Y$, so $\tilde\rho_q=\rho_q$ and the $\mu_k$ of (10.6) are the eigenvalues of $\rho_q$: $1-q$, $q$, 0, 0. Hence $C=\lvert1-2q\rvert$.

*Negativity.* $(\lvert\Phi^\pm\rangle\langle\Phi^\pm\rvert)^{T_B}=\tfrac12(\lvert00\rangle\langle00\rvert+\lvert11\rangle\langle11\rvert)\pm\tfrac12(\lvert01\rangle\langle10\rvert+\lvert10\rangle\langle01\rvert)$, so $\rho_q^{T_B}$ has eigenvalues $\tfrac12,\tfrac12,\pm\tfrac12(1-2q)$ and $N=\tfrac12\lvert1-2q\rvert$.

In terms of the fidelity $F=1-q$ with $\lvert\Phi^+\rangle$ (for $q<\tfrac12$): $C=2F-1$, $N=F-\tfrac12$, $S_{\max}=2\sqrt{1+(2F-1)^2}$. **The dephased Bell state violates CHSH for every $q\ne\tfrac12$**, however small its entanglement.

**(b)** For the Werner state, $F=(1+3p)/4$, so $p=(4F-1)/3$, $C=(3p-1)/2=2F-1$, $N=F-\tfrac12$ and $S_{\max}=2\sqrt2\,(4F-1)/3$.

| $F$ | $C$ (both) | $N$ (both) | $S_{\max}$ dephased | $S_{\max}$ Werner |
|---|---|---|---|---|
| 0.95 | 0.900 | 0.450 | 2.691 | 2.640 |
| 0.80 | 0.600 | 0.300 | 2.332 | 2.074 |
| 0.60 | 0.200 | 0.100 | 2.040 | 1.320 |
| 0.55 | 0.100 | 0.050 | 2.010 | 1.131 |

Concurrence and negativity depend only on the fidelity for these two families. The CHSH value depends on the kind of noise: phase noise leaves the $Z\otimes Z$ correlation perfect, and one perfect correlation plus any residual correlation in a second basis is enough for a violation. White noise degrades all three correlations equally, and the violation is lost at $F=0.78$.

**(c)** Core of the code (functions `concurrence`, `negativity`, `chsh_max` as in script 04):

```python
n = 50_000
C = np.empty(n); S = np.empty(n)
for i in range(n):
    G = rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4))
    rho = G @ G.conj().T
    rho /= np.trace(rho).real
    C[i], S[i] = concurrence(rho), chsh_max(rho)
print(np.mean(C > 1e-9), np.mean(S > 2), C[S > 2].min())
assert np.all(S <= 2 * np.sqrt(1 + C**2) + 1e-6) and np.all(S >= 2 * np.sqrt(2) * C - 1e-6)

for w in (0.4, 0.5, 0.8):   # the family of Problem 3
    rho = w * proj(phi_p) + (1 - w) * np.diag([0, 1, 0, 0]).astype(complex)
    print(w, concurrence(rho), chsh_max(rho), 2 * np.sqrt(2) * concurrence(rho))
```

Results (seed 13): entangled fraction $0.756\pm0.002$; CHSH-violating fraction $0.0084\pm0.0004$. Three quarters of random two-qubit states are entangled, but fewer than 1% can violate CHSH; the smallest concurrence among the violators in this sample was 0.30. Both bounds hold for all 50,000 states. (The tolerance $10^{-6}$ allows for the square roots of near-zero eigenvalues in (10.6).)

Saturation:

- **Upper bound** $S_{\max}=2\sqrt{1+C^2}$: pure states (Problem 7) and the dephased Bell states of part (a). These are the states that are most nonlocal for their entanglement.
- **Lower bound** $S_{\max}=2\sqrt2\,C$: the family $w\lvert\Phi^+\rangle\langle\Phi^+\rvert+(1-w)\lvert01\rangle\langle01\rvert$ for $w\ge\tfrac13$, which has $C=w$ and $T=\operatorname{diag}(w,-w,2w-1)$, so $S_{\max}=2\sqrt2\,w$ (numerically $C=0.4,0.5,0.8$ give $S_{\max}=1.131,1.414,2.263$). These states are entangled for every $w>0$ and violate CHSH only for $w>1/\sqrt2$.
- **Werner states** saturate neither: $S_{\max}=2\sqrt2\,(1+2C)/3$, which lies strictly between the bounds for $0<C<1$.

**(d)** A CHSH violation certifies entanglement, with a quantitative lower bound: inverting the upper bound, $C\ge\sqrt{(S/2)^2-1}$ whenever $S>2$. The absence of a violation certifies nothing: most entangled states do not violate CHSH, and which do depends on the noise and not only on how much entanglement is present. To certify entanglement in a state that may be only moderately good, measure a witness such as (10.8), which needs three correlation settings, or do full tomography and apply the partial-transpose test. The price is that these tests assume the measurement devices are well characterised (the right observables, the right dimension), whereas a Bell violation is valid without any such assumption. That trade-off between how much is assumed and how much is detected runs through Module 15.
