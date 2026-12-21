# Module 02 solutions: The formalism

Worked solutions to the [problems](problems.md). Equation numbers refer to the [module notes](README.md). Numerical answers were computed in Python with CODATA constants; intermediate values are shown to more figures than the data justify so that the arithmetic can be checked.

---

## Problem 1 ★ Born rule and Lüders rule for spin 1

**(a)** The characteristic equation of the matrix $\tfrac{1}{\sqrt2}\begin{pmatrix}0&1&0\\1&0&1\\0&1&0\end{pmatrix}$ is $-\lambda^3+\lambda = 0$, so the eigenvalues of $\hat S_x$ are $+\hbar, 0, -\hbar$. Solving for the eigenvectors and normalising:

$$
\lvert{+}\rangle_x = \tfrac12\begin{pmatrix}1\\\sqrt2\\1\end{pmatrix},\qquad
\lvert 0\rangle_x = \tfrac{1}{\sqrt2}\begin{pmatrix}1\\0\\-1\end{pmatrix},\qquad
\lvert{-}\rangle_x = \tfrac12\begin{pmatrix}1\\-\sqrt2\\1\end{pmatrix}.
$$

The spectrum is non-degenerate, so each projector is $\hat P_\lambda = \lvert\lambda\rangle_x\,{}_x\langle\lambda\rvert$ and

$$
\hat S_x = (+\hbar)\,\hat P_+ + (0)\,\hat P_0 + (-\hbar)\,\hat P_- ,\qquad \hat P_++\hat P_0+\hat P_- = \mathbb{1}.
$$

**(b)** The amplitudes are ${}_x\langle{+}\vert\varphi\rangle = \tfrac{1}{2\sqrt3}(1+\sqrt2+1) = (2+\sqrt2)/2\sqrt3$, ${}_x\langle 0\vert\varphi\rangle = \tfrac{1}{\sqrt6}(1-1) = 0$ and ${}_x\langle{-}\vert\varphi\rangle = (2-\sqrt2)/2\sqrt3$. By the Born rule (3.1):

| Outcome | Probability | Value |
|---|---|---|
| $+\hbar$ | $(3+2\sqrt2)/6$ | 0.971 |
| $0$ | $0$ | 0 |
| $-\hbar$ | $(3-2\sqrt2)/6$ | 0.029 |

They sum to 1. Then $\langle\hat S_x\rangle = \hbar\,(p_+-p_-) = \tfrac{2\sqrt2}{3}\hbar = 0.943\,\hbar$, $\langle\hat S_x^2\rangle = \hbar^2(p_++p_-) = \hbar^2$, and $\Delta S_x = \hbar\sqrt{1-8/9} = \hbar/3 = 0.333\,\hbar$.

**(c)** $\hat S_z^2 = \hbar^2\bigl(\lvert{+1}\rangle\langle{+1}\rvert+\lvert{-1}\rangle\langle{-1}\rvert\bigr)+0\cdot\lvert 0\rangle\langle 0\rvert$. The projector onto the eigenvalue $\hbar^2$ is two-dimensional, $\hat P_{\hbar^2} = \lvert{+1}\rangle\langle{+1}\rvert+\lvert{-1}\rangle\langle{-1}\rvert$.

- Outcome $\hbar^2$: probability $\lVert\hat P_{\hbar^2}\lvert\varphi\rangle\rVert^2 = \tfrac13+\tfrac13 = \tfrac23$. By (3.2) the state becomes $\lvert\chi\rangle = (\lvert{+1}\rangle+\lvert{-1}\rangle)/\sqrt2$. The relative phase between $\lvert{+1}\rangle$ and $\lvert{-1}\rangle$ is preserved.
- Outcome $0$: probability $\tfrac13$; the state becomes $\lvert 0\rangle$.

**(d)** *After $\hat S_z^2$.* From $\lvert\chi\rangle$: ${}_x\langle{+}\vert\chi\rangle = \tfrac{1}{2\sqrt2}(1+1) = \tfrac{1}{\sqrt2}$, ${}_x\langle0\vert\chi\rangle = \tfrac12(1-1)=0$, ${}_x\langle{-}\vert\chi\rangle = \tfrac{1}{\sqrt2}$, giving probabilities $(\tfrac12,0,\tfrac12)$ for $(+\hbar,0,-\hbar)$. From $\lvert 0\rangle$: the amplitudes are the middle components of the eigenvectors, $(\tfrac{1}{\sqrt2},0,-\tfrac{1}{\sqrt2})$, again giving $(\tfrac12,0,\tfrac12)$. By (3.3) the unsorted distribution is $\tfrac23(\tfrac12,0,\tfrac12)+\tfrac13(\tfrac12,0,\tfrac12) = (\tfrac12,0,\tfrac12)$.

*After $\hat S_z$.* The outcomes $+\hbar,0,-\hbar$ each occur with probability $\tfrac13$ and leave $\lvert{+1}\rangle$, $\lvert 0\rangle$, $\lvert{-1}\rangle$. From $\lvert{\pm1}\rangle$ the $\hat S_x$ probabilities are the squares of the first (or last) components of the eigenvectors, $(\tfrac14,\tfrac12,\tfrac14)$; from $\lvert 0\rangle$ they are $(\tfrac12,0,\tfrac12)$. The unsorted distribution is $\tfrac23(\tfrac14,\tfrac12,\tfrac14)+\tfrac13(\tfrac12,0,\tfrac12) = (\tfrac13,\tfrac13,\tfrac13)$.

| First measurement | $p(+\hbar)$ | $p(0)$ | $p(-\hbar)$ |
|---|---|---|---|
| none | 0.971 | 0 | 0.029 |
| $\hat S_z^2$ (unsorted) | 0.500 | 0 | 0.500 |
| $\hat S_z$ (unsorted) | 0.333 | 0.333 | 0.333 |

*Why they differ.* The outcome $\hat S_x=0$ has zero probability in $\lvert\varphi\rangle$ because the amplitudes from $\lvert{+1}\rangle$ and $\lvert{-1}\rangle$ cancel: it is a destructive interference. A measurement of $\hat S_z^2$ does not distinguish $m=+1$ from $m=-1$, so it leaves their relative phase intact and the cancellation survives; it does destroy the coherence between $\lvert 0\rangle$ and the $m=\pm1$ pair, which is what had made $+\hbar$ so much more likely than $-\hbar$. A measurement of $\hat S_z$ distinguishes all three and removes every interference term, leaving the classical mixture. An intermediate measurement removes exactly those cross terms in (3.3) that connect outcomes it can tell apart, and no others. None of this depends on anyone reading the result.

---

## Problem 2 ★ A polariser stack that rotates polarisation

**(a)** A photon that passes polariser $k-1$ is linearly polarised along that polariser's axis (state update). The next axis is at relative angle $\pi/2N$, so by Malus's law (equation (8.2) with $\Theta = 2\times\pi/2N$) it passes with probability $\cos^2(\pi/2N)$. The horizontal input makes the same angle with the first polariser. The $N$ events are independent because each transmission resets the state, so $T_N = \cos^{2N}(\pi/2N)$, and a photon that survives the last polariser has that polariser's (vertical) polarisation.

| $N$ | 1 | 2 | 3 | 5 | 10 |
|---|---|---|---|---|---|
| $T_N$ | 0 | 0.250 | 0.422 | 0.605 | 0.781 |

**(b)** For small $x$, $\ln\cos x = -x^2/2-x^4/12-\dots$, so $\ln T_N = 2N\ln\cos(\pi/2N)\approx-\pi^2/4N$. Setting $\exp(-\pi^2/4N)\ge0.90$ gives $N\ge\pi^2/(4\ln(1/0.9)) = 23.4$, so $N=24$. Exact values: $T_{23} = 0.8982$, $T_{24} = 0.9022$. The answer is $N=24$.

**(c)** Now $T_N = \kappa^N\cos^{2N}(\pi/2N)$ and $\ln T_N\approx N\ln\kappa-\pi^2/4N$. Treating $N$ as continuous, $d\ln T/dN = \ln\kappa+\pi^2/4N^2 = 0$ gives

$$
N_{\rm opt} = \frac{\pi}{2\sqrt{\ln(1/\kappa)}} = \frac{\pi}{2\sqrt{0.02020}} = 11.05,\qquad
T_{\max}\approx\exp\!\bigl(-\pi\sqrt{\ln(1/\kappa)}\bigr) = 0.640 .
$$

Exact evaluation: $T_{10} = 0.6378$, $T_{11} = 0.6393$, $T_{12} = 0.6385$. So $N_{\rm opt}=11$ with transmission 0.639. With lossy elements more measurements are not better: the Zeno gain, which improves as $1/N$, competes with a loss that grows as $N$.

**(d)** The polarisers are the projective measurements, each asking "is the photon polarised along my axis?". The angle step $\pi/2N$ plays the role of the evolution between measurements, $\Delta E\,t/N\hbar$ in (10.1): here the state stays put and the measured projector moves, which is the same thing viewed in a frame rotating with the polarisers. A "yes" at every step drags the state through $90°$ just as, in the Zeno effect, a "yes" at every step holds it fixed against a Hamiltonian that would rotate it. The loss $1-\kappa$ is the imperfection of a real measurement, a small probability per measurement of destroying or misplacing the system regardless of its state; in the experiment of Worked example 3 optical pumping by the measurement pulses plays this role.

---

## Problem 3 ★ The proton-precession magnetometer

**(a)** $\hat H = -\gamma_pB\,\tfrac{\hbar}{2}\sigma_z = \tfrac{\hbar}{2}\boldsymbol\Omega\cdot\boldsymbol\sigma$ with $\bar\varepsilon=0$ and $\boldsymbol\Omega = (0,0,-\gamma_pB)$. The state $\lvert 0\rangle$ (spin along $\mathbf B$) has the lower energy, as it should for a positive magnetic moment. The precession frequency is

$$
f_L = \frac{\gamma_p}{2\pi}B = 42.577\times10^{6}\ \text{Hz/T}\times48.0\times10^{-6}\ \text{T} = 2043.7\ \text{Hz},
$$

or $\omega_L = 1.284\times10^{4}$ rad/s, with period 0.489 ms.

**(b)** Equation (8.5) with $\boldsymbol\Omega = -\omega_L\hat{\mathbf z}$ and $\mathbf r(0) = \hat{\mathbf x}$: $\dot r_x = \omega_Lr_y$, $\dot r_y = -\omega_Lr_x$, $\dot r_z=0$, so

$$
\mathbf r(t) = (\cos\omega_Lt,\ -\sin\omega_Lt,\ 0).
$$

The vector rotates clockwise as seen looking down the $z$ axis from above, that is, left-handedly about $\mathbf B$, the sense of the classical equation $d\boldsymbol\mu/dt = \gamma\boldsymbol\mu\times\mathbf B$ with $\gamma>0$. By the rule $p(\pm1) = \tfrac12(1\pm\hat{\mathbf n}\cdot\mathbf r)$ with $\hat{\mathbf n}=\hat{\mathbf x}$,

$$
p(\sigma_x=+1) = \tfrac12(1+\cos\omega_Lt) = \cos^2(\omega_Lt/2).
$$

Each proton, measured, gives $\pm1$; the pickup coil senses the ensemble average $\langle\sigma_x\rangle = \cos\omega_Lt$ of some $10^{25}$ protons, which is why the signal looks like a classical rotating magnetisation.

**(c)** $\delta f = (\gamma_p/2\pi)\,\delta B = 42.577\times10^{6}\times10^{-9} = 0.0426$ Hz per nT. A resolution of $1/T_{\rm rec}$ would need $T_{\rm rec} = 23.5$ s. Real instruments do far better because $1/T_{\rm rec}$ is the resolution limit for separating two unknown spectral lines, not the precision with which the frequency of a single sinusoid of known form can be estimated. That precision scales as $1/(\text{SNR}\times T_{\rm rec})$ up to numerical factors, so with a signal-to-noise ratio of a few hundred, a record of about a second (limited by the transverse relaxation of the liquid and by field gradients across the sensor) gives sub-nanotesla precision. This is the same reason an arrival time can be picked to a small fraction of the dominant period.

**(d)** $\hbar\gamma_pB = hf_L = 6.6261\times10^{-34}\times2043.7 = 1.354\times10^{-30}$ J $=8.45\times10^{-12}$ eV. With $k_BT = 0.02585$ eV at 300 K the polarisation is $\tanh(hf_L/2k_BT)\approx hf_L/2k_BT = 1.63\times10^{-10}$. In 10 mT the Larmor frequency is 425.8 kHz, $hf = 1.76\times10^{-9}$ eV, and the polarisation is $3.4\times10^{-8}$, larger by the field ratio 208. Thermal equilibrium in the Earth's field leaves the "up" and "down" populations equal to about two parts in $10^{10}$, so the net magnetisation is tiny and, more to the point, it lies along $\mathbf B$ and does not precess. The polarising field both enlarges the magnetisation two-hundred-fold and, being perpendicular to $\mathbf B$, leaves it transverse when switched off, so that there is a precessing signal to detect. In the language of section 8, the polarising pulse prepares Bloch vectors on the equator.

---

## Problem 4 ★★ Momentum on an interval and on a half-line

**(a)** Integrating by parts,

$$
\langle\phi\vert\hat p\psi\rangle = \int_0^L\phi^*(-i\hbar\psi')\,dx = -i\hbar\bigl[\phi^*\psi\bigr]_0^L+\int_0^L(-i\hbar\phi')^*\psi\,dx = -i\hbar\bigl[\phi^*(L)\psi(L)-\phi^*(0)\psi(0)\bigr]+\langle\hat p\phi\vert\psi\rangle,
$$

which is (2.4). If both functions obey $\psi(L)=e^{i\alpha}\psi(0)$, then $\phi^*(L)\psi(L) = e^{-i\alpha}\phi^*(0)\,e^{i\alpha}\psi(0) = \phi^*(0)\psi(0)$ and the boundary term vanishes.

Eigenfunctions: $-i\hbar\psi' = p\psi$ gives $\psi = Ce^{ipx/\hbar}$, and the boundary condition requires $e^{ipL/\hbar} = e^{i\alpha}$, so

$$
p_n = \frac{(2\pi n+\alpha)\hbar}{L},\quad n\in\mathbb{Z},\qquad \psi_n(x) = \frac{1}{\sqrt L}e^{ip_nx/\hbar}.
$$

Orthogonality: $\langle\psi_m\vert\psi_n\rangle = \tfrac1L\int_0^Le^{2\pi i(n-m)x/L}dx = \delta_{mn}$; the $\alpha$-dependent phases cancel. These functions are $e^{i\alpha x/L}$ times the Fourier basis, so they are complete. The operator has a complete orthonormal set of eigenfunctions in its domain with real eigenvalues: it is self-adjoint. Different $\alpha$ give different spectra, hence physically different observables.

**(b)** With $\psi(0)=\psi(L)=0$ for every function in the domain, the boundary term in (2.4) vanishes when $\phi$ is also in the domain, so the operator is symmetric. An eigenfunction would have to be $Ce^{ipx/\hbar}$, which never vanishes, so the only solution satisfying the boundary conditions is $C=0$: there are no eigenfunctions.

The adjoint is defined on all $\phi$ for which $\langle\phi\vert\hat p\psi\rangle = \langle\hat p^\dagger\phi\vert\psi\rangle$ holds for every $\psi$ in the domain of $\hat p$. Because $\psi$ vanishes at both ends, the boundary term in (2.4) is zero whatever $\phi$ does there. So the domain of $\hat p^\dagger$ has no boundary condition, and it is strictly larger than the domain of $\hat p$: the operator is not self-adjoint. On that larger domain, $e^{ikx}$ is square-integrable on $[0,L]$ for every complex $k$, and $\hat p^\dagger e^{ikx} = \hbar k\,e^{ikx}$. Every complex number is an eigenvalue of $\hat p^\dagger$.

An observable needs a real spectrum and a spectral decomposition. $\hat p$ on this domain has no eigenvectors, and its adjoint has complex eigenvalues with non-orthogonal eigenvectors; neither supports the Born rule. The Dirichlet "momentum" is not an observable. (It has self-adjoint extensions, namely the operators of part (a), but each of those has a different domain.)

**(c)** With $\psi(0)=0$ and $\psi\to0$ at infinity, the boundary term is again zero for any $\phi$, so the adjoint acts as $-i\hbar\,d/dx$ with no condition at $x=0$. Its eigenvalue equation $-i\hbar\phi' = \lambda\phi$ has the solution $\phi = e^{i\lambda x/\hbar}$. For $\lambda = +i\hbar\kappa$ this is $e^{-\kappa x}$, normalisable on $[0,\infty)$. For $\lambda=-i\hbar\kappa$ it is $e^{+\kappa x}$, not normalisable. So $+i\hbar\kappa$ is an eigenvalue of the adjoint and $-i\hbar\kappa$ is not. In von Neumann's theory the dimensions of these two solution spaces (the deficiency indices, here 1 and 0) must be equal for a self-adjoint extension to exist. They are not.

**(d)** By section 7.1 a momentum observable exists exactly when translations form a one-parameter unitary group. On a half-line a translation to the right, $\psi(x)\to\psi(x-a)$ for $x\ge a$ and $0$ for $x<a$, preserves the norm but is not invertible within the space: its would-be inverse, a translation to the left, pushes part of the wavefunction through the wall and loses it. Translations to the right form a semigroup of isometries, not a group of unitaries, so Stone's theorem supplies no self-adjoint generator. The eigenvalue $+i\hbar\kappa$ with eigenfunction $e^{-\kappa x}$ is the trace of this: under left translation that function simply decays, $e^{-\kappa(x+a)} = e^{-\kappa a}e^{-\kappa x}$.

**(e)** The solutions of $-(\hbar^2/2m)\psi'' = E\psi$ with $\psi(0)=\psi(L)=0$ are

$$
\psi_n(x) = \sqrt{\frac2L}\sin\frac{n\pi x}{L},\qquad E_n = \frac{\hbar^2\pi^2n^2}{2mL^2},\qquad n=1,2,\dots
$$

They are orthonormal and complete (the Fourier sine series), lie in the domain, and have real eigenvalues: $\hat H$ is self-adjoint. There is no contradiction because this $\hat H$ is not the square of a self-adjoint momentum. Writing $\hat p_0$ for the Dirichlet operator of part (b), $\hat H = \hat p_0^\dagger\hat p_0/2m$: first differentiate a function that vanishes at the ends (domain of $\hat p_0$), then differentiate the result with no boundary condition (domain of $\hat p_0^\dagger$). A product of that form is always self-adjoint and non-negative, even when $\hat p_0$ is not self-adjoint. Squaring one of the genuine momentum operators of part (a) gives a different Hamiltonian, the particle on a ring with a twist $\alpha$, with a different spectrum. The physical lesson is that a particle in a box has a sharp energy without having a sharp momentum, and that "momentum in the box" is not even a well-defined question until one says which self-adjoint operator is meant. In practice one uses the momentum operator of the whole line, with the wavefunction extended by zero; the momentum distribution of $\psi_n$ is then continuous, with two broad peaks near $\pm n\pi\hbar/L$ (Module 03).

---

## Problem 5 ★★ Uncertainty relations on the Bloch sphere

**(a)** $\langle\hat A\rangle = \mathbf a\cdot\langle\boldsymbol\sigma\rangle = \mathbf a\cdot\mathbf r$. From the product identity with $\mathbf b=\mathbf a$, $\hat A^2 = \mathbb{1}$, so $(\Delta A)^2 = 1-(\mathbf a\cdot\mathbf r)^2$. The same identity gives $\hat A\hat B = (\mathbf a\cdot\mathbf b)\mathbb{1}+i(\mathbf a\times\mathbf b)\cdot\boldsymbol\sigma$; exchanging $\mathbf a$ and $\mathbf b$ changes the sign of the cross product, so

$$
\tfrac12\{\hat A,\hat B\} = (\mathbf a\cdot\mathbf b)\mathbb{1},\qquad \tfrac{1}{2i}[\hat A,\hat B] = (\mathbf a\times\mathbf b)\cdot\boldsymbol\sigma .
$$

Taking expectation values, $\operatorname{Cov}(A,B) = \mathbf a\cdot\mathbf b-(\mathbf a\cdot\mathbf r)(\mathbf b\cdot\mathbf r)$ and $\tfrac{1}{2i}\langle[\hat A,\hat B]\rangle = (\mathbf a\times\mathbf b)\cdot\mathbf r$.

**(b)** Write $u = \mathbf a\cdot\mathbf r$, $v=\mathbf b\cdot\mathbf r$, $w=\mathbf a\cdot\mathbf b$, $R^2=\lvert\mathbf r\rvert^2$. The Gram matrix of $(\mathbf a,\mathbf b,\mathbf r)$ and its determinant are

$$
G = \begin{pmatrix}1&w&u\\w&1&v\\u&v&R^2\end{pmatrix},\qquad \det G = R^2-v^2-w^2R^2+2uvw-u^2 .
$$

Then

$$
\begin{aligned}
(\Delta A)^2(\Delta B)^2-\operatorname{Cov}^2-\det G
&= (1-u^2)(1-v^2)-(w-uv)^2-\bigl(R^2-v^2-w^2R^2+2uvw-u^2\bigr)\\
&= 1-u^2-v^2+u^2v^2-w^2+2uvw-u^2v^2-R^2+v^2+w^2R^2-2uvw+u^2\\
&= 1-w^2-R^2+w^2R^2 = (1-R^2)(1-w^2).
\end{aligned}
$$

For a pure state $R=1$ and the right-hand side is zero: the Schrödinger relation is an equality for every pure state and every pair of spin components. (It is also an equality when $w=\pm1$, that is, when $\hat B=\pm\hat A$, trivially.)

**(c)** With $\mathbf a=\hat{\mathbf x}$, $\mathbf b=\hat{\mathbf y}$: $w=0$, $\operatorname{Cov} = -r_xr_y$, commutator term $r_z$. Since the Schrödinger relation is already saturated, the Robertson relation is saturated exactly when the covariance vanishes, $r_xr_y=0$: the two great circles $r_x=0$ (the $y$–$z$ meridian) and $r_y=0$ (the $x$–$z$ meridian). On $r_y=0$, for instance, $\Delta\sigma_y=1$ and $\Delta\sigma_x = \lvert r_z\rvert$, so $\Delta\sigma_x\Delta\sigma_y = \lvert r_z\rvert$.

The Robertson bound $\lvert r_z\rvert$ is zero on the equator. There $\mathbf r = (\cos\phi,\sin\phi,0)$ and $\Delta\sigma_x\Delta\sigma_y = \lvert\sin\phi\cos\phi\rvert = \tfrac12\lvert\sin2\phi\rvert$, which is nonzero except at the four points $\pm\hat{\mathbf x},\pm\hat{\mathbf y}$ (eigenstates of one of the two observables). The Robertson relation is trivially true on the whole equator and conveys nothing there.

Numerical check, $\theta=60°$, $\phi=45°$: $\mathbf r = (0.612,0.612,0.500)$. $(\Delta A)^2=(\Delta B)^2 = 1-0.375 = 0.625$; $\operatorname{Cov} = -0.375$; commutator term $0.500$. Left side of (5.1): $0.625^2 = 0.3906$. Right side: $0.375^2+0.500^2 = 0.1406+0.2500 = 0.3906$. Equality holds. Robertson: $0.625\ge0.500$, a strict inequality because the covariance is not zero.

**(d)** For $\lvert\mathbf r\rvert<1$ the right-hand side of the identity is strictly positive unless $\hat B=\pm\hat A$. Mixed states never saturate the Schrödinger relation: classical uncertainty about which pure state was prepared adds variance beyond the quantum minimum. For the maximally mixed state, $\mathbf r=0$, the variances are both 1, the covariance is $\mathbf a\cdot\mathbf b$, the commutator term is zero, and the excess is $1-(\mathbf a\cdot\mathbf b)^2$.

---

## Problem 6 ★★ Chirped Gaussians: vibroseis and delta-kick collimation

**(a)** With $x_0=p_0=0$, $\lvert\psi\rvert^2 = (2\pi\sigma^2)^{-1/2}e^{-x^2/2\sigma^2}$, a normal density of variance $\sigma^2$: $\langle\hat x\rangle=0$, $\Delta x=\sigma$. Differentiating,

$$
\hat p\psi = -i\hbar\psi' = -i\hbar\left[-\frac{(1-i\beta)x}{2\sigma^2}\right]\psi = \frac{\hbar}{2\sigma^2}(\beta+i)\,x\,\psi\equiv\lambda x\psi .
$$

So $\langle\hat p\rangle = \lambda\langle\hat x\rangle = 0$; $\langle\hat p^2\rangle = \lVert\hat p\psi\rVert^2 = \lvert\lambda\rvert^2\langle\hat x^2\rangle = \dfrac{\hbar^2(1+\beta^2)}{4\sigma^4}\sigma^2$, giving $\Delta p = \dfrac{\hbar}{2\sigma}\sqrt{1+\beta^2}$. For the covariance, $\langle\hat x\hat p\rangle = \lambda\langle\hat x^2\rangle = \lambda\sigma^2$ and $\langle\hat p\hat x\rangle = \langle\hat x\hat p\rangle^*$, so $\operatorname{Cov}(x,p) = \operatorname{Re}(\lambda)\sigma^2 = \hbar\beta/2$. (The imaginary part gives $\tfrac{1}{2i}\langle[\hat x,\hat p]\rangle = \hbar/2$, as it must.) Finally $(\Delta x)^2(\Delta p)^2-\operatorname{Cov}^2 = \tfrac{\hbar^2}{4}(1+\beta^2)-\tfrac{\hbar^2\beta^2}{4} = \tfrac{\hbar^2}{4}$. This is (5.5).

**(b)** Comparing $\exp[i\tfrac12\kappa t^2]$ with the chirp factor $\exp[i\beta t^2/4\sigma_t^2]$ of (5.4) gives $\beta = 2\kappa\sigma_t^2$. With $\kappa = 2\pi\times6 = 37.70\ \text{rad/s}^2$ and $\sigma_t=3$ s:

- $\beta = 2\times37.70\times9 = 679$;
- $\sigma_\omega = \sqrt{1+\beta^2}/2\sigma_t = 113.1$ rad/s, that is 18.0 Hz;
- $\sigma_t\sigma_\omega = \tfrac12\sqrt{1+\beta^2} = 339$, against the Fourier limit of $\tfrac12$;
- removing the spectral phase while keeping $\lvert S(\omega)\rvert$ gives the transform-limited pulse with that bandwidth, of rms duration $1/2\sigma_\omega = 4.42$ ms. The compression ratio is $3\ \text{s}/4.42\ \text{ms} = 679 = \sqrt{1+\beta^2}$;
- correlation with the pilot multiplies the spectrum by $S^*(\omega)$. It removes the phase but also squares the amplitude spectrum: the Klauder wavelet has amplitude spectrum $\lvert S(\omega)\rvert^2\propto\exp[-(\omega-\omega_c)^2/2\sigma_\omega^2]$, which is narrower than $\lvert S\rvert$ by $\sqrt2$ in rms terms. Its inverse transform is proportional to $\exp(-\sigma_\omega^2t^2/2)$, whose squared modulus has rms duration $1/\sqrt2\,\sigma_\omega = 6.25$ ms. The wavelet is zero-phase and sits at the Fourier limit of its own, narrower, spectrum. Spectral whitening (deconvolution) is what recovers the factor $\sqrt2$.

**(c)** $m = 86.909\times1.6605\times10^{-27} = 1.4431\times10^{-25}$ kg.

- $\tau = 2m\sigma_0^2/\hbar = 2\times1.4431\times10^{-25}\times10^{-12}/1.0546\times10^{-34} = 2.74$ ms;
- $\beta = t/\tau = 36.5$;
- $\sigma(t) = \sigma_0\sqrt{1+\beta^2} = 36.6$ µm;
- $\Delta v = \Delta p/m = \hbar/2m\sigma_0 = 0.365$ mm/s, unchanged by free flight.

**(d)** After the kick the state is an unchirped Gaussian of width $\sigma(t)$, a minimum-uncertainty state with $\Delta p = \hbar/2\sigma(t)$. So $\Delta v' = \Delta v/\sqrt{1+\beta^2} = 10.0$ µm/s. Effective temperatures: before, $T_{\rm eff} = m(\Delta v)^2/k_B = 1.40$ nK; after, $1.04$ pK, lower by the factor $1+\beta^2 = 1336$. No entropy has been removed; the phase-space area is still $\hbar/2$. The kick has traded a narrow position distribution with a broad momentum distribution for the reverse. Experiments with this technique have reported effective temperatures of tens of picokelvin (Kovachy et al., Phys. Rev. Lett. 114, 143004 (2015), in two dimensions); a real cloud is not a single-particle Gaussian, and interactions and lens aberrations set the limit.

*Same and not the same.* Both operations multiply by a pure quadratic phase and so bring a chirped Gaussian back to the Fourier limit without changing one of its two marginal distributions. They differ in which marginal is kept. The phase part of pilot correlation acts in the frequency domain: $\lvert S(\omega)\rvert$ is unchanged and the signal is compressed in time, to $1/2\sigma_\omega$. (The accompanying amplitude weighting by $\lvert S\rvert$ is a filter and has no unitary counterpart in the matter-wave case.) The delta kick applies the phase in the position domain: $\lvert\psi(x)\rvert$ is unchanged and the wavefunction is compressed in momentum, to $\hbar/2\sigma$. The time-domain counterpart of the delta kick is de-chirping (multiplying the record by the conjugate sweep, which turns each arrival into a narrow-band tone), and the matter-wave counterpart of pilot correlation is undoing the free-flight phase $e^{-ip^2t/2m\hbar}$ in momentum space, which would refocus the atom to its original 1 µm.

---

## Problem 7 ★★ Mandelstam–Tamm bounds for ammonia and for a free electron

**(a)** The energy distribution is $E_0-A$ with probability $\cos^2\alpha$ and $E_0+A$ with probability $\sin^2\alpha$. Its mean is $E_0-A\cos2\alpha$ and its variance is $A^2-A^2\cos^22\alpha$, so

$$
\Delta E = A\lvert\sin2\alpha\rvert\equiv As .
$$

The survival amplitude is $\langle\psi(0)\vert\psi(t)\rangle = e^{-iE_0t/\hbar}\bigl[\cos^2\alpha\,e^{iAt/\hbar}+\sin^2\alpha\,e^{-iAt/\hbar}\bigr] = e^{-iE_0t/\hbar}\bigl[\cos x+i\cos2\alpha\sin x\bigr]$ with $x = At/\hbar$, so

$$
S(t) = \cos^2x+\cos^22\alpha\,\sin^2x = 1-s^2\sin^2x .
$$

The claim $S\ge\cos^2(sx)$ is equivalent to $\sin^2(sx)\ge s^2\sin^2x$ on $0\le sx\le\pi/2$, that is, to $\sin(sx)\ge s\lvert\sin x\rvert$ there. For $0\le x\le\pi$ this is concavity of the sine on $[0,\pi]$: $\sin\bigl(s\cdot x+(1-s)\cdot0\bigr)\ge s\sin x+(1-s)\sin0$. For $x>\pi$ (possible within the range only if $s\le\tfrac12$) we have $s\pi\le sx\le\pi/2$, so $\sin(sx)\ge\sin(s\pi)\ge2s\ge s\ge s\lvert\sin x\rvert$, using $\sin y\ge2y/\pi$ on $[0,\pi/2]$. This proves the bound.

Equality for all $t$ in the range requires $\sin(sx) = s\sin x$ identically, which holds only for $s=1$ (and trivially $s=0$, a stationary state). So the bound is saturated by equal-weight superpositions, $\alpha=\pi/4$ or $3\pi/4$. The minimum of $S$ is $1-s^2 = \cos^22\alpha$, which is zero only for $s=1$: only an equal superposition ever becomes orthogonal to itself.

**(b)** $\lvert L\rangle$ has $s=1$, $\Delta E=A$, and $S(t)=\cos^2(At/\hbar)$, which first vanishes at $t=\pi\hbar/2A$. With $2A = h\nu$:

$$
t_{L\to R} = \frac{\pi\hbar}{2A} = \frac{\pi\hbar}{h\nu} = \frac{1}{2\nu} = \frac{1}{2\times23.870\times10^{9}\ \text{Hz}} = 20.9\ \text{ps}.
$$

The bound (6.8) gives $t_\perp\ge\pi\hbar/2\Delta E$, the same expression. The ammonia inversion runs at the quantum speed limit.

**(c)** In momentum space the state is $\lvert\tilde\psi(p)\rvert^2 = (2\pi\sigma_p^2)^{-1/2}e^{-p^2/2\sigma_p^2}$ with $\sigma_p = \hbar/2\sigma_0$. For a Gaussian $\langle p^2\rangle=\sigma_p^2$ and $\langle p^4\rangle = 3\sigma_p^4$, so with $E=p^2/2m$

$$
(\Delta E)^2 = \frac{\langle p^4\rangle-\langle p^2\rangle^2}{4m^2} = \frac{\sigma_p^4}{2m^2},\qquad
\Delta E = \frac{\sigma_p^2}{\sqrt2\,m} = \frac{\hbar^2}{4\sqrt2\,m\sigma_0^2} = \frac{\hbar}{2\sqrt2\,\tau}.
$$

The survival amplitude is a Gaussian integral:

$$
\langle\psi(0)\vert\psi(t)\rangle = \int\lvert\tilde\psi(p)\rvert^2e^{-ip^2t/2m\hbar}\,dp = \left(1+\frac{i\sigma_p^2t}{m\hbar}\right)^{-1/2} = \left(1+\frac{it}{2\tau}\right)^{-1/2},
$$

since $\sigma_p^2/m\hbar = \hbar/4m\sigma_0^2 = 1/2\tau$. Hence $S(t) = [1+(t/2\tau)^2]^{-1/2}$.

Numbers for $\sigma_0=1.0$ nm: $\tau = 2m_e\sigma_0^2/\hbar = 17.3$ fs; $\Delta E = \hbar/2\sqrt2\tau = 2.158\times10^{-21}$ J $= 13.5$ meV (the mean kinetic energy is $\sigma_p^2/2m = 9.5$ meV); and $\pi\hbar/2\Delta E = \sqrt2\,\pi\,\tau = 76.8$ fs.

Short times: $S\approx1-t^2/8\tau^2$, and $(\Delta E\,t/\hbar)^2 = t^2/8\tau^2$, in agreement with (6.9).

Is the bound informative? It is correct but loose. At $t=76.8$ fs, where the bound allows orthogonality, $S = [1+(2.22)^2]^{-1/2} = 0.41$, and $S$ never reaches zero at all: it decays as $2\tau/t$. A spreading packet always retains some overlap with its initial self. The Mandelstam–Tamm bound is tight for the two-level problem because there all of the energy uncertainty goes into rotating the state along a single great circle. Here the state moves through an infinite-dimensional space and "wastes" energy spread on directions that do not reduce the overlap as fast. The bound captures the initial curvature exactly, and that is the part the Zeno effect uses.

---

## Problem 8 ★★ Heisenberg picture and the standard quantum limit

**(a)** By (6.2), $d\hat p_H/dt = (i/\hbar)[\hat H,\hat p_H]=0$ and $d\hat x_H/dt = (i/\hbar)[\hat p^2/2m,\hat x_H] = \hat p_H/m$. So $\hat p_H(t)=\hat p$ and $\hat x_H(t) = \hat x+\hat pt/m$. Subtracting means, $\delta\hat x_H(t) = \delta\hat x+\delta\hat p\,t/m$, and

$$
(\Delta x)_t^2 = \langle(\delta\hat x+\delta\hat pt/m)^2\rangle = \langle\delta\hat x^2\rangle+\frac tm\langle\delta\hat x\delta\hat p+\delta\hat p\delta\hat x\rangle+\frac{t^2}{m^2}\langle\delta\hat p^2\rangle
  = (\Delta x)_0^2+\frac{2t}{m}\operatorname{Cov}(x,p)_0+\frac{t^2}{m^2}(\Delta p)_0^2 .
$$

The state never had to be propagated. This is the classical formula for the spread of a cloud of free particles; the quantum input is the constraint (5.1) linking the three initial moments.

**(b)** For an unchirped Gaussian, $\operatorname{Cov}=0$ and $\Delta p = \hbar/2\sigma_0$, so $(\Delta x)_t^2 = \sigma_0^2+\hbar^2t^2/4m^2\sigma_0^2$. Minimising over $\sigma_0^2$: $1-\hbar^2t^2/4m^2\sigma_0^4=0$, so

$$
\sigma_0^2 = \frac{\hbar t}{2m},\qquad (\Delta x)_{t,\min} = \sqrt{\frac{\hbar t}{m}} .
$$

The optimum initial width is $1/\sqrt2$ of the final width. Narrower initial packets spread faster and end up wider.

**(c)** (i) $\sqrt{1.0546\times10^{-34}\times0.010/40} = 1.6\times10^{-19}$ m. (ii) $m = 1.4431\times10^{-25}$ kg: $\sqrt{1.0546\times10^{-34}\times0.10/1.4431\times10^{-25}} = 8.5\times10^{-6}$ m $=8.5$ µm.

The 8.5 µm does not limit the gravimeter. An atom interferometer does not measure $g$ by locating the atom at two times. It measures the phase difference between two paths, which depends on the acceleration through $k_{\rm eff}gT^2$ ($k_{\rm eff}$ the effective wavevector of the light pulses, $T$ the pulse separation) and is the same for every part of the wave packet in a uniform field. The spreading of the packet matters only through secondary effects such as wavefront curvature and field gradients across the cloud. The fundamental noise is the projection noise (3.5) of counting $N$ atoms in two output ports (Module 17). For the mirror, by contrast, (i) is the relevant scale: an interferometer that monitors the mirror's position continuously is subject to this back-action limit unless it uses correlated (squeezed) light, which builds in exactly the position–momentum correlations of part (d).

**(d)** For (5.4) at $t=0$: $(\Delta x)_0=\sigma$, $\operatorname{Cov}_0 = \hbar\beta/2$, $(\Delta p)_0^2 = \hbar^2(1+\beta^2)/4\sigma^2$. With $\tau_\sigma = 2m\sigma^2/\hbar$ and $u=t/\tau_\sigma$, part (a) gives

$$
(\Delta x)_t^2 = \sigma^2\left[1+2\beta u+(1+\beta^2)u^2\right] = \sigma^2\left[(1+\beta u)^2+u^2\right].
$$

For $\beta<0$ the bracket decreases at first, with its minimum at $u^* = -\beta/(1+\beta^2)$, where it equals $1/(1+\beta^2)$. So $(\Delta x)_{\min} = \sigma/\sqrt{1+\beta^2}$: the packet focuses before it spreads, like a converging beam reaching its waist.

Consistency with (6.5): at $t^* = u^*\tau_\sigma$, the bound is $\hbar t^*/2m = \sigma^2\lvert\beta\rvert/(1+\beta^2)$, while the actual product is $\Delta x(0)\,\Delta x(t^*) = \sigma^2/\sqrt{1+\beta^2}$. Since $\sqrt{1+\beta^2}\ge\lvert\beta\rvert$, the product exceeds the bound. Relation (6.5) limits the *product* of the two position uncertainties, not the later one alone; a contractive state makes the later position sharp at the price of a wide earlier one. The "standard quantum limit" of (b) assumed no initial correlation and is not a bound on what quantum mechanics allows.

---

## Problem 9 ★★ Reactor and accelerator neutrino experiments

**(a)** Phase: $1.267\times2.438\times10^{-3}\times810/2.0 = 1.251$ rad. $\sin^2(1.251) = 0.901$. Survival probability $=1-0.993\times0.901 = 0.105$. The first maximum is where the phase is $\pi/2$: $E = 1.267\times2.438\times10^{-3}\times810/(\pi/2) = 1.59$ GeV. NOvA's 2 GeV beam sits slightly above the maximum.

**(b)** Far: phase $=1.267\times2.513\times10^{-3}\times1650/4.0 = 1.313$ rad ($L$ in m and $E$ in MeV have the same ratio as km and GeV); $\sin^2 = 0.936$; $1-P_{ee} = 0.0866\times0.936 = 0.081$. Near: phase $=0.398$ rad; $\sin^2=0.150$; $1-P_{ee} = 0.013$.

The signal is an 8 per cent deficit. The absolute antineutrino flux and spectrum of a reactor are predicted only to several per cent, and absolute detector efficiencies are comparably uncertain, so a single detector could not establish the deficit. Identical detectors near and far measure a ratio in which the flux and most efficiency uncertainties cancel; the near detector, where oscillation has barely begun, calibrates the source. This is a differential measurement in the same spirit as a gradiometer.

**(c)** For $pc\gg mc^2$, $v = pc^2/E_i$ and $E_i\approx pc+m_i^2c^4/2pc$, so $v_i/c\approx1-m_i^2c^4/2E^2$ and $\Delta v/c = \Delta m^2c^4/2E^2$. With $\Delta m^2_{31}c^4 = 2.513\times10^{-3}$ eV² and $E=4\times10^6$ eV:

$$
\frac{\Delta v}{c} = \frac{2.513\times10^{-3}}{2\times1.6\times10^{13}} = 7.9\times10^{-17},\qquad
\Delta x = \frac{\Delta v}{c}L = 7.9\times10^{-17}\times5.25\times10^{4}\ \text{m} = 4.1\times10^{-12}\ \text{m}.
$$

After 52.5 km the two mass components are 4 pm apart. They can interfere at the detector only if their wave packets still overlap, so the packet must be much longer than 4 pm along the direction of flight. (Equivalently, the detector must not resolve the arrival-time difference of $10^{-20}$ s, and the source must not have fixed the energy to better than the splitting.) Four picometres is a thousand nuclear radii and a few per cent of an atomic spacing, so the requirement is not trivially met. The actual packet size is set by how well the emitting nucleus is localised and is not known from first principles; reactor data show no sign of the damping that decoherence would produce (as of 2025).

**(d)** Phase at 3 MeV: $1.267\times2.513\times10^{-3}\times52500/3.0 = 55.7$ rad $=17.7\,\pi$, so the fast term $\sin^2\phi$ has been through nearly eighteen cycles. The phase is proportional to $1/E$, so $\lvert d\phi/dE\rvert = \phi/E$, and one cycle of $\sin^2\phi$ (a phase change of $\pi$) corresponds to

$$
\delta E = \frac{\pi E}{\phi} = \frac{\pi\times3.0}{55.7} = 0.17\ \text{MeV},\qquad\frac{\delta E}{E} = 5.6\%.
$$

A resolution of $3\%/\sqrt3 = 1.7\%$ at 3 MeV is 0.052 MeV, about a third of a cycle. The fast ripple survives smearing with reduced contrast. With a resolution of 6 per cent it would be washed out, as in panel (a) of the neutrino figure. This is why JUNO's energy resolution was its central design requirement: the mass ordering is encoded in a small shift of this ripple pattern.

---

## Problem 10 ★★ The matter resonance inside the Earth

**(a)** With $k = \Delta m^2c^4/4E$, the Hamiltonian in the basis $(\nu_e,\nu_x)$, dropping multiples of the identity, is

$$
\hat H = \begin{pmatrix}-k\cos2\theta+V & k\sin2\theta\\ k\sin2\theta & k\cos2\theta\end{pmatrix}.
$$

In the notation of (8.3) and (8.6): $\Delta = E_0-E_1 = V-2k\cos2\theta = -2k(\cos2\theta-a)$ with $a = V/2k = 2EV/\Delta m^2c^4$, and $W = k\sin2\theta$. Then

$$
E_+-E_- = \sqrt{\Delta^2+4W^2} = 2k\sqrt{(\cos2\theta-a)^2+\sin^22\theta} = \frac{\Delta m^2c^4}{2E}\sqrt{(\cos2\theta-a)^2+\sin^22\theta}.
$$

The rotation axis makes an angle $\vartheta$ with the flavour axis where $\sin^2\vartheta = 4W^2/(\Delta^2+4W^2)$. The eigenstates are at half that angle from the flavour states, so $\vartheta = 2\theta_m$ (compare the vacuum case, $a=0$, where $\vartheta=2\theta$), and

$$
\sin^22\theta_m = \frac{\sin^22\theta}{(\cos2\theta-a)^2+\sin^22\theta}.
$$

*Resonance:* $a=\cos2\theta$, that is $2EV = \Delta m^2c^4\cos2\theta$, where $\sin^22\theta_m=1$ whatever the vacuum angle. *Minimum gap:* $(\Delta m^2c^4/2E)\sin2\theta$, smaller than the vacuum splitting by $\sin2\theta$. *Width:* $\sin^22\theta_m=\tfrac12$ where $\lvert\cos2\theta-a\rvert = \sin2\theta$, so the full width in $a$ is $2\sin2\theta$ and the relative width is $2\tan2\theta$. This is the Lorentzian of section 8.4, with $2\lvert W\rvert$ replaced by $2k\sin2\theta$.

**(b)** $\sin2\theta_{13} = \sqrt{4\times0.02215\times0.97785} = 0.2943$, $\cos2\theta_{13} = 0.9557$, $\tan2\theta_{13}=0.3080$. The resonance energy is $E_{\rm res} = \Delta m^2c^4\cos2\theta/2V$ and, at fixed density, $a\propto E$, so the full width in energy is $2\tan2\theta\,E_{\rm res} = 0.616\,E_{\rm res}$.

| Layer | $\rho Y_e$ (g/cm³) | $V$ (eV) | $E_{\rm res}$ (GeV) | FWHM (GeV) |
|---|---|---|---|---|
| crust | 1.400 | $1.07\times10^{-13}$ | 11.2 | 6.9 |
| mantle | 2.232 | $1.70\times10^{-13}$ | 7.05 | 4.3 |
| outer core | 5.137 | $3.92\times10^{-13}$ | 3.06 | 1.9 |

For example, in the mantle $E_{\rm res} = 2.513\times10^{-3}\times0.9557/(2\times1.703\times10^{-13})\ \text{eV} = 7.05\times10^{9}$ eV. The resonances are broad because $\theta_{13}$ is not very small.

**(c)** Chord length: $L = 2\sqrt{6371^2-3480^2} = 10\,673$ km. Vacuum oscillation length at 7.05 GeV: $L_{\rm osc} = 2.480\times7.05/2.513\times10^{-3} = 6958$ km. At resonance the length is $L_{\rm osc}/\sin2\theta = 6958/0.2943 = 23\,640$ km, and the mixing is maximal, so

$$
P(\nu_e\to\nu_x) = \sin^2\!\left(\frac{\pi L}{L_{\rm res}}\right) = \sin^2(1.419) = 0.98 .
$$

In vacuum, for the same $L$ and $E$: phase $=1.267\times2.513\times10^{-3}\times10\,673/7.05 = 4.82$ rad, $P = 0.0866\times\sin^2(4.82) = 0.086$. Matter raises the transition probability from 9 per cent to nearly 100 per cent. The mantle happens to be about the right thickness: the resonant oscillation length is roughly twice the longest mantle chord, so a traversal is close to half a cycle. (The real mantle is not uniform, and a full calculation integrates through the PREM density profile, but the conclusion stands: $\nu_e$ appearance for mantle-crossing neutrinos is strongly enhanced around 6 to 7 GeV.)

**(d)** The resonance needs $a = \cos2\theta>0$, so $V$ and $\Delta m^2$ must have the same sign. For neutrinos $V>0$: the resonance occurs if $\Delta m^2_{31}>0$ (normal ordering). For antineutrinos $V<0$: it occurs if $\Delta m^2_{31}<0$ (inverted ordering). In each ordering the other species has its mixing *suppressed* below the vacuum value instead. So one measures which of the two, neutrinos or antineutrinos, shows enhanced flavour conversion after crossing the Earth at a few GeV. Vacuum oscillations cannot tell: (W1.3) depends on $\sin^2$ of the phase and is blind to the sign of $\Delta m^2$. Matter supplies a reference sign. This is the avoided crossing of section 8.3 being used as a measuring instrument: on which side of zero the crossing lies reveals the sign of the diabatic slope.

---

## Problem 11 ★★ Strangeness oscillations of neutral kaons

**(a)** In the $(K_S,K_L)$ basis

$$
\hat H_{\rm eff} = \begin{pmatrix}m_Sc^2-\tfrac{i}{2}\hbar\Gamma_S & 0\\0 & m_Lc^2-\tfrac{i}{2}\hbar\Gamma_L\end{pmatrix},
$$

so that $e^{-i\hat H_{\rm eff}t/\hbar}$ reproduces the stated evolution. It is not Hermitian because its eigenvalues are complex. The norm is not conserved: $\tfrac{d}{dt}\langle\psi\vert\psi\rangle = -\langle\psi\vert\hat\Gamma\vert\psi\rangle\le0$, with $\hat\Gamma$ the diagonal matrix of decay rates. The missing probability is the probability that the kaon has decayed, to two or three pions or to a pion, a lepton and a neutrino. The full Hamiltonian, acting on the kaon and all its decay products, is Hermitian and the full evolution unitary. $\hat H_{\rm eff}$ is what remains after the decay channels are eliminated, and it is valid when the decays are well described as exponential. This is the quantum version of a leaky mode with complex eigenfrequency.

**(b)** $\lvert K^0\rangle = (\lvert K_S\rangle+\lvert K_L\rangle)/\sqrt2$ evolves to $\tfrac{1}{\sqrt2}\bigl(e_S\lvert K_S\rangle+e_L\lvert K_L\rangle\bigr)$ with $e_j = e^{-im_jc^2t/\hbar-\Gamma_jt/2}$. Using $\langle K^0\vert K_{S,L}\rangle = \tfrac{1}{\sqrt2}$ and $\langle\bar K^0\vert K_{S,L}\rangle = \pm\tfrac{1}{\sqrt2}$, the amplitudes are $\tfrac12(e_S+e_L)$ for $K^0$ and $\tfrac12(e_S-e_L)$ for $\bar K^0$. Since $\lvert e_j\rvert^2 = e^{-\Gamma_jt}$ and $2\operatorname{Re}(e_S^*e_L) = 2e^{-(\Gamma_S+\Gamma_L)t/2}\cos(\Delta m\,c^2t/\hbar)$,

$$
P(t),\ \bar P(t) = \frac14\left[e^{-\Gamma_St}+e^{-\Gamma_Lt}\pm2e^{-(\Gamma_S+\Gamma_L)t/2}\cos\!\left(\frac{\Delta m\,c^2t}{\hbar}\right)\right],
$$

upper sign for $K^0$. Check: at $t=0$, $P=1$ and $\bar P=0$; with no decay ($\Gamma_j\to0$) they reduce to $\cos^2$ and $\sin^2$ of half the phase, the Rabi formula (8.7) on resonance.

**(c)**

- $\Delta m\,c^2 = \hbar\times0.5293\times10^{10}\ \text{s}^{-1} = 5.582\times10^{-25}$ J $= 3.484\times10^{-6}$ eV.
- $\Delta m/m_K = 3.484\times10^{-6}/497.6\times10^{6} = 7.0\times10^{-15}$.
- Period $= 2\pi/(0.5293\times10^{10}) = 1.187$ ns $=13.3\,\tau_S$.
- Phase per $K_S$ lifetime $= 0.5293\times10^{10}\times8.954\times10^{-11} = 0.474$ rad.

| $t$ | $P$ ($K^0$) | $\bar P$ ($\bar K^0$) | $P+\bar P$ |
|---|---|---|---|
| $\tau_S$ | 0.611 | 0.072 | 0.683 |
| $4\tau_S$ | 0.231 | 0.274 | 0.506 |
| $10\tau_S$ | 0.246 | 0.246 | 0.491 |

For instance at $t=\tau_S$: $e^{-1} = 0.3679$, $e^{-\tau_S/\tau_L} = 0.9983$, interference term $2e^{-0.5009}\cos(0.474) = 2\times0.6060\times0.8898 = 1.0784$; $P = (0.3679+0.9983+1.0784)/4 = 0.611$.

The probabilities are first equal when the cosine vanishes: $t = \pi\hbar/2\Delta m\,c^2 = 2.97\times10^{-10}$ s $=3.31\,\tau_S$, where each equals 0.258. After that $\bar P>P$ for a while (the largest $\bar P$ is 0.279, at $4.7\tau_S$), but by then the interference term is small because the $K_S$ component has mostly decayed. By $10\tau_S$ the beam is an equal mixture of the two strangeness states with total intensity just under one half: a pure $K_L$ beam. The beat is close to critically damped: the damping rate of the interference term, $(\Gamma_S+\Gamma_L)/2 = 0.559\times10^{10}\ \text{s}^{-1}$, slightly exceeds the oscillation angular frequency $0.529\times10^{10}\ \text{s}^{-1}$, so one sees barely half a cycle. That such a damped beat still measures $\Delta m$ to parts in $10^{15}$ of the mass shows the power of interferometry, the same lever by which neutrino oscillations measure $\Delta m^2$.

**(d)** Before the slab, $\lvert K_L\rangle = (\lvert K^0\rangle-\lvert\bar K^0\rangle)/\sqrt2$. After it, the (unnormalised) state is $(f\lvert K^0\rangle-\bar f\lvert\bar K^0\rangle)/\sqrt2$. Substituting $\lvert K^0\rangle = (\lvert K_S\rangle+\lvert K_L\rangle)/\sqrt2$ and $\lvert\bar K^0\rangle = (\lvert K_S\rangle-\lvert K_L\rangle)/\sqrt2$:

$$
\frac{f-\bar f}{2}\lvert K_S\rangle+\frac{f+\bar f}{2}\lvert K_L\rangle .
$$

So $P(K_L) = (0.8)^2 = 0.64$, $P(K_S) = (0.1)^2 = 0.010$, and the remaining 0.35 is absorbed. One per cent of the incident $K_L$ emerge as $K_S$, which then decay to two pions within a few centimetres: short-lived kaons reappear in a beam from which they had long since vanished.

In the Stern–Gerlach language: the first "analyser" is time, which filters out $K_S$ and prepares $K_L$ (like selecting $+x$). The slab interacts in the strangeness basis (like a $z$ analyser that attenuates one output more than the other). The final decay-mode detection analyses in the $K_S$, $K_L$ basis again. A filter in a basis that does not commute with the preparation regenerates the component that the preparation had removed, exactly as in experiment 3 of section 9.1. The coherence of the process shows in the amplitude $(f-\bar f)/2$: regeneration vanishes if matter treats $K^0$ and $\bar K^0$ alike, however strongly it absorbs both.

---

## Problem 12 ★★ The Bloch–Siegert shift (computational)

**(a)** From section 8.5, $\lvert\tilde\psi(t)\rangle = \hat R(t)\lvert\psi(t)\rangle$ with $\hat R(t) = e^{-i\omega t\sigma_z/2}$, so the lab-frame and rotating-frame propagators are related by $\hat U(t) = \hat R^\dagger(t)\hat{\tilde U}(t)$. After one period, $\hat R(T) = e^{-i\pi\sigma_z} = -\mathbb{1}$, so $\hat U_T = -\hat{\tilde U}(T)$. Within the rotating-wave approximation the rotating-frame Hamiltonian is constant, $\tfrac{\hbar}{2}(\delta\sigma_z+\Omega_R\sigma_x)$, with eigenvalues $\pm\tfrac{\hbar}{2}\Omega_{\rm eff}$, so $\hat{\tilde U}(T)$ has eigenvalues $e^{\mp i\Omega_{\rm eff}T/2}$ and $\hat U_T$ has eigenvalues $-e^{\mp i\Omega_{\rm eff}T/2}$. Their sum is $\operatorname{Tr}\hat U_T = -2\cos(\Omega_{\rm eff}T/2)$, whence

$$
\Omega_{\rm eff} = \frac2T\arccos\!\left(-\tfrac12\operatorname{Tr}\hat U_T\right) = \frac{\omega}{\pi}\arccos\!\left(-\tfrac12\operatorname{Tr}\hat U_T\right),
$$

valid while $\Omega_{\rm eff}<\omega$. Beyond the approximation, $\hat U_T$ is still a unitary matrix of unit determinant (the Hamiltonian is traceless), its eigenvalues are still a conjugate pair, and the same formula defines the exact splitting of the Floquet quasi-energies. That splitting is the frequency of the slow population oscillation observed stroboscopically, and its minimum over $\omega$ is the natural definition of resonance: it is where the stroboscopic transfer is complete.

**(b)** A minimal implementation (units with $\omega_0=1$):

```python
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import minimize_scalar

SX = np.array([[0, 1], [1, 0]], dtype=complex)
SZ = np.diag([1.0, -1.0]).astype(complex)
w0 = 1.0                                   # transition angular frequency (unit of frequency)

def omega_eff(w, WR):
    """Quasi-energy splitting from the exact one-period propagator."""
    def rhs(t, y):                         # dU/dt = -i H(t) U,  H/hbar = -(w0/2) sz + WR cos(wt) sx
        H = -0.5 * w0 * SZ + WR * np.cos(w * t) * SX
        return (-1j * H @ y.reshape(2, 2)).ravel()
    sol = solve_ivp(rhs, (0, 2 * np.pi / w), np.eye(2, dtype=complex).ravel(),
                    rtol=1e-11, atol=1e-13, method="DOP853")
    U = sol.y[:, -1].reshape(2, 2)
    return w / np.pi * np.arccos(np.clip(-0.5 * np.trace(U).real, -1, 1))

for WR in (0.02, 0.05, 0.1, 0.2, 0.3):
    res = minimize_scalar(lambda w: omega_eff(w, WR), bounds=(w0 - 0.5 * WR, w0 + 0.5 * WR),
                          method="bounded", options={"xatol": 1e-10})
    print(WR, res.x - w0, WR**2 / 4, res.fun / WR)
```

**(c)** Output:

| $\Omega_R/\omega_0$ | $(\omega_{\rm res}-\omega_0)/\omega_0$ | $\Omega_R^2/4\omega_0^2$ | ratio | $\Omega_{\rm eff,min}/\Omega_R$ |
|---|---|---|---|---|
| 0.02 | $9.998\times10^{-5}$ | $1.000\times10^{-4}$ | 0.9998 | 0.99998 |
| 0.05 | $6.243\times10^{-4}$ | $6.250\times10^{-4}$ | 0.9989 | 0.99984 |
| 0.10 | $2.489\times10^{-3}$ | $2.500\times10^{-3}$ | 0.9956 | 0.99938 |
| 0.20 | $9.827\times10^{-3}$ | $1.000\times10^{-2}$ | 0.9827 | 0.99752 |
| 0.30 | $2.164\times10^{-2}$ | $2.250\times10^{-2}$ | 0.9618 | 0.99447 |

The resonance moves *up* in frequency by $\Omega_R^2/4\omega_0$ to leading order, confirming the Bloch–Siegert formula; the ratio approaches 1 as $\Omega_R/\omega_0\to0$ with a deficit that scales as $(\Omega_R/\omega_0)^2$ (0.44 per cent at 0.1, 1.7 per cent at 0.2). The prediction holds to 1 per cent for $\Omega_R/\omega_0\lesssim0.15$. The last column shows a second effect of the counter-rotating term: the Rabi frequency at resonance is reduced by a relative amount close to $\Omega_R^2/16\omega_0^2$.

A physical reading: seen from the frame co-rotating with the resonant component, the counter-rotating component is a field of strength $\Omega_R$ rotating at $-2\omega$. It is far off resonance and cannot cause transitions, but it repels the levels by second-order perturbation theory (section 8.3) by an amount $\sim(\Omega_R/2)^2/2\omega$ each, which widens the splitting by $\Omega_R^2/4\omega$. This is the level repulsion $\lvert W\rvert^2/\Delta$ again.

**(d)** A $\pi/2$ pulse has $\Omega_Rt_p = \pi/2$, so $\Omega_R = (\pi/2)/(20\times10^{-6}\ \text{s}) = 7.85\times10^{4}$ rad/s, while $\omega_0 = 2\pi\times2\times10^{6} = 1.257\times10^{7}$ rad/s. Thus $\Omega_R/\omega_0 = 6.25\times10^{-3}$ and the fractional shift is $\Omega_R^2/4\omega_0^2 = 9.8\times10^{-6}$, about 20 Hz at 2 MHz. Against a fractional linewidth of $10^{-3}$ (2 kHz) it is negligible, a hundredth of the width. The rotating-wave approximation is excellent for such pulses. It fails where drives are strong and frequencies low: in zero- and ultra-low-field NMR, including Earth's-field work at about 2 kHz where a pulse of a few cycles has $\Omega_R/\omega_0\sim0.1$, and for strongly driven superconducting qubits.

---

## Problem 13 ★★★ Continuous measurement and the Zeno crossover (computational)

**(a)** Between measurements (8.5) with $\boldsymbol\Omega=\Omega_R\hat{\mathbf x}$ gives $\dot r_x=0$, $\dot r_y = -\Omega_Rr_z$, $\dot r_z = \Omega_Rr_y$. A measurement of $\sigma_z$ on a system with Bloch vector $\mathbf r$ leaves it at $+\hat{\mathbf z}$ with probability $\tfrac12(1+r_z)$ and at $-\hat{\mathbf z}$ with probability $\tfrac12(1-r_z)$; the average post-measurement vector is $(0,0,r_z)$. In a time $dt$ a fraction $\gamma\,dt$ of the ensemble is measured, so the ensemble average changes by $-\gamma\,dt\,(r_x,r_y,0)$ from measurement, in addition to the precession. Both effects are linear in $\mathbf r$, so the ensemble average obeys

$$
\dot r_y = -\Omega_Rr_z-\gamma r_y,\qquad\dot r_z = \Omega_Rr_y .
$$

Differentiating the second and substituting the first: $\ddot r_z = \Omega_R\dot r_y = -\Omega_R^2r_z-\gamma\Omega_Rr_y = -\Omega_R^2r_z-\gamma\dot r_z$. Initial conditions: $r_z(0)=1$ and $\dot r_z(0) = \Omega_Rr_y(0)=0$. This is a damped harmonic oscillator.

*Underdamped,* $\gamma<2\Omega_R$, with $\omega' = \sqrt{\Omega_R^2-\gamma^2/4}$:

$$
r_z(t) = e^{-\gamma t/2}\left[\cos\omega't+\frac{\gamma}{2\omega'}\sin\omega't\right].
$$

*Overdamped,* $\gamma>2\Omega_R$, with $\lambda_\pm = \tfrac{\gamma}{2}\pm\sqrt{\tfrac{\gamma^2}{4}-\Omega_R^2}$:

$$
r_z(t) = \frac{\lambda_+e^{-\lambda_-t}-\lambda_-e^{-\lambda_+t}}{\lambda_+-\lambda_-}.
$$

Both satisfy the initial conditions, as differentiation confirms.

**(b)** Between measurements a system that was last projected to the pole $s=\pm1$ at time $t_{\rm last}$ has $r_z = s\cos[\Omega_R(t-t_{\rm last})]$, so no differential equation needs to be integrated:

```python
import numpy as np
rng = np.random.default_rng(7)
WR = 1.0                                   # Rabi angular frequency (unit of frequency)

def trajectory_average(gamma, tgrid, ntraj=4000):
    """Ensemble-averaged r_z(t) with projective sigma_z measurements at Poisson times of rate gamma."""
    z = np.zeros_like(tgrid)
    for _ in range(ntraj):
        s, t_last = 1.0, 0.0               # pole after the last projection, and its time
        t_meas = rng.exponential(1 / gamma)
        for i, t in enumerate(tgrid):
            while t_meas <= t:             # process every measurement up to the output time
                z_before = s * np.cos(WR * (t_meas - t_last))
                s = 1.0 if rng.random() < 0.5 * (1 + z_before) else -1.0   # Born rule, then projection
                t_last = t_meas
                t_meas += rng.exponential(1 / gamma)
            z[i] += s * np.cos(WR * (t - t_last))
    return z / ntraj
```

Comparison on $0\le\Omega_Rt\le10$ (41 output times, 4000 trajectories, so the statistical error per point is about $1/\sqrt{4000} = 0.016$):

| $\gamma/\Omega_R$ | regime | max $\lvert$simulation $-$ theory$\rvert$ | $r_z(\Omega_Rt=10)$, theory |
|---|---|---|---|
| 0.1 | underdamped, many Rabi cycles | 0.016 | $-0.529$ |
| 1 | underdamped, heavily | 0.027 | $-0.002$ |
| 4 | overdamped | 0.026 | $+0.074$ |
| 20 | overdamped (Zeno) | 0.009 | $+0.607$ |

The deviations are at the level of the sampling error. The table shows the crossover: as $\gamma$ rises from 0.1 to 1 the oscillation is damped faster and the system relaxes to $r_z=0$ sooner, but beyond critical damping ($\gamma = 2\Omega_R$) further increase of the measurement rate makes the relaxation *slower*. At $\gamma=20\,\Omega_R$ the system still has $r_z=0.61$ at a time when, undisturbed, it would have completed more than one and a half Rabi cycles.

**(c)** For $\gamma\gg\Omega_R$, $\lambda_- = \tfrac{\gamma}{2}\bigl[1-\sqrt{1-4\Omega_R^2/\gamma^2}\bigr]\approx\Omega_R^2/\gamma$ and $\lambda_+\approx\gamma$. The second term in the overdamped solution has relative weight $\lambda_-/\lambda_+\approx\Omega_R^2/\gamma^2$ and dies in a time $1/\gamma$, leaving $r_z\approx e^{-\Omega_R^2t/\gamma}$. The population of $\lvert 1\rangle$ is $\tfrac12(1-r_z)\approx\tfrac12(1-e^{-\Omega_R^2t/\gamma})$, which grows initially at the rate $\Omega_R^2/2\gamma$ and saturates at $\tfrac12$. (Numerically, $\lambda_- = 0.0501\,\Omega_R$ for $\gamma=20\,\Omega_R$, against $\Omega_R^2/\gamma = 0.0500\,\Omega_R$.) The transition rate is inversely proportional to the measurement rate: watching more closely slows the transition, without limit.

Comparison with the pulsed case. In (10.2) each interval $\tau$ multiplies $r_z$ by $\cos\Omega_R\tau\approx1-\Omega_R^2\tau^2/2$, a decay rate $\Omega_R^2\tau/2$ per unit time; with measurement repetition rate $1/\tau$ this is $\Omega_R^2/(2\times\text{rate})$. The Poisson process at the same mean rate gives $\Omega_R^2/\gamma$, twice as fast. The factor of two comes from the quadratic law: the loss per interval is proportional to $\tau^2$, and for exponentially distributed intervals $\langle\tau^2\rangle = 2\langle\tau\rangle^2$. Irregular measurements leave some long gaps, and long gaps are disproportionately costly. A second difference is the long-time state: both relax to the fully mixed state $r_z=0$ (populations ½, ½) if the drive is left on indefinitely. Equation (10.2) describes one $\pi$-pulse duration only.

**(d)** $\gamma = 72/(2.4\times10^{-3}\ \text{s}) = 3.0\times10^{4}\ \text{s}^{-1}$ and $\Omega_R = \pi/0.256 = 12.27$ rad/s, so $\gamma/\Omega_R = 2400$, deep in the Zeno regime. The decay rate of $r_z$ is $\Omega_R^2/\gamma = 5.0\times10^{-3}\ \text{s}^{-1}$, and during one pulse the population transferred is $\tfrac12\times5.0\times10^{-3}\times2.4\times10^{-3} = 6\times10^{-6}$. Evolution is frozen while the laser is on.

If the Bloch vector rotates only during the fraction $1-n\tau_p/T$ of the time, the angle per interval becomes $(\pi/n)(1-n\tau_p/T)$ and

$$
P_1(n) = \tfrac12\left[1-\cos^n\!\left(\frac{\pi}{n}\Bigl(1-\frac{n\tau_p}{T}\Bigr)\right)\right].
$$

| $n$ | duty $n\tau_p/T$ | ideal (10.2) | frozen-pulse model | Itano et al. prediction | observed |
|---|---|---|---|---|---|
| 4 | 0.0375 | 0.3750 | 0.360 | 0.351 | 0.335 |
| 8 | 0.075 | 0.2346 | 0.209 | 0.201 | 0.194 |
| 16 | 0.15 | 0.1334 | 0.100 | 0.095 | 0.103 |
| 32 | 0.30 | 0.0716 | 0.036 | 0.034 | 0.013 |
| 64 | 0.60 | 0.0371 | 0.006 | 0.006 | $-0.006$ |

The frozen-pulse model accounts for most of the difference between the ideal formula and the paper's prediction and reproduces it at $n=64$. The paper's own calculation makes the same frozen-pulse assumption and adds two things this model leaves out: optical pumping by the 313 nm light, and the measured Rabi frequency, which differed from $\pi/T$ by less than 3 per cent. The residual at small $n$ (0.360 against 0.351 at $n=4$) is of the size those effects can supply. The exact pulse timing is a smaller matter: in the experiment each pulse began 1.3 ms before the nominal time $kT/n$, so the first free interval is $T/n-1.3$ ms and the later ones $T/n-2.4$ ms, which changes the model values only in the third decimal place (0.362 at $n=4$, 0.0063 at $n=64$).

*Where the model is rough.* Photon scattering is not a state-independent Poisson stream of projective measurements. Only an ion in level 1 scatters; an ion in level 2 is "measured" by the absence of scattering, and the which-level information accumulates gradually: after a time $t$ the probability that a level-1 ion has scattered nothing is $e^{-Rt}$ with $R$ the scattering rate. A proper treatment (the optical Bloch equations of Module 14) finds that the coherence between levels 1 and 2 decays at a rate of order $R/2$, not $R$, and that the first scattered photon already completes the projection. The estimate above is therefore good to a factor of about two in $\gamma$, which changes nothing in the conclusion since $\gamma/\Omega_R$ is in the thousands. A second idealisation is that the model ignores optical pumping out of the two-level subspace.

---

## Problem 14 ★ Four statements to criticise

**(a) "Measuring position disturbs momentum by at least $\hbar/2\Delta x$."** This conflates two different things. The relation $\Delta x\,\Delta p\ge\hbar/2$ proved in section 5 contains no measurement of both quantities and no disturbance: $\Delta x$ and $\Delta p$ are the standard deviations of position results and of momentum results obtained on separate, identically prepared systems. It constrains what states can be prepared. Whether a position measurement of accuracy $\epsilon$ must disturb the momentum by $\eta\gtrsim\hbar/2\epsilon$ is a separate question about measuring devices, with separate theorems whose form depends on how $\epsilon$ and $\eta$ are defined; in Ozawa's formulation the naive product bound can be violated and has been violated experimentally, while a bound of Heisenberg's form holds for other, state-independent definitions. Correct statement: no state has both a sharp position and a sharp momentum distribution; independently, position measurements do in general disturb momentum, by an amount governed by error–disturbance relations that are not the Robertson inequality.

**(b) "Energy conservation can be violated by $\Delta E$ for a time $\hbar/2\Delta E$."** Time is not an observable and there is no Robertson relation between it and energy. The Hamiltonian commutes with itself, so by (6.3) the whole probability distribution of energy is constant in time: energy is conserved exactly, at all times, in every state. What is true (Mandelstam–Tamm, (6.7) and (6.8)) is that a state whose energy distribution has width $\Delta E$ cannot change appreciably in less than about $\hbar/\Delta E$, and conversely a state that changes on a timescale $\tau$ has an energy spread of at least about $\hbar/2\tau$. An unstable state of lifetime $\tau$ has an energy width $\hbar/\tau$ because it is not an energy eigenstate, not because energy fluctuates. The "virtual particles borrowing energy" of popular accounts are terms in a perturbation series in which intermediate states are summed over. In the covariant formulation energy and momentum are conserved at every vertex and it is the relation $E^2 = p^2c^2+m^2c^4$ that the internal lines do not satisfy.

**(c) "The atom is really in level 0 or level 1; the superposition expresses our ignorance."** If that were so, the ensemble would be a statistical mixture: half the atoms in $\lvert 0\rangle$, half in $\lvert 1\rangle$. The mixture and the superposition agree on measurements of $\sigma_z$ (50/50) but disagree on others. Measuring $\sigma_x$ on $(\lvert 0\rangle+\lvert 1\rangle)/\sqrt2$ gives $+1$ with certainty, since the state is the $+1$ eigenstate; on the mixture it gives $\pm1$ with equal probability, because each of $\lvert 0\rangle$ and $\lvert 1\rangle$ does. On the Bloch sphere the superposition is the point $+\hat{\mathbf x}$ on the surface and the mixture is the centre. Experiments from this module that see the difference: the third Stern–Gerlach experiment with the middle beams recombined (all atoms return to $+z$ for a superposition, half for a mixture); Problem 1, where the zero probability of $S_x=0$ depends on the relative phase; and every oscillation phenomenon here, since a neutrino that was "really" $\nu_1$ or $\nu_2$ would have a constant flavour probability $1-\tfrac12\sin^22\theta$ instead of the oscillating (W1.3). Whether some *other* hidden property determines the outcomes is a deeper question (Bell's theorem, Module 13), but it cannot be the property "is in level 0 or in level 1".

**(d) "Collapse is Bayesian updating."** What is right: after a measurement with outcome $a$, the probabilities for later measurements are conditional probabilities given $a$, and (3.2) is the rule for computing them. For a sequence of *compatible* observables this is exactly classical conditioning. $p(b\vert a) = p(a,b)/p(a)$ with a joint distribution that exists independently of the order of measurement (section 4), and nothing in the mathematics distinguishes it from updating a prior with data. Where it fails: for incompatible observables no joint distribution exists of which the pre-measurement statistics are the marginals, so the update cannot be conditioning on a pre-existing value. This shows up in (3.3): a measurement whose result is discarded still changes later statistics, whereas in Bayesian inference data that are ignored change nothing. It also shows up in repeatability on a different basis: updating on $S_x$ "forgets" a previously known $S_z$ (experiment 3 of section 9.1), whereas acquiring new data never destroys old knowledge about an unchanged parameter. Finally, a posterior is a distribution over possible values of a parameter that has one true value, while a state vector assigns no definite value to most observables, and Bell's theorem (Module 13) rules out the class of models in which it merely encodes ignorance of local definite values. Whether the state is nonetheless best understood as a representation of an agent's information (as in QBism and related views) or as a physical object is an open interpretive question, treated even-handedly in Module 29. The safe statement is: state update is a generalisation of Bayesian conditioning to non-commuting quantities, reducing to it when everything commutes, and physically distinguishable from it when not.
