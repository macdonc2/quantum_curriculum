# Module 00: Problems

Difficulty marks are defined on the [notation page](../notation.md). Problems marked **[real system]** use measured values; **[computational]** problems extend the scripts in `code/`; **[explain]** problems ask for an argument rather than a number. Full solutions are in [solutions.md](solutions.md).

Constants (CODATA 2022; $h$, $e$, $k_B$ exact): $\hbar=1.054572\times10^{-34}$ J s, $h=6.626070\times10^{-34}$ J s, $k_B=1.380649\times10^{-23}$ J/K, $e=1.602177\times10^{-19}$ C, $m_e=9.109384\times10^{-31}$ kg, $m_n=1.674927\times10^{-27}$ kg, atomic mass constant $u=1.660539\times10^{-27}$ kg, $c=2.997925\times10^{8}$ m/s.

---

## Problem 1 ★ A dictionary drill

A particle is confined to $0\le x\le L$. Use the orthonormal basis $u_n(x)=\langle x\vert n\rangle=\sqrt{2/L}\,\sin(n\pi x/L)$, $n=1,2,\dots$, and the state

$$
\psi(x)=\langle x\vert\psi\rangle=\sqrt{\frac{30}{L^5}}\;x\,(L-x).
$$

Here $L$ is the width of the interval (m) and $\psi$ has units $\text{m}^{-1/2}$.

(a) Show that $\langle\psi\vert\psi\rangle=1$.

(b) Compute the components $c_n=\langle n\vert\psi\rangle$ in closed form. Which vanish, and why?

(c) Verify Parseval's theorem $\sum_n\lvert c_n\rvert^2=1$ using $\sum_{n\ \text{odd}}n^{-6}=\pi^6/960$. Give $\lvert c_1\rvert^2$ to four significant figures.

(d) Write $\langle\psi\rvert\hat x\lvert\psi\rangle$ and $\langle\psi\rvert\hat x^2\lvert\psi\rangle$ in function-space notation and evaluate them. Then write $\langle\psi\rvert\hat x\lvert\psi\rangle$ in matrix notation (do not evaluate the matrix elements).

(e) Write the integral kernel of the projector $\hat P_1=\lvert1\rangle\langle1\rvert$ and compute $\hat P_1\lvert\psi\rangle$ as a function of $x$.

*Answer form:* closed-form expressions; one number for (c).

## Problem 2 ★ Functions of operators from the spectral decomposition

(a) Find the eigenvalues and projectors of $\sigma_y=\begin{pmatrix}0&-i\\i&0\end{pmatrix}$ and use eq. (5.2) of the notes to compute $e^{-i\theta\sigma_y/2}$ for real $\theta$ (dimensionless). Check the result against the power series, using $\sigma_y^2=\mathbb{1}$.

(b) For $M=\begin{pmatrix}2&1\\1&2\end{pmatrix}$ compute $\sqrt M$ and $\ln M$ from the spectral decomposition.

(c) Write the resolvent $(z-M)^{-1}$ as a sum over poles, eq. (5.3), and verify it by direct matrix inversion. What are the residues at the poles?

*Answer form:* explicit $2\times2$ matrices.

## Problem 3 ★★ Momentum on an interval, and a paradox **[explain] [real system]**

(a) Starting from eq. (2.3), show that $-i\hbar\,d/dx$ on $[0,L]$ with the boundary condition $g(L)=e^{i\theta}g(0)$ is self-adjoint for each real $\theta$, and find its eigenvalues and normalised eigenfunctions. Show that with $g(0)=g(L)=0$ it is symmetric but has no eigenfunctions at all.

(b) Let $\hat H=-(\hbar^2/2m)\,d^2/dx^2$ with Dirichlet conditions at $0$ and $L$ ($m$ is the particle mass), with eigenvalues $E_n=n^2\pi^2\hbar^2/2mL^2$ and eigenfunctions $u_n$ of Problem 1. For the state $\psi$ of Problem 1 compute $\langle E\rangle=\langle\psi\rvert\hat H\lvert\psi\rangle$.

(c) Compute "$\langle E^2\rangle$" in three ways: (i) $\int\psi^*\,\hat H(\hat H\psi)\,dx$, applying the differential expression twice; (ii) $\lVert\hat H\psi\rVert^2=\int\lvert\hat H\psi\rvert^2dx$; (iii) $\sum_n\lvert c_n\rvert^2E_n^2$, using $\sum_{n\ \text{odd}}n^{-2}=\pi^2/8$. Two agree and one does not. Explain precisely which is wrong and why, in terms of the domain of $\hat H$.

(d) For an electron with $L=1.00$ nm, evaluate $\langle E\rangle$, $E_1$ and the energy uncertainty $\Delta E=\sqrt{\langle E^2\rangle-\langle E\rangle^2}$ in eV.

*Answer form:* derivations, a paragraph of explanation for (c), three numbers for (d).

## Problem 4 ★★ Energy-normalised states and counting states in a litre of air **[real system]**

(a) A free particle of mass $m$ in one dimension has $E=p^2/2m$. Define continuum states $\lvert E,\pm\rangle\propto\lvert{\pm p}\rangle$, $p=\sqrt{2mE}>0$, normalised so that $\langle E,s\vert E',s'\rangle=\delta_{ss'}\,\delta(E-E')$. Find the proportionality constant and the wavefunction $\langle x\vert E,\pm\rangle$. Interpret $\lvert\langle x\vert E,\pm\rangle\rvert^2$ in terms of the particle velocity $v=p/m$.

(b) Using eq. (4.8), show that the number of single-particle states with energy below $E$ in a box of volume $V$ is $\mathcal{N}(E)=V(2mE)^{3/2}/6\pi^2\hbar^3$, and that $\mathcal{N}(k_BT)=\frac{4}{3\sqrt\pi}\,V/\lambda_{th}^3$.

(c) For N$_2$ (mass $28.014\,u$) in $V=1.00$ litre at $T=300$ K and pressure $101\,325$ Pa, compute $\mathcal{N}(k_BT)$, the number of molecules, the mean occupation per state, and the mean spacing between adjacent levels near $E=k_BT$ in eV.

*Answer form:* formulas for (a) and (b); four numbers for (c) with a one-sentence conclusion.

## Problem 5 ★★ Commutators, translations and dilations

(a) Prove by induction that $[\hat x,\hat p^{\,n}]=i\hbar\,n\,\hat p^{\,n-1}$ and deduce $[\hat x,f(\hat p)]=i\hbar f'(\hat p)$ for a function with a power series.

(b) Use the Hadamard lemma (5.9) to show $e^{ia\hat p/\hbar}\,\hat x\,e^{-ia\hat p/\hbar}=\hat x+a$ ($a$ a length) and explain how this is consistent with eq. (5.5).

(c) Let $\hat D=\tfrac12(\hat x\hat p+\hat p\hat x)$. Show that $\hat D$ is Hermitian, that $[\hat D,\hat x]=-i\hbar\hat x$ and $[\hat D,\hat p]=+i\hbar\hat p$, and hence that for real dimensionless $\lambda$

$$
e^{i\lambda\hat D/\hbar}\,\hat x\,e^{-i\lambda\hat D/\hbar}=e^{\lambda}\hat x,\qquad e^{i\lambda\hat D/\hbar}\,\hat p\,e^{-i\lambda\hat D/\hbar}=e^{-\lambda}\hat p .
$$

(d) Show that in the position representation $\big(e^{-i\lambda\hat D/\hbar}\psi\big)(x)=e^{-\lambda/2}\,\psi(e^{-\lambda}x)$, and check that this is unitary and consistent with (c).

*Answer form:* proofs.

## Problem 6 ★★ The Weyl relation, photon recoil and splitting errors **[real system]**

(a) Use eq. (5.11) to show $e^{i(q\hat x-a\hat p)/\hbar}=e^{-iqa/2\hbar}\,e^{iq\hat x/\hbar}\,e^{-ia\hat p/\hbar}$, where $q$ is a momentum and $a$ a length.

(b) Show that $e^{ik\hat x}\lvert p\rangle=\lvert p+\hbar k\rangle$: absorbing a photon of wavenumber $k$ shifts the atom's momentum by $\hbar k$. For $^{87}$Rb ($m=86.909\,u$) and light of wavelength 780.241 nm compute the recoil velocity $\hbar k/m$, and the velocity change for a two-photon Raman transition with counter-propagating beams, $k_{\rm eff}=2k$.

(c) Using eq. (5.17), evaluate the closed sequence $\hat T(a)^\dagger\,\hat B(q)^\dagger\,\hat T(a)\,\hat B(q)$ with $\hat T(a)=e^{-ia\hat p/\hbar}$ and $\hat B(q)=e^{iq\hat x/\hbar}$. For $q=\hbar k_{\rm eff}$ find the displacement $a$ that produces a phase of magnitude $2\pi$. In an atom gravimeter the relevant displacement is $a=gT^2$ (derived in Module 17), where $g$ is the gravitational acceleration and $T$ the time between light pulses; evaluate the phase for $g=9.81\ \text{m s}^{-2}$, $T=0.100$ s, and the change in $g$ that corresponds to a phase resolution of 1 mrad.

(d) For $\hat T=\hat p^2/2m$ and $\hat V=V(\hat x)$ compute $[\hat T,\hat V]$ and $[\hat V,[\hat T,\hat V]]$. Interpret the second in terms of the classical force, and say where in space the Strang splitting (5.13b) is least accurate.

*Answer form:* derivations; four numbers for (b) and (c).

## Problem 7 ★ The trace argument and the truncated oscillator

Let $\lvert n\rangle$, $n=0,1,2,\dots$ be an orthonormal basis and define $\hat a=\sum_{n\ge1}\sqrt n\,\lvert n-1\rangle\langle n\rvert$, with $\hat x=\ell(\hat a+\hat a^\dagger)/\sqrt2$ and $\hat p=-i(\hbar/\ell)(\hat a-\hat a^\dagger)/\sqrt2$, where $\ell$ is a length. (These are the oscillator ladder operators of Module 04; nothing about the oscillator is needed here.)

(a) Show that in the infinite basis $[\hat a,\hat a^\dagger]=\mathbb{1}$ and hence $[\hat x,\hat p]=i\hbar$.

(b) Truncate to $n=0,\dots,N-1$. Show that $[a,a^\dagger]=\mathbb{1}_N-N\lvert N-1\rangle\langle N-1\rvert$, so that $[X,P]=i\hbar\,\operatorname{diag}(1,\dots,1,-(N-1))$, and check that the trace vanishes.

(c) In the infinite basis, compute the diagonal elements $\langle n\rvert\hat x\hat p\lvert n\rangle$ and $\langle n\rvert\hat p\hat x\lvert n\rangle$. Explain why the argument of eq. (5.15) produces no contradiction there.

*Answer form:* short derivations.

## Problem 8 ★★ Tensor products and product states

(a) With $\sigma_x=\begin{pmatrix}0&1\\1&0\end{pmatrix}$ and $\sigma_z=\begin{pmatrix}1&0\\0&-1\end{pmatrix}$, write $\sigma_z\otimes\mathbb{1}$ and $\mathbb{1}\otimes\sigma_x$ as $4\times4$ matrices in the basis $\lvert00\rangle,\lvert01\rangle,\lvert10\rangle,\lvert11\rangle$ and verify that they commute. Evaluate $(\sigma_x\otimes\sigma_x)(\sigma_z\otimes\sigma_z)$ using eq. (6.3).

(b) Show that a two-qubit vector $\sum_{mn}c_{mn}\lvert mn\rangle$ is a product vector if and only if $\det c=0$. Classify $\lvert\Psi_1\rangle=\tfrac12(\lvert00\rangle+\lvert01\rangle+\lvert10\rangle+\lvert11\rangle)$, $\lvert\Psi_2\rangle=\tfrac1{\sqrt2}(\lvert00\rangle+\lvert11\rangle)$ and $\lvert\Psi_3\rangle=\tfrac12(\lvert00\rangle+\lvert01\rangle+\lvert10\rangle-\lvert11\rangle)$, and factorise those that are products.

(c) Two particles on a line are in the state $\Psi(x_1,x_2)=\mathcal{N}\exp\!\big[-(x_1^2+x_2^2)/4\sigma^2-\kappa x_1x_2\big]$ with $\sigma$ a length, $\kappa$ real with $\lvert\kappa\rvert<1/2\sigma^2$, and $\mathcal{N}$ a normalisation constant. Show that $\Psi$ is a product if and only if $\kappa=0$, and compute the correlation $\langle x_1x_2\rangle$ from eq. (7.5).

(d) How much memory is needed to store the state vector of $N=30$, 40 and 50 qubits at 16 bytes per complex amplitude?

*Answer form:* matrices, a proof, a formula, three numbers.

## Problem 9 ★★ Gaussian integrals and free propagation **[real system]**

(a) By differentiating $\int e^{-ax^2}dx=\sqrt{\pi/a}$ with respect to $a$, compute $\int x^2e^{-ax^2}dx$ and $\int x^4e^{-ax^2}dx$, and hence $\langle x^2\rangle$ and $\langle x^4\rangle$ for the normalised weight $e^{-ax^2}$. Verify $\langle x^4\rangle=3\langle x^2\rangle^2$.

(b) Show that the propagator of eq. (7.7) satisfies $\int K(x-y,t_1)\,K(y-x',t_2)\,dy=K(x-x',t_1+t_2)$. State which integral formula you use and in what sense the integral converges.

(c) The spreading time of a Gaussian packet is $\tau=2m\sigma^2/\hbar$, eq. (7.8). Compute $\tau$, the velocity spread $\hbar/2m\sigma$, and the width after 1 ms and after 1 s of free evolution for: an electron with $\sigma=1.0$ nm; a $^{87}$Rb atom with $\sigma=1.0$ μm; a silica sphere of diameter 100 nm (density 2200 kg/m³) with $\sigma=3.0$ pm, the order of magnitude of the ground-state width of such a sphere in an optical trap.

*Answer form:* formulas; a table of numbers for (c) with a sentence of interpretation.

## Problem 10 ★ Thermal wavelengths: neutrons, helium and neon **[real system]**

(a) A neutron in a room-temperature moderator has kinetic energy $E=k_BT$ with $T=300$ K. Compute its de Broglie wavelength $h/\sqrt{2m_nE}$ and speed. Sodium chloride has cubic lattice constant 5.64 Å, so its (200) planes are 2.82 Å apart; find the first-order Bragg angle from $2d\sin\theta=\lambda$.

(b) Compute $\lambda_{th}$, the mean spacing $n^{-1/3}$ and the degeneracy parameter $n\lambda_{th}^3$ for liquid $^4$He at its boiling point (4.22 K, 125 kg/m³, mass $4.0026\,u$), liquid neon at its boiling point (27.1 K, 1207 kg/m³, $20.180\,u$) and liquid argon at its boiling point (87.3 K, 1395 kg/m³, $39.948\,u$).

(c) In two or three sentences: which of these liquids must be treated quantum mechanically, and why is it not enough to say "helium is cold"?

*Answer form:* numbers with units, and a short explanation.

## Problem 11 ★★ Level spacing against temperature, from the Earth to a microchip **[real system]**

(a) For each oscillator compute the quantum $hf$ in eV, the characteristic temperature $hf/k_B$, and the thermal occupation $\bar n$ of eq. (8.6) at the stated temperature: the radial mode $_0S_0$ of the Earth (period 1228 s) at 3000 K; a 1.00 Hz pendulum at 300 K; a 32 768 Hz quartz tuning fork at 300 K; the 6.0 GHz mechanical resonator of O'Connell et al. (*Nature* **464**, 697, 2010) at 25 mK; the bending vibration of CO$_2$ (667 cm$^{-1}$) at 300 K and at 220 K.

(b) Which of these are in their quantum ground state with high probability? For the 6.0 GHz resonator give the ground-state probability $1-e^{-hf/k_BT}$.

(c) An electron in a GaAs quantum well of width 10.0 nm behaves as a particle in a box with effective mass $0.067\,m_e$. Compute $E_1$ and $E_2-E_1$ in meV, compare with $k_BT$ at 300 K, and give the wavelength of a photon with energy $E_2-E_1$.

*Answer form:* a table for (a); numbers and one sentence each for (b) and (c).

## Problem 12 ★★★ Higher-order stencils, a solvable well, and the continuum in a box **[computational] [real system]**

Extend `code/01_operators_on_a_grid.py`.

(a) Replace the three-point Laplacian by the five-point, fourth-order one, $f''_j\approx(-f_{j+2}+16f_{j+1}-30f_j+16f_{j-1}-f_{j-2})/12h^2$, and measure the convergence order of the lowest six oscillator levels. Predict the leading error from the expansion of the stencil's symbol, given $\langle n\rvert\hat p^{\,6}\lvert n\rangle=\tfrac58(\hbar/\ell)^6(4n^3+6n^2+8n+3)$ for oscillator eigenstates. Then build $\hat p$ from the fourth-order first difference $f'_j\approx(-f_{j+2}+8f_{j+1}-8f_{j-1}+f_{j-2})/12h$ and determine what $[X,P]/i\hbar$ is in the interior of the grid.

(b) The Pöschl–Teller well $V(x)=-V_0\,\mathrm{sech}^2(x/a)$ with $V_0=\lambda(\lambda+1)\hbar^2/2ma^2$ has bound states $E_n=-(\hbar^2/2ma^2)(\lambda-n)^2$ for integers $0\le n<\lambda$. For an electron with $a=1.00$ nm and $\lambda=2.5$, compute the bound-state energies with the Fourier spectral method in a periodic box of length $L=40$ nm and compare with the formula.

(c) The same matrices have eigenvalues with $E>0$: the continuum, discretised by the box. For $L=40$, 80 and 160 nm count the states with $0<E<50$ meV and with $0<E<200$ meV, and compare with the free-particle count $(L/\pi\hbar)\sqrt{2mE}$ implied by eq. (4.8). Explain the scaling with $L$ and the small systematic deficit.

*Answer form:* code, a convergence order, a table of energies in meV, a table of counts, and a paragraph of interpretation.

## Problem 13 ★★★ Fourth-order splitting **[computational]**

Extend `code/03_bch_and_operator_exponentials.py`. Let $S_2(\Delta t)$ denote one Strang step. The composition

$$
S_4(\Delta t)=S_2(w_1\Delta t)\,S_2(w_0\Delta t)\,S_2(w_1\Delta t),\qquad w_1=\frac{1}{2-2^{1/3}},\quad w_0=1-2w_1 ,
$$

is fourth-order accurate (Yoshida 1990; Suzuki 1990).

(a) Using the structure of the error in eq. (5.13b), explain why these weights cancel the leading error of $S_2$.

(b) Implement $S_4$ for the electron in the 0.1 eV harmonic well of the script, propagating the same displaced Gaussian over 0.3 periods, and verify the order of convergence.

(c) Estimate the number of FFT pairs each method needs to reach a state error of $10^{-8}$.

(d) $w_0$ is negative. Explain why that is harmless here but would be fatal for the heat equation, or for the imaginary-time evolution $e^{-\hat H\tau/\hbar}$ of Module 12.

*Answer form:* an argument, code, a convergence table, two numbers, and a short explanation.

## Problem 14 ★★ Four statements to criticise **[explain]**

Each of the following is wrong, or right only in a restricted sense. For each, say exactly what is wrong and give the correct statement, in three to six sentences.

(a) "The ket $\lvert x_0\rangle$ is the state of a particle located at $x_0$, and $\langle x_0\vert x_0\rangle=1$ because the particle is certainly there."

(b) "Taking the trace of $[\hat x,\hat p]=i\hbar$ gives $0=i\hbar\cdot\infty$, so the canonical commutation relation is inconsistent."

(c) "A grain of dust at room temperature has a thermal de Broglie wavelength of $10^{-16}$ m, far smaller than the grain, so it can never be placed in a superposition of two positions."

(d) "An electron is just a wave, like a seismic wave; the wavefunction of two electrons is two waves in ordinary space, and a detector registers the part of the wave that reaches it."

*Answer form:* four short paragraphs.
