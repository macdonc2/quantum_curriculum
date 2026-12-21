# Module 08: Time-dependent dynamics

## Overview

Up to now the Hamiltonian has been constant and the only question about time was how a superposition of stationary states beats. Almost every measurement on a quantum system does something else: it applies a field that varies in time and asks what the system did. Spectroscopy, magnetic resonance, atomic clocks, lasers and radioactive decay are questions about transitions, and this module is the theory of transitions.

There are three regimes, set by how the perturbation compares with the level structure. A *weak* perturbation is treated by expanding in its strength: the Dyson series, time-dependent perturbation theory and, when the final states form a continuum, Fermi's golden rule. A *slow* perturbation is treated by following the instantaneous eigenstates: the adiabatic theorem, with the Landau–Zener formula giving the probability of failing to follow and the Berry phase giving what is left behind when the Hamiltonian returns to where it started. A *resonant* perturbation of a few levels is neither weak nor slow and is solved exactly: Rabi oscillation, the Bloch equations and Ramsey's method of separated fields, on which the realisation of the SI second rests. Floquet theory treats any periodic drive without approximation. The interaction of atoms with light uses all three regimes at once.

**Prerequisites.** [Module 02](../02-formalism/README.md) (pictures of time evolution, resolvent, the two-level system) and [Module 07](../07-approximation-methods/README.md) (perturbation theory). [Module 05](../05-angular-momentum-and-spin/README.md) (spin-½, magnetic resonance) and [Module 06](../06-central-potentials-hydrogen/README.md) (hydrogen wavefunctions) are used in the examples.

**Learning objectives.** After this module you will be able to

- write the evolution operator as a Dyson series and compute first- and second-order transition amplitudes;
- derive Fermi's golden rule, state the three inequalities that make it valid, and recognise each way it fails;
- obtain exponential decay, the level shift and the Lorentzian line from the self-energy of a level coupled to a continuum;
- apply the sudden and adiabatic approximations and state the adiabatic condition with its caveats;
- solve the driven two-level atom in the rotating-wave approximation, derive the Rabi and Ramsey lineshapes, and use the optical Bloch equations for saturation and power broadening;
- derive and use the Landau–Zener formula, and explain STIRAP;
- compute Berry phases analytically and numerically, and relate them to the Pancharatnam phase and to classical holonomies;
- derive the Einstein $A$ and $B$ coefficients, the electric-dipole selection rules, lifetimes and natural linewidths;
- find Floquet quasienergies and the Bloch–Siegert shift;
- turn all of the above into numbers for caesium fountains, optical clocks, NMR sequences and $\beta$ decay.

## Bridge from wave physics

Most of this module has an exact classical-wave counterpart, because it concerns linear evolution under a time-dependent operator. The table gives the map and its limits.

| Quantum mechanics | Wave physics you know | Where the map fails |
|---|---|---|
| Dyson series in $\hat V_I(t)$ | Born (multiple-scattering) series in the time domain, propagating in a reference model between scatterings | None formally. The quantum series for a bounded $\hat V$ converges at any fixed time; it is still useless at long times |
| First-order transition probability $\lvert\tilde V_{fi}(\omega_{fi})\rvert^2/\hbar^2$ | A mode responds to the spectral amplitude of the forcing at its own frequency | The output is a probability, not a field amplitude |
| Golden-rule decay into a continuum | Radiation damping of a leaky mode; Lamb's oscillator on a semi-infinite string | Spontaneous emission needs a quantised field to exist at all, although the classical rate formula is reproduced |
| Level shift $\Delta$ and width $\Gamma$ as real and imaginary parts of $\Sigma(E)$ | Dispersion and attenuation as a Kramers–Kronig pair | None: both follow from causality |
| Recurrence at the Heisenberg time $2\pi\hbar/d$ | Echo from the far end of a finite cavity; mode spacing is the inverse of the round-trip time | None |
| Adiabatic theorem | Adiabatic (local-mode) propagation in a range-dependent waveguide, with range in the role of time | The waveguide problem is one-way only approximately; quantum evolution is exactly first order in $t$ |
| Landau–Zener transition | Mode conversion where two dispersion branches approach in a laterally varying structure | None for one-way propagation |
| Berry phase | Rotation of S-wave or optical polarisation along a non-planar ray (Rytov rotation); Foucault pendulum | Spin-½ acquires half the solid angle, a vector wave the whole of it |
| Floquet theorem, quasienergy | Bloch's theorem and crystal momentum with $t$ in place of $x$; Mathieu equation | A Hermitian $\hat H(t)$ gives a unitary one-period map, so the norm cannot grow. In the Mathieu equation the amplitude can |

Two rows deserve a sentence each. A mode trapped in a low-velocity layer that tunnels slowly into a half-space has a complex eigenfrequency whose imaginary part is, to leading order, (coupling)$^2$ times the density of radiating modes; Section 3 is that calculation. And the coupled-mode equations of range-dependent ocean acoustics, with coupling coefficients $\int\phi_m\,\partial_x\phi_n$, are equation (4.3) below with $x$ for $t$.

What has no wave counterpart is what the amplitudes mean. A classical mode that is 30% excited is 30% excited. An atom with $\lvert c_e\rvert^2 = 0.3$ is found, when looked at, either excited or not, and an atomic clock counts those outcomes one atom at a time. The noise that results (quantum projection noise) limits real clocks and is taken up in [Module 17](../17-quantum-metrology-sensing/README.md).

## 1. The interaction picture and the Dyson series

Split $\hat H(t) = \hat H_0 + \hat V(t)$ with $\hat H_0$ time-independent and solved, $\hat H_0\lvert n\rangle = E_n\lvert n\rangle$. Module 02 (equation 6.6 there) defined the interaction picture, $\lvert\psi_I(t)\rangle = e^{i\hat H_0t/\hbar}\lvert\psi(t)\rangle$ and $\hat V_I(t) = e^{i\hat H_0t/\hbar}\hat V(t)e^{-i\hat H_0t/\hbar}$, in which the state moves only because of $\hat V$. Define the interaction-picture evolution operator by $\lvert\psi_I(t)\rangle = \hat U_I(t,t_0)\lvert\psi_I(t_0)\rangle$. It obeys $i\hbar\,\partial_t\hat U_I = \hat V_I(t)\hat U_I$ with $\hat U_I(t_0,t_0) = \mathbb 1$, which is equivalent to the integral equation

$$
\hat U_I(t,t_0) = \mathbb 1 - \frac{i}{\hbar}\int_{t_0}^{t}\hat V_I(t_1)\,\hat U_I(t_1,t_0)\,dt_1 .
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\hat U_I(t,t_0)$ | interaction-picture evolution operator from $t_0$ to $t$; the Schrödinger-picture one is $\hat U(t,t_0) = e^{-i\hat H_0t/\hbar}\hat U_I(t,t_0)e^{i\hat H_0t_0/\hbar}$ | dimensionless |
| $t_0$, $t_1$ | initial time; integration variable | s |

Substituting the equation into itself repeatedly gives the **Dyson series**

$$
\hat U_I(t,t_0) = \sum_{n=0}^{\infty}\left(-\frac{i}{\hbar}\right)^{n}\int_{t_0}^{t}dt_1\int_{t_0}^{t_1}dt_2\cdots\int_{t_0}^{t_{n-1}}dt_n\;\hat V_I(t_1)\hat V_I(t_2)\cdots\hat V_I(t_n)
\equiv \mathcal T\exp\left[-\frac{i}{\hbar}\int_{t_0}^{t}\hat V_I(t')\,dt'\right] .
\tag{1.1}
$$

**Symbols**

- $\mathcal T$: time-ordering symbol. It rearranges any product of operators so that times decrease from left to right, $t_1>t_2>\dots>t_n$.
- $t_1,\dots,t_n$: the times of the $n$ interactions (s).

The $n$-th term is $n$ scatterings off $\hat V$ with free propagation under $\hat H_0$ between them, the later interaction standing to the left. The ordered exponential is shorthand: an ordinary exponential would give each term with a $1/n!$ and unrestricted integrals, and time ordering maps the $n!$ orderings of the times onto the one in (1.1). It cannot be dropped, because $\hat V_I$ at different times does not commute with itself.

Two properties matter in practice. For a bounded perturbation the series converges at any fixed $t$, since the $n$-th term is bounded in norm by $(\lVert\hat V\rVert\,\lvert t-t_0\rvert/\hbar)^n/n!$. But a truncation is not unitary, and its terms grow as powers of $t$, so a finite number of terms is useful only while $\lVert\hat V\rVert t/\hbar\ll1$, unless a continuum of final states (Section 3) or a resummation intervenes. For time-independent $\hat V$ the Fourier transform of (1.1) is the resolvent series $\hat G_0+\hat G_0\hat V\hat G_0+\dots$ of Module 02; the two are the same expansion in conjugate variables.

In components, write $\lvert\psi_I(t)\rangle = \sum_nc_n(t)\lvert n\rangle$, so that $\lvert\psi(t)\rangle = \sum_nc_n(t)e^{-iE_nt/\hbar}\lvert n\rangle$. The Schrödinger equation becomes

$$
i\hbar\,\dot c_f(t) = \sum_n V_{fn}(t)\,e^{i\omega_{fn}t}\,c_n(t),
\qquad
V_{fn}(t) = \langle f\vert\hat V(t)\vert n\rangle,
\qquad
\omega_{fn} = \frac{E_f-E_n}{\hbar} .
\tag{1.2}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $c_n(t)$ | amplitude of the unperturbed state $\lvert n\rangle$ with its free phase factor removed; constant if $\hat V=0$ | dimensionless |
| $V_{fn}(t)$ | matrix element of the perturbation between unperturbed states | J |
| $\omega_{fn}$ | Bohr angular frequency of the pair of levels | rad/s |

These coupled equations are exact. Every approximation in this module is a way of truncating or reorganising them.

## 2. Time-dependent perturbation theory

### 2.1 First order: the system as a spectrum analyser

Start in $\lvert i\rangle$ at $t_0$, so $c_n(t_0) = \delta_{ni}$. To first order in $\hat V$ put $c_n = \delta_{ni}$ on the right of (1.2), which is the $n=1$ term of (1.1):

$$
c_f^{(1)}(t) = -\frac{i}{\hbar}\int_{t_0}^{t}V_{fi}(t')\,e^{i\omega_{fi}t'}\,dt',
\qquad f\neq i .
\tag{2.1}
$$

**Symbols**

- $c_f^{(1)}(t)$: first-order amplitude to be in $\lvert f\rangle$ at time $t$ (dimensionless).

For a pulse that vanishes before $t_0$ and after $t$ the limits can be extended to $\pm\infty$, and the transition probability is

$$
P_{i\to f} = \frac{\lvert\tilde V_{fi}(\omega_{fi})\rvert^2}{\hbar^2},
\qquad
\tilde V_{fi}(\omega) = \int_{-\infty}^{\infty}V_{fi}(t)\,e^{i\omega t}\,dt .
\tag{2.2}
$$

**Symbols**

- $\tilde V_{fi}(\omega)$: Fourier transform of the matrix element in time (J s). The kernel $e^{+i\omega t}$ follows from the $e^{-iEt/\hbar}$ convention of the notation page.

To first order a quantum system is a bank of narrow-band filters: the transition $i\to f$ responds to the spectral amplitude of the perturbation at the Bohr frequency $\omega_{fi}$ and to nothing else. For a Gaussian pulse $V_{fi}(t) = V_0e^{-t^2/\tau^2}$,

$$
P_{i\to f} = \frac{\pi V_0^2\tau^2}{\hbar^2}\,e^{-\omega_{fi}^2\tau^2/2} .
\tag{2.3}
$$

**Symbols**

- $V_0$: peak value of the matrix element (J).
- $\tau$: pulse duration ($1/e$ half-width of the matrix element) (s).

Both limiting regimes of Section 4 are visible. If the pulse is short, $\omega_{fi}\tau\ll1$, every level within $\hbar/\tau$ is excited with probability proportional to $\tau^2$: the *sudden* limit. If it is long and smooth, $\omega_{fi}\tau\gg1$, the probability is exponentially small: the *adiabatic* limit. The exponential smallness belongs to the smooth pulse; one with a discontinuity has a spectrum falling only as a power of $\omega$. The result is valid while $\sum_fP_{i\to f}\ll1$.

### 2.2 Second order

Putting $c_m^{(1)}$ back into (1.2) gives the next term,

$$
c_f^{(2)}(t) = \left(-\frac{i}{\hbar}\right)^{2}\sum_m\int_{t_0}^{t}dt_1\int_{t_0}^{t_1}dt_2\;V_{fm}(t_1)e^{i\omega_{fm}t_1}\,V_{mi}(t_2)e^{i\omega_{mi}t_2} .
\tag{2.4}
$$

**Symbols**

- $\lvert m\rangle$: intermediate states, summed over the complete set.

The system reaches $\lvert f\rangle$ through $\lvert m\rangle$. Nothing requires $E_m$ to match anything: the intermediate states are terms of a series, weighted by energy denominators once the time integrals are done, and are called virtual. Second order is the leading term when $V_{fi}=0$, as in two-photon absorption and Raman scattering, where each of two fields contributes one factor.

### 2.3 Constant and harmonic perturbations

Let $\hat V$ be switched on at $t=0$ and held constant. From (2.1), $c_f^{(1)} = V_{fi}(1-e^{i\omega_{fi}t})/\hbar\omega_{fi}$ and

$$
P_{i\to f}(t) = \frac{4\lvert V_{fi}\rvert^2}{\hbar^2\omega_{fi}^2}\,\sin^2\!\left(\frac{\omega_{fi}t}{2}\right) .
\tag{2.5}
$$

(No new symbols.) Compare the exact two-level result of Module 02, $P = 4\lvert W\rvert^2(\Delta^2+4\lvert W\rvert^2)^{-1}\sin^2(\Omega t/2)$ with $\hbar\Omega = \sqrt{\Delta^2+4\lvert W\rvert^2}$: (2.5) is its limit for coupling small compared with the level difference. Between degenerate levels (2.5) grows as $\lvert V_{fi}\rvert^2t^2/\hbar^2$ and fails once $t\sim\hbar/\lvert V_{fi}\rvert$, where the exact solution turns over into a Rabi oscillation.

A perturbation oscillating at angular frequency $\omega$ must be Hermitian, so it has the form

$$
\hat V(t) = \hat F e^{-i\omega t}+\hat F^\dagger e^{+i\omega t},
\qquad
c_f^{(1)}(t) = -\frac{1}{\hbar}\left[F_{fi}\,\frac{e^{i(\omega_{fi}-\omega)t}-1}{\omega_{fi}-\omega}+F_{if}^{*}\,\frac{e^{i(\omega_{fi}+\omega)t}-1}{\omega_{fi}+\omega}\right] .
\tag{2.6}
$$

**Symbols**

- $\hat F$: time-independent operator carrying the amplitude of the drive (J). For an atom in the field $\mathbf E_0\cos\omega t$, $\hat F = -\tfrac12\hat{\mathbf d}\cdot\mathbf E_0$ (Section 8).
- $\omega>0$: angular frequency of the drive (rad/s).

The first term is large when $E_f\approx E_i+\hbar\omega$: the system **absorbs** a quantum $\hbar\omega$ from the drive. The second is large when $E_f\approx E_i-\hbar\omega$: the system gives a quantum to the drive, **stimulated emission**. Near either resonance one term dominates and the probability is (2.5) with $V_{fi}\to F_{fi}$ and $\omega_{fi}\to\omega_{fi}\mp\omega$. The two rates between a given pair of states are equal: absorption from $\lvert a\rangle$ to $\lvert b\rangle$ involves $F_{ba}$, stimulated emission from $\lvert b\rangle$ back to $\lvert a\rangle$ involves $(\hat F^\dagger)_{ab} = F_{ba}^{*}$, and the two have the same modulus. Keeping only the resonant term is the rotating-wave approximation at first order (Section 5).

## 3. Fermi's golden rule

### 3.1 From a probability to a rate

Now let the final states form a continuum, or a set so dense that sums over it are integrals, with $\rho(E)$ states per unit energy. Summing (2.5) over final states near $E_i$,

$$
P(t) = \int dE_f\,\rho(E_f)\,\lvert V_{fi}\rvert^2\;\frac{4\sin^2\bigl[(E_f-E_i)t/2\hbar\bigr]}{(E_f-E_i)^2} .
$$

**Symbols**

- $\rho(E)$: density of final states, the number per unit energy with the quantum numbers that $\hat V$ can reach ($\text{J}^{-1}$).
- $P(t)$: total probability of having left $\lvert i\rangle$ (dimensionless).

The last factor, as a function of $E_f$, is a peak at $E_i$ of height $t^2/\hbar^2$ and width about $2\pi\hbar/t$. Its area is $2\pi t/\hbar$ exactly, from $\int_{-\infty}^{\infty}x^{-2}\sin^2(ax)\,dx = \pi a$. So for large $t$

$$
\frac{4\sin^2(Et/2\hbar)}{E^2}\;\longrightarrow\;\frac{2\pi t}{\hbar}\,\delta(E) .
\tag{3.1}
$$

(No new symbols.) If $\lvert V_{fi}\rvert^2\rho(E_f)$ is constant across the peak it comes out of the integral, $P(t) = (2\pi/\hbar)\lvert V_{fi}\rvert^2\rho\,t$, and the probability grows *linearly* in time. A probability linear in time is a constant transition rate:

$$
w_{i\to f} = \frac{2\pi}{\hbar}\,\lvert V_{fi}\rvert^2\,\rho(E_f)\Big\vert_{E_f=E_i} = \frac{2\pi}{\hbar}\sum_f\lvert V_{fi}\rvert^2\,\delta(E_f-E_i) .
\tag{3.2}
$$

**Symbols**

- $w_{i\to f}$: transition rate, probability per unit time ($\text{s}^{-1}$). Check: $\text{J}^2\cdot\text{J}^{-1}/(\text{J s}) = \text{s}^{-1}$.

This is **Fermi's golden rule** (Dirac 1927; the name is from Fermi's 1950 lectures). For a harmonic perturbation (2.6) the same steps give $w = (2\pi/\hbar)\lvert F_{fi}\rvert^2\rho(E_i\pm\hbar\omega)$. The linear growth is the product of two tendencies: the probability of a final state that is still effectively on resonance grows as $t^2$, while the band of states that are still effectively on resonance narrows as $1/t$.

The density of states depends on how the continuum states are normalised, and $\lvert V_{fi}\rvert^2$ depends on it inversely, so the rate does not. The standard choice is a box of volume $L^3$ with periodic boundary conditions, where the states are plane waves $L^{-3/2}e^{i\mathbf k\cdot\mathbf x}$, one per volume $(2\pi/L)^3$ of $\mathbf k$-space. For a non-relativistic particle emitted into solid angle $d\Omega$, and for a photon of given polarisation,

$$
\rho_{\rm particle}(E)\,d\Omega = \frac{L^3\,m\,p}{(2\pi\hbar)^3}\,d\Omega,
\qquad
\rho_{\rm photon}(E)\,d\Omega = \frac{L^3\,\omega^2}{(2\pi c)^3\hbar}\,d\Omega .
\tag{3.3}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $L^3$ | quantisation volume; cancels against the $L^{-3}$ in $\lvert V_{fi}\rvert^2$ | $\text{m}^3$ |
| $p = \sqrt{2mE}$ | momentum of the emitted particle | kg m/s |
| $d\Omega$ | element of solid angle of the emission direction | sr |

Both follow from $d^3k = k^2\,dk\,d\Omega$ with $dE = (\hbar^2k/m)\,dk$ or $dE = \hbar c\,dk$. When the first-order matrix element vanishes or is not small, $V_{fi}$ is replaced by the matrix element of $\hat V+\hat V\hat G_0\hat V+\dots$ ([Module 09](../09-scattering-theory/README.md)).

### 3.2 The window of validity

The derivation used three inequalities, each about an energy scale. Let $B$ be the energy range on either side of $E_i$ over which $\lvert V_{fi}\rvert^2\rho$ is roughly constant (the half-width of the band; factors of two in its definition do not matter for the inequalities), $\Gamma = \hbar w$ the energy width that corresponds to the rate, and $d = 1/\rho$ the spacing of final levels.

1. *The peak must be narrower than the band:* $2\pi\hbar/t\ll B$, so $t\gg\hbar/B$. Before this the system has not had time to distinguish resonant from non-resonant states and every probability grows as $t^2$. Summing (2.1) over all final states without approximation,

$$
1-P_{\rm surv}(t) = \frac{t^2}{\hbar^2}\sum_{f\ne i}\lvert V_{fi}\rvert^2 = \frac{(\Delta E)^2t^2}{\hbar^2}
\qquad (t\ll\hbar/B),
\tag{3.4}
$$

**Symbols**

- $P_{\rm surv}(t)$: probability of finding the system still in $\lvert i\rangle$ (dimensionless).
- $\Delta E$: standard deviation of the full Hamiltonian in the state $\lvert i\rangle$ (J); $(\Delta E)^2 = \sum_{f\ne i}\lvert V_{fi}\rvert^2$.

which is the universal quadratic onset of Module 02 (equation 6.9 there) on which the quantum Zeno effect depends. For a flat band extending from $E_i-B$ to $E_i+B$ the first-order rate, the time derivative of the sum of (2.5) over the band, is $(\Gamma/\hbar)(2/\pi)\operatorname{Si}(Bt/\hbar)$, with $\operatorname{Si}$ the sine integral: it rises from zero, overshoots by 18% and settles to the golden-rule value within a few $\hbar/B$.

2. *Depletion must be negligible:* $wt\ll1$, so $t\ll\hbar/\Gamma$. This is a limitation of first order, not of the physics, and Section 3.3 removes it.

3. *The final states must act as a continuum:* the peak must contain many levels, $2\pi\hbar/t\gg d$, so $t\ll t_H\equiv2\pi\hbar/d$, the **Heisenberg time**. After $t_H$ the system resolves the individual levels.

For the three to be compatible one needs

$$
d\;\ll\;\Gamma\;\ll\;B .
$$

(No new symbols.) Many final states within the width, and a width small compared with the scale on which the continuum has structure. For an excited atom radiating into free space $d\to0$, $B\sim\hbar\omega_0\sim$ eV and $\Gamma\sim10^{-7}$ eV, and the rule holds superbly. In a high-finesse cavity $B$ is the cavity linewidth, and a coupling that exceeds it gives reversible exchange instead of decay.

### 3.3 Exponential decay, level shift and the natural line

To go beyond $wt\ll1$, sum the series. Take a discrete state $\lvert0\rangle$ of energy $E_0$ coupled to continuum states $\lvert k\rangle$ with matrix elements $V_k = \langle k\vert\hat V\vert0\rangle$, and no coupling among the $\lvert k\rangle$. Module 02 (Section 8.6) eliminated the partner states from Dyson's equation and found

$$
G_{00}(z) = \frac{1}{z-E_0-\Sigma(z)},
\qquad
\Sigma(z) = \sum_k\frac{\lvert V_k\rvert^2}{z-E_k} .
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $G_{00}(z)$ | matrix element $\langle0\vert(z-\hat H)^{-1}\vert0\rangle$ of the resolvent at complex energy $z$ | $\text{J}^{-1}$ |
| $\Sigma(z)$ | self-energy of the discrete state: the sum of all sequences $0\to k\to0$ | J |

For a continuum, $\Sigma$ has a branch cut along the real axis. Just above it, using $1/(x+i\epsilon) = \mathcal P(1/x)-i\pi\delta(x)$,

$$
\Sigma(E+i\epsilon) = \Delta(E)-\frac{i}{2}\Gamma(E),
\qquad
\Gamma(E) = 2\pi\,\lvert V(E)\rvert^2\rho(E),
\qquad
\Delta(E) = \mathcal P\!\!\int\frac{\lvert V(E')\rvert^2\rho(E')}{E-E'}\,dE' .
\tag{3.5}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\Gamma(E)$ | width function; at $E=E_0$ it is $\hbar$ times the golden-rule rate (3.2) | J |
| $\Delta(E)$ | level-shift function | J |
| $\mathcal P$ | Cauchy principal value | |
| $\lvert V(E)\rvert^2$ | $\lvert V_k\rvert^2$ averaged over the states at energy $E$ | $\text{J}^2$ |

Since $\lvert V\rvert^2\rho = \Gamma/2\pi$, the shift is $\Delta(E) = (1/2\pi)\,\mathcal P\!\int\Gamma(E')\,(E-E')^{-1}dE'$, which is half the Hilbert transform of $\Gamma$ (with the usual $1/\pi$ in the definition of the transform): the shift and the width of a level are a Kramers–Kronig pair, as the dispersion and attenuation of an anelastic medium are, and for the same reason (analyticity of a causal response in the upper half-plane).

If $\Sigma$ varies little over an energy range of order $\Gamma$ around $E_0$, replace it by its value there. Then $G_{00}(E+i\epsilon)\approx(E-E_0-\Delta+i\Gamma/2)^{-1}$, a pole in the lower half-plane reached by continuing through the cut, and inverting the transform of Module 02 (equation 6.11) gives

$$
\langle0\vert\hat U(t)\vert0\rangle = e^{-i(E_0+\Delta)t/\hbar}\,e^{-\Gamma t/2\hbar},
\qquad
P_{\rm surv}(t) = e^{-\Gamma t/\hbar},
\qquad
\tau = \frac{\hbar}{\Gamma} = \frac{1}{w} .
\tag{3.6}
$$

**Symbols**

- $\tau$: mean lifetime of the state (s).
- $\Gamma$, $\Delta$ without argument: the functions of (3.5) evaluated at $E_0$ (J).

The golden-rule rate therefore holds throughout $\hbar/B\ll t\ll t_H$, not only while $wt\ll1$: summing the series replaced $1-wt$ by $e^{-wt}$ and moved the level (Weisskopf and Wigner 1930).

For a band with constant $\lvert V\rvert^2\rho$ between $E_{\min}$ and $E_{\max}$ the principal-value integral is elementary:

$$
\Delta = \frac{\Gamma}{2\pi}\,\ln\frac{E_0-E_{\min}}{E_{\max}-E_0} .
\tag{3.7}
$$

**Symbols**

- $E_{\min}$, $E_{\max}$: lower and upper edges of the continuum (J), with $E_{\min}<E_0<E_{\max}$.

States below push the level up and states above push it down, as in second-order perturbation theory, and the shift vanishes when the level sits at the centre. For an atom coupled to the radiation field $\Delta$ is the Lamb shift ([Module 21](../21-qed/README.md)).

The populations of the final states follow from (1.2) with $c_0(t) = e^{-i\Delta t/\hbar}e^{-\Gamma t/2\hbar}$ inserted on the right:

$$
\lvert c_k(t\to\infty)\rvert^2 = \frac{\lvert V_k\rvert^2}{(E_k-E_0-\Delta)^2+\Gamma^2/4} .
\tag{3.8}
$$

(No new symbols.) The final states are populated in a Lorentzian of full width at half maximum $\Gamma$, and $\rho$ times (3.8) integrates to one. This is the **natural line shape**, and $\Gamma\tau = \hbar$ is the precise content of the "energy–time uncertainty relation" for a decaying state. The $\delta$ function in (3.2) is the limit $\Gamma\to0$: a decay does not conserve the *unperturbed* energy better than $\Gamma$, because $\lvert0\rangle$ is not an eigenstate of $\hat H$.

**What the pole approximation leaves out.** The correction to the rate is of relative order $\Gamma/B$. More fundamentally, decay is never exactly exponential. At short times it is quadratic, (3.4). At very long times it is a power law: the survival amplitude is the Fourier transform of a spectral function that vanishes below the threshold of the continuum, and such a transform cannot fall off exponentially (Khalfin 1957). The branch point at threshold supplies the tail, which for atomic and nuclear decays takes over only after tens of lifetimes. The short-time deviation was observed for atoms tunnelling out of an accelerated optical lattice (Wilkinson et al. 1997), and a long-time power law in the luminescence of dissolved organic molecules (Rothe, Hintschich and Monkman 2006).

### 3.4 An exactly solvable case

All of this can be checked on a model that is solved in closed form (Bixon and Jortner 1968, for radiationless transitions in molecules). A level at $E_0=0$ is coupled with the same real matrix element $W$ to an infinite ladder $E_k = kd$, $k = 0,\pm1,\pm2,\dots$ The golden rule gives $\Gamma = 2\pi W^2/d$.

*Eigenstates.* Writing an eigenvector as $a_0\lvert0\rangle+\sum_ka_k\lvert k\rangle$, the equations $(E-kd)a_k = Wa_0$ and $Ea_0 = W\sum_ka_k$ give the eigenvalue condition $E = W^2\sum_k(E-kd)^{-1} = (\pi W^2/d)\cot(\pi E/d)$, which has one root between each pair of ladder levels. Normalisation, with $\sum_k(E-kd)^{-2} = (\pi/d)^2[1+\cot^2(\pi E/d)]$, then gives the weight of the level in the eigenstate of energy $E_n$:

$$
\lvert\langle0\vert n\rangle\rvert^2 = \frac{W^2}{E_n^2+W^2+(\Gamma/2)^2} .
\tag{3.9}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $W$ | coupling matrix element between the level and each ladder state | J |
| $d$ | spacing of the ladder | J |
| $\lvert n\rangle$, $E_n$ | exact eigenstates and eigenvalues of the coupled system | dimensionless, J |

The discrete state is dissolved among the exact eigenstates in a Lorentzian of width $\Gamma$ (for $\Gamma\gg d$ the $W^2$ in the denominator is negligible). Decay is the dephasing of these components.

*Dynamics.* Eliminating the ladder amplitudes from (1.2) gives $\dot c_0(t) = -(W^2/\hbar^2)\int_0^t\sum_ke^{-ikd(t-t')/\hbar}c_0(t')\,dt'$. The sum over the equally spaced ladder is a comb of delta functions, $\sum_ke^{-ikds/\hbar} = t_H\sum_j\delta(s-jt_H)$, and since $W^2t_H/\hbar^2 = \Gamma/\hbar$ the equation becomes

$$
\dot c_0(t) = -\frac{\Gamma}{2\hbar}\,c_0(t)-\frac{\Gamma}{\hbar}\sum_{j\ge1}c_0(t-jt_H)\,\theta(t-jt_H) .
\tag{3.10}
$$

**Symbols**

- $t_H = 2\pi\hbar/d$: Heisenberg time (s).
- $\theta$: Heaviside step function.
- $j$: index of the recurrence.

(The factor $\tfrac12$ arises because the delta function at $s=0$ sits at the end of the integration range.) For $t<t_H$ only the first term acts and the decay is *exactly* exponential, with exactly the golden-rule rate. At $t_H$ the amplitude that left at $t=0$ comes back. For $\Gamma t_H/\hbar\gg1$, solving (3.10) on $t_H<t<2t_H$ with the source $-(\Gamma/\hbar)e^{-\Gamma(t-t_H)/2\hbar}$ gives

$$
P_{\rm surv}(t_H+s) = \left(\frac{\Gamma s}{\hbar}\right)^{2}e^{-\Gamma s/\hbar},
\qquad 0<s<t_H ,
\tag{3.11}
$$

**Symbols**

- $s = t-t_H$: time elapsed since the Heisenberg time (s).

a revival that peaks at $4/e^2 = 0.54$ at $s = 2\hbar/\Gamma$. Equation (3.10) is that of an oscillator attached to a string of finite length: the first term is radiation damping and the delayed terms are echoes from the far end. The mode spacing of a finite system is $2\pi\hbar$ over its round-trip time, and nothing done in less than the round-trip time can tell a finite system from an infinite one. Script 04 confirms (3.4) to (3.11) by exact diagonalisation.

## 4. Sudden and adiabatic change

Sections 2 and 3 expanded in the strength of $\hat V$. This section expands instead in how fast $\hat H(t)$ changes, compared with the natural time $\hbar/\lvert E_m-E_n\rvert$ of the system.

### 4.1 The sudden approximation

If the Hamiltonian changes from $\hat H_a$ to $\hat H_b$ in a time $T\ll\hbar/\lvert E_m-E_n\rvert$ for every pair of levels involved, the state has no time to respond, $\lvert\psi\rangle$ is the same just after as just before, and it must simply be re-expanded in the new eigenstates:

$$
P_n = \lvert\langle n_b\vert\psi\rangle\rvert^2 .
\tag{4.1}
$$

**Symbols**

- $\lvert n_b\rangle$: eigenstates of the Hamiltonian $\hat H_b$ after the change.
- $P_n$: probability of finding the system in $\lvert n_b\rangle$ afterwards (dimensionless). Corrections are of relative order $(T\,\Delta E/\hbar)^2$.

When tritium $\beta$-decays the nuclear charge goes from 1 to 2 while a keV electron crosses the atom in about $a_0/v\approx10^{-18}$ s, against an orbital time $\hbar/E_h = 2.4\times10^{-17}$ s. The atomic electron finds itself in the hydrogen $1s$ state around a helium nucleus, and the probability that the $\mathrm{He}^+$ ion is left in its ground state is the squared overlap of two $1s$ functions, $[4ZZ'/(Z+Z')^2]^3 = (8/9)^3 = 0.702$. The remaining 30% of decays leave an excited or doubly ionised ion (Problem 2); the corresponding distribution for molecular tritium is a required input to neutrino-mass measurements at the $\beta$ endpoint.

### 4.2 The adiabatic theorem

Now let $\hat H(t)$ change slowly. At each instant it has eigenstates and eigenvalues,

$$
\hat H(t)\lvert n(t)\rangle = E_n(t)\lvert n(t)\rangle,
\qquad
\lvert\psi(t)\rangle = \sum_nc_n(t)\,e^{i\theta_n(t)}\lvert n(t)\rangle,
\qquad
\theta_n(t) = -\frac{1}{\hbar}\int_0^tE_n(t')\,dt' .
\tag{4.2}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\lvert n(t)\rangle$, $E_n(t)$ | instantaneous (adiabatic) eigenstates and energies; assumed non-degenerate | dimensionless, J |
| $\theta_n(t)$ | dynamical phase, the generalisation of $-E_nt/\hbar$ | rad |
| $c_n(t)$ | amplitude in the instantaneous eigenbasis (redefined relative to Section 1) | dimensionless |

Insert the expansion in $i\hbar\,\partial_t\lvert\psi\rangle = \hat H\lvert\psi\rangle$. The terms from $\dot\theta_n$ cancel the right-hand side, leaving $\sum_n(\dot c_n\lvert n\rangle+c_n\lvert\dot n\rangle)e^{i\theta_n} = 0$. Projecting on $\langle m\rvert$,

$$
\dot c_m = -c_m\langle m\vert\dot m\rangle-\sum_{n\ne m}c_n\,\langle m\vert\dot n\rangle\,e^{i(\theta_n-\theta_m)} .
\tag{4.3}
$$

**Symbols**

- $\lvert\dot n\rangle$: time derivative of the instantaneous eigenstate.

This is exact. The couplings follow by differentiating the eigenvalue equation in (4.2) and projecting on $\langle m\rvert$ with $m\ne n$:

$$
\langle m\vert\dot n\rangle = \frac{\langle m\vert\dot{\hat H}\vert n\rangle}{E_n-E_m} .
\tag{4.4}
$$

**Symbols**

- $\dot{\hat H}$: time derivative of the Hamiltonian (J/s).

The sum in (4.3) carries the factor $e^{i(\theta_n-\theta_m)}$, which oscillates at the instantaneous Bohr frequency $(E_n-E_m)/\hbar$. If the couplings (4.4) vary slowly on that scale the oscillation averages their effect away, and what remains is $\dot c_m = -c_m\langle m\vert\dot m\rangle$, with solution

$$
c_m(t) = c_m(0)\,e^{i\gamma_m(t)},
\qquad
\gamma_m(t) = i\int_0^t\langle m(t')\vert\dot m(t')\rangle\,dt' .
\tag{4.5}
$$

**Symbols**

- $\gamma_m(t)$: geometric phase (rad). It is real, because differentiating $\langle m\vert m\rangle = 1$ shows that $\langle m\vert\dot m\rangle$ is imaginary.

**Adiabatic theorem** (Born and Fock 1928; Kato 1950): a system prepared in a non-degenerate instantaneous eigenstate of a slowly varying Hamiltonian stays in that eigenstate, acquiring the dynamical phase $\theta_m$ and the geometric phase $\gamma_m$. Populations $\lvert c_m\rvert^2$ are constant. The eigenstate itself may change beyond recognition; the label is conserved.

To estimate the error, integrate the dropped term by parts once. The amplitude leaking from $n$ to $m$ is of order $\lvert\langle m\vert\dot n\rangle\rvert$ divided by the oscillation frequency, which with (4.4) gives the **adiabatic condition**

$$
\frac{\hbar\,\lvert\langle m\vert\dot{\hat H}\vert n\rangle\rvert}{(E_n-E_m)^2}\ll1
\qquad\text{for all } m\ne n .
\tag{4.6}
$$

(No new symbols.) The gap enters squared: once because a small gap makes the eigenstates turn quickly, (4.4), and once because it makes the averaging slow.

Three qualifications.

- *Condition (4.6) is local, and not sufficient in general.* It assumed that $\langle m\vert\dot n\rangle$ has no Fourier component at the Bohr frequency. A weak drive *resonant* with the gap satisfies (4.6) at every instant and still produces a complete Rabi flip, given time (Marzlin and Sanders 2004). The theorem proper concerns a family $\hat H(t/T)$ traversed in total time $T$ with a gap that stays open: the transition amplitude then vanishes as $1/T$.
- *For a smooth sweep the transition probability is exponentially small,* $e^{-cT}$, as (2.3) suggested and the Landau–Zener formula (6.3) shows. The power law of the simple estimate comes from the ends of the interval, where the sweep starts and stops.
- *Degeneracies end the argument.* If two levels cross, (4.4) diverges and the state does not follow.

The classical ancestor is the adiabatic invariant. For a pendulum whose string is slowly shortened $E$ and $\omega$ both change but $E/\omega$ does not, and $E/\omega = (n+\tfrac12)\hbar$ is what the quantum number counts. The Born–Oppenheimer approximation of [Module 07](../07-approximation-methods/README.md) is the adiabatic theorem with the nuclear coordinates as the slow parameters.

## 5. The driven two-level atom

### 5.1 Rabi's solution

An atom with ground state $\lvert g\rangle$ and excited state $\lvert e\rangle$, separated by $\hbar\omega_0$, is driven by a field oscillating at $\omega\approx\omega_0$: $\hat H = \hbar\omega_0\lvert e\rangle\langle e\rvert+\hbar\Omega\cos\omega t\,(\lvert e\rangle\langle g\rvert+\lvert g\rangle\langle e\rvert)$. Module 02 (Section 8.5) moved to the frame rotating at the drive frequency, $\lvert\tilde\psi\rangle = \tilde c_g\lvert g\rangle+\tilde c_e\lvert e\rangle$ with $\tilde c_e = e^{i\omega t}\langle e\vert\psi\rangle$, and dropped the terms oscillating at $2\omega$ (the rotating-wave approximation, examined in Section 9). The result, in the basis $(\lvert g\rangle,\lvert e\rangle)$, is

$$
\hat{\tilde H} = \hbar\begin{pmatrix}0&\Omega/2\\ \Omega/2&-\delta\end{pmatrix},
\qquad
\delta = \omega-\omega_0,
\qquad
\Omega' = \sqrt{\Omega^2+\delta^2} .
\tag{5.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\omega_0$ | transition angular frequency | rad/s |
| $\Omega$ | Rabi angular frequency. For an electric-dipole transition $\hbar\Omega = \lvert\langle e\vert\hat{\mathbf d}\vert g\rangle\cdot\mathbf E_0\rvert$; for a magnetic one $\hbar\Omega = \lvert\langle e\vert\hat{\boldsymbol\mu}\vert g\rangle\cdot\mathbf B_0\rvert$ | rad/s |
| $\delta$ | detuning of the drive from resonance | rad/s |
| $\Omega'$ | generalised Rabi frequency | rad/s |

This is a static two-level problem, and its propagator is a rotation (Module 02, equation 8.4):

$$
\hat U(t) = e^{i\delta t/2}\left[\cos\frac{\Omega't}{2}\,\mathbb 1-i\sin\frac{\Omega't}{2}\;\frac{\Omega\,\sigma_x+\delta\,\sigma_z}{\Omega'}\right],
\qquad
P_e(t) = \frac{\Omega^2}{\Omega'^2}\sin^2\frac{\Omega't}{2} .
\tag{5.2}
$$

**Symbols**

- $\sigma_x,\sigma_z$: Pauli matrices in the basis $(\lvert g\rangle,\lvert e\rangle)$, so $\sigma_z = \lvert g\rangle\langle g\rvert-\lvert e\rangle\langle e\rvert$.
- $P_e(t)$: probability of finding the atom excited after a time $t$, starting from $\lvert g\rangle$ (dimensionless).

For a field that *rotates* instead of oscillating along a fixed axis (a circularly polarised magnetic field acting on a spin, the problem Rabi solved in 1937) there is no counter-rotating term, and (5.1) and (5.2) are exact. For a linearly oscillating field they are the rotating-wave approximation, good when $\Omega,\lvert\delta\rvert\ll\omega_0$. On resonance the population cycles completely at frequency $\Omega$, which no finite order of Section 2 reproduces; (2.5) is the limit $\Omega t\ll1$. A pulse of duration $\tau$ with $\Omega\tau = \pi$ (a $\pi$ pulse) inverts the atom; $\Omega\tau = \pi/2$ makes the equal superposition $(\lvert g\rangle-i\lvert e\rangle)/\sqrt2$. For a pulse with a time-dependent envelope on resonance only the area $\int\Omega\,dt$ matters.

As a function of detuning at fixed $\tau$, (5.2) is the **Rabi lineshape**. For a $\pi$ pulse its full width at half maximum is $0.799/\tau$ in hertz; for a weak pulse it is the $\operatorname{sinc}^2$ of (2.5) with width $0.886/\tau$. The linewidth is set by the Fourier transform of the interrogation time.

### 5.2 The Bloch vector and the optical Bloch equations

Rabi's solution describes an atom that never decays. To include decay one needs populations and coherences separately. Define, from the rotating-frame amplitudes,

$$
u = 2\operatorname{Re}(\tilde c_e\tilde c_g^*),\qquad
v = -2\operatorname{Im}(\tilde c_e\tilde c_g^*),\qquad
w = \lvert\tilde c_e\rvert^2-\lvert\tilde c_g\rvert^2 ,
\qquad
\frac{d}{dt}\begin{pmatrix}u\\v\\w\end{pmatrix} = \begin{pmatrix}\Omega\\0\\-\delta\end{pmatrix}\times\begin{pmatrix}u\\v\\w\end{pmatrix} .
\tag{5.3}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $u$, $v$ | components of the atomic dipole in phase and in quadrature with the drive, in units of the transition dipole | dimensionless |
| $w$ | population inversion: $-1$ in the ground state, $+1$ in the excited state | dimensionless |

The precession equation follows from (5.1); it is the Bloch sphere of Module 02 with the excited state at the north pole, the atomic-physics convention. A pure state has $u^2+v^2+w^2 = 1$.

Spontaneous emission at rate $\Gamma$ (Section 8.3) changes this. By (3.6) the excited-state amplitude decays as $e^{-\Gamma t/2}$, so the population $\lvert\tilde c_e\rvert^2$ decays at $\Gamma$ and the coherence $\tilde c_e\tilde c_g^*$ at $\Gamma/2$. The population lost from $\lvert e\rangle$ reappears in $\lvert g\rangle$, but incoherently, since the emitted photon carries away the phase information. The atom is then described by a density matrix rather than a state vector ([Module 13](../13-density-matrices-entanglement/README.md)), with $u$, $v$, $w$ defined as above from its elements. The resulting **optical Bloch equations** are

$$
\dot u = \delta\,v-\gamma_\perp u,\qquad
\dot v = -\delta\,u-\Omega\,w-\gamma_\perp v,\qquad
\dot w = \Omega\,v-\Gamma\,(w+1),
\qquad
\gamma_\perp = \frac{\Gamma}{2}+\gamma_\phi .
\tag{5.4}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\Gamma$ | spontaneous decay rate of the excited state, here an angular rate $1/\tau$ (Section 3 used the same letter for the energy width $\hbar/\tau$) | $\text{s}^{-1}$ |
| $\gamma_\perp$ | decay rate of the coherence | $\text{s}^{-1}$ |
| $\gamma_\phi$ | pure dephasing rate from collisions or field noise; zero for an isolated atom | $\text{s}^{-1}$ |

These are the Bloch equations of magnetic resonance (Module 05, equation 5.11) with $T_1 = 1/\Gamma$, $T_2 = 1/\gamma_\perp\le2T_1$ and equilibrium inversion $-1$; note that Module 05 defines its detuning with the opposite sign. Their systematic derivation, from the Lindblad equation, is in [Module 14](../14-open-systems-decoherence/README.md). Setting the derivatives to zero with $\gamma_\phi = 0$ gives the steady state

$$
\rho_{ee} = \frac{1+w}{2} = \frac{\Omega^2/4}{\delta^2+\Gamma^2/4+\Omega^2/2} = \frac12\,\frac{s_0}{1+s_0+4\delta^2/\Gamma^2},
\qquad
s_0 = \frac{2\Omega^2}{\Gamma^2} = \frac{I}{I_{\rm sat}} .
\tag{5.5}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\rho_{ee}$ | steady-state probability of being excited | dimensionless |
| $s_0$ | on-resonance saturation parameter | dimensionless |
| $I$, $I_{\rm sat}$ | intensity of the light; saturation intensity, $I_{\rm sat} = \pi hc\,\Gamma/3\lambda^3$ for a closed transition driven with matched polarisation ($\lambda$ the wavelength) | $\text{W m}^{-2}$ |

Three facts follow. The excited population never exceeds $\tfrac12$: a steady drive cannot invert a two-level atom, which is why lasers need a third level. The atom scatters photons at the rate $\Gamma\rho_{ee}$, at most $\Gamma/2$. And the line is a Lorentzian of full width $\Gamma\sqrt{1+s_0}$: **power broadening**. For weak light the scattering rate $\Gamma s_0/2$ divided by the photon flux $I/\hbar\omega$ is the resonant cross-section $\sigma_0 = 3\lambda^2/2\pi$, set by the wavelength and not by the size of the atom. When $\Omega\gg\Gamma$ the steady state is approached through a Rabi oscillation damped at the rate $3\Gamma/4$.

### 5.3 Ramsey's method of separated oscillatory fields

To measure $\omega_0$ precisely one wants a narrow line, hence by Section 5.1 a long interaction. Ramsey (1950) pointed out that the field need not be on for the whole time. Apply a short pulse of duration $\tau$, wait a time $T\gg\tau$ with the field off, and apply a second, identical pulse, phase-coherent with the first. Multiplying the three propagators (5.2), with $\Omega=0$ for the middle one,

$$
P_e = \frac{4\Omega^2}{\Omega'^2}\,\sin^2\frac{\Omega'\tau}{2}\left[\cos\frac{\Omega'\tau}{2}\cos\frac{\delta T}{2}-\frac{\delta}{\Omega'}\sin\frac{\Omega'\tau}{2}\sin\frac{\delta T}{2}\right]^2 .
\tag{5.6}
$$

**Symbols**

- $\tau$: duration of each pulse (s).
- $T$: field-free interval between the pulses (s).

For $\pi/2$ pulses and detunings $\lvert\delta\rvert\ll\Omega$ this reduces to

$$
P_e = \cos^2\frac{\delta T}{2} = \frac12\bigl[1+\cos(\delta T)\bigr],
\qquad
\Delta\nu_{\rm FWHM} = \frac{1}{2T} .
\tag{5.7}
$$

**Symbols**

- $\Delta\nu_{\rm FWHM}$: full width at half maximum of the central fringe (Hz).

On the Bloch sphere: the first $\pi/2$ pulse turns the vector from the south pole to the equator, creating a dipole oscillating at $\omega_0$. During $T$ the dipole runs free at $\omega_0$ while the oscillator runs at $\omega$, so in the rotating frame the vector precesses about the vertical through $\delta T$. The second pulse converts that angle into a population: fully excited if the two have stayed in phase, back in the ground state if they are $\pi$ apart. The measurement compares two clocks, the atom and the oscillator, and the fringes are interference in time between excitation at the first pulse and at the second. Their envelope is the Rabi line of a single pulse, of width about $1/\tau$.

Compared with a single pulse of length $T$, the central fringe is 0.6 times as wide; the atoms spend the time $T$ in no field at all, so inhomogeneity and power shifts of the drive do not accumulate; and any phase the atom acquires between the pulses is read out as a fringe shift. The last property makes the sequence an interferometer for whatever shifts the phase: a magnetic field, an electric dipole moment, or, with light pulses that also transfer momentum, gravity ([Module 17](../17-quantum-metrology-sensing/README.md)).

A $\pi$ pulse inserted at $T/2$ reverses the sense in which phase accumulates, so a constant detuning cancels and only its changes survive: the Hahn echo of Module 05. Trains of $\pi$ pulses (Carr–Purcell–Meiboom–Gill) repeat the trick and act as narrow-band filters for the noise on the system.

## 6. The Landau–Zener problem

The adiabatic theorem says a slowly swept system follows its level. The simplest question about failure is: two levels that would cross are coupled by a constant $W$ and swept through the avoided crossing at a constant rate. In the basis of uncoupled ("diabatic") states

$$
\hat H(t) = \begin{pmatrix}\alpha t/2&W\\W&-\alpha t/2\end{pmatrix},
\qquad
E_\pm(t) = \pm\sqrt{(\alpha t/2)^2+W^2} .
\tag{6.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\alpha$ | rate of change of the diabatic energy difference, $d(E_1-E_2)/dt$; taken positive | J/s |
| $W$ | coupling between the diabatic states; real | J |
| $E_\pm(t)$ | adiabatic energies; minimum gap $2W$ at $t=0$ | J |

The system starts in diabatic state 1 at $t\to-\infty$. The single dimensionless parameter is $W^2/\hbar\alpha$, and condition (4.6), evaluated at $t=0$ where it is most stringent, reads $\hbar\alpha/8W^2\ll1$.

*Weak coupling.* In the interaction picture with respect to the diagonal part, first-order theory (2.1) gives the amplitude transferred to state 2 as $-(iW/\hbar)\int_{-\infty}^{\infty}e^{-i\alpha t^2/2\hbar}dt$, a Fresnel integral of modulus $\sqrt{2\pi\hbar/\alpha}$. Hence

$$
P_{1\to2} = \frac{2\pi W^2}{\hbar\alpha}
\qquad (W^2\ll\hbar\alpha) .
\tag{6.2}
$$

(No new symbols.) By stationary phase the transfer happens within $\lvert t\rvert\lesssim\sqrt{\hbar/\alpha}$ of the crossing. Before and after, the levels are too far apart for $W$ to act.

*Exact solution.* Write $c_1 = A\,e^{-i\alpha t^2/4\hbar}$ and $c_2 = B\,e^{+i\alpha t^2/4\hbar}$. The Schrödinger equation becomes $i\hbar\dot A = WBe^{i\alpha t^2/2\hbar}$ and $i\hbar\dot B = WAe^{-i\alpha t^2/2\hbar}$, and eliminating $B$,

$$
\ddot A-\frac{i\alpha t}{\hbar}\,\dot A+\frac{W^2}{\hbar^2}\,A = 0 .
$$

**Symbols**

- $A(t)$, $B(t)$: amplitudes of diabatic states 1 and 2 with the phases of their uncoupled energies removed (dimensionless).

This is Weber's equation, and $A$ is an entire function of complex $t$. For large $\lvert t\rvert$ it has two kinds of solution: a slowly varying one, $A_1\propto t^{-iW^2/\hbar\alpha}$, from balancing the last two terms, and a rapidly varying one, $A_2\propto t^{-1+iW^2/\hbar\alpha}\,e^{i\alpha t^2/2\hbar}$, from balancing the first two. The initial condition $B\to0$ at $t\to-\infty$ selects pure $A_1$ there, since $B\propto\dot Ae^{-i\alpha t^2/2\hbar}$ vanishes for $A_1$ but not for $A_2$. Now continue from the negative to the positive real axis along a large semicircle $t = \lvert t\rvert e^{i\varphi}$ in the *upper* half-plane, $\varphi$ running from $\pi$ to 0. In the sector $\pi/2<\varphi<\pi$ the factor $e^{i\alpha t^2/2\hbar}$ is exponentially large, so $A_1$ is the recessive solution there, and a solution that is recessive in one sector keeps its asymptotic form throughout the two neighbouring sectors (the standard result on the Stokes phenomenon; for Weber functions, $D_\nu(z)\sim z^\nu e^{-z^2/4}$ for $\lvert\arg z\rvert<3\pi/4$). In $0<\varphi<\pi/2$ any admixture of $A_2$ is exponentially small, and on the positive real axis it falls off as $1/t$. So $A(t)\to t^{-iW^2/\hbar\alpha}$ at both ends, with $\arg t$ reduced continuously from $\pi$ to 0:

$$
\frac{A(+\infty)}{A(-\infty)} = \frac{\lvert t\rvert^{-iW^2/\hbar\alpha}}{(\lvert t\rvert e^{i\pi})^{-iW^2/\hbar\alpha}} = e^{-\pi W^2/\hbar\alpha},
\qquad
P_{\rm dia} = \lvert A(+\infty)\rvert^2 = \exp\left(-\frac{2\pi W^2}{\hbar\alpha}\right) .
\tag{6.3}
$$

**Symbols**

- $P_{\rm dia}$: probability of remaining in the initial diabatic state, that is, of jumping from one adiabatic level to the other (dimensionless). The probability of following the adiabatic level is $1-P_{\rm dia}$.

This is the **Landau–Zener formula** (Landau, Zener, Stückelberg and Majorana, independently, 1932); the route through Weber functions is Zener's. (Continuation through the lower half-plane fails: there $A_1$ is dominant first, it acquires an admixture of $A_2$ that is recessive and so invisible, and that admixture becomes the dominant term in the next sector.) The formula is exact for all $W^2/\hbar\alpha$, reduces to (6.2) when expanded, and in the adiabatic limit has an essential singularity at $\alpha = 0$: no power series in the sweep rate reproduces it. The exponent also follows from the adiabatic levels alone, as twice the imaginary part of $\int(E_+-E_-)\,dt/\hbar$ from the real axis to the complex time $t_c = 2iW/\alpha$ at which the two levels meet (Dykhne's formula); the integral is $i\pi W^2/\hbar\alpha$. A non-adiabatic transition is in this sense tunnelling in time.

*Two passages.* If the sweep reverses and the crossing is traversed twice, the system can reach the other level by jumping at the first passage and following at the second, or the reverse. The two paths interfere:

$$
P_{\rm transfer} = 4P_{\rm dia}(1-P_{\rm dia})\,\sin^2\Phi_{\rm St},
\qquad
\Phi_{\rm St} = \frac{1}{2\hbar}\int_{t_1}^{t_2}(E_+-E_-)\,dt+\varphi_S .
\tag{6.4}
$$

**Symbols**

- $P_{\rm transfer}$: probability of ending on the other adiabatic level after both passages (dimensionless); $P_{\rm dia}$ is (6.3) with the sweep rate at the crossings.
- $t_1$, $t_2$: times of the two passages (s).
- $\Phi_{\rm St}$: Stückelberg phase (rad); $\varphi_S$ is a phase acquired at the crossings, between 0 (adiabatic limit) and $\pi/4$ (weak coupling).

These Stückelberg oscillations are two-path interference in time, and a standard tool for characterising solid-state qubits.

## 7. Geometric phases

### 7.1 Berry's phase

Return to the phase $\gamma_m$ of (4.5). Let the Hamiltonian depend on time through parameters $\mathbf R(t)$ (the components of a field, the positions of nuclei), so $\lvert\dot n\rangle = \nabla_{\mathbf R}\lvert n\rangle\cdot\dot{\mathbf R}$. For years $\gamma$ was dismissed as removable by redefining the phase of $\lvert n(\mathbf R)\rangle$. Berry (1984) observed that when the parameters are taken slowly around a *closed* circuit $C$ this is not so:

$$
\gamma_n(C) = \oint_C\mathbf A_n\cdot d\mathbf R,
\qquad
\mathbf A_n(\mathbf R) = i\,\langle n(\mathbf R)\vert\nabla_{\mathbf R}\,n(\mathbf R)\rangle .
\tag{7.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\mathbf R$ | the set of external parameters on which $\hat H$ depends | those of the parameters |
| $C$ | closed path in parameter space | |
| $\mathbf A_n(\mathbf R)$ | Berry connection of level $n$ | inverse units of $\mathbf R$ |
| $\gamma_n(C)$ | Berry phase | rad |

Under a change of phase convention $\lvert n\rangle\to e^{i\chi(\mathbf R)}\lvert n\rangle$ the connection changes as $\mathbf A_n\to\mathbf A_n-\nabla\chi$, like a vector potential under a gauge transformation, and $\gamma_n(C)$ changes by $-\oint\nabla\chi\cdot d\mathbf R$, which is a multiple of $2\pi$ for any single-valued $e^{i\chi}$. The phase factor $e^{i\gamma_n(C)}$ is therefore independent of convention and measurable, by interference with a copy of the system that did not go round. It depends on the path but not on how fast the path is traversed, hence "geometric".

By Stokes' theorem, for a three-component $\mathbf R$,

$$
\gamma_n(C) = \iint_S\mathbf F_n\cdot d\mathbf S,
\qquad
\mathbf F_n = \nabla\times\mathbf A_n = -\operatorname{Im}\sum_{m\ne n}\frac{\langle n\vert\nabla\hat H\vert m\rangle\times\langle m\vert\nabla\hat H\vert n\rangle}{(E_m-E_n)^2} .
\tag{7.2}
$$

**Symbols**

- $S$: any surface in parameter space bounded by $C$.
- $\mathbf F_n$: Berry curvature, the analogue of a magnetic field in parameter space (inverse square of the units of $\mathbf R$). It is independent of phase convention.

The second form follows from $\mathbf F_n = i\langle\nabla n\rvert\times\lvert\nabla n\rangle$, a complete set of states and (4.4). It shows where the curvature comes from: points of degeneracy, $E_m = E_n$, are its sources. The discrete form of (7.1) is the most useful numerically. Divide the loop into points $\mathbf R_1,\dots,\mathbf R_N$; since $\langle n_k\vert n_{k+1}\rangle\approx1-i\mathbf A_n\cdot\delta\mathbf R$,

$$
\gamma_n(C) = -\arg\prod_{k=1}^{N}\langle n(\mathbf R_k)\vert n(\mathbf R_{k+1})\rangle,
\qquad
\mathbf R_{N+1}\equiv\mathbf R_1 .
\tag{7.3}
$$

(No new symbols.) Every ket appears once as a ket and once as a bra, so arbitrary phases returned by an eigensolver cancel.

If $\hat H(\mathbf R)$ is real and symmetric the eigenvectors can be chosen real, $\mathbf A$ vanishes locally, and $e^{i\gamma}$ can only be $\pm1$. It is $-1$ for a circuit around a conical intersection of two levels: the electronic wavefunction of a molecule changes sign when the nuclei are carried around such a point (Herzberg and Longuet-Higgins 1963), and the Born–Oppenheimer nuclear wavefunction must compensate.

### 7.2 Spin-½ in a slowly turning field

Take $\hat H = \tfrac12\hbar\omega_L\,\hat{\mathbf n}\cdot\boldsymbol\sigma$ with $\hat{\mathbf n}$ a unit vector in the direction $(\theta,\phi)$, and follow the upper state:

$$
\lvert+\hat{\mathbf n}\rangle = \begin{pmatrix}\cos(\theta/2)\\e^{i\phi}\sin(\theta/2)\end{pmatrix},
\qquad
A_\phi \equiv i\,\langle+\hat{\mathbf n}\vert\partial_\phi\vert+\hat{\mathbf n}\rangle = -\sin^2\frac\theta2,
\qquad
A_\theta = 0 .
\tag{7.4}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\omega_L$ | Larmor angular frequency; the level splitting is $\hbar\omega_L$ | rad/s |
| $\theta$, $\phi$ | polar and azimuthal angles of the field direction $\hat{\mathbf n}$ | rad |
| $A_\phi$, $A_\theta$ | components of the Berry connection along the coordinates $\phi$ and $\theta$ | dimensionless |

Carrying $\hat{\mathbf n}$ once around a cone of half-angle $\theta$ gives $\gamma_+ = \oint A_\phi\,d\phi = -2\pi\sin^2(\theta/2) = -\pi(1-\cos\theta)$, and $2\pi(1-\cos\theta)$ is the solid angle of the cone. The general statement, which follows from (7.2), is

$$
\gamma_\pm(C) = \mp\frac{\Omega_C}{2},
\qquad\text{and for spin projection } m \text{ along the field:}\quad
\gamma_m(C) = -m\,\Omega_C .
\tag{7.5}
$$

**Symbols**

- $\Omega_C$: solid angle subtended at the origin by the circuit that the field direction traces on the unit sphere (sr), counted positive for a counter-clockwise circuit seen from outside.
- $m$: eigenvalue of $\hat{\mathbf n}\cdot\hat{\mathbf J}/\hbar$ for a spin of any magnitude (dimensionless).

The curvature is that of a monopole of strength $-m$ at the origin of field space, $\mathbf F_m = -m\,\mathbf R/R^3$, the point where the levels are degenerate. The phase convention in (7.4) is singular at the south pole, where $\phi$ is undefined but the lower component does not vanish; the alternative $(e^{-i\phi}\cos\tfrac\theta2,\sin\tfrac\theta2)$ is singular at the north pole instead. No convention is regular everywhere. The total flux of $\mathbf F_m$ through the sphere, $-4\pi m$, is $2\pi$ times an integer, the simplest example of a Chern number ([Module 26](../26-topological-phases/README.md)).

Carrying the field once around the equator, $\theta = \pi/2$, gives $\gamma_+ = -\pi$: the sign change of a spinor under a full rotation (Module 05) reappears as a Berry phase.

How slow is slow enough? A field of fixed magnitude rotating about $z$ at angular velocity $\omega_r$ is exactly solvable in the frame rotating with it (Problem 8). After one turn the phase beyond the dynamical one is

$$
\gamma_+^{\rm exact} = -\pi(1-\cos\theta)-\frac{\pi}{2}\sin^2\theta\,\frac{\omega_r}{\omega_L}+O\!\left(\frac{\omega_r^2}{\omega_L^2}\right) ,
\tag{7.6}
$$

**Symbols**

- $\omega_r$: angular velocity at which the field direction is carried around the cone (rad/s).

and the probability of leaving the eigenstate is at most $(\omega_r\sin\theta/\omega_L)^2$ to leading order, in agreement with (4.6). The Berry phase was measured with neutrons in a helical field (Bitter and Dubbers 1987); script 03 does that calculation.

The restriction to slow change can be lifted. For any evolution that returns the *state* to itself up to a phase, the total phase minus the dynamical phase $-\hbar^{-1}\int\langle\psi\vert\hat H\vert\psi\rangle\,dt$ is minus half the solid angle enclosed by the path of the Bloch vector itself (Aharonov and Anandan 1987). Berry's phase is the case in which the Bloch vector follows the field.

### 7.3 Pancharatnam's phase

The state need not even evolve continuously. Given three states, the phase of the cyclic product of overlaps is fixed by the geometry of the three points on the Bloch (or Poincaré) sphere:

$$
\arg\bigl(\langle A\vert B\rangle\langle B\vert C\rangle\langle C\vert A\rangle\bigr) = \frac{\Omega_{ABC}}{2} .
\tag{7.7}
$$

**Symbols**

- $\lvert A\rangle,\lvert B\rangle,\lvert C\rangle$: three states of a two-level system, for instance three polarisations of light.
- $\Omega_{ABC}$: signed solid angle of the geodesic triangle with vertices at the three Bloch vectors (sr), positive when $A\to B\to C$ runs counter-clockwise seen from outside.

This is (7.3) with three points, the phases of the three kets cancelling as before. Pancharatnam (1956) found it for polarised light: a beam passed through polarisers that project it successively onto $B$, $C$ and back onto $A$ returns to its original polarisation with its phase shifted by half the solid angle of $ABC$, the sign depending on the sense of the circuit. For horizontal linear, diagonal linear and circular polarisation the triangle is an octant and the phase is $\pi/4$. Metasurface optics that shape wavefronts by rotating local polarisation elements work by this phase.

### 7.4 Classical relatives

None of this requires $\hbar$. It requires a vector carried along a path on a curved space under a rule that forbids it to rotate locally. When the path closes, the vector has turned by an angle fixed by the enclosed curvature: a holonomy.

*The Foucault pendulum.* The pendulum's period (16.4 s for Foucault's 67 m pendulum in the Panthéon, 1851) is very short compared with a day, so the swing plane is transported adiabatically along a circle of latitude $\lambda$: it does not rotate about the local vertical, and the local vertical is carried around a cone. After one sidereal day the plane has turned, relative to the ground, by $-2\pi\sin\lambda$ (clockwise in the northern hemisphere), which differs from a full turn by $2\pi(1-\sin\lambda)$, the solid angle of the polar cap enclosed by the circle. In Paris ($\lambda = 48.85^\circ$) the rate is $11.3^\circ$ per hour and a full turn takes 31.8 hours. Only at the pole is the answer the naive one.

*Polarisation along a twisted ray.* In a smoothly varying isotropic medium the polarisation of a transverse wave (an S wave, or light in a coiled fibre) is parallel-transported along the ray: it stays perpendicular to the ray and does not rotate about it. If the ray is not planar, its tangent $\hat{\mathbf t}$ traces a curve on the sphere of directions, and when $\hat{\mathbf t}$ returns to its initial direction the polarisation has rotated by the solid angle that curve encloses (Rytov 1938; demonstrated in a helically wound optical fibre by Tomita and Chiao 1986). In quantum language the two circular polarisations are helicity states $m = \pm1$ with phases $\mp\Omega_C$ by (7.5), and a linear polarisation, their superposition, rotates by $\Omega_C$. A spin-½ gets half of this. The general classical statement is Hannay's angle (1985): when the parameters of an integrable system are taken slowly round a circuit, its angle variables are shifted by a geometric amount.

## 8. Light and matter

### 8.1 The electric-dipole interaction

An atom in an electromagnetic wave is described by the minimal-coupling Hamiltonian of [Module 06](../06-central-potentials-hydrogen/README.md). For optical transitions the wavelength is far larger than the atom ($ka_0 = 2.7\times10^{-3}$ for Lyman-$\alpha$), so the field is uniform across it, and a gauge transformation brings the coupling to the form

$$
\hat V(t) = -\hat{\mathbf d}\cdot\mathbf E(t),
\qquad
\hat{\mathbf d} = -e\sum_j\hat{\mathbf r}_j .
\tag{8.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\hat{\mathbf d}$ | electric dipole moment operator of the atom; the sum is over its electrons, $e>0$ | C m |
| $\mathbf E(t)$ | electric field of the wave evaluated at the nucleus | V/m |
| $\hat{\mathbf r}_j$ | position of electron $j$ relative to the nucleus | m |

This is the **dipole approximation**. The next terms in $ka_0$, the magnetic-dipole and electric-quadrupole couplings, have matrix elements smaller by a factor of order $\alpha\approx1/137$. For the field $\mathbf E_0\cos\omega t$, (8.1) is the harmonic perturbation (2.6) with $\hat F = -\tfrac12\hat{\mathbf d}\cdot\mathbf E_0$, and the Rabi frequency of (5.1) is $\Omega = \lvert\mathbf d_{eg}\cdot\mathbf E_0\rvert/\hbar$ with $\mathbf d_{eg} = \langle e\vert\hat{\mathbf d}\vert g\rangle$.

### 8.2 Absorption and stimulated emission in broadband light

Sections 5 and 2.3 treated a monochromatic drive, which gives oscillation. Thermal light is the opposite limit: a continuum of frequencies with random phases. Each frequency component contributes a probability (2.5) and, the phases being random, probabilities add. A component at $\omega$ with amplitude $E_0$ has energy density $\tfrac12\varepsilon_0E_0^2$, which becomes $u(\omega)\,d\omega$; the frequency integral of the $\sin^2$ factor is again (3.1); and for unpolarised isotropic radiation $\lvert\mathbf d_{eg}\cdot\hat{\boldsymbol\epsilon}\rvert^2$ averages to $\tfrac13\lvert\mathbf d_{eg}\rvert^2$. The result is a rate,

$$
W_{g\to e} = B\,u(\omega_0),
\qquad
B = \frac{\pi\,\lvert\mathbf d_{eg}\rvert^2}{3\varepsilon_0\hbar^2} .
\tag{8.2}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $u(\omega)$ | energy density of the radiation per unit angular frequency | $\text{J s m}^{-3}$ |
| $W_{g\to e}$ | absorption rate per atom | $\text{s}^{-1}$ |
| $B$ | Einstein $B$ coefficient | $\text{m}^3\,\text{J}^{-1}\,\text{s}^{-2}$ |
| $\hat{\boldsymbol\epsilon}$ | unit polarisation vector of the field | dimensionless |

It is the golden rule with the continuum in the drive instead of in the final states. By (2.6) the rate of stimulated emission from $\lvert e\rangle$ to $\lvert g\rangle$ is the same. If the levels are degenerate with multiplicities $g_g$ and $g_e$, summing over final and averaging over initial sublevels gives $g_gB_{g\to e} = g_eB_{e\to g}$.

### 8.3 Spontaneous emission and the Einstein relations

With absorption and stimulated emission alone, radiation could never bring atoms to thermal equilibrium: the two rates per atom are equal, which would drive the populations towards equality, not towards a Boltzmann ratio. Einstein (1917) concluded that an excited atom must also emit at a rate $A$ that is independent of the radiation present. In equilibrium at temperature $T$, for non-degenerate levels, $N_gBu = N_e(A+Bu)$ with $N_e/N_g = e^{-\hbar\omega_0/k_BT}$, so $u = (A/B)/(e^{\hbar\omega_0/k_BT}-1)$. This is Planck's law, $u(\omega) = (\hbar\omega^3/\pi^2c^3)/(e^{\hbar\omega/k_BT}-1)$, if and only if

$$
\frac{A}{B} = \frac{\hbar\omega_0^3}{\pi^2c^3},
\qquad\text{hence}\qquad
A = \frac{\omega_0^3\,\lvert\mathbf d_{eg}\rvert^2}{3\pi\varepsilon_0\hbar c^3} .
\tag{8.3}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $A$ | Einstein $A$ coefficient: spontaneous emission rate from $\lvert e\rangle$ to $\lvert g\rangle$ | $\text{s}^{-1}$ |
| $N_g$, $N_e$ | numbers of atoms in the two levels | dimensionless |
| $k_B$, $T$ | Boltzmann constant; temperature of the radiation | J/K; K |

Thermodynamics has produced a rate that a classical field cannot: an atom in an energy eigenstate has no oscillating dipole, and a field that is zero does nothing to it. The direct calculation needs the quantised field of [Module 19](../19-free-quantum-fields/README.md), in which the excited atom with no photons present is coupled to the continuum of states with the atom de-excited and one photon in a mode $(\mathbf k,\hat{\boldsymbol\epsilon})$. The matrix element is $\lvert V\rvert^2 = (\hbar\omega/2\varepsilon_0L^3)\lvert\mathbf d_{eg}\cdot\hat{\boldsymbol\epsilon}\rvert^2$, where $\sqrt{\hbar\omega/2\varepsilon_0L^3}$ is the electric field of one photon in the volume $L^3$. Inserting it in the golden rule (3.2) with the photon density of states (3.3), summing two polarisations and integrating over directions,

$$
w = \frac{2\pi}{\hbar}\cdot\frac{\hbar\omega_0}{2\varepsilon_0L^3}\cdot\frac{2}{3}\lvert\mathbf d_{eg}\rvert^2\cdot\frac{4\pi L^3\omega_0^2}{(2\pi c)^3\hbar} = \frac{\omega_0^3\,\lvert\mathbf d_{eg}\rvert^2}{3\pi\varepsilon_0\hbar c^3} = A .
$$

(No new symbols.) Spontaneous emission is golden-rule decay into the photon continuum; Section 3.3 then gives exponential decay, a Lorentzian line and a level shift without further work. The total decay rate of a level is the sum of $A$ over all lower levels, and its lifetime is the inverse.

Two scalings organise the subject. First, with $d\sim ea_0$ and $\hbar\omega_0\sim\alpha^2m_ec^2$, (8.3) gives $A/\omega_0\sim\alpha^3$: an atom oscillates some $10^7$ times before it radiates, which is why spectral lines are sharp. Second, the ratio of stimulated to spontaneous emission in thermal light is $Bu/A = 1/(e^{\hbar\omega_0/k_BT}-1)$, the mean number of photons per mode. At 300 K this is $4\times10^{-36}$ for the sodium D line and 680 for the caesium clock transition at 9.19 GHz. Optical transitions in a thermal environment are dominated by spontaneous emission, microwave transitions by stimulated processes (their spontaneous rates, $\propto\omega_0^3$, are about $10^{-12}\ \text{s}^{-1}$ for caesium).

### 8.4 Selection rules

The operator $\hat{\mathbf d}$ is a vector, odd under inversion. Both facts restrict its matrix elements between atomic states (the Wigner–Eckart theorem of Module 05, Section 8, with rank 1; [Module 10](../10-symmetries/README.md) treats the general case). For one electron in a central potential, with spherical components $d_q$,

$$
\langle n'\ell'm'\vert\hat d_q\vert n\ell m\rangle\ne0
\quad\text{only if}\quad
\ell' = \ell\pm1,
\qquad
m' = m+q,
\qquad
q\in\{0,\pm1\} .
\tag{8.4}
$$

**Symbols**

- $\hat d_q$: spherical components of the dipole, $\hat d_0 = \hat d_z$, $\hat d_{\pm1} = \mp(\hat d_x\pm i\hat d_y)/\sqrt2$ (C m).
- $q$: angular momentum along $z$ transferred to the atom, in units of $\hbar$. $q=0$ is driven by light linearly polarised along $z$ ($\pi$ light) and $q=\pm1$ by the two circular polarisations about $z$ ($\sigma^\pm$ light).

The triangle rule alone would allow $\ell' = \ell$, but parity $(-1)^\ell$ must change. For many-electron atoms: $\Delta J = 0,\pm1$ with $J=0\to0$ forbidden, parity changes, and, while spin–orbit coupling is weak, $\Delta S = 0$. The photon carries one unit of angular momentum and odd parity.

"Forbidden" means forbidden for (8.1). Such transitions proceed through higher multipoles or two photons, at rates lower by many orders of magnitude, and this is their value. The hydrogen $2p$ state lives 1.6 ns; the $2s$ state, which cannot reach $1s$ by one dipole photon, lives 0.12 s and decays by emitting two. The 21 cm hyperfine transition is magnetic-dipole at low frequency and has a radiative lifetime of $1.1\times10^7$ years. The ${}^1S_0\to{}^3P_0$ transition of strontium violates both the $J=0\to0$ rule and $\Delta S = 0$, is weakly allowed in ${}^{87}\mathrm{Sr}$ only through hyperfine mixing, and has a natural width of order a millihertz at 429 THz. Narrow lines make good clocks.

### 8.5 Linewidths and cross-sections

By (3.8) a level of lifetime $\tau$ emits a Lorentzian line of full width $\Delta\nu = 1/2\pi\tau$ in hertz: the **natural width**. In practice other mechanisms usually dominate. Thermal motion Doppler-shifts each atom, giving a Gaussian of full width $\nu_0\sqrt{8\ln2\,k_BT/Mc^2}$ for atoms of mass $M$: for the sodium D2 line at 300 K this is 1.3 GHz, against a natural width of 9.8 MHz. Collisions interrupt the phase of the dipole ($\gamma_\phi$ in (5.4)), a finite interaction time broadens by its Fourier transform (Section 5.1), and strong light power-broadens (5.5). Precision spectroscopy consists largely of removing these one at a time.

The line shape also fixes how strongly a gas absorbs. For light of intensity $I$ at $\omega$ the absorption rate is $B\,g(\omega)\,I/c$, each event removing $\hbar\omega$, so

$$
\sigma(\omega) = \frac{g_e}{g_g}\,\frac{\pi^2c^2}{\omega_0^2}\,A\,g(\omega),
\qquad
\frac{dI}{dz} = -\sigma(\omega)\left(n_g-\frac{g_g}{g_e}\,n_e\right)I .
\tag{8.5}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\sigma(\omega)$ | absorption cross-section per atom, averaged over orientations | $\text{m}^2$ |
| $g(\omega)$ | line-shape function, normalised to $\int g\,d\omega = 1$ | s |
| $g_g$, $g_e$ | degeneracies of the lower and upper levels | dimensionless |
| $n_g$, $n_e$ | number densities of atoms in the two levels | $\text{m}^{-3}$ |
| $z$ | distance along the beam | m |

At the centre of a purely radiatively broadened line, $g(\omega_0) = 2/\pi A$ and $\sigma_0 = (g_e/g_g)\lambda^2/2\pi$, consistent with Section 5.2. The second equation contains absorption and stimulated emission together. If the bracket is negative, a **population inversion**, the light is amplified. That is a laser.

## 9. Periodic driving: Floquet theory

### 9.1 Floquet's theorem

The rotating-wave approximation was justified by saying that terms oscillating at $2\omega$ average out. Floquet theory makes this exact and gives the corrections. Let $\hat H(t+T_d) = \hat H(t)$ with $T_d = 2\pi/\omega$. Then evolution over one period is the same operator for every period, $\hat U(t+T_d,t_0+T_d) = \hat U(t,t_0)$, and its eigenvectors generate a complete set of solutions of the Schrödinger equation of the form

$$
\lvert\psi_a(t)\rangle = e^{-i\varepsilon_at/\hbar}\,\lvert u_a(t)\rangle,
\qquad
\lvert u_a(t+T_d)\rangle = \lvert u_a(t)\rangle,
\qquad
\hat U(T_d,0)\,\lvert u_a(0)\rangle = e^{-i\varepsilon_aT_d/\hbar}\,\lvert u_a(0)\rangle .
\tag{9.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $T_d$ | period of the drive | s |
| $\lvert\psi_a(t)\rangle$ | Floquet state: a solution that repeats after each period up to a phase | dimensionless |
| $\lvert u_a(t)\rangle$ | periodic Floquet mode | dimensionless |
| $\varepsilon_a$ | quasienergy; defined only modulo $\hbar\omega$ | J |

This is Bloch's theorem (Module 03) with time for position. Quasienergy is to energy what crystal momentum is to momentum: conserved modulo a reciprocal-lattice unit, here $\hbar\omega$. Because $\hat U(T_d,0)$ is unitary the quasienergies are real: the norm of the state cannot grow as the amplitude of a parametrically pumped classical oscillator does. (The *energy* of a driven system with infinitely many levels can still grow without bound.) Numerically, one integrates over a single period and diagonalises (script 01).

Expanding the periodic parts in Fourier series, $\hat H(t) = \sum_m\hat H^{(m)}e^{im\omega t}$ and $\lvert u_a(t)\rangle = \sum_me^{im\omega t}\lvert u_a^{(m)}\rangle$, turns the time-dependent problem into a time-independent one in a larger space:

$$
\bigl(\hat H^{(0)}+m\hbar\omega\bigr)\lvert u_a^{(m)}\rangle+\sum_{m'\ne m}\hat H^{(m-m')}\lvert u_a^{(m')}\rangle = \varepsilon_a\lvert u_a^{(m)}\rangle .
\tag{9.2}
$$

**Symbols**

- $\hat H^{(m)}$: $m$-th Fourier component of the Hamiltonian (J); $\hat H^{(-m)} = \hat H^{(m)\dagger}$.
- $m$: Fourier index, running over all integers. It counts quanta $\hbar\omega$ exchanged with the drive.

The basis states $\lvert n,m\rangle$ (atomic state $n$, $m$ drive quanta) have unperturbed energies $E_n+m\hbar\omega$, and the oscillating part of $\hat H$ couples blocks of different $m$. For a quantised field mode in a highly excited coherent state $m$ is the photon number measured from its mean, and the eigenstates of (9.2) are called dressed states.

### 9.2 The rotating-wave approximation and the Bloch–Siegert shift

For the two-level atom of Section 5.1, $\hat H^{(0)} = \hbar\omega_0\lvert e\rangle\langle e\rvert$ and $\hat H^{(\pm1)} = \tfrac12\hbar\Omega(\lvert e\rangle\langle g\rvert+\lvert g\rangle\langle e\rvert)$. Near resonance the states $\lvert g,m+1\rangle$ and $\lvert e,m\rangle$ differ in energy by only $\hbar\delta$ and are coupled by $\tfrac12\hbar\Omega$. Keeping that $2\times2$ block and nothing else *is* the rotating-wave approximation: it is degenerate perturbation theory in the extended space, and the block is (5.1). Its eigenvalues are split by $\hbar\Omega' = \hbar\sqrt{\Omega^2+\delta^2}$. The splitting is seen directly as a doublet when a third level probes either dressed level (Autler and Townes 1955), and as sidebands at $\omega\pm\Omega'$ in the fluorescence of a strongly driven atom (Mollow 1969).

The neglected couplings join $\lvert e,m\rangle$ to $\lvert g,m-1\rangle$, lower by $\hbar(\omega_0+\omega)$, and $\lvert g,m+1\rangle$ to $\lvert e,m+2\rangle$, higher by the same amount. In second-order perturbation theory the first is pushed up and the second down by $(\hbar\Omega/2)^2/\hbar(\omega_0+\omega)$ each. The atom therefore behaves as if its transition frequency were raised, and the resonance moves to

$$
\omega_{\rm res} = \omega_0+\frac{\Omega^2}{4\omega_0}+O\!\left(\frac{\Omega^4}{\omega_0^3}\right) .
\tag{9.3}
$$

(No new symbols.) This is the **Bloch–Siegert shift** (1940). It is the a.c. Stark shift produced by the counter-rotating half of a linearly oscillating field. Its relative size is $(\Omega/2\omega_0)^2$: about $10^{-16}$ for an optical transition driven at $\Omega = 2\pi\times10$ MHz, utterly negligible for a clock transition driven at a few hertz, and appreciable for nuclear spins in the Earth's field (Module 05) or for strongly driven superconducting qubits. Script 01 finds the minimum of the exact quasienergy gap and recovers (9.3).

### 9.3 Fast driving and effective Hamiltonians

When $\hbar\omega$ exceeds every other energy the blocks of (9.2) are far apart and can be decoupled by perturbation theory, leaving an effective static Hamiltonian for the motion sampled once per period:

$$
\hat H_{\rm eff} = \hat H^{(0)}+\sum_{m\ge1}\frac{[\hat H^{(m)},\hat H^{(-m)}]}{m\hbar\omega}+O\!\left(\frac{1}{\omega^2}\right) .
\tag{9.4}
$$

**Symbols**

- $\hat H_{\rm eff}$: time-independent effective Hamiltonian (J). It generates the stroboscopic evolution, $\hat U(nT_d,0)\approx e^{-i\hat H_{\rm eff}nT_d/\hbar}$ up to a small periodic change of basis; its eigenvalues are the quasienergies.

The leading term is the time average. Applied in the rotating frame, where the counter-rotating term is $\tfrac12\hbar\Omega\,\lvert e\rangle\langle g\rvert e^{2i\omega t}$ plus its conjugate, which oscillates at $2\omega$ so that $m\hbar\omega\to2\hbar\omega$ in (9.4), the commutator gives $(\hbar\Omega^2/8\omega)(\lvert e\rangle\langle e\rvert-\lvert g\rangle\langle g\rvert)$: the transition frequency is raised by $\Omega^2/4\omega$, which is (9.3) again. A drive can also remove a coupling: if the energy difference between two wells joined by a tunnelling amplitude $J$ is modulated as $K\cos\omega t$, the time-averaged amplitude is $J$ times the Bessel function $\mathcal J_0(K/\hbar\omega)$, and tunnelling stops at $K/\hbar\omega = 2.405$ (Dunlap and Kenkre 1986; observed with atoms in a shaken optical lattice by Lignier et al. 2007). Choosing drives to produce a wanted $\hat H_{\rm eff}$ is called Floquet engineering. Its limit is heating: an interacting many-body system can absorb drive quanta indefinitely, so (9.4) describes it only for a finite, though often very long, time ([Module 25](../25-many-body/README.md)). The classical relative is Kapitza's pendulum, held upside down by rapid vertical shaking of its pivot.

## Worked examples

### Example 1. Ramsey fringes in a caesium fountain

*System.* The SI second is defined by fixing the frequency of the ${}^{133}\mathrm{Cs}$ ground-state hyperfine transition $\lvert F=3,m_F=0\rangle\to\lvert F=4,m_F=0\rangle$ at $\nu_0 = 9\,192\,631\,770$ Hz. In a fountain, about $10^6$ laser-cooled atoms are thrown upwards through a microwave cavity, rise, fall back through the same cavity, and are then counted state by state. The two passages are the two Ramsey pulses.

*Timing.* Take the apogee $h = 0.30$ m above the cavity and an interaction length of 2.0 cm. The speed at the cavity is $v = \sqrt{2gh} = 2.43$ m/s, the time between passages is $T = 2v/g = 0.495$ s, and each passage lasts $\tau = 8.2$ ms.

*Drive.* A $\pi/2$ pulse needs $\Omega = \pi/2\tau = 190\ \text{rad/s}$, or $\Omega/2\pi = 30$ Hz. The transition is magnetic-dipole. Both states are equal superpositions of electron spin up and down, with opposite relative sign, so the matrix element of the electron moment along the field is one Bohr magneton and $\Omega = \mu_BB_0/\hbar$. The microwave amplitude required is $B_0 = \hbar\Omega/\mu_B = 2.2$ nT, some $10^4$ times weaker than the Earth's field: a resonant perturbation need not be large.

*Fringes.* By (5.7) the central fringe has width $1/2T = 1.01$ Hz; (5.6) with the finite pulse length gives 0.990 Hz (script 01). The line quality factor is $Q = \nu_0/\Delta\nu = 9.3\times10^9$. The fringes sit under a Rabi envelope about $1/\tau\approx120$ Hz wide, so roughly a hundred are visible, and the central one is identified as the fringe that does not move when $T$ is changed.

*Precision.* Operating at the half-height of the central fringe, where $\lvert dP_e/d\nu\rvert = \pi T$, each atom is an independent trial with outcome variance $P_e(1-P_e) = \tfrac14$. With $N$ atoms the frequency is determined in one launch to

$$
\frac{\delta\nu}{\nu_0} = \frac{1}{2\pi\,\nu_0\,T\sqrt N} .
\tag{W1.1}
$$

**Symbols**

- $N$: number of atoms detected per launch (dimensionless).
- $\delta\nu$: statistical uncertainty of the frequency from one launch (Hz).

For $N = 10^6$ this is $3.5\times10^{-14}$, and a day of launches reaches $10^{-16}$, a millionth of the linewidth. Real fountains have short-term instabilities a few times worse than (W1.1) and systematic uncertainties of 1 to $3\times10^{-16}$ (NIST-F4, evaluated in 2025, about $2\times10^{-16}$). Since $T\propto\sqrt h$ a taller fountain gains slowly; the large gain comes from raising $\nu_0$ by five orders of magnitude (Applications).

### Example 2. Lifetime of the hydrogen $2p$ state

*Matrix element.* With the radial functions of Module 06, $R_{10} = 2a_0^{-3/2}e^{-r/a_0}$ and $R_{21} = (2\sqrt6)^{-1}a_0^{-3/2}(r/a_0)e^{-r/2a_0}$,

$$
\int_0^\infty R_{21}\,r\,R_{10}\,r^2dr = \frac{1}{\sqrt6\,a_0^4}\int_0^\infty r^4e^{-3r/2a_0}dr = \frac{128\sqrt6}{243}\,a_0 = 1.290\,a_0 .
$$

(No new symbols.) The angular factor is $\langle Y_0^0\vert\cos\theta\vert Y_1^0\rangle = 1/\sqrt3$, so $\langle1s\vert z\vert2p,m{=}0\rangle = 0.745\,a_0$. The other two components of $\mathbf r$ vanish for $m=0$ by (8.4), so $\lvert\mathbf d_{eg}\rvert = 0.745\,ea_0$, and by rotational symmetry the same total holds for $m=\pm1$.

*Rate.* The transition energy is $\tfrac34\times13.6\ \text{eV} = 10.2$ eV: $\omega_0 = 1.549\times10^{16}$ rad/s, $\lambda = 121.6$ nm (Lyman-$\alpha$). Then (8.3) gives

$$
A = \frac{\omega_0^3\,(0.745\,ea_0)^2}{3\pi\varepsilon_0\hbar c^3} = 6.26\times10^{8}\ \text{s}^{-1},
\qquad
\tau = 1.60\ \text{ns},
\qquad
\Delta\nu = \frac{A}{2\pi} = 99.6\ \text{MHz} .
$$

(No new symbols.) The measured lifetime is 1.60 ns. In closed form $A = (2/3)^8\alpha^5m_ec^2/\hbar$, so $A/\omega_0 = 0.104\,\alpha^3 = 4.0\times10^{-8}$: the atom completes $2.5\times10^7$ radians of oscillation per lifetime. The Doppler width of the same line in hydrogen at 300 K is 30 GHz, three hundred times the natural width.

*Classical check.* A classical electron oscillating at $\omega_0$ radiates its energy away at the rate $\gamma_{\rm cl} = e^2\omega_0^2/6\pi\varepsilon_0m_ec^3 = 1.50\times10^9\ \text{s}^{-1}$. The quantum rate is $A = f\gamma_{\rm cl}$ with $f = 0.416$, the oscillator strength of the $1s\to2p$ transition: the atom radiates like a classical antenna carrying a fraction $f$ of an electron, which is why the Lorentz oscillator model of dispersion works.

### Example 3. The neutron lifetime from the golden rule

*Setting.* A free neutron decays, $n\to p+e^-+\bar\nu_e$, through the weak interaction, which at these energies is a contact interaction: the matrix element between plane-wave states is a constant divided by the normalisation volumes. Summed over final spins and averaged over the neutron's, $\lvert V_{fi}\rvert^2 = G_F^2\lvert V_{ud}\rvert^2(1+3\lambda^2)/L^6$. The energy released is $E_0 = (m_n-m_p)c^2 = 1.2933$ MeV, shared between electron and antineutrino; the proton takes up momentum but negligible kinetic energy.

*Phase space.* The final states are labelled by two momenta, so the golden rule (3.2) with the plane-wave counting of (3.3) reads

$$
w = \frac{2\pi}{\hbar}\,\frac{G_F^2\lvert V_{ud}\rvert^2(1+3\lambda^2)}{L^6}\int\frac{L^3d^3p_e}{(2\pi\hbar)^3}\,\frac{L^3d^3p_\nu}{(2\pi\hbar)^3}\;\delta(E_0-E_e-E_\nu) .
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $G_F$ | Fermi constant, $G_F/(\hbar c)^3 = 1.1664\times10^{-5}\ \text{GeV}^{-2}$ | $\text{J m}^3$ |
| $V_{ud}$ | quark-mixing matrix element, 0.9737 | dimensionless |
| $\lambda$ | ratio of axial to vector coupling of the nucleon, $\lvert g_A/g_V\rvert = 1.2754$; the factor 3 is the spin sum of the Gamow–Teller operator | dimensionless |
| $\mathbf p_e$, $E_e$ | electron momentum and total energy, $E_e^2 = p_e^2c^2+m_e^2c^4$ | kg m/s, J |
| $\mathbf p_\nu$, $E_\nu = p_\nu c$ | antineutrino momentum and energy | kg m/s, J |

The volumes cancel. Integrating over both directions gives $(4\pi)^2$, the delta function does the $p_\nu$ integral with $p_\nu = (E_0-E_e)/c$, and measuring energies in units of $m_ec^2$,

$$
w = \frac{G_F^2\lvert V_{ud}\rvert^2\,m_e^5c^4}{2\pi^3\hbar^7}\,(1+3\lambda^2)\,f,
\qquad
f = \int_1^{\epsilon_0}F(\epsilon)\,\epsilon\sqrt{\epsilon^2-1}\,(\epsilon_0-\epsilon)^2\,d\epsilon .
\tag{W3.1}
$$

**Symbols**

- $\epsilon = E_e/m_ec^2$, $\epsilon_0 = E_0/m_ec^2 = 2.531$: electron energy and its maximum (dimensionless).
- $f$: phase-space integral; its integrand is the shape of the electron spectrum (dimensionless).
- $F(\epsilon)$: Fermi function, the enhancement of the electron wavefunction at the proton by their Coulomb attraction; $F=1$ if it is ignored.

*Numbers.* Without the Coulomb factor $f = 1.636$; with it, 1.69. Electromagnetic radiative corrections raise the rate by a further 3.9%. The result is $\tau_n = 1/w = 879$ s (script 04), against a measured $878.4\pm0.5$ s (the Particle Data Group average of experiments that store ultracold neutrons). Agreement to a fraction of a per cent is the most that should be claimed: the Fermi function used is the simplest one, and $\lambda$ and $V_{ud}$ are themselves extracted from related decays. Dropping the Coulomb and radiative corrections gives 944 s; setting $\lambda = 1$ gives 1290 s.

*What the calculation shows.* The rate is fixed by one coupling constant and by counting states. For $\epsilon_0\gg1$, $f\to\epsilon_0^5/30$ and $w\propto E_0^5$ (Sargent's rule): the same $G_F$ with the muon's 105.7 MeV in place of 1.3 MeV gives $\tau_\mu = 192\pi^3\hbar^7/G_F^2m_\mu^5c^4 = 2.19\ \mu$s. Eight orders of magnitude in lifetime are almost entirely phase space. One caution on the data: experiments that count decay protons from a neutron beam have given lifetimes about 10 s longer than the storage experiments (averages of $888.1\pm2.0$ s against $877.8\pm0.3$ s), a discrepancy of several standard deviations that was still unresolved in 2026. A beam experiment at J-PARC that detects the decay electrons instead of the protons reported in 2024 a value consistent with the storage experiments, with a larger uncertainty.

### Example 4. STIRAP: population transfer through a state that is never populated

*System.* Three levels in a $\Lambda$ configuration: two long-lived states $\lvert1\rangle$ and $\lvert3\rangle$ (hyperfine or rovibrational levels) and an excited state $\lvert2\rangle$ that decays quickly. A pump laser couples 1–2 with Rabi frequency $\Omega_P(t)$, a Stokes laser couples 3–2 with $\Omega_S(t)$, and there is no direct 1–3 coupling. In the rotating-wave approximation with both lasers detuned by the same amount $\Delta$,

$$
\hat{\tilde H} = \frac{\hbar}{2}\begin{pmatrix}0&\Omega_P&0\\ \Omega_P&2\Delta&\Omega_S\\ 0&\Omega_S&0\end{pmatrix},
\qquad
\lvert D\rangle = \cos\vartheta\,\lvert1\rangle-\sin\vartheta\,\lvert3\rangle,
\qquad
\tan\vartheta = \frac{\Omega_P}{\Omega_S} .
\tag{W4.1}
$$

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| $\Omega_P(t)$, $\Omega_S(t)$ | Rabi frequencies of the pump and Stokes pulses | rad/s |
| $\Delta$ | common detuning of both lasers from $\lvert2\rangle$ | rad/s |
| $\lvert D\rangle$ | dark state: eigenstate with eigenvalue zero and no component on $\lvert2\rangle$ | dimensionless |
| $\vartheta$ | mixing angle | rad |

The dark state exists because the two excitation paths into $\lvert2\rangle$ interfere destructively. It equals $\lvert1\rangle$ when only the Stokes field is on and $-\lvert3\rangle$ when only the pump is on.

*Protocol.* Apply the Stokes pulse *first*, although it connects two empty states, then the pump, with the two overlapping. $\vartheta$ rises from 0 to $\pi/2$, and by the adiabatic theorem the atom, initially in $\lvert1\rangle = \lvert D\rangle$, stays in $\lvert D\rangle$ and ends in $\lvert3\rangle$ without ever occupying $\lvert2\rangle$. For $\Delta=0$ the other two eigenvalues are $\pm\tfrac12\hbar\sqrt{\Omega_P^2+\Omega_S^2}$ and their coupling to $\lvert D\rangle$ is $\hbar\dot\vartheta/\sqrt2$, so (4.6) becomes $\lvert\dot\vartheta\rvert\ll\sqrt{\Omega_P^2+\Omega_S^2}$, or, for pulses of peak Rabi frequency $\Omega_0$ and duration $T_p$, $\Omega_0T_p\gg1$.

*Numbers.* Take Gaussian pulses $\Omega_0e^{-(t-t_0)^2/T_p^2}$ with $\Omega_0 = 2\pi\times20$ MHz and $T_p = 1\ \mu$s, so $\Omega_0T_p = 126$, the pump delayed by $1.2\,T_p$. Integrating the Schrödinger equation (script 02): 99.999% of the population reaches $\lvert3\rangle$ and the population of $\lvert2\rangle$ never exceeds $5\times10^{-4}$. Now let $\lvert2\rangle$ decay out of the system at $2\pi\times6$ MHz, the linewidth of the rubidium D2 line. The transfer is still 98.8%. In the "intuitive" order, pump first, less than $10^{-4}$ arrives: everything is lost through $\lvert2\rangle$. The residual loss in the correct order is $5\,\Gamma_2/\Omega_0^2T_p$, with $\Gamma_2$ the decay rate of $\lvert2\rangle$.

*Why it is used.* A pair of $\pi$ pulses would also transfer the population, but needs exact pulse areas and exact resonance and passes everything through the lossy state. STIRAP needs only pulses that are strong, smooth and correctly ordered (Gaubatz et al. 1990). It is the standard way of bringing weakly bound ultracold molecules to their rovibrational ground state (Ni et al. 2008, for KRb).

## Applications

**Atomic clocks.** A clock is an oscillator steered to the centre of a Ramsey or Rabi line. Caesium fountains (Example 1) realise the second at 1 to $3\times10^{-16}$. Optical clocks apply the same interrogation to a forbidden optical transition, where a 1 Hz line means $Q\approx4\times10^{14}$ instead of $10^{10}$: thousands of neutral atoms held in an optical lattice whose wavelength is chosen to shift both clock states equally (strontium at 429 THz, ytterbium at 518 THz), or a single trapped ion. Reported systematic uncertainties include $8.1\times10^{-19}$ for a strontium lattice clock at JILA (Aeppli et al. 2024) and $5.5\times10^{-19}$ for the NIST aluminium-ion clock (Marshall et al. 2025).

**What $10^{-18}$ means for geodesy.** Two clocks at rest on the rotating Earth, compared through optical fibre, differ in rate by the gravitational redshift $\Delta\nu/\nu = \Delta W/c^2$, where $\Delta W$ is their difference in gravity potential. Near the surface $\Delta W = g\,\Delta h$ and $g/c^2 = 1.09\times10^{-16}\ \text{m}^{-1}$, so $10^{-18}$ corresponds to 9.2 mm of height. A clock comparison measures the potential difference directly, which levelling and gravimetry reach only by integration. Milestones: two transportable strontium clocks 450 m apart in height on the Tokyo Skytree (Takamoto et al. 2020), and the redshift resolved across a single millimetre-scale atomic sample (Bothwell et al. 2022). Chronometric geodesy is developed in [Module 17](../17-quantum-metrology-sensing/README.md).

**Magnetic resonance.** Every NMR and MRI experiment is a sequence of the rotations (5.2): a $\pi/2$ pulse to create transverse magnetisation, free precession to encode frequency, $\pi$ pulses to refocus static inhomogeneity (Hahn echo, CPMG). With numbers: protons in a 1.5 T clinical magnet precess at $\gamma_pB/2\pi = 63.9$ MHz ($\gamma_p/2\pi = 42.58$ MHz/T), a resonant radio-frequency field with a rotating component of $10\ \mu$T gives $\Omega/2\pi = 426$ Hz, and a $\pi/2$ pulse therefore lasts 0.59 ms. The Bloch–Siegert shift (9.3) of a linearly polarised field of that strength is a fraction $(\Omega/2\omega_0)^2\approx10^{-11}$ of the Larmor frequency. Borehole NMR logging records CPMG echo trains, at Larmor frequencies of order 1 MHz, and inverts the distribution of $T_2$ for pore sizes; proton-precession and optically pumped magnetometers are free-precession frequency measurements (Module 05). Sweeping the frequency slowly through resonance instead of pulsing (adiabatic rapid passage) inverts the magnetisation with Landau–Zener robustness against field inhomogeneity.

**Lasers.** By (8.5) light is amplified when $n_e>(g_e/g_g)n_g$, which (5.5) shows cannot be reached by driving the same two levels: pumping goes through a third or fourth level. Stimulated emission adds photons to the mode that stimulated it, so in a resonator one mode takes the gain. Oscillation starts when round-trip gain equals loss, $2\sigma L\,\Delta n = -\ln(R_1R_2)$ for a medium of length $L$, inversion density $\Delta n$ and mirror reflectivities $R_{1,2}$. For Nd:YAG ($\sigma = 2.8\times10^{-19}\ \text{cm}^2$ at 1064 nm), $L = 5$ cm and a 5% output coupler the threshold inversion is $1.8\times10^{16}\ \text{cm}^{-3}$, about $10^{-4}$ of the neodymium ions.

**Atom interferometers.** Two counter-propagating laser beams drive a two-photon (Raman) transition between hyperfine states, the second-order process of Section 2.2, and transfer momentum $\hbar(\mathbf k_1-\mathbf k_2)$ with it. A $\pi/2$–$\pi$–$\pi/2$ sequence is then a Ramsey sequence with an echo pulse whose two paths are separated in space, and the fringe phase is $(\mathbf k_1-\mathbf k_2)\cdot\mathbf g\,T^2$: the absolute quantum gravimeter of Module 17.

**Landau–Zener physics.** Electron neutrinos produced in the Sun's core cross a density at which the matter potential makes the two diagonal elements of the flavour Hamiltonian equal, so that the gap between the eigenvalues in matter passes through its minimum. The crossing is adiabatic to an extreme degree, and the resulting flavour conversion (the Mikheyev–Smirnov–Wolfenstein effect) is what detectors observe for ${}^8\mathrm B$ neutrinos (Problem 7). The same formula gives the efficiency of binding pairs of ultracold atoms by sweeping a magnetic field through a Feshbach resonance.

**Geometric phase.** The Berry curvature of Bloch bands, with crystal momentum as the parameter, governs the quantised Hall conductance, and its classical-wave counterpart produces one-way edge modes in photonic and acoustic lattices ([Module 26](../26-topological-phases/README.md)).

## Computational lab

Run each script from the repository root, for example `.venv/bin/python modules/08-time-dependent-dynamics/code/01_rabi_ramsey_bloch_floquet.py`. Each asserts its results against the analytic formulas of the text.

**`01_rabi_ramsey_bloch_floquet.py`** checks the two Rabi linewidths of Section 5.1 ($0.799/\tau$ for a $\pi$ pulse, $0.886/\tau$ for a weak one); multiplies the propagators (5.2) to produce the Ramsey pattern of Example 1 and checks it against (5.6); integrates the optical Bloch equations (5.4) for the sodium D2 line and checks the transient and the steady state (5.5); and computes Floquet quasienergies from the one-period propagator of the *full* Hamiltonian, with no rotating-wave approximation.

![Ramsey fringes of a caesium fountain, the Rabi lineshape, saturation of the optical Bloch equations, and the Bloch–Siegert shift](figures/rabi_ramsey_bloch_floquet.png)

*(a)* The Ramsey pattern: about a hundred fringes under the Rabi envelope of one passage. Inset: the central fringe against the Rabi line of a single pulse lasting the whole flight. *(b)* The Rabi line of a $\pi$ pulse. *(c)* Steady-state excitation for three saturation parameters, dots from integrating (5.4). Inset: damped Rabi oscillation at $\Omega = 5\Gamma$. *(d)* The exact quasienergy gap has its minimum displaced from $\omega_0$ by $\Omega^2/4\omega_0$ (vertical line). Try: give the two Ramsey pulses a relative phase; average the pattern over a thermal spread of velocities (Problem 10); increase $\Omega/\omega_0$ until (9.3) fails.

**`02_landau_zener_stirap.py`** integrates (6.1) through the crossing and compares with (6.3) over nearly three decades of probability, checks the weak-coupling limit (6.2), verifies (6.4) for a double passage, and runs the STIRAP calculation of Example 4.

![Landau–Zener transition against the formula, and STIRAP populations and efficiency](figures/landau_zener_stirap.png)

*(a)* Population of the initial diabatic state during the sweep: the transition is confined to the neighbourhood of the crossing. *(b)* Final jump probability against $W^2/\hbar\alpha$. *(c)* STIRAP with the Stokes pulse first: the populations follow $\cos^2\vartheta$ and $\lvert2\rangle$ stays empty. *(d)* Transfer efficiency against pulse delay: a broad plateau when the Stokes pulse leads, collapse in the other order once $\lvert2\rangle$ decays. Without decay the pump-first order gives a transfer that oscillates rapidly with the delay, because it depends on pulse areas; the plotted curve samples that oscillation coarsely. Try: add a two-photon detuning; replace the linear sweep in (6.1) by $\tanh$ and compare with Dykhne's formula.

**`03_berry_phase_holonomy.py`** evaluates (7.3) for a spin-½ on circular and irregular loops against (7.5); integrates the Schrödinger equation for a neutron spin in a rotating field and extracts the geometric phase at several rotation rates, against the exact solution and (7.6); checks (7.7) on random triangles; and treats the Foucault pendulum twice, as parallel transport on the sphere and as Coriolis dynamics.

![Berry phase against half the solid angle, approach to the adiabatic limit, Pancharatnam phase, and Foucault pendulum](figures/berry_phase_holonomy.png)

*(a)* The discrete product (7.3), computed with a random phase on every eigenvector, lies on $-\Omega_C/2$. *(b)* The error of the adiabatic phase is first order in $\omega_r/\omega_L$, the probability of leaving the eigenstate second order. *(c)* Three-state phase against half the solid angle for 300 random triangles. *(d)* Rotation of the swing plane in one sidereal day from both calculations. Try: repeat (a) for spin 1 (Problem 9).

**`04_golden_rule_quasicontinuum.py`** diagonalises the model of Section 3.4 with 4001 ladder states and tests each statement of Section 3: exponential decay at the golden-rule rate with its $O(\Gamma/B)$ correction, (3.9), the quadratic onset (3.4), first-order populations (2.5), the final-state Lorentzian (3.8), the revival (3.11), the level shift (3.7) and the failure for a sparse ladder. It then evaluates the phase-space integral of Example 3.

![Golden-rule decay against exact diagonalisation, final-state distributions, failure for sparse spectra, and the neutron beta spectrum](figures/golden_rule_quasicontinuum.png)

*(a)* Survival probability over five decades; inset, the revival at the Heisenberg time against (3.11). *(b)* Final-state populations: broad at early times, as (3.1) says, narrowing to the Lorentzian of width $\Gamma$. *(c)* The same level coupled to ladders of different density at fixed $\Gamma$: with about one state per width or fewer the population returns after a time of order $t_H$ and there is no irreversible decay. *(d)* Electron spectrum of neutron decay. Try: place the level near a band edge (Problem 11); give the couplings random magnitudes.

## Common pitfalls

- **Reading the delta function in the golden rule as exact energy conservation of the unperturbed system.** Final states are populated over a width $\Gamma$, (3.8). Total energy, including the interaction, is conserved exactly.
- **Applying the golden rule without checking $d\ll\Gamma\ll B$.** A level coupled to a few states, or to a structured continuum such as a cavity mode or a band edge, oscillates or decays non-exponentially; and no decay is exactly exponential at very short or very long times.
- **Thinking the rotating-wave approximation drops small terms.** The counter-rotating term has the same magnitude as the one kept. It is dropped because it is far from resonance, and its leading effect is the shift (9.3).
- **Treating "slow compared with the gap" as sufficient for adiabaticity.** A weak perturbation resonant with the gap is slow by (4.6) and transfers population completely. Condition (4.6) also involves the gap squared, not the gap.
- **Expecting a perturbative expansion of the Landau–Zener probability in the sweep rate.** There is none: $e^{-2\pi W^2/\hbar\alpha}$ vanishes to all orders in $\alpha$.
- **Computing a Berry phase from numerically obtained eigenvectors by finite-differencing $\langle n\vert\nabla n\rangle$.** The solver's arbitrary phases destroy it. Use the closed product (7.3).
- **Confusing the rotation angle with the phase.** A spin-½ carried round a loop of solid angle $\Omega_C$ acquires phase $\Omega_C/2$; a polarisation vector rotates by $\Omega_C$.
- **Using $\Gamma$ for a rate and for an energy without saying which.** Section 3 uses energy ($\Gamma = \hbar/\tau$); Sections 5 and 8 use rates ($\Gamma = 1/\tau$). A linewidth in hertz is $\Gamma/2\pi$ with $\Gamma$ a rate.
- **Confusing Rabi frequency conventions.** Here a $\pi$ pulse has $\Omega\tau = \pi$. Some authors define $\Omega$ twice or half as large.
- **Explaining spontaneous emission as "stimulated emission by vacuum fluctuations" and stopping there.** With the field quantised (Module 19) the split between vacuum fluctuations and radiation reaction depends on operator ordering.

## Summary

| Equation | Meaning |
|---|---|
| $\hat U_I = \mathcal T\exp[-\tfrac{i}{\hbar}\int\hat V_I\,dt]$ (1.1) | Dyson series: repeated scattering off $\hat V$ with free propagation between |
| $P_{i\to f} = \lvert\tilde V_{fi}(\omega_{fi})\rvert^2/\hbar^2$ (2.2) | First order: the spectrum of the perturbation at the Bohr frequency |
| $w = \tfrac{2\pi}{\hbar}\lvert V_{fi}\rvert^2\rho(E_f)$ (3.2) | Fermi's golden rule; valid for $\hbar/B\ll t\ll2\pi\hbar/d$ with $d\ll\Gamma\ll B$ |
| $\Sigma(E+i\epsilon) = \Delta-\tfrac i2\Gamma$, $\Gamma = 2\pi\lvert V\rvert^2\rho$ (3.5) | Self-energy of a level in a continuum: shift and width |
| $P_{\rm surv} = e^{-\Gamma t/\hbar}$, $\tau = \hbar/\Gamma$ (3.6) | Exponential decay from the pole of the resolvent |
| $\lvert c_k\rvert^2 = \lvert V_k\rvert^2/[(E_k-E_0-\Delta)^2+\Gamma^2/4]$ (3.8) | Lorentzian natural line of width $\Gamma$ |
| $\hbar\lvert\langle m\vert\dot{\hat H}\vert n\rangle\rvert\ll(E_n-E_m)^2$ (4.6) | Adiabatic condition |
| $P_e = (\Omega^2/\Omega'^2)\sin^2(\Omega't/2)$ (5.2) | Rabi oscillation of a driven two-level atom |
| $\rho_{ee} = \tfrac12s_0/(1+s_0+4\delta^2/\Gamma^2)$ (5.5) | Saturation and power broadening |
| $P_e = \cos^2(\delta T/2)$, $\Delta\nu = 1/2T$ (5.7) | Ramsey fringes |
| $P_{\rm dia} = \exp(-2\pi W^2/\hbar\alpha)$ (6.3) | Landau–Zener probability of jumping the gap |
| $\gamma_n(C) = \oint i\langle n\vert\nabla_{\mathbf R}n\rangle\cdot d\mathbf R$ (7.1) | Berry phase |
| $\gamma_m = -m\,\Omega_C$ (7.5) | Spin in a turning field: phase from the solid angle |
| $\arg\langle A\vert B\rangle\langle B\vert C\rangle\langle C\vert A\rangle = \Omega_{ABC}/2$ (7.7) | Pancharatnam phase |
| $A = \omega_0^3\lvert\mathbf d_{eg}\rvert^2/3\pi\varepsilon_0\hbar c^3$, $A/B = \hbar\omega_0^3/\pi^2c^3$ (8.3) | Einstein coefficients; spontaneous emission rate |
| $\Delta\ell = \pm1$, $\Delta m = 0,\pm1$ (8.4) | Electric-dipole selection rules |
| $\omega_{\rm res} = \omega_0+\Omega^2/4\omega_0$ (9.3) | Bloch–Siegert shift: first correction to the rotating-wave approximation |

## Further reading

**Textbooks**

- J. J. Sakurai and J. Napolitano, *Modern Quantum Mechanics*, chapter 5, the sections on time-dependent potentials, the interaction picture, time-dependent perturbation theory, and the adiabatic approximation and Berry's phase.
- L. D. Landau and E. M. Lifshitz, *Quantum Mechanics: Non-Relativistic Theory*, chapter VI (perturbation theory, including transitions under time-dependent perturbations and into the continuous spectrum), §53 (transition probabilities in the quasi-classical case, by continuation to complex time) and §90 (pre-dissociation, where the Landau–Zener formula is derived).
- C. Cohen-Tannoudji, J. Dupont-Roc and G. Grynberg, *Atom–Photon Interactions* (Wiley, 1992). The resolvent treatment of a discrete state coupled to a continuum, the optical Bloch equations and the dressed atom.
- C. J. Foot, *Atomic Physics* (Oxford, 2005), chapter 7 (interaction of atoms with radiation: Einstein coefficients, Rabi and Ramsey, optical Bloch equations).
- M. V. Berry, "The quantum phase, five years after", in A. Shapere and F. Wilczek (eds), *Geometric Phases in Physics* (World Scientific, 1989). The reprint volume also contains most of the geometric-phase papers below.

**Papers**

- V. Weisskopf and E. Wigner, Z. Phys. **63**, 54 (1930). Exponential decay and the natural line width.
- M. Bixon and J. Jortner, "Intramolecular radiationless transitions", J. Chem. Phys. **48**, 715 (1968).
- N. F. Ramsey, "A molecular beam resonance method with separated oscillating fields", Phys. Rev. **78**, 695 (1950).
- F. Bloch and A. Siegert, "Magnetic resonance for nonrotating fields", Phys. Rev. **57**, 522 (1940).
- J. H. Shirley, "Solution of the Schrödinger equation with a Hamiltonian periodic in time", Phys. Rev. **138**, B979 (1965).
- C. Zener, "Non-adiabatic crossing of energy levels", Proc. R. Soc. Lond. A **137**, 696 (1932).
- S. N. Shevchenko, S. Ashhab and F. Nori, "Landau–Zener–Stückelberg interferometry", Phys. Rep. **492**, 1 (2010), arXiv:0911.1917.
- K.-P. Marzlin and B. C. Sanders, "Inconsistency in the application of the adiabatic theorem", Phys. Rev. Lett. **93**, 160408 (2004).
- M. V. Berry, "Quantal phase factors accompanying adiabatic changes", Proc. R. Soc. Lond. A **392**, 45 (1984).
- Y. Aharonov and J. Anandan, "Phase change during a cyclic quantum evolution", Phys. Rev. Lett. **58**, 1593 (1987).
- S. Pancharatnam, "Generalized theory of interference, and its applications", Proc. Indian Acad. Sci. A **44**, 247 (1956).
- A. Tomita and R. Y. Chiao, "Observation of Berry's topological phase by use of an optical fiber", Phys. Rev. Lett. **57**, 937 (1986).
- T. Bitter and D. Dubbers, "Manifestation of Berry's topological phase in neutron spin rotation", Phys. Rev. Lett. **59**, 251 (1987).
- N. V. Vitanov, A. A. Rangelov, B. W. Shore and K. Bergmann, "Stimulated Raman adiabatic passage in physics, chemistry, and beyond", Rev. Mod. Phys. **89**, 015006 (2017).
- A. Aeppli, K. Kim, W. Warfield, M. S. Safronova and J. Ye, "Clock with $8\times10^{-19}$ systematic uncertainty", Phys. Rev. Lett. **133**, 023401 (2024), arXiv:2403.10664.
- M. C. Marshall et al., "High-stability single-ion clock with $5.5\times10^{-19}$ systematic uncertainty", Phys. Rev. Lett. **135**, 033201 (2025), arXiv:2504.13071.
- T. Bothwell et al., "Resolving the gravitational redshift across a millimetre-scale atomic sample", Nature **602**, 420 (2022), arXiv:2109.12238.
- M. Takamoto et al., "Test of general relativity by a pair of transportable optical lattice clocks", Nat. Photonics **14**, 411 (2020).
