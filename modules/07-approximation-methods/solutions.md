# Module 07: Solutions

Worked solutions to [problems.md](problems.md). Equation numbers refer to the [module notes](README.md). All numerical values were computed with the constants in `scipy.constants`.

---

## Problem 1 ★ Anharmonic oscillator to second order

**(a)** Write $\hat x^2 = \tfrac12(\hat a^2 + \hat a^{\dagger2} + 2\hat N + 1)$ with $\hat N = \hat a^\dagger\hat a$. Then

$$
\hat x^2\lvert n\rangle = \tfrac12\Big[\sqrt{n(n-1)}\,\lvert n-2\rangle + (2n+1)\,\lvert n\rangle + \sqrt{(n+1)(n+2)}\,\lvert n+2\rangle\Big].
$$

Since $\hat x^2$ is Hermitian, $\langle n\vert\hat x^4\vert n\rangle$ is the squared norm of this vector:

$$
\langle n\vert\hat x^4\vert n\rangle = \tfrac14\big[n(n-1) + (2n+1)^2 + (n+1)(n+2)\big] = \tfrac34\,(2n^2+2n+1).
$$

By (1.2), $E_n^{(1)} = \tfrac34g\,(2n^2+2n+1)$ in units of $\hbar\omega$. For $n=0$ this is $\tfrac34g$.

**(b)** Apply $\hat x^2$ twice to the ground state. First $\hat x^2\lvert0\rangle = \tfrac12(\lvert0\rangle + \sqrt2\lvert2\rangle)$. Then, using $\hat x^2\lvert2\rangle = \tfrac12(\sqrt2\lvert0\rangle + 5\lvert2\rangle + \sqrt{12}\lvert4\rangle)$,

$$
\hat x^4\lvert0\rangle = \tfrac34\lvert0\rangle + \tfrac{3\sqrt2}{2}\lvert2\rangle + \tfrac{\sqrt6}{2}\lvert4\rangle .
$$

The perturbation connects the ground state only to $n=2$ and $n=4$, with unperturbed energy denominators $E_0^{(0)}-E_2^{(0)} = -2$ and $E_0^{(0)}-E_4^{(0)} = -4$. Equation (1.4) gives

$$
E_0^{(2)} = g^2\Big[\frac{(3\sqrt2/2)^2}{-2} + \frac{(\sqrt6/2)^2}{-4}\Big] = -g^2\Big[\frac94 + \frac38\Big] = -\frac{21}{8}\,g^2 .
$$

Both coefficients agree with (7.2). Check: the squared components sum to $\tfrac9{16}+\tfrac92+\tfrac32 = \tfrac{105}{16} = \langle0\vert\hat x^8\vert0\rangle = 7!!/2^4$, as they must.

**(c)** The first-order correction to the spacing between adjacent levels is $E_{n+1}^{(1)} - E_n^{(1)} = 3g(n+1)$, to be compared with the unperturbed spacing 1. Perturbation theory in $g$ is a small correction only for $n\ll1/(3g)$. However small $g$ is, sufficiently high levels are non-perturbative: at large amplitude the quartic term dominates the potential. This is the same number $1/(3g)$ that sets the optimal truncation order (7.5).

---

## Problem 2 ★★ Finite size of the proton in hydrogen and muonic hydrogen

**(a)** Let $\delta V(r) = V_{\rm finite}(r) - V_{\rm point}(r)$. It is non-zero only for $r\lesssim r_p$. First-order perturbation theory (1.2) gives $\Delta E = \int\lvert\psi\rvert^2\,\delta V\,d^3r$. The wavefunction varies on the scale $a\gg r_p$, so replace $\lvert\psi(\mathbf r)\rvert^2$ by $\lvert\psi(0)\rvert^2$. This is the approximation; the relative error is of order $r_p/a$, and it is why only $s$ states are affected at this order.

It remains to evaluate $\int\delta V\,d^3r$. Using $\nabla^2r^2 = 6$ and Green's identity (the surface terms vanish because $\delta V$ vanishes outside the charge distribution),

$$
\int\delta V\,d^3r = \frac16\int\delta V\,\nabla^2r^2\,d^3r = \frac16\int r^2\,\nabla^2\delta V\,d^3r .
$$

The lepton has charge $-e$, so $V = -e\Phi$ with $\nabla^2\Phi = -\rho_{\rm ch}/\varepsilon_0$. For the extended proton $\rho_{\rm ch} = e\,\rho_p(\mathbf r)$ with $\int\rho_p\,d^3r = 1$; for the point proton $\rho_{\rm ch} = e\,\delta^3(\mathbf r)$. So $\nabla^2\delta V = (e^2/\varepsilon_0)[\rho_p(\mathbf r) - \delta^3(\mathbf r)]$ and

$$
\int r^2\,\nabla^2\delta V\,d^3r = \frac{e^2}{\varepsilon_0}\,\langle r^2\rangle_{\rm charge} = \frac{e^2r_p^2}{\varepsilon_0}
\quad\Longrightarrow\quad
\Delta E = \frac{e^2}{6\varepsilon_0}\lvert\psi(0)\rvert^2r_p^2 = \frac{2\pi}{3}\,\frac{e^2}{4\pi\varepsilon_0}\,\lvert\psi(0)\rvert^2\,r_p^2 .
$$

Only the second moment of the charge distribution enters. The shift is positive: spreading the charge weakens the attraction at short range.

**(b)** With $\lvert\psi_{nS}(0)\rvert^2 = 1/(\pi n^3a^3)$,

$$
\Delta E_{nS} = \frac{2}{3n^3}\,\frac{e^2}{4\pi\varepsilon_0a}\Big(\frac{r_p}{a}\Big)^2 .
$$

For electronic hydrogen $a\simeq a_0$ and $e^2/4\pi\varepsilon_0a_0 = E_h$:

$$
\Delta E_{1S} = \tfrac23(27.2114\ \text{eV})\Big(\frac{0.841\ \text{fm}}{52\,917.7\ \text{fm}}\Big)^2 = \tfrac23(27.2114)(2.526\times10^{-10})\ \text{eV} = 4.58\times10^{-9}\ \text{eV},
$$

which is $h\times1.11$ MHz. This is about 4 parts in $10^{10}$ of the $1S$–$2S$ interval; hydrogen spectroscopy has to reach that level to see the proton's size.

**(c)** Reduced mass: $\mu = m_\mu m_p/(m_\mu+m_p) = (206.768\times1836.15/2042.92)\,m_e = 185.84\,m_e$. The Bohr radius shrinks to $a_\mu = a_0/185.84 = 284.75$ fm and the energy unit grows to $185.84\,E_h = 5057$ eV. For $n=2$:

$$
\Delta E_{2S} = \frac{2}{24}\,(5057\ \text{eV})\Big(\frac{0.841}{284.75}\Big)^2 = \frac{5057}{12}\,(8.723\times10^{-6})\ \text{eV} = 3.68\ \text{meV},
$$

so $k = 3.68/0.841^2 = 5.20\ \text{meV fm}^{-2}$. (The full theory, including recoil and higher-order terms, has 5.2275 in place of 5.20; the leading term is good to 0.6%.) Since $\Delta E\propto a^{-3}\propto\mu^3$, the sensitivity relative to electronic hydrogen in the same state is $185.84^3 = 6.4\times10^6$.

**(d)** $k\,(0.877^2 - 0.841^2) = 5.20\times0.0618 = 0.32$ meV. The $2S$–$2P$ interval of muonic hydrogen is about 206 meV, and Pohl et al. (Nature 466, 213, 2010) measured it by laser spectroscopy to a few $\mu$eV. A 0.32 meV discrepancy is therefore about a hundred times the experimental error. The muonic measurement gave 0.841 fm, 4% below the then-accepted value: the "proton radius puzzle". Most later electronic-hydrogen measurements agree with the smaller radius, and the CODATA recommended value has followed it: 0.8414(19) fm in the 2018 adjustment and 0.84075(64) fm in the 2022 adjustment. As of 2026 the spectroscopic discrepancy is generally regarded as resolved in favour of the muonic value, though not every older electronic measurement has been explained. The whole episode rests on equation (1.2).

---

## Problem 3 ★★ Linear Stark effect of hydrogen $n=2$

**(a)** $[\hat L_z,\hat z] = 0$, so $\hat V$ connects only states of equal $m$. $\hat z$ is odd under parity and the states have parity $(-1)^\ell$, so $\hat V$ connects only $\ell=0$ with $\ell=1$; in particular all diagonal elements vanish. The only non-zero elements are $\langle200\vert\hat V\vert210\rangle$ and its conjugate.

**(b)** With $z = r\cos\theta$,

$$
\langle200\vert\hat z\vert210\rangle = \int_0^\infty R_{20}R_{21}\,r^3\,dr\;\int Y_0^{0*}\cos\theta\,Y_1^0\,d\Omega .
$$

The angular integral is $\tfrac{\sqrt3}{4\pi}\int\cos^2\theta\,d\Omega = \tfrac1{\sqrt3}$. In the radial integral substitute $\rho = r/a_0$:

$$
\int_0^\infty R_{20}R_{21}r^3dr = \frac{a_0}{2\sqrt{12}}\int_0^\infty\rho^4\Big(1-\frac\rho2\Big)e^{-\rho}d\rho = \frac{a_0}{4\sqrt3}\,(4! - \tfrac12\,5!) = -\frac{36}{4\sqrt3}a_0 = -3\sqrt3\,a_0 .
$$

Hence $\langle200\vert\hat z\vert210\rangle = -3a_0$. In the basis $(\lvert200\rangle,\lvert210\rangle)$ the secular matrix (2.2) is

$$
W = \begin{pmatrix}0 & -3e\mathcal Ea_0\\ -3e\mathcal Ea_0 & 0\end{pmatrix},
$$

with eigenvalues and eigenvectors

$$
E^{(1)} = -3e\mathcal Ea_0:\ \tfrac{1}{\sqrt2}(\lvert200\rangle+\lvert210\rangle), \qquad
E^{(1)} = +3e\mathcal Ea_0:\ \tfrac{1}{\sqrt2}(\lvert200\rangle-\lvert210\rangle).
$$

The states $\lvert21,\pm1\rangle$ are unshifted. Check: the lower state has $\langle\hat z\rangle = -3a_0$, so the electron sits at negative $z$ where its potential energy $e\mathcal Ez$ is lower; its dipole moment $-e\langle\hat z\rangle = +3ea_0$ points along the field and its energy is $-\mathbf d\cdot\boldsymbol{\mathcal E}$.

**(c)** $3e\mathcal Ea_0 = 3\times(5\times10^5\ \text{V/m})\times(5.29177\times10^{-11}\ \text{m})\ e = 7.94\times10^{-5}$ eV. The outer components are separated by twice this, $1.59\times10^{-4}$ eV, or 38.4 GHz. The dipole moment is $3ea_0 = 2.54\times10^{-29}$ C m $= 7.63$ D, four times that of a water molecule.

**(d)** The degenerate treatment is valid when the perturbation is large compared with the splittings inside the nominally degenerate set, and the non-degenerate one (1.4) when it is small.

(i) $3e\mathcal Ea_0\ll h\times1.058$ GHz $= 4.37\ \mu$eV, that is $\mathcal E\ll2.8\times10^4$ V/m (280 V/cm). No two states of opposite parity are degenerate on the scale of the perturbation. Every state has definite parity to zeroth order, the first-order shift vanishes, and the shift is quadratic in $\mathcal E$, with a large polarisability because the denominators in (1.4) are the small Lamb and fine-structure intervals.

(ii) $3e\mathcal Ea_0\gg h\times10.97$ GHz $= 45.4\ \mu$eV, that is $\mathcal E\gg2.9\times10^5$ V/m. All $n=2$ states are degenerate on the scale of the perturbation and the result of (b) holds, with fine structure as a small correction.

In between, $2S_{1/2}$ and $2P_{1/2}$ are effectively degenerate while $2P_{3/2}$ is not: the $j=\tfrac12$ pair shows a linear effect (with a coefficient reduced by the angular-momentum coupling) and $2P_{3/2}$ a quadratic one. The transition between regimes is described by the two-level formula (2.4), which interpolates between quadratic and linear behaviour.

---

## Problem 4 ★★ Rotational splitting of ${}_0T_2$ and ${}_0S_2$

**(a)** $\hat{\mathbf L}$ contains only angular derivatives and commutes with $\hat L^2$. Each Cartesian component of $\hat{\mathbf L}Y_\ell^m$ is therefore a combination of $Y_\ell^{m'}$ with the same $\ell$: the spatial dependence of every component has orbital quantum number $L=\ell$. The three Cartesian components of a vector field form the spin-1 index, $S=1$. The total angular momentum $\hat{\mathbf J} = \hat{\mathbf L}+\hat{\mathbf S}$ generates rotations of the field as a whole (argument and components together). Because $\hat{\mathbf L}$ is a vector operator, the vector field $\hat{\mathbf L}Y_\ell^m$ rotates in exactly the way the scalar $Y_\ell^m$ does, so it has $J=\ell$ and $J_z=m$. Then

$$
\hat{\mathbf J}\cdot\hat{\mathbf S} = \tfrac12\big(\hat J^2 + \hat S^2 - \hat L^2\big) = \tfrac12\big[\ell(\ell+1) + 2 - \ell(\ell+1)\big] = 1 ,
$$

and the projection theorem gives $\langle\hat S_z\rangle = m/[\ell(\ell+1)]$, so $\beta = 1/[\ell(\ell+1)]$. The radial function $W(r)$ and the density drop out because the result is the same at every radius.

**(b)** $\Omega/2\pi = 1/86\,164\ \text{s} = 11.606\ \mu$Hz. For ${}_0T_2$, $\beta = \tfrac16$ and the spacing is $11.606/6 = 1.93\ \mu$Hz. The fractional splitting is $1.93\times10^{-6}/0.3793\times10^{-3} = 0.51\%$. Two lines separated by $\delta f$ need a record of length at least $1/\delta f = 5.17\times10^5$ s $= 144$ hours, six days.

**(c)** Spacing: $0.40\times11.606 = 4.64\ \mu$Hz. From (2.6), $f_m = f_0 - m\times4.64\ \mu$Hz:

| $m$ | $-2$ | $-1$ | $0$ | $+1$ | $+2$ |
|---|---|---|---|---|---|
| $f_m$ (mHz) | 0.31858 | 0.31394 | 0.30930 | 0.30466 | 0.30002 |

Here $m>0$ denotes eastward-travelling patterns in the convention $e^{i(m\phi-\omega t)}$; they have the lower frequencies. The linewidth is $f_0/Q = 0.3093\ \text{mHz}/500 = 0.62\ \mu$Hz, 7.5 times smaller than the spacing, so the quintet is resolved provided the record is longer than about $1/(4.64\ \mu\text{Hz}) = 60$ hours and the signal stays above noise for that long. (The amplitude e-folding time is $Q/\pi f_0\approx6$ days.) These first-order frequencies omit the ellipticity and second-order Coriolis terms, which shift the singlets by a further fraction of a $\mu$Hz and make the spacing slightly unequal.

**(d)** In both cases the perturbation is the $z$ component of a vector operator that generates rotations about $z$ within the multiplet: $-\gamma B\hat J_z$ for the atom, $-\Omega\hat S_z$ for the Earth. The multiplet is an irreducible representation of the rotation group, and by the Wigner–Eckart theorem the matrix elements of any vector operator within it are proportional to those of $\hat{\mathbf J}$. So the perturbation is diagonal in $m$ with shifts proportional to $m$; all the physics is in one reduced matrix element ($g$-factor or $\beta$). The equivalent field is $B = 4.64\times10^{-6}\ \text{Hz}/(13.996\times10^9\ \text{Hz/T}) = 3.3\times10^{-16}$ T.

---

## Problem 5 ★★ Hellmann–Feynman: hydrogen expectation values and a loaded string

**(a)** $\partial\hat H/\partial\kappa = -1/r$ and $\partial E_n/\partial\kappa = -m\kappa/(\hbar^2n^2)$. By (3.1),

$$
\Big\langle\frac1r\Big\rangle = \frac{m\kappa}{\hbar^2n^2} = \frac{Z}{n^2a_0},
$$

independent of $\ell$.

**(b)** The radial equation for $u(r)$ is a one-dimensional eigenvalue problem in which $\ell$ appears only as a parameter in the centrifugal term, and nothing in its solution requires $\ell$ to be an integer: for real $\ell>-\tfrac12$ the normalisable solutions have energies $-m\kappa^2/[2\hbar^2(n_r+\ell+1)^2]$ with $n_r = 0,1,2,\dots$ The Hellmann–Feynman theorem applies to this one-parameter family at fixed $n_r$. Then

$$
\frac{\partial\hat H_\ell}{\partial\ell} = \frac{\hbar^2(2\ell+1)}{2mr^2}, \qquad \frac{\partial E}{\partial\ell} = \frac{m\kappa^2}{\hbar^2n^3},
$$

and therefore

$$
\Big\langle\frac{1}{r^2}\Big\rangle = \frac{2m^2\kappa^2}{\hbar^4(2\ell+1)n^3} = \frac{Z^2}{(\ell+\tfrac12)\,n^3a_0^2} .
$$

Check for $1s$, $Z=1$: $\langle r^{-2}\rangle = 2/a_0^2$, which agrees with direct integration of $4a_0^{-3}\int e^{-2r/a_0}dr$.

**(c)** $\langle\hat V\rangle = -\kappa\langle1/r\rangle = -m\kappa^2/(\hbar^2n^2) = 2E_n$. Then $\langle\hat T\rangle = E_n - \langle\hat V\rangle = -E_n$, that is $2\langle\hat T\rangle = -\langle\hat V\rangle$.

**(d)** The string obeys $-\tau u'' = \omega^2\rho(x)u$, a generalised eigenproblem with operator $\mathcal H = -\tau\,d^2/dx^2$ and weight $\rho$. Only $\rho$ is perturbed: $\rho = \rho_0 + \lambda\,\delta(x-x_0)$ with $\lambda$ running from 0 to $M$. The relation of Section 3 gives

$$
\frac{d(\omega_n^2)}{d\lambda} = -\omega_n^2\,\frac{\int\delta(x-x_0)\,u_n^2\,dx}{\int\rho_0u_n^2\,dx} = -\omega_n^2\,\frac{\sin^2(n\pi x_0/L)}{\rho_0L/2} .
$$

With $\delta(\omega^2) = 2\omega\,\delta\omega$,

$$
\frac{\delta\omega_n}{\omega_n} = -\frac{M}{\rho_0L}\,\sin^2\!\Big(\frac{n\pi x_0}{L}\Big) .
$$

For a general density perturbation $\delta\omega_n/\omega_n = \int K_n(x)\,\delta\rho(x)\,dx$ with kernel $K_n(x) = -\sin^2(n\pi x/L)/(\rho_0L)$, which is minus the mode's kinetic energy per unit added mass, $\tfrac12\omega_n^2u_n^2$, divided by twice its total kinetic energy $\tfrac12\omega_n^2\int\rho_0u_n^2dx$. A bead at a node does not move, has no kinetic energy, and so cannot change the frequency at first order. Limiting case: a uniform increase $\delta\rho$ gives $\delta\omega/\omega = -\delta\rho/2\rho_0$, as it must from $\omega\propto\rho^{-1/2}$.

---

## Problem 6 ★ Gaussian trial function for hydrogen

**(a)** For the normalised Gaussian, $\langle\hat T\rangle = \tfrac12\int\lvert\nabla\psi\rvert^2d^3r = 2\alpha^2\langle r^2\rangle = 2\alpha^2\cdot\tfrac{3}{4\alpha} = \tfrac32\alpha$, and

$$
\Big\langle\frac1r\Big\rangle = \Big(\frac{2\alpha}{\pi}\Big)^{3/2}4\pi\int_0^\infty r\,e^{-2\alpha r^2}dr = \Big(\frac{2\alpha}{\pi}\Big)^{3/2}\frac{\pi}{\alpha} = 2\sqrt{\frac{2\alpha}{\pi}} .
$$

So $E(\alpha) = \tfrac32\alpha - 2\sqrt{2\alpha/\pi}$. Setting $dE/d\alpha = \tfrac32 - \sqrt{2/(\pi\alpha)} = 0$ gives

$$
\alpha^* = \frac{8}{9\pi} = 0.2829\,a_0^{-2}, \qquad E_{\min} = \frac{4}{3\pi} - \frac{8}{3\pi} = -\frac{4}{3\pi}\,E_h = -0.4244\,E_h = -11.55\ \text{eV}.
$$

This is 84.9% of the exact $-13.606$ eV, and above it, as (4.1) requires. The virial theorem holds at the optimum ($\langle\hat T\rangle = 4/3\pi = -E$) because $\alpha$ is a scale parameter.

**(b)** At $\alpha^*$:

| Quantity | Gaussian | Exact | Ratio |
|---|---|---|---|
| $E$ ($E_h$) | $-0.4244$ | $-0.5$ | 0.849 |
| $\lvert\psi(0)\rvert^2 = (2\alpha/\pi)^{3/2}$ ($a_0^{-3}$) | 0.0764 | 0.3183 | 0.240 |
| $\langle1/r\rangle = 8/3\pi$ ($a_0^{-1}$) | 0.849 | 1 | 0.849 |
| $\langle r\rangle = \sqrt{2/\pi\alpha}$ ($a_0$) | 1.500 | 1.5 | 1.000 |

The energy is wrong by 15%, the contact density by 76%, and $\langle r\rangle$ happens to be exact. By (4.2) the energy error is second order in the error of the trial function. Numerically the optimal Gaussian has overlap 0.978 with the exact $1s$ state, so $\epsilon = \sqrt{1-0.978^2} = 0.21$, and the energy error $0.076\,E_h$ equals $\epsilon^2\langle\chi\vert(\hat H-E_0)\vert\chi\rangle$ with $\langle\chi\vert(\hat H-E_0)\vert\chi\rangle\approx1.75\,E_h$: a 21% error in the wavefunction has produced a tolerable energy. Other expectation values are in error at first order in $\epsilon$, with a coefficient that depends on the operator and can be large (for $\delta^3(\mathbf r)$, which probes the cusp at the nucleus that a Gaussian cannot represent), moderate, or accidentally zero (for $r$). The variational principle controls the energy and nothing else. Gaussians are nevertheless the standard basis of molecular quantum chemistry, because their integrals are easy; the cusp is repaired by contracting many of them.

---

## Problem 7 ★★ Neutrons bouncing in the Earth's gravity

**(a)** The orbit has one hard wall (the mirror, phase loss $\pi$, counted as 2) and one smooth turning point at height $h = E/m_ng$ (phase loss $\pi/2$, counted as 1): $\mu=3$. The state with quantum number $n = 1,2,\dots$ has $n-1$ nodes, so (5.7) reads

$$
\frac1\hbar\int_0^{h}\sqrt{2m_n(E-m_ngz)}\;dz = \Big(n-1+\frac34\Big)\pi = \Big(n-\frac14\Big)\pi .
$$

The integral is $\tfrac23\sqrt{2m_n}\,E^{3/2}/(m_ng)$. Solving for $E$,

$$
E_n = \Big[\frac{3\pi}{2}\Big(n-\frac14\Big)\Big]^{2/3}\Big(\frac{\hbar^2m_ng^2}{2}\Big)^{1/3} = m_ngz_0\Big[\frac{3\pi}{2}\Big(n-\frac14\Big)\Big]^{2/3} .
$$

**(b)** $z_0 = (\hbar^2/2m_n^2g)^{1/3} = 5.87\ \mu$m and $m_ngz_0 = 0.6016$ peV.

| $n$ | WKB $[\tfrac{3\pi}2(n-\tfrac14)]^{2/3}$ | Exact $\lvert a_n\rvert$ | $E_n$ WKB (peV) | $E_n$ exact (peV) | Turning height, exact ($\mu$m) | WKB error |
|---|---|---|---|---|---|---|
| 1 | 2.3203 | 2.3381 | 1.396 | 1.407 | 13.7 | $-0.76\%$ |
| 2 | 4.0818 | 4.0879 | 2.456 | 2.459 | 24.0 | $-0.15\%$ |
| 3 | 5.5172 | 5.5206 | 3.319 | 3.321 | 32.4 | $-0.06\%$ |

Even the ground state is within 1%.

**(c)** $(E_2-E_1)/h = (1.0528\ \text{peV})/h = 255$ Hz (exact levels; WKB gives 256 Hz). $E_1/k_B = 1.6\times10^{-8}$ K. The states are observable because the neutron's vertical motion is not in thermal contact with anything. Reflection from the mirror is elastic (the mirror's effective potential for neutrons is of order 100 neV, five orders of magnitude above these energies, and the neutron does not exchange energy with the lattice in a specular bounce); the neutron is neutral and has negligible polarisability, so stray fields do not couple to it; and the horizontal motion, at several metres per second, is separable from the vertical. The experiment selects a vertical energy below a few peV with an absorber above the mirror and counts what is transmitted. Driving transitions between these states at frequencies of a few hundred hertz ("gravity resonance spectroscopy", first demonstrated by Jenke et al., Nature Physics 7, 468, 2011) has been used since then to test gravity at the micrometre scale.

---

## Problem 8 ★★ Field emission from tungsten

**(a)** The turning points are $x=0$ and $x=b=W/e\mathcal E$.

$$
\gamma = \frac1\hbar\int_0^{b}\sqrt{2m_e(W-e\mathcal Ex)}\;dx = \frac{2\sqrt{2m_e}\,W^{3/2}}{3\hbar e\mathcal E},
\qquad
T = \exp\!\Big(-\frac{4\sqrt{2m_e}\,W^{3/2}}{3\hbar e\mathcal E}\Big) .
$$

In practical units the exponent is $6.831\,(W/\text{eV})^{3/2}/(\mathcal E/\text{V nm}^{-1})$.

**(b)** $W^{3/2} = 9.546\ \text{eV}^{3/2}$.

| $\mathcal E$ (V/nm) | Barrier width $W/e\mathcal E$ (nm) | $2\gamma$ | $T$ |
|---|---|---|---|
| 5.0 | 0.90 | 13.04 | $2.2\times10^{-6}$ |
| 4.5 | 1.00 | 14.49 | $5.1\times10^{-7}$ |

A 10% reduction in field reduces the transmission, and hence the current, by a factor 4.3. This steepness is why field emitters are sharp tips: the local field, not the applied voltage, controls the current.

**(c)** Inside the barrier $\lvert p\rvert = \sqrt{2m_e(W-e\mathcal Ex)}$, and (5.5) reads $\hbar m_ee\mathcal E/\lvert p\rvert^3\ll1$. At $x=0$, with $\kappa = \sqrt{2m_eW}/\hbar = 10.9\ \text{nm}^{-1}$, the left side is $e\mathcal E/(2W\kappa) = 1/(2\kappa b) = 0.051$ for $b = 0.9$ nm: well satisfied. It fails at the outer turning point $x=b$, which is a smooth turning point and is handled correctly by the connection formulas. It also fails at $x=0$, where the potential has a step that is not a smooth turning point. Exact matching there changes the prefactor of $T$ from 1 to a factor of order $4\sqrt{E_{\rm kin}W}/(E_{\rm kin}+W)$, with $E_{\rm kin}$ the kinetic energy inside the metal, but leaves the exponent untouched. As with the Eckart barrier in the notes, WKB is reliable for the exponent and approximate for the prefactor. (A real surface also has an image-charge rounding of the barrier, which lowers the exponent somewhat.)

**(d)** For a rectangular barrier $T\propto e^{-2\kappa d}$ with $\kappa = 1.087\ \text{Å}^{-1}$. A change $\delta d = 0.1$ Å changes the current by $e^{2\kappa\,\delta d} = e^{0.217} = 1.24$, a 24% change for a displacement one-twentieth of an atomic diameter.

---

## Problem 9 ★★★ Mode spacing and ray travel time (computational)

**(a)** Take the differential of $\omega\,\tau(p) = 2\pi(n+\tfrac14)$, treating $n$ and $\ell$ as continuous:

$$
\tau\,d\omega + \omega\,\frac{d\tau}{dp}\,dp = 2\pi\,dn, \qquad dp = \frac{d\ell}{\omega} - \frac{p}{\omega}\,d\omega .
$$

With $d\tau/dp = -\Delta$ this becomes $(\tau + p\Delta)\,d\omega - \Delta\,d\ell = 2\pi\,dn$. Since $\tau + p\Delta = T$,

$$
T\,d\omega = 2\pi\,dn + \Delta\,d\ell
\quad\Longrightarrow\quad
\Big(\frac{\partial\omega}{\partial n}\Big)_\ell = \frac{2\pi}{T}, \qquad \Big(\frac{\partial\omega}{\partial\ell}\Big)_n = \frac{\Delta}{T} .
$$

*Interpretation.* Along a line of fixed $\ell$ the overtones are spaced in frequency by $2\pi$ divided by the travel time of one leg of the corresponding ray: the spectrum at fixed $\ell$ is the Fourier dual of a pulse train of period $T$. Along an overtone branch, $\partial\omega/\partial\ell$ is the angular group velocity of the wave group, which advances by $\Delta$ in time $T$; multiplied by $a$ it is the horizontal group velocity at the surface. The quantum analogue of the first relation is $dE_n/dn = \hbar\omega_{\rm cl} = h/T_{\rm cl}$, the correspondence principle of Section 5.4. The second is the analogue of $\partial E/\partial L = \dot\phi_{\rm avg}$, the mean precession rate of a classical orbit in a central potential.

**(b)** In a uniform sphere rays are straight chords. A chord with ray parameter $p = a\sin i/\beta$ ($i$ the incidence angle at the surface) has turning radius $r_t = p\beta$ and subtends $\Delta = 2\arccos(p\beta/a)$; its length is $2\sqrt{a^2-p^2\beta^2}$, so

$$
T = \frac{2}{\beta}\sqrt{a^2-p^2\beta^2}, \qquad \Delta = 2\arccos\frac{p\beta}{a}, \qquad \tau = T - p\Delta .
$$

One checks $d\tau/dp = -\Delta$ directly, and that $\tau$ agrees with the integral in (5.10).

**(c)** Reusing `toroidal_exact` from script 02, in dimensionless units $x = \omega a/\beta$ and $T$ in units of $a/\beta$ (so $T = 2\sqrt{x^2-\nu^2}/x$ and $\Delta = 2\arccos(\nu/x)$ with $\nu = \ell+\tfrac12$):

```python
x  = toroidal_exact(l, 9)                    # branch n = 0..8 at degree l
xm = toroidal_exact(l - 1, 9); xp = toroidal_exact(l + 1, 9)
nu = l + 0.5
T      = 2 * np.sqrt(x[n]**2 - nu**2) / x[n] # leg travel time, units a/beta
Delta  = 2 * np.arccos(nu / x[n])            # leg angular distance, rad
dw_dn  = (x[n + 1] - x[n - 1]) / 2           # centred difference in n
dw_dl  = (xp[n] - xm[n]) / 2                 # centred difference in l
```

| $(\ell,n)$ | $x$ | $p\beta/a$ | $\Delta$ | $T\,\beta/a$ | $\partial x/\partial n$ | $2\pi/T$ | $\partial x/\partial\ell$ | $\Delta/T$ |
|---|---|---|---|---|---|---|---|---|
| (20, 3) | 36.403 | 0.563 | 111.5° | 1.6527 | 3.833 | 3.802 | 1.1788 | 1.1770 |
| (20, 6) | 47.272 | 0.434 | 128.6° | 1.8022 | 3.494 | 3.486 | 1.2465 | 1.2454 |
| (60, 3) | 81.476 | 0.743 | 84.1° | 1.3396 | 4.728 | 4.690 | 1.0962 | 1.0958 |
| (60, 6) | 94.514 | 0.640 | 100.4° | 1.5366 | 4.098 | 4.089 | 1.1407 | 1.1404 |

The mode-derived and ray-derived values agree to 0.8% or better for $\partial\omega/\partial n$ and 0.15% or better for $\partial\omega/\partial\ell$, improving with $n$ as expected of an asymptotic relation. (Part of the residual in $\partial\omega/\partial n$ is the finite-difference error of a unit step in $n$.) For $(20,3)$ with $a = 6371$ km and $\beta = 5$ km/s: $T = 1.6527\times1274.2\ \text{s} = 2106$ s and $\Delta = 111.5°$. The mode ${}_3T_{20}$ of this sphere "is" the multiply reflected $S$ wave with legs of 111.5°.

**(d)** Given a table of eigenfrequencies ${}_n\omega_\ell$, finite differences along $n$ and along $\ell$ give $T$ and $\Delta$ at the ray parameter $p = (\ell+\tfrac12)/\omega$, that is, a point on the travel-time curve $T(\Delta)$, without any ray tracing. Conversely a travel-time curve predicts the asymptotic eigenfrequencies through $\tau(p)$. This is the practical content of the mode–ray duality: the two data sets carry the same information about the spherically averaged structure wherever both are in their asymptotic regime, and they differ where one of them is not (low $\ell$ and $n$ for rays; diffraction and tunnelling effects for the leading-order mode asymptotics).

---

## Problem 10 ★★ Born–Oppenheimer and the isotopologues of hydrogen

**(a)** In the Born–Oppenheimer approximation the potential curve $E(R)$ is the same for all isotopologues; only $\mu$ in the nuclear kinetic energy changes. The harmonic frequency is $\sqrt{k/\mu}$ with $k = E''(R_e)$ mass-independent, so $\omega_e\propto\mu^{-1/2}$. For the anharmonic term, apply Bohr–Sommerfeld (5.7) to the vibration: $\oint\sqrt{2\mu(E-E(R))}\,dR = (v+\tfrac12)h$. Dividing by $\sqrt\mu$ shows that $E$ depends on $v$ and $\mu$ only through the combination $(v+\tfrac12)/\sqrt\mu$. Each power of $(v+\tfrac12)$ in $G(v)$ therefore carries a factor $\mu^{-1/2}$, and $\omega_ex_e\propto\mu^{-1}$. With $\rho^2\equiv\mu/\mu_{\mathrm H_2}$:

$$
G(0) = \frac{\omega_e}{2\rho} - \frac{\omega_ex_e}{4\rho^2} .
$$

**(b)** Reduced masses: $\mu_{\mathrm H_2} = 0.503913$ u, $\mu_{\mathrm{HD}} = 0.671711$ u, $\mu_{\mathrm D_2} = 1.007051$ u, so $\rho^2 = 1$, 1.33299, 1.99846.

| | $\rho^2$ | $G(0)$ ($\text{cm}^{-1}$) | $D_0$ predicted | $D_0$ measured | Residual |
|---|---|---|---|---|---|
| $\mathrm H_2$ | 1 | 2170.27 | (input) | 36 118.07 | |
| HD | 1.33299 | 1883.27 | 36 405.07 | 36 405.78 | $-0.71$ |
| $\mathrm D_2$ | 1.99846 | 1541.48 | 36 746.86 | 36 748.36 | $-1.50$ |

Here $D_e = D_0(\mathrm H_2) + G(0)_{\mathrm H_2} = 38\,288.3\ \text{cm}^{-1} = 4.747$ eV and $D_0 = D_e - G(0)$. The isotope shifts of 288 and 630 $\text{cm}^{-1}$ are predicted to within 1.5 $\text{cm}^{-1}$, about 0.2%. The residuals have two sources of comparable size. The two-term formula for $G(0)$ omits higher anharmonic constants. And the Born–Oppenheimer approximation itself has corrections of relative order $m_e/\mu\approx10^{-3}$ (the diagonal part of $\hat\Lambda$ in (6.2)), which are mass-dependent and amount to a few $\text{cm}^{-1}$ in the dissociation energy of $\mathrm H_2$. Hydrogen is the worst case; for heavier molecules both are smaller.

**(c)** $\Delta E_0 = 2G(0)_{\mathrm{HD}} - G(0)_{\mathrm H_2} - G(0)_{\mathrm D_2} = 3766.53 - 2170.27 - 1541.48 = +54.8\ \text{cm}^{-1} = 6.8$ meV. The products have more zero-point energy than the reactants, because $1/\sqrt\mu$ is a convex function of the masses and the mixed species lies above the average. Zero-point energy therefore disfavours HD relative to the statistical value:

$$
K\approx4\,e^{-\Delta E_0/k_BT} = 4\,e^{-54.8/208.5} = 3.1 \quad\text{at 300 K}.
$$

The estimate keeps only the zero-point energies. It neglects thermal vibrational excitation (negligible here, since $\hbar\omega_e\gg k_BT$) and, more importantly, treats rotation classically, which is inaccurate for hydrogen because the rotational constant ($61\ \text{cm}^{-1}$ for $\mathrm H_2$) is not small compared with $k_BT$. The accurate value at room temperature is about 3.3. As $T\to\infty$, $K\to4$.

**(d)** The calculation shows the general mechanism: isotopic substitution does not change the potential-energy surface, so the only difference between isotopologues is in the quantised nuclear motion, dominated at low temperature by zero-point energy $\tfrac12\hbar\sqrt{k/\mu}$. Heavy isotopes lower the zero-point energy most where bonds are stiffest, so at equilibrium they concentrate in the phase or site with the stiffer bonds, by an amount that decreases with temperature (as $1/T^2$ at high $T$). Replacing the single frequency by the phonon spectra of two minerals, computed ab initio, gives the equilibrium fractionation factors used in stable-isotope thermometry.

---

## Problem 11 ★★★ Large-order behaviour: a toy integral and an excited state (computational)

**(a)** $e^{-gx^4} = \sum_n(-g)^nx^{4n}/n!$ and the Gaussian moments are $\langle x^{4n}\rangle = (4n-1)!! = (4n)!/[4^n(2n)!]$, so

$$
c_n = \frac{(-1)^n(4n)!}{4^n\,(2n)!\,n!}: \qquad Z(g)\sim1 - 3g + \tfrac{105}{2}g^2 - \tfrac{3465}{2}g^3 + \tfrac{675\,675}{8}g^4 - \dots
$$

The ratio of successive coefficients is $c_{n+1}/c_n = -(4n+1)(4n+3)/(n+1)\to-16n$, and Stirling's formula gives $c_n\simeq(-16)^n(n-1)!/(\sqrt2\,\pi)$ (within 1% at $n=20$). The radius of convergence is zero. The term-by-term integration is illegitimate because the Taylor series of $e^{-gx^4}$, although convergent for each $x$, does not converge uniformly on the infinite range of integration: a polynomial truncation of order $N$ is accurate only for $gx^4\lesssim N$ and grows without bound beyond, and that region dominates the high moments. Equivalently, $Z(g)$ does not exist for $g<0$, so it cannot have a convergent expansion about $g=0$: Dyson's argument in its simplest setting.

**(b)** Summing the series numerically and comparing with quadrature of the integral:

| $g$ | $Z(g)$ | Best truncation order | Smallest error | $1/(16g)$ | $e^{-1/(16g)}$ |
|---|---|---|---|---|---|
| 0.01 | 0.974049 | 6 | $2.1\times10^{-4}$ | 6.25 | $1.9\times10^{-3}$ |
| 0.02 | 0.953474 | 3 | $6.3\times10^{-3}$ | 3.1 | $4.4\times10^{-2}$ |
| 0.05 | 0.907985 | 1 | $5.8\times10^{-2}$ | 1.25 | $2.9\times10^{-1}$ |

The optimal order tracks $1/(16g)$, and the best error tracks $e^{-1/(16g)}$ up to a prefactor of order $\sqrt g$. The number 16: the exponent $S(x) = \tfrac12x^2 + gx^4$ has saddle points besides $x=0$ at $x^2 = -1/(4g)$, where $S = -1/(16g)$. For $g<0$ these saddles are real, they are the tops of the barriers of the unstable "potential" $\tfrac12x^2 - \lvert g\rvert x^4$, and $1/(16\lvert g\rvert)$ is the barrier height. They contribute $e^{-1/(16\lvert g\rvert)}$ to the discontinuity of $Z$ across the negative real axis, and a dispersion relation like (7.4) turns that into $c_n\propto(-16)^n(n-1)!$. In the oscillator the barrier *height* is replaced by the barrier *action* $1/(3\lvert g\rvert)$.

**(c)** Put $\psi = x\,e^{-x^2/2}B(x)$ in $-\tfrac12\psi''+\tfrac12x^2\psi+gx^4\psi = E\psi$. After dividing by $x\,e^{-x^2/2}$:

$$
-\tfrac12B'' - \frac{B'}{x} + xB' + \tfrac32B + gx^4B = EB .
$$

With $B = \sum_ng^n\sum_jb_{n,j}x^{2j}$, $b_{0,0}=1$, $b_{n\ge1,0}=0$ and $E = \tfrac32+\sum\epsilon^{(1)}_ng^n$, the coefficient of $g^nx^{2j}$ gives

$$
-(j+1)(2j+3)\,b_{n,j+1} + 2j\,b_{n,j} + b_{n-1,j-2} = \sum_{k=1}^{n}\epsilon^{(1)}_k\,b_{n-k,j} ,
$$

so $\epsilon_n^{(1)} = -3b_{n,1}$ (from $j=0$), and for $j\ge1$ the $b_{n,j}$ follow by downward recursion from $j=2n$. In script 01 this changes two lines of `bender_wu`: the factor `(j + 1) * (2 * j + 1)` becomes `(j + 1) * (2 * j + 3)`, and `eps[n] = -b[n][1]` becomes `eps[n] = -3 * b[n][1]`. The result is

$$
E_1(g)\sim\tfrac32 + \tfrac{15}{4}g - \tfrac{165}{8}g^2 + \tfrac{3915}{16}g^3 - \tfrac{520\,485}{128}g^4 + \dots
$$

The first coefficient agrees with Problem 1(a) at $n=1$: $\tfrac34(2+2+1) = \tfrac{15}4$. As an independent check, at $g=0.01$ the series through fourth order gives 1.535642 against 1.535648 from matrix diagonalisation. The ratio of the exact $\epsilon_n^{(1)}$ to the Bender–Wu prediction with $K=1$, $(-1)^{n+1}\,12\sqrt6\,\pi^{-3/2}\,3^n\,\Gamma(n+\tfrac32)$, is

| $n$ | 10 | 20 | 40 | 60 |
|---|---|---|---|---|
| ratio | 0.479 | 0.744 | 0.872 | 0.915 |

which approaches 1 as $1 - c/n$ with $c\approx5$. The prediction is confirmed; the approach is slower than for the ground state.

**(d)** The large-order growth is controlled by the imaginary part of the energy at negative coupling, that is by the tunnelling rate out of the metastable well. The exponent $e^{-1/(3\lvert g\rvert)}$ is the barrier action at energy near the bottom of the well and is the same for every low-lying level; hence the common factor $3^n\,n!$. A level with energy $E = K+\tfrac12$ faces a slightly thinner barrier. Expanding the barrier integral in the energy gives $2\gamma\simeq1/(3\lvert g\rvert) - E\ln(\text{const}/\lvert g\rvert)$, where the logarithm comes from the inner turning point near the origin, so the rate carries a factor $\lvert g\rvert^{-K-1/2}$. Under the dispersion integral (7.4) the extra $\lvert g\rvert^{-K}$ becomes $3^K\,\Gamma(n+K+\tfrac12)/\Gamma(n+\tfrac12)\sim(3n)^K$; the remaining constant, $4^K/K!$, is fixed by the amplitude of the $K$-th state's tail under the barrier.

---

## Problem 12 ★★ Four claims to criticise

**(a) Wrong as stated, though the practice it defends is sound.** By Dyson's argument (Section 7.2) the QED series has zero radius of convergence: observables are not analytic at $\alpha=0$ because for $\alpha<0$ the vacuum is unstable. The series is asymptotic. What the smallness of $\alpha$ buys is that the terms keep decreasing up to an order of roughly $1/\alpha\sim137$ and the irreducible error, of order $e^{-1/\alpha}$ up to constants, is far below anything measurable. Since only five or so orders are computable, the divergence is of no practical consequence in QED. "Converges rapidly" should read "the first few terms of an asymptotic series decrease rapidly". The distinction matters in QCD and in any strongly coupled problem, where the optimal order is of order one.

**(b) Wrong.** By (4.2) the energy error is quadratic in the wavefunction error, so a 2% energy error implies a wavefunction error of order $\sqrt{0.02}\sim14\%$ in the appropriate norm, and expectation values of other operators are in error at first order in that. They may be good or bad depending on the operator: Problem 6 has an exact $\langle r\rangle$ and a contact density wrong by a factor of four from the same function. For helium, the screened product function has no dependence on $r_{12}$ at all, so any quantity sensitive to electron correlation (the probability of finding the two electrons close together, for instance) is qualitatively wrong.

**(c) Wrong.** The variational theorem (4.1) says that the expectation value of $\hat H$ in any trial state lies above $E_0$. A perturbation series truncated at second order is not such an expectation value. Only $E^{(0)}+E^{(1)} = \langle\psi_0\vert\hat H\vert\psi_0\rangle$ is. (The Rayleigh quotient of the first-order wavefunction, $E^{(0)}+E^{(1)}+(E^{(2)}+E^{(3)})/(1+\langle\psi^{(1)}\vert\psi^{(1)}\rangle)$, is again an upper bound, and it differs from the sum through third order only at fourth order; for helium that sum is $-2.9033\,E_h$, above the exact $-2.9037$.) Overshooting at second order is common, since $E^{(2)}$ for the ground state is always negative and the next term is often positive. There is also a second, unrelated flaw in the claim: the experimental energy contains finite-mass and relativistic contributions of 0.009 eV that the non-relativistic Hamiltonian omits, so comparison at the 0.1 eV level is fair but would not be at the 0.01 eV level.

**(d) Half right; the conclusion does not follow.** The *leading-order ray amplitude* $p^{-1/2}$ fails at a caustic, in a boundary layer of width $l_A$. The quantisation rule does not use the amplitude there. It uses the phase accumulated along the ray, which is finite and well-defined through the turning point, together with a phase loss of $\pi/2$ that the Airy-function analysis of Section 5.3 supplies exactly. The rule is trustworthy when the turning point is isolated: the regions where WKB holds on either side must overlap with the region where the potential is linear. It fails when that is not so: for the lowest states of a well, where the two turning points are within a few $l_A$ of each other (the 18% error for the quartic ground state in script 02); for energies near a barrier top; and for modes whose turning point is within a wavelength of a boundary, such as the fundamental branch ${}_0T_\ell$ in script 02, which are surface waves. In those cases a better comparison equation (parabolic cylinder functions, or Airy functions with the boundary condition imposed exactly) repairs the rule. The correct statement is that ray theory fails *locally* at caustics in a way that is understood and correctable, which is the same lesson as in seismology.

---

## Problem 13 ★★ London dispersion force from coupled oscillators; argon

**(a)** The Hamiltonian is

$$
\hat H = \sum_{i=1,2}\Big[\frac{\hat{\mathbf p}_i^2}{2m} + \tfrac12m\omega_0^2\mathbf r_i^2\Big] + \frac{q^2}{4\pi\varepsilon_0R^3}\big(x_1x_2+y_1y_2-2z_1z_2\big),
$$

a quadratic form, so it is diagonalised exactly by normal coordinates. For each Cartesian direction define $u_\pm = (u_1\pm u_2)/\sqrt2$; then $u_1u_2 = \tfrac12(u_+^2-u_-^2)$ and the potential energy in the $x$ direction is $\tfrac12m\omega_0^2[(1+\eta)x_+^2 + (1-\eta)x_-^2]$, with

$$
\eta\equiv\frac{q^2}{4\pi\varepsilon_0\,m\omega_0^2R^3} = \frac{\alpha'}{R^3} .
$$

The six normal-mode frequencies are $\omega_0\sqrt{1\pm\eta}$ (twice, for $x$ and $y$) and $\omega_0\sqrt{1\mp2\eta}$ (for $z$). The exact ground-state energy is the sum of zero-point energies:

$$
E_0(R) = \frac{\hbar\omega_0}{2}\Big[2\sqrt{1+\eta} + 2\sqrt{1-\eta} + \sqrt{1+2\eta} + \sqrt{1-2\eta}\Big] .
$$

It is real only for $\eta<\tfrac12$; at shorter range the dipole approximation and the model both fail.

**(b)** Using $\sqrt{1+\epsilon}+\sqrt{1-\epsilon} = 2 - \tfrac14\epsilon^2 + O(\epsilon^4)$,

$$
E_0(R) = \frac{\hbar\omega_0}{2}\Big[6 - 2\cdot\tfrac14\eta^2 - \tfrac14(2\eta)^2\Big] = 3\hbar\omega_0 - \tfrac34\hbar\omega_0\,\eta^2
\quad\Longrightarrow\quad
\Delta E = -\frac34\,\hbar\omega_0\,\frac{\alpha'^2}{R^6} .
$$

*Perturbation theory.* First order vanishes because $\langle0\vert x_i\vert0\rangle = 0$: neither oscillator has a permanent dipole. At second order, $x_1x_2$ connects the ground state only to the state with one quantum in each oscillator (energy denominator $-2\hbar\omega_0$), with $\langle1\vert x\vert0\rangle^2 = \hbar/2m\omega_0$. The three terms contribute with weights $1+1+4 = 6$:

$$
E^{(2)} = -\frac{6}{2\hbar\omega_0}\Big(\frac{q^2}{4\pi\varepsilon_0R^3}\Big)^2\Big(\frac{\hbar}{2m\omega_0}\Big)^2 = -\frac34\,\hbar\omega_0\,\Big(\frac{q^2}{4\pi\varepsilon_0m\omega_0^2}\Big)^2\frac{1}{R^6} ,
$$

identical to the expansion of the exact result. The exact formula shows what the force is: the change in zero-point energy of the coupled fluctuating dipoles. Nothing but $\hbar$ sets its scale; a classical pair of oscillators at rest would not interact.

**(c)** $C_6 = \tfrac34\hbar\omega_0\alpha'^2 = 0.75\times15.76\ \text{eV}\times(1.641\ \text{Å}^3)^2 = 31.8\ \text{eV Å}^6$. One atomic unit of $C_6$ is $E_ha_0^6 = 27.2114\times0.529177^6 = 0.5975\ \text{eV Å}^6$, so the London value is 53.3 atomic units, 83% of the accurate 64.3 (which is $38.4\ \text{eV Å}^6$). At $R = 3.76$ Å, $R^6 = 2826\ \text{Å}^6$:

$$
-\frac{C_6}{R^6} = -11.3\ \text{meV (London)}, \qquad -13.6\ \text{meV (accurate } C_6).
$$

The measured well depth is 12.3 meV. The leading dispersion term alone reproduces the pair well depth to within about 10%; the agreement is closer than it deserves to be, because at the minimum the neglected higher multipole attractions ($R^{-8}$, $R^{-10}$) and the short-range repulsion partly cancel.

**(d)** $\eta = \alpha'/R^3 = 1.641/3.76^3 = 0.031$, small, so the expansion in $\eta$ is excellent and the $R^{-6}$ law is accurate as far as dipole coupling goes. What fixes the equilibrium separation is not in the model at all: when the electron clouds begin to overlap, the Pauli principle forces electrons into higher-kinetic-energy states, giving a repulsion that rises roughly exponentially with decreasing $R$ ([Module 11](../11-identical-particles/README.md)). The minimum is where that repulsion balances the dispersion attraction. The multipole expansion (W3.1) also assumes non-overlapping charge distributions and fails in the same region.
