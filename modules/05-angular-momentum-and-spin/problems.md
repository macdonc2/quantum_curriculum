# Module 05 problems: Angular momentum and spin

Difficulty marks are defined in [notation.md](../notation.md). Equation numbers refer to the [module notes](README.md). Constants (CODATA 2022): $\hbar=1.054572\times10^{-34}$ J s, $h=6.626070\times10^{-34}$ J s, $k_B=1.380649\times10^{-23}$ J/K, $\mu_B=9.274010\times10^{-24}$ J/T, $\mu_N=5.050784\times10^{-27}$ J/T, $e=1.602177\times10^{-19}$ C, $c=2.997925\times10^{8}$ m/s, $\mu_0=1.256637\times10^{-6}$ N/A², atomic mass unit $u=1.660539\times10^{-27}$ kg, $m_e=9.109384\times10^{-31}$ kg, $m_n=1.674927\times10^{-27}$ kg. Gyromagnetic ratios: shielded proton (in water) $\gamma_p'/2\pi=42.5764$ MHz/T; neutron $\lvert\gamma_n\rvert=1.83247\times10^{8}\ \text{rad s}^{-1}\text{T}^{-1}$; electron $g_e=2.00232$.

Problems 3–9 are set in real systems. Problems 12–14 are computational. Problem 11 asks for explanation and criticism.

---

## Problem 1 ★ Uncertainty in the state $\lvert j,m\rangle$

A system is in the eigenstate $\lvert j,m\rangle$ of $\hat{\mathbf J}^2$ and $\hat J_z$.

(a) Using only (2.1)–(2.6), find $\langle\hat J_x\rangle$, $\langle\hat J_x^2\rangle$ and the standard deviations $\Delta J_x$, $\Delta J_y$.

(b) The uncertainty relation of Module 02 for two observables reads $\Delta A\,\Delta B\ge\tfrac12\lvert\langle[\hat A,\hat B]\rangle\rvert$. Verify it for $\hat J_x$, $\hat J_y$ and state for which $m$ it is saturated.

(c) The "vector model" draws $\mathbf J$ as a vector of length $\hbar\sqrt{j(j+1)}$ on a cone about $z$. Give the half-angle of the cone for $j=m=2$ and for $j=m=1000$, in degrees, and say what the second number tells you about the classical limit.

## Problem 2 ★ A spin-½ pointing in a general direction

A spin-½ is prepared with spin up along the direction $\hat{\mathbf n}$ with colatitude $\theta=60^\circ$ and longitude $\phi=90^\circ$.

(a) Write the state as a two-component spinor in the $\hat S_z$ basis.

(b) Give the probabilities of obtaining $+\hbar/2$ when measuring $\hat S_z$, $\hat S_x$ and $\hat S_y$.

(c) $\hat S_z$ is measured and the result is $+\hbar/2$. The spin component along $\hat{\mathbf n}$ is then measured. What is the probability of $+\hbar/2$? Why is it not 1?

Give exact values and decimals.

## Problem 3 ★★ The Stern–Gerlach experiment with its original dimensions

In the 1922 experiment a beam of silver atoms (mass $107.87\,u$) from an oven at about 1300 K passed through a magnet 3.5 cm long with a field gradient of about 10 T/cm, and was collected on a plate immediately after the magnet.

(a) Explain why a silver atom, with 47 electrons, behaves in this experiment as a single spin-½ with magnetic moment $\mu_B$. Why can the nuclear moment be ignored?

(b) Taking atoms with speed $v=\sqrt{3k_BT/M}$, compute the force on an atom, its transverse acceleration, the time spent in the magnet, and the separation of the two beams at the plate, in millimetres.

(c) Atoms in the beam have a spread of speeds. Without calculation beyond scaling, describe how the pattern on the plate differs from two sharp lines, and what a classical magnetic moment of random orientation would have produced instead.

## Problem 4 ★ Proton precession across the Earth's field

A proton precession magnetometer uses water (use $\gamma_p'$ from the header).

(a) Compute the precession frequency for total fields of 22 µT (South Atlantic Anomaly), 50 µT (mid-latitudes) and 67 µT (near Antarctica).

(b) The instrument determines the frequency by timing a fixed number $N=2048$ of precession cycles. In a 50 µT field, how long does this take, and what timing resolution is needed to resolve 1 nT? To resolve 0.1 nT?

(c) A quiet-day diurnal variation has amplitude 30 nT. What frequency change is that?

(d) The sensor bottle is 10 cm across and sits in a horizontal gradient of 500 nT/m (near a steel-cased well). Estimate the spread of precession frequencies across the sample and the time after which the signal has dephased. Comment on the consequence for the measurement in (b).

## Problem 5 ★★ The geomagnetic dipole in three conventions

The degree-1 part of the IGRF-14 model at epoch 2025.0 has Gauss coefficients $g_1^0=-29350.0$ nT, $g_1^1=-1410.3$ nT, $h_1^1=4545.5$ nT. The scalar potential ($\mathbf B=-\nabla V$) at geocentric colatitude $\theta$, east longitude $\phi$ and radius $r$ is

$$
V_1=a\Bigl(\frac ar\Bigr)^2\bigl[g_1^0\cos\theta+(g_1^1\cos\phi+h_1^1\sin\phi)\sin\theta\bigr],
$$

**Symbols**

- $a=6371.2$ km: geomagnetic reference radius. The functions $\cos\theta$ and $\sin\theta$ are the Schmidt semi-normalised $P_1^0$ and $P_1^1$.

(a) Show that $V_1=a(a/r)^2\,\mathbf g\cdot\hat{\mathbf r}$ with the Cartesian vector $\mathbf g=(g_1^1,h_1^1,g_1^0)$, and that this is the potential of a point dipole of moment $\mathbf m=(4\pi a^3/\mu_0)\,\mathbf g$. Compute $\lvert\mathbf g\rvert$, $\lvert\mathbf m\rvert$, and the latitude and longitude of the geomagnetic north pole (the point where the axis antiparallel to $\mathbf m$ meets the surface).

(b) Convert the three Gauss coefficients to the complex orthonormal coefficients $c_{1m}$ ($m=1,0,-1$) of the function $\mathbf g\cdot\hat{\mathbf r}$ on the unit sphere, using Section 3.4. Give numerical values in nT.

(c) Use the addition theorem (7.9) to show that $c_{1m}=-\tfrac{4\pi}{3}\lvert\mathbf g\rvert\,Y_1^{m*}(\theta_0,\phi_0)$, where $(\theta_0,\phi_0)$ is the geomagnetic north pole, and check one component numerically. Interpret the three numbers $c_{1m}$ in the language of Section 8.1.

## Problem 6 ★★ Coupling $\ell=1$ to spin-½, and the sodium D lines

(a) Starting from the top state $\lvert\tfrac32,\tfrac32\rangle=\lvert1,1\rangle\lvert\uparrow\rangle$ and using $\hat J_-=\hat L_-+\hat S_-$ with (2.6), construct $\lvert\tfrac32,\tfrac12\rangle$ and, by orthogonality with the Condon–Shortley sign convention, $\lvert\tfrac12,\tfrac12\rangle$. Check both against (6.6).

(b) In the state $\lvert\tfrac12,\tfrac12\rangle$ of part (a), what is the probability that a measurement of $\hat S_z$ gives $+\hbar/2$? What is $\langle\hat S_z\rangle$?

(c) The spin–orbit interaction has the form $\hat H_{\text{so}}=(\zeta/\hbar^2)\,\hat{\mathbf L}\cdot\hat{\mathbf S}$, with $\zeta$ an energy. Find its eigenvalues for a $p$ electron and show that the centre of gravity of the levels (weighted by $2j+1$) is unshifted.

(d) The yellow sodium doublet arises from the $3p$ levels $j=\tfrac12$ (D1, vacuum wavelength 589.7558 nm) and $j=\tfrac32$ (D2, 589.1583 nm) decaying to the common $3s$ ground level. Find the fine-structure splitting in meV, in $\text{cm}^{-1}$ and in GHz, and the value of $\zeta$ for the sodium $3p$ electron.

## Problem 7 ★★ Hydrogen hyperfine levels in a magnetic field (Breit–Rabi)

The ground state of hydrogen in a field $B\hat{\mathbf z}$ is described, neglecting the nuclear Zeeman energy, by

$$
\hat H=\frac{A}{\hbar^2}\,\hat{\mathbf S}\cdot\hat{\mathbf I}+\frac{g_e\mu_BB}{\hbar}\,\hat S_z,\qquad A=h\times1420.4058\ \text{MHz}.
$$

**Symbols**

- $\hat{\mathbf S}$, $\hat{\mathbf I}$: electron and proton spin operators (both spin ½). $A$: hyperfine constant. Define the dimensionless field $x=g_e\mu_BB/A$.

(a) Show that $\hat F_z=\hat S_z+\hat I_z$ commutes with $\hat H$ but $\hat{\mathbf F}^2$ does not when $B\ne0$.

(b) Find the four energy levels exactly as functions of $x$.

(c) Compute the field at which $x=1$. Describe the eigenstates for $x\ll1$ and $x\gg1$.

(d) Expand for $x\ll1$. Show that the $F=1$, $m_F=\pm1$ levels shift linearly, with $g_F=g_e/2$, and give the shift in Hz per nT. Show that the frequency of the $(F=1,m_F=0)\leftrightarrow(F=0,m_F=0)$ transition, used in hydrogen masers, shifts quadratically, and evaluate the shift in a 50 µT field.

(e) Estimate the relative size of the neglected nuclear Zeeman term.

## Problem 8 ★★ Observing the sign change of a spinor with neutrons

In a perfect-crystal neutron interferometer a beam of neutrons of wavelength 1.82 Å is split into two coherent beams, I and II, which are recombined. Beam II passes through a region of length $l$ containing a uniform field $B\hat{\mathbf z}$; beam I also acquires an adjustable scalar phase $\chi$.

(a) Compute the neutron speed and the precession angle $\alpha=\lvert\gamma_n\rvert Bl/v$ per unit of $Bl$. What value of $Bl$ (in T m and in G cm) gives $\alpha=2\pi$?

(b) The field acts on the spinor in beam II by $e^{-i\alpha\sigma_z/2}$ (for $\gamma_n<0$ the sign of $\alpha$ is reversed; this does not matter below). For an incident neutron with spin up along $z$, and for an unpolarised beam, derive the intensity in the forward output beam, $I\propto\lvert\psi_{\text I}+\psi_{\text{II}}\rvert^2$, as a function of $\chi$ and $\alpha$.

(c) What is the period of the intensity in $\alpha$? With $B=5$ mT, what path length is one period? Explain why this experiment does not contradict the statement that an overall phase is unobservable.

## Problem 9 ★★ Tidal species from the addition theorem

The leading term of the tide-generating potential of the Moon at a point on the Earth's surface is proportional to $P_2(\cos\psi)$, where $\psi$ is the geocentric angle between the observer (latitude $\varphi$, colatitude $\theta=90^\circ-\varphi$) and the sub-lunar point (declination $\delta$, colatitude $90^\circ-\delta$). Let $H$ be the hour angle of the Moon, the difference of the two longitudes.

(a) Use (7.9) and the explicit $Y_2^m$ of Section 3.2 to derive

$$
P_2(\cos\psi)=P_2(\sin\varphi)\,P_2(\sin\delta)+\tfrac34\sin2\varphi\,\sin2\delta\,\cos H+\tfrac34\cos^2\varphi\,\cos^2\delta\,\cos2H .
$$

(b) Identify the three terms with $m=0,\pm1,\pm2$ and explain, in the language of Section 7.2, why they are called long-period, diurnal and semidiurnal tides.

(c) Evaluate the three coefficients at latitude $45^\circ$N for the Moon at its extreme declination $\delta=28.6^\circ$ and at $\delta=0$. At which latitude does the long-period term vanish?

(d) Equivalently, the zonal potential about the Earth–Moon axis has only $c_{20}\ne0$ in axes aligned with the Moon. Show from (7.7) and (7.8) that in geographic axes $c'_{2m}\propto d^{\,2}_{m0}(\beta)\,e^{-im\alpha}$ with $\beta=90^\circ-\delta$, and check that $d^{\,2}_{10}$ and $d^{\,2}_{20}$ reproduce the declination dependence in (a).

## Problem 10 ★★ Selection rules for normal-mode splitting

An isolated multiplet of angular degree $\ell$ is perturbed by lateral structure $\sum_{s,t}\delta m_{st}(r)Y_s^t$. Its splitting matrix (Section 8.4) is $H_{mm'}=\sum_{s,t}c_{st}\int Y_\ell^{m*}Y_s^tY_\ell^{m'}d\Omega$.

**Symbols**

- $H_{mm'}$: splitting matrix, whose eigenvalues are the shifts of the singlet angular frequencies ($\text{rad s}^{-1}$); $m,m'=-\ell,\dots,\ell$.
- $\delta m_{st}(r)$: degree-$s$, order-$t$ coefficient of the perturbation in a model parameter (density or an elastic modulus) at radius $r$; $c_{st}$: the corresponding structure coefficient, a radial integral of $\delta m_{st}$ against a kernel of the multiplet ($\text{rad s}^{-1}$), complex with $c_{s,-t}=(-1)^tc_{st}^*$ for a real perturbation.

Answers to (a) and (d) are lists and counts with a sentence of justification; (b) and (c) are short derivations.

(a) Using (8.6), state which $(s,t)$ contribute to a given element $H_{mm'}$. For $\ell=2$ (for example ${}_0S_2$), list the degrees $s$ to which the multiplet is sensitive and count the real parameters contained in the corresponding $c_{st}$ for a real structure field. Compare with the number of real parameters in a general $5\times5$ Hermitian matrix and comment.

(b) For axisymmetric degree-2 structure ($s=2$, $t=0$), use

$$
\begin{pmatrix}\ell&2&\ell\\-m&0&m\end{pmatrix}=(-1)^{\ell-m}\frac{3m^2-\ell(\ell+1)}{\sqrt{(2\ell-1)\,\ell\,(2\ell+1)(\ell+1)(2\ell+3)}}
$$

to show that the singlet shifts are proportional to $3m^2-\ell(\ell+1)$. Evaluate the pattern for $\ell=2$ and show that the mean shift over the multiplet is zero.

(c) Prove in general that only the $s=0$ term can shift the mean frequency of the multiplet (the "diagonal sum rule"). Hint: $\sum_mY_\ell^{m*}(\hat{\mathbf r})Y_\ell^m(\hat{\mathbf r})$ is independent of direction, by (7.9).

(d) Structure of degree $s=1$ does not split an isolated multiplet. Which pairs of multiplets can it couple, if both are spheroidal? State the selection rule on $\ell'-\ell$ and its two origins.

## Problem 11 ★★ Explain and criticise

Each statement below is wrong or misleading. For each, say precisely what is wrong and give the correct statement, with a supporting estimate where one is asked for.

(a) "The electron's spin is the angular momentum of a small charged sphere rotating about its axis." Estimate the equatorial speed of a uniform sphere of mass $m_e$ and angular momentum $\hbar/2$ if its radius is the classical electron radius $2.82\times10^{-15}$ m, and if it is $10^{-18}$ m (a rough experimental upper bound on any electron structure).

(b) "A proton precession magnetometer measures the component of the field along the sensor axis."

(c) "The real harmonic $\bar P_{22}(\cos\theta)\cos2\phi$ describes a state with angular momentum $2\hbar$ about the polar axis."

(d) "Since rotating by $2\pi$ is the same as not rotating, the factor $-1$ acquired by a spinor is a mathematical artefact with no physical consequence."

(e) "The line width of the free-precession signal, $1/\pi T_2^*\approx0.3$ Hz, limits the field resolution of a proton magnetometer to about $0.3\ \text{Hz}\times23.5\ \text{nT/Hz}=7$ nT."

## Problem 12 ★★★ Computational: adding many spins

Extend `01_clebsch_gordan.py`.

(a) For $N$ spin-½ particles, $N=2,\dots,8$, build the total spin operators $\hat S_i=\sum_k\hat S_i^{(k)}$ as $2^N\times2^N$ matrices, diagonalise $\hat{\mathbf S}^2$, and tabulate how many multiplets of each total spin $S$ occur.

(b) Show analytically, by the counting argument of Section 6.2, that the number of multiplets with total spin $S$ is $\binom{N}{N/2-S}-\binom{N}{N/2-S-1}$, and check it against (a).

(c) For $N=3$ there are two independent doublets. Construct them explicitly by first coupling spins 1 and 2 to $S_{12}=0$ or 1. Verify numerically that they are eigenstates of $\hat{\mathbf S}^2$ with $S=\tfrac12$ and that the operator $\hat{\mathbf S}^{(1)}\cdot\hat{\mathbf S}^{(2)}$ distinguishes them.

(d) How many independent rotationally invariant states (singlets) do 8 spins have? Why might such states be of interest for storing quantum information in the presence of a fluctuating uniform magnetic field?

## Problem 13 ★★★ Computational: beyond the rotating-wave approximation

Extend `02_spin_precession_resonance.py`. Replace the rotating field by a linearly oscillating one, $\hat H(t)/\hbar=\omega_0\hat S_z/\hbar+2\Omega_1\cos(\omega t)\,\hat S_x/\hbar$.

(a) Because $\hat H$ is periodic, the propagator over one period $T=2\pi/\omega$, $\hat U(T)$, has eigenvalues $e^{-i\epsilon_\pm T}$, and the dynamics observed once per period is a rotation at the rate $\epsilon_+-\epsilon_-$ (defined modulo $\omega$). Argue that, in the rotating-wave approximation, this rate is the generalised Rabi frequency $\Omega$ of (5.8), whose minimum over $\omega$ marks the resonance.

(b) Compute $\hat U(T)$ numerically and locate the minimum of $\lvert\epsilon_+-\epsilon_-\rvert$ as a function of $\omega$ for $\Omega_1/\omega_0=0.05$, 0.1, 0.2 and 0.3. Compare the shift of the resonance with the Bloch–Siegert value $\Omega_1^2/4\omega_0$.

(c) In an Earth's-field NMR experiment with $B_0=50\ \mu$T a coil applies a linearly polarised field of amplitude 10 µT. What is the shift of the resonance in Hz, and to what error in $B_0$ would it correspond if ignored?

(d) Why is the maximum over time of the instantaneous flip probability a poor way to locate the resonance here?

## Problem 14 ★★★ Computational: computing rotation matrices at high degree

Extend `03_wigner_d_rotation.py`.

(a) Evaluate $d^{\,\ell}_{m'm}(\pi/2)$ for all $m'$, $m$ with Wigner's formula (7.4) in double precision for $\ell=5,10,\dots,60$, and measure the largest error against a reference. Take as reference $d^{\,\ell}(\beta)=V\,e^{-i\beta\Lambda}\,V^\dagger$, where $\hat J_y/\hbar=V\Lambda V^\dagger$ is the eigendecomposition of the Hermitian matrix of $\hat J_y$. At what degree does the formula lose six digits? All digits?

(b) Explain the failure. Why does the eigendecomposition not suffer from it, and what are its eigenvalues without computing anything?

(c) A global gravity model to degree 2190 or a seismic tomography model to degree 40 must sometimes be rotated. Estimate the cost of the eigendecomposition approach as a function of maximum degree $L$, and describe one strategy that reduces it, using the factorisation (7.3) and a fixed rotation by $\pi/2$.
