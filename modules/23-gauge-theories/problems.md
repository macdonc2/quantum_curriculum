# Module 23: Problems

Natural units $\hbar=c=1$ throughout unless a problem says otherwise. Equation numbers refer to the [README](README.md). Difficulty: ★ direct application, ★★ multi-step, ★★★ research-flavoured or computational.

### Problem 1 ★ — Schwinger–Dyson equations in zero dimensions

Take the zero-dimensional Euclidean "field theory" $Z=\int_{-\infty}^{\infty}\frac{d\phi}{\sqrt{2\pi}}\,e^{-S(\phi)}$ with $S=\tfrac12\phi^2+\tfrac{\lambda}{24}\phi^4$, where $\phi$ is a real variable and $\lambda\ge0$ a dimensionless coupling. Write $\langle\phi^n\rangle$ for the normalised moments.

(a) Derive the Schwinger–Dyson equations (2.4) from $\int d\phi\,\frac{d}{d\phi}\big(\phi^ne^{-S}\big)=0$.

(b) Using only (2.4) and the Gaussian values $\langle\phi^{2k}\rangle_0=(2k-1)!!$, find $\langle\phi^2\rangle$ to order $\lambda^2$ and $\langle\phi^4\rangle$ to order $\lambda$, and check $\langle\phi^2\rangle$ against direct quadrature at $\lambda=0.1$.

(c) Identify the Feynman diagram responsible for the $O(\lambda)$ term and check its symmetry factor.

Give $\langle\phi^2\rangle$ and $\langle\phi^4\rangle$ as polynomials in $\lambda$.

### Problem 2 ★ — Grassmann integrals by hand

Let $\theta_1,\theta_2,\bar\theta_1,\bar\theta_2$ be Grassmann generators with the conventions (3.1), and let $A$ be a $2\times2$ complex matrix with entries $A_{ij}$.

(a) Expand $e^{-\bar\theta A\theta}$ and show explicitly that $\int d\bar\theta_1d\theta_1\,d\bar\theta_2d\theta_2\,e^{-\bar\theta A\theta}=\det A$.

(b) For $n$ real generators and an invertible $n\times n$ matrix $M$, show that if $\theta'_i=M_{ij}\theta_j$ then $d^n\theta'=(\det M)^{-1}d^n\theta$, where $d^n\theta=d\theta_n\cdots d\theta_1$ and $\int d^n\theta\,\theta_1\cdots\theta_n=1$.

(c) For four real generators and an antisymmetric $4\times4$ matrix $M$, show that $\int d^4\theta\,e^{\frac12\theta^TM\theta}=M_{12}M_{34}-M_{13}M_{24}+M_{14}M_{23}$, and verify that its square is $\det M$.

The answer to each part is an algebraic identity.

### Problem 3 ★★ — The effective action and the full propagator

For the zero-dimensional theory of Problem 1, the effective action $\Gamma(\phi_c)$ is defined by (1.5) in its Euclidean form.

(a) Show that $\Gamma''(0)=1/\langle\phi^2\rangle$, where $\langle\phi^2\rangle$ is the exact two-point function at zero source (the one-variable version of "the second derivative of $\Gamma$ is the inverse full propagator").

(b) Evaluate the one-loop formula (1.6), $\Gamma\approx S+\tfrac12\ln S''(\phi_c)+\text{const}$, and find $\Gamma''(0)$ to $O(\lambda)$.

(c) Using the result of Problem 1, find the $O(\lambda^2)$ term of $\Gamma''(0)$, i.e. the "two-loop mass correction".

Give $\Gamma''(0)=1+c_1\lambda+c_2\lambda^2+O(\lambda^3)$ with numerical $c_1$ and $c_2$.

### Problem 4 ★★ — $SU(N)$ group theory, $b_0$ and the conformal window

The generators $T^a$ of $SU(N)$ in the fundamental representation satisfy (4.1). You may use the completeness (Fierz) relation $\sum_aT^a_{ij}T^a_{kl}=\tfrac12\left(\delta_{il}\delta_{kj}-\tfrac1N\delta_{ij}\delta_{kl}\right)$.

(a) Derive $C_F=(N^2-1)/2N$ and $C_A=N$.

(b) Write $b_0$ and $b_1$ of (6.4) for $SU(N)$ with $n_f$ Dirac quarks in the fundamental representation. For $SU(3)$, find the largest $n_f$ for asymptotic freedom and the smallest $n_f$ at which $b_1<0$.

(c) When $b_0>0$ and $b_1<0$, the two-loop beta function has a zero (the Banks–Zaks fixed point). Find $\alpha_s^*$ for $SU(3)$ with $n_f=16$ and with $n_f=12$, and say whether two-loop perturbation theory can be trusted in each case.

Give $\alpha_s^*$ to two significant figures.

### Problem 5 ★★ — Faddeev–Popov in two dimensions, and a Gribov copy

Consider the ordinary integral $I=\int_{\mathbb R^2}d^2x\,f(\lvert\mathbf x\rvert)$ for a rapidly decreasing function $f$. Rotations $\mathbf x\to R(\alpha)\mathbf x$ play the role of gauge transformations, and the "gauge orbits" are circles.

(a) Choose the gauge condition $G(\mathbf x)=x_2=0$. Insert $1=\Delta_{\text{FP}}(\mathbf x)\int_0^{2\pi}d\alpha\,\delta\big(G(R(\alpha)\mathbf x)\big)$ and compute $\Delta_{\text{FP}}$.

(b) Notice that each orbit crosses $x_2=0$ twice. Show how this "Gribov copy" changes the identity, and derive $I=\pi\int_{-\infty}^{\infty}dx_1\,\lvert x_1\rvert\,f(\lvert x_1\rvert)$. Check it for $f=e^{-r^2}$.

(c) In one paragraph, explain what corresponds to the factor $\int d\alpha$, to $\Delta_{\text{FP}}$ and to the Gribov copy in Yang–Mills theory.

### Problem 6 ★ — Running of $\alpha_s$ with real numbers

Use $\alpha_s(M_Z)=0.1180\pm0.0009$, $M_Z=91.188$ GeV, $m_\tau=1.777$ GeV, and the one-loop solution (6.5).

(a) Compute $\alpha_s$ at 10 GeV and at 1 TeV with $n_f=5$, and compare with the four-loop values 0.1782 and 0.0868 from script 02.

(b) Show that at one loop the relative uncertainty propagates as $\delta\alpha_s(\mu)/\alpha_s(\mu)=[\alpha_s(\mu)/\alpha_s(\mu_0)]\,\delta\alpha_s(\mu_0)/\alpha_s(\mu_0)$, and evaluate it at $m_\tau$ taking $\alpha_s(m_\tau)=0.32$.

(c) Taking $\alpha_s(m_\tau)=0.32$ with $n_f=3$, find the one-loop $\Lambda$. At what scale would the one-loop coupling reach 1?

Give couplings to three significant figures and scales in MeV.

### Problem 7 ★★★ — $\alpha_s$ from hadronic $\tau$ decays (computational)

The ratio $R_\tau=\Gamma(\tau\to\nu_\tau+\text{hadrons})/\Gamma(\tau\to\nu_\tau e\bar\nu_e)$ is predicted to be

$$
R_\tau=N_c\left(\lvert V_{ud}\rvert^2+\lvert V_{us}\rvert^2\right)S_{\text{EW}}\left[1+a+5.2023\,a^2+26.366\,a^3+127.08\,a^4+\dots\right],\qquad a=\alpha_s(m_\tau)/\pi,
$$

in fixed-order perturbation theory, neglecting quark masses and non-perturbative corrections (which are below 1%). Use $\lvert V_{ud}\rvert=0.97373$, $\lvert V_{us}\rvert=0.2243$, $S_{\text{EW}}=1.0201$, and the measured branching fractions $B(\tau\to e\nu\bar\nu)=17.82\%$ and $B(\tau\to\mu\nu\bar\nu)=17.39\%$.

(a) Compute the measured $R_\tau$ from the branching fractions, assuming everything else is hadronic.

(b) Solve for $\alpha_s(m_\tau)$ with the series truncated after the first, second, third and fourth terms.

(c) Using the functions of `code/02_running_coupling.py`, evolve each value to $M_Z$ and compare with the world average $0.1180\pm0.0009$.

(d) Comment on what the spread among truncations says about the "theory uncertainty" of this determination.

Give a table of $\alpha_s(m_\tau)$ and $\alpha_s(M_Z)$ by truncation order.

### Problem 8 ★★ — Two photons from the anomaly: $\pi^0$ and $\eta$

(a) Starting from the anomaly (9.1) for a single Dirac fermion of charge $Qe$, show that the divergence of the axial current $\bar q\gamma^\mu\gamma^5\tfrac{\lambda}{2}q$, for a flavour matrix $\lambda$ acting on $(u,d,s)$, has electromagnetic anomaly coefficient $N_c\operatorname{Tr}(\tfrac{\lambda}{2}Q^2)$, where $Q=\operatorname{diag}(\tfrac23,-\tfrac13,-\tfrac13)$.

(b) For $\pi^0$ ($\lambda=\tau^3$ in the $u,d$ block) reproduce $\Gamma(\pi^0\to\gamma\gamma)=7.76$ eV with $f_\pi=92.21$ MeV and $m_{\pi^0}=134.977$ MeV.

(c) For a pure octet $\eta_8$ ($\lambda_8=\operatorname{diag}(1,1,-2)/\sqrt3$) with decay constant $f_\pi$ and mass $m_\eta=547.862$ MeV, predict $\Gamma(\eta\to\gamma\gamma)$.

(d) The physical $\eta$ is $\cos\theta\,\eta_8-\sin\theta\,\eta_1$ with $\theta\approx-20^\circ$, where $\eta_1$ has $\lambda_0=\sqrt{2/3}\,\mathbb 1$. With all decay constants equal to $f_\pi$, recompute the width and compare with the measured $\Gamma(\eta)\times B(\eta\to\gamma\gamma)=1.31\ \text{keV}\times39.4\%$. Discuss what the comparison tests.

Give widths in eV.

### Problem 9 ★★ — How far is real lattice QCD from strong coupling?

For pure $SU(3)$ gauge theory with the Wilson action (7.4), the Sommer scale $r_0\approx0.50$ fm has been measured in lattice units as approximately $r_0/a=2.92$, 5.37 and 7.38 at $\beta=5.7$, 6.0 and 6.2 (Necco and Sommer, Nucl. Phys. B 622, 328 (2002)). Take $\sqrt\sigma=0.44$ GeV.

(a) Derive the leading strong-coupling string tension $\sigma a^2=-\ln(\beta/18)$ from (7.5).

(b) Compute $a$ in fm and the "measured" $\sigma a^2$ at the three couplings, and compare with (a).

(c) Using two-loop asymptotic scaling, $a\Lambda_L=(b_0g^2/16\pi^2)^{-b_1/2b_0^2}\exp[-8\pi^2/(b_0g^2)]$ with $g^2=6/\beta$, $b_0=11$, $b_1=102$, predict $a(6.0)/a(6.2)$ and compare with the measured ratio.

(d) What do (b) and (c) tell you about where present-day simulations sit?

### Problem 10 ★★★ — Locating the 3D $Z_2$ transition by finite-size scaling (computational)

Extend the $Z_2$ part of `code/04_lattice_gauge_monte_carlo.py`.

(a) Measure the plaquette susceptibility $\chi_P=N_P\left(\langle P^2\rangle-\langle P\rangle^2\right)$, where $P$ is the plaquette averaged over one configuration and $N_P=3L^3$ the number of plaquettes, for $\beta$ from 0.68 to 0.84 on lattices with $L=6$, 8 and 12.

(b) Find the position $\beta_{\text{pk}}(L)$ and height of the peak for each $L$, and compare with $\beta_c=0.7614$.

(c) The transition is in the 3D Ising universality class, with $\nu\approx0.630$ and $\alpha\approx0.110$. How should $\beta_{\text{pk}}(L)-\beta_c$ and the peak height scale with $L$? Are your data consistent?

Report run times, a table of $\beta_{\text{pk}}$ and peak heights, and your error estimates.

### Problem 11 ★★ — Explain and criticise

Each statement below is wrong or misleading. In a short paragraph each, say what is wrong and what the correct statement is.

(a) "Lattice gauge theory proves confinement: at strong coupling the Wilson loop has an area law for any gauge group."

(b) "In full QCD with light quarks, large Wilson loops obey a perimeter law, so QCD does not confine."

(c) "Ghosts are an artefact of covariant gauges and can be ignored when computing physical cross sections at one loop."

(d) "The axial anomaly is an ambiguity of the regulator; with a cleverer regulator both the vector and axial currents could be conserved."

(e) "$\Lambda_{\text{QCD}}$ is about 200 MeV; it is the scale at which $\alpha_s$ becomes infinite."

### Problem 12 ★★ — Chiral anomaly in a Weyl semimetal (real system, SI units)

In a Weyl semimetal the low-energy electrons near a pair of Weyl nodes behave as a right-handed and a left-handed massless fermion with Fermi velocity $v_F$.

(a) Repeat the Landau-level argument of Section 9.1 with $\hbar$ restored and the speed of light replaced by $v_F$, and show that the chiral charge density $n_5=n_R-n_L$ is pumped at rate $\dot n_5=e^2\mathbf E\cdot\mathbf B/(2\pi^2\hbar^2)$ (SI), independent of $v_F$.

(b) Evaluate $\dot n_5$ for $E=1$ V/m parallel to $B=1$ T.

(c) If inter-node scattering relaxes $n_5$ with time $\tau_v=1$ ns, what steady-state $n_5$ results? Compare with a typical carrier density of $10^{23}$–$10^{24}\ \text{m}^{-3}$.

(d) Do the same argument in one space dimension (the Schwinger model) to show $\partial_\mu j^{\mu5}=eE/\pi$ in natural units.

### Problem 13 ★★ — The $\theta$ angle on a ring

A particle of moment of inertia $I$ moves on a circle (angle $\varphi$) threaded by a magnetic flux, so that $H=\frac{1}{2I}\left(p_\varphi-\frac{\theta}{2\pi}\right)^2$ with $\hbar=1$.

(a) Find the spectrum and show that physics depends on $\theta$ only modulo $2\pi$.

(b) Write the Euclidean Lagrangian and show that the flux adds a term $-\frac{i\theta}{2\pi}\dot\varphi$, whose integral over a closed Euclidean path is $-i\theta Q$ with $Q$ the winding number. Compare with (10.2).

(c) Find the ground-state energy $E_0(\theta)$ for $\lvert\theta\rvert\le\pi$ and the "topological susceptibility" $\chi=E_0''(0)$. What happens at $\theta=\pi$?

(d) Compute the Euclidean partition function at temperature $1/\beta_E$ as a sum over winding sectors using Poisson resummation, and recover $E_0(\theta)$ as $\beta_E\to\infty$.
