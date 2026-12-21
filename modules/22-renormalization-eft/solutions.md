# Module 22 solutions: Renormalisation and effective field theory

Every numerical value below was computed in Python (numpy, scipy, sympy) with the inputs stated in the problem.

---

### Problem 1 ★ Power counting by dimensional analysis

From (1.1): $[\phi] = (d-2)/2$, $[\psi] = (d-1)/2$, $[\partial] = 1$, and $[F_{\mu\nu}] = [\partial A] = d/2$. From (1.2), $[g] = d-\Delta$.

| Operator | $\Delta(d)$ | $[g](d)$ | $d=4$ | $d=3$ | $d_m$ |
|---|---|---|---|---|---|
| (a) $\phi^6$ | $3(d-2)$ | $6-2d$ | $-2$: irrelevant | $0$: marginal | 3 |
| (b) $\phi\bar\psi\psi$ | $\tfrac{d-2}{2}+(d-1) = \tfrac{3d-4}{2}$ | $\tfrac{4-d}{2}$ | $0$: marginal | $+\tfrac12$: relevant | 4 |
| (c) $(\bar\psi\psi)^2$ | $2(d-1)$ | $2-d$ | $-2$: irrelevant | $-1$: irrelevant | 2 |
| (d) $\phi^2(\partial\phi)^2$ | $4\cdot\tfrac{d-2}{2}+2 = 2d-2$ | $2-d$ | $-2$: irrelevant | $-1$: irrelevant | 2 |
| (e) $(F_{\mu\nu}F^{\mu\nu})^2$ | $2d$ | $-d$ | $-4$: irrelevant | $-3$: irrelevant | 0 |

Comments. (a) $\phi^6$ is marginal in $d=3$, which is why tricritical points (where the $\phi^4$ coefficient is also tuned to zero) have mean-field exponents with logarithmic corrections in three dimensions. (b) The Yukawa coupling is renormalisable in four dimensions, as used in the Standard Model. (c) Four-fermion interactions are renormalisable only in $d=2$ (Gross–Neveu, Thirring models). In $d=4$ the coupling has dimension $-2$, as $G_F$ does. (d) The same counting applies to the nonlinear sigma model, renormalisable in $d=2$; chiral perturbation theory in $d=4$ is its non-renormalisable cousin. (e) In $d=4$ the coefficient has dimension $-4$, so it must be $\propto 1/m_e^4$, exactly as in the Euler–Heisenberg Lagrangian (6.5).

---

### Problem 2 ★ Exponents from scaling dimensions: the 3D Ising class

Use (3.3): $\nu = 1/y_t$, $\alpha = 2-d/y_t$, $\beta = (d-y_h)/y_t$, $\gamma = (2y_h-d)/y_t$, $\delta = y_h/(d-y_h)$, $\eta = d+2-2y_h$.

**(a) 2D Ising.** $y_h = 2-\tfrac18 = \tfrac{15}{8}$ and $y_t = 2-1 = 1$. Then $\nu = 1$, $\alpha = 0$, $\beta = \tfrac18$, $\gamma = \tfrac{15}{4}-2 = \tfrac74$, $\delta = \tfrac{15/8}{1/8} = 15$, $\eta = 4-\tfrac{15}{4} = \tfrac14$. These are Onsager's and Yang's exact values. The general relation $\eta = 2\Delta_\sigma - d + 2$ follows from $\langle\sigma(0)\sigma(r)\rangle\propto r^{-2\Delta_\sigma}$.

**(b) 3D Ising.** $y_h = 3-0.5181489 = 2.4818511$ and $y_t = 3-1.412625 = 1.587375$. Then

| $\nu$ | $\eta$ | $\alpha$ | $\beta$ | $\gamma$ | $\delta$ |
|---|---|---|---|---|---|
| 0.6300 | 0.03630 | 0.1101 | 0.3264 | 1.237 | 4.790 |

(more digits: $\nu = 0.629971$, $\eta = 0.0362978$, $\alpha = 0.110087$, $\beta = 0.326419$, $\gamma = 1.237075$, $\delta = 4.78984$).

Checks: Rushbrooke, $\alpha+2\beta+\gamma = 0.110087+0.652837+1.237075 = 2.000000$. Widom, $\beta(\delta-1) = 0.326419\times3.78984 = 1.237075 = \gamma$. Fisher, $\nu(2-\eta) = 0.629971\times1.963702 = 1.237075 = \gamma$. All three hold identically, because (3.3) expresses six exponents through two numbers.

---

### Problem 3 ★★ Decimation of the Ising chain in a field

**(a)** The terms involving the decimated spin $s_2$ come from the bonds $(1,2)$ and $(2,3)$: $Ks_2(s_1+s_3) + hs_2 + \tfrac h2(s_1+s_3)$. Summing over $s_2$ gives $e^{h(s_1+s_3)/2}\,2\cosh[K(s_1+s_3)+h]$. This must equal $A\exp[K's_1s_3+\tfrac{h'}{2}(s_1+s_3)]$ for all four values of $(s_1,s_3)$:

- $s_1=s_3=+1$: $e^{h}\,2\cosh(2K+h) = Ae^{K'+h'}$;
- $s_1=s_3=-1$: $e^{-h}\,2\cosh(2K-h) = Ae^{K'-h'}$;
- $s_1=-s_3$: $2\cosh h = Ae^{-K'}$.

The ratio of the first two equations gives $e^{2h'} = e^{2h}\cosh(2K+h)/\cosh(2K-h)$, which is the stated $h'$. The product of the first two divided by the square of the third gives $e^{4K'} = \cosh(2K+h)\cosh(2K-h)/\cosh^2h$, which is the stated $K'$. With $h=0$ these reduce to (2.4).

**(b)** At $h=0$ the logarithm in $h'$ vanishes, so $h'=0$: the symmetric subspace is invariant, as $\mathbb{Z}_2$ symmetry requires. On it the flow is $K' = \tfrac12\ln\cosh2K$, whose fixed points are $K^*=0$ (stable: every finite $K$ flows there) and $K^*=\infty$ (unstable).

**(c)** For large $K$, $\cosh(2K\pm h)\approx\tfrac12e^{2K\pm h}$, so $\ln[\cosh(2K+h)/\cosh(2K-h)]\to 2h$ and $h' = 2h$. The eigenvalue is $b^{y_h} = 2 = b^1$, so $y_h = 1 = d$. An eigenvalue equal to $d$ signals a *discontinuity* fixed point (Nienhuis and Nauenberg): the magnetisation jumps discontinuously as $h$ crosses zero, as at a first-order transition. At $T=0$ the chain is fully ordered, and an infinitesimal field selects the sign of a magnetisation of size 1. The free energy then contains a term $\propto\lvert h\rvert^{d/y_h} = \lvert h\rvert$, a jump in $\partial f/\partial h$.

**(d)** At $h=0$, $e^{4K'} = \cosh^22K$, so $e^{-2K'} = 1/\cosh2K = 2e^{-2K}/(1+e^{-4K})\approx 2e^{-2K}$. In the variable $w = e^{-2K}$ the map is $w' = 2w$, which gives $y_t = \ln2/\ln2 = 1$, so "$\nu$" $=1$ in this variable. Since the exact correlation length is $\xi = -1/\ln\tanh K\approx \tfrac12e^{2K}$ at large $K$, we get $\xi\propto w^{-1} = w^{-\nu}$. The low-temperature "critical behaviour" at $T=0$ is an essential singularity in $T$ that becomes a power law in $e^{-2J/T}$.

---

### Problem 4 ★★ The O($n$) Wilson–Fisher fixed point

**(a)** Setting $d\bar u/dl = 0$ with $\bar u\neq0$: $\bar u^* = \frac{6\epsilon}{n+8}(1+\bar r^*)^2$. Setting $d\bar r/dl = 0$: $2\bar r^*(1+\bar r^*) + \frac{n+2}{6}\bar u^* = 0$, so $2\bar r^* + \frac{n+2}{n+8}\epsilon(1+\bar r^*) = 0$ and

$$
\bar r^* = -\frac{(n+2)\epsilon}{2(n+8)+(n+2)\epsilon} = -\frac{n+2}{2(n+8)}\epsilon + O(\epsilon^2),\qquad \bar u^* = \frac{6\epsilon}{n+8}+O(\epsilon^2).
$$

Linearising, $\partial(d\bar r/dl)/\partial\bar r = 2 - \frac{n+2}{6}\frac{\bar u^*}{(1+\bar r^*)^2} = 2-\frac{n+2}{n+8}\epsilon$. The off-diagonal element $\partial(d\bar u/dl)/\partial\bar r = \frac{n+8}{3}\bar u^{*2}/(1+\bar r^*)^3 = O(\epsilon^2)$, so to $O(\epsilon)$ the matrix is triangular and $y_t = 2-\frac{n+2}{n+8}\epsilon$. Hence

$$
\nu = \frac{1}{y_t} = \frac12 + \frac{n+2}{4(n+8)}\epsilon + O(\epsilon^2).
$$

The other eigenvalue is $\epsilon - 2\frac{n+8}{6}\bar u^* = -\epsilon$: $u$ is irrelevant at the fixed point for every $n$, at this order.

**(b)** As $n\to\infty$, $\frac{n+2}{4(n+8)}\to\frac14$, so $\nu\to\frac12+\frac\epsilon4$. The exact $\nu = 1/(d-2) = 1/(2-\epsilon) = \frac12(1+\frac\epsilon2+\dots) = \frac12+\frac\epsilon4+O(\epsilon^2)$. They agree.

**(c)** With $\epsilon = 1$ and (4.7):

| $n$ | $O(\epsilon)$ | $O(\epsilon^2)$ | best value |
|---|---|---|---|
| 1 | 0.5833 | 0.6265 | 0.6300 |
| 2 | 0.6000 | 0.6550 | 0.6718 |
| 3 | 0.6136 | 0.6784 | 0.7116 |

For example, for $n=2$ the second-order coefficient is $4\times(4+46+60)/(8\times1000) = 0.0550$. The series improves at second order in each case but undershoots more as $n$ grows. Resummation of the five- and six-loop series closes the gap.

**(d)** For $n=-2$, $n+2=0$, so the $O(\epsilon)$ and $O(\epsilon^2)$ terms of $\nu$ vanish and $\eta = 0$: the exponents are Gaussian, $\nu = \tfrac12$, $\eta = 0$. This is not an accident of low order. The $n\to-2$ limit of the O($n$) model has Gaussian exponents to all orders (Balian and Toulouse 1973), because closed loops carry a factor $n$, and the combinations entering the propagator and the $\phi^2$ vertex cancel when $n=-2$. It is a useful check on any calculation.

---

### Problem 5 ★★ How far could the Higgs self-coupling alone run?

**(a)** $\lambda = m_H^2/(2v^2) = 125.2^2/(2\times246.22^2) = 0.1293$.

**(b)** With $16\pi^2\,d\lambda/d\ln\mu = 24\lambda^2$, the solution is $\lambda(\mu) = \lambda_0/[1-\frac{24\lambda_0}{16\pi^2}\ln(\mu/m_H)]$, with $\frac{24\lambda_0}{16\pi^2} = 0.01965$:

| $\mu$ | $\ln(\mu/m_H)$ | $\lambda(\mu)$ |
|---|---|---|
| 1 TeV | 2.078 | 0.1348 |
| 10 TeV | 4.380 | 0.1415 |
| $10^{10}$ GeV | 18.20 | 0.2012 |

The pole is at $\ln(\mu/m_H) = 16\pi^2/(24\lambda_0) = 50.9$, so $\mu_L = 125.2\,e^{50.9}\ \text{GeV} = 1.6\times10^{24}$ GeV. This is above the Planck mass, so the pure-scalar Landau pole is not a practical problem.

**(c)** $y_t = \sqrt2\times172.57/246.22 = 0.991$. Then $24\lambda^2 = 0.401$ and $6y_t^4 = 5.79$. The top-quark term dominates by a factor of 14, and $\beta_\lambda = (0.401-5.79)/(16\pi^2) = -0.034$ at $\mu\approx m_t$. Fermion loops enter $\beta_\lambda$ with negative sign, because a fermion loop carries a factor $-1$. So $\lambda$ *decreases* with energy, and it would continue to do so until $y_t$ itself has run down (QCD makes $y_t$ decrease at high energy) and the gauge terms compensate. The full calculation finds $\lambda$ turning slightly negative around $10^{10}$–$10^{11}$ GeV and staying small up to the Planck scale. The electroweak vacuum is then metastable, with a lifetime vastly longer than the age of the Universe for the measured $m_t$ and $m_H$. The physics point is that the Higgs quartic is far from any Landau pole, and its fate is decided by the top Yukawa.

---

### Problem 6 ★ The fine-structure constant at 1 GeV

Computing the integral (5.9) numerically at $Q^2 = 1\ \text{GeV}^2$:

| lepton | $\Pi$ exact | leading log | Uehling $\alpha Q^2/15\pi m^2$ |
|---|---|---|---|
| $e$ ($Q/m = 1957$) | 0.010446 | 0.010446 | 593 (meaningless) |
| $\mu$ ($Q/m = 9.46$) | 0.002239 | 0.002190 | 0.0139 |
| $\tau$ ($Q/m = 0.563$) | $4.75\times10^{-5}$ | $-0.00218$ (wrong sign) | $4.90\times10^{-5}$ |

The total is $\Pi = 0.012733$, so $1/\alpha_{\rm eff}(1\ \text{GeV}) = 137.036\times(1-0.012733) = 135.29$ (leptons only; hadrons lower this further).

Interpretation. The electron is in the deep logarithmic regime, and the leading-log formula with the $-5/3$ constant is exact to $10^{-7}$. The muon, at $Q\approx10m$, is in the crossover: the leading log is 2 % low, and the Uehling form is useless. The tau is heavier than $Q$ and nearly decoupled. The Uehling term is accurate to 3 %, while the logarithm gives a negative contribution, which is unphysical. This is the Appelquist–Carazzone pattern of Figure 5(a). Below its mass, a particle's effect is power-suppressed, not logarithmic.

---

### Problem 7 ★★ $\alpha_s$ from the $Z$ pole to the $\tau$ mass

One-loop running between scales: $\alpha_s(\mu_2) = \alpha_s(\mu_1)/[1+\alpha_s(\mu_1)\frac{b_0}{2\pi}\ln(\mu_2/\mu_1)]$, with $b_0 = 23/3$, $25/3$ and $9$ for $n_f = 5,4,3$.

**(a)** $\alpha_s(m_b) = 0.1180/[1+0.1180\times1.2202\times\ln(4.18/91.1876)] = 0.1180/[1-0.4442] = 0.2122$. With $n_f=4$: $\alpha_s(m_\tau) = 0.2122/[1+0.2122\times1.3263\times\ln(1.777/4.18)] = 0.279$, and $\alpha_s(m_c) = 0.319$.

**(b)** $\Lambda^{(n_f)} = \mu\exp[-2\pi/(b_0\alpha_s(\mu))]$ in each range:

- $\Lambda^{(5)} = 91.19\,e^{-6.945}$ GeV $= 87.8$ MeV;
- $\Lambda^{(4)} = 4.18\exp[-2\pi/(\tfrac{25}{3}\times0.2122)]$ GeV $= 119.6$ MeV;
- $\Lambda^{(3)} = 1.27\exp[-2\pi/(9\times0.3192)]$ GeV $= 142.5$ MeV.

They differ because $\Lambda$ is defined separately in each effective theory. Requiring $\alpha_s$ to be continuous at a threshold, while $b_0$ jumps, forces $\Lambda$ to jump. This is matching in the sense of section 6.2. Each $\Lambda^{(n_f)}$ is RG-invariant only within its own EFT.

**(c)** $\alpha_s = 1$ when $\ln(\mu/\Lambda^{(3)}) = 2\pi/9$, so $\mu = 0.1425\times e^{0.698}$ GeV $= 0.286$ GeV. This is between the pion mass (0.14 GeV) and the $\rho$ (0.775 GeV) and proton (0.938 GeV) masses. At this scale perturbation theory is meaningless, and the hadron masses come out at a few times $\Lambda$, as dimensional transmutation implies. Perturbative QCD does not apply to the hadron spectrum. Lattice QCD or EFTs such as chiral perturbation theory are needed.

**(d)** One loop gives 0.279 and two loops 0.313, a 12 % difference. At $\alpha_s\approx0.3$ each order brings corrections of order $\alpha_s/\pi\approx10\%$, multiplied by growing coefficients. The $\tau$ hadronic width is still one of the most precise determinations of $\alpha_s$, but only because it is computed to four loops ($O(\alpha_s^4)$), and the residual dispute over how to resum the series ("fixed-order" versus "contour-improved") is a dominant uncertainty. At 1.8 GeV perturbative QCD works, but only just.

---

### Problem 8 ★ The $\tau$ lifetime from Fermi theory

**(a)** The partial width scales as $m^5$, so $\Gamma(\tau\to e\nu\bar\nu) = \Gamma_\mu(m_\tau/m_\mu)^5$ (the $e$-mass phase-space factor is 1 to $10^{-7}$ for the $\tau$). Then $\tau_\tau = \mathcal{B}_e/\Gamma(\tau\to e\nu\bar\nu) = \tau_\mu\,(m_\mu/m_\tau)^5\,\mathcal{B}_e$:

$$
\tau_\tau = 2.1969811\times10^{-6}\ \text{s}\times\left(\frac{105.658}{1776.86}\right)^5\times0.1782 = 291.1\times10^{-15}\ \text{s},
$$

compared with $290.3\times10^{-15}$ s measured: agreement to 0.3 %, within the uncertainty of $\mathcal{B}_e$ (about 0.2 %). This tests the universality of the $W$ couplings to $e$, $\mu$ and $\tau$ at the per-mille level.

**(b)** With $x = m_\mu^2/m_\tau^2 = 3.536\times10^{-3}$, $F(x) = 1-8x+8x^3-x^4-12x^2\ln x = 0.9726$. The prediction is $\mathcal{B}_\mu/\mathcal{B}_e = 0.9726$, and the measurement is $0.1739/0.1782 = 0.9759$, which agrees within the roughly 0.5 % uncertainty of the ratio.

**(c)** In $\tau$ decay $q^2\le m_\tau^2$, so the dimension-8 corrections are of relative order $m_\tau^2/m_W^2 = (1.777/80.37)^2 = 4.9\times10^{-4}$. For the rate the $W$-propagator correction is $1+\frac35m_\tau^2/m_W^2$, which is $+2.9\times10^{-4}$. That is below the present precision of $\mathcal{B}_e$. For muon decay the same correction is $1.0\times10^{-6}$, and it is included in the $10^{-7}$ extraction of $G_F$.

---

### Problem 9 ★★ Strong-field QED with lasers

**(a)** $I = 10^{23}\ \text{W/cm}^2 = 10^{27}\ \text{W/m}^2$, so $E = \sqrt{2I/(c\varepsilon_0)} = 8.7\times10^{14}$ V/m. The magnetic field is $E/c = 2.9\times10^6$ T. With $E_c = 1.32\times10^{18}$ V/m, $E/E_c = 6.6\times10^{-4}$.

**(b)** $\pi E_c/E = \pi/(6.56\times10^{-4}) = 4.8\times10^3$, so $\exp(-\pi E_c/E)\approx10^{-2080}$. Vacuum pair production by the laser field alone is unobservable at this intensity. It would need intensities near $10^{29}\ \text{W/cm}^2$, unless the field is boosted by colliding the laser with a relativistic electron beam. In the electron's rest frame the field is enhanced by its Lorentz factor; this was the strategy of SLAC E144 in the 1990s, and of planned experiments such as LUXE.

**(c)** The Euler–Heisenberg Lagrangian requires (i) slowly varying fields, $\omega\ll m_e$. Optical photons have $\omega\approx1.5$ eV against 511 keV, so the ratio is $3\times10^{-6}$. ✓ It also requires (ii) weak fields, $E\ll E_c$ and $B\ll B_c$, here $\sim10^{-3}$. ✓ Both hold. The induced index change is of order $\frac{\alpha}{45\pi}(E/E_c)^2\times(\text{a number between 4 and 14 depending on geometry and polarisation})$. That is $5.2\times10^{-5}\times4.3\times10^{-7}\times O(10)\sim10^{-10}$. This is far larger than the PVLAS $10^{-23}$ but confined to a micron-sized focus for femtoseconds. Detecting it is the aim of proposed laser-based vacuum-birefringence experiments, such as the HIBEF proposal at the European XFEL.

---

### Problem 10 ★★★ Computational: O($n$) flows and an irrelevant $\phi^6$ coupling

**(a)** Code (add to script 02):

```python
def flow_n(l, y, eps, n):
    r, u = y
    return [2*r + (n + 2)/6*u/(1 + r), eps*u - (n + 8)/6*u**2/(1 + r)**2]

def fixed_point_n(eps, n):
    rs, us = fsolve(lambda y: flow_n(0, y, eps, n), [-(n+2)*eps/(2*(n+8)), 6*eps/(n+8)], xtol=1e-12)
    h = 1e-7
    J = np.zeros((2, 2))
    for j in range(2):
        d = np.zeros(2); d[j] = h
        J[:, j] = (np.array(flow_n(0, [rs, us] + d, eps, n)) - np.array(flow_n(0, [rs, us] - d, eps, n)))/(2*h)
    return rs, us, np.sort(np.linalg.eigvals(J).real)[::-1]
```

Results at $\epsilon = 1$:

| $n$ | $\bar r^*$ | $\bar u^*$ | $\nu$ (truncated flow) | $\nu$ at $O(\epsilon)$ | $\nu$ at $O(\epsilon^2)$ | $y_u$ |
|---|---|---|---|---|---|---|
| 1 | $-0.1429$ | 0.4898 | 0.527 | 0.583 | 0.627 | $-1.23$ |
| 2 | $-0.1667$ | 0.4167 | 0.532 | 0.600 | 0.655 | $-1.28$ |
| 3 | $-0.1852$ | 0.3621 | 0.537 | 0.614 | 0.678 | $-1.32$ |
| 10 | $-0.2500$ | 0.1875 | 0.553 | 0.667 | 0.767 | $-1.47$ |
| 100 | $-0.3208$ | 0.0256 | 0.573 | 0.736 | 0.861 | $-1.69$ |

The fixed-point coordinates match $\bar r^* = -(n+2)/(2(n+8)+(n+2))$ and $\bar u^* = \frac{6}{n+8}(1+\bar r^*)^2$ exactly (for $n=3$, $\bar r^* = -5/27$). The figure should show $\nu$ rising with $n$ towards $1/(d-2) = 1$ at $d=3$. The $O(\epsilon)$ line reaches only $0.75$ as $n\to\infty$, and the truncated flow less. This is a clear illustration that the one-loop flow is quantitatively unreliable at $\epsilon = 1$, even though it gets the qualitative trend right.

**(b)** For $n=3$, bisecting for the critical surface and fitting the exit time against $\ln t$ over $t = 10^{-4}$ to $10^{-7}$ gives:

- $\bar u_0 = 0.2$: $\bar r_c = -0.11920$, $\nu = 0.5368$;
- $\bar u_0 = 1.0$: $\bar r_c = -0.34446$, $\nu = 0.5367$;

compared with $1/y_t = 0.5368$ from the linearisation. The critical point moves a lot; the exponent does not.

**(c)** From (4.2) with $n=6$ fields and no derivatives, $y_6 = d-3(d-2) = 6-2d = -2+2\epsilon$. At $d = 4-\epsilon$ this is $-2+O(\epsilon)$, strongly negative. At the Wilson–Fisher point the one-loop correction to this eigenvalue is proportional to $\bar u^* = O(\epsilon)$, so for small $\epsilon$ the eigenvalue stays close to $-2$, and $\phi^6$ remains irrelevant. Even in $d=3$ the true eigenvalue is negative: the next $\mathbb{Z}_2$-even operator after $\varepsilon$ in the 3D Ising spectrum has $\Delta\approx3.83>3$, so $y\approx-0.83$. This is why the Landau–Ginzburg–Wilson action (4.1) can stop at $\phi^4$.

---

### Problem 11 ★★ Computational: cell renormalisation for square-lattice site percolation

**(a)** A $2\times2$ cell spans top to bottom if at least one column is fully occupied (the two spanning paths are the two columns). $P(\text{column}) = p^2$, so $p' = 1-(1-p^2)^2 = 2p^2-p^4$. Enumeration confirms the counts by number of occupied sites, $[0,0,2,4,1]$: $2p^2(1-p)^2+4p^3(1-p)+p^4 = 2p^2-p^4$. Fixed points satisfy $p^3-2p+1 = (p-1)(p^2+p-1) = 0$, so $p^* = (\sqrt5-1)/2 = 0.6180$. At the fixed point $\lambda = 4p^*-4p^{*3} = 4p^*(1-p^{*2}) = 4p^{*2} = 1.5279$, using $1-p^{*2} = p^*$. Then $\nu = \ln2/\ln1.5279 = 1.635$.

**(b)** Enumerating all configurations with a breadth-first search from the occupied sites of the top row:

| $n$ | spanning counts by number of occupied sites | $p^*$ | $\lambda$ | $\nu$ |
|---|---|---|---|---|
| 2 | 0,0,2,4,1 | 0.6180 | 1.528 | 1.635 |
| 3 | 0,0,0,3,22,59,67,36,9,1 | 0.6193 | 1.967 | 1.625 |
| 4 | (65 536 configurations) | 0.6194 | 2.370 | 1.607 |

**(c)** $\nu$ improves slowly towards $4/3$. $p^*$ does not move towards $p_c = 0.5927$ at all over this range. The reason is that the fixed-point condition $R_n(p) = p$ mixes two different things. One is the universal value of the spanning probability at criticality, which for a square cell is close to $\tfrac12$ as $n\to\infty$. The other is the non-universal threshold $p_c = 0.5927$. At $p = p_c$, $R_n(p_c)\approx 0.5 < p_c$, so the fixed point must lie above $p_c$ by $\Delta p\approx(p_c-\tfrac12)/R_n'(p_c)$. Since $R_n'\propto n^{1/\nu}$, the error decays only as $n^{-3/4}$; it is still about 0.03 at $n=4$. On the triangular lattice $p_c = \tfrac12$ by self-matching symmetry, and the spanning probability at $p_c$ is also $\tfrac12$, so even the three-site cell (9.3) has its fixed point exactly at $p_c$. The lesson generalises: a real-space RG works best when its truncation respects the symmetries of the problem, as the infinitesimal Migdal–Kadanoff scheme in section 2.3 respects self-duality.

---

### Problem 12 ★★★ Computational: the leading irrelevant correction to Backus averaging

**(a)** Code:

```python
import sympy as sp
w, h1, h2, v1, v2, Z1, Z2 = sp.symbols('omega h1 h2 v1 v2 Z1 Z2', positive=True)
rhs = sp.cos(w*h1/v1)*sp.cos(w*h2/v2) - (Z1/Z2 + Z2/Z1)/2*sp.sin(w*h1/v1)*sp.sin(w*h2/v2)
a2, a4 = sp.symbols('a2 a4')
X = a2*w**2 + a4*w**4                       # X = (K D)^2
eq = sp.expand(sp.series(1 - X/2 + X**2/24 - rhs, w, 0, 6).removeO())
sol = sp.solve([eq.coeff(w, 2), eq.coeff(w, 4)], [a2, a4], dict=True)[0]
Gamma = sp.factor(sol[a4]/(2*sol[a2]**2))
```

The result is $(KD)^2 = A_2\omega^2 + A_4\omega^4$ with

$$
A_2 = \frac{(Z_1h_1v_2+Z_2h_2v_1)(Z_1h_2v_1+Z_2h_1v_2)}{Z_1Z_2v_1^2v_2^2},\qquad
A_4 = \frac{h_1^2h_2^2(Z_1^2-Z_2^2)^2}{12Z_1^2Z_2^2v_1^2v_2^2}.
$$

With $Z_j = \rho_jv_j$ and $M_j = \rho_jv_j^2$, $A_2 = (\rho_1h_1+\rho_2h_2)(h_1/M_1+h_2/M_2) = D^2\langle\rho\rangle\langle1/M\rangle = D^2/V_B^2$, so the leading term is the Backus result $K = \omega/V_B$. Expanding $K = \sqrt{A_2}\,\omega(1+\frac{A_4}{2A_2}\omega^2)/D$ and writing $\omega^2 = (\omega D/V_B)^2/A_2$:

$$
\Gamma = \frac{A_4}{2A_2^2} = \frac{h_1^2h_2^2v_1^2v_2^2\,(Z_1^2-Z_2^2)^2}{24\,(Z_1h_1v_2+Z_2h_2v_1)^2\,(Z_1h_2v_1+Z_2h_1v_2)^2}.
$$

$\Gamma$ is dimensionless, since both numerator and denominator scale as $h^4v^4Z^4$.

**(b)** $\Gamma\propto(Z_1^2-Z_2^2)^2$ vanishes for matched impedances. Then the Rytov relation reduces to $\cos KD = \cos(\varphi_1+\varphi_2)$, so $K = \omega(h_1/v_1+h_2/v_2)/D$ exactly. There are no reflections at the interfaces, the wave is just delayed layer by layer, and the Backus and time-average velocities coincide. Dispersion in a layered medium comes entirely from interference between multiple reflections, which needs impedance contrast. It also vanishes if $h_1$ or $h_2$ is zero, a homogeneous medium.

**(c)** Shale: $v_1 = 2900$ m/s, $Z_1 = 7.105\times10^6$ Pa s/m. Sand: $v_2 = 3600$ m/s, $Z_2 = 7.920\times10^6$ Pa s/m. With $h_1 = h_2 = D/2$, $\Gamma = 1.198\times10^{-4}$, and $V_B = 3207.6$ m/s from $A_2$, identical to worked example 5. With $\omega D/V_B = 2\pi D/\lambda$:

| $\lambda/D$ | exact $K V_B/\omega - 1$ (Rytov) | series $\Gamma(2\pi D/\lambda)^2$ | script 03, qP, $p=0$ |
|---|---|---|---|
| 5 | $2.246\times10^{-4}$ | $1.891\times10^{-4}$ | $2.25\times10^{-4}$ |
| 10 | $4.922\times10^{-5}$ | $4.729\times10^{-5}$ | $4.92\times10^{-5}$ |
| 20 | $1.194\times10^{-5}$ | $1.182\times10^{-5}$ | $1.19\times10^{-5}$ |
| 40 | $2.963\times10^{-6}$ | $2.955\times10^{-6}$ | $2.96\times10^{-6}$ |

The series converges to the exact result as $(D/\lambda)^4$ (the ratio of the two columns minus one falls by a factor of 16 per doubling). The script's $4\times4$ propagator at normal incidence reproduces the scalar Rytov result.

**(d)** $K$ grows faster than linearly in $\omega$, so the phase velocity $\omega/K = V_B[1-\Gamma(\omega D/V_B)^2]$ *decreases* with frequency at long wavelength. Low frequencies travel faster, the reverse of normal dispersion in an absorbing medium. In Figure 4(b) the phase velocity across the random stack first dips below the Backus value, near $\lambda/h\sim30$–$100$, before scattering and then ray behaviour take over and it rises to the time average. The dip is this $\Gamma$ term. For the random stack the analogous correction is set by the correlation length of the layering rather than a period.

---

### Problem 13 ★★ Explain and criticise: is the seismogenic crust at a critical point?

**(a)** $N(\ge M_w)\propto10^{-bM_w}$ and $M_w = \frac23\log_{10}M_0 + \text{const}$, so $N(\ge M_0)\propto10^{-\frac{2b}{3}\log_{10}M_0} = M_0^{-2b/3}$. For $b=1$ the exponent is $2/3$; the probability density of $M_0$ falls as $M_0^{-5/3}$.

**(b)** Criticality in the sense of the README requires:

1. a *tuning parameter* whose approach to a critical value makes a correlation length diverge;
2. *several* power laws (order parameter, susceptibility, correlation function, cluster sizes) whose exponents satisfy scaling relations such as (3.3);
3. *data collapse*: observables at different distances from criticality, or system sizes, collapse onto universal scaling functions (Figure 2(d));
4. *universality*: exponents independent of microscopic details;
5. a scaling range of several decades, with finite-size effects understood.

From catalogues: magnitude–frequency (one exponent) is available, and aftershock decay and spatial clustering (fractal dimension of epicentres) give others. But no independent control parameter is measured, and there is no measured "correlation length" that can be shown to diverge. The scaling range is limited to about 2–3 decades in rupture length for a given fault system. Data collapse with a tuning variable is not available. Universality can be tested, and the test fails in its strict form (see below).

**(c)** A sample essay follows. Answers of similar substance should be marked as correct.

*The Gutenberg–Richter law is among the most robust facts in seismology, but a power law is not a critical point. Power-law distributions arise from many mechanisms that have nothing to do with a fixed point of a renormalisation group: a fault population with a fractal size distribution, superposition of exponential distributions with a broad range of scales, multiplicative growth processes, or the geometry of fracture networks. A critical point makes a much stronger set of predictions. It requires several exponents related by scaling laws, a correlation length that diverges as a control parameter approaches a critical value, and data collapse. None of these has been demonstrated for crustal seismicity. The "universal" $b\approx1$ is also not universal in the strict sense. Schorlemmer, Wiemer and Wyss (2005) showed that $b$ depends systematically on faulting style, being lower for thrust events and higher for normal faulting, and they interpreted it as a stress meter. In the RG picture, exponents do not depend on microscopic details such as stress regime. The variation is evidence either that seismicity is not controlled by a single fixed point or that what we measure is a non-universal crossover quantity.*

*Self-organised criticality offered a reason why the crust might sit at a critical point without tuning. Its simple sandpile and spring-block models do produce power laws. But the dissipative spring-block models that resemble faults (Olami–Feder–Christensen) appear to be only approximately critical, and whether they are truly scale-invariant remains debated. SOC is also hard to falsify with catalogues spanning a few decades of rupture size, which is exactly the range where finite-size and crossover effects dominate exponent fits.*

*The forecasting claim is the weakest part. Accelerating moment release was proposed as the signature of an approaching critical point (Bufe and Varnes 1993; Bowman et al. 1998). Its apparent successes were retrospective, with free choices of region size, time window and fitting function. Hardebeck, Felzer and Michael (2008) tested it with proper spatial and temporal null hypotheses, and found that the accelerations seen before large earthquakes are not statistically distinguishable from those seen at random times and places. No criticality-based precursor has succeeded in prospective tests, consistent with the broader assessment of Geller et al. (1997). The colleague's argument therefore runs together an empirical regularity (scale invariance of event sizes), a hypothesis about its cause (criticality), and an inference about predictability that would follow only if that hypothesis were true and the approach to the critical point observable. The evidence supports only the first.*

**(d)** The separation of universal from non-universal features, and the habit of asking which parameters survive coarse-graining, transfer well. Statistical seismology is built on a few scale-invariant laws (Gutenberg–Richter, Omori–Utsu, productivity scaling) with region-dependent parameters. The ETAS model is essentially an "effective theory" of seismicity at the scale of catalogues, with a handful of parameters fitted regionally, and it is used for operational aftershock forecasting. Coarse-graining also explains why $b$-values estimated over large regions are close to 1 even if local values vary. RG thinking is valuable here as a methodology for coarse-graining, even though the crust need not sit at a fixed point.

---

### Problem 14 ★★ Explain: naturalness, the cosmological constant and quantum gravity in numbers

**(a)** $H_0 = 67.4\ \text{km/s/Mpc} = 2.184\times10^{-18}\ \text{s}^{-1}$. Then $\rho_c = 3H_0^2/(8\pi G) = 8.53\times10^{-27}\ \text{kg/m}^3$, and $\rho_\Lambda c^2 = 0.685\,\rho_cc^2 = 5.25\times10^{-10}\ \text{J/m}^3$. In natural units, $\rho_\Lambda(\hbar c)^3 = 2.52\times10^{-11}\ \text{eV}^4$, so $\rho_\Lambda^{1/4} = 2.24$ meV.

**(b)** With $\rho_\Lambda = (2.240\times10^{-12}\ \text{GeV})^4 = 2.52\times10^{-47}\ \text{GeV}^4$:

| comparison | value (GeV$^4$) | ratio to $\rho_\Lambda$ |
|---|---|---|
| $m_e^4$ | $6.8\times10^{-14}$ | $2.7\times10^{33}$ |
| $\Lambda_{\rm QCD}^4$ | $1.6\times10^{-3}$ | $6.4\times10^{43}$ |
| $m_H^2v^2/8$ | $1.19\times10^8$ | $4.7\times10^{54}$ |
| $\bar M_{\rm Pl}^4$ | $3.5\times10^{73}$ | $1.4\times10^{120}$ |

**(c)** At $r = a_0 = 5.29\times10^{-11}$ m, the classical correction is $3G(m_e+m_p)/(a_0c^2) = 7.0\times10^{-44}$, and the quantum correction is $\frac{41}{10\pi}\ell_P^2/a_0^2 = 1.2\times10^{-49}$. Gravity itself is $Gm_em_p/(e^2/4\pi\varepsilon_0) = 4.4\times10^{-40}$ of the Coulomb force. So the quantum gravitational correction to hydrogen is about $5\times10^{-89}$ of the electrostatic binding. It is calculable and utterly unmeasurable.

**(d)** The quantum correction in (c) comes from an *irrelevant* operator structure. Gravity's couplings have negative mass dimension, so every quantum effect at energy $E$ is suppressed by $(E/M_{\rm Pl})^2$, and the effects that do not depend on the unknown UV completion (the non-analytic terms) are calculable. Short-distance physics can only change local, contact-like terms, which are suppressed further. An irrelevant operator is insensitive to the UV, which is the whole reason EFTs work, and so (c) poses no puzzle. The vacuum energy in (b) is the coefficient of the *most relevant* operator, the identity, with mass dimension 4 in the coupling. Its natural size is set by the heaviest scale that contributes, and every massive particle contributes of order $M^4/16\pi^2$. The observed value is smaller than contributions from physics we have tested (the electron, QCD, the electroweak transition) by 33 to 55 orders of magnitude. A bare term must cancel them to that precision, with no known symmetry to enforce it. Using the Planck scale gives the famous $10^{120}$, but the problem does not depend on that choice. This is the same tuning that brings a magnet to its critical point by adjusting a relevant parameter, except that nobody adjusts the cosmological constant. The hierarchy problem for $m_H^2$ (dimension 2) is the milder, quadratic version of the same issue. The contrast between (b) and (c) is the RG classification itself. Irrelevant couplings are UV-insensitive and harmless, while relevant ones are UV-sensitive and must be explained.
