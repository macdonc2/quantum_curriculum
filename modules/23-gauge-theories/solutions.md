# Module 23: Solutions

All numbers below were computed with the repository's Python environment (`.venv/bin/python`); where a script from `code/` is used, the solution says so. Equation numbers refer to the [README](README.md).

### Problem 1

**(a)** The integrand vanishes at $\pm\infty$, so

$$
0=\int d\phi\,\frac{d}{d\phi}\left(\phi^ne^{-S}\right)=\int d\phi\left(n\phi^{n-1}-\phi^nS'(\phi)\right)e^{-S},
\qquad S'(\phi)=\phi+\frac{\lambda}{6}\phi^3 .
$$

Dividing by $Z$ gives $n\langle\phi^{n-1}\rangle=\langle\phi^{n+1}\rangle+\tfrac{\lambda}{6}\langle\phi^{n+3}\rangle$, which is (2.4).

**(b)** Take $n=1$ and $n=3$:

$$
\langle\phi^2\rangle=1-\frac{\lambda}{6}\langle\phi^4\rangle,
\qquad
\langle\phi^4\rangle=3\langle\phi^2\rangle-\frac{\lambda}{6}\langle\phi^6\rangle .
$$

Each moment is needed to one order lower than the one it feeds. At zeroth order $\langle\phi^4\rangle=3$ and $\langle\phi^6\rangle=15$. So $\langle\phi^2\rangle=1-\lambda/2+O(\lambda^2)$, and then

$$
\langle\phi^4\rangle=3\left(1-\frac{\lambda}{2}\right)-\frac{\lambda}{6}\cdot15+O(\lambda^2)=3-4\lambda+O(\lambda^2),
$$

$$
\langle\phi^2\rangle=1-\frac{\lambda}{6}(3-4\lambda)+O(\lambda^3)=1-\frac{\lambda}{2}+\frac{2}{3}\lambda^2+O(\lambda^3).
$$

A symbolic expansion of the moment ratios gives the same result, $\langle\phi^4\rangle=3-4\lambda+\tfrac{33}{4}\lambda^2$. At $\lambda=0.1$, quadrature gives $\langle\phi^2\rangle=0.955577$ and the series gives $0.956667$. The difference, $1.1\times10^{-3}$, is the expected size of the $O(\lambda^3)$ term.

**(c)** The $O(\lambda)$ term is the propagator with a "tadpole" loop attached at one vertex. Here the vertex is $-\lambda/24$. Connect the two external points to two of the four legs ($4\times3=12$ ways); the remaining two legs close on themselves (one way). That gives $-12\lambda/24=-\lambda/2$, i.e. a symmetry factor $4!/12=2$ (from swapping the two ends of the loop).

### Problem 2

**(a)** Every bilinear $\bar\theta_i\theta_j$ is Grassmann-even, so the bilinears commute with each other and $e^{-\bar\theta A\theta}=1-\bar\theta A\theta+\tfrac12(\bar\theta A\theta)^2$, with no higher terms. Only the quartic term contains all four generators. Of its cross terms, two contribute:

$$
\tfrac12(\bar\theta A\theta)^2\supset A_{11}A_{22}\,\bar\theta_1\theta_1\bar\theta_2\theta_2+A_{12}A_{21}\,\bar\theta_1\theta_2\bar\theta_2\theta_1 .
$$

Reorder the second term. Moving $\theta_1$ to the left past $\bar\theta_2$ and then $\theta_2$ costs two signs; swapping $\theta_2\bar\theta_2$ costs one more. So $\bar\theta_1\theta_2\bar\theta_2\theta_1=-\bar\theta_1\theta_1\bar\theta_2\theta_2$, and the quartic term is $(A_{11}A_{22}-A_{12}A_{21})\,\bar\theta_1\theta_1\bar\theta_2\theta_2$. By (3.1), $\int d\bar\theta\,d\theta\,\theta\bar\theta=1$, so $\int d\bar\theta\,d\theta\,\bar\theta\theta=-1$. The two even blocks factorise:

$$
\int d\bar\theta_1d\theta_1\,d\bar\theta_2d\theta_2\;e^{-\bar\theta A\theta}=(A_{11}A_{22}-A_{12}A_{21})(-1)^2=\det A .
$$

**(b)** The product $\theta'_1\cdots\theta'_n=\prod_i\big(\sum_jM_{ij}\theta_j\big)$ keeps only terms in which the $j$ are all different. Reordering each such term to $\theta_1\cdots\theta_n$ gives the sign of the permutation, so $\theta'_1\cdots\theta'_n=\det M\;\theta_1\cdots\theta_n$. The normalisation must hold in both sets of variables, $\int d^n\theta'\,\theta'_1\cdots\theta'_n=1=\int d^n\theta\,\theta_1\cdots\theta_n$, so $d^n\theta'=(\det M)^{-1}d^n\theta$. This is the inverse of the bosonic rule, and it is why the chiral rotation in Section 9 produces a Jacobian that the classical action does not see.

**(c)** $\tfrac12\theta^TM\theta=\sum_{i<j}M_{ij}\theta_i\theta_j$. The top-degree term of the exponential is $\tfrac12\big(\sum_{i<j}M_{ij}\theta_i\theta_j\big)^2$, and its three distinct pairings each appear twice:

$$
M_{12}M_{34}\,\theta_1\theta_2\theta_3\theta_4+M_{13}M_{24}\,\theta_1\theta_3\theta_2\theta_4+M_{14}M_{23}\,\theta_1\theta_4\theta_2\theta_3 .
$$

$\theta_1\theta_3\theta_2\theta_4=-\theta_1\theta_2\theta_3\theta_4$ (one swap), and $\theta_1\theta_4\theta_2\theta_3=+\theta_1\theta_2\theta_3\theta_4$ (two swaps). With $\int d^4\theta\,\theta_1\theta_2\theta_3\theta_4=1$, the integral is $\operatorname{Pf}M=M_{12}M_{34}-M_{13}M_{24}+M_{14}M_{23}$. Expanding $\det M$ for a $4\times4$ antisymmetric matrix gives exactly $(\operatorname{Pf}M)^2$; script 01 checks the identity numerically for random matrices.

### Problem 3

**(a)** Let $W(J)=\ln Z(J)$ and $\phi_c=W'(J)$. Then $\Gamma(\phi_c)=J\phi_c-W$ gives $\Gamma'(\phi_c)=J$, so $\Gamma''=dJ/d\phi_c=1/W''(J)$. At $J=0$, symmetry gives $\langle\phi\rangle=0$, and $W''(0)=\langle\phi^2\rangle-\langle\phi\rangle^2=\langle\phi^2\rangle$. So $\Gamma''(0)=1/\langle\phi^2\rangle$: the second derivative of $\Gamma$ is the inverse full propagator.

**(b)** $S''(\phi)=1+\tfrac{\lambda}{2}\phi^2$, so

$$
\Gamma_{\text{1-loop}}(\phi_c)=\tfrac12\phi_c^2+\tfrac{\lambda}{24}\phi_c^4+\tfrac12\ln\!\left(1+\tfrac{\lambda}{2}\phi_c^2\right),
\qquad
\Gamma''_{\text{1-loop}}(0)=1+\frac{\lambda}{2}.
$$

This matches $1/\langle\phi^2\rangle=1+\lambda/2+O(\lambda^2)$: the one-loop term is exactly the tadpole of Problem 1(c), now read as a mass correction.

**(c)** $1/(1-\tfrac{\lambda}{2}+\tfrac23\lambda^2)=1+\tfrac{\lambda}{2}+(\tfrac14-\tfrac23)\lambda^2+O(\lambda^3)$, so

$$
\Gamma''(0)=1+0.5\,\lambda-0.417\,\lambda^2+O(\lambda^3),\qquad c_1=\tfrac12,\quad c_2=-\tfrac{5}{12}.
$$

At $\lambda=0.1$ this gives $1.04583$, against the exact $1/0.955577=1.04649$. The $\tfrac14\lambda^2$ in the expansion is the reducible iteration of the tadpole and cancels when the series is inverted, which is why $\Gamma$ keeps only 1PI diagrams.

### Problem 4

**(a)** Contract the Fierz relation on $j=k$:

$$
\sum_a(T^aT^a)_{il}=\sum_{a,j}T^a_{ij}T^a_{jl}=\frac12\left(N\delta_{il}-\frac1N\delta_{il}\right)=\frac{N^2-1}{2N}\,\delta_{il},
$$

so $C_F=(N^2-1)/2N$, which is $\tfrac43$ for $SU(3)$. For $C_A$, use $f^{acd}T^d=-i[T^a,T^c]$ and $\operatorname{Tr}(T^dT^e)=\tfrac12\delta^{de}$:

$$
f^{acd}f^{bcd}=-2\sum_c\operatorname{Tr}\big([T^a,T^c][T^b,T^c]\big).
$$

Two consequences of the Fierz relation do the work: $\sum_cT^cXT^c=\tfrac12\operatorname{Tr}X-\tfrac{1}{2N}X$, and $\sum_cT^cT^c=C_F$. The four terms of the commutator product give $-\tfrac{1}{4N}-\tfrac{C_F}{2}-\tfrac{C_F}{2}-\tfrac{1}{4N}=-\tfrac{N}{2}$, all times $\delta^{ab}$, so $f^{acd}f^{bcd}=N\delta^{ab}$ and $C_A=N$.

**(b)** From (6.4) with $T_F=\tfrac12$:

$$
b_0=\frac{11N}{3}-\frac{2n_f}{3},\qquad b_1=\frac{34N^2}{3}-\left(\frac{10N}{3}+\frac{N^2-1}{N}\right)n_f .
$$

For $SU(3)$, $b_0>0$ requires $n_f<16.5$, so the largest value is $n_f=16$. $b_1=102-\tfrac{38}{3}n_f<0$ requires $n_f>8.05$, so the smallest value is $n_f=9$.

**(c)** In (6.3) truncated at two loops, $da/d\ln\mu^2=-a^2(b_0+b_1a)$ vanishes at $a^*=-b_0/b_1$, i.e. $\alpha_s^*=-4\pi b_0/b_1$.

| $n_f$ | $b_0$ | $b_1$ | $\alpha_s^*$ |
|---|---|---|---|
| 16 | 1/3 | $-100.67$ | 0.042 |
| 12 | 3 | $-50$ | 0.75 |

At $n_f=16$ the fixed point is weakly coupled. Higher-order terms shift it only slightly, so the theory flows to an infrared conformal fixed point (Banks–Zaks): no confinement, no mass gap. At $n_f=12$, $\alpha_s^*\approx0.75$ is far too large to trust two loops. Whether $SU(3)$ with 12 flavours is conformal or confining has been a long-running lattice question (the lower edge of the "conformal window").

### Problem 5

**(a)** Write $\mathbf x=r(\cos\varphi_0,\sin\varphi_0)$, so $G(R(\alpha)\mathbf x)=r\sin(\varphi_0+\alpha)$. If one zero in $\alpha$ is assumed, with $\lvert\partial_\alpha G\rvert=r\lvert\cos(\varphi_0+\alpha)\rvert=r$ there, then $\Delta_{\text{FP}}=r$.

**(b)** In fact $\sin(\varphi_0+\alpha)=0$ at two angles, $\alpha=-\varphi_0$ and $\pi-\varphi_0$, and $\lvert\partial_\alpha G\rvert=r$ at each. So $\int_0^{2\pi}d\alpha\,\delta(G)=2/r$, and the correct factor is $\Delta_{\text{FP}}=r/2$. Insert it and exchange the order of integration; the integrand is rotation invariant, so the $\alpha$ integral gives $2\pi$:

$$
I=\int_0^{2\pi}d\alpha\int d^2x\,\frac{r}{2}\,\delta(x_2)\,f(r)=2\pi\int_{-\infty}^{\infty}dx_1\,\frac{\lvert x_1\rvert}{2}f(\lvert x_1\rvert)=\pi\int_{-\infty}^{\infty}dx_1\,\lvert x_1\rvert f(\lvert x_1\rvert).
$$

For $f=e^{-r^2}$, the right side is $\pi\cdot2\cdot\tfrac12=\pi$, which equals $\int d^2x\,e^{-r^2}=\pi$. Ignoring the copy ($\Delta_{\text{FP}}=r$) would give $2\pi$, wrong by the number of copies.

**(c)** $\int d\alpha$ is the volume of the gauge group, the factor that makes the unfixed Yang–Mills integral infinite and that is divided out. $\Delta_{\text{FP}}$ is the Jacobian $\det(\partial^\mu D_\mu)$, written with ghosts (5.3). The two crossings correspond to Gribov copies: for large fields, the condition $\partial^\mu A_\mu=0$ meets a gauge orbit several times. In two dimensions the multiplicity is the same on every orbit and can simply be divided out. In Yang–Mills theory it varies from orbit to orbit and the Faddeev–Popov determinant can change sign, so the perturbative procedure is exact only near $A=0$. Gauge-invariant lattice calculations avoid the issue entirely.

### Problem 6

**(a)** With $b_0=23/3$ and $\alpha_s(\mu)=\alpha_s(M_Z)/[1+\tfrac{b_0\alpha_s(M_Z)}{4\pi}\ln(\mu^2/M_Z^2)]$:

| $\mu$ | one loop | four loops (script 02) | difference |
|---|---|---|---|
| 10 GeV | 0.173 | 0.178 | $-2.9\%$ |
| 1 TeV | 0.0877 | 0.0868 | $+1.1\%$ |

One loop runs too slowly at low scales, where $b_1a^3$ is not negligible.

**(b)** Differentiate $1/\alpha_s(\mu)=1/\alpha_s(\mu_0)+\tfrac{b_0}{4\pi}\ln(\mu^2/\mu_0^2)$ with respect to $\alpha_s(\mu_0)$. This gives $\delta\alpha_s(\mu)/\alpha_s(\mu)^2=\delta\alpha_s(\mu_0)/\alpha_s(\mu_0)^2$, i.e.

$$
\frac{\delta\alpha_s(\mu)}{\alpha_s(\mu)}=\frac{\alpha_s(\mu)}{\alpha_s(\mu_0)}\,\frac{\delta\alpha_s(\mu_0)}{\alpha_s(\mu_0)} .
$$

At $m_\tau$: $(0.32/0.118)\times0.763\%=2.1\%$, matching the 2.3% that script 02 finds with four-loop running.

**(c)** $\Lambda=m_\tau\exp[-2\pi/(b_0\alpha_s)]$ with $b_0=9$: $\Lambda=1.777\,e^{-2.182}$ GeV $=201$ MeV. The one-loop coupling $\alpha_s=4\pi/[b_0\ln(\mu^2/\Lambda^2)]$ equals 1 at $\ln(\mu^2/\Lambda^2)=4\pi/9$, i.e. $\mu=\Lambda e^{2\pi/9}=403$ MeV. Below this the expansion parameter $\alpha_s/\pi$ exceeds 0.3, and the one-loop pole at $\mu=\Lambda$ is an artefact of the truncation, not a physical scale.

### Problem 7

**(a)** $R_\tau=(1-B_e-B_\mu)/B_e=(1-0.1782-0.1739)/0.1782=3.636$.

**(b)** $\lvert V_{ud}\rvert^2+\lvert V_{us}\rvert^2=0.99846$, so the QCD correction is $\delta=R_\tau/(3\times0.99846\times1.0201)-1=0.190$. Solve $\sum_{k=1}^{n}c_ka^k=\delta$ numerically (`scipy.optimize.brentq`) for each truncation $n$.

**(c)** To evolve to $M_Z$, reuse the script's functions. Importing the module runs its checks, which take about a second:

```python
import importlib.util
import numpy as np
from scipy.optimize import brentq

spec = importlib.util.spec_from_file_location(
    "rc", "modules/23-gauge-theories/code/02_running_coupling.py")
rc = importlib.util.module_from_spec(spec)
spec.loader.exec_module(rc)

def to_mz(alpha_tau):                     # four-loop running, nf=4 -> 5 at m_b
    a_mb4 = rc.run_fixed_nf(alpha_tau, rc.M_TAU, np.array([rc.M_B]), 4)[0]
    return rc.run_fixed_nf(rc.decouple_up(a_mb4), rc.M_B, np.array([rc.M_Z]), 5)[0]

c = [1.0, 5.2023, 26.366, 127.079]
delta = 0.18989
for n in range(1, 5):
    a = brentq(lambda a: sum(c[k] * a**(k + 1) for k in range(n)) - delta, 1e-4, 0.3)
    print(n, np.pi * a, to_mz(np.pi * a))
```

As a check, `to_mz(alpha_s(m_tau))` returns 0.11800, so running up undoes running down.

| terms kept | $\alpha_s(m_\tau)$ | $\alpha_s(M_Z)$ | terms $c_ka^k$ |
|---|---|---|---|
| 1 | 0.597 | 0.138 | 0.190 |
| 2 | 0.370 | 0.124 | 0.118, 0.072 |
| 3 | 0.327 | 0.119 | 0.104, 0.056, 0.030 |
| 4 | 0.313 | 0.117 | 0.100, 0.052, 0.026, 0.013 |

**(d)** The series converges slowly: each term is only about half the previous one. Moving from three to four terms shifts $\alpha_s(m_\tau)$ by 0.014, nearly twice the 0.007 uncertainty that the world average implies at $m_\tau$. The fourth-order result, $0.1172$ at $M_Z$, agrees with $0.1180\pm0.0009$. What dominates the error is how the unknown higher orders are handled. Fixed order (used here) and contour-improved resummation differ by about 0.02 at $m_\tau$; this is the source of the 0.31–0.34 spread quoted in Section 6.3. Quoting only the experimental error from the branching fractions would badly understate the uncertainty.

### Problem 8

**(a)** For one Dirac fermion of charge $Qe$ and an axial current weighted by a number $w$, (9.1) gives an anomaly $w\,Q^2e^2F\tilde F/8\pi^2$. Summing over flavours with weights $(\lambda/2)_{ff}$, and over $N_c$ colours, gives a coefficient $N_c\sum_f(\lambda/2)_{ff}Q_f^2=N_c\operatorname{Tr}(\tfrac{\lambda}{2}Q^2)$.

**(b)** For $\pi^0$: $\operatorname{Tr}(\tfrac{\tau^3}{2}Q^2)=\tfrac12(\tfrac49-\tfrac19)=\tfrac16$, so the coefficient is $N_c/6$, which equals $\tfrac12$ at $N_c=3$. That is the normalisation behind (E3.1). With $\alpha=1/137.036$, $m_{\pi^0}=134.977$ MeV and $f_\pi=92.21$ MeV:

$$
\Gamma(\pi^0\to\gamma\gamma)=\left(\frac{N_c}{3}\right)^2\frac{\alpha^2m_\pi^3}{64\pi^3f_\pi^2}=7.76\ \text{eV}.
$$

**(c)** $\operatorname{Tr}(\tfrac{\lambda_8}{2}Q^2)=\tfrac{1}{2\sqrt3}(\tfrac49+\tfrac19-\tfrac29)=\tfrac{1}{6\sqrt3}$, so the amplitude is $1/\sqrt3$ of the pion's. The width scales as $m^3$:

$$
\Gamma(\eta_8\to\gamma\gamma)=\frac13\left(\frac{547.862}{134.977}\right)^3\times7.76\ \text{eV}=\frac{66.87}{3}\times7.76\ \text{eV}=173\ \text{eV}.
$$

**(d)** $\operatorname{Tr}(\tfrac{\lambda_0}{2}Q^2)=\tfrac12\sqrt{\tfrac23}\cdot\tfrac69=\tfrac{1}{3}\sqrt{\tfrac23}$, which is $2\sqrt{2/3}$ times the pion's. The $\eta$ amplitude relative to $\pi^0$ is $\cos\theta/\sqrt3-\sin\theta\cdot2\sqrt2/\sqrt3=1.101$ at $\theta=-20^\circ$, so

$$
\Gamma(\eta\to\gamma\gamma)=1.101^2\times66.87\times7.76\ \text{eV}=629\ \text{eV}.
$$

The measured value is $1.31\ \text{keV}\times0.394=516$ eV. The singlet admixture is essential: it triples the octet prediction and brings it to within 20% of the data. The remaining gap is not a failure of the anomaly. It reflects the crude assumptions $f_8=f_1=f_\pi$ and a single mixing angle, and the result is very sensitive to them: $\theta=-15^\circ$ gives 499 eV and $-25^\circ$ gives 764 eV. Since the anomaly coefficients are exact, two-photon widths are in fact one of the main inputs used to fit $f_8$, $f_1$ and the mixing angles. The $\pi^0$ is the clean test because it has no such ambiguity.

### Problem 9

**(a)** In (7.5), expand each plaquette weight to first order in $\beta$. The leading non-zero contribution to $\langle\operatorname{Tr}W\rangle/N$ tiles the $R\times T$ loop with $RT/a^2$ plaquettes, each giving $\beta/2N^2$. So $\langle W\rangle=(\beta/2N^2)^{RT/a^2}$ and $\sigma a^2=-\ln(\beta/18)$ for $N=3$.

**(b)** $a=0.50\ \text{fm}/(r_0/a)$, and $\sigma a^2=(\sqrt\sigma\,a/\hbar c)^2$ with $\hbar c=0.19733$ GeV fm:

| $\beta$ | $a$ (fm) | $\sigma a^2$ (lattice) | $-\ln(\beta/18)$ |
|---|---|---|---|
| 5.7 | 0.171 | 0.143 | 1.15 |
| 6.0 | 0.093 | 0.042 | 1.10 |
| 6.2 | 0.068 | 0.022 | 1.07 |

Leading-order strong coupling overestimates $\sigma a^2$ by factors of 8 to 50. It also misses the trend: it changes by 7% across the range, while the true value falls by a factor 6.

**(c)** Two-loop asymptotic scaling gives $a(6.0)/a(6.2)=1.253$ (one loop: $e^{8\pi^2\times0.2/66}=1.270$). The measured ratio is $7.380/5.368=1.375$, about 10% larger.

**(d)** Present-day simulations are far from strong coupling: the leading strong-coupling term misses $\sigma a^2$ by an order of magnitude already at $\beta=5.7$, and the series is expected to lose convergence near a roughening transition at about that coupling. They are also not yet in the regime where the bare coupling obeys asymptotic scaling, because the lattice bare coupling is a poor expansion parameter (tadpole contributions make it effectively larger). This is why physical results come from extrapolating dimensionless ratios such as $r_0\sqrt\sigma$ or $m_p/m_\Omega$ to $a\to0$ at fixed physics, rather than from converting $\beta$ to a spacing with perturbation theory.

### Problem 10

The core of an extension of script 04's heat-bath sampler follows. Links are $\pm1$ on a periodic $L^3$ lattice; a link with staple sum $h$ is set to $+1$ with probability $1/(1+e^{-2\beta h})$, updating even and odd sites alternately in each direction:

```python
def run(L, betas, n_therm, n_meas):
    idx = np.indices((L, L, L)).sum(axis=0)
    masks = (idx % 2 == 0, idx % 2 == 1)
    s = np.ones((3, L, L, L), dtype=np.int8)       # cold start, then scan beta downward
    out = []
    for beta in betas:
        for _ in range(n_therm):
            sweep(s, beta, masks)
        p = np.array([(sweep(s, beta, masks), plaquette(s))[1] for _ in range(n_meas)])
        chi = 3 * L**3 * p.var()
        bins = p[: (n_meas // 10) * 10].reshape(10, -1)   # 10 bins for the error
        err = (3 * L**3 * bins.var(axis=1)).std(ddof=1) / np.sqrt(10)
        out.append((beta, p.mean(), chi, err))
    return out
```

`sweep` and `plaquette` are those of script 04, vectorised with `np.roll`. With $\beta=0.84,0.83,\dots,0.68$, 300 thermalisation sweeps and 3000 (or, for $L=12$, 2000) measurements per point, the runs took 14, 15 and 14 s on a laptop. The peak position was refined by a parabola through the three highest points.

| $L$ | $\beta_{\text{pk}}$ | $\chi_P$ at peak | $\beta_c-\beta_{\text{pk}}$ |
|---|---|---|---|
| 6 | 0.710 | $3.37\pm0.16$ | 0.052 |
| 8 | 0.727 | $3.51\pm0.31$ | 0.035 |
| 12 | 0.752 | $2.65\pm0.15$ | 0.009 |

**(b)** The peak lies below $\beta_c=0.7614$ and moves towards it as $L$ grows. The errors on $\beta_{\text{pk}}$ are roughly the grid spacing, $\pm0.005$–0.01.

**(c)** Finite-size scaling predicts $\beta_{\text{pk}}(L)-\beta_c\propto L^{-1/\nu}=L^{-1.59}$ and a peak height growing as $L^{\alpha/\nu}=L^{0.175}$, i.e. only 13% from $L=6$ to 12. A fit of $\beta_{\text{pk}}=\beta_c-cL^{-1.59}$ to the three points gives $\beta_c=0.771$, with residuals of 0.002–0.004. This is consistent with the grid resolution and 1% above the exact value. The shift from $L=6$ to 12 falls by a factor 5.7 instead of the predicted 3.0, a sign that $L=6$ is not yet in the scaling regime. The peak heights do not show the predicted slow growth. The $L=12$ peak is lower, because the descending scan from a cold start, with only 2000 sweeps at the larger volume, undersamples the long tunnelling events near the transition. A 13% effect needs errors well below 5%, roughly ten times more statistics and longer runs at $L=12$, with checks that hot and cold starts agree. The honest conclusion is that this exercise locates the transition to about 1% but cannot measure $\alpha/\nu$. That is typical: specific-heat exponents are among the hardest to extract by Monte Carlo.

### Problem 11

**(a)** The strong-coupling area law (7.5) holds for every compact gauge group, including $U(1)$, whose continuum limit (free photons, QED) does not confine. Confinement in the continuum requires that no phase transition separates strong coupling from the weak-coupling region where the continuum limit is taken. For 4D $U(1)$ there is such a transition near $\beta\approx1.01$. For 4D $SU(3)$ none is seen, and the string tension measured at weak coupling scales as a physical quantity should. That is numerical evidence, not a proof; a proof of the mass gap remains a Millennium Problem.

**(b)** With dynamical quarks, a long flux tube lowers its energy by creating a light quark pair. It breaks into two mesons, so large Wilson loops show a perimeter law even though no isolated colour charge exists. The area law is the diagnostic of confinement only in pure gauge theory, where the $Z_3$ centre symmetry makes it (or the Polyakov loop) an order parameter. In QCD, confinement means that the spectrum contains only colour singlets, which does not have a sharp order parameter. The finite-temperature transition is a crossover for the same reason.

**(c)** In covariant gauges the gluon propagator carries four polarisations. Without ghost loops, the imaginary parts of one-loop amplitudes contain production of timelike and longitudinal gluons, unitarity fails, and gauge-parameter dependence survives in physical amplitudes. Ghosts are not optional; they represent the Faddeev–Popov determinant. Their effect can be absorbed by summing only over physical polarisations in cut diagrams or by using axial or light-cone gauges, but that is a different bookkeeping of the same Jacobian, not a licence to drop it.

**(d)** The anomaly is regulator independent once one demands that the vector (electromagnetic) current is conserved: no regulator preserves both currents. In the Landau-level derivation of Section 9.1 no regulator appears at all; the pumping of chirality by $\mathbf E\cdot\mathbf B$ is a physical spectral flow. The anomaly has measured consequences: $\Gamma(\pi^0\to\gamma\gamma)$ to 1.5%, the $\eta'$ mass, and negative magnetoresistance in Weyl semimetals. One may shift the anomaly from the axial to the vector current by a different choice, but then charge conservation fails, which for a gauge current is not allowed.

**(e)** "$\Lambda_{\text{QCD}}$" is defined only with a scheme, a number of flavours and a loop order: Worked example 1 found 88 MeV at one loop and 209 MeV in the four-loop $\overline{\text{MS}}$ definition for $n_f=5$, and $\Lambda^{(3)}=333$ MeV. The Landau pole where the truncated coupling diverges is an artefact of truncated perturbation theory. Non-perturbative definitions of the coupling stay finite, and the physical spectrum has no feature at $\mu=\Lambda$. $\Lambda$ is a convenient label for the scale at which perturbation theory fails, and the measurement it encodes is $\alpha_s(M_Z)$.

### Problem 12

**(a)** With $\hbar$ restored, the lowest Landau level has degeneracy $eB/(2\pi\hbar)$ per unit area. Its dispersion is $\epsilon=\pm v_Fp_z$ for the two chiralities. The field shifts every momentum at $\dot p_z=eE$, so states cross the node at rate $(eE/2\pi\hbar)$ per unit length per chirality. Hence

$$
\dot n_R=-\dot n_L=\frac{eB}{2\pi\hbar}\cdot\frac{eE}{2\pi\hbar},\qquad
\dot n_5=\frac{e^2}{2\pi^2\hbar^2}\,\mathbf E\cdot\mathbf B .
$$

$v_F$ cancels because the density of states in $p_z$, $dp_z/2\pi\hbar$, does not involve the velocity. The pumping is topological: it counts crossings of the node.

**(b)** $e^2/(2\pi^2\hbar^2)=1.169\times10^{29}$ in SI units, so for $E=1$ V/m and $B=1$ T, $\dot n_5=1.17\times10^{29}\ \text{m}^{-3}\,\text{s}^{-1}$.

**(c)** $n_5=\dot n_5\tau_v=1.17\times10^{20}\ \text{m}^{-3}$, $10^{-4}$–$10^{-3}$ of the carrier density. The imbalance is small, but it is linear in $E$ and proportional to $B$. It drives an extra current along $\mathbf B$ (the chiral magnetic effect with chiral chemical potential $\mu_5\propto n_5$), giving a conductivity correction $\propto B^2\tau_v$. This is the negative longitudinal magnetoresistance of Section 9.

**(d)** In 1+1 dimensions there are no Landau levels: a massless Dirac fermion is one right-mover and one left-mover. The field shifts $p$ at rate $eE$, so $\dot n_R=-\dot n_L=eE/2\pi$ and $\partial_\mu j^{\mu5}=\dot n_5=eE/\pi$, i.e. $(e/2\pi)\epsilon^{\mu\nu}F_{\mu\nu}$ up to the sign convention for $\epsilon$. This is the anomaly of the Schwinger model, and it is why the photon there acquires a mass $e/\sqrt\pi$.

### Problem 13

**(a)** The eigenfunctions are $e^{in\varphi}$ with $p_\varphi=n\in\mathbb Z$, and

$$
E_n(\theta)=\frac{1}{2I}\left(n-\frac{\theta}{2\pi}\right)^2 .
$$

Shifting $\theta\to\theta+2\pi$ maps $E_n\to E_{n-1}$, so the spectrum, and with it all physics, is periodic in $\theta$ with period $2\pi$.

**(b)** $H$ follows from $L=\tfrac12I\dot\varphi^2+\tfrac{\theta}{2\pi}\dot\varphi$, since then $p_\varphi=I\dot\varphi+\theta/2\pi$. With $t=-i\tau$, $iS\to-S_E$ with

$$
S_E=\int d\tau\left[\tfrac12I\dot\varphi^2-\frac{i\theta}{2\pi}\dot\varphi\right],
\qquad
\int_0^{\beta_E}d\tau\,\dot\varphi=2\pi Q .
$$

The extra term is therefore $-i\theta Q$, and the path integral weights the winding sector $Q$ by $e^{+i\theta Q}$. The term is a total derivative, invisible in the equations of motion, and imaginary in Euclidean signature, like the $\theta$ term of QCD. (10.2) has $e^{-iQ\theta}$; the two differ by the convention $\theta\to-\theta$ (equivalently $Q\to-Q$), which changes nothing physical because the sum over $Q$ is symmetric.

**(c)** For $\lvert\theta\rvert\le\pi$, the ground state is $n=0$: $E_0(\theta)=\theta^2/(8\pi^2I)$ and $\chi=E_0''(0)=1/(4\pi^2I)$. At $\theta=\pi$, the levels $n=0$ and $n=1$ cross. The ground state is doubly degenerate and $E_0'(\theta)$ jumps, a first-order transition in $\theta$. The two degenerate states are exchanged by the symmetry $\varphi\to-\varphi$, which is a symmetry only at $\theta=0$ and $\pi$. At $\theta=\pi$ it is spontaneously broken, the analogue of spontaneous CP violation in QCD at $\theta=\pi$.

**(d)** Poisson resummation, $\sum_ne^{-A(n-x)^2}=\sqrt{\pi/A}\sum_Qe^{-\pi^2Q^2/A}e^{-2\pi iQx}$, with $A=\beta_E/2I$ and $x=\theta/2\pi$, gives

$$
Z(\beta_E,\theta)=\sum_ne^{-\beta_EE_n}=\sqrt{\frac{2\pi I}{\beta_E}}\sum_{Q}\exp\!\left(-\frac{2\pi^2IQ^2}{\beta_E}\right)e^{-iQ\theta}.
$$

Here $2\pi^2IQ^2/\beta_E$ is the classical action of the uniformly winding path $\varphi=2\pi Q\tau/\beta_E$, and the prefactor is the fluctuation determinant. Numerically, at $I=1$, $\beta_E=20$, $\theta=1$, both sums give $0.777084$. As $\beta_E\to\infty$ many sectors contribute, $Z\approx e^{-\beta_EE_0(\theta)}$, and $E_0=-\lim\beta_E^{-1}\ln Z=\theta^2/8\pi^2I$ for $\lvert\theta\rvert<\pi$. Equivalently, $\langle Q^2\rangle_{\theta=0}=\beta_E/4\pi^2I$, so $\chi=\langle Q^2\rangle/\beta_E$. That is the definition used for the QCD topological susceptibility on the lattice, with $\beta_E$ replaced by the spacetime volume.
