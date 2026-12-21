# Module 29 solutions

Numbers were computed with Python (the module's scripts and short checks reproduced below where they are not already in `code/`). Equation numbers refer to the README.

---

## Problem 1

**(a)** After both interactions the state is $\sum_kc_k\lvert s_k\rangle\lvert m_k\rangle\lvert n_k\rangle$. The probability that the second apparatus reads $k$ is

$$
\Big\lVert\big(\mathbb 1\otimes\mathbb 1\otimes\lvert n_k\rangle\langle n_k\rvert\big)\sum_jc_j\lvert s_jm_jn_j\rangle\Big\rVert^2 = \lVert c_k\lvert s_km_kn_k\rangle\rVert^2 = \lvert c_k\rvert^2 ,
$$

the same as (2.1). The cut can be placed after either apparatus.

**(b)** $\rho_S = \operatorname{Tr}_M\sum_{jk}c_jc_k^*\lvert s_j\rangle\langle s_k\rvert\otimes\lvert m_j\rangle\langle m_k\rvert = \sum_{jk}c_jc_k^*\langle m_k\vert m_j\rangle\lvert s_j\rangle\langle s_k\rvert = \operatorname{diag}(\lvert c_1\rvert^2,\lvert c_2\rvert^2)$, the density matrix of the proper mixture.

**(c)** Take $\Pi = \lvert\Psi\rangle\langle\Psi\rvert$ with $\lvert\Psi\rangle = c_1\lvert s_1m_1\rangle+c_2\lvert s_2m_2\rangle$. For the entangled state, $\langle\Pi\rangle = 1$. For the mixture, $\langle\Pi\rangle = \sum_k\lvert c_k\rvert^2\lvert\langle\Psi\vert s_km_k\rangle\rvert^2 = \sum_k\lvert c_k\rvert^4$. For $c_1 = c_2 = 1/\sqrt2$: **1 against 1/2**.

**(d)** Once the pointer has also become correlated with an environment, the state of $S+M$ is itself the decohered mixture (1.3), and $\Pi$ gives $1/2$ in both cases. To distinguish them, the projector must include the environment, i.e. reverse the correlations with something like $10^{20}$ air molecules and photons. Decoherence makes this impossible in practice, not in principle. Wigner's-friend proposals (Sections 1.4, 7.6) aim to do it for a "friend" small and isolated enough to be controlled.

---

## Problem 2

**(a)** The GRW rate is $N\lambda$:

| System | $N$ | Collapse time |
|---|---|---|
| proton | 1 | $1.0\times10^{16}$ s $= 3.2\times10^8$ yr |
| C$_{60}$ | 720 | $1.4\times10^{13}$ s $= 4.4\times10^5$ yr |
| cluster | $1.72\times10^5$ | $5.8\times10^{10}$ s $= 1.8\times10^3$ yr |
| 1 g pointer | $6.02\times10^{23}$ | $1.7\times10^{-8}$ s |

**(b)** C$_{60}$ is much smaller than $r_C$, so $\Gamma = \lambda N^2[1-e^{-\Delta x^2/4r_C^2}]$. With $\Delta x^2/4r_C^2 = 25$ the bracket is 1: $\Gamma = 10^{-16}\times720^2 = 5.2\times10^{-11}\ \text{s}^{-1}$. GRW gives $7.2\times10^{-14}\ \text{s}^{-1}$. Ratio $= N = 720$.

**(c)** GRW's rate scales as $N$ and CSL's as $N^2$ within $r_C$ (as $N$ times the number of nucleons in an $r_C$-sized volume for large bodies). A given observed rate therefore implies different values of the symbol $\lambda$ in the two models, and bounds must be recomputed, not copied.

---

## Problem 3

**(a)** If $\psi$ is real up to a constant phase, $\nabla\psi/\psi$ is real and (4.1) gives $\mathbf v = 0$. Then $S = -Et$ with $\nabla S = 0$, and (4.3) becomes $V+Q = E$, so $-\nabla Q = +\nabla V$: the quantum force exactly cancels the classical force. For hydrogen 1s, $R\propto e^{-r/a}$, $\nabla^2R/R = 1/a^2-2/(ar)$, so $Q = -\hbar^2/(2\mu a^2)+\hbar^2/(\mu ar)$. With $V = -e^2/(4\pi\varepsilon_0r) = -\hbar^2/(\mu ar)$ (since $a = 4\pi\varepsilon_0\hbar^2/\mu e^2$), $V+Q = -\hbar^2/(2\mu a^2) = E_1$, as required. The Bohmian electron in the ground state is at rest wherever it is.

**(b)** Only $e^{im\phi}$ is complex. In spherical coordinates $\nabla_\phi = (r\sin\theta)^{-1}\partial_\phi$, so $\operatorname{Im}(\nabla\psi/\psi) = \hat{\boldsymbol\phi}\,m/(r\sin\theta)$ and

$$
v_\phi = \frac{\hbar m}{\mu\,r\sin\theta},\qquad v_r = v_\theta = 0 .
$$

The electron circles the $z$-axis at fixed $r,\theta$, with angular momentum $\mu v_\phi r\sin\theta = m\hbar$ exactly.

**(c)** In one dimension trajectories cannot cross (the velocity field is single-valued), so they preserve order. Equivariance means the fraction of the ensemble to the left of $x(t)$ stays equal to the fraction to the left of $x_0$: $\Phi(x(t)/\sigma(t)) = \Phi(x_0/\sigma_0)$, with $\Phi$ the standard normal cumulative distribution. Hence $x(t) = x_0\sigma(t)/\sigma_0$. Script 01 confirms this to $5\times10^{-21}$ m.

**(d)** $t_s = 2\times720\times1.6605\times10^{-27}\times(5\times10^{-9})^2/1.0546\times10^{-34} = 5.67\times10^{-7}$ s. At $t = 1$ ms, $\sigma/\sigma_0 = \sqrt{1+(1764)^2} = 1764$, so $x = 8.82\ \mu$m. Every trajectory moves radially outward in proportion to its starting position; the particle starting at the centre stays there.

---

## Problem 4

**(a)** With the control in $\lvert +\rangle$, (9.2) gives $\tfrac{1}{\sqrt2}(\lvert 0\rangle U_BU_A+\lvert 1\rangle U_AU_B)\lvert\psi\rangle$. Substituting $\lvert 0\rangle = (\lvert +\rangle+\lvert -\rangle)/\sqrt2$ and $\lvert 1\rangle = (\lvert +\rangle-\lvert -\rangle)/\sqrt2$:

$$
\lvert +\rangle\,\tfrac12(U_BU_A+U_AU_B)\lvert\psi\rangle+\lvert -\rangle\,\tfrac12(U_BU_A-U_AU_B)\lvert\psi\rangle .
$$

**(b)** $U_B$ is Hermitian and $U_B^2 = \cos^2\varphi+\sin^2\varphi+\sin\varphi\cos\varphi\{X,Z\} = \mathbb 1$, so it is unitary. $\{X,U_B\} = 2\cos\varphi\,\mathbb 1$ and $[U_B,X] = \sin\varphi[Z,X] = 2i\sin\varphi\,Y$. The output is $\lvert +\rangle\cos\varphi\lvert\psi\rangle+\lvert -\rangle\,i\sin\varphi\,Y\lvert\psi\rangle$, so

$$
P(-) = \sin^2\varphi ,
$$

for every $\lvert\psi\rangle$.

**(c)** If they commute, the $\lvert -\rangle$ term vanishes: the outcome is always $+$. If they anticommute, the $\lvert +\rangle$ term vanishes: always $-$. One run and one use of each box decide the question. (Chiribella showed in 2012 that no fixed-order circuit using each box once can do this with certainty.)

**(d)** In the photonic switch the two "uses" of $U_A$ occur at different times on different paths, so the experiment can also be described as a fixed-order circuit acting on time-delocalised subsystems (Oreshkov 2019); it violates no causal inequality. Whether the causal order was "indefinite" depends on how one individuates the events, which the experiment alone does not settle.

---

## Problem 5

**(a)** Example inner products: $\langle\xi_1\vert\xi_2\rangle = \tfrac12[\langle 1\vert -\rangle+\langle 0\vert +\rangle] = \tfrac12[-\tfrac{1}{\sqrt2}+\tfrac{1}{\sqrt2}] = 0$, and $\langle\xi_2\vert\xi_2\rangle = \tfrac12[1+1] = 1$. The four zeros: $\langle\xi_1\vert 00\rangle = 0$ (no $\lvert 00\rangle$ component); $\langle\xi_2\vert 0+\rangle = \langle -\vert +\rangle/\sqrt2 = 0$; $\langle\xi_3\vert +0\rangle = \langle -\vert +\rangle/\sqrt2 = 0$; $\langle\xi_4\vert ++\rangle = 2\langle -\vert +\rangle/\sqrt2 = 0$. Script 04 computes the full Gram matrix and the $4\times4$ table of probabilities.

**(b)** Write $\rho = (1-p)\lvert\psi\rangle\langle\psi\rvert+p\mathbb 1/2$ for each qubit. In $\langle\xi_k\vert\rho_a\otimes\rho_b\vert\xi_k\rangle$: the $(1-p)^2$ term is zero by (a); each cross term is $(1-p)\tfrac p2\langle\xi_k\vert\lvert\psi\rangle\langle\psi\rvert\otimes\mathbb 1\vert\xi_k\rangle = (1-p)\tfrac p2\cdot\tfrac12$, because a maximally entangled state has maximally mixed marginals; the $p^2$ term is $\tfrac{p^2}{4}$. So $P(k\vert k) = \tfrac{p(1-p)}{2}+\tfrac{p^2}{4} = \tfrac p2-\tfrac{p^2}{4}$ and $\sum_kP(k\vert k) = 2p-p^2$.

**(c)** $p = 0.03$: $\sum = 0.0591$, $\omega\le\sqrt{0.0591} = 0.243$. Maximal $\psi$-epistemicity needs $\omega = 1-D_{\rm tr}$ with $D_{\rm tr} = (1-p)/\sqrt2$ for the noisy states (the trace distance shrinks by $1-p$): $1-0.97/\sqrt2 = 0.314$. **Yes**, it is excluded.

**(d)** Setting $\sqrt{1-q^2} = 1-q/\sqrt2$ with $q = 1-p$: squaring, $1-q^2 = 1-\sqrt2q+q^2/2$, so $q = 2\sqrt2/3$ and $p^* = 1-2\sqrt2/3 = 0.0572$.

---

## Problem 6

**(a)** $\gamma = 1/T_2 = 5\times10^4\ \text{s}^{-1}$, $\Omega = 6.283\times10^7\ \text{s}^{-1}$, $\gamma/\Omega = 7.96\times10^{-4}$. Maximising $2C(\tau)-C(2\tau)$ from (7.10) gives $K_{\max} = 1.4995$ at $\Omega\tau = 1.047$, $\tau = 16.7$ ns (script 02 prints the same).

**(b)** Code (a minimal extension of script 02):

```python
import numpy as np, qutip as qt
from scipy.optimize import minimize_scalar
Om, T1, T2 = 2*np.pi*1e6, 0.3e-6, 0.4e-6
gphi = 1/T2 - 1/(2*T1)
H = 0.5*Om*qt.sigmax(); sz = qt.sigmaz()
c_ops = [np.sqrt(1/T1)*qt.destroy(2), np.sqrt(gphi/2)*sz]  # destroy(2): basis 1 -> basis 0 (sz=+1)
P = {+1: qt.basis(2, 0).proj(), -1: qt.basis(2, 1).proj()}
ev = lambda r, t: r if t == 0 else qt.mesolve(H, r, [0, t], c_ops=c_ops).states[-1]
def C2(r0, t1, t2):
    r1 = ev(r0, t1); tot = 0
    for s in (1, -1):
        p = qt.expect(P[s], r1)
        if p > 1e-14:
            tot += s*p*qt.expect(sz, ev((P[s]*r1*P[s]).unit(), t2 - t1))
    return tot
K = lambda r0, tau: C2(r0, 0, tau) + C2(r0, tau, 2*tau) - C2(r0, 0, 2*tau)
for r0 in [P[1], P[-1], qt.qeye(2)/2]:
    res = minimize_scalar(lambda t: -K(r0, t*1e-9), bounds=(30, 200), method="bounded")
    print(-res.fun, Om*res.x*1e-9)
```

| Initial state | $K_{\max}$ | optimal $\Omega\tau$ | $\tau$ |
|---|---|---|---|
| ground ($\sigma_z = +1$) | 1.121 | 0.64 | 102 ns |
| excited | 1.066 | 0.48 | 76 ns |
| maximally mixed | 1.088 | 0.55 | 88 ns |

Pure dephasing at the same $T_2$ ($\gamma/\Omega = 0.40$) gives $K_{\max} = 1.225$ from (7.10).

**(c)** Pure dephasing gives homogeneous linear Bloch equations. After a projective result $s$ at $t_i$, the conditional $\langle\sigma_z(t_j)\rangle$ is $s\,C(t_j-t_i)$, and $C_{ij} = \sum_sp_s\,s\cdot sC = C$, independent of the state. Amplitude damping is not unital: it adds a constant drive towards $\sigma_z = +1$, so the conditional expectation is $s\,C(\tau)+b(\tau)$, where $b(\tau)$ is the response starting from the fully mixed state. Then $C_{ij} = C(\tau)+\langle Q(t_i)\rangle\,b(\tau)$, which depends on the state through $\langle Q(t_i)\rangle$. (Check: the computed $C(0,100\ \text{ns})$ is 0.842 for ground and 0.310 for excited; their mean, 0.576, is the state-independent part.) With equal $T_2$, adding $T_1$ lowers the violation because relaxation also damps the population oscillation that carries $K$.

---

## Problem 7

**(a)** $M = 1.72\times10^5\times1.6605\times10^{-27} = 2.856\times10^{-22}$ kg. $\lambda_{\rm dB} = h/Mv = 6.626\times10^{-34}/(2.856\times10^{-22}\times160) = 1.45\times10^{-14}$ m $= 14.5$ fm. $L_T = d^2/\lambda_{\rm dB} = (1.33\times10^{-7})^2/1.45\times10^{-14} = 1.22$ m. $2L/v = 12.3$ ms.

**(b)** Radius $R = (3M/4\pi\varrho)^{1/3} = 4.13$ nm $\ll r_C$, so the point-like limit applies: $\Gamma = \lambda N^2[1-e^{-d^2/4r_C^2}] = \lambda\times(1.72\times10^5)^2\times0.357 = 1.056\times10^{10}\lambda$. Then $\Gamma t = 1.3\times10^{-8}$ for $\lambda = 10^{-16}\ \text{s}^{-1}$ and $1.3$ for $\lambda = 10^{-8}\ \text{s}^{-1}$ (visibility factor $e^{-1.3} = 0.27$).

**(c)** Point-like estimate: $N = [\lambda\times0.357\times0.0123]^{-1/2} = 1.51\times10^9$ u. With the full sphere form factor (script 03's `gamma_csl_sphere`, root-finding on mass), $\Gamma t = 1$ needs $1.81\times10^9$ u, a sodium sphere of radius 90 nm. At that size the body is comparable to $r_C$, and nucleons more than about $r_C$ apart no longer add coherently, so the $N^2$ law overestimates the rate and more mass is needed. That is four orders of magnitude beyond the 2026 record.

---

## Problem 8

**(a)** One cube's acceleration noise is $S_a = S_F/M^2 = 4\hbar^2\Lambda/M^2$. For $r_C\ll L$, (8.1) gives $\Lambda = 4\pi\lambda\varrho_m^2r_C^2L^2/m_0^2$ (erf → 1, exponentials → 0, $[L-2r_C/\sqrt\pi]^2\to L^2$), so with $M = \varrho_mL^3$, $S_a = 16\pi\hbar^2\lambda r_C^2/(m_0^2L^4)$ and $\lambda<S_am_0^2L^4/(16\pi\hbar^2r_C^2)$. For $r_C\gg L$ the cube is point-like: $\Lambda = \lambda(M/m_0)^2/4r_C^2$, $S_a = \hbar^2\lambda/(m_0^2r_C^2)$, and $\lambda<S_am_0^2r_C^2/\hbar^2$.

**(b)** Equating: $r_C^4 = L^4/16\pi$, $r_C = L/(2\pi^{1/4}) = 17.3$ mm. Minimising the exact bound numerically gives its minimum at $r_C = 17.8$ mm, with $\lambda<3.5\times10^{-18}\ \text{s}^{-1}$. The asymptotes meet close to the true minimum.

**(c)** Exact bound from (8.1):

| $r_C$ (m) | $10^{-7}$ | $10^{-5}$ | $10^{-3}$ | $10^{-1}$ |
|---|---|---|---|---|
| $\lambda_{\max}$ ($\text{s}^{-1}$) | $3.0\times10^{-8}$ | $3.0\times10^{-12}$ | $3.1\times10^{-16}$ | $3.5\times10^{-17}$ |

The $r_C^{-2}$ law holds to $10^{-4}$ m. Beyond that the cube's finite size flattens the curve, which turns upward as $r_C^2$ past about 2 cm.

---

## Problem 9

**(a)** $M = \tfrac43\pi R^3\varrho_m = 9.22\times10^{-15}$ kg ($5.5\times10^{12}$ u). From (5.8):

| $\Delta x$ | $E_\Delta$ (J) | $\tau_{\rm DP}$ |
|---|---|---|
| 1 nm | $2.8\times10^{-39}$ | $3.7\times10^4$ s (10 h) |
| 100 nm | $2.7\times10^{-35}$ | 3.9 s |
| $R$ | $1.8\times10^{-33}$ | 0.058 s |
| $2R$ | $4.0\times10^{-33}$ | 0.027 s |

The 1 nm row uses $E_\Delta\approx GM^2\Delta x^2/2R^3$.

**(b)** (5.8) has the form $E_\Delta = (GM^2/R)\,g(s)$, and $M\propto R^3$, so $E_\Delta\propto R^5$ and $\tau_{\rm DP}\propto R^{-5}$. Hence $R = 1\ \mu\text{m}\times(0.0584)^{1/5} = 0.567\ \mu$m, $M = 1.68\times10^{-15}$ kg $= 1.0\times10^{12}$ u. The scaling was checked numerically: $\tau(0.5\ \mu\text{m}) = 1.868$ s $= 0.0584\times2^5$.

**(c)** Silica's mass sits in nuclei (spacing about 0.2–0.3 nm), not uniformly. For displacements comparable to or smaller than the interatomic spacing, each nucleus's displaced self-energy, of order $Gm_a^2(6/5R_0-1/\Delta x)$ per atom by (5.8), adds to the bulk term. This **increases** $E_\Delta$ (shortens $\tau_{\rm DP}$) by an amount set by the smearing radius $R_0$. For silica (mean atomic mass 20 u, $N = 2.8\times10^{11}$ atoms) at $\Delta x = 1$ nm, the self-terms total about $2\times10^{-40}$ J for $R_0 = 10^{-10}$ m (an 8% correction) but $5\times10^{-39}$ J for $R_0 = 5\times10^{-12}$ m (larger than the homogeneous value). These are estimates. So small-displacement DP predictions depend on $R_0$, which is why experiments bound $R_0$ (Section 8.3).

---

## Problem 10

**(a)** Code added to script 04 after `critical_visibility`:

```python
def corr_weak(psi, aA, bB, eta):
    rho = np.outer(psi, psi.conj()); out = np.zeros((3, 3, 2, 2))
    def eff(th, o, s):
        M = np.cos(th)*Z + np.sin(th)*X
        return (I2 + (1 - 2*o)*s*M)/2
    for x in range(3):
        for y in range(3):
            for a in range(2):
                for b in range(2):
                    PA = eff(aA[x], a, eta if x == 0 else 1.0)
                    PB = eff(bB[y], b, eta if y == 0 else 1.0)
                    out[x, y, a, b] = np.real(np.trace(kron(PA, PB) @ rho))
    return out
# minimise critical_visibility(corr_weak(phi_plus, p[:3], p[3:], eta), 3, 3, "lf")
# over the 6 angles with Nelder-Mead from 6 random starts
```

| $\eta$ | 1.0 | 0.9 | 0.8 | 0.75 | 0.7 | 0.6 | 0.5 |
|---|---|---|---|---|---|---|---|
| $v_c$ | 0.7071 | 0.7433 | 0.7809 | 0.8000 | 0.8192 | 0.8575 | 0.8944 |

**(b)** The numbers fit $v_c = 1/\sqrt{1+\eta^2}$ to four digits.

*LF bound.* Take Alice's settings 1 (ask Charlie: $a = c$) and 2, and Bob's settings 2 and 3. Charlie's outcome $c$ is an absolute event (absoluteness), and it and Bob's outcomes lie outside the future light cone of Alice's choice, so local agency makes $P(c,b\vert x,y)$ independent of $x$ and $P(c,a\vert x = 2,y)$ independent of $y$. The distributions $P(c,a_2,b_2)$ and $P(c,a_2,b_3)$ share the marginal $P(c,a_2)$, so they can be glued into one joint $P(c,a_2,b_2,b_3)$ whose marginals reproduce all four correlators. A joint distribution of four $\pm1$ variables obeys CHSH $\le2$.

*Quantum value.* For $\Phi^+$ with visibility $v$ and measurement directions in the $x$–$z$ plane, $E(\mathbf a,\mathbf b) = v\,\mathbf a\cdot\mathbf b$, and Alice's unsharp setting contributes $\eta\mathbf a_1$. Then $S = v[\eta\,\mathbf a_1\cdot(\mathbf b_2+\mathbf b_3)+\mathbf a_2\cdot(\mathbf b_2-\mathbf b_3)]\le v[\eta\lvert\mathbf b_2+\mathbf b_3\rvert+\lvert\mathbf b_2-\mathbf b_3\rvert]$. Since $\lvert\mathbf b_2+\mathbf b_3\rvert^2+\lvert\mathbf b_2-\mathbf b_3\rvert^2 = 4$, the maximum is $2v\sqrt{1+\eta^2}$. Violation requires $v>1/\sqrt{1+\eta^2}$. The linear program found nothing better, which suggests (but, with six random starts, does not prove) that this CHSH facet is optimal.

**(c)** The violation survives any $\eta>0$, but the noise margin shrinks quadratically: $1-v_c\approx\eta^2/2$ for small $\eta$. A friend only weakly correlated with the system still yields a contradiction with LF in an ideal experiment, but demands near-perfect visibility. The difficulty of a real test is making the friend a genuine observer while keeping it reversible, not making its correlation with the system strong.

---

## Problem 11

**(a)** Using `decoherence_functional` and `consistency_violation` from script 01:

| Bin width (fringes) | 0.5 | 1 | 2 | 4 | 6 |
|---|---|---|---|---|---|
| violation | 0.495 | 0.111 | 0.127 | 0.105 | 0.081 |

The scan in steps of 0.25 fluctuates between 0.07 and 0.15 from 2.75 up to 8 fringes (for instance 0.085 at 4.5, 0.141 at 4.25, 0.066 at 7.5, 0.133 at 7.75). **No**: there is no width above which it stays below 0.1. Consistency here is approximate and depends on where the bin edges fall.

**(b)** The far-field envelope has width $\sigma(t) = \sigma_0\sqrt{1+(t/t_s)^2} = 0.53\ \mu$m, only 3.2 fringe spacings ($0.166\ \mu$m). Within a bin one fringe wide the envelope changes noticeably, so the positive and negative lobes of $\operatorname{Re}(\psi_-^*\psi_+)$ do not cancel, and bins that do not start at a fringe minimum cut lobes asymmetrically. Edge bins, where $D_{++}D_{--}$ is small, have the largest normalised residuals. Only a bin covering the whole pattern gives exactly $\operatorname{Re}D\propto\langle\psi_-\vert\psi_+\rangle\approx e^{-d^2/8\sigma_0^2}\approx0$.

**(c)** With fine bins the violation equals $\gamma$ (script 01: 0.995 at $\gamma = 1$, 0.497 at 0.5), so $\gamma\approx0.1$ (computed: 0.0995).

**(d)** With $\gamma = 1$, 99 of 801 trajectories (0.1236) end within half a fringe spacing of the axis; the Born probability of that region is 0.1229. The difference is one trajectory, within the sampling resolution $1/801$. The agreement tests **equivariance** (Section 4.1): trajectories started $\lvert\psi\rvert^2$-distributed reproduce $\lvert\psi(t)\rvert^2$. (The $\gamma = 0$ pattern happens to give almost the same central fraction, 0.1226; the test is the agreement, not the value.)

---

## Problem 12

**(a)** With $\lvert\Psi\rangle = (\lvert h\downarrow\rangle+\lvert t\uparrow\rangle+\lvert t\downarrow\rangle)/\sqrt3$: $\langle h\uparrow\vert\Psi\rangle = 0$ (no such term). $\langle t,{\rm ok}\vert\Psi\rangle = \tfrac{1}{\sqrt3}\cdot\tfrac{1}{\sqrt2}(\langle\downarrow\rvert-\langle\uparrow\rvert)(\lvert\uparrow\rangle+\lvert\downarrow\rangle) = 0$. $\langle\overline{\rm ok},\downarrow\vert\Psi\rangle = \tfrac{1}{\sqrt6}(1-1) = 0$. Finally $\langle\overline{\rm ok},{\rm ok}\vert\Psi\rangle = \tfrac{1}{2\sqrt3}[(1)(1)+(-1)(-1)+(-1)(1)] = \tfrac{1}{2\sqrt3}$, so $P = 1/12$.

**(b)** Order of events: $\bar F$ measures (time 0), $F$ measures (1), $\bar W$ measures $\bar F$'s lab (2), $W$ measures $F$'s lab (3).

1. $\bar W$, having obtained $\overline{\rm ok}$, uses (Q) on (7.12): $\langle\overline{\rm ok},\downarrow\vert\Psi\rangle = 0$, so "$F$ saw $\uparrow$".
2. $F$, having seen $\uparrow$, uses (Q): $\langle h\uparrow\vert\Psi\rangle = 0$, so "$\bar F$ saw tails". $\bar W$ adopts this by (C).
3. $\bar F$, having seen tails, uses (Q): her lab's state makes $F$'s lab $(\lvert\uparrow\rangle+\lvert\downarrow\rangle)/\sqrt2 = \lvert{\rm fail}\rangle$, so "$W$ will get fail". $\bar W$ adopts this by (C) through $F$.
4. (S) makes each certainty exclude the other outcome: $\bar W$ is certain $W$ gets fail, yet $P(\overline{\rm ok},{\rm ok}) = 1/12$.

**(c)**
- *Everett* rejects (S) at step 1: after $\bar W$'s measurement in a basis that superposes $\bar F$'s records, "the" outcome $\bar F$ saw is not single; there are branches, and the agents' certainties refer to different branches.
- *de Broglie–Bohm* keeps (S) and (C) but restricts (Q) at step 3: $\bar W$'s measurement on $\bar F$'s lab, which is entangled with $F$'s, moves the Bohmian configuration in $F$'s lab nonlocally, so $\bar F$'s prediction from her record no longer holds once $\bar W$ has acted (Lazarovici and Hubert 2019).
- *QBism* rejects (C) at step 2: $F$'s certainty is $F$'s personal degree of belief and does not oblige $\bar W$, who assigns her own state.
- *A collapse model* rejects (Q) before step 1: labs containing macroscopic observers collapse spontaneously, so (7.12) is not the state and $\bar W$'s measurement does not have the predicted statistics.

---

## Problem 13

**(a)** *Right:* decoherence explains, quantitatively and with measured timescales, why interference between macroscopic alternatives is unobservable and which basis becomes classical (Module 14). *Wrong:* it yields an improper mixture and presupposes the Born rule, so it does not say why one outcome occurs. "Philosophy" also mislabels part of the remaining debate: collapse models are testable physics. *Sharper:* "Decoherence explains the absence of observable macroscopic interference and selects the pointer basis; whether anything more is needed for definite outcomes divides interpretations, and one class of answers (collapse) is being tested experimentally."

**(b)** *Right:* Bell's inequality is violated in loophole-free experiments (2015), so local hidden-variable theories with free settings and single outcomes are excluded. *Wrong:* the theorem needs measurement independence and single outcomes as well as locality; Everett keeps locality and drops single outcomes; superdeterminism drops independence. *Sharper:* "No theory with local causality, independent settings and single outcomes reproduces the observed correlations."

**(c)** *Right:* for models with an ontic state and preparation independence, distinct pure states must correspond to disjoint distributions. *Wrong:* it does not apply to views with no ontic state (QBism, Copenhagen) or to retrocausal models violating (7.3), and experiments can only bound the overlap $\omega$, never show it is zero. *Sharper:* "If quantum states describe an underlying reality and independent preparations are independent, then the quantum state is part of that reality."

**(d)** *Right:* 16 μg is the largest mass placed in a cat state. *Wrong:* collapse rates depend on mass, branch separation and time together ($\Gamma = \Lambda\Delta x^2$ for small $\Delta x$), and the separation here is far below a nuclear diameter, so the CSL rate is tiny and the constraint weak. *Sharper:* "A landmark in mass, but with separations too small to probe GRW- or Adler-scale collapse."

**(e)** *Right:* experiments (Proietti 2019, Bong 2020 and later) observed violations of LF-type inequalities. *Wrong:* the "friends" were photon paths or few-qubit registers, not observers. The experiments confirm the quantum correlations that the theorem uses; they do not show that quantum theory holds for agents. *Sharper:* "If quantum theory applies to observers as it does to photons, absoluteness of observed events or local agency must fail; the experiments test only the photon part."

---

## Problem 14

**(a)** An $N\times N$ Hermitian matrix has $N$ real diagonal entries and $N(N-1)/2$ complex off-diagonal ones: $N+N(N-1) = N^2$. Two qubits: $K_{AB} = 16 = 4\times4$.

**(b)** A real symmetric $N\times N$ matrix has $N(N+1)/2$ entries: rebit $K = 3$, two rebits $K_{AB} = 10$ against $K_AK_B = 9$. **Tomographic locality** fails: one global parameter, e.g. the coefficient of $Y\otimes Y$ (real, since $Y\otimes Y$ is real symmetric while $Y$ is not), cannot be determined from local measurements.

**(c)** $N = 2$: $K = 6$. $N = 4$: $K = 28<36 = 6\times6$. The four-level quaternionic system has fewer parameters than the products of local parameters would require, so two quaternionic systems cannot be combined into a quaternionic system with independent local parameters. Tomographic locality fails in the opposite direction, and there is no standard tensor product.

**(d)** For $r = 1$ (classical), the pure states are the $N$ vertices of a simplex, a discrete set; reversible transformations are permutations of vertices, so no continuous reversible path connects two pure states without passing through mixed states. Hardy's continuity axiom demands such a path, which first appears at $r = 2$ (the Bloch sphere for $N = 2$).
