# Module 16: Solutions

Equation numbers refer to the [module notes](README.md); the problems are in [problems.md](problems.md). Every numerical answer was computed with Python, not recalled; the computational problems state what was added to the scripts.

---

## Problem 1 ★ Gate identities, Pauli propagation and gate-synthesis cost

**(a)** With $H=\tfrac{1}{\sqrt2}\begin{pmatrix}1&1\\1&-1\end{pmatrix}$:

$$
HXH=\frac12\begin{pmatrix}1&1\\1&-1\end{pmatrix}\begin{pmatrix}0&1\\1&0\end{pmatrix}\begin{pmatrix}1&1\\1&-1\end{pmatrix}=\frac12\begin{pmatrix}1&1\\-1&1\end{pmatrix}\begin{pmatrix}1&1\\1&-1\end{pmatrix}=\begin{pmatrix}1&0\\0&-1\end{pmatrix}=Z .
$$

Since $H^2=\mathbb 1$, conjugating both sides gives $HZH=X$. Then $HYH=H(iXZ)H=i(HXH)(HZH)=iZX=-iXZ=-Y$.

**(b)** $H\otimes\mathbb 1$ takes $\lvert00\rangle$ to $(\lvert00\rangle+\lvert10\rangle)/\sqrt2$, and the CNOT flips the second qubit in the second term: $(\lvert00\rangle+\lvert11\rangle)/\sqrt2$, the Bell state $\lvert\Phi^+\rangle$. With a second CNOT onto qubit 3: $(\lvert000\rangle+\lvert111\rangle)/\sqrt2$, the GHZ state. This is also the encoding circuit of the bit-flip code (10.1) applied to $\lvert+\rangle$.

**(c)** Write $\mathrm{CNOT}=\lvert0\rangle\langle0\rvert\otimes\mathbb 1+\lvert1\rangle\langle1\rvert\otimes X$ and use $X\lvert0\rangle\langle0\rvert X=\lvert1\rangle\langle1\rvert$.

- $X\otimes\mathbb 1$: $\mathrm{CNOT}(X\otimes\mathbb 1)\mathrm{CNOT}=\lvert0\rangle\langle1\rvert\otimes X+\lvert1\rangle\langle0\rvert\otimes X=X\otimes X$.
- $\mathbb 1\otimes X$: commutes with both terms, so it is unchanged, $\mathbb 1\otimes X$.
- $Z\otimes\mathbb 1$: $Z$ commutes with both projectors, so it is unchanged, $Z\otimes\mathbb 1$.
- $\mathbb 1\otimes Z$: $\lvert0\rangle\langle0\rvert\otimes Z+\lvert1\rangle\langle1\rvert\otimes XZX=\lvert0\rangle\langle0\rvert\otimes Z-\lvert1\rangle\langle1\rvert\otimes Z=Z\otimes Z$.

A bit flip on the control spreads to the target; a phase flip on the target spreads back to the control. Every two-qubit gate used to measure a check is therefore a path by which one fault becomes two.

**(d)** By (1.4) the errors add, so each rotation may err by $\epsilon=10^{-2}/10^6=10^{-8}$. Then $3\log_2(10^8)=79.7$, so 80 $T$ gates per rotation and $8.0\times10^7$ $T$ gates in total. The cost of synthesis grows only logarithmically with the accuracy demanded.

## Problem 2 ★ The Bernstein–Vazirani algorithm

**(a)** After the first Hadamards the state is $2^{-n/2}\sum_x\lvert x\rangle$. The phase oracle (3.2) multiplies $\lvert x\rangle$ by $(-1)^{f(x)}=(-1)^b(-1)^{s\cdot x}$. The second layer of Hadamards maps $\lvert x\rangle\to2^{-n/2}\sum_z(-1)^{x\cdot z}\lvert z\rangle$, so the amplitude of $\lvert z\rangle$ is

$$
\frac{(-1)^b}{2^n}\sum_x(-1)^{x\cdot(s\oplus z)}=(-1)^b\,\delta_{z,s},
$$

because the sum over $x$ of $(-1)^{x\cdot w}$ is $2^n$ when $w=0$ and zero otherwise (each bit of $x$ where $w$ has a 1 contributes a factor $1-1$). The final state is $(-1)^b\lvert s\rangle$ and the measurement returns $s$ with certainty.

**(b)** For $s=1011$, $(-1)^{s\cdot x}=(-1)^{x_1+x_3+x_4}$. The amplitude of $z$ is $\tfrac{1}{16}\sum_x(-1)^{x_1(1+z_1)+x_2z_2+x_3(1+z_3)+x_4(1+z_4)}$, which factorises into four sums over one bit each, $\tfrac12\sum_{x_l}(-1)^{x_l w_l}=\delta_{w_l,0}$. All four are nonzero only for $z_1=1,z_2=0,z_3=1,z_4=1$. The outcome is 1011. (A 16-dimensional numerical check gives probability 1.000 for outcome 11 in decimal.)

**(c)** Classically, $n+1$ queries: $f(0)=b$ and $f(e_l)=s_l\oplus b$ for the $n$ unit vectors $e_l$. No fewer will do. Each query returns one bit, a linear equation over $\mathbb F_2$ in the $n+1$ unknowns $(s,b)$. With $n$ equations there is a nonzero solution $(\delta s,\delta b)$ of the homogeneous system, and it cannot have $\delta s=0$, because then every equation would read $\delta b=0$. So two different strings $s$ remain consistent with the answers. If $b$ is known to be zero, $n$ queries are necessary and sufficient. The quantum algorithm uses one query: a separation of $n$ against 1, which is polynomial, not exponential.

**(d)** No. $b$ appears only as the global phase $(-1)^b$, which no measurement detects. To learn $b$ one extra classical query $f(0)$ is needed.

## Problem 3 ★★ The phase-estimation kernel

**(a)** Write $T=2^t$. The counting register in (4.3) is $T^{-1/2}\sum_{k=0}^{T-1}e^{2\pi i\varphi k}\lvert k\rangle$. The inverse QFT has matrix elements $\langle m\vert F^\dagger\vert k\rangle=T^{-1/2}e^{-2\pi imk/T}$, so the amplitude of outcome $m$ is

$$
\alpha_m=\frac1T\sum_{k=0}^{T-1}e^{2\pi ik\delta}=\frac1T\,\frac{e^{2\pi iT\delta}-1}{e^{2\pi i\delta}-1}=\frac{e^{i\pi(T-1)\delta}}{T}\,\frac{\sin(\pi T\delta)}{\sin(\pi\delta)},\qquad\delta=\varphi-\frac mT ,
$$

using $e^{ix}-1=2ie^{ix/2}\sin(x/2)$ in numerator and denominator. Squaring gives (4.4).

**(b)** $2^6\varphi=64\times0.3183=20.37$, so the nearest outcomes are $m=20$ ($\delta=0.00580$, $T\delta=0.3712$) and $m=21$ ($T\delta=-0.6288$).

$$
P(20)=\frac{\sin^2(0.3712\pi)}{64^2\sin^2(0.00580\pi)}=\frac{0.8454}{4096\times3.321\times10^{-4}}=0.621,\qquad P(21)=0.217 .
$$

The sum is 0.838, above the guaranteed $8/\pi^2=0.811$. The remaining 16 % is leakage into more distant bins, falling off as $1/(T\delta)^2$: the sidelobes of a rectangular window.

**(c)** $P(\text{best})$ is smallest when $\varphi$ lies exactly midway between two grid points, $T\lvert\delta\rvert=\tfrac12$. Then both neighbours have $P=1/[T^2\sin^2(\pi/2T)]\to4/\pi^2=0.405$ as $T\to\infty$ (0.40537 at $t=6$). This is the scalloping loss of a periodogram for a tone halfway between bins.

**(d)** From (4.5), $t=10+\lceil\log_2(2+1/0.02)\rceil=10+\lceil\log_252\rceil=10+6=16$. The controlled powers apply $U$ a total of $\sum_{m=0}^{15}2^m=2^{16}-1=65\,535$ times. With $t=n=10$ the only guarantee is that the two outcomes adjacent to $2^t\varphi$, both within $2^{-10}$ of $\varphi$, carry at least $8/\pi^2$ of the probability, so the failure probability can be as large as 0.19. Six extra qubits, and a 64-fold longer circuit, buy the reduction from 0.19 to 0.01.

**(e)** An energy $E$ gives eigenphase $\varphi=-E\tau/h \bmod 1$. A phase resolution $2^{-t}$ is an energy resolution $\delta E=h/(2^t\tau)=h/T_{\rm tot}$, where $T_{\rm tot}=2^t\tau$ is the longest controlled evolution (the total over all counting qubits is $(2^t-1)\tau$, essentially the same). For $\delta E=h\times1$ Hz, $T_{\rm tot}=1$ s. This is the Rayleigh criterion: a record of length $T$ resolves frequencies to $1/T$. The step $\tau$ plays the role of the sampling interval and sets the unaliased bandwidth $1/\tau$.

## Problem 4 ★★ Order finding and factoring for $N=35$

**(a)** Powers of 2 modulo 35: $2,4,8,16,32,29,23,11,22,9,18,1$. So $r=12$.

**(b)** $8192/12=682.67$, so $m_s=0,\ 683,\ 1365,\ 2048,\ 2731,\ 3413,\ 4096,\ 4779,\ 5461,\ 6144,\ 6827,\ 7509$. Exact peaks ($s=0,3,6,9$, where $8192s/12$ is an integer) have probability $1/12=0.0833$ each; the others have 0.0570 each at the nearest integer, by (4.4) with $T\lvert\delta\rvert=\tfrac13$ and the factor $1/r$. The nearest integers carry 0.789 of the probability in total. A single run yields $r$ when $\gcd(s,12)=1$: $s=1,5,7,11$, a fraction $\phi(12)/12=\tfrac13$.

**(c)** Euclid's algorithm on $(4779,8192)$: $8192=1\cdot4779+3413$; $4779=1\cdot3413+1366$; $3413=2\cdot1366+681$; $1366=2\cdot681+4$; $681=170\cdot4+1$; $4=4\cdot1$. So

$$
\frac{4779}{8192}=[0;1,1,2,2,170,4],\qquad\text{convergents }\ \frac11,\ \frac12,\ \frac35,\ \frac7{12},\ \frac{1193}{2045},\ \frac{4779}{8192} .
$$

The last convergent with denominator below 35 is $7/12$. Check: $2^{12}=4096=117\times35+1$. So $r=12$. The large partial quotient 170 is the signature of a good rational approximation: $\lvert4779/8192-7/12\rvert=4.1\times10^{-5}$, far inside the Legendre bound $1/(2\cdot12^2)=3.5\times10^{-3}$.

**(d)** $2731/8192=[0;2,1,2730]$ with convergents $\tfrac12,\ \tfrac13,\ \tfrac{2731}{8192}$. The candidate is 3, and $2^3=8\ne1$. The run fails because $s=4$ and $s/r=4/12=1/3$ in lowest terms: the factor $\gcd(4,12)=4$ has been cancelled. The second run gives $2048/8192=\tfrac14$ ($s=3$), candidate 4, and $2^4=16\ne1$. But $\operatorname{lcm}(3,4)=12$, and $2^{12}\equiv1$. Two failed runs have given $r$.

**(e)** $r=12$ is even, and $2^{6}=64\equiv29\pmod{35}$, which is not $-1\equiv34$. Then $\gcd(29-1,35)=\gcd(28,35)=7$ and $\gcd(29+1,35)=\gcd(30,35)=5$.

**(f)** Orders of the 24 units modulo 35 (computed by direct enumeration):

| Order $r$ | Number of bases | Reduction succeeds for | Why the others fail |
|---|---|---|---|
| 1 | 1 ($a=1$) | 0 | trivial |
| 2 | 3 ($a=6,29,34$) | 2 | $a=34\equiv-1$ |
| 3 | 2 | 0 | $r$ odd |
| 4 | 4 | 4 | |
| 6 | 6 | 4 | two have $a^3\equiv-1$ |
| 12 | 8 | 8 | |
| Total | 24 | 18 | |

The success fraction is $18/24=0.75$, above the bound $1-2^{-(m-1)}=\tfrac12$ for $m=2$ prime factors. (For $N=21$ the bound is attained, 6 of 12.)

## Problem 5 ★★ Grover's algorithm: exact cases, overshoot and an unknown number of solutions

**(a)** $M=N/4$ gives $\sin\theta=\tfrac12$, $\theta=\pi/6$, and after one iteration the angle is $3\theta=\pi/2$: $P=\sin^2(\pi/2)=1$. For $N=4$ with item $w$ marked: all amplitudes start at $\tfrac12$. The oracle makes the marked one $-\tfrac12$. The mean amplitude is $(3\times\tfrac12-\tfrac12)/4=\tfrac14$. Reflection about $\lvert s\rangle$ sends each amplitude $\alpha$ to $2\bar\alpha-\alpha$: unmarked $\tfrac12-\tfrac12=0$, marked $\tfrac12+\tfrac12=1$. The state is exactly $\lvert w\rangle$.

**(b)** $\theta=\arcsin(1/\sqrt8)=0.3614$ rad. $P(k)=\sin^2[(2k+1)\theta]$: $P(1)=0.781$, $P(2)=0.945$, $P(3)=0.330$. (As rationals: $25/32$, $121/128$, $169/512$.) Two iterations are optimal, and a third makes things worse than one.

**(c)** $\theta=\arcsin(2^{-10})=9.766\times10^{-4}$ rad; $\pi/4\theta-\tfrac12=803.7$, so $k_{\rm opt}=804$ and $P=1-2.4\times10^{-7}$. With 1608 iterations the angle is $(3217)\theta=3.1416$ rad, almost exactly $\pi$, and $P=8.9\times10^{-11}$: the state has rotated through the target and back to the unmarked subspace. Knowing when to stop is part of the algorithm.

**(d)** With $M=4$, $\theta_4=\arcsin(2\times2^{-10})\approx2\theta$, so 804 iterations rotate by about $\pi$: $P=9.8\times10^{-7}$. The correct count is $k_{\rm opt}=\operatorname{round}(\pi/4\theta_4-\tfrac12)=402$, giving $P=0.999998$. Having more solutions than expected is as harmful as running too long.

**(e)** Choose $k$ uniformly at random from $\{0,\dots,K-1\}$. Averaging (6.3) with $\sin^2x=(1-\cos2x)/2$ and summing the geometric series,

$$
\bar P=\frac1K\sum_{k=0}^{K-1}\sin^2[(2k+1)\theta]=\frac12-\frac{\sin(4K\theta)}{4K\sin(2\theta)} .
$$

If $K\ge1/\sin2\theta$ the second term is at most $\tfrac14$ in magnitude, so $\bar P\ge\tfrac14$. Taking $K=\lceil\sqrt N\,\rceil$ satisfies this for every $1\le M\le3N/4$, so each attempt costs at most $\sqrt N$ queries and succeeds with probability at least $\tfrac14$; four attempts are expected. Increasing $K$ geometrically from 1 (Boyer, Brassard, Høyer and Tapp 1998) finds a solution in expected $O(\sqrt{N/M})$ queries without knowing $M$. Alternatively, estimate $M$ first by amplitude estimation (Section 6.2).

## Problem 6 ★★ Grover's algorithm against AES and SHA-256 with a depth limit

**(a)** $k_{\rm opt}=(\pi/4)2^{64}=1.449\times10^{19}$ iterations $=2^{63.7}$. At 1 µs each: $1.449\times10^{13}$ s $=4.59\times10^5$ years. With $S=10^6$ machines the time falls by $\sqrt S=10^3$ to 459 years. For one machine to finish in 10 years, $t_{\rm iter}=3.156\times10^8\ \mathrm s/1.449\times10^{19}=2.2\times10^{-11}$ s, 22 ps per full error-corrected AES evaluation, some $10^4$ to $10^5$ times shorter than a single surface-code cycle on the fastest hardware.

**(b)** Each machine searches $N/S$ keys in $D=(\pi/4)\sqrt{N/S}$ iterations, so

$$
S=\Big(\frac\pi4\Big)^2\frac{N}{D^2},\qquad\text{total iterations}=SD=\Big(\frac\pi4\Big)^2\frac ND .
$$

AES-128, $D=2^{40}$: $S=0.617\times2^{128-80}=2^{47.3}$ machines ($1.7\times10^{14}$), total $2^{87.3}$ iterations. Each machine runs for $2^{40}$ µs, 13 days.

AES-128, $D=2^{64}$: the formula gives $S=0.617<1$. The limit does not bind: one machine, $2^{63.7}$ iterations, as in (a).

Halving the allowed depth doubles the total work. Limiting depth by a factor $f$ below the sequential optimum costs a factor $f$ in total gates and $f^2$ in machines.

**(c)** SHA-256 preimage, $N=2^{256}$. $D=2^{64}$: $S=2^{127.3}$ machines, total $2^{191.3}$ iterations. $D=2^{96}$: $S=2^{63.3}$ machines, total $2^{159.3}$ iterations, each machine running for $2^{96}$ µs $=2.5\times10^{15}$ years.

**(d)** $k_{\rm opt}=(\pi/4)2^{128}=2.67\times10^{38}$ iterations, $8.5\times10^{24}$ years, $6\times10^{14}$ times the age of the universe.

**(e)** AES-256 and SHA-256 preimage resistance are beyond any quantum attack of this kind by tens of orders of magnitude, with or without a depth limit. AES-128 is not broken either: the unconstrained attack needs hundreds of thousands of years of uninterrupted coherent computation at an optimistic clock rate, and bringing the time down to something an attacker could wait for needs $10^{11}$ or more large fault-tolerant machines. This is why NIST continues to accept AES-128 (its category 1 is *defined* as "at least as hard as AES-128 key search"). The case for AES-256 is margin against unknown cryptanalysis and the fact that it costs almost nothing, not a concrete Grover attack. The decision that matters is replacing the public-key algorithms that deliver the AES key.

## Problem 7 ★★ Trotter error for a detuned, driven superconducting qubit

**(a)** $H=\tfrac{\hbar}{2}(\Omega X+\Delta Z)=\tfrac{\hbar\Omega_{\rm eff}}{2}\,\hat{\mathbf n}\cdot\boldsymbol\sigma$ with $\Omega_{\rm eff}=\sqrt{\Omega^2+\Delta^2}=2\pi\times14.14$ MHz and $\hat{\mathbf n}=(1,0,1)/\sqrt2$. By (1.1), $U(t)=R_{\hat{\mathbf n}}(\theta)$ with $\theta=\Omega_{\rm eff}t=\sqrt2\times2\pi=8.886$ rad (1.414 turns). Starting from $\lvert0\rangle$,

$$
P_1=\lvert\langle1\vert U\vert0\rangle\rvert^2=n_x^2\sin^2\frac\theta2=\frac12\sin^2(4.443)=0.465 .
$$

This is the detuned Rabi formula of [Module 08](../08-time-dependent-dynamics/README.md): the population never exceeds $\Omega^2/\Omega_{\rm eff}^2=\tfrac12$.

**(b)** $[A,B]=\tfrac{\hbar^2\Omega\Delta}{4}[X,Z]=\tfrac{\hbar^2\Omega\Delta}{4}(-2iY)$, so $\lVert[A,B]\rVert=\hbar^2\Omega\Delta/2$. Then (7.2) reads

$$
\text{error}\le\frac{t^2}{2r\hbar^2}\cdot\frac{\hbar^2\Omega\Delta}{2}=\frac{(\Omega t)(\Delta t)}{4r}=\frac{(2\pi)^2}{4r}=\frac{9.87}{r} .
$$

For $10^{-3}$: $r\ge9870$.

**(c)** $[Z,[Z,X]]=[Z,2iY]=2i(-2iX)=4X$ and $[X,[X,Z]]=[X,-2iY]=-2i(2iZ)=4Z$. So $\lVert[B,[B,A]]\rVert=(\hbar\Delta/2)^2(\hbar\Omega/2)\times4=\hbar^3\Delta^2\Omega/2$ and $\lVert[A,[A,B]]\rVert=\hbar^3\Omega^2\Delta/2$. With $\Omega=\Delta$, (7.3) gives

$$
\text{error}\le\frac{t^3}{r^2}\Big(\frac{\Omega^3}{24}+\frac{\Omega^3}{48}\Big)=\frac{(\Omega t)^3}{16r^2}=\frac{(2\pi)^3}{16r^2}=\frac{15.5}{r^2} .
$$

For $10^{-3}$: $r\ge\sqrt{15\,503}=124.5$, so $r=125$.

**(d)**

```python
import numpy as np
from scipy.linalg import expm
X = np.array([[0, 1], [1, 0]], complex); Z = np.diag([1, -1]).astype(complex)
Om = 2 * np.pi * 10e6; t = 100e-9          # rad/s, s
A, B = Om / 2 * X, Om / 2 * Z              # H / hbar
U = expm(-1j * (A + B) * t)
norm = lambda M: np.linalg.norm(M, 2)
def e1(r): return norm(np.linalg.matrix_power(expm(-1j*A*t/r) @ expm(-1j*B*t/r), r) - U)
def e2(r): return norm(np.linalg.matrix_power(
    expm(-1j*A*t/(2*r)) @ expm(-1j*B*t/r) @ expm(-1j*A*t/(2*r)), r) - U)
print(e1(100), e2(100), e1(2142), e2(67))
```

| | Actual error at $r=100$ | Bound at $r=100$ | Actual minimum $r$ for $10^{-3}$ | $r$ from the bound |
|---|---|---|---|---|
| First order | $2.14\times10^{-2}$ | $9.87\times10^{-2}$ | 2142 | 9870 |
| Second order | $4.36\times10^{-4}$ | $1.55\times10^{-3}$ | 67 | 125 |

The first-order bound is loose by a factor 4.6 in error (and in $r$). The second-order bound is loose by 3.6 in error, 1.9 in $r$. The actual errors follow $2.14/r$ and $4.36/r^2$: the scaling of the bounds is right and the prefactors are pessimistic, the same finding as script 03 for the spin chain.

**(e)** For one qubit the exact propagator is a single rotation, known in closed form, so nothing is gained by splitting it into 67 pairs of rotations. The product formula earns its keep when $H$ is a sum of many local terms on $n$ qubits: each $e^{-iH_j\tau/\hbar}$ is a small circuit, while $e^{-iHt/\hbar}$ is a $2^n\times2^n$ matrix that cannot be computed, let alone compiled.

## Problem 8 ★★ Knill–Laflamme conditions: the bit-flip code and the $[[4,2,2]]$ code

**(a)** $E_a^\dagger E_b$ is $\mathbb 1$ (when $a=b$), a single $X_i$, or a pair $X_iX_j$. A single flip or a pair of flips takes $\lvert000\rangle$ to a state of weight 1 or 2, orthogonal to both $\lvert000\rangle$ and $\lvert111\rangle$, and likewise for $\lvert111\rangle$. So $PE_a^\dagger E_bP=0$ for $a\ne b$ and $=P$ for $a=b$:

$$
c_{ab}=\delta_{ab},\qquad a,b\in\{\mathbb 1,X_1,X_2,X_3\} .
$$

$c$ has full rank, so the code is non-degenerate for this set: the four errors lead to four mutually orthogonal subspaces, labelled by the four syndromes.

**(b)** $Z_1\lvert000\rangle=\lvert000\rangle$ and $Z_1\lvert111\rangle=-\lvert111\rangle$, so $PZ_1P=\lvert000\rangle\langle000\rvert-\lvert111\rangle\langle111\rvert$. This is not a multiple of $P$: the diagonal elements differ between the codewords. The environment that applies $Z_1$ learns, in effect, which codeword was present. $Z_1$ is the logical $\bar Z$, of weight 1.

**(c)** $n=4$ with two independent generators gives $k=4-2=2$ encoded qubits. A single-qubit $X_i$ shares one qubit with $ZZZZ$ and anticommutes with it; $Z_i$ anticommutes with $XXXX$; $Y_i$ with both. By Section 10.4 an error that anticommutes with a generator has $PEP=0$: detected. But $X_1$ and $X_2$ give the same syndrome ($ZZZZ=-1$, $XXXX=+1$), and their product $X_1X_2$ commutes with both generators without belonging to the stabiliser group $\{\mathbb 1,XXXX,ZZZZ,YYYY\}$. It is a logical operator, so $PX_1X_2P$ is not proportional to $P$ and (10.4) fails for the set $\{X_1,X_2\}$: correcting "as if $X_1$" when the error was $X_2$ applies a logical operator. The smallest logical operators have weight 2, so $d=2$: the code is $[[4,2,2]]$, detecting one error and correcting none.

**(d)** If qubit 1 is known to be lost, the possible errors are $\{\mathbb 1,X_1,Y_1,Z_1\}$ (any operation on qubit 1 is a combination of these). The products $E_a^\dagger E_b$ for $a\ne b$ are, up to phase, single-qubit Paulis on qubit 1, all of which are detected by (c). So $PE_a^\dagger E_bP=\delta_{ab}P$ and the four errors are correctable. Recovery: insert a fresh qubit in any state at position 1, measure $XXXX$ and $ZZZZ$, and apply

| $XXXX$ | $ZZZZ$ | Correction |
|---|---|---|
| $+1$ | $+1$ | none |
| $+1$ | $-1$ | $X_1$ |
| $-1$ | $+1$ | $Z_1$ |
| $-1$ | $-1$ | $Y_1$ |

The syndrome measurement projects the arbitrary state of the replacement qubit onto one of the four cases. A distance-$d$ code corrects $d-1$ erasures against $\lfloor(d-1)/2\rfloor$ unlocated errors, which is the advantage erasure qubits exploit (Section 11).

**(e)** The code space has dimension 2, and $1+3n$ orthogonal copies of it must fit in $2^n$ dimensions: $2(1+3n)\le2^n$. For $n=4$: $26>16$, impossible. For $n=5$: $32\le32$, with equality. The $[[5,1,3]]$ code is "perfect": its 16 syndromes are exactly used up by the identity and the 15 single-qubit errors. Degenerate codes can in principle evade this counting, but no $[[4,1,3]]$ code exists.

## Problem 9 ★★ The Steane code: syndromes, failure probability and a transversal gate

**(a)** $Y_5=iX_5Z_5$. The $Z$-type checks see the $X_5$ part: the syndrome is column 5 of $H_{\rm Ham}$, $(1,0,1)^{\mathsf T}$, which read with the first row least significant is $1+4=5$. The $X$-type checks see the $Z_5$ part and give the same column, 5. The decoder applies $X_5$ and $Z_5$, which is $Y_5$ up to a phase. Both syndromes equal to 5 means "a $Y$ on qubit 5".

**(b)** The syndrome of $X_1X_2$ is column 1 plus column 2 modulo 2: $(1,0,0)+(0,1,0)=(1,1,0)$, which is column 3. The decoder applies $X_3$, and the net operator is $X_1X_2X_3$. It has zero syndrome: its support $\{1,2,3\}$ meets the three rows of $H_{\rm Ham}$ (supports $\{1,3,5,7\}$, $\{2,3,6,7\}$, $\{4,5,6,7\}$) in 2, 2 and 0 qubits. It is not a stabiliser, because every non-trivial $X$-type stabiliser is a sum of rows of $H_{\rm Ham}$ and has weight 4. It anticommutes with $\bar Z=Z^{\otimes7}$ (overlap 3, odd). Indeed $X_1X_2X_3=\bar X\cdot X_4X_5X_6X_7$, and $X_4X_5X_6X_7$ is the third generator. The decoder has completed two errors into a logical $\bar X$.

**(c)** By (b) and its $Z$ counterpart, a weight-2 error fails exactly when its $X$ part has weight 2 or its $Z$ part has weight 2 (any two columns of $H_{\rm Ham}$ are distinct, so every weight-2 pattern is miscorrected into a weight-3 logical operator). For an error $P_iP_j$ with $P\in\{X,Y,Z\}$: the $X$ part has weight 2 when both are in $\{X,Y\}$ (4 of 9 combinations), the $Z$ part when both are in $\{Y,Z\}$ (4 of 9), and both when the error is $YY$ (1). So $4+4-1=7$ of the 9 combinations fail, on each of $\binom72=21$ pairs: 147 of 189. Each weight-2 error has probability $(p/3)^2(1-p)^5$, so

$$
P_L\approx147\,\frac{p^2}{9}=16.3\,p^2 ,
$$

as script 04 finds by enumeration. The two errors that are harmless are $X_iZ_j$ and $Z_iX_j$: one error of each type, each corrected independently.

**(d)** $p^*\approx1/c=9/147=0.061$, against the exact 0.0811. The estimate is low because the next term is negative: expanding the exact polynomial, $P_L=16.33\,p^2-56.0\,p^3+\dots$ (the factor $(1-p)^5$ on the weight-2 term outweighs the weight-3 failures). Solving $16.33p-56.0p^2=1$ already gives 0.087. Quoting $1/c$ as "the threshold" from a leading-order count is a common shortcut and here errs by a quarter.

**(e)** $S^{\otimes7}$ multiplies a basis state of Hamming weight $w$ by $i^w$. On $\lvert0_L\rangle$ the weights are 0 and 4: $i^0=i^4=1$, so $\lvert0_L\rangle\to\lvert0_L\rangle$. On $\lvert1_L\rangle$ they are 3 and 7: $i^3=i^7=-i$, so $\lvert1_L\rangle\to-i\lvert1_L\rangle$. The code space is preserved and the logical action is

$$
\begin{pmatrix}1&0\\0&-i\end{pmatrix}=\bar S^\dagger ,
$$

so $(S^\dagger)^{\otimes7}$ is the logical $S$. The construction works because all codeword weights within each logical state agree modulo 4. For $T^{\otimes7}$ the phases are $e^{i\pi w/4}$, and weights 0 and 4 give $+1$ and $-1$: the superposition inside $\lvert0_L\rangle$ is scrambled and the state leaves the code space (script 04 finds 44 % leakage on $\lvert+_L\rangle$). A transversal $T$ needs weights that agree modulo 8, which the 15-qubit Reed–Muller code of Section 10.8 provides.

## Problem 10 ★★ Two surface-code experiments and the size of a one-hour memory

**(a)** $\Lambda=3.028/2.914=1.039$. From $\varepsilon_5=2.914\times10^{-2}$ to $10^{-6}$ needs $\ln(2.914\times10^4)/\ln1.039=10.28/0.0384=267.9$, so 268 steps of $d\to d+2$: $d=5+536=541$ and $2d^2-1=585\,361$ physical qubits for one logical qubit. A device barely below threshold is of no practical use; the 2023 result mattered as a sign change, not as a design point.

**(b)** Survival through $n$ cycles has probability $(1-\varepsilon_7)^n\ge0.99$, so $n\le\ln0.99/\ln(1-1.43\times10^{-3})=7.02$: 7 cycles, 7.7 µs.

**(c)** One hour is $3600/1.1\times10^{-6}=3.27\times10^9$ cycles, so $\varepsilon\le0.01/3.27\times10^9=3.06\times10^{-12}$ per cycle. From $\varepsilon_7$: $\ln(1.43\times10^{-3}/3.06\times10^{-12})/\ln2.14=19.96/0.761=26.2$, so 27 steps, $d=7+54=61$, and $2\times61^2-1=7441$ physical qubits.

**(d)** $\Lambda=4$: $19.96/1.386=14.4$, 15 steps, $d=37$, 2737 qubits. $\Lambda=10$: $19.96/2.303=8.7$, 9 steps, $d=25$, 1249 qubits. Halving the physical error rate (roughly $\Lambda\to4$) cuts the overhead by a factor 2.7, and a further factor 2.5 in $\Lambda$ by another 2.2.

**(e)** One burst per hour is one per $3.27\times10^9$ cycles: $3.1\times10^{-10}$ per cycle, consistent with the observed repetition-code floor near $10^{-10}$. That is 100 times larger than the $3\times10^{-12}$ required in (c). No increase in code distance helps, because a burst that affects many qubits at once violates the independence assumption behind (10.8). On this hardware a one-hour memory with 99 % reliability is not available at any $d$ until the bursts are suppressed or made detectable. The extrapolation in (c) is a statement about the code, conditional on the noise staying uncorrelated down to $10^{-12}$.

## Problem 11 ★★ RSA-2048 against a 256-bit elliptic curve, and Mosca's inequality

**(a)**

| $n$ (bits) | Toffolis, $0.3n^3$ | Logical qubits, $3n$ |
|---|---|---|
| 1024 | $3.2\times10^8$ | 3072 |
| 2048 | $2.6\times10^9$ | 6144 |
| 3072 | $8.7\times10^9$ | 9216 |
| 4096 | $2.1\times10^{10}$ | 12 288 |

Doubling the modulus multiplies the attacker's gate count by 8 and qubit count by 2. The defender's private-key operation (a modular exponentiation) also scales as about $n^3$, a factor 8. Attacker and defender pay the same polynomial, so key length buys no security margin against Shor's algorithm. Against the classical number field sieve the same doubling raises the attack cost by a factor of order $2^{40}$, which is what key lengths were designed around.

**(b)** $9.2\times12.07$ h $=111.0$ h $=4.00\times10^5$ s (4.63 days), so the average rate is $6.5\times10^9/4.00\times10^5\ \mathrm s=1.6\times10^4$ Toffolis per second, one every 62 µs. At that rate $9\times10^7$ Toffolis take $5.5\times10^3$ s, about 92 minutes. The Google paper's "minutes" corresponds to a higher rate of magic-state production on a machine of up to half a million qubits; the point is that the answer is between minutes and hours, not days.

**(c)** $6.5\times10^9/9\times10^7=72$. The naive cubic ratio is $(2048/256)^3=512$, seven times larger. The elliptic-curve circuit costs more per bit cubed because each of its roughly $2n$ group operations is a point addition, needing several modular multiplications and a modular inversion, where factoring needs one modular multiplication; and the factoring circuit has had more optimisation, including the 2025 arithmetic that is specific to it. Classically the curve is stronger because the only attacks on it are generic square-root algorithms costing $\sqrt{2^{256}}=2^{128}$, while factoring has the sub-exponential number field sieve, so RSA needs much longer keys for the same security. Shor's algorithm removes that distinction: both problems become polynomial in the bit length, and the system with the shorter keys is then the cheaper target, in gates (by about 70) and in logical qubits (1200 against 1400 to 1600).

**(d)** A cycle 1000 times longer turns 4.63 days into 4630 days, 12.7 years. Quoting 97 days therefore implies about $4630/97\approx48$ times more work done per code cycle: many logical operations in parallel, enabled by the reconfigurable connectivity and transversal gates of atom arrays, at the price of more qubits. Slow-clock platforms are viable for this task only through parallelism.

**(e)** By (13.1), data sent while the old key agreement is still in use (up to $y=5$ years from now) and needing 15 years of confidentiality are exposed if $z<x+y=20$ years. For data transmitted last year, $y$ is irrelevant: the ciphertext and the key exchange are already recorded, and the data are exposed if a quantum computer arrives before their confidentiality expires, $z<14$ years from now. Nothing done today protects them; migration only stops the accumulation. For signatures on software updates the reasoning differs. A signature cannot be forged retroactively to any effect: it must be forged while devices still accept the old public key. The condition is that the old verification keys are retired from every device before $z$, so what matters is the device lifetime and whether the trust anchor can be updated in the field. If the root key is fixed in hardware with a 20-year life, the signature migration is as urgent as the encryption one.

## Problem 12 ★★ Eight claims to criticise

**(a)** A superposition over all inputs is easy to prepare, and one application of $U_f$ does compute $f$ on every branch. But a measurement returns one branch, chosen at random (Section 1.3, Holevo bound). Speed-ups need interference that concentrates amplitude on the answer, and that needs structure. For unstructured search the BBBV theorem (Section 6.2, eq. 6.5) proves $\Omega(\sqrt N)$ queries are required, so brute-force search of $2^n$ candidates takes $2^{n/2}$ steps: still exponential. NP-complete problems are not believed to be in BQP (Section 2).

**(b)** The claim confuses physical and logical qubits. The 1400 are error-corrected logical qubits with error rates near $10^{-15}$ per cycle, each made of roughly a thousand physical qubits at error rate $10^{-3}$ (Worked examples 3 and 5), sustained through $6.5\times10^9$ Toffoli gates. Existing processors have of order 100 qubits at the required fidelity and have demonstrated a logical memory at $10^{-3}$ per cycle (Section 12.2). The gap is three to four orders of magnitude in qubits and nine or more in logical error rate. It may close faster than expected, but not by adding qubits alone.

**(c)** The arithmetic $\sqrt{2^{128}}=2^{64}$ is right and the conclusion is wrong. DES fell to $2^{56}$ operations done in parallel on cheap classical hardware. Grover's $2^{64}$ iterations must be run in sequence on one coherent, error-corrected register, each iteration a full reversible AES evaluation; at a microsecond each this takes $4.6\times10^5$ years, and $S$ machines reduce the time only by $\sqrt S$ (eq. 6.6, Problem 6). Counting gates under a depth limit, NIST puts the attack between $2^{74}$ and $2^{130}$ quantum gates.

**(d)** HHL returns a quantum state proportional to the solution, with cost linear in the condition number, and requires the right-hand side and matrix to be loaded efficiently (Section 8.2). In full-waveform inversion the model is a table of $10^9$ numbers (no efficient loading), the discretised wave operator has $\kappa\propto N^{2/3}$ in three dimensions (so the cost is polynomial in $N$, not logarithmic), the data are individual wavefield amplitudes of magnitude $N^{-1/2}$ (costing $\sqrt N$ repetitions each), and the gradient has $N$ components (Section 8.3). Each item restores polynomial scaling, with the large constant overhead of error correction. No end-to-end advantage has been shown.

**(e)** Both objections are answered by syndrome measurement (Section 10.1). The checks measure joint parities such as $Z_1Z_2$, whose outcomes depend on the error and not on the encoded amplitudes, so the superposition survives. And the measurement projects a continuous error, such as a small rotation, onto one of a finite set of Pauli errors: a code that corrects $X$, $Y$ and $Z$ on a qubit corrects any operation on that qubit, by linearity (eq. 10.4 and the proof following it). Below-threshold operation has been demonstrated experimentally (Section 12.2).

**(f)** H$_2$ in a minimal basis is a two-qubit problem solvable by hand, so the result is a calibration, not evidence of scaling. Three obstacles grow with size (Section 9): the number of shots scales as $\lambda^2/\epsilon^2$, of order $10^{10}$ per energy evaluation for FeMoco (Worked example 4); gradients vanish exponentially with qubit number for expressive circuits (eq. 9.2); and without error correction a circuit of $G$ gates retains fidelity $(1-p)^G$, which limits depth to about $1/p\sim10^3$ gates, far below what a FeMoco ansatz needs. The credible route is phase estimation on a fault-tolerant machine with $10^9$ to $10^{10}$ Toffolis, and even there the initial-state overlap is unproven (Section 7.3).

**(g)** The classical simulations refuted a specific claim: that a specific 53-qubit noisy sampling task would take 10 000 years classically. They exploited the low fidelity (about 0.2 %) of the experiment and improved tensor-network methods. That says nothing about fault-tolerant algorithms such as Shor's, whose advantage rests on different evidence, and later sampling experiments (Section 12.1) have not been reproduced classically. The fair lesson is that advantage claims for noisy devices are comparisons with the best classical algorithm known at the time and are perishable, and that an advantage without error correction is confined to a narrow window.

**(h)** QKD distributes keys between two points joined by an optical link. It needs an authenticated classical channel, which requires either a pre-shared secret or a signature scheme, and a quantum-safe signature scheme is PQC. It provides no signatures, so it cannot secure software updates, certificates or identities; it does not cover data at rest or endpoints; and it does not reach users without dedicated hardware (Section 13.5). Its security proofs concern ideal devices, and implementations have been attacked through side channels. It can add a layer to particular links. It cannot replace the migration.

## Problem 13 ★★★ How many counting qubits does order finding need?

**What was added.** The following cell, appended to `01_statevector_simulator.py` (it uses the script's `order`, `shor_exact`, `shor_distribution`, `gcd`, `Fraction` and `np`). It takes about 20 s.

```python
# %% [markdown]
# ## Extension (Problem 13): success probability against the number of counting qubits

# %%
from math import lcm


def candidates(t, N):
    """Denominator of the best approximation to m/2^t with denominator < N, for every m."""
    return np.array([1 if m == 0 else Fraction(m, 2**t).limit_denominator(N - 1).denominator
                     for m in range(2**t)])


for N_x, a_x in ((21, 2), (35, 2)):
    n_x, r_x = int(np.ceil(np.log2(N_x))), order(a_x, N_x)
    print(f"N = {N_x}, a = {a_x}, r = {r_x}")
    for t_x in range(n_x - 2, 2 * n_x + 4):
        p_m = shor_exact(r_x, t_x)
        den = candidates(t_x, N_x)
        p_den = {int(d): p_m[den == d].sum() for d in np.unique(den)}  # distribution of candidates
        one = p_den.get(r_x, 0.0)
        two = sum(p1 * p2 for d1, p1 in p_den.items() for d2, p2 in p_den.items()
                  if lcm(d1, d2) == r_x)
        three = sum(p1 * p2 * p3 for d1, p1 in p_den.items() for d2, p2 in p_den.items()
                    for d3, p3 in p_den.items() if lcm(d1, d2, d3) == r_x)
        print(f"  t = {t_x:2d}: one run {one:.4f}, two runs {two:.4f}, three runs {three:.4f}")
    ideal = [r_x // gcd(s, r_x) for s in range(r_x)]  # candidate when the peak is exact
    i1 = np.mean([d == r_x for d in ideal])
    i2 = np.mean([lcm(d1, d2) == r_x for d1 in ideal for d2 in ideal])
    i3 = np.mean([lcm(d1, d2, d3) == r_x for d1 in ideal for d2 in ideal for d3 in ideal])
    print(f"  ideal: {i1:.4f}, {i2:.4f}, {i3:.4f}")

assert np.allclose(shor_distribution(2, 35, 13), shor_exact(12, 13), atol=1e-10)  # 19 qubits
```

**(a), (b) Results.**

| $t$ | $N=21$: one run | two runs | three runs | $N=35$: one run | two runs | three runs |
|---|---|---|---|---|---|---|
| 5 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |
| 6 | 0.000 | 0.076 | 0.084 | 0.000 | 0.000 | 0.000 |
| 7 | 0.228 | 0.430 | 0.483 | 0.000 | 0.076 | 0.084 |
| 8 | 0.285 | 0.550 | 0.657 | 0.228 | 0.430 | 0.483 |
| 9 | 0.308 | 0.606 | 0.744 | 0.285 | 0.548 | 0.653 |
| 10 | 0.322 | 0.639 | 0.797 | 0.304 | 0.596 | 0.729 |
| 11 | 0.328 | 0.653 | 0.820 | 0.318 | 0.629 | 0.782 |
| 12 | 0.331 | 0.660 | 0.832 | 0.326 | 0.648 | 0.812 |
| 13 | 0.332 | 0.663 | 0.837 | 0.329 | 0.657 | 0.827 |
| 14 | | | | 0.331 | 0.662 | 0.835 |
| 15 | | | | 0.332 | 0.664 | 0.839 |

Blank cells are values of $t$ outside the requested range $n-2\le t\le2n+3$ for that $N$. The rows $t=3,4$ (for $N=21$) and $t=4$ (for $N=35$) are identically zero and are omitted. The text's choice $t=2n+1$ is $t=11$ for $N=21$ and $t=13$ for $N=35$. The $t=11$ entry, 0.328, is the value script 01 prints.

**(c) Ideal values.** With exact peaks, $s$ is uniform on $0,\dots,r-1$ and the candidate is $r/\gcd(s,r)$. For both $r=6$ and $r=12$: one run $\phi(r)/r=0.3333$, two runs 0.6667, three runs 0.8426. The table converges to these from below.

**(d)** The gate-level simulation of $N=35$ with $13+6=19$ qubits agrees with `shor_exact` to $4\times10^{-14}$.

**Discussion.** *Where it starts.* A single run works once $s/r$ is the unique best approximation to $m/2^t$ among fractions with denominator below $N$. Two such fractions differ by at least $1/(rN)$, and the measured value is within $2^{-(t+1)}$ of $s/r$, so $2^t>rN$ suffices. For $N=21$, $rN=126$ and the first working value is $t=7$ ($2^7=128$). For $N=35$, $rN=420$; the condition is sufficient and not necessary, and the algorithm already succeeds 23 % of the time at $t=8$ ($256$), where some but not all outcomes near a peak round correctly. Below $2^t\approx r^2$ the grid of outcomes is coarser than the spacing, of order $1/r^2$, between fractions with denominators up to $r$, and no post-processing of one run can identify $s/r$.

*What more qubits buy.* Beyond the onset the gain is slow: from 0.285 to 0.332 over five more qubits for $N=21$. Additional counting qubits narrow the peaks relative to the spacing of candidate fractions, raising the share of outcomes that round to the correct fraction from about 68 % towards 100 % of the ideal $\phi(r)/r$. Going past $2n+1$ gains about 1 %.

*Necessary or sufficient.* $t=2n+1$ is what guarantees $2^t>2N^2>rN$ for every possible $r<N$, since $r$ is unknown in advance. It is sufficient, and for small $r$ generous. Each counting bit costs a controlled modular multiplication, the expensive part of the circuit, so the trade is real: one can use fewer counting bits and more runs, combining the outcomes of several runs by lattice methods instead of continued fractions (Seifert 2001; Ekerå and Håstad 2017). The resource estimates of Section 12.3 use that trade. Repetition is also cheaper than it looks: the lcm of two runs already succeeds two times in three.

## Problem 14 ★★★ The Shor code under depolarising and biased noise

**(a) By hand.** *Bit flips.* Each block is a three-qubit repetition code. One $X$ in a block is corrected. Two $X$s in the same block are completed by the majority vote to $XXX$ on the block, which multiplies $(\lvert000\rangle\pm\lvert111\rangle)$ by $\pm1$: it is the logical $\bar Z$, a failure. Two $X$s in different blocks are both corrected. *Phase flips.* $Z_iZ_j$ within one block is a stabiliser and does nothing. One $Z$ in each of two different blocks makes those two blocks odd; the checks single out the *third* block as the odd one out, the decoder flips it, and all three blocks are then flipped: $Z_1Z_4Z_7$, the logical $\bar X$, a failure.

So a weight-2 error $P_iP_j$ fails when $i,j$ are in the same block and both Paulis contain $X$ (4 of the 9 combinations from $\{X,Y,Z\}^2$), or in different blocks and both contain $Z$ (4 of 9). There are $3\times3=9$ same-block pairs and $36-9=27$ different-block pairs:

$$
9\times4+27\times4=144\ \text{of }324,\qquad P_L\approx144\,\frac{p^2}{9}=16.0\,p^2 .
$$

The Steane code has $16.3\,p^2$ with seven qubits. The Shor code uses two more qubits for no better leading term: its degeneracy helps (same-block $ZZ$ is harmless) but its weak direction, three blocks against phase flips, hurts as much.

**(b) Enumeration.** A Pauli error is a pair of 9-bit patterns $(x,z)$. The decoder acts on $x$ and $z$ separately; the residual operator commutes with every check, and it is a logical operator exactly when its $X$ part has odd weight (anticommutes with $Z^{\otimes9}$) or its $Z$ part has odd weight (anticommutes with $X^{\otimes9}$).

```python
"""Problem 14: exact failure probability of the nine-qubit Shor code."""
import numpy as np
from scipy.optimize import brentq

idx = np.arange(512)                                    # a 9-bit pattern of X (or of Z) errors
bits = ((idx[:, None] >> np.arange(9)) & 1).astype(np.uint8)
weight = bits.sum(1)

# bit flips: majority vote in each block leaves 000 or 111 in that block
x_res = np.repeat(np.stack([bits[:, 3*k:3*k+3].sum(1) >= 2 for k in range(3)], 1), 3, axis=1)
# phase flips: only the parity of Z in each block matters; the two X checks compare blocks
par = np.stack([bits[:, 3*k:3*k+3].sum(1) % 2 for k in range(3)], 1)
s1, s2 = par[:, 0] ^ par[:, 1], par[:, 1] ^ par[:, 2]
z_res = bits.copy()
z_res[(s1 == 1) & (s2 == 0), 0] ^= 1                    # block 1 is the odd one out
z_res[(s1 == 1) & (s2 == 1), 3] ^= 1                    # block 2
z_res[(s1 == 0) & (s2 == 1), 6] ^= 1                    # block 3
# the residual commutes with every check; it is a logical operator iff it anticommutes
# with Z^(x9) (odd X weight) or with X^(x9) (odd Z weight)
x_fail = (x_res.sum(1) % 2).astype(bool)
z_fail = (z_res.sum(1) % 2).astype(bool)

w = np.bitwise_count((idx[:, None] | idx[None, :]).astype(np.uint16))   # weight of the Pauli (x, z)
fail = x_fail[:, None] | z_fail[None, :]
counts = [int(fail[w == k].sum()) for k in range(10)]
print("failing Pauli errors by weight:", counts)
assert counts[2] == 144 and sum(counts) == fail.sum()

steane = [0, 0, 147, 693, 2226, 3822, 3675, 1725]       # from script 04


def P_L(p, c):
    n = len(c) - 1
    return sum(ck * (p / 3)**k * (1 - p)**(n - k) for k, ck in enumerate(c))


for p in (1e-3, 1e-2, 0.05):
    print(f"p = {p}: Shor {P_L(p, counts):.4e}, Steane {P_L(p, steane):.4e}")
print("pseudo-thresholds:", brentq(lambda p: P_L(p, counts) - p, 1e-3, 0.3),
      brentq(lambda p: P_L(p, steane) - p, 1e-3, 0.3))


def shor_x(p):
    f = 3 * p**2 - 2 * p**3                              # a block's majority vote fails
    return 3 * f * (1 - f)**2 + f**3                     # an odd number of blocks fail


def shor_z(p):
    q = 3 * p * (1 - p)**2 + p**3                        # a block holds an odd number of Z
    return 3 * q**2 * (1 - q) + q**3                     # two or three blocks are odd


for p in (0.01, 0.05):
    ex = sum(p**weight[i] * (1 - p)**(9 - weight[i]) for i in idx[x_fail])
    ez = sum(p**weight[i] * (1 - p)**(9 - weight[i]) for i in idx[z_fail])
    assert np.isclose(ex, shor_x(p)) and np.isclose(ez, shor_z(p))
    print(f"p = {p}: X only {ex:.4e}, Z only {ez:.4e}")
print("thresholds: X only", brentq(lambda p: shor_x(p) - p, 1e-3, 0.49),
      " Z only", brentq(lambda p: shor_z(p) - p, 1e-3, 0.4))

a = b = 0.01
for level in range(1, 5):
    a, b = P_L(a, counts), P_L(b, steane)
    print(f"level {level}: Shor {a:.3e} on {9**level} qubits, Steane {b:.3e} on {7**level} qubits")
```

Failing errors by weight (of $\binom9w3^w$ at each weight):

| Weight | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 |
|---|---|---|---|---|---|---|---|---|---|---|
| Failing | 0 | 0 | 144 | 1464 | 7704 | 23 760 | 46 656 | 57 816 | 43 416 | 15 648 |
| Total | 1 | 27 | 324 | 2268 | 10 206 | 30 618 | 61 236 | 78 732 | 59 049 | 19 683 |

and $P_L(p)=\sum_wc_w(p/3)^w(1-p)^{9-w}$ with $c_w$ the first row. The hand count 144 is confirmed.

| $p$ | Shor $[[9,1,3]]$ | Steane $[[7,1,3]]$ |
|---|---|---|
| $10^{-3}$ | $1.594\times10^{-5}$ | $1.628\times10^{-5}$ |
| $10^{-2}$ | $1.543\times10^{-3}$ | $1.578\times10^{-3}$ |
| 0.05 | $3.340\times10^{-2}$ | $3.436\times10^{-2}$ |
| pseudo-threshold | 0.0848 | 0.0811 |

The two codes are within 3 % of each other at every $p$.

**(c) Biased noise.** *Bit flips only.* A block fails with probability $f=3p^2-2p^3$, and the residual is a logical operator when an odd number of blocks fail (two failed blocks leave $X^{\otimes6}$ on them, which is a stabiliser):

$$
P_L^{(X)}=3f(1-f)^2+f^3\approx9p^2 .
$$

*Dephasing only.* A block has odd $Z$ parity with probability $q=3p(1-p)^2+p^3$, and the three block parities form a repetition code that fails when two or three are odd:

$$
P_L^{(Z)}=3q^2(1-q)+q^3\approx27p^2 .
$$

Both agree with the enumeration to machine precision. At $p=0.01$: $8.93\times10^{-4}$ and $2.54\times10^{-3}$. Pseudo-thresholds: 0.135 for bit flips, 0.0499 for dephasing.

The Shor code is three times better against bit flips than against phase flips. Against $X$ errors it has three independent distance-3 codes and needs two errors in the same block (9 pairs). Against $Z$ errors it has one distance-3 code whose "bits" are blocks of three qubits, each three times as likely to be hit, and any two errors in different blocks defeat it (27 pairs). This asymmetry is the wrong way round for most hardware, where dephasing dominates. Swapping the roles of $X$ and $Z$ (conjugating by Hadamards) gives the version suited to dephasing, and the same idea, with unequal block sizes, is how codes are tailored to biased noise such as that of cat qubits (Section 11). The Steane code is symmetric, with $21p^2$ for either kind.

**(d) Concatenation from $p=0.01$.**

| Level | Shor: $P_L$ | qubits | Steane: $P_L$ | qubits |
|---|---|---|---|---|
| 1 | $1.54\times10^{-3}$ | 9 | $1.58\times10^{-3}$ | 7 |
| 2 | $3.79\times10^{-5}$ | 81 | $4.05\times10^{-5}$ | 49 |
| 3 | $2.30\times10^{-8}$ | 729 | $2.67\times10^{-8}$ | 343 |
| 4 | $8.44\times10^{-15}$ | 6561 | $1.17\times10^{-14}$ | 2401 |

(As in script 04, the iteration treats the logical error of one level as depolarising noise for the next, which is an approximation, and assumes perfect syndrome extraction.) At level 4 the Shor code is better by a factor 1.4 in error and uses 2.7 times as many qubits. Per physical qubit the Steane code wins clearly, and it also has the transversal Clifford gates of Section 10.5 that the Shor code lacks. Both are far less efficient than the surface code would be at this error rate *if* the comparison were made under circuit-level noise, where the concatenated codes' thresholds fall to $10^{-4}$ or below and the surface code's stays near $10^{-2}$; under the code-capacity noise used here, all three look respectable, which is the reason to state the noise model with every threshold.
