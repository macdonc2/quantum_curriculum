# Module 15: Solutions

Equation numbers refer to the [module notes](README.md); the problems are in [problems.md](problems.md). Entropies are in bits. Every numerical answer was computed, not recalled; the computational problems state what was changed in the scripts.

---

## Problem 1 ★ Majorisation and LOCC for two qutrits

**(a)** The vectors are already in decreasing order. Partial sums:

| $k$ | $\lambda_\alpha$ | $\lambda_\beta$ | $\lambda_\gamma$ |
|---|---|---|---|
| 1 | 0.5 | 0.6 | 0.333 |
| 2 | 1.0 | 0.8 | 0.667 |
| 3 | 1 | 1 | 1 |

By (1.3), $\psi\to\phi$ is possible with certainty when every partial sum of $\lambda_\psi$ is at most that of $\lambda_\phi$.

- $\gamma\to\alpha$: $0.333\le0.5$, $0.667\le1$. **Yes.**
- $\gamma\to\beta$: $0.333\le0.6$, $0.667\le0.8$. **Yes.** (The maximally entangled state reaches everything.)
- $\alpha\to\gamma$ and $\beta\to\gamma$: **no**, the first partial sums are already too large.
- $\alpha\to\beta$: $0.5\le0.6$ but $1.0>0.8$. **No.**
- $\beta\to\alpha$: $0.6>0.5$. **No.**

So $\alpha$ and $\beta$ are incomparable.

**(b)** Tail sums $\sum_{i\ge l}\lambda_i$ for $l=1,2,3$: $\alpha$: $1,\ 0.5,\ 0$; $\beta$: $1,\ 0.4,\ 0.2$.

$\alpha\to\beta$: the ratios are $1/1$, $0.5/0.4=1.25$, $0/0.2=0$. $P_{\max}=0$. The target has Schmidt rank 3 and the source rank 2, and LOCC cannot raise the rank even probabilistically.

$\beta\to\alpha$: the ratios are $1$, $0.4/0.5=0.8$; the third has zero denominator and is omitted. $P_{\max}=0.8$.

**(c)** $S_\alpha=1$ ebit. $S_\beta=-0.6\log_20.6-2(0.2\log_20.2)=0.442+0.929=1.371$ ebits. $S_\gamma=\log_23=1.585$ ebits.

$\beta$ has more entropy than $\alpha$, and still cannot be converted into it with certainty. Larger entropy is necessary for a certain conversion (the entropy is Schur-concave) but not sufficient. In the limit of many copies it does become sufficient: $n$ copies of $\beta$ yield about $1.371\,n$ Bell pairs, from which $1.371\,n$ copies of $\alpha$ follow.

**(d)** Following Section 1.2, write $\rho_\gamma=\mathbb 1/3$ as a mixture of permutations of $\rho_\alpha=\operatorname{diag}(\tfrac12,\tfrac12,0)$:

$$
\tfrac13\mathbb 1=\tfrac13\Big[\operatorname{diag}(\tfrac12,\tfrac12,0)+\operatorname{diag}(0,\tfrac12,\tfrac12)+\operatorname{diag}(\tfrac12,0,\tfrac12)\Big].
$$

With $p_j=\tfrac13$, $M_j=\sqrt{p_j\rho_\alpha}\,U_j^\dagger\rho_\gamma^{-1/2}$ and $\rho_\gamma^{-1/2}=\sqrt3\,\mathbb 1$, and absorbing the permutation into a relabelling of the outcome state,

$$
M_1=\tfrac{1}{\sqrt2}\operatorname{diag}(1,1,0),\qquad M_2=\tfrac{1}{\sqrt2}\operatorname{diag}(0,1,1),\qquad M_3=\tfrac{1}{\sqrt2}\operatorname{diag}(1,0,1).
$$

Check: $\sum_jM_j^\dagger M_j=\tfrac12\operatorname{diag}(2,2,2)=\mathbb 1$. Acting on $\lvert\gamma\rangle=(\lvert00\rangle+\lvert11\rangle+\lvert22\rangle)/\sqrt3$, outcome 1 has probability $\langle\gamma\vert M_1^\dagger M_1\otimes\mathbb 1\vert\gamma\rangle=\tfrac13$ and leaves $(\lvert00\rangle+\lvert11\rangle)/\sqrt2$, which is $\lvert\alpha\rangle$. Outcomes 2 and 3 leave $(\lvert11\rangle+\lvert22\rangle)/\sqrt2$ and $(\lvert00\rangle+\lvert22\rangle)/\sqrt2$; Alice announces the outcome and both parties relabel their levels. Physically, Alice asks "which level is my qutrit *not* in, of a pair chosen at random?", which projects onto a two-dimensional subspace without revealing where in it the system is.

## Problem 2 ★ A Bell pair mixed with a product state

**(a)** In the basis $\{\lvert00\rangle,\lvert01\rangle,\lvert10\rangle,\lvert11\rangle\}$,

$$
\rho=\begin{pmatrix}q/2&0&0&q/2\\0&1-q&0&0\\0&0&0&0\\q/2&0&0&q/2\end{pmatrix},\qquad
\rho^{T_B}=\begin{pmatrix}q/2&0&0&0\\0&1-q&q/2&0\\0&q/2&0&0\\0&0&0&q/2\end{pmatrix}.
$$

The partial transpose (3.1) moves the element $\langle00\vert\rho\vert11\rangle$ to $\langle01\vert\rho^{T_B}\vert10\rangle$. The eigenvalues are $q/2$ twice, and those of the central block,

$$
\mu_\pm=\tfrac12\Big[(1-q)\pm\sqrt{(1-q)^2+q^2}\Big].
$$

$\mu_-<0$ for every $q>0$. The state is entangled for all $0<q\le1$: unlike white noise, this noise does not produce a separable ball around itself, because $\lvert01\rangle\langle01\rvert$ lies on the boundary of the set of states.

**(b)** $\mathcal N=\lvert\mu_-\rvert=\tfrac12\big[\sqrt{(1-q)^2+q^2}-(1-q)\big]$ and $E_N=\log_2(2\mathcal N+1)=\log_2\big[q+\sqrt{(1-q)^2+q^2}\big]$. At $q=\tfrac12$: $\mathcal N=(\sqrt{0.5}-0.5)/2=0.104$, $E_N=0.272$ ebit. At $q=1$: $\mathcal N=\tfrac12$, $E_N=1$.

**(c)** With $\rho_{00,11}=q/2$, $\rho_{01,01}=1-q$, $\rho_{10,10}=0$, $\rho_{01,10}=0$: $C=2\max\{0,\ q/2-0,\ 0-q/2\}=q$. The concurrence equals the probability that the Bell pair was emitted. At $q=\tfrac12$, $E_F=h\big(\tfrac12+\tfrac12\sqrt{0.75}\big)=h(0.933)=0.355$ ebit. Note $E_F<q\times1$ ebit: the obvious decomposition (a Bell pair with probability $q$) is not the cheapest.

**(d)** Substituting $q=C$ in (b): $2\mathcal N=\sqrt{(1-C)^2+C^2}-(1-C)$. This is the *lower* bound on $2\mathcal N$ for given concurrence quoted in script 01, so this family has the least negativity possible for its concurrence, while Werner states ($2\mathcal N=C$) have the most. At $C=\tfrac12$: $\mathcal N=0.104$ here against 0.250 for the Werner state. The two measures agree that both states are entangled and disagree by a factor 2.4 on how much.

**(e)** $\operatorname{Tr}(W\rho)=\tfrac12-\langle\Phi^+\vert\rho\vert\Phi^+\rangle=\tfrac12-q$, negative only for $q>\tfrac12$. The fidelity witness misses all the entangled states with $0<q\le\tfrac12$. A witness is a one-sided test tailored to a neighbourhood of its target. The witness that does detect $\rho(q)$ is built from the negative eigenvector of $\rho^{T_B}$, $\lvert\eta\rangle\propto\mu_-\lvert01\rangle+\tfrac q2\lvert10\rangle$, as $W'=(\lvert\eta\rangle\langle\eta\rvert)^{T_B}$; it depends on $q$, so one must know roughly what state one has in order to choose it.

## Problem 3 ★★ Conditional entropy and the Holevo bound

**(a)** $\rho_W$ has eigenvalues $F=(1+3p)/4$ once and $(1-F)/3=(1-p)/4$ three times, and both reduced states are $\mathbb 1/2$. So

$$
S(\rho_W)=h(F)+(1-F)\log_23,\qquad I(A{:}B)=2-S(\rho_W),\qquad S(A\vert B)=S(\rho_W)-1 .
$$

| $p$ | $F$ | $S(\rho_W)$ | $I(A{:}B)$ | $S(A\vert B)$ |
|---|---|---|---|---|
| $1/3$ | 0.500 | 1.792 | 0.208 | $+0.792$ |
| $1/\sqrt2$ | 0.780 | 1.108 | 0.892 | $+0.108$ |
| 1 | 1 | 0 | 2 | $-1$ |

$S(A\vert B)=0$ at $F=0.811$, $p=0.748$. This is *above* the CHSH threshold $p=0.707$: Werner states with $0.707<p<0.748$ violate a Bell inequality and are distillable, yet have positive conditional entropy. Negative conditional entropy is a sufficient condition for entanglement, not a necessary one; what it marks is the point at which the hashing bound (3.7) becomes positive, so that one-way hashing can distil without a preliminary recurrence step. Note also that at the separability boundary $p=\tfrac13$ the mutual information is 0.208 bit, not zero: separable states can be correlated.

**(b)** $\rho=\tfrac12(\lvert0\rangle\langle0\rvert+\lvert+\rangle\langle+\rvert)$. For an equal mixture of two pure states with overlap $\lvert\langle0\vert+\rangle\rvert=1/\sqrt2$ the eigenvalues are $\tfrac12(1\pm1/\sqrt2)=\cos^2\tfrac\pi8,\ \sin^2\tfrac\pi8=0.854,\ 0.146$. The states are pure, so

$$
\chi=S(\rho)=h(0.854)=0.601\ \text{bit}.
$$

The stated basis vectors make angles $-\pi/8$ and $3\pi/8$ with $\lvert0\rangle$ in the real plane; $\lvert0\rangle$ is at $\pi/8$ from the first and $\lvert+\rangle$ (at $\pi/4$) is at $\pi/8$ from the second. Bob guesses correctly with probability $\cos^2\tfrac\pi8=0.854$ for either input. That is a binary symmetric channel with error 0.146:

$$
I(X{:}Y)=1-h(0.854)=0.399\ \text{bit}.
$$

This measurement is the optimal one for a single copy, so the accessible information is 0.399 bit, two thirds of $\chi$. The Holevo bound (2.5) is not attained by measuring letters one at a time; it is attained per letter only by collective measurements on long codewords (the Holevo–Schumacher–Westmoreland theorem). The same number, 0.399, is what an eavesdropper using the intermediate basis learns per bit in BB84 (script 03), for the same geometric reason.

**(c)** Let $\lvert\Psi\rangle_{ABCD}$ purify $\rho_{ABC}$. Apply (2.3) to the three systems $A$, $C$, $D$ with $C$ in the middle role: $S(\rho_{ACD})+S(\rho_C)\le S(\rho_{AC})+S(\rho_{CD})$. For a pure state complementary subsystems have equal entropy, so $S(\rho_{ACD})=S(\rho_B)$ and $S(\rho_{CD})=S(\rho_{AB})$. Therefore

$$
S(\rho_B)+S(\rho_C)\le S(\rho_{AC})+S(\rho_{AB})\quad\Longleftrightarrow\quad S(A\vert B)+S(A\vert C)\ge0 .
$$

Interpretation: $A$ cannot have negative conditional entropy with respect to both $B$ and $C$; strong entanglement of $A$ with $B$ (large negative $S(A\vert B)$) forces $A$ to be highly uncertain given $C$. This is monogamy in entropic form, and (9.2) is its counterpart for measurements.

## Problem 4 ★★ The 2015 Delft loophole-free Bell test as a Werner state

**(a)** $p=S/2\sqrt2=2.42/2.828=0.856$. $F=(1+3p)/4=0.892$. $C=2F-1=0.783$. $\mathcal N=(3p-1)/4=0.392$ and $E_N=\log_2(2F)=0.835$. $E_F=h\big(\tfrac12+\tfrac12\sqrt{1-C^2}\big)=h(0.811)=0.700$ ebit. $E_R=1-h(F)=0.505$ ebit. For $S=2.22$ and $2.62$ the fidelity is $0.839$ and $0.945$: the data fix $F$ only to about $\pm0.05$.

**(b)** $Q=(1-p)/2=7.2\,\%$. From (9.3), $r=1-2h(0.072)=0.25$ bit per sifted pair with trusted devices. From (9.4), with $h(0.072)=0.374$ and $\tfrac12[1+\sqrt{1.21^2-1}]=0.841$, $h(0.841)=0.633$: $r_{\rm DI}=1-0.374-0.633=-0.007$. The central value sits almost exactly on the device-independent threshold ($S=2.424$), so no device-independent key could be extracted, and within the uncertainty $r_{\rm DI}$ ranges from $-0.32$ to $+0.38$. A loophole-free Bell violation is necessary for device-independent cryptography but far from sufficient.

**(c)** $(2.42-2)/0.20=2.1$ standard deviations. (The paper's own analysis, which makes no Gaussian assumption and allows for memory effects, gave a $P$ value of 0.039, consistent with this.) The standard error scales as $N^{-1/2}$, so the error per trial is $0.20\sqrt{245}=3.13$. A $5\sigma$ result needs $\sigma_S=0.42/5=0.084$, that is

$$
N=245\times(0.20/0.084)^2\approx1390\ \text{trials},
$$

or about 1250 hours, 52 days of running, at the same rate.

**(d)** Iterating (3.8) from $F=0.8917$:

| Round | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---|---|---|---|---|---|---|
| $F$ | 0.9196 | 0.9420 | 0.9590 | 0.9715 | 0.9805 | 0.9867 | 0.9910 |

Seven rounds. Each round consumes two pairs and succeeds with the probability in the denominator of (3.8) (0.866 in the first round, rising to 0.98), so the cumulative yield is $\prod_k(P_k/2)=0.0049$: about 204 raw pairs per purified pair. At about one raw pair per hour that is roughly eight days per pair of fidelity 0.99, during which the earlier pairs must be stored in memories with coherence times of days. The 2015 experiment was a Bell test, and a repeater was not its purpose, but the numbers show the engineering problem: a useful link needs an entangling rate far above the decoherence rate of its memories, which is the figure of merit the metropolitan experiments of 2024 (Section 9.4) are designed around.

## Problem 5 ★★ Monogamy in W-type states

**(a)** Tracing out $C$: the component $c\lvert001\rangle$ leaves $\lvert00\rangle_{AB}$ with $C$ in $\lvert1\rangle$, and the other two leave $a\lvert10\rangle+b\lvert01\rangle$ with $C$ in $\lvert0\rangle$. So

$$
\rho_{AB}=\lvert c\rvert^2\,\lvert00\rangle\langle00\rvert+\big(a\lvert10\rangle+b\lvert01\rangle\big)\big(a^*\langle10\rvert+b^*\langle01\rvert\big).
$$

The only off-diagonal element is $\rho_{01,10}=ba^*$, and $\rho_{11,11}=0$, so $C_{AB}=2\max\{0,\lvert ab\rvert-\sqrt{\lvert c\rvert^2\cdot0}\}=2\lvert ab\rvert$. Likewise $C_{AC}=2\lvert ac\rvert$ and $C_{BC}=2\lvert bc\rvert$.

**(b)** $\rho_A=\operatorname{diag}(\lvert b\rvert^2+\lvert c\rvert^2,\ \lvert a\rvert^2)$, so $C^2_{A\vert BC}=4\det\rho_A=4\lvert a\rvert^2(\lvert b\rvert^2+\lvert c\rvert^2)=C_{AB}^2+C_{AC}^2$. The inequality (4.1) is saturated and $\tau_{ABC}=0$ for every state of this form: all the entanglement is pairwise. (Check with (4.2): every term of $d_1$, $d_2$ and $d_3$ contains at least one of $a_{000}$, $a_{111}$, $a_{011}$, $a_{101}$, $a_{110}$, all of which vanish here.)

**(c)** With $u_i=\lvert a\rvert^2,\lvert b\rvert^2,\lvert c\rvert^2$ and $\sum u_i=1$: $C_{AB}^2+C_{AC}^2+C_{BC}^2=4(u_1u_2+u_1u_3+u_2u_3)=2\big[(\sum u_i)^2-\sum u_i^2\big]=2(1-\sum u_i^2)$, maximal when $\sum u_i^2$ is minimal, at $u_i=\tfrac13$. The maximum is $\tfrac43$, reached by $\lvert W_3\rangle$ (each pair has $C^2=\tfrac49$). The W state is the three-qubit state with the most pairwise entanglement.

**(d)** Tracing all but two qubits of $\lvert W_n\rangle$ gives $\rho_{12}=\tfrac{n-2}{n}\lvert00\rangle\langle00\rvert+\tfrac2n\lvert\Psi^+\rangle\langle\Psi^+\rvert$ with $\lvert\Psi^+\rangle=(\lvert01\rangle+\lvert10\rangle)/\sqrt2$; as in (a), $C_{12}=2\cdot\tfrac1n=\tfrac2n$. Qubit 1 has $\rho_1=\operatorname{diag}(1-\tfrac1n,\tfrac1n)$, so $C^2_{1\vert{\rm rest}}=4(n-1)/n^2$. The right side of the $n$-qubit inequality is $(n-1)(2/n)^2=4(n-1)/n^2$. Equality again: the W state saturates monogamy for every $n$.

**(e)** $C_{AB}=\tfrac23$, so $E_F=h\big(\tfrac12+\tfrac12\sqrt{1-\tfrac49}\big)=h(0.873)=0.550$ ebit survives the loss of $C$. For $\lvert\mathrm{GHZ}_3\rangle$ the reduced state $\tfrac12(\lvert00\rangle\langle00\rvert+\lvert11\rangle\langle11\rvert)$ is separable: nothing survives.

## Problem 6 ★★ Graph states: stabilisers and entanglement from the graph

**(a)** From (5.4), with neighbours $N(1)=\{2\}$, $N(2)=\{1,3\}$, $N(3)=\{2,4\}$, $N(4)=\{3\}$:

$$
K_1=X\,Z\,\mathbb 1\,\mathbb 1,\qquad K_2=Z\,X\,Z\,\mathbb 1,\qquad K_3=\mathbb 1\,Z\,X\,Z,\qquad K_4=\mathbb 1\,\mathbb 1\,Z\,X .
$$

$K_1$ and $K_2$ overlap on qubits 1 and 2. On qubit 1 they carry $X$ and $Z$, which anticommute; on qubit 2, $Z$ and $X$, which anticommute. Two sign changes cancel, so $[K_1,K_2]=0$. The same happens for every pair of neighbours (an edge always contributes exactly two anticommuting positions), and non-neighbours share only $Z$'s or nothing.

**(b)** Rows are labelled by the vertices of the first set, columns by those of the second; an entry is 1 if the two are joined.

| Bipartition | $\Gamma_{AB}$ | Rank over $\mathbb F_2$ | $S$ (bits) |
|---|---|---|---|
| $\{1\}\vert\{2,3,4\}$ | row of vertex 1: $(1,0,0)$ | 1 | 1 |
| $\{1,2\}\vert\{3,4\}$ | rows of vertices 1, 2: $(0,0)$, $(1,0)$ | 1 | 1 |
| $\{1,3\}\vert\{2,4\}$ | rows of vertices 1, 3: $(1,0)$, $(1,1)$ | 2 | 2 |
| $\{1,4\}\vert\{2,3\}$ | rows of vertices 1, 4: $(1,0)$, $(0,1)$ | 2 | 2 |

The four-qubit cluster state is maximally entangled across the two "non-contiguous" cuts and carries one bit across the contiguous ones.

**(c)** For the cycle, $\{1,2\}\vert\{3,4\}$: vertex 1 is joined to 4 and vertex 2 to 3, so $\Gamma=\begin{pmatrix}0&1\\1&0\end{pmatrix}$, rank 2, $S=2$ bits. $\{1,3\}\vert\{2,4\}$: both 1 and 3 are joined to both 2 and 4, $\Gamma=\begin{pmatrix}1&1\\1&1\end{pmatrix}$, rank 1, $S=1$ bit. Two edges cross the first cut and four cross the second, yet the second carries less entanglement: it is the rank that counts, not the number of edges.

**(d)** *State.* $\lvert G\rangle=CZ_{12}CZ_{23}\lvert{+}{+}{+}\rangle$. Expand qubit 2 in the computational basis; when it is $\lvert1\rangle$ the two gates apply $Z$ to qubits 1 and 3:

$$
\lvert G\rangle=\tfrac{1}{\sqrt2}\big(\lvert{+}\rangle\lvert0\rangle\lvert{+}\rangle+\lvert{-}\rangle\lvert1\rangle\lvert{-}\rangle\big)\ \xrightarrow{\ H_1H_3\ }\ \tfrac{1}{\sqrt2}\big(\lvert000\rangle+\lvert111\rangle\big).
$$

*Stabilisers.* $K_1=XZ\mathbb 1$, $K_2=ZXZ$, $K_3=\mathbb 1ZX$. Conjugation by $H$ exchanges $X$ and $Z$ on qubits 1 and 3: $K_1\to ZZ\mathbb 1$, $K_2\to XXX$, $K_3\to\mathbb 1ZZ$. These are the standard generators of the stabiliser of $\lvert\mathrm{GHZ}_3\rangle$: two parity checks and the global flip.

**(e)** The reduced state of a graph state, and of any stabiliser state, is maximally mixed on a subspace: its non-zero eigenvalues are all equal, so every entropy is an integer number of bits. One qubit of $\lvert W_3\rangle$ has $\rho_A=\operatorname{diag}(\tfrac23,\tfrac13)$, whose spectrum is not flat and whose entropy is $h(\tfrac13)=0.918$ bit. Local unitaries (Clifford or not) cannot change that spectrum, so $\lvert W_3\rangle$ is not a stabiliser state.

## Problem 7 ★★ Mermin's inequality and noisy GHZ states

**(a)** For fixed values, the four terms of $M_3$ are $t_1=x_1x_2x_3$, $t_2=-x_1y_2y_3$, $t_3=-y_1x_2y_3$, $t_4=-y_1y_2x_3$, each $\pm1$. Their product is $t_1t_2t_3t_4=-x_1^2x_2^2x_3^2y_1^2y_2^2y_3^2=-1$. An odd number of the $t_i$ are therefore $-1$: one (sum $=+2$) or three (sum $=-2$). So every deterministic assignment gives $M_3=\pm2$, and averaging over the hidden variable, $\lvert\langle M_3\rangle\rvert\le2$. (Direct enumeration of the 64 assignments confirms that only $\pm2$ occur.)

**(b)** By the eigenvalue relations above (5.6), $\langle M_3\rangle_{\rm GHZ}=1-(-1)-(-1)-(-1)=4$. The identity contributes nothing because Pauli products are traceless. So $\langle M_3\rangle_{\rho_v}=4v$, and the inequality is violated for $v>\tfrac12$.

**(c)** *Witness.* $F_{\rm GHZ}=v+(1-v)/8=(1+7v)/8>\tfrac12$ when $v>\tfrac37=0.429$.

*PPT across $A\vert BC$.* The coherence $\tfrac v2\lvert000\rangle\langle111\rvert$ is moved by the partial transpose on $A$ to $\tfrac v2\lvert100\rangle\langle011\rvert$, coupling two basis states whose populations are $(1-v)/8$ each. The block $\begin{pmatrix}(1-v)/8&v/2\\v/2&(1-v)/8\end{pmatrix}$ has the eigenvalue $(1-v)/8-v/2$, negative when $v>\tfrac15$. By symmetry the same holds for every cut.

Ordering: $\tfrac15<\tfrac37<\tfrac12$.

| Visibility | Property |
|---|---|
| $v\le\tfrac15$ | PPT across every cut (for this family this is known to mean fully separable) |
| $\tfrac15<v\le\tfrac37$ | entangled across every bipartition, but not certified as genuinely tripartite by (5.2); it is known that these states are in fact mixtures of states separable across different cuts (Gühne and Seevinck 2010) |
| $\tfrac37<v\le\tfrac12$ | genuinely tripartite entangled, but Mermin's inequality is satisfied |
| $v>\tfrac12$ | violates Mermin's inequality |

The pattern repeats Section 6: entanglement, then a stronger form of it, then nonlocality, each needing a purer state.

**(d)** The local bound is $2^{-(n-1)/2}$ of the quantum value, so $v_c=2^{-(n-1)/2}$. Requiring $v_c<0.01$ gives $n-1>2\log_2100=13.3$, so $n=15$ ($v_c=2^{-7}=0.0078$).

This does not make certification easy, for two reasons. First, white noise of fixed weight is not how real devices fail: errors act on each qubit and each gate, so the GHZ coherence, and with it $v$, decays roughly as $f^n$ for a per-qubit fidelity $f$, which is exponential too. Violation then requires about $f>2^{-1/2}$ per qubit, a constant, which is the real content of the result. Second, the statistical cost: $M_n$ is a sum of $2^{n-1}$ correlators and the violation near threshold is a fraction $2^{-(n-1)/2}$ of the full scale, so resolving it takes of order $2^{n-1}$ repetitions. In practice large GHZ states are certified by the fidelity (10.2), which needs only $n+1$ settings and a threshold of $\tfrac12$.

## Problem 8 ★★ A 10 dB two-mode squeezed source at 1550 nm

**(a)** From the covariance matrix $\sigma_r$ of Section 8.2: $\operatorname{Var}x_A=\operatorname{Var}x_B=\tfrac12\cosh2r$, $\operatorname{Cov}(x_A,x_B)=\tfrac12\sinh2r$, and for the momenta the same variances with $\operatorname{Cov}(p_A,p_B)=-\tfrac12\sinh2r$. Then

$$
\operatorname{Var}(x_A\vert x_B)=\frac{\cosh2r}{2}-\frac{\sinh^22r/4}{\cosh2r/2}=\frac{\cosh^22r-\sinh^22r}{2\cosh2r}=\frac{1}{2\cosh2r},
$$

and the same for $p$. So $\mathcal E=4\,(2\cosh2r)^{-2}=1/\cosh^22r$. For $r=0$ this is 1 (two independent vacua: knowing $x_B$ tells nothing, and the conditional variance is the vacuum value); for any $r>0$ it is below 1.

**(b)** $\cosh2r=0.0309^{-1/2}=5.689$, $2r=2.424$, $r=1.212$. Squeezing: $20r/\ln10=10.5$ dB. Duan sum: $2e^{-2r}=0.177$. $E_N=2r/\ln2=3.50$ ebits. Entropy of entanglement: $\cosh^2r\log_2\cosh^2r-\sinh^2r\log_2\sinh^2r=2.94$ ebits. (The real state is not pure, so these are the values of the ideal state with the same EPR product, an upper estimate of the entanglement actually present.)

**(c)** $\bar n=\sinh^2r=2.34$ photons. The reduced state is thermal with $\bar n=1/(e^{\hbar\omega/k_BT}-1)$. At 1550 nm, $\hbar\omega=2\pi\hbar c/\lambda=1.282\times10^{-19}$ J $=0.800$ eV, so

$$
T=\frac{\hbar\omega}{k_B\ln(1+1/\bar n)}=\frac{1.282\times10^{-19}}{1.381\times10^{-23}\times0.3553}=2.6\times10^{4}\ \text{K}.
$$

Each beam alone is indistinguishable from thermal light at 26 000 K in that mode, with quadrature variance $\cosh2r=5.7$ times the vacuum level (7.6 dB *above* shot noise). All of the quietness is in the correlations.

**(d)** After loss, $\sigma\to\eta\sigma_r+(1-\eta)\tfrac12\mathbb 1$: each variance is $A=\tfrac12[1+\eta(c-1)]$ and the covariance is $\pm\tfrac12\eta s$, with $c=\cosh2r$, $s=\sinh2r$. Then $\operatorname{Var}(x_A\vert x_B)=A-\eta^2s^2/(4A)$ and $\mathcal E=[2A-\eta^2s^2/(2A)]^2$. The condition $\mathcal E<1$ is $A-\eta^2s^2/(4A)<\tfrac12$, that is $A^2-\tfrac12A-\tfrac14\eta^2s^2<0$. Using $s^2=c^2-1$,

$$
A^2-\tfrac14\eta^2s^2=\tfrac14\big[1+2\eta(c-1)(1-\eta)\big],\qquad \tfrac12A=\tfrac14\big[1+\eta(c-1)\big],
$$

so the condition becomes $\tfrac14\eta(c-1)(1-2\eta)<0$, that is

$$
\eta>\tfrac12 ,
$$

independent of $r$. (Numerically, for the state of (b): $\mathcal E=0.031,\ 0.125,\ 0.481,\ 1.000,\ 1.52$ at $\eta=1,\ 0.9,\ 0.7,\ 0.5,\ 0.3$.) EPR steering by this criterion is lost at 3 dB of loss per arm, however strong the squeezing: at that point the environment of Bob's arm holds a record at least as good as Bob's own, it could infer Alice's quadratures as well as he can, and two parties cannot both steer the same system. Entanglement is not lost: the Duan sum $2[1-\eta(1-e^{-2r})]$ stays below 2 and $E_N>0$ for every $\eta>0$ (at $\eta=0.5$, $E_N=0.88$ ebit; at $\eta=0.3$, 0.46 ebit). This is the hierarchy of Section 6 for Gaussian states: there is a wide range of loss in which the state is entangled but unsteerable by quadrature measurements. In fibre at 0.2 dB/km, $\eta=\tfrac12$ is $10\log_{10}2/0.2=15$ km per arm.

## Problem 9 ★★ A fibre BB84 link with real detector parameters

**(a)** With $\eta=0.045\times10^{-0.021L}$:

| $L$ (km) | $\eta$ | $Q$ | $1-2h(Q)$ | $R$ per pulse | Key rate at 2 MHz |
|---|---|---|---|---|---|
| 50 | $4.01\times10^{-3}$ | 3.32 % | 0.580 | $1.16\times10^{-3}$ | 2.3 kbit/s |
| 100 | $3.57\times10^{-4}$ | 3.52 % | 0.560 | $1.01\times10^{-4}$ | 200 bit/s |
| 150 | $3.19\times10^{-5}$ | 5.67 % | 0.372 | $6.2\times10^{-6}$ | 12 bit/s |

Up to about 100 km the error rate is the misalignment value and the rate falls as $\eta$, a factor of 11.2 per 50 km. Beyond that the dark counts, which do not fall with distance, become a growing fraction of the clicks.

**(b)** The key vanishes when $Q=Q_c=0.110$:

$$
e_d\eta+\tfrac12Y_0=Q_c(\eta+Y_0)\ \Rightarrow\ \eta_{\min}=Y_0\,\frac{\tfrac12-Q_c}{Q_c-e_d}=1.7\times10^{-6}\times\frac{0.390}{0.077}=8.6\times10^{-6}.
$$

The channel transmittance is then $\eta_{\min}/\eta_B=1.91\times10^{-4}$, or 37.2 dB, and $L_{\max}=37.2/0.21=177$ km. A root search on $Q(L)=0.110$ gives the same value. The limit is set by the ratio of signal to dark counts: the signal must exceed the dark-count probability by a factor of about five. More clock rate does not help; lower $Y_0$, higher $\eta_B$ or lower $e_d$ does.

**(c)** $\eta_{\min}=10^{-8}\times0.390/0.077=5.1\times10^{-8}$; channel transmittance $6.3\times10^{-8}$, 72.0 dB. In the same fibre $L_{\max}=72.0/0.21=343$ km; at 0.16 dB/km, 450 km. Detector technology moved the wall by a factor of two in distance. It remains a wall: every further 50 km of 0.16 dB/km fibre costs another factor of 6.3 in rate, which is why distances near 1000 km needed a protocol with $\sqrt\eta$ scaling (Section 9.4).

**(d)** At 100 km the fibre has transmittance $10^{-2.1}=7.94\times10^{-3}$ and (9.5) gives $-\log_2(1-\eta)=0.0115$ bit per use. The link achieves $1.01\times10^{-4}$, a factor 114 below. The factor is the product of: detector efficiency, $1/0.045=22$; sifting, 2; the cost of errors, $1/0.560=1.8$; and the difference between $-\log_2(1-\eta)\approx1.44\,\eta$ and $\eta$, 1.45, which is what an ideal protocol gains by using many photons per mode rather than one. The bound is for the channel alone with perfect devices. Efficient detectors and biased basis choice (which removes the sifting factor) recover most of the gap.

## Problem 10 ★★ Seven claims to criticise

**(a)** Steering changes which *ensemble* Bob's state is decomposed into, not his state. If Alice measures $Z$, Bob holds $\lvert0\rangle$ or $\lvert1\rangle$ with equal probability; if she measures $X$, $\lvert+\rangle$ or $\lvert-\rangle$. Both ensembles have the same density operator, $\mathbb 1/2$, and every measurement statistic on Bob's side depends only on the density operator. He can see the difference only after Alice tells him her outcome, by a classical message limited by the speed of light. No-signalling is built into the definition (6.2): the hidden-state model and the quantum prediction both give Bob the same average state for every setting.

**(b)** For two qutrits ($3\times3$) the PPT criterion is necessary for separability but not sufficient; sufficiency holds only for $2\times2$ and $2\times3$. The state may be bound entangled, like the Tiles state of Section 3.4. The correct conclusions are that the state has zero negativity and cannot be distilled. To decide separability one must try other criteria (realignment (3.9), the range criterion, symmetric extensions), and in general the question is computationally hard.

**(c)** The first half is wrong: CHSH requires $p>1/\sqrt2=0.707$, and for $p=0.60<0.6875\le p_L$ there is a local-hidden-variable model for *all* projective measurements, so no Bell inequality, CHSH or otherwise, is violated by projective measurements on single pairs. (Whether generalised measurements could do better at this $p$ is the open question noted in Section 6; the steering threshold $p=\tfrac12$ is where a local model for all measurements is known to exist.) The second half is wrong too. The state is entangled and all two-qubit entanglement is distillable: with $F=(1+3p)/4=0.70>\tfrac12$, recurrence (3.8) raises the fidelity (to 0.74 after one round), and after enough rounds the purified pairs have $p>0.857$ and can run a device-independent protocol. Nonlocality of a state is a statement about measuring single copies; it can be "hidden" and then revealed by local filtering or by joint operations on several copies.

**(d)** The error rate does not come labelled with its cause. An eavesdropper can replace part of the channel or exploit the very imperfections in the model, so a security proof must attribute *all* observed errors to her: at $Q=3\,\%$, (9.3) requires removing $h(0.03)=0.19$ bit per sifted bit by privacy amplification in addition to the 0.19 leaked in error correction, leaving $r=0.61$. Skipping privacy amplification leaves a key about which nothing is guaranteed. A "match with the detector model" is also a claim about devices, which is where practical attacks are made.

**(e)** Entropy is one monotone among many, and for a single copy the condition is majorisation (1.3), which is a partial order. The states of Worked example 1 have exactly these entropies, 1.72 and 1.50 ebits, and are incomparable: the conversion succeeds with probability at most 0.8. Entropy decides convertibility only asymptotically, for many copies and small allowed errors.

**(f)** The angles specify how the state is *prepared*; what can be *retrieved* is bounded by the Holevo quantity (2.5), $\chi\le S(\rho)\le1$ bit for a qubit. A measurement yields one binary outcome and destroys the rest, and no-cloning prevents repeating it. The continuous parameters are real and matter for interference, but as classical information capacity a qubit is worth one bit, or two with pre-shared entanglement (dense coding).

**(g)** Two problems. Statistically, $0.51\pm0.03$ is one third of a standard deviation above the threshold $\tfrac12$ of (5.2): it does not establish $F>\tfrac12$ at any useful confidence. And even a clear $F>\tfrac12$ certifies only that the state is genuinely 60-partite entangled; a fidelity of 0.51 means that half the population is outside the target state. One should also ask what post-selection or error mitigation the number includes, since discarding runs raises the fidelity of what is kept while lowering the rate at which the state is actually produced.

## Problem 11 ★★★ Free, bound and no entanglement in one family (computational)

The state is built in a few lines with the tools of script 01 (`e = np.eye(3)`; $\lvert ij\rangle$ is `np.kron(e[i], e[j])`), and `partial_transpose(rho, 3, 3)`, `negativity(rho, 3, 3)` and `realignment_norm(rho, 3, 3)` are applied on a grid of $a$.

**(a), (b)** Numerical results:

| $a$ | smallest eigenvalue of $\rho_a^{T_B}$ | $\mathcal N$ | $E_N$ (ebits) | $\lVert\mathcal R(\rho_a)\rVert_1$ |
|---|---|---|---|---|
| 2.0 | $+0.0209$ | 0 | 0 | 1.0000 |
| 2.5 | $+0.0238$ | 0 | 0 | 0.9524 |
| 3.0 | $+0.0209$ | 0 | 0 | 1.0000 |
| 3.5 | $+0.0126$ | 0 | 0 | 1.0765 |
| 4.0 | $0.0000$ | 0 | 0 | 1.1567 |
| 4.5 | $-0.0156$ | 0.0469 | 0.129 | 1.2381 |
| 5.0 | $-0.0334$ | 0.1002 | 0.264 | 1.3199 |

*Analytic check of the PPT boundary.* The partial transpose of $\lvert\Phi_3\rangle\langle\Phi_3\rvert$ is $\mathbb F/3$, with $\mathbb F$ the swap: it has $\tfrac13$ on the diagonal at $\lvert ii\rangle$ and $\tfrac13$ connecting $\lvert ij\rangle$ with $\lvert ji\rangle$. The states $\sigma_\pm$ are diagonal and unchanged. So $\rho_a^{T_B}$ is the direct sum of three one-dimensional blocks $\tfrac{2}{21}$ (on $\lvert ii\rangle$) and three identical $2\times2$ blocks on the pairs $\{\lvert01\rangle,\lvert10\rangle\}$, $\{\lvert12\rangle,\lvert21\rangle\}$, $\{\lvert20\rangle,\lvert02\rangle\}$:

$$
\frac{1}{21}\begin{pmatrix}a&2\\2&5-a\end{pmatrix},\qquad\text{eigenvalues}\ \ \frac{5\pm\sqrt{(2a-5)^2+16}}{42} .
$$

The smaller one is non-negative when $a(5-a)\ge4$, that is $1\le a\le4$. Within the given range the state is **PPT for $2\le a\le4$** and NPT for $4<a\le5$, where

$$
\mathcal N(a)=3\times\frac{\sqrt{(2a-5)^2+16}-5}{42}=\frac{\sqrt{(2a-5)^2+16}-5}{14},
$$

which gives 0.0469 at $a=4.5$ and $(\sqrt{41}-5)/14=0.1002$ at $a=5$, as computed.

*Realignment.* The norm equals 1 at $a=2$ and $a=3$ (to machine precision), dips to 0.952 between them, and exceeds 1 for all $a>3$, growing steadily to 1.320 at $a=5$. A root search puts the crossing at $a=3.000$. The criterion therefore **detects entanglement for every $a>3$**, including the whole PPT interval $3<a\le4$.

**(c)**

| Range | Class | Established by |
|---|---|---|
| $2\le a\le3$ | separable | given (an explicit product decomposition exists; neither test fires, as it must not) |
| $3<a\le4$ | **bound entangled** | entangled by realignment (3.9), $\lVert\mathcal R\rVert_1>1$; undistillable because PPT (Section 3.4) |
| $4<a\le5$ | distillable ("free") entangled | NPT; the negative eigenvector lies in a $2\times2$ subspace (for example spanned by $\lvert0\rangle,\lvert1\rangle$ on each side), so projecting both qutrits onto it gives an entangled two-qubit state, and all two-qubit entanglement is distillable |

Three remarks. First, nothing visible happens to the state at $a=3$ or $a=4$: its eigenvalues vary smoothly, and the changes of class are properties of its relation to the set of product states. Second, the two tests are logically independent. Here realignment happens to be the stronger throughout, but for the Werner-type states of two qubits PPT is exact and realignment is not needed; for the Tiles state of Section 3.4 PPT is blind and realignment sees it. Third, for the last row the argument needs the NPT state to have a two-qubit NPT projection. That is true here but is not known to follow from NPT in general, which is the open problem mentioned at the end of Section 3.4.

**(d)** By (3.7), $E_D\le E_N=\log_2(2\mathcal N+1)=\log_2(1.2004)=0.264$ ebit per copy at $a=5$. The state contains a maximally entangled two-qutrit component of weight $\tfrac27$, which if it could be identified would be worth $\tfrac27\log_23=0.45$ ebit per copy; the bound shows that less than 60 % of that is recoverable.

## Problem 12 ★★★ E91 with finite statistics (computational)

The simulation needs no state vectors. For each setting pair the product of outcomes is sampled as $+1$ with probability $(1+E)/2$ (`rng.random(N) < (1 + E) / 2`), the four sample means $\hat E_{ij}$ are combined as $\hat S=\lvert\hat E_{00}+\hat E_{01}+\hat E_{10}-\hat E_{11}\rvert$, and the key error is sampled as a Bernoulli variable of mean $(1-p)/2$. With the stated angles, $E_{00}=E_{01}=E_{10}=-p/\sqrt2$ and $E_{11}=+p/\sqrt2$, so $S=2\sqrt2\,p$. `rate_di(Q, S)` from script 03 evaluates (9.4). Each configuration was repeated 400 times (seed 91).

**(a)**

| $p$ | $S$ | $Q$ | $r_{\rm DI}$, eq. (9.4) | $1-2h(Q)$, eq. (9.3) |
|---|---|---|---|---|
| 0.95 | 2.687 | 2.5 % | 0.539 | 0.663 |
| 0.92 | 2.602 | 4.0 % | 0.342 | 0.515 |
| 0.88 | 2.489 | 6.0 % | 0.116 | 0.345 |
| 0.86 | 2.432 | 7.0 % | 0.015 | 0.268 |

Device independence costs a third of the key at $p=0.92$ and nearly all of it at $p=0.86$.

**(b), (c), (d)** At $p=0.92$, where $1-E^2=1-0.92^2/2=0.577$ for every setting and the prediction is $\sigma_S=\sqrt{4\times0.577/N}=1.519/\sqrt N$:

| $N$ per setting | mean $\hat S$ | std of $\hat S$ | predicted $\sigma_S$ | fraction with $\hat S-3\sigma_S>2.424$ | mean $r_{\rm DI}$ | std of $r_{\rm DI}$ |
|---|---|---|---|---|---|---|
| 200 | 2.604 | 0.104 | 0.107 | 0.12 | (undefined in some runs) | |
| $10^3$ | 2.601 | 0.046 | 0.048 | 0.74 | 0.343 | 0.066 |
| $10^4$ | 2.603 | 0.0146 | 0.0152 | 1.00 | 0.344 | 0.022 |
| $10^5$ | 2.602 | 0.0047 | 0.0048 | 1.00 | 0.341 | 0.0069 |

The sampled spread of $\hat S$ agrees with the prediction to within the precision expected from 400 repetitions (about 4 %). At $N=200$ a few runs give $\hat S>2\sqrt2$ by fluctuation, where (9.4) is undefined; a real analysis must handle that case, which is one reason finite-size security proofs are harder than the asymptotic formula suggests.

*Analytic estimate for (c).* Exceeding the threshold by $3\sigma_S$ on average requires $3\times1.519/\sqrt N=2.602-2.424$, that is $N\approx650$ per setting; at that $N$ half the experiments pass. The simulation agrees: 12 % pass at $N=200$, 74 % at $N=1000$.

*What dominates (d).* The derivative of (9.4) with respect to $S$ at this point is $\partial r/\partial S=1.35$ per unit of $S$, so $\sigma_S$ contributes $1.35\times1.519/\sqrt N=2.05/\sqrt N$ to the error of the rate. The error rate contributes $\lvert h'(Q)\rvert\sqrt{Q(1-Q)/N}=4.58\times0.196/\sqrt N=0.90/\sqrt N$. In quadrature, $2.24/\sqrt N$: 0.071, 0.022 and 0.0071 for $N=10^3,10^4,10^5$, matching the table. **The CHSH estimate dominates**, by a factor of about five in variance.

*What limits a device-independent experiment.* Everything rests on how far $S$ can be certified above 2.42, and each Bell-test round contributes a fluctuation of order one to an excess of order 0.2. With event-ready entanglement at rates of a pair per second or per minute, collecting the $10^4$–$10^6$ rounds needed for a stable, finite-size-secure estimate takes hours to weeks. That, more than the size of the violation, is why device-independent key rates remain far below those of ordinary QKD (Section 9.3).

## Problem 13 ★★★ The Page curve, and how a random circuit reaches it (computational)

**(a)** One Haar-random state of $N=14$ qubits (a normalised complex Gaussian vector of length $2^{14}$, seed 13); the entropy of the first $k$ qubits is obtained from the singular values of the state reshaped to $2^k\times2^{N-k}$.

| $k$ | $S_{\rm rad}$ (bits) | Page, eq. (10.4) | $I=k-S_{\rm rad}$ | prediction for $I$ |
|---|---|---|---|---|
| 1 | 1.0000 | 0.9999 | 0.00002 | 0.00018 |
| 3 | 2.9974 | 2.9972 | 0.0026 | 0.0028 |
| 5 | 4.9557 | 4.9550 | 0.044 | 0.045 |
| 6 | 5.8235 | 5.8197 | 0.177 | 0.180 |
| 7 | 6.2775 | 6.2787 | 0.723 | 0.721 |
| 8 | 5.8134 | 5.8197 | 2.187 | 2.180 |
| 9 | 4.9536 | 4.9550 | 4.046 | 4.045 |
| 11 | 2.9969 | 2.9972 | 8.003 | 8.003 |
| 13 | 0.9999 | 0.9999 | 12.000 | 12.000 |

For $k\le N/2$ the prediction is $2^{2k-N}/(2\ln2)$; for $k>N/2$ it is $(2k-N)+2^{N-2k}/(2\ln2)$, because then the *remainder* is the smaller subsystem and $S_{\rm rad}=S_{\rm remainder}\approx(N-k)$. A single sample follows the mean to within a few times $10^{-3}$ bit: the sample-to-sample standard deviation at the half cut is about $0.5\times2^{-N/2}/\ln2=0.006$ bit for $N=14$ (script 04, section A3) and it is smaller for unequal cuts. At very small $k$ the deficit itself is smaller than its fluctuation, so there the single-sample $I(k)$ agrees with the prediction only in order of magnitude.

Reading the table as a toy model of evaporation: the radiation's entropy rises by one bit per emitted qubit until half the system has been emitted (the Page time), then falls by one bit per qubit. The information visible in the radiation is exponentially small before the Page time (0.18 bit at $k=6$, and 0.003 bit at $k=3$) and afterwards grows by *two* bits per emitted qubit. Nothing about the dynamics changes at $k=N/2$; the turnover is a property of which subsystem is the smaller.

**(b)** Brickwork circuits on $N=12$ qubits, Haar-random two-qubit gates (QR decomposition of a complex Gaussian matrix with the phases of the diagonal of $R$ removed), 30 circuits, seed 13. Half-cut entropy (bits), mean over circuits:

| Depth $t$ | 2 | 4 | 8 | 12 | 16 | 20 | 24 | 28 | 32 | 40 |
|---|---|---|---|---|---|---|---|---|---|---|
| $\langle S\rangle$ | 0.89 | 1.68 | 3.11 | 4.19 | 4.81 | 5.10 | 5.22 | 5.25 | 5.27 | 5.28 |
| std | 0.29 | 0.26 | 0.26 | 0.17 | 0.11 | 0.05 | 0.03 | 0.01 | 0.01 | 0.01 |

The Page value is 5.279 bits. The cut between qubits 6 and 7 is crossed by a gate only in even layers, so the entropy rises in steps every second layer: about 0.8 bit per crossing gate, or **0.4 bit per layer**, at first. (A single two-qubit gate can generate at most 2 bits across a cut; a Haar-random one acting on a product state generates much less on average.) Growth is linear until about $t\approx10$ and then bends over; the entropy is within 0.1 bit of the Page value from $t\approx22$ to 24 (the mean at $t=22$ sits within a few hundredths of a bit of the 0.1-bit line, so which of the two even depths is found depends on the seed), roughly $2N$ layers, and the circuit-to-circuit spread collapses to the 0.01-bit level of Haar-random states at the same time.

**(c)** Entropy of the first three qubits: 0.58, 1.37, 2.30, 2.73, 2.89, 2.95, 2.98, 2.99 bits at $t=2,4,8,12,16,20,24,32$, against a Page value of 2.989. It is within 0.1 bit by $t\approx16$ and within 10 % by $t\approx12$. A small subsystem has only to become entangled with *some* environment of dimension much larger than its own, which a light cone of a few layers already provides; the half cut needs correlations to spread across the whole register. This is local thermalisation preceding global scrambling.

**(d)** A matrix-product state with bond dimension $\chi$ can carry at most $\log_2\chi$ bits across a cut. Because the entropy grows linearly with depth, at about 0.4 bit per layer here, the bond dimension needed for an accurate simulation grows exponentially with depth, $\chi\sim2^{0.4t}$, until it saturates at $2^{N/2}$, at which point the matrix-product state is no more economical than the full state vector. Shallow circuits and area-law states (Section 5.2, [Module 27](../27-entanglement-in-field-theory/README.md)) are cheap; circuits deep enough to reach the Page curve are, as far as is known, exponentially hard to simulate this way, which is the basis of random-circuit-sampling experiments.
