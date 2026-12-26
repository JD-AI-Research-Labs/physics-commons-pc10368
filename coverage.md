# From a site to the whole box

Let $F_L$ denote the probability of missing at least one site and use $N=L^d$, $m=\lfloor tN\rfloor$. Use the appropriate $\rho=\rho_{\rm FE}(d,\lambda)$ in each dimension. All estimates are for fixed $t>\rho$ unless explicitly varied. Recall that $H$ in the [question](https://openrsi.foundation/openrsi-physics/commons/p/PC-010368/) is the time until independent walks from every site all exit.

## 1. Removing the bulk by translating a smaller box

For a target, reflect and permute the coordinates so its depths from the nearest faces are in increasing order. In either dimension write $a,b$ for the two smallest and in dimension three $k$ for the largest. Given **any** fixed $p>0$, there is a constant $B$ such that
$$
 b\ge B\quad\Longrightarrow\quad
 \Pr(M_x)\le
 \begin{cases}
 C L^{-p} & (d=2),\\
 C k^{-p} & (d=3).
 \end{cases}
 \tag{13}
$$
In the square use a subsquare of side $\lfloor L/2\rfloor$, placing its first two lower faces so that the coordinates of the target inside are $1,B$. In the cube use a subcube of side $k$ with target coordinates $1,B,\lceil k/2\rceil$. Both fit for large sizes, since the reflected depths are at most $(L+1)/2$. The second coordinate need not be near an original edge. This deliberate translation makes its miss probability comparable from above with one at a **fixed** offset.

Indeed fix $\rho<t'<t$. The number of starts falling inside the smaller box exceeds or equals the floor of $t'$ times its volume except with probability exponentially small in that volume. Use just that many in order. Conditional on sufficient starts they are independent uniform starts there. Kill on exit from the smaller box. Visits in this process entail visits in the larger one by monotonicity on common stacks. Apply [(9)](local.md) or [(10)](edges.md) at the offset $1,B$. The logarithmic coefficient of the hitting mass tends to infinity as $B\to\infty$ by the diagonal bounds in [the square](walks.md) and [the wedge](edges.md). This proves (13). The argument is uniform on compact density intervals above $\rho$.

## 2. Square, including the equality case

Write $c_\square=3/(3\pi-8)$, $\gamma=c_\square(t-\rho)$. For every compact density interval above $\rho$, uniformly in that interval,
$$
        \log F_L=-\gamma\log L+O(1+\log\log\log L).
        \tag{14}
$$
Take $p$ larger than the largest $\gamma$ in the interval plus three in (13). Only bounded offsets remain. Apply (9), the strict corner minimum in (2) and the union bound. One corner gives the lower bound.

In particular at $\gamma=2$,
$$
                     L^2\log L\ F_L\longrightarrow\infty .
$$
Thus the extra sufficient condition for applying the mixing bound in [Hoffman et al., Theorem 1.2](https://arxiv.org/abs/2501.17938) fails at equality. To verify the time scale, for a walk started in the middle half of the box in each coordinate the survival probability after $n$ steps is at least $c \cos(\pi/(L+1))^n$ by the positive product sine eigenfunction normalized to have sup norm at most one. There are order $L^2$ such independent walks. Therefore $\Pr(H\ge n)\to0$ requires $n\ge c' L^2\log L$ eventually. Conversely a sufficiently large constant times $L^2\log L$ suffices by iterating the upper bound on the mean exit time and taking a union bound. This tests that specific method. It is not a lower bound on the actual mixing time.

For example, (14) also gives the change in this test when
$$
 c_\square(t_L-\rho)=2+s\frac{\log\log L}{\log L}.
$$
The test succeeds for fixed $s>1$ and fails for fixed $s<1$. We leave the finer moving case $s=1$ open.

## 3. A sharp three-dimensional threshold

For the rest take $d=3$. Put
$$
          \alpha=c_{11}(t-\rho),\qquad
          c_{11}=12/(\pi g_W(1,1)).
$$
We will show that if $\alpha\le1$ then $F_L\to1$. If $\alpha>1$ the probability of visiting all sites has a limit strictly between zero and one.

### 3.1. Many misses for $\alpha\le1$

Select sites $i=(1,1,k_i)$ with $\lceil\sqrt L\rceil\le k_i\le\lfloor L/2\rfloor$ at successive spacings $D=\lceil\sqrt{\log L}\rceil$, starting at the first such integer. For each one define a nonnegative random variable on the ordinary stabilization
$$
 X_i=(1-A_i/N)^{-m}\mathbf1_{M_i}
         \prod_{y\ne i} h_i(y)^{s_y}.
$$
Subscripts specify the target in [the change of walk](walks.md). By the conditional full-path identity $\mathbb E X_i=1$ and weighting the stopped history by $X_i$ gives precisely its tilted law. Let
$$
              Y_i=X_i\mathbf1_{\{X_i\le k_i^\alpha(\log\log L)^C\}} .
$$
By the high-probability statement following [(12)](edges.md), $\mathbb E Y_i=1-o(1)$ uniformly, for sufficiently large fixed $C$. Indeed on the tilted event the log of $X_i$ equals $(t-\rho)A_i+O(1+\log\log\log k_i)$.

For distinct selected targets we have
$$
                         \mathbb E X_i X_j\le 1+o(1)
                         \tag{15}
$$
uniformly. Here is why the overlap of the two weights is negligible, even for the same final configuration. Let $h_{ij}$ be the chance for an ordinary walk to avoid both targets, and $A_{ij}=\sum_y(1-h_{ij}(y))$. By the Markov property at the first hit and (11),
$$
 0\le A_i+A_j-A_{ij}\le C D^{-3}(A_i+A_j).
$$
Moreover away from the targets $h_{ij}\ge c>0$ for large $L$. In fact from every site at least one target is at distance $D/2$ or more, and the other single-target avoidance has a uniform positive lower bound. Thus
$$
 \log\frac{h_i(y) h_j(y)}{h_{ij}(y)}
 \le C J_i(y)J_j(y),\qquad
 \sum_{y\ne i,j} J_i(y)J_j(y)\le C D^{-3}(A_i+A_j).
$$
The first inequality uses $h_{ij}\ge1-J_i-J_j$. The second uses (11) for the farther target. On $M_i\cap M_j$ compare the product with the two-target version of the full-path identity, using $s_y\le1$. This gives
$$
 \mathbb E X_iX_j\le
 \exp(CD^{-3}(A_i+A_j))
 \frac{(1-A_{ij}/N)^m}{(1-A_i/N)^m(1-A_j/N)^m}.
$$
The log of the upper bound is at most $C D^{-3}\log L+C(\log L)^2/N=o(1)$, proving (15).

Use weights $v_i=k_i^{-\alpha}$, $S=\sum_i v_i$. Even at equality $S\ge c(\log L)/D$. Thus $\sum_i v_iY_i$ has mean $(1-o(1))S$, second moment at most
$$
 (1+o(1))S^2+(\log\log L)^C S=(1+o(1))S^2
$$
by (15) and truncation. Consequently it exceeds $S/2$ with probability tending to one. Each nonzero summand requires a distinct miss and is bounded by $(\log\log L)^C$. This proves divergence of the number of missed sites in probability, including at the threshold.

In fact, writing $Z_L$ for the number of missed sites, we have in probability
$$
 \frac{\log(1+Z_L)}{\log L}\to 1-\alpha\quad (0<\alpha<1),
 \qquad
 \frac{\log(1+Z_L)}{\log\log L}\to1\quad(\alpha=1).
 \tag{16}
$$
For the upper bounds, sum (13) with $p=5$ over $O(k^2)$ sites per depth and sum (10) over the bounded remaining offsets. This gives
$\mathbb E Z_L\le C(1+\sum_{k\le L}k^{-\alpha})(\log\log L)^C$
for large $L$, enough by Markov. For the lower bound when $\alpha<1$ the preceding argument has $S\ge c L^{1-\alpha}/D$.

At equality take **all** the indices in the indicated range, so $S\asymp\log L$. Pairs at separation at least $D$ still obey (15). For pairs at separation $d_0$ between a sufficiently large constant $D_0$ and $D$, the same argument bounds the second moment of the pair by $\exp(C_1 d_0^{-3}\log L+o(1))\le L^{1/4}$, by choosing $D_0$ large enough. Their weighted contribution is $O(D L^{1/4}\sum_{k\ge\sqrt L} k^{-2})=o(1)$. For the bounded separations below $D_0$, use $v_iY_i\le(\log\log L)^C$ and $\mathbb E Y_j\le1$. This costs at most $C D_0 S(\log\log L)^C=o(S^2)$ including the diagonal. The same concentration argument proves the second lower bound in (16).

### 3.2. Localization at the corners for $\alpha>1$

At each depth $k$ there are $O(k^2)$ sites. By (13) with $p=5$ the contribution from $b\ge B$ beyond $k>K$ is summably small as $K$ grows. For bounded $b$ there are only $O_B(1)$ sites per depth and (10) is summable too since $\alpha>1$ and $c_{ab}\ge c_{11}$. Therefore
$$
        \lim_{K\to\infty}\ \sup_{L\ge 2K+1}
           \Pr(\text{some miss at depth }k>K)=0.
 \tag{17}
$$
The same estimate applies at any slightly reduced density still above the threshold.

Consider the positive octant with independent Poisson starts of mean $t$ and independent stacks, and killing at its coordinate planes. Define its visited set by increasing finite boxes anchored at the corner and taking the union. Monotonicity makes this well defined without any infinite-system stabilization assumption. Write $q(t)$ for the probability of visiting the whole octant. Then
$$
                         1-F_L\longrightarrow q(t)^8 .
 \tag{18}
$$

To see this first fix $K$ and test the eight corner boxes of side $K$. Restrict starts and dynamics separately to the larger boxes at the same corners of fixed side $M\ge K$, killing immediately on exit. As $L\to\infty$ the starts in the eight boxes jointly tend in total variation to independent Poisson inputs, by multinomial convergence. Thus for this local test the limit is the eighth power of the corresponding octant box probability.

Here is a justification for sending $M\to\infty$ even at a possible discontinuity in $t$. Couple a Poisson number $T$ of mean $tN$ with the deterministic $m$ by using one ordered list of independent starts and the same stacks. With probability bounded below we have $m\le T\le m+\sqrt{tN}$ by the Poisson central limit theorem, independently of the deterministic-$m$ experiment. On that event the additional starts miss the eight fixed $M$-boxes except with probability $O(M^3/\sqrt N)$. Global visits increase and local tests are then unchanged. Hence the probability that a given tested site is visited globally but missed locally for the deterministic input is at most a constant times that probability with Poisson input, plus $o_L(1)$ at fixed $M$. For Poisson input at each corner it is at most the difference of the octant and side-$M$ visit probabilities, by monotonicity. This tends to zero as $M$ increases. A union bound over the fixed sites proves the required approximation. Now let $K$ increase and use (17) and continuity of probability for decreasing events, proving (18).

The limit is positive. Take the reduced density in (17) for a first group of starts and choose $K$ so the sites outside the corners are covered with probability at least $1/2$ for all large sizes. The remaining independent starts have probability bounded below of occupying every one of the $8K^3$ corner sites at time zero. By monotonicity their addition preserves coverage of the others. The limit is also strictly below one, since the origin-facing corner has bounded mean exit time by the product of three half-line survival probabilities. Thus $A_x$ there is bounded and even all the full paths avoid that corner with probability bounded below.
