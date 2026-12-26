# Local estimates under the avoidance tilt

Use the [walk notation](walks.md), $x=(a,b)$ fixed, $t>\rho=\rho_{\rm FE}(2,\lambda)$ fixed. We use the power-rate bound for the stationary total on an ordinary square $B$ of side $l$ from [our PC-10342 argument, (27)](https://github.com/JD-AI-Research-Labs/physics-commons-pc10342/blob/d8c49527f71c18de16f1f891899a38f7044d0a5a/threshold.md). With some $C,\gamma>0$,
$$
 \Pr_{\pi_B}\big(\big|S_B-\rho l^2\big|>C l^{2-\gamma}\big)
       \le \exp(-l^{3/2}) .
 \tag{3}
$$
This is an input to the refinement below. We use its proof for the model with uniform nearest-neighbor directions, including the identification of the stationary limit. Only this input has to hold at shrinking tolerance.

## 1. Replay and comparison

We recall some facts for either walk kernel. Use independent stacks of jump directions at each site and independent bits before successive jumps recording a nonempty run of sleep instructions, each of probability $\lambda/(1+\lambda)$. Given a total of $j$ initial and arriving active particles the stabilized output in jumps is $j$ minus the bit of rank $j$ (zero output at zero). This is nondecreasing. Sending forced jumps gives the least solution of the jump equations. Indeed no legal sequence can first exceed a solution. In particular jumps increase with input and enlargement of the host. Prescribing the actual import vector on a subsquare as extra initial particles and killing on exit from that subsquare reproduces its internal output. Advancing all those arrivals allows the actual internal jump subsequence, and its final counts solve the equations. These are the standard abelian and replay arguments, see [Levine and Liang](https://arxiv.org/abs/2110.14008) and [Titov, §3](https://github.com/DTitovAI/physics-commons-research/blob/a882910d8f7ec47133b74c919b0540d76364f141/pc-10368-wired-coverage/proof.md).

At any **fixed** all-active input on the subsquare, the final total is stochastically increasing in the input and bounded above in that order by the total from one active per site. For the former statement, route the added particles all the way to exit, forcing away sleep when necessary. Then stabilize the original input on the remaining fresh stacks. This acceptable stabilization has at least as many exits as legal stabilization of the augmented input by least action. For the latter statement add one at every site and first send all excess out legally with company. The law from one active per site is stationary under arbitrary additions by the same reasoning and abelianness. None of these comparisons conditions on a random actual import vector.

Hereafter use
$$
             R\le R_y<2R,\qquad
             U_R=R^6 (1+\log L)^2
$$
on the dyadic shells $R=2^k$. For large $R$, on any subsquare of side $v\le R/4$ in this shell all the one-per-site probabilities under the tilt are at most $\exp(C v^2/R^2)$ times their ordinary values. Indeed each labeled walk until exit from the subsquare has likelihood ratio $h(\mathrm{exit})/h(\mathrm{start})\le\exp(C/R^2)$ by (2). The sleeping and clock variables are unchanged. The same bound with $C$ adjusted holds from up to $C'v^2$ arbitrary starts, and on an enlarged shell from $R/2$ to $3R$.

For a site $y$ in this enlarged shell the number $u_y$ of actual jumps under the tilt satisfies
$$
                 \Pr^h(u_y>U_R)\le C e^{-c R^3}.
 \tag{4}
$$
Indeed use the full labeled paths. From independent tilted starts the expected combined visits are bounded by $C\sum_z G(y,z)$, since the path prefix ratio to a visit is $h(y)/h(z)$ and the start weight is $h(z)/(N-A)$. The expected lifetime from $y$ is at most $C R^2(1+\log L)$ by the quadrant survival bound $\min(1,C R^2/u)$ until $L^2$ and the residual mean estimate in [the walk calculation](walks.md). After the first hit the number of visits including it is geometric with mean at most $G(y,y)\le C R$. Indeed the first-return factor under the transform coincides with the original on paths avoiding $x$ and vanishes on the others. Visits to a single coordinate value before it hits zero give the last upper bound by the lazy one-dimensional Green formula. Thus the exponential moment at parameter $c_0/R$ of each label's visits is at most $1+(C/R)\mathbb E[\mathrm{visits}]$, by summing the geometric series. Independence and exponential Markov give (4).

## 2. Many jumps away from the boundary

First consider the ordinary killed square of odd side $v$ with $m'=\lfloor t' v^2\rfloor$ independent uniform starts at a fixed $\rho<t'<t$. Let $z$ be its center. We claim
$$
       \Pr(u_z<c v^2)\le C e^{-c v^\beta}
       \quad\text{for some }\beta>0 .
 \tag{5}
$$
Write $g=G_B(z,\cdot)$ on this square $B$. We have
$$
 \sum g\asymp v^2,\qquad \|g\|_\infty\le C\log(2v),\qquad
 \sum_{p\sim q}(g(p)-g(q))^2\le C\log(2v)
$$
with zero exterior. The first estimate follows by the exit martingale for squared distance and the coordinate upper bound. The second follows from the free two-dimensional return bound $C/(1+k)$ up to $k=v^2$, then applying the free bound on the second half of a path and geometric survival in blocks of $C v^2$ on the first half. The return bound follows by Fourier inversion or the central binomial estimate. The maximum is at the source. The last inequality follows by pairing $(I-P_B)g=\mathbf1_z$ with $g$.

Tile by squares of side $l=\lfloor\sqrt v\rfloor$. Except with probability $C e^{-c v^\beta}$, each full tile has at most $(\rho+C l^{-\gamma})l^2$ final sleepers. Indeed condition on all starts. At most $v^6$ jumps occur except with exponentially small probability, by the exit-time tails of the $O(v^2)$ independent full walks. Sum over all possible import counts on each tile boundary, at cost $\exp(C l\log v)$ per tile. At each fixed prescription use the upper stochastic comparison of §1 and (3). Thus the estimate holds simultaneously. Also, averaged over tiles the absolute error of replacing $g$ by its tile means on the full tiles has total sum at most $C v l\sqrt{\log(2v)}$ by Cauchy–Schwarz and the square Poincaré inequality (telescope along each coordinate and average). The omitted strip has weight $O(v l\log(2v))$. Hence
$$
                 \sum_y s_y g(y)\le (\rho+o(1))\sum g .
$$

Count visits to $z$ by the full walks, and subtract visits in the unused tails, counting the current position in each tail. This difference is precisely $u_z$. The full count has mean $(m'/v^2)\sum g$, and conditional on stabilization the tails have mean $\sum_y s_y g(y)$. Each sum deviates from its indicated mean by more than $\epsilon v^2$ with probability at most $C_\epsilon\exp(-c_\epsilon v^2/\log^2(2v))$. Indeed each independent summand within either calculation is a mixture of zero and a geometric variable of mean $O(\log(2v))$. Its centered exponential moment at $|s|\le c/\log(2v)$ is at most $\exp(C s^2\log^2(2v))$ by the geometric series. There are $O(v^2)$ terms. Apply the two bounds separately with small fixed $\epsilon$ to prove (5).

Return to the tilted square. At a site $y$ with $R\le R_y<2R$ and distance at least $R^{9/10}/2$ from the boundary, take the centered square of odd side $v$ comparable to $R^{3/4}$. It contains at least $\lfloor t'v^2\rfloor$ starts except with probability $e^{-c v^2}$ by the binomial tail and (2). Take that many in label order and kill on leaving this smaller square. Their law inside, conditional on sufficient starts, is independent sampling from probabilities proportional to $h$, followed by the tilted dynamics. Against ordinary uniform starts and ordinary full paths to local exit its density is bounded by $\exp(C v^2/R^2)$, including the start factors. Thus by (5) and monotonicity of jumps on common stacks, possibly decreasing $\beta$,
$$
             \Pr^h(u_y<c R^{3/2})\le C e^{-c R^\beta}.
 \tag{6}
$$
The selection of starts in this argument is independent of the instruction stacks.

## 3. From jump lower bounds to two-sided density estimates

On the dyadic shell $R\le R_y<2R$ use disjoint whole tiles $B$ of side $l=\lfloor R^{1/6}\rfloor$, keeping only tiles fully in the shell with distance at least $R^{9/10}$ from the outer boundary of $V$. Put
$$
             R_0=(1+\log\log L)^{48}.
$$
For $R\ge R_0$, except with probability at most $C\exp(-c R^\nu)$ under the tilted law for some $\nu>0$, all the kept tiles satisfy
$$
              \big|\sum_{y\in B}s_y-\rho l^2\big|\le C l^{2-\gamma}.
 \tag{7}
$$
This is a statement per shell. There is no factor depending polynomially on $L$.

By (4), (6) and a union bound the actual jumps on the exterior neighbors of these tiles lie between $c R^{3/2}$ and $U_R$, with the stated kind of error. The first $\lfloor c R^{3/2}\rfloor$ arrows at any such neighbor include at least $R$ arrows to each adjacent tile site, except with probability at most $Ce^{-c' R^{3/2}}$, by the bounded sum inequality. Indeed the tilted probabilities there are bounded below by a positive constant. Use the fixed prefix without conditioning on its being used. Thus every tile can be replayed with at least $R$ imports per boundary site, at most $4 U_R$ per site.

For fixed imported counts in this range and fixed original starts, the upper tail follows directly from §1 and (3). For the lower tail, first move the excess over one at each site of $B$ until all sites have at most one active. Such moves are legal with company. We show that with probability at least $1-C e^{-c R/\log(2l)}$ every site then has one. Route the initial particles one by one to the first unfilled position or exit, leaving one active on each filled site. This gives a legal order of the excess moves, terminating with the desired at-most-one configuration. Conceive independent walks for the routing, including unused tails. A missed site $z$ could have been hit by at most $l^2$ of the full walks, since only walks stopped inside have unused tails. Yet the expected number of hits by distinct full walks starting from the guaranteed $R$ particles per boundary site alone is at least $c R/\log(2l)$. Indeed for the ordinary killed tile kernel,
$$
 \sum_{y\in\partial B}G_B(y,z)\ge1,\qquad
 G_B(z,z)\le C\log(2l).
$$
The first follows by summing the exit probabilities from $z$ over last sites and using symmetry. Divide by the second to get the sum of hitting probabilities. For the tilted walks the hitting probabilities are multiplied by $h(z)/h(y)\ge1/2$, by stopping at the first hit. A lower binomial-type tail bound for independent indicators now applies since $l^2=o(R/\log(2l))$. Sum over $z$.

After successful filling, stabilization proceeds from one active per site with fresh stacks, so (3) and §1 also control the lower deviation. The number of fixed import vectors to test on a tile is at most
$$
 \exp(C l \log(2+U_R))
 \le\exp(C' l(\log R+\log\log L))
 =\exp(o(l^{3/2})).
$$
The last estimate is uniform for $R\ge R_0$ as $L\to\infty$. Conditional on the original starts the local stacks still have the required independent law for **each fixed vector**. Taking the union over these tests and the $O(R^2)$ tiles proves (7). No independence of the real imports and the internal stacks is used.

## 4. A logarithmic moment estimate

Let $Z=\sum_{y\ne x} w(y)(s_y-\rho)$. Each entire shell has absolute contribution bounded by a constant by (2). For $R\ge R_0$ on success of (7) the absolute contribution is bounded instead by $C R^{-\mu}$ for some $\mu>0$. Indeed the discarded strip has at most $C R(R^{9/10}+l)$ sites, including the shell edges and any intersection with the far sides of $V$. On kept tiles the oscillation estimate following (2) costs at most $C l R^{-9/10}$ after summing, and the density error costs at most $C l^{-\gamma}$. These bounds sum over the dyadic shells.

Let $B_*$ be the largest failed radius above or at $R_0$, or one if none fail. The deterministic bound is
$$
           |Z|\le C(1+\log R_0+\log B_*).
$$
By (7), every fixed positive moment of $B_*$ is bounded uniformly in $L$, by summing $R^p C e^{-cR^\nu}$ over the dyadic radii. Also with probability tending to one there is no such failure at all. Hence
$$
              |\log\mathbb E^h e^Z|\le C(1+\log R_0).
 \tag{8}
$$
Inserting this into (1) and using (2) gives
$$
 \log\Pr(M_x)=-(t-\rho)c_x\log L+O(1+\log\log\log L).
 \tag{9}
$$
All bounds hold uniformly when $t$ varies over a compact subset of $(\rho,\infty)$ by using one common $t'$ below that set. Here and throughout the iterated logarithms are only used for sufficiently large sizes.
