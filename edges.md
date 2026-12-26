# Edge sites in three dimensions

Now $V=[1,L]^3\cap\mathbb Z^3$. Keep the notation in [walks.md](walks.md), with $N=L^3$, $m=\lfloor tN\rfloor$ and $\rho=\rho_{\rm FE}(3,\lambda)$. Formula (1) is dimension independent. By reflection and permutation write a target as
$$
 x=(a,b,k),\qquad 1\le a\le b\le k\le(L+1)/2.
$$
Write $W=\mathbb Z_{>0}^2\times\mathbb Z$ for the infinite wedge with killing on exit and $g_W(a,b)$ for the diagonal of its Green function at $(a,b,0)$. For **fixed** $a,b$ we will prove, uniformly for large $k$,
$$
 A=c_{ab}\log k+O(1),\qquad
 \log\Pr(M_x)=-(t-\rho)c_{ab}\log k+O(1+\log\log\log k),
 \quad c_{ab}=\frac{12ab}{\pi g_W(a,b)} .
 \tag{10}
$$
In this statement and below, at fixed offsets constants can depend on the offsets.

## 1. Walk bounds

Each of the three coordinate walks has rate $1/3$. The reflection estimates of [walks.md, §2](walks.md) hold with this change of rate. In particular with $R=|y-x|_\infty\ge1$ we have
$$
 G_V(x,y)\le C_{a,b}(1+R)^{-3}.
 \tag{11}
$$
Indeed use the two half-line kernel differences and the third free kernel. At times $u\ge1$ their product is bounded by $C_{a,b} u^{-5/2}(1+R/\sqrt u)^{-H}$, for any fixed $H$ large enough. Integration gives (11), including the bounded time interval by the same kernel estimates. For $R\ge4k$ using also the half-line difference in the third direction gives $C_{a,b}k R^{-4}$ by telescoping over $2k$ shifts. If the third displacement realizes $R$ all such distances are at least $R/2$, and otherwise a different coordinate supplies the decay. Thus the sum of $J$ at distances beyond $k$ is $O(1)$. Also $h(y)\ge c>0$ for $y\ne x$ since even the corresponding free walk on $\mathbb Z^3$ has hitting probability bounded away from one at distinct sites. This follows by transience and the maximum principle, with the largest off-site free hitting probability attained at a neighbor. Transience follows from the integrable free return bound. In particular $w-J$ is summable with bounded sum off $x$.

Wedge survival at time $u\ge1$ is $6ab/(\pi u)+O_{a,b}(u^{-2})$ by reflection as before. Its integral to $k^2$ gives the leading logarithm in (10). The two far faces in the first two coordinates cost $O(1)$ in this integral by the argument for the square, with $k\le L$. Either face in the third coordinate costs at most
$$
 C\int_1^{k^2} \frac1u
          \exp[-c\min(k,k^2/u)]\,du+O(1)=O(1)
$$
by independence and the exponential martingale bound on maximal displacement. Beyond $k^2$, two half-line survival probabilities and the third half-line bound $C k/\sqrt u$ give integral $O(1)$. The diagonal differs from that on the wedge by $O(k^{-3})$ by the strong Markov property and the wedge version of (11) at distance at least $k$. This proves the first assertion in (10).

The strict minimum of $c_{ab}$ is at $a=b=1$. Indeed $g_W(1,1)>1$ by a two-step return. For $b\ge2$ send a unit flow to the nearest face, one third straight to it over $a$ edges and one sixth each on the four parallel paths with an initial sideways step. The energy in unit edge resistances is $a/9+4(a+1)/36$. Thus $g_W(a,b)\le 6(a/9+4(a+1)/36)\le 2a\le ab$. To see the first bound, telescope the killed Green function along the flow in a finite wedge approximation and apply Cauchy–Schwarz. The sum of squared edge differences of that Green row is six times the diagonal by the Green equation. Pass to the increasing limit.

## 2. Verification of the tilted estimates in dimension three

We give the changes and powers explicitly. The quantitative density input is again [PC-10342, (27)](https://github.com/JD-AI-Research-Labs/physics-commons-pc10342/blob/d8c49527f71c18de16f1f891899a38f7044d0a5a/threshold.md), now with error $C l^{3-\gamma}$ and probability at most $\exp(-l^{5/2})$ on the ordinary side-$l$ cube. Use dyadic shells $R\le |y-x|_\infty<2R$ with $R\le k$. The portion beyond these shells costs only $O(1)$ in the weighted mass by §1.

* The local likelihood comparison of [local.md, §1](local.md) on any side-$v$ cube in an enlarged shell uses the bound $\exp(C v^3/R^3)$, by (11). The expected visits to any site of the enlarged shell from all tilted full paths together are at most $C R^2(1+\log k)$. Indeed from that site the distances to the first two boundary planes are $O(R)$ and to the third are $O(k)$. Integrate the bound one to $R^2$, then $CR^2/u$ to $k^2$, then $C R^2 k/u^{3/2}$. The diagonal Green bound is now an absolute constant. Thus (4) holds with $U_R=R^6(1+\log k)^2$.
* On an ordinary side-$v$ cube use the proof of (5). The Green sum from its center is comparable to $v^2$, the diagonal is bounded and the sum of squared gradients is bounded. Whole tiles of side $l=\lfloor\sqrt v\rfloor$ have at most $(\rho+C l^{-\gamma})l^3$ final sleepers except with probability $C e^{-c v^\beta}$, for some $\beta>0$. In the replay argument take $v^7$ as cap on all jumps, so each tile costs $\exp(C l^2\log v)$, absorbed by the density bound. Here a crude sup norm bound on the boundary strip or a global Poincaré estimate is insufficient. Instead, within distance $v^{9/10}$ of the source the Green mass is $O(v^{18/10})$ by the free bound $C/(1+|y-z|)$ from integration of the heat kernel. The strip of width $2v^{9/10}$ at the outer boundary costs $O(v^{19/10})$ by the same free bound. Include any intersecting tiles by increasing these widths by $O(l)$. Elsewhere the local gradient bound from [walks.md](walks.md) is $C v^{-18/10}$. Multiplying its tile oscillation by the volume gives error $O(v^3 l v^{-18/10})=o(v^2)$. The full-path and remaining-tail visit counts have deviations of order $\epsilon v^2$ with probability at most $C_\epsilon e^{-c_\epsilon v}$ by summing $O(v^3)$ independent variables with geometric tails of bounded mean within each calculation. This proves (5) with some positive $\beta$ also in dimension three.
* Apply the resulting lower bound to boxes of side comparable to $R^{3/4}$, as in the derivation of (6), and keep tiles of side $l=\lfloor R^{1/6}\rfloor$ at distance at least $R^{9/10}$ from the outer boundary. For each boundary site the actual number of incoming arrows is again at least $R$ on the good event. At fixed imports the expected number of distinct full routing walks hitting any given tile site is at least $c R$, since the ordinary diagonal is bounded. This dominates the at most $l^3$ walks stopped inside, with failure probability $C e^{-c R}$. There are at most $\exp(C l^2(\log R+\log\log k))$ prescriptions per tile. This is $\exp(o(l^{5/2}))$ uniformly for $R\ge R_0=(1+\log\log k)^{48}$. Thus the analogue of (7) holds with error $C l^{3-\gamma}$ per tile, except with probability $C\exp(-c R^\nu)$ per shell.
* The oscillation of $w$ on a kept tile is at most $C l R^{-3-9/10}$ by harmonicity and (11). The discarded strip has volume $O(R^2(R^{9/10}+l))$ per shell. The same dyadic summation and largest-failed-radius estimate as in [local.md, §4](local.md) yield
$$
 \left|\log\mathbb E^h
       \exp\left(\sum_{y\ne x} w(y)(s_y-\rho)\right)\right|
 \le C(1+\log\log\log k).
 \tag{12}
$$
In addition, with tilted probability tending to one the absolute value of the sum in the exponential is at most $C(1+\log\log\log k)$. Combining (1), (12) and the bounded error in the first part of (10) proves the stated miss estimate.
