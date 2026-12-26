# Avoidance as a weighted expectation under a change of walk

Take $V=[1,L]^2\cap\mathbb Z^2$, $N=L^2$, and a fixed site $x$. Write $P$ for the killed walk, $G=(I-P)^{-1}$ and
$$
 J(y)=G(x,y)/G(x,x),\qquad h(y)=1-J(y),\qquad A=\sum_{y\in V}J(y).
$$
By walk symmetry and the Markov property $J(y)$ is the chance from $y$ of visiting $x$ before exit, allowing a visit at time zero. We use $h=1$ at the sink. There are $m=\lfloor tN\rfloor$ independent uniform all-active starts.

## 1. The tilted stabilization

Let $M_x$ mean that $x$ is never visited. Prescribe independent labeled walk paths to exit, reading an increment only at an actual jump. Use independent choices for activation clocks and use no unexamined directions in selecting a label to move. The finite lengths of the walks bound the total jumps. Conditional on the stopped history, the unused tails at sleepers are independent walks started there. Thus if $s_y$ counts the final sleepers, the probability of avoidance by **all full paths** given that history is
$$
                    \mathbf1_{M_x}\prod_{y\ne x} h(y)^{s_y}.
$$
This is the equality case of [Titov, §2](https://github.com/DTitovAI/physics-commons-research/blob/a882910d8f7ec47133b74c919b0540d76364f141/pc-10368-wired-coverage/proof.md). We use the induced change of measure on the entire process.

Under conditioning on avoidance by all the full paths, the starts are independent with law $h(y)/(N-A)$, and each jump from $y\ne x$ uses probabilities
$$
                   P^h(y,z)=P(y,z)h(z)/h(y),
$$
including moves to the sink. This follows by conditioning one path at a time. The sleep rule is unchanged. With $\mathbb E^h$ denoting this law and $w(y)=-\log h(y)$ for $y\ne x$, inversion gives exactly
$$
 \Pr(M_x)=(1-A/N)^m
             \mathbb E^h\exp\left(\sum_{y\ne x}w(y)s_y\right).
 \tag{1}
$$
This formula avoids subtracting two small probabilities.

## 2. Estimates at a fixed corner offset

Take $x=(a,b)$ with positive fixed integer coordinates. The other corners follow by symmetry. Constants in this section may depend on $x$. Write $R_y=\max(y_1,y_2)$. Uniformly for large $L$,
$$
\begin{gathered}
 A=c_x\log L+O_x(1),\qquad
 c_x=\frac{8ab}{\pi g_Q(x)},\qquad
 g_Q(x)=G_{\mathbb Z_{>0}^2}(x,x),\\
 c_{(1,1)}=\frac{3}{3\pi-8}<c_x\quad(x\ne(1,1)),\\
 0\le w(y)\le C R_y^{-2}\quad(y\ne x),\qquad
 \sum_{y\ne x} w(y)=A+O_x(1).
 \tag{2}
\end{gathered}
$$
Within a square of side $m_0\le R/4$ at distance comparable to $R$ from zero and at distance at least $R^{9/10}$ from the boundary, the oscillation of $w$ is at most $C m_0 R^{-2-9/10}$ for large $R$.

Here are details, including the bounded remainder needed beyond the leading equivalent in [Titov, §5](https://github.com/DTitovAI/physics-commons-research/blob/a882910d8f7ec47133b74c919b0540d76364f141/pc-10368-wired-coverage/proof.md). Run the continuous-time walk at rate one. Its coordinates are independent rate-$1/2$ walks. Write $p_u(k)$ for the free coordinate kernel. For fixed $j,H$ its forward differences satisfy
$$
 |\nabla^j p_u(k)|\le C_{j,H}(1+u)^{-(1+j)/2}
               (1+|k|/\sqrt{1+u})^{-H}.
$$
Indeed in the Fourier integral the multiplier is $(e^{i\theta}-1)^j\exp(-u(1-\cos\theta)/2)$. For $u\ge1$ the Gaussian bound at zero gives the stated size and integration by parts $H$ times gives the decay, since each derivative costs at most $C_H\sqrt u$ in the integrated bound by rescaling. For $u\le1$ use bounded derivatives instead.

Reflection gives the half-line kernel difference $p_u(k-a)-p_u(k+a)$. With $a$ fixed, this costs an extra factor of $(1+u)^{-1/2}$ over the free bound by the difference estimate. Taking the product and integrating gives $G_Q(x,y)\le C R_y^{-2}$. The square kernel is bounded by the quadrant kernel, and $h(y)\ge c_x'>0$ away from $x$, since the finitely many remaining sites have a path to an axis avoiding $x$. This gives the bound on $w$ and the summable square error in replacing it by $J$. For the oscillation use the elementary interior gradient bound for bounded discrete harmonic functions on a ball of radius $r$, namely $C/r$ times the sup norm on the ball. One proof couples two adjacent rate-one walks. Evolve all perpendicular coordinates together and the separating coordinate independently until they agree. The probability of still being apart at time $u$ is $O((1+u)^{-1/2})$ by reflection. The chance of leaving before meeting is $O(1/r)$, as detailed below. Apply the coupling to $J$ at radius comparable to $R^{9/10}$, then the Lipschitz bound for $-\log(1-J)$ where $J$ is small.

For the coupling bound stop when the separation hits zero or $\lceil r/4\rceil$. It is a symmetric rate-one walk from one, so the upper exit has probability $O(1/r)$ and the mean stopping time is $O(r)$. Before this time either original walk leaves a ball of radius $r$ with probability at most $C/r$ by the stopped square martingale inequality. After meeting the walks stay together. This gives the claimed gradient estimate, taking a smaller ball to include the exit sites.

For the precise sum, quadrant survival from $x$ is $4ab/(\pi u)+O_x(u^{-2})$ at $u\ge1$. Indeed the first-coordinate survival is the sum of the free kernel at $1-a,\ldots,a$, with the analogous formula for $b$. Each term at a fixed offset is $1/\sqrt{\pi u}+O_x(u^{-3/2})$ by Taylor expansion of the Fourier integral at zero, using the cosine form and the Gaussian bound. The integral of quadrant survival up to $L^2$ is thus $(8ab/\pi)\log L+O_x(1)$. Stopping also at the far sides of the square changes this integral by $O_x(1)$. For the latter assertion the probability of reaching a far side before either axis is at most $C_x/L^2$, as we now show.

For a coordinate from $a$, the probability to hit $L+1$ before zero by time $u$ is bounded, for $u\ge L$, by
$$
              (C_a/L)\exp(-c L^2/u).
$$
First hit $\lfloor L/2\rfloor$ before zero, at cost $O_a(1/L)$, then bound a further displacement of order $L$ by the exponential martingale with parameter $cL/u$. For $u<L$ use the same estimate at $u=L$. To hit the far side at a time in $[u/2,u]$ before either axis, the other independent coordinate must survive to $u/2$, of probability at most $C_b/\sqrt u$ for $u\ge L$. Sum over dyadic times from $L$ to infinity and include the earlier exponentially small probability. The resulting bound is $O_x(L^{-2})$, for either far side. The square's residual mean beyond $L^2$ is $O_x(1)$ by its survival bound there and the maximum mean exit time $O(L^2)$. Hence the row sum of $G$ is $(8ab/\pi)\log L+O_x(1)$. Also $G(x,x)=g_Q(x)+O_x(L^{-2})$ by the strong Markov property at the far sides and the quadrant Green bound.

Finally, the quadrant diagonal at $(1,1)$ is $8-64/(3\pi)$ by the reflected potential-kernel computation in the cited §5. For $a\le b$ and $b\ge2$ that section's three-path flow bound gives $g_Q(a,b)\le 2a\le ab$, whereas $g_Q(1,1)>1$. This proves (2).
