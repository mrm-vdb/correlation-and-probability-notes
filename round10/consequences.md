# What the correlation formula predicts

Proof draft. All notation refers to the [main comparison](correlations.md). We give consequences separately so the nonquantitative and scalar cases are easy to check.

## 1. Support determines the logarithmic coefficient

For a fixed centered identity covariance law $\mu$, let $a$ be the radius of the largest Euclidean ball about zero contained in the closed convex hull $K$ of its support. Then
$$
 \lim_{n\to\infty}(\log n)\lambda_n(\mu)=a^2 ,
$$
including $+\infty$ when $K=\mathbb R^d$.

Indeed if $S G_R\preceq_{\rm cx}\mu$, the distance to $K$ has expectation zero under this law. The support forces $SR\le a$ almost surely. Conversely, for $0<b<a$, the ball $bB$ lies in the convex hull of finitely many conditional means $m_j$ of $\mu$ on positive probability sets. To see this, choose a polytope containing $bB$ in its interior and contained in the interior of $K$. Approximate each vertex by convex combinations of support points, then replace those points by conditional means on small neighborhoods. The initial strict containment persists.

For nonnegative convex $\varphi$ vanishing at zero,
$$
 \sup_{bB}\varphi\le\max_j \varphi(m_j)\le C_b E_\mu\varphi,\qquad
 E\varphi(bG_R/R)\le (C_b E|G_R|/R) E_\mu\varphi .
$$
Thus the deterministic scale $b/R$ is feasible for large $R$. These tests suffice by centering. Take $b\uparrow a$ and apply (1) of the main comparison.

In particular, for centered standardized uniforms on an interval, the fraction is asymptotic to **$3/\log n$**. The compatible correlations of uniforms are exactly Spearman rho matrices, since one may take the uniforms themselves as continuous observations. Compare [Wang, Wang and Wang](https://arxiv.org/abs/1810.03477), who give incompatible examples. This answers a different, worst-case scaling question. It does not characterize membership for each fixed matrix. For unbiased signs we recover the leading term of [Wu and Yang](https://arxiv.org/abs/2612.07169). For the standardized Bernoulli law with fixed probability $p\le1/2$ the coefficient is $p/(1-p)$.

## 2. What survives in every dimension?

With $G$ standard Gaussian, the limit of $\lambda_n$ equals
$$
 \max\{E S^2 : S\ge0,\quad S G\preceq_{\rm cx}\mu,\quad S\text{ independent of }G\}.
$$
Every scale feasible on the right works for all $n$. Generate Gaussian vectors with the desired block covariance, multiply all of them by the same independent $S$, then use conditionally independent martingale kernels. In the other direction, along $R\to\infty$ take near optimizers for $B_\mu(R)$. They have bounded second moments. Also $|S G_R|^2$ are uniformly integrable by testing $(|x|^2-u)_+$ under convex order, then letting $u\to\infty$. Independence and $\Pr(|G_R|\ge1)$ bounded away from zero imply uniform integrability of $S^2$ too. Take a weak limit of the scales. Independence persists, second moments converge, and convex order passes to the limit by lower semicontinuity of the nonnegative tests. Apply the main comparison.

Thus **every** block correlation in every size is possible exactly when $\mu$ is a centered spherical Gaussian scale mixture. At equality the conditional mean has the same second moment as the endpoint, so the martingale coupling is constant along its fibers. This last assertion is also natural from classical results on spherical distributions. We make no priority claim for it. Random scaling is essential here. A variance-one nonconstant scale mixture can have $E|X|<E|G|$, excluding deterministic scale one.

## 3. Intermediate rates without a bounded support

For a fixed rotation invariant law with
$$
 -\log \Pr(|X|>x)\sim a x^\beta,\quad a>0,\quad \beta>2 ,
$$
the answer is
$$
 \lambda_n\sim (2a)^{-2/\beta}(\log n)^{2/\beta-1}.
$$
Set $s_*=(2a)^{-1/\beta}R^{2/\beta-1}$. In the radial case averaging convex tests over rotations reduces comparison to increasing convex functions of the radius, hence to $(|x|-u)_+$ for $u\ge0$. Fix $0<\eta<1$ and put $s=(1-\eta)s_*$. For all sufficiently large $u\le sR$,
$$
 a u^\beta\le (1-\eta)^\beta (u/s)^2/2 .
$$
The strict slack absorbs the asymptotic errors. Thus beyond some fixed $u_0$ the tail of $s|G_R|$ is bounded by that of $|X|$, using the Gaussian radial tail and conditioning on the ball. Integrate the tails there. For $0\le u\le u_0$ the left stop-loss expectation tends uniformly to zero while the right is bounded below by the value at $u_0$. This gives the lower bound.

For the upper bound test $(|x|-(1+\eta/2)s_*R)_+^2$. The expectation under $\mu$ is at most $\exp(-((1+\eta/2)^\beta+o(1))R^2/2)$ by tail integration. On $S\ge(1+\eta)s_*$ and $(1-\eta/8)R\le |G_R|\le R$, the test is at least $c_\eta S^2R^2$. The latter Gaussian shell has probability at least $\exp(-(1+o(1))R^2/2)$. Independence forces $E[S^2 1_{\{S\ge(1+\eta)s_*\}}]$ to be exponentially small. Let $\eta\downarrow0$.

## 4. A quantitative caution about varying marginals

One may sharpen the upper estimate of the main comparison uniformly for $0\le u\le L/2$. Replace $T^2$ by $L-u-200h$, $M$ by $\lfloor\exp((L-u)/2)\rfloor$, and keep $m=\lfloor n/M\rfloor$. The concentration uses the same $M/K$ estimate, while $K/m$ gains $e^{-u}$. This gives
$$
 \lambda_n\le (1+O(h/L))\frac{L}{L-u-200h}B_\mu(\sqrt L)+e^{-u}L^{-10}.
$$
Thus the relative equivalent holds even for varying laws with $B_\mu(\sqrt L)=n^{-o(1)}$, by taking $u=\log^+(1/B_\mu(\sqrt L))$.

It cannot hold uniformly down to arbitrarily small scales. Let $X$ be the standardized Bernoulli of probability $0<p\le1/(2n)$, $n\ge2$. Then $\lambda_n=p/(1-p)$ exactly. The lower limit on pairwise correlation gives the upper bound by taking two opposite Gram vectors. For any requested correlation matrix $\Gamma$, assign probability $p^2(1+\Gamma_{ij})$ to the event that exactly $i$ and $j$ are active. Allocate the remaining marginal probabilities to singleton events and put the rest on no events. These probabilities are nonnegative by the bound on $p$. Their covariances give the claimed fraction. Yet $B_\mu(R)=p/((1-p)R^2)$ exactly, since a centered two-point endpoint law dominates all centered variables in its interval and the Gaussian mixture is symmetric.

## 5. Even a fixed law can need very uneven scales

A counterexample to a proposed simplification. It is tempting to replace $S$ in the definition of $B$ by a constant when $B(R)\to0$. This can lose an unbounded factor even for one fixed symmetric law.

Set $w_k=2^{-k}$, $M_0=1$, $\sigma_0=2$, and define recursively for $k\ge1$
$$
 R_k=2\sqrt{k\,2^k}\,M_{k-1},\quad q_k=\Pr(G>R_k),\quad
 \sigma_k=\max(\sigma_{k-1},2/(q_k M_{k-1})),\quad
 M_k=\sigma_k R_k,\quad p_k=\frac{w_k}{\sigma_k^2 E G_{R_k}^2}.
$$
Here $G$ is scalar standard normal. All $E G_{R_k}^2\ge1/2$. Mix $\sigma_k G_{R_k}$ with probabilities $p_k$, putting the remainder at zero. This defines a symmetric unit variance $X$ since $\sum p_k\le1/2$. Keeping only component $k$ and replacing the rest by zero gives $B_X(R_k)\ge w_k$.

By contrast let $m_Y(q)$ be the mean of the top $q$ fraction of $Y$, splitting atoms when needed. For any centered law it equals $\inf_t(t+E(Y-t)_+/q)$ and so respects convex order. Earlier components contribute at most $M_{k-1}$ to this mean at $q_k$. All components $j\ge k$ together contribute at most
$$
 \frac1{q_k}\sum_{j\ge k}p_j \sigma_j E|G_{R_j}|
 \le\frac{2}{q_k\sigma_k}\sum_{j\ge k}w_j\le M_{k-1}.
$$
But $m_{G_{R_k}}(q_k)\ge R_k/2$ for large $k$ by the Gaussian tail. Hence any deterministic feasible scale has square at most $16M_{k-1}^2/R_k^2=4w_k/k$. Since the same argument applies to $G$ in place of $G_{R_k}$, no positive constant times $G$ is dominated by $X$. Nor can a nonzero $S G$ be dominated, since $E[S]G\preceq_{\rm cx}SG$ by Jensen. Thus the limiting fraction is zero.
