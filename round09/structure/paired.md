# A symmetric conditional mean for any isotropic log-concave vector

Proof draft. The external input is the third-moment estimate recorded in [Bizeul, Klartag and Lehec, arXiv:2610.05474v2, Lemma 6.1, pp. 21–22](https://arxiv.org/pdf/2610.05474v2#page=21). Their lemma derives the estimate from a quadratic variance bound. We use its stated constant, without needing their full Poincaré theorem. This note does not assess priority.

## Statement

Let $\mu$ be a log-concave probability on $\mathbb R^d$ with mean zero and covariance $I$. There is a coupling of $X\sim\mu$ and $G\sim N(0,I)$ such that $b(g)=\mathbb E[X\mid G=g]$ has an odd version and
$$
 R=\mathbb E[XG^{\mathsf T}]=R^{\mathsf T}\succeq \frac1{\sqrt{18}}I. \tag{1}
$$
In particular $Y=b(G)$ is origin-symmetric, $\mathbb E[X\mid Y]=Y$ and
$$
 \mathbb E YY^{\mathsf T}\succeq RR^{\mathsf T}\succeq \frac1{18}I.
$$
The first inequality follows by taking the covariance of $Y-RG$. Conditional Jensen gives $Y\preceq_{\rm cx} X$ in convex order. No log-concavity of $Y$ is claimed.

The construction drives two conditional laws by opposite copies of one Brownian motion. Their means remain opposite even though the initial law need not be symmetric. The common speed depends on both inverse covariances.

## 1. Construct the paired evolutions for bounded support

Initially suppose $|X|\le M$ almost surely. For parameters $u\in\mathbb R^d$ and real symmetric $B$ put
$$
 \mu_{u,B}(dx)=
 \frac{e^{u\cdot x-x^{\mathsf T}Bx/2}\mu(dx)}
 {\int e^{u\cdot z-z^{\mathsf T}Bz/2}\mu(dz)}.
$$
Use two parameter pairs indexed by $\eta\in\{+1,-1\}$, both starting at $(0,0)$. For the current tilted law $\mu_t^\eta$ write $m_\eta,A_\eta,H_\eta$ for its mean, covariance and inverse covariance. With a fixed $\alpha>0$ define
$$
 D=(\alpha I+H_++H_-)^{-1/2},\qquad C_\eta=H_\eta D .
$$
Here powers of a positive definite matrix mean its symmetric powers. In particular $C_\eta$ need not be symmetric. Let $W$ be standard $d$-dimensional Brownian motion and solve
$$
 du_\eta=\eta C_\eta\,dW+C_\eta C_\eta^{\mathsf T}m_\eta\,dt,\qquad
 dB_\eta=C_\eta C_\eta^{\mathsf T}\,dt. \tag{2}
$$
Bounded support makes the means and covariances smooth for every finite parameter pair. The tilted measure is equivalent to the original full-dimensional measure, so $A_\eta$ is positive definite at every such pair. All coefficients are locally Lipschitz and the standard local strong solution exists up to explosion. Along it $B_\eta\succeq0$, so the tilted laws are log-concave.

Until leaving any bounded parameter region we can apply Itô's formula and differentiate under the integral. For bounded measurable $f$, suppressing the subscript $\eta$,
$$
 d\mu_t^\eta(f)
 =\eta\left(\int f(x)(x-m)^{\mathsf T}\,\mu_t^\eta(dx)\right) C\,dW . \tag{3}
$$
Indeed the unnormalized density $q(x)$ satisfies
$dq(x)/q(x)=\eta x^{\mathsf T}C\,dW+x^{\mathsf T}CC^{\mathsf T}m\,dt$.
The same expression with $m$ in place of $x$ is the relative differential of its integral. The quotient rule cancels the drift. In particular
$$
 dm_\eta=\eta D\,dW,\qquad m_+=-m_- .
$$
Differentiating the second moment and subtracting $d(mm^{\mathsf T})$ gives
$$
 dA=\eta\sum_{k=1}^d S_k\,dW_k-D^2\,dt,\qquad
 S_k=\int (x-m)(x-m)^{\mathsf T}\langle x-m,C e_k\rangle\,\mu_t^\eta(dx).
 \tag{4}
$$

## 2. A dimension-free bound for the inverse covariance

For any centered isotropic log-concave $U$ write
$T(v)=\mathbb E[UU^{\mathsf T}\langle U,v\rangle]$.
The cited third-moment bound gives
$$
 \|T(v)\|_{\rm HS}^2\le 8|v|^2. \tag{5}
$$
Equivalently, if one starts with $\operatorname{Var}(U^{\mathsf T}Q U)\le\kappa\|Q\|_{\rm HS}^2$ for all symmetric $Q$, Cauchy–Schwarz against $\langle U,v\rangle$ gives (5) with $\kappa$ in place of $8$. The argument below then replaces $9$ everywhere by $1+\kappa$.

Apply (5) at each time to $U=A^{-1/2}(x-m)$ under the tilted law. Let $L=A^{1/2}C$. The inverse order for positive definite matrices gives $D^2\preceq A$, hence
$$
 LL^{\mathsf T}=A^{-1/2}D^2 A^{-1/2}\preceq I,\qquad
 CC^{\mathsf T}=H D^2 H\preceq H .
$$
We have $S_k=A^{1/2}T(Le_k)A^{1/2}$. By symmetry of the third-moment tensor, $T(Le_k)v=T(v)Le_k$. Thus
$$
 v^{\mathsf T}\left(\sum_k T(Le_k)^2\right)v
 =\|T(v)L\|_{\rm HS}^2\le8|v|^2 .
$$
Itô's inverse formula, or differentiating $AH=I$ to second order, gives
$$
 dH=-\eta\sum_k H S_k H\,dW_k+
 \left(H D^2 H+\sum_k H S_k H S_k H\right)dt .
$$
The drift is bounded above in matrix order by
$$
 H+H^{1/2}\left(\sum_k T(Le_k)^2\right)H^{1/2}
 \preceq9H . \tag{6}
$$
No commutation of $D$ with either covariance was used.

## 3. Stopping and removing the stopping times

Let $\tau_j$ be the first time the sum over both signs of $|u_\eta|+\|B_\eta\|_{\rm HS}$ reaches $j$. For any fixed $j$, the stopped parameters range over a compact set on which all coefficients and the inverse covariances are bounded. Apply (6) to any deterministic vector $v$ and stop. The martingale has mean zero. Positivity gives
$$
 \mathbb E\,v^{\mathsf T}H_{t\wedge\tau_j}v
 \le |v|^2+9\int_0^t\mathbb E\,v^{\mathsf T}H_{s\wedge\tau_j}v\,ds .
$$
Gronwall yields $\mathbb E H_{t\wedge\tau_j}\preceq e^{9t}I$ for each sign. For fixed $T<\infty$ this implies
$$
 \mathbb E\int_0^{T\wedge\tau_j}\|C_\eta\|_{\rm HS}^2\,ds
 \le d\int_0^T e^{9s}\,ds=:K_T,
$$
since $C_\eta C_\eta^{\mathsf T}\preceq H_\eta$. In (2) the expected suprema of the stopped $B_\eta$ norm and the norm of the drift integral for $u_\eta$ are at most $K_T$ and $M K_T$, respectively. For the martingale part the expected supremum norm is at most $2\sqrt{K_T}$ by the $L^2$ maximal inequality and the Itô isometry. Consequently
$$
 \mathbb P(\tau_j\le T)\le 2\big((1+M)K_T+2\sqrt{K_T}\big)/j .
$$
The solution is global. Fatou on each quadratic form yields
$$
 \mathbb E H_\eta(t)\preceq e^{9t}I. \tag{7}
$$
For bounded $f$, (3) is now a bounded local martingale and therefore a true martingale. In particular $\mathbb E\mu_T^\eta=\mu$ for each sign.

## 4. A Gaussian channel with odd conditional mean

Put $h(t)=(\alpha+2e^{9t})^{-1/2}$. From (7),
$$
 \mathbb E D_t\succeq h(t)I. \tag{8}
$$
For clarity, for any deterministic unit $v$ use scalar Jensen with $s\mapsto s^{-1/2}$, first on the spectral weights of $v$ for $D_t^{-2}$ and then on the randomness. This gives
$\mathbb E v^{\mathsf T}D_tv\ge (\mathbb E v^{\mathsf T}D_t^{-2}v)^{-1/2}\ge h(t)$.

Fix $T>0$. Choose a fair sign $\varepsilon$ independent of the Brownian path and sample $X$ conditionally on the path and sign from $\mu_T^\varepsilon$. Then $X\sim\mu$ by (3). Define
$$
 \sigma^2=\int_0^T h(t)^2\,dt,\qquad
 G=\frac{\varepsilon}{\sigma}\int_0^T h(t)\,dW_t .
$$
The deterministic integrand and the independent sign give $G\sim N(0,I)$. The conditional mean of $X$ given the path and sign is $\varepsilon m_+(T)$. The joint law of this mean and $G$ is invariant under simultaneous negation, by flipping the sign alone. Therefore $\mathbb E[X\mid G=g]$ has an odd version. In particular no symmetry of the tilted laws is required.

Using (8), the martingale cross isometry and $m_+(T)=\int_0^T D_t\,dW_t$ give
$$
 \mathbb E[XG^{\mathsf T}]
 =\frac1{\sigma}\int_0^T h(t)\mathbb E D_t\,dt
 \succeq \sigma I . \tag{9}
$$
The cross matrix is symmetric. Square integrability is automatic here from $D^2\preceq\alpha^{-1}I$. For $\alpha=1$ the variance parameter $\sigma^2$ tends to $\log(3/2)/9$ as $T\to\infty$. More generally taking $T\to\infty$ and $\alpha\downarrow0$ gives
$$
 \sigma^2\longrightarrow\int_0^\infty \tfrac12 e^{-9t}\,dt=\frac1{18}.
$$
For the unweighted Brownian endpoint one may instead take $G=\varepsilon W_T/\sqrt T$. The same argument gives the positive lower bound $T^{-1/2}\int_0^T h(t)\,dt$ in (9) at every fixed $T>0$.

## 5. Removing bounded support and taking the parameter limit

For a general isotropic log-concave $\mu$, condition it on a ball centered at zero with radius $j$, then recenter and apply the inverse symmetric square root of the conditional covariance. For all sufficiently large $j$ this gives bounded, isotropic log-concave laws $\mu_j$. The conditional means tend to zero and the covariances to $I$ by integrability. Consequently $\mu_j$ converge weakly to $\mu$ and their squared norms are uniformly integrable. The latter follows also by bounding the affine maps uniformly and using the second-moment tails of $\mu$.

Use the preceding construction with $\mu_j,\ T=j,\ \alpha=1/j$. The joint laws of $(X_j,G_j)$ are tight by their marginals. Any weak subsequential limit has the desired marginals. The cross matrices converge along that subsequence because $|X_j||G_j|\le(|X_j|^2+|G_j|^2)/2$ is uniformly integrable. Hence (9) gives (1).

Finally, for every bounded continuous scalar $\varphi$, oddness implies
$$
 \mathbb E\big[X_j\{\varphi(G_j)+\varphi(-G_j)\}\big]=0 .
$$
This passes to the limit by uniform integrability of $|X_j|$. Testing the limiting conditional expectation against such functions shows $b(g)+b(-g)=0$ for Gaussian-almost every $g$. Replacing $b$ by $(b(g)-b(-g))/2$ gives an everywhere odd version after choosing a finite measurable representative. This proves the statement.

## 6. Optional exact normalization

The cross matrix can be made exactly $cI$ for any $0<c\le1/\sqrt{18}$. Take an independent standard Gaussian $Z$ and put
$$
 G'=cR^{-1}G+(I-c^2R^{-2})^{1/2}Z.
$$
By (1) the square root exists. Then $G'$ is standard Gaussian and $\mathbb E[X(G')^{\mathsf T}]=cI$. The pair $(G,G')$ is jointly centered Gaussian. Thus $\mathbb E[X\mid G']=\mathbb E[b(G)\mid G']$ has an odd version by simultaneous sign symmetry. This gives an exactly specified linear part of the conditional mean.
