# A common random vector for arbitrary log-concave marginals

21 December 2026. Proof draft. The external input is [Bizeul, Klartag and Lehec, Lemma 6.1](https://arxiv.org/pdf/2610.05474v2#page=21), a third moment bound following from their cited quadratic variance estimate. The full KLS theorem is unnecessary. The comparison below needs neither the project's earlier entropy arguments nor its convex-body counterexample. Priority is open.

## Statement

Let $\mu_1,\ldots,\mu_m$ be centered log-concave probability laws with identity covariance in arbitrary finite dimensions $d_i$. For contractions $O_i:\mathbb R^r\to\mathbb R^{d_i}$ there is a joint law of $Z,X_1,\ldots,X_m$ with $X_i\sim\mu_i$ and
$$
 \mathbb E[X_i\mid Z]=O_iZ,\qquad
 \mathbb E Z=0,\qquad \mathbb E ZZ^T=\lambda I_r,\qquad
 Z\preceq_{\rm cx}N(0,T I_r).
$$
Here $p=\lceil\log(m+1)\rceil$, $T=1/p$ and one may take
$$
 \lambda=(m+1)^{-1/p}\frac{1-e^{-(4p+5)T}}{4p+5}.
$$
Thus the variance scale is of order $1/\log(2m)$, with no factor for ambient dimension. Convex order means domination in expectation for all convex tests. Sign symmetry of the inputs is unnecessary.

One consequence concerns attainable correlations. For any positive semidefinite block matrix $\Gamma$ with identity diagonal blocks the covariance
$$
 (1-\lambda)I+\lambda\Gamma
$$
is attainable with the prescribed marginals. Factor $\Gamma_{ij}=O_iO_j^T$ and make the $X_i$ conditionally independent given $Z$. In particular, for a real symmetric block cost $Q$ the maximum expected quadratic form with these marginals is at least
$$
 \lambda b_\gamma(Q)+(1-\lambda)\operatorname{tr} Q,
$$
where $b_\gamma$ is the Gaussian maximum, equivalently the semidefinite optimum over block correlations. For zero diagonal blocks the loss is at most logarithmic, sharp already for scalar uniforms.

## Constructing the joint law for a positive weight

It suffices first to obtain $\mathbb E Z^T R Z\ge\lambda\operatorname{tr}R$ for each fixed $R\succ0$, keeping the conditional means and upper Gaussian domination. Initially take all marginals compactly supported. Use one standard $r$-dimensional Brownian motion $W$ and run the [tilted laws in the paired argument](structure/paired.md) with controls $C_i$ of size $d_i\times r$. Explicitly tilt each initial law by a density proportional to $\exp(u_i\cdot x-x^TF_i x/2)$, starting with zero parameters. At each time write $a_i,A_i$ for the current mean and covariance. Set
$$
 P_i=A_i^{-1},\quad J=R^{1/(2p)},\quad
 T_i=J O_i^T P_i O_i J,\quad
 S=R+\sum_i T_i^p,\quad D=(J S^{-1/p}J)^{1/2},
 \qquad C_i=P_i O_i D.
$$
Evolve by
$$
 du_i=C_i\,dW+C_i C_i^Ta_i\,dt,\qquad dF_i=C_i C_i^Tdt .
$$
All coefficients are locally Lipschitz. In particular $p$ is an integer, $T_i$ can be singular, and $S$ is positive definite. The powers with negative exponent are taken only on positive definite matrices.

By monotonicity of the $1/p$ power, $S^{1/p}\succeq T_i$ and $S^{1/p}\succeq R^{1/p}$. Conjugate by $J^{-1}$ to get
$$
 D^{-2}\succeq O_i^TP_iO_i,\qquad D^2\preceq I,\qquad C_i^T A_i C_i\preceq I.
$$
The tilted law is a probability-valued martingale, with differential of its density equal to the density times $(x-a_i)^TC_i\,dW$. In particular $da_i=O_iD\,dW$. Thus at time $T$ each mean equals $O_i Z$ for the *same* vector $Z=\int_0^T D\,dW$. Sampling the terminal tilted laws gives the required marginals and conditional means.

## Controlling all the inverse covariances

Here and below localize the stochastic equations up to compact exits first. Drop the index $i$. For a variable $Y$ with the current law whitened to identity covariance, put
$$
 M_j=\mathbb E[Y Y^T\langle Y,A^{1/2}Ce_j\rangle],
 \qquad K=A^{1/2}CC^TA^{1/2}\preceq I .
$$
The whitened law is log-concave as the quadratic tilt has positive semidefinite parameter. By the cited third moment theorem $\sum_j M_j^2\preceq8I$. Indeed testing on $v$ gives the squared Hilbert–Schmidt norm of $\mathbb E[YY^T\langle v,Y\rangle]A^{1/2}C$, bounded by $8|v|^2$. The covariance differential is $dA=A^{1/2}(\sum_j M_j\,dW_j-K\,dt)A^{1/2}$. Matrix inversion gives
$$
 dP=P^{1/2}\left(-\sum_j M_j\,dW_j+(K+\sum_j M_j^2)\,dt\right)P^{1/2}.
$$
In particular $\mathbb E\operatorname{tr}P_{s\wedge\tau}\le d_i e^{9s}$ for compact exit times. Since $CC^T\preceq P$ and the means are bounded, integration bounds the total parameter drift in expected norm and the martingale supremum in expected squared norm on finite time intervals, uniformly in the exit level. Thus the probability of exit before any fixed time tends to zero. This also covers contractions with nontrivial kernels.

**Weighted trace estimate.** For any fixed rectangular $L$ put $B=L^T P L$. Then
$$
 \mathbb E\operatorname{tr} B_s^p \le
 e^{(4p^2+5p)s}\operatorname{tr} B_0^p. \tag{1}
$$
In fact the drift of $B$ is bounded above by $9B$. Its martingale coefficients have the form $N_j=B^{1/2}E_j B^{1/2}$ with symmetric $E_j$ and $\sum E_j^2\preceq8I$ by the polar decomposition of $P^{1/2} L$ and compression by a partial isometry. The second derivative term for the trace power is
$$
 \frac p2\sum_{k=0}^{p-2}\sum_j\operatorname{tr}(B^k N_j B^{p-2-k}N_j).
$$
Diagonalize $B$. Each inner sum is bounded by $8\operatorname{tr}B^p$ by weighted AM–GM on $\lambda_a^{k+1}\lambda_b^{p-1-k}$ against $\sum_j |(E_j)_{ab}|^2$, whose row and column sums are at most eight. Add the first derivative term, apply stopped Gronwall and then Fatou. This proof works for arbitrary deterministic congruences, which is essential because $R$ need not be scalar.

## The weighted lower bound

Apply (1) with $L=O_iJ$. We have $T_i(0)\preceq R^{1/p}$, so eigenvalue monotonicity gives $\operatorname{tr}T_i(0)^p\le\operatorname{tr}R$. Hence
$$
 \mathbb E\operatorname{tr}S_s\le (m+1)e^{(4p^2+5p)s}\operatorname{tr}R.
$$
For each realization,
$$
 \operatorname{tr}(RD^2)=\operatorname{tr}(R^{1+1/p} S^{-1/p})
 \ge\operatorname{tr}R\left(\frac{\operatorname{tr}S}{\operatorname{tr}R}\right)^{-1/p}.
$$
To see this, work in an eigenbasis of $R$, apply scalar Jensen to each diagonal entry of $S^{-1/p}$ using the spectral measure of $S$, then apply it to $S_{jj}/R_{jj}$ with weights $R_{jj}/\operatorname{tr}R$. Apply Jensen once more in probability. Integrating the resulting bound by Itô isometry gives exactly $\lambda\operatorname{tr}R$.

The [separation argument](small/covariance.md) now gives a single law with covariance exactly $\lambda I$. Upper convex order follows by filling the remaining Brownian bracket with independent noise, as detailed there. For unbounded inputs truncate each to a Euclidean ball, recenter and whiten. These laws converge in second moment. Take a weak limit of the constructed joint laws. The Gaussian upper bound gives uniform fourth moments of $Z$, and second moments of the other components converge. The conditional identities pass by testing against bounded continuous functions of $Z$, and the upper convex order passes by lower semicontinuity after subtracting supporting affine functions.

## Why the logarithm is necessary

Take a Euclidean $1/2$-net of the unit sphere in dimension $r$ with $N\le5^r$ points $u_i$. Use the scalar uniform law on $[-\sqrt3,\sqrt3]$ at every input. The conditional mean property for $O_i=u_i^T$ forces $|Z|\le 2\sqrt3$ almost surely, hence $\lambda r\le12$.

Even the correlation conclusion alone has this obstruction. Include the $r$ coordinate unit vectors in the list. Repeat each of the $N+r$ rows $k=N+r$ times. In a realization of the claimed covariance let $Y_i$ average the copies of row $i$. Then
$$
 \operatorname{Cov}Y=\lambda UU^T+(1-\lambda)I/k .
$$
Let $Z$ be the vector of the coordinate averages. For each original row, $\mathbb E(Y_i-u_i^T Z)^2=2(1-\lambda)/k$. Thus
$$
 \lambda r\le\mathbb E|Z|^2
 \le 8\left(3+\sum_{i=1}^N \mathbb E(Y_i-u_i^T Z)^2\right)\le40 .
$$
The number of inputs is at most $(5^r+r)^2$. Padding by extra variables gives the order for all large $m$. In the scalar case a logarithmic loss for related sign optimization is classical. Our claim concerns prescribed vector marginals and joint conditional means.
