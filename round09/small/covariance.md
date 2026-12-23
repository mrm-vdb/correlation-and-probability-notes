# Exact simultaneous covariance from a weighted estimate

Draft. This is a consequence of the simultaneous localization argument in Round 9. It concerns cost alone.

Let $O_i:\mathbb R^r\to\mathbb R^{d_i}$ be any $m$ contractions and $\mu_i$ centered isotropic log-concave laws. Suppose the weighted construction has the following property, in **all** latent dimensions and for all contractions. For every $R\succ0$ it produces a centered $Z$ and random vectors $X_i\sim\mu_i$ with
$$
 \mathbb E[X_i\mid Z]=O_i Z,\qquad
 \mathbb E Z^T R Z\ge \lambda\operatorname{tr}R,\qquad
 \mathbb E|Z|^4\le C_r, \tag{1}
$$
where $\lambda$ is independent of dimensions and the maps, and $C_r$ is nondecreasing. In the proposed construction $\lambda=c/\log(2m)$. Here is a consequence.

**Claim.** One can attain $\mathbb E ZZ^T=\lambda I_r$ exactly, together with all the conditional means in (1). In particular all the scaled projected vectors are simultaneously dominated in convex order by the given laws.

Indeed take the set of laws of $(Z,X_1,\ldots,X_m)$ satisfying the prescribed marginals, zero latent mean, conditional means and fourth moment bound, omitting the weighted lower bound. It is nonempty by $Z=0$, convex and compact for weak convergence. Tightness follows from the uniform fourth moment and fixed marginals. The moment upper bound is closed by lower semicontinuity. Write the conditional constraints as integrals of $(X_i-O_iZ)f(Z)$ against all bounded continuous $f$. They are closed by uniform integrability. Covariance of $Z$ is continuous here by the fourth moment, so attainable covariances form a compact convex set.

For any symmetric test $S$, restrict to its strictly positive eigenspace. Let $U$ be the isometric inclusion from that space, put $R=U^T S U$ and apply (1) with maps $O_i U$. Extend the resulting latent vector by $U$. The conditional constraints still hold and the new covariance $B$ satisfies
$$
 \operatorname{tr}(SB)\ge\lambda\operatorname{tr}(S_+)\ge\lambda\operatorname{tr}S.
$$
For an empty positive space use $Z=0$. Thus no linear functional strictly separates $\lambda I_r$ from the attainable covariances, as required.

In the localization construction the fourth moment is automatic since $Z=\int_0^tD_s\,dW_s$ with $D_sD_s^T\preceq I$ and $t\le1$. Itô applied to each fourth power gives $\mathbb E Z_j^4\le3t^2$, hence $C_r=3r^2$ suffices. Passing from coisometries to contractions in the weighted estimate uses only $O_i^TO_i\preceq I$ in the initial trace bound. For the nonexplosion argument with rank-deficient maps one can separately stop the trace of the inverse posterior covariance $A_i^{-1}$. Its drift is bounded by $9\operatorname{tr}(A_i^{-1})$ since $O_iD_sD_s^TO_i^T\preceq A_i$ and the whitened noise slices obey the sum-of-squares bound $8I$ from [Lemma 6.1](https://arxiv.org/pdf/2610.05474). Stopped Gronwall gives the required tail estimate.

Finally take any positive semidefinite block correlation matrix with identity diagonal blocks and factor it as $(O_i O_j^T)_{ij}$. Resample each $X_i$ conditionally independently given $Z$ from the previous conditional law. The resulting cross covariances are exactly $\lambda O_i O_j^T$ for $i\ne j$, and marginal covariances remain identity. Thus the whole block correlation set contracted by $\lambda$ about the identity is attainable with the prescribed marginals. This implies $b_\mu\ge \lambda b_\gamma+(1-\lambda)\sum_i\operatorname{tr}Q_{ii}$ for any symmetric quadratic cost, regardless of the signs of its diagonal blocks.

This argument depends on (1). It does not independently establish the localization estimate or address the entropy term.

## A subgaussian version

With the stochastic construction fix a common duration $T=1/p$, $p=\lceil\log(m+1)\rceil$. For the weighted estimate, the trace moment of order $p$ grows by at most $\exp((4p^2+5p)s)$ when the whitened third tensor bound is 8. Indeed the drift contributes $9p$ and the quadratic variation contributes $8\binom p2$ after weighted arithmetic–geometric mean. Integrating the resulting pointwise gain bound $(m+1)^{-1/p}\exp(-(4p+5)s)$ yields
$$
 \lambda=(m+1)^{-1/p}\frac{1-\exp(-(4p+5)T)}{4p+5}.
$$
Thus $T/\lambda$ is bounded by an absolute constant.

Impose in the compact convex set above the additional constraints
$$
 \mathbb E\exp(v\cdot Z)\le\exp(T|v|^2/2)\qquad(v\in\mathbb R^r).
$$
They are closed by lower semicontinuity and convex in the law. Each constructed stochastic integral satisfies them by the exponential martingale and $D_sD_s^T\preceq I$. Extension from the positive eigenspace preserves them. This proves that $Z/\sqrt\lambda$ can be taken isotropic and uniformly subgaussian.

In particular, when each $\mu_i$ is uniform on a convex body $K_i$ with barycenter zero and identity covariance, the support of $Z$ is contained in $\{z:O_i z\in K_i\text{ for every }i\}$ by the conditional means. Dilating this intersection by $1/\sqrt\lambda=O(\sqrt{\log(m+1)})$ therefore gives a set supporting an isotropic uniformly subgaussian probability. The dilation order cannot be lowered uniformly. Take the $O_i$ to be unit row vectors of a Euclidean $1/2$-net on $S^{r-1}$, with at most $5^r$ rows, and all $K_i=[-\sqrt3,\sqrt3]$. Then the intersection has radius at most $2\sqrt3$, whereas every isotropic vector has mean squared length $r$.

One can even require $Z\preceq_{\rm cx}N(0,T I_r)$ in this argument. For each stochastic construction, add $\int_0^T (I-D_sD_s^T)^{1/2}\,dB_s$ to $Z$ using an independent Brownian motion. The enlarged stochastic integral has deterministic matrix bracket $T I_r$ at time $T$ and is Gaussian by the Brownian characterization. The added term has mean zero conditional on the original randomness. Jensen gives the desired convex order. These upper bounds are closed convex constraints on the law of $Z$ by testing finite convex functions after subtracting supporting affine functions. They are preserved under extension from an eigenspace by adding independent Gaussian noise in its orthogonal complement.
