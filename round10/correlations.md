# Universal correlation shrinkage for prescribed vector marginals

21 December 2026 · Proof draft · No outside review or priority determination.

## The question and the answer

Fix a centered probability law $\mu$ of covariance $I_d$ on $\mathbb R^d$. Take $n$ copies, allowing arbitrary dependence. Let $\lambda_n(\mu)$ be the largest $\lambda\in[0,1]$ such that **every** positive semidefinite block matrix $\Gamma$ with $\Gamma_{ii}=I_d$ can be realized after replacing it by
$$
 (1-\lambda)I_{nd}+\lambda\Gamma
$$
as the covariance of such a coupling. The attainable set is compact and convex. Indeed, couplings are tight and products of coordinates are uniformly integrable by the fixed second moments and Cauchy–Schwarz. Independent sampling gives the center.

Let $G_R$ be a standard $d$-dimensional Gaussian conditioned on the ball of radius $R$, and write
$$
 B_\mu(R)=\sup\{E S^2 : S\ge0,\quad S G_R\preceq_{\rm cx}\mu,\quad S\text{ independent of }G_R\}.
$$
Convex order compares expectations of every convex function, including affine functions. Here one can test finite convex functions and allow infinite expectations after subtracting a supporting affine function. A comparison in this order is equivalent by Strassen to representing the smaller variable as a conditional mean of the larger one. The radius multiplier is allowed to be random.

**Claim.** Write $L=\log n$, $h=d\log(eL/d)+\log L$, with natural logarithms. For $d=o(L)$,
$$
 (1-O(h/L))B_\mu(\sqrt L)
 \ \le\ \lambda_n(\mu)
 \ \le\ (1+O(h/L))B_\mu(\sqrt L)+L^{-10}.                 \tag{1}
$$
The constants are numerical. No density, symmetry, or higher moment assumption on $\mu$ is required. In particular for every fixed isotropic $\mu$ this is an asymptotic equivalent, since $B_\mu(\sqrt L)\ge c_\mu/L$ as shown below. The error on the right is additive for varying laws.

The argument owes its scale and two key constructions to [Wu and Yang, *Quantitative bounds for graph Grothendieck constants*, §5](https://arxiv.org/pdf/2612.07169#page=11). They prove finer estimates in the random sign problem. Their proof uses random equipartition and spherical coverings with repeated vectors. Here independent buckets allow a short proof of one direction. For the converse, a covering alone would only see support. We need an empirical distribution of projections which can reproduce a truncated Gaussian in convex order, even after errors from the repeated copies. The Gaussian kernel and the correction in §3 serve that purpose.

The [Round 9 result](../round09/simultaneous.md) treats different log-concave laws of unrestricted dimensions. It gives a common conditional mean, a stronger requirement than matching correlations. This argument concerns the exact leading order for repeated marginals and uses a different mechanism.

## 1. Two preliminary facts

For $0<T<R$,
$$
 (T/R)^2 B_\mu(T)\le B_\mu(R)\le B_\mu(T).              \tag{2}
$$
The radius of $G_R$ stochastically dominates that of $G_T$. Conversely $(T/R)G_R$ has smaller radius in stochastic order than $G_T$, by the decreasing radial likelihood ratio on the same ball. Radial stochastic order implies convex order here by averaging over antipodal pairs. These comparisons persist after an independent random scaling.

There is $b_\mu>0$ such that **every** centered variable supported on the ball of radius $b_\mu$ is below $\mu$ in convex order. Indeed take $X\sim\mu$, $f=X1_{\{|X|\le m\}}-E[X1_{\{|X|\le m\}}]$ for $m$ large enough that $A=E X f^t$ is invertible. Given a small desired mean $y$ take density $1+f^t A^{-1}y$ relative to $\mu$. It is nonnegative, integrates to one and has mean $y$. Averaging over centered $y$ recovers $\mu$. This proves $B_\mu(R)\ge b_\mu^2/R^2$.

## 2. Attainment by independent buckets

Set $R^2=L+200h$. It suffices by separation to consider a symmetric objective $Q$ with zero diagonal blocks, normalized to have maximum $1$ over block correlations. For any nonzero such objective the maximum is positive by perturbation of the identity. Semidefinite duality with the strictly feasible identity gives
$$
 Q=\operatorname{diag}(B_{ii})-B,\qquad
 B=H^t H\succeq 0,\qquad \operatorname{tr} B=1,\qquad B\Gamma=0
$$
for an optimizing $\Gamma$. Write $H_i$ for the block columns. Draw $W$ Gaussian of covariance $\Gamma$ and put $Y_i=H_iW_i$. Almost surely $\sum_i Y_i=0$.

Independently assign each index a uniform label among $k=\lceil\sqrt n\rceil$ labels. If any index in a label has $|W_i|>R$, discard the entire label. Keep $V_i=W_i$ at surviving indices and put $V_i=0$ elsewhere. For each $i$, $V_i\preceq_{\rm cx}G_R$. Indeed the rule is invariant under simultaneous negation, so convex tests can be replaced by their even parts, minimized at zero. Relative to the full Gaussian we keep at most its contribution inside the ball above that minimum.

Let $A=\{i:|W_i|>R\}$, $r=|A|$, and let $q$ be the fraction of labels untouched by $A$. Given $W$ and the labels of $A$, the other indices survive independently with probability $q$. Thus
$$
 E\big[ |HV|^2\mid W,\text{ labels of }A\big]
 =q^2\left|\sum_{i\in A} Y_i\right|^2
   +q(1-q)\sum_{i\notin A}|Y_i|^2 .
$$
We have $E[q^2\mid W]\le e^{-r/k}$ and $1-q\le r/k$. Write $\tau=E|G|^2 1_{\{|G|>R\}}$ for a standard Gaussian $G$. For all $i,j$,
$$
 E |W_i|^2 1_{\{j\in A\}}\le\tau
$$
since among events of that probability the upper tail maximizes the integral. Use $|Y_i|^2\le\operatorname{tr}(B_{ii})|W_i|^2$, $\sum\operatorname{tr}(B_{ii})=1$, and $re^{-r/k}\le k/e$. This gives
$$
 E|HV|^2\le(k/e+n/k)\tau,\qquad
 E\sum_{i\text{ discarded}} |Y_i|^2\le(1+n/k)\tau .
$$
The second bound includes all of $A$ and then counts the remaining discarded indices. Consequently
$$
 E V^t Q V\ge 1-(1+2n/k+k/e)\tau\ge1-L^{-10}
$$
for large $n$. The last step follows from the Gaussian moment generating function at $\theta=(1-d/L)/2$, giving $\tau\le L(L/d)^{d/2}\exp(-\theta R^2)$.

Take independent $S$ admissible in $B_\mu(R)$. Each $SV_i\preceq_{\rm cx}\mu$. Draw the full marginals independently conditional on all of $S,V$, using a martingale kernel for each $SV_i$. The zero diagonal blocks give expected objective exactly $E S^2\,E V^t QV$. Taking the supremum and using (2) proves the lower estimate. This construction may depend on the objective, as permitted by separation.

## 3. A collection of frames with a uniform integration property

Put
$$
 T^2=L-200h,\quad D=\lceil L^{16}\rceil,\quad M=\lfloor\sqrt n\rfloor,
 \qquad \sigma^2=d/L,\qquad \rho^2=1-\sigma^2,\quad \rho>0 .
$$
Here $h=o(L)$, so $T^2\sim L$. Let $\gamma$ be standard Gaussian measure on $\mathbb R^d$. Define
$$
 k(x,y)=\sigma^{-d}\exp\left(\frac{|y|^2}2-\frac{|y-\rho x|^2}{2\sigma^2}\right),
 \qquad K=\sigma^{-d} e^{T^2/2}.
$$
For $|x|\le T$, $0\le k\le K$ by completing the square. For every $y$, $\int k(x,y)d\gamma(x)=1$. This last identity controls the total weight charged to any one sample.

There exist $M$ matrices $P_i:\mathbb R^D\to\mathbb R^d$ with $P_iP_i^t=I_d$ such that for every unit $z$, with $y_i=\sqrt D P_i z$ and $\langle\cdot\rangle$ denoting the average over $i$,
$$
 |\langle y_i\rangle|+\|\langle y_i y_i^t\rangle-I_d\|_{\rm op}\le L^{-12},
$$
and for every $|x|\le T$,
$$
 |\langle k(x,y_i)\rangle-1|+
 |\langle k(x,y_i)y_i\rangle-\rho x|\le L^{-12}.        \tag{3}
$$

To see this take independent Haar frames. The density of $y_i$ relative to $\gamma$, writing $u=|y|^2$, is
$$
 r_D(y)=\frac{\Gamma(D/2)}{\Gamma((D-d)/2)}
 (2/D)^{d/2} e^{u/2}(1-u/D)_+^{(D-d-2)/2}.
$$
By Stirling's formula and expansion of $\log(1-u/D)$ this is $1+O(L^2/D)$ on $|y|\le2\sqrt L$. It is bounded by $2$ everywhere since its maximum occurs at $u=d+2$. Multiplication by $k$ changes the Gaussian measure to $N(\rho x,\sigma^2I)$. The probability there of $|y|>2\sqrt L$ is exponentially small in $L$, by the Gaussian norm tail. Thus the population biases of the two weighted quantities are $O(L^2/D)$ and $O(L^{5/2}/D)$ respectively. The unweighted moments are exact.

Here are details on uniformity. $M/K\ge \frac12 \exp(99h)$ for large $L$. For $k$ and each $k y_j$ the range in absolute value is at most $2K\sqrt D$ and the second moment at most $2KD$ by $k^2\le Kk$. For the unweighted entries use bound $D$ and second moment at most $D^2$. Bernstein at coordinate tolerance $L^{-14}$ gives failure probability at most $2\exp(-L^{40})$ for each entry, for sufficiently large $L$. Nets of mesh $e^{-2L}$ in $z$ and $x$ have combined log size $O((D+d)L)$. All the functions have Lipschitz bound at most $K$ times a fixed polynomial in $L$ on the relevant balls, by differentiating the kernel, since $\sigma^{-2}\le L$ and $|y|\le\sqrt D$. Extending off the nets and summing coordinate errors gives (3) and the stated unweighted estimate. In particular the stacked frame matrix has full column rank.

### Robustness to errors in the rows

Suppose points $v_i=s(y_i+e_i)$ for some $s>0$ satisfy
$$
 \langle |e_i|^2\rangle\le L^{-30}/K.
$$
Write $\alpha=1/L$. For each $|x|\le T$ start with weights $w_i^0=(1-\alpha)k(x,y_i)+\alpha$. Add a correction
$$
 w_i=w_i^0+a+b^t y_i
$$
to ensure $\langle w_i\rangle=1$ and $\langle w_i(y_i+e_i)\rangle=(1-\alpha)\rho x$. The required correction to the averages is $O(L^{-12})$, since $\langle (w_i^0)^2\rangle\le 2K$ and the row errors are small in mean square. The coefficient matrix $\langle (1,y_i+e_i)^t (1,y_i)\rangle$ in row notation is within $o(1)$ in operator norm of the identity by (3), the unweighted moments and Cauchy–Schwarz. Thus $|a|+|b|=O(L^{-12})$ and the correction at each row is $O(L^{-4})$ because $|y_i|\le\sqrt D$. In particular $w_i\ge0$ and
$$
 (1-\alpha)\int_{|x|\le T} w_i(x)\,d\gamma(x)\le 1
$$
by the kernel integral. The linear solution is measurable. For every nonnegative convex $\varphi$, Jensen now gives
$$
 \langle\varphi(v_i)\rangle
 \ \ge\ (1-\alpha)\int_{|x|\le T}
 \varphi\big(s(1-\alpha)\rho x\big)\,d\gamma(x).          \tag{4}
$$
This step does not require the empirical points to have mean zero. The unused weight is essential for asymmetric laws.

## 4. Forcing the comparison from any attainable coupling

Repeat each frame $P_i$ exactly $m=\lfloor n/M\rfloor$ times. Use the block Gram matrix of this list and pad unused blocks independently. Suppose the shrunk matrix is attainable at $\lambda$ and let $V_i$ be the average of the $m$ output vectors corresponding to $P_i$. With $P$ the vertical stack of the original frames,
$$
 \operatorname{Cov} V=\lambda PP^t+(1-\lambda)I_{Md}/m .
$$
Regress in Euclidean space by $Z=(P^t P)^{-1}P^t V$ and put $U=V-PZ$, $s=|Z|/\sqrt D$. Then
$$
 E s^2=\lambda+\frac{1-\lambda}{mD}\operatorname{tr}(P^tP)^{-1}\ge\lambda,
 \qquad E\langle |U_i|^2\rangle\le d/m .
$$
Call an outcome good if $s>0$ and $\langle |U_i|^2\rangle\le s^2 L^{-30}/K$. By construction
$$
 E[s^2 1_{\rm bad}]\le L^{30} Kd/m \le L^{-12}.
$$
On good outcomes apply (4) with $z=Z/|Z|$ and $e_i=U_i/s$. For a convex test subtract its supporting affine function at zero, making it nonnegative with value zero there. Averaging the left side is bounded above by the expectation under $\mu$ by Jensen on each group of copies. On the right one obtains exactly the expectation for $S G_T$ with
$$
 S=J(1-\alpha)\rho\,s1_{\rm good},\qquad
 \Pr(J=1)=(1-\alpha)\gamma(\{|x|\le T\}),
$$
where $J$ is an independent Bernoulli and $G_T$ independent of everything else. Both the final variable and $\mu$ are centered, so the subtracted affine term cancels. It follows that
$$
 B_\mu(T)\ge (1-\alpha)^3\rho^2\gamma(\{|x|\le T\})(\lambda-L^{-12}).
$$
The ball has probability $1-\exp(-\Omega(L))$. Apply (2) to compare $T$ with $\sqrt L$. This proves (1).

The dimensions $D$ and the enormous thresholds in this existence proof are bookkeeping choices. Equation (1) is an asymptotic statement, not an estimate of practical accuracy for moderate $n$. See [examples and limits](consequences.md).
