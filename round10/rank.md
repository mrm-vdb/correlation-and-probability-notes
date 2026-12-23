# How many dimensions does quadratic optimization need?

21 December 2026 · Proof draft · No outside review or priority determination.

Let $F_s(A)$ maximize $\sum_{i,j=1}^n A_{ij}\langle x_i,x_j\rangle$ over unit vectors in $\mathbb R^s$, with $A$ real symmetric, nonzero, and of zero diagonal. The maximum is positive already for signs by averaging and orthogonality. Write
$$
 K_{s\to r}(n)=\sup_A F_s(A)/F_r(A),\qquad 1\le r<s\le\infty .
$$
Here infinity means unrestricted rank. There is no absolute value in the objective. This is the complete graph version of the rank-constrained Grothendieck problem of [Briët, de Oliveira Filho and Vallentin](https://doi.org/10.4086/toc.2014.v010a004). We build on the real complete graph argument of [Wu and Yang, §5](https://arxiv.org/pdf/2612.07169#page=11), who obtain finer second-order estimates for signs. The complex phase problem with complex weights is different.

## Proposed asymptotic

Let $L=\log n$, $p=rL$. Define for $1<t<s/r$
$$
 \Psi_{r,s}(t)=-r\log t-(s-r)\log\left(1-\frac{r(t-1)}{s-r}\right),
 \qquad
 \Psi_{r,\infty}(t)=r(t-1-\log t).
$$
Let $t_{r,s}$ be the unique root of $\Psi_{r,s}(t)=L$ in this interval. Both functions start at zero and are strictly increasing and convex to its right.

**Claim.** If $\log r=o(\log n)$, uniformly in $s>r$,
$$
 K_{s\to r}(n)-1=(t_{r,s}-1)\left(1+O\left(\frac{\log p}{L}\right)\right).   \tag{1}
$$
In particular, for unrestricted starting rank,

* $r=o(L)$ gives $K_{\infty\to r}\sim L/r$.
* $r/L\to c\in(0,\infty)$ gives the limit $t>1$ solving $t-1-\log t=1/c$.
* $L=o(r)$ with $\log r=o(L)$ gives $K_{\infty\to r}-1\sim\sqrt{2L/r}$.

Equivalently, for fixed $\varepsilon>0$, the least dimension guaranteeing the unrestricted optimum within a factor $1+\varepsilon$ for **every** cost is
$$
 (1+o(1))\frac{\log n}{\varepsilon-\log(1+\varepsilon)}.
$$
This follows by monotonicity and comparison at dimensions just above and below the stated value. For $\varepsilon\to0$ with $\log(1/\varepsilon)=o(L)$ the dimension is asymptotic to $2L/\varepsilon^2$. The results concern worst cases. Typical instances may require much smaller ranks.

## 1. Projection tails

If $u$ is uniform on the sphere in $\mathbb R^s$ and $P$ projects onto an $r$-plane, set $Y=(s/r)|Pu|^2$. For infinite $s$ use $Y=\chi_r^2/r$. Then
$$
 \Pr(Y\ge t)\le e^{-\Psi_{r,s}(t)/2},\qquad
 E[Y1_{Y\ge t}]\le (t+2/\Psi_{r,s}'(t))\,e^{-\Psi_{r,s}(t)/2}. \tag{2}
$$
Indeed $Y$ has the law of $(s/r)U/(U+V)$ for independent chi-squares with $r,s-r$ degrees of freedom. Apply the exponential Markov inequality to $(1-rt/s)U-(rt/s)V$ at parameter $(t-1)/(2t(1-rt/s))$. The limit case is the ordinary chi-square bound. Integrate the tangent exponential majorant to obtain the second inequality.

For finite $s$ the matching estimate we need is
$$
 \Pr(Y\ge t)\ge c s^{-2} e^{-\Psi_{r,s}(t)/2}.               \tag{3}
$$
Set $a=r/s$ and $v=at$. The beta density with parameters $r/2,(s-r)/2$ at $v$ times $v(1-v)$ is at least $c e^{-\Psi_{r,s}(t)/2}$ by the two-sided Stirling bounds (the prefactor is comparable to $\sqrt{r(s-r)/s}$). On $[v,v+(1-v)/(2s)]$ this product decreases by at most a fixed factor. Integrating gives even a factor $c/s$ in (3).

## 2. Upper estimate, including a starting rank constraint

Normalize $F_s(A)=1$ and let $x_i$ be maximizing. The stationarity equations give
$$
 \sum_j A_{ij}x_j=b_i x_i,\qquad b_i\ge0,\qquad \sum b_i=1.
$$
The signs of $b_i$ follow by varying just $x_i$. Put $B=\operatorname{diag}(b)-A$. If $s\ge3$, then $|B_{ij}|\le\sqrt{b_i b_j}$. Indeed vary $x_i,x_j$ along a unit tangent common to both, taking independent speeds. The second derivative condition gives the positive semidefinite two-by-two principal submatrix. For infinite $s$ we may embed in dimension at least $\max(n,3)$. This proof never needs $B$ positive semidefinite on the full space in the rank-constrained case.

For finite $s$, take $W_i=\sqrt{s/r}\,P x_i$ in random orthonormal coordinates in a Haar $r$-plane. For infinite $s$ project by an $r$-row matrix of independent $N(0,1/r)$ entries. Thus $BW=0$ and $|W_i|^2$ has the law in (2). Take $t$ given by $\Psi(t)=L+200\log p$. Independently assign each index a uniform label among $k=\lceil\sqrt n\rceil$ labels. Discard a label if any of its vectors has squared norm above $t$. Write $V_i=W_i$ on surviving labels and zero elsewhere.

Here are the details that allow the [bucket estimate](correlations.md) to work without a positive semidefinite slack. Write $J$ for overshooting indices, $j=|J|$ and $q$ for the fraction of labels not hit by $J$. Given $W$ and labels of $J$, the surviving indicators off $J$ are independent with probability $q$. Thus
$$
 E[\operatorname{tr}(V^tBV)\mid W,\text{ labels of }J]
 =q^2\operatorname{tr}(W_J^t B_{JJ} W_J)
  +q(1-q)\sum_{i\notin J}b_i |W_i|^2.
$$
Indeed $BW=0$ identifies the quadratic contributions of $J$ and its complement. The first trace is at most $j\sum_{i\in J}b_i|W_i|^2$ by the entry bound. Use $E[q^2\mid W]\le e^{-j/k}$, $1-q\le j/k$, and $E[|W_i|^2 1_{\ell\in J}]\le\tau=E[Y1_{Y>t}]$ by upper-tail rearrangement. The trace expectation is at most $(k/e+n/k)\tau$. The lost diagonal contribution is at most $(1+n/k)\tau$. Hence
$$
 E\operatorname{tr}(V^t A V)\ge 1-(1+2n/k+k/e)\tau\ge1-p^{-90}.
$$
For the last inequality, $\Psi_{r,s}\ge\Psi_{r,\infty}$ implies $t\le O(L+1)$, while convexity gives $1/\Psi'(t)\le(t-1)/\Psi(t)$. Replace $V_i/\sqrt t$ independently by unit vectors of those conditional means. Zero diagonal preserves the expected objective. Therefore $K_{s\to r}\le t/(1-p^{-90})$.

The exception $s=2,r=1$ has upper bound $2$ by using one random coordinate with independent conditional rounding. The root is $1+\sqrt{1-1/n}$, which suffices. For all ranks $t_{r,s}-1\ge 1/(2r)$ when $L$ is large, by evaluation at $1+1/(2r)$. Convexity compares the roots at $L+200\log p$ and $L$ with relative error at most $200\log p/L$ in their excess over one. This proves the upper part of (1).

## 3. Lower estimate for $s\le p^6$

Take $\Psi_{r,s}(t)=L-200\log p$, $\delta=p^{-6}$ and $M=\lfloor\sqrt n\rfloor$. We claim there are $M$ unit vectors $u_i\in\mathbb R^s$, spanning that space, such that **for every** linear $Z:\mathbb R^s\to\mathbb R^r$ at least a fraction
$$
 q=p^{60}/\sqrt n
$$
of rows satisfy
$$
 |Zu_i|^2\ge(1-3\delta)t\|Z\|_F^2/s .                    \tag{4}
$$
Here $\|\cdot\|_F$ is the Frobenius norm. This is a covering simultaneously for all possible shapes of the linear image.

Take independent uniform rows. For fixed $Z$ of Frobenius norm one, extend the row space to an $r$-plane. The normalized direction $\theta$ of the projection of $u$ is uniform in that plane independently of its length. The variable $r|Z\theta|^2$ has mean one and is at most $r$. It exceeds or equals $1-\delta$ with probability at least $\delta/r$. Combining with (3), a row meets the stronger threshold $(1-\delta)t/s$ with probability at least $c p^{81}/\sqrt n$ for large $n$. Indeed the factors besides $p^{100}/\sqrt n$ cost at most $p^{12}$ and $p^7$. A Frobenius net of mesh $\delta/(10s)$ has log cardinality $O(rs\log(s/\delta))$. Chernoff and a union bound give the desired fraction on the net, and changing $Z$ by the mesh changes $|Zu|^2$ by at most twice the mesh. The rows span almost surely. This proves (4).

Take $m=\lfloor n/M\rfloor$ copies of every row. Denote the matrix of the original rows by $U$. To see why this obstructs rank $r$, let $\lambda=1/K_{s\to r}$. By separation the rank-$s$ Gram matrix of this repeated list, mixed with weight $1-\lambda$ of the identity, is the expectation of rank-at-most-$r$ Gram matrices of unit vectors. Indeed the support inequality is exactly $\lambda F_s(A)\le F_r(A)$ on the off-diagonal coordinates. Pad the list by repeating any row to reach $n$ and restrict back. Choose a finite mixture and let $V$ be the $M\times r$ matrix of within-group averages of those unit vectors. Then
$$
 |V_i|\le1,\qquad E VV^t=\lambda UU^t+(1-\lambda)I_M/m .
$$
Write $V=UZ^t+E_0$ by least squares. Since $U$ has full column rank,
$$
 E\|Z\|_F^2\ge\lambda s,\qquad
 E\|E_0\|_F^2\le M/m .
$$
On every outcome (4) gives
$$
 \sqrt{(1-3\delta)t/s}\,\|Z\|_F\le 1+\|E_0\|_F/\sqrt{q M}.
$$
Take $L^2$ norms to obtain
$$
 K_{s\to r}\ge(1-3\delta)t/(1+1/\sqrt{qm})^2.
$$
Here $qm\gtrsim p^{60}$. Compare roots by convexity as above, and use $t_{r,s}-1\ge 1/(2r)$ to absorb the small multiplicative losses. This gives (1) in the stated range.

## 4. Larger starting ranks

For $s>p^6$, sandwich the optimum between those for $s_0=\lfloor p^6\rfloor$ and infinity. Uniformly for $1\le t\le t_{r,\infty}$ one has $r(t-1)=O(rL)=O(p)$ and
$$
 0\le\Psi_{r,s_0}(t)-\Psi_{r,\infty}(t)
 \le C r^2(t-1)^2/s_0=O(p^{-4}).
$$
Comparison of the inverse functions by convexity finishes (1). All estimates here concern asymptotic sequences. The freedom to use $200\log p$ of slack is why the proof only covers $\log r=o(\log n)$.
