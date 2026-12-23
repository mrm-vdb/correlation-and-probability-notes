# Exact compatibility in three variables for Gini’s gamma

Proof draft. See [the general test](scores.md) for definitions, prior work and arbitrary dimension. This gives a much smaller complete test in dimension three. The definition and the comparison with the cut polytope are from [Koike and Hofert](https://arxiv.org/pdf/2011.09053#page=14). The formula concerns three pairwise values of the same coefficient.

## Answer

For ordinary Gini's gamma the attainable triples $(A_{12},A_{13},A_{23})$ form the convex hull of all permutations and coordinate sign switches of the curve
$$
 (-1+I,\ -1+I+2J,\ 1-3I-2J),\qquad
 I=2p-3p^2,\quad J=p^2,\quad 0\le p\le1/3.                 \tag{1}
$$
A sign switch multiplies entries $ij$ by $\sigma_i\sigma_j$, $\sigma_i\in\{\pm1\}$. In particular the off-diagonal entries of **every** $3\times3$ correlation matrix become attainable when multiplied by $8/9$. This fraction is best possible. The minimum common entry in an equicorrelated matrix is $-4/9$.

There is a convex feasibility test using only 24 copies of a three-dimensional cone. For each of the six permutations and four sign patterns take numbers $m_0,m_1,m_2$ with
$$
 0\le m_1\le m_0/3,\quad m_1^2\le m_0m_2,\quad 0\le m_2\le m_1/3 .
$$
Sum $m_0$ across copies to one. In each transformed triple replace $1,p,p^2$ by $m_0,m_1,m_2$ and require their sum across copies to be the requested triple. These constraints characterize mixtures on $[0,1/3]$ with the given first two moments. For positive mass, normalize by $m_0$. At fixed mean the minimum second moment comes from a point mass and the maximum from a distribution on the two endpoints. Interpolate between them. Zero mass forces all three numbers to vanish.

For generalized Gini with mixing probability $\eta$ as in [equation (1) of the main note](scores.md), the same convex hull works with
$$
 I(p)=\int\min(p,1-t,t/2)\,d\eta(t)/t,\qquad
 J(p)=\int(p+t-1)_+\,d\eta(t)/t.                            \tag{2}
$$
The polynomial expressions in (1) follow by integrating against $2\,dt$ in the ordinary case.

## Attainment

Use uniform activation times $T_i$ with signs $\sigma_i$ so that $V_i(t)=\sigma_i1_{\{T_i\le t\}}$. The independent common fair flip in the main note always restores uniform marginals. With probability $p$ for each of three disjoint cases, designate one coordinate as last. The other two activate together uniformly on $[0,2p]$. The designated last one activates uniformly on $[1-p,1]$. On the remaining probability $1-3p$ all three activate together uniformly on $[2p,1-p]$. Ignore empty cases. Each coordinate has a uniform time by construction.

Use signs with pair products $(-1,-1,1)$, except when coordinate 1 is designated last, when we use $(-1,1,-1)$. For any pair the probability that the first is active and the second inactive is $x(t)=\min(p,1-t,t/2)$. In the exceptional case the probability mass of all three being active is $j(t)=(p+t-1)_+$, and of only 2 and 3 being active is $x(t)$. Thus the three pair-product expectations are
$$
 -t+x,\qquad -t+x+2j,\qquad t-3x-2j.
$$
This gives (1)–(2).

## Optimality

For a linear objective whose preferred signs can hold simultaneously, all those signs can be attained by taking one common activation time. This is $p=0$ up to sign switches. Otherwise permuting and switching reduces the objective to
$$
 -a A_{12}-b A_{13}-c A_{23},\qquad a\ge b\ge c>0 .
$$
Given all the activation times, choose signs optimally for the integrated objective. In the baseline pattern $(-1,-1,1)$, edge 23 is unsatisfied. The only possible strict improvement is to leave edge 13 unsatisfied when coordinate 1 is last. Indeed each edge penalty is its weight times the integral of $1/t$ from its later activation onwards against $\eta$. Unless 1 is last, edge 23 has both the smallest weight and a latest activation. When 1 is last, edges 12 and 13 activate together. A common fair flip permits this choice without changing the marginals.

Write $G$ for the event of this change, $p=\Pr(G)$ and $x=\Pr(G,T_2,T_3\le t<T_1)$. Write $d_{ij}=\Pr(T_i\le t<T_j)$, symmetric since the activation marginals coincide. Relative to the all-simultaneous baseline, mismatches cost
$$
 D=a d_{12}+b d_{13}-c d_{23}.
$$
We have $d_{12},d_{13}\ge x$ and
$$
 d_{23}\le d_{12}+d_{13}-x-(d_{12}+d_{13}-t)_+ .
$$
Indeed $d_{12}+d_{13}-d_{23}$ equals the probability of just coordinate 1 active plus that of just 2 and 3 active. These are at least $(d_{12}+d_{13}-t)_+$ and $x$. Consequently $D\ge(a+b-c)x+c(2x-t)_+$. The change of sign pattern on $G$ adds $2cx$ while just 2 and 3 are active, then loses $2(b-c)$ per unit of mass on $G$ after all three activate. That mass is at least $(p+t-1)_+$. Thus the gain at time $t$ before division by $t$ is at most
$$
 Kx-c(2x-t)_+-2(b-c)(p+t-1)_+,\qquad K=3c-a-b .
$$

If $K\le0$, the baseline achieves the maximum. Otherwise $0<K\le c$ and $0\le x\le\min(p,1-t)$. The upper bound is maximized in $x$ at $\min(p,1-t,t/2)$. This minimum is always at most $1/3$, so restricting $p$ to $[0,1/3]$ cannot decrease the resulting upper bound. The construction above achieves the bound. Equality of support functions proves the convex hull description, since the curve and its convex hull are compact. For ordinary gamma the support is
$$
 a+b-c+\max_{0\le p\le1/3}\{K(2p-3p^2)-2(b-c)p^2\}
 =a+b-c+\begin{cases}
 K^2/(3K+2(b-c))&K>0,\\
 0&K\le0 .
 \end{cases}
$$

## Why the exact retained fraction is $8/9$

Let $h(a,b,c)$ be the maximum of the same frustrated objective over all unit-vector Gram matrices. It is convex and positively homogeneous. Normalize $c=1$. At $(a,b)=(1,1),(2,1),(3/2,3/2)$ respectively it equals
$$
 3/2,\qquad 9/4,\qquad 17/8 .
$$
In each case write $(a,b,c)=(uv,uw,vw)$ with $u,v,w>0$. Completing the square gives an upper bound $(u^2+v^2+w^2)/2$, attained because these lengths form a triangle. At $p=1/3$ the single attainable triple $(-2/3,-4/9,-2/9)$ gives **exactly $8/9$** of these three values. By convexity it gives at least that fraction on the whole triangle $a\ge b\ge1,\ a+b\le3$.

On $a+b\ge3$, the baseline $a+b-1$ already suffices. It does so on the segment from $(2,1)$ to $(3/2,3/2)$ by the preceding argument, since the baseline is optimal there. Every point of the remaining region is a point of that segment plus a nonnegative linear combination of $(1,0)$ and $(1,1)$. Along these rays $h$ can increase by at most the sum of the increments, which is exactly the increase of the baseline. This proves containment by separation. The all-equal frustrated objective yields at most $4/3$ from (1), whereas $h(1,1,1)=3/2$ by the equilateral triangle. Symmetrizing the optimizing triple gives common entry $-4/9$ and proves sharpness.

## All equal entries in any dimension

For $n\ge2$ and ordinary gamma the smallest possible common off-diagonal entry is
$$
 -1/(n-1)\quad(n\text{ even}),\qquad -(n+1)/n^2\quad(n\text{ odd}).
$$
For even $n$ take one common activation time and equally many signs of each type, then symmetrize. This attains the positive semidefinite bound. For odd $n$ the squared sum of the signed activations is at least one whenever all $n$ are active. By the union bound their joint activation probability is at least $(nt-(n-1))_+$. Equality in the bound on the expected square holds at every time if one uniformly chosen coordinate activates uniformly in $[1-1/n,1]$ and the remaining $n-1$ activate together uniformly in $[0,1-1/n]$ with balanced signs. Symmetrize. Thus for arbitrary mixing $\eta$ the minimum common entry in odd dimensions is
$$
 \frac{\int (nt-(n-1))_+\,d\eta(t)/t-n}{n(n-1)} .
$$
For ordinary gamma the integral is $1/n$. Every value up to one follows by mixing with identical uniforms.
