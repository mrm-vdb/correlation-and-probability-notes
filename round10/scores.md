# Which matrices are possible for Gini’s gamma?

Proof draft. The finite characterization below uses the correlation mixture of [Koike and Hofert, Theorem 3 and Example 4](https://arxiv.org/pdf/2011.09053#page=12). Their Proposition 5 places the compatible set between the cut polytope and the elliptope, and their conclusion leaves its complete characterization open. A targeted search did not identify a later solution. No independent review or priority determination.

The finite test in §§1–3 does not use the [asymptotic correlation argument](correlations.md). Its number of variables is very large. Sections 4–5 give short consequences and a sharp asymptotic using that argument, related to [the single-law examples](consequences.md).

## 1. The representation and the claims

The elliptope $\mathcal E_n$ consists of real positive semidefinite matrices with diagonal one. For an $n$-tuple of uniform random variables $U_i$ on $[0,1]$ with arbitrary dependence, set
$$
 V_i(t)=1_{\{U_i>1-t/2\}}-1_{\{U_i<t/2\}},\qquad 0<t\le1 .
$$
Boundary conventions do not affect any fixed-time law. For a probability $\eta$ on $(0,1]$, consider all matrices
$$
 A=\int_{(0,1]}\frac{\mathbb E[V(t)V(t)^{\mathsf T}]}{t}\,d\eta(t). \tag{1}
$$
Each is in $\mathcal E_n$ because $\mathbb E V_i(t)^2=t$. This is precisely generalized Gini’s gamma after the change $t=2p$ in the cited theorem, with $\eta$ the image of its mixing measure $\nu$. For **ordinary Gini’s gamma**, $\nu(dp)=8p\,dp$, so $\eta(dt)=2t\,dt$.

We prove the following results.

* **A finite necessary and sufficient test.** Every matrix in (1) can be realized by a path of probabilities on $\{-1,0,1\}^n$ that is piecewise affine with a number of intervals bounded in terms of $n$ alone. The bound is specified below. For ordinary Gini’s gamma the test uses only linear constraints and quadratic equations. In particular its compatible set is semialgebraic.
* **Dimension and null spaces.** Every generalized Gini’s gamma fills the elliptope exactly in dimensions one and two. For ordinary gamma, the possible ranges are precisely the nonzero subspaces spanned by sign vectors.
* **The largest guaranteed fraction.** If $\lambda_n$ is the largest fraction of every off-diagonal correlation that can be retained simultaneously, then $\lambda_n\log n\to\int t^{-1}\,d\eta(t)$, allowing infinity. Thus the leading constant is $2$ for ordinary gamma. The proof covers other mixtures as well.

## 2. A finite test

Put $\mathcal S=\{-1,0,1\}^n$ with the product partial order in which $0$ lies below both signs and the two signs are incomparable. Write $q(B)=\sum_{x\in B}q_x$ for a vector indexed by $\mathcal S$. A set $B$ is upper if $x\in B$ and $y\ge x$ imply $y\in B$. Let $B_i=\{x:x_i\ne0\}$, and define the polytope
$$
 \mathcal V=\{v:\ v(\mathcal S)=0,\ v(B_i)=1\ (1\le i\le n),\
               v(B)\ge0\ \text{for every upper set }B\}.
$$
It is bounded. Indeed $v$ pairs nonnegatively with every increasing function by decomposition into upper level sets and a constant. For an upper set $B$, the function $x\mapsto\sum_i1_{B_i}(x)-1_B(x)$ is increasing since every strict move adds at least one active coordinate. Thus $0\le v(B)\le n$. Every singleton is a difference of two upper sets, so $|v_x|\le n$.

For $I\subseteq\mathcal S$ put $\mathcal V_I=\mathcal V\cap\{v_x=0:x\in I\}$. Define
$$
 N=\binom{5^n-3^n}{n},\qquad
 J=(1+n(n-1)/2)N .
$$

This $N$ bounds the number of **distinct** vertices across all $\mathcal V_I$. To see this, take the negative and positive parts of $v\in\mathcal V_I$. They have equal mass, and the upper-set inequalities allow a coupling moving mass only upwards, by the flow argument below. Since their supports are disjoint, this uses strict pairs $x<y$ with both endpoints outside $I$. Each move activates at least one coordinate. The polytope of nonnegative flows on all strict pairs with unit activation flow for each coordinate has $5^n-3^n$ variables and $n$ independent equations, using singleton activations to see independence. It is bounded by the activation constraints. Forbidding endpoints in $I$ defines a face. Its image under incoming minus outgoing flow is exactly $\mathcal V_I$. Every vertex of the image lifts to some vertex of that face, hence to a vertex of the same original flow polytope. The support columns of a vertex must be linearly independent since any dependence permits a small perturbation in both directions. Extend them to a basis of $n$ columns. Each basis gives at most one solution supported on it, proving the bound.

**Test.** Choose times $0=t_0\le\cdots\le t_J=1$ and probability vectors $q^0,\ldots,q^J$ on $\mathcal S$. Impose
$$
 q^j(B_i)=t_j,\qquad
 q^{j+1}(B)\ge q^j(B)\quad\text{for all upper sets }B .
$$
Here the first condition holds at every knot and the second on every successive pair. Equal times force identical probability vectors by the boundedness argument above with time difference zero. Interpolate linearly to obtain $q(t)$. The final condition is
$$
 A=\int_{(0,1]}\sum_{x\in\mathcal S} q_x(t) xx^{\mathsf T}\,\frac{d\eta(t)}{t} . \tag{2}
$$
This is finite-dimensional. For an arbitrary known mixing law it needs its mass and truncated inverse first moment on the intervals between knots. The zero endpoint causes no divergence since $q^0$ is concentrated at the zero vector. For ordinary gamma the condition reduces to the quadratic equations
$$
 \boxed{A=\sum_{j=0}^{J-1}(t_{j+1}-t_j)
       \sum_{x\in\mathcal S}(q^j_x+q^{j+1}_x)xx^{\mathsf T}.} \tag{3}
$$
Projection of this finite system gives a semialgebraic set by real quantifier elimination. The bound $J$ is intended as an existence certificate, without claims of computational efficiency. For finite atomic $\eta$, only the atoms and endpoints are needed, at fixed times, giving a linear program directly.

### Why every path in the test gives genuine uniforms

At consecutive knots the upper-set inequalities are precisely stochastic order on a finite poset. Couple the states so that the later state dominates the earlier one. For example, use a bipartite flow from the earlier distribution to the later distribution on allowed pairs $x\le y$. The cut inequalities hold because for every subset $C$ the mass sent from $C$ is at most the earlier mass of its upward closure, bounded by the later mass there. Chain the couplings by conditional sampling.

In each positive-length interval switch from its initial state to its final state at **one common uniform time** independent of the states. At intermediate times the state has exactly the interpolated law. Every coordinate starts at zero and eventually takes a fixed nonzero sign. Write $T_i$ for its activation time and $\sigma_i$ for its final sign. Since $q(t)(B_i)=t$, each $T_i$ is uniform on $[0,1]$. Multiply all signs by one independent fair sign $\varepsilon$. This keeps all pair products unchanged and makes each $\varepsilon\sigma_i$ fair independently of its own activation time. Set
$$
 U_i=\frac{1+\varepsilon\sigma_i(1-T_i)}2 .
$$
Each $U_i$ is uniform and recovers the signed state, up to the common sign, at every fixed time almost surely. Hence (2) gives (1). For a finite list of atoms this also proves the stated simpler test.

## 3. Why finitely many times suffice

Consider the relaxed set of all continuous probability paths $q:[0,1]\to\mathbb R^{\mathcal S}$ satisfying $q(t)(B_i)=t$ and $q(t)(B)$ nondecreasing for every upper set. Each law in (1) supplies such a path. Indeed the probability of any change between times $s<t$ is at most $n(t-s)$ by the union bound. Conversely the relaxed paths have every positive-time difference quotient in $\mathcal V$. They are uniformly Lipschitz and form a compact convex set in the uniform topology. Equivalently, a feasible initial state and a path remaining in the probability simplex with derivative in $\mathcal V$ almost everywhere suffice for an absolutely continuous path.

The matrix map (2) is linear and continuous on this set. For the latter, each entry before division by $t$ is at most $t$ in absolute value, so dominated convergence works even when $\int t^{-1}d\eta=\infty$.

Take any symmetric matrix $Q$. Let $c_x=x^{\mathsf T}Qx$ and $f(t)=c\cdot q(t)$. Maximize the scalar objective
$$
 \int_{(0,1]} f(t)\,d\eta(t)/t
$$
over the relaxed paths. An optimum exists. Assume first that $\eta$ gives positive mass to every open interval in $(0,1)$.

**Concavity.** At an optimum $f$ is concave. If it lies strictly below a chord at any time, take a connected component of the open set where it is below this chord, inside the chord interval. Replace $q$ by the affine interpolation of its values at the component endpoints. This is feasible because the endpoints are stochastically ordered with the correct activation probabilities. The chord agrees with $f$ at both endpoints. The objective strictly increases, a contradiction.

**Finitely many possible slopes.** We claim that $f'(t)$ almost everywhere belongs to
$$
 \{c\cdot v : v\in\operatorname{vert}(\mathcal V_I),\ I\subseteq\mathcal S\}. \tag{4}
$$
At an interior differentiability time of $q$, let $I=\{x:q_x(t)=0\}$. By nonnegativity these coordinates have zero derivative, so $q'(t)\in\mathcal V_I$. Consider the unique face $F$ of $\mathcal V_I$ whose relative interior contains $q'(t)$. If $c$ is constant on $F$, the claim follows there.

Otherwise choose a vector $w$ parallel to $F$ with $c\cdot w>0$. Suppose this exception holds on a set of positive Lebesgue measure. There are finitely many $I,F$, so we can fix them on a set of positive measure and use a single $w$. By taking a countable union over positive step sizes decreasing to zero, restrict further to a positive-measure set on which both $q'(t)+\delta w$ and $q'(t)-\delta w$ belong to $F$ for the same $\delta>0$. The coordinates outside $I$ are strictly positive at these times. By continuity and a countable cover, some closed interior time interval contains a positive-measure portion of this set and all coordinates outside $I$ are uniformly positive throughout that interval.

Choose two subsets $E_1,E_2$ of that portion of equal positive Lebesgue measure, with all times in $E_1$ strictly earlier than those in $E_2$ and a positive gap between them. This is possible by nonatomicity. Modify the derivative by
$$
 \delta w(1_{E_1}-1_{E_2})
$$
and integrate from the same initial conditions. Decrease $\delta$ if necessary. The derivative remains in $\mathcal V$, the path is unchanged outside the interval, and it remains nonnegative inside. Indeed $w_x=0$ on $I$, and the other coordinates have uniform slack. The scalar function $f$ weakly increases everywhere and strictly increases on the gap. This contradicts optimality. Thus (4) holds.

The derivative of the concave Lipschitz function $f$ is nonincreasing wherever defined. With at most $N$ possible almost-everywhere slopes, it follows that $f$ is piecewise affine on at most $N$ intervals. Interpolate **the full path** $q$ at these breakpoints. This preserves $f$ exactly and gives a feasible maximizing path with at most $N$ intervals.

**Arbitrary mixing laws.** Replace $\eta$ by $(1-\epsilon)\eta+\epsilon\,dt$ and let $\epsilon$ decrease to zero. The change in objective is uniform over all paths since $|f(t)|\le C_Q t$. Paths with at most $N$ intervals form a compact set. Take convergent subsequences of the knots and their values, and use the uniform Lipschitz bound when knots merge. A limiting path of this form maximizes for the original $\eta$.

**From maximizers to every matrix.** The compact convex image of the relaxed paths under (2) and the convex hull of the image of paths with at most $N$ intervals have identical support functions by the preceding argument. Thus they coincide. All matrices have diagonal one, so Carathéodory gives a mixture of at most $1+n(n-1)/2$ such paths for any image matrix. Average the paths and use their combined breakpoints. This gives at most $J$ intervals. The sampling construction in Section 2 proves sufficiency, completing the characterization.

The slope argument uses ideas related to continuous linear programming, where piecewise linear optimal solutions are known in settings with linear costs and constant constraint matrices. See [Shindin and Weiss](https://arxiv.org/abs/1403.0112). Here we have given the elementary argument including the bound uniform in $Q$ and the extension to general mixing measures.

## 4. Threshold and possible null spaces

For every generalized Gini law (1), every compatible matrix satisfies
$$
 c^{\mathsf T}A c\ge1/4,\qquad c=(1,1,1/2,0,\ldots,0)^{\mathsf T}.
$$
Indeed $(x_1+x_2+x_3/2)^2\ge x_3^2/4$ for all ternary states $x$. Yet the elliptope contains a matrix $\Gamma$ with $\Gamma c=0$. Take the Gram matrix of
$$
 (-1/4,\sqrt{15}/4),\quad(-1/4,-\sqrt{15}/4),\quad(1,0)
$$
and pad by independent coordinates. Thus even $(1-\lambda)I+\lambda\Gamma$ requires $\lambda\le8/9$. This proves strict containment in all dimensions $n\ge3$. In dimension two every value of the off-diagonal entry is attained by mixing identical and reflected uniforms. Dimension one is immediate.

Suppose now $1\in\operatorname{supp}\eta$, as for ordinary gamma. Then the possible ranges of compatible matrices are **exactly the nonzero subspaces spanned by full sign vectors**. Equivalently their possible null spaces are the orthogonal complements of these subspaces.

To prove necessity let $W=\operatorname{range}A$. The nonnegative integrand in (1) applied to a basis of $W^\perp$ shows that $V(t)\in W$ almost surely for $\eta$-almost every $t$. Taking times tending to one (or the atom at one) gives $\sigma=V(1)\in W$ almost surely. Both $\sigma$ and $\sigma-2V(t)$ are full sign vectors in $W$. Therefore $V(t)$ belongs to the span of full sign vectors there. By (1) these vectors span $W$. Conversely mix a finite spanning family of sign vectors $s$ with strictly positive probabilities. Conditional on $s$, use a single uniform variable in the positive coordinates and its reflection in the negative ones. The resulting matrices $ss^{\mathsf T}$ average to a matrix of the required range. This direction works for every $\eta$.

For instance no extreme point of $\mathcal E_n$ of rank greater than one can be compatible under this support assumption. Given a sign vector $s\in W$ one can subtract a small positive multiple of $ss^{\mathsf T}$ and retain positive semidefiniteness, then renormalize the diagonal. This expresses a higher-rank $A$ as a nontrivial convex combination.

## 5. The sharp fraction for mixtures of monotone scores

Let $\pi$ be any probability on a parameter space and $f_a(u)$ a jointly measurable family of nondecreasing functions on $(0,1)$ with
$f_a(1-u)=-f_a(u)$ almost everywhere and $\int_0^1 f_a(u)^2du=1$. Consider matrices
$$
 A_{ij}=\int\mathbb E[f_a(U_i)f_a(U_j)]\,d\pi(a).
$$
The same uniform variables are used for all parameters. Set
$$
 R^2=\int\|f_a\|_\infty^2\,d\pi(a).
$$
The norm is the essential supremum in $u$. Let $\lambda_n$ denote the supremum of $\lambda\in[0,1]$ such that $(1-\lambda)I+\lambda\Gamma$ is attainable for every $\Gamma\in\mathcal E_n$. Then, with natural logs,
$$
 \boxed{\lim_{n\to\infty}\lambda_n\log n=R^2,} \tag{5}
$$
allowing $+\infty$ on both sides.

**Upper bound.** Take any real symmetric zero-diagonal matrix $Q$. By linearity in each coordinate separately, the maximum of $x^{\mathsf T}Qx$ on $[-1,1]^n$ is attained at a sign vector. Thus if $R^2<\infty$,
$$
 \lambda_n\max_{\Gamma\in\mathcal E_n}\operatorname{tr}(Q\Gamma)
 \le R^2\max_{s\in\{-1,1\}^n}s^{\mathsf T}Qs.
$$
Take the worst such $Q$. The ratio of the two maxima, with the elliptope maximum on top, has supremum $(1+o(1))\log n$ by [Wu and Yang, Theorem 5.1](https://arxiv.org/pdf/2612.07169#page=11). Equivalently one can use the symmetric sign case of [the correlation comparison](correlations.md) by separation. This proves the upper bound.

**Lower bound.** Fix $0<\delta<1/2$. Let $T$ be a ternary label with probabilities $\delta,1-2\delta,\delta$ at $-1,0,1$. Under the standardized law $T/\sqrt{2\delta}$, [the correlation comparison](correlations.md) gives
$$
 \lambda_n(T/\sqrt{2\delta})\sim\frac1{2\delta\log n}.
$$
Here is a direct check of the quantity appearing there. For $G_R$ the scalar normal truncated at radius $R$, the support bound on $S G_R$ forces $S\le1/(R\sqrt{2\delta})$. This constant choice works for large $R$ since $|G_R|/R\le1$ and $\mathbb E|G_R|/R\le2\delta$. Indeed an even convex test on $[-1,1]$ lies below its chord from zero to one on the positive half. Symmetry allows replacing a test by its even part.

Couple the standardized labels to achieve any specified shrunk $\Gamma$. Given all labels draw $U_i$ independently, uniformly on the left interval $(0,\delta)$ for label $-1$, on the middle interval $(\delta,1-\delta)$ for zero, and on the right interval $(1-\delta,1)$ for $1$. These are marginally uniform. Put
$$
 m_a(\delta)=\delta^{-1}\int_{1-\delta}^1 f_a(u)\,du.
$$
The conditional mean score is $T_i m_a(\delta)$. Hence the off-diagonal entries are exactly those of the label correlation matrix multiplied by
$2\delta\int m_a(\delta)^2\,d\pi(a)$. This multiplier is at most one by conditional Jensen. The same copula works for the entire mixture. It follows that
$$
 \liminf_{n\to\infty}\lambda_n\log n\ge\int m_a(\delta)^2\,d\pi(a).
$$
Let $\delta\downarrow0$. Monotonicity and symmetry give $m_a(\delta)\uparrow\|f_a\|_\infty$, proving (5).

**Examples.** For (1), the standardized score is $V_i(t)/\sqrt t$ and $R^2=\int t^{-1}d\eta(t)$. Ordinary Gini’s gamma has $R^2=2$. In this case the fixed-$\delta$ lower constant is $2-8\delta/3$ by direct integration. For Spearman’s rho the single score is $\sqrt{12}(u-1/2)$ and $R^2=3$. The [threshold theorem of Wang and Zhang](https://arxiv.org/pdf/2609.16278#page=2) concerns exact equality with the elliptope through dimension nine. Formula (5) measures the retained fraction in large dimensions. For a family with infinite $R^2$, (5) only states divergence after multiplication by $\log n$.
