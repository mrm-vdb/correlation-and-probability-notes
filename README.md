# Which correlations can occur?

Three reported values of Gini's gamma need not be compatible with one joint distribution. The [three-variable note](round10/gini-three.md) proposes an exact test: the triple must lie in the convex hull of a one-parameter curve and its symmetries. It gives a minimum common value of -4/9, compared with -1/2 for ordinary correlation matrices. It also proposes 8/9 as the largest uniform factor that makes every three-variable correlation matrix compatible after scaling its off-diagonal entries.

These are proof drafts, not externally reviewed results. No priority claim is made. The numerical checks below concern finite instances of the Gini formula, not all the statements here.

## Other notes

* [Gini compatibility in arbitrary dimension](round10/scores.md). The proposed criterion is finite, not necessarily practical. For a general mixing measure its interval integrals are inputs. It uses the score representation of Koike and Hofert.
* [Universal correlation shrinkage](round10/correlations.md) and [consequences for bounded scores](round10/consequences.md). These ask how far one must move a correlation matrix towards independence when the one-variable distributions are fixed. The Spearman and Gini estimates here are large-size asymptotics.
* [Rank-constrained quadratic optimization](round10/rank.md). How large must the vector dimension be to approximate the unrestricted maximum of a signed quadratic objective? This is a question about matrix rank, distinct from Spearman rank correlation.
* [A common signal for log-concave marginals](round09/simultaneous.md). The proposed variance scale depends logarithmically on the number of marginals and not on their dimensions. The argument uses the third-moment estimate of Bizeul, Klartag and Lehec as a stated external input; the source theorem is not re-proved here. [Paired evolutions](round09/structure/paired.md) and [covariance normalization](round09/small/covariance.md) give the supporting arguments.

## Reproduce the finite check

With Python 3 and OR-Tools installed (tested with 10.0.0), run:

    python round10/check_gini.py

The [test](round10/check_gini.py) constructs its data from a fixed seed, solves both sides of finite linear programs, then checks the certificates with exact fractions. It returned 84 exact primal and dual matches across 46,718 activation triples. A passing run does not establish a continuous compatibility theorem or verify the rank or common-signal proofs.
