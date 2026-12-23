"""Independent finite tests for gini-three.md. Needs OR-Tools with GLOP.
Each marginal selects one of m activation intervals with mass 1/m.
The solver suggests certificates. All accepted objective equalities, marginal
equations and inequalities are then checked with rational arithmetic.
"""
from fractions import Fraction as F
from itertools import product
from random import Random
from ortools.linear_solver.python import model_builder as mb


def rational(x):
    return F(float(x)).limit_denominator(10**6)


def check(weights, a, b, c):
    m = len(weights)
    # Mixing mass at t=k/m proportional to k * weights[k-1].
    # Each tuple has m times its true probability in the linear program.
    w = [sum(weights[i:]) for i in range(m)]
    cells = list(product(range(m), repeat=3))
    costs = []
    signs = list(product((-1, 1), repeat=2))
    for i, j, k in cells:
        costs.append(max(-a * s * w[max(i, j)] - b * t * w[max(i, k)]
                         - c * s * t * w[max(j, k)] for s, t in signs))
    model = mb.Model()
    x = [model.new_num_var(0, float("inf"), "") for _ in cells]
    rows = [[h for h, ijk in enumerate(cells) if ijk[axis] == i]
            for axis in range(3) for i in range(m)]
    eqs = [model.add(sum(x[h] for h in row) == 1) for row in rows]
    model.maximize(sum(u * v for u, v in zip(x, costs)))
    solver = mb.Solver("glop")
    assert solver.solve(model).name == "OPTIMAL"
    primal = [rational(solver.value(u)) for u in x]
    dual = [rational(solver.dual_value(e)) for e in eqs]
    assert min(primal) >= 0
    assert all(sum(primal[h] for h in row) == 1 for row in rows)
    assert all(dual[i] + dual[m+j] + dual[2*m+k] >= cost
               for (i, j, k), cost in zip(cells, costs))
    optimum = sum(dual)
    assert optimum == sum(prob * cost for prob, cost in zip(primal, costs))
    # Formula (2). Optimize the one-dimensional piecewise affine function
    # by checking every breakpoint. Use units of 1/m for p and t.
    cap = F(m, 3)
    candidates = {F(0), cap}
    for k in range(1, m + 1):
        candidates.update((min(cap, F(k, 2)), min(cap, F(m-k))))

    def score(p):
        return sum(weight * ((a+b-c)*k + (3*c-a-b)*min(p, m-k, F(k, 2))
                              - 2*(b-c)*max(0, p+k-m))
                   for k, weight in enumerate(weights, 1))

    guess = max(map(score, candidates))
    assert optimum == guess, (weights, (a, b, c), optimum, guess)
    return len(cells)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    rng = Random(20261221)
    cases = cells = 0
    for m in (3, 5, 6, 8, 9, 12):
        for a, b, c in ((1, 1, 1), (2, 1, 1), (3, 3, 2), (5, 4, 4),
                        (7, 6, 5), (9, 8, 6), (9, 5, 2)):
            for weights in ([2]*(m-1)+[1], [rng.randrange(8) for _ in range(m)]):
                if not any(weights):
                    weights[0] = 1
                cells += check(weights, a, b, c)
                cases += 1
    print(f"{cases} exact primal and dual matches across {cells} activation triples")
