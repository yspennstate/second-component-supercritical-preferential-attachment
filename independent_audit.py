#!/usr/bin/env python3
"""Independent exact checks for this paper. Run: python3 independent_audit.py

Uses Fraction for every finite probability and SymPy for formal identities.
Does not import or execute any this paper code. Finite checks do not prove limits.
"""

from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations_with_replacement, product
from math import factorial, prod
import json

import sympy as s


@lru_cache(None)
def edges(n):
    return tuple(combinations_with_replacement(range(n), 2))


def degrees(n, graph):
    d = [0] * n
    for (u, v), multiplicity in zip(edges(n), graph):
        d[u] += multiplicity
        d[v] += multiplicity  # Loops contribute twice.
    return d


def rising(x, length):
    return prod((x + j for j in range(length)), start=F(1))


def weight(alpha, n, graph):
    numerator = prod((rising(alpha, d) for d in degrees(n, graph)), start=F(1))
    denominator = prod(
        factorial(a) * (2 ** a if u == v else 1)
        for (u, v), a in zip(edges(n), graph)
    )
    return numerator / denominator


def mass(alpha, n, graph):
    m = sum(graph)
    return 2 ** m * factorial(m) * weight(alpha, n, graph) / rising(alpha * n, 2 * m)


@lru_cache(None)
def law(alpha, n, m):
    """Exact Markov transitions in edge time, independent of the mass formula."""
    assert n > 0 or m == 0
    if m == 0:
        return {(0,) * len(edges(n)): F(1)}
    result = defaultdict(F)
    denominator = (alpha * n + 2 * (m - 1)) * (alpha * n + 2 * (m - 1) + 1)
    for graph, probability in law(alpha, n, m - 1).items():
        d = degrees(n, graph)
        transitions = F(0)
        for index, (u, v) in enumerate(edges(n)):
            if u == v:
                numerator = (alpha + d[u]) * (alpha + d[u] + 1)
            else:
                numerator = 2 * (alpha + d[u]) * (alpha + d[v])
            transition = numerator / denominator
            transitions += transition
            following = list(graph)
            following[index] += 1
            result[tuple(following)] += probability * transition
        assert transitions == 1
    assert sum(result.values()) == 1
    return dict(result)


def endpoint_law(alpha, n=4, m=4):
    """Third construction: enumerate all endpoint words using integer weights."""
    p, q = alpha.numerator, alpha.denominator
    denominator = prod(p * n + q * j for j in range(2 * m))
    index = {edge: i for i, edge in enumerate(edges(n))}
    numerators = defaultdict(int)
    for word in product(range(n), repeat=2 * m):
        d = [0] * n
        numerator = 1
        graph = [0] * len(index)
        for j, v in enumerate(word):
            numerator *= p + q * d[v]
            d[v] += 1
            if j % 2:
                u = word[j - 1]
                graph[index[min(u, v), max(u, v)]] += 1
        numerators[tuple(graph)] += numerator
    return {graph: F(value, denominator) for graph, value in numerators.items()}


@lru_cache(None)
def components(n, graph):
    unseen = set(range(n))
    adjacency = [set() for _ in range(n)]
    for (u, v), a in zip(edges(n), graph):
        if a:
            adjacency[u].add(v)
            adjacency[v].add(u)
    groups = []
    while unseen:
        todo = [min(unseen)]
        group = set()
        while todo:
            v = todo.pop()
            if v not in group:
                group.add(v)
                todo.extend(adjacency[v] - group)
        unseen -= group
        groups.append(tuple(sorted(group)))
    return tuple(groups)


def largest(n, graph):
    return max((len(a) for a in components(n, graph)), default=0)


def restrict(n, graph, vertices):
    values = dict(zip(edges(n), graph))
    return tuple(values[vertices[u], vertices[v]] for u, v in edges(len(vertices)))


def normalize(values):
    total = sum(values.values())
    assert total > 0
    return {graph: probability / total for graph, probability in values.items()}


def tail(distribution, n, threshold):
    return sum((p for graph, p in distribution.items() if largest(n, graph) > threshold), F(0))


def check_alpha(alpha):
    full = law(alpha, 4, 4)
    assert len(full) == 715
    for n in range(1, 5):
        for m in range(5):
            distribution = law(alpha, n, m)
            assert sum(mass(alpha, n, graph) for graph in distribution) == 1
            assert all(p == mass(alpha, n, graph) for graph, p in distribution.items())
            if m:
                for threshold in range(n + 1):
                    assert tail(law(alpha, n, m - 1), n, threshold) <= tail(distribution, n, threshold)
    if alpha in (F(1), F(1, 2)):
        assert endpoint_law(alpha) == full

    specified = defaultdict(lambda: defaultdict(F))
    unique = defaultdict(lambda: defaultdict(F))
    unique_probability = F(0)
    for graph, probability in full.items():
        groups = components(4, graph)
        max_size = max(map(len, groups))
        is_unique = sum(len(a) == max_size for a in groups) == 1
        if is_unique:
            unique_probability += probability
        for a in groups:
            outside = tuple(v for v in range(4) if v not in a)
            h = restrict(4, graph, a)
            j = restrict(4, graph, outside)
            key = (a, h)
            specified[key][j] += probability
            assert weight(alpha, 4, graph) == weight(alpha, len(a), h) * weight(alpha, len(outside), j)
            if is_unique and len(a) == max_size:
                unique[key][j] += probability

    loops = parallel = surplus = domination = conditional_bounds = 0
    for (a, h), unnormalized in specified.items():
        k, ell = len(a), sum(h)
        n, m = 4 - k, 4 - ell
        assert ell >= k - 1
        residual = law(alpha, n, m)
        assert normalize(unnormalized) == residual
        loops += any(u == v and value for (u, v), value in zip(edges(k), h))
        parallel += any(u != v and value > 1 for (u, v), value in zip(edges(k), h))
        surplus += ell > k - 1
        truncated = {j: p for j, p in residual.items() if largest(n, j) < k}
        if truncated:
            assert normalize(unique[a, h]) == normalize(truncated)
        else:
            assert (a, h) not in unique
        # A zero-vertex urn with positive edge count is undefined. The paper's
        # actual use has k=o(n), so this boundary is deliberately excluded here.
        if n:
            comparison = law(alpha, n, 4 - k + 1)
            for threshold in range(n + 1):
                q = tail(comparison, n, threshold)
                assert tail(residual, n, threshold) <= q
                domination += 1
                if threshold < k and q < 1:
                    assert sum(truncated.values()) >= 1 - q
                    assert tail(normalize(truncated), n, threshold) <= q / (1 - q)
                    conditional_bounds += 1
    assert loops and parallel and surplus
    assert sum(sum(values.values()) for values in unique.values()) == unique_probability

    # H is exactly the double edge on vertices 0,1; n=4,m=4.
    h = (0, 2, 0)
    fresh = law(alpha, 2, 2)
    selected = normalize(unique[(0, 1), h])
    acceptance = sum(p for j, p in fresh.items() if largest(2, j) < 2)
    tv = sum(abs(p - selected.get(j, F(0))) for j, p in fresh.items()) / 2
    assert tv == 1 - acceptance
    if alpha == 1:
        assert acceptance == F(7, 15) and tv == F(8, 15)
    if alpha == F(1, 2):
        assert acceptance == F(19, 32) and tv == F(13, 32)
    return {
        'alpha': str(alpha), 'full_graphs': len(full),
        'specified_component_events': len(specified),
        'unique_largest_events': len(unique),
        'events_with_loops': loops, 'events_with_parallel_nonloops': parallel,
        'events_with_surplus': surplus, 'domination_tail_checks': domination,
        'conditional_error_checks': conditional_bounds,
        'double_edge_selection_probability': str(acceptance),
        'double_edge_selection_TV': str(tv),
        'two_vertex_residual_table': [
            {'multiplicities_00_01_11': list(j), 'fresh': str(p),
             'selected': str(selected.get(j, F(0)))} for j, p in sorted(fresh.items())
        ],
    }


def check_algebra():
    alpha, n, eps, k, xi, d = s.symbols('alpha n eps k xi delta', positive=True)
    c = alpha / (2 * (alpha + 1))
    g = 2 * alpha / (alpha + 2)
    r = (alpha + 2) / (alpha + 1)
    m = c * n * (1 + eps) - xi
    deficit = 1 - (m - k + 1) / (c * (n - k))
    claimed = ((1 - c) * k - c * n * eps + xi - 1) / (c * (n - k))
    assert s.factor(deficit - claimed) == 0
    assert s.factor((1 - c) * g - 2 * c) == 0
    assert s.factor(deficit.subs(k, g * eps * n) - (eps * n + (xi - 1) / c) / (n * (1 - g * eps))) == 0
    p = (1 - d) / (alpha + 2 - d)
    # eta = Z-1, Z ~ NB(alpha+1,p). Use exact factorial moments.
    z1 = (alpha + 1) * p / (1 - p)
    z2 = (alpha + 1) * (alpha + 2) * (p / (1 - p)) ** 2
    Q = z1 - 1
    R = z2 - z1 + 1
    assert s.factor(Q + d) == 0
    assert s.factor(R - ((1-d)*(alpha+2-d)/(alpha+1)+d**2)) == 0
    assert s.factor(R.subs(d, 0) - r) == 0
    # Exact minimizer for the NB excess MGF. Verify the coefficient without CP.
    zstar = 1 / ((alpha + 2) * p)  # zstar=e^theta at phi'=0.
    slope = -1 + (alpha + 1) * p * zstar / (1 - p * zstar)
    assert s.factor(slope) == 0
    theta = s.log((alpha + 2 - d) / ((alpha + 2) * (1 - d)))
    rate = theta + (alpha + 1) * (s.log(1 - p * zstar) - s.log(1 - p))
    assert s.simplify(theta.subs(d, 0)) == 0
    assert s.simplify(rate.subs(d, 0)) == 0
    theta_first = s.simplify(s.diff(theta, d).subs(d, 0))
    rate_first = s.simplify(s.diff(rate, d).subs(d, 0))
    rate_second = s.simplify(s.diff(rate, d, 2).subs(d, 0))
    assert s.factor(theta_first - 1 / r) == 0
    assert rate_first == 0
    assert s.factor(rate_second - 1 / r) == 0
    assert s.factor(2 / rate_second - 2 * (alpha + 2) / (alpha + 1)) == 0
    # Exact rational substitution checks include the floor operation.
    checks = 0
    for av in [F(1, 100), F(1, 4), F(1, 2), F(1), F(4), F(100)]:
        cv, gv = av / (2 * (av + 1)), 2 * av / (av + 2)
        for nv in [10**6, 10**9, 10**15]:
            for ev in [F(1, 100), F(1, 1000)]:
                mv = (cv * nv * (1 + ev)).__floor__()
                xv = cv * nv * (1 + ev) - mv
                for multiplier in [F(99, 100), F(1), F(101, 100)]:
                    kv = (gv * ev * nv * multiplier).__floor__()
                    actual = 1 - F(mv - kv + 1) / (cv * (nv - kv))
                    formula = ((1-cv)*kv - cv*nv*ev + xv-1)/(cv*(nv-kv))
                    assert actual == formula
                    checks += 1
    return {'formal_deficit_identity': 'PASS', 'giant_constant_identity': 'PASS',
            'NB_drift_and_second_moment': 'PASS', 'exact_saddle_point_derivatives': 'PASS',
            'upper_coefficient': '2*(alpha+2)/(alpha+1)',
            'rational_rounded_deficit_checks': checks}


def main():
    result = {'purpose': 'Independent finite checks; asymptotic hypotheses require mathematical review.',
              'algebra': check_algebra(),
              'finite_models': [check_alpha(alpha) for alpha in [F(1, 4), F(1, 2), F(1), F(2), F(4)]],
              'result': 'ALL_CHECKS_PASSED'}
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
