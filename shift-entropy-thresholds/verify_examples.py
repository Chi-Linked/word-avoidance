#!/usr/bin/env python3
"""Zero-dependency sanity checks for concrete examples in:
'Unavoidable sets and discontinuous entropy thresholds in finite-state shifts'.

The proofs in paper.tex are purely mathematical and do not rely on this script;
this script independently checks the explicit finite examples and numerical
constants cited in Sections 1, 3, 4, and 5.
"""

from fractions import Fraction
from itertools import product
import cmath
import math


def tarjan_scc(adj):
    """Iterative Tarjan's strongly connected components algorithm."""
    index_counter = 0
    indices = {}
    lowlink = {}
    on_stack = set()
    stack = []
    sccs = []

    for start in adj:
        if start in indices:
            continue
        call_stack = [(start, iter(adj[start]))]
        indices[start] = lowlink[start] = index_counter
        index_counter += 1
        stack.append(start)
        on_stack.add(start)

        while call_stack:
            v, it = call_stack[-1]
            try:
                w = next(it)
                if w not in indices:
                    indices[w] = lowlink[w] = index_counter
                    index_counter += 1
                    stack.append(w)
                    on_stack.add(w)
                    call_stack.append((w, iter(adj[w])))
                elif w in on_stack:
                    lowlink[v] = min(lowlink[v], indices[w])
            except StopIteration:
                call_stack.pop()
                if call_stack:
                    parent = call_stack[-1][0]
                    lowlink[parent] = min(lowlink[parent], lowlink[v])
                if lowlink[v] == indices[v]:
                    comp = []
                    while True:
                        w = stack.pop()
                        on_stack.remove(w)
                        comp.append(w)
                        if w == v:
                            break
                    sccs.append(comp)
    return sccs


def mat_mul(A, B):
    n = len(A)
    return [[sum(A[i][k] * B[k][j] for k in range(n)) for j in range(n)] for i in range(n)]


def mat_pow(A, p):
    n = len(A)
    res = [[1 if i == j else 0 for j in range(n)] for i in range(n)]
    base = [row[:] for row in A]
    while p > 0:
        if p & 1:
            res = mat_mul(res, base)
        base = mat_mul(base, base)
        p >>= 1
    return res


def check_intro_binary_k2():
    """Verify the Introduction binary k=2 illustration (Section 1)."""
    def surviving_graph(forbidden):
        adj = {0: [], 1: []}
        for a in (0, 1):
            for b in (0, 1):
                if (a, b) not in forbidden:
                    adj[a].append(b)
        return adj

    # D = {11}: Golden Mean shift, Perron root (1+sqrt(5))/2
    gm = surviving_graph({(1, 1)})
    assert gm == {0: [0, 1], 1: [0]}

    # D = {00, 11}: single simple cycle 0 <-> 1 (zero entropy, nonempty)
    z0 = surviving_graph({(0, 0), (1, 1)})
    sccs = tarjan_scc(z0)
    assert len(sccs) == 1 and sorted(sccs[0]) == [0, 1]
    assert all(len(z0[u]) == 1 for u in sccs[0])

    # D = {00, 01, 11}: acyclic (unavoidable)
    unav = surviving_graph({(0, 0), (0, 1), (1, 1)})
    for comp in tarjan_scc(unav):
        if len(comp) == 1:
            u = comp[0]
            assert u not in unav[u]
        else:
            raise AssertionError("Unexpected cycle in unavoidable case")
    print("[PASS] Section 1: binary k=2 Golden Mean / zero-entropy / unavoidable example")


def check_fourier_zero_entropy():
    """Verify Theorem 1.2(1) / Section 3 Fourier zero-entropy endpoint on small (q, k)."""
    eps = 1e-11
    cases = [(2, 3), (2, 4), (2, 5), (2, 6), (2, 7), (2, 8), (3, 3), (3, 4), (3, 5)]
    for q, k in cases:
        omega = cmath.exp(2j * math.pi / k)
        omegas = [omega ** (j + 1) for j in range(k)]
        omega_inv = cmath.exp(-2j * math.pi / k)

        deleted = set()
        zero_count = 0
        adj = {u: [] for u in product(range(q), repeat=k - 1)}

        for w in product(range(q), repeat=k):
            fw = sum(w[j] * omegas[j] for j in range(k))
            rot = omega_inv * fw
            im_fw = 0.0 if abs(fw.imag) < eps else fw.imag
            im_rot = 0.0 if abs(rot.imag) < eps else rot.imag
            if abs(fw) < eps:
                zero_count += 1
            if im_fw <= 0.0 < im_rot:
                deleted.add(w)
            else:
                adj[w[:-1]].append(w[1:])

        assert len(deleted) * k == q**k - zero_count
        assert len(deleted) <= (q**k - q) // k

        # Constant words must all survive
        for c in range(q):
            assert (c,) * k not in deleted

        # Every cyclic SCC must be a single simple directed cycle of length dividing k
        cyclic_sccs = 0
        for comp in tarjan_scc(adj):
            comp_set = set(comp)
            internal_edges = sum(1 for u in comp for v in adj[u] if v in comp_set)
            if internal_edges == 0:
                continue
            cyclic_sccs += 1
            for u in comp:
                internal_out = [v for v in adj[u] if v in comp_set]
                assert len(internal_out) == 1, f"Branching SCC at (q={q}, k={k})"
            assert k % len(comp) == 0, f"Cycle length {len(comp)} does not divide k={k}"
        assert cyclic_sccs >= q
    print(f"[PASS] Theorem 1.2(1): Fourier zero-entropy construction checked on {len(cases)} (q, k) pairs")


def check_nine_letter_regular():
    """Verify the 9-letter primitive regular shift example in Section 4."""
    M = [[0] * 9 for _ in range(9)]
    for i in range(9):
        for j in range(9):
            if (i // 3) != (j // 3) or i == j:
                M[i][j] = 1
    assert all(sum(row) == 7 for row in M)
    assert all(sum(M[i][j] for i in range(9)) == 7 for j in range(9))
    M2 = mat_pow(M, 2)
    assert all(M2[i][j] > 0 for i in range(9) for j in range(9))
    assert Fraction(1, 7 * Fraction(1, 9)) == Fraction(9, 7)
    print("[PASS] Section 4: 9-letter primitive 7-regular shift (ratio 9/7)")


def check_example_4_3_2():
    """Verify Example 4.3(2): strict two-ended improvement (exact constant 5/2)."""
    M0 = [
        [1, 0, 0, 1],
        [0, 0, 0, 1],
        [0, 0, 0, 1],
        [1, 1, 1, 0],
    ]
    # Check primitivity (M0^4 > 0)
    M0_4 = mat_pow(M0, 4)
    assert all(M0_4[i][j] > 0 for i in range(4) for j in range(4))

    v = [Fraction(2), Fraction(1), Fraction(1), Fraction(2)]
    Mv = [sum(M0[i][j] * v[j] for j in range(4)) for i in range(4)]
    lam = Fraction(2)
    assert Mv == [lam * x for x in v]

    d_plus = [sum(M0[i]) for i in range(4)]
    d_minus = [sum(M0[i][j] for i in range(4)) for j in range(4)]
    assert d_plus == [2, 1, 1, 3] and d_minus == [2, 1, 1, 3]

    one_ended = sum(v) / max(v)
    assert one_ended == Fraction(3, 1)

    z = 0  # state 1 (0-indexed)
    two_ended = sum(v[j] * min(d_minus[z], d_plus[j]) for j in range(4)) / (lam * v[z])
    parry_lb = sum(x * x for x in v) / (max(v) ** 2)
    assert two_ended == Fraction(5, 2)
    assert parry_lb == Fraction(5, 2)
    print("[PASS] Example 4.3(2): M_0 exact Perron root 2, one-ended 3, two-ended = Parry LB = 5/2")


def check_open_problem_1():
    """Verify Open Problem 1 matrix M: characteristic polynomial, Perron root, and bounds."""
    M = [
        [1, 1, 1, 0],
        [1, 1, 0, 1],
        [1, 0, 1, 0],
        [0, 1, 0, 0],
    ]
    # Primitivity: M^4 > 0
    M4 = mat_pow(M, 4)
    assert all(M4[i][j] > 0 for i in range(4) for j in range(4))

    # Verify characteristic polynomial x*(x^3 - 3x^2 + 3) via Cayley-Hamilton + trace checks
    # det(xI - M) = x^4 - c1 x^3 + c2 x^2 - c3 x + c4
    def tr(A):
        return sum(A[i][i] for i in range(len(A)))

    M2 = mat_pow(M, 2)
    M3 = mat_pow(M, 3)
    t1, t2, t3, t4 = tr(M), tr(M2), tr(M3), tr(M4)
    # Newton's identities for elementary symmetric polynomials e1..e4
    e1 = Fraction(t1)
    e2 = (e1 * t1 - t2) / 2
    e3 = (e2 * t1 - e1 * t2 + t3) / 3
    e4 = (e3 * t1 - e2 * t2 + e1 * t3 - t4) / 4
    assert (e1, e2, e3, e4) == (Fraction(3), Fraction(0), Fraction(-3), Fraction(0))

    # Largest real root of p(x) = x^3 - 3x^2 + 3 via bisection
    p = lambda x: x**3 - 3 * x**2 + 3
    lo, hi = 2.0, 3.0
    for _ in range(80):
        mid = (lo + hi) / 2
        if p(mid) < 0:
            lo = mid
        else:
            hi = mid
    lam = (lo + hi) / 2
    assert abs(lam - 2.532088886237956) < 1e-12
    assert f"{lam:.4f}" == "2.5321"

    # Positive Perron eigenvector normalized by v_1 = 1:
    # From Mv = lam*v: v3 = v1/(lam-1), v2 = lam*v4, v1 + v2 + v3 = lam*v1
    v1 = 1.0
    v3 = v1 / (lam - 1.0)
    v2 = (lam - 1.0) * v1 - v3
    v4 = v2 / lam
    v = [v1, v2, v3, v4]
    for i in range(4):
        lhs = sum(M[i][j] * v[j] for j in range(4))
        assert abs(lhs - lam * v[i]) < 1e-12
    assert all(x > 0 for x in v)

    sum_v = sum(v)
    assert abs(sum_v - 2.879385241571817) < 1e-12
    assert f"{sum_v:.4f}" == "2.8794"

    # Also check two-ended upper bound in Proposition 4.2 over all z in {1..4}
    d_plus = [sum(M[i]) for i in range(4)]
    d_minus = [sum(M[i][j] for i in range(4)) for j in range(4)]
    two_ended_vals = [
        sum(v[j] * min(d_minus[z], d_plus[j]) for j in range(4)) / (lam * v[z])
        for z in range(4)
    ]
    assert abs(two_ended_vals[0] - sum_v) < 1e-12
    assert min(two_ended_vals) >= sum_v - 1e-12
    print(f"[PASS] Open Problem 1: charpoly x(x^3-3x^2+3), lambda={lam:.4f}, sum(v)={sum_v:.4f}")


def main():
    check_intro_binary_k2()
    check_fourier_zero_entropy()
    check_nine_letter_regular()
    check_example_4_3_2()
    check_open_problem_1()
    print("All Paper A2 example checks passed.")


if __name__ == "__main__":
    main()
