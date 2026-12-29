"""Exact verifier for the radial area bound. Python 3.11 standard library."""
from fractions import Fraction as Q
import json
from math import isqrt
from pathlib import Path


def as_fraction(rows):
    assert len(rows) == 3
    assert len(rows[0]) >= 3 and len(rows[0]) % 2 == 1
    assert all(len(row) == len(rows[0]) for row in rows)
    assert all(type(a) is int for row in rows for a in row)
    return [[Q(x, 10**8) for x in row] for row in rows]


def coefficients(v, i, dt):
    """Value and derivative coefficients, both in the degree-two Bernstein basis."""
    x, y, z = v[2*i:2*i+3]
    return [(x, 2*(y-x)/dt), (y, (z-x)/dt), (z, 2*(z-y)/dt)]


def price(norm2, d, early, late, mid):
    """Pick a rational Young multiplier. Any positive value gives a valid bound."""
    low = max(0, mid*mid-(mid-1)*late)
    high = min(mid*mid, early)
    if d < 0 and 4*d*d*low <= norm2 <= 4*d*d*high:
        return -d
    r2 = low if d < 0 and norm2 < 4*d*d*low else high
    assert r2 > 0
    return Q(1 + isqrt((10**18 * norm2) // (4*r2)), 10**9)


def polynomial(rows, L, upper, mid):
    """Lower polynomial in y for this length endpoint, with common radius bounds."""
    U, V, W = rows
    n = (len(U)-1)//2
    grid = [Q(i*i*(3*n-2*i), n**3) for i in range(n+1)]
    a, b, c = U[-1], W[-1], Q(0)
    for i, (start, end) in enumerate(zip(grid, grid[1:])):
        dt = end-start
        weight = dt/3
        early, late = (upper*end)**2, (upper*(1-start))**2
        for (u, du), (v, dv), (w, dw) in zip(*(coefficients(row, i, dt) for row in rows)):
            A, B, C, D = 2*L*u+dv, L*v, dw-L, L*w
            norm2 = A*A+B*B+C*C+D*D+2*abs(A*D-B*C)
            mu = price(norm2, du, early, late, mid)
            assert mu > 0
            c -= weight*(L*v + norm2/(4*mu))
            g = weight*(du+mu)
            if g >= 0:
                if mid*mid <= early:
                    a -= g
                else:
                    c -= g*early
            elif mid*mid >= (mid-1)*late:
                a -= g
                b += g*late
                c -= g*late
    return a, b, c


def minimum(a, b, c, lo, hi):
    val = min(c + y*(b+y*a) for y in (lo, hi))
    if a > 0 and lo < -b/(2*a) < hi:
        val = c-b*b/(4*a)
    return val


def length_bound(y):
    def bound(x):
        low = x-x**3/6+x**5/120-x**7/5040
        return Q(314159, 100000)-x+(y-1)*low
    return max(bound(Q(k, 100)) for k in range(1,151))


def verify(data):
    target = Q(data["target"])
    assert target == Q(491, 50)
    # y <= 1 + target/2 - pi/2. Keep the explicit upper edge below.
    assert 1 + target/2 - Q(157, 100) <= Q(22, 5)
    tests = [as_fraction(rows) for rows in data["tests"]]
    bounds, skip = [], []

    def visit(node, left, right, low, high):
        if node is None:
            assert length_bound(low) > right
            skip.append(1)
            return
        assert type(node) is list
        if len(node) == 3:
            dim, first, second = node
            if dim == "L":
                middle = (left+right)/2
                visit(first, left, middle, low, high)
                visit(second, middle, right, low, high)
            else:
                assert dim == "Y"
                middle = (low+high)/2
                visit(first, left, right, low, middle)
                visit(second, left, right, middle, high)
            return
        assert len(node) == 2 and all(type(i) is int and 0 <= i < len(tests) for i in node)
        mid = (low+high)/2
        pair = []
        for l in (left, right):
            first = polynomial(tests[node[0]], l, right, mid)
            second = polynomial(tests[node[1]], target-l, target-left, mid)
            pair.append(minimum(*(a+b for a,b in zip(first, second)), low, high))
        assert min(pair) > 0, (left,right,low,high,float(min(pair)))
        bounds.append(min(pair))

    visit(data["tree"], Q(157, 50), target/2, Q(2), Q(22, 5))
    assert min(bounds) >= Q(2681, 10**6)
    print("target", target, "tests", len(tests), "area boxes", len(bounds), "excluded", len(skip))
    print("minimum certified area lower bound, rounded down in millionths", int(10**6*min(bounds)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    verify(json.loads(Path(__file__).with_name("radial.json").read_text()))
