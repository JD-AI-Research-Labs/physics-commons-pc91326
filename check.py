"""Exact lower bound at T=11. Run with Python 3.11, assertions enabled."""
import json
from pathlib import Path

Q = 10**10
K = 1000
TOTAL = 11000
MON = [(i, j) for i in range(5) for j in range(i, 5) if i+j]
MON += [(7, 7), (7, 8), (8, 8)]
FLOW = {1: 3, 2: 4, 3: 5, 4: 6, 7: 8, 8: 9}


def shape(x, *dims):
    if not dims:
        assert type(x) is int
        return
    assert type(x) is list and len(x) == dims[0]
    for v in x:
        shape(v, *dims[1:])


def positive(A, block):
    """Fraction-free elimination on the upper triangle of a symmetric block."""
    prev = 1
    for i in block:
        p = A[i][i]
        assert p > 0
        for j in range(i+1, block.stop):
            for k in range(j, block.stop):
                num = p*A[j][k] - A[i][j]*A[i][k]
                A[j][k], rem = divmod(num, prev)
                assert rem == 0
        prev = p


def check_form(C, m, length, i, j, width, scale, jumps):
    # Matrix of twice the polynomial, times K*width*Q
    A = [[0]*10 for _ in range(10)]

    def add(a, b, value):
        if a > b:
            a, b = b, a
        assert (a < 7) == (b < 7)
        A[a][b] += 2*value if a == b else value

    for (a, b), row in zip(MON, C):
        u, v, w = row[2*i:2*i+3]
        dt = (2*(v-u), w-u, 2*(w-v))[j]
        add(a, b, -K*scale*dt)
        f = -length*width*row[2*i+j]
        if a:
            add(FLOW[a], b, f)
        add(a, FLOW[b], f)
    add(1, 4, length*width*Q)
    add(2, 3, -length*width*Q)

    for k, lo, hi, jump in jumps:
        # J is stored in units of K/Q rather than 1/Q.
        add(0, k+2, -length*width*jump*(lo+hi))
        add(k, k+2, 2*K*length*width*jump)

    assert m[3] >= 0 and m[4] >= 0
    assert m[5] >= 0 and m[7] >= 0 and m[5]*m[7] >= m[6]**2
    t = [K*width*x for x in m]
    add(0, 0, t[0])
    for x, v, a in [(1, 3, 5), (2, 4, 6), (7, 8, 9)]:
        add(v, v, t[1])
        add(v, a, t[2])
        add(a, a, t[3])
        add(x, x, t[4])
    for b in (3, 5):
        add(b, b, t[5])
        add(b, b+1, 2*t[6])
        add(b+1, b+1, t[7])
    for k, s in [(8, 1), (11, -1)]:
        u, p, q = t[k:k+3]
        assert u >= 0 and u*u >= p*p + q*q
        add(3, 6, -s*u)
        add(4, 5, s*u)
        add(0, 3, p)
        add(0, 6, s*p)
        add(0, 4, q)
        add(0, 5, -s*q)
    positive(A, range(7))
    positive(A, range(7, 10))


def check_box(box):
    lo, hi, bottom, top, e, f, g, h2, C, W, J = box
    shape([e, f, g, h2], 4)
    shape(J, 2)
    assert e < f and g < h2 and min(J) >= 0
    jumps = [(1, e, f, J[0]), (2, g, h2, J[1])]
    shape([lo, hi, bottom, top], 4)
    assert 3140 <= lo < hi <= 5500 and 2000 <= bottom < top <= 5500
    n = len(C[0][0])//2
    assert n > 0 and n % 2 == 0
    shape(C, 2, len(MON), 2*n+1)
    shape(W, 2, 2, n, 3, 14)
    scale = n**3
    grid = [i*i*(3*n-2*i) for i in range(n+1)]

    for k, (a, b) in enumerate(MON):
        if a in (0, 3, 4, 8) and b in (3, 4, 8):
            sign = (-1)**((a == 4)+(b == 4))
            assert C[0][k][0] + sign*C[1][k][0] == 0

    def endpoint(y):
        return [K, y, 0, 0, K, 0, 0, 0, 0, 0]

    margins = []
    for side, short in enumerate((lo, hi)):
        fixed = radial = 0
        for h, length in enumerate((short, TOTAL-short)):
            for i in range(n):
                width = grid[i+1]-grid[i]
                assert width > 0
                for j, m in enumerate(W[side][h][i]):
                    check_form(C[h], m, length, i, j, width, scale,
                               jumps if h == 1 and 2*i < n else ())
                    fixed += width*sum(m[k] for k in [0, 1, 3, 5, 7, 8, 11])
                    radial += width*m[4]
        for y, z in [(bottom, bottom), (bottom, top), (top, top)]:
            p, q = endpoint(y), endpoint(z)
            E = sum(row[-1]*(p[a]*q[b]+q[a]*p[b])
                    for arm in C for (a, b), row in zip(MON, arm))
            E += 2*K*(e*f*J[0] + g*h2*J[1])
            num = 3*scale*E - 2*(K*K*fixed + y*z*radial)
            den = 6*scale*K*K*Q
            margins.append(num*10**6//den)
    return 12*n, min(margins)


def segments(lo, hi, boxes, axis):
    edges = [lo] + sorted({v for b in boxes for v in b[axis:axis+2]
                           if lo < v < hi}) + [hi]
    for a, b in zip(edges, edges[1:]):
        yield a, b, [z for z in boxes if z[axis] <= a and b <= z[axis+1]]


def cover(boxes):
    hit = excluded = parts = 0
    for a, b, along in segments(3140, 5500, boxes, 0):
        for c, d, nearby in segments(2000, 5500, along, 2):
            if 10*(b-2000) < 9*(c-1000):
                excluded += 1
                continue
            hit += 1
            half = (TOTAL-a+1)//2
            left, top = c+570-half, max(0, half-3140)
            right = d - 1700000//d
            assert left < right
            for e, f, strip in segments(left, right, nearby, 4):
                for g, h, found in segments(-d, top, strip, 6):
                    assert found, (a, b, c, d, e, f, g, h)
                    parts += 1
    return hit, excluded, parts


def verify(boxes):
    if not __debug__:
        raise RuntimeError("Enable assertions")
    values = [check_box(box) for box in boxes]
    hit, excluded, parts = cover(boxes)
    margin = min(m for _, m in values)
    assert margin >= 15706
    return len(boxes), sum(f for f, _ in values), hit, excluded, parts, margin


if __name__ == "__main__":
    data = json.loads(Path(__file__).with_name("caps.json").read_text())
    print("boxes, forms, base cells, excluded, subcells, area floor in millionths:", *verify(data))
