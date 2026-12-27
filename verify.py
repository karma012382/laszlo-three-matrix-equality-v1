# Kangsu Kim | ORCID 0009-0003-3133-8151 | KΛRMA Research | KARMA082@proton.me
# Large language models (Claude Opus, Gemini, and GPT/Codex) were used in proof search, exact-integer verification, and drafting. I directed the research, set the verification standards, reviewed all results, and take full responsibility for the content.
"""Finite checks for real triples and the scalar inequalities. Python 3.9+."""
import argparse
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import comb
from random import Random


def scalar(group, h, e, q):
    """1000 times the cleared difference, with rational arguments."""
    H = 1 + h*h
    X, Z = H + 2*h*(1-h), H - 2*h*(1+h)
    P = e*(H*H-Z*Z)
    weight = (2-e)*(1-68*e/125)
    if group < 2:
        lam = (Q(3, 4), Q(11, 19))[group]
        A = (X-H)*q
        P += (q-e)*Z*Z/2
        G = (1-lam)*(weight*X*X-(2-q)*Z*Z/lam)/4
    else:
        A = X-H-Q(14, 5)*h*h*max(Q(1, 2)-e, 0)
        G = weight*(X+7*Z/16)**2/8-81*(2-e)*Z*Z/1024
    return 1000*((H+3*A/4)*P+H*(G-(X+Z)*A-127*A*A/125))


def coefficients(f, lo, hi):
    # Newton interpolation at 0,...,6 for f(lo + (hi-lo)t).
    values = [f(lo+(hi-lo)*j) for j in range(7)]
    powers = [Q(0)]*7
    basis = [Q(1)]
    for j in range(7):
        for i, a in enumerate(basis):
            powers[i] += a*values[0]
        values = [b-a for a, b in zip(values, values[1:])]
        basis = [(a-j*b)/(j+1) for a, b in zip([0]+basis, basis+[0])]
    return [sum(powers[i]*comb(k, i)/comb(6, i) for i in range(k+1))
            for k in range(7)]


def certificate(flip):
    intervals = [(Q(1, 12), Q(1, 8)), (Q(1, 8), Q(5, 12)),
                 (Q(0), Q(5, 12)), (Q(0), Q(5, 12))]
    results = []
    rows = 0
    for group, limits in enumerate(intervals):
        points = ([(0, 0), (0, 1), (1, 2), (2, 2)] if group < 2
                  else [(group-2, 0), (group-1, 0)])
        points = [(Q(e, 2), Q(q, 2)) for e, q in points]
        for i, a in enumerate(points):
            for b in points[:i+1]:
                rows += 1
                mid = tuple((x+y)/2 for x, y in zip(a, b))

                def row(h):
                    return (2*scalar(group, h, *mid) -
                            (scalar(group, h, *a)+scalar(group, h, *b))/2)

                pending = [limits]
                while pending:
                    lo, hi = pending.pop()
                    cs = coefficients(row, lo, hi)
                    if min(cs) <= 0 and hi-lo > Q(1, 1000):
                        middle = (lo+hi)/2
                        pending.extend([(lo, middle), (middle, hi)])
                    else:
                        results.extend(cs)
    if flip:
        results[results.index(min(results))] *= -1
    print('rows', rows, 'intervals', len(results)//7, 'minimum', min(results))
    return int(rows != 26 or len(results) != 217 or
               min(results) != Q(365057275, 1358954496))


def tr(a):
    return sum(r[i] for i, r in enumerate(a))


def dot(a, b):
    return sum(x*y for u, v in zip(a, b) for x, y in zip(u, v))


def transpose(a):
    return tuple(zip(*a))


def mul(a, b):
    cols = transpose(b)
    return tuple(tuple(sum(x*y for x, y in zip(row, col)) for col in cols)
                 for row in a)


def linear(*terms):
    indices = range(len(terms[0][1]))
    return tuple(tuple(sum(c*a[i][j] for c, a in terms) for j in indices) for i in indices)


def comm(a, b):
    return linear((1, mul(a, b)), (-1, mul(b, a)))


def det(a):
    if len(a) == 1:
        return a[0][0]
    return sum((-1)**j*x*det([r[:j]+r[j+1:] for r in a[1:]])
               for j, x in enumerate(a[0]))


def gram(xs):
    return tuple(tuple(dot(x, y) for y in xs) for x in xs)


def projection(p, d):
    return (p == transpose(p) and tr(p) == 2*d and
            mul(p, p) == linear((d, p)))


def check(xs, counts):
    ks = [comm(xs[i-2], xs[i-1]) for i in range(3)]
    D = linear(*[(1, mul(x, k)) for x, k in zip(xs, ks)])
    L = 2*dot(D, D)
    S = sum(dot(x, x)*dot(k, k) for x, k in zip(xs, ks))
    # Characteristic polynomial of the three squared singular values.
    V = gram(xs)
    J = mul(V, gram([transpose(k) for k in ks]))
    a = tr(J)
    b = (a*a-tr(mul(J, J)))//2
    c = det(J)
    f = (L-a)**2-4*b
    gap = f*f-64*c*L
    bound = L < a or f < 0 or gap <= 0
    sharp = L >= a and f >= 0 and gap == 0
    zero = det(V) == 0 or all(dot(k, k) == 0 for k in ks)
    plane = split = False
    if tr(D):
        p, d = linear((2, D)), tr(D)
        plane = projection(p, d) and all(
            tr(x) == 0 and mul(p, x) == mul(x, p) == linear((d, x))
            for x in xs)
    elif L:
        t = transpose(D)
        p, d = linear((1, mul(D, t)), (1, mul(t, D))), L//2
        split = (projection(p, d) and det(gram([*xs, p])) == 0 and
                 all(mul(p, x) == mul(x, p) for x in xs) and
                 all(mul(p, k) == linear((d, k)) for k in ks) and
                 any(dot(k, k) for k in ks))
    orthogonal = all(V[i][i-1] == 0 for i in range(3))
    counts['B0' if zero else 'Bi' if plane else 'Bii' if split else 'strictB'] += 1
    counts['nonzeroA'] += int(L == 3*S and S > 0)
    return (bound and sharp == (zero or plane or split) and L <= 3*S
            and (L == 3*S) == (S == 0 or (plane and orthogonal))
            and (S == 0) == (any(not dot(x, x) for x in xs) or
                             all(not dot(k, k) for k in ks)))


def basis_check():
    p = ((1, 0), (0, 1))
    a = ((1, 0), (0, -1))
    b = ((0, 1), (1, 0))
    c = ((0, 1), (-1, 0))
    xs = [a, b, c]
    ks = [comm(xs[i-2], xs[i-1]) for i in range(3)]
    D = linear(*[(1, mul(x, k)) for x, k in zip(xs, ks)])
    return (ks == [linear((-2, transpose(x))) for x in xs]
            and D == linear((-6, p)))


def samples():
    binary = [((a, b), (c, d)) for a, b, c, d in product(range(2), repeat=4)]
    yield from product(binary, repeat=3)
    rng = Random(20261227)
    for n in range(3, 7):
        def matrix(fn):
            return tuple(tuple(fn(i, j) for j in range(n)) for i in range(n))

        def unit(r, s):
            return matrix(lambda i, j: int((i, j) == (r, s)))

        u, v = unit(0, 1), unit(1, 0)
        p = linear((1, unit(0, 0)), (1, unit(1, 1)))
        z = linear((1, unit(0, 0)), (-1, unit(1, 1)))
        yield [u, p, v]
        yield [p, z, u]
        yield [unit(2, 2), u, v]
        if n > 3:
            yield [p, linear((1, u), (1, unit(2, 3))),
                   linear((1, v), (1, unit(3, 2)))]
        for _ in range(32):
            yield [matrix(lambda i, j: rng.randint(-2, 2)) for _ in range(3)]
            w = [1]+[rng.randint(-3, 3) for _ in range(n-1)]
            m = sum(t*t for t in w)
            R = matrix(lambda i, j: m*int(i == j)-2*w[i]*w[j])
            for xs in ([z, u, v], [z, u, linear((1, u), (1, v))],
                       [p, u, linear((1, v), (2, unit(2, 2)))]):
                yield [mul(R, mul(x, R)) for x in xs]


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--force-fail', action='store_true')
    errors = certificate(parser.parse_args().force_fail) + int(not basis_check())
    totals = Counter()
    for count, triple in enumerate(samples(), 1):
        if not check(triple, totals):
            print('failed triple', count)
            errors += 1
    print('triples', count, dict(totals))
    print('FloatOps=0 BAD=' + str(errors))
    raise SystemExit(int(errors != 0))
